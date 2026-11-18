#include "phase.hpp"
#include "assembly.hpp"
#include "consensus.hpp"
#include "calibration.hpp"
#include "placement.hpp"
#include <map>
#include <cstring>
#include <numeric>
#include <unordered_map>

namespace {
class Window {
public:
    const std::string& ref;
    Platform platform;
    const Tile& tile;
    const Calibration& calibration;
    std::vector<Read> reads;
    static constexpr int bin_width=128;
    std::vector<std::vector<int>> bins;
    std::vector<int> depth;
    std::vector<Seed> seeds;
    PhaseMap phase;
    Placement placement;
    Window(const std::string& ref, const Bam& bam, const Tile& t, const Calibration& cal):
        ref(ref),platform(bam.platform),tile(t),calibration(cal),reads(bam.fetch(t.left,t.right,t.ranges)),
        bins((t.right-t.left)/bin_width+1) {}
    const std::vector<int>& covering(int pos) const {
        return bins[std::clamp((pos-tile.left)/bin_width,0,int(bins.size())-1)];
    }
    const RunEmission& local_emission(int lo,int hi) const {
        int start=-1,longest=6;
        if (platform!=Platform::Illumina) for (int p=lo;p<hi;) {
            int first=p++;
            while (p<hi && ref[first]==ref[p]) ++p;
            if (p-first>longest) {start=first;longest=p-first;}
        }
        return calibration.run_model(start);
    }
    double noise(const Read& r,int pos) const {
        if (placement.ambiguous(pos)) {
            double clipped=1.-double(r.aligned_end-r.aligned_start)/r.seq.size();
            return 0.0010+0.041*(1-r.cleanliness)+0.045*clipped+
                   ((r.flags&1) && !(r.flags&2)?0.014:0.);
        }
        if (!r.mq && depth[std::clamp(pos-tile.left,0,int(depth.size())-1)]<=1 && (r.flags&2))
            return 0.43;
        double mix=mapping_noise(r,platform);
        if (platform!=Platform::Illumina) {
            int distance=std::min(pos-r.start,r.end-1-pos);
            if ((r.flags&2048) && distance<55) mix=std::max(mix,distance<18?0.30:0.11);
            else if (distance<12) mix=std::max(mix,0.025);
        }
        return mix;
    }
    std::vector<int> flanking(int lo,int hi) const {
        const auto& head=covering(lo);
        const auto& tail=covering(hi);
        if (&head==&tail) return head;
        std::vector<int> ids(head);
        ids.insert(ids.end(),tail.begin(),tail.end());
        const auto& center=covering((lo+hi)/2);
        if (&center!=&tail && &center!=&head) ids.insert(ids.end(),center.begin(),center.end());
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        return ids;
    }
    void discover();
    std::vector<Call> snp(int pos, const std::vector<Seed>& site) const;
    std::vector<Call> run_length(int start,int length,Repeat) const;
    std::vector<Call> local(const Region&) const;
};

void Window::discover() {
    auto& t=tile;
    int width=t.right-t.left;
    std::vector<std::array<uint16_t,4>> mismatches(width);
    std::vector<uint8_t> clean_alt(width);
    std::vector<std::array<uint16_t,4>> ambiguous(width);
    std::vector<int> ambiguous_depth(width+1);
    std::map<Edit,int> ambiguous_gaps;
    bool long_read=platform!=Platform::Illumina;
    std::vector<std::array<uint16_t,5>> simple(long_read?width:0);
    std::vector<int> run_start(long_read?width:0);
    if (long_read) {
        int start=t.left;
        while (start>0 && ref[start-1]==ref[t.left]) --start;
        for (int i=0;i<width;++i) {
            if (i && ref[t.left+i]!=ref[t.left+i-1]) start=t.left+i;
            run_start[i]=start;
        }
    }
    depth.assign(width+1,0);
    std::map<Edit,int> indels;
    bool short_read=platform==Platform::Illumina;
    if (short_read) {
        std::unordered_map<uint64_t,int> mates;
        for (int i=0;i<int(reads.size());++i) {
            auto& r=reads[i];
            if (!(r.flags&2)) continue;
            auto [it,fresh]=mates.emplace(r.molecule,i);
            if (fresh) continue;
            auto& m=reads[it->second];
            if (!((r.flags^m.flags)&64) || !((r.flags^m.flags)&16) || std::abs(r.start-m.start)>950) continue;
            auto& weak=r.mq<m.mq?r:m;
            int anchor=std::max(r.mq,m.mq);
            if (anchor>=38 && weak.mq<25)
                weak.mq=std::max(weak.mq,std::min(36,weak.mq/2+anchor/2-4));
        }
    }
    for (int id=0;id<int(reads.size());++id) {
        auto& r=reads[id];
        int ext_left=short_read?std::min(150,r.aligned_start):0;
        int ext_right=short_read?std::min(150,int(r.seq.size())-r.aligned_end):0;
        int l=std::max(t.left,r.start-ext_left),h=std::min(t.right,r.end+ext_right);
        for (int b=(l-t.left)/bin_width; b<=(h-1-t.left)/bin_width;++b) bins[b].push_back(id);
        r.origin_risk=r.mq<3?0.85:r.mq<10?0.57:r.mq<20?0.40:r.mq<30?0.19:r.mq<45?0.06:0.003;
        auto& coverage=r.mq?depth:ambiguous_depth;
        ++coverage[std::max(t.left,r.start)-t.left]; --coverage[std::min(t.right,r.end)-t.left];
        auto& counts=r.mq?mismatches:ambiguous;
        int noisy=0,mm=0;
        for (auto s:r.segments) {
            if (!s.op) {
                int l=std::max(s.pos,t.left), h=std::min(s.pos+s.length,t.right);
                int block_end=l;
                for (int p=l;p<h;++p) {
                    int i=s.query+p-s.pos;
                    if (p==block_end && p+16<=h) {
                        block_end=p+16;
                        if (!std::memcmp(ref.data()+p,r.seq.data()+i,16)) {p+=15;continue;}
                    }
                    if (ref[p]==r.seq[i]) continue;
                    int k=base(r.seq[i]),q=uint8_t(r.qual[i]);
                    ++mm;
                    noisy+=(q<16 || k<0);
                    if (k<0 || q<(short_read?9:5)) continue;
                    auto& c=counts[p-t.left][k];
                    if (c<65535) ++c;
                    if (short_read && q>=25 && r.mq>=28 && i>=r.aligned_start+5 && i+5<r.aligned_end)
                        clean_alt[p-t.left]|=1<<k;
                }
            } else if ((s.op==1 || s.op==2) && s.length<=200 && s.pos>=t.left && s.pos<t.right
                       && s.pos+(s.op==2?s.length:0)<=int(ref.size())) {
                if (long_read && r.mq && s.length==1) {
                    int p=s.pos,code=4;
                    if (s.op==2) p=run_start[p-t.left];
                    else {
                        code=base(r.seq[s.query]);
                        if (code<0) continue;
                        if (p>t.left && r.seq[s.query]==ref[p-1]) p=run_start[p-1-t.left];
                        else if (p==t.left && p>0 && r.seq[s.query]==ref[p-1]) continue;
                    }
                    if (p>=t.left && simple[p-t.left][code]<65535) ++simple[p-t.left][code];
                    continue;
                }
                auto e=normalize_gap(ref,s.pos,s.op==2?s.length:0,s.op==1?r.seq.substr(s.query,s.length):"");
                if (e.pos>=t.left && e.seq.find('N')==std::string::npos) ++(r.mq?indels:ambiguous_gaps)[std::move(e)];
            }
        }
        if (short_read) {
            r.cleanliness=1./(1.+0.13*std::max(0,noisy-1)+0.036*std::max(0,mm-5));
            double clipped=1.-double(r.aligned_end-r.aligned_start)/r.seq.size();
            double divergence=std::min(0.38,0.043*std::max(0,mm-4));
            r.origin_risk=std::min(0.9,r.origin_risk+divergence+
                std::max(0.,clipped-0.15)*1.55+((r.flags&1) && !(r.flags&2)?0.10:0.));
        }
    }
    if (short_read) clipped_hypotheses(ref,reads,tile,indels);
    for (auto& bin:bins) if (bin.size()>540) {
        // Deterministic template sampling bounds work in collapsed repeats.
        // Give confidently placed reads most of the available observations.
        std::sort(bin.begin(),bin.end(),[&](int a,int b) {
            auto& x=reads[a];auto& y=reads[b];
            return std::make_pair(x.mq<10,x.molecule)<std::make_pair(y.mq<10,y.molecule);
        });
        size_t strong=std::find_if(bin.begin(),bin.end(),[&](int i){return reads[i].mq<10;})-bin.begin();
        size_t keep=std::min<size_t>(strong,320),weak=std::min(bin.size()-strong,384-keep);
        if (weak && keep!=strong) std::move(bin.begin()+strong,bin.begin()+strong+weak,bin.begin()+keep);
        bin.resize(keep+weak);
    }
    if (short_read) placement.fit(ref,reads,bins,t.left,bin_width,mismatches,ambiguous,indels,ambiguous_gaps);
    int running=0,weak_depth=0;
    for (int i=0;i<width;++i) {
        running+=depth[i]; depth[i]=running;
        weak_depth+=ambiguous_depth[i];ambiguous_depth[i]=weak_depth;
        if (placement.ambiguous(t.left+i))
            for (int k=0;k<4;++k) {
                int n=mismatches[i][k]+ambiguous[i][k];
                if (n>=2 && n>=(running+weak_depth)*0.085) mismatches[i][k]=std::min(65535,n);
                if (n==1 && running+weak_depth<=13 && !(clean_alt[i]&(1<<k))) {
                    int p=t.left+i;
                    for (int id:covering(p)) {
                        const auto& r=reads[id];
                        int q=projection(r,p);
                        if (q<r.aligned_start+5 || q+5>=r.aligned_end || r.seq[q]!=dna[k] ||
                            uint8_t(r.qual[q])<28 || r.cleanliness<0.88) continue;
                        if (placement.probability(r,id,p,p+1)<0.11) {
                            clean_alt[i]|=1<<k;mismatches[i][k]=1;break;
                        }
                    }
                }
            }
        else if (running<=2 && weak_depth>=4)
            for (int k=0;k<4;++k)
                if (ambiguous[i][k]>=std::max(4.,0.60*weak_depth))
                    mismatches[i][k]=std::max(mismatches[i][k],ambiguous[i][k]);
        int p=t.left+i;
        auto& m=mismatches[i];
        int minimum=std::max(2,running/(platform==Platform::Nanopore?9:15));
        for (int k=0;k<4;++k) if ((m[k]>=minimum || (m[k]==1 && running<=15 && (clean_alt[i]&(1<<k)))) && base(ref[p])>=0)
            seeds.push_back({{p,1,std::string(1,dna[k])},p+1,m[k]});
    }
    if (long_read) {
        for (int i=0;i<width;++i) {
            int minimum=std::max(2,depth[i]/(platform==Platform::Nanopore?10:22));
            for (int k=0;k<5;++k) if (simple[i][k]>=minimum)
                indels[{t.left+i,k==4?1:0,k==4?"":std::string(1,dna[k])}]+=simple[i][k];
        }
    }
    for (auto& [e,n]:ambiguous_gaps)
        if ((depth[e.pos-t.left]<=2 && n>=std::max(4.,0.44*ambiguous_depth[e.pos-t.left])) ||
            (placement.ambiguous(e.pos) && n>=2))
            indels[e]+=n;
    for (const auto& [e,n]:indels) {
        int dp=depth[e.pos-t.left];
        int minimum=std::max(2,dp/(platform==Platform::Nanopore?10:22));
        bool nominate=n>=minimum || (short_read && n==1 && dp<=17);
        int event_size=std::max<int>(e.del,e.seq.size());
        if (!nominate && event_size>=4 && dp<250) {
            int support=0,radius=std::min(14,2+event_size/7);
            auto it=indels.lower_bound({e.pos-radius,0,""});
            for (;it!=indels.end() && it->first.pos<=e.pos+radius;++it) {
                auto& f=it->first;
                int size=std::max<int>(f.del,f.seq.size());
                if ((f.del>0)==(e.del>0) && std::abs(size-event_size)<=std::max(1,event_size/8))
                    support+=it->second;
            }
            nominate=support>=std::max(2,dp/8);
        }
        if (nominate) seeds.push_back({e,equivalent_end(ref,e),n});
    }
    std::sort(seeds.begin(),seeds.end(),[](auto& a,auto& b){return a.edit<b.edit;});
    size_t distinct=0;
    for (auto& seed:seeds) {
        if (distinct && !(seeds[distinct-1].edit<seed.edit)) {
            auto& existing=seeds[distinct-1];
            existing.count=std::max(existing.count,seed.count);
            existing.end=std::max(existing.end,seed.end);
        } else {
            if (&seed!=&seeds[distinct]) seeds[distinct]=std::move(seed);
            ++distinct;
        }
    }
    seeds.resize(distinct);
}

std::vector<Call> Window::snp(int pos, const std::vector<Seed>& site) const {
    char alleles[5]={ref[pos]};
    int k=1;
    for (auto& s:site) alleles[k++]=s.edit.seq[0];
    std::vector<Observation> obs;
    int ctx=context5(ref,pos);
    int lo=std::max(0,pos-5),hi=std::min(int(ref.size()),pos+6);
    std::vector<std::string> haps;
    std::vector<RunString> runs;
    if (platform!=Platform::Illumina) {
        while (lo>0 && pos-lo<18 && ref[lo]==ref[lo+1]) --lo;
        while (hi<int(ref.size()) && hi-pos<19 && ref[hi-1]==ref[hi-2]) ++hi;
        for (int j=0;j<k;++j) {
            auto h=ref.substr(lo,hi-lo);
            h[pos-lo]=alleles[j]; haps.push_back(h);
            runs.emplace_back(h,std::string_view{},platform,Flanks(ref,lo,hi));
        }
    }
    const auto& emission=local_emission(lo,hi);
    for (int id:covering(pos)) {
        auto& r=reads[id];
        int q=projection(r,pos);
        if (platform!=Platform::Illumina && r.start<=lo && r.end>=hi) {
            int x=projection(r,lo),y=projection(r,hi-1);
            if (x>=0 && y>=x && y-x<hi-lo+30 &&
                (q<0 || q-x!=pos-lo || y-q!=hi-1-pos)) {
                auto seq=std::string_view(r.seq).substr(x,y+1-x);
                auto qual=std::string_view(r.qual).substr(x,y+1-x);
                RunString read_runs(seq,qual,platform,Flanks(ref,lo,hi));
                Observation vote{id};
                double best=1e80;
                for (int j=0;j<k;++j) {
                    vote.lik[j]=path_cost(seq,qual,read_runs,haps[j],runs[j],emission,r.flags&16,platform,{});
                    best=std::min(best,vote.lik[j]);
                }
                double floor=std::min(0.80,noise(r,pos)+0.008+0.007*std::max(0.,best));
                for (int j=0;j<k;++j)
                    vote.lik[j]=floor+(1-floor)*std::exp(-0.90*(vote.lik[j]-best));
                obs.push_back(vote);
                continue;
            }
        }
        if (q<0) continue;
        int found=0;
        while (found<k && alleles[found]!=r.seq[q]) ++found;
        if (found==k) continue;
        double cost=mismatch_cost(r,q,platform);
        double raw=(uint8_t(r.qual[q])==255?26:uint8_t(r.qual[q]))*0.2302585;
        double adjustment=cost/std::clamp(raw,0.45,8.);
        int qb=quality_bin(uint8_t(r.qual[q])), observed=base(r.seq[q]);
        double matched=calibration.base_prob(ctx,observed,observed,qb,r.flags&16);
        double mix=noise(r,pos);
        if (platform==Platform::Illumina && r.mq>=55 && (r.flags&2) && r.origin_risk<0.04 &&
            r.cleanliness>0.86) mix=0.000055;
        Observation o{id};
        for (int j=0;j<k;++j) {
            double effective=cost;
            if (ctx>=0 && j!=found) {
                double p=calibration.base_prob(ctx,base(alleles[j]),observed,qb,r.flags&16);
                double learned=std::clamp(std::log(matched/p),0.2,10.);
                effective=0.20*cost+0.80*learned*adjustment;
            }
            double e=std::exp(-effective);
            o.lik[j]=j==found ? 1 : e+(1-e)*mix;
        }
        obs.push_back(o);
    }
    phase.annotate(obs,pos,pos+1);
    placement.annotate(obs,reads,pos,pos+1);
    bool cpg=pos>0 && pos+1<int(ref.size()) &&
        ((ref[pos]=='C' && ref[pos+1]=='G') || (ref[pos-1]=='C' && ref[pos]=='G'));
    double prior[5]{};
    for (int j=1;j<k;++j)
        prior[j]=(base(alleles[0])^base(alleles[j]))==2 ? (cpg?1.75:0.44) : -0.16;
    auto g=infer(obs,reads,k,platform,false,{},0,calibration.typical_depth,prior);
    if (!g.b) return {};
    return {compose(ref,pos,pos+1,std::string(1,alleles[g.a]),std::string(1,alleles[g.b]),g.depth,g.quality)};
}

std::vector<Call> Window::run_length(int start,int length,Repeat repeat) const {
    std::vector<Observation> obs;
    std::vector<RunReading> readings;
    std::vector<std::pair<int,RunReading>> censored;
    int low=length,high=length;
    for (int id:flanking(start,start+length)) {
        RunReading r;
        if (measure_run(reads[id],ref,start,length,platform,r,true)) {
            obs.push_back({id}); readings.push_back(r);
            if (platform==Platform::Illumina) obs.back().span_limit=reads[id].seq.size()-3;
            low=std::min(low,r.length);high=std::max(high,r.length);
        } else if (platform==Platform::Illumina && run_lower_bound(reads[id],ref,start,length,r))
            censored.emplace_back(id,r);
    }
    if (obs.empty()) return {};
    phase.annotate(obs,start,start+length);
    int extra=platform==Platform::Nanopore?std::min(12,1+length/3):1;
    low=std::max(0,low-extra);high=std::min(length+100,high+extra);
    // Retain strong modes from either chromosome. A biased length
    // distribution can place its mode away from the underlying allele.
    int n=high-low+1;
    std::vector<std::array<double,3>> support(n), fit(n);
    std::vector<double> likelihood(obs.size()*n);
    int group_n[3]{};
    const auto& emission=calibration.run_model(start);
    for (size_t i=0;i<obs.size();++i) {
        double* row=likelihood.data()+i*n;
        double maxp=1e-12;
        for (int j=0;j<n;++j) {
            row[j]=emission.probability(low+j,readings[i]);
            maxp=std::max(maxp,row[j]);
        }
        int group=obs[i].phase<0?1:obs[i].phase>0?2:0;
        ++group_n[group];
        double mix=noise(reads[obs[i].read],start);
        for (int j=0;j<n;++j) {
            double v=mix+(1-mix)*row[j]/maxp;
            row[j]=v;support[j][0]+=v;
            double lv=std::log(v);
            fit[j][0]+=lv;
            if (group) {support[j][group]+=v;fit[j][group]+=lv;}
        }
    }
    std::vector<int> alleles{length};
    auto add=[&](int index) {
        int a=low+index;
        if (alleles.size()<AlleleLimit && std::find(alleles.begin(),alleles.end(),a)==alleles.end())
            alleles.push_back(a);
    };
    int major=length-low;
    if (platform!=Platform::Illumina) {
        for (int part=0;part<3;++part) {
            if (part && group_n[part]<3) continue;
            int best=0;
            for (int j=1;j<n;++j) if (fit[j][part]>fit[best][part]) best=j;
            add(best);
            if (part==0) major=best;
        }
        for (int fixed:{major,length-low}) {
            double best=-1e80;
            int index=0;
            for (int j=0;j<n;++j) {
                double value=0;
                for (size_t i=0;i<obs.size();++i)
                    value+=std::log(likelihood[i*n+fixed]+likelihood[i*n+j]);
                if (value>best) {best=value;index=j;}
            }
            add(index);
        }
    }
    std::vector<std::pair<double,int>> ranks;
    for (int j=0;j<n;++j) {
        double value=support[j][0]+0.6*std::max(support[j][1],support[j][2]);
        if (value>0.1) ranks.emplace_back(value,j);
    }
    std::sort(ranks.begin(),ranks.end(),std::greater<>());
    for (auto [score,index]:ranks) {
        if (alleles.size()>=AlleleLimit) break;
        add(index);
    }
    if (alleles.size()==1) return {};
    for (size_t i=0;i<obs.size();++i)
        for (size_t j=0;j<alleles.size();++j)
            obs[i].lik[j]=likelihood[i*n+alleles[j]-low];
    for (auto [id,o]:censored) {
        int lower=o.length;
        Observation vote{id};
        double best=0,least=1;
        for (size_t j=0;j<alleles.size();++j) {
            int truth=alleles[j];
            double p=0;
            for (o.length=std::max(lower,truth-Calibration::radius);o.length<=truth+Calibration::radius;++o.length)
                p+=emission.probability(truth,o);
            vote.lik[j]=std::min(1.,p);
            least=std::min(least,vote.lik[j]);best=std::max(best,vote.lik[j]);
        }
        if (best-least<0.16) continue;
        double floor=std::clamp(noise(reads[id],start)+0.008,0.01,0.83);
        for (size_t j=0;j<alleles.size();++j)
            vote.lik[j]=floor+(1-floor)*vote.lik[j]/best;
        obs.push_back(vote);
    }
    if (!censored.empty()) phase.annotate(obs,start,start+length);
    placement.annotate(obs,reads,start,start+length);
    std::array<double,AlleleLimit> adjustment{};
    for (int j=1;j<int(alleles.size());++j)
        adjustment[j]=-std::min(4.,1.45*std::log(double(std::abs(alleles[j]-length))));
    double prior=length<=4 ? -1.9 : length==5 ? -1.1 : length==6 ? -0.5 :
                 length>=8 && length<=11 ? 0.65 : 0.;
    auto g=infer(obs,reads,alleles.size(),platform,true,repeat,prior,calibration.typical_depth,adjustment.data(),alleles.data());
    if (!g.b) return {};
    return {compose(ref,start,start+length,std::string(alleles[g.a],ref[start]),
                    std::string(alleles[g.b],ref[start]),g.depth,g.quality)};
}

std::vector<Call> Window::local(const Region& region) const {
    int lo=region.lo, hi=region.hi;
    auto repeat=repeat_context(ref,lo,hi,region.seeds);
    std::map<int,int> pure_runs;
    bool all_runs=true;
    for (auto& seed:region.seeds) {
        auto& e=seed.edit;
        if (e.del && !e.seq.empty()) {all_runs=false;break;}
        auto seq=e.del?std::string_view(ref).substr(e.pos,e.del):std::string_view(e.seq);
        int length=seed.end-e.pos;
        if (seq.empty() || seq.front()!=ref[e.pos] || seq.find_first_not_of(seq.front())!=seq.npos ||
            length<2 || length>100) {all_runs=false;break;}
        pure_runs[e.pos]=length;
    }
    if (all_runs && (pure_runs.size()==1 || platform!=Platform::Illumina)) {
        std::vector<Call> calls;
        for (auto [start,len]:pure_runs) {
            auto run=run_length(start,len,{1,len,ref[start]});
            calls.insert(calls.end(),run.begin(),run.end());
        }
        return calls;
    }
    std::string reference=ref.substr(lo,hi-lo);
    if (reference.find('N')!=reference.npos) return {};
    std::map<std::string,HapSupport> paths;
    std::vector<Slice> slices;
    std::vector<EdgeSlice> partial;
    for (int id:flanking(lo,hi)) {
        const auto& r=reads[id];
        if (platform!=Platform::Illumina && (r.start>lo-4 || r.end<hi+4)) continue;
        if (r.start-r.aligned_start>hi || r.end+int(r.seq.size())-r.aligned_end<lo) continue;
        int al=0,ar=0;
        int x=boundary(r,ref,lo,false,al), y=boundary(r,ref,hi,true,ar);
        bool spanning=x>=0 && y>=x && y-x<=hi-lo+210 && y-x>=hi-lo-210;
        if (!spanning || (platform==Platform::Illumina && std::min(al,ar)==1 && std::max(al,ar)>1)) {
            if (platform==Platform::Illumina) {
                if (x>=0 && al>=2 && al>=ar && x+2<int(r.seq.size())) partial.push_back({id,x,false});
                else if (y>=3 && ar>=2) partial.push_back({id,y,true});
            }
            continue;
        }
        int confidence=std::min(al,ar);
        auto seq=r.seq.substr(x,y-x);
        if (seq.find('N')==std::string::npos && r.mq) {
            auto& h=paths[seq];
            h.rank+=confidence<2 ? 0.6:1;
            ++h.observed;
        }
        slices.push_back({id,x,y,confidence});
    }
    std::vector<RunString> run_reads;
    const auto& emission=local_emission(lo,hi);
    Flanks flanks(ref,lo,hi);
    if (platform!=Platform::Illumina) {
        std::vector<Observation> tags;
        for (auto& s:slices) {
            auto& r=reads[s.read];
            tags.push_back({s.read});
            run_reads.emplace_back(std::string_view(r.seq).substr(s.first,s.last-s.first),
                                   std::string_view(r.qual).substr(s.first,s.last-s.first),platform,flanks);
        }
        phase.annotate(tags,lo,hi);
        for (size_t i=0;i<slices.size();++i) slices[i].phase=tags[i].phase;
        consensus_paths(ref,region,reads,slices,run_reads,emission,platform,paths);
    }
    sequence_consensus(region,reads,slices,paths);
    if (!partial.empty()) bridge_partial_reads(region,reads,partial,paths);
    for (auto& seed:region.seeds) {
        auto& e=seed.edit;
        std::string s=reference;
        s.replace(e.pos-lo,e.del,e.seq);
        auto& h=paths[s];
        h.rank+=seed.count==1?1.55:std::min(3.,seed.count*0.5);
    }
    paths.erase(reference);
    std::vector<std::pair<double,std::string>> ranked;
    for (auto& [seq,h]:paths) if (h.rank>=1.5 || h.observed>=2 || (slices.size()<=9 && h.rank>=1)) ranked.emplace_back(h.rank,seq);
    std::sort(ranked.begin(),ranked.end(),std::greater<>());
    std::vector<std::string> hap{reference};
    for (auto& [count,s]:ranked) {
        if (hap.size()>=AlleleLimit) break;
        hap.push_back(s);
    }
    if (hap.size()==1) return {};
    std::vector<Observation> obs;
    int family=-1,reverse_family=-1,tract=repeat.start-lo,period=repeat.period;
    if (tract>=0 && period>=2 && period<=6 && repeat.span>=2*period) {
        auto unit=std::string_view(reference).substr(tract,period);
        family=repeat_family(unit); reverse_family=repeat_family(unit,true);
    }
    auto copies=[&](std::string_view seq) {
        if (family<0) return -1;
        int pad=reference.size()-tract-repeat.span;
        int n=int(seq.size())-tract-pad;
        if (n<0 || n%period!=repeat.span%period || seq.substr(0,tract)!=std::string_view(reference).substr(0,tract) ||
            seq.substr(seq.size()-pad)!=std::string_view(reference).substr(reference.size()-pad)) return -1;
        auto motif=std::string_view(reference).substr(tract,period);
        for (int i=0,u=0;i<n;++i) {
            if (seq[tract+i]!=motif[u]) return -1;
            if (++u==period) u=0;
        }
        return n/period;
    };
    std::vector<int> hap_copies;
    for (auto& h:hap) hap_copies.push_back(copies(h));
    std::vector<RunString> targets;
    if (platform!=Platform::Illumina)
        for (auto& h:hap) targets.emplace_back(h,std::string_view{},platform,flanks);
    for (size_t i=0;i<slices.size();++i) {
        auto& s=slices[i];
        const auto& r=reads[s.read];
        auto seq=std::string_view(r.seq).substr(s.first,s.last-s.first);
        auto qual=std::string_view(r.qual).substr(s.first,s.last-s.first);
        double least=1e50;
        Observation o{s.read};
        if (platform==Platform::Illumina) o.span_limit=std::max(1,int(r.seq.size())-12);
        int observed_copies=copies(seq),oriented_family=(r.flags&16)?reverse_family:family;
        for (int j=0;j<int(hap.size());++j) {
            if (observed_copies>=0 && hap_copies[j]>=0)
                o.lik[j]=std::log(calibration.tandem.emission(oriented_family,observed_copies,observed_copies)/
                                  calibration.tandem.emission(oriented_family,hap_copies[j],observed_copies));
            else o.lik[j]=platform==Platform::Illumina ? alignment_cost(seq,hap[j],qual,platform,repeat) :
                path_cost(seq,qual,run_reads[i],hap[j],targets[j],emission,r.flags&16,platform,repeat);
            least=std::min(least,o.lik[j]);
        }
        double noise=this->noise(r,(lo+hi)/2);
        if (s.anchor==1) noise=std::max(noise,0.033);
        noise=std::min(0.7,noise+0.006*std::max(0.,least-3));
        double clean=std::clamp(r.cleanliness,0.50,1.0);
        for (int j=0;j<int(hap.size());++j)
            o.lik[j]=noise+(1-noise)*std::exp(-(o.lik[j]-least)*clean);
        obs.push_back(o);
    }
    if (!partial.empty()) {
        std::vector<std::string> forward,backward;
        size_t longest=0;
        for (auto& h:hap) {
            longest=std::max(longest,h.size());
            forward.push_back(h+ref.substr(hi,170));
            int flank=std::min(170,lo);
            auto rev=ref.substr(lo-flank,flank)+h;
            backward.emplace_back(rev.rbegin(),rev.rend());
        }
        for (auto edge:partial) {
            const auto& r=reads[edge.id];
            int n=std::min<int>(longest+14,edge.right?edge.cut:int(r.seq.size())-edge.cut);
            if (n<2) continue;
            int x=edge.right ? edge.cut-n : edge.cut;
            auto seq=r.seq.substr(x,n),q=r.qual.substr(x,n);
            if (edge.right) {std::reverse(seq.begin(),seq.end());std::reverse(q.begin(),q.end());}
            auto& templates=edge.right?backward:forward;
            Observation o{edge.id};
            double best=1e30,worst=0;
            for (int j=0;j<int(hap.size());++j) {
                o.lik[j]=prefix_cost(seq,templates[j],q,platform,repeat);
                best=std::min(best,o.lik[j]);worst=std::max(worst,o.lik[j]);
            }
            if (best>12 || worst-best<0.35) continue;
            double floor=std::min(0.6,0.003+noise(r,(lo+hi)/2)+0.015*best);
            double weight=std::clamp(r.cleanliness,0.4,1.)*0.87;
            for (int j=0;j<int(hap.size());++j)
                o.lik[j]=floor+(1-floor)*std::exp(-(o.lik[j]-best)*weight);
            obs.push_back(o);
        }
    }
    phase.annotate(obs,lo,hi);
    placement.annotate(obs,reads,lo,hi);
    std::array<double,AlleleLimit> adjustment{};
    std::array<int,AlleleLimit> allele_lengths{};
    for (size_t j=0;j<hap.size();++j) {
        allele_lengths[j]=hap[j].size();
        if (!j) continue;
        auto edits=align_edits(0,reference,hap[j]);
        adjustment[j]=-0.9*std::max(0,int(edits.size())-1);
    }
    auto g=infer(obs,reads,hap.size(),platform,true,repeat,0,calibration.typical_depth,adjustment.data(),allele_lengths.data());
    if (!g.b) return {};
    return decompose(ref,lo,hi,hap[g.a],hap[g.b],g.depth,g.quality);
}
}

std::vector<Call> call_tile(const std::string& ref, const Bam& bam, const Tile& t, const Calibration& cal) {
    Window w(ref,bam,t,cal);
    if (w.reads.empty()) return {};
    w.discover();
    w.phase.build(ref,w.reads,w.seeds,w.depth,w.bins,t.left,w.bin_width,bam.platform,w.placement);
    std::vector<Call> out;
    struct Interval {int lo,hi,index; bool indel;};
    std::vector<Interval> intervals;
    for (int i=0;i<int(w.seeds.size());++i) {
        auto& seed=w.seeds[i];
        bool gap=seed.edit.del!=1 || seed.edit.seq.size()!=1;
        int lo=seed.edit.pos,hi=seed.end;
        if (gap) {
            lo=stable_cut(ref,std::max(0,lo-1),false);
            hi=stable_cut(ref,std::min(int(ref.size()),hi+1),true);
        }
        intervals.push_back({lo,hi,i,gap});
    }
    std::sort(intervals.begin(),intervals.end(),[](auto& a,auto& b){
        return std::tie(a.lo,a.hi,a.index)<std::tie(b.lo,b.hi,b.index);
    });
    for (size_t i=0;i<intervals.size();) {
        int lo=intervals[i].lo,hi=intervals[i].hi,owner=w.seeds[intervals[i].index].edit.pos;
        bool indel=intervals[i].indel;
        size_t j=i+1;
        while (j<intervals.size() && intervals[j].lo<=hi+4 &&
               (hi-lo<145 || intervals[j].lo<hi) && hi-lo<700) {
            hi=std::max(hi,intervals[j].hi);
            owner=std::min(owner,w.seeds[intervals[j].index].edit.pos);
            indel|=intervals[j].indel;
            ++j;
        }
        if (indel) {
            if (owner>=t.lo && owner<t.hi) {
                Region group{lo,hi,{}};
                for (size_t k=i;k<j;++k) group.seeds.push_back(w.seeds[intervals[k].index]);
                auto calls=w.local(group);
                out.insert(out.end(),calls.begin(),calls.end());
            }
        } else {
            for (size_t k=i;k<j;) {
                int p=intervals[k].lo;
                std::vector<Seed> site;
                do {site.push_back(w.seeds[intervals[k++].index]);} while (k<j && intervals[k].lo==p);
                if (p>=t.lo && p<t.hi) {
                    auto calls=w.snp(p,site);
                    out.insert(out.end(),calls.begin(),calls.end());
                }
            }
        }
        i=j;
    }
    return out;
}
