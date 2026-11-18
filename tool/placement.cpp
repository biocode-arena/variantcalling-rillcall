#include "placement.hpp"
#include <numeric>
#include <unordered_map>

namespace {
double origin_prior(const Read& r) {
    double p=r.mq==0?0.64:r.mq<5?0.48:r.mq<10?0.39:r.mq<20?0.27:r.mq<30?0.17:r.mq<40?0.09:r.mq<50?0.025:0.004;
    return std::max(p,0.50*r.origin_risk);
}
double update_origin(double prior,double log_ratio) {
    double odds=(1.-prior)/prior*std::exp(std::clamp(log_ratio,-5.,3.7));
    return std::clamp(1./(1.+odds),0.002,0.986);
}
struct Hit {int id,molecule,allele,mq,quality;};
struct Site {int pos,end,alt; double error,weight; std::vector<Hit> hits;};
// The copies can each be diploid. Shared variants in the two copies are
// more likely than two independent mutations at the same position.
constexpr double prior[9]={0.987,0.0018,0.0072,0.0011,0.00050,0.00035,0.00072,0.00022,0.0011};
}
double Placement::evidence(int id,int lo,int hi) const {
    double sum=0;
    if (id>=0 && id<int(tags.size()))
        for (auto& t:tags[id])
            if (t.end<=lo-4 || t.pos>=hi+4) sum+=t.log_ratio;
    return sum;
}
double Placement::probability(const Read& r,int id,int lo,int hi) const {
    double signal=molecule.empty()?0:evidence(molecule[id],lo,hi);
    int bin=std::clamp(((lo+hi)/2-left)/width,0,int(mixed.size())-1);
    return update_origin(origin_prior(r),signal+rate_shift[bin]);
}
void Placement::fit(const std::string& ref,const std::vector<Read>& reads,const std::vector<std::vector<int>>& bins,
                    int tile_left,int bin_width,const std::vector<std::array<uint16_t,4>>& mismatches,
                    const std::vector<std::array<uint16_t,4>>& mq0,const std::map<Edit,int>& gaps,
                    const std::map<Edit,int>& weak_gaps) {
    left=tile_left;width=bin_width;
    mixed.resize(bins.size());
    for (size_t i=0;i<bins.size();++i) {
        int weak=0;
        for (int id:bins[i]) weak+=reads[id].mq<28;
        mixed[i]=weak>=4 && weak>=bins[i].size()*0.23;
    }
    if (std::none_of(mixed.begin(),mixed.end(),[](uint8_t b){return b;})) {mixed.clear();return;}
    std::vector<Site> sites;
    std::unordered_map<uint64_t,int> names;
    std::vector<Hit> seen;
    auto marker=[&](int pos,int end,int rb,double error,bool indel) {
        std::sort(seen.begin(),seen.end(),[&](auto& x,auto& y){
            return std::tie(reads[x.id].molecule,x.mq,x.quality)>std::tie(reads[y.id].molecule,y.mq,y.quality);
        });
        size_t used=0;
        std::array<int,4> counts{};
        for (size_t j=0;j<seen.size();) {
            auto hit=seen[j++];
            bool consistent=true;
            while (j<seen.size() && reads[seen[j].id].molecule==reads[hit.id].molecule)
                consistent&=seen[j++].allele==hit.allele;
            if (consistent) {seen[used++]=hit;++counts[hit.allele];}
        }
        seen.resize(used);
        int alt=-1;
        for (int k=0;k<4;++k) if (k!=rb && (alt<0 || counts[k]>counts[alt])) alt=k;
        if (counts[alt]<2 || counts[rb]<2 || counts[alt]+counts[rb]<5 ||
            counts[alt]+counts[rb]+std::max<size_t>(1,seen.size()/9)<seen.size()) return false;
        double weight=indel?std::clamp((double(counts[alt]+counts[rb])-4)/14.,0.25,1.):1.;
        Site site{pos,end,alt,error,weight,{}};
        for (auto hit:seen) if (hit.allele==rb || hit.allele==alt) {
            auto it=names.emplace(reads[hit.id].molecule,names.size()).first;
            hit.molecule=it->second;site.hits.push_back(hit);
        }
        sites.emplace_back(std::move(site));
        return true;
    };
    for (int i=0;i<int(mismatches.size());++i) {
        int pos=left+i,rb=base(ref[pos]);
        if (!mixed[i/width] || rb<0) continue;
        int largest=0;
        for (int k=0;k<4;++k) largest=std::max(largest,mismatches[i][k]+mq0[i][k]);
        if (largest<2) continue;
        seen.clear();
        for (int id:bins[i/width]) {
            auto& r=reads[id];
            if (r.cleanliness<0.55) continue;
            int q=projection(r,pos);
            if (q<0 || uint8_t(r.qual[q])<19 || q<r.aligned_start+2 || q+2>=r.aligned_end) continue;
            int k=base(r.seq[q]);
            if (k>=0) seen.push_back({id,-1,k,r.mq,uint8_t(r.qual[q])});
        }
        marker(pos,pos+1,rb,0.006,false);
    }
    std::map<Edit,int> candidates;
    for (const auto* source:{&gaps,&weak_gaps}) for (auto& [e,n]:*source)
        if (ambiguous(e.pos) && (e.del==0 || e.seq.empty()) && e.del+int(e.seq.size())<=50) candidates[e]+=n;
    int occupied=-1;
    for (auto& [e,n]:candidates) {
        if (e.pos<occupied || e.pos<1 || n<2) continue;
        int end=equivalent_end(ref,e),span=end-e.pos;
        if (end>=int(ref.size()) || span>100) continue;
        auto reference=ref.substr(e.pos,span),alternate=reference;
        alternate.replace(0,e.del,e.seq);
        seen.clear();
        for (int id:bins[(e.pos-left)/width]) {
            auto& r=reads[id];
            if (r.cleanliness<0.55) continue;
            int x=projection(r,e.pos-1),y=projection(r,end);
            if (x<0 || y<=x || r.seq[x]!=ref[e.pos-1] || r.seq[y]!=ref[end]) continue;
            auto seq=std::string_view(r.seq).substr(x+1,y-x-1);
            if (seq!=reference && seq!=alternate) continue;
            seen.push_back({id,-1,seq==alternate,r.mq,std::min(uint8_t(r.qual[x]),uint8_t(r.qual[y]))});
        }
        bool hp=!reference.empty() && reference.find_first_not_of(reference[0])==reference.npos;
        double error=hp?std::min(0.17,0.003+0.001*std::pow(std::max(0,span-5),2)):0.009;
        if (marker(e.pos,std::max(e.pos+1,end),0,error,true)) occupied=std::max(e.pos+1,end);
    }
    // Fit the amount of mixing over neighboring intervals. Poor alignment
    // scores alone need not imply a distinct sequence from another copy.
    constexpr std::array<double,6> scale{0.035,0.13,0.40,0.95,2.1,4.8};
    constexpr std::array<double,6> scale_prior{0.20,0.16,0.22,0.24,0.13,0.05};
    std::vector<std::array<double,6>> scores(bins.size());
    auto mixture_score=[&](const std::vector<Hit>& h,int alternate,double multiplier,double error) {
        const double fraction[]={error,0.5,1-error};
        std::array<double,9> ll{};
        for (int j=0;j<9;++j) ll[j]=std::log(prior[j]);
        for (auto& x:h) {
            double raw=origin_prior(reads[x.id]),w=raw*multiplier/(1-raw+raw*multiplier);
            for (int j=0;j<9;++j) {
                double p=fraction[j/3]*(1-w)+fraction[j%3]*w;
                ll[j]+=std::log(x.allele==alternate?p:1-p);
            }
        }
        double m=*std::max_element(ll.begin(),ll.end()),total=0;
        for (double l:ll) total+=std::exp(l-m);
        return m+std::log(total);
    };
    for (auto& s:sites) {
        auto& row=scores[(s.pos-left)/width];
        double initial=mixture_score(s.hits,s.alt,scale[2],s.error);
        for (int k=0;k<6;++k) row[k]+=s.weight*std::clamp(mixture_score(s.hits,s.alt,scale[k],s.error)-initial,-5.,5.);
    }
    for (size_t i=0;i<bins.size();++i) if (mixed[i]) {
        seen.clear();
        int p=std::min<int>(ref.size()-1,left+width*i+width/2);
        for (int id:bins[i]) if (projection(reads[id],p)>=0)
            seen.push_back({id,-1,0,reads[id].mq,0});
        if (seen.empty()) continue;
        double initial=mixture_score(seen,-1,scale[2],0.006);
        for (int k=0;k<6;++k)
            scores[i][k]+=width*0.55*(mixture_score(seen,-1,scale[k],0.006)-initial);
    }
    rate_shift.resize(bins.size());
    for (int b=0;b<int(bins.size());++b) if (mixed[b]) {
        std::array<double,6> ll{};
        for (int k=0;k<6;++k) ll[k]=std::log(scale_prior[k]);
        for (int j=std::max(0,b-32);j<=std::min(int(bins.size())-1,b+32);++j) {
            double weight=std::exp(-std::abs(j-b)/10.)*0.65;
            for (int k=0;k<6;++k) ll[k]+=scores[j][k]*weight;
        }
        double m=*std::max_element(ll.begin(),ll.end()),n=0,log_scale=0;
        for (int k=0;k<6;++k) {
            double weight=std::exp(ll[k]-m);log_scale+=weight*std::log(scale[k]);n+=weight;
        }
        rate_shift[b]=-log_scale/n;
    }
    if (names.empty()) return;
    molecule.assign(reads.size(),-1);
    for (size_t i=0;i<reads.size();++i) {
        auto it=names.find(reads[i].molecule);
        if (it!=names.end()) molecule[i]=it->second;
    }
    std::vector<std::array<double,9>> terms;
    for (int pass=0;pass<3;++pass) {
        std::vector<std::vector<Tag>> next(names.size());
        for (auto& s:sites) {
            const double fraction[]={s.error,0.5,1-s.error};
            std::array<double,9> total{};
            for (int j=0;j<9;++j) total[j]=std::log(prior[j]);
            terms.resize(s.hits.size());
            for (size_t i=0;i<s.hits.size();++i) {
                auto& h=s.hits[i];bool alt=h.allele==s.alt;
                double signal=rate_shift[(s.pos-left)/width]+0.78*evidence(h.molecule,s.pos,s.end);
                double w=update_origin(origin_prior(reads[h.id]),signal);
                for (int j=0;j<9;++j) {
                    double p=fraction[j/3]*(1-w)+fraction[j%3]*w;
                    double term=std::log(alt?p:1-p);
                    terms[i][j]=term;total[j]+=term;
                }
            }
            // Leave this molecule out when deciding whether its allele at
            // the marker distinguishes the local and alternative placements.
            for (size_t i=0;i<s.hits.size();++i) {
                auto& h=s.hits[i];
                double maximum=-1e100;
                for (int j=0;j<9;++j) maximum=std::max(maximum,total[j]-terms[i][j]);
                double local=0,remote=0;
                for (int j=0;j<9;++j) {
                    double x=std::exp(total[j]-terms[i][j]-maximum);
                    double l=fraction[j/3],r=fraction[j%3];
                    local+=x*(h.allele==s.alt?l:1-l);remote+=x*(h.allele==s.alt?r:1-r);
                }
                double lr=std::log(local/remote);
                if (std::abs(lr)>0.12)
                    next[h.molecule].push_back({s.pos,s.end,float(0.80*s.weight*std::clamp(lr,-3.2,2.3))});
            }
        }
        tags.swap(next);
    }
}
void Placement::annotate(std::vector<Observation>& obs,const std::vector<Read>& reads,int lo,int hi) const {
    if (!ambiguous((lo+hi)/2)) return;
    for (auto& o:obs) o.foreign=probability(reads[o.read],o.read,lo,hi);
}
