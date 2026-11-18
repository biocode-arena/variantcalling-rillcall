#include "consensus.hpp"
#include <numeric>

Flanks::Flanks(const std::string& ref,int lo,int hi) {
    if (lo>=1) left=ref[lo-1];
    if (lo>=2) left2=ref[lo-2];
    if (hi<int(ref.size())) right=ref[hi];
    if (hi+1<int(ref.size())) right2=ref[hi+1];
}
RunString::RunString(std::string_view seq,std::string_view qual,Platform platform,Flanks f):flank(f) {
    for (int i=0;i<int(seq.size());) {
        int start=i,sum=0;
        char b=seq[i];
        do {if (!qual.empty()) sum+=uint8_t(qual[i]); ++i;} while (i<int(seq.size()) && seq[i]==b);
        cut.push_back(start); bases+=b;
        double q=double(sum)/(i-start);
        quality.push_back(run_quality_bin(q,platform));
        mean_quality.push_back(measured_quality(q));
    }
    cut.push_back(seq.size());
}
namespace {
int oriented_context(const RunString& r,int i,bool reverse) {
    int n=r.bases.size();
    int b=base(r.bases[i]),a=base(i?r.bases[i-1]:r.flank.left),c=base(i+1<n?r.bases[i+1]:r.flank.right);
    if (std::min({a,b,c})<0 || b==a || b==c) return -1;
    int a2=i==0?base(r.flank.left2):r.length(i-1)>=2?a:base(i>=2?r.bases[i-2]:r.flank.left);
    int c2=i+1==n?base(r.flank.right2):r.length(i+1)>=2?c:base(i+2<n?r.bases[i+2]:r.flank.right);
    return run_context(b,a,c,a2,c2,reverse);
}
}
double path_cost(std::string_view seq,std::string_view qual,const RunString& r,
                 const std::string& hap,const RunString& h,const RunEmission& cal,bool rev,
                 Platform platform,const Repeat& rep) {
    if (seq==hap) return 0;
    int a=r.bases.size(),b=h.bases.size(),first=0,last=0;
    while (first<std::min(a,b) && r.bases[first]==h.bases[first]) ++first;
    while (last<std::min(a,b)-first && r.bases[a-last-1]==h.bases[b-last-1]) ++last;
    if (first!=a || first!=b) {
        // Leave the runs adjoining a base change in the base-level alignment.
        // A substitution may split one physical homopolymer into two runs.
        first=std::max(0,first-1);last=std::max(0,last-1);
    }
    double cost=0;
    auto observed_length=[&](int observed,int i,int j) {
        int truth=h.length(j);
        if (observed==truth) return 0.;
        int ctx=oriented_context(h,j,rev);
        if (ctx<0) return gap_cost(platform,{1,std::max(observed,truth),h.bases[j]},std::abs(observed-truth));
        RunReading reading{observed,ctx,r.quality[i],r.mean_quality[i]};
        double ratio=cal.probability(observed,reading)/cal.probability(truth,reading);
        return std::clamp(std::log(ratio),-6.0,15.0);
    };
    auto length_cost=[&](int i,int j) {return observed_length(r.length(i),i,j);};
    for (int i=0;i<first;++i) cost+=length_cost(i,i);
    for (int i=1;i<=last;++i) cost+=length_cost(a-i,b-i);
    int x=r.cut[first],y=r.cut[a-last];
    auto middle=std::string_view(hap).substr(h.cut[first],h.cut[b-last]-h.cut[first]);
    double plain=alignment_cost(seq.substr(x,y-x),middle,qual.substr(x,y-x),platform,rep);
    int nr=a-last-first,nh=b-last-first;
    bool long_run=false;
    for (int j=first;j<b-last;++j) long_run|=h.length(j)>=4;
    for (int i=first;i<a-last;++i) long_run|=r.length(i)>=4;
    if (!long_run || !nr || !nh || nr>36 || nh>36 || rep.period>1) return cost+plain;
    // An error in a homopolymer can split the observed run or erase the
    // short base separating two runs. Preserve the surrounding lengths
    // when comparing these paths to a genuine base change.
    thread_local std::vector<double> matrix;
    int stride=nh+1;
    matrix.assign((nr+1)*stride,1e50);
    auto cell=[&](int i,int j)->double& {return matrix[i*stride+j];};
    double gap=platform==Platform::HiFi?6.6:5.2;
    for (int i=0;i<=nr;++i) for (int j=0;j<=nh;++j) {
        if (!(i||j)) {cell(i,j)=0;continue;}
        int u=first+i-1,v=first+j-1;
        double value=1e50;
        if (i) value=cell(i-1,j)+gap+0.95*(r.length(u)-1);
        if (j) value=std::min(value,cell(i,j-1)+gap+0.95*(h.length(v)-1));
        if (i && j) {
            int nl=r.length(u),ml=h.length(v);
            int raw=r.mean_quality[u]==255?25:r.mean_quality[u];
            double sub=std::clamp((raw+2)*0.2302585,1.65,platform==Platform::HiFi?7.4:5.8);
            if (r.bases[u]==h.bases[v]) {
                value=std::min(value,cell(i-1,j-1)+length_cost(u,v));
                if (i>=3 && r.bases[u-2]==h.bases[v] && r.length(u-1)<=2) {
                    int combined=r.length(u-2)+nl,m=r.length(u-1);
                    int q=r.mean_quality[u-1]==255?25:r.mean_quality[u-1];
                    double change=std::clamp((q+2)*0.2302585,1.5,7.0);
                    double split=std::min(change*m+observed_length(combined+m,u,v),
                                          gap+m-1+observed_length(combined,u,v));
                    value=std::min(value,cell(i-3,j-1)+split);
                }
                if (j>=3 && h.bases[v-2]==r.bases[u] && h.length(v-1)<=2) {
                    int combined=h.length(v-2)+ml,divider=h.length(v-1);
                    double residual=nl==combined?0:gap_cost(platform,{1,combined,h.bases[v]},std::abs(nl-combined));
                    value=std::min(value,cell(i-1,j-3)+gap+divider-1+residual);
                }
            } else {
                double change=sub*std::min(nl,ml)+1.5*std::abs(nl-ml);
                value=std::min(value,cell(i-1,j-1)+change);
            }
        }
        cell(i,j)=value;
    }
    return cost+0.25*plain+0.75*cell(nr,nh);
}
namespace {
using Events=std::vector<std::vector<Edit>>;
Events extract_events(const std::string& ref,const Region& g,const std::vector<Read>& reads,
                      const std::vector<Slice>& slices) {
    Events out(slices.size());
    for (size_t i=0;i<slices.size();++i) {
        auto& r=reads[slices[i].read];
        auto it=std::lower_bound(r.segments.begin(),r.segments.end(),g.lo,
                                  [](const Segment& s,int p){return s.pos<p;});
        if (it!=r.segments.begin()) --it;
        for (;it!=r.segments.end() && it->pos<=g.hi;++it) {
            auto s=*it;
            if (!s.op) {
                int lo=std::max(g.lo,s.pos),hi=std::min(g.hi,s.pos+s.length);
                for (int p=lo;p<hi;++p) {
                    int q=s.query+p-s.pos;
                    if (r.seq[q]!=ref[p] && base(r.seq[q])>=0 && uint8_t(r.qual[q])>=5)
                        out[i].push_back({p,1,std::string(1,r.seq[q])});
                }
            } else if ((s.op==1 || s.op==2) && s.length<=200 && s.pos>=g.lo &&
                       s.pos+(s.op==2?s.length:0)<=int(ref.size())) {
                auto e=normalize_gap(ref,s.pos,s.op==2?s.length:0,
                                     s.op==1?r.seq.substr(s.query,s.length):"");
                if (e.pos>=g.lo && e.pos+e.del<=g.hi && e.seq.find('N')==e.seq.npos)
                    out[i].push_back(std::move(e));
            }
        }
    }
    return out;
}
void event_consensus(const std::vector<int>& ids,const Events& events,const std::string& ref,const Region& g,
                     std::map<std::string,HapSupport>& paths) {
    if (ids.size()<2) return;
    std::map<Edit,int> tally;
    for (int id:ids) for (auto& e:events[id]) ++tally[e];
    std::vector<std::pair<int,Edit>> ranked;
    for (auto& [e,n]:tally)
        if (n>=std::max(2.,ids.size()*0.43)) ranked.emplace_back(n,e);
    std::sort(ranked.begin(),ranked.end(),[](auto& a,auto& b){
        return a.first>b.first || (a.first==b.first && a.second<b.second);
    });
    std::vector<Edit> chosen;
    for (auto& [n,e]:ranked) {
        bool conflict=false;
        for (auto& h:chosen)
            if (h.pos==e.pos || (h.pos<e.pos+e.del && e.pos<h.pos+h.del)) {conflict=true;break;}
        if (!conflict) chosen.push_back(e);
    }
    if (chosen.empty()) return;
    std::sort(chosen.begin(),chosen.end());
    std::string hap;
    int p=g.lo;
    for (auto& e:chosen) {
        hap+=ref.substr(p,e.pos-p);hap+=e.seq;p=e.pos+e.del;
    }
    hap+=ref.substr(p,g.hi-p);
    paths[hap].rank+=std::min(12.,ids.size()*0.55);
}
}
void consensus_paths(const std::string& ref,const Region& region,const std::vector<Read>& reads,
                     const std::vector<Slice>& slices,const std::vector<RunString>& runs,
                     const RunEmission& cal,Platform platform,std::map<std::string,HapSupport>& paths) {
    if (slices.size()<3) return;
    std::map<std::string,std::vector<int>> groups;
    std::vector<int> all,tagged[2];
    for (int i=0;i<int(slices.size());++i) {
        if (reads[slices[i].read].mq<4 || runs[i].bases.find('N')!=std::string::npos) continue;
        groups[runs[i].bases].push_back(i);
        all.push_back(i);
        if (slices[i].phase) tagged[slices[i].phase>0].push_back(i);
    }
    if (all.size()<3) return;
    for (auto& [skeleton,group]:groups) {
        if (group.size()<2 || group.size()<all.size()*0.07) continue;
        auto combine=[&](const std::vector<int>& ids) {
            if (ids.size()<2) return;
            std::string hap,modal;
            for (int j=0;j<int(skeleton.size());++j) {
                int smallest=10000,largest=0,mode=1;
                for (int id:ids) {
                    int n=runs[id].length(j);
                    smallest=std::min(smallest,n);largest=std::max(largest,n);
                }
                int length=smallest;
                mode=smallest;
                if (smallest!=largest || (platform==Platform::Nanopore && smallest>=6)) {
                    std::vector<int> frequency(largest-smallest+1);
                    for (int id:ids) ++frequency[runs[id].length(j)-smallest];
                    mode=smallest+(std::max_element(frequency.begin(),frequency.end())-frequency.begin());
                    length=mode;
                    if (oriented_context(runs[ids.front()],j,false)>=0 && largest-smallest<55 && largest<120) {
                        double best=-1e80;
                        int extra=platform==Platform::Nanopore ? std::min(8,1+mode/4) : 1;
                        for (int len=std::max(1,smallest-1);len<=largest+extra;++len) {
                            double score=0;
                            for (int id:ids) {
                                auto& r=runs[id];
                                int ctx=oriented_context(r,j,reads[slices[id].read].flags&16);
                                RunReading o{r.length(j),ctx,r.quality[j],r.mean_quality[j]};
                                if (ctx>=0) score+=std::log(std::max(0.0005,cal.probability(len,o)));
                            }
                            if (score>best) {best=score;length=len;}
                        }
                    }
                }
                hap.append(length,skeleton[j]);modal.append(mode,skeleton[j]);
            }
            paths[hap].rank+=std::min(12.,0.7*ids.size());
            if (modal!=hap) paths[modal].rank+=std::min(6.,0.3*ids.size());
        };
        combine(group);
        if (group.size()>=5) {
            std::vector<int> sub[2];
            for (int id:group) if (slices[id].phase) sub[slices[id].phase>0].push_back(id);
            for (auto& list:sub) if (list.size()<group.size()) combine(list);
        }
    }
    if (region.hi-region.lo<6 || groups.size()<2 || region.seeds.size()<2) return;
    auto events=extract_events(ref,region,reads,slices);
    event_consensus(all,events,ref,region,paths);
    for (auto& list:tagged) if (list.size()<all.size()) event_consensus(list,events,ref,region,paths);
    if (std::min(tagged[0].size(),tagged[1].size())*3>=all.size()) return;
    std::map<Edit,int> tallies;
    for (int i:all) for (auto& e:events[i]) ++tallies[e];
    const Edit* pivot=nullptr;
    double best=0;
    for (auto& [e,n]:tallies) {
        double balance=std::min(n,int(all.size())-n);
        if (e.del==1 && e.seq.size()==1) balance*=1.25;
        if (balance>=2 && balance>best) {best=balance;pivot=&e;}
    }
    if (pivot) {
        std::vector<int> side[2];
        for (int i:all) {
            bool carries=std::any_of(events[i].begin(),events[i].end(),[&](auto& e){
                return e.pos==pivot->pos && e.del==pivot->del && e.seq==pivot->seq;
            });
            side[carries].push_back(i);
        }
        for (auto& ids:side) event_consensus(ids,events,ref,region,paths);
    }
}

void sequence_consensus(const Region& region,const std::vector<Read>& reads,const std::vector<Slice>& slices,
                        std::map<std::string,HapSupport>& paths) {
    bool large=std::any_of(region.seeds.begin(),region.seeds.end(),[](const auto& seed){
        return std::max<int>(seed.edit.del,seed.edit.seq.size())>=6;
    });
    if (!large || slices.size()<3 || region.hi-region.lo>370) return;
    auto length=[&](int i){return slices[i].last-slices[i].first;};
    std::vector<int> usable;
    for (int i=0;i<int(slices.size());++i) {
        auto& s=slices[i];
        if (reads[s.read].mq>=4 && s.anchor>=2 && length(i)<=490) usable.push_back(i);
    }
    if (usable.size()<3) return;
    std::sort(usable.begin(),usable.end(),[&](int a,int b){return length(a)<length(b);});
    auto correct=[&](std::vector<int> group) {
        if (group.size()<3) return;
        // Paths of similar length often share an insertion, even when raw
        // sequences contain independent errors at different internal bases.
        int median=length(group[group.size()/2]);
        std::map<std::string,int> observed;
        std::string backbone;
        double best=-1e80;
        for (int i:group) {
            auto& s=slices[i];
            auto seq=reads[s.read].seq.substr(s.first,length(i));
            int n=++observed[seq];
            double score=n-0.12*std::abs(length(i)-median)-2*reads[s.read].origin_risk;
            if (score>best && seq.find('N')==seq.npos) {best=score;backbone=seq;}
        }
        if (observed.size()<2 || (observed[backbone]>=group.size()*0.68)) return;
        if (group.size()>30) {
            std::vector<int> sample;
            for (int j=0;j<30;++j) sample.push_back(group[(2*j+1)*group.size()/60]);
            group.swap(sample);
        }
        for (int pass=0;pass<2;++pass) {
            std::map<Edit,int> count;
            for (int i:group) {
                auto& s=slices[i];
                auto seq=reads[s.read].seq.substr(s.first,length(i));
                for (auto e:align_edits(0,backbone,seq)) {
                    if (!e.del || e.seq.empty()) e=normalize_gap(backbone,e.pos,e.del,std::move(e.seq));
                    if (e.seq.find('N')==e.seq.npos) ++count[e];
                }
            }
            std::vector<std::pair<int,Edit>> ranked;
            for (auto& [e,n]:count)
                if (n>=2 && n>group.size()*0.49) ranked.emplace_back(n,e);
            if (ranked.empty()) break;
            std::sort(ranked.begin(),ranked.end(),[](auto& a,auto& b){
                return a.first>b.first || (a.first==b.first && a.second<b.second);
            });
            std::vector<Edit> edits;
            for (auto& [n,e]:ranked) {
                if (std::none_of(edits.begin(),edits.end(),[&](auto& h){
                    return h.pos==e.pos || (h.pos<e.pos+e.del && e.pos<h.pos+h.del);
                })) edits.push_back(e);
            }
            std::sort(edits.begin(),edits.end());
            for (auto it=edits.rbegin();it!=edits.rend();++it)
                backbone.replace(it->pos,it->del,it->seq);
        }
        paths[backbone].rank+=std::min(18.,group.size()*0.87);
    };
    for (size_t i=0;i<usable.size();) {
        size_t j=i+1;
        while (j<usable.size() && length(usable[j])-length(usable[j-1])<=
               std::max(2,length(usable[j])/28)) ++j;
        if (j-i>=3 && j-i>=usable.size()*0.09) {
            std::vector<int> group(usable.begin()+i,usable.begin()+j);
            correct(group);
            std::vector<int> phased[2];
            for (int id:group) if (slices[id].phase) phased[slices[id].phase>0].push_back(id);
            for (auto& hap:phased) if (hap.size()>=3 && hap.size()+2<=group.size()) correct(hap);
        }
        i=j;
    }
}
