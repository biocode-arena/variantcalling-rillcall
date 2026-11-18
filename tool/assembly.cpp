#include "assembly.hpp"
#include <set>

namespace {
constexpr int anchor_size=11, max_gap=200;
struct Anchor {int pos=-1,q=-1;};
struct Clip {int id,cut,length; bool right; Anchor fixed;};
Anchor mapped_anchor(const Read& r,const std::string& ref,bool right) {
    int span=r.aligned_end-r.aligned_start;
    int depth=std::min(44,span/2);
    int target=right ? r.aligned_end-depth-anchor_size : r.aligned_start+depth;
    Anchor best;
    int distance=10000000;
    for (auto s:r.segments) {
        if (s.op || s.length<anchor_size) continue;
        int lower=std::max(s.query,target-35);
        int upper=std::min(s.query+s.length-anchor_size,target+35);
        for (int q=lower;q<=upper;++q) {
            int d=std::abs(q-target);
            if (d>=distance) continue;
            int p=s.pos+q-s.query;
            if (p<0 || p+anchor_size>int(ref.size())) continue;
            if (!ref.compare(p,anchor_size,r.seq,q,anchor_size)) {best={p,q};distance=d;}
        }
    }
    return best;
}
std::vector<Edit> make_edits(const std::string& ref,int lo,int hi,std::string allele,std::string_view quality={}) {
    if (lo<0 || hi<lo || hi>int(ref.size()) || hi-lo>350 || allele.size()>350 ||
        allele.find('N')!=std::string::npos || std::abs(int(allele.size())-(hi-lo))>max_gap) return {};
    auto edits=align_edits(lo,ref.substr(lo,hi-lo),allele);
    if (edits.size()>8) return {};
    std::vector<Edit> out;
    int prior_delta=0;
    for (size_t i=0;i<edits.size();) {
        size_t j=i+1;
        int start=edits[i].pos,end=start+edits[i].del;
        while (j<edits.size() && edits[j].pos<=end+6) {
            end=std::max(end,edits[j].pos+edits[j].del);++j;
        }
        if (j-i>=2) {
            std::string path;
            int p=start;
            bool high=true,indel=false;
            for (size_t h=i;h<j;++h) {
                auto& e=edits[h];
                path+=ref.substr(p,e.pos-p);
                if (!quality.empty() && e.del==1 && e.seq.size()==1) {
                    int q=start-lo+prior_delta+int(path.size());
                    if (q<0 || q>=int(quality.size()) || uint8_t(quality[q])<23) high=false;
                }
                indel|=int(e.seq.size())!=e.del;
                path+=e.seq;p=e.pos+e.del;
            }
            if ((indel || (high && !quality.empty())) && path!=ref.substr(start,end-start))
                out.push_back({start,end-start,std::move(path)});
        }
        for (size_t h=i;h<j;++h) prior_delta+=int(edits[h].seq.size())-edits[h].del;
        i=j;
    }
    for (auto& e:edits) {
        if (e.del==int(e.seq.size()) || std::max<int>(e.del,e.seq.size())>max_gap) continue;
        if (e.del && !e.seq.empty()) out.push_back(e);
        else out.push_back(normalize_gap(ref,e.pos,e.del,std::move(e.seq)));
    }
    return out;
}
std::vector<Edit> extend_clip(const Read& r,const std::string& ref,const Clip& clip) {
    Anchor fixed=clip.fixed, anchor;
    int first=clip.right ? std::max(fixed.q+anchor_size,r.aligned_end-5) : 0;
    int last=clip.right ? int(r.seq.size())-anchor_size : std::min(fixed.q-anchor_size,r.aligned_start+5-anchor_size);
    if (last<first) return {};
    double best=0;
    for (int step=0;;++step) {
        int q=std::min(last,first+step*7);
        auto word=std::string_view(r.seq).substr(q,anchor_size);
        int expected=fixed.pos+q-fixed.q;
        int lo=std::max(0,expected-max_gap),hi=std::min(int(ref.size()),expected+max_gap+anchor_size);
        if (clip.right) lo=std::max(lo,fixed.pos+anchor_size);
        else hi=std::min(hi,fixed.pos);
        if (hi-lo>=anchor_size) {
            auto window=std::string_view(ref).substr(lo,hi-lo);
            int hits=0;
            for (size_t at=window.find(word);at!=window.npos && hits<12;at=window.find(word,at+1),++hits) {
                int p=lo+at;
                int l=0,h=anchor_size;
                while (q+l>0 && p+l>0 && r.seq[q+l-1]==ref[p+l-1]) --l;
                while (q+h<int(r.seq.size()) && p+h<int(ref.size()) && r.seq[q+h]==ref[p+h]) ++h;
                int novel=clip.right ? q+h-std::max(q+l,r.aligned_end) : std::min(q+h,r.aligned_start)-q-l;
                if (novel<6) continue;
                double score=std::min(50,h-l)+0.32*std::min(novel,40)-0.04*std::abs(p-expected);
                if (score>best) {best=score;anchor={p,q};}
            }
        }
        if (q==last) break;
    }
    if (best<13 || anchor.q<0) return {};
    Anchor left=clip.right?fixed:anchor, right=clip.right?anchor:fixed;
    return make_edits(ref,left.pos+anchor_size,right.pos,
                      r.seq.substr(left.q+anchor_size,right.q-left.q-anchor_size),
                      std::string_view(r.qual).substr(left.q+anchor_size,right.q-left.q-anchor_size));
}
std::vector<Edit> stitch(const std::string& ref,const Read& a,const Clip& l,const Read& b,const Clip& r) {
    if (a.molecule==b.molecule || l.fixed.pos+anchor_size>r.fixed.pos) return {};
    int begin=l.fixed.q+anchor_size;
    int end=r.fixed.q;
    int best=-1,best_offset=0,second=-1;
    std::vector<int> offsets;
    // Probe the overlap from both ends. Low-complexity overlaps may have
    // many equal placements and do not determine the inserted sequence.
    for (int j=0;j<=std::min(end-13,45);j+=6) {
        auto word=std::string_view(b.seq).substr(j,13);
        auto search=std::string_view(a.seq);
        int hits=0;
        for (auto at=search.find(word);at!=search.npos && hits<10;at=search.find(word,at+1),++hits)
            offsets.push_back(int(at)-j);
    }
    std::sort(offsets.begin(),offsets.end());
    offsets.erase(std::unique(offsets.begin(),offsets.end()),offsets.end());
    for (int offset:offsets) {
        int lo=std::max(begin,offset),hi=std::min(int(a.seq.size()),offset+end);
        if (hi-lo<15 || end+offset<=a.aligned_end-3) continue;
        int errors=0;
        for (int i=lo;i<hi;++i) errors+=a.seq[i]!=b.seq[i-offset];
        if (errors>std::max(1,(hi-lo)/17)) continue;
        int score=(hi-lo)-6*errors;
        if (score>best) {second=best;best=score;best_offset=offset;}
        else second=std::max(second,score);
    }
    if (best<16 || (second>=0 && best-second<7)) return {};
    int lo=std::max(begin,best_offset),hi=std::min(int(a.seq.size()),best_offset+end);
    int join=(lo+hi)/2;
    std::string joined=a.seq.substr(begin,join-begin)+b.seq.substr(join-best_offset,end-join+best_offset);
    return make_edits(ref,l.fixed.pos+anchor_size,r.fixed.pos,std::move(joined));
}
}

void clipped_hypotheses(const std::string& ref,const std::vector<Read>& reads,const Tile& tile,
                        std::map<Edit,int>& gaps) {
    std::vector<Clip> left,right;
    std::map<Edit,int> recovered;
    for (int id=0;id<int(reads.size());++id) {
        auto& r=reads[id];
        if (r.mq<4 || r.cleanliness<0.42 || r.aligned_end-r.aligned_start<24) continue;
        for (bool tail:{false,true}) {
            int n=tail ? int(r.seq.size())-r.aligned_end : r.aligned_start;
            if (n<8) continue;
            auto fixed=mapped_anchor(r,ref,tail);
            if (fixed.pos<0) continue;
            Clip clip{id,tail?r.end:r.start,n,tail,fixed};
            for (auto& e:extend_clip(r,ref,clip))
                if (e.pos>=tile.left && e.pos<tile.right) ++recovered[e];
            if (n>=15) (tail?left:right).push_back(clip);
        }
    }
    std::sort(right.begin(),right.end(),[](auto& a,auto& b){return a.cut<b.cut;});
    std::map<Edit,std::vector<uint64_t>> assembly;
    for (auto& l:left) {
        auto begin=std::lower_bound(right.begin(),right.end(),l.cut-65,[](auto& r,int p){return r.cut<p;});
        int attempted=0;
        for (auto it=begin;it!=right.end() && it->cut<=l.cut+max_gap && attempted<24;++it,++attempted) {
            for (auto& e:stitch(ref,reads[l.id],l,reads[it->id],*it)) {
                if (e.pos<tile.left || e.pos>=tile.right) continue;
                auto& ids=assembly[e];
                if (ids.size()<16) {
                    for (int id:{l.id,it->id})
                        if (std::find(ids.begin(),ids.end(),reads[id].molecule)==ids.end())
                            ids.push_back(reads[id].molecule);
                }
            }
        }
    }
    for (auto& [e,n]:recovered) gaps[e]+=n;
    for (auto& [e,ids]:assembly) {
        if (ids.size()>=3 || (ids.size()==2 && e.del+int(e.seq.size())>=8))
            gaps[e]=std::max(gaps[e],int(ids.size()));
    }
}

void bridge_partial_reads(const Region& region,const std::vector<Read>& reads,
                          const std::vector<EdgeSlice>& edges,std::map<std::string,HapSupport>& paths) {
    int reference_size=region.hi-region.lo;
    bool large=reference_size>=24 || std::any_of(region.seeds.begin(),region.seeds.end(),[](const Seed& s){
        return std::max<int>(s.edit.del,s.edit.seq.size())>=12;
    });
    if (!large || reference_size>440 || edges.size()<2) return;
    std::vector<EdgeSlice> sides[2];
    auto length=[&](const EdgeSlice& e) {return e.right?e.cut:int(reads[e.id].seq.size())-e.cut;};
    for (auto e:edges) {
        if (length(e)>=18 && reads[e.id].mq>=4 && reads[e.id].cleanliness>=0.65)
            sides[e.right].push_back(e);
    }
    if (sides[0].empty() || sides[1].empty()) return;
    for (auto& side:sides) {
        std::sort(side.begin(),side.end(),[&](const auto& a,const auto& b){
            return std::make_pair(length(a),reads[a.id].molecule)>std::make_pair(length(b),reads[b.id].molecule);
        });
        if (side.size()>28) side.resize(28);
    }
    struct Support {std::set<uint64_t> left,right; int longest=0;};
    std::map<std::string,Support> joined;
    for (auto l:sides[0]) for (auto r:sides[1]) {
        const auto& a=reads[l.id];const auto& b=reads[r.id];
        if (a.molecule==b.molecule) continue;
        auto prefix=std::string_view(a.seq).substr(l.cut),suffix=std::string_view(b.seq).substr(0,r.cut);
        int n=prefix.size(),m=suffix.size();
        int least=std::max(16,n+m-reference_size-200), most=std::min({n-1,m-1,n+m-reference_size+200});
        int best=0,score=-1000,alternative=-1000;
        for (int overlap=least;overlap<=most;++overlap) {
            int o=n-overlap,errors=0,limit=std::min(4,overlap/15);
            for (int j=0;j<overlap && errors<=limit;++j) errors+=prefix[o+j]!=suffix[j];
            if (errors>limit) continue;
            int value=overlap-8*errors;
            if (value>score) {alternative=score;best=overlap;score=value;}
            else alternative=std::max(alternative,value);
        }
        if (!best || score<16 || (alternative>=14 && score-alternative<10)) continue;
        // Require an overlap with some nonperiodic sequence. The longest
        // of several equivalent repeat overlaps alone cannot size an allele.
        auto match=prefix.substr(n-best);
        bool periodic=false;
        for (int k=1;k<=std::min(12,best/2);++k) {
            int differences=0;
            for (int j=k;j<best && differences<=1;++j) differences+=match[j]!=match[j-k];
            if (differences<=1) {periodic=true;break;}
        }
        if (periodic || match.find('N')!=match.npos) continue;
        std::string hap(prefix);
        for (int j=0;j<best;++j)
            if (uint8_t(b.qual[j])>uint8_t(a.qual[l.cut+n-best+j])) hap[n-best+j]=suffix[j];
        hap.append(suffix.substr(best));
        if (hap.find('N')!=hap.npos) continue;
        auto& seen=joined[hap];
        seen.left.insert(a.molecule);seen.right.insert(b.molecule);
        seen.longest=std::max(seen.longest,best);
    }
    for (auto& [seq,s]:joined) {
        int support=s.left.size()+s.right.size();
        if (support>=3 || (s.longest>=26 && edges.size()<=14))
            paths[seq].rank+=std::min(10.,0.72*support+0.4);
    }
}
