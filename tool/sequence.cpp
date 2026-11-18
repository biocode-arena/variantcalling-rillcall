#include "sequence.hpp"
#include <limits>

Edit normalize_gap(const std::string& ref, int pos, int len, std::string seq) {
    int old = pos;
    if (len) {
        while (pos>0 && ref[pos-1]==ref[pos+len-1]) --pos;
    } else {
        int size=seq.size(), last=size-1;
        while (pos>0 && ref[pos-1]==seq[last]) {
            --pos;
            if (--last<0) last=size-1;
        }
        if (pos!=old) std::rotate(seq.begin(),seq.begin()+((last+1)%size),seq.end());
    }
    return {pos,len,std::move(seq)};
}
Call compose(const std::string& ref, int pos, int end, std::string a, std::string b, int dp, int qual) {
    std::string r = ref.substr(pos,end-pos);
    while (!r.empty() && !a.empty() && !b.empty() && r.back()==a.back() && r.back()==b.back()) {
        r.pop_back(); a.pop_back(); b.pop_back();
    }
    if (r.empty() || a.empty() || b.empty()) {
        if (pos>0) {
            char anchor=ref[--pos];
            r.insert(r.begin(),anchor); a.insert(a.begin(),anchor); b.insert(b.begin(),anchor);
            while (pos>0 && r.back()==a.back() && r.back()==b.back()) {
                char c = ref[--pos];
                r.pop_back(); a.pop_back(); b.pop_back();
                r.insert(r.begin(),c); a.insert(a.begin(),c); b.insert(b.begin(),c);
            }
        } else {
            char c=ref[r.size()]; r+=c; a+=c; b+=c;
        }
    }
    size_t n=0;
    while (n+1<std::min({r.size(),a.size(),b.size()}) && r[n]==a[n] && r[n]==b[n]) ++n;
    if (n) { pos+=n; r.erase(0,n); a.erase(0,n); b.erase(0,n); }
    if (a==b) return {pos,dp,qual,r,a,"1/1"};
    if (a==r || b==r) return {pos,dp,qual,r,a==r ? b : a,"0/1"};
    if (b<a) std::swap(a,b);
    return {pos,dp,qual,r,a+","+b,"1/2"};
}
int equivalent_end(const std::string& ref, const Edit& e) {
    if (e.del && !e.seq.empty()) return e.pos+e.del;
    int length=e.del ? e.del : int(e.seq.size());
    std::string_view unit = e.del ? std::string_view(ref).substr(e.pos,e.del) : std::string_view(e.seq);
    int k=e.pos+e.del;
    for (int i=0; k<int(ref.size()) && k<e.pos+e.del+512 && ref[k]==unit[i]; ++k)
        if (++i==length) i=0;
    return k;
}
Repeat repeat_context(const std::string& ref, int lo, int hi, const std::vector<Seed>& seeds) {
    Repeat best;
    for (const Seed& seed : seeds) {
        auto& e=seed.edit;
        if (e.pos<lo || seed.end>hi) continue;
        if ((!e.seq.empty() && e.del) || (!e.del && e.seq.empty())) continue;
        std::string_view unit=e.del ? std::string_view(ref).substr(e.pos,e.del) : std::string_view(e.seq);
        int period=1;
        for (;period<=std::min<int>(12,unit.size());++period) {
            if (int(unit.size())%period==0 && unit.substr(period)==unit.substr(0,unit.size()-period)) break;
        }
        if (period>12 || period>int(unit.size())) continue;
        int span=seed.end-e.pos;
        if (span>best.span || (span==best.span && period<best.period)) best={period,span,unit[0],e.pos};
    }
    return best;
}
int projection(const Read& r, int p, bool approximate) {
    if (p<r.start) return approximate ? r.aligned_start+(p-r.start) : -1;
    if (p>=r.end) return approximate ? r.aligned_end+(p-r.end) : -1;
    auto it=std::upper_bound(r.segments.begin(),r.segments.end(),p,[](int p,const Segment& s){return p<s.pos;});
    if (it==r.segments.begin()) return -1;
    --it;
    if (!it->op && p<it->pos+it->length) return it->query+(p-it->pos);
    return approximate ? it->query : -1;
}
// Locate a cut between two reference bases. Only sequence on the outside
// of the interval is used as an anchor; this admits an unseen insertion.
int stable_cut(const std::string& ref,int p,bool right) {
    constexpr int k=10;
    for (int step=0;step<=64;++step) {
        int cut=p+(right?step:-step);
        int at=right?cut:cut-k;
        if (at<0 || at+k>int(ref.size())) break;
        int lo=std::max(0,at-95), hi=std::min(int(ref.size()),at+k+95);
        auto seq=std::string_view(ref), word=seq.substr(at,k);
        auto nearby=seq.substr(lo,hi-lo);
        size_t hit=nearby.find(word);
        if (hit==size_t(at-lo) && nearby.find(word,hit+1)==nearby.npos) return cut;
    }
    return p;
}
int boundary(const Read& r, const std::string& ref, int p, bool right, int& reliability) {
    int mapped=projection(r,right?p:p-1);
    int expected=projection(r,right?p:p-1,true)+(right?0:1);
    if (expected < -180 || expected>int(r.seq.size())+180) return -1;
    const int k=10, n=r.seq.size();
    int refpos=right?p:p-k, offset=right?0:-k;
    if (refpos<0 || refpos+k>int(ref.size())) return -1;
    int predicted=expected+offset;
    if (predicted>=0 && predicted+k<=n && !r.seq.compare(predicted,k,ref,refpos,k)) {
        reliability=3;
        return expected;
    }
    // A CIGAR projection with a single flank mismatch is usually
    // better than moving the anchor to a second copy of a short repeat.
    if (mapped>=0 && predicted>=0 && predicted+k<=n) {
        int different=0;
        for (int j=0;j<k;++j) different+=r.seq[predicted+j]!=ref[refpos+j];
        if (different<=1) { reliability=2; return expected; }
    }
    int radius=std::min(n,150);
    int first=std::max(0,predicted-radius), last=std::min(n-k,predicted+radius);
    int best=-1,dist=1000000;
    double top=-1e80;
    if (last>=first) {
        auto query=std::string_view(r.seq);
        for (int extension:{0,5,13}) {
            int step=right?extension:-extension;
            int f=std::max(0,first+step),z=std::min(n-k,last+step);
            if (f>z || refpos+step<0 || refpos+step+k>int(ref.size())) continue;
            auto search=query.substr(f,z-f+k);
            auto needle=std::string_view(ref).substr(refpos+step,k);
            for (auto i=search.find(needle);i!=search.npos;i=search.find(needle,i+1)) {
                int cut=f+int(i)-offset-step;
                int span=right?std::min({24,n-cut,int(ref.size())-p}):std::min({24,cut,p});
                if (cut<0 || cut>n || span<k) continue;
                int errors=0,near_errors=0;
                for (int j=0;j<span;++j) {
                    int shift=right?j:-j-1;
                    if (r.seq[cut+shift]!=ref[p+shift]) {++errors;near_errors+=j<7;}
                }
                if (near_errors>2 || errors>std::max(2,span/4)) continue;
                int d=std::abs(cut-expected);
                double score=span-3.0*errors-1.2*near_errors-0.035*d;
                if (score>top || (score==top && d<dist)) {top=score;best=cut;dist=d;}
            }
        }
    }
    if (best>=0) {reliability=dist<10 || top>=13 ? 2:1;return best;}
    if (mapped>=0 && expected>=0 && expected<=n) {
        int flank=right?n-expected:expected;
        if (flank>=3) {reliability=1; return expected;}
    }
    return -1;
}

std::vector<Edit> align_edits(int offset, const std::string& r, const std::string& h) {
    int n=r.size(), m=h.size();
    if (r==h) return {};
    // Trim unique common sequence before aligning the actual difference.
    int first=0;
    int rn=n, hn=m;
    while (rn>first && hn>first && r[rn-1]==h[hn-1]) {--rn;--hn;}
    while (first<rn && first<hn && r[first]==h[first]) ++first;
    if (rn==first || hn==first || (rn-first==1 && hn-first==1))
        return {{offset+first,rn-first,h.substr(first,hn-first)}};
    int a=rn-first,b=hn-first,stride=b+1;
    // Keep the scores in rolling rows. Two extension bits and the
    // cheapest ending state are sufficient to trace the affine alignment.
    thread_local std::vector<int> row,vertical;
    thread_local std::vector<uint8_t> trace;
    row.resize(stride); vertical.assign(stride,1000000);
    trace.resize((a+1)*stride);
    row[0]=0;trace[0]=0;
    for (int j=1;j<=b;++j) {row[j]=5+j;trace[j]=2|(j>1?8:0);}
    for (int i=1;i<=a;++i) {
        int diag=row[0],horizontal=1000000;
        row[0]=i+5;trace[i*stride]=1|(i>1?4:0);
        for (int j=1;j<=b;++j) {
            int above=row[j],left=row[j-1];
            int ve=vertical[j]+1,he=horizontal+1;
            uint8_t directions=(ve<above+6?4:0)|(he<left+6?8:0);
            vertical[j]=std::min(ve,above+6);
            horizontal=std::min(he,left+6);
            int aligned=diag+(r[first+i-1]!=h[first+j-1]?4:0);
            row[j]=std::min({aligned,vertical[j],horizontal});
            trace[i*stride+j]=directions|(row[j]==aligned?0:row[j]==vertical[j]?1:2);
            diag=above;
        }
    }
    int i_end=a,j_end=b,state=trace[a*stride+b]&3;
    std::vector<int> path;
    while (i_end || j_end) {
        unsigned bits=trace[i_end*stride+j_end];
        path.push_back(state);
        bool extended=(state==1 && (bits&4)) || (state==2 && (bits&8));
        i_end-=state!=2;j_end-=state!=1;
        if (!extended) state=trace[i_end*stride+j_end]&3;
    }
    std::reverse(path.begin(),path.end());
    std::vector<Edit> edits;
    int i=first,j=first;
    for (size_t k=0;k<path.size();) {
        int op=path[k];
        if (!op) {
            if (r[i]!=h[j]) edits.push_back({offset+i,1,h.substr(j,1)});
            ++i; ++j; ++k; continue;
        }
        size_t e=k+1;
        while (e<path.size() && path[e]==op) ++e;
        int len=e-k;
        if (op==1) {edits.push_back({offset+i,len,""}); i+=len;}
        else {edits.push_back({offset+i,0,h.substr(j,len)}); j+=len;}
        k=e;
    }
    return edits;
}
std::vector<Call> decompose(const std::string& ref, int lo, int hi, const std::string& a,
                            const std::string& b, int dp, int quality) {
    const auto r=ref.substr(lo,hi-lo);
    auto u=align_edits(lo,r,a), v=align_edits(lo,r,b);
    struct Piece {int start,end; size_t u0,u1,v0,v1; Call call;};
    std::vector<Piece> pieces;
    auto render=[&](Piece& piece) {
        auto allele=[&](const std::vector<Edit>& edits,size_t l,size_t h) {
            std::string out;
            int p=piece.start;
            for (size_t i=l;i<h;++i) {
                out+=ref.substr(p,edits[i].pos-p);out+=edits[i].seq;
                p=edits[i].pos+edits[i].del;
            }
            return out+ref.substr(p,piece.end-p);
        };
        piece.call=compose(ref,piece.start,piece.end,allele(u,piece.u0,piece.u1),
                           allele(v,piece.v0,piece.v1),dp,quality);
    };
    size_t i=0,j=0;
    while (i<u.size() || j<v.size()) {
        size_t ia=i,jb=j;
        int start=std::min(i<u.size()?u[i].pos:hi+1,j<v.size()?v[j].pos:hi+1),end=start;
        do {
            size_t old_i=i,old_j=j;
            while (i<u.size() && (u[i].pos==start || u[i].pos<end)) {
                end=std::max(end,u[i].pos+u[i].del);++i;
            }
            while (j<v.size() && (v[j].pos==start || v[j].pos<end)) {
                end=std::max(end,v[j].pos+v[j].del);++j;
            }
            if (old_i==i && old_j==j) break;
        } while (true);
        Piece next{start,end,ia,i,jb,j,{}};
        render(next);
        // Left normalization through a repeat can cause records that were
        // originally disjoint to overlap. Replay just that connected group.
        while (!pieces.empty()) {
            const auto& prev=pieces.back();
            if (prev.call.pos+int(prev.call.ref.size())<=next.call.pos) break;
            next.start=prev.start;next.u0=prev.u0;next.v0=prev.v0;
            pieces.pop_back();render(next);
        }
        pieces.emplace_back(std::move(next));
    }
    std::vector<Call> calls;
    for (auto& p:pieces) calls.emplace_back(std::move(p.call));
    return calls;
}
