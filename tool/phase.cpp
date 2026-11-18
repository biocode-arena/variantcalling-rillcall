#include "phase.hpp"
#include "placement.hpp"
#include <numeric>
#include <unordered_map>

namespace {
struct Forest {
    std::vector<int> parent, flip, size;
    explicit Forest(int n):parent(n),flip(n),size(n,1) {std::iota(parent.begin(),parent.end(),0);}
    int root(int x) {
        if (parent[x]==x) return x;
        int old=parent[x], head=root(old);
        flip[x]^=flip[old];
        return parent[x]=head;
    }
    void join(int x,int y,int sign) {
        int a=root(x), b=root(y);
        if (a==b) return;
        if (size[a]<size[b]) std::swap(a,b);
        parent[b]=a; flip[b]=flip[x]^flip[y]^sign; size[a]+=size[b];
    }
};
}
void PhaseMap::build(const std::string& ref, const std::vector<Read>& reads, const std::vector<Seed>& seeds,
                     const std::vector<int>& depth, const std::vector<std::vector<int>>& bins,
                     int left,int bin_width,Platform pl,const Placement& placement) {
    platform=pl;
    bool short_read=pl==Platform::Illumina;
    std::unordered_map<uint64_t,int> molecule_ids;
    std::vector<std::pair<int,int>> seen;
    for (auto& seed:seeds) {
        auto& e=seed.edit;
        if (e.del!=1 || e.seq.size()!=1) continue;
        int pos=e.pos,n=depth[pos-left];
        if (seed.count<2 || seed.count<0.19*n || n-seed.count<0.19*n || n>250) continue;
        if (!markers.empty() && markers.back().pos==pos) continue;
        int counts[3]{},placed[3]{};
        bool ambiguous=placement.ambiguous(pos);
        double risk[2]{};
        seen.clear();
        for (int id:bins[(pos-left)/bin_width]) {
            auto& r=reads[id];
            if (r.mq<8 || r.cleanliness<0.56 || ((r.flags&2048) && std::min(pos-r.start,r.end-1-pos)<45)) continue;
            int q=projection(r,pos);
            if (q<0 || uint8_t(r.qual[q])<(short_read?18:9)) continue;
            int bit=r.seq[q]==e.seq[0]?1:r.seq[q]==ref[pos]?0:2;
            ++counts[bit];
            if (ambiguous && placement.probability(r,id,pos,pos+1)<0.18) ++placed[bit];
            if (bit<2) {seen.emplace_back(id,bit); risk[bit]+=r.origin_risk;}
        }
        int c=counts[0]+counts[1];
        if (ambiguous && std::min(placed[0],placed[1])<std::max(2,int(0.17*(placed[0]+placed[1])))) continue;
        if (std::min(counts[0],counts[1])<std::max((short_read && c<=16)?2:3,int(c*.22)) ||
            counts[2]>std::max(1,c/9)) continue;
        if (std::abs(risk[1]/counts[1]-risk[0]/counts[0])>0.23) continue;
        int index=markers.size();
        markers.push_back({pos});
        for (auto [id,bit]:seen) {
            auto [it,added]=molecule_ids.emplace(reads[id].molecule,molecules.size());
            if (added) molecules.emplace_back();
            auto& tags=molecules[it->second];
            if (!tags.empty() && tags.back().marker==index) {
                if (tags.back().bit!=bit) tags.pop_back();
            } else tags.push_back({index,bit});
        }
    }
    if (markers.empty()) return;
    molecule_index.assign(reads.size(),-1);
    for (size_t i=0;i<reads.size();++i) {
        auto it=molecule_ids.find(reads[i].molecule);
        if (it!=molecule_ids.end()) molecule_index[i]=it->second;
    }
    std::unordered_map<uint64_t,std::array<int,2>> edges;
    for (auto& list:molecules) {
        for (int j=0;j<int(list.size());++j) for (int i=j-1;i>=std::max(0,j-6);--i) {
            int a=list[i].marker,b=list[j].marker;
            if (markers[b].pos-markers[a].pos>(short_read?1200:55000)) break;
            ++edges[uint64_t(a)<<32 | uint32_t(b)][list[i].bit^list[j].bit];
        }
    }
    struct Edge {int score,a,b,flip;};
    std::vector<Edge> links;
    for (auto [pair,counts]:edges) {
        int major=std::max(counts[0],counts[1]), minor=std::min(counts[0],counts[1]);
        if (major<2 || major<3*minor+1) continue;
        int support=major-2*minor;
        links.push_back({support,int(pair>>32),int(uint32_t(pair)),counts[1]>counts[0]});
    }
    std::sort(links.begin(),links.end(),[](auto& a,auto& b){
        return std::tie(a.score,a.a,a.b)>std::tie(b.score,b.a,b.b);
    });
    Forest forest(markers.size());
    for (auto edge:links) forest.join(edge.a,edge.b,edge.flip);
    for (size_t i=0;i<markers.size();++i) {
        markers[i].block=forest.root(i); markers[i].orientation=forest.flip[i];
    }
}
void PhaseMap::annotate(std::vector<Observation>& obs, int lo,int hi) const {
    if (markers.empty()) return;
    bool short_read=platform==Platform::Illumina;
    int mid=(lo+hi)/2, radius=short_read?1200:55000;
    // The candidate interval contributes no votes to its own genotype.
    int guard=short_read?0:5;
    int best=-1,distance=radius+1;
    auto it=std::lower_bound(markers.begin(),markers.end(),lo-guard,[](auto& m,int p){return m.pos<p;});
    if (it!=markers.begin()) {
        auto& m=it[-1]; distance=mid-m.pos;
        if (distance<=radius) best=m.block;
    }
    auto next=std::lower_bound(it,markers.end(),hi+guard,[](auto& m,int p){return m.pos<p;});
    if (next!=markers.end() && next->pos-mid<std::min(radius+1,distance)) best=next->block;
    if (best<0) return;
    for (auto& o:obs) {
        int id=molecule_index[o.read];
        if (id<0) continue;
        int votes=0;
        for (auto tag:molecules[id]) {
            auto& m=markers[tag.marker];
            if (m.block!=best || std::abs(mid-m.pos)>radius || (m.pos>=lo-guard && m.pos<hi+guard)) continue;
            votes+=(tag.bit^m.orientation) ? 1:-1;
        }
        o.phase=std::clamp(votes,-3,3);
    }
}
