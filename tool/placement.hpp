#pragma once
#include "model.hpp"
#include <map>

class Placement {
    struct Tag {int pos,end;float log_ratio;};
    std::vector<std::vector<Tag>> tags;
    std::vector<int> molecule;
    std::vector<uint8_t> mixed;
    std::vector<float> rate_shift;
    int left=0,width=1;
    double evidence(int molecule,int lo,int hi) const;
public:
    void fit(const std::string&,const std::vector<Read>&,const std::vector<std::vector<int>>& bins,
             int tile_left,int bin_width,const std::vector<std::array<uint16_t,4>>&,
             const std::vector<std::array<uint16_t,4>>&,
             const std::map<Edit,int>& gaps,const std::map<Edit,int>& weak_gaps);
    bool ambiguous(int p) const {
        return !mixed.empty() && mixed[std::clamp((p-left)/width,0,int(mixed.size())-1)];
    }
    void annotate(std::vector<Observation>&,const std::vector<Read>&,int lo,int hi) const;
    double probability(const Read&,int read,int lo,int hi) const;
};
