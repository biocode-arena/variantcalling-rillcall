#pragma once
#include "sequence.hpp"

int repeat_family(std::string_view motif,bool reverse=false);
struct CopyReading {uint8_t count; bool reverse;};
struct TandemSite {
    int family[2],copies;
    std::vector<CopyReading> observed;
};
void sample_tandems(const std::string&,const std::vector<Read>&,const std::vector<std::vector<int>>& bins,
                    int lo,int hi,Platform,std::vector<TandemSite>&);
class TandemModel {
    static constexpr int families=64,lengths=32,radius=8,deltas=17;
    std::array<float,families*lengths*deltas> probability{};
public:
    void fit(const std::vector<TandemSite>&,Platform);
    double emission(int family,int truth,int observed) const;
};
