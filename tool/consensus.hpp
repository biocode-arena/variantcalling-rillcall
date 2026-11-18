#pragma once
#include "calibration.hpp"
#include "model.hpp"
#include <map>

struct Slice {int read,first,last,anchor,phase=0;};
struct HapSupport {double rank=0; int observed=0;};
struct Flanks {
    char left='N',left2='N',right='N',right2='N';
    Flanks()=default;
    Flanks(const std::string& ref,int lo,int hi);
};
struct RunString {
    std::string bases;
    std::vector<int> cut;
    std::vector<uint8_t> quality,mean_quality;
    Flanks flank;
    RunString(std::string_view,std::string_view,Platform,Flanks={});
    int length(int j) const {return cut[j+1]-cut[j];}
};
double path_cost(std::string_view read,std::string_view qual,const RunString& runs,
                 const std::string& hap,const RunString& target,const RunEmission&,bool reverse,
                 Platform,const Repeat&);
void consensus_paths(const std::string&,const Region&,const std::vector<Read>&,const std::vector<Slice>&,
                     const std::vector<RunString>&,const RunEmission&,Platform,std::map<std::string,HapSupport>&);
void sequence_consensus(const Region&,const std::vector<Read>&,const std::vector<Slice>&,
                        std::map<std::string,HapSupport>&);
