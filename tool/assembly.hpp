#pragma once
#include "consensus.hpp"
#include <map>

// Add short indel hypotheses reconstructed from anchored clipped reads.
// Support counts nominate paths. The genotype step re-examines templates.
void clipped_hypotheses(const std::string&,const std::vector<Read>&,const Tile&,
                        std::map<Edit,int>&);
struct EdgeSlice {int id,cut; bool right;};
void bridge_partial_reads(const Region&,const std::vector<Read>&,const std::vector<EdgeSlice>&,
                          std::map<std::string,HapSupport>&);
