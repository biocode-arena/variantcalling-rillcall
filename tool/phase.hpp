#pragma once
#include "model.hpp"
class Placement;

class PhaseMap {
    struct Marker { int pos, block=0, orientation=0; };
    struct Tag { int marker, bit; };
    std::vector<Marker> markers;
    std::vector<std::vector<Tag>> molecules;
    std::vector<int> molecule_index;
    Platform platform=Platform::Illumina;
public:
    void build(const std::string&, const std::vector<Read>&, const std::vector<Seed>&,
               const std::vector<int>&, const std::vector<std::vector<int>>&, int left, int bin_width, Platform,const Placement&);
    void annotate(std::vector<Observation>& obs, int lo, int hi) const;
};
