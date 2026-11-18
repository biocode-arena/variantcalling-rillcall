#pragma once
#include "io.hpp"

struct Call {
    int pos, depth, quality;
    std::string ref, alt, gt;
};
struct Tile { int lo, hi, left, right; std::vector<Chunk> ranges; };

class Calibration;
std::vector<Call> call_tile(const std::string& ref, const Bam& bam, const Tile& tile, const Calibration& calibration);
