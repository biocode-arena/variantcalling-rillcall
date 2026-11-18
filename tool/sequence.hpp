#pragma once
#include "caller.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <string_view>
#include <tuple>

constexpr char dna[] = "ACGT";
inline int base(char b) { return b=='A' ? 0 : b=='C' ? 1 : b=='G' ? 2 : b=='T' ? 3 : -1; }
struct Edit {
    int pos, del;
    std::string seq;
    bool operator<(const Edit& b) const {
        return std::tie(pos,del,seq)<std::tie(b.pos,b.del,b.seq);
    }
};
struct Seed {
    Edit edit;
    int end, count;
};
struct Region {
    int lo, hi;
    std::vector<Seed> seeds;
};
struct Repeat {
    int period=0, span=0;
    char unit=0;
    int start=-1;
};
Edit normalize_gap(const std::string&, int pos, int len, std::string seq);
int stable_cut(const std::string&, int p, bool right);
std::vector<Edit> align_edits(int offset, const std::string& reference, const std::string& allele);
int equivalent_end(const std::string&, const Edit&);
Repeat repeat_context(const std::string&, int lo, int hi, const std::vector<Seed>&);
int projection(const Read&, int p, bool approximate=false);
int boundary(const Read&, const std::string&, int p, bool right, int& reliability);
Call compose(const std::string&, int, int, std::string, std::string, int, int);
std::vector<Call> decompose(const std::string&, int, int, const std::string&, const std::string&, int, int);
