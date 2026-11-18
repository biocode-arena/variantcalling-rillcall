#pragma once
#include "sequence.hpp"

constexpr int AlleleLimit=8;
struct Observation {
    int read;
    std::array<double,AlleleLimit> lik{};
    int phase=0,span_limit=0;
    double foreign=-1;
};
struct Genotype {
    int a=0,b=0,quality=0,depth=0;
    double margin=0;
};
double mapping_noise(const Read&, Platform);
double mismatch_cost(const Read&, int q, Platform);
double gap_cost(Platform, const Repeat&, int length);
double alignment_cost(std::string_view obs, std::string_view hap, std::string_view qual,
                      Platform, const Repeat&);
double prefix_cost(std::string_view read, std::string_view hap, std::string_view qual,
                   Platform, const Repeat&);
Genotype infer(std::vector<Observation>&, const std::vector<Read>&, int nalleles,
               Platform, bool indel, const Repeat&, double prior_offset, int typical_depth, const double* allele_prior=nullptr,
               const int* allele_length=nullptr);
