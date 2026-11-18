#pragma once
#include "tandem.hpp"

struct RunReading {
    int length, context, quality_bin;
    uint8_t mean_quality;
};
int context5(const std::string&, int position);
int quality_bin(uint8_t q);
int run_quality_bin(double quality,Platform);
uint8_t measured_quality(double quality);
int run_context(int base,int left,int right,int left2,int right2,bool reverse);
bool measure_run(const Read&, const std::string&, int start, int length, Platform,
                 RunReading&, bool rescue);
int run_lower_bound(const Read&,const std::string&,int start,int length,RunReading&);

struct RunEmission {
    std::vector<float> runs, detailed_runs, run_quality;
    double probability(int allele_length,const RunReading&) const;
};
class Calibration {
    std::vector<float> bases;
    RunEmission all_runs;
    std::array<RunEmission,2> held_out;
    std::unordered_map<int,int> sampled_runs;
public:
    static constexpr int lengths=37, radius=20, deltas=2*radius+1;
    static constexpr int run_classes=64, run_q=5, base_q=6;
    TandemModel tandem;
    int typical_depth=30;
    void train(const std::string&, const Bam&, const std::vector<Tile>&, int threads);
    double base_prob(int kmer, int truth, int obs, int qbin, bool reverse) const;
    const RunEmission& run_model(int position) const;
    double run_prob(int allele_length,const RunReading& o) const {return all_runs.probability(allele_length,o);}
};
