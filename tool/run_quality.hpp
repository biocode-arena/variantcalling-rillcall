#pragma once
#include <vector>

// Each reference locus can supply two independent strand summaries.
struct QualityMoments {
    double n=0,total=0,squares=0,within=0,degrees=0;
    void add(double q) {++n;total+=q;squares+=q*q;}
    void add_locus(const QualityMoments&);
};
std::vector<float> fit_run_quality(const std::vector<QualityMoments>&,int lengths);
