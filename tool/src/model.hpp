// Error model shared by calibration, realignment and priors.
#pragma once
#include <cstdint>
#include <vector>

#include "io.hpp"

namespace cs {

// Maximal tandem repeat of a primitive unit.
struct Tract {
    int32_t start, end;
    int32_t period;
    int units() const { return (end - start) / period; }
};

constexpr int kMaxPeriod = 6;
constexpr int kMaxUnits = 40;

// Tandem repeats with at least three units (two and a half for units of 4+ bp).
void findTracts(const uint8_t* s, int n, std::vector<Tract>& out);

constexpr int kSlip = 6;  // largest slip tracked, in repeat units

// Observed repeat length changes of the reads spanning one tract.
struct Locus {
    int8_t period, units;
    uint16_t slip[2 * kSlip + 1];  // -6..6 units relative to the reference
    int32_t copies = 1;            // identical loci are pooled before fitting
};

// Sufficient statistics gathered from the sample itself.
struct Counts {
    double matches[94] = {0}, mismatches[94] = {0};
    double quiet[kMaxPeriod + 1][kMaxUnits + 1] = {{0}};  // spanning reads of tracts without any slip
    double quietLoci[kMaxPeriod + 1][kMaxUnits + 1] = {{0}};
    std::vector<Locus> loci;                              // tracts with at least one slipped read
    double plainBases = 0, plainInsertions = 0, plainDeletions = 0;
    double depthSum = 0, depthSites = 0;
    void add(const Counts& o);
};

// Slip rates vary between loci of the same class; each locus draws one of
// these multipliers with probabilities learned from the sample.
constexpr int kScales = 4;
constexpr double kScale[kScales] = {0.4, 1.0, 2.5, 6.0};

struct Model {
    Tech tech = Tech::Illumina;
    float error[94];
    double insertion[kMaxPeriod + 1][kMaxUnits + 1];  // per read and tract
    double deletion[kMaxPeriod + 1][kMaxUnits + 1];
    double plainInsertion, plainDeletion;             // per base outside tracts
    double multi[kMaxPeriod + 1][kMaxUnits + 1];      // share of slips over one unit
    double scaleWeight[kMaxPeriod + 1][kScales];
    double depth = 30;
    double mostIns = 0.45, mostDel = 0.45;  // ceilings of the slip rates

    void fit(Counts& c, Tech tech);
    void fitSlips(const Counts& c, int period);
    // Probability that a tract is polymorphic in a diploid sample.
    static double mutability(int period, double units);
    // Per-position gap opening and extension probabilities of a haplotype.
    void gaps(const uint8_t* s, int n, float* openIns, float* openDel, float* extend, double scale = 1) const;
};

}  // namespace cs
