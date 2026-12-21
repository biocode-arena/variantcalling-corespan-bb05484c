// Banded forward pair-HMM evaluating eight reads at a time against a haplotype.
#pragma once
#include <cstdint>
#include <vector>

namespace cs {

constexpr int kLanes = 8;
constexpr int kHapPad = 80;  // sentinel columns on both sides of a haplotype

struct HmmHaplotype {
    // All arrays carry kHapPad sentinels on each side.
    std::vector<uint8_t> base;
    std::vector<float> openIns, openDel, extend;
    int length = 0;
};

struct HmmRead {
    const uint8_t* seq;
    const uint8_t* qual;
    int length;
    int start;  // expected haplotype column of the first base
};

// Up to eight reads transposed onto a shared diagonal frame.
class HmmBatch {
public:
    void load(const HmmRead* const* reads, int n, const float* error);
    // Natural-log likelihoods for band columns [low, low + width).
    void run(const HmmHaplotype& hap, int low, int width, float* out) const;

private:
    int n_ = 0, first_ = 0, rows_ = 0;
    std::vector<float> emit_;        // rows x 6 bases x lanes
    std::vector<int32_t> waiting_;   // lane masks: read not started yet
    std::vector<uint8_t> ends_;      // bit per lane ending at the row
};

}  // namespace cs
