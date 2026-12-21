#include "pairhmm.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace cs {

typedef float VF __attribute__((vector_size(32), aligned(4)));
typedef int32_t VI __attribute__((vector_size(32), aligned(4)));
typedef float VA __attribute__((vector_size(32)));

void HmmBatch::load(const HmmRead* const* reads, int n, const float* error) {
    n_ = n;
    int first = reads[0]->start, last = first;
    for (int l = 0; l < n; l++) {
        first = std::min(first, reads[l]->start);
        last = std::max(last, reads[l]->start + reads[l]->length);
    }
    first_ = first;
    rows_ = last - first;
    emit_.assign((size_t)rows_ * 6 * kLanes, 0.f);
    waiting_.assign((size_t)rows_ * kLanes, 0);
    ends_.assign(rows_, 0);
    for (int l = 0; l < n; l++) {
        const HmmRead& r = *reads[l];
        int at = r.start - first;
        for (int t = 0; t < at; t++) waiting_[t * kLanes + l] = -1;
        for (int i = 0; i < r.length; i++) {
            float e = error[r.qual[i]];
            float* row = &emit_[(size_t)(at + i) * 6 * kLanes];
            for (int b = 0; b < 6; b++) row[b * kLanes + l] = e * (1 / 3.f);
            if (r.seq[i] < 4) row[r.seq[i] * kLanes + l] = 1 - e;
            else
                for (int b = 0; b < 4; b++) row[b * kLanes + l] = 0.25f;
        }
        ends_[at + r.length - 1] |= 1 << l;
    }
}

__attribute__((target_clones("avx2", "default")))
void HmmBatch::run(const HmmHaplotype& hap, int low, int width, float* out) const {
    constexpr float kStart = 1e30f;
    alignas(32) VA m[2 * kHapPad + 2], x[2 * kHapPad + 2];
    const VA zero = {0}, start = zero + kStart;
    for (int c = 0; c <= width; c++) {
        m[c] = c < width ? start : zero;
        x[c] = zero;
    }
    // Column c - 1 of the previous row still feeds the deletion state, so M and
    // the joint gap mass of the previous row are kept in place.
    VA d[2 * kHapPad + 2];
    for (int c = 0; c <= width; c++) d[c] = zero;
    const int maxColumn = hap.length + kHapPad - 1;
    for (int t = 0; t < rows_; t++) {
        const float* emit = &emit_[(size_t)t * 6 * kLanes];
        const VI wait = *(const VI*)&waiting_[(size_t)t * kLanes];
        VA leftM = zero, leftD = zero;
        for (int c = 0; c < width; c++) {
            int j = std::clamp(first_ + t + low + c, -kHapPad + 1, maxColumn) + kHapPad;
            const VF& e = *(const VF*)(emit + hap.base[j] * kLanes);
            float oi = hap.openIns[j], od = hap.openDel[j], ex = hap.extend[j];
            float stay = 1 - hap.openIns[j - 1] - od, close = 1 - hap.extend[j - 1];
            VA nm = e * (m[c] * stay + (x[c] + d[c]) * close);
            VA nx = m[c + 1] * oi + x[c + 1] * ex;
            VA nd = leftM * od + leftD * ex;
            nm = (VA)(((VI)start & wait) | ((VI)nm & ~wait));
            nx = (VA)((VI)nx & ~wait);
            nd = (VA)((VI)nd & ~wait);
            m[c] = nm;
            x[c] = nx;
            d[c] = nd;
            leftM = nm;
            leftD = nd;
        }
        if (ends_[t]) {
            VA sum = zero;
            for (int c = 0; c < width; c++) sum += m[c] + x[c];
            for (int l = 0; l < n_; l++)
                if (ends_[t] >> l & 1) out[l] = sum[l] > 1e-37f ? std::log(sum[l]) - 69.0775528f : -160.f;
        }
    }
}

}  // namespace cs
