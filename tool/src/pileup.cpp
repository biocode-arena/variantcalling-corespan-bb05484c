#include <algorithm>
#include <cstring>

#include "caller.hpp"

namespace cs {

void Pileup::build(const Slice& s, const ReadSet& rs, const Params& prm) {
    const int n = s.size();
    const uint8_t* ref = s.ref.data();
    depth.assign(n + 1, 0);
    clip.assign(n + 1, 0);
    for (int b = 0; b < 4; b++) {
        alt[b].assign(n, 0);
        altReverse[b].assign(n, 0);
    }
    indels.clear();
    for (size_t ri = 0; ri < rs.reads.size(); ri++) {
        const Read& r = rs.reads[ri];
        const uint8_t *q = &rs.seq[r.seq], *ql = &rs.qual[r.seq];
        const uint32_t* ops = &rs.cigar[r.cigar];
        int64_t p = r.pos - s.origin;
        int i = 0;
        const bool rev = r.reverse();
        for (int k = 0; k < r.nCigar; k++) {
            int len = ops[k] >> 4, op = ops[k] & 15;
            if (op == 0 || op == 7 || op == 8) {
                int64_t a = std::max<int64_t>(p, 0), b = std::min<int64_t>(p + len, n);
                if (a < b) {
                    depth[a]++;
                    depth[b]--;
                    const uint8_t *x = q + i + (a - p), *y = ref + a;
                    int m = b - a, t = 0;
                    auto check = [&](int u) {
                        if (x[u] != y[u] && x[u] < 4 && ql[i + (a - p) + u] >= prm.minBaseQ) {
                            alt[x[u]][a + u]++;
                            if (rev) altReverse[x[u]][a + u]++;
                        }
                    };
                    for (; t + 8 <= m; t += 8) {
                        uint64_t u, v;
                        memcpy(&u, x + t, 8);
                        memcpy(&v, y + t, 8);
                        if (u != v)
                            for (int w = t; w < t + 8; w++) check(w);
                    }
                    for (; t < m; t++) check(t);
                }
                p += len;
                i += len;
            } else if (op == 1) {
                if (p > 0 && p < n && k > 0 && k + 1 < r.nCigar) {
                    IndelEvent e{(int)p, len, 0, (int)ri, (int)p, (int)p, i, 0, r.cigar + k};
                    // Slide the insertion through equivalent placements.
                    int lo = p, rot = 0;
                    while (lo > 0 && ref[lo - 1] == q[i + ((len - 1 - rot) % len + len) % len]) lo--, rot = (rot + 1) % len;
                    int hi = p, r2 = 0;
                    while (hi < n && ref[hi] == q[i + r2]) hi++, r2 = (r2 + 1) % len;
                    uint64_t h = 7;
                    for (int u = 0; u < len; u++) h = h * 1000003 + q[i + ((u - rot) % len + len) % len] + 1;
                    e.key = h;
                    e.pos = e.low = lo;
                    e.high = hi;
                    e.rotation = rot;
                    indels.push_back(e);
                }
                i += len;
            } else if (op == 2) {
                if (p > 0 && p + len < n && k > 0 && k + 1 < r.nCigar) {
                    depth[p]++;
                    depth[p + len]--;
                    int lo = p, hi = p + len;
                    while (lo > 0 && ref[lo - 1] == ref[lo - 1 + len]) lo--;
                    while (hi < n && ref[hi] == ref[hi - len]) hi++;
                    indels.push_back({lo, -len, 0, (int)ri, lo, hi, 0, 0, r.cigar + k});
                }
                p += len;
            } else if (op == 3) {
                p += len;
            } else if (op == 4) {
                if (len >= 8 && p >= 0 && p <= n) {
                    int64_t sum = 0;
                    for (int u = 0; u < len; u++) sum += ql[i + u];
                    if (sum >= 20 * len) clip[p]++;
                }
                i += len;
            }
        }
    }
    for (int i = 1; i <= n; i++) depth[i] += depth[i - 1];
    std::sort(indels.begin(), indels.end(), [](const IndelEvent& a, const IndelEvent& b) {
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.length != b.length) return a.length < b.length;
        if (a.key != b.key) return a.key < b.key;
        return a.read < b.read;
    });
}

void calibrate(const Slice& s, const ReadSet& rs, const Pileup& pile, int start, int end, Tech tech, Counts& out) {
    const uint8_t* ref = s.ref.data();
    const int n = s.size();
    // Sites that could be polymorphic do not inform the substitution model.
    const double limit = tech == Tech::Ont ? 0.2 : 0.12;
    std::vector<uint8_t> usable(n, 0);
    for (int i = start; i < end; i++) {
        int d = pile.depth[i], top = 0;
        for (int b = 0; b < 4; b++) top = std::max<int>(top, pile.alt[b][i]);
        out.depthSum += d;
        out.depthSites += d > 0;
        usable[i] = ref[i] < 4 && d >= 8 && top <= std::max(1.0, limit * d);
    }
    std::vector<Tract> tracts;
    findTracts(ref, n, tracts);
    std::vector<int32_t> owner(n, -1);
    std::vector<Tract> loci;
    for (const Tract& t : tracts) {
        if (t.period == 1 && t.end - t.start < 4) continue;
        if (!loci.empty() && t.start < loci.back().end) {  // keep the longer of two overlapping tracts
            if (t.end - t.start <= loci.back().end - loci.back().start) continue;
            for (int i = loci.back().start; i < loci.back().end; i++) owner[i] = -1;
            loci.pop_back();
        }
        for (int i = t.start; i < t.end; i++) owner[i] = loci.size();
        loci.push_back(t);
    }
    struct Tally {
        int span = 0;
        int slip[13] = {0};  // -6..6 units
    };
    std::vector<Tally> tally(loci.size());
    const int anchor = 5;
    for (const Read& r : rs.reads) {
        if (r.mapq < 20) continue;
        const uint8_t *q = &rs.seq[r.seq], *ql = &rs.qual[r.seq];
        const uint32_t* ops = &rs.cigar[r.cigar];
        int64_t p = r.pos - s.origin, alignedEnd = r.end - s.origin;
        if (alignedEnd <= start || p >= end) continue;
        size_t li = std::lower_bound(loci.begin(), loci.end(), p + anchor, [](const Tract& t, int64_t v) { return t.start < v; }) - loci.begin();
        for (; li < loci.size() && loci[li].end + anchor <= alignedEnd; li++) tally[li].span++;
        int i = 0;
        const bool counted = r.name % 3 == 0;  // a third of the reads suffices for base errors
        for (int k = 0; k < r.nCigar; k++) {
            int len = ops[k] >> 4, op = ops[k] & 15;
            if (op == 0 || op == 7 || op == 8) {
                int64_t a = std::max<int64_t>(p, start), b = std::min<int64_t>(p + len, end);
                for (int64_t x = a; counted && x < b; x++) {
                    if (!usable[x]) continue;
                    uint8_t c = q[i + (x - p)];
                    if (c > 3) continue;
                    if (c == ref[x]) out.matches[ql[i + (x - p)]]++;
                    else out.mismatches[ql[i + (x - p)]]++;
                }
                if (a < b) out.plainBases += b - a;
                p += len;
                i += len;
            } else if (op == 1 || op == 2) {
                int64_t e = op == 2 ? p + len : p;
                int l = -1;
                for (int64_t x = std::max<int64_t>(p - 1, 0); x <= std::min<int64_t>(e, n - 1) && l < 0; x++) l = owner[x];
                bool spanning = l >= 0 && loci[l].start - anchor >= r.pos - s.origin && loci[l].end + anchor <= alignedEnd;
                if (l >= 0) {
                    if (spanning) {
                        int per = loci[l].period, units = std::max(1, (len + per / 2) / per);
                        tally[l].slip[6 + std::clamp(op == 1 ? units : -units, -6, 6)]++;
                    }
                } else if (p >= start && p < end && usable[p]) {
                    (op == 1 ? out.plainInsertions : out.plainDeletions)++;
                }
                if (op == 1) i += len;
                else p += len;
            } else if (op == 3) {
                p += len;
            } else if (op == 4) {
                i += len;
            }
        }
    }
    for (size_t l = 0; l < loci.size(); l++) {
        const Tract& t = loci[l];
        Tally& c = tally[l];
        if (t.start < start || t.start >= end || c.span < 8) continue;
        int moved = 0;
        for (int k = 0; k < 13; k++) moved += c.slip[k];
        c.slip[6] = std::max(0, c.span - moved);
        if (!moved) {
            out.quiet[t.period][std::min(t.units(), kMaxUnits)] += c.span;
            out.quietLoci[t.period][std::min(t.units(), kMaxUnits)]++;
            continue;
        }
        Locus x;
        x.period = t.period;
        x.units = std::min(t.units(), kMaxUnits);
        for (int k = 0; k < 13; k++) x.slip[k] = std::min(c.slip[k], 65535);
        out.loci.push_back(x);
    }
}

}  // namespace cs
