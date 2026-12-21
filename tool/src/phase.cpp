// Read-based phasing. Confident heterozygous substitutions are chained through
// the reads that cover several of them; every read then gets a haplotype label.
#include <algorithm>
#include <cmath>

#include "caller.hpp"

namespace cs {

namespace {

struct Site {
    int pos;
    uint8_t alt;
    int phase = 0;   // +1 alternate on haplotype one, -1 on haplotype two, 0 unused
    int block = -1;
};

struct Observation {
    int site, read;
    float value;     // signed log odds, positive for the alternate allele
};

}  // namespace

void phaseReads(const Slice& s, ReadSet& rs, const Pileup& pile, const Model& model, const Params&) {
    std::vector<Site> sites;
    for (int i = 0; i < s.size(); i++) {
        const int d = pile.depth[i];
        if (d < 8 || s.ref[i] > 3) continue;
        int best = 0, second = 0;
        for (int b = 1; b < 4; b++)
            if (pile.alt[b][i] > pile.alt[best][i]) best = b;
        for (int b = 0; b < 4; b++)
            if (b != best) second = std::max<int>(second, pile.alt[b][i]);
        const int a = pile.alt[best][i], r = pile.altReverse[best][i];
        if (a < 4 || a < 0.22 * d || a > 0.78 * d || second > 0.1 * d + 1) continue;
        if (a >= 8 && (r == 0 || r == a)) continue;  // one-strand errors
        sites.push_back({i, (uint8_t)best});
    }
    if (sites.size() < 2) return;

    // Observations grouped by read, then indexed by site.
    std::vector<Observation> obs;
    std::vector<size_t> first(rs.reads.size() + 1, 0);
    for (size_t ri = 0; ri < rs.reads.size(); ri++) {
        first[ri] = obs.size();
        const Read& r = rs.reads[ri];
        if (r.mapq < 10) continue;
        const uint8_t *q = &rs.seq[r.seq], *ql = &rs.qual[r.seq];
        const uint32_t* ops = &rs.cigar[r.cigar];
        int64_t p = r.pos - s.origin;
        int i = 0;
        size_t k = std::lower_bound(sites.begin(), sites.end(), p, [](const Site& a, int64_t v) { return a.pos < v; }) - sites.begin();
        for (int c = 0; c < r.nCigar && k < sites.size(); c++) {
            const int len = ops[c] >> 4, op = ops[c] & 15;
            const bool aligned = op == 0 || op == 7 || op == 8;
            if (aligned || op == 2 || op == 3) {
                for (; k < sites.size() && sites[k].pos < p + len; k++) {
                    if (!aligned) continue;
                    const int at = i + (sites[k].pos - p);
                    const uint8_t b = q[at];
                    if (b != sites[k].alt && b != s.ref[sites[k].pos]) continue;
                    const float e = model.error[ql[at]];
                    const float w = std::clamp(std::log((1 - e) / e), 0.0f, 4.0f);
                    if (w > 0.7f) obs.push_back({(int)k, (int)ri, b == sites[k].alt ? w : -w});
                }
                p += len;
            }
            if (0x193 >> op & 1) i += len;
        }
    }
    first[rs.reads.size()] = obs.size();
    std::vector<std::vector<int>> at(sites.size());
    for (size_t o = 0; o < obs.size(); o++) at[obs[o].site].push_back(o);

    // Chain sites from left to right.
    const float kTrust = 6;   // cap of the evidence one read contributes
    const double kLink = 40;  // evidence needed to join a site to a block, about two reads
    std::vector<float> score(rs.reads.size(), 0);
    std::vector<int> home(rs.reads.size(), -1);
    int blocks = 0;
    auto judge = [&](size_t k, bool initial) {
        double vote = 0, mass = 0;
        for (int o : at[k]) {
            const int r = obs[o].read;
            if (home[r] < 0) continue;
            if (!initial && sites[k].block >= 0 && home[r] != sites[k].block) continue;
            double own = initial ? 0 : sites[k].phase * obs[o].value;
            double rest = std::clamp<double>(score[r] - own, -kTrust, kTrust);
            vote += rest * obs[o].value;
            mass += std::abs(rest * obs[o].value);
        }
        return std::make_pair(vote, mass);
    };
    for (size_t k = 0; k < sites.size(); k++) {
        auto [vote, mass] = judge(k, true);
        if (mass < kLink) {
            sites[k].phase = 1;
            sites[k].block = blocks++;
        } else if (std::abs(vote) < 0.6 * mass) {
            continue;  // inconsistent with its neighbours: unlikely to be a true heterozygote
        } else {
            sites[k].phase = vote > 0 ? 1 : -1;
            // The block that most linking reads belong to.
            std::vector<std::pair<int, int>> count;
            for (int o : at[k]) {
                int h = home[obs[o].read];
                if (h < 0) continue;
                auto it = std::find_if(count.begin(), count.end(), [&](auto& c) { return c.first == h; });
                if (it == count.end()) count.push_back({h, 1});
                else it->second++;
            }
            int top = 0;
            for (auto& c : count)
                if (c.second > top) top = c.second, sites[k].block = c.first;
        }
        for (int o : at[k]) {
            const int r = obs[o].read;
            if (home[r] != sites[k].block) {
                if (home[r] >= 0 && std::abs(score[r]) > 4) continue;
                home[r] = sites[k].block;
                score[r] = 0;
            }
            score[r] += sites[k].phase * obs[o].value;
        }
    }

    for (int round = 0; round < 4; round++) {
        // Repair switches: compare the evidence of each read on both sides of
        // every junction between consecutive sites.
        std::vector<double> junction(sites.size() + 1, 0);
        for (size_t r = 0; r < rs.reads.size(); r++) {
            double total = 0, left = 0;
            for (size_t o = first[r]; o < first[r + 1]; o++)
                if (sites[obs[o].site].block == home[r]) total += sites[obs[o].site].phase * obs[o].value;
            int previous = -1;
            for (size_t o = first[r]; o < first[r + 1]; o++) {
                const Site& t = sites[obs[o].site];
                if (t.block != home[r] || !t.phase) continue;
                if (previous >= 0) {
                    double v = std::clamp<double>(left, -kTrust, kTrust) * std::clamp<double>(total - left, -kTrust, kTrust);
                    for (int j = previous + 1; j <= obs[o].site; j++) junction[j] += v;
                }
                left += t.phase * obs[o].value;
                previous = obs[o].site;
            }
        }
        int flip = 1;
        for (size_t k = 0; k < sites.size(); k++) {
            if (junction[k] < -20) flip = -flip;
            sites[k].phase *= flip;
        }
        // Rescore reads, then sites.
        for (size_t r = 0; r < rs.reads.size(); r++) {
            score[r] = 0;
            for (size_t o = first[r]; o < first[r + 1]; o++)
                if (sites[obs[o].site].block == home[r]) score[r] += sites[obs[o].site].phase * obs[o].value;
        }
        for (size_t k = 0; k < sites.size(); k++) {
            if (sites[k].block < 0) continue;
            auto [vote, mass] = judge(k, false);
            if (mass < kLink) continue;
            sites[k].phase = std::abs(vote) < 0.6 * mass ? 0 : vote > 0 ? 1 : -1;
        }
        for (size_t r = 0; r < rs.reads.size(); r++) {
            score[r] = 0;
            for (size_t o = first[r]; o < first[r + 1]; o++)
                if (sites[obs[o].site].block == home[r]) score[r] += sites[obs[o].site].phase * obs[o].value;
        }
    }
    for (size_t r = 0; r < rs.reads.size(); r++) {
        if (home[r] < 0) continue;
        Read& t = rs.reads[r];
        t.block = home[r];
        t.phase = score[r];
        t.vote = rs.votes.size();
        for (size_t o = first[r]; o < first[r + 1]; o++) {
            const Site& site = sites[obs[o].site];
            if (site.block == home[r] && site.phase) rs.votes.push_back({site.pos, site.phase * obs[o].value});
        }
        t.votes = rs.votes.size() - t.vote;
    }
}

}  // namespace cs
