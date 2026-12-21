#include "model.hpp"

#include <algorithm>
#include <cmath>
#include <thread>

namespace cs {

void findTracts(const uint8_t* s, int n, std::vector<Tract>& out) {
    out.clear();
    for (int p = 1; p <= kMaxPeriod; p++) {
        int minLength = p == 1 ? 3 : p <= 3 ? 3 * p : p * 5 / 2;
        for (int x = p; x < n;) {
            if (s[x] != s[x - p] || s[x] > 3) {
                x++;
                continue;
            }
            int a = x - p;
            while (x < n && s[x] == s[x - p] && s[x] < 4) x++;
            if (x - a < minLength) continue;
            bool primitive = true;
            for (int d = 1; d < p && primitive; d++)
                if (p % d == 0) {
                    bool same = true;
                    for (int i = 0; i < p - d && same; i++) same = s[a + i] == s[a + i + d];
                    primitive = !same;
                }
            if (primitive) out.push_back({a, x, p});
        }
    }
    std::sort(out.begin(), out.end(), [](const Tract& a, const Tract& b) {
        return a.start != b.start ? a.start < b.start : a.period < b.period;
    });
}

void Counts::add(const Counts& o) {
    for (int q = 0; q < 94; q++) {
        matches[q] += o.matches[q];
        mismatches[q] += o.mismatches[q];
    }
    for (int p = 1; p <= kMaxPeriod; p++)
        for (int u = 0; u <= kMaxUnits; u++) quiet[p][u] += o.quiet[p][u], quietLoci[p][u] += o.quietLoci[p][u];
    loci.insert(loci.end(), o.loci.begin(), o.loci.end());
    plainBases += o.plainBases;
    plainInsertions += o.plainInsertions;
    plainDeletions += o.plainDeletions;
    depthSum += o.depthSum;
    depthSites += o.depthSites;
}

void Model::fit(Counts& c, Tech t) {
    tech = t;
    if (t == Tech::Ont) mostIns = 0.3, mostDel = 0.6;
    auto order = [](const Locus& a, const Locus& b) {
        if (a.period != b.period) return a.period < b.period;
        if (a.units != b.units) return a.units < b.units;
        return std::lexicographical_compare(a.slip, a.slip + 2 * kSlip + 1, b.slip, b.slip + 2 * kSlip + 1);
    };
    // Bound the cost of noisy platforms, where almost every tract slips: thin
    // crowded classes evenly together with their slip-free tracts.
    int crowd[kMaxPeriod + 1][kMaxUnits + 1] = {{0}}, passed[kMaxPeriod + 1][kMaxUnits + 1] = {{0}};
    constexpr int kEnough = 600;
    for (const Locus& l : c.loci) crowd[l.period][l.units]++;
    for (int p = 1; p <= kMaxPeriod; p++)
        for (int u = 0; u <= kMaxUnits; u++)
            if (crowd[p][u] > kEnough) {
                c.quiet[p][u] *= (double)kEnough / crowd[p][u];
                c.quietLoci[p][u] *= (double)kEnough / crowd[p][u];
            }
    c.loci.erase(std::remove_if(c.loci.begin(), c.loci.end(), [&](const Locus& l) {
        const long long total = crowd[l.period][l.units], i = passed[l.period][l.units]++;
        return total > kEnough && i * kEnough / total == (i + 1) * kEnough / total;
    }), c.loci.end());
    std::sort(c.loci.begin(), c.loci.end(), order);
    size_t used = 0;
    for (size_t i = 0; i < c.loci.size(); i++)
        if (used && !order(c.loci[used - 1], c.loci[i])) c.loci[used - 1].copies += c.loci[i].copies;
        else c.loci[used++] = c.loci[i];
    c.loci.resize(used);
    const double least = t == Tech::Ont ? 1e-3 : t == Tech::HiFi ? 1e-4 : 1e-5;
    for (int q = 0; q < 94; q++) {
        double prior = std::pow(10, -std::max(q, 1) / 10.0), weight = 1000;
        prior = std::max(prior, 1e-4);
        double e = (c.mismatches[q] + prior * weight) / (c.matches[q] + c.mismatches[q] + weight);
        error[q] = std::clamp(e, least, 0.6);
    }
    double start = t == Tech::Illumina ? 1e-5 : t == Tech::HiFi ? 5e-5 : 2e-3;
    plainInsertion = (c.plainInsertions + start * 1e5) / (c.plainBases + 1e5);
    plainDeletion = (c.plainDeletions + start * 1e5) / (c.plainBases + 1e5);
    plainInsertion = std::clamp(plainInsertion, 1e-6, 0.05);
    plainDeletion = std::clamp(plainDeletion, 1e-6, 0.05);
    std::vector<std::thread> pool;
    for (int p = 1; p <= kMaxPeriod; p++) pool.emplace_back([this, &c, p] { fitSlips(c, p); });
    for (auto& w : pool) w.join();
    depth = c.depthSites > 0 ? c.depthSum / c.depthSites : 30;
}

double Model::mutability(int period, double units) {
    static const double slope[] = {0, 0.45, 0.50, 0.45, 0.55, 0.55, 0.55};
    static const double middle[] = {0, 10.5, 8.0, 9.5, 6.0, 6.5, 6.5};
    static const double top[] = {0, 0.55, 0.8, 0.8, 0.8, 0.8, 0.8};
    double x = std::pow(10, slope[period] * (std::min(units, 25.0) - middle[period]));
    return top[period] * x / (1 + x);
}

// Expectation maximisation over the unknown diploid genotype of each tract.
// Slip rates depend on the repeat count of the allele a read comes from: raw
// class estimates shrink towards a log-linear trend fitted to all classes.
void Model::fitSlips(const Counts& c, int p) {
    const int first = p == 1 ? 4 : 2;
    double ins[kMaxUnits + 1], del[kMaxUnits + 1], more = 0.12;
    const double start = tech == Tech::Illumina ? 1e-4 : tech == Tech::HiFi ? 3e-3 : 2e-2;
    for (int u = 0; u <= kMaxUnits; u++) {
        double r = start * std::pow(10, 0.14 * std::max(u - first, 0));
        ins[u] = del[u] = std::min(r, 0.2);
    }
    double prior[kScales] = {0.25, 0.5, 0.2, 0.05};
    for (int round = 0; round < 12; round++) {
        double n[kMaxUnits + 1] = {0}, ni[kMaxUnits + 1] = {0}, nd[kMaxUnits + 1] = {0}, single = 0, multiple = 0;
        // Pseudo-counts keep the multiplier distribution near its start.
        double used[kScales] = {5, 10, 4, 1};
        for (int u = 0; u <= kMaxUnits; u++) {
            if (c.quiet[p][u] <= 0) continue;
            double w[kScales], total = 0, reads = c.quiet[p][u] / c.quietLoci[p][u];
            for (int m = 0; m < kScales; m++) total += w[m] = prior[m] * std::pow(1 - std::min((ins[u] + del[u]) * kScale[m], 0.9), reads);
            const double informative = std::min(1.0, reads * (ins[u] + del[u]));
            for (int m = 0; m < kScales; m++) {
                n[u] += c.quiet[p][u] * kScale[m] * w[m] / total;
                used[m] += c.quietLoci[p][u] * informative * w[m] / total;
            }
        }
        constexpr int kAlleles = 2 * kSlip + 1;
        double fall[kAlleles];
        for (int d = 0; d < kAlleles; d++) fall[d] = std::pow(more, d);
        for (const Locus& l : c.loci) {
            if (l.period != p) continue;
            // Only the reference length and lengths seen in reads can be alleles.
            int alleles[kAlleles], na = 0, seen[kAlleles], ns = 0;
            double reads = 0;
            for (int k = 0; k < kAlleles; k++) {
                if (k == kSlip || l.slip[k]) alleles[na++] = k;
                if (l.slip[k]) seen[ns++] = k;
                reads += l.slip[k];
            }
            while (na > 5) {  // drop the rarest length that is not the reference
                int rare = -1;
                for (int x = 0; x < na; x++)
                    if (alleles[x] != kSlip && (rare < 0 || l.slip[alleles[x]] < l.slip[alleles[rare]])) rare = x;
                for (int x = rare; x + 1 < na; x++) alleles[x] = alleles[x + 1];
                na--;
            }
            double slip[kScales][kAlleles][kAlleles], weight[kScales][kAlleles][kAlleles];
            const double poly = std::clamp(mutability(p, l.units), 1e-4, 0.8);
            const double polyLog = std::log(poly * 0.25), monoLog = std::log(1 - poly);
            double top = -1e300, total = 0;
            for (int m = 0; m < kScales; m++) {
                for (int x = 0; x < na; x++) {
                    const int u = std::clamp(l.units + alleles[x] - kSlip, 0, kMaxUnits);
                    const double pi = std::min(ins[u] * kScale[m], mostIns), pd = std::min(del[u] * kScale[m], mostDel);
                    for (int y = 0; y < ns; y++) {
                        int d = seen[y] - alleles[x];
                        slip[m][x][y] = d == 0 ? 1 - pi - pd : (d > 0 ? pi : pd) * (1 - more) * fall[std::abs(d) - 1] + 1e-5;
                    }
                }
                for (int x = 0; x < na; x++)
                    for (int y = x; y < na; y++) {
                        int away = std::abs(alleles[x] - kSlip) + std::abs(alleles[y] - kSlip);
                        double w = std::log(prior[m]) + (away == 0 ? monoLog : polyLog - 0.9 * (away - 1));
                        for (int k = 0; k < ns; k++) w += l.slip[seen[k]] * std::log(0.5 * (slip[m][x][k] + slip[m][y][k]));
                        weight[m][x][y] = w;
                        top = std::max(top, w);
                    }
            }
            for (int m = 0; m < kScales; m++)
                for (int x = 0; x < na; x++)
                    for (int y = x; y < na; y++) total += weight[m][x][y] = weight[m][x][y] < top - 50 ? 0 : std::exp(weight[m][x][y] - top);
            const int home = std::min<int>(l.units, kMaxUnits);
            const double informative = std::min(1.0, reads * (ins[home] + del[home]));
            for (int m = 0; m < kScales; m++)
                for (int x = 0; x < na; x++)
                    for (int y = x; y < na; y++) {
                        if (weight[m][x][y] == 0) continue;
                        const double w = weight[m][x][y] / total * l.copies;
                        used[m] += w * informative;
                        for (int k = 0; k < ns; k++) {
                            const double px = slip[m][x][k] / (slip[m][x][k] + slip[m][y][k]);
                            for (int side = 0; side < 2; side++) {
                                const int g = alleles[side ? y : x], d = seen[k] - g;
                                const double z = w * l.slip[seen[k]] * (side ? 1 - px : px);
                                const int u = std::clamp(l.units + g - kSlip, 0, kMaxUnits);
                                n[u] += z * kScale[m];
                                if (d > 0) ni[u] += z;
                                if (d < 0) nd[u] += z;
                                if (d) single += z, multiple += (std::abs(d) - 1) * z;
                            }
                        }
                    }
        }
        double all = 0;
        for (double x : used) all += x;
        for (int m = 0; m < kScales; m++) prior[m] = used[m] / all;
        more = std::clamp((multiple + 1.2) / (single + multiple + 10), 0.02, 0.5);
        const double cap = tech == Tech::Illumina ? (p <= 2 ? 0.15 : 0.04) : tech == Tech::HiFi ? (p == 1 ? 0.3 : p == 2 ? 0.15 : 0.05) : (p == 1 ? 0.5 : p == 2 ? 0.2 : 0.1);
        // Weighted log-linear regression of the rate on the repeat count.
        auto smooth = [&](const double* hits, double* rate, double plain, double most) {
            double sw = 1e-9, sx = 0, sy = 0, sxx = 0, sxy = 0;
            const int low = p == 1 ? 6 : 3;
            // A weak prior slope keeps sparse classes well behaved.
            for (int u = low; u <= kMaxUnits; u++) {
                if (n[u] < 1) continue;
                double r = (hits[u] + 0.5) / (n[u] + 1), w = std::min(hits[u] + 0.5, 200.0);
                if (r > 0.5) continue;
                double y = std::log(r);
                sw += w, sx += w * u, sy += w * y, sxx += w * u * u, sxy += w * u * y;
            }
            double mx = sx / sw, my = sw > 1e-6 ? sy / sw : std::log(start);
            const double slope0 = p == 1 ? 0.33 : 0.30, strength = 60;
            double slope = (sxy - sx * my + slope0 * strength) / (sxx - sx * mx + strength);
            slope = std::clamp(slope, 0.02, 0.8);
            for (int u = 0; u <= kMaxUnits; u++) {
                double trend = std::min(std::exp(my + slope * (u - mx)), cap);
                if (u < first) trend = std::min(trend, plain * std::max(u * p, 1));
                const double weight = 300;
                rate[u] = std::clamp((hits[u] + trend * weight) / (n[u] + weight), 1e-6, most);
            }
        };
        smooth(ni, ins, plainInsertion, std::min(mostIns, 0.4));
        smooth(nd, del, plainDeletion, tech == Tech::Ont ? mostDel : 0.4);
    }
    for (int m = 0; m < kScales; m++) scaleWeight[p][m] = prior[m];
    for (int u = 0; u <= kMaxUnits; u++) {
        insertion[p][u] = ins[u];
        deletion[p][u] = del[u];
        multi[p][u] = more;
    }
}

void Model::gaps(const uint8_t* s, int n, float* openIns, float* openDel, float* extend, double scale) const {
    thread_local std::vector<Tract> tracts;
    float baseExtend = tech == Tech::Ont ? 0.3f : 0.15f;
    for (int i = 0; i < n; i++) {
        openIns[i] = plainInsertion;
        openDel[i] = plainDeletion;
        extend[i] = baseExtend;
    }
    findTracts(s, n, tracts);
    for (const Tract& t : tracts) {
        int p = t.period, u = std::min(t.units(), kMaxUnits), bp = t.end - t.start;
        double unitExtend = multi[p][u];
        double e = std::pow(unitExtend, 1.0 / p);
        double share = 1.0 / ((bp - p + 1) * std::pow(e, p - 1) * (1 - e));
        float oi = std::min(std::min(insertion[p][u] * scale, mostIns) * share, 0.3), od = std::min(std::min(deletion[p][u] * scale, mostDel) * share, 0.3);
        for (int i = t.start; i < t.end; i++)
            if (oi + od > openIns[i] + openDel[i]) {
                openIns[i] = oi;
                openDel[i] = od;
                extend[i] = e;
            }
    }
}

}  // namespace cs
