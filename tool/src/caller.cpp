#include "caller.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <unordered_map>

namespace cs {

namespace {

constexpr char kBases[] = "ACGTN";

double logAdd(double a, double b) {
    if (a < b) std::swap(a, b);
    if (std::isinf(b)) return a;
    return b < a - 40 ? a : a + std::log1p(std::exp(b - a));
}

// Elementary difference between a haplotype and the reference.
struct Event {
    int pos;          // slice coordinate; indels carry their anchor base
    std::string ref, alt;
    bool operator<(const Event& o) const {
        return pos != o.pos ? pos < o.pos : ref.size() != o.ref.size() ? ref.size() < o.ref.size() : ref != o.ref ? ref < o.ref : alt < o.alt;
    }
    bool operator==(const Event& o) const { return pos == o.pos && ref == o.ref && alt == o.alt; }
    bool snp() const { return ref.size() == 1 && alt.size() == 1; }
};

// Split a haplotype core into left-normalised elementary events by affine
// global alignment against the reference core.
void decompose(const uint8_t* ref, int start, int end, const std::string& core, std::vector<Event>& out) {
    out.clear();
    int a = start, b = end, i = 0, j = core.size();
    while (b > a && j > i && ref[b - 1] == (uint8_t)core[j - 1]) b--, j--;
    while (a < b && i < j && ref[a] == (uint8_t)core[i]) a++, i++;
    const int n = b - a, m = j - i;
    if (!n && !m) return;
    std::vector<int> path;  // per step: 0 pair, 1 insertion, 2 deletion
    if (!n || !m) {
        path.assign(n + m, n ? 2 : 1);
    } else {
        constexpr int kMatch = 10, kMismatch = -18, kOpen = -32, kExtend = -2, kMin = -(1 << 28);
        const int w = m + 1;
        std::vector<int> M((n + 1) * w, kMin), I = M, D = M;
        M[0] = 0;
        for (int y = 1; y <= m; y++) I[y] = kOpen + (y - 1) * kExtend;
        for (int x = 1; x <= n; x++) D[x * w] = kOpen + (x - 1) * kExtend;
        for (int x = 1; x <= n; x++)
            for (int y = 1; y <= m; y++) {
                int c = x * w + y, dg = c - w - 1;
                bool same = ref[a + x - 1] == (uint8_t)core[i + y - 1] && ref[a + x - 1] < 4;
                M[c] = std::max({M[dg], I[dg], D[dg]}) + (same ? kMatch : kMismatch);
                I[c] = std::max({M[c - 1] + kOpen, I[c - 1] + kExtend, D[c - 1] + kOpen});
                D[c] = std::max({M[c - w] + kOpen, D[c - w] + kExtend, I[c - w] + kOpen});
            }
        int x = n, y = m, state;
        auto best = [&](int c) {
            int v = std::max({M[c], I[c], D[c]});
            return M[c] == v ? 0 : D[c] == v ? 2 : 1;
        };
        state = best(n * w + m);
        while (x || y) {
            int c = x * w + y;
            path.push_back(state);
            if (state == 0) {
                state = best(c - w - 1);
                x--, y--;
            } else if (state == 1) {
                int v = I[c];
                state = y > 1 || x ? (I[c - 1] + kExtend == v ? 1 : M[c - 1] + kOpen == v ? 0 : 2) : 0;
                y--;
            } else {
                int v = D[c];
                state = x > 1 || y ? (D[c - w] + kExtend == v ? 2 : M[c - w] + kOpen == v ? 0 : 1) : 0;
                x--;
            }
        }
        std::reverse(path.begin(), path.end());
    }
    int x = a, y = i, limit = 0;
    for (size_t k = 0; k < path.size();) {
        if (path[k] == 0) {
            if (ref[x] != (uint8_t)core[y]) {
                out.push_back({x, std::string(1, ref[x]), std::string(1, core[y])});
                limit = x + 1;
            }
            x++, y++, k++;
            continue;
        }
        int state = path[k], len = 0;
        while (k < path.size() && path[k] == state) len++, k++;
        std::string seq;
        int at = x;
        if (state == 1) {
            seq = core.substr(y, len);
            while (at > limit + 1 && ref[at - 1] == (uint8_t)seq.back()) {
                seq.insert(seq.begin(), seq.back());
                seq.pop_back();
                at--;
            }
            y += len;
        } else {
            while (at > limit + 1 && ref[at - 1] == ref[at - 1 + len]) at--;
            seq.assign((const char*)ref + at, len);
            x += len;
        }
        if (at < 1) continue;
        std::string anchor(1, ref[at - 1]);
        if (state == 1) out.push_back({at - 1, anchor, anchor + seq});
        else out.push_back({at - 1, anchor + seq, anchor});
        limit = x;
    }
}

// Log odds that a heterozygous call is instead a homozygous reference site
// whose reads on one strand err at an unknown, uniformly distributed rate.
// phased is the log-likelihood gain of the heterozygote from haplotype labels.
double artifactRatio(const Variant& v, double phased, double priorForward, double priorReverse) {
    auto oneStrand = [](int alt, int ref, int otherAlt, int otherRef) {
        // Beta integral over the error rate; the other strand errs rarely.
        double l = std::lgamma(alt + 1) + std::lgamma(ref + 1) - std::lgamma(alt + ref + 2);
        return l + otherAlt * std::log(0.01) + otherRef * std::log(0.99);
    };
    int n = v.altForward + v.altReverse + v.refForward + v.refReverse;
    double het = n * std::log(0.5) + phased;
    double a = oneStrand(v.altForward, v.refForward, v.altReverse, v.refReverse);
    double b = oneStrand(v.altReverse, v.refReverse, v.altForward, v.refForward);
    return logAdd(a + std::log(priorForward), b + std::log(priorReverse)) - het;
}

// Apply compatible events to ref[start, end). Returns false on overlap.
bool applyEvents(const uint8_t* ref, int start, int end, std::vector<Event> list, std::string& core) {
    auto from = [](const Event& e) { return e.pos + (e.snp() ? 0 : 1); };
    std::sort(list.begin(), list.end(), [&](const Event& a, const Event& b) { return from(a) != from(b) ? from(a) < from(b) : a < b; });
    core.clear();
    int p = start, lastInsertion = -1;
    for (const Event& e : list) {
        const int at = from(e), stop = e.pos + e.ref.size();
        if (at < p || stop > end || at == lastInsertion) return false;
        core.append((const char*)ref + p, at - p);
        core += e.snp() ? e.alt : e.alt.substr(1);
        if (stop == at) lastInsertion = at;
        p = stop;
    }
    core.append((const char*)ref + p, end - p);
    return core.size() > 1;
}

struct Cursor {
    int op = 0;
    int64_t ref = 0;
    int query = 0;
};

// Segment of a read relevant to one core.
struct Segment {
    int read;
    int first, length;  // query range used for realignment
    int start;          // expected slice coordinate of the first base
    int fragment;
};

struct Haplotype {
    std::string core;
    double support = 0;
    uint64_t events = 0;
};

class CoreCaller {
public:
    CoreCaller(const Slice& s, ReadSet& rs, const Pileup& pile, const std::vector<uint8_t>& recurrent, const Model& m, const Params& p)
        : s_(s), rs_(rs), pile_(pile), recurrent_(recurrent), model_(m), prm_(p), cursors_(rs.reads.size()) {
        for (size_t i = 0; i < rs.reads.size(); i++) cursors_[i] = {0, rs.reads[i].pos - s.origin, 0};
    }
    void run(int start, int end, const std::vector<Candidate>& extra, std::vector<Variant>& out);

private:
    void collect(int start, int end);
    bool spell(const Segment& g, int start, int end, bool filtered, std::string& core) const;
    void score(int start, int end, double scale, std::vector<float>& like) const;
    // Returns false when refine is set and better haplotypes were proposed.
    bool genotype(int start, int end, bool refine, std::vector<Variant>& out);
    double eventPrior(const Event& e) const;
    int slipPeriod(int start, int end) const;

    const Slice& s_;
    ReadSet& rs_;
    const Pileup& pile_;
    const std::vector<uint8_t>& recurrent_;  // per CIGAR operation: indel seen in several reads
    const Model& model_;
    const Params& prm_;
    std::vector<Cursor> cursors_;
    std::vector<int> active_;
    size_t nextRead_ = 0;
    std::vector<Segment> segments_;
    std::vector<Haplotype> haps_;
    std::vector<float> like_;  // segments x haplotypes
    int fragments_ = 0;
    std::pair<std::string, std::string> previous_;  // best pair before refinement
};

void CoreCaller::collect(int start, int end) {
    const int low = std::max(start - prm_.flank, 0), high = std::min(end + prm_.flank, s_.size());
    while (nextRead_ < rs_.reads.size() && rs_.reads[nextRead_].pos - s_.origin < high) active_.push_back(nextRead_++);
    size_t keep = 0;
    for (int r : active_)
        if (rs_.reads[r].end - s_.origin > low) active_[keep++] = r;
    active_.resize(keep);
    segments_.clear();
    std::unordered_map<uint64_t, int> mates;
    fragments_ = 0;
    for (int ri : active_) {
        const Read& r = rs_.reads[ri];
        const int64_t rp = r.pos - s_.origin, re = r.end - s_.origin;
        const uint32_t* ops = &rs_.cigar[r.cigar];
        const bool useClips = model_.tech == Tech::Illumina;
        if (rp >= end || re <= start) {
            if (!useClips) continue;
            // Keep reads whose clipped tail reaches into the core.
            uint32_t a = ops[0], b = ops[r.nCigar - 1];
            int lead = (a & 15) == 4 ? a >> 4 : 0, trail = (b & 15) == 4 ? b >> 4 : 0;
            if (rp - lead >= end || re + trail <= start) continue;
        }
        Cursor& c = cursors_[ri];
        // Advance to the operation that covers the left edge.
        while (c.op < r.nCigar) {
            uint32_t len = ops[c.op] >> 4, op = ops[c.op] & 15;
            int64_t span = 0x18d >> op & 1 ? len : 0;
            if (span && c.ref + span > low) break;
            if (!span && c.ref >= low && c.op > 0) break;
            c.ref += span;
            if (0x193 >> op & 1) c.query += len;
            c.op++;
        }
        if (c.op >= r.nCigar) continue;
        Segment g;
        g.read = ri;
        uint32_t op = ops[c.op] & 15, len = ops[c.op] >> 4;
        if (c.op == 0 || rp >= low) {
            int lead = 0;
            for (int k = 0; k < r.nCigar && ((ops[k] & 15) == 4 || (ops[k] & 15) == 5); k++)
                if ((ops[k] & 15) == 4) lead += ops[k] >> 4;
            if (rp >= low) {
                int take = useClips ? std::min<int64_t>(lead, rp - low) : 0;
                g.first = lead - take;
                g.start = rp - take;
            } else {
                g.first = lead + (low - rp);
                g.start = low;
            }
        } else if (op == 0 || op == 7 || op == 8) {
            int64_t skip = std::max<int64_t>(low - c.ref, 0);
            g.first = c.query + skip;
            g.start = c.ref + skip;
        } else {
            g.first = c.query;
            g.start = std::max<int64_t>(low, c.ref + (op == 2 || op == 3 ? len : 0));
        }
        // Walk to the right edge.
        int64_t p = c.ref;
        int i = c.query, last = i;
        for (int k = c.op; k < r.nCigar && p < high; k++) {
            int l = ops[k] >> 4, o = ops[k] & 15;
            if (o == 0 || o == 7 || o == 8) {
                last = i + std::min<int64_t>(l, high - p);
                p += l, i += l;
            } else if (o == 1) {
                i += l;
                last = i;
            } else if (o == 2 || o == 3) {
                p += l;
            } else if (o == 4) {
                if (useClips && k > 0 && k + 2 >= r.nCigar) last = i + std::min<int64_t>(l, high - p);
                i += l;
            }
        }
        g.length = std::min(last, r.length) - g.first;
        if (useClips) {
            // Drop the uninformative low-quality tail.
            const uint8_t* ql = &rs_.qual[r.seq];
            while (g.length > 0 && ql[g.first + g.length - 1] < 5) g.length--;
            while (g.length > 0 && ql[g.first] < 5) g.first++, g.start++, g.length--;
        }
        if (g.length < 12) continue;
        auto it = mates.emplace(r.name, fragments_);
        if (it.second) {
            if (fragments_ >= prm_.maxFragments) {
                mates.erase(r.name);
                continue;
            }
            fragments_++;
        }
        g.fragment = it.first->second;
        segments_.push_back(g);
    }
}

// Sequence a read shows between two reference anchors.
bool CoreCaller::spell(const Segment& g, int start, int end, bool filtered, std::string& core) const {
    const Read& r = rs_.reads[g.read];
    if (r.pos - s_.origin > start || r.end - s_.origin < end) return false;
    const uint32_t* ops = &rs_.cigar[r.cigar];
    const uint8_t *q = &rs_.seq[r.seq], *ql = &rs_.qual[r.seq], *ref = s_.ref.data();
    Cursor c = cursors_[g.read];
    core.clear();
    int64_t p = c.ref;
    int i = c.query;
    bool open = false;
    for (int k = c.op; k < r.nCigar && p < end; k++) {
        int len = ops[k] >> 4, op = ops[k] & 15;
        if (op == 0 || op == 7 || op == 8) {
            int64_t a = std::max<int64_t>(p, start), b = std::min<int64_t>(p + len, end);
            if (a < b) {
                if (!open && a != start) return false;
                open = true;
                for (int64_t x = a; x < b; x++) {
                    uint8_t v = q[i + (x - p)];
                    bool keep = v < 4 && ql[i + (x - p)] >= prm_.minBaseQ;
                    if (filtered && keep && v != ref[x])
                        keep = pile_.alt[v][x] >= std::max(2.0, 0.6 * prm_.minSnpFraction * pile_.depth[x]);
                    core.push_back(keep ? v : ref[x]);
                }
                if (b == end) return true;
            }
            p += len, i += len;
        } else if (op == 1) {
            if (open && (!filtered || recurrent_[r.cigar + k])) core.append((const char*)q + i, len);
            i += len;
        } else if (op == 2) {
            if (p < start ? p + len > start : p + len >= end) return false;
            if (filtered && open && !recurrent_[r.cigar + k]) core.append((const char*)ref + p, len);
            p += len;
        } else if (op == 3) {
            return false;
        } else if (op == 4) {
            i += len;
        }
    }
    return false;
}

void CoreCaller::score(int start, int end, double scale, std::vector<float>& like) const {
    const int nh = haps_.size(), ns = segments_.size();
    const int low = std::max(start - prm_.flank - prm_.slack, 0), high = std::min(end + prm_.flank + prm_.slack, s_.size());
    like.assign((size_t)ns * nh, 0.f);
    std::vector<HmmRead> reads(ns);
    std::vector<const HmmRead*> order(ns);
    for (int i = 0; i < ns; i++) {
        const Read& r = rs_.reads[segments_[i].read];
        reads[i] = {&rs_.seq[r.seq] + segments_[i].first, &rs_.qual[r.seq] + segments_[i].first, segments_[i].length, segments_[i].start - low};
        order[i] = &reads[i];
    }
    std::sort(order.begin(), order.end(), [](const HmmRead* a, const HmmRead* b) {
        int ea = a->start + a->length, eb = b->start + b->length;
        return a->start != b->start ? a->start < b->start : ea != eb ? ea < eb : a < b;
    });
    std::vector<HmmHaplotype> built(nh);
    for (int h = 0; h < nh; h++) {
        HmmHaplotype& t = built[h];
        const std::string& core = haps_[h].core;
        t.length = (start - low) + core.size() + (high - end);
        t.base.assign(t.length + 2 * kHapPad, 5);
        t.openIns.assign(t.length + 2 * kHapPad, 1e-6f);
        t.openDel = t.openIns;
        t.extend.assign(t.length + 2 * kHapPad, 0.1f);
        uint8_t* b = t.base.data() + kHapPad;
        memcpy(b, &s_.ref[low], start - low);
        memcpy(b + (start - low), core.data(), core.size());
        memcpy(b + (start - low) + core.size(), s_.ref.data() + end, high - end);
        model_.gaps(b, t.length, t.openIns.data() + kHapPad, t.openDel.data() + kHapPad, t.extend.data() + kHapPad, scale);
    }
    HmmBatch batch;
    float out[kLanes];
    for (int i = 0; i < ns; i += kLanes) {
        int n = std::min(kLanes, ns - i);
        batch.load(&order[i], n, model_.error);
        for (int h = 0; h < nh; h++) {
            int delta = (int)haps_[h].core.size() - (end - start);
            int lowBand = std::min(delta, 0) - prm_.slack;
            int width = std::min(std::abs(delta) + 2 * prm_.slack + 1, 2 * kHapPad);
            batch.run(built[h], lowBand, width, out);
            for (int l = 0; l < n; l++) like[(size_t)(order[i + l] - reads.data()) * nh + h] = out[l];
        }
    }
}

double CoreCaller::eventPrior(const Event& e) const {
    if (e.snp()) {
        int a = (uint8_t)e.ref[0], b = (uint8_t)e.alt[0];
        return (a ^ b) == 2 ? 7e-4 : 1.7e-4;  // A-G and C-T are transitions
    }
    int size = std::abs((int)e.ref.size() - (int)e.alt.size());
    // Mutability of the tandem repeat the indel falls in.
    const std::string& longer = e.ref.size() > e.alt.size() ? e.ref : e.alt;
    double rate = 1.2e-4 * std::pow(0.8, std::min(size, 20) - 1);
    const uint8_t* ref = s_.ref.data();
    for (int p = 1; p <= kMaxPeriod && p <= size; p++) {
        if (size % p) continue;
        bool unit = true;
        for (int i = p + 1; i <= size && unit; i++) unit = longer[i] == longer[i - p];
        if (!unit) continue;
        int run = 0, at = e.pos + 1;
        while (at + run < s_.size() && ref[at + run] == (uint8_t)longer[1 + run % p]) run++;
        double units = (double)run / p;
        double tract = 0.3 * Model::mutability(p, units) * std::pow(0.4, size / p - 1);
        rate = std::max(rate, tract);
        break;
    }
    return rate;
}

// Period of the most slip-prone repeat touching the core, 0 if none matters.
int CoreCaller::slipPeriod(int start, int end) const {
    static thread_local std::vector<Tract> tracts;
    const int low = std::max(start - 20, 0), high = std::min(end + 20, s_.size());
    findTracts(&s_.ref[low], high - low, tracts);
    int period = 0;
    double worst = std::max(4 * (model_.plainInsertion + model_.plainDeletion), 3e-4);
    for (const Tract& t : tracts) {
        if (low + t.end <= start || low + t.start >= end) continue;
        const int u = std::min(t.units(), kMaxUnits);
        const double r = model_.insertion[t.period][u] + model_.deletion[t.period][u];
        if (r > worst) worst = r, period = t.period;
    }
    return period;
}

bool CoreCaller::genotype(int start, int end, bool refine, std::vector<Variant>& out) {
    // Collect the events of every haplotype.
    std::vector<Event> events, own;
    std::vector<std::vector<Event>> perHap(haps_.size());
    for (size_t h = 0; h < haps_.size(); h++) {
        decompose(s_.ref.data(), start, end, haps_[h].core, own);
        perHap[h] = own;
        events.insert(events.end(), own.begin(), own.end());
    }
    std::sort(events.begin(), events.end());
    events.erase(std::unique(events.begin(), events.end()), events.end());
    if (events.empty()) return true;
    std::vector<int> kept;
    if (events.size() > 64) events.resize(64);
    for (size_t h = 0; h < haps_.size(); h++) {
        haps_[h].events = 0;
        bool ok = true;
        for (const Event& e : perHap[h]) {
            auto it = std::lower_bound(events.begin(), events.end(), e);
            if (it == events.end() || !(*it == e)) ok = false;
            else haps_[h].events |= 1ull << (it - events.begin());
        }
        if (ok) kept.push_back(h);
    }
    const int nh = kept.size(), all = haps_.size(), nf = fragments_;
    if (nh < 2) return true;

    // Fragment likelihoods relative to the best haplotype with a floor for
    // misplaced or chimeric fragments.
    std::vector<int> mapq(nf, 0);
    std::vector<double> odds(nf, 0.0);
    std::map<int, int> blocks;
    for (const Segment& g : segments_)
        if (rs_.reads[g.read].block >= 0) blocks[rs_.reads[g.read].block]++;
    int block = -1, votes = 0;
    for (auto& b : blocks)
        if (b.second > votes) block = b.first, votes = b.second;
    bool tagged = false;
    for (size_t i = 0; i < segments_.size(); i++) {
        const Read& r = rs_.reads[segments_[i].read];
        int f = segments_[i].fragment;
        mapq[f] = std::max<int>(mapq[f], r.mapq);
        if (r.block >= 0 && r.block == block) {
            // Sites in or next to this core must not vouch for themselves: errors of neighbouring bases tend to share reads.
            double sum = r.phase;
            for (uint32_t k = r.vote; k < r.vote + r.votes; k++)
                if (rs_.votes[k].pos >= start - 100 && rs_.votes[k].pos < end + 100) sum -= rs_.votes[k].value;
            odds[f] += sum;
            tagged |= sum != 0;
        }
    }
    // Relative likelihoods, plus the log of the factored-out maximum.
    auto normalise = [&](const std::vector<float>& raw, std::vector<double>& rel) {
        rel.assign((size_t)nf * nh, 0.0);
        for (size_t i = 0; i < segments_.size(); i++)
            for (int h = 0; h < nh; h++) rel[(size_t)segments_[i].fragment * nh + h] += raw[i * all + kept[h]];
        double removed = 0;
        for (int f = 0; f < nf; f++) {
            double* l = &rel[(size_t)f * nh];
            double top = *std::max_element(l, l + nh);
            removed += top;
            const double misplaced = std::pow(10, -mapq[f] / 10.0);
            for (int h = 0; h < nh; h++) {
                double floor = std::max(haps_[kept[h]].events ? prm_.altFloor : prm_.refFloor, misplaced);
                l[h] = std::exp(l[h] - top) * (1 - floor) + floor;
            }
        }
        return removed;
    };
    std::vector<double> like;
    const double removed = normalise(like_, like);

    std::vector<double> logPrior(events.size());
    for (size_t e = 0; e < events.size(); e++) logPrior[e] = std::log(eventPrior(events[e]));
    for (double& o : odds) o = std::clamp(1 / (1 + std::exp(-o)), 1 - prm_.tagTrust, prm_.tagTrust);
    struct Pair {
        int a, b;
        double prior, data;
        double value() const { return prior + data; }
    };
    auto joint = [&](const std::vector<double>& rel, int a, int b) {
        double sum = 0, product = 1;
        for (int f = 0; f < nf; f++) {
            const double wa = odds[f];
            product *= wa * rel[(size_t)f * nh + a] + (1 - wa) * rel[(size_t)f * nh + b];
            if ((f & 15) == 15) sum += std::log(product), product = 1;
        }
        return sum + std::log(product);
    };
    std::vector<Pair> pairs;
    for (int a = 0; a < nh; a++)
        for (int b = tagged ? 0 : a; b < nh; b++) {
            double prior = 0;
            uint64_t ea = haps_[kept[a]].events, eb = haps_[kept[b]].events;
            for (uint64_t u = ea | eb; u; u &= u - 1) {
                int e = __builtin_ctzll(u);
                prior += logPrior[e] + (ea & eb & 1ull << e ? -0.7 : 0);
            }
            pairs.push_back({a, b, prior, joint(like, a, b)});
        }
    // The best pair and its margin over pairs with different events.
    size_t best = 0;
    auto rank = [&] {
        best = 0;
        for (size_t i = 1; i < pairs.size(); i++)
            if (pairs[i].value() > pairs[best].value()) best = i;
        const uint64_t ea = haps_[kept[pairs[best].a]].events, eb = haps_[kept[pairs[best].b]].events;
        double margin = 1e9;
        for (auto& p : pairs) {
            const uint64_t pa = haps_[kept[p.a]].events, pb = haps_[kept[p.b]].events;
            if ((pa == ea && pb == eb) || (pa == eb && pb == ea)) continue;
            margin = std::min(margin, pairs[best].value() - p.value());
        }
        return margin;
    };
    const double margin = rank();
    if (refine && events.size() > 1) {
        // Reads rarely spell a wide core completely, so the true combination
        // of events may be missing: toggle single events on the best pair.
        const int top[2] = {kept[pairs[best].a], kept[pairs[best].b]};
        const std::pair<std::string, std::string> now = std::minmax(haps_[top[0]].core, haps_[top[1]].core);
        if (now != previous_) {
            previous_ = now;
            std::vector<std::pair<double, int>> order;
            for (size_t e = 0; e < events.size(); e++) {
                double support = 0;
                for (int h : kept)
                    if (haps_[h].events >> e & 1) support += haps_[h].support;
                order.push_back({-support, (int)e});
            }
            std::sort(order.begin(), order.end());
            if ((int)order.size() > prm_.refineEvents) order.resize(prm_.refineEvents);
            std::vector<std::string> fresh;
            std::string core;
            for (int side = 0; side < (top[0] == top[1] ? 1 : 2); side++)
                for (auto& o : order) {
                    const uint64_t mask = haps_[top[side]].events, bit = 1ull << o.second;
                    std::vector<Event> list;
                    for (uint64_t u = mask & ~bit; u; u &= u - 1) list.push_back(events[__builtin_ctzll(u)]);
                    if (!(mask & bit)) list.push_back(events[o.second]);
                    if (!applyEvents(s_.ref.data(), start, end, list, core)) {
                        // Swap the event with the one it collides with.
                        bool swapped = false;
                        for (size_t i = 0; i + 1 < list.size() && !swapped; i++) {
                            std::vector<Event> less = list;
                            less.erase(less.begin() + i);
                            swapped = applyEvents(s_.ref.data(), start, end, less, core);
                        }
                        if (!swapped) continue;
                    }
                    if (std::abs((int)core.size() - (end - start)) + 2 * prm_.slack + 1 > 2 * kHapPad) continue;
                    bool known = std::find(fresh.begin(), fresh.end(), core) != fresh.end();
                    for (auto& h : haps_) known |= h.core == core;
                    if (!known) fresh.push_back(core);
                }
            if (!fresh.empty()) {
                // Keep the reference and the haplotypes of the best pairs.
                std::vector<double> value(haps_.size(), -1e300);
                for (auto& p : pairs)
                    for (int h : {kept[p.a], kept[p.b]}) value[h] = std::max(value[h], p.value());
                value[0] = 1e300;
                std::vector<int> ranked = kept;
                std::stable_sort(ranked.begin(), ranked.end(), [&](int a, int b) { return value[a] > value[b]; });
                if ((int)ranked.size() > prm_.maxHaplotypes / 2) ranked.resize(prm_.maxHaplotypes / 2);
                std::vector<Haplotype> next;
                for (int h : ranked) next.push_back(haps_[h]);
                for (auto& f : fresh) next.push_back({f, 1, 0});
                haps_ = std::move(next);
                return false;
            }
        }
    }
    if (prm_.scales && margin < prm_.scaleMargin)
        if (const int period = slipPeriod(start, end)) {
            // Undecided cores with an error-prone repeat integrate over the
            // slip multiplier of the locus.
            for (int m = 0; m < kScales; m++)
                if (kScale[m] == 1)
                    for (auto& p : pairs) p.data += std::log(model_.scaleWeight[period][m]);
            std::vector<float> raw;
            std::vector<double> rel;
            for (int m = 0; m < kScales; m++) {
                if (kScale[m] == 1) continue;
                score(start, end, kScale[m], raw);
                const double shift = std::log(model_.scaleWeight[period][m]) + normalise(raw, rel) - removed;
                for (auto& p : pairs) p.data = logAdd(p.data, shift + joint(rel, p.a, p.b));
            }
            rank();
        }
    const uint64_t ea = haps_[kept[pairs[best].a]].events, eb = haps_[kept[pairs[best].b]].events;
    double total = -1e300;
    for (auto& p : pairs) total = logAdd(total, p.value());

    // Fragments expected to overlap a core of this width at the sample depth.
    double readLength = 0;
    for (const Segment& g : segments_) readLength += rs_.reads[g.read].length;
    readLength /= segments_.size();
    const double depthNear = model_.depth * (1 + (end - start) / readLength);
    for (uint64_t u = ea | eb; u; u &= u - 1) {
        const int e = __builtin_ctzll(u);
        const uint64_t bit = 1ull << e;
        double by[3] = {-1e300, -1e300, -1e300};
        for (auto& p : pairs) {
            int c = !!(haps_[kept[p.a]].events & bit) + !!(haps_[kept[p.b]].events & bit);
            by[c] = logAdd(by[c], p.value());
        }
        int copies = !!(ea & bit) + !!(eb & bit);
        Variant v;
        v.pos = s_.origin + events[e].pos;
        for (char c : events[e].ref) v.ref += kBases[(int)c];
        v.alts.emplace_back();
        for (char c : events[e].alt) v.alts[0] += kBases[(int)c];
        v.gt[0] = !!(ea & bit);
        v.gt[1] = !!(eb & bit);
        v.qual = std::clamp(-4.342944819 * (by[0] - total), 0.0, 3000.0);
        double other = copies == 1 ? logAdd(by[0], by[2]) : logAdd(by[0], by[1]);
        v.gq = std::clamp(-4.342944819 * (other - total), 0.0, 99.0);
        // Fragments that clearly prefer haplotypes with or without the event.
        v.ad = {0, 0};
        double mq = 0, phased = 0;
        const bool onFirst = ea & bit;
        for (int f = 0; f < nf; f++) {
            double with = 0, without = 0;
            for (int h = 0; h < nh; h++) {
                double& t = haps_[kept[h]].events & bit ? with : without;
                t = std::max(t, like[(size_t)f * nh + h]);
            }
            if (with > 3 * without) {
                v.ad[1]++;
                mq += mapq[f];
                phased += std::log(2 * (onFirst ? odds[f] : 1 - odds[f]));
            } else if (without > 3 * with) {
                v.ad[0]++;
                phased += std::log(2 * (onFirst ? 1 - odds[f] : odds[f]));
            }
        }
        for (size_t i = 0; i < segments_.size(); i++) {
            float with = -1e9f, without = -1e9f;
            for (int h = 0; h < nh; h++) {
                float& t = haps_[kept[h]].events & bit ? with : without;
                t = std::max(t, like_[i * all + kept[h]]);
            }
            if (std::abs(with - without) < 1.1f) continue;
            const bool alt = with > without, rev = rs_.reads[segments_[i].read].reverse();
            (alt ? (rev ? v.altReverse : v.altForward) : (rev ? v.refReverse : v.refForward))++;
        }
        v.altMapq = v.ad[1] ? mq / v.ad[1] : 60;
        // Reads misplaced from another copy of the sequence err together.
        v.qual = std::min(v.qual, std::max(0.0, prm_.mapqScale * v.altMapq - 10));
        if (copies == 1) {
            // Substitutions that copy the preceding bases of the read are the
            // typical phasing error of sequencing by synthesis.
            double boost[2] = {1, 1};
            if (events[e].snp() && model_.tech == Tech::Illumina)
                for (int side = 0; side < 2; side++) {
                    int run = 0, step = side ? 1 : -1;
                    while (run < 4 && s_.ref[events[e].pos + step * (run + 1)] == (uint8_t)events[e].alt[0]) run++;
                    boost[side] = run >= 3 ? 100 : run == 2 ? 10 : 1;
                }
            double log = artifactRatio(v, phased, prm_.artifactPrior * boost[0], prm_.artifactPrior * boost[1]);
            // The same comparison for an error rate shared by both strands,
            // which is likelier where excess depth betrays collapsed copies.
            const double excess = nf / std::max(depthNear, 1.0);
            const double skew = (events[e].snp() ? prm_.skewPrior : prm_.skewIndelPrior) * (excess > 2.2 ? 100 : excess > 1.6 ? 10 : 1);
            const int na = v.ad[1], nr = v.ad[0];
            if (na < nr)
                log = logAdd(log, std::lgamma(na + 1) + std::lgamma(nr + 1) - std::lgamma(na + nr + 2) + (na + nr) * std::log(2.0) - phased + std::log(skew));
            v.qual = std::min(v.qual, std::max(0.0, -4.342944819 * (log - logAdd(log, 0))));
        }
        v.depth = nf;
        out.push_back(std::move(v));
    }
    return true;
}

void CoreCaller::run(int start, int end, const std::vector<Candidate>& extra, std::vector<Variant>& out) {
    collect(start, end);
    if (segments_.empty()) return;
    const std::string reference((const char*)&s_.ref[start], end - start);
    std::map<std::string, double> seen;
    std::string core;
    int spanning = 0;
    for (const Segment& g : segments_)
        if (spell(g, start, end, prm_.filtered, core)) {
            seen[core] += 1;
            spanning++;
        }
    haps_.clear();
    haps_.push_back({reference, 1e9, 0});
    for (auto& kv : seen)
        if (prm_.spelled && kv.first != reference && kv.second >= std::max<double>(prm_.minAltReads, 0.04 * spanning)) haps_.push_back({kv.first, kv.second, 0});
    for (const Candidate& c : extra) {
        if (c.start < start || c.end > end) continue;
        std::string x = reference.substr(0, c.start - start) + c.bases + reference.substr(c.end - start);
        if (x.size() < 2) continue;
        bool known = false;
        for (auto& h : haps_) known |= h.core == x;
        if (!known) haps_.push_back({x, std::min(c.weight, 1e6), 0});
    }
    // The realignment band cannot follow larger length differences.
    haps_.erase(std::remove_if(haps_.begin(), haps_.end(), [&](const Haplotype& h) {
        return std::abs((int)h.core.size() - (end - start)) + 2 * prm_.slack + 1 > 2 * kHapPad;
    }), haps_.end());
    if (haps_.size() < 2) return;
    std::stable_sort(haps_.begin(), haps_.end(), [](const Haplotype& a, const Haplotype& b) { return a.support > b.support; });
    if ((int)haps_.size() > prm_.maxHaplotypes) haps_.resize(prm_.maxHaplotypes);
    previous_ = {};
    for (int round = 0;; round++) {
        score(start, end, 1, like_);
        if (genotype(start, end, round < prm_.refineRounds, out)) break;
    }
#ifdef CORESPAN_TRACE
    static const char* trace = getenv("CORESPAN_AT");
    if (trace && atoll(trace) > s_.origin + start && atoll(trace) <= s_.origin + end) {
        fprintf(stderr, "core %lld-%lld segs %zu frags %d spanning %d\n", (long long)s_.origin + start + 1, (long long)s_.origin + end, segments_.size(), fragments_, spanning);
        auto text = [](const std::string& c) { std::string t; for (char x : c) t += kBases[(int)x]; return t; };
        for (auto& kv : seen) fprintf(stderr, "seen %.0f len %zu %s\n", kv.second, kv.first.size(), text(kv.first).c_str());
        for (auto& h : haps_) fprintf(stderr, "hap %.1f len %zu %s\n", h.support, h.core.size(), text(h.core).c_str());
        for (size_t i = 0; i < segments_.size(); i++) {
            const Read& r = rs_.reads[segments_[i].read];
            fprintf(stderr, "  f%d %lld%c mq%d", segments_[i].fragment, (long long)r.pos + 1, r.reverse() ? '-' : '+', r.mapq);
            for (size_t h = 0; h < haps_.size() && h < 12; h++) fprintf(stderr, " %.1f", like_[i * haps_.size() + h]);
            fprintf(stderr, "\n");
        }
    }
#endif
}

}  // namespace

Params Params::defaults(Tech tech) {
    Params p;
    if (tech != Tech::Illumina) {
        p.minMapq = 5;
        p.minBaseQ = tech == Tech::HiFi ? 10 : 8;
        p.minSnpFraction = 0.15;
        p.minIndelFraction = 0.15;
        p.flank = 40;
        p.maxFragments = 160;
        p.refFloor = 3e-4;
        p.chunk = 1 << 16;
        p.pad = 15000;
        p.slack = tech == Tech::Ont ? 11 : 8;
        p.phase = true;
        p.assemble = false;
        p.filtered = true;
        p.longIndel = 0;
        p.refineRounds = 2;
        p.artifactPrior = tech == Tech::HiFi ? 3e-4 : 1e-3;
        p.skewPrior = p.skewIndelPrior = tech == Tech::HiFi ? 1e-4 : 1e-3;
        p.scaleMargin = 20;
        p.minQual = tech == Tech::HiFi ? 5 : 10;
    }
#ifdef CORESPAN_TRACE
    if (const char* text = getenv("CORESPAN_SET")) {
        std::string t = std::string(text) + ",";
        for (size_t i = 0, j; (j = t.find(',', i)) != std::string::npos; i = j + 1) {
            size_t e = t.find('=', i);
            if (e == std::string::npos || e > j) continue;
            std::string k = t.substr(i, e - i);
            double v = atof(t.c_str() + e + 1);
#define CORESPAN_OPTION(name) if (k == #name) p.name = v;
            CORESPAN_OPTION(minMapq) CORESPAN_OPTION(minBaseQ) CORESPAN_OPTION(minAltReads) CORESPAN_OPTION(minSnpFraction)
            CORESPAN_OPTION(minIndelFraction) CORESPAN_OPTION(mergeGap) CORESPAN_OPTION(corePad) CORESPAN_OPTION(flank)
            CORESPAN_OPTION(slack) CORESPAN_OPTION(maxCore) CORESPAN_OPTION(maxHaplotypes) CORESPAN_OPTION(maxFragments)
            CORESPAN_OPTION(refFloor) CORESPAN_OPTION(altFloor) CORESPAN_OPTION(minQual) CORESPAN_OPTION(chunk) CORESPAN_OPTION(pad)
            CORESPAN_OPTION(artifactPrior) CORESPAN_OPTION(spelled) CORESPAN_OPTION(refineRounds) CORESPAN_OPTION(refineEvents) CORESPAN_OPTION(scaleMargin) CORESPAN_OPTION(longIndel) CORESPAN_OPTION(filtered) CORESPAN_OPTION(scales) CORESPAN_OPTION(phase) CORESPAN_OPTION(tagTrust) CORESPAN_OPTION(skewPrior) CORESPAN_OPTION(mapqScale) CORESPAN_OPTION(assemble)
        }
    }
#endif
    return p;
}

void callChunk(const Slice& s, ReadSet& rs, const Pileup& pile, const Model& model, const Params& prm, int start, int end,
               std::vector<Variant>& out) {
    const int n = s.size();
    std::vector<Interval> hot;
    std::vector<Interval> clips;
    std::vector<int> clipReads;
    std::vector<Candidate> extra;
    std::vector<uint8_t> recurrent(prm.filtered ? rs.cigar.size() : 0, 0);
    for (int i = 1; i + 1 < n; i++) {
        int d = pile.depth[i];
        int top = 0;
        for (int b = 0; b < 4; b++) top = std::max<int>(top, pile.alt[b][i]);
        if (top >= prm.minAltReads && top >= prm.minSnpFraction * d && s.ref[i] < 4) {
            hot.push_back({i, i + 1});
            for (int b = 0; b < 4; b++)
                if (pile.alt[b][i] >= prm.minAltReads && pile.alt[b][i] >= prm.minSnpFraction * d)
                    extra.push_back({i, i + 1, std::string(1, (char)b), 0.5 * pile.alt[b][i]});
        }
        if (pile.clip[i]) {
            if (!clips.empty() && i - clips.back().end < 30) clips.back().end = i, clipReads.back() += pile.clip[i];
            else clips.push_back({i, i}), clipReads.push_back(pile.clip[i]);
        }
    }
    for (size_t i = 0; i < pile.indels.size();) {
        size_t j = i;
        const IndelEvent& e = pile.indels[i];
        // Every indel anchored at the same place counts, whatever its length.
        int high = e.high;
        while (j < pile.indels.size() && pile.indels[j].pos == e.pos) high = std::max(high, pile.indels[j].high), j++;
        int d = std::max(pile.depth[e.pos], 1);
        // One read is enough for a long indel that is no repeat slip: the
        // other carriers are often clipped and only align to the new haplotype.
        const int size = std::abs(e.length), slide = e.high - e.low - std::max(-e.length, 0);
        const bool singular = prm.longIndel > 0 && size >= prm.longIndel && slide < size && rs.reads[e.read].mapq >= 20;
        if (((int)(j - i) >= prm.minAltReads && j - i >= prm.minIndelFraction * d) || singular) {
            hot.push_back({e.low, std::max(high, e.low + 1)});
            for (size_t a = i, b; a < j; a = b) {
                const IndelEvent& x = pile.indels[a];
                for (b = a; b < j && pile.indels[b].length == x.length && pile.indels[b].key == x.key;) b++;
                if (!singular && ((int)(b - a) < prm.minAltReads || b - a < 0.5 * prm.minIndelFraction * d)) continue;
                if (prm.filtered)
                    for (size_t c = a; c < b; c++) recurrent[pile.indels[c].op] = 1;
                Candidate c{x.pos, x.pos + std::max(-x.length, 0), "", (double)(b - a) * 0.5};
                for (int u = 0; u < x.length; u++)
                    c.bases += (char)rs.seq[rs.reads[x.read].seq + x.query + ((u - x.rotation) % x.length + x.length) % x.length];
                extra.push_back(std::move(c));
            }
        }
        i = j;
    }
    if (prm.assemble) {
        // Clip pile-ups hint at indels the mapper could not place.
        std::vector<int> ids;
        size_t next = 0;
        for (size_t ci = 0; ci < clips.size(); ci++) {
            const Interval& c = clips[ci];
            if (c.end - c.start > 200 || clipReads[ci] < 3 || clipReads[ci] < 0.1 * pile.depth[c.start]) continue;
            while (next < rs.reads.size() && rs.reads[next].end - s.origin + 200 < c.start) next++;
            ids.clear();
            for (size_t r = next; r < rs.reads.size() && rs.reads[r].pos - s.origin < c.end + 200; r++)
                if (rs.reads[r].end - s.origin > c.start - 200 && rs.reads[r].mapq >= 10) ids.push_back(r);
            if (ids.size() > 1000) continue;
            size_t before = extra.size();
            assembleCore(s, rs, ids, c.start, c.end + 1, extra);
#ifdef CORESPAN_TRACE
            if (getenv("CORESPAN_CLIPS")) {
                fprintf(stderr, "clip %lld-%lld reads %zu", (long long)s.origin + c.start + 1, (long long)s.origin + c.end + 1, ids.size());
                for (size_t k = before; k < extra.size(); k++) fprintf(stderr, " [%lld -%d +%zu w%.0f]", (long long)s.origin + extra[k].start, extra[k].end - extra[k].start, extra[k].bases.size(), extra[k].weight);
                fprintf(stderr, "\n");
            }
#endif
            for (size_t k = before; k < extra.size(); k++) {
                Interval h{extra[k].start, std::max(extra[k].end, extra[k].start + 1)};
                // Cover every equivalent placement of the change.
                if (extra[k].bases.empty())
                    while (h.end < n - 1 && s.ref[h.end] == s.ref[h.start + (h.end - extra[k].end)]) h.end++;
                hot.push_back(h);
            }
        }
    }
    std::sort(hot.begin(), hot.end(), [](const Interval& a, const Interval& b) { return a.start != b.start ? a.start < b.start : a.end < b.end; });
    std::vector<Interval> cores;
    for (const Interval& h : hot) {
        if (!cores.empty() && h.start - cores.back().end < prm.mergeGap && std::max(h.end, cores.back().end) - cores.back().start <= prm.maxCore)
            cores.back().end = std::max(cores.back().end, h.end);
        else cores.push_back(h);
    }
    CoreCaller caller(s, rs, pile, recurrent, model, prm);
    int previous = 0;
    std::vector<Variant> found;
    for (size_t i = 0; i < cores.size(); i++) {
        int a = cores[i].start - prm.corePad, b = cores[i].end + prm.corePad;
        a = std::max({a, previous, 1});
        if (i + 1 < cores.size()) b = std::min(b, std::max(cores[i].end, cores[i + 1].start));
        b = std::min(b, n - 1);
        previous = b;
        if (a >= b || b <= start || a >= end) continue;
        caller.run(a, b, extra, found);
    }
    for (Variant& v : found)
        if (v.pos - s.origin >= start && v.pos - s.origin < end) out.push_back(std::move(v));
}

}  // namespace cs
