// Local de Bruijn assembly of a core and its surroundings. It recovers alleles
// that no single read spells between the anchors, mostly longer indels whose
// reads were soft-clipped by the mapper.
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <string_view>
#include <unordered_map>

#include "caller.hpp"

namespace cs {

namespace {

struct Node {
    int32_t next[4] = {-1, -1, -1, -1};
    uint16_t weight[4] = {0, 0, 0, 0};
    int32_t refIndex = -1;
};

class Graph {
public:
    Graph(int k) : k_(k) {}

    // Index the reference first so that its k-mers can be checked for repeats.
    bool addReference(const uint8_t* s, int n) {
        for (int i = 0; i + k_ <= n; i++) {
            if (memchr(s + i, 4, k_)) return false;
            int v = node(s + i);
            if (nodes_[v].refIndex >= 0) return false;
            nodes_[v].refIndex = i;
            if (i) nodes_[previous_].next[s[i + k_ - 1]] = v;
            previous_ = v;
        }
        return n >= k_;
    }
    void addRead(const uint8_t* s, const uint8_t* q, int n, int minQ) {
        int run = 0, before = -1;
        for (int i = 0; i < n; i++) {
            if (s[i] > 3 || q[i] < minQ) {
                run = 0;
                before = -1;
                continue;
            }
            if (++run < k_) continue;
            int v = node(s + i - k_ + 1);
            if (before >= 0) {
                nodes_[before].next[s[i]] = v;
                if (nodes_[before].weight[s[i]] < 65535) nodes_[before].weight[s[i]]++;
            }
            before = v;
        }
    }
    // Follow supported edges away from reference position [from, to) until they
    // rejoin the reference; each detour yields an alternative sequence.
    struct Detour {
        int leave, rejoin;  // reference bases kept before and dropped until
        std::string bases;
        double weight;
    };
    void detours(int from, int to, int minWeight, int maxLength, std::vector<Detour>& out) const {
        for (const Node& start : nodes_) {
            if (start.refIndex < from || start.refIndex > to) continue;
            int refBase = -1;
            for (int b = 0; b < 4; b++)
                if (start.next[b] >= 0 && nodes_[start.next[b]].refIndex == start.refIndex + 1) refBase = b;
            for (int b = 0; b < 4; b++) {
                if (b == refBase || start.next[b] < 0 || start.weight[b] < minWeight) continue;
                walk(start, b, minWeight, maxLength, out);
            }
        }
    }

private:
    int node(const uint8_t* s) {
        auto it = index_.emplace(std::string_view((const char*)s, k_), (int)nodes_.size());
        if (it.second) nodes_.emplace_back();
        return it.first->second;
    }
    void walk(const Node& start, int base, int minWeight, int maxLength, std::vector<Detour>& out) const {
        struct State {
            int node;
            std::string bases;
            double weight;
        };
        std::vector<State> stack{{start.next[base], std::string(1, base), (double)start.weight[base]}};
        int steps = 0, found = 0;
        while (!stack.empty() && steps++ < 4000 && found < 8) {
            State s = std::move(stack.back());
            stack.pop_back();
            const Node& v = nodes_[s.node];
            if (v.refIndex >= 0) {
                // The k-mer that rejoined ends in k reference bases.
                out.push_back({start.refIndex + k_, v.refIndex + k_, s.bases, s.weight});
                found++;
                continue;
            }
            if ((int)s.bases.size() > maxLength) continue;
            // Push the weakest branch first so that strong paths are explored first.
            int order[4] = {0, 1, 2, 3};
            std::stable_sort(order, order + 4, [&](int a, int b) { return v.weight[a] < v.weight[b]; });
            for (int b : order)
                if (v.next[b] >= 0 && v.weight[b] >= minWeight) {
                    State t{v.next[b], s.bases + (char)b, std::min(s.weight, (double)v.weight[b])};
                    stack.push_back(std::move(t));
                }
        }
    }
    int k_, previous_ = -1;
    std::vector<Node> nodes_;
    std::unordered_map<std::string_view, int> index_;
};

}  // namespace

void assembleCore(const Slice& s, const ReadSet& rs, const std::vector<int>& reads, int start, int end,
                  std::vector<Candidate>& out) {
    const int margin = 160, low = std::max(start - margin, 0), high = std::min(end + margin, s.size());
    for (int k : {21, 31, 43, 61}) {
        Graph g(k);
        if (!g.addReference(&s.ref[low], high - low)) continue;
        for (int id : reads) {
            const Read& r = rs.reads[id];
            g.addRead(&rs.seq[r.seq], &rs.qual[r.seq], r.length, 12);
        }
        std::vector<Graph::Detour> found;
        g.detours(std::max(start - low - k, 0), end - low, 2, 400, found);
        for (auto& d : found) {
            int a = low + d.leave, b = low + d.rejoin;
            std::string t = d.bases;
            if (b < a) {  // rejoined upstream of the branch: a duplication
                t.append((const char*)&s.ref[b], a - b);
                b = a;
            }
            while (b > a && !t.empty() && s.ref[b - 1] == (uint8_t)t.back()) b--, t.pop_back();
            if ((int)t.size() == b - a && b - a <= 1) continue;  // substitutions come from the pileup
            if (std::abs((int)t.size() - (b - a)) > 100) continue;
            out.push_back({a, b, t, d.weight});
        }
        if (!found.empty()) break;
    }
}

}  // namespace cs
