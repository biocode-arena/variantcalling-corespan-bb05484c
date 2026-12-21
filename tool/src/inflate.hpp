// DEFLATE (RFC 1951) decoder for BGZF blocks. Written from the RFC.
#pragma once
#include <cstdint>
#include <cstring>

namespace cs {

class Inflater {
    // Table entry: value<<16 | extra<<8 | kind<<4 | codeLength
    enum Kind : uint32_t { kLit = 0, kLen = 1, kEnd = 2, kSub = 3, kBad = 4 };
    static constexpr int kLitBits = 11, kDistBits = 9;
    uint32_t lit_[1 << kLitBits << 1 | 4096];
    uint32_t dist_[1 << kDistBits << 1 | 4096];

    static uint32_t entry(uint32_t value, uint32_t extra, uint32_t kind, uint32_t len) {
        return value << 16 | extra << 8 | kind << 4 | len;
    }
    static uint32_t litSymbol(int s, int len) {
        static const uint16_t base[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
        static const uint8_t extra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
        if (s < 256) return entry(s, 0, kLit, len);
        if (s == 256) return entry(0, 0, kEnd, len);
        if (s > 285) return entry(0, 0, kBad, len);
        return entry(base[s - 257], extra[s - 257], kLen, len);
    }
    static uint32_t distSymbol(int s, int len) {
        static const uint16_t base[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
        if (s > 29) return entry(0, 0, kBad, len);
        return entry(base[s], s < 4 ? 0 : (s >> 1) - 1, kLen, len);
    }
    static uint32_t reverse(uint32_t code, int len) {
        uint32_t r = 0;
        for (int i = 0; i < len; i++) r |= (code >> i & 1) << (len - 1 - i);
        return r;
    }
    template <class Symbol>
    static bool build(const uint8_t* lens, int n, uint32_t* table, int primary, Symbol symbol) {
        int count[16] = {0};
        for (int i = 0; i < n; i++) count[lens[i]]++;
        count[0] = 0;
        uint32_t next[16], code = 0;
        for (int l = 1; l < 16; l++) {
            code = (code + count[l - 1]) << 1;
            next[l] = code;
            if (code + count[l] > (1u << l)) return false;
        }
        for (int i = 0; i < 1 << primary; i++) table[i] = entry(0, 0, kBad, 1);
        // Longest code sharing each primary prefix decides the subtable width.
        uint8_t width[1 << kLitBits];
        memset(width, 0, sizeof width);
        uint32_t probe[16];
        memcpy(probe, next, sizeof probe);
        for (int i = 0; i < n; i++)
            if (lens[i]) {
                uint32_t r = reverse(probe[lens[i]]++, lens[i]);
                if (lens[i] > primary) {
                    uint8_t& w = width[r & ((1 << primary) - 1)];
                    if (lens[i] - primary > w) w = lens[i] - primary;
                }
            }
        uint32_t top = 1u << primary;
        for (int i = 0; i < 1 << primary; i++)
            if (width[i]) {
                table[i] = entry(top, width[i], kSub, primary);
                for (int j = 0; j < 1 << width[i]; j++) table[top + j] = entry(0, 0, kBad, 1);
                top += 1u << width[i];
            }
        for (int i = 0; i < n; i++) {
            int l = lens[i];
            if (!l) continue;
            uint32_t r = reverse(next[l]++, l);
            if (l <= primary) {
                uint32_t e = symbol(i, l);
                for (uint32_t j = r; j < 1u << primary; j += 1u << l) table[j] = e;
            } else {
                uint32_t p = table[r & ((1 << primary) - 1)];
                uint32_t start = p >> 16, w = p >> 8 & 255, sub = l - primary;
                uint32_t e = symbol(i, sub);
                for (uint32_t j = r >> primary; j < 1u << w; j += 1u << sub) table[start + j] = e;
            }
        }
        return true;
    }

public:
    // The input must be readable for 8 bytes past inEnd and the output buffer
    // must have at least 64 bytes of slack past outSize.
    bool run(const uint8_t* in, const uint8_t* inEnd, uint8_t* out, size_t outSize) {
        uint8_t *const outStart = out, *const outEnd = out + outSize;
        uint64_t bits = 0;
        unsigned have = 0;
        auto refill = [&] {
            uint64_t w;
            memcpy(&w, in, 8);
            bits |= w << have;
            in += (63 - have) >> 3;
            have |= 56;
        };
        auto take = [&](unsigned n) {
            uint64_t v = bits & ((1ull << n) - 1);
            bits >>= n;
            have -= n;
            return (uint32_t)v;
        };
        for (;;) {
            if (in > inEnd + 8) return false;
            refill();
            uint32_t last = take(1), type = take(2);
            if (type == 0) {
                take(have & 7);
                in -= have >> 3;
                bits = 0;
                have = 0;
                if (in + 4 > inEnd) return false;
                uint32_t len = in[0] | in[1] << 8;
                in += 4;
                if (in + len > inEnd || out + len > outEnd) return false;
                memcpy(out, in, len);
                in += len;
                out += len;
            } else if (type == 3) {
                return false;
            } else {
                uint8_t lens[320 + 160];
                int nLit = 288, nDist = 30;
                if (type == 1) {
                    memset(lens, 8, 144);
                    memset(lens + 144, 9, 112);
                    memset(lens + 256, 7, 24);
                    memset(lens + 280, 8, 8);
                    memset(lens + 288, 5, 30);
                } else {
                    static const uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
                    nLit = take(5) + 257;
                    nDist = take(5) + 1;
                    int nCode = take(4) + 4;
                    uint8_t cl[19] = {0};
                    for (int i = 0; i < nCode; i++) {
                        if (have < 3) refill();
                        cl[order[i]] = take(3);
                    }
                    uint32_t small[1 << 7 | 128];
                    if (!build(cl, 19, small, 7, [](int s, int l) { return entry(s, 0, kLit, l); })) return false;
                    int i = 0;
                    while (i < nLit + nDist) {
                        if (in > inEnd + 8) return false;
                        refill();
                        uint32_t e = small[bits & 127];
                        if ((e >> 4 & 15) == kBad) return false;
                        take(e & 15);
                        uint32_t s = e >> 16;
                        if (s < 16) {
                            lens[i++] = s;
                            continue;
                        }
                        uint8_t v = 0;
                        int rep;
                        if (s == 16) {
                            if (!i) return false;
                            v = lens[i - 1];
                            rep = 3 + take(2);
                        } else if (s == 17) {
                            rep = 3 + take(3);
                        } else {
                            rep = 11 + take(7);
                        }
                        if (i + rep > nLit + nDist) return false;
                        memset(lens + i, v, rep);
                        i += rep;
                    }
                }
                if (!build(lens, nLit, lit_, kLitBits, litSymbol)) return false;
                if (!build(lens + nLit, nDist, dist_, kDistBits, distSymbol)) return false;
                for (;;) {
                    if (in > inEnd + 8) return false;
                    refill();
                    uint32_t e = lit_[bits & ((1 << kLitBits) - 1)];
                    if ((e >> 4 & 15) == kLit && (e & 15) <= 15 && out < outEnd) {
                        take(e & 15);
                        *out++ = e >> 16;
                        e = lit_[bits & ((1 << kLitBits) - 1)];
                        if ((e >> 4 & 15) == kLit && out < outEnd) {
                            take(e & 15);
                            *out++ = e >> 16;
                            continue;
                        }
                        refill();
                    }
                    if ((e >> 4 & 15) == kSub) {
                        take(kLitBits);
                        e = lit_[(e >> 16) + (bits & ((1u << (e >> 8 & 15)) - 1))];
                    }
                    take(e & 15);
                    uint32_t kind = e >> 4 & 15;
                    if (kind == kLit) {
                        if (out >= outEnd) return false;
                        *out++ = e >> 16;
                        continue;
                    }
                    if (kind == kEnd) break;
                    if (kind != kLen) return false;
                    uint32_t len = (e >> 16) + take(e >> 8 & 15);
                    uint32_t d = dist_[bits & ((1 << kDistBits) - 1)];
                    if ((d >> 4 & 15) == kSub) {
                        take(kDistBits);
                        d = dist_[(d >> 16) + (bits & ((1u << (d >> 8 & 15)) - 1))];
                    }
                    take(d & 15);
                    if ((d >> 4 & 15) != kLen) return false;
                    uint32_t off = (d >> 16) + take(d >> 8 & 15);
                    if (off > (size_t)(out - outStart) || len > (size_t)(outEnd - out)) return false;
                    const uint8_t* from = out - off;
                    uint8_t* stop = out + len;
                    if (off >= 8) {
                        do {
                            memcpy(out, from, 8);
                            out += 8;
                            from += 8;
                        } while (out < stop);
                    } else {
                        while (out < stop) *out++ = *from++;
                    }
                    out = stop;
                }
            }
            if (last) break;
        }
        return out == outEnd;
    }
};

}  // namespace cs
