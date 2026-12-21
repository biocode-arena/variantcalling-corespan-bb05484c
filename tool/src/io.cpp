#include "io.hpp"

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>

#include "inflate.hpp"

namespace cs {

Mapped::Mapped(const std::string& path) {
    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) throw Error("cannot open " + path);
    struct stat st;
    if (fstat(fd, &st) || st.st_size == 0) {
        close(fd);
        throw Error("cannot read " + path);
    }
    size = st.st_size;
    void* p = mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
    close(fd);
    if (p == MAP_FAILED) throw Error("cannot map " + path);
    data = static_cast<const uint8_t*>(p);
}

Mapped::~Mapped() {
    if (data) munmap(const_cast<uint8_t*>(data), size);
}

Fasta::Fasta(const std::string& path) : map_(path) {
    std::ifstream in(path + ".fai");
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream f(line);
        FastaContig c;
        if (std::getline(f, c.name, '\t') && f >> c.length >> c.offset >> c.lineBases >> c.lineBytes && c.lineBases > 0)
            contigs.push_back(c);
    }
    if (contigs.empty()) throw Error("missing or invalid FASTA index " + path + ".fai");
    for (auto& c : contigs)
        if (c.offset + (c.length ? (c.length - 1) / c.lineBases * c.lineBytes + (c.length - 1) % c.lineBases : 0) >= (int64_t)map_.size)
            throw Error("FASTA index does not match the FASTA");
}

void Fasta::fetch(int contig, int64_t start, int64_t end, std::vector<uint8_t>& out) const {
    static const auto table = [] {
        std::vector<uint8_t> t(256, 4);
        const char* s = "ACGTacgt";
        for (int i = 0; i < 8; i++) t[(uint8_t)s[i]] = i & 3;
        return t;
    }();
    const FastaContig& c = contigs[contig];
    start = std::max<int64_t>(start, 0);
    end = std::min(end, c.length);
    out.resize(std::max<int64_t>(end - start, 0));
    for (int64_t p = start; p < end;) {
        int64_t col = p % c.lineBases, n = std::min(c.lineBases - col, end - p);
        const uint8_t* s = map_.data + c.offset + p / c.lineBases * c.lineBytes + col;
        uint8_t* d = out.data() + (p - start);
        for (int64_t i = 0; i < n; i++) d[i] = table[s[i]];
        p += n;
    }
}

namespace {

uint16_t u16(const uint8_t* p) { return p[0] | p[1] << 8; }
uint32_t u32(const uint8_t* p) {
    uint32_t v;
    memcpy(&v, p, 4);
    return v;
}
uint64_t u64(const uint8_t* p) {
    uint64_t v;
    memcpy(&v, p, 8);
    return v;
}

// Sequential reader of the uncompressed stream, addressed by virtual offsets.
class Stream {
public:
    Stream(const Mapped& file, uint64_t voffset) : file_(file), block_(voffset >> 16) {
        if (load()) at_ = std::min<size_t>(voffset & 0xffff, buf_.size());
    }
    // Pointer to n contiguous bytes, or null at the end of the file.
    const uint8_t* need(size_t n) {
        while (buf_.size() - at_ < n)
            if (!load()) return nullptr;
        return buf_.data() + at_;
    }
    void skip(size_t n) { at_ += n; }
    uint64_t tell() {
        while (at_ == buf_.size())
            if (!load()) return block_ << 16;
        // The current byte lies in the most recent block or an earlier one.
        for (size_t i = starts_.size(); i-- > 0;)
            if (at_ >= starts_[i].first) return starts_[i].second << 16 | (at_ - starts_[i].first);
        return 0;
    }

private:
    bool load() {
        for (;;) {
            if (block_ + 26 > file_.size) return false;
            const uint8_t* p = file_.data + block_;
            if (p[0] != 31 || p[1] != 139 || p[2] != 8 || !(p[3] & 4)) throw Error("corrupt BGZF block");
            uint32_t xlen = u16(p + 10), bsize = 0;
            for (uint32_t i = 0; i + 4 <= xlen;) {
                const uint8_t* x = p + 12 + i;
                if (x[0] == 'B' && x[1] == 'C') bsize = u16(x + 4) + 1;
                i += 4 + u16(x + 2);
            }
            if (bsize < xlen + 20 || block_ + bsize > file_.size) throw Error("truncated BGZF block");
            uint32_t isize = u32(p + bsize - 4);
            if (isize > 65536) throw Error("corrupt BGZF block size");
            uint64_t here = block_;
            block_ += bsize;
            if (!isize) continue;
            // Drop consumed bytes before appending the next block.
            if (at_ > (1u << 20) || at_ == buf_.size()) {
                buf_.erase(buf_.begin(), buf_.begin() + at_);
                at_ = 0;
                starts_.clear();
            }
            size_t old = buf_.size();
            starts_.push_back({old, here});
            buf_.resize(old + isize + 64);
            const uint8_t *in = p + 12 + xlen, *inEnd = p + bsize - 8;
            bool ok;
            if (block_ + 64 > file_.size) {
                std::vector<uint8_t> copy(in, inEnd);
                size_t n = copy.size();
                copy.resize(n + 64);
                ok = inflater_->run(copy.data(), copy.data() + n, buf_.data() + old, isize);
            } else {
                ok = inflater_->run(in, inEnd, buf_.data() + old, isize);
            }
            if (!ok) throw Error("corrupt DEFLATE stream");
            buf_.resize(old + isize);
            return true;
        }
    }
    const Mapped& file_;
    uint64_t block_;
    std::vector<uint8_t> buf_;
    std::vector<std::pair<size_t, uint64_t>> starts_;
    size_t at_ = 0;
    std::unique_ptr<Inflater> inflater_ = std::make_unique<Inflater>();
};

}  // namespace

Bam::Bam(const std::string& path) : map_(path) {
    Stream s(map_, 0);
    const uint8_t* p = s.need(8);
    if (!p || memcmp(p, "BAM\1", 4)) throw Error("not a BAM file: " + path);
    uint32_t n = u32(p + 4);
    s.skip(8);
    if (!(p = s.need(n))) throw Error("truncated BAM header");
    std::string text((const char*)p, n);
    s.skip(n);
    if (!(p = s.need(4))) throw Error("truncated BAM header");
    uint32_t refs = u32(p);
    s.skip(4);
    for (uint32_t i = 0; i < refs; i++) {
        if (!(p = s.need(4))) throw Error("truncated BAM header");
        uint32_t l = u32(p);
        if (!l || !(p = s.need(8 + l))) throw Error("truncated BAM header");
        names.emplace_back((const char*)p + 4, l - 1);
        lengths.push_back(u32(p + 4 + l));
        s.skip(8 + l);
    }
    firstRecord_ = s.tell();
    parseHeader(text);
    std::string alt = path.size() > 4 ? path.substr(0, path.size() - 4) + ".bai" : path;
    if (!loadIndex(path + ".bai") && !loadIndex(alt)) scanIndex();
}

void Bam::parseHeader(const std::string& text) {
    std::istringstream in(text);
    std::string line;
    int groups = 0, declared = 0;
    std::string platform;
    while (std::getline(in, line)) {
        if (line.compare(0, 3, "@RG")) continue;
        groups++;
        std::istringstream f(line);
        std::string field;
        while (std::getline(f, field, '\t')) {
            if (!field.compare(0, 3, "SM:") && field.size() > 3) sample = field.substr(3);
            if (!field.compare(0, 3, "PL:")) {
                std::string v = field.substr(3);
                for (char& c : v) c = toupper((unsigned char)c);
                if (declared && v != platform) throw Error("read groups declare different platforms");
                platform = v;
                declared++;
            }
        }
    }
    if (!declared) return;
    if (declared != groups) throw Error("some read groups omit the platform");
    if (platform == "ILLUMINA") tech = Tech::Illumina;
    else if (platform == "PACBIO") tech = Tech::HiFi;
    else if (platform == "ONT") tech = Tech::Ont;
    else throw Error("unsupported platform " + platform);
}

bool Bam::loadIndex(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::string data((std::istreambuf_iterator<char>(in)), {});
    const uint8_t *p = (const uint8_t*)data.data(), *end = p + data.size();
    if (data.size() < 8 || memcmp(p, "BAI\1", 4)) return false;
    uint32_t refs = u32(p + 4);
    p += 8;
    if (refs != names.size()) return false;
    linear_.assign(refs, {});
    for (uint32_t r = 0; r < refs; r++) {
        if (end - p < 4) return false;
        uint32_t bins = u32(p);
        p += 4;
        for (uint32_t b = 0; b < bins; b++) {
            if (end - p < 8) return false;
            uint64_t bytes = 8 + 16ull * u32(p + 4);
            if ((uint64_t)(end - p) < bytes) return false;
            p += bytes;
        }
        if (end - p < 4) return false;
        uint32_t n = u32(p);
        p += 4;
        if ((uint64_t)(end - p) < 8ull * n) return false;
        linear_[r].resize(n);
        for (uint32_t i = 0; i < n; i++) linear_[r][i] = u64(p + 8 * i);
        p += 8ull * n;
    }
    for (auto& v : linear_)  // windows without reads take the next offset
        for (size_t i = v.size(); i-- > 1;)
            if (!v[i - 1]) v[i - 1] = v[i];
    return true;
}

void Bam::scanIndex() {
    linear_.assign(names.size(), {});
    Stream s(map_, firstRecord_);
    for (;;) {
        uint64_t at = s.tell();
        const uint8_t* p = s.need(4);
        if (!p) break;
        uint32_t size = u32(p);
        if (!(p = s.need(4 + size)) || size < 32) throw Error("truncated BAM record");
        p += 4;
        int32_t tid = u32(p), pos = u32(p + 4);
        if (tid >= 0 && tid < (int)names.size() && pos >= 0) {
            int64_t e = pos;
            const uint8_t* c = p + 32 + p[8];
            for (int i = 0; i < u16(p + 12); i++) {
                uint32_t op = u32(c + 4 * i);
                if (0x18d >> (op & 15) & 1) e += op >> 4;
            }
            auto& v = linear_[tid];
            size_t w = std::max<int64_t>(e - 1, pos) >> 14;
            if (v.size() <= w) v.resize(w + 1, 0);
            for (size_t i = pos >> 14; i <= w; i++)
                if (!v[i]) v[i] = at;
        }
        s.skip(4 + size);
    }
    for (auto& v : linear_)
        for (size_t i = v.size(); i-- > 1;)
            if (!v[i - 1]) v[i - 1] = v[i];
}

int Bam::find(const std::string& name) const {
    for (size_t i = 0; i < names.size(); i++)
        if (names[i] == name) return i;
    return -1;
}

bool Bam::hasData(int tid, int64_t start, int64_t) const {
    const auto& v = linear_[tid];
    return !v.empty() && (size_t)(start >> 14) < v.size();
}

int64_t Bam::extent() const {
    int64_t windows = 0;
    for (auto& v : linear_)
        for (size_t i = 0; i < v.size(); i++) windows += i + 1 == v.size() || v[i] != v[i + 1];
    return windows << 14;
}

void Bam::fetch(int tid, int64_t start, int64_t end, int minMapq, ReadSet& out, size_t limit) const {
    static const uint8_t code[16] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};
    const auto& v = linear_[tid];
    start = std::max<int64_t>(start, 0);
    size_t w = start >> 14;
    if (w >= v.size() || !v[w]) return;
    Stream s(map_, v[w]);
    for (;;) {
        const uint8_t* p = s.need(4);
        if (!p) break;
        uint32_t size = u32(p);
        if (size < 32 || !(p = s.need(4 + (size_t)size))) throw Error("truncated BAM record");
        s.skip(4 + (size_t)size);
        p += 4;
        const uint8_t* stop = p + size;
        int32_t rid = u32(p), pos = u32(p + 4);
        if (rid != tid) {
            if (rid > tid || rid < 0) break;
            continue;
        }
        if (pos >= end) break;
        Read r;
        r.flag = u16(p + 14);
        r.mapq = p[9];
        if (r.flag & 0xf04 || r.mapq < minMapq) continue;
        r.pos = pos;
        r.length = u32(p + 16);
        r.nCigar = u16(p + 12);
        r.insert = (int32_t)u32(p + 28);
        if (r.length <= 0 || r.nCigar == 0) continue;
        const uint8_t *name = p + 32, *ops = name + p[8], *bases = ops + 4 * r.nCigar;
        const uint8_t *quals = bases + (r.length + 1) / 2, *tags = quals + r.length;
        if (tags > stop) throw Error("corrupt BAM record");
        // Long CIGARs live in the CG tag behind a placeholder.
        if (r.nCigar == 2 && (u32(ops) & 15) == 4 && (int)(u32(ops) >> 4) == r.length) {
            for (const uint8_t* t = tags; t + 3 < stop;) {
                char type = t[2];
                size_t n;
                if (type == 'Z' || type == 'H') n = strnlen((const char*)t + 3, stop - t - 3) + 1;
                else if (type == 'B') {
                    char sub = t[3];
                    n = 5 + (size_t)u32(t + 4) * (sub == 'c' || sub == 'C' ? 1 : sub == 's' || sub == 'S' ? 2 : 4);
                    if (t[0] == 'C' && t[1] == 'G' && t + 3 + n <= stop) {
                        ops = t + 8;
                        r.nCigar = u32(t + 4);
                    }
                } else n = type == 'A' || type == 'c' || type == 'C' ? 1 : type == 's' || type == 'S' ? 2 : 4;
                t += 3 + n;
            }
        }
        int64_t span = 0, query = 0;
        for (int i = 0; i < r.nCigar; i++) {
            uint32_t op = u32(ops + 4 * i);
            if (0x18d >> (op & 15) & 1) span += op >> 4;
            if (0x193 >> (op & 15) & 1) query += op >> 4;
        }
        r.end = pos + span;
        if (r.end <= start || query != r.length || !span) continue;
        r.cigar = out.cigar.size();
        for (int i = 0; i < r.nCigar; i++) out.cigar.push_back(u32(ops + 4 * i));
        r.seq = out.seq.size();
        out.seq.resize(r.seq + r.length);
        out.qual.resize(r.seq + r.length);
        uint8_t *sq = out.seq.data() + r.seq, *ql = out.qual.data() + r.seq;
        for (int i = 0; i < r.length; i++) sq[i] = code[bases[i >> 1] >> (i & 1 ? 0 : 4) & 15];
        if (quals[0] == 0xff) memset(ql, 20, r.length);
        else
            for (int i = 0; i < r.length; i++) ql[i] = std::min<uint8_t>(quals[i], 93);
        uint64_t h = 1469598103934665603ull;
        for (const uint8_t* c = name; *c; c++) h = (h ^ *c) * 1099511628211ull;
        r.name = h ^ h >> 29;
#ifdef CORESPAN_TRACE
        // Development only: thin the input to CORESPAN_KEEP=<percent>.<seed>
        static const double keep = getenv("CORESPAN_KEEP") ? atof(getenv("CORESPAN_KEEP")) : 100;
        uint64_t z = (r.name + (uint64_t)std::llround((keep - (int)keep) * 10) * 0x9e3779b97f4a7c15ull) * 0xbf58476d1ce4e5b9ull;
        if ((z ^ z >> 31) % 100 >= (uint64_t)keep) {
            out.cigar.resize(r.cigar);
            out.seq.resize(r.seq);
            out.qual.resize(r.seq);
            continue;
        }
#endif
        r.block = -1;
        r.phase = 0;
        r.vote = r.votes = 0;
        out.reads.push_back(r);
        if (out.reads.size() >= limit) return;
    }
}

}  // namespace cs
