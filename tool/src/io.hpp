// Memory-mapped FASTA and coordinate-sorted BAM access.
#pragma once
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace cs {

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

class Mapped {
public:
    explicit Mapped(const std::string& path);
    ~Mapped();
    Mapped(const Mapped&) = delete;
    Mapped& operator=(const Mapped&) = delete;
    const uint8_t* data = nullptr;
    size_t size = 0;
};

struct FastaContig {
    std::string name;
    int64_t length, offset, lineBases, lineBytes;
};

class Fasta {
public:
    explicit Fasta(const std::string& path);
    // Base codes 0..3 for ACGT and 4 for anything else.
    void fetch(int contig, int64_t start, int64_t end, std::vector<uint8_t>& out) const;
    std::vector<FastaContig> contigs;

private:
    Mapped map_;
};

struct Read {
    int32_t pos, end;     // 0-based half-open reference span
    uint32_t seq;         // offset of bases and qualities in the arena
    int32_t length;
    uint32_t cigar;       // offset of CIGAR operations
    int32_t nCigar;
    uint64_t name;        // hash shared by mates
    int32_t insert;
    uint16_t flag;
    uint8_t mapq;
    int32_t block;        // phase block, -1 when unphased
    float phase;          // log odds of haplotype one over haplotype two
    uint32_t vote, votes; // sites behind the phase score
    bool reverse() const { return flag & 16; }
};

// Contribution of one heterozygous site to the phase score of a read.
struct PhaseVote {
    int32_t pos;
    float value;
};

struct ReadSet {
    std::vector<Read> reads;
    std::vector<PhaseVote> votes;
    std::vector<uint8_t> seq, qual;
    std::vector<uint32_t> cigar;
    void clear() {
        reads.clear();
        votes.clear();
        seq.clear();
        qual.clear();
        cigar.clear();
    }
};

enum class Tech { Illumina, HiFi, Ont };

class Bam {
public:
    explicit Bam(const std::string& path);
    // Append reads overlapping [start, end) that pass the flag and MAPQ filter,
    // stopping early once limit reads were found.
    void fetch(int tid, int64_t start, int64_t end, int minMapq, ReadSet& out, size_t limit = SIZE_MAX) const;
    // Rough number of reference bases with reads, from the index alone.
    int64_t extent() const;
    bool hasData(int tid, int64_t start, int64_t end) const;
    int find(const std::string& name) const;
    std::vector<std::string> names;
    std::vector<int64_t> lengths;
    std::string sample = "SAMPLE";
    Tech tech = Tech::Illumina;

private:
    void parseHeader(const std::string& text);
    bool loadIndex(const std::string& path);
    void scanIndex();
    Mapped map_;
    uint64_t firstRecord_ = 0;
    std::vector<std::vector<uint64_t>> linear_;  // first virtual offset per 16 kb
};

}  // namespace cs
