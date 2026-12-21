// Chunk-wise diploid variant calling.
#pragma once
#include <string>
#include <vector>

#include "io.hpp"
#include "model.hpp"
#include "pairhmm.hpp"

namespace cs {

struct Params {
    int minMapq = 5;
    int minBaseQ = 15;           // mismatches below this quality are ignored
    int minAltReads = 2;
    double minSnpFraction = 0.10;
    double minIndelFraction = 0.08;
    int longIndel = 5;           // indels this long need a single read, 0 disables
    int mergeGap = 12;           // activity closer than this shares a core
    int corePad = 5;
    int flank = 60;              // haplotype context on both sides of a core
    int slack = 8;               // band half width
    int maxCore = 220;
    int maxHaplotypes = 24;
    int maxFragments = 250;
    int refineRounds = 0;        // recombination of events around the best haplotype pair
    int refineEvents = 10;       // best supported events that are toggled
    double refFloor = 1e-4;      // least probability of a stray fragment on the reference haplotype
    double altFloor = 2e-3;      // same for haplotypes that carry events
    bool assemble = true;        // local assembly around clip pile-ups
    double minQual = 5; 
    int chunk = 1 << 15;
    int pad = 1200;
    double artifactPrior = 3e-4; // strand-specific error site relative to a variant
    bool spelled = true;         // use the sequences reads spell across a core
    bool filtered = false;       // spell haplotypes from recurrent differences only
    bool scales = true;          // integrate over per-locus slip multipliers
    double scaleMargin = 12;     // log-odds margin that makes this unnecessary
    double skewPrior = 3e-5;     // recurrent error with an arbitrary allele fraction
    double skewIndelPrior = 1e-5;
    double mapqScale = 1.5;      // QUAL cap per unit of alternate mapping quality
    bool phase = false;          // label reads by haplotype before calling
    double tagTrust = 0.97;      // reliability of a haplotype label
    static Params defaults(Tech tech);
};

struct Variant {
    int64_t pos = 0;  // 0-based
    std::string ref;
    std::vector<std::string> alts;
    int gt[2] = {0, 0};
    double qual = 0, gq = 0;
    int depth = 0;
    std::vector<int> ad;
    int altForward = 0, altReverse = 0, refForward = 0, refReverse = 0;
    double altMapq = 0;
    std::string filter = "PASS";
    std::string note;
};

struct Interval {
    int start, end;
};

// Reference slice and derived annotation of a chunk.
struct Slice {
    int64_t origin = 0;
    std::vector<uint8_t> ref;
    int size() const { return ref.size(); }
};

struct IndelEvent {
    int pos;        // slice coordinate of the first affected base, left-aligned
    int length;     // positive insertion, negative deletion
    uint64_t key;   // inserted sequence hash
    int read;
    int low, high;  // span over which the event can slide
    int query;      // read offset of inserted bases, rotated by the slide
    int rotation;
    uint32_t op;    // index of the CIGAR operation
};

struct Pileup {
    std::vector<int32_t> depth;
    std::vector<uint16_t> alt[4], altReverse[4];
    std::vector<uint16_t> clip;
    std::vector<IndelEvent> indels;
    void build(const Slice& s, const ReadSet& rs, const Params& p);
};

// Gather error statistics over [start, end) of the slice.
void calibrate(const Slice& s, const ReadSet& rs, const Pileup& pile, int start, int end, Tech tech, Counts& out);

void phaseReads(const Slice& s, ReadSet& rs, const Pileup& pile, const Model& model, const Params& p);

// Call variants whose position lies in [start, end) of the slice.
void callChunk(const Slice& s, ReadSet& rs, const Pileup& pile, const Model& model, const Params& p, int start, int end,
               std::vector<Variant>& out);

// Replacement of ref[start, end) by bases, proposed as a haplotype.
struct Candidate {
    int start, end;
    std::string bases;
    double weight;
};

// Assemble the reads around ref[start, end) and append every supported detour
// from the reference (assemble.cpp).
void assembleCore(const Slice& s, const ReadSet& rs, const std::vector<int>& reads, int start, int end,
                  std::vector<Candidate>& out);

}  // namespace cs
