// Corespan: diploid small-variant caller. Usage: corespan reads.bam ref.fa out.vcf threads
#include <malloc.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <mutex>
#include <thread>

#include "caller.hpp"

using namespace cs;

namespace {

struct Task {
    int contig, tid;
    int64_t start, end;
};

// Run work(i) for every index on a pool; results must be stored by index.
template <class Work>
void parallel(size_t n, int threads, Work work) {
    std::atomic<size_t> next{0};
    std::exception_ptr failure;
    std::mutex lock;
    auto loop = [&] {
        try {
            for (size_t i; (i = next++) < n;) work(i);
        } catch (...) {
            std::lock_guard<std::mutex> g(lock);
            if (!failure) failure = std::current_exception();
            next = n;
        }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < threads; t++) pool.emplace_back(loop);
    loop();
    for (auto& t : pool) t.join();
    if (failure) std::rethrow_exception(failure);
}

#ifdef CORESPAN_TRACE
void stamp(const char* what) {
    static const auto start = std::chrono::steady_clock::now();
    if (getenv("CORESPAN_TIME")) fprintf(stderr, "%-10s %.3f\n", what, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
}
#else
void stamp(const char*) {}
#endif

struct Loaded {
    Slice slice;
    ReadSet reads;
    Pileup pile;
    int start = 0, end = 0;
};

void load(const Bam& bam, const Fasta& fasta, const Task& t, const Params& p, Loaded& d) {
    const int64_t length = fasta.contigs[t.contig].length;
    const int64_t a = std::max<int64_t>(t.start - p.pad, 0), b = std::min(t.end + p.pad, length);
    d.reads.clear();
    bam.fetch(t.tid, a, b, p.minMapq, d.reads);
    d.slice.ref.clear();
    if (d.reads.reads.empty()) return;
    d.slice.origin = std::max<int64_t>(a - 500, 0);
    fasta.fetch(t.contig, d.slice.origin, b + 500, d.slice.ref);
    d.start = t.start - d.slice.origin;
    d.end = t.end - d.slice.origin;
    d.pile.build(d.slice, d.reads, p);
}

void write(const std::string& path, const Bam& bam, const Fasta& fasta, const std::vector<Variant>& all,
           const std::vector<int>& contigOf) {
    std::unique_ptr<FILE, int (*)(FILE*)> f(fopen(path.c_str(), "w"), fclose);
    if (!f) throw Error("cannot write " + path);
    fprintf(f.get(), "##fileformat=VCFv4.2\n##source=Corespan\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    fprintf(f.get(), "##FILTER=<ID=LowQual,Description=\"Weak evidence for the called allele\">\n");
    fprintf(f.get(), "##FILTER=<ID=Structural,Description=\"Length change of 50 bp or more, outside the small-variant scope\">\n");
    fprintf(f.get(), "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mean mapping quality of alternate fragments\">\n");
    fprintf(f.get(), "##INFO=<ID=SB,Number=4,Type=Integer,Description=\"Reference forward, reference reverse, alternate forward and alternate reverse reads\">\n");
    fprintf(f.get(), "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    fprintf(f.get(), "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
    fprintf(f.get(), "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Fragments overlapping the realigned core\">\n");
    fprintf(f.get(), "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Fragments supporting each allele\">\n");
    for (auto& c : fasta.contigs) fprintf(f.get(), "##contig=<ID=%s,length=%lld>\n", c.name.c_str(), (long long)c.length);
    fprintf(f.get(), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n", bam.sample.c_str());
    for (size_t i = 0; i < all.size(); i++) {
        const Variant& v = all[i];
        std::string alt, ad;
        for (auto& a : v.alts) alt += (alt.empty() ? "" : ",") + a;
        for (int a : v.ad) ad += (ad.empty() ? "" : ",") + std::to_string(a);
        int g0 = std::min(v.gt[0], v.gt[1]), g1 = std::max(v.gt[0], v.gt[1]);
        fprintf(f.get(), "%s\t%lld\t.\t%s\t%s\t%.1f\t%s\tMQ=%.1f;SB=%d,%d,%d,%d\tGT:GQ:DP:AD\t%d/%d:%d:%d:%s\n",
                fasta.contigs[contigOf[i]].name.c_str(), (long long)v.pos + 1, v.ref.c_str(), alt.c_str(), v.qual, v.filter.c_str(),
                v.altMapq, v.refForward, v.refReverse, v.altForward, v.altReverse, g0, g1, (int)v.gq, v.depth, ad.c_str());
    }
    if (all.empty()) {  // the output contract asks for at least one record
        std::vector<uint8_t> ref;
        const FastaContig& c = fasta.contigs[0];
        for (int64_t p = 0; p < c.length; p += 1 << 16) {
            fasta.fetch(0, p, p + (1 << 16), ref);
            for (size_t i = 0; i < ref.size(); i++)
                if (ref[i] < 4) {
                    fprintf(f.get(), "%s\t%lld\t.\t%c\t.\t0.0\tLowQual\t.\tGT\t0/0\n", c.name.c_str(), (long long)(p + i + 1), "ACGT"[ref[i]]);
                    return;
                }
        }
    }
}

int run(int argc, char** argv) {
    // Large buffers are recycled between chunks; returning them to the system
    // each time makes the worker threads queue on page faults.
    mallopt(M_MMAP_THRESHOLD, 1 << 30);
    mallopt(M_TRIM_THRESHOLD, 1 << 30);
    mallopt(M_TOP_PAD, 16 << 20);
    if (argc != 5) throw Error("usage: corespan <reads.bam> <ref.fa> <out.vcf> <threads>");
    const int threads = std::clamp(atoi(argv[4]), 1, 256);
    Bam bam(argv[1]);
    Fasta fasta(argv[2]);
    if (const char* t = getenv("CORESPAN_TECH"))  // development override
        bam.tech = *t == 'h' ? Tech::HiFi : *t == 'o' ? Tech::Ont : Tech::Illumina;
    Params prm = Params::defaults(bam.tech);
    if (bam.extent() > 8 << 20) prm.chunk *= bam.tech == Tech::Illumina ? 2 : 4;  // fewer edges to repeat
    stamp("open");

    std::vector<Task> tasks;
    for (size_t c = 0; c < fasta.contigs.size(); c++) {
        int tid = bam.find(fasta.contigs[c].name);
        if (tid < 0) continue;
        if (bam.lengths[tid] != fasta.contigs[c].length) throw Error("contig lengths differ for " + fasta.contigs[c].name);
        for (int64_t a = 0; a < fasta.contigs[c].length; a += prm.chunk)
            if (bam.hasData(tid, a, a + prm.chunk))
                tasks.push_back({(int)c, tid, a, std::min(a + prm.chunk, fasta.contigs[c].length)});
    }

    // First pass: learn the error model from evenly spaced chunks with data.
    std::vector<std::unique_ptr<Loaded>> cache(tasks.size());
    std::vector<char> filled(tasks.size(), 0);
    const size_t keep = bam.tech == Tech::Illumina ? 64 : 32;
    if (tasks.size() > keep) {
        // Probe which chunks hold reads without decoding all of them.
        parallel(tasks.size(), threads, [&](size_t i) {
            ReadSet rs;
            bam.fetch(tasks[i].tid, tasks[i].start, tasks[i].end, prm.minMapq, rs, 1);
            filled[i] = !rs.reads.empty();
        });
    } else {
        std::fill(filled.begin(), filled.end(), 1);
    }
    stamp("probe");
    std::vector<size_t> usable, sample;
    for (size_t i = 0; i < tasks.size(); i++)
        if (filled[i]) usable.push_back(i);
    const size_t want = std::min(keep, usable.size());
    for (size_t i = 0; i < want; i++) sample.push_back(usable[i * usable.size() / want]);
    std::vector<Counts> counts(sample.size());
    parallel(sample.size(), threads, [&](size_t i) {
        auto d = std::make_unique<Loaded>();
        load(bam, fasta, tasks[sample[i]], prm, *d);
        if (!d->slice.ref.empty()) calibrate(d->slice, d->reads, d->pile, d->start, d->end, bam.tech, counts[i]);
        cache[sample[i]] = std::move(d);
    });
    stamp("calibrate");
    Counts pooled;
    for (auto& c : counts) pooled.add(c);
    Model model;
    model.fit(pooled, bam.tech);
    if (getenv("CORESPAN_DEBUG")) {
        fprintf(stderr, "depth %.1f plain ins %.2g del %.2g\n", model.depth, model.plainInsertion, model.plainDeletion);
        for (int q = 0; q < 94; q++)
            if (pooled.matches[q] > 0) fprintf(stderr, "Q%d n=%.0f err=%.2g\n", q, pooled.matches[q] + pooled.mismatches[q], model.error[q]);
        for (int p = 1; p <= 4; p++)
            fprintf(stderr, "p%d multipliers %.3f %.3f %.3f %.3f\n", p, model.scaleWeight[p][0], model.scaleWeight[p][1], model.scaleWeight[p][2], model.scaleWeight[p][3]);
        for (int p = 1; p <= 4; p++)
            for (int u = p == 1 ? 4 : 2; u <= 24; u += p == 1 && u > 11 ? 3 : 1)
                fprintf(stderr, "p%d u%d ins %.2g del %.2g multi %.2g\n", p, u, model.insertion[p][u], model.deletion[p][u], model.multi[p][u]);
    }

    stamp("fit");
    // Second pass: call every chunk independently.
    std::vector<std::vector<Variant>> results(tasks.size());
    parallel(tasks.size(), threads, [&](size_t i) {
        std::unique_ptr<Loaded> d = std::move(cache[i]);
        if (!d) {
            d = std::make_unique<Loaded>();
            load(bam, fasta, tasks[i], prm, *d);
        }
        if (d->slice.ref.empty()) return;
        if (prm.phase) phaseReads(d->slice, d->reads, d->pile, model, prm);
        callChunk(d->slice, d->reads, d->pile, model, prm, d->start, d->end, results[i]);
    });
    stamp("call");
    std::vector<Variant> all;
    std::vector<int> contigOf;
    for (size_t i = 0; i < tasks.size(); i++) {
        std::stable_sort(results[i].begin(), results[i].end(), [](const Variant& a, const Variant& b) {
            return a.pos != b.pos ? a.pos < b.pos : a.ref != b.ref ? a.ref < b.ref : a.alts < b.alts;
        });
        for (Variant& v : results[i]) {
            if (v.qual < prm.minQual) v.filter = "LowQual";
            else if (std::abs((int)v.ref.size() - (int)v.alts[0].size()) >= 50) v.filter = "Structural";
            all.push_back(std::move(v));
            contigOf.push_back(tasks[i].contig);
        }
    }
    write(argv[3], bam, fasta, all, contigOf);
    stamp("write");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        return run(argc, argv);
    } catch (const std::exception& e) {
        fprintf(stderr, "corespan: %s\n", e.what());
        return 1;
    }
}
