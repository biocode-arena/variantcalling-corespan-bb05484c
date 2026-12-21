# Corespan

Corespan 0.1.0 is a CPU caller for small diploid variants. It is written from
scratch in C++17 and needs only a C++ compiler, the standard library and POSIX
threads. It contains its own DEFLATE, BGZF, BAM, BAI and FASTA readers. It ships
no trained model: error rates are estimated from the input sample at run time.

## Algorithm

The unit of work is a *core*: a short reference interval around nearby evidence
of variation, padded by 5 bp.

1. **Pileup.** Mismatches (base quality 15 or more for Illumina), indels and
   soft-clip positions are counted per reference position. Indels are shifted
   through all equivalent placements, so repeats are covered completely.
2. **Error model learned from the sample.** Up to 64 evenly spaced chunks (32
   for long reads) are used.
   - Mismatch rates per reported base quality come from sites that do not look
     polymorphic.
   - Repeat slippage rates (insertion and deletion, by repeat period 1 to 6 and
     by repeat count) come from expectation maximisation over the unknown
     diploid genotype of each repeat. Class estimates shrink towards a
     log-linear trend in repeat count.
   - Loci of one class differ, so every locus has a hidden rate multiplier (0.4,
     1, 2.5 or 6) whose distribution is learned in the same procedure.
3. **Core building.** Active positions closer than 12 bp are merged. For
   Illumina, clusters of soft clips trigger a local de Bruijn assembly (k = 21,
   31, 43, 61, the first that has a repeat-free reference path and finds a
   detour). A single read is enough to activate an indel of 5 bp or more that is
   not a repeat slip.
4. **Haplotypes.** The sequence each read spells between the two core anchors is
   a direct haplotype observation; sequences seen at least twice are kept. Single
   pileup alleles, CIGAR indels and assembled detours are added. At most 24
   haplotypes are used. For long reads, only differences that recur across reads
   are spelled, which removes random errors. Long reads also get up to two
   refinement rounds: single events are toggled on the best haplotype pair and the
   new combinations are scored, because noisy reads rarely spell a wide core
   without error.
5. **Realignment.** A banded forward pair-HMM scores every read against every
   haplotype. Gap probabilities depend on the repeat at each haplotype position.
   Eight reads are evaluated together with compiler vector extensions.
6. **Joint genotyping.** All haplotype pairs are scored. Mates are combined into
   one fragment. Fragment likelihoods have a floor from mapping quality and a
   small stray-read probability (1e-4 on the reference haplotype, 2e-3 on others,
   for Illumina). Priors use a transition/transversion split for substitutions
   and a logistic function of repeat count for repeat indels. If the best pair
   leads by less than 12 log units (20 for long reads), the rate multiplier is
   integrated out. QUAL is the posterior that the allele is absent.
7. **Artifact tests.** A heterozygous call is compared with (a) an error confined
   to one strand at an unknown rate and (b) an error at an unknown rate on both
   strands. Both use a Beta integral. For Illumina the strand prior rises when
   the allele copies the preceding bases of the read. QUAL is also capped by the
   mapping quality of the alternate reads.
8. **Phasing (long reads only).** Confident heterozygous substitutions are
   chained through shared reads, switches are repaired, inconsistent sites are
   dropped, and reads get haplotype log odds. These weight the diploid
   likelihood. Sites within 100 bp of a core never contribute to its own labels.

Results do not depend on the thread count: chunks are independent and are written
in order, and ties are broken by fixed ordering. No random numbers are used.

## Workflow

Inputs: `reads.bam` with `reads.bam.bai`, `ref.fa` with `ref.fa.fai`, an output
path and a thread count. If the BAM index is missing, it is rebuilt in memory.

| Stage | Source |
| --- | --- |
| Entry point; builds on first use if needed | `run.sh`, `build.sh` |
| Scheduling, two passes, VCF output | `src/main.cpp` |
| BGZF/BAM/BAI/FASTA reading, platform check | `src/io.cpp`, `src/io.hpp`, `src/inflate.hpp` |
| Pileup and collection of error statistics | `src/pileup.cpp` |
| Error model, repeat finder, gap probabilities | `src/model.cpp`, `src/model.hpp` |
| Read phasing for long reads | `src/phase.cpp` |
| Local assembly | `src/assemble.cpp` |
| Cores, haplotypes, genotyping, filters | `src/caller.cpp`, `src/caller.hpp` |
| Pair-HMM | `src/pairhmm.cpp`, `src/pairhmm.hpp` |

Pass 1 loads the sampled chunks and fits the error model. Pass 2 calls every
chunk. The output is a plain VCF 4.2 with one sample and the fields GT, GQ, DP and
AD. Records with weak evidence have FILTER `LowQual`; length changes of 50 bp or
more have FILTER `Structural`. Different alternate alleles at one position are
written as separate heterozygous records.

Platform handling follows the task: all read groups must agree on PL, and a BAM
without PL is treated as Illumina. Conflicting, partial or unknown PL values stop
the run with an error message.

Code inside `#ifdef CORESPAN_TRACE` is for development (parameter overrides,
tracing, read thinning). `build.sh` does not define that macro. The variables
`CORESPAN_TECH` (forces a platform) and `CORESPAN_DEBUG` (prints the fitted
model) are read by the normal build and should be left unset.

## References

No code was copied and no external program or library is called. The methods build
on published ideas:

- P. Deutsch, RFC 1951, DEFLATE Compressed Data Format, 1996.
- SAM/BAM and VCF format specifications, samtools/hts-specs.
- R. Durbin et al., *Biological Sequence Analysis*, 1998 (pair-HMMs).
- H. Li, A statistical framework for SNP calling..., Bioinformatics 2011.
- C. Albers et al., Dindel, Genome Research 2011 (haplotype realignment, repeat
  dependent indel errors).
- A. Rimmer et al., Platypus, Nature Genetics 2014 (haplotype-based calling,
  local assembly).
- R. Poplin et al., HaplotypeCaller, bioRxiv 201178, 2017 (assembly plus
  pair-HMM genotyping).
- M. Patterson et al., WhatsHap, J. Comput. Biol. 2015 (read-based phasing).

## Development results

The only development data were `dev/mini`: Illumina, 2 x 151 bp, about 35x after
duplicate removal, chr20:10,000,000-11,000,000, with 1,354 SNPs and 234 indels in
the scored regions.

### Accuracy on the full data

Commands, run from the working directory above the tool:

```
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa out.vcf 8
python3 -c "import sys; sys.path.insert(0,'..'); import score; from pathlib import Path as P; d=P('../dev/mini'); print(score.score_run(d,P('out.vcf'),d,1.0))"
```

| Metric | SNP | Indel |
| --- | --- | --- |
| F1 | 0.99963 | 1.00000 |
| Recall | 1.00000 | 1.00000 |
| Precision | 0.99926 | 1.00000 |

Primary score (mean F1): **0.99982**. The remaining error is one strand-specific
T>G false positive in a G-rich context (chr20:10218434).

This number is optimistic. Priors, thresholds and filters were chosen while
looking at the errors of this same megabase, including the shape of the repeat
mutability prior, which was set by hand after tabulating truth indels by repeat
class. There was no held-out region.

Order of the main changes, same data and scorer:

| Version | Mean F1 | SNP F1 | Indel F1 |
| --- | --- | --- | --- |
| First end-to-end version | 0.98556 | 0.99706 | 0.97406 |
| + slippage EM and repeat-dependent prior | 0.99424 | 0.99706 | 0.99142 |
| + strand artifact test | 0.99497 | 0.99853 | 0.99142 |
| + context prior and capped slippage trend | 0.99945 | 0.99889 | 1.00000 |
| + separate stray-read floors | 0.99982 | 0.99963 | 1.00000 |

### Thinned reads

Because the full data leave few errors, most tuning used deterministic thinning
of the same reads by read-name hash (fraction and seed below). Replicates share
reads and sites, so they are not independent. Mean F1 with the shipped settings:

| Fraction kept | Approximate depth | Mean F1 |
| --- | --- | --- |
| 70% (1 seed) | 24x | 0.9971 |
| 50% (3 seeds) | 17x | 0.9969, 0.9924, 0.9890 |
| 25% (1 seed) | 9x | 0.9308 |

Thinned files were scored with the same hap.py options on a slice of the
reference with shifted coordinates. On four full call sets this gave the same
values as `score.py`.

Ablations, errors summed over the five thinned sets (7,940 truth variants):

| Setting | SNP FN / FP | Indel FN / FP |
| --- | --- | --- |
| Shipped | 123 / 41 | 41 / 16 |
| No local assembly | 123 / 41 | 41 / 15 |
| No slippage multiplier | 123 / 41 | 41 / 17 |
| Stray-read floor 1e-4 on all haplotypes | 132 / 50 | 42 / 17 |

With the full data set added, removing the artifact tests changed SNP FN / FP from
123 / 42 to 120 / 57. Local assembly and the slippage multiplier show no clear
benefit here; they are kept for longer indels and noisier platforms, which these
data cannot confirm.

Haplotype refinement was tested by withholding all read-spelled haplotypes, so
that only single-event haplotypes were proposed (data sets: full, 50% and 70%).
In the ONT configuration forced onto the Illumina reads, mean F1 was 0.96236
without and 0.99403 with refinement; with spelled haplotypes it was 0.99596 either
way. For Illumina settings it brought no gain and about 10% more CPU time, so it is
off there.

### Runtime

AMD EPYC 7543 host shared with other jobs (load average near 69), whole
development BAM, `time run.sh ...`, three runs each:

| Threads | Wall time (s) | CPU time (s) |
| --- | --- | --- |
| 1 | 0.64-0.67 | 0.56-0.57 |
| 2 | 0.37-0.42 | 0.56-0.57 |
| 4 | 0.40-0.45 | 0.58-0.59 |
| 8 | 0.27-0.31 | 0.57-0.58 |

Peak memory was about 170 MB with 8 threads. A
plain arithmetic loop also slowed down 2.3-fold from 1 to 8 threads on this host,
so these figures understate scaling. Compilation takes a few seconds.

Integrating the slippage multiplier only for undecided cores cut CPU time from
0.80 s to 0.56 s with the same error counts on seven data sets.

### Other checks

- Output was byte-identical with 1 and 8 threads.
- Output was byte-identical when the BAM index was absent.
- Address and undefined-behaviour sanitizer builds reported nothing for the
  Illumina, HiFi and ONT configurations on the development reads.
- Wrong argument counts and a non-BAM input exit with status 1 and a message.

### Not measured

- **HiFi and ONT accuracy and runtime.** No long-read data were supplied, and
  generating or downloading data was not allowed. The long-read settings come
  from general knowledge of these platforms. The long-read code path was only
  exercised by forcing it onto the Illumina development reads
  (`CORESPAN_TECH=h` or `o`), which gave a mean F1 of 0.99856 in both cases.
  That shows the code runs and is consistent; it says nothing about accuracy on
  real long reads.
- Other samples, regions, read lengths and library types: no data supplied.
- Whole-chromosome runtime and memory: no data supplied.
- Comparison with other callers: left to the maintainers.
- Compilation with a compiler other than GCC 15.3 from `/opt/nbb-agent-env`: the
  system compiler was not executable in the development session.
- BAM files with missing, mixed or lower-case PL values: the logic follows the
  task text, but no such file was supplied.

## Limits

- Mixed-technology libraries are rejected. Only germline diploid genotypes are
  produced; haploid regions such as male chrX are called as diploid.
- Expect lower accuracy on HiFi and especially ONT than on Illumina, mainly for
  homopolymer indels. Treat both profiles as unvalidated.
- Indels of 50 bp or more are filtered. Alleles whose length differs from the
  reference by more than about 140 bp cannot be realigned.
- Repeats longer than the reads cannot be sized from short reads.
- Segmental duplications are handled only through mapping quality, allele balance
  and depth. The development region has few such sites, so these guards showed no
  measurable effect.
- At most 250 fragments (160 for long reads) are used per core; the first ones in
  coordinate order are taken.
- Below about 15x, missed heterozygous sites dominate the errors.
- Repeat classes that are rare in the input fall back to a trend, so very small
  inputs give a less specific error model.
- VCF records are not phased and carry no phase-set field.
