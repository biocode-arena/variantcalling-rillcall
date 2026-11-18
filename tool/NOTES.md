# RillCall 0.1.0

RillCall calls diploid SNVs and short indels from a coordinate-sorted, indexed human chr20 BAM. It learns sequencing-error distributions from the input sample. The executable contains the caller and BAM reader. Its only compression dependency is the public zlib runtime ABI, also used by Python. The build requires a C++17 compiler. All computation runs on the CPU.

```sh
variantcaller/build.sh
variantcaller/run.sh reads.bam ref.fa out.vcf 8
```

## Input and parallel execution

The reader takes the first `PL` field on a read-group header line and defaults to Illumina when the field is absent. It locates chr20 by name in the BAM dictionary, uses the BAI bins and linear index to coalesce BGZF ranges, and decodes the packed sequence, quality, flags and CIGAR. It supports `M`, `=`, `X`, gaps, clips, skipped reference intervals and long CIGARs in `CG:B:I`. Long unaligned read ends can be discarded after accounting for their coordinates. The FASTA reader uses its index for block reads and accepts ordinary multiline FASTA.

Workers first sample the BAM for calibration and then fetch overlapping tiles. Nominal tile sizes are 98,304 bases for Illumina and 393,216 for long reads. The flanks are 1,024 and 8,192 bases, respectively. Each group of candidates belongs to one tile. On large files the reader releases interior pages of each compressed chunk from its resident mapping after decoding. The main thread participates in the worker pool and writes sorted text VCF after the workers finish. The requested thread count covers each parallel stage.

## Discovery and local realignment

- A quality-filtered mismatch count nominates SNVs. The caller shifts equivalent CIGAR gaps to the left, aggregates their support and extends each candidate interval across the possible equivalent placements. Nearby gaps of similar lengths can nominate a longer indel even when individual inserted sequences differ. Depth-dependent thresholds admit well-supported alleles at high coverage and single high-quality observations at low coverage.
- For Illumina reads, the caller searches outward from a mapped flank into a soft clip for an additional reference match. It can also assemble overlapping clips from opposite sides. In an active interval, reads anchored at one side can be joined across a sufficiently distinctive overlap. These paths compete with the reference and the observed spanning paths during genotyping.
- The caller looks for locally unique flanking sequences outside the variable interval. It uses the CIGAR to project these anchors into each read and checks nearby sequence matches when projection is uncertain. Reads spanning both flanks supply haplotypes. One-sided sequences are compared with the possible haplotype prefixes or suffixes. Spanning probability depends on both read length and allele length. A read that ends inside a homopolymer can contribute a lower bound on its length.
- For long reads, reads with the same run-length-encoded base sequence propose consensus alleles. Consensus can be estimated separately on reads assigned to opposite chromosomes. For larger insertions the caller also groups reads by sequence length, aligns them to a read-derived backbone and corrects majority edits. It ranks these paths with CIGAR and direct read-sequence proposals and retains up to eight alleles including the reference.
- A local affine-gap alignment scores the read sequences. The long-read model compares calibrated run lengths and allows a substitution or gap to split or join runs. Selected chromosome sequences are aligned back to the FASTA. Overlapping normalized edits are replayed together to produce a multiallelic record when needed. The maximum candidate gap and maximum net length change per output allele are 200 bases. In long unspanned repeats, several repeat counts can fit the same one-sided reads. A rare complex haplotype can also fall outside the eight candidates retained for genotyping.

## Error probabilities and genotypes

Calibration uses sampled indexed intervals. For short reads, it takes a window of up to 65,536 bases every `max(1, number_of_tiles / 48)` tiles using integer division. For long reads it takes up to 64 windows of 131,072 bases. The timing measurements include these BAM reads.

The substitution model estimates the chance of observing each base given the strand-oriented 5-mer and base-quality bin. Suspected polymorphic sites are removed. Sparse 5-mers borrow counts from shorter contexts. For homopolymers the caller estimates observed-length distributions conditional on allele length, strand, flanking bases and quality. It refits after removing probable length variants. For longer runs it keeps at most two calibration loci with identical surrounding 24-base flanks and identical reference tracts. The main run table distinguishes true lengths through 36 and measured differences through 20 bases in either direction. Farther differences use a decaying tail. The long-read model smooths the mean length error and its spread across neighboring lengths, and learns how the average base quality of a run varies with its true length. Quality changes shared by many reads at the same locus receive less weight. For a long tract included in training, the caller can score it with a model learned from a disjoint half of the long-tract examples. Periodic tracts with motifs of two to six bases have a separate copy-number error table.

The genotype model evaluates unordered pairs of candidate alleles, including homozygous reference and two distinct nonreference alleles. Each molecule contributes a likelihood under both chromosomes. Nearby heterozygous SNVs connect markers into phase blocks using same-read and paired-end evidence. Assigning a read to one side of a block changes its allele mixture, and the model sums over the two orientations of the chromosomes. Phase votes come from markers outside the interval being genotyped. Allele-length bias, mapping uncertainty, read quality, end clipping, strand imbalance, repeat length, extra depth and a small residual probability of reference-like reads contribute to the genotype decision.

In short-read regions with many ambiguous placements, an additional model estimates how much sequence may come from another copy. It compares local and second-copy diploid states at nearby substitutions and short gaps. It pools evidence over nearby intervals to estimate admixture and updates the assignment of each fragment using markers outside the candidate interval. A molecule is left out when estimating the allele contrast at a marker used to assign it. Genotyping integrates over an unknown second-copy allele and a mixed background. The input BAM and FASTA supply all markers for this calculation.

Unmapped, secondary, duplicate and vendor-QC-failed records are excluded. Supplementary long-read segments with MAPQ of at least 20 can contribute. The model combines overlapping mates as one molecule and reconciles repeated observations of a long molecule. A concordant, well-placed mate can strengthen a weakly mapped end. MAPQ-zero observations can contribute in a poorly mapped interval. Very deep bins are sampled deterministically using the molecule name. A winning nonreference genotype produces a PASS record. QUAL is the scaled log-likelihood margin over the next genotype, capped at 99. If no variant is called, a filtered reference-confidence record satisfies the VCF output contract.

## Development measurements

The only empirical sequencing input available was the supplied 1 Mb Illumina slice. All reference bases, reads and development truth used in the checks below came from that slice and its supplied chr20 FASTA. The test helpers are in `checks/`. The build and production entry point read only the production source and requested inputs.

`devcheck.py` runs the supplied VCF validator, then compares normalized diploid alleles at positions in the confident BED. Its second comparison groups neighboring records within 16 bases and tests whether the two sets can specify the same pair of local chromosome sequences. It considers unphased configurations and caps the number of states per cluster. A single truth record and several compatible query records can therefore have different true-positive counts. This is a development proxy. The benchmark supplies hap.py, hidden truth and the comparisons to established callers.

On the supplied 35× slice RillCall emitted 1,778 records. Every REF matched the FASTA. The two ways of evaluating genotypes within the confident regions gave the following results.

| Class | Truth records | Query records | Exact genotype matches | Exact-record F1 | Local haplotype F1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| SNP | 1,354 | 1,352 | 1,349 | 0.99704 | 1.00000 |
| Indel | 234 | 232 | 227 | 0.97425 | 1.00000 |

The initial pileup took 0.14 s at eight threads, with local SNP F1 of 0.97272 and indel F1 of 0.72415. The first version comparing reads across complete indel intervals also took 0.14 s and scored 0.99926 and 0.99578. Later calibration and assembly added runtime. They resolved the remaining full-depth proxy errors and improved accuracy in the reduced-depth and perturbed-alignment checks.

| Illumina check | Local SNP F1 | Local indel F1 |
| --- | ---: | ---: |
| Approximately 10×, mean of development seeds 1–4 | 0.97587 | 0.95082 |
| Approximately 10×, mean of additional seeds 5–8 | 0.97015 | 0.95130 |
| Force soft clipping at CIGAR gaps of at least 3 bp | 1.00000 | 1.00000 |
| Same clipping, approximately 10×, seed 1 | 0.97272 | 0.93084 |
| Retain the first 65 sequenced cycles of both mates | 0.99519 | 0.96527 |
| Same 65-cycle trimming plus forced clipping | 0.99519 | 0.92332 |

Subsampling used a keyed hash of the template name so both mates were retained together. Seeds 5–8 were first evaluated after the low-depth model was developed using seeds 1–4. All draws come from the same sample and share genomic sites and some reads. Across seeds 5–8 the SNP F1 range was 0.96857–0.97283 and the indel F1 range was 0.94076–0.95883.

The mapping stress fixture reduces placement quality over part of the slice and mixes in alignments from a second copy with scripted reference differences. In the denser mixture the earlier caller using local haplotypes and per-read mapping-quality weights scored 0.15810 SNP F1 and 0.12930 indel F1. The final scores were 0.96121 and 0.95852. At reduced depth they were 0.84011 and 0.82528. A sparser second copy at reduced depth scored 0.79263 and 0.75269. With only mapping qualities degraded and some fragments removed, the scores were 0.99481 and 0.99786 at higher depth, and 0.91715 and 0.86787 at reduced depth. These figures depend on the artificial mapping and coverage assumptions.

The long-read fixtures use the development diploid alleles, randomized local phase, scripted error distributions and scripted alignment coordinates. Each includes a 450 kb source alignment with an extended CIGAR, long clips and supplementary records. With the first random seed, finer run-quality modeling followed by disjoint calibration increased the ONT-style indel proxy F1 from 0.88094 to 0.94204. The final result was 0.94624 for that seed and 0.92323 for a second seed. Both ONT-style fixtures scored 0.99926 for SNPs. Both lower-error HiFi-style fixtures scored 1.00000 for each class. Long homopolymers accounted for many remaining errors. Real HiFi and ONT accuracy, whole-chromosome accuracy, hard-region scores and performance relative to other tools await the benchmark.

### End-to-end CPU measurements

| Input | Threads | Runs | Median wall time | Wall time range | Median peak RSS | Highest peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Supplied 1 Mb slice | 1 | 5 | 0.75 s | 0.70–0.76 s | 99.8 MiB | 101.8 MiB |
| Supplied 1 Mb slice | 8 | 5 | 0.31 s | 0.29–0.32 s | 190.6 MiB | 193.3 MiB |
| 12 copies of the slice | 1 | 3 | 5.38 s | 5.30–5.42 s | 110.2 MiB | 110.6 MiB |
| 12 copies of the slice | 8 | 3 | 1.24 s | 1.14–1.41 s | 218.3 MiB | 218.5 MiB |
| 12 copies, retain compressed pages | 8 | 3 | 1.36 s | 1.14–1.38 s | 392.0 MiB | 392.4 MiB |

Times cover each invocation from the input paths through the finished VCF, including calibration, FASTA I/O and BAM decompression. Build time and proxy scoring are separate. Inputs were read repeatedly on an eight-core allocation with a warm filesystem cache. RSS includes resident file-backed pages. Retaining compressed pages increased median peak RSS on the larger BAM. The timing ranges for the two memory policies overlap.

The 12-copy test relocates the supplied alignment window and its reference sequence to twelve positions on chr20. This exercises tile boundaries and indexed I/O over a larger BAM. Its 21,336 output records all matched the repeated FASTA. All twelve copies produced the same confident-region alleles and genotypes as the original mini run. A development version learned a recurrent difference in the identical copies as a run-length error and lost one heterozygous call in each copy. Limiting duplicate flanking sequences in the calibration sample resolved this discrepancy.

## Development commands

Commands below use the supplied writable work directory as the current directory. The helpers were originally created directly under `variantcaller/` and subsequently grouped in `checks/`. Derived BAMs, test VCFs and timing logs live under `trials/`.

```bash
mkdir -p trials
variantcaller/build.sh
for i in 1 2 3 4 5 6 7 8; do
    python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam "trials/low$i.bam" --fraction 0.285714 --seed "$i"
done
for p in PACBIO ONT absent; do
    python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam "trials/$p.bam" --platform "$p"
done
python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam trials/clipped.bam --clip-gap 3
python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam trials/clipped-low.bam --clip-gap 3 --fraction 0.285714 --seed 1
python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam trials/trimmed.bam --trim 65
python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam trials/trimmed-clipped.bam --trim 65 --clip-gap 3
python3 variantcaller/checks/devsubset.py ../dev/mini/reads.bam trials/empty.bam --fraction 0
OPENBLAS_NUM_THREADS=1 python3 variantcaller/checks/devlong.py ../dev/mini trials/long-ont.bam --platform ONT
OPENBLAS_NUM_THREADS=1 python3 variantcaller/checks/devlong.py ../dev/mini trials/long-hifi.bam --platform PACBIO
OPENBLAS_NUM_THREADS=1 python3 variantcaller/checks/devlong.py ../dev/mini trials/long-ont-53.bam --platform ONT --seed 53
OPENBLAS_NUM_THREADS=1 python3 variantcaller/checks/devlong.py ../dev/mini trials/long-hifi-53.bam --platform PACBIO --seed 53
python3 variantcaller/checks/devmixture.py ../dev/mini trials/mixture.bam
python3 variantcaller/checks/devmixture.py ../dev/mini trials/lowmap.bam --foreign 0 --seed 71
python3 variantcaller/checks/devmixture.py ../dev/mini trials/sparse-mix.bam --divergence 0.004 --foreign 0.17 --seed 93
python3 variantcaller/checks/devsubset.py trials/mixture.bam trials/mixed-low.bam --fraction 0.285714 --seed 1
python3 variantcaller/checks/devsubset.py trials/lowmap.bam trials/lowmap-low.bam --fraction 0.285714 --seed 1
python3 variantcaller/checks/devsubset.py trials/sparse-mix.bam trials/sparse-low.bam --fraction 0.285714 --seed 1
python3 variantcaller/checks/devload.py ../dev/mini trials/load12 --copies 12
variantcaller/checks/check.sh final full low1 low2 low3 low4 low5 low6 low7 low8 clipped clipped-low trimmed trimmed-clipped mixture mixed-low lowmap lowmap-low sparse-mix sparse-low long-hifi long-ont long-hifi-53 long-ont-53 absent PACBIO ONT empty > trials/final.log 2>&1
```

The initial pileup and first spanning-read measurements used the executable built at those stages. The direct invocation for the pileup was as follows. The spanning-read output used `trials/span.vcf` and `trials/span.errors`. The final check script contains the exact timed invocation and proxy command used for each input.

```sh
/usr/bin/time -f '%e s %M KiB' variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa trials/baseline.vcf 8
python3 variantcaller/checks/devcheck.py ../dev/mini trials/baseline.vcf --scorer ../score.py --errors trials/baseline.errors
```

The timing helper alternates thread counts and saves wall time, user CPU time, system CPU time and maximum RSS for each process. For the resident-memory comparison I also built an otherwise identical executable with just the compressed-page release disabled.

```bash
python3 - <<'PYIO'
from pathlib import Path
s = Path('variantcaller/io.cpp').read_text()
s = s.replace('#include "io.hpp"', '#include "../variantcaller/io.hpp"')
s = s.replace('if (hi>lo) madvise(', 'if (false && hi>lo) madvise(')
Path('trials/io-keep.cpp').write_text(s)
PYIO
sources=(variantcaller/*.cpp)
sources=("${sources[@]/variantcaller\/io.cpp/trials\/io-keep.cpp}")
g++ -std=c++17 -O3 -DNDEBUG -mtune=native -pthread "${sources[@]}" -Wl,-l:libz.so.1 -o trials/keep-pages
bash variantcaller/checks/benchmark.sh
python3 variantcaller/checks/loadcheck.py ../dev/mini trials/load12/ref.fa trials/final-full.vcf trials/timed-load12-8.vcf --scorer ../score.py
```

These commands checked the compiler diagnostics, instrumented builds and relocation of the source. The sanitizer VCFs and the one-thread and eight-thread outputs matched byte for byte. All 27 final check VCFs passed validation with zero REF mismatches across 44,847 records.

```bash
g++ -std=c++17 -Wall -Wextra -Wpedantic -fsyntax-only variantcaller/*.cpp
g++ -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -pthread variantcaller/*.cpp -Wl,-l:libz.so.1 -o trials/rill-san
for s in full mixture long-hifi long-ont empty; do
    b=trials/$s.bam
    if [ "$s" = full ]; then b=../dev/mini/reads.bam; fi
    ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 trials/rill-san "$b" ../dev/mini/ref.fa "trials/san-$s.vcf" 8
    cmp "trials/san-$s.vcf" "trials/final-$s.vcf"
done
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 trials/rill-san trials/load12/reads.bam trials/load12/ref.fa trials/san-load.vcf 8
cmp trials/san-load.vcf trials/timed-load12-8.vcf
cmp trials/final-full.vcf trials/final-absent.vcf

python3 - <<'PYCOPY'
from pathlib import Path
import shutil
d = Path('trials/relocated')
(d/'elsewhere').mkdir(parents=True, exist_ok=True)
shutil.copytree('variantcaller', d/'variantcaller',
                ignore=shutil.ignore_patterns('rillcall','__pycache__','.rillcall.*'), dirs_exist_ok=True)
PYCOPY
(
    cd trials/relocated/elsewhere
    ../variantcaller/build.sh
    ../variantcaller/run.sh ../../../../dev/mini/reads.bam ../../../../dev/mini/ref.fa one.vcf 1
    ../variantcaller/run.sh ../../../../dev/mini/reads.bam ../../../../dev/mini/ref.fa eight.vcf 8
    cmp one.vcf eight.vcf
    cmp eight.vcf ../../final-full.vcf
    ../variantcaller/run.sh ../../long-ont-53.bam ../../../../dev/mini/ref.fa ont.vcf 8
    cmp ont.vcf ../../final-long-ont-53.vcf
)

python3 - <<'PYENTRY'
from pathlib import Path
import shutil
d = Path('trials/entry point test')
d.mkdir(exist_ok=True)
shutil.copytree('variantcaller', d/'caller source', dirs_exist_ok=True)
PYENTRY
(
    cd "trials/entry point test"
    "./caller source/run.sh" ../../../dev/mini/reads.bam ../../../dev/mini/ref.fa "mini output.vcf" 8
    cmp "mini output.vcf" ../final-full.vcf
)
```

## Research references

- The SAM/BAM specification defines the record layout, BGZF virtual offsets, large CIGAR encoding and BAI intervals. [SAM/BAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf)
- Edge and Bansal describe how linked heterozygous sites can inform diploid genotyping from noisy single molecules. [Nature Communications, 2019](https://www.nature.com/articles/s41467-019-12493-y)
- Ebler and colleagues investigate haplotype evidence and homopolymer errors in long-read diplotyping. [Genome Biology, 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6547545/)
- Park and colleagues measure ONT repeat-length error distributions by motif, strand and sequence context. [GigaScience, 2025](https://academic.oup.com/gigascience/article/doi/10.1093/gigascience/giaf013/8081707)
- Prodanov and Bansal discuss how informative sequence differences distinguish paralogous copies. [Nature Communications, 2022](https://www.nature.com/articles/s41467-022-30930-3)
