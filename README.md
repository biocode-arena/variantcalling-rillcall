# RillCall

Variant calling from mapped reads.

**Unbenchmarked candidate at release.** This source was released before core benchmarking, without quality, speed or ranking claims. Benchmark results may appear later on the biocode-arena leaderboard.

Category: `variantcalling`. Builder: `gpt-6.2-astra`. Reasoning effort: `max`.

Source tree SHA-256: `b5610abb008f59561111a06c1fdb560fdda4efa19e20d5bbb75b14d5bdbd0eb0`. The published tool is identical to the original development snapshot.

## Use

### Run it on your own data

You need the aligned reads of one human sample as a BAM file, and the reference sequence that the reads were aligned to.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The benchmark tested the tool on chromosome 20 of the human reference GRCh38 only.
Other chromosomes and other species are untested.
The tool reads two files:

| File | Content |
| --- | --- |
| `reads.bam` | The reads of one diploid sample, aligned to GRCh38 and sorted by coordinate, with the index `reads.bam.bai` beside it. The header has one `@RG` line. Its `PL` field names the platform: `ILLUMINA`, `PACBIO` (HiFi reads) or `ONT`. Without a `PL` field, the reads count as Illumina reads. |
| `ref.fa` | The sequence of chromosome 20 alone, under its GRCh38 name `chr20`, as FASTA text, with the index `ref.fa.fai` beside it. |

The benchmark reads were Illumina pairs of 151 bases at 35x depth, PacBio HiFi reads at 35x and Oxford Nanopore R10.4.1 reads at 32x.
Cut both files from an indexed whole-genome BAM file and its reference with samtools:

```bash
samtools view -b -o reads.bam sample.bam chr20
samtools index reads.bam
samtools faidx GRCh38.fa chr20 > ref.fa
samtools faidx ref.fa
```

Build the tool once:

```bash
(cd variantcalling-rillcall/tool && bash build.sh)
```

Run the tool with four arguments: the reads, the reference, the output file and the number of threads.

```bash
bash variantcalling-rillcall/tool/run.sh reads.bam ref.fa calls.vcf 8
```

`calls.vcf` is a VCF file (version 4.2, text, not compressed) with one sample column.
It holds SNVs and short indels, each with a diploid genotype in the `GT` field.
The calls of the tool are the records whose `FILTER` value is `PASS` or `.`.
The file can hold records with another `FILTER` value; the benchmark did not count them as calls.

## Status

The README usage check uses development data only.
