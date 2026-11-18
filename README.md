# SiltWeaver

Metagenomic contig binning.

**Unbenchmarked candidate at release.** This source was released before core benchmarking, without quality, speed or ranking claims. Benchmark results may appear later on the biocode-arena leaderboard.

Category: `binning`. Builder: `gpt-6.2-astra`. Reasoning effort: `max`.

Source tree SHA-256: `4a2efbd7683376283b4886e64c6b9d8689fdd6341e12f05b3f49288cb8192b31`. The published tool is identical to the original development snapshot.

## Use

### Run it on your own data

You need the contigs of a metagenome assembly and the reads of at least one sample of that community.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads three files:

| File | Content |
| --- | --- |
| `contigs.fna` | The contigs as FASTA text, not compressed. Each header line holds only the contig name. |
| `depth.tsv` | A depth table in the MetaBAT2 format. Its columns are `contigName`, `contigLen` and `totalAvgDepth`, then two columns for each sample: the mean depth and the depth variance. |
| `bams` | A text file that lists one BAM file per line, as a path relative to the directory of `bams`. Each BAM file is sorted by coordinate and has its `.bai` index beside it. |

If the headers of your assembly carry a description after the contig name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' assembly.fa > contigs.fna
```

Make `depth.tsv` and `bams` from your reads with minimap2, samtools and `jgi_summarize_bam_contig_depths` (Bioconda packages `minimap2`, `samtools` and `metabat2`), the programs that made the benchmark data.
The tool accepts one sample or several; the benchmark tested it with one sample and with four to six samples.
The example maps the paired reads of one sample, `S1`.
For more samples, repeat the second and third command with the reads of each sample before you compute the depth table.

```bash
mkdir bam
minimap2 -ax sr -t 8 contigs.fna S1_R1.fq.gz S1_R2.fq.gz | samtools sort -o bam/S1.bam -
samtools index bam/S1.bam
jgi_summarize_bam_contig_depths --outputDepth depth.tsv bam/*.bam
ls bam/*.bam > bams
```

Build the tool once:

```bash
(cd binning-siltweaver/tool && bash build.sh)
```

Run the tool with five arguments: the contigs, the depth table, the BAM list, the output file and the number of threads.

```bash
bash binning-siltweaver/tool/run.sh contigs.fna depth.tsv bams bins.tsv 8
```

`bins.tsv` holds one row for each binned contig: the contig name, a tab, and the name that the tool gave to the bin.
A contig that the tool left unbinned has no row.
To write one FASTA file for each bin into `bins/`, without the unbinned contigs:

```bash
mkdir bins
awk 'NR == FNR { bin[$1] = $2; next }
     /^>/ { if (out) close(out)
            split(substr($0, 2), id, /[ \t]/)
            out = (id[1] in bin) ? "bins/" bin[id[1]] ".fa" : "" }
     out { print >> out }' bins.tsv contigs.fna
```

## Status

The README usage check uses development data only.

## Implementation

The published implementation contains 3498 lines of code (C++). The builder used `codex-cli 0.169.0`.

## How it works

![Read contigs and depth. Build contig profiles. Collect alignment links. Calibrate and cluster. Refine groups and recruit. Resolve and write bin labels](docs/flow.svg)

The diagram follows the default command in the frozen source. [Source lines for each step](docs/flow.json).

## Design compared with established tools

![Method comparison for SiltWeaver](docs/ontology.svg)

The largest method-level similarity is **0.446** with QuickBin, on a scale from 0 to 1. The matrix groups methods by algorithm step. The draft ontology covers 5 reference tools. [Design card](docs/design_card.md) · [Mapped components and evidence](docs/algorithm-overlap.json).

## Code overlap

**0 of 50,128 normalized source tokens (0.0%)** match at least one of 6 established packages. The matcher counts a token once when it occurs in a shared run of 40 tokens with at least eight distinct normalized symbols. Comments and whitespace are removed before matching. [Per-package measurements](docs/code-overlap.json).
