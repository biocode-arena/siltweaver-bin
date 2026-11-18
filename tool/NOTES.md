# SiltWeaver 0.1.0

SiltWeaver groups co-assembled contigs using sequence composition, per-sample abundance and physical connections. The number of bins is inferred independently for each assembly. The C++17 implementation runs on the CPU and uses the thread count passed to the entry point. It requires no reference database or pretrained weights.

```sh
binner/build.sh
binner/run.sh contigs.fna depth.tsv bams out.tsv 8
```

The third argument accepts a manifest or a literal dash. BAM paths in a manifest are relative to the manifest file. A manifest containing a dash also works. Output is a headerless, tab-separated table with one contig identifier and one bin identifier per assigned contig.

## Measurements on the supplied mini assembly

The official scorer evaluated 187 contigs from six genomes. Each single-sample case kept the whole assembly and supplied one original BAM, its mean-depth column and its variance column. Wall times below are medians of five calls to the built entry point on eight CPU threads. Peak memory is the maximum child RSS across those calls. The timed interval includes reading the FASTA, depth table, manifest and BAMs, feature learning, clustering and writing the TSV.

| Input | HQ bins | Chimeric bins | Bins | Pooled overshoot | Pooled missing | Wall (s) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Four samples | 6 | 0 | 6 | 0.0% | 0.0% | 0.1950 | 25.5 |
| S1 | 6 | 0 | 7 | 0.0% | 0.3254% | 0.1154 | 26.5 |
| S2 | 6 | 0 | 6 | 0.0% | 0.0% | 0.1187 | 26.5 |
| S3 | 6 | 0 | 6 | 0.0% | 0.0% | 0.1356 | 26.7 |
| S4 | 6 | 0 | 6 | 0.0% | 0.0% | 0.1181 | 26.7 |

The four ablations share the same assembly and genomes. The first prototype used tetranucleotide composition and depth, took 0.022–0.026 s, and recovered 6 of 6 genomes with four samples. It recovered 4, 6, 4 and 6 with the individual samples. Physical evidence and the learned composition model cost time and improved single-sample recovery.

## Algorithm

**Sequence signatures.** The input FASTA supplies the lengths. SiltWeaver counts 136 strand-canonical tetranucleotides and estimates 64 oriented codon frequencies from locally long stop-free reading frames in 96-base blocks. It estimates enrichment of longer motifs against a third-order nucleotide background. Disjoint windows from the same contig supply positive training pairs. A pilot pass selects 24 pentamers and 40 hexamers whose variation between contigs exceeds their variation between paired windows.

The program stabilizes the counts with square roots. Up to 2,700 pairs of windows, generally 3 kb long, estimate a regularized within-contig covariance. After whitening by that covariance, the program selects 40 directions of variation between contigs. A second set of paired windows, 16 kb long when available, estimates the intrinsic variability of each direction. A fixed projection of tetranucleotide frequencies covers assemblies with fewer than 12 training pairs. Ambiguous sequence interrupts word counts, and the number of usable bases determines the precision of a signature.

**Depth.** Each BAM contributes one square-root mean-depth coordinate. A sampling term decreases with contig length and increases with the observed variance-to-mean ratio. A multivariate distance distinguishes proportional changes in all samples from changes in the shape of the depth profile. SiltWeaver estimates the respective noise levels from linked contigs when sufficient observations are available. With one sample it uses absolute depth alongside sequence and linkage evidence. It retains zero-depth contigs and treats a measured zero as an observation. A missing table row has zero depth weight.

Independent subsets of physically linked contigs test for sample-specific GC bias. During final recruitment, well-supported bins can also have a local GC slope and their own depth variance. These estimates are shrunk toward the assembly-wide model. A normalization term accounts for the extra probability mass of a broad coverage distribution.

**Physical evidence and homology.** SiltWeaver verifies oriented exact end overlaps of 21–256 bases and limits the influence of repetitive anchors and crowded ends. An original indexed BAM reader examines primary paired alignments near the ends, using position, orientation, mapping quality and an insert range learned from each library. Libraries are examined in descending order of depth at each contig. Ends with missing or nonunique sequence connections receive additional sampling. A mate internal to the other contig supplies weaker evidence than two compatible terminal alignments. The reader uses BAI and BGZF with the optional zlib shared runtime. Sequence overlaps and depth remain usable on a run with no BAM data.

Separate sketches cover internal 23-nucleotide words, translated eight-residue words and ten-residue words over a reduced amino acid alphabet. Multiple shared rare words identify homologous kilobase intervals. The program compares matches between two bins with duplication within each bin. A high excess of homologous intervals at dispersed locations provides evidence for competing genome sequences.

**Clustering and recruitment.** Strong physical connections join contigs while their growing group profiles remain compatible. A length-ordered pass proposes centers, ordinarily from groups of at least 1,150 bases. The precision of composition varies approximately as usable length to the power 0.83. Coverage precision uses an effective base count. Small centers require supporting observations. In the single-library case, a leave-one-member-out comparison can retain a few distinctive small groups. Shorter contigs participate in assignment and refinement.

Robust weighted refitting alternates with merge tests. Each merge test projects members onto the sequence, depth and joint directions between two centers, then measures scatter and the gap between distributions. A split test compares one and two Student components with length-specific observation error. A coverage split can use a reproducible valley in the abundance distribution. An additional sequence/coverage direction learned from homologous intervals has to separate held-out homologous pairs. Physical bridges and homology help prevent incompatible splits and joins.

Final contig assignments use a short list of plausible centers, higher-copy abundance hypotheses, physical-neighbor votes and local sequence discriminants. A short, atypical contig can stay unbinned if evidence for its two best placements is weak. If both placements later become the same bin, their shared assignment is restored. Small groups can join a larger bin when independent ends support the connection or when their composition matches multiple regions of that bin and their depths agree. The regional test uses sampled sequence windows and distances to local neighbors in the proposed host.

**Implementation.** Three bounded search trees use joint, sequence-only and depth-only coordinates to shortlist centers in large problems. The fitter revisits the spatial shortlist, and an upper bound on admissible distance terms skips candidates that cannot improve the current assignment. FASTA processing uses a memory mapping in batches. End sequences occupy four bits per base. Feature extraction, sketch sorting, assignment and independent bin tests use OpenMP. Bin centers and intermediate accumulators use assembled bases or effective observation precision as weights.

## Stress checks and limits

- Splitting the mini contigs produced 2,211 fragments, usually 1.4–7.6 kb long. Fragment depths were recomputed from the supplied BAMs, using read length as a surrogate for aligned span and trimming 60 bases at each fragment end. The fragment runs used a dash manifest. An early model emitted 29 bins, recovered zero high-quality bins and had 33.9303% pooled missing bases with four samples. Testing the separation of candidate bins against their member distributions restored all six. The fresh build also recovered six high-quality bins in each of the four single-sample fragment runs.
- With 5,384 shorter fragments, one all-zero depth column and a dash manifest, the binner recovered 6 high-quality bins. It emitted 8 bins, including 1 chimeric bin. Pooled missing was 3.2696% and pooled overshoot was 1.9166%. In a separate test that retained only 8.3–160.6 kb for four of the six genomes, all four depth profiles together recovered six high-quality bins. The individual samples recovered three to four.
- A trial using the full conditional six-mer likelihood for recruitment increased pooled missing on the 2,211-fragment, all-zero-depth check from 2.0283% to 2.3819%. A separate trial including all 64 palindromic six-mers in the learned signature assigned all native mini contigs correctly in all five runs, but lost high-quality bins on several mock abundance-cohort cases. The submitted model uses the assembly-selected motifs.
- A 32-copy timing input contained 70,752 contigs and 310,715,040 bases. The fresh build took 2.81 s and peaked at 157.3 MiB. A 400-copy input contained 884,400 contigs and 3,883,938,000 bases. It took 87.68 s and peaked at 1.18 GiB. A development version took 111.89 s on the latter input. A more aggressive candidate cache ran in 63.81 s and recovered 2,072 of its 2,400 artificial coverage cohorts. Re-evaluating the spatial shortlist and allowing well-supported later splits improved recovery to 2,089 of those cohorts.
- The scale inputs repeat six genomes, use rescaled depth profiles and carry a dash manifest. Their timings exercise large FASTA parsing, feature extraction, clustering and output. BAM throughput on a diverse 4 Gb assembly remains unmeasured. Closely related genomes with very similar abundance, groups represented by only a few short contigs, and compositionally heterogeneous eukaryotes remain difficult cases. The benchmark provides the hidden-set results and comparisons against the established tools.

## Reproduction

The following commands ran from the development workspace. The optional check scripts write their generated inputs, ablations and predictions under the current directory. Only the check scripts read development truth.

```sh
binner/build.sh
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out.tsv 8
python - <<'PY' > final_official.txt
import runpy
from pathlib import Path

score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("out.tsv"), dev, None))
PY
```

The build and measurements were repeated using a fresh copy containing only submission sources.

```sh
mkdir -p rebuild_check
cp -a binner rebuild_check/
rebuild_check/binner/build.sh
python rebuild_check/binner/check_mini.py --prefix final_mini --repeat 5
OPENBLAS_NUM_THREADS=1 python binner/checks/mini_inputs.py fragment --output check_fragments
OPENBLAS_NUM_THREADS=1 python binner/checks/mini_inputs.py fragment --output check_short --lengths 1000 2600
python binner/checks/mini_inputs.py zero --source check_short --output check_short_zero.tsv
python rebuild_check/binner/check_mini.py --data check_fragments --prefix final_frag --repeat 1
rebuild_check/binner/run.sh check_short/contigs.fna check_short_zero.tsv - final_short_zero.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
d = Path("check_short")
s = runpy.run_path("../score.py")["score_run"](d, Path("final_short_zero.tsv"), d, None)
print(s["bins_high"], s["bins_chimeric"], s["n_bins_emitted"], s["overshoot_pooled_pct"], s["missing_pooled_pct"])
PY
OPENBLAS_NUM_THREADS=1 python binner/checks/mini_inputs.py copies --source check_fragments --output check_scale --count 32 --seed 39187 --spread 1.15
OPENBLAS_NUM_THREADS=1 python binner/checks/mini_inputs.py copies --source check_fragments --output large_proxy --count 400
/usr/bin/time -f '%e s %M KiB' rebuild_check/binner/run.sh check_scale/contigs.fna check_scale/depth.tsv check_scale/bams verified_scale.tsv 8
/usr/bin/time -f '%e s %M KiB' rebuild_check/binner/run.sh large_proxy/contigs.fna large_proxy/depth.tsv large_proxy/bams verified_large.tsv 8
```

The local development driver used these commands for the reported intermediate comparisons. Its predictions and experimental sources lived in the development workspace.

```sh
python devcheck.py baseline
python fragment_dev.py
python devcheck.py sigfragment --dir fragments
python devcheck.py modesfrag --dir fragments
python devcheck.py markovfrag --dir fragments
python proxy_dev.py cohorts
python rare_dev.py
python devcheck.py pal_m --exe trial/run.sh
python devcheck.py pal_c --exe trial/run.sh --dir cohorts
python rebuild_check/binner/check_mini.py --data thinned --prefix final_thin --repeat 1
python proxy_metrics.py verified_large.tsv
```

The release sources passed AddressSanitizer and UndefinedBehaviorSanitizer on the native mini assembly and the 310.7 Mb scale input. The sanitizer build also recovered all six native mini bins with zero pooled missing and overshoot. The separate format check covered relative BAM paths, FASTA headers, reordered depth rows, both dash input conventions and thread-count consistency.

```sh
python format_dev.py rebuild_check/binner/run.sh
g++ -std=c++17 -O1 -g1 -Wall -Wextra -Wpedantic -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer binner/main.cpp -o validated_sanitizer -ldl
ASAN_OPTIONS=detect_leaks=0:abort_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./validated_sanitizer ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams asan_final_mini.tsv 4
ASAN_OPTIONS=detect_leaks=0:abort_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./validated_sanitizer check_scale/contigs.fna check_scale/depth.tsv check_scale/bams asan_final_scale.tsv 8
```

## Research references

Dick and colleagues studied oligonucleotide composition as a genome signature in a community-wide analysis. [Genome Biology, 2009](https://doi.org/10.1186/gb-2009-10-8-r85)

Albertsen and colleagues used differential coverage across metagenomes to recover genomes. [Nature Biotechnology, 2013](https://doi.org/10.1038/nbt.2579)

Gelfand and Koonin studied genomic differences in the representation of short palindromes, motivating the palindrome feature trial. [Nucleic Acids Research, 1997](https://doi.org/10.1093/nar/25.12.2430)

The indexed alignment reader follows the public file format and decompression interface. [SAM/BAM and BAI specification](https://samtools.github.io/hts-specs/SAMv1.pdf) and [zlib manual](https://www.zlib.net/manual.html)
