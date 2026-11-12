# Metagenome binner

## Build and interface

```sh
bash binner/build.sh
binner/run.sh contigs.fna depth.tsv bams out.tsv 8
```

`bams` is the manifest filename, with paths relative to its directory; `-` and a manifest containing `-` are supported. The entry point writes headerless `contig<TAB>bin` rows. All runtime source and build inputs are in this directory. The build creates `features` here, with C++17, OpenMP and a statically linked C++ runtime. No installation, network, reference database, pretrained weights, or bioinformatics executable is required. Python uses only its standard library, NumPy and SciPy. No competing binner is called or incorporated.

## Algorithm

1. **Sequence features.** A streaming C++ extractor counts all 136 canonical reverse-complement tetranucleotides with 64-bit counters, including on long eukaryotic contigs. It processes batches with OpenMP and retains assembly order. Frequencies receive a small shrinkage prior learned from the input assembly and a square-root transform. To estimate composition noise, each contig of at least 3 kb also supplies internal sequence segments: halves below 20 kb, and approximately 10 kb segments above that, capped at 20 segments per contig. A deterministic sample of at most 120,000 segments estimates within-contig covariance, with length correction, an eigenvalue floor and trimming of extreme segment residuals. This covariance whitens composition. A second projection keeps 20–48 directions with strong between-contig variation. These transformations are learned anew from each input, without labels.
2. **Depth features.** Every supplied mean/variance pair is read; `totalAvgDepth` is not substituted for the per-sample values. Log(mean + 0.2) gives finite features at zero depth. The distance separates the log-depth vector into a common multiplicative shift (absolute abundance) and differences among samples (differential coverage). Mean-depth uncertainty depends on contig length, depth and the supplied per-base variance. Longer sequences or supported groups have more precise profiles. The code detects whether differential coverage is informative. A single sample, constant profiles and zero-depth cases use more conservative composition clustering and a larger composition contribution to model selection.
3. **Optional read bridges.** A small original BGZF/BAM/BAI reader queries contig-end windows through the supplied indexes. It does not scan whole BAMs or require alignment software. At most the two deepest libraries for each contig are queried. Outward-facing mapped pairs near both ends, MAPQ at least 30, and repeated support establish candidate bridges. Secondary/supplementary and duplicate alignments are ignored. Bridges are processed in support order using a union structure. Contradicting composition/depth profiles and copy-number hubs cannot freely join large groups. The resulting groups improve estimates on short contigs and preserve local linkage evidence.
4. **Clustering.** Longer contigs and linked groups establish provisional centers. A nearest-neighbor index proposes centers, and the original length-aware composition/depth metric selects them. Iterative assignment uses base-pair weights, a weak cluster-size prior and robust downweighting of outliers. Neighboring provisional clusters are compared with a weighted Gaussian information criterion, using composition and orthogonal depth ratios. Precise, differently covered large groups receive an additional compatibility check before merging. This merges subdivisions of a continuous cloud while retaining supported separate populations; no genome count is supplied.
5. **Refinement.** Small isolated modes are removed and their contigs reconsidered against supported bins. A heteroscedastic two-mode fit with shared covariance can split a substantial, well supported second depth population. When differential coverage is unavailable, a similarly penalized composition-mode check is also used. Minimum support and size-fraction requirements prevent tiny repeat modes from defining new genomes. Finally, consistent independent read bridges can reassign short composition outliers. A contig can remain unbinned if it has a very poor fit.

Lengths enter sequence-feature uncertainty, depth-feature uncertainty, group/cluster centers, mode support, and bin size. Typical long-anchor length is 10 kb, with a lower fallback for fragmented assemblies. Short contigs are assigned using their larger uncertainty; they do not have equal influence on centers. The usual provisional minimum bin mass is 70 kb. Bin names and all decisions are independent of contig names.

All computation is on the CPU. OpenMP, BLAS and neighbor queries respect the requested thread count. There is no GPU code. Feature scratch files are temporary and removed after a run. The program never opens development truth or the scorer.

## Development and exact commands

All commands below were run from the writable `work/` directory. Temporary predictions, synthetic fixtures, diagnostic scripts, scores and extracted test features were kept outside `binner/`; they are development artifacts and are not required for build or execution. Only `../dev/mini/` truth was used, by separate evaluation scripts. No external research code, models or packages were fetched.

Initial inspection:

```sh
cat ../TASK.md
cat ../score.py
ls -lh ../dev/mini
head -8 ../dev/mini/depth.tsv
head -8 ../dev/mini/truth.tsv
cat ../dev/mini/bams
```

Build and initial/local runs:

```sh
bash binner/build.sh
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams baseline.tsv 8
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams refined.tsv 8
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv - no_bams.tsv 8
binner/run.sh ../dev/mini/contigs.fna single0.tsv - single_out.tsv 8
binner/features ../dev/mini/contigs.fna mini_feat 8
OPENBLAS_NUM_THREADS=8 python analyze.py
OPENBLAS_NUM_THREADS=8 python metric_analysis.py
python bam_analysis.py
OPENBLAS_NUM_THREADS=8 python diagnose.py
```

The first build exposed an environment C++ runtime mismatch. Adding `-static-libstdc++ -static-libgcc` fixed it; the build script contains those flags.

Synthetic stress fixtures replicated supplied sequences under new, independently varied per-genome depth profiles. They test separation and scaling, not unseen sequence diversity. Additional fixtures cut supplied contigs into 5 kb pieces and generated Poisson read-depth noise, reduced depth 20-fold, suppressed all coverage, or retained only a small set of short contigs for one genome. These generators and their labels were used only outside the submission for testing:

```sh
python make_stress.py 20
python make_stress.py 166
python fragment_dev.py frag5k 5000
python fragment_dev.py frag5k_low 5000 .05
python close_profiles.py .02
python close_profiles.py .05
python mixed_fragment.py
binner/run.sh stress20/contigs.fna stress20/depth.tsv stress20/bams stress20_out.tsv 8
binner/run.sh stress166/contigs.fna stress166/depth.tsv stress166/bams stress166_out.tsv 8
binner/run.sh frag5k/contigs.fna frag5k/depth.tsv - frag5k_out.tsv 8
binner/run.sh frag5k_low/contigs.fna frag5k_low/depth.tsv - frag5k_low_out.tsv 8
binner/run.sh close0.02/contigs.fna close0.02/depth.tsv - close002.tsv 8
binner/run.sh close0.05/contigs.fna close0.05/depth.tsv - close005.tsv 8
binner/run.sh mixed_frag/contigs.fna mixed_frag/depth.tsv - mixed_frag_before.tsv 8
binner/run.sh rare_frag/contigs.fna rare_frag/depth.tsv - rare_frag_before.tsv 8
OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 python test_linked_clones.py
```

Intermediate algorithm revisions were evaluated with the same arguments and prediction filenames `likelihood.tsv`, `modes.tsv`, `dynamic.tsv`, `rescued.tsv`, `nondiff.tsv`; the no-BAM fragment/stress variants used suffixes `_ll`, `_modes`, `_tied`, `_dynamic`, `_rescued` and `_comp`. Corresponding scratch JSON scores were written outside the tool directory.

Official self-scoring used the module interface, for example:

```sh
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
print(score_run(dev, Path('nondiff.tsv'), dev, None))
PY
```

Final verification commands and measured results are recorded below after the final build.


## Final verification

Exact final verification commands:

```sh
bash binner/build.sh
python verify_final.py
binner/features ../dev/mini/contigs.fna clean_features 8
binner/features long_feature_test.fna long_test_features 8
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv - cleaned_no_bams.tsv 8
cmp final_no_bams.tsv cleaned_no_bams.tsv
python fresh_check.py
binner/run.sh stress166/contigs.fna stress166/depth.tsv - final_large_clean.tsv 8
```

`verify_final.py` ran the following exact argument sets sequentially and used `runpy.run_path('../score.py')['score_run']` on each prediction:

```sh
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams final_mini.tsv 8
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv - final_no_bams.tsv 8
binner/run.sh ../dev/mini/contigs.fna final_depth0.tsv final_bams0 final_single0.tsv 8
binner/run.sh ../dev/mini/contigs.fna final_depth1.tsv final_bams1 final_single1.tsv 8
binner/run.sh ../dev/mini/contigs.fna final_depth2.tsv final_bams2 final_single2.tsv 8
binner/run.sh ../dev/mini/contigs.fna final_depth3.tsv final_bams3 final_single3.tsv 8
binner/run.sh frag5k/contigs.fna frag5k/depth.tsv - final_frag5k.tsv 8
binner/run.sh frag5k_low/contigs.fna frag5k_low/depth.tsv - final_frag5k_low.tsv 8
binner/run.sh ../dev/mini/contigs.fna zero_mini.tsv - final_zero_mini.tsv 8
binner/run.sh frag5k/contigs.fna zero_frag5k.tsv - final_zero_frag5k.tsv 8
binner/run.sh rare_frag/contigs.fna rare_frag/depth.tsv - final_rare_frag.tsv 8
binner/run.sh close0.02/contigs.fna close0.02/depth.tsv - final_close_strains.tsv 8
binner/run.sh stress166/contigs.fna stress166/depth.tsv - final_large_synthetic.tsv 8
```

Single-sample tables retained just one mean/variance pair, and each manifest contained only its matching BAM. Zero-depth cases used one sample with zero means and variances. The rare-fragment fixture retained about 100 kb of short contigs for one genome among the other five. Linked-clone checks replicated the observed mini read-link graph for each synthetic copy; they test linkage/cluster logic independently of BAM parsing.

| Test | HQ / genomes | Bins emitted | Chimeric bins | Pooled missing % | Pooled overshoot % |
|---|---:|---:|---:|---:|---:|
| Original mini, all BAMs | 6 / 6 | 6 | 0 | 0.0000 | 0.0000 |
| Original mini, no BAMs | 6 / 6 | 8 | 0 | 2.1089 | 0.0124 |
| Single sample 1 | 6 / 6 | 7 | 0 | 0.8008 | 0.0000 |
| Single sample 2 | 6 / 6 | 7 | 0 | 0.8008 | 0.0000 |
| Single sample 3 | 6 / 6 | 6 | 0 | 0.0511 | 0.0000 |
| Single sample 4 | 6 / 6 | 7 | 0 | 0.8008 | 0.0000 |
| 5 kb fragments | 6 / 6 | 6 | 0 | 0.0755 | 0.0124 |
| 5 kb fragments, 20-fold lower depth | 6 / 6 | 6 | 0 | 0.1735 | 0.1104 |
| Original contigs, zero depth | 6 / 6 | 9 | 0 | 3.5110 | 0.0389 |
| 5 kb fragments, zero depth | 6 / 6 | 6 | 0 | 1.0480 | 1.0480 |
| Rare short-only genome | 6 / 6 | 8 | 0 | 2.6393 | 0.0156 |
| Identical copies, close profiles, no links | 11 / 12 | 16 | 4 | 4.9452 | 1.1890 |
| 996 synthetic copies of the six sources | 996 / 996 | 1195 | 77 | 1.6590 | 0.1553 |

The mini prediction assigns all 187 contigs correctly: six HQ bins, no chimeric bins, no missing or foreign bases, and bp-weighted ARI 1.0. Linked-clone tests recovered 12/12 HQ bins in both four-sample and single-sample modes, with one additional chimeric small bin. The synthetic large case has 31,042 contigs and 1.612 Gb; all 996 dominant main bins are HQ, but there are also extra small bins, including 77 chimeric bins. This fixture reuses six source compositions and does not establish accuracy on unseen taxa.

The final large run took 38.205 seconds end to end at eight threads, including feature extraction, without BAMs. The full verification driver's maximum reported process RSS was 346,528 KiB (338.4 MiB); this is a process RSS measurement, not a cgroup memory measurement. The fresh-copy check copied only the seven source/documentation files, built from `/tmp`, and invoked the copied launcher from `/tmp` with absolute input/output paths at one thread. It recovered the perfect mini prediction in 2.194 seconds. A one-contig, zero-depth input also produced a usable assignment. A 40.96 Mb sequence feature check confirmed normalized frequencies and zero frequencies for an N-only sequence.

Source cleanup preserved Python ASTs, removed unused clustering code, avoided full double-precision feature matrices, and skipped unnecessary group copies when no read bridges exist. Final source files contain no development labels, model weights or compiled executable. `build.sh` must produce the executable in the copied tool directory before timed execution; the launcher also builds automatically if it is absent.
