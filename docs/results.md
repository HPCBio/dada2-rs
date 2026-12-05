# Benchmark results

Head-to-head performance vs R DADA2 on three representative datasets: 
* MiSeq (364 samples, full data from [citation needed])
* PacBio HiFi (95 samples, full data from [citation needed])
* NovaSeq V4, 16S (30 samples, full data from [citation needed])

Numbers come from the benchmark harness (see [Tooling &
metrics](benchmarking.md)) run on our cluster — the datasets are large, so
these are run manually and the tables below are regenerated from each run's
`summary.csv` with [`bench_table.py`](#regenerating-these-tables).

## Methodology

- **Function-vs-function.** Each mode compares the dada2-rs subcommand against
  its direct R analog, one process each: `dada-pooled` ↔ `pool=TRUE`, multi-input
  `dada` ↔ `pool=FALSE`, `dada-pseudo` ↔ `pool="pseudo"`.
- **Wall** is the fair end-to-end time (R as a single chained process). **Speedup** =
  R wall ÷ dada2-rs wall.
- **Peak RSS** is the per-process high-water mark. The ratio is reported as
  **dada2-rs ÷ R**, so it reads directly as a fraction of the comparator's
  memory: **<1× means dada2-rs uses *less*** (e.g. 0.7× = 70% of R's RSS, a 30%
  reduction) and **>1× means more** (2.0× = twice R's). This fraction-of-the-
  comparator convention is the one commonly used in memory benchmarks to surface
  a reduction directly, and it handles both wins and increases in one column — at
  the cost of running in the *opposite* direction to Speedup (where higher is
  better). **Bold** marks the rows where dada2-rs wins the axis.
- **Build:** `release-native` unless noted. See
  [build target](benchmarking.md#6-build-target-matters).
- **Correctness** (ASV concordance) is validated separately — see
  [concordance tooling](benchmarking.md#5-concordance-validation-tooling).

### What these tables do and do not compare

Not every row is a like-for-like comparison, and the effort behind them is not
evenly spread. Both matter for reading a speedup column honestly.

- **Optimisation effort is concentrated in `dada` and `learn-errors`** —
  specifically the k-mer screen and the pairwise aligner at their core. Almost
  every [finding](findings/index.md) in this project comes from those two steps.
- **The other steps are multithreaded, with fewer optimizations.** Trimming,
  filtering and primer removal are faster mainly because per-sample work runs
  concurrently ([threading the serial steps](findings/threading-serial-steps.md)),
  not because the algorithms were reworked.
- **Chimera removal makes R's calls but skips most of R's alignments.** It is a
  direct port of R's algorithm. Before any alignment, a bound on each parent's
  overlap shows whether that parent can still change the call. If it can't, the
  parent is not aligned. Output is identical to the exhaustive scan on all three
  methods, with and without `--allow-one-off`
  ([#375](https://github.com/HPCBio/dada2-rs/issues/375)). Where chimera work *has* gone deeper — the
  trimera screen and [`chimera-diagnostics`](commands/chimera-diagnostics.md) —
  it deliberately departs from R's approach, so it is not an optimisation of the
  R step and is not benchmarked as one.
- **Taxonomic assignment is benchmarked separately**, on the same ASVs for both
  tools: see [Taxonomic assignment](#taxonomic-assignment).
- **`make_table` is not a comparable step.** The two tools are given different
  inputs and do different work: dada2-rs reads several per-sample JSON artifacts
  with no mapping information, while R converts a single in-memory RDS object
  that already carries its read → ASV mapping. Both finish in well under a
  second on every dataset here, so the only property that has ever mattered for
  this step is that the **output is identical**; the ratio in the column is an
  artifact of the comparison, not a result.

!!! note "Populate from a cluster run"
    We generate the results using `dev/benchmark/bench_pooled.py` 
    and summarize with:
    ```bash
    python3 dev/benchmark/bench_table.py \
        "pooled=bench_true/summary.csv" \
        "per-sample=bench_false/summary.csv" \
        "pseudo=bench_pseudo/summary.csv"
    ```
    then paste the table below.

## Current results: dada2-rs vs R DADA2 1.42.0 (December 2026)

| Dataset | dada2-rs wall (s) | R wall (s) | Speedup | dada2-rs peak (MB) | R peak (MB) | Peak RSS (rs÷R) |
|---|---:|---:|---:|---:|---:|---:|
| MiSeq SOP (384 samples) | 95.1 | 711.3 | **7.5×** | 2669 | 5764 | **0.5×** |
| NovaSeq 16S (30 samples, pre-filtered) | 303.6 | 3986.5 | **13.1×** | 10863 | 8785 | *1.2×* |
| PacBio HiFi (95 samples), k=5 | 690.7 | 5432.1 | **7.9×** | 11380 | 39713 | **0.3×** |
| PacBio HiFi (95 samples), k=7 | 204.8 | 5432.1* | **26.5×** | 20778 | 39713* | **0.5×** |

`*` R from the k=5 run (R's k-mer size is fixed at 5).

- **Every step is faster than R.** Chimera removal is now 9–83× faster, after
  being level with R
  ([#375](https://github.com/HPCBio/dada2-rs/issues/375)). On NovaSeq it took
  291 s, half the wall time; it now takes 3.1 s, and end-to-end went from 6.8×
  to 13.1×.
- **R itself is ~2× faster than in the June 2026 runs** (MiSeq 1285 → 711 s,
  PacBio 11885 → 5432 s), so speedups from [earlier results](#earlier-results)
  are not comparable with these. See [R's own speedup](#rs-own-speedup).
- **NovaSeq is the one dataset where dada2-rs uses more memory than R.** Its peak is
  in `merge-pairs` (10.9 GB); denoising peaks at 3.6 GB.

Setup:

- dada2-rs `0.5.0-6a7092c` (`main` after #376 and #377), `release-native`.
- R 4.6.2 with DADA2 1.42.0 in the TADA image `ghcr.io/hpcbio/tada:r4.6.2-dada2-1.42.0`,
  run as one process (`--r-mode single`).
- Pooled denoising, 48 threads, `--numa bind` on both stacks, one exclusive node
  (hpcbioamd, 252 cores).
- 2 reps per dataset; the reps agree within 2%, and the tables show rep 1.
- The R numbers are from the November 2026 runs (jobs 35049–35051). Only the
  dada2-rs side was rerun (job 35116), since only it changed.
- NovaSeq inputs were already filtered (`--prefiltered`), and both stacks use the
  binned-quality error function (`binned-qual:2,11,25,37`).

### Per step

**MiSeq SOP, pooled, k=5**

| Step | dada2-rs wall (s) | dada2-rs cores | dada2-rs peak (MB) | R wall (s) | Speedup |
|---|---:|---:|---:|---:|---:|
| filter | 3.3 | 33.9 | 18 | 10.2 | **3.1×** |
| learn_fwd | 5.2 | 33.2 | 521 | 43.5 | **8.4×** |
| learn_rev | 6.2 | 33.4 | 562 | 89.6 | **14.5×** |
| dada_fwd | 42.4 | 27.3 | 1476 | 224.6 | **5.3×** |
| dada_rev | 32.6 | 21.7 | 1298 | 200.1 | **6.1×** |
| merge | 4.8 | 26.0 | 2669 | 131.2 | **27.4×** |
| make_table | 0.6 | 1.0 | 333 | 0.1 | 0.1× |
| remove_bimera | 0.15 | 22.0 | 22 | 1.3 | **8.8×** |
| TOTAL | 95.1 | 26.1 | 2669 | 711.3 | **7.5×** |

**NovaSeq 16S, pooled, k=5, pre-filtered**

| Step | dada2-rs wall (s) | dada2-rs cores | dada2-rs peak (MB) | R wall (s) | Speedup |
|---|---:|---:|---:|---:|---:|
| learn_fwd | 45.1 | 44.2 | 1420 | 352.9 | **7.8×** |
| learn_rev | 25.4 | 41.2 | 1526 | 194.7 | **7.7×** |
| dada_fwd | 117.8 | 34.4 | 3577 | 1625.9 | **13.8×** |
| dada_rev | 95.3 | 32.7 | 3461 | 1352.2 | **14.2×** |
| merge | 15.8 | 23.2 | 10863 | 196.0 | **12.4×** |
| make_table | 1.1 | 1.0 | 499 | 0.1 | 0.1× |
| remove_bimera | 3.1 | 40.0 | 284 | 255.9 | **83.4×** |
| TOTAL | 303.6 | 35.2 | 10863 | 3986.5 | **13.1×** |

**PacBio HiFi, pooled** (R at k=5)

| Step | dada2-rs k=5 wall (s) | dada2-rs k=7 wall (s) | R wall (s) | Speedup k=5 | Speedup k=7 |
|---|---:|---:|---:|---:|---:|
| remove_primers | 5.4 | 5.4 | 2225.6 | **412×** | **412×** |
| learn | 16.2 | 9.8 | 84.8 | **5.2×** | **8.7×** |
| dada | 668.4 | 189.0 | 3103.8 | **4.6×** | **16.4×** |
| make_table | 0.4 | 0.4 | 0.0 | — | — |
| remove_bimera | 0.33 | 0.33 | 9.9 | **30×** | **30×** |
| TOTAL | 690.7 | 204.8 | 5432.1 | **7.9×** | **26.5×** |

The R `remove_primers` row adds R's `removePrimers` (2211.4 s) and `filterAndTrim`
(14.2 s); `remove-primers` does both in one pass. Peak RSS: dada2-rs 11.4 GB (k=5)
and 20.8 GB (k=7), both in `dada`; R 39.7 GB.

### Per-sample and pseudo-pooled

| Dataset | Mode | dada2-rs wall (s) | R wall (s) | Speedup | dada2-rs peak (MB) | R peak (MB) | Peak RSS (rs÷R) |
|---|---|---:|---:|---:|---:|---:|---:|
| MiSeq SOP | per-sample | 28.7 | 387.5 | **13.5×** | 2704 | 1482 | *1.8×* |
| MiSeq SOP | pseudo | 47.1 | 590.6 | **12.5×** | 2636 | 1688 | *1.6×* |
| NovaSeq 16S | per-sample | 119.2 | 984.3 | **8.3×** | 11077 | 1703 | *6.5×* |
| NovaSeq 16S | pseudo | 184.5 | 1581.5 | **8.6×** | 11238 | 1949 | *5.8×* |
| PacBio HiFi, k=5 | per-sample | 161.1 | 3065.9 | **19.0×** | 10619 | 2586 | *4.1×* |
| PacBio HiFi, k=7 | per-sample | 52.3 | 3065.9* | **58.7×** | 13317 | 2586* | *5.1×* |
| PacBio HiFi, k=5 | pseudo | 379.4 | 4182.2 | **11.0×** | 11963 | 2770 | *4.3×* |
| PacBio HiFi, k=7 | pseudo | 101.8 | 4182.2* | **41.1×** | 17753 | 2770* | *6.4×* |

`*` R from the k=5 run.

- **dada2-rs uses more memory than R in both modes, on every dataset.** R
  denoises one sample at a time; dada2-rs runs several at once. On Illumina the
  peak is in `merge-pairs`
  ([#380](https://github.com/HPCBio/dada2-rs/issues/380)), and denoising stays
  under 1.1 GB (MiSeq) and 4.8 GB (NovaSeq). On PacBio it is in denoising, and
  [`--sample-jobs`](commands/dada.md) trades it for time.
- **PacBio's end-to-end ratio is mostly primer removal.** R's serial
  `removePrimers` takes ~2180 s of R's total in both modes; the `dada` step alone
  is 5.3–5.6× faster at k=5 (table below).
- **Pseudo-pooling does less work in dada2-rs by default.** R's `dada()` re-fits
  the error model between the two rounds; dada2-rs keeps the round-1 model and
  passes only the priors
  ([why](findings/pseudo-pooling-priors-vs-error-model.md)).
  `--reestimate-err-between-rounds` does R's re-fit, and costs almost nothing:

| Dataset | pseudo, default (s) | pseudo, `--reestimate-err-between-rounds` (s) | Speedup vs R |
|---|---:|---:|---:|
| MiSeq SOP | 47.1 | 48.0 | **12.3×** |
| NovaSeq 16S | 184.5 | 184.8 | **8.6×** |
| PacBio HiFi, k=5 | 379.4 | 376.9 | **11.1×** |
| PacBio HiFi, k=7 | 101.8 | 104.2 | **40.1×** |

**`dada` step only** (forward / reverse on Illumina)

| Dataset | Mode | dada2-rs (s) | R (s) | Speedup |
|---|---|---:|---:|---:|
| MiSeq SOP | per-sample | 6.6 / 4.7 | 85.0 / 67.6 | **12.9× / 14.3×** |
| MiSeq SOP | pseudo | 17.0 / 12.3 | 192.9 / 151.5 | **11.3× / 12.3×** |
| NovaSeq 16S | per-sample | 19.7 / 17.7 | 137.4 / 130.6 | **7.0× / 7.4×** |
| NovaSeq 16S | pseudo | 52.7 / 45.5 | 408.9 / 358.2 | **7.8× / 7.9×** |
| PacBio HiFi, k=5 | per-sample | 138.9 | 777.1 | **5.6×** |
| PacBio HiFi, k=7 | per-sample | 37.0 | 777.1* | **21.0×** |
| PacBio HiFi, k=5 | pseudo | 357.2 | 1893.0 | **5.3×** |
| PacBio HiFi, k=7 | pseudo | 86.2 | 1893.0* | **22.0×** |

Setup as for pooled, with these differences:

- Both stacks were run fresh (jobs 35125–35127; re-estimate arm job 35577), same
  dada2-rs build (`0.5.0-6a7092c`).
- R passes `learnErrors`' error function to `dada()` as well
  ([#379](https://github.com/HPCBio/dada2-rs/pull/379)), so pseudo-pooling's
  re-fit uses the same model family as learning (binned-quality on NovaSeq,
  `PacBioErrfun` on PacBio).
- 2 reps per run, agreeing within 1%; the tables show rep 1.

### Chimera removal, all methods

`remove-bimera-denovo` on the benchmark's NovaSeq 16S table (30 samples × 42,326
ASVs), 48 threads, `--numa bind`. The reference column is `main` before #376
for consensus and pooled. For per-sample it is the same code with pruning off,
because `main`'s per-sample ran on one thread. Outputs are identical in every
case (jobs 35078, 35085).

| Method | Model | Reference (s) | Now (s) | Speedup |
|---|---|---:|---:|---:|
| consensus | strict | 292 | 3.1 | **93×** |
| consensus | `--allow-one-off` | 294 | 10.0 | **29×** |
| pooled | strict | 193 | 2.4 | **79×** |
| pooled | `--allow-one-off` | 175 | 11.5 | **15×** |
| per-sample | strict | 273 | 2.6 | **104×** |
| per-sample | `--allow-one-off` | 271 | 9.7 | **28×** |

### R's own speedup

R ran about 2× faster here than in the June 2026 (v0.1.1) runs. Both the R build
and the thread placement contribute. An R-only MiSeq run on the same node
separates the two:

| R run | Wall (s) | dada F / R (s) | merge (s, single-threaded) |
|---|---:|---:|---:|
| 48 threads, `--numa bind` (table above) | 711 | 225 / 200 | 131 |
| 48 threads, no placement | 815 | 265 / 239 | 132 |
| 24 threads, no placement | 874 | 300 / 254 | 132 |
| June 2026: 24 threads, no placement, host R 4.5.1 | 1285 | 436 / 355 | 246 |

- **Binding to one NUMA node speeds R up by 15%** (dada by 17–19%), so the comparison
  above gives R the same placement benefit as dada2-rs. The single-threaded merge
  step is unchanged, which confirms the node ran at the same speed in all three runs.
- **Going from 24 to 48 threads gains R only 7%**; R keeps about 10 cores busy.
- **The rest of the gain is not threading.** Merge (246 → 132 s) and PacBio's serial
  `removePrimers` (5410 → 2211 s) both ran about 2× faster. The R build changed
  (image R 4.6.2 / DADA2 1.42.0 vs host R 4.5.1), and node conditions may have
  differed too; these runs cannot separate those two causes.

### Taxonomic assignment

`assign-taxonomy` and `assign-species` against R's `assignTaxonomy` and
`addSpecies` on SILVA 138.2, given the same query FASTA: the chimera-free ASVs
from the pooled runs above.

| Dataset | Step | dada2-rs wall (s) | R wall (s) | Speedup | dada2-rs peak (MB) | R peak (MB) | Peak RSS (rs÷R) |
|---|---|---:|---:|---:|---:|---:|---:|
| MiSeq SOP (724 ASVs) | taxonomy | 2.7 | 92.6 | **34×** | 2312 | 3901 | **0.59×** |
| | species | 1.6 | 33.1 | **21×** | 556 | 4171 | **0.13×** |
| NovaSeq 16S (26,749 ASVs) | taxonomy | 8.5 | 465.0 | **55×** | 2326 | 6201 | **0.38×** |
| | species | 5.8 | 324.3 | **56×** | 1659 | 42052 | **0.04×** |
| PacBio HiFi (2,048 ASVs) | taxonomy | 28.8 | 452.8 | **16×** | 5937 | 8196 | **0.72×** |

- **Memory is the risk the reference size posed, and it holds.** On full SILVA
  (452,055 references) dada2-rs peaks at 2.3 GB on V4 and V3–V4 ASVs and
  5.9 GB on full-length 16S, below R in every case. R's `addSpecies` peaks at
  41 GB on NovaSeq.
- **Classification is 16–55× faster than R.** It ran at R's speed until #396
  built the model table in parallel and stored it k-mer-major, so each query
  k-mer adds to every genus at once
  ([details](findings/taxonomy-table-layout.md)). On MiSeq, reading the reference now
  dominates: dada2-rs keeps 5.7 of 48 cores busy.
- **Species assignment is 21–56× faster**, since R's step runs on one core.
- **Assignments agree with R as closely as each tool agrees with itself.**
  dada2-rs and R differ on no more rows than either tool does between two seeds
  (table below). Every difference is a call on one side and NA on the other,
  most with both bootstraps within 10 of `--min-boot`; no row is assigned to a
  different taxon.

| Dataset | dada2-rs vs R | dada2-rs, other seeds | R, other seeds |
|---|---:|---:|---:|
| MiSeq SOP | 1.24% | 1.52–1.93% | 1.52% |
| NovaSeq 16S | 1.29% | 1.34–1.35% | 1.33–1.38% |
| PacBio HiFi | 0.73% | 0.63–0.78% | 0.73–1.03% |

Rows that differ at any level. "Other seeds" compares the default seed with
seeds 1 and 2. R's bootstrap follows `set.seed()`; only its tie-breaking does
not ([dada2#2211](https://github.com/benjjneb/dada2/issues/2211)), and two R
runs at one seed agreed exactly on all three datasets.

Species calls match R except for one NovaSeq ASV that dada2-rs assigns and R
does not: its matching references carry two genus names
([#391](https://github.com/HPCBio/dada2-rs/issues/391)).

Reference size, NovaSeq 16S, taxonomy only, training set subsampled at random:

| References | dada2-rs wall (s) | R wall (s) | dada2-rs peak (MB) | R peak (MB) |
|---:|---:|---:|---:|---:|
| 10,000 | 1.6 | 149.8 | 763 | 3345 |
| 50,000 | 3.5 | 288.0 | 1162 | 3983 |
| 150,000 | 6.4 | 371.9 | 1587 | 4795 |
| 452,055 (full) | 8.5 | 465.0 | 2326 | 6201 |

Setup:

- dada2-rs `0.6.0-dev.ged8a4ca0`, `release-native` (job 37632); R 4.6.2 with
  DADA2 1.42.0 in the TADA image (jobs 36965, 37018, 37019). The agreement
  table was measured with `0.6.0-dev.g041d95d`, whose assignments the #396
  build reproduces exactly.
- Illumina: `silva_nr99_v138.2_toGenus_trainset.fa.gz` then
  `silva_v138.2_assignSpecies.fa.gz`. PacBio: the 7-level
  `silva_nr99_v138.2_toSpecies_trainset.fa.gz`, no species step.
- `--min-boot 50`, no reverse-complement search, 48 threads on both
  (`multithread=48` in R), `--numa bind`, one exclusive node.
- 2 reps per tool, within 1% (dada2-rs species on NovaSeq: 3%); the tables
  show rep 1.
- Harness: `dev/benchmark/bench_taxonomy.py` (timing, control channels) and
  `dev/benchmark/compare_taxonomy.py` (per-level comparison).

## Earlier results

Older tables are in git history. They are not comparable with the current ones:
both builds changed, and R itself runs about 2× faster now
([R's own speedup](#rs-own-speedup)).

| Date | dada2-rs | R | Setup | MiSeq pooled | PacBio pooled, k=5 | Tables |
|---|---|---|---|---:|---:|---|
| June 2026 | 0.1.1 | 4.5.1 (host) | 24 threads, no placement | 3.1× | 2.7× | [results.md @ a5ac5ef](https://github.com/HPCBio/dada2-rs/blob/a5ac5ef/docs/results.md) |
| November 2026 | 0.5.0 | 1.42.0 (image) | 48 threads, `--numa bind` | 7.6× | 7.9× | [results.md @ 3385258](https://github.com/HPCBio/dada2-rs/blob/3385258/docs/results.md) |
| December 2026 | `main` after #377 | 1.42.0 (image) | 48 threads, `--numa bind` | 7.5× | 7.9× | this page |

The analyses that sat beside the June tables have moved to findings:

- [Pooled `dada`'s serial phases](findings/pooled-serial-phases.md): why pooled
  `dada` used half the cores, why threading the serial scans failed, and the
  incremental shuffle and `b_bud` fixes.
- [Pooled memory](findings/pooled-memory.md): the #32 A/B on dropping the
  resident k-mer vector.
- [Pseudo-pooling: stream samples, don't cache them](findings/pseudo-streaming.md):
  the `--cache-samples` trade-off.
- [K-mer screen size](findings/kmer-size-screening.md) and
  [threading the serial steps](findings/threading-serial-steps.md) cover the
  k-mer and `remove-primers` notes.

## Regenerating these tables

After a run, distill its `summary.csv` to Markdown:

```bash
# scorecard across modes (one row per run)
python3 dev/benchmark/bench_table.py \
    "pooled=bench_true/summary.csv" \
    "per-sample=bench_false/summary.csv" \
    "pseudo=bench_pseudo/summary.csv"

# per-step breakdown for one run
python3 dev/benchmark/bench_table.py --per-step bench_pseudo/summary.csv
```

Paste the output into the tables above.
