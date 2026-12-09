# Diagnostics

This page documents **experimental diagnostic tooling** built into `dada2-rs`, along with related helper scripts, for interrogating the internals of the DADA2 algorithm. 

---

## `--failed-uniques`: which sequences failed to denoise

A recurring question (e.g. [benjjneb/dada2#1899](https://github.com/benjjneb/dada2/issues/1899)) is *which* unique sequences fail to denoise — particularly for high-diversity samples (soil, seawater) that shed substantial reads through denoising. DADA2's answer lives in the per-unique `map`: a unique whose final abundance p-value falls below `OMEGA_C`, and that is not corrected to any cluster center, gets a `null` map entry (R's `$map == NA`). Those nulls are the uniques that failed to denoise, and they can be traced back to the reads they cost.

`dada2-rs` exposes this directly. The `--failed-uniques <FILE>` flag — available on `dada`, `dada-pseudo`, and `dada-pooled` — writes a TSV of the dropped uniques and their abundances, so you don't have to hand-join the `map` to the derep uniques.

### Output

A tidy long-format TSV with a header, one row per failed unique per sample it appears in:

```
sequence	sample	reads
TACGAAGG…AACA	soil_A	7
TACGGAGG…AATC	soil_A	3
TACGGAGG…AAAC	soil_B	2
```

| Column | Meaning |
|---|---|
| `sequence` | The unique that failed to denoise (`map == null`). |
| `sample` | Sample the unique (and its reads) belongs to. |
| `reads` | Reads this unique contributed in that sample (i.e. reads lost to the failure). |

Rows are sorted by `sample`, then descending `reads`, then `sequence`, so output is deterministic regardless of how many samples were denoised concurrently. Sum the `reads` column (optionally per sample) to get the total reads lost to failed denoising.

### Semantics follow the subcommand

The notion of "failed" matches how each subcommand denoises:

| Subcommand | "Failed" decided | `reads` is |
|---|---|---|
| `dada`, `dada-pseudo` | **per sample** (`map == null`; for pseudo, in the round-2 pass) | the unique's in-sample abundance |
| `dada-pooled` | **globally** — pooled denoising runs once on the merged unique table, so failure is a property of the merged index (`result.map == null`) | the failed merged unique's read count *in that sample* (one row per sample it appears in) |

!!! note "Per-sample `null` is unambiguous"

    In the pooled per-sample output JSON, a `map` entry could in principle be
    `null` either because the unique failed denoising or because its cluster has
    zero reads in that sample. The latter never actually happens for a unique
    that is present in the sample (a present unique always carries ≥1 read into
    its cluster), so a per-sample `map == null` always means a genuine denoising
    failure. The `--failed-uniques` TSV reports only real failures.

### Invocation

```bash
# single sample
dada2-rs dada sampleA.fastq.gz --error-model err.json \
    -o sampleA.dada.json --failed-uniques sampleA.failed.tsv

# multi-sample (per-sample failures, one combined TSV with a sample column)
dada2-rs dada *.fastq.gz --error-model err.json \
    --output-dir dada_out/ --failed-uniques failed.tsv

# pooled (global failures, expanded per sample)
dada2-rs dada-pooled *.fastq.gz --error-model err.json \
    -o pooled_out/ --failed-uniques failed.tsv
```

To trace a failed unique's divergence from the nearest surviving ASV (is it a distant artifact, or a real low-abundance variant the abundance test shed?), feed the same `dada` run to [`kdist-calibrate --from-dada`](#3-post-inference-mode-from-dada), whose `failed` class is exactly this population.

---

## `kdist-calibrate`: k-mer screen, `KDIST_CUTOFF`, `BAND_SIZE`

Currently the k-mer **screen** (`KDIST_CUTOFF`) and the alignment **band size** 
(`BAND_SIZE`) are two constants that ship with set defaults or recommendations, but without much documentation on how these were derived (which data were used, the tools for calibration, etc). Some of the tooling, e.g., ESPRIT, also are no longer available online. 

!!! note "Diagnostic subcommand"

    `kdist-calibrate` is a **diagnostic** subcommand: it exists to *measure* and
    *characterize* algorithm behaviour, not to denoise, and is not part of the
    denoising pipeline itself. Treat its results as exploratory — see the
    [caveats](#caveats) before drawing conclusions, especially the small sample
    sizes behind the preliminary numbers below.


### What it measures

DADA2 avoids most pairwise alignments with an inexpensive **k-mer distance screen**:
pairs whose k-mer distance exceeds `KDIST_CUTOFF` (default **0.42**, nominally
"~10% nucleotide divergence", calibrated on Illumina 16S) are assumed too
different to be linked by amplicon error and skipped. Surviving pairs are
aligned within a diagonal **band** (`BAND_SIZE`, default **16**, with PacBio HiFi data recommendations being **32**).

Both constants raise questions this tool answers empirically:

- **What divergence does `kdist = 0.42` actually correspond to** on *your* data,
  platform, `k`, and pooling regime? (as noted, the original ESPRIT reference
  implementation that defined the k-mer distance is no longer available.)
- **How much headroom does 0.42 have** above the real error-copy distances —
  i.e. how far could it be tightened without dropping true error copies?
- **Is `BAND_SIZE = 16` the right size** — does it cover real error-copy
  alignments, and is it over-provisioned for short reads?

It answers these by re-deriving, on real sequences, the relationship between the
k-mer distance and the **true unbanded NW alignment divergence**.

---

### Invocation

The input is one or more **derep JSON** files (`.json` / `.json.gz`, as produced
by the `derep` subcommand):

```bash
dada2-rs kdist-calibrate sampleA.derep.json [sampleB.derep.json ...] \
    --k 5 --threads 8 --verbose -o kdist.csv
```

| Flag | Default | Meaning |
|---|---|---|
| `--k` | `5` | k-mer size (DADA2 fixed k-mer size is 5; full-length PacBio wants 7). |
| `--cutoff` | `0.42` | Screen cutoff used for the `screened_in` flag and summaries. |
| `--band` | `-1` | Alignment band radius; **negative = unbanded** (the correct default — a band would truncate the divergence of distant pairs). |
| `--max-pairs` | `200000` | Max pairs computed **per population** (random-subsample above this to bound the O(n²) cost). |
| `--max-uniques` | `0` (all) | Randomly subsample each sample to at most this many uniques before pairing. |
| `--per-sample` | off | Compute pairs **within** each sample (independent regime) instead of pooling all uniques into one set (full-pool regime). |
| `--nearest-parent` | off | Abundance-aware mode (see below). |
| `--from-dada` | off | Post-inference mode (see below); positional inputs are `dada` output JSONs. |
| `--from-dada-pooled` | off | Pooled post-inference mode (see below); positional inputs are the pooled record(s) written by `dada-pooled --pooled-record <path>`. Self-contained — no `--derep-dir`. |
| `--derep-dir` | — | With `--from-dada`: directory of the derep JSONs that fed `dada` (matched by sample name). |
| `--threads` | `1` | Threads for the parallel Needleman–Wunsch alignments. |
| `--seed` | fixed | RNG seed for subsampling (reproducible). |
| `-o`, `--output` | stdout | Write the CSV here. |
| `--verbose` | off | Print per-population progress and summaries to stderr. |

!!! note "Pooling mode = which sequences you feed it"

    The pair *population* the screen sees depends on the denoising mode.
    `--per-sample` mirrors per-sample/independent denoising; the default pools
    all inputs (full-pool). Pseudo-pooling's screen population is per-sample
    (priors change the partition, not which pairs are screened), so model it
    with `--per-sample`.

---

### Modes and outputs

#### 1. All-pairs mode (default)

For sampled unique-sequence pairs, emits the k-mer distance alongside the true
alignment divergence. CSV columns:

| Column | Meaning |
|---|---|
| `sample` | Population label (`pool`, or the sample name under `--per-sample`). |
| `kdist` | k-mer screen distance (see formula below). |
| `edits` | Substitution + indel columns in the aligned core. |
| `core_len` | Aligned-core length (terminal overhang trimmed). |
| `pct_div` | `100 · edits / core_len` — true percent divergence. |
| `band_req` | Minimum diagonal band that reproduces this alignment (see [band size](#band-size)). |
| `screened_in` | `1` if `kdist < cutoff` (DADA2 would align this pair). |
| `ab_i`, `ab_j` | The two sequence abundances. |

The k-mer distance itself (the ESPRIT metric DADA2 ports) is:

$$
\text{kdist} = 1 - \frac{\sum_i \min(c^{1}_{i},\, c^{2}_{i})}{\min(L_1, L_2) - k + 1}
$$

- $c^{1}_{i}, c^{2}_{i}$ — the **count** (within-sequence multiplicity) of k-mer
  $i$ in sequence 1 and sequence 2. The metric is **multiplicity-aware**, not
  presence/absence: the numerator is a multiset intersection, so a k-mer
  occurring 3× in one sequence and 2× in the other contributes
  $\min(3, 2) = 2$ shared occurrences.
- **numerator** — total shared k-mer occurrences between the two sequences.
- **denominator** — total k-mer positions in the shorter sequence,
  $\min(L_1, L_2) - k + 1$.

!!! note "Two kinds of "abundance""

    The counts $c^{1}_{i}/c^{2}_{i}$ are **within-sequence k-mer
    multiplicities** — a property of the two sequences' composition only. They
    are unrelated to the sequences' read abundances (the `ab_i`/`ab_j` columns),
    which do not enter the screen distance. (The `kmer8` storage saturates a
    per-k-mer count at 255, which no realistic amplicon reaches.)

#### 2. Abundance-aware mode (`--nearest-parent`)

For each unique, links it to its nearest **more-abundant** neighbour — its
candidate error-copy "parent", mirroring DADA2's greedy center-based comparison
— and aligns that one pair. The distribution of parent-link distances is the
empirical **error-copy distance ceiling**; `cutoff − ceiling` is the screen's
**headroom**. CSV columns:

| Column | Meaning |
|---|---|
| `sample` | Population label. |
| `ab` | Abundance of the (child) unique. |
| `parent_ab` | Abundance of its nearest more-abundant neighbour. |
| `ab_ratio` | `parent_ab / ab` (larger ⇒ more plausibly an error copy). |
| `kdist`, `edits`, `core_len`, `pct_div`, `band_req`, `screened_in` | As above, for the child↔parent link. |

This mode replaces the O(n²) *alignments* of all-pairs mode with only O(n)
alignments — one per unique — but it still does O(n²) *cheap* k-mer comparisons
to find each parent, and (unlike all-pairs mode) it **ignores `--max-pairs`**:
every unique is scanned against its entire more-abundant prefix, uncapped.

!!! warning "Run `--nearest-parent` with `--per-sample` (or `--from-dada-pooled` for pooled)"

    Because the scan is uncapped, feeding it a **pooled raw-derep union** is a
    trap: `n` is the sum over all samples (e.g. ~750k uniques across 384 MiSeq
    samples), so the O(n²) k-mer scan is enormous, and the "nearest more-abundant
    parent" of a unique may live in a **different sample** — a cross-sample link
    that is not a real error copy. Always pair `--nearest-parent` with
    `--per-sample`, where `n` is per-sample small and every parent link is a
    genuine within-sample error-copy candidate. For a *pooled* regime, don't use
    the raw-derep union at all — use [`--from-dada-pooled`](#4-pooled-post-inference-mode-from-dada-pooled),
    which scores the merged pool once with pooled abundances. `--max-pairs` does
    **nothing** here (passing it alongside `--nearest-parent` is rejected); to
    bound the scan on a large population, cap it with `--max-uniques` instead.

```bash
# Abundance-aware, per sample (the correct regime for --nearest-parent)
dada2-rs kdist-calibrate derep/*.derep.json.gz \
    --k 5 --nearest-parent --per-sample --threads 24 -o kdist.abundance.csv
```

#### 3. Post-inference mode (`--from-dada`)

The two modes above operate on **derep** inputs — the screen's view, *before*
denoising. This mode operates on `dada` **output**, so every comparison is
labelled by *what inference actually decided*. Each input unique gets one of
three fates, and is aligned against the relevant cluster center:

| `class` | Compared against | What it is |
|---|---|---|
| `member` | its own cluster center | a real error copy denoising **corrected** (the within-cluster cloud). |
| `failed` | its **nearest** center | a unique the abundance test **shed** (`map == null`) but did not assign. |
| `center_pair` | another surviving center | two ASVs that both **survived** — the inter-ASV resolution floor. |

Because labels come from dada's actual abundance-p-value partition (not the
nearest-more-abundant *proxy* of mode 2), this is the ground-truth version of
the headroom question — and the `failed` class is the population mode 2 can't
see at all.

Invocation pairs each `dada` output JSON with its derep input (located in
`--derep-dir` by sample name, so indices line up with dada's `map`):

```bash
dada2-rs kdist-calibrate --from-dada \
    dada_out/sampleA.json [dada_out/sampleB.json ...] \
    --derep-dir derep/ \
    --k 5 --threads 8 --verbose -o post.csv
```

CSV columns:

| Column | Meaning |
|---|---|
| `sample` | Sample name (from the dada output). |
| `class` | `member` / `failed` / `center_pair` (above). |
| `cluster` | Cluster id of the partner center. |
| `ab` | Abundance of the query unique (or center *a* for `center_pair`). |
| `center_ab` | Abundance of the partner center. |
| `ab_ratio` | `center_ab / ab`. |
| `birth_type` | How the partner ASV was born: `Abundance`, `Prior` (pseudo-pool prior), `Initial`, or `Singleton`. |
| `birth_pval` | The abundance p-value at that birth — small ⇒ a confident split; near `OMEGA_A` ⇒ a **borderline** ASV. |
| `kdist`, `edits`, `core_len`, `pct_div`, `band_req`, `screened_in` | As above, for the query↔partner alignment. |

**Tracing priors / pseudo-pooling.** Run `dada-pseudo`, then filter the table on
`birth_type == Prior`: those ASVs exist *only* because a prior from another
sample rescued them past `OMEGA_P`. Their `center_pair` rows show how close each
sits to the nearest abundance-born survivor — small divergence there means the
prior recovered a real low-abundance variant; large divergence is worth a closer
look. `birth_pval` lets you sort every ASV by how borderline its split was,
independent of the prior question.

#### 4. Pooled post-inference mode (`--from-dada-pooled`)

`--from-dada` runs on the **per-sample** `dada` outputs. For a `dada-pooled` run
that is subtly wrong for a *pool-level* question: pooled denoising decides every
unique's fate **once**, on the merged unique table, and then writes each
per-sample JSON as a *projection* of that single global partition. Feeding those
per-sample files back to `--from-dada` re-fragments the pool — a sequence shared
by *N* samples is loaded *N* times (once per sample's derep, at that sample's
local read count), so it contributes *N* CSV rows and has its `failed` singleton
/ multi-read split re-derived from each local count instead of its pooled
abundance. In a two-sample run, summing the per-sample populations gives
1805 unique-rows; the merged table has only 1730 — the 75 difference is exactly
the sequences present in both samples, double-counted.

To assess the pool as it was actually denoised, ask `dada-pooled` for a
self-contained record with `--pooled-record <path>`. It carries the merged
unique table — pooled abundances, the global map, and the global ASV list — in
one file. It is **off by default**, and you give it an explicit path (gzip
follows a `.gz` extension); keep that path **outside** `--output-dir` so it does
not join the per-sample `*.json.gz` glob that downstream sequence-table /
aggregation steps rely on:

```bash
dada2-rs dada-pooled sampleA.derep.json sampleB.derep.json ... \
    --error-model err.json --output-dir dada_out/ --gzip \
    --pooled-record kdist/pooled.json.gz
```

```
dada_out/                 kdist/
├── sampleA.json.gz       └── pooled.json.gz   # the merged unique table,
└── sampleB.json.gz                            # kept clear of dada output
```

`--from-dada-pooled` reads that record directly — no `--derep-dir`, because the
merged uniques are carried inline — and screens the whole run as **one**
population (`sample = __pooled__`) with pooled abundances and global fate:

```bash
dada2-rs kdist-calibrate --from-dada-pooled \
    kdist/pooled.json.gz \
    --k 7 --threads 8 --verbose -o post.pooled.csv
```

The CSV columns are identical to `--from-dada` (§3); only the population differs
(one deduplicated merged table vs. one block per sample). `member` / `failed` /
`center_pair` mean the same thing, and the `failed` singleton split now reflects
each unique's **pooled** read count. Use `--from-dada` when you want the
per-sample view (e.g. which samples a failure appears in); use
`--from-dada-pooled` when you want the pool's true screen behaviour without
double-counting shared sequences.

> **Note.** This is a `dada-pooled` concept. `dada-pseudo`'s screen population is
> genuinely per-sample (priors reshape each sample's partition), so it has no
> `--pooled-record` — use `--from-dada` there and filter on `birth_type == Prior`
> (§3) to trace prior-born ASVs.

#### `--verbose` summaries (stderr)

`--verbose` adds per-population summary lines that are usually what you want
before touching the CSV:

**All-pairs mode:**

```
[kdist] pool : 449 uniques, 100576 pairs -> 100576 computed (k=5, band=-1, 4 threads)
[kdist] 100576 pairs: screened-in (kdist<0.42) 81470 (81.0%); of those 44555 are >5% divergent (leakage)
[kdist] all pairs band-fit (100576, max_req 3): ≤2:99.9% ≤4:100.0% ≤8:100.0% ≤16:100.0% ...
[kdist] screened-in band-fit (81470, max_req 2): ≤2:100.0% ...
```

- **screened-in** — fraction of pairs the screen would align.
- **leakage** — of those, the fraction too divergent (`> --leak-pct`, default
  5%) to be an error copy = wasted alignments.
- **band-fit** — for candidate bands `[2,4,8,16,32,64,128]`, the fraction of
  alignments whose true path fits (i.e. a banded aligner at that size would
  compute correctly), plus the maximum band required.

**Abundance-aware mode:**

```
[kdist] pool : 448 children | nearest-parent kdist median 0.021 p90 0.064 | 445 (99.3%) within cutoff 0.42 | clear-error-copy ceiling 0.127 -> headroom 0.293
[kdist] pool : clear-error-copy band-fit (435, max_req 1): ≤2:100.0% ...
```

- **ceiling / headroom** — the max k-mer distance among clear error-copy links
  (≤3% divergent), and how far that sits below the cutoff.
- **clear-error-copy band-fit** — the band-fit curve restricted to real error
  copies (the safety-relevant question for `BAND_SIZE`).

**Post-inference mode:**

```
[kdist] sam1F : 896 uniques (9 centers, 828 members, 59 failed), 9 ASVs, 923 jobs (k=5, band=-1, 4 threads)
[kdist] sam1F : 59 failed | singletons 59 (14 within cutoff) | multi-read 0 (0 within cutoff) — failed singletons are the --detect-singletons tradeoff, not distance
[kdist] sam1F : 2/9 ASVs born from priors (pseudo); filter the table on class=center_pair,birth_type=Prior to see their nearest survivor
```

- the fate breakdown (centers / members / failed) per sample, plus the job
  count actually aligned.
- the failed class split by abundance. A unique that fails the abundance test
  for being a **singleton** (the default `≥2 reads` rule, toggled by
  [`--detect-singletons`](parameters.md)) is a different thing from one that is
  genuinely distant from every center — so failed singletons are reported
  separately, with how many sit *within* the screen cutoff (near a center, i.e.
  plausible error copies / real low-abundance variants that just lacked a second
  read) vs beyond it (the distant tail).
- a prior line appears only when some ASV was born from a pseudo-pool prior.

**Pooled post-inference mode (`--from-dada-pooled`):** the same lines, but one
`__pooled__` block over the merged unique table — the fate counts and the
singleton split are pool-wide (pooled abundances), not per-sample:

```
[kdist] __pooled__ : 1730 uniques (11 centers, 1601 members, 118 failed), 11 ASVs, 1774 jobs (k=7, band=-1, 8 threads)
[kdist] __pooled__ : 118 failed | singletons 118 (30 within cutoff) | multi-read 0 (0 within cutoff) — failed singletons are the --detect-singletons tradeoff, not distance
```

!!! note "`failed` ≠ distant noise"

    Most `failed` uniques are typically **singletons**: under the default a
    singleton cannot seed a new ASV regardless of distance, so it lands in
    `failed` for the read-count tradeoff, not because the screen judged it far
    from everything. Use the singleton split (and re-running `dada` with
    `--detect-singletons`) to tell the two apart before reading anything into the
    failed-class divergence.

---

### Processing the CSV

The CSV is deliberately raw, one row per pair, so any tabular tool works. A
common first cut — the k-mer-distance ↔ divergence calibration curve — bins by
`kdist` and reports the median divergence:

```python
import pandas as pd
df = pd.read_csv("kdist.csv")
bins = [0, .1, .2, .3, .4, .42, .44, .5, .6, .8, 1.01]
df["bin"] = pd.cut(df.kdist, bins)
print(df.groupby("bin", observed=True).pct_div.median())

# What divergence does the cutoff correspond to here?
near = df[(df.kdist >= 0.41) & (df.kdist < 0.43)]
print("kdist≈0.42 ->", near.pct_div.median(), "% divergence")

# Leakage: screened-in but clearly not an error copy
si = df[df.screened_in == 1]
print("leakage:", (si.pct_div > 5).mean())
```

For `--nearest-parent` output, the headroom and band questions fall out
directly:

```python
np_df = pd.read_csv("kdist_np.csv")
ec = np_df[np_df.pct_div <= 3]            # clear error copies
print("error-copy kdist ceiling:", ec.kdist.max())
print("band needed for error copies:", ec.band_req.max())
```

---

### Preliminary outcomes

!!! danger "Preliminary — single-sample illustrations"

    The single-sample numbers in this section come from **one Illumina sample**
    (449 uniques) and **one PacBio sample** (259 uniques). They illustrate the
    *kind* of result the tool produces; they are **not** a basis for retuning any
    default. The [384-sample MiSeq run](#at-scale-a-384-sample-miseq-run) below is
    the first at-scale check — it *confirms* the single-sample trends rather than
    overturning them, but is still one platform / amplicon. See [caveats](#caveats).

#### The screen cutoff (`KDIST_CUTOFF = 0.42`)

On an Illumina V4 sample (sam1F, 240 bp, k=5):

| k-mer distance bin | median divergence |
|---|---|
| 0.00–0.10 | 1.2% |
| 0.30–0.40 | 10.0% |
| **0.40–0.42** | **14.2%** |

`kdist = 0.42` corresponds to **~14.6%** divergence in this case — *not* the 
nominal 10% (which sits at kdist ≈ 0.29). The cutoff is safe (every ≤3%-divergent pair
is screened in) but **measurably looser** than its documented calibration, and
~55% of screened-in pairs are too divergent to be error copies (pure leakage).

#### Screen saturation on long reads

The k-mer distance is `1 − shared/(L−k+1)`. When sequence length `L` ≫ `4ᵏ`,
every sequence contains nearly the whole k-mer vocabulary, so even very
divergent pairs share most k-mers and the distance **saturates** below the
cutoff:

| PacBio samPB (1464 bp) | max kdist reached | screened-in | kdist=0.42 means |
|---|---|---|---|
| **k = 5** | 0.339 (never hits 0.42) | **100%** (blind) | unreachable |
| **k = 7** | 0.688 | 43% (prunes 57%) | **~11% divergence** |

At the stock k=5, the screen on full-length 16S prunes *nothing* in this case — every pair is
aligned (correctness is unaffected; only compute is wasted). At k=7
(`4⁷ = 16384 ≫ 1460`) the screen de-saturates **and** the 0.42 cutoff lands back
near its intended ~10%.

!!! note "k is a `dada2-rs` setting"

    Tunable `k` is a `dada2-rs` feature; upstream R DADA2 hard-codes `k = 5`.
    These measurements are the mechanistic basis for our PacBio `k = 7`
    recommendation.

#### Screen headroom (abundance-aware)

| sample (k) | error-copy kdist ceiling | headroom below 0.42 |
|---|---|---|
| Illumina sam1F (k=5) | 0.127 | **0.293** |
| PacBio samPB (k=7) | 0.111 | 0.309 |

Real error copies sit far below the cutoff (median parent-link kdist ≈ 0.02 on
Illumina). On these samples the cutoff could be roughly **3× tighter** and still
capture every clear error copy — though that figure is a per-sample *lower
bound*, not a safe global value.

#### Band size

`band_req` is the minimum band that reproduces a pair's true alignment:

| population | max band needed | covered by band 8 | covered by band 16 |
|---|---|---|---|
| Illumina, all pairs | **3** | 100% | 100% |
| Illumina, error copies | **1** | 100% | 100% |
| PacBio (k=7), error copies | **10** | 98.8% | 100% |

The default `BAND_SIZE = 16` is **over-provisioned for Illumina** (error copies
need ≤1) and **appropriately sized for PacBio** (CCS homopolymer indels push
band_req to 10; band 8 would miss ~1% of real error copies). Since DP cost is
O(L·band), a smaller short-read band is a direct speed-up. Like the cutoff, 16
looks like a single worst-case constant applied uniformly.

#### At scale: a 384-sample MiSeq run

The first multi-sample check — a 384-sample MiSeq 16S run (2×250, `k = 5`),
scored independently for R1 and R2. The all-vs-all geometry used `--max-pairs
400000` over the ~753k-unique pool; abundance mode used `--per-sample`; the
pooled partition came from `dada-pooled --from-dada-pooled`. Every single-sample
trend above reappears — and holds across **both** reads.

**Cutoff (`kdist = 0.42`) is looser than its "~10%" label.**

| read | uniques | kdist 0.42 → divergence | 10% divergence → kdist |
|---|---|---|---|
| **R1** | 753,645 | **14.9%** | 0.309 |
| **R2** | 752,747 | **13.1%** | 0.327 |

Same direction and magnitude as the single Illumina sample (~14.6%). The nominal
10% actually sits at kdist ≈ 0.31–0.33. R2's distance saturates slightly faster
per unit divergence (noisier tail), but the conclusion is identical for both reads.

**The cutoff is very safe — real error copies sit far below it** (abundance mode,
`--per-sample`):

| read | nearest-parent kdist (median / p90) | within cutoff 0.42 | clear error copies missed by screen |
|---|---|---|---|
| **R1** | 0.021 / 0.123 | 99.2% | 1 / 538,762 (**0.000%**) |
| **R2** | 0.032 / 0.147 | 99.3% | 4 / 408,977 (**0.001%**) |

The handful of "missed" clear error copies are `core_len ≤ 2` degenerate
alignments (the `core == 0 → pct_div = 0` fallback), not real full-length error
copies. In practice the screen misses **nothing**, confirming ~0.28 of headroom —
0.42 could be tightened substantially before touching a genuine error copy.

**Band 16 is over-provisioned for MiSeq.** Across 400k random pairs, `band_req`
median = 1 and p99 = 3–4; **band ≤ 4 covers 100%** of screened-in pairs and all
clear error copies (the max_req 158–240 outliers are distant junk pairs that
never survive inference). Consistent with the single Illumina sample (error
copies needed ≤ 1).

**The screen causes no denoising failures.** In the `--from-dada-pooled`
partition, every *multi-read* failed unique is *within* cutoff (1000/1000 R1,
835/835 R2) — those failures are the pooled abundance p-value, not distance.
Failed singletons are the `--detect-singletons` tradeoff. The screen is not
responsible for any shed sequence.

This is a strong at-scale confirmation on **short-read MiSeq 16S**. Long reads
behave differently — the PacBio run below is the complementary check.

#### At scale: a 74-sample PacBio HiFi run (`k = 7`)

A 74-sample PacBio HiFi full-length 16S run (~1.5 kb, ~857k uniques, `k = 7`).
This is the long-read counterpart to the MiSeq set, and it validates the two
things that are *specific* to long reads: that `k = 7` de-saturates the screen,
and that the band must be larger.

**`k = 7` de-saturates the screen and lands the cutoff near ~10%.** Where the
single-sample PacBio at `k = 5` never exceeded kdist 0.339 (screen blind, prunes
nothing), at `k = 7` the pool reaches **kdist 0.955** and the screen prunes
**85.6%** of pairs (14.4% screened-in). The cutoff `0.42` corresponds to **12.5%**
divergence (10% sits at kdist 0.374) — the closest to its nominal label of any
dataset here, and only 60% of screened-in pairs are >5%-divergent (vs 89% on
MiSeq): at `k = 7` the screen is both *functional* and *less leaky* on long reads.

**The cutoff is safe with even more headroom than MiSeq.** Real error copies sit
extremely close to their parent — nearest-parent kdist **median 0.005**, 99.6%
within cutoff, and **0.000%** of clear error copies (with a non-degenerate core)
are screened out. Per-sample clear-error-copy ceilings run ~0.10–0.16, so ~0.28
of headroom, matching MiSeq.

**Band 16 is appropriately sized here — not over-provisioned.** This is the sharp
contrast with MiSeq — but reading it correctly matters. Looking at the *real*
inference alignments (member→center pairs from `--from-dada-pooled`, 528k of
them), genuine error copies (≤3% divergence) need `band_req` median 1, p99 **7**,
and **band ≤ 8 covers 99.5%** of them. The long tail (`band_req` into the
hundreds) is **not** homopolymer indels — HiFi consensus reads are not
homopolymer-error-prone (unlike CLR / 454 / Nanopore). It is dominated by:

- **absorbed noise** (>3% divergence, ~0.3% of members): off-target / chimeric
  **singletons** parked in the nearest cluster because they are not abundant
  enough to split off — median ~23% divergence, needing bands of 500–1600;
- **truncation / offset artifacts**: partial-length or off-target reads that are
  *identical over their overlap* but shifted by hundreds of bp (`edits ≈ 0`,
  short `core_len`), so the ends-free alignment carries a large terminal gap.

Crucially, these tail cases need `band_req` of 179–1676 — which the default `16`
(or `32` for HiFi) **already does not reach**, so they are aligned sub-optimally
under any practical band regardless. They therefore do **not** constrain
`BAND_SIZE`, and they are not error copies of a real center. (The `--nearest-parent`
proxy inflates this tail further because it pairs singleton↔singleton, a
comparison that never occurs in real center-based correction.) So for the
*alignment-reach* question, genuine HiFi error copies need ≈ the same small band
as Illumina (≤ 8).

!!! warning "`band_req` is necessary but NOT sufficient — the end-to-end A/B overrules it"

    An earlier version of this page concluded from the above that `BAND_SIZE`
    could be lowered on HiFi too. **An end-to-end band A/B refutes that.**
    Sweeping `--band` through both error learning and `dada-pooled` (dev
    `run_band_sweep.sh`) and diffing the ASV set:

    - **MiSeq (384-sample, k=5):** band 16→8 preserves the ASV set on both R1/R2
      (≤ 0.0013% read drift); band 4 starts to break (loses a borderline ASV on
      R2). Band 8 is a safe floor.
    - **PacBio HiFi (74-sample, k=7):** band 32→16 **already changes the ASV
      catalogue** — −14/+7 ASVs, 0.02% read drift, and it worsens at band 8
      (−9/+11, 0.06%). The lost ASVs are `Abundance`-born, often strongly
      significant, and merge into a **Hamming-1 neighbour** already in the set.

    Why the divergence, when HiFi error copies need only band ≤ 8? Because the
    band perturbs two things: alignment reach (mechanism 1, weak here) **and the
    learned error model** (mechanism 2). On 1.5 kb reads the error-model
    perturbation is ~10–20× larger than on MiSeq (`err_out` max Δ ~2e-3 vs
    ~1e-4), and that shift flips the abundance test for close (Hamming-1) ASV
    *pairs*, merging variants that band 32 resolves. So band 32 earns its keep on
    HiFi not through alignment reach but by keeping the error model stable enough
    to separate near-identical variants. **The platform-aware default (16
    Illumina / 32 HiFi) is correct**; `band_req` alone understates the impact.

**The screen causes no denoising failures.** In the `--from-dada-pooled`
partition, all 16,235 failed uniques are *within* cutoff (15,955 singletons +
280 multi-read) — abundance-driven, not the screen.

#### End-to-end A/B: the cutoff, and decoupling learning from inference

The same end-to-end harness sweeps the **k-mer cutoff** (`dev/run_cutoff_sweep.sh`,
varying `--kdist-cutoff` in both learning and inference; `dev/compare_bands.py`
diffs the pooled ASV set). `KDIST_CUTOFF = 0.42` is **well-placed** — tightening it
diverges from the reference, monotonically:

| tighten to | MiSeq R1 (add/rem) | PacBio HiFi (add/rem) |
|---|---|---|
| **0.30** | +5 / −12 | +5 / −5 |
| **0.20** | +62 / −62 | +38 / −21 |

!!! warning "`n_asv` is a trap — diff the ASV *set*, not the count"

    At MiSeq 0.20 the ASV **count** is unchanged (2514→2514) yet 62 ASVs are added
    and 62 removed — 2.5% of the catalogue turns over. Always compare set membership
    (added/removed), never the count.

**Mechanism — the cutoff acts through the error model, not by dropping error
copies.** The transition tally is built by re-aligning every clustered read to its
center with the screen **disabled**, so a tighter cutoff never removes a pair from
the tally directly. Instead it changes the **partition**: a divergent error copy
screened out during clustering can't reach its center, so it splits off (or fails)
and, in the screen-off tally, contributes zero substitutions instead of its real
ones. That biases the learned rates down in the tail, flipping borderline abundance
(`OMEGA_A`) calls — even high-abundance Hamming-1 neighbours. The cutoff perturbs
the error model **~100× more than the band** on MiSeq (`err_out` Δ ~3e-3 at 0.30 vs
~1e-4). More `nbases` does **not** fix this: the cutoff gap is a stable, sample-size
independent bias (~5.5e-4 at both 1e8 and 1e9), and the model is still under-converged
at 1e8 (both cutoffs move ~1.3e-3 to 1e9, in parallel — so `nbases` is itself a
*larger* error-model lever than the cutoff, and must be held fixed for any comparison).

**Decoupling: learn loose, infer tight.** Because the damage is in the learned model,
learning at 0.42 (stable) and tightening only the *inference* screen (`LEARN_CUTOFF=0.42`)
removes it. This cleanly separates the two mechanisms:

| | MiSeq R1 0.20 | PacBio 0.20 |
|---|---|---|
| joint (learn+infer) | +62 / −62 | +38 / −21 |
| **decoupled (learn @0.42)** | **+51 / −13** | **+8 / −7** |

Decoupling collapses the **removals** (lost ASVs — the *dangerous*, invisible failure)
on both platforms. What remains is the screen's intrinsic mis-fragmentation
(**additions**), whose size is set by `k`: large at k=5 (MiSeq error copies sit near
the cutoff, +51 persists), tiny at k=7 (HiFi error copies sit far below it, additions
mostly vanish too, leaving +8). So loose-learn/tight-infer converts bidirectional churn
into benign, detectable over-splitting, and buys real headroom — safe to **~0.30 on
MiSeq**, **~0.20 on PacBio**.

!!! note "Two platforms, two levers — the unifying picture"

    Every ASV fluctuation traces to the **error model**: a parameter moves the ASV
    set only insofar as it perturbs the learned rates (removed by decoupling) or lets
    the inference screen mis-fragment real error copies (residual, `k`-set). The two
    levers then diverge *oppositely* across platforms, because they are governed by
    different things:

    | | Band (tracks read length) | Cutoff (tracks `k` / error-copy placement) |
    |---|---|---|
    | **MiSeq** (k=5) | tolerant — 8 safe | strict — 0.30 already perturbs |
    | **PacBio** (k=7) | strict — needs 32 | tolerant — 0.30 nearly free |

    So `BAND_SIZE = 16/32` and `KDIST_CUTOFF = 0.42` are all **well-placed defaults**;
    nothing should change globally. If tightening for speed is wanted, **decouple**
    (loose-learn, tight-infer) rather than tighten jointly. Still 16S bacterial
    amplicon on two chemistries; newer Illumina (i100, NovaSeq, binned qualities)
    remain to be tested and may move the MiSeq boundaries.

---

#### Caveats!

!!! danger "Read before using these numbers"

    - **Sample sizes and marker coverage.** The single-sample outcomes are from
      one Illumina and one PacBio sample (hundreds of uniques each); the at-scale
      confirmation spans a 384-sample **MiSeq 16S** run and a 74-sample **PacBio
      HiFi 16S** run. All four point the same way, but every dataset here is 16S
      bacterial amplicon — retuning `KDIST_CUTOFF` or `BAND_SIZE` still needs
      validation across other markers (ITS, 18S), organisms, and chemistries
      before any global default change.
    - **Per-sample lower bound.** The headroom and band-fit ceilings are the
      maximum over a *single* sample's error copies. Deeper or more diverse
      samples can push real error copies further out, so the measured slack is a
      lower bound on safe tightening, not a target.
    - **Abundance dependence.** The distance at which a real error copy can
      appear scales with the abundance of its parent and sequencing depth; the
      `--nearest-parent` proxy does not run the full abundance p-value, so it
      approximates rather than reproduces DADA2's actual linkage decision.
      `--from-dada` removes this caveat — its labels *are* dada's decision — but
      then sees only the comparisons inference reached (it cannot show pairs the
      screen wrongly merged, since those never became two ASVs).
    - **Long-read saturation confounds k=5.** PacBio k=5 distances are
      compressed by saturation; use k=7 figures for long-read interpretation.
    - **Unbanded by design.** The tool aligns unbanded (`--band -1`) so distant
      pairs report true divergence; this is why it is slow on long reads, and
      why `band_req` is meaningful (it is derived from the *true* path).
    - **Subsampling.** `--max-pairs` / `--max-uniques` random-subsample to bound
      the O(n²) cost; results are statistical, and pooled inputs in particular
      should be run with a cap.

---

## `screen_bandwidth`: isolating the k-mer screen

The `[dada] compare split` line in a `--verbose` run reports what the k-mer
screen costs per comparison, but not *why* it costs that. Across pools that
number varies far more than the work does:

| Pool | Uniques | `k` | Bytes/vector | `kmer screen` |
|---|---|---|---|---|
| NovaSeq soil 16S | 1,225,523 | 5 | 1024 | **495 ns/comp** |
| NovaSeq ITS2 | 825,214 | 5 | 1024 | 1890 ns/comp |
| MiSeq 16S | 272,574 | 5 | 1024 | 1091 ns/comp |

The screen is [`kmer_dist8`](https://github.com/HPCBio/dada2-rs/blob/main/src/kmers.rs):
a min-reduce over a **dense `4^k`-byte vector**, so its cost depends on `k` and
nothing else — not on sequence length, not on how many pairs it lets through.
All three rows above run the identical kernel over the identical number of
bytes, and differ 3.8×. That difference is in the memory system, and a
whole-run A/B cannot see inside it.

`screen_bandwidth` is a standalone benchmark that streams synthetic k-mer
vectors through the real kernel, so the memory behaviour can be varied one axis
at a time without touching a real dataset.

!!! note "Not a subcommand"

    This is a Cargo example, not part of the CLI:

    ```bash
    cargo build --release --example screen_bandwidth
    ./target/release/examples/screen_bandwidth --help
    ```

### Invocation

```bash
# Sweep pool size against thread count
numactl --interleave=all ./target/release/examples/screen_bandwidth \
    --raws 272574,825214,1225523 --threads 1,8,24,48,64 --rounds 20

# Does holding a large allocation alongside the screen change its rate?
for m in none resident churn; do
    numactl --interleave=all ./target/release/examples/screen_bandwidth \
        --raws 1225523 --threads 64 --rounds 20 --carry-mode $m
done
```

`numactl --interleave=all` is not optional on a multi-socket node — see
[Measuring on a NUMA node](findings/measuring-on-numa.md).

### What it reproduces

The benchmark is built to mirror the access pattern of `b_compare_parallel`'s
parallel map, because that pattern *is* the thing being measured:

| Aspect | How it is matched |
|---|---|
| Kernel | Calls the real `KmerScreen::dist8` — not a reimplementation |
| Allocation | One heap block per screen, as `Raw::kmer8` has |
| Heap spacing | `--pad` interleaves a filler per raw, so screens sit at the ~1854 B stride that `seq`/`qual`/`kord` impose in a run |
| Fill | `--distinct` defaults to the observed ~198 of 1024 buckets, keeping the kernel off its saturation branch |
| Task grain | Pinned to `par_max_len`'s default of 32 |
| Interleaved work | `--align-frac` / `--align-ns` burn cycles on the fraction of pairs that pass the screen, defaulting to the soil 16S values (4.5% × 16.4 µs) |
| Screen timing | Per-item clock reads summed across threads — the same instrumentation `AlignBuffers::measuring` uses |

That last pair matters more than it looks. See
[Interpreting the output](#interpreting-the-output) below.

### Output

TSV on stdout, configuration echoed to stderr:

```
[screen] k=5 len=250 distinct=198/1024 buckets, 1024 B/vector, 5 rounds
[screen] heap stride: 1854 B per raw (1024 B screen + 830 B interleaved filler)
[screen] carry mode: none
[screen] interleaved align work: 4.5% of comparisons (every 22) x 16400 ns

raws    threads MB_resident comps   wall_s  ns_total ns_screen GB_per_s GB_per_s_per_thread
272574  1       266     1362870     1.068   783.3    44.3      23.12    23.120
272574  4       266     1362870     0.239   701.3    39.6      103.36   25.839
272574  8       266     1362870     0.126   737.4    49.8      164.58   20.573
```

!!! note "That example is from a laptop, and is shown for *shape* only"

    Per-thread rate is flat and aggregate throughput still climbing at 8
    threads — an unsaturated machine. The figures to interpret come from the
    target node across the full thread ladder; an 8-core reading cannot show
    where saturation sets in.

| Column | Meaning |
|---|---|
| `MB_resident` | Total k-mer vector footprint (`raws × 4^k`) |
| `wall_s` | Measured wall time, summed over `--rounds` |
| `ns_total` | Whole loop (screen + interleaved alignment), scaled by thread count |
| `ns_screen` | **Summed worker-busy time in the screen ÷ comparisons** — the run log's own definition, so compare it directly against `kmer screen` |
| `GB_per_s` | Aggregate across threads, over screen time only |
| `GB_per_s_per_thread` | The same divided by `--threads`; this is the number that shows saturation |

### Interpreting the output

**Compare `ns_screen`, not `ns_total`.** `ns_total` includes the interleaved
alignment stand-in and will sit near 800 ns/comp at the defaults regardless of
what the screen is doing. Only `ns_screen` is comparable to a run log.

**Read the thread ladder, not any single row.** The diagnostic value is in how
the rate changes from 1 thread to 64, because that separates three mechanisms
which look identical at a single thread count:

| Pattern across the ladder | What it means |
|---|---|
| Flat `GB_per_s_per_thread` | Screen is execution-bound; the kernel is the cost, and a cheaper kernel or a smaller `k` is the lever |
| Per-thread rate falls, aggregate `GB_per_s` still climbing | Approaching memory-bandwidth saturation — normal, and the point at which adding threads stops paying |
| Aggregate `GB_per_s` *falls* as threads rise | Past saturation into contention; more threads are actively harmful for this pool |

**A difference that only appears at high thread counts is a scaling property,
not a data property.** If pools of different size give the same `ns_screen` at
one thread and diverge at 64, nothing about the sequences explains it — rule out
the data and look at concurrency.

**`--carry-mode` isolates allocation lifetime**, not allocation size. All three
modes touch the same bytes with the same coverage; they differ only in whether
the allocation is held across rounds (`resident`) or allocated and freed each
round (`churn`). A difference between them points at allocator or page
behaviour rather than at the screen.

!!! warning "Absolute rates need a reproduction check before you trust them"

    Confirm the benchmark lands near the run log's `kmer screen` figure for a
    pool you have already measured *before* drawing conclusions from a
    configuration you have not. This benchmark's first version overstated
    contention roughly 3× — it streamed vectors back to back with no work
    between them, while the real map spends ~740 ns/comp in the aligner, and
    that compute spaces out the memory requests. It reproduced the correct
    *ordering* across pools while being wrong about every magnitude, which is
    exactly the failure mode a reproduction check catches and a plausible-looking
    table does not.

!!! danger "`--align-frac` is confounded — do not read a difference between two align fractions as a memory-system result"

    The interleaved alignment work changes the measured screen cost through a
    second channel that has nothing to do with contention. Measured on the
    target node at **one thread**, where contention is impossible:

    | `--align-frac` | `ns_screen` @ 1 thread |
    |---|---|
    | 0.008 | 418.9 |
    | 0.045 | 517.5 |
    | 0.250 | 675.3 |

    Pool size does not explain this: at a fixed fraction the 1-thread rate is
    flat across a 4.5× range in working set (512.9 / 521.0 / 518.7). The likely
    mechanism is prefetch disruption — a multi-microsecond dependent chain every
    few iterations breaks the sequential stream — but the timing data alone does
    not establish that.

    Two consequences. Comparisons **across different `--align-frac` values are
    not valid**; hold it fixed and vary something else. And because real pools
    differ up to 30× in screen pass rate (25% MiSeq, 4.5% soil 16S, 0.8% ITS2),
    the same effect is present in the run log's own `kmer screen` figures — so
    cross-pool comparisons of that number are confounded by pass rate too, and
    the apparent spread between pools overstates the real one.

!!! note "Where the alignment stand-in stops being faithful"

    `--align-ns` burns a dependent floating-point chain: it occupies the core
    without issuing loads. The real DP kernel is execution-bound up to ~48
    threads but bandwidth-bound above that
    ([screen vs align](findings/compare-screen-vs-align.md)), so past 48 threads
    the stand-in understates the aligner's memory contribution. If a
    reproduction is good at 24 threads and degrades at 64, suspect the stand-in
    before concluding anything about the screen.

!!! warning "What this benchmark has not been able to do"

    It reproduces the *ordering* production shows across pool sizes but not the
    magnitudes, and it has never reproduced ITS2's position (production's
    slowest pool, the benchmark's middle one). Two successive corrections —
    adding interleaved alignment work, then matching each pool's real pass rate
    — improved neither. Treat it as a tool for varying one memory-system axis
    under controlled conditions, not as a predictor of what a real pool will do.

### Caveats

- **Synthetic vectors.** k-mer counts are drawn to match observed *fill*
  statistics, not real sequence composition. This is sound because `dist8`'s
  cost is independent of the values it reduces — but any future screen that
  branches on content would break that assumption.
- **One centre.** The benchmark compares every vector against a single fixed
  centre, as one `b_compare` call does. It does not model the full bud loop, so
  it says nothing about how the screen's cost accumulates over a run.
- **No greedy skipping.** Every comparison reaches the screen. In a real run,
  greedy mode skips a workload-dependent fraction outright.

---

## `--verbose` progress lines: the shape of a run, not just its mean

Every other figure `run_dada` reports is a **total**, summed over the whole bud
loop and printed once at the end. That is fine for comparing two runs and
useless for understanding one, because it hides any change in the phase mix over
the run.

The gap showed up as an observation nothing in the output could confirm or
refute: OS-level core usage on a pooled run is not flat — it ramps, then
plateaus. If that is real, then end-of-run means like "effective cores 31.4 of
64" and "map parallel efficiency 86–90%" may describe no part of the run, and a
change that helps the plateau is indistinguishable from one that helps the ramp.

Under `--verbose`, the bud loop now emits a line every 30 seconds reporting
**deltas since the previous line**:

```
[dada] progress t=120s cluster 3184 (+812 in 30s): map=21.4s store=6.1s
       shuffle=1.9s bud+pupd=0.6s  eff cores 38.4/64  map eff 89%  align 4.51%
```

| field | meaning |
|---|---|
| `t=` | seconds since the bud loop started (excludes setup, so it lines up with the phase totals rather than with process wall time) |
| `cluster N (+M in Ss)` | current cluster count, and how many were added in this window |
| `map` / `store` / `shuffle` / `bud+pupd` | phase seconds **in this window** |
| `eff cores` | worker-busy plus serial time, over the window — same construction as the end-of-run figure, so lines and total are directly comparable. Only with `--metrics-json --metrics-attribution` |
| `map eff` | the window's map parallel efficiency. Only with `--metrics-json --metrics-attribution` |
| `align` | fraction of screened comparisons that went on to align |

`eff cores` and `map eff` need worker-busy time, which only the per-comparison
timers measure. Since #236 `--verbose` no longer turns those timers on, so the
two fields are left out unless `--metrics-attribution` is given, rather than
printed as zero.

Set the interval with `DADA2RS_PROGRESS_SECS` (seconds; `0` disables). It is
time-based rather than every N clusters deliberately: per-cluster cost is not
constant, so a cluster-stride would sample unevenly in exactly the dimension
under examination. The cluster index is on every line so the two can still be
cross-referenced — a window that adds far fewer clusters for the same wall time
is itself the signal.

### Reading it

`align` is the one to watch first. The k-mer screen is paid on every comparison
and the alignment only on what passes, so a drifting pass rate moves the map's
cost per comparison without anything else changing. If `eff cores` tracks
`align`, the ramp is a workload property; if `eff cores` moves while `align`
holds flat, it is not, and the serial phases are where to look.

---

## Tuning gates: what the run actually resolved

The `DADA2RS_*` environment variables are development gates — A/B switches and
tuning knobs, deliberately undocumented in `--help` because they are not
user-facing config. They are read once per process and, until #145, resolved
**silently**.

That silence cost two full soil-pool A/B runs. `DADA2RS_SHUFFLE_CARRY` had been
renamed to `DADA2RS_SHUFFLE_NO_CARRY` when the carry became the default; the old
variable was still being set, so both arms ran carry-on and the runs compared a
configuration against itself. They completed, and came back byte-identical and
within 1% — **which is exactly what a correct null result looks like.** The
mistake was found only by reading the git history of the gate.

Two things now guard against it.

### Resolved values under `--verbose`

```
[dada] tuning gates: shuffle carry=on (default)  shuffle prune=on (default)  reconcile=incremental (default)
[dada] tuning gates: reconcile verify=off (default)  par grain=32 (default)
```

These are the values **the code settled on**, not an echo of the environment.
The distinction is the whole point: an environment echo would have printed
`DADA2RS_SHUFFLE_CARRY=1` in both failed runs and been reassuring and wrong.
Anything not at its default is marked `OVERRIDDEN`, so an intended A/B arm is
visible in the log and a *failed* one is visible by its absence.

### Warnings for variables that do nothing

Printed **regardless of `--verbose`** — a stale gate means the run is not the
one you asked for, which is not a verbose-only concern — and this is the half
that catches the failure class, because it fires without anyone thinking to
look:

```
[dada] warning: DADA2RS_SHUFFLE_CARRY is set but has been replaced by DADA2RS_SHUFFLE_NO_CARRY — it is having NO EFFECT.
[dada]          the carry became the default in #139 and the gate inverted, so the old name cannot be honoured — it now selects the opposite of what it says
[dada] warning: DADA2RS_TYPO is set but not recognised; it is having NO EFFECT.
[dada]          Recognised gates: DADA2RS_SHUFFLE_NO_CARRY, DADA2RS_SHUFFLE_NO_PRUNE, ...
```

Retired spellings carry an alias entry naming the replacement, in one of two
flavours:

- **Renamed** — same meaning, new spelling; still honoured, but warns.
  `DADA2_RS_PAR_GRAIN` → `DADA2RS_PAR_GRAIN` is this case. Breaking a working
  script to make a point would be its own kind of silent failure.
- **Superseded** — the replacement does not mean the same thing, so the old
  variable is **not** honoured. `DADA2RS_SHUFFLE_CARRY` is this case: the gate
  inverted, so honouring the old name would select the opposite of what it says.

### Gates that invalidate timing

A few gates do not select an arm of an A/B — they add validation work on top of
whatever arm is running, so any timing the run produces is measuring the
validation. Those warn separately, and regardless of `--verbose`:

```
[dada] WARNING: DADA2RS_RECONCILE_VERIFY is on. This is an O(nraw × candidates)
[dada]          validation rescan that can make b_shuffle 8x slower on some
[dada]          data, e.g. soil ITS2 (41.9s -> 347.4s). Timings from this
[dada]          run are not comparable.
```

This exists because the `(OVERRIDDEN)` marker was not contrast enough. The first
cluster A/B of the [#154](https://github.com/HPCBio/dada2-rs/issues/154) prefetch
looked like a **2.4× regression** — `run_dada` 192.5 s → 457.9 s — until someone
read the gate line closely and found `reconcile verify=on` in one arm, left in a
run script. In that line it sits mid-row between two harmless settings.

`DADA2RS_SHUFFLE_NO_CARRY` and friends are deliberately *not* in this category:
they select the other arm of an A/B, which is slower on purpose and a perfectly
valid thing to time.

Release-only: debug builds turn `DADA2RS_RECONCILE_VERIFY` on by default and are
never timing runs, so warning there would tag every `cargo test`.

### Gates that change results

`DADA2RS_MEMBER_ORDER` changes **output**, not timing: it reorders cluster member
lists to measure how much the result depends on tie-breaks that member order
decides ([#157](https://github.com/HPCBio/dada2-rs/issues/157)). Any
non-default arm warns, regardless of `--verbose`, and an unrecognised value
stops the run rather than silently running the default:

```
[dada] WARNING: DADA2RS_MEMBER_ORDER=shuffle:1 is an experimental arm that CHANGES RESULTS.
[dada]          Output is not R-equivalent (#157).
```

| value | member order |
|---|---|
| `insertion` (default, or unset) | unchanged; byte-identical to not setting it |
| `sorted` | ascending raw index (derep order), centre first |
| `shuffle:<seed>` | seeded random order, centre first |

A cluster is reordered only when its membership changed since the last bud
round. The gate also acts inside `learn-errors`, so pin the error model: learn
it once without the gate and pass it to every arm. `dev/run_member_order.sh`
runs a dataset under all arms and `dev/compare_member_order.py` summarises
them; [How large the floor is,
measured](findings/r-parity-floor-and-ceiling.md#how-large-the-floor-is-measured)
has the results so far.

`DADA2RS_GAPLESS_X86=1` reproduces x86-64 R DADA2's gapless test, which also
skips alignment for some pairs of unequal length
([#277](https://github.com/HPCBio/dada2-rs/issues/277)). Use it only to compare
against an R reference built on x86-64; it warns on every run:

```
[dada] WARNING: DADA2RS_GAPLESS_X86 is set: the gapless shortcut reproduces x86-64 R DADA2,
[dada]          which also takes it for some pairs of unequal length. CHANGES RESULTS (#277).
```

[x86-64 R and the gapless
shortcut](findings/r-parity-floor-and-ceiling.md#x86-64-r-and-the-gapless-shortcut)
has the mechanism and the PacBio result.

Pool order, the other ordering that tie-breaks see, is a `dada-pooled` flag
rather than a gate: see [`--pool-tiebreak`](commands/dada-pooled.md#denoising-alignment-screening).
`dev/run_pool_tiebreak.sh` runs both of its values with `--pooled-record`;
given that record, `dev/compare_member_order.py` compares births by sequence,
since pool position differs between the two by construction.

### If you add or rename a gate

Add it to `KNOWN` in `src/gates.rs`, or the run will warn about a variable that
does work. On a rename, add an `Alias` naming the replacement — a rename without
one re-arms the trap. Unit tests assert that every alias points at a name the
binary actually reads and that no retired spelling is still listed as current.

---

## `b_p_update` path attribution: which exit the work actually takes

`b_p_update` recomputes abundance p-values for every member of every cluster
whose read count changed. It is 10–12% of `run_dada` on soil ITS2 and 4.5–6% on
soil 16S, and it runs at ~57–65 ns per repricing.

That headline rate is an average over four exits of very different cost.
`get_pA` returns immediately for a singleton, for a cluster centre, and for zero
lambda; only the remainder reaches `calc_pA`, which evaluates a regularised
incomplete gamma. **The mix decides which optimisation is worth building**, and
an average over a cheap majority and an expensive minority is not a cost model.

Under `--verbose`:

```
[dada] p-update churn: 3533 rounds, 355895585 raws repriced (100735 repriced/round, nraw=825214)
[dada]   full calc_pA     20332845 (  5.7%)  <- the only parallelisable work
[dada]   exit singleton  335424353 ( 94.2%)  exit center   138387 (  0.0%)  exit zero-lambda  0 (  0.0%)
[dada]   dirty clusters 13092 of 6246344 visited; greedy lock pass walked 1337664 raws
```

**Counted, not timed.** Two `Instant::now()` calls cost ~40 ns against a ~57 ns
budget, so per-item timing here would measure the instrument rather than the
phase. The counters are near-free; per-path prices come from
`examples/pval_cost.rs`.

### What it settled

[#154](https://github.com/HPCBio/dada2-rs/issues/154) was opened to parallelise
`calc_pA`, on the reasoning that it is expensive arithmetic which would scale
with threads. Measured on four arms across two pools, **`full calc_pA` is
4.6–7.9%** — so parallelising it perfectly would return ~0.5% of `run_dada`.
What the time actually buys is a scattered read of four fields out of a 160-byte
`Raw`, one cache miss per repricing, paid whether or not any arithmetic follows.

The per-repricing rate is a second, independent tell: 56.6–65.4 ns across pools
differing 1.5× in `nraw`. A per-unit cost that barely moves with the working set
is a cache-line signature, not a compute one — the same diagnostic that
identified the serial store in [#147](https://github.com/HPCBio/dada2-rs/issues/147).

### What it led to

The gather, not the arithmetic, is what the time buys — so the fix is a software
prefetch of the `Raw` the loop will read 16 iterations later, not parallelism and
not a layout change. Measured at **−34 to −38% of the phase** on four arms across
two pools, byte-identical, and disabled with `DADA2RS_PUPDATE_PREFETCH=0`.

Three layout candidates were priced first (`examples/pval_layout.rs`) and all
were worse. The only competitive one — packing every hot field into 32 bytes —
wins by fitting a 32 MB per-CCD L3, so it *loses* on the larger pool, needs
`reads` and `prior` moved out of `Raw`, and swung 37% between runs because an
array on the cache-capacity boundary depends on having that cache to itself.

### Reading `exit singleton`

It is **work-weighted, not a biological singleton fraction**: a singleton in a
frequently-dirtied cluster is counted on every round it is repriced. It answers
what fraction of *this phase's work* is early-exit, which is the question a cost
model needs — but it is not a property of the pool and should not be quoted as
one.
