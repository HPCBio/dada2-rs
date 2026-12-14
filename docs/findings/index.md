# Findings

This section is a running lab-notebook of **decided outcomes**: experiments we
have run, what they showed, and — most importantly — **what each result dictates
for how the algorithm and the roadmap should proceed**.

It is deliberately separate from [Performance → Results](../results.md), which is
the head-to-head benchmark *scoreboard* (tables of wall time and memory vs R
DADA2). A finding here is not "how fast are we"; it is "we tested a hypothesis,
here is the evidence, and here is the path it opens or closes."

## What belongs here

- **A hypothesis and a verdict.** Each page states what was tested, the A/B setup,
  the numbers, and a plain conclusion.
- **The consequence.** Every finding ends with what it means going forward — a
  recommended default, a lever to pursue, or a direction ruled out.
- **Negative results are first-class.** A carefully-disproven idea is as valuable
  as a win because it stops us re-litigating it. Pages say "do not retry" where
  that applies.
- **Correctness framing.** Where a change touches inference, ASV concordance is
  reported (via `dev/compare_asvs.py`) using set-identity + abundance, not raw
  `n_asv` counts — see the [concordance
  guardrail](../benchmarking.md#5-concordance-validation-tooling).

**Performance arcs belong here too.** An optimisation that was measured,
reasoned about and decided is a finding in exactly the same sense as an accuracy
result — several of the pages below are perf work, negative results included. A
separate "engineering improvements" section was considered and rejected: it
would have split one story across three places for an organisational gain and no
reader benefit. Three homes, and only three:

| Where | What |
|---|---|
| `docs/findings/` | any arc with a verdict — perf or accuracy, wins and nulls |
| [Results](../results.md) | the head-to-head scoreboard and A/B tables |
| `CHANGELOG.md` | per-release "what changed" |

## Index

- [KDIST cutoff decoupling](kdist-cutoff-decoupling.md) — the learn-errors and
  dada k-mer-distance cutoffs can be set independently; the dada-stage speedup is
  safe to take, while pushing the same cutoff into learn-errors perturbs the error
  model and churns real-abundance ASVs.
- [OMEGA_A is well calibrated on PacBio HiFi](omega-a-calibration.md) — the
  platform-blind `1e-40` default is **not** too conservative for HiFi. Two
  independent truth-set arms on 96-sample pooled MSA-1003 agree and fail in
  opposite directions: of 9 unrecovered alleles the single threshold-rescuable
  one needs a ~25-order relaxation, and all 263 false positives sit ~100 orders
  *below* `omega_a` (median `p_a` 1e-140) — a chimera tail, not marginal calls.
  Closes the question the kdist page parked, and redirects the 4–76 read churn
  band to a different mechanism. `OMEGA_C` is the next page.
- [OMEGA_C: 1e-40 holds in dada; 0 is the weak point in learn-errors](omega-c-calibration.md)
  — read-level truth labels on three Zymo mocks put dada's 1e-40 at the knee
  (0.17% of allele reads lost, about 990 non-allele reads kept out). Fitting
  `learn-errors` at R's 0 inflates high-quality rates and turns systematic
  low-quality errors into near-truth ASVs; 1e-80 to 1e-20 is flat. No
  correction (`OMEGA_C` > 1) biases abundance by taxon. Half of what an
  OMEGA_C 0 fit counts comes from unrelated singletons in cluster 0, which is
  compared without the k-mer screen. Includes a check that needs no truth set
  (low-quality single-substitution births).
- [`--nbases` and error-model convergence](learn-errors-nbases-convergence.md) —
  **the `1e8` default is inside the noise floor of which samples you drew.** On a
  full MiSeq run, five models fitted at the *same* budget with different sample
  draws differ by 1.25–1.43×, while raising the budget from 20 Mb to 500 Mb moves
  it 1.41–1.43× — indistinguishable. Only above 500 Mb does added depth move the
  model *less* than sample choice does. Confirms and quantifies the "not
  converged at 1e8" aside from the KDIST work, and is the measurement behind
  issue #68. The methodological point: a `--nbases` result without a
  fixed-budget reshuffle arm cannot separate "more data helped" from "different
  samples were read".
- [Minimizers as the pre-alignment screen](minimizer-screening.md) — **a
  long-read screen.** On PacBio HiFi (1540 ASVs, 542k reads) a winnowed sketch is
  **ASV-identical to the k-mer screen — churn 0, L1 0.0053%** — while doing
  **13.3% fewer alignments** and using ~74% less resident memory; on Illumina it
  is merely equivalent (1-2 ASVs of 232) at cost parity. The split follows from
  sketch precision scaling with read length: 250 bp yields ~48 minimizers,
  1490 bp ~500, so the equivalent cutoff is 0.72 on Illumina and **0.50** on
  PacBio — exactly where the `4^k` frequency vector goes the other way (at k=5 on
  HiFi it passes **100.00%** of pairs, a literal no-op). Also the page on being
  wrong three times: the cutoff does not transfer between metrics sharing a
  formula, k=11 was never measured, and the largest problem was not about
  minimizers at all — **`kdist` was secretly driving alignment method
  selection**, so any screen replacement silently disabled the gapless path.
  Fixed by deriving the no-indel predicate from `kord`. Along the way: a
  concordance fixture is only evidence about the part of the distribution it
  contains, and the k-mer screen at 0.42 is itself **not lossless** against
  unscreened denoising.
- [Single pass vs the divisive partition](single-pass-partition.md) — **a
  single pass over the uniques doesn't make DADA2 faster in a way that matters,
  and doesn't make it more accurate.** Every partition compares each unique
  with every centre; a single pass saves only the serial reshuffle (up to 27%
  of dada time on NovaSeq, nothing on PacBio). With DADA2's error model it
  recovers the same alleles as `dada` on every truth set. With UNOISE's fixed
  skew ratio it misses real minor gene copies on the MiSeq mocks and drifts far
  from `dada` on real communities. Both stay experimental.
- [K-mer screen size](kmer-size-screening.md) — `--kmer-size` has ~no effect on
  the final chimera-filtered table on either platform; it is a speed/memory knob,
  not an accuracy knob (k=5 Illumina, k=7 PacBio for speed).
- [Pseudo-pooling: priors, not a re-fitted error model](pseudo-pooling-priors-vs-error-model.md)
  — our priors-only `dada-pseudo` beats emulating R's between-round error-model
  re-fit on every axis (+3,118 reads recovered, 709 fewer ASVs, 72× fewer ASVs
  unexplained by priors); R emulation stays opt-in, and confirming R's actual
  behaviour is still the open gate.
- [What R parity can and cannot tell you](r-parity-floor-and-ceiling.md) — agreement
  with R has **a floor and a ceiling**, and a parity number quoted without both
  invites opposite mistakes. The floor: on a 95-sample pooled HiFi run **1,596 of
  2,818 divisions had `pA = 0.00e0`**, so the ranking statistic carries no
  information and the decision falls to reads, then to *position in the member
  list* — an input-ordering artifact neither implementation chose. With three
  systematic ordering differences removed, pooled MiSeq and NovaSeq ITS2 now
  match R's ASV set exactly and differ by **0–4 single reads** per table, below a
  floor of up to 14 ASVs; PacBio still has an open residual (#269). The ceiling:
  pseudo-pooling, where R's actual behaviour is unintended and we follow the
  intent instead. Also the distinction that matters — a *systematic* ordering
  difference is a bug, the tie-break sensitivity underneath it is a floor — and
  its converse: the pool's tie-break (#260) sat inside the floor's range and was
  systematic all the same.
- [Template damage makes C>T/G>A variants](template-damage-variants.md) — on
  deep PacBio HiFi data almost every low-frequency single-substitution variant
  that survives denoising is **C>T or G>A at 0.03–0.2% of its parent**: cytosine
  deamination copied faithfully, read at high quality, and correctly called
  distinct. Present in two libraries three years apart and in ~17% of a
  real-community run's ASVs; flagging them doubles precision on MSA-1003 (0.27 →
  0.61) with recall unchanged. What binning was absorbing on SequelIIe. On
  Illumina the surviving damage is guanine oxidation (G>T/C>A) instead: the
  class that becomes ASVs is the one the learned error model underestimates
  most, given parent depth.
- [**Binned quality scores**](binned-quality.md) — a series, because the answer is
  **dataset-dependent** and we cannot yet predict which datasets are sensitive:
    - [PacBio (SequelIIe & Revio)](binned-quality-error-model.md) — binning never
      cost reference recovery (identical 43/52 alleles); what it *changes* depends
      on chemistry (4× ASV cut on SequelIIe, near-no-op on Revio). Choosing the
      wrong errfun is real at the model level but washes out downstream.
    - [Illumina NovaSeq 6000 — soil 16S](binned-quality-illumina-novaseq.md) —
      the errfun mismatch reaches the final table, but as an **abundance** error
      rather than a richness one: ASV counts agree to +3.4% while Jaccard is
      0.706, abundance L1 is 22.2% on shared ASVs, and one arm retains 17% more
      reads. It would pass a review that checks only ASV counts.
    - [Illumina NovaSeq 6000 — soil ITS2](binned-quality-illumina-its2.md) — the
      same instrument at **a third the sensitivity**, and the page that refutes
      both proposed mechanisms: mass concentration predicts the wrong sign, and a
      depth ladder shows coverage-per-variant predicts the wrong direction.
      A negative result, and the most decision-relevant page in the series.
    - [Reading the prep before the result](reading-the-prep.md) — the NovaSeq
      analysis was first published, then retracted twice: untrimmed degenerate
      primers behind heterogeneity spacers inflated the table 3–4× and *reversed
      the direction* of the effect, with no warning anywhere in the pipeline.
      The checks that catch it, for any dataset you did not prepare yourself.
- [Primer trimming makes length variants](primer-trimming-length-variants.md)
  — primers at several positions in fixed-length reads leave each molecule at
  several lengths (same start, ends 1–4 nt apart). DADA2 cannot split them, so
  the reported sequence's length is a tie-break; on pooled ITS2 these were every
  large order-dependent flip (up to 692 reads). Equalise with `cutadapt -l`, not
  `--trunc-len`. Merged tables usually hide it.
- [LOESS: what is ported from R, and what is not](loess-r-coverage.md) — the
  coverage ledger. **Everything `loessErrfun` exercises is ported and matches
  R's `stats::loess` to round-off** (≤ 2e-14, dense and sparse grids); with the
  training set pinned, `learn-errors` is bit-exact against R, 0/656 transition
  cells. Unported pieces cannot reach a DADA2 error model, and we differ
  deliberately in two degenerate few-anchor corners where R's own answer is
  uninformative.
- [`binned-qual` and `noqual` match R end to end](errfun-r-parity.md) — with
  dada2-rs fitting its own model, the forward, reverse and chimera-free tables
  are identical to R's on 30-sample NovaSeq (`binned-qual`) and 362-sample MiSeq
  (`noqual`) pooled runs. The last 16 reads came from ulp-level rounding in our
  error functions, now done in R's order; x86's 80-bit sums are deliberately not
  emulated.
- [The LOESS error model: fidelity, and a silent floor](loess-error-model-correctness.md)
  — **the error model is an amplifier**, which is why a smoother gets chased to
  machine precision: the first round of fidelity fixes moved F3D0 from 194
  clusters to R's 132, and on a 363-sample run three ways of producing the error
  model ranked the *same way every time* in the final counts. Arc one ends with
  native LOESS bit-equivalent to R's `loess(surface = "direct")` at **1.97e-13**,
  every remaining difference from R DADA2 attributed to the kd-tree surface R
  defaults to — after the compelling explanation (normal-equations conditioning,
  cond(X)²) came back **bit-identical under QR** and the real cause turned out to
  be `n_local` rounding: R's docs say `round`, `loessc.c` does *floor*, we did
  `ceil`. Arc two is the opposite: on binned-quality data the default errfun
  returned an error model at the `1e-7` floor in **every one of 480 cells**,
  silently, because a tricube weight of exactly zero drops one point from every
  neighbourhood. The two arcs meet badly — **the `None`-outside-range convention
  that fixed arc one is the channel arc two failed down**, a caution about every
  sentinel that means "fall back". Fixed in #97 by fitting the highest degree the
  neighbourhood can identify and by returning `Result`: a routine that cannot fit
  must say so. Ends on three withdrawn claims that share one shape — a guard in
  our own probe, a missing API scored as inaccuracy, and a *summary* of the R
  source standing in for the source — so: when a measurement says the other
  implementation is wrong, suspect the measurement.
- [Threading the serial steps](threading-serial-steps.md) — **the unit of
  parallelism is the sample, not the thread.** Denoising one sample on the whole
  pool plateaued at ~6.8x on 16 threads while burning **+72% CPU** on
  spin-waiting, against 85% efficiency for one-sample-per-process — so J samples
  now run on sub-pools of `threads/J`, and J is a property of the phase (~4
  threads per sample for denoising, ~1 for the pooled derep front). The
  transferable result is a tuning error we made and corrected: the single-sample
  sweep implied 8 threads per sample, the samples-in-flight sweep put the plateau
  at 4, and tuning on the first curve left **~9%** on the table —
  **per-sample scaling does not predict aggregate throughput.** Also the page
  that reads the *bottom* of the benchmark table: `make_table` runs at 1.0
  effective cores and is slower than R, `remove_bimera` is at parity on 23.6
  cores, and the 284x on `remove-primers` is mostly a fact about R's serial
  `removePrimers`. Includes the harness asymmetry that once made **a third of
  our own wall time** an artifact, pointing against us, and the observation that
  the effective-cores column — added before any of this work — is what later
  exposed pooled `dada` at 9.9-12.9 of 24 cores and started the whole
  `b_shuffle` / `b_compare` arc.
- [The alignment paradigm is fixed](alignment-paradigm.md) — **the page to read
  before proposing a faster aligner.** The error model does not consume a score
  or an edit distance; `compute_lambda` takes a product over *every position of
  the read*, indexing the error matrix by transition and by the quality at the
  query coordinate. So a distance carries no position at which to read a
  quality, and a local alignment is not merely lossy -- every factor is below 1,
  so trimming the domain makes lambda *larger* and shifts every abundance
  p-value toward "explainable as error". Ends-free global is the only member of
  the family that scores interior differences while leaving ragged ends
  unpenalised. Also states plainly what surprises readers of `al2subs`: the
  model is **substitution-only** -- an inserted base keeps its default *match*
  transition, so indels move the correspondence but contribute no error
  probability. The near-identity assumption is shared by the screen, the band
  and the gapless shortcut, which is why they are one interlocking assumption
  rather than three knobs. Survey conclusion: the field is *accelerating* global
  DP, not replacing it, so only two candidates clear the bar -- WFA and a
  pair-HMM.
- [WFA as an alignment backend](wfa-viability.md) — **correct, but not
  faster.** The September 2026 picture had two results: the PacBio slowdown was
  two bugs (no band, no edit budget) and k=5-only, and WFA under-credited free
  end gaps under a non-zero match score, invisible on the fixtures but Jaccard
  ~0.92-0.95 vs NW at scale. The October re-evaluation reversed half of it. The
  divergence was a C WFA2-lib free-end bug, now fixed in the `wfa2lib-rs` fork's
  corrected mode (0/10,000 parity sweep, only equal-score ties left); but at
  native builds on 95 PacBio samples WFA `global` only ties NW and ends-free is
  19% slower, and NW has been batched since. NW stays the default and the
  error-model backend.
- [Pseudo-pooling: stream samples, don't cache them](pseudo-streaming.md) —
  caching every sample's uniques across both `dada-pseudo` rounds saves 2.8% of
  `dada` wall for +249% peak memory, and R shows the same trade. Streaming is
  the default; `--cache-samples` is opt-in (#22 closed).
- [Pooled memory: peeling the peak](pooled-memory.md) — pooled `dada` on 93
  PacBio samples went **52.3 → 13.6 GB at k=7**, and k=8 from 42.8 GB to 13.6 GB
  where it previously did not fit at all — every step byte-identical. The point
  is not any one change but that **each fix moved the peak somewhere else**, so
  the arc is four rounds of "what dominates *now*": the resident u16 k-mer vector
  that turned out to be only a fallback, dead intermediates held live through the
  dada call, all per-sample dereps resident at once, and finally the dense `4^k`
  screen array at ~90% zeros. Three results generalise. **The instrument came
  first** — a `--verbose` per-phase resident-footprint print, which also
  corrected two earlier attempts that had gone after a ~15 MB term. **A
  "+4.2% regression" was a misreading**: `pre` was being sampled near its floor
  and `post` at its curve top, and a thread sweep showed `pre` erratic
  (16.9-21.2 GB, spiking at N=1) against a smooth monotonic `post` — when a
  baseline is allocation-timing sensitive, compare curves, not points. And the
  sparse k-mer gate is set at `k >= 8` because **sparse is measurably *worse* at
  k=6** (+20% memory *and* +20% wall) and loses on wall at k=7 while winning on
  memory — a crossover an argument from first principles would have missed.
- [The pooled derep load is format-bound](derep-load-format-bound.md) — the
  serial load front was **87% JSON parsing**, and the filesystem everyone
  suspected ran at **868 MB/s on NFS**, indistinguishable from local disk with a
  warm cache. Fixing the parse: phase 58.3 → 21.7 s (−63%), share of pooled wall
  14% → 6%, total pooled wall −8.6%, byte-identical. Three things outlast the
  speedup. The measurement was **built to choose between mutually exclusive
  fixes** — under ~130 MB/s means stage inputs locally and no code helps, over
  ~1 GB/s means the format — so the wrong branch could not be built by accident.
  The **predicted cause was not the found cause**: parsing every file twice was
  expected to cost time, and the `serde_json::Value` tree actually cost **36% of
  peak RSS and no measurable time**, with the time coming from the second scan —
  two effects that looked like one, separated only because the middle arm was
  measured. And the **fixture under-stated the win** (−33% predicted, −70%
  delivered), because the `Value` path degrades under sustained load in a way six
  samples cannot show — the first case here of a small fixture erring in that
  direction rather than the usual one. Ends with a lever deliberately *not*
  built, and the arithmetic for why.
- [Dereplicate per sample, keep JSON](per-sample-derep.md) — feeding
  `dada-pooled` pre-dereplicated JSON gives **identical output** on MiSeq,
  NovaSeq and PacBio, cuts the serial load front 44–90% (25–31% of wall on a
  362-sample MiSeq run) and peak RSS 14–30%. A cheaper format could save at most
  the parse, **≤3.9% of wall**, so issue #1 is closed. The write-side cost is
  gzip at level 6, ~60% of a per-sample `derep`.
- [Pooled `dada`'s serial phases](pooled-serial-phases.md) — the start of the
  pooled performance arc. Pooled `dada` used 10–13 of 24 cores because of its
  serial shuffle and bud scans. **Threading them failed** (`b_shuffle2` +63–81%
  `dada` wall; do not retry), because the scans are bandwidth-bound. Cutting the
  work succeeded: an incremental shuffle (#86) and a per-cluster `b_bud` cache
  (#85) took the pipeline from 427 to 359 s (−16%). A shuffle doing 55% fewer
  comparisons ran 22% slower on scattered reads, the first of several times
  access pattern beat operation count.
- [Carrying `compmax` across buds](shuffle-compmax-carry.md) — the remaining
  serial lever in pooled `dada` is worth −7.5% wall on 16S and a +10.5%
  *regression* on ITS2 from the same NovaSeq run; comparison counts overstate
  the prize ~2× because the scattered reconcile costs ~2× per comparison. Any
  implementation must be gated and off by default. #87 closed on this evidence;
  the phase itself is reconsidered as a whole in #124.
- [Redesigning `b_shuffle`](shuffle-build-scan.md) — **negative result, and the
  phase is closed.** Two build-scan redesigns were falsified: data layout, then
  an exact bounded scan that pruned 56% of comparisons and *still* cost +4.8%
  wall because the survivors ran at the scattered rate (6.83 → 14.09 ns/comp).
  Completing the phase accounting then removed the reason to keep looking —
  `b_shuffle` is 5.6–27% of `run_dada`, not the 46–55% of pooled wall that
  motivated #124, and no remaining phase is worth more than 3%. The lesson that
  generalises beyond the arithmetic: re-measure an optimisation's *premise*, not
  only its design. Two of its three closures were later reopened and built —
  the move pass in #132 (−4.3 to −5.6% of `run_dada`) and the reconcile in #136
  (**−5.2 to −28.3%**, the top of that range on a diverse soil pool) — both by
  finding a **cluster-major route** to information the page had priced at the
  scattered rate. "Unreachable" turned out to be a
  claim about a route, not a quantity. Then the third fell too: #139 deleted the
  build scan rather than redesigning it, carrying `compmax` across buds for
  **−28.8 to −32.0% of `run_dada`** on soil 16S and reversing #87's +10.5% ITS2
  regression into a −8.1 to −13.7% win — because #136 had changed the price of
  the work #87 was costed against. A closure can expire when a *dependency*
  changes, not only when the idea improves. Also the page on why exactness is worth enforcing on a change
  you throw away — it caught a latent tie-break bug and is what makes the verdict
  final rather than ambiguous.
- [Inside `b_shuffle`: the reconcile's wasted passes](shuffle-reconcile.md) —
  once compare had halved, shuffle was 29% of NovaSeq `run_dada`, and an
  accounting run found most of its reconcile re-proving known answers: A2's
  walk over fallen clusters (97.8% of its pairs) changed nothing, and 99.72%
  of rescans returned the same incumbent. Two exact cuts, skipping those
  clusters and settling rescans with a carried runner-up bound, take NovaSeq
  `dada-pooled` **−19% wall**, MiSeq −10% and PacBio −4%, output-identical.
  Each landed within a few percent of its accounted price.
- [Inside `b_compare`: screen vs align](compare-screen-vs-align.md) — the phase
  that is 63–88% of `run_dada`, split by time for the first time. **Both
  platforms are align-dominated**, PacBio most of all, refuting the prediction
  that k=7's 16× larger k-mer vectors would make HiFi screen-bound: the screen
  does cost 3.1× more per comparison there, but the alignment it guards costs
  7.7× more. The k-mer screen closes as a perf target — it returns 3–7× on what
  it costs, and a perfect free replacement caps out at 15–23%. What is left is
  the banded NW **DP kernel at 30–63% of `run_dada`**, the largest single share
  measured in this project. It is execution-bound to ~48 threads and
  **memory-bandwidth-bound above that**, which the rolling-`d16` change exploits
  for 3.5–6% — a result that took three attempts to measure, see
  [Measuring on a NUMA node](measuring-on-numa.md). Ends where it did not expect
  to: the largest available win was **running wider** (48 threads beats 24 by
  28–41%, output-identical), and a 24/48/96/128 sweep on both platforms then
  found a **flat serial floor** — which flips the ranking. At 48 threads the serial block is
  over half of `run_dada` and `b_shuffle` is two-thirds of it, so
  [#124's closure](shuffle-build-scan.md) turns out to have been conditional on
  thread count. Includes a section on which of these numbers travel to other
  hardware and which do not.
- [Batched alignment](batched-alignment.md) — the DP kernel that "Inside
  `b_compare`: screen vs align" left as the largest cost, attacked by aligning
  16 pairs per SIMD vector instead of vectorizing within one pair.
  **Output-identical everywhere, on by default.** Pooled runs at 48 threads:
  −16% on MiSeq, −28% on PacBio at k = 7 (−42% on the default `release` build),
  −63% at k = 5, −53% on MiSeq `dada-pseudo`, and no change on NovaSeq. The gain
  follows alignment's share of compare time, not the share of pairs aligned.
  Also the page on three regressions the laptop could not show:
  per-job buffer churn, the screen pass going memory-bound once it no longer
  overlaps alignment, and rayon join points stalling each sample's sequential
  chain under nested parallelism, fixed by making small steps serial.
- [An exact bound in front of the k-mer screen](screen-bitmap-bound.md) — a
  per-raw presence bitmap rejects most far pairs without reading their count
  vectors and never rejects a pair the full screen passes. **Output-identical,
  on by default for k ≤ 7.** `dada-pooled` at 48 threads: −9% MiSeq, −11%
  PacBio, −30% NovaSeq; NovaSeq `learn-errors` −46%. Also a caution: the
  offline gate predicted k = 5 would barely gain, and the end-to-end run
  showed five times its estimate. A follow-up (#366) packs the
  bitmaps into one arena and puts `Raw`'s hot fields in its first cache line:
  NovaSeq screen pass −49%, `dada-pooled` −25%; neither change alone gains
  more than a third of that.
- [The taxonomy classifier's table](taxonomy-table-layout.md) — `assign-taxonomy`
  ran at R's speed because it ported R's table layout. Building the table from
  each reference's distinct k-mers in parallel, and storing it k-mer-major so
  each query k-mer adds one contiguous row to every genus, made it **16–51×
  faster with identical output**. R's early exit is shown to be redundant in
  that order. A caution: the transpose held two copies and pushed PacBio's peak
  above R's until genera were counted in blocks.
- [Large taxonomy references](taxonomy-large-references.md) — past 65,535
  strings R scores the wrong rows; dada2-rs does not, but kept R's 256 KB per
  string. Above 2 GB of dense table a sparse model stores only the words each
  string contains, summed in f64: **MIDORI2 CO1 sp 226.7 → 8.8 GB, GTDB
  21.2 → 1.8 GB, and faster**, identical except at near ties. Half the
  remaining peak was the FASTA reader and per-reference strings. A saved,
  memory-mapped model is ruled out: batches touch 81–98% of it.
- [Inside `b_compare`: the serial remainder](compare-serial-fold.md) — the 329 s
  (48% of `run_dada`) that was neither the parallel map nor the store. Attributed
  first, on the issue's own insistence that an optimisation not be designed
  against a share-of-wall figure before re-measuring what it is made of — and the
  attribution made the fix obvious: **six serial passes over the map's result
  vector**, folded into the store loop that already walked it. Seven passes become
  one, for **−24 to −30% of `run_dada`** on two soil pools, byte-identical. The
  cache-residency explanation for why those passes were expensive is **falsified**
  here — ITS2 reduces at the same ~29 ns/raw-visit as soil 16S with a fraction of
  the working set, so it was six passes, not where the data lived. Leaves the
  serial **store** as the whole remaining block, at a suspiciously flat
  18.4–19.6 ns/raw-visit across a 5× range in pool size.
- [Inside `b_compare`: the store scan](compare-store-scan.md) — the serial store
  was never doing serial work; it was walking a 160-byte `Raw` to read 8 bytes of
  it. The tell was a **per-unit cost that did not move with working-set size**
  (18.4–19.6 ns/raw-visit across a 5× range in pool size), which is a cache-line
  signature, not a residency one. A microbenchmark put the strided read at
  **83–87% of the scan**; hoisting `e_minmax` into a dense array parallel to
  `raw_cluster` cut the store **71%** and `run_dada` **20.1–21.3%** on soil 16S
  (−15.2% on ITS2), byte-identical, with the untouched phases flat. Effective
  cores go 31.4 → 38.4 of 64. Then two follow-on levers were built and
  **neither merged**: removing the map's per-call allocation collapses `sys` by
  94% and returns *nothing* — wall +2.5%, `user` +16%, total CPU up — because
  that `sys` time was never on the critical path; and map load imbalance, the
  suspected cause of the 86–90% parallel efficiency, measures at ±0.1% on both
  pool shapes, so the residual is unmeasured work rather than idle threads.
  Ends with the three instrument errors behind those nulls — a hypothesis killed
  by arithmetic instead of node time, a skew model that could not exhibit skew,
  and the right estimator applied to the one arm whose variance was intrinsic —
  and the rule they share: **a null is evidence only once the instrument has
  been shown capable of returning something else.**
- [Thread scaling & memory placement](thread-scaling-and-placement.md) — **two
  results with opposite characters.** How many threads to use is strongly
  data-dependent: the best count differs *two-fold between two reads of the same
  pool*, and is predicted by the map's screen/align split, which the verbose log
  already prints (50.8% screen scales to 96 threads, 67.7% peaks at 64, 83–86%
  peaks at 48 and degrades past it). Where to put the memory is **not**
  data-dependent — binding one job to one NUMA domain is worth **25–29% on every
  arm**, across a 35-point gap in screen share, and gives 2.6–2.9× throughput
  when two jobs each take a domain. Also the page that reconciles this with
  [Measuring on a NUMA node](measuring-on-numa.md), which concluded the opposite:
  that page's own phase table **already showed the serial phases 23–37% faster
  bound**, matching what we just measured; the map penalty at 64 threads
  outweighed it and the total said "binding loses". Ends with four instrument
  errors, including one that inverted the sign of a reported trend.
- [Measuring on a NUMA node](measuring-on-numa.md) — **a methodology result that
  reversed a verdict.** The benchmark node has two NUMA domains and nothing was
  ever pinned, so page placement re-rolled every run and replicates of the *same
  binary* disagreed by up to 25% on the serial scattered phases. A real 3.5–6%
  DP improvement was twice measured as "flat, below the noise floor" and twice
  recommended for closure; with placement fixed it is unambiguous, replicates
  agreeing to 0.4 points. Also: the obvious fix (bind to one domain) is the
  wrong one — it slows the parallel map 21% — and `--interleave=all` is both
  more reproducible and closer to production. Includes which earlier results
  this puts in question.
- [Band size & platform-aware defaults](band-size-platform-defaults.md) — the
  16/32 Illumina/HiFi band default is vindicated; the two platforms fail
  band-tightening through opposite mechanisms, so a single global band would be
  wrong.
- [Long amplicons: the ~4.4 kb rrn operon](long-amplicons.md) — reads over
  3,500 bp now denoise at practical cost: 19.5 min of dada for 16 PacBio
  samples at k = 7, with band 32 unchanged. The limit that remains is the error
  model, not the aligner: the default absorbs alleles that differ from their
  parent only by indels (0 of 72 spiked variants recovered, and 44 ITS alleles
  merged on the full run).
