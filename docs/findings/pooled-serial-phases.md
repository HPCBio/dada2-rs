# Pooled `dada`'s serial phases: cut the work, don't thread it

**Verdict:** pooled `dada` used 10–13 of 24 cores because of its serial phases,
not poor parallel efficiency. Threading those phases made things worse:
`b_shuffle2` +63–81% `dada` wall, `b_bud` no change. **Do not retry.** Cutting
the work they did paid off. An incremental shuffle ([#86][86]) and a
per-cluster `b_bud` cache ([#85][85]) took the pipeline from 427 s to 359 s
(**−16%**), with identical output.

These are the first results of the pooled `dada` performance arc. All numbers
are from v0.1.1-era `main` (June 2026), MiSeq SOP (384 samples), pooled, k=5,
24 threads, one run per arm. Later pages carry the arc forward; see
[What came after](#what-came-after).

Three lessons, each repeated later in the arc:

1. **Bandwidth-bound scans don't thread.** The serial scans are cheap,
   sequential memory traffic. Spreading them across cores that share one memory
   bus adds synchronisation and no throughput.
2. **Access pattern beats operation count.** A shuffle that did 55% fewer
   comparisons ran 22% *slower*, because its reads were scattered instead of
   sequential.
3. **Measure the redundancy before designing the fix.** The shuffle scanned
   ~10,000 comparisons per move. The `b_bud` churn count looked like a case for
   a heap until a cost model ruled the heap out.

## The diagnosis: an Amdahl serial fraction

Pooled `dada_fwd` averaged 12.9 cores and `dada_rev` 9.9, of 24. The parallel
compare map was already 96–97% efficient. The low averages came from the
serial phases of `run_dada`, running on one core while the rest of the pool
waited. Verbose phase timings (272,580 forward / 296,898 reverse raws):

| Phase | `dada_fwd` | `dada_rev` | Parallel? |
|---|---:|---:|---|
| compare-map | 98.9 s | 58.1 s | yes, 24 cores at 96–97% |
| compare-store | 12.7 s | 11.1 s | no |
| **shuffle** (`b_shuffle2`) | **49.6 s** | **57.8 s** | no |
| **bud** (`b_bud`) | **21.5 s** | **18.9 s** | no |
| p_update (`b_p_update`) | 2.9 s | 4.1 s | no |

Weighting the serial and parallel phases by time reproduces the 12.9 and 9.9
averages. In `dada_rev`, shuffle alone (57.8 s) took as long as the whole
parallel map (58.1 s).

**The problem is specific to pooling.** `b_shuffle2` and `b_bud` scan all
clusters × all raws on every call. Per-sample and pseudo-pooled runs keep each
sample small, so the scans are trivial and cores stay near 20. Pooling merges
all 384 samples into one population of ~273k–297k raws and hundreds of
clusters, so the O(nraw × nclusters) scans grow large.

## Threading the scans: NEGATIVE, do not retry

Both scans were parallelised with byte-identical output: `b_shuffle2`'s per-raw
best-cluster selection and `b_bud`'s minimum-p scan. Four arms, each a distinct
commit confirmed from the bench `version.txt`:

| Metric (Δ% vs `main`) | `b_bud` only | `b_shuffle2` only | both |
|---|---:|---:|---:|
| learn_fwd wall | +1.7% | **+97.5%** | +102.0% |
| learn_rev wall | −0.1% | **+137.5%** | +121.4% |
| dada_fwd wall | +0.6% | **+62.7%** | +67.9% |
| dada_rev wall | +1.7% | **+80.7%** | +80.0% |
| dada_fwd cores | +3.2% | −12.1% | −13.1% |

- **Threading `b_shuffle2` (atomic scatter-reduce) roughly doubled
  `learn-errors` and slowed pooled `dada` 60–80%,** while *lowering* `dada`'s
  core count. Each call flattened all comparisons into a fresh allocation, then
  did a random-access atomic CAS scatter, contended on cluster 0's entry for
  every raw. Over thousands of calls this cost far more than the sequential scan
  it replaced.
- **Threading `b_bud` (a per-cluster reduce) changed nothing.** Cores rose ~3%
  and CPU time ~4–5%; wall was flat within noise. Allocation and dispatch
  overhead used up the ~20 s saved.

**Why threading can't help here.** `learn-errors` runs the same algorithm and
still keeps ~21 cores busy, because it fans out across 384 independent samples:
one sample's serial phase overlaps another's parallel phase. Pooled `dada` is a
single run, so its serial scans are a barrier with nothing else to fill the
cores. The scans are also bandwidth-bound, not compute-bound. That left one
lever: reduce the work the scans do.

## Incremental shuffle (#86): WIN

**The redundancy, measured first.** A verbose `[dada] shuffle redundancy` line
showed **10.3B / 10.8B comparisons scanned** (fwd/rev) for ~1.0M moves, about
**10,000 comparisons per move**. 31–35% of shuffle calls moved no raws at all:
the final convergence check of each bud's shuffle loop rescans everything to
move nothing. Within a shuffle loop the comparisons are fixed; only the
clusters' read counts change as raws move.

**The design.** `b_shuffle_converge` keeps a persistent per-raw candidate index
(`CandIndex`), appended once per new cluster and never rebuilt. It builds the
best-cluster map once per loop, then after each move pass recomputes only the
raws whose candidate clusters changed reads. It makes the same moves as looping
`b_shuffle2` (same maximum, same lowest-index tie-break). The ASV and count map
matched `main` at scale.

**Access pattern decided the result.** A first version built the map each loop
from the raw-major inverted index, which is scattered access. It cut comparisons
by the predicted ~55% (10.3B → 4.5B) and made the shuffle *slower*: 4.5B
scattered reads cost more than 10.3B sequential ones. The merged version does
the per-loop build as a contiguous scan of the per-cluster comparison vectors,
and uses the inverted index only for the reconcile, where few raws are touched.

| Metric (Δ% vs `main`) | scattered-index build | **sequential build (merged)** |
|---|---:|---:|
| dada_fwd shuffle phase | 48 → 59 s (+22%) | **48 → 32 s (−33%)** |
| dada_rev shuffle phase | 56 → 60 s (+6%) | **56 → 42 s (−25%)** |
| dada_fwd wall | +4.2% | **−10.4%** |
| dada_rev wall | +3.5% | **−8.7%** |
| learn_fwd / learn_rev wall | ≈0 | **−2.9% / −2.6%** |
| **total pipeline wall** | +3.5% | **−8.4%** (427 → 391 s) |
| dada peak RSS | +5% | +4.6–5.5% |

`learn-errors` speeds up too, since it runs the same shuffle. The +5% `dada`
RSS comes from the index storing each comparison's `lambda` and `hamming`
alongside the per-cluster copy. Pipeline peak RSS was unchanged, because it sits
in `merge-pairs`.

### Pointer-izing the index: NEGATIVE, do not retry

Storing 8-byte `(ci, off)` pointers into the per-cluster comparison vectors,
instead of copying `lambda` and `hamming`, recovered the RSS as predicted
(`dada` −1.8% / −2.3%). It **slowed `dada` 5.5% fwd and 12.1% rev, and the
pipeline 7.1%**. The reconcile's `best_from_cands` is the hottest loop in the
shuffle, touching billions of candidates, and dereferencing
`clusters[ci].comp[off]` per candidate is a scattered gather. The inline copy
keeps that scan sequential. −2% of a non-binding resource for +7% wall is a
loss; reverted.

## Incremental `b_bud` (#85): WIN

With shuffle reduced, `b_bud` was the next-largest serial phase. Every call
rescanned every non-centre raw to find the minimum-p budding candidate:
**271k / 297k raws per bud** (fwd/rev), 19–22 s in total.

**A heap was rejected on a cost model.** Between buds a full shuffle reprices
only **4.4% / 8.6%** of raws (verbose `[dada] p-update churn`), which suggested a
p-ordered heap. But churn × O(log nraw) scattered heap operations approaches,
and on reverse reads exceeds, the cost of the sequential scan it would replace.

**The design.** `b_p_update` already reprices every member of each dirty
cluster. It now also caches that cluster's best budding candidate (`Bi::bud_min`,
with `b_bud`'s filters and tie-break). `b_bud_incremental` then combines the
per-cluster minima in O(nclusters) instead of O(nraw). The cache rides on
memory traffic the pass already makes: no heap, no scatter.

**The invariant.** Between consecutive buds, a candidate's p-value or
eligibility changes only if its cluster was flagged `update_e`. `b_compare`
writes `raw.comp` only for the initial cluster and new centres, and every move
or read change goes through `bi_add_raw` / `bi_pop_raw`, which set the flag. A
debug-build check asserted on every bud that the combine equals a full scan; it
passed across the integration suite.

Against the incremental-shuffle parent (`f1f6c71` → `44fcca6`):

| Metric | parent (serial bud) | **incremental bud** | Δ |
|---|---:|---:|---:|
| `bud` phase (fwd / rev) | ~20 s / ~20 s | **0.07 s / 0.05 s** | ~eliminated |
| dada_fwd wall | 182.5 s | **166.4 s** | **−8.8%** |
| dada_rev wall | 148.4 s | **131.2 s** | **−11.6%** |
| dada_fwd cores (of 24) | 13.6 | **15.0** | +1.5 |
| dada_rev cores (of 24) | 10.2 | **11.5** | +1.3 |
| **total pipeline wall** | 391.4 s | **359.0 s** | **−8.3%** |
| pipeline peak RSS | 1623 MB | 1614 MB | ≈0 |

Output was byte-identical: all 725 sequences, 362 samples, and 197,242
pre-chimera / 75,849 post-chimera nonzero counts. The cache is ~100 KB.

## What came after

With `bud` near zero, the shuffle was the largest remaining serial phase.

- [Carrying `compmax` across buds](shuffle-compmax-carry.md) measured the next
  shuffle lever: a gain on 16S and a loss on ITS2 from the same run ([#87][87]
  closed).
- [Redesigning `b_shuffle`](shuffle-build-scan.md) falsified two build-scan
  redesigns, again on access pattern. Full phase accounting showed `b_compare`,
  not the shuffle, was most of `run_dada` ([#124][124] closed).
- The [`b_compare` pages](compare-screen-vs-align.md) halved that phase, which
  made the shuffle worth reopening:
  [Inside `b_shuffle`: the reconcile](shuffle-reconcile.md) cut NovaSeq pooled
  wall by 19%.
- [Thread scaling & memory placement](thread-scaling-and-placement.md) covers
  the bandwidth ceiling that lessons 1 and 2 kept running into.

[85]: https://github.com/HPCBio/dada2-rs/issues/85
[86]: https://github.com/HPCBio/dada2-rs/pull/86
[87]: https://github.com/HPCBio/dada2-rs/issues/87
[124]: https://github.com/HPCBio/dada2-rs/issues/124
