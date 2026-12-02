# Pseudo-pooling: stream samples, don't cache them

**Verdict:** caching every sample's uniques across both rounds of
`dada-pseudo` (`--cache-samples`) saves **2.8%** of `dada` wall and costs
**+249%** peak memory. R shows the same pattern (−7.6% to −9.0% wall, +420%
memory). Streaming, which re-reads each sample in round 2, is the default, and
`--cache-samples` stays as an opt-in for runs that are short on time and have
memory to spare ([#22](https://github.com/HPCBio/dada2-rs/issues/22), closed).

Setup: v0.1.1-era `main` (June 2026), PacBio HiFi (93 samples), k=5, one
exclusive-node run per arm, `--sample-jobs 1` on dada2-rs to match R's one
sample at a time. Only the `dada` step is compared; the other steps run on
identical inputs. Each stack's streaming run is its baseline.

| Stack | Mode | `dada` wall (s) | `dada` peak | Δ wall | Δ peak |
|---|---|---:|---:|---:|---:|
| dada2-rs | streaming (default) | 2092.4 | 2.34 GB | — | — |
| dada2-rs | cached | 2033.5 | 8.18 GB | **−2.8%** | **+249%** |
| R-split | streaming | 3737.8 | 2.86 GB | — | — |
| R-split | cached | 3454.6 | 14.86 GB | **−7.6%** | **+420%** |
| R-single | streaming | 3735.1 | 3.02 GB† | — | — |
| R-single | cached | 3400.4 | 15.69 GB† | **−9.0%** | **+420%** |

`†` R-single runs the whole pipeline in one process, so its peak RSS is
process-wide. The `dada` phase dominates it.

- **Round 2 needs each sample's uniques again, so caching looks free.** It is
  not: holding every sample resident to avoid one re-read costs far more memory
  than the re-read costs time.
- **dada2-rs's cache is the smaller one** (8.18 GB against R's 14.86 GB).
  Streaming against streaming, dada2-rs is also leaner and faster (2.34 GB /
  2092 s against 2.86 GB / 3738 s).

The R arms here are R's own equivalent: dereplicating every sample up front and
passing the list to `dada()`, against passing file paths.
