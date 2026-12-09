# Run metrics (`--metrics-json`)

`dada`, `dada-pooled`, `dada-pseudo`, `learn-errors` and `errors-from-sample`
can write a structured record of what a run did and how long each part took:

```bash
dada2-rs dada-pooled derep/*.json.gz --error-model err.json \
  -o dada/ --threads 24 --metrics-json run_metrics.json
```

**This is the only place the attribution detail lives.** `--verbose` used to
print it as ~130 lines of `ns/comp` tables; as of #162 it prints the run's shape
and results and points here instead. The compare attribution and split, map
parallel efficiency, the shuffle phases and scan split, bud redundancy,
p-update churn and the optimisation projections are all here and nowhere else.

## The two measurement levels

Measurement is **separate from verbosity**. `--verbose` decides what is
*printed*; these flags decide what is *measured*. They are separate because the
two cost wildly different amounts. Until #236, `--verbose` also switched on the
`attribution` level; it no longer does, so verbose stderr captures from before
#236 were taken with the per-comparison timers running.

| Level | How to get it | Cost |
|---|---|---|
| `phases` | `--metrics-json <path>` | Effectively free |
| `attribution` | add `--metrics-attribution` | **Slows the run** |

**`phases` is free** and safe to leave on for production runs. It carries the
phase wall times, the store-loop counters, the `screened` / `aligned`
denominators, the resident footprint, screen occupancy, the minimizer index
decision and, for `dada-pooled`, the derep load split and peak RSS. All of these
are a handful of `Instant::now()` calls per bud round, one pass over the raws,
or counters that the store loop already folds in.

**`attribution` is not free.** It adds 2–4 `Instant::now()` calls to *every
comparison*, and comparisons reach 1.4e10 on a diverse pool. It buys `busy`, the
map's parallel efficiency, and the screen / DP / `al2subs` split. `dp_kernel`
includes the traceback; `traceback` is the vectorized kernels' share of it
(zero for gapless, scalar, affine and WFA alignments). Under `--batch-align`,
a batched pair's traceback builds its substitutions itself (#342), so
`al2subs` counts only pairs aligned one at a time and is near zero on a
batched run. Never enable it on a run
whose wall time you intend to report.

`compare.batch` (absent with `--batch-align false`) is collected at every level: the
map's wall time split into `screen_pass`, `prep` (grouping deferred pairs by
length) and `align_pass`, plus `deferred`, `batches`, `single`
(pairs in groups too small to batch) and `mean_fill` (lanes used per batch, of
16). It is the place to read where a batched run's map time goes without the
attribution timers, whose per-raw cost biases `map_parallel_efficiency` low
when the map's per-raw work is small.

`--metrics-attribution` requires `--metrics-json`, so the timers can never run
with nowhere to write.

!!! note "Absent is not zero"
    Fields that a level did not measure are **omitted**, not written as `0.0`.
    `compare.split` is absent at the `phases` level, and `compare.attribution`
    is absent on a single-threaded run, because the serial `b_compare` path
    returns no timing at all. Check `measure_level` before concluding something
    was free.

Measurement never changes results: the ASV output is byte-identical at every
level.

## Shape

```json
{
  "schema_version": 1,
  "measure_level": "phases",
  "wall_seconds": 812.4,
  "placement": { "cpus_allowed": "0-63", "mems_allowed": "0-1", "mempolicy": "bind:0" },
  "pipeline": { "derep": 41.2, "merge": 18.9, "dada": 701.1, "output": 51.2 },
  "runs": [
    {
      "sample": "__pooled__",
      "run":     { "nraw": 2.4e6, "threads": 24, "screen_backend": "kmer", "...": null },
      "phases":  { "compare": 640.2, "shuffle": 48.1, "bud": 9.7, "...": null },
      "compare": { "total": 640.2, "attribution": { "...": null }, "screened": 0, "aligned": 0 },
      "shuffle": { "build": 12.1, "reconcile": 31.8, "move_pass": 2.2, "...": null },
      "footprint": { "nraw": 2400000, "screen_repr": "dense", "...": null },
      "screen_occupancy": { "kmer": { "k": 5, "positional_pct": 87.5, "mean_sharing": 416, "...": null } },
      "index":   { "use_index": true, "...": null }
    }
  ]
}
```

One entry in `runs` per `run_dada` invocation:

- **`dada`** — one per input sample.
- **`dada-pooled`** — exactly one, labelled `__pooled__`, because pooling
  denoises the merged table once. The per-sample output files are slices of that
  single run, not separate runs.
- **`dada-pseudo`** — one per sample for round 2, tagged `"round": 2`. Round 1
  is not collected.
- **`learn-errors`, `errors-from-sample`** — one per sample per pass of the
  learn loop, tagged `"iteration"` (0 is the init pass). Samples are named
  `sample_001`, … in the order the loop used them, the same names as
  `--cluster-trace-dir`. Indel learning is not collected.

The learn commands also write a top-level **`learn`** block: `samples`,
`iterations`, `converged`, `load_seconds` (FASTQ dereplication or JSON
parsing), and `passes`, one per pass:

- **`dada_seconds`** — wall time of the parallel stage, `dada` on every sample
  plus its transition counts.
- **`trans_thread_seconds`** — the transition-count alignments, summed over
  samples.
- **`fit_seconds`** — summing the counts and fitting the error function.

Samples are denoised concurrently, so `runs[]` times overlap: summed over a
pass they are thread time and can exceed that pass's `dada_seconds`.
`trans_thread_seconds` is a sum in the same way.

`pipeline` is present only for the fields the subcommand has. `dada-pooled`
also carries:

- **`derep_detail`** — the load front's `read` (I/O + gunzip), `parse` (serde)
  and `build` time, `mb_per_s`, and the per-sample `min` / `median` / `max`.
  `input_kind` is `json`, `fastq` or `mixed`. FASTQ is a single streaming pass,
  so it has no `read` / `parse`, and its `bytes` are on-disk rather than
  uncompressed. The read vs parse split is how #133 found the front
  format-bound rather than I/O-bound.
- **`peak_rss_mb`** — process high-water RSS after derep+merge, after merge and
  after dada. It is monotonic, so the phase after which it jumps owns the
  memory. This is whole-process; `footprint` is Raw-resident bytes only.
- **`inputs`** — one `{sample, reads, uniques, load_seconds}` per input, in
  input order. Pooled has a single `runs[]` entry for many samples, so this is
  where the per-sample derep counts live. `--verbose` no longer prints the
  unnamed `[derep] N raw -> N unique` lines on this path.

**`placement`** records where the process was allowed to run:
`cpus_allowed` and `mems_allowed` as `/proc/self/status` lists them, and
`mempolicy`, the policy most mappings carry in `/proc/self/numa_maps`
(`default`, `interleave:0-1`, `bind:0`, `prefer:0`). It is absent where `/proc`
is not available, such as macOS. Placement moved NovaSeq timings by a third in
[#360](https://github.com/HPCBio/dada2-rs/issues/360), so compare timings only
between documents with the same placement.

`runs[].screen_occupancy` has a `kmer` or `minimizer` half for whichever screen
the run built (both under `--screen-audit`): per-raw fill against the
positional maximum, and the pooled union and mean sharing (#43). Minimizer
`mean_sharing` counts sketch multiplicity, so it is not `index.mean_posting`.

`schema_version` bumps only when a field changes meaning or disappears; new
fields are added without a bump, so a consumer that ignores unknown keys keeps
working.

## Reading it

```bash
# where did a pooled run's time go?
jq '.runs[0].phases' run_metrics.json

# screen vs align, the question behind thread-count choice
jq '.runs[0].compare.split' run_metrics.json    # needs --metrics-attribution

# batched alignment: wall time per pass, and how full the batches were
jq '.runs[0].compare.batch' run_metrics.json

# did the minimizer index get built, and was the probe right?
jq '.runs[0].index | {use_index, hindsight_disagrees}' run_metrics.json

# is the pooled load front I/O- or format-bound, and which phase set the RSS peak?
jq '.pipeline | {derep_detail, peak_rss_mb}' run_metrics.json

# per-sample derep counts and the slowest-loading input of a pooled run
jq -r '.pipeline.inputs | sort_by(-.load_seconds)[] | "\(.sample) \(.reads) \(.uniques)"' run_metrics.json

# slowest sample in a per-sample run
jq -r '.runs | sort_by(-.phases.compare)[0] | "\(.sample) \(.phases.compare)s"' run_metrics.json

# learn-errors: wall time per pass, then compare time summed per pass
jq -c '.learn.passes[]' run_metrics.json
jq -c '.runs | group_by(.iteration)[] | {it: .[0].iteration, compare: (map(.phases.compare) | add)}' run_metrics.json
```

## Gotchas

- **`phases.loop_total` is not a supertotal.** The initial pre-loop compare is
  counted in `phases.compare` but runs before the loop timer starts, so
  `compare > loop_total` is normal.
- **`compare.attribution.unattributed`** is `total` minus the named parts. A
  large value means a phase is missing from the split, not that the work was
  free.
- **Under `--birth-rule unoise`, `compare.attribution.stored`** counts the
  pairs that updated a read's best centre, since that rule keeps no comparison
  lists. The other `compare` fields mean what they do in the other partitions.
- **A non-empty `run.gates`** means `DADA2RS_*` tuning gates were active, so
  this run is not stock and its timings are not comparable with one that is.
- **Rates are `null`, not `0.0`, when their denominator is zero** — so "not
  measured" stays distinguishable from "measured as free".

## See also

- [`dada`](dada.md) · [`dada-pooled`](dada-pooled.md) · [`dada-pseudo`](dada-pseudo.md) · [`learn-errors`](learn-errors.md)
- [Inside b_compare — screen vs align](../findings/compare-screen-vs-align.md)
- [Thread scaling & memory placement](../findings/thread-scaling-and-placement.md)
