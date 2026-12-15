# `learn-errors`

Fit an error model from FASTQ or derep/sample JSON files.

```bash
dada2-rs learn-errors derep/*.json.gz --threads 24 -o err.json
```

Reads one or more FASTQ files (dereplicated on the fly) or pre-computed
derep/sample JSON files (`.json` / `.json.gz`, as written by `derep` and
`sample`), accumulates them up to `--nbases` total bases, then iteratively runs
the DADA2 algorithm and re-fits the chosen error model until self-consistency.

Output is a JSON object with three flat 16 × nq matrices:

| Field | Meaning |
|---|---|
| `trans` | accumulated transition counts |
| `err_in` | error rates used in the final DADA run |
| `err_out` | error rates estimated from `trans` |
| `input_quality` | the quality-score check below: detected levels, `is_binned`, warnings issued |

`dada` consumes `err_out` by default.

!!! warning "Cross-sample diversity: `--nbases` accumulates whole samples"
    Files are taken **whole** — in the supplied order, or shuffled with
    `--randomize` — and each contributes all of its bases until the running
    total reaches `--nbases`. Reads are never subsampled *within* a file.

    With modern deep runs a single sample can supply the entire budget (400k
    reads × 250 bp = 100M bases = the default), so the error model may be
    learned from the diversity of just one or a few samples. `--randomize` only
    shuffles which samples are drawn first; it does not guarantee representation
    across the run.

    Raise `--nbases`, pass a hand-picked set of inputs, or pre-`sample` each
    file to spread learning across samples. Tracked in
    [issue #68](https://github.com/HPCBio/dada2-rs/issues/68). For what is
    known about choosing training samples, see
    [Choosing the error-model training set](../error-model-training.md).

## Input

**`<INPUT>...`** — FASTQ (`.fastq` / `.fastq.gz` / `.fq` / `.fq.gz`) or
derep/sample JSON (`.json` / `.json.gz`) files.

**`--phred-offset`** — 33 for Sanger / Illumina 1.8+, 64 for Illumina 1.3–1.7.

## Error model

### Sampling

**`--nbases`** (default 1e8) — stop after accumulating at least this many total
bases. See the caveat above; the model is not necessarily converged at the
default, and moving `--nbases` can shift the fit more than a `--kdist-cutoff`
change does. See
[learn-errors --nbases convergence](../findings/learn-errors-nbases-convergence.md).

**`--randomize`** — process input files in random order. Shuffles sample order
only.

**`--seed`** — RNG seed for reproducible `--randomize`.

### Fitting function

**`--errfun`** (default `loess`) — one of `loess`, `noqual`, `binned-qual`,
`pacbio`, `external`.

`loess` vs R DADA2: the native Rust LOESS now matches R's `loess()` to
double-precision round-off on **both** surfaces — ~1e-14 or better in every
regime `dev/loess-oracle` tests, including the sparse-quality case
(issues #213, #215, #217). Since #205 the default surface is `interpolate`,
which is what R's `loessErrfun` uses, so a stock `learn-errors` run now agrees
with R's error model without any extra flags.

Use `--loess-surface direct` for the historical behaviour. Direct is equally
exact against `loess(surface = "direct")` — but R DADA2 never calls that, so
it differs from R by the whole direct-vs-interpolate gap: on a 95-sample
pooled PacBio run that was the largest remaining term in the error model
(median 1.088e-03 between surfaces, versus 2.599e-04 for the k-mer screen).

For bit-for-bit parity with R's `loessErrfun`:

```bash
dada2-rs learn-errors ... \
  --errfun external \
  --errfun-cmd "Rscript examples/external_errfun/loess_reference.R"
```

See [issue #14](https://github.com/HPCBio/dada2-rs/issues/14) for the full
decomposition, and [the LOESS findings
page](../findings/loess-error-model-correctness.md) for why the error model is
worth this much attention.

To skip fitting entirely and use a model R has **already** learned, convert it
with [`learnerrors_to_dada2rs.R`](../scripts/pipeline-helpers.md#learnerrors_to_dada2rsr)
and pass the result to `dada --error-model`.

Both routes, the wire contract for writing your own script, and the caveats are
in [Using an external error
model](../walkthroughs/external-error-models.md).

Use `binned-qual` on NovaSeq/NextSeq-style data where Phred scores are collapsed
to a handful of levels — `summary --report` will tell you whether that is the
case. See [Binned quality scores](../findings/binned-quality.md).

!!! warning "A built-in errfun that does not fit the input warns"
    Before learning, the input's quality scores are checked against
    `--errfun` ([#98](https://github.com/HPCBio/dada2-rs/issues/98)):

    | Warning key | Fires when |
    |---|---|
    | `binned-input` | input is binned and `--errfun` is `loess` or `pacbio` |
    | `pacbio-no-q93` | `--errfun pacbio` and the highest quality is not Q93, so the plain LOESS fallback is used (R's `PacBioErrfun` says this too) |
    | `unbinned-input` | `--errfun binned-qual` and the input is not binned |

    These are warnings, not errors: the model is still fitted, so a mismatch
    can be run on purpose. `external` and `noqual` are never warned about.
    The keys issued are recorded under `input_quality.warnings`.

    Binned detection reads only single-read uniques, whose quality sum is the
    raw read's quality vector; multi-read uniques are averaged and smear
    between bins. It applies `summary`'s rule (2–8 distinct values), so the two
    agree. With no single-read uniques, `is_binned` is `null` and nothing is
    judged. On binned Illumina the mismatch changes the final table
    ([NovaSeq](../findings/binned-quality-illumina-novaseq.md)); on PacBio HiFi
    chimera removal hides it
    ([PacBio](../findings/binned-quality-error-model.md)).

**`--pseudocount`** (default 1.0) — added to each transition total. Only used
with `--errfun noqual`.

**`--binned-quals`** — comma-separated anchor quality values for piecewise-linear
interpolation: the run's actual bins, e.g. `2,11,25,37` for NovaSeq. Only used
with `--errfun binned-qual`. The fitted curve kinks at each anchor and is flat beyond the outer
ones; the [Illumina binned walkthrough](../walkthroughs/walkthrough-illumina-binned.md#4-learn-the-error-model)
shows what that looks like.

!!! tip "Observed bins can be narrower than the instrument's documented ones"
    `summary --report` tells you which quality values are *present in your data*,
    which is not necessarily the scheme the vendor documents. NovaSeq is
    documented as binning to **2, 11, 25, 37**, but the Q2 tail is routinely
    removed by trimming or `--trunc-q`, so a trimmed dataset commonly shows only
    **11, 25, 37**.

    Either set works. An anchor with no observations **below or above** the
    observed range contributes nothing — the interpolation segment that would
    need it is skipped and the values beyond the lowest or highest *observed*
    anchor are flat-filled, so on one NovaSeq soil dataset `2,11,25,37` and
    `11,25,37` produce **bit-identical** error matrices.

    Two things are errors, not warnings:

    - a quality score outside the anchors (the same in R);
    - an anchor **inside** the observed range with no observations at all.
      Every segment touching it is skipped, so the model has no rate there.

    Mis-stated bins rarely leave an anchor completely empty. Transitions are
    indexed by each unique's *mean* quality, so binned reads leave mass spikes
    at the true bins and a thin smear of averaged qualities between them, and
    a wrong anchor lands in the smear. It still fits, from a handful of
    transitions, and the model is badly wrong: on NovaSeq 16S, `2,12,23,37`
    put more than half the error rates at the `1e-7` floor. R builds the same
    model silently. dada2-rs warns, once per run, when an anchor holds less
    mass than a non-anchor quality within two of it, and names both
    ([#263](https://github.com/HPCBio/dada2-rs/issues/263)). Treat that warning
    as a wrong bin set. To fit a deliberately different scheme, use
    `--errfun external`.

**`--errfun-cmd`** — command to invoke for `--errfun external`. Whitespace-split
into argv; the trans-input and err-output file paths are appended as the final
two arguments. Both files use R's
`read.table(..., row.names = 1, header = TRUE, check.names = FALSE)` layout.
See [Using an external error model](../walkthroughs/external-error-models.md)
for the contract and the shipped reference scripts, and
[`plot_errors.R`](../scripts/plotting.md#plot_errorsr) for visualising the
result.

### LOESS knobs

**`--loess-surface`** (default `interpolate`) — `interpolate` or `direct`.
`interpolate` fits the local polynomial at kd-tree vertices and blends between
them with cubic Hermite, which is what R's `loess()` does by default and
therefore what `loessErrfun` produces. `direct` evaluates the polynomial at
every query point. Applies to `--errfun loess` and `--errfun pacbio` only.
What is and is not ported from R's `loess()` is listed in [LOESS: what is
ported from R](../findings/loess-r-coverage.md).

**`--loess-cell`** (default 0.2) — maximum fraction of observations per
kd-tree cell, R's `loess.control(cell=)`. Interpolate surface only.

**`--loess-max-rate`** (default 0.25) / **`--loess-min-rate`** (default 1e-7) —
the clamp applied to fitted off-diagonal rates, matching R's post-fit step
(`errorModels.R:53-56`). Unaffected by the surface. Apply to `loess`, `pacbio`,
`noqual` and `binned-qual`; ignored by `external`. Set to `1.0` / `0.0` to
disable.

!!! note "`--loess-preset` is deprecated"
    It was a bundle over the four knobs above, with `default` selecting
    `direct` and `r-dada2` selecting `interpolate`. Since #205 `interpolate`
    is the default, so `--loess-preset r-dada2` is redundant and
    `--loess-preset default` is a confusing name for the non-default surface.
    The flag still works and maps to `--loess-surface`, but warns. Use
    `--loess-surface direct` in place of `--loess-preset default`.

**`--max-consist`** (default 10) — maximum self-consistency iterations, R's
`MAX_CONSIST`.

A run that reaches the limit without converging prints a warning, with or
without `--verbose`. The warning says which of two cases it is:

- **The fit stopped improving** at some iteration, and each iteration since
  has moved the rates by about the same small amount. That is a few clusters
  called differently from one round to the next. More iterations would not
  change the model by more than the warning reports. Allowed to run on, such a
  fit usually ends in a repeat that R's test counts as converged.
- **The fit was still changing** at the last iteration. Raising
  `--max-consist` lets it settle.

The model JSON records the change at every iteration (`change_per_iteration`:
the largest and the base-weighted relative change in the rates, in percent)
and, when the loop stopped at the limit on a level fit, the iteration it
levelled off at (`stalled_from`). [`plot_error_iterations.R`](../scripts/plotting.md#plot_error_iterationsr)
plots the same thing from `--diag-dir`. R's `learnErrors` says only
"Self-consistency loop terminated before convergence", and only when verbose.

## Denoising

These mirror R's `setDadaOpt()` surface and apply to the `dada` runs performed
inside each self-consistency iteration; see the
[parameters page](../parameters.md) for the equivalency table and the
[`dada` page](dada.md#denoising) for what each one does.

One default differs from `dada`: **`--omega-c` defaults to 0 here**, matching R
DADA2's `learnErrors()`, which hard-codes `OMEGA_C = 0` in its internal `dada()`
calls and so overrides the standard `dada()` default of 1e-40. Error inference
should not merge by abundance p-value. Pass `--omega-c 1e-40` to use the
standard value instead.

## Alignment

Identical in meaning to [`dada`'s alignment flags](dada.md#alignment):
`--band` (default 16), `--gap-p` (−8), `--homo-gap-p` (falls back to `--gap-p`),
`--match` (5), `--mismatch` (−4), `--align-backend`.

## Screening

Identical in meaning to [`dada`'s screening flags](dada.md#screening):
`--kdist-cutoff` (default 0.42), `--kmer-size` (default 5), `--no-kmer-screen`.

Note that the cutoff used here and the one used for denoising can be set
independently, and that decoupling them is the safe way to speed up denoising —
see [KDIST cutoff decoupling](../findings/kdist-cutoff-decoupling.md).

## Performance

**`--threads`** (default 1) — threads for parallel sample processing. Does not
affect results.

**`--batch-align`** (default true) — as in [`dada`](dada.md#performance).

## Output

**`--output` / `-o`** — write JSON here instead of stdout.

**`--compact`** — minified JSON instead of pretty-printed.

**`--compress-level`** (default 5) — gzip level for `.gz` output, 1 (fastest)
to 9 (smallest). See [compressed output](index.md#compressed-output).

## Diagnostics

**`--verbose`** — per-iteration progress to stderr.

**`--diag-dir`** — directory for per-iteration cluster diagnostics
(`iter_001.json`, …). Each file holds cluster counts and a birth-type breakdown
per sample for that iteration, plus that iteration's `trans`, `err_in` and
`err_out` in the same layout as the model JSON. The model JSON keeps only the
last iteration, so these files are where a fit that cycles without converging
can be followed: `scripts/plot_error_iterations.R` plots the change from one
iteration to the next, and `scripts/plot_errors.R` plots any one of them.
Created if absent.

**`--cluster-trace-dir`** — directory for full per-iteration cluster traces
(`cluster_iter_NNN_sample_NNN.json`). Each file describes the full cluster
structure for one sample at one iteration: cluster centers, members with their
hamming distance, λ, expected reads, and abundance p-value, plus the `err`
matrix used for that iteration. See `examples/cluster_trace/` for plotting
scripts.

**`--trace-no-members`** — omit the per-cluster `members` array from trace
files, emitting only centers and birth metadata. Reduces trace size ~10×.

**`--trace-min-abund`** (default 1) — only include trace members at or above
this abundance.

**`--metrics-json`** — write run metrics (JSON) to this file: wall time per
pass of the learn loop, and each sample's `dada` metrics per pass. Cheap enough
to leave on. **`--metrics-attribution`** adds per-comparison timings and slows
the run. Since #236 `--verbose` no longer switches those timers on. See
[run metrics](metrics-json.md).

## Experimental

Identical in meaning to [`dada`'s experimental flags](dada.md#experimental):
`--screen-backend`, `--minimizer-k`, `--minimizer-w`, `--screen-audit`,
`--wfa-max-edits`, `--end-model`, `--gap-open-p`.

**`--indel-rates-out`**, **`--indel-history`**, **`--indel-max-iter`** (default
10), **`--indel-fit-cmd`**, **`--hp-ceiling`**, **`--indel-pair-window`**,
**`--indel-end-zone`** —
learn rates for `dada`'s experimental indel-aware λ
([#291](https://github.com/HPCBio/dada2-rs/issues/291)). Learning is staged:
the substitution model is learned first exactly as without these flags, so the
error-model JSON is unchanged, and then held fixed while a second loop learns
the indel rates. Its iteration 0 tabulates indels against the
substitution-only partition; each later iteration denoises the training
samples with the rates from the one before and re-tabulates, stopping when the
tables repeat a previous iteration exactly (as the substitution loop does) or
after `--indel-max-iter`.

Each iteration fits rates from its tables. By default the fit pools each
quality with its neighbours until it holds 20 events, per insertion context
(novel or run-lengthening) and per centre run length for deletions.
`--indel-fit-cmd` hands the fit to a command instead, as `--errfun-cmd` does for
substitutions: the paths of the counts (the `--indel-opportunities` layout) and
of the rates it must write (`table`, `key`, `rate`) are appended.
[`examples/external_indel_fit/indel_gam.R`](https://github.com/HPCBio/dada2-rs/tree/main/examples/external_indel_fit)
fits penalised GAMs with R's mgcv, the best fit on #291's held-out comparisons.

`--indel-rates-out` receives the final fitted rates, the input for
`dada --indel-rates`, with the fit recorded as `# indel_fit`.
`--indel-history` receives every iteration's tables, one
`iter<N>` per `sample` value, with a `#` line per iteration giving its cluster
count and the largest relative change in a fitted rate;
[`plot_indel_errors.R --sample iter<N>`](../scripts/plotting.md#plot_indel_errorsr)
plots any one of them. The model settings mean what they do on
[`dada`](dada.md#experimental) and should match the ones the rates will be used
with.

## See also

- `errors-from-sample` — fit a model from a single pre-sampled input
- [Binned quality scores](../findings/binned-quality.md)
- [learn-errors --nbases convergence](../findings/learn-errors-nbases-convergence.md)
