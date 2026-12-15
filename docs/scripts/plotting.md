# Plotting scripts

Four R scripts that render dada2-rs JSON into the figures DADA2 users know.
All take one or more JSON files and write a PDF, and all answer `--help`; see
[conventions](index.md#conventions) for the shared flags.

## `plot_quality_profile.R`

The **first thing to run on a new dataset** — R's `plotQualityProfile()`, and
the step the DADA2 SOP opens with. A heatmap of cycle × quality with per-cycle
mean, quartile and cumulative-read lines, from which you choose truncation
length and `maxEE`.

```bash
dada2-rs summary reads.fastq.gz -o sample.json
Rscript scripts/plot_quality_profile.R --out=quality.pdf sample.json
```

```text
Rscript plot_quality_profile.R [--aggregate] [--out=plot.pdf]
                               [--width=8] [--height=5]
                               summary1.json [summary2.json ...]
```

Defaults to `quality_profile.pdf`. The per-cycle statistics are a direct port
and match R's Mean and Q50 **exactly** on the fixtures.

## `plot_complexity.R`

R's `plotComplexity()`: a per-file histogram of each read's effective
oligonucleotide number — `exp(Shannon entropy)` over its k-mer counts, in
`[1, 4^kmerSize]`. Low-complexity reads are the homopolymer and repeat junk you
may want filtered.

```bash
dada2-rs summary reads.fastq.gz --complexity -o sample.json
Rscript scripts/plot_complexity.R --out=complexity.pdf sample.json
```

Requires `summary --complexity`; without it the input carries no histogram.

One difference from R worth knowing: dada2-rs streams **all** reads and emits a
pre-binned histogram, where R's `plotComplexity()` subsamples via `FastqSampler`.
The script therefore draws the bins it is given rather than recomputing
`geom_histogram()` over raw values. The underlying per-read statistic is
bit-identical to `dada2:::seqComplexity()` on the fixtures.

## `plot_expected_error.R`

Per-position **cumulative** expected error — the running `Σ 10^(-Q/10)` that
`filter-and-trim` thresholds against `maxEE`. Where the curves cross the
reference lines at EE = 2, 3, 5 and 7, reads start being discarded, so this
reads directly as "what will `--max-ee` cost me at each truncation length".

```bash
dada2-rs summary reads.fastq.gz --expected-error -o sample.json
Rscript scripts/plot_expected_error.R --out=ee.pdf sample.json
```

```text
Rscript plot_expected_error.R [--out=plot.pdf] [--linear]
                              [--width=8] [--height=5]
                              summary1.json [summary2.json ...]
```

Log10 y-axis by default; `--linear` switches it. Requires
`summary --expected-error`.

This one has no DADA2 counterpart. It was inspired by Remi Maglione's
`Qual_vs_MaxEE` plot, but is driven by the **true per-read cumulative-EE
distribution** that `summary` aggregates — exact mean, min, max and quartiles —
rather than EE derived from the per-position mean-quality curve, which
understates the tail.

## `plot_errors.R`

R's `plotErrors()`: a 4×4 panel, one per nucleotide transition, of the fitted
error model.

- **points** — observed rate from the transition counts
- **black line** — estimated rate (`err_out`, the fit)
- **dashed line** — nominal rate fed into the final run (`err_in`)
- **red line** — theoretical Phred rate, `(1/3) × 10^(-Q/10)`

```bash
Rscript scripts/plot_errors.R err.json errors.pdf
Rscript scripts/plot_errors.R --help
```

### Beyond `plotErrors()`: weighting by observation mass

The addition worth knowing about. Points can be scaled and coloured by **how
much of the data actually sits at each quality score**, via `--mass=size`,
`colour`, `both` (the default) or `none`.

This matters on [binned quality scores](../findings/binned-quality.md) — NovaSeq,
Revio, i100 — where nearly all the mass sits on three or four Q values and the
visually prominent low-mass points carry almost no weight in the fit. On a
binned dataset the unweighted plot invites you to worry about points the model
barely sees.

### Comparing models

Given two or more models as `LABEL=model.json`, the script draws each model's
fit in its own colour over one model's observed points (`--points-from LABEL`,
default the first). Use it for two error functions or two `learn-errors`
settings on the same data, or for two iterations of one fit: each
`iter_NNN.json` that `learn-errors --diag-dir` writes is a model too. The
nominal (`err_in`) line is drawn for a single model only.

```bash
Rscript scripts/plot_errors.R --out cmp.pdf --calibration cal.pdf \
  --label-sep / --legend-titles "OMEGA_C,errfun" \
  "oc0/binned=oc0/err.json" "oc1e-40/binned=oc1e-40/err.json" \
  "oc0/loess=oc0_lm/err.json" "oc1e-40/loess=oc1e-40_lm/err.json"
```

`--label-sep` splits each label into a colour part and a line-type part, so two
factors can be read at once.

`--calibration FILE` works with one model or several. It plots expected ÷
observed substitutions for each transition and quality score, each model
against its own counts. Expected is the fitted rate times the bases at that
quality score. The caption gives the ratio over all substitutions. On binned
qualities the rate plot cannot show whether a fit matches the quality score
that holds most of the data, because that point lies under the line. The
calibration plot shows it as one large point and how far it is from 1.

Other options: `--out`, `--width`, `--height`, `--title`, and `--nti` / `--ntj`
to restrict which from/to nucleotides are drawn. `--help` lists the full set.


## `plot_error_iterations.R`

How a `learn-errors` fit changes from one self-consistency iteration to the
next, from the `iter_NNN.json` files of
[`--diag-dir`](../commands/learn-errors.md#diagnostics). Late iterations move
the rates by 0.01–1%, which a `plotErrors()`-style log axis cannot show, so the
script plots the changes:

- **heatmap** — one panel per transition, iterations down and quality scores
  across, coloured by each fitted rate's percent difference from the last
  iteration (`--clip`, default ±1%). An oscillating fit shows as stripes that
  alternate in sign from row to row.
- **trace** — per iteration, the largest change in any rate and the mean
  change weighted by bases, on a log axis. A fit that has stopped improving
  levels off instead of falling. `--mark` (default 10, R's `MAX_CONSIST`)
  draws a line at the iteration limit a production run used.

The subtitle says how the loop ended: a fixed point, a cycle and its length,
or the iteration limit. Quality scores with no observed bases are left out.

```bash
dada2-rs learn-errors reads/*.fastq.gz --max-consist 30 --diag-dir diag/ -o err.json
Rscript scripts/plot_error_iterations.R diag/ iterations.pdf
```

A PDF gets both plots, one per page; other formats write
`<stem>_heatmap.<ext>` and `<stem>_trace.<ext>`. Any single iteration file is
also a model for [`plot_errors.R`](#plot_errorsr).

## `plot_indel_errors.R`

The indel counterpart of `plot_errors.R`, for the experimental indel-aware λ
([#291](https://github.com/HPCBio/dada2-rs/issues/291)). It plots the observed
rates in the table that
[`dada --indel-opportunities`](../commands/dada.md#diagnostics) writes, as a
three-page PDF:

1. **Insertions:** rate per base by the inserted base's quality, one panel for
   bases matching neither neighbour and one for bases lengthening a homopolymer
   run.
2. **Deletions:** rate per centre base by the lower quality of the read bases
   either side, one panel per centre run length (1–4, 5+).
3. **Indel lengths:** read-weighted events by length, deletions negative and
   insertions positive.

Point area scales with the opportunities behind each point, as `plot_errors.R`
weights by observation mass. The dashed red line is the Phred rate, for scale
only.

```bash
dada2-rs dada sample.fastq.gz --error-model err.json -o sample.json \
    --indel-opportunities sample.indel_opp.tsv
Rscript scripts/plot_indel_errors.R sample.indel_opp.tsv indel_errors.pdf
Rscript scripts/plot_indel_errors.R --help
```

`--sample` plots one sample of a multi-sample table; by default rows are summed.
`--overlay A,B` plots several samples on the same axes, coloured by sample. With
a [`learn-errors --indel-history`](../commands/learn-errors.md#experimental)
table, whose samples are the learning iterations, `--overlay iter0,iter3`
shows how the rates moved between the substitution-only partition and the
learned one.
`--fit pooled=rates.tsv,gam=gam_rates.tsv` draws fitted rates
(`learn-errors --indel-rates-out`) as lines over the observed points, one colour
per fit; it cannot be combined with `--overlay`.
