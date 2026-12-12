# Moving Pictures (QIIME 2 tutorial data)

A small local testbed for error-model representativeness (#105). Thirty-four
samples from four body sites (gut, left palm, right palm, tongue) are denoised
as one run, as in the QIIME 2 tutorial. Single-end 152 nt GAIIx reads (2009).
Nothing here is installed or part of the CLI.

The sample-ID prefix `L<n>` is the GAIIx lane, and body site follows lane:
gut = 1, left palm = 2, right palm = 3 and 4, tongue = 5 and 6. A difference
between sites under one shared model is real for the run, but its cause can be
the site or the lane. Lanes 3 vs 4 and 5 vs 6 compare lanes within one site.

| Path | Purpose |
| --- | --- |
| `run_pilot.sh` | Pilot steps for #105 (filter, then error models), one per subcommand |
| `summarize_pilot.py` | Per sample, per model: failed reads (`--failed-uniques`) and ASVs; group-by-model matrices |
| `subsample_fastq.py` | Seeded subsample of N reads from a FASTQ (fewer reads → copied whole) |
| `model_rates.py` | learn-errors models vs a reference: transition-weighted rate ratio per quality band |
| `sample_deviance.py` | Arm A: per-sample observed vs expected substitutions (O/E, by quality band) and multinomial deviance from `dada --aux-outputs` |
| `demux_emp_single.py` | Split the EMP sequence + barcode FASTQs into per-sample FASTQs by exact barcode match; `--lane-from-id` drops reads whose header lane differs from the sample's `L<n>` |

## Demultiplexing

```sh
D=~/projects/hpcbio/dada2-rs-data/moving-pictures
python3 dev/moving_pictures/demux_emp_single.py --metadata $D/sample-metadata.tsv \
    --seqs $D/sequences.fastq.gz --barcodes $D/barcodes.fastq.gz \
    --lane-from-id --out $D/demux
```

Of 302,581 reads, 261,660 are kept, 2,218 are dropped as wrong-lane (barcodes are
reused across lanes in the full study), and 38,703 have no exact barcode match.

## Pilot runs

`run_pilot.sh <step>` writes under `$DATA/pilot/`. `LEARN_OMEGA_C=1e-40` makes
`learn` and `depth` fit at dada's OMEGA_C, suffixing model names `_oc1e-40` (#440). Filtering (`filter`) copies
the tutorial's q2-dada2 settings: 120 nt, trunc-q 2, max-ee 2, max-n 0. GAIIx
B-tails (Q2 to the end of the read) start before base 120 in 38% of reads, so
62% of reads survive overall. Survival differs by group: gut 0.78, tongue
0.68–0.71, right palm 0.55–0.58, left palm 0.44. Each pair of lanes from one site
agrees to within 0.03.

`learn` fits nine models: all samples, each site, and lanes 3–6 alone. `denoise`
runs every sample under every model with `--failed-uniques`. Results from
2026-12-12, error rates as a read-weighted geometric mean against the `all`
model at Q35–40, where most bases sit:

| Training set | Q35–40 rate vs `all` | Effect on ASVs per sample |
| --- | --- | --- |
| gut, tongue, lanes 5/6 | 0.48–0.67× | most ASVs |
| lane 4 (right palm, deep) | 1.21× | close to `all` |
| left palm, right palm | 1.60–1.90× | fewer |
| lane 3 (right palm, ~2k reads/sample) | 3.16× | fewest: right palm L4 168 vs 179 under `all` |

- The failed-read fraction depends on the sample group (0.5% gut and tongue,
  7% right palm lane 3) and hardly on the model. Within a group it moves by at
  most 0.5 points, and the higher-rate models fail slightly *fewer* reads.
- A sample's own-site model is not better than the others: no diagonal appears.
  The training set changes every group the same way (more or fewer ASVs).
- Lanes 3 and 4 hold one site but differ 2.6× in rate. Lane 3 is shallow, so
  this fits lumped variants inflating the fit on shallow, diverse samples
  (#319) better than a lane effect. The `depth` step tests it below.

### Depth per sample drives the fitted rate

`depth` subsamples every sample of a group to 1k, 2k or 4k filtered reads
(5 seeds each) and refits. Lane 3 samples hold 951–1,344 filtered reads and
lane 5 samples 1,793–2,539. Q35–40 rate vs the `all` model, median over seeds
[range]:

| Group | 1k/sample | 2k/sample | 4k/sample | full |
| --- | --- | --- | --- | --- |
| gut, lane 1 | 1.62 [1.55–1.74] | 1.12 | 0.78 | 0.55 (~8k) |
| right palm, lane 3 | 3.53 [3.44–3.63] | — | — | 3.16 (~1.2k) |
| right palm, lane 4 | 3.92 [3.73–4.26] | 2.89 | 1.99 | 1.21 (~9.6k) |
| tongue, lane 5 | 0.92 [0.85–0.97] | — | — | 0.67 (~2k) |
| tongue, lane 6 | 1.07 [0.93–1.19] | 0.75 | 0.58 | 0.48 (~6.9k) |

- In every group the fitted rate falls as depth per sample rises, and it has not
  levelled off at the full depth (~10k). The `all` reference is itself a
  depth-inflated fit; the ratios are relative.
- At matched depth, each site's two lanes agree: right palm 3.53 vs 3.92 at
  1k, tongue lane 5 full (0.67, ~2k) vs lane 6 at 2k (0.75). Depth accounts
  for the within-site lane gap (3.16 vs 1.21, 0.67 vs 0.48).
- Sites still differ at matched depth: at 1k per sample right palm is ~2.4×
  gut and tongue ~0.6× gut. Between sites this is site *or* lane, but the
  within-site lanes agreeing points to the community, not the lane.
- Not matched: total training reads (lane 4 at 1k = 3k reads, lane 3 = ~6k).
  Lane 4 has less data and a slightly higher rate, so this does not explain
  the result away.

### Per-sample fit (arm A)

The `aux` step runs `dada --aux-outputs` one sample at a time, and
`sample_deviance.py` compares each sample's transition counts with the model.
O/E is observed / expected substitutions: below 1 means the model predicts more
errors than the sample shows.

The statistic is checked two ways. With `OMEGA_C=0` the per-sample counts sum
to the `all` model's `trans` exactly, and pooled O/E is 1.05, the LOESS
residual. And every model scores near 1 on its own training group (gut 1.09,
left palm 1.05, lane 3 1.03, lane 6 1.05) but far from 1 on others.

**learn-errors fits with OMEGA_C = 0** (as R's `learnErrors` does), so the fit
counts reads that `dada` (OMEGA_C 1e-40) then leaves uncorrected. Here those
reads are ~2% of reads but carry 60.7k of the fit's 173.8k substitutions
(35%). Per sample, the share of substitutions in failed reads runs 0.08–0.65.

Pooled O/E per group under the shared `all` model [per-sample range]:

| Group | OMEGA_C = 0 (as fitted) | OMEGA_C = 1e-40 (reads dada keeps) |
| --- | --- | --- |
| gut, lane 1 | 0.77 [0.55–1.04] | 0.67 [0.49–0.88] |
| left palm, lane 2 | 1.61 [0.63–2.96] | 0.86 [0.50–1.56] |
| right palm, lane 3 | 2.77 [0.86–4.94] | 1.25 [0.68–2.28] |
| right palm, lane 4 | 1.14 [0.71–1.47] | 0.74 [0.55–0.91] |
| tongue, lane 5 | 0.67 [0.56–0.78] | 0.48 [0.43–0.54] |
| tongue, lane 6 | 0.51 [0.46–0.58] | 0.43 [0.42–0.45] |

- The shared model fits no group: it sits between palm, which shows more
  substitutions than predicted, and tongue and gut, which show fewer.
- Per-sample O/E follows the failed-read fraction (Spearman 0.89) far more
  than depth (−0.42). The palms' excess is mostly in reads dada will not
  correct, likely real variants too shallow to become ASVs (#319). On the reads
  dada keeps, the shared model overestimates errors for every group except
  right palm lane 3, by up to 2.3× (tongue lane 6).
- Circularity is small here. With the partition held fixed, gut under the
  lane 3 model would sit at 0.77 / 3.16 ≈ 0.24; it is 0.28, so the inflated
  model's extra merging hides ~15% of the misfit.
- Despite these misfits, denoising outcomes hardly move between models (see
  above): failed reads are flat and ASVs shift by ±7%.

### Fitting at dada's OMEGA_C (#440)

`LEARN_OMEGA_C=1e-40` leaves the reads dada will not correct out of the fit.
Q35–40 rate against the default `all` model, default → 1e-40. Depth columns
are medians over 5 seeds:

| Group | 1k/sample | 2k | 4k | full |
| --- | --- | --- | --- | --- |
| gut, lane 1 | 1.62 → 1.03 | 1.12 → 0.77 | 0.78 → 0.56 | 0.55 → 0.43 |
| right palm, lane 3 | 3.53 → 1.24 | — | — | 3.16 → 1.17 |
| right palm, lane 4 | 3.92 → 1.43 | 2.89 → 1.14 | 1.99 → 0.91 | 1.21 → 0.66 |
| tongue, lane 5 | 0.92 → 0.48 | — | — | 0.67 → 0.41 |
| tongue, lane 6 | 1.07 → 0.58 | 0.75 → 0.49 | 0.58 → 0.42 | 0.48 → 0.36 |

- Every fit converges in 5–6 iterations (128 of 128 converged), so the
  feedback the issue worried about does not appear here.
- The shared model's rate drops to 0.55×. The spread across the nine models
  narrows from 6.6× to 3.3×, and the lane 3 vs lane 4 gap from 2.6× to 1.8×.
- Depth still matters but less: lane 4 falls 3.2× from 1k to full by default,
  2.2× at 1e-40. At 1k per sample right palm is 2.4× gut by default, 1.4× at
  1e-40.
- Denoising barely moves. Failed reads are unchanged, and ASVs per sample rise
  1–3%. Shared model, default vs 1e-40: 96–99% of ASVs found by both, and
  ≥99.4% of reads in shared ASVs. That is the same size of change as swapping
  in the gut-only model (95.6–98.7%), and half that of the lane 3 model
  (93–94%).
