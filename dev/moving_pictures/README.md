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

`run_pilot.sh <step>` writes under `$DATA/pilot/`. Filtering (`filter`) copies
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
  (#319) better than a lane effect. Subsampling lane 4 to lane 3's depth and
  refitting would test that.
