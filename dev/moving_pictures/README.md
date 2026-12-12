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
