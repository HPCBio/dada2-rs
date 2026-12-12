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
