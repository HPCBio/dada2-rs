# PacBio binned FASTQ workflow

Revio and Kinnex HiFi reads use seven quality values, `{3, 10, 17, 22, 27, 35, 40}`,
instead of the Q1–Q93 range written by SequelIIe. For these reads, fit the error model with
`--errfun binned-qual` on those seven values instead of `--errfun pacbio`.
Everything else matches the [PacBio HiFi workflow](walkthrough-pacbio.md),
including the alignment settings (`--band 32 --kmer-size 7`).

`--errfun binned-qual` is R DADA2's `makeBinnedQualErrfun()` and gives R's
error model to the last bit from the same transition counts
([#120](https://github.com/HPCBio/dada2-rs/issues/120)).

The commands and counts below come from four samples of the ATCC MSA-1003 mock
community sequenced as Kinnex 16S on a Revio, about 60,000 reads each.

## 1. Confirm the qualities are binned

```bash
dada2-rs summary raw/sample.fastq.gz --report -o sample.summary.json
```

```text
=== FASTQ quality metrics: Sample_12 ===
total sequences:   65195
read length:       1503 cycles
quality range:     Q3–Q40 (7 distinct values)
binned:            yes (7 levels: 3, 10, 17, 22, 27, 35, 40)
```

!!! warning "Check the observed bins against the documented ones, run by run"
    Pass the values **present in your data**. They can be fewer than the seven
    Revio documents, and they can differ between runs: one run may carry a
    few Q3 calls that another lacks.

    - An anchor beyond the observed range is ignored, so listing a
      documented end bin that a run lacks, such as Q3, does not change its
      model.
    - A quality value outside the anchors stops `learn-errors` with an error.
    - An anchor inside the observed range with no observations at all is
      also an error: the model would have no rate there.

    When you combine runs, run `summary --report` on each and pass the union
    of the observed values. A run with only a few calls in a bin gets that
    bin's rates from those few observations; `scripts/plot_errors.R` shows how
    much data sits at each quality.
    On NovaSeq, Q2 calls in 1% of reads barely changed the table
    ([measurement](../findings/errfun-r-parity.md#a-few-q2-calls-barely-move-a-novaseq-run));
    this has not been measured on PacBio.

A SequelIIe run reports `binned: no` and up to 93 distinct values; use the
[PacBio HiFi workflow](walkthrough-pacbio.md) for those.

## 2. Remove primers, orient, and filter

As in the [PacBio HiFi workflow](walkthrough-pacbio.md#1-remove-primers-orient-and-filter):

```bash
dada2-rs remove-primers raw/sample.fastq.gz \
  --fout filtered/sample.fastq.gz \
  --primer-fwd AGRGTTYGATYMTGGCTCAG \
  --primer-rev RGYTACCTTGTTACGACTT \
  --trim-fwd --trim-rev --orient \
  --min-len 1000 --max-len 1600 \
  --max-n 0 --max-ee 2 --trunc-q 0 \
  --compress -o filtered/sample.json
```

Check first with `primer-summary --fwd raw/sample.fastq.gz --primer
27F=AGRGTTYGATYMTGGCTCAG --primer 1492R=RGYTACCTTGTTACGACTT`. Kinnex reads
are segmented from concatenated arrays, and some deliveries have the primers
already removed. That was the case for these four samples: `remove-primers`
discarded every read, so they were filtered with `filter-and-trim` and the
same length and quality options instead.

## 3. Learn the error model

```bash
dada2-rs learn-errors filtered/*.fastq.gz \
  --errfun binned-qual --binned-quals 3,10,17,22,27,35,40 \
  --band 32 --kmer-size 7 \
  -o errors_binned.json --verbose
```

On these four samples the model converged in 4 rounds, and `input_quality`
records the seven bins with no warnings.

**Nearly all of the fit comes from one quality value.** 98.9% of the
observations in `trans` sit at Q40. The matrix has 32 populated quality
columns, not 7, because dereplication averages the qualities of the reads in
each unique sequence and those averages fall between the bins. That is
expected, and it does not mean binned-quality detection failed; see
[Binned quality on PacBio](../findings/binned-quality-error-model.md#the-error-model-is-fit-almost-entirely-from-one-quality-value).

`--errfun pacbio` on this input prints two warnings and falls back to plain
LOESS:

```text
[learn-errors] WARNING: the input's quality scores are binned (7 levels: 3,10,17,22,27,35,40), but --errfun pacbio fits a smooth curve through them and misestimates the rates between bins. ...
[learn-errors] WARNING: the max quality score of 93 was not detected (max is Q40), so --errfun pacbio skips its Q93 model and fits plain LOESS, the same as --errfun loess.
```

## 4. Denoise and build the table

```bash
dada2-rs dada filtered/sample.fastq.gz \
  --error-model errors_binned.json \
  --band 32 --kmer-size 7 \
  -o dada/sample.json --verbose

dada2-rs make-sequence-table dada/*.json -o seqtab.json
dada2-rs remove-bimera-denovo seqtab.json --method consensus -o seqtab_nochim.json
```

The four samples give 62 ASVs before chimera removal and 53 after, with 99.99%
of reads kept.

## How much the errfun choice matters here

On PacBio HiFi, using `pacbio`/`loess` instead of `binned-qual` changes the
error model but has little effect on the final table. On 237 Revio samples,
chimera-free ASV counts with the two errfuns were within 0.7% of each other, and
read retention was identical to two decimals. Binning itself also cost
nothing on the MSA-1003 mock: SequelIIe reads re-binned to Revio's seven
values recovered the same 43 of 52 truth alleles as the full-range reads.
This result does not carry over to Illumina, where the same mismatch reaches
the final table; see [Binned quality scores](../findings/binned-quality.md)
and the [Illumina binned workflow](walkthrough-illumina-binned.md).
