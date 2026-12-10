# Illumina binned FASTQ workflow

NovaSeq, NextSeq and i100 instruments write a handful of quality values instead
of the full Phred range. For these runs the error model is fitted with
`--errfun binned-qual`, which interpolates linearly between the quality bins
rather than fitting a LOESS curve through three or four points. Everything
else matches the [Illumina MiSeq workflow](walkthrough-illumina.md).

`--errfun binned-qual` is R DADA2's `makeBinnedQualErrfun()`. On a 30-sample
NovaSeq 16S run, pooled, the dada, merged and chimera-free tables are identical
to R DADA2 1.42.0's ([#120](https://github.com/HPCBio/dada2-rs/issues/120)).

The commands and counts below come from five NovaSeq 6000 soil 16S V3–V4
samples (BioProject PRJNA1504839, 2 × 247 nt).

## 1. Confirm the qualities are binned

```bash
dada2-rs summary raw/sample_R1.fastq.gz --report -o sample_R1.summary.json
```

```text
=== FASTQ quality metrics: SRR39916570_1 ===
total sequences:   80891
read length:       247 cycles
quality range:     Q11–Q37 (3 distinct values)
binned:            yes (3 levels: 11, 25, 37)
```

The `binned:` line gives the bins you will pass to `learn-errors` in step 4.
Two to eight distinct values counts as binned; change the limit with
`--binned-threshold`.

!!! warning "Check the observed bins against the documented ones, run by run"
    The bins to pass are the values **present in your data**, which can be
    fewer than the vendor documents and can differ between runs of the same
    instrument. NovaSeq is documented as binning to 2, 11, 25 and 37, but the
    Q2 bin is often gone after basecalling or trimming, while another run may
    keep a handful of Q2 calls.

    - An anchor outside the observed range is ignored: on these samples
      `2,11,25,37` and `11,25,37` give bit-identical error models.
    - A quality value outside the anchors stops `learn-errors`, for example
      `Input data contains quality score 11 lower than min binned value 25`.
    - An anchor inside the observed range with no observations at all is
      also an error: the model would have no rate there.

    When you combine runs, run `summary --report` on each and pass the union
    of the observed values, so the same `--binned-quals` works for every run.
    A run with only a few Q2 calls then gets its Q2 rates from those few
    observations; `scripts/plot_errors.R` shows how much data sits at each
    quality. On 30 NovaSeq 16S samples, Q2 calls in 1% of reads changed 189
    of 216,000 chimera-free sample × ASV cells, none holding more than 8
    reads ([measurement](../findings/errfun-r-parity.md#a-few-q2-calls-barely-move-a-novaseq-run)).
    `--trunc-q 2` removes Q2 calls entirely. See also the
    [`--binned-quals` tip](../commands/learn-errors.md#fitting-function).

## 2. Check for primers before trimming

```bash
dada2-rs primer-summary --fwd raw/sample_R1.fastq.gz --rev raw/sample_R2.fastq.gz \
  --primer 341F=CCTACGGGNGGCWGCAG --primer 805R=GACTACHVGGGTATCTAATCC \
  --pair 341F,805R --tsv primers.tsv -o primers.json
```

If the primers are present, remove them by sequence before filtering. Some
libraries place them behind heterogeneity spacers of varying length, so a
fixed `--trim-left` cannot remove them correctly:

```bash
cutadapt -g CCTACGGGNGGCWGCAG -G GACTACHVGGGTATCTAATCC \
  -a GGATTAGATACCCBDGTAGTC -A CTGCWGCCNCCCGTAGG \
  -e 0.15 -n 2 --discard-untrimmed --minimum-length 100 \
  -o trimmed/sample_R1.fastq.gz -p trimmed/sample_R2.fastq.gz \
  raw/sample_R1.fastq.gz raw/sample_R2.fastq.gz
```

On these five samples `primer-summary` found no primers, so this step was
skipped. Primers left in place inflate the table with spacer and
degenerate-base variants and can reverse the comparison between errfuns; see
[Reading the prep before the result](../findings/reading-the-prep.md), which
documents this on the same deposit.

## 3. Filter and trim

```bash
dada2-rs filter-and-trim \
  --fwd  trimmed/sample_R1.fastq.gz --filt     filtered/sample_R1.fastq.gz \
  --rev  trimmed/sample_R2.fastq.gz --filt-rev filtered/sample_R2.fastq.gz \
  --sample-name sample \
  --trunc-len 229 226 --max-ee 2 2 --trunc-q 2 --max-n 0 \
  -o filtered/sample.json
```

The filters behave as on full-range data. With a lowest bin of Q11,
`--trunc-q 2` never truncates; set it to a bin value, such as `11`, if you
want truncation. Expected errors are computed from the binned values as they
are.

## 4. Learn the error model

```bash
dada2-rs learn-errors filtered/*_R1.fastq.gz \
  --errfun binned-qual --binned-quals 11,25,37 \
  -o errors_fwd.json --verbose
dada2-rs learn-errors filtered/*_R2.fastq.gz \
  --errfun binned-qual --binned-quals 11,25,37 \
  -o errors_rev.json --verbose
```

`learn-errors` checks the input against `--errfun` and records the result
under `input_quality` in the output JSON:

```json
"input_quality": {
  "single_read_uniques": 105045,
  "distinct_quality_values": [11, 25, 37],
  "is_binned": true,
  "max_quality": 37,
  "warnings": []
}
```

Running `--errfun loess` on this input prints a `binned-input` warning naming
the bins, and the model is still fitted. The warning keys are listed under
[`learn-errors`](../commands/learn-errors.md#fitting-function).

Also check `converged` in the output. On these five samples the reverse model
converged in 9 rounds and the forward model stopped at the 10-round limit
without converging. R's `learnErrors()` stops at the same limit, and on the
30-sample run both implementations ended unconverged with identical models.
Report an unconverged model in your methods.

To compare the fit against the observed rates:

```bash
Rscript scripts/plot_errors.R errors_fwd.json errors_fwd.pdf
```

![Error rates for the forward reads of the five NovaSeq samples, fitted with binned-qual at anchors 11, 25 and 37](img/illumina-binned-errors.png)

Points are sized and coloured by observation mass, so the three populated
quality columns stand out from the sparse values between them. Those
in-between values come from dereplication averaging the qualities of the
reads in each unique sequence.

The black line looks different from a `loess` fit, and that is expected.
`binned-qual` takes the observed rate at each anchor and interpolates linearly
between neighbouring anchors, so the line has a kink at each of Q11, Q25 and
Q37 and stays flat below Q11, where it is extrapolated. Interpolation is linear
in probability, so on the log axis each segment bends, dropping most steeply
just before the higher anchor (A→C and T→G between Q11 and Q25). The fit
ignores the points between anchors, so it can sit well away from them, as it
does for A→G.

## 5. Denoise, merge, and build the table

From here the steps are those of the [MiSeq workflow](walkthrough-illumina.md#3-denoise-each-sample):

```bash
for s in sampleA sampleB; do
  dada2-rs derep filtered/${s}_R1.fastq.gz --sample-name $s -o derep/fwd/$s.json
  dada2-rs derep filtered/${s}_R2.fastq.gz --sample-name $s -o derep/rev/$s.json
done

dada2-rs dada derep/fwd/*.json --error-model errors_fwd.json --output-dir dada/fwd/
dada2-rs dada derep/rev/*.json --error-model errors_rev.json --output-dir dada/rev/

dada2-rs merge-pairs --check-sample-ids \
  --fwd-dada  dada/fwd/*.json --rev-dada  dada/rev/*.json \
  --fwd-fastq filtered/*_R1.fastq.gz --rev-fastq filtered/*_R2.fastq.gz \
  -o merged.json

dada2-rs make-sequence-table merged.json -o seqtab.json
dada2-rs remove-bimera-denovo seqtab.json --method consensus -o seqtab_nochim.json
```

`scripts/track_reads.py` gives the reads kept at each step. It takes one
sequence table per direction, built from the per-sample `dada` outputs:

```bash
dada2-rs make-sequence-table dada/fwd/*.json -o seqtab_dadaF.json
dada2-rs make-sequence-table dada/rev/*.json -o seqtab_dadaR.json
python3 scripts/track_reads.py -f filtered/*.json \
  -d seqtab_dadaF.json seqtab_dadaR.json -m merged.json -s seqtab_nochim.json
```

```text
sample       input  filtered  denoisedF  denoisedR  merged  nochim
SRR39916570  80891     51464      48342      47925   33027   29180
SRR39916571  85603     64067      60677      60860   47564   43216
SRR39916572  77721     51438      48521      48494   35624   32177
SRR39916573  79992     56162      52674      52851   38782   34332
SRR39916574  84377      5667       4834       4735    3287    2944
```

The five samples give 7,526 ASVs before chimera removal and 3,847 after.
SRR39916574 loses 93% of its reads in filtering; inspect such a sample with
`summary --report` before deciding whether to keep it.

## Choosing the errfun matters on Illumina

On binned NovaSeq data, fitting with `loess` instead of `binned-qual` barely
changes the ASV count, but it does change composition and abundance: on the
soil 16S arm of this deposit, one errfun carried 17% more reads into the final
table than the other. Report the errfun in your methods, and where the result
matters, run both and compare read retention, not just ASV counts. See
[Binned quality scores](../findings/binned-quality.md) and
[NovaSeq 6000 soil 16S](../findings/binned-quality-illumina-novaseq.md).
