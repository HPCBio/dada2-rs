# Pipeline helpers

Three scripts that are not plots: one carries an R error model in, one rolls
per-sample counts up into a table, and one is a template for getting the final
tables into Bioconductor.

## `learnerrors_to_dada2rs.R`

Convert a model R DADA2 has **already fitted** into a dada2-rs error model, so
inference runs here on R's numbers. This is the closest route to R's output,
because nothing about the model is re-derived.

```bash
# In R:  saveRDS(errF, "errF.rds")   # the learnErrors() result

Rscript scripts/learnerrors_to_dada2rs.R errF.rds errF.json
Rscript scripts/learnerrors_to_dada2rs.R --help
dada2-rs dada sample.derep.json.gz --error-model errF.json -o sample.dada.json
```

The `.rds` may be either the list `learnErrors()` returns — its `$err_out` is
used — or a bare 16-row error-rate matrix, e.g. from
`saveRDS(getErrors(errF), ...)`. Row order must be `A2A, A2C, A2G, A2T, C2A, …,
T2T`.

The output sets `err_in` and `err_out` to the same matrix, so `--use-err-in`
makes no difference downstream. From a full `learnErrors()` object it also
writes R's `trans` (transition counts), which inference ignores but a parity
check needs: `dev/compare_error_models.py rs=ours.json R=converted.json`
compares the two models' transition totals and their rates in log10. A bare
matrix carries no counts, so its output has no `trans`.

The other direction — having dada2-rs call an R or Python *fitting function* per
self-consistency iteration — is `--errfun external`; see
[Using an external error model](../walkthroughs/external-error-models.md), which
covers both routes and when to pick which.

## `track_reads.py`

The SOP's "track reads through the pipeline" table: one row per sample, one
column per step, so a sample that loses its reads somewhere is visible at a
glance. Standard library only.

```bash
python3 scripts/track_reads.py \
    -f filtered/*.json \
    -d seqtab_R1.json seqtab_R2.json \
    -m merged.json \
    -s seqtab.nochim.json \
    -o track.tsv
```

| Flag | Input |
|---|---|
| `-f`, `--filter-and-trim` | one or more `filter-and-trim` JSONs, one per sample |
| `-r`, `--derep` | one or more `derep` (or `sample`) JSONs, one per sample; forward reads if paired |
| `--derep-rev` | reverse-read `derep` JSONs, one per sample; needs `--derep` |
| `-d`, `--dada` | one (single-end) or two (paired: R1 R2) `make-sequence-table` JSONs built from the per-sample `dada` outputs |
| `-m`, `--merge-pairs` | `merge-pairs` JSON; omit for single-end |
| `-l`, `--length-filtered` | optional sequence table filtered by ASV length |
| `-s`, `--seqtab` | final sequence table, after `remove-bimera-denovo` |
| `-o`, `--output` | write TSV here instead of stdout |

Every input is optional, so the table can be built for whichever steps a run
actually has. Samples missing from a step get `0` in that column rather than
being dropped. Each input is checked against the `dada2_rs_command` that wrote
it, so a file passed to the wrong flag is an error, not a silent zero.

### Derep columns

`--derep` adds four columns per read direction (suffixed `F` / `R` when
`--derep-rev` is given):

| Column | Meaning |
|---|---|
| `uniques` | unique sequences in the sample |
| `singletons` | unique sequences seen exactly once |
| `unique_frac` | `uniques` / reads in the derep JSON |
| `singleton_frac` | `singletons` / `uniques` |

The unique fraction sizes a pooled run: `dada-pooled` holds every sample's
uniques at once, so a high fraction across many samples points to `dada-pseudo`
instead. The singleton fraction is a cheap per-sample diversity proxy. Counting
singletons reads each derep JSON in full, which is slow for very large samples.

```bash
for s in filtered/fwd/*.fastq.gz; do
    n=$(basename "$s" .fastq.gz)
    dada2-rs derep "$s" --sample-name "$n" -o "derep_fwd/$n.json"
done
python3 scripts/track_reads.py -f filtered/*.filter.json -r derep_fwd/*.json
```

Paired runs reuse each sample name in `fwd/` and `rev/`, so the reverse files go
to `--derep-rev`. A sample name repeated within one list is an error.

### Pseudo-pooling rounds

When the `--dada` tables were built from `dada-pseudo` output, `denoised_r1`
(`denoisedF_r1` / `denoisedR_r1` if paired) precedes `denoised`. It gives round
1's reads, before priors, from each sample's
[`round1`](../commands/dada-pseudo.md#output) block. The gap to `denoised` is
what the priors recovered for that sample. Tables from other modes have no
`round1`, so the column is absent.

## `examples/import_mia.R`

A **template, not a tool** — it lives in `examples/` because it hardcodes its
input filenames and is meant to be copied and edited, not run with arguments.

It loads the two TSV exports into a `TreeSummarizedExperiment` for the
Bioconductor [`mia`](https://bioconductor.org/packages/mia/) ecosystem:

```bash
dada2-rs seq-table-to-tsv seqtab.nochim.json -o seqtab.tsv
dada2-rs tax-to-tsv taxonomy.json -o taxonomy.tsv
Rscript examples/import_mia.R
```

It intersects the two tables on sequence ID and fails loudly if they share
none — which is the failure you want, since a silent empty intersection
produces an object that looks valid and holds nothing. Sample metadata goes in
as `colData`; the template marks the line.
