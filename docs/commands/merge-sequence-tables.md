# `merge-sequence-tables`

Combine sequence tables from separately processed runs into one table. Mirrors
R's `mergeSequenceTables()`.

```bash
dada2-rs merge-sequence-tables run1/seqtab.json run2/seqtab.json -o seqtab.json
```

DADA2's recommended practice for multi-run studies is to denoise each run on
its own, with its own error model, then merge the tables. The output has one
row per sample and one column for each sequence in any input, in the same
schema as [`make-sequence-table`](make-sequence-table.md), so every downstream
command reads it.

Sequences are matched by **exact sequence only**. Runs must share a primer
pair and be trimmed and truncated identically, or the same ASV lands in
separate columns. When the inputs' abundance-weighted modal ASV lengths differ,
the command warns. To reconcile ASVs that differ only by length or a shift
after merging, run [`collapse-no-mismatch`](collapse-no-mismatch.md).

Output matches R `mergeSequenceTables` on the fixtures in
`tests/fixtures/seqtab_ops/`, built by `dev/seqtab_ops_oracle.R`, for every
`--order-by` mode, `--repeats sum` and `--try-rc`.

## Input

**`<INPUT>...`** — two or more sequence table JSONs, from
[`make-sequence-table`](make-sequence-table.md),
[`remove-bimera-denovo`](remove-bimera-denovo.md),
[`collapse-no-mismatch`](collapse-no-mismatch.md) or a previous merge. Input
order sets the column tie order and decides orientation under `--try-rc`.

## Merging

**`--repeats`** (default `error`) — what to do with a sample name found in
more than one table (R `repeats`). `error` stops and names the repeated
samples; `sum` adds their counts into one row.

**`--try-rc`** — a sequence whose reverse complement appeared earlier, in input
order, is reverse-complemented and added to that earlier sequence (R `tryRC`).
Use it when runs sequenced the region in different or mixed orientations. It
makes identical sequences consistent with each other; it does not orient them
5'→3' on the gene. Which orientation survives depends on input order, so keep
the order fixed between reruns.

## Output

**`--order-by`** (default `abundance`) — column order: `abundance` (decreasing
total), `nsamples` (decreasing number of samples present in), or `none`
(first-seen order across inputs). Ties keep first-seen order.

**`--hash`** (default `md5`) — the hash the inputs' `sequence_ids` were built
with. Identifiers are re-derived for the merged table, and an input whose ids
do not match this hash is rejected rather than silently given new ids.

**`--output` / `-o`** — write JSON here instead of stdout.

**`--compact`** — minified JSON.

**`--compress-level`** (default 5) — gzip level for `.gz` output.

The table carries a `sample_sources` field, parallel to `samples`: the input
table(s) each sample came from. A sample summed under `--repeats sum` lists
every table it came from. Merging an already merged table carries its sources
forward, and `remove-bimera-denovo` and `collapse-no-mismatch` keep the field.
The denoising [provenance](make-sequence-table.md#output) is merged the same
way.

## Diagnostics

**`--verbose`** — print the merged shape, the samples summed and the number of
sequences re-oriented.

## Chimeras and merging

Either order works, as in R: remove chimeras from each run's table and merge
the chimera-free tables, or merge first and run
[`remove-bimera-denovo`](remove-bimera-denovo.md) once on the merged table.
Removing chimeras once after merging gives the consensus method every sample
at once.

## See also

- [`collapse-no-mismatch`](collapse-no-mismatch.md) — reconcile length variants
- [`make-sequence-table`](make-sequence-table.md)
- [`remove-bimera-denovo`](remove-bimera-denovo.md)
