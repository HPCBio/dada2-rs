# `make-sequence-table`

Build a sample-by-sequence feature table. Mirrors R's `makeSequenceTable()`.

```bash
dada2-rs make-sequence-table dada/*.json -o seqtab.json
```

Reads JSON produced by [`dada`](dada.md) (one file per sample) or
[`merge-pairs`](merge-pairs.md) (one file containing multiple samples) and
assembles a flat count matrix, samples × sequences.

## Input

**`<INPUT>...`** — `dada` or `merge-pairs` JSON files.

**`--sample-names`** — comma-separated sample names, one per input file, in
input order. Only applies to
single-sample `dada` files; `merge-pairs` files carry sample names internally.
If provided, the length must match the number of inputs.

Sample names must be unique across all inputs. To combine runs that repeat a
sample, build one table per run and join them with
[`merge-sequence-tables`](merge-sequence-tables.md), which stops on repeated
names or sums them (`--repeats sum`).

## Filtering

**`--min-len`** / **`--max-len`** — discard ASV sequences shorter / longer than
this length, inclusive. The usual reason to set these is removing off-target
amplicons, which show up as a length mode well away from the expected amplicon
size.

## Output

**`--order-by`** (default `abundance`) — column order: `abundance` (decreasing
total), `nsamples` (decreasing number of samples present in), or `none`
(first-seen order).

**`--hash`** (default `md5`) — hash algorithm for sequence identifiers; `md5` or
`sha1`. MD5 is the default for interoperability: it is what QIIME 2 and other
tools in the ecosystem use, so the same sequence gets the same identifier across
them. The choice is about ecosystem consistency, not cryptographic strength.

**`--output` / `-o`** — write JSON here instead of stdout.

**`--compact`** — minified JSON.

**`--compress-level`** (default 5) — gzip level for `.gz` output, 1 (fastest)
to 9 (smallest). See [compressed output](index.md#compressed-output).

**Provenance** ([#297](https://github.com/HPCBio/dada2-rs/issues/297)). The
table records how each sample was denoised; [Tracing provenance](../provenance.md)
shows how to query it. `provenance` lists each distinct
record once, and `sample_provenance`, parallel to `samples`, gives each sample's
entries pointing into it:

| record field | meaning |
| --- | --- |
| `dada2_rs_command`, `dada2_rs_version` | the tags of the input that sample came from |
| `params` | the input's `params`: a dada run's, including its [error-model identity](dada.md#output), or the [`merge-pairs` settings](merge-pairs.md#output) |
| `fwd`, `rev` | a `merge-pairs` input's forward and reverse dada records, each with the fields above |

A dada run's `n_prior` and `err_extended_nq` differ by sample, so they move off
the record onto the sample's entry, and a run's samples share one record:

```json
"sample_provenance": [[{"record": 0, "n_prior": 134}], ...]
"sample_provenance": [[{"record": 0, "fwd": {"n_prior": 0}, "rev": {"n_prior": 0}}], ...]
```

The second form is a `merge-pairs` sample. A `dada-pseudo` sample's entry also
carries its [`round1`](dada-pseudo.md#output) block, which
[`track_reads.py`](../scripts/pipeline-helpers.md#pseudo-pooling-rounds) reads.
`remove-bimera-denovo` and
`collapse-no-mismatch` keep both fields. `merge-sequence-tables` re-indexes
them, and a sample summed under `--repeats sum` lists one entry per table.
Tables and `merge-pairs` files written before #297 carry none.

## See also

- [`remove-bimera-denovo`](remove-bimera-denovo.md) — the usual next step
- [`merge-sequence-tables`](merge-sequence-tables.md) — combine tables from separate runs
- [`collapse-no-mismatch`](collapse-no-mismatch.md) — collapse length and shift variants
- [`seq-table-to-tsv`](seq-table-to-tsv.md)
