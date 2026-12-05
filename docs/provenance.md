# Tracing provenance

Every output from `dada` onward records how it was produced, so a sequence
table can say which error model denoised each sample, with which settings, and
from which uniques
([#297](https://github.com/HPCBio/dada2-rs/issues/297)). This page follows that
record through the pipeline and shows how to answer the usual questions from it.
Each command's page lists its own fields; the links below point there.

Outputs written before 0.6.0 lack these fields. The commands that read them
fall back to their earlier behaviour.

## What each step records

| Output | Records | Details |
| --- | --- | --- |
| `dada`, `dada-pooled`, `dada-pseudo` sample JSON | `params`: every denoising setting, plus the error model's file name, `errfun` and `err_md5`; `uniques_md5`: the uniques `map` indexes; `round1` (`dada-pseudo` only) | [`dada` output](commands/dada.md#output) |
| `--failed-uniques`, `--indel-events`, `--indel-opportunities` | `# key: value` lines naming the command, version and error model | [`dada` diagnostics](commands/dada.md#diagnostics) |
| `merge-pairs` | its own `params`; each sample's forward and reverse dada records as `fwd_dada` / `rev_dada` | [`merge-pairs` output](commands/merge-pairs.md#output) |
| `make-sequence-table` | `provenance` (each distinct record once) and `sample_provenance` (each sample's entries, with per-sample values) | [`make-sequence-table` output](commands/make-sequence-table.md#output) |
| `remove-bimera-denovo`, `collapse-no-mismatch`, `merge-sequence-tables` | both fields, carried forward | [`merge-sequence-tables`](commands/merge-sequence-tables.md#output) |

The error model is identified by `err_md5`, a hash of the matrix itself, not by
its path: two files holding the same model hash alike, and an edited file under
the same name does not.

## Which error model denoised a sample?

`params.err_md5` hashes the 16 × `nq` matrix denoising used. To check it
against a model file, hash the same matrix (`err_out`, or `err_in` when the
record says `use_err_in`) as little-endian float64:

```python
import hashlib, json, struct

def err_md5(model_path, use_err_in=False):
    m = json.load(open(model_path))
    rows = m["err_in" if use_err_in else "err_out"]
    vals = [v for row in rows for v in row]
    return hashlib.md5(struct.pack(f"<{len(vals)}d", *vals)).hexdigest()

sample = json.load(open("F/sam1F.json"))
print(err_md5("errs.json") == sample["params"]["err_md5"])
```

Two more fields complete the picture. `err_extended_nq` is set when a sample's
qualities ran past the model and its last column was repeated up to that many
columns; the hash still names the model, and the matrix used follows from the
two. Under `dada-pseudo --reestimate-err-between-rounds`, round 2 used a
re-fitted matrix, recorded as `err_refit_md5`.

## Were all samples in a table denoised the same way?

`provenance` holds each distinct record once, and the values that differ by
sample (`n_prior`, `err_extended_nq`, `round1`) sit on the sample's entry
instead. So one record means one run's settings throughout:

```python
t = json.load(open("nochim.json"))
print(len(t["provenance"]))                  # 1: every sample shares a record
for name, entries in zip(t["samples"], t["sample_provenance"]):
    print(name, [e["record"] for e in entries])
```

A paired-end record is the `merge-pairs` run, with the forward and reverse dada
runs nested under `fwd` and `rev`:

```python
rec = t["provenance"][0]
print(rec["dada2_rs_command"], rec["params"]["min_overlap"])
print(rec["fwd"]["dada2_rs_command"], rec["fwd"]["params"]["err_md5"])
print(rec["rev"]["dada2_rs_command"], rec["rev"]["params"]["err_md5"])
```

A table from `merge-sequence-tables` has one record per run it combines, and a
sample summed under `--repeats sum` has one entry per table it came from.

## Is this the derep a dada output came from?

`uniques_md5` is an MD5 over `SEQUENCE<TAB>count<NL>` for each unique `map`
indexes, in that order, the sequence uppercased. It is the same whether `dada`
read a FASTQ or a derep JSON made from it:

```python
d = json.load(open("sam1F.derep.json"))
h = hashlib.md5()
for u in d["uniques"]:
    h.update(f"{u['sequence'].upper()}\t{u['count']}\n".encode())
print(h.hexdigest() == sample["uniques_md5"])
```

This holds for derep JSONs sorted by abundance, as `derep` writes them.
`kdist-calibrate --from-dada` makes this check itself: it reads the derep the
output recorded as `input_file` and refuses one whose uniques differ, even at
the same count ([`kdist-calibrate`](commands/kdist-calibrate.md)).

## What did pseudo-pooling's priors change?

`dada-pseudo` writes round 2's result, and each sample's `round1` block holds
round 1's `num_asvs` and `total_reads`, counted the same way. The difference is
what the priors recovered:

```python
s = json.load(open("F/sam1F.json"))
print(s["round1"]["total_reads"], "->", s["total_reads"])
```

[`track_reads.py`](scripts/pipeline-helpers.md#pseudo-pooling-rounds) turns
this into a `denoised_r1` column beside `denoised` when the `--dada` tables
come from `dada-pseudo`.

## Reading the side files

The diagnostic TSVs open with `# key: value` lines, then the column header:

```text
# dada2_rs_command: dada-pseudo
# dada2_rs_version: 0.6.0
# error_model: errs.json
# error_matrix: err_out
# errfun: loess
# err_md5: 3f889b2f44e1cf3df91076246f8ae772
# round: 2
# reestimated_err_between_rounds: false
sequence	sample	reads
```

Read them with `comment="#"` in pandas or `comment.char = "#"` in R.
