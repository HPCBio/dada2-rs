# `assign-species`

Fill in the Species column of an [`assign-taxonomy`](assign-taxonomy.md) JSON by
exact substring match. Mirrors R DADA2's `addSpecies()`.

```bash
dada2-rs assign-species tax.json --ref-fasta silva_species_assignment.fa.gz -o tax.species.json
```

Reads an `assign-taxonomy` JSON, runs exact-match species assignment against
`--ref-fasta`, and writes a JSON file with the same shape. The `Species` level
is appended, or replaced if already present. A reference matches when it
contains the query exactly, as in R (`vcountPDict`), so full-length 16S
references match sub-region amplicons (#200).

A species is kept only when it passes R's genus check
([#391](https://github.com/HPCBio/dada2-rs/issues/391)):

- the matching references carry one genus name (`Escherichia` and `Shigella`
  are merged to `Escherichia/Shigella` first);
- the query's assigned genus is not NA (the Genus level, or the last level
  without one);
- the two match under R's `matchGenera`: equal, or the assigned genus starts
  with the reference genus followed by a space, `_` or `/`, or ends with `/`
  plus the reference genus.

The check discards exact matches, so the command reports how many it removed,
by reason, as a warning on stderr. The rules compare names, so a genus spelled
differently in the training set and the species file is dropped: SILVA 138.2's
classifier genus `Escherichia-Shigella` does not match `Escherichia/Shigella`.

The reference FASTA must use the DADA2 species-assignment format, where each
header holds three whitespace-delimited fields — accession, genus, species:

```
>AY123456 Staphylococcus aureus
```

## Input

**`<INPUT>`** — taxonomy JSON from `assign-taxonomy`.

**`--ref-fasta`** (required) — reference FASTA with `>ID genus species` headers.

## Classification

**`--allow-multiple`** (default 1) — maximum distinct species returned per
query; `0` means unlimited. The default of 1 returns only unambiguous
assignments, matching R's `allowMultiple = FALSE`.

**`--try-rc`** — also try the reverse complement of each query.

## Output

**`--output` / `-o`** — write JSON here instead of stdout.

**`--compact`** — minified JSON.

**`--compress-level`** (default 5) — gzip level for `.gz` output, 1 (fastest)
to 9 (smallest). See [compressed output](index.md#compressed-output).

## Diagnostics

**`--verbose`** — progress to stderr.
