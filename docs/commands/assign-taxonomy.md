# `assign-taxonomy`

Assign taxonomy using a Naive Bayes k-mer classifier. Mirrors R's
`assignTaxonomy()`.

```bash
dada2-rs assign-taxonomy asvs.fasta \
  --ref-fasta silva_nr99_train_set.fa.gz --threads 24 -o tax.json
```

The query may be a FASTA file or a
[`make-sequence-table`](make-sequence-table.md) JSON. The reference FASTA must
use DADA2-formatted headers, where the description is a semicolon-separated
taxonomy string:

```
>Bacteria;Firmicutes;Bacilli;Lactobacillales;Lactobacillaceae;Lactobacillus;
```

Output is a JSON object with a `levels` array and an `assignments` array — one
entry per query — containing the sequence, its assigned taxonomy (null where
confidence is below `--min-boot`), and optionally the raw bootstrap counts.

## Input

**`<INPUT>`** — query sequences: FASTA (`.fa` / `.fa.gz` / `.fasta`) or a
sequence-table JSON.

**`--ref-fasta`** (required) — reference FASTA with semicolon-delimited taxonomy
headers.

## Classification

**`--min-boot`** (default 50) — minimum bootstrap confidence, 0–100, to assign a
taxonomic level. Levels below it are reported as null rather than guessed.

**`--try-rc`** — also classify the reverse complement of each query and keep the
better-scoring orientation. Worth setting when read orientation is not
guaranteed upstream.

**`--tax-levels`** (default
`Kingdom,Phylum,Class,Order,Family,Genus,Species`) — comma-separated level
names, applied in order. Must match the depth of the reference's taxonomy
strings.

**`--seed`** — RNG seed for the bootstrap. Has a fixed default, so runs are
reproducible without setting it.

!!! tip "Reproducibility, and how to measure the bootstrap's spread"
    Each sequence's bootstrap stream is derived from the **sequence itself**, so
    its classification depends only on the sequence, the reference and the seed.
    Reruns, a different `--threads`, a reordered input and a different set of
    companion sequences all give the same answer for the same sequence.

    There is no unseeded mode, because sampling from entropy only makes a run
    unreproducible. **To see how sensitive a call is, vary the seed** — that
    gives the same spread and can be repeated:

    ```bash
    for s in 1 2 3 4 5; do
      dada2-rs assign-taxonomy asvs.fa --ref-fasta silva.fa.gz --seed "$s" \
        -o "tax.$s.json"
    done
    ```

    Calls that move across seeds are the ones sitting near `--min-boot`. On one
    3,994-query test that was ~7.6% of assignments, all at Family and Genus.
    That spread is inherent to the bootstrap, not a defect — but it is worth
    knowing which of your calls live in it.

    R DADA2's `assignTaxonomy` gives a weaker guarantee. `set.seed()` fixes its
    bootstrap draws, but they come from one stream shared by all queries, so a
    sequence's result depends on the input order, and exact ties are broken
    with an unseeded RNG ([benjjneb/dada2#1115](https://github.com/benjjneb/dada2/issues/1115),
    [#2211](https://github.com/benjjneb/dada2/issues/2211)). The two tools
    cannot share a random stream, so comparisons against R are statistical
    rather than exact-match.

## Performance

**`--threads`** (default 1) — threads for parallel query classification.

## Output

**`--output` / `-o`** — write JSON here instead of stdout.

**`--output-bootstraps`** — include raw bootstrap counts in the output.

**`--compact`** — minified JSON.

**`--compress-level`** (default 5) — gzip level for `.gz` output, 1 (fastest)
to 9 (smallest). See [compressed output](index.md#compressed-output).

## Diagnostics

**`--verbose`** — progress to stderr.

## Relation to R DADA2 and the RDP classifier

The goal is parity with R's `assignTaxonomy`. On SILVA 138.2, dada2-rs and R
disagree on no more assignments than either tool does with itself between two
seeds, and never name a different taxon (see
[Taxonomic assignment](../results.md#taxonomic-assignment)).

R's `assignTaxonomy` implements the naive Bayesian classifier of
[Wang et al. 2007](https://doi.org/10.1128/AEM.00062-07), the
[RDP classifier](https://github.com/rdpstaff/classifier). The model and the
bootstrap are the same in all three:

- **Words:** 8-mers. Each training sequence counts each distinct word once; a
  query uses every valid word it contains.
- **Model:** word prior (n + 0.5) / (N + 1) over all training sequences, and
  P(word | genus) = (m + prior) / (M + 1), for a word in m of a genus's M
  sequences.
- **Bootstrap:** 100 replicates, each drawing one eighth of the query's words
  with replacement. The confidence at a rank is the share of replicates whose
  genus has the same ancestor there.

Where dada2-rs follows R rather than RDP:

| | RDP classifier | R DADA2 and dada2-rs |
|---|---|---|
| Tie for the best genus | first genus | chosen at random |
| Orientation | detected automatically | `--try-rc` keeps the better-scoring strand |
| Short input | needs ≥ 50 bp and ≥ 42 valid words | needs ≥ 50 bp |
| Bases | `ACGTU`, either case | `ACGT`, either case (uppercased on read) |
| Default threshold | 80% (50% suggested below 250 bp) | `--min-boot 50` |

Where dada2-rs differs from R: **bootstrap random numbers** are drawn per
sequence, keyed on the sequence, so a call does not depend on input order or
thread count. RDP also reseeds per sequence; R uses one stream for all queries
([#187](https://github.com/HPCBio/dada2-rs/issues/187)).

The word size is fixed at 8, as in R; RDP can change it but recommends 8.

### Large references

R's model is a dense table, one value per word per distinct taxonomy string:
256 KB a string, 1.34 GB for SILVA 138.2 toGenus and 225 GB for MIDORI2 GB274
CO1 at species level. Most of those values say only that a string's references
lack the word, so above 2 GB of dense table dada2-rs stores just the words each
string contains (a sparse model) and computes the rest. It is smaller and
faster ([#427](https://github.com/HPCBio/dada2-rs/issues/427), 48 threads):

| reference | strings | dense: peak, time | sparse: peak, time |
|---|---|---|---|
| SILVA 138.2 toSpecies, 1,000 PacBio ASVs | 19,833 | 6.2 GB, 17.2 s | 1.8 GB, 11.1 s |
| SBDI GTDB rs232-2, 1,000 PacBio ASVs | 80,143 | 21.2 GB, 45.8 s | 1.9 GB, 33.6 s |
| MIDORI2 GB274 CO1 sp, 1,000 sequences | 859,845 | 226.7 GB, 308 s | 8.8 GB, 239 s |

Smaller references, SILVA toGenus included, keep the dense table, whose sums
match R's bit for bit. The sparse model sums in double precision, so where two
genera score within rounding of each other an assignment or bootstrap count can
differ from the dense table's: 1 of 4,448 assignments and 2–8 bootstrap counts
per 1,000 queries in the runs above. The
[findings page](../findings/taxonomy-large-references.md) has the details.

`--verbose` reports which model was built and its size. A model above 8 GB gets
a warning before it is allocated, and one that cannot be allocated stops with an
error naming the number of strings. Ending headers at genus shrinks either
model, at the cost of species calls; for short-read 16S,
[`assign-species`](assign-species.md) can add species by exact match instead.

Unlike R, which scores the wrong genus past 65,535 strings
([dada2#2222](https://github.com/benjjneb/dada2/issues/2222)), dada2-rs indexes
the model in 64 bits; a synthetic reference checks the rows R confuses
([#424](https://github.com/HPCBio/dada2-rs/issues/424)).

## See also

- [`assign-species`](assign-species.md) — exact-match species assignment
- [`tax-to-tsv`](tax-to-tsv.md)
