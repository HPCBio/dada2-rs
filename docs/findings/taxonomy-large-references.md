# Large taxonomy references: a sparse model, and what else the peak held

**Verdict: `assign-taxonomy` handles references with any number of taxonomy
strings, and above 2 GB of dense table it builds a sparse model that is smaller
and faster.** MIDORI2 GB274 CO1 at species level (859,845 strings) needed
226.7 GB and now peaks at 8.8 GB. GTDB rs232-2 (80,143 strings) needed 21.2 GB
and now peaks at 1.8 GB. Assignments agree with the dense table except at near
ties. Issues [#424](https://github.com/HPCBio/dada2-rs/issues/424) and
[#427](https://github.com/HPCBio/dada2-rs/issues/427), PRs
[#428](https://github.com/HPCBio/dada2-rs/pull/428),
[#429](https://github.com/HPCBio/dada2-rs/pull/429) and
[#431](https://github.com/HPCBio/dada2-rs/pull/431).

## Starting point

R DADA2 indexes its table with a 32-bit `g * n_kmers`, so past 65,535 distinct
taxonomy strings it scores the wrong rows
([dada2#2222](https://github.com/benjjneb/dada2/issues/2222)). nf-core/ampliseq
works around it by cutting GTDB headers at genus. The affected references are
the ones users now ask for: SBDI GTDB R10 and R11, and COI databases.

dada2-rs indexes in 64 bits, so it does not overflow, but it keeps R's model
size: one f32 per 8-mer per string, 256 KB a string. GTDB rs232-2 needs 21 GB
and MIDORI2 CO1 sp needs 225 GB. A reference that large failed with a bare
allocation abort, or on Linux was killed by the job's memory limit when the
pages were first touched.

## Checking size and correctness (#424)

The table's size is now checked before it is allocated. Above 8 GB a warning
names the number of strings and the size, printed before allocating because an
overcommitted Linux job is killed only on first touch. A model that cannot be
allocated stops with an error naming the strings and gigabytes. Under a 100 GB
limit, MIDORI2 CO1 sp failed with that error in 12.8 s.

A synthetic reference (`dev/taxonomy_wide_ref.py`) has 65,600 strings and pairs
each genus `G` with `G + 65,536`, the rows R confuses. All 128 queries were
assigned correctly, including the 64 at index 65,536 or above.

Cutting headers at genus is no general rescue. MIDORI2 CO1 still has 346,073
genus strings (90.7 GB). On its own sequences used as queries, which favours the
full headers, full headers got 854 genera right and 114 wrong, and the genus cut
757 and 201.

## A sparse model (#427)

Most of the dense table records that a string's references lack a word: every
such entry for a string holds the same value, `ln(prior / d)`. The score splits
exactly into a term shared by all strings, a per-string term `−n · ln d`, and a
correction for the words a string's references contain:

```text
score(g) = Σ ln prior[km] − n · ln d[g] + Σ over words present in g of [ln(c + prior) − ln prior]
```

Only the corrections are stored, k-mer-major, as a string id and an f32 delta.
The density gate (`examples/taxonomy_density.rs`, job 46094) measured how few
there are:

| reference | strings | dense | sparse | entries kept |
|---|---:|---:|---:|---:|
| SILVA 138.2 toGenus | 5,129 | 1.34 GB | 0.26 GB | 9.8% |
| SILVA 138.2 toSpecies | 19,833 | 5.20 GB | 0.44 GB | 4.3% |
| SBDI GTDB rs232-2 | 80,143 | 21.0 GB | 0.92 GB | 2.2% |
| MIDORI2 GB274 CO1 sp | 859,845 | 225.4 GB | 4.90 GB | 1.1% |

The sums must be taken in f64. In f32, each string's corrections (around 500)
cancel against `n · ln d`, leaving errors of about 2 × 10⁻³, which the unit test
caught. Moving only the shared term to f64 was not enough. With a per-thread f64
accumulator the sparse scores are about 10⁻⁵ from exact; the dense table's f32
sums are about 4 × 10⁻⁴ from exact.

Exclusive node, 48 threads (job 46106), dense → sparse:

| reference, queries | dense peak, time | sparse peak, time |
|---|---|---|
| SILVA toGenus, 724 MiSeq ASVs | 2.42 GB, 3.0 s | 1.56 GB, 3.3 s |
| SILVA toSpecies, 1,000 PacBio ASVs | 6.22 GB, 17.2 s | 1.79 GB, 11.1 s |
| GTDB rs232-2, 724 MiSeq ASVs | 21.2 GB, 7.6 s | 1.9 GB, 3.7 s |
| GTDB rs232-2, 1,000 PacBio ASVs | 21.2 GB, 45.8 s | 1.9 GB, 33.6 s |
| MIDORI2 CO1 sp, 1,000 sequences | 226.7 GB, 308 s | 12.1 GB, 239 s |

4,447 of 4,448 assignments are identical. The one difference is a GTDB PacBio
species call with bootstrap 49 against 50, at the `--min-boot 50` boundary; at
80, the value recommended for long reads, all five runs are identical. Between
2 and 8 bootstrap counts per 1,000 queries differ, by at most 5 of 100. These
are near ties, where two strings score within rounding of each other.

The model is chosen by size: dense up to 2 GB of dense table, sparse above. So
SILVA toGenus keeps the dense table, whose sums match R's bit for bit, and
everything from toSpecies up is sparse. `--verbose` reports the model built and
its size.

## What else the peak held (#431)

MIDORI2's sparse run peaked at 12.1 GB for a 4.9 GB model. Checkpoints of the
process's physical footprint through the command attributed the rest:

- **Reading the reference:** 3.96 GB for 2.49 GB of data. MIDORI2 wraps
  sequences at 60 bp, 36M lines, and the reader allocated a string per line and
  grew each sequence by doubling.
- **Taxonomy strings:** 2.4 GB. Each reference held its header split, padded
  and rejoined, three copies kept alive through the model build although only
  needed to find each reference's string.

The reader now reuses one line buffer and stores each sequence at its exact
size. Trimming each buffer with `shrink_to_fit` after the fact saved nothing:
the per-line strings had already fragmented the heap. The joined string is
built straight from the header, and the strings and headers are dropped once
each reference has its index.

On the cluster (job 46232, 32 threads, against job 46191) MIDORI2's peak fell
from 11.84 to 8.82 GB, with run time unchanged and assignments identical. GTDB
moved from 1.86 to 1.82 GB.

## Ruled out: a saved model

Building the model once and memory-mapping it later was considered, with a bar
of a clear win in both time and memory. It fails the memory test: a batch of
1,000 PacBio ASVs touches 81–91% of the model's entries and 1,000 CO1 queries
touch 98%, so a map would load nearly everything. Only MiSeq V4 batches touch
less (23–30%), and their model is already under 1 GB. The build it would save
is short: all seven references were read and counted in 73 s on 16 cores. Do
not retry without a workload that touches a small part of a large model.

The idea began as a question of whether full taxonomy names were the memory
cost. They were not: classification already works on integer indices and looks
names up at output. The copies that did cost memory were the per-reference
strings above.

## Consequences

- **GTDB and COI references at species level are usable as they are.** There is
  no need to cut headers at genus for memory or correctness, which keeps species
  calls from the classifier.
- **A dense layout's cost is in the entries that carry no information.** Past a
  few thousand strings, 90–99% of the table is the same per-string value.
- **Exact algebra still needs the right precision.** The decomposition is exact,
  but summing it in f32 was not; the unit test against an f64 reference found
  this before any benchmark did.
- **After shrinking the dominant cost, measure the rest.** With the model at
  4.9 GB, the reader and the strings were over half the peak, and their fix was
  small.
- **Open:** whether species calls from the classifier on long reads match a
  global-alignment top hit ([#430](https://github.com/HPCBio/dada2-rs/issues/430)).
  On MIDORI2 CO1, using its own sequences as queries, 710 of 881 species calls
  at `--min-boot 80` were right, a best case.

Data in `results/2026-12-09-taxonomy-large-424/` and
`results/2026-12-09-taxonomy-sparse-427/` on the cluster.
