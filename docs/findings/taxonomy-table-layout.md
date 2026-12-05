# The taxonomy classifier's table, built and laid out for the query

**Verdict: `assign-taxonomy` is 16–51× faster, with identical output and
unchanged peak memory.** Two changes account for it. The model table is built
in parallel from each reference's distinct k-mers, and it is stored k-mer-major,
so each query k-mer adds one contiguous row to every genus at once. A third
change counts genera in blocks to stop the transpose doubling peak memory.
Issue [#396](https://github.com/HPCBio/dada2-rs/issues/396), PR
[#401](https://github.com/HPCBio/dada2-rs/pull/401).

## Starting point

The [#186 benchmark](../results.md#taxonomic-assignment) found `assign-taxonomy`
no faster than R: 44.9 s on MiSeq SOP ASVs, 434 s on NovaSeq 16S and 481 s on
PacBio HiFi, at 48 threads against full SILVA 138.2 (452,055 references, 5,129
genera). The classifier was a direct port of R's `C_assign_taxonomy2`, data
layout included, so it ran at R's speed.

The classifier (Wang et al. 2007) works from one table: `log P(k-mer | genus)`
for every 8-mer and genus, 65,536 × 5,129 f32 values, 1.34 GB. A query is
assigned to the genus with the largest sum over its k-mers, then 100 bootstrap
replicates each repeat that over one eighth of its k-mers. The bootstrap
therefore reads about 12.5 times as many table values as the main call, and
dominates classification.

A laptop profile (10 threads) split the time into two problems:

- **The table build:** 33.2 s of MiSeq's 41.3 s, on one thread.
- **The classification:** most of the rest, and nearly all of it on large query
  sets. The bootstrap alone took 48 s of 86 s on a 3,000-ASV NovaSeq subset.

## Change 1: build the table from distinct k-mers, in parallel

The port tested all 65,536 possible k-mers against each reference: about
3 × 10¹⁰ checks, serially. Each reference now visits only the k-mers it
contains, and a per-thread stamp table (`seen[km] == reference + 1`) makes each
count once, as the model requires. Genera are processed in parallel.

The table build fell from 33.2 s to 2.4 s on the laptop. Counts are integers
below 2²⁴, so their f32 sums are exact in any order, and the table matches the
old one to the bit. `log_table_matches_full_scan` compares it with a port of the
full scan, on references with a repeated k-mer and an `N`; removing the
de-duplication makes the test fail.

## Change 2: store the table k-mer-major

R keeps the table genus-major (`lgk[g * 65536 + km]`) and classifies genus by
genus: sum the query's k-mers for genus 0, then genus 1, and so on, stopping a
genus as soon as its partial sum falls below the best so far. Each genus reads
a few hundred scattered values from its own 256 KB row, so every query k-mer
costs a cache line in each of 5,129 rows, of which 4 bytes of 64 are used.

The table is now k-mer-major (`lgk[km * ngenus + g]`). For each query k-mer the
classifier reads one contiguous 20 KB row and adds it to a running sum for every
genus, which is a plain vector add over every byte fetched. It then scans the
finished sums for the best genus.

Two arguments make this give exactly the same answers:

- **The sums are the same floats.** Each genus still adds its values in the
  query's k-mer order, so every finished sum matches R's to the bit.
- **The early exit changes nothing.** Every table entry is the log of a value
  below 1, so negative, and a genus's partial sums only fall. A genus that R
  stops early would have finished strictly below the best, so it can be neither
  a new best nor a tie. Skipping genera whose *finished* sum is below the best,
  in genus order, therefore makes the same decisions, including when the random
  tie-break runs and how many random numbers it draws.

`best_genus_matches_early_exit` checks this against R's loop with duplicated
genera, so ties occur. It compares the chosen genus, the score's bits and the
next random draw; changing `<` to `<=` in the skip makes it fail.

Laptop, 10 threads, identical output throughout:

| | before | after change 1 | after change 2 |
|---|---:|---:|---:|
| MiSeq SOP (724 ASVs) | 41.3 s | ~11 s | 4.4 s |
| NovaSeq subset (3,000 ASVs) | 86.1 s | ~53 s | 6.0 s |

## Change 3: count genera in blocks

The first cluster run of change 2 (job 37615) kept the speedup but raised peak
memory: from 2.22 to 2.81 GB on MiSeq, and from 5.93 to 8.24 GB on PacBio, just
above R's 8.20 GB. The build had held the whole genus × k-mer count matrix (u16,
half the table's size) beside the table while transposing it into k-mer-major
order. That is 0.67 GB for the toGenus reference and 2.3 GB for the PacBio
toSpecies one.

Genera are now counted 1,024 at a time in one reused buffer, 128 MiB at k = 8.
Each block's counts go straight into the table as f32, the per-k-mer totals for
the word prior accumulate on the way, and one in-place pass takes the logs.
Counts and totals are exact integers, so the table is unchanged. The unit test
also builds with blocks of 3 genera, so more than one block, with a partial
last one, is compared against the full scan.

A first version computed the prior in a separate parallel pass over all the
references. That cost 60–80% more laptop wall time, because each rayon split
allocated and zeroed two 256 KB arrays and the reduce merged them. Taking the
totals from the blocks' counts removed that pass.

## Results

`hpcbioamd`, 48 threads, `--numa bind`, two reps (job 37632, against the #186
jobs 36965, 37018 and 37019). Assignments are identical to the #186 run on all
three datasets, and the two reps agree with each other.

| | before | after | speedup | peak before | peak after | R peak |
|---|---:|---:|---:|---:|---:|---:|
| MiSeq SOP (724 ASVs) | 44.9 s | 2.7 s | 16.5× | 2.22 GB | 2.31 GB | 3.90 GB |
| NovaSeq 16S (26,749 ASVs) | 434 s | 8.5 s | 51× | 2.34 GB | 2.33 GB | 6.20 GB |
| PacBio HiFi (2,048 ASVs, toSpecies) | 481 s | 28.8 s | 16.7× | 5.93 GB | 5.94 GB | 8.20 GB |

Data in `results/2026-12-05-taxonomy-396/` on the cluster.

## Consequences

- **A ported layout is not a ported result.** The table's layout and loop order
  came from R and were the bottleneck. Changing them keeps R parity, as long as
  each sum is formed in the same order and every skipped computation can be
  shown not to change a decision.
- **An early exit can be redundant.** R's exit saves work only in its own loop
  order. With all genera summed at once it is cheaper to finish every sum and
  skip losers afterwards.
- **Check peak memory on the largest reference after any change to the table
  build.** A transpose holds two copies at once; on toSpecies that was 2.3 GB.
- **What is left is unprofiled.** On MiSeq only 5.7 of 48 cores are busy, which
  suggests the serial reading of the gzipped reference now dominates; this is
  inferred from wall and CPU time, not measured. PacBio's 28.8 s has not been
  broken down. No issue is open for either.
