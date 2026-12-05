# `collapse-no-mismatch`

Collapse ASVs that are identical up to a shift or a difference in length, with
no mismatches and no internal indels, into the most abundant of them. Mirrors
R's `collapseNoMismatch()`; `--flag-only` mirrors R's `isShiftDenovo()`.

```bash
dada2-rs collapse-no-mismatch seqtab.json --report collapsed.tsv -o seqtab.collapsed.json
dada2-rs collapse-no-mismatch seqtab.json --flag-only -o shifts.tsv
```

Length-only ASVs survive denoising, most visibly with full-length amplicons:
on PacBio 95, reads missing 179 nt at the 5' end became ASVs under some
settings (#291). R DADA2's approach is to trim at the same locations and treat
the remaining end-gap differences after denoising (dada2#1088); this is that
step. Run it after [`make-sequence-table`](make-sequence-table.md) or
[`merge-sequence-tables`](merge-sequence-tables.md), and before
[`remove-bimera-denovo`](remove-bimera-denovo.md), so length variants are not
offered to chimera removal as parents.

Output matches R on the fixtures in `tests/fixtures/seqtab_ops/`, built by
`dev/seqtab_ops_oracle.R`: `collapseNoMismatch` with the defaults,
`identicalOnly = TRUE` and `minOverlap = 250`, and `isShiftDenovo` with both
subsequence settings.

## How it works

1. Columns with the same sequence are summed into the first. `--identical-only`
   stops here.
2. Sequences are visited by decreasing total abundance, ties in table order.
3. Each is compared with the sequences already kept, in the order they were
   kept. A pair is a candidate only if the first `--min-overlap` bases of one
   occur exactly in the other.
4. A candidate collapses if R's ends-free alignment (unbanded, `nwhamming`
   scoring 5/−4/−8) has no mismatches and no internal indels. The first such
   kept sequence takes the counts; otherwise the sequence is kept.

Exact shortcuts skip most alignments without changing the result. An
alignment with no mismatches and no internal indels is a gapless perfect
overlap of some `k` bases, scoring `5k`:

- a sequence wholly within the other always qualifies, because `5k` is then
  the highest score any alignment can reach;
- a pair whose longest perfect end overlap `k` is shorter than the required
  overlap never qualifies (`--flag-only`);
- a pair where some other alignment already scores more than `5k` never
  qualifies, because the aligner returns a higher-scoring alignment. Two
  cheap alignments are scored: gapless placements, and a greedy walk that
  follows matches and steps over a mismatch or an indel of up to 32 bases
  where the next 8 bases agree again. The walk is the one that holds up on
  long sequences, where most related pairs differ by indels; it is tried only
  when both sequences are at least 500 bases, since below that the full
  alignment costs less.

On a synthetic 1,450 bp table of 599 ASVs, these took `--flag-only` from
224 s to 0.12 s with identical output.

The prescreen in step 3 uses two hash indexes of the kept sequences instead of
scanning each one: every `--min-overlap`-mer they contain, looked up with the
query's prefix, and their prefixes, looked up with each of the query's
windows. Sequences shorter than `--min-overlap` are scanned directly.
Candidates are tried in kept order, so the first match is R's. On a NovaSeq
16S table of 26,749 ASVs (one thread) this took collapsing from 444 s to 24 s
with identical output. On full-length PacBio 16S, where most candidates
differ by indels, the greedy walk took the 95-sample table (2,792 ASVs) from
207 s to 35 s on one thread, also with identical output.

## Input

**`<INPUT>`** — a sequence table JSON from `make-sequence-table`,
`merge-sequence-tables`, `remove-bimera-denovo` or `collapse-no-mismatch`.

## Alignment

**`--min-overlap`** (default 20) — R `minOverlap`. When collapsing it is only
the prefix length for the prescreen in step 3, as in R; it does not require the
alignment to overlap by this much. Under `--flag-only` it is a real minimum
number of aligned bases, as in R's `isShiftedPair`.

**`--identical-only`** — only sum identical sequences (R `identicalOnly`).

**`--flag-only`** — report shifts without merging (R `isShiftDenovo`), as a
TSV on `--output`. A sequence is flagged when it aligns to a strictly more
abundant sequence with no mismatches, no internal indels and at least
`--min-overlap` aligned bases; its representative is the most abundant such
sequence. Every pair is compared, without the prescreen.

**`--exclude-subsequences`** — with `--flag-only`, do not flag a sequence that
lies wholly within its parent or contains it: only shifts with an overhang on
both sides. This is R's `flagSubseqs = FALSE`. R's `isShiftDenovo` never passes
`flagSubseqs` on, so in R this is the behaviour whatever the argument says.

## Performance

**`--threads`** (default 1) — threads for the comparisons. The result does not
depend on it.

## Output

**`--order-by`** (default `abundance`) — column order: `abundance`,
`nsamples` or `none` (input order). R's `collapseNoMismatch` re-sorts by
abundance after any `orderBy`, so its `"nsamples"` result is abundance order;
here `nsamples` is honoured. R's `identicalOnly = TRUE` returns before
sorting, which is `--order-by none`.

**`--output` / `-o`** — write the table JSON (the TSV under `--flag-only`)
here instead of stdout.

**`--compact`** — minified JSON.

**`--report`** — write a TSV with one row per collapsed sequence.

**`--compress-level`** (default 5) — gzip level for `.gz` output.

Representatives keep their `sequence_ids`, and `sample_sources` is carried
through. The report and the `--flag-only` TSV share these columns:

| Column | Meaning |
|---|---|
| `member_id` | the collapsed (or flagged) sequence |
| `representative_id` | the sequence it joins |
| `member_abundance`, `representative_abundance` | totals before collapsing |
| `member_length`, `representative_length` | sequence lengths |
| `overlap` | aligned bases |
| `left_overhang`, `right_overhang` | bases the member extends past the representative; negative where it falls short |
| `subsequence` | one sequence lies wholly within the other |
| `reads_by_sample` | the member's nonzero counts, `sample=reads;...`: the reads the collapse moves |

`--flag-only` is the flags-first counterpart of
[artifact flagging](../scripts/flagging.md) for length and shift variants:
review the TSV, then collapse.

## Diagnostics

**`--verbose`** — print how many sequences were collapsed or flagged.

## See also

- [`merge-sequence-tables`](merge-sequence-tables.md)
- [`remove-bimera-denovo`](remove-bimera-denovo.md) — usually the next step
- [Artifact flagging](../scripts/flagging.md)
