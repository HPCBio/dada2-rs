# `remove-primers`

Remove primer sequences from a FASTQ file. Mirrors R's `removePrimers()`.

```bash
dada2-rs remove-primers reads.fastq.gz -f trimmed.fastq.gz \
  --primer-fwd AGRGTTYGATYMTGGCTCAG \
  --primer-rev RGYTACCTTGTTACGACTT
```

Detects and trims forward (and optionally reverse) primers from each read using
mismatch-tolerant, IUPAC-aware matching. **Reads lacking a primer match are
discarded.** With `--orient` (on by default), reads that match primers only in
the reverse-complement direction are flipped before trimming.

Outputs a trimmed FASTQ; JSON stats (`reads_in` / `reads_out`) go to stdout or
`-o`.

As a port of R's `removePrimers()`, `remove-primers` is currently designed for
single-end reads, mainly PacBio HiFi. Run on each file of a pair, it would
discard different reads from R1 and R2 and break the pairing. For paired-end
data use `cutadapt`; see
[Removing primers from paired-end reads](../primer-removal.md).

!!! tip "Verify the primers are actually there"
    Before trusting any primer-removal result on data you did not prepare,
    run [`primer-summary`](primer-summary.md) on the raw reads, or grep them
    for the primer and for the reverse complement of the reverse primer at
    the 3′ end. Metadata is not evidence, and a run that
    removes 0% or 100% of reads usually means the primer string, its
    orientation, or `--rc-primer-rev` is wrong.

## Orient-only mode

DADA2 is strand-specific, so reads in mixed orientation split each true
sequence into two ASVs. Some public long-read data is deposited with the
primers already removed and the reads unoriented, which leaves nothing for
`--orient` to match. `--anchor` orients these reads by conserved internal
sites instead, and trims nothing:

```bash
dada2-rs remove-primers reads.fastq.gz -f oriented.fastq.gz \
  --anchor ATTAGAWACCCBDGTAGTCC \
  --anchor AAACTYAAAKGAATTGRCGG \
  --unanchored-out unanchored.fastq.gz
```

Each anchor, and any `--primer-fwd` / `--primer-rev` given with them, votes
for the strand it matches. A site that matches neither strand casts no vote,
so one matching site is enough. The read is kept as is, or
reverse-complemented, by majority. A read whose votes tie is dropped. A read
no site matches is dropped, or written unchanged to `--unanchored-out`. The trimming and
orientation flags (`--trim-fwd`, `--trim-rev`, `--orient`) cannot be combined
with `--anchor`; the quality filters below still apply.

Use several anchors, chosen inside the amplicon: a site under a primer was
trimmed off with it. [`primer-summary`](primer-summary.md) reports how often
each candidate site occurs on each strand. On ~4.4 kb rrn operon reads, three 16S sites left 0.11%
of reads unanchored and two left 0.30%. Both agreed with `vsearch --orient` on
all but 3 of 3.94M reads. Most reads left unanchored were fragments that
missed the 16S region, or reads too error-laden to pass `--max-ee`. Sites
spread along the amplicon would catch more fragments (untested). See
[Long amplicons](../findings/long-amplicons.md#orienting-reads-without-primers).

The JSON stats gain `reads_unanchored`, `reads_tied`, and
`reads_discordant`: reads kept although some anchor matched the other
strand. A high discordant or tied count means an anchor is not specific to
one strand of this amplicon.

## Input

**`<INPUT>`** — input FASTQ, uncompressed or gzipped.

**`--sample-name`** — sample identifier for the output JSON. Defaults to the
input filename stem.

**`--phred-offset`** — 33 for Sanger / Illumina 1.8+, 64 for Illumina 1.3–1.7.
Only relevant when the quality-based filters below are used.

## Primers

**`--primer-fwd`** (required unless `--anchor` is given) — forward primer in its 5′→3′ (catalog /
synthesis) direction. IUPAC ambiguity codes are accepted, e.g.
`AGRGTTYGATYMTGGCTCAG`.

**`--primer-rev`** — reverse primer, also 5′→3′. Omit to skip reverse primer
detection.

**`--rc-primer-rev`** (default true) — reverse-complement `--primer-rev` before
matching. Primers are conventionally written 5′→3′, and the reverse primer must
be reverse-complemented to match the orientation it actually appears in reads.
Pass `--rc-primer-rev=false` only when you are supplying `--primer-rev` already
reverse-complemented.

!!! warning "The opposite of R's convention"
    R's `removePrimers()` expects `primer.rev` already reverse-complemented
    (its PacBio tutorial passes `rc(R1492)`). Here `--primer-rev` takes the
    catalog orientation. A primer copied from an R script is therefore
    reverse-complemented twice, matches nothing, and every read is discarded
    as primerless; add `--rc-primer-rev=false`, or give the catalog sequence
    ([#296](https://github.com/HPCBio/dada2-rs/issues/296)).

**`--max-mismatch`** (default 2) — maximum mismatches allowed when matching each
primer.

**`--allow-indels`** — also allow insertions and deletions when matching, using
Levenshtein edit distance where each mismatch or indel counts 1 toward
`--max-mismatch`. Significantly slower than the default mismatch-only mode.

**`--trim-fwd`** / **`--trim-rev`** (both default true) — trim the matched
primer from the 5′ / 3′ end.

**`--orient`** (default true) — detect and correct read orientation: reads that
match primers only in the reverse complement are flipped before trimming.

**`--anchor`** — a conserved site, in its sense-strand form (IUPAC accepted),
to orient reads by without trimming; repeat for more sites. See
[Orient-only mode](#orient-only-mode). `--max-mismatch` and `--allow-indels`
apply to anchors.

These four flags, and `--compress` below, are on by default as in R. The bare
flag keeps them on; turn one off with `=false`, e.g. `--orient=false`. The `=`
is required, so `--orient false` is an error.

## Trimming and Filtering

These are applied *after* primer trimming and have the same meaning as in
[`filter-and-trim`](filter-and-trim.md), except that here each takes a single
value rather than a forward/reverse pair:

`--trunc-q`, `--trunc-len`, `--trim-left`, `--trim-right`, `--max-len`,
`--min-len`, `--max-n`, `--min-q`, `--max-ee`, `--phix-genome`,
`--rm-lowcomplex`.

All are off by default here, unlike `filter-and-trim`.

## Performance

**`--threads`** (default 1) — threads for primer matching and bgzf output
compression. Values above 1 switch the output to bgzf.

## Output

**`--fout` / `-f`** (required) — output FASTQ file.

**`--compress`** (default true) — gzip-compress the output FASTQ;
`--compress=false` writes plain FASTQ.

**`--unanchored-out`** — with `--anchor`, write reads no site matched here,
unchanged, instead of dropping them. Not written when there are none.

**`--output` / `-o`** — write JSON stats here instead of stdout.

**`--compact`** — minified JSON.

**`--compress-level`** (default 5) — gzip level for `.gz` output, 1 (fastest)
to 9 (smallest). See [compressed output](index.md#compressed-output).

## Diagnostics

**`--verbose`** — progress to stderr.

## See also

- [PacBio HiFi walkthrough](../walkthroughs/walkthrough-pacbio.md) — primer
  removal in context
- [Reading the prep first](../findings/reading-the-prep.md)
