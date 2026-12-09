# `primer-summary`

Report which primers occur in a run's reads, on which strand, how far from the
read end, and with how many mismatches, and which known primer pairs are
present in which orientation. It is a check to run before primer removal and
changes no reads. It has no R counterpart.

```bash
dada2-rs primer-summary --fwd S1_R1.fastq.gz --rev S1_R2.fastq.gz \
  --primer 341F=CCTACGGGNGGCWGCAG --primer 805R=GACTACHVGGGTATCTAATCC \
  --pair 341F,805R --tsv S1.primers.tsv -o S1.primers.json
```

Use it on data you did not prepare yourself, such as public deposits or runs
from an unfamiliar sequencing core. Metadata about primers, spacers and
orientation is often incomplete or wrong
([#230](https://github.com/HPCBio/dada2-rs/issues/230)). It answers:

- **Are the primers there at all?** A primer found 100–170 bases into R1 is
  not the amplification primer. The amplicon starts upstream of it, or the
  real primer was already trimmed.
- **Is there a heterogeneity spacer?** A primer that starts anywhere from 0
  to 7 bases from the read start, instead of always at 0, has a spacer in
  front of it. `remove-primers` finds it anywhere in the read, but
  position-based trimming would cut in the wrong place.
- **Is it the documented primer?** A primer that matches mostly with one or
  two mismatches is probably not the one in the metadata. On the
  PRJNA1504839 NovaSeq 16S runs, documented as 515F/806R:
  - 341F sits at the start of R1, behind 0–3 bp spacers.
  - 515F occurs only 150–177 bases in.
  - The documented 806R needs a mismatch in 96% of reads, where the 805R
    actually used matches exactly.
- **Is the library directional?** Paired reads with the reverse primer in R1
  and the forward primer in R2 mean mixed-orientation (non-directional)
  library prep.
- **Which pair was used?** Give a panel of known pairs and see which one the
  reads carry.

It also helps choose orientation anchors for
[`remove-primers --anchor`](remove-primers.md#orient-only-mode): pass
candidate internal sites as primers with `--max-offset any`, and compare their
sense and antisense hit rates.

## Input

**`--fwd`** (required) — the R1 FASTQ, or the only FASTQ for single-end reads.

**`--rev`** — the R2 FASTQ; enables paired-end mode. Pairs are matched by
position, and the two files must hold the same number of reads.

**`--sample-name`** — sample identifier for the output JSON. Defaults to the
`--fwd` filename stem.

**`--max-reads`** (default 10,000) — reads, or pairs, to scan from the start of
the input; `0` scans all. The first reads of a run can be lower quality than
the rest, so scan more when the edge cases matter.

## Primers

**`--primer NAME=SEQ`** — a primer, or any site, in its 5′→3′ catalog form.
IUPAC codes are accepted. Repeat for more.

**`--pair FWD,REV`** — a known forward/reverse pair, by primer names. Repeat
for more.

**`--panel`** — a file of primers and pairs, one per line, fields separated by
whitespace. Blank lines and lines starting with `#` are skipped. It can be
combined with the flags above.

```text
primer  ITS3-KYO2  GATGAAGAACGYAGYRAA
primer  ITS4       TCCTCCGCTTATTGATATGC
pair    ITS3-KYO2  ITS4
```

**`--max-offset`** (default 10) — for the `pairs` and `orientation` counts, a
primer counts only when it starts within this many bases of its read end. A
site that matches a primer 150 bases into a read did not amplify it, and
counting it would make a documented but unused pair look present. `any` (or
`Inf`) removes the limit. The `sites` table and the hit patterns always keep
every hit, so internal sites and read-through stay visible.

**`--max-mismatch`** (default 2) and **`--allow-indels`** — the matching
tolerance. They mean the same as in [`remove-primers`](remove-primers.md).

## Performance

**`--threads`** (default 1) — threads for primer matching. A 10,000-pair
NovaSeq scan takes 0.2 s on one thread.

## Output

**`--output` / `-o`** — write JSON here instead of stdout.

**`--tsv`** — also write the `sites` table as TSV. Each row gives the most
common offset, the offset range, and the mismatch counts as `mismatches:reads`
pairs.

**`--compact`** — minified JSON. **`--compress-level`** — gzip level for a
`.gz` output path.

The JSON holds:

| Field | Meaning |
|---|---|
| `reads_scanned` | Reads, or pairs when `paired` is true |
| `max_offset` | The `--max-offset` used for `pairs` and `orientation`; `null` means no limit |
| `sites` | One entry per mate (`read`, or `R1` / `R2`), primer and strand: `reads`, `fraction`, and `offsets` and `mismatches` histograms |
| `combinations` | The 20 commonest hit patterns, then `combinations_other` for the rest |
| `pairs` | Per `--pair`: reads or pairs in each orientation |
| `orientation` | The same counts over all pairs together |

`strand` is `sense` when the primer occurs as given, and `antisense` when its
reverse complement does. `offset` counts bases from the end of the read the
primer reads from: the 5′ end for a sense hit and the 3′ end for an antisense
one. A primer at the start of its read has offset 0, and so does a reverse
primer's reverse complement at the end of a full-length read. Each primer
contributes at most one hit per strand: the leftmost match.

A pattern lists each hit as `NAME+` (sense) or `NAME-` (antisense), with
`R1[…] R2[…]` for pairs; `none` means no primer was found.

Orientation counts evidence for each direction, from hits within
`--max-offset`:

- **Single-end reads:** forward evidence is the forward primer as given, or
  the reverse primer's reverse complement. Reverse evidence is the mirror
  image.
- **Pairs:** forward evidence is the forward primer in R1 or the reverse
  primer in R2.

Each read or pair is then counted in exactly one of `forward`, `reverse`,
`conflicting` or `neither`. `complete_forward` and `complete_reverse` count
the reads or pairs where both primers were found, in that orientation.
