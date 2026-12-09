# Long amplicons: the ~4.4 kb rrn operon

*Issues [#21](https://github.com/HPCBio/dada2-rs/issues/21),
[#291](https://github.com/HPCBio/dada2-rs/issues/291) and
[#334](https://github.com/HPCBio/dada2-rs/issues/334). PRJEB72454, PacBio
Sequel IIe 16S–ITS–23S reads: 16 samples, four mock communities × four primer
pairs, 3.94M reads. Shared 32-CPU cluster slot.*

**Verdict:** amplicons over 3,500 bp now denoise at practical cost. Use
k = 7 and band 32, orient the reads first, and filter on length per primer
pair with `--max-ee 2`. No setting fixes the main limitation: under the default
error model, an allele that differs from a more abundant one **only by indels**
is absorbed into it. ITS-spanning amplicons have many such alleles.

## Settings

| Setting | Recommendation | Evidence |
|---|---|---|
| Orientation | Orient reads before `learn-errors`: `remove-primers --anchor` with three internal sites, or `vsearch --orient` against a matched reference | Deposited reads with primers removed arrive ~50/50 in orientation, and `remove-primers --orient` needs primers to match. Both methods agree on all but 3 of 3.94M reads; see [Orienting reads without primers](#orienting-reads-without-primers) |
| Length filter | Per primer pair, from the length distribution | 519F–2241R peaks at ~3.4 kb, so the run used 3,000–5,000 bp, not the paper's 3,500 |
| `--max-ee` | 2 | Keeps 73% of reads. At these lengths it is stricter than read quality ≥ 0.999. By-strand CCS reads (`/fwd`, `/rev`, ~23% of reads) pass at 37% |
| `--kmer-size` | 7 | Against k = 5: dada 102 → 19.5 min, learn-errors 18 → 6 min. After bimera removal, 15 of 16 samples have identical ASV sets; one sample loses a 7-read ASV |
| `--band` | 32 (the PacBio default) | Bands 16, 32 and 64 give identical ASVs on four samples, one per mock; 128 swaps one 16-read ASV and costs 27–42% more time |
| Gap model | Default (ends-free, linear) | Global ends with affine gaps cost 4.3× the dada time and recovered no more indel variants ([#416](https://github.com/HPCBio/dada2-rs/issues/416)) |

## Orienting reads without primers

`remove-primers --anchor` orients these reads without a reference. It leaves
0.11% of reads unoriented, against 0.04% for `vsearch --orient` with a reference
built from the samples' own reads. Nearly all of those reads are fragments or
error-laden reads that length and `--max-ee` filtering removes anyway
([#411](https://github.com/HPCBio/dada2-rs/issues/411),
[#421](https://github.com/HPCBio/dada2-rs/pull/421)).

Run on all 16 raw files with three sites, given in sense-strand form:

- 806R (rc): `ATTAGAWACCCBNGTAGTCC`
- 926F: `AAACTYAAAKGAATTGRCGG`
- 1391R (rc): `TGYACACACCGCCCGTC`

| | Reads |
|---|---:|
| Same strand as vsearch | 3,938,187 |
| Other strand from vsearch | 3 |
| Unanchored | 4,456 (0.113%; vsearch oriented 3,288) |
| Tied | 10 |

The comparator's reference was 500 of each sample's own reads, chosen because
they carry the 16S ~1390 motif, so it matched each sample better than a
public database would. Of the three reads the two methods disagree on, two
mapped to an ASV, and in both cases vsearch had the strand right.

- **Use three sites.** Without 926F, 0.30% of reads are unanchored, 2.7× as
  many.
- **Unanchored reads are mostly reads the filters remove anyway.**
  - 1,135 are fragments that do not reach the 16S sites. They have a median
    length of 1,270 bp, and 14% fall inside the 3,000–5,000 bp window.
  - 1,004 are full length, but their median identity to their ASV is only
    97.2%.
  - 2,327 match no ASV at ≥ 90% identity.

  Only 260 unanchored reads are both inside the length window and ≥ 99%
  identical to an ASV. The job-38864 filters passed 2.89M reads, so that is
  0.009% of them. The worst-hit ASV loses 18 of 8,233 reads (0.2%).
- **The sites are conserved in these mocks.** 3,374 of the 3,383 ASVs match
  all three sites within 2 mismatches, and one matches none. The ASVs that at
  first looked over-represented among unanchored reads match all three sites
  exactly. What sets them apart is that they produce more fragments: 53 of
  57 unanchored reads in the worst case were fragments.
- **A site that does not match casts no vote,** so a read is lost only when
  every site misses.

The two methods depend on different things. vsearch counts k-mers shared
between the whole read and a reference, so it needs a reference that covers
the sample's taxa. Anchors match about 60 bases at three sites, so they
need those sites to be conserved in the sample's taxa. Use vsearch when a
matched reference exists. Use anchors when none does, or to orient and
filter in one step, and keep the reads `--unanchored-out` sets aside.

## Indel-only alleles are absorbed

A spike-in test moved reads onto 72 indel-only variants (1–100 bp, in 16S, ITS
and 23S, at 2% and 20% of the parent). The default model recovered **none**,
whatever the band width. The aligner widens the band by the length difference,
so the pair aligns with no substitutions and gets its parent's λ.

`--indel-rates` with `--indel-end-zone 0` recovered 71 of 72. On the full run
it calls **44 indel-only ITS alleles (49.0k reads)** that the default merges
into their parents. Each differs from its parent by 92–251 bp: 39 are longer than
the parent and 5 shorter. It costs 1.8× the dada time. It also calls
recurrent homopolymer artifacts, chiefly a 1 bp deletion in a C×5 run at about
2% of every parent. [`flag_artifacts.py`](../scripts/flagging.md) is the
post-step that labels these. Details and the open questions are on
[#291](https://github.com/HPCBio/dada2-rs/issues/291) and
[#418](https://github.com/HPCBio/dada2-rs/issues/418).

Whether to recommend `--indel-rates` for ITS-spanning amplicons is not decided.
Without it, expect alleles that differ only by an insertion or deletion to
be reported as one ASV.

## Cost

Every pair with a sequence over 3,500 bp takes the scalar NW kernel. Band-only
storage ([#413](https://github.com/HPCBio/dada2-rs/pull/413)) and the
anti-diagonal sweep ([#414](https://github.com/HPCBio/dada2-rs/pull/414)) cut
a 25k-read sample's pipeline from 938 s to 36 s. At ~1.5 kb, the scalar kernel
runs ~4.7× slower than the vectorized one when forced onto the same data. Most of
that gap is the vectorized path's batching.

Run at k = 7 with dereplication memory halved
([#415](https://github.com/HPCBio/dada2-rs/pull/415)):

| Step | Wall | Peak RSS |
|---|---:|---:|
| learn-errors | 6 min | 10 GB |
| dada (16 samples) | 19.5 min | 52 GB |

Compare time follows uniques × ASVs. At k = 5, a sample of the in-house mock
with pooled genomic DNA (379–585 ASVs) took 50–71 min of compare time; a Zymo
sample (34–45 ASVs) took 2–8 min.

## Not covered

- **ONT reads** of the same amplicons need their own error-model assessment
  ([#417](https://github.com/HPCBio/dada2-rs/issues/417)).
- **Truth sets** exist only for the Zymo samples
  (`dev/truth/rrn_operon/`). ATCC and the in-house mock are
  [#418](https://github.com/HPCBio/dada2-rs/issues/418).
