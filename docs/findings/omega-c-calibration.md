# OMEGA_C: 1e-40 holds in dada; 0 is the weak point in learn-errors

**Verdict** (one MiSeq run, PRJEB42056, three deep Zymo mocks):

- **In `dada`, `OMEGA_C = 1e-40` is at the knee.** Moving from 0 to 1e-40 keeps
  about 990 non-allele reads out of true ASVs and loses about 60 allele reads
  (0.17%). Going stricter costs far more allele reads than it saves.
- **In `learn-errors`, the R default of 0 is the weak point.** It counts
  every read attached to a cluster as an error copy, and half of what it
  counts comes from unrelated singletons parked in cluster 0, which is
  compared without the k-mer screen. That inflates high-quality error rates,
  and frequent systematic low-quality errors then become ASVs one substitution
  from a true allele. Fitting at 1e-80 to 1e-20 removes most of them
  (near-truth reads 6–10% → at most 1.3%), and that range is flat.
- **No correction (`OMEGA_C` > 1) is not a better abundance estimate here.**
  It halves *Lactobacillus*, which carries a systematic error, and is slightly
  further from the expected composition in every mock.

No default changes on one run. `learn-errors` keeps R's 0 for parity until a
second run (paired-end or binned quality, with a mock) confirms the learn-time
result ([issue 440](https://github.com/HPCBio/dada2-rs/issues/440)).

## Two roles, two instruments

`OMEGA_C` is applied after clustering: a member is attributed to its cluster
centre when its correction p, the unconditional Poisson tail
P(X ≥ abundance | E), is at least `OMEGA_C` (`calc_pA(…, prior = true)`, as
Ben Callahan describes in
[benjjneb/dada2#841](https://github.com/benjjneb/dada2/issues/841)). It plays
two roles:

| Where | Default | What it decides | Visible to ASV scoring? |
| --- | --- | --- | --- |
| `dada` | 1e-40 | which reads count toward an ASV | no: clusters are fixed first |
| `learn-errors` | 0 (R `learnErrors`) | which reads feed the transition counts | yes: it changes the model |

Higher values attribute fewer reads, so 0 is the loosest setting. The
dada-time role needs a read-level instrument; the learn-time role can be scored
with `reference-eval`, which is why the
[OMEGA_A probe](omega-a-calibration.md) left `OMEGA_C` open.

## Data

PRJEB42056 (Marotz et al. 2021): one MiSeq run, 150 nt single-end V4,
unbinned qualities. Feces, saliva and skin from 12 subjects under several
preservation methods, 38 blanks, and 8 ZymoBIOMICS Standard I mocks. Zymo.1–3
are deep (10–17k reads) and carry the read-level results. Truth is the nine V4
alleles from the Zymo genomes, cut to 150 nt. All models are `run_all`, fitted
on all 286 samples. Scripts and tables:
[`dev/agp_etoh/`](https://github.com/HPCBio/dada2-rs/tree/main/dev/agp_etoh);
cluster jobs 49917, 50171 and 50772.

## Learn-time OMEGA_C

Mock reads in true / near-truth (1–3 edits) / distant false-positive ASVs (%),
with `dada` at 1e-40:

| Mock | 0 | 1e-80 | 1e-40 | 1e-20 | 1e-10 |
| --- | --- | --- | --- | --- | --- |
| Zymo.1 | 88.2/9.6/2.2 | 96.3/1.3/2.3 | 96.4/1.3/2.3 | 96.3/1.3/2.3 | 89.9/7.6/2.4 |
| Zymo.2 | 90.6/6.9/2.6 | 96.5/0.8/2.7 | 96.3/0.8/2.9 | 96.3/0.8/2.9 | 96.3/0.8/2.9 |
| Zymo.3 | 81.2/5.7/13.1 | 86.1/0.8/13.1 | 86.1/0.8/13.1 | 86.1/0.8/13.1 | 83.9/3.1/13.0 |

- **Mechanism.** At 0, reads that `dada` would leave unattributed carry about
  57% of the fitted substitutions, and the Q35–40 rates come out 5.5× those of
  the 1e-40 model. Most of them are not boundary reads (see
  [below](#where-the-extra-substitutions-come-from)).
  Higher mismatch rates lower every read's λ. The near-truth ASVs are systematic
  Q14–16 errors present in 20–28% of an allele's reads (*Lactobacillus*
  position 60 C→T, *Bacillus* position 100 T→G). Under the 0 model their
  abundance p clears `OMEGA_A`. Under the 1e-40 model it does not
  (*Bacillus*: log10 p −57 vs −10).
- **Both ends fail.** 1e-10 starts excluding real errors (Q10–24 rates 0.59×
  those at 0), and the near-truth reads come back on two mocks. Distant false
  positives do not move at any value.
- **R's reasons for 0.** *Convergence:* every fit converged, but stricter
  values take longer: 6 iterations at 0, 7–8 from 1e-80 to 1e-20, 10 (the
  default cap) at 1e-10. R warns above 1e-10 during self-consistency
  (`dada.R:221`). *More conservative:* true of the total (host ASVs per sample,
  feces EtOH: 200 at 0, 212 at 1e-40, 221 at 1e-10), but the extra
  conservatism comes with more false positives next to true alleles.
- **No underflow on short reads.** No member's p underflows to 0 on 150 nt
  reads. The excluded substitutions all have 0 < p < 1e-40, so the p = 0
  asymmetry seen on pooled HiFi
  ([issue 228](https://github.com/HPCBio/dada2-rs/issues/228)) is a long-read
  question.
- `OMEGA_C` > 1 counts no substitutions, yet `learn-errors` still writes
  plausible rates from its pseudocount
  ([issue 441](https://github.com/HPCBio/dada2-rs/issues/441)).

## Where the extra substitutions come from

Every `dada` run, including each `learn-errors` iteration, compares all reads
to cluster 0 without the k-mer screen (R `Rmain.cpp` `b_compare(…, 1.0, …)`;
the initial compare in `src/dada.rs`). A read far from every centre therefore
keeps an alignment to cluster 0. If it is a singleton it is never born (its
conditional p is 1) and no other centre is compared with it, so it stays
there. At `OMEGA_C` 0 its mismatches, about 52 per read, are counted as
sequencing errors. Under the full OMEGA_C 0 model
(`dev/agp_etoh/cluster0_share.py`, job 50776):

| Members | Reads | Share of counted substitutions |
| --- | --- | --- |
| cluster 0, failing the k-mer screen (0.42) | 94,223 (94,218 uniques) | **49.6%** |
| any cluster, passing, 0 < p < 1e-40 | 38,077 | 6.3% |
| any cluster, passing, p ≥ 1e-40 | 1,825,151 | 43.7% |
| cluster 0, failing, p ≥ 1e-40 | 1,894 | 0.4% |

A direct test (PR #443, closed unmerged; job 50780) counted a read only if
it passes the k-mer screen against its own centre, leaving clustering
unchanged:

| | 0 | 0, screened counts | 1e-40 | 1e-40, screened counts |
| --- | --- | --- | --- | --- |
| Near-truth reads, Zymo.1 / 2 / 3 (%) | 9.6 / 6.9 / 5.7 | 3.7 / 0.8 / 0.8 | 1.3 / 0.8 / 0.8 | 1.3 / 0.8 / 0.8 |
| Q35–40 rate vs plain 0 | 1.00 | 0.30 | 0.18 | 0.18 |
| Low-Q single-substitution births, hosts / mocks | 3.9% / 44% | 2.0% / 0% | 1.6% / 0% | 1.6% / 0% |

- **The unrelated singletons are the main cause.** Dropping them alone fixes
  two of the three mocks and removes the low-quality births from the mocks.
- **They are not the whole cause.** Zymo.1 keeps 3.7% near-truth reads and the
  high-quality rates stay 1.65× those at 1e-40: the boundary reads matter too.
- **At 1e-40 the screen is a no-op** (identical ASVs in every group): the far
  singletons already have p far below 1e-40. Fitting at 1e-40 does everything
  the screen does, so the screen was not merged.

## Dada-time OMEGA_C: the read-level instrument

`dev/agp_etoh/label_reads.py` labels every unique in a mock's cluster trace by
what it is:

| Label | Rule |
| --- | --- |
| allele | ≤ 2 edits from a truth allele, or ≤ 10 and no closer to a foreign ASV |
| chimera | a two-parent join of truth alleles with ≤ 1 mismatch |
| foreign | ≤ 4 edits from an ASV found in a host or blank sample |

Clusters do not depend on `OMEGA_C`, so one `dada --cluster-trace` run scores
every threshold. Pooled Zymo.1–3, under the 1e-40 learn-time model:

| dada `OMEGA_C` | Allele reads in own ASV | Allele reads lost | Non-allele reads in true ASVs |
| --- | --- | --- | --- |
| 0 | 99.40% | 0 | 1,593 (4.2%) |
| 1e-100 | 99.40% | 0 | 793 (2.1%) |
| **1e-40** | **99.23%** | **0.17%** | **605 (1.6%)** |
| 1e-20 | 97.22% | 2.2% | 390 (1.1%) |
| 1e-10 | 95.76% | 3.6% | 114 (0.3%) |
| > 1 (no correction) | 64.6% | 34.9% | 0 |

- **Foreign reads** (cross-talk and contamination) are almost all rejected by
  1e-100 (811 → 13 reads at 1e-40). What passes 1e-40 is chimeras (307) and
  reads more than 10 edits from any allele (285).
- **Calibration.** 0.6% of allele-copy reads sit below 1e-40. Ben calls the
  p-value a discriminating score rather than a true p-value, because of model
  misspecification
  ([benjjneb/dada2#1215](https://github.com/benjjneb/dada2/issues/1215)), and
  the tail is consistent with that.
- **The learn-time model matters more.** Allele reads stuck in near-truth ASVs
  are 7.3% under the 0 model and 0.5% under 1e-40, and no dada-time threshold
  reaches them.

## Abundance: no correction is not better

Ben suggests `OMEGA_C = 1`, counting only error-free reads, may estimate
relative abundance better
([benjjneb/dada2#1215](https://github.com/benjjneb/dada2/issues/1215)). The
expected 16S composition of Standard I is derived from equal genomic DNA per
bacterium, divided by genome size and multiplied by 16S copy number (Zymo
D6310 Table 2; the same formula reproduces Standard II's published 95.9%
*Listeria*). log2(observed / expected), 1e-40 model:

| Species | Expected | dada 1e-40 (Zymo.1/2/3) | No correction |
| --- | --- | --- | --- |
| *Staphylococcus* | 0.155 | −3.1 / −2.7 / −2.8 | −3.0 / −2.5 / −2.8 |
| *Enterococcus* | 0.099 | −1.7 / −1.5 / −1.3 | −1.7 / −1.4 / −1.2 |
| *Listeria* | 0.141 | −1.2 / −1.6 / −1.4 | −0.9 / −1.3 / −1.1 |
| *Pseudomonas* | 0.041 | +1.5 / +1.6 / +1.4 | +1.7 / +1.7 / +1.7 |
| *Salmonella* | 0.104 | +0.9 / +1.0 / +0.9 | +1.2 / +1.3 / +1.2 |
| *E. coli* | 0.101 | +0.8 / +0.9 / +0.9 | +1.1 / +1.2 / +1.2 |
| *Lactobacillus* | 0.185 | +0.3 / +0.3 / +0.1 | −0.6 / −0.5 / −0.7 |
| *Bacillus* | 0.174 | 0.0 / −0.3 / +0.2 | −0.1 / −0.4 / −0.1 |
| mean \|log2\| | | 1.18 / 1.24 / 1.11 | 1.29 / 1.29 / 1.24 |

- **Wet-lab bias dominates.** *Staphylococcus* is about 7× under, the
  Gram-negatives 2–3× over. Extraction and PCR bias are far larger than
  anything `OMEGA_C` does.
- **No correction is biased by taxon.** It penalises whichever taxon carries a
  systematic error: *Lactobacillus* loses half its reads. It is further from
  expected in all three mocks, under both learn-time models. Do not revisit
  `OMEGA_C` > 1 as an abundance estimator for Illumina amplicons.
- The *Salmonella* allele ratio (6:1 in the genome) is 6.7, 5.7 and 16.6 in
  Zymo.1–3 and does not move with `OMEGA_C`.

## A check that needs no truth set

Ben suggests reading the birth diagnostics
([benjjneb/dada2#836](https://github.com/benjjneb/dada2/issues/836)): many
ASVs born one substitution from their parent at low quality point to a model
that struggles at low quality. That is the near-truth false positive's
signature. Share of single-substitution births with `birth_qave` < 25:

| Learn-time `OMEGA_C` | Hosts (240 samples) | Mocks |
| --- | --- | --- |
| 0 | 3.9% (97 ASVs) | 44% (4 of 9) |
| 1e-80, 1e-40, 1e-20 | 1.6% (41–46) | 0% |
| 1e-10 | 1.8% | 17% (1 of 6) |

The mocks' false positives have a counterpart in host data, mostly in feces
(7.1% vs 3.0%). `dev/agp_etoh/birth_stats.py` runs the check on any run's
`dada --aux-outputs`.

## Consequences

- **`dada`: keep 1e-40.** It is the knee on the read-level curve.
- **`learn-errors`: 1e-40 is the candidate default**, anywhere from 1e-80 to
  1e-20 being equivalent. The change departs from R parity, so it waits for a
  second run ([issue 440](https://github.com/HPCBio/dada2-rs/issues/440)).
- **Guard the degenerate fit**: warn when the transition counts hold no
  substitutions ([issue 441](https://github.com/HPCBio/dada2-rs/issues/441)).
- **Do not retry a counting screen** as the fix: it explains the mechanism but
  is subsumed by 1e-40.
- **Revisit the k-mer screen work with this in mind.** The
  [KDIST cutoff decoupling](kdist-cutoff-decoupling.md) found that changing
  the learn-errors cutoff perturbs the error model. Cluster 0's unscreened
  compare, and which far reads stay attached to it, is one route by which the
  screen reaches the model at `OMEGA_C` 0.
- **Still open:** whether the roughly 2,000 extra host ASVs under a 1e-40 model
  are real; and the long-read case, where p underflows to 0 (MSA-1003 HiFi,
  [issue 228](https://github.com/HPCBio/dada2-rs/issues/228)).
