# PRJEB42056: one MiSeq run, three body sites (#105)

The #105 testbed after the Moving Pictures pilot (`dev/moving_pictures/`). It is
Marotz et al. 2021 (mSystems 6:e01329-20, Qiita study 12610), a sample-storage
study. All 286 samples went through **one MiSeq run**
(190807_M05314_0201_000000000-CJT5L), one extraction-kit lot and one master-mix
lot. Nothing here is installed or part of the CLI.

- 12 subjects, each giving feces, saliva and skin (forehead and hand).
- Preservation arms, 12 subjects each. Feces and saliva have 7: frozen bulk,
  frozen swab, ethanol swab, ethanol buffer, and ethanol bulk at three volumes.
  Skin has 3: frozen swab, ethanol swab, ethanol buffer. The frozen arms
  (24 samples per site) are the main comparison between sites; the ethanol arms
  vary biomass and depth within a subject and site.
- 8 Zymo mocks (Zymo.1–3 have 10–17k reads, Zymo.4–8 0.1–1k), 32 extraction
  blanks and 6 ethanol blanks.
- **Plate = sample type:** plate 1 feces, plate 2 saliva, plate 3 skin plus all
  mocks, each with its own primer plate. The sequencing run is shared, but PCR
  is not, so a site difference includes a plate difference.

Reads: single-end, mostly 151 nt, 515F primer already removed, unbinned MiSeq
qualities (Q40 is near-absent: 0–3 bases per sample). Fetch them from ENA FTP:
NCBI's `sra-reads-be` FASTQ endpoint serves SRA Lite, with every quality set to
Q30. The read headers carry no flowcell; "one run" rests on the Qiita `runid`.

| Path | Purpose |
| --- | --- |
| `make_samples.py` | SRA run table → `samples.tsv` (kind, site, preservation, collection, subject, plate) |
| `run_agp.sh` | Steps: setup, filter (150 nt, max-ee 2), learn, denoise, aux, eval, converge, trace |
| `agp.slurm.sh` | Cluster job: build, then every step |
| `sweep.slurm.sh` | #228/#440 job: `run_all` at learn-time OMEGA_C 0…1e-10, convergence ladder, traces, summaries |
| `saturation_buckets.py` | Substitutions by correction-p bucket (≥1e-40, below, underflow) from cluster traces |
| `label.slurm.sh` | #228 job: label_reads.py on Zymo.1–3 under the OMEGA_C 0 and 1e-40 fits, and birth diagnostics for every sweep model (after the sweep) |
| `cluster0_share.py`, `cluster0.slurm.sh` | Share of an OMEGA_C 0 fit's substitutions from cluster-0 members that fail the k-mer screen (cluster 0 is compared unscreened) |
| `screen.slurm.sh` | #440 job: `learn-errors --screen-counts` (PR #443) at OMEGA_C 0 and 1e-40 against the plain fits |
| `birth_stats.py` | Truth-free check (dada2#836): share of ASVs born one substitution away, and their birth quality, per model and group |
| `label_reads.py` | #228 read-level instrument: label mock uniques (allele / chimera / foreign / other), score every OMEGA_C threshold from one cluster trace, calibration of allele copies' p |
| `summarize_agp.py` | Per sample × model: failed reads, ASVs, training membership; group matrices; ASV-set agreement; mock tp/near/fp |

Arm A uses `dev/moving_pictures/sample_deviance.py --id-col sample --group-col site`
and rates `dev/moving_pictures/model_rates.py`.

Models (`run_agp.sh`), each fitted at OMEGA_C 0 and 1e-40 (#440):

| Model | Training samples | nbases |
| --- | --- | --- |
| `run_default` | all, in name order | 1e8 (default; trains on a prefix) |
| `run_all` | all | unlimited |
| `host_all` | all host samples | unlimited |
| `frozen_{feces,saliva,skin}` | frozen arm of one site | unlimited |
| `site_{feces,saliva,skin}` | every arm of one site | unlimited |

The training samples are recorded in `models/<model>.log` (`--verbose` lists
every file loaded). Truth: the 9 V4 alleles cut from the ZymoBIOMICS genomes
(`dev/truth/insilico_pcr.py`, 515F/806R), all distinct at 150 nt.

## Results (job 49917, 2026-12-13)

All 286 samples passed filtering. `run_default` trained on 59 of 286 samples:
in name order those are the 38 blanks, then subjects S1 and S10. Outputs:
cluster `results/2026-12-13-agp-etoh-105/out`, local copy
`dada2-rs-data/PRJEB42056/agp_out` without the filtered FASTQ.

**The training set barely matters on this run.** At OMEGA_C 0, Q35–40 rates
against `run_all` span 0.95–1.38×; skin-trained models are highest (skin is the
shallowest site). Swapping the shared model for any site's frozen-arm model, or
for the 59-sample default, moves each group's failed fraction by ≤0.001 and its
ASVs by ≤2%. Every deep mock recovers all 9 alleles under every model.

**Per-sample fit (arm A).** At OMEGA_C 0 the per-sample counts sum to
`run_all`'s `trans` exactly. Own-site frozen models score ≈1 on their own group
(feces 1.07, saliva 1.11, hand 1.03). Pooled O/E under `run_all`: saliva
1.03–1.05, feces 1.08–1.13, hand 1.19–1.29, forehead 1.30–1.44. Per-sample O/E
follows the failed-read fraction (Spearman 0.93, n = 240 host samples), not
depth (−0.35).

**OMEGA_C 1e-40 (#440) is the largest effect.** Reads dada leaves uncorrected
carry ~57% of the fitted substitutions (1.04% → 0.45% per base), and Q35–40
rates fall to 0.13–0.26×. Host ASVs rise 2–8% (feces and saliva +5–8%), with
92.5–98% of ASVs shared. In the deep mocks:

| Mock | Reads in TP ASVs, OMEGA_C 0 → 1e-40 | Reads in ASVs 1–3 edits from truth |
| --- | --- | --- |
| Zymo.1 | 88.2% → 96.4% | 9.6% → 1.3% |
| Zymo.2 | 90.6% → 96.3% | 6.9% → 0.8% |
| Zymo.3 | 81.2% → 86.1% | 5.7% → 0.8% |

ASVs more than 3 edits from truth barely change (23→24, 29→33, 44→45; about
half are also host ASVs, i.e. cross-talk or contamination).

The near ASVs at OMEGA_C 0 are systematic sequencing errors. In all three deep
mocks, 20–28% of Lactobacillus reads carry C→T at position 60, and Bacillus
reads carry T→G at position 100, called at Q14–16 (the true base averages
Q22–24). No host sample has either variant. The two fits give similar rates at
Q14–16, but the OMEGA_C 0 fit's inflated high-quality rates halve the
probability of every other base matching. That halves λ for a one-error read,
so 255–292 copies look too many to be errors:

| Variant | Fit | λ | E | log10 p | Outcome (matches dada) |
| --- | --- | --- | --- | --- | --- |
| Lactobacillus pos 60 | OMEGA_C 0 | 0.0166 | 51 | −90.8 | born as ASV |
| Lactobacillus pos 60 | 1e-40 | 0.0331 | 102 | −36.4 | absorbed |
| Bacillus pos 100 | OMEGA_C 0 | 0.0359 | 96 | −57.4 | born as ASV |
| Bacillus pos 100 | 1e-40 | 0.0734 | 196 | −9.9 | absorbed |

(λ from each read's mean quality per position; E uses the reads within 3 edits
of the allele; OMEGA_A 1e-40.)

Zymo.4–7 (0.1–0.9k reads) lose alleles with depth (8, 7, 2, 1 of 9). Zymo.8
(1,014 reads) matches none: a failed or mislabelled well.

Open: are the extra host ASVs at 1e-40 real? The mocks only show that the
near-truth false positives fall and the distant ones barely move.

## OMEGA_C assessment (#228, #440; jobs 50171, 50772)

The verdict is written up in `docs/findings/omega-c-calibration.md`.

`sweep.slurm.sh` refits `run_all` at learn-time OMEGA_C 0, 1e-80, 1e-40, 1e-20
and 1e-10. `label.slurm.sh` labels every mock read and runs the birth
diagnostics. The OMEGA_C 0 and 1e-40 refits are identical to job 49917.

### Learn-time OMEGA_C

Higher values attribute fewer reads, so 0 is the loosest setting and 1e-10 the
strictest tested. Mock reads in TP / near-truth / distant FP ASVs (%):

| Mock | 0 | 1e-80 | 1e-40 | 1e-20 | 1e-10 |
| --- | --- | --- | --- | --- | --- |
| Zymo.1 | 88.2/9.6/2.2 | 96.3/1.3/2.3 | 96.4/1.3/2.3 | 96.3/1.3/2.3 | 89.9/7.6/2.4 |
| Zymo.2 | 90.6/6.9/2.6 | 96.5/0.8/2.7 | 96.3/0.8/2.9 | 96.3/0.8/2.9 | 96.3/0.8/2.9 |
| Zymo.3 | 81.2/5.7/13.1 | 86.1/0.8/13.1 | 86.1/0.8/13.1 | 86.1/0.8/13.1 | 83.9/3.1/13.0 |

- 1e-80 to 1e-20 is flat. Both ends are worse: 0 counts chimeras and foreign
  reads as errors; 1e-10 drops real errors (Q10–24 rates 0.59× those at 0).
- Iterations to converge: 6 at 0, 7–8 from 1e-80 to 1e-20, 10 (the default
  cap) at 1e-10. R warns above 1e-10 during self-consistency (`dada.R:221`).
- Host ASVs per sample rise with OMEGA_C (feces EtOH 200 / 212 / 221 at 0 /
  1e-40 / 1e-10); the failed fraction moves by at most 0.003.
- No member p underflows to 0 on 150 nt reads. The substitutions that 1e-40
  excludes (56%) all have 0 < p < 1e-40, so #228's saturation problem is a
  long-read one.
- OMEGA_C > 1 counts no substitutions, yet `learn-errors` writes plausible rates
  (the +1 pseudocount over `tot`): #441.

### Dada-time OMEGA_C (read level)

`label_reads.py` labels each unique in Zymo.1–3:

| Label | Rule |
| --- | --- |
| allele | ≤ 2 edits from a truth allele, or ≤ 10 and no closer to a foreign ASV |
| chimera | a two-parent join of truth alleles with ≤ 1 mismatch |
| foreign | ≤ 4 edits from a host or blank ASV |

Every threshold is then scored from one cluster trace. Pooled, under the 1e-40
learn-time model:

| dada OMEGA_C | Allele reads in own ASV | Allele reads lost | Non-allele reads in true ASVs |
| --- | --- | --- | --- |
| 0 | 99.40% | 0 | 1,593 (4.2%) |
| 1e-100 | 99.40% | 0 | 793 (2.1%) |
| 1e-40 | 99.23% | 0.17% | 605 (1.6%) |
| 1e-20 | 97.22% | 2.2% | 390 (1.1%) |
| > 1 (no correction) | 64.6% | 34.9% | 0 |

- 1e-40 is the knee. Moving from 0 rejects about 990 non-allele reads and loses
  about 60 allele reads. Moving on to 1e-20 loses about 750 more allele reads
  and rejects only about 215 more non-allele reads.
- The learn-time model matters more. Allele reads stuck in near-truth ASVs are
  7.3% under the OMEGA_C 0 model and 0.5% under 1e-40.
- No correction (OMEGA_C > 1; benjjneb/dada2#1215 suggests it may estimate
  abundance better) halves Lactobacillus (0.23 → 0.12 of reads in all three
  mocks). Lactobacillus carries the systematic Q14–16 error at position 60, so
  counting only error-free reads penalises it.
- The Salmonella a1:a2 ratio (6:1 in the genome) is 6.7, 5.7 and 16.6 in
  Zymo.1–3, and barely moves with OMEGA_C.

### Abundance against Zymo Standard I

The mocks are ZymoBIOMICS Standard I (equal genomic DNA per bacterium); the
Standard II log composition does not fit them. Expected 16S fractions are
DNA ÷ genome size × 16S copies, from the D6310 manual's Table 2 (the formula
reproduces Standard II's published 95.9% Listeria). They are in
`truth/zymo_std1_16s_expected.tsv` in the data root.

log2(observed / expected), 1e-40 learn-time model:

| Species | Expected | dada 1e-40 (Zymo.1/2/3) | No correction |
| --- | --- | --- | --- |
| Staphylococcus | 0.155 | −3.1 / −2.7 / −2.8 | −3.0 / −2.5 / −2.8 |
| Enterococcus | 0.099 | −1.7 / −1.5 / −1.3 | −1.7 / −1.4 / −1.2 |
| Listeria | 0.141 | −1.2 / −1.6 / −1.4 | −0.9 / −1.3 / −1.1 |
| Pseudomonas | 0.041 | +1.5 / +1.6 / +1.4 | +1.7 / +1.7 / +1.7 |
| Salmonella | 0.104 | +0.9 / +1.0 / +0.9 | +1.2 / +1.3 / +1.2 |
| E. coli | 0.101 | +0.8 / +0.9 / +0.9 | +1.1 / +1.2 / +1.2 |
| Lactobacillus | 0.185 | +0.3 / +0.3 / +0.1 | −0.6 / −0.5 / −0.7 |
| Bacillus | 0.174 | 0.0 / −0.3 / +0.2 | −0.1 / −0.4 / −0.1 |
| mean \|log2\| | | 1.18 / 1.24 / 1.11 | 1.29 / 1.29 / 1.24 |

- Wet-lab bias (extraction, PCR) dominates: Staphylococcus about 7× under,
  Gram-negatives 2–3× over.
- No correction is further from expected in all three mocks under both
  learn-time models. Under the OMEGA_C 0 model, mean |log2| at dada 1e-40 is
  1.14 / 1.19 / 1.08: the learn-time choice barely moves abundance accuracy.

### A check that needs no truth set

Ben Callahan suggests birth diagnostics (benjjneb/dada2#836): ASVs born one
substitution from their parent, at low quality, point to a model that
struggles at low quality. `birth_stats.py` gives the share of single-substitution
births with birth quality below 25:

| Learn-time OMEGA_C | Hosts (240 samples) | Mocks |
| --- | --- | --- |
| 0 | 3.9% (97) | 44% (4 of 9) |
| 1e-80, 1e-40, 1e-20 | 1.6% (41–46) | 0% |
| 1e-10 | 1.8% | 17% (1 of 6) |

The near-truth false positives of the mocks also appear in host samples under
an OMEGA_C 0 model, mostly in feces (7.1% vs 3.0%). A user can run this check
on their own data. The ~2,000 extra host ASVs at 1e-40 are not low-quality
single-substitution births; whether they are real is still open.

### Where the extra substitutions come from (jobs 50776, 50780)

At OMEGA_C 0, 49.6% of counted substitutions come from cluster-0 members that
fail the k-mer screen against their centre: 94,223 reads, nearly all
singletons, about 52 mismatches each. Cluster 0 is compared without the screen
in every dada run, so these reads keep an alignment there. Boundary reads
(0 < p < 1e-40, passing the screen) carry 6.3% (`cluster0_share.py`).

`learn-errors --screen-counts` (PR #443, closed unmerged) counts only reads
passing the screen:

| | 0 | 0 + screen | 1e-40 | 1e-40 + screen |
| --- | --- | --- | --- | --- |
| Near-truth reads, Zymo.1 / 2 / 3 (%) | 9.6 / 6.9 / 5.7 | 3.7 / 0.8 / 0.8 | 1.3 / 0.8 / 0.8 | 1.3 / 0.8 / 0.8 |
| Q35–40 rate vs 0 | 1.00 | 0.30 | 0.18 | 0.18 |
| Low-Q single-substitution births, hosts / mocks | 3.9% / 44% | 2.0% / 0% | 1.6% / 0% | 1.6% / 0% |
| Feces EtOH ASVs per sample | 200 | 209 | 212 | 212 |

The screen fixes two of three mocks; the boundary reads account for the rest.
At 1e-40 it changes nothing, so 1e-40 subsumes it.

