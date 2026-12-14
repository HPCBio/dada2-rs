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
