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
| `run_agp.sh` | Steps: setup, filter (150 nt, max-ee 2), learn, denoise, aux, eval |
| `agp.slurm.sh` | Cluster job: build, then every step |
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
