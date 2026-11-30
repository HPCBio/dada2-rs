# Concordance guardrail — dada2-rs vs R DADA2

A CI sanity check that short `dada2-rs` runs stay consistent with R DADA2 on
small fixtures. It compares the **post-chimera ASVs and their counts** against a
**static R reference CSV** committed to the repo — CI never runs R.

This is a *guardrail*, not an exact-match test: different alignment kernels,
tie-breaks, and floating point mean the two will never be bit-identical. The
comparison is threshold-based and meant to catch **regressions or divergence**.

It checks **consistency**, not correctness: on small toy data neither dada2-rs nor
R DADA2 is ground truth, especially at denoising boundaries (Hamming-1/2 variants
near the abundance threshold), where the call is genuinely ambiguous and depth-
sensitive. The fixtures are sized so those boundary calls are reasonably stable
(see the depth note in `data/pacbio/README.md`); a handful of low-abundance,
near-neighbor differences is expected and benign — the `compare_to_reference.py`
breakdown labels them so.

## Pieces

| File | Role |
|---|---|
| `compare_to_reference.py` | Diffs a dada2-rs seqtab JSON vs the R reference CSV: recall, precision, log-count correlation, and per-cell differences (`--exact`, `--max-reads-moved[-frac]`). Pure stdlib. Warn-only by default; `--gate` to fail. |
| `run_illumina.sh` | dada2-rs paired-end pipeline → `seqtab.nochim.json`. `POOL=pseudo` switches denoising to `dada-pseudo` and enforces a positive control (below). |
| `run_pacbio.sh` | dada2-rs single-end PacBio pipeline → `seqtab.nochim.json` (k=5, to match R). |
| `train_pin.sh` | Sourced by both runners. `TRAIN_SAMPLES=<manifest>` pins the error-model training set (one sample name per line, as `write_reference.R --train-samples` and `pick_training_subset.py`); the run stops if `NBASES` would truncate it. `NBASES` accepts `1e8`-style values. Defaults: Illumina 1e8, PacBio 2e8, provisional ([training-set notes](../../docs/error-model-training.md)). |
| `write_reference.R` | Generates an R reference CSV in the R image, with a provenance file. Defines the CSV schema. |
| `reference/` | Committed reference CSVs (you generate these). |
| `data/pacbio/` | Committed subsampled PacBio fixture (you add this). |
| `data/illumina_pseudo/` | 4-sample MiSeq SOP fixture for the pseudo arms — the 2-sample `illumina` fixture cannot exercise priors (see below). Two references are built from it, one per pseudo semantics. |
| `../../.github/workflows/concordance.yml` | The workflow: PRs + branch pushes + manual on main. |

Both toy fixtures are committed under `dev/concordance/data/` (the repo-root
`data/` is gitignored — it holds the large local-only benchmark datasets — so CI
fixtures live here):

- **Illumina** (`data/illumina/`, ~0.9 MB): 2 samples of the MiSeq SOP tutorial
  data — the exact dataset used in the standard DADA2 tutorial (full set:
  <https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip>). The 2-sample
  subset here ships with the dada2 R package as its built-in test data.
- **PacBio** (`data/pacbio/`, ~7.5 MB): 2 samples × 5000 reads subsampled from a
  downsampled Sequel IIe 16S set (see `data/pacbio/README.md`). Denoises to ~93
  ASVs in ~20-30s.

Both run in CI today, and only their R reference CSVs generated to enable
the comparison.

## Simple reference CSV schema

Long format, one row per (ASV, sample) with count > 0, from `seqtab.nochim`:

```
sequence,sample,count
ACGT...,sam1,142
ACGT...,sam2,98
```

`compare_to_reference.py` upper-cases sequences and compares on **total count per
ASV** (summed across samples), which is robust to per-sample assignment noise.

## Generating a reference in the R image

Every R reference is generated in one pinned image, TADA's R image
(`ghcr.io/hpcbio/tada`, built in HPCBio/TADA#76), so a host R upgrade cannot make
a reference stale (#370). The current tag is `r4.6.2-dada2-1.42.0` (R 4.6.2,
Bioconductor 3.24, dada2 1.42.0), index digest
`sha256:e7fd9fe12c50c5036e117763a14be60544143321c2a0831dc7a792c53e2a143e`.
A new R or dada2 release means a new tag and regenerating every reference in
it, never mixing tags.

**Apptainer (cluster).** Compute nodes have no internet, so pull on the login
node:

```bash
apptainer pull tada.sif \
    docker://ghcr.io/hpcbio/tada@sha256:e7fd9fe12c50c5036e117763a14be60544143321c2a0831dc7a792c53e2a143e
apptainer exec --no-home --cleanenv --bind /home/groups \
    --env DADA2RS_R_IMAGE=ghcr.io/hpcbio/tada:r4.6.2-dada2-1.42.0@sha256:e7fd9fe1... \
    --env R_LIBS_USER=/nonexistent,R_ENVIRON_USER=/dev/null,R_PROFILE_USER=/dev/null \
    tada.sif Rscript dev/concordance/write_reference.R illumina <data-dir> <out.csv> ...
```

`--no-home` alone does not keep a host R library out where `/home` is bound by
site config; the `R_*_USER` overrides do. The provenance file lists
`.libPaths()`, which should show only `/usr/local/lib/R/...`.

**Docker (local, amd64 only).**

```bash
docker run --rm -v "$PWD":/w -w /w \
    -e DADA2RS_R_IMAGE=ghcr.io/hpcbio/tada:r4.6.2-dada2-1.42.0@sha256:e7fd9fe1... \
    ghcr.io/hpcbio/tada:r4.6.2-dada2-1.42.0 \
    Rscript dev/concordance/write_reference.R illumina data/illumina reference/illumina_seqtab_nochim.csv
```

**What a reference carries.** Next to `<stem>.csv`, `write_reference.R` writes
`<stem>.provenance.json` (image tag and digest from `DADA2RS_R_IMAGE`, R and
package versions, `.libPaths()`, `LC_COLLATE`, every parameter, md5 of the
training manifest and sample order, the input order) and
`<stem>.sessionInfo.txt`. CSV rows are in byte order, so the same reference is
byte-identical in any locale.

**Pin the input order of pooled references.** Pooled first-seen tie-breaks
follow input order (#260), and the default `sort(list.files())` follows the
glibc collation: the TADA image and the old el9 host put `F3D1_S189` and
`F3D150_S216` in opposite order under the same `en_US.UTF-8`. Pass
`--sample-order=FILE` (one sample name per line, `#` lines skipped) and keep the
file with the reference.

**Fixture references** (committed under `reference/`):

```bash
Rscript write_reference.R illumina data/illumina reference/illumina_seqtab_nochim.csv
Rscript write_reference.R pacbio data/pacbio reference/pacbio_seqtab_nochim.csv \
    AGRGTTYGATYMTGGCTCAG RGYTACCTTGTTACGACTT
```

The pseudo references are under [Regenerating the pseudo
reference](#regenerating-the-pseudo-reference).

**Full-scale references** (MiSeq 362, NovaSeq ITS2 30, PacBio 95, NovaSeq 16S
30) are too large to commit and live on the cluster under `data/r-references/`:
the original host-R 4.5.1 copies at the top level, and one subfolder per image
tag (`tada-r4.6.2-dada2-1.42.0/`) holding each reference with its provenance,
training manifest and `sample_order.txt`. MiSeq, ITS2, PacBio and the
binned-qual NovaSeq 16S reference regenerated in the image match the host-R
copies exactly: 0 `trans` cells differ and 0 differing cells in every table
(#370, #371).

The LOESS fit is not bit-portable: `err_out` differs by up to 2.2e-16 between
host R and the image. Usually nothing downstream moves. On the NovaSeq 16S
LOESS arm, though, the difference flipped a self-consistency call: 78 `errF`
`trans` cells, 39 reads and 4 ASVs moved. That arm is informational, since
binned-quality data needs the binned-qual errfun. This is also why references
are never mixed across images.

> **Parameters must match.** `write_reference.R` and the `run_*.sh` scripts use
> the same truncation/filter/error settings and `pool=FALSE`. If you change one,
> change both and regenerate the reference.

## Gates

Every compare step in `concordance.yml` runs with `--gate`, at one of two levels:

- `--exact` for arms that reproduce R (Illumina NW, both pseudo arms, PacBio
  k=5 NW): any differing sample × ASV count fails, and the differing cells are
  listed.
- **near** for arms that legitimately differ a little (PacBio k=7, WFA):
  `--min-recall 1 --min-precision 1 --max-reads-moved "$TOL_READS"
  --max-reads-moved-frac "$TOL_FRAC"` (10 reads or 0.1%, whichever is larger).

Sample names are matched after stripping FASTQ extensions, since R keeps them.
If a deliberate change moves an exact arm away from R, record why before
relaxing its gate.

## Local use

```bash
cargo build --release
dev/concordance/run_illumina.sh \
    ./target/release/dada2-rs dev/concordance/data/illumina /tmp/ill 4
dev/concordance/compare_to_reference.py \
    --rs /tmp/ill/seqtab.nochim.json \
    --reference dev/concordance/reference/illumina_seqtab_nochim.csv \
    --min-abundance 2
```

## The pseudo-pooling arm (issue #100)

`POOL=pseudo bash run_illumina.sh …` denoises with `dada-pseudo` and is compared
against a reference generated by `write_reference.R … --pool=pseudo`.

**It uses its own fixture, and that is not incidental.** On the 2-sample
`data/illumina` fixture, pseudo-pooling selects 8 priors that change *nothing*:
round 2 is identical to round 1, so the pseudo code path is untested while every
comparison still passes. `data/illumina_pseudo/` is 4 MiSeq SOP samples, where
priors rescue ~68 ASVs per direction.

To stop that failure mode recurring silently, `POOL=pseudo` runs a **positive
control**: an extra per-sample `dada` pass, with a hard failure if the pseudo
output is identical to it. A non-empty prior set is *not* sufficient evidence —
the inert fixture has one.

### A known gap is expected here

R re-fits the error model between its two pseudo rounds; dada2-rs deliberately does
not (see
[the finding](../../docs/findings/pseudo-pooling-priors-vs-error-model.md)). On this
fixture that costs **recall 0.974 / precision 0.993** — 4 low-abundance ASVs R calls
and we do not. Running our opt-in emulation instead
(`--reestimate-err-between-rounds`) scores **1.000 / 1.000** against the same
reference, which is how we know the residual is entirely the re-fit rather than
drift. `PSEUDO_MIN_RECALL` / `PSEUDO_MIN_PRECISION` in the workflow are set below
the measured default-arm values so the known gap passes and a regression does not.

### Regenerating the pseudo reference

```bash
Rscript dev/concordance/write_reference.R illumina \
    dev/concordance/data/illumina_pseudo \
    dev/concordance/reference/illumina_pseudo_seqtab_nochim.csv --pool=pseudo
```

## The two pseudo arms

R's `dada(pool="pseudo")` re-fits the error model between its two rounds
(`dada.R:370-380` runs `errorEstimationFunction` on every pass, and the pseudo
loop does not break until `nconsist >= 2`) even when handed a fixed model. Per
Ben Callahan that regeneration is **not intended** — the model should be the
same in both rounds — so it is not what `dada-pseudo` does by default (#100).

Comparing our default against R's native output therefore measures two
different algorithms. Each arm is compared against a reference built the same
way:

| `POOL=` | `write_reference.R --pool=` | what it tests | result |
|---|---|---|---|
| `pseudo` | `pseudo` | R's native behaviour; `run_illumina.sh` adds `--reestimate-err-between-rounds` | 152 vs 152, exact |
| `pseudo-fixed-err` | `pseudo-fixed-err` | our default — one model across both rounds, the path users run | 148 vs 148, exact |

`pseudo-fixed-err` is not an R pooling mode. `write_reference.R` builds it by
hand: `dada(pool=FALSE)`, derive priors from round 1 by R's own rule
(`dada.R:400`, present in `>= PSEUDO_PREVALENCE` samples), then
`dada(priors=..., pool=FALSE)` with the **same** `err`.

The 152-vs-148 difference *between* the arms is R's re-estimation, isolated.
Do not read the native arm as evidence about our default: it is generated from
behaviour R does not intend, and on a fixture this small re-estimating happens
to find a few more low-abundance ASVs. #100 found the opposite on typical
data.
