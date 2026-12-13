#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem=32g
#SBATCH -t 03:00:00
#SBATCH -J agp-etoh-105
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #105 / #440, not a benchmark: error-model representativeness on PRJEB42056
# (one MiSeq run: feces, saliva, skin × 12 subjects, 8 Zymo mocks, 38 blanks).
# Steps and models: dada2-rs/dev/agp_etoh/run_agp.sh. Submit from the results
# directory holding the dada2-rs checkout.
set -euo pipefail
export LC_ALL=C
P=/home/groups/hpcbio/projects/hpcbio/2026-04-14-dada2-rs
REPO=$SLURM_SUBMIT_DIR/dada2-rs

module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
export CARGO_TARGET_DIR=$SLURM_SUBMIT_DIR/target
(cd "$REPO" && cargo build --release --offline --locked)
BIN=$CARGO_TARGET_DIR/release/dada2-rs
echo "== dada2-rs $("$BIN" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

time env DADA2_RS="$BIN" DATA="$P/data/PRJEB42056" TRUTH="$P/data/PRJEB42056/truth/zymo_v4_515f806r.fa" \
  OUT="$SLURM_SUBMIT_DIR/out" JOBS="$SLURM_NTASKS" \
  bash "$REPO/dev/agp_etoh/run_agp.sh" setup filter learn denoise aux eval
