#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 48
#SBATCH --mem=128g
#SBATCH -t 24:00:00
#SBATCH -J mets-440
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #440 on PRJEB63378 (METS, NovaSeq 6000 V4, two runs with Zymo mocks): see
# mets.sh. Run from the results dir with this branch checked out in ./dada2-rs.
#
# Usage: sbatch mets.slurm.sh [STEP ...]   (default: every step)
set -euo pipefail
export LC_ALL=C
P=/home/groups/hpcbio/projects/hpcbio/2026-04-14-dada2-rs
S=$SLURM_SUBMIT_DIR
REPO=$S/dada2-rs
SIF=$P/results/2026-11-29-rref-image/tada_r4.6.2-dada2-1.42.0.sif

module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
export CARGO_TARGET_DIR=$S/target
(cd "$REPO" && cargo build --release --offline --locked)
export B=$CARGO_TARGET_DIR/release/dada2-rs
echo "== dada2-rs $("$B" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

export DATA=$P/data/PRJEB63378 OUT=$S/out JOBS=$SLURM_NTASKS
export TRUTH=$P/results/2026-12-13-agp-etoh-105/out/truth150.fa
export SILVA=/home/groups/hpcbio/data/dada2/SILVA138
export LMOD="apptainer exec --no-home --cleanenv --bind /home/groups $SIF Rscript $REPO/examples/external_errfun/loess_modified.R --floor-q=37"
steps=("$@")
[ ${#steps[@]} -gt 0 ] || steps=(filter learn denoise tables taxonomy compare)
time bash "$REPO/dev/omega_c/mets.sh" "${steps[@]}"
