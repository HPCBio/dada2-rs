#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=8g
#SBATCH -t 00:30:00
#SBATCH -J agp-cluster0-228
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #228 / #440, not a benchmark: share of an OMEGA_C 0 fit's substitutions that
# come from cluster-0 members failing the k-mer screen. Reads the per-sample
# traces the sweep wrote under run_all_oc0 (sweep/trace/).
set -euo pipefail
REPO=$SLURM_SUBMIT_DIR/dada2-rs
OUT=$SLURM_SUBMIT_DIR/sweep
python3 "$REPO/dev/agp_etoh/cluster0_share.py" --tsv "$OUT/summary/cluster0.tsv" "$OUT"/trace/*.json.gz
