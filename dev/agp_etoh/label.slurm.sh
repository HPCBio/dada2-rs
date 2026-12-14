#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --mem=16g
#SBATCH -t 01:00:00
#SBATCH -J agp-label-228
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #228, not a benchmark. Needs the sweep (sweep.slurm.sh) to have finished.
# 1. Read-level OMEGA_C instrument on the deep Zymo mocks (Zymo.1-3) under
#    the learn-time OMEGA_C 0 and 1e-40 fits; foreign set = host and blank ASVs
#    under the same fit. Also per-species abundance at OMEGA_C 1e-40 and > 1.
# 2. Birth diagnostics (birth_ham, birth_qave; benjjneb/dada2#836) for every
#    sweep model, from dada --aux-outputs on all samples.
# Output: sweep/label2/ (label results) and sweep/summary/births.tsv.
set -euo pipefail
export LC_ALL=C
REPO=$SLURM_SUBMIT_DIR/dada2-rs
OUT=$SLURM_SUBMIT_DIR/sweep
BIN=$SLURM_SUBMIT_DIR/target/release/dada2-rs
A=$REPO/dev/agp_etoh
echo "== dada2-rs $("$BIN" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

for m in run_all_oc0 run_all_oc1e-40; do
  L=$OUT/label2/$m
  mkdir -p "$L/trace"
  for z in Zymo.1 Zymo.2 Zymo.3; do
    "$BIN" dada "$OUT/filtered/$z.fastq.gz" --sample-name "$z" \
      --error-model "$OUT/models/$m.json" --cluster-trace "$L/trace/$z.json" -o /dev/null
  done
  python3 "$A/label_reads.py" --dada2-rs "$BIN" --truth "$OUT/truth150.fa" \
    --traces "$L"/trace/Zymo.{1,2,3}.json --foreign-dada "$OUT/dada/$m" --samples "$OUT/samples.tsv" \
    --workdir "$L/work" --uniques "$L/uniques.tsv" --sweep "$L/sweep.tsv" \
    --abundance "$L/abundance.tsv" --threads "$SLURM_NTASKS" > "$L/summary.txt"
  echo "== $m"; cat "$L/summary.txt"
done

MODELS="run_all_oc0 run_all_oc1e-80 run_all_oc1e-40 run_all_oc1e-20 run_all_oc1e-10"
env DADA2_RS="$BIN" DATA=/dev/null OUT="$OUT" JOBS="$SLURM_NTASKS" AUX_MODELS="$MODELS" \
  bash "$A/run_agp.sh" aux
python3 "$A/birth_stats.py" --samples "$OUT/samples.tsv" --tsv "$OUT/summary/births.tsv" \
  $(for m in $MODELS; do echo "$OUT/aux/$m"; done)
