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
# #228, not a benchmark: read-level OMEGA_C instrument on the deep Zymo mocks
# (Zymo.1-3) of PRJEB42056, under the learn-time OMEGA_C 0 and 1e-40 fits from
# the sweep (sweep.slurm.sh must have finished). The foreign set is every host
# and blank ASV under the same fit. Output: sweep/label/<model>/.
set -euo pipefail
export LC_ALL=C
REPO=$SLURM_SUBMIT_DIR/dada2-rs
OUT=$SLURM_SUBMIT_DIR/sweep
BIN=$SLURM_SUBMIT_DIR/target/release/dada2-rs
echo "== dada2-rs $("$BIN" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

for m in run_all_oc0 run_all_oc1e-40; do
  L=$OUT/label/$m
  mkdir -p "$L/trace"
  for z in Zymo.1 Zymo.2 Zymo.3; do
    "$BIN" dada "$OUT/filtered/$z.fastq.gz" --sample-name "$z" \
      --error-model "$OUT/models/$m.json" --cluster-trace "$L/trace/$z.json" -o /dev/null
  done
  python3 "$REPO/dev/agp_etoh/label_reads.py" --dada2-rs "$BIN" --truth "$OUT/truth150.fa" \
    --traces "$L"/trace/Zymo.{1,2,3}.json --foreign-dada "$OUT/dada/$m" --samples "$OUT/samples.tsv" \
    --workdir "$L/work" --uniques "$L/uniques.tsv" --sweep "$L/sweep.tsv" \
    --threads "$SLURM_NTASKS" > "$L/summary.txt"
  echo "== $m"; cat "$L/summary.txt"
done
