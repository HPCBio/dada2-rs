#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 24
#SBATCH --mem=32g
#SBATCH -t 04:00:00
#SBATCH -J agp-omegac-228
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #228 / #440, not a benchmark: learn-time OMEGA_C sweep on PRJEB42056.
# Reuses the filtered reads of the first run (out/). run_all is refitted at
# OMEGA_C 0, 1e-80, 1e-40, 1e-20 and 1e-10; every sample is denoised under each
# fit and the mocks are scored. A --max-consist 1..7 ladder (OMEGA_C 0, 1e-40,
# 1e-10) tracks convergence, and per-sample cluster traces under the OMEGA_C 0
# fit give the correction-p buckets. Summaries go to sweep/summary/.
set -euo pipefail
export LC_ALL=C
P=/home/groups/hpcbio/projects/hpcbio/2026-04-14-dada2-rs
REPO=$SLURM_SUBMIT_DIR/dada2-rs
OUT=$SLURM_SUBMIT_DIR/sweep
mkdir -p "$OUT/summary"
for f in filtered kept.txt samples.tsv truth150.fa; do
  [ -e "$OUT/$f" ] || ln -s "$SLURM_SUBMIT_DIR/out/$f" "$OUT/$f"
done

module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
export CARGO_TARGET_DIR=$SLURM_SUBMIT_DIR/target
(cd "$REPO" && cargo build --release --offline --locked)
BIN=$CARGO_TARGET_DIR/release/dada2-rs
echo "== dada2-rs $("$BIN" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

time env DADA2_RS="$BIN" DATA="$P/data/PRJEB42056" OUT="$OUT" JOBS="$SLURM_NTASKS" \
  MODELS_ONLY='^run_all$' LEARN_OMEGA_C="0 1e-80 1e-40 1e-20 1e-10" \
  CONV_OMEGA_C="0 1e-40 1e-10" TRACE_MODEL=run_all_oc0 \
  bash "$REPO/dev/agp_etoh/run_agp.sh" learn denoise eval converge trace

A=$REPO/dev/agp_etoh; M=$REPO/dev/moving_pictures; S=$OUT/summary
python3 "$A/summarize_agp.py" --out "$OUT" --tsv "$S/long.tsv" --mocks "$S/mocks.tsv" \
  --models run_all_oc0,run_all_oc1e-80,run_all_oc1e-40,run_all_oc1e-20,run_all_oc1e-10 \
  --pair run_all_oc0 run_all_oc1e-40 > "$S/summary.txt"
python3 "$M/model_rates.py" --ref "$OUT/models/run_all_oc0.json" --tsv "$S/rates.tsv" \
  "$OUT"/models/*.json > /dev/null
python3 "$M/model_rates.py" --ref "$OUT/models/run_all_oc0.json" --tsv "$S/converge.tsv" \
  "$OUT"/converge/*.json > /dev/null
python3 "$A/saturation_buckets.py" --samples "$OUT/samples.tsv" --tsv "$S/buckets.tsv" \
  "$OUT"/trace/*.json.gz > /dev/null
# Reproducibility: the OMEGA_C 0 and 1e-40 refits should match the first run's.
for oc in 0 1e-40; do
  cmp -s <(python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); print(d["err_out"], d["trans"])' "$OUT/models/run_all_oc$oc.json") \
         <(python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); print(d["err_out"], d["trans"])' "$SLURM_SUBMIT_DIR/out/models/run_all_oc$oc.json") \
    && echo "run_all_oc$oc: identical to first run" || echo "run_all_oc$oc: DIFFERS from first run"
done
echo "== summaries in $S"
