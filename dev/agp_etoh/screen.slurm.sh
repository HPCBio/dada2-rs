#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 24
#SBATCH --mem=32g
#SBATCH -t 02:00:00
#SBATCH -J agp-screen-440
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #440, not a benchmark: learn-errors --screen-counts (PR #443) on PRJEB42056.
# run_all is refitted at OMEGA_C 0 and 1e-40 with the flag, every sample is
# denoised and the mocks are scored, then compared with the sweep's plain fits.
# Needs out/ (first run) and sweep/ (sweep.slurm.sh, label.slurm.sh).
set -euo pipefail
export LC_ALL=C
REPO=$SLURM_SUBMIT_DIR/dada2-rs            # analysis scripts (dev branch)
SRC=$SLURM_SUBMIT_DIR/dada2-rs-sc          # binary source (PR #443 branch)
OUT=$SLURM_SUBMIT_DIR/sc
SW=$SLURM_SUBMIT_DIR/sweep
mkdir -p "$OUT/summary"
for f in filtered kept.txt samples.tsv truth150.fa; do
  [ -e "$OUT/$f" ] || ln -s "$SLURM_SUBMIT_DIR/out/$f" "$OUT/$f"
done

module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
export CARGO_TARGET_DIR=$SLURM_SUBMIT_DIR/target-sc
(cd "$SRC" && cargo build --release --offline --locked)
BIN=$CARGO_TARGET_DIR/release/dada2-rs
echo "== dada2-rs $("$BIN" --version) ($(git -C "$SRC" rev-parse --short HEAD))"

A=$REPO/dev/agp_etoh
time env DADA2_RS="$BIN" DATA=/dev/null OUT="$OUT" JOBS="$SLURM_NTASKS" \
  MODELS_ONLY='^run_all$' LEARN_OMEGA_C="0 1e-40" LEARN_FLAGS=--screen-counts LEARN_SUFFIX=_sc \
  AUX_MODELS="run_all_oc0_sc run_all_oc1e-40_sc" \
  bash "$A/run_agp.sh" learn denoise eval aux

# Bring in the plain fits for comparison (links, after every step above).
for m in run_all_oc0 run_all_oc1e-40; do
  ln -sfn "$SW/models/$m.json" "$OUT/models/$m.json"
  ln -sfn "$SW/models/$m.log" "$OUT/models/$m.log"
  for d in dada eval aux; do ln -sfn "$SW/$d/$m" "$OUT/$d/$m"; done
done
S=$OUT/summary
python3 "$A/summarize_agp.py" --out "$OUT" --tsv "$S/long.tsv" --mocks "$S/mocks.tsv" \
  --models run_all_oc0,run_all_oc0_sc,run_all_oc1e-40,run_all_oc1e-40_sc \
  --pair run_all_oc0_sc run_all_oc1e-40 > "$S/summary.txt"
python3 "$REPO/dev/moving_pictures/model_rates.py" --ref "$OUT/models/run_all_oc0.json" \
  --tsv "$S/rates.tsv" "$OUT"/models/*.json > /dev/null
python3 "$A/birth_stats.py" --samples "$OUT/samples.tsv" --tsv "$S/births.tsv" \
  "$OUT"/aux/run_all_oc0 "$OUT"/aux/run_all_oc0_sc "$OUT"/aux/run_all_oc1e-40 "$OUT"/aux/run_all_oc1e-40_sc
for m in run_all_oc0_sc run_all_oc1e-40_sc; do
  echo "$m: $(grep -h 'converged' "$OUT/models/$m.log")"
done
cat "$S/summary.txt"
