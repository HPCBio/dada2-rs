#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 48
#SBATCH --mem=128g
#SBATCH -t 04:00:00
#SBATCH -J omega-c-440-iter
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #440 follow-up: NovaSeq learn-errors with --diag-dir, which keeps every
# iteration's trans / err_in / err_out (PR #444), to see what the forward fit
# cycles through. binned-qual and the external loess_modified fit, OMEGA_C 0
# and 1e-40, forward and reverse: 8 runs, two at a time on half the CPUs each.
# --max-consist 30 (default 10) so a cycle can show its period. learn-errors
# only; no denoising. Run from the omega-c-440 results dir, with the PR #444
# branch checked out in ./pr444.
#
# Usage: sbatch diag_iter.slurm.sh
set -euo pipefail
export LC_ALL=C
P=/home/groups/hpcbio/projects/hpcbio/2026-04-14-dada2-rs
S=$SLURM_SUBMIT_DIR
REPO=$S/pr444
SIF=$P/results/2026-11-29-rref-image/tada_r4.6.2-dada2-1.42.0.sif
# loess_modified.R from the #440 checkout: main lacks --floor-q (65af3b4)
LMOD="apptainer exec --no-home --cleanenv --bind /home/groups $SIF Rscript $S/dada2-rs/examples/external_errfun/loess_modified.R --floor-q=37"
HALF=$((SLURM_NTASKS / 2))

module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
export CARGO_TARGET_DIR=$S/target_pr444
(cd "$REPO" && cargo build --release --offline --locked)
BIN=$CARGO_TARGET_DIR/release/dada2-rs
echo "== dada2-rs $("$BIN" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

OUT=$S/nova_iter
mkdir -p "$OUT"

# One learn-errors run: errfun tag, OMEGA_C, direction (inputs from nova/).
learn() {
    local fit=$1 oc=$2 d=$3 o=$OUT/${1}_oc$2_$3
    [ -s "$o/err.json" ] && return 0
    mkdir -p "$o/diag"
    mapfile -t files < "$S/nova/$d.txt"
    local args=(--errfun binned-qual --binned-quals 2,11,25,37)
    [ "$fit" = lm ] && args=(--errfun external --errfun-cmd "$LMOD")
    echo "== $fit oc$oc $d start $(date +%T)"
    "$BIN" learn-errors "${files[@]}" --omega-c "$oc" --threads "$HALF" \
        --max-consist 30 "${args[@]}" --diag-dir "$o/diag" --verbose \
        -o "$o/err.json" 2> "$o/learn.log"
    echo "== $fit oc$oc $d done $(date +%T): $(grep -h 'converged\|did not converge' "$o/learn.log" | tail -1)"
}

for fit in binned lm; do
    for d in fwd rev; do
        learn "$fit" 0 "$d" &
        learn "$fit" 1e-40 "$d" &
        wait
    done
done
echo "== all done $(date +%T)"
