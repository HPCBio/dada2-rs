#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 24
#SBATCH --mem=128g
#SBATCH -t 12:00:00
#SBATCH -J omega-c-r-440
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #440, not a benchmark: the R DADA2 side of omega_c.slurm.sh. learnErrors at
# OMEGA_C 0 and 1e-40 on the same files in the same order, then dada(pool=TRUE)
# -> mergePairs -> removeBimeraDenovo (r_arm.R), in the pinned TADA image (R
# 4.6.2, dada2 1.42.0). Run after omega_c.slurm.sh: it reuses that job's
# names/fwd/rev lists, binary and taxonomy, and compares
#   R 0 vs R 1e-40 (compare_arms.py -> DATASET/compare_R.txt) and
#   each R arm vs the dada2-rs arm (tables + err_out -> DATASET/r_vs_rs.txt).
#
# Usage: sbatch omega_c_r.slurm.sh DATASET [DATASET ...]   (agp | f1000 | sq2e | revio)
set -euo pipefail
export LC_ALL=C
P=/home/groups/hpcbio/projects/hpcbio/2026-04-14-dada2-rs
REPO=$SLURM_SUBMIT_DIR/dada2-rs
D=$REPO/dev/omega_c
SIF=$P/results/2026-11-29-rref-image/tada_r4.6.2-dada2-1.42.0.sif
BIN=$SLURM_SUBMIT_DIR/target/release/dada2-rs
ARMS="0 1e-40"
HALF=$((SLURM_NTASKS / 2))
rx() {
  apptainer exec --no-home --cleanenv --bind /home/groups \
    --env R_LIBS_USER=/nonexistent,R_ENVIRON_USER=/dev/null,R_PROFILE_USER=/dev/null \
    "$SIF" "$@"
}
module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
rx Rscript -e 'cat(R.version.string, "| dada2", as.character(packageVersion("dada2")), "\n")'
echo "== dada2-rs $("$BIN" --version)"

for ds in "$@"; do
  OUT=$SLURM_SUBMIT_DIR/$ds
  case $ds in
    agp) MOCKS=$(grep '^Zymo' "$OUT/names.txt" | paste -sd,); BLANKS='^BLANK'
         TRUTH=$P/results/2026-12-13-agp-etoh-105/out/truth150.fa; REVARG=() ;;
    f1000) MOCKS=Mock_S280,Mock2_S366; BLANKS=
           TRUTH=$P/data/F1000-Mothur-Data/truth/hmp_mock_v4.fa; REVARG=("rev=$OUT/rev.txt") ;;
    sq2e|revio) MOCKS=$(paste -sd, "$OUT/names.txt"); BLANKS=
           TRUTH=$SLURM_SUBMIT_DIR/msa1003_truth.fa
           REVARG=("band=32" "min_fold=3.5")
           if [ "$ds" = sq2e ]; then REVARG+=("errfun=pacbio")
           else REVARG+=("errfun=binned-qual" "binned_quals=3,10,17,22,27,35,40"); fi ;;
    nova) MOCKS=; BLANKS=; TRUTH=
          REVARG=("rev=$OUT/rev.txt" "errfun=binned-qual" "binned_quals=2,11,25,37") ;;
    *) echo "unknown dataset $ds" >&2; exit 1 ;;
  esac
  echo "== $ds $(date +%T)"
  for oc in $ARMS; do
    A=$OUT/R_oc$oc
    mkdir -p "$A"
    ( rx Rscript "$D/r_arm.R" "oc=$oc" "out=$A" "threads=$HALF" "names=$OUT/names.txt" \
        "fwd=$OUT/fwd.txt" ${REVARG[@]+"${REVARG[@]}"} > "$A/r_arm.log" 2>&1
      rx Rscript "$REPO/scripts/learnerrors_to_dada2rs.R" "$A/errF.rds" "$A/err_fwd.json" > /dev/null
      [ -f "$A/errR.rds" ] && rx Rscript "$REPO/scripts/learnerrors_to_dada2rs.R" "$A/errR.rds" \
        "$A/err_rev.json" > /dev/null || true ) &
  done
  wait
  for oc in $ARMS; do echo "-- R oc$oc"; grep -v "^Sample\|^ *$\|^\.*$\|Initializing\|selfConsist\|Convergence\|total bases" "$OUT/R_oc$oc/r_arm.log"; done

  python3 "$D/compare_arms.py" --a "R0=$OUT/R_oc0" --b "R1e-40=$OUT/R_oc1e-40" --dada2-rs "$BIN" \
    --taxonomy "$OUT/taxonomy.json" ${TRUTH:+--truth "$TRUTH"} ${MOCKS:+--mocks "$MOCKS"} ${BLANKS:+--blanks "$BLANKS"} \
    --tsv-dir "$OUT/compare_R" --threads "$SLURM_NTASKS" > "$OUT/compare_R.txt"
  {
    for oc in $ARMS; do
      echo "== R vs dada2-rs, learn-time OMEGA_C $oc"
      for t in seqtab seqtab_nochim; do
        echo "-- $t"
        python3 "$REPO/dev/compare_asvs.py" --per-sample --baseline "rs=$OUT/oc$oc/$t.json" \
          --compare "R=$OUT/R_oc$oc/$t.csv.gz" | grep -i "shared=\|identical"
      done
      for dr in fwd rev; do
        [ -f "$OUT/R_oc$oc/err_$dr.json" ] || continue
        python3 - "$OUT/oc$oc/err_$dr.json" "$OUT/R_oc$oc/err_$dr.json" "$dr" <<'EOF'
import json, sys
a = json.load(open(sys.argv[1]))["err_out"]; b = json.load(open(sys.argv[2]))["err_out"]
d = max(abs(x - y) / max(abs(x), 1e-300) for ra, rb in zip(a, b) for x, y in zip(ra, rb))
print(f"-- err_out {sys.argv[3]}: max relative difference {d:.3g}")
EOF
      done
    done
  } > "$OUT/r_vs_rs.txt" 2>&1
  cat "$OUT/r_vs_rs.txt"
  sed -n '/== 0/,/== 3/p;/== 4/,/== 5/p;/== 6/,$p' "$OUT/compare_R.txt"
done
echo "== done $(date +%T)"
