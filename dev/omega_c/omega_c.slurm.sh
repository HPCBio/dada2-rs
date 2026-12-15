#!/bin/bash
#SBATCH -p hpcbioamd
#SBATCH -N 1
#SBATCH -n 24
#SBATCH --mem=64g
#SBATCH -t 08:00:00
#SBATCH -J omega-c-440
#SBATCH --mail-type=END,FAIL
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.err
# #440, not a benchmark: learn-time OMEGA_C 0 (R learnErrors) vs 1e-40, each
# through learn -> dada-pooled -> merge (paired) -> table -> chimeras, with
# taxonomy assigned once over both arms' ASVs. dada's own OMEGA_C stays at its
# default in both arms. The two arms run side by side, half the CPUs each.
# Each arm also denoises its mocks per sample and measures the cluster-0 share
# of its substitution tally (run_arm.sh MOCKS, TRACE=1). Steps whose outputs
# exist are skipped, so a rerun only adds what is new.
#
# Usage: sbatch omega_c.slurm.sh DATASET [DATASET ...]
#   DATASET: agp (PRJEB42056, MiSeq SE 150) | f1000 (MiSeq SOP full run, PE 2x250)
#            sq2e | revio (ATCC MSA-1003 Kinnex, 96 mocks, PacBio HiFi Sequel IIe /
#            Revio binned; k 5 and band 32 so the R side matches)
set -euo pipefail
export LC_ALL=C
P=/home/groups/hpcbio/projects/hpcbio/2026-04-14-dada2-rs
REPO=$SLURM_SUBMIT_DIR/dada2-rs
SILVA=/home/groups/hpcbio/data/dada2/SILVA138
# Short amplicons: genus training set, then assign-species (exact match).
# Full-length 16S: the species-rank training set alone; assign-species is
# for short amplicons such as V4.
GENUS=$SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz
TOSPECIES=$SILVA/silva_nr99_v138.2_toSpecies_trainset.fa.gz
SPECIES=$SILVA/silva_v138.2_assignSpecies.fa.gz
# External binned-data LOESS errfun (dada2#1307), run in the R reference image
SIF=$P/results/2026-11-29-rref-image/tada_r4.6.2-dada2-1.42.0.sif
LMOD="apptainer exec --no-home --cleanenv --bind /home/groups $SIF Rscript $REPO/examples/external_errfun/loess_modified.R"
D=$REPO/dev/omega_c
ARMS="0 1e-40"
HALF=$((SLURM_NTASKS / 2))

module load Miniconda3-env
eval "$(conda shell.bash hook)"; conda activate rust-dev
export CARGO_TARGET_DIR=$SLURM_SUBMIT_DIR/target
(cd "$REPO" && cargo build --release --offline --locked)
BIN=$CARGO_TARGET_DIR/release/dada2-rs
echo "== dada2-rs $("$BIN" --version) ($(git -C "$REPO" rev-parse --short HEAD))"

for ds in "$@"; do
  OUT=$SLURM_SUBMIT_DIR/$ds
  mkdir -p "$OUT"
  REV=; MOCKS=; TRUTH=; BLANKS=; LEARN_ARGS=; DADA_ARGS=; CHIM_ARGS=; KMER=5
  TAXREF=$GENUS; SPREF=$SPECIES; ERRFUN_CMD=
  case $ds in
    agp)
      A=$P/results/2026-12-13-agp-etoh-105/out
      cp "$A/kept.txt" "$OUT/names.txt"
      sed "s#.*#$A/filtered/&.fastq.gz#" "$OUT/names.txt" > "$OUT/fwd.txt"
      TRUTH=$A/truth150.fa
      MOCKS=$(grep '^Zymo' "$OUT/names.txt" | paste -sd,)
      BLANKS='^BLANK'
      ;;
    f1000)
      F=$P/data/prepped/MiSeq-F1000/filter
      ls "$F"/*.R1.fastq.gz | sed 's#.*/##; s/\.R1\.fastq\.gz$//' > "$OUT/names.txt"
      sed "s#.*#$F/&.R1.fastq.gz#" "$OUT/names.txt" > "$OUT/fwd.txt"
      sed "s#.*#$F/&.R2.fastq.gz#" "$OUT/names.txt" > "$OUT/rev.txt"
      REV=$OUT/rev.txt
      TRUTH=$P/data/F1000-Mothur-Data/truth/hmp_mock_v4.fa
      MOCKS=Mock_S280,Mock2_S366
      ;;
    sq2e|revio|sq2e_k7|revio_k7|revio_lm)
      [ "${ds%_k7}" = sq2e ] && F=$P/data/prepped/PacBio-Mock-SQIIe/filter || F=$P/data/prepped/PacBio-Mock-Revio/filter
      ls "$F"/*.fastq.gz | sed 's#.*/##; s/\.fastq\.gz$//' > "$OUT/names.txt"
      sed "s#.*#$F/&.fastq.gz#" "$OUT/names.txt" > "$OUT/fwd.txt"
      TRUTH=$SLURM_SUBMIT_DIR/msa1003_truth.fa
      MOCKS=$(paste -sd, "$OUT/names.txt")
      if [ "${ds%_k7}" = sq2e ]; then LEARN_ARGS="--errfun pacbio --band 32"
      else LEARN_ARGS="--errfun binned-qual --binned-quals 3,10,17,22,27,35,40 --band 32"; fi
      DADA_ARGS="--band 32"
      CHIM_ARGS="--min-fold-parent-over-abundance 3.5"
      TAXREF=$TOSPECIES; SPREF=
      # _lm: the external loess_modified.R errfun in place of binned-qual
      if [ "$ds" = revio_lm ]; then LEARN_ARGS="--band 32"; ERRFUN_CMD=$LMOD; fi
      case $ds in *_k7)
        # k 5 barely screens a 1.5 kb read; k 7 is the HiFi setting (no R side)
        KMER=7; LEARN_ARGS="$LEARN_ARGS --kmer-size 7"; DADA_ARGS="$DADA_ARGS --kmer-size 7" ;;
      esac
      ;;
    nova|nova_lm)
      # PRJNA1504839 soil 16S V3V4, NovaSeq 6000 binned Q; reads filtered for #142
      # (cutadapt-16S/corrected, truncLen 229/226); no mock, no blanks
      F=$P/results/2026-10-11-issue-142/novaseq16S/filtered
      ls "$F"/*F.fastq.gz | sed 's#.*/##; s/F\.fastq\.gz$//' > "$OUT/names.txt"
      sed "s#.*#$F/&F.fastq.gz#" "$OUT/names.txt" > "$OUT/fwd.txt"
      sed "s#.*#$F/&R.fastq.gz#" "$OUT/names.txt" > "$OUT/rev.txt"
      REV=$OUT/rev.txt
      LEARN_ARGS="--errfun binned-qual --binned-quals 2,11,25,37"
      if [ "$ds" = nova_lm ]; then LEARN_ARGS=; ERRFUN_CMD="$LMOD --floor-q=37"; fi
      ;;
    *) echo "unknown dataset $ds" >&2; exit 1 ;;
  esac
  echo "== $ds: $(wc -l < "$OUT/names.txt") samples $(date +%T)"
  for oc in $ARMS; do
    env B="$BIN" OUT="$OUT/oc$oc" OC="$oc" JOBS="$HALF" NAMES="$OUT/names.txt" FWD="$OUT/fwd.txt" \
      REV="$REV" MOCKS="$MOCKS" TRACE=1 KMER="$KMER" LEARN_ARGS="$LEARN_ARGS" DADA_ARGS="$DADA_ARGS" \
      CHIM_ARGS="$CHIM_ARGS" ERRFUN_CMD="$ERRFUN_CMD" bash "$D/run_arm.sh" > "$OUT/arm_oc$oc.log" 2>&1 &
  done
  wait
  cat "$OUT"/arm_oc*.log

  echo "== taxonomy $(date +%T)"
  tabs=(); for oc in $ARMS; do tabs+=("$OUT/oc$oc/seqtab.json" "$OUT/oc$oc/seqtab_nochim.json"); done
  python3 "$D/union_fasta.py" "${tabs[@]}" > "$OUT/union.fa"
  echo "union ASVs: $(grep -c '>' "$OUT/union.fa")"
  [ -s "$OUT/taxonomy.json" ] || {
  "$BIN" assign-taxonomy --ref-fasta "$TAXREF" --threads "$SLURM_NTASKS" -o "$OUT/tax.json" \
    "$OUT/union.fa" 2> "$OUT/tax.log"
  if [ -n "$SPREF" ]; then
    "$BIN" assign-species --ref-fasta "$SPREF" -o "$OUT/taxonomy.json" "$OUT/tax.json" \
      2> "$OUT/species.log"
  else cp "$OUT/tax.json" "$OUT/taxonomy.json"; fi; }

  echo "== compare $(date +%T)"
  python3 "$D/compare_arms.py" --a "oc0=$OUT/oc0" --b "oc1e-40=$OUT/oc1e-40" --dada2-rs "$BIN" \
    --taxonomy "$OUT/taxonomy.json" ${TRUTH:+--truth "$TRUTH"} ${MOCKS:+--mocks "$MOCKS"} ${BLANKS:+--blanks "$BLANKS"} \
    --tsv-dir "$OUT/compare" --threads "$SLURM_NTASKS" | tee "$OUT/compare.txt"
done
echo "== done $(date +%T)"
