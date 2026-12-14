#!/usr/bin/env bash
# run_arm.sh — one learn-time OMEGA_C arm through the full pipeline (#440).
#
# learn-errors (fwd, and rev when paired) at --omega-c $OC -> dada-pooled
# (dada's own OMEGA_C left at its default) -> merge-pairs (paired) ->
# make-sequence-table -> remove-bimera-denovo (consensus). Taxonomy is assigned
# once per dataset over both arms' ASVs (see omega_c.slurm.sh), so it is not
# here.
#
# Env:
#   B          dada2-rs binary
#   OUT        arm directory (created)
#   OC         learn-time --omega-c
#   JOBS       threads
#   NAMES      file: sample names, one per line
#   FWD        file: forward (or single-end) FASTQ paths, same order as NAMES
#   REV        file: reverse FASTQ paths (unset = single-end)
#   LEARN_ARGS extra learn-errors flags (e.g. PacBio errfun, band, k)
#   DADA_ARGS  extra dada-pooled flags
#   MERGE_ARGS extra merge-pairs flags
set -euo pipefail
: "${B:?}" "${OUT:?}" "${OC:?}" "${JOBS:?}" "${NAMES:?}" "${FWD:?}"
mkdir -p "$OUT"
names=$(paste -sd, "$NAMES")
fwd=(); while IFS= read -r l; do fwd+=("$l"); done < "$FWD"
dirs=(fwd)
if [ -n "${REV:-}" ]; then rev=(); while IFS= read -r l; do rev+=("$l"); done < "$REV"; dirs=(fwd rev); fi

for d in "${dirs[@]}"; do
    if [ "$d" = fwd ]; then files=("${fwd[@]}"); else files=("${rev[@]}"); fi
    echo "== learn $d $(date +%T)"
    # shellcheck disable=SC2086
    "$B" learn-errors "${files[@]}" --omega-c "$OC" --threads "$JOBS" ${LEARN_ARGS:-} \
        --verbose -o "$OUT/err_$d.json" 2> "$OUT/learn_$d.log"
    grep -h "converged\|did not converge" "$OUT/learn_$d.log" || true
    echo "== dada-pooled $d $(date +%T)"
    mkdir -p "$OUT/dada_$d"
    # shellcheck disable=SC2086
    "$B" dada-pooled "${files[@]}" --sample-names "$names" --error-model "$OUT/err_$d.json" \
        --threads "$JOBS" ${DADA_ARGS:-} --output-dir "$OUT/dada_$d" 2> "$OUT/dada_$d.log"
done

dada_jsons() { while read -r n; do echo "$OUT/dada_$1/$n.json"; done < "$NAMES"; }
if [ -n "${REV:-}" ]; then
    echo "== merge-pairs $(date +%T)"
    jf=(); while IFS= read -r l; do jf+=("$l"); done < <(dada_jsons fwd)
    jr=(); while IFS= read -r l; do jr+=("$l"); done < <(dada_jsons rev)
    # shellcheck disable=SC2086
    "$B" merge-pairs --fwd-dada "${jf[@]}" --rev-dada "${jr[@]}" \
        --fwd-fastq "${fwd[@]}" --rev-fastq "${rev[@]}" --threads "$JOBS" ${MERGE_ARGS:-} \
        -o "$OUT/merged.json" 2> "$OUT/merge.log"
    tables=("$OUT/merged.json")
else
    tables=(); while IFS= read -r l; do tables+=("$l"); done < <(dada_jsons fwd)
fi
echo "== table + chimera $(date +%T)"
"$B" make-sequence-table "${tables[@]}" -o "$OUT/seqtab.json" 2> "$OUT/table.log"
"$B" remove-bimera-denovo "$OUT/seqtab.json" --method consensus --threads "$JOBS" \
    -o "$OUT/seqtab_nochim.json" 2> "$OUT/bimera.log"
echo "== arm done $(date +%T)"
