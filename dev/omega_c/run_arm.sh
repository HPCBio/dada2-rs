#!/usr/bin/env bash
# run_arm.sh — one learn-time OMEGA_C arm through the full pipeline (#440).
#
# learn-errors (fwd, and rev when paired) at --omega-c $OC -> dada-pooled
# (dada's own OMEGA_C left at its default) -> merge-pairs (paired) ->
# make-sequence-table -> remove-bimera-denovo (consensus). Taxonomy is assigned
# once per dataset over both arms' ASVs (see omega_c.slurm.sh), so it is not
# here. Every step is skipped when its output exists, so a rerun adds only the
# steps that are new.
#
# Optional extras:
#   MOCKS set: the mocks are also denoised per sample (dada, not pooled) under
#              the arm's model -> mocks_ps/seqtab_nochim.json, so mock scores
#              do not depend on what pooling borrows from the other samples.
#   TRACE=1:   per-sample dada --cluster-trace under the arm's model, then
#              cluster0_share.py -> cluster0_<dir>.tsv (which members supply the
#              substitutions an OMEGA_C 0 fit counts); traces are deleted after.
#
# Env:
#   B          dada2-rs binary
#   OUT        arm directory (created)
#   OC         learn-time --omega-c
#   JOBS       threads
#   NAMES      file: sample names, one per line
#   FWD        file: forward (or single-end) FASTQ paths, same order as NAMES
#   REV        file: reverse FASTQ paths (unset = single-end)
#   MOCKS      comma-separated mock sample names (optional)
#   TRACE      1 = cluster-0 share (optional)
#   KMER       k for the cluster-0 screen check (default 5)
#   LEARN_ARGS extra learn-errors flags (e.g. PacBio errfun, band, k)
#   ERRFUN_CMD learn-errors --errfun external with this --errfun-cmd (one string)
#   DADA_ARGS  extra dada-pooled / dada flags
#   MERGE_ARGS extra merge-pairs flags
#   CHIM_ARGS  extra remove-bimera-denovo flags
set -euo pipefail
: "${B:?}" "${OUT:?}" "${OC:?}" "${JOBS:?}" "${NAMES:?}" "${FWD:?}"
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
names=$(paste -sd, "$NAMES")
fwd=(); while IFS= read -r l; do fwd+=("$l"); done < "$FWD"
dirs=(fwd)
if [ -n "${REV:-}" ]; then rev=(); while IFS= read -r l; do rev+=("$l"); done < "$REV"; dirs=(fwd rev); fi
fastq_of() { # dir sample -> path
    local i=0 n
    while IFS= read -r n; do
        if [ "$n" = "$2" ]; then
            if [ "$1" = fwd ]; then echo "${fwd[$i]}"; else echo "${rev[$i]}"; fi
            return
        fi
        i=$((i + 1))
    done < "$NAMES"
    echo "no sample $2" >&2; return 1
}

for d in "${dirs[@]}"; do
    if [ "$d" = fwd ]; then files=("${fwd[@]}"); else files=("${rev[@]}"); fi
    if [ ! -s "$OUT/err_$d.json" ]; then
        echo "== learn $d $(date +%T)"
        # shellcheck disable=SC2086
        "$B" learn-errors "${files[@]}" --omega-c "$OC" --threads "$JOBS" ${LEARN_ARGS:-} \
            ${ERRFUN_CMD:+--errfun external --errfun-cmd "$ERRFUN_CMD"} \
            --verbose -o "$OUT/err_$d.json" 2> "$OUT/learn_$d.log"
        grep -h "converged\|did not converge" "$OUT/learn_$d.log" || true
    fi
    if [ ! -d "$OUT/dada_$d" ]; then
        echo "== dada-pooled $d $(date +%T)"
        mkdir -p "$OUT/dada_$d.tmp"
        # shellcheck disable=SC2086
        "$B" dada-pooled "${files[@]}" --sample-names "$names" --error-model "$OUT/err_$d.json" \
            --threads "$JOBS" ${DADA_ARGS:-} --output-dir "$OUT/dada_$d.tmp" 2> "$OUT/dada_$d.log"
        mv "$OUT/dada_$d.tmp" "$OUT/dada_$d"
    fi
done

# to_table SRC_DIR NAMESFILE: merge (paired) + table + chimeras, written to SRC_DIR
to_table() {
    local dst=$1 nf=$2 n
    local -a jf=() jr=() ff=() fr=() tables=()
    while IFS= read -r n; do
        jf+=("$dst/dada_fwd/$n.json")
        ff+=("$(fastq_of fwd "$n")")
        if [ -n "${REV:-}" ]; then jr+=("$dst/dada_rev/$n.json"); fr+=("$(fastq_of rev "$n")"); fi
    done < "$nf"
    if [ -n "${REV:-}" ]; then
        # shellcheck disable=SC2086
        "$B" merge-pairs --fwd-dada "${jf[@]}" --rev-dada "${jr[@]}" \
            --fwd-fastq "${ff[@]}" --rev-fastq "${fr[@]}" --threads "$JOBS" ${MERGE_ARGS:-} \
            -o "$dst/merged.json" 2> "$dst/merge.log"
        tables=("$dst/merged.json")
    else
        tables=("${jf[@]}")
    fi
    "$B" make-sequence-table "${tables[@]}" -o "$dst/seqtab.json" 2> "$dst/table.log"
    # shellcheck disable=SC2086
    "$B" remove-bimera-denovo "$dst/seqtab.json" --method consensus --threads "$JOBS" ${CHIM_ARGS:-} \
        -o "$dst/seqtab_nochim.json" 2> "$dst/bimera.log"
}

if [ ! -s "$OUT/seqtab_nochim.json" ]; then
    echo "== merge + table + chimera $(date +%T)"
    to_table "$OUT" "$NAMES"
fi

if [ -n "${MOCKS:-}" ] && [ ! -s "$OUT/mocks_ps/seqtab_nochim.json" ]; then
    echo "== mocks per sample $(date +%T)"
    M=$OUT/mocks_ps
    mkdir -p "$M"
    tr , '\n' <<< "$MOCKS" > "$M/names.txt"
    for d in "${dirs[@]}"; do
        mkdir -p "$M/dada_$d"
        while IFS= read -r n; do
            # shellcheck disable=SC2086
            "$B" dada "$(fastq_of "$d" "$n")" --sample-name "$n" --error-model "$OUT/err_$d.json" \
                --threads "$JOBS" ${DADA_ARGS:-} -o "$M/dada_$d/$n.json" 2>> "$M/dada_$d.log"
        done < "$M/names.txt"
    done
    to_table "$M" "$M/names.txt"
fi

if [ "${TRACE:-0}" = 1 ]; then
    for d in "${dirs[@]}"; do
        [ -s "$OUT/cluster0_$d.tsv" ] && continue
        echo "== cluster-0 share $d $(date +%T)"
        T=$OUT/trace_$d
        mkdir -p "$T"
        i=0
        while IFS= read -r n; do
            if [ "$d" = fwd ]; then f=${fwd[$i]}; else f=${rev[$i]}; fi
            i=$((i + 1))
            # shellcheck disable=SC2086
            ( "$B" dada "$f" --sample-name "$n" --error-model "$OUT/err_$d.json" --threads 1 \
                ${DADA_ARGS:-} --cluster-trace "$T/$n.json" -o /dev/null 2>/dev/null \
                && gzip -f "$T/$n.json" ) &
            while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 0.2; done
        done < "$NAMES"
        wait
        python3 "$HERE/../agp_etoh/cluster0_share.py" --k "${KMER:-5}" --tsv "$OUT/cluster0_$d.tsv" \
            "$T"/*.json.gz > /dev/null
        rm -rf "$T"
    done
fi
echo "== arm done $(date +%T)"
