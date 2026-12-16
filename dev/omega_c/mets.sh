#!/bin/bash
# mets.sh — learn-time OMEGA_C 0 vs 1e-40 on PRJEB63378 (METS-Microbiome, #440):
# NovaSeq 6000, EMP 16S V4 single-end, binned qualities, two sequencing runs
# (r2020: one SP flowcell, two lanes; r2021: one SP flowcell), each with its
# own Zymo mocks and extraction blanks.
#
# Per run, six error models: errfun binned-qual | loess | loess_modified
# (external, Q37 floor) x learn OMEGA_C 0 | 1e-40. Every kept sample is then
# denoised on its own under each model (R's advice for a run this size), the
# mocks and blanks are also pooled on their own, and each table goes through
# consensus chimera removal. Taxonomy is assigned once over every ASV.
# compare_arms.py reports each errfun's OMEGA_C pair per run.
#
# Steps are resumable: each skips outputs that exist.
#
# Usage: mets.sh <step> ...   (in order: filter learn denoise tables taxonomy compare)
# Env:   B (dada2-rs), DATA (dir with fastq/ and samples.tsv), OUT, JOBS,
#        TRUTH (V4 150 nt truth), LMOD (external loess_modified command),
#        SILVA (dir with the toGenus training set and assignSpecies FASTA)
set -euo pipefail
: "${B:?}" "${DATA:?}" "${OUT:?}" "${JOBS:?}"
HERE=$(cd "$(dirname "$0")" && pwd)
S=$OUT/samples.tsv
RUNS="r2020 r2021"
FITS="binned loess lm"
OCS="0 1e-40"
MIN_MOCK_READS=1000
BLANKS='[Bb]lank'
mkdir -p "$OUT"
[ -s "$S" ] || cp "$DATA/samples.tsv" "$S"

kept() { cat "$OUT/kept.txt"; }
# names of kept samples of run $1 (optionally of type $2)
of_run() {
    awk -F'\t' -v r="$1" -v t="${2:-}" 'NR == FNR {k[$1]; next}
        FNR > 1 && $4 == r && ($2 in k) && (t == "" || $3 == t) {print $2}' "$OUT/kept.txt" "$S"
}
# kept mocks and blanks of run $1 with at least MIN_MOCK_READS filtered reads
mocks_blanks() {
    local n
    { of_run "$1" zymo; of_run "$1" blank; } | while read -r n; do
        if [ "$(reads_of "$n")" -ge "$MIN_MOCK_READS" ]; then echo "$n"; fi
    done
}
reads_of() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["reads_out"])' "$OUT/filtered/$1.json"; }

for step in "$@"; do
    echo "== $step $(date +%T)"
    case $step in
    filter)
        mkdir -p "$OUT/filtered"
        tail -n +2 "$S" | cut -f1,2 | while read -r run name; do
            [ -s "$OUT/filtered/$name.json" ] || echo "$name $run"
        done | B=$B DATA=$DATA OUT=$OUT xargs -r -P "$JOBS" -n2 sh -c \
            '"$B" filter-and-trim --fwd "$DATA/fastq/$2.fastq.gz" --sample-name "$1" \
                --trunc-len 150 --trunc-q 2 --max-ee 2 --max-n 0 \
                --filt "$OUT/filtered/$1.fastq.gz" -o "$OUT/filtered/$1.json.tmp" \
                2> "$OUT/filtered/$1.log" && mv "$OUT/filtered/$1.json.tmp" "$OUT/filtered/$1.json"' _ ||
            echo "filter: some samples failed; see filtered/<sample>.log" >&2
        : > "$OUT/kept.txt"; : > "$OUT/filter_failed.txt"
        tail -n +2 "$S" | cut -f2 | while read -r s; do
            if [ ! -s "$OUT/filtered/$s.json" ]; then
                echo "filter: no output for $s: $(tail -1 "$OUT/filtered/$s.log" 2>/dev/null)" >&2
                echo "$s" >> "$OUT/filter_failed.txt"; continue
            fi
            if [ "$(reads_of "$s")" -gt 0 ]; then echo "$s" >> "$OUT/kept.txt"; fi
        done
        echo "kept $(wc -l < "$OUT/kept.txt") of $(($(wc -l < "$S") - 1)) samples; failed $(wc -l < "$OUT/filter_failed.txt")"
        # a failed sample must not vanish silently from the comparison
        [ ! -s "$OUT/filter_failed.txt" ] || exit 1
        ;;
    learn)
        # learn-errors reads samples in order until it has enough bases, as R
        # does; a fixed shuffle keeps one plate or sample type from supplying
        # the whole fit.
        for r in $RUNS; do
            mkdir -p "$OUT/$r"
            [ -s "$OUT/$r/learn_order.txt" ] ||
                of_run "$r" | python3 -c 'import random,sys; l=sys.stdin.read().split(); random.Random(440).shuffle(l); print(*l, sep="\n")' > "$OUT/$r/learn_order.txt"
            sed "s#.*#$OUT/filtered/&.fastq.gz#" "$OUT/$r/learn_order.txt" > "$OUT/$r/learn_files.txt"
        done
        T=$((JOBS / 3))
        for r in $RUNS; do for fit in $FITS; do for oc in $OCS; do echo "$r $fit $oc"; done; done; done |
        while read -r r fit oc; do
            M=$OUT/$r/${fit}_oc$oc
            [ -s "$M/err_fwd.json" ] && continue
            mkdir -p "$M/diag"
            echo "$r $fit $oc"
        done | OUT=$OUT B=$B T=$T LMOD=${LMOD:-} xargs -r -P 3 -n3 bash -c '
            r=$0 fit=$1 oc=$2 M=$OUT/$0/${1}_oc$2
            case $fit in
                binned) args=(--errfun binned-qual --binned-quals 2,11,25,37) ;;
                loess) args=(--errfun loess) ;;
                lm) args=(--errfun external --errfun-cmd "${LMOD:?LMOD required}") ;;
            esac
            files=(); while IFS= read -r l; do files+=("$l"); done < "$OUT/$r/learn_files.txt"
            "$B" learn-errors "${files[@]}" --omega-c "$oc" --threads "$T" "${args[@]}" \
                --diag-dir "$M/diag" --verbose -o "$M/err_fwd.json.tmp" 2> "$M/learn_fwd.log" &&
                mv "$M/err_fwd.json.tmp" "$M/err_fwd.json"
            echo "learn $r $fit $oc: $(grep -h "converged\|WARNING" "$M/learn_fwd.log" | tail -1)"'
        ;;
    denoise)
        for r in $RUNS; do for fit in $FITS; do for oc in $OCS; do
            M=$OUT/$r/${fit}_oc$oc
            [ -s "$M/err_fwd.json" ] || { echo "denoise: no model $M" >&2; exit 1; }
            mkdir -p "$M/dada_fwd"
        done; done; done
        # one queue over every (model, sample) so all CPUs stay busy
        for r in $RUNS; do for fit in $FITS; do for oc in $OCS; do
            M=$OUT/$r/${fit}_oc$oc
            of_run "$r" | while read -r s; do [ -s "$M/dada_fwd/$s.json" ] || echo "$M $s"; done
        done; done; done | B=$B OUT=$OUT xargs -r -P "$JOBS" -n2 sh -c \
            '"$B" dada "$OUT/filtered/$1.fastq.gz" --sample-name "$1" --error-model "$0/err_fwd.json" \
                --threads 1 -o "$0/dada_fwd/$1.json.tmp" 2>> "$0/dada_fwd.log" &&
                mv "$0/dada_fwd/$1.json.tmp" "$0/dada_fwd/$1.json"' ||
            { echo "denoise: some samples failed; see dada_fwd.log in each model dir" >&2; exit 1; }
        # mocks and blanks pooled on their own, per run and model
        for r in $RUNS; do
            mocks_blanks "$r" > "$OUT/$r/mocks_blanks.txt"
            for fit in $FITS; do for oc in $OCS; do
                M=$OUT/$r/${fit}_oc$oc/mocks_pooled
                [ -d "$M/dada_fwd" ] && continue
                mkdir -p "$M/dada_fwd.tmp"
                files=(); while IFS= read -r l; do files+=("$OUT/filtered/$l.fastq.gz"); done < "$OUT/$r/mocks_blanks.txt"
                "$B" dada-pooled "${files[@]}" --sample-names "$(paste -sd, "$OUT/$r/mocks_blanks.txt")" \
                    --error-model "$OUT/$r/${fit}_oc$oc/err_fwd.json" --threads "$JOBS" \
                    --output-dir "$M/dada_fwd.tmp" 2> "$M/dada_fwd.log"
                mv "$M/dada_fwd.tmp" "$M/dada_fwd"
            done; done
        done
        ;;
    tables)
        for r in $RUNS; do for fit in $FITS; do for oc in $OCS; do
            for M in "$OUT/$r/${fit}_oc$oc" "$OUT/$r/${fit}_oc$oc/mocks_pooled"; do
                [ -s "$M/seqtab_nochim.json" ] && continue
                if [ "${M##*/}" = mocks_pooled ]; then names=$(cat "$OUT/$r/mocks_blanks.txt"); else names=$(of_run "$r"); fi
                js=(); while IFS= read -r l; do js+=("$M/dada_fwd/$l.json"); done <<< "$names"
                "$B" make-sequence-table "${js[@]}" -o "$M/seqtab.json" 2> "$M/table.log"
                "$B" remove-bimera-denovo "$M/seqtab.json" --method consensus --threads "$JOBS" \
                    -o "$M/seqtab_nochim.json" 2> "$M/bimera.log"
                echo "table $M: $(python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); print(len(d.get("sequences") or d.get("asvs") or []), "ASVs")' "$M/seqtab_nochim.json" 2>/dev/null)"
            done
        done; done; done
        ;;
    taxonomy)
        [ -s "$OUT/taxonomy.json" ] && continue
        python3 "$HERE/union_fasta.py" "$OUT"/r20*/*_oc*/seqtab_nochim.json \
            "$OUT"/r20*/*_oc*/mocks_pooled/seqtab_nochim.json > "$OUT/union.fa"
        echo "union ASVs: $(grep -c '>' "$OUT/union.fa")"
        "$B" assign-taxonomy --ref-fasta "${SILVA:?}/silva_nr99_v138.2_toGenus_trainset.fa.gz" \
            --threads "$JOBS" -o "$OUT/tax.json" "$OUT/union.fa" 2> "$OUT/tax.log"
        "$B" assign-species --ref-fasta "$SILVA/silva_v138.2_assignSpecies.fa.gz" \
            -o "$OUT/taxonomy.json" "$OUT/tax.json" 2> "$OUT/species.log"
        ;;
    compare)
        for r in $RUNS; do
            mocks=$(of_run "$r" zymo | grep -Fxf "$OUT/$r/mocks_blanks.txt" | paste -sd, -)
            for fit in $FITS; do
                [ -s "$OUT/$r/compare_$fit.txt" ] && continue
                python3 "$HERE/compare_arms.py" --a "oc0=$OUT/$r/${fit}_oc0" --b "oc1e-40=$OUT/$r/${fit}_oc1e-40" \
                    --dada2-rs "$B" --taxonomy "$OUT/taxonomy.json" ${TRUTH:+--truth "$TRUTH"} \
                    --mocks "$mocks" --blanks "$BLANKS" --table-label per-sample \
                    --tsv-dir "$OUT/$r/compare_$fit" --threads "$JOBS" > "$OUT/$r/compare_$fit.txt.tmp"
                mv "$OUT/$r/compare_$fit.txt.tmp" "$OUT/$r/compare_$fit.txt"
                echo "compare $r $fit done"
            done
        done
        ;;
    *) echo "unknown step $step" >&2; exit 1 ;;
    esac
done
