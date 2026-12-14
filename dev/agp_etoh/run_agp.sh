#!/usr/bin/env bash
# run_agp.sh — #105 on PRJEB42056 (Marotz 2021; one MiSeq run of feces, saliva
# and skin from 12 subjects, plus 8 Zymo mocks and 38 blanks).
#
# Single-end 151 nt forward reads with the 515F primer already removed. Filter:
# 150 nt, trunc-q 2, max-ee 2, max-n 0; all 9 Zymo V4 alleles stay distinct at
# 150 nt.
#
# Usage: run_agp.sh <step> ...   (steps in order: setup filter learn denoise aux eval)
#   setup    samples.tsv from the run table; truth cut to 150 nt
#   filter   per-sample filter-and-trim → OUT/filtered/<sample>.fastq.gz; kept.txt
#            lists samples with ≥1 read left
#   learn    every model in MODELS below, at each LEARN_OMEGA_C value
#            → OUT/models/<model>_oc<value>.json + .log (--verbose: the training
#            samples are the files it loaded, in order)
#   denoise  every kept sample under every model → OUT/dada/<model>/ + failed.tsv
#   aux      per-sample dada --aux-outputs --omega-c 0 under AUX_MODELS
#            → OUT/aux/<model>/<sample>.json (arm A transition counts)
#   eval     reference-eval of each mock under every model → OUT/eval/<model>/
#   converge run_all refit with --max-consist 1..7 at CONV_OMEGA_C values
#            → OUT/converge/run_all_oc<value>_k<k>.json (trans after k iterations)
#   trace    per-sample dada --cluster-trace under TRACE_MODEL (members carry
#            λ, E and p) → OUT/trace/<sample>.json.gz (#228 saturation buckets)
#
# Env: DADA2_RS (binary), DATA (holds SraRunTable.csv, fastq/<run>.fastq.gz),
#      TRUTH (Zymo V4 FASTA, full length), OUT, JOBS (default 8),
#      LEARN_OMEGA_C (default "0 1e-40"), AUX_MODELS (default below),
#      MODELS_ONLY (regex: learn only models whose name matches),
#      LEARN_FLAGS (extra learn-errors flags), LEARN_SUFFIX (appended to names),
#      CONV_OMEGA_C (default "0 1e-40 1e-10"), TRACE_MODEL (default run_all_oc0).
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
B=${DADA2_RS:?DADA2_RS required}
DATA=${DATA:?DATA required}
OUT=${OUT:?OUT required}
JOBS=${JOBS:-8}
OCS=${LEARN_OMEGA_C:-0 1e-40}
AUX_MODELS=${AUX_MODELS:-run_all_oc0 frozen_feces_oc0 frozen_saliva_oc0 frozen_skin_oc0}
S=$OUT/samples.tsv

# name|nbases|awk condition on samples.tsv ($3 kind, $4 site, $6 preservation).
# run_default is what a user gets: every sample, name order, default nbases.
MODELS='run_default|100000000|1
run_all|1000000000000|1
host_all|1000000000000|$3 == "host"
frozen_feces|1000000000000|$3 == "host" && $4 == "feces" && $6 == "frozen"
frozen_saliva|1000000000000|$3 == "host" && $4 == "saliva" && $6 == "frozen"
frozen_skin|1000000000000|$3 == "host" && ($4 == "forehead" || $4 == "hand") && $6 == "frozen"
site_feces|1000000000000|$3 == "host" && $4 == "feces"
site_saliva|1000000000000|$3 == "host" && $4 == "saliva"
site_skin|1000000000000|$3 == "host" && ($4 == "forehead" || $4 == "hand")'

kept() { cat "$OUT/kept.txt"; }
models() { for m in "$OUT"/models/*.json; do basename "$m" .json; done; }

for step in "$@"; do
    echo "== step $step $(date +%T)"
    case $step in
    setup)
        mkdir -p "$OUT"
        python3 "$here/make_samples.py" "$DATA/SraRunTable.csv" > "$S"
        python3 - "${TRUTH:?TRUTH required}" > "$OUT/truth150.fa" <<'EOF'
import sys
name = None
for line in open(sys.argv[1]):
    line = line.strip()
    if line.startswith(">"):
        name = line
    elif line:
        print(name); print(line[:150])
EOF
        ;;
    filter)
        mkdir -p "$OUT/filtered"
        # xargs -n2 appends "sample run" as $1 $2.
        tail -n +2 "$S" | cut -f1,2 | B=$B DATA=$DATA OUT=$OUT xargs -P "$JOBS" -n2 sh -c \
            '"$B" filter-and-trim --fwd "$DATA/fastq/$2.fastq.gz" --sample-name "$1" \
                --trunc-len 150 --trunc-q 2 --max-ee 2 --max-n 0 \
                --filt "$OUT/filtered/$1.fastq.gz" -o "$OUT/filtered/$1.json"' _
        : > "$OUT/kept.txt"
        tail -n +2 "$S" | cut -f1 | while read -r s; do
            j=$OUT/filtered/$s.json
            [ -s "$j" ] || { echo "filter: no output for $s" >&2; exit 1; }
            n=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["reads_out"])' "$j")
            [ "$n" -gt 0 ] && echo "$s" >> "$OUT/kept.txt"
        done
        echo "kept $(wc -l < "$OUT/kept.txt") of $(($(wc -l < "$S") - 1)) samples"
        ;;
    learn)
        mkdir -p "$OUT/models"
        while IFS='|' read -r name nb cond; do
            [[ $name =~ ${MODELS_ONLY:-.} ]] || continue
            files=$(awk -F'\t' -v d="$OUT/filtered" 'NR == FNR {k[$1]; next}
                FNR > 1 && ($1 in k) && ('"$cond"') {print d "/" $1 ".fastq.gz"}' \
                "$OUT/kept.txt" "$S")
            for oc in $OCS; do
                m=${name}_oc$oc${LEARN_SUFFIX:-}
                # shellcheck disable=SC2086
                "$B" learn-errors $files --nbases "$nb" --omega-c "$oc" --threads "$JOBS" \
                    ${LEARN_FLAGS:-} --verbose -o "$OUT/models/$m.json" 2> "$OUT/models/$m.log"
                echo "$m: $(grep -c 'loaded' "$OUT/models/$m.log") of $(echo $files | wc -w) samples loaded"
            done
        done <<< "$MODELS"
        ;;
    denoise)
        for m in $(models); do
            mkdir -p "$OUT/dada/$m"
            # shellcheck disable=SC2046
            "$B" dada $(kept | sed "s#.*#$OUT/filtered/&.fastq.gz#") \
                --error-model "$OUT/models/$m.json" --threads "$JOBS" \
                --output-dir "$OUT/dada/$m" --failed-uniques "$OUT/dada/$m/failed.tsv"
        done
        ;;
    aux)
        for m in $AUX_MODELS; do
            mkdir -p "$OUT/aux/$m"
            kept | xargs -P "$JOBS" -I{} "$B" dada "$OUT/filtered/{}.fastq.gz" \
                --sample-name {} --error-model "$OUT/models/$m.json" --aux-outputs \
                --omega-c 0 --compact -o "$OUT/aux/$m/{}.json"
        done
        ;;
    eval)
        for m in $(models); do
            mkdir -p "$OUT/eval/$m"
            awk -F'\t' '$3 == "mock" {print $1}' "$S" | grep -Fxf "$OUT/kept.txt" | while read -r s; do
                "$B" reference-eval --asvs "$OUT/dada/$m/$s.json" --reference "$OUT/truth150.fa" \
                    -o "$OUT/eval/$m/$s.json" --per-ref "$OUT/eval/$m/$s.per_ref.tsv" \
                    --per-asv "$OUT/eval/$m/$s.per_asv.tsv"
            done
        done
        ;;
    converge)
        mkdir -p "$OUT/converge"
        # shellcheck disable=SC2046
        files=$(kept | sed "s#.*#$OUT/filtered/&.fastq.gz#")
        for oc in ${CONV_OMEGA_C:-0 1e-40 1e-10}; do
            for k in 1 2 3 4 5 6 7; do
                # shellcheck disable=SC2086
                "$B" learn-errors $files --nbases 1000000000000 --omega-c "$oc" \
                    --max-consist "$k" --threads "$JOBS" \
                    -o "$OUT/converge/run_all_oc${oc}_k$k.json" 2> /dev/null
            done
        done
        ;;
    trace)
        mkdir -p "$OUT/trace"
        tm=${TRACE_MODEL:-run_all_oc0}
        kept | xargs -P "$JOBS" -I{} sh -c '"$0" dada "$1/filtered/{}.fastq.gz" --sample-name {} \
            --error-model "$1/models/$2.json" --cluster-trace "$1/trace/{}.json" \
            -o /dev/null && gzip -f "$1/trace/{}.json"' "$B" "$OUT" "$tm"
        ;;
    *)
        echo "unknown step: $step" >&2
        exit 2
        ;;
    esac
done
echo "== done $(date +%T)"
