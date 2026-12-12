#!/usr/bin/env bash
# run_pilot.sh — #105 pilot on the Moving Pictures data: filter, then error models.
#
# Filtering follows the QIIME 2 tutorial's q2-dada2 call (--p-trunc-len 120 with
# q2-dada2 defaults: trunc-q 2, max-ee 2, max-n 0). GAIIx B-tails (Q2 to the end
# of the read) start before base 120 in ~38% of reads; those reads are dropped,
# as in the tutorial.
#
# Usage: run_pilot.sh <step> [OUT]
#   filter   per-sample filter-and-trim → OUT/filtered/<sample>.fastq.gz + .json
#   learn    error models (all, per site, lanes 3–6) → OUT/models/<group>.json
#   denoise  every sample under every model → OUT/dada/<model>/<sample>.json + failed.tsv
#   depth    subsample lanes 1/4/6 to 1k/2k/4k reads per sample (lanes 3/5 to 1k), 5 seeds, refit
#   aux      per-sample dada --aux-outputs (transition counts) under MODELS → OUT/aux/<model>/
#
# Env: DADA2_RS (binary, default target/release/dada2-rs), JOBS (default 8),
#      DATA (moving-pictures data dir), LEARN_OMEGA_C (learn/depth: learn-errors
#      --omega-c, default 0 as R; any other value suffixes model names with
#      _oc<value>, #440).
set -euo pipefail

DATA=${DATA:-$HOME/projects/hpcbio/dada2-rs-data/moving-pictures}
OUT=${2:-$DATA/pilot}
B=${DADA2_RS:-target/release/dada2-rs}
JOBS=${JOBS:-8}
step=${1:?step required}
LOC=${LEARN_OMEGA_C:-0}
sfx=""
[ "$LOC" = 0 ] || sfx="_oc$LOC"

samples() { tail -n +3 "$DATA/sample-metadata.tsv" | cut -f1; }

case $step in
filter)
    mkdir -p "$OUT/filtered"
    samples | xargs -P "$JOBS" -I{} "$B" filter-and-trim \
        --fwd "$DATA/demux/{}.fastq.gz" --sample-name {} \
        --trunc-len 120 --trunc-q 2 --max-ee 2 --max-n 0 \
        --filt "$OUT/filtered/{}.fastq.gz" -o "$OUT/filtered/{}.json"
    ;;
learn)
    # One model per training group: all samples, each body site, and each lane of
    # the two sites that span two lanes (right palm 3/4, tongue 5/6).
    mkdir -p "$OUT/models"
    # name|awk condition on metadata columns ($1 sample-id, $3 body-site).
    # (macOS bash 3.2: no associative arrays.)
    while IFS='|' read -r g cond; do
        files=$(tail -n +3 "$DATA/sample-metadata.tsv" |
            awk -F'\t' -v d="$OUT/filtered" "$cond {print d \"/\" \$1 \".fastq.gz\"}")
        # shellcheck disable=SC2086
        "$B" learn-errors $files --omega-c "$LOC" --threads "$JOBS" -o "$OUT/models/$g$sfx.json"
    done <<'EOF'
all|1
site_gut|$3 == "gut"
site_left_palm|$3 == "left palm"
site_right_palm|$3 == "right palm"
site_tongue|$3 == "tongue"
lane_3|$1 ~ /^L3S/
lane_4|$1 ~ /^L4S/
lane_5|$1 ~ /^L5S/
lane_6|$1 ~ /^L6S/
EOF
    ;;
denoise)
    # Every sample under every model: OUT/dada/<model>/<sample>.json + failed.tsv
    for m in "$OUT"/models/*.json; do
        name=$(basename "$m" .json)
        mkdir -p "$OUT/dada/$name"
        # shellcheck disable=SC2046
        "$B" dada $(samples | sed "s#.*#$OUT/filtered/&.fastq.gz#") \
            --error-model "$m" --threads "$JOBS" --output-dir "$OUT/dada/$name" \
            --failed-uniques "$OUT/dada/$name/failed.tsv"
    done
    ;;
depth)
    # Does depth per sample drive the fitted rate? Subsample each sample of a
    # group to D reads (fewer → kept whole), 5 seeds, refit:
    # OUT/depth/models/<group>_d<D>_s<seed>.json
    here=$(cd "$(dirname "$0")" && pwd)
    mkdir -p "$OUT/depth/models"
    for g in L4 L6 L1 L3 L5; do
        case $g in L3 | L5) depths="1000" ;; *) depths="1000 2000 4000" ;; esac
        for d in $depths; do
            for seed in 1 2 3 4 5; do
                sub="$OUT/depth/fastq/${g}_d${d}_s${seed}"
                mkdir -p "$sub"
                for s in $(samples | grep "^${g}S"); do
                    python3 -I "$here/subsample_fastq.py" --n "$d" --seed "$seed" \
                        "$OUT/filtered/$s.fastq.gz" "$sub/$s.fastq.gz" &
                done
                wait
                "$B" learn-errors "$sub"/*.fastq.gz --omega-c "$LOC" --threads "$JOBS" \
                    -o "$OUT/depth/models/${g}_d${d}_s${seed}$sfx.json"
            done
        done
    done
    ;;
aux)
    # Per-sample transition counts for arm A: dada one sample at a time with
    # --aux-outputs (single input only) → OUT/aux/<model>/<sample>.json.
    # MODELS (default "all") names models under OUT/models. OMEGA_C (default
    # dada's 1e-40) = 0 reproduces learn-errors' fit, which counts every read
    # (R learnErrors OMEGA_C = 0); output then goes to OUT/aux_oc0/.
    oc=${OMEGA_C:-1e-40}
    dir=aux
    [ "$oc" = 0 ] && dir=aux_oc0
    for name in ${MODELS:-all}; do
        mkdir -p "$OUT/$dir/$name"
        samples | xargs -P "$JOBS" -I{} "$B" dada "$OUT/filtered/{}.fastq.gz" \
            --sample-name {} --error-model "$OUT/models/$name.json" --aux-outputs \
            --omega-c "$oc" --compact -o "$OUT/$dir/$name/{}.json"
    done
    ;;
*)
    echo "unknown step: $step" >&2
    exit 2
    ;;
esac
