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
#
# Env: DADA2_RS (binary, default target/release/dada2-rs), JOBS (default 8),
#      DATA (moving-pictures data dir).
set -euo pipefail

DATA=${DATA:-$HOME/projects/hpcbio/dada2-rs-data/moving-pictures}
OUT=${2:-$DATA/pilot}
B=${DADA2_RS:-target/release/dada2-rs}
JOBS=${JOBS:-8}
step=${1:?step required}

samples() { tail -n +3 "$DATA/sample-metadata.tsv" | cut -f1; }

case $step in
filter)
    mkdir -p "$OUT/filtered"
    samples | xargs -P "$JOBS" -I{} "$B" filter-and-trim \
        --fwd "$DATA/demux/{}.fastq.gz" --sample-name {} \
        --trunc-len 120 --trunc-q 2 --max-ee 2 --max-n 0 \
        --filt "$OUT/filtered/{}.fastq.gz" -o "$OUT/filtered/{}.json"
    ;;
*)
    echo "unknown step: $step" >&2
    exit 2
    ;;
esac
