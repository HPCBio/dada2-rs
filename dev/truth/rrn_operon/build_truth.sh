#!/usr/bin/env bash
# Build the rrn operon truth set for PRJEB72454 (#21, #418): one in-silico PCR
# per primer pair over a mock's genomes, primers excluded (the deposited reads
# are primer-trimmed). Writes <outdir>/<fwd>-<rev>.fa and .tsv.
#
# usage: build_truth.sh <outdir> <genome.fasta>...
#   e.g. build_truth.sh truth/zymo ZymoBIOMICS.STD.refseq.v2/Genomes/*complete_genome.fasta
#
# Primers are Srinivas et al. 2025, Supp. Table 8. 2241R is the table's
# full-sequence column (ACCRCCCCAGTHAAACT); its primer column
# (ACCRCCCCAGATHAACT) matches none of the Zymo genomes.
set -euo pipefail

[[ $# -ge 2 ]] || { sed -n '2,12p' "$0"; exit 2; }
out=$1
shift
pcr="$(dirname "$0")/../insilico_pcr.py"
mkdir -p "$out"

primer() {
    case $1 in
        27F) echo AGRGTTTGATYHTGGCTCAG ;;
        519F) echo CAGCMGCCGCGGTAA ;;
        2241R) echo ACCRCCCCAGTHAAACT ;;
        2428R) echo CCRAMCTGTCTCACGACG ;;
    esac
}

for f in 27F 519F; do
    for r in 2241R 2428R; do
        echo "== $f-$r" >&2
        python3 "$pcr" --fwd "$(primer $f)" --rev "$(primer $r)" \
            --max-mismatch 0 --min-len 2500 --max-len 7000 --name-from-file \
            --fasta "$out/$f-$r.fa" --tsv "$out/$f-$r.tsv" "$@"
    done
done
