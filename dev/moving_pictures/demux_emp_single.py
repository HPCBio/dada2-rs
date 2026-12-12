#!/usr/bin/env python3
"""demux_emp_single.py — split an EMP single-end FASTQ into per-sample FASTQs.

For the QIIME 2 "Moving Pictures" data used in issue #105. The input is EMP
protocol: a sequence FASTQ and a parallel barcode FASTQ, with the barcodes in a
QIIME 2 metadata TSV. A read goes to a sample when its barcode read matches the
sample's barcode exactly. Golay error correction is not done.

The data is one GAIIx run, and the sample-ID prefix `L<n>` is the lane. Barcodes
are reused across lanes, so an exact match from another lane belongs to a
different sample in the full study. --lane-from-id keeps a read only when the
lane in its header (`@instrument:lane:...`) equals the lane in its sample ID.

Outputs, in --out:
  <sample>.fastq.gz   one per sample in the metadata, reads in input order
  demux_summary.tsv   per sample: metadata columns, reads kept, reads dropped
                      as wrong-lane; a final row counts unmatched reads

Usage:
  demux_emp_single.py --metadata sample-metadata.tsv \\
      --seqs sequences.fastq.gz --barcodes barcodes.fastq.gz \\
      --lane-from-id --out demux/
"""

import argparse
import collections
import gzip
import os
import re
import sys


def read_metadata(path, barcode_col):
    """Return (header, rows) with rows keyed by sample ID, skipping `#q2:` lines."""
    with open(path) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    header = lines[0]
    rows = [r for r in lines[1:] if not r[0].startswith("#")]
    if barcode_col not in header:
        sys.exit(f"metadata has no column {barcode_col!r}")
    return header, rows


def fastq_records(fh):
    while True:
        rec = [fh.readline() for _ in range(4)]
        if not rec[0]:
            return
        if not rec[3]:
            sys.exit("truncated FASTQ record")
        yield rec


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--seqs", required=True)
    ap.add_argument("--barcodes", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--barcode-col", default="barcode-sequence")
    ap.add_argument("--rev-comp-barcodes", action="store_true",
                    help="match the reverse complement of the barcode read")
    ap.add_argument("--lane-from-id", action="store_true",
                    help="keep a read only if its header lane equals the L<n> sample-ID prefix")
    args = ap.parse_args()

    header, rows = read_metadata(args.metadata, args.barcode_col)
    bc_idx = header.index(args.barcode_col)
    by_bc = {}
    lane_of = {}
    for r in rows:
        sid, bc = r[0], r[bc_idx].upper()
        if bc in by_bc:
            sys.exit(f"barcode {bc} given for both {by_bc[bc]} and {sid}")
        by_bc[bc] = sid
        if args.lane_from_id:
            m = re.match(r"L(\d+)S", sid)
            if not m:
                sys.exit(f"--lane-from-id: sample ID {sid} has no L<n>S prefix")
            lane_of[sid] = m.group(1)

    os.makedirs(args.out, exist_ok=True)
    outs = {sid: gzip.open(os.path.join(args.out, f"{sid}.fastq.gz"), "wt", compresslevel=6)
            for sid in by_bc.values()}
    rc = str.maketrans("ACGTN", "TGCAN")
    kept = collections.Counter()
    wrong_lane = collections.Counter()
    unmatched = 0

    with gzip.open(args.seqs, "rt") as sf, gzip.open(args.barcodes, "rt") as bf:
        brecs = fastq_records(bf)
        for srec in fastq_records(sf):
            brec = next(brecs, None)
            if brec is None:
                sys.exit("barcode FASTQ is shorter than sequence FASTQ")
            if srec[0].split()[0] != brec[0].split()[0]:
                sys.exit(f"read IDs out of step: {srec[0].strip()} vs {brec[0].strip()}")
            bc = brec[1].strip().upper()
            if args.rev_comp_barcodes:
                bc = bc.translate(rc)[::-1]
            sid = by_bc.get(bc)
            if sid is None:
                unmatched += 1
                continue
            if args.lane_from_id:
                fields = srec[0][1:].split(":")
                if len(fields) < 2 or fields[1] != lane_of[sid]:
                    wrong_lane[sid] += 1
                    continue
            outs[sid].writelines(srec)
            kept[sid] += 1
        if next(brecs, None) is not None:
            sys.exit("barcode FASTQ is longer than sequence FASTQ")

    for fh in outs.values():
        fh.close()

    path = os.path.join(args.out, "demux_summary.tsv")
    with open(path, "w") as fh:
        fh.write("\t".join(header + ["reads", "wrong_lane"]) + "\n")
        for r in rows:
            fh.write("\t".join(r + [str(kept[r[0]]), str(wrong_lane[r[0]])]) + "\n")
        fh.write("\t".join(["unmatched"] + [""] * (len(header) - 1) + [str(unmatched), ""]) + "\n")

    total = sum(kept.values()) + sum(wrong_lane.values()) + unmatched
    print(f"{total} reads: {sum(kept.values())} kept, {sum(wrong_lane.values())} wrong lane, "
          f"{unmatched} unmatched; summary in {path}", file=sys.stderr)


if __name__ == "__main__":
    main()
