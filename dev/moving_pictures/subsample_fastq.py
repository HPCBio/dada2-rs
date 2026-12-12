#!/usr/bin/env python3
"""subsample_fastq.py — draw N reads without replacement from a FASTQ, seeded.

A file with N or fewer reads is copied whole. Reads keep their input order.

Usage:
  subsample_fastq.py --n 2000 --seed 1 in.fastq.gz out.fastq.gz
"""

import argparse
import gzip
import random


def records(path):
    with gzip.open(path, "rt") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield rec


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("input")
    ap.add_argument("output")
    args = ap.parse_args()

    recs = list(records(args.input))
    if len(recs) > args.n:
        keep = sorted(random.Random(args.seed).sample(range(len(recs)), args.n))
        recs = [recs[i] for i in keep]
    with gzip.open(args.output, "wt", compresslevel=6) as fh:
        for r in recs:
            fh.writelines(r)


if __name__ == "__main__":
    main()
