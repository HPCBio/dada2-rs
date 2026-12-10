#!/usr/bin/env python3
"""Synthetic taxonomy reference wider than 65,535 strings, and its check (#424).

R DADA2's get_best_genus() indexes the k-mer table with a 32-bit product, so
genus G + 65,536 is scored with genus G's row (benjjneb/dada2#2222). This
writes N distinct taxonomy strings, one random 250 bp reference each, and
queries that are 1%-mutated copies of chosen references, including every pair
G, G + 65,536 sampled. Each query must be assigned its own string.

  taxonomy_wide_ref.py make  --n 65600 --pairs 500 --out DIR
  taxonomy_wide_ref.py check --truth DIR/truth.tsv --result OUT.json
"""

import argparse
import gzip
import json
import random
import sys

SPAN = 65_536
LEN = 250


def taxon(i):
    # Zero-padded so the classifier's sorted order is index order.
    return f"K;P{i // 4096:03d};C{i // 256:05d};O{i // 64:05d};F{i // 16:06d};G{i:06d}"


def make(a):
    if a.n <= a.span:
        sys.exit(f"--n must exceed --span ({a.span})")
    rng = random.Random(a.seed)
    refs = ["".join(rng.choice("ACGT") for _ in range(LEN)) for _ in range(a.n)]
    with gzip.open(f"{a.out}/ref.fa.gz", "wt") as f:
        for i, s in enumerate(refs):
            f.write(f">{taxon(i)};\n{s}\n")
    lows = rng.sample(range(a.n - a.span), min(a.pairs, a.n - a.span))
    picks = sorted({g for lo in lows for g in (lo, lo + a.span)})
    with open(f"{a.out}/queries.fa", "w") as q, open(f"{a.out}/truth.tsv", "w") as t:
        t.write("query\ttaxon\n")
        for g in picks:
            s = list(refs[g])
            for p in rng.sample(range(LEN), LEN // 100):
                s[p] = rng.choice([b for b in "ACGT" if b != s[p]])
            q.write(f">q{g}\n{''.join(s)}\n")
            t.write(f"q{g}\t{taxon(g)}\n")
    print(f"{a.n} taxa, {len(picks)} queries ({len(lows)} pairs)")


def check(a):
    truth = dict(l.rstrip("\n").split("\t") for l in list(open(a.truth))[1:])
    res = json.load(open(a.result))
    bad = []
    for r in res["assignments"]:
        got = ";".join(x or "NA" for x in r["taxonomy"])
        if got != truth[r["sequence_id"]]:
            bad.append((r["sequence_id"], truth[r["sequence_id"]], got))
    high = sum(1 for q in truth if int(q[1:]) >= SPAN)
    print(f"{len(truth) - len(bad)}/{len(truth)} correct ({high} at index >= {SPAN})")
    for b in bad[:20]:
        print("WRONG", *b, sep="\t")
    sys.exit(1 if bad else 0)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make")
    m.add_argument("--n", type=int, default=65_600)
    m.add_argument("--pairs", type=int, default=500)
    m.add_argument("--seed", type=int, default=424)
    m.add_argument("--span", type=int, default=SPAN, help="pair offset; lower only to smoke-test")
    m.add_argument("--out", required=True)
    c = sub.add_parser("check")
    c.add_argument("--truth", required=True)
    c.add_argument("--result", required=True)
    a = p.parse_args()
    make(a) if a.cmd == "make" else check(a)


if __name__ == "__main__":
    main()
