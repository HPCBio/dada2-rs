#!/usr/bin/env python3
"""saturation_buckets.py — where do a fit's substitutions sit by correction p? (#228, #440)

Reads per-sample `dada --cluster-trace` JSONs (gzip ok) made under one error
model. Each non-center member has a correction p-value: the chance its
abundance arose as errors of its cluster center (calc_pA: Poisson, conditioned
on at least one read). OMEGA_C is compared against this p: dada (1e-40)
attributes a member only if p >= 1e-40, while learn-errors (0) attributes all.
calc_pA underflows to exactly 0 far below 1e-40, so log10 p is recomputed
from abundance and E (`e_reads`) to rank those members.

Buckets: p >= 1e-40 | 0 < p < 1e-40 | p = 0 (underflow). Per bucket and group:
members, reads, substitutions (abundance × hamming to the center), and the
share of all non-center substitutions. Within the underflow bucket, the
quartiles of the recomputed log10 p.

Usage:
  saturation_buckets.py --samples samples.tsv [--tsv out.tsv] trace/*.json.gz
"""

import argparse
import collections
import csv
import gzip
import json
import math


def log10_tail(a, e):
    """log10 P(X >= a), X ~ Poisson(e), summed in log space: the unconditional
    tail that dada compares to OMEGA_C (calc_pA with prior = true)."""
    if e <= 0:
        return float("-inf")
    lg = lambda k: -e + k * math.log(e) - math.lgamma(k + 1)
    tot = lg(a)
    k = a + 1
    while True:
        t = lg(k)
        tot = max(tot, t) + math.log1p(math.exp(-abs(tot - t)))
        if t < tot - 40 or k > a + 100000:
            break
        k += 1
    return tot / math.log(10)


def group_of(m):
    if m["kind"] != "host":
        return m["kind"]
    return f"{m['site']} {m['preservation']}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", required=True)
    ap.add_argument("--tsv")
    ap.add_argument("traces", nargs="+")
    args = ap.parse_args()
    meta = {r["sample"]: r for r in csv.DictReader(open(args.samples), delimiter="\t")}

    buckets = ("p>=1e-40", "0<p<1e-40", "p=0")
    agg = collections.defaultdict(lambda: [0, 0, 0])  # (group, bucket) -> members, reads, subs
    logp0 = collections.defaultdict(list)
    for path in args.traces:
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            t = json.load(fh)
        g = group_of(meta[t["sample"]])
        for c in t["clusters"]:
            for mb in c.get("members") or []:
                if mb["raw_seq_id"] == c["center_seq_id"] or mb["pval"] is None:
                    continue
                p = mb["pval"]
                b = buckets[0] if p >= 1e-40 else buckets[1] if p > 0 else buckets[2]
                for key in ((g, b), ("ALL", b)):
                    a = agg[key]
                    a[0] += 1; a[1] += mb["abundance"]; a[2] += mb["abundance"] * mb["hamming"]
                if b == "p=0":
                    logp0[g].append(log10_tail(mb["abundance"], mb["e_reads"]))
                    logp0["ALL"].append(logp0[g][-1])

    groups = sorted({k[0] for k in agg}, key=lambda g: (g == "ALL", g in ("mock", "blank"), g))
    rows = []
    for g in groups:
        tot = sum(agg[(g, b)][2] for b in buckets) or 1
        for b in buckets:
            n, r, s = agg[(g, b)]
            q = sorted(logp0[g]) if b == "p=0" else []
            qs = [q[int(f * (len(q) - 1))] for f in (0.25, 0.5, 0.75)] if q else []
            rows.append([g, b, n, r, s, f"{s / tot:.4f}"] + [f"{x:.0f}" for x in qs])
    head = ["group", "bucket", "members", "reads", "subs", "share_subs", "log10p_q25", "log10p_q50", "log10p_q75"]
    out = open(args.tsv, "w") if args.tsv else None
    for r in [head] + rows:
        line = "\t".join(str(x) for x in r)
        print(line)
        if out:
            out.write(line + "\n")


if __name__ == "__main__":
    main()
