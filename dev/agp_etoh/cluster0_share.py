#!/usr/bin/env python3
"""cluster0_share.py — how much of an OMEGA_C 0 fit comes from the unscreened cluster 0?

Every dada run compares all reads to cluster 0 with no k-mer screen (R
Rmain.cpp b_compare(…, 1.0, …); src/dada.rs initial compare), so a read far
from every centre still gets an alignment there. At OMEGA_C 0 its mismatches
count as errors. Reads `dada --cluster-trace` JSONs (gzip ok) and splits the
substitutions that an OMEGA_C 0 fit counts (abundance × hamming of every
non-centre member) by cluster 0 vs others, by whether the member would pass the
k-mer screen against its centre (dada2 kmer_dist, k = 5, cutoff 0.42), and by
p >= 1e-40.

Usage: cluster0_share.py [--k 5] [--cutoff 0.42] [--tsv out.tsv] trace/*.json.gz
"""

import argparse
import collections
import gzip
import json


def kvec(s, k):
    return collections.Counter(s[i:i + k] for i in range(len(s) - k + 1))


def kdist(a, ka, b, kb, k):
    dot = sum(min(v, kb.get(x, 0)) for x, v in ka.items())
    return 1.0 - dot / (min(len(a), len(b)) - k + 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--cutoff", type=float, default=0.42)
    ap.add_argument("--tsv")
    ap.add_argument("traces", nargs="+")
    a = ap.parse_args()
    acc = collections.defaultdict(lambda: [0, 0, 0])  # members, reads, subs
    for path in a.traces:
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            t = json.load(fh)
        seqs = t["sequences"]
        for c in t["clusters"]:
            cs = seqs[c["center_seq_id"]]
            ck = kvec(cs, a.k)
            for m in c.get("members") or []:
                if m["raw_seq_id"] == c["center_seq_id"]:
                    continue
                s = seqs[m["raw_seq_id"]]
                screen = "pass" if kdist(s, kvec(s, a.k), cs, ck, a.k) <= a.cutoff else "fail"
                p = "p>=1e-40" if (m["pval"] or 0) >= 1e-40 else "p<1e-40"
                key = ("cluster0" if c["id"] == 0 else "other", screen, p)
                v = acc[key]
                v[0] += 1; v[1] += m["abundance"]; v[2] += m["abundance"] * m["hamming"]
    tot = sum(v[2] for v in acc.values()) or 1
    rows = [["cluster", "screen", "p", "members", "reads", "subs", "share_subs"]]
    for key in sorted(acc):
        v = acc[key]
        rows.append(list(key) + v + [f"{v[2] / tot:.4f}"])
    out = open(a.tsv, "w") if a.tsv else None
    for r in rows:
        line = "\t".join(str(x) for x in r)
        print(line)
        if out:
            out.write(line + "\n")


if __name__ == "__main__":
    main()
