#!/usr/bin/env python3
"""positional_subs.py — where along the read do the substitutions a fit counts sit (#440)?

learn-errors tallies substitutions by (transition, quality) only, so a cycle-
specific artifact and the unrelated cluster-0 singletons look alike in its
output. This re-derives the tally per read position. For every non-centre
member in `dada --cluster-trace` JSONs it aligns the member to its centre
(ends-free Needleman-Wunsch, DADA2 scores 5/-4/-8, band 16) and counts each
mismatch, times the member's abundance, at the member's read position with the
member's rounded mean quality there (as dada derives it from the FASTQ).

Members fall into three groups:
  unrelated   cluster 0, fails the k-mer screen (kmer_dist k=5 > 0.42)
  boundary    any other member with p < 1e-40 (counted only at OMEGA_C 0)
  attributed  p >= 1e-40 (counted at both OMEGA_C 0 and 1e-40)

Writes a long TSV: group, pos, q, subs, bases (aligned member bases × abundance,
the denominator for a per-position rate).

Usage: positional_subs.py --fastq-dir DIR --out subs.tsv TRACE.json [...]
  (FASTQ for sample S is DIR/S.fastq.gz)
"""

import argparse
import collections
import gzip
import json
import os

MATCH, MISMATCH, GAP, BAND = 5, -4, -8, 16


def kvec(s, k=5):
    return collections.Counter(s[i:i + k] for i in range(len(s) - k + 1))


def kdist(a, b, k=5):
    ka, kb = kvec(a, k), kvec(b, k)
    return 1.0 - sum(min(v, kb.get(x, 0)) for x, v in ka.items()) / (min(len(a), len(b)) - k + 1)


def align(c, r):
    """Ends-free banded NW of centre c vs read r. Returns (c_idx, r_idx) pairs of
    aligned (non-gap) columns."""
    n, m = len(c), len(r)
    NEG = -10 ** 9
    S = [[NEG] * (m + 1) for _ in range(n + 1)]
    T = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        if i <= BAND:
            S[i][0] = 0
            T[i][0] = 1
    for j in range(m + 1):
        if j <= BAND:
            S[0][j] = 0
            T[0][j] = 2
    for i in range(1, n + 1):
        lo, hi = max(1, i - BAND), min(m, i + BAND)
        ci = c[i - 1]
        Si, Sp, Ti = S[i], S[i - 1], T[i]
        for j in range(lo, hi + 1):
            d = Sp[j - 1] + (MATCH if ci == r[j - 1] else MISMATCH)
            # end gaps free: last row/column
            up = Sp[j] + (0 if j == m else GAP)
            left = Si[j - 1] + (0 if i == n else GAP)
            if d >= up and d >= left:
                Si[j], Ti[j] = d, 0
            elif up >= left:
                Si[j], Ti[j] = up, 1
            else:
                Si[j], Ti[j] = left, 2
    i, j, cols = n, m, []
    while i > 0 and j > 0:
        t = T[i][j]
        if t == 0:
            cols.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif t == 1:
            i -= 1
        else:
            j -= 1
    return cols


def mean_quals(path):
    """{seq: [rounded mean quality per position]}, like dada's derep."""
    acc = {}
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip().upper()
            fh.readline()
            q = fh.readline().strip()
            e = acc.get(s)
            if e is None:
                acc[s] = e = [0, [0] * len(q)]
            e[0] += 1
            qs = e[1]
            for i, ch in enumerate(q):
                qs[i] += ord(ch) - 33
    return {s: [int(v / n + 0.5) for v in qs] for s, (n, qs) in acc.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fastq-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("traces", nargs="+")
    a = ap.parse_args()
    subs = collections.Counter()
    bases = collections.Counter()
    for path in a.traces:
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            d = json.load(fh)
        seqs = d["sequences"]
        seqs = [x if isinstance(x, str) else x["sequence"] for x in seqs]
        quals = mean_quals(os.path.join(a.fastq_dir, d["sample"] + ".fastq.gz"))
        for cl in d["clusters"]:
            cen = seqs[cl["center_seq_id"]]
            for mem in cl["members"]:
                if mem["hamming"] == 0:
                    continue
                r = seqs[mem["raw_seq_id"]]
                if mem["pval"] >= 1e-40:
                    g = "attributed"
                elif cl["id"] == 0 and kdist(cen, r) > 0.42:
                    g = "unrelated"
                else:
                    g = "boundary"
                ab, q = mem["abundance"], quals[r]
                for ci, rj in align(cen, r):
                    bases[g, rj, q[rj]] += ab
                    if cen[ci] != r[rj]:
                        subs[g, rj, q[rj]] += ab
    with open(a.out, "w") as fh:
        fh.write("group\tpos\tq\tsubs\tbases\n")
        for k in sorted(bases):
            fh.write("\t".join(map(str, (*k, subs[k], bases[k]))) + "\n")


if __name__ == "__main__":
    main()
