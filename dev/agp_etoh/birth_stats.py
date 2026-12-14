#!/usr/bin/env python3
"""birth_stats.py — truth-free birth diagnostics per error model (#228, #440).

Ben Callahan's suggested check on an error model (benjjneb/dada2#836): many
ASVs born at low quality (`birth_qave`, the mean quality at the positions where
an ASV differs from the one it split from) say the model struggles at low
quality; a high share born one substitution away (`birth_ham` = 1) says it
struggles with single-nucleotide variants. Near-truth false positives on the
PRJEB42056 mocks are both (one substitution at Q14–16), so these should move
with learn-time OMEGA_C in host samples too, without needing a mock.

Reads `dada --aux-outputs` JSONs (`aux.cluster_stats`), one directory per
model, and reports per sample group: ASVs born by abundance (excluding the
first cluster), the share with birth_ham = 1, the share of those with
birth_qave < 20 and < 25, and the median birth_qave of birth_ham = 1 births.

Usage:
  birth_stats.py --samples samples.tsv --tsv out.tsv aux/<model> [aux/<model> ...]
"""

import argparse
import collections
import csv
import json
import os
import statistics


def group_of(m):
    if m["kind"] != "host":
        return m["kind"]
    site = "skin" if m["site"] in ("forehead", "hand") else m["site"]
    return f"{site} {m['preservation']}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", required=True)
    ap.add_argument("--tsv")
    ap.add_argument("dirs", nargs="+")
    args = ap.parse_args()
    meta = {r["sample"]: r for r in csv.DictReader(open(args.samples), delimiter="\t")}

    head = ["model", "group", "samples", "births", "ham1", "frac_ham1", "frac_ham1_q20",
            "frac_ham1_q25", "median_qave_ham1"]
    rows = []
    for d in args.dirs:
        model = os.path.basename(d.rstrip("/"))
        acc = collections.defaultdict(lambda: dict(n=0, births=0, ham1=0, q20=0, q25=0, qs=[]))
        for f in sorted(os.listdir(d)):
            if not f.endswith(".json"):
                continue
            with open(os.path.join(d, f)) as fh:
                doc = json.load(fh)
            g = group_of(meta[doc["sample"]])
            for key in (g, "ALL hosts" if meta[doc["sample"]]["kind"] == "host" else None):
                if key is None:
                    continue
                a = acc[key]
                a["n"] += 1
                for i, c in enumerate(doc["aux"]["cluster_stats"]):
                    if i == 0:
                        continue
                    a["births"] += 1
                    if c["birth_ham"] == 1:
                        a["ham1"] += 1
                        q = c.get("birth_qave")
                        if q is not None:
                            a["qs"].append(q)
                            a["q20"] += q < 20
                            a["q25"] += q < 25
        for g in sorted(acc, key=lambda g: (g == "ALL hosts", g in ("mock", "blank"), g)):
            a = acc[g]
            h1 = a["ham1"] or 1
            rows.append([model, g, a["n"], a["births"], a["ham1"],
                         f"{a['ham1'] / (a['births'] or 1):.3f}", f"{a['q20'] / h1:.3f}",
                         f"{a['q25'] / h1:.3f}",
                         f"{statistics.median(a['qs']):.1f}" if a["qs"] else ""])
    out = open(args.tsv, "w") if args.tsv else None
    for r in [head] + rows:
        line = "\t".join(str(x) for x in r)
        print(line)
        if out:
            out.write(line + "\n")


if __name__ == "__main__":
    main()
