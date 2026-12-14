#!/usr/bin/env python3
"""summarize_pilot.py — per-sample, per-model denoising outcome for the #105 pilot.

Reads run_pilot.sh output (OUT/filtered/*.json, OUT/dada/<model>/) and the
metadata. For every sample under every error model it reports filtered reads,
reads that failed to denoise (--failed-uniques), the failed fraction, and ASVs.

Outputs:
  --tsv     long table: sample, site, lane, model, reads, failed, frac_failed,
            asvs, denoised
  stdout    group x model matrix of pooled failed fraction (failed / reads),
            and the same for ASVs per sample (mean); with --pair A B, how far
            the ASV sets of models A and B agree per group: ASVs in both /
            ASVs in either, and the fraction of reads in ASVs found by both

Usage:
  summarize_pilot.py --data DATA_DIR [--out OUT_DIR] [--tsv pilot_long.tsv]
      [--models all,all_oc1e-40] [--pair all all_oc1e-40]
"""

import argparse
import collections
import json
import os


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", required=True, help="moving-pictures data dir")
    ap.add_argument("--out", help="run_pilot.sh OUT (default DATA/pilot)")
    ap.add_argument("--tsv", help="write the long per-sample table here")
    ap.add_argument("--models", help="comma-separated subset of models for the matrices")
    ap.add_argument("--pair", nargs=2, metavar=("A", "B"), help="compare two models' ASV sets")
    args = ap.parse_args()
    out = args.out or os.path.join(args.data, "pilot")

    site = {}
    with open(os.path.join(args.data, "sample-metadata.tsv")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in ("sample-id", "#q2:types") or f[0].startswith("#"):
                continue
            site[f[0]] = f[2]

    reads = {}
    for s in site:
        with open(os.path.join(out, "filtered", f"{s}.json")) as fh:
            reads[s] = json.load(fh)["reads_out"]

    models = sorted(os.listdir(os.path.join(out, "dada")))
    rows = []
    for m in models:
        mdir = os.path.join(out, "dada", m)
        failed = collections.Counter()
        with open(os.path.join(mdir, "failed.tsv")) as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("sequence\t"):
                    continue
                _, s, n = line.rstrip("\n").split("\t")
                failed[s] += int(n)
        for s in site:
            with open(os.path.join(mdir, f"{s}.json")) as fh:
                d = json.load(fh)
            rows.append(dict(sample=s, site=site[s], lane=s[1], model=m, reads=reads[s],
                             failed=failed[s], asvs=d["num_asvs"], denoised=d["total_reads"]))

    if args.tsv:
        cols = ["sample", "site", "lane", "model", "reads", "failed", "frac_failed", "asvs", "denoised"]
        with open(args.tsv, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                r = dict(r, frac_failed=f"{r['failed'] / r['reads']:.5f}")
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    def group(r):
        return f"{r['site']} L{r['lane']}"

    groups = sorted({group(r) for r in rows}, key=lambda g: (g.split(" L")[0], g))
    agg = collections.defaultdict(lambda: [0, 0, 0, 0])
    for r in rows:
        a = agg[(group(r), r["model"])]
        a[0] += r["reads"]; a[1] += r["failed"]; a[2] += r["asvs"]; a[3] += 1

    shown = args.models.split(",") if args.models else models
    for title, fn, fmt in (("failed fraction (pooled reads)", lambda a: a[1] / a[0], "{:7.4f}"),
                           ("mean ASVs per sample", lambda a: a[2] / a[3], "{:7.1f}")):
        print(f"\n{title}: rows = sample group, columns = training set")
        short = [m.replace("site_", "").replace("_palm", "P").replace("_oc", ":") for m in shown]
        w = max(9, max(len(c) for c in short) + 2)
        print(f"{'':17}" + "".join(f"{c:>{w}}" for c in short))
        for g in groups:
            print(f"{g:17}" + "".join(f"{fmt.format(fn(agg[(g, m)])):>{w}}" for m in shown))

    if args.pair:
        a_m, b_m = args.pair
        per = collections.defaultdict(lambda: [0, 0, 0.0, 0])
        for s in site:
            sets = []
            for m in (a_m, b_m):
                with open(os.path.join(out, "dada", m, f"{s}.json")) as fh:
                    d = json.load(fh)
                sets.append({x["sequence"]: x["abundance"] for x in d["asvs"]})
            a, b = sets
            both = a.keys() & b.keys()
            reads_both = sum(a[k] for k in both) + sum(b[k] for k in both)
            g = f"{site[s]} L{s[1]}"
            p = per[g]
            p[0] += len(both); p[1] += len(a.keys() | b.keys())
            p[2] += reads_both / (sum(a.values()) + sum(b.values())); p[3] += 1
        print(f"\nASV-set agreement, {a_m} vs {b_m}:")
        print(f"{'':17}{'ASVs both/either':>18}{'mean read frac in shared ASVs':>32}")
        for g in groups:
            p = per[g]
            print(f"{g:17}{p[0]:>9}/{p[1]:<8}{p[0] / p[1]:>6.3f}{p[2] / p[3]:>20.4f}")


if __name__ == "__main__":
    main()
