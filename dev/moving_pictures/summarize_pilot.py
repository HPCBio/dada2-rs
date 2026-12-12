#!/usr/bin/env python3
"""summarize_pilot.py — per-sample, per-model denoising outcome for the #105 pilot.

Reads run_pilot.sh output (OUT/filtered/*.json, OUT/dada/<model>/) and the
metadata. For every sample under every error model it reports filtered reads,
reads that failed to denoise (--failed-uniques), the failed fraction, and ASVs.

Outputs:
  --tsv     long table: sample, site, lane, model, reads, failed, frac_failed,
            asvs, denoised
  stdout    group x model matrix of pooled failed fraction (failed / reads),
            and the same for ASVs per sample (mean)

Usage:
  summarize_pilot.py --data DATA_DIR [--out OUT_DIR] [--tsv pilot_long.tsv]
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

    for title, fn, fmt in (("failed fraction (pooled reads)", lambda a: a[1] / a[0], "{:7.4f}"),
                           ("mean ASVs per sample", lambda a: a[2] / a[3], "{:7.1f}")):
        print(f"\n{title}: rows = sample group, columns = training set")
        short = [m.replace("site_", "").replace("_palm", "P") for m in models]
        print(f"{'':17}" + "".join(f"{c:>9}" for c in short))
        for g in groups:
            print(f"{g:17}" + "".join(f"{fmt.format(fn(agg[(g, m)])):>9}" for m in models))


if __name__ == "__main__":
    main()
