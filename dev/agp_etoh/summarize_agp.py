#!/usr/bin/env python3
"""summarize_agp.py — per-sample, per-model outcomes of run_agp.sh (#105, #440).

Reads OUT (samples.tsv, kept.txt, filtered/*.json, models/*.log, dada/<model>/,
eval/<model>/). Training-set membership comes from each model's --verbose log
(the files learn-errors loaded, in order).

Outputs:
  --tsv      long table: sample, kind, site, preservation, collection, subject,
             plate, model, trained, reads, failed, frac_failed, asvs
  --mocks    long table: sample, model, reads, asvs, tp, near, fp, recall,
             precision (reference-eval summaries), and the fraction of ASV reads
             in TP, near and FP ASVs
  stdout     group x model matrices (failed fraction, mean ASVs per sample) for
             --models, plus each model's training-set size; with --pair A B,
             ASV-set agreement per group; mock scores for --models

Groups: host samples by site and preservation (frozen | etoh), then mock and
blank.

Usage:
  summarize_agp.py --out OUT [--tsv long.tsv] [--mocks mocks.tsv]
      [--models run_all_oc0,run_all_oc1e-40] [--pair run_all_oc0 run_all_oc1e-40]
"""

import argparse
import collections
import csv
import json
import os
import re


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def group_of(m):
    if m["kind"] != "host":
        return m["kind"]
    return f"{m['site']} {m['preservation']}"


def trained_set(log):
    names = []
    with open(log) as fh:
        for line in fh:
            hit = re.search(r"loaded \d+ unique\(s\) from (\S+)", line)
            if hit:
                names.append(os.path.basename(hit.group(1)).removesuffix(".fastq.gz"))
    return names


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--tsv")
    ap.add_argument("--mocks")
    ap.add_argument("--models", help="comma-separated models for the printed matrices")
    ap.add_argument("--pair", nargs=2, metavar=("A", "B"))
    args = ap.parse_args()
    out = args.out

    meta = {r["sample"]: r for r in read_tsv(os.path.join(out, "samples.tsv"))}
    kept = [s.strip() for s in open(os.path.join(out, "kept.txt")) if s.strip()]
    reads = {}
    for s in kept:
        with open(os.path.join(out, "filtered", f"{s}.json")) as fh:
            reads[s] = json.load(fh)["reads_out"]
    models = sorted(m for m in os.listdir(os.path.join(out, "dada")))
    trained = {m: trained_set(os.path.join(out, "models", f"{m}.log")) for m in models}

    rows = []
    for m in models:
        failed = collections.Counter()
        with open(os.path.join(out, "dada", m, "failed.tsv")) as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("sequence\t"):
                    continue
                _, s, n = line.rstrip("\n").split("\t")
                failed[s] += int(n)
        tset = set(trained[m])
        for s in kept:
            with open(os.path.join(out, "dada", m, f"{s}.json")) as fh:
                d = json.load(fh)
            md = meta[s]
            rows.append(dict(sample=s, kind=md["kind"], site=md["site"],
                             preservation=md["preservation"], collection=md["collection"],
                             subject=md["subject"], plate=md["plate"], model=m,
                             trained=int(s in tset), reads=reads[s], failed=failed[s],
                             frac_failed=failed[s] / reads[s], asvs=d["num_asvs"]))
    if args.tsv:
        cols = list(rows[0].keys())
        with open(args.tsv, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(f"{r[c]:.5f}" if isinstance(r[c], float) else str(r[c])
                                   for c in cols) + "\n")

    shown = args.models.split(",") if args.models else models
    groups = sorted({group_of(meta[s]) for s in kept},
                    key=lambda g: (g in ("mock", "blank"), g))
    agg = collections.defaultdict(lambda: [0, 0, 0, 0])
    for r in rows:
        a = agg[(group_of(meta[r["sample"]]), r["model"])]
        a[0] += r["reads"]; a[1] += r["failed"]; a[2] += r["asvs"]; a[3] += 1
    w = max(10, max(len(m) for m in shown) + 2)
    print("training samples:", ", ".join(f"{m} {len(trained[m])}" for m in shown))
    for title, fn, fmt in (("failed fraction (pooled reads)", lambda a: a[1] / a[0], "{:.4f}"),
                           ("mean ASVs per sample", lambda a: a[2] / a[3], "{:.1f}")):
        print(f"\n{title}")
        print(f"{'':18}{'n':>4}" + "".join(f"{m:>{w}}" for m in shown))
        for g in groups:
            n = agg[(g, shown[0])][3]
            print(f"{g:18}{n:>4}" + "".join(f"{fmt.format(fn(agg[(g, m)])):>{w}}" for m in shown))

    if args.pair:
        a_m, b_m = args.pair
        per = collections.defaultdict(lambda: [0, 0, 0.0, 0])
        for s in kept:
            sets = []
            for m in (a_m, b_m):
                with open(os.path.join(out, "dada", m, f"{s}.json")) as fh:
                    sets.append({x["sequence"]: x["abundance"] for x in json.load(fh)["asvs"]})
            a, b = sets
            both = a.keys() & b.keys()
            tot = sum(a.values()) + sum(b.values())
            p = per[group_of(meta[s])]
            p[0] += len(both); p[1] += len(a.keys() | b.keys())
            p[2] += (sum(a[k] for k in both) + sum(b[k] for k in both)) / tot if tot else 1.0
            p[3] += 1
        print(f"\nASV-set agreement, {a_m} vs {b_m}: ASVs in both / either; mean read fraction in shared ASVs")
        for g in groups:
            p = per[g]
            print(f"{g:18}{p[0]:>7}/{p[1]:<7}{p[0] / p[1]:>7.3f}{p[2] / p[3]:>9.4f}")

    mocks = [s for s in kept if meta[s]["kind"] == "mock"]
    mrows = []
    for m in models:
        for s in mocks:
            path = os.path.join(out, "eval", m, f"{s}.json")
            if not os.path.exists(path):
                continue
            with open(path) as fh:
                e = json.load(fh)
            cls = collections.Counter()
            with open(os.path.join(out, "eval", m, f"{s}.per_asv.tsv")) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    cls[r["class"]] += int(r["abundance"])
            tot = sum(cls.values()) or 1
            mrows.append(dict(sample=s, model=m, reads=reads[s], asvs=e["n_asvs"], tp=e["tp"],
                              near=e["near"], fp=e["fp"], recall=e["recall"],
                              precision=e["precision"], frac_tp_reads=cls["TP"] / tot,
                              frac_near_reads=cls["near"] / tot, frac_fp_reads=cls["FP"] / tot))
    if args.mocks and mrows:
        cols = list(mrows[0].keys())
        with open(args.mocks, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in mrows:
                fh.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c])
                                   for c in cols) + "\n")
    if mrows:
        print("\nmocks: tp/near/fp per model (truth = 9 alleles)")
        print(f"{'':10}{'reads':>7}" + "".join(f"{m:>{w}}" for m in shown))
        by = {(r["sample"], r["model"]): r for r in mrows}
        for s in mocks:
            cells = []
            for m in shown:
                r = by.get((s, m))
                cells.append(f"{r['tp']}/{r['near']}/{r['fp']}" if r else "-")
            print(f"{s:10}{reads[s]:>7}" + "".join(f"{c:>{w}}" for c in cells))
        print("\nmocks: % of ASV reads in TP / near (1-3 edits) / FP ASVs")
        for s in mocks:
            cells = []
            for m in shown:
                r = by.get((s, m))
                cells.append(f"{100 * r['frac_tp_reads']:.1f}/{100 * r['frac_near_reads']:.1f}/"
                             f"{100 * r['frac_fp_reads']:.1f}" if r else "-")
            print(f"{s:10}{reads[s]:>7}" + "".join(f"{c:>{w}}" for c in cells))


if __name__ == "__main__":
    main()
