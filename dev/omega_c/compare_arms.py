#!/usr/bin/env python3
"""compare_arms.py — what changes when learn-errors fits at OMEGA_C 1e-40 instead of 0 (#440)?

Compares two arms of one dataset run through the same pipeline (run_arm.sh),
differing only in learn-time OMEGA_C: A (default 0, R learnErrors) and B
(1e-40). Reports, for the chimera-filtered table and the table before it:

  1. ASV sets: shared / only-A / only-B ASVs and their reads.
  2. Shared ASVs: do their counts move? Per-cell log2(B/A) over cells present
     in both; reads placed differently (sum |a-b| / (sum a + sum b)); per-sample
     total change.
  3. One-side ASVs: abundance and prevalence quantiles; edit distance to the
     nearest shared ASV (reference-eval); how many the other arm removed as
     bimeras; genus, and whether that genus is among the shared ASVs.
  4. Chimeras: bimeras removed per arm.
  5. Taxonomy (--taxonomy, assigned once over both arms): reads per genus per
     arm; per-sample genus-level Bray-Curtis between arms.
  6. Mocks (--truth, --mocks): TP / near (1-3 edits) / FP ASVs and reads per
     mock and arm (reference-eval).

Writes a text report to stdout and, with --tsv-dir, one TSV per section.

Usage:
  compare_arms.py --a oc0=ARM_A --b oc1e-40=ARM_B --dada2-rs BIN [--taxonomy tax.json]
      [--truth truth.fa --mocks Mock1,Mock2] [--tsv-dir DIR] [--threads N]
"""

import argparse
import collections
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from compare_asvs import load_run, sample_of, seq_of  # noqa: E402


def table(path):
    """{sample: {seq: count}} from a seqtab JSON."""
    acc, _ = load_run(path, per_sample=True)
    t = collections.defaultdict(dict)
    for k, c in acc.items():
        t[sample_of(k)][seq_of(k)] = c["abundance"]
    return t


def totals(t):
    out = collections.Counter()
    for row in t.values():
        for s, c in row.items():
            out[s] += c
    return out


def q(xs, fs=(0.5, 0.9, 1.0)):
    xs = sorted(xs)
    if not xs:
        return "-"
    return " / ".join(f"{xs[min(len(xs) - 1, int(f * (len(xs) - 1)))]:g}" for f in fs)


def ref_eval(binary, queries, refs, threads, tag, workdir):
    """{query seq: edit distance to nearest ref} via reference-eval."""
    if not queries or not refs:
        return {}
    qf, rf = os.path.join(workdir, f"{tag}.q.fa"), os.path.join(workdir, f"{tag}.r.fa")
    qs = sorted(queries)
    with open(qf, "w") as fh:
        fh.writelines(f">q{i}\n{s}\n" for i, s in enumerate(qs))
    with open(rf, "w") as fh:
        fh.writelines(f">r{i}\n{s}\n" for i, s in enumerate(sorted(refs)))
    out = os.path.join(workdir, f"{tag}.tsv")
    subprocess.run([binary, "reference-eval", "--asvs", qf, "--reference", rf, "--per-asv", out,
                    "-o", os.devnull, "--threads", str(threads)], check=True, stderr=subprocess.DEVNULL)
    res = {}
    with open(out) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["edit"] != "":
                res[qs[int(r["query_id"][1:])]] = int(r["edit"])
    return res


def edit_class(e):
    if e is None:
        return "none"
    return "1" if e == 1 else "2-3" if e <= 3 else "4-10" if e <= 10 else ">10"


def bray_curtis(a, b):
    keys = set(a) | set(b)
    num = sum(abs(a.get(k, 0) - b.get(k, 0)) for k in keys)
    den = sum(a.values()) + sum(b.values())
    return num / den if den else 0.0


class Report:
    def __init__(self, tsv_dir):
        self.tsv_dir = tsv_dir
        if tsv_dir:
            os.makedirs(tsv_dir, exist_ok=True)

    def section(self, title):
        print(f"\n== {title}")

    def tsv(self, name, head, rows):
        if self.tsv_dir:
            with open(os.path.join(self.tsv_dir, name), "w") as fh:
                fh.write("\t".join(head) + "\n")
                fh.writelines("\t".join(str(x) for x in r) + "\n" for r in rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--a", required=True, help="LABEL=ARM_DIR (the OMEGA_C 0 arm)")
    ap.add_argument("--b", required=True, help="LABEL=ARM_DIR (the OMEGA_C 1e-40 arm)")
    ap.add_argument("--dada2-rs", required=True)
    ap.add_argument("--taxonomy", help="assign-taxonomy/assign-species JSON over both arms")
    ap.add_argument("--truth")
    ap.add_argument("--mocks", default="", help="comma-separated mock sample names")
    ap.add_argument("--tsv-dir")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    la, da = args.a.split("=", 1)
    lb, db = args.b.split("=", 1)
    rep = Report(args.tsv_dir)
    work = tempfile.mkdtemp(prefix="cmp_omega_c_")

    tax = {}
    if args.taxonomy:
        with open(args.taxonomy) as fh:
            d = json.load(fh)
        lev = d["levels"]
        gi = lev.index("Genus") if "Genus" in lev else len(lev) - 1
        for r in d["assignments"]:
            t = r["taxonomy"]
            tax[r["sequence"]] = (t[gi] if gi < len(t) and t[gi] else
                                  "unassigned:" + next((x for x in reversed(t[:gi]) if x), "NA"))

    for stage, fname in (("before chimera removal", "seqtab.json"), ("final (chimera-filtered)", "seqtab_nochim.json")):
        ta, tb = table(os.path.join(da, fname)), table(os.path.join(db, fname))
        sa, sb = totals(ta), totals(tb)
        shared = set(sa) & set(sb)
        oa, ob = set(sa) - shared, set(sb) - shared
        ra, rb = sum(sa.values()), sum(sb.values())
        tag = "final" if "final" in stage else "prechim"
        rep.section(f"1. ASV sets, {stage}")
        print(f"{'':10}{'ASVs':>8}{'reads':>12}{'shared ASVs':>13}{'reads in shared':>17}{'one-side ASVs':>15}{'one-side reads':>16}")
        rows = []
        for lab, s, o, r in ((la, sa, oa, ra), (lb, sb, ob, rb)):
            rs = sum(s[x] for x in shared)
            ro = sum(s[x] for x in o)
            print(f"{lab:10}{len(s):>8}{r:>12}{len(shared):>13}{rs / r:>17.4%}{len(o):>15}{ro / r:>16.4%}")
            rows.append([stage, lab, len(s), r, len(shared), rs, len(o), ro])
        rep.tsv(f"sets_{tag}.tsv", ["stage", "arm", "asvs", "reads", "shared_asvs", "shared_reads",
                                    "oneside_asvs", "oneside_reads"], rows)

        rep.section(f"2. Shared ASVs: count changes, {stage}")
        lr, diff, tot = [], 0, 0
        for smp in set(ta) | set(tb):
            ca, cb = ta.get(smp, {}), tb.get(smp, {})
            for s in shared:
                x, y = ca.get(s, 0), cb.get(s, 0)
                diff += abs(x - y)
                tot += x + y
                if x and y:
                    lr.append(math.log2(y / x))
        absl = [abs(v) for v in lr]
        print(f"cells in both: {len(lr)}; |log2(B/A)| median / 90% / 99% / max: "
              f"{q(absl, (0.5, 0.9, 0.99, 1.0))}; cells unchanged: {sum(v == 0 for v in lr) / max(1, len(lr)):.2%}")
        print(f"reads of shared ASVs placed differently: {diff / max(1, tot):.4%}")
        per = []
        for smp in sorted(set(ta) | set(tb)):
            x, y = sum(ta.get(smp, {}).values()), sum(tb.get(smp, {}).values())
            if x or y:
                per.append((smp, x, y, (y - x) / x if x else float("inf")))
        ch = [p[3] for p in per if math.isfinite(p[3])]
        print(f"per-sample total reads, (B-A)/A: median {statistics.median(ch):+.3%}, "
              f"min {min(ch):+.3%}, max {max(ch):+.3%} ({len(per)} samples)")
        rep.tsv(f"samples_{tag}.tsv", ["sample", f"reads_{la}", f"reads_{lb}", "rel_change"],
                [[p[0], p[1], p[2], f"{p[3]:.5f}"] for p in per])

        rep.section(f"3. One-side ASVs, {stage}")
        prev = {lab: collections.Counter() for lab in (la, lb)}
        for lab, t in ((la, ta), (lb, tb)):
            for row in t.values():
                for s in row:
                    prev[lab][s] += 1
        bim = {}
        if "final" in stage:
            pa, pb = totals(table(os.path.join(da, "seqtab.json"))), totals(table(os.path.join(db, "seqtab.json")))
            bim = {la: pa, lb: pb}
        shared_genera = collections.Counter(tax.get(s) for s in shared) if tax else {}
        rows = []
        for lab, s, o, other in ((la, sa, oa, lb), (lb, sb, ob, la)):
            if not o:
                print(f"{lab}: none")
                continue
            ed = ref_eval(args.dada2_rs, o, shared, args.threads, f"{tag}_{lab}", work)
            cls = collections.Counter()
            clsr = collections.Counter()
            for x in o:
                c = edit_class(ed.get(x))
                cls[c] += 1
                clsr[c] += s[x]
            print(f"{lab}: {len(o)} ASVs, {sum(s[x] for x in o)} reads; abundance median/90%/max "
                  f"{q([s[x] for x in o])}; prevalence (samples) {q([prev[lab][x] for x in o])}")
            print("   edits to nearest shared ASV (ASVs / reads): "
                  + ", ".join(f"{k} {cls[k]}/{clsr[k]}" for k in ("1", "2-3", "4-10", ">10", "none") if cls[k]))
            if bim:
                inpre = [x for x in o if x in bim[other]]
                print(f"   present in the other arm before chimera removal (removed there as bimera): "
                      f"{len(inpre)} ASVs, {sum(s[x] for x in inpre)} reads")
            if tax:
                g = collections.Counter()
                for x in o:
                    g[tax.get(x, "NA")] += s[x]
                novel = {k: v for k, v in g.items() if k not in shared_genera}
                print(f"   genera: {len(g)}; reads in genera absent from shared ASVs: "
                      f"{sum(novel.values())} ({', '.join(f'{k} {v}' for k, v in sorted(novel.items(), key=lambda x: -x[1])[:5])})")
            for x in sorted(o, key=lambda x: -s[x]):
                rows.append([lab, x, s[x], prev[lab][x], ed.get(x, ""), tax.get(x, ""),
                             int(x in bim.get(other, {}))])
        rep.tsv(f"oneside_{tag}.tsv", ["arm", "sequence", "reads", "samples", "edit_to_shared", "genus",
                                       "in_other_prechimera"], rows)

    rep.section("4. Chimeras")
    for lab, d in ((la, da), (lb, db)):
        p, f = totals(table(os.path.join(d, "seqtab.json"))), totals(table(os.path.join(d, "seqtab_nochim.json")))
        rm = set(p) - set(f)
        print(f"{lab}: {len(rm)} of {len(p)} ASVs removed as bimeras, {sum(p[x] for x in rm) / sum(p.values()):.3%} of reads")

    if tax:
        rep.section("5. Taxonomy (genus), final tables")
        ta, tb = table(os.path.join(da, "seqtab_nochim.json")), table(os.path.join(db, "seqtab_nochim.json"))
        ga, gb = collections.Counter(), collections.Counter()
        bc = []
        for smp in sorted(set(ta) | set(tb)):
            xa, xb = collections.Counter(), collections.Counter()
            for s, c in ta.get(smp, {}).items():
                xa[tax.get(s, "NA")] += c
            for s, c in tb.get(smp, {}).items():
                xb[tax.get(s, "NA")] += c
            ga.update(xa)
            gb.update(xb)
            if xa and xb:
                ta_, tb_ = sum(xa.values()), sum(xb.values())
                bc.append((smp, bray_curtis({k: v / ta_ for k, v in xa.items()}, {k: v / tb_ for k, v in xb.items()})))
        vals = [v for _, v in bc]
        print(f"genera: {la} {len(ga)}, {lb} {len(gb)}, only {la} {len(set(ga) - set(gb))}, only {lb} {len(set(gb) - set(ga))}")
        print(f"per-sample genus Bray-Curtis {la} vs {lb}: median {statistics.median(vals):.4f}, "
              f"90% {sorted(vals)[int(0.9 * (len(vals) - 1))]:.4f}, max {max(vals):.4f}")
        A, Bt = sum(ga.values()), sum(gb.values())
        mv = sorted(set(ga) | set(gb), key=lambda g: -abs(gb[g] / Bt - ga[g] / A))
        print("largest genus shifts (fraction of reads, A -> B): "
              + "; ".join(f"{g} {ga[g] / A:.4f} -> {gb[g] / Bt:.4f}" for g in mv[:6]))
        rep.tsv("genus.tsv", ["genus", f"reads_{la}", f"reads_{lb}"], [[g, ga[g], gb[g]] for g in mv])
        rep.tsv("bray_curtis.tsv", ["sample", "genus_bray_curtis"], [[s, f"{v:.5f}"] for s, v in bc])

    mocks = [m for m in args.mocks.split(",") if m]
    if args.truth and mocks:
        rep.section("6. Mocks against truth (final tables)")
        truth = []
        with open(args.truth) as fh:
            for line in fh:
                if not line.startswith(">"):
                    truth.append(line.strip().upper())
        rows = []
        print(f"{'mock':12}{'arm':10}{'reads':>8}{'ASVs':>6}{'TP':>4}{'near':>6}{'FP':>5}{'TP reads':>10}{'near reads':>12}{'FP reads':>10}")
        for m in mocks:
            for lab, d in ((la, da), (lb, db)):
                row = table(os.path.join(d, "seqtab_nochim.json")).get(m, {})
                ed = ref_eval(args.dada2_rs, set(row), set(truth), args.threads, f"mock_{m}_{lab}", work)
                c, r = collections.Counter(), collections.Counter()
                for s, n in row.items():
                    e = ed.get(s)
                    k = "TP" if e == 0 else "near" if e is not None and e <= 3 else "FP"
                    c[k] += 1
                    r[k] += n
                tot = sum(r.values()) or 1
                print(f"{m:12}{lab:10}{tot:>8}{len(row):>6}{c['TP']:>4}{c['near']:>6}{c['FP']:>5}"
                      f"{r['TP'] / tot:>10.2%}{r['near'] / tot:>12.2%}{r['FP'] / tot:>10.2%}")
                rows.append([m, lab, tot, len(row), c["TP"], c["near"], c["FP"], r["TP"], r["near"], r["FP"]])
        rep.tsv("mocks.tsv", ["mock", "arm", "reads", "asvs", "tp", "near", "fp", "tp_reads", "near_reads", "fp_reads"], rows)


if __name__ == "__main__":
    main()
