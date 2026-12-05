#!/usr/bin/env python3
"""compare_taxonomy.py — statistical comparison of taxonomy assignment runs.

Each run is `label=path`, where path is either a dada2-rs assign-taxonomy /
assign-species JSON (.json or .json.gz) or a CSV from taxonomy_r.R. Runs are
joined on the query sequence.

An exact-match check between dada2-rs and R measures bootstrap noise, not
agreement (#186): the two tools cannot share an RNG stream. So the report is
built around CONTROL CHANNELS. Pass within-tool pairs (each tool at two seeds;
two R runs at one seed, which differ only where R breaks genus ties with
std::random_device) alongside the cross-tool pairs, and read a cross-tool
difference only against those.

Reported:
  1. Per run, per level: rows assigned (non-NA).
  2. Per pair: rows differing at ANY level, then per level the split into
     `name` (both assigned, different names), `a_only` / `b_only` (one side
     NA), and `boundary` = how many of the differing rows have BOTH bootstraps
     within --window of --min-boot at that level (the expected kind of
     disagreement: a replicate or two either side of the cut-off).
  3. Per pair, per level: mean |Δ bootstrap| and the share of rows within 5.

Usage:
  compare_taxonomy.py rs=rs.json rs_s2=rs.seed2.json R1=r1.csv R2=r2.csv \\
      --pairs rs:R1,rs:rs_s2,R1:R2 [--min-boot 50] [--window 10]
Without --pairs every pair is compared.
"""
import argparse
import csv
import gzip
import itertools
import json
import sys


def load(path):
    """Return (levels, {sequence: (taxa tuple, boots tuple or None)})."""
    if path.endswith(".csv"):
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
        if not rows:
            sys.exit(f"{path}: empty")
        cols = list(rows[0].keys())
        levels = [c for c in cols if c != "sequence" and not c.startswith("boot_")]
        # addSpecies adds a Species level without a bootstrap column.
        bcols = [f"boot_{l}" if f"boot_{l}" in cols else None for l in levels]
        out = {}
        for r in rows:
            taxa = tuple(r[l] or None for l in levels)
            boots = (tuple(int(float(r[c])) if c and r[c] else None for c in bcols)
                     if any(bcols) else None)
            out[r["sequence"]] = (taxa, boots)
        return levels, out
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        d = json.load(f)
    levels = d["levels"]
    out = {}
    for a in d["assignments"]:
        taxa = tuple(a["taxonomy"])
        boots = a.get("bootstrap")
        if boots is not None:
            # assign-species adds a Species level without a bootstrap.
            boots = tuple(boots) + (None,) * (len(levels) - len(boots))
        out[a["sequence"]] = (taxa, boots)
    return levels, out


def compare(a, b, levels_a, levels_b, min_boot, window):
    common_levels = [l for l in levels_a if l in levels_b]
    ia = [levels_a.index(l) for l in common_levels]
    ib = [levels_b.index(l) for l in common_levels]
    seqs = sorted(set(a) & set(b))
    per = {l: dict(name=0, a_only=0, b_only=0, boundary=0, dboot=[])
           for l in common_levels}
    any_diff = 0
    for s in seqs:
        ta, ba = a[s]
        tb, bb = b[s]
        differs = False
        for l, i, j in zip(common_levels, ia, ib):
            x, y = ta[i], tb[j]
            p = per[l]
            bx = ba[i] if ba else None
            by = bb[j] if bb else None
            if bx is not None and by is not None:
                p["dboot"].append(abs(bx - by))
            # Caveat: each bootstrap counts agreement with that tool's own best
            # taxon, and neither output names it below --min-boot, so where the
            # best taxa differ |Δboot| compares counts for different taxa.
            if x == y:
                continue
            differs = True
            if x is None:
                p["b_only"] += 1
            elif y is None:
                p["a_only"] += 1
            else:
                p["name"] += 1
            if (bx is not None and by is not None
                    and abs(bx - min_boot) <= window and abs(by - min_boot) <= window):
                p["boundary"] += 1
        any_diff += differs
    return common_levels, len(seqs), any_diff, per


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", metavar="LABEL=PATH")
    ap.add_argument("--pairs", help="comma-separated A:B label pairs (default: all)")
    ap.add_argument("--min-boot", type=int, default=50)
    ap.add_argument("--window", type=int, default=10,
                    help="a differing call is 'boundary' when both bootstraps are "
                         "within this many replicates of --min-boot (default 10)")
    ap.add_argument("--tsv", help="also write per-pair, per-level rows to this TSV")
    args = ap.parse_args()

    runs = {}
    for spec in args.runs:
        label, _, path = spec.partition("=")
        if not path:
            sys.exit(f"bad run spec (need LABEL=PATH): {spec}")
        runs[label] = load(path)

    print("== assigned rows per level")
    for label, (levels, d) in runs.items():
        counts = [sum(1 for t, _ in d.values() if t[i] is not None)
                  for i in range(len(levels))]
        print(f"  {label:<14} n={len(d):<7} " +
              "  ".join(f"{l}={c}" for l, c in zip(levels, counts)))

    if args.pairs:
        pairs = [tuple(p.split(":")) for p in args.pairs.split(",")]
        for p in pairs:
            for l in p:
                if l not in runs:
                    sys.exit(f"--pairs names unknown run {l!r}")
    else:
        pairs = list(itertools.combinations(runs, 2))

    tsv_rows = []
    for la, lb in pairs:
        (lva, da), (lvb, db) = runs[la], runs[lb]
        levels, n, any_diff, per = compare(da, db, lva, lvb, args.min_boot, args.window)
        if n != len(da) or n != len(db):
            print(f"  WARNING: {la} has {len(da)} rows, {lb} {len(db)}, "
                  f"{n} shared", file=sys.stderr)
        print(f"\n== {la} vs {lb}: {any_diff}/{n} rows differ at any level "
              f"({100 * any_diff / n if n else 0:.2f}%)")
        print(f"  {'level':<10} {'name':>6} {la + '_only':>12} {lb + '_only':>12} "
              f"{'boundary':>9} {'mean|Δboot|':>12} {'|Δ|≤5':>7}")
        for l in levels:
            p = per[l]
            nd = p["name"] + p["a_only"] + p["b_only"]
            db_ = p["dboot"]
            mean = sum(db_) / len(db_) if db_ else float("nan")
            le5 = 100 * sum(1 for x in db_ if x <= 5) / len(db_) if db_ else float("nan")
            bnd = f"{p['boundary']}/{nd}" if nd else "0"
            print(f"  {l:<10} {p['name']:>6} {p['a_only']:>12} {p['b_only']:>12} "
                  f"{bnd:>9} {mean:>12.2f} {le5:>6.1f}%")
            tsv_rows.append([la, lb, l, n, any_diff, p["name"], p["a_only"],
                             p["b_only"], p["boundary"], f"{mean:.3f}", f"{le5:.2f}"])

    if args.tsv:
        with open(args.tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["a", "b", "level", "n", "rows_differ_any", "name", "a_only",
                        "b_only", "boundary", "mean_abs_dboot", "pct_dboot_le5"])
            w.writerows(tsv_rows)


if __name__ == "__main__":
    main()
