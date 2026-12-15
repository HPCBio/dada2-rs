#!/usr/bin/env python3
"""Locate where two learn-time OMEGA_C arms of a paired run part ways (#440).

For each arm, reads the per-sample forward and reverse dada JSONs, the
merge-pairs output and the final table. Reports:

  1. Denoised ASV sets per direction and merged sequences: counts, shared,
     one-side.
  2. Each final one-side ASV split into its forward part (the first
     len(forward ASV) bases) and its reverse part (the reverse complement's
     first len(reverse ASV) bases), then classed by which part the other arm
     lacks: forward, reverse, both, or neither (both parts exist in the other
     arm, so the difference arises at merging or chimera removal).
  3. Error-model cells: err_out of arm B over arm A per transition and Q,
     weighted by the observations at that Q (trans counts from the reference
     base), the cells holding most of the mass and the most-changed cells
     with real mass.

Usage:
  locate_oneside.py --a LABEL=DIR --b LABEL=DIR [--top 15]
DIR holds dada_fwd/, dada_rev/, merged.json, seqtab_nochim.json and
err_fwd.json / err_rev.json, as dev/omega_c/run_arm.sh writes them.
"""
import argparse
import collections
import glob
import json
import math
import os

COMP = str.maketrans("ACGTN", "TGCAN")
NT = "ACGT"


def rc(s):
    return s.translate(COMP)[::-1]


def dada_set(d):
    """Union of ASV sequences and their reads over a directory of per-sample dada JSONs."""
    reads = collections.Counter()
    for f in glob.glob(os.path.join(d, "*.json")):
        j = json.load(open(f))
        if j.get("dada2_rs_command") == "dada-pooled-record":
            continue
        for a in j.get("asvs", []):
            reads[a["sequence"]] += a.get("abundance", 0)
    return reads


def merged_set(p):
    reads = collections.Counter()
    for s in json.load(open(p)).get("samples", []):
        for m in s.get("merged", []):
            if m.get("accept", False):
                reads[m["sequence"]] += m.get("abundance", 0)
    return reads


def table_set(p):
    j = json.load(open(p))
    reads = collections.Counter()
    for row in j["counts"]:
        for s, c in zip(j["sequences"], row):
            reads[s] += c
    return +reads


def load_arm(d):
    arm = {"fwd": dada_set(os.path.join(d, "dada_fwd")), "rev": dada_set(os.path.join(d, "dada_rev")),
           "merged": merged_set(os.path.join(d, "merged.json")),
           "final": table_set(os.path.join(d, "seqtab_nochim.json"))}
    arm["flen"] = collections.Counter(len(s) for s in arm["fwd"]).most_common(1)[0][0]
    arm["rlen"] = collections.Counter(len(s) for s in arm["rev"]).most_common(1)[0][0]
    return arm


def sets_line(name, a, b, la, lb):
    sh = set(a) & set(b)
    ta, tb = sum(a.values()), sum(b.values())
    oa, ob = set(a) - sh, set(b) - sh
    print(f"{name:8}{len(a):>9}{len(b):>9}{len(sh):>9}{len(oa):>9}{sum(a[s] for s in oa) / ta:>10.3%}"
          f"{len(ob):>9}{sum(b[s] for s in ob) / tb:>10.3%}")


def model_cells(ea, eb, la, lb, top):
    A = json.load(open(ea)); B = json.load(open(eb))
    tr = A["trans"]
    nq = len(A["err_out"][0])
    cells = []
    tot = 0
    for i in range(16):
        fi, ti = divmod(i, 4)
        if fi == ti:
            continue
        for q in range(nq):
            mass = sum(tr[fi * 4 + k][q] for k in range(4))
            if mass == 0:
                continue
            a, b = A["err_out"][i][q], B["err_out"][i][q]
            if a <= 0 or b <= 0:
                continue
            cells.append((mass, NT[fi] + ">" + NT[ti], q, a, b, b / a, tr[i][q]))
            tot += mass
    w = sum(m * math.log2(r) for m, _, _, _, _, r, _ in cells) / tot
    print(f"   mass-weighted mean log2({lb}/{la}) over substitution cells: {w:+.3f} ({2 ** w:.2f}x)")
    up = [c for c in cells if c[5] > 1]
    print(f"   cells where {lb} is higher: {len(up)} of {len(cells)}, holding "
          f"{sum(c[0] for c in up) / tot / 3:.1%} of the per-base mass")
    print(f"   {'cell':8}{'Q':>4}{'mass share':>12}{'subs ' + la:>14}{la:>11}{lb:>11}{'ratio':>8}")
    for m, t, q, a, b, r, n in sorted(cells, key=lambda c: -c[0])[:top]:
        print(f"   {t:8}{q:>4}{m / tot * 3:>12.2%}{n:>14}{a:>11.3e}{b:>11.3e}{r:>8.2f}")
    print("   largest changes among cells holding >= 0.1% of the mass:")
    big = [c for c in cells if c[0] / tot * 3 >= 0.001]
    for m, t, q, a, b, r, n in sorted(big, key=lambda c: -abs(math.log(c[5])))[:top]:
        print(f"   {t:8}{q:>4}{m / tot * 3:>12.2%}{n:>14}{a:>11.3e}{b:>11.3e}{r:>8.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--top", type=int, default=15)
    args = ap.parse_args()
    la, da = args.a.split("=", 1)
    lb, db = args.b.split("=", 1)
    A, B = load_arm(da), load_arm(db)

    print(f"== 1. Sets per stage (pooled over samples)\n{'stage':8}{la:>9}{lb:>9}{'shared':>9}"
          f"{la + ' only':>9}{'reads':>10}{lb + ' only':>9}{'reads':>10}")
    for k in ("fwd", "rev", "merged", "final"):
        sets_line(k, A[k], B[k], la, lb)

    print("\n== 2. Final one-side ASVs: which part the other arm lacks")
    for lab, X, Y in ((la, A, B), (lb, B, A)):
        only = set(X["final"]) - set(Y["final"])
        cls = collections.Counter(); rd = collections.Counter()
        for s in only:
            f, r = s[:X["flen"]], rc(s)[:X["rlen"]]
            k = ("fwd" if f not in Y["fwd"] else "") + ("+" if f not in Y["fwd"] and r not in Y["rev"] else "") \
                + ("rev" if r not in Y["rev"] else "")
            if not k:
                k = "neither (merged there)" if s in Y["merged"] else "neither (not merged there)"
            elif f not in X["fwd"] or r not in X["rev"]:
                k += " (part not in own denoised set: merge edge)"
            cls[k] += 1; rd[k] += X["final"][s]
        tr = sum(rd.values())
        print(f"{lab}: {len(only)} ASVs, {tr} reads")
        for k in sorted(cls, key=lambda k: -rd[k]):
            print(f"   missing in other arm: {k:52}{cls[k]:7} ASVs{rd[k]:9} reads ({rd[k] / max(tr, 1):.1%})")

    for d in ("fwd", "rev"):
        ea, eb = os.path.join(da, f"err_{d}.json"), os.path.join(db, f"err_{d}.json")
        if os.path.exists(ea) and os.path.exists(eb):
            print(f"\n== 3. Error model {d}: {lb} vs {la}, cells weighted by observations at that Q")
            model_cells(ea, eb, la, lb, args.top)


if __name__ == "__main__":
    main()
