#!/usr/bin/env python3
"""model_rates.py — compare learn-errors models' substitution rates to a reference.

For each model: iterations, training transitions observed, the observed
substitution fraction in its `trans`, and the ratio of its err_out to the
reference's in three quality bands. A band ratio is a geometric mean over the
12 substitution rows and the band's quality scores, weighted by the reference
model's observed transitions from that base at that score, so every model is
averaged over the same cells.

Usage:
  model_rates.py --ref all.json [--tsv out.tsv] model.json [model.json ...]
"""

import argparse
import json
import math
import os

BANDS = ((10, 24), (25, 34), (35, 40))


def load(path):
    with open(path) as fh:
        return json.load(fh)


def band_ratio(err, ref_err, ref_trans, lo, hi):
    num = den = 0.0
    for i in range(16):
        if i % 5 == 0:
            continue
        base = 4 * (i // 4)
        for q in range(lo, min(hi, len(err[i]) - 1) + 1):
            w = sum(ref_trans[j][q] for j in range(base, base + 4))
            if w and err[i][q] > 0 and ref_err[i][q] > 0:
                num += w * math.log(err[i][q] / ref_err[i][q])
                den += w
    return math.exp(num / den) if den else float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref", required=True)
    ap.add_argument("--tsv")
    ap.add_argument("models", nargs="+")
    args = ap.parse_args()

    ref = load(args.ref)
    cols = ["model", "iterations", "trans_obs", "obs_sub"] + [f"q{lo}_{hi}" for lo, hi in BANDS]
    rows = []
    for p in args.models:
        m = load(p)
        t = m["trans"]
        tot = sum(map(sum, t))
        sub = sum(sum(t[i]) for i in range(16) if i % 5)
        rows.append([os.path.splitext(os.path.basename(p))[0], m["iterations"], tot,
                     f"{sub / tot:.5f}"] +
                    [f"{band_ratio(m['err_out'], ref['err_out'], ref['trans'], lo, hi):.3f}"
                     for lo, hi in BANDS])
    out = open(args.tsv, "w") if args.tsv else None
    for r in [cols] + rows:
        line = "\t".join(str(x) for x in r)
        print(line)
        if out:
            out.write(line + "\n")


if __name__ == "__main__":
    main()
