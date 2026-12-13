#!/usr/bin/env python3
"""sample_deviance.py — per-sample fit of an error model (#105, arm A).

Takes one learn-errors model and the per-sample `dada --aux-outputs` JSONs made
with it. `aux.transitions` is the sample's 16 x nq count of center-base ->
read-base transitions at each quality score, over the members the model
explained (correct = true; the failed uniques are not in it). For each
(from-base a, quality q) cell with n reads, the model predicts the 4 outcomes
with err_out[a->b][q].

Per sample:
  bases        sum of all transition counts
  obs_sub      observed substitutions (b != a)
  exp_sub      sum over cells of n * (1 - err_out[a->a][q])
  oe           obs_sub / exp_sub: < 1 means the model predicts more errors than
               the sample shows (overestimate), > 1 fewer (underestimate)
  oe_q<lo>_<hi>  the same within a quality band
  G, df, G_df  multinomial deviance 2 * sum y log(y / (n p)) over cells with
               n > 0; df = 3 per cell. G grows with depth for a fixed misfit,
               so compare G_df only between samples of similar depth.

--metadata is any TSV with a header row (rows starting with '#' are
skipped): --id-col names the sample column and --group-col the column
reported as `site` (defaults fit QIIME 2 metadata; for dev/agp_etoh's
samples.tsv use --id-col sample --group-col site). `lane` is the L<n> prefix
of Moving Pictures sample IDs, empty otherwise.

Usage:
  sample_deviance.py --model all.json --metadata sample-metadata.tsv \\
      --tsv out.tsv aux/all/*.json
"""

import argparse
import json
import math
import os
import re

BANDS = ((2, 24), (25, 34), (35, 40))


def score(trans, ncol, err):
    """Return the per-sample statistics as a dict."""
    out = {"bases": 0, "obs_sub": 0, "exp_sub": 0.0, "G": 0.0, "df": 0}
    band = {b: [0, 0.0] for b in BANDS}
    for a in range(4):
        for q in range(ncol):
            ys = [trans[(4 * a + b) * ncol + q] for b in range(4)]
            n = sum(ys)
            if n == 0:
                continue
            ps = [err[4 * a + b][q] for b in range(4)]
            tot = sum(ps)
            ps = [p / tot for p in ps]  # rows sum to 1 up to rounding
            sub = n - ys[a]
            esub = n * (1.0 - ps[a])
            out["bases"] += n
            out["obs_sub"] += sub
            out["exp_sub"] += esub
            out["df"] += 3
            for y, p in zip(ys, ps):
                if y:
                    out["G"] += 2.0 * y * math.log(y / (n * p))
            for lo, hi in BANDS:
                if lo <= q <= hi:
                    band[(lo, hi)][0] += sub
                    band[(lo, hi)][1] += esub
    out["oe"] = out["obs_sub"] / out["exp_sub"] if out["exp_sub"] else float("nan")
    out["G_df"] = out["G"] / out["df"] if out["df"] else float("nan")
    for (lo, hi), (o, e) in band.items():
        out[f"oe_q{lo}_{hi}"] = o / e if e else float("nan")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--model", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--id-col", default="sample-id")
    ap.add_argument("--group-col", default="body-site")
    ap.add_argument("--tsv")
    ap.add_argument("aux", nargs="+")
    args = ap.parse_args()

    with open(args.model) as fh:
        err = json.load(fh)["err_out"]
    site = {}
    with open(args.metadata) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        id_i, grp_i = header.index(args.id_col), header.index(args.group_col)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].startswith("#"):
                continue
            site[f[id_i]] = f[grp_i]

    model = os.path.splitext(os.path.basename(args.model))[0]
    cols = ["sample", "site", "lane", "model", "reads", "bases", "obs_sub", "exp_sub", "oe"] + \
        [f"oe_q{lo}_{hi}" for lo, hi in BANDS] + ["G", "df", "G_df"]
    out = open(args.tsv, "w") if args.tsv else None
    print("\t".join(cols))
    if out:
        out.write("\t".join(cols) + "\n")
    for p in sorted(args.aux):
        with open(p) as fh:
            d = json.load(fh)
        a = d["aux"]
        r = score(a["transitions"], a["transitions_ncol"], err)
        r.update(sample=d["sample"], site=site.get(d["sample"], ""), lane=d["sample"][1] if re.match(r"L\d+S", d["sample"]) else "",
                 model=model, reads=d["total_reads"])
        line = "\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols)
        print(line)
        if out:
            out.write(line + "\n")


if __name__ == "__main__":
    main()
