#!/usr/bin/env python3
"""label_reads.py — read-level OMEGA_C instrument on mock samples (#228).

OMEGA_C decides, after clustering, which members are attributed to their
cluster center: a member is attributed when its correction p (the chance its
abundance arose as errors of the center) is >= OMEGA_C. Clusters do not depend
on OMEGA_C, so one `dada --cluster-trace` run scores every threshold.

Each unique in a mock's trace gets a label from what it is, not from what dada
did with it:
  allele    within 2 edits of a truth allele; or not a truth chimera, within
            --max-edit (10) of a truth allele and no closer to a foreign
            sequence: an error copy of that allele (edit 0 = the allele itself)
  chimera   3+ edits from every allele, but a two-parent join of truth alleles
            with <= 1 mismatch (substitution-only, equal length)
  foreign   within --foreign-edit (4) of a foreign sequence (an ASV from a host
            or blank sample more than --foreign-edit from every truth allele)
            and closer to it than to any allele: cross-talk or contamination
  other     none of these (e.g. PhiX or off-target)
Edits come from `dada2-rs reference-eval` (banded NW).

Then, at each OMEGA_C threshold T (log10 p recomputed from abundance and E,
so calc_pA underflow to 0 is still ranked; centers are always attributed):
  allele reads: attributed to their own allele's cluster | attributed to
                another truth cluster | in a cluster whose center is not a
                truth allele (an ASV-level miss, independent of T) | unattributed
  (T > 1 is "no correction": only centers are attributed)
  other labels: attributed to a truth cluster (false acceptance: inflates a
                true ASV's abundance) | attributed elsewhere | unattributed

Outputs:
  --uniques TSV   one row per unique: sample, id, abundance, label, truth ref,
                  truth edit, foreign edit, chimera mismatches, center id,
                  center's truth allele (or ""), is_center, log10 p
  --sweep TSV     per sample and pooled ("ALL"), threshold, read counts per
                  outcome
  --abundance TSV per sample, threshold (1e-40 and 1.5 = no correction) and
                  species: reads attributed to its truth clusters and their
                  fraction; with --composition (TSV: species as in the truth
                  names, e.g. Escherichia_coli, and expected fraction) also the log2 ratio to expected. The two
                  Salmonella alleles (genomic copies 6:1) give a ratio check
                  that needs no composition table
  stdout          pooled sweep table, and the calibration of allele copies:
                  quantiles of log10 p and the fraction below each threshold

Usage:
  label_reads.py --dada2-rs BIN --truth truth150.fa --traces trace/Zymo.{1,2,3}.json.gz \\
      [--foreign-dada dada/run_all_oc0 --samples samples.tsv] --workdir W \\
      --uniques uniques.tsv --sweep sweep.tsv [--threads N]
"""

import argparse
import collections
import csv
import gzip
import json
import math
import os
import subprocess

THRESHOLDS = [0.0, 1e-200, 1e-100, 1e-80, 1e-60, 1e-40, 1e-20, 1e-10, 1e-5, 1e-2, 1.5]


def read_fasta(path):
    recs, name, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(seq)))
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def log10_tail(a, e):
    """log10 P(X >= a), X ~ Poisson(e), summed in log space: the unconditional
    tail that dada compares to OMEGA_C (calc_pA with prior = true)."""
    if e <= 0:
        return float("-inf")
    lg = lambda k: -e + k * math.log(e) - math.lgamma(k + 1)
    tot, k = lg(a), a + 1
    while True:
        t = lg(k)
        tot = max(tot, t) + math.log1p(math.exp(-abs(tot - t)))
        if t < tot - 40 or k > a + 100000:
            break
        k += 1
    return tot / math.log(10)


def short(name):
    """Species, plus the allele suffix when it is not the first (a1)."""
    if not name:
        return ""
    head = name.split(";")[0]
    sp = head.split("_complete")[0]
    al = head.rsplit("_", 1)[-1]
    return sp if al == "a1" else f"{sp}_{al}"


def species(allele):
    return allele.rsplit("_a", 1)[0] if allele.rsplit("_", 1)[-1][:1] == "a" and allele.rsplit("_", 1)[-1][1:].isdigit() else allele


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def chimera_mm(s, truth):
    """Fewest mismatches of s to any prefix-of-A + suffix-of-B join, A != B."""
    n = len(s)
    mm = {}
    for name, t in truth:
        if len(t) != n:
            continue
        c = [0]
        for x, y in zip(s, t):
            c.append(c[-1] + (x != y))
        mm[name] = c
    best = None
    for a, ca in mm.items():
        for b, cb in mm.items():
            if a == b:
                continue
            for i in range(1, n):
                v = ca[i] + (cb[n] - cb[i])
                if best is None or v < best:
                    best = v
    return best if best is not None else 10**6


def ref_eval(binary, query, ref, workdir, tag, threads, screen):
    out = os.path.join(workdir, f"{tag}.per_asv.tsv")
    cmd = [binary, "reference-eval", "--asvs", query, "--reference", ref, "--per-asv", out,
           "-o", os.devnull, "--threads", str(threads)]
    if screen is not None:
        cmd += ["--kdist-screen", str(screen)]
    subprocess.run(cmd, check=True, stderr=subprocess.DEVNULL)
    res = {}
    with open(out) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["edit"] != "":
                res[r["query_id"]] = (r["best_ref"], int(r["edit"]))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dada2-rs", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--traces", nargs="+", required=True)
    ap.add_argument("--foreign-dada", help="dada output dir; non-mock samples' ASVs form the foreign set")
    ap.add_argument("--samples", help="samples.tsv (needed with --foreign-dada)")
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--max-edit", type=int, default=10)
    ap.add_argument("--foreign-edit", type=int, default=4)
    ap.add_argument("--abundance")
    ap.add_argument("--composition")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--uniques")
    ap.add_argument("--sweep")
    args = ap.parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    D, F = args.max_edit, args.foreign_edit

    truth = read_fasta(args.truth)
    truth_seq = {s: n for n, s in truth}

    # Foreign set: ASVs from host and blank samples, minus anything near a truth
    # allele (mock cross-talk into other samples would otherwise count).
    foreign_fa = None
    if args.foreign_dada:
        kinds = {r["sample"]: r["kind"] for r in csv.DictReader(open(args.samples), delimiter="\t")}
        seqs = set()
        for f in os.listdir(args.foreign_dada):
            s = f[:-5] if f.endswith(".json") else None
            if s is None or kinds.get(s, "mock") == "mock":
                continue
            with open(os.path.join(args.foreign_dada, f)) as fh:
                for a in json.load(fh)["asvs"]:
                    seqs.add(a["sequence"])
        seqs = [s for s in seqs if min(hamming(s, t) for _, t in truth) > F]
        foreign_fa = os.path.join(args.workdir, "foreign.fa")
        with open(foreign_fa, "w") as fh:
            fh.writelines(f">f{i}\n{s}\n" for i, s in enumerate(sorted(seqs)))
        print(f"foreign set: {len(seqs)} host/blank ASVs more than {F} edits from truth")

    # Every unique of every mock trace, keyed sample:raw_seq_id.
    uniq = {}
    for path in args.traces:
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            t = json.load(fh)
        sample, seqs = t["sample"], t["sequences"]
        for c in t["clusters"]:
            center = seqs[c["center_seq_id"]]
            for m in c.get("members") or []:
                s = seqs[m["raw_seq_id"]]
                is_center = m["raw_seq_id"] == c["center_seq_id"]
                if is_center:
                    lp = 0.0
                elif m["pval"] and m["pval"] > 0:
                    lp = math.log10(m["pval"])
                else:
                    lp = log10_tail(m["abundance"], m["e_reads"])
                uniq[f"{sample}:{m['raw_seq_id']}"] = dict(
                    sample=sample, seq=s, abundance=m["abundance"], center=c["id"],
                    center_truth=truth_seq.get(center, ""), is_center=int(is_center), log10p=lp)
    qfa = os.path.join(args.workdir, "uniques.fa")
    with open(qfa, "w") as fh:
        fh.writelines(f">{k}\n{u['seq']}\n" for k, u in uniq.items())
    print(f"{len(uniq)} uniques from {len(args.traces)} mock trace(s)")

    t_hit = ref_eval(args.dada2_rs, qfa, args.truth, args.workdir, "truth", args.threads, None)
    f_hit = ref_eval(args.dada2_rs, qfa, foreign_fa, args.workdir, "foreign", args.threads, 0.5) \
        if foreign_fa else {}

    for k, u in uniq.items():
        tref, te = t_hit.get(k, ("", 10**6))
        fe = f_hit.get(k, ("", 10**6))[1]
        cm = chimera_mm(u["seq"], truth) if te >= 3 else 10**6
        if te <= 2:
            lab = "allele"
        elif cm <= 1:
            lab = "chimera"
        elif te <= D and te <= fe:
            lab = "allele"
        elif fe <= F:
            lab = "foreign"
        else:
            lab = "other"
        u.update(label=lab, truth_ref=short(tref) if lab == "allele" else "",
                 truth_edit=te, foreign_edit=fe, chim_mm=cm)

    if args.uniques:
        cols = ["sample", "id", "abundance", "label", "truth_ref", "truth_edit", "foreign_edit",
                "chim_mm", "center", "center_truth", "is_center", "log10p"]
        with open(args.uniques, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for k, u in uniq.items():
                row = dict(u, id=k, center_truth=short(u["center_truth"]))
                fh.write("\t".join(f"{row[c]:.2f}" if c == "log10p" else str(row[c]) for c in cols) + "\n")

    def outcome(u, thr):
        placed = u["is_center"] or thr == 0.0 or u["log10p"] >= math.log10(thr)
        ct = short(u["center_truth"])
        if u["label"] == "allele":
            if not ct:
                return "allele:nontruth_cluster"
            if not placed:
                return "allele:unattributed"
            return "allele:own" if ct == u["truth_ref"] else "allele:other_truth"
        if not placed:
            return f"{u['label']}:unattributed"
        return f"{u['label']}:into_truth" if ct else f"{u['label']}:elsewhere"

    sweep = collections.defaultdict(collections.Counter)
    for u in uniq.values():
        for thr in THRESHOLDS:
            o = outcome(u, thr)
            sweep[(u["sample"], thr)][o] += u["abundance"]
            sweep[("ALL", thr)][o] += u["abundance"]
    outcomes = sorted({o for c in sweep.values() for o in c})
    if args.sweep:
        with open(args.sweep, "w") as fh:
            fh.write("\t".join(["sample", "threshold"] + outcomes) + "\n")
            for (s, thr), c in sorted(sweep.items(), key=lambda x: (x[0][0], x[0][1])):
                fh.write("\t".join([s, f"{thr:g}"] + [str(c[o]) for o in outcomes]) + "\n")

    labs = collections.Counter()
    for u in uniq.values():
        labs[u["label"]] += u["abundance"]
    tot = sum(labs.values())
    print("reads by label: " + ", ".join(f"{k} {v} ({v / tot:.2%})" for k, v in labs.most_common()))
    allele_tot = labs["allele"] or 1
    print("\npooled mocks, by OMEGA_C threshold:")
    print(f"{'T':>8} {'allele own':>11} {'other truth':>12} {'nontruth cl.':>13} {'unattrib.':>10}"
          f" {'false accept':>13} {'(% of truth-cluster reads)':>27}")
    for thr in THRESHOLDS:
        c = sweep[("ALL", thr)]
        fa = sum(v for o, v in c.items() if o.endswith(":into_truth"))
        into = c["allele:own"] + c["allele:other_truth"] + fa
        print(f"{thr:>8g} {c['allele:own'] / allele_tot:>11.4f} {c['allele:other_truth'] / allele_tot:>12.4f}"
              f" {c['allele:nontruth_cluster'] / allele_tot:>13.4f} {c['allele:unattributed'] / allele_tot:>10.4f}"
              f" {fa:>13} {fa / into if into else 0:>27.4%}")

    if args.abundance:
        comp = {}
        if args.composition:
            for r in csv.reader(open(args.composition), delimiter="\t"):
                if r and not r[0].startswith("#"):
                    comp[r[0]] = float(r[1])
        alleles = [short(n) for n, _ in truth]
        def key(u):
            return short(u["center_truth"]) or None
        rows = []
        for s_ in sorted({u["sample"] for u in uniq.values()}):
            for thr in (1e-40, 1.5):
                cnt = collections.Counter()
                for u in uniq.values():
                    if u["sample"] != s_ or not key(u):
                        continue
                    if u["is_center"] or u["log10p"] >= math.log10(thr):
                        cnt[key(u)] += u["abundance"]
                tot = sum(cnt.values()) or 1
                for a in sorted({species(x) for x in alleles}):
                    n_sp = sum(v for k, v in cnt.items() if species(k) == a)
                    exp = comp.get(a)
                    fr = n_sp / tot
                    l2 = math.log2(fr / exp) if exp and fr > 0 else None
                    rows.append([s_, f"{thr:g}", a, n_sp, f"{fr:.4f}", "" if exp is None else exp,
                                 "" if l2 is None else f"{l2:.3f}"])
                sa, sb = cnt.get("Salmonella_enterica", 0), cnt.get("Salmonella_enterica_a2", 0)
                print(f"{s_} T={thr:g}: Salmonella a1:a2 = {sa}:{sb}"
                      + (f" = {sa / sb:.2f} (genomic 6.00)" if sb else ""))
        with open(args.abundance, "w") as fh:
            fh.write("sample\tthreshold\tspecies\treads\tfraction\texpected\tlog2_ratio\n")
            fh.writelines("\t".join(str(x) for x in r) + "\n" for r in rows)

    # Calibration: allele copies (not centers) in their own allele's cluster.
    lps = sorted(u["log10p"] for u in uniq.values() for _ in range(1)
                 if u["label"] == "allele" and not u["is_center"]
                 and short(u["center_truth"]) == u["truth_ref"])
    w = collections.Counter()
    for u in uniq.values():
        if u["label"] == "allele" and not u["is_center"] and short(u["center_truth"]) == u["truth_ref"]:
            for thr in THRESHOLDS[1:]:
                if u["log10p"] < math.log10(thr):
                    w[thr] += u["abundance"]
    nreads = sum(u["abundance"] for u in uniq.values() if u["label"] == "allele" and not u["is_center"]
                 and short(u["center_truth"]) == u["truth_ref"])
    if lps:
        q = lambda f: lps[int(f * (len(lps) - 1))]
        print(f"\ncalibration: {len(lps)} allele-copy uniques ({nreads} reads) in their own cluster;"
              f" log10 p quantiles 1%={q(.01):.1f} 5%={q(.05):.1f} 25%={q(.25):.1f} 50%={q(.5):.1f}")
        print("  reads below T: " + ", ".join(f"{thr:g} {w[thr] / nreads:.4%}" for thr in THRESHOLDS[1:]))


if __name__ == "__main__":
    main()
