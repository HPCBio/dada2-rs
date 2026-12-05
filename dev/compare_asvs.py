#!/usr/bin/env python3
"""Compare ASV sets between dada2-rs runs (A/B or baseline-vs-many).

Generalizes the ASV-tracing comparison used in the issue #15 k-mer-size
investigation: load each run's ASVs into a {sequence: abundance} map, diff each
run against a baseline, stratify the churned sets by abundance, and (for
equal-length ASVs) report the nearest-neighbor Hamming distance of each churned
ASV to the baseline set — the signal that distinguishes benign cluster
*fragmentation* (Hamming-1/2 from an existing ASV) from genuinely novel sequences.

It is schema-tolerant across the artifacts dada2-rs emits, auto-detected per input:
  * dada / dada-pooled : a DIRECTORY of per-sample `*.json` (asvs[] pooled), or a
                         single such file. Carries birth_type.
  * make-sequence-table / remove-bimera-denovo: a seqtab `.json`
                         (sequences[] + per-sample counts[][]; the latter is the
                         chimera-filtered final table).
  * merge-pairs        : a merged `.json` (samples[].merged[], accept-filtered).
  * R long CSV         : `sequence,sample,count` (`.csv` or `.csv.gz`), as written
                         by dev/benchmark/run_dada2_pooled.R and
                         dev/concordance/write_reference.R.

With --per-sample, sample names are normalised on both sides by stripping a
FASTQ/FASTA extension (R names samples by file, we name them by stem), and the
run exits 2 if a sample with reads on one side is missing from the other.
Per-sample mode also reports two count-level numbers over the union of nonzero
(sample, sequence) cells: "cells identical" (equal counts) and "reads placed
differently" (sum |a - b| / (total_a + total_b)).

Usage:
  compare_asvs.py --baseline LABEL=PATH --compare LABEL=PATH [--compare LABEL=PATH ...]

  PATH is a file (seqtab/merged JSON) or a directory (per-sample dada JSONs).
  LABEL is any short name (e.g. k5, k7, runA).

Examples:
  # dada-level, baseline k5 vs k6/k7/k8 (directories of per-sample dada JSONs)
  compare_asvs.py --baseline k5=dada_k5 --compare k6=dada_k6 --compare k7=dada_k7

  # final chimera-filtered tables (seqtab JSONs)
  compare_asvs.py --baseline k5=seqtab.nonchim.k5.json --compare k8=seqtab.nonchim.k8.json

  # per-sample control against R (pool=FALSE), final tables
  compare_asvs.py --per-sample --no-hamming --baseline R=seqtab_nochim_R.csv \
      --compare rs=seqtab_nochim.json

  # merged amplicons, drop low-abundance noise, machine-readable out
  compare_asvs.py --baseline a=merged_a.json --compare b=merged_b.json \
      --min-abundance 10 --json report.json

Pure stdlib; no dependencies.
"""

import argparse
import csv
import gzip
import json
import os
import re
import statistics
import sys
from glob import glob


# ---------------------------------------------------------------------------
# Loading: each loader returns {sequence: {"abundance": int, "birth": str|None}}
# pooled across samples (abundances summed; first-seen birth_type kept).
# ---------------------------------------------------------------------------

# In per-sample mode a run is keyed by (sample, sequence) rather than by
# sequence pooled across samples. That distinction is the whole point on a
# per-sample `dada` run: a sequence dropped from one sample but still called in
# another leaves the POOLED set identical, so pooling reports zero churn where
# the per-sample tables actually disagree. The PacBio minimizer sweep is exactly
# that case -- pooled ASV sets matched at every cutoff while 15 to 38 per-sample
# calls flipped.
SEP = "\t"


def key_of(sample, seq):
    return f"{sample}{SEP}{seq}" if sample is not None else seq


def seq_of(key):
    return key.rsplit(SEP, 1)[-1]


def sample_of(key):
    return key.rsplit(SEP, 1)[0] if SEP in key else None


def _accumulate(acc, seq, abundance, birth=None):
    e = acc.get(seq)
    if e is None:
        acc[seq] = {"abundance": int(abundance), "birth": birth}
    else:
        e["abundance"] += int(abundance)
        if e["birth"] is None and birth is not None:
            e["birth"] = birth


def _load_one_json(path, acc, per_sample=False, samples=None):
    """Add one JSON file's ASVs to acc. Returns the detected kind."""
    with open(path) as fh:
        d = json.load(fh)
    tag = d.get("dada2_rs_command") if isinstance(d, dict) else None

    # dada-pooled --pooled-record (`_pooled.json`) sits beside the per-sample
    # JSONs and repeats their ASVs at pooled abundance; counting it too would
    # double every abundance.
    if tag == "dada-pooled-record":
        return None

    if tag in ("dada", "dada-pooled"):
        smp = normalize_sample(d.get("sample") or os.path.basename(path)) if per_sample else None
        if samples is not None and smp is not None:
            samples.add(smp)
        for a in d.get("asvs", []):
            s = a.get("sequence")
            if s:
                _accumulate(acc, key_of(smp, s), a.get("abundance", 0), a.get("birth_type"))
        return "dada"

    if tag in (
        "make-sequence-table",
        "remove-bimera-denovo",
        "merge-sequence-tables",
        "collapse-no-mismatch",
    ):
        # Both use the seqtab schema (sequences[] + samples[] x counts[][]);
        # remove-bimera-denovo is the chimera-filtered final table.
        seqs = d.get("sequences", [])
        counts = d.get("counts", [])  # samples x sequences
        totals = [0] * len(seqs)
        for row in counts:
            for j, c in enumerate(row):
                if j < len(totals):
                    totals[j] += c
        if per_sample:
            for smp, row in zip(d.get("samples", []), counts):
                smp = normalize_sample(smp)
                if samples is not None:
                    samples.add(smp)
                for s, c in zip(seqs, row):
                    if s and c:
                        _accumulate(acc, key_of(smp, s), c)
        else:
            for s, t in zip(seqs, totals):
                if s:
                    _accumulate(acc, s, t)
        return "seqtab"

    if tag == "merge-pairs":
        for samp in d.get("samples", []):
            smp = (samp.get("sample") or samp.get("name")) if per_sample else None
            if smp is not None:
                smp = normalize_sample(smp)
                if samples is not None:
                    samples.add(smp)
            for m in samp.get("merged", []):
                s = m.get("sequence")
                if s and m.get("accept", False):
                    _accumulate(acc, key_of(smp, s), m.get("abundance", 0))
        return "merged"

    raise ValueError(
        f"{path}: unrecognized dada2_rs_command tag {tag!r} "
        f"(expected dada, dada-pooled, make-sequence-table, remove-bimera-denovo, or merge-pairs)"
    )


_SAMPLE_EXT_RE = re.compile(r"\.(fastq|fq|fasta|fas|fa)(\.gz)?$")


def normalize_sample(name):
    """Strip a FASTQ/FASTA extension: R names samples by file
    (`F3D0_F_filt.fastq.gz`), dada2-rs by stem (`F3D0_F_filt`)."""
    return _SAMPLE_EXT_RE.sub("", name)


def is_r_table(path):
    return path.endswith(".csv") or path.endswith(".csv.gz")


def load_r_table(path, acc, per_sample=False, samples=None):
    """Add an R long CSV (`sequence,sample,count`) to acc. Sequences are
    upper-cased; zero-count rows still declare their sample."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        for row in csv.DictReader(fh):
            smp = normalize_sample(row["sample"])
            if samples is not None:
                samples.add(smp)
            c = int(float(row["count"]))
            if c:
                seq = row["sequence"].strip().upper()
                _accumulate(acc, key_of(smp if per_sample else None, seq), c)
    return "r-table"


def load_run(path, per_sample=False, samples=None):
    """Load a run from a file or a directory of per-sample dada JSONs.
    Returns (asv_map, kind). If `samples` is a set, every sample the input
    declares (normalised, including samples with no ASVs) is added to it."""
    acc = {}
    if is_r_table(path):
        return acc, load_r_table(path, acc, per_sample, samples)
    if os.path.isdir(path):
        files = sorted(glob(os.path.join(path, "*.json"))
                       + glob(os.path.join(path, "*.json.gz")))
        if not files:
            raise ValueError(f"{path}: directory contains no *.json files")
        kinds = set()
        for f in files:
            if f.endswith(".gz"):
                raise ValueError(f"{f}: gzipped input not supported; gunzip first")
            kinds.add(_load_one_json(f, acc, per_sample, samples))
        kinds.discard(None)
        if not kinds:
            raise ValueError(f"{path}: directory holds only a --pooled-record, no per-sample JSONs")
        kind = kinds.pop() if len(kinds) == 1 else "mixed"
    else:
        kind = _load_one_json(path, acc, per_sample, samples)
        if kind is None:
            raise ValueError(f"{path}: a --pooled-record; pass the directory of per-sample JSONs instead")
    return acc, kind


# ---------------------------------------------------------------------------
# Comparison
# ---------------------------------------------------------------------------

def filter_min_abund(asv_map, min_abundance):
    if min_abundance <= 1:
        return asv_map
    return {s: e for s, e in asv_map.items() if e["abundance"] >= min_abundance}


def cell_agreement(a, b):
    """Count-level agreement between two {key: count} maps keyed by
    (sample, sequence), over the union of nonzero cells.

    cells_identical: fraction of those cells whose counts are equal.
    reads_placed_differently: sum |a - b| / (total_a + total_b), so 0 means the
    same reads in the same cells and 1 means no overlap at all.
    """
    keys = {k for k, c in a.items() if c} | {k for k, c in b.items() if c}
    ta, tb = sum(a.values()), sum(b.values())
    same = sum(1 for k in keys if a.get(k, 0) == b.get(k, 0))
    l1 = sum(abs(a.get(k, 0) - b.get(k, 0)) for k in keys)
    return {
        "cells": len(keys),
        "cells_identical": same / len(keys) if keys else 1.0,
        "reads_a": ta,
        "reads_b": tb,
        "reads_placed_differently": l1 / (ta + tb) if ta + tb else 0.0,
    }


def counts_of(asv_map):
    return {k: e["abundance"] for k, e in asv_map.items()}


def samples_with_reads(counts):
    return {sample_of(k) for k, c in counts.items() if c}


def check_same_samples(label_a, a, declared_a, label_b, b, declared_b):
    """Exit 2 if a sample with reads in one table is not declared in the other.

    `a`/`b` are {key: count}; `declared_*` are the normalised sample names each
    input lists. A naming mismatch would otherwise read as 0% of cells
    identical. Samples with no reads are allowed to be absent, because R's long
    CSV writes nonzero rows only and so cannot declare an empty sample.
    """
    oa = sorted(samples_with_reads(a) - declared_b)
    ob = sorted(samples_with_reads(b) - declared_a)
    if not oa and not ob:
        return
    print(f"ERROR: sample names differ after normalisation: "
          f"{len(oa)} with reads in {label_a} but not in {label_b} (e.g. {oa[:3]}), "
          f"{len(ob)} with reads in {label_b} but not in {label_a} (e.g. {ob[:3]}).",
          file=sys.stderr)
    sys.exit(2)


def abundance_summary(asv_map, seqs):
    """Stratify a subset of sequences by abundance."""
    ab = sorted((asv_map[s]["abundance"] for s in seqs), reverse=True)
    if not ab:
        return {"n": 0, "lt10": 0, "ge10": 0, "max": 0, "median": 0}
    return {
        "n": len(ab),
        "singletons": sum(1 for a in ab if a == 1),
        "lt10": sum(1 for a in ab if a < 10),
        "ge10": sum(1 for a in ab if a >= 10),
        "max": max(ab),
        "median": int(statistics.median(ab)),
    }


def hamming(a, b):
    if len(a) != len(b):
        return None
    return sum(x != y for x, y in zip(a, b))


def nearest_in(key, pool_list):
    """Min Hamming distance from key's sequence to any equal-length sequence in
    pool_list, plus that neighbor's KEY. (None, None) if nothing equal-length."""
    q = seq_of(key)
    best_d, best = None, None
    for t in pool_list:
        h = hamming(q, seq_of(t))
        if h is not None and (best_d is None or h < best_d):
            best_d, best = h, t
            if h == 0:
                break
    return best_d, best


def flip_pairs(base_map, other_map, only_base, only_other):
    """Pair up per-sample churn WITHIN each sample.

    A per-sample run can keep every sample's ASV COUNT identical while the calls
    themselves differ -- one sequence standing in for another. That is invisible
    to a set diff, which just reports N lost and N gained, and it is a very
    different finding from N deaths plus N unrelated births: a substitution moves
    reads between neighbours, while a birth/death pair changes what was detected.

    Greedy nearest-Hamming matching inside a sample, closest pair first, so the
    reported distances are the best case available -- if even the best pairing is
    distant, the substitution reading is wrong.
    """
    by_sample = {}
    for k in only_base:
        by_sample.setdefault(sample_of(k), ([], []))[0].append(k)
    for k in only_other:
        by_sample.setdefault(sample_of(k), ([], []))[1].append(k)

    pairs, unpaired_base, unpaired_other = [], [], []
    for smp, (lost, gained) in sorted(by_sample.items()):
        cand = []
        for a in lost:
            for b in gained:
                h = hamming(seq_of(a), seq_of(b))
                if h is not None:
                    cand.append((h, a, b))
        cand.sort(key=lambda t: t[0])
        used_a, used_b = set(), set()
        for h, a, b in cand:
            if a in used_a or b in used_b:
                continue
            used_a.add(a)
            used_b.add(b)
            pairs.append({
                "sample": smp,
                "hamming": h,
                "lost_abundance": base_map[a]["abundance"],
                "gained_abundance": other_map[b]["abundance"],
                "gained_birth": other_map[b]["birth"],
                "len": len(seq_of(a)),
            })
        unpaired_base += [a for a in lost if a not in used_a]
        unpaired_other += [b for b in gained if b not in used_b]
    return pairs, unpaired_base, unpaired_other


def compare(baseline, base_map, other_label, other_map, do_hamming, n_examples,
            per_sample=False):
    bset, oset = set(base_map), set(other_map)
    only_base = bset - oset
    only_other = oset - bset
    shared = bset & oset
    result = {
        "label": other_label,
        "baseline_n": len(bset),
        "other_n": len(oset),
        "shared": len(shared),
        f"only_{baseline}": len(only_base),
        f"only_{other_label}": len(only_other),
        "churn": len(only_base) + len(only_other),
        "abundance": {
            f"only_{baseline}": abundance_summary(base_map, only_base),
            f"only_{other_label}": abundance_summary(other_map, only_other),
        },
    }
    if per_sample:
        result["cells"] = cell_agreement(counts_of(base_map), counts_of(other_map))
    if per_sample and (only_base or only_other):
        pairs, ub, uo = flip_pairs(base_map, other_map, only_base, only_other)
        dh = [p["hamming"] for p in pairs]
        result["flips"] = {
            "n_paired": len(pairs),
            "unpaired_lost": len(ub),
            "unpaired_gained": len(uo),
            "samples_affected": len({p["sample"] for p in pairs}),
            "hamming1": sum(1 for h in dh if h == 1),
            "hamming_le2": sum(1 for h in dh if h <= 2),
            "hamming_median": int(statistics.median(dh)) if dh else None,
            "hamming_max": max(dh) if dh else None,
            "abundance_equal": sum(1 for p in pairs
                                   if p["lost_abundance"] == p["gained_abundance"]),
            "examples": sorted(pairs, key=lambda p: -p["gained_abundance"])[:n_examples],
        }

    if do_hamming:
        # For the churned-in-other set (the "new at this run" ASVs), find nearest
        # baseline neighbor — the fragmentation signal.
        base_list = list(bset)
        examples = []
        for s in sorted(only_other, key=lambda s: -other_map[s]["abundance"])[:n_examples]:
            d, nb = nearest_in(s, base_list)
            examples.append({
                "abundance": other_map[s]["abundance"],
                "birth": other_map[s]["birth"],
                "min_hamming_to_baseline": d,
                "neighbor_abundance": base_map[nb]["abundance"] if nb else None,
            })
        # Distribution of nearest-neighbor distances over ALL churned-in-other.
        dists = []
        for s in only_other:
            d, _ = nearest_in(s, base_list)
            if d is not None:
                dists.append(d)
        result["hamming"] = {
            "n_with_equal_length_neighbor": len(dists),
            "hamming1": sum(1 for d in dists if d == 1),
            "le2": sum(1 for d in dists if d <= 2),
            "examples": examples,
        }
    return result


# ---------------------------------------------------------------------------
# CLI + reporting
# ---------------------------------------------------------------------------

def parse_label_path(s):
    if "=" not in s:
        raise argparse.ArgumentTypeError(f"expected LABEL=PATH, got {s!r}")
    label, path = s.split("=", 1)
    if not label or not path:
        raise argparse.ArgumentTypeError(f"expected LABEL=PATH, got {s!r}")
    return label, path


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Compare ASV sets between dada2-rs runs (baseline vs one or more).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--baseline", required=True, type=parse_label_path,
                   metavar="LABEL=PATH", help="Baseline run (file or dada dir).")
    p.add_argument("--compare", required=True, action="append", type=parse_label_path,
                   metavar="LABEL=PATH", help="Run(s) to compare vs baseline. Repeatable.")
    p.add_argument("--min-abundance", type=int, default=1,
                   help="Drop ASVs below this pooled abundance before diffing (default 1).")
    p.add_argument("--no-hamming", action="store_true",
                   help="Skip nearest-neighbor Hamming analysis (faster; needed if lengths vary widely).")
    p.add_argument("--examples", type=int, default=8,
                   help="Number of top-abundance churned ASVs to detail per comparison (default 8).")
    p.add_argument("--per-sample", action="store_true",
                   help="Key ASVs by (sample, sequence) instead of pooling across "
                        "samples, and report flip pairing. Use this on per-sample "
                        "`dada` runs: a sequence dropped from one sample but still "
                        "called in another leaves the POOLED set identical, so the "
                        "default mode reports zero churn where the per-sample "
                        "tables disagree.")
    p.add_argument("--json", metavar="OUT", help="Also write the full report as JSON.")
    args = p.parse_args(argv)

    blabel, bpath = args.baseline
    bsamples = set()
    base_map, bkind = load_run(bpath, args.per_sample, bsamples)
    base_map = filter_min_abund(base_map, args.min_abundance)

    report = {
        "baseline": {"label": blabel, "path": bpath, "kind": bkind, "n_asv": len(base_map)},
        "per_sample": args.per_sample,
        "min_abundance": args.min_abundance,
        "comparisons": [],
    }

    for olabel, opath in args.compare:
        osamples = set()
        omap, okind = load_run(opath, args.per_sample, osamples)
        if args.per_sample:
            check_same_samples(blabel, counts_of(base_map), bsamples,
                               olabel, counts_of(omap), osamples)
        omap = filter_min_abund(omap, args.min_abundance)
        # An R table is a seqtab in another format, so that pairing is expected.
        if okind != bkind and {okind, bkind} != {"seqtab", "r-table"}:
            print(f"WARNING: {olabel} kind={okind} differs from baseline kind={bkind}; "
                  f"comparing anyway by sequence.", file=sys.stderr)
        report["comparisons"].append(
            compare(blabel, base_map, olabel, omap, not args.no_hamming,
                    args.examples, args.per_sample)
        )

    _print_report(report, blabel)
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(report, fh, indent=2)
        print(f"\nWrote {args.json}")
    return 0


def _print_report(report, blabel):
    b = report["baseline"]
    unit = "per-sample ASV calls" if report.get("per_sample") else "ASVs"
    print(f"\nBaseline {b['label']} ({b['kind']}): {b['n_asv']} {unit}"
          + (f"  [min_abundance={report['min_abundance']}]" if report["min_abundance"] > 1 else ""))
    print("=" * 64)
    for c in report["comparisons"]:
        ol = c["label"]
        print(f"\n{ol} ({c['other_n']} ASVs) vs {blabel} ({c['baseline_n']}):")
        print(f"  shared={c['shared']}  only_{blabel}={c[f'only_{blabel}']}  "
              f"only_{ol}={c[f'only_{ol}']}  churn={c['churn']}")
        if "cells" in c:
            x = c["cells"]
            print(f"  cells identical {x['cells_identical']:.4%} of {x['cells']}  "
                  f"reads placed differently {x['reads_placed_differently']:.4%}  "
                  f"(reads {blabel} {x['reads_a']}, {ol} {x['reads_b']})")
        ab_b = c["abundance"][f"only_{blabel}"]
        ab_o = c["abundance"][f"only_{ol}"]
        print(f"  only_{blabel} abundance: n={ab_b['n']} <10={ab_b['lt10']} "
              f">=10={ab_b['ge10']} max={ab_b['max']} median={ab_b['median']}")
        print(f"  only_{ol} abundance: n={ab_o['n']} <10={ab_o['lt10']} "
              f">=10={ab_o['ge10']} max={ab_o['max']} median={ab_o['median']}")
        if "flips" in c:
            f = c["flips"]
            print(f"  FLIP PAIRING (within-sample substitutions): {f['n_paired']} paired "
                  f"across {f['samples_affected']} sample(s); "
                  f"unpaired lost={f['unpaired_lost']} gained={f['unpaired_gained']}")
            print(f"    pair Hamming: median={f['hamming_median']} max={f['hamming_max']} "
                  f"H1={f['hamming1']} <=2={f['hamming_le2']}")
            print(f"    pairs with EQUAL abundance on both sides: {f['abundance_equal']}"
                  f" of {f['n_paired']}")
            if f["unpaired_lost"] or f["unpaired_gained"]:
                print("    NOTE: unpaired churn is a genuine death or birth, not a "
                      "substitution -- read those separately.")
            for e in f["examples"]:
                print(f"      {e['sample'][:24]:<24} H={e['hamming']:<3} "
                      f"lost_abund={e['lost_abundance']:>6} -> "
                      f"gained_abund={e['gained_abundance']:>6}  "
                      f"birth={str(e['gained_birth'])}")
        if "hamming" in c:
            h = c["hamming"]
            print(f"  nearest-baseline Hamming (only_{ol}): "
                  f"Hamming-1={h['hamming1']} <=2={h['le2']} "
                  f"of {h['n_with_equal_length_neighbor']} equal-length")
            if h["examples"]:
                print(f"  top only_{ol} ASVs (fragmentation check):")
                for e in h["examples"]:
                    print(f"    abund={e['abundance']:>6}  birth={str(e['birth']):<10}  "
                          f"minH={e['min_hamming_to_baseline']}  "
                          f"neighbor_abund={e['neighbor_abundance']}")


if __name__ == "__main__":
    sys.exit(main())
