#!/usr/bin/env python3
"""bench_taxonomy.py — taxonomy assignment benchmark: R DADA2 vs dada2-rs (#186).

Times `assign-taxonomy` (+ `assign-species`) against R's `assignTaxonomy`
(+ `addSpecies`) on the SAME query FASTA, so differences in denoising cannot
leak in, and runs the control channels the output comparison needs.

Every step is its own process wrapped with os.wait4(): wall, CPU, and peak RSS
(ru_maxrss), the same instrument as bench_pooled.py. R steps also print their
own call time (excluding R start-up and FASTA reading), recorded as r_call_s.

Arms, all at --threads on both stacks (R gets multithread=--threads; dada2-rs's
default of 1 would repeat the asymmetry fixed in 220fc77):
  full ref     : --reps reps of each stack. dada2-rs reps use the default seed,
                 so rep 2 must reproduce rep 1 exactly (checked). R reps use
                 one fixed seed: R draws its bootstrap from Rcpp::runif, which
                 follows set.seed() and is generated before threading, but it
                 breaks genus ties with std::random_device (src/taxonomy.cpp), so
                 R reps differ only where a tie decides a call.
  seeds        : each stack at each --seeds value, full ref, taxonomy only: the
                 bootstrap's own spread, the control channel for R vs dada2-rs.
  species      : with --species-ref, assign-species / addSpecies on each full-ref
                 taxonomy rep. dada2-rs assign-species mirrors addSpecies (it
                 applies matchGenera), so that is the R function compared.
  ref sizes    : with --ref-sizes N,..., the training set subsampled to N
                 sequences (fixed seed), taxonomy only, --size-reps reps each.
                 The reference-size axis is the one #186 says is untested.

Outputs in --outdir: queries.fa, summary.csv (one row per step), per-step logs,
assignments under <ref>/, and compare_*.txt from compare_taxonomy.py.

Usage:
  python3 bench_taxonomy.py seqtab_nochim.json --label miseq \\
      --tax-ref silva_nr99_v138.2_toGenus_trainset.fa.gz \\
      --species-ref silva_v138.2_assignSpecies.fa.gz \\
      --dada2rs target/release/dada2-rs --run-r --threads 48 --numa bind
"""
import argparse
import csv
import gzip
import json
import os
import random
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bench_pooled as bp  # noqa: E402  (NUMA policy + version capture)

R_SCRIPT = HERE / "taxonomy_r.R"
COMPARE = HERE / "compare_taxonomy.py"


def run_step(results, meta, cmd, logf, capture_stdout=False):
    """Run cmd as one process under the NUMA policy; append a summary row."""
    cmd = [str(c) for c in bp.numa_wrap(cmd)]
    print(f"  ==> {meta['stack']} {meta['step']} ref={meta['ref']} "
          f"rep={meta['rep']} seed={meta['seed']}", flush=True)
    start = time.time()
    with open(logf, "wb") as lf:
        lf.write((" ".join(cmd) + "\n").encode())
        lf.flush()
        proc = subprocess.Popen(cmd, stdout=lf if capture_stdout else subprocess.DEVNULL,
                                stderr=subprocess.STDOUT if capture_stdout else lf)
        _pid, status, ru = os.wait4(proc.pid, 0)
    wall = time.time() - start
    rc = os.waitstatus_to_exitcode(status)
    rss_kb = ru.ru_maxrss / 1024 if sys.platform == "darwin" else ru.ru_maxrss
    cpu = ru.ru_utime + ru.ru_stime
    r_call = ""
    if meta["stack"] == "R":
        m = re.search(r"R_CALL_SECONDS ([0-9.]+)", Path(logf).read_text(errors="replace"))
        r_call = f"{float(m.group(1)):.2f}" if m else ""
    row = {**meta, "wall_s": f"{wall:.2f}", "cpu_s": f"{cpu:.2f}",
           "cores": f"{cpu / wall:.1f}" if wall > 0 else "",
           "maxrss_gb": f"{rss_kb / 1024 / 1024:.3f}", "r_call_s": r_call, "rc": rc}
    results.append(row)
    print(f"      wall {row['wall_s']} s  cores {row['cores']}  "
          f"rss {row['maxrss_gb']} GB" + (f"  r_call {r_call} s" if r_call else "") +
          (f"  FAILED rc={rc}, see {logf}" if rc else ""), flush=True)
    return rc


def write_queries(src, dst):
    """Write the query FASTA both stacks read. Accepts a sequence-table JSON
    (headers = sequence_ids) or a FASTA (copied as is)."""
    if src.endswith(".json") or src.endswith(".json.gz"):
        opener = gzip.open if src.endswith(".gz") else open
        with opener(src, "rt") as f:
            d = json.load(f)
        seqs = d["sequences"]
        ids = d.get("sequence_ids") or [f"ASV{i + 1}" for i in range(len(seqs))]
        with open(dst, "w") as out:
            for i, s in zip(ids, seqs):
                out.write(f">{i}\n{s}\n")
        return len(seqs)
    opener = gzip.open if src.endswith(".gz") else open
    n = 0
    with opener(src, "rt") as f, open(dst, "w") as out:
        for line in f:
            n += line.startswith(">")
            out.write(line)
    return n


def read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    recs, hdr, buf = [], None, []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(buf)))
                hdr, buf = line.rstrip("\n"), []
            else:
                buf.append(line.strip())
    if hdr is not None:
        recs.append((hdr, "".join(buf)))
    return recs


def subsample_ref(recs, n, seed, dst):
    """Uniform random subsample of n training sequences, in original order."""
    keep = sorted(random.Random(seed).sample(range(len(recs)), n))
    with gzip.open(dst, "wt", compresslevel=1) as out:
        for i in keep:
            h, s = recs[i]
            out.write(f"{h}\n{s}\n")


def same_assignments(a, b):
    def load(p):
        opener = gzip.open if str(p).endswith(".gz") else open
        with opener(p, "rt") as f:
            return json.load(f)["assignments"]
    try:
        return load(a) == load(b)
    except (OSError, ValueError, KeyError):
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("queries", help="sequence-table JSON or FASTA of query sequences")
    ap.add_argument("--label", required=True, help="dataset label for summary.csv")
    ap.add_argument("--tax-ref", required=True, help="assignTaxonomy training FASTA")
    ap.add_argument("--species-ref", help="assignSpecies FASTA (Illumina arm)")
    ap.add_argument("--outdir", default="bench_taxonomy_out")
    ap.add_argument("--dada2rs", help="dada2-rs binary (required unless --no-run-rust)")
    ap.add_argument("--rscript", default="Rscript", help="Rscript (or a wrapper)")
    ap.add_argument("--run-r", action="store_true", help="also run R DADA2")
    ap.add_argument("--no-run-rust", action="store_true")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--numa", choices=["none", "interleave", "bind"], default="none")
    ap.add_argument("--reps", type=int, default=2, help="full-ref reps per stack")
    ap.add_argument("--seeds", default="1,2",
                    help="extra dada2-rs seeds for the bootstrap-spread control "
                         "channel (comma-separated; empty to skip)")
    ap.add_argument("--min-boot", type=int, default=50)
    ap.add_argument("--ref-sizes", default="",
                    help="comma-separated training-set subsample sizes (e.g. "
                         "10000,50000,150000); taxonomy only")
    ap.add_argument("--size-reps", type=int, default=1)
    ap.add_argument("--subsample-seed", type=int, default=186)
    ap.add_argument("--no-r-sizes", action="store_true",
                    help="run the ref-size arm on dada2-rs only")
    args = ap.parse_args()

    run_rs = not args.no_run_rust
    if run_rs and not args.dada2rs:
        ap.error("--dada2rs is required unless --no-run-rust")
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    logs = out / "logs"
    logs.mkdir(exist_ok=True)
    bp.numa_init(args.numa, args.threads)
    if run_rs:
        bp.capture_version(args.dada2rs, out)

    qfa = out / "queries.fa"
    nq = write_queries(args.queries, qfa)
    print(f"  {nq} queries -> {qfa}", flush=True)

    refs = [("full", Path(args.tax_ref), args.reps, args.run_r)]
    sizes = [int(x) for x in args.ref_sizes.split(",") if x.strip()]
    if sizes:
        recs = read_fasta(args.tax_ref)
        print(f"  training set: {len(recs)} sequences", flush=True)
        (out / "refs").mkdir(exist_ok=True)
        for n in sizes:
            if n >= len(recs):
                print(f"  skip ref size {n}: >= full set", file=sys.stderr)
                continue
            dst = out / "refs" / f"sub{n}.fa.gz"
            subsample_ref(recs, n, args.subsample_seed, dst)
            refs.append((f"sub{n}", dst, args.size_reps,
                         args.run_r and not args.no_r_sizes))
        del recs

    results = []
    base = {"dataset": args.label, "nquery": nq, "threads": args.threads,
            "numa": bp.NUMA_EFFECTIVE}
    T = str(args.threads)

    def meta(stack, step, ref, rep, seed=""):
        return {**base, "stack": stack, "step": step, "ref": ref, "rep": rep,
                "seed": seed}

    for name, ref, reps, with_r in refs:
        d = out / name
        d.mkdir(exist_ok=True)
        species = name == "full" and args.species_ref
        for rep in range(1, reps + 1):
            if run_rs:
                tj = d / f"rs.tax.rep{rep}.json"
                run_step(results, meta("dada2-rs", "assign-taxonomy", name, rep, "default"),
                         [args.dada2rs, "assign-taxonomy", "--ref-fasta", ref,
                          "--min-boot", args.min_boot, "--threads", T,
                          "--output-bootstraps", "--verbose", "-o", tj, qfa],
                         logs / f"rs.tax.{name}.rep{rep}.log")
                if species:
                    run_step(results, meta("dada2-rs", "assign-species", name, rep),
                             [args.dada2rs, "assign-species", "--ref-fasta",
                              args.species_ref, "--verbose",
                              "-o", d / f"rs.species.rep{rep}.json", tj],
                             logs / f"rs.species.{name}.rep{rep}.log")
            if with_r:
                rbase = d / f"R.tax.rep{rep}"
                run_step(results, meta("R", "assign-taxonomy", name, rep),
                         [args.rscript, R_SCRIPT, "step=taxonomy", f"queries={qfa}",
                          f"ref={ref}", f"out={rbase}", f"threads={T}",
                          f"min_boot={args.min_boot}"],
                         logs / f"R.tax.{name}.rep{rep}.log", capture_stdout=True)
                if species:
                    run_step(results, meta("R", "assign-species", name, rep),
                             [args.rscript, R_SCRIPT, "step=species",
                              f"tax={rbase}.rds", f"ref={args.species_ref}",
                              f"out={d / f'R.species.rep{rep}'}"],
                             logs / f"R.species.{name}.rep{rep}.log", capture_stdout=True)

    seeds = [s.strip() for s in args.seeds.split(",") if s.strip()]
    for s in seeds:
        if run_rs:
            run_step(results, meta("dada2-rs", "assign-taxonomy", "full", "seed", s),
                     [args.dada2rs, "assign-taxonomy", "--ref-fasta", args.tax_ref,
                      "--min-boot", args.min_boot, "--threads", T, "--seed", s,
                      "--output-bootstraps", "-o", out / "full" / f"rs.tax.seed{s}.json",
                      qfa],
                     logs / f"rs.tax.full.seed{s}.log")
        if args.run_r:
            run_step(results, meta("R", "assign-taxonomy", "full", "seed", s),
                     [args.rscript, R_SCRIPT, "step=taxonomy", f"queries={qfa}",
                      f"ref={args.tax_ref}", f"out={out / 'full' / f'R.tax.seed{s}'}",
                      f"threads={T}", f"min_boot={args.min_boot}", f"seed={s}"],
                     logs / f"R.tax.full.seed{s}.log", capture_stdout=True)

    fields = ["dataset", "nquery", "stack", "step", "ref", "rep", "seed", "threads",
              "numa", "wall_s", "cpu_s", "cores", "maxrss_gb", "r_call_s", "rc"]
    with open(out / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(results)

    print(f"\n{'stack':<9} {'step':<16} {'ref':<10} {'rep':<5} {'wall_s':>9} "
          f"{'r_call_s':>9} {'cores':>6} {'rss_gb':>8}")
    for r in results:
        print(f"{r['stack']:<9} {r['step']:<16} {r['ref']:<10} "
              f"{str(r['rep']) + (r['seed'] if r['rep'] == 'seed' else ''):<5} "
              f"{r['wall_s']:>9} {r['r_call_s']:>9} {r['cores']:>6} {r['maxrss_gb']:>8}")

    # dada2-rs reps at the default seed must be identical: if not, the timing
    # reps are not the same computation and the seed control channel is void.
    full = out / "full"
    if run_rs and args.reps > 1:
        for rep in range(2, args.reps + 1):
            ok = same_assignments(full / "rs.tax.rep1.json", full / f"rs.tax.rep{rep}.json")
            print(f"  determinism: rs rep1 vs rep{rep}: {'IDENTICAL' if ok else 'DIFFERENT'}")

    # Comparisons on the full reference: cross-tool next to its control channels.
    for kind in ["tax", "species"]:
        runs, pairs = [], []
        if run_rs and (full / f"rs.{kind}.rep1.json").exists():
            runs.append(f"rs={full / f'rs.{kind}.rep1.json'}")
            if kind == "tax":
                for s in seeds:
                    p = full / f"rs.tax.seed{s}.json"
                    if p.exists():
                        runs.append(f"rs_seed{s}={p}")
                        pairs.append(f"rs:rs_seed{s}")
        rreps = [r for r in range(1, args.reps + 1)
                 if (full / f"R.{kind}.rep{r}.csv").exists()]
        for r in rreps:
            runs.append(f"R{r}={full / f'R.{kind}.rep{r}.csv'}")
        if rreps and runs[0].startswith("rs="):
            pairs.insert(0, "rs:R1")
        pairs += [f"R1:R{r}" for r in rreps[1:]]
        if kind == "tax" and rreps:
            for s in seeds:
                p = full / f"R.tax.seed{s}.csv"
                if p.exists():
                    runs.append(f"R_seed{s}={p}")
                    pairs.append(f"R1:R_seed{s}")
        if not pairs:
            continue
        cmp_txt = out / f"compare_{kind}.txt"
        with open(cmp_txt, "w") as f:
            subprocess.run([sys.executable, COMPARE, *runs, "--pairs", ",".join(pairs),
                            "--min-boot", str(args.min_boot),
                            "--tsv", out / f"compare_{kind}.tsv"],
                           stdout=f, stderr=subprocess.STDOUT, check=False)
        print(f"\n---- {cmp_txt}")
        print(cmp_txt.read_text())

    failed = [r for r in results if r["rc"]]
    print(f"Wrote {out / 'summary.csv'}" + (f"; {len(failed)} step(s) FAILED" if failed else ""))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
