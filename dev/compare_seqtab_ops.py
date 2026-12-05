#!/usr/bin/env python3
"""Helpers for checking merge-sequence-tables / collapse-no-mismatch against R
at scale (#310, #311). Standard library only.

  compare_seqtab_ops.py split <table.json> <outdir>
      Write a.json (even-indexed samples), b.json (odd), b_rc.json (b with every
      sequence reverse-complemented) and a_dup.json (a again, for --repeats sum).
  compare_seqtab_ops.py table <label> <rs.json> <r.json>
      Exact comparison of samples, sequences (order included) and counts.
  compare_seqtab_ops.py flags <label> <input.json> <rs.tsv> <r.json> <exclude|include>
      Compare --flag-only members with R's isShiftDenovo flags.

Prints one PASS/FAIL line per comparison; exits 1 on any FAIL.
"""

import gzip
import hashlib
import json
import sys
from pathlib import Path

COMP = str.maketrans("ACGTRYKMBVDH", "TGCAYRMKVBHD")


def load(path):
    p = Path(path)
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt") as fh:
        return json.load(fh)


def save(obj, path):
    Path(path).write_text(json.dumps(obj))


def subtable(t, rows, rc=False):
    keep = [j for j in range(len(t["sequences"])) if any(t["counts"][i][j] for i in rows)]
    seqs = [t["sequences"][j] for j in keep]
    if rc:
        seqs = [s.translate(COMP)[::-1] for s in seqs]
    return {
        "dada2_rs_command": "make-sequence-table",
        "dada2_rs_version": "split",
        "samples": [t["samples"][i] for i in rows],
        "sequences": seqs,
        "sequence_ids": [hashlib.md5(s.encode()).hexdigest() for s in seqs],
        "counts": [[t["counts"][i][j] for j in keep] for i in rows],
    }


def split(table, outdir):
    t = load(table)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    n = len(t["samples"])
    a, b = list(range(0, n, 2)), list(range(1, n, 2))
    save(subtable(t, a), out / "a.json")
    save(subtable(t, b), out / "b.json")
    save(subtable(t, b, rc=True), out / "b_rc.json")
    save(subtable(t, a), out / "a_dup.json")
    print(f"split {table}: a={len(a)} b={len(b)} samples")
    return True


def table(label, rs_path, r_path):
    rs, r = load(rs_path), load(r_path)
    checks = {
        "samples": rs["samples"] == r["samples"],
        "sequences": rs["sequences"] == r["sequences"],
        "counts": rs["counts"] == r["counts"],
    }
    ok = all(checks.values())
    detail = ", ".join(k for k, v in checks.items() if not v) or "identical"
    if not checks["sequences"] and set(rs["sequences"]) == set(r["sequences"]):
        detail += " (same set, different order)"
    print(
        f"{'PASS' if ok else 'FAIL'} {label}: {len(rs['samples'])} x {len(rs['sequences'])} "
        f"(R {len(r['samples'])} x {len(r['sequences'])}; R {r.get('seconds', 0):.1f} s): {detail}"
    )
    return ok


def flags(label, input_path, rs_tsv, r_path, key):
    t = load(input_path)
    seq_of = dict(zip(t["sequence_ids"], t["sequences"]))
    with open(rs_tsv) as fh:
        next(fh)
        rs = {seq_of[line.split("\t", 1)[0]] for line in fh}
    r_json = load(r_path)
    r = set(r_json[key])
    ok = rs == r
    print(
        f"{'PASS' if ok else 'FAIL'} {label}: rs {len(rs)} flagged, R {len(r)} "
        f"(R {r_json.get('seconds', 0):.1f} s); only rs {len(rs - r)}, only R {len(r - rs)}"
    )
    return ok


def main(argv):
    cmd, rest = argv[1], argv[2:]
    fn = {"split": split, "table": table, "flags": flags}[cmd]
    return 0 if fn(*rest) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
