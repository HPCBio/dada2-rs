#!/usr/bin/env python3
"""make_samples.py — sample table for the PRJEB42056 (#105) analysis.

Reads the SRA run table and writes one row per run with the fields the analysis
groups by. `sample` is the Qiita name without the study prefix (e.g. S5.X.Swube.F,
BLANK1.10H, Zymo.3), unique across the run.

Columns: sample, run, kind (host | mock | blank), site (feces | saliva |
forehead | hand | control), sample_type, preservation (frozen | etoh | mock | blank),
collection, volume, subject, plate, well, bases

Usage:
  make_samples.py SraRunTable.csv > samples.tsv
"""

import csv
import sys

COLS = ["sample", "run", "kind", "site", "sample_type", "preservation", "collection",
        "volume", "subject", "plate", "well", "bases"]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    rows = list(csv.DictReader(open(sys.argv[1])))
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(COLS)
    seen = set()
    for r in sorted(rows, key=lambda r: r["orig_name (exp)"]):
        name = r["orig_name (exp)"]
        if name in seen:
            sys.exit(f"duplicate sample name {name}")
        seen.add(name)
        if r["empo_2"] == "Positive":
            kind, site = "mock", "control"
        elif r["empo_1"] == "Control":
            kind, site = "blank", "control"
        else:
            kind = "host"
            site = {"UBERON:feces": "feces", "UBERON:saliva": "saliva",
                    "UBERON:skin of forehead": "forehead",
                    "UBERON:skin of hand": "hand"}[r["host_body_site"]]
        out.writerow([name, r["Run"], kind, site, r["sample_type"],
                      r["preservation_method"] or kind, r["collection_type"],
                      r["volume_ml"], r["host_subject_id"], r["sample_plate (exp)"],
                      r["well_id (exp)"], r["Bases"]])


if __name__ == "__main__":
    main()
