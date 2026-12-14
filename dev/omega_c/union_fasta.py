#!/usr/bin/env python3
"""union_fasta.py — FASTA of every ASV in the given sequence tables, for one
taxonomy assignment shared by all arms (#440). Names are s<i> in sorted order.

Usage: union_fasta.py TABLE.json [TABLE.json ...] > union.fa
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from compare_asvs import load_run  # noqa: E402

seqs = set()
for p in sys.argv[1:]:
    acc, _ = load_run(p)
    seqs.update(acc)
for i, s in enumerate(sorted(seqs)):
    print(f">s{i}\n{s}")
