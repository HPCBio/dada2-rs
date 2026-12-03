#!/usr/bin/env python3
"""Tests for the per-sample concordance code in compare_asvs.py and
compare_pseudo_vs_r.py (issue #383).

Run: python3 -m unittest dev/test_compare_concordance.py
"""

import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_asvs as ca  # noqa: E402

A, B, C = "ACGT", "ACGA", "TTTT"


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return path


def seqtab(path, samples, seqs, counts):
    return write(path, json.dumps({
        "dada2_rs_command": "remove-bimera-denovo",
        "samples": samples, "sequences": seqs, "counts": counts,
    }))


class NormalizeSample(unittest.TestCase):
    def test_strips_sequence_extensions(self):
        for ext in (".fastq", ".fq", ".fasta", ".fas", ".fa",
                    ".fastq.gz", ".fq.gz", ".fasta.gz", ".fas.gz", ".fa.gz"):
            self.assertEqual(ca.normalize_sample("F3D0_F_filt" + ext), "F3D0_F_filt")

    def test_leaves_other_names_alone(self):
        for name in ("F3D0_F_filt", "s1.json", "s1.fastq.bz2", "fastq"):
            self.assertEqual(ca.normalize_sample(name), name)


class CellAgreement(unittest.TestCase):
    def test_hand_checked_example(self):
        # Union of nonzero cells: (s1,A) (s1,B) (s2,A) (s2,C) = 4 cells.
        # Equal: (s1,A)=10/10 and (s2,A)=5/5 -> 2 of 4.
        # |diff|: (s1,B) 3, (s2,C) 2 -> 5; totals 18 + 17 = 35.
        a = {ca.key_of("s1", A): 10, ca.key_of("s1", B): 3, ca.key_of("s2", A): 5}
        b = {ca.key_of("s1", A): 10, ca.key_of("s2", A): 5, ca.key_of("s2", C): 2}
        x = ca.cell_agreement(a, b)
        self.assertEqual(x["cells"], 4)
        self.assertAlmostEqual(x["cells_identical"], 0.5)
        self.assertEqual((x["reads_a"], x["reads_b"]), (18, 17))
        self.assertAlmostEqual(x["reads_placed_differently"], 5 / 35)

    def test_identical_and_disjoint(self):
        a = {ca.key_of("s1", A): 4}
        self.assertEqual(ca.cell_agreement(a, dict(a))["cells_identical"], 1.0)
        self.assertEqual(ca.cell_agreement(a, dict(a))["reads_placed_differently"], 0.0)
        b = {ca.key_of("s1", B): 4}
        self.assertEqual(ca.cell_agreement(a, b)["cells_identical"], 0.0)
        self.assertEqual(ca.cell_agreement(a, b)["reads_placed_differently"], 1.0)


class Loaders(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_r_table_matches_seqtab(self):
        r = write(os.path.join(self.d, "r.csv"),
                  "sequence,sample,count\n"
                  f"{A.lower()},s1.fastq.gz,10\n{B},s1.fastq.gz,3\n{A},s2.fastq.gz,5\n")
        j = seqtab(os.path.join(self.d, "rs.json"), ["s1", "s2"], [A, B],
                   [[10, 3], [5, 0]])
        sr, sj = set(), set()
        rm, kind = ca.load_run(r, True, sr)
        jm, _ = ca.load_run(j, True, sj)
        self.assertEqual(kind, "r-table")
        self.assertEqual(sr, {"s1", "s2"})
        self.assertEqual(ca.counts_of(rm), ca.counts_of(jm))
        pooled, _ = ca.load_run(r)
        self.assertEqual(ca.counts_of(pooled), {A: 15, B: 3})

    def test_sample_check(self):
        a = {ca.key_of("s1", A): 1, ca.key_of("s2", A): 1}
        # An empty sample declared only on one side is fine (R's CSV cannot
        # declare it).
        ca.check_same_samples("R", a, {"s1", "s2"}, "rs", a, {"s1", "s2", "s3"})
        # A sample with reads that the other side does not declare is an error.
        with redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as cm:
            ca.check_same_samples("R", a, {"s1", "s2"}, "rs",
                                  {ca.key_of("s1.x", A): 1}, {"s1.x"})
        self.assertEqual(cm.exception.code, 2)
        self.assertIn("sample names differ", err.getvalue())


class CommandLine(unittest.TestCase):
    """End to end through both scripts."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.r = write(os.path.join(d, "r.csv"),
                       "sequence,sample,count\n"
                       f"{A},s1.fastq.gz,10\n{B},s1.fastq.gz,3\n{A},s2.fastq.gz,5\n")
        self.dft = seqtab(os.path.join(d, "dft.json"), ["s1", "s2"], [A, C],
                          [[10, 0], [5, 2]])
        self.rst = seqtab(os.path.join(d, "rst.json"), ["s1", "s2"], [A, B],
                          [[10, 3], [5, 0]])
        self.bad = seqtab(os.path.join(d, "bad.json"), ["x1", "x2"], [A, B],
                          [[10, 3], [5, 0]])

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, name, *args):
        return subprocess.run([sys.executable, os.path.join(HERE, name), *args],
                              capture_output=True, text=True)

    def test_compare_asvs_per_sample(self):
        p = self.run_script("compare_asvs.py", "--per-sample", "--no-hamming",
                            f"--baseline=R={self.r}", f"--compare=rs={self.rst}")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("cells identical 100.0000% of 3", p.stdout)
        self.assertNotIn("WARNING", p.stderr)

    def test_compare_asvs_sample_mismatch_exits_2(self):
        p = self.run_script("compare_asvs.py", "--per-sample", "--no-hamming",
                            f"--baseline=R={self.r}", f"--compare=rs={self.bad}")
        self.assertEqual(p.returncode, 2)

    def test_pseudo_vs_r(self):
        base = ["--r-table", self.r, "--default", self.dft, "--reest", self.rst]
        plain = self.run_script("compare_pseudo_vs_r.py", *base)
        per = self.run_script("compare_pseudo_vs_r.py", *base, "--per-sample")
        self.assertEqual(plain.returncode, 0, plain.stderr)
        self.assertEqual(per.returncode, 0, per.stderr)
        self.assertNotIn("per (sample, sequence)", plain.stdout)
        # R vs default: 2 of 4 cells equal, |diff| 5 over 18 + 17 reads.
        self.assertIn("R vs default                     cells identical 50.0000%",
                      per.stdout)
        self.assertIn(f"{5 / 35:.4%}", per.stdout)
        self.assertIn("R vs reest                       cells identical 100.0000%",
                      per.stdout)
        # The ASV-set lines are the same with and without --per-sample.
        self.assertTrue(per.stdout.startswith(plain.stdout.split("\n  CHECK BEFORE")[0]))


if __name__ == "__main__":
    unittest.main()
