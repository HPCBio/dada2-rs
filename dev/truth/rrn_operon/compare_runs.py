#!/usr/bin/env python3
"""ASVs that one run calls and another does not, each with its likely parent (#291).

usage: compare_runs.py <A seqtab.json> <B seqtab.nochim.json> [sample-prefix]

For every sample, each ASV in B but not in A is paired with the ASV present in
both runs that shares its longest exact prefix plus suffix. A parent present only
in A is not considered: an A-only chimera can share almost all of the sequence.
Reports the differing region (parent length -> new length and its start),
whether the difference is indels only (the shorter region is a subsequence of
the longer), and the parent's reads in A and B. A parent that loses about the
new ASV's reads from A to B is the ASV that absorbed it under A.

Built to compare the default model (A) with --indel-rates (B) on PRJEB72454.
"""
import os
import sys

from truth import load_table


def ends(x, y):
    """Lengths of the shared exact prefix and (non-overlapping) suffix."""
    i = len(os.path.commonprefix([x, y]))
    j = len(os.path.commonprefix([x[::-1][:len(x) - i], y[::-1][:len(y) - i]]))
    return i, j


def subseq(short, long):
    it = iter(long)
    return all(c in it for c in short)


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    A, B = load_table(sys.argv[1]), load_table(sys.argv[2])
    prefix = sys.argv[3] if len(sys.argv) == 4 else ''
    print('sample\tnew_reads\tnew_len\tparent_len\tparent_A\tparent_B\tregion\tstart\tindel_only')
    for s in sorted(B):
        if not s.startswith(prefix) or s not in A:
            continue
        both = [p for p in B[s] if p in A[s]]
        for q in sorted(B[s], key=lambda q: -B[s][q]):
            if q in A[s] or not both:
                continue
            p = max(both, key=lambda p: sum(ends(q, p)))
            i, j = ends(q, p)
            nr, pr = q[i:len(q) - j], p[i:len(p) - j]
            lo, hi = sorted((nr, pr), key=len)
            print(f'{s}\t{B[s][q]}\t{len(q)}\t{len(p)}\t{A[s][p]}\t{B[s][p]}\t'
                  f'{len(pr)}->{len(nr)}\t{i}\t{subseq(lo, hi)}')


if __name__ == '__main__':
    main()
