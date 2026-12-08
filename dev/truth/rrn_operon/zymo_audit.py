#!/usr/bin/env python3
"""Audit Zymo rrn samples against the genome truth set (#21, #418).

usage:
  zymo_audit.py asvs <truth_dir> <seqtab.json> <seqtab.nochim.json>
  zymo_audit.py missed <truth_dir> <seqtab.json>

truth_dir is build_truth.sh output; seqtab.json is the pre-chimera table.
Only samples named Zymo_* are audited; the primer pair comes from the name.

asvs: every ASV, classed as exact, 1-sub (one substitution from an allele) or
other. Per species, the implied copy number of each exact / 1-sub ASV
(reads / (species reads / species genome copies)) next to its allele's genome
copies. Each `other` ASV is tested as a two-allele chimera (an exact prefix of
one allele plus an exact suffix of another covers it to within 2 bases) and
otherwise aligned to the nearest allele (minimap2) for its edit classes. Also
reports whether remove-bimera-denovo kept each ASV.

missed: alleles with no exact or 1-sub ASV. For each, the nearest ASV, the
edits that separate them, and the ASV's implied copy number against its own
allele's copies: an excess near the missed allele's copies means the ASV
absorbed it. INDEL-ONLY marks alleles that differ from that ASV by indels only.

Needs minimap2 on PATH.
"""
import collections
import sys
import tempfile

from truth import edit_classes, ham1, load_table, load_truth, minimap2, pair_of


def lcp(a, b):
    i, n = 0, min(len(a), len(b))
    while i < n and a[i] == b[i]:
        i += 1
    return i


def chimera_of(s, alleles):
    """(left organism, right organism, breakpoint) if s is a two-allele chimera."""
    pre = max(alleles, key=lambda t: lcp(s, t))
    suf = max(alleles, key=lambda t: lcp(s[::-1], t[::-1]))
    npre, nsuf = lcp(s, pre), lcp(s[::-1], suf[::-1])
    if pre != suf and npre + nsuf >= len(s) - 2:
        return alleles[pre][0], alleles[suf][0], npre
    return None


def match(asvs, al):
    """{ASV: allele} for exact and 1-sub ASVs."""
    m = {}
    for q in asvs:
        t = q if q in al else next((t for t in al if ham1(q, t)), None)
        if t:
            m[q] = t
    return m


def per_copy(asvs, al, m):
    """{organism: reads per genome copy} over exact / 1-sub ASVs."""
    reads, copies = collections.Counter(), collections.Counter()
    for q, t in m.items():
        reads[al[t][0]] += asvs[q]
    for org, c in al.values():
        copies[org] += c
    return {org: reads[org] / copies[org] for org in reads}


def audit_asvs(truth, pre, post):
    total = collections.Counter()
    for s in sorted(pre):
        if not s.startswith('Zymo'):
            continue
        al, asvs = truth[pair_of(s)], pre[s]
        m = match(asvs, al)
        per = per_copy(asvs, al, m)
        print(f'\n=== {s}')
        print('  implied copies of exact (and *1-sub) ASVs; gN = genome copies of the allele')
        for org in sorted(per, key=lambda o: -per[o]):
            parts = [f"{asvs[q] / per[org]:.2f}{'' if q == t else '*'}(g{al[t][1]})"
                     for q, t in sorted(m.items(), key=lambda kv: -asvs[kv[0]]) if al[t][0] == org]
            print(f'    {org:28s} {" ".join(parts)}')
        other = {}
        for q, n in sorted(asvs.items(), key=lambda kv: -kv[1]):
            kept = 'kept   ' if q in post[s] else 'removed'
            if q in m:
                if q not in post[s]:
                    print(f'  REMOVED a truth ASV ({n} reads)')
                    total['truth ASV removed'] += 1
                continue
            ch = chimera_of(q, al)
            tag = 'chimera' if ch else 'other'
            total[f'{tag} {kept.strip()}'] += 1
            total[f'{tag} {kept.strip()} reads'] += n
            if ch:
                print(f'  {n:6d} reads  {kept}  chimera {ch[0]} | {ch[1]} (break ~{ch[2]})')
            else:
                other[f'q{len(other)}'] = (q, n, kept)
        refs = {f'{org}_a{i}_g{c}': t for i, (t, (org, c)) in enumerate(al.items())}
        with tempfile.TemporaryDirectory() as d:
            hits = minimap2(refs, {k: v[0] for k, v in other.items()}, d, ['--secondary=no'])
        for k, (q, n, kept) in other.items():
            if k not in hits:
                print(f'  {n:6d} reads  {kept}  no minimap2 hit')
                continue
            ref, cov, nm, cs = hits[k]
            cls, _ = edit_classes(cs, refs[ref])
            total.update({f'edit {c}': v for c, v in cls.items()})
            print(f"  {n:6d} reads  {kept}  vs {ref} cov {cov:.2f} NM {nm}  "
                  f"{' '.join(f'{c}:{v}' for c, v in sorted(cls.items()))}")
    print('\n=== totals over Zymo samples')
    for k, v in sorted(total.items()):
        print(f'  {k}: {v}')


def audit_missed(truth, pre):
    for s in sorted(pre):
        if not s.startswith('Zymo'):
            continue
        al, asvs = truth[pair_of(s)], pre[s]
        m = match(asvs, al)
        per = per_copy(asvs, al, m)
        miss = [t for t in al if t not in set(m.values())]
        print(f'=== {s}: {len(al)} alleles, {len(miss)} without an exact/1-sub ASV')
        if not miss:
            continue
        aq = list(asvs)
        with tempfile.TemporaryDirectory() as d:
            # the ASV is the reference, so edits read as allele relative to ASV
            hits = minimap2({f'a{k}': q for k, q in enumerate(aq)},
                            {f'm{k}': t for k, t in enumerate(miss)}, d, ['-N', '50'])
        for k, t in enumerate(miss):
            org, c = al[t]
            hit = hits.get(f'm{k}')
            if not hit or hit[1] <= 0.95:
                print(f'  {org} x{c} len {len(t)}: no ASV covers 95% of it')
                continue
            q = aq[int(hit[0][1:])]
            cls, detail = edit_classes(hit[3], q)
            subs = sum(v for e, v in cls.items() if '>' in e)
            kind = 'INDEL-ONLY' if subs == 0 else ('sub-only' if subs == sum(cls.values()) else 'mixed')
            own = f'g{al[m[q]][1]}' if q in m else 'none'
            imp = asvs[q] / per[org] if org in per else float('nan')
            print(f'  {org} x{c} len {len(t)}: nearest ASV {asvs[q]} reads, implied {imp:.2f} copies '
                  f'(own allele {own}); {kind} NM {hit[2]}: {" ".join(detail[:6])}'
                  f'{" ..." if len(detail) > 6 else ""}')


def main():
    a = sys.argv[1:]
    if len(a) == 4 and a[0] == 'asvs':
        audit_asvs(load_truth(a[1]), load_table(a[2]), load_table(a[3]))
    elif len(a) == 3 and a[0] == 'missed':
        audit_missed(load_truth(a[1]), load_table(a[2]))
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
