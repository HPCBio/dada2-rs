"""Shared helpers for the rrn operon scripts: truth sets from build_truth.sh,
seqtab JSON tables, and minimap2 cs-string edit classes."""
import collections
import glob
import json
import os
import re
import subprocess


def load_truth(truth_dir):
    """{pair: {allele sequence: (organism, genome copies)}} from build_truth.sh output."""
    truth = {}
    for fa in sorted(glob.glob(os.path.join(truth_dir, '*.fa'))):
        pair = os.path.basename(fa)[:-3]
        alleles, org, copies = {}, None, 0
        for line in open(fa):
            line = line.strip()
            if line.startswith('>'):
                f = line[1:].split(';')
                org = re.sub(r'(_complete_genome)?_a\d+$', '', f[0])
                copies = int(f[1].removeprefix('copies='))
            elif line:
                alleles[line] = (org, copies)
        truth[pair] = alleles
    if not truth:
        raise SystemExit(f'no <pair>.fa files in {truth_dir}')
    return truth


def load_table(path):
    """{sample: {sequence: count > 0}} from a seqtab JSON."""
    t = json.load(open(path))
    return {s: {q: n for q, n in zip(t['sequences'], t['counts'][i]) if n > 0}
            for i, s in enumerate(t['samples'])}


def pair_of(sample):
    """Primer pair from a PRJEB72454 sample name, e.g. Zymo_27F_2428R_... -> 27F-2428R."""
    f = sample.split('_')
    return f'{f[1]}-{f[2]}'


def ham1(s, t):
    return len(s) == len(t) and sum(a != b for a, b in zip(s, t)) == 1


def minimap2(refs, queries, workdir, extra=()):
    """Best hit per query, by (coverage, -NM): {query: (ref, coverage, NM, cs)}."""
    rf, qf = os.path.join(workdir, 'r.fa'), os.path.join(workdir, 'q.fa')
    for path, recs in ((rf, refs), (qf, queries)):
        with open(path, 'w') as fh:
            for k, s in recs.items():
                fh.write(f'>{k}\n{s}\n')
    out = subprocess.run(['minimap2', '-cx', 'asm20', '--cs', *extra, rf, qf],
                         capture_output=True, text=True, check=True).stdout
    best = {}
    for line in out.splitlines():
        f = line.split('\t')
        tags = {x[:2]: x[5:] for x in f[12:]}
        cov = (int(f[3]) - int(f[2])) / int(f[1])
        hit = (f[5], cov, int(tags['NM']), tags['cs'])
        if f[0] not in best or (cov, -hit[2]) > (best[f[0]][1], -best[f[0]][2]):
            best[f[0]] = hit
    return best


def edit_classes(cs, ref):
    """Edits in a minimap2 short cs string, in reference coordinates.

    Returns (Counter of classes, list of 'pos:edit' strings). Substitutions are
    'X>Y'; an indel is a homopolymer indel ('ins_hpN' / 'del_hpN', N = the
    reference run length) when its bases are one base that extends a run.
    """
    c, detail = collections.Counter(), []
    i = pos = 0
    while i < len(cs):
        op, k = cs[i], i + 1
        while k < len(cs) and cs[k] not in ':*+-':
            k += 1
        body = cs[i + 1:k].upper()
        if op == ':':
            pos += int(body)
        elif op == '*':
            c[f'{body[0]}>{body[1]}'] += 1
            detail.append(f'{pos}:{body[0]}>{body[1]}')
            pos += 1
        else:
            kind = 'ins' if op == '+' else 'del'
            base = body[0]
            # the run the indel lengthens or shortens, measured in the reference
            a = pos
            while a > 0 and ref[a - 1] == base:
                a -= 1
            e = pos
            while e < len(ref) and ref[e] == base:
                e += 1
            run = e - a
            kind += f'_hp{run}' if len(set(body)) == 1 and run > 0 else '_other'
            c[kind] += 1
            detail.append(f'{pos}:{kind}:{body}')
            if op == '-':
                pos += len(body)
        i = k
    return c, detail
