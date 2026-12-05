//! Collapse ASVs that differ only by length or a shift, with no mismatches and
//! no internal indels (end gaps only).
//!
//! Mirrors R DADA2's `collapseNoMismatch` (`R/multiSample.R`) and, in flag-only
//! mode, `isShiftDenovo` / `isShiftedPair` (`R/chimeras.R`), both by Benjamin
//! Callahan. Issue #310; parity notes in `docs/commands/collapse-no-mismatch.md`.

use std::collections::HashMap;
use std::io;

use rayon::prelude::*;

use crate::evaluate::eval_pair;
use crate::misc::intstr;
use crate::nwalign::{
    AlignBuffers, VECTORIZED_MAX_LEN, VectorizedAlignScores, align_endsfree_with_buf,
    align_vectorized_with_buf,
};
use crate::sequence_table::{OrderBy, SequenceTable, order_columns};

/// R's `getDadaOpt` defaults, which `nwhamming` and `isShiftedPair` use.
const MATCH: i16 = 5;
const MISMATCH: i16 = -4;
const GAP_P: i16 = -8;

/// Which R aligner a mode reproduces: `collapseNoMismatch` calls `nwhamming`
/// with `vec = TRUE`, `isShiftedPair` calls `nwalign` with the default
/// `vec = FALSE`. Their tracebacks can break score ties differently.
#[derive(Clone, Copy)]
enum Aligner {
    Vectorized,
    Scalar,
}

/// A pair whose ends-free alignment has no mismatches and no internal indels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Shift {
    /// Aligned bases (R `C_eval_pair`'s `match`).
    pub overlap: usize,
    /// Bases the member extends past the representative on the left; negative
    /// when the representative extends past the member.
    pub left_overhang: i64,
    /// As `left_overhang`, on the right.
    pub right_overhang: i64,
    /// One sequence lies wholly within the other.
    pub subsequence: bool,
}

fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() {
        return Some(0);
    }
    hay.windows(needle.len()).position(|w| w == needle)
}

/// Longest `k` (shorter than either sequence) where the last `k` bases of one
/// equal the first `k` of the other: the longest gapless perfect overlap
/// short of containment.
fn longest_end_overlap(q: &[u8], r: &[u8]) -> usize {
    (1..q.len().min(r.len()))
        .rev()
        .find(|&k| q[q.len() - k..] == r[..k] || r[r.len() - k..] == q[..k])
        .unwrap_or(0)
}

/// Score of the gapless placement putting `q[i]` against `r[i + d]`, end gaps
/// free. It is a valid alignment, so a lower bound on the optimum.
fn diagonal_score(q: &[u8], r: &[u8], d: isize) -> i64 {
    (0..q.len() as isize)
        .filter_map(|i| {
            let j = i + d;
            (j >= 0 && (j as usize) < r.len()).then(|| q[i as usize] == r[j as usize])
        })
        .map(|eq| if eq { MATCH as i64 } else { MISMATCH as i64 })
        .sum()
}

/// Bases that must match after a candidate edit for [`walk_score`] to take it.
const RESYNC: usize = 8;
/// Longest indel [`walk_score`] looks for.
const MAX_INDEL: usize = 32;
/// Shortest pair length for which [`walk_score`] is tried: below it, the
/// full alignment is cheaper than a walk that fails.
const WALK_MIN_LEN: usize = 500;

/// Do `a[i..]` and `b[j..]` agree on their next `RESYNC` bases (fewer at an
/// end, but at least one)?
fn in_sync(a: &[u8], i: usize, b: &[u8], j: usize) -> bool {
    let n = RESYNC
        .min(a.len().saturating_sub(i))
        .min(b.len().saturating_sub(j));
    n > 0 && a[i] == b[j] && a[i..i + n] == b[j..j + n]
}

/// Score of a greedy ends-free alignment that starts with `q[i]` against
/// `r[i + d]` and follows matches, stepping over a mismatch or indel where
/// the bases after it agree again (#395). Each step is a real alignment
/// column, so the total is the score of a valid alignment: a lower bound on
/// the optimum that, unlike [`diagonal_score`], survives indels. Every gap is
/// charged as internal, which only lowers the total.
fn walk_score(q: &[u8], r: &[u8], d: isize) -> i64 {
    let (mut i, mut j) = if d >= 0 {
        (0, d as usize)
    } else {
        ((-d) as usize, 0)
    };
    let (m, x, g) = (MATCH as i64, MISMATCH as i64, GAP_P as i64);
    let mut score = 0i64;
    while i < q.len() && j < r.len() {
        if q[i] == r[j] {
            score += m;
            i += 1;
            j += 1;
            continue;
        }
        if in_sync(q, i + 1, r, j + 1) {
            score += x;
            i += 1;
            j += 1;
            continue;
        }
        let indel = (1..=MAX_INDEL).find_map(|n| {
            if in_sync(q, i, r, j + n) {
                Some((0, n))
            } else if in_sync(q, i + n, r, j) {
                Some((n, 0))
            } else {
                None
            }
        });
        match indel {
            Some((di, dj)) => {
                score += g * (di + dj) as i64;
                i += di;
                j += dj;
            }
            None => {
                score += x;
                i += 1;
                j += 1;
            }
        }
    }
    score
}

/// Does R's ends-free alignment of `q` against `r` have no mismatches and no
/// internal indels? Returns the shift if so. `min_overlap` discards shifts
/// with fewer aligned bases (`isShiftedPair`; 1 when collapsing).
///
/// Exact shortcuts skip the alignment; derivations in
/// `docs/commands/collapse-no-mismatch.md`. Containment is sufficient. A
/// qualifying alignment is a gapless perfect overlap of some `k` bases scoring
/// `MATCH * k`, so it needs `k >= min_overlap`, and it cannot be optimal when
/// some other alignment (a gapless placement or a greedy walk) already scores
/// more than `MATCH * k`.
fn shift_alignment(
    q: &[u8],
    r: &[u8],
    min_overlap: usize,
    aligner: Aligner,
    buf: &mut AlignBuffers,
) -> Option<Shift> {
    let q_shorter = q.len() <= r.len();
    let (short, long) = if q_shorter { (q, r) } else { (r, q) };
    if let Some(p) = find(long, short) {
        if short.len() < min_overlap {
            return None;
        }
        let tail = (long.len() - p - short.len()) as i64;
        let (left, right) = if q_shorter {
            (-(p as i64), -tail)
        } else {
            (p as i64, tail)
        };
        return Some(Shift {
            overlap: short.len(),
            left_overhang: left,
            right_overhang: right,
            subsequence: true,
        });
    }
    let kmax = longest_end_overlap(q, r);
    if kmax == 0 || kmax < min_overlap {
        return None;
    }
    // Placements worth scoring: both ends aligned, and wherever either
    // sequence's first SEED bases occur in the other.
    const SEED: usize = 20;
    let mut offsets = vec![0isize, r.len() as isize - q.len() as isize];
    if let Some(p) = find(r, &q[..SEED.min(q.len())]) {
        offsets.push(p as isize);
    }
    if let Some(p) = find(q, &r[..SEED.min(r.len())]) {
        offsets.push(-(p as isize));
    }
    let shift_score = MATCH as i64 * kmax as i64;
    // The walk is the stronger bound on indel-bearing pairs (#395), but costs
    // more, so every diagonal is tried first and short pairs go straight to
    // the aligner.
    if offsets
        .iter()
        .any(|&d| diagonal_score(q, r, d) > shift_score)
        || (q.len().min(r.len()) >= WALK_MIN_LEN
            && offsets.iter().any(|&d| walk_score(q, r, d) > shift_score))
    {
        return None;
    }

    aligned_shift(q, r, aligner, buf)
}

/// R's alignment of `q` against `r` and its shift, if it has no mismatches
/// and no internal indels.
fn aligned_shift(q: &[u8], r: &[u8], aligner: Aligner, buf: &mut AlignBuffers) -> Option<Shift> {
    let vectorized =
        matches!(aligner, Aligner::Vectorized) && q.len().max(r.len()) <= VECTORIZED_MAX_LEN;
    if vectorized {
        let scores = VectorizedAlignScores {
            match_score: MATCH,
            mismatch: MISMATCH,
            gap_p: GAP_P,
            begin_gap_p: 0,
            end_gap_p: 0,
            band: -1,
        };
        align_vectorized_with_buf(q, r, &scores, buf);
    } else {
        align_endsfree_with_buf(
            &intstr(q),
            &intstr(r),
            MATCH as i32,
            MISMATCH as i32,
            GAP_P as i32,
            -1,
            buf,
        );
    }
    let (al0, al1) = (&buf.al0, &buf.al1);
    let (nmatch, nmismatch, nindel) = eval_pair(al0, al1).ok()?;
    if nmismatch + nindel != 0 {
        return None;
    }
    let lead = |al: &[u8]| al.iter().take_while(|&&c| c == b'-').count() as i64;
    let trail = |al: &[u8]| al.iter().rev().take_while(|&&c| c == b'-').count() as i64;
    let overlap = nmatch as usize;
    Some(Shift {
        overlap,
        left_overhang: lead(al1) - lead(al0),
        right_overhang: trail(al1) - trail(al0),
        subsequence: overlap == q.len() || overlap == r.len(),
    })
}

/// R `collapseNoMismatch`'s prescreen: the first `n` bases of either sequence
/// occur exactly in the other. It is the only use R makes of `minOverlap`.
fn prescreen(q: &[u8], r: &[u8], n: usize) -> bool {
    find(r, &q[..n.min(q.len())]).is_some() || find(q, &r[..n.min(r.len())]).is_some()
}

/// The kept sequences indexed so that [`prescreen`]'s passes for a query are
/// found by lookup instead of a scan of every kept sequence (#392).
///
/// Positions are into the kept list, so postings are ascending by
/// construction and candidates come back in R's comparison order.
struct PrescreenIndex<'a> {
    n: usize,
    /// Every `n`-mer of each kept sequence at least `n` long, for "the
    /// query's prefix occurs in the kept sequence".
    kmers: HashMap<&'a [u8], Vec<u32>>,
    /// Each such kept sequence's `n`-base prefix, for "the kept sequence's
    /// prefix occurs in the query".
    prefixes: HashMap<&'a [u8], Vec<u32>>,
    /// Every kept sequence, for the rare cases checked directly: a kept
    /// sequence or a query shorter than `n`, whose prefix is all of it.
    kept: Vec<&'a [u8]>,
}

impl<'a> PrescreenIndex<'a> {
    fn new(n: usize) -> Self {
        PrescreenIndex {
            n,
            kmers: HashMap::new(),
            prefixes: HashMap::new(),
            kept: Vec::new(),
        }
    }

    fn push(&mut self, seq: &'a [u8]) {
        let k = self.kept.len() as u32;
        self.kept.push(seq);
        if self.n == 0 || seq.len() < self.n {
            return;
        }
        for w in seq.windows(self.n) {
            let post = self.kmers.entry(w).or_default();
            if post.last() != Some(&k) {
                post.push(k);
            }
        }
        self.prefixes.entry(&seq[..self.n]).or_default().push(k);
    }

    /// Kept positions passing [`prescreen`] against `q`, ascending.
    fn candidates(&self, q: &[u8]) -> Vec<u32> {
        let n = self.n;
        let all = 0..self.kept.len() as u32;
        if n == 0 {
            return all.collect(); // an empty prefix occurs everywhere
        }
        if q.len() < n {
            // The query's prefix is all of it; scan, as these are rare.
            return all
                .filter(|&k| prescreen(q, self.kept[k as usize], n))
                .collect();
        }
        let mut out: Vec<u32> = Vec::new();
        if let Some(post) = self.kmers.get(&q[..n]) {
            out.extend_from_slice(post);
        }
        for w in q.windows(n) {
            if let Some(post) = self.prefixes.get(w) {
                out.extend_from_slice(post);
            }
        }
        // Kept sequences shorter than `n` are in neither map.
        out.extend(all.filter(|&k| {
            let r = self.kept[k as usize];
            r.len() < n && prescreen(q, r, n)
        }));
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// One member and the representative it collapses into (or, in flag-only
/// mode, would).
pub struct ShiftRecord {
    pub member_id: String,
    pub representative_id: String,
    pub member_abundance: u64,
    pub representative_abundance: u64,
    pub member_length: usize,
    pub representative_length: usize,
    pub shift: Shift,
    /// The member's nonzero per-sample counts: the reads a collapse moves.
    pub reads_by_sample: Vec<(String, u64)>,
}

/// `table` with duplicate sequences summed into their first column, as the
/// first step of R `collapseNoMismatch`.
fn dedup(table: SequenceTable) -> SequenceTable {
    let mut first: HashMap<&str, usize> = HashMap::new();
    let mut col_of = Vec::with_capacity(table.sequences.len());
    let mut keep = Vec::new();
    for (j, s) in table.sequences.iter().enumerate() {
        let k = *first.entry(s).or_insert_with(|| {
            keep.push(j);
            keep.len() - 1
        });
        col_of.push(k);
    }
    if keep.len() == table.sequences.len() {
        return table;
    }
    let counts = table
        .counts
        .iter()
        .map(|row| {
            let mut out = vec![0u64; keep.len()];
            for (j, &c) in row.iter().enumerate() {
                out[col_of[j]] += c;
            }
            out
        })
        .collect();
    SequenceTable {
        sequences: keep.iter().map(|&j| table.sequences[j].clone()).collect(),
        sequence_ids: keep
            .iter()
            .map(|&j| table.sequence_ids[j].clone())
            .collect(),
        counts,
        samples: table.samples,
        sample_sources: table.sample_sources,
        provenance: table.provenance,
        sample_provenance: table.sample_provenance,
    }
}

fn totals(t: &SequenceTable) -> Vec<u64> {
    (0..t.sequences.len())
        .map(|j| t.counts.iter().map(|r| r[j]).sum())
        .collect()
}

/// Column indices by decreasing total; stable, as R's `sort(decreasing = TRUE)`.
fn by_abundance(tot: &[u64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..tot.len()).collect();
    order.sort_by(|&a, &b| tot[b].cmp(&tot[a]));
    order
}

fn record(t: &SequenceTable, tot: &[u64], member: usize, rep: usize, shift: Shift) -> ShiftRecord {
    ShiftRecord {
        member_id: t.sequence_ids[member].clone(),
        representative_id: t.sequence_ids[rep].clone(),
        member_abundance: tot[member],
        representative_abundance: tot[rep],
        member_length: t.sequences[member].len(),
        representative_length: t.sequences[rep].len(),
        shift,
        reads_by_sample: t
            .samples
            .iter()
            .zip(&t.counts)
            .filter(|(_, row)| row[member] > 0)
            .map(|(s, row)| (s.clone(), row[member]))
            .collect(),
    }
}

/// Collapse the table (R `collapseNoMismatch`).
///
/// Sequences are visited by decreasing abundance; each joins the first kept
/// sequence, in the order they were kept, that passes the prefix prescreen and
/// aligns with no mismatches or internal indels. Otherwise it is kept.
pub fn collapse_no_mismatch(
    table: SequenceTable,
    min_overlap: usize,
    identical_only: bool,
    order_by: OrderBy,
) -> (SequenceTable, Vec<ShiftRecord>) {
    let t = dedup(table);
    let mut records = Vec::new();
    let mut rep_of: Vec<Option<usize>> = vec![None; t.sequences.len()];
    if !identical_only {
        let tot = totals(&t);
        let seqs: Vec<&[u8]> = t.sequences.iter().map(|s| s.as_bytes()).collect();
        let mut kept: Vec<usize> = Vec::new();
        let mut index = PrescreenIndex::new(min_overlap);
        for q in by_abundance(&tot) {
            let hit = index
                .candidates(seqs[q])
                .par_iter()
                .map_init(AlignBuffers::new, |buf, &k| {
                    let r = kept[k as usize];
                    shift_alignment(seqs[q], seqs[r], 1, Aligner::Vectorized, buf).map(|s| (r, s))
                })
                .find_map_first(|x| x);
            match hit {
                Some((r, shift)) => {
                    rep_of[q] = Some(r);
                    records.push(record(&t, &tot, q, r, shift));
                }
                None => {
                    kept.push(q);
                    index.push(seqs[q]);
                }
            }
        }
    }

    let keep: Vec<usize> = (0..t.sequences.len())
        .filter(|&j| rep_of[j].is_none())
        .collect();
    let mut col = vec![usize::MAX; t.sequences.len()];
    for (k, &j) in keep.iter().enumerate() {
        col[j] = k;
    }
    let counts: Vec<Vec<u64>> = t
        .counts
        .iter()
        .map(|row| {
            let mut out = vec![0u64; keep.len()];
            for (j, &c) in row.iter().enumerate() {
                out[col[rep_of[j].unwrap_or(j)]] += c;
            }
            out
        })
        .collect();
    let id_of: HashMap<&str, &str> = t
        .sequences
        .iter()
        .zip(&t.sequence_ids)
        .map(|(s, id)| (s.as_str(), id.as_str()))
        .collect();
    let sequences: Vec<String> = keep.iter().map(|&j| t.sequences[j].clone()).collect();
    let (sequences, counts) = order_columns(sequences, counts, order_by);
    let sequence_ids = sequences
        .iter()
        .map(|s| id_of[s.as_str()].to_owned())
        .collect();
    (
        SequenceTable {
            samples: t.samples,
            sequences,
            sequence_ids,
            counts,
            sample_sources: t.sample_sources,
            provenance: t.provenance,
            sample_provenance: t.sample_provenance,
        },
        records,
    )
}

/// Flag, without merging, each sequence that is a shift of a strictly more
/// abundant one (R `isShiftDenovo`), with the most abundant such parent as
/// representative. `include_subsequences` is R's `flagSubseqs`.
pub fn flag_shifts(
    table: SequenceTable,
    min_overlap: usize,
    include_subsequences: bool,
) -> Vec<ShiftRecord> {
    let t = dedup(table);
    let tot = totals(&t);
    let order = by_abundance(&tot);
    let seqs: Vec<&[u8]> = t.sequences.iter().map(|s| s.as_bytes()).collect();
    let hits: Vec<Option<(usize, Shift)>> = order
        .par_iter()
        .map_init(AlignBuffers::new, |buf, &q| {
            order
                .iter()
                .take_while(|&&p| tot[p] > tot[q])
                .find_map(|&p| {
                    shift_alignment(seqs[q], seqs[p], min_overlap, Aligner::Scalar, buf)
                        .filter(|s| {
                            s.overlap >= min_overlap && (include_subsequences || !s.subsequence)
                        })
                        .map(|s| (p, s))
                })
        })
        .collect();
    order
        .iter()
        .zip(hits)
        .filter_map(|(&q, hit)| hit.map(|(p, s)| record(&t, &tot, q, p, s)))
        .collect()
}

/// Write records as TSV, one row per member.
pub fn write_tsv(records: &[ShiftRecord], out: &mut impl io::Write) -> io::Result<()> {
    writeln!(
        out,
        "member_id\trepresentative_id\tmember_abundance\trepresentative_abundance\t\
         member_length\trepresentative_length\toverlap\tleft_overhang\tright_overhang\t\
         subsequence\treads_by_sample"
    )?;
    for r in records {
        let reads: Vec<String> = r
            .reads_by_sample
            .iter()
            .map(|(s, n)| format!("{s}={n}"))
            .collect();
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.member_id,
            r.representative_id,
            r.member_abundance,
            r.representative_abundance,
            r.member_length,
            r.representative_length,
            r.shift.overlap,
            r.shift.left_overhang,
            r.shift.right_overhang,
            r.shift.subsequence,
            reads.join(";")
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sequence_table::HashAlgo;

    const REP: &str = "TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGT";

    fn table(seqs: &[&str], counts: &[&[u64]]) -> SequenceTable {
        SequenceTable {
            samples: (0..counts.len()).map(|i| format!("s{i}")).collect(),
            sequences: seqs.iter().map(|s| s.to_string()).collect(),
            sequence_ids: seqs.iter().map(|s| HashAlgo::Md5.digest(s)).collect(),
            counts: counts.iter().map(|r| r.to_vec()).collect(),
            sample_sources: None,
            provenance: None,
            sample_provenance: None,
        }
    }

    fn check(q: &str, r: &str, aligner: Aligner) -> Option<Shift> {
        shift_alignment(
            q.as_bytes(),
            r.as_bytes(),
            1,
            aligner,
            &mut AlignBuffers::new(),
        )
    }

    #[test]
    fn shortcuts_agree_with_the_alignment() {
        // Containment: the shortcut's answer must be what the aligner says.
        let sub = &REP[7..40];
        let s = check(sub, REP, Aligner::Vectorized).unwrap();
        assert_eq!(
            (s.overlap, s.left_overhang, s.right_overhang),
            (33, -7, -16)
        );
        let mut buf = AlignBuffers::new();
        align_endsfree_with_buf(
            &intstr(sub.as_bytes()),
            &intstr(REP.as_bytes()),
            5,
            -4,
            -8,
            -1,
            &mut buf,
        );
        assert_eq!(eval_pair(&buf.al0, &buf.al1).unwrap(), (33, 0, 0));

        // A two-sided overhang goes through the aligner.
        let shifted = format!("{}GATTACA", &REP[10..]);
        let s = check(&shifted, REP, Aligner::Vectorized).unwrap();
        assert_eq!(
            (s.left_overhang, s.right_overhang, s.subsequence),
            (-10, 7, false)
        );
        assert_eq!(check(&shifted, REP, Aligner::Scalar), Some(s));

        // One internal mismatch: no shift.
        let mut mm = REP.as_bytes()[5..].to_vec();
        mm[20] = if mm[20] == b'A' { b'C' } else { b'A' };
        assert!(check(std::str::from_utf8(&mm).unwrap(), REP, Aligner::Vectorized).is_none());
    }

    /// The shortcuts must agree with the alignment on every pair. Pairs are
    /// related the ways real ASVs are: truncations, shifts, extensions and
    /// point changes of one parent, plus unrelated sequences.
    #[test]
    fn shortcuts_never_change_the_answer() {
        use rand::{Rng, SeedableRng, rngs::SmallRng};
        let mut rng = SmallRng::seed_from_u64(310);
        let base = |rng: &mut SmallRng, n: usize| -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
        };
        let mut buf = AlignBuffers::new();
        let (mut n_shift, mut n_aligned) = (0, 0);
        for _ in 0..4000 {
            let len = rng.gen_range(30..160);
            let parent = base(&mut rng, len);
            let a = rng.gen_range(0..len / 3);
            let b = rng.gen_range(2 * len / 3..len);
            let mut child = parent[a..b].to_vec();
            let ext = rng.gen_range(1..12);
            match rng.gen_range(0..5) {
                0 => child.splice(0..0, base(&mut rng, ext)).for_each(drop),
                1 => child.extend(base(&mut rng, ext)),
                2 => {
                    let k = rng.gen_range(0..child.len());
                    child[k] =
                        b"ACGT"[(b"ACGT".iter().position(|&c| c == child[k]).unwrap() + 1) % 4];
                }
                3 => child = base(&mut rng, len),
                _ => {}
            }
            if child == parent {
                continue;
            }
            for aligner in [Aligner::Vectorized, Aligner::Scalar] {
                for min_ov in [1, 20] {
                    let fast = shift_alignment(&child, &parent, min_ov, aligner, &mut buf);
                    let slow = aligned_shift(&child, &parent, aligner, &mut buf)
                        .filter(|s| s.overlap >= min_ov);
                    assert_eq!(fast.map(|s| s.overlap), slow.map(|s| s.overlap));
                    n_shift += fast.is_some() as usize;
                    n_aligned += 1;
                }
            }
        }
        // The instrument must see both outcomes.
        assert!(
            n_shift > 1000 && n_shift < n_aligned - 1000,
            "{n_shift}/{n_aligned}"
        );
    }

    /// Score of an alignment under the collapse scoring, end gaps free.
    fn alignment_score(al0: &[u8], al1: &[u8]) -> i64 {
        let gap = |i: usize| al0[i] == b'-' || al1[i] == b'-';
        let lead = (0..al0.len()).take_while(|&i| gap(i)).count();
        let trail = (lead..al0.len()).rev().take_while(|&i| gap(i)).count();
        (lead..al0.len() - trail)
            .map(|i| match (al0[i], al1[i]) {
                (b'-', _) | (_, b'-') => GAP_P as i64,
                (a, b) if a == b => MATCH as i64,
                _ => MISMATCH as i64,
            })
            .sum()
    }

    /// Long pairs related the way full-length 16S ASVs are: a shared start,
    /// then indels (often just past the prescreen prefix) and substitutions,
    /// or a clean truncation or shift that must still collapse (#395).
    fn indel_pair(rng: &mut rand::rngs::SmallRng) -> (Vec<u8>, Vec<u8>) {
        use rand::Rng;
        let base = |rng: &mut rand::rngs::SmallRng, n: usize| -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
        };
        let len = rng.gen_range(450..700);
        let parent = base(rng, len);
        let mut child = parent.clone();
        match rng.gen_range(0..4) {
            0 => {
                // Truncate and shift only: a real shift.
                let a = rng.gen_range(0..len / 4);
                if rng.gen_bool(0.5) {
                    child = parent[a..rng.gen_range(3 * len / 4..len)].to_vec();
                } else {
                    child = parent[a..].to_vec();
                    let ext = rng.gen_range(1..10);
                    child.extend(base(rng, ext));
                }
            }
            _ => {
                for _ in 0..rng.gen_range(1..6) {
                    let at = if rng.gen_bool(0.4) {
                        rng.gen_range(18..26)
                    } else {
                        rng.gen_range(1..child.len() - 1)
                    };
                    let n = rng.gen_range(1..8);
                    let ins = base(rng, n);
                    match rng.gen_range(0..3) {
                        0 => child.splice(at..at, ins).for_each(drop),
                        1 => child
                            .drain(at..(at + n).min(child.len() - 1))
                            .for_each(drop),
                        _ => {
                            child[at] = b"ACGT"[(rng.gen_range(1..4)
                                + b"ACGT".iter().position(|&c| c == child[at]).unwrap())
                                % 4]
                        }
                    }
                }
            }
        }
        (child, parent)
    }

    /// The walk must never score above the optimum: it is only a bound if
    /// every path it takes is a real alignment. It must also be what rejects
    /// indel-bearing pairs that the diagonal bound lets through.
    #[test]
    fn walk_is_a_lower_bound_that_survives_indels() {
        use rand::SeedableRng;
        let mut rng = rand::rngs::SmallRng::seed_from_u64(395);
        let mut buf = AlignBuffers::new();
        let (mut tight, mut walk_only) = (0, 0);
        for _ in 0..1500 {
            let (q, r) = indel_pair(&mut rng);
            align_endsfree_with_buf(&intstr(&q), &intstr(&r), 5, -4, -8, -1, &mut buf);
            let best = alignment_score(&buf.al0, &buf.al1);
            let offsets = [0, r.len() as isize - q.len() as isize, 3, -3];
            let mut top = i64::MIN;
            for d in offsets {
                let w = walk_score(&q, &r, d);
                assert!(w <= best, "walk {w} > optimum {best} at d={d}");
                top = top.max(w);
            }
            tight += (top == best) as usize;
            let kmax = longest_end_overlap(&q, &r) as i64;
            let diag = diagonal_score(&q, &r, 0);
            walk_only += (walk_score(&q, &r, 0) > 5 * kmax && diag <= 5 * kmax) as usize;
        }
        // The instrument must be able to fail: the walk often reaches the
        // optimum, and it rejects pairs the diagonal bound cannot.
        assert!(tight > 750, "{tight}");
        assert!(walk_only > 500, "{walk_only}");
    }

    /// As `shortcuts_never_change_the_answer`, on long indel-bearing pairs.
    #[test]
    fn shortcuts_never_change_the_answer_with_indels() {
        use rand::SeedableRng;
        let mut rng = rand::rngs::SmallRng::seed_from_u64(3950);
        let mut buf = AlignBuffers::new();
        let (mut n_shift, mut n) = (0, 0);
        for _ in 0..800 {
            let (q, r) = indel_pair(&mut rng);
            if q == r {
                continue;
            }
            for aligner in [Aligner::Vectorized, Aligner::Scalar] {
                let fast = shift_alignment(&q, &r, 1, aligner, &mut buf);
                let slow = aligned_shift(&q, &r, aligner, &mut buf);
                assert_eq!(fast, slow);
                n_shift += fast.is_some() as usize;
                n += 1;
            }
        }
        assert!(n_shift > 200 && n_shift < n - 200, "{n_shift}/{n}");
    }

    /// The index must return exactly the kept sequences the scan passes, in
    /// kept order, whatever the lengths relative to `n` (#392).
    #[test]
    fn prescreen_index_matches_the_scan() {
        use rand::{Rng, SeedableRng, rngs::SmallRng};
        let mut rng = SmallRng::seed_from_u64(392);
        let root: Vec<u8> = (0..120).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
        // Related sequences: slices of one root (shared k-mers), some short.
        let seqs: Vec<Vec<u8>> = (0..300)
            .map(|_| {
                let a = rng.gen_range(0..100);
                let b = (a + rng.gen_range(3..60)).min(root.len());
                let mut s = root[a..b].to_vec();
                if rng.gen_bool(0.3) {
                    let k = rng.gen_range(0..s.len());
                    s[k] = b"ACGT"[rng.gen_range(0..4)];
                }
                s
            })
            .collect();
        let mut passes = 0;
        for n in [0, 1, 5, 20, 200] {
            let mut index = PrescreenIndex::new(n);
            for (i, q) in seqs.iter().enumerate() {
                let want: Vec<u32> = seqs[..i]
                    .iter()
                    .enumerate()
                    .filter(|(_, r)| prescreen(q, r, n))
                    .map(|(k, _)| k as u32)
                    .collect();
                assert_eq!(index.candidates(q), want, "n={n} query {i}");
                passes += want.len();
                index.push(q);
            }
        }
        assert!(passes > 1000, "{passes}");
    }

    #[test]
    fn collapses_into_the_most_abundant_and_sums_duplicates() {
        let trunc = &REP[..40];
        let t = table(
            &[trunc, REP, REP, "ACGTACGTACGTACGTACGTAAAA"],
            &[&[5, 10, 1, 3], &[0, 20, 2, 0]],
        );
        let (out, recs) = collapse_no_mismatch(t, 20, false, OrderBy::Abundance);
        assert_eq!(out.sequences, [REP, "ACGTACGTACGTACGTACGTAAAA"]);
        assert_eq!(out.counts, vec![vec![16, 3], vec![22, 0]]);
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].reads_by_sample, vec![("s0".to_string(), 5)]);

        let t = table(&[trunc, REP, REP], &[&[5, 10, 1]]);
        let (out, recs) = collapse_no_mismatch(t, 20, true, OrderBy::None);
        assert_eq!(out.sequences, [trunc, REP]);
        assert_eq!(out.counts, vec![vec![5, 11]]);
        assert!(recs.is_empty());
    }

    #[test]
    fn flag_only_respects_subsequences_and_min_overlap() {
        let sub = &REP[..40];
        let shifted = format!("{}GATTACA", &REP[10..]);
        let t = || table(&[REP, sub, &shifted], &[&[10, 5, 3]]);
        assert_eq!(flag_shifts(t(), 20, true).len(), 2);
        let only = flag_shifts(t(), 20, false);
        assert_eq!(only.len(), 1);
        assert_eq!(only[0].member_length, shifted.len());
        assert!(flag_shifts(t(), 100, true).is_empty());
    }
}
