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

/// Does R's ends-free alignment of `q` against `r` have no mismatches and no
/// internal indels? Returns the shift if so.
///
/// Two exact shortcuts skip the alignment. Containment is sufficient: an
/// alignment scoring `MATCH * shorter length` is the maximum possible, and
/// any alignment reaching it matches every base of the shorter sequence with
/// no penalty. A gapless perfect overlap at some offset is necessary, so
/// without one the pair cannot qualify.
fn shift_alignment(q: &[u8], r: &[u8], aligner: Aligner, buf: &mut AlignBuffers) -> Option<Shift> {
    let q_shorter = q.len() <= r.len();
    let (short, long) = if q_shorter { (q, r) } else { (r, q) };
    if let Some(p) = find(long, short) {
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
    let perfect_overlap =
        (1..short.len()).any(|k| q[q.len() - k..] == r[..k] || r[r.len() - k..] == q[..k]);
    if !perfect_overlap {
        return None;
    }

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
        for q in by_abundance(&tot) {
            let hit = kept
                .par_iter()
                .map_init(AlignBuffers::new, |buf, &r| {
                    if !prescreen(seqs[q], seqs[r], min_overlap) {
                        return None;
                    }
                    shift_alignment(seqs[q], seqs[r], Aligner::Vectorized, buf).map(|s| (r, s))
                })
                .find_map_first(|x| x);
            match hit {
                Some((r, shift)) => {
                    rep_of[q] = Some(r);
                    records.push(record(&t, &tot, q, r, shift));
                }
                None => kept.push(q),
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
                    shift_alignment(seqs[q], seqs[p], Aligner::Scalar, buf)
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
        }
    }

    fn check(q: &str, r: &str, aligner: Aligner) -> Option<Shift> {
        shift_alignment(
            q.as_bytes(),
            r.as_bytes(),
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
