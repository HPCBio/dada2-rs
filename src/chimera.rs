//! Chimera / bimera detection.
//!
//! Ports `chimera.cpp`, excluding Rcpp wrappers and RcppParallel.
//! Parallel processing uses Rayon.
//!
//! A *bimera* is a sequence that can be explained as a chimeric join of two
//! more-abundant "parent" sequences: the left portion of the query matches one
//! parent and the right portion matches another.

use rayon::prelude::*;

use crate::nwalign::{
    AlignBackend, AlignBuffers, EndModel, VectorizedAlignScores, align_vectorized_with_buf,
};
use crate::wfa::{align_wfa_endsfree_with_buf, wfa_cost_cap};

/// Align `sq` against `par` (ends-free) into `buf`, dispatching on `backend`.
/// `Nw` uses the vectorized NW; `Wfa2` the experimental WFA backend. WFA takes
/// `i32` scores, so the `i16` `VectorizedAlignScores` are widened.
#[inline]
fn bimera_align(
    sq: &[u8],
    par: &[u8],
    scores: &VectorizedAlignScores,
    backend: AlignBackend,
    max_steps: i32,
    buf: &mut AlignBuffers,
) {
    match backend {
        AlignBackend::Nw => align_vectorized_with_buf(sq, par, scores, buf),
        AlignBackend::Wfa2 => align_wfa_endsfree_with_buf(
            sq,
            par,
            scores.match_score as i32,
            scores.mismatch as i32,
            scores.gap_p as i32,
            // Chimera detection keeps R's linear, ends-free model (#289, #309).
            0,
            scores.band,
            EndModel::EndsFree,
            max_steps,
            buf,
        ),
    }
}

// ---------------------------------------------------------------------------
// Private alignment helpers
// ---------------------------------------------------------------------------

/// Hamming distance between two aligned sequences, ignoring leading and
/// trailing end-gaps.
///
/// End-gaps are positions where either strand is entirely gap-only up to the
/// first non-gap position (left) or after the last non-gap position (right).
/// Equivalent to C++ `get_ham_endsfree`.
fn get_ham_endsfree(s0: &[u8], s1: &[u8]) -> usize {
    let len = s0.len();

    // Find start of internal region.
    let mut i = 0usize;
    let mut gap0 = true;
    let mut gap1 = true;
    while (gap0 || gap1) && i < len {
        gap0 = gap0 && s0[i] == b'-';
        gap1 = gap1 && s1[i] == b'-';
        if gap0 || gap1 {
            i += 1;
        }
    }

    // Find end of internal region.
    let mut j = len as isize - 1;
    gap0 = true;
    gap1 = true;
    while (gap0 || gap1) && j >= i as isize {
        gap0 = gap0 && s0[j as usize] == b'-';
        gap1 = gap1 && s1[j as usize] == b'-';
        if gap0 || gap1 {
            j -= 1;
        }
    }

    if j < i as isize {
        return 0;
    }

    (i..=j as usize).filter(|&p| s0[p] != s1[p]).count()
}

/// Compute left and right overlap lengths between query `al[0]` and parent
/// `al[1]` in a pairwise alignment.
///
/// Returns `(left, right, left_oo, right_oo)`:
/// - `left`:     exact matches from the left before the first mismatch.
/// - `right`:    exact matches from the right before the first mismatch.
/// - `left_oo`:  `left` extended by one mismatch (one-off).
/// - `right_oo`: `right` extended by one mismatch (one-off).
///
/// `left_oo` / `right_oo` are `0` when `allow_one_off` is false.
/// Equivalent to C++ `get_lr`.
fn get_lr(
    s0: &[u8],
    s1: &[u8],
    allow_one_off: bool,
    max_shift: usize,
) -> (usize, usize, usize, usize) {
    let len = s0.len();

    // ---- Left overlap ----
    let mut pos = 0usize;
    // Skip leading gaps in query.
    while pos < len && s0[pos] == b'-' {
        pos += 1;
    }
    // Credit ends-free parent gaps up to max_shift.
    let mut left = 0usize;
    while pos < len && s1[pos] == b'-' && left < max_shift {
        pos += 1;
        left += 1;
    }
    // Count matching positions.
    while pos < len && s0[pos] == s1[pos] {
        pos += 1;
        left += 1;
    }

    let left_oo = if allow_one_off {
        // Step one past the mismatch and count further matches.
        let mut loo = left;
        pos += 1; // step over mismatch
        if pos < len && s0[pos] != b'-' {
            loo += 1; // credit the mismatch position itself if not a gap
        }
        while pos < len && s0[pos] == s1[pos] {
            pos += 1;
            loo += 1;
        }
        loo
    } else {
        0
    };

    // ---- Right overlap ----
    let mut pos = len as isize - 1;
    // Skip trailing gaps in query.
    while pos >= 0 && s0[pos as usize] == b'-' {
        pos -= 1;
    }
    // Credit ends-free parent gaps up to max_shift.
    let mut right = 0usize;
    while pos >= 0 && s1[pos as usize] == b'-' && right < max_shift {
        pos -= 1;
        right += 1;
    }
    // Count matching positions.
    while pos >= 0 && s0[pos as usize] == s1[pos as usize] {
        pos -= 1;
        right += 1;
    }

    let right_oo = if allow_one_off {
        let mut roo = right;
        pos -= 1; // step over mismatch
        if pos >= 0 && s0[pos as usize] != b'-' {
            roo += 1;
        }
        while pos >= 0 && s0[pos as usize] == s1[pos as usize] {
            pos -= 1;
            roo += 1;
        }
        roo
    } else {
        0
    };

    (left, right, left_oo, right_oo)
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Alignment and one-off parameters shared by bimera detection functions.
#[derive(Clone, Copy, Debug)]
pub struct BimeraAlignParams {
    pub allow_one_off: bool,
    pub min_one_off_par_dist: usize,
    pub match_score: i16,
    pub mismatch: i16,
    pub gap_p: i16,
    pub max_shift: i32,
    /// Pairwise-alignment backend (issue #49). `Nw` uses the vectorized NW;
    /// `Wfa2` routes through the experimental WFA backend.
    pub backend: AlignBackend,
    /// WFA edit-budget cap (issue #51), in edit operations; `0` = unbounded.
    /// Only meaningful for the `Wfa2` backend. See [`AlignParams::wfa_max_edits`].
    pub wfa_max_edits: i32,
}

/// Determine whether `sq` is a bimera of any pair from `parents`.
///
/// A sequence is a bimera when the left portion of `sq` exactly matches one
/// parent and the right portion exactly matches another, with the two portions
/// together covering the entire length of `sq`.
///
/// `allow_one_off`:        also accept junctions with a single mismatch.
/// `min_one_off_par_dist`: a parent is only considered for one-off detection
///                         if it has at least this many mismatches with `sq`
///                         (prevents self-folding being flagged as chimeric).
///
/// Alignment uses the vectorized banded NW (`end_gap_p = 0`, ends-free).
/// Equivalent to C++ `C_is_bimera`.
#[allow(dead_code)]
pub fn is_bimera(sq: &[u8], parents: &[&[u8]], params: &BimeraAlignParams) -> bool {
    let mut buf = AlignBuffers::new();
    is_bimera_with_buf(sq, parents, params, &mut buf)
}

/// Buffer-reusing variant of [`is_bimera`]. See [`AlignBuffers`].
pub fn is_bimera_with_buf(
    sq: &[u8],
    parents: &[&[u8]],
    params: &BimeraAlignParams,
    buf: &mut AlignBuffers,
) -> bool {
    is_bimera_impl(sq, parents, params, buf, true)
}

/// [`is_bimera_with_buf`] with the bound pruning switchable, so tests can check
/// it against the exhaustive scan.
fn is_bimera_impl(
    sq: &[u8],
    parents: &[&[u8]],
    params: &BimeraAlignParams,
    buf: &mut AlignBuffers,
    allow_prune: bool,
) -> bool {
    let BimeraAlignParams {
        allow_one_off,
        min_one_off_par_dist,
        match_score,
        mismatch,
        gap_p,
        max_shift,
        backend,
        wfa_max_edits,
    } = *params;
    let align_scores = VectorizedAlignScores {
        match_score,
        mismatch,
        gap_p,
        begin_gap_p: 0,
        end_gap_p: 0,
        band: max_shift,
    };
    let max_steps = wfa_cost_cap(wfa_max_edits, gap_p as i32);
    let sqlen = sq.len();

    if allow_prune && prune_is_exact(params) {
        let mut pending: Vec<(usize, LrBound)> = parents
            .iter()
            .enumerate()
            .map(|(k, par)| {
                (
                    k,
                    lr_upper_bound(sq, par, max_shift as usize, allow_one_off),
                )
            })
            .collect();
        return lr_call_pruned(
            sqlen,
            allow_one_off,
            [0; 6],
            &mut pending,
            &mut Vec::new(),
            |k| {
                bimera_align(sq, parents[k], &align_scores, backend, max_steps, buf);
                let (al0, al1) = buf.alignment();
                let (left, right, left_oo, right_oo) =
                    get_lr(al0, al1, allow_one_off, max_shift as usize);
                // Identity / pure-shift / internal-indel parents count as nothing.
                if left + right >= sqlen {
                    (0, 0, 0, 0, false)
                } else {
                    let allowed =
                        allow_one_off && get_ham_endsfree(al0, al1) >= min_one_off_par_dist;
                    (left, right, left_oo, right_oo, allowed)
                }
            },
        );
    }

    let mut max_left = 0usize;
    let mut max_right = 0usize;
    let mut oo_max_left = 0usize;
    let mut oo_max_right = 0usize;
    let mut oo_max_left_oo = 0usize;
    let mut oo_max_right_oo = 0usize;

    for &par in parents {
        bimera_align(sq, par, &align_scores, backend, max_steps, buf);
        let (al0, al1) = buf.alignment();
        let (left, right, left_oo, right_oo) = get_lr(al0, al1, allow_one_off, max_shift as usize);

        // Skip identity / pure-shift / internal-indel parents.
        if left + right >= sqlen {
            continue;
        }

        if left > max_left {
            max_left = left;
        }
        if right > max_right {
            max_right = right;
        }

        if allow_one_off && get_ham_endsfree(al0, al1) >= min_one_off_par_dist {
            if left > oo_max_left {
                oo_max_left = left;
            }
            if right > oo_max_right {
                oo_max_right = right;
            }
            if left_oo > oo_max_left_oo {
                oo_max_left_oo = left_oo;
            }
            if right_oo > oo_max_right_oo {
                oo_max_right_oo = right_oo;
            }
        }

        if max_left + max_right >= sqlen {
            return true;
        }
        if allow_one_off
            && (oo_max_left + oo_max_right_oo >= sqlen || oo_max_left_oo + oo_max_right >= sqlen)
        {
            return true;
        }
    }
    false
}

/// Per-sequence bimera result (one entry per column of the count matrix).
pub struct BimeraFlags {
    /// Number of samples in which a bimeric model was found for this sequence.
    pub nflag: u32,
    /// Number of samples in which this sequence was present (abundance > 0).
    pub nsam: u32,
}

/// Detect bimeras across a multi-sample count table.
///
/// `mat` is a flat column-major count matrix of shape `nrow × ncol`:
/// `mat[i + j * nrow]` is the abundance of sequence `j` in sample `i`.
/// `seqs[j]` is the ASCII sequence for column `j`.
///
/// For each sequence `j`, a potential parent `k` in sample `i` is any
/// sequence where `mat[i + k*nrow] > min_fold * mat[i + j*nrow]` and
/// `mat[i + k*nrow] >= min_abund`.
///
/// Alignments between each (query, parent) pair are cached across samples to
/// avoid redundant computation. Under the strict model, parents whose
/// alignment-free bounds ([`lr_upper_bound`]) cannot change a sample's flag
/// are not aligned (#375); the flags are R's.
///
/// Runs in parallel over sequences (columns) using Rayon.
/// Equivalent to C++ `C_table_bimera2`.
pub fn table_bimera2(
    mat: &[u32],
    nrow: usize,
    ncol: usize,
    seqs: &[&[u8]],
    min_fold: f64,
    min_abund: u32,
    params: &BimeraAlignParams,
) -> Vec<BimeraFlags> {
    table_bimera2_impl(mat, nrow, ncol, seqs, min_fold, min_abund, params, true)
}

/// Cached per-(query, parent) result: `(left, right, left_oo, right_oo, allowed)`.
type LrEntry = (usize, usize, usize, usize, bool);

/// [`table_bimera2`] with the bound pruning of [`lr_upper_bound`] switchable,
/// so tests can check the pruned scan against R's exhaustive one.
#[allow(clippy::too_many_arguments)]
fn table_bimera2_impl(
    mat: &[u32],
    nrow: usize,
    ncol: usize,
    seqs: &[&[u8]],
    min_fold: f64,
    min_abund: u32,
    params: &BimeraAlignParams,
    allow_prune: bool,
) -> Vec<BimeraFlags> {
    let BimeraAlignParams {
        allow_one_off,
        min_one_off_par_dist,
        match_score,
        mismatch,
        gap_p,
        max_shift,
        backend,
        wfa_max_edits,
    } = *params;
    let align_scores = VectorizedAlignScores {
        match_score,
        mismatch,
        gap_p,
        begin_gap_p: 0,
        end_gap_p: 0,
        band: max_shift,
    };
    let max_steps = wfa_cost_cap(wfa_max_edits, gap_p as i32);
    assert_eq!(mat.len(), nrow * ncol, "mat length must be nrow * ncol");
    assert_eq!(seqs.len(), ncol, "seqs length must equal ncol");
    let prune = allow_prune && prune_is_exact(params);

    // Exact (left, right, ...) for (j, k), from the alignment.
    let exact = |j: usize, k: usize, buf: &mut AlignBuffers| -> LrEntry {
        bimera_align(seqs[j], seqs[k], &align_scores, backend, max_steps, buf);
        let (al0, al1) = buf.alignment();
        let (left, right, left_oo, right_oo) = get_lr(al0, al1, allow_one_off, max_shift as usize);
        let allowed = allow_one_off && get_ham_endsfree(al0, al1) >= min_one_off_par_dist;
        // Invalidate identity/pure-shift/internal-indel parents.
        if left + right < seqs[j].len() {
            (left, right, left_oo, right_oo, allowed)
        } else {
            (0, 0, 0, 0, allowed)
        }
    };

    (0..ncol)
        .into_par_iter()
        .map_init(AlignBuffers::new, |buf, j| {
            let sqlen = seqs[j].len();
            let mut nsam = 0u32;
            let mut nflag = 0u32;

            // Alignment results and bounds per parent k, filled on first use.
            let mut cache: Vec<Option<LrEntry>> = vec![None; ncol];
            let mut bounds: Vec<Option<LrBound>> =
                if prune { vec![None; ncol] } else { Vec::new() };
            let mut pending: Vec<(usize, LrBound)> = Vec::new();
            let mut suffix_max: Vec<LrBound> = Vec::new();

            for i in 0..nrow {
                let j_abund = mat[i + j * nrow];
                if j_abund == 0 {
                    continue;
                }
                nsam += 1;
                let is_parent = |k: usize| {
                    let k_abund = mat[i + k * nrow];
                    k_abund as f64 > min_fold * j_abund as f64 && k_abund >= min_abund
                };

                if prune {
                    // Cached parents count at once; the rest go to the pruned scan.
                    let mut maxima: LrMaxima = [0; 6];
                    pending.clear();
                    for k in (0..ncol).filter(|&k| is_parent(k)) {
                        if let Some(e) = cache[k] {
                            add_lr(&mut maxima, e, allow_one_off);
                        } else {
                            let b = *bounds[k].get_or_insert_with(|| {
                                lr_upper_bound(seqs[j], seqs[k], max_shift as usize, allow_one_off)
                            });
                            pending.push((k, b));
                        }
                    }
                    let flagged = lr_call_pruned(
                        sqlen,
                        allow_one_off,
                        maxima,
                        &mut pending,
                        &mut suffix_max,
                        |k| *cache[k].get_or_insert_with(|| exact(j, k, buf)),
                    );
                    if flagged {
                        nflag += 1;
                    }
                    continue;
                }

                let mut max_left = 0usize;
                let mut max_right = 0usize;
                let mut oo_max_left = 0usize;
                let mut oo_max_right = 0usize;
                let mut oo_max_left_oo = 0usize;
                let mut oo_max_right_oo = 0usize;

                for k in (0..ncol).filter(|&k| is_parent(k)) {
                    let (l, r, loo, roo, allowed) =
                        *cache[k].get_or_insert_with(|| exact(j, k, buf));
                    if l > max_left {
                        max_left = l;
                    }
                    if r > max_right {
                        max_right = r;
                    }
                    if allow_one_off && allowed {
                        if l > oo_max_left {
                            oo_max_left = l;
                        }
                        if r > oo_max_right {
                            oo_max_right = r;
                        }
                        if loo > oo_max_left_oo {
                            oo_max_left_oo = loo;
                        }
                        if roo > oo_max_right_oo {
                            oo_max_right_oo = roo;
                        }
                    }
                } // for k

                if max_left + max_right >= sqlen
                    || (allow_one_off
                        && (oo_max_left + oo_max_right_oo >= sqlen
                            || oo_max_left_oo + oo_max_right >= sqlen))
                {
                    nflag += 1;
                }
            } // for i

            BimeraFlags { nflag, nsam }
        })
        .collect()
}

/// Upper bounds on one parent's [`get_lr`] values:
/// `[left, right, left_oo, right_oo]` (the one-off pair is `0` when unused).
type LrBound = [usize; 4];

/// Running maxima over a sample's parents: `[left, right]` over every parent,
/// then `[left, right, left_oo, right_oo]` over the one-off-allowed ones.
type LrMaxima = [usize; 6];

/// Fold one parent's exact [`LrEntry`] into the maxima.
#[inline]
fn add_lr(m: &mut LrMaxima, e: LrEntry, one_off: bool) {
    let (l, r, loo, roo, allowed) = e;
    m[0] = m[0].max(l);
    m[1] = m[1].max(r);
    if one_off && allowed {
        m[2] = m[2].max(l);
        m[3] = m[3].max(r);
        m[4] = m[4].max(loo);
        m[5] = m[5].max(roo);
    }
}

/// The bimera call from the maxima, as R's `C_is_bimera` decides it.
#[inline]
fn lr_call(m: &LrMaxima, sqlen: usize, one_off: bool) -> bool {
    m[0] + m[1] >= sqlen || (one_off && (m[2] + m[5] >= sqlen || m[4] + m[3] >= sqlen))
}

/// The maxima if the parents behind `b` reached their bounds and were all
/// one-off-allowed: what the call could still become.
#[inline]
fn capped(m: &LrMaxima, b: &LrBound) -> LrMaxima {
    [
        m[0].max(b[0]),
        m[1].max(b[1]),
        m[2].max(b[0]),
        m[3].max(b[1]),
        m[4].max(b[2]),
        m[5].max(b[3]),
    ]
}

/// The bimera call for one query in one sample, aligning as few parents as
/// possible (#375).
///
/// `maxima` holds what is already known exactly; `pending` holds
/// `(id, bounds)` for the remaining parents, and `exact` aligns one. The call
/// only ever turns on as maxima grow, so the scan stops once it holds or once
/// even the remaining bounds (any parent may turn out one-off-allowed) cannot
/// make it hold, and skips a parent whose bounds cannot raise any maximum.
fn lr_call_pruned(
    sqlen: usize,
    one_off: bool,
    mut maxima: LrMaxima,
    pending: &mut [(usize, LrBound)],
    suffix_max: &mut Vec<LrBound>,
    mut exact: impl FnMut(usize) -> LrEntry,
) -> bool {
    // Settle the call before sorting when the bounds already decide it: most
    // non-chimeric queries end here without aligning anything.
    if lr_call(&maxima, sqlen, one_off) {
        return true;
    }
    let all = pending.iter().fold([0; 4], |a: LrBound, (_, b)| {
        std::array::from_fn(|x| a[x].max(b[x]))
    });
    if !lr_call(&capped(&maxima, &all), sqlen, one_off) {
        return false;
    }
    // Highest strict bound first; the id breaks ties deterministically.
    pending.sort_unstable_by(|a, b| {
        (b.1[0] + b.1[1])
            .cmp(&(a.1[0] + a.1[1]))
            .then(a.0.cmp(&b.0))
    });
    suffix_max.clear();
    suffix_max.resize(pending.len() + 1, [0; 4]);
    for idx in (0..pending.len()).rev() {
        let (b, next) = (pending[idx].1, suffix_max[idx + 1]);
        suffix_max[idx] = std::array::from_fn(|x| b[x].max(next[x]));
    }
    for (idx, &(k, b)) in pending.iter().enumerate() {
        if lr_call(&maxima, sqlen, one_off) {
            return true;
        }
        let m = maxima;
        if !lr_call(&capped(&m, &suffix_max[idx]), sqlen, one_off) {
            return false; // no remaining parent can complete a bimera
        }
        let raises = b[0] > m[0]
            || b[1] > m[1]
            || (one_off && (b[0] > m[2] || b[1] > m[3] || b[2] > m[4] || b[3] > m[5]));
        if raises {
            add_lr(&mut maxima, exact(k), one_off);
        }
    }
    lr_call(&maxima, sqlen, one_off)
}

/// Whether [`lr_upper_bound`] is a valid bound for these parameters (#375).
///
/// It covers the banded NW backend, and relies on a diagonal step always
/// scoring above a gap (see [`lr_upper_bound`]).
fn prune_is_exact(p: &BimeraAlignParams) -> bool {
    p.backend == AlignBackend::Nw && p.max_shift >= 0 && p.match_score.min(p.mismatch) > p.gap_p
}

/// Length of the common run `a[i..]` vs `b[j..]`.
#[inline]
fn run_fwd(a: &[u8], i: usize, b: &[u8], j: usize) -> usize {
    if i >= a.len() || j >= b.len() {
        return 0;
    }
    a[i..]
        .iter()
        .zip(&b[j..])
        .take_while(|(x, y)| x == y)
        .count()
}

/// Length of the common run ending at `a[..i]` vs `b[..j]`.
#[inline]
fn run_back(a: &[u8], i: usize, b: &[u8], j: usize) -> usize {
    a[..i]
        .iter()
        .rev()
        .zip(b[..j].iter().rev())
        .take_while(|(x, y)| x == y)
        .count()
}

/// Upper bounds on what [`get_lr`] returns for the ends-free banded alignment
/// of `sq` against `par`, without aligning (#375). See [`LrBound`].
///
/// `left` is `c` credited query bases (`c <= band`, the query starting before
/// the parent) plus a run of exact matches; `right` mirrors it at the 3' end.
/// The alignment's leading columns take one of three shapes:
///
/// 1. `s >= 0` free query gaps, then the run from `sq[0]` against `par[s]`;
/// 2. `c >= 1` free parent gaps, then the run from `sq[c]` against `par[0]`;
/// 3. `s >= 1` free query gaps, then `c >= 1` parent gaps, then the run.
///
/// Shape 3 never occurs: its `c` parent gaps are interior and cost `c·gap_p`,
/// while stepping `min(s, c)` cells diagonally and starting on the other edge
/// reaches the same cell on the same (in-band) diagonal for at least
/// `min(s, c)·min(match, mismatch)`, which is strictly more when every diagonal
/// step outscores a gap ([`prune_is_exact`]). So `left` is at most the best of
/// shapes 1 and 2 over the band's diagonals, or `band` when more than `band`
/// leading query bases cap the credit. The 3' end is the mirror image.
///
/// With `one_off`, `left_oo` is `left`, at most 1 for the column after the
/// run's first break, and the run after that column. The break is one
/// substitution or single-base gap, so the second run continues on the same
/// diagonal or one beside it: `left_oo` is at most one past the query position
/// where that second run ends. A credit capped at `band` is the `c = band`
/// start followed by a parent-gap break, so no further start is needed.
fn lr_upper_bound(sq: &[u8], par: &[u8], band: usize, one_off: bool) -> LrBound {
    let (lq, lp) = (sq.len(), par.len());
    // In-band diagonals d = parent pos − query pos lie in
    // [-band - (lq-lp)+, band + (lp-lq)+]; widened by 2 so the bound cannot
    // depend on the kernel's exact band edges.
    let hi = band + lp.saturating_sub(lq) + 2; // largest d
    let lo = band + lq.saturating_sub(lp) + 2; // largest −d
    let credit = band.min(lq);
    let last_c = credit.min(lo);

    // Strict: the run from each start (the hot path; kept free of one-off work).
    let mut left = credit;
    let mut right = credit;
    for s in 0..=hi.min(lp) {
        left = left.max(run_fwd(sq, 0, par, s));
        right = right.max(run_back(sq, lq, par, lp - s));
    }
    for c in 1..=last_c {
        left = left.max(c + run_fwd(sq, c, par, 0));
        right = right.max(c + run_back(sq, lq - c, par, lp));
    }
    if !one_off {
        return [left.min(lq), right.min(lq), 0, 0];
    }

    // One-off: from the end of each start's run, one break then a second run;
    // returns one past where the second run ends (5') / starts (3', counted
    // from the query's end).
    let fwd_oo = |qs: usize, ps: usize| {
        let m = run_fwd(sq, qs, par, ps);
        let (e, f) = (qs + m, ps + m);
        if e >= lq {
            return e + 1;
        }
        let sub = e + 1 + run_fwd(sq, e + 1, par, f + 1);
        let qgap = e + run_fwd(sq, e, par, f + 1);
        let pgap = e + 1 + run_fwd(sq, e + 1, par, f);
        sub.max(qgap).max(pgap) + 1
    };
    let back_oo = |qe: usize, pe: usize| {
        let m = run_back(sq, qe, par, pe);
        let (e, f) = (qe - m, pe - m);
        if e == 0 {
            return lq + 1;
        }
        let sub = lq - e + 1 + run_back(sq, e - 1, par, f.saturating_sub(1));
        let qgap = lq - e
            + if f > 0 {
                run_back(sq, e, par, f - 1)
            } else {
                0
            };
        let pgap = lq - e + 1 + run_back(sq, e - 1, par, f);
        sub.max(qgap).max(pgap) + 1
    };
    let mut left_oo = 0;
    let mut right_oo = 0;
    for s in 0..=hi.min(lp) {
        left_oo = left_oo.max(fwd_oo(0, s));
        right_oo = right_oo.max(back_oo(lq, lp - s));
    }
    for c in 1..=last_c {
        left_oo = left_oo.max(fwd_oo(c, 0));
        right_oo = right_oo.max(back_oo(lq - c, lp));
    }
    [left.min(lq), right.min(lq), left_oo, right_oo]
}

// ---------------------------------------------------------------------------
// Coverage diagnostics (higher-order chimera screen)
// ---------------------------------------------------------------------------

/// Per-sequence bimera *coverage* diagnostic.
///
/// The boolean `is_bimera` decision collapses the question "does one junction
/// of two more-abundant parents cover the whole read?" into a yes/no and throws
/// away the underlying coverage. That coverage is exactly the signal for
/// higher-order chimeras (trimeras): a read whose best single-junction model
/// *almost* spans the full length, leaving a small internal gap, is a candidate
/// chimera of three or more parents.
///
/// Coverage here is measured under the **strict** (no one-off) model so the gap
/// boundaries are not blurred by junction mismatches, and under the **pooled**
/// abundance model (abundances summed across samples) for parent selection.
/// All coordinates are in query-base units.
pub struct BimeraDiagnostic {
    /// Strict single-junction decision: `max_left + max_right >= sqlen`.
    pub is_bimera: bool,
    pub sqlen: usize,
    /// Longest strict left overlap with any valid parent.
    pub max_left: usize,
    /// Longest strict right overlap with any valid parent.
    pub max_right: usize,
    /// Parent column index achieving `max_left` (`None` if no valid parent).
    pub best_left_parent: Option<usize>,
    /// Parent column index achieving `max_right`.
    pub best_right_parent: Option<usize>,
    /// Residual uncovered query interval `[gap_start, gap_end)`. Empty when the
    /// read is a clean bimera (`gap_start == gap_end == sqlen`).
    pub gap_start: usize,
    pub gap_end: usize,
    /// Third-parent confirmatory test: the parent (other than the two end
    /// parents) with the fewest mismatches across the residual gap, and that
    /// mismatch count. `gap_mismatches == 0` with a `third_parent` means three
    /// parents fully reconstruct the read — a confirmed trimera. `None` /
    /// large counts suggest the gap is novel biological sequence instead.
    pub third_parent: Option<usize>,
    pub gap_mismatches: usize,
    /// Minimum ends-free Hamming distance to any single candidate parent. The
    /// key disambiguator: a few-SNP *variant* of one abundant parent has a small
    /// value here and is NOT a chimera, even though it leaves a coverage gap; a
    /// genuine mosaic is close to no single parent (large value). See
    /// [`get_ham_endsfree`]. `usize::MAX` when there are no candidate parents.
    pub nearest_parent_dist: usize,
    /// Fewest mismatches across the residual gap achieved by either *end* parent
    /// (`best_left_parent` / `best_right_parent`). The baseline the third parent
    /// must beat: if `gap_mismatches` is not meaningfully below this, the gap is
    /// explained just as well by an end parent (i.e. a variant), not a third
    /// source. `usize::MAX` when not computed (bimera / no parents).
    pub gap_end_parent_mismatches: usize,
}

/// Count mismatches of parent `al_p` against query `al_q` across the query
/// interval `[q_start, q_end)`, walking alignment columns and mapping non-gap
/// query columns to query base indices. Parent gaps (deletions relative to the
/// query) within the region count as mismatches; parent insertions (query gap)
/// are ignored as they do not advance the query coordinate.
fn gap_mismatch_count(al_q: &[u8], al_p: &[u8], q_start: usize, q_end: usize) -> usize {
    let mut qi = 0usize;
    let mut mm = 0usize;
    for c in 0..al_q.len() {
        if al_q[c] != b'-' {
            if qi >= q_start && qi < q_end && al_p[c] != al_q[c] {
                mm += 1;
            }
            qi += 1;
            if qi >= q_end {
                break;
            }
        }
    }
    mm
}

/// Compute [`BimeraDiagnostic`]s for every sequence under the pooled model.
///
/// `pooled[j]` is the summed abundance of sequence `j` across all samples.
/// Parent selection mirrors the pooled `is_bimera` path: a sequence `k` is a
/// candidate parent of `j` when `pooled[k] > min_fold * pooled[j]` and
/// `pooled[k] >= min_abund`.
///
/// Runs two alignment passes per query: pass 1 finds the best left/right
/// coverage (and end parents); pass 2 — only when the read is not already a
/// strict bimera — re-aligns the parents to score the residual gap for a third
/// parent. Parallel over sequences via Rayon.
pub fn pooled_diagnostics(
    pooled: &[u32],
    seqs: &[&[u8]],
    min_fold: f64,
    min_abund: u32,
    params: &BimeraAlignParams,
) -> Vec<BimeraDiagnostic> {
    let BimeraAlignParams {
        match_score,
        mismatch,
        gap_p,
        max_shift,
        backend,
        wfa_max_edits,
        ..
    } = *params;
    let align_scores = VectorizedAlignScores {
        match_score,
        mismatch,
        gap_p,
        begin_gap_p: 0,
        end_gap_p: 0,
        band: max_shift,
    };
    let max_steps = wfa_cost_cap(wfa_max_edits, gap_p as i32);
    let ncol = seqs.len();
    assert_eq!(pooled.len(), ncol, "pooled length must equal seqs length");

    (0..ncol)
        .into_par_iter()
        .map_init(AlignBuffers::new, |buf, j| {
            let sq = seqs[j];
            let sqlen = sq.len();
            let abund = pooled[j];

            let mut d = BimeraDiagnostic {
                is_bimera: false,
                sqlen,
                max_left: 0,
                max_right: 0,
                best_left_parent: None,
                best_right_parent: None,
                gap_start: sqlen,
                gap_end: sqlen,
                third_parent: None,
                gap_mismatches: 0,
                nearest_parent_dist: usize::MAX,
                gap_end_parent_mismatches: usize::MAX,
            };

            if abund == 0 {
                return d;
            }
            let parents: Vec<usize> = (0..ncol)
                .filter(|&k| {
                    k != j && pooled[k] as f64 > min_fold * abund as f64 && pooled[k] >= min_abund
                })
                .collect();
            if parents.len() < 2 {
                return d;
            }

            // Pass 1: strict left/right coverage, the parents achieving it, and
            // the nearest single parent (ends-free Hamming) — the disambiguator
            // between a few-SNP variant and a genuine mosaic.
            let mut nearest = usize::MAX;
            for &k in &parents {
                bimera_align(sq, seqs[k], &align_scores, backend, max_steps, buf);
                let (al0, al1) = buf.alignment();
                let dist = get_ham_endsfree(al0, al1);
                if dist < nearest {
                    nearest = dist;
                }
                let (left, right, _, _) = get_lr(al0, al1, false, max_shift as usize);
                // Skip identity / pure-shift / internal-indel parents.
                if left + right >= sqlen {
                    continue;
                }
                if left > d.max_left {
                    d.max_left = left;
                    d.best_left_parent = Some(k);
                }
                if right > d.max_right {
                    d.max_right = right;
                    d.best_right_parent = Some(k);
                }
            }
            d.nearest_parent_dist = nearest;

            d.is_bimera = d.max_left + d.max_right >= sqlen;
            if d.is_bimera {
                return d;
            }
            d.gap_start = d.max_left.min(sqlen);
            d.gap_end = sqlen.saturating_sub(d.max_right).max(d.gap_start);

            // Pass 2: score the residual gap. The two end parents give the
            // baseline a third source must beat; the best non-end parent is the
            // third-parent candidate.
            let mut best_mm = usize::MAX;
            let mut best_k = None;
            let mut end_mm = usize::MAX;
            for &k in &parents {
                bimera_align(sq, seqs[k], &align_scores, backend, max_steps, buf);
                let (al0, al1) = buf.alignment();
                let mm = gap_mismatch_count(al0, al1, d.gap_start, d.gap_end);
                if Some(k) == d.best_left_parent || Some(k) == d.best_right_parent {
                    if mm < end_mm {
                        end_mm = mm;
                    }
                } else if mm < best_mm {
                    best_mm = mm;
                    best_k = Some(k);
                }
            }
            d.third_parent = best_k;
            d.gap_mismatches = if best_mm == usize::MAX { 0 } else { best_mm };
            d.gap_end_parent_mismatches = end_mm;
            d
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params() -> BimeraAlignParams {
        BimeraAlignParams {
            allow_one_off: false,
            min_one_off_par_dist: 4,
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            max_shift: 16,
            backend: AlignBackend::Nw,
            wfa_max_edits: 0,
        }
    }

    /// A query built as L+M+R, with one high-abundance parent each contributing
    /// L (left), R (right), and M (middle), must be flagged as NOT a strict
    /// bimera but with a residual gap that a distinct third parent fills cleanly.
    #[test]
    fn pooled_diagnostics_detects_trimera() {
        const L: &[u8] = b"ACGTACGTACGTACGTACGT"; // 20
        const M: &[u8] = b"TTTTGGGGCCCCAAAATTTT"; // 20
        const R: &[u8] = b"GATTACAGATTACAGATTAC"; // 20

        let query: Vec<u8> = [L, M, R].concat(); // sqlen 60
        let par_a: Vec<u8> = [
            L,
            &b"AAAAAAAAAAAAAAAAAAAA"[..],
            &b"CCCCCCCCCCCCCCCCCCCC"[..],
        ]
        .concat();
        let par_b: Vec<u8> = [
            &b"GCGCGCGCGCGCGCGCGCGC"[..],
            &b"GCGCGCGCGCGCGCGCGCGC"[..],
            R,
        ]
        .concat();
        let par_c: Vec<u8> = [
            &b"CACACACACACACACACACA"[..],
            M,
            &b"TGTGTGTGTGTGTGTGTGTG"[..],
        ]
        .concat();

        let seqs: Vec<&[u8]> = vec![&query, &par_a, &par_b, &par_c];
        // query low abundance, parents high.
        let pooled = vec![2u32, 100, 100, 100];

        let d = pooled_diagnostics(&pooled, &seqs, 1.5, 2, &params());
        let q = &d[0];

        assert!(
            !q.is_bimera,
            "single junction should not cover the full read"
        );
        assert_eq!(q.max_left, 20, "left parent covers L");
        assert_eq!(q.max_right, 20, "right parent covers R");
        assert_eq!(q.best_left_parent, Some(1));
        assert_eq!(q.best_right_parent, Some(2));
        assert_eq!((q.gap_start, q.gap_end), (20, 40), "gap is the middle M");
        assert_eq!(q.third_parent, Some(3), "parent C fills the gap");
        // C matches the 20-base middle up to minor ends-free boundary slack.
        assert!(
            q.gap_mismatches <= 2,
            "third parent should fill the gap nearly cleanly, got {}",
            q.gap_mismatches
        );
        // A genuine mosaic is close to no single parent...
        assert!(
            q.nearest_parent_dist >= 20,
            "mosaic should not be near any single parent, got {}",
            q.nearest_parent_dist
        );
        // ...and the third parent must beat the end parents in the gap.
        assert!(
            q.gap_mismatches < q.gap_end_parent_mismatches,
            "third parent ({}) must beat end parents ({}) in the gap",
            q.gap_mismatches,
            q.gap_end_parent_mismatches
        );
    }

    /// A few-SNP variant of a single abundant parent leaves a coverage gap but
    /// is NOT a chimera: it sits very close to one parent, and no third parent
    /// explains the gap better than that parent does. (The confound found on the
    /// real nodA data.)
    #[test]
    fn pooled_diagnostics_rejects_snp_variant() {
        // 60 bp parent with low internal self-similarity.
        let par_a: Vec<u8> =
            b"ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGT".to_vec();
        assert_eq!(par_a.len(), 60);
        // Query = par_a with 3 internal substitutions at 20, 30, 40.
        let mut query = par_a.clone();
        for &p in &[20usize, 30, 40] {
            query[p] = if query[p] == b'A' { b'C' } else { b'A' };
        }
        let par_x: Vec<u8> =
            b"TTTTTTTTTTGGGGGGGGGGCCCCCCCCCCAAAAAAAAAATTTTTTTTTTGGGGGGGGGG".to_vec();
        let par_y: Vec<u8> =
            b"GAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGA".to_vec();

        let seqs: Vec<&[u8]> = vec![&query, &par_a, &par_x, &par_y];
        let pooled = vec![2u32, 100, 100, 100];

        let d = pooled_diagnostics(&pooled, &seqs, 1.5, 2, &params());
        let q = &d[0];

        assert!(!q.is_bimera);
        assert_eq!(
            q.nearest_parent_dist, 3,
            "variant is 3 SNPs from its single parent"
        );
        // The gap is explained at least as well by an end parent as by any
        // third parent, so it must not pass a "third beats end" trimera gate.
        assert!(
            q.gap_mismatches >= q.gap_end_parent_mismatches,
            "no third parent should beat the end parent for a SNP variant \
             (third={}, end={})",
            q.gap_mismatches,
            q.gap_end_parent_mismatches
        );
    }

    /// A genuine bimera (L from one parent, R from another) is flagged
    /// is_bimera with no residual gap.
    #[test]
    fn pooled_diagnostics_flags_plain_bimera() {
        const L: &[u8] = b"ACGTACGTACGTACGTACGT";
        const R: &[u8] = b"GATTACAGATTACAGATTAC";

        let query: Vec<u8> = [L, R].concat(); // 40
        let par_a: Vec<u8> = [L, &b"CCCCCCCCCCCCCCCCCCCC"[..]].concat();
        let par_b: Vec<u8> = [&b"GGGGGGGGGGGGGGGGGGGG"[..], R].concat();

        let seqs: Vec<&[u8]> = vec![&query, &par_a, &par_b];
        let pooled = vec![2u32, 100, 100];

        let d = pooled_diagnostics(&pooled, &seqs, 1.5, 2, &params());
        let q = &d[0];

        assert!(q.is_bimera);
        assert_eq!(q.gap_start, q.gap_end, "no residual gap for a clean bimera");
    }

    /// Deterministic xorshift for the randomized exactness tests below.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
        }
        /// `src` with a few substitutions/indels and shifted ends.
        fn variant(&mut self, src: &[u8]) -> Vec<u8> {
            let mut v = src.to_vec();
            for _ in 0..self.below(6) {
                let at = self.below(v.len());
                match self.below(3) {
                    0 => {
                        let c = b"ACGT"[self.below(4)];
                        v[at] = c;
                    }
                    1 => {
                        let c = b"ACGT"[self.below(4)];
                        v.insert(at, c);
                    }
                    _ => {
                        v.remove(at);
                    }
                }
            }
            match self.below(4) {
                0 => {
                    let n = self.below(20);
                    v.drain(..n);
                }
                1 => {
                    let n = self.below(20);
                    let pre = self.seq(n);
                    v.splice(0..0, pre);
                }
                _ => {}
            }
            match self.below(4) {
                0 => {
                    let n = self.below(20);
                    v.truncate(v.len() - n);
                }
                1 => {
                    let n = self.below(20);
                    let post = self.seq(n);
                    v.extend(post);
                }
                _ => {}
            }
            v
        }
    }

    /// The bounds never undercut the alignment's left/right, strict and one-off (#375).
    #[test]
    fn lr_upper_bound_dominates_alignment() {
        let p = params();
        let scores = VectorizedAlignScores {
            match_score: p.match_score,
            mismatch: p.mismatch,
            gap_p: p.gap_p,
            begin_gap_p: 0,
            end_gap_p: 0,
            band: p.max_shift,
        };
        let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
        let mut buf = AlignBuffers::new();
        for _ in 0..20_000 {
            let n = 60 + rng.below(240);
            let base = rng.seq(n);
            let q = rng.variant(&base);
            // A relative, a chimera of two relatives, or an unrelated sequence.
            let par = match rng.below(3) {
                0 => rng.variant(&base),
                1 => {
                    let (a, b) = (rng.variant(&base), rng.variant(&base));
                    let cut = rng.below(a.len().min(b.len()));
                    [&a[..cut], &b[cut..]].concat()
                }
                _ => {
                    let n = 60 + rng.below(240);
                    rng.seq(n)
                }
            };
            bimera_align(&q, &par, &scores, p.backend, 0, &mut buf);
            let (al0, al1) = buf.alignment();
            let exact = get_lr(al0, al1, true, p.max_shift as usize);
            let exact = [exact.0, exact.1, exact.2, exact.3];
            let strict = lr_upper_bound(&q, &par, p.max_shift as usize, false);
            let oo = lr_upper_bound(&q, &par, p.max_shift as usize, true);
            assert_eq!(
                strict[..2],
                oo[..2],
                "one-off must not change the strict bounds"
            );
            assert!(
                (0..4).all(|x| exact[x] <= oo[x]),
                "exact {exact:?} > bound {oo:?}"
            );
        }
    }

    /// Pruned and exhaustive table scans give the same flags (#375).
    #[test]
    fn table_bimera2_prune_matches_exhaustive() {
        let mut rng = Rng(0xD1B5_4A32_D192_ED03);
        for _ in 0..20 {
            let n = 150 + rng.below(150);
            let base = rng.seq(n);
            let mut seqs: Vec<Vec<u8>> = (0..12).map(|_| rng.variant(&base)).collect();
            for _ in 0..40 {
                let (a, b) = (rng.below(seqs.len()), rng.below(seqs.len()));
                let cut = rng.below(seqs[a].len().min(seqs[b].len()));
                let s = match rng.below(2) {
                    0 => [&seqs[a][..cut], &seqs[b][cut..]].concat(),
                    _ => rng.variant(&seqs[a]),
                };
                seqs.push(s);
            }
            let (nrow, ncol) = (6, seqs.len());
            let mat: Vec<u32> = (0..nrow * ncol)
                .map(|x| match rng.below(4) {
                    0 => 0,
                    _ if x / nrow < 12 => 50 + rng.below(1000) as u32,
                    _ => 1 + rng.below(60) as u32,
                })
                .collect();
            let refs: Vec<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
            for one_off in [false, true] {
                let p = BimeraAlignParams {
                    allow_one_off: one_off,
                    ..params()
                };
                let run = |prune| table_bimera2_impl(&mat, nrow, ncol, &refs, 1.5, 2, &p, prune);
                let (a, b) = (run(true), run(false));
                for (j, (x, y)) in a.iter().zip(&b).enumerate() {
                    let ctx = format!("column {j}, one_off {one_off}");
                    assert_eq!((x.nflag, x.nsam), (y.nflag, y.nsam), "{ctx}");
                }
            }
        }
    }

    /// Pruned and exhaustive `is_bimera` agree, for the pooled and per-sample
    /// methods (#375).
    #[test]
    fn is_bimera_prune_matches_exhaustive() {
        let mut rng = Rng(0x2545_F491_4F6C_DD1D);
        let mut buf = AlignBuffers::new();
        let (mut hits, mut total) = ([0usize; 2], 0);
        for _ in 0..400 {
            let n = 120 + rng.below(200);
            let base = rng.seq(n);
            let parents: Vec<Vec<u8>> =
                (0..2 + rng.below(10)).map(|_| rng.variant(&base)).collect();
            let q = match rng.below(3) {
                0 => {
                    let (a, b) = (rng.below(parents.len()), rng.below(parents.len()));
                    let cut = rng.below(parents[a].len().min(parents[b].len()));
                    [&parents[a][..cut], &parents[b][cut..]].concat()
                }
                1 => rng.variant(&parents[0]),
                _ => parents[rng.below(parents.len())].clone(),
            };
            let refs: Vec<&[u8]> = parents.iter().map(Vec::as_slice).collect();
            for (x, one_off) in [false, true].into_iter().enumerate() {
                let p = BimeraAlignParams {
                    allow_one_off: one_off,
                    ..params()
                };
                let pruned = is_bimera_impl(&q, &refs, &p, &mut buf, true);
                let full = is_bimera_impl(&q, &refs, &p, &mut buf, false);
                assert_eq!(pruned, full, "one_off {one_off}");
                hits[x] += full as usize;
            }
            total += 1;
        }
        // Both outcomes must occur under each model, and one-off must call
        // more, or the comparison proves little.
        for h in hits {
            assert!(h > 20 && h < total - 20, "{hits:?}/{total} flagged");
        }
        assert!(
            hits[1] > hits[0],
            "one-off called no extra bimeras: {hits:?}"
        );
    }
}
