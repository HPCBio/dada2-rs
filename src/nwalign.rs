//! Needleman-Wunsch alignment and substitution compression.
//!
//! Ports `nwalign_endsfree.cpp` and `nwalign_vectorized.cpp`, excluding all
//! R/Rcpp export wrappers.
//!
//! ## Alignment representation
//! All functions return `[Vec<u8>; 2]` (a pair of integer-encoded, gap-annotated
//! sequences), replacing the C++ `char **al` heap-allocated pair.
//! Gaps are encoded as `b'-'` (byte 45).
//!
//! ## p-matrix encoding
//! Traceback pointer values: `1` = diagonal, `2` = left (gap in s1), `3` = up (gap in s2).

use crate::containers::{Raw, Sub};
use crate::kmers::{assign_kmer, kmer_dist};
use crate::minimizers;
// The experimental WFA backend lives in [`crate::wfa`]; the ends-free dispatch
// below routes to it when selected. `align_wfa_endsfree_with_buf` and
// `wfa_cost_cap` exist in every build (a stub / pure arithmetic respectively);
// the `DADA2RS_ALIGN_BACKEND=wfa` override switch is compiled only with the
// `wfa` feature.
#[cfg(feature = "wfa")]
use crate::wfa::USE_WFA_BACKEND;
use crate::wfa::{align_wfa_endsfree_with_buf, wfa_cost_cap};

/// Sentinel used in `Sub::map` to indicate that a reference position aligns
/// to a gap in the query.  Matches C++ `GAP_GLYPH = 9999`.
pub const GAP_GLYPH: u16 = 9999;

/// Score sentinel for out-of-band DP cells.
const BAND_SENTINEL: i32 = -9999;

// ---------------------------------------------------------------------------
// AlignParams
// ---------------------------------------------------------------------------

/// Pairwise-alignment backend (issue #49).
///
/// `Nw` is the default scalar/vectorized Needleman-Wunsch path. `Wfa2` routes
/// the ends-free path through the experimental WFA backend (wfa2lib-rs). WFA is
/// ASV-equivalent to NW on tested Illumina and PacBio HiFi data but its
/// alignments are not byte-identical (see `sweep_wfa_parity`).
#[derive(
    Clone,
    Copy,
    Debug,
    Default,
    PartialEq,
    Eq,
    clap::ValueEnum,
    serde::Serialize,
    serde::Deserialize,
)]
#[serde(rename_all = "lowercase")]
pub enum AlignBackend {
    /// Needleman-Wunsch (scalar/vectorized), the default.
    #[default]
    Nw,
    /// Experimental wavefront alignment via wfa2lib-rs.
    Wfa2,
}

/// Which alignment ends are free of gap penalties (issue #289).
///
/// `EndsFree` is R DADA2's model and the default. The others are opt-in for
/// primer-trimmed amplicons, whose reads are anchored at the primer sites.
#[derive(
    Clone,
    Copy,
    Debug,
    Default,
    PartialEq,
    Eq,
    clap::ValueEnum,
    serde::Serialize,
    serde::Deserialize,
)]
#[serde(rename_all = "kebab-case")]
pub enum EndModel {
    /// Leading and trailing gaps free on both sequences (R DADA2).
    #[default]
    EndsFree,
    /// Leading gaps penalised, trailing gaps free: 5'-anchored reads
    /// truncated to a fixed length.
    #[value(name = "free-3p")]
    #[serde(rename = "free-3p")]
    Free3p,
    /// No free end gaps: reads anchored at both ends.
    Global,
}

impl EndModel {
    /// Whether leading (`begin`) and trailing (`end`) gaps are free.
    pub fn free_ends(self) -> (bool, bool) {
        match self {
            EndModel::EndsFree => (true, true),
            EndModel::Free3p => (false, true),
            EndModel::Global => (false, false),
        }
    }
}

/// Which pre-alignment screen decides whether a pair is worth aligning.
///
/// Both backends feed the same `kdist_cutoff` gate and neither defines the
/// clusters — the screen only avoids alignments (see
/// `docs/findings/kmer-size-screening.md`). They differ in *which* k-mers are
/// consulted: `Kmer` compares full `4^k` frequency vectors, `Minimizer` compares
/// a winnowed sketch. Experimental, opt-in, and default `Kmer`, on the same
/// footing as [`AlignBackend::Wfa2`]: this deviates from the R/C++ reference,
/// whose screen is the ESPRIT frequency vector.
#[derive(
    Clone,
    Copy,
    Debug,
    Default,
    PartialEq,
    Eq,
    clap::ValueEnum,
    serde::Serialize,
    serde::Deserialize,
)]
#[serde(rename_all = "lowercase")]
pub enum ScreenBackend {
    /// ESPRIT-style `4^k` k-mer frequency vectors, the default and the R
    /// reference's behaviour.
    #[default]
    Kmer,
    /// Experimental winnowed-minimizer sketch (see [`crate::minimizers`]).
    Minimizer,
}

/// Parameters controlling alignment method selection in `raw_align`.
#[derive(Clone, Copy)]
pub struct AlignParams {
    /// Which pairwise-alignment backend to use for the ends-free path.
    pub backend: AlignBackend,
    /// Which alignment ends are free of gap penalties (issue #289).
    pub end_model: EndModel,
    /// WFA edit-budget cap (issue #51), in edit operations. WFA aborts once the
    /// alignment needs more than this many edits and the pair falls back to the
    /// banded NW path (byte-identical to the NW backend for that pair). Bounds
    /// WFA's O(n·s) cost on divergent non-error-copy pairs that survive the
    /// k-mer screen; real error-copies sit far under any sane budget given the
    /// ~99.9% denoising-identity assumption. `0` = unbounded. Ignored for the NW
    /// backend. Converted to a WFA cost via [`wfa_cost_cap`].
    pub wfa_max_edits: i32,
    pub match_score: i32,
    pub mismatch: i32,
    pub gap_p: i32,
    /// Affine gap-opening penalty (#309): a gap of length `L` costs
    /// `gap_open_p + L * gap_p`. `0` is R's linear model and selects the
    /// existing kernels unchanged.
    pub gap_open_p: i32,
    pub homo_gap_p: i32,
    pub use_kmers: bool,
    pub kdist_cutoff: f64,
    /// Which pre-alignment screen to use (experimental; default
    /// [`ScreenBackend::Kmer`]).
    pub screen_backend: ScreenBackend,
    /// K-mer size for the minimizer sketch. Ignored unless `screen_backend` is
    /// [`ScreenBackend::Minimizer`]. Independent of `kmer_size`: the sketch's
    /// memory does not scale with it, so it is chosen purely for discrimination.
    pub minimizer_k: usize,
    /// Winnowing window, in k-mers, for the minimizer sketch. Ignored unless
    /// `screen_backend` is [`ScreenBackend::Minimizer`].
    pub minimizer_w: usize,
    /// Diagnostic: evaluate BOTH screens on every comparison and align the
    /// union, recording the pair-level agreement in [`minimizers::audit`].
    /// Requires `screen_backend == Minimizer` and both screens built on each
    /// `Raw`. Changes the work done (and therefore the timings) but not the
    /// backend's own screen verdicts, so the ASVs are the minimizer backend's.
    pub screen_audit: bool,
    /// K-mer size used for the pre-alignment screen and for building the
    /// k-mer / k-order vectors on each `Raw`. Must match the `k` used when
    /// `raw_assign_kmers` populated those vectors (otherwise the distance
    /// indices are garbage).  Valid range: 3..=8.
    pub kmer_size: usize,
    /// Band radius. Negative means unbanded.
    pub band: i32,
    pub vectorized: bool,
    pub gapless: bool,
    /// `b_compare_parallel` defers pairs bound for the vectorized kernel and
    /// aligns them in same-shape batches ([`crate::nwalign_batch`]). Output is
    /// unchanged; only the work schedule differs. The CLI default is on (#337).
    pub batch_align: bool,
}

/// Scoring parameters for [`align_vectorized_with_buf`].
///
/// Uses `i16` to match the SIMD-friendly DP tables. `begin_gap_p` scores
/// leading gaps and `end_gap_p` trailing ones: `0` makes that end free, `gap_p`
/// gives standard NW edge costs.
#[derive(Clone, Copy, Debug)]
pub struct VectorizedAlignScores {
    pub match_score: i16,
    pub mismatch: i16,
    pub gap_p: i16,
    pub begin_gap_p: i16,
    pub end_gap_p: i16,
    pub band: i32,
}

// ---------------------------------------------------------------------------
// AlignBuffers
// ---------------------------------------------------------------------------

/// Reusable scratch buffers for alignment. Pass the same instance across many
/// alignments in a tight loop to avoid re-allocating the DP/traceback matrices.
///
/// One instance is not safe to share across threads; give each worker its own
/// (see `rayon::iter::ParallelIterator::map_init`).
///
/// `al0`/`al1` hold the traceback output of the most recent alignment; the
/// `_with_buf` functions write into them and callers read them in place to
/// avoid per-alignment `Vec<u8>` allocations (~2× per `raw_align`).
#[derive(Default)]
pub struct AlignBuffers {
    /// Per-thread scratch for the no-indel predicate: one counter per k-mer
    /// index (`4^k`). Sized per *thread*, not per raw, so it costs
    /// `threads x 4^k` rather than `nraw x 4^k` -- which is why recovering the
    /// exact k-mer predicate does not give back the memory the sketch saves.
    kord_counts: Vec<i32>,
    /// Screen-audit state: whether the last comparison passed each screen.
    /// Written by `raw_align_with_buf`, consumed by `sub_new_with_buf`, which is
    /// the first point at which the substitution count exists.
    pub audit_kmer_pass: bool,
    pub audit_mini_pass: bool,
    // Scalar DP (align_endsfree, align_endsfree_homo, align_standard).
    d32: Vec<i32>,
    p32: Vec<u8>,
    // Affine scalar DP (align_affine_with_buf): in-place H and F rows.
    aff_h: Vec<i32>,
    aff_f: Vec<i32>,
    // Affine vectorized DP: rolling anti-diagonals (H: d-2, d-1, d; E and F:
    // d-1, d), and the padded sequences (s1 reversed).
    aff_h16: [Vec<i16>; 3],
    aff_e16: [Vec<i16>; 2],
    aff_f16: [Vec<i16>; 2],
    aff_s1r: Vec<u8>,
    aff_s2p: Vec<u8>,
    // Vectorized DP (align_vectorized).
    d16: Vec<i16>,
    // Traceback pointers hold only 0..=3, so `u8` halves this matrix's
    // memory traffic vs `i16`. The DP kernel is bandwidth-bound on the
    // streamed `d`/`p` writes, so the narrower store is a direct win.
    p8: Vec<u8>,
    diag_buf: Vec<i16>,
    // Homopolymer masks (align_endsfree_homo).
    homo1: Vec<bool>,
    homo2: Vec<bool>,
    // Traceback output. See struct doc.
    pub al0: Vec<u8>,
    pub al1: Vec<u8>,
    /// When true, [`raw_align_with_buf`] and [`sub_new_with_buf`] record the
    /// k-mer-screen and alignment times of their most recent call into
    /// `last_screen_nanos` / `last_align_nanos` (issue #127).
    ///
    /// Off in production runs: the timer pair costs ~40-50 ns against a k-mer
    /// screen that can itself be under a microsecond, so leaving it always-on
    /// would distort the very ratio it exists to measure. Enabled only under
    /// `--verbose`, where the reported numbers carry that overhead explicitly.
    pub measure: bool,
    /// Nanos in the k-mer screen of the last call. Paid on *every* comparison.
    pub last_screen_nanos: u64,
    /// Nanos in the DP alignment kernel proper (traceback included, `al2subs`
    /// excluded) of the last call.
    ///
    /// Split out from `last_align_nanos` because the first MiSeq measurement put
    /// `align+subs` at ~15.4 us per aligned pair — around 1.9 ns per DP cell for
    /// a ~250 bp band-16 alignment, far above what a vectorized i16 kernel
    /// should cost. Without this split the cause is ambiguous between a slow
    /// kernel and expensive post-processing, so the number cannot be acted on.
    pub last_dp_nanos: u64,
    /// Nanos in `al2subs` + quality mapping of the last call — the
    /// post-alignment work in [`sub_new_with_buf`].
    pub last_post_nanos: u64,
    /// Portion of `last_dp_nanos` spent in the vectorized kernel's traceback;
    /// zero on every other alignment path.
    pub last_traceback_nanos: u64,
    /// Nanos in DP alignment + `al2subs` + quality mapping of the last call,
    /// i.e. `last_dp_nanos + last_post_nanos`.
    /// Zero when the screen shrouded the pair, which is the whole point of the
    /// split: the screen's cost is unavoidable, the aligner's is what it buys.
    pub last_align_nanos: u64,
}

impl AlignBuffers {
    pub fn new() -> Self {
        Self::default()
    }

    /// Test hook: fill the pointer matrix with valid-looking pointers (1-3),
    /// growing it to at least `n`, to check that no stale cell is ever read.
    #[cfg(test)]
    pub(crate) fn poison_pointers(&mut self, n: usize, st: &mut u64) {
        self.p8.resize(n.max(self.p8.len()), 0);
        for x in self.p8.iter_mut() {
            *st ^= *st << 13;
            *st ^= *st >> 7;
            *st ^= *st << 17;
            *x = 1 + (*st % 3) as u8;
        }
    }

    /// Enable per-call screen/align timing (see [`AlignBuffers::measure`]).
    pub fn measuring() -> Self {
        Self {
            measure: true,
            ..Self::default()
        }
    }

    /// Borrow the most recent alignment output as a pair of slices.
    #[inline]
    pub fn alignment(&self) -> (&[u8], &[u8]) {
        (&self.al0, &self.al1)
    }
}

/// Grow `v` to length `n` (no-op if already ≥ n) and fill the first `n`
/// elements with `val`. Reuses the existing allocation when capacity allows.
#[inline]
fn reset_buf<T: Copy>(v: &mut Vec<T>, n: usize, val: T) {
    if v.len() < n {
        v.clear();
        v.resize(n, val);
    } else {
        v[..n].fill(val);
    }
}

/// Size a traceback-pointer matrix without clearing it: the traceback reads
/// only cells written by the same call's fill, so a release build skips the
/// full-matrix write (batched kernel only; see `align_vectorized_with_buf`). Debug-assertion builds still zero it, which turns a read
/// of an unwritten cell into a panic on pointer 0 instead of a stale pointer.
#[inline]
pub(crate) fn reset_pointers(v: &mut Vec<u8>, n: usize) {
    if cfg!(debug_assertions) {
        reset_buf(v, n, 0);
    } else if v.len() < n {
        v.resize(n, 0);
    }
}

// ---------------------------------------------------------------------------
// Private helpers
// ---------------------------------------------------------------------------

/// Return true if byte `b` encodes a nucleotide (A/C/G/T/N = 1..=5).
#[inline]
fn is_nt(b: u8) -> bool {
    matches!(b, 1..=5)
}

/// Compute per-position homopolymer mask into `mask`: true at positions inside
/// a run of three or more identical nucleotides. Resizes `mask` to `seq.len()`.
/// Equivalent to C++ `homo1`/`homo2`.
fn homopolymer_mask_into(seq: &[u8], mask: &mut Vec<bool>) {
    let n = seq.len();
    reset_buf(mask, n, false);
    let mut run_start = 0;
    while run_start < n {
        let mut run_end = run_start + 1;
        while run_end < n && seq[run_end] == seq[run_start] {
            run_end += 1;
        }
        if run_end - run_start >= 3 {
            for k in mask.iter_mut().take(run_end).skip(run_start) {
                *k = true;
            }
        }
        run_start = run_end;
    }
}

/// Trace back through a pointer lookup and fill `al0`/`al1` with the alignment
/// pair (1 diagonal, 2 left, 3 up). Clears the buffers first; reuses their
/// allocation. Shared by the linear-gap scalar kernels.
fn traceback_into(
    ptr: impl Fn(usize, usize) -> u8,
    s1: &[u8],
    s2: &[u8],
    al0: &mut Vec<u8>,
    al1: &mut Vec<u8>,
) {
    let (len1, len2) = (s1.len(), s2.len());
    al0.clear();
    al1.clear();
    al0.reserve(len1 + len2);
    al1.reserve(len1 + len2);
    let mut i = len1;
    let mut j = len2;
    while i > 0 || j > 0 {
        match ptr(i, j) {
            1 => {
                al0.push(s1[i - 1]);
                al1.push(s2[j - 1]);
                i -= 1;
                j -= 1;
            }
            2 => {
                al0.push(b'-');
                al1.push(s2[j - 1]);
                j -= 1;
            }
            3 => {
                al0.push(s1[i - 1]);
                al1.push(b'-');
                i -= 1;
            }
            _ => panic!("nwalign traceback: invalid pointer value at ({i},{j})"),
        }
    }
    al0.reverse();
    al1.reverse();
}

/// Compute (lband, rband) adjusted for length difference.
pub(crate) fn band_adjust(len1: usize, len2: usize, band: i32) -> (i32, i32) {
    if len2 > len1 {
        (band, band + (len2 - len1) as i32)
    } else if len1 > len2 {
        (band + (len1 - len2) as i32, band)
    } else {
        (band, band)
    }
}

/// Row-banded layout of an `(len1 + 1) x (len2 + 1)` DP matrix (#21). Row `i`
/// keeps only columns `lo(i)..=hi(i)`, the band, in a slot of `stride` cells:
/// column `lo(i)` sits at offset 1, so offsets 0 and `hi - lo + 2` hold the
/// out-of-band neighbours the recurrence reads (the `BAND_SENTINEL` cells of
/// the full matrix). Storage is `O(len1 * band)` instead of `O(len1 * len2)`;
/// with `band < 0` a row is the full `len2 + 1` columns.
#[derive(Clone, Copy)]
struct BandRows {
    lband: usize,
    rband: usize,
    len2: usize,
    stride: usize,
}

impl BandRows {
    fn new(len1: usize, len2: usize, band: i32) -> Self {
        let (lband, rband) = if band >= 0 {
            let (l, r) = band_adjust(len1, len2, band);
            (l as usize, r as usize)
        } else {
            (len1, len2)
        };
        let width = (len2 + 1).min(lband + rband + 1);
        Self {
            lband,
            rband,
            len2,
            stride: width + 2,
        }
    }

    /// First in-band column of row `i`.
    #[inline(always)]
    fn lo(&self, i: usize) -> usize {
        i.saturating_sub(self.lband)
    }

    /// Last in-band column of row `i`.
    #[inline(always)]
    fn hi(&self, i: usize) -> usize {
        (i + self.rband).min(self.len2)
    }

    /// Offset of column `j` in row `i`'s slot; valid for `lo - 1 ..= hi + 1`.
    #[inline(always)]
    fn off(&self, i: usize, j: usize) -> usize {
        j + 1 - self.lo(i)
    }

    /// Cells of a full pointer matrix in this layout.
    fn cells(&self, len1: usize) -> usize {
        (len1 + 1) * self.stride
    }

    /// Whether `(i, j)` lies in the band.
    #[inline(always)]
    fn contains(&self, i: usize, j: usize) -> bool {
        j >= self.lo(i) && j <= self.hi(i)
    }
}

// ---------------------------------------------------------------------------
// Standard NW alignment (ends-free)
// ---------------------------------------------------------------------------

/// Banded end-gap-free Needleman-Wunsch alignment.
///
/// End gaps (at the beginning/end of either sequence) are free (score 0).
/// Interior gaps have penalty `gap_p` (should be negative).
/// `band < 0` disables banding.
/// Equivalent to C++ `nwalign_endsfree`.
#[allow(dead_code)]
pub fn align_endsfree(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    band: i32,
) -> [Vec<u8>; 2] {
    let mut buf = AlignBuffers::new();
    align_endsfree_with_buf(s1, s2, match_score, mismatch, gap_p, band, &mut buf);
    [std::mem::take(&mut buf.al0), std::mem::take(&mut buf.al1)]
}

/// Buffer-reusing variant of [`align_endsfree`]. Fills `buf.al0`/`buf.al1`
/// with the alignment pair; read them via `buf.alignment()` or the fields.
pub fn align_endsfree_with_buf(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    band: i32,
    buf: &mut AlignBuffers,
) {
    align_ends_with_buf(
        s1,
        s2,
        match_score,
        mismatch,
        gap_p,
        band,
        EndModel::EndsFree,
        buf,
    );
}

/// [`align_endsfree_with_buf`] under any [`EndModel`]: a penalised end charges
/// `gap_p` per gap column, as an interior gap does (issue #289).
#[allow(clippy::too_many_arguments)]
pub fn align_ends_with_buf(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    align_linear_antidiag::<false>(s1, s2, match_score, mismatch, gap_p, gap_p, band, ends, buf);
}

/// The row-sweep form of [`align_linear_antidiag`], kept for the benchmark.
/// Scores live in two rolling rows and traceback pointers in [`BandRows`]; each
/// cell waits on its left neighbour, so a row does not vectorize.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn align_linear_banded<const HOMO: bool>(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    homo_gap_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    let (begin_free, end_free) = ends.free_ends();
    let len1 = s1.len();
    let len2 = s2.len();
    let rows = BandRows::new(len1, len2, band);
    let stride = rows.stride;

    if HOMO {
        homopolymer_mask_into(s1, &mut buf.homo1);
        homopolymer_mask_into(s2, &mut buf.homo2);
    }
    if buf.d32.len() < 2 * stride {
        buf.d32.resize(2 * stride, 0);
    }
    reset_pointers(&mut buf.p32, rows.cells(len1));
    {
        let homo1: &[bool] = if HOMO { &buf.homo1[..len1] } else { &[] };
        let homo2: &[bool] = if HOMO { &buf.homo2[..len2] } else { &[] };
        // Gap cost of consuming s1[i - 1] (up) or s2[j - 1] (left).
        let g1 = |i: usize| {
            if HOMO && homo1[i - 1] {
                homo_gap_p
            } else {
                gap_p
            }
        };
        let g2 = |j: usize| {
            if HOMO && homo2[j - 1] {
                homo_gap_p
            } else {
                gap_p
            }
        };
        let (mut prev, mut cur) = buf.d32[..2 * stride].split_at_mut(stride);
        let p = &mut buf.p32[..rows.cells(len1)];

        // Row 0: the leading-gap edge, free or penalised (#289).
        let hi0 = rows.hi(0);
        let mut edge = 0i32;
        prev[rows.off(0, 0)] = 0;
        for j in 1..=hi0 {
            if !begin_free {
                edge += g2(j);
            }
            prev[rows.off(0, j)] = edge;
        }
        if hi0 < len2 {
            prev[rows.off(0, hi0 + 1)] = BAND_SENTINEL;
        }

        let mut col0 = 0i32;
        for i in 1..=len1 {
            let (lo, hi) = (rows.lo(i), rows.hi(i));
            if !begin_free {
                col0 += g1(i);
            }
            // Column lo - 1 (or column 0, the edge, while it is in the band).
            if lo == 0 {
                cur[rows.off(i, 0)] = col0;
            } else {
                cur[0] = BAND_SENTINEL;
            }
            // Column j of row i sits at offset j + 1 - lo, of row i - 1 at
            // j + 1 - lo_p; j >= lo >= lo_p, so no offset underflows. The left
            // and diagonal neighbours ride in registers: left is the cell just
            // computed, diagonal the `up` read one column earlier.
            let lo_p = rows.lo(i - 1);
            let j0 = lo.max(1);
            let prow = &mut p[i * stride..(i + 1) * stride];
            let last_row = end_free && i == len1;
            let gi = g1(i);
            let a = s1[i - 1];
            let mut left_raw = cur[j0 - lo];
            let mut diag_raw = prev[j0 - lo_p];
            let ups = &prev[j0 + 1 - lo_p..hi + 2 - lo_p];
            let cells = cur[j0 + 1 - lo..hi + 2 - lo]
                .iter_mut()
                .zip(&mut prow[j0 + 1 - lo..hi + 2 - lo]);
            for (((j, &up_raw), &b), (dv, pv)) in (j0..).zip(ups).zip(&s2[j0 - 1..hi]).zip(cells) {
                let left = if last_row { left_raw } else { left_raw + g2(j) };
                let up = if end_free && j == len2 {
                    up_raw
                } else {
                    up_raw + gi
                };
                let diag = diag_raw + if a == b { match_score } else { mismatch };
                // Ties prefer up, then left, then diagonal. The score is the
                // max whichever wins, so only the pointer depends on the order;
                // written without branches, as the comparisons are data-driven.
                let side = left.max(diag);
                let v = up.max(side);
                let ptr = if up >= side {
                    3
                } else {
                    1 + (left >= diag) as u8
                };
                *dv = v;
                *pv = ptr;
                left_raw = v;
                diag_raw = up_raw;
            }
            if hi < len2 {
                cur[hi + 2 - lo] = BAND_SENTINEL;
            }
            std::mem::swap(&mut prev, &mut cur);
        }
    }
    let p = &buf.p32[..rows.cells(len1)];
    traceback_into(
        |i, j| banded_pointer(p, &rows, i, j),
        s1,
        s2,
        &mut buf.al0,
        &mut buf.al1,
    );
}

/// Traceback pointer of cell `(i, j)` in a [`BandRows`] matrix of the linear
/// kernels. The edges are implicit (row 0 moves left, column 0 moves up). An
/// out-of-band cell reads 0, as the cleared full matrix did, so a traceback
/// that strays outside the band panics instead of following a stale pointer.
#[cfg(test)]
#[inline(always)]
fn banded_pointer(p: &[u8], rows: &BandRows, i: usize, j: usize) -> u8 {
    if i == 0 {
        2
    } else if j == 0 {
        3
    } else if rows.contains(i, j) {
        p[i * rows.stride + rows.off(i, j)]
    } else {
        0
    }
}

/// Anti-diagonal layout of the band (#21). Anti-diagonal `d` holds the in-band
/// cells `(i, d - i)` for `i` in `lo(d)..=hi(d)`, at offset `i - lo(d)` of a
/// slot of `width` cells. The band is that of [`BandRows`]:
/// `-lband <= j - i <= rband`. With `band < 0` the band is the whole matrix.
#[derive(Clone, Copy)]
struct BandDiags {
    lband: usize,
    rband: usize,
    len1: usize,
    len2: usize,
    width: usize,
}

impl BandDiags {
    fn new(len1: usize, len2: usize, band: i32) -> Self {
        let (lband, rband) = if band >= 0 {
            let (l, r) = band_adjust(len1, len2, band);
            (l as usize, r as usize)
        } else {
            (len1, len2)
        };
        // At most (lband + rband) / 2 + 1 band cells share an anti-diagonal,
        // and never more than the shorter side of the matrix.
        let width = ((lband + rband) / 2 + 1).min(len1.min(len2) + 1);
        Self {
            lband,
            rband,
            len1,
            len2,
            width,
        }
    }

    /// First in-band row on anti-diagonal `d`: `j <= len2`, `j - i <= rband`.
    #[inline(always)]
    fn lo(&self, d: usize) -> usize {
        d.saturating_sub(self.len2)
            .max(d.saturating_sub(self.rband).div_ceil(2))
    }

    /// Last in-band row on anti-diagonal `d`: `i <= len1`, `j >= 0`,
    /// `i - j <= lband`. Below `lo(d)` when the diagonal holds no band cell
    /// (a band of even total width skips every other diagonal).
    #[inline(always)]
    fn hi(&self, d: usize) -> usize {
        self.len1.min(d).min((d + self.lband) / 2)
    }

    /// Cells of the pointer matrix in this layout.
    fn cells(&self) -> usize {
        (self.len1 + self.len2 + 1) * self.width
    }

    /// Traceback pointer of `(i, j)`. The edges are implicit (row 0 moves left,
    /// column 0 moves up). An out-of-band cell reads 0, as the cleared full
    /// matrix did, so a traceback that strays outside the band panics instead
    /// of following a stale pointer.
    #[inline(always)]
    fn pointer(&self, p: &[u8], i: usize, j: usize) -> u8 {
        let d = i + j;
        let lo = self.lo(d);
        if i == 0 {
            2
        } else if j == 0 {
            3
        } else if i >= lo && i <= self.hi(d) {
            p[d * self.width + i - lo]
        } else {
            0
        }
    }
}

/// One NW cell from its penalised neighbours: the score, and the traceback
/// pointer with ties preferring up (3), then left (2), then diagonal (1).
/// Branch-free, so a run of cells vectorizes.
#[inline(always)]
fn nw_cell(up: i32, left: i32, diag: i32) -> (i32, u8) {
    let side = left.max(diag);
    let ptr = if up >= side {
        3
    } else {
        1 + (left >= diag) as u8
    };
    (up.max(side), ptr)
}

/// The linear-gap scalar kernel behind [`align_ends_with_buf`] and, with
/// `HOMO`, [`align_endsfree_homo_with_buf`]: gaps consuming a base inside a
/// homopolymer run cost `homo_gap_p`. `HOMO` is a const so the plain kernel
/// carries no per-cell mask test.
///
/// Fills the band one anti-diagonal at a time (#21). The cells of an
/// anti-diagonal depend only on the two before it, so a run of them has no
/// serial dependency and vectorizes, where a row sweep waits on each left
/// neighbour. Scores live in three rolling slots indexed by row `i`, pointers in
/// [`BandDiags`]. Each cell's score and pointer are a function of its three
/// neighbours alone, so the fill order cannot change them: the recurrence, tie
/// order and `BAND_SENTINEL` neighbours are those of the full-matrix kernel and
/// the alignment is byte-identical to it (`scalar_reference`).
///
/// Runs the AVX2 build when [`crate::simd::avx2`] allows it.
#[allow(clippy::too_many_arguments)]
fn align_linear_antidiag<const HOMO: bool>(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    homo_gap_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    #[cfg(target_arch = "x86_64")]
    if crate::simd::avx2() {
        // SAFETY: `simd::avx2` is true only when the CPU has AVX2.
        unsafe {
            align_linear_antidiag_avx2::<HOMO>(
                s1,
                s2,
                match_score,
                mismatch,
                gap_p,
                homo_gap_p,
                band,
                ends,
                buf,
            )
        };
        return;
    }
    align_linear_antidiag_body::<HOMO>(
        s1,
        s2,
        match_score,
        mismatch,
        gap_p,
        homo_gap_p,
        band,
        ends,
        buf,
    );
}

/// [`align_linear_antidiag`] compiled with AVX2.
///
/// # Safety
/// The CPU must support AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn align_linear_antidiag_avx2<const HOMO: bool>(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    homo_gap_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    align_linear_antidiag_body::<HOMO>(
        s1,
        s2,
        match_score,
        mismatch,
        gap_p,
        homo_gap_p,
        band,
        ends,
        buf,
    );
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn align_linear_antidiag_body<const HOMO: bool>(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    homo_gap_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    let (begin_free, end_free) = ends.free_ends();
    let len1 = s1.len();
    let len2 = s2.len();
    let diags = BandDiags::new(len1, len2, band);
    let width = diags.width;
    // A slot spans rows 0..=len1 and one past, for the sentinel below hi.
    let slot = len1 + 2;

    if HOMO {
        homopolymer_mask_into(s1, &mut buf.homo1);
        homopolymer_mask_into(s2, &mut buf.homo2);
    }
    if buf.d32.len() < 3 * slot {
        buf.d32.resize(3 * slot, 0);
    }
    reset_pointers(&mut buf.p32, diags.cells());
    {
        let homo1: &[bool] = if HOMO { &buf.homo1[..len1] } else { &[] };
        let homo2: &[bool] = if HOMO { &buf.homo2[..len2] } else { &[] };
        // Gap cost of consuming s1[i - 1] (up) or s2[j - 1] (left).
        let g1 = |i: usize| {
            if HOMO && homo1[i - 1] {
                homo_gap_p
            } else {
                gap_p
            }
        };
        let g2 = |j: usize| {
            if HOMO && homo2[j - 1] {
                homo_gap_p
            } else {
                gap_p
            }
        };
        let p = &mut buf.p32[..diags.cells()];
        // Slots in DP order, `[d - 2, d - 1, d]`; rotating left by one after
        // each anti-diagonal relabels them for the next.
        let (sa, rest) = buf.d32[..3 * slot].split_at_mut(slot);
        let (sb, sc) = rest.split_at_mut(slot);
        let mut slots: [&mut [i32]; 3] = [sa, sb, sc];

        // Anti-diagonal 0 is the origin. No cell reads its sentinels: the
        // first interior cell, (1, 1), reads only its (0, 0) diagonal.
        slots[1][0] = 0;
        // The leading-gap edges, free or penalised (#289): (0, d) and (d, 0).
        let (mut top, mut side) = (0i32, 0i32);
        for d in 1..=len1 + len2 {
            if !begin_free {
                if d <= len2 {
                    top += g2(d);
                }
                if d <= len1 {
                    side += g1(d);
                }
            }
            let (lo, hi) = (diags.lo(d), diags.hi(d));
            let [prev2, prev, cur] = &mut slots;
            if lo == 0 {
                cur[0] = top;
            }
            if hi == d {
                cur[d] = side;
            }
            let prow = &mut p[d * width..(d + 1) * width];
            // Interior cells, i in a..=b. The two end-free cells, the last
            // column (j == len2, up is free) at i == a and the last row
            // (i == len1, left is free) at i == b, are taken apart so the run
            // between them has uniform penalties.
            let a = lo.max(1);
            let b = hi.min(d - 1);
            if a <= b {
                let first_free = end_free && d - a == len2;
                let last_free = end_free && b == len1;
                let edge_cell = |i: usize, prev: &[i32], prev2: &[i32]| {
                    let j = d - i;
                    let left = if end_free && i == len1 {
                        prev[i]
                    } else {
                        prev[i] + g2(j)
                    };
                    let up = if end_free && j == len2 {
                        prev[i - 1]
                    } else {
                        prev[i - 1] + g1(i)
                    };
                    let sc = if s1[i - 1] == s2[j - 1] {
                        match_score
                    } else {
                        mismatch
                    };
                    nw_cell(up, left, prev2[i - 1] + sc)
                };
                if first_free {
                    (cur[a], prow[a - lo]) = edge_cell(a, prev, prev2);
                }
                if last_free && (b != a || !first_free) {
                    (cur[b], prow[b - lo]) = edge_cell(b, prev, prev2);
                }
                let ra = a + first_free as usize;
                let rb = b - last_free as usize;
                if ra <= rb {
                    // Cell i reads up = prev[i - 1], left = prev[i] and
                    // diagonal = prev2[i - 1]; s1 runs forward and s2 backward
                    // along the anti-diagonal.
                    let n = rb + 1 - ra;
                    let ups = &prev[ra - 1..ra - 1 + n];
                    let lefts = &prev[ra..ra + n];
                    let diag_in = &prev2[ra - 1..ra - 1 + n];
                    let a1 = &s1[ra - 1..ra - 1 + n];
                    let b2 = &s2[d - rb - 1..d - rb - 1 + n];
                    let out = &mut cur[ra..ra + n];
                    let pout = &mut prow[ra - lo..ra - lo + n];
                    for k in 0..n {
                        let i = ra + k;
                        let sc = if a1[k] == b2[n - 1 - k] {
                            match_score
                        } else {
                            mismatch
                        };
                        (out[k], pout[k]) =
                            nw_cell(ups[k] + g1(i), lefts[k] + g2(d - i), diag_in[k] + sc);
                    }
                }
            }
            // Out-of-band neighbours the next anti-diagonal reads: up of its
            // first cell and left of its last.
            if lo >= 1 {
                cur[lo - 1] = BAND_SENTINEL;
            }
            if hi < len1 {
                cur[hi + 1] = BAND_SENTINEL;
            }
            slots.rotate_left(1);
        }
    }
    let p = &buf.p32[..diags.cells()];
    traceback_into(
        |i, j| diags.pointer(p, i, j),
        s1,
        s2,
        &mut buf.al0,
        &mut buf.al1,
    );
}

// ---------------------------------------------------------------------------
// Affine-gap NW (Gotoh), opt-in via --gap-open-p (#309)
// ---------------------------------------------------------------------------

/// Long-read guard: the vectorized kernels use i16 DP tables. With the default
/// DADA2 scoring (match=5, mismatch=-4, gap_p=-8) cumulative scores can
/// approach ±8·N, so longer inputs take the i32 path before overflow can
/// distort the optimum. 3500 bp leaves ~10% headroom in i16 range.
pub(crate) const VECTORIZED_MAX_LEN: usize = 3500;

/// Score floor for cells outside the band or unreachable states. Far enough
/// from `i32::MIN` that adding any penalty cannot wrap.
const AFF_NEG: i32 = i32::MIN / 4;

/// NW with affine gaps under `p`'s scoring, band and end model: the dispatch
/// target for `gap_open_p != 0`, and the WFA backend's fallback for capped pairs.
pub(crate) fn align_nw_affine_with_buf(
    s1: &[u8],
    s2: &[u8],
    p: &AlignParams,
    buf: &mut AlignBuffers,
) {
    let (lb, rb) = if p.band >= 0 {
        let (l, r) = band_adjust(s1.len(), s2.len(), p.band);
        (l as usize, r as usize)
    } else {
        (s1.len(), s2.len())
    };
    let vectorized = p.vectorized
        && s1.len().max(s2.len()) <= VECTORIZED_MAX_LEN
        && affine16_fits(
            s1.len(),
            s2.len(),
            lb,
            rb,
            p.match_score,
            p.mismatch,
            p.gap_p,
            p.gap_open_p,
        );
    let kernel = if vectorized {
        align_affine_vectorized_with_buf
    } else {
        align_affine_with_buf
    };
    kernel(
        s1,
        s2,
        p.match_score,
        p.mismatch,
        p.gap_p,
        p.gap_open_p,
        p.band,
        p.end_model,
        buf,
    );
}

/// Resolve `--gap-open-p`: a positive value means the same penalty, as for
/// `--gap-p`. Affine gaps have no homopolymer variant, so a distinct
/// `--homo-gap-p` is rejected rather than silently ignored.
pub fn resolve_gap_open_p(gap_open_p: i32, gap_p: i32, homo_gap_p: i32) -> std::io::Result<i32> {
    let gap_open_p = -gap_open_p.abs();
    if gap_open_p != 0 && homo_gap_p != gap_p {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "--gap-open-p (affine gaps) cannot be combined with a --homo-gap-p \
             different from --gap-p",
        ));
    }
    Ok(gap_open_p)
}

/// Traceback byte of the affine kernels: bits 0-1 give the source of H
/// (1 diagonal, 2 E, 3 F); the flags say whether E or F at this cell extended
/// a gap rather than opening one. Shared with the vectorized kernel so both
/// trace back through the same code.
const AFF_H_MASK: u8 = 3;
const AFF_E_EXT: u8 = 4;
const AFF_F_EXT: u8 = 8;

/// Banded Needleman-Wunsch with affine gaps (Gotoh): a gap of length `L` costs
/// `gap_open_p + L * gap_p`, both `<= 0`. States are H (ends in a match or
/// mismatch, or the best of all three), E (gap in `s1`, consuming `s2`) and F
/// (gap in `s2`, consuming `s1`). Ends follow `ends` as in
/// [`align_ends_with_buf`]: a free end costs nothing, opening included.
///
/// Ties: H prefers F, then E, then the diagonal, as the linear kernels do; E
/// and F prefer extending a gap to opening one, which keeps gaps contiguous.
/// The vectorized kernel follows the same rules and must match this one.
#[allow(clippy::too_many_arguments)]
pub fn align_affine_with_buf(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    gap_open_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    let (begin_free, end_free) = ends.free_ends();
    let len1 = s1.len();
    let len2 = s2.len();
    let ncol = len2 + 1;
    let (lband, rband) = band_adjust(len1, len2, band);
    let edge = |n: usize| {
        if begin_free {
            0
        } else {
            gap_open_p + n as i32 * gap_p
        }
    };

    let rows = BandRows::new(len1, len2, band);
    let stride = rows.stride;
    reset_pointers(&mut buf.p32, rows.cells(len1));
    reset_buf(&mut buf.aff_h, ncol + 1, AFF_NEG);
    reset_buf(&mut buf.aff_f, ncol + 1, AFF_NEG);
    {
        // Traceback pointers in the band only (#21); the edges are implicit.
        let p = &mut buf.p32[..rows.cells(len1)];
        // In-place rows: before row i they hold row i-1, after it row i.
        let h = &mut buf.aff_h[..ncol + 1];
        let f = &mut buf.aff_f[..ncol + 1];

        // Row 0: leading gaps in s1 (E state).
        h[0] = 0;
        let r0 = if band >= 0 {
            (rband.max(0) as usize).min(len2)
        } else {
            len2
        };
        for (j, hj) in h.iter_mut().enumerate().take(r0 + 1).skip(1) {
            *hj = edge(j);
        }

        for i in 1..=len1 {
            let (l, r) = if band >= 0 {
                (
                    (i as i32 - lband).max(1) as usize,
                    (i as i32 + rband).min(len2 as i32) as usize,
                )
            } else {
                (1, len2)
            };
            let lo = rows.lo(i);
            let prow = &mut p[i * stride..(i + 1) * stride];
            // Column l-1 of this row: the leading-gap edge while column 0 is
            // inside the band (j - i >= -lband), otherwise outside it.
            let mut diag = h[l - 1];
            let left_val = if l == 1 && (band < 0 || i as i32 <= lband) {
                edge(i)
            } else {
                AFF_NEG
            };
            h[l - 1] = left_val;
            f[l - 1] = left_val;
            let mut h_left = left_val;
            let mut e = AFF_NEG;
            let last_row = i == len1;
            for j in l..=r {
                let up = h[j];
                // E: gap in s1 (move left). Free in the last row if the end is free.
                let (e_open, e_ext) = if end_free && last_row {
                    (h_left, e)
                } else {
                    (h_left + gap_open_p + gap_p, e + gap_p)
                };
                let (e_new, e_flag) = if e_ext >= e_open {
                    (e_ext, AFF_E_EXT)
                } else {
                    (e_open, 0)
                };
                // F: gap in s2 (move up). Free in the last column if the end is free.
                let (f_open, f_ext) = if end_free && j == len2 {
                    (up, f[j])
                } else {
                    (up + gap_open_p + gap_p, f[j] + gap_p)
                };
                let (f_new, f_flag) = if f_ext >= f_open {
                    (f_ext, AFF_F_EXT)
                } else {
                    (f_open, 0)
                };
                let d = diag
                    + if s1[i - 1] == s2[j - 1] {
                        match_score
                    } else {
                        mismatch
                    };
                let (h_new, src) = if f_new >= d && f_new >= e_new {
                    (f_new, 3)
                } else if e_new >= d {
                    (e_new, 2)
                } else {
                    (d, 1)
                };
                prow[j + 1 - lo] = src | e_flag | f_flag;
                diag = up;
                h[j] = h_new;
                f[j] = f_new;
                h_left = h_new;
                e = e_new;
            }
            // The next row reads `up` one column further right.
            if r < len2 {
                h[r + 1] = AFF_NEG;
                f[r + 1] = AFF_NEG;
            }
        }
    }
    let p = &buf.p32[..rows.cells(len1)];
    affine_traceback_into(
        |i, j| {
            if i == 0 {
                2 | if j > 1 { AFF_E_EXT } else { 0 }
            } else if j == 0 {
                3 | if i > 1 { AFF_F_EXT } else { 0 }
            } else if rows.contains(i, j) {
                p[i * stride + rows.off(i, j)]
            } else {
                0
            }
        },
        s1,
        s2,
        &mut buf.al0,
        &mut buf.al1,
    );
}

/// Score floor of the `i16` affine kernel. Real cell scores stay above
/// [`AFF16_REAL_MIN`] (checked per pair by [`affine16_fits`]), so a floor-derived
/// value never wins a comparison, exactly as `AFF_NEG` never does in the scalar
/// kernel; saturating adds keep it from wrapping.
const AFF16_NEG: i16 = -30000;
const AFF16_REAL_MIN: i32 = -28000;

/// Whether every in-band score of this pair fits the `i16` kernel. Each in-band
/// cell `(i, j)` is reached by `min(i, j)` diagonal steps and one gap run of
/// `|i - j| <= max(lband, rband)` columns (plus a leading edge gap when
/// penalised), which bounds its score from below; matches bound it from above.
#[allow(clippy::too_many_arguments)]
fn affine16_fits(
    len1: usize,
    len2: usize,
    lband: usize,
    rband: usize,
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    gap_open_p: i32,
) -> bool {
    let n = len1.min(len2) as i64;
    let w = lband.max(rband) as i64;
    let worst_cell = mismatch.min(0).abs().max(match_score.min(0).abs()) as i64;
    let gap_run = gap_open_p.abs() as i64 + gap_p.abs() as i64 * w;
    let low = worst_cell * n + 2 * gap_run;
    let high = match_score.max(0) as i64 * n;
    -low > AFF16_REAL_MIN as i64 && high < i16::MAX as i64 - 1000
}

/// One cell of the affine recurrence, shared by the vectorized kernel's lanes and
/// its free-end fix-ups so both resolve ties identically (and as
/// [`align_affine_with_buf`] does). `eo`/`ee` are the costs of opening and
/// extending E, `fo`/`fe` of F; a free end passes zeros. Returns `(h, e, f, ptr)`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn aff_cell16(
    hl: i16,
    el: i16,
    hu: i16,
    fu: i16,
    hd: i16,
    sc: i16,
    eo: i16,
    ee: i16,
    fo: i16,
    fe: i16,
) -> (i16, i16, i16, u8) {
    let e_open = hl.saturating_add(eo);
    let e_ext = el.saturating_add(ee);
    let e_is_ext = e_ext >= e_open;
    let e = if e_is_ext { e_ext } else { e_open };
    let f_open = hu.saturating_add(fo);
    let f_ext = fu.saturating_add(fe);
    let f_is_ext = f_ext >= f_open;
    let f = if f_is_ext { f_ext } else { f_open };
    let d = hd.saturating_add(sc);
    // F over E over the diagonal on ties, as in the scalar kernel.
    let f_wins = f >= e;
    let gap = if f_wins { f } else { e };
    let gap_src = if f_wins { 3u8 } else { 2u8 };
    let (h, src) = if gap >= d { (gap, gap_src) } else { (d, 1u8) };
    let ptr = src | if e_is_ext { AFF_E_EXT } else { 0 } | if f_is_ext { AFF_F_EXT } else { 0 };
    (h, e, f, ptr)
}

/// Inputs of one anti-diagonal's lanes, all of the same length.
struct AffLanesIn<'a> {
    hl: &'a [i16],
    el: &'a [i16],
    hu: &'a [i16],
    fu: &'a [i16],
    hd: &'a [i16],
    a: &'a [u8],
    b: &'a [u8],
}

/// The lanes of one anti-diagonal. A separate function so the output slices
/// arrive as `&mut` parameters, which LLVM knows cannot alias the inputs; inline,
/// it guards each vectorized run with overlap checks that cost more than the
/// lanes on a band-32 anti-diagonal. `k = [match, mismatch, open+extend, extend]`.
///
/// Runs the AVX2 build when [`crate::simd::avx2`] allows it (issue #336).
#[inline(never)]
fn aff_lanes16(
    i: AffLanesIn,
    ho: &mut [i16],
    eo: &mut [i16],
    fo: &mut [i16],
    po: &mut [u8],
    k: [i16; 4],
) {
    #[cfg(target_arch = "x86_64")]
    if crate::simd::avx2() {
        // SAFETY: `simd::avx2` is true only when the CPU has AVX2.
        unsafe { aff_lanes16_avx2(i, ho, eo, fo, po, k) };
        return;
    }
    aff_lanes16_body(i, ho, eo, fo, po, k);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline(never)]
fn aff_lanes16_avx2(
    i: AffLanesIn,
    ho: &mut [i16],
    eo: &mut [i16],
    fo: &mut [i16],
    po: &mut [u8],
    k: [i16; 4],
) {
    aff_lanes16_body(i, ho, eo, fo, po, k);
}

#[inline(always)]
fn aff_lanes16_body(
    i: AffLanesIn,
    ho: &mut [i16],
    eo: &mut [i16],
    fo: &mut [i16],
    po: &mut [u8],
    k: [i16; 4],
) {
    let n = ho.len();
    let [m, mm, og, g] = k;
    let (hl, el, hu, fu, hd, a, b) = (
        &i.hl[..n],
        &i.el[..n],
        &i.hu[..n],
        &i.fu[..n],
        &i.hd[..n],
        &i.a[..n],
        &i.b[..n],
    );
    let (eo, fo, po) = (&mut eo[..n], &mut fo[..n], &mut po[..n]);
    for x in 0..n {
        let sc = if a[x] == b[x] { m } else { mm };
        let (hv, ev, fv, pv) = aff_cell16(hl[x], el[x], hu[x], fu[x], hd[x], sc, og, g, og, g);
        ho[x] = hv;
        eo[x] = ev;
        fo[x] = fv;
        po[x] = pv;
    }
}

/// [`align_affine_with_buf`] over anti-diagonals with `i16` scores: same
/// alignments, byte for byte (`affine_vectorized_matches_scalar`).
///
/// Anti-diagonal `d = i + j` holds the band's cells by offset `k = j - i` at slot
/// `t = (k + lband - par) / 2`, `par = (d + lband) % 2`. A cell's neighbours are
/// then fixed slot offsets into the previous two anti-diagonals (diagonal: `d-2`,
/// `t`; up: `d-1`, `t + par`; left: `d-1`, `t + par - 1`), so each anti-diagonal is
/// one contiguous, dependency-free loop. Slots carry one pad on each side.
/// Callers check [`affine16_fits`] first.
#[allow(clippy::too_many_arguments)]
pub fn align_affine_vectorized_with_buf(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    gap_open_p: i32,
    band: i32,
    ends: EndModel,
    buf: &mut AlignBuffers,
) {
    let (begin_free, end_free) = ends.free_ends();
    let (len1, len2) = (s1.len(), s2.len());
    let (lb, rb) = if band >= 0 {
        let (l, r) = band_adjust(len1, len2, band);
        (l as usize, r as usize)
    } else {
        (len1, len2)
    };
    let nslot = (lb + rb) / 2 + 1;
    let width = nslot + 2;
    let ndiag = len1 + len2 + 1;
    let (m, mm, g, og) = (
        match_score as i16,
        mismatch as i16,
        gap_p as i16,
        (gap_open_p + gap_p) as i16,
    );
    let edge = |n: usize| -> i16 {
        if begin_free {
            0
        } else {
            (gap_open_p + n as i32 * gap_p) as i16
        }
    };

    // Every pointer slot is written below, so the matrix is not cleared.
    if buf.p8.len() < ndiag * nslot {
        buf.p8.resize(ndiag * nslot, 0);
    }
    // Both sequences padded by `pad` on each side and s1 reversed, so every
    // anti-diagonal reads one full-width slice of each, in range or not.
    let pad = lb + rb + 4;
    buf.aff_s1r.clear();
    buf.aff_s1r.resize(pad, 0);
    buf.aff_s1r.extend(s1.iter().rev());
    buf.aff_s1r.resize(len1 + 2 * pad, 0);
    buf.aff_s2p.clear();
    buf.aff_s2p.resize(pad, 0);
    buf.aff_s2p.extend_from_slice(s2);
    buf.aff_s2p.resize(len2 + 2 * pad, 0);
    let mut h = std::mem::take(&mut buf.aff_h16);
    let mut e = std::mem::take(&mut buf.aff_e16);
    let mut f = std::mem::take(&mut buf.aff_f16);
    for v in h.iter_mut().chain(e.iter_mut()).chain(f.iter_mut()) {
        reset_buf(v, width, AFF16_NEG);
    }
    {
        let p = &mut buf.p8[..ndiag * nslot];
        let (s1r, s2p) = (&buf.aff_s1r[..], &buf.aff_s2p[..]);
        let (lbi, padi) = (lb as isize, pad as isize);
        for d in 0..ndiag {
            let di = d as isize;
            let par = (d + lb) % 2;
            let base = -lbi + par as isize;
            let slot = |k: isize| ((k - base) / 2) as usize;
            // h/e/f are [row d-2, d-1, d] / [d-1, d] / [d-1, d].
            let [h0, h1, h2] = &mut h;
            let [e0, e1] = &mut e;
            let [f0, f1] = &mut f;
            let prow = &mut p[d * nslot..(d + 1) * nslot];

            // Every slot, in a fixed-width loop: slot t is cell
            // (i_top - t, j_top + t). Slots that are not interior cells are
            // overwritten below.
            let i_top = (di - base) / 2;
            let j_top = (di + base) / 2;
            let xa = (len1 as isize - i_top + padi) as usize;
            let xb = (j_top - 1 + padi) as usize;
            aff_lanes16(
                AffLanesIn {
                    hl: &h1[par..par + nslot],
                    el: &e0[par..par + nslot],
                    hu: &h1[par + 1..par + 1 + nslot],
                    fu: &f0[par + 1..par + 1 + nslot],
                    hd: &h0[1..1 + nslot],
                    a: &s1r[xa..xa + nslot],
                    b: &s2p[xb..xb + nslot],
                },
                &mut h2[1..1 + nslot],
                &mut e1[1..1 + nslot],
                &mut f1[1..1 + nslot],
                prow,
                [m, mm, og, g],
            );

            // Interior cells (i, j >= 1) on this anti-diagonal: slots [lo, hi).
            let (lo, hi) = if d >= 2 {
                let mut kmin = (-lbi).max(-(di - 2)).max(di - 2 * len1 as isize);
                let mut kmax = (rb as isize).min(di - 2).min(2 * len2 as isize - di);
                if (kmin - base).rem_euclid(2) == 1 {
                    kmin += 1;
                }
                if (kmax - base).rem_euclid(2) == 1 {
                    kmax -= 1;
                }
                if kmin <= kmax {
                    (slot(kmin), slot(kmax) + 1)
                } else {
                    (0, 0)
                }
            } else {
                (0, 0)
            };
            for t in (0..lo).chain(hi..nslot) {
                h2[t + 1] = AFF16_NEG;
                e1[t + 1] = AFF16_NEG;
                f1[t + 1] = AFF16_NEG;
            }

            // Edges: row 0 (gap in s1) and column 0 (gap in s2), when in band.
            if d == 0 {
                h2[slot(0) + 1] = 0;
            } else {
                if d <= len2 && d <= rb {
                    let t = slot(di);
                    h2[t + 1] = edge(d);
                    prow[t] = 2 | if d > 1 { AFF_E_EXT } else { 0 };
                }
                if d <= len1 && d <= lb {
                    let t = slot(-di);
                    h2[t + 1] = edge(d);
                    prow[t] = 3 | if d > 1 { AFF_F_EXT } else { 0 };
                }
            }

            // Free trailing ends: E costs nothing in the last row, F in the last
            // column. At most two cells per anti-diagonal.
            if end_free && lo < hi {
                for k in [di - 2 * len1 as isize, 2 * len2 as isize - di] {
                    let t = slot(k);
                    if (k - base).rem_euclid(2) != 0 || k < base || t < lo || t >= hi {
                        continue;
                    }
                    let (i, j) = (((di - k) / 2) as usize, ((di + k) / 2) as usize);
                    let (eo, ee) = if i == len1 { (0, 0) } else { (og, g) };
                    let (fo, fe) = if j == len2 { (0, 0) } else { (og, g) };
                    let sc = if s1[i - 1] == s2[j - 1] { m } else { mm };
                    let (hv, ev, fv, pv) = aff_cell16(
                        h1[t + par],
                        e0[t + par],
                        h1[t + par + 1],
                        f0[t + par + 1],
                        h0[t + 1],
                        sc,
                        eo,
                        ee,
                        fo,
                        fe,
                    );
                    h2[t + 1] = hv;
                    e1[t + 1] = ev;
                    f1[t + 1] = fv;
                    prow[t] = pv;
                }
            }
            h.rotate_left(1);
            e.rotate_left(1);
            f.rotate_left(1);
        }
    }
    buf.aff_h16 = h;
    buf.aff_e16 = e;
    buf.aff_f16 = f;
    let p = &buf.p8[..ndiag * nslot];
    affine_traceback_into(
        |i, j| {
            let d = i + j;
            let par = (d + lb) % 2;
            let t = ((j as isize - i as isize) + lb as isize - par as isize) / 2;
            p[d * nslot + t as usize]
        },
        s1,
        s2,
        &mut buf.al0,
        &mut buf.al1,
    );
}

/// Trace back an affine alignment from the packed pointers (see
/// [`AFF_H_MASK`]), starting in H at the bottom-right cell.
fn affine_traceback_into(
    ptr: impl Fn(usize, usize) -> u8,
    s1: &[u8],
    s2: &[u8],
    al0: &mut Vec<u8>,
    al1: &mut Vec<u8>,
) {
    #[derive(Clone, Copy, PartialEq)]
    enum State {
        H,
        E,
        F,
    }
    al0.clear();
    al1.clear();
    al0.reserve(s1.len() + s2.len());
    al1.reserve(s1.len() + s2.len());
    let (mut i, mut j) = (s1.len(), s2.len());
    let mut state = State::H;
    while i > 0 || j > 0 {
        let v = ptr(i, j);
        match state {
            State::H => match v & AFF_H_MASK {
                1 => {
                    al0.push(s1[i - 1]);
                    al1.push(s2[j - 1]);
                    i -= 1;
                    j -= 1;
                }
                2 => state = State::E,
                3 => state = State::F,
                _ => panic!("affine traceback: invalid pointer {v} at ({i},{j})"),
            },
            State::E => {
                al0.push(b'-');
                al1.push(s2[j - 1]);
                j -= 1;
                if v & AFF_E_EXT == 0 {
                    state = State::H;
                }
            }
            State::F => {
                al0.push(s1[i - 1]);
                al1.push(b'-');
                i -= 1;
                if v & AFF_F_EXT == 0 {
                    state = State::H;
                }
            }
        }
    }
    al0.reverse();
    al1.reverse();
}

// ---------------------------------------------------------------------------
// Homopolymer-aware end-gap-free NW
// ---------------------------------------------------------------------------

/// Banded end-gap-free NW with position-specific homopolymer gap penalties.
///
/// Gaps inside homopolymer runs (length ≥ 3) use `homo_gap_p` instead of
/// `gap_p`.  Equivalent to C++ `nwalign_endsfree_homo`.
#[allow(dead_code)]
pub fn align_endsfree_homo(s1: &[u8], s2: &[u8], params: &AlignParams) -> [Vec<u8>; 2] {
    let mut buf = AlignBuffers::new();
    align_endsfree_homo_with_buf(s1, s2, params, &mut buf);
    [std::mem::take(&mut buf.al0), std::mem::take(&mut buf.al1)]
}

/// Buffer-reusing variant of [`align_endsfree_homo`]. Fills `buf.al0`/`buf.al1`.
pub fn align_endsfree_homo_with_buf(
    s1: &[u8],
    s2: &[u8],
    params: &AlignParams,
    buf: &mut AlignBuffers,
) {
    align_linear_antidiag::<true>(
        s1,
        s2,
        params.match_score,
        params.mismatch,
        params.gap_p,
        params.homo_gap_p,
        params.band,
        params.end_model,
        buf,
    );
}

// ---------------------------------------------------------------------------
// Standard (non-ends-free) NW — not used in core DADA2, included for parity
// ---------------------------------------------------------------------------

/// Standard banded Needleman-Wunsch (edge gaps are penalised).
/// Not used in the core DADA2 algorithm.  Equivalent to C++ `nwalign`.
#[allow(dead_code)]
pub fn align_standard(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    band: i32,
) -> [Vec<u8>; 2] {
    let mut buf = AlignBuffers::new();
    align_standard_with_buf(s1, s2, match_score, mismatch, gap_p, band, &mut buf);
    [std::mem::take(&mut buf.al0), std::mem::take(&mut buf.al1)]
}

/// Buffer-reusing variant of [`align_standard`]. Fills `buf.al0`/`buf.al1`.
#[allow(dead_code)]
pub fn align_standard_with_buf(
    s1: &[u8],
    s2: &[u8],
    match_score: i32,
    mismatch: i32,
    gap_p: i32,
    band: i32,
    buf: &mut AlignBuffers,
) {
    align_ends_with_buf(
        s1,
        s2,
        match_score,
        mismatch,
        gap_p,
        band,
        EndModel::Global,
        buf,
    );
}

// ---------------------------------------------------------------------------
// Gapless alignment
// ---------------------------------------------------------------------------

/// Position-by-position alignment without gaps.
/// Shorter sequence is padded with gaps on the right.
/// Equivalent to C++ `nwalign_gapless`.
#[allow(dead_code)]
pub fn align_gapless(s1: &[u8], s2: &[u8]) -> [Vec<u8>; 2] {
    let mut buf = AlignBuffers::new();
    align_gapless_with_buf(s1, s2, &mut buf);
    [std::mem::take(&mut buf.al0), std::mem::take(&mut buf.al1)]
}

/// Buffer-reusing variant of [`align_gapless`]. Fills `buf.al0`/`buf.al1`.
pub fn align_gapless_with_buf(s1: &[u8], s2: &[u8], buf: &mut AlignBuffers) {
    let len = s1.len().max(s2.len());
    buf.al0.clear();
    buf.al1.clear();
    buf.al0.reserve(len);
    buf.al1.reserve(len);
    for i in 0..len {
        buf.al0.push(if i < s1.len() { s1[i] } else { b'-' });
        buf.al1.push(if i < s2.len() { s2[i] } else { b'-' });
    }
}

// ---------------------------------------------------------------------------
// Vectorized (diagonal-banded) NW  — port of nwalign_vectorized2
// ---------------------------------------------------------------------------

/// DP inner loop with `up ≥ left ≥ diag` tie-breaking precedence.
/// Equivalent to C++ `dploop_vec`. Always inlined, so it is compiled with the
/// features of the entry that calls it (see [`crate::simd`]).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn dploop(
    d: &mut [i16],
    p: &mut [u8],
    d_prev: &[i16],
    diag_buf: &[i16],
    left_off: usize,
    up_off: usize,
    out_off: usize,
    col_min: usize,
    n: usize,
    gap_p: i16,
    swap: bool,
) {
    // Bind exact-length subslices up front so the per-cell accesses below
    // carry no bounds checks: the single range-slice panics at most once
    // (before the loop), then the zipped iterators are checkless. This is
    // what lets LLVM auto-vectorize — computed-offset indexing inside the
    // loop (`d_prev[left_off + k]`) inserts a panic branch per access that
    // blocks the vectorizer.
    let left = &d_prev[left_off..left_off + n];
    let up = &d_prev[up_off..up_off + n];
    let diag = &diag_buf[col_min..col_min + n];
    let d_out = &mut d[out_off..out_off + n];
    let p_out = &mut p[out_off..out_off + n];

    // `saturating_add` instead of plain `+` so that at-or-beyond i16 range
    // (long reads, ~>4kbp at default scoring) scores pin to the bounds
    // deterministically rather than wrapping; the outer length guard in
    // raw_align still routes truly long inputs to the i32 path. The LLVM
    // auto-vectorizer lowers saturating i16 adds to `paddsw`/`psubsw`.
    //
    // The `swap` precedence is loop-invariant, so it selects one of two
    // branch-free loop bodies rather than being tested per cell (matches the
    // C++ `dploop_vec` / `dploop_vec_swap` split). Diag wins only when it is
    // strictly greater, preserving the original `entry >= diag` tie-break.
    if swap {
        // precedence: left ≥ up ≥ diag
        for ((((o, pp), &l), &u), &dg) in d_out
            .iter_mut()
            .zip(p_out.iter_mut())
            .zip(left)
            .zip(up)
            .zip(diag)
        {
            let l = l.saturating_add(gap_p);
            let u = u.saturating_add(gap_p);
            let (mut entry, mut pentry) = if l >= u { (l, 2u8) } else { (u, 3u8) };
            if dg > entry {
                entry = dg;
                pentry = 1u8;
            }
            *o = entry;
            *pp = pentry;
        }
    } else {
        // precedence: up ≥ left ≥ diag
        for ((((o, pp), &l), &u), &dg) in d_out
            .iter_mut()
            .zip(p_out.iter_mut())
            .zip(left)
            .zip(up)
            .zip(diag)
        {
            let l = l.saturating_add(gap_p);
            let u = u.saturating_add(gap_p);
            let (mut entry, mut pentry) = if u >= l { (u, 3u8) } else { (l, 2u8) };
            if dg > entry {
                entry = dg;
                pentry = 1u8;
            }
            *o = entry;
            *pp = pentry;
        }
    }
}

/// Cache-friendly diagonal-banded Needleman-Wunsch using `i16` DP tables.
///
/// Processes anti-diagonals (i+j = constant) left to right, giving sequential
/// memory access patterns that auto-vectorise with LLVM. `begin_gap_p` and
/// `end_gap_p` score leading and trailing gaps: `0` is ends-free, `gap_p` is
/// standard NW (see [`VectorizedAlignScores`]).
/// Equivalent to C++ `nwalign_vectorized2`.
#[allow(dead_code)]
pub fn align_vectorized(
    s1_in: &[u8],
    s2_in: &[u8],
    scores: &VectorizedAlignScores,
) -> [Vec<u8>; 2] {
    let mut buf = AlignBuffers::new();
    align_vectorized_with_buf(s1_in, s2_in, scores, &mut buf);
    [std::mem::take(&mut buf.al0), std::mem::take(&mut buf.al1)]
}

/// Buffer-reusing variant of [`align_vectorized`]. Fills `buf.al0`/`buf.al1`
/// in the order of the original `s1_in`/`s2_in` inputs (internal swap is
/// undone before returning).
///
/// Runs the AVX2 build of the kernel when [`crate::simd::avx2`] allows it
/// (issue #336); the output is identical either way.
pub fn align_vectorized_with_buf(
    s1_in: &[u8],
    s2_in: &[u8],
    scores: &VectorizedAlignScores,
    buf: &mut AlignBuffers,
) {
    #[cfg(target_arch = "x86_64")]
    if crate::simd::avx2() {
        // SAFETY: `simd::avx2` is true only when the CPU has AVX2.
        unsafe { align_vectorized_avx2(s1_in, s2_in, scores, buf) };
        return;
    }
    align_vectorized_body(s1_in, s2_in, scores, buf);
}

/// [`align_vectorized_with_buf`] compiled for the baseline target, whatever
/// the host supports. For the variant tests and benches.
pub fn align_vectorized_baseline(
    s1_in: &[u8],
    s2_in: &[u8],
    scores: &VectorizedAlignScores,
    buf: &mut AlignBuffers,
) {
    align_vectorized_body(s1_in, s2_in, scores, buf);
}

/// [`align_vectorized_with_buf`] compiled with AVX2.
///
/// # Safety
/// The CPU must support AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub unsafe fn align_vectorized_avx2(
    s1_in: &[u8],
    s2_in: &[u8],
    scores: &VectorizedAlignScores,
    buf: &mut AlignBuffers,
) {
    align_vectorized_body(s1_in, s2_in, scores, buf);
}

#[inline(always)]
fn align_vectorized_body(
    s1_in: &[u8],
    s2_in: &[u8],
    scores: &VectorizedAlignScores,
    buf: &mut AlignBuffers,
) {
    let VectorizedAlignScores {
        match_score,
        mismatch,
        gap_p,
        begin_gap_p,
        end_gap_p,
        band,
    } = *scores;
    // Ensure s1 is the shorter sequence; record whether we swapped.
    let swap = s1_in.len() > s2_in.len();
    let (s1, s2) = if swap { (s2_in, s1_in) } else { (s1_in, s2_in) };
    let len1 = s1.len();
    let len2 = s2.len();

    let band = if band < 0 { len2 as i32 } else { band };
    let band_usize = band as usize;

    // Compressed matrix dimensions (diagonal layout).
    // Column index for original cell (i,j): (2*start_col + j - i) / 2
    let start_col = 1 + band_usize.min(len1).div_ceil(2);
    let ncol = 2 + start_col + (band_usize + len2 - len1).min(len2) / 2;
    let nrow = len1 + len2 + 1;

    // The `d` score matrix is a **3-row rolling buffer**, not the full
    // `ncol × nrow` matrix (issue #127). The DP recurrence for anti-diagonal
    // `row` reads only rows `row-1` (left/up) and `row-2` (diag), and the
    // traceback below reads `p` alone and never touches `d` — so every `d` row
    // older than two is write-only. Keeping the full matrix cost 4 of the 6
    // bytes of memory traffic per DP cell (a zeroing pass plus the write, over
    // `i16` scores) for data that is never read back; on a 1.5 kbp HiFi pair at
    // band 32 that is a 199 KB per-alignment allocation retired down to 210 B.
    //
    // `p` stays full-size: the traceback genuinely needs every pointer.
    //
    // Dropping the `d` zeroing pass is safe because no cell is read before it
    // is written. Within a row, `dploop` writes exactly `[col_min, col_max]`;
    // the only cells outside that range which the next two rows read are
    // `col_min-1` and `col_max+1`, and each of those is *always* either an
    // edge-fill cell (while the ends-free edges are still active) or one of the
    // four sentinel columns `{0, 1, ncol-2, ncol-1}`. Both are rewritten for
    // every row below, which the rolling buffer requires in any case since the
    // slot carries stale values from three rows back.
    const DROWS: usize = 3;
    reset_buf(&mut buf.d16, ncol * DROWS, 0i16);
    // Still zeroed, unlike the batched kernel's (`reset_pointers`): skipping it
    // made this kernel 7-13% slower on Illumina pairs (M2, L1-sized matrix).
    reset_buf(&mut buf.p8, ncol * nrow, 0u8);
    reset_buf(&mut buf.diag_buf, ncol, 0i16);
    let p = &mut buf.p8[..ncol * nrow];
    let diag_buf = &mut buf.diag_buf[..ncol];

    // Sentinel value for the hard band-boundary columns. Chosen so that
    // fill_val + gap_p doesn't overflow.
    let min_score = mismatch.min(gap_p).min(match_score).min(0);
    let fill_val = i16::MIN.wrapping_sub(min_score);

    // Rolling slots, held in DP order: `[diag (row-2), prev (row-1), cur]`.
    // Rotating left by one after each anti-diagonal re-labels them for the next
    // row (old `prev` → `diag`, old `cur` → `prev`, old `diag` → the slot about
    // to be overwritten), which keeps the three borrows disjoint by position.
    let (d_a, d_rest) = buf.d16[..ncol * DROWS].split_at_mut(ncol);
    let (d_b, d_c) = d_rest.split_at_mut(ncol);
    let mut slots: [&mut [i16]; DROWS] = [d_a, d_b, d_c];

    // Per-row initialisation, applied to `cur` as each anti-diagonal is
    // reached rather than in an up-front pass over the whole matrix.
    // `row_free` is the accumulated ends-free edge score at this row; it is
    // carried incrementally so that saturation matches the original repeated
    // `saturating_add` exactly.
    let left_fill_limit = 1 + band_usize.min(len1);
    let top_fill_limit = 1 + (band_usize + len2 - len1).min(len2);
    // Column of the left/top edge cell at `row`, matching the original
    // decrement-after-even / increment-after-odd walks.
    let left_col = |row: usize| (start_col - 1).saturating_sub((row - 1) / 2);
    let top_col = |row: usize| start_col + row / 2;

    // Rows 0 and 1 are consumed by the first main-loop iteration (row 2), so
    // they are initialised here; rows ≥ 2 are initialised inside the loop.
    for (row, slot) in slots.iter_mut().enumerate().take(2) {
        slot[0] = fill_val;
        slot[1] = fill_val;
        slot[ncol - 2] = fill_val;
        slot[ncol - 1] = fill_val;
        if row == 0 {
            // Starting cell (0,0) in compressed coordinates.
            slot[start_col] = 0;
        } else {
            if row < left_fill_limit {
                slot[left_col(row)] = begin_gap_p;
                p[row * ncol + left_col(row)] = 3;
            }
            if row < top_fill_limit {
                slot[top_col(row)] = begin_gap_p;
                p[row * ncol + top_col(row)] = 2;
            }
        }
    }
    p[start_col] = 0;
    // Edge score for row 1; advanced once per row below.
    let mut row_free = begin_gap_p;

    // Main DP: iterate over anti-diagonals (row = i + j).
    let mut row = 2usize;
    let mut col_min = start_col;
    let mut col_max = start_col;
    let mut i_max = 0i64; // 0-indexed into s1 (decrements along anti-diag)
    let mut j_min = 0usize; // 0-indexed into s2 (increments along anti-diag)
    let mut even = true;
    let mut recalc_left = false;
    let mut recalc_right = false;

    while row <= len1 + len2 {
        let n = col_max - col_min + 1;

        // --- Initialise this row's slot ---
        // The slot still holds row-3's values, so the sentinels and the
        // ends-free edge cells are rewritten here. This replaces the original
        // up-front passes over the full matrix; ordering within the row is
        // preserved (sentinels first, then edge fills, then the DP), which
        // matters where an edge cell lands on a sentinel column.
        row_free = row_free.saturating_add(begin_gap_p);
        {
            let cur = &mut slots[2];
            cur[0] = fill_val;
            cur[1] = fill_val;
            cur[ncol - 2] = fill_val;
            cur[ncol - 1] = fill_val;
            if row < left_fill_limit {
                cur[left_col(row)] = row_free;
                p[row * ncol + left_col(row)] = 3;
            }
            if row < top_fill_limit {
                cur[top_col(row)] = row_free;
                p[row * ncol + top_col(row)] = 2;
            }
        }

        // --- Fill diag_buf for this anti-diagonal ---
        // Cell (i,j) in the original NW matrix uses s1[i-1] vs s2[j-1].
        // Here i_max / j_min are 0-indexed, so s1[i_max] vs s2[j_min].
        //
        // The active band can extend one cell past the valid sequence range at
        // the lower-right corner (equal-length sequences, banded mode).  The
        // C++ reference reads s2[len2] in that case (null-terminator UB).
        // We guard with explicit bounds checks and use fill_val so the sentinel
        // columns in d suppress any influence on the traceback.
        {
            let d_prev2 = &slots[0][col_min..col_min + n];
            let diag_out = &mut diag_buf[col_min..col_min + n];

            // The in-bounds cells of this anti-diagonal form a contiguous range
            // [k_lo, k_hi): `si = i_max - k` in [0, len1) and `sj = j_min + k`
            // in [0, len2). Hoisting that bounds test out of the per-cell loop
            // (computing the range once) lets the hot middle run guard-free with
            // sequential `s1`/`s2` walks — matching R's branchless scalar
            // diag-fill — while staying memory-safe (no null-terminator UB).
            // Cells outside the range take `fill_val`; sentinel `d` columns then
            // suppress any influence on the traceback.
            let k_lo = (i_max - len1 as i64 + 1).clamp(0, n as i64) as usize;
            let k_hi = (i_max + 1)
                .min(len2 as i64 - j_min as i64)
                .clamp(0, n as i64) as usize;
            let k_hi = k_hi.max(k_lo);

            // Boundary cells (si ≥ len1 below k_lo; si < 0 or sj ≥ len2 at/above
            // k_hi): out of range.
            for (dst, &prev) in diag_out[..k_lo].iter_mut().zip(&d_prev2[..k_lo]) {
                *dst = prev.saturating_add(fill_val);
            }
            for (dst, &prev) in diag_out[k_hi..].iter_mut().zip(&d_prev2[k_hi..]) {
                *dst = prev.saturating_add(fill_val);
            }

            // In-bounds middle, guard-free. `s2` is read forward; `s1` in reverse
            // (si decreases as k increases). The slice bounds are provably valid
            // because every k in [k_lo, k_hi) maps to an in-range si/sj.
            if k_lo < k_hi {
                let s1_mid =
                    &s1[(i_max - (k_hi as i64 - 1)) as usize..=(i_max - k_lo as i64) as usize];
                let s2_mid = &s2[j_min + k_lo..j_min + k_hi];
                for (((dst, &prev), &a), &b) in diag_out[k_lo..k_hi]
                    .iter_mut()
                    .zip(&d_prev2[k_lo..k_hi])
                    .zip(s1_mid.iter().rev())
                    .zip(s2_mid.iter())
                {
                    let score = if a == b { match_score } else { mismatch };
                    *dst = prev.saturating_add(score);
                }
            }
        }

        // --- Compute d/p for this row using the previous row ---
        // left  = d[(row-1)*ncol + col_min - even]
        // up    = d[(row-1)*ncol + col_min + 1 - even]
        // out   = d[row*ncol + col_min]
        // Offsets are now *relative to the row*, since each rolling slot is
        // exactly one row wide.
        let even_off = if even { 1 } else { 0 }; // even=true → subtract 1
        let left_off = col_min - even_off;
        let up_off = col_min + 1 - even_off;

        let p_cur = &mut p[row * ncol..row * ncol + ncol];

        // `slots` is held as [diag(row-2), prev(row-1), cur]; destructuring
        // gives the disjoint borrows `dploop` needs.
        let [_, d_prev, d_cur] = &mut slots;
        dploop(
            d_cur, p_cur, d_prev, diag_buf, left_off, up_off, col_min, col_min, n, gap_p, swap,
        );

        // --- Band transition: widen active columns at wedge boundaries ---
        // C++ decrements j_min unconditionally (unsigned underflow 0 → SIZE_MAX).
        // The next main-update iteration increments it back to 0.  Using
        // wrapping_sub matches this; the intervening diag_buf fill safely
        // handles the out-of-range index via the bounds guard above.
        if row == band_usize.min(len1) {
            col_min = col_min.saturating_sub(1);
            i_max += 1;
            j_min = j_min.wrapping_sub(1);
        }
        if row == (band_usize + len2 - len1).min(len2) {
            col_max += 1;
        }

        // --- End-gap recalculation (when end_gap_p > gap_p, e.g. ends-free) ---
        // `left_off`/`up_off` index the previous row (`slots[1]`); `col_min` and
        // `col_max` may already have been advanced by the band transition
        // above, matching the original absolute-index arithmetic.
        if end_gap_p > gap_p {
            // Left boundary: gap in s2 extending to end of s1
            if recalc_left {
                let d_free = slots[1][left_off].saturating_add(end_gap_p);
                let cur = slots[2][col_min];
                let pcur = p[row * ncol + col_min];
                if d_free > cur {
                    slots[2][col_min] = d_free;
                    p[row * ncol + col_min] = 2;
                } else if !(d_free != cur || !swap && pcur != 1 || swap && pcur == 2) {
                    p[row * ncol + col_min] = 2;
                }
            }
            if i_max == len1 as i64 - 1 {
                recalc_left = true;
            }

            // Right boundary: gap in s1 extending to end of s2
            if recalc_right {
                let d_free = slots[1][up_off + col_max - col_min].saturating_add(end_gap_p);
                let cur = slots[2][col_max];
                let pcur = p[row * ncol + col_max];
                if d_free > cur {
                    slots[2][col_max] = d_free;
                    p[row * ncol + col_max] = 3;
                } else if !(d_free != cur || !swap && pcur == 3 || swap && pcur != 1) {
                    p[row * ncol + col_max] = 3;
                }
            }
            let j_max_1idx = row.div_ceil(2) + col_max - start_col;
            if j_max_1idx == len2 {
                recalc_right = true;
            }
        }

        // --- Update col_min, col_max, i_max, j_min for next anti-diagonal ---
        // j_min uses wrapping arithmetic because the band transition above may
        // set it to usize::MAX (matching C++ unsigned underflow); the increment
        // here wraps it back to 0.
        let band_mod2 = band % 2;
        if (row as i32) < band && (row as i32) < len1 as i32 {
            // Upper triangle for s1
            if even {
                col_min = col_min.saturating_sub(1);
            }
            i_max += 1;
        } else if i_max < (len1 as i64) - 1 {
            // Banded area
            if band_mod2 == 0 {
                if even {
                    j_min = j_min.wrapping_add(1);
                } else {
                    i_max += 1;
                }
            } else if even {
                col_min = col_min.saturating_sub(1);
                i_max += 1;
            } else {
                col_min += 1;
                j_min = j_min.wrapping_add(1);
            }
        } else {
            // Lower triangle for s1
            if !even {
                col_min += 1;
            }
            j_min = j_min.wrapping_add(1);
        }

        let top_limit = (band_usize + len2 - len1).min(len2);
        if row < top_limit {
            if !even {
                col_max += 1;
            }
        } else if row.div_ceil(2) + col_max - start_col < len2 {
            let full_band = band_usize + len2 - len1;
            if full_band.is_multiple_of(2) {
                if even {
                    col_max = col_max.saturating_sub(1);
                } else {
                    col_max += 1;
                }
            }
            // no action for odd full_band
        } else if even {
            col_max = col_max.saturating_sub(1);
        }

        // Re-label the rolling slots for the next anti-diagonal: old `prev`
        // becomes `diag`, old `cur` becomes `prev`, and old `diag` becomes the
        // slot that row+1 overwrites.
        slots.rotate_left(1);

        row += 1;
        even = !even;
    }

    // --- Traceback through compressed p matrix ---
    let t_tb = buf.measure.then(std::time::Instant::now);
    // Reborrow via disjoint fields: p8 (shared) + al0/al1 (mutable each) are
    // three distinct fields of `buf`, so NLL permits holding them simultaneously.
    let p_ro = &buf.p8[..ncol * nrow];
    let al0 = &mut buf.al0;
    let al1 = &mut buf.al1;
    al0.clear();
    al1.clear();
    al0.reserve(len1 + len2);
    al1.reserve(len1 + len2);

    let mut i = len1;
    let mut j = len2;
    while i > 0 || j > 0 {
        // Compressed column: (2*start_col + j - i) / 2  (C-style truncating division).
        // j - i can be odd, which is why C++ just truncates — the correct column
        // for (i,j) in the anti-diagonal layout is floor((2*start_col + j - i) / 2).
        let col_signed = 2 * start_col as i64 + j as i64 - i as i64;
        debug_assert!(
            col_signed >= 0,
            "vectorized traceback: col_signed={col_signed} < 0 at i={i} j={j}"
        );
        let col = (col_signed / 2) as usize;
        match p_ro[(i + j) * ncol + col] {
            1 => {
                al0.push(s1[i - 1]);
                al1.push(s2[j - 1]);
                i -= 1;
                j -= 1;
            }
            2 => {
                al0.push(b'-');
                al1.push(s2[j - 1]);
                j -= 1;
            }
            3 => {
                al0.push(s1[i - 1]);
                al1.push(b'-');
                i -= 1;
            }
            v => panic!("vectorized traceback: invalid pointer {v} at i={i} j={j}"),
        }
    }
    al0.reverse();
    al1.reverse();

    // Restore original input ordering if we swapped the DP inputs.
    if swap {
        std::mem::swap(&mut buf.al0, &mut buf.al1);
    }
    if let Some(t) = t_tb {
        buf.last_traceback_nanos = t.elapsed().as_nanos() as u64;
    }
}

/// One-line, human-readable descriptor of the alignment backend in effect, for
/// `--verbose` logs so archived runs are self-labeling (issue #51). The WFA
/// edit-budget cap is shown only for the WFA backend (it is inert under NW).
pub fn backend_repr(p: &AlignParams) -> String {
    let backend = match p.backend {
        AlignBackend::Nw => "alignment backend: nw (Needleman-Wunsch)".to_string(),
        AlignBackend::Wfa2 => {
            let cap = if p.wfa_max_edits > 0 {
                format!("wfa-max-edits={}", p.wfa_max_edits)
            } else {
                "wfa-max-edits=0 (unbounded)".to_string()
            };
            format!("alignment backend: wfa2 (experimental WFA; {cap})")
        }
    };
    // Named only off the default, so R-parity runs read as before (#289, #309).
    let backend = if p.gap_open_p != 0 {
        format!(
            "{backend}; affine gaps: open {}, extend {} (experimental)",
            p.gap_open_p, p.gap_p
        )
    } else {
        backend
    };
    let backend = if p.vectorized {
        backend
    } else {
        format!("{backend}; scalar DP (vectorized kernel off)")
    };
    let backend = match p.end_model {
        EndModel::EndsFree => backend,
        EndModel::Free3p => format!("{backend}; end model: free-3p (experimental)"),
        EndModel::Global => format!("{backend}; end model: global (experimental)"),
    };
    // Batching only reaches pairs the vectorized kernel takes; with none, the
    // flag is inert and the run is per-pair.
    if p.batch_align && vectorized_params(p) {
        format!("{backend}; batched alignment")
    } else {
        format!("{backend}; per-pair alignment")
    }
}

// ---------------------------------------------------------------------------
// Substitution compression
// ---------------------------------------------------------------------------

/// Convert an alignment pair into a `Sub` (compressed substitution record).
///
/// Records substitutions of `al1` relative to `al0`, ignoring positions
/// where either strand has an N (encoded 5).  `Sub::q0`/`Sub::q1` are left
/// empty; fill them via `sub_new` if quality scores are needed.
/// Equivalent to C++ `al2subs`.
pub fn al2subs(al0: &[u8], al1: &[u8]) -> Sub {
    let alen = al0.len();
    debug_assert_eq!(al0.len(), al1.len());

    // First pass: count reference length and substitution count.
    let mut len0 = 0u32;
    let mut nsubs = 0usize;
    for i in 0..alen {
        let nt0 = is_nt(al0[i]);
        let nt1 = is_nt(al1[i]);
        if nt0 {
            len0 += 1;
        }
        if nt0 && nt1 && al0[i] != al1[i] && al0[i] != 5 && al1[i] != 5 {
            nsubs += 1;
        }
    }

    let mut map = vec![GAP_GLYPH; len0 as usize];
    let mut pos = Vec::with_capacity(nsubs);
    let mut nt0_vec = Vec::with_capacity(nsubs);
    let mut nt1_vec = Vec::with_capacity(nsubs);

    // Second pass: fill map and substitution arrays.
    let mut i0: i64 = -1;
    let mut i1: i64 = -1;
    for i in 0..alen {
        let nt0 = is_nt(al0[i]);
        let nt1 = is_nt(al1[i]);
        if nt0 {
            i0 += 1;
        }
        if nt1 {
            i1 += 1;
        }

        if nt0 {
            map[i0 as usize] = if nt1 { i1 as u16 } else { GAP_GLYPH };
        }
        if nt0 && nt1 && al0[i] != al1[i] && al0[i] != 5 && al1[i] != 5 {
            pos.push(i0 as u16);
            nt0_vec.push(al0[i]);
            nt1_vec.push(al1[i]);
        }
    }

    Sub {
        len0,
        map,
        pos,
        nt0: nt0_vec,
        nt1: nt1_vec,
        q0: Vec::new(),
        q1: Vec::new(),
    }
}

// ---------------------------------------------------------------------------
// Dispatcher and sub_new
// ---------------------------------------------------------------------------

/// Select and run the appropriate alignment for two `Raw` objects.
///
/// Returns `None` if k-mer screening determines the sequences are too
/// dissimilar to be worth aligning (i.e. they will produce a NULL Sub).
/// Equivalent to C++ `raw_align`.
#[allow(dead_code)]
pub fn raw_align(raw1: &Raw, raw2: &Raw, p: &AlignParams) -> Option<[Vec<u8>; 2]> {
    let mut buf = AlignBuffers::new();
    raw_align_with_buf(raw1, raw2, p, &mut buf)?;
    Some([std::mem::take(&mut buf.al0), std::mem::take(&mut buf.al1)])
}

/// Buffer-reusing variant of [`raw_align`]. On `Some(())`, the alignment is
/// in `buf.al0`/`buf.al1` (read via `buf.alignment()`).
pub fn raw_align_with_buf(
    raw1: &Raw,
    raw2: &Raw,
    p: &AlignParams,
    buf: &mut AlignBuffers,
) -> Option<()> {
    raw_align_with_screen(raw1, raw2, p, buf, None)
}

/// The pre-alignment screen of [`raw_align_with_screen`]: `false` means the
/// pair is shrouded (NULL alignment).
fn screen_pass(
    raw1: &Raw,
    raw2: &Raw,
    p: &AlignParams,
    buf: &mut AlignBuffers,
    screen: Option<f64>,
) -> bool {
    // --- K-mer screening ---
    // Timed under `buf.measure` (#127). The screen and the alignment are the
    // two halves of a comparison's cost, and only the second is avoidable —
    // the screen runs on all of them, the aligner only on those it passes.
    let t_screen = buf.measure.then(std::time::Instant::now);
    if buf.measure {
        buf.last_screen_nanos = 0;
        buf.last_dp_nanos = 0;
        buf.last_post_nanos = 0;
        buf.last_traceback_nanos = 0;
        buf.last_align_nanos = 0;
    }
    let mut kdist = 0.0f64;

    if p.use_kmers {
        let k = p.kmer_size;
        kdist = match (screen, p.screen_backend) {
            (Some(d), _) => d,
            (None, backend) => match backend {
                ScreenBackend::Kmer => {
                    // Prefer 8-bit kmer distance; fall back to 16-bit on overflow.
                    match (&raw1.kmer8, &raw2.kmer8) {
                        // #295: the bitmap bound rejects most far pairs without
                        // reading the count vectors. It never rejects a pair
                        // the full screen passes. Skipped under the audit,
                        // which records both backends' verdicts. Tested before
                        // `kmer8` is read: a bound exists only beside a dense
                        // `kmer8`, and a rejected pair then reads nothing from
                        // `Raw` beyond its first cache line (#366).
                        _ if !p.screen_audit
                            && matches!(
                                (&raw1.kmer_bound, &raw2.kmer_bound),
                                (Some(b1), Some(b2))
                                    if b1.rejects(b2, raw1.len(), raw2.len(), k, p.kdist_cutoff)
                            ) =>
                        {
                            f64::INFINITY
                        }
                        (Some(k1), Some(k2)) => {
                            let d8 = k1.dist8(k2, raw1.len(), raw2.len(), k);
                            if d8 < 0.0 {
                                // Overflow (a k-mer occurs ≥255× in both seqs): fall
                                // back to the exact 16-bit distance. The u16 vectors
                                // are not kept resident (issue #32), so recompute
                                // them from sequence here — this path is essentially
                                // never hit for amplicon data.
                                let v1 = assign_kmer(&raw1.seq, k);
                                let v2 = assign_kmer(&raw2.seq, k);
                                kmer_dist(&v1, raw1.len(), &v2, raw2.len(), k)
                            } else {
                                d8
                            }
                        }
                        // No 8-bit vectors built (e.g. cluster-center raws): no
                        // k-mer screen, exactly as before — previously both kmer8
                        // and the u16 kmer were absent together, yielding
                        // kdist = 0.0.
                        _ => 0.0,
                    }
                }
                ScreenBackend::Minimizer => screen_dist_minimizer(raw1, raw2),
            },
        };

        if p.screen_audit {
            // Evaluate the *other* screen too and stash both verdicts. `kdist`
            // itself is left as the active backend's value so the alignment path
            // (banding, the gapless shortcut) is exactly what that backend would
            // have taken — the audit changes which pairs are aligned, never how.
            let other = match p.screen_backend {
                ScreenBackend::Minimizer => match (&raw1.kmer8, &raw2.kmer8) {
                    (Some(k1), Some(k2)) => {
                        let d8 = k1.dist8(k2, raw1.len(), raw2.len(), k);
                        if d8 < 0.0 { 0.0 } else { d8 }
                    }
                    _ => 0.0,
                },
                ScreenBackend::Kmer => screen_dist_minimizer(raw1, raw2),
            };
            let (kmer_d, mini_d) = match p.screen_backend {
                ScreenBackend::Minimizer => (other, kdist),
                ScreenBackend::Kmer => (kdist, other),
            };
            buf.audit_kmer_pass = kmer_d <= p.kdist_cutoff;
            buf.audit_mini_pass = mini_d <= p.kdist_cutoff;
        }

        // `kord_dist` used to be computed here to feed the gapless predicate.
        // That predicate now derives both of its counts from `kord` inside
        // `pair_is_gapless`, so this per-pair pass is dead -- and it ran on every
        // screened pair, including the majority that the screen then rejected.
    }

    if let Some(t) = t_screen {
        buf.last_screen_nanos = t.elapsed().as_nanos() as u64;
    }

    if p.use_kmers && kdist > p.kdist_cutoff {
        if p.screen_audit && (buf.audit_kmer_pass || buf.audit_mini_pass) {
            // The active backend shrouded this pair but the other backend would
            // have aligned it. Under audit we align anyway, so the disagreement
            // can be bucketed by the substitution count the aligner finds —
            // otherwise a disagreement is just a count, with no way to tell a
            // lost error copy from a correctly-rejected stranger.
        } else {
            if p.screen_audit {
                minimizers::audit::record(buf.audit_kmer_pass, buf.audit_mini_pass, None);
            }
            return false; // Outside k-mer distance threshold → NULL alignment.
        }
    }

    true
}

/// [`raw_align_with_buf`] with the screen distance optionally supplied by the
/// caller.
///
/// `screen` short-circuits the pairwise screen computation only — the value is
/// used exactly as the computed one would have been, for the cutoff gate and for
/// the DP's banding decisions alike. Its purpose is
/// [`crate::minimizers::MinimizerIndex`], which derives the same distance for
/// every raw against one cluster center in a single scatter pass, making the
/// per-pair merge-join redundant. Passing a value that differs from what the
/// pairwise path would compute changes the run's output.
pub fn raw_align_with_screen(
    raw1: &Raw,
    raw2: &Raw,
    p: &AlignParams,
    buf: &mut AlignBuffers,
    screen: Option<f64>,
) -> Option<()> {
    if !screen_pass(raw1, raw2, p, buf, screen) {
        return None;
    }
    let t_align = buf.measure.then(std::time::Instant::now);
    let r = raw_align_dp(raw1, raw2, p, buf);
    if let Some(t) = t_align {
        buf.last_dp_nanos = t.elapsed().as_nanos() as u64;
        buf.last_align_nanos = buf.last_dp_nanos;
    }
    r
}

/// [`raw_align_with_screen`] split at the screen, for batched callers.
///
/// Returns `None` when the screen shrouds the pair, `Some(true)` when the pair
/// passed and the alignment is in `buf`, and `Some(false)` when it passed but
/// was left unaligned because it would take the vectorized kernel (see
/// [`vectorized_route`]); the caller aligns those itself.
fn raw_align_or_defer(
    raw1: &Raw,
    raw2: &Raw,
    p: &AlignParams,
    buf: &mut AlignBuffers,
    screen: Option<f64>,
) -> Option<bool> {
    if !screen_pass(raw1, raw2, p, buf, screen) {
        return None;
    }
    let gapless = take_gapless(raw1, raw2, p, buf);
    if !gapless && vectorized_route(raw1, raw2, p) {
        return Some(false);
    }
    let t_align = buf.measure.then(std::time::Instant::now);
    let r = raw_align_dp_routed(raw1, raw2, p, buf, gapless);
    if let Some(t) = t_align {
        buf.last_dp_nanos = t.elapsed().as_nanos() as u64;
        buf.last_align_nanos = buf.last_dp_nanos;
    }
    r?;
    Some(true)
}

/// Whether a pair is free of indels, decided from `kord` alone.
///
/// This is the screen-independent form of DADA2's gapless predicate. The
/// original test is `kord_dist == kmer_dist`, and with equal lengths both share
/// the denominator `len - k + 1`, so it reduces to two counts:
///
/// - **positional** matches: k-mers equal at the same offset,
/// - **compositional** matches: the multiset intersection.
///
/// The intersection is always >= the positional count, because a positional
/// match is also a multiset match. An indel shifts every downstream k-mer: it
/// stays in the multiset but leaves its offset, so the intersection strictly
/// exceeds the positional count. Equality therefore means no shift, hence no
/// indel, hence a gapless alignment is safe.
///
/// Both counts come from `kord`, which is populated under **either** screen
/// backend and whose value at `i` *is* the k-mer index at position `i` -- so its
/// value multiset is exactly the k-mer composition. Nothing here consults the
/// screen.
///
/// That matters because the predicate was never a property of the screen; it is
/// a property of the pair. Reading it off `kdist` was an optimisation that
/// happened to work while `kdist` was a k-mer frequency distance, and it broke
/// silently when a different screen supplied a distance from another space
/// (see `docs/findings/minimizer-screening.md`).
/// `DADA2RS_GAPLESS_X86=1` reproduces x86-64 R DADA2's gapless test (#277),
/// for parity checks against R runs on Intel/AMD machines. Off by default.
///
/// On x86-64, R runs `kord_dist_SSEi`, which compares sequences of unequal
/// length over the shorter one; the plain `kord_dist` (every other platform,
/// and this port) returns -1 for unequal lengths. So x86 R can take the
/// gapless shortcut for a pair that differs by an indel near one end, whereas
/// ARM R and dada2-rs align it. The gapless alignment pads the shorter
/// sequence, which turns the indel into a run of substitutions and collapses
/// lambda. The asymmetry dates from DADA2 commit 4a89b96 (2018).
pub fn gapless_x86_compat() -> bool {
    static VALUE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_GAPLESS_X86").is_some())
}

/// `DADA2RS_FORCE_SCALAR=1` sends every NW alignment down the scalar i32 path
/// that pairs over [`VECTORIZED_MAX_LEN`] take, so that path can be timed and
/// checked on any data (#21). Output is identical; only cost changes. Off by
/// default; `0`, `off` and `false` also leave it off.
pub fn force_scalar() -> bool {
    static VALUE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *VALUE.get_or_init(|| {
        std::env::var("DADA2RS_FORCE_SCALAR")
            .is_ok_and(|v| !matches!(v.as_str(), "0" | "off" | "false" | ""))
    })
}

fn pair_is_gapless(raw1: &Raw, raw2: &Raw, k: usize, scratch: &mut Vec<i32>) -> bool {
    pair_is_gapless_with(raw1, raw2, k, scratch, gapless_x86_compat())
}

/// [`pair_is_gapless`] with the x86 compatibility choice passed in, so both
/// behaviours are testable in one process (the gate is read once).
fn pair_is_gapless_with(
    raw1: &Raw,
    raw2: &Raw,
    k: usize,
    scratch: &mut Vec<i32>,
    x86: bool,
) -> bool {
    if raw1.len() != raw2.len() && !x86 {
        return false; // kord_dist is undefined for unequal lengths
    }
    let (Some(o1), Some(o2)) = (&raw1.kord, &raw2.kord) else {
        return false;
    };
    let Some(klen) = raw1
        .len()
        .min(raw2.len())
        .checked_sub(k - 1)
        .filter(|&l| l > 0)
    else {
        return false;
    };
    if o1.len() < klen || o2.len() < klen {
        return false;
    }
    let positional = o1[..klen]
        .iter()
        .zip(&o2[..klen])
        .filter(|(x, y)| x == y)
        .count();
    // x86 R compares that positional count, taken over the shorter length
    // (kord_dist_SSEi), with kmer_dist's overlap of the two FULL k-mer
    // compositions. For equal lengths the two framings coincide.
    let (a, b) = if x86 {
        (&o1[..], &o2[..])
    } else {
        (&o1[..klen], &o2[..klen])
    };

    let n = crate::kmers::n_kmers(k);
    if scratch.len() < n {
        scratch.resize(n, 0);
    }
    for &v in a {
        scratch[v as usize] += 1;
    }
    let mut intersection = 0usize;
    for &v in b {
        let c = &mut scratch[v as usize];
        if *c > 0 {
            *c -= 1;
            intersection += 1;
        }
    }
    // Clear only what was touched: O(klen), not O(4^k).
    for &v in a {
        scratch[v as usize] = 0;
    }

    intersection == positional
}

/// Gapless-shortcut hit counters, active only under `--screen-audit`.
pub static GAPLESS_HITS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static GAPLESS_TOTAL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Minimizer-sketch screen distance for a pair (experimental,
/// [`ScreenBackend::Minimizer`]).
///
/// Thin wrapper over [`minimizers::screen_dist`], which owns the fail-open rule
/// so this path and the index path in `b_compare_parallel` cannot drift apart.
#[inline]
fn screen_dist_minimizer(raw1: &Raw, raw2: &Raw) -> f64 {
    let shared = match (&raw1.minimizers, &raw2.minimizers) {
        (Some(m1), Some(m2)) => minimizers::shared_count(m1, m2),
        _ => 0,
    };
    minimizers::screen_dist(shared, raw1.minimizers.as_ref(), raw2.minimizers.as_ref())
}

/// The alignment half of [`raw_align_with_buf`], split out so the k-mer screen
/// and the DP can be timed separately (#127). Behaviour is unchanged: this is
/// the body that followed the screen's early return.
fn raw_align_dp(raw1: &Raw, raw2: &Raw, p: &AlignParams, buf: &mut AlignBuffers) -> Option<()> {
    let gapless = take_gapless(raw1, raw2, p, buf);
    raw_align_dp_routed(raw1, raw2, p, buf, gapless)
}

/// Whether the pair takes the gapless shortcut instead of a DP alignment.
fn take_gapless(raw1: &Raw, raw2: &Raw, p: &AlignParams, buf: &mut AlignBuffers) -> bool {
    // --- Method selection ---
    // Method selection is decided from `kord`, independent of which screen ran.
    // For the k-mer backend this reproduces the historical `kodist == kdist`
    // test exactly (that equality IS `intersection == positional`); for the
    // minimizer backend it restores a predicate that `kdist` could not express.
    // Without k-mers there is no shortcut: R's raw_align computes `kodist` only
    // under `use_kmers`, leaving it at -1 != kdist, so the final-subs pass
    // (use_kmers = false, Rmain.cpp) always takes the full alignment (#277).
    p.band == 0
        || (p.use_kmers
            && p.gapless
            && pair_is_gapless(raw1, raw2, p.kmer_size, &mut buf.kord_counts))
}

/// Whether a non-gapless pair would be aligned by [`align_vectorized_with_buf`]
/// in [`raw_align_dp_routed`]; must mirror that dispatch exactly.
fn vectorized_route(raw1: &Raw, raw2: &Raw, p: &AlignParams) -> bool {
    let too_long = raw1.len() > VECTORIZED_MAX_LEN || raw2.len() > VECTORIZED_MAX_LEN;
    vectorized_params(p) && !too_long
}

/// The part of [`vectorized_route`] that depends only on `p`: whether any pair
/// can reach the vectorized (and so the batched) kernel.
fn vectorized_params(p: &AlignParams) -> bool {
    let use_homo = p.homo_gap_p != p.gap_p && p.homo_gap_p <= 0;
    #[cfg(feature = "wfa")]
    let wfa = p.backend == AlignBackend::Wfa2 || *USE_WFA_BACKEND;
    #[cfg(not(feature = "wfa"))]
    let wfa = p.backend == AlignBackend::Wfa2;
    !wfa && !use_homo && p.gap_open_p == 0 && p.vectorized
}

/// Scoring for the vectorized kernel under `p`'s end model.
pub(crate) fn vectorized_scores(p: &AlignParams) -> VectorizedAlignScores {
    let (begin_free, end_free) = p.end_model.free_ends();
    let edge = |free: bool| if free { 0 } else { p.gap_p as i16 };
    VectorizedAlignScores {
        match_score: p.match_score as i16,
        mismatch: p.mismatch as i16,
        gap_p: p.gap_p as i16,
        begin_gap_p: edge(begin_free),
        end_gap_p: edge(end_free),
        band: p.band,
    }
}

/// [`raw_align_dp`] with the gapless decision already made.
fn raw_align_dp_routed(
    raw1: &Raw,
    raw2: &Raw,
    p: &AlignParams,
    buf: &mut AlignBuffers,
    take_gapless: bool,
) -> Option<()> {
    if p.screen_audit {
        // The gapless shortcut fires on `kodist == kdist`: the positional and
        // compositional k-mer distances agreeing means no shifts, hence no
        // indels. That predicate is only meaningful when `kdist` comes from the
        // SAME k-mer space as `kodist` -- under the minimizer backend `kdist` is
        // a sketch distance, so the equality essentially never holds and this
        // path silently stops firing. Counted so that claim is measured, not
        // assumed.
        GAPLESS_TOTAL.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if take_gapless {
            GAPLESS_HITS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    }
    if take_gapless {
        align_gapless_with_buf(&raw1.seq, &raw2.seq, buf);
        return Some(());
    }
    // Homopolymer gapping: when a distinct homopolymer gap penalty is in
    // effect, the alignment must use the homopolymer-aware scalar DP. The
    // vectorized aligner has no homopolymer-gap support, so it is disabled in
    // this mode — mirroring R DADA2, which forces `VECTORIZED_ALIGNMENT <-
    // FALSE` whenever `HOMOPOLYMER_GAP_PENALTY != GAP_PENALTY` (dada.R:229-230).
    // Without this, a `--homo-gap-p` setting would be silently ignored by the
    // vectorized path and diverge from R.
    let use_homo = p.homo_gap_p != p.gap_p && p.homo_gap_p <= 0;
    // Experimental WFA backend (issue #49), selected via `p.backend` (CLI
    // `--align-backend wfa2`) or the undocumented `DADA2RS_ALIGN_BACKEND=wfa`
    // override (handy for sweeps). Replaces only the vectorized/ends-free path;
    // the gapless fast-path (above) and the homopolymer-aware path (below) are
    // left untouched. The adapter runs the fork's corrected mode, which fixes C
    // WFA2-lib's ends-free misses under a match reward, so WFA reaches
    // align_endsfree's optimum score (sweep_wfa_parity, 0/10,000; alignments
    // can still differ on ties). The edit cap only bounds the divergent-pair
    // cost (issue #51).
    #[cfg(feature = "wfa")]
    if (p.backend == AlignBackend::Wfa2 || *USE_WFA_BACKEND) && !use_homo {
        align_wfa_endsfree_with_buf(
            &raw1.seq,
            &raw2.seq,
            p.match_score,
            p.mismatch,
            p.gap_p,
            p.gap_open_p,
            p.band,
            p.end_model,
            wfa_cost_cap(p.wfa_max_edits, p.gap_p + p.gap_open_p),
            buf,
        );
        return Some(());
    }
    // NW-only build: WFA code is not compiled (issue #63). Selecting the WFA
    // backend aborts via the stub rather than silently aligning with NW.
    #[cfg(not(feature = "wfa"))]
    if p.backend == AlignBackend::Wfa2 && !use_homo {
        align_wfa_endsfree_with_buf(
            &raw1.seq,
            &raw2.seq,
            p.match_score,
            p.mismatch,
            p.gap_p,
            p.gap_open_p,
            p.band,
            p.end_model,
            wfa_cost_cap(p.wfa_max_edits, p.gap_p + p.gap_open_p),
            buf,
        );
        return Some(());
    }
    // Affine gaps (#309), opt-in; `resolve_gap_open_p` keeps them apart from
    // homopolymer gapping.
    if p.gap_open_p != 0 {
        align_nw_affine_with_buf(&raw1.seq, &raw2.seq, p, buf);
        return Some(());
    }
    let too_long = raw1.len() > VECTORIZED_MAX_LEN || raw2.len() > VECTORIZED_MAX_LEN;
    if p.vectorized && !too_long && !use_homo {
        align_vectorized_with_buf(&raw1.seq, &raw2.seq, &vectorized_scores(p), buf);
        return Some(());
    }
    if use_homo {
        align_endsfree_homo_with_buf(&raw1.seq, &raw2.seq, p, buf);
        return Some(());
    }
    align_ends_with_buf(
        &raw1.seq,
        &raw2.seq,
        p.match_score,
        p.mismatch,
        p.gap_p,
        p.band,
        p.end_model,
        buf,
    );
    Some(())
}

/// Align two `Raw` objects and return the compressed substitution record,
/// with quality scores filled in when both Raws carry quality data.
///
/// Returns `None` when the k-mer screen rejects the pair (equivalent to a
/// NULL Sub in the C++ code).
/// Equivalent to C++ `sub_new`.
#[allow(dead_code)]
pub fn sub_new(raw0: &Raw, raw1: &Raw, params: &AlignParams) -> Option<Sub> {
    let mut buf = AlignBuffers::new();
    sub_new_with_buf(raw0, raw1, params, &mut buf)
}

/// Buffer-reusing variant of [`sub_new`]. See [`AlignBuffers`].
pub fn sub_new_with_buf(
    raw0: &Raw,
    raw1: &Raw,
    params: &AlignParams,
    buf: &mut AlignBuffers,
) -> Option<Sub> {
    sub_new_with_screen(raw0, raw1, params, buf, None)
}

/// [`sub_new_with_buf`] with the screen distance optionally supplied by the
/// caller; see [`raw_align_with_screen`].
pub fn sub_new_with_screen(
    raw0: &Raw,
    raw1: &Raw,
    params: &AlignParams,
    buf: &mut AlignBuffers,
    screen: Option<f64>,
) -> Option<Sub> {
    raw_align_with_screen(raw0, raw1, params, buf, screen)?;
    let audit = params.screen_audit && params.use_kmers;
    // Post-alignment work is charged to the alignment half (#127): it is paid
    // only by pairs the screen let through, so it belongs to what the aligner
    // costs, not to the screen's unavoidable baseline.
    let t_post = buf.measure.then(std::time::Instant::now);
    let sub = sub_from_alignment(raw0, raw1, &buf.al0, &buf.al1);
    if let Some(t) = t_post {
        buf.last_post_nanos = t.elapsed().as_nanos() as u64;
        buf.last_align_nanos += buf.last_post_nanos;
    }
    if audit {
        minimizers::audit::record(buf.audit_kmer_pass, buf.audit_mini_pass, Some(sub.nsubs()));
    }
    // Under audit the gate is the union of both screens, so a pair the ACTIVE
    // backend shrouded may have been aligned purely to classify it. Returning
    // its Sub would let the audit change the run's output, which would defeat
    // the point of auditing that backend.
    if audit && !screen_pass_for_backend(params, buf) {
        return None;
    }
    Some(sub)
}

/// The `Sub` for an alignment of `raw0` against `raw1`, with quality scores
/// filled in when both carry them. The post-alignment half of [`sub_new`].
pub fn sub_from_alignment(raw0: &Raw, raw1: &Raw, al0: &[u8], al1: &[u8]) -> Sub {
    let mut sub = al2subs(al0, al1);
    if let (Some(q0), Some(q1)) = (&raw0.qual, &raw1.qual) {
        sub.q0 = sub.pos.iter().map(|&pos| q0[pos as usize]).collect();
        sub.q1 = sub
            .pos
            .iter()
            .map(|&pos| q1[sub.map[pos as usize] as usize])
            .collect();
    }
    sub
}

/// Outcome of [`sub_new_or_defer`].
pub enum SubOrDefer {
    /// Same as [`sub_new_with_screen`]'s result.
    Done(Option<Sub>),
    /// Passed the screen and bound for [`align_vectorized_with_buf`] with
    /// [`vectorized_scores`]; the caller aligns it and builds the `Sub` with
    /// [`sub_from_alignment`].
    Defer,
}

/// [`sub_new_with_screen`], except that pairs bound for the vectorized kernel
/// are returned unaligned so the caller can batch them (`--batch-align`).
///
/// Requires `!screen_audit`, whose per-pair audit record needs the alignment.
/// Under `buf.measure` a deferred pair records only its screen time; the
/// caller times the alignment it does later.
pub fn sub_new_or_defer(
    raw0: &Raw,
    raw1: &Raw,
    params: &AlignParams,
    buf: &mut AlignBuffers,
    screen: Option<f64>,
) -> SubOrDefer {
    debug_assert!(!params.screen_audit);
    match raw_align_or_defer(raw0, raw1, params, buf, screen) {
        None => SubOrDefer::Done(None),
        Some(false) => SubOrDefer::Defer,
        Some(true) => {
            let t_post = buf.measure.then(std::time::Instant::now);
            let sub = sub_from_alignment(raw0, raw1, &buf.al0, &buf.al1);
            if let Some(t) = t_post {
                buf.last_post_nanos = t.elapsed().as_nanos() as u64;
                buf.last_align_nanos += buf.last_post_nanos;
            }
            SubOrDefer::Done(Some(sub))
        }
    }
}

/// Whether the active backend's own screen passed the last comparison, for
/// discarding audit-only alignments. Reads the verdicts stashed by
/// `raw_align_with_buf`.
#[inline]
fn screen_pass_for_backend(p: &AlignParams, buf: &AlignBuffers) -> bool {
    match p.screen_backend {
        ScreenBackend::Kmer => buf.audit_kmer_pass,
        ScreenBackend::Minimizer => buf.audit_mini_pass,
    }
}

#[cfg(test)]
mod bench_align {
    use super::*;

    /// Long-read WFA-vs-NW kernel benchmark (issue #51). Times a single fixed
    /// near-identical ~1.5 kb pair (representative of k-mer-screened
    /// learn-errors pairs) across alignment configs to localize the PacBio
    /// slowdown. Run:
    ///   cargo test --release -- --ignored bench_wfa_long --nocapture
    #[test]
    #[ignore]
    #[cfg(feature = "wfa")]
    fn bench_wfa_long() {
        use std::time::Instant;
        use wfa2lib_rs::aligner::{AffineAligner, AlignmentScope};
        use wfa2lib_rs::penalties::{AffinePenalties, WavefrontPenalties};

        // Deterministic ~1450 bp pair, near-identical: a handful of subs + indels,
        // like the similar sequences the aligner actually sees after k-mer screen.
        let len: usize = 1450;
        let nts = [1u8, 2, 3, 4];
        let mut st: u64 = 0x00C0_FFEE_1234_5678;
        let rng = |st: &mut u64, m: usize| {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*st >> 33) as usize) % m
        };
        let s1: Vec<u8> = (0..len).map(|_| nts[rng(&mut st, 4)]).collect();
        let mut s2 = s1.clone();
        for _ in 0..6 {
            let p = rng(&mut st, s2.len());
            s2[p] = nts[rng(&mut st, 4)];
        }
        for _ in 0..2 {
            let p = rng(&mut st, s2.len());
            s2.remove(p);
        }
        let band = 32i32;
        let iters = 3000usize;

        let bench = |label: &str, mut f: Box<dyn FnMut()>| {
            for _ in 0..100 {
                f();
            } // warmup
            let t0 = Instant::now();
            for _ in 0..iters {
                f();
            }
            let us = t0.elapsed().as_secs_f64() * 1e6 / iters as f64;
            println!("  {label:<34} {us:8.2} us/align");
            us
        };

        // Affine penalties matching the NW default scheme (Eizenga-adjusted).
        let penalties = || {
            WavefrontPenalties::new_affine(AffinePenalties {
                match_: -5,
                mismatch: 4,
                gap_opening: 0,
                gap_extension: 8,
            })
        };

        println!(
            "\nlen1={} len2={} band={band} iters={iters}",
            s1.len(),
            s2.len()
        );

        // --- NW baseline (vectorized, ends-free) ---
        {
            let scores = VectorizedAlignScores {
                match_score: 5,
                mismatch: -4,
                gap_p: -8,
                begin_gap_p: 0,
                end_gap_p: 0,
                band,
            };
            let mut buf = AlignBuffers::new();
            let (s1, s2) = (s1.clone(), s2.clone());
            bench(
                "NW vectorized (baseline)",
                Box::new(move || align_vectorized_with_buf(&s1, &s2, &scores, &mut buf)),
            );
        }

        // --- WFA, full ends-free, ComputeAlignment (current production path) ---
        {
            let mut a = AffineAligner::new(penalties());
            a.alignment_scope = AlignmentScope::ComputeAlignment;
            let (s1, s2) = (s1.clone(), s2.clone());
            bench(
                "WFA full ends-free + CIGAR",
                Box::new(move || {
                    a.set_alignment_free_ends(
                        s1.len() as i32,
                        s1.len() as i32,
                        s2.len() as i32,
                        s2.len() as i32,
                    );
                    a.align_endsfree(&s1, &s2);
                    std::hint::black_box(a.cigar().operations_slice());
                }),
            );
        }

        // --- WFA, bounded ends-free (~band), ComputeAlignment (hypothesis #1) ---
        {
            let mut a = AffineAligner::new(penalties());
            a.alignment_scope = AlignmentScope::ComputeAlignment;
            let (s1, s2) = (s1.clone(), s2.clone());
            bench(
                "WFA bounded ends-free + CIGAR",
                Box::new(move || {
                    a.set_alignment_free_ends(band, band, band, band);
                    a.align_endsfree(&s1, &s2);
                    std::hint::black_box(a.cigar().operations_slice());
                }),
            );
        }

        // --- WFA, full ends-free, score-only (isolates traceback cost, #2) ---
        {
            let mut a = AffineAligner::new(penalties());
            a.alignment_scope = AlignmentScope::ComputeScore;
            let (s1, s2) = (s1.clone(), s2.clone());
            bench(
                "WFA full ends-free, score-only",
                Box::new(move || {
                    a.set_alignment_free_ends(
                        s1.len() as i32,
                        s1.len() as i32,
                        s2.len() as i32,
                        s2.len() as i32,
                    );
                    std::hint::black_box(a.align_endsfree(&s1, &s2));
                }),
            );
        }

        // --- WFA end2end + CIGAR (no free-ends at all; lower bound on WFA cost) ---
        {
            let mut a = AffineAligner::new(penalties());
            a.alignment_scope = AlignmentScope::ComputeAlignment;
            let (s1, s2) = (s1.clone(), s2.clone());
            bench(
                "WFA end2end + CIGAR",
                Box::new(move || {
                    a.align_end2end(&s1, &s2);
                    std::hint::black_box(a.cigar().operations_slice());
                }),
            );
        }

        // --- BiWFA + CIGAR (O(s) memory, long-read oriented, #3) ---
        {
            let mut a = AffineAligner::new(penalties());
            a.alignment_scope = AlignmentScope::ComputeAlignment;
            let (s1, s2) = (s1.clone(), s2.clone());
            bench(
                "WFA BiWFA + CIGAR",
                Box::new(move || {
                    a.align_biwfa(&s1, &s2);
                    std::hint::black_box(a.cigar().operations_slice());
                }),
            );
        }
        println!();
    }

    /// WFA-vs-NW across divergence levels (issue #51). WFA is O(n·s); NW is
    /// banded O(n·band). This sweeps edit distance on a ~1.5 kb pair to find
    /// where WFA's cost crosses NW's — the suspected source of the pipeline
    /// slowdown (divergent-but-k-mer-screened pairs).
    ///   cargo test --release -- --ignored bench_wfa_divergence --nocapture
    #[test]
    #[ignore]
    #[cfg(feature = "wfa")]
    fn bench_wfa_divergence() {
        use std::time::Instant;
        use wfa2lib_rs::aligner::{AffineAligner, AlignmentScope};
        use wfa2lib_rs::heuristic::HeuristicStrategy;
        use wfa2lib_rs::penalties::{AffinePenalties, WavefrontPenalties};

        let len: usize = 1450;
        let nts = [1u8, 2, 3, 4];
        let mut st: u64 = 0xABCD_1234;
        let rng = |st: &mut u64, m: usize| {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*st >> 33) as usize) % m
        };
        let s1: Vec<u8> = (0..len).map(|_| nts[rng(&mut st, 4)]).collect();
        let band = 32i32;
        let iters = 1000usize;
        let penalties = || {
            WavefrontPenalties::new_affine(AffinePenalties {
                match_: -5,
                mismatch: 4,
                gap_opening: 0,
                gap_extension: 8,
            })
        };

        println!("\nlen={len} band={band} iters={iters}");
        println!(
            "  {:>6}  {:>10}  {:>12}  {:>8}  {:>12}  {:>10}",
            "edits", "NW us", "WFA us", "WFA/NW", "WFAband us", "band/NW"
        );
        for &nedits in &[0usize, 5, 10, 25, 50, 100, 200] {
            let mut s2 = s1.clone();
            for _ in 0..nedits {
                let p = rng(&mut st, s2.len());
                match rng(&mut st, 3) {
                    0 => s2[p] = nts[rng(&mut st, 4)],
                    1 => s2.insert(p, nts[rng(&mut st, 4)]),
                    _ => {
                        s2.remove(p);
                    }
                }
            }
            // NW vectorized
            let scores = VectorizedAlignScores {
                match_score: 5,
                mismatch: -4,
                gap_p: -8,
                begin_gap_p: 0,
                end_gap_p: 0,
                band,
            };
            let mut buf = AlignBuffers::new();
            for _ in 0..50 {
                align_vectorized_with_buf(&s1, &s2, &scores, &mut buf);
            }
            let t0 = Instant::now();
            for _ in 0..iters {
                align_vectorized_with_buf(&s1, &s2, &scores, &mut buf);
            }
            let nw_us = t0.elapsed().as_secs_f64() * 1e6 / iters as f64;

            // WFA full ends-free + CIGAR (current production config)
            let mut a = AffineAligner::new(penalties());
            a.alignment_scope = AlignmentScope::ComputeAlignment;
            let setf = |a: &mut AffineAligner, s1: &[u8], s2: &[u8]| {
                a.set_alignment_free_ends(
                    s1.len() as i32,
                    s1.len() as i32,
                    s2.len() as i32,
                    s2.len() as i32,
                );
                a.align_endsfree(s1, s2);
            };
            for _ in 0..50 {
                setf(&mut a, &s1, &s2);
            }
            let t0 = Instant::now();
            for _ in 0..iters {
                setf(&mut a, &s1, &s2);
                std::hint::black_box(a.cigar().operations_slice());
            }
            let wfa_us = t0.elapsed().as_secs_f64() * 1e6 / iters as f64;

            // WFA banded (BandedStatic ±band) + CIGAR — NW-band equivalent (#51).
            let mut ab = AffineAligner::new(penalties());
            ab.alignment_scope = AlignmentScope::ComputeAlignment;
            ab.set_heuristic(HeuristicStrategy::BandedStatic {
                min_k: -band,
                max_k: band,
            });
            for _ in 0..50 {
                setf(&mut ab, &s1, &s2);
            }
            let t0 = Instant::now();
            for _ in 0..iters {
                setf(&mut ab, &s1, &s2);
                std::hint::black_box(ab.cigar().operations_slice());
            }
            let wfab_us = t0.elapsed().as_secs_f64() * 1e6 / iters as f64;

            println!(
                "  {nedits:>6}  {nw_us:>10.2}  {wfa_us:>12.2}  {:>7.2}x  {wfab_us:>12.2}  {:>9.2}x",
                wfa_us / nw_us,
                wfab_us / nw_us
            );
        }
        println!();
    }

    /// Isolated kernel micro-benchmark: time `align_vectorized_with_buf` on one
    /// fixed sequence pair, many iterations, with a reused buffer. Strips away
    /// every pipeline confound (k-mer screen, greedy, threading, counting) so
    /// the per-alignment number is directly comparable to R's `nwalign(vec=TRUE)`.
    ///
    /// Reads a 2-record FASTA from the `BENCH_PAIR` env var (default
    /// `/tmp/bench_pair.fasta`). Run explicitly:
    ///   BENCH_PAIR=/tmp/bench_pair.fasta cargo test --release \
    ///     -- --ignored bench_align_vectorized --nocapture
    #[test]
    #[ignore]
    fn bench_align_vectorized() {
        let path = std::env::var("BENCH_PAIR").unwrap_or_else(|_| "/tmp/bench_pair.fasta".into());
        let text = std::fs::read_to_string(&path).expect("read BENCH_PAIR fasta");
        let seqs: Vec<Vec<u8>> = text
            .split('>')
            .filter(|r| !r.trim().is_empty())
            .map(|rec| {
                let body: String = rec.lines().skip(1).collect();
                body.bytes()
                    .filter_map(|b| match b {
                        b'A' | b'a' => Some(1u8),
                        b'C' | b'c' => Some(2),
                        b'G' | b'g' => Some(3),
                        b'T' | b't' => Some(4),
                        b'N' | b'n' => Some(5),
                        _ => None,
                    })
                    .collect()
            })
            .collect();
        assert!(seqs.len() >= 2, "need >=2 records in {path}");
        let (s1, s2) = (&seqs[0], &seqs[1]);

        let scores = VectorizedAlignScores {
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            begin_gap_p: 0,
            end_gap_p: 0,
            band: 32,
        };
        let mut buf = AlignBuffers::new();

        // Warmup.
        for _ in 0..200 {
            align_vectorized_with_buf(s1, s2, &scores, &mut buf);
        }

        let iters = 20_000usize;
        let t0 = std::time::Instant::now();
        for _ in 0..iters {
            align_vectorized_with_buf(s1, s2, &scores, &mut buf);
            std::hint::black_box(buf.alignment());
        }
        let dt = t0.elapsed();

        let us = dt.as_secs_f64() * 1e6 / iters as f64;
        let aps = iters as f64 / dt.as_secs_f64();
        println!(
            "  align_vectorized: len1={} len2={} band=32  {:.2} us/align  {:.0} aligns/s  ({iters} iters)",
            s1.len(),
            s2.len(),
            us,
            aps,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn score_alignment(al: &[Vec<u8>; 2], match_score: i32, mismatch: i32, gap_p: i32) -> i32 {
        let al0 = &al[0];
        let al1 = &al[1];
        let n = al0.len();
        let mut score = 0i32;
        for k in 0..n {
            let g0 = al0[k] == b'-';
            let g1 = al1[k] == b'-';
            if !g0 && !g1 {
                score += if al0[k] == al1[k] {
                    match_score
                } else {
                    mismatch
                };
            } else if g0 {
                // gap in s1, penalised only when interior (ends-free)
                let at_start = al0[..k].iter().all(|&b| b == b'-');
                let at_end = al0[k + 1..].iter().all(|&b| b == b'-');
                if !at_start && !at_end {
                    score += gap_p;
                }
            } else {
                let at_start = al1[..k].iter().all(|&b| b == b'-');
                let at_end = al1[k + 1..].iter().all(|&b| b == b'-');
                if !at_start && !at_end {
                    score += gap_p;
                }
            }
        }
        score
    }

    /// Encode a DNA string (A/C/G/T) to u8 nt-index (1-4).
    fn encode(seq: &str) -> Vec<u8> {
        seq.bytes()
            .map(|b| match b {
                b'A' | b'a' => 1,
                b'C' | b'c' => 2,
                b'G' | b'g' => 3,
                b'T' | b't' => 4,
                _ => 5,
            })
            .collect()
    }

    fn decode_al(al: &[Vec<u8>; 2]) -> (String, String) {
        let to_str = |v: &Vec<u8>| {
            v.iter()
                .map(|&b| match b {
                    1 => 'A',
                    2 => 'C',
                    3 => 'G',
                    4 => 'T',
                    b'-' => '-',
                    _ => 'N',
                })
                .collect::<String>()
        };
        (to_str(&al[0]), to_str(&al[1]))
    }

    const MATCH: i32 = 5;
    const MM: i32 = -4;
    const GAP: i32 = -8;
    const BAND: i32 = 16;

    fn check_endsfree_score(s1: &[u8], s2: &[u8], expected: i32, label: &str) {
        let al = align_endsfree(s1, s2, MATCH, MM, GAP, BAND);
        let got = score_alignment(&al, MATCH, MM, GAP);
        assert_eq!(got, expected, "{label}: endsfree score mismatch");
    }

    /// Assert that align_vectorized produces the same optimal score as align_endsfree.
    fn compare_alignments(s1: &[u8], s2: &[u8], label: &str) {
        let ef = align_endsfree(s1, s2, MATCH, MM, GAP, BAND);
        let ve = align_vectorized(
            s1,
            s2,
            &VectorizedAlignScores {
                match_score: MATCH as i16,
                mismatch: MM as i16,
                gap_p: GAP as i16,
                begin_gap_p: 0,
                end_gap_p: 0,
                band: BAND,
            },
        );

        let score_ef = score_alignment(&ef, MATCH, MM, GAP);
        let score_ve = score_alignment(&ve, MATCH, MM, GAP);

        if score_ef != score_ve {
            let (ef0, ef1) = decode_al(&ef);
            let (ve0, ve1) = decode_al(&ve);
            panic!(
                "{label}: score mismatch: endsfree={score_ef} vectorized={score_ve}\n  EF: {ef0}\n      {ef1}\n  VE: {ve0}\n      {ve1}"
            );
        }
    }

    /// Assert the WFA backend produces the same optimal score as `align_endsfree`.
    #[cfg(feature = "wfa")]
    fn compare_wfa(s1: &[u8], s2: &[u8], label: &str) {
        let ef = align_endsfree(s1, s2, MATCH, MM, GAP, BAND);
        let mut buf = AlignBuffers::new();
        align_wfa_endsfree_with_buf(
            s1,
            s2,
            MATCH,
            MM,
            GAP,
            0,
            BAND,
            EndModel::EndsFree,
            i32::MAX,
            &mut buf,
        );
        let wfa = [buf.al0.clone(), buf.al1.clone()];

        let score_ef = score_alignment(&ef, MATCH, MM, GAP);
        let score_wfa = score_alignment(&wfa, MATCH, MM, GAP);
        if score_ef != score_wfa {
            let (e0, e1) = decode_al(&ef);
            let (w0, w1) = decode_al(&wfa);
            panic!(
                "{label}: WFA score mismatch: endsfree={score_ef} wfa={score_wfa}\n  EF: {e0}\n      {e1}\n  WFA: {w0}\n       {w1}"
            );
        }
    }

    #[test]
    #[cfg(feature = "wfa")]
    fn test_wfa_vs_endsfree_identical() {
        let s = encode("ACGTACGTACGT");
        compare_wfa(&s, &s, "identical-short");
    }

    #[test]
    #[cfg(feature = "wfa")]
    fn test_wfa_vs_endsfree_one_sub() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGTTCGTACGT");
        compare_wfa(&s1, &s2, "one-sub");
    }

    #[test]
    #[cfg(feature = "wfa")]
    fn test_wfa_vs_endsfree_different_lengths() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGTACGTACGTAC");
        compare_wfa(&s1, &s2, "diff-len-short");
    }

    // ---- WFA edit-budget cap (issue #51) -------------------------------------

    /// WFA *cost* (Eizenga convention: matches free, interior mismatches and
    /// gaps penalised) of an ends-free alignment — the unit `--wfa-max-edits` is
    /// converted into via [`wfa_cost_cap`]. Lets a test assert a pair genuinely
    /// exceeds (or sits under) a cap, so the NW-fallback checks aren't vacuous.
    #[cfg(feature = "wfa")]
    fn wfa_edit_cost(al: &[Vec<u8>; 2]) -> i32 {
        let (al0, al1) = (&al[0], &al[1]);
        let mut cost = 0;
        for k in 0..al0.len() {
            let g0 = al0[k] == b'-';
            let g1 = al1[k] == b'-';
            if !g0 && !g1 {
                if al0[k] != al1[k] {
                    cost += MM.abs();
                }
            } else {
                let row = if g0 { al0 } else { al1 };
                let interior = !row[..k].iter().all(|&b| b == b'-')
                    && !row[k + 1..].iter().all(|&b| b == b'-');
                if interior {
                    cost += GAP.abs();
                }
            }
        }
        cost
    }

    #[cfg(feature = "wfa")]
    fn nw_vectorized(s1: &[u8], s2: &[u8]) -> [Vec<u8>; 2] {
        align_vectorized(
            s1,
            s2,
            &VectorizedAlignScores {
                match_score: MATCH as i16,
                mismatch: MM as i16,
                gap_p: GAP as i16,
                begin_gap_p: 0,
                end_gap_p: 0,
                band: BAND,
            },
        )
    }

    /// When a pair's alignment exceeds the edit budget, WFA aborts and the pair
    /// must fall back to the banded NW path — byte-identical to the NW backend.
    #[test]
    #[cfg(feature = "wfa")]
    fn wfa_cap_triggers_nw_fallback_byte_identical() {
        // ~6 substitutions over 20 bp: cost 24 > the 2-edit (cost-16) budget.
        let s1 = encode("ACGTACGTACGTACGTACGT");
        let s2 = encode("AGGTAAGTACCTACCTAGGT");
        let cap = wfa_cost_cap(2, GAP); // 2 edits -> cost 16
        let mut buf = AlignBuffers::new();
        align_wfa_endsfree_with_buf(
            &s1,
            &s2,
            MATCH,
            MM,
            GAP,
            0,
            BAND,
            EndModel::EndsFree,
            cap,
            &mut buf,
        );

        // Non-vacuity: the (uncapped) optimal really does exceed the budget, so
        // the fallback path is the one under test.
        let nw = nw_vectorized(&s1, &s2);
        assert!(
            wfa_edit_cost(&nw) > cap,
            "test pair must exceed the cap (cost {} <= cap {cap})",
            wfa_edit_cost(&nw),
        );

        assert_eq!(buf.al0, nw[0], "capped WFA al0 must equal NW fallback");
        assert_eq!(buf.al1, nw[1], "capped WFA al1 must equal NW fallback");
    }

    /// A pair within budget must be untouched by the cap: a generous cap yields
    /// exactly the uncapped WFA alignment (i.e. the fallback did NOT fire).
    #[test]
    #[cfg(feature = "wfa")]
    fn wfa_cap_within_budget_matches_uncapped() {
        let s1 = encode("ACGTACGTACGTACGT");
        let s2 = encode("ACGTACGTTCGTACGT"); // 1 substitution
        let cap = wfa_cost_cap(50, GAP); // 50 edits -> cost 400, far above

        let mut capped = AlignBuffers::new();
        let mut uncapped = AlignBuffers::new();
        align_wfa_endsfree_with_buf(
            &s1,
            &s2,
            MATCH,
            MM,
            GAP,
            0,
            BAND,
            EndModel::EndsFree,
            cap,
            &mut capped,
        );
        align_wfa_endsfree_with_buf(
            &s1,
            &s2,
            MATCH,
            MM,
            GAP,
            0,
            BAND,
            EndModel::EndsFree,
            i32::MAX,
            &mut uncapped,
        );

        assert_eq!(
            capped.al0, uncapped.al0,
            "in-budget al0 must match uncapped"
        );
        assert_eq!(
            capped.al1, uncapped.al1,
            "in-budget al1 must match uncapped"
        );

        // And it really is under budget, so the match is the WFA path, not NW.
        let cost = wfa_edit_cost(&[uncapped.al0.clone(), uncapped.al1.clone()]);
        assert!(
            cost <= cap,
            "pair should be within budget (cost {cost} > cap {cap})"
        );
    }

    /// `wfa_cost_cap` converts an edit budget into a WFA cost (`edits·|gap_p|`),
    /// with `<= 0` meaning unbounded and no overflow on saturation.
    #[test]
    fn wfa_cost_cap_converts_edits_to_cost() {
        assert_eq!(wfa_cost_cap(50, -8), 400);
        assert_eq!(wfa_cost_cap(40, -4), 160);
        assert_eq!(wfa_cost_cap(1, -8), 8);
        assert_eq!(wfa_cost_cap(3, 8), 24); // positive gap_p: |gap_p| is used
        assert_eq!(wfa_cost_cap(0, -8), i32::MAX); // 0 = unbounded
        assert_eq!(wfa_cost_cap(-5, -8), i32::MAX); // negative = unbounded
        assert_eq!(wfa_cost_cap(i32::MAX, -8), i32::MAX); // saturating, no panic
    }

    /// Isolation experiment: compare WFA *global* (`align_end2end`) against the
    /// scalar *global* `align_standard` (both linear gap, penalized ends). If
    /// these agree where ends-free diverges, the divergence is purely in
    /// ends-free free-end-gap crediting, not the interior gap model — meaning
    /// affine gap scoring would not address it.
    ///   cargo test --release --bins wfa_global_isolation -- --ignored --nocapture
    #[test]
    #[ignore]
    #[cfg(feature = "wfa")]
    fn wfa_global_isolation() {
        use wfa2lib_rs::aligner::{AffineAligner, AlignmentScope};
        use wfa2lib_rs::penalties::{AffinePenalties, WavefrontPenalties};

        fn wfa_global(s1: &[u8], s2: &[u8]) -> [Vec<u8>; 2] {
            let penalties = WavefrontPenalties::new_affine(AffinePenalties {
                match_: -5,
                mismatch: 4,
                gap_opening: 0,
                gap_extension: 8,
            });
            let mut a = AffineAligner::new(penalties);
            a.alignment_scope = AlignmentScope::ComputeAlignment;
            a.align_end2end(s1, s2);
            let mut al0 = Vec::new();
            let mut al1 = Vec::new();
            crate::wfa::cigar_to_alignment_into(
                a.cigar().operations_slice(),
                s1,
                s2,
                &mut al0,
                &mut al1,
            );
            [al0, al1]
        }

        let nts = [1u8, 2, 3, 4];
        let mut st: u64 = 0xDEAD_BEEF_0BAD_F00D;
        let rng = |st: &mut u64, m: usize| {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*st >> 33) as usize) % m
        };
        let mut global_fails = 0u32;
        let mut endsfree_fails = 0u32;
        let n = 10_000;
        for _ in 0..n {
            let len = 40 + rng(&mut st, 60);
            let s1: Vec<u8> = (0..len).map(|_| nts[rng(&mut st, 4)]).collect();
            let mut s2 = s1.clone();
            for _ in 0..rng(&mut st, 6) {
                if s2.is_empty() {
                    break;
                }
                let p = rng(&mut st, s2.len());
                match rng(&mut st, 3) {
                    0 => s2[p] = nts[rng(&mut st, 4)],
                    1 => s2.insert(p, nts[rng(&mut st, 4)]),
                    _ => {
                        s2.remove(p);
                    }
                }
            }
            if s2.len() < 3 {
                continue;
            }
            // Global: WFA end2end vs scalar align_standard (band=-1, unbanded).
            let g_scalar = align_standard(&s1, &s2, 5, -4, -8, -1);
            let g_wfa = wfa_global(&s1, &s2);
            if score_alignment(&g_scalar, 5, -4, -8) != score_alignment(&g_wfa, 5, -4, -8) {
                global_fails += 1;
            }
            // Ends-free: WFA endsfree vs scalar align_endsfree, for comparison.
            let e_scalar = align_endsfree(&s1, &s2, 5, -4, -8, -1);
            let mut buf = AlignBuffers::new();
            align_wfa_endsfree_with_buf(
                &s1,
                &s2,
                5,
                -4,
                -8,
                0,
                -1,
                EndModel::EndsFree,
                i32::MAX,
                &mut buf,
            );
            let e_wfa = [buf.al0.clone(), buf.al1.clone()];
            if score_alignment(&e_scalar, 5, -4, -8) != score_alignment(&e_wfa, 5, -4, -8) {
                endsfree_fails += 1;
            }
        }
        println!("  WFA global   vs align_standard : {global_fails}/{n} disagree");
        println!("  WFA endsfree vs align_endsfree : {endsfree_fails}/{n} disagree");
    }

    /// Find and print the first few low-edit pairs where WFA disagrees with
    /// `align_endsfree`, with both alignments, to diagnose the cause.
    ///   cargo test --release --bins wfa_diagnose -- --ignored --nocapture
    #[test]
    #[ignore]
    #[cfg(feature = "wfa")]
    fn wfa_diagnose() {
        let nts = [1u8, 2, 3, 4];
        let mut st: u64 = 0x1234_5678_9ABC_DEF0;
        let rng = |st: &mut u64, m: usize| {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*st >> 33) as usize) % m
        };
        let mut shown = 0;
        for _ in 0..200_000 {
            if shown >= 5 {
                break;
            }
            let len = 40 + rng(&mut st, 60);
            let s1: Vec<u8> = (0..len).map(|_| nts[rng(&mut st, 4)]).collect();
            let mut s2 = s1.clone();
            let nedits = 1 + rng(&mut st, 1);
            for _ in 0..nedits {
                let p = rng(&mut st, s2.len());
                match rng(&mut st, 3) {
                    0 => s2[p] = nts[rng(&mut st, 4)],
                    1 => s2.insert(p, nts[rng(&mut st, 4)]),
                    _ => {
                        s2.remove(p);
                    }
                }
            }
            let ef = align_endsfree(&s1, &s2, 5, -4, -8, -1);
            let mut buf = AlignBuffers::new();
            align_wfa_endsfree_with_buf(
                &s1,
                &s2,
                5,
                -4,
                -8,
                0,
                -1,
                EndModel::EndsFree,
                i32::MAX,
                &mut buf,
            );
            let wfa = [buf.al0.clone(), buf.al1.clone()];
            let sef = score_alignment(&ef, 5, -4, -8);
            let swfa = score_alignment(&wfa, 5, -4, -8);
            if sef != swfa {
                let (e0, e1) = decode_al(&ef);
                let (w0, w1) = decode_al(&wfa);
                println!(
                    "--- disagreement (edits={nedits}) ef={sef} wfa={swfa} len1={} len2={} ---",
                    s1.len(),
                    s2.len()
                );
                println!("EF : {e0}");
                println!("     {e1}");
                println!("WFA: {w0}");
                println!("     {w1}");
                shown += 1;
            }
        }
    }

    /// A free leading end-gap is credited: `s2` is `s1` with the leading base
    /// dropped, so the optimum scores all 51 shared columns as matches (255).
    /// wfa2lib-rs before HPCBio/wfa2lib-rs#17 ignored begin-free gaps and placed
    /// a penalized internal gap instead (247); that was a port bug, not
    /// smarco/WFA2-lib#102.
    #[test]
    #[cfg(feature = "wfa")]
    fn wfa_endsfree_leading_gap_optimal() {
        let s1 = encode("AACAGCGCAAACCAACTCGCTAGCTAGCAAAATCTTGTGTTTCTGCCTAGCG");
        let s2 = encode("ACAGCGCAAACCAACTCGCTAGCTAGCAAAATCTTGTGTTTCTGCCTAGCG");
        let ef = align_endsfree(&s1, &s2, 5, -4, -8, -1);
        assert_eq!(score_alignment(&ef, 5, -4, -8), 255);

        let mut buf = AlignBuffers::new();
        align_wfa_endsfree_with_buf(
            &s1,
            &s2,
            5,
            -4,
            -8,
            0,
            -1,
            EndModel::EndsFree,
            i32::MAX,
            &mut buf,
        );
        let wfa = [buf.al0.clone(), buf.al1.clone()];
        assert_eq!(score_alignment(&wfa, 5, -4, -8), 255);
    }

    /// Free ends are bounded by the band (#51). With whole-length free ends and
    /// begin-free gaps honored (HPCBio/wfa2lib-rs#17), WFA stops on the
    /// no-overlap alignment (all end gaps, score 0) for this pair, which is
    /// trimmed from two reads of the PacBio concordance fixture. C WFA2-lib
    /// `3282f83` does the same. The optimum needs a 30-column leading gap, on
    /// diagonal +30, so it also checks that WFA gets NW's asymmetric band
    /// (`band_adjust`), not ±band. The first assertion shows the failure is
    /// reachable; the adapter must find NW's optimum.
    #[test]
    #[cfg(feature = "wfa")]
    fn wfa_free_ends_bounded_by_band() {
        use wfa2lib_rs::aligner::{AffineAligner, AlignmentScope};
        use wfa2lib_rs::penalties::{AffinePenalties, WavefrontPenalties};
        let a = b"AAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGT";
        let b = b"AGTCGTGACTCTTTTTGCATGTACCTTATGAATAAGGACCGGCTAATTCCG";

        let mut raw = AffineAligner::new(WavefrontPenalties::new_affine(AffinePenalties {
            match_: -5,
            mismatch: 4,
            gap_opening: 0,
            gap_extension: 8,
        }));
        raw.alignment_scope = AlignmentScope::ComputeAlignment;
        raw.set_alignment_free_ends(
            a.len() as i32,
            a.len() as i32,
            b.len() as i32,
            b.len() as i32,
        );
        raw.align_endsfree(a, b);
        assert_eq!(raw.cigar().operations_slice().len(), a.len() + b.len());

        let (s1, s2) = (
            encode(std::str::from_utf8(a).unwrap()),
            encode(std::str::from_utf8(b).unwrap()),
        );
        let ef = align_endsfree(&s1, &s2, 5, -4, -8, BAND);
        let mut buf = AlignBuffers::new();
        align_wfa_endsfree_with_buf(
            &s1,
            &s2,
            5,
            -4,
            -8,
            0,
            BAND,
            EndModel::EndsFree,
            i32::MAX,
            &mut buf,
        );
        let wfa = [buf.al0.clone(), buf.al1.clone()];
        let (swfa, sef) = (
            score_alignment(&wfa, 5, -4, -8),
            score_alignment(&ef, 5, -4, -8),
        );
        assert!(swfa > 0, "WFA returned the no-overlap alignment");
        assert_eq!(swfa, sef);
    }

    /// Score under an end model: end gaps cost `gap_p` unless that end is free.
    fn score_ends(al: &[Vec<u8>; 2], gap_p: i32, ends: EndModel) -> i32 {
        let (begin_free, end_free) = ends.free_ends();
        let n = al[0].len();
        let lead = (0..n).take_while(|&k| al[0][k] == b'-' || al[1][k] == b'-');
        let lead_n = lead
            .clone()
            .take_while(|&k| {
                al[0][..=k].iter().all(|&b| b == b'-') || al[1][..=k].iter().all(|&b| b == b'-')
            })
            .count();
        let trail_n = (0..n)
            .rev()
            .take_while(|&k| {
                al[0][k..].iter().all(|&b| b == b'-') || al[1][k..].iter().all(|&b| b == b'-')
            })
            .count();
        let free = score_alignment(al, 5, -4, gap_p);
        let charge = |free_end: bool, cols: usize| if free_end { 0 } else { gap_p * cols as i32 };
        free + charge(begin_free, lead_n) + charge(end_free, trail_n)
    }

    /// Random amplicon-like pairs: s2 is s1 with up to 8 edits, some at the ends.
    fn random_pairs(n: usize, seed: u64) -> Vec<(Vec<u8>, Vec<u8>)> {
        let mut st = seed;
        let mut rng = |m: usize| {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((st >> 33) as usize) % m
        };
        (0..n)
            .map(|_| {
                let len = 40 + rng(210);
                let s1: Vec<u8> = (0..len).map(|_| 1 + rng(4) as u8).collect();
                let mut s2 = s1.clone();
                for _ in 0..rng(9) {
                    // Bias a third of the edits to within 3 bases of an end.
                    let p = match rng(3) {
                        0 => rng(3.min(s2.len())),
                        1 => s2.len().saturating_sub(1 + rng(3.min(s2.len()))),
                        _ => rng(s2.len()),
                    };
                    match rng(3) {
                        0 => s2[p] = 1 + rng(4) as u8,
                        1 => s2.insert(p, 1 + rng(4) as u8),
                        _ => {
                            if s2.len() > 3 {
                                s2.remove(p);
                            }
                        }
                    }
                }
                (s1, s2)
            })
            .collect()
    }

    const END_MODELS: [EndModel; 3] = [EndModel::EndsFree, EndModel::Free3p, EndModel::Global];

    /// Vectorized and scalar NW find the same optimum under every end model
    /// (issue #289), banded and unbanded.
    #[test]
    fn end_models_vectorized_matches_scalar() {
        let mut buf = AlignBuffers::new();
        for ends in END_MODELS {
            let (begin_free, end_free) = ends.free_ends();
            let edge = |free: bool| if free { 0 } else { GAP as i16 };
            for band in [BAND, -1] {
                for (s1, s2) in random_pairs(1000, 0xE7D5 + (band + 1) as u64) {
                    align_ends_with_buf(&s1, &s2, MATCH, MM, GAP, band, ends, &mut buf);
                    let sc = [buf.al0.clone(), buf.al1.clone()];
                    let scores = VectorizedAlignScores {
                        match_score: MATCH as i16,
                        mismatch: MM as i16,
                        gap_p: GAP as i16,
                        begin_gap_p: edge(begin_free),
                        end_gap_p: edge(end_free),
                        band,
                    };
                    let ve = align_vectorized(&s1, &s2, &scores);
                    assert_eq!(
                        score_ends(&sc, GAP, ends),
                        score_ends(&ve, GAP, ends),
                        "{ends:?} band={band}"
                    );
                }
            }
        }
    }

    /// Global agrees with the independent standard NW, `align_standard`.
    #[test]
    fn end_model_global_matches_align_standard() {
        let mut buf = AlignBuffers::new();
        for (s1, s2) in random_pairs(1000, 0x6C0B) {
            align_ends_with_buf(&s1, &s2, MATCH, MM, GAP, -1, EndModel::Global, &mut buf);
            let g = [buf.al0.clone(), buf.al1.clone()];
            let st = align_standard(&s1, &s2, MATCH, MM, GAP, -1);
            assert_eq!(
                score_ends(&g, GAP, EndModel::Global),
                score_ends(&st, GAP, EndModel::Global)
            );
        }
    }

    /// The homopolymer kernel, at `homo_gap_p == gap_p`, matches the scalar one
    /// under every end model.
    #[test]
    fn end_models_homo_kernel_matches_scalar() {
        let mut buf = AlignBuffers::new();
        let mut hbuf = AlignBuffers::new();
        for ends in END_MODELS {
            let params = AlignParams {
                backend: AlignBackend::Nw,
                end_model: ends,
                wfa_max_edits: 0,
                match_score: MATCH,
                mismatch: MM,
                gap_p: GAP,
                gap_open_p: 0,
                homo_gap_p: GAP,
                use_kmers: false,
                kdist_cutoff: 0.42,
                screen_backend: ScreenBackend::Kmer,
                minimizer_k: crate::minimizers::MINIMIZER_K,
                minimizer_w: crate::minimizers::MINIMIZER_W,
                screen_audit: false,
                kmer_size: 5,
                band: BAND,
                vectorized: false,
                gapless: false,
                batch_align: false,
            };
            for (s1, s2) in random_pairs(500, 0x40B0) {
                align_ends_with_buf(&s1, &s2, MATCH, MM, GAP, BAND, ends, &mut buf);
                align_endsfree_homo_with_buf(&s1, &s2, &params, &mut hbuf);
                let a = [buf.al0.clone(), buf.al1.clone()];
                let h = [hbuf.al0.clone(), hbuf.al1.clone()];
                assert_eq!(
                    score_ends(&a, GAP, ends),
                    score_ends(&h, GAP, ends),
                    "{ends:?}"
                );
            }
        }
    }

    /// A deletion at either end is free only where the model frees that end.
    #[test]
    fn end_models_charge_terminal_deletions() {
        // 52 nt, 51 shared columns of matches (255) once the extra base is gapped.
        let s1 = encode("AACAGCGCAAACCAACTCGCTAGCTAGCAAAATCTTGTGTTTCTGCCTAGCG");
        let lead_del = s1[1..].to_vec();
        let trail_del = s1[..s1.len() - 1].to_vec();
        let mut buf = AlignBuffers::new();
        let mut score = |s2: &[u8], ends: EndModel| {
            align_ends_with_buf(&s1, s2, 5, -4, -8, -1, ends, &mut buf);
            score_ends(&[buf.al0.clone(), buf.al1.clone()], -8, ends)
        };
        assert_eq!(score(&lead_del, EndModel::EndsFree), 255);
        assert_eq!(score(&lead_del, EndModel::Free3p), 247);
        assert_eq!(score(&lead_del, EndModel::Global), 247);
        assert_eq!(score(&trail_del, EndModel::EndsFree), 255);
        assert_eq!(score(&trail_del, EndModel::Free3p), 255);
        assert_eq!(score(&trail_del, EndModel::Global), 247);
    }

    /// WFA finds NW's optimum under every end model.
    #[test]
    #[cfg(feature = "wfa")]
    fn end_models_wfa_matches_nw() {
        let mut nw = AlignBuffers::new();
        let mut wf = AlignBuffers::new();
        for ends in END_MODELS {
            for band in [BAND, -1] {
                for (s1, s2) in random_pairs(500, 0x3FA + (band + 1) as u64) {
                    align_ends_with_buf(&s1, &s2, MATCH, MM, GAP, band, ends, &mut nw);
                    align_wfa_endsfree_with_buf(
                        &s1,
                        &s2,
                        MATCH,
                        MM,
                        GAP,
                        0,
                        band,
                        ends,
                        i32::MAX,
                        &mut wf,
                    );
                    let a = [nw.al0.clone(), nw.al1.clone()];
                    let w = [wf.al0.clone(), wf.al1.clone()];
                    assert_eq!(
                        score_ends(&a, GAP, ends),
                        score_ends(&w, GAP, ends),
                        "{ends:?} band={band}"
                    );
                }
            }
        }
    }

    /// The cached per-thread WFA aligner must not carry free-end limits from
    /// one end model into the next: after ends-free calls, `global` must still
    /// find NW's global optimum (#289).
    #[test]
    #[cfg(feature = "wfa")]
    fn end_model_global_after_ends_free_same_thread() {
        let pairs = random_pairs(300, 0x1EA7);
        let mut nw = AlignBuffers::new();
        let mut wf = AlignBuffers::new();
        for (s1, s2) in &pairs {
            align_wfa_endsfree_with_buf(
                s1,
                s2,
                MATCH,
                MM,
                GAP,
                0,
                BAND,
                EndModel::EndsFree,
                i32::MAX,
                &mut wf,
            );
            align_ends_with_buf(s1, s2, MATCH, MM, GAP, BAND, EndModel::Global, &mut nw);
            align_wfa_endsfree_with_buf(
                s1,
                s2,
                MATCH,
                MM,
                GAP,
                0,
                BAND,
                EndModel::Global,
                i32::MAX,
                &mut wf,
            );
            let a = [nw.al0.clone(), nw.al1.clone()];
            let w = [wf.al0.clone(), wf.al1.clone()];
            assert_eq!(
                score_ends(&a, GAP, EndModel::Global),
                score_ends(&w, GAP, EndModel::Global)
            );
        }
    }

    /// C WFA2-lib ends-free misses that the adapter's corrected mode fixes
    /// (`Compat::Corrected`, HPCBio/wfa2lib-rs#32). C `3282f83` scores these
    /// below the optimum, and the port does too in its default C mode:
    ///
    /// - Trailing end (Marco-Sola-Lab/WFA2-lib#102): a mismatch plus a free
    ///   trailing end-gap where the optimum places an interior gap one column
    ///   in (C 346, optimum 347).
    /// - Periodic sequence (HPCBio/wfa2lib-rs#37): free begin-gaps one repeat
    ///   unit off the true diagonal (C 40, optimum 47).
    #[test]
    #[cfg(feature = "wfa")]
    fn wfa_endsfree_corrected_c_misses() {
        let cases: [(&str, &str, i32); 2] = [
            (
                "TAACGACGAACGAGTTTCTAAACCAAAGAACGTAACAAGGAGTTGCCTCTTAGCCTTGGCCTACGCAGGAA",
                "TAACGACGAACGAGTTTCTAAACCAAAGAACGTAACAAGGAGTTGCCTCTTAGCCTTGGCCTACGCAGGGAA",
                347,
            ),
            ("ACGTACGTACGT", "ACGACGTACGT", 47),
        ];
        for (a, b, opt) in cases {
            let (s1, s2) = (encode(a), encode(b));
            let ef = align_endsfree(&s1, &s2, 5, -4, -8, -1);
            assert_eq!(score_alignment(&ef, 5, -4, -8), opt, "{a} / {b}");

            let mut buf = AlignBuffers::new();
            align_wfa_endsfree_with_buf(
                &s1,
                &s2,
                5,
                -4,
                -8,
                0,
                -1,
                EndModel::EndsFree,
                i32::MAX,
                &mut buf,
            );
            let wfa = [buf.al0.clone(), buf.al1.clone()];
            assert_eq!(score_alignment(&wfa, 5, -4, -8), opt, "{a} / {b}");
        }
    }

    /// Randomized parity stress test: WFA must match `align_endsfree`'s optimal
    /// score across many random pairs (varied lengths, indels). Run explicitly:
    ///   just test --features wfa --lib -- --ignored sweep_wfa_parity --nocapture
    #[test]
    #[ignore]
    #[cfg(feature = "wfa")]
    fn sweep_wfa_parity() {
        let nts = [1u8, 2, 3, 4];
        let mut st: u64 = 0x1234_5678_9ABC_DEF0;
        let rng = |st: &mut u64, m: usize| {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*st >> 33) as usize) % m
        };
        // Bucket failures by number of edits to test the hypothesis that
        // divergence (not a logic bug) drives disagreement. DADA2 only aligns
        // k-mer-screened, very-similar pairs, so the low-edit buckets are the
        // ones that matter.
        let mut fails_by_edits = [0u32; 9];
        let mut total_by_edits = [0u32; 9];
        for _ in 0..10_000 {
            let len = 40 + rng(&mut st, 210); // 40..250, amplicon-ish
            let s1: Vec<u8> = (0..len).map(|_| nts[rng(&mut st, 4)]).collect();
            let mut s2 = s1.clone();
            let nedits = rng(&mut st, 9); // 0..8
            for _ in 0..nedits {
                if s2.is_empty() {
                    break;
                }
                let p = rng(&mut st, s2.len());
                match rng(&mut st, 3) {
                    0 => s2[p] = nts[rng(&mut st, 4)],
                    1 => s2.insert(p, nts[rng(&mut st, 4)]),
                    _ => {
                        s2.remove(p);
                    }
                }
            }
            if s2.len() < 3 {
                continue;
            }
            let ef = align_endsfree(&s1, &s2, 5, -4, -8, -1);
            let mut buf = AlignBuffers::new();
            align_wfa_endsfree_with_buf(
                &s1,
                &s2,
                5,
                -4,
                -8,
                0,
                -1,
                EndModel::EndsFree,
                i32::MAX,
                &mut buf,
            );
            let wfa = [buf.al0.clone(), buf.al1.clone()];
            total_by_edits[nedits] += 1;
            if score_alignment(&ef, 5, -4, -8) != score_alignment(&wfa, 5, -4, -8) {
                fails_by_edits[nedits] += 1;
            }
        }
        for e in 0..9 {
            println!(
                "  edits={e}: {}/{} disagree",
                fails_by_edits[e], total_by_edits[e]
            );
        }
        // With the fork's corrected mode (`Compat::Corrected`) WFA reaches
        // `align_endsfree`'s optimum on every pair; in C mode 332/10,000
        // disagreed (#51).
        let low_edit_fails: u32 = fails_by_edits[..=4].iter().sum();
        let total_fails: u32 = fails_by_edits.iter().sum();
        assert_eq!(
            total_fails, 0,
            "{total_fails} disagree ({low_edit_fails} at <=4 edits)"
        );
    }

    #[test]
    fn test_align_endsfree_identical_short() {
        let s = encode("ACGTACGTACGT");
        check_endsfree_score(&s, &s, 60, "identical-short"); // 12 matches * 5
    }

    #[test]
    fn test_align_endsfree_one_sub() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGTTCGTACGT"); // one sub at pos 4
        check_endsfree_score(&s1, &s2, 11 * 5 + (-4), "one-sub");
    }

    #[test]
    fn test_align_endsfree_one_gap() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGACGTACGT"); // one deletion (11 matches, 1 interior gap)
        check_endsfree_score(&s1, &s2, 11 * 5 + (-8), "one-gap");
    }

    // -----------------------------------------------------------------------
    // Rolling-buffer differential test (issue #127)
    // -----------------------------------------------------------------------
    // Verbatim copy of the pre-#127 full-matrix `align_vectorized_with_buf`,
    // kept as a byte-identity oracle for the 3-row rolling `d16` rewrite. The
    // rolling version must produce the *same alignment strings*, not merely the
    // same optimal score (which `sweep_vectorized_parity` already checks against
    // `align_endsfree`) — a score-equal but differently-placed gap would change
    // `al2subs` output and therefore the error model.
    #[allow(clippy::needless_range_loop)]
    fn align_vectorized_reference(
        s1_in: &[u8],
        s2_in: &[u8],
        scores: &VectorizedAlignScores,
        buf: &mut AlignBuffers,
    ) {
        let VectorizedAlignScores {
            match_score,
            mismatch,
            gap_p,
            begin_gap_p,
            end_gap_p,
            band,
        } = *scores;
        // Ensure s1 is the shorter sequence; record whether we swapped.
        let swap = s1_in.len() > s2_in.len();
        let (s1, s2) = if swap { (s2_in, s1_in) } else { (s1_in, s2_in) };
        let len1 = s1.len();
        let len2 = s2.len();

        let band = if band < 0 { len2 as i32 } else { band };
        let band_usize = band as usize;

        // Compressed matrix dimensions (diagonal layout).
        // Column index for original cell (i,j): (2*start_col + j - i) / 2
        let start_col = 1 + band_usize.min(len1).div_ceil(2);
        let ncol = 2 + start_col + (band_usize + len2 - len1).min(len2) / 2;
        let nrow = len1 + len2 + 1;

        reset_buf(&mut buf.d16, ncol * nrow, 0i16);
        reset_buf(&mut buf.p8, ncol * nrow, 0u8);
        reset_buf(&mut buf.diag_buf, ncol, 0i16);
        let d = &mut buf.d16[..ncol * nrow];
        let p = &mut buf.p8[..ncol * nrow];
        let diag_buf = &mut buf.diag_buf[..ncol];

        // Sentinel fill: columns 0,1 and ncol-2,ncol-1 in every row act as hard
        // band boundaries.  fill_val is chosen so fill_val + gap_p doesn't overflow.
        let min_score = mismatch.min(gap_p).min(match_score).min(0);
        let fill_val = i16::MIN.wrapping_sub(min_score);
        for row in 0..nrow {
            d[row * ncol] = fill_val;
            d[row * ncol + 1] = fill_val;
            d[row * ncol + ncol - 2] = fill_val;
            d[row * ncol + ncol - 1] = fill_val;
        }

        // Starting cell (0,0) in compressed coordinates.
        d[start_col] = 0;
        p[start_col] = 0;

        // Fill "left column" (gaps in s2 at the start of s1) — ends-free edge.
        {
            let mut row = 1usize;
            let mut col = start_col - 1;
            let mut d_free = begin_gap_p;
            let limit = 1 + band_usize.min(len1);
            while row < limit {
                d[row * ncol + col] = d_free;
                p[row * ncol + col] = 3;
                if row.is_multiple_of(2) {
                    col = col.saturating_sub(1);
                }
                row += 1;
                d_free = d_free.saturating_add(begin_gap_p);
            }
        }

        // Fill "top row" (gaps in s1 at the start of s2) — ends-free edge.
        {
            let mut row = 1usize;
            let mut col = start_col;
            let mut d_free = begin_gap_p;
            let limit = 1 + (band_usize + len2 - len1).min(len2);
            while row < limit {
                d[row * ncol + col] = d_free;
                p[row * ncol + col] = 2;
                if row % 2 == 1 {
                    col += 1;
                }
                row += 1;
                d_free = d_free.saturating_add(begin_gap_p);
            }
        }

        // Main DP: iterate over anti-diagonals (row = i + j).
        let mut row = 2usize;
        let mut col_min = start_col;
        let mut col_max = start_col;
        let mut i_max = 0i64; // 0-indexed into s1 (decrements along anti-diag)
        let mut j_min = 0usize; // 0-indexed into s2 (increments along anti-diag)
        let mut even = true;
        let mut recalc_left = false;
        let mut recalc_right = false;

        while row <= len1 + len2 {
            let n = col_max - col_min + 1;

            // --- Fill diag_buf for this anti-diagonal ---
            // Cell (i,j) in the original NW matrix uses s1[i-1] vs s2[j-1].
            // Here i_max / j_min are 0-indexed, so s1[i_max] vs s2[j_min].
            //
            // The active band can extend one cell past the valid sequence range at
            // the lower-right corner (equal-length sequences, banded mode).  The
            // C++ reference reads s2[len2] in that case (null-terminator UB).
            // We guard with explicit bounds checks and use fill_val so the sentinel
            // columns in d suppress any influence on the traceback.
            {
                let base = (row - 2) * ncol + col_min;
                let d_prev2 = &d[base..base + n];
                let diag_out = &mut diag_buf[col_min..col_min + n];

                // The in-bounds cells of this anti-diagonal form a contiguous range
                // [k_lo, k_hi): `si = i_max - k` in [0, len1) and `sj = j_min + k`
                // in [0, len2). Hoisting that bounds test out of the per-cell loop
                // (computing the range once) lets the hot middle run guard-free with
                // sequential `s1`/`s2` walks — matching R's branchless scalar
                // diag-fill — while staying memory-safe (no null-terminator UB).
                // Cells outside the range take `fill_val`; sentinel `d` columns then
                // suppress any influence on the traceback.
                let k_lo = (i_max - len1 as i64 + 1).clamp(0, n as i64) as usize;
                let k_hi = (i_max + 1)
                    .min(len2 as i64 - j_min as i64)
                    .clamp(0, n as i64) as usize;
                let k_hi = k_hi.max(k_lo);

                // Boundary cells (si ≥ len1 below k_lo; si < 0 or sj ≥ len2 at/above
                // k_hi): out of range.
                for (dst, &prev) in diag_out[..k_lo].iter_mut().zip(&d_prev2[..k_lo]) {
                    *dst = prev.saturating_add(fill_val);
                }
                for (dst, &prev) in diag_out[k_hi..].iter_mut().zip(&d_prev2[k_hi..]) {
                    *dst = prev.saturating_add(fill_val);
                }

                // In-bounds middle, guard-free. `s2` is read forward; `s1` in reverse
                // (si decreases as k increases). The slice bounds are provably valid
                // because every k in [k_lo, k_hi) maps to an in-range si/sj.
                if k_lo < k_hi {
                    let s1_mid =
                        &s1[(i_max - (k_hi as i64 - 1)) as usize..=(i_max - k_lo as i64) as usize];
                    let s2_mid = &s2[j_min + k_lo..j_min + k_hi];
                    for (((dst, &prev), &a), &b) in diag_out[k_lo..k_hi]
                        .iter_mut()
                        .zip(&d_prev2[k_lo..k_hi])
                        .zip(s1_mid.iter().rev())
                        .zip(s2_mid.iter())
                    {
                        let score = if a == b { match_score } else { mismatch };
                        *dst = prev.saturating_add(score);
                    }
                }
            }

            // --- Compute d/p for this row using the previous row ---
            // left  = d[(row-1)*ncol + col_min - even]
            // up    = d[(row-1)*ncol + col_min + 1 - even]
            // out   = d[row*ncol + col_min]
            let even_off = if even { 1 } else { 0 }; // even=true → subtract 1
            let prev_base = (row - 1) * ncol;
            let left_off = prev_base + col_min - even_off;
            let up_off = prev_base + col_min + 1 - even_off;
            let _out_off = row * ncol + col_min;

            // Split d into previous-row (read) and current-row (write) slices.
            let (d_prev_part, d_cur_part) = d.split_at_mut(row * ncol);
            let d_prev = &d_prev_part[prev_base..];
            let d_cur = &mut d_cur_part[..ncol];

            let (p_prev_part, p_cur_part) = p.split_at_mut(row * ncol);
            let _ = p_prev_part; // unused; p_cur accessed via index below
            let p_cur = &mut p_cur_part[..ncol];

            dploop(
                d_cur,
                p_cur,
                d_prev,
                diag_buf,
                left_off - prev_base, // relative to d_prev
                up_off - prev_base,
                col_min, // relative to d_cur / p_cur
                col_min,
                n,
                gap_p,
                swap,
            );

            // --- Band transition: widen active columns at wedge boundaries ---
            // C++ decrements j_min unconditionally (unsigned underflow 0 → SIZE_MAX).
            // The next main-update iteration increments it back to 0.  Using
            // wrapping_sub matches this; the intervening diag_buf fill safely
            // handles the out-of-range index via the bounds guard above.
            if row == band_usize.min(len1) {
                col_min = col_min.saturating_sub(1);
                i_max += 1;
                j_min = j_min.wrapping_sub(1);
            }
            if row == (band_usize + len2 - len1).min(len2) {
                col_max += 1;
            }

            // --- End-gap recalculation (when end_gap_p > gap_p, e.g. ends-free) ---
            // left_off and up_off are absolute indices into d (= prev_base + relative).
            if end_gap_p > gap_p {
                // Left boundary: gap in s2 extending to end of s1
                if recalc_left {
                    let d_free = d[left_off].saturating_add(end_gap_p);
                    let cur = d[row * ncol + col_min];
                    let pcur = p[row * ncol + col_min];
                    if d_free > cur {
                        d[row * ncol + col_min] = d_free;
                        p[row * ncol + col_min] = 2;
                    } else if !(d_free != cur || !swap && pcur != 1 || swap && pcur == 2) {
                        p[row * ncol + col_min] = 2;
                    }
                }
                if i_max == len1 as i64 - 1 {
                    recalc_left = true;
                }

                // Right boundary: gap in s1 extending to end of s2
                if recalc_right {
                    let d_free = d[up_off + col_max - col_min].saturating_add(end_gap_p);
                    let cur = d[row * ncol + col_max];
                    let pcur = p[row * ncol + col_max];
                    if d_free > cur {
                        d[row * ncol + col_max] = d_free;
                        p[row * ncol + col_max] = 3;
                    } else if !(d_free != cur || !swap && pcur == 3 || swap && pcur != 1) {
                        p[row * ncol + col_max] = 3;
                    }
                }
                let j_max_1idx = row.div_ceil(2) + col_max - start_col;
                if j_max_1idx == len2 {
                    recalc_right = true;
                }
            }

            // --- Update col_min, col_max, i_max, j_min for next anti-diagonal ---
            // j_min uses wrapping arithmetic because the band transition above may
            // set it to usize::MAX (matching C++ unsigned underflow); the increment
            // here wraps it back to 0.
            let band_mod2 = band % 2;
            if (row as i32) < band && (row as i32) < len1 as i32 {
                // Upper triangle for s1
                if even {
                    col_min = col_min.saturating_sub(1);
                }
                i_max += 1;
            } else if i_max < (len1 as i64) - 1 {
                // Banded area
                if band_mod2 == 0 {
                    if even {
                        j_min = j_min.wrapping_add(1);
                    } else {
                        i_max += 1;
                    }
                } else if even {
                    col_min = col_min.saturating_sub(1);
                    i_max += 1;
                } else {
                    col_min += 1;
                    j_min = j_min.wrapping_add(1);
                }
            } else {
                // Lower triangle for s1
                if !even {
                    col_min += 1;
                }
                j_min = j_min.wrapping_add(1);
            }

            let top_limit = (band_usize + len2 - len1).min(len2);
            if row < top_limit {
                if !even {
                    col_max += 1;
                }
            } else if row.div_ceil(2) + col_max - start_col < len2 {
                let full_band = band_usize + len2 - len1;
                if full_band.is_multiple_of(2) {
                    if even {
                        col_max = col_max.saturating_sub(1);
                    } else {
                        col_max += 1;
                    }
                }
                // no action for odd full_band
            } else if even {
                col_max = col_max.saturating_sub(1);
            }

            row += 1;
            even = !even;
        }

        // --- Traceback through compressed p matrix ---
        // Reborrow via disjoint fields: p8 (shared) + al0/al1 (mutable each) are
        // three distinct fields of `buf`, so NLL permits holding them simultaneously.
        let p_ro = &buf.p8[..ncol * nrow];
        let al0 = &mut buf.al0;
        let al1 = &mut buf.al1;
        al0.clear();
        al1.clear();
        al0.reserve(len1 + len2);
        al1.reserve(len1 + len2);

        let mut i = len1;
        let mut j = len2;
        while i > 0 || j > 0 {
            // Compressed column: (2*start_col + j - i) / 2  (C-style truncating division).
            // j - i can be odd, which is why C++ just truncates — the correct column
            // for (i,j) in the anti-diagonal layout is floor((2*start_col + j - i) / 2).
            let col_signed = 2 * start_col as i64 + j as i64 - i as i64;
            debug_assert!(
                col_signed >= 0,
                "vectorized traceback: col_signed={col_signed} < 0 at i={i} j={j}"
            );
            let col = (col_signed / 2) as usize;
            match p_ro[(i + j) * ncol + col] {
                1 => {
                    al0.push(s1[i - 1]);
                    al1.push(s2[j - 1]);
                    i -= 1;
                    j -= 1;
                }
                2 => {
                    al0.push(b'-');
                    al1.push(s2[j - 1]);
                    j -= 1;
                }
                3 => {
                    al0.push(s1[i - 1]);
                    al1.push(b'-');
                    i -= 1;
                }
                v => panic!("vectorized traceback: invalid pointer {v} at i={i} j={j}"),
            }
        }
        al0.reverse();
        al1.reverse();

        // Restore original input ordering if we swapped the DP inputs.
        if swap {
            std::mem::swap(&mut buf.al0, &mut buf.al1);
        }
    }

    /// A/B the rolling-buffer DP against the retained full-matrix reference on
    /// synthetic pairs at both platforms' geometries.
    ///
    ///     cargo test --release -- --ignored bench_rolling_d16 --nocapture
    ///
    /// NOTE: this machine is not the benchmark node. The change is a
    /// memory-traffic reduction, so a laptop with large caches and high
    /// per-core bandwidth will *understate* the win — especially for the
    /// long-read geometry, whose 199 KB full matrix is the case that does not
    /// fit L2 on the target. Treat the ratio as a lower bound; see
    /// docs/findings/compare-screen-vs-align.md.
    #[test]
    #[ignore]
    fn bench_rolling_d16() {
        let mut state = 0x243F6A88_85A308D3u64;
        for &(len, band, label) in &[
            (240usize, 16i32, "MiSeq R1  (240bp, band 16)"),
            (160, 16, "MiSeq R2  (160bp, band 16)"),
            (1455, 32, "PacBio    (1455bp, band 32)"),
        ] {
            let s1: Vec<u8> = (0..len)
                .map(|_| 1 + (rng_next(&mut state) % 4) as u8)
                .collect();
            let mut s2 = s1.clone();
            for k in (0..len).step_by(50) {
                s2[k] = 1 + (s2[k] % 4);
            }
            let scores = VectorizedAlignScores {
                match_score: 5,
                mismatch: -4,
                gap_p: -8,
                begin_gap_p: 0,
                end_gap_p: 0,
                band,
            };
            let iters = if len > 1000 { 2_000 } else { 20_000 };
            let cells = (2 * len + 1) * (band as usize + 1);

            let mut buf = AlignBuffers::new();
            let mut time = |f: &mut dyn FnMut(&mut AlignBuffers)| {
                for _ in 0..iters / 10 {
                    f(&mut buf);
                }
                let t = std::time::Instant::now();
                for _ in 0..iters {
                    f(&mut buf);
                }
                t.elapsed().as_secs_f64() / iters as f64 * 1e9
            };
            let new_ns =
                time(&mut |b: &mut AlignBuffers| align_vectorized_with_buf(&s1, &s2, &scores, b));
            let old_ns =
                time(&mut |b: &mut AlignBuffers| align_vectorized_reference(&s1, &s2, &scores, b));
            println!(
                "  {label}: full-matrix {old_ns:>8.0} ns ({:.2} ns/cell)  ->  rolling {new_ns:>8.0} ns ({:.2} ns/cell)   {:.2}x",
                old_ns / cells as f64,
                new_ns / cells as f64,
                old_ns / new_ns
            );
        }
    }

    /// The same A/B run on N threads at once. The rolling buffer is a
    /// *memory-traffic* change, so its effect should appear only when enough
    /// cores contend for bandwidth — the condition on the 24-thread benchmark
    /// node, which a single-threaded bench cannot reproduce at all.
    ///
    ///     cargo test --release -- --ignored bench_rolling_d16_threaded --nocapture
    #[test]
    #[ignore]
    fn bench_rolling_d16_threaded() {
        for &(len, band, label) in &[
            (240usize, 16i32, "MiSeq R1  (240bp, band 16)"),
            (1455, 32, "PacBio    (1455bp, band 32)"),
        ] {
            println!("  {label}");
            // Ladder defaults to 1..=8 but should be taken up to the node's
            // full core count — bandwidth contention is the whole hypothesis,
            // and it does not appear until the cores are saturated:
            //   DADA2RS_BENCH_THREADS=1,2,4,8,12,24 cargo test --release ...
            let ladder: Vec<usize> = match std::env::var("DADA2RS_BENCH_THREADS") {
                Ok(v) => v
                    .split(',')
                    .filter_map(|x| x.trim().parse().ok())
                    .filter(|&n: &usize| n > 0)
                    .collect(),
                Err(_) => vec![1, 2, 4, 8],
            };
            for &nthreads in &ladder {
                let mut out = Vec::new();
                for reference in [true, false] {
                    let elapsed: f64 = std::thread::scope(|sc| {
                        let hs: Vec<_> = (0..nthreads)
                            .map(|t| {
                                sc.spawn(move || {
                                    let mut st = 0x243F6A88_85A308D3u64 ^ (t as u64);
                                    let s1: Vec<u8> = (0..len)
                                        .map(|_| 1 + (rng_next(&mut st) % 4) as u8)
                                        .collect();
                                    let mut s2 = s1.clone();
                                    for k in (0..len).step_by(50) {
                                        s2[k] = 1 + (s2[k] % 4);
                                    }
                                    let scores = VectorizedAlignScores {
                                        match_score: 5,
                                        mismatch: -4,
                                        gap_p: -8,
                                        begin_gap_p: 0,
                                        end_gap_p: 0,
                                        band,
                                    };
                                    let iters = if len > 1000 { 1_000 } else { 10_000 };
                                    let mut buf = AlignBuffers::new();
                                    for _ in 0..iters / 10 {
                                        align_vectorized_with_buf(&s1, &s2, &scores, &mut buf);
                                    }
                                    let t0 = std::time::Instant::now();
                                    for _ in 0..iters {
                                        if reference {
                                            align_vectorized_reference(&s1, &s2, &scores, &mut buf);
                                        } else {
                                            align_vectorized_with_buf(&s1, &s2, &scores, &mut buf);
                                        }
                                    }
                                    t0.elapsed().as_secs_f64() / iters as f64 * 1e9
                                })
                            })
                            .collect();
                        hs.into_iter().map(|h| h.join().unwrap()).sum::<f64>() / nthreads as f64
                    });
                    out.push(elapsed);
                }
                println!(
                    "    {nthreads:>2} thread(s): full-matrix {:>8.0} ns  ->  rolling {:>8.0} ns   {:.2}x",
                    out[0],
                    out[1],
                    out[0] / out[1]
                );
            }
        }
    }

    /// Deterministic xorshift so failures are reproducible without a dep.
    fn rng_next(state: &mut u64) -> u64 {
        let mut x = *state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        *state = x;
        x
    }

    /// Fuzz the rolling-buffer DP against the full-matrix reference and require
    /// byte-identical `al0`/`al1`.
    #[test]
    fn rolling_d16_matches_full_matrix() {
        let mut state = 0x2545F491_4F6CDD1Du64;
        let mut checked = 0usize;
        // Length pairs cover equal, shorter-first, longer-first and the
        // band-degenerate cases; bands cover both parities and unbanded (-1).
        for &(l1, l2) in &[
            (1usize, 1usize),
            (1, 5),
            (5, 1),
            (2, 3),
            (10, 10),
            (10, 13),
            (13, 10),
            (17, 16),
            (16, 17),
            (33, 33),
            (40, 40),
            (40, 55),
            (55, 40),
            (64, 64),
            (100, 97),
            (97, 100),
            (128, 128),
            (240, 240),
            (160, 160),
            (240, 160),
            (160, 240),
            (300, 299),
        ] {
            for &band in &[-1i32, 1, 2, 3, 4, 8, 15, 16, 17, 32, 64] {
                for trial in 0..12 {
                    // Trial 0 makes the sequences identical (the common case in
                    // production); later trials diverge progressively.
                    let s1: Vec<u8> = (0..l1)
                        .map(|_| 1 + (rng_next(&mut state) % 4) as u8)
                        .collect();
                    let s2: Vec<u8> = if trial == 0 && l1 == l2 {
                        s1.clone()
                    } else {
                        let mut v = if l2 <= l1 {
                            s1[..l2.min(l1)].to_vec()
                        } else {
                            s1.clone()
                        };
                        v.resize(l2, 1);
                        // Mutate an increasing fraction of positions.
                        for slot in v.iter_mut() {
                            if rng_next(&mut state) % 16 < trial as u64 {
                                *slot = 1 + (rng_next(&mut state) % 4) as u8;
                            }
                        }
                        v
                    };
                    for &end_gap_p in &[0i16, -8] {
                        let scores = VectorizedAlignScores {
                            match_score: 5,
                            mismatch: -4,
                            gap_p: -8,
                            begin_gap_p: end_gap_p,
                            end_gap_p,
                            band,
                        };
                        let mut a = AlignBuffers::new();
                        let mut b = AlignBuffers::new();
                        align_vectorized_with_buf(&s1, &s2, &scores, &mut a);
                        align_vectorized_reference(&s1, &s2, &scores, &mut b);
                        assert_eq!(
                            (&a.al0, &a.al1),
                            (&b.al0, &b.al1),
                            "rolling d16 diverged from the full-matrix reference: \
                             l1={l1} l2={l2} band={band} end_gap_p={end_gap_p} trial={trial}\n\
                             s1={s1:?}\ns2={s2:?}"
                        );
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 5000, "fuzz coverage too thin: {checked}");
    }

    /// Buffers are reused across calls in production (`map_init` hands each
    /// rayon worker one `AlignBuffers`). A rolling slot therefore carries stale
    /// values from a *previous, longer* alignment — the case a fresh-buffer
    /// test cannot reach. Replay a descending-length sequence through a single
    /// reused buffer and require the same output as fresh buffers.
    #[test]
    fn rolling_d16_survives_buffer_reuse() {
        let mut state = 0x9E3779B9_7F4A7C15u64;
        let scores = VectorizedAlignScores {
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            begin_gap_p: 0,
            end_gap_p: 0,
            band: 16,
        };
        let mut reused = AlignBuffers::new();
        for &len in &[400usize, 240, 239, 120, 33, 32, 7, 250, 3, 260] {
            let s1: Vec<u8> = (0..len)
                .map(|_| 1 + (rng_next(&mut state) % 4) as u8)
                .collect();
            let mut s2 = s1.clone();
            for k in (0..len).step_by(7) {
                s2[k] = 1 + (s2[k] % 4);
            }
            let mut fresh = AlignBuffers::new();
            align_vectorized_with_buf(&s1, &s2, &scores, &mut fresh);
            align_vectorized_with_buf(&s1, &s2, &scores, &mut reused);
            assert_eq!(
                (&reused.al0, &reused.al1),
                (&fresh.al0, &fresh.al1),
                "reused buffer diverged from a fresh one at len={len}"
            );
        }
    }

    #[test]
    fn test_vectorized_vs_endsfree_identical() {
        let s = encode("ACGTACGTACGT");
        compare_alignments(&s, &s, "identical-short");
    }

    #[test]
    fn test_vectorized_vs_endsfree_one_sub() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGTTCGTACGT");
        compare_alignments(&s1, &s2, "one-sub");
    }

    #[test]
    fn test_vectorized_vs_endsfree_one_gap() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGACGTACGT");
        compare_alignments(&s1, &s2, "one-gap");
    }

    #[test]
    fn test_vectorized_vs_endsfree_equal_length_240() {
        let nts: [u8; 4] = [1, 2, 3, 4];
        let mut state: u64 = 99991;
        let next_nt = |st: &mut u64| -> u8 {
            *st = st
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            nts[((*st >> 33) as usize) % 4]
        };
        let s1: Vec<u8> = (0..240).map(|_| next_nt(&mut state)).collect();
        compare_alignments(&s1, &s1.clone(), "identical-240");

        let mut s2 = s1.clone();
        s2[239] ^= 3;
        compare_alignments(&s1, &s2, "last-mismatch-240");
    }

    #[test]
    fn test_vectorized_vs_endsfree_divergent_240() {
        let nts: [u8; 4] = [1, 2, 3, 4];
        let mut state: u64 = 12345;
        let next_nt = |st: &mut u64| -> u8 {
            *st = st
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            nts[((*st >> 33) as usize) % 4]
        };
        let s1: Vec<u8> = (0..240).map(|_| next_nt(&mut state)).collect();
        let mut s2 = s1.clone();
        for i in (0..240).step_by(50) {
            // `%` binds tighter than `^`; parenthesised to say so, not to change it.
            s2[i] = nts[((s2[i] as usize) % 4) ^ 1];
        }
        compare_alignments(&s1, &s2, "divergent-240");
    }

    #[test]
    fn test_vectorized_vs_endsfree_different_lengths() {
        let s1 = encode("ACGTACGTACGT");
        let s2 = encode("ACGTACGTACGTAC"); // s2 longer
        compare_alignments(&s1, &s2, "diff-len-short");

        let nts: [u8; 4] = [1, 2, 3, 4];
        let mut state: u64 = 77777;
        let next_nt = |st: &mut u64| -> u8 {
            *st = st
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            nts[((*st >> 33) as usize) % 4]
        };
        let s1: Vec<u8> = (0..230).map(|_| next_nt(&mut state)).collect();
        let s2: Vec<u8> = (0..240).map(|_| next_nt(&mut state)).collect();
        compare_alignments(&s1, &s2, "diff-len-230-vs-240");
    }

    /// Randomized parity stress test for the diag-fill band-corner range
    /// arithmetic: `align_vectorized` must match `align_endsfree`'s optimal
    /// score across many random pairs (varied lengths, indels, bands). Run
    /// explicitly (it does ~30k alignments):
    ///   cargo test --release -- --ignored sweep_vectorized_parity --nocapture
    #[test]
    #[ignore]
    fn sweep_vectorized_parity() {
        let nts = [1u8, 2, 3, 4];
        let mut st: u64 = 0x9E37_79B9_7F4A_7C15;
        let rng = |st: &mut u64, m: usize| {
            *st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*st >> 33) as usize) % m
        };
        let mut fails = 0;
        for _ in 0..10_000 {
            let len = 5 + rng(&mut st, 60);
            let s1: Vec<u8> = (0..len).map(|_| nts[rng(&mut st, 4)]).collect();
            let mut s2 = s1.clone();
            for _ in 0..rng(&mut st, 5) {
                if s2.is_empty() {
                    break;
                }
                let p = rng(&mut st, s2.len());
                match rng(&mut st, 3) {
                    0 => s2[p] = nts[rng(&mut st, 4)],       // substitution
                    1 => s2.insert(p, nts[rng(&mut st, 4)]), // insertion
                    _ => {
                        s2.remove(p);
                    } // deletion
                }
            }
            if s2.len() < 3 {
                continue;
            }
            for &band in &[8i32, 16, 32] {
                let ef = align_endsfree(&s1, &s2, 5, -4, -8, band);
                let ve = align_vectorized(
                    &s1,
                    &s2,
                    &VectorizedAlignScores {
                        match_score: 5,
                        mismatch: -4,
                        gap_p: -8,
                        begin_gap_p: 0,
                        end_gap_p: 0,
                        band,
                    },
                );
                if score_alignment(&ef, 5, -4, -8) != score_alignment(&ve, 5, -4, -8) {
                    fails += 1;
                }
            }
        }
        assert_eq!(fails, 0, "vectorized/endsfree score parity must hold");
    }

    /// A distinct homopolymer gap penalty must route `raw_align` through the
    /// homopolymer-aware scalar DP, not the vectorized aligner (which has no
    /// homopolymer-gap support). Mirrors R DADA2 forcing VECTORIZED_ALIGNMENT
    /// off when HOMOPOLYMER_GAP_PENALTY != GAP_PENALTY (dada.R:229-230).
    #[test]
    fn homo_gap_penalty_routes_to_homopolymer_aligner() {
        // Unequal lengths force a gapped alignment (the gapless fast-path
        // requires equal lengths). This pair is chosen so the homopolymer-aware
        // and vectorized aligners place the gap *differently*: the cheap
        // homopolymer gap (-1) is preferred inside the A-run, while the uniform
        // gap (-8) vectorized path resolves it elsewhere — so the test
        // genuinely distinguishes which aligner ran.
        let s1 = encode("AGAAAAGGGGTTTAAAAAATTTTTCCCC");
        let s2 = encode("AAAAAGGGGTTTAAAAAATTTTTCCCC");

        let params = AlignParams {
            backend: AlignBackend::Nw,
            end_model: crate::nwalign::EndModel::EndsFree,
            wfa_max_edits: 0,
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            gap_open_p: 0,
            homo_gap_p: -1,
            use_kmers: true,
            kdist_cutoff: 0.42,
            screen_backend: ScreenBackend::Kmer,
            minimizer_k: crate::minimizers::MINIMIZER_K,
            minimizer_w: crate::minimizers::MINIMIZER_W,
            screen_audit: false,
            kmer_size: 5,
            band: 16,
            vectorized: true, // must be overridden by the homopolymer branch
            gapless: true,
            batch_align: false,
        };

        // Reference: the homopolymer-aware aligner called directly.
        let mut rbuf = AlignBuffers::new();
        align_endsfree_homo_with_buf(&s1, &s2, &params, &mut rbuf);
        let want = (rbuf.al0.clone(), rbuf.al1.clone());

        // Sanity: the vectorized aligner gives a *different* alignment here, so
        // this test genuinely distinguishes the dispatch (the pre-fix path used
        // vectorized and would silently drop the homopolymer penalty).
        let vec = align_vectorized(
            &s1,
            &s2,
            &VectorizedAlignScores {
                match_score: 5,
                mismatch: -4,
                gap_p: -8,
                begin_gap_p: 0,
                end_gap_p: 0,
                band: 16,
            },
        );
        assert_ne!(
            (vec[0].clone(), vec[1].clone()),
            want,
            "test precondition: vectorized and homopolymer alignments must differ"
        );

        // Dispatched path with vectorized=true AND a homopolymer penalty set.
        let mut r1 = Raw::new(s1, None, 10, false);
        let mut r2 = Raw::new(s2, None, 5, false);
        crate::kmers::raw_assign_kmers(&mut r1, params.kmer_size);
        crate::kmers::raw_assign_kmers(&mut r2, params.kmer_size);

        let mut buf = AlignBuffers::new();
        raw_align_with_buf(&r1, &r2, &params, &mut buf).expect("alignment produced");
        assert_eq!(
            (buf.al0.clone(), buf.al1.clone()),
            want,
            "homopolymer gap penalty must use the homopolymer-aware aligner, not vectorized"
        );
    }

    /// Without k-mers the gapless shortcut must not fire. R's raw_align leaves
    /// `kodist` at -1 unless `use_kmers`, so the final-subs pass (use_kmers =
    /// false, Rmain.cpp) always aligns. Taking the shortcut there shifted
    /// learn-errors transition counts against R (#277).
    #[test]
    fn gapless_shortcut_requires_kmers() {
        // Equal lengths, the last 4 bases shifted by one. A tail shorter than k
        // adds no shared k-mer, so the pair passes the gapless test; NW scores
        // higher with one interior gap plus a free end gap than with 4 mismatches.
        let s1 = encode("ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATGACGT");
        let s2 = encode("ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATGCGTA");
        let mut params = AlignParams {
            backend: AlignBackend::Nw,
            end_model: crate::nwalign::EndModel::EndsFree,
            wfa_max_edits: 0,
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            gap_open_p: 0,
            homo_gap_p: -8,
            use_kmers: true,
            kdist_cutoff: 0.42,
            screen_backend: ScreenBackend::Kmer,
            minimizer_k: crate::minimizers::MINIMIZER_K,
            minimizer_w: crate::minimizers::MINIMIZER_W,
            screen_audit: false,
            kmer_size: 5,
            band: 16,
            vectorized: true,
            gapless: true,
            batch_align: false,
        };
        let mut r1 = Raw::new(s1.clone(), None, 10, false);
        let mut r2 = Raw::new(s2.clone(), None, 5, false);
        crate::kmers::raw_assign_kmers(&mut r1, params.kmer_size);
        crate::kmers::raw_assign_kmers(&mut r2, params.kmer_size);

        let gapless = align_gapless(&s1, &s2);
        let nw = align_vectorized(
            &s1,
            &s2,
            &VectorizedAlignScores {
                match_score: 5,
                mismatch: -4,
                gap_p: -8,
                begin_gap_p: 0,
                end_gap_p: 0,
                band: 16,
            },
        );
        assert_ne!(
            gapless, nw,
            "test precondition: gapless and NW alignments must differ"
        );

        let al = raw_align(&r1, &r2, &params).expect("alignment produced");
        assert_eq!(
            al, gapless,
            "with k-mers, an indel-free pair takes the gapless shortcut"
        );

        params.use_kmers = false;
        let al = raw_align(&r1, &r2, &params).expect("alignment produced");
        assert_eq!(
            al, nw,
            "without k-mers, the pair must be aligned (R: kodist = -1)"
        );
    }

    /// Unequal lengths are never gapless by default (R's plain kord_dist, the
    /// non-x86 path). x86 R's kord_dist_SSEi compares over the shorter length,
    /// so a one-base extension passes there; DADA2RS_GAPLESS_X86 reproduces it.
    #[test]
    fn gapless_x86_compat_takes_unequal_lengths() {
        let s1 = encode("ACGTTGCAAGGCTTACCGATAGCTAGGCATCGATG");
        let mut s2 = s1.clone();
        s2.push(1); // one extra base at the 3' end
        let mut r1 = Raw::new(s1.clone(), None, 10, false);
        let mut r2 = Raw::new(s2, None, 1, false);
        crate::kmers::raw_assign_kmers(&mut r1, 5);
        crate::kmers::raw_assign_kmers(&mut r2, 5);
        let mut scratch = Vec::new();
        assert!(!pair_is_gapless_with(&r1, &r2, 5, &mut scratch, false));
        assert!(pair_is_gapless_with(&r1, &r2, 5, &mut scratch, true));
        // Equal lengths: identical answer either way.
        let mut r3 = Raw::new(s1, None, 1, false);
        crate::kmers::raw_assign_kmers(&mut r3, 5);
        assert!(pair_is_gapless_with(&r1, &r3, 5, &mut scratch, false));
        assert!(pair_is_gapless_with(&r1, &r3, 5, &mut scratch, true));
    }

    /// `backend_repr` names batching only when some pair can reach the batch
    /// kernel: forcing the scalar path (#21) or affine gaps leaves it per-pair.
    #[test]
    fn backend_repr_batch_label_follows_router() {
        let base = AlignParams {
            backend: AlignBackend::Nw,
            end_model: EndModel::EndsFree,
            wfa_max_edits: 0,
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            gap_open_p: 0,
            homo_gap_p: -8,
            use_kmers: true,
            kdist_cutoff: 0.42,
            screen_backend: ScreenBackend::Kmer,
            minimizer_k: crate::minimizers::MINIMIZER_K,
            minimizer_w: crate::minimizers::MINIMIZER_W,
            screen_audit: false,
            kmer_size: 5,
            band: 16,
            vectorized: true,
            gapless: true,
            batch_align: true,
        };
        assert!(backend_repr(&base).ends_with("; batched alignment"));
        let scalar = AlignParams {
            vectorized: false,
            ..base
        };
        assert!(backend_repr(&scalar).ends_with("; per-pair alignment"));
        let affine = AlignParams {
            gap_open_p: -10,
            ..base
        };
        assert!(backend_repr(&affine).ends_with("; per-pair alignment"));
        let off = AlignParams {
            batch_align: false,
            ..base
        };
        assert!(backend_repr(&off).ends_with("; per-pair alignment"));
    }
}

#[cfg(test)]
mod affine_tests {
    use super::*;

    const MATCH: i32 = 5;
    const MM: i32 = -4;
    const GAP: i32 = -8;
    const END_MODELS: [EndModel; 3] = [EndModel::EndsFree, EndModel::Free3p, EndModel::Global];

    fn lcg(seed: u64) -> impl FnMut(usize) -> usize {
        let mut st = seed;
        move |m: usize| {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((st >> 33) as usize) % m
        }
    }

    /// Whether a gap column is free: a leading gap before either sequence has
    /// started, or a trailing one after it has ended, when that end is free.
    fn gap_free(in_s1: bool, i: usize, j: usize, len1: usize, len2: usize, ends: EndModel) -> bool {
        let (bf, ef) = ends.free_ends();
        // A gap in s1 (E) consumes s2 and sits on row i; a gap in s2 (F) on column j.
        let (pos, len) = if in_s1 { (i, len1) } else { (j, len2) };
        (bf && pos == 0) || (ef && pos == len)
    }

    /// Affine score of an alignment, independent of the kernel.
    fn score(al0: &[u8], al1: &[u8], open: i32, ends: EndModel) -> i32 {
        let len1 = al0.iter().filter(|&&c| c != b'-').count();
        let len2 = al1.iter().filter(|&&c| c != b'-').count();
        let (mut i, mut j, mut prev, mut s) = (0, 0, 0u8, 0i32);
        for (&a, &b) in al0.iter().zip(al1) {
            if a != b'-' && b != b'-' {
                s += if a == b { MATCH } else { MM };
                i += 1;
                j += 1;
                prev = 0;
            } else {
                let kind = if a == b'-' { 1 } else { 2 };
                if !gap_free(kind == 1, i, j, len1, len2, ends) {
                    s += GAP + if prev != kind { open } else { 0 };
                }
                prev = kind;
                if kind == 1 { j += 1 } else { i += 1 }
            }
        }
        s
    }

    /// Best affine score over every alignment, by exhaustive recursion.
    fn brute(s1: &[u8], s2: &[u8], open: i32, ends: EndModel) -> i32 {
        fn go(
            s1: &[u8],
            s2: &[u8],
            i: usize,
            j: usize,
            prev: u8,
            open: i32,
            ends: EndModel,
        ) -> i32 {
            let (n1, n2) = (s1.len(), s2.len());
            if i == n1 && j == n2 {
                return 0;
            }
            let mut best = i32::MIN / 2;
            if i < n1 && j < n2 {
                let m = if s1[i] == s2[j] { MATCH } else { MM };
                best = best.max(m + go(s1, s2, i + 1, j + 1, 0, open, ends));
            }
            for kind in [1u8, 2] {
                let ok = if kind == 1 { j < n2 } else { i < n1 };
                if !ok {
                    continue;
                }
                let c = if gap_free(kind == 1, i, j, n1, n2, ends) {
                    0
                } else {
                    GAP + if prev != kind { open } else { 0 }
                };
                let (ni, nj) = if kind == 1 { (i, j + 1) } else { (i + 1, j) };
                best = best.max(c + go(s1, s2, ni, nj, kind, open, ends));
            }
            best
        }
        go(s1, s2, 0, 0, 0, open, ends)
    }

    fn ungap(al: &[u8]) -> Vec<u8> {
        al.iter().copied().filter(|&c| c != b'-').collect()
    }

    fn gap_runs(al: &[u8]) -> usize {
        al.split(|&c| c != b'-').filter(|r| !r.is_empty()).count()
    }

    /// The kernel finds the exhaustive optimum on every small pair, under every
    /// end model and opening cost, and its alignment spells both inputs.
    #[test]
    fn affine_matches_exhaustive_optimum() {
        let mut rng = lcg(0xAFF1);
        let mut buf = AlignBuffers::new();
        for _ in 0..1500 {
            let alpha = 2 + rng(3);
            let s1: Vec<u8> = (0..rng(7)).map(|_| 1 + rng(alpha) as u8).collect();
            let s2: Vec<u8> = (0..rng(7)).map(|_| 1 + rng(alpha) as u8).collect();
            for ends in END_MODELS {
                for open in [0, -1, -3, -8, -20] {
                    align_affine_with_buf(&s1, &s2, MATCH, MM, GAP, open, -1, ends, &mut buf);
                    assert_eq!(ungap(&buf.al0), s1);
                    assert_eq!(ungap(&buf.al1), s2);
                    assert_eq!(
                        score(&buf.al0, &buf.al1, open, ends),
                        brute(&s1, &s2, open, ends),
                        "{s1:?} vs {s2:?}, open {open}, {ends:?}"
                    );
                }
            }
        }
    }

    /// At opening 0 the affine kernel reaches the linear kernel's optimum.
    #[test]
    fn affine_open_zero_scores_as_linear() {
        let mut rng = lcg(0x11AE);
        let mut buf = AlignBuffers::new();
        for _ in 0..300 {
            let s1: Vec<u8> = (0..40 + rng(120)).map(|_| 1 + rng(4) as u8).collect();
            let mut s2 = s1.clone();
            for _ in 0..rng(10) {
                let p = rng(s2.len());
                match rng(3) {
                    0 => s2[p] = 1 + rng(4) as u8,
                    1 => s2.insert(p, 1 + rng(4) as u8),
                    _ => {
                        s2.remove(p);
                    }
                }
            }
            for ends in END_MODELS {
                align_ends_with_buf(&s1, &s2, MATCH, MM, GAP, -1, ends, &mut buf);
                let lin = score(&buf.al0, &buf.al1, 0, ends);
                align_affine_with_buf(&s1, &s2, MATCH, MM, GAP, 0, -1, ends, &mut buf);
                assert_eq!(score(&buf.al0, &buf.al1, 0, ends), lin);
            }
        }
    }

    /// A block difference aligns as one gap under global with an opening cost:
    /// the #309 truncation (a missing prefix) and an IVS-like insertion.
    #[test]
    fn affine_global_keeps_block_gaps_whole() {
        let mut rng = lcg(0xB10C);
        let mut buf = AlignBuffers::new();
        for _ in 0..50 {
            let s1: Vec<u8> = (0..300).map(|_| 1 + rng(4) as u8).collect();
            let trunc = s1[60..].to_vec();
            let mut ins = s1.clone();
            let block: Vec<u8> = (0..80).map(|_| 1 + rng(4) as u8).collect();
            ins.splice(150..150, block);
            for (s2, gaps_in_s1) in [(&trunc, false), (&ins, true)] {
                align_affine_with_buf(&s1, s2, MATCH, MM, GAP, -1, 32, EndModel::Global, &mut buf);
                let (al_gapped, al_other) = if gaps_in_s1 {
                    (&buf.al0, &buf.al1)
                } else {
                    (&buf.al1, &buf.al0)
                };
                assert_eq!(gap_runs(al_gapped), 1, "one block");
                assert_eq!(gap_runs(al_other), 0);
            }
        }
    }

    #[test]
    fn gap_open_p_resolution() {
        assert_eq!(resolve_gap_open_p(0, -8, -8).unwrap(), 0);
        assert_eq!(resolve_gap_open_p(1, -8, -8).unwrap(), -1);
        assert_eq!(resolve_gap_open_p(-3, -8, -8).unwrap(), -3);
        // Linear gaps still allow a homopolymer penalty; affine ones do not.
        assert_eq!(resolve_gap_open_p(0, -8, -1).unwrap(), 0);
        assert!(resolve_gap_open_p(-1, -8, -1).is_err());
    }

    /// NW and WFA reach the same affine optimum under every end model, so the
    /// two backends stay interchangeable with `--gap-open-p` (#309).
    #[cfg(feature = "wfa")]
    #[test]
    fn affine_nw_and_wfa_agree_on_score() {
        let mut rng = lcg(0x3FA1);
        let (mut nw, mut wf) = (AlignBuffers::new(), AlignBuffers::new());
        for _ in 0..400 {
            let s1: Vec<u8> = (0..40 + rng(160)).map(|_| 1 + rng(4) as u8).collect();
            let mut s2 = s1.clone();
            for _ in 0..rng(12) {
                let p = rng(s2.len());
                match rng(3) {
                    0 => s2[p] = 1 + rng(4) as u8,
                    1 => s2.insert(p, 1 + rng(4) as u8),
                    _ => {
                        s2.remove(p);
                    }
                }
            }
            if rng(4) == 0 {
                s2.drain(..rng(30));
            }
            for ends in END_MODELS {
                for open in [-1, -3, -8] {
                    for band in [32, -1] {
                        align_affine_with_buf(&s1, &s2, MATCH, MM, GAP, open, band, ends, &mut nw);
                        crate::wfa::align_wfa_endsfree_with_buf(
                            &s1,
                            &s2,
                            MATCH,
                            MM,
                            GAP,
                            open,
                            band,
                            ends,
                            i32::MAX,
                            &mut wf,
                        );
                        assert_eq!(ungap(&wf.al0), s1);
                        assert_eq!(ungap(&wf.al1), s2);
                        assert_eq!(
                            score(&wf.al0, &wf.al1, open, ends),
                            score(&nw.al0, &nw.al1, open, ends),
                            "open {open}, band {band}, {ends:?}"
                        );
                    }
                }
            }
        }
    }

    /// Pairs for the kernel-parity tests: random lengths, substitutions,
    /// indels, end truncations and inserted blocks.
    fn varied_pairs(n: usize, seed: u64) -> Vec<(Vec<u8>, Vec<u8>)> {
        let mut rng = lcg(seed);
        (0..n)
            .map(|_| {
                let s1: Vec<u8> = (0..rng(600)).map(|_| 1 + rng(4) as u8).collect();
                let mut s2 = s1.clone();
                for _ in 0..rng(25) {
                    if s2.is_empty() {
                        break;
                    }
                    let p = rng(s2.len());
                    match rng(4) {
                        0 => s2[p] = 1 + rng(4) as u8,
                        1 => s2.insert(p, 1 + rng(4) as u8),
                        2 => {
                            s2.remove(p);
                        }
                        _ => {
                            let block: Vec<u8> = (0..rng(60)).map(|_| 1 + rng(4) as u8).collect();
                            s2.splice(p..p, block);
                        }
                    }
                }
                match rng(5) {
                    0 => {
                        let k = rng(s2.len() + 1);
                        s2.drain(..k.min(200));
                    }
                    1 => {
                        let k = rng(s2.len() + 1).min(200);
                        s2.truncate(s2.len() - k);
                    }
                    _ => {}
                }
                (s1, s2)
            })
            .collect()
    }

    /// The vectorized kernel produces the scalar kernel's alignment byte for
    /// byte, on tiny pairs with frequent ties and on varied realistic ones,
    /// under every end model, opening and band.
    #[test]
    fn affine_vectorized_matches_scalar() {
        let (mut sc, mut ve) = (AlignBuffers::new(), AlignBuffers::new());
        let mut rng = lcg(0x7EC7);
        let mut tiny: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        for _ in 0..2000 {
            let alpha = 2 + rng(3);
            tiny.push((
                (0..rng(8)).map(|_| 1 + rng(alpha) as u8).collect(),
                (0..rng(8)).map(|_| 1 + rng(alpha) as u8).collect(),
            ));
        }
        let mut n = 0;
        for (s1, s2) in tiny.iter().chain(varied_pairs(400, 0x5EED).iter()) {
            for ends in END_MODELS {
                for open in [-1, -3, -8, -20] {
                    for band in [0, 4, 16, 32, -1] {
                        align_affine_with_buf(s1, s2, MATCH, MM, GAP, open, band, ends, &mut sc);
                        align_affine_vectorized_with_buf(
                            s1, s2, MATCH, MM, GAP, open, band, ends, &mut ve,
                        );
                        assert!(
                            sc.al0 == ve.al0 && sc.al1 == ve.al1,
                            "{s1:?} vs {s2:?}, open {open}, band {band}, {ends:?}"
                        );
                        n += 1;
                    }
                }
            }
        }
        assert!(n > 40_000);
    }

    /// The baseline and AVX2 builds of the vectorized NW kernel give the same
    /// alignment (#336), including where `i16` scores saturate.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn vectorized_variants_match() {
        if !crate::simd::host_has_avx2("vectorized_variants_match") {
            return;
        }
        let mut rng = lcg(0x336);
        let mut pairs = varied_pairs(600, 0x336);
        // Long, near-identical pairs: with `match_score` 40 the score passes
        // `i16::MAX` partway through, so the saturating adds are exercised.
        for _ in 0..20 {
            let s1: Vec<u8> = (0..1500 + rng(500)).map(|_| 1 + rng(4) as u8).collect();
            let mut s2 = s1.clone();
            for _ in 0..rng(10) {
                let p = rng(s2.len());
                s2[p] = 1 + rng(4) as u8;
            }
            pairs.push((s1, s2));
        }
        let (mut base, mut avx) = (AlignBuffers::new(), AlignBuffers::new());
        let mut n = 0;
        for (s1, s2) in &pairs {
            for (match_score, mismatch, gap_p) in [(5i16, -4i16, -8i16), (40, -4, -8)] {
                for (begin_gap_p, end_gap_p) in [(0, 0), (gap_p, gap_p), (0, gap_p)] {
                    for band in [-1, 1, 3, 16, 32] {
                        let scores = VectorizedAlignScores {
                            match_score,
                            mismatch,
                            gap_p,
                            begin_gap_p,
                            end_gap_p,
                            band,
                        };
                        align_vectorized_baseline(s1, s2, &scores, &mut base);
                        // SAFETY: `host_has_avx2` checked the CPU above.
                        unsafe { align_vectorized_avx2(s1, s2, &scores, &mut avx) };
                        assert!(
                            base.al0 == avx.al0 && base.al1 == avx.al1,
                            "{} vs {} bp, {scores:?}",
                            s1.len(),
                            s2.len()
                        );
                        n += 1;
                    }
                }
            }
        }
        assert!(n > 18_000);
    }

    /// The baseline and AVX2 builds of the affine lane kernel agree (#336).
    /// Inputs are drawn across the whole `i16` range, so every saturating add
    /// and tie is hit, not only those real alignments reach.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn affine_lanes_variants_match() {
        if !crate::simd::host_has_avx2("affine_lanes_variants_match") {
            return;
        }
        let mut st = 0x336u64;
        let mut next = || {
            st = st
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (st >> 33) as u32
        };
        for case in 0..5000 {
            let n = 1 + (next() % 80) as usize;
            // Half the cases draw from a narrow range so ties are common.
            let narrow = case % 2 == 0;
            let mut v = |_| {
                if narrow {
                    (next() % 7) as i16 - 3
                } else {
                    next() as i16
                }
            };
            let ins: Vec<Vec<i16>> = (0..5).map(|_| (0..n).map(&mut v).collect()).collect();
            let a: Vec<u8> = (0..n).map(|_| 1 + (next() % 4) as u8).collect();
            let b: Vec<u8> = (0..n).map(|_| 1 + (next() % 4) as u8).collect();
            let k = [5, -4, -12, (next() % 9) as i16 - 8];
            let lanes = || AffLanesIn {
                hl: &ins[0],
                el: &ins[1],
                hu: &ins[2],
                fu: &ins[3],
                hd: &ins[4],
                a: &a,
                b: &b,
            };
            let mut base = (vec![0i16; n], vec![0i16; n], vec![0i16; n], vec![0u8; n]);
            let mut avx = base.clone();
            aff_lanes16_body(
                lanes(),
                &mut base.0,
                &mut base.1,
                &mut base.2,
                &mut base.3,
                k,
            );
            // SAFETY: `host_has_avx2` checked the CPU above.
            unsafe { aff_lanes16_avx2(lanes(), &mut avx.0, &mut avx.1, &mut avx.2, &mut avx.3, k) };
            assert_eq!(base, avx, "case {case}, n {n}, k {k:?}");
        }
    }

    /// Per-pair kernel timing on PacBio-length pairs (#309). Run explicitly:
    /// `cargo test --release --lib affine_kernel_timing -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn affine_kernel_timing() {
        let mut rng = lcg(0x71AE);
        let pairs: Vec<(Vec<u8>, Vec<u8>)> = (0..200)
            .map(|_| {
                let s1: Vec<u8> = (0..1450).map(|_| 1 + rng(4) as u8).collect();
                let mut s2 = s1.clone();
                for _ in 0..rng(12) {
                    let p = rng(s2.len());
                    match rng(3) {
                        0 => s2[p] = 1 + rng(4) as u8,
                        1 => s2.insert(p, 1 + rng(4) as u8),
                        _ => {
                            s2.remove(p);
                        }
                    }
                }
                (s1, s2)
            })
            .collect();
        let reps = 20;
        type Kernel<'a> = dyn FnMut(&[u8], &[u8], &mut AlignBuffers) + 'a;
        let time = |name: &str, f: &mut Kernel| {
            let mut b = AlignBuffers::new();
            let t = std::time::Instant::now();
            for _ in 0..reps {
                for (s1, s2) in &pairs {
                    f(s1, s2, &mut b);
                }
            }
            let us = t.elapsed().as_secs_f64() * 1e6 / (reps * pairs.len()) as f64;
            println!("{name:28} {us:8.1} us/pair");
        };
        let scores = VectorizedAlignScores {
            match_score: MATCH as i16,
            mismatch: MM as i16,
            gap_p: GAP as i16,
            begin_gap_p: GAP as i16,
            end_gap_p: GAP as i16,
            band: 32,
        };
        // Each band twice; the first pass warms the CPU and the buffers.
        for band in [8usize, 32, 128, 8, 32, 128] {
            let nd = 2900.0 * (band + 1) as f64;
            let t = std::time::Instant::now();
            let mut b2 = AlignBuffers::new();
            for (s1, s2) in &pairs {
                align_affine_vectorized_with_buf(
                    s1,
                    s2,
                    MATCH,
                    MM,
                    GAP,
                    -1,
                    band as i32,
                    EndModel::Global,
                    &mut b2,
                );
            }
            let s = t.elapsed().as_secs_f64() / pairs.len() as f64;
            let sc = VectorizedAlignScores {
                band: band as i32,
                ..scores
            };
            let t = std::time::Instant::now();
            for (s1, s2) in &pairs {
                align_vectorized_with_buf(s1, s2, &sc, &mut b2);
            }
            let l = t.elapsed().as_secs_f64() / pairs.len() as f64;
            println!(
                "band {band:3}: affine {:.2} ns/cell, linear {:.2} ns/cell",
                s * 1e9 / nd,
                l * 1e9 / nd
            );
        }
        time("linear vectorized", &mut |a, b, bf| {
            align_vectorized_with_buf(a, b, &scores, bf)
        });
        time("linear scalar", &mut |a, b, bf| {
            align_ends_with_buf(a, b, MATCH, MM, GAP, 32, EndModel::Global, bf)
        });
        time("affine scalar", &mut |a, b, bf| {
            align_affine_with_buf(a, b, MATCH, MM, GAP, -1, 32, EndModel::Global, bf)
        });
        time("affine vectorized", &mut |a, b, bf| {
            align_affine_vectorized_with_buf(a, b, MATCH, MM, GAP, -1, 32, EndModel::Global, bf)
        });
    }

    /// Banding never beats the unbanded optimum, and a band wider than both
    /// sequences changes nothing.
    #[test]
    fn affine_band_bounds() {
        let mut rng = lcg(0xBA4D);
        let mut buf = AlignBuffers::new();
        for _ in 0..300 {
            let s1: Vec<u8> = (0..20 + rng(80)).map(|_| 1 + rng(4) as u8).collect();
            let s2: Vec<u8> = (0..20 + rng(80)).map(|_| 1 + rng(4) as u8).collect();
            for ends in END_MODELS {
                align_affine_with_buf(&s1, &s2, MATCH, MM, GAP, -2, -1, ends, &mut buf);
                let (u0, u1) = (buf.al0.clone(), buf.al1.clone());
                let full = score(&u0, &u1, -2, ends);
                align_affine_with_buf(&s1, &s2, MATCH, MM, GAP, -2, 4, ends, &mut buf);
                assert_eq!(ungap(&buf.al0), s1);
                assert_eq!(ungap(&buf.al1), s2);
                assert!(score(&buf.al0, &buf.al1, -2, ends) <= full);
                align_affine_with_buf(&s1, &s2, MATCH, MM, GAP, -2, 200, ends, &mut buf);
                assert_eq!((&buf.al0, &buf.al1), (&u0, &u1));
            }
        }
    }
}

/// Verbatim copies of the full-matrix scalar kernels as they stood before
/// band-only storage (#21), kept as byte-identity oracles: the banded kernels
/// must give the same alignment strings, not just the same score.
#[cfg(test)]
pub(crate) mod scalar_reference {
    use super::*;

    #[allow(clippy::too_many_arguments)]
    pub(super) fn ends_reference(
        s1: &[u8],
        s2: &[u8],
        match_score: i32,
        mismatch: i32,
        gap_p: i32,
        band: i32,
        ends: EndModel,
        buf: &mut AlignBuffers,
    ) {
        let (begin_free, end_free) = ends.free_ends();
        let len1 = s1.len();
        let len2 = s2.len();
        let ncol = len2 + 1;
        let nrow = len1 + 1;

        reset_buf(&mut buf.d32, nrow * ncol, 0i32);
        reset_buf(&mut buf.p32, nrow * ncol, 0u8);
        {
            let d = &mut buf.d32[..nrow * ncol];
            let p = &mut buf.p32[..nrow * ncol];

            // Initialise edges: score 0 when leading gaps are free.
            for slot in p.iter_mut().step_by(ncol).take(len1 + 1) {
                *slot = 3;
            }
            p[..=len2].fill(2);
            if !begin_free {
                for i in 1..=len1 {
                    d[i * ncol] = d[(i - 1) * ncol] + gap_p;
                }
                for j in 1..=len2 {
                    d[j] = d[j - 1] + gap_p;
                }
            }

            let (lband, rband) = band_adjust(len1, len2, band);
            fill_band_sentinels_reference(d, ncol, len1, len2, lband, rband, band);

            for i in 1..=len1 {
                let l = if band >= 0 {
                    (i as i32 - lband).max(1) as usize
                } else {
                    1
                };
                let r = if band >= 0 {
                    (i as i32 + rband).min(len2 as i32) as usize
                } else {
                    len2
                };
                for j in l..=r {
                    let left = if end_free && i == len1 {
                        d[i * ncol + j - 1]
                    } else {
                        d[i * ncol + j - 1] + gap_p
                    };
                    let up = if end_free && j == len2 {
                        d[(i - 1) * ncol + j]
                    } else {
                        d[(i - 1) * ncol + j] + gap_p
                    };
                    let diag = d[(i - 1) * ncol + j - 1]
                        + if s1[i - 1] == s2[j - 1] {
                            match_score
                        } else {
                            mismatch
                        };

                    if up >= diag && up >= left {
                        d[i * ncol + j] = up;
                        p[i * ncol + j] = 3;
                    } else if left >= diag {
                        d[i * ncol + j] = left;
                        p[i * ncol + j] = 2;
                    } else {
                        d[i * ncol + j] = diag;
                        p[i * ncol + j] = 1;
                    }
                }
            }
        }
        traceback_reference(
            &buf.p32[..nrow * ncol],
            ncol,
            s1,
            s2,
            len1,
            len2,
            &mut buf.al0,
            &mut buf.al1,
        );
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn homo_reference(
        s1: &[u8],
        s2: &[u8],
        params: &AlignParams,
        buf: &mut AlignBuffers,
    ) {
        let AlignParams {
            match_score,
            mismatch,
            gap_p,
            homo_gap_p,
            band,
            end_model,
            ..
        } = *params;
        let (begin_free, end_free) = end_model.free_ends();
        let len1 = s1.len();
        let len2 = s2.len();
        let ncol = len2 + 1;
        let nrow = len1 + 1;

        homopolymer_mask_into(s1, &mut buf.homo1);
        homopolymer_mask_into(s2, &mut buf.homo2);
        reset_buf(&mut buf.d32, nrow * ncol, 0i32);
        reset_buf(&mut buf.p32, nrow * ncol, 0u8);
        {
            let homo1 = &buf.homo1[..len1];
            let homo2 = &buf.homo2[..len2];
            let d = &mut buf.d32[..nrow * ncol];
            let p = &mut buf.p32[..nrow * ncol];

            for slot in p.iter_mut().step_by(ncol).take(len1 + 1) {
                *slot = 3;
            }
            p[..=len2].fill(2);
            // Penalised leading gaps (issue #289) cost what an interior gap at that
            // position would.
            if !begin_free {
                for i in 1..=len1 {
                    let g = if homo1[i - 1] { homo_gap_p } else { gap_p };
                    d[i * ncol] = d[(i - 1) * ncol] + g;
                }
                for j in 1..=len2 {
                    let g = if homo2[j - 1] { homo_gap_p } else { gap_p };
                    d[j] = d[j - 1] + g;
                }
            }

            let (lband, rband) = band_adjust(len1, len2, band);
            fill_band_sentinels_reference(d, ncol, len1, len2, lband, rband, band);

            for i in 1..=len1 {
                let l = if band >= 0 {
                    (i as i32 - lband).max(1) as usize
                } else {
                    1
                };
                let r = if band >= 0 {
                    (i as i32 + rband).min(len2 as i32) as usize
                } else {
                    len2
                };
                for j in l..=r {
                    let left = if end_free && i == len1 {
                        d[i * ncol + j - 1]
                    } else if homo2[j - 1] {
                        d[i * ncol + j - 1] + homo_gap_p
                    } else {
                        d[i * ncol + j - 1] + gap_p
                    };
                    let up = if end_free && j == len2 {
                        d[(i - 1) * ncol + j]
                    } else if homo1[i - 1] {
                        d[(i - 1) * ncol + j] + homo_gap_p
                    } else {
                        d[(i - 1) * ncol + j] + gap_p
                    };
                    let diag = d[(i - 1) * ncol + j - 1]
                        + if s1[i - 1] == s2[j - 1] {
                            match_score
                        } else {
                            mismatch
                        };

                    if up >= diag && up >= left {
                        d[i * ncol + j] = up;
                        p[i * ncol + j] = 3;
                    } else if left >= diag {
                        d[i * ncol + j] = left;
                        p[i * ncol + j] = 2;
                    } else {
                        d[i * ncol + j] = diag;
                        p[i * ncol + j] = 1;
                    }
                }
            }
        }
        traceback_reference(
            &buf.p32[..nrow * ncol],
            ncol,
            s1,
            s2,
            len1,
            len2,
            &mut buf.al0,
            &mut buf.al1,
        );
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn standard_reference(
        s1: &[u8],
        s2: &[u8],
        match_score: i32,
        mismatch: i32,
        gap_p: i32,
        band: i32,
        buf: &mut AlignBuffers,
    ) {
        let len1 = s1.len();
        let len2 = s2.len();
        let ncol = len2 + 1;
        let nrow = len1 + 1;

        reset_buf(&mut buf.d32, nrow * ncol, 0i32);
        reset_buf(&mut buf.p32, nrow * ncol, 0u8);
        {
            let d = &mut buf.d32[..nrow * ncol];
            let p = &mut buf.p32[..nrow * ncol];

            for i in 1..=len1 {
                d[i * ncol] = d[(i - 1) * ncol] + gap_p;
                p[i * ncol] = 3;
            }
            for j in 1..=len2 {
                d[j] = d[j - 1] + gap_p;
                p[j] = 2;
            }

            let (lband, rband) = band_adjust(len1, len2, band);
            fill_band_sentinels_reference(d, ncol, len1, len2, lband, rband, band);

            for i in 1..=len1 {
                let l = if band >= 0 {
                    (i as i32 - lband).max(1) as usize
                } else {
                    1
                };
                let r = if band >= 0 {
                    (i as i32 + rband).min(len2 as i32) as usize
                } else {
                    len2
                };
                for j in l..=r {
                    let left = d[i * ncol + j - 1] + gap_p;
                    let up = d[(i - 1) * ncol + j] + gap_p;
                    let diag = d[(i - 1) * ncol + j - 1]
                        + if s1[i - 1] == s2[j - 1] {
                            match_score
                        } else {
                            mismatch
                        };

                    if up >= diag && up >= left {
                        d[i * ncol + j] = up;
                        p[i * ncol + j] = 3;
                    } else if left >= diag {
                        d[i * ncol + j] = left;
                        p[i * ncol + j] = 2;
                    } else {
                        d[i * ncol + j] = diag;
                        p[i * ncol + j] = 1;
                    }
                }
            }
        }
        traceback_reference(
            &buf.p32[..nrow * ncol],
            ncol,
            s1,
            s2,
            len1,
            len2,
            &mut buf.al0,
            &mut buf.al1,
        );
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn affine_reference(
        s1: &[u8],
        s2: &[u8],
        match_score: i32,
        mismatch: i32,
        gap_p: i32,
        gap_open_p: i32,
        band: i32,
        ends: EndModel,
        buf: &mut AlignBuffers,
    ) {
        let (begin_free, end_free) = ends.free_ends();
        let len1 = s1.len();
        let len2 = s2.len();
        let ncol = len2 + 1;
        let nrow = len1 + 1;
        let (lband, rband) = band_adjust(len1, len2, band);
        let edge = |n: usize| {
            if begin_free {
                0
            } else {
                gap_open_p + n as i32 * gap_p
            }
        };

        reset_buf(&mut buf.p32, nrow * ncol, 0u8);
        reset_buf(&mut buf.aff_h, ncol + 1, AFF_NEG);
        reset_buf(&mut buf.aff_f, ncol + 1, AFF_NEG);
        {
            let p = &mut buf.p32[..nrow * ncol];
            // In-place rows: before row i they hold row i-1, after it row i.
            let h = &mut buf.aff_h[..ncol + 1];
            let f = &mut buf.aff_f[..ncol + 1];

            // Row 0: leading gaps in s1 (E state).
            h[0] = 0;
            let r0 = if band >= 0 {
                (rband.max(0) as usize).min(len2)
            } else {
                len2
            };
            for j in 1..=len2 {
                if j <= r0 {
                    h[j] = edge(j);
                }
                p[j] = 2 | if j > 1 { AFF_E_EXT } else { 0 };
            }

            for i in 1..=len1 {
                let (l, r) = if band >= 0 {
                    (
                        (i as i32 - lband).max(1) as usize,
                        (i as i32 + rband).min(len2 as i32) as usize,
                    )
                } else {
                    (1, len2)
                };
                p[i * ncol] = 3 | if i > 1 { AFF_F_EXT } else { 0 };
                // Column l-1 of this row: the leading-gap edge while column 0 is
                // inside the band (j - i >= -lband), otherwise outside it.
                let mut diag = h[l - 1];
                let left_val = if l == 1 && (band < 0 || i as i32 <= lband) {
                    edge(i)
                } else {
                    AFF_NEG
                };
                h[l - 1] = left_val;
                f[l - 1] = left_val;
                let mut h_left = left_val;
                let mut e = AFF_NEG;
                let last_row = i == len1;
                for j in l..=r {
                    let up = h[j];
                    // E: gap in s1 (move left). Free in the last row if the end is free.
                    let (e_open, e_ext) = if end_free && last_row {
                        (h_left, e)
                    } else {
                        (h_left + gap_open_p + gap_p, e + gap_p)
                    };
                    let (e_new, e_flag) = if e_ext >= e_open {
                        (e_ext, AFF_E_EXT)
                    } else {
                        (e_open, 0)
                    };
                    // F: gap in s2 (move up). Free in the last column if the end is free.
                    let (f_open, f_ext) = if end_free && j == len2 {
                        (up, f[j])
                    } else {
                        (up + gap_open_p + gap_p, f[j] + gap_p)
                    };
                    let (f_new, f_flag) = if f_ext >= f_open {
                        (f_ext, AFF_F_EXT)
                    } else {
                        (f_open, 0)
                    };
                    let d = diag
                        + if s1[i - 1] == s2[j - 1] {
                            match_score
                        } else {
                            mismatch
                        };
                    let (h_new, src) = if f_new >= d && f_new >= e_new {
                        (f_new, 3)
                    } else if e_new >= d {
                        (e_new, 2)
                    } else {
                        (d, 1)
                    };
                    p[i * ncol + j] = src | e_flag | f_flag;
                    diag = up;
                    h[j] = h_new;
                    f[j] = f_new;
                    h_left = h_new;
                    e = e_new;
                }
                // The next row reads `up` one column further right.
                if r < len2 {
                    h[r + 1] = AFF_NEG;
                    f[r + 1] = AFF_NEG;
                }
            }
        }
        affine_traceback_into(
            |i, j| buf.p32[i * ncol + j],
            s1,
            s2,
            &mut buf.al0,
            &mut buf.al1,
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn traceback_reference(
        p: &[u8],
        ncol: usize,
        s1: &[u8],
        s2: &[u8],
        len1: usize,
        len2: usize,
        al0: &mut Vec<u8>,
        al1: &mut Vec<u8>,
    ) {
        al0.clear();
        al1.clear();
        al0.reserve(len1 + len2);
        al1.reserve(len1 + len2);
        let mut i = len1;
        let mut j = len2;
        while i > 0 || j > 0 {
            match p[i * ncol + j] {
                1 => {
                    al0.push(s1[i - 1]);
                    al1.push(s2[j - 1]);
                    i -= 1;
                    j -= 1;
                }
                2 => {
                    al0.push(b'-');
                    al1.push(s2[j - 1]);
                    j -= 1;
                }
                3 => {
                    al0.push(s1[i - 1]);
                    al1.push(b'-');
                    i -= 1;
                }
                _ => panic!("nwalign traceback: invalid pointer value at ({i},{j})"),
            }
        }
        al0.reverse();
        al1.reverse();
    }

    #[allow(clippy::too_many_arguments)]
    fn fill_band_sentinels_reference(
        d: &mut [i32],
        ncol: usize,
        len1: usize,
        len2: usize,
        lband: i32,
        rband: i32,
        band: i32,
    ) {
        if band >= 0 && (band < len1 as i32 || band < len2 as i32) {
            for i in 0..=len1 {
                let li = i as i32 - lband - 1;
                if li >= 0 {
                    d[i * ncol + li as usize] = BAND_SENTINEL;
                }
                let ri = i as i32 + rband + 1;
                if ri <= len2 as i32 {
                    d[i * ncol + ri as usize] = BAND_SENTINEL;
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // Banded kernels vs the full-matrix references (#21)
    // -----------------------------------------------------------------------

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
    }

    /// A random sequence of `n` bases (1..=4, rarely N = 5), with homopolymer
    /// runs so the homo kernel's masks are exercised.
    fn random_seq(rng: &mut Rng, n: usize) -> Vec<u8> {
        let mut v = Vec::with_capacity(n);
        while v.len() < n {
            let b = if rng.below(200) == 0 {
                5
            } else {
                1 + rng.below(4) as u8
            };
            let run = if rng.below(8) == 0 {
                3 + rng.below(4)
            } else {
                1
            };
            for _ in 0..run.min(n - v.len()) {
                v.push(b);
            }
        }
        v
    }

    /// `s` with `k` random edits: substitutions, short insertions and deletions
    /// (including homopolymer-length changes), and end trims.
    fn mutate(rng: &mut Rng, s: &[u8], k: usize) -> Vec<u8> {
        let mut v = s.to_vec();
        for _ in 0..k {
            let pos = if v.is_empty() { 0 } else { rng.below(v.len()) };
            match rng.below(6) {
                0 | 1 if !v.is_empty() => v[pos] = 1 + rng.below(4) as u8,
                2 => {
                    let b = v.get(pos).copied().unwrap_or(1);
                    for _ in 0..1 + rng.below(3) {
                        v.insert(pos, b);
                    }
                }
                3 if !v.is_empty() => {
                    let n = (1 + rng.below(3)).min(v.len() - pos);
                    v.drain(pos..pos + n);
                }
                4 if v.len() > 2 => {
                    let n = 1 + rng.below(v.len() / 8 + 1);
                    if rng.below(2) == 0 {
                        v.drain(..n.min(v.len()));
                    } else {
                        v.truncate(v.len() - n.min(v.len()));
                    }
                }
                _ => v.insert(pos, 1 + rng.below(4) as u8),
            }
        }
        v
    }

    /// Fill the scalar scratch with garbage, so a banded kernel that reads a
    /// cell it did not write this call diverges instead of passing by luck.
    fn poison(buf: &mut AlignBuffers, rng: &mut Rng) {
        for x in buf.p32.iter_mut() {
            *x = 1 + rng.below(3) as u8;
        }
        for x in buf.d32.iter_mut() {
            *x = rng.next() as i32 >> 8;
        }
    }

    /// Pairs at length `n`: near-identical (the denoising regime), a few edits
    /// apart, and unrelated (the worst case for the band edges).
    fn pairs(rng: &mut Rng, n: usize, count: usize) -> Vec<(Vec<u8>, Vec<u8>)> {
        (0..count)
            .map(|c| {
                let s1 = random_seq(rng, n);
                let s2 = match c % 4 {
                    0 => mutate(rng, &s1, 1),
                    1 => mutate(rng, &s1, 2 + n / 50),
                    2 => {
                        let k = 1 + rng.below(6);
                        mutate(rng, &s1, k)
                    }
                    _ => {
                        let m = n.saturating_sub(rng.below(n / 4 + 1));
                        random_seq(rng, m)
                    }
                };
                if c % 2 == 0 { (s1, s2) } else { (s2, s1) }
            })
            .collect()
    }

    const BANDS: [i32; 8] = [-1, 0, 1, 2, 5, 16, 32, 300];
    const ENDS: [EndModel; 3] = [EndModel::EndsFree, EndModel::Free3p, EndModel::Global];

    /// Run `check` over a length/band/pair grid; `long` adds ~1.5 kb and ~4.5 kb.
    fn grid(seed: u64, long: bool, mut check: impl FnMut(&[u8], &[u8], i32)) {
        let mut rng = Rng(seed);
        let mut lens = vec![(0, 2), (1, 4), (2, 4), (7, 12), (40, 24), (250, 12)];
        if long {
            lens.extend([(1500, 3), (4500, 1)]);
        }
        for (n, count) in lens {
            for (s1, s2) in pairs(&mut rng, n, count) {
                for band in BANDS {
                    check(&s1, &s2, band);
                }
            }
            // Empty against non-empty, both ways.
            let s = random_seq(&mut rng, n);
            for band in BANDS {
                check(&s, &[], band);
                check(&[], &s, band);
            }
        }
    }

    fn assert_same(
        kernel: &str,
        got: &AlignBuffers,
        want: (Vec<u8>, Vec<u8>),
        s1: &[u8],
        s2: &[u8],
        band: i32,
    ) {
        assert!(
            got.al0 == want.0 && got.al1 == want.1,
            "{kernel}: banded kernel diverged from the full-matrix reference \
             (len {}/{}, band {band})",
            s1.len(),
            s2.len()
        );
    }

    fn reference(buf: &mut AlignBuffers, f: impl FnOnce(&mut AlignBuffers)) -> (Vec<u8>, Vec<u8>) {
        f(buf);
        (buf.al0.clone(), buf.al1.clone())
    }

    fn homo_params(ends: EndModel, band: i32) -> AlignParams {
        AlignParams {
            backend: AlignBackend::Nw,
            end_model: ends,
            wfa_max_edits: 0,
            match_score: 5,
            mismatch: -4,
            gap_p: -8,
            gap_open_p: 0,
            homo_gap_p: -1,
            use_kmers: true,
            kdist_cutoff: 0.42,
            screen_backend: ScreenBackend::Kmer,
            minimizer_k: crate::minimizers::MINIMIZER_K,
            minimizer_w: crate::minimizers::MINIMIZER_W,
            screen_audit: false,
            kmer_size: 5,
            band,
            vectorized: false,
            gapless: true,
            batch_align: false,
        }
    }

    fn linear_matches(long: bool) {
        let mut buf = AlignBuffers::new();
        let mut rng = Rng(0x5eed_0021);
        grid(0x21, long, |s1, s2, band| {
            for ends in ENDS {
                for (m, mm, g) in [(5, -4, -8), (1, -1, -1)] {
                    let want = reference(&mut buf, |b| {
                        ends_reference(s1, s2, m, mm, g, band, ends, b)
                    });
                    poison(&mut buf, &mut rng);
                    align_ends_with_buf(s1, s2, m, mm, g, band, ends, &mut buf);
                    assert_same("ends", &buf, want, s1, s2, band);
                }
                let params = homo_params(ends, band);
                let want = reference(&mut buf, |b| homo_reference(s1, s2, &params, b));
                poison(&mut buf, &mut rng);
                align_endsfree_homo_with_buf(s1, s2, &params, &mut buf);
                assert_same("homo", &buf, want, s1, s2, band);
            }
            let want = reference(&mut buf, |b| standard_reference(s1, s2, 5, -4, -8, band, b));
            poison(&mut buf, &mut rng);
            align_standard_with_buf(s1, s2, 5, -4, -8, band, &mut buf);
            assert_same("standard", &buf, want, s1, s2, band);
        });
    }

    fn affine_matches(long: bool) {
        let mut buf = AlignBuffers::new();
        let mut rng = Rng(0x5eed_0309);
        grid(0x309, long, |s1, s2, band| {
            for ends in ENDS {
                for (g, go) in [(-8, -10), (-2, -6)] {
                    let want = reference(&mut buf, |b| {
                        affine_reference(s1, s2, 5, -4, g, go, band, ends, b)
                    });
                    poison(&mut buf, &mut rng);
                    align_affine_with_buf(s1, s2, 5, -4, g, go, band, ends, &mut buf);
                    assert_same("affine", &buf, want, s1, s2, band);
                }
            }
        });
    }

    #[test]
    fn banded_linear_matches_full_matrix() {
        linear_matches(false);
    }

    #[test]
    fn banded_affine_matches_full_matrix() {
        affine_matches(false);
    }

    /// The same at ~1.5 kb and ~4.5 kb, past `VECTORIZED_MAX_LEN`, where the
    /// scalar path runs in production. Slow on the reference side:
    ///     just test --lib -- --ignored banded_long
    #[test]
    #[ignore]
    fn banded_long_linear_matches_full_matrix() {
        linear_matches(true);
    }

    #[test]
    #[ignore]
    fn banded_long_affine_matches_full_matrix() {
        affine_matches(true);
    }

    /// Time per alignment on N threads at once: full-matrix reference, banded
    /// row sweep, banded anti-diagonal sweep (production), and the vectorized
    /// kernel for scale where it applies (<= 3500 bp). The full-matrix cost is
    /// memory traffic, so its gap widens with threads until bandwidth
    /// saturates; take the ladder to the node's core count:
    ///
    ///     DADA2RS_BENCH_THREADS=1,8,24,48 just test --lib -- --ignored bench_banded_scalar --nocapture
    #[test]
    #[ignore]
    fn bench_banded_scalar() {
        let ladder: Vec<usize> = match std::env::var("DADA2RS_BENCH_THREADS") {
            Ok(v) => v
                .split(',')
                .filter_map(|x| x.trim().parse().ok())
                .filter(|&n: &usize| n > 0)
                .collect(),
            Err(_) => vec![1, 4, 8],
        };
        for &(len, band, iters, label) in &[
            (250usize, 16i32, 4000usize, "MiSeq-like (250 bp, band 16)"),
            (1500, 32, 200, "PacBio 16S (1.5 kb, band 32)"),
            (4500, 32, 20, "RRN operon (4.5 kb, band 32)"),
        ] {
            println!("  {label}");
            for &nthreads in &ladder {
                let mut out = Vec::new();
                for arm in 0..4 {
                    if arm == 3 && len > VECTORIZED_MAX_LEN {
                        out.push(f64::NAN);
                        continue;
                    }
                    let ns: f64 = std::thread::scope(|sc| {
                        let hs: Vec<_> = (0..nthreads)
                            .map(|t| {
                                sc.spawn(move || {
                                    let mut rng = Rng(0x243F_6A88_85A3_08D3 ^ (t as u64 + 1));
                                    let s1 = random_seq(&mut rng, len);
                                    let s2 = mutate(&mut rng, &s1, 3 + len / 300);
                                    let scores = VectorizedAlignScores {
                                        match_score: 5,
                                        mismatch: -4,
                                        gap_p: -8,
                                        begin_gap_p: 0,
                                        end_gap_p: 0,
                                        band,
                                    };
                                    let mut buf = AlignBuffers::new();
                                    let once = |buf: &mut AlignBuffers| match arm {
                                        0 => ends_reference(
                                            &s1,
                                            &s2,
                                            5,
                                            -4,
                                            -8,
                                            band,
                                            EndModel::EndsFree,
                                            buf,
                                        ),
                                        1 => align_linear_banded::<false>(
                                            &s1,
                                            &s2,
                                            5,
                                            -4,
                                            -8,
                                            -8,
                                            band,
                                            EndModel::EndsFree,
                                            buf,
                                        ),
                                        2 => align_ends_with_buf(
                                            &s1,
                                            &s2,
                                            5,
                                            -4,
                                            -8,
                                            band,
                                            EndModel::EndsFree,
                                            buf,
                                        ),
                                        _ => align_vectorized_with_buf(&s1, &s2, &scores, buf),
                                    };
                                    for _ in 0..iters / 10 + 1 {
                                        once(&mut buf);
                                    }
                                    let t0 = std::time::Instant::now();
                                    for _ in 0..iters {
                                        once(&mut buf);
                                    }
                                    t0.elapsed().as_secs_f64() / iters as f64 * 1e9
                                })
                            })
                            .collect();
                        hs.into_iter().map(|h| h.join().unwrap()).sum::<f64>() / nthreads as f64
                    });
                    out.push(ns);
                }
                println!(
                    "    {nthreads:>2} thread(s): full {:>10.0} ns  rows {:>9.0} ns  antidiag {:>9.0} ns (rows/antidiag {:>4.2}x)  vec {:>8.0} ns  antidiag/vec {:.2}",
                    out[0],
                    out[1],
                    out[2],
                    out[1] / out[2],
                    out[3],
                    out[2] / out[3]
                );
            }
        }
    }
}
