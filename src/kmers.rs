//! K-mer frequency and distance functions.
//!
//! Ported from `kmers.cpp`. The original C++ contains SSE2 SIMD paths
//! (`kmer_dist_SSEi`, `kmer_dist_SSEi_8`, `kord_dist_SSEi`). The scalar
//! loops here are written in a form that LLVM auto-vectorises when compiled
//! with `-C target-cpu=native`, providing equivalent throughput without
//! manual intrinsics.
//!
//! Nucleotide encoding: A=1, C=2, G=3, T=4 (matching `misc.rs`).
//! K-mer indices are computed in base-4 with A→0, C→1, G→2, T→3,
//! i.e. `index = sum over positions of (nt - 1) * 4^(k-1-i)`.

use crate::containers::Raw;
use std::cmp::Ordering;

/// Default k-mer size, matching the C++ `KMER_SIZE` constant in `dada.h`.
/// At runtime this is overridable via `AlignParams::kmer_size`; the const is
/// kept only so callers without an `AlignParams` (e.g. tests, defaults) can
/// reference it.
#[allow(dead_code)]
pub const KMER_SIZE: usize = 5;

/// Valid k-mer size range. `assign_kmer` requires k ≥ 3 (smaller k produces
/// uselessly coarse vectors) and k ≤ 8 (4^k ≤ 65536 fits in our u16 vectors
/// and matches the C++ assumption).
pub const KMER_SIZE_MIN: usize = 3;
pub const KMER_SIZE_MAX: usize = 8;

/// Smallest k for which the resident 8-bit k-mer screen is stored *sparsely*
/// (issue #43). The sparse `(index, count)` representation costs a fixed
/// ~6 KB/raw (≈seqlen entries), independent of k, whereas the dense `4^k` array
/// grows as `4^k`. The PacBio 93-sample pooled A/B (dense vs sparse, per k)
/// pinned the crossover precisely at where `4^k` passes ~6 KB:
///   - k5 (1 KB) / k6 (4 KB): dense is *smaller* than sparse, and its contiguous
///     `sum-of-min` sweep is cache-resident + auto-vectorised, so dense wins both
///     memory and wall (k6 sparse regressed +20.8% RSS *and* +20.1% dada wall).
///   - k7 (16 KB): sparse wins RSS (−22.6%) but 16 KB still fits cache, so the
///     dense sweep beats the branchy merge-join → +25.7% dada wall. A tradeoff,
///     and k7 is the production default — so we keep it dense.
///   - k8 (64 KB): dense spills cache; merge-join wins *both* (−68.3% RSS,
///     −17.3% wall) and makes k8 feasible at all (42.8 GB dense → 13.6 GB).
///
/// So sparse is gated to k≥8, where it is a pure win with no regression at any
/// smaller k; k≤7 keeps the byte-identical dense path.
pub const SPARSE_KMER_MIN: usize = 8;

/// Number of possible k-mers for a given k: 4^k = 1 << (2*k).
#[inline]
pub fn n_kmers(k: usize) -> usize {
    1 << (2 * k)
}

/// Encode a window of integer-encoded nucleotides to a k-mer index.
/// Returns `None` if any nucleotide value is not 1..=4 (A/C/G/T).
#[inline]
fn encode_kmer(window: &[u8]) -> Option<usize> {
    let mut kmer = 0usize;
    for &nt in window {
        let nti = nt as usize;
        if !(1..=4).contains(&nti) {
            return None;
        }
        kmer = 4 * kmer + (nti - 1);
    }
    Some(kmer)
}

// ---------------------------------------------------------------------------
// Assignment functions
// ---------------------------------------------------------------------------

/// Build a 16-bit k-mer frequency vector from an integer-encoded sequence.
///
/// `k` must be 3..=8 and strictly less than `seq.len()`.
/// Non-ACGT positions (values outside 1..=4) are silently skipped, matching
/// the C++ behaviour where `kmer = 999999` causes the k-mer to be ignored.
/// Counts saturate at `u16::MAX` via `saturating_add`.
/// Equivalent to C++ `assign_kmer`.
pub fn assign_kmer(seq: &[u8], k: usize) -> Vec<u16> {
    debug_assert!((3..=8).contains(&k), "k must be 3..=8");
    debug_assert!(seq.len() > k, "sequence must be longer than k");
    let mut kvec = vec![0u16; n_kmers(k)];
    for window in seq.windows(k) {
        if let Some(idx) = encode_kmer(window) {
            kvec[idx] = kvec[idx].saturating_add(1);
        }
    }
    kvec
}

/// Build an 8-bit k-mer frequency vector, saturating at 255.
///
/// Computed by downconverting the 16-bit vector, matching the C++
/// implementation that first builds a `uint16_t` vector then truncates.
/// Equivalent to C++ `assign_kmer8`.
pub fn assign_kmer8(seq: &[u8], k: usize) -> Vec<u8> {
    assign_kmer(seq, k)
        .into_iter()
        .map(|v| v.min(255) as u8)
        .collect()
}

/// Build a *sparse* 8-bit k-mer screen: sorted `(kmer_index, count)` pairs for
/// the k-mers actually present in `seq`, counts saturating at 255 (issue #43).
///
/// The index fits `u16` for all supported k (`4^8 = 65536` ≤ `u16::MAX + 1`,
/// the largest index being `4^k - 1 = 65535` at k=8). Entries are emitted in
/// ascending index order (a dense scan), which the merge-join in
/// [`kmer_dist8_sparse`] relies on. Built via the dense `u16` vector then
/// filtered; the dense intermediate is transient (freed per call, bounded by
/// thread count), while the resident result is ~`seqlen` entries instead of
/// `4^k` bytes — the whole point at large k.
pub fn assign_kmer8_sparse(seq: &[u8], k: usize) -> Vec<(u16, u8)> {
    assign_kmer(seq, k)
        .into_iter()
        .enumerate()
        .filter(|&(_, c)| c > 0)
        .map(|(idx, c)| (idx as u16, c.min(255) as u8))
        .collect()
}

/// Build the ordered k-mer vector: the k-mer index at each sequence position.
///
/// `kord[i]` is the index of the k-mer starting at position `i`. Positions
/// containing non-ACGT nucleotides produce index `0`, matching the C++
/// behaviour where the slot is initialised to 0 and never overwritten for
/// invalid k-mers.
/// Equivalent to C++ `assign_kmer_order`.
pub fn assign_kmer_order(seq: &[u8], k: usize) -> Vec<u16> {
    debug_assert!((1..=8).contains(&k), "k must be 1..=8");
    debug_assert!(seq.len() > k, "sequence must be longer than k");
    seq.windows(k)
        .map(|w| encode_kmer(w).unwrap_or(0) as u16)
        .collect()
}

/// Resident 8-bit k-mer screen representation (issue #43).
///
/// `Dense` is the classic `4^k`-byte frequency array (used for k < [`SPARSE_KMER_MIN`]);
/// `Sparse` is sorted `(index, count)` pairs for present k-mers only (k ≥
/// `SPARSE_KMER_MIN`). Both yield identical [`kmer_dist8`] results — `Sparse`
/// merely skips the buckets where the dense `min` would be zero.
#[derive(Clone)]
pub enum KmerScreen {
    Dense(Vec<u8>),
    Sparse(Vec<(u16, u8)>),
}

impl KmerScreen {
    /// 8-bit k-mer distance against another screen of the same representation.
    ///
    /// Returns `-1.0` on saturation overflow (a k-mer at ≥255 in *both* seqs),
    /// matching [`kmer_dist8`]. Both raws in a run share `k`, hence the same
    /// variant; mixed variants are a programming error.
    #[inline]
    pub fn dist8(&self, other: &KmerScreen, len1: usize, len2: usize, k: usize) -> f64 {
        match (self, other) {
            (KmerScreen::Dense(a), KmerScreen::Dense(b)) => kmer_dist8(a, len1, b, len2, k),
            (KmerScreen::Sparse(a), KmerScreen::Sparse(b)) => {
                kmer_dist8_sparse(a, len1, b, len2, k)
            }
            _ => unreachable!("mixed dense/sparse k-mer screens (k must be uniform per run)"),
        }
    }

    /// Resident byte footprint of this screen (for `--verbose` accounting).
    #[inline]
    pub fn resident_bytes(&self) -> usize {
        match self {
            KmerScreen::Dense(v) => v.len(),
            KmerScreen::Sparse(v) => v.len() * std::mem::size_of::<(u16, u8)>(),
        }
    }

    /// Number of *distinct* k-mers present in this sequence (sparse entries, or
    /// dense nonzero buckets). Bounded by `len - k + 1`; below that signals
    /// low-complexity/repetitive content. For `--verbose` diagnostics (#43).
    #[inline]
    pub fn distinct_kmers(&self) -> usize {
        match self {
            KmerScreen::Dense(v) => v.iter().filter(|&&c| c > 0).count(),
            KmerScreen::Sparse(v) => v.len(),
        }
    }

    /// Invoke `f` with each present k-mer index, for tallying the pooled union
    /// of distinct k-mers across all uniques (`--verbose` diagnostics, #43).
    #[inline]
    pub fn for_each_present_index<F: FnMut(usize)>(&self, mut f: F) {
        match self {
            KmerScreen::Dense(v) => {
                for (i, &c) in v.iter().enumerate() {
                    if c > 0 {
                        f(i);
                    }
                }
            }
            KmerScreen::Sparse(v) => {
                for &(idx, _) in v {
                    f(idx as usize);
                }
            }
        }
    }
}

/// Per-raw data for the exact screen bound in front of [`kmer_dist8`] (#295).
///
/// For two raws with `D` shared distinct k-mers,
/// `Σ min(a_i, b_i) ≤ D + min(excess_a, excess_b)`: over the shared buckets
/// `min(a, b) ≤ 1 + (a - 1)`, and `Σ (a - 1)` over them is at most
/// `excess = nkmers - distinct`. So `1 - (D + min excess) / scale` is a lower
/// bound on the k-mer distance, and a pair whose bound already exceeds the
/// cutoff fails the screen without reading the `4^k`-byte count vectors. The
/// bitmap is 8x smaller than those. `excess` comes from the sequence, not from
/// `kmer8`, whose counts saturate at 255.
///
/// The bitmap lives in a [`BoundArena`] shared by many raws (#366). The screen
/// reads one bitmap per raw in raw order, so packing them back to back, each
/// on its own cache lines, replaces ~2.75 scattered lines per pair with 2
/// sequential ones.
#[derive(Clone)]
pub struct KmerBound {
    arena: std::sync::Arc<BoundArena>,
    slot: u32,
    excess: u32,
}

/// One cache line of bitmap words.
#[derive(Clone, Copy, Default)]
#[repr(C, align(64))]
struct BoundLine([u64; 8]);

/// Presence bitmaps of many raws, back to back, each starting on a cache line
/// (#366). [`assign_kmers_packed`] builds one for a whole pool;
/// [`raw_assign_kmers`] builds a one-slot arena per raw.
pub struct BoundArena {
    /// `u64` words per bitmap: `4^k / 64`, rounded up.
    words: usize,
    /// Cache lines per bitmap.
    stride: usize,
    lines: Box<[BoundLine]>,
}

impl BoundArena {
    fn new(k: usize, slots: usize) -> Self {
        let words = (1usize << (2 * k)).div_ceil(64);
        let stride = words.div_ceil(8);
        BoundArena {
            words,
            stride,
            lines: vec![BoundLine::default(); slots * stride].into_boxed_slice(),
        }
    }

    #[inline]
    fn bits(&self, slot: u32) -> &[u64] {
        let lines = &self.lines[slot as usize * self.stride..][..self.stride];
        // SAFETY: `BoundLine` is `repr(C)` over `[u64; 8]` with no padding, so
        // `stride` consecutive lines are `stride * 8 >= words` contiguous,
        // initialised, aligned `u64`s that live as long as `self`.
        unsafe { std::slice::from_raw_parts(lines.as_ptr().cast::<u64>(), self.words) }
    }

    /// Set slot `slot`'s bitmap from `kmer8` and return its excess.
    fn fill(&mut self, slot: usize, seq: &[u8], kmer8: &[u8], k: usize) -> u32 {
        let lines = &mut self.lines[slot * self.stride..][..self.stride];
        let mut distinct = 0u32;
        for (i, &c) in kmer8.iter().enumerate() {
            if c > 0 {
                lines[i / 512].0[(i / 64) % 8] |= 1 << (i % 64);
                distinct += 1;
            }
        }
        let nkmers = seq.windows(k).filter(|w| encode_kmer(w).is_some()).count() as u32;
        nkmers - distinct
    }
}

impl KmerBound {
    fn new(seq: &[u8], kmer8: &[u8], k: usize) -> Self {
        let mut arena = BoundArena::new(k, 1);
        let excess = arena.fill(0, seq, kmer8, k);
        KmerBound {
            arena: std::sync::Arc::new(arena),
            slot: 0,
            excess,
        }
    }

    /// True when the pair's k-mer distance certainly exceeds `cutoff`, so the
    /// screen can reject it unread. Never true for a pair the full screen
    /// passes. `len1`/`len2` and `k` as for [`kmer_dist8`].
    #[inline]
    pub fn rejects(
        &self,
        other: &KmerBound,
        len1: usize,
        len2: usize,
        k: usize,
        cutoff: f64,
    ) -> bool {
        let shared =
            crate::simd::and_popcount(self.arena.bits(self.slot), other.arena.bits(other.slot));
        let scale = (len1.min(len2) - k + 1) as f64;
        1.0 - (shared + self.excess.min(other.excess)) as f64 / scale > cutoff
    }
}

/// Whether the #295 bound is built and used: on unless `DADA2RS_KMER_BOUND=0`
/// (or `off`), and only for the dense screen (k < [`SPARSE_KMER_MIN`]).
pub fn kmer_bound_gate() -> bool {
    static VALUE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *VALUE.get_or_init(|| {
        !matches!(
            std::env::var("DADA2RS_KMER_BOUND").as_deref(),
            Ok("0") | Ok("off") | Ok("false")
        )
    })
}

/// Populate the resident k-mer screen fields (`kmer8`, `kord`) on a `Raw`.
///
/// The exact 16-bit frequency vector is intentionally NOT stored (issue #32):
/// it dominated pooled RSS at k7 and is only consulted on the `kmer_dist8`
/// overflow fallback, where it is recomputed from `seq` via [`assign_kmer`].
/// The screen is stored sparsely for k ≥ [`SPARSE_KMER_MIN`] (issue #43).
pub fn raw_assign_kmers(raw: &mut Raw, k: usize) {
    let screen = if k >= SPARSE_KMER_MIN {
        KmerScreen::Sparse(assign_kmer8_sparse(&raw.seq, k))
    } else {
        let v = assign_kmer8(&raw.seq, k);
        raw.kmer_bound = kmer_bound_gate().then(|| KmerBound::new(&raw.seq, &v, k));
        KmerScreen::Dense(v)
    };
    raw.kmer8 = Some(screen);
    raw.kord = Some(assign_kmer_order(&raw.seq, k));
}

/// [`raw_assign_kmers`] for a whole pool, with every raw's bound bitmap in one
/// [`BoundArena`] in raw order (#366). The arena is allocated before the
/// per-raw vectors, so it is one contiguous block. Same vectors and bounds as
/// calling [`raw_assign_kmers`] on each raw.
pub fn assign_kmers_packed(raws: &mut [Raw], k: usize) {
    if k >= SPARSE_KMER_MIN || !kmer_bound_gate() {
        for raw in raws.iter_mut() {
            raw_assign_kmers(raw, k);
        }
        return;
    }
    let mut arena = BoundArena::new(k, raws.len());
    let mut excess = Vec::with_capacity(raws.len());
    for (slot, raw) in raws.iter_mut().enumerate() {
        let v = assign_kmer8(&raw.seq, k);
        excess.push(arena.fill(slot, &raw.seq, &v, k));
        raw.kmer8 = Some(KmerScreen::Dense(v));
        raw.kord = Some(assign_kmer_order(&raw.seq, k));
    }
    let arena = std::sync::Arc::new(arena);
    for (slot, (raw, excess)) in raws.iter_mut().zip(excess).enumerate() {
        raw.kmer_bound = Some(KmerBound {
            arena: arena.clone(),
            slot: slot as u32,
            excess,
        });
    }
}

// ---------------------------------------------------------------------------
// Distance functions
// ---------------------------------------------------------------------------

/// K-mer frequency-vector distance between two sequences.
///
/// `dist = 1 - dotsum / (min(len1, len2) - k + 1)`
/// where `dotsum = Σ min(kv1[i], kv2[i])`.
///
/// Equivalent to C++ `kmer_dist` and `kmer_dist_SSEi`.
pub fn kmer_dist(kv1: &[u16], len1: usize, kv2: &[u16], len2: usize, k: usize) -> f64 {
    let dotsum: u32 = kv1
        .iter()
        .zip(kv2.iter())
        .map(|(&a, &b)| a.min(b) as u32)
        .sum();
    let scale = (len1.min(len2) - k + 1) as f64;
    1.0 - dotsum as f64 / scale
}

/// K-mer frequency-vector distance using 8-bit vectors.
///
/// Returns `-1.0` if any element of the element-wise minimum equals 255,
/// indicating saturation overflow and an unreliable result.
/// Equivalent to C++ `kmer_dist_SSEi_8`.
///
/// LLVM auto-vectorises this to NEON `umin.16b` on aarch64 (loop processes
/// 32 B/iter with 4 parallel u32 accumulators) and equivalent SSE/AVX on
/// x86-64. Measured at ~33–39 GB/s (memory-bandwidth-bound) for k≥5 on
/// Apple Silicon — see the `bench` module in this file. No manual SIMD is
/// needed.
pub fn kmer_dist8(kv1: &[u8], len1: usize, kv2: &[u8], len2: usize, k: usize) -> f64 {
    let mut dotsum = 0u32;
    let mut overflow = false;
    for (&a, &b) in kv1.iter().zip(kv2.iter()) {
        let m = a.min(b);
        if m == 255 {
            overflow = true;
        }
        dotsum += m as u32;
    }
    if overflow {
        return -1.0;
    }
    let scale = (len1.min(len2) - k + 1) as f64;
    1.0 - dotsum as f64 / scale
}

/// Sparse counterpart of [`kmer_dist8`] over sorted `(index, count)` pairs
/// (issue #43).
///
/// The dense distance is `1 - Σ min(a[i], b[i]) / scale`; `min` is zero at any
/// bucket where either count is zero, so only k-mers present in *both* sequences
/// contribute. A merge-join over the two ascending-index vectors visits exactly
/// those, giving a result bit-identical to the dense path while touching
/// ~`seqlen` entries instead of `4^k`. Overflow (`min == 255`) is detected on the
/// matching buckets, the only place a saturated `min` can arise.
pub fn kmer_dist8_sparse(
    kv1: &[(u16, u8)],
    len1: usize,
    kv2: &[(u16, u8)],
    len2: usize,
    k: usize,
) -> f64 {
    let mut dotsum = 0u32;
    let (mut i, mut j) = (0usize, 0usize);
    while i < kv1.len() && j < kv2.len() {
        let (ai, ac) = kv1[i];
        let (bi, bc) = kv2[j];
        match ai.cmp(&bi) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                let m = ac.min(bc);
                if m == 255 {
                    return -1.0;
                }
                dotsum += m as u32;
                i += 1;
                j += 1;
            }
        }
    }
    let scale = (len1.min(len2) - k + 1) as f64;
    1.0 - dotsum as f64 / scale
}

/// Ordered k-mer distance (fraction of positionally mismatched k-mers).
///
/// Returns `-1.0` if the sequence lengths differ.
/// Equivalent to C++ `kord_dist` and `kord_dist_SSEi`.
pub fn kord_dist(kord1: &[u16], len1: usize, kord2: &[u16], len2: usize, k: usize) -> f64 {
    if len1 != len2 {
        return -1.0;
    }
    let klen = match len1.checked_sub(k.saturating_sub(1)) {
        Some(l) if l > 0 => l,
        _ => return -1.0,
    };
    let dotsum: u32 = kord1[..klen]
        .iter()
        .zip(kord2[..klen].iter())
        .map(|(a, b)| (a == b) as u32)
        .sum();
    1.0 - dotsum as f64 / klen as f64
}

#[cfg(test)]
mod bound_tests {
    use super::*;

    fn lcg(s: &mut u64) -> u64 {
        *s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *s >> 33
    }

    /// Unrelated, related (mutated copies), N-bearing and low-complexity
    /// sequences, the last long enough that a k-mer occurs >255 times (the
    /// 8-bit overflow case the bound must not be fooled by).
    fn corpus(st: &mut u64) -> Vec<Vec<u8>> {
        let mut v: Vec<Vec<u8>> = Vec::new();
        for _ in 0..40 {
            let n = 60 + (lcg(st) % 500) as usize;
            let base: Vec<u8> = (0..n).map(|_| 1 + (lcg(st) % 4) as u8).collect();
            for _ in 0..4 {
                let mut m = base.clone();
                for _ in 0..(lcg(st) % 40) {
                    let i = (lcg(st) as usize) % m.len();
                    m[i] = 1 + (lcg(st) % 5) as u8; // includes N (5)
                }
                v.push(m);
            }
            v.push(base);
        }
        // Two mutated copies of each repeat, so near pairs exist on the
        // overflow path too.
        for unit in [1usize, 2, 3] {
            let rep: Vec<u8> = (0..unit).map(|_| 1 + (lcg(st) % 4) as u8).collect();
            for _ in 0..2 {
                let mut s: Vec<u8> = rep.iter().copied().cycle().take(1200).collect();
                for _ in 0..30 {
                    let i = (lcg(st) as usize) % s.len();
                    s[i] = 1 + (lcg(st) % 4) as u8;
                }
                v.push(s);
            }
        }
        v
    }

    /// The bound never rejects a pair whose exact (16-bit) k-mer distance is
    /// within the cutoff, and does reject most far pairs (#295).
    #[test]
    fn bound_is_exact_and_bites() {
        let mut st = 0x295u64;
        let seqs = corpus(&mut st);
        for k in [5usize, 6, 7] {
            let prep: Vec<(Vec<u16>, KmerBound)> = seqs
                .iter()
                .map(|s| (assign_kmer(s, k), KmerBound::new(s, &assign_kmer8(s, k), k)))
                .collect();
            let (mut far, mut caught) = (0u64, 0u64);
            for cutoff in [0.1, 0.3, 0.42, 0.6] {
                for (i, a) in seqs.iter().enumerate() {
                    for (j, b) in seqs.iter().enumerate() {
                        if i == j || a.len() <= k || b.len() <= k {
                            continue;
                        }
                        let exact = kmer_dist(&prep[i].0, a.len(), &prep[j].0, b.len(), k);
                        let rej = prep[i].1.rejects(&prep[j].1, a.len(), b.len(), k, cutoff);
                        assert!(
                            !rej || exact > cutoff,
                            "k={k} cutoff={cutoff}: bound rejected a pair at distance {exact}"
                        );
                        if exact > cutoff {
                            far += 1;
                            caught += rej as u64;
                        }
                    }
                }
            }
            assert!(
                caught * 2 > far,
                "k={k}: bound caught only {caught} of {far} far pairs"
            );
        }
    }

    /// The packed arena gives each raw the same vectors and the same bound
    /// verdicts as building it alone (#366), at k from 3 to 7, including k
    /// whose bitmap is shorter than a cache line.
    #[test]
    fn packed_bounds_match_per_raw() {
        let mut st = 0x366u64;
        let seqs: Vec<Vec<u8>> = corpus(&mut st)
            .into_iter()
            .filter(|s| s.len() > 8)
            .collect();
        for k in 3..=7usize {
            let mut alone: Vec<Raw> = seqs
                .iter()
                .map(|s| Raw::new(s.clone(), None, 1, false))
                .collect();
            let mut packed: Vec<Raw> = seqs
                .iter()
                .map(|s| Raw::new(s.clone(), None, 1, false))
                .collect();
            for r in &mut alone {
                raw_assign_kmers(r, k);
            }
            assign_kmers_packed(&mut packed, k);
            for (a, p) in alone.iter().zip(&packed) {
                assert_eq!(a.kord, p.kord, "k={k}");
                match (&a.kmer8, &p.kmer8) {
                    (Some(KmerScreen::Dense(x)), Some(KmerScreen::Dense(y))) => {
                        assert_eq!(x, y, "k={k}")
                    }
                    _ => panic!("k={k}: expected dense screens"),
                }
            }
            let mut rejected = 0u32;
            for cutoff in [0.1, 0.3, 0.42] {
                for i in 0..seqs.len() {
                    for j in 0..seqs.len() {
                        let (l1, l2) = (seqs[i].len(), seqs[j].len());
                        let ba = alone[i].kmer_bound.as_ref().unwrap();
                        let bp = packed[i].kmer_bound.as_ref().unwrap();
                        let ra =
                            ba.rejects(alone[j].kmer_bound.as_ref().unwrap(), l1, l2, k, cutoff);
                        let rp =
                            bp.rejects(packed[j].kmer_bound.as_ref().unwrap(), l1, l2, k, cutoff);
                        assert_eq!(ra, rp, "k={k} cutoff={cutoff} pair {i},{j}");
                        rejected += rp as u32;
                    }
                }
            }
            assert!(
                rejected > 0,
                "k={k}: no pair rejected, so nothing was compared"
            );
        }
    }
}

#[cfg(test)]
mod sparse_tests {
    use super::*;

    // Deterministic pseudo-random ACGT (1..=4) sequence.
    fn make_seq(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                ((s >> 33) % 4) as u8 + 1
            })
            .collect()
    }

    /// Sparse builder must round-trip to the dense vector exactly.
    #[test]
    fn sparse_reconstructs_dense() {
        for &k in &[6usize, 7, 8] {
            for seed in 0..8 {
                let seq = make_seq(300, seed);
                let dense = assign_kmer8(&seq, k);
                let sparse = assign_kmer8_sparse(&seq, k);
                // ascending, unique indices
                assert!(sparse.windows(2).all(|w| w[0].0 < w[1].0));
                let mut reconstructed = vec![0u8; n_kmers(k)];
                for &(idx, c) in &sparse {
                    reconstructed[idx as usize] = c;
                }
                assert_eq!(dense, reconstructed, "k={k} seed={seed}");
            }
        }
    }

    /// Sparse merge-join distance must be bit-identical to the dense sweep.
    #[test]
    fn sparse_dist_matches_dense() {
        for &k in &[6usize, 7, 8] {
            for seed in 0..16 {
                let a = make_seq(250, seed);
                let b = make_seq(250, seed + 100);
                let (da, db) = (assign_kmer8(&a, k), assign_kmer8(&b, k));
                let (sa, sb) = (assign_kmer8_sparse(&a, k), assign_kmer8_sparse(&b, k));
                let dense = kmer_dist8(&da, a.len(), &db, b.len(), k);
                let sparse = kmer_dist8_sparse(&sa, a.len(), &sb, b.len(), k);
                assert_eq!(dense.to_bits(), sparse.to_bits(), "k={k} seed={seed}");
                // identical sequences → distance 0
                let sparse_self = kmer_dist8_sparse(&sa, a.len(), &sa, a.len(), k);
                assert_eq!(
                    sparse_self.to_bits(),
                    0.0f64.to_bits(),
                    "self k={k} seed={seed}"
                );
            }
        }
    }

    /// Overflow (a k-mer at ≥255 in both seqs) must return -1.0 in both paths.
    #[test]
    fn sparse_dist_overflow_matches_dense() {
        let k = 6;
        // a 300-A homopolymer: the all-A k-mer occurs 295× (>255) → saturates
        let seq = vec![1u8; 300];
        let dense = assign_kmer8(&seq, k);
        let sparse = assign_kmer8_sparse(&seq, k);
        let d = kmer_dist8(&dense, seq.len(), &dense, seq.len(), k);
        let s = kmer_dist8_sparse(&sparse, seq.len(), &sparse, seq.len(), k);
        assert_eq!(d, -1.0);
        assert_eq!(s, -1.0);
    }
}

#[cfg(test)]
mod bench {
    use super::*;
    use std::time::Instant;

    fn make_kv(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (s >> 33) as u8 & 0x07 // small values to avoid saturation
            })
            .collect()
    }

    #[test]
    #[ignore] // run explicitly: cargo test --release -- --ignored bench_kmer_dist8 --nocapture
    fn bench_kmer_dist8() {
        for &k in &[3usize, 5, 7, 8] {
            let n = 1 << (2 * k);
            let a = make_kv(n, 11);
            let b = make_kv(n, 22);
            let iters = 2_000_000 / n.max(1); // amortise call count across sizes
            let reps = 100usize;

            // Warmup
            let mut acc = 0.0f64;
            for _ in 0..(iters / 10).max(1) {
                acc += kmer_dist8(&a, 250, &b, 250, k);
            }

            let t0 = Instant::now();
            for _ in 0..reps {
                for _ in 0..iters {
                    acc += kmer_dist8(&a, 250, &b, 250, k);
                }
            }
            let dt = t0.elapsed();
            std::hint::black_box(acc);

            let total_calls = (iters * reps) as f64;
            let ns_per_call = dt.as_nanos() as f64 / total_calls;
            let bytes_per_call = 2.0 * n as f64;
            let gbs = bytes_per_call * total_calls / dt.as_secs_f64() / 1e9;
            println!(
                "  k={k:>1} (n={n:>5}): {ns_per_call:>7.1} ns/call, {gbs:>6.1} GB/s, {:>10.0} calls/s, {} iters × {} reps",
                total_calls / dt.as_secs_f64(),
                iters,
                reps,
            );
        }
    }
}
