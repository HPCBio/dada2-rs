//! Naive Bayes k-mer taxonomic classifier.
//!
//! Ports `taxonomy.cpp`, excluding all R/Rcpp and RcppParallel wrappers.
//!
//! ## Algorithm overview
//! 1. Build a log-probability table: for each genus × k-mer, log P(kmer | genus),
//!    smoothed by a cross-genus kmer prior (Laplace-like).
//! 2. For each query sequence, compute the sorted k-mer index array and find the
//!    genus that maximises the sum of log probabilities (ties broken uniformly at
//!    random — reservoir sampling).
//! 3. Bootstrap confidence: resample 1/8 of the query's k-mers `NBOOT` times and
//!    record how often each bootstrap hit agrees with the full assignment at every
//!    taxonomic level.
//!
//! Sequences shorter than 50 bp receive no assignment (`None`).
//!
//! ## Differences from the C++ original
//! - Random numbers are generated on-the-fly per sequence via a local `SmallRng`
//!   keyed on the sequence, so results do not depend on input order (issue #187)
//!   instead of being pre-allocated by `Rcpp::runif`.
//! - Runs are reproducible by default: the seed has a fixed value unless the
//!   caller overrides it (see [`assign_taxonomy`]).
//! - `RcppParallel::parallelFor` is replaced by Rayon `par_iter`.
//! - All indexing is 0-based; callers should add 1 if they need R-style output.
//! - `Rcpp::checkUserInterrupt()` is removed (no R event loop).

use std::collections::{BTreeSet, HashMap};

use rand::SeedableRng;
use rand::distributions::{Distribution, Standard};
use rand::rngs::SmallRng;

use crate::sequence_table::md5_seed;
use rayon::prelude::*;

/// Number of bootstrap replicates.  Matches C++ `NBOOT`.
pub const NBOOT: usize = 100;

/// K-mer size used for classification.  Matches the hard-coded `k=8` in C++.
pub const TAX_K: usize = 8;

/// Minimum query sequence length for an assignment to be attempted.
const MIN_SEQ_LEN: usize = 50;

// ---------------------------------------------------------------------------
// Output type
// ---------------------------------------------------------------------------

/// Output of [`assign_taxonomy`].
pub struct TaxonomyResult {
    /// For each query sequence (in input order), the 0-indexed best-genus index,
    /// or `None` if the sequence was too short to classify.
    pub assignments: Vec<Option<usize>>,
    /// Bootstrap agreement counts with shape `[nseq][nlevel]`.
    /// `boot_counts[i][l]` is the number of `NBOOT` bootstrap replicates whose
    /// genus assignment matched the full assignment at taxonomic level `l`.
    pub boot_counts: Vec<Vec<u32>>,
    /// Per-bootstrap genus assignments with shape `[nseq][NBOOT]`.
    /// `boot_taxa[i][b]` is the 0-indexed genus chosen in replicate `b` for
    /// sequence `i`, or `None` if the sequence was too short.
    #[allow(dead_code)]
    pub boot_taxa: Vec<Vec<Option<usize>>>,
}

// ---------------------------------------------------------------------------
// Private helpers
// ---------------------------------------------------------------------------

/// Compute the k-mer index for an ASCII window of length `k`.
/// Returns `None` if any base is not A/C/G/T (case-sensitive).
/// Equivalent to C++ `tax_kmer`.
fn tax_kmer(window: &[u8], k: usize) -> Option<usize> {
    let mut kmer = 0usize;
    for &b in &window[..k] {
        let nti = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        kmer = 4 * kmer + nti;
    }
    Some(kmer)
}

/// Collect sorted k-mer indices for all valid k-mers in `seq`.
/// Equivalent to C++ `tax_karray`.
fn tax_karray(seq: &[u8], k: usize) -> Vec<usize> {
    let klen = seq.len().saturating_sub(k - 1);
    let mut arr: Vec<usize> = (0..klen).filter_map(|i| tax_kmer(&seq[i..], k)).collect();
    arr.sort_unstable();
    arr
}

/// Find the genus that maximises `Σ log P(kmer | genus)` over the query's
/// sorted k-mer array.
///
/// Ties are broken by uniform reservoir sampling (each tied genus has equal
/// probability of being selected).  This matches the C++ behaviour exactly.
///
/// Returns `(best_genus_idx, max_logp)`.
/// Equivalent to C++ `get_best_genus`.
fn get_best_genus(
    karray: &[usize],
    ngenus: usize,
    model: &Model,
    logp: &mut [f32],
    rng: &mut SmallRng,
) -> (usize, f32) {
    model.score(karray, ngenus, logp);

    let mut max_g = 0usize;
    let mut max_logp = f32::NEG_INFINITY;
    let mut nmax = 0u32;
    for (g, &lp) in logp.iter().enumerate() {
        // R stops a genus once its partial sum falls below the best so far.
        // Every table entry is negative, so partial sums only fall, and such a
        // genus ends strictly below the best: skipping it here is the same.
        if lp < max_logp {
            continue;
        }
        if max_logp > 0.0 || lp > max_logp {
            // New maximum.
            max_logp = lp;
            max_g = g;
            nmax = 1;
        } else if lp == max_logp {
            // Tied: keep with probability 1/nmax (reservoir sampling).
            nmax += 1;
            let u: f64 = Standard.sample(rng);
            if u < 1.0 / nmax as f64 {
                max_g = g;
            }
        }
    }
    (max_g, max_logp)
}

/// A per-genus count of references containing a k-mer.
trait KmerCount: Copy + Default + Send + Sync {
    fn incr(&mut self);
    fn value(self) -> f32;
}

impl KmerCount for u16 {
    fn incr(&mut self) {
        *self += 1;
    }
    fn value(self) -> f32 {
        self as f32
    }
}

impl KmerCount for u32 {
    fn incr(&mut self) {
        *self += 1;
    }
    fn value(self) -> f32 {
        self as f32
    }
}

/// The classifier's model: the dense `log P(kmer | genus)` table, or only its
/// entries for k-mers a genus contains (#427).
enum Model {
    Dense(Vec<f32>),
    Sparse(SparseModel),
}

/// `log P(km | g) = ln((c + prior[km]) / d[g])` for `c` references of genus g
/// containing km, and `ln prior[km] - ln d[g]` when `c = 0`. So a query's score
/// is `Σ ln prior - n ln d[g]` plus, over the present pairs only,
/// `ln(c + prior) - ln prior`. Rows are k-mer-major (CSR), genera ascending.
struct SparseModel {
    offsets: Vec<usize>,
    genus: Vec<u32>,
    delta: Vec<f32>,
    ln_prior: Vec<f64>,
    ln_denom: Vec<f64>,
}

thread_local! {
    /// Per-thread f64 accumulators for [`Model::Sparse`] scoring.
    static SPARSE_ACC: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
}

impl Model {
    /// Each genus's score for the k-mer windows `karray`, into `logp`.
    fn score(&self, karray: &[usize], ngenus: usize, logp: &mut [f32]) {
        logp.fill(0.0);
        match self {
            // Accumulated k-mer by k-mer in `karray` order, so each genus gets
            // the same f32 sum R computes genus by genus.
            Model::Dense(lgk) => {
                for &km in karray {
                    let row = &lgk[km * ngenus..(km + 1) * ngenus];
                    for (acc, &v) in logp.iter_mut().zip(row) {
                        *acc += v;
                    }
                }
            }
            // Summed in f64: the shared term (~1e3) and each genus's deltas
            // (~5e2) cancel against `n ln d` to a score of ~1e2, and in f32
            // that left ~1e-3 of error that differs between genera.
            Model::Sparse(m) => SPARSE_ACC.with_borrow_mut(|acc| {
                acc.clear();
                acc.resize(ngenus, 0.0);
                let mut base = 0.0f64;
                for &km in karray {
                    base += m.ln_prior[km];
                    let (lo, hi) = (m.offsets[km], m.offsets[km + 1]);
                    for (&g, &d) in m.genus[lo..hi].iter().zip(&m.delta[lo..hi]) {
                        acc[g as usize] += d as f64;
                    }
                }
                let n = karray.len() as f64;
                for ((lp, &a), &ld) in logp.iter_mut().zip(acc.iter()).zip(&m.ln_denom) {
                    *lp = (base + a - n * ld) as f32;
                }
            }),
        }
    }
}

/// Build the sparse model: one pass for row lengths and per-k-mer reference
/// counts, then one per genus block to fill the rows in genus order.
fn build_sparse(
    refs: &[&[u8]],
    refs_by_genus: &[Vec<usize>],
    k: usize,
) -> Result<SparseModel, String> {
    let n_kmers = 1usize << (2 * k);
    let ngenus = refs_by_genus.len();
    let nref: usize = refs_by_genus.iter().map(Vec::len).sum();

    // Pass 1: genera per k-mer and references per k-mer.
    let (row_len, n_with) = refs_by_genus
        .par_iter()
        .fold(
            || {
                let z = || vec![0u32; n_kmers];
                (z(), z(), z(), vec![0u32; n_kmers], Vec::new())
            },
            |(mut row_len, mut n_with, mut count, mut seen, mut touched), members| {
                for &i in members {
                    distinct_kmers(refs[i], k, i as u32 + 1, &mut seen, |km| {
                        if count[km] == 0 {
                            touched.push(km);
                        }
                        count[km] += 1;
                    });
                }
                for km in touched.drain(..) {
                    row_len[km] += 1;
                    n_with[km] += count[km];
                    count[km] = 0;
                }
                (row_len, n_with, count, seen, touched)
            },
        )
        .map(|(r, n, ..)| (r, n))
        .reduce(
            || (vec![0u32; n_kmers], vec![0u32; n_kmers]),
            |(mut ra, mut na), (rb, nb)| {
                ra.iter_mut().zip(&rb).for_each(|(a, b)| *a += b);
                na.iter_mut().zip(&nb).for_each(|(a, b)| *a += b);
                (ra, na)
            },
        );

    let mut offsets = Vec::with_capacity(n_kmers + 1);
    offsets.push(0usize);
    for &r in &row_len {
        offsets.push(offsets.last().unwrap() + r as usize);
    }
    let nnz = offsets[n_kmers];
    warn_if_large(ngenus, sparse_bytes(nnz));
    let alloc_err = || model_alloc_error(ngenus, sparse_bytes(nnz));
    let mut genus = try_zeroed::<u32>(nnz).ok_or_else(alloc_err)?;
    let mut delta = try_zeroed::<f32>(nnz).ok_or_else(alloc_err)?;
    let prior: Vec<f32> = n_with
        .iter()
        .map(|&n| (n as f32 + 0.5) / (1.0 + nref as f32))
        .collect();
    let ln_prior: Vec<f64> = prior.iter().map(|&p| (p as f64).ln()).collect();

    // Pass 2: per genus block, count, then append each genus's present k-mers
    // to their rows. Rows are split into disjoint k-mer chunks so the append
    // runs in parallel; `fill[km]` is the next free slot of row km.
    const CHUNK: usize = 256;
    let mut fill: Vec<usize> = offsets[..n_kmers].to_vec();
    let mut counts = vec![0u32; GENUS_BLOCK.min(ngenus.max(1)) * n_kmers];
    for (gb, block) in refs_by_genus.chunks(GENUS_BLOCK).enumerate() {
        let g0 = gb * GENUS_BLOCK;
        let counts = &mut counts[..block.len() * n_kmers];
        counts
            .par_chunks_mut(n_kmers)
            .zip(block.par_iter())
            .for_each_init(
                || vec![0u32; n_kmers],
                |seen, (row, members)| {
                    row.fill(0);
                    for &i in members {
                        distinct_kmers(refs[i], k, i as u32 + 1, seen, |km| row[km] += 1);
                    }
                },
            );
        let counts = &*counts;

        let mut parts = Vec::with_capacity(n_kmers / CHUNK);
        let (mut g_rest, mut d_rest) = (&mut genus[..], &mut delta[..]);
        for c in 0..n_kmers.div_ceil(CHUNK) {
            let (lo, hi) = (c * CHUNK, ((c + 1) * CHUNK).min(n_kmers));
            let len = offsets[hi] - offsets[lo];
            let (gh, gt) = std::mem::take(&mut g_rest).split_at_mut(len);
            let (dh, dt) = std::mem::take(&mut d_rest).split_at_mut(len);
            (g_rest, d_rest) = (gt, dt);
            parts.push((lo, hi, gh, dh));
        }
        parts
            .into_par_iter()
            .zip(fill.par_chunks_mut(CHUNK))
            .for_each(|((lo, hi, gs, ds), fill)| {
                let base = offsets[lo];
                for (j, km) in (lo..hi).enumerate() {
                    for (g, row) in counts.chunks(n_kmers).enumerate() {
                        let c = row[km];
                        if c > 0 {
                            let at = fill[j] - base;
                            gs[at] = (g0 + g) as u32;
                            ds[at] =
                                ((c as f32 + prior[km]) as f64).ln() as f32 - ln_prior[km] as f32;
                            fill[j] += 1;
                        }
                    }
                }
            });
    }

    let ln_denom = refs_by_genus
        .iter()
        .map(|m| (m.len() as f64 + 1.0).ln())
        .collect();
    Ok(SparseModel {
        offsets,
        genus,
        delta,
        ln_prior,
        ln_denom,
    })
}

/// Table of `log P(kmer | genus)`, k-mer-major (`lgk[km * ngenus + g]`): the
/// classifier's model as R's `C_assign_taxonomy2` builds it, transposed so one
/// query k-mer reads one contiguous row of genera (#396).
fn build_log_table(
    refs: &[&[u8]],
    ref_to_genus: &[usize],
    ngenus: usize,
    k: usize,
) -> Result<Vec<f32>, String> {
    let mut refs_by_genus: Vec<Vec<usize>> = vec![Vec::new(); ngenus];
    for (i, &g) in ref_to_genus.iter().enumerate() {
        refs_by_genus[g].push(i);
    }
    // u16 counts halve the per-block buffer; a genus can only overflow them
    // past 65,535 references (SILVA 138.2's largest has 11,639).
    if refs_by_genus.iter().all(|m| m.len() <= u16::MAX as usize) {
        log_table_from_counts::<u16>(refs, &refs_by_genus, k, GENUS_BLOCK)
    } else {
        log_table_from_counts::<u32>(refs, &refs_by_genus, k, GENUS_BLOCK)
    }
}

/// Genera counted at a time while building the table: 1,024 genera of u16
/// counts at k = 8 is a 128 MiB buffer.
const GENUS_BLOCK: usize = 1024;

fn log_table_from_counts<C: KmerCount>(
    refs: &[&[u8]],
    refs_by_genus: &[Vec<usize>],
    k: usize,
    genus_block: usize,
) -> Result<Vec<f32>, String> {
    let n_kmers = 1usize << (2 * k);
    let ngenus = refs_by_genus.len();
    let nref: usize = refs_by_genus.iter().map(Vec::len).sum();
    const BLOCK: usize = 64;

    // Genera are counted a block at a time, so only one block's counts are
    // held beside the table: counts[g * n_kmers + km] is the number of genus
    // g0 + g references containing km. Each block's counts go into the table
    // k-mer-major, and n_with[km] sums them over genera.
    let alloc_err = || model_alloc_error(ngenus, table_bytes(ngenus, n_kmers));
    let mut lgk = n_kmers
        .checked_mul(ngenus)
        .and_then(try_zeroed::<f32>)
        .ok_or_else(alloc_err)?;
    let mut n_with = vec![0u32; n_kmers];
    let mut counts = try_zeroed::<C>(genus_block.min(ngenus) * n_kmers).ok_or_else(alloc_err)?;
    for (gb, block) in refs_by_genus.chunks(genus_block).enumerate() {
        let g0 = gb * genus_block;
        let counts = &mut counts[..block.len() * n_kmers];
        counts
            .par_chunks_mut(n_kmers)
            .zip(block.par_iter())
            .for_each_init(
                || vec![0u32; n_kmers],
                |seen, (row, members)| {
                    row.fill(C::default());
                    for &i in members {
                        distinct_kmers(refs[i], k, i as u32 + 1, seen, |km| row[km].incr());
                    }
                },
            );

        // Written in blocks of k-mers so the strided reads of `counts` stay
        // local.
        let counts = &*counts;
        lgk.par_chunks_mut(ngenus * BLOCK)
            .zip(n_with.par_chunks_mut(BLOCK))
            .enumerate()
            .for_each(|(b, (out, total))| {
                let lo = b * BLOCK;
                for g in 0..block.len() {
                    let row = &counts[g * n_kmers + lo..g * n_kmers + lo + total.len()];
                    for (j, &n) in row.iter().enumerate() {
                        out[j * ngenus + g0 + g] = n.value();
                        total[j] += n.value() as u32;
                    }
                }
            });
    }

    // log((count + prior) / (genus size + 1)), in place. prior[km] is
    // (references containing km + 0.5) / (1 + nref); the integer count equals
    // R's f32 sum over genera, which is exact below 2^24, as is each count.
    let denom: Vec<f32> = refs_by_genus.iter().map(|m| m.len() as f32 + 1.0).collect();
    lgk.par_chunks_mut(ngenus)
        .zip(n_with.par_iter())
        .for_each(|(row, &n)| {
            let prior = (n as f32 + 0.5) / (1.0 + nref as f32);
            for (x, &d) in row.iter_mut().zip(&denom) {
                *x = ((*x + prior) / d).ln();
            }
        });
    Ok(lgk)
}

/// Bytes of the `log P(kmer | genus)` table for `ngenus` distinct taxonomy
/// strings: 256 KB per string at k = 8, as in R (#424).
pub fn log_table_bytes(ngenus: usize) -> usize {
    table_bytes(ngenus, 1 << (2 * TAX_K))
}

fn table_bytes(ngenus: usize, n_kmers: usize) -> usize {
    ngenus
        .saturating_mul(n_kmers)
        .saturating_mul(size_of::<f32>())
}

/// A zeroed `Vec` of `n` elements, or `None` if it cannot be allocated, so a
/// reference too large for memory gets an error instead of an abort. The
/// fallible reservation is only a probe: `vec!` then gets lazily zeroed pages,
/// where filling the probe would zero the 1.34 GB SILVA table serially (+6%).
fn try_zeroed<T: Copy + Default>(n: usize) -> Option<Vec<T>> {
    Vec::<T>::new().try_reserve_exact(n).ok()?;
    Some(vec![T::default(); n])
}

fn model_alloc_error(ngenus: usize, bytes: usize) -> String {
    format!(
        "Could not allocate the k-mer model: {ngenus} distinct taxonomy strings need \
         {:.1} GB. End the reference headers at genus and \
         assign species with assign-species, or use a smaller reference.",
        bytes as f64 / 1e9
    )
}

/// Models above this get a warning before they are allocated: under
/// overcommit a memory-limited job is killed on first touch, not refused, so
/// the warning may be the only message (#424).
const LARGE_MODEL_BYTES: usize = 8_000_000_000;

fn warn_if_large(ngenus: usize, bytes: usize) {
    if bytes > LARGE_MODEL_BYTES {
        eprintln!(
            "dada2-rs: warning: {ngenus} distinct taxonomy strings need a {:.1} GB k-mer \
             model; ending headers at genus (species from assign-species) shrinks it.",
            bytes as f64 / 1e9
        );
    }
}

/// Bytes of a sparse model with `nnz` entries: a u32 genus and an f32 each.
fn sparse_bytes(nnz: usize) -> usize {
    nnz * (size_of::<u32>() + size_of::<f32>())
}

/// Call `f` once for each distinct valid k-mer of `seq`. `seen[km] == stamp`
/// marks km as already reported; `stamp` must differ between calls that share
/// `seen`.
fn distinct_kmers(seq: &[u8], k: usize, stamp: u32, seen: &mut [u32], mut f: impl FnMut(usize)) {
    for w in 0..seq.len().saturating_sub(k - 1) {
        if let Some(km) = tax_kmer(&seq[w..], k)
            && seen[km] != stamp
        {
            seen[km] = stamp;
            f(km);
        }
    }
}

/// Classify a single query sequence (and optionally its reverse complement).
///
/// Returns `None` if the sequence is shorter than `MIN_SEQ_LEN`.
/// Otherwise returns `(best_genus, karray)` where `karray` is the sorted
/// k-mer index array of the winning orientation (forward or RC).
fn classify_seq(
    seq: &[u8],
    rc: Option<&[u8]>,
    k: usize,
    ngenus: usize,
    model: &Model,
    logp: &mut [f32],
    rng: &mut SmallRng,
) -> Option<(usize, Vec<usize>)> {
    if seq.len() < MIN_SEQ_LEN {
        return None;
    }

    let karray = tax_karray(seq, k);
    let (mut best_g, mut best_logp) = get_best_genus(&karray, ngenus, model, logp, rng);
    let mut best_karray = karray;

    if let Some(rc_seq) = rc {
        let karray_rc = tax_karray(rc_seq, k);
        let (g_rc, logp_rc) = get_best_genus(&karray_rc, ngenus, model, logp, rng);
        if logp_rc > best_logp {
            best_g = g_rc;
            best_logp = logp_rc;
            best_karray = karray_rc;
        }
        let _ = best_logp; // suppress unused warning after RC path
    }

    Some((best_g, best_karray))
}

// ---------------------------------------------------------------------------
// RNG construction
// ---------------------------------------------------------------------------

/// Build a per-sequence `SmallRng`.
///
/// The stream is derived from the sequence, so a sequence's result depends only
/// on the sequence, the reference and the seed -- not on its position in the
/// input, how many others were submitted, or how Rayon scheduled them.
///
/// Keying on the position instead (`seed ^ index`) was reproducible only for a
/// fixed input in a fixed order: shuffling 3994 queries moved 7.6% of the
/// assignments (issue #187). That is the same symptom as R DADA2's
/// `assignTaxonomy` (benjjneb/dada2#1115), from a different cause -- theirs is
/// one C-side stream advancing across sequences.
///
/// There is no unseeded mode. Sampling from entropy would only make a run
/// unreproducible; a caller who wants to measure the bootstrap's sensitivity
/// varies the seed instead, which gives the same spread and can be repeated.
#[inline]
fn make_rng(seed: u64, seq: &[u8]) -> SmallRng {
    SmallRng::seed_from_u64(seed ^ md5_seed(seq))
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Assign taxonomy to each query sequence using a naive Bayes k-mer classifier.
///
/// # Parameters
/// - `seqs`: query sequences in ASCII (A/C/G/T).
/// - `rcs`: reverse complements of each query; supply `&[]` if `try_rc` is false.
///   When `try_rc` is true this slice must have the same length as `seqs`.
/// - `refs`: reference sequences in ASCII.
/// - `ref_to_genus`: 0-indexed genus for each reference (same length as `refs`).
/// - `genus_tax`: flat row-major matrix of shape `[ngenus][nlevel]` mapping each
///   genus to its taxon IDs at each level.  Used only for bootstrap agreement
///   counting; pass `&[]` with `nlevel = 0` to skip.
/// - `nlevel`: number of taxonomic levels (columns of `genus_tax`).
/// - `try_rc`: if true, also classify each sequence's reverse complement and
///   keep whichever orientation scores higher.
/// - `seed`: RNG seed. Each sequence's stream is derived from the sequence
///   itself, so output is identical regardless of input order, input set, or
///   Rayon thread scheduling.
/// - `verbose`: print progress to stderr.
///
/// Equivalent to C++ `C_assign_taxonomy2`.
pub fn assign_taxonomy(
    seqs: &[&[u8]],
    rcs: &[&[u8]],
    ref_db: &TaxonomyRef<'_>,
    opts: TaxonomyOptions,
) -> Result<TaxonomyResult, String> {
    let TaxonomyRef {
        refs,
        ref_to_genus,
        genus_tax,
        nlevel,
    } = *ref_db;
    let TaxonomyOptions {
        try_rc,
        seed,
        verbose,
        layout,
    } = opts;
    // ---- Validate ----
    let nseq = seqs.len();
    if nseq == 0 {
        return Err("No sequences provided to classify.".into());
    }
    let nref = refs.len();
    if nref != ref_to_genus.len() {
        return Err(format!(
            "Length mismatch: {} references but {} ref_to_genus entries.",
            nref,
            ref_to_genus.len()
        ));
    }
    let ngenus = genus_tax.len().checked_div(nlevel).unwrap_or(0);
    if nlevel > 0 && genus_tax.len() != ngenus * nlevel {
        return Err(format!(
            "genus_tax length {} is not divisible by nlevel {}.",
            genus_tax.len(),
            nlevel
        ));
    }
    if try_rc && rcs.len() != nseq {
        return Err(format!(
            "try_rc=true but rcs has {} entries (expected {}).",
            rcs.len(),
            nseq
        ));
    }
    for (i, &g) in ref_to_genus.iter().enumerate() {
        if g >= ngenus && ngenus > 0 {
            return Err(format!(
                "ref_to_genus[{i}] = {g} is out of range (ngenus = {ngenus})."
            ));
        }
    }

    let k = TAX_K;
    let model = if layout.sparse_for(ngenus) {
        let mut refs_by_genus: Vec<Vec<usize>> = vec![Vec::new(); ngenus];
        for (i, &g) in ref_to_genus.iter().enumerate() {
            refs_by_genus[g].push(i);
        }
        Model::Sparse(build_sparse(refs, &refs_by_genus, k)?)
    } else {
        warn_if_large(ngenus, log_table_bytes(ngenus));
        Model::Dense(build_log_table(refs, ref_to_genus, ngenus, k)?)
    };
    if verbose {
        match &model {
            Model::Dense(lgk) => eprintln!(
                "[assign-taxonomy] k-mer model: dense, {:.2} GB",
                (lgk.len() * size_of::<f32>()) as f64 / 1e9
            ),
            Model::Sparse(m) => eprintln!(
                "[assign-taxonomy] k-mer model: sparse, {} entries, {:.2} GB",
                m.genus.len(),
                sparse_bytes(m.genus.len()) as f64 / 1e9
            ),
        }
    }

    if verbose {
        eprintln!("Finished processing reference fasta.");
    }

    // ---- Classify each query sequence in parallel ----
    // Each element: Option<(best_genus, karray)>.
    // Each sequence gets its own RNG, derived from the sequence itself.
    let classified: Vec<Option<(usize, Vec<usize>)>> = (0..nseq)
        .into_par_iter()
        .map_init(
            || vec![0.0f32; ngenus],
            |logp, j| {
                let mut rng = make_rng(seed, seqs[j]);
                let rc = if try_rc { Some(rcs[j]) } else { None };
                classify_seq(seqs[j], rc, k, ngenus, &model, logp, &mut rng)
            },
        )
        .collect();

    // ---- Bootstrap in parallel ----
    // Use a different RNG stream from classification by XOR-ing with a constant.
    let boot_results: Vec<(Vec<u32>, Vec<Option<usize>>)> = (0..nseq)
        .into_par_iter()
        .map_init(
            || vec![0.0f32; ngenus],
            |logp, j| {
                let mut rng = make_rng(seed ^ 0xdead_beef_cafe_0000, seqs[j]);
                let mut boot_counts = vec![0u32; nlevel];
                let mut boot_taxa: Vec<Option<usize>> = vec![None; NBOOT];

                if let Some((best_g, ref karray)) = classified[j] {
                    let arraylen = karray.len();
                    let sample_size = arraylen / 8;

                    for b in boot_taxa.iter_mut().take(NBOOT) {
                        // Sample sample_size k-mers uniformly at random from karray.
                        let bootarray: Vec<usize> = (0..sample_size)
                            .map(|_| {
                                let u: f64 = Standard.sample(&mut rng);
                                let idx = (arraylen as f64 * u) as usize;
                                karray[idx.min(arraylen - 1)]
                            })
                            .collect();

                        let (boot_g, _) =
                            get_best_genus(&bootarray, ngenus, &model, logp, &mut rng);
                        *b = Some(boot_g);

                        // Count levels where boot_g and best_g agree, stopping at first mismatch.
                        if nlevel > 0 {
                            for l in 0..nlevel {
                                let bg = genus_tax[boot_g * nlevel + l];
                                let mg = genus_tax[best_g * nlevel + l];
                                if bg == mg {
                                    boot_counts[l] += 1;
                                } else {
                                    break;
                                }
                            }
                        }
                    }
                }
                (boot_counts, boot_taxa)
            },
        )
        .collect();

    // ---- Assemble result ----
    let assignments: Vec<Option<usize>> =
        classified.iter().map(|c| c.as_ref().map(|x| x.0)).collect();
    let boot_counts: Vec<Vec<u32>> = boot_results.iter().map(|(bc, _)| bc.clone()).collect();
    let boot_taxa: Vec<Vec<Option<usize>>> = boot_results.into_iter().map(|(_, bt)| bt).collect();

    Ok(TaxonomyResult {
        assignments,
        boot_counts,
        boot_taxa,
    })
}

// ---------------------------------------------------------------------------
// assignSpecies — exact-match species assignment
// ---------------------------------------------------------------------------

/// Reference database for [`assign_taxonomy`].
#[derive(Clone, Copy)]
pub struct TaxonomyRef<'a> {
    pub refs: &'a [&'a [u8]],
    pub ref_to_genus: &'a [usize],
    pub genus_tax: &'a [usize],
    pub nlevel: usize,
}

/// Runtime options for [`assign_taxonomy`].
#[derive(Clone, Copy)]
pub struct TaxonomyOptions {
    pub try_rc: bool,
    pub seed: u64,
    pub verbose: bool,
    pub layout: ModelLayout,
}

/// Which k-mer model [`assign_taxonomy`] builds (#427).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModelLayout {
    /// Sparse when the dense table would exceed [`SPARSE_ABOVE_BYTES`].
    Auto,
    Dense,
    Sparse,
}

/// Dense table size above which [`ModelLayout::Auto`] builds the sparse model.
/// Job 46106: sparse was 0.3 s (+8%) slower on SILVA toGenus (1.34 GB dense),
/// 36% faster on toSpecies (5.2 GB) and faster on every larger reference.
/// Below it, the dense table keeps R's f32 sums bit for bit.
pub const SPARSE_ABOVE_BYTES: usize = 2_000_000_000;

impl ModelLayout {
    fn sparse_for(self, ngenus: usize) -> bool {
        match self {
            ModelLayout::Auto => log_table_bytes(ngenus) > SPARSE_ABOVE_BYTES,
            ModelLayout::Dense => false,
            ModelLayout::Sparse => true,
        }
    }
}

/// Reference database for [`assign_species`].
#[derive(Clone, Copy)]
pub struct SpeciesRef<'a> {
    pub ref_seqs: &'a [&'a [u8]],
    pub ref_genus: &'a [&'a str],
    pub ref_species: &'a [&'a str],
}

/// Runtime options for [`assign_species`].
#[derive(Clone, Copy)]
pub struct SpeciesOptions {
    pub max_species: usize,
    pub try_rc: bool,
    pub verbose: bool,
}

/// Per-query result from [`assign_species`].
pub struct SpeciesHit {
    /// Unambiguous genus (after Escherichia/Shigella merging); `None` if
    /// the query matched references with conflicting genera or had no hit.
    pub genus: Option<String>,
    /// Species assignment; `None` if no hit, or if the number of distinct
    /// matching species exceeds `max_species`.
    pub species: Option<String>,
    /// Whether any reference contains the query.
    pub matched: bool,
}

fn rc_seq(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' | b'U' | b'u' => b'A',
            b'G' | b'g' => b'C',
            b'C' | b'c' => b'G',
            _ => b'N',
        })
        .collect()
}

fn escsh(s: &str) -> &str {
    if s.contains("Escherichia") || s.contains("Shigella") {
        "Escherichia/Shigella"
    } else {
        s
    }
}

/// Assign species to each query by exact sequence matching.
///
/// Reference FASTA is expected in the format `>SeqID genus species`; callers
/// pre-parse genus and species strings and pass them as parallel slices.
///
/// `max_species`:
/// - `1` — unambiguous only (R's default `allowMultiple=FALSE`)
/// - `0` — unlimited (R's `allowMultiple=TRUE`)
/// - `N > 1` — up to N distinct species joined with `"/"`
///
/// Equivalent to R's `assignSpecies`.
/// For each query, the set of reference indices whose sequence *contains* it.
///
/// Mirrors R's `vcountPDict(PDict(seqs), sread(refs)) > 0`. `PDict` requires
/// equal-width patterns, so R batches queries by length; the same grouping is
/// what makes a rolling hash usable here.
///
/// Rabin-Karp per length class: hash each `len`-wide window of a reference once
/// and look it up, rather than searching each (query, reference) pair
/// separately -- 352k references and 517 Mbases make the pairwise form
/// hopeless. Hash collisions are resolved by comparing the bytes, so the
/// result is exact.
///
/// `n_fwd` is the number of forward queries; patterns at or above it are
/// reverse complements and fold back onto `pattern_index - n_fwd`.
fn find_containing_refs(
    patterns: &[&[u8]],
    ref_seqs: &[&[u8]],
    n_fwd: usize,
) -> Vec<BTreeSet<usize>> {
    const BASE: u64 = 0x100_0000_01b3; // FNV prime, arbitrary but odd

    // Length class -> (hash -> pattern indices), plus the class's leading
    // coefficient for the rolling update.
    let mut by_len: HashMap<usize, HashMap<u64, Vec<usize>>> = HashMap::new();
    for (pi, p) in patterns.iter().enumerate() {
        if p.is_empty() {
            continue;
        }
        let h = p.iter().fold(0u64, |acc, &b| {
            acc.wrapping_mul(BASE).wrapping_add(b as u64)
        });
        by_len
            .entry(p.len())
            .or_default()
            .entry(h)
            .or_default()
            .push(pi);
    }
    /// One query-length class: the width, `BASE^(width-1)` for the rolling
    /// update, and that width's hash → pattern-index table.
    type LenClass<'a> = (usize, u64, &'a HashMap<u64, Vec<usize>>);

    let classes: Vec<LenClass<'_>> = by_len
        .iter()
        .map(|(&len, map)| {
            // BASE^(len-1), the weight of the byte leaving the window.
            let high = (0..len.saturating_sub(1)).fold(1u64, |acc, _| acc.wrapping_mul(BASE));
            (len, high, map)
        })
        .collect();

    ref_seqs
        .par_iter()
        .enumerate()
        .fold(
            || vec![BTreeSet::new(); n_fwd],
            |mut acc, (ri, &r)| {
                for &(len, high, map) in &classes {
                    if r.len() < len {
                        continue;
                    }
                    let mut h = r[..len]
                        .iter()
                        .fold(0u64, |a, &b| a.wrapping_mul(BASE).wrapping_add(b as u64));
                    let mut start = 0usize;
                    loop {
                        if let Some(cands) = map.get(&h) {
                            for &pi in cands {
                                if patterns[pi] == &r[start..start + len] {
                                    acc[if pi >= n_fwd { pi - n_fwd } else { pi }].insert(ri);
                                }
                            }
                        }
                        if start + len >= r.len() {
                            break;
                        }
                        h = h
                            .wrapping_sub((r[start] as u64).wrapping_mul(high))
                            .wrapping_mul(BASE)
                            .wrapping_add(r[start + len] as u64);
                        start += 1;
                    }
                }
                acc
            },
        )
        .reduce(
            || vec![BTreeSet::new(); n_fwd],
            |mut a, b| {
                for (dst, src) in a.iter_mut().zip(b) {
                    dst.extend(src);
                }
                a
            },
        )
}

pub fn assign_species(
    seqs: &[&[u8]],
    ref_db: &SpeciesRef<'_>,
    opts: SpeciesOptions,
) -> Vec<SpeciesHit> {
    let SpeciesRef {
        ref_seqs,
        ref_genus,
        ref_species,
    } = *ref_db;
    let SpeciesOptions {
        max_species,
        try_rc,
        verbose,
    } = opts;
    assert_eq!(ref_seqs.len(), ref_genus.len());
    assert_eq!(ref_seqs.len(), ref_species.len());

    // A query matches a reference when it occurs *within* it, not when the two
    // are equal: R's `vcountPDict(PDict(seqs), sread(refs)) > 0` (taxonomy.R).
    // The distinction is the whole feature -- species references are full-length
    // 16S and queries are sub-region amplicons, so equality never holds (#200).
    let mut patterns: Vec<&[u8]> = seqs.to_vec();
    let rcs: Vec<Vec<u8>> = if try_rc {
        seqs.iter().map(|q| rc_seq(q)).collect()
    } else {
        Vec::new()
    };
    // Query i's reverse complement is pattern `seqs.len() + i`. R reverse-
    // complements the *reference* instead; searching for RC(query) in the
    // reference is the same predicate.
    patterns.extend(rcs.iter().map(|v| v.as_slice()));

    let hits_per_query = find_containing_refs(&patterns, ref_seqs, seqs.len());

    let mut results = Vec::with_capacity(seqs.len());
    let mut n_assigned = 0usize;

    for (qi, &query) in seqs.iter().enumerate() {
        let _ = query;
        let hit_indices: Vec<usize> = hits_per_query[qi].iter().copied().collect();

        if hit_indices.is_empty() {
            results.push(SpeciesHit {
                genus: None,
                species: None,
                matched: false,
            });
            continue;
        }

        // Genus: unique values after E/Shigella merging; unambiguous only.
        let mut genera: Vec<&str> = hit_indices.iter().map(|&i| escsh(ref_genus[i])).collect();
        genera.sort_unstable();
        genera.dedup();
        let genus = if genera.len() == 1 {
            Some(genera[0].to_string())
        } else {
            None
        };

        // Species: unique values; accept if count ≤ max_species (0 = unlimited).
        let mut spp: Vec<&str> = hit_indices.iter().map(|&i| ref_species[i]).collect();
        spp.sort_unstable();
        spp.dedup();
        let species = if max_species == 0 || spp.len() <= max_species {
            Some(spp.join("/"))
        } else {
            None
        };

        if species.is_some() {
            n_assigned += 1;
        }
        results.push(SpeciesHit {
            genus,
            species,
            matched: true,
        });
    }

    if verbose {
        eprintln!(
            "{} out of {} were assigned to the species level.",
            n_assigned,
            seqs.len()
        );
    }

    results
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::RngCore;

    /// Queries, references, reference→genus, genus→taxon-IDs.
    type Fixture = (Vec<Vec<u8>>, Vec<Vec<u8>>, Vec<usize>, Vec<usize>);

    /// Build a reference set of `ngenus` genera, each with several near-identical
    /// members, plus queries that sit between two genera so the bootstrap has
    /// something to disagree about. Without that ambiguity the test could not
    /// fail even with a broken RNG key.
    fn fixture() -> Fixture {
        let base: Vec<u8> = (0..400u32)
            .map(|i| b"ACGT"[((i * 7 + i / 3) % 4) as usize])
            .collect();
        let mut refs = Vec::new();
        let mut ref_to_genus = Vec::new();
        for g in 0..4usize {
            for m in 0..3usize {
                let mut r = base.clone();
                for p in 0..40usize {
                    let idx = (g * 97 + m * 13 + p * 9) % r.len();
                    r[idx] = b"ACGT"[(g + p + m) % 4];
                }
                refs.push(r);
                ref_to_genus.push(g);
            }
        }
        // Queries: blends of genus 0 and genus 1 members, so the bootstrap
        // draw decides between them.
        let mut queries = Vec::new();
        for q in 0..12usize {
            let mut s = refs[0].clone();
            for p in 0..(20 + q) {
                let idx = (q * 31 + p * 17) % s.len();
                s[idx] = refs[3][idx];
            }
            queries.push(s);
        }
        let genus_tax: Vec<usize> = (0..4usize).flat_map(|g| [g / 2, g]).collect();
        (queries, refs, ref_to_genus, genus_tax)
    }

    /// The table as R's `C_assign_taxonomy2` builds it: a presence vector per
    /// reference, then a scan of every k-mer slot.
    fn naive_log_table(
        refs: &[&[u8]],
        ref_to_genus: &[usize],
        ngenus: usize,
        k: usize,
    ) -> Vec<f32> {
        let n_kmers = 1usize << (2 * k);
        let mut genus_count = vec![1.0f32; ngenus];
        for &g in ref_to_genus {
            genus_count[g] += 1.0;
        }
        let mut prior = vec![0.0f32; n_kmers];
        let mut lgk = vec![0.0f32; ngenus * n_kmers];
        let mut kv = vec![0u8; n_kmers];
        for (i, seq) in refs.iter().enumerate() {
            kv.fill(0);
            for w in 0..seq.len().saturating_sub(k - 1) {
                if let Some(km) = tax_kmer(&seq[w..], k) {
                    kv[km] = 1;
                }
            }
            let g = ref_to_genus[i];
            for km in 0..n_kmers {
                if kv[km] != 0 {
                    lgk[g * n_kmers + km] += 1.0;
                    prior[km] += 1.0;
                }
            }
        }
        for p in prior.iter_mut() {
            *p = (*p + 0.5) / (1.0 + refs.len() as f32);
        }
        for g in 0..ngenus {
            for km in 0..n_kmers {
                let v = &mut lgk[g * n_kmers + km];
                *v = ((*v + prior[km]) / genus_count[g]).ln();
            }
        }
        lgk
    }

    /// The deduplicating, parallel build must give R's table bit for bit (#396).
    /// Repeated k-mers within a reference and an N are what the dedup and the
    /// validity check have to get right.
    #[test]
    fn log_table_matches_full_scan() {
        let (_, mut refs, ref_to_genus, _) = fixture();
        let head = refs[0][..60].to_vec();
        refs[0].extend_from_slice(&head);
        refs[1][30] = b'N';
        let refs: Vec<&[u8]> = refs.iter().map(|r| r.as_slice()).collect();
        let ngenus = 4;
        let n_kmers = 1usize << (2 * TAX_K);
        let naive = naive_log_table(&refs, &ref_to_genus, ngenus, TAX_K);
        // The classifier's table is the naive one transposed to k-mer-major.
        let want: Vec<f32> = (0..n_kmers * ngenus)
            .map(|i| naive[(i % ngenus) * n_kmers + i / ngenus])
            .collect();

        let mut refs_by_genus = vec![Vec::new(); ngenus];
        for (i, &g) in ref_to_genus.iter().enumerate() {
            refs_by_genus[g].push(i);
        }
        // A block of 3 genera splits the 4 into two blocks, the last partial.
        let tables = [
            (
                "u16",
                build_log_table(&refs, &ref_to_genus, ngenus, TAX_K).unwrap(),
            ),
            (
                "u32",
                log_table_from_counts::<u32>(&refs, &refs_by_genus, TAX_K, GENUS_BLOCK).unwrap(),
            ),
            (
                "u16, blocks of 3",
                log_table_from_counts::<u16>(&refs, &refs_by_genus, TAX_K, 3).unwrap(),
            ),
        ];
        for (name, got) in tables {
            assert_eq!(got.len(), want.len());
            let diff = got
                .iter()
                .zip(&want)
                .filter(|(a, b)| a.to_bits() != b.to_bits())
                .count();
            assert_eq!(diff, 0, "{name}: {diff} cells differ");
        }
    }

    /// R's `get_best_genus`: genus by genus with an early exit, on the
    /// genus-major table.
    fn naive_best_genus(
        karray: &[usize],
        n_kmers: usize,
        ngenus: usize,
        lgk: &[f32],
        rng: &mut SmallRng,
    ) -> (usize, f32) {
        let (mut max_g, mut max_logp, mut nmax) = (0usize, f32::NEG_INFINITY, 0u32);
        for g in 0..ngenus {
            let mut logp = 0.0f32;
            let mut exited = false;
            for &km in karray {
                logp += lgk[g * n_kmers + km];
                if logp < max_logp {
                    exited = true;
                    break;
                }
            }
            if exited {
                continue;
            }
            if max_logp > 0.0 || logp > max_logp {
                (max_logp, max_g, nmax) = (logp, g, 1);
            } else if logp == max_logp {
                nmax += 1;
                let u: f64 = Standard.sample(rng);
                if u < 1.0 / nmax as f64 {
                    max_g = g;
                }
            }
        }
        (max_g, max_logp)
    }

    /// A table too large to allocate is an error naming the taxon count, not
    /// an abort (#424). k = 31 makes the request overflow.
    #[test]
    fn oversized_table_is_an_error() {
        let refs_by_genus = vec![Vec::new(); 3];
        let err = log_table_from_counts::<u16>(&[], &refs_by_genus, 31, GENUS_BLOCK).unwrap_err();
        assert!(err.contains("3 distinct taxonomy strings"), "{err}");
        assert_eq!(log_table_bytes(70_000), 70_000 * 262_144);
    }

    /// The k-mer-major kernel must pick the same genus with the same random
    /// draws as R's early-exit loop (#396). Genera 4–7 duplicate genera 0–3,
    /// so their rows are equal and every best genus is tied: without ties the
    /// draws would never be exercised.
    #[test]
    fn best_genus_matches_early_exit() {
        let (queries, mut refs, mut ref_to_genus, _) = fixture();
        for i in 0..refs.len() {
            refs.push(refs[i].clone());
            ref_to_genus.push(ref_to_genus[i] + 4);
        }
        let ngenus = 8;
        let n_kmers = 1usize << (2 * TAX_K);
        let refs: Vec<&[u8]> = refs.iter().map(|r| r.as_slice()).collect();
        let naive = naive_log_table(&refs, &ref_to_genus, ngenus, TAX_K);
        let lgk = Model::Dense(build_log_table(&refs, &ref_to_genus, ngenus, TAX_K).unwrap());
        let mut logp = vec![0.0f32; ngenus];

        let mut ties = 0;
        for (qi, q) in queries.iter().enumerate() {
            let karray = tax_karray(q, TAX_K);
            let mut pick = SmallRng::seed_from_u64(qi as u64);
            for _ in 0..50 {
                let sub: Vec<usize> = (0..karray.len() / 8)
                    .map(|_| karray[(pick.next_u64() as usize) % karray.len()])
                    .collect();
                let mut r1 = SmallRng::seed_from_u64(7 + qi as u64);
                let mut r2 = r1.clone();
                let mut unused = r1.clone();
                let want = naive_best_genus(&sub, n_kmers, ngenus, &naive, &mut r1);
                let got = get_best_genus(&sub, ngenus, &lgk, &mut logp, &mut r2);
                assert_eq!(got.0, want.0);
                assert_eq!(got.1.to_bits(), want.1.to_bits());
                // Same number of draws: the generators end in the same state.
                let next = r1.next_u64();
                assert_eq!(next, r2.next_u64());
                ties += usize::from(next != unused.next_u64());
            }
        }
        assert!(ties > 0, "fixture produced no ties; the test cannot fail");
    }

    /// The sparse model must score every genus as the dense table does, up to
    /// summation order, and keep exact ties exact (#427): genera 4-7 duplicate
    /// 0-3, so their scores must be bit-equal.
    #[test]
    fn sparse_scores_match_dense() {
        let (queries, mut refs, mut ref_to_genus, _) = fixture();
        for i in 0..refs.len() {
            refs.push(refs[i].clone());
            ref_to_genus.push(ref_to_genus[i] + 4);
        }
        let ngenus = 8;
        let refs: Vec<&[u8]> = refs.iter().map(|r| r.as_slice()).collect();
        let mut refs_by_genus = vec![Vec::new(); ngenus];
        for (i, &g) in ref_to_genus.iter().enumerate() {
            refs_by_genus[g].push(i);
        }
        let dense = Model::Dense(build_log_table(&refs, &ref_to_genus, ngenus, TAX_K).unwrap());
        let sparse = Model::Sparse(build_sparse(&refs, &refs_by_genus, TAX_K).unwrap());
        let (mut a, mut b) = (vec![0.0f32; ngenus], vec![0.0f32; ngenus]);
        for q in &queries {
            let karray = tax_karray(q, TAX_K);
            dense.score(&karray, ngenus, &mut a);
            sparse.score(&karray, ngenus, &mut b);
            // Against the dense table's own values summed in f64, sparse must
            // be within 1e-4 (it measured ~1e-5; dense's f32 sum ~4e-4).
            let Model::Dense(lgk) = &dense else {
                unreachable!()
            };
            for g in 0..ngenus {
                let exact: f64 = karray.iter().map(|&km| lgk[km * ngenus + g] as f64).sum();
                assert!(
                    (b[g] as f64 - exact).abs() < 1e-4,
                    "genus {g}: {} vs {exact}",
                    b[g]
                );
                assert!(
                    (a[g] as f64 - exact).abs() < 1e-2,
                    "genus {g}: dense {}",
                    a[g]
                );
            }
            for g in 0..4 {
                assert_eq!(b[g].to_bits(), b[g + 4].to_bits());
            }
        }
    }

    fn classify(
        order: &[usize],
        queries: &[Vec<u8>],
        refs: &[Vec<u8>],
        r2g: &[usize],
        gt: &[usize],
    ) -> Vec<(Vec<u8>, Vec<Option<usize>>)> {
        classify_with(ModelLayout::Auto, order, queries, refs, r2g, gt)
    }

    fn classify_with(
        layout: ModelLayout,
        order: &[usize],
        queries: &[Vec<u8>],
        refs: &[Vec<u8>],
        r2g: &[usize],
        gt: &[usize],
    ) -> Vec<(Vec<u8>, Vec<Option<usize>>)> {
        let seqs: Vec<&[u8]> = order.iter().map(|&i| queries[i].as_slice()).collect();
        let refv: Vec<&[u8]> = refs.iter().map(|r| r.as_slice()).collect();
        let res = assign_taxonomy(
            &seqs,
            &[],
            &TaxonomyRef {
                refs: &refv,
                ref_to_genus: r2g,
                genus_tax: gt,
                nlevel: 2,
            },
            TaxonomyOptions {
                try_rc: false,
                seed: 42,
                verbose: false,
                layout,
            },
        )
        .expect("classification failed");
        order
            .iter()
            .enumerate()
            .map(|(pos, &i)| (queries[i].clone(), res.boot_taxa[pos].clone()))
            .collect()
    }

    /// Every bootstrap replicate picks the same genus with either model (#427):
    /// the fixture's scores are far from near-ties, so rounding cannot differ.
    #[test]
    fn sparse_and_dense_assign_alike() {
        let (queries, refs, r2g, gt) = fixture();
        let order: Vec<usize> = (0..queries.len()).collect();
        let dense = classify_with(ModelLayout::Dense, &order, &queries, &refs, &r2g, &gt);
        let sparse = classify_with(ModelLayout::Sparse, &order, &queries, &refs, &r2g, &gt);
        assert_eq!(dense, sparse);
    }

    /// `Auto` switches to sparse only above [`SPARSE_ABOVE_BYTES`] of dense table.
    #[test]
    fn auto_layout_threshold() {
        let per_string = log_table_bytes(1);
        let below = SPARSE_ABOVE_BYTES / per_string;
        assert!(!ModelLayout::Auto.sparse_for(below));
        assert!(ModelLayout::Auto.sparse_for(below + 1));
        assert!(!ModelLayout::Auto.sparse_for(5_129)); // SILVA 138.2 toGenus
        assert!(ModelLayout::Auto.sparse_for(19_743)); // GTDB rs232-2 cut at genus
    }

    /// A query matches a reference it is *contained in*, not only one it equals
    /// (issue #200; R does `vcountPDict(...) > 0`).
    ///
    /// The flanks are what make this able to fail: with whole-sequence equality
    /// the query is never found, which is what shipped. Species references are
    /// full-length 16S and queries are sub-region amplicons, so containment is
    /// the ordinary case and equality is the degenerate one.
    #[test]
    fn species_match_is_containment_not_equality() {
        let query: Vec<u8> = b"ACGTACGTACGTTTGGCCAA".to_vec();
        let mut reference = b"TTTTTTGGGG".to_vec();
        reference.extend_from_slice(&query);
        reference.extend_from_slice(b"CCCCAAAATT");
        assert!(
            reference.len() > query.len(),
            "flanks must make this a proper substring"
        );

        let refs: Vec<&[u8]> = vec![reference.as_slice()];
        let hits = assign_species(
            &[query.as_slice()],
            &SpeciesRef {
                ref_seqs: &refs,
                ref_genus: &["Blautia"],
                ref_species: &["coccoides"],
            },
            SpeciesOptions {
                max_species: 1,
                try_rc: false,
                verbose: false,
            },
        );
        assert_eq!(hits[0].genus.as_deref(), Some("Blautia"));
        assert_eq!(hits[0].species.as_deref(), Some("coccoides"));
    }

    /// Equality is just containment with empty flanks, and must keep working.
    #[test]
    fn species_match_still_accepts_an_exact_reference() {
        let query: Vec<u8> = b"ACGTACGTACGTTTGGCCAA".to_vec();
        let refs: Vec<&[u8]> = vec![query.as_slice()];
        let hits = assign_species(
            &[query.as_slice()],
            &SpeciesRef {
                ref_seqs: &refs,
                ref_genus: &["Blautia"],
                ref_species: &["coccoides"],
            },
            SpeciesOptions {
                max_species: 1,
                try_rc: false,
                verbose: false,
            },
        );
        assert_eq!(hits[0].species.as_deref(), Some("coccoides"));
    }

    /// `--try-rc` has to use the same predicate: R reverse-complements the
    /// reference, we reverse-complement the query, and containment makes those
    /// the same test.
    #[test]
    fn species_try_rc_also_matches_by_containment() {
        let query: Vec<u8> = b"ACGTACGTACGTTTGGCCAA".to_vec();
        let rc = rc_seq(&query);
        let mut reference = b"TTTTTTGGGG".to_vec();
        reference.extend_from_slice(&rc);
        reference.extend_from_slice(b"CCCCAAAATT");

        let refs: Vec<&[u8]> = vec![reference.as_slice()];
        let opts = |try_rc| SpeciesOptions {
            max_species: 1,
            try_rc,
            verbose: false,
        };
        let sref = SpeciesRef {
            ref_seqs: &refs,
            ref_genus: &["Blautia"],
            ref_species: &["coccoides"],
        };
        assert_eq!(
            assign_species(&[query.as_slice()], &sref, opts(false))[0].species,
            None,
            "forward-only must not find the reverse-complemented reference"
        );
        assert_eq!(
            assign_species(&[query.as_slice()], &sref, opts(true))[0]
                .species
                .as_deref(),
            Some("coccoides")
        );
    }

    /// A seeded run must give each sequence the same answer no matter where it
    /// sits in the input (issue #187; the R analogue is benjjneb/dada2#1115).
    ///
    /// Compares `boot_taxa` rather than the final call: a changed RNG stream
    /// always perturbs the per-replicate draws, while a final assignment only
    /// moves when a replicate crosses the confidence threshold. Asserting on the
    /// final call would make this test far less able to fail.
    #[test]
    fn seeded_assignment_is_independent_of_input_order() {
        let (queries, refs, r2g, gt) = fixture();
        let n = queries.len();
        let forward: Vec<usize> = (0..n).collect();
        let reversed: Vec<usize> = (0..n).rev().collect();
        let rotated: Vec<usize> = (0..n).map(|i| (i + 5) % n).collect();

        let a = classify(&forward, &queries, &refs, &r2g, &gt);
        for order in [reversed, rotated] {
            let b = classify(&order, &queries, &refs, &r2g, &gt);
            for (seq, boots) in &b {
                let (_, expect) = a.iter().find(|(s, _)| s == seq).expect("sequence missing");
                assert_eq!(
                    boots, expect,
                    "bootstrap draws changed when the input order changed; \
                     the per-sequence RNG is keyed on position, not on the sequence"
                );
            }
        }
    }

    /// The stream must also not depend on which *other* sequences were submitted.
    #[test]
    fn seeded_assignment_is_independent_of_the_input_set() {
        let (queries, refs, r2g, gt) = fixture();
        let all: Vec<usize> = (0..queries.len()).collect();
        let subset: Vec<usize> = vec![7, 2, 9];

        let a = classify(&all, &queries, &refs, &r2g, &gt);
        let b = classify(&subset, &queries, &refs, &r2g, &gt);
        for (seq, boots) in &b {
            let (_, expect) = a.iter().find(|(s, _)| s == seq).expect("sequence missing");
            assert_eq!(
                boots, expect,
                "bootstrap draws depend on the rest of the input set"
            );
        }
    }
}
