//! Cluster operations: compare, shuffle, bud.
//!
//! Ports `cluster.cpp`, excluding R/Rcpp and RcppParallel wrappers.
//! Parallel comparisons use Rayon in place of RcppParallel.

use std::sync::OnceLock;

use rayon::prelude::*;

use crate::containers::{B, Bi, BirthType, Comparison};
use crate::nwalign::{
    AlignBuffers, AlignParams, ScreenBackend, SubOrDefer, al2subs, align_vectorized_with_buf,
    sub_new_or_defer, sub_new_with_buf, sub_new_with_screen, vectorized_scores,
};
use crate::nwalign_batch::{BatchBuffers, align_vectorized_batch_subs};
use crate::progress::ProgressRecord;
use crate::pval::compute_lambda;
use crate::rec_print;

/// Default chunk size for the parallel raw-compare loop.
pub const PAR_GRAIN_DEFAULT: usize = 32;

/// Maximum chunk size for the parallel raw-compare loop in `b_compare_parallel`
/// (passed to rayon's `with_max_len`). Default [`PAR_GRAIN_DEFAULT`].
/// Overridable for tuning via `DADA2RS_PAR_GRAIN` (must be > 0; invalid values
/// fall back to the default). Read once per process and cached. Undocumented in
/// `--help`: this is a tuning knob, not user-facing config.
///
/// The old `DADA2_RS_PAR_GRAIN` spelling is still honoured but warns — it was
/// the lone `DADA2_RS_` name among the gates, so anyone setting it from memory
/// got silence and the default grain (#145). See [`crate::gates`].
pub fn par_max_len() -> usize {
    static VALUE: OnceLock<usize> = OnceLock::new();
    *VALUE.get_or_init(|| {
        std::env::var("DADA2RS_PAR_GRAIN")
            .or_else(|_| std::env::var("DADA2_RS_PAR_GRAIN"))
            .ok()
            .and_then(|s| s.parse::<usize>().ok())
            .filter(|&n| n > 0)
            .unwrap_or(PAR_GRAIN_DEFAULT)
    })
}

/// Verify, every reconcile, that `compmax`/`emax` equal what a full rescan
/// would produce (#136).
///
/// Always on under `debug_assertions`; opt-in in release via
/// `DADA2RS_RECONCILE_VERIFY=1`. The release path exists because **the test
/// fixtures cannot reach the cases that matter**: exact cross-cluster ties in
/// `lambda × reads` never occur on them, and neither does an incumbent whose
/// fall changes the argmax — so mutations to the tie-break clause and to the
/// necessity marking both pass every fixture-based test, including this
/// invariant. Only production-scale data (thousands of clusters, millions of
/// candidate lists) exercises them, and a debug build is far too slow to run
/// there.
///
/// It is O(nraw x candidates) per reconcile — precisely the work being avoided
/// — so it is for validation runs, never timing runs.
pub fn reconcile_verify_gate() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| {
        cfg!(debug_assertions) || std::env::var_os("DADA2RS_RECONCILE_VERIFY").is_some()
    })
}

/// Only the A1 hit-count check of [`reconcile_verify_gate`] (#358): one comp
/// walk per reconcile rather than a full rescan, so it can run on NovaSeq.
/// `DADA2RS_RECONCILE_VERIFY_A1=1`.
pub fn reconcile_verify_a1_gate() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_RECONCILE_VERIFY_A1").is_some())
}

/// Force the shuffle's reconcile to fully rescan every affected raw's candidate
/// list, disabling the #136 incremental update.
///
/// Same purpose as [`shuffle_no_prune`]: both arms of an A/B from one binary.
pub fn reconcile_full_gate() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_RECONCILE_FULL").is_some())
}

/// Queue every raw whose incumbent fell for a rescan, as before #358, instead
/// of settling the ones the carried runner-up bound proves unchanged.
///
/// Output is identical either way; the gate exists for both arms of an A/B
/// from one binary.
pub fn reconcile_no_bound_gate() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_RECONCILE_NO_BOUND").is_some())
}

/// Walk fallen clusters in the reconcile's pass A2 again, as before #358.
///
/// The walk is a provable no-op (see pass A2), so output is identical either
/// way; the gate exists for both arms of an A/B from one binary.
/// Walk fallen clusters' comp vecs in the reconcile's pass A1 again, instead
/// of their members and the stranded centres (#358). Output is identical
/// either way; this exists for A/B arms.
pub fn a1_walk_comps_gate() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("DADA2RS_A1_WALK_COMPS").is_some())
}

pub fn a2_walk_fallen_gate() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_A2_WALK_FALLEN").is_some())
}

/// Run `b_compare_parallel`'s full path (an nraw-long result vector, stored
/// serially) instead of the #355 chunked map that returns only what the store
/// can use. The reference for the equivalence test, and both arms of an A/B
/// from one binary; output is identical either way.
pub fn dense_store_gate() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_DENSE_STORE").is_some())
}

/// Carry `compmax`/`emax`/`reads_used` across bud rounds instead of rebuilding
/// the whole map from scratch on every `b_shuffle_converge` call (#87 / #139).
///
/// The build scan is 92-98% of the shuffle's scanned comparisons and 47-50% of
/// its wall time, yet a bud changes only two clusters' reads and appends one new
/// comp vector. #87 measured carrying the map as a win on 16S and a +10.5%
/// *regression* on ITS2, and was closed on that. #136 then replaced the
/// first-reconcile full rescan with an incremental update, which is exactly the
/// work the carry relocates — re-projecting under the new cost model turned all
/// four benchmark datasets into wins (see `docs/findings/shuffle-build-scan.md`).
///
/// **On by default.** `DADA2RS_SHUFFLE_NO_CARRY=1` restores the per-bud rebuild,
/// so both arms still come from one binary — and the env var names the *old*
/// behaviour, matching [`shuffle_no_prune`] and [`reconcile_full`].
///
/// Measured on four datasets, ten arms, ~1,900 byte-identical output files:
/// soil 16S -28.8 to -32.0% of `run_dada`, MiSeq -23.5 to -27.5%, ITS2 -8.1 to
/// -13.7%, PacBio -7.0%. One known cost, on soil 16S only, is tracked in #142.
pub fn shuffle_carry() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_SHUFFLE_NO_CARRY").is_none())
}

/// Disable the #132 dirty-cluster pruning in the shuffle's move pass, forcing
/// the full scan.
///
/// Exists so both arms of an A/B run from **one binary**: the pruned and
/// unpruned paths must produce byte-identical partitions, and building two
/// binaries to check that has twice produced a run where the intended arm was
/// not actually the one measured. `DADA2RS_SHUFFLE_NO_PRUNE=1` selects the old
/// behaviour. Read once per process; undocumented in `--help` (a diagnostic,
/// not user-facing config).
/// Positive-sense view of [`shuffle_no_prune`] for the gate report
/// ([`crate::gates::report`]), which states what the run *is doing* rather than
/// which negation was set.
pub fn shuffle_prune() -> bool {
    !shuffle_no_prune()
}

fn shuffle_no_prune() -> bool {
    static VALUE: OnceLock<bool> = OnceLock::new();
    *VALUE.get_or_init(|| std::env::var_os("DADA2RS_SHUFFLE_NO_PRUNE").is_some())
}

// ---------------------------------------------------------------------------
// b_compare  (serial)
// ---------------------------------------------------------------------------

/// Align every Raw to the center of cluster `i`, compute lambda under `err_mat`,
/// and store comparisons that could attract a Raw to this cluster.
///
/// Serial version. Equivalent to C++ `b_compare`.
pub fn b_compare(
    b: &mut B,
    i: usize,
    err_mat: &[f64],
    ncol: usize,
    params: &AlignParams,
    greedy: bool,
    rec: &mut ProgressRecord,
) {
    let center_idx = b.clusters[i]
        .center
        .expect("b_compare: cluster has no center");
    let center_reads = b.raws[center_idx].reads;

    rec_print!(rec, "C{i}LU:");

    let mut buf = AlignBuffers::new();
    for index in 0..b.raws.len() {
        let skip = greedy && (b.raws[index].reads > center_reads || b.raws[index].lock);

        let sub = if skip {
            None
        } else {
            let s = sub_new_with_buf(&b.raws[center_idx], &b.raws[index], params, &mut buf);
            b.nalign += 1;
            if s.is_none() {
                b.nshroud += 1;
            }
            s
        };

        let lambda = compute_lambda(&b.raws[index], sub.as_ref(), err_mat, ncol, b.use_quals);
        let (lambda, indel_hamming) = match (&b.indel_model, &sub) {
            (Some(m), Some(s)) => {
                let raw = &b.raws[index];
                let qual = raw.qual.as_deref().filter(|_| b.use_quals);
                let (f, h) = m.score(&b.raws[center_idx].seq, &raw.seq, qual, s, err_mat, ncol);
                (lambda * f, h)
            }
            _ => (lambda, 0),
        };

        if index == center_idx {
            b.clusters[i].self_ = lambda;
        }

        let total_reads = b.reads as f64;
        if lambda * total_reads > b.e_minmax[index] {
            let new_e = lambda * center_reads as f64;
            if new_e > b.e_minmax[index] {
                b.e_minmax[index] = new_e;
            }
            let update_raw = i == 0 || index == center_idx;
            let comp = Comparison {
                i: i as u32,
                index: index as u32,
                lambda,
                hamming: sub.as_ref().map_or(0, |s| s.nsubs() as u32) + indel_hamming,
            };
            b.clusters[i].comp.push(comp.clone());
            if update_raw {
                b.raws[index].comp = comp;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// b_compare_parallel
// ---------------------------------------------------------------------------

/// Per-comparison cost, in nanoseconds, split into the two halves that matter
/// for #127. `screen` is the k-mer prefilter, paid on every comparison;
/// `align` is the DP alignment and its post-processing, paid only by pairs the
/// screen lets through. `total - screen - align` is `compute_lambda` plus
/// per-item overhead.
#[derive(Clone, Copy, Default)]
pub(crate) struct CompCost {
    pub(crate) total: u64,
    pub(crate) screen: u64,
    pub(crate) dp: u64,
    pub(crate) post: u64,
    /// Portion of `dp` in the vectorized kernels' traceback.
    pub(crate) traceback: u64,
}

/// Wall time per pass of `b_compare_parallel` under `--batch-align`, and how
/// the deferred pairs were aligned. Three or four clock reads per call, so it
/// is collected at every measurement level (#337).
#[derive(Clone, Copy, Debug, Default)]
pub struct BatchTiming {
    /// The per-raw map: screen, non-deferred alignments, lambda.
    pub screen_pass: std::time::Duration,
    /// Collecting, sorting and grouping the deferred pairs by length.
    pub prep: std::time::Duration,
    /// The batched alignment map, lambda included.
    pub align_pass: std::time::Duration,
    /// Pairs deferred to the batch pass.
    pub deferred: u64,
    /// Batches run through the batched kernel (up to 16 pairs each).
    pub batches: u64,
    /// Deferred pairs in groups too small to batch, aligned one by one.
    pub single: u64,
}

impl BatchTiming {
    pub fn add(&mut self, o: &BatchTiming) {
        self.screen_pass += o.screen_pass;
        self.prep += o.prep;
        self.align_pass += o.align_pass;
        self.deferred += o.deferred;
        self.batches += o.batches;
        self.single += o.single;
    }
}

/// Timing breakdown returned by [`b_compare_parallel`].
///
/// `busy / (map × nthreads)` is the map's parallel efficiency — if well below
/// 1, threads idle inside the parallel region (tail load-imbalance); near 1
/// with low OS-level utilization points to memory-bandwidth stalls instead.
/// Returned (not global-accumulated) so it stays correct under nested
/// per-sample parallelism.
#[derive(Clone, Copy, Default)]
pub struct CompareTiming {
    /// Parallel-pass wall time.
    pub map: std::time::Duration,
    /// Post-processing store-loop wall time (serial).
    pub serial: std::time::Duration,
    /// Serial reduction over the map's results: the summed per-item costs and
    /// the screened/aligned denominators (#143).
    ///
    /// Every one of these is a verbose-only diagnostic, but the passes
    /// themselves run unconditionally and are O(nraw) per bud round, so they
    /// are paid by production runs too. This timer is what tells us whether
    /// that matters.
    pub agg: std::time::Duration,
    /// Freeing the map's result vector (serial), separated from the store loop
    /// so the store's own cost is not inflated by nraw deallocation (#143).
    pub free: std::time::Duration,
    /// Everything in `b_compare_parallel` before the parallel map begins.
    pub setup: std::time::Duration,
    /// Comparisons the store loop actually retained (pushed onto the cluster's
    /// comp vector). The store loop's per-item cost splits into a scan paid by
    /// all `nraw` and a push paid only by these (#143).
    pub stored: u64,
    /// Summed per-item compute time across all worker threads.
    pub busy: std::time::Duration,
    /// Portion of `busy` in the k-mer screen (zero unless `measure`).
    ///
    /// The screen runs on 100% of comparisons while the aligner runs only on
    /// the 12-25% that pass it, so this ratio decides where `b_compare`'s cost
    /// actually lives — and therefore whether the lever is a better index or a
    /// better aligner (#127).
    pub screen: std::time::Duration,
    /// Portion of `busy` in the DP alignment kernel proper.
    pub dp: std::time::Duration,
    /// Portion of `busy` in `al2subs` + quality mapping, i.e. the
    /// post-alignment work paid only by pairs the screen passed.
    pub post: std::time::Duration,
    /// Portion of `dp` in the vectorized kernels' traceback.
    pub traceback: std::time::Duration,
    /// Per-pass wall split, present under `--batch-align`.
    pub batch: Option<BatchTiming>,
    /// Comparisons that reached the k-mer screen (i.e. were not greedy-skipped).
    pub screened: u64,
    /// Comparisons that passed the screen and were aligned.
    pub aligned: u64,
}

thread_local! {
    /// Per-worker scratch for `align_deferred`, kept for the whole run.
    /// `map_init` builds a fresh value per rayon job instead (~120 per cluster
    /// at 6 threads, ~260 at 10, growing with threads), and each one zero-fills
    /// a 0.15-1.6 MB pointer matrix: on a 48-thread MiSeq pool that churn left
    /// the map at 63% parallel efficiency (#337).
    static BATCH_SCRATCH: std::cell::RefCell<(BatchBuffers, AlignBuffers)> =
        std::cell::RefCell::new((BatchBuffers::new(), AlignBuffers::new()));
}

/// One `b_compare_parallel` result: `(lambda, hamming, greedy-skipped, cost)`.
type CompItem = (f64, u32, bool, CompCost);

/// `hamming` marker for a comparison left to [`align_deferred`].
const DEFERRED: u32 = u32::MAX - 1;

/// Pairs per batch under `--batch-align`; 16 was fastest on all three platforms
/// (batched-NW prototype, branch `proto/batched-nw`).
const BATCH_LANES: usize = 16;

/// Same-length groups smaller than this go through the single-pair kernel
/// rather than a mostly-padded batch.
const MIN_BATCH: usize = 8;
/// `defer_len` entry for a raw the screen pass did not defer.
pub(crate) const NOT_DEFERRED: u32 = u32::MAX;
// The deferred-pair scan and sort ("prep") run serially. In parallel each step
// adds a join point, and a thread waiting at a join runs other queued work. On
// the 48-thread MiSeq runs (#337), parallel prep cost ~7 ms per `learn-errors`
// call (samples run concurrently; 2,500 raws on average) and ~2.6 ms per
// `dada-pooled` call (272k raws): serial prep took `learn-errors` from 13.8 to
// 9.6 s and `dada-pooled` from 75.3 to 70.5 s. PacBio agreed. Only NovaSeq
// `dada-pooled` (2.3M raws) preferred parallel, by 7 s of a 2,000 s run, which
// did not justify a size threshold.

/// The output slice as a raw pointer, for the batch pass's in-place writes.
/// Sound because each deferred index occurs exactly once in `pending`, so no
/// two chunks touch the same element, and nothing else accesses the slice
/// while the pass runs.
struct OutPtr<T>(*mut T);
// SAFETY: see the type's doc; the pointee is only written at disjoint indices.
unsafe impl<T: Send> Send for OutPtr<T> {}
unsafe impl<T: Send> Sync for OutPtr<T> {}

/// `(raw length, raw index)` for every raw the screen pass deferred, from the
/// per-raw `defer_len` it wrote ([`NOT_DEFERRED`] for the rest).
pub(crate) fn deferred_pairs(defer_len: &[u32]) -> Vec<(u32, u32)> {
    defer_len
        .iter()
        .enumerate()
        .filter_map(|(index, &len)| (len != NOT_DEFERRED).then_some((len, index as u32)))
        .collect()
}

impl CompCost {
    pub(crate) fn add(mut self, o: CompCost) -> CompCost {
        self.total += o.total;
        self.screen += o.screen;
        self.dp += o.dp;
        self.post += o.post;
        self.traceback += o.traceback;
        self
    }

    /// A [`CompareTiming`] carrying these summed worker times as `busy` and
    /// its screen/DP split, every other field zero.
    pub(crate) fn timing(self) -> CompareTiming {
        let d = std::time::Duration::from_nanos;
        CompareTiming {
            busy: d(self.total),
            screen: d(self.screen),
            dp: d(self.dp),
            post: d(self.post),
            traceback: d(self.traceback),
            ..CompareTiming::default()
        }
    }
}

/// Align the comparisons a screen pass deferred, in batches of raws that share
/// a length, and hand each one's `Sub` to `finish` with its slot in `out`.
/// `b_compare_parallel` writes `(lambda, hamming)` there and `unoise_compare`
/// its UNOISE distances (#345). The `Sub` carries no qualities (`q0`/`q1` are
/// empty): no compare-time consumer reads them, since λ takes them from the
/// raw (#342).
/// `pending` holds `(raw length, slot)` for each deferred comparison, as
/// collected by the screen pass (#337: rescanning `comps` for them and sorting
/// through `raws` cost ~10 s of a 48-thread MiSeq map). A slot indexes `out`;
/// it is the raw's index when `slot_raw` is `None` (`out` is nraw long), and
/// `slot_raw[slot]` is the raw otherwise (#355: `out` holds only the deferred
/// comparisons). Results are
/// byte-identical to the per-pair path (`nwalign_batch` tests). Under
/// `measure`, returns the summed worker time split as the per-pair path splits
/// it (`dp` = kernel incl. traceback; `post` = `al2subs` for pairs aligned one
/// at a time, and nothing for batched pairs, whose traceback builds the `Sub`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn align_deferred<T: Send>(
    out: &mut [T],
    mut pending: Vec<(u32, u32)>,
    raws: &[crate::containers::Raw],
    slot_raw: Option<&[u32]>,
    center_idx: usize,
    params: &AlignParams,
    measure: bool,
    bt: &mut BatchTiming,
    finish: impl Fn(&crate::containers::Raw, &crate::containers::Sub, &mut T) + Sync,
) -> CompCost {
    assert_eq!(
        out.len(),
        slot_raw.map_or(raws.len(), <[u32]>::len),
        "align_deferred: one slot per raw, or per entry of `slot_raw`"
    );
    // The raw a slot of `out` belongs to.
    let raw_of = |slot: u32| slot_raw.map_or(slot as usize, |m| m[slot as usize] as usize);
    let t_prep = std::time::Instant::now();
    bt.deferred = pending.len() as u64;
    if pending.is_empty() {
        bt.prep = t_prep.elapsed();
        return CompCost::default();
    }
    pending.sort_unstable();
    let idx: Vec<u32> = pending.iter().map(|&(_, i)| i).collect();
    let mut chunks: Vec<&[u32]> = Vec::new();
    let mut start = 0;
    for k in 1..=pending.len() {
        if k == pending.len() || pending[k].0 != pending[start].0 {
            chunks.extend(idx[start..k].chunks(BATCH_LANES));
            start = k;
        }
    }
    for c in &chunks {
        if c.len() >= MIN_BATCH {
            bt.batches += 1;
        } else {
            bt.single += c.len() as u64;
        }
    }
    bt.prep = t_prep.elapsed();
    let t_align = std::time::Instant::now();

    let scores = vectorized_scores(params);
    let center = &raws[center_idx];
    let elapsed = |t: Option<std::time::Instant>| t.map_or(0, |t| t.elapsed().as_nanos() as u64);
    let out = OutPtr(out.as_mut_ptr());
    let out = &out;
    let total = chunks
        .par_iter()
        .map(|chunk| {
            BATCH_SCRATCH.with(|cell| {
                let mut scratch = cell.borrow_mut();
                let (bb, sb) = &mut *scratch;
                bb.measure = measure;
                sb.measure = measure;
                let t0 = measure.then(std::time::Instant::now);
                let mut cost = CompCost::default();
                let finish_al = |idx: u32, al0: &[u8], al1: &[u8], cost: &mut CompCost| {
                    let raw = &raws[raw_of(idx)];
                    let t_post = measure.then(std::time::Instant::now);
                    let sub = al2subs(al0, al1);
                    cost.post += elapsed(t_post);
                    // SAFETY: `idx` is a distinct deferred index below
                    // `out.len()` (see `OutPtr`).
                    finish(raw, &sub, unsafe { &mut *out.0.add(idx as usize) });
                };
                if chunk.len() >= MIN_BATCH {
                    let lanes: [(&[u8], &[u8]); BATCH_LANES] = std::array::from_fn(|k| {
                        let idx = chunk[if k < chunk.len() { k } else { 0 }];
                        (center.seq.as_slice(), raws[raw_of(idx)].seq.as_slice())
                    });
                    // The traceback builds each lane's `Sub` directly (#342):
                    // no aligned strings, and no second pass to read them.
                    let t_dp = measure.then(std::time::Instant::now);
                    align_vectorized_batch_subs::<BATCH_LANES>(&lanes, &scores, bb);
                    cost.dp += elapsed(t_dp);
                    cost.traceback += if measure { bb.last_traceback_nanos } else { 0 };
                    for (&idx, sub) in chunk.iter().zip(&bb.subs) {
                        // SAFETY: as in `finish_al` above.
                        finish(&raws[raw_of(idx)], sub, unsafe {
                            &mut *out.0.add(idx as usize)
                        });
                    }
                } else {
                    for &idx in chunk.iter() {
                        let t_dp = measure.then(std::time::Instant::now);
                        align_vectorized_with_buf(&center.seq, &raws[raw_of(idx)].seq, &scores, sb);
                        cost.dp += elapsed(t_dp);
                        cost.traceback += if measure { sb.last_traceback_nanos } else { 0 };
                        finish_al(idx, &sb.al0, &sb.al1, &mut cost);
                    }
                }
                cost.total = elapsed(t0);
                cost
            })
        })
        .reduce(CompCost::default, CompCost::add);
    bt.align_pass = t_align.elapsed();
    total
}

/// Time the two per-pair screen paths on a sample of raws, for the index probe.
///
/// Returns `(merge_join_ns_per_pair, array_read_ns_per_pair)`. The difference is
/// exactly what the index buys inside the parallel map: both paths then feed the
/// same distance and the same alignment decision, so everything downstream of the
/// shared count cancels.
///
/// The sample strides the raw array rather than taking a prefix, because raws are
/// abundance-sorted and a prefix would be the dense, high-abundance head whose
/// sketches are not representative. The array path is timed over repeated passes:
/// a single indexed read is well under a nanosecond and would otherwise be lost
/// in timer granularity.
fn time_screen_paths(
    center: &crate::minimizers::MinimizerSketch,
    raws: &[crate::containers::Raw],
    counts: &[u32],
    center_idx: usize,
    nraw: usize,
) -> (f64, f64) {
    const SAMPLE: usize = 512;
    const ARRAY_PASSES: usize = 64;
    let stride = (nraw / SAMPLE).max(1);
    let idxs: Vec<usize> = (0..nraw)
        .step_by(stride)
        .filter(|&i| i != center_idx && raws[i].minimizers.is_some())
        .take(SAMPLE)
        .collect();
    if idxs.is_empty() {
        return (0.0, 0.0);
    }
    let t = std::time::Instant::now();
    let mut acc: u64 = 0;
    for &i in &idxs {
        let s = raws[i].minimizers.as_ref().expect("filtered above");
        acc += crate::minimizers::shared_count(center, s) as u64;
    }
    let merge_ns = t.elapsed().as_nanos() as f64 / idxs.len() as f64;
    let t = std::time::Instant::now();
    for _ in 0..ARRAY_PASSES {
        for &i in &idxs {
            acc += counts[i] as u64;
        }
    }
    let array_ns = t.elapsed().as_nanos() as f64 / (idxs.len() * ARRAY_PASSES) as f64;
    std::hint::black_box(acc);
    (merge_ns, array_ns)
}

/// Parallel version of `b_compare` using Rayon.
/// Equivalent to C++ `b_compare_parallel`.
///
/// Under `measure` the returned [`CompareTiming`] also carries the screen/align
/// split; the extra timer pair is verbose-only because it is not free relative
/// to a sub-microsecond k-mer screen.
pub fn b_compare_parallel(
    b: &mut B,
    i: usize,
    err_mat: &[f64],
    ncol: usize,
    params: &AlignParams,
    greedy: bool,
    measure: bool,
) -> CompareTiming {
    let t_setup = std::time::Instant::now();
    let center_idx = b.clusters[i]
        .center
        .expect("b_compare_parallel: cluster has no center");
    let center_reads = b.raws[center_idx].reads;
    let nraw = b.raws.len();
    let use_quals = b.use_quals;
    let indel_model = b.indel_model.clone();
    // Minimizer index (exact): one scatter over the center's posting lists
    // yields every raw's shared-minimizer count, so the per-pair merge-join in
    // the map below becomes an array read. Charged to setup, which is where its
    // whole cost lives — the map then pays O(1) per comparison instead of
    // O(sketch).
    //
    // The count buffer lives on `B` and is reused across clusters: allocating
    // and zeroing it per cluster was ~11 GB of serial memset on a pooled ITS2
    // run and 23.7% of this phase.
    let mut counts = std::mem::take(&mut b.screen_shared);
    // Under audit the map must run BOTH screens per pair, so the precomputed
    // value would suppress the very comparison being audited.
    let index_eligible = matches!(params.screen_backend, ScreenBackend::Minimizer)
        && params.use_kmers
        && !params.screen_audit
        && b.minimizer_index.is_some();
    // The first eligible cluster is PROBED: scatter it (the result is exact and
    // is used), then time both per-pair paths over a sample and decide for the
    // rest of the pool. Both costs accrue per cluster, so one cluster settles it
    // — see `minimizers::decide_from_probe`.
    // NOT on the initial compare. `run_dada` runs cluster 0 with
    // `kdist_cutoff = 1.0` so every raw accumulates a comparison, which makes it
    // the one cluster where the greedy-skip fraction is 100% — the least
    // representative possible sample of the very quantity the saving depends on.
    // Probing there chose the index on pooled PacBio and lost 31%.
    let probing =
        index_eligible && b.minimizer_index_decision.is_none() && params.kdist_cutoff < 1.0;
    let scatter = index_eligible && b.minimizer_index_decision.is_none_or(|d| d.use_index);
    let mut have_shared = false;
    let mut probe_pending: Option<(crate::minimizers::ProbeTimings, usize, usize)> = None;
    if scatter {
        let index = b.minimizer_index.as_ref().expect("index_eligible");
        if let Some(q) = b.raws[center_idx].minimizers.as_ref() {
            let t = std::time::Instant::now();
            index.shared_counts(q, &mut counts);
            let scatter_ns = t.elapsed().as_nanos() as f64;
            have_shared = true;
            if probing {
                let (merge_ns, array_ns) = time_screen_paths(q, &b.raws, &counts, center_idx, nraw);
                // Held until after the map: the saving is per COMPARISON, and how
                // many of this cluster's raws actually reach the screen is only
                // known once the map has run (`screened`).
                probe_pending = Some((
                    crate::minimizers::ProbeTimings {
                        scatter_ns,
                        merge_ns,
                        array_ns,
                    },
                    index.n_postings(),
                    index.n_keys(),
                ));
            }
        }
    }
    let shared: Option<&[u32]> = if have_shared { Some(&counts) } else { None };
    let center_sketch = b.raws[center_idx].minimizers.as_ref();
    let setup_dur = t_setup.elapsed();
    let t_map = std::time::Instant::now();

    // Read-only parallel pass over raws.
    //
    // Each result carries:
    //   lambda  — error-model probability
    //   hamming — substitution count (u32::MAX = kmer-shrouded / no alignment)
    //   skipped — true when greedy mode skipped this raw entirely
    let raws = b.raws.as_slice();
    // Load balancing: raws are abundance-sorted so per-task cost is skewed
    // (high-abundance raws trigger full alignment; low-abundance get kmer-
    // screened or greedy-skipped). Limiting the maximum task size gives
    // rayon's work-stealing more splits to rebalance across workers, at a
    // small fixed per-task overhead. `map_init` caches AlignBuffers per
    // worker, so buffer reuse still holds across many small tasks.
    //
    // 32 was chosen empirically: ~7% faster than the default on an 8-core
    // box with F3D0 (nraw≈2000); larger thread counts on skewed workloads
    // benefit more. Smaller values (16, 8) were not meaningfully better at
    // 8 threads, but may help at higher thread counts — override via the
    // `DADA2_RS_PAR_GRAIN` env var to tune for your workload.
    // Per-item compute time (4th tuple field, nanos) is summed after collect to
    // get total worker-busy time without cross-thread atomic contention.
    // `--batch-align`: pairs bound for the vectorized kernel are left DEFERRED
    // here and aligned in same-length batches by `align_deferred` below, which
    // attributes their DP, traceback and al2subs time the same way.
    let batch = params.batch_align && !params.screen_audit;
    // The per-raw comparison, shared by both iteration schemes below.
    let compare_one = |buf: &mut AlignBuffers, index: usize| -> CompItem {
        // Per-item timing only under `measure` (verbose) — keeps the hot
        // alignment loop allocation/Instant-free in production runs.
        let t0 = measure.then(std::time::Instant::now);
        let raw = &raws[index];
        let (lambda, hamming, skipped) = if greedy && (raw.reads > center_reads || raw.lock) {
            let lambda = compute_lambda(raw, None, err_mat, ncol, use_quals);
            (lambda, u32::MAX, true)
        } else {
            let screen_d = shared.map(|sh| {
                crate::minimizers::screen_dist(sh[index], center_sketch, raw.minimizers.as_ref())
            });
            let routed = if batch {
                sub_new_or_defer(&raws[center_idx], raw, params, buf, screen_d)
            } else {
                SubOrDefer::Done(sub_new_with_screen(
                    &raws[center_idx],
                    raw,
                    params,
                    buf,
                    screen_d,
                ))
            };
            match routed {
                SubOrDefer::Defer => (0.0, DEFERRED, false),
                SubOrDefer::Done(sub) => {
                    let mut lambda = compute_lambda(raw, sub.as_ref(), err_mat, ncol, use_quals);
                    let mut hamming = sub.as_ref().map_or(u32::MAX, |s| s.nsubs() as u32);
                    if let (Some(m), Some(s)) = (indel_model.as_deref(), sub.as_ref()) {
                        let qual = raw.qual.as_deref().filter(|_| use_quals);
                        let (f, h) =
                            m.score(&raws[center_idx].seq, &raw.seq, qual, s, err_mat, ncol);
                        lambda *= f;
                        hamming += h;
                    }
                    (lambda, hamming, false)
                }
            }
        };
        // A greedy skip runs neither half, so leave both at zero rather
        // than reading the buffer's stale values from the previous item.
        let (screen, dp, post, traceback) = if skipped || !measure {
            (0, 0, 0, 0)
        } else {
            (
                buf.last_screen_nanos,
                buf.last_dp_nanos,
                buf.last_post_nanos,
                buf.last_traceback_nanos,
            )
        };
        let nanos = t0.map_or(0, |t| t.elapsed().as_nanos() as u64);
        (
            lambda,
            hamming,
            skipped,
            CompCost {
                total: nanos,
                screen,
                dp,
                post,
                traceback,
            },
        )
    };
    let make_buf = || {
        if measure {
            AlignBuffers::measuring()
        } else {
            AlignBuffers::new()
        }
    };
    // λ and hamming of a batched (deferred) comparison, written into its slot.
    let center = &raws[center_idx];
    let indel_ref = indel_model.as_deref();
    let finish = |raw: &crate::containers::Raw, sub: &crate::containers::Sub, c: &mut CompItem| {
        let mut lambda = compute_lambda(raw, Some(sub), err_mat, ncol, use_quals);
        let mut hamming = sub.nsubs() as u32;
        if let Some(m) = indel_ref {
            let qual = raw.qual.as_deref().filter(|_| use_quals);
            let (f, h) = m.score(&center.seq, &raw.seq, qual, sub, err_mat, ncol);
            lambda *= f;
            hamming += h;
        }
        c.0 = lambda;
        c.1 = hamming;
    };
    let total_reads = b.reads as f64;
    // Store a comparison, as R does, when it can raise the raw's `e_minmax`.
    let mut stored = 0u64;
    let mut store = |b: &mut B, index: usize, lambda: f64, hamming: u32| {
        if index == center_idx {
            b.clusters[i].self_ = lambda;
        }
        if lambda * total_reads > b.e_minmax[index] {
            let new_e = lambda * center_reads as f64;
            if new_e > b.e_minmax[index] {
                b.e_minmax[index] = new_e;
            }
            let update_raw = i == 0 || index == center_idx;
            let comp = Comparison {
                i: i as u32,
                index: index as u32,
                lambda,
                hamming: if hamming == u32::MAX { 0 } else { hamming },
            };
            b.clusters[i].comp.push(comp.clone());
            stored += 1;
            if update_raw {
                b.raws[index].comp = comp;
            }
        }
    };
    let mut batch_timing: Option<BatchTiming> = None;
    let mut batch_cost = CompCost::default();
    let map_dur;
    let serial_dur;
    // Denominators for the ns/comp figures: the screen runs on every
    // non-greedy-skipped comparison, the aligner only on those it passes.
    let (cost, screened, aligned);

    let free_dur = if dense_store_gate() {
        // The full path, as before #355, kept as the reference for the
        // equivalence test and for A/Bs: an nraw-long result vector written by
        // the map and walked serially by the store.
        //
        // Gathering deferred pairs inside the pass with a `fold` and a per-job
        // `Vec` made it 2.7x slower at 48 threads (22 -> 60 s on the MiSeq
        // pool, #337), so the batch path also writes one `u32` per raw, the
        // length of each deferred raw, and the scan reads only that.
        let mut comps: Vec<CompItem> = Vec::new();
        let mut defer_len: Vec<u32> = Vec::new();
        if batch {
            (0..nraw)
                .into_par_iter()
                .with_max_len(par_max_len())
                .map_init(make_buf, |buf, index| {
                    let item = compare_one(buf, index);
                    let len = if item.1 == DEFERRED {
                        raws[index].seq.len() as u32
                    } else {
                        NOT_DEFERRED
                    };
                    (item, len)
                })
                .unzip_into_vecs(&mut comps, &mut defer_len);
        } else {
            comps = (0..nraw)
                .into_par_iter()
                .with_max_len(par_max_len())
                .map_init(make_buf, |buf, index| compare_one(buf, index))
                .collect();
        }
        let screen_pass = t_map.elapsed();
        let pending = deferred_pairs(&defer_len);
        drop(defer_len);
        if batch {
            let mut bt = BatchTiming {
                screen_pass,
                ..BatchTiming::default()
            };
            // The deferred-pair scan counts as prep.
            let scan = t_map.elapsed() - screen_pass;
            batch_cost = align_deferred(
                &mut comps, pending, raws, None, center_idx, params, measure, &mut bt, finish,
            );
            bt.prep += scan;
            batch_timing = Some(bt);
        }
        map_dur = t_map.elapsed();

        // Serial post-processing: reduce the map's per-item costs and store
        // comparisons in ONE pass over the result vector (#143). This used to
        // be seven passes; at 48 B per element on a 59 MB vector each one
        // missed cache, 337 s or 31% of `run_dada` on soil 16S.
        let t_serial = std::time::Instant::now();
        let mut c = CompCost::default();
        let (mut sc, mut al) = (0u64, 0u64);
        for (index, &(lambda, hamming, skipped, item)) in comps.iter().enumerate() {
            c = c.add(item);
            if !skipped {
                sc += 1;
                al += (hamming != u32::MAX) as u64;
            }
            store(b, index, lambda, hamming);
        }
        serial_dur = t_serial.elapsed();
        (cost, screened, aligned) = (c, sc, al);
        // Freeing the nraw-long result vector is charged separately so the
        // store loop's ns/raw is not inflated by deallocation (#143).
        let t_free = std::time::Instant::now();
        drop(comps);
        t_free.elapsed()
    } else {
        // #355: the map returns only what the store can use. `e_minmax` starts
        // at -999 and only rises, and the first compare stores every raw, so
        // from then on a comparison with λ = 0 (shrouded, greedy-skipped or
        // underflowed) is never stored: on a NovaSeq pool that is ~98% of
        // raws. Raws are walked in fixed chunks; each returns its counts, its
        // cost, the comparisons worth storing (λ > 0, and the centre, whose λ
        // is `self_`) and its deferred raws, so nothing nraw-long is written,
        // scanned or freed per call. The indexed collect keeps chunk order,
        // so concatenating gives index order without a merge tree, and the
        // map stays one join, as cheap nested (`learn-errors`) as not.
        // Until `e_minmax` is seeded every comparison is kept.
        //
        // Chunks are up to 256 raws, but at least four per thread, down to
        // the map's grain (`par_max_len`): a fixed 256 left a small per-sample
        // pool with fewer chunks than threads (PacBio `learn-errors` +8%,
        // job 33755).
        let threads = rayon::current_num_threads().max(1);
        let chunk_len = (nraw / (threads * 4)).min(256).max(par_max_len());
        #[derive(Default)]
        struct Chunk {
            kept: Vec<(u32, f64, u32)>,
            deferred: Vec<u32>,
            screened: u64,
            aligned: u64,
            cost: CompCost,
        }
        let keep_all = !b.e_minmax_seeded;
        let chunks: Vec<Chunk> = (0..nraw.div_ceil(chunk_len))
            .into_par_iter()
            .with_max_len(1)
            .map_init(make_buf, |buf, c| {
                let mut ch = Chunk::default();
                for index in c * chunk_len..((c + 1) * chunk_len).min(nraw) {
                    let (lambda, hamming, skipped, item) = compare_one(buf, index);
                    ch.cost = ch.cost.add(item);
                    if !skipped {
                        ch.screened += 1;
                        ch.aligned += (hamming != u32::MAX) as u64;
                    }
                    if hamming == DEFERRED {
                        ch.deferred.push(index as u32);
                    } else if keep_all || lambda > 0.0 || index == center_idx {
                        ch.kept.push((index as u32, lambda, hamming));
                    }
                }
                ch
            })
            .collect();
        let screen_pass = t_map.elapsed();
        let deferred: Vec<u32> = chunks
            .iter()
            .flat_map(|c| c.deferred.iter().copied())
            .collect();
        let mut deferred_items: Vec<CompItem> =
            vec![(0.0, DEFERRED, false, CompCost::default()); deferred.len()];
        if batch {
            let mut bt = BatchTiming {
                screen_pass,
                ..BatchTiming::default()
            };
            let pending: Vec<(u32, u32)> = deferred
                .iter()
                .enumerate()
                .map(|(slot, &r)| (raws[r as usize].seq.len() as u32, slot as u32))
                .collect();
            let gather = t_map.elapsed() - screen_pass;
            batch_cost = align_deferred(
                &mut deferred_items,
                pending,
                raws,
                Some(&deferred),
                center_idx,
                params,
                measure,
                &mut bt,
                finish,
            );
            bt.prep += gather;
            batch_timing = Some(bt);
        }
        map_dur = t_map.elapsed();

        // Store in index order: each chunk's kept and deferred comparisons are
        // both ascending, so merging them chunk by chunk reproduces the full
        // scan's order of `clusters[i].comp`.
        let t_serial = std::time::Instant::now();
        let (mut c, mut sc, mut al) = (CompCost::default(), 0u64, 0u64);
        let mut d = 0usize;
        // The full scan visits raws in ascending order; so must this, or the
        // comparison vectors' order (which tie-breaks can see) would change.
        let mut prev: Option<usize> = None;
        let mut ascending = |index: usize| {
            debug_assert!(
                prev.is_none_or(|p| p < index),
                "chunked store out of order: {prev:?} then {index}"
            );
            prev = Some(index);
        };
        macro_rules! store_deferred {
            ($d:expr) => {{
                let index = deferred[$d] as usize;
                ascending(index);
                let (lambda, hamming, _, _) = deferred_items[$d];
                if keep_all || lambda > 0.0 || index == center_idx {
                    store(b, index, lambda, hamming);
                }
            }};
        }
        for ch in &chunks {
            c = c.add(ch.cost);
            sc += ch.screened;
            al += ch.aligned;
            let end = d + ch.deferred.len();
            for &(index, lambda, hamming) in &ch.kept {
                while d < end && deferred[d] < index {
                    store_deferred!(d);
                    d += 1;
                }
                ascending(index as usize);
                store(b, index as usize, lambda, hamming);
            }
            while d < end {
                store_deferred!(d);
                d += 1;
            }
        }
        if keep_all {
            b.e_minmax_seeded = b.e_minmax.iter().all(|&e| e >= 0.0);
        }
        serial_dur = t_serial.elapsed();
        (cost, screened, aligned) = (c, sc, al);
        let t_free = std::time::Instant::now();
        drop(chunks);
        drop(deferred_items);
        t_free.elapsed()
    };
    // Match serial b_compare counting: only non-skipped raws count.
    b.nalign += screened;
    b.nshroud += screened - aligned;
    let mut cost = cost;
    cost.total += batch_cost.total;
    cost.dp += batch_cost.dp;
    cost.post += batch_cost.post;
    cost.traceback += batch_cost.traceback;
    // Retained so the attribution block still reconstructs `compare` and so a
    // future change that reintroduces a separate reduction is visible rather
    // than silent. Zero by construction while the reduction stays folded.
    let agg_dur = std::time::Duration::ZERO;
    // Hand the buffer back so the next cluster reuses it rather than mmap-ing a
    // fresh multi-megabyte allocation.
    b.screen_shared = counts;
    // Resolve the probe now that `screened` is known. Using `nraw` here instead
    // overestimates the saving by 1/greedy-skip-fraction — 2.2x on pooled
    // PacBio, which was enough to invert the verdict.
    if let Some((t, entries, distinct)) = probe_pending {
        let forced = b.minimizer_index_forced;
        // Averaged over PROBE_CLUSTERS clusters, because a single sample put
        // pooled PacBio at a ratio of 1.14 and the verdict then flipped between
        // replicates.
        if let Some(mean) = b
            .minimizer_probe
            .push(t, screened as usize, entries, distinct)
        {
            let ncomp = b.minimizer_probe.mean_ncomp();
            let d = crate::minimizers::decide_from_probe(
                mean,
                ncomp,
                rayon::current_num_threads().max(1),
                entries,
                distinct,
                forced,
            );
            b.minimizer_index_decision = Some(d);
            if !d.use_index {
                // Return the postings: 2.1 GB on a pooled PacBio pool, and
                // nothing downstream reads the index once the merge-join path
                // is chosen.
                b.minimizer_index = None;
            }
        }
    }
    CompareTiming {
        map: map_dur,
        serial: serial_dur,
        agg: agg_dur,
        free: free_dur,
        setup: setup_dur,
        stored,
        batch: batch_timing,
        screened,
        aligned,
        ..cost.timing()
    }
}

// ---------------------------------------------------------------------------
// b_shuffle2
// ---------------------------------------------------------------------------

/// Diagnostics from one [`b_shuffle2`] call, used to quantify the rescan
/// redundancy that gates any future incremental best-cluster tracking (see the
/// "reduce work, don't parallelize" conclusion in docs/results.md). Purely
/// observational — collecting it changes no partition behaviour.
#[derive(Clone, Copy, Default)]
pub struct ShuffleStats {
    /// Raws relocated to a different cluster (summed over the loop's iterations
    /// for `b_shuffle_converge`; a single call's moves for `b_shuffle2`).
    pub moves: usize,
    /// Comparisons scanned to (re)build the best-cluster map. For the serial
    /// scan this is Σ over clusters of comp-vec length per call; for the
    /// incremental driver it is the realised work (one build + the per-iteration
    /// recomputes), so the reduction is directly measurable.
    pub comps_scanned: usize,
    /// Portion of `comps_scanned` spent on the initial full build — the
    /// cluster-major rescan of every comp vec, paid fresh on every call (i.e.
    /// once per bud round). Any scheme that avoids rebuilding from scratch is
    /// bidding for this portion, so it bounds such a change's payoff (#124).
    pub comps_build: usize,
    /// Portion of `comps_scanned` spent recomputing affected raws from the
    /// candidate index after a move pass — raws whose best cluster may
    /// genuinely have changed, so this part does not go away by caching.
    pub comps_reconcile: usize,
    /// Wall time in the initial full build.
    ///
    /// Paired with `comps_build` this gives ns/comp for the sequential,
    /// cluster-major access pattern. Comparing that against the reconcile's
    /// ns/comp is what turns the comp-count split into a time split. Measured
    /// ~2x apart, so comp counts alone overstate the build's share: the
    /// contiguous scan is markedly cheaper per comparison than the scattered.
    pub build_time: std::time::Duration,
    /// Wall time in the affected-raw reconcile, summed over iterations.
    ///
    /// This walks the raw-major inverted index, so its reads are scattered and
    /// cost ~2x the build's per comparison. Any change that shifts work here
    /// from the build can be a net loss despite scanning fewer comparisons —
    /// price it in ns/comp, not comparisons (#87 was sized this way).
    pub reconcile_time: std::time::Duration,
    /// Cluster count at this call (context for the scan cost).
    pub nclusters: usize,
    /// Raw count at this call. With `nclusters` this normalises every other
    /// counter here, which is what makes the numbers comparable across
    /// platforms (a PacBio pool has far fewer, far longer raws than a MiSeq
    /// one, so absolute comparison counts alone say little).
    pub nraw: usize,
    /// Wall time in the move passes.
    ///
    /// The third phase of a shuffle, and the one that went unmeasured until
    /// #124's build arm closed: `shuffle - build - reconcile` was a consistent
    /// 15-19% of shuffle time with nothing accounting for it. A move pass walks
    /// every cluster's membership list — O(nraw) per iteration, with a
    /// scattered `compmax[raw]` read each — to discover a few hundred moves.
    pub move_time: std::time::Duration,
    /// Raws visited by the move passes, summed over iterations. Against
    /// `moves`, this is the move pass's redundancy ratio — the same
    /// scanned-per-outcome figure that sized the build.
    pub move_raws_scanned: usize,
    /// Raws collected into the affected set and recomputed by the reconcile,
    /// summed over iterations. `comps_reconcile / reconcile_affected` is the
    /// mean candidate-list length actually walked.
    pub reconcile_affected: usize,
    /// Raws a *full* (unpruned) move pass would have visited, against
    /// `move_raws_scanned` for what the dirty-cluster pass actually visited
    /// (issue #132). Their ratio is the realised prune.
    ///
    /// Kept because the prune is workload-dependent — it was 64-67% on MiSeq
    /// and 57% on PacBio — so a future change that erodes it should be visible
    /// rather than inferred from wall time.
    pub move_raws_unpruned: usize,
    /// Dirty clusters summed over the pruned passes, for the mean per pass.
    pub move_dirty_clusters: usize,
    /// Move passes that followed a reconcile and were therefore pruned. The
    /// remainder follow a build and must scan every cluster.
    pub move_passes_prunable: usize,
    /// Total move passes, pruned or not.
    pub move_passes: usize,
    /// Affected raws whose full candidate rescan is *provably necessary*,
    /// because their current best cluster's reads **decreased** (issue #136).
    ///
    /// The reconcile currently rescans every affected raw's whole candidate
    /// list. Most of that is redundant — only 0.006-0.034% of recomputes change
    /// anything — and #124 called the redundancy unreachable, on the grounds
    /// that finding which raws changed costs the scattered access being avoided.
    ///
    /// That is true of *avoiding the touch*, but not of doing it more cheaply.
    /// A raw's rescan is only needed when its current best shrank: if that
    /// cluster's reads held or rose, its score still beats every *unchanged*
    /// candidate (theirs are unchanged and were already below the old max), so
    /// only the changed candidates need testing — and those are reachable by
    /// walking the changed clusters' own comp vectors, which is sequential and
    /// already happening to collect the affected set.
    ///
    /// So this counter, against `reconcile_affected`, is the fraction of the
    /// reconcile that a cheaper scheme could not avoid. Measurement only.
    pub reconcile_rescan_raws: usize,
    /// Comparisons those provably-necessary rescans would walk, against
    /// `comps_reconcile` for what the current reconcile walks.
    pub reconcile_comps_rescan: usize,
    /// Reconcile time in the *collect* half: walking the changed clusters' own
    /// comp vectors to gather the affected raws. Sequential, cluster-major, and
    /// unavoidable — a cheaper scheme still has to do this.
    pub reconcile_collect_time: std::time::Duration,
    /// Reconcile time in the *rescan* half: recomputing each affected raw's
    /// best over its full candidate list. Scattered, raw-major, and the part
    /// `reconcile_rescan_raws` says is mostly unnecessary.
    pub reconcile_rescan_time: std::time::Duration,
    /// Of those recomputes, how many changed the raw's best cluster.
    ///
    /// This is the sizing number for any reconcile optimization: the rest of
    /// the recomputes returned the value already in `compmax`, so a scheme that
    /// could predict them is bidding for that fraction — exactly the way
    /// `comps_build` bounded #87's payoff. A low ratio means the reconcile is
    /// mostly re-deriving what it already knew.
    ///
    /// NOTE the incremental path (#136) counts **promotions**, not net changes:
    /// a raw can be promoted more than once within one reconcile as successive
    /// changed clusters are visited, and could in principle return to where it
    /// started. Measured drift against the full-rescan path is ~0.02% (55,289
    /// vs 55,279 on MiSeq R1), far below anything this figure is used to decide.
    /// The dirty-cluster marking is unaffected — it keys on the raw's *holder*,
    /// which does not move during a reconcile, so repeated marking is
    /// idempotent.
    pub reconcile_changed: usize,
    /// Fallen incumbents A1 settled by the runner-up bound instead of queueing
    /// for a rescan (#358).
    pub reconcile_settled: usize,
    /// Stranded-centre entries A1 visited, summed over reconciles (#358).
    pub reconcile_stranded: usize,
    /// Work done by the **first** reconcile of this call — the one immediately
    /// following the post-bud move pass ([#139](https://github.com/HPCBio/dada2-rs/issues/139),
    /// reviving #87's projection).
    ///
    /// This is the direct measurement of what carrying `compmax` across buds
    /// would *relocate*. #87 removes the per-bud build but forces the
    /// newly-budded state to be reconciled instead, and this first reconcile is
    /// that reconcile. Averaged reconcile volume understates it, because a bud
    /// both adds a cluster and steals raws from many others, perturbing more
    /// comp volume than a mid-loop iteration does.
    ///
    /// **The model has changed since #87 was closed.** It priced the relocated
    /// work at the *full-rescan* reconcile's scattered rate, and #136 replaced
    /// that with an incremental update: most affected raws are now settled by a
    /// sequential cluster-major test, and only those whose own best cluster
    /// fell pay a candidate rescan. So the relocated cost now has two parts,
    /// counted separately here, and #87's break-even must be re-derived rather
    /// than re-read.
    ///
    /// Pairs walked by the incremental test (sequential, cluster-major).
    pub pairs_first_reconcile: usize,
    /// (raw, changed-cluster) pairs walked by the incremental test across *all*
    /// reconciles — the denominator that turns `reconcile_collect_time` into a
    /// per-pair rate, so the projection can be priced at this run's own cost.
    pub pairs_reconcile: usize,
    /// Candidate comparisons rescanned by the first reconcile (scattered,
    /// raw-major) — the part that survives #136.
    pub comps_first_reconcile: usize,
    /// Calls that reached at least one reconcile, the denominator for both.
    /// Below `calls`, because a converge call that moves nothing breaks before
    /// reconciling.
    pub first_reconcile_calls: usize,
    /// Times the incremental reconcile's replacement decided on an **exact
    /// tie** in `lambda × reads`, resolved to the lower `ci` (#136).
    ///
    /// Worth counting because a passing correctness run cannot distinguish
    /// "the tie rule is right" from "ties never happen". They never happen on
    /// any fixture in this repo — which is why dropping the tie clause passes
    /// every fixture-based test — so this says whether the case is live on real
    /// data, and therefore whether #124's latent-bug class is reachable here.
    pub reconcile_tie_breaks: usize,
    /// Move-pass iterations that relocated no raws (pure convergence checks).
    ///
    /// NOTE: for `b_shuffle_converge` this is exactly the number of calls —
    /// every converge call ends in one zero-move iteration. It is not a
    /// measure of wasted work: a zero-move iteration breaks before the
    /// reconcile and scans nothing.
    pub zero_move_calls: usize,
    /// Move-pass iterations run.
    pub calls: usize,
}

impl ShuffleStats {
    /// Whether any raw moved — the loop-termination signal callers use.
    pub fn shuffled(&self) -> bool {
        self.moves > 0
    }
}

/// Move each Raw to the cluster that maximises its expected read count.
/// The center of a cluster may not be reassigned.
/// Returns a [`ShuffleStats`] whose `shuffled()` is true iff any Raws moved.
/// Equivalent to C++ `b_shuffle2`.
pub fn b_shuffle2(b: &mut B) -> ShuffleStats {
    let nraw = b.raws.len();

    // Initialise best-E and best-comparison trackers from cluster 0.
    // During initialisation b_compare is always run on cluster 0 first, so
    // its comp vec contains an entry for every raw (in raw-index order).
    let mut emax: Vec<f64> = vec![f64::NEG_INFINITY; nraw];
    let mut compmax: Vec<Comparison> = vec![Comparison::default(); nraw];

    let mut comps_scanned = b.clusters[0].comp.len();
    let c0_reads = b.clusters[0].reads as f64;
    for comp in &b.clusters[0].comp {
        let idx = comp.index as usize;
        emax[idx] = comp.lambda * c0_reads;
        compmax[idx] = comp.clone();
    }

    // Scan remaining clusters for better matches.
    for bi in b.clusters.iter().skip(1) {
        comps_scanned += bi.comp.len();
        let ci_reads = bi.reads as f64;
        for comp in &bi.comp {
            let idx = comp.index as usize;
            let e = comp.lambda * ci_reads;
            if e > emax[idx] {
                emax[idx] = e;
                compmax[idx] = comp.clone();
            }
        }
    }

    // Move raws to their best cluster.
    // Iterate backwards because bi_pop_raw uses swap_remove.
    let mut moves = 0usize;
    for ci in 0..b.clusters.len() {
        let mut r = b.clusters[ci].raws.len();
        while r > 0 {
            r -= 1;
            let raw_idx = b.clusters[ci].raws[r];
            let best_ci = compmax[raw_idx].i as usize;
            if best_ci != ci {
                if b.clusters[ci].center == Some(raw_idx) {
                    // Centers may not leave their cluster.
                    continue;
                }
                b.bi_pop_raw(ci, r);
                b.bi_add_raw(best_ci, raw_idx);
                b.raws[raw_idx].comp = compmax[raw_idx].clone();
                moves += 1;
            }
        }
    }
    ShuffleStats {
        moves,
        comps_scanned,
        // The serial scan is all build, by construction — it has no reconcile.
        comps_build: comps_scanned,
        comps_reconcile: 0,
        // Not instrumented on the serial path: it is the historical baseline,
        // superseded by the incremental driver.
        build_time: std::time::Duration::ZERO,
        reconcile_time: std::time::Duration::ZERO,
        nclusters: b.clusters.len(),
        nraw,
        // Not instrumented on the serial path (superseded by the incremental
        // driver); it has no reconcile and its move pass is not split out.
        move_time: std::time::Duration::ZERO,
        move_raws_scanned: 0,
        move_raws_unpruned: 0,
        move_dirty_clusters: 0,
        move_passes_prunable: 0,
        move_passes: 0,
        reconcile_affected: 0,
        reconcile_rescan_raws: 0,
        reconcile_tie_breaks: 0,
        pairs_first_reconcile: 0,
        pairs_reconcile: 0,
        comps_first_reconcile: 0,
        first_reconcile_calls: 0,
        reconcile_comps_rescan: 0,
        reconcile_collect_time: std::time::Duration::ZERO,
        reconcile_rescan_time: std::time::Duration::ZERO,
        reconcile_changed: 0,
        reconcile_settled: 0,
        reconcile_stranded: 0,
        zero_move_calls: usize::from(moves == 0),
        calls: 1,
    }
}

// ---------------------------------------------------------------------------
// b_shuffle_converge — incremental shuffle-to-convergence
// ---------------------------------------------------------------------------

/// One candidate cluster for a raw: (cluster index, lambda, hamming) — the
/// fields the shuffle scan needs from a stored `Comparison`.
#[derive(Clone, Copy)]
pub struct Cand {
    pub ci: u32,
    pub lambda: f64,
    pub hamming: u32,
}

/// Per-raw candidate index, maintained across the whole `run_dada`: each
/// cluster's stored comparisons are appended once, when the cluster is created
/// (see [`index_add_cluster`]). This lets a shuffle recompute a raw's best
/// cluster from just its own candidates, without rescanning every cluster — and
/// crucially it is built incrementally (O(new comps) per bud) rather than
/// rebuilt per shuffle loop, which is what makes the incremental driver a net
/// win rather than a wash.
pub type CandIndex = Vec<Vec<Cand>>;

/// Append cluster `ci`'s stored comparisons to the per-raw candidate index.
/// Must be called once per cluster, immediately after `b_compare`/
/// `b_compare_parallel` populates `clusters[ci].comp`, and in ascending `ci`
/// order (cluster 0 first, then each bud's new cluster). Ascending order means
/// each raw's candidate list stays cluster-ascending, so a strict-`>` scan keeps
/// the lowest cluster index on ties — matching the serial scan's tie-break.
pub fn index_add_cluster(index: &mut CandIndex, b: &B, ci: usize) {
    for comp in &b.clusters[ci].comp {
        index[comp.index as usize].push(Cand {
            ci: ci as u32,
            lambda: comp.lambda,
            hamming: comp.hamming,
        });
    }
}

/// One cluster's move pass: relocate every member whose `compmax` names a
/// different cluster. Shared by the full and dirty-cluster scans so the two
/// cannot drift apart (issue #132).
///
/// Iterates backwards because `bi_pop_raw` uses `swap_remove`: the vacated slot
/// is filled from the end, which a descending walk has already passed.
#[inline]
fn move_pass_cluster(b: &mut B, ci: usize, compmax: &[Comparison], scanned: &mut usize) -> usize {
    *scanned += b.clusters[ci].raws.len();
    let mut moves = 0usize;
    let mut r = b.clusters[ci].raws.len();
    while r > 0 {
        r -= 1;
        let raw_idx = b.clusters[ci].raws[r];
        let best_ci = compmax[raw_idx].i as usize;
        if best_ci != ci {
            if b.clusters[ci].center == Some(raw_idx) {
                continue;
            }
            b.bi_pop_raw(ci, r);
            b.bi_add_raw(best_ci, raw_idx);
            b.raws[raw_idx].comp = compmax[raw_idx].clone();
            moves += 1;
        }
    }
    moves
}

/// Does candidate `(e, ci)` displace incumbent `(e_cur, ci_cur)`?
///
/// `best_from_cands_scored` is argmax by `(score, -ci)`: it scans ascending `ci` with
/// strict `>`, so an exact tie resolves to the **lowest** `ci`. Reproducing that
/// pairwise needs the tie clause — strict `>` alone is wrong whenever the
/// incumbent has the higher `ci`, which the incremental reconcile (#136) can
/// easily produce since it never scans in `ci` order from scratch.
///
/// Exact float equality is deliberate. Cross-cluster exact ties in
/// `lambda × reads` are the case where #124's pruning arm hid a latent bug that
/// survived both benchmarking and ASV concordance.
#[inline]
fn beats(e: f64, e_cur: f64, ci: u32, ci_cur: u32) -> bool {
    e > e_cur || (e == e_cur && ci < ci_cur)
}

/// Note that `raw`'s best cluster changed: count it, and mark the cluster that
/// currently *holds* the raw dirty so the next move pass visits it (#132).
///
/// Its current cluster, not the new best — the move pass finds movers by
/// walking membership, so it has to look where the raw is now.
#[inline]
#[allow(clippy::too_many_arguments)]
fn record_change(
    raw: usize,
    new_ci: u32,
    compmax: &[Comparison],
    b: &B,
    dirty_cluster: &mut [bool],
    dirty_list: &mut Vec<u32>,
    reconcile_changed: &mut usize,
    stranded: &mut Vec<u32>,
    in_stranded: &mut [bool],
) {
    if new_ci == compmax[raw].i {
        return;
    }
    *reconcile_changed += 1;
    let cur = b.raw_cluster[raw];
    if cur != u32::MAX && !dirty_cluster[cur as usize] {
        dirty_cluster[cur as usize] = true;
        dirty_list.push(cur);
    }
    // A centre never moves, so a new best elsewhere strands it (#358).
    if cur != u32::MAX
        && new_ci != cur
        && !in_stranded[raw]
        && b.clusters[cur as usize].center == Some(raw)
    {
        in_stranded[raw] = true;
        stranded.push(raw as u32);
    }
}

/// A raw's incumbent score and an upper bound on every other candidate's
/// (#358). Packed so the reconcile reads both from one cache line.
#[derive(Clone, Copy)]
struct Score {
    e: f64,
    runner_up: f64,
}

impl Score {
    const NONE: Self = Self {
        e: f64::NEG_INFINITY,
        runner_up: f64::NEG_INFINITY,
    };
}

/// Raw's best cluster over its candidate list at the clusters' current reads,
/// with the winning score and the exact runner-up: the max over every other
/// candidate (#358).
///
/// Ascending-`ci` order + strict `>` reproduces the serial lowest-`ci`
/// tie-break. The scores are returned because the incremental reconcile (#136)
/// keeps `emax` in step with `compmax`, and recomputing them would re-read the
/// clusters' reads for nothing.
fn best_from_cands_scored(cands: &[Cand], raw: usize, clusters: &[Bi]) -> (Comparison, Score) {
    let mut s = Score::NONE;
    let mut best = Comparison::default();
    for c in cands {
        let e = c.lambda * clusters[c.ci as usize].reads as f64;
        if e > s.e {
            s.runner_up = s.e;
            s.e = e;
            best = Comparison {
                i: c.ci,
                index: raw as u32,
                lambda: c.lambda,
                hamming: c.hamming,
            };
        } else if e > s.runner_up {
            s.runner_up = e;
        }
    }
    (best, s)
}

/// Shuffle state that can outlive a single [`b_shuffle_converge`] call (#139).
///
/// Owned by the caller and threaded through every bud round. When
/// [`shuffle_carry`] is off the caller resets it before each call, which
/// reproduces the previous per-call allocation and full build exactly.
///
/// The scratch buffers (`in_affected`, `affected`, `dirty_*`, `reads_fell*`)
/// live here too. They are logically per-call — every one is left empty/false at
/// the end of a reconcile — but hoisting them removes an O(nraw) alloc + zero
/// per bud round, which on a 1.3 M-raw pool over 11 k buds is not free.
#[derive(Default)]
pub struct ShuffleCarry {
    /// Best comparison per raw at `reads_used`. Empty until the first build.
    compmax: Vec<Comparison>,
    /// Score of `compmax`, carried so the incremental reconcile can test
    /// against the incumbent without recomputing it, and an upper bound on the
    /// runner-up's, which lets A1 settle a fallen incumbent without a rescan
    /// (#358).
    emax: Vec<Score>,
    /// Per-cluster reads the map is currently consistent with. A cluster whose
    /// current reads differ is what the reconcile treats as changed, so this is
    /// the sole record of how stale the map is.
    reads_used: Vec<u32>,
    in_affected: Vec<bool>,
    affected: Vec<usize>,
    dirty_cluster: Vec<bool>,
    dirty_list: Vec<u32>,
    reads_fell: Vec<bool>,
    reads_fell_list: Vec<u32>,
    /// Centres whose `compmax` may name another cluster (#358). After a move
    /// pass every other raw sits in its `compmax` cluster, so A1 finds a
    /// fallen incumbent's raws among that cluster's members plus this list.
    /// May hold consistent entries; A1 drops them. `in_stranded` dedups.
    stranded: Vec<u32>,
    in_stranded: Vec<bool>,
    /// False until a full build has populated `compmax`/`emax`.
    built: bool,
}

impl ShuffleCarry {
    pub fn new() -> Self {
        Self::default()
    }

    /// Discard the carried map, forcing the next call to do a full build.
    ///
    /// Keeps the allocations: the vectors are overwritten wholesale by the
    /// build, so there is nothing stale to leak, and reusing the buffers is
    /// what the no-carry arm did implicitly anyway.
    pub fn reset(&mut self) {
        self.built = false;
    }

    /// Grow the per-cluster vectors to cover clusters created since the last
    /// call, marking the new ones as never-seen.
    ///
    /// `reads_used = 0` is what makes a new cluster fold itself in: the
    /// reconcile's pass A2 treats any cluster whose reads differ from
    /// `reads_used` as changed and tests its whole comp vector against the
    /// carried incumbents. A bud cluster always has `reads >= min_abund > 0`,
    /// so 0 reliably reads as "changed" — and as a *rise*, so pass A1 never
    /// mistakes a new cluster for one that lost reads.
    fn grow_to(&mut self, nclusters: usize) {
        self.reads_used.resize(nclusters, 0);
        self.dirty_cluster.resize(nclusters, false);
        self.reads_fell.resize(nclusters, false);
    }
}

/// Incremental equivalent of looping [`b_shuffle2`] to convergence (or
/// `max_shuffle`). Rebuilds `compmax` once from the persistent candidate
/// `index` (one pass over the comps), then after each move pass only recomputes
/// raws whose candidate clusters' read counts changed — instead of rescanning
/// every cluster every iteration. Byte-identical to the serial loop: `compmax`
/// is kept exactly equal to what a full rebuild at the current reads would
/// produce (same max, same lowest-ci tie-break), so the move decisions are
/// identical. `comps_scanned` reports the realised scan work (initial build +
/// per-iteration recomputes) so the reduction against the serial baseline is
/// directly measurable.
pub fn b_shuffle_converge(
    b: &mut B,
    index: &CandIndex,
    max_shuffle: usize,
    carry: &mut ShuffleCarry,
) -> ShuffleStats {
    let nraw = b.raws.len();

    // #132: `b.raw_cluster` must agree with actual membership, or the move
    // pass prunes against the wrong clusters and silently drops moves. The
    // map is maintained across the whole run by `bi_add_raw`, far from here,
    // so the invariant is asserted rather than assumed.
    //
    // Debug-only: it is an O(nraw) walk, which is the cost the pruning exists
    // to avoid. An end-to-end equivalence test does *not* reliably catch a
    // stale map — on a small fixture most raws sit in cluster 0, which gets
    // marked dirty anyway, so the scan happens to stay complete.
    #[cfg(debug_assertions)]
    {
        for (ci, c) in b.clusters.iter().enumerate() {
            for &raw in &c.raws {
                debug_assert_eq!(
                    b.raw_cluster[raw], ci as u32,
                    "raw_cluster[{raw}] says {} but raw is in cluster {ci}",
                    b.raw_cluster[raw]
                );
            }
        }
    }

    // Initial build: every raw's true best at the current reads. Done the
    // serial way — a contiguous, cache-friendly scan of the per-cluster comp
    // vecs (cluster-major), NOT the raw-major inverted index. This is the bulk
    // of the work each loop, and sequential access here is far cheaper per
    // comparison than the index's scattered reads (which is what made a
    // fully-index-based build a net wall loss despite fewer comparisons). The
    // index is reserved for the reconcile, where the touched-raw volume is
    // small. Byte-identical to b_shuffle2's build: ascending ci + strict `>`
    // keeps the lowest-ci max.
    //
    // #139: skipped entirely when a map is carried in. The carried map is stale
    // only where the bud touched things — the parent cluster lost reads, the new
    // cluster's comps were never folded in — and both are expressed as "reads
    // differ from `reads_used`", which is exactly what the reconcile already
    // repairs. So the carry needs no new reconcile logic: it removes the build
    // and lets the first reconcile of the call absorb the difference.
    if !shuffle_carry() {
        carry.reset();
    }
    let carried = carry.built;
    let t_build = std::time::Instant::now();
    let mut comps_scanned = 0usize;
    if !carried {
        carry.compmax.clear();
        carry.compmax.resize(nraw, Comparison::default());
        carry.emax.clear();
        carry.emax.resize(nraw, Score::NONE);
        carry.reads_used.clear();
        carry.dirty_cluster.clear();
        carry.reads_fell.clear();
        carry.grow_to(b.clusters.len());
        let (compmax, emax) = (&mut carry.compmax, &mut carry.emax);
        for bi in &b.clusters {
            let ci_reads = bi.reads as f64;
            for comp in &bi.comp {
                let idx = comp.index as usize;
                let e = comp.lambda * ci_reads;
                let s = &mut emax[idx];
                if e > s.e {
                    s.runner_up = s.e;
                    s.e = e;
                    compmax[idx] = comp.clone();
                } else if e > s.runner_up {
                    s.runner_up = e;
                }
            }
            comps_scanned += bi.comp.len();
        }
        // The build just read every cluster at its current reads, so the map is
        // consistent with them by construction.
        for (ci, c) in b.clusters.iter().enumerate() {
            carry.reads_used[ci] = c.reads;
        }
        carry.stranded.clear();
        carry.in_stranded.clear();
        carry.in_stranded.resize(nraw, false);
        for (ci, c) in b.clusters.iter().enumerate() {
            if let Some(r) = c.center
                && carry.compmax[r].i != ci as u32
            {
                carry.in_stranded[r] = true;
                carry.stranded.push(r as u32);
            }
        }
        carry.built = true;
    } else {
        // A bud moves only its new centre, whose carried `compmax` still names
        // the cluster it left: strand it (#358).
        for c in &b.clusters[carry.reads_used.len()..] {
            if let Some(r) = c.center
                && !carry.in_stranded[r]
            {
                carry.in_stranded[r] = true;
                carry.stranded.push(r as u32);
            }
        }
        // New clusters enter with `reads_used = 0`, i.e. flagged as changed.
        carry.grow_to(b.clusters.len());
    }
    carry.in_affected.resize(nraw, false);
    let comps_build = comps_scanned;
    // Includes the compmax/emax allocation above: a scheme that reused the map
    // across buds would keep that buffer alive anyway, so it belongs here.
    let build_time = t_build.elapsed();
    let mut reconcile_time = std::time::Duration::ZERO;
    // `emax` is carried forward (#136). It used to be dropped here, because the
    // reconcile recomputed every affected raw from its candidate list and so
    // never needed the incumbent's score. The incremental reconcile does need
    // it: testing a changed candidate against the current best is exactly a
    // comparison of scores. +8 bytes/raw, against a pooled peak measured in GB.

    // Destructured from the carry so the loop body below reads exactly as it
    // did when these were locals — the borrow checker will not allow field
    // access through `carry` alongside the `&mut b` the move pass needs.
    let ShuffleCarry {
        compmax,
        emax,
        reads_used,
        in_affected,
        affected,
        dirty_cluster,
        dirty_list,
        reads_fell,
        reads_fell_list,
        stranded,
        in_stranded,
        ..
    } = carry;

    // --- #132: dirty-cluster move pass ---
    // After a reconcile, only raws whose `compmax` changed can move, so the
    // move pass need visit only the clusters *holding* those raws. Tracking
    // dirty clusters (rather than dirty raws) keeps the walk cluster-major and
    // sequential — the access pattern is the whole point, since #124 showed a
    // scattered pass at 12.4-14.1 ns/comp loses to this 2.6-3.1 ns/raw one
    // unless it prunes below ~35%.
    //
    // `b.raw_cluster` supplies the raw -> cluster mapping and is maintained
    // globally by `bi_add_raw`.
    // False only on the first pass, which follows the build and must scan
    // everything (`compmax` was just rebuilt wholesale). Every later pass is
    // preceded by a reconcile, which sets this.
    let mut after_reconcile = false;
    // #139: a carried map is stale on entry, so the first move pass must not
    // run on it — the call opens with a reconcile instead. Without the carry the
    // build has just made the map exact, and the move pass leads as before.
    let mut skip_move = carried;
    let mut move_raws_unpruned = 0usize;
    let mut move_dirty_clusters = 0usize;
    let mut move_passes_prunable = 0usize;
    let mut move_passes = 0usize;

    let mut total_moves = 0usize;
    let mut nshuffle = 0usize;
    let mut zero_move_calls = 0usize;
    let mut move_time = std::time::Duration::ZERO;
    let mut move_raws_scanned = 0usize;
    let mut reconcile_affected = 0usize;
    // Clusters whose reads *decreased* in the current reconcile. A raw whose
    // best sits in one of these is the only case a cheaper reconcile could not
    // settle without a full candidate rescan — see `reconcile_rescan_raws`.
    let mut reconcile_rescan_raws = 0usize;
    let mut reconcile_tie_breaks = 0usize;
    let mut pairs_first_reconcile = 0usize;
    let mut comps_first_reconcile = 0usize;
    let mut first_reconcile_calls = 0usize;
    let mut pairs_reconcile = 0usize;
    let mut reconcile_comps_rescan = 0usize;
    let mut reconcile_collect_time = std::time::Duration::ZERO;
    let mut reconcile_rescan_time = std::time::Duration::ZERO;
    let mut reconcile_changed = 0usize;
    let mut reconcile_settled = 0usize;
    let mut reconcile_stranded = 0usize;
    let walk_comps = a1_walk_comps_gate();
    loop {
        // Move pass — identical to b_shuffle2's, using the current compmax.
        // Timed separately (#124): build + reconcile left 15-19% of shuffle
        // time unaccounted for, and this is where it goes.
        if skip_move {
            // Opening a carried call. No move pass, and deliberately no
            // `move_passes` increment — this iteration performs no move work, so
            // counting it would dilute the #132 prune ratio with a phantom pass.
            // `nshuffle` *is* incremented, so `first_reconcile` still identifies
            // the reconcile that settles the bud (the one #139 relocates into).
            skip_move = false;
            nshuffle += 1;
        } else {
            let t_move = std::time::Instant::now();
            let mut moves = 0usize;
            move_passes += 1;
            move_raws_unpruned += b.clusters.iter().map(|c| c.raws.len()).sum::<usize>();
            if after_reconcile && !shuffle_no_prune() {
                move_passes_prunable += 1;
                move_dirty_clusters += dirty_list.len();
                // Ascending cluster order, matching the full scan. The move outcome
                // is order-independent (`compmax` is fixed for the pass and each raw
                // goes to `compmax[raw].i` regardless of when it is visited), but
                // keeping the order identical means the *sequence* of pops and adds
                // is too — so `swap_remove` shuffles membership vectors the same
                // way, and anything downstream that reads them positionally sees
                // what it saw before.
                dirty_list.sort_unstable();
                #[allow(clippy::needless_range_loop)]
                // Indexed rather than iterated: `move_pass_cluster` takes `&mut b`,
                // and `dirty_list` is a local so the borrows do not overlap, but an
                // iterator over it would hold a borrow across the call.
                for k in 0..dirty_list.len() {
                    let ci = dirty_list[k] as usize;
                    moves += move_pass_cluster(b, ci, &compmax[..], &mut move_raws_scanned);
                }
            } else {
                for ci in 0..b.clusters.len() {
                    moves += move_pass_cluster(b, ci, &compmax[..], &mut move_raws_scanned);
                }
            }
            for &ci in dirty_list.iter() {
                dirty_cluster[ci as usize] = false;
            }
            dirty_list.clear();
            dirty_cluster.resize(b.clusters.len(), false);
            move_time += t_move.elapsed();

            total_moves += moves;
            if moves == 0 {
                zero_move_calls += 1;
            }
            nshuffle += 1;
            if moves == 0 || nshuffle >= max_shuffle {
                break;
            }
        }

        // Reconcile: any raw with a comp in a cluster whose reads changed may
        // have a new best. Collect those raws (dedup) and recompute each from
        // its candidates — provably correct at the current reads regardless of
        // increase/decrease, avoiding stale-max ordering hazards.
        let t_rec = std::time::Instant::now();
        let t_collect = std::time::Instant::now();
        // #139: `nshuffle == 1` means this is the first reconcile of the call —
        // the one settling the state the bud just created, and therefore the
        // work #87 would relocate.
        let first_reconcile = nshuffle == 1;
        let comps_before_rec = comps_scanned;
        let mut pairs_this_reconcile = 0usize;
        reads_fell.resize(b.clusters.len(), false);
        let incremental = !reconcile_full_gate();

        // --- Pass A1: necessity marking (#136) ---
        // A raw needs a full candidate rescan only if its current best cluster's
        // reads FELL. If they held or rose, that cluster still beats every
        // *unchanged* candidate — theirs are unchanged and were already below
        // the old max — so only the changed candidates need testing, and those
        // are reachable cluster-major in A2.
        //
        // This must run before A2 and separately from it: it reads the
        // *entry-time* incumbent, and A2 mutates `compmax` as it goes.
        for (ci, ru) in reads_used.iter().enumerate() {
            if b.clusters[ci].reads < *ru && !reads_fell[ci] {
                reads_fell[ci] = true;
                reads_fell_list.push(ci as u32);
            }
        }
        // #358: the member walk below is complete only if every raw outside
        // its `compmax` cluster is stranded. Checked directly, and by counting
        // the hits a comp-vec walk would find: a missed hit is usually
        // repaired later by A2, so `compmax`/`emax` alone would not show it.
        // The count alone costs one comp walk, so it also runs under the
        // lighter `reconcile_verify_a1_gate`, which is feasible on NovaSeq.
        let verify_a1 = (reconcile_verify_gate() || reconcile_verify_a1_gate()) && !walk_comps;
        let mut a1_want = 0usize;
        if verify_a1 {
            for &ci in reads_fell_list.iter() {
                for comp in &b.clusters[ci as usize].comp {
                    let raw = comp.index as usize;
                    if compmax[raw].i == ci && emax[raw].e != f64::NEG_INFINITY {
                        a1_want += 1;
                    }
                }
            }
            if reconcile_verify_gate() {
                for raw in 0..nraw {
                    if compmax[raw].i != b.raw_cluster[raw] && emax[raw].e != f64::NEG_INFINITY {
                        assert!(
                            in_stranded[raw],
                            "reconcile: raw {raw} is in cluster {} but compmax says {} and it is not stranded",
                            b.raw_cluster[raw], compmax[raw].i
                        );
                    }
                }
            }
        }
        // #358: a fallen incumbent that still strictly beats its runner-up bound
        // is still the best, so it is settled here by repricing instead of
        // rescanned. Every other candidate is at most the bound, or rose and is
        // tested in A2 against the repriced score. A tie goes to the rescan,
        // which owns the lowest-`ci` rule.
        let settle = incremental && !reconcile_no_bound_gate();
        // A raw with no candidate (`emax` -inf) has no comp to find, so the
        // member walk must skip it as the comp walk does.
        let mut a1_got = 0usize;
        let mut a1_hit = |raw: usize, e: f64| {
            if in_affected[raw] || emax[raw].e == f64::NEG_INFINITY {
                return;
            }
            a1_got += 1;
            if settle && e > emax[raw].runner_up {
                emax[raw].e = e;
                reconcile_settled += 1;
            } else {
                in_affected[raw] = true;
                affected.push(raw);
            }
        };
        //
        // #358: a fallen incumbent's raws are found among the cluster's
        // members, not by walking its comp vec (~12x the pairs on NovaSeq).
        // After a move pass every raw except a centre sits in its `compmax`
        // cluster, and `stranded` holds the centres that may not.
        for &ci in reads_fell_list.iter() {
            let reads_f = b.clusters[ci as usize].reads as f64;
            if walk_comps {
                for comp in &b.clusters[ci as usize].comp {
                    let raw = comp.index as usize;
                    if compmax[raw].i == ci {
                        a1_hit(raw, comp.lambda * reads_f);
                    }
                }
            } else {
                for &raw in &b.clusters[ci as usize].raws {
                    if compmax[raw].i == ci {
                        a1_hit(raw, compmax[raw].lambda * reads_f);
                    }
                }
            }
        }
        if !walk_comps {
            reconcile_stranded += stranded.len();
            let mut k = 0;
            while k < stranded.len() {
                let raw = stranded[k] as usize;
                let ci = compmax[raw].i;
                if ci == b.raw_cluster[raw] {
                    // Consistent again; a later change re-strands it.
                    in_stranded[raw] = false;
                    stranded.swap_remove(k);
                    continue;
                }
                if reads_fell[ci as usize] {
                    a1_hit(
                        raw,
                        compmax[raw].lambda * b.clusters[ci as usize].reads as f64,
                    );
                }
                k += 1;
            }
        }
        if verify_a1 {
            assert_eq!(
                a1_got, a1_want,
                "reconcile: A1 member walk found {a1_got} hits, the comp walk {a1_want}"
            );
        }
        let n_rescan = affected.len();
        reconcile_rescan_raws += n_rescan;
        for &raw in affected.iter() {
            reconcile_comps_rescan += index[raw].len();
        }

        // --- Pass A2: incremental test (#136) ---
        // Every risen (or new) cluster, ascending `ci`, skipping rescan-marked
        // raws. Fallen clusters are skipped (#358).
        //
        // The replacement rule reproduces `best_from_cands` exactly, which is
        // argmax by (score, -ci): strict `>` alone is NOT sufficient, because an
        // incumbent with a *higher* ci must lose an exact tie to a lower-ci
        // candidate. Exact float equality is deliberate — cross-cluster exact
        // ties are the case where #124's pruning arm hid a latent bug.
        // Indexed rather than zipped: the loop body needs `&mut` access to
        // `compmax`/`emax`/`dirty_*` alongside `&b`, so holding iterators over
        // `b.clusters` and `reads_used` across it would over-borrow.
        #[allow(clippy::needless_range_loop)]
        for ci in 0..b.clusters.len() {
            let new_reads = b.clusters[ci].reads;
            if new_reads == reads_used[ci] {
                continue;
            }
            // #358: a fallen cluster changes nothing here. A1 queued every raw
            // it was the incumbent of, and for any other raw its (score, -ci)
            // only drops below an incumbent that already beat it, so `beats`
            // cannot fire. Measured: 0 effects over 29.3 G pairs on NovaSeq,
            // where these were 97.8% of A2's pairs.
            if incremental && reads_fell[ci] && !a2_walk_fallen_gate() {
                reads_used[ci] = new_reads;
                continue;
            }
            let reads_f = new_reads as f64;
            if incremental {
                pairs_this_reconcile += b.clusters[ci].comp.len();
                for comp in &b.clusters[ci].comp {
                    let raw = comp.index as usize;
                    if in_affected[raw] {
                        continue; // queued for full rescan
                    }
                    let e = comp.lambda * reads_f;
                    let s = &mut emax[raw];
                    if compmax[raw].i == ci as u32 {
                        // Same cluster, re-priced at the new reads. Its own
                        // score is stale, so this is an assignment, not a test.
                        s.e = e;
                    } else if beats(e, s.e, ci as u32, compmax[raw].i) {
                        if e == s.e {
                            reconcile_tie_breaks += 1;
                        }
                        // The displaced incumbent is now a runner-up.
                        s.runner_up = s.runner_up.max(s.e);
                        s.e = e;
                        record_change(
                            raw,
                            ci as u32,
                            &compmax[..],
                            b,
                            dirty_cluster,
                            dirty_list,
                            &mut reconcile_changed,
                            stranded,
                            in_stranded,
                        );
                        compmax[raw] = comp.clone();
                    } else {
                        s.runner_up = s.runner_up.max(e);
                    }
                }
            } else {
                // Baseline path (DADA2RS_RECONCILE_FULL): collect every raw in a
                // changed cluster and rescan them all, as before #136.
                for comp in &b.clusters[ci].comp {
                    let raw = comp.index as usize;
                    if !in_affected[raw] {
                        in_affected[raw] = true;
                        affected.push(raw);
                    }
                }
            }
            reads_used[ci] = new_reads;
        }
        reconcile_collect_time += t_collect.elapsed();
        reconcile_affected += affected.len();

        // --- Pass B: full rescan, for the marked raws only ---
        let t_rescan = std::time::Instant::now();
        for &raw in affected.iter() {
            let (new_best, new_s) = best_from_cands_scored(&index[raw], raw, &b.clusters);
            if new_best.i != compmax[raw].i {
                record_change(
                    raw,
                    new_best.i,
                    &compmax[..],
                    b,
                    dirty_cluster,
                    dirty_list,
                    &mut reconcile_changed,
                    stranded,
                    in_stranded,
                );
            }
            compmax[raw] = new_best;
            emax[raw] = new_s;
            comps_scanned += index[raw].len();
            in_affected[raw] = false;
        }
        reconcile_rescan_time += t_rescan.elapsed();
        pairs_reconcile += pairs_this_reconcile;
        if first_reconcile {
            first_reconcile_calls = 1;
            pairs_first_reconcile = pairs_this_reconcile;
            comps_first_reconcile = comps_scanned - comps_before_rec;
        }

        // #136: `compmax`/`emax` must equal what a full rescan would produce.
        // The incremental path reaches that answer by a different route —
        // testing only changed candidates against a carried incumbent — so the
        // equality is asserted, not assumed. See `reconcile_verify` for why
        // this must be runnable in release: the fixtures cannot reach the cases
        // that matter.
        if reconcile_verify_gate() {
            for raw in 0..nraw {
                let (want, want_s) = best_from_cands_scored(&index[raw], raw, &b.clusters);
                assert_eq!(
                    compmax[raw].i, want.i,
                    "reconcile: compmax[{raw}] = cluster {} but a full rescan says {}",
                    compmax[raw].i, want.i
                );
                assert_eq!(
                    emax[raw].e, want_s.e,
                    "reconcile: emax[{raw}] = {} but a full rescan says {}",
                    emax[raw].e, want_s.e
                );
                // #358: only an upper bound, so >=. Equality is not required.
                assert!(
                    emax[raw].runner_up >= want_s.runner_up,
                    "reconcile: runner_up[{raw}] = {} is below the true {}",
                    emax[raw].runner_up,
                    want_s.runner_up
                );
            }
        }

        affected.clear();
        for &ci in reads_fell_list.iter() {
            reads_fell[ci as usize] = false;
        }
        reads_fell_list.clear();
        // The next move pass follows a reconcile, so its dirty set is known —
        // *even when nothing changed*, in which case the set is empty and the
        // pass provably moves nothing. Setting this only on a change would
        // credit a no-op pass with a full scan and understate the prune.
        after_reconcile = true;
        reconcile_time += t_rec.elapsed();
    }

    ShuffleStats {
        moves: total_moves,
        comps_scanned,
        comps_build,
        comps_reconcile: comps_scanned - comps_build,
        build_time,
        reconcile_time,
        nclusters: b.clusters.len(),
        nraw,
        move_time,
        move_raws_scanned,
        move_raws_unpruned,
        move_dirty_clusters,
        move_passes_prunable,
        move_passes,
        reconcile_affected,
        reconcile_rescan_raws,
        reconcile_tie_breaks,
        pairs_first_reconcile,
        pairs_reconcile,
        comps_first_reconcile,
        first_reconcile_calls,
        reconcile_comps_rescan,
        reconcile_collect_time,
        reconcile_rescan_time,
        reconcile_changed,
        reconcile_settled,
        reconcile_stranded,
        zero_move_calls,
        calls: nshuffle,
    }
}

// ---------------------------------------------------------------------------
// b_bud
// ---------------------------------------------------------------------------

/// Find the Raw with the smallest abundance p-value. If it passes the
/// Bonferroni-corrected significance threshold, pop it into a new cluster.
///
/// Returns `Some(new_cluster_idx)` on a successful bud, `None` otherwise.
/// Equivalent to C++ `b_bud`.
pub fn b_bud(
    b: &mut B,
    min_fold: f64,
    min_hamming: u32,
    min_abund: u32,
    rec: &mut ProgressRecord,
    raws_scanned: &mut u64,
) -> Option<usize> {
    let nraw = b.raws.len() as f64;
    let init_center = b.clusters[0]
        .center
        .expect("b_bud: cluster 0 has no center");

    // Redundancy accounting (observational only): the full min-p scan visits
    // every non-center raw across all clusters each call, yet at most one buds.
    // Recording the scan cost bounds the headroom an incremental min-p
    // structure (e.g. a p-ordered queue) could reclaim. Knowable up front, so
    // it stays correct across the function's several early returns.
    *raws_scanned = b
        .clusters
        .iter()
        .map(|bi| bi.raws.len().saturating_sub(1) as u64)
        .sum();

    // (cluster_idx, position_r, raw_index) for non-prior and prior minimums.
    let mut mini: Option<(usize, usize, usize)> = None;
    let mut mini_prior: Option<(usize, usize, usize)> = None;
    let mut min_p = b.raws[init_center].p;
    let mut min_p_prior = b.raws[init_center].p;
    let mut min_reads = b.raws[init_center].reads;
    let mut min_reads_prior = b.raws[init_center].reads;

    for ci in 0..b.clusters.len() {
        // r=1: skip position 0, which is the center of the cluster.
        for r in 1..b.clusters[ci].raws.len() {
            let raw_idx = b.clusters[ci].raws[r];
            let raw = &b.raws[raw_idx];

            if raw.reads < min_abund {
                continue;
            }
            let hamming = raw.comp.hamming;
            let lambda = raw.comp.lambda;

            if hamming < min_hamming {
                continue;
            }
            let fold_ok = min_fold <= 1.0
                || raw.reads as f64 >= min_fold * lambda * b.clusters[ci].reads as f64;
            if !fold_ok {
                continue;
            }

            // Non-prior minimum p-value.
            if raw.p < min_p || (raw.p == min_p && raw.reads > min_reads) {
                mini = Some((ci, r, raw_idx));
                min_p = raw.p;
                min_reads = raw.reads;
            }
            // Prior-sequence minimum p-value.
            if raw.prior
                && (raw.p < min_p_prior || (raw.p == min_p_prior && raw.reads > min_reads_prior))
            {
                mini_prior = Some((ci, r, raw_idx));
                min_p_prior = raw.p;
                min_reads_prior = raw.reads;
            }
        }
    }

    let p_a = min_p * nraw;
    let p_p = min_p_prior;

    // Abundance-based bud.
    if p_a < b.omega_a
        && let Some((ci, r, raw_idx)) = mini
    {
        // Capture pre-pop state.
        let expected = b.raws[raw_idx].comp.lambda * b.clusters[ci].reads as f64;
        let birth_comp = b.raws[raw_idx].comp.clone();
        let birth_fold = b.raws[raw_idx].reads as f64 / expected.max(f64::MIN_POSITIVE);
        let nraw_total = b.raws.len() as u32;

        b.bi_pop_raw(ci, r);

        let mut new_bi = Bi::new(nraw_total);
        new_bi.birth_type = BirthType::Abundance;
        new_bi.birth_from = ci as u32;
        new_bi.birth_pval = p_a;
        new_bi.birth_fold = birth_fold;
        new_bi.birth_e = expected;
        new_bi.birth_comp = birth_comp;

        let new_ci = b.add_cluster(new_bi);
        b.bi_add_raw(new_ci, raw_idx);
        b.assign_center(new_ci);

        rec_print!(
            rec,
            ", Division (naive): Raw {raw_idx} from Bi {ci}, pA={p_a:.2e}"
        );
        return Some(new_ci);
    }

    // Prior-based bud.
    if p_p < b.omega_p
        && let Some((ci, r, raw_idx)) = mini_prior
    {
        let expected = b.raws[raw_idx].comp.lambda * b.clusters[ci].reads as f64;
        let birth_comp = b.raws[raw_idx].comp.clone();
        let birth_fold = b.raws[raw_idx].reads as f64 / expected.max(f64::MIN_POSITIVE);
        let nraw_total = b.raws.len() as u32;

        b.bi_pop_raw(ci, r);

        let mut new_bi = Bi::new(nraw_total);
        new_bi.birth_type = BirthType::Prior;
        new_bi.birth_pval = p_p;
        new_bi.birth_fold = birth_fold;
        new_bi.birth_e = expected;
        new_bi.birth_comp = birth_comp;

        let new_ci = b.add_cluster(new_bi);
        b.bi_add_raw(new_ci, raw_idx);
        b.assign_center(new_ci);

        rec_print!(
            rec,
            ", Division (prior): Raw {raw_idx} from Bi {ci}, pP={p_p:.2e}"
        );
        return Some(new_ci);
    }

    let (raw_idx_str, reads, ci_str) = match mini {
        Some((ci, r, _)) => {
            let raw_idx = b.clusters[ci].raws[r];
            (raw_idx.to_string(), b.raws[raw_idx].reads, ci.to_string())
        }
        None => (
            init_center.to_string(),
            b.raws[init_center].reads,
            String::from("0"),
        ),
    };
    rec_print!(
        rec,
        ", No Division. Minimum pA={p_a:.2e} (Raw {raw_idx_str} w/ {reads} reads in Bi {ci_str})."
    );
    None
}

/// Incremental equivalent of [`b_bud`] (issue #85).
///
/// Instead of rescanning every non-center raw across all clusters, this combines
/// the per-cluster cached minima (`Bi::bud_min` / `bud_min_prior`) that
/// `b_p_update` maintains, seeded — exactly as the scan is — with cluster 0's
/// center. The combine is O(nclusters); the cache refresh rides along on the
/// p-update pass at no extra memory traffic. The abundance/prior significance
/// tests and the pop-into-new-cluster tail are byte-identical to [`b_bud`].
///
/// Correctness rests on the invariant (verified in issue #85) that between
/// consecutive bud calls a candidate raw's p or eligibility changes *iff* its
/// cluster was flagged `update_e` — the exact set `b_p_update` reprices and
/// re-caches. A debug-only cross-check asserts the combined selection equals the
/// serial scan every call.
///
/// `min_fold`/`min_hamming`/`min_abund` must match the values passed to
/// `b_p_update` (they define which members were cached as candidates).
/// `combine_len` receives the O(nclusters) combine cost, mirroring `b_bud`'s
/// `raws_scanned` out-param for the redundancy diagnostic.
#[cfg_attr(not(debug_assertions), allow(unused_variables))]
pub fn b_bud_incremental(
    b: &mut B,
    min_fold: f64,
    min_hamming: u32,
    min_abund: u32,
    rec: &mut ProgressRecord,
    combine_len: &mut u64,
) -> Option<usize> {
    let nraw = b.raws.len() as f64;
    let init_center = b.clusters[0]
        .center
        .expect("b_bud_incremental: cluster 0 has no center");

    *combine_len = b.clusters.len() as u64;

    // Seed with cluster 0's center, then combine per-cluster cached minima in
    // ascending cluster order with the same strict replacement as the scan
    // (keeps the lowest cluster index on a full (p, reads) tie; each cluster's
    // cache already resolved the lowest position within it).
    let mut mini: Option<(usize, usize, usize)> = None;
    let mut mini_prior: Option<(usize, usize, usize)> = None;
    let mut min_p = b.raws[init_center].p;
    let mut min_p_prior = b.raws[init_center].p;
    let mut min_reads = b.raws[init_center].reads;
    let mut min_reads_prior = b.raws[init_center].reads;

    for (ci, bi) in b.clusters.iter().enumerate() {
        if let Some(c) = bi.bud_min
            && (c.p < min_p || (c.p == min_p && c.reads > min_reads))
        {
            mini = Some((ci, c.r, c.raw_idx));
            min_p = c.p;
            min_reads = c.reads;
        }
        if let Some(c) = bi.bud_min_prior
            && (c.p < min_p_prior || (c.p == min_p_prior && c.reads > min_reads_prior))
        {
            mini_prior = Some((ci, c.r, c.raw_idx));
            min_p_prior = c.p;
            min_reads_prior = c.reads;
        }
    }

    // Debug guardrail: the incremental combine must match a full serial scan
    // exactly (same winners, same p/reads). Catches any cache-staleness bug the
    // update_e invariant would otherwise hide. Compiled out of release.
    #[cfg(debug_assertions)]
    {
        let (s_mini, s_min_p, s_min_reads, s_mini_prior, s_min_p_prior, s_min_reads_prior) =
            crate::pval::b_bud_scan_select(b, min_fold, min_hamming, min_abund);
        debug_assert_eq!(mini, s_mini, "b_bud_incremental: abundance mini mismatch");
        debug_assert_eq!(min_p.to_bits(), s_min_p.to_bits(), "min_p mismatch");
        debug_assert_eq!(min_reads, s_min_reads, "min_reads mismatch");
        debug_assert_eq!(mini_prior, s_mini_prior, "prior mini mismatch");
        debug_assert_eq!(
            min_p_prior.to_bits(),
            s_min_p_prior.to_bits(),
            "min_p_prior"
        );
        debug_assert_eq!(min_reads_prior, s_min_reads_prior, "min_reads_prior");
    }

    let p_a = min_p * nraw;
    let p_p = min_p_prior;

    // Abundance-based bud (tail identical to b_bud).
    if p_a < b.omega_a
        && let Some((ci, r, raw_idx)) = mini
    {
        let expected = b.raws[raw_idx].comp.lambda * b.clusters[ci].reads as f64;
        let birth_comp = b.raws[raw_idx].comp.clone();
        let birth_fold = b.raws[raw_idx].reads as f64 / expected.max(f64::MIN_POSITIVE);
        let nraw_total = b.raws.len() as u32;

        b.bi_pop_raw(ci, r);

        let mut new_bi = Bi::new(nraw_total);
        new_bi.birth_type = BirthType::Abundance;
        new_bi.birth_from = ci as u32;
        new_bi.birth_pval = p_a;
        new_bi.birth_fold = birth_fold;
        new_bi.birth_e = expected;
        new_bi.birth_comp = birth_comp;

        let new_ci = b.add_cluster(new_bi);
        b.bi_add_raw(new_ci, raw_idx);
        b.assign_center(new_ci);

        rec_print!(
            rec,
            ", Division (naive): Raw {raw_idx} from Bi {ci}, pA={p_a:.2e}"
        );
        return Some(new_ci);
    }

    // Prior-based bud (tail identical to b_bud).
    if p_p < b.omega_p
        && let Some((ci, r, raw_idx)) = mini_prior
    {
        let expected = b.raws[raw_idx].comp.lambda * b.clusters[ci].reads as f64;
        let birth_comp = b.raws[raw_idx].comp.clone();
        let birth_fold = b.raws[raw_idx].reads as f64 / expected.max(f64::MIN_POSITIVE);
        let nraw_total = b.raws.len() as u32;

        b.bi_pop_raw(ci, r);

        let mut new_bi = Bi::new(nraw_total);
        new_bi.birth_type = BirthType::Prior;
        new_bi.birth_pval = p_p;
        new_bi.birth_fold = birth_fold;
        new_bi.birth_e = expected;
        new_bi.birth_comp = birth_comp;

        let new_ci = b.add_cluster(new_bi);
        b.bi_add_raw(new_ci, raw_idx);
        b.assign_center(new_ci);

        rec_print!(
            rec,
            ", Division (prior): Raw {raw_idx} from Bi {ci}, pP={p_p:.2e}"
        );
        return Some(new_ci);
    }

    let (raw_idx_str, reads, ci_str) = match mini {
        Some((ci, r, _)) => {
            let raw_idx = b.clusters[ci].raws[r];
            (raw_idx.to_string(), b.raws[raw_idx].reads, ci.to_string())
        }
        None => (
            init_center.to_string(),
            b.raws[init_center].reads,
            String::from("0"),
        ),
    };
    rec_print!(
        rec,
        ", No Division. Minimum pA={p_a:.2e} (Raw {raw_idx_str} w/ {reads} reads in Bi {ci_str})."
    );
    None
}

#[cfg(test)]
mod reconcile_rule_tests {
    use super::*;

    /// A cluster created since the last call must enter as "changed" and never
    /// as "reads fell" (#139).
    ///
    /// This is the whole of the carry's new logic. `grow_to` seeds new clusters
    /// with `reads_used = 0`, and the two reconcile passes then read that value
    /// in opposite directions: A1 marks a cluster whose reads *fell* below
    /// `reads_used`, A2 folds any cluster whose reads *differ*. A bud cluster
    /// must hit A2 and miss A1 — if it hit A1 instead, its members would be
    /// queued for a rescan that the carry exists to avoid; if it missed A2, its
    /// comps would never be folded in and the map would be silently wrong.
    #[test]
    fn new_clusters_enter_as_changed_never_as_fallen() {
        let mut carry = ShuffleCarry::new();
        carry.grow_to(2);
        carry.reads_used[0] = 500;
        carry.reads_used[1] = 300;

        // Round two: cluster 0 lost reads to a new cluster 2.
        carry.grow_to(3);
        assert_eq!(carry.reads_used.len(), 3);
        assert_eq!(carry.reads_used[2], 0, "new cluster must look never-seen");
        assert_eq!(carry.dirty_cluster.len(), 3);
        assert_eq!(carry.reads_fell.len(), 3);

        // Any positive read count differs from 0 (A2 folds it) and is not below
        // 0 (A1 leaves it alone). `min_abund >= 1` guarantees positivity.
        let new_reads = 7u32;
        assert_ne!(new_reads, carry.reads_used[2], "A2 must see it as changed");
        assert!(
            new_reads >= carry.reads_used[2],
            "A1 must not see it as fallen"
        );
    }

    /// `reset` must force a rebuild without discarding the buffers.
    ///
    /// The no-carry arm relies on this being a complete return to the previous
    /// behaviour: if `built` survived a reset, a run with the carry disabled
    /// would silently skip builds and the A/B would compare an arm to itself —
    /// the exact failure mode that wasted two runs on #132 and #136.
    #[test]
    fn reset_clears_built_but_keeps_capacity() {
        let mut carry = ShuffleCarry::new();
        carry.grow_to(4);
        carry.built = true;
        let cap = carry.reads_used.capacity();
        carry.reset();
        assert!(!carry.built, "reset must force the next call to rebuild");
        assert_eq!(carry.reads_used.capacity(), cap, "buffers should survive");
    }

    /// Reference semantics: exactly what `best_from_cands_scored` does — ascending
    /// `ci`, strict `>`.
    fn reference_argmax(cands: &[(f64, u32)]) -> u32 {
        let mut sorted = cands.to_vec();
        sorted.sort_by_key(|&(_, ci)| ci);
        let mut best_e = f64::NEG_INFINITY;
        let mut best_ci = u32::MAX;
        for &(e, ci) in &sorted {
            if e > best_e {
                best_e = e;
                best_ci = ci;
            }
        }
        best_ci
    }

    /// Fold `beats` over the candidates in an arbitrary order and require the
    /// same winner as the reference.
    ///
    /// The arbitrary order is the point: the incremental reconcile visits only
    /// *changed* clusters, so it meets candidates in an order unrelated to `ci`,
    /// and an incumbent with a higher `ci` than a later candidate is routine.
    fn fold_beats(cands: &[(f64, u32)]) -> u32 {
        let mut e_cur = f64::NEG_INFINITY;
        let mut ci_cur = u32::MAX;
        for &(e, ci) in cands {
            if beats(e, e_cur, ci, ci_cur) {
                e_cur = e;
                ci_cur = ci;
            }
        }
        ci_cur
    }

    /// **Exact ties, in both orders.** This is the case no fixture in this repo
    /// reaches — `lambda × reads` collisions across clusters simply do not occur
    /// on them — so dropping the tie clause passes every end-to-end test,
    /// including the full-rescan invariant. It is caught only here.
    #[test]
    fn exact_ties_resolve_to_lowest_ci() {
        // Incumbent has the HIGHER ci and is met first: the tie must flip it.
        assert_eq!(fold_beats(&[(10.0, 7), (10.0, 3)]), 3);
        assert_eq!(reference_argmax(&[(10.0, 7), (10.0, 3)]), 3);
        // Incumbent has the LOWER ci: the tie must not flip it.
        assert_eq!(fold_beats(&[(10.0, 3), (10.0, 7)]), 3);
        assert_eq!(reference_argmax(&[(10.0, 3), (10.0, 7)]), 3);
        // Three-way tie, worst order.
        assert_eq!(fold_beats(&[(5.0, 9), (5.0, 4), (5.0, 6)]), 4);
        assert_eq!(reference_argmax(&[(5.0, 9), (5.0, 4), (5.0, 6)]), 4);
    }

    /// A tie produced the way production produces one: different `lambda` and
    /// `reads` whose product is bit-identical.
    #[test]
    fn ties_from_distinct_lambda_reads_products() {
        let a = (0.25_f64 * 400.0, 11u32); // 100.0
        let b = (0.5_f64 * 200.0, 4u32); // 100.0
        assert_eq!(
            a.0, b.0,
            "test precondition: products must be bit-identical"
        );
        assert_eq!(fold_beats(&[a, b]), 4);
        assert_eq!(fold_beats(&[b, a]), 4);
    }

    /// Order-independence on non-tied inputs, including negatives and zero.
    #[test]
    fn fold_matches_reference_in_any_order() {
        let cands = [(3.0, 5), (7.5, 2), (7.5, 9), (0.0, 1), (-2.0, 0), (7.5, 4)];
        let want = reference_argmax(&cands);
        assert_eq!(
            want, 2,
            "reference: highest score 7.5, lowest ci among ties"
        );
        let mut perm: Vec<_> = cands.to_vec();
        for rot in 0..cands.len() {
            perm.rotate_left(rot.min(1));
            assert_eq!(fold_beats(&perm), want, "rotation {rot} disagreed");
        }
        assert_eq!(fold_beats(&[(-2.0, 0)]), 0, "single candidate");
    }
}

#[cfg(test)]
mod compare_fold_tests {
    use super::*;
    use crate::containers::Raw;
    use crate::kmers::raw_assign_kmers;

    const K: usize = 5;

    /// A pool with enough variety that the screen shrouds some pairs, aligns
    /// others, and greedy locks a third group — all three branches of the
    /// folded loop have to be exercised or the test proves nothing.
    fn pool() -> Vec<Raw> {
        let base = b"ACGTACGTAGCTAGCTAAGGCCTTAGCTAGCTACGTACGTTTGACTGACAGCTTAAGGCCA";
        let mut raws = Vec::new();
        for (n, reads) in [
            (0usize, 500u32),
            (1, 200),
            (3, 40),
            (7, 9),
            (20, 3),
            (31, 1),
        ] {
            let mut seq = base.to_vec();
            // Mutate `n` positions so the pair's k-mer distance spans the range
            // from "identical" through "far past any cutoff".
            for p in 0..n {
                let idx = (p * 7 + 3) % seq.len();
                seq[idx] = match seq[idx] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
            let seq: Vec<u8> = seq.iter().map(|&b| crate::misc::nt_encode(b)).collect();
            let mut raw = Raw::new(seq, None, reads, false);
            raw_assign_kmers(&mut raw, K);
            raws.push(raw);
        }
        raws
    }

    fn params() -> AlignParams {
        AlignParams {
            backend: crate::nwalign::AlignBackend::Nw,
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
            kmer_size: K,
            band: 16,
            vectorized: true,
            gapless: true,
            batch_align: false,
        }
    }

    /// Centre the cluster on the *second* most abundant raw, not the first.
    /// Greedy mode skips raws whose reads exceed the centre's, so a pool
    /// centred on its own maximum can never exercise the skip branch — and the
    /// greedy arm would silently duplicate the non-greedy one.
    fn seeded() -> B {
        let mut b = B::new(pool(), 1e-40, 1e-4, false);
        b.clusters[0].center = Some(1);
        b
    }

    /// The reduction was folded into the store loop (#143). Its outputs are the
    /// denominators every `ns/comp` figure in the run log divides by, so they
    /// have to keep agreeing with the counters kept independently on `B`.
    #[test]
    fn folded_reduction_agrees_with_b_counters() {
        for greedy in [false, true] {
            let mut b = seeded();
            let err = vec![0.001f64; 16 * 41];
            let ct = b_compare_parallel(&mut b, 0, &err, 41, &params(), greedy, true);

            assert_eq!(
                ct.screened, b.nalign,
                "greedy={greedy}: screened must equal the alignments counted on B"
            );
            assert_eq!(
                ct.screened - ct.aligned,
                b.nshroud,
                "greedy={greedy}: screened minus aligned must equal shrouded"
            );
            assert_eq!(
                ct.stored,
                b.clusters[0].comp.len() as u64,
                "greedy={greedy}: stored must equal the comps actually pushed"
            );
            assert!(
                ct.screened <= b.raws.len() as u64,
                "greedy={greedy}: cannot screen more pairs than there are raws"
            );
            // Guard against a vacuous pass: the pool must actually drive every
            // branch of the folded loop, or these assertions prove nothing.
            assert!(ct.aligned > 0, "greedy={greedy}: no pair passed the screen");
            assert!(b.nshroud > 0, "greedy={greedy}: no pair was shrouded");
            assert!(ct.stored > 0, "greedy={greedy}: nothing was stored");
            if greedy {
                assert!(
                    ct.screened < b.raws.len() as u64,
                    "greedy mode must skip at least one raw, or the greedy arm \
                     is indistinguishable from the non-greedy one"
                );
            }
        }
    }

    /// The parallel path and the serial `b_compare` must remain interchangeable.
    /// The fold touched only the parallel one, so any divergence it introduced
    /// shows up here.
    #[test]
    fn parallel_matches_serial() {
        let err = vec![0.001f64; 16 * 41];
        for greedy in [false, true] {
            let mut par = seeded();
            b_compare_parallel(&mut par, 0, &err, 41, &params(), greedy, true);

            let mut ser = seeded();
            b_compare(
                &mut ser,
                0,
                &err,
                41,
                &params(),
                greedy,
                &mut ProgressRecord::disabled(),
            );

            assert_eq!(par.nalign, ser.nalign, "greedy={greedy}: nalign");
            assert_eq!(par.nshroud, ser.nshroud, "greedy={greedy}: nshroud");
            assert_eq!(
                par.clusters[0].comp.len(),
                ser.clusters[0].comp.len(),
                "greedy={greedy}: stored comp count"
            );
            for (p, s) in par.clusters[0].comp.iter().zip(ser.clusters[0].comp.iter()) {
                assert_eq!(p.index, s.index, "greedy={greedy}: comp index");
                assert_eq!(p.hamming, s.hamming, "greedy={greedy}: comp hamming");
                assert_eq!(
                    p.lambda.to_bits(),
                    s.lambda.to_bits(),
                    "greedy={greedy}: lambda"
                );
            }
        }
    }
}

#[cfg(test)]
mod batch_align_tests {
    use super::*;
    use crate::containers::Raw;
    use crate::kmers::raw_assign_kmers;
    use crate::nwalign::{AlignBackend, EndModel};

    const K: usize = 5;

    fn rng(st: &mut u64) -> u64 {
        *st ^= *st << 13;
        *st ^= *st >> 7;
        *st ^= *st << 17;
        *st
    }

    fn raw(seq: Vec<u8>, reads: u32, st: &mut u64) -> Raw {
        let qual: Vec<f64> = (0..seq.len())
            .map(|_| 20.0 + (rng(st) % 21) as f64)
            .collect();
        let mut r = Raw::new(seq, Some(&qual), reads, false);
        raw_assign_kmers(&mut r, K);
        r
    }

    /// A center plus variants covering every route through `b_compare_parallel`
    /// under `--batch-align`: 24 same-length indel variants (one full batch and
    /// an 8-pair batch), 5 one-shorter variants (below `MIN_BATCH`, single
    /// kernel), substitution-only variants (gapless shortcut) and unrelated
    /// sequences (shrouded).
    fn pool() -> Vec<Raw> {
        let mut st = 0x9E37_79B9_7F4A_7C15u64;
        let center: Vec<u8> = (0..150).map(|_| 1 + (rng(&mut st) % 4) as u8).collect();
        let sub = |s: &mut Vec<u8>, st: &mut u64| {
            let p = (rng(st) % s.len() as u64) as usize;
            s[p] = 1 + (s[p] % 4);
        };
        let mut raws = vec![raw(center.clone(), 10_000, &mut st)];
        for n in 0..24u32 {
            let mut s = center.clone();
            let d = 20 + (rng(&mut st) % 50) as usize;
            s.remove(d);
            let i = 80 + (rng(&mut st) % 50) as usize;
            s.insert(i, 1 + (rng(&mut st) % 4) as u8);
            sub(&mut s, &mut st);
            raws.push(raw(s, 500 - n, &mut st));
        }
        for n in 0..5u32 {
            let mut s = center.clone();
            s.remove(40 + 10 * n as usize);
            raws.push(raw(s, 300 - n, &mut st));
        }
        for n in 0..10u32 {
            let mut s = center.clone();
            for _ in 0..=n % 3 {
                sub(&mut s, &mut st);
            }
            raws.push(raw(s, 200 - n, &mut st));
        }
        for n in 0..5u32 {
            let s: Vec<u8> = (0..150).map(|_| 1 + (rng(&mut st) % 4) as u8).collect();
            raws.push(raw(s, 50 - n, &mut st));
        }
        raws
    }

    fn params(batch_align: bool) -> AlignParams {
        params_with(batch_align, true)
    }

    fn params_with(batch_align: bool, vectorized: bool) -> AlignParams {
        AlignParams {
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
            kmer_size: K,
            band: 16,
            vectorized,
            gapless: true,
            batch_align,
        }
    }

    /// Batched and per-pair comparisons must leave `B` in the same state, bit
    /// for bit.
    #[test]
    fn batch_align_matches_per_pair() {
        let raws = pool();
        let p = params(true);
        let mut buf = AlignBuffers::new();
        let deferred: Vec<usize> = (1..raws.len())
            .filter(|&r| {
                matches!(
                    sub_new_or_defer(&raws[0], &raws[r], &p, &mut buf, None),
                    SubOrDefer::Defer
                )
            })
            .map(|r| raws[r].seq.len())
            .collect();
        // Guard against a vacuous pass: both batch sizes and the single-kernel
        // fallback must actually be reached.
        assert_eq!(deferred.iter().filter(|&&l| l == 150).count(), 24);
        assert_eq!(deferred.iter().filter(|&&l| l == 149).count(), 5);

        let mut err = vec![0.0f64; 16 * 41];
        for (row, cells) in err.chunks_mut(41).enumerate() {
            let self_trans = row % 5 == 0;
            for (q, e) in cells.iter_mut().enumerate() {
                let x = 10f64.powf(-(q as f64) / 10.0);
                *e = if self_trans { 1.0 - x } else { x / 3.0 };
            }
        }
        for greedy in [false, true] {
            for measure in [false, true] {
                let run = |batch: bool| {
                    let mut b = B::new(pool(), 1e-40, 1e-4, true);
                    b.clusters[0].center = Some(0);
                    let ct =
                        b_compare_parallel(&mut b, 0, &err, 41, &params(batch), greedy, measure);
                    (b, ct)
                };
                let ((a, ca), (z, cz)) = (run(false), run(true));
                let tag = format!("greedy={greedy} measure={measure}");
                assert_eq!(ca.screened, cz.screened, "{tag}: screened");
                // Per-pass split (#337): absent without the flag; with it, the
                // pool's 24 same-length indel variants make one full batch and
                // one of 8, and its 5 one-shorter variants go one by one.
                assert!(ca.batch.is_none(), "{tag}: batch split without the flag");
                let bt = cz.batch.expect("batch split under --batch-align");
                assert_eq!((bt.deferred, bt.batches, bt.single), (29, 2, 5), "{tag}");
                assert!(bt.screen_pass > std::time::Duration::ZERO, "{tag}");
                assert!(bt.align_pass > std::time::Duration::ZERO, "{tag}");
                assert!(
                    bt.screen_pass + bt.prep + bt.align_pass <= cz.map,
                    "{tag}: passes exceed the map"
                );
                assert_eq!(ca.aligned, cz.aligned, "{tag}: aligned");
                // Attribution must mean the same thing in both modes (#337).
                for (mode, ct) in [("per-pair", &ca), ("batched", &cz)] {
                    let zero = std::time::Duration::ZERO;
                    if measure {
                        assert!(ct.screen > zero, "{tag} {mode}: screen unmeasured");
                        assert!(ct.dp > zero, "{tag} {mode}: dp unmeasured");
                        assert!(ct.post > zero, "{tag} {mode}: al2subs unmeasured");
                        assert!(ct.traceback > zero, "{tag} {mode}: traceback unmeasured");
                        assert!(ct.traceback <= ct.dp, "{tag} {mode}: traceback > dp");
                        assert!(
                            ct.screen + ct.dp + ct.post <= ct.busy,
                            "{tag} {mode}: parts exceed busy"
                        );
                    } else {
                        assert_eq!(ct.busy + ct.dp + ct.traceback, zero, "{tag} {mode}");
                    }
                }
                assert_eq!(a.nalign, z.nalign, "{tag}: nalign");
                assert_eq!(a.nshroud, z.nshroud, "{tag}: nshroud");
                assert_eq!(a.clusters[0].self_.to_bits(), z.clusters[0].self_.to_bits());
                assert_eq!(a.clusters[0].comp.len(), z.clusters[0].comp.len(), "{tag}");
                for (x, y) in a.clusters[0].comp.iter().zip(&z.clusters[0].comp) {
                    assert_eq!(x.index, y.index, "{tag}: index");
                    assert_eq!(x.hamming, y.hamming, "{tag}: hamming");
                    assert_eq!(x.lambda.to_bits(), y.lambda.to_bits(), "{tag}: lambda");
                }
                for (x, y) in a.raws.iter().zip(&z.raws) {
                    assert_eq!(x.comp.lambda.to_bits(), y.comp.lambda.to_bits(), "{tag}");
                    assert_eq!(x.comp.hamming, y.comp.hamming, "{tag}");
                }
                assert!(a.clusters[0].comp.len() > 30, "{tag}: too few comps stored");
            }
        }
    }

    /// `DADA2RS_FORCE_SCALAR` (#21) routes every pair to the scalar kernel, and
    /// must leave `B` exactly as the vectorized kernel does, batched or not.
    #[test]
    fn forced_scalar_matches_vectorized() {
        let raws = pool();
        let mut buf = AlignBuffers::new();
        // Guard against a vacuous pass: with the vectorized kernel off, the
        // batch path must defer nothing, i.e. every pair took the scalar route.
        let scalar = params_with(true, false);
        for r in 1..raws.len() {
            assert!(
                !matches!(
                    sub_new_or_defer(&raws[0], &raws[r], &scalar, &mut buf, None),
                    SubOrDefer::Defer
                ),
                "pair {r} deferred to the vectorized batch under forced scalar"
            );
        }
        let mut err = vec![0.0f64; 16 * 41];
        for (row, cells) in err.chunks_mut(41).enumerate() {
            let self_trans = row % 5 == 0;
            for (q, e) in cells.iter_mut().enumerate() {
                let x = 10f64.powf(-(q as f64) / 10.0);
                *e = if self_trans { 1.0 - x } else { x / 3.0 };
            }
        }
        let run = |p: AlignParams| {
            let mut b = B::new(pool(), 1e-40, 1e-4, true);
            b.clusters[0].center = Some(0);
            b_compare_parallel(&mut b, 0, &err, 41, &p, false, false);
            b
        };
        let a = run(params_with(false, true));
        for batch in [false, true] {
            let z = run(params_with(batch, false));
            let tag = format!("scalar batch={batch}");
            assert_eq!(a.nalign, z.nalign, "{tag}: nalign");
            assert_eq!(a.nshroud, z.nshroud, "{tag}: nshroud");
            assert_eq!(a.clusters[0].comp.len(), z.clusters[0].comp.len(), "{tag}");
            for (x, y) in a.clusters[0].comp.iter().zip(&z.clusters[0].comp) {
                assert_eq!(x.index, y.index, "{tag}: index");
                assert_eq!(x.hamming, y.hamming, "{tag}: hamming");
                assert_eq!(x.lambda.to_bits(), y.lambda.to_bits(), "{tag}: lambda");
            }
            for (x, y) in a.raws.iter().zip(&z.raws) {
                assert_eq!(x.comp.lambda.to_bits(), y.comp.lambda.to_bits(), "{tag}");
                assert_eq!(x.comp.hamming, y.comp.hamming, "{tag}");
            }
        }
        assert!(a.clusters[0].comp.len() > 30, "too few comps stored");
    }
}
