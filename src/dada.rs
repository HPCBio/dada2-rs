//! Core DADA2 algorithm — Rcpp-free entry points.
//!
//! Ports the logic from `Rmain.cpp`, stripping all R/Rcpp bindings:
//!
//! - `dada_uniques`: validates input, constructs `Raw` objects, runs DADA,
//!   computes final p-values, and returns a `DadaResult`.
//! - `run_dada`: the inner algorithm loop (initial compare → bud/shuffle
//!   iterations → p-value updates).
//!
//! ## Removed from the C++ original
//! - `SSE`/`X64` SIMD dispatch — LLVM auto-vectorises scalar loops.
//! - `Rcpp::checkUserInterrupt()` — no R event loop.
//! - `b_make_*` output formatters — those produced R data frames; callers
//!   should build their own output from `DadaResult`.
//! - `final_consensus` — kept in `DadaParams` for future use but currently
//!   has no effect (mirrors C++ where it is passed through but unused in the
//!   loop itself).

use rayon::prelude::*;

use crate::cluster::{
    CandIndex, ShuffleCarry, b_bud_incremental, b_compare, b_compare_parallel, b_shuffle_converge,
    index_add_cluster,
};
use crate::containers::{B, BirthType, Raw, Sub};
use crate::error::{
    BirthSubRecord, ClusterStats, birth_sub_records, cluster_quality, cluster_stats,
    transition_counts,
};
use crate::kmers::{
    KMER_SIZE_MAX, KMER_SIZE_MIN, assign_kmer_order, assign_kmers_packed, raw_assign_kmers,
};
use crate::metrics::{MeasureLevel, RawCounters, RunMetrics, RunShape};
use crate::minimizers::{self, MINIMIZER_K_MAX, MINIMIZER_K_MIN, MINIMIZER_W_MAX, MINIMIZER_W_MIN};
use crate::misc::nt_encode;
use crate::nwalign::ScreenBackend;
use crate::nwalign::{AlignBuffers, AlignParams, sub_new_with_buf};
use crate::progress::ProgressRecord;
use crate::pval::{b_p_update, calc_pA};
use crate::rec_print;
use std::sync::OnceLock;
use std::time::Duration;

/// Maximum shuffle iterations before giving up on convergence.
/// Matches C++ `MAX_SHUFFLE`.
const MAX_SHUFFLE: usize = 10;

/// Maximum accepted sequence length (buffer guard from C++ `SEQLEN`).
const SEQLEN: usize = 9999;

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// All tuning parameters for the DADA2 algorithm.
///
/// `Clone` so `dada_uniques_cached` can hand `run_dada` a copy carrying an
/// error matrix extended to cover the data's quality range (issue #102) without
/// forcing every caller to build one.
#[derive(Clone)]
pub struct DadaParams {
    /// Alignment parameters (method selection, scoring, band).
    pub align: AlignParams,
    /// Flat row-major error rate matrix with shape 16 × `err_ncol`.
    /// Row `r * 16 + q` holds the error probability for transition `r` at
    /// quality score `q`, where transitions are indexed as ref_nt*4 + query_nt.
    pub err_mat: Vec<f64>,
    /// Number of quality-score columns in `err_mat`.
    pub err_ncol: usize,
    /// Significance threshold for abundance-based cluster splitting.
    pub omega_a: f64,
    /// Significance threshold for prior-sequence splitting.
    pub omega_p: f64,
    /// Per-raw p-value threshold below which a raw is not corrected to its
    /// cluster center (maps to `NA` in the read-to-cluster assignment).
    pub omega_c: f64,
    /// Apply singleton detection (detect_singletons in C++).
    pub detect_singletons: bool,
    /// Maximum number of clusters. `0` means unlimited (use `nraw`).
    pub max_clust: usize,
    /// Minimum fold-enrichment above expected for a raw to bud a new cluster.
    pub min_fold: f64,
    /// Minimum Hamming distance for a raw to bud a new cluster.
    pub min_hamming: u32,
    /// Minimum read abundance for a raw to bud a new cluster.
    pub min_abund: u32,
    /// Whether quality scores are available and should be used.
    pub use_quals: bool,
    /// Reserved for future use (matches C++ `final_consensus` parameter).
    #[allow(dead_code)]
    pub final_consensus: bool,
    /// Use Rayon for parallel comparisons.
    pub multithread: bool,
    /// Write progress to stderr.
    pub verbose: bool,
    /// Sample label prefixed to each bud-round progress record.
    ///
    /// Set only when samples are denoised concurrently. With a single
    /// `run_dada` in flight there is nothing to disambiguate, so the records
    /// stay byte-identical to the R output they were ported from (#172).
    pub progress_tag: Option<String>,
    /// How much instrumentation to collect, independent of `verbose`.
    ///
    /// `verbose` decides what is *printed*; this decides what is *measured*.
    /// They are separate because [`MeasureLevel::Attribution`] costs 2-4
    /// `Instant::now()` calls per comparison, so `--metrics-json` can collect
    /// the free tier on a production run without paying for it (issue #162).
    pub measure: MeasureLevel,
    /// Greedy mode: lock Raws whose expected abundance already exceeds observed.
    pub greedy: bool,
    /// Compute auxiliary outputs (R DADA2 parity: `$clustering`, `$birth_subs`,
    /// `$subqual`, `$clusterquals`).
    ///
    /// When `true`, `dada_uniques` runs an extra final-subs alignment pass to
    /// produce per-cluster substitution stats (n0/n1/nunq/birth_qave/post-hoc
    /// p-value), per-cluster mean quality at each position, per-cluster birth
    /// substitution records, and a 16 × `err_ncol` transition-by-quality
    /// matrix. Defaults to `false` — the pass costs roughly one alignment per
    /// raw against its cluster center.
    pub aux_outputs: bool,
    /// Tabulate indel events against final centres (issue #291). Shares the
    /// final-subs pass with `aux_outputs`; does not change the partition.
    pub indel_events: bool,
    /// Experimental indel-aware λ (issue #291). `None` is R DADA2.
    pub indel_model: Option<std::sync::Arc<crate::indel_model::IndelModel>>,
    /// Find each final cluster's nearest other cluster (issue #306), for the
    /// ASV lineage fields of the `dada` outputs. Off for internal callers
    /// such as `learn-errors`, which denoise repeatedly and discard it.
    pub lineage: bool,
    /// How clusters are formed (issue #323). `Divisive` is R DADA2.
    pub partition: Partition,
    /// The test that makes a unique a new center under
    /// [`Partition::SinglePass`] (issue #323). Unused under `Divisive`.
    pub birth_rule: BirthRule,
    /// Under [`Partition::SinglePass`], one DADA2 shuffle after the pass
    /// (issue #323): each non-centre raw moves once to the cluster with the
    /// most expected reads, priced against cluster reads as in `dada`.
    pub reassign: bool,
    /// Whether `err_mat` holds an error model. `false` only under
    /// `--birth-rule unoise` run without `--error-model` (#349): `err_mat` is
    /// then empty, no λ is computed, and the λ-derived outputs (member λ and
    /// p-values, cluster p-values) are `None`. `err_ncol` is then the data's
    /// quality-column count, which sizes the transition counts.
    pub err_model: bool,
}

/// How `run_dada` forms clusters (issue #323).
///
/// `Divisive` is DADA2's algorithm: split one new center at a time, then
/// reshuffle and reprice before the next split. `SinglePass` is an
/// experimental UNOISE-like alternative: one pass over the uniques in
/// decreasing abundance, each becoming a center or joining its best existing
/// one. Single pass keeps every comparison, so it is not a speed change; #323
/// measured the most it can save at 0.4–31% of denoising time.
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
pub enum Partition {
    /// R DADA2's divisive partitioning, the default.
    #[default]
    Divisive,
    /// Experimental single pass in decreasing abundance (issue #323).
    SinglePass,
}

/// The birth test under [`Partition::SinglePass`] (issue #323).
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
pub enum BirthRule {
    /// DADA2's abundance p-value against the learned error model.
    #[default]
    Pvalue,
    /// UNOISE3's fixed abundance-skew rule, β(d) = 1/2^(αd+1); the control
    /// arm for the error model.
    Unoise,
}

/// The denoising options R exposes through `setDadaOpt`.
///
/// No `Default`: `dada` and `learn-errors` disagree on `OMEGA_C` (1e-40 vs 0,
/// as in R), so each caller states its own values.
#[derive(Clone, Copy, Debug)]
pub struct DenoiseOpts {
    pub omega_a: f64,
    pub omega_c: f64,
    pub omega_p: f64,
    pub detect_singletons: bool,
    pub max_clust: usize,
    pub min_fold: f64,
    pub min_hamming: u32,
    pub min_abund: u32,
    pub use_quals: bool,
    pub greedy: bool,
}

impl DadaParams {
    /// Parameters for one run on `threads` threads, with untagged progress and
    /// no aux outputs; set `progress_tag` or `aux_outputs` afterwards if needed.
    pub fn new(
        align: AlignParams,
        err_mat: Vec<f64>,
        err_ncol: usize,
        opts: DenoiseOpts,
        threads: usize,
        verbose: bool,
        measure: MeasureLevel,
    ) -> Self {
        let DenoiseOpts {
            omega_a,
            omega_c,
            omega_p,
            detect_singletons,
            max_clust,
            min_fold,
            min_hamming,
            min_abund,
            use_quals,
            greedy,
        } = opts;
        DadaParams {
            align,
            err_mat,
            err_ncol,
            omega_a,
            omega_p,
            omega_c,
            detect_singletons,
            max_clust,
            min_fold,
            min_hamming,
            min_abund,
            use_quals,
            final_consensus: false,
            multithread: threads > 1,
            verbose,
            progress_tag: None,
            measure,
            greedy,
            aux_outputs: false,
            indel_events: false,
            lineage: false,
            indel_model: None,
            partition: Partition::Divisive,
            birth_rule: BirthRule::Pvalue,
            reassign: false,
            err_model: true,
        }
    }
}

/// A single unique sequence with its abundance, optional quality profile,
/// and prior flag.
pub struct RawInput {
    /// ASCII nucleotide sequence (A/C/G/T/N, upper or lower case).
    pub seq: String,
    /// Number of reads with this exact sequence.
    pub abundance: u32,
    /// When `true`, this sequence is presumed genuine regardless of p-value.
    pub prior: bool,
    /// Per-position *integer* Phred quality SUM over the reads in this unique
    /// (deferred division, issue #23). Must have the same length as `seq` when
    /// present; `None` when quality data is unavailable.
    ///
    /// We store the integer sum rather than the f64 mean for compactness: 4
    /// bytes/position instead of 8, which roughly halves the dominant resident
    /// field across all samples held in memory. The mean Phred the rest of the
    /// pipeline consumes is recovered on demand via [`RawInput::mean_quals`] as
    /// `sum / abundance`.
    ///
    /// This is bit-identical to storing the f64 mean: the sum is exact, and
    /// `abundance` is the per-position read count for every covered position
    /// because dereplication groups by exact full-sequence identity (all reads
    /// in a unique are byte-identical → identical length → full coverage). If
    /// approximate/length-collapsing dereplication is ever introduced, this
    /// representation must carry per-position counts too.
    pub quals: Option<Vec<u32>>,
}

/// A cluster's nearest other final cluster (issue #306): substitutions and
/// internal indel events between the two centres; end overhangs are not
/// counted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Nearest {
    pub cluster: u32,
    pub hamming: u32,
    pub indels: u32,
}

/// Per-cluster summary produced by `dada_uniques`.
pub struct ClusterSummary {
    /// Integer-encoded representative (center) sequence.
    pub sequence: Vec<u8>,
    /// Reads of every member (`Bi::reads`), the quantity `lambda` scales in the
    /// abundance p-value. Not the reported abundance: see `abundance`.
    pub reads: u32,
    /// Reads of the members with `correct == true`, i.e. those `map` assigns
    /// here. R's `clustering$abundance` (`b_make_clustering_df`, error.cpp:57);
    /// the reported ASV abundance (#204).
    pub abundance: u32,
    /// Indices (into the input `RawInput` slice) of member Raws.
    pub members: Vec<usize>,
    /// Hamming distance to the cluster center for each entry in `members`
    /// (parallel slice; same length as `members`).
    pub member_hammings: Vec<u32>,
    /// Per-member λ (transition-probability product against the center);
    /// `None` without an error model.
    pub member_lambdas: Vec<Option<f64>>,
    /// Per-member final abundance p-value; `None` without an error model.
    pub member_pvals: Vec<Option<f64>>,
    pub birth_type: BirthType,
    /// Index of the parent cluster that this one was split from.
    pub birth_from: u32,
    /// Bonferroni-corrected p-value that triggered this cluster's creation.
    pub birth_pval: f64,
    /// Fold-enrichment above expectation at birth.
    pub birth_fold: f64,
    /// Expected read count at the time of birth.
    pub birth_e: f64,
    /// Hamming distance from this cluster's center to its birth-parent's
    /// center at the time of budding (0 for the initial cluster).
    pub birth_hamming: u32,
    /// Reads of the `correct` members with no substitutions against the
    /// center: R's `clustering$n0`. `merge-pairs` uses it to pick the strand
    /// at an overlap mismatch (#386).
    pub n0: u32,
    /// The nearest other final cluster; `Some` only with
    /// `DadaParams::lineage` and at least two clusters.
    pub nearest: Option<Nearest>,
}

/// R DADA2 parity outputs computed when `DadaParams::aux_outputs` is set.
///
/// Mirrors the additional fields R's `dada()` returns alongside its main
/// clustering result: `$clustering`, `$birth_subs`, `$subqual`, `$clusterquals`.
pub struct DadaAux {
    /// Per-cluster summary stats (R `$clustering`): n0, n1, nunq, birth_qave,
    /// post-hoc abundance p-value.
    pub cluster_stats: Vec<ClusterStats>,
    /// Per-cluster read-weighted mean quality at each reference position
    /// (R `$clusterquals`). Outer length = nclust, inner length = `cluster_quality_maxlen`.
    /// Positions outside the cluster center or with no covering reads are NaN.
    pub cluster_quality: Vec<Vec<f64>>,
    /// Maximum reference length used to size each `cluster_quality` row.
    pub cluster_quality_maxlen: usize,
    /// Per-substitution records from each cluster's birth alignment
    /// (R `$birth_subs`).
    pub birth_subs: Vec<BirthSubRecord>,
    /// Flat row-major 16 × `transitions_ncol` transition-by-quality count
    /// matrix (R `$subqual`). `result[t*ncol + q]` = reads with transition `t`
    /// (ref_nt*4 + query_nt) at quality `q`.
    pub transitions: Vec<u32>,
    /// Number of quality columns in `transitions` (1 when no quals were used).
    pub transitions_ncol: usize,
}

/// Output of `dada_uniques`.
pub struct DadaResult {
    /// One entry per cluster, in cluster order (cluster 0 is the initial
    /// catch-all; clusters 1+ are buds).
    pub clusters: Vec<ClusterSummary>,
    /// For each input Raw (in input order), the index of the cluster it maps
    /// to.  `None` means the Raw's final p-value fell below `omega_c` and it
    /// was not corrected to any center.
    pub map: Vec<Option<usize>>,
    /// Final abundance p-value for each input Raw (in input order); `None`
    /// without an error model.
    #[allow(dead_code)]
    pub pvals: Vec<Option<f64>>,
    /// Total pairwise alignments performed.
    pub nalign: u64,
    /// Comparisons screened out by k-mer distance.
    pub nshroud: u64,
    /// Auxiliary R-DADA2-parity outputs. `Some` only when
    /// `DadaParams::aux_outputs` was true.
    pub aux: Option<DadaAux>,
    /// Bonferroni divisor used in the abundance p-value test
    /// (`p_a = min_p * nraw`); equals the unique-input count. Constant across
    /// all births in this run. Lets a consumer recover the abundance-scale
    /// p-value of a `Prior`-born cluster as `birth_pval * nraw`.
    pub nraw: u32,
    /// `omega_a` / `omega_p` thresholds in force for this run, echoed so the
    /// trace/consumer can compare against the exact values used rather than a
    /// presumed default.
    pub omega_a: f64,
    pub omega_p: f64,
    /// Instrumentation from this invocation, when `DadaParams::measure` asked
    /// for any. Reaches the user through `--metrics-json`; nothing serializes
    /// it into a subcommand's own output (issue #162).
    pub metrics: Option<RunMetrics>,
    /// Indel events and rate tables. `Some` only when
    /// `DadaParams::indel_events` was true.
    pub indels: Option<crate::indel_events::IndelReport>,
    /// Quality columns the error matrix was widened to when the inputs ran past
    /// it ([`extend_err_for_quals`]); `None` when the model covered the data.
    pub err_extended_ncol: Option<usize>,
}

// ---------------------------------------------------------------------------
// dada_uniques
// ---------------------------------------------------------------------------

/// Validate inputs, construct `Raw` objects, run DADA, compute final
/// p-values, and return a `DadaResult`.
///
/// Equivalent to the logic in C++ `dada_uniques`, minus the Rcpp layer and
/// the R-specific output formatters.
pub fn dada_uniques(inputs: &[RawInput], params: &DadaParams) -> Result<DadaResult, String> {
    let (result, _raws) = dada_uniques_cached(inputs, None, params)?;
    Ok(result)
}

/// Variant of [`dada_uniques`] that accepts a pre-built `Vec<Raw>` (with
/// k-mer vectors already populated) via `cached` to skip per-iteration
/// setup. Returns the `Vec<Raw>` alongside the result so it can be fed back
/// into the next call.
///
/// Pass `None` on the first call; pass `Some(raws)` returned from a prior
/// call on subsequent iterations. The caller is responsible for ensuring
/// `inputs` hasn't changed between calls (we do not re-validate the seq
/// bytes when a cache is reused — only the mutable iteration state is
/// reset).
///
/// Used by `learn_errors` to avoid re-encoding sequences and rebuilding
/// k-mer vectors on every self-consistency iteration.
pub fn dada_uniques_cached(
    inputs: &[RawInput],
    cached: Option<Vec<Raw>>,
    params: &DadaParams,
) -> Result<(DadaResult, Vec<Raw>), String> {
    // ---- Input validation ----
    let nraw = inputs.len();
    if nraw == 0 {
        return Err("Zero input sequences.".into());
    }
    let maxlen = inputs.iter().map(|r| r.seq.len()).max().unwrap_or(0);
    let minlen = inputs.iter().map(|r| r.seq.len()).min().unwrap_or(0);

    if maxlen >= SEQLEN {
        return Err(format!(
            "Input sequences exceed the maximum allowed length ({SEQLEN})."
        ));
    }
    let k = params.align.kmer_size;
    if !(KMER_SIZE_MIN..=KMER_SIZE_MAX).contains(&k) {
        return Err(format!(
            "kmer_size {k} out of supported range ({KMER_SIZE_MIN}..={KMER_SIZE_MAX})."
        ));
    }
    if minlen <= k {
        return Err(format!(
            "All input sequences must be longer than the k-mer size ({k})."
        ));
    }
    if params.align.screen_backend == ScreenBackend::Minimizer {
        let (mk, mw) = (params.align.minimizer_k, params.align.minimizer_w);
        if !(MINIMIZER_K_MIN..=MINIMIZER_K_MAX).contains(&mk) {
            return Err(format!(
                "minimizer_k {mk} out of supported range ({MINIMIZER_K_MIN}..={MINIMIZER_K_MAX})."
            ));
        }
        if !(MINIMIZER_W_MIN..=MINIMIZER_W_MAX).contains(&mw) {
            return Err(format!(
                "minimizer_w {mw} out of supported range ({MINIMIZER_W_MIN}..={MINIMIZER_W_MAX})."
            ));
        }
        // Not an error: a sequence shorter than one full window gets an empty
        // sketch, and `screen_dist_minimizer` deliberately fails *open* on it
        // (aligns rather than screens out). That is correct but silent, so say
        // so once here rather than letting an unexplained loss of screening
        // efficiency look like a performance bug.
        if minlen < mk + mw - 1 && params.verbose {
            eprintln!(
                "[dada] warning: shortest input is {minlen} nt, below the minimizer \
                 window ({} nt for k={mk}, w={mw}); those sequences bypass the screen \
                 and are always aligned",
                mk + mw - 1
            );
        }
    }
    // Reject non-ACGT here rather than in the inner loop (issue #101). `N` in
    // particular is a user error with a known remedy — DADA2's workflow requires
    // `maxN=0` — so it deserves the same treatment as the other input problems
    // above, not a panic from a rayon worker inside `compute_lambda` that names
    // neither the sample nor the sequence. `U` is accepted because `nt_encode`
    // folds it to `T`; everything else (including `N` and `-`) has no transition
    // row in the error matrix and cannot be scored.
    for (i, inp) in inputs.iter().enumerate() {
        if let Some(off) = inp.seq.bytes().position(|b| {
            !matches!(
                b,
                b'A' | b'C' | b'G' | b'T' | b'U' | b'a' | b'c' | b'g' | b't' | b'u'
            )
        }) {
            let ch = inp.seq.as_bytes()[off] as char;
            return Err(format!(
                "Sequence {i} contains a non-ACGT base {ch:?} at position {off} \
                 (0-based). DADA2 cannot assign an error rate to it. Filter the \
                 reads first — `filter-and-trim --max-n 0` removes reads \
                 containing N, as R DADA2's workflow requires."
            ));
        }
    }
    let unoise_rule =
        params.partition == Partition::SinglePass && params.birth_rule == BirthRule::Unoise;
    if !(params.err_model || unoise_rule) {
        return Err(
            "an error model is required unless the partition is single-pass with the UNOISE \
             birth rule"
                .to_string(),
        );
    }
    if params.err_model && params.err_mat.len() != 16 * params.err_ncol {
        return Err(format!(
            "Error matrix length {} does not match 16 × {} = {}.",
            params.err_mat.len(),
            params.err_ncol,
            16 * params.err_ncol
        ));
    }
    let has_quals = inputs.iter().any(|r| r.quals.is_some());
    if has_quals {
        for (i, inp) in inputs.iter().enumerate() {
            match &inp.quals {
                Some(q) if q.len() != inp.seq.len() => {
                    return Err(format!(
                        "Sequence {i}: quality length {} does not match sequence length {}.",
                        q.len(),
                        inp.seq.len()
                    ));
                }
                _ => {}
            }
        }
    }

    // ---- Extend the error model if the data has higher quality than it covers ----
    let extended_err = if has_quals && params.err_model && params.err_ncol > 0 {
        extend_err_for_quals(inputs, &params.err_mat, params.err_ncol)
    } else {
        None
    };
    let err_extended_ncol = extended_err.as_ref().map(|&(_, ncol)| ncol);
    // Owned params only when the matrix had to grow, so the common path keeps
    // borrowing the caller's and copies nothing. Without a model there is no
    // matrix: `err_ncol` only sizes the transition counts, so it covers the
    // data's qualities.
    let owned_params: Option<DadaParams> = if params.err_model {
        extended_err.map(|(err_mat, err_ncol)| DadaParams {
            err_mat,
            err_ncol,
            ..params.clone()
        })
    } else {
        Some(DadaParams {
            err_mat: Vec::new(),
            err_ncol: if has_quals { max_qual(inputs) + 1 } else { 1 },
            ..params.clone()
        })
    };
    let params: &DadaParams = owned_params.as_ref().unwrap_or(params);

    // ---- Build or reset Raw objects ----
    let raws: Vec<Raw> = match cached {
        Some(mut raws) if raws.len() == nraw => {
            // Reuse path: reset per-iteration mutable state only. seq/qual/
            // kmer vectors persist across iterations.
            for raw in &mut raws {
                raw.reset_for_iteration();
            }
            raws
        }
        _ => {
            // Fresh build: encode sequences and populate k-mer vectors.
            let mut raws: Vec<Raw> = inputs
                .iter()
                .enumerate()
                .map(|(i, inp)| {
                    let seq: Vec<u8> = inp.seq.bytes().map(nt_encode).collect();
                    let qual = if has_quals {
                        inp.quals.as_deref()
                    } else {
                        None
                    };
                    let mut raw = Raw::from_qual_sums(seq, qual, inp.abundance, inp.prior);
                    raw.index = i as u32;
                    raw
                })
                .collect();

            if params.align.use_kmers {
                match params.align.screen_backend {
                    ScreenBackend::Kmer => assign_kmers_packed(&mut raws, k),
                    ScreenBackend::Minimizer => {
                        let (mk, mw) = (params.align.minimizer_k, params.align.minimizer_w);
                        for raw in &mut raws {
                            // `kord` is still needed: the gapless fast path in
                            // `raw_align_dp` keys off the k-order vector, not off
                            // the screen. `kmer8` is deliberately left `None` —
                            // building both screens would pay twice for one.
                            raw.minimizers = Some(minimizers::sketch(&raw.seq, mk, mw));
                            raw.kord = Some(assign_kmer_order(&raw.seq, k));
                            // ...except under audit, which compares the two
                            // screens pair-by-pair and therefore needs both.
                            if params.align.screen_audit {
                                raw_assign_kmers(raw, k);
                            }
                        }
                    }
                }
            }

            // Resident-footprint accounting for memory profiling (#32). Fires
            // once per fresh Raw build (not on learn-errors' cached-reuse
            // iterations). Per-Raw resident = seq + qual + the k-mer screen
            // vectors (kmer8 = 4^k bytes; kord = (len-k+1)×2 bytes). The u16
            // k-mer frequency vector is no longer stored (#32). In pooled mode
            // this is the whole resident set; in pseudo/per-sample it is one
            // sample's share — multiply by `--sample-jobs` for the peak.
            if params.verbose {
                let nr = raws.len();
                let (mut kmer_b, mut seq_b) = (0usize, 0usize);
                for r in &raws {
                    kmer_b += r.kmer8.as_ref().map_or(0, |v| v.resident_bytes())
                        + r.minimizers.as_ref().map_or(0, |m| m.resident_bytes())
                        + r.kord.as_ref().map_or(0, |v| v.len() * 2);
                    seq_b += r.seq.len() + r.qual.as_ref().map_or(0, |q| q.len());
                }
                let mb = |b: usize| b as f64 / (1024.0 * 1024.0);
                let screen_repr = match params.align.screen_backend {
                    ScreenBackend::Minimizer => format!(
                        "minimizer sketch k={}/w={}",
                        params.align.minimizer_k, params.align.minimizer_w
                    ),
                    ScreenBackend::Kmer if k >= crate::kmers::SPARSE_KMER_MIN => {
                        "sparse #43".to_string()
                    }
                    ScreenBackend::Kmer => "dense".to_string(),
                };
                eprintln!(
                    "[dada] resident Raw footprint: {nr} raws, seq+qual {:.1} MB, \
                     screen vectors {:.1} MB ({:.0} B/raw) [kord k={k}; screen {screen_repr}; \
                     u16 k-mer freq not stored, #32]",
                    mb(seq_b),
                    mb(kmer_b),
                    if nr > 0 {
                        kmer_b as f64 / nr as f64
                    } else {
                        0.0
                    },
                );

                if let Some(occ) = screen_occupancy(&raws, params, None) {
                    print_screen_occupancy(&occ, nr);
                }
            }
            raws
        }
    };

    // ---- Run core algorithm ----
    let mut b = run_dada(raws, params);

    if params.align.screen_audit {
        // Counters are process-global, so with `--sample-jobs > 1` this is a
        // cumulative snapshot across every sample denoised so far rather than
        // this sample's own figures. Intended for a single pooled run.
        eprintln!("{}", crate::minimizers::audit::summary().report());
        let (hits, tot) = (
            crate::nwalign::GAPLESS_HITS.load(std::sync::atomic::Ordering::Relaxed),
            crate::nwalign::GAPLESS_TOTAL.load(std::sync::atomic::Ordering::Relaxed),
        );
        eprintln!(
            "[screen-audit] gapless shortcut: {hits} / {tot} aligned pairs ({:.2}%)",
            100.0 * hits as f64 / tot.max(1) as f64
        );
    }

    // ---- Final per-raw p-value pass ----
    // Determines raw->correct, which controls the read-to-cluster map.
    // The UNOISE rule counts every member's reads, as UNOISE3 does: OMEGA_C is
    // DADA2's check and does not apply. Only its unassigned raws go uncounted.
    let unoise =
        params.partition == Partition::SinglePass && params.birth_rule == BirthRule::Unoise;
    // Without an error model (#349) there is no λ: `p` stays at its 1.0
    // placeholder, which nothing reads, and `pvals` reports none.
    let mut pvals: Vec<Option<f64>> = vec![params.err_model.then_some(0.0); nraw];
    for ci in 0..b.clusters.len() {
        let members: Vec<usize> = b.clusters[ci].raws.clone();
        let center_idx = b.clusters[ci].center;
        let ci_reads = b.clusters[ci].reads;
        for raw_idx in members {
            let is_center = Some(raw_idx) == center_idx;
            let (p, correct) = if is_center {
                (1.0, true)
            } else {
                let lambda = b.raws[raw_idx].comp.lambda;
                let p = if params.err_model {
                    calc_pA(b.raws[raw_idx].reads, lambda * ci_reads as f64, true)
                } else {
                    1.0
                };
                // The UNOISE rule's raws with no qualifying centre (#323).
                let unassigned = b.unassigned.get(raw_idx).copied().unwrap_or(false);
                let correct = !unassigned && (unoise || p >= params.omega_c);
                (p, correct)
            };
            b.raws[raw_idx].p = p;
            b.raws[raw_idx].correct = correct;
            pvals[b.raws[raw_idx].index as usize] = params.err_model.then_some(p);
        }
    }

    // ---- Build map ----
    let mut map: Vec<Option<usize>> = vec![None; nraw];
    for ci in 0..b.clusters.len() {
        for &raw_idx in &b.clusters[ci].raws {
            if b.raws[raw_idx].correct {
                map[b.raws[raw_idx].index as usize] = Some(ci);
            }
        }
    }

    // The final-subs pass aligns every raw to its cluster center (R's
    // `FinalSubsParallel`), for aux outputs and indel events. n0 needs the same
    // alignments, for `correct` raws only: it reuses the pass when it ran.
    let final_subs = (params.aux_outputs || params.indel_events)
        .then(|| compute_final_subs(&b, &final_subs_align(params)));
    let n0s = match final_subs.as_deref() {
        Some(fs) => (0..b.clusters.len())
            .map(|ci| cluster_n0(&b, ci, fs))
            .collect(),
        None => compute_n0s(&b, &final_subs_align(params)),
    };
    debug_assert!(
        final_subs.is_none() || n0s == compute_n0s(&b, &final_subs_align(params)),
        "compute_n0s disagrees with the final-subs pass"
    );

    // ---- Build cluster summaries ----
    let nearest = params.lineage.then(|| nearest_clusters(&b, params));
    let clusters: Vec<ClusterSummary> = b
        .clusters
        .iter()
        .enumerate()
        .map(|(ci, bi)| {
            let members = bi.raws.clone();
            let mut member_hammings = Vec::with_capacity(members.len());
            let mut member_lambdas = Vec::with_capacity(members.len());
            let mut member_pvals = Vec::with_capacity(members.len());
            for &raw_idx in &members {
                member_hammings.push(b.raws[raw_idx].comp.hamming);
                let model = params.err_model;
                member_lambdas.push(model.then_some(b.raws[raw_idx].comp.lambda));
                member_pvals.push(model.then_some(b.raws[raw_idx].p));
            }
            let abundance = members
                .iter()
                .filter(|&&ri| b.raws[ri].correct)
                .map(|&ri| b.raws[ri].reads)
                .sum();
            let n0 = n0s[ci];
            ClusterSummary {
                sequence: bi.seq.clone(),
                reads: bi.reads,
                abundance,
                members,
                member_hammings,
                member_lambdas,
                member_pvals,
                birth_type: bi.birth_type.clone(),
                birth_from: bi.birth_from,
                birth_pval: bi.birth_pval,
                birth_fold: bi.birth_fold,
                birth_e: bi.birth_e,
                birth_hamming: bi.birth_comp.hamming,
                n0,
                nearest: nearest.as_ref().and_then(|n| n[ci]),
            }
        })
        .collect();

    // ---- Aux outputs (R DADA2 parity: $clustering, $birth_subs, $subqual,
    //      $clusterquals) ----
    let aux = params
        .aux_outputs
        .then(|| compute_aux(&b, params, final_subs.as_deref().unwrap(), has_quals));
    let indels = params.indel_events.then(|| {
        crate::indel_events::tabulate(&b, final_subs.as_deref().unwrap(), params.err_model)
    });

    // The abundance p-value's Bonferroni divisor is the unique count `b.raws`
    // used by the bud scan; it must equal the input count (no raws are dropped,
    // only reassigned between clusters). Locked here so the trace can record it.
    debug_assert_eq!(b.raws.len(), inputs.len(), "nraw divisor != input count");
    let result = DadaResult {
        clusters,
        map,
        pvals,
        nalign: b.nalign,
        nshroud: b.nshroud,
        aux,
        nraw: b.raws.len() as u32,
        omega_a: params.omega_a,
        omega_p: params.omega_p,
        metrics: b.metrics.take(),
        indels,
        err_extended_ncol,
    };

    // Reclaim Raws for the caller to pass back on the next iteration.
    Ok((result, std::mem::take(&mut b.raws)))
}

/// The highest per-position mean quality in `inputs`, the column index λ reads.
fn max_qual(inputs: &[RawInput]) -> usize {
    inputs
        .iter()
        .filter_map(|inp| {
            let q = inp.quals.as_ref()?;
            let c = inp.abundance.max(1) as f64;
            q.iter().map(|&s| (s as f64 / c).round() as usize).max()
        })
        .max()
        .unwrap_or(0)
}

/// The error matrix widened to cover the inputs' highest quality, or `None`
/// when it already does.
///
/// Mirrors R DADA2 (`dada.R:302-312`), which repeats the last column up to the
/// maximum observed quality rather than failing: a model learned on one run,
/// or on a `--nbases` subsample that missed the top quality bin, would
/// otherwise abort on data R processes fine. Without this the index runs off
/// the end of `err_mat` inside `compute_lambda` (issue #102).
///
/// Two deliberate departures from R:
///  - the warning is NOT verbose-gated. R extends silently by default;
///    extrapolated error rates shift low-abundance calls, so a run that does
///    it should say so.
///  - `qmax` uses `round`, matching what our own indexing does
///    (`Raw::from_qual_sums`) and what `learn_errors::detect_nq` sizes the
///    matrix with. R uses `ceiling` (`dada.R:290`), but adopting that here
///    would fire on the STANDARD workflow: a mean of 39.4 rounds to 39, so
///    detect_nq produces nq=40, while ceiling gives qmax=40 >= 40 and would
///    extend a matrix that already covers the data. The trigger has to match
///    the index that can actually overflow.
fn extend_err_for_quals(
    inputs: &[RawInput],
    err_mat: &[f64],
    err_ncol: usize,
) -> Option<(Vec<f64>, usize)> {
    let qmax = max_qual(inputs);
    if qmax < err_ncol {
        return None;
    }
    let new_ncol = qmax + 1;
    let mut ext = vec![0.0f64; 16 * new_ncol];
    for t in 0..16 {
        let row = &err_mat[t * err_ncol..(t + 1) * err_ncol];
        ext[t * new_ncol..t * new_ncol + err_ncol].copy_from_slice(row);
        // Repeat the last learned column across the new ones.
        let last = row[err_ncol - 1];
        for q in err_ncol..new_ncol {
            ext[t * new_ncol + q] = last;
        }
    }
    eprintln!(
        "dada2-rs: warning: input has quality up to Q{qmax} but the error \
         model covers Q0-Q{}. Extending the model by repeating its last \
         column (Q{}) for Q{}-Q{qmax}. Rates for the extended columns are \
         extrapolated, not learned; re-run learn-errors on this data to \
         avoid it.",
        err_ncol - 1,
        err_ncol - 1,
        err_ncol,
    );
    Some((ext, new_ncol))
}

// ---------------------------------------------------------------------------
// Aux-output computation
// ---------------------------------------------------------------------------

/// Final-subs alignment params: the k-mer screen disabled
/// (`use_kmers=false, kdist_cutoff=1.0`) so every comparison produces a Sub.
/// Each final cluster's nearest other cluster (issue #306). A k-mer screen
/// (k = 5) picks the closest few centres; one alignment each counts the
/// substitutions and internal indel events, and the fewest edits wins (ties to
/// the earlier cluster). A few alignments per cluster, after denoising.
fn nearest_clusters(b: &B, params: &DadaParams) -> Vec<Option<Nearest>> {
    const K: usize = 5;
    const CANDIDATES: usize = 3;
    let n = b.clusters.len();
    if n < 2 {
        return vec![None; n];
    }
    let centres: Vec<usize> = b
        .clusters
        .iter()
        .map(|bi| bi.center.expect("final clusters have centres"))
        .collect();
    let kv: Vec<Vec<u16>> = centres
        .par_iter()
        .map(|&r| crate::kmers::assign_kmer(&b.raws[r].seq, K))
        .collect();
    let align = final_subs_align(params);
    (0..n)
        .into_par_iter()
        .map_init(AlignBuffers::new, |buf, i| {
            let ri = &b.raws[centres[i]];
            let mut cand: Vec<(f64, usize)> = (0..n)
                .filter(|&j| j != i)
                .map(|j| {
                    let rj = &b.raws[centres[j]];
                    let d = crate::kmers::kmer_dist(&kv[i], ri.seq.len(), &kv[j], rj.seq.len(), K);
                    (d, j)
                })
                .collect();
            let m = CANDIDATES.min(cand.len());
            cand.select_nth_unstable_by(m - 1, |a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            cand.truncate(m);
            cand.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut best: Option<Nearest> = None;
            for &(_, j) in &cand {
                let rj = &b.raws[centres[j]];
                let Some(sub) = sub_new_with_buf(ri, rj, &align, buf) else {
                    continue;
                };
                let indels =
                    crate::indel_events::pair_events(&ri.seq, &rj.seq, None, None, &sub, None)
                        .iter()
                        .filter(|e| !e.terminal)
                        .count() as u32;
                let near = Nearest {
                    cluster: j as u32,
                    hamming: sub.nsubs() as u32,
                    indels,
                };
                let edits = |x: &Nearest| x.hamming + x.indels;
                if best.is_none_or(|b| (edits(&near), near.cluster) < (edits(&b), b.cluster)) {
                    best = Some(near);
                }
            }
            best
        })
        .collect()
}

fn final_subs_align(params: &DadaParams) -> AlignParams {
    AlignParams {
        use_kmers: false,
        kdist_cutoff: 1.0,
        ..params.align
    }
}

/// Compute the R-DADA2-parity outputs (`DadaAux`).
///
/// Takes the final-subs pass (every Raw against its cluster center) and runs
/// the birth-subs pass (each cluster center against its parent). Mirrors the
/// `FinalSubsParallel` block in C++ `Rmain.cpp`.
fn compute_aux(b: &B, params: &DadaParams, final_subs: &[Option<Sub>], has_quals: bool) -> DadaAux {
    // Birth-subs alignment params: keep kmer use, no kdist screen.
    let birth_align = AlignParams {
        kdist_cutoff: 1.0,
        ..params.align
    };

    let birth_subs = compute_birth_subs(b, &birth_align);

    let cluster_stats_v = cluster_stats(b, final_subs, &birth_subs, has_quals, params.err_model);
    let maxlen = b.raws.iter().map(|r| r.seq.len()).max().unwrap_or(0);
    let cluster_quality_v = cluster_quality(b, final_subs, has_quals, maxlen);
    let birth_records = birth_sub_records(&birth_subs, has_quals);
    let ncol = if has_quals { params.err_ncol } else { 1 };
    let transitions = transition_counts(b, final_subs, has_quals, ncol);

    DadaAux {
        cluster_stats: cluster_stats_v,
        cluster_quality: cluster_quality_v,
        cluster_quality_maxlen: maxlen,
        birth_subs: birth_records,
        transitions,
        transitions_ncol: ncol,
    }
}

/// For each Raw in `b`, align it against its cluster's center and store the
/// resulting `Sub` indexed by `raw.index`. Raws not assigned to a cluster
/// (none in current usage) get `None`. Parallel via Rayon.
/// R's `clustering$n0` for cluster `ci`: reads of its `correct` members with
/// zero substitutions against the center in the final-subs pass.
fn cluster_n0(b: &B, ci: usize, final_subs: &[Option<Sub>]) -> u32 {
    b.clusters[ci]
        .raws
        .iter()
        .map(|&ri| &b.raws[ri])
        .filter(|raw| raw.correct)
        .filter(|raw| {
            final_subs[raw.index as usize]
                .as_ref()
                .is_some_and(|s| s.nsubs() == 0)
        })
        .map(|raw| raw.reads)
        .sum()
}

/// [`cluster_n0`] for every cluster without the full final-subs pass: aligns
/// only `correct` non-center raws. The comparisons made while clustering can't
/// stand in: a gapless comparison can count substitutions where the final,
/// gapped alignment has only indels, and R counts n0 from the latter (#386).
fn compute_n0s(b: &B, align: &AlignParams) -> Vec<u32> {
    let items: Vec<(usize, usize)> = b
        .clusters
        .iter()
        .enumerate()
        .flat_map(|(ci, bi)| bi.raws.iter().map(move |&ri| (ci, ri)))
        .filter(|&(ci, ri)| b.raws[ri].correct && b.clusters[ci].center != Some(ri))
        .collect();
    let zero: Vec<(usize, u32)> = items
        .par_iter()
        .map_init(AlignBuffers::new, |buf, &(ci, ri)| {
            let center = &b.raws[b.clusters[ci]
                .center
                .expect("member of a centerless cluster")];
            let sub = sub_new_with_buf(center, &b.raws[ri], align, buf);
            let z = sub.is_some_and(|s| s.nsubs() == 0);
            (ci, if z { b.raws[ri].reads } else { 0 })
        })
        .collect();
    let mut n0: Vec<u32> = b
        .clusters
        .iter()
        .map(|bi| bi.center.map_or(0, |c| b.raws[c].reads))
        .collect();
    for (ci, r) in zero {
        n0[ci] += r;
    }
    n0
}

fn compute_final_subs(b: &B, align: &AlignParams) -> Vec<Option<Sub>> {
    // (cluster_idx, raw_idx) work items.
    let pairs: Vec<(usize, usize)> = b
        .clusters
        .iter()
        .enumerate()
        .flat_map(|(ci, bi)| bi.raws.iter().map(move |&ri| (ci, ri)))
        .collect();

    let computed: Vec<(u32, Option<Sub>)> = pairs
        .par_iter()
        .map_init(AlignBuffers::new, |buf, &(ci, raw_idx)| {
            let center_idx = match b.clusters[ci].center {
                Some(c) => c,
                None => return (b.raws[raw_idx].index, None),
            };
            let sub = sub_new_with_buf(&b.raws[center_idx], &b.raws[raw_idx], align, buf);
            (b.raws[raw_idx].index, sub)
        })
        .collect();

    let mut out: Vec<Option<Sub>> = (0..b.raws.len()).map(|_| None).collect();
    for (idx, sub) in computed {
        out[idx as usize] = sub;
    }
    out
}

/// For each cluster `i ≥ 1`, align its center against its birth parent's
/// center.  Cluster 0 (and any cluster missing a center) gets `None`.
/// Parallel via Rayon.
fn compute_birth_subs(b: &B, align: &AlignParams) -> Vec<Option<Sub>> {
    (0..b.clusters.len())
        .into_par_iter()
        .map_init(AlignBuffers::new, |buf, ci| {
            if ci == 0 {
                return None;
            }
            let parent_ci = b.clusters[ci].birth_from as usize;
            let parent_center = b.clusters[parent_ci].center?;
            let center = b.clusters[ci].center?;
            sub_new_with_buf(&b.raws[parent_center], &b.raws[center], align, buf)
        })
        .collect()
}

// ---------------------------------------------------------------------------
// run_dada
// ---------------------------------------------------------------------------

/// Core DADA2 algorithm loop.
///
/// 1. Initialises a single cluster containing all Raws.
/// 2. Compares all Raws to cluster 0 (no k-mer screen: `kdist_cutoff = 1.0`).
/// 3. Computes initial abundance p-values.
/// 4. Iterates: bud → compare new cluster → shuffle to convergence →
///    update p-values — until no significant bud is found or `max_clust` is
///    reached.
///
/// Returns the final partition `B`.  Callers are responsible for any
/// post-processing (final p-values, map construction, output formatting).
///
/// Equivalent to C++ `run_dada`.
/// Interval, in seconds, between `--verbose` progress lines from the bud loop.
/// Default `30`; `0` disables them. Overridable via `DADA2RS_PROGRESS_SECS`.
///
/// Every other figure `run_dada` prints is a **total**, summed over the whole
/// loop and reported once at the end. That hides any change in the phase mix
/// over the run — and OS-level core usage is observably not flat, ramping
/// before it plateaus, which means the end-of-run means (effective cores, map
/// parallel efficiency) may describe no part of the run. These lines report
/// *deltas since the previous line* so the shape is visible, not just the mean.
///
/// Time-based rather than every N clusters: per-cluster cost is not constant,
/// so a cluster-stride would sample unevenly in exactly the dimension under
/// examination. The cluster index is printed on every line so the two can still
/// be cross-referenced.
fn progress_secs() -> u64 {
    static VALUE: OnceLock<u64> = OnceLock::new();
    *VALUE.get_or_init(|| {
        std::env::var("DADA2RS_PROGRESS_SECS")
            .ok()
            .and_then(|s| s.parse::<u64>().ok())
            .unwrap_or(30)
    })
}

/// Accumulator values at the previous progress line, so the next one can report
/// deltas rather than running totals.
#[derive(Clone, Copy)]
struct ProgressMark {
    at: Duration,
    clusters: usize,
    map: Duration,
    store: Duration,
    busy: Duration,
    shuffle: Duration,
    bud: Duration,
    pupdate: Duration,
    screened: u64,
    aligned: u64,
}

/// Screen fill and pooled diversity (#43), shared by `--verbose` and
/// `--metrics-json` so the two cannot disagree. `None` when no raw carries a
/// screen.
///
/// k-mer: low per-raw fill flags low-complexity sequence; high sharing is a
/// tight homologous amplicon, while low sharing with high occupancy flags
/// diverse, contaminated or over-amplified data. Minimizer: density well above
/// winnowing's 2/(w+1) means the sketch is not compressing; sharing near 1
/// means each raw picks its own minimizers and the screen is aggressive.
///
/// `known_union` is the minimizer index's key count when it was built, which
/// is the same set and saves a pass over every hash.
fn screen_occupancy(
    raws: &[Raw],
    params: &DadaParams,
    known_union: Option<usize>,
) -> Option<crate::metrics::ScreenOccupancy> {
    let nr = raws.len();
    if nr == 0 {
        return None;
    }
    let mut occ = crate::metrics::ScreenOccupancy::default();

    if raws.iter().any(|r| r.minimizers.is_some()) {
        let (mk, mw) = (params.align.minimizer_k, params.align.minimizer_w);
        let (mut entries_sum, mut positional_sum, mut unusable) = (0usize, 0usize, 0u64);
        for r in raws {
            if let Some(m) = &r.minimizers {
                entries_sum += m.total() as usize;
                positional_sum += r.len().saturating_sub(mk - 1);
                unusable += m.is_empty() as u64;
            }
        }
        let union = known_union.unwrap_or_else(|| {
            minimizers::pool_distinct(raws.iter().filter_map(|r| r.minimizers.as_ref()))
        });
        occ.minimizer = Some(crate::metrics::MinimizerOccupancy {
            k: mk,
            w: mw,
            mean_entries: entries_sum as f64 / nr as f64,
            density: entries_sum as f64 / positional_sum.max(1) as f64,
            winnowing_density: 2.0 / (mw as f64 + 1.0),
            unsketchable: unusable,
            union: union as u64,
            mean_sharing: entries_sum as f64 / union.max(1) as f64,
        });
    }

    if raws.iter().any(|r| r.kmer8.is_some()) {
        let k = params.align.kmer_size;
        let nk = crate::kmers::n_kmers(k);
        // One 4^k-bit presence bitmap: at most 8 KB through k8.
        let mut bitmap = vec![0u64; nk.div_ceil(64)];
        let (mut distinct_sum, mut positional_sum) = (0usize, 0usize);
        for r in raws {
            if let Some(screen) = &r.kmer8 {
                distinct_sum += screen.distinct_kmers();
                positional_sum += r.len().saturating_sub(k - 1);
                screen.for_each_present_index(|idx| {
                    bitmap[idx >> 6] |= 1u64 << (idx & 63);
                });
            }
        }
        let union: usize = bitmap.iter().map(|w| w.count_ones() as usize).sum();
        occ.kmer = Some(crate::metrics::KmerOccupancy {
            k,
            mean_distinct_kmers: distinct_sum as f64 / nr as f64,
            mean_positional: positional_sum as f64 / nr as f64,
            positional_pct: 100.0 * distinct_sum as f64 / positional_sum.max(1) as f64,
            dense_pct: 100.0 * distinct_sum as f64 / (nr as f64 * nk as f64),
            union: union as u64,
            union_pct: 100.0 * union as f64 / nk as f64,
            mean_sharing: positional_sum as f64 / union.max(1) as f64,
        });
    }

    (occ.kmer.is_some() || occ.minimizer.is_some()).then_some(occ)
}

fn print_screen_occupancy(occ: &crate::metrics::ScreenOccupancy, nr: usize) {
    if let Some(m) = &occ.minimizer {
        eprintln!(
            "[dada] minimizer sketch: mean {:.0} entries/raw, density {:.3} \
             (winnowing predicts {:.3} at w={}), {} raws unsketchable \
             (screen bypassed)",
            m.mean_entries, m.density, m.winnowing_density, m.w, m.unsketchable,
        );
        eprintln!(
            "[dada] minimizer pooled diversity: {} distinct minimizers, \
             mean sharing {:.1}× across {nr} uniques",
            m.union, m.mean_sharing,
        );
    }
    if let Some(m) = &occ.kmer {
        eprintln!(
            "[dada] kmer8 fill: mean {:.0} / {:.0} distinct k-mers/raw \
             ({:.1}% of positional max), {:.1}% of dense 4^k [k={}]",
            m.mean_distinct_kmers, m.mean_positional, m.positional_pct, m.dense_pct, m.k,
        );
        eprintln!(
            "[dada] kmer8 pooled diversity: {} distinct k-mers \
             ({:.1}% of 4^k space), mean sharing {:.0}× across {nr} uniques",
            m.union, m.union_pct, m.mean_sharing,
        );
    }
}

pub fn run_dada(raws: Vec<Raw>, params: &DadaParams) -> B {
    use std::time::{Duration, Instant};
    let mut bb = B::new(raws, params.omega_a, params.omega_p, params.use_quals);
    bb.indel_model = params.indel_model.clone();

    // Cumulative phase timers. Only `b_compare_parallel` is multithreaded;
    // shuffle/bud/p_update are serial, so their share quantifies the Amdahl
    // serial fraction that caps thread utilization (printed under verbose).
    let (mut t_compare, mut t_shuffle, mut t_bud, mut t_pupdate) = (
        Duration::ZERO,
        Duration::ZERO,
        Duration::ZERO,
        Duration::ZERO,
    );
    // Split of `compare` into the parallel alignment map vs. the serial store,
    // plus summed worker-busy time to derive the map's parallel efficiency.
    let (mut t_cmp_map, mut t_cmp_serial, mut t_cmp_busy) =
        (Duration::ZERO, Duration::ZERO, Duration::ZERO);
    // #143: the rest of `b_compare`, which map+store left unattributed — the
    // serial reduction over the map's results, the free of that result vector,
    // and the pre-map setup. Plus `index_add_cluster`, which sits just outside
    // the compare timer and so lands in run_dada's own residual.
    let (mut t_cmp_agg, mut t_cmp_free, mut t_cmp_setup) =
        (Duration::ZERO, Duration::ZERO, Duration::ZERO);
    let mut t_index_add = Duration::ZERO;
    // Store-loop denominators: it scans every raw but pushes only some, so the
    // two rates have to be separated before anything is designed against it.
    let (mut n_cmp_scanned, mut n_cmp_stored) = (0u64, 0u64);
    // Split of the map's worker-busy time into the k-mer screen (paid on every
    // comparison) vs. the DP alignment (paid only by pairs the screen passes),
    // with the matching denominators. This ratio is what #127 exists to
    // measure: it decides whether `b_compare`'s lever is a cheaper screen or a
    // cheaper aligner.
    let (mut t_cmp_screen, mut t_cmp_dp, mut t_cmp_post, mut t_cmp_traceback) = (
        Duration::ZERO,
        Duration::ZERO,
        Duration::ZERO,
        Duration::ZERO,
    );
    let mut cmp_batch: Option<crate::cluster::BatchTiming> = None;
    let (mut n_cmp_screened, mut n_cmp_aligned) = (0u64, 0u64);
    // Adds one compare call's `CompareTiming` to the run's totals; every
    // compare path goes through it, so none is left unattributed (#328).
    macro_rules! add_compare {
        ($ct:expr) => {{
            let ct: crate::cluster::CompareTiming = $ct;
            t_cmp_map += ct.map;
            t_cmp_serial += ct.serial;
            t_cmp_busy += ct.busy;
            t_cmp_screen += ct.screen;
            t_cmp_dp += ct.dp;
            t_cmp_post += ct.post;
            t_cmp_traceback += ct.traceback;
            if let Some(bt) = ct.batch {
                cmp_batch.get_or_insert_with(Default::default).add(&bt);
            }
            n_cmp_screened += ct.screened;
            n_cmp_aligned += ct.aligned;
            t_cmp_agg += ct.agg;
            t_cmp_free += ct.free;
            t_cmp_setup += ct.setup;
            n_cmp_scanned += bb.raws.len() as u64;
            n_cmp_stored += ct.stored;
        }};
    }
    // Shuffle rescan-redundancy accounting (verbose-only diagnostics).
    let (mut shuf_calls, mut shuf_moves, mut shuf_zero_move_calls) = (0u64, 0u64, 0u64);
    let mut shuf_comps_scanned = 0u64;
    // Split of the scan work: the per-call full build vs the affected-raw
    // reconcile. The two have different access patterns, so this split (with
    // the timings below) is the starting point for sizing any change to the
    // shuffle — see #124.
    let (mut shuf_comps_build, mut shuf_comps_reconcile) = (0u64, 0u64);
    // #139: converge calls that actually ran a build (all of them without the
    // carry; typically one with it).
    let mut shuf_builds = 0u64;
    // b_shuffle_converge invocations (one per bud round) = number of full
    // builds paid; the per-build average is the useful unit here.
    let mut shuf_converge_calls = 0u64;
    // Wall time in each scan phase. Divided by the comp counts above these give
    // ns/comp for the sequential (build) vs scattered (reconcile) access
    // patterns. That ratio is the thing to model before betting on any
    // access-pattern change here: comparison counts alone overstated one such
    // bet ~2x (#87), because a scattered comp costs ~2x a sequential one.
    let (mut t_shuf_build, mut t_shuf_reconcile) =
        (std::time::Duration::ZERO, std::time::Duration::ZERO);
    // The move pass — the third phase, and the one build+reconcile left
    // unaccounted for (#124). Plus the reconcile's internals: how many raws it
    // recomputed and how many of those recomputes actually changed the raw's
    // best cluster, which is what bounds any future reconcile optimization.
    let mut t_shuf_move = std::time::Duration::ZERO;
    let (mut shuf_move_raws, mut shuf_rec_affected, mut shuf_rec_changed) = (0u64, 0u64, 0u64);
    let mut shuf_rec_settled: u64 = 0;
    let mut shuf_rec_stranded: u64 = 0;
    // Reconcile rescan-necessity projection (#136).
    let (mut shuf_rec_rescan, mut shuf_rec_rescan_comps) = (0u64, 0u64);
    let mut shuf_rec_ties: u64 = 0;
    // #139 (reviving #87's projection): what carrying compmax across buds would
    // relocate, split by access pattern.
    let (mut shuf_first_rec_pairs, mut shuf_first_rec_comps) = (0u64, 0u64);
    let mut shuf_rec_pairs: u64 = 0;
    let mut shuf_first_rec_calls: u64 = 0;
    let mut t_rec_collect = std::time::Duration::ZERO;
    let mut t_rec_rescan = std::time::Duration::ZERO;
    // #132 dirty-cluster move-pass diagnostics.
    let (mut shuf_move_unpruned, mut shuf_move_dirty) = (0u64, 0u64);
    let (mut shuf_move_prunable, mut shuf_move_passes) = (0u64, 0u64);
    // b_bud scan-redundancy accounting (verbose-only diagnostics).
    let (mut bud_calls, mut bud_success, mut bud_raws_scanned) = (0u64, 0u64, 0u64);
    // p-update churn: raws whose p was recomputed per round (see issue #85).
    // Only the in-loop p_update rounds count — the pre-loop call reprices the
    // whole partition once and is not part of the per-bud churn a p-ordered
    // structure would face.
    let mut pupd_rounds = 0u64;
    let mut pupd_stats = crate::pval::PUpdateStats::default();

    // One progress record spans the whole bud loop. A DADA2 progress line is
    // assembled as [New Cluster CN:][CNLU:][S per shuffle][the NEXT round's
    // Division fragment], so it is closed at the top of the following round
    // rather than the bottom of its own. Buffering it and emitting one line
    // keeps that text byte-identical while making the write atomic (#172).
    let mut rec = ProgressRecord::for_verbose(params.verbose, params.progress_tag.clone());

    // Initial compare: no k-mer distance screen so that cluster 0 accumulates
    // comparisons for every Raw (required by b_shuffle2).
    let init_params = AlignParams {
        kdist_cutoff: 1.0,
        ..params.align
    };

    // Without an error model (#349) only the UNOISE rule runs, and its own
    // compare from cluster 0 below covers every raw. This one computes λ for
    // reported values only, so it runs only when there is a model to keep
    // those outputs unchanged.
    if params.err_model {
        let t = Instant::now();
        if params.multithread {
            let ct = b_compare_parallel(
                &mut bb,
                0,
                &params.err_mat,
                params.err_ncol,
                &init_params,
                params.greedy,
                params.measure.attribution(),
            );
            add_compare!(ct);
        } else {
            // `b_compare`'s record drives the `C{i}LU:` progress print, which is a
            // verbose concern, not a measurement one.
            b_compare(
                &mut bb,
                0,
                &params.err_mat,
                params.err_ncol,
                &init_params,
                params.greedy,
                &mut rec,
            );
        }
        t_compare += t.elapsed();
    }
    // Persistent per-raw candidate index for the incremental shuffle driver.
    // Appended once per cluster, in ascending cluster order, right after each
    // compare populates that cluster's comps.
    let mut cand_index: CandIndex = vec![Vec::new(); bb.raws.len()];
    let t = Instant::now();
    index_add_cluster(&mut cand_index, &bb, 0);
    t_index_add += t.elapsed();
    // #157: experimental member order; a no-op unless DADA2RS_MEMBER_ORDER is set.
    let mut member_orderer =
        crate::member_order::MemberOrderer::new(crate::member_order::member_order());
    member_orderer.apply(&mut bb);
    let t = Instant::now();
    b_p_update(
        &mut bb,
        params.greedy,
        params.detect_singletons,
        params.min_fold,
        params.min_hamming,
        params.min_abund,
    );
    t_pupdate += t.elapsed();
    raw_trace::cmp(&bb, 0);
    raw_trace::pos(&bb, "P");

    let max_clust = if params.max_clust == 0 {
        bb.raws.len()
    } else {
        params.max_clust
    };

    let mut shuffle_carry = ShuffleCarry::new();

    // Progress-line state (see `progress_secs`). `t_loop` is the bud loop's own
    // clock, so the reported `t=` excludes the setup above and lines up with the
    // phase totals rather than with process wall time.
    let t_loop = Instant::now();
    let progress_every = if params.verbose { progress_secs() } else { 0 };
    let mut mark = ProgressMark {
        at: Duration::ZERO,
        clusters: bb.clusters.len(),
        map: Duration::ZERO,
        store: Duration::ZERO,
        busy: Duration::ZERO,
        shuffle: Duration::ZERO,
        bud: Duration::ZERO,
        pupdate: Duration::ZERO,
        screened: 0,
        aligned: 0,
    };
    let nthreads = rayon::current_num_threads().max(1);

    // Experimental single pass (#323): replaces the bud loop below. Cluster 0
    // and its compare are shared with the divisive path; each birth then gets
    // the same compare a divisive split does, and nothing is reshuffled.
    if params.partition == Partition::SinglePass && params.birth_rule == BirthRule::Unoise {
        // UNOISE rule (#323): its own compare from each centre, because the
        // λ-based store filter and greedy locks could drop a centre the rule
        // qualifies. Only `--min-abund` gates a birth; DADA2's other gates and
        // the p-value do not apply. Reads are counted afterwards, as UNOISE3's
        // `-otutab` counts them: each non-centre raw to its highest-identity
        // centre at 97% or more, whichever centre absorbed it.
        let n = bb.raws.len();
        let mut ub = vec![
            crate::single_pass::UnoiseBest {
                qualified: None,
                nearest: None,
            };
            n
        ];
        let mut assign = vec![0usize; n];
        let mut comps: Vec<Option<crate::containers::Comparison>> = vec![None; n];
        let mut unassigned = vec![false; n];
        let tc = Instant::now();
        add_compare!(crate::single_pass::unoise_compare(
            &mut bb,
            0,
            &mut ub,
            params.err_model.then_some(params.err_mat.as_slice()),
            params.err_ncol,
            &params.align,
            params.measure.attribution(),
        ));
        t_compare += tc.elapsed();
        let cmp_before = t_compare;
        let t = Instant::now();
        for j in crate::single_pass::order(&bb) {
            if bb.clusters[0].center == Some(j) {
                continue;
            }
            if ub[j].qualified.is_some()
                || bb.raws[j].reads < params.min_abund
                || bb.clusters.len() >= max_clust
            {
                continue;
            }
            let newi = crate::single_pass::add_unoise_center(&mut bb, j);
            assign[j] = newi;
            let tc = Instant::now();
            add_compare!(crate::single_pass::unoise_compare(
                &mut bb,
                newi,
                &mut ub,
                params.err_model.then_some(params.err_mat.as_slice()),
                params.err_ncol,
                &params.align,
                params.measure.attribution(),
            ));
            t_compare += tc.elapsed();
            bud_calls += 1;
            bud_success += 1;
        }
        t_bud += t.elapsed().saturating_sub(t_compare - cmp_before);
        let is_center: Vec<bool> = {
            let mut v = vec![false; n];
            for bi in &bb.clusters {
                v[bi.center.expect("unoise: cluster has no centre")] = true;
            }
            v
        };
        for j in 0..n {
            if is_center[j] {
                continue;
            }
            match ub[j].nearest.take() {
                Some((_, k, comp)) => {
                    assign[j] = k;
                    comps[j] = Some(comp);
                }
                None => unassigned[j] = true,
            }
        }
        crate::single_pass::finalize(&mut bb, &assign, &comps);
        bb.unassigned = unassigned;
        if params.verbose {
            eprintln!(
                "[dada] single pass, UNOISE rule (#323): {} clusters from {} uniques, {} unassigned",
                bb.clusters.len(),
                bb.raws.len(),
                bb.unassigned.iter().filter(|&&u| u).count()
            );
        }
    } else if params.partition == Partition::SinglePass {
        let test = crate::single_pass::BirthTest {
            omega_a: params.omega_a,
            omega_p: params.omega_p,
            min_fold: params.min_fold,
            min_hamming: params.min_hamming,
            min_abund: params.min_abund,
            detect_singletons: params.detect_singletons,
        };
        let mut best: Vec<Option<crate::single_pass::Best>> = vec![None; bb.raws.len()];
        crate::single_pass::update_best(&mut best, &bb, 0);
        let mut assign = vec![0usize; bb.raws.len()];
        // Decision time is booked as `bud`, the divisive phase it replaces.
        let cmp_before = t_compare;
        let t = Instant::now();
        for j in crate::single_pass::order(&bb) {
            if bb.clusters[0].center == Some(j) {
                continue;
            }
            let bst = best[j].clone().expect("single pass: raw has no comparison");
            let birth = if bb.clusters.len() < max_clust {
                crate::single_pass::birth_test(&bb, j, &bst, &test)
            } else {
                None
            };
            let Some(birth) = birth else {
                assign[j] = bst.cluster;
                continue;
            };
            let newi = crate::single_pass::add_center(&mut bb, j, &bst, &birth);
            assign[j] = newi;
            let tc = Instant::now();
            if params.multithread {
                let ct = b_compare_parallel(
                    &mut bb,
                    newi,
                    &params.err_mat,
                    params.err_ncol,
                    &params.align,
                    params.greedy,
                    params.measure.attribution(),
                );
                add_compare!(ct);
            } else {
                b_compare(
                    &mut bb,
                    newi,
                    &params.err_mat,
                    params.err_ncol,
                    &params.align,
                    params.greedy,
                    &mut rec,
                );
            }
            t_compare += tc.elapsed();
            crate::single_pass::update_best(&mut best, &bb, newi);
            if params.greedy {
                crate::single_pass::lock_new_members(&mut bb, &best, newi);
            }
            bud_calls += 1;
            bud_success += 1;
        }
        t_bud += t.elapsed().saturating_sub(t_compare - cmp_before);
        let comps: Vec<_> = best
            .iter()
            .map(|b| b.as_ref().map(|b| b.comp.clone()))
            .collect();
        crate::single_pass::finalize(&mut bb, &assign, &comps);
        if params.reassign {
            let t = Instant::now();
            let st = crate::cluster::b_shuffle2(&mut bb);
            t_shuffle += t.elapsed();
            shuf_calls += st.calls as u64;
            shuf_moves += st.moves as u64;
            shuf_comps_scanned += st.comps_scanned as u64;
            if params.verbose {
                eprintln!("[dada] single pass reassignment: {} raw(s) moved", st.moves);
            }
        }
        if params.verbose {
            eprintln!(
                "[dada] single pass (#323): {} clusters from {} uniques",
                bb.clusters.len(),
                bb.raws.len()
            );
        }
    }

    while params.partition == Partition::Divisive && bb.clusters.len() < max_clust {
        let t = Instant::now();
        let mut bud_scanned = 0u64;
        let bud = b_bud_incremental(
            &mut bb,
            params.min_fold,
            params.min_hamming,
            params.min_abund,
            &mut rec,
            &mut bud_scanned,
        );
        t_bud += t.elapsed();
        bud_calls += 1;
        bud_raws_scanned += bud_scanned;
        if bud.is_some() {
            bud_success += 1;
        }
        let newi = match bud {
            Some(i) => i,
            None => {
                // #219: the loop has decided nothing more can bud. Surface any
                // non-singleton whose cached p contradicts its own stored
                // comparison -- those are inert for the wrong reason.
                crate::pval::report_stale_p(&bb, params.detect_singletons, params.verbose);
                crate::pval::report_missed_bud(
                    &bb,
                    params.min_fold,
                    params.min_hamming,
                    params.min_abund,
                    params.verbose,
                );
                break;
            }
        };

        // Close the previous round's line (which this round's bud just ended
        // with its Division fragment), then open this one.
        rec.flush();
        rec_print!(rec, "New Cluster C{newi}:");
        raw_trace::bud(&bb, newi);

        let t = Instant::now();
        if params.multithread {
            let ct = b_compare_parallel(
                &mut bb,
                newi,
                &params.err_mat,
                params.err_ncol,
                &params.align,
                params.greedy,
                params.measure.attribution(),
            );
            add_compare!(ct);
        } else {
            b_compare(
                &mut bb,
                newi,
                &params.err_mat,
                params.err_ncol,
                &params.align,
                params.greedy,
                &mut rec,
            );
        }
        t_compare += t.elapsed();
        raw_trace::cmp(&bb, newi);
        // Append the new cluster's comps to the persistent candidate index
        // (ascending cluster order preserved: newi is the largest index so far).
        let t = Instant::now();
        index_add_cluster(&mut cand_index, &bb, newi);
        t_index_add += t.elapsed();

        // Shuffle until stable or MAX_SHUFFLE reached — incremental driver.
        // Redundancy accounting: comps_scanned is now the realised scan work
        // (one build + per-iteration recomputes), so comparing it to the serial
        // baseline's counts shows the reduction directly.
        let t = Instant::now();
        // #139: one carry, threaded through every bud round. When the carry is
        // off, `b_shuffle_converge` resets it internally and rebuilds, so this
        // is behaviour-neutral by default.
        let st = b_shuffle_converge(&mut bb, &cand_index, MAX_SHUFFLE, &mut shuffle_carry);
        shuf_converge_calls += 1;
        shuf_calls += st.calls as u64;
        shuf_moves += st.moves as u64;
        shuf_comps_scanned += st.comps_scanned as u64;
        shuf_comps_build += st.comps_build as u64;
        if st.comps_build > 0 {
            shuf_builds += 1;
        }
        shuf_comps_reconcile += st.comps_reconcile as u64;
        t_shuf_build += st.build_time;
        t_shuf_reconcile += st.reconcile_time;
        t_shuf_move += st.move_time;
        shuf_move_raws += st.move_raws_scanned as u64;
        shuf_move_unpruned += st.move_raws_unpruned as u64;
        shuf_move_dirty += st.move_dirty_clusters as u64;
        shuf_move_prunable += st.move_passes_prunable as u64;
        shuf_move_passes += st.move_passes as u64;
        shuf_rec_affected += st.reconcile_affected as u64;
        shuf_rec_rescan += st.reconcile_rescan_raws as u64;
        shuf_rec_ties += st.reconcile_tie_breaks as u64;
        shuf_first_rec_pairs += st.pairs_first_reconcile as u64;
        shuf_rec_pairs += st.pairs_reconcile as u64;
        shuf_first_rec_comps += st.comps_first_reconcile as u64;
        shuf_first_rec_calls += st.first_reconcile_calls as u64;
        shuf_rec_rescan_comps += st.reconcile_comps_rescan as u64;
        t_rec_collect += st.reconcile_collect_time;
        t_rec_rescan += st.reconcile_rescan_time;
        shuf_rec_changed += st.reconcile_changed as u64;
        shuf_rec_settled += st.reconcile_settled as u64;
        shuf_rec_stranded += st.reconcile_stranded as u64;
        shuf_zero_move_calls += st.zero_move_calls as u64;
        rec_print!(rec, "{}", "S".repeat(st.calls));
        t_shuffle += t.elapsed();
        if params.verbose && st.calls >= MAX_SHUFFLE {
            eprintln!("Warning: Reached maximum ({MAX_SHUFFLE}) shuffles.");
        }

        raw_trace::pos(&bb, "S");
        member_orderer.apply(&mut bb);
        let t = Instant::now();
        let repriced = b_p_update(
            &mut bb,
            params.greedy,
            params.detect_singletons,
            params.min_fold,
            params.min_hamming,
            params.min_abund,
        );
        t_pupdate += t.elapsed();
        raw_trace::pos(&bb, "P");
        pupd_rounds += 1;
        pupd_stats += repriced;

        if progress_every > 0 {
            let now = t_loop.elapsed();
            if (now - mark.at).as_secs() >= progress_every {
                let wall = (now - mark.at).as_secs_f64();
                let map = (t_cmp_map - mark.map).as_secs_f64();
                let store = (t_cmp_serial - mark.store).as_secs_f64();
                let busy = (t_cmp_busy - mark.busy).as_secs_f64();
                let shuffle = (t_shuffle - mark.shuffle).as_secs_f64();
                let other = ((t_bud - mark.bud) + (t_pupdate - mark.pupdate)).as_secs_f64();
                let screened = n_cmp_screened - mark.screened;
                let aligned = n_cmp_aligned - mark.aligned;
                // Effective cores over this window: worker-busy time plus the
                // serial time that ran single-threaded, divided by the window.
                // Same construction as the end-of-run figure, so the lines and
                // the total are directly comparable.
                let eff = if wall > 0.0 {
                    (busy + (wall - map).max(0.0)) / wall
                } else {
                    0.0
                };
                let map_eff = if map > 0.0 {
                    busy / (map * nthreads as f64)
                } else {
                    0.0
                };
                let align_frac = if screened > 0 {
                    aligned as f64 / screened as f64 * 100.0
                } else {
                    0.0
                };
                eprintln!(
                    "\n[dada] progress t={:.0}s cluster {} (+{} in {:.0}s): \
                     map={:.1}s store={:.1}s shuffle={:.1}s bud+pupd={:.1}s  \
                     eff cores {:.1}/{}  map eff {:.0}%  align {:.2}%",
                    now.as_secs_f64(),
                    bb.clusters.len(),
                    bb.clusters.len() - mark.clusters,
                    wall,
                    map,
                    store,
                    shuffle,
                    other,
                    eff,
                    nthreads,
                    map_eff * 100.0,
                    align_frac,
                );
                mark = ProgressMark {
                    at: now,
                    clusters: bb.clusters.len(),
                    map: t_cmp_map,
                    store: t_cmp_serial,
                    busy: t_cmp_busy,
                    shuffle: t_shuffle,
                    bud: t_bud,
                    pupdate: t_pupdate,
                    screened: n_cmp_screened,
                    aligned: n_cmp_aligned,
                };
            }
        }
    }

    // Close the final line: the loop exits after a bud that found no
    // division, and that `, No Division.` fragment is the last thing in the
    // record.
    rec.flush();

    // Advisory: did the probe's sample turn out to represent the run?
    //
    // The probe reads the first few clusters, but greedy skipping is NOT
    // stationary -- it grows as clusters accumulate and raws lock, so the early
    // window screens a larger fraction of raws than the run does. On pooled
    // PacBio the window screened 93.7% against a 45.7% run average, overstating
    // the saving 2.05x, always in the direction of building the index.
    //
    // This costs nothing to check: `screened` is already summed for the phase
    // split, and the cluster count is to hand. Re-run the SAME decision function
    // on the rate the run actually exhibited and say so if the verdict flips.
    // There is no threshold here -- the test is whether the answer changes, not
    // whether some ratio crossed a line.
    if let Some(d) = bb.minimizer_index_decision
        && d.forced.is_none()
        && d.clusters > 0
        && !bb.clusters.is_empty()
    {
        let actual = n_cmp_screened / bb.clusters.len() as u64;
        let hindsight = crate::minimizers::decide_from_probe(
            crate::minimizers::ProbeTimings {
                scatter_ns: d.scatter_ns,
                merge_ns: d.merge_ns,
                array_ns: d.array_ns,
            },
            actual as usize,
            d.threads,
            d.entries,
            d.distinct,
            None,
        );
        if hindsight.use_index != d.use_index {
            eprintln!(
                "[dada] warning: the minimizer index choice may have been wrong. The probe \
                 measured {} screened comparisons per cluster over its {} sampled cluster(s), \
                 but the run averaged {} over {} clusters; at that rate the saving is \
                 {:.2} ms against a {:.2} ms scatter, which favours {}. The screen is exact \
                 either way -- this is a speed advisory, not a correctness one. Override with \
                 DADA2RS_MINIMIZER_INDEX={}.",
                d.ncomp,
                d.clusters,
                actual,
                bb.clusters.len(),
                hindsight.saving_ns / 1e6,
                hindsight.scatter_ns / 1e6,
                if hindsight.use_index {
                    "the index"
                } else {
                    "the per-pair merge-join"
                },
                u8::from(hindsight.use_index),
            );
        }
    }

    if params.verbose {
        eprintln!(
            // The leading newline used to terminate the bud loop's dangling
            // partial line. The progress record now ends itself, so keeping it
            // would leave a blank line behind (#172).
            "ALIGN: {} aligns, {} shrouded ({} raw).",
            bb.nalign,
            bb.nshroud,
            bb.raws.len()
        );
        // The index choice is MEASURED on the first cluster, not predicted, and it
        // reverses between workloads (see `minimizers::decide_from_probe`). Report
        // the measurement: a run that declines the index would otherwise look like
        // an unexplained `setup` of 0.00s in the attribution below.
        if let Some(d) = bb.minimizer_index_decision {
            let why = match d.forced {
                Some(true) => " [FORCED on by DADA2RS_MINIMIZER_INDEX=1]",
                Some(false) => " [FORCED off by DADA2RS_MINIMIZER_INDEX=0]",
                None => "",
            };
            if d.forced == Some(false) {
                eprintln!(
                    "[dada] minimizer index: not built (per-pair merge-join) \
                     [FORCED off by DADA2RS_MINIMIZER_INDEX=0]"
                );
            } else {
                eprintln!(
                    "[dada] minimizer index: {} — {} probed cluster(s), mean: scatter {:.2} ms \
                 vs saving {:.2} ms (= ({:.0} - {:.1} ns/pair) x {} screened comps / \
                 {} threads); {} distinct minimizers, {} postings, mean posting {:.0}{}",
                    if d.use_index {
                        "USED (scatter per cluster)"
                    } else {
                        "declined (per-pair merge-join)"
                    },
                    d.clusters,
                    d.scatter_ns / 1e6,
                    d.saving_ns / 1e6,
                    d.merge_ns,
                    d.array_ns,
                    d.ncomp,
                    d.threads,
                    d.distinct,
                    d.entries,
                    d.sharing,
                    why,
                );
            }
        }
        eprintln!(
            "[dada] phase times (serial except compare-map): compare={:.2}s (map={:.2}s parallel, store={:.2}s serial)  shuffle={:.2}s  bud={:.2}s  p_update={:.2}s",
            t_compare.as_secs_f64(),
            t_cmp_map.as_secs_f64(),
            t_cmp_serial.as_secs_f64(),
            t_shuffle.as_secs_f64(),
            t_bud.as_secs_f64(),
            t_pupdate.as_secs_f64(),
        );
        // The optimisation attribution -- compare attribution and split, map
        // parallel efficiency, the shuffle phases and scan split, bud
        // redundancy, p-update churn, and the #132/#136/#139 projections --
        // is no longer printed. It was ~130 lines of ns/comp tables written
        // for specific issues, which buried the handful of lines that answer
        // "how big is this run and is it configured sanely" (#162).
        //
        // Every one of those quantities is in `--metrics-json`, read from the
        // same accumulators, so nothing was lost in the move -- verified by
        // `dev/check_metrics_superset.py` against a 30-sample ITS2 sweep and
        // a pooled run of the same data.
        eprintln!(
            "[dada] phase attribution, compare/shuffle splits and optimisation \
             counters: pass --metrics-json <path> (add --metrics-attribution \
             for the per-comparison timings)."
        );
    }

    // ---- Machine-readable metrics (#162) -------------------------------
    //
    // Built from the SAME accumulators the prose above printed, so the two
    // cannot drift. Gated on `measure`, not `verbose`: `--metrics-json` asks
    // for numbers without asking for output.
    if params.measure.enabled() {
        let nthreads = rayon::current_num_threads().max(1);

        // Recomputed here rather than threaded out of the Raw build: it is one
        // O(nraw) walk over the same raws, so the numbers are identical, and
        // the build runs in a scope that does not reach this one.
        let footprint = {
            let (mut kmer_b, mut seq_b) = (0usize, 0usize);
            for r in &bb.raws {
                kmer_b += r.kmer8.as_ref().map_or(0, |v| v.resident_bytes())
                    + r.minimizers.as_ref().map_or(0, |m| m.resident_bytes())
                    + r.kord.as_ref().map_or(0, |v| v.len() * 2);
                seq_b += r.seq.len() + r.qual.as_ref().map_or(0, |q| q.len());
            }
            let nr = bb.raws.len();
            crate::metrics::FootprintMetrics {
                nraw: nr,
                seq_qual_bytes: seq_b as u64,
                screen_vector_bytes: kmer_b as u64,
                screen_bytes_per_raw: (nr > 0).then(|| kmer_b as f64 / nr as f64),
                screen_repr: match params.align.screen_backend {
                    ScreenBackend::Minimizer => format!(
                        "minimizer sketch k={}/w={}",
                        params.align.minimizer_k, params.align.minimizer_w
                    ),
                    ScreenBackend::Kmer
                        if params.align.kmer_size >= crate::kmers::SPARSE_KMER_MIN =>
                    {
                        "sparse #43".to_string()
                    }
                    ScreenBackend::Kmer => "dense".to_string(),
                },
            }
        };

        let counters = RawCounters {
            t_compare,
            t_shuffle,
            t_bud,
            t_pupdate,
            t_index_add,
            t_loop: t_loop.elapsed(),
            t_cmp_map,
            t_cmp_serial,
            t_cmp_busy,
            t_cmp_agg,
            t_cmp_free,
            t_cmp_setup,
            t_cmp_screen,
            t_cmp_dp,
            t_cmp_post,
            t_cmp_traceback,
            cmp_batch,
            n_cmp_scanned,
            n_cmp_stored,
            n_cmp_screened,
            n_cmp_aligned,
            t_shuf_build,
            t_shuf_reconcile,
            t_shuf_move,
            shuf_comps_scanned,
            shuf_comps_build,
            shuf_comps_reconcile,
            shuf_calls,
            shuf_converge_calls,
            shuf_builds,
            shuf_moves,
            shuf_zero_move_calls,
            shuf_move_raws,
            t_rec_collect,
            t_rec_rescan,
            shuf_rec_affected,
            shuf_rec_changed,
            shuf_rec_settled,
            shuf_rec_stranded,
            shuf_rec_rescan,
            shuf_rec_rescan_comps,
            shuf_rec_ties,
            shuf_rec_pairs,
            shuf_move_unpruned,
            shuf_move_dirty,
            shuf_move_prunable,
            shuf_move_passes,
            shuf_first_rec_pairs,
            shuf_first_rec_comps,
            shuf_first_rec_calls,
            bud_calls,
            bud_success,
            bud_raws_scanned,
            pupd_rounds,
            pupd: crate::metrics::PUpdateMetrics {
                repriced: pupd_stats.repriced,
                exit_singleton: pupd_stats.exit_singleton,
                exit_center: pupd_stats.exit_center,
                exit_zero_lambda: pupd_stats.exit_zero_lambda,
                full_calc: pupd_stats.full_calc,
                lock_scanned: pupd_stats.lock_scanned,
                dirty_clusters: pupd_stats.dirty_clusters,
                clean_clusters: pupd_stats.clean_clusters,
                // Filled from `pupd_rounds` in `finish`.
                rounds: 0,
            },
            footprint: Some(footprint),
        };

        let shape = RunShape {
            nraw: bb.raws.len(),
            reads: bb.reads,
            nclusters: bb.clusters.len(),
            nalign: bb.nalign,
            nshroud: bb.nshroud,
            threads: nthreads,
            multithread: params.multithread,
            // The bare backend name, not the `backend_repr` log line: this is a
            // field, not a sentence.
            align_backend: format!("{:?}", params.align.backend).to_lowercase(),
            screen_backend: format!("{:?}", params.align.screen_backend).to_lowercase(),
            kmer_size: params.align.kmer_size,
            kdist_cutoff: params.align.kdist_cutoff,
            band: params.align.band,
            minimizer_k: params.align.minimizer_k,
            minimizer_w: params.align.minimizer_w,
            gates: crate::gates::report(),
        };

        let mut m: RunMetrics = counters.finish(shape, nthreads, params.measure);
        let known_union = bb
            .minimizer_index_decision
            .map(|d| d.distinct)
            .or_else(|| bb.minimizer_index.as_ref().map(|i| i.n_keys()));
        m.screen_occupancy = screen_occupancy(&bb.raws, params, known_union);
        m.index = bb.minimizer_index_decision.map(|d| {
            crate::metrics::IndexDecision {
                use_index: d.use_index,
                forced: d.forced,
                probed_clusters: d.clusters,
                scatter_ns: d.scatter_ns,
                saving_ns: d.saving_ns,
                merge_ns: d.merge_ns,
                array_ns: d.array_ns,
                screened_comps: d.ncomp as u64,
                threads: d.threads,
                distinct_minimizers: d.distinct as u64,
                postings: d.entries as u64,
                mean_posting: d.sharing,
                // Filled by the caller's hindsight check above when it fired;
                // false here means the probe and the run agreed.
                hindsight_disagrees: false,
            }
        });
        bb.metrics = Some(m);
    }

    bb
}

/// Per-read event trace for R parity (#277). `DADA2RS_TRACE_RAW=<index>` names
/// one raw by its 0-based position in the dereplicated input; every event that
/// can decide its cluster is printed to stderr as a `TRACE` line. The R side
/// (dev/r_parity_maps/r_trace.patch) prints the same lines at the same points
/// in `run_dada`, with floats as raw IEEE-754 bits, so the two logs diff
/// directly and the first differing line names the quantity.
mod raw_trace {
    use crate::containers::B;
    use std::sync::OnceLock;

    pub(super) fn traced() -> Option<usize> {
        static T: OnceLock<Option<usize>> = OnceLock::new();
        *T.get_or_init(|| std::env::var("DADA2RS_TRACE_RAW").ok()?.trim().parse().ok())
    }

    fn bits(x: f64) -> String {
        format!("{:016x}", x.to_bits())
    }

    /// A cluster's birth: parent, centre raw, birth p-value. Printed for every
    /// cluster, so cluster numbering can be lined up between the two sides.
    pub(super) fn bud(b: &B, i: usize) {
        if traced().is_none() {
            return;
        }
        let c = &b.clusters[i];
        eprintln!(
            "TRACE BUD {i} from {} centre {} pval {}",
            c.birth_from,
            c.center.map_or(-1, |x| x as i64),
            bits(c.birth_pval)
        );
    }

    /// After comparing cluster `i`: was the traced raw's comparison stored, its
    /// lambda, the raw's lock state, and its E_minmax.
    pub(super) fn cmp(b: &B, i: usize) {
        let Some(t) = traced() else { return };
        let raw = &b.raws[t];
        let stored = b.clusters[i].comp.iter().find(|c| c.index as usize == t);
        eprintln!(
            "TRACE CMP {i} stored {} lambda {} lock {} emm {}",
            stored.is_some() as u8,
            stored.map_or("-".to_string(), |c| bits(c.lambda)),
            raw.lock as u8,
            bits(b.e_minmax[t])
        );
    }

    /// The traced raw's cluster and state after a phase (`S` shuffle, `P` p-update).
    pub(super) fn pos(b: &B, phase: &str) {
        let Some(t) = traced() else { return };
        let raw = &b.raws[t];
        // Membership, not raw.comp.i: if the two ever disagree, that is a finding.
        let ci = b
            .clusters
            .iter()
            .position(|c| c.raws.contains(&t))
            .map_or(-1, |x| x as i64);
        let creads = if ci >= 0 {
            b.clusters[ci as usize].reads
        } else {
            0
        };
        eprintln!(
            "TRACE POS {phase} nclust {} in {ci} comp.i {} lambda {} creads {creads} lock {} p {}",
            b.clusters.len(),
            raw.comp.i,
            bits(raw.comp.lambda),
            raw.lock as u8,
            bits(raw.p)
        );
    }
}

#[cfg(test)]
mod tests {
    //! Contracts of `dada_uniques` on hand-built inputs (#250). These pin our
    //! own behaviour; fidelity to R is the concordance guardrail's job (#35).

    use super::*;
    use crate::nwalign::AlignBackend;

    /// R defaults, no quality scores, single-threaded. `err_mat` is 16 × `ncol`.
    fn params(err_mat: Vec<f64>, err_ncol: usize) -> DadaParams {
        let align = AlignParams {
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
            kmer_size: crate::kmers::KMER_SIZE,
            band: 16,
            vectorized: true,
            gapless: true,
            batch_align: false,
        };
        let opts = DenoiseOpts {
            omega_a: 1e-40,
            omega_c: 0.0,
            omega_p: 1e-4,
            detect_singletons: false,
            max_clust: 0,
            min_fold: 1.0,
            min_hamming: 1,
            min_abund: 1,
            use_quals: false,
            greedy: true,
        };
        DadaParams::new(align, err_mat, err_ncol, opts, 1, false, MeasureLevel::Off)
    }

    /// One quality column: every substitution has probability `e`.
    fn uniform_err(e: f64) -> Vec<f64> {
        (0..16)
            .map(|t| if t / 4 == t % 4 { 1.0 - 3.0 * e } else { e })
            .collect()
    }

    fn default_params() -> DadaParams {
        params(uniform_err(0.001), 1)
    }

    /// A deterministic pseudo-random sequence, so k-mer screens see realistic
    /// complexity rather than a repeat.
    fn seq(seed: u64, len: usize) -> String {
        let mut s = seed;
        (0..len)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 33) as usize % 4] as char
            })
            .collect()
    }

    /// `base` with a substitution at each of `positions`.
    fn mutate(base: &str, positions: &[usize]) -> String {
        let mut b = base.as_bytes().to_vec();
        for &p in positions {
            b[p] = match b[p] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        String::from_utf8(b).unwrap()
    }

    fn input(seq: &str, abundance: u32) -> RawInput {
        RawInput {
            seq: seq.to_string(),
            abundance,
            prior: false,
            quals: None,
        }
    }

    fn encoded(seq: &str) -> Vec<u8> {
        seq.bytes().map(nt_encode).collect()
    }

    /// Index of the cluster whose centre is `seq`.
    fn cluster_of(r: &DadaResult, seq: &str) -> usize {
        let e = encoded(seq);
        r.clusters
            .iter()
            .position(|c| c.sequence == e)
            .unwrap_or_else(|| panic!("no cluster centred on {seq}"))
    }

    fn err_of(inputs: &[RawInput], p: &DadaParams) -> String {
        match dada_uniques(inputs, p) {
            Ok(_) => panic!("expected an error"),
            Err(e) => e,
        }
    }

    // ---- 1. Input validation ----

    #[test]
    fn rejects_each_invalid_input_with_its_own_message() {
        let ok = seq(1, 60);
        let p = default_params();

        assert!(err_of(&[], &p).contains("Zero input sequences"));
        assert!(err_of(&[input(&"A".repeat(SEQLEN), 1)], &p).contains("exceed the maximum"));
        assert!(
            err_of(&[input(&ok, 2), input("ACGTA", 1)], &p)
                .contains("longer than the k-mer size (5)")
        );

        let mut bad_k = default_params();
        bad_k.align.kmer_size = KMER_SIZE_MAX + 1;
        assert!(err_of(&[input(&ok, 1)], &bad_k).contains("kmer_size 9 out of supported range"));

        let mut bad_mk = default_params();
        bad_mk.align.screen_backend = ScreenBackend::Minimizer;
        bad_mk.align.minimizer_k = MINIMIZER_K_MAX + 1;
        assert!(
            err_of(&[input(&ok, 1)], &bad_mk).contains("minimizer_k 32 out of supported range")
        );

        let with_n = mutate(&ok, &[]).replacen('A', "N", 1);
        let off = with_n.find('N').unwrap();
        assert!(
            err_of(&[input(&with_n, 1)], &p)
                .contains(&format!("non-ACGT base 'N' at position {off}"))
        );

        let short_mat = params(vec![0.0; 15], 1);
        assert!(err_of(&[input(&ok, 1)], &short_mat).contains("Error matrix length 15"));

        let mut bad_q = input(&ok, 1);
        bad_q.quals = Some(vec![30; ok.len() - 1]);
        assert!(err_of(&[bad_q], &p).contains("quality length 59 does not match"));
    }

    /// `U` folds to `T` and case is ignored, so neither is an error, and both
    /// spellings denoise to the same sequence as the plain one.
    #[test]
    fn accepts_lowercase_and_u() {
        let base = seq(2, 80);
        let rna = base.to_ascii_lowercase().replace('t', "u");
        let r = dada_uniques(&[input(&rna, 10)], &default_params()).unwrap();
        assert_eq!(r.clusters.len(), 1);
        assert_eq!(r.clusters[0].sequence, encoded(&base));
    }

    // ---- 2. Error-model extension (#102) ----

    fn with_mean_q(seq: &str, abundance: u32, mean_q_times_10: u32) -> RawInput {
        // Integer sums: mean = sum / abundance.
        let sum = mean_q_times_10 * abundance / 10;
        RawInput {
            quals: Some(vec![sum; seq.len()]),
            ..input(seq, abundance)
        }
    }

    /// The standard workflow: a mean of Q39.4 against a 40-column model. R's
    /// `ceiling` would read that as Q40 and extend; our `round` reads Q39 and
    /// must not, because Q39 is the highest index the model is asked for.
    #[test]
    fn a_mean_that_rounds_into_range_does_not_extend() {
        let s = seq(3, 60);
        let err = vec![0.01; 16 * 40];
        assert!(extend_err_for_quals(&[with_mean_q(&s, 10, 394)], &err, 40).is_none());
        // Control: Q39.6 rounds to Q40, past the last column.
        assert!(extend_err_for_quals(&[with_mean_q(&s, 10, 396)], &err, 40).is_some());
    }

    /// Extension keeps every learned column and repeats the last one.
    #[test]
    fn extension_repeats_the_last_column() {
        let ncol = 3;
        // Row t holds t*10 + q, so every cell is distinct.
        let err: Vec<f64> = (0..16)
            .flat_map(|t| (0..ncol).map(move |q| (t * 10 + q) as f64))
            .collect();
        let (ext, new_ncol) =
            extend_err_for_quals(&[with_mean_q(&seq(4, 60), 1, 50)], &err, ncol).unwrap();
        assert_eq!(new_ncol, 6, "Q5 needs columns 0..=5");
        for t in 0..16 {
            let row = &ext[t * new_ncol..(t + 1) * new_ncol];
            let t = t as f64;
            assert_eq!(
                row,
                [
                    t * 10.0,
                    t * 10.0 + 1.0,
                    t * 10.0 + 2.0,
                    t * 10.0 + 2.0,
                    t * 10.0 + 2.0,
                    t * 10.0 + 2.0
                ]
            );
        }
    }

    #[test]
    fn inputs_without_quals_never_extend() {
        let err = vec![0.01; 16];
        assert!(extend_err_for_quals(&[input(&seq(5, 60), 3)], &err, 1).is_none());
    }

    // ---- 3-6. Clustering on synthetic pools ----

    /// Two centres 10 substitutions apart, each with one low-abundance
    /// single-substitution variant.
    fn two_centre_pool() -> (Vec<RawInput>, [String; 4]) {
        let a = seq(6, 150);
        let b = mutate(&a, &[5, 20, 35, 50, 65, 80, 95, 110, 125, 140]);
        let a1 = mutate(&a, &[12]);
        let b1 = mutate(&b, &[77]);
        let inputs = vec![
            input(&a, 1000),
            input(&b, 500),
            input(&a1, 2),
            input(&b1, 1),
        ];
        (inputs, [a, b, a1, b1])
    }

    /// Lineage (issue #306): each centre's nearest other centre, with its
    /// substitutions and internal indels; only when asked for.
    #[test]
    fn lineage_reports_nearest_centre_with_substitutions_and_indels() {
        let a = seq(6, 150);
        let b = mutate(&a, &[5, 20, 35, 50, 65, 80, 95, 110, 125, 140]);
        let c = mutate(&b, &[30, 60, 90]);
        // A with one base deleted at 100, plus two substitutions to split on.
        let d = mutate(&format!("{}{}", &a[..100], &a[101..]), &[15, 130]);
        let inputs = vec![
            input(&a, 1000),
            input(&b, 600),
            input(&c, 400),
            input(&d, 300),
        ];
        let mut p = default_params();
        p.lineage = true;
        let r = dada_uniques(&inputs, &p).unwrap();
        assert_eq!(r.clusters.len(), 4, "every centre splits");
        let [ca, cb, cc, cd] = [&a, &b, &c, &d].map(|s| cluster_of(&r, s));
        let near = |ci: usize| r.clusters[ci].nearest.expect("nearest with lineage on");
        let n = |cluster: usize, hamming, indels| Nearest {
            cluster: cluster as u32,
            hamming,
            indels,
        };
        assert_eq!(near(ca), n(cd, 2, 1));
        assert_eq!(near(cb), n(cc, 3, 0));
        assert_eq!(near(cc), n(cb, 3, 0));
        assert_eq!(near(cd), n(ca, 2, 1));
        assert!(matches!(r.clusters[ca].birth_type, BirthType::Initial));
        for ci in [cb, cc, cd] {
            assert!(
                (r.clusters[ci].birth_from as usize) < r.clusters.len()
                    && r.clusters[ci].birth_from as usize != ci
            );
        }
        // Off by default: internal callers (learn-errors) never pay for it.
        let r = dada_uniques(&inputs, &default_params()).unwrap();
        assert!(r.clusters.iter().all(|c| c.nearest.is_none()));
    }

    #[test]
    fn two_centres_split_and_their_variants_map_home() {
        let (inputs, [a, b, ..]) = two_centre_pool();
        let r = dada_uniques(&inputs, &default_params()).unwrap();
        assert_eq!(r.clusters.len(), 2, "one cluster per centre");
        let (ca, cb) = (cluster_of(&r, &a), cluster_of(&r, &b));
        assert_eq!(r.map, vec![Some(ca), Some(cb), Some(ca), Some(cb)]);
        assert_eq!(r.clusters[ca].abundance, 1002);
        assert_eq!(r.clusters[cb].abundance, 501);
        assert!(matches!(r.clusters[cb].birth_type, BirthType::Abundance));
    }

    /// learn-errors feeds `dada_uniques_cached` its own `Raw`s back on every
    /// self-consistency round; reusing them must not change the result.
    #[test]
    fn cached_raws_give_the_same_result_as_fresh() {
        let (inputs, _) = two_centre_pool();
        let p = default_params();
        let (fresh, raws) = dada_uniques_cached(&inputs, None, &p).unwrap();
        let (again, raws) = dada_uniques_cached(&inputs, Some(raws), &p).unwrap();
        let (third, _) = dada_uniques_cached(&inputs, Some(raws), &p).unwrap();
        for r in [&again, &third] {
            assert_eq!(r.map, fresh.map);
            assert_eq!(
                r.pvals
                    .iter()
                    .map(|p| p.map(f64::to_bits))
                    .collect::<Vec<_>>(),
                fresh
                    .pvals
                    .iter()
                    .map(|p| p.map(f64::to_bits))
                    .collect::<Vec<_>>()
            );
            assert_eq!(r.clusters.len(), fresh.clusters.len());
            for (x, y) in r.clusters.iter().zip(&fresh.clusters) {
                assert_eq!(x.sequence, y.sequence);
                assert_eq!((x.reads, x.abundance), (y.reads, y.abundance));
                assert_eq!(x.members, y.members);
            }
        }
    }

    /// One centre and three single-substitution variants with expected
    /// abundance ~1.3 reads each: none can bud at OMEGA_A, but the 3-read one
    /// is unlikely enough to fall below a raised OMEGA_C.
    fn uncorrected_pool() -> Vec<RawInput> {
        let c = seq(7, 150);
        vec![
            input(&c, 2000),
            input(&mutate(&c, &[30]), 3),
            input(&mutate(&c, &[60]), 2),
            input(&mutate(&c, &[90]), 1),
        ]
    }

    /// A unique below OMEGA_C maps to `None`, and the ASV's abundance counts
    /// only the reads `map` assigns to it, while `reads` keeps every member's
    /// (#204). With OMEGA_C = 0 nothing is unassigned, which shows the first
    /// arm's `None` comes from the threshold.
    #[test]
    fn unassigned_uniques_do_not_count_toward_abundance() {
        let inputs = uncorrected_pool();

        let r = dada_uniques(&inputs, &default_params()).unwrap();
        assert_eq!(r.clusters.len(), 1);
        assert_eq!(r.map, vec![Some(0); 4]);
        assert_eq!((r.clusters[0].reads, r.clusters[0].abundance), (2006, 2006));

        let mut strict = default_params();
        strict.omega_c = 0.3;
        let r = dada_uniques(&inputs, &strict).unwrap();
        assert_eq!(r.clusters.len(), 1, "omega_c must not create clusters");
        assert_eq!(r.map, vec![Some(0), None, Some(0), Some(0)]);
        assert!(
            r.pvals[1].unwrap() < 0.3 && r.pvals[2].unwrap() >= 0.3,
            "pvals {:?}",
            r.pvals
        );
        assert_eq!((r.clusters[0].reads, r.clusters[0].abundance), (2006, 2003));
    }

    /// A variant too abundant to be error but nowhere near OMEGA_A: it forms
    /// its own cluster only when flagged as a prior, and then as a Prior birth.
    #[test]
    fn a_prior_buds_at_omega_p_where_a_non_prior_does_not() {
        let c = seq(8, 150);
        let v = mutate(&c, &[40]);
        let mut inputs = vec![input(&c, 2000), input(&v, 10)];

        let r = dada_uniques(&inputs, &default_params()).unwrap();
        assert_eq!(r.clusters.len(), 1, "not significant at OMEGA_A");

        inputs[1].prior = true;
        let r = dada_uniques(&inputs, &default_params()).unwrap();
        assert_eq!(r.clusters.len(), 2);
        let cv = cluster_of(&r, &v);
        assert!(matches!(r.clusters[cv].birth_type, BirthType::Prior));
        assert!(r.clusters[cv].birth_pval < 1e-4);
    }

    // ---- Single-pass partition (#323) ----

    fn single_pass_params() -> DadaParams {
        let mut p = default_params();
        p.partition = Partition::SinglePass;
        p
    }

    /// On a clean two-centre pool the single pass finds what the divisive loop
    /// finds.
    #[test]
    fn single_pass_matches_divisive_on_two_centres() {
        let (inputs, [a, b, ..]) = two_centre_pool();
        let r = dada_uniques(&inputs, &single_pass_params()).unwrap();
        assert_eq!(r.clusters.len(), 2);
        let (ca, cb) = (cluster_of(&r, &a), cluster_of(&r, &b));
        assert_eq!(r.map, vec![Some(ca), Some(cb), Some(ca), Some(cb)]);
        assert_eq!(r.clusters[ca].abundance, 1002);
        assert_eq!(r.clusters[cb].abundance, 501);
        assert!(matches!(r.clusters[cb].birth_type, BirthType::Abundance));
        assert_eq!(r.clusters[cb].birth_from as usize, ca);
    }

    /// The prior test applies under the single pass as under the divisive loop.
    #[test]
    fn single_pass_prior_birth() {
        let c = seq(8, 150);
        let v = mutate(&c, &[40]);
        let mut inputs = vec![input(&c, 2000), input(&v, 10)];
        let r = dada_uniques(&inputs, &single_pass_params()).unwrap();
        assert_eq!(r.clusters.len(), 1);
        inputs[1].prior = true;
        let r = dada_uniques(&inputs, &single_pass_params()).unwrap();
        assert_eq!(r.clusters.len(), 2);
        assert!(matches!(
            r.clusters[cluster_of(&r, &v)].birth_type,
            BirthType::Prior
        ));
    }

    /// The single pass prices a raw against its centre's own reads, not the
    /// cluster's total (#323). A 36-read variant is significant against the
    /// 1000-read centre alone, but not once 100 ten-read variants have joined
    /// the cluster and doubled its reads, which is what the divisive loop sees.
    #[test]
    fn single_pass_prices_against_the_centres_own_reads() {
        let c = seq(9, 150);
        let v = mutate(&c, &[75]);
        let mut inputs = vec![input(&c, 1000), input(&v, 36)];
        for pos in (0..150).filter(|&p| p != 75).take(100) {
            inputs.push(input(&mutate(&c, &[pos]), 10));
        }
        let r = dada_uniques(&inputs, &default_params()).unwrap();
        assert_eq!(r.clusters.len(), 1, "divisive: cluster reads absorb v");
        let r = dada_uniques(&inputs, &single_pass_params()).unwrap();
        assert_eq!(r.clusters.len(), 2, "single pass: v is born");
        assert_ne!(cluster_of(&r, &v), cluster_of(&r, &c));
    }

    /// Greedy locks (#323): a raw a newly born centre alone expects more reads
    /// of than were observed is skipped by later centres, as under the divisive
    /// loop, so the two partitions align the same pairs here. Without the
    /// locks, C would also be aligned against B's five variants.
    #[test]
    fn single_pass_applies_greedy_locks_like_divisive() {
        let a = seq(11, 150);
        let b = mutate(&a, &[5, 20, 35, 50, 65, 80, 95, 110, 125, 140]);
        let c = seq(12, 150);
        let mut inputs = vec![input(&a, 10_000), input(&b, 5_000), input(&c, 1_000)];
        for pos in [12, 27, 42, 57, 72] {
            inputs.push(input(&mutate(&a, &[pos]), 2));
            inputs.push(input(&mutate(&b, &[pos + 1]), 2));
        }
        let div = dada_uniques(&inputs, &default_params()).unwrap();
        let sp = dada_uniques(&inputs, &single_pass_params()).unwrap();
        assert_eq!(div.clusters.len(), 3);
        assert_eq!(sp.clusters.len(), 3);
        assert_eq!(sp.map, div.map);
        // 13 raws against A, 7 against B (A and A's locked variants skipped),
        // and only C itself against C.
        assert_eq!(sp.nalign, 13 + 7 + 1);
        assert_eq!(sp.nalign, div.nalign);
    }

    /// `--reassign` (#323): one DADA2 shuffle after the pass, priced against
    /// cluster reads. X is equally far from A (1000 reads) and B (900 reads),
    /// so the pass puts it with A's larger centre. B's twenty 10-read variants
    /// make B the larger cluster, so the shuffle moves X there, as the divisive
    /// loop places it.
    #[test]
    fn single_pass_reassign_moves_to_the_larger_cluster() {
        let a = seq(13, 150);
        let diffs = [5, 20, 35, 50, 65, 80, 95, 110, 125, 140];
        let b = mutate(&a, &diffs);
        let x = mutate(&a, &diffs[..5]);
        let mut inputs = vec![input(&a, 1000), input(&b, 900), input(&x, 1)];
        for pos in (0..150).filter(|p| !diffs.contains(p)).take(20) {
            inputs.push(input(&mutate(&b, &[pos]), 10));
        }
        let xi = 2;
        let home = |r: &DadaResult, s: &str| r.map[xi] == Some(cluster_of(r, s));

        let sp = dada_uniques(&inputs, &single_pass_params()).unwrap();
        assert_eq!(sp.clusters.len(), 2);
        assert!(home(&sp, &a), "single pass: X joins the larger centre");

        let mut p = single_pass_params();
        p.reassign = true;
        let re = dada_uniques(&inputs, &p).unwrap();
        assert_eq!(re.clusters.len(), 2);
        assert!(home(&re, &b), "reassign: X moves to the larger cluster");

        let div = dada_uniques(&inputs, &default_params()).unwrap();
        assert!(home(&div, &b), "divisive places X with B");
    }

    /// `--birth-rule unoise` (#323): skew ≤ β(d) = 1/2^(2d+1) absorbs, with d
    /// counting substitutions and internal gap columns; otherwise a unique at
    /// or above `--min-abund` becomes a centre and one below is unassigned.
    #[test]
    fn unoise_rule_absorbs_by_skew_and_counts_gaps() {
        let a = seq(14, 150);
        let v1 = mutate(&a, &[40]); // d=1, skew 0.1 <= 1/8: absorbed
        let v2 = mutate(&a, &[80]); // d=1, skew 0.2 > 1/8: born
        let del1 = format!("{}{}", &a[..100], &a[101..]); // d=1, skew 0.1: absorbed
        let del2 = format!("{}{}", &a[..60], &a[62..]); // d=2, skew 0.05 > 1/32: born
        let far = seq(15, 150); // unrelated, 3 reads < min_abund: unassigned
        let inputs = vec![
            input(&a, 1000),
            input(&v1, 100),
            input(&v2, 200),
            input(&del1, 100),
            input(&del2, 50),
            input(&far, 3),
        ];
        let mut p = single_pass_params();
        p.birth_rule = BirthRule::Unoise;
        p.min_abund = 8;
        let r = dada_uniques(&inputs, &p).unwrap();
        assert_eq!(r.clusters.len(), 3);
        let (ca, cv2, cdel2) = (
            cluster_of(&r, &a),
            cluster_of(&r, &v2),
            cluster_of(&r, &del2),
        );
        assert_eq!(
            r.map,
            vec![Some(ca), Some(ca), Some(cv2), Some(ca), Some(cdel2), None]
        );
        assert_eq!(r.clusters[ca].abundance, 1200);
    }

    /// The UNOISE rule counts reads as UNOISE3's `-otutab` does: each raw to
    /// its highest-identity centre at 97% or more, whatever absorbed it. Y
    /// qualifies only for A (d = 3) but is closer to B (d = 2). X qualifies
    /// for neither and is below `--min-abund`, but is 1 base from B.
    #[test]
    fn unoise_rule_counts_reads_to_the_nearest_centre() {
        let a = seq(17, 150);
        let b = mutate(&a, &[10, 70, 130]); // skew 0.02 > 1/128: born
        let y = mutate(&a, &[10, 70, 100]); // A: 0.001 <= 1/128; B: 0.05 > 1/32
        let x = mutate(&a, &[10, 70, 130, 100]); // A: 0.005 > 1/512; B: 0.25 > 1/8
        let far = seq(19, 150);
        let inputs = vec![
            input(&a, 1000),
            input(&b, 20),
            input(&y, 1),
            input(&x, 5),
            input(&far, 3),
        ];
        let mut p = single_pass_params();
        p.birth_rule = BirthRule::Unoise;
        p.min_abund = 8;
        let r = dada_uniques(&inputs, &p).unwrap();
        assert_eq!(r.clusters.len(), 2);
        let (ca, cb) = (cluster_of(&r, &a), cluster_of(&r, &b));
        assert_eq!(r.map, vec![Some(ca), Some(cb), Some(cb), Some(cb), None]);
        assert_eq!(r.clusters[cb].abundance, 26);
    }

    /// The UNOISE rule counts every absorbed member's reads, as UNOISE3 does:
    /// OMEGA_C does not drop them. Under the same OMEGA_C, divisive drops one.
    #[test]
    fn unoise_rule_ignores_omega_c() {
        let inputs = uncorrected_pool();
        let mut p = single_pass_params();
        p.birth_rule = BirthRule::Unoise;
        p.min_abund = 8;
        p.omega_c = 0.3;
        let r = dada_uniques(&inputs, &p).unwrap();
        assert_eq!(r.clusters.len(), 1);
        assert!(r.pvals[1].unwrap() < 0.3, "pvals {:?}", r.pvals);
        assert_eq!(r.map, vec![Some(0); 4]);
        assert_eq!(r.clusters[0].abundance, 2006);

        let mut strict = default_params();
        strict.omega_c = 0.3;
        let div = dada_uniques(&inputs, &strict).unwrap();
        assert_eq!(div.map[1], None, "divisive applies OMEGA_C");
    }
}
