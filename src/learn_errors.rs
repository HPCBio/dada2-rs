//! Error model learning — iterative self-consistency estimation.
//!
//! Mirrors R's `learnErrors()`: given a set of dereplicated samples (supplied
//! as the JSON output from the `subsample` subcommand), this module runs the
//! DADA2 algorithm iteratively, accumulating transition counts and re-fitting
//! the error model until convergence.
//!
//! ## Output
//! [`LearnErrorsResult`] contains three flat row-major matrices (16 × `nq`):
//! - `trans`   — accumulated transition *counts* from the final iteration.
//! - `err_in`  — error *rates* fed into the last DADA run.
//! - `err_out` — error *rates* estimated from `trans` via the chosen error function.

use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::cluster_trace::TraceParams;
use crate::containers::Raw;
use crate::dada::{DadaParams, RawInput, dada_uniques_cached};
use crate::derep::dereplicate;
use crate::error_models::{
    LoessConfig, LoessSurface, accumulate_trans, binned_qual_errfun, external_errfun, loess_errfun,
    noqual_errfun, pacbio_errfun,
};
use crate::kmers::{assign_kmer, kmer_dist};
use crate::metrics::{LearnPass, RunMetrics};
use crate::misc::WithPath;
use crate::misc::nt_encode;
use crate::nwalign::{AlignBuffers, AlignParams, raw_align_with_buf};

// ---------------------------------------------------------------------------
// Public parameter types
// ---------------------------------------------------------------------------

/// Diagnostic and trace output options for [`learn_errors`].
pub struct LearnDiagOptions<'a> {
    pub verbose: bool,
    pub diag_dir: Option<&'a Path>,
    pub cluster_trace_dir: Option<&'a Path>,
    pub trace_params: TraceParams,
}

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

// TODO: check why these aren't used
#[allow(dead_code)]
const MIN_ERR: f64 = 1e-7;
#[allow(dead_code)]
const MAX_ERR: f64 = 0.25;

// ---------------------------------------------------------------------------
// Error function selection
// ---------------------------------------------------------------------------

/// Which error model fitting function to apply to the accumulated transition matrix.
///
/// All variants except `External` carry a [`LoessConfig`] — for `Loess` it
/// controls the surface choice and rate-clamp bounds; for `Noqual`, `BinnedQual`,
/// and `PacBio` only the clamp bounds are consulted (and, in `PacBio`'s
/// LOESS-fallback path, the surface).
#[derive(Clone, Debug)]
pub enum ErrFun {
    /// Locally-weighted polynomial regression (default for Illumina).
    Loess { config: LoessConfig },
    /// Quality-score-free: one rate per transition type, broadcast across all Q.
    Noqual {
        pseudocount: f64,
        config: LoessConfig,
    },
    /// Piecewise linear interpolation between anchor quality bins.
    BinnedQual { bins: Vec<f64>, config: LoessConfig },
    /// PacBio-specific model.
    PacBio { config: LoessConfig },
    /// User-supplied command that reads a trans TSV and writes an err TSV.
    /// See [`external_errfun`] for the wire format.
    External { command: String },
}

impl ErrFun {
    /// Apply the error function to a transition count matrix and return error rates (16 × nq).
    pub fn apply(&self, trans: &[u32], nq: usize) -> Result<Vec<f64>, String> {
        let qual_scores: Vec<f64> = (0..nq).map(|q| q as f64).collect();
        match self {
            ErrFun::Loess { config } => loess_errfun(trans, &qual_scores, config),
            ErrFun::Noqual {
                pseudocount,
                config,
            } => Ok(noqual_errfun(trans, nq, *pseudocount, config)),
            ErrFun::BinnedQual { bins, config } => {
                binned_qual_errfun(trans, &qual_scores, bins, config)
            }
            ErrFun::PacBio { config } => pacbio_errfun(trans, &qual_scores, config),
            ErrFun::External { command } => external_errfun(trans, nq, command),
        }
    }

    /// The `--errfun` token this variant was built from.
    pub fn name(&self) -> &'static str {
        match self {
            ErrFun::Loess { .. } => "loess",
            ErrFun::Noqual { .. } => "noqual",
            ErrFun::BinnedQual { .. } => "binned-qual",
            ErrFun::PacBio { .. } => "pacbio",
            ErrFun::External { .. } => "external",
        }
    }
}

// ---------------------------------------------------------------------------
// Input-quality guard (issue #98)
// ---------------------------------------------------------------------------

/// Whether the input's quality scores suit the chosen built-in errfun,
/// embedded in the error-model JSON as `input_quality`.
///
/// Binned detection reads only single-read uniques: their quality sum *is* the
/// read's raw quality vector, whereas multi-read uniques are averaged and
/// smear between the bins (#98). It uses the same rule as `summary`
/// ([`crate::summary::judge_binned`]), so the two cannot disagree.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct InputQuality {
    /// Single-read uniques with quality scores: the evidence for `is_binned`.
    pub single_read_uniques: u64,
    /// Distinct quality values across those uniques.
    pub distinct_quality_values: Vec<u8>,
    /// `None` when there were no single-read uniques to judge.
    pub is_binned: Option<bool>,
    /// Highest quality column of the transition matrix (`nq - 1`); `pacbio`
    /// fits its Q93 model only when this is 93.
    pub max_quality: usize,
    /// Keys of the mismatch warnings issued; empty when the errfun fits.
    pub warnings: Vec<String>,
}

/// Check the input's quality scores against `errfun` and return the record
/// plus `(key, message)` warnings. `external` and `noqual` are never warned
/// about: one is the user's own model, the other ignores quality.
pub fn check_input_quality(
    all_inputs: &[Vec<RawInput>],
    errfun: &ErrFun,
) -> (InputQuality, Vec<(String, String)>) {
    let mut seen = [false; 256];
    let mut single_read_uniques = 0u64;
    for r in all_inputs.iter().flatten() {
        if r.abundance != 1 {
            continue;
        }
        if let Some(q) = r.quals.as_deref() {
            single_read_uniques += 1;
            for &v in q {
                seen[v.min(255) as usize] = true;
            }
        }
    }
    let distinct: Vec<u8> = (0..=255u8).filter(|&q| seen[q as usize]).collect();
    let is_binned = (single_read_uniques > 0).then(|| {
        crate::summary::judge_binned(distinct.len(), crate::summary::DEFAULT_BINNED_THRESHOLD)
    });
    let max_quality = detect_nq(all_inputs) - 1;
    let levels = distinct
        .iter()
        .map(u8::to_string)
        .collect::<Vec<_>>()
        .join(",");

    let mut warnings = Vec::new();
    let name = errfun.name();
    if matches!(errfun, ErrFun::Loess { .. } | ErrFun::PacBio { .. }) && is_binned == Some(true) {
        warnings.push((
            "binned-input".to_string(),
            format!(
                "the input's quality scores are binned ({} levels: {levels}), but \
                 --errfun {name} fits a smooth curve through them and misestimates the \
                 rates between bins. Use --errfun binned-qual --binned-quals {levels}, \
                 or --errfun external for a model of your own.",
                distinct.len()
            ),
        ));
    }
    if matches!(errfun, ErrFun::PacBio { .. }) && max_quality != 93 {
        // R's PacBioErrfun says this too, as a message().
        warnings.push((
            "pacbio-no-q93".to_string(),
            format!(
                "the max quality score of 93 was not detected (max is Q{max_quality}), \
                 so --errfun pacbio skips its Q93 model and fits plain LOESS, the same \
                 as --errfun loess."
            ),
        ));
    }
    if matches!(errfun, ErrFun::BinnedQual { .. }) && is_binned == Some(false) {
        warnings.push((
            "unbinned-input".to_string(),
            format!(
                "--errfun binned-qual was given, but the input's quality scores are not \
                 binned ({} distinct values; binned schemes have at most {}). Use \
                 --errfun loess, or --errfun pacbio for PacBio HiFi.",
                distinct.len(),
                crate::summary::DEFAULT_BINNED_THRESHOLD
            ),
        ));
    }

    let record = InputQuality {
        single_read_uniques,
        distinct_quality_values: distinct,
        is_binned,
        max_quality,
        warnings: warnings.iter().map(|(k, _)| k.clone()).collect(),
    };
    (record, warnings)
}

// ---------------------------------------------------------------------------
// Result type
// ---------------------------------------------------------------------------

/// Output of [`learn_errors`].
pub struct LearnErrorsResult {
    /// Flat row-major 16 × `nq` accumulated transition count matrix.
    pub trans: Vec<u32>,
    /// Flat row-major 16 × `nq` error-rate matrix used as input to the last DADA run.
    pub err_in: Vec<f64>,
    /// Flat row-major 16 × `nq` error-rate matrix estimated from `trans`.
    pub err_out: Vec<f64>,
    /// Number of quality-score columns.
    pub nq: usize,
    /// Whether the model converged within `max_consist` iterations.
    pub converged: bool,
    /// Number of iterations completed.
    pub iterations: usize,
    /// Why the iteration loop stopped.
    pub stop_reason: StopReason,
    /// Wall time of the init pass and each iteration (issue #338).
    pub passes: Vec<LearnPass>,
    /// Each sample's dada run metrics as `(pass, sample index, metrics)`;
    /// empty unless `DadaParams::measure` is enabled.
    pub runs: Vec<SampleRun>,
}

/// One sample's dada run metrics from one pass of the learn loop.
pub type SampleRun = (usize, usize, RunMetrics);

/// Parameters captured from a `learn-errors` / `errors-from-sample` run, embedded
/// in the JSON output for provenance and downstream consistency checks.
///
/// All fields here either feed `dada_uniques` directly or determine how the
/// transition counts that produced this err model were generated. Embedding them
/// lets a downstream `dada` invocation either (a) warn when its own CLI flags
/// disagree with what learned the model, or (b) opt-in inherit them so the same
/// parameter vector is used end-to-end.
///
/// `Deserialize` is permissive (`#[serde(default)]` everywhere) so error-model
/// JSON files written before this field existed still load.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct LearnedErrParams {
    /// Error-estimation function name as a stable string token: `"loess"`,
    /// `"noqual"`, `"binned-qual"`, or `"pacbio"`.
    #[serde(default)]
    pub errfun: String,
    /// Pseudocount for `noqual` errfun (None for other variants).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub errfun_pseudocount: Option<f64>,
    /// Quality-score bin edges for `binned-qual` errfun (None for others).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub errfun_bins: Option<Vec<f64>>,
    /// User-supplied command for `external` errfun (None for others).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub errfun_cmd: Option<String>,
    /// Maximum self-consistency iterations the model was allowed to run.
    #[serde(default)]
    pub max_consist: usize,

    // ---- DadaParams: significance / fold thresholds ----
    #[serde(default)]
    pub omega_a: f64,
    /// `omega_c` is `None` in JSONs produced by `learn-errors` /
    /// `errors-from-sample`: R DADA2 hard-codes `OMEGA_C=0` during error
    /// learning but uses `1e-40` for standalone `dada()`, so the learn-time
    /// value is deliberately not transferred. dada / dada-pooled ignore any
    /// inherited value here and use CLI-or-default instead.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub omega_c: Option<f64>,
    #[serde(default)]
    pub omega_p: f64,
    #[serde(default)]
    pub min_fold: f64,
    #[serde(default)]
    pub min_hamming: u32,
    #[serde(default)]
    pub min_abund: u32,
    #[serde(default)]
    pub detect_singletons: bool,
    #[serde(default)]
    pub use_quals: bool,
    #[serde(default)]
    pub greedy: bool,
    #[serde(default)]
    pub max_clust: usize,

    /// Transitions were counted only for reads passing the k-mer screen to
    /// their center (`--screen-counts`, issue #440). Omitted when false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub screen_counts: bool,

    // ---- AlignParams ----
    #[serde(default)]
    pub match_score: i32,
    #[serde(default)]
    pub mismatch: i32,
    #[serde(default)]
    pub gap_p: i32,
    #[serde(default)]
    pub homo_gap_p: i32,
    #[serde(default)]
    pub use_kmers: bool,
    #[serde(default)]
    pub kdist_cutoff: f64,
    #[serde(default)]
    pub kmer_size: usize,
    #[serde(default)]
    pub band: i32,
    #[serde(default)]
    pub vectorized: bool,
    #[serde(default)]
    pub gapless: bool,
    /// Pairwise-alignment backend the model was learned with (issue #49).
    /// Defaults to `nw` for JSONs produced before this field existed.
    #[serde(default)]
    pub backend: crate::nwalign::AlignBackend,

    /// WFA edit-budget cap the model was learned with (issue #51), in edit
    /// operations; `0` = unbounded. Defaults to 0 for JSONs produced before this
    /// field existed. Only meaningful for the `wfa2` backend.
    #[serde(default)]
    pub wfa_max_edits: i32,

    /// Alignment end model the model was learned with (issue #289). Defaults
    /// to `ends-free` (R's) for JSONs produced before this field existed.
    #[serde(default)]
    pub end_model: crate::nwalign::EndModel,

    /// Affine gap-opening penalty the model was learned with (#309). Defaults
    /// to 0 (linear, R's) for JSONs produced before this field existed.
    #[serde(default)]
    pub gap_open_p: i32,

    /// Pre-alignment screen the model was learned with (experimental).
    ///
    /// This is a genuine error-model parameter, not bookkeeping: `build_trans_mat`
    /// aligns each raw against its center through the **screen**, and a shrouded
    /// pair contributes nothing to the transition counts. Swapping the screen
    /// therefore changes the fitted model — measured at up to **90.9%** relative
    /// difference in `err_out` on the MiSeq SOP (see
    /// `docs/findings/minimizer-screening.md`). A model learned under one screen
    /// and applied under another must be flagged, exactly as a `kdist_cutoff`
    /// mismatch is.
    ///
    /// Defaults to `kmer` for JSONs produced before this field existed, which is
    /// correct: no released version could have learned under any other screen.
    #[serde(default)]
    pub screen_backend: crate::nwalign::ScreenBackend,

    /// Minimizer sketch parameters the model was learned with. Meaningful only
    /// when `screen_backend` is `minimizer`; `0` marks "not recorded", which is
    /// what a pre-field JSON deserialises to.
    #[serde(default)]
    pub minimizer_k: usize,
    #[serde(default)]
    pub minimizer_w: usize,

    /// Loess configuration captured from the errfun. Present for errfuns that
    /// use loess fitting (`loess`, `noqual`, `binned-qual`, `pacbio`); absent
    /// for `external`. Records the resolved surface/cell/clamp values *after*
    /// any CLI overrides on top of `--loess-preset`, so the same JSON
    /// distinguishes runs that differed only in loess settings.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub loess: Option<LoessParams>,
}

/// Loess fitting parameters embedded in [`LearnedErrParams::loess`].
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct LoessParams {
    /// `"direct"` or `"interpolate"`.
    #[serde(default)]
    pub surface: String,
    /// kd-tree cell parameter; only set when `surface == "interpolate"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell: Option<f64>,
    /// Upper clamp applied to off-diagonal error rates.
    #[serde(default)]
    pub max_error_rate: f64,
    /// Lower clamp applied to off-diagonal error rates.
    #[serde(default)]
    pub min_error_rate: f64,
}

impl From<&LoessParams> for LoessConfig {
    /// Rebuild a fitting config from the loess settings recorded in an error
    /// model's `params` block. Used when a later step has to re-fit with the
    /// *same* surface and clamps the model was originally learned under — see
    /// `dada-pseudo --reestimate-err-between-rounds`. An unrecognized surface
    /// string falls back to `direct`, matching this crate's default rather than
    /// failing: the field is `#[serde(default)]` for forward compatibility, so
    /// an empty or unknown value means "written by a version that did not
    /// record it".
    fn from(p: &LoessParams) -> Self {
        let surface = match p.surface.as_str() {
            "interpolate" => LoessSurface::Interpolate {
                // R `loess.control(cell = 0.2)`, same fallback as
                // `resolve_loess_config` in commands/errors.rs.
                cell: p.cell.unwrap_or(0.2),
            },
            _ => LoessSurface::Direct,
        };
        LoessConfig {
            surface,
            max_error_rate: p.max_error_rate,
            min_error_rate: p.min_error_rate,
        }
    }
}

impl From<&LoessConfig> for LoessParams {
    fn from(c: &LoessConfig) -> Self {
        let (surface, cell) = match c.surface {
            LoessSurface::Direct => ("direct".to_string(), None),
            LoessSurface::Interpolate { cell } => ("interpolate".to_string(), Some(cell)),
        };
        LoessParams {
            surface,
            cell,
            max_error_rate: c.max_error_rate,
            min_error_rate: c.min_error_rate,
        }
    }
}

/// Outcome of the self-consistency iteration in `learn_errors`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum StopReason {
    /// New err matrix bit-exactly matched a prior iteration's input —
    /// either a fixed point or a longer cycle. Mirrors R DADA2.
    Converged,
    /// Reached `max_consist` without finding a bit-exact match.
    MaxConsistReached,
}

// ---------------------------------------------------------------------------
// FASTQ loading with subsampling
// ---------------------------------------------------------------------------

fn is_gz(path: &Path) -> bool {
    path.extension().and_then(|e| e.to_str()) == Some("gz")
}

/// Load one `Vec<RawInput>` per sample from raw FASTQ (dereplicated on the fly)
/// or from pre-dereplicated derep/sample JSON (`.json` / `.json.gz`), matching
/// the input flexibility of the `dada` subcommand.
///
/// Files are processed in order (or shuffled when `randomize` is true) and
/// processing stops once the cumulative base count reaches `nbases`.
/// True when `path` names a JSON file (`.json` or `.json.gz`), i.e. a
/// pre-dereplicated derep/sample file rather than raw FASTQ.
fn is_json_path(path: &Path) -> bool {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
    ext == "json"
        || path
            .file_stem()
            .and_then(|s| Path::new(s).extension())
            .and_then(|e| e.to_str())
            == Some("json")
}

/// Flatten a dereplicated FASTQ into `RawInput`s (uniques carry per-position
/// quality sums, matching the derep/sample JSON `qual_sum` representation).
fn derep_to_inputs(derep: crate::derep::Derep) -> Vec<RawInput> {
    derep
        .uniques
        .into_iter()
        .enumerate()
        .map(|(i, (seq, count))| RawInput {
            seq: String::from_utf8(seq).unwrap_or_default(),
            abundance: count as u32,
            prior: false,
            quals: Some(derep.quals[i].clone()),
        })
        .collect()
}

/// Load a single pre-dereplicated derep/sample JSON file as `RawInput`s,
/// applying the same defensive abundance sort as [`load_derep_samples`].
fn load_derep_json(path: &Path) -> io::Result<Vec<RawInput>> {
    let sample: SampleJson = crate::misc::read_tagged_json(path, &["derep", "sample"])
        .with_path(path)
        .map_err(|e| {
            io::Error::new(e.kind(), format!("failed to parse {}: {e}", path.display()))
        })?;
    let already_sorted = sample.sort_order.as_deref() == Some("abundance_desc");
    let mut inputs: Vec<RawInput> = sample
        .uniques
        .into_iter()
        .map(|u| RawInput {
            quals: Some(u.qual_sum),
            seq: u.sequence,
            abundance: u.count as u32,
            prior: false,
        })
        .collect();
    if !already_sorted {
        inputs.sort_by_key(|a| std::cmp::Reverse(a.abundance));
    }
    Ok(inputs)
}

pub fn load_fastq_samples(
    paths: &[PathBuf],
    nbases: u64,
    randomize: bool,
    seed: Option<u64>,
    phred_offset: u8,
    pool: &rayon::ThreadPool,
    verbose: bool,
) -> io::Result<Vec<Vec<RawInput>>> {
    let mut ordered: Vec<&PathBuf> = paths.iter().collect();
    if randomize {
        use rand::SeedableRng as _;
        use rand::seq::SliceRandom as _;
        if let Some(s) = seed {
            ordered.shuffle(&mut rand::rngs::SmallRng::seed_from_u64(s));
        } else {
            ordered.shuffle(&mut rand::thread_rng());
        }
    }

    let mut all_inputs = Vec::new();
    let mut total_bases: u64 = 0;

    for path in ordered {
        // Accept both raw FASTQ and pre-dereplicated derep/sample JSON, like the
        // `dada` subcommand does. Without this, passing a `.derep.json.gz` here
        // feeds JSON into the FASTQ parser and fails with "invalid name prefix".
        let inputs: Vec<RawInput> = if is_json_path(path) {
            load_derep_json(path)?
        } else if is_gz(path) {
            derep_to_inputs(dereplicate(
                MultiGzDecoder::new(File::open(path)?),
                phred_offset,
                pool,
                verbose,
            )?)
        } else {
            derep_to_inputs(dereplicate(File::open(path)?, phred_offset, pool, verbose)?)
        };

        let file_bases: u64 = inputs
            .iter()
            .map(|r| r.seq.len() as u64 * r.abundance as u64)
            .sum();

        if verbose {
            eprintln!(
                "[learn-errors] loaded {} unique(s) from {} ({} bases)",
                inputs.len(),
                path.display(),
                file_bases,
            );
        }

        all_inputs.push(inputs);
        total_bases += file_bases;

        if total_bases >= nbases {
            if verbose {
                eprintln!(
                    "[learn-errors] reached {} bases after {} file(s); stopping subsampling",
                    total_bases,
                    all_inputs.len(),
                );
            }
            break;
        }
    }

    Ok(all_inputs)
}

// ---------------------------------------------------------------------------
// JSON-backed sample loading (for errors-from-sample)
// ---------------------------------------------------------------------------

/// Wire format for one unique sequence in a derep/sample JSON file.
#[derive(Deserialize)]
struct UniqueEntryJson {
    sequence: String,
    count: u64,
    /// Per-position integer Phred SUM; mean recovered as sum/count on demand.
    qual_sum: Vec<u32>,
}

/// Top-level structure of a derep/sample JSON file.
#[derive(Deserialize)]
struct SampleJson {
    #[serde(default)]
    sort_order: Option<String>,
    uniques: Vec<UniqueEntryJson>,
}

/// Load pre-computed derep JSON files (from `sample` or `derep`) as samples
/// for error learning.
///
/// Each file is expected to have the same structure written by the `derep` and
/// `sample` subcommands: a top-level object with an `"uniques"` array of
/// `{sequence, count, mean_quality}` entries.
pub fn load_derep_samples(paths: &[PathBuf]) -> io::Result<Vec<Vec<RawInput>>> {
    paths
        .iter()
        .map(|path| {
            let sample: SampleJson = crate::misc::read_tagged_json(path, &["derep", "sample"])
                .with_path(path)
                .map_err(|e| {
                    io::Error::new(e.kind(), format!("failed to parse {}: {e}", path.display()))
                })?;

            let already_sorted = sample.sort_order.as_deref() == Some("abundance_desc");
            let mut inputs: Vec<RawInput> = sample
                .uniques
                .into_iter()
                .map(|u| RawInput {
                    quals: Some(u.qual_sum),
                    seq: u.sequence,
                    abundance: u.count as u32,
                    prior: false,
                })
                .collect();
            // Defensive sort: derep JSONs produced by older versions (or by
            // other tools) may not be abundance-sorted. The DADA2 algorithm
            // assumes the most-abundant raw is at index 0 (issue #4).
            // `sort_by_key` is stable so ties preserve the file's original order.
            if !already_sorted {
                inputs.sort_by_key(|a| std::cmp::Reverse(a.abundance));
            }
            Ok(inputs)
        })
        .collect()
}

/// Determine `nq` (number of quality columns) from the maximum rounded quality
/// score seen across all input sets.  Falls back to 41 when no quality data is
/// present.
fn detect_nq(all_inputs: &[Vec<RawInput>]) -> usize {
    let max_q = all_inputs
        .iter()
        .flat_map(|s| s.iter())
        .filter_map(|r| r.quals.as_deref().map(|s| (s, r.abundance)))
        .flat_map(|(s, ab)| {
            s.iter()
                .map(move |&x| (x as f64 / ab as f64).round() as usize)
        })
        .max()
        .unwrap_or(40);
    max_q + 1
}

/// Run R's init pass and return the err_mat to feed into iter-1.
///
/// Matches R `dada.R` `nconsist=0` step:
///   1. `erri <- matrix(1, nrow=16, ncol=...)` — every entry 1.0.
///   2. Run `dada_uniques` with `MAX_CLUST=1` on every sample (no buds; just
///      aligns each raw against cluster 0 to populate transitions).
///   3. Accumulate trans across samples and fit `errorEstimationFunction`.
///   4. Force diagonal rows (A2A, C2C, G2G, T2T) to 1.0 at every q.
///
/// Issue #4 traced the iter-1 over-budding to a different starting err_mat
/// shape than R's; the c3f4e88 shortcut (match=1.0, mismatch=MAX_ERR/3 at
/// every q) closed most of the trans-count gap but left R's per-Q
/// calibration on the table. Running the actual init pass produces a
/// Q-resolved off-diagonal shape derived from real data instead.
///
/// Side effect: populates `raw_cache` so iter 1's encoding + k-mer build is
/// reused.
#[allow(clippy::too_many_arguments)]
fn run_init_pass(
    all_inputs: &[Vec<RawInput>],
    raw_cache: &mut [Option<Vec<Raw>>],
    errfun: &ErrFun,
    dada_params: &mut DadaParams,
    nq: usize,
    verbose: bool,
    screen_counts: bool,
    runs: &mut Vec<SampleRun>,
) -> io::Result<(Vec<f64>, LearnPass)> {
    let align_params = dada_params.align;
    let screen = count_screen(screen_counts, &align_params);
    let t_dada = Instant::now();
    // R: erri = matrix(1, nrow=16, ncol=...). Every entry, not just diagonal.
    let saved_max_clust = dada_params.max_clust;
    dada_params.err_mat = vec![1.0f64; 16 * nq];
    dada_params.err_ncol = nq;
    dada_params.max_clust = 1;

    type InitResults = Vec<(
        usize,
        Result<(Vec<u32>, Option<RunMetrics>, Duration), String>,
    )>;
    let sample_results: InitResults = all_inputs
        .par_iter()
        .zip(raw_cache.par_iter_mut())
        .enumerate()
        .map(|(si, (inputs, cache_slot))| {
            let cached = cache_slot.take();
            let outcome = dada_uniques_cached(inputs, cached, dada_params).map(
                |(mut result, reused_raws)| {
                    *cache_slot = Some(reused_raws);
                    let t_trans = Instant::now();
                    let t = build_trans_mat(inputs, &result, &align_params, nq, screen);
                    (t, result.metrics.take(), t_trans.elapsed())
                },
            );
            (si, outcome)
        })
        .collect();
    let mut pass = LearnPass {
        iteration: 0,
        dada_seconds: t_dada.elapsed().as_secs_f64(),
        ..LearnPass::default()
    };

    dada_params.max_clust = saved_max_clust;

    let mut sample_trans: Vec<Vec<u32>> = Vec::new();
    // Keep the first failure's message. When every sample fails, the aggregate
    // error is useless on its own -- the actionable detail (e.g. "sequence 12
    // contains a non-ACGT base 'N'", issue #101) lives in the per-sample error,
    // which was previously only visible under --verbose.
    let mut first_err: Option<(usize, String)> = None;
    for (si, outcome) in sample_results {
        match outcome {
            Ok((t, m, trans_time)) => {
                sample_trans.push(t);
                pass.trans_thread_seconds += trans_time.as_secs_f64();
                if let Some(m) = m {
                    runs.push((0, si, m));
                }
            }
            Err(e) => {
                if verbose {
                    eprintln!(
                        "[learn_errors] init pass sample={}: dada_uniques failed: {}",
                        si + 1,
                        e
                    );
                }
                if first_err.is_none() {
                    first_err = Some((si, e.to_string()));
                }
            }
        }
    }

    if sample_trans.is_empty() {
        let detail = match first_err {
            Some((si, e)) => format!(" First failure (sample {}): {e}", si + 1),
            None => String::new(),
        };
        return Err(io::Error::other(format!(
            "All DADA runs failed during init pass; cannot estimate error model.{detail}"
        )));
    }

    let t_fit = Instant::now();
    let refs: Vec<(&[u32], usize)> = sample_trans.iter().map(|t| (t.as_slice(), nq)).collect();
    let (acc_trans, _) = accumulate_trans(&refs);

    let mut new_err = errfun
        .apply(&acc_trans, nq)
        .map_err(|e| io::Error::other(format!("init-pass errfun failed: {e}")))?;

    // R: err[c(1,6,11,16),] <- 1.0 — force self-transitions to 1 at every q.
    // Row indices are 1-based in R; here they are 0,5,10,15 (A2A, C2C, G2G, T2T).
    for &row in &[0usize, 5, 10, 15] {
        for q in 0..nq {
            new_err[row * nq + q] = 1.0;
        }
    }

    pass.fit_seconds = t_fit.elapsed().as_secs_f64();

    if verbose {
        eprintln!("[learn_errors] init pass complete (R nconsist=0)");
    }

    Ok((new_err, pass))
}

/// `(k, cutoff)` for `build_trans_mat` when `--screen-counts` is on.
fn count_screen(on: bool, ap: &AlignParams) -> Option<(usize, f64)> {
    on.then_some((ap.kmer_size, ap.kdist_cutoff))
}

/// Build the 16 × `nq` transition count matrix from a single DADA result.
///
/// For every input raw that was assigned to a cluster, aligns the raw against
/// its cluster center and counts (ref_nt → query_nt) transitions at each
/// quality-score column.
///
/// With `screen = Some((k, cutoff))` a raw is counted only if its k-mer
/// distance to its center is at most `cutoff` (`--screen-counts`, issue #440):
/// cluster 0 is compared unscreened, so reads far from every center keep an
/// alignment there, and at OMEGA_C 0 their mismatches would count as errors.
fn build_trans_mat(
    inputs: &[RawInput],
    result: &crate::dada::DadaResult,
    align_params: &AlignParams,
    nq: usize,
    screen: Option<(usize, f64)>,
) -> Vec<u32> {
    // Build Raw stubs for cluster centers (no quality scores needed).
    let center_raws: Vec<Raw> = result
        .clusters
        .iter()
        .map(|c| Raw::new(c.sequence.clone(), None, 0, false))
        .collect();
    let center_kmers: Vec<Vec<u16>> = match screen {
        Some((k, _)) => center_raws.iter().map(|r| assign_kmer(&r.seq, k)).collect(),
        None => Vec::new(),
    };

    // Parallel reduction: each rayon task builds a private 16*nq trans
    // matrix for a subset of inputs, then we sum them. Each task gets its
    // own AlignBuffers via map_init so buffer reuse holds across the
    // task's items without locking.
    inputs
        .par_iter()
        .enumerate()
        .fold(
            || (vec![0u32; 16 * nq], AlignBuffers::new()),
            |(mut trans, mut buf), (i, inp)| {
                let ci = match result.map[i] {
                    Some(ci) => ci,
                    None => return (trans, buf),
                };
                let sums = match &inp.quals {
                    Some(q) => q.as_slice(),
                    None => return (trans, buf),
                };
                let count = inp.abundance as f64;

                let seq: Vec<u8> = inp.seq.bytes().map(nt_encode).collect();
                if let Some((k, cutoff)) = screen {
                    let c = &center_raws[ci];
                    let d = kmer_dist(
                        &assign_kmer(&seq, k),
                        seq.len(),
                        &center_kmers[ci],
                        c.seq.len(),
                        k,
                    );
                    if d > cutoff {
                        return (trans, buf);
                    }
                }
                let raw_query = Raw::from_qual_sums(seq, Some(sums), inp.abundance, false);
                let raw_center = &center_raws[ci];

                // Align center (ref = al0) against the raw (query = al1).
                if raw_align_with_buf(raw_center, &raw_query, align_params, &mut buf).is_none() {
                    return (trans, buf);
                }
                let al_ref: &[u8] = &buf.al0;
                let al_qry: &[u8] = &buf.al1;
                let reads = inp.abundance;
                let mut qpos = 0usize;

                for alpos in 0..al_ref.len() {
                    let nt0 = al_ref[alpos];
                    let nt1 = al_qry[alpos];
                    let qry_is_nt = matches!(nt1, 1..=4);
                    if matches!(nt0, 1..=4) && qry_is_nt {
                        let q = ((sums[qpos] as f64 / count).round() as usize).min(nq - 1);
                        let row = (nt0 as usize - 1) * 4 + (nt1 as usize - 1);
                        trans[row * nq + q] = trans[row * nq + q].saturating_add(reads);
                    }
                    if nt1 != b'-' {
                        qpos += 1;
                    }
                }
                (trans, buf)
            },
        )
        .map(|(t, _buf)| t)
        .reduce(
            || vec![0u32; 16 * nq],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    *x = x.saturating_add(*y);
                }
                a
            },
        )
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Per-iteration diagnostics
// ---------------------------------------------------------------------------

/// Cluster-count summary for one sample in one iteration.
#[derive(Serialize)]
struct SampleIterDiag {
    sample: usize,
    n_clusters: usize,
    total_reads: u32,
    n_initial: usize,
    n_abundance: usize,
    n_prior: usize,
    n_singleton: usize,
    nalign: u64,
    nshroud: u64,
}

/// Written to `<diag_dir>/iter_NNN.json` after each full iteration.
#[derive(Serialize)]
struct IterDiag {
    iter: usize,
    converged: bool,
    max_delta: f64,
    samples: Vec<SampleIterDiag>,
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Learn an error model from pre-loaded dereplicated samples.
///
/// # Arguments
/// - `all_inputs`    — one `Vec<RawInput>` per sample (from `load_fastq_samples`)
/// - `errfun`        — which error model fitting function to use
/// - `dada_params`   — DADA2 algorithm parameters (error matrix is overwritten each iteration;
///   alignment parameters are taken from `dada_params.align`)
/// - `max_consist`   — maximum self-consistency iterations (R default: 10)
/// - `diag`          — diagnostic/trace output options (verbosity, directories, trace config)
///
/// # Returns
/// [`LearnErrorsResult`] with transition counts and error-rate matrices, or an I/O error.
pub fn learn_errors(
    all_inputs: &[Vec<RawInput>],
    errfun: &ErrFun,
    mut dada_params: DadaParams,
    max_consist: usize,
    screen_counts: bool,
    diag: LearnDiagOptions<'_>,
) -> io::Result<LearnErrorsResult> {
    let LearnDiagOptions {
        verbose,
        diag_dir,
        cluster_trace_dir,
        trace_params,
    } = diag;
    if all_inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "No input samples provided",
        ));
    }

    type SampleResults = Vec<(
        usize,
        Result<(Vec<u32>, crate::dada::DadaResult, Duration), String>,
    )>;

    let nq = detect_nq(all_inputs);

    if verbose {
        eprintln!(
            "[learn_errors] {} sample(s), nq={}, max_consist={}",
            all_inputs.len(),
            nq,
            max_consist,
        );
        eprintln!(
            "[learn_errors] {}",
            crate::nwalign::backend_repr(&dada_params.align)
        );
    }

    dada_params.err_ncol = nq;

    // Per-sample cache of `Vec<Raw>` (encoded sequences + k-mer vectors),
    // reused across outer iterations so we don't re-encode inputs or
    // recompute k-mers on every self-consistency pass. Populated by the
    // init pass below; reused across the main loop.
    let mut raw_cache: Vec<Option<Vec<Raw>>> = (0..all_inputs.len()).map(|_| None).collect();

    // ---- Init pass (R nconsist=0) ----
    // Run dada with all-1.0 err_mat and MAX_CLUST=1 on every sample, fit
    // errfun on the resulting trans, and force diagonal self-transitions
    // to 1.0. This produces iter-1's err_in with the same shape and
    // per-Q calibration that R uses.
    let mut runs: Vec<SampleRun> = Vec::new();
    let (mut err, init_pass) = run_init_pass(
        all_inputs,
        &mut raw_cache,
        errfun,
        &mut dada_params,
        nq,
        verbose,
        screen_counts,
        &mut runs,
    )?;
    let mut passes = vec![init_pass];
    let screen = count_screen(screen_counts, &dada_params.align);

    let mut converged = false;
    let mut iterations = 0usize;
    let mut trans_final = vec![0u32; 16 * nq];
    let mut err_in_final = err.clone();
    let mut err_out_final = err.clone();
    let mut stop_reason = StopReason::MaxConsistReached;
    // History of err matrices used as input to dada in this loop. Mirrors R
    // DADA2's `errs` list (dada.R:264, :391): after estimating each iteration's
    // new_err we check whether it bit-exactly matches any prior input — that
    // catches both fixed points (cycle length 1) and longer cycles natively,
    // replacing the previous tolerance-based check and stall detector.
    let mut err_history: Vec<Vec<f64>> = Vec::with_capacity(max_consist);

    for iter in 0..max_consist {
        iterations = iter + 1;
        err_history.push(err.clone());

        // ---- Run DADA on each sample ----
        // Set the error matrix once per iteration (shared across all samples).
        dada_params.err_mat = err.clone();

        // Parallel pass: each sample runs dada_uniques independently.
        // Rayon's work-stealing distributes threads across samples; if only
        // one sample exists all threads serve its inner b_compare_parallel.
        //
        // `raw_cache` is zipped in so each sample's Raw Vec flows back out of
        // DADA and into the next iteration's call without reallocation.
        let collect_diags = diag_dir.is_some();
        let t_dada = Instant::now();
        let sample_results: SampleResults = all_inputs
            .par_iter()
            .zip(raw_cache.par_iter_mut())
            .enumerate()
            .map(|(si, (inputs, cache_slot))| {
                let cached = cache_slot.take();
                let outcome = dada_uniques_cached(inputs, cached, &dada_params).map(
                    |(result, reused_raws)| {
                        *cache_slot = Some(reused_raws);
                        let t_trans = Instant::now();
                        let t = build_trans_mat(inputs, &result, &dada_params.align, nq, screen);
                        (t, result, t_trans.elapsed())
                    },
                );
                (si, outcome)
            })
            .collect();
        let mut pass = LearnPass {
            iteration: iter + 1,
            dada_seconds: t_dada.elapsed().as_secs_f64(),
            ..LearnPass::default()
        };

        // Serial post-processing: logging and diagnostics.
        let mut sample_trans_pairs: Vec<(Vec<u32>, usize)> = Vec::new();
        let mut sample_diags: Vec<SampleIterDiag> = Vec::new();
        let mut iter_first_err: Option<(usize, String)> = None;

        for (si, outcome) in sample_results {
            match outcome {
                Ok((t, mut result, trans_time)) => {
                    sample_trans_pairs.push((t, nq));
                    pass.trans_thread_seconds += trans_time.as_secs_f64();
                    if let Some(m) = result.metrics.take() {
                        runs.push((iter + 1, si, m));
                    }

                    if verbose {
                        eprintln!(
                            "[learn_errors] iter={} sample={}: {} cluster(s)",
                            iter + 1,
                            si + 1,
                            result.clusters.len(),
                        );
                    }

                    if collect_diags {
                        use crate::containers::BirthType;
                        let total_reads = result.clusters.iter().map(|c| c.reads).sum();
                        let mut diag = SampleIterDiag {
                            sample: si + 1,
                            n_clusters: result.clusters.len(),
                            total_reads,
                            n_initial: 0,
                            n_abundance: 0,
                            n_prior: 0,
                            n_singleton: 0,
                            nalign: result.nalign,
                            nshroud: result.nshroud,
                        };
                        for c in &result.clusters {
                            match c.birth_type {
                                BirthType::Initial => diag.n_initial += 1,
                                BirthType::Abundance => diag.n_abundance += 1,
                                BirthType::Prior => diag.n_prior += 1,
                                BirthType::Singleton => diag.n_singleton += 1,
                            }
                        }
                        sample_diags.push(diag);
                    }

                    if let Some(dir) = cluster_trace_dir {
                        let path = dir.join(format!(
                            "cluster_iter_{:03}_sample_{:03}.json",
                            iter + 1,
                            si + 1,
                        ));
                        if let Err(e) = crate::cluster_trace::write_trace(
                            &path,
                            &format!("sample_{:03}", si + 1),
                            Some(iter + 1),
                            &all_inputs[si],
                            &result,
                            Some(&dada_params.err_mat),
                            nq,
                            trace_params,
                            true, // compact: trace files can be large; minify
                        ) {
                            eprintln!(
                                "[learn_errors] WARN: failed to write cluster trace {}: {e}",
                                path.display(),
                            );
                        } else if verbose {
                            eprintln!("[learn_errors] cluster trace written to {}", path.display());
                        }
                    }
                }
                Err(e) => {
                    if verbose {
                        eprintln!(
                            "[learn_errors] iter={} sample={}: dada_uniques failed: {}",
                            iter + 1,
                            si + 1,
                            e,
                        );
                    }
                    if iter_first_err.is_none() {
                        iter_first_err = Some((si, e.to_string()));
                    }
                }
            }
        }

        if sample_trans_pairs.is_empty() {
            // Same reasoning as the init pass: carry the first underlying error,
            // or the aggregate message tells the user nothing actionable.
            let detail = match iter_first_err {
                Some((si, e)) => format!(" First failure (sample {}): {e}", si + 1),
                None => String::new(),
            };
            return Err(io::Error::other(format!(
                "All DADA runs failed; cannot estimate error model.{detail}"
            )));
        }

        // ---- Accumulate transition matrices ----
        let t_fit = Instant::now();
        let refs: Vec<(&[u32], usize)> = sample_trans_pairs
            .iter()
            .map(|(t, nq)| (t.as_slice(), *nq))
            .collect();
        let (acc_trans, _) = accumulate_trans(&refs);

        // ---- Estimate new error rates ----
        let new_err = errfun
            .apply(&acc_trans, nq)
            .map_err(|e| io::Error::other(format!("errfun failed: {e}")))?;
        pass.fit_seconds = t_fit.elapsed().as_secs_f64();
        passes.push(pass);

        // max_delta is kept for diagnostics only; convergence is decided by
        // bit-exact membership in `err_history` (see below).
        let max_delta = err
            .iter()
            .zip(new_err.iter())
            .map(|(&a, &b)| (a - b).abs())
            .fold(0.0f64, f64::max);

        // ---- Check convergence: bit-exact match against any prior input ----
        // Mirrors R's `any(sapply(errs, identical, err))` (dada.R:391).
        let iter_converged = err_history.iter().any(|prev| prev == &new_err);

        if verbose {
            eprintln!(
                "[learn_errors] iter={}: max |err_in - err_out| = {:.2e}",
                iter + 1,
                max_delta,
            );
        }

        // ---- Write per-iteration diagnostics ----
        if let Some(dir) = diag_dir {
            let diag = IterDiag {
                iter: iter + 1,
                converged: iter_converged,
                max_delta,
                samples: sample_diags,
            };
            let path = dir.join(format!("iter_{:03}.json", iter + 1));
            let json = serde_json::to_string_pretty(&diag).map_err(io::Error::other)?;
            std::fs::write(&path, json)?;
            if verbose {
                eprintln!("[learn_errors] diagnostics written to {}", path.display());
            }
        }

        err_in_final = err.clone();
        trans_final = acc_trans;
        err_out_final = new_err.clone();

        if iter_converged {
            converged = true;
            stop_reason = StopReason::Converged;
            if verbose {
                eprintln!("[learn_errors] converged after {} iteration(s)", iter + 1);
            }
            break;
        }

        err = new_err;
    }

    if !converged && verbose && stop_reason == StopReason::MaxConsistReached {
        eprintln!(
            "[learn_errors] did not converge within {} iteration(s)",
            max_consist
        );
    }

    Ok(LearnErrorsResult {
        trans: trans_final,
        err_in: err_in_final,
        err_out: err_out_final,
        nq,
        converged,
        iterations,
        stop_reason,
        passes,
        runs,
    })
}

/// One iteration of [`learn_indels`].
pub struct IndelIteration {
    /// 0 is the substitution-only partition; later iterations use the
    /// previous iteration's indel rates in λ.
    pub iteration: usize,
    /// Tables summed over the training samples.
    pub opportunities: crate::indel_events::Opportunities,
    /// Rates fitted from `opportunities`.
    pub model: crate::indel_model::IndelModel,
    /// Clusters (ASVs) summed over the training samples.
    pub clusters: usize,
    /// Largest relative change in a fitted rate from the previous iteration.
    pub max_rel_change: Option<f64>,
}

pub struct IndelLearnResult {
    pub history: Vec<IndelIteration>,
    /// The tables repeated a previous iteration's exactly.
    pub converged: bool,
}

/// Learn indel rates for the experimental indel-aware λ (issue #291), staged
/// after the substitution model: `err` (the converged `err_out`) stays fixed,
/// so the substitution model is R's. Iteration 0 tabulates indels against the
/// substitution-only partition; each later iteration denoises with the rates
/// fitted from the one before and re-tabulates. Stops when the tables repeat
/// a previous iteration's exactly, as R's loop does for `trans`, or after
/// `max_iter` iterations. Rates are fitted natively by pooling, or by
/// `fit_cmd` when given (see [`crate::indel_model::IndelModel::fit_external`]). Every iteration's tables are kept, to see whether
/// the fit settles.
pub fn learn_indels(
    all_inputs: &[Vec<RawInput>],
    mut dada_params: DadaParams,
    err: &[f64],
    settings: crate::indel_model::IndelSettings,
    max_iter: usize,
    fit_cmd: Option<&str>,
    verbose: bool,
) -> io::Result<IndelLearnResult> {
    dada_params.err_ncol = err.len() / 16;
    dada_params.err_mat = err.to_vec();
    dada_params.indel_events = true;
    dada_params.indel_model = None;
    let mut history: Vec<IndelIteration> = Vec::new();
    let mut prev_model: Option<crate::indel_model::IndelModel> = None;
    let mut converged = false;
    for iteration in 0..max_iter.max(1) {
        let results: Vec<Result<crate::dada::DadaResult, String>> = all_inputs
            .par_iter()
            .map(|inputs| {
                dada_uniques_cached(inputs, None, &dada_params)
                    .map(|(r, _)| r)
                    .map_err(|e| e.to_string())
            })
            .collect();
        let mut opp = crate::indel_events::Opportunities::default();
        let mut clusters = 0;
        for r in results {
            let r = r.map_err(|e| io::Error::other(format!("indel learning: dada failed: {e}")))?;
            clusters += r.clusters.len();
            if let Some(report) = &r.indels {
                opp.merge(&report.opportunities);
            }
        }
        let model = match fit_cmd {
            Some(cmd) => crate::indel_model::IndelModel::fit_external(&opp, settings, cmd)?,
            None => crate::indel_model::IndelModel::from_opportunities(&opp, settings)?,
        };
        let max_rel_change = prev_model.as_ref().map(|p| model.max_rel_change(p));
        let repeat = history.iter().any(|h| h.opportunities.same_counts(&opp));
        if verbose {
            let ins: u64 = opp.ins_q.events.iter().sum();
            let del: u64 = opp.del_hp.events.iter().sum();
            eprintln!(
                "[learn_errors] indel iter={iteration}: {clusters} cluster(s), {ins} inserted / {del} deleted bases{}{}",
                max_rel_change.map_or(String::new(), |c| format!(", max rate change {c:.2e}")),
                if repeat {
                    ", tables repeat: converged"
                } else {
                    ""
                },
            );
        }
        history.push(IndelIteration {
            iteration,
            opportunities: opp,
            model: model.clone(),
            clusters,
            max_rel_change,
        });
        if repeat {
            converged = true;
            break;
        }
        dada_params.indel_model = Some(std::sync::Arc::new(model.clone()));
        prev_model = Some(model);
    }
    Ok(IndelLearnResult { history, converged })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `--screen-counts` (#440): a read unrelated to every centre sits in
    /// cluster 0 (compared unscreened) and, at OMEGA_C 0, its mismatches are
    /// counted; the screen drops it and keeps the one-substitution reads.
    #[test]
    fn screen_counts_drops_unrelated_cluster0_member() {
        use crate::dada::{DenoiseOpts, dada_uniques};
        use crate::metrics::MeasureLevel;
        use crate::nwalign::{AlignBackend, EndModel, ScreenBackend};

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
        let nq = 41;
        let input = |seq: &str, abundance: u32| RawInput {
            seq: seq.to_string(),
            abundance,
            prior: false,
            quals: Some(vec![30 * abundance; seq.len()]),
        };
        let base = seq(1, 150);
        let mut one_sub = base.clone().into_bytes();
        one_sub[10] = if one_sub[10] == b'A' { b'C' } else { b'A' };
        let one_sub = String::from_utf8(one_sub).unwrap();
        let unrelated = seq(99, 150);
        let inputs = vec![input(&base, 1000), input(&one_sub, 3), input(&unrelated, 1)];

        let align = AlignParams {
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
            use_quals: true,
            greedy: true,
        };
        let err: Vec<f64> = (0..16)
            .flat_map(|t| std::iter::repeat_n(if t / 4 == t % 4 { 0.997 } else { 0.001 }, nq))
            .collect();
        let params = DadaParams::new(align, err, nq, opts, 1, false, MeasureLevel::Off);
        let result = dada_uniques(&inputs, &params).unwrap();
        assert_eq!(result.clusters.len(), 1, "one ASV expected");
        assert_eq!(
            result.map[2],
            Some(0),
            "unrelated read must sit in cluster 0"
        );

        let off_diag = |t: &[u32]| -> u32 {
            (0..16)
                .filter(|r| r / 4 != r % 4)
                .map(|r| t[r * nq..(r + 1) * nq].iter().sum::<u32>())
                .sum()
        };
        let all = build_trans_mat(&inputs, &result, &align, nq, None);
        let screened = build_trans_mat(&inputs, &result, &align, nq, count_screen(true, &align));
        assert_eq!(off_diag(&screened), 3, "only the one-substitution reads");
        assert!(
            off_diag(&all) >= 3 + 20,
            "unscreened counts the unrelated read's mismatches: {}",
            off_diag(&all)
        );
    }

    /// Error-model JSONs written before the cap existed have no `wfa_max_edits`
    /// field; `#[serde(default)]` must load them with the cap unset (0).
    #[test]
    fn learned_err_params_defaults_wfa_max_edits_when_absent() {
        let p: LearnedErrParams = serde_json::from_str("{}").unwrap();
        assert_eq!(
            p.wfa_max_edits, 0,
            "absent field must default to 0 (unbounded)"
        );
    }

    /// A present `wfa_max_edits` is read back, and a round-trip preserves it.
    #[test]
    fn learned_err_params_roundtrips_wfa_max_edits() {
        let p: LearnedErrParams = serde_json::from_str(r#"{"wfa_max_edits": 50}"#).unwrap();
        assert_eq!(p.wfa_max_edits, 50);

        let src = LearnedErrParams {
            wfa_max_edits: 37,
            ..Default::default()
        };
        let json = serde_json::to_string(&src).unwrap();
        let back: LearnedErrParams = serde_json::from_str(&json).unwrap();
        assert_eq!(back.wfa_max_edits, 37);
    }

    /// An error model written before `end_model` existed reads as R's
    /// `ends-free`; a present value round-trips in its kebab-case spelling.
    #[test]
    fn learned_err_params_end_model_default_and_roundtrip() {
        use crate::nwalign::EndModel;
        let p: LearnedErrParams = serde_json::from_str("{}").unwrap();
        assert_eq!(p.end_model, EndModel::EndsFree);
        let p: LearnedErrParams = serde_json::from_str(r#"{"end_model": "free-3p"}"#).unwrap();
        assert_eq!(p.end_model, EndModel::Free3p);

        let src = LearnedErrParams {
            end_model: EndModel::Global,
            ..Default::default()
        };
        let json = serde_json::to_string(&src).unwrap();
        assert!(json.contains(r#""end_model":"global""#), "{json}");
        let back: LearnedErrParams = serde_json::from_str(&json).unwrap();
        assert_eq!(back.end_model, EndModel::Global);
    }

    // --- derep/sample JSON input to learn-errors (issue #68 groundwork) ------

    fn unique_test_pool() -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
    }

    /// A minimal derep JSON with two uniques written to `path`; if `path` ends
    /// in `.gz` the content is gzip-compressed. `sort_order` is declared only
    /// when `declare_sorted` is true, in which case uniques are listed
    /// abundance-descending; otherwise they are listed ascending so a correct
    /// loader must apply the defensive re-sort.
    fn write_derep_json(path: &Path, declare_sorted: bool) {
        use std::io::Write as _;
        let big = serde_json::json!({
            "sequence": "ACGTAC", "count": 5, "qual_sum": [150, 150, 150, 150, 150, 150]
        });
        let small = serde_json::json!({
            "sequence": "TTGGCC", "count": 2, "qual_sum": [60, 60, 60, 60, 60, 60]
        });
        let mut obj = serde_json::json!({
            "dada2_rs_command": "derep",
            "sample": "s",
            "uniques": if declare_sorted { [big.clone(), small.clone()] } else { [small, big] },
        });
        if declare_sorted {
            obj["sort_order"] = serde_json::json!("abundance_desc");
        }
        let bytes = serde_json::to_vec(&obj).unwrap();
        let file = File::create(path).unwrap();
        if is_gz(path) {
            let mut enc = flate2::write::GzEncoder::new(file, flate2::Compression::default());
            enc.write_all(&bytes).unwrap();
            enc.finish().unwrap();
        } else {
            let mut w = std::io::BufWriter::new(file);
            w.write_all(&bytes).unwrap();
            w.flush().unwrap();
        }
    }

    /// `load_fastq_samples` accepts a plain `.json` derep file, parses its
    /// uniques (seq / abundance / qual_sum), and — since `sort_order` is absent
    /// here — applies the defensive abundance-descending sort.
    #[test]
    fn load_fastq_samples_reads_plain_derep_json() {
        let dir = std::env::temp_dir().join(format!("dada2rs_le_json_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("s.derep.json");
        write_derep_json(&path, /* declare_sorted */ false);

        let pool = unique_test_pool();
        let samples = load_fastq_samples(
            std::slice::from_ref(&path),
            u64::MAX,
            false,
            None,
            33,
            &pool,
            false,
        )
        .unwrap();

        assert_eq!(samples.len(), 1, "one input file -> one sample");
        let inputs = &samples[0];
        assert_eq!(inputs.len(), 2);
        // Defensive sort must put the most-abundant unique first (issue #4).
        assert_eq!(inputs[0].seq, "ACGTAC");
        assert_eq!(inputs[0].abundance, 5);
        assert_eq!(inputs[0].quals.as_deref(), Some([150u32; 6].as_slice()));
        assert_eq!(inputs[1].seq, "TTGGCC");
        assert_eq!(inputs[1].abundance, 2);

        std::fs::remove_dir_all(&dir).ok();
    }

    /// A gzipped derep JSON (`.json.gz`) — the format that originally triggered
    /// the noodles-fastq "invalid name prefix" error — is now parsed correctly.
    #[test]
    fn load_fastq_samples_reads_gzipped_derep_json() {
        let dir = std::env::temp_dir().join(format!("dada2rs_le_jsongz_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("s.derep.json.gz");
        write_derep_json(&path, /* declare_sorted */ true);

        let pool = unique_test_pool();
        let samples = load_fastq_samples(
            std::slice::from_ref(&path),
            u64::MAX,
            false,
            None,
            33,
            &pool,
            false,
        )
        .unwrap();

        assert_eq!(samples.len(), 1);
        let inputs = &samples[0];
        assert_eq!(inputs.len(), 2);
        assert_eq!(inputs[0].seq, "ACGTAC");
        assert_eq!(inputs[0].abundance, 5);
        assert_eq!(inputs[1].seq, "TTGGCC");
        assert_eq!(inputs[1].abundance, 2);

        std::fs::remove_dir_all(&dir).ok();
    }

    /// The sample-level `--nbases` budget counts abundance-weighted bases, so a
    /// single high-multiplicity unique can satisfy the budget alone. This is the
    /// accumulation behavior documented under issue #68.
    #[test]
    fn load_fastq_samples_nbases_counts_multiplicity() {
        let dir = std::env::temp_dir().join(format!("dada2rs_le_nbases_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let a = dir.join("a.derep.json");
        let b = dir.join("b.derep.json");
        write_derep_json(&a, true);
        write_derep_json(&b, true);

        // File a contributes 6*5 + 6*2 = 42 bases (multiplicity-weighted).
        // With nbases = 1 the loop must stop after the first file only.
        let pool = unique_test_pool();
        let samples = load_fastq_samples(&[a, b], 1, false, None, 33, &pool, false).unwrap();
        assert_eq!(
            samples.len(),
            1,
            "one file already exceeds the base budget, so accumulation stops"
        );

        std::fs::remove_dir_all(&dir).ok();
    }

    fn unique(abundance: u32, quals: &[u32]) -> RawInput {
        RawInput {
            seq: "A".repeat(quals.len()),
            abundance,
            prior: false,
            quals: Some(quals.to_vec()),
        }
    }

    fn keys(errfun: &ErrFun, inputs: &[Vec<RawInput>]) -> (InputQuality, Vec<String>) {
        let (rec, w) = check_input_quality(inputs, errfun);
        (rec, w.into_iter().map(|(k, _)| k).collect())
    }

    fn loess() -> ErrFun {
        ErrFun::Loess {
            config: LoessConfig::default(),
        }
    }

    /// Binned singletons are detected exactly even though a multi-read unique
    /// averages to off-bin values; continuous input is not judged binned.
    #[test]
    fn check_input_quality_reads_only_single_read_uniques() {
        // Sum 74 over 2 reads = mean 37, off the {12,24,38} bins.
        let binned = vec![vec![
            unique(2, &[74, 48]),
            unique(1, &[12, 24, 38]),
            unique(1, &[38, 38, 24]),
        ]];
        let (rec, k) = keys(&loess(), &binned);
        assert_eq!(rec.single_read_uniques, 2);
        assert_eq!(rec.distinct_quality_values, vec![12, 24, 38]);
        assert_eq!(rec.is_binned, Some(true));
        assert_eq!(k, ["binned-input"]);

        let continuous = vec![vec![unique(1, &(10..40).collect::<Vec<_>>())]];
        let (rec, k) = keys(&loess(), &continuous);
        assert_eq!(rec.is_binned, Some(false));
        assert!(k.is_empty());
    }

    #[test]
    fn check_input_quality_without_singletons_does_not_judge() {
        let inputs = vec![vec![unique(3, &[36, 72, 114])]];
        let (rec, k) = keys(&loess(), &inputs);
        assert_eq!(rec.is_binned, None);
        assert!(k.is_empty());
    }

    #[test]
    fn check_input_quality_warns_per_errfun() {
        let config = LoessConfig::default();
        let binned = vec![vec![unique(1, &[12, 24, 38])]];
        let continuous = vec![vec![unique(1, &(10..40).collect::<Vec<_>>())]];
        let hifi = vec![vec![unique(1, &(20..94).collect::<Vec<_>>())]];
        let pacbio = ErrFun::PacBio { config };
        let bq = ErrFun::BinnedQual {
            bins: vec![12.0, 24.0, 38.0],
            config,
        };
        let noqual = ErrFun::Noqual {
            pseudocount: 1.0,
            config,
        };
        let external = ErrFun::External {
            command: "true".into(),
        };

        assert_eq!(keys(&pacbio, &binned).1, ["binned-input", "pacbio-no-q93"]);
        assert_eq!(keys(&pacbio, &continuous).1, ["pacbio-no-q93"]);
        assert!(keys(&pacbio, &hifi).1.is_empty());
        assert!(keys(&bq, &binned).1.is_empty());
        assert_eq!(keys(&bq, &continuous).1, ["unbinned-input"]);
        for silent in [&noqual, &external] {
            assert!(keys(silent, &binned).1.is_empty());
            assert!(keys(silent, &continuous).1.is_empty());
        }
    }
}
