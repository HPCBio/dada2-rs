//! Error model estimation.
//!
//! Ports the error model functions from R's `errorModels.R`:
//! - `loessErrfun`          → [`loess_errfun`]
//! - `makeBinnedQualErrfun` → [`binned_qual_errfun`]
//! - `PacBioErrfun`         → [`pacbio_errfun`]
//! - `noqualErrfun`         → [`noqual_errfun`]
//! - `inflateErr`           → [`inflate_err`]
//! - `accumulateTrans`      → [`accumulate_trans`]
//! - `getBadBases`          → [`get_bad_bases`]
//! - `isBadBaseFP`          → [`is_bad_base_fp`]
//!
//! ## Transition matrix layout
//!
//! All 16 × `nq` matrices are flat, row-major `Vec<T>`:
//! - Row `nti * 4 + ntj` is the transition from nucleotide `nti` to `ntj`
//!   (A=0, C=1, G=2, T=3).
//! - Columns index quality scores, with column 0 corresponding to Q0.

use std::collections::{HashMap, HashSet};
use std::io;

use statrs::distribution::{DiscreteCDF, Poisson};

use crate::loess::{extrapolate_flat, loess_predict};
// The LOESS smoother, its configuration, and the default clamp bounds now live
// in [`crate::loess`]; re-export the public types so downstream consumers
// (`learn_errors`, the CLI) keep using `error_models::{...}` paths unchanged.
pub use crate::loess::{DEFAULT_MAX_ERROR_RATE, DEFAULT_MIN_ERROR_RATE, LoessConfig, LoessSurface};

// ---------------------------------------------------------------------------
// Private helpers
// ---------------------------------------------------------------------------

/// Expand the 12 off-diagonal estimated rates into the full 16 × `nq` error matrix.
///
/// The 12 off-diagonal rows (0-indexed) are ordered by iterating source
/// nucleotide A→C→G→T and, for each, by destination nucleotide A→C→G→T
/// (skipping the diagonal):
///
/// ```text
/// 0: A→C,  1: A→G,  2: A→T,
/// 3: C→A,  4: C→G,  5: C→T,
/// 6: G→A,  7: G→C,  8: G→T,
/// 9: T→A, 10: T→C, 11: T→G
/// ```
///
/// Diagonal (self-transition) entries are inserted as
/// `1 − ((a + b) + c)`, the order of R's `1 - colSums(est[1:3,])`. Matches R
/// bit for bit where `long double` is `double` (arm64); x86 R sums in 80-bit,
/// which we do not emulate (#120).
fn expand_err_matrix(off_diag: &[f64], nq: usize) -> Vec<f64> {
    debug_assert_eq!(off_diag.len(), 12 * nq);

    let mut err = vec![0.0f64; 16 * nq];

    // (off_row_start, [dest_full_rows], diag_full_row)
    //   full_row = nti * 4 + ntj
    let groups: [(usize, [usize; 3], usize); 4] = [
        (0, [1, 2, 3], 0),     // A: A→C, A→G, A→T; diag=A→A (row 0)
        (3, [4, 6, 7], 5),     // C: C→A, C→G, C→T; diag=C→C (row 5)
        (6, [8, 9, 11], 10),   // G: G→A, G→C, G→T; diag=G→G (row 10)
        (9, [12, 13, 14], 15), // T: T→A, T→C, T→G; diag=T→T (row 15)
    ];

    for (off_start, full_rows, diag_row) in groups {
        for q in 0..nq {
            let vals = [
                off_diag[(off_start) * nq + q],
                off_diag[(off_start + 1) * nq + q],
                off_diag[(off_start + 2) * nq + q],
            ];
            for (k, &fr) in full_rows.iter().enumerate() {
                err[fr * nq + q] = vals[k];
            }
            err[diag_row * nq + q] = 1.0 - ((vals[0] + vals[1]) + vals[2]);
        }
    }

    err
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Estimate error rates using LOESS smoothing of observed transition counts.
///
/// Mirrors R's `loessErrfun(trans)`.  For each of the 12 off-diagonal
/// transition types, fits `log10((errs + 1) / tot) ~ quality` (weighted by
/// `tot`) with `span = 0.75` and `degree = 2`, then converts predictions back
/// with `10^pred`.  Predictions are extrapolated flat outside the data range.
/// Off-diagonal rates are clamped to `[config.min_error_rate, config.max_error_rate]`
/// (default `[1e-7, 0.25]`, as R's errorModels.R:53-56).
/// Diagonal entries are filled as `1 − sum(off-diagonals)`.
///
/// # Arguments
/// - `trans`: flat 16 × `nq` row-major matrix of transition counts
/// - `qual_scores`: quality score value for each column (length `nq`)
/// - `config`: surface + clamp bounds — see [`LoessConfig`]
///
/// # Returns
/// Flat 16 × `nq` row-major error rate matrix, or `Err` if the LOESS fit failed
/// for every transition — see the safety net below.
///
/// # When every fit fails
///
/// A `None` from [`loess_predict`] becomes `NaN` after [`extrapolate_flat`] and
/// is then written out as `min_error_rate`.  That is the right behaviour for an
/// isolated gap, but if it happens for all 12 transitions the result is a
/// uniform `1e-7` matrix that looks like a valid error model and silently
/// destroys downstream inference, so we return `Err` instead.
///
/// Historically that is what happened on any input with five or fewer populated
/// quality columns (issue #95).  The degree fallback in [`loess_predict`] fixes
/// that case and degrades gracefully all the way down to a single populated
/// column, which yields a local constant — a quality-independent model, but an
/// honest one.  In practice, then, this check now only fires when the
/// transition matrix holds no observations at all (every read filtered out, an
/// empty sample list), which previously also produced a silent uniform floor.
pub fn loess_errfun(
    trans: &[u32],
    qual_scores: &[f64],
    config: &LoessConfig,
) -> Result<Vec<f64>, String> {
    let nq = qual_scores.len();
    assert_eq!(trans.len(), 16 * nq, "trans length must be 16 * nq");

    let mut off_diag = vec![0.0f64; 12 * nq];
    let mut off_row = 0usize;
    let mut failed_transitions = 0usize;

    for nti in 0..4usize {
        // Total counts across all destinations for this source nucleotide.
        let tot: Vec<f64> = (0..nq)
            .map(|q| {
                (0..4usize)
                    .map(|ntj| trans[(nti * 4 + ntj) * nq + q] as f64)
                    .sum()
            })
            .collect();

        for ntj in 0..4usize {
            if nti == ntj {
                continue;
            }

            let errs: Vec<f64> = (0..nq)
                .map(|q| trans[(nti * 4 + ntj) * nq + q] as f64)
                .collect();

            // rlogp = log10((errs+1)/tot); NA where tot==0.
            let rlogp: Vec<f64> = (0..nq)
                .map(|q| {
                    if tot[q] == 0.0 {
                        f64::NAN
                    } else {
                        ((errs[q] + 1.0) / tot[q]).log10()
                    }
                })
                .collect();

            let raw_pred = loess_predict(qual_scores, &rlogp, &tot, 0.75, 2, config.surface);
            let filled = extrapolate_flat(raw_pred, nq);

            if !filled.iter().any(|v| v.is_finite()) {
                failed_transitions += 1;
            }

            for q in 0..nq {
                let rate = if filled[q].is_finite() {
                    10.0f64.powf(filled[q])
                } else {
                    config.min_error_rate
                };
                off_diag[off_row * nq + q] = config.clamp(rate);
            }
            off_row += 1;
        }
    }

    if failed_transitions == 12 {
        let populated = (0..nq)
            .filter(|&q| (0..16usize).any(|r| trans[r * nq + q] > 0))
            .count();
        return Err(format!(
            "LOESS fit failed for all 12 transitions: {populated} of {nq} quality \
             columns have any observations. The error model would be uniformly \
             {:e}, which is not usable. Check that reads survived filtering and \
             that the samples contain alignable sequence; if this is \
             binned-quality data, `--errfun binned-qual --binned-quals <values>` \
             fits the observed bins directly.",
            config.min_error_rate
        ));
    }

    Ok(expand_err_matrix(&off_diag, nq))
}

/// Estimate error rates ignoring quality scores.
///
/// Mirrors R's `noqualErrfun(trans, pseudocount=1)`.  Aggregates all
/// transition counts across quality scores, adds `pseudocount` to each row,
/// then estimates rates as `count / total_from_that_nucleotide`.  The same
/// rate is broadcast to every quality-score column.
///
/// This is a compatibility path, not a recommended one: it reproduces the
/// behaviour of pre-DADA2 denoisers that ignored quality scores entirely.
/// Distinct from `USE_QUALS = FALSE`, which changes how `dada` computes lambda
/// rather than making the *model* quality-independent.
///
/// # Divergence from R
/// R's `noqualErrfun` returns `tot.trans / tot.init.nt` **unclamped** — it has
/// no equivalent of `loessErrfun`'s `[1e-7, 0.25]` step. We apply
/// `config.clamp()`, which is the only thing `config` is used for here; no
/// LOESS surface is involved on either side. Measured inert on real data: the
/// twelve off-diagonal rates from the pinned 362-sample MiSeq SOP forward
/// `trans` span 3.7e-4 to 2.4e-3, three orders inside the window at both ends.
/// It could only bite on a transition that is essentially never observed in a
/// very deep run.
///
/// # Arguments
/// - `trans`: flat 16 × `nq` row-major matrix of transition counts
/// - `nq`: number of quality-score columns
/// - `pseudocount`: added to each row sum before computing rates (R default: 1)
/// - `config`: used **only** for `clamp()`; see the divergence note above
///
/// # Returns
/// Flat 16 × `nq` row-major error rate matrix (all columns identical).
pub fn noqual_errfun(trans: &[u32], nq: usize, pseudocount: f64, config: &LoessConfig) -> Vec<f64> {
    assert_eq!(trans.len(), 16 * nq, "trans length must be 16 * nq");

    // obs[r] = sum over quality columns + pseudocount
    let obs: Vec<f64> = (0..16)
        .map(|r| (0..nq).map(|q| trans[r * nq + q] as f64).sum::<f64>() + pseudocount)
        .collect();

    let mut off_diag = vec![0.0f64; 12 * nq];
    let mut off_row = 0usize;

    for nti in 0..4usize {
        let tot_init: f64 = (0..4usize).map(|ntj| obs[nti * 4 + ntj]).sum();

        for ntj in 0..4usize {
            if nti == ntj {
                continue;
            }

            let rate = if tot_init > 0.0 {
                config.clamp(obs[nti * 4 + ntj] / tot_init)
            } else {
                config.min_error_rate
            };

            // Same rate broadcast to every quality column.
            for q in 0..nq {
                off_diag[off_row * nq + q] = rate;
            }
            off_row += 1;
        }
    }

    expand_err_matrix(&off_diag, nq)
}

/// Estimate error rates using piecewise linear interpolation between binned quality scores.
///
/// Mirrors the function returned by R's `makeBinnedQualErrfun(binnedQ)(trans)`.
/// For each off-diagonal transition, the observed rate at each anchor quality
/// score is linearly interpolated between adjacent anchors.  Rates outside the
/// anchor range are extrapolated flat.
///
/// # Arguments
/// - `trans`: flat 16 × `nq` row-major transition count matrix
/// - `qual_scores`: quality score values — **must be consecutive integers 0, 1, 2, …**
/// - `binned_quals`: anchor quality score values (sorted ascending)
///
/// # Errors
/// Returns `Err` if quality scores are not 0-based consecutive integers, or if
/// the observed data range falls outside the anchor range.
pub fn binned_qual_errfun(
    trans: &[u32],
    qual_scores: &[f64],
    binned_quals: &[f64],
    config: &LoessConfig,
) -> Result<Vec<f64>, String> {
    let nq = qual_scores.len();
    assert_eq!(trans.len(), 16 * nq, "trans length must be 16 * nq");

    // Verify that qual_scores are 0, 1, 2, …
    for (i, &q) in qual_scores.iter().enumerate() {
        if (q - i as f64).abs() > 1e-9 {
            return Err(format!(
                "Unexpected Q score series: expected {i} but got {q}"
            ));
        }
    }

    // Determine min/max quality scores that have any observations.
    let col_totals: Vec<f64> = (0..nq)
        .map(|q| (0..16usize).map(|r| trans[r * nq + q] as f64).sum())
        .collect();

    let observed_qs: Vec<f64> = qual_scores
        .iter()
        .enumerate()
        .filter(|&(q, _)| col_totals[q] > 0.0)
        .map(|(_, &v)| v)
        .collect();

    if observed_qs.is_empty() {
        return Err("No observed transitions".to_string());
    }

    let qmax = observed_qs
        .iter()
        .cloned()
        .fold(f64::NEG_INFINITY, f64::max);
    let qmin = observed_qs.iter().cloned().fold(f64::INFINITY, f64::min);
    let bmax = binned_quals
        .iter()
        .cloned()
        .fold(f64::NEG_INFINITY, f64::max);
    let bmin = binned_quals.iter().cloned().fold(f64::INFINITY, f64::min);

    if qmax > bmax {
        return Err(format!(
            "Input data contains quality score {qmax} higher than max binned value {bmax}"
        ));
    }
    if qmin < bmin {
        return Err(format!(
            "Input data contains quality score {qmin} lower than min binned value {bmin}"
        ));
    }

    for (key, message) in check_binned_anchors(&col_totals, binned_quals, qmin, qmax)? {
        warn_once(&key, &message);
    }

    let mut off_diag = vec![0.0f64; 12 * nq];
    let mut off_row = 0usize;

    for nti in 0..4usize {
        let tot: Vec<f64> = (0..nq)
            .map(|q| {
                (0..4usize)
                    .map(|ntj| trans[(nti * 4 + ntj) * nq + q] as f64)
                    .sum()
            })
            .collect();

        for ntj in 0..4usize {
            if nti == ntj {
                continue;
            }

            let errs: Vec<f64> = (0..nq)
                .map(|q| trans[(nti * 4 + ntj) * nq + q] as f64)
                .collect();

            // Observed rate per quality score (NaN where tot == 0).
            let p: Vec<f64> = (0..nq)
                .map(|q| {
                    if tot[q] > 0.0 {
                        errs[q] / tot[q]
                    } else {
                        f64::NAN
                    }
                })
                .collect();

            // Piecewise linear interpolation between adjacent anchor pairs.
            let mut pred = vec![f64::NAN; nq];
            for i in 0..binned_quals.len().saturating_sub(1) {
                let lo_q = binned_quals[i] as usize;
                let hi_q = binned_quals[i + 1] as usize;

                if lo_q >= nq || hi_q >= nq {
                    continue;
                }

                let lo_p = p[lo_q];
                let hi_p = p[hi_q];

                if lo_p.is_finite() && hi_p.is_finite() {
                    // R's seq(loP, hiP, length.out = n): exact endpoints, and
                    // from + k * ((to - from) / n1) between them (#120).
                    let n1 = hi_q - lo_q;
                    let by = (hi_p - lo_p) / n1 as f64;
                    for k in 0..=n1 {
                        pred[lo_q + k] = match k {
                            0 => lo_p,
                            k if k == n1 => hi_p,
                            k => lo_p + k as f64 * by,
                        };
                    }
                }
            }

            // Flat extrapolation outside the anchor range.
            let raw_opt: Vec<Option<f64>> = pred
                .iter()
                .map(|&v| if v.is_finite() { Some(v) } else { None })
                .collect();
            let filled = extrapolate_flat(raw_opt, nq);
            // R stops here (its flat fill indexes an all-NA vector); without
            // this, every rate would silently become `min_error_rate` (#263).
            if !filled.iter().any(|v| v.is_finite()) {
                return Err(format!(
                    "binned-qual: no anchor pair has observations for {}->{} \
                     transitions, so their error rates cannot be estimated",
                    ["A", "C", "G", "T"][nti],
                    ["A", "C", "G", "T"][ntj],
                ));
            }

            for q in 0..nq {
                off_diag[off_row * nq + q] = if filled[q].is_finite() {
                    config.clamp(filled[q])
                } else {
                    config.min_error_rate
                };
            }
            off_row += 1;
        }
    }

    Ok(expand_err_matrix(&off_diag, nq))
}

/// Check binned-quality anchors against the qualities present in `trans`.
///
/// `trans` is indexed by each unique's *mean* quality, so binned reads leave
/// mass spikes at the true bins with a thin smear of averaged columns between
/// them (on NovaSeq 16S: Q37 70%, Q25 3.4%, Q11 1.7%, every other column under
/// 1% except near Q37). An anchor's rate is read from its column alone.
///
/// Returns `(key, message)` warnings, or an error when the model cannot be built:
///
/// - **Error:** an anchor strictly inside the observed range has no
///   observations at all. Every interpolation segment touching it is skipped,
///   so rates across the gap become `min_error_rate`, and the whole model when
///   every segment is affected (#263). R returns `NA` there, or stops.
/// - **Warning** (R `makeBinnedQualErrfun`, #208): the observed minimum or
///   maximum is not an anchor.
/// - **Warning** (dada2-rs only, #263): an anchor in the observed range holds
///   less mass than a non-anchor column within two qualities of it. A real
///   bin is a local spike; an anchor beside a heavier column is almost
///   certainly a mis-stated bin, its rate rests on a handful of transitions,
///   and the model is likely wrong. R builds the same model silently.
///
/// Anchors outside the observed range are silent: NovaSeq's documented Q2 bin
/// is routinely empty after trimming, and the flat fill below the lowest
/// observed anchor is the intended behaviour.
fn check_binned_anchors(
    col_totals: &[f64],
    binned_quals: &[f64],
    qmin: f64,
    qmax: f64,
) -> Result<Vec<(String, String)>, String> {
    let is_anchor = |q: f64| binned_quals.iter().any(|&b| (b - q).abs() < 1e-9);
    let mass = |q: f64| {
        let i = q as usize;
        if q >= 0.0 && i < col_totals.len() {
            col_totals[i]
        } else {
            0.0
        }
    };
    let total: f64 = col_totals.iter().sum();
    let pct = |m: f64| 100.0 * m / total;
    let list = |qs: &[f64]| {
        qs.iter()
            .map(|q| format!("Q{q}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let bins = binned_quals
        .iter()
        .map(|b| format!("{b}"))
        .collect::<Vec<_>>()
        .join(", ");
    let observed: Vec<f64> = (0..col_totals.len())
        .map(|i| i as f64)
        .filter(|&q| mass(q) > 0.0)
        .collect();

    let empty_inside: Vec<f64> = binned_quals
        .iter()
        .copied()
        .filter(|&b| b > qmin && b < qmax && mass(b) == 0.0)
        .collect();
    if !empty_inside.is_empty() {
        return Err(format!(
            "binned values {} lie inside the observed quality range (Q{qmin}-Q{qmax}) \
             but have no observations, so the fit cannot interpolate across them. \
             The bin set ({bins}) probably does not match the data, which has \
             qualities {}; `summary --report` lists the bins present.",
            list(&empty_inside),
            list(&observed),
        ));
    }

    let mut warnings = Vec::new();
    for (label, q) in [("minimum", qmin), ("maximum", qmax)] {
        if !is_anchor(q) {
            warnings.push((
                format!("{label}-not-anchor"),
                format!(
                    "{label} observed quality Q{q} is not one of the supplied binned values \
                     ({bins}); the outermost interpolation anchor on that side has no \
                     observations behind it. Check the bin set against the whole run rather \
                     than a few samples -- `summary --report` reports what is present in the \
                     data it was given."
                ),
            ));
        }
    }
    for &b in binned_quals.iter().filter(|&&b| b >= qmin && b <= qmax) {
        let heavier = (1..=2)
            .flat_map(|d| [b - d as f64, b + d as f64])
            .filter(|&q| !is_anchor(q) && mass(q) > mass(b))
            .max_by(|x, y| mass(*x).total_cmp(&mass(*y)));
        if let Some(q) = heavier {
            warnings.push((
                format!("sparse-anchor-{b}"),
                format!(
                    "binned anchor Q{b} holds {:.3}% of transitions ({:.0}), less than \
                     Q{q} nearby ({:.3}%). Real bins are mass spikes, so the anchors \
                     ({bins}) probably do not match this data's bins, and THE ERROR MODEL \
                     IS LIKELY WRONG: the rates at Q{b} rest on very few transitions. \
                     `summary --report` lists the bins present.",
                    pct(mass(b)),
                    mass(b),
                    pct(mass(q)),
                ),
            ));
        }
    }
    Ok(warnings)
}

/// Print a binned-quality warning once per process. The errfun runs once per
/// self-consistency iteration, and the same mis-stated bins would otherwise
/// repeat every round with slightly different counts.
fn warn_once(key: &str, message: &str) {
    static SEEN: std::sync::OnceLock<std::sync::Mutex<HashSet<String>>> =
        std::sync::OnceLock::new();
    let mut seen = SEEN
        .get_or_init(|| std::sync::Mutex::new(HashSet::new()))
        .lock()
        .unwrap();
    if seen.insert(key.to_string()) {
        eprintln!("dada2-rs: warning: {message}");
    }
}

/// Estimate error rates for PacBio CCS data.
///
/// Mirrors R's `PacBioErrfun(trans)`.  If the last quality-score column is
/// Q93, it applies LOESS fitting to quality scores 0–92 and a maximum-
/// likelihood estimate `(count + 1) / (group_total + 4)` for Q93.  Otherwise
/// falls back to [`loess_errfun`].
///
/// # Arguments
/// - `trans`: flat 16 × `nq` row-major transition count matrix
/// - `qual_scores`: quality score values for each column
pub fn pacbio_errfun(
    trans: &[u32],
    qual_scores: &[f64],
    config: &LoessConfig,
) -> Result<Vec<f64>, String> {
    let nq = qual_scores.len();
    assert_eq!(trans.len(), 16 * nq, "trans length must be 16 * nq");

    if nq > 0 && (qual_scores[nq - 1] - 93.0).abs() < 1e-9 {
        // Fit LOESS on columns 0..(nq-1).
        let sub_nq = nq - 1;
        let trans_sub: Vec<u32> = (0..16)
            .flat_map(|r| (0..sub_nq).map(move |q| trans[r * nq + q]))
            .collect();
        let qs_sub = &qual_scores[..sub_nq];
        let err_sub = loess_errfun(&trans_sub, qs_sub, config)?; // 16 × sub_nq

        // MLE for Q93: (count + 1) / (group_total + 4).
        let q93 = nq - 1;
        let mut err93 = [0.0f64; 16];
        for nti in 0..4usize {
            let tot93: f64 = (0..4usize)
                .map(|ntj| trans[(nti * 4 + ntj) * nq + q93] as f64)
                .sum();
            for ntj in 0..4usize {
                let c = trans[(nti * 4 + ntj) * nq + q93] as f64;
                err93[nti * 4 + ntj] = (c + 1.0) / (tot93 + 4.0);
            }
        }

        // Combine: err_sub (16 × sub_nq) followed by err93 column.
        let mut full_err = vec![0.0f64; 16 * nq];
        for r in 0..16 {
            for q in 0..sub_nq {
                full_err[r * nq + q] = err_sub[r * sub_nq + q];
            }
            full_err[r * nq + q93] = err93[r];
        }
        Ok(full_err)
    } else {
        loess_errfun(trans, qual_scores, config)
    }
}

/// Inflate error rates by a multiplicative factor with saturation.
///
/// Mirrors R's `inflateErr(err, inflation, inflateSelfTransitions=FALSE)`.
/// Applies `new = rate * k / (1 + (k−1) * rate)` to prevent rates exceeding
/// 1.0.  By default only off-diagonal (substitution) rates are inflated.
///
/// # Arguments
/// - `err`: flat 16 × `nq` error rate matrix
/// - `nq`: number of quality-score columns
/// - `inflation`: inflation factor
/// - `inflate_self`: if `true`, also inflate diagonal (self-transition) rates
#[allow(dead_code)]
pub fn inflate_err(err: &[f64], nq: usize, inflation: f64, inflate_self: bool) -> Vec<f64> {
    assert_eq!(err.len(), 16 * nq, "err length must be 16 * nq");

    let mut out = err.to_vec();
    for nti in 0..4usize {
        for ntj in 0..4usize {
            if nti == ntj && !inflate_self {
                continue;
            }
            let r = nti * 4 + ntj;
            for q in 0..nq {
                let rate = err[r * nq + q];
                out[r * nq + q] = (rate * inflation) / (1.0 + (inflation - 1.0) * rate);
            }
        }
    }
    out
}

/// Accumulate transition count matrices with potentially different numbers of quality columns.
///
/// Mirrors R's `accumulateTrans(trans)`.  Sums corresponding cells across all
/// input matrices.  The output has `max_nq` columns where `max_nq` is the
/// maximum `nq` seen in the inputs; columns not present in a shorter matrix
/// are implicitly zero.
///
/// # Arguments
/// - `matrices`: slice of `(flat_trans_slice, nq)` pairs
///
/// # Returns
/// `(accumulated_trans, max_nq)`
pub fn accumulate_trans(matrices: &[(&[u32], usize)]) -> (Vec<u32>, usize) {
    if matrices.is_empty() {
        return (vec![0u32; 16], 1);
    }

    let max_nq = matrices.iter().map(|(_, nq)| *nq).max().unwrap_or(1);
    let mut result = vec![0u32; 16 * max_nq];

    for &(mat, nq) in matrices {
        debug_assert_eq!(mat.len(), 16 * nq);
        for r in 0..16 {
            for q in 0..nq {
                result[r * max_nq + q] += mat[r * nq + q];
            }
        }
    }

    (result, max_nq)
}

/// Identify bad base positions that disproportionately drive cluster births.
///
/// Mirrors R's `getBadBases(clust, birth_subs, omegaB, minOccurence)`.
///
/// A position is flagged as "bad" if it appears in the birth substitutions of
/// more 1-Hamming-distance clusters than expected by chance (Poisson null with
/// rate `n_ones / seqlen`), after Bonferroni correction for `seqlen` tests,
/// and it occurs at least `min_occurrence` times.
///
/// # Arguments
/// - `seqlen`: length of the reference sequence
/// - `birth_subs_pos_1ham`: birth-substitution positions (0-indexed) drawn
///   from clusters with `birth_ham == 1`; one entry per cluster (since ham==1
///   implies exactly one birth substitution)
/// - `omega_b`: Bonferroni-corrected p-value threshold (R default: `1e-20`)
/// - `min_occurrence`: minimum count per position to be considered (R default: 4)
///
/// # Returns
/// Sorted vector of 0-indexed bad base positions.
#[allow(dead_code)]
pub fn get_bad_bases(
    seqlen: usize,
    birth_subs_pos_1ham: &[u16],
    omega_b: f64,
    min_occurrence: usize,
) -> Vec<u16> {
    if birth_subs_pos_1ham.is_empty() || seqlen == 0 {
        return Vec::new();
    }

    // Count occurrences of each position.
    let mut counts: HashMap<u16, usize> = HashMap::new();
    for &pos in birth_subs_pos_1ham {
        *counts.entry(pos).or_insert(0) += 1;
    }

    // Poisson null: lambda = n_ones / seqlen.
    // For ham==1, each cluster contributes exactly one position, so
    // n_ones == birth_subs_pos_1ham.len().
    let n_ones = birth_subs_pos_1ham.len();
    let lambda = n_ones as f64 / seqlen as f64;

    let pois = match Poisson::new(lambda) {
        Ok(p) => p,
        Err(_) => return Vec::new(),
    };

    let mut bad: Vec<u16> = counts
        .iter()
        .filter(|&(&_pos, &count)| {
            if count < min_occurrence {
                return false;
            }
            // R: ppois(count, lambda, lower.tail=FALSE) = P(X > count)
            //   = 1 - P(X <= count) = 1 - cdf(count)
            // Bonferroni: multiply by seqlen.
            let pval_corrected = (1.0 - pois.cdf(count as u64)) * seqlen as f64;
            pval_corrected < omega_b
        })
        .map(|(&pos, _)| pos)
        .collect();

    bad.sort_unstable();
    bad
}

/// Flag clusters whose birth substitutions fall predominantly on bad base positions.
///
/// Mirrors R's `isBadBaseFP(clust, birth_subs, minFraction, omegaB, minOccurence)`.
///
/// # Arguments
/// - `birth_subs_by_cluster`: for each cluster, a slice of its birth-substitution
///   positions (0-indexed)
/// - `bad_bases`: sorted vector of bad base positions from [`get_bad_bases`]
/// - `min_fraction`: minimum fraction of birth subs on bad bases to flag a cluster
///   (R default: 0.51)
///
/// # Returns
/// `Vec<bool>` of length `birth_subs_by_cluster.len()` — `true` when a cluster
/// is likely a false positive caused by bad bases.
#[allow(dead_code)]
pub fn is_bad_base_fp(
    birth_subs_by_cluster: &[&[u16]],
    bad_bases: &[u16],
    min_fraction: f64,
) -> Vec<bool> {
    let bad_set: HashSet<u16> = bad_bases.iter().copied().collect();

    birth_subs_by_cluster
        .iter()
        .map(|positions| {
            if positions.is_empty() {
                return false;
            }
            let bad_count = positions.iter().filter(|&&p| bad_set.contains(&p)).count();
            (bad_count as f64 / positions.len() as f64) >= min_fraction
        })
        .collect()
}

// ---------------------------------------------------------------------------
// External (user-supplied) error function
// ---------------------------------------------------------------------------

/// Row labels written to the trans/err TSVs exchanged with the external script.
///
/// Order matches the standard 16-row layout used elsewhere: outer = ref nt
/// (A,C,G,T), inner = query nt (A,C,G,T).  Same as R DADA2's
/// `paste0(rep(c("A","C","G","T"), each=4), "2", c("A","C","G","T"))`.
const EXTERNAL_ROW_LABELS: [&str; 16] = [
    "A2A", "A2C", "A2G", "A2T", "C2A", "C2C", "C2G", "C2T", "G2A", "G2C", "G2G", "G2T", "T2A",
    "T2C", "T2G", "T2T",
];

/// RAII temp-dir guard used by [`external_errfun`] and the external indel fit.
/// Cleaned up on drop.
pub(crate) struct TempDir(pub(crate) std::path::PathBuf);

use std::sync::atomic::{AtomicU64, Ordering};
static TEMP_DIR_SEQ: AtomicU64 = AtomicU64::new(0);

impl TempDir {
    pub(crate) fn new(prefix: &str) -> io::Result<Self> {
        let seq = TEMP_DIR_SEQ.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("{prefix}-{}-{seq}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        Ok(Self(dir))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Run a user-supplied command to fit error rates from a transition matrix.
///
/// `cmd` is whitespace-split into argv; two file paths — input trans TSV and
/// output err TSV — are appended as the final two arguments.  Both files use
/// R's `read.table(..., row.names=1, header=TRUE, check.names=FALSE)` layout:
/// the header line is a leading tab followed by `nq` integer column labels
/// (`0`, `1`, …, `nq-1`); each of the 16 data rows starts with a row label
/// (`A2A`, `A2C`, …, `T2T`) followed by `nq` whitespace-separated values.
///
/// The script must write the err matrix in the same shape (R's
/// `write.table(err, args[2], sep="\t", quote=FALSE, col.names=NA)` produces
/// it directly).
///
/// On success returns a flat row-major `Vec<f64>` of length `16 * nq`.
/// All values must be finite and in `[0, 1]`; row labels in the err TSV are
/// not strictly checked but their count must be exactly 16.
pub fn external_errfun(trans: &[u32], nq: usize, cmd: &str) -> Result<Vec<f64>, String> {
    if trans.len() != 16 * nq {
        return Err(format!(
            "external_errfun: trans length {} != 16 * nq ({})",
            trans.len(),
            16 * nq,
        ));
    }
    let argv: Vec<&str> = cmd.split_whitespace().collect();
    if argv.is_empty() {
        return Err("external_errfun: --errfun-cmd is empty".into());
    }

    let tmp = TempDir::new("dada2-rs-errfun")
        .map_err(|e| format!("external_errfun: failed to create temp dir: {e}"))?;
    let trans_path = tmp.0.join("trans.tsv");
    let err_path = tmp.0.join("err.tsv");

    write_trans_tsv(&trans_path, trans, nq)
        .map_err(|e| format!("external_errfun: write {}: {e}", trans_path.display()))?;

    let output = std::process::Command::new(argv[0])
        .args(&argv[1..])
        .arg(&trans_path)
        .arg(&err_path)
        .output()
        .map_err(|e| format!("external_errfun: failed to spawn '{cmd}': {e}"))?;

    if !output.status.success() {
        return Err(format!(
            "external_errfun: command '{cmd}' exited with {}\n--- stderr ---\n{}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim_end(),
        ));
    }

    let err_text = std::fs::read_to_string(&err_path)
        .map_err(|e| format!("external_errfun: read {}: {e}", err_path.display()))?;
    parse_err_tsv(&err_text, nq)
}

fn write_trans_tsv(path: &std::path::Path, trans: &[u32], nq: usize) -> io::Result<()> {
    use std::io::Write;
    let file = std::fs::File::create(path)?;
    let mut w = std::io::BufWriter::new(file);
    // Header: leading tab, then 0, 1, …, nq-1
    for q in 0..nq {
        write!(w, "\t{q}")?;
    }
    writeln!(w)?;
    for r in 0..16 {
        write!(w, "{}", EXTERNAL_ROW_LABELS[r])?;
        for q in 0..nq {
            write!(w, "\t{}", trans[r * nq + q])?;
        }
        writeln!(w)?;
    }
    Ok(())
}

fn parse_err_tsv(text: &str, nq: usize) -> Result<Vec<f64>, String> {
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| "external_errfun: err TSV is empty".to_string())?;
    let header_cols: Vec<&str> = header.split('\t').collect();
    if header_cols.len() != nq + 1 {
        return Err(format!(
            "external_errfun: err TSV header has {} fields, expected {} (1 row-name + {} quality scores)",
            header_cols.len(),
            nq + 1,
            nq,
        ));
    }

    let mut err = vec![0.0f64; 16 * nq];
    let mut row = 0usize;
    for line in lines {
        if line.is_empty() {
            continue;
        }
        if row >= 16 {
            return Err("external_errfun: err TSV has more than 16 data rows".into());
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != nq + 1 {
            return Err(format!(
                "external_errfun: err TSV row {} has {} fields, expected {}",
                row + 1,
                cols.len(),
                nq + 1,
            ));
        }
        for q in 0..nq {
            let s = cols[q + 1];
            let v: f64 = s.parse().map_err(|e| {
                format!(
                    "external_errfun: err TSV row {} column {} ({:?}): {e}",
                    row + 1,
                    q,
                    s,
                )
            })?;
            if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                return Err(format!(
                    "external_errfun: err[{}][{}] = {v} is not a valid probability in [0, 1]",
                    EXTERNAL_ROW_LABELS[row], q,
                ));
            }
            err[row * nq + q] = v;
        }
        row += 1;
    }
    if row != 16 {
        return Err(format!(
            "external_errfun: err TSV has {row} data rows, expected 16",
        ));
    }
    Ok(err)
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn make_uniform_trans(nq: usize, diag_count: u32, off_count: u32) -> Vec<u32> {
        let mut trans = vec![0u32; 16 * nq];
        for nti in 0..4 {
            for ntj in 0..4 {
                let count = if nti == ntj { diag_count } else { off_count };
                for q in 0..nq {
                    trans[(nti * 4 + ntj) * nq + q] = count;
                }
            }
        }
        trans
    }

    #[test]
    fn test_noqual_errfun_rows_sum_to_one() {
        let nq = 5;
        let trans = make_uniform_trans(nq, 100, 1);
        let err = noqual_errfun(&trans, nq, 1.0, &LoessConfig::default());
        assert_eq!(err.len(), 16 * nq);

        for nti in 0..4 {
            let row_sum: f64 = (0..4).map(|ntj| err[(nti * 4 + ntj) * nq]).sum();
            assert!(
                (row_sum - 1.0).abs() < 1e-6,
                "nti={nti} row sum = {row_sum}"
            );
        }
    }

    /// The default surface is `interpolate` as of #205 -- the surface R's
    /// `loess()` uses, so a stock run matches `loessErrfun` without flags.
    /// `r_dada2()` is retained for the deprecated `--loess-preset` alias and
    /// is now identical to the default.
    #[test]
    fn loess_config_default_is_r_s_interpolate_surface() {
        let d = LoessConfig::default();
        assert!(matches!(d.surface, LoessSurface::Interpolate { cell }
                         if (cell - 0.2).abs() < 1e-12));
        assert_eq!(d.max_error_rate, DEFAULT_MAX_ERROR_RATE);
        assert_eq!(d.min_error_rate, DEFAULT_MIN_ERROR_RATE);

        let r = LoessConfig::r_dada2();
        assert!(matches!(r.surface, LoessSurface::Interpolate { cell }
                         if (cell - 0.2).abs() < 1e-12));
        // Both clamp to [1e-7, 0.25] — R DADA2's loessErrfun does too
        // (errorModels.R:53-56); the surface was the only difference.
        assert_eq!(r.max_error_rate, DEFAULT_MAX_ERROR_RATE);
        assert_eq!(r.min_error_rate, DEFAULT_MIN_ERROR_RATE);

        for cfg in [&d, &r] {
            assert_eq!(cfg.clamp(0.5), 0.25); // upper-clamps
            assert_eq!(cfg.clamp(1e-10), 1e-7); // lower-clamps
            assert_eq!(cfg.clamp(0.1), 0.1); // in-range pass-through
        }
    }

    #[test]
    fn test_loess_errfun_shape() {
        let nq = 41;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let trans = make_uniform_trans(nq, 10_000, 10);
        let err = loess_errfun(&trans, &qs, &LoessConfig::default()).expect("fit should succeed");
        assert_eq!(err.len(), 16 * nq);
        // All rates should be in [0, 1].
        for &r in &err {
            assert!((0.0..=1.0).contains(&r), "rate {r} out of [0,1]");
        }
    }

    /// Safety net for issue #95: an all-transitions-failed fit must be an
    /// error, not a uniform `min_error_rate` matrix that looks valid.
    ///
    /// After the degree fallback the only input that fails every transition is
    /// one with no observations at all — which is precisely the case a user
    /// most needs told about, since it means filtering or alignment produced
    /// nothing.
    #[test]
    fn loess_errfun_errors_on_an_empty_transition_matrix() {
        let nq = 40;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let trans = vec![0u32; 16 * nq];

        let msg = loess_errfun(&trans, &qs, &LoessConfig::default())
            .expect_err("an empty trans matrix must not silently floor");
        assert!(
            msg.contains("all 12 transitions") && msg.contains("0 of 40"),
            "message should name the cause and the populated-column count: {msg}"
        );
        assert!(
            msg.contains("--errfun binned-qual"),
            "message should point at the binned-quality path: {msg}"
        );
    }

    /// Graceful degradation, not an error: one populated quality column cannot
    /// express a quality *trend*, but the local constant it does yield is an
    /// honest estimate of the observed rate.  Documents the boundary of the
    /// safety net above.
    #[test]
    fn loess_errfun_single_populated_column_fits_a_constant() {
        let nq = 40;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let mut trans = vec![0u32; 16 * nq];
        for nti in 0..4usize {
            for ntj in 0..4usize {
                let count = if nti == ntj { 10_000 } else { 10 };
                trans[(nti * 4 + ntj) * nq + 30] = count;
            }
        }

        // Pinned to `direct`: this exercises the degenerate single-column fit,
        // and the kd-tree path has nothing to partition there. The default
        // surface changed in #205; the behaviour under test did not.
        let cfg = LoessConfig {
            surface: LoessSurface::Direct,
            ..LoessConfig::default()
        };
        let err = loess_errfun(&trans, &qs, &cfg)
            .expect("a single populated column should still fit a constant");

        // Off-diagonals: (10 + 1) / 10_030 across all Q, flat.
        let expected = 11.0 / 10_030.0;
        // Row 1 of the flattened 16-row matrix is the A->C transition.
        for q in 0..nq {
            let r = err[nq + q];
            assert!(
                (r - expected).abs() < 1e-12,
                "q={q}: {r} != {expected} — expected a flat constant model"
            );
        }
    }

    /// Build a binned `trans` with observations only at `obs` quality columns.
    fn binned_trans(nq: usize, obs: &[usize]) -> Vec<u32> {
        let mut trans = vec![0u32; 16 * nq];
        for (rank, &q) in obs.iter().enumerate() {
            for nti in 0..4usize {
                for ntj in 0..4usize {
                    let count = if nti == ntj {
                        10_000 * (rank as u32 + 1)
                    } else {
                        100 / (rank as u32 + 1) + 1
                    };
                    trans[(nti * 4 + ntj) * nq + q] = count;
                }
            }
        }
        trans
    }

    /// Anchors that bracket the data but do not land on it still fit — R warns
    /// rather than stopping there, and so do we (issue #208).
    ///
    /// The warning goes to stderr, so this asserts the surrounding contract: the
    /// fit succeeds, and the same call with anchors that *do* land on the data
    /// succeeds too. The distinguishing behaviour is verified by the bracket
    /// tests below, which must still error.
    #[test]
    fn binned_qual_errfun_fits_when_anchors_bracket_without_landing() {
        let nq = 40;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let bins = vec![2.0, 11.0, 25.0, 37.0];

        // Observed min Q12 sits between anchors 11 and 25 -- warns, still fits.
        let off = binned_trans(nq, &[12, 25, 37]);
        let err = binned_qual_errfun(&off, &qs, &bins, &LoessConfig::default())
            .expect("bracketed-but-unlanded anchors should still fit");
        assert_eq!(err.len(), 16 * nq);

        // Observed extremes on anchors -- no warning, same shape.
        let on = binned_trans(nq, &[11, 25, 37]);
        let err_on = binned_qual_errfun(&on, &qs, &bins, &LoessConfig::default())
            .expect("anchored observations should fit");
        assert_eq!(err_on.len(), 16 * nq);
    }

    /// Anchors must bracket the observed range; outside it is an error, matching
    /// R's two `stop()` cases rather than its warnings.
    /// The case behind #263: NovaSeq bins (2,11,25,37) fitted with anchors that
    /// bracket them but miss both interior bins. Every interpolation segment
    /// touches an empty anchor, so every rate used to become `min_error_rate`
    /// with no warning (R stops). It must error and name the empty anchors.
    #[test]
    fn binned_qual_errfun_errors_on_empty_interior_anchors() {
        let nq = 41;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let tr = binned_trans(nq, &[2, 11, 25, 37]);
        let e = binned_qual_errfun(&tr, &qs, &[2.0, 12.0, 23.0, 37.0], &LoessConfig::default())
            .expect_err("anchors on empty columns must not build a model");
        assert!(e.contains("Q12, Q23"), "{e}");
        assert!(e.contains("Q2, Q11, Q25, Q37"), "{e}");
    }

    /// One empty interior anchor is enough, even where R would build: there,
    /// R's flat fill overwrites the observed Q11 rate with Q25's.
    #[test]
    fn binned_qual_errfun_errors_on_one_sided_interior_gap() {
        let nq = 41;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let tr = binned_trans(nq, &[11, 25, 37]);
        let e = binned_qual_errfun(&tr, &qs, &[11.0, 20.0, 25.0, 37.0], &LoessConfig::default())
            .expect_err("an empty anchor inside the observed range must error");
        assert!(e.contains("Q20"), "{e}");
    }

    /// An empty anchor BELOW the observed range is normal (NovaSeq's Q2 after
    /// trimming): no error, no warning, and the model equals the one fitted
    /// without that anchor.
    #[test]
    fn binned_qual_errfun_allows_unobserved_outer_anchor() {
        let nq = 41;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let tr = binned_trans(nq, &[11, 25, 37]);
        let with_q2 =
            binned_qual_errfun(&tr, &qs, &[2.0, 11.0, 25.0, 37.0], &LoessConfig::default())
                .expect("an unobserved anchor below the data must fit");
        let without =
            binned_qual_errfun(&tr, &qs, &[11.0, 25.0, 37.0], &LoessConfig::default()).unwrap();
        assert_eq!(with_q2, without);
        let col_totals: Vec<f64> = (0..nq)
            .map(|q| (0..16).map(|r| tr[r * nq + q] as f64).sum())
            .collect();
        let warnings =
            check_binned_anchors(&col_totals, &[2.0, 11.0, 25.0, 37.0], 11.0, 37.0).unwrap();
        assert!(warnings.is_empty(), "{warnings:?}");
    }

    /// Column totals shaped like real binned `trans`: spikes at the bins and a
    /// thin smear of mean-quality columns between them.
    fn binned_mass(nq: usize, bins: &[usize]) -> Vec<f64> {
        let mut m = vec![0.0; nq];
        let (lo, hi) = (bins[0], *bins.last().unwrap());
        m[lo..=hi].fill(50.0);
        for (i, &b) in bins.iter().enumerate() {
            m[b] = 10_000.0 * (i + 1) as f64;
        }
        m
    }

    /// Correct anchors on smeared data: no warnings, including for the Q2
    /// anchor below the data.
    #[test]
    fn binned_anchors_on_real_bins_are_silent() {
        let m = binned_mass(41, &[11, 25, 37]);
        let w = check_binned_anchors(&m, &[2.0, 11.0, 25.0, 37.0], 11.0, 37.0).unwrap();
        assert!(w.is_empty(), "{w:?}");
    }

    /// The realistic #263 case: anchors 2,12,23,37 on NovaSeq bins. Q12 and Q23
    /// are populated by averaged uniques, so nothing errors, but both anchors
    /// sit beside a heavier true bin and must be named.
    #[test]
    fn binned_anchors_beside_heavier_bins_warn() {
        let m = binned_mass(41, &[11, 25, 37]);
        let w = check_binned_anchors(&m, &[2.0, 12.0, 23.0, 37.0], 11.0, 37.0).unwrap();
        let keys: Vec<&str> = w.iter().map(|(k, _)| k.as_str()).collect();
        assert!(keys.contains(&"sparse-anchor-12"), "{keys:?}");
        assert!(keys.contains(&"sparse-anchor-23"), "{keys:?}");
        assert!(keys.contains(&"minimum-not-anchor"), "{keys:?}");
        assert!(!keys.contains(&"sparse-anchor-37"), "{keys:?}");
        let msg = &w.iter().find(|(k, _)| k == "sparse-anchor-12").unwrap().1;
        assert!(
            msg.contains("Q11 nearby") && msg.contains("LIKELY WRONG"),
            "{msg}"
        );
    }

    #[test]
    fn binned_qual_errfun_errors_when_data_escapes_the_anchors() {
        let nq = 40;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();

        let high = binned_trans(nq, &[11, 25, 38]);
        let e = binned_qual_errfun(&high, &qs, &[11.0, 25.0, 37.0], &LoessConfig::default())
            .expect_err("Q38 above the top anchor must error");
        assert!(e.contains("higher"), "unexpected message: {e}");

        let low = binned_trans(nq, &[9, 25, 37]);
        let e = binned_qual_errfun(&low, &qs, &[11.0, 25.0, 37.0], &LoessConfig::default())
            .expect_err("Q9 below the bottom anchor must error");
        assert!(e.contains("lower"), "unexpected message: {e}");
    }

    /// The complement: realistic binned-quality input still fits, so the guard
    /// is a safety net and not a new failure mode.  Three and four populated
    /// columns are both real schemes — MiSeq i100 is documented with four bins
    /// (three observed in the data evaluated so far) and NovaSeq bins to four.
    #[test]
    fn loess_errfun_fits_binned_quality_schemes() {
        let nq = 40;
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();

        for bins in [vec![12usize, 24, 38], vec![2usize, 12, 23, 37]] {
            let mut trans = vec![0u32; 16 * nq];
            for (rank, &q) in bins.iter().enumerate() {
                for nti in 0..4usize {
                    for ntj in 0..4usize {
                        // Error counts fall with quality; totals vary a lot
                        // between bins, as they do in real data.
                        let count = if nti == ntj {
                            10_000 * (rank as u32 + 1)
                        } else {
                            100 / (rank as u32 + 1) + 1
                        };
                        trans[(nti * 4 + ntj) * nq + q] = count;
                    }
                }
            }

            let err = loess_errfun(&trans, &qs, &LoessConfig::default())
                .unwrap_or_else(|e| panic!("{} bins should fit: {e}", bins.len()));
            assert_eq!(err.len(), 16 * nq);

            // Not floored, and every rate is a valid probability.
            let off: Vec<f64> = (0..4)
                .flat_map(|nti| (0..4).flat_map(move |ntj| (0..nq).map(move |q| (nti, ntj, q))))
                .filter(|&(nti, ntj, _)| nti != ntj)
                .map(|(nti, ntj, q)| err[(nti * 4 + ntj) * nq + q])
                .collect();
            assert!(
                off.iter().any(|&r| r > DEFAULT_MIN_ERROR_RATE),
                "{} bins produced an all-floor error model",
                bins.len()
            );
            for &r in &err {
                assert!((0.0..=1.0).contains(&r), "rate {r} out of [0,1]");
            }
        }
    }

    #[test]
    fn test_inflate_err_increases_off_diagonal() {
        let nq = 5;
        let trans = make_uniform_trans(nq, 1000, 1);
        let qs: Vec<f64> = (0..nq).map(|i| i as f64).collect();
        let err = loess_errfun(&trans, &qs, &LoessConfig::default()).expect("fit should succeed");
        let inflated = inflate_err(&err, nq, 2.0, false);

        for nti in 0..4 {
            for ntj in 0..4 {
                if nti != ntj {
                    for q in 0..nq {
                        assert!(
                            inflated[(nti * 4 + ntj) * nq + q] >= err[(nti * 4 + ntj) * nq + q],
                            "inflated rate should be >= original"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_accumulate_trans_sums_correctly() {
        let nq1 = 3;
        let nq2 = 5;
        let t1 = vec![1u32; 16 * nq1];
        let t2 = vec![2u32; 16 * nq2];
        let (acc, max_nq) = accumulate_trans(&[(&t1, nq1), (&t2, nq2)]);
        assert_eq!(max_nq, nq2);
        assert_eq!(acc.len(), 16 * nq2);
        // Columns 0..nq1 should have 1+2=3; columns nq1..nq2 should have 0+2=2.
        for r in 0..16 {
            for q in 0..nq1 {
                assert_eq!(acc[r * nq2 + q], 3, "r={r} q={q}");
            }
            for q in nq1..nq2 {
                assert_eq!(acc[r * nq2 + q], 2, "r={r} q={q}");
            }
        }
    }

    #[test]
    fn test_expand_err_matrix_diagonal() {
        let nq = 1;
        // All off-diagonals = 0.1 → diagonal should = 1 - 0.3 = 0.7
        let off = vec![0.1f64; 12 * nq];
        let err = expand_err_matrix(&off, nq);
        for nti in 0..4 {
            let diag_row = nti * 4 + nti;
            assert!((err[diag_row * nq] - 0.7).abs() < 1e-10);
        }
    }

    #[test]
    fn test_get_bad_bases_empty_input() {
        let bad = get_bad_bases(100, &[], 1e-10, 4);
        assert!(bad.is_empty());
    }

    /// Exercises `external_errfun` via a tiny POSIX-shell script: read trans,
    /// emit a constant 0.01 error rate everywhere. Verifies the round-trip
    /// (write trans TSV, spawn process, read back err TSV, validate shape).
    /// Skipped on non-unix targets where `/bin/sh` semantics may differ.
    #[cfg(unix)]
    #[test]
    fn test_external_errfun_roundtrip() {
        let nq = 4;
        let trans: Vec<u32> = (0..16 * nq).map(|i| i as u32).collect();

        let dir = TempDir::new("dada2-rs-extfun-test").unwrap();
        let script = dir.0.join("constant_err.sh");
        // Awk script: print header from trans, then 16 rows of constant 0.01
        let body = "#!/bin/sh\n\
                    awk -F'\\t' 'BEGIN{OFS=\"\\t\"}\n\
                    NR==1{print; nq=NF-1; next}\n\
                    {printf \"%s\", $1; for(i=1;i<=nq;i++) printf \"\\t0.01\"; print \"\"}' \"$1\" > \"$2\"\n";
        std::fs::write(&script, body).unwrap();
        // Make executable
        use std::os::unix::fs::PermissionsExt;
        let mut perms = std::fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&script, perms).unwrap();

        // Invoke via `/bin/sh <script>` rather than exec'ing the script file
        // directly: tests run in parallel, and exec'ing a just-written file can
        // race with another test's fork() and fail with ETXTBSY ("Text file
        // busy") on Linux. Running it through sh only *reads* the script.
        let cmd = format!("/bin/sh {}", script.to_string_lossy());
        let err = external_errfun(&trans, nq, &cmd).expect("external errfun should succeed");
        assert_eq!(err.len(), 16 * nq);
        for v in &err {
            assert!((v - 0.01).abs() < 1e-12, "value {v} != 0.01");
        }
        // Hold dir alive until after the spawn so the script isn't cleaned up early.
        drop(dir);
    }

    /// A script that exits with non-zero status should surface a useful error.
    #[cfg(unix)]
    #[test]
    fn test_external_errfun_propagates_nonzero_exit() {
        let dir = TempDir::new("dada2-rs-extfun-test").unwrap();
        let script = dir.0.join("fail.sh");
        std::fs::write(&script, "#!/bin/sh\necho 'oops' >&2\nexit 7\n").unwrap();
        use std::os::unix::fs::PermissionsExt;
        let mut perms = std::fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&script, perms).unwrap();

        let trans = vec![0u32; 16 * 4];
        // Run via `/bin/sh <script>` to avoid the parallel-test ETXTBSY race
        // (see test_external_errfun_roundtrip).
        let result = external_errfun(&trans, 4, &format!("/bin/sh {}", script.to_string_lossy()));
        let err_msg = result.expect_err("script exits 7 — should fail");
        assert!(err_msg.contains("exited with"), "got: {err_msg}");
        assert!(
            err_msg.contains("oops"),
            "stderr should be propagated, got: {err_msg}"
        );
        drop(dir);
    }

    /// A script returning a value outside [0,1] should be rejected.
    #[cfg(unix)]
    #[test]
    fn test_external_errfun_rejects_invalid_probability() {
        let dir = TempDir::new("dada2-rs-extfun-test").unwrap();
        let script = dir.0.join("bad_prob.sh");
        // Header line + 16 rows where the first cell is 1.5
        std::fs::write(
            &script,
            "#!/bin/sh\nawk -F'\\t' 'BEGIN{OFS=\"\\t\"}\n\
             NR==1{print; nq=NF-1; next}\n\
             {printf \"%s\\t1.5\", $1; for(i=2;i<=nq;i++) printf \"\\t0.01\"; print \"\"}' \"$1\" > \"$2\"\n",
        )
        .unwrap();
        use std::os::unix::fs::PermissionsExt;
        let mut perms = std::fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&script, perms).unwrap();

        let trans = vec![0u32; 16 * 4];
        // Run via `/bin/sh <script>` to avoid the parallel-test ETXTBSY race
        // (see test_external_errfun_roundtrip).
        let result = external_errfun(&trans, 4, &format!("/bin/sh {}", script.to_string_lossy()));
        let err_msg = result.expect_err("1.5 is not a valid probability");
        assert!(
            err_msg.contains("not a valid probability"),
            "got: {err_msg}"
        );
        drop(dir);
    }
}
