//! `noqual` and `binned-qual` must reproduce R DADA2's error functions exactly.
//!
//! Each fixture in `tests/fixtures/errfun_r/` holds a `trans` matrix and the
//! rates R's `noqualErrfun` or `makeBinnedQualErrfun` computed from it on
//! arm64 R. Neither function has a smoother or a transcendental, so the port
//! matches to the last bit; any difference is a change in arithmetic. See
//! docs/findings/errfun-r-parity.md (#120).
//!
//! Regenerate a fixture with `dev/write_errfun_fixture.R` on arm64 R.

mod common;

use dada2_rs::error_models::{binned_qual_errfun, noqual_errfun};
use dada2_rs::loess::LoessConfig;
use serde_json::Value;

use common::fixture;

struct Case {
    trans: Vec<u32>,
    nq: usize,
    r_err: Vec<f64>,
    json: Value,
}

fn load(name: &str) -> Case {
    let path = fixture(&format!("errfun_r/{name}"));
    let json: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap())
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let rows = |k: &str| {
        json[k]
            .as_array()
            .unwrap_or_else(|| panic!("{name}: no {k}"))
            .clone()
    };
    let trans_rows = rows("trans");
    let nq = trans_rows[0].as_array().unwrap().len();
    let trans = trans_rows
        .iter()
        .flat_map(|r| {
            r.as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap() as u32)
        })
        .collect();
    let r_err = rows("r_err")
        .iter()
        .flat_map(|r| r.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()))
        .collect();
    Case {
        trans,
        nq,
        r_err,
        json,
    }
}

/// Cells where `ours` is not bit-identical to R, as "row,q: ours vs R".
fn mismatches(ours: &[f64], r: &[f64], nq: usize) -> Vec<String> {
    assert_eq!(ours.len(), r.len());
    ours.iter()
        .zip(r)
        .enumerate()
        .filter(|(_, (a, b))| a.to_bits() != b.to_bits())
        .map(|(i, (a, b))| format!("row {} q {}: {a:e} vs R {b:e}", i / nq, i % nq))
        .collect()
}

fn check_noqual(name: &str) {
    let c = load(name);
    let pc = c.json["pseudocount"].as_f64().unwrap();
    let ours = noqual_errfun(&c.trans, c.nq, pc, &LoessConfig::default());
    let bad = mismatches(&ours, &c.r_err, c.nq);
    assert!(
        bad.is_empty(),
        "{name}: {} cells differ from R:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

fn check_binned(name: &str) {
    let c = load(name);
    let bins: Vec<f64> = c.json["binned_quals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect();
    let qs: Vec<f64> = (0..c.nq).map(|q| q as f64).collect();
    let ours = binned_qual_errfun(&c.trans, &qs, &bins, &LoessConfig::default()).unwrap();
    let bad = mismatches(&ours, &c.r_err, c.nq);
    assert!(
        bad.is_empty(),
        "{name}: {} cells differ from R:\n{}",
        bad.len(),
        bad.join("\n")
    );
}

#[test]
fn noqual_matches_r_pseudocount_1() {
    check_noqual("noqual_sam1F_pc1.json");
}

#[test]
fn noqual_matches_r_pseudocount_half() {
    check_noqual("noqual_sam1F_pc0.5.json");
}

#[test]
fn binned_qual_matches_r_observed_anchors() {
    check_binned("binned_novaseq_11-25-37.json");
}

/// An anchor below the observed range (Q2 here) is unused, in R as in ours.
#[test]
fn binned_qual_matches_r_with_unobserved_outer_anchor() {
    check_binned("binned_novaseq_2-11-25-37.json");
}
