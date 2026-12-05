//! `merge-sequence-tables` (#311) and `collapse-no-mismatch` (#310) against R.
//!
//! The fixtures under `tests/fixtures/seqtab_ops/` hold the input tables and R
//! DADA2's output for each case; regenerate them with
//! `Rscript dev/seqtab_ops_oracle.R`.

mod common;

use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};

use common::{fixture, run, run_expect_err, scratch};
use serde_json::Value;

fn ops(name: &str) -> PathBuf {
    fixture("seqtab_ops").join(name)
}

fn load(path: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// Samples, sequences and counts: the parts of a table R also produces.
fn matrix(v: &Value) -> (Value, Value, Value) {
    (
        v["samples"].clone(),
        v["sequences"].clone(),
        v["counts"].clone(),
    )
}

fn assert_matches_r(out: &Path, expected: &str) {
    let got = load(out);
    let want = load(&ops(&format!("expected_{expected}.json")));
    assert_eq!(matrix(&got), matrix(&want), "{expected}: differs from R");
}

fn merge(dir: &Path, tag: &str, inputs: &[&str], extra: &[&str]) -> PathBuf {
    let out = dir.join(format!("{tag}.json"));
    let paths: Vec<String> = inputs
        .iter()
        .map(|n| ops(&format!("{n}.json")).display().to_string())
        .collect();
    let mut args = vec!["merge-sequence-tables"];
    args.extend(paths.iter().map(String::as_str));
    args.extend(extra);
    args.extend(["-o", out.to_str().unwrap()]);
    run(&args);
    out
}

#[test]
fn merge_matches_r() {
    let dir = scratch("merge_r");
    let t12 = ["merge_t1", "merge_t2"];
    for (tag, extra) in [
        ("merge_abundance", &[][..]),
        ("merge_nsamples", &["--order-by", "nsamples"][..]),
        ("merge_none", &["--order-by", "none"][..]),
        ("merge_tryrc", &["--try-rc"][..]),
    ] {
        assert_matches_r(&merge(&dir, tag, &t12, extra), tag);
    }
    let out = merge(
        &dir,
        "sum",
        &["merge_t1", "merge_t3"],
        &["--repeats", "sum"],
    );
    assert_matches_r(&out, "merge_sum");

    // Provenance: A1 was summed from both tables.
    let v = load(&out);
    assert_eq!(v["dada2_rs_command"], "merge-sequence-tables");
    let a1 = v["samples"]
        .as_array()
        .unwrap()
        .iter()
        .position(|s| s == "A1")
        .unwrap();
    assert_eq!(v["sample_sources"][a1].as_array().unwrap().len(), 2);
}

#[test]
fn merge_rejects_repeated_samples_by_default() {
    let t1 = ops("merge_t1.json");
    let t3 = ops("merge_t3.json");
    let err = run_expect_err(&[
        "merge-sequence-tables",
        t1.to_str().unwrap(),
        t3.to_str().unwrap(),
    ]);
    assert!(err.contains("A1"), "{err}");
}

#[test]
fn collapse_matches_r() {
    let dir = scratch("collapse_r");
    let input = ops("collapse_in.json");
    for (tag, extra) in [
        ("collapse_default", &[][..]),
        // R's identicalOnly returns before its column sort.
        (
            "collapse_identical",
            &["--identical-only", "--order-by", "none"][..],
        ),
        ("collapse_minoverlap250", &["--min-overlap", "250"][..]),
    ] {
        let out = dir.join(format!("{tag}.json"));
        let mut args = vec!["collapse-no-mismatch", input.to_str().unwrap()];
        args.extend(extra);
        args.extend(["--threads", "2", "-o", out.to_str().unwrap()]);
        run(&args);
        assert_matches_r(&out, tag);
    }
}

#[test]
fn collapse_report_accounts_for_every_moved_read() {
    let dir = scratch("collapse_report");
    let input = ops("collapse_in.json");
    let out = dir.join("out.json");
    let report = dir.join("report.tsv");
    run(&[
        "collapse-no-mismatch",
        input.to_str().unwrap(),
        "--report",
        report.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    let total = |v: &Value| -> u64 {
        v["counts"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|r| r.as_array().unwrap())
            .map(|c| c.as_u64().unwrap())
            .sum()
    };
    assert_eq!(total(&load(&out)), total(&load(&input)));

    let tsv = std::fs::read_to_string(&report).unwrap();
    let rows: Vec<&str> = tsv.lines().skip(1).collect();
    // 37 input columns, one exact duplicate, 31 out: five collapse by alignment.
    assert_eq!(rows.len(), 5);
    for row in rows {
        let f: Vec<&str> = row.split('\t').collect();
        let moved: u64 = f[10]
            .split(';')
            .map(|kv| kv.split_once('=').unwrap().1.parse::<u64>().unwrap())
            .sum();
        assert_eq!(
            moved.to_string(),
            f[2],
            "reads_by_sample must sum to member_abundance"
        );
    }
}

fn flagged(dir: &Path, extra: &[&str]) -> BTreeSet<String> {
    let input = ops("collapse_in.json");
    let id_to_seq: HashMap<String, String> = {
        let v = load(&input);
        v["sequence_ids"]
            .as_array()
            .unwrap()
            .iter()
            .zip(v["sequences"].as_array().unwrap())
            .map(|(i, s)| (i.as_str().unwrap().into(), s.as_str().unwrap().into()))
            .collect()
    };
    let out = dir.join("flags.tsv");
    let mut args = vec![
        "collapse-no-mismatch",
        input.to_str().unwrap(),
        "--flag-only",
    ];
    args.extend(extra);
    args.extend(["-o", out.to_str().unwrap()]);
    run(&args);
    std::fs::read_to_string(&out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| id_to_seq[l.split('\t').next().unwrap()].clone())
        .collect()
}

fn expected_flags(name: &str) -> BTreeSet<String> {
    load(&ops(&format!("expected_{name}.json")))["flagged"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap().to_owned())
        .collect()
}

#[test]
fn flag_only_matches_r_is_shift_denovo() {
    let dir = scratch("flag_only");
    assert_eq!(
        flagged(&dir, &["--exclude-subsequences"]),
        expected_flags("shift_exclude_subseqs")
    );
    assert_eq!(flagged(&dir, &[]), expected_flags("shift_include_subseqs"));
}

#[test]
fn new_tables_feed_downstream_steps() {
    let dir = scratch("seqtab_downstream");
    let merged = merge(&dir, "m", &["merge_t1", "merge_t2"], &[]);
    let collapsed = dir.join("c.json");
    run(&[
        "collapse-no-mismatch",
        merged.to_str().unwrap(),
        "-o",
        collapsed.to_str().unwrap(),
    ]);
    let nochim = dir.join("nochim.json");
    run(&[
        "remove-bimera-denovo",
        collapsed.to_str().unwrap(),
        "-o",
        nochim.to_str().unwrap(),
    ]);
    // Provenance survives both steps.
    assert_eq!(load(&nochim)["sample_sources"].as_array().unwrap().len(), 5);
    let tsv = dir.join("t.tsv");
    run(&[
        "seq-table-to-tsv",
        nochim.to_str().unwrap(),
        "-o",
        tsv.to_str().unwrap(),
    ]);
}
