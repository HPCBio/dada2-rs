//! The CLI's contract with callers: argument guards, input validation, flag
//! defaults recorded in output, and the stderr error format.

mod common;

use std::path::Path;
use std::process::Command;

use common::{BIN, err_model, fixture, param_i64, run, run_expect_err, scratch};

#[test]
fn dada_input_output_guards() {
    let dir = scratch("guards");
    let s1 = fixture("sam1F.fastq.gz");
    let s2 = fixture("sam2F.fastq.gz");
    // No error model needed: these must fail during argument validation,
    // before any denoising. We point --error-model at a path that exists so
    // the guard (not a missing-file error) is what trips.
    let err = err_model();

    // >1 input with -o is rejected.
    let e = run_expect_err(&[
        "dada",
        s1.to_str().unwrap(),
        s2.to_str().unwrap(),
        "--error-model",
        err.to_str().unwrap(),
        "-o",
        dir.join("x.json").to_str().unwrap(),
    ]);
    assert!(e.contains("--output"), "unexpected error: {e}");

    // Single input with both -o and --output-dir is rejected (#305).
    let e = run_expect_err(&[
        "dada",
        s1.to_str().unwrap(),
        "--error-model",
        err.to_str().unwrap(),
        "-o",
        dir.join("x.json").to_str().unwrap(),
        "--output-dir",
        dir.join("d").to_str().unwrap(),
    ]);
    assert!(e.contains("--output-dir"), "unexpected error: {e}");
}

/// Non-ACGT input must fail with a usable error, not a panic (issue #101).
///
/// Before the fix, an `N` reached `compute_lambda` and aborted a rayon worker
/// with a message naming neither the sample nor the sequence -- after a
/// potentially long dereplication, and repeated once per worker. Non-ACGT input
/// is a user error with a known remedy (DADA2's workflow requires maxN=0), so it
/// belongs with the other input guards.
#[test]
fn dada_rejects_non_acgt_with_a_clear_error() {
    let dir = scratch("non_acgt");
    let err = err_model();
    let read = |id: &str, seq: &str| format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len()));

    // One clean unique plus one carrying an N, both long enough to clear the
    // k-mer-size guard so the ACGT check is what trips.
    let clean = "ACGTACGTACGTACGTACGTACGTACGTACGT";
    let withn = "ACGTACGTACGTACNTACGTACGTACGTACGT";
    let mut fq = String::new();
    for i in 0..4 {
        fq.push_str(&read(&format!("clean{i}"), clean));
    }
    for i in 0..3 {
        fq.push_str(&read(&format!("ambig{i}"), withn));
    }
    let fq_path = dir.join("withN.fastq");
    std::fs::write(&fq_path, fq).unwrap();

    let e = run_expect_err(&[
        "dada",
        fq_path.to_str().unwrap(),
        "--error-model",
        err.to_str().unwrap(),
        "--threads",
        "1",
        "-o",
        dir.join("out.json").to_str().unwrap(),
    ]);

    // Must be the validation error, and must be actionable: name the base, and
    // point at the fix rather than just refusing.
    assert!(e.contains("non-ACGT"), "unexpected error: {e}");
    assert!(e.contains('N'), "error should name the offending base: {e}");
    assert!(
        e.contains("max-n") || e.contains("filter-and-trim"),
        "error should say how to fix it: {e}"
    );
    // And it must be an error, not a panic escaping a worker thread.
    assert!(
        !e.contains("panicked"),
        "should not panic on non-ACGT input: {e}"
    );
}

/// A quality score above the error model's column count must extend the model and
/// warn, not panic with an index-out-of-bounds (issue #102).
///
/// Mirrors R DADA2 (`dada.R:302-312`), which repeats the last column rather than
/// failing -- a model learned on one run, or on a `--nbases` subsample that missed
/// the top quality bin, would otherwise abort on data R handles. Unlike R the
/// warning is not verbose-gated: extrapolated rates move low-abundance calls, so a
/// run that extrapolates says so.
#[test]
fn dada_extends_error_model_for_out_of_range_quality() {
    let dir = scratch("q_extend");
    let read = |id: &str, seq: &str, q: char| {
        format!("@{id}\n{seq}\n+\n{}\n", q.to_string().repeat(seq.len()))
    };
    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGT";

    // Learn a model from reads capped at Phred 30 ('?'), so err_ncol covers Q0..Q30.
    // Every read carries the same Q, so exactly ONE quality column is populated
    // -- and `interpolate`, the default surface since #205, cannot fit that:
    // its kd-tree has no room to place a vertex away from the lone data point,
    // so the tricube zeroes it and the fit fails (loudly, suggesting
    // `--errfun binned-qual`). `direct` needs only one point. The subject here
    // is quality EXTENSION, not the surface, so pin the setup.
    let learn_fq = dir.join("learn.fastq");
    let mut fq = String::new();
    for i in 0..40 {
        fq.push_str(&read(&format!("l{i}"), seq, '?'));
    }
    std::fs::write(&learn_fq, fq).unwrap();
    let err = dir.join("err_lowq.json");
    run(&[
        "learn-errors",
        learn_fq.to_str().unwrap(),
        "--errfun",
        "loess",
        "--loess-surface",
        "direct",
        "--threads",
        "1",
        "-o",
        err.to_str().unwrap(),
    ]);

    // Denoise reads at Phred 40 ('I') -- above what the model covers.
    let hi_fq = dir.join("hi.fastq");
    let mut fq = String::new();
    for i in 0..6 {
        fq.push_str(&read(&format!("h{i}"), seq, 'I'));
    }
    std::fs::write(&hi_fq, fq).unwrap();
    let out = dir.join("hi.json");

    let res = Command::new(BIN)
        .args([
            "dada",
            hi_fq.to_str().unwrap(),
            "--error-model",
            err.to_str().unwrap(),
            "--threads",
            "1",
            "-o",
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);

    assert!(
        res.status.success(),
        "out-of-range quality should extend the model, not fail: {stderr}"
    );
    assert!(
        !stderr.contains("index out of bounds"),
        "must not panic on out-of-range quality: {stderr}"
    );
    // The extrapolation must be announced without needing --verbose.
    assert!(
        stderr.contains("warning") && stderr.contains("Extending"),
        "extension should warn unconditionally: {stderr}"
    );
    assert!(
        stderr.contains("extrapolated"),
        "warning should say the rates are extrapolated: {stderr}"
    );
    assert!(out.exists(), "no output written");
}

/// CLI failures use a stable, parseable one-line format on stderr:
///
/// ```text
/// dada2-rs: error[<ErrorKind>]: <message>
/// ```
///
/// Pinned because consumers (pipelines, nf-core wrappers) may match on it, and
/// because the default `main() -> io::Result` behaviour it replaced printed the
/// `Debug` of io::Error -- `Error: Custom { kind: Other, error: "..." }` -- which
/// buried the message in a struct dump.
#[test]
fn cli_errors_use_the_documented_format() {
    let dir = scratch("err_format");
    let err = err_model();
    let missing = dir.join("does_not_exist.json");

    let e = run_expect_err(&[
        "dada",
        missing.to_str().unwrap(),
        "--error-model",
        err.to_str().unwrap(),
        "-o",
        dir.join("out.json").to_str().unwrap(),
    ]);
    let line = e.lines().next().unwrap_or_default();
    assert!(
        line.starts_with("dada2-rs: error[") && line.contains("]: "),
        "error line does not match `dada2-rs: error[Kind]: message`: {line:?}"
    );
    // The kind must be the ErrorKind token, not prose, so it can be matched on.
    assert!(
        line.starts_with("dada2-rs: error[NotFound]: "),
        "expected NotFound for a missing input: {line:?}"
    );
    // The path belongs in the message (WithPath), not just the kind.
    assert!(
        line.contains("does_not_exist.json"),
        "message should name the offending path: {line:?}"
    );
    // No struct dump from the std runtime's Debug formatting.
    assert!(!e.contains("Custom {"), "raw io::Error Debug leaked: {e}");
}

/// `--homo-gap-p`, when unset, must default to `--gap-p` (R's
/// `HOMOPOLYMER_GAP_PENALTY = NULL` semantics); both are recorded in the output
/// `params` block. With neither flag the defaults are -8/-8 (unchanged).
#[test]
fn dada_homo_gap_defaults_to_gap_penalty() {
    let dir = scratch("gap_penalty");
    let err = err_model();
    let s1 = fixture("sam1F.fastq.gz");

    let run_dada = |out: &Path, extra: &[&str]| {
        let mut args = vec![
            "dada",
            s1.to_str().unwrap(),
            "--error-model",
            err.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ];
        args.extend_from_slice(extra);
        run(&args);
    };

    // Default: both -8.
    let def = dir.join("def.json");
    run_dada(&def, &[]);
    assert_eq!(param_i64(&def, "gap_p"), -8);
    assert_eq!(param_i64(&def, "homo_gap_p"), -8);

    // --gap-p set, --homo-gap-p unset: homo falls back to gap.
    let g = dir.join("g.json");
    run_dada(&g, &["--gap-p", "-4"]);
    assert_eq!(param_i64(&g, "gap_p"), -4);
    assert_eq!(param_i64(&g, "homo_gap_p"), -4);

    // Both set: independent.
    let gh = dir.join("gh.json");
    run_dada(&gh, &["--gap-p", "-4", "--homo-gap-p", "-1"]);
    assert_eq!(param_i64(&gh, "gap_p"), -4);
    assert_eq!(param_i64(&gh, "homo_gap_p"), -1);

    // Positive penalties are normalized to negative (R dada.R:223-227): a
    // positive --gap-p flips sign and homo falls back to the normalized value;
    // a positive --homo-gap-p flips independently.
    let pos = dir.join("pos.json");
    run_dada(&pos, &["--gap-p", "8"]);
    assert_eq!(param_i64(&pos, "gap_p"), -8);
    assert_eq!(param_i64(&pos, "homo_gap_p"), -8);

    let posh = dir.join("posh.json");
    run_dada(&posh, &["--gap-p", "-4", "--homo-gap-p", "1"]);
    assert_eq!(param_i64(&posh, "gap_p"), -4);
    assert_eq!(param_i64(&posh, "homo_gap_p"), -1);
}

/// Boolean flags that default to true must accept `=false` and keep accepting
/// the bare flag (#296). Before the fix they were clap `SetTrue` flags: the
/// bare flag was a no-op and `--flag false` was a parse error, so none could
/// be turned off — a `--primer-rev` given in R's read orientation was
/// reverse-complemented a second time and every read was discarded.
#[test]
fn true_default_bool_flags_accept_false() {
    let dir = scratch("bool_flags");
    let fwd = "AGAGTTTGATCCTGGCTCAG";
    let rev = "GGTTACCTTGTTACGACTT";
    let rc = |s: &str| -> String {
        s.chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                _ => 'A',
            })
            .collect()
    };
    let body = "ACGTTGCAGGCTAACCGTAGCATCGGATCCTAGGCTTAACGTCAGTCAGGATCCATGCAAGT";
    let read = format!("{fwd}{body}{}", rc(rev));
    let fq = dir.join("in.fq");
    let rec = |id: &str, s: &str| format!("@{id}\n{s}\n+\n{}\n", "I".repeat(s.len()));
    std::fs::write(&fq, rec("f", &read) + &rec("r", &rc(&read))).unwrap();
    let fq = fq.to_str().unwrap();

    // Output reads of a remove-primers run with extra flags.
    let reads = |name: &str, extra: &[&str]| -> Vec<String> {
        let out = dir.join(format!("{name}.fq"));
        let json = dir.join(format!("{name}.json"));
        let base = [
            "remove-primers",
            fq,
            "--primer-fwd",
            fwd,
            "--compress=false",
            "--fout",
            out.to_str().unwrap(),
            "-o",
            json.to_str().unwrap(),
        ];
        run(&[&base[..], extra].concat());
        // No reads out writes no FASTQ.
        let text = std::fs::read_to_string(out).unwrap_or_default();
        text.lines().skip(1).step_by(4).map(String::from).collect()
    };
    let default = reads("default", &["--primer-rev", rev]);
    assert_eq!(default, vec![body.to_string(), body.to_string()]);
    let bare = reads(
        "bare",
        &[
            "--orient",
            "--trim-fwd",
            "--trim-rev",
            "--rc-primer-rev",
            "--primer-rev",
            rev,
        ],
    );
    assert_eq!(bare, default, "bare flags keep their true default");

    let r_orientation = rc(rev);
    assert!(reads("double_rc", &["--primer-rev", &r_orientation]).is_empty());
    assert_eq!(
        reads(
            "r_conv",
            &["--primer-rev", &r_orientation, "--rc-primer-rev=false"]
        ),
        default,
    );
    assert_eq!(
        reads("no_orient", &["--primer-rev", rev, "--orient=false"]).len(),
        1
    );
    assert_eq!(
        reads("no_trim_fwd", &["--primer-rev", rev, "--trim-fwd=false"])[0],
        format!("{fwd}{body}")
    );
    assert_eq!(
        reads("no_trim_rev", &["--primer-rev", rev, "--trim-rev=false"])[0],
        format!("{body}{}", rc(rev))
    );

    // --compress: remove-primers and filter-and-trim, both directions.
    let gz = |p: &Path| std::fs::read(p).unwrap().starts_with(&[0x1f, 0x8b]);
    assert!(!gz(&dir.join("default.fq")));
    let rp_gz = dir.join("rp_gz.fq.gz");
    run(&[
        "remove-primers",
        fq,
        "--primer-fwd",
        fwd,
        "--fout",
        rp_gz.to_str().unwrap(),
        "-o",
        "/dev/null",
    ]);
    assert!(gz(&rp_gz), "remove-primers compresses by default");
    for (flag, want) in [(None, true), (Some("--compress=false"), false)] {
        let filt = dir.join(format!("ft_{want}.fq"));
        let mut args = vec![
            "filter-and-trim",
            "--fwd",
            fq,
            "--filt",
            filt.to_str().unwrap(),
            "-o",
            "/dev/null",
        ];
        args.extend(flag);
        run(&args);
        assert_eq!(gz(&filt), want, "filter-and-trim {flag:?}");
    }
}

/// Orient-only mode (#411): `--anchor` sites, and any primers given with them,
/// vote on each read's strand; nothing is trimmed, ties are dropped and
/// unanchored reads go to `--unanchored-out`.
#[test]
fn remove_primers_anchor_orient_only() {
    let dir = scratch("anchor_orient");
    let rc = |s: &str| -> String {
        s.chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                _ => 'A',
            })
            .collect()
    };
    let primer = "AGAGTTTGATCCTGGCTCAG";
    let a1 = "GTGCCAGCCGCCGCGGTAA";
    let a2 = "ATTAGATACCCTGGTAGTCC";
    let fill = "CTTGACATCCAGTAGAGCTCAAGG";
    let sense = format!("{fill}{a1}{fill}{a2}{fill}");
    let reads = [
        ("sense", sense.clone()),
        ("anti", rc(&sense)),
        ("none", format!("{fill}{fill}")),
        ("tie", format!("{a1}{fill}{}", rc(a2))),
        ("primer_only", rc(&format!("{primer}{fill}"))),
    ];
    let fq = dir.join("in.fq");
    let text: String = reads
        .iter()
        .map(|(id, s)| format!("@{id}\n{s}\n+\n{}\n", "I".repeat(s.len())))
        .collect();
    std::fs::write(&fq, text).unwrap();
    let (out, side, json) = (
        dir.join("out.fq"),
        dir.join("unanchored.fq"),
        dir.join("stats.json"),
    );
    let fq = fq.to_str().unwrap();
    run(&[
        "remove-primers",
        fq,
        "--anchor",
        a1,
        "--anchor",
        a2,
        "--primer-fwd",
        primer,
        "--max-mismatch",
        "1",
        "--compress=false",
        "--fout",
        out.to_str().unwrap(),
        "--unanchored-out",
        side.to_str().unwrap(),
        "-o",
        json.to_str().unwrap(),
    ]);
    let seqs = |p: &Path| -> Vec<String> {
        let t = std::fs::read_to_string(p).unwrap();
        t.lines().skip(1).step_by(4).map(String::from).collect()
    };
    let primer_read = format!("{primer}{fill}");
    assert_eq!(seqs(&out), [sense.clone(), sense, primer_read]);
    assert_eq!(seqs(&side), [format!("{fill}{fill}")]);
    let stats: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&json).unwrap()).unwrap();
    for (key, want) in [
        ("reads_in", 5),
        ("reads_out", 3),
        ("reads_reoriented", 2),
        ("reads_unanchored", 1),
        ("reads_tied", 1),
        ("reads_discordant", 0),
    ] {
        assert_eq!(stats[key], want, "{key}");
    }

    // Trimming and primer orientation flags have no meaning here.
    let err = run_expect_err(&[
        "remove-primers",
        fq,
        "--anchor",
        a1,
        "--trim-fwd=false",
        "--fout",
        "/dev/null",
    ]);
    assert!(err.contains("cannot be used with"), "{err}");
    let err = run_expect_err(&[
        "remove-primers",
        fq,
        "--primer-fwd",
        primer,
        "--unanchored-out",
        "x.fq",
        "--fout",
        "/dev/null",
    ]);
    assert!(err.contains("--anchor"), "{err}");
}

/// `primer-summary` (#230): per-primer strand, offset and mismatch counts,
/// pair orientation for paired and single-end input, the panel file, the
/// TSV view and `--max-reads`.
#[test]
fn primer_summary_paired_and_single() {
    let dir = scratch("primer_summary");
    let rc = |s: &str| -> String {
        s.chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                _ => 'A',
            })
            .collect()
    };
    let (f, r) = ("AGAGTTTGATCCTGGCTCAG", "GGTTACCTTGTTACGACTT");
    let body = "ACGTTGCAGGCTAACCGTAGCATCGGATCCTAGGCTTAACGTCAGTCAGGATCCATGCAAGT";
    // Pairs: directional with a 3 bp spacer before F, swapped, and primerless.
    let pairs = [
        (format!("TCA{f}{body}"), format!("{r}{}", rc(body))),
        (format!("{r}{}", rc(body)), format!("{f}{body}")),
        (body.to_string(), rc(body)),
    ];
    let rec = |id: usize, s: &str| format!("@p{id}\n{s}\n+\n{}\n", "I".repeat(s.len()));
    let (r1, r2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    let text = |m: usize| -> String {
        pairs
            .iter()
            .enumerate()
            .map(|(i, p)| rec(i, if m == 0 { &p.0 } else { &p.1 }))
            .collect()
    };
    std::fs::write(&r1, text(0)).unwrap();
    std::fs::write(&r2, text(1)).unwrap();
    let panel = dir.join("panel.tsv");
    std::fs::write(
        &panel,
        format!("# test\nprimer\tF\t{f}\nprimer\tR\t{r}\npair\tF\tR\n"),
    )
    .unwrap();

    let json = |p: &Path| -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
    };
    let (out, tsv) = (dir.join("paired.json"), dir.join("paired.tsv"));
    run(&[
        "primer-summary",
        "--fwd",
        r1.to_str().unwrap(),
        "--rev",
        r2.to_str().unwrap(),
        "--panel",
        panel.to_str().unwrap(),
        "--tsv",
        tsv.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    let v = json(&out);
    assert_eq!(v["dada2_rs_command"], "primer-summary");
    assert_eq!(
        (v["reads_scanned"].clone(), v["paired"].clone()),
        (3.into(), true.into())
    );
    let p = &v["pairs"][0];
    for (key, want) in [
        ("forward", 1),
        ("reverse", 1),
        ("neither", 1),
        ("complete_forward", 1),
        ("complete_reverse", 1),
    ] {
        assert_eq!(p[key], want, "{key}");
    }
    let site = |mate: &str, primer: &str| -> serde_json::Value {
        v["sites"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["mate"] == mate && s["primer"] == primer && s["strand"] == "sense")
            .unwrap()
            .clone()
    };
    // F sits after the 3 bp spacer in R1 and at the start in R2.
    assert_eq!(site("R1", "F")["offsets"], serde_json::json!({"3": 1}));
    assert_eq!(site("R2", "F")["offsets"], serde_json::json!({"0": 1}));
    assert_eq!(v["combinations"][0]["reads"], 1);
    let t = std::fs::read_to_string(&tsv).unwrap();
    assert!(t.starts_with("mate\tprimer\tstrand\treads\tfraction\toffset_mode"));
    assert!(
        t.contains("R1\tF\tsense\t1\t0.3333\t3\t1\t3\t3\t0:1\n"),
        "{t}"
    );

    // Single-end, flags instead of the panel, first two reads only.
    let single = dir.join("single.json");
    run(&[
        "primer-summary",
        "--fwd",
        r1.to_str().unwrap(),
        "--primer",
        &format!("F={f}"),
        "--primer",
        &format!("R={r}"),
        "--pair",
        "F,R",
        "--max-reads",
        "2",
        "-o",
        single.to_str().unwrap(),
    ]);
    let v = json(&single);
    assert_eq!(
        (v["reads_scanned"].clone(), v["paired"].clone()),
        (2.into(), false.into())
    );
    // A single read carries one primer here, so orientation needs no pair.
    assert_eq!(
        (
            v["pairs"][0]["forward"].clone(),
            v["pairs"][0]["reverse"].clone()
        ),
        (1.into(), 1.into())
    );

    // --max-offset 2 drops F behind its 3 bp spacer from the pair counts only.
    fn site_count(v: &serde_json::Value, mate: &str, primer: &str) -> u64 {
        v["sites"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["mate"] == mate && s["primer"] == primer && s["strand"] == "sense")
            .unwrap()["reads"]
            .as_u64()
            .unwrap()
    }
    let near = dir.join("near.json");
    let paired_args = |extra: &[&str], out: &Path| {
        let mut a = vec![
            "primer-summary".to_string(),
            "--fwd".into(),
            r1.to_str().unwrap().into(),
            "--rev".into(),
            r2.to_str().unwrap().into(),
            "--panel".into(),
            panel.to_str().unwrap().into(),
            "-o".into(),
            out.to_str().unwrap().into(),
        ];
        a.extend(extra.iter().map(|s| s.to_string()));
        a
    };
    let args = paired_args(&["--max-offset", "2"], &near);
    run(&args.iter().map(String::as_str).collect::<Vec<_>>());
    let v = json(&near);
    assert_eq!(v["max_offset"], 2);
    let p = &v["pairs"][0];
    assert_eq!(
        (p["forward"].clone(), p["complete_forward"].clone()),
        (1.into(), 0.into())
    );
    assert_eq!(
        site_count(&v, "R1", "F"),
        1,
        "the per-site table keeps the hit"
    );
    let any = dir.join("any.json");
    let args = paired_args(&["--max-offset", "Inf"], &any);
    run(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(json(&any)["max_offset"].is_null());
    let args = paired_args(&["--max-offset", "far"], &any);
    let err = run_expect_err(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(err.contains("not a base count"), "{err}");

    let err = run_expect_err(&["primer-summary", "--fwd", r1.to_str().unwrap()]);
    assert!(err.contains("no primers"), "{err}");
}

/// Each `--diag-dir` iteration carries the model matrices, and the last one
/// is the model `learn-errors` writes.
#[test]
fn learn_errors_diag_dir_holds_each_iteration_model() {
    let dir = scratch("diag_iter");
    let diag = dir.join("diag");
    let err = dir.join("err.json");
    run(&[
        "learn-errors",
        fixture("sam1F.fastq.gz").to_str().unwrap(),
        "--threads",
        "2",
        "--diag-dir",
        diag.to_str().unwrap(),
        "-o",
        err.to_str().unwrap(),
    ]);
    let load = |p: &Path| -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
    };
    let model = load(&err);
    let n = model["iterations"].as_u64().unwrap();
    let nq = model["nq"].as_u64().unwrap() as usize;
    for i in 1..=n {
        let it = load(&diag.join(format!("iter_{i:03}.json")));
        assert_eq!(it["nq"].as_u64().unwrap() as usize, nq);
        for key in ["trans", "err_in", "err_out"] {
            let rows = it[key].as_array().unwrap();
            assert_eq!(rows.len(), 16, "iter {i} {key}");
            assert!(rows.iter().all(|r| r.as_array().unwrap().len() == nq));
        }
    }
    // Each iteration's input is the previous iteration's fit.
    for i in 2..=n {
        let prev = load(&diag.join(format!("iter_{:03}.json", i - 1)));
        let it = load(&diag.join(format!("iter_{i:03}.json")));
        assert_eq!(it["err_in"], prev["err_out"], "iter {i} err_in");
    }
    let first = load(&diag.join("iter_001.json"));
    assert_ne!(
        first["err_in"], first["err_out"],
        "iter 1 input is the initial model"
    );
    let last = load(&diag.join(format!("iter_{n:03}.json")));
    for key in ["trans", "err_in", "err_out"] {
        assert_eq!(last[key], model[key], "last iteration {key} != final model");
    }
}

/// Stopping at `--max-consist` warns without `--verbose` and records how much
/// each iteration moved the rates; a converged run does not warn.
#[test]
fn learn_errors_warns_when_not_converged() {
    let dir = scratch("not_converged");
    let learn = |max: &str, out: &Path| {
        let res = Command::new(BIN)
            .args([
                "learn-errors",
                fixture("sam1F.fastq.gz").to_str().unwrap(),
                "--threads",
                "2",
                "--max-consist",
                max,
                "-o",
                out.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(res.status.success());
        let model: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(out).unwrap()).unwrap();
        (String::from_utf8_lossy(&res.stderr).into_owned(), model)
    };

    let (stderr, model) = learn("2", &dir.join("short.json"));
    assert!(
        stderr.contains("WARNING: not converged after 2 iterations")
            && stderr.contains("still changing"),
        "{stderr}"
    );
    assert_eq!(model["change_per_iteration"].as_array().unwrap().len(), 2);
    assert!(model["stalled_from"].is_null());

    let (stderr, model) = learn("10", &dir.join("full.json"));
    assert_eq!(model["converged"], true);
    assert!(!stderr.contains("not converged"), "{stderr}");
}
