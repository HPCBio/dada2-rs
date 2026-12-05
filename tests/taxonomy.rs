//! `assign-species` genus check against R DADA2's `addSpecies` (#391).
//!
//! `tests/fixtures/assign_species/` holds four queries, each contained in at
//! least one reference. R 1.40.0 `addSpecies` keeps only `control`; each other
//! query is dropped by a different part of the genus check:
//!   conflict    — references carry two genus names (Pararhizobium, Rhizobium)
//!   na          — the input genus is NA
//!   escherichia — `matchGenera("Escherichia", "Escherichia/Shigella")` is FALSE

mod common;

use std::process::Command;

use common::{BIN, fixture, scratch};
use serde_json::Value;

#[test]
fn assign_species_matches_r_add_species() {
    let dir = scratch("assign_species_391");
    let out = dir.join("species.json");
    let fx = fixture("assign_species");
    let res = Command::new(BIN)
        .args(["assign-species", "--ref-fasta"])
        .arg(fx.join("species.fa"))
        .arg("-o")
        .arg(&out)
        .arg(fx.join("tax.json"))
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "assign-species failed: {stderr}");

    let v: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    let species: Vec<(String, Value)> = v["assignments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            let id = a["sequence_id"].as_str().unwrap().to_string();
            (
                id,
                a["taxonomy"].as_array().unwrap().last().unwrap().clone(),
            )
        })
        .collect();
    let expected = [
        ("conflict", Value::Null),
        ("control", Value::from("subtilis")),
        ("na", Value::Null),
        ("escherichia", Value::Null),
    ];
    for ((id, got), (want_id, want)) in species.iter().zip(expected) {
        assert_eq!(id, want_id);
        assert_eq!(got, &want, "species for {id}");
    }

    assert!(
        stderr.contains(
            "removed 3 exact species match(es): 1 with no input genus, 1 with a different \
             input genus, 1 whose references carry more than one genus name"
        ),
        "missing or wrong genus-check warning: {stderr}"
    );
}

/// Lowercase every sequence line of a FASTA, keeping headers.
fn lowercase_fasta(text: &str) -> String {
    text.lines()
        .map(|l| {
            if l.starts_with('>') {
                l.to_string()
            } else {
                l.to_ascii_lowercase()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

fn run_ok(args: &[&std::ffi::OsStr]) {
    let res = Command::new(BIN).args(args).output().unwrap();
    assert!(
        res.status.success(),
        "{:?} failed: {}",
        args,
        String::from_utf8_lossy(&res.stderr)
    );
}

fn assignments(path: &std::path::Path) -> Vec<Value> {
    let v: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    v["assignments"].as_array().unwrap().clone()
}

/// R uppercases queries (`getSequences`) and references (`readFasta`), so
/// lowercase input classifies as uppercase does (#400).
#[test]
fn assign_taxonomy_ignores_case() {
    let dir = scratch("assign_taxonomy_case_400");
    let fx = fixture("assign_species");
    // A training set from the species fixture: taxonomy headers from its genus.
    let species = std::fs::read_to_string(fx.join("species.fa")).unwrap();
    let train: String = species
        .lines()
        .map(|l| match l.strip_prefix('>') {
            Some(h) => {
                let genus = h.split_whitespace().nth(1).unwrap();
                format!(">Bacteria;P;C;O;F;{genus};\n")
            }
            None => format!("{l}\n"),
        })
        .collect();
    let tax: Value =
        serde_json::from_str(&std::fs::read_to_string(fx.join("tax.json")).unwrap()).unwrap();
    let queries: String = tax["assignments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            format!(
                ">{}\n{}\n",
                a["sequence_id"].as_str().unwrap(),
                a["sequence"].as_str().unwrap()
            )
        })
        .collect();

    for (case, t, q) in [
        ("upper", train.clone(), queries.clone()),
        ("lower", lowercase_fasta(&train), lowercase_fasta(&queries)),
    ] {
        std::fs::write(dir.join(format!("train.{case}.fa")), t).unwrap();
        std::fs::write(dir.join(format!("q.{case}.fa")), q).unwrap();
        run_ok(&[
            "assign-taxonomy".as_ref(),
            dir.join(format!("q.{case}.fa")).as_os_str(),
            "--ref-fasta".as_ref(),
            dir.join(format!("train.{case}.fa")).as_os_str(),
            "--tax-levels".as_ref(),
            "Kingdom,Phylum,Class,Order,Family,Genus".as_ref(),
            "--output-bootstraps".as_ref(),
            "-o".as_ref(),
            dir.join(format!("tax.{case}.json")).as_os_str(),
        ]);
    }
    let upper = assignments(&dir.join("tax.upper.json"));
    assert_eq!(
        upper[1]["taxonomy"][5], "Bacillus",
        "fixture no longer classifies"
    );
    assert_eq!(upper, assignments(&dir.join("tax.lower.json")));
}

/// As above for `assign-species`: lowercase references and queries (#400).
#[test]
fn assign_species_ignores_case() {
    let dir = scratch("assign_species_case_400");
    let fx = fixture("assign_species");
    let species = std::fs::read_to_string(fx.join("species.fa")).unwrap();
    let mut tax: Value =
        serde_json::from_str(&std::fs::read_to_string(fx.join("tax.json")).unwrap()).unwrap();
    std::fs::write(dir.join("tax.upper.json"), tax.to_string()).unwrap();
    for a in tax["assignments"].as_array_mut().unwrap() {
        a["sequence"] = Value::from(a["sequence"].as_str().unwrap().to_ascii_lowercase());
    }
    std::fs::write(dir.join("tax.lower.json"), tax.to_string()).unwrap();
    std::fs::write(dir.join("species.upper.fa"), &species).unwrap();
    std::fs::write(dir.join("species.lower.fa"), lowercase_fasta(&species)).unwrap();

    for case in ["upper", "lower"] {
        run_ok(&[
            "assign-species".as_ref(),
            "--ref-fasta".as_ref(),
            dir.join(format!("species.{case}.fa")).as_os_str(),
            "-o".as_ref(),
            dir.join(format!("out.{case}.json")).as_os_str(),
            dir.join(format!("tax.{case}.json")).as_os_str(),
        ]);
    }
    // Taxonomy only: like R's addSpecies, the output echoes each input
    // sequence as given.
    let taxonomy = |case: &str| -> Vec<Value> {
        assignments(&dir.join(format!("out.{case}.json")))
            .iter()
            .map(|a| a["taxonomy"].clone())
            .collect()
    };
    let upper = taxonomy("upper");
    assert_eq!(upper[1][6], "subtilis", "fixture no longer assigns");
    assert_eq!(upper, taxonomy("lower"));
}
