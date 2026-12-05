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
