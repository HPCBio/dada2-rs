//! Taxonomy: `assign-taxonomy`, `assign-species`, `tax-to-tsv`.
//!
//! `assign-species`'s genus check ports R DADA2's `addSpecies` and
//! `matchGenera` (Benjamin Callahan, R/taxonomy.R).

use std::{io, path::Path};

use dada2_rs::{cli, misc, taxonomy};

use misc::{Tagged, read_fasta_records, read_tagged_json};
use serde::Serialize;
use taxonomy::{
    ModelLayout, SpeciesHit, SpeciesOptions, SpeciesRef, TaxonomyOptions, TaxonomyRef,
    assign_species, assign_taxonomy,
};

use misc::WithPath;

pub(crate) fn run_assign_taxonomy(args: cli::AssignTaxonomyArgs) -> io::Result<()> {
    let cli::AssignTaxonomyArgs {
        input,
        ref_fasta,
        min_boot,
        try_rc,
        output_bootstraps,
        tax_levels,
        seed,
        threads,
        output,
        compact,
        verbose,
        compression: _,
    } = args;
    const MIN_REF_LEN: usize = 20;
    const DADA2_UNSPEC: &str = "_DADA2_UNSPECIFIED";

    // ---- Read queries ----
    let queries = read_query_sequences(&input).with_path(&input)?;
    let query_seqs: Vec<&[u8]> = queries.iter().map(|(_, s)| s.as_slice()).collect();
    let rcs: Vec<Vec<u8>> = if try_rc {
        query_seqs.iter().map(|&s| rc_bytes(s)).collect()
    } else {
        vec![]
    };
    let rc_refs: Vec<&[u8]> = rcs.iter().map(|s| s.as_slice()).collect();

    // ---- Read and parse reference FASTA ----
    let raw_refs = read_reference_fasta(&ref_fasta)?;
    let raw_refs: Vec<(String, Vec<u8>)> = raw_refs
        .into_iter()
        .filter(|(_, seq)| seq.len() >= MIN_REF_LEN)
        .collect();

    if raw_refs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "No reference sequences passed the minimum length filter.",
        ));
    }
    if !raw_refs[0].0.contains(';') {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Reference header does not look like a taxonomy string (no ';'). \
             Use --ref-fasta with a DADA2-formatted taxonomy reference.",
        ));
    }

    // Each header's non-empty fields, padded with _DADA2_UNSPECIFIED to the
    // deepest header, joined: the string a reference is grouped by. Built
    // straight from the header, and dropped once every reference has its
    // index; on MIDORI2 CO1 the per-reference copies were 2.4 GB at the peak.
    let max_depth = raw_refs
        .iter()
        .map(|(hdr, _)| hdr.split(';').filter(|s| !s.is_empty()).count())
        .max()
        .unwrap_or(0);
    let full_strings: Vec<String> = raw_refs
        .iter()
        .map(|(hdr, _)| {
            let mut f: Vec<&str> = hdr.split(';').filter(|s| !s.is_empty()).collect();
            f.resize(max_depth, DADA2_UNSPEC);
            f.join(";")
        })
        .collect();
    let mut genus_uniq: Vec<String> = full_strings
        .iter()
        .map(String::as_str)
        .collect::<std::collections::HashSet<&str>>()
        .into_iter()
        .map(str::to_string)
        .collect();
    genus_uniq.sort_unstable(); // stable ordering for reproducibility
    let ref_to_genus: Vec<usize> = {
        let genus_to_idx: std::collections::HashMap<&str, usize> = genus_uniq
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();
        full_strings
            .iter()
            .map(|s| genus_to_idx[s.as_str()])
            .collect()
    };
    drop(full_strings);
    // Only the sequences are needed from here on.
    let ref_seqs_owned: Vec<Vec<u8>> = raw_refs.into_iter().map(|(_, s)| s).collect();

    // Split each unique genus string into level fields.
    let genus_fields: Vec<Vec<String>> = genus_uniq
        .iter()
        .map(|s| {
            let mut f: Vec<String> = s
                .split(';')
                .filter(|x| !x.is_empty())
                .map(|x| x.to_string())
                .collect();
            while f.len() < max_depth {
                f.push(DADA2_UNSPEC.to_string());
            }
            f
        })
        .collect();

    // Build integer-factor matrix [ngenus × nlevel] (1-based, sorted alpha).
    let ngenus = genus_uniq.len();
    let nlevel = max_depth;
    let mut genus_tax = vec![0usize; ngenus * nlevel];
    for l in 0..nlevel {
        let mut level_vals: Vec<String> = genus_fields.iter().map(|f| f[l].clone()).collect();
        level_vals.sort_unstable();
        level_vals.dedup();
        let level_map: std::collections::HashMap<&str, usize> = level_vals
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i + 1))
            .collect();
        for g in 0..ngenus {
            genus_tax[g * nlevel + l] = level_map[genus_fields[g][l].as_str()];
        }
    }

    let ref_seqs: Vec<&[u8]> = ref_seqs_owned.iter().map(|s| s.as_slice()).collect();

    if verbose {
        eprintln!(
            "[assign-taxonomy] {} queries, {} references, {} unique taxa, {} levels",
            queries.len(),
            ref_seqs.len(),
            ngenus,
            nlevel,
        );
    }
    // Development override for A/B runs (#427); normally the size decides.
    let layout = match std::env::var("DADA2RS_TAX_LAYOUT").as_deref() {
        Ok("dense") => ModelLayout::Dense,
        Ok("sparse") => ModelLayout::Sparse,
        Ok(other) => {
            eprintln!(
                "dada2-rs: warning: DADA2RS_TAX_LAYOUT={other:?} is not recognised \
                 (dense|sparse); choosing by size."
            );
            ModelLayout::Auto
        }
        Err(_) => ModelLayout::Auto,
    };

    // ---- Run classifier ----
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;

    let result = pool
        .install(|| {
            assign_taxonomy(
                &query_seqs,
                &rc_refs,
                &TaxonomyRef {
                    refs: &ref_seqs,
                    ref_to_genus: &ref_to_genus,
                    genus_tax: &genus_tax,
                    nlevel,
                },
                TaxonomyOptions {
                    try_rc,
                    seed,
                    verbose,
                    layout,
                },
            )
        })
        .map_err(io::Error::other)?;

    // ---- Assemble output ----
    #[derive(Serialize)]
    struct TaxAssignment {
        sequence_id: String,
        sequence: String,
        taxonomy: Vec<Option<String>>,
        #[serde(skip_serializing_if = "Option::is_none")]
        bootstrap: Option<Vec<u32>>,
    }
    #[derive(Serialize)]
    struct AssignTaxOutput {
        levels: Vec<String>,
        assignments: Vec<TaxAssignment>,
    }

    let out_levels: Vec<String> = tax_levels
        .iter()
        .take(nlevel)
        .cloned()
        .chain((tax_levels.len()..nlevel).map(|i| format!("Level{}", i + 1)))
        .collect();

    let assignments: Vec<TaxAssignment> = queries
        .iter()
        .enumerate()
        .map(|(i, (id, seq))| {
            let (taxonomy, bootstrap) = if let Some(g) = result.assignments[i] {
                let fields: Vec<&str> = genus_fields[g].iter().map(|s| s.as_str()).collect();
                let boot = &result.boot_counts[i];
                let mut tax = Vec::with_capacity(nlevel);
                let mut passed = true;
                for l in 0..nlevel {
                    let b = boot.get(l).copied().unwrap_or(0);
                    if passed && b >= min_boot {
                        let s = fields.get(l).copied().unwrap_or(DADA2_UNSPEC);
                        tax.push(if s == DADA2_UNSPEC {
                            None
                        } else {
                            Some(s.to_string())
                        });
                    } else {
                        passed = false;
                        tax.push(None);
                    }
                }
                let boot_out = if output_bootstraps {
                    Some(boot.clone())
                } else {
                    None
                };
                (tax, boot_out)
            } else {
                let boot_out = if output_bootstraps {
                    Some(vec![0u32; nlevel])
                } else {
                    None
                };
                (vec![None; nlevel], boot_out)
            };
            TaxAssignment {
                sequence_id: id.clone(),
                sequence: String::from_utf8_lossy(seq).into_owned(),
                taxonomy,
                bootstrap,
            }
        })
        .collect();

    let out = AssignTaxOutput {
        levels: out_levels,
        assignments,
    };
    let tagged = Tagged::new("assign-taxonomy", out);
    let json = if compact {
        serde_json::to_string(&tagged)
    } else {
        serde_json::to_string_pretty(&tagged)
    }
    .map_err(io::Error::other)?;

    match output {
        Some(path) => misc::write_maybe_gz(&path, json.as_bytes())?,
        None => println!("{json}"),
    }
    Ok(())
}

pub(crate) fn run_assign_species(args: cli::AssignSpeciesArgs) -> io::Result<()> {
    let cli::AssignSpeciesArgs {
        input,
        ref_fasta,
        allow_multiple,
        try_rc,
        output,
        compact,
        verbose,
        compression: _,
    } = args;
    const MIN_REF_LEN: usize = 20;

    // ---- Read input taxonomy JSON ----
    #[derive(serde::Deserialize)]
    struct TaxAssignmentIn {
        sequence_id: String,
        sequence: String,
        taxonomy: Vec<Option<String>>,
        #[serde(default)]
        bootstrap: Option<Vec<u32>>,
    }
    #[derive(serde::Deserialize)]
    struct AssignTaxIn {
        levels: Vec<String>,
        assignments: Vec<TaxAssignmentIn>,
    }
    let tax_in: AssignTaxIn = read_tagged_json(&input, &["assign-taxonomy"]).with_path(&input)?;

    // Uppercased, as R's getSequences does (#400).
    let query_seqs_owned: Vec<Vec<u8>> = tax_in
        .assignments
        .iter()
        .map(|a| a.sequence.to_ascii_uppercase().into_bytes())
        .collect();
    let query_seqs: Vec<&[u8]> = query_seqs_owned.iter().map(|s| s.as_slice()).collect();

    // ---- Read and parse species reference FASTA ----
    let raw_refs = read_reference_fasta(&ref_fasta)?;
    let mut ref_seqs_owned: Vec<Vec<u8>> = Vec::new();
    let mut ref_genus_owned: Vec<String> = Vec::new();
    let mut ref_species_owned: Vec<String> = Vec::new();

    for (header, seq) in raw_refs {
        if seq.len() < MIN_REF_LEN {
            continue;
        }
        let mut fields = header.split_whitespace();
        let _id = fields.next(); // accession, ignored
        let genus = fields.next().unwrap_or("").to_string();
        let species = fields.next().unwrap_or("").to_string();
        if genus.is_empty() || species.is_empty() {
            continue;
        }
        ref_seqs_owned.push(seq);
        ref_genus_owned.push(genus);
        ref_species_owned.push(species);
    }

    if ref_seqs_owned.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "No valid reference sequences found. Expected '>ID genus species' headers.",
        ));
    }

    if verbose {
        eprintln!(
            "[assign-species] {} queries, {} references",
            query_seqs.len(),
            ref_seqs_owned.len(),
        );
    }

    let ref_seqs: Vec<&[u8]> = ref_seqs_owned.iter().map(|s| s.as_slice()).collect();
    let ref_genus: Vec<&str> = ref_genus_owned.iter().map(|s| s.as_str()).collect();
    let ref_species: Vec<&str> = ref_species_owned.iter().map(|s| s.as_str()).collect();

    let hits: Vec<SpeciesHit> = assign_species(
        &query_seqs,
        &SpeciesRef {
            ref_seqs: &ref_seqs,
            ref_genus: &ref_genus,
            ref_species: &ref_species,
        },
        SpeciesOptions {
            max_species: allow_multiple,
            try_rc,
            verbose,
        },
    );

    // ---- Build new levels: drop existing "Species", append new "Species" ----
    let species_idx = tax_in.levels.iter().position(|l| l == "Species");
    // R's addSpecies checks the Genus column, or the last column without one.
    let genus_idx = tax_in.levels.iter().position(|l| l == "Genus").or_else(|| {
        (0..tax_in.levels.len())
            .rev()
            .find(|&i| Some(i) != species_idx)
    });
    let new_levels: Vec<String> = tax_in
        .levels
        .iter()
        .filter(|l| *l != "Species")
        .cloned()
        .chain(std::iter::once("Species".to_string()))
        .collect();

    // ---- Combine taxonomy + species hit per assignment ----
    #[derive(Serialize)]
    struct TaxAssignmentOut {
        sequence_id: String,
        sequence: String,
        taxonomy: Vec<Option<String>>,
        #[serde(skip_serializing_if = "Option::is_none")]
        bootstrap: Option<Vec<u32>>,
    }

    let mut outcomes = [0usize; SpeciesOutcome::COUNT];
    let assignments_out: Vec<TaxAssignmentOut> = tax_in
        .assignments
        .into_iter()
        .zip(hits)
        .map(|(a, hit)| {
            let assigned_gen = genus_idx.and_then(|gi| a.taxonomy.get(gi)?.as_deref());
            let outcome = species_outcome(&hit, assigned_gen);
            outcomes[outcome as usize] += 1;
            let species = match outcome {
                SpeciesOutcome::Assigned => hit.species,
                _ => None,
            };

            // Drop the old Species column from taxonomy + bootstrap, then
            // append the species call (no bootstrap entry — exact-match).
            let mut new_tax: Vec<Option<String>> = a
                .taxonomy
                .into_iter()
                .enumerate()
                .filter(|(i, _)| Some(*i) != species_idx)
                .map(|(_, t)| t)
                .collect();
            new_tax.push(species);

            let new_boot = a.bootstrap.map(|mut b| {
                if let Some(si) = species_idx
                    && si < b.len()
                {
                    b.remove(si);
                }
                b
            });

            TaxAssignmentOut {
                sequence_id: a.sequence_id,
                sequence: a.sequence,
                taxonomy: new_tax,
                bootstrap: new_boot,
            }
        })
        .collect();

    report_genus_drops(&outcomes);

    #[derive(Serialize)]
    struct AssignSpeciesOutput {
        levels: Vec<String>,
        assignments: Vec<TaxAssignmentOut>,
    }

    let out = AssignSpeciesOutput {
        levels: new_levels,
        assignments: assignments_out,
    };
    let tagged = Tagged::new("assign-species", out);
    let json = if compact {
        serde_json::to_string(&tagged)
    } else {
        serde_json::to_string_pretty(&tagged)
    }
    .map_err(io::Error::other)?;

    match output {
        Some(path) => misc::write_maybe_gz(&path, json.as_bytes())?,
        None => println!("{json}"),
    }
    Ok(())
}

pub(crate) fn run_tax_to_tsv(args: cli::TaxToTsvArgs) -> io::Result<()> {
    let cli::TaxToTsvArgs {
        input,
        na_string,
        output,
    } = args;
    #[derive(serde::Deserialize)]
    struct TaxAssignment {
        sequence_id: String,
        taxonomy: Vec<Option<String>>,
    }
    #[derive(serde::Deserialize)]
    struct TaxJson {
        levels: Vec<String>,
        assignments: Vec<TaxAssignment>,
    }

    let tax: TaxJson =
        read_tagged_json(&input, &["assign-taxonomy", "assign-species"]).with_path(&input)?;

    let mut out: Box<dyn io::Write> = match output {
        Some(ref path) => Box::new(io::BufWriter::new(std::fs::File::create(path)?)),
        None => Box::new(io::BufWriter::new(std::io::stdout())),
    };

    // Header: sequence_id <TAB> level1 <TAB> level2 ...
    write!(out, "sequence_id")?;
    for level in &tax.levels {
        write!(out, "\t{level}")?;
    }
    writeln!(out)?;

    for a in &tax.assignments {
        write!(out, "{}", a.sequence_id)?;
        for l in 0..tax.levels.len() {
            let cell = a
                .taxonomy
                .get(l)
                .and_then(|x| x.as_deref())
                .unwrap_or(na_string.as_str());
            write!(out, "\t{cell}")?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok(())
}

/// Read a reference FASTA, sequences uppercased as R's `readFasta` does: the
/// k-mer and containment matches accept only uppercase `ACGT` (#400).
fn read_reference_fasta(path: &Path) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut records = read_fasta_records(path).with_path(path)?;
    for (_, seq) in &mut records {
        seq.make_ascii_uppercase();
    }
    Ok(records)
}

/// Read query sequences from a FASTA file or a sequence-table JSON.
///
/// Returns `(sequence_id, sequence_bytes)` pairs, sequences uppercased as R's
/// `getSequences` does (#400).  The input format is detected by file
/// extension: `.json` (or `.json.gz`) triggers JSON parse; anything else is
/// treated as FASTA.
fn read_query_sequences(path: &Path) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut records = read_query_records(path)?;
    for (_, seq) in &mut records {
        seq.make_ascii_uppercase();
    }
    Ok(records)
}

fn read_query_records(path: &Path) -> io::Result<Vec<(String, Vec<u8>)>> {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("");
    let is_json = ext == "json"
        || path
            .file_stem()
            .and_then(|s| Path::new(s).extension())
            .and_then(|e| e.to_str())
            == Some("json");

    if is_json {
        #[derive(serde::Deserialize)]
        struct SeqTable {
            sequences: Vec<String>,
            sequence_ids: Vec<String>,
        }
        let table: SeqTable =
            read_tagged_json(path, dada2_rs::sequence_table::SEQTAB_COMMANDS).with_path(path)?;
        if table.sequences.len() != table.sequence_ids.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "sequence_ids and sequences differ in length",
            ));
        }
        Ok(table
            .sequence_ids
            .into_iter()
            .zip(table.sequences)
            .map(|(id, seq)| (id, seq.into_bytes()))
            .collect())
    } else {
        read_fasta_records(path).with_path(path)
    }
}

fn rc_bytes(seq: &[u8]) -> Vec<u8> {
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

/// Why a query did or did not get a species, in the order the checks run.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum SpeciesOutcome {
    /// No reference contains the query.
    NoHit,
    /// More distinct species than `--allow-multiple` permits.
    Ambiguous,
    /// The matching references carry more than one genus name.
    RefGenusConflict,
    /// The input's genus is NA (below `--min-boot` in `assign-taxonomy`).
    ClassifierGenusNa,
    /// The input's genus differs from the references' genus.
    GenusMismatch,
    Assigned,
}

impl SpeciesOutcome {
    const COUNT: usize = 6;
}

/// R's `addSpecies` rule: a species stands only when the references agree on
/// one genus and it matches the input's genus under `matchGenera`.
fn species_outcome(hit: &SpeciesHit, assigned_gen: Option<&str>) -> SpeciesOutcome {
    if !hit.matched {
        return SpeciesOutcome::NoHit;
    }
    if hit.species.is_none() {
        return SpeciesOutcome::Ambiguous;
    }
    let Some(hit_gen) = hit.genus.as_deref() else {
        return SpeciesOutcome::RefGenusConflict;
    };
    match assigned_gen {
        None => SpeciesOutcome::ClassifierGenusNa,
        Some(g) if match_genera(g, hit_gen) => SpeciesOutcome::Assigned,
        Some(_) => SpeciesOutcome::GenusMismatch,
    }
}

/// Exact species matches the genus check removed, so a run shows what R's
/// rule discarded rather than reporting it as "no hit" (#391).
fn report_genus_drops(outcomes: &[usize; SpeciesOutcome::COUNT]) {
    let n = |o: SpeciesOutcome| outcomes[o as usize];
    let conflict = n(SpeciesOutcome::RefGenusConflict);
    let na = n(SpeciesOutcome::ClassifierGenusNa);
    let mismatch = n(SpeciesOutcome::GenusMismatch);
    let dropped = conflict + na + mismatch;
    if dropped > 0 {
        eprintln!(
            "[assign-species] warning: the genus check removed {dropped} exact species \
             match(es): {na} with no input genus, {mismatch} with a different input \
             genus, {conflict} whose references carry more than one genus name."
        );
    }
}

/// Port of R DADA2's `matchGenera()` (R/taxonomy.R) with `split.glyph = "/"`:
/// does the input's genus `gen_tax` match the references' genus `gen_binom`?
/// True when equal, when `gen_tax` starts with `gen_binom` followed by a space,
/// `_` or `/`, or when `gen_tax` ends with `/` + `gen_binom`.
fn match_genera(gen_tax: &str, gen_binom: &str) -> bool {
    if gen_tax.is_empty() || gen_binom.is_empty() {
        return false;
    }
    if gen_tax == gen_binom {
        return true;
    }
    if let Some(rest) = gen_tax.strip_prefix(gen_binom)
        && matches!(rest.as_bytes().first(), Some(b' ' | b'_' | b'/'))
    {
        return true;
    }
    gen_tax
        .strip_suffix(gen_binom)
        .is_some_and(|head| head.ends_with('/'))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    /// Every case checked against R 1.40.0 `dada2:::matchGenera` (#391).
    fn match_genera_rules() {
        let r_truth = [
            ("Lactobacillus", "Lactobacillus", true),
            ("Escherichia/Shigella", "Escherichia", true),
            ("Escherichia/Shigella", "Shigella", true),
            ("Clostridium_sensu_stricto_1", "Clostridium", true),
            ("Candidatus Saccharimonas", "Candidatus", true),
            // The split name belongs on the input side, not the reference side.
            ("Escherichia", "Escherichia/Shigella", false),
            ("Shigella", "Escherichia/Shigella", false),
            ("Escherichia-Shigella", "Escherichia/Shigella", false),
            (
                "Allorhizobium-Neorhizobium-Pararhizobium-Rhizobium",
                "Rhizobium",
                false,
            ),
            ("Salmonella", "Escherichia/Shigella", false),
            ("Lactobacillus", "Streptococcus", false),
            ("Lacto", "Lactobacillus", false),
            ("Lactobacillus", "Lacto", false),
            ("", "Lactobacillus", false),
        ];
        for (tax, binom, want) in r_truth {
            assert_eq!(
                match_genera(tax, binom),
                want,
                "matchGenera({tax:?}, {binom:?})"
            );
        }
    }

    #[test]
    fn species_outcome_order() {
        let hit = |genus: Option<&str>, species: Option<&str>, matched| SpeciesHit {
            genus: genus.map(String::from),
            species: species.map(String::from),
            matched,
        };
        use SpeciesOutcome::*;
        assert_eq!(species_outcome(&hit(None, None, false), Some("A")), NoHit);
        assert_eq!(
            species_outcome(&hit(Some("A"), None, true), Some("A")),
            Ambiguous
        );
        assert_eq!(
            species_outcome(&hit(None, Some("x"), true), Some("A")),
            RefGenusConflict
        );
        assert_eq!(
            species_outcome(&hit(Some("A"), Some("x"), true), None),
            ClassifierGenusNa
        );
        assert_eq!(
            species_outcome(&hit(Some("B"), Some("x"), true), Some("A")),
            GenusMismatch
        );
        assert_eq!(
            species_outcome(&hit(Some("A"), Some("x"), true), Some("A")),
            Assigned
        );
    }
}
