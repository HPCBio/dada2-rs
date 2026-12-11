//! Build a sample-by-sequence feature table from `dada` or `merge-pairs` JSON output.
//!
//! Mirrors R's `makeSequenceTable`.  Each input file is either:
//!   - A single-sample `dada` JSON object (`{ "asvs": [...] }`), or
//!   - A multi-sample `merge-pairs` JSON array (`[{ "sample": "...", "merged": [...] }, ...]`).
//!
//! Output is a flat matrix:
//! ```json
//! { "samples": [...], "sequences": [...], "counts": [[...], ...] }
//! ```
//! Rows = samples, columns = sequences (ordered by decreasing total abundance by default).

use std::collections::{HashMap, HashSet};
use std::io;
use std::path::Path;

use md5::{Digest as _, Md5};
use serde::{Deserialize, Serialize};
pub use serde_json::Value;
use sha1::Sha1;

// ---------------------------------------------------------------------------
// Deserialisation helpers for the two supported input formats
// ---------------------------------------------------------------------------

#[derive(Deserialize)]
struct DadaAsv {
    sequence: String,
    abundance: u64,
}

#[derive(Deserialize)]
struct DadaOutput {
    dada2_rs_command: String,
    #[serde(default)]
    dada2_rs_version: String,
    #[serde(default)]
    params: Option<Value>,
    /// `dada-pseudo`'s round-1 result (#297).
    #[serde(default)]
    round1: Option<Value>,
    sample: Option<String>,
    asvs: Vec<DadaAsv>,
}

#[derive(Deserialize)]
struct MergeEntry {
    sequence: String,
    abundance: u64,
    accept: bool,
}

#[derive(Deserialize)]
struct SampleMergeResult {
    sample: String,
    merged: Vec<MergeEntry>,
    /// The dada runs behind each read; absent before #297.
    #[serde(default)]
    fwd_dada: Option<Provenance>,
    #[serde(default)]
    rev_dada: Option<Provenance>,
}

// ---------------------------------------------------------------------------
// Internal representation: one sample's sequence → count map
// ---------------------------------------------------------------------------

struct SampleCounts {
    name: String,
    provenance: Provenance,
    /// A `dada-pseudo` input's `round1`, kept on the sample's entry.
    round1: Option<Value>,
    /// In input order, so first-seen column order is defined by the input
    /// rather than by `HashMap` iteration (#240).
    counts: Vec<(String, u64)>,
}

/// Collapse `(sequence, count)` pairs into first-seen order, summing duplicates
/// as R's `getUniques` does. Two forward/reverse pairs can merge to the same
/// sequence; collecting into a map would keep only the last count (#240).
fn collapse_counts(pairs: impl IntoIterator<Item = (String, u64)>) -> Vec<(String, u64)> {
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut out: Vec<(String, u64)> = Vec::new();
    for (seq, n) in pairs {
        match index.get(&seq) {
            Some(&i) => out[i].1 += n,
            None => {
                index.insert(seq.clone(), out.len());
                out.push((seq, n));
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Input parsing
// ---------------------------------------------------------------------------

/// Parse one JSON file.  Returns one `SampleCounts` per sample found.
///
/// Dispatches on the `dada2_rs_command` tag:
/// * `"dada"` / `"dada-pooled"` / `"dada-pseudo"` → single-sample dada output (same schema)
/// * `"merge-pairs"` → multi-sample merge-pairs output (a `samples` array)
fn parse_file(path: &Path, sample_name: Option<&str>) -> io::Result<Vec<SampleCounts>> {
    let bytes = crate::misc::read_all_maybe_gz(path)?;
    let value: Value = serde_json::from_slice(&bytes)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    let cmd = value
        .get("dada2_rs_command")
        .and_then(|v| v.as_str())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{}: missing dada2_rs_command tag (expected 'dada', 'dada-pooled', 'dada-pseudo', or 'merge-pairs')",
                    path.display()
                ),
            )
        })?
        .to_owned();

    match cmd.as_str() {
        // "dada-pooled" and "dada-pseudo" emit the same per-sample DadaOutput
        // schema as "dada"; only the tag differs (it records pooling mode).
        "dada" | "dada-pooled" | "dada-pseudo" => {
            let out: DadaOutput = serde_json::from_value(value)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            let name = sample_name
                .map(str::to_owned)
                .or(out.sample)
                .unwrap_or_else(|| file_stem(path));
            let counts = collapse_counts(out.asvs.into_iter().map(|a| (a.sequence, a.abundance)));
            Ok(vec![SampleCounts {
                name,
                provenance: Provenance {
                    dada2_rs_command: out.dada2_rs_command,
                    dada2_rs_version: out.dada2_rs_version,
                    params: out.params,
                    fwd: None,
                    rev: None,
                },
                round1: out.round1,
                counts,
            }])
        }
        "merge-pairs" => {
            #[derive(Deserialize)]
            struct MergePairsFile {
                #[serde(default)]
                dada2_rs_version: String,
                #[serde(default)]
                params: Option<Value>,
                samples: Vec<SampleMergeResult>,
            }
            let out: MergePairsFile = serde_json::from_value(value)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            Ok(out
                .samples
                .into_iter()
                .map(|r| SampleCounts {
                    name: r.sample,
                    provenance: Provenance {
                        dada2_rs_command: cmd.clone(),
                        dada2_rs_version: out.dada2_rs_version.clone(),
                        params: out.params.clone(),
                        fwd: r.fwd_dada.map(Box::new),
                        rev: r.rev_dada.map(Box::new),
                    },
                    round1: None,
                    counts: collapse_counts(
                        r.merged
                            .into_iter()
                            .filter(|m| m.accept && !m.sequence.is_empty())
                            .map(|m| (m.sequence, m.abundance)),
                    ),
                })
                .collect())
        }
        other => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{}: dada2_rs_command={other:?}, expected 'dada', 'dada-pooled', 'dada-pseudo', or 'merge-pairs'",
                path.display()
            ),
        )),
    }
}

fn file_stem(path: &Path) -> String {
    path.file_stem()
        .and_then(|s| {
            // Strip a second extension if the stem itself ends in e.g. ".json"
            // so "sample1.dada.json" → "sample1.dada", which is fine.
            s.to_str()
        })
        .unwrap_or("unknown")
        .to_owned()
}

#[cfg(test)]
mod parse_tests {
    use super::parse_file;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;

    /// A gzipped `dada` output JSON (`*.json.gz`, e.g. from `dada --gzip` /
    /// `dada-pooled --gzip`) must be gunzipped before parsing — otherwise the
    /// gzip magic bytes hit serde as raw JSON and fail with "expected value,
    /// line 1 column 1". Regression for the make-sequence-table read path.
    #[test]
    fn parse_file_reads_gzipped_dada_output() {
        let dir = std::env::temp_dir().join(format!("dada2rs_seqtab_gz_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("F3D0.json.gz");
        let mut gz = GzEncoder::new(
            std::fs::File::create(&path).unwrap(),
            Compression::default(),
        );
        write!(
            gz,
            r#"{{"dada2_rs_command":"dada","sample":"F3D0",
                 "asvs":[{{"sequence":"ACGTACGT","abundance":7}}]}}"#
        )
        .unwrap();
        gz.finish().unwrap();

        let got = parse_file(&path, None).expect("gzipped dada output should parse");
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].name, "F3D0");
        assert_eq!(got[0].counts, vec![("ACGTACGT".to_owned(), 7)]);

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Two forward/reverse pairs can merge to one sequence. R's `getUniques`
    /// sums them; collecting into a map kept only the last count (#240).
    #[test]
    fn merged_duplicates_are_summed_in_first_seen_order() {
        let dir = std::env::temp_dir().join(format!("dada2rs_seqtab_dup_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("merged.json");
        std::fs::write(
            &path,
            r#"{"dada2_rs_command":"merge-pairs","samples":[{"sample":"s1","merged":[
                {"sequence":"CCCC","abundance":5,"accept":true},
                {"sequence":"AAAA","abundance":3,"accept":true},
                {"sequence":"CCCC","abundance":2,"accept":true},
                {"sequence":"GGGG","abundance":9,"accept":false}]}]}"#,
        )
        .unwrap();

        let got = parse_file(&path, None).unwrap();
        assert_eq!(
            got[0].counts,
            vec![("CCCC".to_owned(), 7), ("AAAA".to_owned(), 3)]
        );

        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[cfg(test)]
mod column_order_tests {
    use super::{HashAlgo, OrderBy, make_sequence_table};

    /// Fifty sequences with equal totals: column order is entirely the
    /// tie-break, which must be first-seen as in R's `makeSequenceTable`
    /// (`unique()` then a stable `order()`), not `HashMap` order (#240).
    #[test]
    fn tied_totals_keep_first_seen_order() {
        let dir = std::env::temp_dir().join(format!("dada2rs_seqtab_ties_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let seqs: Vec<String> = (0..50u32)
            .map(|i| {
                (0..8)
                    .map(|b| ['A', 'C', 'G', 'T'][((i >> (2 * b)) & 3) as usize])
                    .collect()
            })
            .collect();
        let asvs: Vec<String> = seqs
            .iter()
            .map(|s| format!(r#"{{"sequence":"{s}","abundance":4}}"#))
            .collect();
        let path = dir.join("s1.json");
        std::fs::write(
            &path,
            format!(
                r#"{{"dada2_rs_command":"dada","sample":"s1","asvs":[{}]}}"#,
                asvs.join(",")
            ),
        )
        .unwrap();

        for order in [OrderBy::Abundance, OrderBy::NSamples, OrderBy::None] {
            let t = make_sequence_table(&[path.as_path()], None, order, HashAlgo::Md5).unwrap();
            assert_eq!(t.sequences, seqs);
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Two runs that share a sample name must not become two rows with one
    /// name; that is `merge-sequence-tables`' job.
    #[test]
    fn repeated_sample_names_are_rejected() {
        let dir =
            std::env::temp_dir().join(format!("dada2rs_seqtab_dupname_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let run = |file: &str| {
            let path = dir.join(file);
            std::fs::write(
                &path,
                r#"{"dada2_rs_command":"merge-pairs","samples":[
                    {"sample":"s1","merged":[{"sequence":"ACGT","abundance":5,"accept":true}]},
                    {"sample":"s2","merged":[{"sequence":"ACGT","abundance":3,"accept":true}]}]}"#,
            )
            .unwrap();
            path
        };
        let (a, b) = (run("run1.json"), run("run2.json"));
        let err = make_sequence_table(
            &[a.as_path(), b.as_path()],
            None,
            OrderBy::None,
            HashAlgo::Md5,
        )
        .err()
        .expect("repeated sample names should be rejected");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert!(err.to_string().contains("s1, s2"), "{err}");
        assert!(err.to_string().contains("merge-sequence-tables"), "{err}");

        let _ = std::fs::remove_dir_all(&dir);
    }
}

// ---------------------------------------------------------------------------
// Column ordering
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub enum HashAlgo {
    Md5,
    Sha1,
}

impl HashAlgo {
    pub fn digest(self, seq: &str) -> String {
        match self {
            HashAlgo::Md5 => format!("{:x}", Md5::digest(seq.as_bytes())),
            HashAlgo::Sha1 => format!("{:x}", Sha1::digest(seq.as_bytes())),
        }
    }
}

/// A `u64` derived from the MD5 digest of a sequence, for seeding a
/// per-sequence RNG stream (issue #187).
///
/// Deliberately **not** routed through [`HashAlgo`]: `--hash` is a user-facing
/// output option, and letting it reach this would mean an output-formatting
/// flag changed taxonomic assignments. MD5 is pinned here because it is the
/// sequence identifier the rest of the ecosystem uses, so the RNG stream is
/// explainable from an ID a user can see.
pub fn md5_seed(seq: &[u8]) -> u64 {
    let digest = Md5::digest(seq);
    u64::from_le_bytes(digest[..8].try_into().expect("MD5 digest is 16 bytes"))
}

#[derive(Clone, Copy, Debug)]
pub enum OrderBy {
    Abundance,
    NSamples,
    None,
}

impl OrderBy {
    /// Parse a CLI `--order-by` value; anything unrecognised is `None`.
    pub fn from_cli(s: &str) -> Self {
        match s {
            "abundance" => OrderBy::Abundance,
            "nsamples" => OrderBy::NSamples,
            _ => OrderBy::None,
        }
    }
}

/// Reorder columns by decreasing total or prevalence. The sort is stable, so
/// ties keep their input order, as R's `order(..., decreasing = TRUE)` does.
pub fn order_columns(
    sequences: Vec<String>,
    counts: Vec<Vec<u64>>,
    order_by: OrderBy,
) -> (Vec<String>, Vec<Vec<u64>>) {
    let nseq = sequences.len();
    let key: Vec<u64> = match order_by {
        OrderBy::None => return (sequences, counts),
        OrderBy::Abundance => (0..nseq)
            .map(|j| counts.iter().map(|row| row[j]).sum())
            .collect(),
        OrderBy::NSamples => (0..nseq)
            .map(|j| counts.iter().filter(|row| row[j] > 0).count() as u64)
            .collect(),
    };
    let mut order: Vec<usize> = (0..nseq).collect();
    order.sort_by(|&a, &b| key[b].cmp(&key[a]));
    let mut slots: Vec<Option<String>> = sequences.into_iter().map(Some).collect();
    let sequences = order.iter().map(|&j| slots[j].take().unwrap()).collect();
    let counts = counts
        .into_iter()
        .map(|row| order.iter().map(|&j| row[j]).collect())
        .collect();
    (sequences, counts)
}

// ---------------------------------------------------------------------------
// Output type
// ---------------------------------------------------------------------------

/// Every `dada2_rs_command` whose output is a [`SequenceTable`]; readers of a
/// table accept any of them.
pub const SEQTAB_COMMANDS: &[&str] = &[
    "make-sequence-table",
    "remove-bimera-denovo",
    "merge-sequence-tables",
    "collapse-no-mismatch",
];

#[derive(Serialize, Deserialize)]
pub struct SequenceTable {
    pub samples: Vec<String>,
    pub sequences: Vec<String>,
    /// Hash-based unique identifier for each sequence (parallel to `sequences`).
    pub sequence_ids: Vec<String>,
    /// counts[i][j] = count for samples[i], sequences[j]
    pub counts: Vec<Vec<u64>>,
    /// Input tables each sample came from, parallel to `samples`; set by
    /// `merge-sequence-tables` and carried by every later table step (#311).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_sources: Option<Vec<Vec<String>>>,
    /// How the samples were produced, each distinct record once (#297).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub provenance: Option<Vec<Provenance>>,
    /// Each sample's references into `provenance`, parallel to `samples`:
    /// several when `merge-sequence-tables` summed it from more than one table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_provenance: Option<Vec<Vec<SampleProvenance>>>,
}

/// `params` fields that vary between the samples of one run. They are moved
/// out of the shared record onto the sample, so a run keeps one record.
const PER_SAMPLE_PARAMS: &[&str] = &["n_prior", "err_extended_nq"];

/// One sample's reference into `provenance`: the record, plus the
/// [`PER_SAMPLE_PARAMS`] taken out of it, under `fwd` / `rev` for paired reads.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SampleProvenance {
    pub record: usize,
    #[serde(flatten)]
    pub fields: serde_json::Map<String, Value>,
}

/// Move [`PER_SAMPLE_PARAMS`] out of `p` (and its `fwd` / `rev`) into the
/// same shape for the sample's entry.
fn lift_per_sample(p: &mut Provenance) -> serde_json::Map<String, Value> {
    let mut out = serde_json::Map::new();
    if let Some(Value::Object(params)) = &mut p.params {
        for &k in PER_SAMPLE_PARAMS {
            if let Some(v) = params.remove(k) {
                out.insert(k.to_owned(), v);
            }
        }
    }
    for (side, inner) in [("fwd", &mut p.fwd), ("rev", &mut p.rev)] {
        if let Some(inner) = inner {
            let m = lift_per_sample(inner);
            if !m.is_empty() {
                out.insert(side.to_owned(), Value::Object(m));
            }
        }
    }
    out
}

/// The run that produced one table sample: a dada output's tags and `params`,
/// or a `merge-pairs` record holding the dada runs behind each read (#297).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Provenance {
    pub dada2_rs_command: String,
    #[serde(default)]
    pub dada2_rs_version: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub params: Option<Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fwd: Option<Box<Provenance>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rev: Option<Box<Provenance>>,
}

/// Builds `provenance` and `sample_provenance`, storing each distinct record
/// once: a run's samples mostly share one.
#[derive(Default)]
pub struct ProvenanceIndex {
    records: Vec<Provenance>,
    seen: HashMap<String, usize>,
}

impl ProvenanceIndex {
    /// Index of `p`, adding it when new.
    pub fn intern(&mut self, p: &Provenance) -> usize {
        let key = serde_json::to_string(p).expect("provenance serializes");
        *self.seen.entry(key).or_insert_with(|| {
            self.records.push(p.clone());
            self.records.len() - 1
        })
    }

    pub fn into_records(self) -> Vec<Provenance> {
        self.records
    }
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Build a `SequenceTable` from one or more input JSON files.
///
/// `sample_names` is an optional per-file name override; it only applies to
/// single-sample dada files (merge-pairs files carry names internally).
/// If provided its length must equal `inputs.len()`.
pub fn make_sequence_table(
    inputs: &[&Path],
    sample_names: Option<&[String]>,
    order_by: OrderBy,
    hash_algo: HashAlgo,
) -> io::Result<SequenceTable> {
    let mut all_samples: Vec<SampleCounts> = Vec::new();

    for (i, path) in inputs.iter().enumerate() {
        let name_override = sample_names.and_then(|ns| ns.get(i)).map(String::as_str);
        let mut parsed = parse_file(path, name_override)?;
        all_samples.append(&mut parsed);
    }

    // R's makeSequenceTable allows repeated row names; downstream steps key
    // on the sample name, so two rows with one name would be ambiguous.
    let mut seen: HashSet<&str> = HashSet::new();
    let mut repeated: Vec<&str> = Vec::new();
    for s in &all_samples {
        if !seen.insert(&s.name) && !repeated.contains(&s.name.as_str()) {
            repeated.push(&s.name);
        }
    }
    if !repeated.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "sample name(s) repeated across inputs: {}; give unique --sample-names, \
                 or build one table per run and combine them with merge-sequence-tables",
                repeated.join(", ")
            ),
        ));
    }

    // Collect all unique sequences in first-seen order.
    let mut seq_index: HashMap<String, usize> = HashMap::new();
    let mut sequences: Vec<String> = Vec::new();
    for s in &all_samples {
        for (seq, _) in &s.counts {
            if !seq_index.contains_key(seq) {
                seq_index.insert(seq.clone(), sequences.len());
                sequences.push(seq.clone());
            }
        }
    }

    let nseq = sequences.len();
    let nsamp = all_samples.len();

    // Build the count matrix (samples × sequences).
    let mut counts: Vec<Vec<u64>> = vec![vec![0u64; nseq]; nsamp];
    for (i, s) in all_samples.iter().enumerate() {
        for (seq, cnt) in &s.counts {
            let j = seq_index[seq];
            counts[i][j] += cnt;
        }
    }

    let (sequences, counts) = order_columns(sequences, counts, order_by);

    let mut index = ProvenanceIndex::default();
    let sample_provenance = all_samples
        .iter_mut()
        .map(|s| {
            let mut fields = lift_per_sample(&mut s.provenance);
            if let Some(r) = s.round1.take() {
                fields.insert("round1".to_owned(), r);
            }
            vec![SampleProvenance {
                record: index.intern(&s.provenance),
                fields,
            }]
        })
        .collect();
    let samples: Vec<String> = all_samples.into_iter().map(|s| s.name).collect();
    let sequence_ids: Vec<String> = sequences.iter().map(|s| hash_algo.digest(s)).collect();

    Ok(SequenceTable {
        samples,
        sequences,
        sequence_ids,
        counts,
        sample_sources: None,
        provenance: Some(index.into_records()),
        sample_provenance: Some(sample_provenance),
    })
}
