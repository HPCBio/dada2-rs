//! Merge sequence tables from separately processed runs into one table.
//!
//! Mirrors R DADA2's `mergeSequenceTables` (`R/multiSample.R`, by Benjamin
//! Callahan): the union of all tables' sequences, matched by exact sequence,
//! with optional summing of repeated sample names and re-orientation of
//! reverse-complemented sequences (`tryRC`). Issue #311.

use std::collections::HashMap;
use std::io;

use crate::sequence_table::{
    HashAlgo, OrderBy, ProvenanceIndex, SampleProvenance, SequenceTable, order_columns,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Repeats {
    /// A sample name in more than one table is an error (R `repeats = "error"`).
    Error,
    /// Rows with the same sample name are summed (R `repeats = "sum"`).
    Sum,
}

pub struct MergeOpts {
    pub repeats: Repeats,
    pub try_rc: bool,
    pub order_by: OrderBy,
    pub hash: HashAlgo,
}

/// One input table and the label recorded as its provenance.
pub struct LabelledTable {
    pub label: String,
    pub table: SequenceTable,
}

/// What the merge did, for `--verbose` and warnings.
#[derive(Debug, Default)]
pub struct MergeReport {
    /// Sample names that were summed across tables (`Repeats::Sum`).
    pub summed_samples: Vec<String>,
    /// Sequences re-oriented to an earlier reverse complement (`try_rc`).
    pub n_reoriented: usize,
    /// Abundance-weighted modal ASV length of each input, by label.
    pub modal_lengths: Vec<(String, Option<usize>)>,
}

impl MergeReport {
    /// Inputs disagree on modal length: likely different trimming, under which
    /// exact-match merging splits one ASV into several columns.
    pub fn modal_lengths_differ(&self) -> bool {
        let mut lens = self.modal_lengths.iter().filter_map(|(_, l)| *l);
        match lens.next() {
            Some(first) => lens.any(|l| l != first),
            None => false,
        }
    }
}

/// Reverse complement with IUPAC codes, as Biostrings' `reverseComplement`
/// (used by R `rc()`).
pub fn reverse_complement(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| {
            (match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'T' | b'U' => b'A',
                b'G' => b'C',
                b'C' => b'G',
                b'R' => b'Y',
                b'Y' => b'R',
                b'K' => b'M',
                b'M' => b'K',
                b'B' => b'V',
                b'V' => b'B',
                b'D' => b'H',
                b'H' => b'D',
                other => other, // S, W, N and gaps are self-complementary
            }) as char
        })
        .collect()
}

/// Shape and identifier checks on one input, at the system boundary.
fn validate(t: &LabelledTable, hash: HashAlgo) -> io::Result<()> {
    let bad =
        |msg: String| io::Error::new(io::ErrorKind::InvalidData, format!("{}: {msg}", t.label));
    let tab = &t.table;
    if tab.counts.len() != tab.samples.len() {
        return Err(bad(format!(
            "{} count rows for {} samples",
            tab.counts.len(),
            tab.samples.len()
        )));
    }
    if tab.sequence_ids.len() != tab.sequences.len() {
        return Err(bad("sequence_ids and sequences lengths differ".into()));
    }
    if let Some(row) = tab.counts.iter().find(|r| r.len() != tab.sequences.len()) {
        return Err(bad(format!(
            "a count row has {} entries for {} sequences",
            row.len(),
            tab.sequences.len()
        )));
    }
    if let Some(src) = &tab.sample_sources
        && src.len() != tab.samples.len()
    {
        return Err(bad("sample_sources and samples lengths differ".into()));
    }
    match (&tab.provenance, &tab.sample_provenance) {
        (None, None) => {}
        (Some(recs), Some(idx)) => {
            if idx.len() != tab.samples.len() {
                return Err(bad("sample_provenance and samples lengths differ".into()));
            }
            if idx.iter().flatten().any(|e| e.record >= recs.len()) {
                return Err(bad("sample_provenance indexes past provenance".into()));
            }
        }
        _ => {
            return Err(bad(
                "provenance and sample_provenance must appear together".into()
            ));
        }
    }
    // Merged ids are re-derived, so an input hashed differently would silently
    // change every id the user already has (#311).
    if let Some((seq, id)) = tab
        .sequences
        .iter()
        .zip(&tab.sequence_ids)
        .find(|(s, id)| hash.digest(s) != **id)
    {
        let name = match hash {
            HashAlgo::Md5 => "md5",
            HashAlgo::Sha1 => "sha1",
        };
        return Err(bad(format!(
            "sequence id {id} is not the {name} of its sequence ({}...); pass the --hash the table was built with",
            &seq[..seq.len().min(20)]
        )));
    }
    Ok(())
}

/// Abundance-weighted modal sequence length (ties to the shorter length).
fn modal_length(tab: &SequenceTable) -> Option<usize> {
    let mut by_len: HashMap<usize, u64> = HashMap::new();
    for (j, s) in tab.sequences.iter().enumerate() {
        let total: u64 = tab.counts.iter().map(|r| r[j]).sum();
        *by_len.entry(s.len()).or_default() += total;
    }
    by_len
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))
        .map(|(len, _)| len)
}

/// Merge two or more tables (R `mergeSequenceTables`).
pub fn merge_sequence_tables(
    inputs: Vec<LabelledTable>,
    opts: &MergeOpts,
) -> io::Result<(SequenceTable, MergeReport)> {
    if inputs.len() < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "at least two sequence tables are required",
        ));
    }
    for t in &inputs {
        validate(t, opts.hash)?;
    }
    let mut report = MergeReport {
        modal_lengths: inputs
            .iter()
            .map(|t| (t.label.clone(), modal_length(&t.table)))
            .collect(),
        ..Default::default()
    };

    // Sample names in first-seen order; R reports each repeated name once.
    let mut sample_index: HashMap<&str, usize> = HashMap::new();
    let mut samples: Vec<String> = Vec::new();
    let mut repeated: Vec<String> = Vec::new();
    for t in &inputs {
        for name in &t.table.samples {
            if sample_index.contains_key(name.as_str()) {
                if !repeated.contains(name) {
                    repeated.push(name.clone());
                }
            } else {
                sample_index.insert(name, samples.len());
                samples.push(name.clone());
            }
        }
    }
    if !repeated.is_empty() && opts.repeats == Repeats::Error {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "duplicated sample names across tables: {} (use --repeats sum to add them)",
                repeated.join(", ")
            ),
        ));
    }

    // Sequences in first-seen order across tables, as R's `unique(c(...))`.
    let mut seq_index: HashMap<&str, usize> = HashMap::new();
    let mut seqs: Vec<&str> = Vec::new();
    for t in &inputs {
        for s in &t.table.sequences {
            if !seq_index.contains_key(s.as_str()) {
                seq_index.insert(s, seqs.len());
                seqs.push(s);
            }
        }
    }

    // `tryRC`: a sequence whose reverse complement came earlier maps onto it.
    // `target[k]` is the output column of first-seen sequence `k`.
    let mut target: Vec<usize> = (0..seqs.len()).collect();
    if opts.try_rc {
        for k in 1..seqs.len() {
            let rc = reverse_complement(seqs[k]);
            if let Some(&e) = seq_index.get(rc.as_str())
                && e < k
            {
                target[k] = e;
                report.n_reoriented += 1;
            }
        }
    }
    // Compact the surviving columns, keeping first-seen order.
    let mut out_col = vec![usize::MAX; seqs.len()];
    let mut sequences: Vec<String> = Vec::new();
    for k in 0..seqs.len() {
        if target[k] == k {
            out_col[k] = sequences.len();
            sequences.push(seqs[k].to_owned());
        }
    }

    let mut counts = vec![vec![0u64; sequences.len()]; samples.len()];
    let mut sources: Vec<Vec<String>> = vec![Vec::new(); samples.len()];
    let mut contributions = vec![0usize; samples.len()];
    let mut provenance = ProvenanceIndex::default();
    let mut sample_provenance: Vec<Vec<SampleProvenance>> = vec![Vec::new(); samples.len()];
    for t in &inputs {
        let cols: Vec<usize> = t
            .table
            .sequences
            .iter()
            .map(|s| out_col[target[seq_index[s.as_str()]]])
            .collect();
        for (r, name) in t.table.samples.iter().enumerate() {
            let i = sample_index[name.as_str()];
            contributions[i] += 1;
            for (&j, &c) in cols.iter().zip(&t.table.counts[r]) {
                counts[i][j] += c;
            }
            let from: &[String] = match &t.table.sample_sources {
                Some(src) => &src[r],
                None => std::slice::from_ref(&t.label),
            };
            for f in from {
                if !sources[i].contains(f) {
                    sources[i].push(f.clone());
                }
            }
            if let (Some(recs), Some(idx)) = (&t.table.provenance, &t.table.sample_provenance) {
                for e in &idx[r] {
                    let e = SampleProvenance {
                        record: provenance.intern(&recs[e.record]),
                        fields: e.fields.clone(),
                    };
                    if !sample_provenance[i].contains(&e) {
                        sample_provenance[i].push(e);
                    }
                }
            }
        }
    }
    // Tables from before #297 carry none; say nothing rather than claim empty.
    let any_provenance = inputs.iter().any(|t| t.table.provenance.is_some());
    report.summed_samples = samples
        .iter()
        .zip(&contributions)
        .filter(|&(_, &n)| n > 1)
        .map(|(s, _)| s.clone())
        .collect();

    let (sequences, counts) = order_columns(sequences, counts, opts.order_by);
    let sequence_ids = sequences.iter().map(|s| opts.hash.digest(s)).collect();
    Ok((
        SequenceTable {
            samples,
            sequences,
            sequence_ids,
            counts,
            sample_sources: Some(sources),
            provenance: any_provenance.then(|| provenance.into_records()),
            sample_provenance: any_provenance.then_some(sample_provenance),
        },
        report,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(samples: &[&str], seqs: &[&str], counts: &[&[u64]]) -> SequenceTable {
        SequenceTable {
            samples: samples.iter().map(|s| s.to_string()).collect(),
            sequences: seqs.iter().map(|s| s.to_string()).collect(),
            sequence_ids: seqs.iter().map(|s| HashAlgo::Md5.digest(s)).collect(),
            counts: counts.iter().map(|r| r.to_vec()).collect(),
            sample_sources: None,
            provenance: None,
            sample_provenance: None,
        }
    }

    fn opts(repeats: Repeats, try_rc: bool, order_by: OrderBy) -> MergeOpts {
        MergeOpts {
            repeats,
            try_rc,
            order_by,
            hash: HashAlgo::Md5,
        }
    }

    fn lab(label: &str, table: SequenceTable) -> LabelledTable {
        LabelledTable {
            label: label.into(),
            table,
        }
    }

    #[test]
    fn repeated_samples_error_by_default_and_sum_on_request() {
        let mk = || {
            vec![
                lab("a", table(&["s1", "s2"], &["AAAC"], &[&[1], &[2]])),
                lab("b", table(&["s2"], &["AAAC", "GGGT"], &[&[5, 7]])),
            ]
        };
        let err = merge_sequence_tables(mk(), &opts(Repeats::Error, false, OrderBy::None))
            .err()
            .unwrap();
        assert!(err.to_string().contains("s2"), "{err}");

        let (t, rep) =
            merge_sequence_tables(mk(), &opts(Repeats::Sum, false, OrderBy::None)).unwrap();
        assert_eq!(t.samples, ["s1", "s2"]);
        assert_eq!(t.counts, vec![vec![1, 0], vec![7, 7]]);
        assert_eq!(rep.summed_samples, ["s2"]);
        assert_eq!(
            t.sample_sources.unwrap(),
            vec![vec!["a".to_string()], vec!["a".into(), "b".into()]]
        );
    }

    #[test]
    fn try_rc_folds_onto_the_earlier_orientation() {
        // ACCG's reverse complement is CGGT; it appears second, so it folds.
        let inputs = vec![
            lab("a", table(&["s1"], &["ACCG"], &[&[3]])),
            lab("b", table(&["s2"], &["CGGT", "TTTA"], &[&[4, 1]])),
        ];
        let (t, rep) =
            merge_sequence_tables(inputs, &opts(Repeats::Error, true, OrderBy::None)).unwrap();
        assert_eq!(t.sequences, ["ACCG", "TTTA"]);
        assert_eq!(t.counts, vec![vec![3, 0], vec![4, 1]]);
        assert_eq!(rep.n_reoriented, 1);
        assert_eq!(t.sequence_ids[1], HashAlgo::Md5.digest("TTTA"));
    }

    #[test]
    fn mismatched_hash_is_rejected() {
        let mut a = table(&["s1"], &["ACGT"], &[&[1]]);
        a.sequence_ids = vec![HashAlgo::Sha1.digest("ACGT")];
        let inputs = vec![lab("a", a), lab("b", table(&["s2"], &["ACGT"], &[&[1]]))];
        let err = merge_sequence_tables(inputs, &opts(Repeats::Error, false, OrderBy::None))
            .err()
            .unwrap();
        assert!(err.to_string().contains("--hash"), "{err}");
    }

    #[test]
    fn rc_handles_iupac() {
        assert_eq!(reverse_complement("ACGTRYN"), "NRYACGT");
    }
}
