//! Remove primer sequences from FASTQ reads, mirroring R's `removePrimers()`.
//!
//! Primers are matched using a sliding-window Hamming search with IUPAC
//! ambiguity support.  Orientation detection (orient=TRUE) reverse-complements
//! reads that match primers only in the RC direction before trimming.
//!
//! Orient-only mode (`anchors`) has no R counterpart: it orients reads whose
//! primers were already removed by voting over internal conserved sites (#411).

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use noodles::bgzf;
use noodles::fastq;
use rayon::prelude::*;

use crate::filter_trim::{FilterParams, filter_read};
use crate::misc::WithPath;
use crate::primer_match::{
    find_first_match, find_first_match_indels, find_last_match, find_last_match_indels,
    iupac_reverse_complement, reverse_complement,
};

const CHUNK_SIZE: usize = 4096;

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Per-read outcome from `process_read`, distinguishing the discard reason.
enum ReadOutcome {
    /// Primers (or a majority of anchors) found and read passed all filters.
    /// `discordant`: anchors hit both strands but one strand won the vote.
    Passed {
        seq: Vec<u8>,
        qual: Vec<u8>,
        reoriented: bool,
        discordant: bool,
    },
    /// Forward (or reverse) primer not found; read discarded.
    NoPrimer,
    /// Orient-only mode: no anchor matched either strand.
    Unanchored,
    /// Orient-only mode: equal anchor votes for each strand; read discarded.
    Tied,
    /// Primers found and trimmed, but read rejected by quality filter params.
    FilterFail,
}

/// An orientation anchor: a conserved internal site in its sense-strand form,
/// with the reverse complement precomputed for matching the antisense strand.
pub struct Anchor {
    sense: Vec<u8>,
    antisense: Vec<u8>,
}

impl Anchor {
    pub fn new(site: &[u8]) -> Self {
        Anchor {
            sense: site.to_ascii_uppercase(),
            antisense: iupac_reverse_complement(site),
        }
    }
}

pub struct RemovePrimersParams {
    /// Orient-only mode when non-empty: reads are oriented by anchor vote and
    /// not trimmed; the primer and trim fields are ignored.
    pub anchors: Vec<Anchor>,
    pub primer_fwd: Vec<u8>,
    pub primer_rev: Option<Vec<u8>>,
    pub max_mismatch: usize,
    pub allow_indels: bool,
    pub trim_fwd: bool,
    pub trim_rev: bool,
    pub orient: bool,
    pub filter_params: Option<FilterParams>,
}

#[derive(Debug, Clone, Copy)]
pub struct PrimerStats {
    pub reads_in: u64,
    pub reads_out: u64,
    pub reads_reoriented: u64,
    pub reads_filter_fail: u64,
    /// Orient-only mode: no anchor on either strand.
    pub reads_unanchored: u64,
    /// Orient-only mode: anchor votes tied between strands.
    pub reads_tied: u64,
    /// Orient-only mode: kept, but at least one anchor voted for the other strand.
    pub reads_discordant: u64,
}

// ---------------------------------------------------------------------------
// Per-read processing
// ---------------------------------------------------------------------------

/// Apply primer detection and trimming to one read.
///
/// Returns a [`ReadOutcome`] distinguishing primer failures from filter
/// failures, to allow separate accounting in the caller.
fn process_read(seq: &[u8], qual: &[u8], params: &RemovePrimersParams) -> ReadOutcome {
    if !params.anchors.is_empty() {
        return process_read_anchored(seq, qual, params);
    }
    let mm = params.max_mismatch;
    let find_fwd = |p: &[u8], r: &[u8]| {
        if params.allow_indels {
            find_first_match_indels(p, r, mm)
        } else {
            find_first_match(p, r, mm)
        }
    };
    let find_rev = |p: &[u8], r: &[u8]| {
        if params.allow_indels {
            find_last_match_indels(p, r, mm)
        } else {
            find_last_match(p, r, mm)
        }
    };

    let fwd_hit = find_fwd(&params.primer_fwd, seq);

    // Resolve working orientation: forward if fwd primer found, or RC if orient
    // is enabled and the fwd primer matches in the reverse complement.
    let (work_seq, work_qual, fwd_hit, reoriented) = match (fwd_hit, params.orient) {
        (Some(hit), _) => (seq.to_vec(), qual.to_vec(), hit, false),
        (None, true) => {
            let rc_seq = reverse_complement(seq);
            let rc_qual: Vec<u8> = qual.iter().copied().rev().collect();
            match find_fwd(&params.primer_fwd, &rc_seq) {
                Some(hit) => (rc_seq, rc_qual, hit, true),
                None => return ReadOutcome::NoPrimer,
            }
        }
        (None, false) => return ReadOutcome::NoPrimer,
    };

    // Reverse primer: require last match in the (possibly flipped) read.
    let rev_hit = params
        .primer_rev
        .as_ref()
        .map(|rev| find_rev(rev, &work_seq));

    if let Some(None) = rev_hit {
        return ReadOutcome::NoPrimer; // rev primer provided but not found
    }
    let rev_hit = rev_hit.flatten();

    // Trim boundaries (0-based, exclusive end).
    // Mirrors R: first = end(match.fwd) + 1 (1-based) → fwd_hit.1 (0-based)
    //            last  = start(match.rev) - 1 (1-based) → rev_hit.0 (0-based)
    let trim_start = if params.trim_fwd { fwd_hit.1 } else { 0 };
    let trim_end = match (params.trim_rev, rev_hit) {
        (true, Some((rev_start, _))) => rev_start,
        _ => work_seq.len(),
    };

    if trim_end <= trim_start {
        return ReadOutcome::NoPrimer;
    }

    finish_read(
        &work_seq[trim_start..trim_end],
        &work_qual[trim_start..trim_end],
        reoriented,
        false,
        params,
    )
}

/// Orient-only mode: each anchor votes for the strand it matches; the majority
/// strand wins and ties are dropped. An anchor matching both strands votes for
/// both, so it can never decide a read on its own.
fn process_read_anchored(seq: &[u8], qual: &[u8], params: &RemovePrimersParams) -> ReadOutcome {
    let mm = params.max_mismatch;
    // An anchor matches rc(read) iff its reverse complement matches the read,
    // so the read is never copied just to vote.
    let hit = |site: &[u8]| {
        if params.allow_indels {
            find_first_match_indels(site, seq, mm).is_some()
        } else {
            find_first_match(site, seq, mm).is_some()
        }
    };
    let (mut sense, mut antisense) = (0usize, 0usize);
    for a in &params.anchors {
        sense += hit(&a.sense) as usize;
        antisense += hit(&a.antisense) as usize;
    }
    if sense + antisense == 0 {
        return ReadOutcome::Unanchored;
    }
    let discordant = sense > 0 && antisense > 0;
    match sense.cmp(&antisense) {
        std::cmp::Ordering::Equal => ReadOutcome::Tied,
        std::cmp::Ordering::Greater => finish_read(seq, qual, false, discordant, params),
        std::cmp::Ordering::Less => {
            let rc_seq = reverse_complement(seq);
            let rc_qual: Vec<u8> = qual.iter().copied().rev().collect();
            finish_read(&rc_seq, &rc_qual, true, discordant, params)
        }
    }
}

/// Apply the optional quality filters to a trimmed, oriented read.
fn finish_read(
    seq: &[u8],
    qual: &[u8],
    reoriented: bool,
    discordant: bool,
    params: &RemovePrimersParams,
) -> ReadOutcome {
    let (seq, qual) = match &params.filter_params {
        Some(fp) => match filter_read(seq, qual, fp) {
            Some(pair) => pair,
            None => return ReadOutcome::FilterFail,
        },
        None => (seq.to_vec(), qual.to_vec()),
    };
    ReadOutcome::Passed {
        seq,
        qual,
        reoriented,
        discordant,
    }
}

// ---------------------------------------------------------------------------
// I/O helpers (mirrors filter_trim.rs)
// ---------------------------------------------------------------------------

fn is_gz(path: &Path) -> bool {
    path.extension().and_then(|e| e.to_str()) == Some("gz")
}

type FastqReader = fastq::io::Reader<Box<dyn BufRead>>;

fn open_reader(path: &Path) -> io::Result<FastqReader> {
    let file = File::open(path).with_path(path)?;
    let inner: Box<dyn BufRead> = if is_gz(path) {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    Ok(fastq::io::Reader::new(inner))
}

fn open_writer(path: &Path, compress: bool, threads: usize) -> io::Result<Box<dyn Write>> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    let file = File::create(path).with_path(path)?;
    if compress {
        if threads > 1 {
            let w = bgzf::multithreaded_writer::Builder::default()
                .set_worker_count(NonZeroUsize::new(threads).unwrap())
                .set_compression_level(crate::misc::bgzf_level())
                .build_from_writer(file);
            Ok(Box::new(w))
        } else {
            Ok(Box::new(GzEncoder::new(file, crate::misc::gzip_level())))
        }
    } else {
        Ok(Box::new(BufWriter::new(file)))
    }
}

fn write_record(
    out: &mut dyn Write,
    name: &[u8],
    desc: &[u8],
    seq: &[u8],
    qual: &[u8],
) -> io::Result<()> {
    out.write_all(b"@")?;
    out.write_all(name)?;
    if !desc.is_empty() {
        out.write_all(b" ")?;
        out.write_all(desc)?;
    }
    out.write_all(b"\n")?;
    out.write_all(seq)?;
    out.write_all(b"\n+\n")?;
    out.write_all(qual)?;
    out.write_all(b"\n")?;
    Ok(())
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// `unanchored_out` (orient-only mode) receives unanchored reads unchanged.
pub fn remove_primers(
    input: &Path,
    output: &Path,
    unanchored_out: Option<&Path>,
    params: &RemovePrimersParams,
    compress: bool,
    threads: usize,
    verbose: bool,
) -> io::Result<PrimerStats> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;

    let mut reader = open_reader(input)?;
    let mut writer = open_writer(output, compress, threads)?;
    let mut side_writer = unanchored_out
        .map(|p| open_writer(p, compress, threads))
        .transpose()?;

    let mut reads_in: u64 = 0;
    let mut reads_out: u64 = 0;
    let mut reads_reoriented: u64 = 0;
    let mut reads_filter_fail: u64 = 0;
    let mut reads_unanchored: u64 = 0;
    let mut reads_tied: u64 = 0;
    let mut reads_discordant: u64 = 0;
    let mut record = fastq::Record::default();

    type ReadRecord = (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>);
    // Batch of (name, description, seq, qual) owned buffers.
    let mut batch: Vec<ReadRecord> = Vec::with_capacity(CHUNK_SIZE);

    loop {
        // Fill one chunk from the reader (single-threaded I/O).
        batch.clear();
        loop {
            match reader.read_record(&mut record) {
                Ok(0) => break,
                Ok(_) => {
                    batch.push((
                        record.name().to_vec(),
                        record.description().to_vec(),
                        record.sequence().to_vec(),
                        record.quality_scores().to_vec(),
                    ));
                    if batch.len() == CHUNK_SIZE {
                        break;
                    }
                }
                Err(e) => return Err(e),
            }
        }
        if batch.is_empty() {
            break;
        }
        reads_in += batch.len() as u64;

        // Process all reads in the chunk in parallel using the local pool.
        let results: Vec<ReadOutcome> = pool.install(|| {
            batch
                .par_iter()
                .map(|(_, _, seq, qual)| process_read(seq, qual, params))
                .collect()
        });

        // Write passing reads in original order (single-threaded I/O).
        for ((name, desc, seq, qual), result) in batch.iter().zip(results.iter()) {
            match result {
                ReadOutcome::Passed {
                    seq: seq_out,
                    qual: qual_out,
                    reoriented,
                    discordant,
                } => {
                    write_record(&mut *writer, name, desc, seq_out, qual_out)?;
                    reads_out += 1;
                    reads_reoriented += *reoriented as u64;
                    reads_discordant += *discordant as u64;
                }
                ReadOutcome::FilterFail => reads_filter_fail += 1,
                ReadOutcome::NoPrimer => {}
                ReadOutcome::Unanchored => {
                    reads_unanchored += 1;
                    if let Some(w) = side_writer.as_mut() {
                        write_record(&mut **w, name, desc, seq, qual)?;
                    }
                }
                ReadOutcome::Tied => reads_tied += 1,
            }
        }
    }

    writer.flush()?;
    if let Some(mut w) = side_writer {
        w.flush()?;
        drop(w);
        if reads_unanchored == 0
            && let Some(p) = unanchored_out
        {
            let _ = std::fs::remove_file(p);
        }
    }

    let anchored = !params.anchors.is_empty();
    let reads_primer_fail =
        reads_in - reads_out - reads_filter_fail - reads_unanchored - reads_tied;
    if reads_out == 0 {
        drop(writer);
        let _ = std::fs::remove_file(output);
        if verbose {
            if reads_filter_fail > 0 && reads_primer_fail == 0 {
                eprintln!(
                    "[remove-primers] {} — primers found in all {} reads but all {} were rejected by quality filters; output not written",
                    input.display(),
                    reads_in,
                    reads_filter_fail,
                );
            } else if reads_filter_fail > 0 {
                eprintln!(
                    "[remove-primers] {} — no reads passed: {} had no primer, {} rejected by quality filters; output not written",
                    input.display(),
                    reads_primer_fail,
                    reads_filter_fail,
                );
            } else if anchored {
                eprintln!(
                    "[remove-primers] {} — no read could be oriented ({} unanchored, {} tied), output not written",
                    input.display(),
                    reads_unanchored,
                    reads_tied,
                );
            } else {
                eprintln!(
                    "[remove-primers] {} — no reads passed primer detection, output not written",
                    input.display()
                );
            }
        }
    } else if verbose && anchored {
        eprintln!(
            "[remove-primers] {} → {} reads in, {} out ({:.1}%), {} reoriented, {} unanchored, {} tied, {} discordant, {} filtered",
            input.display(),
            reads_in,
            reads_out,
            reads_out as f64 * 100.0 / reads_in as f64,
            reads_reoriented,
            reads_unanchored,
            reads_tied,
            reads_discordant,
            reads_filter_fail,
        );
    } else if verbose {
        let pct = reads_out as f64 * 100.0 / reads_in as f64;
        if reads_filter_fail > 0 {
            eprintln!(
                "[remove-primers] {} → {} reads in, {} out ({:.1}%), {} reoriented, {} filtered",
                input.display(),
                reads_in,
                reads_out,
                pct,
                reads_reoriented,
                reads_filter_fail,
            );
        } else {
            eprintln!(
                "[remove-primers] {} → {} reads in, {} out ({:.1}%), {} reoriented",
                input.display(),
                reads_in,
                reads_out,
                pct,
                reads_reoriented,
            );
        }
    }

    Ok(PrimerStats {
        reads_in,
        reads_out,
        reads_reoriented,
        reads_filter_fail,
        reads_unanchored,
        reads_tied,
        reads_discordant,
    })
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn process_read_basic_trim() {
        // fwd primer "AAA" at pos 0..3, rev primer "TTT" at pos 6..9
        // expected trimmed region: pos 3..6 = "CCC"
        let seq = b"AAACCCTTT";
        let qual = b"IIIIIIIII";
        let params = RemovePrimersParams {
            anchors: vec![],
            primer_fwd: b"AAA".to_vec(),
            primer_rev: Some(b"TTT".to_vec()),
            max_mismatch: 0,
            allow_indels: false,
            trim_fwd: true,
            trim_rev: true,
            orient: false,
            filter_params: None,
        };
        let result = process_read(seq, qual, &params);
        if let ReadOutcome::Passed {
            ref seq,
            ref qual,
            reoriented,
            ..
        } = result
        {
            assert_eq!(seq.as_slice(), b"CCC");
            assert_eq!(qual.as_slice(), b"III");
            assert!(!reoriented);
        } else {
            panic!("expected Passed, got {:?}", std::mem::discriminant(&result));
        }
    }

    #[test]
    fn process_read_orient_flip() {
        // fwd primer "AAA" only matches in RC of this read
        // read: RC("AAACCC") = "GGGTTT"
        let seq = b"GGGTTT";
        let qual = b"ABCDEF";
        let params = RemovePrimersParams {
            anchors: vec![],
            primer_fwd: b"AAA".to_vec(),
            primer_rev: None,
            max_mismatch: 0,
            allow_indels: false,
            trim_fwd: true,
            trim_rev: false,
            orient: true,
            filter_params: None,
        };
        let result = process_read(seq, qual, &params);
        // RC of GGGTTT = AAACCC; after trimming fwd primer (AAA), seq = CCC
        if let ReadOutcome::Passed {
            ref seq,
            reoriented,
            ..
        } = result
        {
            assert_eq!(seq.as_slice(), b"CCC");
            assert!(reoriented);
        } else {
            panic!("expected Passed");
        }
    }

    #[test]
    fn process_read_no_primer_discarded() {
        let seq = b"TTTGGGCCC";
        let qual = b"IIIIIIIII";
        let params = RemovePrimersParams {
            anchors: vec![],
            primer_fwd: b"AAA".to_vec(),
            primer_rev: None,
            max_mismatch: 0,
            allow_indels: false,
            trim_fwd: true,
            trim_rev: false,
            orient: false,
            filter_params: None,
        };
        assert!(matches!(
            process_read(seq, qual, &params),
            ReadOutcome::NoPrimer
        ));
    }

    // -------------------------------------------------------------------------
    // iupac_reverse_complement tests
    // -------------------------------------------------------------------------

    // -------------------------------------------------------------------------
    // Indel mode tests
    // -------------------------------------------------------------------------

    #[test]
    fn process_read_indel_mode_trims() {
        // fwd primer "ACGT" with 1-deletion tolerance; primer appears as "AGT" at start
        let seq = b"AGTCCCNNN";
        let qual = b"IIIIIIIII";
        let params = RemovePrimersParams {
            anchors: vec![],
            primer_fwd: b"ACGT".to_vec(),
            primer_rev: None,
            max_mismatch: 1,
            allow_indels: true,
            trim_fwd: true,
            trim_rev: false,
            orient: false,
            filter_params: None,
        };
        let result = process_read(seq, qual, &params);
        if let ReadOutcome::Passed {
            seq: ref trimmed_seq,
            ..
        } = result
        {
            assert!(
                !trimmed_seq.starts_with(b"AGT"),
                "primer region should be trimmed"
            );
        } else {
            panic!("read should pass with 1-deletion indel tolerance");
        }
    }

    // -------------------------------------------------------------------------
    // Orient-only (anchor) mode tests
    // -------------------------------------------------------------------------

    fn anchor_params(sites: &[&[u8]]) -> RemovePrimersParams {
        RemovePrimersParams {
            anchors: sites.iter().map(|s| Anchor::new(s)).collect(),
            primer_fwd: vec![],
            primer_rev: None,
            max_mismatch: 0,
            allow_indels: false,
            trim_fwd: true,
            trim_rev: true,
            orient: true,
            filter_params: None,
        }
    }

    // Sense read carrying anchors AAAAC (pos 2) and GGGTC (pos 11).
    const SENSE: &[u8] = b"TTAAAACTTTTGGGTCTT";

    fn passed(o: ReadOutcome) -> (Vec<u8>, Vec<u8>, bool, bool) {
        match o {
            ReadOutcome::Passed {
                seq,
                qual,
                reoriented,
                discordant,
            } => (seq, qual, reoriented, discordant),
            _ => panic!("expected Passed"),
        }
    }

    #[test]
    fn anchor_sense_read_kept_untrimmed() {
        let p = anchor_params(&[b"AAAAC", b"GGGTC"]);
        let qual = vec![b'I'; SENSE.len()];
        let (seq, _, reoriented, discordant) = passed(process_read(SENSE, &qual, &p));
        assert_eq!(seq, SENSE);
        assert!(!reoriented && !discordant);
    }

    #[test]
    fn anchor_antisense_read_flipped() {
        let p = anchor_params(&[b"AAAAC", b"GGGTC"]);
        let read = reverse_complement(SENSE);
        let qual: Vec<u8> = (0..read.len() as u8).map(|i| b'!' + i).collect();
        let (seq, q, reoriented, _) = passed(process_read(&read, &qual, &p));
        assert_eq!(seq, SENSE);
        assert!(reoriented);
        assert_eq!(q, qual.iter().rev().copied().collect::<Vec<_>>());
    }

    #[test]
    fn anchor_one_site_missing_still_orients() {
        // Second anchor absent from the read: the first alone decides.
        let p = anchor_params(&[b"AAAAC", b"CCCCG"]);
        let read = reverse_complement(SENSE);
        let qual = vec![b'I'; read.len()];
        let (seq, _, reoriented, discordant) = passed(process_read(&read, &qual, &p));
        assert_eq!(seq, SENSE);
        assert!(reoriented && !discordant);
    }

    #[test]
    fn anchor_unanchored_and_tied() {
        let p = anchor_params(&[b"CCCCG"]);
        let qual = vec![b'I'; SENSE.len()];
        assert!(matches!(
            process_read(SENSE, &qual, &p),
            ReadOutcome::Unanchored
        ));
        // AAAAC votes sense; rc(GACCC) = GGGTC votes antisense: 1-1 tie.
        let p = anchor_params(&[b"AAAAC", b"GACCC"]);
        assert!(matches!(process_read(SENSE, &qual, &p), ReadOutcome::Tied));
    }

    #[test]
    fn anchor_majority_wins_and_is_discordant() {
        // Two sense votes, one antisense vote.
        let p = anchor_params(&[b"AAAAC", b"GGGTC", b"GACCC"]);
        let qual = vec![b'I'; SENSE.len()];
        let (seq, _, reoriented, discordant) = passed(process_read(SENSE, &qual, &p));
        assert_eq!(seq, SENSE);
        assert!(!reoriented && discordant);
    }
}
