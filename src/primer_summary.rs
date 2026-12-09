//! `primer-summary`: which primers (or internal sites) occur in a run's reads,
//! on which strand, how far from the read end and with how many mismatches,
//! and which known primer pairs are present in which orientation (#230).
//!
//! A QC peek before primer removal; it changes no reads. No R counterpart.

use std::collections::{BTreeMap, HashMap};
use std::io::{self, Write};
use std::path::Path;

use noodles::fastq;
use rayon::prelude::*;
use serde::Serialize;

use crate::misc::WithPath;
use crate::primer_match::{Hit, Site, Strand, scan_sites};
use crate::remove_primers::{FastqReader, open_reader};

const CHUNK_SIZE: usize = 4096;
/// Distinct hit patterns reported; the rest are summed into `combinations_other`.
const TOP_COMBINATIONS: usize = 20;

// ---------------------------------------------------------------------------
// Panel
// ---------------------------------------------------------------------------

/// Named primers, and the known forward/reverse pairs among them.
pub struct Panel {
    pub primers: Vec<Site>,
    /// `(forward, reverse)` indices into `primers`.
    pub pairs: Vec<(usize, usize)>,
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

impl Panel {
    /// Build from `--primer NAME=SEQ`, `--pair FWD,REV` and an optional
    /// `--panel` TSV whose rows are `primer NAME SEQ` or `pair FWD REV`.
    pub fn build(primers: &[String], pairs: &[String], panel: Option<&Path>) -> io::Result<Panel> {
        let mut p = Panel {
            primers: Vec::new(),
            pairs: Vec::new(),
        };
        let mut pair_names: Vec<(String, String)> = Vec::new();
        if let Some(path) = panel {
            let text = std::fs::read_to_string(path).with_path(path)?;
            for (i, line) in text.lines().enumerate() {
                let line = line.trim();
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }
                let f: Vec<&str> = line.split_whitespace().collect();
                match f.as_slice() {
                    ["primer", name, seq] => p.add_primer(name, seq)?,
                    ["pair", fwd, rev] => pair_names.push((fwd.to_string(), rev.to_string())),
                    _ => {
                        return Err(invalid(format!(
                            "{}:{}: expected `primer NAME SEQ` or `pair FWD REV`, got `{line}`",
                            path.display(),
                            i + 1
                        )));
                    }
                }
            }
        }
        for arg in primers {
            let (name, seq) = arg
                .split_once('=')
                .ok_or_else(|| invalid(format!("--primer `{arg}`: expected NAME=SEQ")))?;
            p.add_primer(name, seq)?;
        }
        for arg in pairs {
            let (fwd, rev) = arg
                .split_once(',')
                .ok_or_else(|| invalid(format!("--pair `{arg}`: expected FWD,REV")))?;
            pair_names.push((fwd.to_string(), rev.to_string()));
        }
        if p.primers.is_empty() {
            return Err(invalid(
                "no primers: give --primer NAME=SEQ or a --panel file".into(),
            ));
        }
        for (fwd, rev) in pair_names {
            let pair = (p.index(&fwd)?, p.index(&rev)?);
            if !p.pairs.contains(&pair) {
                p.pairs.push(pair);
            }
        }
        Ok(p)
    }

    fn add_primer(&mut self, name: &str, seq: &str) -> io::Result<()> {
        const IUPAC: &str = "ACGTURYSWKMBDHVN";
        if name.is_empty() || seq.is_empty() {
            return Err(invalid(format!(
                "primer `{name}={seq}`: empty name or sequence"
            )));
        }
        if let Some(c) = seq
            .chars()
            .find(|c| !IUPAC.contains(c.to_ascii_uppercase()))
        {
            return Err(invalid(format!(
                "primer {name}: `{c}` is not an IUPAC base"
            )));
        }
        let site = Site::new(name, seq.as_bytes());
        match self.primers.iter().find(|s| s.name == name) {
            Some(old) if old.sequence() == site.sequence() => Ok(()),
            Some(_) => Err(invalid(format!(
                "primer {name} given twice with different sequences"
            ))),
            None => {
                self.primers.push(site);
                Ok(())
            }
        }
    }

    fn index(&self, name: &str) -> io::Result<usize> {
        self.primers
            .iter()
            .position(|s| s.name == name)
            .ok_or_else(|| invalid(format!("pair names unknown primer `{name}`")))
    }
}

// ---------------------------------------------------------------------------
// Output
// ---------------------------------------------------------------------------

#[derive(Serialize)]
pub struct PrimerOut {
    pub name: String,
    pub sequence: String,
}

/// One primer on one strand of one mate.
#[derive(Serialize)]
pub struct SiteOut {
    /// `read` for single-end input, `R1` / `R2` for paired.
    pub mate: &'static str,
    pub primer: String,
    /// `sense`: the primer as given; `antisense`: its reverse complement.
    pub strand: &'static str,
    pub reads: u64,
    pub fraction: f64,
    /// Bases from the read end the primer reads from -> reads.
    pub offsets: BTreeMap<usize, u64>,
    /// Mismatches (edits with `--allow-indels`) -> reads.
    pub mismatches: BTreeMap<usize, u64>,
}

#[derive(Serialize)]
pub struct CombinationOut {
    /// Hits as `NAME+` (sense) / `NAME-` (antisense); `R1[..] R2[..]` when paired.
    pub pattern: String,
    pub reads: u64,
    pub fraction: f64,
}

/// Orientation of reads (or pairs) relative to one primer pair. Forward
/// evidence: the forward primer as given, or the reverse primer's reverse
/// complement, in a single read; the forward primer in R1 or the reverse
/// primer in R2 for pairs. Reverse evidence is the mirror image. Only hits
/// within `max_offset` of their read end count: an internal site matching a
/// primer is not evidence that the primer amplified the read.
#[derive(Serialize, Default, Clone, Copy)]
pub struct OrientationOut {
    /// Forward evidence only.
    pub forward: u64,
    /// Reverse evidence only.
    pub reverse: u64,
    /// Evidence for both orientations.
    pub conflicting: u64,
    pub neither: u64,
    /// Both primers present, in forward orientation.
    pub complete_forward: u64,
    /// Both primers present, in reverse orientation.
    pub complete_reverse: u64,
}

#[derive(Serialize)]
pub struct PairOut {
    pub forward_primer: String,
    pub reverse_primer: String,
    #[serde(flatten)]
    pub orientation: OrientationOut,
}

#[derive(Serialize)]
pub struct PrimerSummary {
    /// Reads, or read pairs when paired.
    pub reads_scanned: u64,
    pub paired: bool,
    pub max_mismatch: usize,
    pub allow_indels: bool,
    /// Pair and orientation counts use hits this close to a read end; null = any.
    pub max_offset: Option<usize>,
    pub primers: Vec<PrimerOut>,
    pub sites: Vec<SiteOut>,
    pub combinations: Vec<CombinationOut>,
    pub combinations_other: u64,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub pairs: Vec<PairOut>,
    /// Across all pairs: any pair's forward evidence vs any pair's reverse.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub orientation: Option<OrientationOut>,
}

// ---------------------------------------------------------------------------
// Scan
// ---------------------------------------------------------------------------

#[derive(Default)]
struct SiteAcc {
    reads: u64,
    offsets: BTreeMap<usize, u64>,
    mismatches: BTreeMap<usize, u64>,
}

struct Acc {
    nsites: usize,
    /// `[mate][site][strand]`, flattened.
    sites: Vec<SiteAcc>,
    combos: HashMap<String, u64>,
    pairs: Vec<OrientationOut>,
    all: OrientationOut,
    max_offset: Option<usize>,
}

fn strand_idx(s: Strand) -> usize {
    match s {
        Strand::Sense => 0,
        Strand::Antisense => 1,
    }
}

fn pattern(hits: &[Hit], panel: &Panel) -> String {
    let mut hs: Vec<&Hit> = hits.iter().collect();
    hs.sort_by_key(|h| (h.site, h.strand));
    hs.iter()
        .map(|h| {
            let sign = if h.strand == Strand::Sense { '+' } else { '-' };
            format!("{}{sign}", panel.primers[h.site].name)
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn tally(o: &mut OrientationOut, fwd: bool, rev: bool, complete_fwd: bool, complete_rev: bool) {
    match (fwd, rev) {
        (true, false) => o.forward += 1,
        (false, true) => o.reverse += 1,
        (true, true) => o.conflicting += 1,
        (false, false) => o.neither += 1,
    }
    o.complete_forward += complete_fwd as u64;
    o.complete_reverse += complete_rev as u64;
}

impl Acc {
    fn new(panel: &Panel, mates: usize, max_offset: Option<usize>) -> Self {
        let nsites = panel.primers.len();
        Acc {
            nsites,
            sites: (0..mates * nsites * 2)
                .map(|_| SiteAcc::default())
                .collect(),
            combos: HashMap::new(),
            pairs: vec![OrientationOut::default(); panel.pairs.len()],
            all: OrientationOut::default(),
            max_offset,
        }
    }

    /// Whether `site` was found on `strand` close enough to a read end to
    /// count as a primer for pair and orientation evidence.
    fn has(&self, hits: &[Hit], site: usize, strand: Strand) -> bool {
        hits.iter().any(|h| {
            h.site == site && h.strand == strand && self.max_offset.is_none_or(|m| h.offset <= m)
        })
    }

    fn add_hits(&mut self, mate: usize, hits: &[Hit]) {
        for h in hits {
            let a = &mut self.sites[(mate * self.nsites + h.site) * 2 + strand_idx(h.strand)];
            a.reads += 1;
            *a.offsets.entry(h.offset).or_default() += 1;
            *a.mismatches.entry(h.mismatches).or_default() += 1;
        }
    }

    fn add_single(&mut self, panel: &Panel, hits: &[Hit]) {
        self.add_hits(0, hits);
        let key = match pattern(hits, panel) {
            p if p.is_empty() => "none".to_string(),
            p => p,
        };
        *self.combos.entry(key).or_default() += 1;
        let (mut any_f, mut any_r) = (false, false);
        let (mut any_cf, mut any_cr) = (false, false);
        for (k, &(f, r)) in panel.pairs.iter().enumerate() {
            let (fs, fa) = (
                self.has(hits, f, Strand::Sense),
                self.has(hits, f, Strand::Antisense),
            );
            let (rs, ra) = (
                self.has(hits, r, Strand::Sense),
                self.has(hits, r, Strand::Antisense),
            );
            let (fwd, rev) = (fs || ra, rs || fa);
            let (cf, cr) = (fs && ra, rs && fa);
            tally(&mut self.pairs[k], fwd, rev, cf, cr);
            (any_f, any_r, any_cf, any_cr) =
                (any_f || fwd, any_r || rev, any_cf || cf, any_cr || cr);
        }
        tally(&mut self.all, any_f, any_r, any_cf, any_cr);
    }

    fn add_paired(&mut self, panel: &Panel, h1: &[Hit], h2: &[Hit]) {
        self.add_hits(0, h1);
        self.add_hits(1, h2);
        let key = format!("R1[{}] R2[{}]", pattern(h1, panel), pattern(h2, panel));
        *self.combos.entry(key).or_default() += 1;
        let (mut any_f, mut any_r) = (false, false);
        let (mut any_cf, mut any_cr) = (false, false);
        for (k, &(f, r)) in panel.pairs.iter().enumerate() {
            let (f1, r1) = (
                self.has(h1, f, Strand::Sense),
                self.has(h1, r, Strand::Sense),
            );
            let (f2, r2) = (
                self.has(h2, f, Strand::Sense),
                self.has(h2, r, Strand::Sense),
            );
            let (fwd, rev) = (f1 || r2, r1 || f2);
            let (cf, cr) = (f1 && r2, r1 && f2);
            tally(&mut self.pairs[k], fwd, rev, cf, cr);
            (any_f, any_r, any_cf, any_cr) =
                (any_f || fwd, any_r || rev, any_cf || cf, any_cr || cr);
        }
        tally(&mut self.all, any_f, any_r, any_cf, any_cr);
    }
}

pub struct ScanParams {
    pub max_mismatch: usize,
    pub allow_indels: bool,
    /// Reads (or pairs) to scan from the start of the input; 0 scans all.
    pub max_reads: usize,
    /// See [`PrimerSummary::max_offset`].
    pub max_offset: Option<usize>,
    pub threads: usize,
}

/// Read up to `want` sequences into `buf`; returns how many were read.
fn fill(reader: &mut FastqReader, buf: &mut Vec<Vec<u8>>, want: usize) -> io::Result<usize> {
    buf.clear();
    let mut rec = fastq::Record::default();
    while buf.len() < want && reader.read_record(&mut rec)? > 0 {
        buf.push(rec.sequence().to_vec());
    }
    Ok(buf.len())
}

/// Scan `fwd` (and `rev`, paired by position) against `panel`.
pub fn primer_summary(
    fwd: &Path,
    rev: Option<&Path>,
    panel: &Panel,
    params: &ScanParams,
) -> io::Result<PrimerSummary> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(params.threads)
        .build()
        .map_err(io::Error::other)?;
    let scan =
        |s: &Vec<u8>| scan_sites(s, &panel.primers, params.max_mismatch, params.allow_indels);
    let limit = if params.max_reads == 0 {
        usize::MAX
    } else {
        params.max_reads
    };
    let mates = if rev.is_some() { 2 } else { 1 };
    let mut acc = Acc::new(panel, mates, params.max_offset);

    let mut r1 = open_reader(fwd)?;
    let mut r2 = rev.map(open_reader).transpose()?;
    let (mut b1, mut b2) = (Vec::new(), Vec::new());
    let mut n: usize = 0;
    while n < limit {
        let want = CHUNK_SIZE.min(limit - n);
        let got = fill(&mut r1, &mut b1, want)?;
        if let Some(r2) = r2.as_mut() {
            let got2 = fill(r2, &mut b2, want)?;
            if got2 != got {
                return Err(invalid(format!(
                    "{} and {} have different read counts",
                    fwd.display(),
                    rev.unwrap().display()
                )));
            }
        }
        if got == 0 {
            break;
        }
        n += got;
        let (h1, h2): (Vec<Vec<Hit>>, Vec<Vec<Hit>>) = pool.install(|| {
            (
                b1.par_iter().map(scan).collect(),
                b2.par_iter().map(scan).collect(),
            )
        });
        if r2.is_some() {
            for (a, b) in h1.iter().zip(&h2) {
                acc.add_paired(panel, a, b);
            }
        } else {
            for a in &h1 {
                acc.add_single(panel, a);
            }
        }
    }

    let total = n as u64;
    let frac = |k: u64| {
        if total == 0 {
            0.0
        } else {
            k as f64 / total as f64
        }
    };
    let mate_names: &[&'static str] = if mates == 2 { &["R1", "R2"] } else { &["read"] };
    let mut sites = Vec::new();
    for (m, mate) in mate_names.iter().enumerate() {
        for (i, p) in panel.primers.iter().enumerate() {
            for (s, strand) in ["sense", "antisense"].into_iter().enumerate() {
                let a = std::mem::take(&mut acc.sites[(m * acc.nsites + i) * 2 + s]);
                sites.push(SiteOut {
                    mate,
                    primer: p.name.clone(),
                    strand,
                    reads: a.reads,
                    fraction: frac(a.reads),
                    offsets: a.offsets,
                    mismatches: a.mismatches,
                });
            }
        }
    }
    let mut combos: Vec<(String, u64)> = acc.combos.into_iter().collect();
    combos.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let combinations_other = combos.iter().skip(TOP_COMBINATIONS).map(|c| c.1).sum();
    let combinations = combos
        .into_iter()
        .take(TOP_COMBINATIONS)
        .map(|(pattern, reads)| CombinationOut {
            pattern,
            reads,
            fraction: frac(reads),
        })
        .collect();
    let pairs = panel
        .pairs
        .iter()
        .zip(&acc.pairs)
        .map(|(&(f, r), o)| PairOut {
            forward_primer: panel.primers[f].name.clone(),
            reverse_primer: panel.primers[r].name.clone(),
            orientation: *o,
        })
        .collect();
    Ok(PrimerSummary {
        reads_scanned: total,
        paired: mates == 2,
        max_mismatch: params.max_mismatch,
        allow_indels: params.allow_indels,
        max_offset: params.max_offset,
        primers: panel
            .primers
            .iter()
            .map(|p| PrimerOut {
                name: p.name.clone(),
                sequence: String::from_utf8_lossy(p.sequence()).into_owned(),
            })
            .collect(),
        sites,
        combinations,
        combinations_other,
        pairs,
        orientation: (!panel.pairs.is_empty()).then_some(acc.all),
    })
}

/// The site table as TSV: one row per mate, primer and strand.
pub fn write_site_tsv(summary: &PrimerSummary, out: &mut dyn Write) -> io::Result<()> {
    writeln!(
        out,
        "mate\tprimer\tstrand\treads\tfraction\toffset_mode\toffset_mode_reads\toffset_min\toffset_max\tmismatches"
    )?;
    for s in &summary.sites {
        let mode = s
            .offsets
            .iter()
            .max_by_key(|&(o, k)| (*k, std::cmp::Reverse(*o)));
        let (mode, mode_reads) = mode.map_or((String::new(), 0), |(o, k)| (o.to_string(), *k));
        let min = s
            .offsets
            .keys()
            .next()
            .map_or(String::new(), |o| o.to_string());
        let max = s
            .offsets
            .keys()
            .next_back()
            .map_or(String::new(), |o| o.to_string());
        let mm = s
            .mismatches
            .iter()
            .map(|(m, k)| format!("{m}:{k}"))
            .collect::<Vec<_>>()
            .join(",");
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{:.4}\t{mode}\t{mode_reads}\t{min}\t{max}\t{mm}",
            s.mate, s.primer, s.strand, s.reads, s.fraction
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn panel(primers: &[&str], pairs: &[&str]) -> Panel {
        let p: Vec<String> = primers.iter().map(|s| s.to_string()).collect();
        let q: Vec<String> = pairs.iter().map(|s| s.to_string()).collect();
        Panel::build(&p, &q, None).unwrap()
    }

    #[test]
    fn panel_rejects_bad_input() {
        let err = |p: &[&str], q: &[&str]| {
            let p: Vec<String> = p.iter().map(|s| s.to_string()).collect();
            let q: Vec<String> = q.iter().map(|s| s.to_string()).collect();
            Panel::build(&p, &q, None).err().unwrap().to_string()
        };
        assert!(err(&[], &[]).contains("no primers"));
        assert!(err(&["F"], &[]).contains("NAME=SEQ"));
        assert!(err(&["F=ACGX"], &[]).contains("IUPAC"));
        assert!(err(&["F=ACGT", "F=ACGA"], &[]).contains("twice"));
        assert!(err(&["F=ACGT"], &["F,R"]).contains("unknown primer `R`"));
        // The same primer twice is fine.
        assert_eq!(panel(&["F=acgt", "F=ACGT"], &[]).primers.len(), 1);
    }

    #[test]
    fn single_end_orientation_and_combinations() {
        let p = panel(&["F=AACCGGTT", "R=TTGGCAAC"], &["F,R"]);
        let hit = |site, strand| Hit {
            site,
            strand,
            offset: 0,
            mismatches: 0,
        };
        let mut acc = Acc::new(&p, 1, None);
        // Complete forward read, reverse read, forward primer only, nothing.
        acc.add_single(&p, &[hit(0, Strand::Sense), hit(1, Strand::Antisense)]);
        acc.add_single(&p, &[hit(1, Strand::Sense), hit(0, Strand::Antisense)]);
        acc.add_single(&p, &[hit(0, Strand::Sense)]);
        acc.add_single(&p, &[]);
        let o = acc.pairs[0];
        assert_eq!(
            (o.forward, o.reverse, o.conflicting, o.neither),
            (2, 1, 0, 1)
        );
        assert_eq!((o.complete_forward, o.complete_reverse), (1, 1));
        assert_eq!(acc.combos["F+ R-"], 1);
        assert_eq!(acc.combos["F- R+"], 1);
        assert_eq!(acc.combos["none"], 1);
    }

    #[test]
    fn paired_orientation() {
        let p = panel(&["F=AACCGGTT", "R=TTGGCAAC"], &["F,R"]);
        let hit = |site| Hit {
            site,
            strand: Strand::Sense,
            offset: 0,
            mismatches: 0,
        };
        let mut acc = Acc::new(&p, 2, None);
        acc.add_paired(&p, &[hit(0)], &[hit(1)]); // directional
        acc.add_paired(&p, &[hit(1)], &[hit(0)]); // swapped
        acc.add_paired(&p, &[hit(0)], &[]); // R2 primer missed
        let o = acc.pairs[0];
        assert_eq!(
            (o.forward, o.reverse, o.complete_forward, o.complete_reverse),
            (2, 1, 1, 1)
        );
        assert_eq!(acc.combos["R1[F+] R2[R+]"], 1);
        assert_eq!(acc.combos["R1[F+] R2[]"], 1);
    }

    #[test]
    fn max_offset_excludes_internal_hits_from_pairs_only() {
        let p = panel(&["F=AACCGGTT", "R=TTGGCAAC"], &["F,R"]);
        let hit = |site, offset| Hit {
            site,
            strand: Strand::Sense,
            offset,
            mismatches: 0,
        };
        let mut acc = Acc::new(&p, 2, Some(10));
        acc.add_paired(&p, &[hit(0, 3)], &[hit(1, 0)]); // spacer: counts
        acc.add_paired(&p, &[hit(0, 150)], &[]); // internal: does not
        let o = acc.pairs[0];
        assert_eq!((o.forward, o.neither, o.complete_forward), (1, 1, 1));
        // Both hits stay in the per-site table and the patterns.
        assert_eq!(acc.sites[0].reads, 2);
        assert_eq!(acc.combos["R1[F+] R2[]"], 1);
    }
}
