//! Dereplication: one sample (R `derepFastq`) and a pool of samples (R
//! `combineDereps2`, `R/multiSample.R`). Ported from DADA2 by Benjamin
//! Callahan.

use std::collections::HashMap;
use std::io::{self, BufReader};

use noodles::fastq;
use rayon::prelude::*;

/// Fingerprint of a sample's uniques in the order dada denoised them (#297):
/// MD5 over `SEQUENCE<TAB>count<NL>` per unique, the sequence uppercased. A dada
/// output records it so a derep paired with it later can be checked against
/// what was denoised, not only by count.
pub fn uniques_md5<'a>(uniques: impl IntoIterator<Item = (&'a str, u64)>) -> String {
    use md5::{Digest as _, Md5};
    let mut h = Md5::new();
    for (seq, n) in uniques {
        if seq.bytes().any(|b| b.is_ascii_lowercase()) {
            h.update(seq.to_ascii_uppercase());
        } else {
            h.update(seq);
        }
        h.update(format!("\t{n}\n"));
    }
    format!("{:x}", h.finalize())
}

/// Per-position Phred quality sums are stored as `u32` (deferred division,
/// issue #23: keep the integer sum and divide by abundance on demand).
///
/// **Capacity cap.** A sum overflows `u32` only when a *single* unique sequence
/// accumulates more than `u32::MAX / Q_max` reads. With the Phred ceiling (~93)
/// that is roughly **46 million reads of one byte-identical sequence** — far
/// beyond any realistic dataset (per-sample totals rarely exceed ~1M paired-end;
/// 46M reads of one *exact* sequence would imply ~1B+ reads pooled into highly
/// repetitive data). If this is ever hit, the fix is to widen the qual-sum
/// storage (`RawInput.quals` / `Derep.quals`) to `u64`. Until then we fail
/// loudly via [`checked_qual_sum`] rather than silently saturate.
pub const QUAL_SUM_MAX: u32 = u32::MAX;

/// Convert an accumulated per-position Phred sum (`f64`, but integer-valued) to
/// the stored `u32`, panicking with a clear, actionable message on overflow
/// instead of silently saturating — `f64 as u32` clamps to `u32::MAX`, which
/// would corrupt the recovered mean quality without any signal. See
/// [`QUAL_SUM_MAX`] for when this can happen (essentially never).
#[inline]
pub fn checked_qual_sum(sum: f64) -> u32 {
    assert!(
        sum <= QUAL_SUM_MAX as f64,
        "per-position Phred quality sum ({sum:.0}) overflows u32: a single unique \
         sequence has more than ~46M reads. dada2-rs stores quality as integer \
         sums per position (issue #23); to support data this deep, widen \
         RawInput.quals / Derep.quals to u64. Please open an issue reporting your \
         per-sample read counts."
    );
    // Negatives (malformed quals below the Phred offset) pass the cap check and,
    // as before, saturate to 0 here — that pathology is handled upstream, not by
    // this overflow guard.
    sum.round() as u32
}

/// Mirrors the R dada2 `derep` class.
///
/// - `uniques`: unique sequences sorted by read count descending, ties broken
///   by sequence (lexical, ascending). Matches R `derepFastq` ordering, where
///   `qtables2` builds uniques in lexical order and the final stable
///   `order(decreasing=TRUE)` leaves equal-count uniques in that lexical order.
/// - `quals`:   per-position *integer* Phred quality SUM over the reads in each
///              unique (deferred division, issue #23); `quals[i][j]` is the
///              summed score at position `j` for unique `i`. Consumers recover
///              the mean on demand as `sum / count` (the unique's abundance) —
///              the per-position count equals the unique's read count because
///              dereplication groups by exact full-sequence identity, so every
///              read covers every position. Storing the sum is bit-identical to
///              the old f64 mean while using 4 bytes/position instead of 8.
/// - `map`:     for each input read (in order), the index into `uniques` of the
///              unique sequence it maps to.
pub struct Derep {
    pub uniques: Vec<(Vec<u8>, u64)>,
    pub quals: Vec<Vec<u32>>,
    pub map: Vec<usize>,
}

/// Per-thread accumulator. Can be merged in order to preserve read ordering.
///
/// Each sequence is held once, as its map key, with an integer Phred sum per
/// position: 8 bytes a base. The `f64` sum and `u64` count it replaced took 16,
/// plus a second copy of the sequence; at ~4.4 kb with mostly singleton reads
/// that set dada's peak memory (#334). The count was redundant: every read of
/// an exact-match unique covers every position. `i64` sums of the per-read
/// `q - offset` values are exact, as the `f64` sums of integers were, so the
/// stored `u32` (via [`checked_qual_sum`]) is unchanged.
struct PartialDerep {
    seq_to_idx: HashMap<Vec<u8>, usize>,
    counts: Vec<u64>,
    qual_sums: Vec<Vec<i64>>,
    map: Vec<usize>,
}

impl PartialDerep {
    fn new() -> Self {
        Self {
            seq_to_idx: HashMap::new(),
            counts: Vec::new(),
            qual_sums: Vec::new(),
            map: Vec::new(),
        }
    }

    fn add_record(&mut self, seq: Vec<u8>, qual: &[u8], phred_offset: u8) {
        let idx = match self.seq_to_idx.get(&seq) {
            Some(&i) => i,
            None => {
                let i = self.counts.len();
                self.seq_to_idx.insert(seq, i);
                self.counts.push(0);
                self.qual_sums.push(Vec::new());
                i
            }
        };

        self.counts[idx] += 1;
        self.map.push(idx);

        let sums = &mut self.qual_sums[idx];
        if qual.len() > sums.len() {
            sums.resize(qual.len(), 0);
        }
        for (s, &q) in sums.iter_mut().zip(qual) {
            *s += q as i64 - phred_offset as i64;
        }
    }

    /// Merge `other` (which covers reads that come *after* `self`) into `self`.
    /// `other`'s local indices are remapped into `self`'s index space so that
    /// the combined `map` remains in correct read order. `other`'s sequences
    /// and sums are moved, not copied, so a merge never holds two copies of a
    /// new unique.
    ///
    /// New uniques are appended in `other`'s hash order rather than its index
    /// order. Only the final order is observable, and [`Self::into_derep`]
    /// sorts by a total order (count, then sequence), so this does not change
    /// the output.
    fn merge(mut self, other: PartialDerep) -> PartialDerep {
        if self.counts.is_empty() {
            return other;
        }
        let PartialDerep {
            seq_to_idx,
            counts,
            mut qual_sums,
            map,
        } = other;
        let mut remap = vec![0usize; counts.len()];

        for (seq, i) in seq_to_idx {
            let osums = std::mem::take(&mut qual_sums[i]);
            let idx = if let Some(&j) = self.seq_to_idx.get(&seq) {
                // Sequence already known — accumulate quality and count.
                let sums = &mut self.qual_sums[j];
                if osums.len() > sums.len() {
                    sums.resize(osums.len(), 0);
                }
                for (s, o) in sums.iter_mut().zip(&osums) {
                    *s += o;
                }
                self.counts[j] += counts[i];
                j
            } else {
                let j = self.counts.len();
                self.seq_to_idx.insert(seq, j);
                self.counts.push(counts[i]);
                self.qual_sums.push(osums);
                j
            };
            remap[i] = idx;
        }

        self.map
            .extend(map.into_iter().map(|local_idx| remap[local_idx]));
        self
    }

    fn into_derep(self) -> Derep {
        let PartialDerep {
            seq_to_idx,
            counts,
            qual_sums,
            map,
        } = self;
        let n = counts.len();
        let mut seqs: Vec<Vec<u8>> = vec![Vec::new(); n];
        for (seq, i) in seq_to_idx {
            seqs[i] = seq;
        }

        // Sort uniques by abundance descending, ties broken by sequence
        // (lexical, ascending) to match R `derepFastq`: its `qtables2` builds
        // uniques in lexical order, then a stable `order(decreasing=TRUE)`
        // leaves equal-count uniques in that lexical order. The downstream
        // DADA2 algorithm assumes this ordering when traversing raws — the
        // most-abundant raw lands at index 0 so the cluster-0 center is both
        // the most abundant and the lowest-indexed eligible raw. Issue #4
        // traced part of the over-budding to our previous first-seen ordering
        // disagreeing with R; the lexical tie-break closes the remaining gap
        // for equal-abundance uniques. (Total order on distinct sequences, so
        // sort stability is irrelevant.)
        let order = abundance_order(&counts, &seqs);

        // Apply the permutation, converting each unique's sums to the stored
        // `u32` (deferred division, issue #23: consumers divide by the count)
        // as it moves, so the `i64` and `u32` tables are never both whole.
        let mut slots: Vec<Option<(Vec<u8>, Vec<i64>)>> =
            seqs.into_iter().zip(qual_sums).map(Some).collect();
        let mut uniques: Vec<(Vec<u8>, u64)> = Vec::with_capacity(n);
        let mut quals: Vec<Vec<u32>> = Vec::with_capacity(n);
        let mut old_to_new: Vec<usize> = vec![0; n];
        for (new_idx, &old_idx) in order.iter().enumerate() {
            old_to_new[old_idx] = new_idx;
            let (seq, sums) = slots[old_idx].take().unwrap();
            quals.push(
                sums.into_iter()
                    .map(|s| checked_qual_sum(s as f64))
                    .collect(),
            );
            uniques.push((seq, counts[old_idx]));
        }
        let map: Vec<usize> = map.into_iter().map(|i| old_to_new[i]).collect();

        Derep {
            uniques,
            quals,
            map,
        }
    }
}

/// Unique indices in [`Derep`] order: count descending, ties by sequence.
fn abundance_order<S: AsRef<[u8]>>(counts: &[u64], seqs: &[S]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..counts.len()).collect();
    order.sort_by(|&a, &b| {
        counts[b]
            .cmp(&counts[a])
            .then_with(|| seqs[a].as_ref().cmp(seqs[b].as_ref()))
    });
    order
}

/// What `merge-pairs` needs from a re-dereplication: each read's unique index,
/// in [`Derep`] order, and the number of uniques.
pub struct DerepMap {
    pub map: Vec<usize>,
    pub n_uniques: usize,
}

/// Single-threaded, map-only [`dereplicate`]: the same `map` and unique count,
/// without quality sums or a second copy of each sequence. `merge-pairs`
/// already runs samples in parallel; the parallel fold and the quality sums
/// set its peak memory (#380).
pub fn dereplicate_map<R: io::Read>(reader: R, verbose: bool) -> io::Result<DerepMap> {
    let mut fastq_reader = fastq::io::Reader::new(BufReader::new(reader));
    let mut seq_to_idx: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut counts: Vec<u64> = Vec::new();
    let mut map: Vec<usize> = Vec::new();
    let mut record = fastq::Record::default();
    while fastq_reader.read_record(&mut record)? > 0 {
        let seq = record.sequence();
        let idx = match seq_to_idx.get(seq) {
            Some(&i) => i,
            None => {
                let i = counts.len();
                seq_to_idx.insert(seq.to_vec(), i);
                counts.push(0);
                i
            }
        };
        counts[idx] += 1;
        map.push(idx);
    }
    let n = counts.len();
    let mut seqs: Vec<Vec<u8>> = vec![Vec::new(); n];
    for (seq, i) in seq_to_idx {
        seqs[i] = seq;
    }
    let mut old_to_new = vec![0usize; n];
    for (new_idx, &old_idx) in abundance_order(&counts, &seqs).iter().enumerate() {
        old_to_new[old_idx] = new_idx;
    }
    for m in &mut map {
        *m = old_to_new[*m];
    }
    if verbose {
        eprintln!(
            "[derep] {} raw sequences -> {} unique sequences",
            map.len(),
            n
        );
    }
    Ok(DerepMap { map, n_uniques: n })
}

/// Records assigned to each thread per chunk — total chunk size scales with thread count.
const RECORDS_PER_THREAD: usize = 10_000;

/// Bases per chunk, whatever the thread count. A chunk's reads and its
/// per-split accumulators are resident together, and each split of the
/// parallel fold holds its own copy of every multi-copy unique it sees, so an
/// uncapped chunk grows with both read length and threads: at 32 threads a
/// ~4.4 kb sample was one 320k-read chunk (#334). Short reads never reach the
/// cap (10k x 32 threads x 250 bp = 80M bases).
const CHUNK_BASES_MAX: usize = 1 << 27;

pub fn dereplicate<R: io::Read>(
    reader: R,
    phred_offset: u8,
    pool: &rayon::ThreadPool,
    verbose: bool,
) -> io::Result<Derep> {
    dereplicate_chunked(
        reader,
        phred_offset,
        pool,
        verbose,
        RECORDS_PER_THREAD * pool.current_num_threads(),
        CHUNK_BASES_MAX,
    )
}

/// [`dereplicate`] with the chunk limits passed in, so tests can force many
/// chunk boundaries. Chunking never changes the output: chunks are merged in
/// read order.
fn dereplicate_chunked<R: io::Read>(
    reader: R,
    phred_offset: u8,
    pool: &rayon::ThreadPool,
    verbose: bool,
    chunk_records: usize,
    chunk_bases: usize,
) -> io::Result<Derep> {
    let buf = BufReader::new(reader);
    let mut fastq_reader = fastq::io::Reader::new(buf);
    let mut overall = PartialDerep::new();
    let mut eof = false;

    while !eof {
        // Read a chunk sequentially — the reader is a stream and cannot be shared.
        let mut chunk: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(chunk_records.min(1 << 16));
        let mut bases = 0usize;
        let mut record = fastq::Record::default();

        while chunk.len() < chunk_records && bases < chunk_bases {
            if fastq_reader.read_record(&mut record)? == 0 {
                eof = true;
                break;
            }
            bases += record.sequence().len();
            chunk.push((record.sequence().to_vec(), record.quality_scores().to_vec()));
        }
        if chunk.is_empty() {
            break;
        }

        // Dereplicate the chunk in parallel, then merge order-preserving into
        // overall. The reads are moved into the fold, not cloned.
        let partial = pool.install(|| {
            chunk
                .into_par_iter()
                .fold(PartialDerep::new, |mut acc, (seq, qual)| {
                    acc.add_record(seq, &qual, phred_offset);
                    acc
                })
                .reduce(PartialDerep::new, PartialDerep::merge)
        });

        overall = overall.merge(partial);
    }

    let derep = overall.into_derep();
    if verbose {
        eprintln!(
            "[derep] {} raw sequences -> {} unique sequences",
            derep.map.len(),
            derep.uniques.len()
        );
    }
    Ok(derep)
}

/// How [`DerepPool::finish`] breaks abundance ties (#260), selected by
/// `dada-pooled --pool-tiebreak` and recorded in its output.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum, serde::Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum PoolTiebreak {
    /// First appearance across inputs, in the order given, as R's `combineDereps2`
    #[default]
    FirstSeen,
    /// By sequence, independent of input order (the default before #260)
    Lexical,
}

impl PoolTiebreak {
    /// The value as written on the command line.
    pub fn label(self) -> &'static str {
        match self {
            Self::FirstSeen => "first-seen",
            Self::Lexical => "lexical",
        }
    }
}

/// Folds per-sample dereplications into one pooled unique table for
/// `dada-pooled` (R `combineDereps2`). Samples are added one at a time and can
/// be dropped after [`DerepPool::add`], so only the accumulator and the sample
/// being added are resident (#41).
#[derive(Default)]
pub struct DerepPool {
    seq_to_merged: HashMap<Vec<u8>, usize>,
    /// Merged uniques in first-seen order until [`DerepPool::finish`].
    seqs: Vec<Vec<u8>>,
    /// Per-position Phred sums, added as integers: per-sample quals are already
    /// `u32` sums (#23), so `u32` halves the largest merge intermediate (#39).
    qual_sums: Vec<Vec<u32>>,
    abundance: Vec<u32>,
    local_to_merged: Vec<Vec<usize>>,
    sample_counts: Vec<Vec<u32>>,
}

/// The pooled unique table, most abundant first.
pub struct PooledDerep {
    /// Merged unique sequences.
    pub seqs: Vec<Vec<u8>>,
    /// Per-position Phred sums for each merged unique, across all samples.
    pub qual_sums: Vec<Vec<u32>>,
    /// Total reads of each merged unique, across all samples.
    pub abundance: Vec<u32>,
    /// Per sample, in the order added: each local unique's merged index.
    pub local_to_merged: Vec<Vec<usize>>,
    /// Per sample: each local unique's read count.
    pub sample_counts: Vec<Vec<u32>>,
}

impl DerepPool {
    pub fn new() -> Self {
        Self::default()
    }

    /// Fold one sample into the pool. Samples must be added in input order:
    /// `PooledDerep::local_to_merged` is indexed by it.
    pub fn add(&mut self, derep: &Derep) {
        let mut local_map: Vec<usize> = Vec::with_capacity(derep.uniques.len());
        let mut counts: Vec<u32> = Vec::with_capacity(derep.uniques.len());
        for ((seq, count), qual) in derep.uniques.iter().zip(derep.quals.iter()) {
            let count_u32 = *count as u32;
            let mu = match self.seq_to_merged.get(seq) {
                Some(&j) => {
                    self.abundance[j] += count_u32;
                    // `qual` is already this unique's per-position Phred
                    // sum; accumulate sums across samples.
                    for (p, &q) in qual.iter().enumerate() {
                        self.qual_sums[j][p] = self.qual_sums[j][p].checked_add(q).expect(
                            "merged per-position Phred sum overflows u32 \
                                     (pooled depth extreme); widen DerepPool::qual_sums to u64",
                        );
                    }
                    j
                }
                None => {
                    let j = self.seqs.len();
                    self.seq_to_merged.insert(seq.clone(), j);
                    self.seqs.push(seq.clone());
                    self.qual_sums.push(qual.clone());
                    self.abundance.push(count_u32);
                    j
                }
            };
            local_map.push(mu);
            counts.push(count_u32);
        }
        self.local_to_merged.push(local_map);
        self.sample_counts.push(counts);
    }

    /// Merged uniques so far.
    pub fn len(&self) -> usize {
        self.seqs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seqs.is_empty()
    }

    /// Reads pooled so far.
    pub fn total_reads(&self) -> u32 {
        self.abundance.iter().sum()
    }

    /// Order the pool by descending abundance and hand it over (#219).
    ///
    /// The DADA2 loop assumes the most abundant unique is at index 0: `b_bud`'s
    /// scan is `for r in 1..` ("r=0 is the center"), which holds only because
    /// cluster 0 starts with every raw in input order and `assign_center` picks
    /// the most abundant. Neither R nor we move the centre into place. A pool
    /// left in first-seen order made index 0 permanently unbuddable: a
    /// 66,937-read organism on the pinned 95-sample PacBio run, which R calls
    /// as its own ASV. Order also decides saturated births (pA = 0, 880 of
    /// 2,490 pooled MiSeq births), where the tie-break is reads, then position.
    ///
    /// Ties follow `tiebreak`. R's `combineDereps2` keeps first-seen order
    /// (its `order()` is stable), so [`PoolTiebreak::FirstSeen`] matches R and
    /// makes the result depend on input order, as R's does (#260).
    pub fn finish(self, tiebreak: PoolTiebreak) -> PooledDerep {
        let DerepPool {
            seq_to_merged,
            seqs,
            qual_sums,
            abundance,
            mut local_to_merged,
            sample_counts,
        } = self;
        drop(seq_to_merged);
        let mut perm: Vec<usize> = (0..seqs.len()).collect();
        // `sort_by` is stable, so `FirstSeen` keeps the pool's first-seen order
        // among equal abundances.
        perm.sort_by(|&a, &b| {
            let by_abundance = abundance[b].cmp(&abundance[a]);
            match tiebreak {
                PoolTiebreak::Lexical => by_abundance.then_with(|| seqs[a].cmp(&seqs[b])),
                PoolTiebreak::FirstSeen => by_abundance,
            }
        });
        let mut old_to_new = vec![0usize; perm.len()];
        for (new_idx, &old_idx) in perm.iter().enumerate() {
            old_to_new[old_idx] = new_idx;
        }
        let mut seq_slots: Vec<Option<Vec<u8>>> = seqs.into_iter().map(Some).collect();
        let mut qual_slots: Vec<Option<Vec<u32>>> = qual_sums.into_iter().map(Some).collect();
        let seqs = perm
            .iter()
            .map(|&i| seq_slots[i].take().expect("permutation is a bijection"))
            .collect();
        let qual_sums = perm
            .iter()
            .map(|&i| qual_slots[i].take().expect("permutation is a bijection"))
            .collect();
        let abundance = perm.iter().map(|&i| abundance[i]).collect();
        // Every per-sample map indexes the pool, so it has to follow the
        // permutation or the split-back attributes reads to the wrong sequence.
        for local in local_to_merged.iter_mut() {
            for mu in local.iter_mut() {
                *mu = old_to_new[*mu];
            }
        }
        PooledDerep {
            seqs,
            qual_sums,
            abundance,
            local_to_merged,
            sample_counts,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checked_qual_sum_passes_through_in_range() {
        assert_eq!(checked_qual_sum(0.0), 0);
        assert_eq!(checked_qual_sum(37.4), 37); // rounds like the f64-mean path did
        assert_eq!(checked_qual_sum(QUAL_SUM_MAX as f64), QUAL_SUM_MAX);
        // Negative (malformed quals below the Phred offset) saturates to 0 as before.
        assert_eq!(checked_qual_sum(-5.0), 0);
    }

    #[test]
    #[should_panic(expected = "overflows u32")]
    fn checked_qual_sum_panics_on_overflow() {
        // ~46M reads of one unique at Q40 would land here; we fail loudly rather
        // than silently saturate to u32::MAX.
        checked_qual_sum(QUAL_SUM_MAX as f64 + 1.0);
    }

    /// A sample whose uniques carry a constant per-position quality sum, so
    /// merged sums are easy to predict.
    fn sample(uniques: &[(&str, u64, u32)]) -> Derep {
        Derep {
            uniques: uniques
                .iter()
                .map(|&(s, c, _)| (s.as_bytes().to_vec(), c))
                .collect(),
            quals: uniques.iter().map(|&(s, _, q)| vec![q; s.len()]).collect(),
            map: Vec::new(),
        }
    }

    fn pool(samples: &[Derep]) -> PooledDerep {
        pool_with(samples, PoolTiebreak::FirstSeen)
    }

    fn pool_with(samples: &[Derep], tiebreak: PoolTiebreak) -> PooledDerep {
        let mut pool = DerepPool::new();
        for s in samples {
            pool.add(s);
        }
        pool.finish(tiebreak)
    }

    /// #219: a unique that first appears late but is most abundant overall
    /// must still land at index 0, where the DADA2 loop expects the centre.
    #[test]
    fn pooled_most_abundant_is_at_index_zero() {
        let p = pool(&[
            sample(&[("AAAA", 5, 10), ("CCCC", 1, 10)]),
            sample(&[("GGGG", 4, 10), ("CCCC", 9, 10)]),
        ]);
        assert_eq!(p.seqs[0], b"CCCC");
        assert_eq!(p.abundance, vec![10, 5, 4]);
        assert_eq!(p.qual_sums[0], vec![20; 4]);
    }

    /// Each sample's map still points at the sequence it named, after the
    /// reorder, and its counts are the sample's own, not the pooled total.
    #[test]
    fn pooled_sample_maps_follow_the_reorder() {
        let samples = [
            sample(&[("AAAA", 5, 10), ("CCCC", 1, 10)]),
            sample(&[("GGGG", 4, 10), ("CCCC", 9, 10), ("TTTT", 2, 10)]),
        ];
        let p = pool(&samples);
        for (s, derep) in samples.iter().enumerate() {
            for (lu, (seq, count)) in derep.uniques.iter().enumerate() {
                let mu = p.local_to_merged[s][lu];
                assert_eq!(&p.seqs[mu], seq);
                assert_eq!(p.sample_counts[s][lu] as u64, *count);
            }
        }
    }

    /// Abundances and quality sums do not depend on the order samples are added
    /// in, and neither does the order when no abundances tie. (Ties follow
    /// input order under `first-seen`; see the test below.)
    #[test]
    fn pooled_table_is_independent_of_fold_order() {
        let a = sample(&[("AAAA", 5, 10), ("CCCC", 1, 7)]);
        let b = sample(&[("GGGG", 4, 3), ("CCCC", 9, 11), ("TTTT", 2, 5)]);
        let ab = pool(&[a, b]);
        let a = sample(&[("AAAA", 5, 10), ("CCCC", 1, 7)]);
        let b = sample(&[("GGGG", 4, 3), ("CCCC", 9, 11), ("TTTT", 2, 5)]);
        let ba = pool(&[b, a]);
        assert_eq!(ab.seqs, ba.seqs);
        assert_eq!(ab.abundance, ba.abundance);
        assert_eq!(ab.qual_sums, ba.qual_sums);
    }

    /// The `lexical` arm: ties by sequence, whatever the input order. Default
    /// before #260.
    #[test]
    fn pooled_lexical_arm_breaks_ties_by_sequence() {
        let p = pool_with(
            &[
                sample(&[("TTTT", 3, 10), ("GGGG", 2, 10)]),
                sample(&[("AAAA", 3, 10), ("CCCC", 2, 10)]),
            ],
            PoolTiebreak::Lexical,
        );
        let order: Vec<&[u8]> = p.seqs.iter().map(|s| s.as_slice()).collect();
        assert_eq!(order, [&b"AAAA"[..], b"TTTT", b"CCCC", b"GGGG"]);
    }

    /// Unset means `first-seen` (#260): the default `pool()` keeps input order
    /// among ties.
    #[test]
    fn pooled_default_breaks_ties_in_first_seen_order() {
        let p = pool(&[
            sample(&[("TTTT", 3, 10), ("GGGG", 2, 10)]),
            sample(&[("AAAA", 3, 10), ("CCCC", 2, 10)]),
        ]);
        let order: Vec<&[u8]> = p.seqs.iter().map(|s| s.as_slice()).collect();
        assert_eq!(order, [&b"TTTT"[..], b"AAAA", b"GGGG", b"CCCC"]);
    }

    /// R's `combineDereps2` rule: ties keep first appearance across samples,
    /// in input order, so reversing the samples reverses the tied pair.
    #[test]
    fn pooled_first_seen_ties_follow_input_order() {
        let a = || sample(&[("TTTT", 3, 10), ("GGGG", 2, 10)]);
        let b = || sample(&[("AAAA", 3, 10), ("CCCC", 2, 10)]);
        let seqs = |p: PooledDerep| -> Vec<Vec<u8>> { p.seqs };
        let ab = seqs(pool_with(&[a(), b()], PoolTiebreak::FirstSeen));
        let ba = seqs(pool_with(&[b(), a()], PoolTiebreak::FirstSeen));
        let s = |v: &[&str]| -> Vec<Vec<u8>> { v.iter().map(|x| x.as_bytes().to_vec()).collect() };
        assert_eq!(ab, s(&["TTTT", "AAAA", "GGGG", "CCCC"]));
        assert_eq!(ba, s(&["AAAA", "TTTT", "CCCC", "GGGG"]));
    }

    /// The tie-break never overrides abundance: index 0 is the most abundant
    /// under either rule (#219).
    #[test]
    fn pooled_first_seen_keeps_most_abundant_first() {
        let p = pool_with(
            &[
                sample(&[("AAAA", 5, 10), ("CCCC", 1, 10)]),
                sample(&[("GGGG", 4, 10), ("CCCC", 9, 10)]),
            ],
            PoolTiebreak::FirstSeen,
        );
        assert_eq!(p.seqs[0], b"CCCC");
        assert_eq!(p.abundance, vec![10, 5, 4]);
    }

    #[test]
    fn pool_tiebreak_defaults_to_first_seen() {
        assert_eq!(PoolTiebreak::default(), PoolTiebreak::FirstSeen);
    }

    #[test]
    #[should_panic(expected = "overflows u32")]
    fn pooled_qual_sum_overflow_panics() {
        pool(&[sample(&[("AAAA", 1, u32::MAX)]), sample(&[("AAAA", 1, 1)])]);
    }

    /// `merge-pairs` relies on this: its map-only derep must reproduce the unique
    /// indices of the parallel one that `dada` ran (#380). 50k reads span two
    /// chunks at 4 threads; equal-count uniques exercise the tie-break.
    #[test]
    fn map_only_matches_parallel() {
        let mut fq = Vec::new();
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        for i in 0..50_000u32 {
            x = x
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            // ~2,000 distinct sequences, ~25 reads each.
            let k = (x >> 33) % 2_000;
            let len = 20 + (k % 16) as usize;
            let seq: Vec<u8> = (0..len)
                .map(|j| b"ACGT"[((k >> (j % 11)) & 3) as usize])
                .collect();
            let qual: Vec<u8> = (0..len).map(|j| b'!' + ((x >> j) % 41) as u8).collect();
            fq.extend_from_slice(format!("@r{i}\n").as_bytes());
            fq.extend_from_slice(&seq);
            fq.extend_from_slice(b"\n+\n");
            fq.extend_from_slice(&qual);
            fq.push(b'\n');
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let par = dereplicate(&fq[..], 33, &pool, false).unwrap();
        let ser = dereplicate_map(&fq[..], false).unwrap();
        assert!(par.uniques.len() > 1_000 && par.uniques.len() < 50_000);
        assert_eq!(par.uniques.len(), ser.n_uniques);
        assert_eq!(par.map, ser.map);
    }

    /// The pre-#334 accumulator and `dereplicate`, kept verbatim (renamed) as
    /// the reference the rewrite must reproduce byte for byte.
    mod old {
        use super::super::*;

        /// Per-thread accumulator.  Can be merged in order to preserve read ordering.
        struct OldPartial {
            seq_order: Vec<Vec<u8>>,
            seq_to_idx: HashMap<Vec<u8>, usize>,
            counts: Vec<u64>,
            qual_sums: Vec<Vec<f64>>,
            qual_cnts: Vec<Vec<u64>>,
            map: Vec<usize>,
        }

        impl OldPartial {
            fn new() -> Self {
                Self {
                    seq_order: Vec::new(),
                    seq_to_idx: HashMap::new(),
                    counts: Vec::new(),
                    qual_sums: Vec::new(),
                    qual_cnts: Vec::new(),
                    map: Vec::new(),
                }
            }

            fn add_record(&mut self, seq: Vec<u8>, qual: &[u8], phred_offset: u8) {
                let idx = match self.seq_to_idx.get(&seq) {
                    Some(&i) => i,
                    None => {
                        let i = self.seq_order.len();
                        self.seq_to_idx.insert(seq.clone(), i);
                        self.seq_order.push(seq.clone());
                        self.counts.push(0);
                        self.qual_sums.push(Vec::new());
                        self.qual_cnts.push(Vec::new());
                        i
                    }
                };

                self.counts[idx] += 1;
                self.map.push(idx);

                let sums = &mut self.qual_sums[idx];
                let cnts = &mut self.qual_cnts[idx];
                if qual.len() > sums.len() {
                    sums.resize(qual.len(), 0.0);
                    cnts.resize(qual.len(), 0);
                }
                for (j, &q) in qual.iter().enumerate() {
                    sums[j] += (q as i16 - phred_offset as i16) as f64;
                    cnts[j] += 1;
                }
            }

            /// Merge `other` (which covers reads that come *after* `self`) into `self`.
            /// `other`'s local indices are remapped into `self`'s index space so that
            /// the combined `map` remains in correct read order.
            fn merge(mut self, other: OldPartial) -> OldPartial {
                let mut remap = vec![0usize; other.seq_order.len()];

                for (i, seq) in other.seq_order.iter().enumerate() {
                    let idx = if let Some(&j) = self.seq_to_idx.get(seq) {
                        // Sequence already known — accumulate quality and count.
                        let sums = &mut self.qual_sums[j];
                        let cnts = &mut self.qual_cnts[j];
                        let osums = &other.qual_sums[i];
                        let ocnts = &other.qual_cnts[i];
                        if osums.len() > sums.len() {
                            sums.resize(osums.len(), 0.0);
                            cnts.resize(ocnts.len(), 0);
                        }
                        for k in 0..osums.len() {
                            sums[k] += osums[k];
                            cnts[k] += ocnts[k];
                        }
                        self.counts[j] += other.counts[i];
                        j
                    } else {
                        let j = self.seq_order.len();
                        self.seq_to_idx.insert(seq.clone(), j);
                        self.seq_order.push(seq.clone());
                        self.counts.push(other.counts[i]);
                        self.qual_sums.push(other.qual_sums[i].clone());
                        self.qual_cnts.push(other.qual_cnts[i].clone());
                        j
                    };
                    remap[i] = idx;
                }

                for &local_idx in &other.map {
                    self.map.push(remap[local_idx]);
                }

                self
            }

            fn into_derep(self) -> Derep {
                // Keep the integer per-position sum (deferred division, issue #23):
                // consumers divide by the unique's count on demand. `qual_cnts` is
                // redundant under exact-match dereplication (every read covers every
                // position), so it equals the unique's count and we don't store it.
                let quals: Vec<Vec<u32>> = self
                    .qual_sums
                    .iter()
                    .map(|sums| sums.iter().map(|&s| checked_qual_sum(s)).collect())
                    .collect();

                let n = self.seq_order.len();

                // Sort uniques by abundance descending, ties broken by sequence
                // (lexical, ascending) to match R `derepFastq`: its `qtables2` builds
                // uniques in lexical order, then a stable `order(decreasing=TRUE)`
                // leaves equal-count uniques in that lexical order. The downstream
                // DADA2 algorithm assumes this ordering when traversing raws — the
                // most-abundant raw lands at index 0 so the cluster-0 center is both
                // the most abundant and the lowest-indexed eligible raw. Issue #4
                // traced part of the over-budding to our previous first-seen ordering
                // disagreeing with R; the lexical tie-break closes the remaining gap
                // for equal-abundance uniques. (Total order on distinct sequences, so
                // sort stability is irrelevant.)
                let order = abundance_order(&self.counts, &self.seq_order);

                // Apply the permutation to uniques and quals; remap each `map`
                // entry from old → new index.
                let mut new_seq_order: Vec<Vec<u8>> = Vec::with_capacity(n);
                let mut new_counts: Vec<u64> = Vec::with_capacity(n);
                let mut new_quals: Vec<Vec<u32>> = Vec::with_capacity(n);
                let mut old_to_new: Vec<usize> = vec![0; n];
                let seq_order_owned = self.seq_order;
                let mut seq_iter: Vec<Option<Vec<u8>>> =
                    seq_order_owned.into_iter().map(Some).collect();
                let mut quals_iter: Vec<Option<Vec<u32>>> = quals.into_iter().map(Some).collect();
                for (new_idx, &old_idx) in order.iter().enumerate() {
                    old_to_new[old_idx] = new_idx;
                    new_seq_order.push(seq_iter[old_idx].take().unwrap());
                    new_counts.push(self.counts[old_idx]);
                    new_quals.push(quals_iter[old_idx].take().unwrap());
                }
                let map: Vec<usize> = self.map.into_iter().map(|i| old_to_new[i]).collect();

                let uniques = new_seq_order.into_iter().zip(new_counts).collect();

                Derep {
                    uniques,
                    quals: new_quals,
                    map,
                }
            }
        }

        /// Records assigned to each thread per chunk — total chunk size scales with thread count.
        const OLD_RECORDS_PER_THREAD: usize = 10_000;

        pub(super) fn dereplicate<R: io::Read>(
            reader: R,
            phred_offset: u8,
            pool: &rayon::ThreadPool,
            verbose: bool,
        ) -> io::Result<Derep> {
            let chunk_size = OLD_RECORDS_PER_THREAD * pool.current_num_threads();
            let buf = BufReader::new(reader);
            let mut fastq_reader = fastq::io::Reader::new(buf);
            let mut overall = OldPartial::new();

            loop {
                // Read a chunk sequentially — the reader is a stream and cannot be shared.
                let mut chunk: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(chunk_size);
                let mut record = fastq::Record::default();
                let mut error: Option<io::Error> = None;

                for _ in 0..chunk_size {
                    match fastq_reader.read_record(&mut record) {
                        Ok(0) => break,
                        Ok(_) => chunk
                            .push((record.sequence().to_vec(), record.quality_scores().to_vec())),
                        Err(e) => {
                            error = Some(e);
                            break;
                        }
                    }
                }

                if let Some(e) = error {
                    return Err(e);
                }
                if chunk.is_empty() {
                    break;
                }

                let done = chunk.len() < chunk_size;

                // Dereplicate the chunk in parallel, then merge order-preserving into overall.
                let partial = pool.install(|| {
                    chunk
                        .par_iter()
                        .fold(OldPartial::new, |mut acc, (seq, qual)| {
                            acc.add_record(seq.clone(), qual, phred_offset);
                            acc
                        })
                        .reduce(OldPartial::new, OldPartial::merge)
                });

                overall = overall.merge(partial);

                if done {
                    break;
                }
            }

            let derep = overall.into_derep();
            if verbose {
                eprintln!(
                    "[derep] {} raw sequences -> {} unique sequences",
                    derep.map.len(),
                    derep.uniques.len()
                );
            }
            Ok(derep)
        }
    }

    /// Random FASTQ: a pool of distinct sequences of varied length drawn with a
    /// skewed abundance (many singletons, some deep uniques), and qualities
    /// that include characters below `phred_offset` (negative scores).
    fn random_fastq(seed: u64, n_reads: usize, n_seqs: usize) -> Vec<u8> {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::SmallRng::seed_from_u64(seed);
        let pool: Vec<Vec<u8>> = (0..n_seqs)
            .map(|_| {
                let len = rng.gen_range(1..300);
                (0..len).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
            })
            .collect();
        let mut fq = Vec::new();
        for i in 0..n_reads {
            // Square of a uniform draw: low indices are drawn far more often.
            let u: f64 = rng.gen_range(0.0..1.0);
            let seq = &pool[((u * u) * n_seqs as f64) as usize];
            let qual: Vec<u8> = (0..seq.len()).map(|_| rng.gen_range(b'!'..=b'~')).collect();
            fq.extend_from_slice(format!("@r{i}\n").as_bytes());
            fq.extend_from_slice(seq);
            fq.extend_from_slice(b"\n+\n");
            fq.extend_from_slice(&qual);
            fq.push(b'\n');
        }
        fq
    }

    /// The #334 rewrite (integer sums, move-merges, one sequence copy, base
    /// cap on chunks) must give the old output exactly: uniques, counts,
    /// quality sums and map, across thread counts, chunk limits that force
    /// many boundaries, and offsets that put qualities below zero.
    #[test]
    fn rewrite_matches_pre_334_derep() {
        for (seed, n_reads, n_seqs) in [(1, 0, 1), (2, 1, 1), (3, 5_000, 4_000), (4, 30_000, 600)] {
            let fq = random_fastq(seed, n_reads, n_seqs);
            for offset in [33u8, 64] {
                for threads in [1, 2, 4, 7] {
                    let pool = rayon::ThreadPoolBuilder::new()
                        .num_threads(threads)
                        .build()
                        .unwrap();
                    let want = old::dereplicate(&fq[..], offset, &pool, false).unwrap();
                    let full = dereplicate(&fq[..], offset, &pool, false).unwrap();
                    let tiny =
                        dereplicate_chunked(&fq[..], offset, &pool, false, 97, 5_000).unwrap();
                    for got in [&full, &tiny] {
                        assert_eq!(
                            got.uniques, want.uniques,
                            "seed {seed} t{threads} o{offset}"
                        );
                        assert_eq!(got.quals, want.quals, "seed {seed} t{threads} o{offset}");
                        assert_eq!(got.map, want.map, "seed {seed} t{threads} o{offset}");
                    }
                }
            }
        }
    }
}
