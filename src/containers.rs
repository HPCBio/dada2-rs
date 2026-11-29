use crate::kmers::{KmerBound, KmerScreen};

/// Default initial cluster buffer size (mirrors C++ RAWBUF / CLUSTBUF).
/// Vec growth is automatic in Rust so this only affects the initial allocation.
const INIT_RAWS_CAPACITY: usize = 50;
const INIT_CLUSTERS_CAPACITY: usize = 50;

// ---------------------------------------------------------------------------
// Comparison
// ---------------------------------------------------------------------------

/// Brief summary of a comparison between a cluster center and a Raw.
/// Equivalent to the C++ `Comparison` struct.
#[derive(Debug, Clone, Default)]
pub struct Comparison {
    pub i: u32,
    pub index: u32,
    pub lambda: f64,
    pub hamming: u32,
}

// ---------------------------------------------------------------------------
// Sub
// ---------------------------------------------------------------------------

/// Compressed substitutions between two aligned sequences.
/// All positions are 0-indexed in the alignment.
/// Equivalent to the C++ `Sub` struct.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Sub {
    /// Length of the reference sequence.
    pub len0: u32,
    /// Map from each reference-sequence position to its column in the alignment.
    pub map: Vec<u16>,
    /// Reference-sequence positions of each substitution.
    pub pos: Vec<u16>,
    /// Reference nucleotide at each substitution (integer-encoded).
    pub nt0: Vec<u8>,
    /// Query nucleotide at each substitution (integer-encoded).
    pub nt1: Vec<u8>,
    /// Quality score at each substitution position in the reference.
    pub q0: Vec<u8>,
    /// Quality score at each substitution position in the query.
    pub q1: Vec<u8>,
}

impl Sub {
    pub fn nsubs(&self) -> usize {
        self.pos.len()
    }
}

// ---------------------------------------------------------------------------
// BirthType
// ---------------------------------------------------------------------------

/// How a cluster was created. Equivalent to the C++ `birth_type` char field.
#[derive(Debug, Clone, Default)]
pub enum BirthType {
    /// First cluster, created at initialization ("I").
    #[default]
    Initial,
    /// Born from an abundance p-value test ("A").
    Abundance,
    /// Born from a prior-sequence p-value test ("P").
    Prior,
    /// Born from a singleton p-value test ("S").
    #[allow(dead_code)]
    Singleton,
}

// ---------------------------------------------------------------------------
// Raw
// ---------------------------------------------------------------------------

/// A unique sequence variant with its quality and abundance data.
/// Equivalent to the C++ `Raw` struct.
///
/// `repr(C, align(64))` keeps the fields the compare map reads for every
/// screened pair (`seq`'s length, `kmer_bound`, `reads`, `lock`) in the first
/// cache line of each `Raw`, so a pair the bound rejects touches one line of
/// it (#366). Keep them first.
#[repr(C, align(64))]
pub struct Raw {
    /// Sequence encoded as A=1, C=2, G=3, T=4 (mirrors C++ char* seq).
    pub seq: Vec<u8>,
    /// Bitmap and excess for the exact screen bound in front of `kmer8`
    /// (#295); built with dense `kmer8` unless `DADA2RS_KMER_BOUND=0`.
    pub kmer_bound: Option<KmerBound>,
    /// Number of reads of this unique sequence.
    pub reads: u32,
    /// When true, this Raw is locked to its current cluster in greedy mode.
    pub lock: bool,
    /// Per-position quality scores rounded to u8; `None` when qualities are
    /// unavailable. Stored as u8 to match the C++ memory-saving approach.
    pub qual: Option<Vec<u8>>,
    /// Prior reasons to expect this sequence to be genuine.
    pub prior: bool,
    /// 8-bit compressed k-mer frequency screen; populated by kmers module. This
    /// is the resident k-mer screen, stored dense for small k and sparsely for
    /// k ≥ `SPARSE_KMER_MIN` (issue #43, since the dense `4^k` array dominated
    /// pooled RSS at k7). The exact 16-bit frequency vector is NOT stored (issue
    /// #32: it is only needed when `kmer_dist8` overflows — a k-mer occurring
    /// ≥255× in both sequences, essentially never for amplicons); on that path
    /// it is recomputed from `seq` in `raw_align_with_buf`.
    pub kmer8: Option<KmerScreen>,
    /// K-mers in the order they appear along the sequence; populated by kmers module.
    pub kord: Option<Vec<u16>>,
    /// Winnowed minimizer sketch, populated only under
    /// `ScreenBackend::Minimizer` (experimental). Mutually exclusive with
    /// `kmer8` in practice — the two backends are alternatives, and building
    /// both would pay twice for one screen. `kord` is still built alongside it,
    /// because the gapless fast path keys off the k-order vector rather than off
    /// the screen.
    pub minimizers: Option<crate::minimizers::MinimizerSketch>,
    /// Index of this Raw in `B.raws`.
    pub index: u32,
    /// Abundance p-value relative to the current cluster.
    pub p: f64,
    /// Most recent comparison result against a cluster center.
    pub comp: Comparison,
    /// When true, this Raw will be error-corrected to its cluster center.
    pub correct: bool,
}

impl Raw {
    /// Construct a Raw from an already-encoded sequence and optional quality scores.
    ///
    /// `seq` must already use the integer encoding (A=1, C=2, G=3, T=4).
    /// `qual` values are rounded to `u8`, matching the C++ implementation.
    pub fn new(seq: Vec<u8>, qual: Option<&[f64]>, reads: u32, prior: bool) -> Self {
        let qual = qual.map(|q| q.iter().map(|&v| v.round() as u8).collect());
        Self::with_qual(seq, qual, reads, prior)
    }

    /// Construct a Raw from integer per-position Phred *sums* (deferred division,
    /// issue #23), recovering each stored u8 quality as `round(sum / reads)`.
    ///
    /// This builds the `u8` qual vector Raw owns directly from the sums — no
    /// intermediate `Vec<f64>` mean. That intermediate, churned per-raw across
    /// threads with variable sequence lengths, fragmented the glibc arena and
    /// inflated peak RSS in the long-lived cached path; the scalar conversion
    /// here avoids it entirely.
    pub fn from_qual_sums(
        seq: Vec<u8>,
        qual_sums: Option<&[u32]>,
        reads: u32,
        prior: bool,
    ) -> Self {
        let c = reads as f64;
        let qual = qual_sums.map(|s| s.iter().map(|&x| (x as f64 / c).round() as u8).collect());
        Self::with_qual(seq, qual, reads, prior)
    }

    fn with_qual(seq: Vec<u8>, qual: Option<Vec<u8>>, reads: u32, prior: bool) -> Self {
        Raw {
            qual,
            seq,
            prior,
            kmer8: None,
            kmer_bound: None,
            kord: None,
            minimizers: None,
            reads,
            index: 0,
            p: 0.0,
            comp: Comparison::default(),
            lock: false,
            correct: true,
        }
    }

    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// True when the underlying sequence is empty.
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Reset per-iteration mutable state so this Raw can be fed back into a
    /// fresh DADA run without re-encoding the sequence or recomputing k-mer
    /// vectors. Leaves `seq`, `qual`, `kmer8`, `kord`, `minimizers`, `reads`,
    /// `prior`
    /// intact — those are fixed for the life of the input. `index` is
    /// reassigned by `B::new`, which also re-seeds [`B::e_minmax`].
    pub fn reset_for_iteration(&mut self) {
        self.p = 0.0;
        self.comp = Comparison::default();
        self.lock = false;
        self.correct = true;
    }
}

// ---------------------------------------------------------------------------
// Bi
// ---------------------------------------------------------------------------

/// Cached best budding candidate for one cluster: the member (excluding
/// position 0) with the smallest abundance p-value, tie-broken by most reads
/// then lowest position — mirroring `b_bud`'s scan. Recomputed by `b_p_update`
/// only when the cluster is repriced (`update_e`), so `b_bud` can combine the
/// per-cluster minima in O(nclusters) instead of rescanning every raw. `r` is
/// the member's position in `Bi.raws` at cache time (valid until the cluster is
/// mutated, which re-flags `update_e`). See issue #85.
#[derive(Clone, Copy, Debug)]
pub struct BudCand {
    pub p: f64,
    pub reads: u32,
    pub r: usize,
    pub raw_idx: usize,
}

/// A single cluster in the partition.
/// Equivalent to the C++ `Bi` struct.
pub struct Bi {
    /// Integer-encoded representative sequence for this cluster.
    pub seq: Vec<u8>,
    /// Index of the representative Raw in `B.raws`; `None` until assigned.
    pub center: Option<usize>,
    /// Indices of member Raws in `B.raws`.
    pub raws: Vec<usize>,
    /// Sum of reads across all member Raws.
    pub reads: u32,
    /// Index of this cluster in `B.clusters`.
    pub i: u32,
    /// Recalculate expected abundances on next pass when true.
    pub update_e: bool,
    /// Raws should be reassigned between clusters when true.
    #[allow(dead_code)]
    pub shuffle: bool,
    /// Check whether Raws should be locked to this cluster when true.
    pub check_locks: bool,
    /// Self-production genotype error probability.
    pub self_: f64,
    /// Total number of Raws across the entire partition (used as p-value denominator).
    #[allow(dead_code)]
    pub totraw: u32,
    pub birth_type: BirthType,
    /// Index of the cluster from which this one was split.
    pub birth_from: u32,
    /// Bonferroni-corrected p-value that triggered this cluster's creation.
    pub birth_pval: f64,
    /// Fold-enrichment above expectation at birth.
    pub birth_fold: f64,
    /// Expected read count at the time of birth.
    pub birth_e: f64,
    pub birth_comp: Comparison,
    /// Comparisons with all Raws that could potentially join this cluster.
    pub comp: Vec<Comparison>,
    /// Cached best abundance-bud candidate among members (see [`BudCand`]).
    /// `None` when the cluster has no eligible non-position-0 candidate.
    pub bud_min: Option<BudCand>,
    /// Cached best candidate restricted to prior members (see [`BudCand`]).
    pub bud_min_prior: Option<BudCand>,
}

impl Bi {
    pub fn new(totraw: u32) -> Self {
        Bi {
            seq: Vec::new(),
            center: None,
            raws: Vec::with_capacity(INIT_RAWS_CAPACITY),
            reads: 0,
            i: 0,
            update_e: true,
            shuffle: true,
            check_locks: true,
            self_: 0.0,
            totraw,
            birth_type: BirthType::default(),
            birth_from: 0,
            birth_pval: 0.0,
            birth_fold: 1.0,
            birth_e: 0.0,
            birth_comp: Comparison::default(),
            comp: Vec::new(),
            bud_min: None,
            bud_min_prior: None,
        }
    }

    #[allow(dead_code)]
    pub fn nraw(&self) -> usize {
        self.raws.len()
    }
}

// ---------------------------------------------------------------------------
// B
// ---------------------------------------------------------------------------

/// The full partition of reads into clusters.
/// Equivalent to the C++ `B` struct.
pub struct B {
    /// All unique sequences, in their original input order.
    pub raws: Vec<Raw>,
    /// All clusters.
    pub clusters: Vec<Bi>,
    /// Total read count across all Raws.
    pub reads: u32,
    /// Number of pairwise alignments performed.
    ///
    /// Must stay `u64`: this counts `nraw × nclusters` comparisons, which on a
    /// diverse pooled run reaches 1.4e10 — the NovaSeq soil 16S pool wrapped a
    /// `u32` here three times before it was caught.
    pub nalign: u64,
    /// Number of comparisons screened out by k-mer distance ("shrouded").
    ///
    /// Same width requirement as [`B::nalign`], which it tracks closely.
    pub nshroud: u64,
    /// Significance threshold for abundance-based cluster splitting.
    pub omega_a: f64,
    /// Significance threshold for singleton detection.
    pub omega_p: f64,
    pub use_quals: bool,
    /// Sorted unique lambda values (for CDF precomputation).
    #[allow(dead_code)]
    pub lams: Vec<f64>,
    /// CDF values corresponding to `lams`.
    #[allow(dead_code)]
    pub cdf: Vec<f64>,
    /// Cluster currently holding each Raw, indexed by Raw index (issue #132).
    ///
    /// Maintained by [`B::bi_add_raw`], which every membership change routes
    /// through, so it stays correct across shuffles and buds alike. It exists so
    /// the shuffle's move pass can be restricted to the clusters holding raws
    /// whose best cluster actually changed, instead of walking every cluster
    /// every iteration.
    ///
    /// Deliberately *not* derived from `Raw::comp`: the bud paths move raws via
    /// `bi_add_raw` without updating `comp` (they carry `birth_comp` instead), so
    /// that field goes stale after a bud and would silently mis-target the scan.
    pub raw_cluster: Vec<u32>,
    /// Minimizer posting lists over `raws`, built once when every raw carries a
    /// sketch (i.e. under `ScreenBackend::Minimizer`).
    ///
    /// `b_compare` scans all raws against one cluster center, so the raws are
    /// the stable side and the center is the query: one scatter over the
    /// center's postings yields every raw's shared count, replacing `nraw`
    /// independent merge-joins. An **exact** acceleration — see
    /// [`crate::minimizers::MinimizerIndex`] — so it changes cost, never output.
    pub minimizer_index: Option<crate::minimizers::MinimizerIndex>,
    /// Why [`B::minimizer_index`] is or is not present, for `--verbose`. `None`
    /// when the minimizer screen is not in use at all.
    /// Instrumentation collected by `run_dada`, when `DadaParams::measure` asked
    /// for any. `None` on a production run, so this costs one word and nothing
    /// else. Not serialized into any subcommand's output — it reaches the user
    /// only through `--metrics-json` (issue #162).
    pub metrics: Option<crate::metrics::RunMetrics>,
    pub minimizer_index_decision: Option<crate::minimizers::IndexDecision>,
    /// Experimental indel-aware λ (issue #291); `None` keeps R DADA2's
    /// substitution-only λ.
    pub indel_model: Option<std::sync::Arc<crate::indel_model::IndelModel>>,
    /// `DADA2RS_MINIMIZER_INDEX`, read once at construction. `Some(_)` makes the
    /// probe report its measurement but obey the override.
    pub minimizer_index_forced: Option<bool>,
    /// Probe samples accumulated so far; see `minimizers::PROBE_CLUSTERS`.
    pub minimizer_probe: crate::minimizers::ProbeAccum,
    /// Reusable scratch for the minimizer index's per-cluster scatter: shared
    /// minimizer count per raw.
    ///
    /// Held on `B` so it survives across `b_compare` calls. At 825k raws the
    /// buffer is 3.3 MB, above glibc's mmap threshold, so allocating it per
    /// cluster meant an mmap plus ~825 first-touch page faults plus munmap every
    /// time -- roughly 3-6 s across a pooled ITS2 run's 3,414 clusters.
    pub screen_shared: Vec<u32>,
    /// Running maximum expected abundance for each Raw, indexed by Raw index.
    ///
    /// Held here rather than on [`Raw`] (issue #147). `b_compare`'s serial
    /// store reads this value once per raw per call, and `Raw` is 160 bytes —
    /// so as a field it cost a full 64-byte cache line per read to use 8 bytes
    /// of it, and that strided read measured as **83% of the store scan**. As a
    /// dense array the same reads are contiguous.
    ///
    /// Same parallel-array pattern as [`B::raw_cluster`]. Seeded to `-999.0`
    /// (the sentinel `Raw::with_qual` used to set) for every raw in
    /// [`B::new`]; deliberately *not* reset by [`B::init`], which never reset
    /// the field either.
    pub e_minmax: Vec<f64>,
    /// True once every `e_minmax` is non-negative, which the first parallel
    /// compare's full store guarantees (#355). Entries only ever rise, so it
    /// stays true; from then on a comparison can be stored only if its λ > 0,
    /// and `b_compare_parallel`'s map returns just those.
    pub e_minmax_seeded: bool,
    /// Raws the experimental UNOISE rule left without a qualifying centre
    /// (#323); never corrected. Empty under every other partition.
    pub unassigned: Vec<bool>,
}

impl B {
    /// Create a new partition and initialize it with a single cluster containing
    /// all Raws.
    ///
    /// `raws` must carry already-encoded sequences. Raw indices are assigned here.
    pub fn new(mut raws: Vec<Raw>, omega_a: f64, omega_p: f64, use_quals: bool) -> Self {
        let reads = raws.iter().map(|r| r.reads).sum();
        for (i, raw) in raws.iter_mut().enumerate() {
            raw.index = i as u32;
        }
        let e_minmax = vec![-999.0; raws.len()];
        // Built here rather than plumbed from params: "every raw has a sketch"
        // is exactly the condition under which the minimizer screen is active,
        // so the presence of the sketches is the signal. Disable for A/B with
        // DADA2RS_MINIMIZER_INDEX=0 — the index is exact, so the two arms must
        // agree byte-for-byte, and that is worth being able to check.
        // The index is not unconditionally worth USING: it trades parallel screen
        // work for a SERIAL per-cluster scatter, and on pooled PacBio that made
        // the indexed arm 26% slower than the k-mer screen it replaces while
        // winning by 4-14% on the other workloads measured.
        //
        // It is built here regardless (unless forced off), because the choice is
        // now MEASURED on the first cluster rather than predicted from the
        // sketches — see `minimizers::decide_from_probe` for why no closed-form
        // score survived. `b_compare_parallel` probes, records the verdict in
        // `minimizer_index_decision`, and DROPS the index if it lost, so a
        // declined index costs one build plus one scatter and then returns its
        // memory (2.1 GB on pooled PacBio, which is why it is dropped rather
        // than kept for the log).
        let forced = crate::minimizers::index_env_override();
        let index = if forced != Some(false)
            && !raws.is_empty()
            && raws.iter().all(|r| r.minimizers.is_some())
        {
            let sketches: Vec<Option<crate::minimizers::MinimizerSketch>> =
                raws.iter().map(|r| r.minimizers.clone()).collect();
            Some(crate::minimizers::MinimizerIndex::build(&sketches))
        } else {
            None
        };
        // A forced-off pool never reaches the probe, so record the override here
        // or the run reports nothing at all about the screen path it took.
        let decision = (forced == Some(false)).then_some(crate::minimizers::IndexDecision {
            use_index: false,
            entries: 0,
            distinct: 0,
            sharing: 0.0,
            ncomp: 0,
            clusters: 0,
            scatter_ns: 0.0,
            merge_ns: 0.0,
            array_ns: 0.0,
            saving_ns: 0.0,
            threads: rayon::current_num_threads().max(1),
            forced,
        });
        let mut b = B {
            raws,
            clusters: Vec::with_capacity(INIT_CLUSTERS_CAPACITY),
            reads,
            nalign: 0,
            nshroud: 0,
            omega_a,
            omega_p,
            use_quals,
            lams: Vec::new(),
            cdf: Vec::new(),
            raw_cluster: Vec::new(),
            minimizer_index: index,
            metrics: None,
            minimizer_index_decision: decision,
            indel_model: None,
            minimizer_index_forced: forced,
            minimizer_probe: Default::default(),
            screen_shared: Vec::new(),
            e_minmax,
            e_minmax_seeded: false,
            unassigned: Vec::new(),
        };
        b.init();
        b
    }

    /// Reset to a single cluster containing all Raws.
    /// Equivalent to C++ `b_init`.
    pub fn init(&mut self) {
        self.clusters.clear();
        let nraw = self.raws.len() as u32;

        let mut bi = Bi::new(nraw);
        bi.birth_type = BirthType::Initial;
        bi.birth_e = self.reads as f64;
        self.clusters.push(bi);
        self.nalign = 0;
        self.nshroud = 0;

        // Populate the single cluster. Collect (index, reads) first to avoid
        // holding a borrow on self.raws while mutating self.clusters.
        let members: Vec<(usize, u32)> = self
            .raws
            .iter()
            .map(|r| (r.index as usize, r.reads))
            .collect();
        self.raw_cluster = vec![0u32; self.raws.len()];
        for (idx, reads) in members {
            self.clusters[0].raws.push(idx);
            self.clusters[0].reads += reads;
        }
        self.clusters[0].update_e = true;

        self.census(0);
        self.assign_center(0);
    }

    /// Add a new cluster. Sets its `i` field and returns its index.
    /// Equivalent to C++ `b_add_bi`.
    pub fn add_cluster(&mut self, mut bi: Bi) -> usize {
        let idx = self.clusters.len();
        bi.i = idx as u32;
        self.clusters.push(bi);
        idx
    }

    /// Add Raw `raw_idx` to cluster `bi_idx`. Updates cluster reads and flags.
    /// Equivalent to C++ `bi_add_raw`.
    pub fn bi_add_raw(&mut self, bi_idx: usize, raw_idx: usize) {
        let reads = self.raws[raw_idx].reads;
        // #132: the single choke point for membership changes, so the only
        // place `raw_cluster` needs maintaining. `bi_pop_raw` deliberately does
        // not clear it — every pop in this codebase is immediately followed by
        // an add, and a stale entry between the two is never observed.
        if raw_idx < self.raw_cluster.len() {
            self.raw_cluster[raw_idx] = bi_idx as u32;
        }
        self.clusters[bi_idx].raws.push(raw_idx);
        self.clusters[bi_idx].reads += reads;
        self.clusters[bi_idx].update_e = true;
    }

    /// Remove the Raw at position `r` within cluster `bi_idx` using swap-remove,
    /// preserving O(1) removal at the cost of reordering. Returns the removed
    /// Raw's index in `B.raws`.
    ///
    /// Mirrors the C++ `bi_pop_raw` behaviour: the popped slot is filled by the
    /// last element, so caller must not rely on positional stability.
    /// Equivalent to C++ `bi_pop_raw`.
    pub fn bi_pop_raw(&mut self, bi_idx: usize, r: usize) -> usize {
        assert!(
            r < self.clusters[bi_idx].raws.len(),
            "bi_pop_raw: index {r} out of range (nraw={})",
            self.clusters[bi_idx].raws.len()
        );
        let raw_idx = self.clusters[bi_idx].raws.swap_remove(r);
        let reads = self.raws[raw_idx].reads;
        self.clusters[bi_idx].reads -= reads;
        self.clusters[bi_idx].update_e = true;
        raw_idx
    }

    /// Recompute the read count for cluster `i` from its member Raws.
    /// Equivalent to C++ `bi_census`.
    pub fn census(&mut self, i: usize) {
        let reads: u32 = {
            let raws = &self.raws;
            self.clusters[i].raws.iter().map(|&ri| raws[ri].reads).sum()
        };
        self.clusters[i].reads = reads;
    }

    /// Set the most-abundant Raw as the center of cluster `i` and copy its
    /// encoded sequence into `Bi.seq`. Ties go to the first, as R's strict `>`
    /// does; `max_by_key` would take the last (#239).
    /// Equivalent to C++ `bi_assign_center`.
    pub fn assign_center(&mut self, i: usize) {
        let ci: Option<usize> = {
            let raws = &self.raws;
            self.clusters[i]
                .raws
                .iter()
                .copied()
                .fold(None, |best: Option<usize>, ri| match best {
                    Some(bi) if raws[ri].reads <= raws[bi].reads => Some(bi),
                    _ => Some(ri),
                })
        };
        if let Some(ci) = ci {
            self.clusters[i].center = Some(ci);
            self.clusters[i].seq = self.raws[ci].seq.clone();
        }
    }
}

#[cfg(test)]
mod raw_layout_probe {
    use super::*;

    /// Not an assertion about the layout — a probe, printed by
    /// `cargo test raw_layout_probe -- --nocapture`, to see how many cache
    /// lines `b_p_update`'s hot field set spans (#154).
    ///
    /// At the time of writing: `Raw` is 152 bytes and the hot set occupies
    /// offsets 104..146, a 42-byte span that straddles a 64-byte boundary. Since
    /// alignment is 8, consecutive raws start at 152·i, so *reordering* the
    /// fields cannot fix it — the span crosses a line ~2/3 of the time wherever
    /// it sits. Only `align(64)` (and padding to 192) would guarantee one line,
    /// which costs 26% of the `Raw` array. Run this before assuming a layout
    /// change does what it looks like it does.
    #[test]
    fn print_raw_field_offsets() {
        let r = Raw::with_qual(vec![1], None, 1, false);
        let base = &r as *const _ as usize;
        let off = |p: usize| p - base;
        println!("size_of::<Raw>() = {}", std::mem::size_of::<Raw>());
        for (name, o) in [
            ("prior", off(&r.prior as *const _ as usize)),
            ("reads", off(&r.reads as *const _ as usize)),
            ("p", off(&r.p as *const _ as usize)),
            ("comp.lambda", off(&r.comp.lambda as *const _ as usize)),
            ("comp.hamming", off(&r.comp.hamming as *const _ as usize)),
            ("lock", off(&r.lock as *const _ as usize)),
        ] {
            println!("  {name:<14} offset {o:>3}  -> 64B line {}", o / 64);
        }
    }
}

#[cfg(test)]
mod assign_center_tests {
    use super::*;

    /// Tied top abundances must centre on the first, as R's strict `>` does
    /// (`bi_assign_center`, cluster.cpp). `b_bud` never promotes position 0,
    /// so a centre elsewhere leaves that raw unbuddable (#239, cf. #219).
    #[test]
    fn tied_max_reads_centres_on_first() {
        let raws = [
            (vec![0u8, 1, 2, 3], 50u32),
            (vec![3, 2, 1, 0], 50),
            (vec![0, 0, 1, 1], 7),
        ]
        .into_iter()
        .map(|(seq, reads)| Raw::new(seq, None, reads, false))
        .collect();
        let b = B::new(raws, 1e-40, 1e-4, false);
        assert_eq!(b.clusters[0].center, Some(0));
        assert_eq!(b.clusters[0].seq, b.raws[0].seq);
    }

    /// The fields every screened pair reads sit in `Raw`'s first cache line
    /// (#366). Fails if a field is added ahead of them or the alignment goes.
    #[test]
    fn raw_hot_fields_share_first_cache_line() {
        use std::mem::{align_of, offset_of, size_of};
        assert_eq!(align_of::<Raw>(), 64);
        for (name, end) in [
            ("seq", offset_of!(Raw, seq) + size_of::<Vec<u8>>()),
            (
                "kmer_bound",
                offset_of!(Raw, kmer_bound) + size_of::<Option<crate::kmers::KmerBound>>(),
            ),
            ("reads", offset_of!(Raw, reads) + size_of::<u32>()),
            ("lock", offset_of!(Raw, lock) + size_of::<bool>()),
        ] {
            assert!(
                end <= 64,
                "{name} ends at byte {end}, past the first cache line"
            );
        }
    }
}
