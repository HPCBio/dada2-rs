//! #427 gate: how sparse is `assign-taxonomy`'s k-mer table?
//!
//! The dense table holds one value per k-mer per distinct taxonomy string, but
//! only the (k-mer, string) pairs where some reference of the string contains
//! the k-mer differ from the "absent" value, which a sparse layout can compute.
//! This counts those pairs, the genera per k-mer (row length in a k-mer-major
//! sparse layout), and, given queries, the work a sparse score would do per
//! query against the dense one: `Σ row length + ngenus` vs `windows × ngenus`.
//!
//! Strings are grouped as `assign-taxonomy` groups them, by the header split on
//! `;` with empty fields dropped; `--genus-cut` drops the last level first.
//!
//! ```text
//! cargo run --release --example taxonomy_density -- REF.fa.gz [--genus-cut] [--queries Q.fa]...
//! ```

use std::collections::HashMap;
use std::path::PathBuf;

use dada2_rs::misc::read_fasta_records;
use rayon::prelude::*;

const K: usize = 8;
const N_KMERS: usize = 1 << (2 * K);

fn kmers(seq: &[u8]) -> impl Iterator<Item = usize> + '_ {
    seq.windows(K).filter_map(|w| {
        w.iter().try_fold(0usize, |km, &b| {
            let nt = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
            Some(4 * km + nt)
        })
    })
}

fn pct(sorted: &[u32], p: f64) -> u32 {
    sorted[((sorted.len() - 1) as f64 * p).round() as usize]
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let (mut reference, mut genus_cut, mut queries) = (None, false, Vec::new());
    while let Some(a) = args.next() {
        match a.as_str() {
            "--genus-cut" => genus_cut = true,
            "--queries" => queries.push(PathBuf::from(args.next().expect("--queries FILE"))),
            _ => reference = Some(PathBuf::from(a)),
        }
    }
    let reference =
        reference.expect("usage: taxonomy_density REF.fa.gz [--genus-cut] [--queries Q.fa]...");

    let mut refs = read_fasta_records(&reference)?;
    for (_, s) in &mut refs {
        s.make_ascii_uppercase();
    }
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut members: Vec<Vec<usize>> = Vec::new();
    for (i, (hdr, _)) in refs.iter().enumerate() {
        let mut f: Vec<&str> = hdr.split(';').filter(|s| !s.is_empty()).collect();
        if genus_cut && f.len() > 1 {
            f.pop();
        }
        let n = index.len();
        let g = *index.entry(f.join(";")).or_insert(n);
        if g == members.len() {
            members.push(Vec::new());
        }
        members[g].push(i);
    }
    let ngenus = members.len();

    // Distinct k-mers per genus (nnz) and genera per k-mer (row lengths).
    let (nnz, rows) = members
        .par_iter()
        .fold(
            || (0u64, vec![0u32; N_KMERS], vec![u32::MAX; N_KMERS]),
            |(mut nnz, mut rows, mut seen), m| {
                let stamp = m[0] as u32;
                for &i in m {
                    for km in kmers(&refs[i].1) {
                        if seen[km] != stamp {
                            seen[km] = stamp;
                            rows[km] += 1;
                            nnz += 1;
                        }
                    }
                }
                (nnz, rows, seen)
            },
        )
        .map(|(n, r, _)| (n, r))
        .reduce(
            || (0, vec![0u32; N_KMERS]),
            |(a, mut ra), (b, rb)| {
                ra.iter_mut().zip(&rb).for_each(|(x, y)| *x += y);
                (a + b, ra)
            },
        );

    let dense = (ngenus * N_KMERS) as f64;
    let mut sorted = rows.clone();
    sorted.sort_unstable();
    println!(
        "reference\t{}{}",
        reference.display(),
        if genus_cut { " (genus cut)" } else { "" }
    );
    println!("refs\t{}\nstrings\t{ngenus}", refs.len());
    println!("nnz\t{nnz}\ndensity\t{:.4}%", 100.0 * nnz as f64 / dense);
    println!("per_string_kmers_mean\t{:.0}", nnz as f64 / ngenus as f64);
    println!("dense_GB\t{:.2}", dense * 4.0 / 1e9);
    // CSR: a u32 genus id and an f32 value per entry, plus row offsets.
    println!(
        "csr_GB_u32id_f32\t{:.2}",
        (nnz as f64 * 8.0 + N_KMERS as f64 * 8.0) / 1e9
    );
    println!(
        "genera_per_kmer\tmax {}  p99 {}  p90 {}  p50 {}  empty_rows {}",
        sorted[N_KMERS - 1],
        pct(&sorted, 0.99),
        pct(&sorted, 0.90),
        pct(&sorted, 0.50),
        sorted.iter().take_while(|&&r| r == 0).count()
    );

    for q in &queries {
        let mut recs = read_fasta_records(q)?;
        recs.iter_mut().for_each(|(_, s)| s.make_ascii_uppercase());
        let (mut sparse_work, mut dense_work) = (0f64, 0f64);
        let mut touched = vec![false; N_KMERS];
        for (_, s) in &recs {
            let w: Vec<usize> = kmers(s).collect();
            sparse_work += w.iter().map(|&km| rows[km] as f64).sum::<f64>() + ngenus as f64;
            dense_work += (w.len() * ngenus) as f64;
            w.iter().for_each(|&km| touched[km] = true);
        }
        let t: Vec<usize> = (0..N_KMERS).filter(|&km| touched[km]).collect();
        let t_nnz: u64 = t.iter().map(|&km| rows[km] as u64).sum();
        println!(
            "queries\t{}\tn {}\tsparse/dense work {:.4}\trows touched {} ({:.1}% of rows, {:.1}% of nnz)",
            q.display(),
            recs.len(),
            sparse_work / dense_work,
            t.len(),
            100.0 * t.len() as f64 / N_KMERS as f64,
            100.0 * t_nnz as f64 / nnz.max(1) as f64
        );
    }
    Ok(())
}
