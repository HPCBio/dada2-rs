//! Sequence tables: `make-sequence-table`, `merge-sequence-tables`,
//! `collapse-no-mismatch`, `seq-table-to-tsv`, `seq-table-to-fasta`.

use std::{io, path::Path};

use dada2_rs::{cli, collapse_no_mismatch, misc, seqtab_merge, sequence_table};

use misc::{Tagged, read_tagged_json};
use sequence_table::{HashAlgo, OrderBy, SequenceTable, make_sequence_table};

use super::common::{check_input_paths, select_sequences};
use misc::WithPath;

pub(crate) fn run_make_sequence_table(args: cli::MakeSequenceTableArgs) -> io::Result<()> {
    let cli::MakeSequenceTableArgs {
        input,
        sample_names,
        order_by,
        min_len,
        max_len,
        hash,
        output,
        compact,
        compression: _,
    } = args;
    check_input_paths("input", &input)?;
    if !sample_names.is_empty() && sample_names.len() != input.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--sample-names has {} entries but {} input file(s) were given",
                sample_names.len(),
                input.len()
            ),
        ));
    }
    let order = OrderBy::from_cli(&order_by);
    let names_opt = if sample_names.is_empty() {
        None
    } else {
        Some(sample_names.as_slice())
    };
    let hash_algo = hash_algo(&hash);
    let paths: Vec<&Path> = input.iter().map(|p| p.as_path()).collect();
    let mut table = make_sequence_table(&paths, names_opt, order, hash_algo)?;

    if min_len.is_some() || max_len.is_some() {
        let keep: Vec<usize> = table
            .sequences
            .iter()
            .enumerate()
            .filter(|(_, s)| {
                min_len.is_none_or(|mn| s.len() >= mn) && max_len.is_none_or(|mx| s.len() <= mx)
            })
            .map(|(j, _)| j)
            .collect();
        table.sequences = keep.iter().map(|&j| table.sequences[j].clone()).collect();
        table.sequence_ids = keep
            .iter()
            .map(|&j| table.sequence_ids[j].clone())
            .collect();
        for row in &mut table.counts {
            *row = keep.iter().map(|&j| row[j]).collect();
        }
    }

    write_table("make-sequence-table", table, output, compact)
}

fn hash_algo(name: &str) -> HashAlgo {
    if name == "sha1" {
        HashAlgo::Sha1
    } else {
        HashAlgo::Md5
    }
}

fn write_table(
    command: &'static str,
    table: SequenceTable,
    output: Option<std::path::PathBuf>,
    compact: bool,
) -> io::Result<()> {
    let tagged = Tagged::new(command, table);
    let json = if compact {
        serde_json::to_string(&tagged)
    } else {
        serde_json::to_string_pretty(&tagged)
    }
    .map_err(io::Error::other)?;
    match output {
        Some(path) => misc::write_maybe_gz(&path, json.as_bytes()),
        None => {
            println!("{json}");
            Ok(())
        }
    }
}

pub(crate) fn run_merge_sequence_tables(args: cli::MergeSequenceTablesArgs) -> io::Result<()> {
    let cli::MergeSequenceTablesArgs {
        input,
        repeats,
        try_rc,
        order_by,
        hash,
        output,
        compact,
        compression: _,
        verbose,
    } = args;
    check_input_paths("input", &input)?;
    let inputs = input
        .iter()
        .map(|path| {
            let table: SequenceTable =
                read_tagged_json(path, sequence_table::SEQTAB_COMMANDS).with_path(path)?;
            Ok(seqtab_merge::LabelledTable {
                label: path.display().to_string(),
                table,
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    let opts = seqtab_merge::MergeOpts {
        repeats: if repeats == "sum" {
            seqtab_merge::Repeats::Sum
        } else {
            seqtab_merge::Repeats::Error
        },
        try_rc,
        order_by: OrderBy::from_cli(&order_by),
        hash: hash_algo(&hash),
    };
    let (table, report) = seqtab_merge::merge_sequence_tables(inputs, &opts)?;

    // Exact-match merging splits an ASV whose runs were trimmed differently.
    if report.modal_lengths_differ() {
        let lens: Vec<String> = report
            .modal_lengths
            .iter()
            .map(|(label, len)| match len {
                Some(l) => format!("{label}: {l}"),
                None => format!("{label}: empty"),
            })
            .collect();
        eprintln!(
            "[merge-sequence-tables] warning: modal ASV length differs between inputs ({}); \
             runs trimmed differently split shared ASVs (see collapse-no-mismatch)",
            lens.join(", ")
        );
    }
    if verbose {
        eprintln!(
            "[merge-sequence-tables] {} samples x {} sequences from {} tables",
            table.samples.len(),
            table.sequences.len(),
            input.len()
        );
        if !report.summed_samples.is_empty() {
            eprintln!(
                "[merge-sequence-tables] summed repeated samples: {}",
                report.summed_samples.join(", ")
            );
        }
        if report.n_reoriented > 0 {
            eprintln!(
                "[merge-sequence-tables] re-oriented {} reverse-complemented sequence(s)",
                report.n_reoriented
            );
        }
    }
    write_table("merge-sequence-tables", table, output, compact)
}

pub(crate) fn run_collapse_no_mismatch(args: cli::CollapseNoMismatchArgs) -> io::Result<()> {
    let cli::CollapseNoMismatchArgs {
        input,
        min_overlap,
        identical_only,
        flag_only,
        exclude_subsequences,
        threads,
        order_by,
        output,
        compact,
        report,
        compression: _,
        verbose,
    } = args;
    let table: SequenceTable =
        read_tagged_json(&input, sequence_table::SEQTAB_COMMANDS).with_path(&input)?;
    let n_in = table.sequences.len();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;

    let open = |path: Option<&Path>| -> io::Result<Box<dyn io::Write>> {
        Ok(match path {
            Some(p) => Box::new(io::BufWriter::new(std::fs::File::create(p)?)),
            None => Box::new(io::BufWriter::new(io::stdout())),
        })
    };

    if flag_only {
        let records = pool.install(|| {
            collapse_no_mismatch::flag_shifts(table, min_overlap, !exclude_subsequences)
        });
        if verbose {
            eprintln!(
                "[collapse-no-mismatch] flagged {} of {n_in} sequences as shifts",
                records.len()
            );
        }
        let mut out = open(output.as_deref())?;
        collapse_no_mismatch::write_tsv(&records, &mut out)?;
        return out.flush();
    }

    let (table, records) = pool.install(|| {
        collapse_no_mismatch::collapse_no_mismatch(
            table,
            min_overlap,
            identical_only,
            OrderBy::from_cli(&order_by),
        )
    });
    if verbose {
        eprintln!(
            "[collapse-no-mismatch] output {} collapsed sequences out of {n_in} input sequences",
            table.sequences.len()
        );
    }
    if let Some(path) = report {
        let mut out = open(Some(&path))?;
        collapse_no_mismatch::write_tsv(&records, &mut out)?;
        out.flush()?;
    }
    write_table("collapse-no-mismatch", table, output, compact)
}

pub(crate) fn run_seq_table_to_tsv(args: cli::SeqTableToTsvArgs) -> io::Result<()> {
    let cli::SeqTableToTsvArgs {
        input,
        prevalence,
        min_abundance,
        output,
    } = args;
    let table: SequenceTable =
        read_tagged_json(&input, sequence_table::SEQTAB_COMMANDS).with_path(&input)?;
    let keep = select_sequences(&table, prevalence, min_abundance);

    let mut out: Box<dyn io::Write> = match output {
        Some(ref path) => Box::new(io::BufWriter::new(std::fs::File::create(path)?)),
        None => Box::new(io::BufWriter::new(std::io::stdout())),
    };

    // Header: sequence_id <TAB> sample1 <TAB> sample2 ...
    write!(out, "sequence_id")?;
    for sample in &table.samples {
        write!(out, "\t{sample}")?;
    }
    writeln!(out)?;

    // One row per kept sequence: id <TAB> count_per_sample...
    for &j in &keep {
        write!(out, "{}", table.sequence_ids[j])?;
        for sample_counts in &table.counts {
            write!(out, "\t{}", sample_counts[j])?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok(())
}

pub(crate) fn run_seq_table_to_fasta(args: cli::SeqTableToFastaArgs) -> io::Result<()> {
    let cli::SeqTableToFastaArgs {
        input,
        prevalence,
        min_abundance,
        output,
    } = args;
    let table: SequenceTable =
        read_tagged_json(&input, sequence_table::SEQTAB_COMMANDS).with_path(&input)?;

    if table.sequences.len() != table.sequence_ids.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "sequence_ids and sequences lengths differ",
        ));
    }

    let keep = select_sequences(&table, prevalence, min_abundance);

    let mut out: Box<dyn io::Write> = match output {
        Some(ref path) => Box::new(io::BufWriter::new(std::fs::File::create(path)?)),
        None => Box::new(io::BufWriter::new(std::io::stdout())),
    };

    for &j in &keep {
        writeln!(out, ">{}\n{}", table.sequence_ids[j], table.sequences[j])?;
    }
    out.flush()?;
    Ok(())
}
