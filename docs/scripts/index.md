# Helper scripts

`scripts/` holds small R and Python helpers that sit either side of the
dada2-rs pipeline: they turn its JSON into the figures DADA2 users expect, carry
an R-fitted error model in, roll per-sample counts up into a table, or flag
likely artifacts in the final table. None of them is required to run a
pipeline, and none of them does inference.

They are documented here and only here — a subcommand page links to a script
rather than explaining it, so there is one place to keep current.

| Script | Language | What it is for |
|---|---|---|
| [`plot_quality_profile.R`](plotting.md#plot_quality_profiler) | R | quality heatmap, R's `plotQualityProfile()` |
| [`plot_complexity.R`](plotting.md#plot_complexityr) | R | read-complexity histogram, R's `plotComplexity()` |
| [`plot_expected_error.R`](plotting.md#plot_expected_errorr) | R | cumulative expected error along the read |
| [`plot_errors.R`](plotting.md#plot_errorsr) | R | error-model panel, R's `plotErrors()` |
| [`plot_error_iterations.R`](plotting.md#plot_error_iterationsr) | R | how a `learn-errors` fit changes between iterations (`--diag-dir`) |
| [`plot_indel_errors.R`](plotting.md#plot_indel_errorsr) | R | observed indel error rates and length spectrum (experimental) |
| [`learnerrors_to_dada2rs.R`](pipeline-helpers.md#learnerrors_to_dada2rsr) | R | R `learnErrors()` `.rds` → dada2-rs error model |
| [`track_reads.py`](pipeline-helpers.md#track_readspy) | Python | per-sample read counts across every step |
| [`flag_artifacts.py`](flagging.md) | Python | flag homopolymer, one-indel and template-damage artifacts after chimera removal (experimental) |
| [`examples/import_mia.R`](pipeline-helpers.md#examplesimport_miar) | R | template for loading the final tables into `mia` |

## What is not here

`dev/` holds maintainer tooling — the benchmark harness, the concordance
runners, release and build-config scripts. It is deliberately undocumented on
this site: **everything in `scripts/` is documented, nothing in `dev/` is.**
That split is what keeps this page from drifting into a list of things nobody
outside the repository runs.

The install recipe had encoded half of that rule for a while before it was
written down: it globs `scripts/*.R` and `scripts/*.py`, so the two shell
scripts that used to sit alongside them were never installed anyway. Moving
them to `dev/maintenance/` made the boundary explicit rather than incidental.

## Running them

From a checkout, invoke them directly — that is the form used throughout these
pages:

```bash
Rscript scripts/plot_errors.R err.json errors.pdf
```

`make install` / `just install` also copies them onto `PATH`, namespaced as
`dada2-rs-<name>` with underscores becoming hyphens, so the same call becomes:

```bash
dada2-rs-plot-errors err.json errors.pdf
```

| Script | Installed as |
|---|---|
| `plot_quality_profile.R` | `dada2-rs-plot-quality-profile` |
| `plot_complexity.R` | `dada2-rs-plot-complexity` |
| `plot_expected_error.R` | `dada2-rs-plot-expected-error` |
| `plot_errors.R` | `dada2-rs-plot-errors` |
| `plot_error_iterations.R` | `dada2-rs-plot-error-iterations` |
| `plot_indel_errors.R` | `dada2-rs-plot-indel-errors` |
| `learnerrors_to_dada2rs.R` | `dada2-rs-learnerrors-to-dada2rs` |
| `track_reads.py` | `dada2-rs-track-reads` |
| `flag_artifacts.py` | `dada2-rs-flag-artifacts` |

The published crate **does carry these scripts** — `scripts/` is not in
`Cargo.toml`'s `exclude` list, so all nine ship in the `.crate` tarball. But
`cargo install` only places *binary targets* on `PATH`; it has no mechanism for
data files. So after `cargo install dada2-rs` they exist, unpacked, under
`~/.cargo/registry/src/<index>/dada2-rs-<version>/scripts/` and you invoke them
from there or copy them out. See
[Installation](../installation.md#installing-onto-path).

`examples/import_mia.R` is not installed; it is a template to copy.

## Requirements

| Script | Needs |
|---|---|
| all four plotting scripts | `jsonlite`, `ggplot2`, `optparse` |
| `learnerrors_to_dada2rs.R` | `jsonlite`, `optparse` |
| `track_reads.py`, `flag_artifacts.py` | Python 3, standard library only |
| `examples/import_mia.R` | `mia`, `SummarizedExperiment` (Bioconductor) |

```r
install.packages(c("jsonlite", "ggplot2", "optparse"))
```

The TADA R image (`ghcr.io/hpcbio/tada:r4.6.2-dada2-1.42.0`) has all of these
plus dada2, and is the environment the R references are generated in
([`dev/concordance/README.md`](https://github.com/HPCBio/dada2-rs/blob/main/dev/concordance/README.md#generating-a-reference-in-the-r-image)).

## Conventions

The four plotting scripts share an interface: they take one or more `summary`
or `learn-errors` JSON files and write a PDF.

```bash
Rscript scripts/<script>.R [--out=plot.pdf] [--width=8] [--height=5] input.json ...
Rscript scripts/<script>.R --help
```

All four parse their flags with `optparse`, so each answers `--help` with its
full option list, accepts `--out FILE` as well as `--out=FILE`, and exits
non-zero on an unknown flag or a non-numeric size.

`--aggregate` (on `plot_quality_profile.R` and `plot_complexity.R`) pools every
input into a single panel instead of faceting per file — the equivalent of
passing a vector of files to the R function and setting `aggregate = TRUE`.

## Provenance

The plotting statistics are ports of methods from the DADA2 R package by
Benjamin Callahan — `plotQualityProfile()`, `plotComplexity()`,
`seqComplexity()` and `plotErrors()`, all in `dada2/R/plot-methods.R` and
`dada2/R/filter.R`. Each script's header cites the original and records how
closely it was validated against it. Credit for the methods is his.
