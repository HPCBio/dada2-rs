# Agent Guide — dada2-rs

Guidance for AI agents (Claude Code, Codex, Copilot, Gemini, etc.) working in this repository. 

## What this project is

A Rust port of the [DADA2](https://benjjneb.github.io/dada2/) amplicon sequence denoising algorithm. **Algorithmic fidelity to the R reference is the primary goal.** When behaviour differs from R DADA2, that is a bug unless explicitly documented.

The R source lives at `https://github.com/benjjneb/dada2` (key files: `R/dada.R`, `R/errorModels.R`, `R/chimeras.R`, `R/taxonomy.R`).

## Build and test

```bash
cargo build --release          # binary → target/release/dada2-rs
just test                      # all unit + integration tests (~10 s; test-opt profile)
just test --test cli_contract  # one test area; any cargo test args pass through
cargo clippy --all-targets -- -D warnings   # must be clean before committing
cargo fmt --all -- --check     # must be clean before committing
just clippy-x86                # on arm64: lint x86-only code (AVX2 kernel entries); needs rustup + x86 target
```

The pre-commit hook at `.githooks/pre-commit` runs both checks automatically. Activate it once after cloning:

```bash
git config core.hooksPath .githooks
```

## Repository layout

| Path | Purpose |
|---|---|
| `src/main.rs` | Argument parsing and dispatch only |
| `src/commands/` | One handler per subcommand, grouped by stage (`dada.rs`, `errors.rs`, …); helpers used by more than one group in `common.rs` |
| `src/cli.rs` | Clap structs for every subcommand |
| `src/error_models.rs` | Error rate estimation (loess, noqual, binned, external) |
| `src/dada.rs` | Core denoising algorithm |
| `src/learn_errors.rs` | Error learning (drives `learn-errors` / `errors-from-sample`) |
| `src/merge_pairs.rs` | Paired-end merging |
| `src/filter_trim.rs` | Per-read filtering and trimming |
| `src/summary.rs` | Per-position quality summaries (with full quality histograms) |
| `src/taxonomy.rs` | RDP-style k-mer taxonomic classification |
| `src/remove_bimera.rs` | Chimera detection and removal |
| `src/sequence_table.rs` | Sample × ASV count table construction |
| `src/seqtab_merge.rs` | Merging tables from separate runs (`merge-sequence-tables`) |
| `src/collapse_no_mismatch.rs` | Collapsing length and shift variants (`collapse-no-mismatch`) |
| `scripts/` | Helper scripts: `track_reads.py`, `plot_quality_profile.R` |
| `tests/` | CLI integration tests, one binary per area; shared helpers in `tests/common/mod.rs` |
| `tests/fixtures/` | FASTQ fixtures and the committed error models learned from them |
| `testdata/` | phiX reference genome |
| `build.rs` | Computes `DADA2_RS_VERSION_FULL` (semver + git SHA on non-tag builds + build metadata) |

## JSON output conventions

All subcommand outputs are flat JSON objects tagged with `dada2_rs_command` and `dada2_rs_version` at the top level — **not** a `{"type": ..., "data": ...}` envelope. This is produced by the `Tagged<T>` wrapper with `#[serde(flatten)]` in `src/misc.rs`. Scripts and tests must not assume an envelope.

## Versioning

`DADA2_RS_VERSION_FULL` is computed in `build.rs`:
- Tagged release (`vX.Y.Z`) → `X.Y.Z`
- Any other commit → `X.Y.Z-g<8-char SHA>`, or `X.Y.Z-dev.g<SHA>` between releases, when `Cargo.toml` carries the next version as `X.Y.Z-dev` (see `dev/maintenance/README.md`). The `g` keeps an all-digit SHA valid SemVer (#339).
- Docker / CI builds inject it via the `DADA2_RS_VERSION_FULL` environment variable so that `.git` is not required inside the container
- Every build, tagged release or not, then gets SemVer build metadata for its non-default options (one `+`, dot-separated identifiers, formatter in `src/build_meta.rs`): `rmath-ppois`, `wfa`, `cpu-<target-cpu>`, `profile-<profile>` unless `release`/`debug`. Two binaries of one release can time 2x apart, so the build is recorded even on releases (#339). A default `cargo build --release` of a tag is bare `X.Y.Z`.

## Code conventions

- Follow standard Rust idioms. Run `cargo fmt` before committing.
- Comments explain *why*, not *what*. Avoid restating what the code already says.
- Do not add error handling for cases that cannot happen inside Rust-controlled code. Validate only at system boundaries (CLI input, external file I/O, external process output).
- Do not introduce abstractions speculatively. Three similar blocks are preferable to a premature helper that obscures intent.
- Algorithmic code that mirrors R or C++ DADA2 should cite the corresponding R function in a short doc comment.

## CLI help text and documentation

The in-line help is a **reference card, not a manual** (issue #168). Detailed
prose lives on ReadTheDocs, under `docs/commands/<subcommand>.md`.

- **One line per flag.** A `///` doc comment on a clap field should fit on a
  single rendered line. If a flag needs a caveat, a rationale, a table, or a
  worked example, that belongs on the subcommand's docs page — move it there
  rather than growing the doc comment.
- **State the R equivalent, not the R history.** `(R OMEGA_A)` is worth a line;
  a paragraph on why R chose that default is not.
- **Group every flag under a heading.** Use the `H_*` constants at the top of
  `src/cli.rs` — never a bare string literal, and never a new heading without
  first checking whether an existing one fits. The set is deliberately closed;
  see `docs/commands/index.md` for what each heading means.
- **Order the headings consistently:** Input, Error model, Denoising,
  Pseudo-pooling, Alignment, Screening, then the subcommand-specific ones
  (Trimming, Filtering, Primers, Merging, Chimera, Classification, Metrics,
  Pooling regime, Evaluation), then Performance, Output, Diagnostics and
  Experimental.
  Clap orders groups by the first field that declares them, so declare the
  fields in that order.
- **Declare shared flags once.** Denoising flags live in the flattened groups
  in `src/cli.rs`: `DadaDenoiseArgs` (`dada`, `dada-pooled`, `dada-pseudo`),
  `LearnDenoiseArgs`, `ErrModelFitArgs` and `LearnDiagArgs` (`learn-errors`,
  `errors-from-sample`), and `ExperimentalArgs` (all five). Add a flag to its
  group, not to each subcommand. A group is flattened in where its first
  heading falls, so check `--help` ordering after moving one.
- **Point at the docs.** Every subcommand carries
  `after_help = docs_link!("<page>")`. Add the page in the same change, and add
  it to the `nav:` block in `mkdocs.yml`.
- **Group every subcommand.** The top-level `--help` lists subcommands under
  `COMMAND_GROUPS` in `src/cli.rs` (Workflow, Quality control, Export,
  Diagnostics). Add a new subcommand there; a test fails if you do not.
- **Link the companions.** Before a docs page is done, check `scripts/` and
  `examples/` for a file that serves the same subcommand, and name the R
  function it mirrors. Three pages were missing one: `learnerrors_to_dada2rs.R`
  appeared in no page at all, `summary` named neither `plotQualityProfile()` nor
  its plotting script, and the minimizer findings page never cited the PRs that
  built it. In each case the provenance was sitting in the source header the
  whole time and the page a user reads did not carry it.
- **`Experimental` beats the topical heading.** An unstable flag goes under
  `H_EXP` even when it is an alignment or screening knob, so the stability
  boundary is visible in one block.
- Flags under `Performance` and `Diagnostics` must not change results. If a
  flag does change results, it does not belong under either heading.

When you condense a doc comment, the prose you remove is not deleted — it moves
to the docs page. Check any claim you carry across: several long help strings
referenced flags and defaults that had since changed.

## Verbose output vs metrics

Two separate surfaces, and the split is deliberate (issue #162):

- **`--verbose` is the run's shape and results**: CPU allocation, alignment
  backend, active tuning gates, resident footprint, the index decision, a
  phase-times one-liner, per-cluster progress, warnings, and what was written.
  It answers "how big is this run and is it configured sanely".
- **`--metrics-json` is every measured number**: compare attribution and split,
  map parallel efficiency, shuffle phases, bud redundancy, p-update churn, and
  the optimisation projections. Tooling parses this, never stderr.

Do not add a multi-line measurement table to `--verbose`. Add the field to
`src/metrics.rs` instead, and if a one-line summary genuinely helps an
interactive run, make it one line.

**Measurement is gated by `DadaParams::measure`, not `verbose`.** They are
different switches: `MeasureLevel::Attribution` costs 2-4 `Instant::now()` calls
per comparison, so it must never be turned on by a printing flag alone. When
you touch a `verbose: bool` parameter, check whether it drives a *print* or a
*measurement* — `b_compare`'s drives a print, and conflating the two was a real
regression. `resolve_measure_level` takes no `verbose` argument (#236): until
then `--verbose` implied attribution, and a `verbose`-gated block ran the
screen-occupancy pass over every raw's k-mers. Keep `verbose` blocks to
printing; the resident-footprint walk (one read of each raw's lengths) is the
only computation left in one.

`dev/check_metrics_superset.py` gates removing any prose line: it maps each
topic to the JSON path that must carry it and exits non-zero when one has no
home.

## Prose style

Applies to **written artifacts** — help text, docs pages, code comments, commit
messages (issue #164).

**Not** to conversation with the user. Terseness that suits a doc comment makes
a poor answer to a question, and an agent that applies these rules to its own
replies will under-explain. Judge dialog on whether it answered, not on length.

- Lead with the outcome, then the detail. Key findings go at the top of a docs
  page, not after the methodology.
- Prefer one accurate sentence to three hedged ones. Cut restatement.
- Do not narrate the process ("we then tried", "it turns out") in reference
  material. Say what is true.
- Cite evidence by link, not by summary-of-a-summary: link the findings page or
  the issue rather than re-deriving its argument inline.
- Do not let a hard-wrapped Markdown line begin with `#` — an issue reference
  wrapped to the start of a line renders as a heading.

### Code comments

Default to one or two lines. A comment earns more only when it records
something the code cannot show: why an alternative was rejected, or what a
constant was measured to be.

- **Point, don't re-explain.** If an issue or a `docs/findings/` page holds the
  reasoning, cite it and stop. Half the long comment blocks in `src/` already
  carry such a reference and can be cut to it (survey on #179).
- **Never delete a falsification record without giving it a home first.**
  `cluster.rs`'s "32 was ~7% faster; 16 and 8 were not" and `minimizers.rs`'s
  account of three closed-form scores that broke are not descriptions — they
  are the reason nobody re-derives a formula that already failed. If such a
  comment is too long, write the findings page, then cite it.
- **Leave structured reference alone.** An ordered list of filter precedence or
  a table of parameter defaults is already dense; prose-compressing it makes it
  worse.
- A module header (`//!`) says what the module is for and what it mirrors in R.
  It is not the place for benchmark history.

`src/cli.rs` is the model: 31.5% comment, zero blocks over ten lines.

### Commit messages

Subject line, then a body that says what changed and why. The median body in
this repo is **12 lines** — treat that as the ceiling, not the average.

Rationale, measurements and alternatives-considered belong in the PR body or
the issue, where they are linked, searchable and read once. A commit message is
read in `git log`, where a thirty-line essay buries the twenty commits around
it. Cite the issue instead (issue #167).

## Testing guidance

- The external-process tests in `error_models::tests` create temp directories using a global `AtomicU64` counter (not timestamps) to guarantee uniqueness across parallel test threads. Follow the same pattern when writing tests that involve temp files.
- When adding a new subcommand or changing output shape, add or update the integration test in the `tests/` file for that area, or the relevant module's `#[cfg(test)]` block. Use `tests/common/mod.rs` rather than copying helpers into a new file.
- Integration tests load the committed error model (`common::err_model()`) instead of running `learn-errors`. A change that alters `learn-errors` output fails `tests/err_fixtures.rs`; regenerate with `DADA2RS_BLESS=1 just test --test err_fixtures` and commit the new fixtures with the change.
- `tests/errfun_r.rs` pins `noqual` and `binned-qual` to R DADA2's output, bit for bit. These fixtures are never re-blessed from our output: a failure there means the arithmetic changed, so match R again or regenerate from R with `dev/write_errfun_fixture.R` on arm64 R.
- Run tests on the `test-opt` profile (`just test`, or `cargo test --profile test-opt`), as CI does. Plain `cargo test` is correct but ~15× slower, because the integration tests run the real binary unoptimised. Do not use `--release` for tests: it disables the `debug_assert` cross-checks in `cluster.rs` that several tests rely on.
- While iterating, run the area you touched (`just test --test shuffle_equivalence`, or a name filter such as `just test pseudo`); run the full suite before opening a PR.
- Run tests with the default parallelism; tests must not share mutable global state.

## Docker

```bash
# Local build (version injected at build time):
docker build \
  --build-arg DADA2_RS_VERSION_FULL=$(grep -m1 '^version = ' Cargo.toml | cut -d'"' -f2)-local \
  -t dada2-rs:dev .
```

CI builds (`.github/workflows/docker.yml`) compute the version from `GITHUB_REF` and inject it automatically.

## What to avoid

- Do not change numerical outputs of the denoising, error-model, or chimera-removal code without first verifying that the change matches R DADA2's output on the MiSeq SOP test data.
- Do not remove the `map` field from `DadaOutput` / `DadaPooled` output — it is always emitted and consumed by downstream tools.
- Do not add `--show-map` or similar flags to re-enable suppressed output; the map is unconditional.
- Do not alter the flat JSON output shape; downstream scripts (`track_reads.py`, `plot_quality_profile.R`) depend on it.
