# Contributing to dada2-rs

Thank you for your interest in contributing! This project is an experimental Rust port of the [DADA2](https://benjjneb.github.io/dada2/) amplicon sequence denoising algorithm.

## Prerequisites

- A recent stable Rust toolchain ([rustup.rs](https://rustup.rs))
- Familiarity with the DADA2 algorithm is helpful; the original paper and the R source at [benjjneb/dada2](https://github.com/benjjneb/dada2) are the primary references

## Getting started

```bash
git clone https://github.com/HPCBio/dada2-rs
cd dada2-rs
cargo build --release
cargo test --profile test-opt   # or `just test`
```

Tests run on the `test-opt` profile: release optimisation with debug assertions
on. Plain `cargo test` works but is ~15× slower, and `--release` skips the
debug-assertion cross-checks some tests depend on.

The documentation site builds with [Zensical](https://zensical.org) through
[uv](https://docs.astral.sh/uv/): `just docs-serve` (or `make docs-serve`)
serves it with live reload, and `just docs-build` writes it to `site/`. uv
installs the version `docs/requirements.txt` pins, the one ReadTheDocs uses, so
there is nothing to install by hand.

## How to contribute

1. **Open an issue first** for any non-trivial change so we can discuss the approach before you invest time implementing it.
2. Fork the repository and create a branch from `main`.
3. Make your changes, keeping commits focused and the commit messages descriptive.
4. Run `just check` (or `cargo test --profile test-opt` and `cargo clippy --all-targets -- -D warnings`) before submitting.
5. Open a pull request against `main` with a clear description of what changed and why.

## Experimental WFA backend (developer builds)

The experimental wavefront-alignment backend is gated behind an off-by-default
`wfa` Cargo feature because it depends on `wfa2lib-rs` via a git dependency,
which cannot ship on crates.io (see [issue #63](https://github.com/HPCBio/dada2-rs/issues/63)).
Build and test it from a source checkout with:

```bash
cargo build --features wfa
cargo test  --features wfa --profile test-opt
FEATURES=wfa just check   # or make check: fmt-check, clippy and tests with the feature
```

The default (feature-off) build is Needleman-Wunsch only and must keep compiling
and passing its tests; the WFA code paths, statics, and tests in `src/nwalign.rs`
are all behind `#[cfg(feature = "wfa")]`. When touching alignment code, run the
test suite **both** with and without `--features wfa`.

To iterate against a local `wfa2lib-rs` fork rather than the pinned git SHA,
uncomment the `[patch]` override noted in `Cargo.toml` and point it at your
checkout.

## Algorithmic fidelity

The primary goal of this project is a faithful port of R DADA2. When in doubt, behaviour should match the R reference implementation. If you find a divergence, please open an issue with a minimal reproducible example — per-raw p-value traces (via `DADA2_TRACE_PVAL`) are often useful for narrowing down where the outputs diverge.

## Code style

Follow standard Rust idioms (`cargo fmt`, `cargo clippy`). Comments should explain *why* something is done, not *what* — especially where the code mirrors a non-obvious algorithmic choice from the R or C++ source.

### Local pre-commit checks

A pre-commit hook script lives in `.githooks/pre-commit`. It runs `cargo fmt --all -- --check` and `cargo clippy -- -D warnings` before each commit, matching the CI lint job. Activate it once after cloning:

```bash
git config core.hooksPath .githooks
```

## Reporting bugs

Please open a GitHub issue with:
- The command you ran
- The dada2-rs version (`dada2-rs --version`)
- A minimal input that reproduces the problem (a small FASTQ excerpt is ideal)
- Expected vs. observed output

## License

By contributing you agree that your contributions will be licensed under the GNU Lesser General Public License v3 (LGPL-3.0-only), the same license as the original DADA2 project.
