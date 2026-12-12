# Building & installing

## Bioconda

```bash
conda install -c conda-forge -c bioconda dada2-rs
```

Packages exist for Linux (x86-64, aarch64) and macOS (Intel, Apple Silicon).
The package is a portable build: it runs on any CPU of its platform. On x86-64
it picks AVX2 builds of the alignment kernels at runtime when the CPU has AVX2
([#336](https://github.com/HPCBio/dada2-rs/issues/336)). The rest of the code
stays baseline, so a [native build](#native-release-recommended-for-production-runs)
or the release binaries, which target x86-64-v3 (AVX2), can still be somewhat
faster. It holds the binary
only: no experimental WFA backend, and none of the helper R/Python scripts,
which `make install` from a source checkout provides.

## Prerequisites

A recent stable Rust toolchain. The easiest way to get one is
[rustup.rs](https://rustup.rs):

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

## Build from source

### Standard release

Portable and reproducible across machines — use this when others should be able
to rebuild and match your binary. On x86-64 the alignment kernels still use AVX2
when the CPU has it: they are built both ways and one is picked at runtime. The
profile uses thin LTO and a single codegen unit, so a clean build takes about
twice as long as Cargo's default; the single-pair alignment kernel runs 1.2–1.65×
faster for it.

```bash
cargo build --release
# binary at target/release/dada2-rs
```

### Native release (recommended for production runs)

Built with `-C target-cpu=native` via the `release-native` profile, so LLVM uses
every instruction-set extension the build host supports (AVX2/AVX-512 on x86-64,
the full NEON feature set on Apple Silicon). On the cluster's Zen 3 node the
alignment kernels ran no faster this way than in a standard release build
([#336](https://github.com/HPCBio/dada2-rs/issues/336)); the rest of the code,
such as the k-mer screen, can still gain.

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --profile release-native
# binary at target/release-native/dada2-rs
```

!!! warning "Portability trade-off"
    A `release-native` binary only runs on CPUs at or above the build host's
    microarchitecture. Build it on (or for) the machine you will run it on. For
    a portable artifact, use the standard `release` build.

### Developer build: experimental WFA backend

The optional [wavefront-alignment (WFA)](parameters.md#experimental-wfa-alignment-backend)
backend is **not part of the default build or the published crate**. It depends
on `wfa2lib-rs` via a git dependency, which [crates.io does not accept](https://github.com/HPCBio/dada2-rs/issues/63),
so it is gated behind an off-by-default `wfa` Cargo feature and is only available
when building from a source checkout:

```bash
cargo build --release --features wfa
FEATURES=wfa just build-native   # or make build-native: the same, native-CPU
```

!!! note "Caveats"
    - Requires **Rust 1.91+** (the WFA dependency's MSRV); the default build
      targets a lower MSRV.
    - Not available via `cargo install` / the crates.io release — it is a
      source-checkout developer build only.
    - Without this feature, selecting `--align-backend wfa2` errors at runtime
      rather than silently falling back to Needleman-Wunsch.

For iterating on a local `wfa2lib-rs` fork, uncomment the `[patch]` override in
`Cargo.toml` (see [CONTRIBUTING.md](https://github.com/HPCBio/dada2-rs/blob/main/CONTRIBUTING.md)).

## Task runners (`just` / `make`)

Common build, test, and install tasks are wrapped by a `justfile` and an
equivalent `Makefile`. The `justfile` is the canonical source; the `Makefile`
is a portable mirror for hosts that have `make` but not `just`. Recipe and
target names match (a CI check enforces this), so use whichever you have:

```bash
just build         # or: make build         → release binary
just build-native  # or: make build-native  → native-CPU build
just check         # or: make check         → fmt-check + clippy + tests
just --list        # or: make help          → list available tasks
```

`FEATURES` adds Cargo features to the build, `clippy` and `test` tasks, comma-separated
(`FEATURES=wfa just build-native`).

### Installing onto PATH

`install` copies the binary plus the user-facing helper scripts (the R plotting
scripts and a couple of Python utilities) into `$PREFIX/bin`. Helper scripts are
made executable and namespaced as `dada2-rs-<name>` to avoid PATH collisions —
for example `scripts/plot_errors.R` installs as `dada2-rs-plot-errors`. See
[Helper scripts](scripts/index.md) for what each one does.

```bash
PREFIX=/usr/local make install        # or: PREFIX=/usr/local just install
```

Overrides use the **env-var form** (`PREFIX=...`, `DESTDIR=...`), which behaves
identically for both `just` and `make`. `DESTDIR` supports staged installs for
packaging:

```bash
DESTDIR=/tmp/stage PREFIX=/usr make install   # installs into /tmp/stage/usr/bin
```

Development/benchmarking scripts live under `dev/` and are intentionally **not**
installed. To remove an installation, use `make uninstall` (same `PREFIX`).

## Docker

Images are published to `ghcr.io/hpcbio/dada2-rs` in two variants: a portable
build that runs on any x86-64 CPU, and an `-opt` build for x86-64-v3 (AVX2,
roughly 2013 and later) that is faster.

| Tag | Image |
|---|---|
| `X.Y.Z`, e.g. `0.6.0` | that release |
| `X.Y`, e.g. `0.6` | newest release in that series |
| `latest` | newest release |
| `main` | tip of the `main` branch, unreleased |

Each tag has an `-opt` twin (`0.6.0-opt`, `latest-opt`, `main-opt`). Pin
`X.Y.Z` for reproducible runs.

```bash
docker pull ghcr.io/hpcbio/dada2-rs:0.6.0
docker run --rm -v "$PWD":/data -w /data ghcr.io/hpcbio/dada2-rs:0.6.0 --help
```

The image's entrypoint is `dada2-rs`, so arguments go straight to it.

### BioContainers (Docker and Singularity)

[BioContainers](https://biocontainers.pro) builds images from the
[Bioconda](#bioconda) package, so they share its portable build. Use them where
the Bioconda build is what you want, as on Galaxy or with Singularity; for the
newest release without looking up a tag, use the [ghcr images](#docker) above.

A tag pairs the version with a build hash, such as `0.5.0--hfa8f182_0`, and
there is no `latest`, so a pull without a tag fails. A new version appears a
day or more after its release, once Bioconda has built it. To get the newest
tag (needs `jq`):

```bash
TAG=$(curl -s 'https://quay.io/api/v1/repository/biocontainers/dada2-rs/tag/?onlyActiveTags=true' \
  | jq -r '.tags | max_by(.start_ts) | .name')
docker pull quay.io/biocontainers/dada2-rs:$TAG
singularity pull https://depot.galaxyproject.org/singularity/dada2-rs:$TAG
```

All tags are listed on
[quay.io](https://quay.io/repository/biocontainers/dada2-rs?tab=tags); pin one
for reproducible runs.

## Verify

```bash
target/release/dada2-rs --help
target/release/dada2-rs --version
```

You should see the list of [subcommands](index.md#whats-implemented). Run
`dada2-rs <subcommand> --help` for the full parameter set of any step.

The version is `<next release>-dev.g<commit>` for a build between releases
(e.g. `0.6.0-dev.g136752f5`), followed by SemVer build metadata naming each
non-default build option, so outputs record how their binary was built: `wfa`
(the experimental WFA backend), `cpu-<name>` (an explicit `-C target-cpu`), and
`profile-<name>` when the Cargo profile is not `release`, e.g.
`0.6.0-dev.g136752f5+wfa.cpu-native.profile-release-native`. Release binaries
carry it too, e.g. `0.6.0+cpu-x86-64-v3.profile-release-native` on Linux x86-64.
A default `cargo build --release` carries none.

## Next steps

- [Illumina MiSeq walkthrough](walkthroughs/walkthrough-illumina.md)
- [PacBio HiFi walkthrough](walkthroughs/walkthrough-pacbio.md)
- Binned quality walkthroughs - [Illumina](walkthroughs/walkthrough-illumina-binned.md) and [PacBio](walkthroughs/walkthrough-pacbio-binned.md)
- [Performance & Benchmarking](benchmarking.md)
