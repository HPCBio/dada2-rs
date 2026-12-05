# justfile — CANONICAL source of project build/dev/deploy tasks for dada2-rs.
#
# This file is authoritative. The Makefile is a hand-maintained portable mirror
# (deployment hosts are guaranteed to have `make`, not `just`). When you change
# a task here, mirror it in the Makefile — `just check-build-sync` (run in CI /
# the pre-commit hook) fails if the two drift apart at the recipe/target level.
#
#   just build                          release binary
#   just build-native                   native-CPU build (non-portable, fastest)
#   PREFIX=/opt/dada2 just install      binary + helper scripts onto PATH
#   just check                          fmt-check + clippy + tests
#   just test --test cli_contract       one test area (args pass to cargo test)
#   FEATURES=wfa just build-native      Cargo features, comma-separated (build, clippy, test)
#
# Note the env-var form for overrides (PREFIX=... DESTDIR=... FEATURES=...): it works
# identically for both `just` and `make`, unlike make's `make install PREFIX=...`
# trailing-arg form which `just` does not accept.
#
# Helper R/Python scripts install namespaced as `dada2-rs-<name>` (e.g.
# scripts/plot_errors.R -> dada2-rs-plot-errors) to avoid PATH collisions.

bin      := "dada2-rs"
prefix   := env_var_or_default("PREFIX", "/usr/local")
destdir  := env_var_or_default("DESTDIR", "")
features := env_var_or_default("FEATURES", "")
feat     := if features != "" { "--features " + features } else { "" }

# list recipes (default)
default:
    @just --list

# release binary
build:
    cargo build --release {{feat}}

# native-CPU build (cluster/in-house; non-portable binary)
build-native:
    RUSTFLAGS="-C target-cpu=native" cargo build --profile release-native {{feat}}

# cross-compile Linux ARM64 (requires `cross`)
build-arm64:
    cross build --release --target aarch64-unknown-linux-gnu {{feat}}

# copy binary + helper scripts onto PATH (scripts made executable)
install: build
    #!/usr/bin/env bash
    set -euo pipefail
    bindir="{{destdir}}{{prefix}}/bin"
    install -d "$bindir"
    install -m 755 target/release/{{bin}} "$bindir/{{bin}}"
    for s in scripts/*.R scripts/*.py; do
        name=$(basename "$s" | sed -E 's/\.(R|py)$//; s/_/-/g')
        echo "install -m 755 $s $bindir/{{bin}}-$name"
        install -m 755 "$s" "$bindir/{{bin}}-$name"
    done

# remove installed binary + helper scripts
uninstall:
    #!/usr/bin/env bash
    set -euo pipefail
    bindir="{{destdir}}{{prefix}}/bin"
    rm -f "$bindir/{{bin}}"
    for s in scripts/*.R scripts/*.py; do
        name=$(basename "$s" | sed -E 's/\.(R|py)$//; s/_/-/g')
        echo "rm -f $bindir/{{bin}}-$name"
        rm -f "$bindir/{{bin}}-$name"
    done

# fmt-check + clippy (warnings as errors) + tests
check: fmt-check clippy test

fmt:
    cargo fmt

fmt-check:
    cargo fmt --check

clippy:
    cargo clippy --all-targets {{feat}} -- -D warnings

# clippy as x86-64 from an arm64 host: lints the AVX2 kernel entries (needs rustup + target)
clippy-x86:
    ./dev/maintenance/clippy-x86.sh

# tests on the test-opt profile; extra args pass through (just test --test cli_contract)
test *args:
    cargo test --profile test-opt {{feat}} {{args}}

# Zensical at the version docs/requirements.txt pins, the one ReadTheDocs uses.
# Override to use your own install: just zensical=zensical docs-build
zensical := "uv run --no-project --with-requirements docs/requirements.txt zensical"

# live-reload docs site (Zensical)
docs-serve:
    {{zensical}} serve

# build static docs site (Zensical)
docs-build:
    {{zensical}} build

clean:
    cargo clean

# publish an NW-only crate to crates.io (strips the WFA git dep; see issue #63).
# Pass --dry-run to verify without uploading: `just publish-crate --dry-run`.
publish-crate *ARGS:
    ./dev/maintenance/publish-crate.sh {{ARGS}}

# fail if justfile recipes and Makefile targets have drifted apart
check-build-sync:
    ./dev/maintenance/check-build-sync.sh
