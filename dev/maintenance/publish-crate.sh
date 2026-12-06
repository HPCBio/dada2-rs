#!/usr/bin/env bash
# publish-crate.sh — publish dada2-rs to crates.io as a Needleman-Wunsch-only crate.
#
# The experimental WFA backend depends on `wfa2lib-rs` via a *git* dependency,
# which crates.io rejects outright (issue #63). This script temporarily strips
# that git dependency and its off-by-default `wfa` feature from Cargo.toml, runs
# `cargo publish`, then restores the original manifest. The published crate is
# therefore NW-only; WFA stays a source-checkout developer build
# (`cargo build --features wfa`).
#
# Usage:
#   dev/maintenance/publish-crate.sh --dry-run       # verify packaging without uploading
#   dev/maintenance/publish-crate.sh                 # real publish (needs `cargo login`)
#   dev/maintenance/publish-crate.sh --package-only  # write target/package/dada2-rs-X.Y.Z.crate
#
# `--package-only` must come first; it runs `cargo package` instead of
# `cargo publish`. `release.yml` uses it to attach the crate to the GitHub
# Release as the Bioconda source (#330). Packaging is reproducible, so that asset
# is byte-identical to the crate crates.io serves.
#
# Any other arguments are passed straight through to `cargo publish` (or
# `cargo package`).
set -euo pipefail
cd "$(dirname "$0")/../.."

MANIFEST="Cargo.toml"

CARGO_CMD=publish
if [ "${1:-}" = "--package-only" ]; then
    CARGO_CMD=package
    shift
fi

# Between releases Cargo.toml carries the next version as `X.Y.Z-dev`; only the
# release PR's bump to bare `X.Y.Z` is publishable.
VERSION="$(grep -m1 '^version = ' "$MANIFEST" | cut -d'"' -f2)"
case "$VERSION" in
    *-*) echo "ERROR: Cargo.toml version is $VERSION; publish only a release version (X.Y.Z)." >&2
         exit 1 ;;
esac

LOCKFILE="Cargo.lock"
BACKUP="$(mktemp)"
LOCK_BACKUP="$(mktemp)"

# Restore the lockfile too: packaging re-resolves against the stripped manifest
# and drops the wfa2lib-rs entries from Cargo.lock.
restore() {
    if [ -f "$BACKUP" ]; then
        cp "$BACKUP" "$MANIFEST"
        rm -f "$BACKUP"
        echo "==> Restored original $MANIFEST"
    fi
    if [ -f "$LOCK_BACKUP" ]; then
        cp "$LOCK_BACKUP" "$LOCKFILE"
        rm -f "$LOCK_BACKUP"
        echo "==> Restored original $LOCKFILE"
    fi
}
trap restore EXIT
cp "$MANIFEST" "$BACKUP"
cp "$LOCKFILE" "$LOCK_BACKUP"

echo "==> Stripping the experimental WFA git dependency + feature, and the rmath-ppois diagnostic feature"
python3 - "$MANIFEST" <<'PY'
import re, sys
path = sys.argv[1]
s = open(path).read()
before = s
# Remove the git `wfa2lib-rs` dependency line...
s = re.sub(r'(?m)^wfa2lib-rs\s*=.*\n', '', s)
# ...and the off-by-default `wfa` feature that referenced it.
s = re.sub(r'(?m)^wfa\s*=\s*\[.*\]\s*\n', '', s)
if s == before:
    sys.exit("ERROR: expected WFA dependency/feature lines were not found; "
             "manifest layout may have changed — update publish-crate.sh.")
# The `rmath-ppois` diagnostic feature links R's libR (#277). The published
# crate must never depend on R, even under --all-features.
after_wfa = s
s = re.sub(r'(?m)^rmath-ppois\s*=\s*\[.*\]\s*\n', '', s)
if s == after_wfa:
    sys.exit("ERROR: expected the rmath-ppois feature line was not found; "
             "manifest layout may have changed — update publish-crate.sh.")
# `/examples` and `/tests` are excluded from the package, so cargo's target
# auto-discovery would warn once per example and test. The published crate
# ships neither; tests run from a source checkout.
s = re.sub(r'(?m)^(\[package\]\n)', r'\1autoexamples = false\nautotests = false\n', s, count=1)
open(path, "w").write(s)
PY

echo "==> cargo $CARGO_CMD --allow-dirty $*"
# --allow-dirty because we have just edited Cargo.toml in place (and callers may
# publish with other working-tree changes present).
cargo "$CARGO_CMD" --allow-dirty "$@"
