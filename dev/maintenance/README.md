# Maintenance scripts

Tooling a **maintainer** runs against the repository itself — releases, and
build-config guards. Nothing here is part of a user's analysis.

| Script | What it does |
|---|---|
| `clippy-x86.sh` | runs clippy for an x86-64 target from an arm64 host, so the `cfg(target_arch = "x86_64")` AVX2 kernel entries get linted locally (#336); `just clippy-x86` |
| `check-build-sync.sh` | fails if `justfile` recipes and `Makefile` targets have drifted apart; runs in CI and from `.githooks/pre-commit` |
| `publish-crate.sh` | publishes an NW-only crate to crates.io, temporarily stripping the `wfa` git dependency that crates.io rejects (issue #63); `--package-only` writes the same crate without uploading it, which `release.yml` attaches for Bioconda (#330) |

Each `cd`s to the repository root, so they can be invoked from anywhere; prefer
`just check-build-sync` / `just clippy-x86` / `just publish-crate` (or the `make`
equivalents).

## Release checklist

crates.io freezes the README with each version, and a published version can be
yanked but never replaced, so everything a user reads must be right before step
5.

1. **Release PR** from a `release/vX.Y.Z` branch:
   - set `version` in `Cargo.toml` from `X.Y.Z-dev` to `X.Y.Z`, set it in
     `CITATION.cff`, and refresh `Cargo.lock`
     (`cargo update -p dada2-rs --offline`);
   - rename `## [Unreleased]` in `CHANGELOG.md` to `## [X.Y.Z] - YYYY-MM-DD`
     and update the compare links at the bottom. Use the day you tag; move the
     date if the PR waits.
   - check that every PR merged since the last tag has an entry, or is
     internal only (`dev/`, CI, tests, findings pages). 0.6.0's changelog was
     missing two subcommands until this check. List the merges with
     `git log --merges --oneline vA.B.C..HEAD`.
   - mark **BREAKING**, with its kind, every change to results, output,
     stderr, accepted input, flags or the library API, as in 0.5.0. R-parity
     fixes count: they still change a user's results.
2. **Docs review**, in the same PR:
   - `README.md` against `dada2-rs --help` (subcommands and groups), the
     changelog's headline items, and every relative link (pages under `docs/`
     move);
   - `docs/index.md` and `docs/installation.md` for the same. Move the ghcr
     Docker examples to `X.Y.Z`. The BioContainers section names no version:
     a tag's build hash exists only after Bioconda builds the release, so the
     docs look the newest tag up instead.
3. **Dry run:** `just publish-crate --dry-run` packages and verifies with no
   warnings and leaves the working tree clean. Check the file count against the
   last release; growth usually means a new directory needs an `exclude`:

   ```sh
   curl -sL https://static.crates.io/crates/dada2-rs/dada2-rs-A.B.C.crate \
     | tar tz | grep -cv '/$'
   ```

   Compare it with the dry run's `Packaged N files`; new modules under `src/`
   and `scripts/` are expected.
4. **Tag:** after the PR merges and CI passes on the merge commit,
   `git tag -a vX.Y.Z <merge-sha> -m vX.Y.Z` and push it. The tag runs
   `release.yml` (binaries, and the source crate as `dada2-rs-X.Y.Z.tar.gz`)
   and `docker.yml` (images); confirm both pass and the GitHub Release has its
   tarballs. `release.yml` fails if the tag and `Cargo.toml` versions differ.
   It fills the release body with GitHub's list of every merged PR; replace it
   with a summary (`gh release edit vX.Y.Z --notes-file notes.md`): the
   headline items grouped as New, R parity, Performance and Other, each
   **BREAKING** item labelled, then links to `CHANGELOG.md` at the tag and to
   the `compare/vA.B.C...vX.Y.Z` view.
5. **Publish** from the tag: `git checkout vX.Y.Z`, then `just publish-crate`
   (needs `cargo login`). Check the crates.io page renders the README, and that
   crates.io serves the same file as the release asset:

   ```sh
   gh release download vX.Y.Z -p 'dada2-rs-X.Y.Z.tar.gz.sha256' -O -
   curl -s -A dada2-rs-release-check \
     https://crates.io/api/v1/crates/dada2-rs/X.Y.Z | jq -r .version.checksum
   ```

   crates.io answers 403 with an empty body to curl's default User-Agent, so
   pass `-A`.

   The crate records the commit it was packaged from, so publishing from any
   other commit makes the two differ. The Bioconda build still works then, but
   from a crate that is not the published one.
6. **Bioconda:** review the bot's version-bump PR (see below). Once it merges,
   check that the lookup in `docs/installation.md` → BioContainers returns the
   new `X.Y.Z--<hash>` tag.
7. **Reopen:** add an empty `## [Unreleased]` section and its
   `compare/vX.Y.Z...HEAD` link to `CHANGELOG.md` on `main`, so new entries do
   not land in the released section (v0.2.0 was tagged without this). In the
   same commit, bump `Cargo.toml` to the next version's pre-release (e.g.
   `0.7.0-dev`) and refresh `Cargo.lock`, so builds between releases report
   `0.7.0-dev.g<sha>`, which SemVer orders after `X.Y.Z` (#339). `X.Y.Z-g<sha>`
   would order before the release it follows. `publish-crate.sh` refuses a
   `-dev` version.

## Bioconda version bump

The recipe is `recipes/dada2-rs/` in
[bioconda-recipes](https://github.com/bioconda/bioconda-recipes) (#325). Its
source is the `dada2-rs-X.Y.Z.tar.gz` that `release.yml` attaches to each GitHub
Release: the crates.io crate, renamed, since a `.crate` is a gzipped tarball
already (#330). Bioconda's autobump bot follows GitHub Release assets, but has
no crates.io support. It opens the bump PR on its own and @mentions the
`recipe-maintainers` listed in `meta.yaml`. Check that the PR's CI passes on
linux-64, linux-aarch64 and osx-arm64; the test asserts the exact `--version`
string.

The 0.5.0 recipe still sources `static.crates.io`, so the bot cannot see 0.6.0.
**That bump is by hand**, and moves the recipe over:

1. In a clone of the `HPCBio/bioconda-recipes` fork, sync `master` with
   upstream and branch (`bump-dada2-rs-0.6.0`).
2. In `recipes/dada2-rs/meta.yaml`, set `version`, reset `build: number` to 0,
   and replace `source` (and the comment above it, which describes `.crate`
   unpacking):

   ```yaml
   source:
     url: https://github.com/HPCBio/dada2-rs/releases/download/v{{ version }}/{{ name }}-{{ version }}.tar.gz
     sha256: <first field of dada2-rs-0.6.0.tar.gz.sha256 on the release>
   ```

3. In `build.sh`, delete the `tar -xzf … --strip-components=1` and `rm -f …`
   lines: conda-build unpacks a `.tar.gz` itself and drops its single top
   directory. Delete the `patch -p1` line too, with
   `build-tags-new-build-dir.patch` and `patch` in the build requirements; the
   0.5.0 crate predates that fix (PR #329).
4. `bioconda-utils lint --packages dada2-rs` from the clone's root. To install
   it: `conda create -n bioconda -c conda-forge -c bioconda bioconda-utils`.
5. Push and open the PR.

From 0.6.1 on, the bot opens the PR. If it has not appeared a day after the
release, the same steps by hand (version and sha256 only) still work.

## Why this is not in `scripts/`

`scripts/` is for helpers a **user** runs as part of an analysis — the plotting
scripts, the error-model converter, read tracking — and those are documented on
ReadTheDocs. Keeping the two apart makes that boundary checkable rather than a
convention: **everything in `scripts/` is documented, nothing in `dev/` is**
(issue #193).
