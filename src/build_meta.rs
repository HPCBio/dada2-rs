//! The version string's commit and build metadata (#339), kept valid SemVer.
//!
//! Shared by `build.rs` (via `#[path]`) and the crate's tests, so it must stay
//! dependency-free.

/// One SemVer build identifier: `[0-9A-Za-z-]`, anything else mapped to `-`
/// (so `x86-64-v3` stays as is and a stray `=` or `.` cannot split it).
fn identifier(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' {
                c
            } else {
                '-'
            }
        })
        .collect()
}

/// Build identifiers for a binary: bare names for the diagnostic features,
/// then `cpu-<name>` and `profile-<name>`, labeled because `native` and
/// `release-native` would otherwise read as the same thing twice.
pub fn build_identifiers(
    features: &[&str],
    target_cpu: Option<&str>,
    profile: Option<&str>,
) -> Vec<String> {
    let mut ids: Vec<String> = features.iter().map(|f| identifier(f)).collect();
    if let Some(cpu) = target_cpu {
        ids.push(format!("cpu-{}", identifier(cpu)));
    }
    if let Some(p) = profile.filter(|p| *p != "release" && *p != "debug") {
        ids.push(format!("profile-{}", identifier(p)));
    }
    ids
}

/// `version` with the commit appended as a pre-release identifier
/// `g<sha>`. The `g` (as in `git describe`) keeps an all-digit SHA from being
/// a numeric identifier, which SemVer forbids to have a leading zero. On a
/// `-dev` version the commit extends the pre-release (`0.6.0-dev.g<sha>`), so
/// a build between releases sorts after the last release and before the next.
pub fn with_commit(version: &str, sha: &str) -> String {
    if sha.is_empty() {
        return version.to_string();
    }
    let sep = if version.contains('-') { '.' } else { '-' };
    format!("{version}{sep}g{sha}")
}

/// `version` with `ids` appended as SemVer build metadata: one `+`, then
/// dot-separated identifiers. If `version` (e.g. an injected one) already has
/// metadata, the identifiers extend it rather than adding a second `+`.
pub fn with_build_metadata(version: &str, ids: &[String]) -> String {
    if ids.is_empty() {
        return version.to_string();
    }
    let sep = if version.contains('+') { '.' } else { '+' };
    format!("{version}{sep}{}", ids.join("."))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn valid_ident(id: &str) -> bool {
        !id.is_empty() && id.chars().all(|c| c.is_ascii_alphanumeric() || c == '-')
    }

    /// A numeric identifier: digits, and no leading zero unless it is `0`.
    fn valid_number(n: &str) -> bool {
        !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()) && (n == "0" || !n.starts_with('0'))
    }

    /// SemVer 2.0: `MAJOR.MINOR.PATCH`, an optional `-` pre-release whose
    /// all-digit identifiers have no leading zero, then optional `+` build
    /// metadata, all identifiers dot-separated `[0-9A-Za-z-]+`.
    fn valid_semver(v: &str) -> bool {
        let (rest, meta) = match v.split_once('+') {
            Some((r, m)) => (r, Some(m)),
            None => (v, None),
        };
        let (core, pre) = match rest.split_once('-') {
            Some((c, p)) => (c, Some(p)),
            None => (rest, None),
        };
        let core: Vec<&str> = core.split('.').collect();
        core.len() == 3
            && core.iter().all(|n| valid_number(n))
            && pre.is_none_or(|p| {
                p.split('.').all(|id| {
                    valid_ident(id) && (!id.chars().all(|c| c.is_ascii_digit()) || valid_number(id))
                })
            })
            && meta.is_none_or(|m| m.split('.').all(valid_ident))
    }

    #[test]
    fn validator_rejects_the_old_formats() {
        assert!(!valid_semver("0.5.0-136752f5+native+release-native"));
        assert!(!valid_semver("0.5.0+cpu=x86-64-v3+release-native"));
        assert!(!valid_semver("0.5.0+cpu-native..profile-x"));
        // An all-digit SHA with a leading zero, as `-<sha>` could produce.
        assert!(!valid_semver("0.5.0-01234567"));
        assert!(valid_semver("0.5.0-g01234567"));
    }

    #[test]
    fn commit_is_g_prefixed() {
        assert_eq!(with_commit("0.5.0", "01234567"), "0.5.0-g01234567");
        assert_eq!(with_commit("0.5.0", ""), "0.5.0");
    }

    #[test]
    fn commit_extends_a_dev_prerelease() {
        let v = with_commit("0.6.0-dev", "01234567");
        assert_eq!(v, "0.6.0-dev.g01234567");
        assert!(valid_semver(&v));
    }

    fn ids(f: &[&str], cpu: Option<&str>, p: Option<&str>) -> Vec<String> {
        build_identifiers(f, cpu, p)
    }

    #[test]
    fn default_build_has_no_metadata() {
        assert_eq!(
            with_build_metadata("0.5.0", &ids(&[], None, Some("release"))),
            "0.5.0"
        );
        assert_eq!(
            with_build_metadata("0.6.0-dev.g136752f5", &ids(&[], None, Some("debug"))),
            "0.6.0-dev.g136752f5"
        );
        assert_eq!(with_build_metadata("0.5.0", &ids(&[], None, None)), "0.5.0");
    }

    #[test]
    fn native_build_is_labeled_and_valid() {
        let v = with_build_metadata(
            "0.6.0-dev.g136752f5",
            &ids(&[], Some("native"), Some("release-native")),
        );
        assert_eq!(v, "0.6.0-dev.g136752f5+cpu-native.profile-release-native");
        assert!(valid_semver(&v));
    }

    #[test]
    fn release_workflow_build_is_valid() {
        // release.yml: tag-injected X.Y.Z, x86-64-v3, release-native profile.
        let v = with_build_metadata(
            "0.6.0",
            &ids(&[], Some("x86-64-v3"), Some("release-native")),
        );
        assert_eq!(v, "0.6.0+cpu-x86-64-v3.profile-release-native");
        assert!(valid_semver(&v));
    }

    #[test]
    fn every_tag_at_once_is_valid() {
        let v = with_build_metadata(
            "0.6.0-dev.g136752f5",
            &ids(
                &["rmath-ppois", "wfa"],
                Some("native"),
                Some("release-native"),
            ),
        );
        assert_eq!(
            v,
            "0.6.0-dev.g136752f5+rmath-ppois.wfa.cpu-native.profile-release-native"
        );
        assert!(valid_semver(&v));
    }

    #[test]
    fn invalid_characters_are_mapped() {
        let v = with_build_metadata("0.6.0", &ids(&[], Some("x86=64.v3"), Some("my_prof")));
        assert_eq!(v, "0.6.0+cpu-x86-64-v3.profile-my-prof");
        assert!(valid_semver(&v));
    }

    #[test]
    fn injected_metadata_is_extended_not_doubled() {
        let v = with_build_metadata("0.6.0+ci", &ids(&[], Some("native"), None));
        assert_eq!(v, "0.6.0+ci.cpu-native");
        assert!(valid_semver(&v));
    }

    #[test]
    fn embedded_version_is_valid_semver() {
        let v = crate::misc::DADA2_RS_VERSION;
        assert!(valid_semver(v), "not SemVer: {v}");
    }
}
