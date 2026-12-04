//! SemVer build metadata for the version string (#339).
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

    /// SemVer 2.0 build metadata: non-empty dot-separated `[0-9A-Za-z-]+`.
    fn valid_metadata(meta: &str) -> bool {
        meta.split('.')
            .all(|id| !id.is_empty() && id.chars().all(|c| c.is_ascii_alphanumeric() || c == '-'))
    }

    /// At most one `+`, and what follows it is valid build metadata.
    fn valid_build_suffix(v: &str) -> bool {
        match v.split_once('+') {
            None => true,
            Some((_, meta)) => !meta.contains('+') && valid_metadata(meta),
        }
    }

    #[test]
    fn validator_rejects_the_old_format() {
        assert!(!valid_build_suffix("0.5.0-136752f5+native+release-native"));
        assert!(!valid_build_suffix("0.5.0+cpu=x86-64-v3+release-native"));
        assert!(!valid_build_suffix("0.5.0+cpu-native..profile-x"));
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
            with_build_metadata("0.5.0-136752f5", &ids(&[], None, Some("debug"))),
            "0.5.0-136752f5"
        );
        assert_eq!(with_build_metadata("0.5.0", &ids(&[], None, None)), "0.5.0");
    }

    #[test]
    fn native_build_is_labeled_and_valid() {
        let v = with_build_metadata(
            "0.5.0-136752f5",
            &ids(&[], Some("native"), Some("release-native")),
        );
        assert_eq!(v, "0.5.0-136752f5+cpu-native.profile-release-native");
        assert!(valid_build_suffix(&v));
    }

    #[test]
    fn release_workflow_build_is_valid() {
        // release.yml: tag-injected X.Y.Z, x86-64-v3, release-native profile.
        let v = with_build_metadata(
            "0.5.0",
            &ids(&[], Some("x86-64-v3"), Some("release-native")),
        );
        assert_eq!(v, "0.5.0+cpu-x86-64-v3.profile-release-native");
        assert!(valid_build_suffix(&v));
    }

    #[test]
    fn every_tag_at_once_is_valid() {
        let v = with_build_metadata(
            "0.5.0-136752f5",
            &ids(
                &["rmath-ppois", "wfa"],
                Some("native"),
                Some("release-native"),
            ),
        );
        assert_eq!(
            v,
            "0.5.0-136752f5+rmath-ppois.wfa.cpu-native.profile-release-native"
        );
        assert!(valid_build_suffix(&v));
    }

    #[test]
    fn invalid_characters_are_mapped() {
        let v = with_build_metadata("0.5.0", &ids(&[], Some("x86=64.v3"), Some("my_prof")));
        assert_eq!(v, "0.5.0+cpu-x86-64-v3.profile-my-prof");
        assert!(valid_build_suffix(&v));
    }

    #[test]
    fn injected_metadata_is_extended_not_doubled() {
        let v = with_build_metadata("0.5.0+ci", &ids(&[], Some("native"), None));
        assert_eq!(v, "0.5.0+ci.cpu-native");
        assert!(valid_build_suffix(&v));
    }

    #[test]
    fn embedded_version_has_valid_build_metadata() {
        let v = crate::misc::DADA2_RS_VERSION;
        assert!(valid_build_suffix(v), "not SemVer build metadata: {v}");
    }
}
