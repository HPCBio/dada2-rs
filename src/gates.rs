//! Development tuning gates: the `DADA2RS_*` environment variables, their
//! resolved values, and detection of ones that are set but not recognised
//! (issue #145).
//!
//! ## Why this module exists
//!
//! These gates are read once per process and resolved silently. If an operator
//! sets a variable the binary does not recognise — misremembered, renamed, or
//! mistyped — the run proceeds at the default and nothing says so.
//!
//! That is not hypothetical. Two full soil-pool A/B runs (16S and ITS2, both
//! reads, exclusive node) were spent comparing a configuration **against
//! itself**, because `DADA2RS_SHUFFLE_CARRY` had been renamed to
//! `DADA2RS_SHUFFLE_NO_CARRY` when the carry became the default. Both arms ran
//! carry-on. The runs completed, and the arms came back byte-identical and
//! within 1% — *which is exactly what a correct null result looks like.* The
//! mistake was found only by reading the git history of the gate itself.
//!
//! ## The two halves, and which one actually catches that
//!
//! [`report`] echoes **resolved** values under `--verbose`. Deliberately not an
//! echo of the environment: an environment echo would have printed
//! `DADA2RS_SHUFFLE_CARRY=1` in both failed runs above and been reassuring and
//! wrong. What is printed is what the code decided.
//!
//! [`warn_unrecognised`] is the half that catches the failure class, because it
//! fires **without anyone thinking to check**, and prints regardless of
//! `--verbose` — a stale gate means the run is not doing what was asked, which
//! is not a verbose-only concern.
//!
//! ## Adding or renaming a gate
//!
//! Add it to [`KNOWN`], or the run will warn about a variable that does work.
//! On a rename, add an [`Alias`] naming the replacement, so the old spelling
//! announces itself instead of failing silent. Aliases are the whole point of
//! the module; a rename without one re-arms the trap.

use std::collections::BTreeSet;

/// Every `DADA2RS_*` / `DADA2_RS_*` variable the binary reads.
///
/// Anything matching those prefixes and *not* listed here is reported as
/// unrecognised, so this list is load-bearing rather than documentation.
const KNOWN: &[&str] = &[
    "DADA2RS_MEMBER_ORDER",
    "DADA2RS_SHUFFLE_NO_CARRY",
    "DADA2RS_SHUFFLE_NO_PRUNE",
    "DADA2RS_RECONCILE_VERIFY",
    "DADA2RS_RECONCILE_FULL",
    "DADA2RS_RECONCILE_VERIFY_A1",
    "DADA2RS_RECONCILE_NO_BOUND",
    "DADA2RS_A1_WALK_COMPS",
    "DADA2RS_A2_WALK_FALLEN",
    "DADA2RS_PAR_GRAIN",
    "DADA2RS_PROGRESS_SECS",
    "DADA2RS_PUPDATE_PREFETCH",
    "DADA2RS_ALIGN_BACKEND",
    "DADA2RS_WFA_MAX_STEPS",
    "DADA2RS_WFA_LINEAR",
    "DADA2RS_BENCH_THREADS",
    "DADA2RS_MINIMIZER_INDEX",
    "DADA2RS_GAPLESS_X86",
    "DADA2RS_FORCE_SCALAR",
    "DADA2RS_TRACE_RAW",
    "DADA2RS_SIMD",
    "DADA2RS_KMER_BOUND",
    "DADA2RS_DENSE_STORE",
    "DADA2RS_TAX_LAYOUT",
];

/// What happened to a variable that is no longer the current spelling.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum AliasKind {
    /// Same meaning, new spelling. Still honoured, but warns — breaking a
    /// working script to make a point would be its own kind of silent failure.
    Renamed,
    /// The replacement does not mean the same thing, so the old variable is
    /// **not** honoured. `DADA2RS_SHUFFLE_CARRY=1` is the case this exists for:
    /// the carry became the default and the gate inverted, so honouring the old
    /// name would select the opposite of what it says.
    Superseded,
}

/// A retired spelling, its replacement, and why it changed.
pub struct Alias {
    pub old: &'static str,
    pub new: &'static str,
    pub kind: AliasKind,
    pub note: &'static str,
}

/// Variables matching the gate prefixes that are **not** gates, and must not be
/// warned about.
///
/// `DADA2_RS_VERSION_FULL` is a build-time variable consumed by `build.rs` to
/// stamp the version string; it is legitimately present in any environment that
/// pins the version, and the CLI-error test sets it. Caught by that test rather
/// than by review, which is the argument for the test existing.
const NOT_GATES: &[&str] = &["DADA2_RS_VERSION_FULL"];

/// Retired gate spellings. Every rename adds a row here.
pub const ALIASES: &[Alias] = &[
    Alias {
        old: "DADA2RS_SHUFFLE_CARRY",
        new: "DADA2RS_SHUFFLE_NO_CARRY",
        kind: AliasKind::Superseded,
        note: "the carry became the default in #139 and the gate inverted, so \
               the old name cannot be honoured — it now selects the opposite \
               of what it says",
    },
    Alias {
        old: "DADA2_RS_PAR_GRAIN",
        new: "DADA2RS_PAR_GRAIN",
        kind: AliasKind::Renamed,
        note: "renamed for consistency with every other gate (#145); the old \
               spelling is still honoured",
    },
];

/// Look up a retired spelling.
pub fn alias_for(name: &str) -> Option<&'static Alias> {
    ALIASES.iter().find(|a| a.old == name)
}

/// Warn about `DADA2RS_*` / `DADA2_RS_*` variables that are set but not
/// recognised, naming the replacement where one is known.
///
/// Prints to stderr **irrespective of `--verbose`**: a stale gate means the run
/// is not the one the operator asked for, and the whole failure mode is that
/// nobody thought to look.
///
/// Returns the number of warnings, so callers (and tests) can assert on it.
pub fn warn_unrecognised() -> usize {
    let mut warnings = 0;
    let mut unknown = false;
    // Sorted so the output is stable across runs and diffable between logs.
    let set: BTreeSet<String> = std::env::vars_os()
        .filter_map(|(k, _)| k.into_string().ok())
        .filter(|k| k.starts_with("DADA2RS_") || k.starts_with("DADA2_RS_"))
        .filter(|k| !NOT_GATES.contains(&k.as_str()))
        .collect();

    for name in set {
        if let Some(alias) = alias_for(&name) {
            let effect = match alias.kind {
                AliasKind::Renamed => "still honoured, but rename it",
                AliasKind::Superseded => "it is having NO EFFECT",
            };
            eprintln!(
                "[dada] warning: {} is set but has been replaced by {} — {}.\n\
                 [dada]          {}",
                alias.old, alias.new, effect, alias.note
            );
            warnings += 1;
        } else if !KNOWN.contains(&name.as_str()) {
            eprintln!(
                "[dada] warning: {name} is set but not recognised; it is having \
                 NO EFFECT."
            );
            unknown = true;
            warnings += 1;
        }
    }
    // Once, not once per offender: with three typos set the list dwarfed the
    // warnings it was meant to explain.
    if unknown {
        eprintln!("[dada]          Recognised gates: {}", KNOWN.join(", "));
    }
    warnings
}

/// Gates that make a run's timings meaningless, with the reason.
///
/// Distinct from merely being non-default. `DADA2RS_SHUFFLE_NO_CARRY` and
/// friends select the *other arm of an A/B* — slower on purpose, and a
/// perfectly valid thing to time. These do not select an arm; they add
/// validation work on top of whatever arm is running, so any number the run
/// produces is measuring the validation.
///
/// Why this needs its own warning rather than the `(OVERRIDDEN)` marker in
/// [`report`]: the first cluster A/B of the #154 prefetch looked like a **2.4x
/// regression** until someone read the gate line closely and found
/// `reconcile verify=on` in one arm, left over in a run script. In that line it
/// sits mid-row between two harmless settings and looks like any other
/// override. Something that silently invalidates every timing in the log needs
/// more contrast than that.
const TIMING_INVALIDATING: &[(&str, &str)] = &[
    (
        "DADA2RS_RECONCILE_VERIFY",
        "This is an O(nraw × candidates)\n\
         [dada]          validation rescan that can make b_shuffle 8x slower on some\n\
         [dada]          data, e.g. soil ITS2 (41.9s -> 347.4s). Timings from this\n\
         [dada]          run are not comparable.",
    ),
    (
        "DADA2RS_RECONCILE_VERIFY_A1",
        "This re-walks every fallen cluster's comp vec\n\
         [dada]          to count A1's hits (+100 s on NovaSeq 16S). Timings from\n\
         [dada]          this run are not comparable.",
    ),
];

/// Warn when a gate that invalidates timing is active.
///
/// Printed regardless of `--verbose`, like [`warn_unrecognised`], and for the
/// same reason: the operator will not think to check. Returns the number of
/// warnings so callers and tests can assert on it.
///
/// Debug builds turn `DADA2RS_RECONCILE_VERIFY` on by default and are never
/// timing runs, so the warning is release-only — otherwise every `cargo test`
/// would carry it.
pub fn warn_timing_invalidating() -> usize {
    if cfg!(debug_assertions) {
        return 0;
    }
    let mut warnings = 0;
    for (name, why) in TIMING_INVALIDATING {
        let active = match *name {
            "DADA2RS_RECONCILE_VERIFY" => crate::cluster::reconcile_verify_gate(),
            "DADA2RS_RECONCILE_VERIFY_A1" => crate::cluster::reconcile_verify_a1_gate(),
            _ => false,
        };
        if active {
            eprintln!("[dada] WARNING: {name} is on. {why}");
            warnings += 1;
        }
    }
    warnings
}

/// Warn when a gate that changes *results* is active (#157).
///
/// Stronger than [`warn_timing_invalidating`]: output from such a run is not
/// R-equivalent, so it must never be mistaken for a normal run. Printed
/// regardless of `--verbose`. Returns the number of warnings.
pub fn warn_result_changing() -> usize {
    let mut warnings = 0;
    let arm = crate::member_order::member_order();
    if arm != crate::member_order::MemberOrder::Insertion {
        eprintln!(
            "[dada] WARNING: DADA2RS_MEMBER_ORDER={} is an experimental arm that \
             CHANGES RESULTS.\n[dada]          Output is not R-equivalent (#157).",
            arm.label()
        );
        warnings += 1;
    }
    if crate::nwalign::gapless_x86_compat() {
        eprintln!(
            "[dada] WARNING: DADA2RS_GAPLESS_X86 is set: the gapless shortcut \
             reproduces x86-64 R DADA2,\n[dada]          which also takes it for \
             some pairs of unequal length. CHANGES RESULTS (#277)."
        );
        warnings += 1;
    }
    warnings
}

/// One resolved gate, for the `--verbose` summary.
struct Resolved {
    label: &'static str,
    value: String,
    default: bool,
}

impl Resolved {
    fn render(&self) -> String {
        format!(
            "{}={} ({})",
            self.label,
            self.value,
            if self.default {
                "default"
            } else {
                "OVERRIDDEN"
            }
        )
    }
}

/// Resolved tuning-gate values, as `--verbose` header lines.
///
/// These are the values the code settled on, **not** an echo of the
/// environment — see the module docs for why that distinction is the point.
pub fn report() -> Vec<String> {
    let grain = crate::cluster::par_max_len();
    let pf = crate::pval::prefetch_distance();
    let gates = [
        Resolved {
            label: "shuffle carry",
            value: on_off(crate::cluster::shuffle_carry()),
            default: crate::cluster::shuffle_carry(),
        },
        Resolved {
            label: "shuffle prune",
            value: on_off(crate::cluster::shuffle_prune()),
            default: crate::cluster::shuffle_prune(),
        },
        Resolved {
            label: "reconcile",
            value: if crate::cluster::reconcile_full_gate() {
                "full".into()
            } else {
                "incremental".into()
            },
            default: !crate::cluster::reconcile_full_gate(),
        },
        Resolved {
            label: "reconcile verify",
            value: on_off(crate::cluster::reconcile_verify_gate()),
            // On by default in debug builds; the release default is off, and a
            // release build is what every timing run uses.
            default: crate::cluster::reconcile_verify_gate() == cfg!(debug_assertions),
        },
        Resolved {
            label: "p-update prefetch",
            value: if pf == 0 {
                "off".into()
            } else {
                pf.to_string()
            },
            default: pf == crate::pval::PUPDATE_PREFETCH_DEFAULT,
        },
        Resolved {
            label: "member order",
            value: crate::member_order::member_order().label(),
            default: crate::member_order::member_order()
                == crate::member_order::MemberOrder::Insertion,
        },
        Resolved {
            label: "gapless x86 compat",
            value: on_off(crate::nwalign::gapless_x86_compat()),
            default: !crate::nwalign::gapless_x86_compat(),
        },
        Resolved {
            label: "force scalar",
            value: on_off(crate::nwalign::force_scalar()),
            default: !crate::nwalign::force_scalar(),
        },
        Resolved {
            label: "par grain",
            value: grain.to_string(),
            default: grain == crate::cluster::PAR_GRAIN_DEFAULT,
        },
        Resolved {
            label: "dense store",
            value: on_off(crate::cluster::dense_store_gate()),
            default: !crate::cluster::dense_store_gate(),
        },
        Resolved {
            label: "kmer bound",
            value: on_off(crate::kmers::kmer_bound_gate()),
            default: crate::kmers::kmer_bound_gate(),
        },
        Resolved {
            label: "simd",
            value: crate::simd::level().label().into(),
            default: crate::simd::level() == crate::simd::detected(),
        },
    ];

    // Wrap at two lines rather than one very long one; these sit alongside the
    // existing `alignment backend` / `cpu allocation` header lines.
    let rendered: Vec<String> = gates.iter().map(Resolved::render).collect();
    let mut out = Vec::new();
    for chunk in rendered.chunks(3) {
        out.push(format!("tuning gates: {}", chunk.join("  ")));
    }
    out
}

fn on_off(b: bool) -> String {
    if b { "on".into() } else { "off".into() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_alias_points_at_a_known_gate() {
        // A rename that points at a name the binary does not read would warn
        // the operator toward a variable that does nothing — the same trap,
        // one level down.
        for a in ALIASES {
            assert!(
                KNOWN.contains(&a.new),
                "alias {} points at {}, which is not in KNOWN",
                a.old,
                a.new
            );
        }
    }

    #[test]
    fn aliases_are_not_also_known() {
        // Otherwise the retired spelling would be silently accepted as current
        // and never warn.
        for a in ALIASES {
            assert!(
                !KNOWN.contains(&a.old),
                "retired spelling {} is still listed as known",
                a.old
            );
        }
    }

    #[test]
    fn every_gate_read_in_src_is_known() {
        // #358 added four gates without listing them, so each printed "NO
        // EFFECT" while working. Every quoted gate name in src is a read.
        fn walk(dir: &std::path::Path, found: &mut BTreeSet<String>) {
            for e in std::fs::read_dir(dir).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() {
                    walk(&p, found);
                } else if p.extension().is_some_and(|x| x == "rs") {
                    let text = std::fs::read_to_string(&p).unwrap();
                    for part in text.split("\"DADA2RS_").skip(1) {
                        let name: String = part
                            .chars()
                            .take_while(|c| {
                                c.is_ascii_uppercase() || c.is_ascii_digit() || *c == '_'
                            })
                            .collect();
                        if !name.is_empty() && part[name.len()..].starts_with('"') {
                            found.insert(format!("DADA2RS_{name}"));
                        }
                    }
                }
            }
        }
        let mut found = BTreeSet::new();
        walk(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src"),
            &mut found,
        );
        let aliases: BTreeSet<_> = ALIASES.iter().map(|a| a.old).collect();
        for name in &found {
            assert!(
                KNOWN.contains(&name.as_str()) || aliases.contains(name.as_str()),
                "{name} is read in src but missing from KNOWN"
            );
        }
    }

    #[test]
    fn known_gates_are_unique_and_prefixed() {
        let set: BTreeSet<_> = KNOWN.iter().collect();
        assert_eq!(set.len(), KNOWN.len(), "duplicate entry in KNOWN");
        for k in KNOWN {
            assert!(k.starts_with("DADA2RS_"), "{k} is not DADA2RS_-prefixed");
        }
    }

    #[test]
    fn build_time_vars_are_not_warned_about() {
        // DADA2_RS_VERSION_FULL matches the gate prefix but is a build-time
        // variable. Warning about it made a CLI-error test fail, which is how
        // this was caught.
        for n in NOT_GATES {
            assert!(
                !KNOWN.contains(n),
                "{n} is not a gate and must not be in KNOWN"
            );
            assert!(
                alias_for(n).is_none(),
                "{n} is not a gate and must not be aliased"
            );
        }
    }

    #[test]
    fn timing_invalidating_gates_are_known_and_not_aliases() {
        // A warning naming a variable the binary does not read would point the
        // operator at something inert -- the same trap one level down.
        for (name, _) in TIMING_INVALIDATING {
            assert!(
                KNOWN.contains(name),
                "{name} is warned about but not in KNOWN"
            );
            assert!(
                alias_for(name).is_none(),
                "{name} is warned about but is a retired spelling"
            );
        }
    }

    #[test]
    fn report_marks_defaults() {
        // With no gates set, every line must read `(default)`. This is the
        // assertion that would have failed loudly in the two runs that compared
        // a configuration against itself.
        for line in report() {
            assert!(
                !line.contains("OVERRIDDEN"),
                "unexpected override in a clean environment: {line}"
            );
        }
    }
}
