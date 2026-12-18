//! Degenerate codes in the complementarity score: IUPAC masks by default, with a "like libprimer3" compatibility mode
//! (`dpalDegenerate = penalizeN`). The reference is `tests/data/ntdpal_degenerate.json`: 300 oligonucleotides with 1–3
//! degenerate positions, scored by ntdpal from libprimer3 (written by tools/reference/make-dpal-reference.py).
//!
//! The policy set is shared by the whole process, so the tests hold a lock and restore the default.

use gclab_core::policy::{self, DpalDegenerate};
use gclab_core::thermo::dpal;
use serde_json::Value;
use std::sync::{Mutex, MutexGuard, OnceLock};

fn lock() -> MutexGuard<'static, ()> {
    static L: OnceLock<Mutex<()>> = OnceLock::new();
    let g = L.get_or_init(|| Mutex::new(())).lock().unwrap_or_else(|e| e.into_inner());
    policy::reset();
    g
}

struct Case { seq: String, any_ntdpal: f64, end_ntdpal: f64, any_max: f64, end_max: f64 }

fn cases() -> Vec<Case> {
    let v: Value = serde_json::from_str(include_str!("data/ntdpal_degenerate.json")).unwrap();
    v["cases"].as_array().unwrap().iter().map(|c| {
        let f = |k: &str| c[k].as_f64().unwrap();
        Case { seq: c["seq"].as_str().unwrap().into(), any_ntdpal: f("anyNtdpal"), end_ntdpal: f("endNtdpal"),
               any_max: f("anyMax"), end_max: f("endMax") }
    }).collect()
}

/// END mode in libprimer3 clamps a negative score to zero (the default `dpalEndScore` protocol).
fn clamp(x: f64) -> f64 { x.max(0.0) }

#[test]
fn default_is_masks() {
    let _g = lock();
    assert_eq!(policy::get().dpal_degenerate, DpalDegenerate::Masks);
    assert_eq!(policy::Policies::default().dpal_degenerate, DpalDegenerate::Masks);
}

#[test]
fn libprimer3_mode_matches_ntdpal_on_every_degenerate_oligo() {
    let _g = lock();
    let mut p = policy::get();
    p.dpal_degenerate = DpalDegenerate::PenalizeN;
    policy::set(p);
    let mut bad = Vec::new();
    let all = cases();
    for c in &all {
        let (any, end) = dpal::self_complementarity(c.seq.as_bytes());
        if (any - c.any_ntdpal).abs() > 1e-9 || (end - clamp(c.end_ntdpal)).abs() > 1e-9 {
            bad.push(format!("{}: {any}/{end} versus {}/{}", c.seq, c.any_ntdpal, c.end_ntdpal));
        }
    }
    policy::reset();
    assert!(bad.is_empty(), "{} of {} differ from ntdpal:\n{}", bad.len(), all.len(), bad.join("\n"));
}

#[test]
fn masks_are_the_maximum_over_expansions() {
    let _g = lock();
    let all = cases();
    let (mut equal, mut differs_from_ntdpal) = (0, 0);
    for c in &all {
        let (any, end) = dpal::self_complementarity(c.seq.as_bytes());
        // Masks are an upper bound over the mixture: not below the score of any single expansion variant.
        assert!(any >= c.any_max - 1e-9 && end >= clamp(c.end_max) - 1e-9, "{}: {any}/{end} below the maximum {}/{}", c.seq, c.any_max, c.end_max);
        if (any - c.any_max).abs() < 1e-9 && (end - clamp(c.end_max)).abs() < 1e-9 { equal += 1; }
        if (any - c.any_ntdpal).abs() > 1e-9 || (end - clamp(c.end_ntdpal)).abs() > 1e-9 { differs_from_ntdpal += 1; }
    }
    eprintln!("masks: equal to the maximum over expansions {equal} of {}; differ from ntdpal {differs_from_ntdpal}", all.len());
    // In self-complementarity the same degenerate position occurs in both strands, and the masks may pick different
    // bases for it — the score is then above the maximum over the consistent variants. This is rare.
    assert!(equal * 10 >= all.len() * 9, "the maximum over expansions matched only in {equal} of {}", all.len());
    assert!(differs_from_ntdpal > 0, "on degenerate inputs the modes must differ");
}
