//! Protocol switches: every variant is checked on a case taken from the cross-check report.
//!
//! The policy set is shared by the whole process, so the tests hold a common lock and restore the default
//! values: otherwise a parallel test run would pick up another test's settings.

use gclab_core::policy::{self, *};
use gclab_core::{enzymes, fold, model::SeqRecord, protein, thermo, thermo::TmConditions};
use std::sync::{Mutex, MutexGuard, OnceLock};

fn lock() -> MutexGuard<'static, ()> {
    static L: OnceLock<Mutex<()>> = OnceLock::new();
    let g = L.get_or_init(|| Mutex::new(())).lock().unwrap_or_else(|e| e.into_inner());
    policy::reset();
    g
}

fn with<T>(f: impl FnOnce(&mut Policies), body: impl FnOnce() -> T) -> T {
    let mut p = policy::get();
    f(&mut p);
    policy::set(p);
    let out = body();
    policy::reset();
    out
}

fn near(a: f64, b: f64, eps: f64) -> bool { (a - b).abs() <= eps }

#[test]
fn defaults_are_the_documented_policy() {
    let _g = lock();
    let p = policy::get();
    assert_eq!(p, Policies::DEFAULT);
    assert_eq!(p.tm_long_seq, TmLongSeq::BoltonMccarthy);
    assert_eq!(p.hairpin_min_stem, 1);
    assert_eq!(p.rare_hydropathy, RareHydropathy::Derived);                    // the GCLab values for U and O
    assert_eq!(policy::options().len(), 10);
}

/// The set is stored packed into a word: every combination must be read back without loss.
#[test]
fn packing_round_trips() {
    let _g = lock();
    for a in [TmLongSeq::BoltonMccarthy, TmLongSeq::NearestNeighbor] {
    for b in [TmDegenerate::Average, TmDegenerate::IgnoreSteps, TmDegenerate::DropDegenerate] {
    for c in [HairpinSelect::MinDg, HairpinSelect::MaxTm] {
    for d in [WeakStructureTm::Report, WeakStructureTm::Undefined] {
    for e in [DpalEndScore::Clamped, DpalEndScore::Raw] {
    for f in [DpalDegenerate::Masks, DpalDegenerate::PenalizeN] {
    for g in [TerminalSite::Report, TerminalSite::Hide] {
    for h in [ProteinPka::Expasy, ProteinPka::Emboss] {
    for u in [RareHydropathy::Substitute, RareHydropathy::Skip, RareHydropathy::Derived] {
    for stem in [1i64, 2, 3, 255] {
        let p = Policies { tm_long_seq: a, tm_degenerate: b, hairpin_select: c, weak_structure_tm: d,
            dpal_end_score: e, dpal_degenerate: f, terminal_site: g, protein_pka: h, rare_hydropathy: u, hairpin_min_stem: stem };
        policy::set(p);
        assert_eq!(policy::get(), p, "the set did not read back");
    }}}}}}}}}}
    policy::reset();
    assert_eq!(policy::get(), Policies::DEFAULT);
}

/// Deviation 19: 37 nt, the Primer3 convention against the full NN sum.
#[test]
fn tm_long_sequence_protocols() {
    let _g = lock();
    let s = b"GACTGTTATCCTATTATCTATCTAGGATATGTAGATG";
    // The numbers in the cross-check report were computed with the "like Primer3" salt correction.
    let c = TmConditions::primer3();
    let bm = thermo::tm(s, &c).unwrap();
    let nn = with(|p| p.tm_long_seq = TmLongSeq::NearestNeighbor, || thermo::tm(s, &c).unwrap());
    assert!(near(bm, 65.541, 0.01), "Bolton–McCarthy: {bm}");
    assert!(near(nn, 60.573, 0.01), "nearest neighbours: {nn}");
}

/// Deviation 20: three readings of a degenerate letter.
#[test]
fn tm_degenerate_protocols() {
    let _g = lock();
    let s = b"TCGANGTCACGGACC";
    // The numbers in the cross-check report were computed with the "like Primer3" salt correction.
    let c = TmConditions::primer3();
    let avg = thermo::tm(s, &c).unwrap();
    let drop = with(|p| p.tm_degenerate = TmDegenerate::DropDegenerate, || thermo::tm(s, &c).unwrap());
    let skip = with(|p| p.tm_degenerate = TmDegenerate::IgnoreSteps, || thermo::tm(s, &c).unwrap());
    assert!(near(avg, 53.043, 0.01), "mean over expansions: {avg}");
    assert!(near(drop, thermo::tm(b"TCGAGTCACGGACC", &c).unwrap(), 1e-9), "letter removal: {drop}");
    assert!(skip < drop, "skipping steps gives a lower Tm: {skip} versus {drop}");
}

/// Deviation 22: a hairpin with a stem of two pairs.
#[test]
fn hairpin_minimum_stem() {
    let _g = lock();
    let s = b"CGCTTGCGGAGAA";
    let c = TmConditions::default();
    let h = fold::hairpin(s, &c).expect("a hairpin with a 2-pair stem without a limit");
    assert_eq!(h.stem, 2);
    let strict = with(|p| p.hairpin_min_stem = 3, || fold::hairpin(s, &c));
    assert!(strict.map_or(true, |x| x.stem >= 3), "with a threshold of 3, structures with a 2-pair stem are not reported");
}

/// Deviation 21: Tm of a structure weaker than the warning threshold.
#[test]
fn weak_structure_tm_protocol() {
    let _g = lock();
    let c = TmConditions::default();
    let (a, _) = fold::dimer(b"ACCGTATGGTCGTAGTAAGAGGGGG", Some(b"GTACCATGCCGCACC"), &c);
    let d = a.expect("dimer found");
    assert!(d.tm < 0.0 && d.dg37 > -9.0, "weak dimer with a negative Tm: {} / {}", d.tm, d.dg37);
    let q = with(|p| p.weak_structure_tm = WeakStructureTm::Undefined,
                 || fold::dimer(b"ACCGTATGGTCGTAGTAAGAGGGGG", Some(b"GTACCATGCCGCACC"), &c).0.unwrap());
    assert!(q.tm <= -273.0, "Tm undefined: {}", q.tm);
    assert!(near(q.dg37, d.dg37, 1e-9), "ΔG₃₇ does not change");
}

/// Deviation 23: a negative score in END mode.
#[test]
fn dpal_end_score_protocol() {
    let _g = lock();
    let s = b"CAGCGTGTGG";
    let clamped = thermo::dpal::self_complementarity(s).1;
    let raw = with(|p| p.dpal_end_score = DpalEndScore::Raw, || thermo::dpal::self_complementarity(s).1);
    assert!(near(clamped, 0.0, 1e-9), "libprimer3 clips to zero: {clamped}");
    assert!(near(raw, -1.0, 1e-9), "ntdpal prints as is: {raw}");
}

/// Deviation 8: degenerate codes in the complementarity score.
#[test]
fn dpal_degenerate_protocols() {
    let _g = lock();
    let masks = thermo::dpal::align(b"ACGNACGT", b"ACGTTCGT", thermo::dpal::Mode::Local);
    let penal = with(|p| p.dpal_degenerate = DpalDegenerate::PenalizeN,
                     || thermo::dpal::align(b"ACGNACGT", b"ACGTTCGT", thermo::dpal::Mode::Local));
    assert!(near(masks, 6.0, 1e-9), "masks: {masks}");
    assert!(near(penal, 4.75, 1e-9), "libprimer3 convention: {penal}");
}

/// Deviation 16: a site at the very end of a linear molecule.
#[test]
fn terminal_site_protocol() {
    let _g = lock();
    let e = enzymes::db().enzymes.iter().find(|e| e.name == "Hpy99I").expect("Hpy99I").clone();
    let mut r = SeqRecord::default();
    r.bases = b"AAAACGACG".to_vec();
    assert_eq!(enzymes::sites(&e, &r).len(), 1, "EMBOSS restrict reports the site");
    let hidden = with(|p| p.terminal_site = TerminalSite::Hide, || enzymes::sites(&e, &r).len());
    assert_eq!(hidden, 0, "Biopython hides such a site");
}

/// Deviation 25: the pK table.
#[test]
fn protein_pka_protocol() {
    let _g = lock();
    let p = b"DDDEEECYHKR";
    let expasy = protein::isoelectric_point(p).unwrap();
    let emboss = with(|x| x.protein_pka = ProteinPka::Emboss, || protein::isoelectric_point(p).unwrap());
    assert!(near(emboss, 4.073, 0.01), "pepstats gives 4.073: {emboss}");
    assert!((expasy - emboss).abs() > 0.1, "the tables differ: {expasy} versus {emboss}");
}

/// Hydropathy of U and O: the Kyte–Doolittle scale does not contain them, four variants to choose from.
#[test]
fn rare_hydropathy_protocols() {
    let _g = lock();
    // "AUAO": A = 1.8. The mean over four residues, or over the two A residues if U and O are left out.
    let p = b"AUAO";
    let gravy = |u: RareHydropathy| with(|x| x.rare_hydropathy = u, || protein::gravy(p).unwrap());
    let hyd = |u: RareHydropathy, l: u8| with(|x| x.rare_hydropathy = u, || protein::hydropathy_of(l));
    assert!(near(gravy(RareHydropathy::Substitute), (1.8 * 2.0 + 2.5 - 3.9) / 4.0, 1e-12));
    assert!(near(gravy(RareHydropathy::Skip), 1.8, 1e-12));
    assert!(near(gravy(RareHydropathy::Derived), (1.8 * 2.0 - 3.4 - 3.5) / 4.0, 1e-12));
    assert_eq!(hyd(RareHydropathy::Derived, b'U'), Some(-3.4));
    assert_eq!(hyd(RareHydropathy::Skip, b'U'), None);
    assert_eq!(hyd(RareHydropathy::Derived, b'O'), Some(-3.5));
    // Ordinary residues do not depend on the protocol.
    for u in [RareHydropathy::Substitute, RareHydropathy::Skip, RareHydropathy::Derived] {
        assert_eq!(hyd(u, b'I'), Some(4.5));
    }
    // Profile: with skip the window is averaged over the remaining residues; the number of points is the same.
    let s = b"AAUAAIIOII";
    let sub = with(|x| x.rare_hydropathy = RareHydropathy::Substitute, || protein::hydropathy_profile(s, 3));
    let skip = with(|x| x.rare_hydropathy = RareHydropathy::Skip, || protein::hydropathy_profile(s, 3));
    assert_eq!(sub.len(), 8); assert_eq!(skip.len(), 8);
    assert!(near(skip[1].value, 1.8, 1e-12), "{}", skip[1].value);           // the AUA window
    assert!(near(sub[1].value, (1.8 * 2.0 + 2.5) / 3.0, 1e-12));
    // The amino-acid table returns the value of the selected variant.
    let table = with(|x| x.rare_hydropathy = RareHydropathy::Substitute, protein::amino_acids);
    assert_eq!(table.iter().find(|a| a.letter == b'U').unwrap().hydropathy, Some(2.5));
}
