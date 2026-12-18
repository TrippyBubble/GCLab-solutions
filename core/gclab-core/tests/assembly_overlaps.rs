//! Homology is counted exactly once: fragments that already carry the user's own primer tails must not get a
//! second copy of the overlap (reported on the 1.0.0 build: three linear fragments joined by overlap PCR and by
//! Gibson came out with a spacer between every pair of fragments).

use gclab_core::assembly::{self, AssemblyPart, DnaEnd};
use gclab_core::model::SeqRecord;
use gclab_core::mutagenesis::{self, PrimerStyle};
use gclab_core::overlap_pcr::{self, Fragment, Settings};
use gclab_core::thermo::TmConditions;

const A: &str = "ATGGCATTACGCGATCATGCAATTCGGATCCTTAGCAGGCTAATTCGGCA";
const B: &str = "CCTTGGAACCAATTGGCCTAGGATCGATCGTACGTAGCTAGCTAGGCATT";
const C: &str = "GGGATCTTACCGATCGATTTACGCATCGGGATCCAATTCCGGAATTCGCA";
const OV_AB: &str = "TTGCATCGATCGTTACGGCA";
const OV_BC: &str = "CGATTACGCATCGGATCGTA";
const OV_CA: &str = "GGTTACCAGGTTACCGATCA";

fn rec(name: &str, s: &str) -> SeqRecord {
    let mut r = SeqRecord::default();
    r.name = name.into();
    r.bases = s.as_bytes().to_vec();
    r
}

fn part(name: &str, s: &str) -> AssemblyPart {
    AssemblyPart::new(name, &rec(name, s), DnaEnd::default(), DnaEnd::default(), None)
}

fn settings() -> Settings {
    Settings { target_tm: 60.0, min_overlap: 15, max_overlap: 40, min_anneal: 18, max_anneal: 30, weak_overlap_tm: 50.0,
        strong_overlap_tm: 72.0, pair_tm_tolerance: 5.0, min_gc: 40.0, max_gc: 65.0, max_run: 5, conditions: TmConditions::default() }
}

fn fragments(list: &[(&str, &str)]) -> Vec<Fragment> {
    list.iter().map(|(n, s)| Fragment { name: (*n).into(), source: rec(n, s), start: 0, end: s.len() as i64, reversed: false, insert_after: vec![] }).collect()
}

// MARK: assembly core (Gibson, ligation, Golden Gate all build products through assembly::build)

#[test]
fn overlap_assembly_joins_three_fragments_once() {
    let c = TmConditions::default();
    let parts = vec![part("F1", &format!("{A}{OV_AB}")), part("F2", &format!("{OV_AB}{B}{OV_BC}")), part("F3", &format!("{OV_BC}{C}"))];
    let products = assembly::clone_by_overlap(&parts, 15, 80, &c);
    let built = products.iter().find(|p| !p.record.circular).expect("no linear product");
    assert_eq!(built.record.string(), format!("{A}{OV_AB}{B}{OV_BC}{C}"));
    assert_eq!(built.junctions.len(), 2);
    for j in &built.junctions { assert_eq!(j.shared.len(), 20); }
}

#[test]
fn overlap_assembly_closes_a_circle_without_a_spacer() {
    let c = TmConditions::default();
    let parts = vec![part("F1", &format!("{OV_CA}{A}{OV_AB}")), part("F2", &format!("{OV_AB}{B}{OV_BC}")), part("F3", &format!("{OV_BC}{C}{OV_CA}"))];
    let ring = assembly::clone_by_overlap(&parts, 15, 80, &c).into_iter().find(|p| p.record.circular).expect("no circle");
    assert_eq!(ring.record.length(), (OV_CA.len() + A.len() + OV_AB.len() + B.len() + OV_BC.len() + C.len()) as i64);
    assert_eq!(ring.junctions.len(), 3);
}

#[test]
fn shared_ends_reports_the_longest_homology_in_range() {
    let left = format!("{A}{OV_AB}");
    let right = format!("{OV_AB}{B}");
    assert_eq!(assembly::shared_ends(left.as_bytes(), right.as_bytes(), 15, 80), 20);
    assert_eq!(assembly::shared_ends(left.as_bytes(), right.as_bytes(), 25, 80), 0);   // shorter than asked
    assert_eq!(assembly::shared_ends(A.as_bytes(), B.as_bytes(), 15, 80), 0);
}

// MARK: overlap PCR (SOE)

/// Fragments that already overlap: no chimeric primers, and the product keeps each overlap once.
#[test]
fn soe_keeps_existing_homology_once() {
    let frs = fragments(&[("F1", &format!("{A}{OV_AB}")), ("F2", &format!("{OV_AB}{B}{OV_BC}")), ("F3", &format!("{OV_BC}{C}"))]);
    let out = overlap_pcr::design(&frs, &settings()).expect("no design");
    assert_eq!(out.product.string(), format!("{A}{OV_AB}{B}{OV_BC}{C}"));
    for (i, j) in out.junctions.iter().enumerate() {
        assert_eq!(j.overlap.len(), 20, "junction {i}");
        assert_eq!(j.forward_inner.tail_length, 0, "junction {i} got a tail on top of the user's own");
        assert_eq!(j.reverse_inner.tail_length, 0, "junction {i} got a tail on top of the user's own");
        assert!(j.warnings.iter().any(|w| w.contains("already overlap")), "junction {i}: no note about the existing overlap");
    }
    // The junction positions must point at the real overlaps in the product.
    let s = out.product.string();
    assert_eq!(&s[out.junctions[0].position as usize..][..20], OV_AB);
    assert_eq!(&s[out.junctions[1].position as usize..][..20], OV_BC);
}

/// Bare fragments still get designed tails (the old behaviour) and the product is the plain concatenation.
#[test]
fn soe_designs_tails_for_bare_fragments() {
    let frs = fragments(&[("F1", A), ("F2", B), ("F3", C)]);
    let out = overlap_pcr::design(&frs, &settings()).expect("no design");
    assert_eq!(out.product.string(), format!("{A}{B}{C}"));
    for j in &out.junctions {
        assert!(j.forward_inner.tail_length > 0 && j.reverse_inner.tail_length > 0, "bare junction without a chimeric tail");
    }
}

/// One ready junction and one bare junction in the same reaction.
#[test]
fn soe_mixes_ready_and_bare_junctions() {
    let frs = fragments(&[("F1", &format!("{A}{OV_AB}")), ("F2", &format!("{OV_AB}{B}")), ("F3", C)]);
    let out = overlap_pcr::design(&frs, &settings()).expect("no design");
    assert_eq!(out.product.string(), format!("{A}{OV_AB}{B}{C}"));
    assert_eq!(out.junctions[0].forward_inner.tail_length, 0);
    assert!(out.junctions[1].forward_inner.tail_length > 0);
}

/// An insert asked for at a junction is built even when the fragments already overlap: the user wants new bases
/// there, so the designed arms (and the chimeric primers) stay.
#[test]
fn soe_insert_wins_over_existing_homology() {
    let mut frs = fragments(&[("F1", &format!("{A}{OV_AB}")), ("F2", &format!("{OV_AB}{B}"))]);
    frs[0].insert_after = b"GGATCCGGATCC".to_vec();
    let out = overlap_pcr::design(&frs, &settings()).expect("no design");
    assert!(out.product.string().contains("GGATCCGGATCC"));
    assert!(out.junctions[0].forward_inner.tail_length > 0);
}

// MARK: primers for overlap assembly

#[test]
fn assembly_primers_do_not_add_a_tail_twice() {
    let c = TmConditions::default();
    let parts = vec![part("F1", &format!("{OV_CA}{A}{OV_AB}")), part("F2", &format!("{OV_AB}{B}{OV_BC}")), part("F3", &format!("{OV_BC}{C}{OV_CA}"))];
    let pairs = mutagenesis::assembly_primers(&parts, &PrimerStyle::Overlap { length: 20 }, &c, 60.0);
    assert_eq!(pairs.len(), 3);
    for (f, _) in &pairs {
        assert_eq!(f.sequence.len() as i64, f.annealing, "a tail was added although the fragment already overlaps: {}", f.name);
        assert!(f.note.contains("is already in"), "no note about the existing overlap: {}", f.note);
    }
}

#[test]
fn assembly_primers_still_add_a_tail_to_bare_fragments() {
    let c = TmConditions::default();
    let parts = vec![part("F1", A), part("F2", B), part("F3", C)];
    let pairs = mutagenesis::assembly_primers(&parts, &PrimerStyle::Overlap { length: 20 }, &c, 60.0);
    for (f, _) in &pairs { assert!(f.sequence.len() as i64 > f.annealing, "bare fragment without a tail: {}", f.name); }
}

// MARK: the whole path the user takes: fragments → primers from the app → virtual PCR → overlap assembly

/// Reported case: amplify each fragment with the primers the assembly panel offers, then join the amplicons by
/// overlap. While the panel put a tail on primers for fragments that already carried the homology, every amplicon
/// gained a second copy of its neighbour's end and the product came out with a spacer at every junction.
#[test]
fn primers_from_the_panel_then_pcr_then_assembly() {
    use gclab_core::primers;
    let c = TmConditions::default();
    let frags = [format!("{A}{OV_AB}"), format!("{OV_AB}{B}{OV_BC}"), format!("{OV_BC}{C}")];
    let parts: Vec<AssemblyPart> = frags.iter().enumerate().map(|(i, s)| part(&format!("F{}", i + 1), s)).collect();
    let pairs = mutagenesis::assembly_primers(&parts, &PrimerStyle::Overlap { length: 20 }, &c, 60.0);
    let mut amplicons = vec![];
    for (i, (f, rv)) in pairs.iter().enumerate() {
        let template = rec(&format!("F{}", i + 1), &frags[i]);
        let out = primers::products(&f.sequence, &rv.sequence, &template, 15, 2, 20_000);
        let p = out.first().expect("no PCR product");
        amplicons.push(String::from_utf8(p.sequence.clone()).unwrap());
    }
    // The panel designs for a ring, so the first fragment's forward primer carries the last fragment's end; every
    // other amplicon must be the fragment itself, with no second copy of the neighbour's end.
    for i in 1..amplicons.len() { assert_eq!(&amplicons[i], &frags[i], "amplicon {} is not the fragment itself", i + 1); }
    assert!(amplicons[0].ends_with(&frags[0]), "amplicon 1 lost its own ends");
    let amp_parts: Vec<AssemblyPart> = amplicons.iter().enumerate().map(|(i, s)| part(&format!("F{}", i + 1), s)).collect();
    let products = assembly::clone_by_overlap(&amp_parts, 15, 80, &c);
    // The panel's ring tail closes the three amplicons into a ring, and each overlap stands in it once.
    let ring = products.iter().find(|p| p.record.circular).expect("no ring");
    assert_eq!(assembly::canonical(&ring.record.bases, true),
        assembly::canonical(format!("{A}{OV_AB}{B}{OV_BC}{C}").as_bytes(), true), "the ring is not the fragments joined once");
}
