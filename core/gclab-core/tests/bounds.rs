//! Out-of-range arguments must come back as a plain answer, never as a panic: the core is called over one
//! JSON door, and a panic there leaves the window with a call that never returns instead of a message.
//! Found while auditing the core (2026-12-16); each case below panicked before.

use gclab_core::model::{dna, SeqFeature, SeqRecord, SeqSegment};
use gclab_core::primers::{self, PrimerSite};

fn record(bases: &str, circular: bool) -> SeqRecord {
    let mut r = SeqRecord { circular, ..SeqRecord::default() };
    r.bases = bases.as_bytes().to_vec();
    r.features = vec![SeqFeature::new("CDS", vec![SeqSegment::new(2, 6, 1)])];
    r
}

/// Editing bounds outside the molecule, or end before start, are clamped to the molecule.
#[test]
fn replace_clamps_bounds_instead_of_panicking() {
    // Past the end: the whole molecule is replaced.
    let mut r = record("ACGTACGTAC", true);
    r.replace(0, 20, b"TTT");
    assert_eq!(r.string(), "TTT");

    // Starting past the end: the new bases are appended.
    let mut r = record("ACGTACGTAC", true);
    r.replace(11, 11, b"A");
    assert_eq!(r.string(), "ACGTACGTACA");

    // A negative start counts as zero.
    let mut r = record("ACGTACGTAC", true);
    r.replace(-3, 5, b"TTT");
    assert_eq!(r.string(), "TTTCGTAC");

    // End before start: nothing is removed, the new bases are inserted at `x`.
    let mut r = record("ACGTACGTAC", true);
    r.replace(5, 2, b"TTT");
    assert_eq!(r.string(), "ACGTATTTCGTAC");

    // An empty record takes the insertion.
    let mut r = record("", false);
    r.replace(0, 1, b"TTT");
    assert_eq!(r.string(), "TTT");
}

/// The template strand under a primer site: the site may carry coordinates from another record.
#[test]
fn primer_target_wraps_negative_bounds() {
    let r = record("ACGTACGTACGTACGTACGT", true);
    let site = PrimerSite { start: 0, end: 5, strand: -1, annealed: 5, mismatches: 0, footprint: 5,
        substitutions: vec![], arm: None, bound_start: -9, bound_end: -3 };
    let target = primers::target(&site, &r);
    assert_eq!(target.len(), 6);
    assert!(target.iter().all(|b| b"ACGT".contains(b)));
}

/// GC and oligonucleotide mass do not depend on the case of the letters (GenBank writes ORIGIN in lower case).
#[test]
fn gc_and_mass_ignore_case() {
    assert_eq!(dna::gc_percent(b"acgtacgtggcc"), dna::gc_percent(b"ACGTACGTGGCC"));
    assert!((dna::gc_percent(b"acgtacgtggcc") - 200.0 / 3.0).abs() < 1e-9);
    assert_eq!(dna::oligo_mw(b"acgtacgtggcc"), dna::oligo_mw(b"ACGTACGTGGCC"));
    assert!(dna::oligo_mw(b"acgt") > 0.0);
    // Ambiguous letters are still counted as neither GC nor AT.
    assert_eq!(dna::gc_percent(b"ggnnn"), 100.0);
}

/// A GenBank file cut off inside ORIGIN loaded as a shorter molecule without a word, which silently moved every
/// coordinate after the cut. The declared length in LOCUS is now checked against the sequence that was read.
#[test]
fn truncated_genbank_is_refused() {
    let whole = "LOCUS       test                      20 bp    DNA     circular SYN 01-JAN-2026\n\
                 FEATURES             Location/Qualifiers\n     \
                 misc_feature    1..20\n                     /label=\"all\"\n\
                 ORIGIN\n        1 acgtacgtac gtacgtacgt\n//\n";
    let r = gclab_core::seqio::genbank::parse(whole.as_bytes()).expect("whole file loads");
    assert_eq!(r.length(), 20);

    let cut = whole.replace(" gtacgtacgt\n//\n", "\n");
    let e = gclab_core::seqio::genbank::parse(cut.as_bytes()).expect_err("a truncated file is refused");
    assert!(e.message.contains("20") && e.message.contains("10"), "message names both lengths: {}", e.message);

    // A file whose LOCUS says nothing about the length still loads.
    let no_count = whole.replace("20 bp", "bp");
    assert!(gclab_core::seqio::genbank::parse(no_count.as_bytes()).is_ok());
}
