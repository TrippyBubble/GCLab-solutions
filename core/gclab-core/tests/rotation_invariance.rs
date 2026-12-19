//! Annotation must not depend on where a circular molecule is opened or on which strand a record is written in.
//! The same plasmid written from another origin used to get different hits: a gene across the origin was cut by
//! the end of the appended tail, and ties between overlapping hits fell differently (2026-12-19, 41 of 2,562
//! duplicate records of a RefSeq plasmid sample).

use gclab_core::annotation::{self, AnnotationHit, AnnotatorSettings};
use gclab_core::model::{dna, SeqRecord};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 { self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); self.0 >> 33 }
    fn bases(&mut self, n: usize) -> Vec<u8> { (0..n).map(|_| b"ACGT"[(self.next() % 4) as usize]).collect() }
}

fn element(name: &str) -> Vec<u8> {
    annotation::library().iter().find(|e| e.name == name).unwrap_or_else(|| panic!("{name} not in the library")).bases.clone()
}

/// A plasmid of library elements between random spacers; one coding gene has every third base changed, so that it
/// is found only through the protein.
fn plasmid() -> Vec<u8> {
    let mut g = Lcg(20261219);
    let mut s = vec![];
    for name in ["AmpR promoter", "bla", "pMB1 ori", "lacI", "EGFP", "CMV promoter", "SV40 ori", "CmR"] {
        let gap = 150 + (g.next() % 200) as usize;
        s.extend(g.bases(gap));
        let mut e = element(name);
        if name == "lacI" {
            for i in (2..e.len()).step_by(3) { e[i] = match e[i] { b'A' => b'G', b'G' => b'A', b'C' => b'T', _ => b'C' }; }
        }
        s.extend(e);
    }
    s
}

type Key = (String, i64, i64, i64, u64, i64, bool, bool);
fn keys(hits: &[AnnotationHit]) -> Vec<Key> {
    let mut v: Vec<Key> = hits.iter().map(|h| (h.element.name.clone(), h.start, h.length, h.strand, h.identity.to_bits(), h.missing, h.gapped, h.protein)).collect();
    v.sort();
    v
}

fn run(bases: &[u8], circular: bool) -> Vec<AnnotationHit> {
    let r = SeqRecord { circular, bases: bases.to_vec(), ..SeqRecord::default() };
    annotation::annotate(&r, annotation::library(), &AnnotatorSettings::default())
}

#[test]
fn least_rotation_matches_brute_force() {
    let mut g = Lcg(7);
    for len in 1..60 {
        for _ in 0..20 {
            let alphabet: &[u8] = if g.next() % 2 == 0 { b"AC" } else { b"ACGT" };
            let s: Vec<u8> = (0..len).map(|_| alphabet[(g.next() as usize) % alphabet.len()]).collect();
            let k = annotation::least_rotation(&s);
            let rot = |k: usize| [&s[k..], &s[..k]].concat();
            let best = (0..len).map(rot).min().unwrap();
            assert_eq!(rot(k), best, "{}", String::from_utf8_lossy(&s));
        }
    }
}

#[test]
fn circular_answer_ignores_origin_and_strand() {
    let s = plasmid();
    let n = s.len() as i64;
    let base = run(&s, true);
    assert!(base.iter().any(|h| h.protein), "the test molecule should exercise the protein search");
    assert!(base.len() >= 6, "{} hits", base.len());
    let mut g = Lcg(99);
    for _ in 0..12 {
        let t = (g.next() % s.len() as u64) as usize;
        let rotated = [&s[t..], &s[..t]].concat();
        // Back into the coordinates of `s`.
        let mut back = run(&rotated, true);
        for h in &mut back { h.start = (h.start + t as i64).rem_euclid(n); }
        assert_eq!(keys(&back), keys(&base), "rotation by {t}");
        let rc = dna::reverse_complement(&rotated);
        let mut back = run(&rc, true);
        for h in &mut back {
            let p = (n - h.start - h.length).rem_euclid(n);
            h.start = (p + t as i64).rem_euclid(n);
            h.strand = -h.strand;
        }
        assert_eq!(keys(&back), keys(&base), "reverse strand, rotation by {t}");
    }
}

#[test]
fn linear_answer_ignores_strand() {
    let s = plasmid();
    let n = s.len() as i64;
    let base = run(&s, false);
    let mut back = run(&dna::reverse_complement(&s), false);
    for h in &mut back { h.start = n - h.start - h.length; h.strand = -h.strand; }
    assert_eq!(keys(&back), keys(&base));
}

/// `annotate_many` annotates each molecule once and gives every record exactly what `annotate` gives it alone:
/// rotated and reverse-strand copies of one plasmid, a linear copy (a different molecule), and an unrelated record.
#[test]
fn annotate_many_equals_one_by_one() {
    let s = plasmid();
    let mut records = vec![];
    for (t, rc, circular) in [(0usize, false, true), (1234, false, true), (777, true, true), (0, true, false), (0, false, false)] {
        let mut b = [&s[t..], &s[..t]].concat();
        if rc { b = dna::reverse_complement(&b); }
        records.push(SeqRecord { circular, bases: b, ..SeqRecord::default() });
    }
    records.push(SeqRecord { circular: true, bases: Lcg(5).bases(3000), ..SeqRecord::default() });
    records.push(SeqRecord { circular: true, bases: b"ACGT".to_vec(), ..SeqRecord::default() });
    let many = annotation::annotate_many(&records, annotation::library(), &AnnotatorSettings::default());
    for (r, got) in records.iter().zip(&many) {
        let alone = annotation::annotate(r, annotation::library(), &AnnotatorSettings::default());
        assert_eq!(keys(got), keys(&alone));
        // Same order too, not only the same set.
        assert_eq!(got.iter().map(|h| (h.start, h.length)).collect::<Vec<_>>(), alone.iter().map(|h| (h.start, h.length)).collect::<Vec<_>>());
    }
}

/// The protein seeding: balanced is the default; on a plasmid whose protein-level hit is a strong one, fast, balanced
/// and exact give the same answer.
#[test]
fn protein_seeding_modes_keep_strong_hits() {
    use gclab_core::homology::Seeding;
    assert_eq!(AnnotatorSettings::default().protein_seeding, Seeding::Balanced);
    let r = SeqRecord { circular: true, bases: plasmid(), ..SeqRecord::default() };
    let with = |m: Seeding| annotation::annotate(&r, annotation::library(), &AnnotatorSettings { protein_seeding: m, ..AnnotatorSettings::default() });
    let exact = with(Seeding::Exact);
    assert!(exact.iter().any(|h| h.protein));
    assert_eq!(keys(&with(Seeding::Fast)), keys(&exact));
    assert_eq!(keys(&with(Seeding::Balanced)), keys(&exact));
    // The settings travel as JSON from the window: the names are camelCase strings.
    let v = serde_json::to_value(AnnotatorSettings::default()).unwrap();
    assert_eq!(v["proteinSeeding"], "balanced");
    let back: AnnotatorSettings = serde_json::from_value(serde_json::json!({ "proteinSeeding": "fast" })).unwrap();
    assert_eq!(back.protein_seeding, Seeding::Fast);
}
