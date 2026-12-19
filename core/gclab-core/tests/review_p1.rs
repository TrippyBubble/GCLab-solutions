//! Tests for the P1 remarks of the core review (section 4).

use gclab_core::model::{dna, SeqRecord};
use gclab_core::orf::{self, OrfSettings};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
    fn below(&mut self, n: usize) -> usize { (self.next() >> 11) as usize % n.max(1) }
    fn bases(&mut self, n: usize) -> Vec<u8> { (0..n).map(|_| b"ACGT"[self.below(4)]).collect() }
}

fn ring(bases: Vec<u8>) -> SeqRecord {
    let mut r = SeqRecord::default();
    r.circular = true;
    r.bases = bases;
    r
}

/// Non-nested frames of one strand of a ring by brute force: for every stop, the first start after the previous stop of
/// the same codon chain; a frame longer than one turn is not counted. The answer is (start on this strand, length).
fn outer_orfs(s: &[u8], min_length: i64) -> Vec<(i64, i64)> {
    let n = s.len();
    let codon = |p: usize| [s[p % n], s[(p + 1) % n], s[(p + 2) % n]];
    let is_stop = |c: [u8; 3]| matches!(&c, b"TAA" | b"TAG" | b"TGA");
    let chains: Vec<Vec<usize>> = if n % 3 == 0 { (0..3).map(|f| (0..n / 3).map(|k| f + 3 * k).collect()).collect() }
        else { vec![(0..n).map(|k| (3 * k) % n).collect()] };
    let mut out = vec![];
    for chain in chains {
        let m = chain.len();
        let stops: Vec<usize> = (0..m).filter(|&k| is_stop(codon(chain[k]))).collect();
        for &k in &stops {
            // The previous stop around the ring (with a single stop it is that stop itself, a full turn of the chain).
            let prev = stops.iter().rev().find(|&&q| q < k).copied().unwrap_or(*stops.last().unwrap());
            let span = if prev < k { k - prev } else { k + m - prev };
            let first = (1..span).map(|d| (prev + d) % m).find(|&j| &codon(chain[j]) == b"ATG");
            let Some(j) = first else { continue };
            let codons = ((k + m - j) % m) as i64;
            if codons * 3 + 3 > n as i64 { continue; }
            let length = codons * 3 + 3;
            if length >= min_length { out.push((chain[j] as i64, length)); }
        }
    }
    out
}

#[test]
fn p1_4_9_no_nested_start_when_outer_frame_exceeds_the_ring() {
    let mut rng = Rng(0x4_9);
    for _ in 0..3000 {
        let n = 40 + rng.below(160);
        let r = ring(rng.bases(n));
        let cfg = OrfSettings { min_length: 30, ..OrfSettings::default() };
        let mut got: Vec<(i64, i64, i64)> = orf::find(&r, &cfg).into_iter().map(|o| (o.strand, o.start, o.length)).collect();
        got.sort();
        let mut want = vec![];
        for strand in [1i64, -1] {
            let s = if strand > 0 { r.bases.clone() } else { dna::reverse_complement(&r.bases) };
            for (start, length) in outer_orfs(&s, 30) {
                let lo = if strand > 0 { start } else { (n as i64 - start - length).rem_euclid(n as i64) };
                want.push((strand, lo, length));
            }
        }
        want.sort();
        assert_eq!(got, want, "n = {n}, {}", String::from_utf8_lossy(&r.bases));
    }
    // A 46 bp ring on which the former core returned a nested frame 15→2 (+) of length 33: the outer start of the same
    // frame lies further than one turn. Now, without nested frames, it is absent; with nested frames it is present.
    let r = ring(b"AACGCGAGCGCCTTGATGTTACCATACGATGTGGAAAACGTTTGTT".to_vec());
    let cfg = OrfSettings { min_length: 30, ..OrfSettings::default() };
    assert!(orf::find(&r, &cfg).iter().all(|o| !(o.start == 15 && o.strand == 1)));
    let nested = OrfSettings { allow_nested: true, ..cfg.clone() };
    assert!(orf::find(&r, &nested).iter().any(|o| o.start == 15 && o.strand == 1 && o.length == 33));
}

// MARK: 4.13 — automatic orientation in multiple alignment is off by default

#[test]
fn p1_4_13_orientation_is_kept_by_default() {
    use gclab_core::msa::{self, Input, Settings};
    let mut rng = Rng(0x4_13);
    let x = rng.bases(120);
    let mut y = dna::reverse_complement(&x);
    y[30] = if y[30] == b'A' { b'C' } else { b'A' };
    let inputs = vec![Input { name: "x".into(), bases: x.clone() }, Input { name: "y".into(), bases: y.clone() }];
    // By default the rows stay on the strand they were given on (decision B4, as in MAFFT).
    let kept = msa::align(&inputs, &Settings::default()).unwrap();
    assert!(kept.rows.iter().all(|r| !r.flipped));
    assert_eq!(kept.rows[1].bases, y);
    // Flipping is enabled deliberately.
    let flipped = msa::align(&inputs, &Settings { adjust_direction: true, ..Settings::default() }).unwrap();
    assert_eq!(flipped.rows.iter().map(|r| r.flipped).collect::<Vec<_>>(), vec![false, true]);
    // A settings JSON without the field gives the default behaviour, that is, no flipping.
    let old: Settings = serde_json::from_str(r#"{"maxLength":60000}"#).unwrap();
    assert!(!old.adjust_direction);
}

// MARK: 4.6 — a binding site with a mismatch near the 5′ end

fn linear(bases: &[u8]) -> SeqRecord { let mut r = SeqRecord::default(); r.bases = bases.to_vec(); r }

#[test]
fn p1_4_6_site_with_a_mismatch_near_the_5_end_is_found() {
    use gclab_core::primers;
    let mut rng = Rng(0x4_6);
    let primer = b"CAGCCACTGGCAGATTTAAC".to_vec();
    // Minimal example from the review: the second site is CAGCCGCTGGCAGATTTAAC (a mismatch 5 nt from the 5′ end).
    let mut seq = rng.bases(300);
    seq.extend_from_slice(&primer);
    seq.extend(rng.bases(300));
    seq.extend_from_slice(b"CAGCCGCTGGCAGATTTAAC");
    seq.extend(rng.bases(300));
    let sites = primers::sites(&primer, &linear(&seq), 15, 4);
    assert_eq!(sites.len(), 2, "{sites:?}");
    let second = sites.iter().find(|s| s.mismatches == 1).unwrap();
    // 14 bases at the 3′ end match contiguously (start…end), while the primer binds over its whole length
    // (boundStart…boundEnd).
    assert_eq!((second.start, second.end, second.bound_start, second.bound_end, second.footprint, second.substitutions.len()), (626, 640, 620, 640, 20, 1));
    // A mismatch anywhere in the 5′ half is found; within the 10 bases at the 3′ end it is not.
    for at in 0..20usize {
        let mut other = primer.clone();
        other[at] = if other[at] == b'A' { b'G' } else { b'A' };
        let mut s2 = rng.bases(200);
        s2.extend_from_slice(&primer);
        s2.extend(rng.bases(200));
        s2.extend_from_slice(&other);
        s2.extend(rng.bases(200));
        let found = primers::sites(&primer, &linear(&s2), 15, 4).len();
        assert_eq!(found, if at < 10 { 2 } else { 1 }, "mismatch at position {at} from 5'-end");
    }
    // A mutagenesis primer: a substitution in the middle with 15 nt arms — found as a single site with a substitution,
    // as before.
    let template = rng.bases(400);
    let mut mutagenic = template[100..131].to_vec();
    mutagenic[15] = if mutagenic[15] == b'A' { b'T' } else { b'A' };
    let hits = primers::sites(&mutagenic, &linear(&template), 15, 4);
    assert_eq!(hits.len(), 1);
    assert_eq!((hits[0].bound_start, hits[0].bound_end, hits[0].mismatches, hits[0].footprint), (100, 131, 1, 31));
    // A 5′ tail that does not bind (a restriction site) is still not counted as mismatches.
    let mut tailed = b"GGTACCGAATTCAAGCTT".to_vec();
    tailed.extend_from_slice(&template[200..222]);
    let hits = primers::sites(&tailed, &linear(&template), 15, 4);
    assert_eq!(hits.len(), 1);
    // (The footprint may be slightly longer than 22 if the end of the tail happens to match the template.)
    assert!(hits[0].mismatches == 0 && hits[0].footprint >= 22 && hits[0].footprint < 30, "{:?}", hits[0]);
}

// MARK: 4.7 — a partial clone against a reference containing a repeat

#[test]
fn p1_4_7_partial_clone_is_not_pulled_to_a_far_repeat_copy() {
    use gclab_core::annotation::Kind;
    use gclab_core::clone_compare::{self, Settings};
    let mut rng = Rng(0x4_7);
    let mutate = |s: &[u8], rng: &mut Rng| -> Vec<u8> {
        s.iter().map(|&b| if rng.below(100) == 0 { b"ACGT"[(b"ACGT".iter().position(|&c| c == b).unwrap() + 1 + rng.below(3)) % 4] } else { b }).collect()
    };
    let mut cases = 0;
    for t in 0..40 {
        // Reference: A + R + B + R' + C, where the repeat copies R and R' differ by 1 %; the clone is a window whose
        // edge lies inside the repeat, plus a genuine insertion in the middle.
        let mut piece = |lo: usize, spread: usize| { let k = lo + rng.below(spread); rng.bases(k) };
        let repeat = piece(300, 600);
        let (a, b, c) = (piece(500, 2500), piece(500, 2500), piece(500, 2500));
        let copy = mutate(&repeat, &mut rng);
        let mut reference = a.clone(); reference.extend(&repeat); reference.extend(&b); reference.extend(&copy); reference.extend(&c);
        let n = reference.len();
        let at = if t % 2 == 0 { a.len() } else { a.len() + repeat.len() + b.len() };
        let (lo, hi) = if t % 4 < 2 { let lo = at + rng.below(repeat.len() / 2); (lo, (lo + 600 + rng.below(900)).min(n)) }
            else { let hi = at + repeat.len() / 2 + rng.below(repeat.len() / 2); ((hi as i64 - 600 - rng.below(900) as i64).max(0) as usize, hi) };
        let mut clone = reference[lo..hi].to_vec();
        let inserted = rng.bases(30);
        let middle = clone.len() / 2;
        clone.splice(middle..middle, inserted.iter().copied());
        let mut r = SeqRecord::default(); r.circular = true; r.bases = reference;
        let mut k = SeqRecord::default(); k.bases = clone;
        let row = clone_compare::row(&k, 0, &r, &Settings::default());
        assert_eq!(row.differences.len(), 1, "case {t}: {:?}", row.differences.iter().map(|d| d.label.clone()).collect::<Vec<_>>());
        assert_eq!(row.differences[0].kind, Kind::Insertion);
        assert_eq!(row.differences[0].clone.len(), 30);
        assert_eq!((row.covered_start, row.covered_length), (lo as i64, (hi - lo) as i64));
        cases += 1;
    }
    assert_eq!(cases, 40);
}

// MARK: 4.11 — Golden Gate with a donor carrying two cassettes

#[test]
fn p1_4_11_golden_gate_uses_every_fragment_of_every_input() {
    use gclab_core::assembly;
    use gclab_core::enzymes;
    let bsa = enzymes::named("BsaI").expect("BsaI").clone();
    let mut rng = Rng(0x4_11);
    // The same scheme as in the Golden Gate test: the target is the ring v + i1 + i2, with the BsaI sites outside.
    let (v, i1, i2, stuffer) = (rng.bases(2000), rng.bases(600), rng.bases(500), rng.bases(50));
    let cat = |xs: &[&[u8]]| -> Vec<u8> { xs.iter().flat_map(|x| x.iter().copied()).collect() };
    let mut vector = SeqRecord::default(); vector.name = "vector".into(); vector.circular = true;
    vector.bases = cat(&[&v, &i1[..4], b"TGAGACC", &stuffer, b"GGTCTCA"]);
    let part1 = cat(&[b"AAGGTCTCA", &i1, &i2[..4], b"TGAGACCAA"]);
    let part2 = cat(&[b"AAGGTCTCA", &i2, &v[..4], b"TGAGACCAA"]);
    // Both cassettes in a single donor plasmid.
    let mut donor = SeqRecord::default(); donor.name = "donor".into(); donor.circular = true;
    donor.bases = cat(&[&part1, &rng.bases(300), &part2, &rng.bases(1200)]);
    let (products, notes) = assembly::golden_gate(&[vector.clone(), donor.clone()], &bsa);
    assert_eq!(products.len(), 1, "{notes:?}");
    let p = &products[0];
    assert!(p.record.circular);
    assert_eq!(p.record.length(), 3100);
    assert_eq!(assembly::canonical(&p.record.bases, true), assembly::canonical(&cat(&[&v, &i1, &i2]), true));
    assert!(enzymes::sites(&bsa, &p.record).is_empty());
    assert_eq!(p.junctions.len(), 3);
    assert_eq!(p.order.iter().filter(|s| s.name.starts_with("donor")).count(), 2);
    // The same cassettes as separate molecules give the same product (the former case).
    let mut a = SeqRecord::default(); a.name = "part1".into(); a.bases = part1.clone();
    let mut b = SeqRecord::default(); b.name = "part2".into(); b.bases = part2.clone();
    let (same, _) = assembly::golden_gate(&[vector, a, b], &bsa);
    assert_eq!(same.len(), 1);
    assert_eq!(assembly::canonical(&same[0].record.bases, true), assembly::canonical(&p.record.bases, true));
}

#[test]
fn fixset_gibson_uses_both_amplicons_of_one_template() {
    // Gibson: a vector and two amplicons from one template (a single source). The assembly took one fragment per source,
    // so the ring did not come out (acceptance set, §4.11: 0 of 30).
    use gclab_core::assembly::{self, AssemblyPart, DnaEnd};
    use gclab_core::thermo::TmConditions;
    let mut rng = Rng(0x4_11b);
    let (v, template) = (rng.bases(2000), rng.bases(3000));
    let (a1, a2) = (template[100..900].to_vec(), template[1500..2300].to_vec());
    let cat = |xs: &[&[u8]]| -> Vec<u8> { xs.iter().flat_map(|x| x.iter().copied()).collect() };
    let part = |name: &str, bases: Vec<u8>, source: &str| {
        let mut r = SeqRecord::default(); r.name = name.into(); r.bases = bases;
        AssemblyPart::new(name, &r, DnaEnd::default(), DnaEnd::default(), Some(source))
    };
    // Overlaps of 25 nt: vector + the start of a1, a1 + the start of a2, a2 + the start of the vector.
    let parts = [part("vector", cat(&[&v, &a1[..25]]), "pVec"), part("a1", cat(&[&a1, &a2[..25]]), "template"),
                 part("a2", cat(&[&a2, &v[..25]]), "template")];
    let products = assembly::clone_by_overlap(&parts, 15, 60, &TmConditions::default());
    let p = products.first().unwrap_or_else(|| panic!("no product"));
    assert!(p.record.circular && p.record.length() == 3600, "{:?}", products.iter().map(|p| (p.record.circular, p.record.length())).collect::<Vec<_>>());
    assert_eq!(assembly::canonical(&p.record.bases, true), assembly::canonical(&cat(&[&v, &a1, &a2]), true));
    assert_eq!(p.order.iter().filter(|s| s.source == "template").count(), 2);
    assert_eq!(p.junctions.len(), 3);
    // One source per fragment is the former case, with the same product.
    let separate = [parts[0].clone(), part("a1", parts[1].record.bases.clone(), "t1"), part("a2", parts[2].record.bases.clone(), "t2")];
    let same = assembly::clone_by_overlap(&separate, 15, 60, &TmConditions::default());
    assert_eq!(assembly::canonical(&same[0].record.bases, true), assembly::canonical(&p.record.bases, true));
}

// MARK: 4.3, 4.4 — annotation against the library

use gclab_core::annotation::{self, AnnotatorSettings};

/// A library element of medium length (not composite, without a generic name) that is found alone as an exact copy: with
/// no other library elements inside or around it (otherwise a piece may legitimately go to a neighbour, for example
/// "AmpR" — the promoter and bla).
fn some_element(min: usize, max: usize, skip: usize) -> annotation::KnownElement {
    let mut rng = Rng(0x5eed);
    annotation::library().iter()
        .filter(|e| e.bases.len() >= min && e.bases.len() <= max && !annotation::composite(e) && e.kind != "misc_feature" && !annotation::generic(&e.name))
        .filter(|e| {
            let record = linear(&[rng.bases(1000), e.bases.clone(), rng.bases(1000)].concat());
            let hits = annotation::annotate(&record, annotation::library(), &AnnotatorSettings::default());
            hits.len() == 1 && hits[0].element.bases == e.bases
        })
        .nth(skip).expect("element of the right length").clone()
}

fn found(hits: &[annotation::AnnotationHit], e: &annotation::KnownElement, at: (i64, i64)) -> Option<annotation::AnnotationHit> {
    hits.iter().find(|h| {
        // The same element, or another record under the same name (for a variant with the same start the piece lands
        // the same way).
        let same = h.element.bases == e.bases || h.element.bases == dna::reverse_complement(&e.bases) || h.element.name == e.name;
        let shared = (h.start + h.length).min(at.1) - h.start.max(at.0);
        same && shared as f64 >= 0.8 * (at.1 - at.0) as f64 && shared as f64 >= 0.8 * h.length as f64
    }).cloned()
}

#[test]
fn p1_4_3_element_with_indels_or_as_a_fragment_is_found() {
    let mut rng = Rng(0x4_3);
    // The former search: without gaps and without the protein search (it finds a frameshifted gene on its own anyway —
    // by the longest part of the protein that stayed in frame).
    let old = AnnotatorSettings { gapped: false, protein: false, ..AnnotatorSettings::default() };
    let new = AnnotatorSettings::default();
    for k in 0..6 {
        let e = some_element(400, 1500, k * 7);
        let mut body = e.bases.clone();
        // Three insertions and deletions of 1–6 nt in the middle of the element.
        for _ in 0..3 {
            let at = body.len() / 5 + rng.below(3 * body.len() / 5);
            if rng.below(2) == 0 { body.drain(at..(at + 1 + rng.below(6)).min(body.len())); }
            else { let k = 1 + rng.below(6); let extra = rng.bases(k); body.splice(at..at, extra); }
        }
        let left = rng.bases(2000);
        let record = linear(&[left.clone(), body.clone(), rng.bases(2000)].concat());
        let at = (left.len() as i64, (left.len() + body.len()) as i64);
        assert!(found(&annotation::annotate(&record, annotation::library(), &old), &e, at).is_none(), "{}: was not found without gaps", e.name);
        let hit = found(&annotation::annotate(&record, annotation::library(), &new), &e, at).unwrap_or_else(|| panic!("{}: not found with insertions", e.name));
        assert!(hit.gapped && hit.identity >= 90.0, "{}: {:?}", e.name, hit);
        // A piece covering 70 % of the element.
        let piece = &e.bases[..e.bases.len() * 7 / 10];
        let record = linear(&[left.clone(), piece.to_vec(), rng.bases(2000)].concat());
        let at = (left.len() as i64, (left.len() + piece.len()) as i64);
        let hit = found(&annotation::annotate(&record, annotation::library(), &new), &e, at).unwrap_or_else(|| panic!("{}: partial not found", e.name));
        assert!(hit.missing > 0, "{}: partial marked as incomplete", e.name);
    }
}

#[test]
fn p1_4_3_fragment_across_the_ring_origin_is_one_hit() {
    // A piece of an element lying across the origin of the ring gives one hit, not two (one from the tail and one from
    // the start).
    let mut rng = Rng(0x4_31);
    let e = some_element(500, 1200, 3);
    // Before the origin of the ring there are 10 nt of the piece and after it the rest: both the tail "across the joint"
    // and the single part after the origin pass the piece threshold (this used to give two hits for one place).
    let piece = &e.bases[..e.bases.len() * 7 / 10];
    let before = 10;
    let middle = rng.bases(3000);
    let bases = [piece[before..].to_vec(), middle, piece[..before].to_vec()].concat();
    let hits = annotation::annotate(&ring(bases), annotation::library(), &AnnotatorSettings::default());
    let same: Vec<_> = hits.iter().filter(|h| h.element.bases == e.bases).collect();
    assert_eq!(same.len(), 1, "{same:?}");
}

#[test]
fn p1_4_4_library_holds_each_sequence_once_with_tidy_names() {
    let lib = annotation::library();
    let mut seen = std::collections::HashSet::new();
    for e in lib {
        let other = dna::reverse_complement(&e.bases);
        let key = if other < e.bases { other } else { e.bases.clone() };
        assert!(seen.insert(key), "sequence “{}” is in the database twice", e.name);
        assert!(!e.name.contains('\\'), "escaping in the name “{}”", e.name);
    }
    assert!(lib.iter().all(|e| e.name != "aadA (kanamycin resistance) gene"));
    let kan = lib.iter().find(|e| e.name == "aph(3')-IIIa (kanamycin resistance)").expect("aph(3')-IIIa");
    assert_eq!(kan.bases.len(), 795);
    // A generic name yields to a specific synonym.
    let hidden = |n: &str| annotation::uninformative(n) || annotation::looks_like_vector_name(n);
    assert!(lib.iter().filter(|e| !e.synonyms.is_empty()).all(|e| !annotation::generic(&e.name) || e.synonyms.iter().all(|s| annotation::generic(s) || hidden(s))));
}

#[test]
fn p1_4_4_composite_elements_are_skipped_by_default() {
    let lib = annotation::library();
    // The shortest composite one that annotation does not skip by name (a vector record "M13mp19", "derived from …").
    let named = |e: &&annotation::KnownElement| !annotation::uninformative(&e.name) && !annotation::looks_like_vector_name(&e.name);
    let composite = lib.iter().filter(|e| annotation::composite(e) && e.bases.len() < 6000).filter(named).min_by_key(|e| e.bases.len()).expect("compound element").clone();
    let mut rng = Rng(0x4_4);
    let record = linear(&[rng.bases(1500), composite.bases.clone(), rng.bases(1500)].concat());
    let hits = annotation::annotate(&record, lib, &AnnotatorSettings::default());
    assert!(hits.iter().all(|h| h.element.bases != composite.bases), "compound “{}” is not shown", composite.name);
    assert!(!hits.is_empty(), "its parts are found");
    let all = annotation::annotate(&record, lib, &AnnotatorSettings { skip_composites: false, ..AnnotatorSettings::default() });
    assert!(all.iter().any(|h| h.element.bases == composite.bases), "is found with skipping off");
}

// MARK: 4.2 — gene finding in a GC-rich genome

use gclab_core::genefinder::{self, GeneFinderOutcome, GeneFinderSettings};

/// A synthetic genome: genes with GC shifted towards the third codon position (as in GC-rich bacteria), with GC-rich
/// gaps between them. The answer is the molecule and the stops of the genes (strand, the right end on + or the left
/// on −).
fn gc_rich_genome(rng: &mut Rng, genes: usize) -> (SeqRecord, std::collections::HashSet<(i64, i64)>) {
    genome(rng, genes, 65, |_| [70, 45, 95])
}

/// A synthetic genome with a given GC fraction (in per cent) for the gaps and given GC fractions per codon position for
/// each gene.
fn genome(rng: &mut Rng, genes: usize, gap_gc: usize, codon_gc: impl Fn(&mut Rng) -> [usize; 3]) -> (SeqRecord, std::collections::HashSet<(i64, i64)>) {
    let stops = [b"TAA", b"TAG", b"TGA"];
    let pick = |rng: &mut Rng, gc: usize| -> u8 { if rng.below(100) < gc { b"GC"[rng.below(2)] } else { b"AT"[rng.below(2)] } };
    let mut seq: Vec<u8> = vec![];
    let mut truth = std::collections::HashSet::new();
    for _ in 0..genes {
        let gap: Vec<u8> = (0..20 + rng.below(100)).map(|_| pick(rng, gap_gc)).collect();
        seq.extend(&gap);
        let mut gene = b"ATG".to_vec();
        let codons = 150 + rng.below(250);
        let w = codon_gc(rng);
        let mut made = 0;
        while made < codons {
            let c = [pick(rng, w[0]), pick(rng, w[1]), pick(rng, w[2])];
            if stops.iter().any(|s| **s == c) { continue; }
            gene.extend(c); made += 1;
        }
        gene.extend(stops[rng.below(3)]);
        let piece = [b"AGGAGG".to_vec(), (0..7).map(|_| pick(rng, gap_gc)).collect(), gene].concat();
        if rng.below(2) == 0 {
            seq.extend(&piece);
            truth.insert((1, seq.len() as i64));
        } else {
            truth.insert((-1, seq.len() as i64));
            seq.extend(dna::reverse_complement(&piece));
        }
    }
    (linear(&seq), truth)
}

#[test]
fn p1_4_2_shadow_frames_do_not_replace_genes_at_high_gc() {
    let mut rng = Rng(0x4_2);
    let (record, truth) = gc_rich_genome(&mut rng, 160);
    let stop = |o: &gclab_core::orf::Orf| if o.strand > 0 { (1, o.end) } else { (-1, o.start) };
    let run = |cfg: &GeneFinderSettings| -> Vec<(i64, i64)> {
        match genefinder::find(&record, cfg) {
            GeneFinderOutcome::Predicted { prediction } => prediction.genes.iter().filter(|g| g.overlaps.is_empty()).map(|g| stop(&g.best.orf)).collect(),
            GeneFinderOutcome::NotEnoughData { .. } => panic!("too little data"),
        }
    };
    let new = run(&GeneFinderSettings::default());
    let hit = new.iter().filter(|s| truth.contains(s)).count();
    let sensitivity = hit as f64 / truth.len() as f64;
    let precision = hit as f64 / new.len().max(1) as f64;
    assert!(sensitivity >= 0.9 && precision >= 0.95, "new selection: found {sensitivity:.3}, precision {precision:.3}");
    let old = run(&GeneFinderSettings { resolve_overlaps: false, ..GeneFinderSettings::default() });
    let old_hit = old.iter().filter(|s| truth.contains(s)).count();
    assert!(old_hit < hit, "the previous selection without overlaps found fewer: {old_hit} versus {hit}");
}

/// An AT-rich genome (GC around 35 %, as in H. pylori and M. genitalium): in the genes the third codon position is
/// sometimes poorer than the second and sometimes richer. The mirrored GC-skew rule (the third position being the
/// poorest) filtered such genes out of the training, and the overlap resolution then lost them as shadows (acceptance
/// set, §4.2 and §4.12). The overlap resolution must not find fewer than the former selection without overlaps.
#[test]
fn p1_4_2_at_rich_genes_are_not_lost() {
    let mut rng = Rng(0x4_2A7);
    let (record, truth) = genome(&mut rng, 160, 28, |rng| [48, 34, 20 + rng.below(30)]);
    let stop = |o: &gclab_core::orf::Orf| if o.strand > 0 { (1, o.end) } else { (-1, o.start) };
    let run = |cfg: &GeneFinderSettings| -> Vec<(i64, i64)> {
        match genefinder::find(&record, cfg) {
            GeneFinderOutcome::Predicted { prediction } => prediction.genes.iter().filter(|g| g.overlaps.is_empty()).map(|g| stop(&g.best.orf)).collect(),
            GeneFinderOutcome::NotEnoughData { .. } => panic!("too little data"),
        }
    };
    let new = run(&GeneFinderSettings::default());
    let old = run(&GeneFinderSettings { resolve_overlaps: false, ..GeneFinderSettings::default() });
    let hits = |v: &[(i64, i64)]| v.iter().filter(|s| truth.contains(s)).count();
    let (hit, old_hit) = (hits(&new), hits(&old));
    eprintln!("AT: overlap resolution {hit} of {} (reported {}), previous selection {old_hit} (reported {})", truth.len(), new.len(), old.len());
    assert!(hit >= old_hit, "overlap resolution lost genes: {hit} versus {old_hit} of {}", truth.len());
}

// MARK: 4.14 — the "thorough" mode of multiple alignment

use gclab_core::msa::{self, Refinement};

/// Sequences generated along a random tree with substitutions and insertions/deletions; every base carries the number of
/// its original position, and from these the true alignment is known.
fn evolve(rng: &mut Rng, leaves: usize, length: usize, rate: f64) -> Vec<Vec<(usize, u8)>> {
    let mut counter = length;
    let root: Vec<(usize, u8)> = (0..length).map(|i| (i, b"ACGT"[rng.below(4)])).collect();
    let mut branch = |rng: &mut Rng, seq: &[(usize, u8)], t: f64| -> Vec<(usize, u8)> {
        let mut out = vec![];
        let chance = |rng: &mut Rng| (rng.next() >> 11) as f64 / (1u64 << 53) as f64;
        for &(id, b) in seq {
            let r = chance(rng);
            if r < t * 0.075 { continue; }
            let base = if r < t { loop { let c = b"ACGT"[rng.below(4)]; if c != b { break c; } } } else { b };
            out.push((id, base));
            if chance(rng) < t * 0.075 { for _ in 0..1 + rng.below(4) { out.push((counter, b"ACGT"[rng.below(4)])); counter += 1; } }
        }
        out
    };
    let mut nodes = vec![root];
    while nodes.len() < leaves {
        let k = rng.below(nodes.len());
        let parent = nodes.remove(k);
        let t1 = rate * (0.5 + (rng.below(1000) as f64) / 1000.0);
        let t2 = rate * (0.5 + (rng.below(1000) as f64) / 1000.0);
        let a = branch(rng, &parent, t1);
        let b = branch(rng, &parent, t2);
        nodes.push(a); nodes.push(b);
    }
    nodes.iter().map(|x| branch(rng, x, rate * 0.5)).collect()
}

/// The fraction of true base pairs that stand in the same column (SP).
fn sum_of_pairs_score(leaves: &[Vec<(usize, u8)>], aligned: &[Vec<u8>]) -> f64 {
    let ids: Vec<Vec<Option<usize>>> = aligned.iter().zip(leaves).map(|(row, leaf)| {
        let mut k = 0;
        row.iter().map(|&c| if c == b'-' { None } else { k += 1; Some(leaf[k - 1].0) }).collect()
    }).collect();
    let (mut truth, mut got) = (0usize, 0usize);
    for i in 0..leaves.len() {
        for j in (i + 1)..leaves.len() {
            let other: std::collections::HashSet<usize> = leaves[j].iter().map(|x| x.0).collect();
            truth += leaves[i].iter().filter(|x| other.contains(&x.0)).count();
            got += (0..aligned[0].len()).filter(|&c| ids[i][c].is_some() && ids[i][c] == ids[j][c]).count();
        }
    }
    got as f64 / truth.max(1) as f64
}

fn msa_inputs(leaves: &[Vec<(usize, u8)>]) -> Vec<msa::Input> {
    leaves.iter().enumerate().map(|(k, l)| msa::Input { name: format!("s{k}"), bases: l.iter().map(|x| x.1).collect() }).collect()
}

#[test]
fn p1_4_14_thorough_mode_recovers_more_true_pairs_on_divergent_sets() {
    let mut rng = Rng(0x4_14);
    let (mut fast, mut thorough) = (0.0, 0.0);
    let sets = 8;
    for _ in 0..sets {
        let (count, length) = (6 + rng.below(6), 150 + rng.below(150));
        let leaves = evolve(&mut rng, count, length, 0.15);
        let inputs = msa_inputs(&leaves);
        let run = |mode: Refinement| msa::align(&inputs, &msa::Settings { adjust_direction: false, refinement: mode, ..msa::Settings::default() }).expect("msa");
        let (a, b) = (run(Refinement::Fast), run(Refinement::Thorough));
        assert!(!a.thorough && b.thorough);
        fast += sum_of_pairs_score(&leaves, &a.rows.iter().map(|r| r.aligned.clone()).collect::<Vec<_>>());
        thorough += sum_of_pairs_score(&leaves, &b.rows.iter().map(|r| r.aligned.clone()).collect::<Vec<_>>());
        // The alignment preserves the sequences themselves.
        for (row, input) in b.rows.iter().zip(&inputs) { assert_eq!(row.aligned.iter().copied().filter(|&c| c != b'-').collect::<Vec<_>>(), input.bases); }
    }
    let (fast, thorough) = (fast / sets as f64, thorough / sets as f64);
    assert!(thorough > fast + 0.05, "SP “accurate” {thorough:.3} versus “fast” {fast:.3}");
}

#[test]
fn p1_4_14_table_limit_in_both_modes() {
    // Every row is within the 8 nt limit. The fast mode builds a profile with gaps spanning 9 columns, and the table of
    // the next merge is larger than the pairwise alignment table at the limit: an explicit "tooLarge" error. The
    // "thorough" mode fits the same rows into 8 columns, and none of its tables exceeds the limit: an alignment is
    // produced.
    let inputs: Vec<msa::Input> = ["GCAGACAA", "CTAATACG", "ATAAGC"].iter().enumerate()
        .map(|(k, b)| msa::Input { name: k.to_string(), bases: b.as_bytes().to_vec() }).collect();
    let tiny = |mode: Refinement| msa::Settings { max_length: 8, refinement: mode, ..msa::Settings::default() };
    let e = msa::align(&inputs, &tiny(Refinement::Fast)).expect_err("limit");
    assert_eq!(e.value, serde_json::json!({"tooLarge": {"columns": 9, "limit": 8}}), "{}", e.message);
    for mode in [Refinement::Thorough, Refinement::Auto] {
        let a = msa::align(&inputs, &tiny(mode)).expect("accurate");
        assert!(a.thorough && a.columns.len() <= 8, "{mode:?}: {} columns", a.columns.len());
    }
}

#[test]
fn p1_4_14_auto_mode_and_limits() {
    let mut rng = Rng(0x4_141);
    // "auto" picks "thorough" for any set that fits the mode, closely related ones included: measured on 300 Rfam seed
    // families (2026-12-19), "thorough" everywhere it fits gave an SP of 0.922 against 0.913 when the identity decided
    // at 80 % and 0.878 for "fast" (see `msa::THOROUGH_BELOW`).
    let close = msa_inputs(&evolve(&mut rng, 6, 300, 0.01));
    let auto = msa::align(&close, &msa::Settings::default()).expect("msa");
    assert!(auto.thorough);
    let far = msa_inputs(&evolve(&mut rng, 6, 300, 0.2));
    assert!(msa::align(&far, &msa::Settings { adjust_direction: false, ..msa::Settings::default() }).expect("msa").thorough);
    // Beyond the cell budget of the "auto" mode the computation runs fast, and the answer is then the "fast" one.
    let big: Vec<msa::Input> = (0..20).map(|k| msa::Input { name: format!("b{k}"), bases: rng.bases(1900) }).collect();
    assert!(gclab_core::msa_consistency::cells(&big.iter().map(|i| i.bases.clone()).collect::<Vec<_>>()) > gclab_core::msa_consistency::AUTO_MAX_CELLS);
    let auto_big = msa::align(&big, &msa::Settings { adjust_direction: false, ..msa::Settings::default() }).expect("msa");
    let fast_big = msa::align(&big, &msa::Settings { adjust_direction: false, refinement: Refinement::Fast, ..msa::Settings::default() }).expect("msa");
    assert!(!auto_big.thorough);
    assert_eq!(auto_big.rows.iter().map(|r| &r.aligned).collect::<Vec<_>>(), fast_big.rows.iter().map(|r| &r.aligned).collect::<Vec<_>>());
    // Beyond the limit on the number of rows the "thorough" mode is not switched on and the computation runs fast.
    let many: Vec<msa::Input> = (0..gclab_core::msa_consistency::MAX_ROWS + 1).map(|k| msa::Input { name: format!("s{k}"), bases: rng.bases(60) }).collect();
    assert!(!msa::align(&many, &msa::Settings { adjust_direction: false, refinement: Refinement::Thorough, ..msa::Settings::default() }).expect("msa").thorough);
}

#[test]
fn p1_4_14_posterior_of_identical_sequences_is_the_diagonal() {
    let mut rng = Rng(0x4_142);
    let x = rng.bases(200);
    let p = gclab_core::msa_consistency::posterior(&x, &x, 0.95, gclab_core::msa_consistency::Gaps { open: 0.02, extend: 0.6 }, None);
    for (a, row) in p.iter().enumerate() {
        let diagonal = row.iter().find(|e| e.0 as usize == a).map_or(0.0, |e| e.1);
        assert!(diagonal > 0.9, "base {a}: {diagonal}");
        let total: f32 = row.iter().map(|e| e.1).sum();
        assert!(total <= 1.0 + 1e-3, "row probability sum {a}: {total}");
    }
}

#[test]
fn p1_4_4_gateway_sites_and_ocs_terminator_are_found() {
    let lib = annotation::library();
    let get = |name: &str| lib.iter().find(|e| e.name == name).unwrap_or_else(|| panic!("“{name}” not in the database")).clone();
    let (b1, b2, r1, r2, ocs) = (get("attB1"), get("attB2"), get("attR1"), get("attR2"), get("OCS terminator"));
    assert_eq!([b1.bases.len(), b2.bases.len(), r1.bases.len(), r2.bases.len(), ocs.bases.len()], [25, 25, 125, 125, 708]);
    // A clone after recombination (attB1 — insert — attB2 on the reverse strand), a destination vector (attR1 —
    // cassette — attR2 on the reverse strand) and the OCS terminator in one molecule among random sequence.
    let mut rng = Rng(0x4_44);
    let mut bases = rng.bases(400);
    let place = |bases: &mut Vec<u8>, e: &annotation::KnownElement, reverse: bool, rng: &mut Rng| {
        let at = bases.len() as i64;
        bases.extend(if reverse { dna::reverse_complement(&e.bases) } else { e.bases.clone() });
        bases.extend(rng.bases(500));
        (at, at + e.bases.len() as i64)
    };
    let places = [(b1.clone(), place(&mut bases, &b1, false, &mut rng)), (b2.clone(), place(&mut bases, &b2, true, &mut rng)),
                  (r1.clone(), place(&mut bases, &r1, false, &mut rng)), (r2.clone(), place(&mut bases, &r2, true, &mut rng)),
                  (ocs.clone(), place(&mut bases, &ocs, false, &mut rng))];
    let hits = annotation::annotate(&ring(bases), lib, &AnnotatorSettings::default());
    for (e, at) in &places {
        let hit = found(&hits, e, *at).unwrap_or_else(|| panic!("“{}” not found: {hits:?}", e.name));
        assert!(hit.exact() && hit.element.name == e.name, "«{}»: {hit:?}", e.name);
    }
    // attR1 and attR2 contain the shared attP arm (100 nt) and the start of attB: at the place of one site the other is
    // not shown.
    assert_eq!(hits.len(), places.len(), "{:?}", hits.iter().map(|h| (&h.element.name, h.start, h.length)).collect::<Vec<_>>());
}

// MARK: Acceptance set: annotation regressions after P1

#[test]
fn fixset_region_record_does_not_hide_its_gene() {
    // "MCS-2; derived from pBBR1" (1245 nt, misc_feature) entirely contains nptII and used to beat it on length: in
    // pBBR1 vectors nptII was not found (controls 4.4-lbl, 4.3-con-0115). Such a record is now composite.
    let lib = annotation::library();
    let region = lib.iter().find(|e| e.bases.len() == 1245 && e.synonyms.iter().chain([&e.name]).any(|n| n.contains("pBBR1"))).expect("pBBR1 region").clone();
    assert!(annotation::composite(&region), "“{}” compound", region.name);
    let mut rng = Rng(0xbb_1);
    let record = ring([rng.bases(1500), region.bases.clone(), rng.bases(1500)].concat());
    let hits = annotation::annotate(&record, lib, &AnnotatorSettings::default());
    assert!(hits.iter().all(|h| h.element.bases != region.bases), "{hits:?}");
    let npt = hits.iter().find(|h| h.element.name == "nptII").unwrap_or_else(|| panic!("nptII not found: {hits:?}"));
    assert!(npt.exact() && npt.element.bases.len() == 795 && npt.start >= 1500 && npt.start + npt.length <= 1500 + 1245, "{npt:?}");
}

#[test]
fn fixset_full_record_beats_its_truncated_copy() {
    // The library contains truncated records of the same element: ampR 663 nt is the last 663 nt of bla 861 nt, and p15A
    // ori 546 nt lies inside p15A ORI 826 nt. With a single substitution outside the short record, the short one beat the
    // full one on identity (bla was found with an overlap of 0.77, 4.3-con-0050; p15A with 0.66). The full record with the
    // substitution must win.
    let lib = annotation::library();
    for (short, long) in [(("ampR", 663), 861), (("p15A ori", 546), 826)] {
        let s = lib.iter().find(|e| e.name == short.0 && e.bases.len() == short.1).unwrap_or_else(|| panic!("{short:?}")).clone();
        let l = lib.iter().filter(|e| e.bases.len() == long && !annotation::composite(e))
            .find(|e| e.bases.windows(s.bases.len()).any(|w| w == s.bases.as_slice()) || e.bases.windows(s.bases.len()).any(|w| w == dna::reverse_complement(&s.bases).as_slice()))
            .unwrap_or_else(|| panic!("full entry for {short:?}")).clone();
        let inner = l.bases.windows(s.bases.len()).position(|w| w == s.bases.as_slice() || w == dna::reverse_complement(&s.bases).as_slice()).unwrap();
        // A substitution in the part of the full record that the short one does not contain.
        let at = if inner > 20 { inner / 2 } else { inner + s.bases.len() + (long - inner - s.bases.len()) / 2 };
        let mut body = l.bases.clone();
        body[at] = if body[at] == b'A' { b'C' } else { b'A' };
        let mut rng = Rng(0x4_3c);
        let left = rng.bases(1500);
        let record = linear(&[left.clone(), body, rng.bases(1500)].concat());
        let hits = annotation::annotate(&record, lib, &AnnotatorSettings::default());
        let here: Vec<_> = hits.iter().filter(|h| h.start < 1500 + long as i64 && h.start + h.length > 1500).collect();
        let full = here.iter().find(|h| h.element.bases.len() == long && h.length == long as i64)
            .unwrap_or_else(|| panic!("{}: full entry not chosen: {:?}", l.name, here.iter().map(|h| (&h.element.name, h.length, h.identity)).collect::<Vec<_>>()));
        assert!(full.identity > 99.8 && full.identity < 100.0, "{full:?}");
        assert!(here.iter().all(|h| h.element.bases != s.bases), "{}: the short entry is not shown", s.name);
    }
}

#[test]
fn fixset_short_elements_are_not_found_with_gaps() {
    // Short tags (6xHis and the thrombin site, 18 nt each) were found in random sequence by a gapped alignment (3 negative
    // controls of the set). An element shorter than GAPPED_MIN_ELEMENT is searched along a single diagonal only: an exact
    // copy and a copy with one substitution are found, a copy with a deleted base is not.
    let e = some_element(18, annotation::GAPPED_MIN_ELEMENT - 1, 0);
    let mut rng = Rng(0x4_3d);
    let left = rng.bases(1000);
    let at = (left.len() as i64, (left.len() + e.bases.len()) as i64);
    let with = |body: Vec<u8>, rng: &mut Rng| annotation::annotate(&linear(&[left.clone(), body, rng.bases(1000)].concat()), annotation::library(), &AnnotatorSettings::default());
    assert!(found(&with(e.bases.clone(), &mut rng), &e, at).is_some_and(|h| h.exact()), "{}: exact copy", e.name);
    let mut changed = e.bases.clone();
    let middle = changed.len() / 2;
    changed[middle] = if changed[middle] == b'A' { b'C' } else { b'A' };
    assert!(found(&with(changed, &mut rng), &e, at).is_some(), "{}: copy with a substitution", e.name);
    let mut shorter = e.bases.clone();
    shorter.remove(middle);
    let hits = with(shorter, &mut rng);
    assert!(found(&hits, &e, at).is_none() && hits.iter().all(|h| !h.gapped || h.element.bases.len() >= annotation::GAPPED_MIN_ELEMENT), "{}: {hits:?}", e.name);
}

// MARK: 4.10 — sensitivity to Dam and Dcm according to REBASE, taking the position of the mark into account

use gclab_core::enzymes;
use gclab_core::methylation::{self, MethylationCheck, MethylationStatus as St, Methylase};

/// Analysis of the single site of an enzyme in a ring: the sequence is surrounded by poly-A so that the cuts of type IIS
/// enzymes fall inside the molecule and so that there are no other Dam and Dcm motifs nearby.
fn methyl(name: &str, core: &str) -> MethylationCheck {
    let e = enzymes::named(name).unwrap_or_else(|| panic!("{name} not in the database"));
    let pad = "A".repeat(40);
    let r = ring(format!("{pad}{core}{pad}").into_bytes());
    let sites = enzymes::sites(e, &r);
    assert_eq!(sites.len(), 1, "{name} in {core}: {sites:?}");
    methylation::check(&sites[0], &r, &methylation::methylated_positions(&r))
}

#[test]
fn p1_4_10_rebase_contexts_decide_the_answer() {
    // PspGI used to be "unknown"; according to REBASE Dcm blocks it (C marks on both strands of CCWGG).
    let psp = methyl("PspGI", "CCAGG");
    assert_eq!((psp.status, psp.overlapping.clone()), (St::Blocked, vec![Methylase::Dcm]), "{}", psp.note);
    // TaqI (TCGA) does not itself contain GATC. A GATC on the left puts a bottom-strand mark on the first base of the
    // site — according to REBASE this is the same as a top-strand mark on the last one (the site is palindromic): blocked.
    // Without neighbours there is no mark.
    assert_eq!(methyl("TaqI", "GATCGA").status, St::Blocked);
    assert_eq!(methyl("TaqI", "TCGATC").status, St::Blocked);
    assert_eq!(methyl("TaqI", "GATCGATC").status, St::Blocked);
    let free = methyl("TaqI", "TTCGAT");
    assert_eq!((free.status, free.overlapping.len()), (St::NotBlocked, 0));
    // PagI (TCATGA) with a GATC on the right cuts more slowly according to REBASE; for BspHI, which has the same site,
    // the reports disagree (cuts, cuts more slowly, does not cut) — the answer is the same, "impaired", but the note names
    // the disagreement.
    let pag = methyl("PagI", "TCATGATC");
    assert_eq!(pag.status, St::Impaired, "{}", pag.note);
    assert!(pag.note.contains("more slowly") && pag.fix.as_deref().is_some_and(|f| f.contains("dam⁻")), "{}", pag.note);
    let bsp = methyl("BspHI", "TCATGATC");
    assert_eq!(bsp.status, St::Impaired, "{}", bsp.note);
    assert!(bsp.note.contains("disagree") && bsp.note.contains("unreliable") && bsp.fix.as_deref().is_some_and(|f| f.contains("dam⁻")), "{}", bsp.note);
    // A degenerate site: REBASE draws CCNNNNNNNGG with a single mark, while the second mark of the same CCWGG lies
    // inside the N run.
    assert_eq!(methyl("Bsc4I", "CCAGGTTTTGG").status, St::Blocked);
    assert_eq!(methyl("BslI", "CCAGGTTTTGG").status, St::Impaired);
    // An asymmetric site on both strands: GsuI is blocked, BpmI cuts (the same CTGGAG, with the Dcm mark at its start).
    for core in ["CCTGGAG", "CTCCAGG"] {
        assert_eq!(methyl("GsuI", core).status, St::Blocked, "{core}");
        let bpm = methyl("BpmI", core);
        assert_eq!((bpm.status, bpm.overlapping.clone()), (St::NotBlocked, vec![Methylase::Dcm]), "{core}");
    }
    // The former answers: from REBASE and, for enzymes with no rows in REBASE, from the short list.
    assert_eq!(methyl("MboI", "GATC").status, St::Blocked);
    assert_eq!(methyl("Sau3AI", "GATC").status, St::NotBlocked);
    assert_eq!(methyl("BamHI", "GGATCC").status, St::NotBlocked);
    assert_eq!(methyl("EcoRII", "CCTGG").status, St::Blocked);
    assert_eq!(methyl("XbaI", "TCTAGATC").status, St::Blocked);
    // BglII (AGATCT, with GATC inside): according to the REBASE enzyme page Dam does not interfere. An enzyme with no rows
    // in the table and none in the short list is "unknown" (BstX2I, RGATCY, on the same AGATCT).
    assert_eq!(methyl("BglII", "AGATCT").status, St::NotBlocked);
    let bst = methyl("BstX2I", "AGATCT");
    assert_eq!(bst.status, St::Unknown);
    assert!(bst.note.contains("not established"), "{}", bst.note);
}

#[test]
fn p1_4_10_table_names_real_enzymes_with_matching_sites() {
    let raw: serde_json::Value = serde_json::from_str(include_str!("../data/methylation.json")).expect("methylation.json");
    let table = raw["enzymes"].as_object().expect("enzymes");
    // The REBASE enzyme pages together with the former damreclist: 197 enzymes (there used to be 55).
    assert!(table.len() >= 190, "{}", table.len());
    for (name, per) in table {
        let e = enzymes::named(name).unwrap_or_else(|| panic!("{name} not in the enzyme database"));
        for (methylase, rows) in per.as_object().expect("methylases") {
            assert!(methylase == "Dam" || methylase == "Dcm" || methylase == "EcoKI", "{name}: {methylase}");
            for row in rows.as_array().expect("rows") {
                let site = row["site"].as_str().expect("site").to_ascii_uppercase();
                assert_eq!(site.len(), e.site.len(), "{name}");
                assert!(site.bytes().zip(&e.site).all(|(d, &s)| enzymes::matches(s, d)), "{name}: {site} to {}", e.site_string());
                assert!(["Cut", "Impaired", "Blocked"].contains(&row["status"].as_str().expect("status")), "{name}");
            }
        }
    }
}

// MARK: Acceptance set: Tm of a long degenerate oligonucleotide (3.9)

#[test]
fn fixset_long_degenerate_oligo_tm_is_the_mean_over_variants() {
    use gclab_core::thermo::{self, TmConditions};
    let c = TmConditions::default();
    let mut rng = Rng(0x3_9);
    let base = rng.bases(45);
    // All variants of three degenerate positions.
    let sets: [(u8, &[u8]); 7] = [(b'N', b"ACGT"), (b'S', b"CG"), (b'W', b"AT"), (b'B', b"CGT"), (b'D', b"AGT"), (b'R', b"AG"), (b'K', b"GT")];
    for (i, &(a, sa)) in sets.iter().enumerate() {
        let (b, sb) = sets[(i + 3) % sets.len()];
        let (d, sd) = sets[(i + 5) % sets.len()];
        let mut oligo = base.clone();
        oligo[5] = a; oligo[20] = b; oligo[38] = d;
        let mut all = vec![];
        for &x in sa { for &y in sb { for &z in sd {
            let mut v = base.clone(); v[5] = x; v[20] = y; v[38] = z;
            all.push(thermo::tm(&v, &c).unwrap());
        } } }
        let mean = all.iter().sum::<f64>() / all.len() as f64;
        let tm = thermo::tm(&oligo, &c).unwrap_or_else(|| panic!("{}: Tm no", String::from_utf8_lossy(&oligo)));
        assert!((tm - mean).abs() < 1e-9, "{}: {tm} and {mean}", String::from_utf8_lossy(&oligo));
        let (lo, hi) = thermo::tm_range(&oligo, &c).expect("limits");
        assert!((lo - all.iter().cloned().fold(f64::INFINITY, f64::min)).abs() < 1e-9 && (hi - all.iter().cloned().fold(f64::NEG_INFINITY, f64::max)).abs() < 1e-9,
            "{}: [{lo}, {hi}]", String::from_utf8_lossy(&oligo));
    }
    // In a long sequence an N is half G/C, not A/T.
    let mut n = base.clone(); n[10] = b'N';
    let (mut at, mut gc) = (base.clone(), base.clone()); at[10] = b'A'; gc[10] = b'G';
    assert!((thermo::long_seq_tm(&n, &c) - (thermo::long_seq_tm(&at, &c) + thermo::long_seq_tm(&gc, &c)) / 2.0).abs() < 1e-9);
    // Without degenerate letters there is a single point value, for both the short and the long sequence; a letter that
    // is not IUPAC gives no answer.
    for plain in [&base[..20], &base[..]] {
        let t = thermo::tm(plain, &c).unwrap();
        assert_eq!(thermo::tm_range(plain, &c), Some((t, t)));
    }
    let mut bad = base.clone(); bad[3] = b'X';
    assert_eq!((thermo::tm(&bad, &c), thermo::tm_range(&bad, &c)), (None, None));
}

// MARK: Acceptance set: ABIF (5.3)

fn abif_trace(bases: &[u8], samples: usize, last_peak: i64) -> gclab_core::sanger::SangerTrace {
    let n = bases.len() as i64;
    gclab_core::sanger::SangerTrace {
        name: "read".into(), bases: bases.to_vec(), qualities: (0..bases.len()).map(|i| (10 + i % 50) as u8).collect(),
        peaks: (0..n).map(|i| 5 + i * (last_peak - 5) / (n - 1).max(1)).collect(),
        channels: (0..4).map(|k| (0..samples).map(|i| ((i * (k + 3)) % 1000) as i16).collect()).collect(),
    }
}

/// The type of the PLOC1 entry in the directory of the written file.
fn ploc_type(file: &[u8]) -> u16 {
    let at = file.windows(8).position(|w| w == b"PLOC\0\0\0\x01").expect("PLOC1");
    u16::from_be_bytes([file[at + 8], file[at + 9]])
}

#[test]
fn fixset_abif_keeps_qualities_and_peaks_in_step_with_bases() {
    use gclab_core::sanger;
    // A space inside PBAS used to be dropped, and all qualities and peaks after it shifted by one position.
    let t = abif_trace(b"ACGTACGT ACGTACGTAC", 3000, 2900);
    let back = sanger::parse(&sanger::write(&t)).expect("the file reads");
    assert_eq!(back.bases, b"ACGTACGTNACGTACGTAC".to_vec());
    assert_eq!((back.qualities.clone(), back.peaks.clone()), (t.qualities.clone(), t.peaks.clone()));
    // Null bytes at the end of PBAS are padding: they are trimmed and the rest stays in place.
    let mut padded = t.clone(); padded.bases.extend([0u8, 0]); padded.qualities.extend([0u8, 0]); padded.peaks.extend([2950, 2960]);
    let back = sanger::parse(&sanger::write(&padded)).expect("the file reads");
    assert_eq!(back.bases.len(), t.bases.len());
    assert_eq!(back.qualities, t.qualities);
}

#[test]
fn fixset_abif_peaks_beyond_16_bits_survive_a_round_trip() {
    use gclab_core::sanger;
    // A long read: peaks beyond 32,767 used to be written as a short with overflow (40,000 → −25,536).
    let long = abif_trace(&b"ACGT".repeat(500), 50_000, 49_990);
    let file = sanger::write(&long);
    assert_eq!(ploc_type(&file), 5, "32--bit PLOC");
    let back = sanger::parse(&file).expect("the file reads");
    assert_eq!(back.peaks, long.peaks);
    assert!(back.peaks.iter().any(|&p| p > 40_000));
    // A short read is written as before, in 16 bits.
    let short = abif_trace(b"ACGTACGTAC", 1000, 990);
    let file = sanger::write(&short);
    assert_eq!(ploc_type(&file), 4);
    assert_eq!(sanger::parse(&file).expect("the file reads").peaks, short.peaks);
}

// MARK: Acceptance set: the order of the enzyme pair in a cloning plan (3.14)

/// A library enzyme by name.
fn enzyme_named(name: &str) -> gclab_core::enzymes::Enzyme {
    gclab_core::enzymes::db().enzymes.iter().find(|e| e.name == name).unwrap_or_else(|| panic!("no enzyme {name}")).clone()
}

#[test]
fn fixset_enzyme_pair_of_a_plan_follows_the_vector_order() {
    use gclab_core::assembly;
    use gclab_core::cloning_strategy::{self, Request, SeqRegion};
    let flank = b"ATGCATGCAT".repeat(60);
    let insert = linear(&b"TTAGGCATAC".repeat(38));
    let spacer = b"TTAGGCATAC".repeat(3);
    let list = [enzyme_named("AatII"), enzyme_named("SalI")];

    // 1. The AatII (GACGT^C) and SalI (G^TCGAC) sites inside GACGTCGAC: the cut ranges intersect (601..605 and
    // 604..608). After the fix for deviation 3 the ring gives one turn with no trimmed piece, but its ends are mixed —
    // the outermost positions of the group on each strand face outwards — and no plan with such a pair arises: an insert
    // with AatII and SalI ends has nothing to be ligated to.
    let mut bases = flank.clone();
    bases.extend_from_slice(b"GACGTCGAC");
    bases.extend_from_slice(&flank);
    let overlapping = ring(bases);
    for e in &list {
        assert_eq!(gclab_core::enzymes::sites(e, &overlapping).len(), 1, "{} in the vector", e.name);
        assert!(gclab_core::enzymes::sites(e, &insert).is_empty(), "{} in the insert", e.name);
    }
    let rq = Request { vector: overlapping.clone(), vector_target: SeqRegion { start: 595, end: 615 },
        insert: insert.clone(), insert_core: SeqRegion { start: 40, end: 340 }, enzymes: list.to_vec(), allow_single_enzyme: false };
    assert!(cloning_strategy::candidates(&rq).is_empty(), "overlapping cuts give no plan");
    // The backbone is a turn of the ring and not a trimmed piece: the 3.1 fix holds on this example too.
    let parts = assembly::digest(&overlapping, &list);
    let longest = parts.iter().map(|p| p.record.length()).max().unwrap_or(0);
    assert!(longest > overlapping.length() - 20, "backbone of length {longest} with a ring of {}", overlapping.length());

    // 2. The same enzymes with the sites moved apart: there is one plan, and the order of the pair is set by the
    // geometry of the vector.
    let mut bases = flank.clone();
    bases.extend_from_slice(b"GACGTC");
    bases.extend_from_slice(&spacer);
    bases.extend_from_slice(b"GTCGAC");
    bases.extend_from_slice(&flank);
    let vector = ring(bases);
    for e in &list {
        assert_eq!(gclab_core::enzymes::sites(e, &vector).len(), 1, "{} in the vector", e.name);
    }
    let rq = Request { vector: vector.clone(), vector_target: SeqRegion { start: 595, end: 650 },
        insert, insert_core: SeqRegion { start: 40, end: 340 }, enzymes: list.to_vec(), allow_single_enzyme: false };
    let plans = cloning_strategy::candidates(&rq);
    assert_eq!(plans.len(), 1, "an enzyme pair gives one plan");
    // The insert lands between the right end of the backbone and the left one, that is, from the cut with the smaller
    // coordinate to the larger one: the first enzyme of the pair is the one whose cut in the vector comes earlier.
    let cut_at = |name: &str| {
        let e = enzyme_named(name);
        let s = &gclab_core::enzymes::sites(&e, &vector)[0].cuts[0];
        s.top.min(s.bottom)
    };
    assert!(cut_at("AatII") < cut_at("SalI"), "AatII cuts earlier: {} and {}", cut_at("AatII"), cut_at("SalI"));
    assert_eq!((plans[0].upstream_enzyme.as_str(), plans[0].downstream_enzyme.as_str()), ("AatII", "SalI"));
}

// MARK: Acceptance set: different elements on opposite strands (4.3-con-0096)

#[test]
fn fixset_overlapping_elements_on_opposite_strands_are_both_shown() {
    use gclab_core::annotation::{self, AnnotatorSettings};
    // In pUC-like vectors the same place is annotated twice: lacZ alpha on one strand and orfG on the other. The library
    // records are 91 % similar, so a molecule containing orfG also contains lacZ (on the other strand). The filtering by
    // place kept only orfG (the exact match) and lacZ was lost — in the set this is 4.3-con-0096 on the vector AY622810,
    // where the reference answer is precisely lacZ. The check goes through the library records themselves: no external
    // vector is needed for it.
    let lib = annotation::library();
    let one = |name: &str, len: usize| lib.iter().find(|e| e.name == name && e.bases.len() == len)
        .unwrap_or_else(|| panic!("no entry {name} of length {len}")).clone();
    let orfg = one("orfG", 357);
    one("lacZ", 324);
    let mut rng = Rng(0x4_3_96);
    let record = linear(&[rng.bases(1500), orfg.bases.clone(), rng.bases(1500)].concat());
    let hits = annotation::annotate(&record, lib, &AnnotatorSettings::default());
    let find = |name: &str| hits.iter().find(|h| h.element.name == name);
    let found_orfg = find("orfG").expect("orfG lies exactly");
    let found_lacz = find("lacZ").unwrap_or_else(|| panic!("lacZ on the other strand: {:?}",
        hits.iter().map(|h| (&h.element.name, h.strand, h.identity)).collect::<Vec<_>>()));
    assert_eq!((found_orfg.length, found_orfg.strand), (357, 1));
    assert!(found_orfg.identity > 99.99, "{}", found_orfg.identity);
    assert_eq!((found_lacz.length, found_lacz.strand), (324, -1));
    assert!(found_lacz.identity > 90.0 && found_lacz.identity < 100.0, "{}", found_lacz.identity);
    // Records that land on almost exactly the same place are still merged, even on different strands: this is checked by
    // p1_4_4_gateway_sites_and_ocs_terminator_are_found (attR1 and attR2 share a 100 nt tail out of 125).
    let same_place = hits.iter().filter(|h| h.start < 1500 + 357 && h.start + h.length > 1500).count();
    assert!(same_place >= 2, "both entries are shown at orfG, found {same_place}");
}

// MARK: Acceptance set: copies inside tandem arrays (G-rep-arr-021, G-rep-arr-037)

#[test]
fn fixset_family_keeps_its_copies_inside_tandem_arrays() {
    use gclab_core::repeats::{self, RepeatKind, RepeatSettings};
    // A 40 nt element occurs four times: twice separately and twice adjacently — the last pair forms a tandem array of
    // period 40. The pair of those two copies is not reported as a separate repeat (the array itself explains it), but
    // they are not removed from the family: decision B3, variant "b". Removing such copies (variant "a") breaks the
    // acceptance set, §3.11: the pairs "a copy inside the array — a copy outside it" are determined unambiguously, and
    // they explain 7 cases out of 31 (0196–0200, 0212, 0217).
    let mut rng = Rng(0xA6_3);
    let element = rng.bases(40);
    let bases = [rng.bases(300), element.clone(), rng.bases(300), element.clone(), rng.bases(300),
                 element.clone(), element.clone(), rng.bases(300)].concat();
    let record = linear(&bases);
    let s = RepeatSettings { max_mismatches: 0, ..RepeatSettings::default() };
    let out = repeats::find(&record, &s);
    let array = out.iter().find(|r| r.kind == RepeatKind::Tandem)
        .unwrap_or_else(|| panic!("tandem array not found: {:?}", out.iter().map(|r| (r.kind, r.length, r.array_length, r.start())).collect::<Vec<_>>()));
    assert_eq!((array.start(), array.length, array.array_length), (980, 40, 80));
    let inside = |start: i64, length: i64| start + length > array.start() && start < array.start() + array.array_length;
    // The family of the element comprises all four copies, including both inside the array.
    let family = out.iter().find(|r| r.kind == RepeatKind::Direct && r.copies.iter().any(|c| c.start == 300))
        .unwrap_or_else(|| panic!("element family not found: {:?}", out.iter().map(|r| (r.kind, r.length, r.copies.clone())).collect::<Vec<_>>()));
    assert_eq!(family.copies.iter().map(|c| (c.start, c.length, c.strand)).collect::<Vec<_>>(),
               vec![(300, 40, 1), (640, 40, 1), (980, 40, 1), (1020, 40, 1)]);
    assert_eq!(family.mismatches, 0);
    assert_eq!(family.copies.iter().filter(|c| inside(c.start, c.length)).count(), 2);
    // There is no separate repeat made of just the two copies inside the array: the array itself accounts for it.
    for r in out.iter().filter(|r| r.kind != RepeatKind::Tandem) {
        assert!(r.copies.iter().any(|c| !inside(c.start, c.length)), "repeat only inside the array: {:?}", r.copies);
    }
}

// MARK: Acceptance set: each copy's own extent (decision B2, G-rep-ori-004 and G-rep-ori-026)

#[test]
fn fixset_copy_keeps_its_own_extent_when_the_family_narrows() {
    use gclab_core::repeats::{self, RepeatKind, RepeatSettings};
    // A 30 nt element occurs twice in full and once truncated to 24 nt. The family brings all copies to a common 24 nt
    // stretch (review, §3.12), and previously the exact extent of the pair of the first two copies disappeared from the
    // output: this is exactly how G-rep-ori-004 (22 nt shown as 20) and G-rep-ori-026 (1275 nt as 1274) were
    // understated. Now every copy has its own extent.
    let mut rng = Rng(0xB2_B2);
    let element = rng.bases(30);
    let bases = [rng.bases(400), element.clone(), rng.bases(400), element.clone(), rng.bases(400),
                 element[..24].to_vec(), rng.bases(400)].concat();
    let record = linear(&bases);
    let out = repeats::find(&record, &RepeatSettings::default());
    let family = out.iter().find(|r| r.kind == RepeatKind::Direct && r.copies.len() == 3)
        .unwrap_or_else(|| panic!("a three-copy family not found: {:?}",
            out.iter().map(|r| (r.kind, r.length, r.copies.clone())).collect::<Vec<_>>()));
    assert_eq!(family.length, 24, "shared region of the family: {:?}", family.copies);
    assert_eq!(family.copies.iter().map(|c| c.start).collect::<Vec<_>>(), vec![400, 830, 1260]);
    // The intact copies know their own 30 nt, the truncated one its own 24.
    let own = |start: i64| { let c = family.copies.iter().find(|c| c.start == start).unwrap(); (c.extent_start, c.extent_length) };
    assert_eq!(own(400), (400, 30), "a whole copy knows its 30 nt");
    assert_eq!(own(830), (830, 30), "a whole copy knows its 30 nt");
    // The truncated copy has its own match of 25 nt: the base to its left happens to match the base to the left of the
    // copy at 830, so the pair was extended by 1 nt. This is a single match, not a union of several.
    assert_eq!(own(1260), (1259, 25));
    assert_eq!(&bases[400..430], &bases[830..860]);
    assert_eq!(&bases[1259..1284], &bases[829..854]);
}

// MARK: Acceptance set: Tm of a batch in a single call (section E of the review)

#[test]
fn fixset_tm_batch_matches_one_by_one_calls() {
    use gclab_core::thermo::{self, TmConditions};
    let c = TmConditions::default();
    let seqs: Vec<Vec<u8>> = ["ACGTACGTACGTACGTACGT".as_bytes().to_vec(), b"AANTTTRAYSARTTNCTN".to_vec(),
                              b"".to_vec(), b"ACGTX".to_vec(), vec![b'A'; 60]].iter().cloned().collect();
    let batch = thermo::tm_batch(&seqs, &c);
    let one: Vec<Option<f64>> = seqs.iter().map(|s| thermo::tm(s, &c)).collect();
    assert_eq!(batch, one, "a set is calculated the same as one at a time");
    assert!(batch[0].is_some() && batch[1].is_some() && batch[4].is_some(), "{batch:?}");
    assert_eq!((batch[2], batch[3]), (None, None), "empty and an invalid letter give None");
    // Through the bridge: the same answer, with the order preserved.
    let args = serde_json::json!([["ACGTACGTACGTACGTACGT", "", "ACGTX"], {}]);
    let out = gclab_core::api::call("thermo.tmBatch", &serde_json::to_vec(&args).unwrap()).unwrap();
    let got: Vec<Option<f64>> = serde_json::from_slice(&out).unwrap();
    assert_eq!(got.len(), 3);
    assert_eq!((got[0], got[1], got[2]), (one[0], None, None));
}

/// Review, §5.3: the partial-end flags (`<`, `>`) survive a round trip through .dna. SnapGene XML has no place for
/// them — they are written as the qualifiers partial_start and partial_end and are turned back into flags on reading.
#[test]
fn fixset_snapgene_file_keeps_partial_ends() {
    use gclab_core::model::{SeqFeature, SeqQualifier, SeqSegment};
    use gclab_core::{seqio, snapgene_write};
    let mut rng = Rng(53);
    let mut r = linear(&rng.bases(200));
    let feature = |kind: &str, segs: Vec<SeqSegment>, start: bool, end: bool| {
        let mut f = SeqFeature::new(kind, segs);
        f.qualifiers.push(SeqQualifier::new("label", Some(kind)));
        f.qualifiers.push(SeqQualifier::new("note", Some("x")));
        f.partial_start = start;
        f.partial_end = end;
        f
    };
    r.features = vec![
        feature("CDS", vec![SeqSegment::new(0, 30, 1)], true, true),
        feature("gene", vec![SeqSegment::new(40, 90, -1)], true, false),
        feature("mRNA", vec![SeqSegment::new(100, 120, 1), SeqSegment::new(150, 200, 1)], false, true),
        feature("misc_feature", vec![SeqSegment::new(10, 20, 1)], false, false),
    ];
    let file = snapgene_write::write(&r, None).unwrap();
    let back = seqio::snapgene::parse(&file, "x.dna").unwrap();
    assert_eq!(back.features.len(), 4);
    for (a, b) in r.features.iter().zip(&back.features) {
        assert_eq!((a.partial_start, a.partial_end), (b.partial_start, b.partial_end), "{}", a.kind);
        assert_eq!(a.segments, b.segments, "{}", a.kind);
        // The service qualifiers do not end up in the record.
        assert_eq!(a.qualifiers, b.qualifiers, "{}", a.kind);
    }
    // Writing again what has been read gives the same feature bytes.
    assert_eq!(snapgene_write::annotation_xml(&r), snapgene_write::annotation_xml(&back));
    let (xml, _) = snapgene_write::annotation_xml(&r);
    let xml = xml.unwrap();
    assert_eq!(xml.matches("<Q name=\"partial_start\"><V text=\"true\"/></Q>").count(), 2);
    assert_eq!(xml.matches("<Q name=\"partial_end\"><V text=\"true\"/></Q>").count(), 2);
}

/// Review, §4.3: resistance genes of natural plasmids. Every reference gene of the NCBI catalogue
/// (tools/data/resistance-genes.tsv) is present in the library as a single element, with the gene symbol and the protein
/// name among its names (erm(C) coincided with the "ermC" record from the vectors and was merged with it), and is found
/// inside a random backbone.
#[test]
fn fixset_reference_resistance_genes_are_in_the_library() {
    let table = include_str!("data/resistance-genes.tsv");
    let lib = annotation::library();
    let mut rng = Rng(0x4_3_2);
    let rows: Vec<Vec<&str>> = table.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 32);
    for row in &rows {
        let (gene, product, seq) = (row[0], row[2], row[4].as_bytes());
        let e = lib.iter().find(|e| e.bases == seq).unwrap_or_else(|| panic!("{gene}: not in the database"));
        let names: Vec<&str> = std::iter::once(e.name.as_str()).chain(e.synonyms.iter().map(|s| s.as_str())).collect();
        assert!(names.contains(&gene) && names.contains(&product) && (e.kind == "CDS" || e.kind == "gene"), "{gene}: {names:?} {}", e.kind);
    }
    for row in rows.iter().step_by(8) {
        let seq = row[4].as_bytes();
        let left = rng.bases(1500);
        let record = linear(&[left.clone(), seq.to_vec(), rng.bases(1500)].concat());
        let hits = annotation::annotate(&record, lib, &AnnotatorSettings::default());
        assert!(hits.iter().any(|h| h.element.bases == seq && h.start == left.len() as i64 && h.length == seq.len() as i64 && !h.protein), "{}: {:?}", row[0], hits.iter().map(|h| &h.element.name).collect::<Vec<_>>());
    }
}

// MARK: FASTA without a header and without nucleotide letters

#[test]
fn fasta_digits_only_is_not_a_sequence() {
    use gclab_core::seqio;
    // Digits alone without a ">": this is "not a sequence", not "there is no sequence".
    let e = seqio::read_bytes(b"12345 67890\n", "fa", "digits").unwrap_err();
    assert!(e.value.get("notSequence").is_some() && e.message.starts_with("Does not look like a sequence"), "{}", e.message);
    // With a header but without bases it is still an empty record; an empty file likewise.
    for data in [&b">x\n12345\n"[..], &b""[..], &b"\n\n"[..]] {
        let e = seqio::read_bytes(data, "fa", "x").unwrap_err();
        assert!(e.value.get("empty").is_some(), "{:?}: {}", data, e.message);
    }
    // Digits used as sequence formatting are still skipped.
    assert_eq!(seqio::read_bytes(b"1 acgt acgt\n", "fa", "x").unwrap().bases, b"ACGTACGT".to_vec());
}
