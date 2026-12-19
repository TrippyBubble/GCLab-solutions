//! The places where the core used to answer less than the reference programs do, and what closes each of them.
//! Every test here pins one such place, so that the gap cannot come back unnoticed.
//!
//! The numbers these tests come from were measured on the comparison bench (200 RefSeq plasmids against Biopython's
//! Restriction, EMBOSS getorf and Primer3).

use gclab_core::{enzymes, model::SeqRecord, orf, primers, thermo::TmConditions};

fn record(bases: &str, circular: bool) -> SeqRecord {
    SeqRecord { name: "t".into(), bases: bases.as_bytes().to_vec(), circular, ..Default::default() }
}

fn enzyme(name: &str) -> enzymes::Enzyme {
    enzymes::db().enzymes.iter().find(|e| e.name == name).unwrap_or_else(|| panic!("no enzyme {name}")).clone()
}

/// A place that matches the recognition site on both strands at once is two targets, not one: the enzyme cuts
/// downstream of each, so there are two cuts in different places. Biopython's Restriction reports only one of them
/// (its single regex over both orientations matches once at a position), which is where all 200 of the MspJI
/// differences on the bench come from.
#[test]
fn site_matching_on_both_strands_is_cut_twice() {
    // CACG is MspJI's CNNR on the top strand, and its reverse complement CGTG is CNNR as well.
    let pad = "A".repeat(40);
    let r = record(&format!("{pad}CACG{pad}"), false);
    let sites = enzymes::sites(&enzyme("MspJI"), &r);
    let on_site: Vec<&enzymes::EnzymeSite> = sites.iter().filter(|s| s.position == 40).collect();
    assert_eq!(on_site.len(), 2, "both orientations of the site are targets: {sites:?}");
    assert!(on_site.iter().any(|s| s.strand == 1) && on_site.iter().any(|s| s.strand == -1));
    // MspJI cuts 9 and 13 bases beyond the site, so the two cuts fall on opposite sides of it.
    let tops: Vec<i64> = on_site.iter().flat_map(|s| s.cuts.iter().map(|c| c.top)).collect();
    assert!(tops.iter().any(|&t| t < 40) && tops.iter().any(|&t| t > 44), "cuts on both sides: {tops:?}");
}

/// A frame that runs off the end of a linear record has no stop codon; EMBOSS getorf reports it, the core does too
/// once `must_terminate` is off — and says, unlike getorf, that the frame is cut off rather than closed.
#[test]
fn frame_off_the_end_is_reported_and_marked() {
    // ATG, then 40 sense codons, and no stop before the end of the record.
    let bases = format!("ATG{}", "AAC".repeat(40));
    let r = record(&bases, false);
    let strict = orf::OrfSettings { min_length: 60, must_terminate: true, ..Default::default() };
    assert!(orf::find(&r, &strict).iter().all(|o| o.start != 0), "a stop is required by default");

    let open = orf::OrfSettings { must_terminate: false, ..strict.clone() };
    let found = orf::find(&r, &open);
    let o = found.iter().find(|o| o.strand == 1 && o.start == 0).expect("the frame is reported");
    assert!(!o.terminated, "the frame is marked as cut off");
    assert_eq!(o.length, 123, "only the bases that are there are counted, and no stop codon");

    // A frame that a stop does close keeps the marker set, whichever setting is in force.
    let closed = record(&format!("ATG{}TAA", "AAC".repeat(40)), false);
    for cfg in [&strict, &open] {
        let found = orf::find(&closed, cfg);
        let o = found.iter().find(|o| o.strand == 1 && o.start == 0).expect("the closed frame is reported");
        assert!(o.terminated);
        assert_eq!(o.length, 126, "the stop codon is counted in");
    }
}

/// `shift` caps how far **each** end of the region may move inward, so a pair that needs 90 bases at one end and none
/// at the other is out of reach however long the product may be. Primer3 bounds the product instead. With
/// `minProduct`/`maxProduct` the core takes the same requirement: on the bench this turned the 20 targets only
/// Primer3 solved into none.
#[test]
fn a_product_range_reaches_a_pair_that_a_symmetric_shift_cannot() {
    // The region's own ends are AT-rich (no pair can start there); good primer sites sit about 80 bases in on the
    // left and at the very right edge, so the two ends must move by very different amounts.
    let filler = "ATAATATTAATAAATTATATAATTATAAATATTAATATAAATTATAATTAAATATTATAATAATTTATAATATTAAATTAT";
    let left = "GCTACGGACTGCAACGTGCA";
    let middle = "ACGTACGTTGCAATCGGATCCATTGCAAGTCCAGTTGCAAGGTACCATTGCAACGTACGGTTGCAATCGCGGTACCAATTGCAAGGTTCCAACGTACGTTGCAATCGGATCCATTGCAAGTCCAGTTGCAAGGTACCATTGCAACGTACGGTTGCAATCGCGGTACCAATTGCAAGGTTCCAA";
    let right = "GTCCAGTGCAACGTGCTACG";
    let region = format!("{filler}{left}{middle}{right}");
    let c = TmConditions::default();

    let narrow = primers::PrimerDesignSettings { shift: 50, ..Default::default() };
    let wide = primers::PrimerDesignSettings {
        shift: 50,
        min_product: Some(region.len() as i64 - 100),
        max_product: Some(region.len() as i64),
        ..Default::default()
    };
    let with_range = primers::pair(region.as_bytes(), &wide, &c).expect("a pair with the product range");
    assert!(with_range.acceptable, "the pair is acceptable: {with_range:?}");
    assert!(with_range.forward.offset > 50 || with_range.reverse.offset > 50,
        "one end moved further than `shift` alone allows: {} / {}", with_range.forward.offset, with_range.reverse.offset);
    let by_shift = primers::pair(region.as_bytes(), &narrow, &c);
    assert!(by_shift.as_ref().map_or(true, |p| p.forward.offset <= 50 && p.reverse.offset <= 50),
        "`shift` on its own never reaches beyond itself");

    // The range is a requirement, not a hint: a product outside it is not an acceptable answer.
    let tight = primers::PrimerDesignSettings { shift: 50, min_product: Some(100), max_product: Some(120), ..Default::default() };
    if let Some(p) = primers::pair(region.as_bytes(), &tight, &c) {
        assert!(!p.acceptable || (100..=120).contains(&p.product), "product {} outside 100-120", p.product);
    }
}

/// A pair designed on a record is checked against the whole molecule before it is offered: a pair that would also prime
/// a second copy of the target elsewhere is passed over, and the count is reported either way. Primer3 sees the region
/// alone and cannot do this.
#[test]
fn a_pair_designed_on_a_record_is_checked_on_the_whole_molecule() {
    // A target with no internal repeat, so that a pair on it primes its own ends and nothing else.
    let target = "CAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGTGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACCGCGGTGTTAAGTGTCGAGCTACATCACTTC";
    let spacer = "TTATTAATTTATTAATATTATTAATTTATAATTATTAAATTATTAATATTAAATTATTAAT";
    let c = TmConditions::default();
    let s = primers::PrimerDesignSettings { shift: 20, ..Default::default() };

    // One copy of the target: the pair is unique and says so.
    let one = record(&format!("{spacer}{target}{spacer}"), false);
    let start = spacer.len() as i64;
    let p = primers::pair_on_record(&one, start, start + target.len() as i64, &s, &c).expect("a pair");
    assert_eq!(p.products_on_template, Some(1), "the count is reported: {p:?}");

    // The same target twice over: every pair on the region primes both copies, so no pair can be unique — and the
    // answer says that rather than hiding it.
    let two = record(&format!("{spacer}{target}{spacer}{target}{spacer}"), false);
    let p2 = primers::pair_on_record(&two, start, start + target.len() as i64, &s, &c).expect("a pair is still returned");
    assert!(p2.products_on_template.map_or(false, |n| n >= 2), "two copies are counted: {:?}", p2.products_on_template);

    // Designing on the bare region knows nothing of the molecule, which is the state Primer3 is in.
    let plain = primers::pair(target.as_bytes(), &s, &c).expect("a pair on the region");
    assert_eq!(plain.products_on_template, None);
}

/// Settings written before the product range existed must behave exactly as they did: with no range given, `shift`
/// alone decides and the answer does not change.
#[test]
fn a_product_range_left_out_changes_nothing() {
    let region = "ACGTACGTTGCAATCGGATCCATTGCAAGTCCAGTTGCAAGGTACCATTGCAACGTACGGTTGCAATCGCGGTACCAATTGCAAGGTTCCAACGTACGTTGCAATCGGATCCATTGCAAGTCCAGTTGCAAGGTACCATTGCAACGTACGG";
    let c = TmConditions::default();
    for shift in [0, 5, 50] {
        let plain = primers::PrimerDesignSettings { shift, ..Default::default() };
        let with_none = primers::PrimerDesignSettings { shift, min_product: None, max_product: None, ..Default::default() };
        assert_eq!(primers::pair(region.as_bytes(), &plain, &c), primers::pair(region.as_bytes(), &with_none, &c));
    }
}

// MARK: the band in the pair-model passes

use gclab_core::msa_consistency::{band_leak, posterior, posterior_whole, Gaps};

/// A small deterministic generator, so the check is reproducible without a dependency.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0
    }
    fn below(&mut self, n: usize) -> usize { (self.next() % n as u64) as usize }
}

/// A pair of related sequences: the second is the first with substitutions and a few short indels.
fn related(rng: &mut Rng, len: usize, divergence: usize) -> (Vec<u8>, Vec<u8>) {
    let bases = b"ACGT";
    let x: Vec<u8> = (0..len).map(|_| bases[rng.below(4)]).collect();
    let mut y: Vec<u8> = vec![];
    let mut i = 0;
    while i < len {
        let roll = rng.below(100);
        if roll < divergence / 3 {
            // a deletion of one to four bases
            i += 1 + rng.below(4);
        } else if roll < 2 * divergence / 3 {
            for _ in 0..1 + rng.below(4) { y.push(bases[rng.below(4)]); }
        } else if roll < divergence {
            y.push(bases[rng.below(4)]);
            i += 1;
        } else {
            y.push(x[i]);
            i += 1;
        }
    }
    (x, y)
}

fn differences(a: &[Vec<(u32, f32)>], b: &[Vec<(u32, f32)>]) -> (usize, f64) {
    assert_eq!(a.len(), b.len());
    let mut n = 0usize;
    let mut worst = 0f64;
    for (ra, rb) in a.iter().zip(b.iter()) {
        let mut ia = ra.iter().peekable();
        let mut ib = rb.iter().peekable();
        loop {
            match (ia.peek().copied(), ib.peek().copied()) {
                (None, None) => break,
                (Some(&(ja, va)), Some(&(jb, vb))) if ja == jb => {
                    worst = worst.max((va - vb).abs() as f64);
                    if va != vb { n += 1; }
                    ia.next(); ib.next();
                }
                (Some(&(ja, va)), Some(&(jb, _))) if ja < jb => { worst = worst.max(va as f64); n += 1; ia.next(); }
                (Some(_), Some(&(_, vb))) => { worst = worst.max(vb as f64); n += 1; ib.next(); }
                (Some(&(_, va)), None) => { worst = worst.max(va as f64); n += 1; ia.next(); }
                (None, Some(&(_, vb))) => { worst = worst.max(vb as f64); n += 1; ib.next(); }
            }
        }
    }
    (n, worst)
}

/// The band must give the same probabilities as the whole matrix wherever it is used at all. The check is made on
/// related sequences — what a multiple alignment is given — over several lengths, divergences and gap settings.
#[test]
fn the_band_gives_the_same_probabilities_as_the_whole_matrix() {
    let mut rng = Rng(0x5eed_1234_9876_4321);
    let mut banded = 0usize;
    let mut worst_overall = 0f64;
    for &len in &[160usize, 300, 420] {
        for &divergence in &[6usize, 18, 36] {
            for &g in &[Gaps { open: 0.01, extend: 0.4 }, Gaps { open: 0.04, extend: 0.6 }, Gaps { open: 0.08, extend: 0.8 }] {
                for _ in 0..3 {
                    let (x, y) = related(&mut rng, len, divergence);
                    let same = 1.0 - divergence as f64 / 150.0;
                    let leak = band_leak(&x, &y, same, g, None);
                    let fast = posterior(&x, &y, same, g, None);
                    let whole = posterior_whole(&x, &y, same, g, None);
                    let (n, worst) = differences(&fast, &whole);
                    worst_overall = worst_overall.max(worst);
                    assert_eq!(n, 0, "len {len}, divergence {divergence}, gaps {g:?}: {n} probabilities differ, worst {worst}, leak {leak:?}");
                    if leak.is_some() { banded += 1; }
                }
            }
        }
    }
    assert!(banded >= 60, "the band was used on only {banded} pairs — the check would prove nothing");
    assert_eq!(worst_overall, 0.0);
}

/// Where the band would cut off part of the alignment the leak says so, and the answer is still the exact one: here
/// the second sequence is the first with a long insertion in the middle, which pushes the alignment far off the
/// diagonal.
#[test]
fn a_band_that_would_cut_the_alignment_is_detected_and_dropped() {
    let mut rng = Rng(0x1357_2468_abcd_ef01);
    let (x, _) = related(&mut rng, 400, 0);
    let mut y = x[..200].to_vec();
    for _ in 0..200 { y.push(b"ACGT"[rng.below(4)]); }
    y.extend_from_slice(&x[200..]);
    let g = Gaps { open: 0.02, extend: 0.6 };
    let leak = band_leak(&x, &y, 0.9, g, None).expect("a pair this size is banded");
    assert!(leak > 1.0e-5, "the edge of the band carried only {leak} of a row — the check would not fire");
    let (n, worst) = differences(&posterior(&x, &y, 0.9, g, None), &posterior_whole(&x, &y, 0.9, g, None));
    assert_eq!(n, 0, "{n} probabilities differ, worst {worst}");
}

// MARK: the structure mode of the multiple alignment

use gclab_core::msa::{self, Input, Refinement, Settings};

fn rows_of(a: &msa::MultipleAlignment) -> Vec<String> {
    a.rows.iter().map(|r| String::from_utf8(r.aligned.clone()).unwrap()).collect()
}

/// A tRNA-like set: the same stems with different loops. The structure mode must run, keep every base of every row,
/// and give the same answer every time it is asked.
#[test]
fn the_structure_mode_folds_every_row_and_is_repeatable() {
    let seqs = [
        "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA",
        "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAAAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA",
        "GGGCGUGUGGCGUAGUCGGUAGCGCGCUCCCUUAGCAUGGGAGAGGUCUCCGGUUCGAUUCCGGACUCGUCCACCA",
        "GCAUUGGUGGUUCAGUGGUAGAAUUCUCGCCUGCCACGCGGGAGGCCCGGGUUCGAUUCCCGGCCAAUGCACCA",
    ];
    let inputs: Vec<Input> = seqs.iter().enumerate()
        .map(|(k, s)| Input { name: format!("t{k}"), bases: s.as_bytes().to_vec() }).collect();
    let with = Settings { refinement: Refinement::Structure, ..Default::default() };
    let a = msa::align(&inputs, &with).expect("structure mode");
    let b = msa::align(&inputs, &with).expect("structure mode again");
    assert_eq!(rows_of(&a), rows_of(&b), "the structure mode is not repeatable");
    assert!(a.thorough);
    for (k, row) in a.rows.iter().enumerate() {
        let bases: Vec<u8> = row.aligned.iter().copied().filter(|&c| c != b'-').collect();
        assert_eq!(bases, seqs[k].as_bytes(), "row {k} lost or gained a base");
    }
    // Every row is the same length — a real alignment, not the input back.
    let width = a.rows[0].aligned.len();
    assert!(a.rows.iter().all(|r| r.aligned.len() == width));
}

/// With the weight and λ at zero the structure cannot move anything: the mode has to give exactly what "accurate"
/// gives. This is what makes the two measurements comparable.
#[test]
fn structure_with_no_weight_is_the_accurate_mode() {
    let seqs = [
        "GGGCGUGUGGCGUAGUCGGUAGCGCGCUCCCUUAGCAUGGGAGAGGUCUCCGGUUCGAUUCCGGACUCGUCCACCA",
        "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA",
        "GCAUUGGUGGUUCAGUGGUAGAAUUCUCGCCUGCCACGCGGGAGGCCCGGGUUCGAUUCCCGGCCAAUGCACCA",
    ];
    let inputs: Vec<Input> = seqs.iter().enumerate()
        .map(|(k, s)| Input { name: format!("t{k}"), bases: s.as_bytes().to_vec() }).collect();
    let plain = msa::align(&inputs, &Settings { refinement: Refinement::Thorough, ..Default::default() }).unwrap();
    let off = msa::align(&inputs, &Settings { refinement: Refinement::Structure, structure_weight: 0.0,
                                              structure_four_way: 0.0, ..Default::default() }).unwrap();
    assert_eq!(rows_of(&plain), rows_of(&off));
    // And with the structure on, the answer is allowed to differ — otherwise the mode would be doing nothing.
    let on = msa::align(&inputs, &Settings { refinement: Refinement::Structure, ..Default::default() }).unwrap();
    assert_eq!(on.rows.len(), 3);
    let _ = rows_of(&on);
}
