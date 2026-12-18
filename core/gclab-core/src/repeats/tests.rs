//! Tests of the repeat search: checking the new analysis of diagonals against the previous enumeration, the rules
//! of repeat assembly, and individual reviewed cases.

use super::*;

// MARK: - Helpers

/// A simple reproducible generator (xorshift64*), so that the tests do not depend on external packages.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: usize) -> usize { (self.next() >> 11) as usize % n.max(1) }
    fn bases(&mut self, n: usize) -> Vec<u8> { (0..n).map(|_| b"ACGT"[self.below(4)]).collect() }
    fn pick<T: Copy>(&mut self, list: &[T]) -> T { list[self.below(list.len())] }
    /// Random bases: a length from `least` to `least + extra − 1`.
    fn run(&mut self, least: usize, extra: usize) -> Vec<u8> { let n = least + self.below(extra); self.bases(n) }
}

fn complement(b: u8) -> u8 { match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', other => other } }
fn turned(s: &[u8]) -> Vec<u8> { s.iter().rev().map(|&b| complement(b)).collect() }

/// A copy with `count` random base substitutions.
fn mutated(rng: &mut Rng, s: &[u8], count: usize) -> Vec<u8> {
    let mut out = s.to_vec();
    for _ in 0..count {
        if out.is_empty() { break; }
        let at = rng.below(out.len());
        out[at] = b"ACGT"[(b"ACGT".iter().position(|&c| c == out[at]).unwrap_or(0) + 1 + rng.below(3)) % 4];
    }
    out
}

fn record(bases: &[u8], circular: bool) -> SeqRecord {
    let mut r = SeqRecord::default();
    r.bases = bases.to_vec();
    r.circular = circular;
    r
}

/// A repeat on a single line: the kind (D, I, T), the copies as "start, strand, length", the number of
/// mismatches, and for a tandem one the array length.
fn show(r: &SeqRepeat) -> String {
    let letter = match r.kind { RepeatKind::Direct => "D", RepeatKind::Inverted => "I", RepeatKind::Tandem => "T" };
    let copies: Vec<String> = r.copies.iter().map(|c| format!("{}{}{}", c.start, if c.strand > 0 { "+" } else { "-" }, c.length)).collect();
    let tail = if r.kind == RepeatKind::Tandem { format!(" a{}", r.array_length) } else { String::new() };
    format!("{} {} m{}{}", letter, copies.join(" "), r.mismatches, tail)
}

fn found(text: &str, s: &RepeatSettings, circular: bool) -> Vec<String> {
    find(&record(text.as_bytes(), circular), s).iter().map(show).collect()
}

/// The same, but a tandem repeat in short form: the start, the unit (u), the array length (a), the number of
/// copies (c), the number of mismatches (m).
fn summary(text: &str, s: &RepeatSettings, circular: bool) -> Vec<String> {
    find(&record(text.as_bytes(), circular), s).iter().map(|r| {
        if r.kind == RepeatKind::Tandem { format!("T {} u{} a{} c{} m{}", r.start(), r.length, r.array_length, r.copies.len(), r.mismatches) } else { show(r) }
    }).collect()
}

fn defaults() -> RepeatSettings { RepeatSettings::default() }

fn old_hits(code: &[u8], circular: bool, s: &RepeatSettings) -> Vec<PairHit> {
    let k = s.effective_seed();
    if code.len() as i64 <= k { return vec![]; }
    let table = word_index(code, k, circular);
    let mut out = legacy::scan(code, &table, circular, false, k, s);
    if s.inverted { out.extend(legacy::scan(code, &table, circular, true, k, s)); }
    out
}

fn keyed(hits: &[PairHit]) -> Vec<[i64; 6]> {
    let mut out: Vec<[i64; 6]> = hits.iter().map(|h| [h.inverted as i64, h.first, h.second, h.length, h.mismatches, h.shift]).collect();
    out.sort_unstable();
    out
}

/// A random sequence with repeats of every kind planted in it.
fn planted(rng: &mut Rng, n: usize) -> Vec<u8> {
    let mut seq = rng.bases(n);
    let events = 1 + rng.below(6);
    for _ in 0..events {
        if seq.len() < 30 { break; }
        let length = 8 + rng.below(60.min(seq.len() / 3));
        let from = rng.below(seq.len() - length);
        let mut piece = seq[from..from + length].to_vec();
        match rng.below(7) {
            0 => {}
            1 => { piece = turned(&piece); }
            2 => { let count = 1 + rng.below(3); piece = mutated(rng, &piece, count); }
            3 => { let count = 1 + rng.below(3); piece = mutated(rng, &turned(&piece), count); }
            4 => {
                // tandem array: a unit of 1…12, sometimes with a substitution
                let unit = rng.run(1, 12);
                piece = unit.iter().cycle().take(10 + rng.below(50)).copied().collect();
                if rng.below(3) == 0 { piece = mutated(rng, &piece, 1); }
            }
            5 => { piece = vec![rng.pick(b"ACGT"); 6 + rng.below(30)]; }
            _ => { piece = vec![b'N'; 1 + rng.below(4)]; }
        }
        let to = rng.below(seq.len() - piece.len().min(seq.len() - 1));
        let end = (to + piece.len()).min(seq.len());
        seq[to..end].copy_from_slice(&piece[..end - to]);
    }
    seq
}

fn random_settings(rng: &mut Rng) -> RepeatSettings {
    let mut s = defaults();
    s.min_length = rng.pick(&[8, 10, 12, 15, 20, 20, 20, 24, 30, 40]);
    s.max_mismatches = rng.pick(&[0, 1, 2, 2, 2, 3, 4]);
    s.min_tandem_length = rng.pick(&[8, 12, 20, 20, 30]);
    s.seed = rng.pick(&[6, 8, 12, 12, 15]);
    s.mismatch_penalty = rng.pick(&[1, 3, 3, 5]);
    s.inverted = rng.below(5) != 0;
    s.max_seed_partners = 1_000_000_000;
    s
}

// MARK: - The analysis of diagonals against the previous enumeration

#[test]
fn seed_sets_cover_default_settings() {
    let sets = seed_sets(20, 2, 6);
    assert_eq!(sets.len(), 3);
    assert_eq!((sets[0].block, sets[0].shapes.len(), sets[0].floor), (6, 1, 6));
    assert_eq!(sets[1].shapes, vec![vec![0, 5], vec![0, 10], vec![0, 15]]);
    assert_eq!((sets[1].block, sets[1].weight(), sets[1].floor), (5, 10, 10));
    assert_eq!((sets[2].block, sets[2].weight(), sets[2].shapes.len(), sets[2].floor), (4, 12, 6, 12));
    // Every window of 20 bases with two mismatches contains a match of at least one shape — by full enumeration of
    // the positions of the mismatches.
    for set in &sets[1..] {
        for i in 0..20 { for j in i..20 {
            let exact: Vec<bool> = (0..20).map(|p| p != i && p != j).collect();
            let hit = set.shapes.iter().any(|shape| {
                let span = shape[shape.len() - 1] + set.block;
                (0..=20 - span).any(|at| shape.iter().all(|&o| (0..set.block).all(|t| exact[(at + o + t) as usize])))
            });
            assert!(hit, "substitutions in {i} and {j}");
        } }
    }
}

#[test]
fn seed_sets_never_lose_a_window() {
    // The same for other thresholds: enumeration of all arrangements of mismatches in a window of length `least`.
    for least in [8i64, 12, 15, 20, 24, 30] {
        for budget in 0..=3i64 {
            let k = RepeatSettings { min_length: least, max_mismatches: budget, ..defaults() }.effective_seed();
            let sets = seed_sets(least, budget, k);
            for set in &sets[1..] {
                let mut places: Vec<i64> = (0..budget).collect();
                loop {
                    let exact: Vec<bool> = (0..least).map(|p| !places.contains(&p)).collect();
                    let hit = set.shapes.iter().any(|shape| {
                        let span = shape[shape.len() - 1] + set.block;
                        (0..=least - span).any(|at| shape.iter().all(|&o| (0..set.block).all(|t| exact[(at + o + t) as usize])))
                    });
                    assert!(hit, "threshold {least}, substitutions {budget}, substitutions {places:?}");
                    // the next combination of mismatch positions
                    let mut at = places.len();
                    loop {
                        if at == 0 { break; }
                        at -= 1;
                        if places[at] < least - (places.len() - at) as i64 {
                            places[at] += 1;
                            for next in at + 1..places.len() { places[next] = places[next - 1] + 1; }
                            at = usize::MAX;
                            break;
                        }
                    }
                    if at != usize::MAX { break; }
                }
            }
        }
    }
}

/// The findings of the new analysis with each seed set equal the findings of the previous enumeration. Returns
/// counters for checking that the test is not empty: [all findings, inverted, arrays (length ≥ shift), with
/// mismatches, seed sets beyond the first].
fn assert_same_hits(bases: &[u8], circular: bool, s: &RepeatSettings, note: &str) -> [usize; 5] {
    let code = encode(bases);
    let old = old_hits(&code, circular, s);
    let expected = keyed(&old);
    let sets = seed_sets(s.min_length.max(1), s.max_mismatches.max(0), s.effective_seed()).len();
    for forced in (0..sets).map(Some).chain([None]) {
        let got = keyed(&hits(&code, circular, s, forced));
        assert_eq!(got, expected, "{note}; set {forced:?}; ring {circular}; {:?}; {}", s, String::from_utf8_lossy(bases));
    }
    [old.len(), old.iter().filter(|h| h.inverted).count(), old.iter().filter(|h| !h.inverted && h.length >= h.shift).count(),
     old.iter().filter(|h| h.mismatches > 0).count(), sets - 1]
}

fn add(total: &mut [usize; 5], part: [usize; 5]) { for i in 0..5 { total[i] += part[i]; } }

#[test]
fn hits_match_old_scan_on_planted_sequences() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut total = [0usize; 5];
    for case in 0..1500 {
        let n = 30 + rng.below(if case % 10 == 0 { 3000 } else { 400 });
        let bases = planted(&mut rng, n);
        let s = random_settings(&mut rng);
        add(&mut total, assert_same_hits(&bases, case % 2 == 0, &s, &format!("case {case}")));
    }
    // The test is not empty: there are thousands of findings, among them inverted ones, tandem arrays and stretches
    // with mismatches, and in most of the cases spaced sets were checked in addition to the contiguous word.
    eprintln!("planted {total:?}");
    assert!(total[0] > 3000 && total[1] > 300 && total[2] > 300 && total[3] > 300 && total[4] > 1000, "{total:?}");
}

#[test]
fn hits_match_old_scan_on_small_rings() {
    // Short circles: the word is comparable with the length of the molecule, the half-molecule diagonal, full
    // periodicity.
    let mut rng = Rng(77);
    let mut total = [0usize; 5];
    for n in 5..48usize {
        for round in 0..24 {
            let bases: Vec<u8> = match round % 4 {
                0 => rng.bases(n),
                1 => { let unit = rng.run(1, n / 2 + 1); unit.iter().cycle().take(n).copied().collect() }
                2 => { let half = rng.bases(n / 2); [half.clone(), half, rng.bases(n % 2)].concat() }
                _ => { let half = rng.bases(n / 2); [half.clone(), turned(&half), rng.bases(n % 2)].concat() }
            };
            let s = random_settings(&mut rng);
            add(&mut total, assert_same_hits(&bases, true, &s, &format!("ring {n}, kind {}", round % 4)));
            add(&mut total, assert_same_hits(&bases, false, &s, &format!("linear {n}, kind {}", round % 4)));
        }
    }
    eprintln!("rings {total:?}");
    assert!(total[0] > 500 && total[1] > 50 && total[2] > 100, "{total:?}");
}

#[test]
fn hits_match_old_scan_on_low_complexity() {
    let mut rng = Rng(4242);
    let mut total = [0usize; 5];
    for case in 0..300 {
        let mut bases = vec![];
        while bases.len() < 150 + rng.below(250) {
            match rng.below(4) {
                0 => bases.extend(rng.run(5, 40)),
                1 => bases.extend(vec![rng.pick(b"ACGT"); 5 + rng.below(35)]),
                2 => { let unit = rng.run(2, 4); bases.extend(unit.iter().cycle().take(8 + rng.below(50)).copied().collect::<Vec<u8>>()); }
                _ => { let unit = rng.run(7, 20); bases.extend(unit.iter().cycle().take(20 + rng.below(80)).copied().collect::<Vec<u8>>()); }
            }
        }
        let s = random_settings(&mut rng);
        add(&mut total, assert_same_hits(&bases, case % 2 == 0, &s, &format!("case {case}")));
    }
    eprintln!("low {total:?}");
    assert!(total[0] > 3000 && total[2] > 1000 && total[3] > 300, "{total:?}");
}

/// Many copies of one element, almost each with its own substitutions: on the diagonal between two copies the
/// checked stretches are short and come one after another, so the slack of the pairs runs out constantly.
fn crowd(rng: &mut Rng) -> Vec<u8> {
    let element = rng.run(24, 60);
    let mut seq = rng.run(0, 20);
    for _ in 0..8 + rng.below(24) {
        let count = rng.below(4);
        let mut copy = mutated(rng, &element, count);
        if rng.below(4) == 0 { copy = turned(&copy); }
        seq.extend(copy);
        if rng.below(3) != 0 { seq.extend(rng.run(1, 12)); }
    }
    seq
}

/// Skipping the groups shifted by one position does not change the findings even where the `max_seed_partners`
/// limit is in force (the previous enumeration is no reference in that case: with it the same limit picks different
/// partners).
#[test]
fn shifted_groups_do_not_change_hits() {
    let mut rng = Rng(0x5EED_0F51);
    let (mut cases, mut found) = (0, 0);
    for case in 0..1200 {
        let n = 120 + rng.below(700);
        let bases = match case % 4 { 0 => planted(&mut rng, n), 1 => families(&mut rng, n), 2 => crowd(&mut rng), _ => {
            // many copies of one element and low-complexity stretches: more groups than the partner limit
            let element = rng.run(15, 60);
            let mut seq = vec![];
            while seq.len() < n {
                match rng.below(5) {
                    0 => seq.extend(rng.run(1, 30)),
                    1 => seq.extend(turned(&element)),
                    2 => { let unit = rng.run(1, 5); seq.extend(unit.iter().cycle().take(10 + rng.below(40)).copied().collect::<Vec<u8>>()); }
                    _ => seq.extend(element.iter().copied()),
                }
            }
            seq
        } };
        let mut s = random_settings(&mut rng);
        s.inverted = case % 5 != 0;
        s.max_seed_partners = rng.pick(&[1, 1, 2, 3, 5, 8, 20, 200]);
        if case % 4 == 2 { s.min_length = rng.pick(&[8, 10, 12, 15, 20]); s.max_seed_partners = rng.pick(&[3, 6, 12, 200, 200]); }
        let code = encode(&bases);
        let circular = case % 2 == 0;
        let sets = seed_sets(s.min_length.max(1), s.max_mismatches.max(0), s.effective_seed()).len();
        for forced in (0..sets).map(Some).chain([None]) {
            EVERY_GROUP.with(|flag| flag.set(true));
            let plain = keyed(&hits(&code, circular, &s, forced));
            EVERY_GROUP.with(|flag| flag.set(false));
            let fast = keyed(&hits(&code, circular, &s, forced));
            assert_eq!(fast, plain, "case {case}; set {forced:?}; ring {circular}; {s:?}; {}", String::from_utf8_lossy(&bases));
            cases += 1;
            found += plain.len();
        }
    }
    eprintln!("shifted groups: {cases} runs, {found} hits");
    assert!(found > 20_000, "{found}");
}

// MARK: - Individual cases

// Pieces of a random sequence; a background assembled from them without a repeated block contains no repeats.
const LEFT: &str = "GACGTTTGTGTGTTTTCCACAAGTGTATGCAGCGAACCCA";
const UNIT: &str = "TGCAGAACGAGGGCGATAGTCCGAAATCCACGATGAGCGA";
const MIDDLE: &str = "TTCCAGCGGGTGAGTTGCCGTTCCGGTAGTTAAGTTTGAGATCGCCTTTTGTTACTGACAGCCTTAAAAC";
const RIGHT: &str = "AAATTGTCTACCTAGTCTAACGGTCACATTCATATCCCGATTAAATTCCA";
const FAR: &str = "TGATTGTCGGAAGTAGCTACAAGGCCAGGAGGCCCTATGTCGTCG";
const BIG: &str = "GCATTTACTAAGCCGTCGCGCCCAAGGCGCCACCTCCGGGGTCGCCCTAGAGTTTAGTCAGCCCGTGGCCGAATACATGAGGCATCTGGCAAGGAGGCAGAGCAATCTTGCACTTACTGC";

fn cat(parts: &[&str]) -> String { parts.concat() }
fn rc(s: &str) -> String { String::from_utf8(turned(s.as_bytes())).unwrap() }
fn times(s: &str, n: usize) -> String { s.repeat(n) }
fn with(change: impl Fn(&mut RepeatSettings)) -> RepeatSettings { let mut s = defaults(); change(&mut s); s }

/// Substitution of the bases at the given positions (A↔C, G↔T).
fn substituted(s: &str, at: &[usize]) -> String {
    let mut bytes = s.as_bytes().to_vec();
    for &p in at { bytes[p] = match bytes[p] { b'A' => b'C', b'C' => b'A', b'G' => b'T', b'T' => b'G', _ => b'N' }; }
    String::from_utf8(bytes).unwrap()
}

/// The bases of a copy in its own orientation, straight from the record.
fn bases_of(copy: &RepeatCopy, r: &SeqRecord) -> Vec<u8> {
    let n = r.bases.len() as i64;
    let part: Vec<u8> = (copy.start..copy.start + copy.length).map(|p| r.bases[(p % n) as usize]).collect();
    if copy.strand < 0 { turned(&part) } else { part }
}

/// The copies of one direct or inverted repeat do not overlap (a linear molecule).
fn assert_copies_apart(text: &str, s: &RepeatSettings) {
    for r in find(&record(text.as_bytes(), false), s) {
        if r.kind == RepeatKind::Tandem { continue; }
        assert!(r.copies.len() >= 2);
        for (i, a) in r.copies.iter().enumerate() {
            for c in &r.copies[i + 1..] {
                assert!((a.start + a.length).min(c.start + c.length) <= a.start.max(c.start), "{}", show(&r));
            }
        }
    }
}

#[test]
fn pieces() {
    assert_eq!([LEFT, UNIT, MIDDLE, RIGHT, FAR, BIG].map(|s| s.len()), [40, 40, 70, 50, 45, 120]);
}

#[test]
fn effective_seed() {
    let mut s = defaults();
    assert_eq!(s.effective_seed(), 6);
    s.max_mismatches = 0; assert_eq!(s.effective_seed(), 10);
    s.max_mismatches = 1; assert_eq!(s.effective_seed(), 10);
    s.max_mismatches = 9; assert_eq!(s.effective_seed(), 6);
    s.max_mismatches = 2; s.min_length = 30; assert_eq!(s.effective_seed(), 10);
    s.min_length = 100; assert_eq!(s.effective_seed(), 10);
    s.seed = 40; assert_eq!(s.effective_seed(), 10);
    s.min_tandem_length = 40; assert_eq!(s.effective_seed(), 15);
    s.seed = 8; assert_eq!(s.effective_seed(), 8);
    s = defaults(); s.min_tandem_length = 8; assert_eq!(s.effective_seed(), 6);
}

#[test]
fn direct_repeat_reported_once() {
    let text = cat(&[LEFT, UNIT, MIDDLE, UNIT, RIGHT]);
    let r = record(text.as_bytes(), false);
    let all = find(&r, &defaults());
    assert_eq!(all.len(), 1);
    let hit = &all[0];
    assert_eq!((hit.kind, hit.length, hit.mismatches, hit.array_length, hit.start()), (RepeatKind::Direct, 40, 0, 0, 40));
    assert_eq!(hit.copies, vec![RepeatCopy::at(40, 40, 1), RepeatCopy::at(150, 40, 1)]);
    assert_eq!(bases_of(&hit.copies[0], &r), UNIT.as_bytes());
    assert_eq!(bases_of(&hit.copies[1], &r), UNIT.as_bytes());
    for min_length in [12, 15, 20, 30, 40] {
        for mismatches in 0..=3 {
            let s = with(|s| { s.min_length = min_length; s.max_mismatches = mismatches; });
            assert_eq!(found(&text, &s, false), ["D 40+40 150+40 m0"], "minimum {min_length}, substitutions {mismatches}");
        }
    }
    assert!(found(&text, &with(|s| s.min_length = 41), false).is_empty());
    assert_eq!(found(&text, &with(|s| { s.seed = 6; s.max_mismatches = 0; }), false), ["D 40+40 150+40 m0"]);
    assert_eq!(found(&text, &defaults(), true), ["D 40+40 150+40 m0"]);
    assert!(found(&text, &with(|s| s.direct = false), false).is_empty());
    assert_eq!(found(&text, &with(|s| { s.inverted = false; s.tandem = false; }), false), ["D 40+40 150+40 m0"]);
}

#[test]
fn minimum_length_boundary() {
    let (nineteen, twenty) = (&UNIT[..19], &UNIT[..20]);
    assert!(found(&cat(&[LEFT, nineteen, MIDDLE, nineteen, RIGHT]), &defaults(), false).is_empty());
    assert_eq!(found(&cat(&[LEFT, twenty, MIDDLE, twenty, RIGHT]), &defaults(), false), ["D 40+20 130+20 m0"]);
}

#[test]
fn long_repeat_is_not_split_into_windows() {
    let text = cat(&[LEFT, BIG, MIDDLE, BIG, RIGHT]);
    assert_eq!(text.len(), 400);
    for min_length in [12, 20, 60, 120] {
        for mismatches in 0..=3 {
            let s = with(|s| { s.min_length = min_length; s.max_mismatches = mismatches; });
            assert_eq!(found(&text, &s, false), ["D 40+120 230+120 m0"], "minimum {min_length}, substitutions {mismatches}");
        }
    }
    assert!(found(&text, &with(|s| s.min_length = 121), false).is_empty());
}

#[test]
fn three_copies_are_one_repeat() {
    let text = cat(&[LEFT, UNIT, MIDDLE, UNIT, RIGHT, FAR, UNIT]);
    assert_eq!(text.len(), 325);
    assert_eq!(found(&text, &defaults(), false), ["D 40+40 150+40 285+40 m0"]);
    // The third copy is flipped: the repeat is the same, each copy has its own strand.
    let mixed = cat(&[LEFT, UNIT, MIDDLE, UNIT, RIGHT, FAR, &rc(UNIT)]);
    assert_eq!(found(&mixed, &defaults(), false), ["I 40+40 150+40 285-40 m0"]);
    let r = record(mixed.as_bytes(), false);
    let hit = &find(&r, &defaults())[0];
    assert_eq!(hit.copies.iter().map(|c| c.strand).collect::<Vec<_>>(), [1, 1, -1]);
    for copy in &hit.copies { assert_eq!(bases_of(copy, &r), UNIT.as_bytes()); }
}

#[test]
fn inverted_repeat() {
    let text = cat(&[LEFT, UNIT, MIDDLE, &rc(UNIT), RIGHT]);
    let r = record(text.as_bytes(), false);
    let all = find(&r, &defaults());
    assert_eq!(all.len(), 1);
    let hit = &all[0];
    assert_eq!((hit.kind, hit.length, hit.mismatches), (RepeatKind::Inverted, 40, 0));
    assert_eq!(hit.copies, vec![RepeatCopy::at(40, 40, 1), RepeatCopy::at(150, 40, -1)]);
    assert_eq!(hit.copies[1].segments(r.length()), vec![SeqSegment::new(150, 190, -1)]);
    assert_eq!(bases_of(&hit.copies[1], &r), bases_of(&hit.copies[0], &r));
    for mismatches in 0..=3 {
        assert_eq!(found(&text, &with(|s| s.max_mismatches = mismatches), false), ["I 40+40 150-40 m0"], "substitutions {mismatches}");
    }
    assert_eq!(found(&text, &defaults(), true), ["I 40+40 150-40 m0"]);
    assert!(found(&text, &with(|s| s.inverted = false), false).is_empty());
    assert_eq!(found(&text, &with(|s| s.direct = false), false), ["I 40+40 150-40 m0"]);
}

#[test]
fn tandem_repeat() {
    let link = "CCGTATGAC";
    let four = times(link, 4);
    let text = cat(&[LEFT, &four, RIGHT]);
    let all = find(&record(text.as_bytes(), false), &defaults());
    assert_eq!(all.len(), 1);
    let hit = &all[0];
    assert_eq!((hit.kind, hit.length, hit.array_length, hit.mismatches), (RepeatKind::Tandem, 9, 36, 0));
    assert_eq!(hit.copies, [40, 49, 58, 67].map(|start| RepeatCopy::at(start, 9, 1)));
    assert_eq!(found(&text, &with(|s| s.min_tandem_length = 36), false), ["T 40+9 49+9 58+9 67+9 m0 a36"]);
    assert!(found(&text, &with(|s| s.min_tandem_length = 37), false).is_empty());
    assert_eq!(found(&text, &with(|s| s.min_length = 100), false), ["T 40+9 49+9 58+9 67+9 m0 a36"]);
    assert_eq!(found(&text, &with(|s| s.max_mismatches = 0), false), ["T 40+9 49+9 58+9 67+9 m0 a36"]);
    assert!(found(&text, &with(|s| s.tandem = false), false).is_empty());
    // An incomplete fifth unit counts towards the array length, but not towards the list of copies.
    let partial = &find(&record(cat(&[LEFT, &four, "CCGTA", RIGHT]).as_bytes(), false), &defaults())[0];
    assert_eq!((partial.array_length, partial.copies.len()), (41, 4));
    // A homopolymer and a dinucleotide.
    assert_eq!(summary(&cat(&[FAR, &times("A", 25), LEFT]), &defaults(), false), ["T 45 u1 a25 c25 m0"]);
    assert_eq!(summary(&cat(&[FAR, &times("CA", 15), RIGHT]), &defaults(), false), ["T 45 u2 a30 c15 m0"]);
}

#[test]
fn homopolymer_has_unit_of_one_or_is_not_reported() {
    let adenines = |n: usize| cat(&[FAR, &times("A", n), LEFT]);
    let guanines = |n: usize| cat(&[MIDDLE, &times("G", n), RIGHT]);
    assert!(summary(&adenines(19), &defaults(), false).is_empty());
    assert_eq!(summary(&adenines(20), &defaults(), false), ["T 45 u1 a20 c20 m0"]);
    assert_eq!(summary(&adenines(21), &defaults(), false), ["T 45 u1 a21 c21 m0"]);
    for n in 7..=40usize {
        for circular in [false, true] {
            for mismatches in 0..=3 {
                let all = summary(&adenines(n), &with(|s| s.max_mismatches = mismatches), circular);
                let note = format!("A×{n}, substitutions {mismatches}, ring {circular}");
                if n < 20 { assert!(all.is_empty(), "{note}: {all:?}"); } else { assert_eq!(all, [format!("T 45 u1 a{n} c{n} m0")], "{note}"); }
            }
        }
    }
    assert!(summary(&guanines(19), &defaults(), false).is_empty());
    assert_eq!(summary(&guanines(20), &defaults(), false), ["T 70 u1 a20 c20 m0"]);
    assert_eq!(summary(&guanines(21), &defaults(), false), ["T 70 u1 a21 c21 m0"]);
    assert_eq!(summary(&adenines(19), &with(|s| s.min_tandem_length = 19), false), ["T 45 u1 a19 c19 m0"]);
    assert_eq!(summary(&adenines(12), &with(|s| s.min_tandem_length = 12), false), ["T 45 u1 a12 c12 m0"]);
    assert_eq!(summary(&adenines(25), &with(|s| s.min_tandem_length = 25), false), ["T 45 u1 a25 c25 m0"]);
    assert!(summary(&adenines(25), &with(|s| s.min_tandem_length = 26), false).is_empty());
}

#[test]
fn short_tandem_array_must_be_exact() {
    let (ten, changed) = ("ACGGTCATGT", "ACGGTCTTGT");
    assert_eq!(summary(&cat(&[FAR, ten, ten, LEFT]), &defaults(), false), ["T 45 u10 a20 c2 m0"]);
    assert!(summary(&cat(&[FAR, ten, changed, LEFT]), &defaults(), false).is_empty());
    let link = "CCGTATGAC";
    assert!(summary(&cat(&[FAR, link, link, LEFT]), &defaults(), false).is_empty());
    assert_eq!(summary(&cat(&[FAR, link, link, LEFT]), &with(|s| s.min_tandem_length = 18), false), ["T 45 u9 a18 c2 m0"]);
    // A long array with a substitution is reported; one base substitution is counted twice — a known limitation.
    assert_eq!(summary(&cat(&[LEFT, link, link, "CCGTTTGAC", link, link, RIGHT]), &defaults(), false), ["T 40 u9 a45 c5 m2"]);
}

#[test]
fn two_low_complexity_tracts() {
    let (a, t) = (times("A", 30), times("T", 30));
    let two = ["T 45 u1 a30 c30 m0", "T 145 u1 a30 c30 m0"];
    // When tandems are not requested, arrays explain nothing and the pair of copies is not removed: two A30 tracts
    // are left with a direct repeat, and A30 with T30 with an inverted one (it runs for 34 nt over the neighbouring
    // bases, with one mismatch).
    for (other, without_tandems) in [(&a, "D 45+30 145+30 m0"), (&t, "I 40+34 145-34 m1")] {
        let text = cat(&[FAR, &a, MIDDLE, other, LEFT]);
        assert_eq!(text.len(), 215);
        for circular in [false, true] {
            for mismatches in 0..=3 {
                assert_eq!(summary(&text, &with(|s| s.max_mismatches = mismatches), circular), two, "substitutions {mismatches}, ring {circular}");
            }
        }
        assert_eq!(summary(&text, &with(|s| s.direct = false), false), two);
        assert_eq!(summary(&text, &with(|s| s.tandem = false), false), [without_tandems]);
    }
    let (ca, tg) = (times("CA", 15), times("TG", 15));
    assert_eq!(summary(&cat(&[FAR, &ca, MIDDLE, &ca, LEFT]), &defaults(), false), ["T 45 u2 a30 c15 m0", "T 145 u2 a30 c15 m0"]);
    assert_eq!(summary(&cat(&[FAR, &ca, MIDDLE, &tg, LEFT]), &defaults(), false), ["T 45 u2 a30 c15 m0", "T 145 u2 a30 c15 m0"]);
    // One tract is shorter than the threshold for tandem arrays and the other is long: the pair is reported once —
    // without copies shifted within the long tract.
    let short = times("A", 18);
    assert_eq!(summary(&cat(&[FAR, &short, MIDDLE, &a, LEFT]), &defaults(), false), ["D 45+21 145+21 m2", "T 133 u1 a30 c30 m0"]);
    let (nineteen, thymines) = (times("A", 19), times("T", 19));
    let texts = [
        cat(&[FAR, &short, MIDDLE, &a, LEFT]), cat(&[FAR, &short, MIDDLE, &t, LEFT]),
        cat(&[FAR, &nineteen, MIDDLE, &nineteen, LEFT]), cat(&[FAR, &nineteen, MIDDLE, &thymines, LEFT]),
        cat(&[FAR, &a, MIDDLE, &a, LEFT]), cat(&[FAR, &a, LEFT, &a, MIDDLE]),
    ];
    for text in &texts {
        assert_copies_apart(text, &defaults());
        assert_copies_apart(text, &with(|s| s.min_length = 12));
    }
}

#[test]
fn mismatch_limit() {
    let short = &UNIT[..30];
    let text = |at: &[usize]| cat(&[LEFT, short, MIDDLE, &substituted(short, at), RIGHT]);
    let limit = |n: i64| with(|s| s.max_mismatches = n);
    for n in 0..=3 { assert_eq!(found(&text(&[]), &limit(n), false), ["D 40+30 140+30 m0"], "substitutions {n}"); }
    let two = text(&[10, 19]);
    assert_eq!(found(&two, &defaults(), false), ["D 40+30 140+30 m2"]);
    assert_eq!(found(&two, &limit(3), false), ["D 40+30 140+30 m2"]);
    assert!(found(&two, &limit(1), false).is_empty());
    assert!(found(&two, &limit(0), false).is_empty());
    let three = text(&[10, 15, 19]);
    assert!(found(&three, &defaults(), false).is_empty());
    assert!(found(&three, &limit(1), false).is_empty());
    assert!(found(&three, &limit(0), false).is_empty());
    assert_eq!(found(&three, &limit(3), false), ["D 40+30 140+30 m3"]);
    // A substitution right at the edge is not included in the repeat; further from the edge it is.
    assert_eq!(found(&text(&[1]), &defaults(), false), ["D 42+28 142+28 m0"]);
    assert_eq!(found(&text(&[0]), &defaults(), false), ["D 41+29 141+29 m0"]);
    assert_eq!(found(&text(&[29]), &defaults(), false), ["D 40+29 140+29 m0"]);
    assert_eq!(found(&text(&[4]), &defaults(), false), ["D 40+30 140+30 m1"]);
    // An ambiguous base matches nothing and counts as a mismatch.
    let with_n = cat(&[LEFT, short, MIDDLE, &short[..14], "N", &short[15..], RIGHT]);
    assert_eq!(found(&with_n, &defaults(), false), ["D 40+30 140+30 m1"]);
}

#[test]
fn repeat_across_origin() {
    let short = &UNIT[..30];
    let (head, tail) = (&short[15..], &short[..15]);
    let text = cat(&[head, MIDDLE, short, RIGHT, tail]);
    assert_eq!(text.len(), 180);
    let r = record(text.as_bytes(), true);
    let all = find(&r, &defaults());
    assert_eq!(all.len(), 1);
    let hit = &all[0];
    assert_eq!((hit.kind, hit.mismatches), (RepeatKind::Direct, 0));
    assert_eq!(hit.copies, vec![RepeatCopy::at(85, 30, 1), RepeatCopy::at(165, 30, 1)]);
    assert_eq!(hit.copies[1].segments(180), vec![SeqSegment::new(165, 180, 1), SeqSegment::new(0, 15, 1)]);
    assert_eq!(bases_of(&hit.copies[0], &r), short.as_bytes());
    assert_eq!(bases_of(&hit.copies[1], &r), short.as_bytes());
    assert!(found(&text, &defaults(), false).is_empty());
    // Moving the origin moves the coordinates, but the repeat stays the same.
    for (origin, expected) in [(15usize, "D 70+30 150+30 m0"), (16, "D 69+30 149+30 m0"), (100, "D 65+30 165+30 m0"), (130, "D 35+30 135+30 m0")] {
        let moved = cat(&[&text[origin..], &text[..origin]]);
        assert_eq!(found(&moved, &defaults(), true), [expected], "start at {origin}");
    }
    // An inverted repeat whose second copy runs through the origin.
    let flipped = rc(short);
    let inverted = cat(&[&flipped[15..], MIDDLE, short, RIGHT, &flipped[..15]]);
    assert_eq!(found(&inverted, &defaults(), true), ["I 85+30 165-30 m0"]);
    assert!(found(&inverted, &defaults(), false).is_empty());
    let ring = record(inverted.as_bytes(), true);
    let pair = &find(&ring, &defaults())[0];
    assert_eq!(pair.copies[1].segments(180), vec![SeqSegment::new(0, 15, -1), SeqSegment::new(165, 180, -1)]);
    assert_eq!(bases_of(&pair.copies[1], &ring), short.as_bytes());
    // A tandem array running through the origin.
    let tandem = cat(&["GAC", LEFT, RIGHT, &times("CCGTATGAC", 3), "CCGTAT"]);
    assert_eq!(tandem.len(), 126);
    assert_eq!(found(&tandem, &defaults(), true), ["T 93+9 102+9 111+9 120+9 m0 a36"]);
    assert_eq!(found(&tandem, &defaults(), false), ["T 93+9 102+9 111+9 m0 a33"]);
}

#[test]
fn no_repeats() {
    let text = cat(&[LEFT, MIDDLE, RIGHT, FAR]);
    assert_eq!(text.len(), 205);
    assert!(found(&text, &defaults(), false).is_empty());
    assert!(found(&text, &defaults(), true).is_empty());
    assert!(found(&text, &with(|s| { s.min_length = 10; s.max_mismatches = 3; }), false).is_empty());
    assert!(found(&text, &with(|s| { s.min_length = 8; s.max_mismatches = 0; }), false).is_empty());
    assert!(find(&SeqRecord::default(), &defaults()).is_empty());
    assert!(found("ACGT", &defaults(), false).is_empty());
    assert!(found("AAAAA", &defaults(), false).is_empty());
    assert!(found(&times("N", 60), &defaults(), false).is_empty());
    assert!(found(&times("N", 60), &defaults(), true).is_empty());
}

// MARK: - Repeat assembly: checking against the sequence itself

/// The position on the molecule of frame position `u` of a copy.
fn spot(c: &RepeatCopy, u: i64, n: i64) -> i64 { (if c.strand > 0 { c.start + u } else { c.start + c.length - 1 - u }).rem_euclid(n) }

/// The frame position of a copy in which molecule position `p` lies.
fn inside(c: &RepeatCopy, p: i64, n: i64) -> Option<i64> {
    let d = (p - c.start).rem_euclid(n);
    if d >= c.length { return None; }
    Some(if c.strand > 0 { d } else { c.length - 1 - d })
}

/// The number of mismatches between two copies matched position by position, by direct comparison of the bases.
fn apart(code: &[u8], a: &RepeatCopy, b: &RepeatCopy) -> i64 {
    let n = code.len() as i64;
    (0..a.length).filter(|&u| {
        let (x, y) = (code[spot(a, u, n) as usize], code[spot(b, u, n) as usize]);
        if a.strand == b.strand { !(x < 4 && x == y) } else { x + y != 3 }
    }).count() as i64
}

/// The output is checked from the sequence alone: the copies of a direct or an inverted repeat are equal in
/// length and do not overlap, and `mismatches` is the largest true distance between two copies.
/// For a tandem repeat `mismatches` is the number of mismatches of the array with itself at a shift of one unit.
fn assert_sound(bases: &[u8], circular: bool, s: &RepeatSettings, out: &[SeqRepeat], note: &str) {
    let code = encode(bases);
    let n = code.len() as i64;
    let ring = if circular { n } else { 0 };
    for r in out {
        let line = format!("{note}: {}", show(r));
        assert!(r.copies.len() >= 2, "{line}");
        for c in &r.copies {
            assert!(c.length == r.length && c.start >= 0 && c.start < n && (circular || c.start + c.length <= n), "{line}");
            // The copy's own extent contains the copy itself and is not shorter than it (decision B2).
            assert!(c.extent_length >= c.length && c.extent_start >= 0 && c.extent_start < n
                    && (circular || c.extent_start + c.extent_length <= n), "{line}: copy {c:?}");
            assert_eq!(overlap(c.start, c.length, c.extent_start, c.extent_length, ring), c.length, "{line}: copy {c:?}");
        }
        if r.kind == RepeatKind::Tandem {
            let (unit, start) = (r.length, r.start());
            assert!(r.array_length >= s.min_tandem_length.max(1) && r.array_length <= n, "{line}");
            assert_eq!(r.copies.len() as i64, r.array_length / unit, "{line}");
            for (i, c) in r.copies.iter().enumerate() { assert_eq!((c.start, c.strand), ((start + i as i64 * unit) % n, 1), "{line}"); }
            let bad = (0..r.array_length - unit).filter(|&i| {
                let (x, y) = (code[((start + i) % n) as usize], code[((start + i + unit) % n) as usize]);
                !(x < 4 && x == y)
            }).count() as i64;
            assert_eq!(bad, r.mismatches, "{line}");
            continue;
        }
        assert!(r.length >= s.min_length.max(1), "{line}");
        assert!(r.copies.windows(2).all(|w| w[0].start <= w[1].start) && r.copies[0].strand == 1, "{line}");
        assert_eq!(r.kind == RepeatKind::Inverted, r.copies.iter().any(|c| c.strand < 0), "{line}");
        let mut worst = 0;
        for (i, a) in r.copies.iter().enumerate() {
            for b in &r.copies[i + 1..] {
                assert_eq!(overlap(a.start, a.length, b.start, b.length, ring), 0, "{line}");
                worst = worst.max(apart(&code, a, b));
            }
        }
        assert_eq!(worst, r.mismatches, "{line}");
        assert!(worst <= s.max_mismatches.max(0), "{line}");
    }
}

/// Molecule positions `p` and `q` are matched with each other in the output: they lie in two copies of one repeat
/// at the same frame position (and the strands of the copies correspond to the kind of the pair), or in one tandem
/// array at a distance that is a multiple of the unit.
fn matched(out: &[SeqRepeat], n: i64, inverted: bool, p: i64, q: i64) -> bool {
    out.iter().any(|r| {
        if r.kind == RepeatKind::Tandem {
            let (dp, dq) = ((p - r.start()).rem_euclid(n), (q - r.start()).rem_euclid(n));
            return !inverted && dp < r.array_length && dq < r.array_length && (dq - dp) % r.length == 0;
        }
        r.copies.iter().enumerate().any(|(i, a)| inside(a, p, n).is_some_and(|u| {
            r.copies.iter().enumerate().any(|(j, b)| i != j && (a.strand == b.strand) != inverted && spot(b, u, n) == q)
        }))
    })
}

/// The parts of a pair that are not accounted for in the output, as offsets along the first copy; the edges are
/// moved onto matching bases.
fn gaps(code: &[u8], out: &[SeqRepeat], h: &PairHit) -> Vec<(i64, i64)> {
    let n = code.len() as i64;
    let at = |t: i64| ((h.first + t) % n, (if h.inverted { h.second + h.length - 1 - t } else { h.second + t }) % n);
    let same = |t: i64| {
        let (p, q) = at(t);
        let (x, y) = (code[p as usize], code[q as usize]);
        if h.inverted { x + y == 3 } else { x < 4 && x == y }
    };
    let open = |t: i64| { let (p, q) = at(t); !matched(out, n, h.inverted, p, q) };
    let mut runs = vec![];
    let mut t = 0;
    while t < h.length {
        if !open(t) { t += 1; continue; }
        let mut end = t;
        while end < h.length && open(end) { end += 1; }
        let (mut a, mut b) = (t, end);
        while a < b && !same(a) { a += 1; }
        while b > a && !same(b - 1) { b -= 1; }
        if b > a { runs.push((a, b)); }
        t = end;
    }
    runs
}

/// The interval `[a, b)` of pair `h` lies within pair `k` in the same alignment.
fn within(h: &PairHit, a: i64, b: i64, k: &PairHit, n: i64) -> bool {
    if h.inverted != k.inverted { return false; }
    let line = |x: &PairHit| if x.inverted { x.first + x.second + x.length } else { x.second - x.first };
    if (line(h) - line(k)).rem_euclid(n) != 0 { return false; }
    (h.first + a - k.first).rem_euclid(n) + (b - a) <= k.length
}

/// Repeat assembly on a single sequence: the output is correct in itself, and no pair that was found has been
/// lost. A pair counts as accounted for if each of its parts no shorter than `min_length` is matched in the output
/// in the same alignment. The exceptions are as in the module description: both copies inside tandem arrays (such
/// a pair is reported by the periodicity of the arrays itself); a shifted alignment of copies already reported
/// (the assembly returns such pairs as a list, and for each of them it is checked that both of its copies really
/// do lie on two copies of one reported repeat).
/// Returns counters: [repeats, pairs, pairs inside arrays, shifted pairs, copies beyond two].
fn assert_assembled(bases: &[u8], circular: bool, s: &RepeatSettings, note: &str) -> [usize; 5] {
    let code = encode(bases);
    let n = code.len() as i64;
    let ring = if circular { n } else { 0 };
    let all = hits(&code, circular, s, None);
    let mut skipped = vec![];
    let out = assemble(&code, circular, s, all.clone(), &mut skipped);
    let note = format!("{note}; ring {circular}; {s:?}; {}", String::from_utf8_lossy(bases));
    assert_sound(bases, circular, s, &out, &note);
    assert_eq!(out, find(&record(bases, circular), s), "{note}");
    let arrays: Vec<&SeqRepeat> = out.iter().filter(|r| r.kind == RepeatKind::Tandem).collect();
    let least = s.min_length.max(1);
    let in_array = |start: i64, length: i64| s.tandem
        && arrays.iter().any(|a| length - overlap(start, length, a.start(), a.array_length, ring) < least);
    let mut total = [out.len(), 0, 0, skipped.len(), out.iter().filter(|r| r.kind != RepeatKind::Tandem).map(|r| r.copies.len() - 2).sum()];
    for k in &skipped {
        let lies = out.iter().filter(|r| r.kind != RepeatKind::Tandem).any(|r| {
            let on = |start: i64| -> Vec<usize> { (0..r.copies.len()).filter(|&i| overlap(start, k.length, r.copies[i].start, r.length, ring) > 0).collect() };
            let (x, z) = (on(k.first), on(k.second));
            x.iter().any(|i| z.iter().any(|j| i != j))
        });
        // The assembly does not output a pair both of whose copies lie inside arrays: the periodicity itself
        // reports it.
        if in_array(k.first, k.length) && in_array(k.second, k.length) { continue; }
        assert!(lies, "{note}: pair {k:?} dropped without the repeat it shifts");
    }
    for h in &all {
        if !h.inverted && h.length >= h.shift { continue; }
        total[1] += 1;
        if in_array(h.first, h.length) && in_array(h.second, h.length) { total[2] += 1; continue; }
        for (a, b) in gaps(&code, &out, h) {
            if b - a < s.min_length.max(1) { continue; }
            if skipped.iter().any(|k| within(h, a, b, k, n)) { continue; }
            // The same reason: a part of a pair whose two halves both lie inside arrays is not reported by the
            // output.
            let second = if h.inverted { h.second + h.length - b } else { h.second + a };
            if in_array((h.first + a).rem_euclid(n), b - a) && in_array(second.rem_euclid(n), b - a) { total[2] += 1; continue; }
            panic!("{note}: region [{a}, {b}) of the pair {h:?} vanished; output {:?}", out.iter().map(show).collect::<Vec<_>>());
        }
    }
    total
}

/// The settings for checking the assembly: every kind of repeat is enabled.
fn assembly_settings(rng: &mut Rng) -> RepeatSettings {
    let mut s = random_settings(rng);
    s.inverted = true;
    s.copy_overlap = rng.pick(&[0.8, 0.8, 0.8, 0.5, 0.9, 1.0]);
    s
}

#[test]
fn assembly_is_sound_and_complete_on_planted_sequences() {
    let mut rng = Rng(0xA5A5_1234_5678_9ABC);
    let mut total = [0usize; 5];
    for case in 0..1200 {
        let n = 30 + rng.below(if case % 10 == 0 { 2500 } else { 500 });
        let bases = planted(&mut rng, n);
        let s = if case % 3 == 0 { defaults() } else { assembly_settings(&mut rng) };
        add(&mut total, assert_assembled(&bases, case % 2 == 0, &s, &format!("case {case}")));
    }
    eprintln!("assembled planted {total:?}");
    assert!(total[0] > 2000 && total[1] > 2000, "{total:?}");
}

#[test]
fn assembly_is_sound_and_complete_on_low_complexity() {
    let mut rng = Rng(9001);
    let mut total = [0usize; 5];
    for case in 0..300 {
        let mut bases = vec![];
        while bases.len() < 150 + rng.below(250) {
            match rng.below(4) {
                0 => bases.extend(rng.run(5, 40)),
                1 => bases.extend(vec![rng.pick(b"ACGT"); 5 + rng.below(35)]),
                2 => { let unit = rng.run(2, 4); bases.extend(unit.iter().cycle().take(8 + rng.below(50)).copied().collect::<Vec<u8>>()); }
                _ => { let unit = rng.run(7, 20); bases.extend(unit.iter().cycle().take(20 + rng.below(80)).copied().collect::<Vec<u8>>()); }
            }
        }
        let s = if case % 3 == 0 { defaults() } else { assembly_settings(&mut rng) };
        add(&mut total, assert_assembled(&bases, case % 2 == 0, &s, &format!("case {case}")));
    }
    eprintln!("assembled low {total:?}");
    assert!(total[0] > 1000 && total[1] > 1000, "{total:?}");
}

/// Families: several elements, each with two to six copies in both orientations, some of the copies carrying
/// substitutions, shortened, or running into a neighbouring one.
fn families(rng: &mut Rng, n: usize) -> Vec<u8> {
    let mut seq = rng.bases(n);
    for _ in 0..1 + rng.below(4) {
        let element = rng.run(20, 180.min(n / 4));
        for _ in 0..2 + rng.below(5) {
            let (from, to) = match rng.below(4) {
                0 => { let cut = rng.below(element.len() / 3 + 1); (cut, element.len()) }
                1 => { let cut = rng.below(element.len() / 3 + 1); (0, element.len() - cut) }
                _ => (0, element.len()),
            };
            let mut piece = element[from..to].to_vec();
            if rng.below(3) == 0 { let count = 1 + rng.below(2); piece = mutated(rng, &piece, count); }
            if rng.below(3) == 0 { piece = turned(&piece); }
            if piece.len() >= seq.len() { continue; }
            let at = rng.below(seq.len() - piece.len());
            seq[at..at + piece.len()].copy_from_slice(&piece);
        }
    }
    seq
}

#[test]
fn assembly_is_sound_and_complete_on_families() {
    let mut rng = Rng(31337);
    let mut total = [0usize; 5];
    for case in 0..600 {
        let n = 200 + rng.below(if case % 8 == 0 { 3000 } else { 900 });
        let bases = families(&mut rng, n);
        let s = if case % 2 == 0 { defaults() } else { assembly_settings(&mut rng) };
        add(&mut total, assert_assembled(&bases, case % 4 < 2, &s, &format!("case {case}")));
    }
    eprintln!("assembled families {total:?}");
    assert!(total[0] > 1000 && total[4] > 500, "{total:?}");
}

// MARK: - Cases from the review of the core (§3.11 and §3.12)

/// §3.11: a 1000 nt element stands at positions 1150 and 4150, and its first 851 nt also at position 300, right
/// up against the first copy. The pair 300↔4150 used to be lost because its copy runs into the copy at 1150.
fn review_overlap_case() -> Vec<u8> {
    let mut rng = Rng(311);
    let mut seq = rng.bases(5450);
    let mut element = rng.bases(1000);
    element[850] = element[0];
    element[851] = element[1];
    element[852] = b"ACGT"[(b"ACGT".iter().position(|&c| c == element[2]).unwrap() + 1) % 4];
    seq[1150..2150].copy_from_slice(&element);
    seq[4150..5150].copy_from_slice(&element);
    seq[300..1151].copy_from_slice(&element[..851]);
    // The edges of the repeats are set unambiguously: the bases before and after them are deliberately different.
    let index = |b: u8| b"ACGT".iter().position(|&c| c == b).unwrap();
    seq[4149] = b"ACGT"[(index(seq[1149]) + 2) % 4];
    seq[299] = *b"ACGT".iter().find(|&&c| c != seq[4149] && c != seq[1149]).unwrap();
    seq[2150] = b"ACGT"[(index(seq[5150]) + 2) % 4];
    seq
}

#[test]
fn pair_next_to_another_repeat_is_not_lost() {
    let seq = review_overlap_case();
    let text = String::from_utf8(seq.clone()).unwrap();
    // With the default threshold the previous assembly did not report the pair 300↔4150; with a threshold of 1.0
    // it did.
    let before = |overlap: f64| -> Vec<String> { legacy::find(&record(&seq, false), &with(|s| s.copy_overlap = overlap)).iter().map(show).collect() };
    assert_eq!(before(0.8), ["T 300+850 1150+850 m0 a1702", "D 1150+1000 4150+1000 m0"]);
    assert_eq!(before(1.0), ["T 300+850 1150+850 m0 a1702", "D 300+852 4150+852 m0", "D 1150+1000 4150+1000 m0"]);
    for overlap in [0.5, 0.8, 0.9, 1.0] {
        let s = with(|s| s.copy_overlap = overlap);
        assert_eq!(found(&text, &s, false), ["T 300+850 1150+850 m0 a1702", "D 300+852 4150+852 m0", "D 1150+1000 4150+1000 m0"], "threshold {overlap}");
        assert_assembled(&seq, false, &s, "section 3.11");
    }
}

/// §3.12: three stretches of one element, shifted relative to each other. They used to end up in one repeat with
/// "zero mismatches", although the reported copies did not match; now the copies are equal and match position by
/// position.
#[test]
fn shifted_copies_are_aligned() {
    let mut rng = Rng(312);
    let element = rng.bases(30);
    let mut seq = rng.bases(400);
    seq[50..76].copy_from_slice(&element[..26]);
    seq[150..180].copy_from_slice(&element);
    seq[300..326].copy_from_slice(&element[4..]);
    let r = record(&seq, false);
    // The previous answer: copies of different lengths (26 and 27) and "zero mismatches", although as reported
    // they do not match.
    let old = legacy::find(&r, &defaults());
    assert_eq!(old.iter().map(show).collect::<Vec<_>>(), ["D 50+26 154+27 300+27 m0"]);
    assert_ne!(bases_of(&old[0].copies[0], &r)[..26], bases_of(&old[0].copies[1], &r)[..26]);
    // The new answer: the common part of the three copies, the bases matching position by position.
    let new = find(&r, &defaults());
    assert_eq!(new.iter().map(show).collect::<Vec<_>>(), ["D 54+22 154+22 300+22 m0"]);
    for copy in &new[0].copies { assert_eq!(bases_of(copy, &r), &element[4..26]); }
    assert_assembled(&seq, false, &defaults(), "section 3.12");
}

/// Simple sequences: each element has exactly two copies, and the copies of different elements do not touch.
fn pairs_only(rng: &mut Rng, n: usize) -> Vec<u8> {
    let mut seq = vec![];
    let mut waiting: Vec<Vec<u8>> = vec![];
    for _ in 0..1 + rng.below(4) {
        let element = rng.run(22, 100);
        let mut twin = element.clone();
        if rng.below(3) == 0 { twin = turned(&twin); }
        if rng.below(3) == 0 { let count = 1 + rng.below(2); twin = mutated(rng, &twin, count); }
        waiting.push(element);
        waiting.push(twin);
    }
    while !waiting.is_empty() {
        seq.extend(rng.run(25, 60));
        let at = rng.below(waiting.len());
        seq.extend(waiting.swap_remove(at));
    }
    seq.extend(rng.run(25, n / 4 + 1));
    seq
}

// MARK: - Comparison with the previous assembly, and the seeded ground truth

/// What must not have changed: tandem repeats are always the same, and where each element has two copies and the
/// elements do not touch, the answer coincides with the previous one entirely.
#[test]
fn tandems_and_isolated_pairs_match_previous_grouping() {
    let tandems = |list: &[SeqRepeat]| list.iter().filter(|r| r.kind == RepeatKind::Tandem).cloned().collect::<Vec<_>>();
    let mut rng = Rng(7932);
    let (mut arrays, mut repeats, mut same) = (0, 0, 0);
    for case in 0..900 {
        let n = 200 + rng.below(900);
        let kind = case % 3;
        let bases = match kind { 0 => planted(&mut rng, n), 1 => families(&mut rng, n), _ => pairs_only(&mut rng, n) };
        let s = if case % 2 == 0 { defaults() } else { random_settings(&mut rng) };
        let r = record(&bases, case % 4 < 2);
        let (old, new) = (legacy::find(&r, &s), find(&r, &s));
        assert_eq!(tandems(&old), tandems(&new), "case {case}");
        arrays += tandems(&new).len();
        if old == new { same += 1; }
        if kind == 2 && case % 2 == 0 {
            assert_eq!(old, new, "case {case}: {}", String::from_utf8_lossy(&bases));
            repeats += new.len();
        }
    }
    eprintln!("previous grouping: arrays {arrays}, isolated repeats {repeats}, identical answers {same} of 900");
    assert!(arrays > 200 && repeats > 300, "{arrays} {repeats}");
}

/// Seeded ground truth: exact copies of several elements in both orientations, from two to six copies of each.
/// Every pair of copies must be matched in the output over the whole length of the element, and the copies of one
/// element must come together into a single repeat.
#[test]
fn seeded_exact_copies_are_all_reported() {
    let mut rng = Rng(20261116);
    let (mut pairs, mut elements, mut whole) = (0, 0, 0);
    // The pairs both of whose copies ended up inside tandem arrays: such a pair is reported by the periodicity
    // itself.
    let mut in_arrays = 0;
    // For comparison: how many pairs and elements the previous assembly reported just as completely.
    let (mut pairs_before, mut whole_before) = (0, 0);
    for case in 0..400 {
        let circular = case % 2 == 0;
        let mut seq = rng.run(30, 60);
        // (element, start, flipped)
        let mut truth: Vec<(usize, usize, bool)> = vec![];
        let mut lengths = vec![];
        let mut waiting: Vec<(usize, Vec<u8>, bool)> = vec![];
        for id in 0..1 + rng.below(4) {
            let element = rng.run(20, 180);
            lengths.push(element.len());
            for copy in 0..2 + rng.below(5) {
                let flip = copy > 0 && rng.below(3) == 0;
                waiting.push((id, if flip { turned(&element) } else { element.clone() }, flip));
            }
        }
        while !waiting.is_empty() {
            let at = rng.below(waiting.len());
            let (id, piece, flip) = waiting.swap_remove(at);
            truth.push((id, seq.len(), flip));
            seq.extend(piece);
            seq.extend(rng.run(3, 80));
        }
        let s = defaults();
        let out = find(&record(&seq, circular), &s);
        let before = legacy::find(&record(&seq, circular), &s);
        assert_sound(&seq, circular, &s, &out, &format!("case {case}"));
        let code = encode(&seq);
        let n = seq.len() as i64;
        let ring = if circular { n } else { 0 };
        // Two copies of an element that end up next to each other form a tandem array; a pair both of whose copies
        // lie inside arrays is not reported as a separate repeat (see the module description).
        let tandems: Vec<&SeqRepeat> = out.iter().filter(|r| r.kind == RepeatKind::Tandem).collect();
        let in_array = |start: i64, length: i64| tandems.iter().any(|a| 2 * overlap(start, length, a.start(), a.array_length, ring) > length);
        for id in 0..lengths.len() {
            let copies: Vec<&(usize, usize, bool)> = truth.iter().filter(|t| t.0 == id).collect();
            elements += 1;
            let arrayed = |t: &(usize, usize, bool)| in_array(t.1 as i64, lengths[id] as i64);
            for (i, a) in copies.iter().enumerate() {
                for b in &copies[i + 1..] {
                    let pair = PairHit { inverted: a.2 != b.2, first: a.1 as i64, second: b.1 as i64, length: lengths[id] as i64, mismatches: 0, shift: 0 };
                    if arrayed(a) && arrayed(b) { in_arrays += 1; }
                    else { assert!(gaps(&code, &out, &pair).is_empty(), "case {case}: pair {pair:?} not counted in full; output {:?}; {}", out.iter().map(show).collect::<Vec<_>>(), String::from_utf8_lossy(&seq)); }
                    pairs += 1;
                    if gaps(&code, &before, &pair).is_empty() { pairs_before += 1; }
                }
            }
            // A single repeat that contains all the copies of the element.
            let together = out.iter().any(|r| r.kind != RepeatKind::Tandem && copies.iter().all(|t| r.copies.iter().any(|c| c.start <= t.1 as i64 && t.1 as i64 + lengths[id] as i64 <= c.start + c.length)));
            if together { whole += 1; } else { assert!(copies.iter().filter(|t| arrayed(t)).count() >= 2, "case {case}: element {id} not reported as one repeat; output {:?}", out.iter().map(show).collect::<Vec<_>>()); }
            let together = before.iter().any(|r| r.kind != RepeatKind::Tandem && copies.iter().all(|t| r.copies.iter().any(|c| c.start <= t.1 as i64 && t.1 as i64 + lengths[id] as i64 <= c.start + c.length)));
            if together { whole_before += 1; }
        }
    }
    eprintln!("seeded: pairs {pairs} (before {pairs_before}), of them inside tandem arrays {in_arrays}, elements {elements}, \
elements reported as one repeat {whole} (before {whole_before})");
    assert!(pairs > 3000, "{pairs}");
    // An element is reported as one repeat if its copies have not ended up inside tandem arrays. On this set that
    // happens to one element out of 995, and the previous core brought fewer elements together.
    assert!(whole + 2 >= elements && whole > whole_before, "{whole} of {elements}, before {whole_before}");
}

/// Finding the start of k matches 64 positions at a time (`Lane::next_run`) against the step-by-step search of the
/// previous analysis: low-complexity and random texts, letters outside ACGT, all k, and windows at the edges of the
/// text.
#[test]
fn word_scan_finds_the_same_run_as_the_step_scan() {
    let mut g = Rng(77);
    for round in 0..400 {
        let n = 40 + g.below(400);
        let alphabet: &[u8] = if round % 3 == 0 { &[0, 1] } else if round % 3 == 1 { &[0, 1, 2, 3] } else { &[0, 1, 2, 3, 4] };
        let mut text: Vec<u8> = (0..n).map(|_| g.pick(alphabet)).collect();
        if round % 5 == 0 { let p = g.below(n / 2); for i in 0..n / 4 { if p + i + 7 < n { text[p + i + 7] = text[p + i]; } } }
        let lane = Lane { text: &text, offset: 0, inverted: false };
        for _ in 0..20 {
            let number = 1 + g.below(n / 2) as i64;
            let k = 1 + g.below(15) as i64;
            let last = n as i64 - number - k;
            if last < 0 { continue; }
            let a = g.below(last as usize + 1) as i64;
            let to = a + g.below((last - a) as usize + 1) as i64;
            let step = (a..=to).find(|&s| (s..s + k).all(|p| lane.same(number, p)));
            match lane.next_run(number, a, to, k) {
                Ok(at) => assert_eq!(Some(at), step, "n {n} number {number} k {k} a {a} to {to}"),
                Err(stop) => { assert_eq!(step, None, "n {n} number {number} k {k} a {a} to {to}"); assert!(stop > to); }
            }
        }
    }
}
