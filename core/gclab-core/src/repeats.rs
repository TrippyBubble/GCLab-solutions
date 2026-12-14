//! Repeats and self-similarity of a molecule: direct, inverted and tandem repeats, and the dot plot.
//!
//! Pair search is seed-and-extend (the idea of Altschul et al. 1990): a matching word is extended along the
//! diagonal while the mismatch budget lasts, and among the windows around it the best one by length minus the
//! mismatch penalty is chosen. Enumerating all pairs of identical short words has been replaced by a filter:
//! candidates on a diagonal are found by a longer spaced seed which, by the pigeonhole principle, misses no
//! stretch that passes selection (see `seed_sets`), while the analysis of the diagonal itself is unchanged
//! (see `Tracer`). The findings do not change as a result, while the number of checks on a random sequence
//! falls several hundredfold.
//!
//! Assembling a repeat from pairs (`assemble`):
//! - a match of the molecule with itself at a shift no greater than the length of the match is a tandem array;
//!   pairs both of whose copies lie inside arrays are not reported separately: such a pair is equally true when
//!   each copy is shifted by the period of its own array, and the periodicity itself yields it. Copies of a family
//!   that end up inside arrays after the shared interval has been narrowed do not leave the family (decision B3,
//!   option "b"): pairs of "copy inside an array — copy outside" are not explained by arrays, and in the
//!   acceptance set, review, §3.11, it is exactly those that explain 7 cases out of 31;
//! - the remaining pairs are assembled into families from the longest to the shortest. A family has a common
//!   frame (an alignment without insertions) and a common interval within it: all copies of the repeat are equal
//!   in length and matched position by position, so a reported repeat can be checked from the output alone. How
//!   much the copy itself matches, before the shared interval is narrowed, is visible in
//!   `RepeatCopy::extent_start` and `extent_length` (decision B2 of the review);
//! - a copy joins a family only if it differs from every already accepted copy in no more than
//!   `max_mismatches` positions; the distances are computed by direct comparison of bases, and the repeat's
//!   `mismatches` is the largest of them. An ambiguous base matches nothing;
//! - copies of one repeat do not overlap. If a new copy is shorter than the shared interval or runs into an
//!   accepted one, the interval is narrowed, but only while every pair already assigned to the family is left
//!   with less than `min_length` unaccounted for at each edge (such a remainder would not be a repeat by
//!   itself), and not below the fraction `copy_overlap` of the frame length. When that does not work out, the
//!   pair stays a separate repeat, so no pair that was found is ever lost because of the proximity of another
//!   repeat;
//! - a pair that merely repeats, with a shift, an alignment of the same two stretches that has already been
//!   found (the copies "slide" within a low-complexity stretch) is not reported. That is taken to be the case
//!   only if one copy of the pair lies almost entirely (the fraction `copy_overlap`) on a copy of an already
//!   reported repeat, and the other by more than a third on another of its copies: then the pair follows from
//!   that repeat and from the internal repetitiveness of its copies;
//! - the part of a pair that did not join the family is returned to the analysis as a separate pair if it is not
//!   shorter than `min_length`.
//!
//! The dot plot — Gibbs & McIntyre 1970.

use crate::model::{SeqRecord, SeqSegment};
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BTreeSet, BinaryHeap, HashMap};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RepeatCopy {
    /// The interval `[start, start + length)` on the forward strand, zero-based; on a circle it may run through
    /// the origin.
    pub start: i64,
    pub length: i64,
    /// 1 — the copy reads along the forward strand, −1 — along the reverse one.
    pub strand: i64,
    /// The copy's own extent: the longest **single** match of this copy with another copy of the same family,
    /// before the shared interval was narrowed. The copies of a family are equal in length and matched position by
    /// position (`length`), while here it is visible how much of this copy matches in the molecule itself:
    /// `[extent_start, extent_start + extent_length)` always contains `[start, start + length)` and may be longer
    /// (decision B2 of the review, cases G-rep-ori-004 and G-rep-ori-026: pairs of 22 and 1275 nt in families of
    /// length 20 and 1274 nt). This is not a union of several matches: over that whole interval the copy matches
    /// one and the same copy of the family. For a unit of a tandem array it coincides with the unit itself.
    pub extent_start: i64,
    pub extent_length: i64,
}

impl RepeatCopy {
    /// A copy whose own extent is the copy itself (tandem units, the previous assembly).
    pub fn at(start: i64, length: i64, strand: i64) -> Self {
        RepeatCopy { start, length, strand, extent_start: start, extent_length: length }
    }

    pub fn segments(&self, n: i64) -> Vec<SeqSegment> {
        let end = self.start + self.length;
        if end <= n { return vec![SeqSegment::new(self.start, end, self.strand)]; }
        let mut parts = vec![SeqSegment::new(self.start, n, self.strand), SeqSegment::new(0, end - n, self.strand)];
        if self.strand < 0 { parts.reverse(); }
        parts
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum RepeatKind {
    #[serde(rename = "Прямой")] Direct,
    #[serde(rename = "Инвертированный")] Inverted,
    #[serde(rename = "Тандемный")] Tandem,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SeqRepeat { pub kind: RepeatKind, pub copies: Vec<RepeatCopy>, pub length: i64, pub mismatches: i64, pub array_length: i64 }

impl SeqRepeat { pub fn start(&self) -> i64 { self.copies.first().map_or(0, |c| c.start) } }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct RepeatSettings {
    pub min_length: i64,
    pub min_tandem_length: i64,
    pub max_mismatches: i64,
    pub mismatch_penalty: i64,
    pub seed: i64,
    pub max_seed_partners: i64,
    pub copy_overlap: f64,
    pub direct: bool,
    pub inverted: bool,
    pub tandem: bool,
}
impl Default for RepeatSettings {
    fn default() -> Self {
        RepeatSettings { min_length: 20, min_tandem_length: 20, max_mismatches: 2, mismatch_penalty: 3, seed: 12, max_seed_partners: 200,
            copy_overlap: 0.8, direct: true, inverted: true, tandem: true }
    }
}

pub const SHORTEST_SEED: i64 = 6;
pub const LONGEST_SEED: i64 = 15;
pub const LARGEST_PLOT_SIDE: i64 = 4096;

impl RepeatSettings {
    pub fn effective_seed(&self) -> i64 {
        let pair_seed = self.min_length.max(1) / (self.max_mismatches.max(0) + 1);
        let array_seed = (self.min_tandem_length.max(1) + 1) / 2;
        SHORTEST_SEED.max(self.seed.min(LONGEST_SEED).min(pair_seed).min(array_seed))
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct DotPlot { pub width: i64, pub height: i64, pub x_length: i64, pub y_length: i64, pub word: i64, pub forward: Vec<u16>, pub reverse: Vec<u16> }

#[derive(Clone, Copy, Debug)]
struct PairHit { inverted: bool, first: i64, second: i64, length: i64, mismatches: i64, shift: i64 }
impl PairHit { fn rank(&self) -> [i64; 5] { [-self.length, self.mismatches, self.first, self.second, self.inverted as i64] } }

struct Words {
    /// The key of the word at each position; read only by the previous enumeration, kept for the tests as a
    /// reference.
    #[cfg_attr(not(test), allow(dead_code))]
    keys: Vec<i32>,
    index: HashMap<i32, Vec<i32>>,
}

struct Lane<'a> { text: &'a [u8], offset: i64, inverted: bool }
impl Lane<'_> {
    #[inline]
    fn same(&self, number: i64, p: i64) -> bool {
        let x = self.text[(self.offset + p) as usize];
        if self.inverted { return x + self.text[(self.offset + number - p) as usize] == 3; }
        x < 4 && x == self.text[(self.offset + number + p) as usize]
    }
}

impl Lane<'_> {
    /// Forward diagonal: `same` for 64 positions starting at `p` — one bit per position (bit b is position p + b).
    /// None — the 64 positions do not fit in the text.
    #[inline]
    fn match_word(&self, number: i64, p: i64) -> Option<u64> {
        const N_BIT: u64 = 0x0404_0404_0404_0404;
        const ONES: u64 = 0x0101_0101_0101_0101;
        const PACK: u64 = 0x0102_0408_1020_4080;
        let t = self.text;
        let (i, j) = ((self.offset + p) as usize, (self.offset + number + p) as usize);
        if i.max(j) + 64 > t.len() { return None; }
        let (x8, y8) = (&t[i..i + 64], &t[j..j + 64]);
        let mut bits = 0u64;
        for c in 0..8 {
            let x = u64::from_le_bytes(x8[8 * c..8 * c + 8].try_into().unwrap());
            let y = u64::from_le_bytes(y8[8 * c..8 * c + 8].try_into().unwrap());
            // The letter codes 0…4 occupy the three low bits of a byte; a non-zero byte is a mismatch (the letters
            // differ, or the first copy has something other than A, C, G, T).
            let w = (x ^ y) | (x & N_BIT);
            let same = ((w | (w >> 1) | (w >> 2)) & ONES) ^ ONES;
            bits |= (same.wrapping_mul(PACK) >> 56) << (8 * c);
        }
        Some(bits)
    }

    /// Forward diagonal: the first start `a' ∈ [a, to]` from which `same` holds for `k` positions in a row — the
    /// same as the step-by-step search in `Tracer::replay`, but positions are compared 64 at a time. Ok(a') — it
    /// was found; Err(x) — it was not; x = to + 1 (the step-by-step search would not have stopped earlier).
    fn next_run(&self, number: i64, a: i64, to: i64, k: i64) -> Result<i64, i64> {
        debug_assert!(!self.inverted && (1..64).contains(&k));
        let found = |start: i64| if start <= to { Ok(start) } else { Err(to + 1) };
        // run — how many positions in a row before p match (counting only from a).
        let (mut p, mut run) = (a, 0i64);
        while p - run <= to {
            match self.match_word(number, p) {
                Some(m) => {
                    if run + (!m).trailing_zeros() as i64 >= k { return found(p - run); }
                    // Stretches of k matches lying entirely inside the word: bit b is for position p + b.
                    let (mut r, mut len) = (m, 1i64);
                    while len < k { let s = len.min(k - len); r &= r >> s; len += s; }
                    if r != 0 { return found(p + r.trailing_zeros() as i64); }
                    run = m.leading_ones() as i64;
                    p += 64;
                }
                None => {
                    if self.same(number, p) {
                        run += 1;
                        p += 1;
                        if run >= k { return found(p - run); }
                    } else {
                        run = 0;
                        p += 1;
                    }
                }
            }
        }
        Err(to + 1)
    }
}

fn overlap(a: i64, la: i64, b: i64, lb: i64, ring: i64) -> i64 {
    let plain = 0.max((a + la).min(b + lb) - a.max(b));
    if ring <= 0 { return plain; }
    let ahead = 0.max((a + la).min(b + lb + ring) - a.max(b + ring));
    let behind = 0.max((a + la).min(b + lb - ring) - a.max(b - ring));
    plain + ahead + behind
}

const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    let mut b = 0;
    while b < 256 {
        t[b] = match (b as u8) & 0xDF { 65 => 0, 67 => 1, 71 => 2, 84 | 85 => 3, _ => 4 };
        b += 1;
    }
    t
};
fn encode(bases: &[u8]) -> Vec<u8> { bases.iter().map(|&b| CODE[b as usize]).collect() }

fn word_index(code: &[u8], k: i64, circular: bool) -> Words {
    let n = code.len();
    let mut keys = vec![-1i32; n];
    let mut index: HashMap<i32, Vec<i32>> = HashMap::new();
    if k < 1 || k > LONGEST_SEED || (n as i64) < k { return Words { keys, index }; }
    let ku = k as usize;
    let mask = (1i64 << (2 * k)) - 1;
    let (mut key, mut valid) = (0i64, 0usize);
    let top = if circular { n + ku - 1 } else { n };
    for i in 0..top {
        let c = code[if i < n { i } else { i - n }] as i64;
        if c > 3 { valid = 0; key = 0; continue; }
        key = ((key << 2) | c) & mask; valid += 1;
        if valid >= ku {
            let start = i + 1 - ku;
            keys[start] = key as i32;
            index.entry(key as i32).or_default().push(start as i32);
        }
    }
    Words { keys, index }
}

fn reverse_complement_key(key: i32, k: i64) -> i32 {
    let (mut rest, mut out) = (key as i64, 0i64);
    for _ in 0..k { out = (out << 2) | (3 - (rest & 3)); rest >>= 2; }
    out as i32
}

/// The longest record the repeat search works on: positions and diagonal numbers are stored in 32 bits.
pub const LONGEST_RECORD: i64 = 1 << 29;

pub fn find(r: &SeqRecord, s: &RepeatSettings) -> Vec<SeqRepeat> {
    let n = r.length();
    if n <= s.effective_seed() || n > LONGEST_RECORD { return vec![]; }
    let code = encode(&r.bases);
    let found = hits(&code, r.circular, s, None);
    assemble(&code, r.circular, s, found, &mut vec![])
}

// MARK: - Finding pairs of matching stretches

/// The state of one diagonal while its seeds are being analysed.
struct Diagonal { checked: i64, reported: i64, ring_stop: i64 }

/// A set of filter seeds. A seed is `shapes[i].len()` blocks of `block` bases each, the blocks standing at the
/// offsets from `shapes[i]`; between the blocks the bases are not compared. `floor` is the span of a shape without
/// the gaps: forward diagonals with a shift smaller than `floor` are analysed in full, without the filter.
struct Seeds { block: i64, shapes: Vec<Vec<i64>>, floor: i64 }

const INDEX_COST: f64 = 25.0;
// By a measurement on the M series (2026-11), checking a chance seed match costs 7–8 times as much as writing a word
// into the index, not 3.2 as assumed here, and a set of three blocks would already pay off from about 300 kb. But the
// estimate cannot be changed without revising the answer: under the `max_seed_partners` limit different seed sets find
// different pairs (the limit cuts different occurrence lists), so the choice of set is part of the answer and not only
// of the speed.
const HIT_COST: f64 = 80.0;
const WALK_COST: f64 = 2.0;

impl Seeds {
    fn weight(&self) -> i64 { self.block * self.shapes[0].len() as i64 }

    /// A rough estimate of the work on a random sequence of length `n`: sorting the words, chance seed matches,
    /// and the diagonals that are walked in full.
    fn cost(&self, n: f64, both: bool) -> f64 {
        let shapes = self.shapes.len() as f64;
        let strands = if both { 2.0 } else { 1.0 };
        let chance = 0.25f64.powi(self.weight() as i32);
        INDEX_COST * shapes * n * strands + HIT_COST * shapes * n * n * chance * strands / 2.0 + WALK_COST * self.floor as f64 * n
    }
}

/// Seed sets, none of which loses any finding of the previous enumeration (a contiguous word of length `k`).
///
/// A finding is either a stretch at least `least` long with no more than `budget` mismatches, or an exact stretch
/// on a diagonal whose shift is smaller than `least` (and whose length is not less than the shift). The first set
/// is a single contiguous word: by the pigeonhole principle, a window of `least` bases with `budget` mismatches
/// contains an exact segment of ⌊least / (budget + 1)⌋, and a finding of the previous enumeration always contains
/// an exact word of length `k`. The other sets are families of e = 2 and e = 3 blocks: the window is divided into
/// `budget + e` parts, at least e of them are left free of mismatches, and the first e such parts are separated by
/// no more than `budget` parts containing mismatches. Enumerating all arrangements of the gaps yields shapes, one
/// of which is bound to match (the same principle as in filters that partition the pattern: Baeza-Yates &
/// Perleberg 1996; Navarro 2001, a survey, the section on filtering).
fn seed_sets(least: i64, budget: i64, k: i64) -> Vec<Seeds> {
    let plain = k.max((least / (budget + 1)).min(16));
    let mut sets = vec![Seeds { block: plain, shapes: vec![vec![0]], floor: plain }];
    for blocks in 2..=3i64 {
        let part = least / (budget + blocks);
        let block = part.min(16 / blocks);
        if block < 1 || block * blocks <= plain { continue; }
        let mut shapes: Vec<Vec<i64>> = vec![];
        let mut gaps = vec![0i64; (blocks - 1) as usize];
        'all: loop {
            if gaps.iter().sum::<i64>() <= budget {
                let mut offsets = vec![0i64];
                for g in &gaps { offsets.push(offsets[offsets.len() - 1] + part * (1 + g)); }
                shapes.push(offsets);
            }
            let mut at = 0;
            loop {
                if at == gaps.len() { break 'all; }
                gaps[at] += 1;
                if gaps[at] <= budget { break; }
                gaps[at] = 0;
                at += 1;
            }
        }
        if shapes.len() > 64 { continue; }
        sets.push(Seeds { block, shapes, floor: part * (blocks - 1) + block });
    }
    sets
}

/// The keys of blocks of length `block` at every position; `u64::MAX` — the block contains a letter outside ACGT,
/// or the block runs past the end of a linear molecule.
fn block_keys(code: &[u8], block: usize, circular: bool) -> Vec<u64> {
    let n = code.len();
    let mut keys = vec![u64::MAX; n];
    if block == 0 || block > 16 || block > n { return keys; }
    let mask = (1u64 << (2 * block)) - 1;
    let (mut key, mut valid) = (0u64, 0usize);
    let top = if circular { n + block - 1 } else { n };
    for i in 0..top {
        let c = code[if i < n { i } else { i - n }] as u64;
        if c > 3 { valid = 0; key = 0; continue; }
        key = ((key << 2) | c) & mask;
        valid += 1;
        if valid >= block { keys[i + 1 - block] = key; }
    }
    keys
}

const MINUS: u64 = 1 << 31;
const POSITION: u64 = MINUS - 1;

/// Sorts the "key, strand, position" entries by key. The entries arrive ordered by strand and position, and radix
/// sort is stable, so within one key that order is preserved.
fn sort_entries(entries: &mut Vec<u64>, spare: &mut Vec<u64>, bits: u32) {
    if entries.len() < 1024 { entries.sort_unstable(); return; }
    spare.clear();
    spare.resize(entries.len(), 0);
    let (mut shift, end) = (32u32, 32 + bits);
    while shift < end {
        let width = (end - shift).min(11);
        let mask = (1u64 << width) - 1;
        let mut starts = vec![0usize; (1usize << width) + 1];
        for &e in entries.iter() { starts[((e >> shift) & mask) as usize + 1] += 1; }
        for d in 0..(1usize << width) { starts[d + 1] += starts[d]; }
        for &e in entries.iter() {
            let d = ((e >> shift) & mask) as usize;
            spare[starts[d]] = e;
            starts[d] += 1;
        }
        std::mem::swap(entries, spare);
        shift += width;
    }
}

/// Analysis of the diagonals of one orientation (forward or inverted).
///
/// The work goes in two passes. The first: every match of a filter seed is checked on the spot — the stretch
/// around it, with an allowance of `budget` mismatches in each direction; if the stretch contains a window that
/// would pass selection, the stretch is recorded as a segment of the possible starts of a word of length `k` on
/// its own diagonal. The second (`replay`): the recorded segments of each diagonal are walked from left to right,
/// and every exact word of length `k` is analysed by the same rules and with the same diagonal state as in the
/// previous enumeration of all pairs of words. The findings therefore coincide with the previous ones until the
/// `max_seed_partners` limit takes effect.
struct Tracer<'a> {
    lane: Lane<'a>,
    n: i64,
    circular: bool,
    k: i64,
    budget: i64,
    cost: i64,
    least: i64,
    seen_from: Vec<i32>,
    seen_to: Vec<i32>,
    zones: Vec<(u32, i32, i32)>,
    marks: Vec<i64>,
}

impl<'a> Tracer<'a> {
    fn new(text: &'a [u8], n: i64, circular: bool, inverted: bool, k: i64, s: &RepeatSettings) -> Self {
        let size = (2 * n + 1) as usize;
        Tracer {
            lane: Lane { text, offset: if circular { n } else { 0 }, inverted },
            n, circular, k,
            budget: s.max_mismatches.max(0),
            cost: s.mismatch_penalty.max(1) + 1,
            least: s.min_length.max(1),
            seen_from: vec![i32::MAX; size],
            seen_to: vec![i32::MIN; size],
            zones: vec![],
            marks: vec![],
        }
    }

    fn ring(&self) -> bool { self.circular && !self.lane.inverted }

    /// On a circle, at a shift of exactly half the molecule the diagonal repeats every half molecule.
    fn period(&self, number: i64) -> i64 { if 2 * number == self.n { self.n / 2 } else { self.n } }

    /// The whole diagonal of a direct repeat goes to analysis in full.
    fn whole(&mut self, number: i64) {
        let (n, k) = (self.n, self.k);
        if self.circular {
            if 2 * number > n || n - number < k { return; }
            self.zones.push((number as u32, 0, (self.period(number) - 1) as i32));
        } else if n - number >= k {
            self.zones.push((number as u32, 0, (n - number - k) as i32));
        }
    }

    /// A segment of starts of a word of length `k` on a diagonal goes to analysis.
    fn note(&mut self, number: i64, first: i64, last: i64) {
        if last < first { return; }
        if !self.ring() { self.zones.push((number as u32, first as i32, last as i32)); return; }
        let period = self.period(number);
        let length = last - first + 1;
        if length >= period { self.zones.push((number as u32, 0, (period - 1) as i32)); return; }
        let start = first.rem_euclid(period);
        if start + length <= period {
            self.zones.push((number as u32, start as i32, (start + length - 1) as i32));
        } else {
            self.zones.push((number as u32, start as i32, (period - 1) as i32));
            self.zones.push((number as u32, 0, (start + length - 1 - period) as i32));
        }
    }

    /// A match of a filter seed of span `span` at position `x` on diagonal `number`.
    /// Returns the slack: by how many positions to the right the same seed on this diagonal can be shifted while
    /// staying inside the already checked stretch (0 — check anew).
    fn candidate(&mut self, x: i64, number: i64, span: i64) -> i64 {
        let (n, m) = (self.n, self.budget);
        let (lo, hi) = if self.lane.inverted {
            (if self.circular { (number - n) / 2 + 1 } else { 0.max(number - n + 1) }, (number + 1) / 2)
        } else if self.circular {
            let cap = n - number;
            (x + span - cap, x + cap)
        } else {
            (0, n - number)
        };
        if x < lo || x + span > hi { return 0; }
        let nu = number as usize;
        // The stretch around such a seed has already been checked: it lies entirely inside what was checked
        // earlier.
        if self.seen_from[nu] as i64 <= x && x + span <= self.seen_to[nu] as i64 { return self.seen_to[nu] as i64 - (x + span); }
        self.marks.clear();
        let mut open = false;
        // Leftwards: through `m` mismatches, up to the next one.
        let (mut p, mut bad, mut run) = (x, 0, i64::MIN);
        loop {
            if p <= lo { open = true; break; }
            if self.lane.same(number, p - 1) { p -= 1; continue; }
            if run == i64::MIN { run = p; }
            if bad == m { break; }
            bad += 1;
            self.marks.push(p - 1);
            p -= 1;
        }
        let from = p;
        if run == i64::MIN { run = p; }
        self.marks.reverse();
        // Inside the seed: between the blocks the bases were not compared.
        for q in x..x + span { if !self.lane.same(number, q) { self.marks.push(q); } }
        // Rightwards: the same.
        let (mut p, mut bad, mut stop) = (x + span, 0, i64::MAX);
        loop {
            if p >= hi { open = true; break; }
            if self.lane.same(number, p) { p += 1; continue; }
            if stop == i64::MAX { stop = p; }
            if bad == m { break; }
            bad += 1;
            self.marks.push(p);
            p += 1;
        }
        let to = p;
        if stop == i64::MAX { stop = p; }
        if self.ring() && open {
            // The stretch has run into the limit on copy length on a circle: the boundaries depend on which word
            // one looks from, so the diagonal is analysed in full.
            self.seen_from[nu] = i32::MIN;
            self.seen_to[nu] = i32::MAX;
            self.whole(number);
            return i64::MAX;
        }
        self.seen_from[nu] = run as i32;
        self.seen_to[nu] = stop as i32;
        // Is there a window in the stretch that would pass selection: an exact one not shorter than `exact`, one
        // with mismatches not shorter than `least`.
        let exact = if self.lane.inverted { self.least } else { self.least.min(number) };
        let count = self.marks.len();
        let edge = |i: usize| -> i64 { if i == 0 { from - 1 } else if i <= count { self.marks[i - 1] } else { to } };
        let mut passes = false;
        for i in 0..=count {
            if edge(i + 1) - edge(i) - 1 >= exact { passes = true; break; }
            let j = (i + m as usize + 1).min(count + 1);
            if edge(j) - edge(i) - 1 >= self.least { passes = true; break; }
        }
        if passes { self.note(number, from, to - self.k); }
        stop - (x + span)
    }

    /// A word of length `k` at position `a` on diagonal `number` — the rules of the previous enumeration,
    /// unchanged.
    fn seed(&self, a: i64, number: i64, d: &mut Diagonal, out: &mut Vec<PairHit>) {
        let (n, k) = (self.n, self.k);
        let (lo, hi, cap) = if self.lane.inverted {
            (if self.circular { (number - n) / 2 + 1 } else { 0.max(number - n + 1) }, (number + 1) / 2, i64::MAX)
        } else if self.circular {
            let cap = n - number;
            (a + k - cap, a + cap, cap)
        } else {
            (0, n - number, i64::MAX)
        };
        let (lo, hi) = (lo.max(d.reported), hi.min(d.ring_stop));
        if a < lo || a + k > hi || a < d.checked { return; }
        let exact = if self.lane.inverted { self.least } else { self.least.min(number) };
        let (best, run_end) = window(&self.lane, number, a, k, lo, hi, cap, self.budget, self.cost, self.least, exact);
        d.checked = run_end;
        let Some((bs, be, bm)) = best else { return };
        d.reported = be;
        let length = be - bs;
        let wrap = |x: i64| if self.circular { x.rem_euclid(n) } else { x };
        if self.lane.inverted {
            out.push(PairHit { inverted: true, first: wrap(bs), second: wrap(number - be + 1), length, mismatches: bm, shift: 0 });
        } else {
            if self.circular && d.ring_stop == i64::MAX { d.ring_stop = bs + n; }
            out.push(PairHit { inverted: false, first: wrap(bs), second: wrap(bs + number), length, mismatches: bm, shift: number });
        }
    }

    /// The second pass: the recorded segments of each diagonal, from left to right.
    fn replay(mut self) -> Vec<PairHit> {
        let mut zones = std::mem::take(&mut self.zones);
        zones.sort_unstable();
        let (n, k) = (self.n, self.k);
        let mut out = vec![];
        let mut i = 0;
        while i < zones.len() {
            let number = zones[i].0 as i64;
            // The admissible starts of a word on this diagonal.
            let (first, last) = if self.lane.inverted {
                (if self.circular { (number - n) / 2 + 1 } else { 0.max(number - n + 1) }, (number + 1) / 2 - k)
            } else if self.circular {
                (0, if n - number < k { -1 } else { self.period(number) - 1 })
            } else {
                (0, n - number - k)
            };
            let mut d = Diagonal { checked: i64::MIN, reported: i64::MIN, ring_stop: i64::MAX };
            let mut next = first;
            while i < zones.len() && zones[i].0 as i64 == number {
                let (from, to) = ((zones[i].1 as i64).max(next), (zones[i].2 as i64).min(last));
                i += 1;
                let mut a = from;
                if self.lane.inverted {
                    let mut q = from;
                    while a <= to {
                        if q < a { q = a; }
                        while q < a + k && self.lane.same(number, q) { q += 1; }
                        if q < a + k { a = q + 1; continue; }
                        self.seed(a, number, &mut d, &mut out);
                        a = (a + 1).max(d.checked);
                    }
                } else {
                    while a <= to {
                        match self.lane.next_run(number, a, to, k) {
                            Ok(at) => { self.seed(at, number, &mut d, &mut out); a = (at + 1).max(d.checked); }
                            Err(stop) => { a = stop; break; }
                        }
                    }
                }
                next = next.max(a);
            }
        }
        out
    }
}

/// An analysed group of occurrences of a key: the bounds in the list of entries (the occurrences on the forward
/// strand, then those on the reverse one), the smallest slack among its candidates, and how many groups in a row
/// after it were skipped entirely (`debt`: the slacks have decreased by that much). `wide` — the slacks are stored
/// per pair, in tables of width `reach` and `far`.
struct Past { start: usize, mid: usize, end: usize, slack: i64, debt: i64, wide: bool, plus: usize, minus: usize, reach: usize, far: usize }

/// From what group size the slack is stored per pair, and how many such cells are allowed (16 MB per table).
const WIDE_GROUP: usize = 8;
const WIDE_SLOTS: usize = 1 << 22;

/// For each occurrence of the group — the index of the same occurrence in the previous group (where its position
/// differed by `step` in the opposite direction), or `u32::MAX`. Both lists are ordered by position.
fn trail(old: &[u64], new: &[u64], step: i64, map: &mut Vec<u32>) {
    map.clear();
    let mut k = 0;
    for e in new {
        let was = (e & POSITION) as i64 - step;
        while k < old.len() && ((old[k] & POSITION) as i64) < was { k += 1; }
        map.push(if k < old.len() && (old[k] & POSITION) as i64 == was { k as u32 } else { u32::MAX });
    }
}

#[cfg(test)]
thread_local! {
    /// For the tests: enumerate the candidates of every group without making use of the shift of the previous
    /// one.
    static EVERY_GROUP: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
fn skipping() -> bool { !EVERY_GROUP.with(|flag| flag.get()) }
#[cfg(not(test))]
fn skipping() -> bool { true }

/// A group of occurrences of a key is the previous group shifted by one position: the occurrences on the forward
/// strand by +1, those on the reverse strand by −1 (that is how the neighbouring positions of one and the same
/// repeat run). The group's candidates are then the previous group's candidates on the same diagonals, shifted by
/// one position, and as long as each of them had slack (see `Tracer::candidate`), all of them lie inside already
/// checked stretches: there is no point in enumerating them. For the reverse strand it is additionally checked
/// that for every occurrence the enumeration of partners starts at the same place.
fn shifted(old_plus: &[u64], plus: &[u64], old_minus: &[u64], minus: &[u64], span: i64, mirror: bool) -> bool {
    if plus.len() != old_plus.len() { return false; }
    if !plus.iter().zip(old_plus).all(|(new, old)| new & POSITION == (old & POSITION) + 1) { return false; }
    if !mirror { return true; }
    if minus.len() != old_minus.len() { return false; }
    if !minus.iter().zip(old_minus).all(|(new, old)| (new & POSITION) + 1 == old & POSITION) { return false; }
    let mut from = 0;
    for e in old_plus {
        let a = (e & POSITION) as i64;
        while from < old_minus.len() && ((old_minus[from] & POSITION) as i64) < a + span { from += 1; }
        if from < old_minus.len() && ((old_minus[from] & POSITION) as i64) < a + span + 2 { return false; }
    }
    true
}

/// All pairs of matching stretches: the direct ones (including matches of the molecule with itself at a small
/// shift — tandem arrays) and, if they are enabled, the inverted ones. `forced` is the index of the seed set (for
/// the tests); without it the set is chosen by the estimate of the work.
fn hits(code: &[u8], circular: bool, s: &RepeatSettings, forced: Option<usize>) -> Vec<PairHit> {
    let n = code.len() as i64;
    let k = s.effective_seed();
    if n <= k { return vec![]; }
    let budget = s.max_mismatches.max(0);
    let least = s.min_length.max(1);
    let partners = s.max_seed_partners.max(1) as usize;
    let text: Vec<u8> = if circular { [code, code, code].concat() } else { code.to_vec() };
    let sets = seed_sets(least, budget, k);
    let chosen = match forced {
        Some(i) => i.min(sets.len() - 1),
        None => {
            let mut best = 0;
            for i in 1..sets.len() { if sets[i].cost(n as f64, s.inverted) < sets[best].cost(n as f64, s.inverted) { best = i; } }
            best
        }
    };
    let seeds = &sets[chosen];
    let mut direct = Tracer::new(&text, n, circular, false, k, s);
    let mut mirror = if s.inverted { Some(Tracer::new(&text, n, circular, true, k, s)) } else { None };
    for number in 1..seeds.floor.min(n) { direct.whole(number); }

    let block = seeds.block as usize;
    let forward = block_keys(code, block, circular);
    let backward = mirror.as_ref().map(|_| {
        let turned: Vec<u8> = code.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 }).collect();
        block_keys(&turned, block, circular)
    });
    let shift = 2 * seeds.block as u32;
    let bits = 2 * seeds.weight() as u32;
    let (mut entries, mut spare): (Vec<u64>, Vec<u64>) = (vec![], vec![]);
    let mut lead: Vec<u32> = vec![];
    let (mut pair_slack, mut old_pair_slack): (Vec<i32>, Vec<i32>) = (vec![], vec![]);
    let (mut turn_slack, mut old_turn_slack): (Vec<i32>, Vec<i32>) = (vec![], vec![]);
    let (mut starts, mut old_starts): (Vec<u32>, Vec<u32>) = (vec![], vec![]);
    let (mut plus_map, mut minus_map): (Vec<u32>, Vec<u32>) = (vec![], vec![]);
    for shape in &seeds.shapes {
        let span = shape[shape.len() - 1] + seeds.block;
        if span > n { continue; }
        let top = if circular { n } else { n - span + 1 };
        let key_at = |keys: &[u64], at: i64| -> Option<u64> {
            let mut key = 0u64;
            for &o in shape {
                let mut p = at + o;
                if p >= n { p -= n; }
                let b = keys[p as usize];
                if b == u64::MAX { return None; }
                key = (key << shift) | b;
            }
            Some(key)
        };
        entries.clear();
        for x in 0..top { if let Some(key) = key_at(&forward, x) { entries.push(key << 32 | x as u64); } }
        if let Some(backward) = &backward {
            // The same stretch on the reverse strand starts at position n − y − span.
            for y in 0..top {
                let mut at = n - y - span;
                if at < 0 { at += n; }
                if let Some(key) = key_at(backward, at) { entries.push(key << 32 | MINUS | y as u64); }
            }
        }
        sort_entries(&mut entries, &mut spare, bits);
        // Groups of identical keys are analysed in the order of their first position on the forward strand: that
        // way the neighbouring positions of one repeat come one after another, and the second of them often needs
        // no enumeration (see `shifted`).
        lead.clear();
        lead.resize(n as usize, 0);
        let mut i = 0;
        while i < entries.len() {
            let key = entries[i] >> 32;
            if entries[i] & MINUS == 0 { lead[(entries[i] & POSITION) as usize] = i as u32 + 1; }
            i += 1;
            while i < entries.len() && entries[i] >> 32 == key { i += 1; }
        }
        // The previous group (its first position is smaller by one).
        let mut before: Option<Past> = None;
        for x in 0..n as usize {
            if lead[x] == 0 { before = None; continue; }
            let start = lead[x] as usize - 1;
            let key = entries[start] >> 32;
            let mut end = start + 1;
            while end < entries.len() && entries[end] >> 32 == key { end += 1; }
            let group = &entries[start..end];
            let split = group.partition_point(|e| e & MINUS == 0);
            let (plus, minus) = group.split_at(split);
            let (g, h) = (plus.len(), minus.len());
            let (reach, far) = (partners.min(g), partners.min(h));
            if let Some(past) = before.as_mut() {
                if past.slack >= 1 && skipping() && shifted(&entries[past.start..past.mid], plus, &entries[past.mid..past.end], minus, span, mirror.is_some()) {
                    // The whole group is a shift of the previous one: the same slacks, smaller by one.
                    (past.start, past.mid, past.end) = (start, start + split, end);
                    past.slack -= 1;
                    past.debt += 1;
                    continue;
                }
            }
            // A large group differing from the previous one by a few occurrences: the slack is remembered per
            // pair, and a pair that already stood in the enumeration with slack is not checked anew.
            let wide = skipping() && g >= WIDE_GROUP && g * reach.max(far) <= WIDE_SLOTS;
            let old = before.as_ref().filter(|past| wide && past.wide);
            if let Some(past) = old {
                trail(&entries[past.start..past.mid], plus, 1, &mut plus_map);
                trail(&entries[past.mid..past.end], minus, -1, &mut minus_map);
            }
            if wide {
                pair_slack.clear();
                pair_slack.resize(g * reach, i32::MAX);
                turn_slack.clear();
                turn_slack.resize(g * far, i32::MAX);
                starts.clear();
                starts.resize(g, 0);
            }
            // The slack of a pair from the previous group: (occurrence index, partner index in order) → the slack
            // or None.
            let carried = |table: &[i32], width: usize, row: u32, column: i64, past: &Past| -> Option<i32> {
                if column < 0 || column >= width as i64 { return None; }
                let stored = table[row as usize * width + column as usize];
                if stored == i32::MAX { return Some(i32::MAX); }
                let left = stored as i64 - past.debt;
                if left >= 1 { Some((left - 1) as i32) } else { None }
            };
            let mut slack = i64::MAX;
            // Direct: the next occurrences, in order, of the same word (on a circle, wrapping around).
            if g > 1 {
                for at in 0..g {
                    let a = (plus[at] & POSITION) as i64;
                    for step in 1..=reach {
                        let mut other = at + step;
                        if other >= g { if !circular { break; } other -= g; }
                        if other == at { continue; }
                        if let Some(past) = old {
                            let (row, partner) = (plus_map[at], plus_map[other]);
                            if row != u32::MAX && partner != u32::MAX {
                                let mut column = partner as i64 - row as i64;
                                if column < 0 && circular { column += past.plus as i64; }
                                if let Some(left) = carried(&old_pair_slack, past.reach, row, column - 1, past) {
                                    pair_slack[at * reach + step - 1] = left;
                                    if left != i32::MAX { slack = slack.min(left as i64); }
                                    continue;
                                }
                            }
                        }
                        let mut number = (plus[other] & POSITION) as i64 - a;
                        if circular {
                            if number < 0 { number += n; }
                            if 2 * number > n { continue; }
                        }
                        if number < seeds.floor { continue; }
                        let left = direct.candidate(a, number, span);
                        slack = slack.min(left);
                        if wide { pair_slack[at * reach + step - 1] = left.min(i32::MAX as i64 - 1) as i32; }
                    }
                }
            }
            // Inverted: the occurrences on the reverse strand, starting with the first one past the end of the
            // word.
            if let Some(mirror) = mirror.as_mut() {
                let mut from = 0usize;
                for (at, &e) in plus.iter().enumerate() {
                    if h == 0 { break; }
                    let a = (e & POSITION) as i64;
                    while from < h && ((minus[from] & POSITION) as i64) < a + span { from += 1; }
                    if wide { starts[at] = from as u32; }
                    for step in 0..far {
                        let mut other = from + step;
                        if other >= h { if !circular { break; } other -= h; }
                        if let Some(past) = old {
                            let (row, partner) = (plus_map[at], minus_map[other]);
                            if row != u32::MAX && partner != u32::MAX {
                                let mut column = partner as i64 - old_starts[row as usize] as i64;
                                if column < 0 && circular { column += past.minus as i64; }
                                if let Some(left) = carried(&old_turn_slack, past.far, row, column, past) {
                                    turn_slack[at * far + step] = left;
                                    if left != i32::MAX { slack = slack.min(left as i64); }
                                    continue;
                                }
                            }
                        }
                        let y = (minus[other] & POSITION) as i64;
                        let number = if circular { (a + y + span - 1) % n + n } else { a + y + span - 1 };
                        let left = mirror.candidate(a, number, span);
                        slack = slack.min(left);
                        if wide { turn_slack[at * far + step] = left.min(i32::MAX as i64 - 1) as i32; }
                    }
                }
            }
            if wide {
                std::mem::swap(&mut pair_slack, &mut old_pair_slack);
                std::mem::swap(&mut turn_slack, &mut old_turn_slack);
                std::mem::swap(&mut starts, &mut old_starts);
            }
            before = Some(Past { start, mid: start + split, end, slack, debt: 0, wide, plus: g, minus: h, reach, far });
        }
    }
    let mut out = direct.replay();
    if let Some(mirror) = mirror { out.extend(mirror.replay()); }
    out
}

// MARK: - Segments with fast intersection lookup

/// Segments on the molecule. They are sorted into length classes (powers of two), and within a class by start, so
/// the ones intersecting a given segment are found without looking through all of them.
struct Spans { ring: i64, classes: Vec<BTreeSet<(i64, u32)>>, items: Vec<(i64, i64)> }

impl Spans {
    fn new(ring: i64) -> Self { Spans { ring, classes: vec![], items: vec![] } }

    fn add(&mut self, start: i64, length: i64) -> u32 {
        let start = if self.ring > 0 { start.rem_euclid(self.ring) } else { start };
        let class = (64 - (length.max(1) as u64).leading_zeros()) as usize;
        if self.classes.len() <= class { self.classes.resize_with(class + 1, BTreeSet::new); }
        let id = self.items.len() as u32;
        self.classes[class].insert((start, id));
        self.items.push((start, length));
        id
    }

    /// The indices of the segments intersecting `[start, start + length)`, with the size of the intersection.
    fn touching(&self, start: i64, length: i64, out: &mut Vec<(u32, i64)>) {
        out.clear();
        let start = if self.ring > 0 { start.rem_euclid(self.ring) } else { start };
        for (class, map) in self.classes.iter().enumerate() {
            if map.is_empty() { continue; }
            let reach = 1i64 << class;
            for turn in [-1i64, 0, 1] {
                if turn != 0 && self.ring == 0 { continue; }
                let from = start + turn * self.ring - reach + 1;
                for &(_, id) in map.range((from, 0)..(from + reach + length - 1, 0)) {
                    let (b, lb) = self.items[id as usize];
                    let common = overlap(start, length, b, lb, self.ring);
                    if common > 0 { out.push((id, common)); }
                }
            }
        }
        if self.ring > 0 { out.sort_unstable(); out.dedup(); }
    }
}

// MARK: - Assembling repeats from pairs

/// A copy of a repeat in the frame of its family: frame position `u` lies at molecule position `base + sign·u`.
/// `diff` — where in `Families::diffs` its differences from the family's first copy are recorded.
#[derive(Clone, Copy)]
struct Member { group: u32, base: i64, sign: i64, diff: (u32, u32), own: (i64, i64) }

/// A family of copies. `size` is the frame length (the length of the pair the family started from). All copies
/// occupy one and the same frame interval `[from, to)`, and are therefore equal in length and matched position by
/// position. `[lo, hi)` is everything the pairs assigned to the family occupied in the frame: the interval cannot
/// be narrowed in such a way that any of them is left with an unaccounted edge no shorter than `min_length`.
/// `worst` is the largest number of mismatches between two copies; after the interval is narrowed it is recomputed
/// (`stale`).
struct Group { size: i64, from: i64, to: i64, lo: i64, hi: i64, worst: i64, members: Vec<u32>, stale: bool }

/// How a pair lies on a family: its frame interval `[j0, j1)` and the part `[k0, k1)` already accounted for in
/// the family. `sign` is the strand of the copy through which the pair was matched; `first_side` — it is the
/// pair's first copy.
#[derive(Clone, Copy)]
struct Cover { j0: i64, j1: i64, k0: i64, k1: i64, sign: i64, first_side: bool }

type Queue = BinaryHeap<Reverse<([i64; 5], i64)>>;

/// The start of a copy on the molecule if it occupies the frame interval `[from, to)`.
fn place(base: i64, sign: i64, from: i64, to: i64) -> i64 { if sign > 0 { base + from } else { base - to + 1 } }

struct Families<'a> {
    text: &'a [u8],
    offset: i64,
    ring: i64,
    alike: f64,
    least: i64,
    budget: i64,
    members: Vec<Member>,
    groups: Vec<Group>,
    /// The segments of the copies as of the moment they were added. A family's interval only narrows, so a record
    /// may be wider than the current copy but never narrower: the true intersection is recomputed in `near`.
    places: Spans,
    /// The differences of the copies from the first copy of their own family: the frame position and the copy's
    /// base (in the direction of the frame), by increasing position. A copy differs from the first one in no more
    /// than `budget` positions, so the distance between two copies is computed from two short lists rather than by
    /// comparing all the bases.
    diffs: Vec<(i32, u8)>,
    /// The pairs that were not reported, being a shifted alignment of copies already found.
    skipped: Vec<PairHit>,
    scratch: Vec<(i32, u8)>,
    joined: Vec<(u32, u32, i64)>,
}

impl<'a> Families<'a> {
    fn wrap(&self, x: i64) -> i64 { if self.ring > 0 { x.rem_euclid(self.ring) } else { x } }

    fn same_place(&self, a: i64, b: i64) -> bool { if self.ring > 0 { (a - b).rem_euclid(self.ring) == 0 } else { a == b } }

    /// The copies intersecting the segment `[start, start + length)`, with the size of the intersection.
    fn near(&self, start: i64, length: i64, out: &mut Vec<(u32, i64)>) {
        self.places.touching(start, length, out);
        let start = self.wrap(start);
        out.retain_mut(|(id, common)| {
            let m = &self.members[*id as usize];
            let g = &self.groups[m.group as usize];
            *common = overlap(start, length, self.wrap(place(m.base, m.sign, g.from, g.to)), g.to - g.from, self.ring);
            *common > 0
        });
    }

    /// The start of the segment `[x, x + length)` on the turn of the circle where it intersects the copy
    /// `[ms, ms + ml)` the most.
    fn align(&self, ms: i64, ml: i64, x: i64, length: i64) -> i64 {
        if self.ring == 0 { return x; }
        let turn = (ms - x).div_euclid(self.ring);
        let mut best = (i64::MIN, x);
        for t in [turn - 1, turn, turn + 1] {
            let at = x + t * self.ring;
            let common = (at + length).min(ms + ml) - at.max(ms);
            if common > best.0 { best = (common, at); }
        }
        best.1
    }

    /// The frame interval onto which copy `m` maps the molecule segment `[at, at + length)`.
    fn image(&self, m: &Member, at: i64, length: i64) -> (i64, i64) {
        if m.sign > 0 { (at - m.base, at - m.base + length) } else { (m.base - at - length + 1, m.base - at + 1) }
    }

    /// The position in the frame of the pair's second copy (it starts at `other`), if the first one (at `at`) has
    /// been mapped by copy `m`.
    fn partner(&self, m: &Member, at: i64, other: i64, h: &PairHit) -> (i64, i64) {
        if h.inverted { (other + h.length - 1 + at - m.base, -m.sign) } else { (other + m.base - at, m.sign) }
    }

    /// The copy's base at frame position `u`, in the direction of the frame (4 — ambiguous).
    fn letter(&self, base: i64, sign: i64, u: i64) -> u8 {
        let c = self.text[(self.offset + self.wrap(base) + sign * u) as usize];
        if sign > 0 || c > 3 { c } else { 3 - c }
    }

    /// The differences of a copy from the family's first copy `first` over the frame interval `[from, to)` go
    /// into `out`. An ambiguous base matches nothing. Returns false if there are more than `budget` differences.
    fn differences(&self, first: &Member, base: i64, sign: i64, from: i64, to: i64, out: &mut Vec<(i32, u8)>) -> bool {
        out.clear();
        for u in from..to {
            let (x, y) = (self.letter(first.base, first.sign, u), self.letter(base, sign, u));
            if x > 3 || x != y {
                if out.len() as i64 == self.budget { return false; }
                out.push((u as i32, y));
            }
        }
        true
    }

    /// The number of mismatches between two copies over the frame interval `[from, to)`, from their lists of
    /// differences from the first copy: outside the lists both agree with the first copy, and hence with each
    /// other.
    fn distance(a: &[(i32, u8)], b: &[(i32, u8)], from: i64, to: i64) -> i64 {
        let inside = |e: &(i32, u8)| (e.0 as i64) >= from && (e.0 as i64) < to;
        let (mut i, mut j, mut bad) = (0, 0, 0);
        while i < a.len() || j < b.len() {
            if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
                if inside(&a[i]) { bad += 1; }
                i += 1;
            } else if i == a.len() || b[j].0 < a[i].0 {
                if inside(&b[j]) { bad += 1; }
                j += 1;
            } else {
                if inside(&a[i]) && (a[i].1 > 3 || a[i].1 != b[j].1) { bad += 1; }
                i += 1;
                j += 1;
            }
        }
        bad
    }

    fn listed(&self, m: &Member) -> &[(i32, u8)] { &self.diffs[m.diff.0 as usize..(m.diff.0 + m.diff.1) as usize] }

    /// By how much two copies of one family run into each other given the frame interval `[from, to)`, and the
    /// offset of the start of the first one relative to the start of the second.
    fn clash(&self, a: (i64, i64), b: (i64, i64), from: i64, to: i64) -> (i64, i64) {
        let mut ahead = place(a.0, a.1, from, to) - place(b.0, b.1, from, to);
        if self.ring > 0 {
            ahead = ahead.rem_euclid(self.ring);
            if 2 * ahead > self.ring { ahead -= self.ring; }
        }
        (to - from - ahead.abs(), ahead)
    }

    /// A new family from a pair.
    fn found(&mut self, h: &PairHit) {
        let group = self.groups.len() as u32;
        let own = (0, h.length);
        let first = Member { group, base: h.first, sign: 1, diff: (0, 0), own };
        let mut second = if h.inverted { Member { group, base: h.second + h.length - 1, sign: -1, diff: (0, 0), own } } else { Member { group, base: h.second, sign: 1, diff: (0, 0), own } };
        // The pair was found with a number of mismatches within the budget, so the list always fits.
        let mut list = std::mem::take(&mut self.scratch);
        let fits = self.differences(&first, second.base, second.sign, 0, h.length, &mut list);
        debug_assert!(fits && list.len() as i64 == h.mismatches);
        second.diff = (self.diffs.len() as u32, list.len() as u32);
        self.diffs.extend_from_slice(&list);
        self.scratch = list;
        let mut ids = vec![];
        for m in [first, second] {
            ids.push(self.members.len() as u32);
            self.places.add(place(m.base, m.sign, 0, h.length), h.length);
            self.members.push(m);
        }
        self.groups.push(Group { size: h.length, from: 0, to: h.length, lo: 0, hi: h.length, worst: h.mismatches, members: ids, stale: false });
    }

    /// Attaches the pair's second copy to the family of copy `via`. `first_side` — it was the pair's first copy
    /// that matched copy `via`. Returns the part of the pair accounted for in the family, or `None` if the copy
    /// cannot be added.
    fn attach(&mut self, via: u32, first_side: bool, h: &PairHit) -> Option<Cover> {
        let x = self.members[via as usize];
        let index = x.group as usize;
        let (size, was, lo, hi) = { let g = &self.groups[index]; (g.size, (g.from, g.to), g.lo, g.hi) };
        let length = h.length;
        let (near, far) = if first_side { (h.first, h.second) } else { (h.second, h.first) };
        let at = self.align(place(x.base, x.sign, was.0, was.1), was.1 - was.0, near, length);
        let (j0, j1) = self.image(&x, at, length);
        let (base, sign) = self.partner(&x, at, far, h);
        let (mut from, mut to) = (was.0.max(j0), was.1.min(j1));
        // Copies of one repeat do not overlap: the shared interval is narrowed from the edge where the copies run
        // into each other.
        for &id in &self.groups[index].members {
            let w = self.members[id as usize];
            if w.sign == sign && self.same_place(w.base, base) { return None; }
            if to <= from { return None; }
            let (common, ahead) = self.clash((base, sign), (w.base, w.sign), from, to);
            if common <= 0 { continue; }
            if w.sign == sign {
                // The shift between copies of one strand does not depend on the interval: exactly the overlap is
                // cut off.
                if hi - (to - common) < self.least { to -= common; } else { from += common; }
            } else {
                // When the interval is narrowed, copies of different strands move apart from the common edge
                // twice as fast.
                if ahead == 0 { return None; }
                let cut = (common + 1) / 2;
                let plus_first = if sign > 0 { ahead < 0 } else { ahead > 0 };
                if plus_first { to -= cut; } else { from += cut; }
            }
        }
        // An edge may be cut off only while every pair already assigned to the family is left with less than the
        // length threshold unaccounted for: such a remainder would not be a repeat by itself.
        if (from != was.0 && from - lo >= self.least) || (to != was.1 && hi - to >= self.least) { return None; }
        let span = to - from;
        if span < self.least || (span as f64) < self.alike * size as f64 { return None; }
        // The new copy must match every copy of the family and must not run into any of them.
        let first = self.members[self.groups[index].members[0] as usize];
        let mut list = std::mem::take(&mut self.scratch);
        let mut fits = self.differences(&first, base, sign, from, to, &mut list);
        let mut worst = 0;
        if fits {
            for &id in &self.groups[index].members {
                let w = self.members[id as usize];
                if self.clash((base, sign), (w.base, w.sign), from, to).0 > 0 { fits = false; break; }
                let bad = Self::distance(&list, self.listed(&w), from, to);
                if bad > self.budget { fits = false; break; }
                worst = worst.max(bad);
            }
        }
        if !fits { self.scratch = list; return None; }
        let id = self.members.len() as u32;
        self.places.add(place(base, sign, from, to), span);
        // The pair matches over the whole frame interval `[j0, j1)`, even if the family's shared interval is
        // narrower: that is precisely the own extent of both of its copies (decision B2).
        self.members.push(Member { group: x.group, base, sign, diff: (self.diffs.len() as u32, list.len() as u32), own: (j0, j1) });
        if j1 - j0 > { let m = &self.members[via as usize]; m.own.1 - m.own.0 } { self.members[via as usize].own = (j0, j1); }
        self.diffs.extend_from_slice(&list);
        self.scratch = list;
        let group = &mut self.groups[index];
        group.members.push(id);
        group.worst = group.worst.max(worst);
        if (from, to) != was { group.stale = true; }
        group.from = from;
        group.to = to;
        group.lo = lo.min(j0);
        group.hi = hi.max(j1);
        Some(Cover { j0, j1, k0: from, k1: to, sign: x.sign, first_side })
    }

    /// The parts of a pair that did not join the family: if they are not shorter than the threshold, they are
    /// returned to the queue as separate pairs.
    fn rest(&self, h: &PairHit, c: &Cover, queue: &mut Queue) {
        for (ua, ub) in [(c.j0, c.k0), (c.k1, c.j1)] {
            if ub - ua < self.least { continue; }
            // Offsets along the copy of the pair through which the matching was done.
            let (i0, i1) = if c.sign > 0 { (ua - c.j0, ub - c.j0) } else { (c.j1 - ub, c.j1 - ua) };
            let mut length = i1 - i0;
            let (mut first, mut second) = match (c.first_side, h.inverted) {
                (_, false) => (h.first + i0, h.second + i0),
                (true, true) => (h.first + i0, h.second + h.length - i1),
                (false, true) => (h.first + h.length - i1, h.second + i0),
            };
            let pairs = |first: i64, second: i64, length: i64, t: i64| -> bool {
                let x = self.text[(self.offset + first + t) as usize];
                if h.inverted { x + self.text[(self.offset + second + length - 1 - t) as usize] == 3 }
                else { x < 4 && x == self.text[(self.offset + second + t) as usize] }
            };
            // The edges fall on matching bases.
            while length > 0 && !pairs(first, second, length, 0) {
                first += 1;
                if !h.inverted { second += 1; }
                length -= 1;
            }
            while length > 0 && !pairs(first, second, length, length - 1) {
                if h.inverted { second += 1; }
                length -= 1;
            }
            if length < self.least { continue; }
            let bad = (0..length).filter(|&t| !pairs(first, second, length, t)).count() as i64;
            let piece = PairHit { inverted: h.inverted, first: self.wrap(first), second: self.wrap(second), length, mismatches: bad, shift: h.shift };
            queue.push(Reverse((piece.rank(), piece.shift)));
        }
    }

    /// The pair is already accounted for in the family: the family remembers its edges, and the remainders are
    /// returned to the queue.
    fn credit(&mut self, group: u32, ids: (u32, u32), h: &PairHit, c: &Cover, queue: &mut Queue) {
        let g = &mut self.groups[group as usize];
        g.lo = g.lo.min(c.j0);
        g.hi = g.hi.max(c.j1);
        // The pair confirms that both of its copies match over the whole of `[j0, j1)`. It becomes the own extent
        // if the match is longer than the one already recorded and covers the family's shared interval: from here
        // on the interval only narrows, so the covering will hold in the output too.
        let (from, to) = (g.from, g.to);
        if c.j0 <= from && to <= c.j1 {
            for id in [ids.0, ids.1] {
                let m = &mut self.members[id as usize];
                if c.j1 - c.j0 > m.own.1 - m.own.0 { m.own = (c.j0, c.j1); }
            }
        }
        self.rest(h, c, queue);
    }

    /// The next pair (the pairs come from the longest to the shortest).
    fn take(&mut self, h: PairHit, queue: &mut Queue, tx: &mut Vec<(u32, i64)>, ty: &mut Vec<(u32, i64)>) {
        let length = h.length;
        self.near(h.first, length, tx);
        self.near(h.second, length, ty);
        let alike = self.alike;
        let whole = |common: i64, own: i64| common as f64 >= alike * length.max(own) as f64;
        let most = |common: i64| common as f64 >= alike * length as f64;
        let part = |common: i64| 3 * common > length;
        let mut covered: Option<(u32, (u32, u32), Cover)> = None;
        let mut shifted = false;
        // The copies at the pair's second end are grouped by family, so that for each copy at the first end the
        // copies of the same family are found at once.
        let mut joined = std::mem::take(&mut self.joined);
        joined.clear();
        joined.extend(ty.iter().map(|&(id, common)| (self.members[id as usize].group, id, common)));
        joined.sort_unstable();
        let mut done = false;
        'first: for &(ix, ox) in tx.iter() {
            let x = self.members[ix as usize];
            let (from, to) = { let g = &self.groups[x.group as usize]; (g.from, g.to) };
            let own = to - from;
            let at = self.align(place(x.base, x.sign, from, to), own, h.first, length);
            let (j0, j1) = self.image(&x, at, length);
            let (base, sign) = self.partner(&x, at, h.second, &h);
            let begin = joined.partition_point(|e| e.0 < x.group);
            for &(group, iz, oz) in &joined[begin..] {
                if group != x.group { break; }
                if ix == iz { continue; }
                let z = self.members[iz as usize];
                if sign == z.sign && self.same_place(base, z.base) {
                    // The pair repeats the family's alignment.
                    let (k0, k1) = (j0.max(from), j1.min(to));
                    if k1 <= k0 { continue; }
                    let cover = Cover { j0, j1, k0, k1, sign: x.sign, first_side: true };
                    if whole(ox, own) && whole(oz, own) { self.credit(x.group, (ix, iz), &h, &cover, queue); done = true; break 'first; }
                    if covered.is_none() && most(ox) && most(oz) { covered = Some((x.group, (ix, iz), cover)); }
                } else if sign == z.sign {
                    // The same two copies in the same mutual direction, but shifted.
                    let other = self.align(place(z.base, z.sign, from, to), own, h.second, length);
                    let (z0, z1) = self.image(&z, other, length);
                    let crossing = j0.max(z0) < j1.min(z1);
                    if crossing && ((most(ox) && part(oz)) || (most(oz) && part(ox))) { shifted = true; }
                }
            }
        }
        self.joined = joined;
        if done { return; }
        let span = |id: u32| { let g = &self.groups[self.members[id as usize].group as usize]; g.to - g.from };
        let mut ways: Vec<(i64, u32, bool)> = vec![];
        for &(i, common) in tx.iter() { if whole(common, span(i)) { ways.push((-common, i, true)); } }
        for &(i, common) in ty.iter() { if whole(common, span(i)) { ways.push((-common, i, false)); } }
        ways.sort_unstable();
        for (_, via, first_side) in ways {
            if let Some(cover) = self.attach(via, first_side, &h) { self.rest(&h, &cover, queue); return; }
        }
        if let Some((group, ids, cover)) = covered { self.credit(group, ids, &h, &cover, queue); return; }
        if shifted { self.skipped.push(h); return; }
        self.found(&h);
    }

    /// The largest distance between copies where the family's interval was narrowed after it had been computed.
    fn settle(&mut self) {
        for index in 0..self.groups.len() {
            if !self.groups[index].stale { continue; }
            let (from, to) = (self.groups[index].from, self.groups[index].to);
            let ids = &self.groups[index].members;
            let mut worst = 0;
            for (i, &a) in ids.iter().enumerate() {
                let a = self.members[a as usize];
                for &b in &ids[i + 1..] {
                    let b = self.members[b as usize];
                    worst = worst.max(Self::distance(self.listed(&a), self.listed(&b), from, to));
                }
            }
            self.groups[index].worst = worst;
            self.groups[index].stale = false;
        }
    }
}

/// Repeats from the pairs found: tandem arrays, then families of copies of direct and inverted repeats.
/// `skipped` collects the pairs that were not reported, being a shifted alignment of copies already found.
fn assemble(code: &[u8], circular: bool, s: &RepeatSettings, found: Vec<PairHit>, skipped: &mut Vec<PairHit>) -> Vec<SeqRepeat> {
    let n = code.len() as i64;
    let ring = if circular { n } else { 0 };
    let (mut arrays, mut pairs): (Vec<PairHit>, Vec<PairHit>) = found.into_iter().partition(|h| !h.inverted && h.length >= h.shift);
    arrays.sort_by(|a, b| [a.shift, -a.length, a.first].cmp(&[b.shift, -b.length, b.first]));
    let mut near: Vec<(u32, i64)> = vec![];
    // An array is reported once: matches of the same region at multiple shifts are discarded.
    let mut tracts: Vec<PairHit> = vec![];
    let mut known = Spans::new(ring);
    for hit in arrays {
        let span = hit.length + hit.shift;
        known.touching(hit.first, span, &mut near);
        if near.iter().any(|&(_, common)| 2 * common > span) { continue; }
        known.add(hit.first, span);
        tracts.push(hit);
    }
    let shortest = s.min_tandem_length.max(1);
    let tandems: Vec<PairHit> = tracts.into_iter().filter(|t| t.length + t.shift >= shortest).collect();
    let mut arrayed = Spans::new(ring);
    for t in &tandems { arrayed.add(t.first, t.length + t.shift); }
    // A pair both of whose copies lie inside tandem arrays is not a separate repeat: its position is already
    // explained by the array. But if a piece no shorter than `minLength` is left outside the array, the repeat
    // exists in its own right (the copies are longer than the array) and is reported: the former rule "most of the
    // copy is inside the array" lost such repeats — a block of "array + unique tail" occurring twice was not found
    // at all. When tandems are not requested (`tandem = false`), arrays explain nothing and pairs are not removed.
    let least = s.min_length.max(1);
    let mut in_array = |start: i64, length: i64| -> bool {
        arrayed.touching(start, length, &mut near);
        near.iter().any(|&(_, common)| length - common < least)
    };
    if s.tandem { pairs.retain(|p| !(in_array(p.first, p.length) && in_array(p.second, p.length))); }

    let text: Vec<u8> = if circular { [code, code, code].concat() } else { code.to_vec() };
    let mut families = Families {
        text: &text, offset: ring, ring,
        alike: 1f64.min(0.5f64.max(s.copy_overlap)),
        least: s.min_length.max(1),
        budget: s.max_mismatches.max(0),
        members: vec![], groups: vec![], places: Spans::new(ring), diffs: vec![], skipped: vec![], scratch: vec![], joined: vec![],
    };
    let mut queue: Queue = pairs.iter().map(|p| Reverse((p.rank(), p.shift))).collect();
    let (mut tx, mut ty) = (vec![], vec![]);
    while let Some(Reverse((rank, shift))) = queue.pop() {
        let hit = PairHit { inverted: rank[4] != 0, first: rank[2], second: rank[3], length: -rank[0], mismatches: rank[1], shift };
        families.take(hit, &mut queue, &mut tx, &mut ty);
    }
    families.settle();
    skipped.append(&mut families.skipped);

    let mut out = vec![];
    for group in &families.groups {
        let length = group.to - group.from;
        let mut kept: Vec<(u32, RepeatCopy)> = group.members.iter().map(|&id| {
            let m = &families.members[id as usize];
            (id, RepeatCopy { start: families.wrap(place(m.base, m.sign, group.from, group.to)), length, strand: m.sign,
                              extent_start: families.wrap(place(m.base, m.sign, m.own.0, m.own.1)), extent_length: m.own.1 - m.own.0 })
        }).collect();
        kept.sort_by_key(|&(_, c)| c.start);
        // Copies of a family that lie inside tandem arrays stay in it (decision B3, option "b"). A pair of two
        // such copies is not sought as a separate repeat — `pairs.retain` above removes it — but after the family's
        // shared interval is narrowed a shortened copy may end up inside an array. It must not be removed: it is
        // exactly the pairs of "copy inside an array — copy outside" that explain 7 of the 31 cases of the
        // acceptance set, review, §3.11 (0196–0200, 0212, 0217), and their position is not explained by arrays.
        // Measured: removing such copies (option "a") leaves 24 of the 31 cases, and removing all but one per
        // family leaves 30.
        if kept.len() < 2 { continue; }
        let worst = group.worst;
        let mut copies: Vec<RepeatCopy> = kept.iter().map(|&(_, c)| c).collect();
        if copies[0].strand < 0 { for c in copies.iter_mut() { c.strand = -c.strand; } }
        let kind = if copies.iter().any(|c| c.strand < 0) { RepeatKind::Inverted } else { RepeatKind::Direct };
        if kind == RepeatKind::Direct && !s.direct { continue; }
        if kind == RepeatKind::Inverted && !s.inverted { continue; }
        out.push(SeqRepeat { kind, copies, length, mismatches: worst, array_length: 0 });
    }
    if s.tandem {
        for hit in &tandems {
            let span = hit.length + hit.shift;
            let units = (0..(span / hit.shift)).map(|u| RepeatCopy::at((hit.first + u * hit.shift) % n, hit.shift, 1)).collect();
            out.push(SeqRepeat { kind: RepeatKind::Tandem, copies: units, length: hit.shift, mismatches: hit.mismatches, array_length: span });
        }
    }
    let order = |r: &SeqRepeat| -> [i64; 4] {
        let kind = match r.kind { RepeatKind::Direct => 0, RepeatKind::Inverted => 1, RepeatKind::Tandem => 2 };
        [r.start(), -(if r.kind == RepeatKind::Tandem { r.array_length } else { r.length }), r.copies.len() as i64, kind]
    };
    out.sort_by(|a, b| order(a).cmp(&order(b)));
    out
}

#[allow(clippy::too_many_arguments)]
fn window(lane: &Lane, number: i64, seed: i64, k: i64, lo: i64, hi: i64, cap: i64, budget: i64, cost: i64, least: i64, exact: i64) -> (Option<(i64, i64, i64)>, i64) {
    let (mut a, mut b) = (seed, seed + k);
    while a > lo && lane.same(number, a - 1) { a -= 1; }
    while b < hi && b - a < cap && lane.same(number, b) { b += 1; }
    let mut starts = vec![a];
    let mut ends = vec![b];
    let mut p = a;
    while starts.len() as i64 <= budget && p > lo {
        p -= 1;
        while p > lo && lane.same(number, p - 1) { p -= 1; }
        starts.push(p);
    }
    p = b;
    while ends.len() as i64 <= budget && p < hi {
        p += 1;
        while p < hi && lane.same(number, p) { p += 1; }
        ends.push(p);
    }
    let mut best = None;
    let (mut best_score, mut best_bad) = (i64::MIN, i64::MAX);
    for l in 0..starts.len() {
        if l > 0 && starts[l] == starts[l - 1] - 1 { continue; }
        for r in 0..ends.len() {
            let bad = (l + r) as i64;
            if bad > budget { break; }
            if r > 0 && ends[r] == ends[r - 1] + 1 { continue; }
            let length = ends[r] - starts[l];
            if length > cap || length < if bad == 0 { exact } else { least } { continue; }
            let score = length - bad * cost;
            if score > best_score || (score == best_score && bad < best_bad) { best_score = score; best_bad = bad; best = Some((starts[l], ends[r], bad)); }
        }
    }
    (best, b)
}

/// A dot plot of the molecule against itself or against another molecule, reduced to a grid.
pub fn dot_plot(x: &SeqRecord, other: Option<&SeqRecord>, width: i64, height: i64, word: i64, both_strands: bool) -> DotPlot {
    let y = other.unwrap_or(x);
    let k = 4.max(word.min(LONGEST_SEED));
    let (nx, ny) = (x.length(), y.length());
    let w = 0.max(width.min(nx).min(LARGEST_PLOT_SIDE));
    let h = 0.max(height.min(ny).min(LARGEST_PLOT_SIDE));
    let mut forward = vec![0u16; (w * h) as usize];
    let mut reverse = vec![0u16; (w * h) as usize];
    if w > 0 && h > 0 && nx >= k && ny >= k {
        let xw = word_index(&encode(&x.bases), k, x.circular);
        let yw_own;
        let yw = if other.is_none() { &xw } else { yw_own = word_index(&encode(&y.bases), k, y.circular); &yw_own };
        for (key, positions) in &xw.index {
            let columns = cells(positions, 0, nx, w);
            if let Some(same) = yw.index.get(key) { add(&columns, &cells(same, 0, ny, h), &mut forward, w); }
            if both_strands { if let Some(opp) = yw.index.get(&reverse_complement_key(*key, k)) { add(&columns, &cells(opp, k - 1, ny, h), &mut reverse, w); } }
        }
    }
    DotPlot { width: w, height: h, x_length: nx, y_length: ny, word: k, forward, reverse }
}

fn cells(positions: &[i32], shift: i64, length: i64, size: i64) -> Vec<(i64, i64)> {
    let mut out: Vec<(i64, i64)> = vec![];
    for &p in positions {
        let mut at = p as i64 + shift;
        if at >= length { at -= length; }
        let cell = at * size / length;
        match out.last_mut() { Some(last) if last.0 == cell => last.1 += 1, _ => out.push((cell, 1)) }
    }
    out
}

fn add(columns: &[(i64, i64)], rows: &[(i64, i64)], grid: &mut [u16], width: i64) {
    for r in rows { for c in columns {
        let at = (r.0 * width + c.0) as usize;
        let sum = grid[at] as i64 + r.1 * c.1;
        grid[at] = if sum > u16::MAX as i64 { u16::MAX } else { sum as u16 };
    } }
}

#[cfg(test)]
mod legacy;
#[cfg(test)]
mod tests;
