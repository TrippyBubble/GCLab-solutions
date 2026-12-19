//! Open reading frames: from a start codon to a stop codon on both strands.

use crate::genetic_code::GeneticCode;
use crate::model::{dna, SeqRecord};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Orf {
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    pub frame: i64,
    pub length: i64,
    /// Whether a stop codon closes the frame. `false` only when `must_terminate` is off and the frame runs off the
    /// end of a linear record (or round a circle without a stop): then `length` counts the bases that are there and
    /// no stop codon is included, so the real protein is longer than the record shows. EMBOSS getorf reports such a
    /// frame without saying that it is cut off; here the caller can tell the two apart.
    #[serde(default = "yes")]
    pub terminated: bool,
}

fn yes() -> bool { true }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct OrfSettings {
    pub min_length: i64,
    pub code: i64,
    pub allow_alternative_starts: bool,
    pub allow_nested: bool,
    pub include_stop: bool,
    pub must_terminate: bool,
}

impl Default for OrfSettings {
    fn default() -> Self { OrfSettings { min_length: 300, code: 1, allow_alternative_starts: false, allow_nested: false, include_stop: true, must_terminate: true } }
}

/// Codon classes: 1 — stop, 2 — start, 0 — anything else.
struct Codons { table: [u8; 64], code: &'static GeneticCode, alternative: bool }

/// Base → 0…3 (A, C, G, T), 4 — everything else. Through a table rather than branching: on a random sequence branches
/// on the base are predicted badly.
const BASE_INDEX: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0; t[b'a' as usize] = 0; t[b'C' as usize] = 1; t[b'c' as usize] = 1;
    t[b'G' as usize] = 2; t[b'g' as usize] = 2; t[b'T' as usize] = 3; t[b't' as usize] = 3;
    t
};
#[inline(always)]
fn base_index(b: u8) -> u8 { BASE_INDEX[b as usize] }

impl Codons {
    fn new(code: &'static GeneticCode, cfg: &OrfSettings) -> Self {
        let l = b"ACGT";
        let mut t = [0u8; 64];
        for a in 0..4 { for b in 0..4 { for c in 0..4 { t[a << 4 | b << 2 | c] = Self::slow(code, cfg.allow_alternative_starts, l[a], l[b], l[c]); } } }
        Codons { table: t, code, alternative: cfg.allow_alternative_starts }
    }
    fn slow(code: &GeneticCode, alternative: bool, c0: u8, c1: u8, c2: u8) -> u8 {
        if code.is_stop(c0, c1, c2) { return 1; }
        let (start, alt) = code.start_kind(c0, c1, c2);
        if start && (!alt || alternative) { 2 } else { 0 }
    }
    #[inline]
    fn kind(&self, c0: u8, c1: u8, c2: u8) -> u8 {
        let (a, b, c) = (base_index(c0), base_index(c1), base_index(c2));
        if a | b | c < 4 { return self.table[(a as usize) << 4 | (b as usize) << 2 | c as usize]; }
        Self::slow(self.code, self.alternative, c0, c1, c2)
    }
}

pub fn find(r: &SeqRecord, cfg: &OrfSettings) -> Vec<Orf> {
    let n = r.length();
    if n < 3 { return vec![]; }
    let codons = Codons::new(GeneticCode::with(cfg.code), cfg);
    let mut out = vec![];
    for strand in [1i64, -1] {
        let rc;
        let s: &[u8] = if strand > 0 { &r.bases } else { rc = dna::reverse_complement(&r.bases); &rc };
        let hits = if r.circular { circular(s, &codons, cfg) } else { linear(s, &codons, cfg) };
        for (start, length, terminated) in hits {
            let mut lo = if strand > 0 { start } else { n - start - length };
            if r.circular { lo = lo.rem_euclid(n); }
            let hi = if lo + length > n { lo + length - n } else { lo + length };
            out.push(Orf { start: lo, end: hi, strand, frame: strand * (start % 3 + 1), length, terminated });
        }
    }
    out.sort_by(|a, b| (b.length, a.start, b.strand).cmp(&(a.length, b.start, a.strand)));
    out
}

fn linear(s: &[u8], codons: &Codons, cfg: &OrfSettings) -> Vec<(i64, i64, bool)> {
    let n = s.len();
    let tail = if cfg.include_stop { 3 } else { 0 };
    let mut found = vec![];
    let mut open: Vec<i64> = vec![];
    for phase in 0..3 {
        open.clear();
        let mut p = phase;
        while p + 3 <= n {
            let k = codons.kind(s[p], s[p + 1], s[p + 2]);
            let pi = p as i64;
            if k == 1 {
                for &st in &open { if pi + tail - st >= cfg.min_length { found.push((st, pi + tail - st, true)); } }
                open.clear();
            } else if k == 2 && (open.is_empty() || cfg.allow_nested) {
                open.push(pi);
            }
            p += 3;
        }
        if !cfg.must_terminate {
            for &st in &open { let l = (n as i64 - st) / 3 * 3; if l >= cfg.min_length { found.push((st, l, false)); } }
        }
    }
    found
}

fn circular(s: &[u8], codons: &Codons, cfg: &OrfSettings) -> Vec<(i64, i64, bool)> {
    let n = s.len();
    let tail = if cfg.include_stop { 3 } else { 0 };
    let mut ring = s.to_vec();
    ring.extend_from_slice(&s[..2.min(n)]);
    let chains: Vec<(usize, usize)> = if n % 3 == 0 { vec![(0, n / 3), (1, n / 3), (2, n / 3)] } else { vec![(0, n)] };
    let mut found = vec![];
    let mut open: Vec<(i64, i64)> = vec![];
    let ni = n as i64;
    for (first, count) in chains {
        let mut stop: i64 = -1;
        let mut p = first;
        for k in 0..count {
            if codons.kind(ring[p], ring[p + 1], ring[p + 2]) == 1 { stop = k as i64; break; }
            p += 3; if p >= n { p -= n; }
        }
        if stop < 0 {
            if !cfg.must_terminate && ni / 3 * 3 >= cfg.min_length {
                p = first;
                for _ in 0..count {
                    if codons.kind(ring[p], ring[p + 1], ring[p + 2]) == 2 { found.push((p as i64, ni / 3 * 3, false)); break; }
                    p += 3; if p >= n { p -= n; }
                }
            }
            continue;
        }
        open.clear();
        for k in 1..=count as i64 {
            p += 3; if p >= n { p -= n; }
            let kind = codons.kind(ring[p], ring[p + 1], ring[p + 2]);
            if kind == 1 {
                for &(sk, sp) in &open {
                    let len = (k - sk) * 3 + tail;
                    // A frame longer than one turn around the circle is not reported. Without nested frames the outer start is the
                    // only candidate: if the frame from it is longer than a turn, the nested start is not reported either (analysis, item 4.9).
                    if (k - sk) * 3 + 3 > ni { if cfg.allow_nested { continue; } else { break; } }
                    if len >= cfg.min_length { found.push((sp, len, true)); }
                    if !cfg.allow_nested { break; }
                }
                open.clear();
            } else if kind == 2 {
                open.push((k, p as i64));
            }
        }
    }
    found
}
