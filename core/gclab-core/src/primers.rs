//! Primers: property summary, annealing on the template, PCR products, automatic selection of a pair.

use crate::enzymes::matches;
use crate::fold::{self, Dimer, Hairpin};
use crate::model::{dna, SeqRecord};
use crate::num::format as nf;
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

pub const DIMER_LIMIT: f64 = -9.0;
pub const END_DIMER_LIMIT: f64 = -5.0;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PrimerReport {
    pub sequence: String,
    pub length: i64,
    pub gc: f64,
    pub tm: Option<f64>,
    pub tm_range: Option<(f64, f64)>,
    pub tm_full: Option<f64>,
    pub mismatch_shift: Option<f64>,
    pub self_dimer: Option<Dimer>,
    pub self_dimer_end: Option<Dimer>,
    pub end_stability: Option<f64>,
    pub mw: f64,
    #[serde(rename = "polyX")] pub poly_x: i64,
    pub gc_clamp: i64,
    pub hairpin: Option<Hairpin>,
}

impl PrimerReport {
    /// Warnings.
    pub fn warnings(&self) -> Vec<String> {
        let mut w = vec![];
        if let Some(tm) = self.tm { if tm < 52.0 || tm > 65.0 { w.push(format!("Tm {} °C outside 52–65 °C", nf(tm, 1))); } }
        if let Some(shift) = self.mismatch_shift { w.push(format!("mismatches with the template lower the Tm by {} °C — choose the annealing in the first cycles by this Tm", nf(-shift, 1))); }
        if let Some(h) = &self.hairpin {
            if h.dg37 < if h.blocks_3end { -2.0 } else { -3.0 } {
                w.push(format!("hairpin: stem {} bp, loop {} nt, ΔG {} kcal/mol, Tm {} °C{}", h.stem, h.loop_, nf(h.dg37, 1), nf(h.tm, 0),
                    if h.blocks_3end { " — blocked: 3'-end" } else { "" }));
            }
        }
        if self.tm_range.is_some() { w.push("contains N: Tm is the mean over base variants, the spread in brackets".into()); }
        if self.gc < 40.0 || self.gc > 60.0 { w.push(format!("GC {}% outside 40–60%", self.gc.round() as i64)); }
        if let Some(d) = self.self_dimer_end.as_ref().filter(|d| d.dg37 < END_DIMER_LIMIT) {
            w.push(format!("dimer with the 3'-end: {} pairs, ΔG {} kcal/mol — risk of primer dimers", d.pairs.len(), nf(d.dg37, 1)));
        } else if let Some(d) = self.self_dimer.as_ref().filter(|d| d.dg37 < DIMER_LIMIT) {
            w.push(format!("self-dimer: {} pairs, ΔG {} kcal/mol", d.pairs.len(), nf(d.dg37, 1)));
        }
        if self.poly_x > 5 { w.push(format!("a run of {} identical bases", self.poly_x)); }
        if self.gc_clamp > 3 { w.push(format!("at the 3'-end {} G/C of 5 — risk of false priming", self.gc_clamp)); }
        if let Some(e) = self.end_stability { if e > 9.0 { w.push(format!("3'-end too stable (ΔG −{} kcal/mol)", nf(e, 1))); } }
        w
    }

    pub fn analyze(raw: &[u8], annealing: Option<&[u8]>, target: Option<&[u8]>, c: &TmConditions) -> PrimerReport {
        let s: Vec<u8> = raw.iter().map(|b| b & !0x20).collect();
        let (mut run, mut best, mut prev) = (0i64, 0i64, 0u8);
        for &b in &s { run = if b == prev { run + 1 } else { 1 }; prev = b; best = best.max(run); }
        let (any, end) = fold::dimer(&s, None, c);
        let tail = &s[s.len().saturating_sub(5)..];
        let ann: &[u8] = annealing.unwrap_or(&s);
        let mut tm = thermo::tm(ann, c);
        // The spread is shown only for a degenerate primer: for an ordinary one `tm_range` would be [Tm, Tm].
        let mut range = if thermo::is_degenerate(ann) { thermo::tm_range(ann, c) } else { None };
        let mut shift = None;
        if let (Some(target), Some(t)) = (target, tm) {
            if let Some(b) = fold::binding(ann, target, c) {
                if b.0 < -0.05 {
                    shift = Some(b.0); tm = Some(t + b.0);
                    range = range.map(|r| (r.0 + b.0, r.1 + b.0));
                }
            }
        }
        let end_max = thermo::dg_range(tail).map(|r| r.1).or_else(|| thermo::end_stability(&s, 5));
        PrimerReport {
            sequence: String::from_utf8_lossy(&s).into_owned(), length: s.len() as i64, gc: dna::gc_percent(&s),
            tm, tm_range: range, tm_full: if annealing.is_none() && shift.is_none() { None } else { thermo::tm(&s, c) }, mismatch_shift: shift,
            self_dimer: any, self_dimer_end: end, end_stability: end_max, mw: dna::oligo_mw(&s), poly_x: best,
            gc_clamp: tail.iter().filter(|&&b| b == 67 || b == 71).count() as i64,
            hairpin: if c.hairpins { fold::hairpin(&s, c) } else { None },
        }
    }
}

// MARK: Annealing and PCR

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Substitution { pub position: i64, pub from: u8, pub to: u8 }

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Arm {
    pub length: i64,
    pub insertion: Vec<u8>,
    pub deleted: i64,
    pub gap_start: i64,
    pub gap_end: i64,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PrimerSite {
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    pub annealed: i64,
    pub mismatches: i64,
    pub footprint: i64,
    pub substitutions: Vec<Substitution>,
    pub arm: Option<Arm>,
    pub bound_start: i64,
    pub bound_end: i64,
}

/// Positions of every 10-letter word of A, C, G, T in the template, so that a primer's seed is looked up in a table rather than by scanning
/// the whole template for each primer (the sequencing plan checks the binding of dozens of primers on one molecule).
pub(crate) struct SeedIndex {
    /// The template as `sites` scans it: upper case, and for a ring the start is appended at the end (a word across the origin).
    text: Vec<u8>,
    /// A word's bucket is the slice `places[heads[k]..heads[k + 1]]`; inside a bucket the positions are in ascending order.
    heads: Vec<u32>,
    places: Vec<u32>,
    bits: u32,
}

impl SeedIndex {
    pub(crate) const WORD: usize = 10;

    /// None — the template is shorter than one word, or too long for 32-bit positions.
    pub(crate) fn new(r: &SeqRecord) -> Option<SeedIndex> {
        let w = Self::WORD;
        if r.bases.len() < w || r.bases.len() > (u32::MAX / 2) as usize { return None; }
        let mut text = r.bases.to_ascii_uppercase();
        text.extend_from_within(..if r.circular { w - 1 } else { 0 });
        let count = text.len() - w + 1;
        // The word code uses two bits per letter; a word containing any other letter does not go into the table.
        let mut codes = vec![u32::MAX; count];
        let (mut code, mut run) = (0u32, 0usize);
        for (i, &b) in text.iter().enumerate() {
            let v = match b { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => { run = 0; continue } };
            code = (code << 2 | v) & 0xF_FFFF;
            run += 1;
            if run >= w { codes[i + 1 - w] = code; }
        }
        let bits = (usize::BITS - count.leading_zeros()).clamp(8, 20);
        let mut heads = vec![0u32; (1usize << bits) + 1];
        for &c in &codes { if c != u32::MAX { heads[Self::bucket(c, bits) + 1] += 1; } }
        for k in 1..heads.len() { heads[k] += heads[k - 1]; }
        let mut next = heads.clone();
        let mut places = vec![0u32; heads[heads.len() - 1] as usize];
        for (i, &c) in codes.iter().enumerate() {
            if c == u32::MAX { continue; }
            let k = Self::bucket(c, bits);
            places[next[k] as usize] = i as u32;
            next[k] += 1;
        }
        Some(SeedIndex { text, heads, places, bits })
    }

    fn bucket(code: u32, bits: u32) -> usize { (code.wrapping_mul(0x9E37_79B1) >> (32 - bits)) as usize }

    /// The same as `occurrences(seed, text)`, for a word of `WORD` letters over A, C, G, T.
    pub(crate) fn hits(&self, seed: &[u8]) -> Vec<usize> {
        if seed.len() != Self::WORD { return vec![]; }
        let mut code = 0u32;
        for &b in seed { code = code << 2 | match b { b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, _ => return vec![] }; }
        let k = Self::bucket(code, self.bits);
        // Other words with the same hash land in the same bucket — they are checked letter by letter.
        self.places[self.heads[k] as usize..self.heads[k + 1] as usize].iter().map(|&i| i as usize)
            .filter(|&i| &self.text[i..i + Self::WORD] == seed).collect()
    }
}

/// Primer annealing sites (the 3'-end matches contiguously over at least 10 bases, and over at least `min3` on the template).
pub fn sites(primer: &[u8], r: &SeqRecord, min3: i64, max_mismatches: i64) -> Vec<PrimerSite> { sites_with(primer, r, min3, max_mismatches, None) }

/// `sites` with a ready word table of template `r` (it must be the same template): the same answer, with the seed looked up in the table.
pub(crate) fn sites_with(primer: &[u8], r: &SeqRecord, min3: i64, max_mismatches: i64, index: Option<&SeedIndex>) -> Vec<PrimerSite> {
    let p: Vec<u8> = primer.iter().map(|b| b & !0x20).collect();
    let n = r.length();
    let l = p.len() as i64;
    let seed = 10.min(l);
    let need = min3.min(l);
    if l < 8 || n < seed { return vec![]; }
    let mut out = vec![];
    let wrap = |i: i64| i.rem_euclid(n);
    // The template is read case-insensitively: the seed search below is byte by byte, and a lower-case record used to lose binding sites.
    let base = |i: i64| -> Option<u8> {
        if r.circular { Some(r.bases[wrap(i) as usize].to_ascii_uppercase()) } else if i >= 0 && i < n { Some(r.bases[i as usize].to_ascii_uppercase()) } else { None }
    };

    let place = |pattern: &dyn Fn(i64) -> u8, at: &dyn Fn(i64) -> i64, strand: i64, out: &mut Vec<PrimerSite>| {
        for k in 0..seed { match base(at(k)) { Some(b) if matches(pattern(k), b) => {}, _ => return } }
        let (mut annealed, mut footprint, mut contiguous) = (seed, seed, true);
        let (mut committed, mut pending, mut run): (Vec<i64>, Vec<i64>, i64) = (vec![], vec![], 0);
        let mut k = seed;
        // Whether the scan reached the primer's 5' end without hitting the edge of a linear template or the mismatch limit.
        let mut whole = true;
        while k < l {
            let Some(b) = base(at(k)) else { whole = false; break };
            if matches(pattern(k), b) {
                run += 1;
                if contiguous { annealed += 1; footprint = annealed; }
                else if run >= 6 { committed.append(&mut pending); footprint = k + 1; }
            } else {
                contiguous = false; run = 0; pending.push(k);
                if (committed.len() + pending.len()) as i64 > max_mismatches { whole = false; break; }
            }
            k += 1;
        }
        let mut arm: Option<(i64, i64, i64, i64)> = None;
        let rest = l - footprint;
        if rest >= 10 {
            for shift in -(rest - 10)..=3000.min(n) {
                let mut length = 0;
                while length < rest {
                    match base(at(l - 1 - length + shift)) { Some(b) if matches(pattern(l - 1 - length), b) => length += 1, _ => break }
                }
                if length < if shift.abs() <= 60 { 10 } else { 14 } { continue; }
                let inserted = rest - length;
                let deleted = shift + inserted;
                if !(deleted >= 0 && (inserted > 0 || deleted > 0)) { continue; }
                if arm.map_or(true, |a| inserted + deleted < a.1 + a.2) { arm = Some((length, inserted, deleted, shift)); }
                if inserted + deleted <= 1 { break; }
            }
        }
        if footprint - committed.len() as i64 + arm.map_or(0, |a| a.0) < need {
            // The second rule, as in Primer-BLAST (Ye et al. 2012): the 3'-end matches without mismatches (the 10-base
            // seed above), while over the whole primer length there are no more than `max_mismatches` mismatches. This
            // also finds a site where the mismatch sits near the 5'-end with fewer than 6 contiguous matches beyond it:
            // the previous rule did not see it, and a primer with such a second site was considered unique (analysis,
            // item 4.6). Mismatches here are substitutions in the product, as for a mutagenic primer.
            if !(whole && k == l && (committed.len() + pending.len()) as i64 <= max_mismatches
                 && l - (committed.len() + pending.len()) as i64 >= need) { return; }
            committed.append(&mut pending);
            footprint = l;
            arm = None;
        }
        let substitutions: Vec<Substitution> = committed.iter().map(|&k| Substitution { position: wrap(at(k)), from: base(at(k)).unwrap_or(0), to: pattern(k) }).collect();
        let (near, far, far_annealed) = (at(0), at(footprint - 1), at(annealed - 1));
        let (lo, hi) = (near.min(far_annealed), near.max(far_annealed) + 1);
        let (mut bound_lo, mut bound_hi) = (near.min(far), near.max(far) + 1);
        let mut arm_info = None;
        if let Some((alen, ains, adel, ashift)) = arm {
            let (arm_near, arm_far) = (at(l - alen + ashift), at(l - 1 + ashift));
            let (gap_lo, gap_hi);
            if strand > 0 { gap_lo = arm_near + 1; gap_hi = bound_lo; bound_lo = bound_lo.min(arm_far); }
            else { gap_lo = bound_hi; gap_hi = arm_near; bound_hi = bound_hi.max(arm_far + 1); }
            let inner: Vec<u8> = (footprint..footprint + ains).map(|k| pattern(k)).collect();
            arm_info = Some(Arm { length: alen, insertion: if strand > 0 { inner.into_iter().rev().collect() } else { inner }, deleted: adel,
                gap_start: wrap(gap_lo), gap_end: if adel == 0 { wrap(gap_lo) } else { wrap(gap_hi) } });
        }
        out.push(PrimerSite { start: wrap(lo), end: if hi > n { hi - n } else { hi }, strand, annealed, mismatches: committed.len() as i64,
            footprint, substitutions, arm: arm_info, bound_start: wrap(bound_lo),
            bound_end: if bound_hi > n { bound_hi - n } else if bound_hi <= 0 { bound_hi + n } else { bound_hi } });
    };

    let rc = dna::reverse_complement(&p);
    let lu = l as usize;
    let su = seed as usize;
    let forward_seed = p[lu - su..].to_vec();
    let reverse_seed = rc[..su].to_vec();
    let plain = forward_seed.iter().all(|&b| b == 65 || b == 67 || b == 71 || b == 84);
    let fpat = |k: i64| p[(l - 1 - k) as usize];
    let rpat = |k: i64| rc[k as usize];
    if plain {
        // The table only serves a seed of a full word (a primer of 10 bases or more); otherwise the template is scanned.
        let (forward, reverse) = match index.filter(|_| su == SeedIndex::WORD) {
            Some(ix) => (ix.hits(&forward_seed), ix.hits(&reverse_seed)),
            None => {
                let mut text = r.bases.to_ascii_uppercase();
                if r.circular { text.extend(r.bases[..(su - 1).min(r.bases.len())].iter().map(|b| b.to_ascii_uppercase())); }
                (occurrences(&forward_seed, &text), occurrences(&reverse_seed, &text))
            }
        };
        for hit in forward {
            let e = hit as i64 + seed;
            place(&fpat, &|k| e - 1 - k, 1, &mut out);
        }
        for s0 in reverse {
            let s0 = s0 as i64;
            place(&rpat, &|k| s0 + k, -1, &mut out);
        }
    } else {
        let top = if r.circular { n + seed - 1 } else { n };
        for e in seed..=top { place(&fpat, &|k| e - 1 - k, 1, &mut out); }
        let rtop = if r.circular { n } else { n - seed + 1 };
        for s0 in 0..rtop { place(&rpat, &|k| s0 + k, -1, &mut out); }
    }
    out
}

/// All positions where `pattern` occurs in `text` (overlaps included), in ascending order.
pub fn occurrences(pattern: &[u8], text: &[u8]) -> Vec<usize> {
    let mut out = vec![];
    if pattern.is_empty() || text.len() < pattern.len() { return out; }
    let f = memchr::memmem::Finder::new(pattern);
    let mut from = 0;
    while from + pattern.len() <= text.len() {
        match f.find(&text[from..]) { Some(i) => { out.push(from + i); from += i + 1; } None => break }
    }
    out
}

/// The template strand under the primer (5'→3') — for computing Tm with mismatches.
pub fn target(site: &PrimerSite, r: &SeqRecord) -> Vec<u8> {
    let n = r.length();
    if n <= 0 { return vec![]; }
    let mut length = site.bound_end - site.bound_start;
    if length <= 0 { length += n; }
    // rem_euclid, not %: a negative bound_start (a site from outside this record) would index below zero.
    let top: Vec<u8> = (0..length.min(n)).map(|k| r.bases[(site.bound_start + k).rem_euclid(n) as usize]).collect();
    if site.strand > 0 { dna::reverse_complement(&top) } else { top }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Product {
    pub forward: PrimerSite,
    pub reverse: PrimerSite,
    pub swapped: bool,
    pub sequence: Vec<u8>,
    pub forward_tail: i64,
    pub reverse_tail: i64,
    pub whole_circle: bool,
}

impl Product {
    pub fn id(&self) -> String { format!("{}{}{}", self.forward.start, if self.swapped { "r" } else { "f" }, self.reverse.end) }
    pub fn length(&self) -> i64 { self.sequence.len() as i64 }
}

pub fn products(f: &[u8], rv: &[u8], r: &SeqRecord, min3: i64, max_mismatches: i64, max_length: i64) -> Vec<Product> {
    let ff: Vec<u8> = f.iter().map(|b| b & !0x20).collect();
    let rr: Vec<u8> = rv.iter().map(|b| b & !0x20).collect();
    let n = r.length();
    if n <= 0 { return vec![]; }
    let sf = sites(&ff, r, min3, max_mismatches);
    let sr = if ff == rr { sf.clone() } else { sites(&rr, r, min3, max_mismatches) };
    let mut out: Vec<Product> = vec![];
    let mut seen: HashSet<String> = HashSet::new();
    let mut build = |fwd: &PrimerSite, rev: &PrimerSite, fp: &[u8], rp: &[u8], swapped: bool, out: &mut Vec<Product>| {
        let mut span = rev.end - fwd.start;
        let mut around = false;
        if span <= 0 || (r.circular && span < fwd.annealed.max(rev.annealed)) {
            if !r.circular { return; }
            span += n; around = true;
        }
        if !(span <= max_length && span >= fwd.annealed.max(rev.annealed)) { return; }
        let template: Vec<u8> = (0..span).map(|k| r.bases[((fwd.start + k) % n) as usize]).collect();
        let mut seq = fp[..(fp.len() as i64 - fwd.annealed).max(0) as usize].to_vec();
        seq.extend(template);
        seq.extend(dna::reverse_complement(&rp[..(rp.len() as i64 - rev.annealed).max(0) as usize]));
        let p = Product { forward: fwd.clone(), reverse: rev.clone(), swapped, sequence: seq, forward_tail: fp.len() as i64 - fwd.annealed,
            reverse_tail: rp.len() as i64 - rev.annealed, whole_circle: around };
        if seen.insert(p.id()) { out.push(p); }
    };
    for x in sf.iter().filter(|s| s.strand > 0) { for y in sr.iter().filter(|s| s.strand < 0) { build(x, y, &ff, &rr, false, &mut out); } }
    if ff != rr { for x in sr.iter().filter(|s| s.strand > 0) { for y in sf.iter().filter(|s| s.strand < 0) { build(x, y, &rr, &ff, true, &mut out); } } }
    out.sort_by_key(|p| p.length());
    out
}

/// The plasmid after mutagenesis: a product around the whole circular template, closed into a ring. None if it does not go around the ring.
pub fn closed_circle(p: &Product, r: &SeqRecord) -> Option<SeqRecord> {
    let n = r.length();
    if !(r.circular && p.whole_circle && n > 0) { return None; }
    let mut m = p.sequence.clone();
    let mut overlap = 200.min(m.len() / 2);
    while overlap >= 10 && m[..overlap] != m[m.len() - overlap..] { overlap -= 1; }
    if overlap >= 10 { m.truncate(m.len() - overlap); }
    let span = p.length() - p.forward_tail - p.reverse_tail;
    let middle = p.forward_tail + span / 2;
    if !(span > 0 && middle < m.len() as i64) { return None; }
    let origin = (p.forward.start + span / 2) % n;
    let mid = middle as usize;
    let mut mutant = m[mid..].to_vec();
    mutant.extend_from_slice(&m[..mid]);
    let mut rec = r.clone();
    rec.set_origin(origin);
    let t = rec.bases.clone();
    let nu = n as usize;
    let mut head = 0usize;
    while head < nu.min(mutant.len()) && t[head] == mutant[head] { head += 1; }
    let mut tail = 0usize;
    while tail < nu.min(mutant.len()) - head && t[nu - 1 - tail] == mutant[mutant.len() - 1 - tail] { tail += 1; }
    if head < nu || mutant.len() != nu { rec.replace(head as i64, (nu - tail) as i64, &mutant[head..mutant.len() - tail]); }
    let old = (n - origin) % n;
    if old > 0 {
        if old <= head as i64 { rec.set_origin(old); } else if old >= n - tail as i64 { rec.set_origin(old + mutant.len() as i64 - n); }
    }
    Some(rec)
}

// MARK: Automatic design

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct PrimerDesignSettings {
    pub min_length: i64,
    pub max_length: i64,
    pub target_tm: f64,
    pub tm_tolerance: f64,
    pub max_tm_difference: f64,
    pub gc_min: f64,
    pub gc_max: f64,
    pub gc_clamp: bool,
    #[serde(rename = "maxPolyX")] pub max_poly_x: i64,
    #[serde(rename = "dimerDG")] pub dimer_dg: f64,
    #[serde(rename = "endDimerDG")] pub end_dimer_dg: f64,
    pub avoid_hairpins: bool,
    pub shift: i64,
    /// Shortest acceptable product, in bases (Primer3 `PRIMER_PRODUCT_SIZE_RANGE`). `shift` alone caps how far **each**
    /// end may move inward, so a pair that needs 90 bases at one end and none at the other is out of reach however
    /// large the product may be; Primer3 bounds the product instead and is free to move one end further. Given a
    /// `minProduct`, the search lets either end move up to `region − minProduct` bases inward and keeps only pairs
    /// whose product is within the range, which is the same requirement Primer3 is given. None — only `shift` applies.
    #[serde(default)]
    pub min_product: Option<i64>,
    /// Longest acceptable product, in bases. None — the whole region.
    #[serde(default)]
    pub max_product: Option<i64>,
}

impl Default for PrimerDesignSettings {
    fn default() -> Self {
        PrimerDesignSettings { min_length: 18, max_length: 30, target_tm: 60.0, tm_tolerance: 3.0, max_tm_difference: 3.0, gc_min: 40.0,
            gc_max: 60.0, gc_clamp: true, max_poly_x: 4, dimer_dg: DIMER_LIMIT, end_dimer_dg: END_DIMER_LIMIT, avoid_hairpins: true, shift: 0,
            min_product: None, max_product: None }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PrimerCandidate {
    pub sequence: Vec<u8>,
    pub offset: i64,
    pub tm: f64,
    pub penalty: f64,
    pub issues: Vec<String>,
    /// No requirement of the settings is violated (`issues` is empty). Unsuitable candidates are still returned — on a
    /// short region there may be no choice — but they come after the suitable ones, whatever the penalty.
    #[serde(default)]
    pub acceptable: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PrimerPair {
    pub forward: PrimerCandidate,
    pub reverse: PrimerCandidate,
    pub tm_difference: f64,
    pub product: i64,
    pub dimer_note: Option<String>,
    pub limit: f64,
    /// Both primers are suitable and the Tm difference is no greater than `limit`. A pair that violates this is returned
    /// only if there is no suitable pair on the region at all (for example, with `shift = 0` the region's ends are fixed).
    #[serde(default)]
    pub acceptable: bool,
    /// How many products the pair gives on the whole molecule, when the pair was designed on a record (`pair_on_record`)
    /// and the count could be taken. One is what is wanted; more means the pair also primes somewhere else. Primer3
    /// cannot see this — it is given the region alone, which is why Primer-BLAST exists beside it — while a design on a
    /// record can check it before the pair is offered. None when the design was given a bare region.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub products_on_template: Option<i64>,
}

/// Kinds of design flaw, one bit per kind — in the order of the checks in `candidates`.
pub(crate) mod flaw {
    pub const TM: u8 = 1;
    pub const GC: u8 = 2;
    pub const POLY_X: u8 = 4;
    pub const GC_CLAMP: u8 = 8;
    pub const END_DIMER: u8 = 16;
    pub const SELF_DIMER: u8 = 32;
    pub const HAIRPIN: u8 = 64;
}

/// Checks of a candidate without secondary structures: the starting penalty and the kinds of issues. Parts of the scoring are taken out of `candidates`
/// so that the sequencing plan computes secondary structures only where the answer depends on them, while still judging
/// candidates with the same code. Not every caller needs the issue texts: without `issues` the strings are not built.
pub(crate) fn screen(p: &[u8], offset: i64, tm: f64, s: &PrimerDesignSettings, mut issues: Option<&mut Vec<String>>) -> (f64, u8) {
    let mut penalty = (tm - s.target_tm).abs() + offset as f64 * 0.05;
    let mut flaws = 0u8;
    if (tm - s.target_tm).abs() > s.tm_tolerance {
        penalty += 5.0;
        flaws |= flaw::TM;
        if let Some(i) = issues.as_deref_mut() { i.push(format!("Tm {} °C outside {}–{}", nf(tm, 1), nf(s.target_tm - s.tm_tolerance, 1), nf(s.target_tm + s.tm_tolerance, 1))); }
    }
    let gc = dna::gc_percent(p);
    if gc < s.gc_min || gc > s.gc_max {
        penalty += 1.0 + 0.2 * if gc < s.gc_min { s.gc_min - gc } else { gc - s.gc_max };
        flaws |= flaw::GC;
        if let Some(i) = issues.as_deref_mut() { i.push(format!("GC {}% outside {}–{}%", nf(gc, 0), nf(s.gc_min, 0), nf(s.gc_max, 0))); }
    }
    let (mut run, mut longest, mut prev) = (0i64, 0i64, 0u8);
    for &b in p { run = if b == prev { run + 1 } else { 1 }; prev = b; longest = longest.max(run); }
    if longest > s.max_poly_x {
        penalty += 3.0 * (longest - s.max_poly_x) as f64;
        flaws |= flaw::POLY_X;
        if let Some(i) = issues.as_deref_mut() { i.push(format!("a run of {longest} identical bases")); }
    }
    if s.gc_clamp { if let Some(&last) = p.last() { if last != b'G' && last != b'C' {
        penalty += 1.0;
        flaws |= flaw::GC_CLAMP;
        if let Some(i) = issues.as_deref_mut() { i.push("at the 3'-end is not G/C".into()); }
    } } }
    (penalty, flaws)
}

/// ΔG₃₇ of the candidate's self-dimers: (with the 3'-end paired, of the most stable one).
pub(crate) fn dimer_dg(p: &[u8], c: &TmConditions) -> (Option<f64>, Option<f64>) {
    let (any, end) = fold::dimer(p, None, c);
    (end.map(|d| d.dg37), any.map(|d| d.dg37))
}

/// Self-dimers against the design thresholds: the addition to the penalty and the kinds of flaw.
pub(crate) fn screen_dimer(dg: (Option<f64>, Option<f64>), s: &PrimerDesignSettings, penalty: &mut f64, mut issues: Option<&mut Vec<String>>) -> u8 {
    let mut flaws = 0u8;
    if let Some(d) = dg.0 { if d < s.end_dimer_dg {
        *penalty += s.end_dimer_dg - d;
        flaws |= flaw::END_DIMER;
        if let Some(i) = issues.as_deref_mut() { i.push(format!("dimer with the 3'-end ΔG {}", nf(d, 1))); }
    } }
    if let Some(d) = dg.1 { if d < s.dimer_dg {
        *penalty += 0.5 * (s.dimer_dg - d);
        flaws |= flaw::SELF_DIMER;
        if let Some(i) = issues.as_deref_mut() { i.push(format!("self-dimer ΔG {}", nf(d, 1))); }
    } }
    flaws
}

/// ΔG₃₇ of the hairpin if it interferes (the threshold is stricter when the 3'-end is taken up); None — it does not interfere.
pub(crate) fn hairpin_dg(p: &[u8], c: &TmConditions) -> Option<f64> {
    fold::hairpin(p, c).filter(|h| h.dg37 < if h.blocks_3end { -2.0 } else { -3.0 }).map(|h| h.dg37)
}

/// An interfering hairpin: the addition to the penalty and the note.
pub(crate) fn screen_hairpin(dg: Option<f64>, penalty: &mut f64, issues: Option<&mut Vec<String>>) -> u8 {
    let Some(d) = dg else { return 0 };
    *penalty += 4.0;
    if let Some(i) = issues { i.push(format!("hairpin ΔG {}", nf(d, 1))); }
    flaw::HAIRPIN
}

/// How far one end of the region may move inward. `shift` is the cap per end; a `minProduct` allows either end to take
/// the whole budget on its own, as Primer3's product-size range does.
pub(crate) fn shift_limit(region: i64, s: &PrimerDesignSettings) -> i64 {
    let by_product = s.min_product.map_or(0, |m| region - m.max(0));
    s.shift.max(by_product).max(0).min(region)
}

pub fn candidates(template: &[u8], s: &PrimerDesignSettings, c: &TmConditions) -> Vec<PrimerCandidate> {
    let mut out = vec![];
    let lo = 8.max(s.min_length);
    let hi = lo.max(s.max_length);
    for offset in 0..=shift_limit(template.len() as i64, s) {
        for len in lo..=hi {
            if offset + len > template.len() as i64 { continue; }
            let p = &template[offset as usize..(offset + len) as usize];
            let Some(tm) = thermo::tm(p, c) else { continue };
            let mut issues = vec![];
            let (mut penalty, _) = screen(p, offset, tm, s, Some(&mut issues));
            screen_dimer(dimer_dg(p, c), s, &mut penalty, Some(&mut issues));
            if s.avoid_hairpins { screen_hairpin(hairpin_dg(p, c), &mut penalty, Some(&mut issues)); }
            out.push(PrimerCandidate { sequence: p.to_vec(), offset, tm, penalty, acceptable: issues.is_empty(), issues });
        }
    }
    // Acceptable candidates come first: the penalty compares candidates with each other but does not override the given requirements.
    out.sort_by(|a, b| b.acceptable.cmp(&a.acceptable).then(by_penalty((a.penalty, a.sequence.len()), (b.penalty, b.sequence.len()))));
    out
}

/// Order of candidates: by penalty, then by length. A penalty that is not a number (Tm under impossible conditions, such as
/// a negative salt concentration) goes last, and such candidates are equal among themselves. With the old `partial_cmp(..).unwrap_or(Equal)`
/// NaN was "equal" to every number, the order was not total, and the sort panicked. For numbers the order is unchanged; when
/// all penalties are NaN, the result is unchanged too: the enumeration order.
pub(crate) fn by_penalty(a: (f64, usize), b: (f64, usize)) -> std::cmp::Ordering {
    match (a.0.is_nan(), b.0.is_nan()) {
        (false, false) => a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(&b.1)),
        (x, y) => x.cmp(&y),
    }
}

/// The candidates the pair search works with: the best twelve overall, and in addition the best one at every offset,
/// so that no placement of an end is lost to the cut. With `shift = 0` this is the old list unchanged; with a wide
/// budget it is what lets one end take the whole of it while the other stays put.
fn pair_candidates(template: &[u8], s: &PrimerDesignSettings, c: &TmConditions) -> Vec<PrimerCandidate> {
    let all = candidates(template, s, c);
    let mut seen: std::collections::BTreeSet<i64> = std::collections::BTreeSet::new();
    let mut out: Vec<PrimerCandidate> = vec![];
    for (k, cand) in all.iter().enumerate() {
        // `all` is sorted by acceptability and then penalty, so the first candidate at an offset is the best one there.
        if k < 12 || seen.insert(cand.offset) { out.push(cand.clone()); }
    }
    out
}

/// The best pairs on the region, in order, at most `limit` of them. `pair` is this with a limit of one; a design on a
/// whole record walks down the list until it finds one that primes nowhere else.
pub fn pairs(region: &[u8], s: &PrimerDesignSettings, c: &TmConditions, limit: usize) -> Vec<PrimerPair> {
    if (region.len() as i64) < 2 * 8.max(s.min_length) || limit == 0 { return vec![]; }
    let f: Vec<PrimerCandidate> = pair_candidates(region, s, c);
    let r: Vec<PrimerCandidate> = pair_candidates(&dna::reverse_complement(region), s, c);
    let n = region.len() as i64;
    let min_product = s.min_product.unwrap_or(0);
    let max_product = s.max_product.unwrap_or(n);
    let mut combos: Vec<(&PrimerCandidate, &PrimerCandidate, f64, f64)> = vec![];
    for a in &f { for b in &r {
        let product = n - a.offset - b.offset;
        if product < (a.sequence.len() + b.sequence.len()) as i64 { continue; }
        if product < min_product || product > max_product { continue; }
        let d = (a.tm - b.tm).abs();
        combos.push((a, b, d, a.penalty + b.penalty + (d - s.max_tm_difference).max(0.0) * 2.0 + d * 0.1));
    } }
    combos.sort_by(|x, y| by_penalty((x.3, 0), (y.3, 0)));
    // An acceptable pair: both primers without issues and the Tm difference within the given maximum. Such pairs are
    // returned whenever there are any; the penalty compares pairs with each other but does not override the settings. If
    // there is no acceptable pair in the region (with shift = 0 both ends are fixed), the best one by penalty is returned
    // with acceptable = false. `score0` can only grow once the dimer penalties are added, so once the list is full and
    // `score0` has reached its last entry, nothing further can enter it.
    let mut fits: Vec<(PrimerPair, f64)> = vec![];
    let mut fallback: Option<(PrimerPair, f64)> = None;
    for (a, b, d, score0) in combos {
        if fits.len() >= limit { if score0 >= fits[fits.len() - 1].1 { break; } }
        let fit = a.acceptable && b.acceptable && d <= s.max_tm_difference;
        let mut score = score0;
        let (any, end) = fold::dimer(&a.sequence, Some(&b.sequence), c);
        let mut note = None;
        if let Some(e) = end.as_ref().filter(|e| e.dg37 < s.end_dimer_dg) { score += s.end_dimer_dg - e.dg37; note = Some(format!("pair dimer with the 3'-end ΔG {}", nf(e.dg37, 1))); }
        else if let Some(x) = any.as_ref().filter(|x| x.dg37 < s.dimer_dg) { score += 0.5 * (s.dimer_dg - x.dg37); note = Some(format!("pair dimer ΔG {}", nf(x.dg37, 1))); }
        let made = PrimerPair { forward: a.clone(), reverse: b.clone(), tm_difference: d, product: n - a.offset - b.offset,
            dimer_note: note, limit: s.max_tm_difference, acceptable: fit, products_on_template: None };
        if fit {
            let at = fits.iter().position(|(_, bs)| score < *bs).unwrap_or(fits.len());
            if at < limit { fits.insert(at, (made, score)); fits.truncate(limit); }
        } else if fallback.as_ref().map_or(true, |(_, bs)| score < *bs) {
            fallback = Some((made, score));
        }
    }
    if fits.is_empty() { fallback.into_iter().map(|x| x.0).collect() } else { fits.into_iter().map(|x| x.0).collect() }
}

pub fn pair(region: &[u8], s: &PrimerDesignSettings, c: &TmConditions) -> Option<PrimerPair> {
    pairs(region, s, c, 1).into_iter().next()
}

/// The 3'-end match on the template that counts as annealing in the specificity check, and how many mismatches are
/// allowed over the rest of the primer. The same values the PCR-product search uses by default.
pub const SPECIFICITY_MIN3: i64 = 15;
pub const SPECIFICITY_MISMATCHES: i64 = 2;
/// How many ranked pairs are checked against the whole molecule before the search settles for the best of them.
pub const SPECIFICITY_TRIES: usize = 24;

/// A pair designed on a region of a record **and checked on the whole molecule**: the first pair down the ranked list
/// that gives exactly one product is returned, and `products_on_template` says what was counted.
///
/// Primer3 is given the region alone and cannot know whether the pair primes elsewhere as well — the gap Primer-BLAST
/// exists to fill, and the one complaint about primer design that comes up most often. Here the molecule is at hand, so
/// the check happens before the pair is offered, including products that run round the origin of a circular molecule
/// and ones that anneal with mismatches. If no pair down the list is unique, the best one is returned with the count,
/// so the caller sees the problem instead of being told nothing.
pub fn pair_on_record(r: &SeqRecord, start: i64, end: i64, s: &PrimerDesignSettings, c: &TmConditions) -> Option<PrimerPair> {
    let n = r.length();
    if n <= 0 { return None; }
    let (lo, hi) = (start.clamp(0, n), end.clamp(0, n));
    if hi <= lo { return None; }
    let region: Vec<u8> = r.bases[lo as usize..hi as usize].to_vec();
    let mut first: Option<PrimerPair> = None;
    for mut p in pairs(&region, s, c, SPECIFICITY_TRIES) {
        let count = products(&p.forward.sequence, &p.reverse.sequence, r, SPECIFICITY_MIN3, SPECIFICITY_MISMATCHES, n).len() as i64;
        p.products_on_template = Some(count);
        if count == 1 && p.acceptable { return Some(p); }
        if first.is_none() { first = Some(p); }
    }
    first
}

// MARK: Parsing a pasted primer list

/// A primer from a pasted list: name, sequence and side, if the name shows it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ParsedPrimer {
    pub name: String,
    #[serde(with = "crate::json::ascii")] pub sequence: Vec<u8>,
    /// "forward", "reverse", or empty if the name does not show the side.
    pub role: String,
}

/// The parsed list: pairs and whatever did not fit into a pair.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ParsedPrimers { pub pairs: Vec<(ParsedPrimer, ParsedPrimer)>, pub extra: Vec<ParsedPrimer>, pub notes: Vec<String> }

/// The side from the primer name: the suffixes and words commonly used to mark it (Russian ones included).
fn role_of(name: &str) -> &'static str {
    let n = crate::text::upper(name);
    let trimmed = n.trim_end_matches(|c: char| c.is_ascii_digit() || c == ' ' || c == '_' || c == '-' || c == ')' || c == '(');
    let forward = ["FORWARD", "FWD", "FOR", "ПРЯМОЙ", "ПРЯМ", "LEFT", "SENSE"];
    let reverse = ["REVERSE", "REV", "ОБРАТНЫЙ", "ОБРАТН", "RIGHT", "ANTISENSE"];
    for w in reverse { if trimmed.ends_with(w) || n.contains(&format!("_{w}")) || n.contains(&format!("-{w}")) || n.contains(&format!(" {w}")) { return "reverse"; } }
    for w in forward { if trimmed.ends_with(w) || n.contains(&format!("_{w}")) || n.contains(&format!("-{w}")) || n.contains(&format!(" {w}")) { return "forward"; } }
    // A single letter at the end: "prom_F", "prom-R 1", "promF".
    match trimmed.chars().last() {
        Some('F') => "forward",
        Some('R') => "reverse",
        _ => "",
    }
}

/// The name without the side mark: pairs are matched by it ("prom_F" and "prom_R" are one pair).
fn stem(name: &str) -> String {
    let n = crate::text::upper(name);
    let mut t = n.trim_end_matches(|c: char| c.is_ascii_digit() || c == ' ' || c == '_' || c == '-' || c == ')' || c == '(').to_string();
    for w in ["FORWARD", "FWD", "FOR", "ПРЯМОЙ", "ПРЯМ", "LEFT", "SENSE", "REVERSE", "REV", "ОБРАТНЫЙ", "ОБРАТН", "RIGHT", "ANTISENSE", "F", "R"] {
        if t.ends_with(w) { t.truncate(t.len() - w.len()); break; }
    }
    t.trim_end_matches(['_', '-', ' ', '.', ':']).to_string()
}

/// Primers from pasted text: FASTA, "name<tab>sequence" (as copied from a spreadsheet), "name,
/// sequence", name and sequence on adjacent lines, or just a column of sequences.
/// Case, spaces, line numbers and U instead of T do not matter: the sequence is cleaned as on input.
pub fn parse_list(text: &str) -> Vec<ParsedPrimer> {
    // A sequence is a run of IUPAC letters at least five long: otherwise the side mark "R" or "F" in a name
    // would itself look like a sequence.
    let is_seq = |s: &str| {
        let t: Vec<char> = s.chars().filter(|c| !c.is_whitespace() && !c.is_ascii_digit()).collect();
        t.len() >= 5 && t.iter().all(|c| "ACGTUNRYSWKMBDHVacgtunryswkmbdhv".contains(*c))
    };
    let mut out: Vec<ParsedPrimer> = vec![];
    let mut pending_name: Option<String> = None;
    let mut fasta: Option<(String, String)> = None;
    let flush = |fasta: &mut Option<(String, String)>, out: &mut Vec<ParsedPrimer>| {
        if let Some((name, seq)) = fasta.take() {
            let s = dna::clean(&seq);
            if !s.is_empty() { out.push(ParsedPrimer { role: role_of(&name).into(), name, sequence: s }); }
        }
    };
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() { continue; }
        if let Some(rest) = line.strip_prefix('>') {
            flush(&mut fasta, &mut out);
            fasta = Some((rest.trim().to_string(), String::new()));
            continue;
        }
        if let Some((_, seq)) = fasta.as_mut() {
            if is_seq(line) { seq.push_str(line); continue; }
            flush(&mut fasta, &mut out);
        }
        // Name and sequence on one line: the separator is a tab, semicolon, comma or spaces.
        let mut name = String::new();
        let mut seq = line.to_string();
        if let Some((a, b)) = line.split_once('\t').or_else(|| line.split_once(';')).or_else(|| line.split_once(',')) {
            if is_seq(b.trim()) { name = a.trim().to_string(); seq = b.trim().to_string(); }
            else if is_seq(a.trim()) { name = b.trim().to_string(); seq = a.trim().to_string(); }
        } else if let Some((a, b)) = line.rsplit_once(char::is_whitespace) {
            if is_seq(b.trim()) && !is_seq(a.trim()) { name = a.trim().to_string(); seq = b.trim().to_string(); }
        }
        if !is_seq(&seq) {
            // A line without a sequence is the name for the next line.
            pending_name = Some(line.to_string());
            continue;
        }
        if name.is_empty() { if let Some(n) = pending_name.take() { name = n; } }
        let s = dna::clean(&seq);
        if s.len() < 5 { continue; }
        out.push(ParsedPrimer { role: role_of(&name).into(), name, sequence: s });
    }
    flush(&mut fasta, &mut out);
    out
}

/// Pairs from a pasted list: by name ("prom_F" and "prom_R"), or, if the names show no sides, in order, every two.
pub fn parse_pairs(text: &str) -> ParsedPrimers {
    let list = parse_list(text);
    let mut notes = vec![];
    let (mut pairs, mut extra): (Vec<(ParsedPrimer, ParsedPrimer)>, Vec<ParsedPrimer>) = (vec![], vec![]);
    let roles = list.iter().filter(|p| !p.role.is_empty()).count();
    if roles == list.len() && !list.is_empty() {
        // All sides are known: match by the name without the mark, in the order of the pasted text.
        let mut order: Vec<String> = vec![];
        for p in &list { let k = stem(&p.name); if !order.contains(&k) { order.push(k); } }
        for key in &order {
            let group: Vec<&ParsedPrimer> = list.iter().filter(|p| &stem(&p.name) == key).collect();
            let f = group.iter().find(|p| p.role == "forward");
            let r = group.iter().find(|p| p.role == "reverse");
            match (f, r) {
                (Some(f), Some(r)) => pairs.push(((*f).clone(), (*r).clone())),
                _ => extra.extend(group.into_iter().cloned()),
            }
        }
        if order.len() == 1 && pairs.len() == 1 && list.len() > 2 { notes.push("the primer names match: pairs are taken in order".into()); }
    } else {
        for chunk in list.chunks(2) {
            match chunk {
                [a, b] => {
                    // If the sides are visible but in reverse order, the pair is still put together correctly.
                    if a.role == "reverse" && b.role != "reverse" { pairs.push((b.clone(), a.clone())); }
                    else { pairs.push((a.clone(), b.clone())); }
                }
                [a] => extra.push(a.clone()),
                _ => {}
            }
        }
        if !list.is_empty() && roles > 0 && roles < list.len() { notes.push("the side is not visible in every name: pairs are taken in order".into()); }
    }
    if !extra.is_empty() { notes.push(format!("primers left without a pair: {}", extra.len())); }
    ParsedPrimers { pairs, extra, notes }
}

/// Input generator for tests: no external dependencies, a fixed seed.
#[cfg(test)]
pub(crate) mod testing {
    use crate::model::{dna, SeqRecord};

    pub struct Rng(pub u64);
    impl Rng {
        pub fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        pub fn below(&mut self, n: usize) -> usize { (self.next() >> 11) as usize % n.max(1) }
        pub fn between(&mut self, lo: i64, hi: i64) -> i64 { lo + self.below((hi - lo + 1) as usize) as i64 }
        pub fn chance(&mut self, percent: usize) -> bool { self.below(100) < percent }
        pub fn pick<T: Copy>(&mut self, items: &[T]) -> T { items[self.below(items.len())] }
    }

    pub fn bases(rng: &mut Rng, n: usize, gc_percent: usize) -> Vec<u8> {
        (0..n).map(|_| if rng.chance(gc_percent) { rng.pick(b"GC") } else { rng.pick(b"AT") }).collect()
    }

    /// A molecule with everything the design trips over: homopolymers, tandem repeats, direct and inverted copies of
    /// regions, N and other IUPAC letters, lowercase letters.
    pub fn molecule(rng: &mut Rng, n: usize) -> SeqRecord {
        let gc = rng.pick(&[25usize, 40, 50, 50, 60, 75]);
        let mut b = bases(rng, n, gc);
        if n >= 20 {
            for _ in 0..rng.below(4) {
                let len = (8 + rng.below(n / 3 + 1)).min(n);
                let at = rng.below(n - len + 1);
                let patch: Vec<u8> = match rng.below(6) {
                    0 => vec![rng.pick(b"ACGT"); len],
                    1 => { let unit = { let k = 1 + rng.below(8); bases(rng, k, 50) }; (0..len).map(|i| unit[i % unit.len()]).collect() }
                    2 => { let from = rng.below(n - len + 1); b[from..from + len].to_vec() }
                    3 => { let from = rng.below(n - len + 1); dna::reverse_complement(&b[from..from + len]) }
                    4 => vec![b'N'; len.min(1 + rng.below(40))],
                    _ => { let gc = rng.pick(&[5usize, 95]); bases(rng, len, gc) }
                };
                b[at..at + patch.len()].copy_from_slice(&patch);
            }
        }
        if n > 0 && rng.chance(20) { for _ in 0..1 + n / 60 { let at = rng.below(n); b[at] = rng.pick(b"NNRYSWKMBDHVacgtn"); } }
        SeqRecord { bases: b, circular: rng.chance(50), ..SeqRecord::default() }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::testing::{bases, molecule, Rng};
    use super::*;

    /// `candidates` before the scoring parts were split out — the reference.
    fn candidates_reference(template: &[u8], s: &PrimerDesignSettings, c: &TmConditions) -> Vec<PrimerCandidate> {
        let mut out = vec![];
        let lo = 8.max(s.min_length);
        let hi = lo.max(s.max_length);
        for offset in 0..=s.shift.max(0) {
            for len in lo..=hi {
                if offset + len > template.len() as i64 { continue; }
                let p = &template[offset as usize..(offset + len) as usize];
                let Some(tm) = thermo::tm(p, c) else { continue };
                let mut penalty = (tm - s.target_tm).abs() + offset as f64 * 0.05;
                let mut issues = vec![];
                if (tm - s.target_tm).abs() > s.tm_tolerance {
                    penalty += 5.0;
                    issues.push(format!("Tm {} °C outside {}–{}", nf(tm, 1), nf(s.target_tm - s.tm_tolerance, 1), nf(s.target_tm + s.tm_tolerance, 1)));
                }
                let gc = dna::gc_percent(p);
                if gc < s.gc_min || gc > s.gc_max {
                    penalty += 1.0 + 0.2 * if gc < s.gc_min { s.gc_min - gc } else { gc - s.gc_max };
                    issues.push(format!("GC {}% outside {}–{}%", nf(gc, 0), nf(s.gc_min, 0), nf(s.gc_max, 0)));
                }
                let (mut run, mut longest, mut prev) = (0i64, 0i64, 0u8);
                for &b in p { run = if b == prev { run + 1 } else { 1 }; prev = b; longest = longest.max(run); }
                if longest > s.max_poly_x { penalty += 3.0 * (longest - s.max_poly_x) as f64; issues.push(format!("a run of {longest} identical bases")); }
                if s.gc_clamp { if let Some(&last) = p.last() { if last != b'G' && last != b'C' { penalty += 1.0; issues.push("at the 3'-end is not G/C".into()); } } }
                let (any, end) = fold::dimer(p, None, c);
                if let Some(d) = &end { if d.dg37 < s.end_dimer_dg { penalty += s.end_dimer_dg - d.dg37; issues.push(format!("dimer with the 3'-end ΔG {}", nf(d.dg37, 1))); } }
                if let Some(d) = &any { if d.dg37 < s.dimer_dg { penalty += 0.5 * (s.dimer_dg - d.dg37); issues.push(format!("self-dimer ΔG {}", nf(d.dg37, 1))); } }
                if s.avoid_hairpins {
                    if let Some(h) = fold::hairpin(p, c) {
                        if h.dg37 < if h.blocks_3end { -2.0 } else { -3.0 } { penalty += 4.0; issues.push(format!("hairpin ΔG {}", nf(h.dg37, 1))); }
                    }
                }
                out.push(PrimerCandidate { sequence: p.to_vec(), offset, tm, penalty, acceptable: issues.is_empty(), issues });
            }
        }
        out.sort_by(|a, b| b.acceptable.cmp(&a.acceptable).then((a.penalty, a.sequence.len()).partial_cmp(&(b.penalty, b.sequence.len())).unwrap_or(std::cmp::Ordering::Equal)));
        out
    }

    #[test]
    fn candidates_match_reference() {
        let mut rng = Rng(0x5EED_CA9D_1DA7);
        let (mut total, mut flawed, mut clean) = (0, 0, 0);
        for case in 0..150 {
            let n = rng.below(70);
            let template = molecule(&mut rng, n).bases;
            let mut s = PrimerDesignSettings { shift: rng.pick(&[0, 0, 2, 5]), ..Default::default() };
            if rng.chance(50) { s.min_length = rng.between(6, 22); s.max_length = s.min_length + rng.between(-2, 8); }
            if rng.chance(40) { s.target_tm = rng.pick(&[52.0, 58.0, 64.0]); s.tm_tolerance = rng.pick(&[0.5, 2.0, 6.0]); }
            if rng.chance(30) { s.gc_clamp = false; }
            if rng.chance(30) { s.avoid_hairpins = false; }
            if rng.chance(30) { s.max_poly_x = rng.between(2, 5); s.dimer_dg = rng.pick(&[-9.0, -5.0, -3.0]); s.end_dimer_dg = rng.pick(&[-5.0, -2.0, -1.0]); }
            let mut c = TmConditions::default();
            if rng.chance(30) { c.method = thermo::TmMethod::Santalucia2004; c.oligo_nm = 250.0; c.monovalent_mm = 100.0; }
            let (got, want) = (candidates(&template, &s, &c), candidates_reference(&template, &s, &c));
            assert_eq!(format!("{got:?}"), format!("{want:?}"), "case {case}");
            total += got.len();
            flawed += got.iter().filter(|x| x.issues.len() > 1).count();
            clean += got.iter().filter(|x| x.issues.is_empty()).count();
        }
        // The set must touch both clean candidates and candidates with several flaws.
        assert!(total > 1000 && flawed > 200 && clean > 20, "{total} {flawed} {clean}");
    }

    #[test]
    fn seed_index_matches_scan() {
        let mut rng = Rng(0x1D3A_5EED_0B5E);
        let (mut found, mut several, mut wrapped, mut seeds) = (0, 0, 0, 0);
        for case in 0..120 {
            let n = rng.pick(&[0usize, 5, 9, 10, 11, 19, 40, 200, 700, 3000]) + rng.below(30);
            let mut r = molecule(&mut rng, n);
            if n >= 60 && rng.chance(40) { let k = 12 + rng.below(20); let head = r.bases[..k].to_vec(); r.bases[n - k..].copy_from_slice(&head); }
            let index = SeedIndex::new(&r);
            assert_eq!(index.is_some(), n >= SeedIndex::WORD, "case {case}");
            let mut text = r.bases.to_ascii_uppercase();
            text.extend_from_within(..if r.circular { (SeedIndex::WORD - 1).min(n) } else { 0 });
            for probe in 0..40 {
                // A primer taken from the molecule (either strand, sometimes across the origin and with substitutions) or a random one.
                let len = rng.between(8, 36) as usize;
                let mut p = if n >= len && rng.chance(85) {
                    let at = rng.below(n);
                    if at + len > n { wrapped += 1; }
                    (0..len).map(|k| r.bases[(at + k) % n] & !0x20).collect()
                } else { bases(&mut rng, len, 50) };
                if rng.chance(50) { p = dna::reverse_complement(&p); }
                if rng.chance(25) { let at = rng.below(p.len()); p[at] = rng.pick(b"ACGTN"); }
                let (min3, mm) = (rng.pick(&[15i64, 15, 10, 20]), rng.pick(&[4i64, 4, 0, 2]));
                let want = sites(&p, &r, min3, mm);
                let got = sites_with(&p, &r, min3, mm, index.as_ref());
                assert_eq!(got, want, "case {case} probe {probe}");
                found += (want.len() == 1) as usize;
                several += (want.len() > 1) as usize;
                if let Some(ix) = &index {
                    // The table only covers words of A, C, G, T: with any other seed `sites_with` does not use it.
                    let seed = &p[p.len().saturating_sub(SeedIndex::WORD)..];
                    if seed.len() == SeedIndex::WORD && seed.iter().all(|b| b"ACGT".contains(b)) {
                        assert_eq!(ix.hits(seed), occurrences(seed, &text), "case {case} probe {probe}");
                        seeds += 1;
                    }
                }
            }
        }
        assert!(found > 500 && several > 100 && wrapped > 20 && seeds > 1000, "{found} {several} {wrapped} {seeds}");
    }

    /// The molecule and conditions from the cross-check (row 174 of set d1): a negative salt concentration, primers of
    /// 30–38 nt. Up to 36 nt the Tm is a number, beyond that it is NaN; the candidate sort used to panic on this.
    pub(crate) const NAN_CASE: &[u8] = b"CAGTGTTTATAATAAAAATAAATATAAAAATTTATTATTTTTAGTTAAATTAATTATAAGTAACAAATGTATATTATACTTTAATCAGTAAAATATATTTAAAATTTAAATATATTATAAAGAATATTAAATTTGATATATAAAATAAATAATTTTAAAACAATATAATAATTTTAATAATAAAATATTATTATTTTTAAAGTATATTAATTATATATTATAAATTTAT";
    pub(crate) fn nan_case() -> (PrimerDesignSettings, TmConditions) {
        (PrimerDesignSettings { shift: 3, dimer_dg: -9.0, min_length: 30, max_length: 38, tm_tolerance: 30.0, ..Default::default() },
            TmConditions { method: thermo::TmMethod::Santalucia2004, oligo_nm: 50.0, dntp_mm: 0.0, monovalent_mm: -500.0, divalent_mm: 0.0, salt: thermo::SaltCorrection::Owczarzy, ..Default::default() })
    }

    #[test]
    fn candidates_sort_with_nan_tm() {
        let (s, c) = nan_case();
        let mut checked = 0;
        for start in 0..NAN_CASE.len() - 41 {
            let found = candidates(&NAN_CASE[start..start + 41], &s, &c);
            let finite = found.iter().take_while(|x| !x.penalty.is_nan()).count();
            assert!(finite > 0 && finite < found.len(), "window {start}: needs both numbers and NaN");
            assert!(found[finite..].iter().all(|x| x.tm.is_nan() && x.penalty.is_nan()), "window {start}: NaN not at the end");
            // The numeric part keeps the previous order: the same as the previous comparison over numbers alone gives.
            let mut same = found[..finite].to_vec();
            same.sort_by(|a, b| (a.penalty, a.sequence.len()).partial_cmp(&(b.penalty, b.sequence.len())).unwrap_or(std::cmp::Ordering::Equal));
            assert_eq!(format!("{:?}", &found[..finite]), format!("{same:?}"), "window {start}");
            checked += found.len();
        }
        assert!(checked > 5000, "{checked}");
        let _ = pair(&NAN_CASE[..120], &s, &c);
        // All Tm values are NaN (negative primer concentration): the enumeration order, as before the fix.
        let short = PrimerDesignSettings { shift: 3, ..Default::default() };
        let all = candidates(&NAN_CASE[..41], &short, &TmConditions { oligo_nm: -50.0, ..Default::default() });
        assert!(all.len() > 20 && all.iter().all(|x| x.penalty.is_nan()));
        assert!(all.windows(2).all(|w| (w[0].offset, w[0].sequence.len()) < (w[1].offset, w[1].sequence.len())));
    }

    /// A lowercase sequence gives the same annealing sites as an uppercase one (the seed search used not to find them).
    #[test]
    fn sites_ignore_record_case() {
        let mut rng = Rng(0xCA5E_1E55_5EED);
        let (mut found, mut mismatched) = (0, 0);
        for case in 0..60 {
            let n = 40 + rng.below(400);
            let upper = SeqRecord { bases: bases(&mut rng, n, 50), circular: rng.chance(50), ..SeqRecord::default() };
            let lower = SeqRecord { bases: upper.bases.to_ascii_lowercase(), ..upper.clone() };
            let mixed = SeqRecord { bases: upper.bases.iter().map(|&b| if rng.chance(50) { b.to_ascii_lowercase() } else { b }).collect(), ..upper.clone() };
            for probe in 0..12 {
                let len = rng.between(12, 30) as usize;
                let at = rng.below(n - len + 1);
                let mut p = upper.bases[at..at + len].to_vec();
                if rng.chance(50) { p = dna::reverse_complement(&p); }
                // A substitution between the 5'-end and the seed (with six more matches beyond it — it lands in
                // `substitutions`), or an N in the seed (search without memmem).
                match rng.below(3) {
                    0 if len >= 18 => { let k = 6 + rng.below(len - 17); p[k] = match p[k] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' }; }
                    1 => { let k = p.len() - 1 - rng.below(6); p[k] = b'N'; }
                    _ => {}
                }
                let want = sites(&p, &upper, 15, 4);
                for (name, r) in [("lower case", &lower), ("mixed", &mixed)] {
                    assert_eq!(sites(&p, r, 15, 4), want, "case {case} probe {probe}: {name}");
                    assert_eq!(sites_with(&p, r, 15, 4, SeedIndex::new(r).as_ref()), want, "case {case} probe {probe}: {name}, table");
                }
                found += want.len();
                mismatched += want.iter().filter(|x| x.mismatches > 0).count();
            }
        }
        assert!(found > 400 && mismatched > 20, "{found} {mismatched}");
    }
}
