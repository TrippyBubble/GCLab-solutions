//! An assay for qPCR: a primer pair with a short product, a TaqMan probe and a check that the product is unique
//! (the rules are the commonly accepted recommendations, and the default values live in the settings).

use crate::fold;
use crate::model::{dna, SeqRecord};
use crate::num::{format as nf, plural};
use crate::primers::{self, PrimerDesignSettings};
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum QpcrMode { #[serde(rename = "With a probe (TaqMan)")] Probe, #[serde(rename = "Without a probe (SYBR Green)")] Dye }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct QpcrProbeSettings {
    pub min_length: i64, pub max_length: i64, pub tm_above_min: f64, pub tm_above_max: f64, pub gc_min: f64, pub gc_max: f64,
    #[serde(rename = "maxPolyX")] pub max_poly_x: i64, #[serde(rename = "avoidFivePrimeG")] pub avoid_five_prime_g: bool,
    #[serde(rename = "preferMoreC")] pub prefer_more_c: bool, pub min_gap: i64, #[serde(rename = "hairpinDG")] pub hairpin_dg: f64,
}
impl Default for QpcrProbeSettings {
    fn default() -> Self { QpcrProbeSettings { min_length: 13, max_length: 30, tm_above_min: 5.0, tm_above_max: 10.0, gc_min: 30.0, gc_max: 80.0,
        max_poly_x: 3, avoid_five_prime_g: true, prefer_more_c: true, min_gap: 0, hairpin_dg: -3.0 } }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct QpcrSettings {
    pub mode: QpcrMode, pub product_length: (i64, i64), pub primers: PrimerDesignSettings, pub probe: QpcrProbeSettings,
    pub conditions: TmConditions, pub limit: i64, pub shortlist: i64, pub spacing: i64, pub multi_product_penalty: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct QpcrOligo { pub sequence: Vec<u8>, pub start: i64, pub end: i64, pub strand: i64, pub tm: f64, pub gc: f64, pub issues: Vec<String> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct QpcrAssay {
    pub forward: QpcrOligo, pub reverse: QpcrOligo, pub probe: Option<QpcrOligo>, pub product_start: i64, pub product_end: i64,
    pub product_length: i64, pub amplicon: Vec<u8>, pub tm_difference: f64, pub product_count: i64, pub product_lengths: Vec<i64>,
    pub penalty: f64, pub notes: Vec<String>,
}

#[derive(Clone, Copy)]
struct Candidate { start: usize, length: usize, tm: f64, penalty: f64 }
impl Candidate { fn end(&self) -> usize { self.start + self.length } }

struct Stats { gc: Vec<i64>, g: Vec<i64>, other: Vec<i64>, runs: Vec<i64> }
impl Stats {
    fn new(t: &[u8]) -> Stats {
        let n = t.len();
        let (mut gc, mut g, mut other, mut runs) = (vec![0i64; n + 1], vec![0i64; n + 1], vec![0i64; n + 1], vec![0i64; n]);
        let (mut prev, mut len) = (0u8, 0i64);
        for (i, &b) in t.iter().enumerate() {
            let (is_g, is_c, is_at) = (b == 71, b == 67, b == 65 || b == 84);
            gc[i + 1] = gc[i] + (is_g || is_c) as i64;
            g[i + 1] = g[i] + is_g as i64;
            other[i + 1] = other[i] + !(is_g || is_c || is_at) as i64;
            len = if b == prev { len + 1 } else { 1 };
            prev = b;
            runs[i] = len;
        }
        Stats { gc, g, other, runs }
    }
    fn plain(&self, a: usize, b: usize) -> bool { self.other[b] == self.other[a] }
    fn g_count(&self, a: usize, b: usize) -> i64 { self.g[b] - self.g[a] }
    fn c_count(&self, a: usize, b: usize) -> i64 { (self.gc[b] - self.gc[a]) - (self.g[b] - self.g[a]) }
    fn gc_percent(&self, a: usize, b: usize) -> f64 { (self.gc[b] - self.gc[a]) as f64 / (b - a) as f64 * 100.0 }
    fn longest_run(&self, a: usize, b: usize) -> i64 { (a..b).map(|k| self.runs[k].min((k - a + 1) as i64)).max().unwrap_or(0) }
}

fn scan(t: &[u8], s: &PrimerDesignSettings, c: &TmConditions) -> Vec<Candidate> {
    let n = t.len();
    let lo = 8.max(s.min_length) as usize;
    let hi = (lo as i64).max(s.max_length) as usize;
    if n < lo { return vec![]; }
    let stats = Stats::new(t);
    // The positions of the 3'-end are independent — they are computed in parallel (the Tm is the most expensive part).
    let ends: Vec<usize> = (lo..=n).collect();
    crate::par::map(&ends, |&end| {
        let mut best: Option<Candidate> = None;
        for length in lo..=hi {
            if length > end { continue; }
            let start = end - length;
            if !stats.plain(start, end) { continue; }
            let gc = stats.gc_percent(start, end);
            if !(gc >= s.gc_min && gc <= s.gc_max && stats.longest_run(start, end) <= s.max_poly_x) { continue; }
            let Some(tm) = thermo::tm(&t[start..end], c) else { continue };
            if (tm - s.target_tm).abs() > s.tm_tolerance { continue; }
            let mut penalty = (tm - s.target_tm).abs();
            let last = t[end - 1];
            if s.gc_clamp && last != 71 && last != 67 { penalty += 1.0; }
            if let Some(k) = &best { if k.penalty <= penalty { continue; } }
            best = Some(Candidate { start, length, tm, penalty });
        }
        best
    }).into_iter().flatten().collect()
}

pub fn assays_in(r: &SeqRecord, start: i64, end: i64, s: &QpcrSettings) -> Vec<QpcrAssay> {
    let n = r.length();
    if !(n > 0 && start >= 0 && start < n && end >= 0 && end <= n && start != end) { return vec![]; }
    if start < end { return design(r, start, &r.bases[start as usize..end as usize], end - start, false, s); }
    if !r.circular { return vec![]; }
    let mut t = r.bases[start as usize..].to_vec();
    t.extend_from_slice(&r.bases[..end as usize]);
    let total = t.len() as i64;
    design(r, start, &t, total, false, s)
}

pub fn assays(r: &SeqRecord, s: &QpcrSettings) -> Vec<QpcrAssay> {
    let n = r.length();
    if n <= 0 { return vec![]; }
    if !r.circular { return design(r, 0, &r.bases, n, false, s); }
    let extra = 0.max(s.product_length.1.min(n) - 1) as usize;
    let mut t = r.bases.clone();
    t.extend_from_slice(&r.bases[..extra]);
    design(r, 0, &t, n, true, s)
}

fn design(r: &SeqRecord, origin: i64, t: &[u8], forward_limit: i64, whole_circle: bool, s: &QpcrSettings) -> Vec<QpcrAssay> {
    let n = r.length();
    let total = t.len();
    let ps = &s.primers;
    let c = &s.conditions;
    let with_probe = s.mode == QpcrMode::Probe;
    let min_product = 1.max(s.product_length.0);
    let max_product = s.product_length.1.min(n);
    if !(s.limit > 0 && min_product <= max_product && total as i64 >= min_product) { return vec![]; }
    let room = if with_probe { 2.max(s.probe.min_length) + 2 * 0.max(s.probe.min_gap) } else { 0 };
    let spacing = 1.max(s.spacing);
    let forwards: Vec<Candidate> = scan(t, ps, c).into_iter().filter(|f| (f.start as i64) < forward_limit).collect();
    let reverses: Vec<Candidate> = scan(&dna::reverse_complement(t), ps, c).into_iter()
        .map(|x| Candidate { start: total - x.start - x.length, length: x.length, tm: x.tm, penalty: x.penalty }).collect();
    if forwards.is_empty() || reverses.is_empty() { return vec![]; }
    let mut by_end: Vec<Vec<usize>> = vec![vec![]; total + 1];
    for (k, x) in reverses.iter().enumerate() { by_end[x.end()].push(k); }
    struct Pairing { forward: usize, reverse: usize, score: f64, product: i64 }
    let mut pairs = vec![];
    for (i, f) in forwards.iter().enumerate() {
        let from = f.start as i64 + min_product;
        let to = (total as i64).min(f.start as i64 + max_product);
        if from > to { continue; }
        let mut best: Option<Pairing> = None;
        for e in from..=to {
            for &k in &by_end[e as usize] {
                let x = &reverses[k];
                if (x.start as i64) - (f.end() as i64) < room { continue; }
                let diff = (f.tm - x.tm).abs();
                if diff > ps.max_tm_difference { continue; }
                let score = f.penalty + x.penalty + diff * 0.1;
                if let Some(b) = &best { if b.score <= score { continue; } }
                best = Some(Pairing { forward: i, reverse: k, score, product: e - f.start as i64 });
            }
        }
        if let Some(b) = best { pairs.push(b); }
    }
    if pairs.is_empty() { return vec![]; }
    pairs.sort_by(|a, b| (a.score, a.product, forwards[a.forward].start).partial_cmp(&(b.score, b.product, forwards[b.forward].start)).unwrap_or(std::cmp::Ordering::Equal));
    let apart = |x: i64, y: i64| -> i64 { let d = (x - y).abs(); if !whole_circle { return d; } let m = d % n; m.min(n - m) };
    let mut chosen: Vec<&Pairing> = vec![];
    for p in &pairs {
        if chosen.len() as i64 >= 1.max(s.shortlist) { break; }
        let left = forwards[p.forward].start as i64;
        let right = left + p.product;
        let same = chosen.iter().any(|q| { let ol = forwards[q.forward].start as i64; apart(ol, left) < spacing && apart(ol + q.product, right) < spacing });
        if same { continue; }
        chosen.push(p);
    }
    let locate = |x: i64, y: i64| -> (i64, i64) {
        if !r.circular { return (origin + x, origin + y); }
        let start = (origin + x) % n;
        let end = start + (y - x);
        (start, if end > n { end - n } else { end })
    };
    let mut structures: HashMap<Vec<u8>, (f64, Vec<String>)> = HashMap::new();
    let mut structure = |p: &[u8]| -> (f64, Vec<String>) {
        if let Some(k) = structures.get(p) { return k.clone(); }
        let mut penalty = 0.0;
        let mut issues = vec![];
        if ps.gc_clamp { if let Some(&last) = p.last() { if last != 71 && last != 67 { issues.push("at the 3'-end is not G/C".to_string()); } } }
        let (any, end) = fold::dimer(p, None, c);
        if let Some(d) = &end { if d.dg37 < ps.end_dimer_dg { penalty += ps.end_dimer_dg - d.dg37; issues.push(format!("dimer with the 3'-end ΔG {} kcal/mol", nf(d.dg37, 1))); } }
        if let Some(d) = &any { if d.dg37 < ps.dimer_dg { penalty += 0.5 * (ps.dimer_dg - d.dg37); issues.push(format!("self-dimer ΔG {} kcal/mol", nf(d.dg37, 1))); } }
        if ps.avoid_hairpins { if let Some(h) = fold::hairpin(p, c) { if h.dg37 < if h.blocks_3end { -2.0 } else { -3.0 } { penalty += 4.0; issues.push(format!("hairpin ΔG {} kcal/mol", nf(h.dg37, 1))); } } }
        structures.insert(p.to_vec(), (penalty, issues.clone()));
        (penalty, issues)
    };
    let mut out = vec![];
    for p in chosen {
        let (f, x) = (forwards[p.forward], reverses[p.reverse]);
        let forward = t[f.start..f.end()].to_vec();
        let reverse = dna::reverse_complement(&t[x.start..x.end()]);
        let amplicon = t[f.start..x.end()].to_vec();
        let mut penalty = p.score;
        let mut notes = vec![];
        let fc = structure(&forward);
        let rc = structure(&reverse);
        penalty += fc.0 + rc.0;
        let (any, end) = fold::dimer(&forward, Some(&reverse), c);
        if let Some(d) = end.as_ref().filter(|d| d.dg37 < ps.end_dimer_dg) { penalty += ps.end_dimer_dg - d.dg37; notes.push(format!("pair dimer with the 3'-end ΔG {} kcal/mol", nf(d.dg37, 1))); }
        else if let Some(d) = any.as_ref().filter(|d| d.dg37 < ps.dimer_dg) { penalty += 0.5 * (ps.dimer_dg - d.dg37); notes.push(format!("pair dimer ΔG {} kcal/mol", nf(d.dg37, 1))); }
        let mut probe_oligo = None;
        if with_probe {
            let Some((po, pp)) = probe(&amplicon, &forward, &reverse, &s.probe, c) else { continue };
            penalty += pp;
            let at = locate(f.start as i64 + po.start, f.start as i64 + po.end);
            probe_oligo = Some(QpcrOligo { start: at.0, end: at.1, ..po });
        }
        let span = locate(f.start as i64, x.end() as i64);
        let products = primers::products(&forward, &reverse, r, 15, 2, 20_000);
        let expected = products.iter().any(|q| !q.swapped && q.forward.start == span.0 && q.length() == p.product);
        if products.len() > 1 {
            penalty += s.multi_product_penalty;
            let lengths = products.iter().map(|q| q.length().to_string()).collect::<Vec<_>>().join(", ");
            notes.push(format!("the pair gives {} on the molecule ({} bp) — the signal will not come only from the intended one", plural(products.len() as i64, "product", "products", "products"), lengths));
        } else if !expected {
            penalty += s.multi_product_penalty;
            notes.push(format!("the annealing check did not find the expected product {} bp", p.product));
        }
        let (fa, ra) = (locate(f.start as i64, f.end() as i64), locate(x.start as i64, x.end() as i64));
        out.push(QpcrAssay {
            forward: QpcrOligo { gc: dna::gc_percent(&forward), sequence: forward, start: fa.0, end: fa.1, strand: 1, tm: f.tm, issues: fc.1 },
            reverse: QpcrOligo { gc: dna::gc_percent(&reverse), sequence: reverse, start: ra.0, end: ra.1, strand: -1, tm: x.tm, issues: rc.1 },
            probe: probe_oligo, product_start: span.0, product_end: span.1, product_length: p.product, amplicon, tm_difference: (f.tm - x.tm).abs(),
            product_count: products.len() as i64, product_lengths: products.iter().map(|q| q.length()).collect(), penalty, notes });
    }
    out.sort_by(|a, b| (a.penalty, a.product_length, a.product_start).partial_cmp(&(b.penalty, b.product_length, b.product_start)).unwrap_or(std::cmp::Ordering::Equal));
    out.truncate(s.limit as usize);
    out
}

pub fn probe(amplicon: &[u8], forward: &[u8], reverse: &[u8], s: &QpcrProbeSettings, c: &TmConditions) -> Option<(QpcrOligo, f64)> {
    let t: Vec<u8> = amplicon.iter().map(|b| b & !0x20).collect();
    let total = t.len() as i64;
    let gap = 0.max(s.min_gap);
    let lo = 2.max(s.min_length);
    let hi = lo.max(s.max_length);
    let from = forward.len() as i64 + gap;
    let to = total - reverse.len() as i64 - gap;
    if !(to - from >= lo && s.tm_above_min <= s.tm_above_max) { return None; }
    let primer_tm = thermo::tm(forward, c)?.max(thermo::tm(reverse, c)?);
    let (tm_low, tm_high) = (primer_tm + s.tm_above_min, primer_tm + s.tm_above_max);
    let center = (tm_low + tm_high) / 2.0;
    let stats = Stats::new(&t);
    let bottom = dna::reverse_complement(&t);
    struct Opt { start: i64, length: i64, strand: i64, sequence: Vec<u8>, tm: f64, penalty: f64, issues: Vec<String> }
    let starts: Vec<i64> = (from..=(to - lo)).collect();
    let mut options: Vec<Opt> = crate::par::map(&starts, |&start| {
        let mut local = vec![];
        for length in lo..=hi {
            if start + length > to { continue; }
            let end = start + length;
            let (a, b) = (start as usize, end as usize);
            if !stats.plain(a, b) { continue; }
            let gc = stats.gc_percent(a, b);
            if !(gc >= s.gc_min && gc <= s.gc_max && stats.longest_run(a, b) <= s.max_poly_x) { continue; }
            let top = t[a..b].to_vec();
            let Some(tm) = thermo::tm(&top, c) else { continue };
            if !(tm >= tm_low && tm <= tm_high) { continue; }
            let (g, cy) = (stats.g_count(a, b), stats.c_count(a, b));
            for strand in [1i64, -1] {
                let sequence = if strand > 0 { top.clone() } else { bottom[(total - end) as usize..(total - start) as usize].to_vec() };
                if s.avoid_five_prime_g && sequence[0] == 71 { continue; }
                let (gh, ch) = if strand > 0 { (g, cy) } else { (cy, g) };
                let mut penalty = (tm - center).abs() * 0.1;
                let mut issues = vec![];
                if s.prefer_more_c && gh > ch { penalty += 0.5; issues.push(format!("G more than C ({gh} versus {ch})")); }
                local.push(Opt { start, length, strand, sequence, tm, penalty, issues });
            }
        }
        local
    }).into_iter().flatten().collect();
    options.sort_by(|a, b| (a.penalty, a.length, a.start, -a.strand).partial_cmp(&(b.penalty, b.length, b.start, -b.strand)).unwrap_or(std::cmp::Ordering::Equal));
    let mut best = options.into_iter().next()?;
    if let Some(h) = fold::hairpin(&best.sequence, c) {
        if h.dg37 < s.hairpin_dg { best.penalty += 4.0; best.issues.push(format!("hairpin ΔG {} kcal/mol", nf(h.dg37, 1))); }
    }
    let gc = dna::gc_percent(&best.sequence);
    Some((QpcrOligo { start: best.start, end: best.start + best.length, strand: best.strand, tm: best.tm, gc, issues: best.issues, sequence: best.sequence }, best.penalty))
}
