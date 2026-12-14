//! Secondary structures of oligonucleotides: hairpins and dimers from the nearest-neighbour model (SantaLucia & Hicks
//! 2004: stacking, mismatches, dangling ends, loops, terminal mismatches, special loops of 3 and 4 nt).
//! A structure is one helix; between neighbouring pairs there is stacking, a mismatch, a bulge loop or an internal
//! loop (up to 30 nt).

use crate::fold_params as fp;
use crate::thermo::{divalent_to_monovalent, t2004, TmConditions, GAS_CONSTANT, ZERO_C};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct BasePair { pub first: i64, pub second: i64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Hairpin {
    pub start: i64,
    pub stem: i64,
    #[serde(rename = "loop")] pub loop_: i64,
    #[serde(rename = "dG37")] pub dg37: f64,
    #[serde(rename = "dH")] pub dh: f64,
    #[serde(rename = "dS")] pub ds: f64,
    pub tm: f64,
    #[serde(rename = "blocks3End")] pub blocks_3end: bool,
    pub count: i64,
    pub pairs: Vec<BasePair>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Dimer {
    #[serde(rename = "dG37")] pub dg37: f64,
    #[serde(rename = "dH")] pub dh: f64,
    #[serde(rename = "dS")] pub ds: f64,
    pub tm: f64,
    pub pairs: Vec<BasePair>,
    #[serde(rename = "firstEnd3")] pub first_end3: bool,
    #[serde(rename = "secondEnd3")] pub second_end3: bool,
}

#[derive(Clone, Copy, PartialEq)]
pub enum LoopKind { Hairpin, Bulge, Internal }

const HAIRPIN_LOOPS: [(i64, f64); 15] = [(3, 3.5), (4, 3.5), (5, 3.3), (6, 4.0), (7, 4.2), (8, 4.3), (9, 4.5), (10, 4.6),
    (12, 5.0), (14, 5.1), (16, 5.3), (18, 5.5), (20, 5.7), (25, 6.1), (30, 6.3)];
const BULGE_LOOPS: [(i64, f64); 17] = [(1, 4.0), (2, 2.9), (3, 3.1), (4, 3.2), (5, 3.3), (6, 3.5), (7, 3.7), (8, 3.9), (9, 4.1), (10, 4.3),
    (12, 4.5), (14, 4.8), (16, 5.0), (18, 5.2), (20, 5.3), (25, 5.6), (30, 5.9)];
const INTERNAL_LOOPS: [(i64, f64); 15] = [(3, 3.2), (4, 3.6), (5, 4.0), (6, 4.4), (7, 4.6), (8, 4.8), (9, 4.9), (10, 4.9),
    (12, 5.2), (14, 5.4), (16, 5.6), (18, 5.8), (20, 5.9), (25, 6.3), (30, 6.6)];

/// ΔG₃₇ of a loop; for lengths that are not in the table — from the nearest smaller one, after Jacobson–Stockmayer.
pub fn loop_dg(kind: LoopKind, n: i64) -> f64 {
    let table: &[(i64, f64)] = match kind { LoopKind::Hairpin => &HAIRPIN_LOOPS, LoopKind::Bulge => &BULGE_LOOPS, LoopKind::Internal => &INTERNAL_LOOPS };
    let Some(base) = table.iter().rev().find(|x| x.0 <= n) else { return f64::INFINITY };
    if base.0 == n { base.1 } else { base.1 + 2.44 * GAS_CONSTANT / 1000.0 * 310.15 * (n as f64 / base.0 as f64).ln() }
}

pub fn hairpin_loop_dg(n: i64) -> f64 { loop_dg(LoopKind::Hairpin, n) }

fn salt_step(c: &TmConditions) -> f64 {
    let na = (c.monovalent_mm + divalent_to_monovalent(c.divalent_mm, c.dntp_mm)) / 1000.0;
    if na > 0.0 { -T37 * 0.368 * na.ln() / 1000.0 } else { 0.0 }
}

/// ΔG₃₇ warning thresholds for a hairpin (as in primer selection): a weaker structure does not interfere with the reaction.
pub const WEAK_HAIRPIN_G: f64 = -3.0;
pub const WEAK_HAIRPIN_END_G: f64 = -2.0;

/// Tm of a structure from its ΔH and ΔG₃₇; −273.15 °C — there is no melting.
fn structure_tm(h: f64, g: f64) -> f64 {
    let s = (h - g) * 1000.0 / T37;
    if h < 0.0 && s < 0.0 { h * 1000.0 / s - ZERO_C } else { -ZERO_C }
}

/// The most stable hairpin; None — there is no stable one (ΔG₃₇ < 0).
pub fn hairpin(raw: &[u8], c: &TmConditions) -> Option<Hairpin> {
    let n = raw.len();
    if n < 7 || n > MAX_LENGTH { return None; }
    let x = encode(raw);
    let policy = crate::policy::get();
    let min_stem = policy.hairpin_min_stem.max(1);
    let found: Vec<FResult> = run(&x, &x, true, salt_step(c)).hairpins.into_iter().filter(|r| r.pairs.len() as i64 >= min_stem).collect();
    let mut best: Option<&FResult> = None;
    for r in &found {
        let better = match policy.hairpin_select {
            crate::policy::HairpinSelect::MinDg => best.map_or(true, |b| r.g < b.g),
            crate::policy::HairpinSelect::MaxTm => best.map_or(true, |b| structure_tm(r.h, r.g) > structure_tm(b.h, b.g)),
        };
        if better { best = Some(r); }
    }
    let best = best?;
    let (outer, inner) = (best.pairs.first()?, best.pairs.last()?);
    let g = found.iter().fold(0.0, |a, r| a + r.g);
    let h = found.iter().fold(0.0, |a, r| a + r.h);
    let dg37 = (g * 1000.0).round() / 1000.0;
    let blocks_3end = found.iter().any(|r| r.pairs.first().map(|p| p.second) == Some(n as i64 - 1));
    // Weaker than the warning threshold Tm is left undefined (protocol `weakStructureTm = undefined`): the value of
    // the formula for a structure that does not exist at working temperatures is misleading.
    let weak = policy.weak_structure_tm == crate::policy::WeakStructureTm::Undefined
        && dg37 >= if blocks_3end { WEAK_HAIRPIN_END_G } else { WEAK_HAIRPIN_G };
    let mut pairs: Vec<BasePair> = found.iter().flat_map(|r| r.pairs.iter().copied()).collect();
    pairs.sort_by_key(|p| p.first);
    Some(Hairpin {
        start: outer.first, stem: best.pairs.len() as i64, loop_: inner.second - inner.first - 1,
        dg37, dh: h, ds: (h - g) * 1000.0 / T37,
        tm: if weak { -ZERO_C } else { structure_tm(best.h, best.g) },
        blocks_3end,
        count: found.len() as i64, pairs,
    })
}

/// Dimers of two strands: the most stable one, and the most stable one with a paired 3' end.
pub fn dimer(first: &[u8], second: Option<&[u8]>, c: &TmConditions) -> (Option<Dimer>, Option<Dimer>) {
    let own = second.map_or(true, |s| s == first);
    let a = first;
    let b = second.unwrap_or(first);
    if a.len() < 2 || b.len() < 2 || a.len() > MAX_LENGTH || b.len() > MAX_LENGTH { return (None, None); }
    let (x, y) = (encode(a), encode(b));
    let salt = salt_step(c);
    let direct = run(&x, &y, false, salt);
    let make = |r: Option<&FResult>, swapped: bool| -> Option<Dimer> {
        let r = r?;
        let mut pairs = r.pairs.clone();
        if swapped { pairs = pairs.iter().rev().map(|p| BasePair { first: p.second, second: p.first }).collect(); }
        let symmetric = own && {
            let s1: HashSet<BasePair> = pairs.iter().copied().collect();
            let s2: HashSet<BasePair> = pairs.iter().map(|p| BasePair { first: p.second, second: p.first }).collect();
            s1 == s2
        };
        let h = r.h + INIT_H;
        let g = r.g + INIT_G + if symmetric { SYMMETRY_G } else { 0.0 };
        if !(g < 0.0) { return None; }
        let ds = (h - g) * 1000.0 / T37;
        let conc = c.oligo_nm.max(1e-6) * 1e-9 * if own { 1.0 } else { 0.5 };
        let den = ds + GAS_CONSTANT * conc.ln();
        let weak = crate::policy::get().weak_structure_tm == crate::policy::WeakStructureTm::Undefined && g >= crate::primers::DIMER_LIMIT;
        let tm = if h < 0.0 && den < 0.0 && !weak { h * 1000.0 / den - ZERO_C } else { -ZERO_C };
        let first_end3 = pairs.iter().any(|p| p.first == a.len() as i64 - 1);
        let second_end3 = pairs.iter().any(|p| p.second == b.len() as i64 - 1);
        Some(Dimer { dg37: (g * 1000.0).round() / 1000.0, dh: h, ds, tm, pairs, first_end3, second_end3 })
    };
    let any = make(direct.any.as_ref(), false);
    let mut end = make(direct.end.as_ref(), false);
    if !own {
        let other_run = run(&y, &x, false, salt);
        if let Some(other) = make(other_run.end.as_ref(), true) {
            if other.dg37 < end.as_ref().map_or(0.0, |e| e.dg37) { end = Some(other); }
        }
    }
    (any, end)
}

/// Binding of a primer to a template strand with mismatches: the shift of Tm relative to the exact duplex, and ΔG₃₇.
pub fn binding(primer: &[u8], target: &[u8], c: &TmConditions) -> Option<(f64, f64)> {
    let (x, y) = (encode(primer), encode(target));
    if x.len() < 2 || y.len() < 2 || x.len() > MAX_LENGTH || y.len() > MAX_LENGTH { return None; }
    let salt = salt_step(c);
    let found = run(&x, &y, false, salt).any?;
    let (first, last) = (*found.pairs.first()?, *found.pairs.last()?);
    let part: Vec<u8> = x[first.first as usize..=last.first as usize].to_vec();
    let exact: Vec<u8> = part.iter().rev().map(|&v| if v < 4 { 3 - v } else { 4 }).collect();
    let actual = run(&part, &y[last.second as usize..=first.second as usize], false, salt).any?;
    let reference = run(&part, &exact, false, salt).any?;
    let melting = |r: &FResult| -> Option<f64> {
        let (h, g) = (r.h + INIT_H, r.g + INIT_G);
        let den = (h - g) * 1000.0 / T37 + GAS_CONSTANT * (c.oligo_nm.max(1e-6) * 1e-9 / 4.0).ln();
        if h < 0.0 && den < 0.0 { Some(h * 1000.0 / den - ZERO_C) } else { None }
    };
    let (a, b) = (melting(&actual)?, melting(&reference)?);
    Some((0.0f64.min(a - b), actual.g + INIT_G))
}

// MARK: Calculation

pub const T37: f64 = 310.15;
pub const MAX_LOOP: usize = 30;
pub const MAX_LENGTH: usize = 200;
const INIT_H: f64 = 0.2;
const INIT_G: f64 = 0.2 - T37 * -5.7 / 1000.0;
const TERMINAL_AT_H: f64 = 2.2;
const TERMINAL_AT_G: f64 = 2.2 - T37 * 6.9 / 1000.0;
const SYMMETRY_G: f64 = T37 * 1.4 / 1000.0;
const CLOSING_AT: f64 = 0.5;
const ASYMMETRY: f64 = 0.3;

#[derive(Clone, Debug)]
pub struct FResult { pub g: f64, pub h: f64, pub pairs: Vec<BasePair> }
#[derive(Default)]
pub struct Output { pub any: Option<FResult>, pub end: Option<FResult>, pub hairpins: Vec<FResult> }

const CODES: [u8; 256] = {
    let mut t = [4u8; 256];
    let s = *b"ACGT";
    let mut i = 0;
    while i < 4 { t[s[i] as usize] = i as u8; t[(s[i] | 0x20) as usize] = i as u8; i += 1; }
    t[b'U' as usize] = 3; t[b'u' as usize] = 3;
    t
};
pub fn encode(s: &[u8]) -> Vec<u8> { s.iter().map(|&b| CODES[b as usize]).collect() }

struct Tables {
    stack_g: [f64; 16], stack_h: [f64; 16], bulge_g: Vec<f64>, hairpin_g: Vec<f64>, internal_g: Vec<f64>, min_internal: Vec<f64>,
    mean_mismatch: (f64, f64), cheapest_bulge_base: f64, cheapest_internal: f64, stack_min: f64,
}

fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| {
        let t = t2004();
        let mut stack_g = [0.0; 16];
        let mut stack_h = [0.0; 16];
        for k in 0..16 { let ix = (k / 4) * 5 + k % 4; stack_g[k] = t.dh[ix] - T37 * t.ds[ix] / 1000.0; stack_h[k] = t.dh[ix]; }
        let bulge_g: Vec<f64> = (0..=MAX_LOOP).map(|n| if n == 0 { 0.0 } else { loop_dg(LoopKind::Bulge, n as i64) }).collect();
        let hairpin_g: Vec<f64> = (0..=MAX_LENGTH).map(|n| loop_dg(LoopKind::Hairpin, n as i64)).collect();
        let internal_g: Vec<f64> = (0..=MAX_LOOP).map(|n| if n < 3 { f64::INFINITY } else { loop_dg(LoopKind::Internal, n as i64) }).collect();
        let min_internal: Vec<f64> = (0..=MAX_LOOP).map(|a| {
            if a < 1 { return f64::INFINITY; }
            let mut best = f64::INFINITY;
            for b in 1..=(MAX_LOOP - a).max(1) {
                if a + b <= MAX_LOOP && !(a == 1 && b == 1) { best = best.min(internal_g[a + b] + ASYMMETRY * (a as f64 - b as f64).abs()); }
            }
            best
        }).collect();
        let g: Vec<f64> = fp::MISMATCHG.iter().copied().filter(|v| !v.is_nan()).collect();
        let h: Vec<f64> = fp::MISMATCHH.iter().copied().filter(|v| !v.is_nan()).collect();
        let mean_mismatch = (g.iter().fold(0.0, |a, b| a + b) / g.len() as f64, h.iter().fold(0.0, |a, b| a + b) / h.len() as f64);
        let cheapest_bulge_base = bulge_g[2..].iter().copied().fold(f64::INFINITY, f64::min);
        let cheapest_internal = internal_g[3..].iter().copied().fold(f64::INFINITY, f64::min);
        let stack_min = stack_g.iter().copied().fold(f64::INFINITY, f64::min);
        Tables { stack_g, stack_h, bulge_g, hairpin_g, internal_g, min_internal, mean_mismatch, cheapest_bulge_base, cheapest_internal, stack_min }
    })
}

/// Dimer: the best structure (`any`) and the best one with a paired 3' end of the first strand (`end`), without duplex
/// initiation. Hairpin: `hairpins` — the set of hairpins with the smallest total ΔG₃₇. `salt` — the ΔG₃₇ correction
/// per helix step.
pub fn run(x: &[u8], y: &[u8], hairpin: bool, salt: f64) -> Output {
    let (n, m) = (x.len(), y.len());
    let cells = n * m;
    let tb = tables();
    let (mm_g, mm_h, t_g, t_h) = (&fp::MISMATCHG, &fp::MISMATCHH, &fp::TERMINALG, &fp::TERMINALH);
    let (d5g, d5h, d3g, d3h) = (&fp::DANGLE5G, &fp::DANGLE5H, &fp::DANGLE3G, &fp::DANGLE3H);
    let paired = |i: usize, j: usize| x[i] + y[j] == 3 && x[i] < 4 && (!hairpin || i as i64 - j as i64 > 3);
    let at = |i: usize| x[i] == 0 || x[i] == 3;
    let quad = |a: u8, b: u8, c: u8, d: u8| a as usize * 64 + b as usize * 16 + c as usize * 4 + d as usize;
    let terminal = |a: u8, b: u8, c: u8, d: u8| -> (f64, f64) {
        if !(b < 4 && d < 4) { return (0.0, 0.0); }
        let k = quad(a, b, c, d);
        (t_g[k], t_h[k])
    };
    let mismatch = |a: u8, b: u8, c: u8, d: u8| -> Option<(f64, f64)> {
        if !(a < 4 && b < 4 && c < 4 && d < 4) { return Some(tb.mean_mismatch); }
        let k = quad(a, b, c, d);
        if mm_g[k].is_nan() { None } else { Some((mm_g[k], mm_h[k])) }
    };
    let left_end = |i: usize, j: usize| -> (f64, f64) {
        let (mut g, mut h) = if at(i) { (TERMINAL_AT_G, TERMINAL_AT_H) } else { (0.0, 0.0) };
        if i > 0 && j < m - 1 { let t = terminal(y[j], y[j + 1], x[i], x[i - 1]); g += t.0; h += t.1; }
        else if i > 0 && x[i - 1] < 4 { let k = x[i] as usize * 4 + x[i - 1] as usize; g += d5g[k]; h += d5h[k]; }
        else if j < m - 1 && y[j + 1] < 4 { let k = y[j] as usize * 4 + y[j + 1] as usize; g += d3g[k]; h += d3h[k]; }
        (g, h)
    };
    let right_end = |i: usize, j: usize| -> (f64, f64) {
        let (mut g, mut h) = if at(i) { (TERMINAL_AT_G, TERMINAL_AT_H) } else { (0.0, 0.0) };
        if i < n - 1 && j > 0 { let t = terminal(x[i], x[i + 1], y[j], y[j - 1]); g += t.0; h += t.1; }
        else if i < n - 1 && x[i + 1] < 4 { let k = x[i] as usize * 4 + x[i + 1] as usize; g += d3g[k]; h += d3h[k]; }
        else if j > 0 && y[j - 1] < 4 { let k = y[j] as usize * 4 + y[j - 1] as usize; g += d5g[k]; h += d5h[k]; }
        (g, h)
    };
    let closure = |i: usize, j: usize| -> (f64, f64) {
        let size = j - i - 1;
        let (mut g, mut h) = (tb.hairpin_g[size], 0.0);
        if size == 3 {
            if at(i) { g += CLOSING_AT; }
            let (mut key, mut plain) = (0i64, true);
            for k in i..=j { key = key * 4 + x[k] as i64; plain = plain && x[k] < 4; }
            if plain { if let Some(bonus) = fp::triloop(key) { g += bonus; h += bonus; } }
        } else {
            let t = terminal(x[i], x[i + 1], x[j], x[j - 1]); g += t.0; h += t.1;
            if size == 4 {
                let (mut key, mut plain) = (0i64, true);
                for k in i..=j { key = key * 4 + x[k] as i64; plain = plain && x[k] < 4; }
                if plain { if let Some((bh, bs)) = fp::tetraloop(key) { h += bh; g += bh - T37 * bs / 1000.0; } }
            }
        }
        (g, h)
    };

    let none = f64::INFINITY;
    let mut d = vec![none; cells];
    let mut hh = vec![0.0f64; cells];
    let mut el = vec![none; cells];
    let mut row_min = vec![0.0f64; cells];
    let mut row_min_d = vec![0.0f64; cells];
    let mut quadrant = vec![0.0f64; cells];
    let mut col_min = vec![none; m];
    let mut pred = vec![-1i32; cells];
    let (mut best_any, mut best_any_cell, mut best_any_h) = (none, -1i64, 0.0f64);
    let (mut best_end, mut best_end_cell, mut best_end_h) = (none, -1i64, 0.0f64);
    let mut whole = vec![none; if hairpin { cells } else { 0 }];
    let mut whole_h = vec![0.0f64; if hairpin { cells } else { 0 }];
    let cheapest_bulge = tb.cheapest_bulge_base.min(tb.bulge_g[1] + tb.stack_min + salt);
    let cheapest_internal = tb.cheapest_internal;

    for i in 0..n {
        for j in 0..m {
            if !paired(i, j) { continue; }
            let cell = i * m + j;
            let start = if hairpin { closure(j, i) } else { left_end(i, j) };
            let (mut g, mut h, mut from) = (start.0, start.1, -1i32);
            if i > 0 && j < m - 1 {
                let p = cell - m + 1;
                if d[p] < none {
                    let k = x[i - 1] as usize * 4 + x[i] as usize;
                    let cg = d[p] + tb.stack_g[k] + salt;
                    if cg < g { g = cg; h = hh[p] + tb.stack_h[k]; from = p as i32; }
                }
                if i > 1 && j < m - 2 {
                    let q = cell - 2 * m + 2;
                    if d[q] < none && (x[i - 1] + y[j + 1] != 3 || x[i - 1] > 3) {
                        if let (Some(l), Some(r)) = (mismatch(x[i - 2], x[i - 1], y[j + 2], y[j + 1]), mismatch(x[i - 1], x[i], y[j + 1], y[j])) {
                            let cg = d[q] + l.0 + r.0 + 2.0 * salt;
                            if cg < g { g = cg; h = hh[q] + l.1 + r.1; from = q as i32; }
                        }
                    }
                    if i > 2 && j < m - 3 {
                        let q = cell - 3 * m + 3;
                        if d[q] < none && x[i - 1] < 4 && x[i - 2] < 4 && y[j + 1] < 4 && y[j + 2] < 4 && !mm_g[quad(x[i - 2], x[i - 1], y[j + 2], y[j + 1])].is_nan()
                            && x[i - 1] + y[j + 1] != 3 && x[i - 2] + y[j + 2] != 3 {
                            if let (Some(l), Some(mid), Some(r)) = (mismatch(x[i - 3], x[i - 2], y[j + 3], y[j + 2]), mismatch(x[i - 2], x[i - 1], y[j + 2], y[j + 1]), mismatch(x[i - 1], x[i], y[j + 1], y[j])) {
                                let cg = d[q] + l.0 + mid.0 + r.0 + 3.0 * salt;
                                if cg < g { g = cg; h = hh[q] + l.1 + mid.1 + r.1; from = q as i32; }
                            }
                        }
                    }
                }
                let closing = if at(i) { CLOSING_AT } else { 0.0 };
                if i > 1 && col_min[j + 1] + cheapest_bulge + closing < g {
                    let mut a = 1;
                    while a <= MAX_LOOP && i as i64 - 1 - a as i64 >= 0 {
                        let p = (i - 1 - a) * m + j + 1;
                        if d[p] < none {
                            let mut cg = d[p] + tb.bulge_g[a] + closing + if at(i - 1 - a) { CLOSING_AT } else { 0.0 };
                            let mut ch = hh[p];
                            if a == 1 { let k = x[i - 2] as usize * 4 + x[i] as usize; cg += tb.stack_g[k] + salt; ch += tb.stack_h[k]; }
                            if cg < g { g = cg; h = ch; from = p as i32; }
                        }
                        a += 1;
                    }
                }
                if j < m - 2 && row_min_d[(i - 1) * m + j + 2] + cheapest_bulge + closing < g {
                    let end_at = if at(i - 1) { CLOSING_AT } else { 0.0 };
                    let mut b = 1;
                    while b <= MAX_LOOP && j + 1 + b < m {
                        let p = (i - 1) * m + j + 1 + b;
                        if d[p] < none {
                            let mut cg = d[p] + tb.bulge_g[b] + closing + end_at;
                            let mut ch = hh[p];
                            if b == 1 { let k = x[i - 1] as usize * 4 + x[i] as usize; cg += tb.stack_g[k] + salt; ch += tb.stack_h[k]; }
                            if cg < g { g = cg; h = ch; from = p as i32; }
                        }
                        b += 1;
                    }
                }
                if i > 1 && j < m - 2 {
                    let right = terminal(y[j], y[j + 1], x[i], x[i - 1]);
                    let fixed = right.0 + 2.0 * salt;
                    if quadrant[(i - 2) * m + j + 2] + cheapest_internal + fixed < g {
                        let mut a = 1;
                        while a < MAX_LOOP && i as i64 - 1 - a as i64 >= 0 {
                            let row = (i - 1 - a) * m;
                            if row_min[row + j + 2] + tb.min_internal[a] + fixed < g {
                                let mut b = 1;
                                while a + b <= MAX_LOOP && j + 1 + b < m {
                                    let p = row + j + 1 + b;
                                    if el[p] < none && !(a == 1 && b == 1) {
                                        let cg = el[p] + tb.internal_g[a + b] + ASYMMETRY * (a as f64 - b as f64).abs() + fixed;
                                        if cg < g {
                                            let left = terminal(x[i - 1 - a], x[i - a], y[j + 1 + b], y[j + b]);
                                            g = cg; h = hh[p] + left.1 + right.1; from = p as i32;
                                        }
                                    }
                                    b += 1;
                                }
                            }
                            a += 1;
                        }
                    }
                }
            }
            d[cell] = g; hh[cell] = h; pred[cell] = from;
            let finish = right_end(i, j);
            let total = g + finish.0;
            if hairpin { whole[cell] = total; whole_h[cell] = h + finish.1; continue; }
            if total < best_any { best_any = total; best_any_cell = cell as i64; best_any_h = h + finish.1; }
            if i == n - 1 && total < best_end { best_end = total; best_end_cell = cell as i64; best_end_h = h + finish.1; }
        }
        let (mut running, mut running_d) = (none, none);
        let mut j = m as i64 - 1;
        while j >= 0 {
            let ju = j as usize;
            let cell = i * m + ju;
            if d[cell] < none {
                running_d = running_d.min(d[cell]);
                if i + 1 < n && ju > 0 {
                    el[cell] = d[cell] + terminal(x[i], x[i + 1], y[ju], y[ju - 1]).0;
                    running = running.min(el[cell]);
                }
            }
            row_min[cell] = running; row_min_d[cell] = running_d;
            quadrant[cell] = if i > 0 { running.min(quadrant[cell - m]) } else { running };
            j -= 1;
        }
        if i > 0 { for j in 0..m { col_min[j] = col_min[j].min(d[(i - 1) * m + j]); } }
    }

    let trace = |cell: i64, g: f64, h: f64| -> Option<FResult> {
        if cell < 0 { return None; }
        let mut pairs = vec![];
        let mut k = cell;
        while k >= 0 { pairs.push(BasePair { first: k / m as i64, second: k % m as i64 }); k = pred[k as usize] as i64; }
        pairs.reverse();
        Some(FResult { g, h, pairs })
    };
    if !hairpin {
        return Output { any: trace(best_any_cell, best_any, best_any_h), end: trace(best_end_cell, best_end, best_end_h), hairpins: vec![] };
    }
    let mut total = vec![0.0f64; n + 1];
    let mut choice = vec![-1i64; n + 1];
    for k in 1..=n {
        total[k] = total[k - 1];
        let i = k - 1;
        for j in 0..(i as i64 - 3).max(0) as usize {
            if whole[i * m + j] < 0.0 {
                let cand = total[j] + whole[i * m + j];
                if cand < total[k] { total[k] = cand; choice[k] = j as i64; }
            }
        }
    }
    let mut out = vec![];
    let mut k = n;
    while k > 0 {
        let j = choice[k];
        if j < 0 { k -= 1; continue; }
        let cell = (k - 1) * m + j as usize;
        if let Some(r) = trace(cell as i64, whole[cell], whole_h[cell]) {
            out.push(FResult { g: r.g, h: r.h, pairs: r.pairs.iter().rev().map(|p| BasePair { first: p.second, second: p.first }).collect() });
        }
        k = j as usize;
    }
    out.reverse();
    Output { any: None, end: None, hairpins: out }
}
