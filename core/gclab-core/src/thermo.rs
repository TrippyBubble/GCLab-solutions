//! Oligonucleotide thermodynamics: Tm and ΔG from the nearest-neighbour model, corrections for salts and additives;
//! oligonucleotide complementarity (Dpal). Parameter sources: SantaLucia 1998, SantaLucia & Hicks 2004,
//! Breslauer 1986, Rychlik 1990, Owczarzy 2004/2008, von Ahsen 2001, Schildkraut & Lifson 1965,
//! Blake & Delcourt 1996, Chester & Marshak 1993, Huguet 2017, Rissone 2025.

use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

/// The nearest-neighbour table for Tm. The default is `Santalucia2004`: over the 92 measured duplexes of
/// Owczarzy 2004, Table 1, it is the most accurate of the three (mean absolute error 1.619 °C with the Owczarzy
/// salt correction, against 1.635 for the 1998 unified table and 14.5 for Breslauer 1986), and with it Tm agrees
/// with Biopython's `MeltingTemp` NN table 4 to within 0.0044 °C. `Santalucia1998` is what Primer3 uses, and the
/// "like Primer3" mode keeps it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum TmMethod {
    #[serde(rename = "SantaLucia 1998")] Santalucia1998,
    #[default]
    #[serde(rename = "SantaLucia & Hicks 2004")] Santalucia2004,
    #[serde(rename = "Breslauer 1986")] Breslauer1986,
}

/// Salt correction for Tm. The default is Owczarzy (2004 for Na⁺, 2008 for Mg²⁺): over the 92 measured duplexes
/// (Owczarzy 2004, Table 1) its mean error is smaller than that of the SantaLucia correction. `Santalucia` is the
/// "like Primer3" compatibility mode: ΔS + 0.368·(N−1)·ln[Na⁺eq], with Mg²⁺ converted to Na⁺ after von Ahsen; with it
/// Tm matches Primer3 `calc_tm`/`oligotm` (`salt_corrections_method = santalucia`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum SaltCorrection {
    #[serde(rename = "SantaLucia 1998")] Santalucia,
    #[default]
    #[serde(rename = "Owczarzy 2004/2008")] Owczarzy,
    #[serde(rename = "Schildkraut 1965")] Schildkraut,
}

/// Reaction conditions; the defaults are the ones typical for PCR.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct TmConditions {
    pub method: TmMethod,
    pub salt: SaltCorrection,
    #[serde(rename = "oligoNM")] pub oligo_nm: f64,
    #[serde(rename = "monovalentMM")] pub monovalent_mm: f64,
    #[serde(rename = "divalentMM")] pub divalent_mm: f64,
    #[serde(rename = "dntpMM")] pub dntp_mm: f64,
    pub dmso_percent: f64,
    pub dmso_factor: f64,
    #[serde(rename = "formamideM")] pub formamide_m: f64,
    pub heat_capacity: bool,
    pub magnesium_model: bool,
    pub hairpins: bool,
}

impl Default for TmConditions {
    fn default() -> Self {
        TmConditions { method: TmMethod::Santalucia2004, salt: SaltCorrection::Owczarzy, oligo_nm: 50.0, monovalent_mm: 50.0,
            divalent_mm: 1.5, dntp_mm: 0.6, dmso_percent: 0.0, dmso_factor: 0.6, formamide_m: 0.0, heat_capacity: false,
            magnesium_model: false, hairpins: true }
    }
}

impl TmConditions {
    /// The "like Primer3" compatibility mode: the same default conditions, with the SantaLucia 1998 nearest-neighbour
    /// table and its salt correction, which is what Primer3 `calc_tm`/`oligotm` uses with its own defaults.
    pub fn primer3() -> Self {
        TmConditions { method: TmMethod::Santalucia1998, salt: SaltCorrection::Santalucia, ..Default::default() }
    }
}

pub const MAX_NN_LENGTH: usize = 36;
pub const MAX_ENUMERATED_N: usize = 6;
/// How many variants of a degenerate oligonucleotide are enumerated: 4⁶ — six N positions.
pub const MAX_EXPANSIONS: usize = 1 << (2 * MAX_ENUMERATED_N);
pub const GAS_CONSTANT: f64 = 8.314462618 / 4.184;
pub const ZERO_C: f64 = 273.15;
const REFERENCE_K: f64 = 310.15;

#[derive(Clone, Copy)]
struct Step { dh: f64, ds: f64, dg: f64 }
const fn st(dh: f64, ds: f64, dg: f64) -> Step { Step { dh, ds, dg } }

type Src = [(&'static str, Step); 10];
const UNIFIED_1998: Src = [("AA", st(-7.9, -22.2, -1.00)), ("AT", st(-7.2, -20.4, -0.88)), ("TA", st(-7.2, -21.3, -0.58)),
    ("CA", st(-8.5, -22.7, -1.45)), ("GT", st(-8.4, -22.4, -1.44)), ("CT", st(-7.8, -21.0, -1.28)),
    ("GA", st(-8.2, -22.2, -1.30)), ("CG", st(-10.6, -27.2, -2.17)), ("GC", st(-9.8, -24.4, -2.24)), ("GG", st(-8.0, -19.9, -1.84))];
const HICKS_2004: Src = [("AA", st(-7.6, -21.3, -1.00)), ("AT", st(-7.2, -20.4, -0.88)), ("TA", st(-7.2, -21.3, -0.58)),
    ("CA", st(-8.5, -22.7, -1.45)), ("GT", st(-8.4, -22.4, -1.44)), ("CT", st(-7.8, -21.0, -1.28)),
    ("GA", st(-8.2, -22.2, -1.30)), ("CG", st(-10.6, -27.2, -2.17)), ("GC", st(-9.8, -24.4, -2.24)), ("GG", st(-8.0, -19.9, -1.84))];
const BRESLAUER_1986: Src = [("AA", st(-9.1, -24.0, -1.9)), ("AT", st(-8.6, -23.9, -1.5)), ("TA", st(-6.0, -16.9, -0.9)),
    ("CA", st(-5.8, -12.9, -1.9)), ("GT", st(-6.5, -17.3, -1.3)), ("CT", st(-7.8, -20.8, -1.6)),
    ("GA", st(-5.6, -13.5, -1.6)), ("CG", st(-11.9, -27.8, -3.6)), ("GC", st(-11.1, -26.7, -3.1)), ("GG", st(-11.0, -26.6, -3.1))];
/// Huguet 2017: dg holds the salt coefficient m of the step.
const HUGUET_2017: Src = [("AA", st(-8.46, -22.7, 0.086)), ("GT", st(-8.67, -22.7, 0.074)), ("CT", st(-7.65, -19.6, 0.070)),
    ("AT", st(-8.62, -23.7, 0.093)), ("CA", st(-9.99, -26.2, 0.079)), ("GG", st(-9.90, -25.9, 0.032)),
    ("CG", st(-11.03, -28.1, 0.058)), ("GA", st(-8.59, -22.5, 0.075)), ("GC", st(-11.22, -28.4, 0.058)), ("TA", st(-7.49, -20.4, 0.088))];
const HUGUET_END_AT: (f64, f64) = (2.77, 6.2);
const HUGUET_END_GC: (f64, f64) = (2.65, 5.6);
const HEAT_CAPACITY_2025: [(&str, f64); 10] = [("AA", -39.0), ("AT", -20.0), ("TA", -11.0), ("CA", -46.0), ("GT", -34.0), ("CT", -32.0),
    ("GA", -39.0), ("CG", -14.0), ("GC", -33.0), ("GG", -20.0)];

const LETTERS: [u8; 4] = *b"ACGT";
fn comp(c: u8) -> u8 { match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' } }

fn lookup<T: Copy>(src: &[(&str, T)], a: u8, b: u8) -> T {
    let k = [a, b];
    let r = [comp(b), comp(a)];
    src.iter().find(|x| x.0.as_bytes() == k).or_else(|| src.iter().find(|x| x.0.as_bytes() == r)).unwrap().1
}

/// Base → 0…3 (A, C, G, T), 4 — N; −1 — a character without parameters.
pub(crate) const CODES: [i8; 256] = {
    let mut t = [-1i8; 256];
    let s = *b"ACGTN";
    let mut i = 0;
    while i < 5 { t[s[i] as usize] = i as i8; t[(s[i] | 0x20) as usize] = i as i8; i += 1; }
    t
};

/// A 5×5 table (index a·5 + b), N is the mean.
pub struct Table { pub dh: [f64; 25], pub ds: [f64; 25], pub dg: [f64; 25] }

fn table(src: &Src) -> Table {
    let mut m = [[st(0.0, 0.0, 0.0); 5]; 5];
    for i in 0..4 { for j in 0..4 { m[i][j] = lookup(src, LETTERS[i], LETTERS[j]); } }
    let mean = |steps: &[Step]| -> Step {
        let k = steps.len() as f64;
        Step { dh: steps.iter().fold(0.0, |a, s| a + s.dh) / k, ds: steps.iter().fold(0.0, |a, s| a + s.ds) / k, dg: steps.iter().fold(0.0, |a, s| a + s.dg) / k }
    };
    for i in 0..4 {
        m[i][4] = mean(&(0..4).map(|j| m[i][j]).collect::<Vec<_>>());
        m[4][i] = mean(&(0..4).map(|j| m[j][i]).collect::<Vec<_>>());
    }
    m[4][4] = mean(&(0..4).flat_map(|i| (0..4).map(move |j| (i, j))).map(|(i, j)| m[i][j]).collect::<Vec<_>>());
    let mut t = Table { dh: [0.0; 25], ds: [0.0; 25], dg: [0.0; 25] };
    for i in 0..5 { for j in 0..5 { t.dh[i * 5 + j] = m[i][j].dh; t.ds[i * 5 + j] = m[i][j].ds; t.dg[i * 5 + j] = m[i][j].dg; } }
    t
}

fn cp() -> &'static [f64; 25] {
    static T: OnceLock<[f64; 25]> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0.0; 25];
        for i in 0..4 { for j in 0..4 { t[i * 5 + j] = lookup(&HEAT_CAPACITY_2025, LETTERS[i], LETTERS[j]); } }
        for i in 0..4 {
            t[i * 5 + 4] = (0..4).map(|j| t[i * 5 + j]).fold(0.0, |a, b| a + b) / 4.0;
            t[4 * 5 + i] = (0..4).map(|j| t[j * 5 + i]).fold(0.0, |a, b| a + b) / 4.0;
        }
        t[24] = (0..4).flat_map(|i| (0..4).map(move |j| (i, j))).map(|(i, j)| t[i * 5 + j]).fold(0.0, |a, b| a + b) / 16.0;
        t
    })
}

pub fn t1998() -> &'static Table { static T: OnceLock<Table> = OnceLock::new(); T.get_or_init(|| table(&UNIFIED_1998)) }
pub fn t2004() -> &'static Table { static T: OnceLock<Table> = OnceLock::new(); T.get_or_init(|| table(&HICKS_2004)) }
pub fn t1986() -> &'static Table { static T: OnceLock<Table> = OnceLock::new(); T.get_or_init(|| table(&BRESLAUER_1986)) }
pub fn t_mg() -> &'static Table { static T: OnceLock<Table> = OnceLock::new(); T.get_or_init(|| table(&HUGUET_2017)) }

/// Self-complementary sequence: even length and a match with the reverse complement (N only with N).
pub fn is_symmetric(s: &[u8]) -> bool {
    let n = s.len();
    if n % 2 != 0 { return false; }
    for i in 0..n / 2 {
        let (a, b) = (CODES[s[i] as usize], CODES[s[n - 1 - i] as usize]);
        if a < 0 || b < 0 { return false; }
        if a == 4 || b == 4 { if a != b { return false; } } else if a + b != 3 { return false; }
    }
    true
}

/// Mg²⁺ as a Na⁺ equivalent (von Ahsen 2001): 120·√([Mg²⁺] − [dNTP]), mM.
pub fn divalent_to_monovalent(divalent: f64, dntp: f64) -> f64 {
    if !(divalent > 0.0 && divalent > dntp) { return 0.0; }
    120.0 * (divalent - dntp).sqrt()
}

/// All variants of an oligonucleotide with degenerate positions. Every position is expanded over its own IUPAC set
/// (R — A/G, B — C/G/T, N — any; IUPAC-IUB 1970, 1985 revision), not only N. None — there are no degenerate positions,
/// there are more variants than `MAX_EXPANSIONS`, or the sequence is longer than `MAX_NN_LENGTH`.
/// Enumeration order: the first degenerate position changes fastest, letters in ACGT order; for N this is the former
/// order, so the sums over variants (both Tm and ΔG) for sequences of A, C, G, T, N match the former ones bit for bit.
fn expansions(raw: &[u8]) -> Option<Vec<Vec<u8>>> { expansions_in(raw, Some(MAX_NN_LENGTH)) }

fn expansions_in(raw: &[u8], max_len: Option<usize>) -> Option<Vec<Vec<u8>>> {
    if let Some(limit) = max_len { if raw.len() > limit { return None; } }
    let mask = crate::model::dna::iupac_mask();
    let mut at: Vec<(usize, Vec<u8>)> = vec![];
    let mut total = 1usize;
    for (i, &b) in raw.iter().enumerate() {
        let m = mask[b as usize];
        if m.count_ones() < 2 { continue; }
        let set: Vec<u8> = (0..4).filter(|&k| m >> k & 1 == 1).map(|k| LETTERS[k]).collect();
        total *= set.len();
        if total > MAX_EXPANSIONS { return None; }
        at.push((i, set));
    }
    if at.is_empty() { return None; }
    let mut out = Vec::with_capacity(total);
    let mut s = raw.to_vec();
    for v in 0..total {
        let mut rest = v;
        for (i, set) in &at { s[*i] = set[rest % set.len()]; rest /= set.len(); }
        out.push(s.clone());
    }
    Some(out)
}

/// The G/C share that an IUPAC letter contributes to a sequence: the smallest, the mean over its own set and the
/// largest (S — 1, W — 0, N, R, Y, K, M — 0.5, B and V — 2/3, D and H — 1/3; the sets are IUPAC-IUB,
/// Cornish-Bowden 1985). None — not an IUPAC letter.
fn gc_share(b: u8) -> Option<(f64, f64, f64)> {
    let m = crate::model::dna::iupac_mask()[b as usize];
    if m == 0 { return None; }
    let gc = (((m >> 1) & 1) + ((m >> 2) & 1)) as u32;
    let total = m.count_ones();
    Some((if gc == total { 1.0 } else { 0.0 }, gc as f64 / total as f64, if gc > 0 { 1.0 } else { 0.0 }))
}

/// There is at least one degenerate letter (a set of two or more bases).
pub fn is_degenerate(raw: &[u8]) -> bool {
    let mask = crate::model::dna::iupac_mask();
    raw.iter().any(|&b| mask[b as usize].count_ones() > 1)
}

/// Tm of the duplex of the oligonucleotide with its complementary template, °C; None — empty or invalid characters.
/// With degenerate positions — the mean over all variants (`expansions`); if there are too many variants, N is counted
/// as an averaged step, while for the other IUPAC codes there is no answer (None). Longer than `MAX_NN_LENGTH` — the
/// Bolton–McCarthy formula from the expected GC share: it is linear in the GC share, so this is exactly the mean over
/// all variants, without enumeration (acceptance set, §3.9: previously any letter from R…V gave None, and N went as A/T).
pub fn tm(raw: &[u8], c: &TmConditions) -> Option<f64> {
    let p = crate::policy::get();
    let nn = p.tm_long_seq == crate::policy::TmLongSeq::NearestNeighbor;
    if raw.len() > MAX_NN_LENGTH && !nn {
        let mut gc = 0.0;
        for &b in raw { gc += gc_share(b)?.1; }
        return Some(bolton_mccarthy(raw.len(), gc, c));
    }
    if p.tm_degenerate == crate::policy::TmDegenerate::DropDegenerate {
        // The default Biopython protocol: a letter that is not A, C, G or T is removed from the sequence.
        let plain: Vec<u8> = raw.iter().copied().filter(|&b| (0..4).contains(&CODES[b as usize])).collect();
        if plain.is_empty() { return None; }
        if plain.len() > MAX_NN_LENGTH && !nn {
            let mut gc = 0.0;
            for &b in &plain { gc += gc_share(b)?.1; }
            return Some(bolton_mccarthy(plain.len(), gc, c));
        }
        return concrete_tm(&plain, c);
    }
    if p.tm_degenerate == crate::policy::TmDegenerate::IgnoreSteps { return concrete_tm(raw, c); }
    if let Some(all) = expansions_in(raw, if nn { None } else { Some(MAX_NN_LENGTH) }) {
        let mut sum = 0.0;
        for s in &all { sum += concrete_tm(s, c)?; }
        return Some(sum / all.len() as f64);
    }
    concrete_tm(raw, c)
}

/// Tm of a set of oligonucleotides under the same conditions (`thermo.tmBatch`): one call instead of a call for every
/// sequence — for the primer table and for a fair speed measurement (review, section E). Every answer is the same as
/// the one from `tm`, and the order of the answers follows the input. Computed in parallel: `tm` changes nothing outside itself.
pub fn tm_batch(seqs: &[Vec<u8>], c: &TmConditions) -> Vec<Option<f64>> {
    crate::par::map(seqs, |s| tm(s, c))
}

/// The smallest and the largest Tm over the variants of the degenerate positions. Without degenerate letters — [Tm, Tm];
/// longer than `MAX_NN_LENGTH` — the Bolton–McCarthy formula at the extreme GC shares (every degenerate letter takes the
/// smallest or the largest share of its own set). None — an input error, or more variants than `MAX_EXPANSIONS`
/// for a short sequence.
pub fn tm_range(raw: &[u8], c: &TmConditions) -> Option<(f64, f64)> {
    if raw.is_empty() { return None; }
    let p = crate::policy::get();
    let nn = p.tm_long_seq == crate::policy::TmLongSeq::NearestNeighbor;
    if raw.len() > MAX_NN_LENGTH && !nn {
        let (mut lo, mut hi) = (0.0, 0.0);
        for &b in raw { let s = gc_share(b)?; lo += s.0; hi += s.2; }
        return Some((bolton_mccarthy(raw.len(), lo, c), bolton_mccarthy(raw.len(), hi, c)));
    }
    if p.tm_degenerate == crate::policy::TmDegenerate::DropDegenerate { return tm(raw, c).map(|t| (t, t)); }
    let Some(all) = expansions_in(raw, if nn { None } else { Some(MAX_NN_LENGTH) }) else {
        return if is_degenerate(raw) { None } else { concrete_tm(raw, c).map(|t| (t, t)) };
    };
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for s in &all { let t = concrete_tm(s, c)?; lo = lo.min(t); hi = hi.max(t); }
    Some((lo, hi))
}

fn concrete_tm(raw: &[u8], c: &TmConditions) -> Option<f64> {
    let n = raw.len();
    if n == 0 { return None; }
    let policy = crate::policy::get();
    // The Biopython protocol: a step with a degenerate letter contributes nothing, and no terminal correction is charged on it.
    // Then any IUPAC letter will do, not only N, so the base code is taken from the mask.
    let skip = policy.tm_degenerate == crate::policy::TmDegenerate::IgnoreSteps;
    let im = crate::model::dna::iupac_mask();
    let code = |b: u8| -> i32 {
        if !skip { return CODES[b as usize] as i32; }
        let m = im[b as usize];
        match m.count_ones() { 0 => -1, 1 => m.trailing_zeros() as i32, _ => 4 }
    };
    let free_mg = (c.divalent_mm - c.dntp_mm) / 1000.0;
    let mg = c.magnesium_model && free_mg > 0.0;
    let table = if mg { t_mg() } else if c.method == TmMethod::Breslauer1986 { t1986() } else if c.method == TmMethod::Santalucia2004 { t2004() } else { t1998() };
    let mg_salt = if mg { 1000.0 * free_mg.ln() / 298.15 } else { 0.0 };
    let (mut dh, mut ds, mut dcp) = (0.0f64, 0.0f64, 0.0f64);
    let mut prev = code(raw[0]);
    if prev < 0 { return None; }
    let gc_share = |k: i32| if k == 1 || k == 2 { 1.0 } else if k == 4 { 0.5 } else { 0.0 };
    let mut gc_count = gc_share(prev);
    let first = prev;
    let cpt = cp();
    for &b in &raw[1..] {
        let k = code(b);
        if k < 0 { return None; }
        gc_count += gc_share(k);
        if !(skip && (prev == 4 || k == 4)) {
            let ix = (prev * 5 + k) as usize;
            dh += table.dh[ix]; ds += table.ds[ix]; dcp += cpt[ix];
            if mg { ds += table.dg[ix] * mg_salt; }
        }
        prev = k;
    }
    let last = prev;
    if n > MAX_NN_LENGTH && policy.tm_long_seq == crate::policy::TmLongSeq::BoltonMccarthy { return Some(long_seq_tm(raw, c)); }
    let symmetric = is_symmetric(raw);
    let at = |k: i32| if k == 0 || k == 3 { 1.0 } else if k == 4 { 0.5 } else { 0.0 };
    if mg {
        for end in [first, last] {
            if skip && end == 4 { continue; }
            let w = at(end);
            dh += HUGUET_END_AT.0 * w + HUGUET_END_GC.0 * (1.0 - w); ds += HUGUET_END_AT.1 * w + HUGUET_END_GC.1 * (1.0 - w);
        }
        if symmetric { ds -= 1.4; }
    } else {
        match c.method {
            TmMethod::Santalucia1998 => {
                for end in [first, last] { if skip && end == 4 { continue; } let w = at(end); dh += 2.3 * w + 0.1 * (1.0 - w); ds += 4.1 * w - 2.8 * (1.0 - w); }
                if symmetric { ds -= 1.4; }
            }
            TmMethod::Santalucia2004 => {
                dh += 0.2; ds -= 5.7;
                for end in [first, last] { if skip && end == 4 { continue; } let w = at(end); dh += 2.2 * w; ds += 6.9 * w; }
                if symmetric { ds -= 1.4; }
            }
            TmMethod::Breslauer1986 => {
                ds -= 10.8;
                if symmetric { ds -= 400.0 / 298.15; }
            }
        }
    }
    let na_eq = (c.monovalent_mm + divalent_to_monovalent(c.divalent_mm, c.dntp_mm)) / 1000.0;
    if !mg && c.salt == SaltCorrection::Santalucia { ds += 0.368 * (n - 1) as f64 * na_eq.ln(); }
    let reference_k = if mg { 298.15 } else { REFERENCE_K };
    let ct = c.oligo_nm * 1e-9 / if symmetric { 1.0 } else { 4.0 };
    let mut tm = dh * 1000.0 / (ds + GAS_CONSTANT * ct.ln()) - ZERO_C;
    if c.heat_capacity {
        let mut t = tm + ZERO_C;
        for _ in 0..50 {
            if !(t > 0.0) { break; }
            let next = (dh * 1000.0 + dcp * (t - reference_k)) / (ds + dcp * (t / reference_k).ln() + GAS_CONSTANT * ct.ln());
            if (next - t).abs() < 1e-9 { t = next; break; }
            t = next;
        }
        if t.is_finite() && t > 0.0 { tm = t - ZERO_C; }
    }
    let gc = gc_count / n as f64;
    if !mg {
        match c.salt {
            SaltCorrection::Santalucia => {}
            SaltCorrection::Schildkraut => tm += 16.6 * na_eq.log10(),
            SaltCorrection::Owczarzy => tm = owczarzy(tm, gc, n, c),
        }
    }
    Some(tm - c.dmso_factor * c.dmso_percent + (0.453 * gc - 2.88) * c.formamide_m)
}

fn owczarzy(tm1m: f64, gc: f64, n: usize, c: &TmConditions) -> f64 {
    let mon = c.monovalent_mm / 1000.0;
    let mg = (c.divalent_mm - c.dntp_mm).max(0.0) / 1000.0;
    let inv = 1.0 / (tm1m + ZERO_C);
    let mono = || -> f64 {
        if !(mon > 0.0) { return inv; }
        let l = mon.ln();
        inv + (4.29 * gc - 3.95) * 1e-5 * l + 9.40e-6 * l * l
    };
    if !(mg > 0.0) { return 1.0 / mono() - ZERO_C; }
    let ratio = if mon > 0.0 { mg.sqrt() / mon } else { f64::INFINITY };
    if ratio < 0.22 { return 1.0 / mono() - ZERO_C; }
    let (mut a, mut d, mut g) = (3.92e-5, 1.42e-5, 8.31e-5);
    let (b, cc, e, f) = (-9.11e-6, 6.26e-5, -4.82e-4, 5.25e-4);
    if ratio < 6.0 {
        let l = mon.ln();
        a *= 0.843 - 0.352 * mon.sqrt() * l;
        d *= 1.279 - 4.03e-3 * l - 8.03e-3 * l * l;
        g *= 0.486 - 0.258 * l + 5.25e-3 * l * l * l;
    }
    let lm = mg.ln();
    let inv_tm = inv + a + b * lm + gc * (cc + d * lm) + (e + f * lm + g * lm * lm) / (2.0 * (n as f64 - 1.0));
    1.0 / inv_tm - ZERO_C
}

/// Long sequences: Tm = 81.5 + 16.6·lg[Na⁺] + 0.41·%GC − 600/N (Bolton & McCarthy 1962; Sambrook).
/// A degenerate letter contributes its expected share to GC (`gc_share`: N — one half), other characters — zero.
pub fn long_seq_tm(s: &[u8], c: &TmConditions) -> f64 {
    let gc: f64 = s.iter().map(|&b| gc_share(b).map_or(0.0, |x| x.1)).sum();
    bolton_mccarthy(s.len(), gc, c)
}

/// The Bolton–McCarthy formula for `n` bases, of which `gc` (possibly fractional) are G or C.
fn bolton_mccarthy(n: usize, gc: f64, c: &TmConditions) -> f64 {
    let n = n as f64;
    let na = (c.monovalent_mm + divalent_to_monovalent(c.divalent_mm, c.dntp_mm)) / 1000.0;
    81.5 - c.dmso_factor * c.dmso_percent + (0.453 * gc / n - 2.88) * c.formamide_m + 16.6 * na.log10() + 41.0 * gc / n - 600.0 / n
}

fn round6(x: f64) -> f64 { (x * 1e6).round() / 1e6 }

/// Duplex stability at 37 °C (SantaLucia 1998): −ΔG, kcal/mol.
pub fn dg(raw: &[u8]) -> Option<f64> {
    if let Some(all) = expansions(raw) {
        let mut sum = 0.0;
        for s in &all { sum += concrete_dg(s)?; }
        return Some(round6(sum / all.len() as f64));
    }
    concrete_dg(raw)
}

pub fn dg_range(raw: &[u8]) -> Option<(f64, f64)> {
    let all = expansions(raw)?;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for s in &all { let g = concrete_dg(s)?; lo = lo.min(g); hi = hi.max(g); }
    Some((lo, hi))
}

fn concrete_dg(raw: &[u8]) -> Option<f64> {
    if raw.is_empty() { return None; }
    let mut prev = CODES[raw[0] as usize] as i32;
    if prev < 0 { return None; }
    let init = |k: i32| if k == 1 || k == 2 { 0.98 } else if k == 4 { 1.005 } else { 1.03 };
    let t = t1998();
    let mut g = init(prev);
    for &b in &raw[1..] {
        let k = CODES[b as usize] as i32;
        if k < 0 { return None; }
        g += t.dg[(prev * 5 + k) as usize];
        prev = k;
    }
    g += init(prev);
    if is_symmetric(raw) { g += 0.43; }
    Some(-(g * 1e6).round() / 1e6)
}

/// Stability of the 3' end: −ΔG of the last `bases` bases.
pub fn end_stability(s: &[u8], bases: usize) -> Option<f64> { dg(&s[s.len().saturating_sub(bases)..]) }

// MARK: Oligonucleotide complementarity

/// The best alignment of one strand with the reverse complement of the other (Primer3 scale: match +1, mismatch −1,
/// a single gap −2). Degenerate IUPAC codes are compared by masks (see `encode`). In END mode a negative score is by
/// default clamped to zero, as in libprimer3; `dpalEndScore = raw` returns it as it is, the way the separate
/// `ntdpal -e` binary prints it.
pub mod dpal {

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum Mode { Local, GlobalEnd }

    const MATCH: i32 = 100;
    /// The score of a position with a degenerate code in the libprimer3 protocol (`PRIMER_LIBERAL_BASE`): −0.25.
    const AMBIGUOUS: i32 = -25;
    const MISMATCH: i32 = -100;
    const GAP: i32 = -200;
    const UNREACHABLE: i32 = i32::MIN / 4;

    /// A base as a mask of the allowed IUPAC letters (one bit for A, C, G, T). A pair counts as paired if the masks
    /// intersect, that is, if in at least one variant of the expansion of the degenerate codes the bases are
    /// complementary. For a degenerate primer this is the right answer: the mixture contains molecules with a fitting
    /// letter, and the structure forms on them. Previously any degenerate code was reduced to N and received half a
    /// point, so R and Y in the same position gave one and the same score, which does not lie inside the range of the
    /// expansion.
    fn encode(s: &[u8]) -> Option<Vec<u8>> {
        let mask = crate::model::dna::iupac_mask();
        s.iter().map(|&b| { let m = mask[b as usize]; if m == 0 { None } else { Some(m) } }).collect()
    }
    /// Reverse complement of the masks: bits A↔T, C↔G.
    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&m| {
            let mut out = 0u8;
            for (bit, comp) in [(0usize, 3usize), (1, 2), (2, 1), (3, 0)] { if m & (1 << bit) != 0 { out |= 1 << comp; } }
            out
        }).collect()
    }

    pub fn align(x: &[u8], y: &[u8], mode: Mode) -> f64 {
        let (Some(a), Some(b)) = (encode(x), encode(y)) else { return 0.0 };
        if a.is_empty() || b.is_empty() { return 0.0; }
        let r = best(&a, &b);
        (if mode == Mode::Local { r.0 } else { r.1 }) as f64 / 100.0
    }

    pub(crate) fn best(a: &[u8], b: &[u8]) -> (i32, i32) {
        let (n, m) = (a.len(), b.len());
        let w = m + 2;
        let mut buf = vec![UNREACHABLE; w * 6];
        let (mut l0, mut l1, mut l2, mut e0, mut e1, mut e2) = (0, w, 2 * w, 3 * w, 4 * w, 5 * w);
        let policy = crate::policy::get();
        let penalize = policy.dpal_degenerate == crate::policy::DpalDegenerate::PenalizeN;
        let clamp = policy.dpal_end_score == crate::policy::DpalEndScore::Clamped;
        let (mut best_local, mut best_end) = (0i32, if clamp { 0i32 } else { UNREACHABLE });
        for i in 0..n {
            let ai = a[i];
            for j in 0..m {
                let bj = b[j];
                let s = if penalize && (ai.count_ones() > 1 || bj.count_ones() > 1) { AMBIGUOUS }
                    else if ai & bj != 0 { MATCH } else { MISMATCH };
                let lf = 0.max(buf[l1 + j + 1].max((buf[l0 + j + 1] + GAP).max(buf[l1 + j] + GAP)));
                let lv = lf + s;
                buf[l2 + j + 2] = lv;
                if lv > best_local { best_local = lv; }
                let mut ef = buf[e1 + j + 1].max((buf[e0 + j + 1] + GAP).max(buf[e1 + j] + GAP));
                if i == 0 || j == 0 { ef = ef.max(0); }
                buf[e2 + j + 2] = if ef < UNREACHABLE / 2 { UNREACHABLE } else { ef + s };
            }
            if i == n - 1 { for j in 0..m { if buf[e2 + j + 2] > best_end { best_end = buf[e2 + j + 2]; } } }
            (l0, l1, l2) = (l1, l2, l0);
            (e0, e1, e2) = (e1, e2, e0);
        }
        if best_end < UNREACHABLE / 2 { best_end = 0; }
        (best_local, best_end)
    }

    pub fn self_complementarity(s: &[u8]) -> (f64, f64) {
        let Some(a) = encode(s) else { return (0.0, 0.0) };
        if a.is_empty() { return (0.0, 0.0); }
        let r = best(&a, &rc(&a));
        (r.0 as f64 / 100.0, r.1 as f64 / 100.0)
    }

    pub fn pair_complementarity(left: &[u8], right: &[u8]) -> (f64, f64) {
        let (Some(l), Some(r)) = (encode(left), encode(right)) else { return (0.0, 0.0) };
        if l.is_empty() || r.is_empty() { return (0.0, 0.0); }
        let lr = best(&l, &rc(&r));
        let rl = best(&r, &rc(&l));
        (lr.0 as f64 / 100.0, lr.1.max(rl.1) as f64 / 100.0)
    }
}
