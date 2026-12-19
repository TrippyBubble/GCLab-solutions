//! RNAFold: the secondary structure of RNA and DNA with branching, by minimum free energy (Zuker & Stiegler 1981;
//! suboptimal structures — Wuchty et al. 1999; the loop model — Mathews et al. 1999, 2004). The numbers of the
//! Turner 2004 set are the published parameters of the Nearest Neighbor Database (NNDB; Turner & Mathews 2010,
//! Nucleic Acids Research 38:D280), checked value by value against the parameter tables published there.
//!
//! The model of the RNA set is the same as that of RNAfold -d2 (helix ends on both sides, no coaxial stacking), which
//! is why the multibranch loop term per helix is the one for such a model: −0.9, not the −0.6 from miscloop.dat
//! (see `Multibranch`).

use crate::fold::{self, BasePair};
use crate::fold_params as fp;
use crate::rnafold_tables as t;
use crate::thermo::{divalent_to_monovalent, t2004, TmConditions, GAS_CONSTANT};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::sync::OnceLock;

pub const DEFAULT_MAX_LENGTH: i64 = 1000;
pub const MIN_HAIRPIN: usize = 3;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum Alphabet { #[default] #[serde(rename = "RNA")] Rna, #[serde(rename = "DNA")] Dna }

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Multibranch { pub closing: f64, pub per_branch: f64, pub per_unpaired: f64 }

impl Multibranch {
    /// The multibranch loop of the Turner 2004 set for a model without coaxial stacking: 9.3 per loop, −0.9 per
    /// helix, 0 per unpaired base (Mathews et al. 2004, PNAS 101:7287; the same numbers are in ViennaRNA's
    /// rna_turner2004.par: MLclosing 9.3, MLintern −0.9, MLbase 0). In RNAstructure's miscloop.dat the per-helix term
    /// is −0.6, but there it acts together with coaxial stacking, which is absent here: with −0.6 the energies of
    /// branched structures differed from RNAfold -d2 by exactly 0.3 per helix of the multibranch loop.
    pub const TURNER2004: Multibranch = Multibranch { closing: 9.3, per_branch: -0.9, per_unpaired: 0.0 };
}

fn inf_vec(n: usize) -> Vec<f64> { vec![f64::INFINITY; n] }

/// A set of energy parameters, ΔG₃₇ in kcal/mol.
/// On input, {"preset": "turner2004"} may be passed instead of the full set.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", from = "ParametersIn")]
pub struct Parameters {
    pub name: String,
    pub alphabet: Alphabet,
    pub source: String,
    pub caveats: Vec<String>,
    pub can_pair: Vec<bool>,
    #[serde(with = "crate::json::f64_table")] pub stack: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub hairpin_init: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub bulge_init: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub internal_init: Vec<f64>,
    #[serde(deserialize_with = "crate::json::f64s::deserialize")] pub extrapolation: f64,
    #[serde(with = "crate::json::f64_table")] pub terminal_penalty: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub triloop_closing: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub bulge_closing: Vec<f64>,
    pub single_bulge_closing: bool,
    #[serde(with = "crate::json::f64_table")] pub hairpin_mismatch: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub internal_mismatch: Vec<f64>,
    #[serde(rename = "internalMismatch1n", with = "crate::json::f64_table")] pub internal_mismatch1n: Vec<f64>,
    #[serde(rename = "internalMismatch23", with = "crate::json::f64_table")] pub internal_mismatch23: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub multi_mismatch: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] pub exterior_mismatch: Vec<f64>,
    #[serde(rename = "dangle5", with = "crate::json::f64_table")] pub dangle5: Vec<f64>,
    #[serde(rename = "dangle3", with = "crate::json::f64_table")] pub dangle3: Vec<f64>,
    #[serde(deserialize_with = "crate::json::f64s::deserialize")] pub asymmetry: f64,
    #[serde(deserialize_with = "crate::json::f64s::deserialize")] pub asymmetry_max: f64,
    pub max_internal_loop: i64,
    pub special_hairpin_total: HashMap<i64, f64>,
    pub special_hairpin_bonus: HashMap<i64, f64>,
    #[serde(rename = "internal1x1", with = "crate::json::f64_table_opt", default)] pub internal1x1: Option<Vec<f64>>,
    #[serde(rename = "internal1x2", with = "crate::json::f64_table_opt", default)] pub internal1x2: Option<Vec<f64>>,
    #[serde(rename = "internal2x2", with = "crate::json::f64_table_opt", default)] pub internal2x2: Option<Vec<f64>>,
    #[serde(default)] pub multibranch: Option<Multibranch>,
    /// Why the set was not accepted while parsing the arguments (an unknown name in {"preset": …}). It is not
    /// written out: the binary reply to the bridge has its fields in order, and an extra field would break the
    /// reading of the set.
    #[serde(skip)] pub rejected: Option<String>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum ParametersIn { Preset { preset: String }, Cached { cached: i64 }, Full(Box<ParametersFull>) }

/// Sets passed through the bridge with a number (`cacheId`): the last eight, the oldest one is evicted — the same as
/// in the list on the calling side, so the numbers match.
static SENT: std::sync::Mutex<Vec<(i64, Parameters)>> = std::sync::Mutex::new(Vec::new());

/// The same fields as in Parameters — for reading a full set.
#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct ParametersFull {
    #[serde(default)] cache_id: Option<i64>,
    name: String, alphabet: Alphabet, source: String, caveats: Vec<String>, can_pair: Vec<bool>,
    #[serde(with = "crate::json::f64_table")] stack: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] hairpin_init: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] bulge_init: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] internal_init: Vec<f64>,
    #[serde(deserialize_with = "crate::json::f64s::deserialize")] extrapolation: f64,
    #[serde(with = "crate::json::f64_table")] terminal_penalty: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] triloop_closing: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] bulge_closing: Vec<f64>,
    single_bulge_closing: bool,
    #[serde(with = "crate::json::f64_table")] hairpin_mismatch: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] internal_mismatch: Vec<f64>,
    #[serde(rename = "internalMismatch1n", with = "crate::json::f64_table")] internal_mismatch1n: Vec<f64>,
    #[serde(rename = "internalMismatch23", with = "crate::json::f64_table")] internal_mismatch23: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] multi_mismatch: Vec<f64>,
    #[serde(with = "crate::json::f64_table")] exterior_mismatch: Vec<f64>,
    #[serde(rename = "dangle5", with = "crate::json::f64_table")] dangle5: Vec<f64>,
    #[serde(rename = "dangle3", with = "crate::json::f64_table")] dangle3: Vec<f64>,
    #[serde(deserialize_with = "crate::json::f64s::deserialize")] asymmetry: f64,
    #[serde(deserialize_with = "crate::json::f64s::deserialize")] asymmetry_max: f64,
    max_internal_loop: i64,
    #[serde(deserialize_with = "int_key_map")] special_hairpin_total: HashMap<i64, f64>,
    #[serde(deserialize_with = "int_key_map")] special_hairpin_bonus: HashMap<i64, f64>,
    #[serde(rename = "internal1x1", with = "crate::json::f64_table_opt", default)] internal1x1: Option<Vec<f64>>,
    #[serde(rename = "internal1x2", with = "crate::json::f64_table_opt", default)] internal1x2: Option<Vec<f64>>,
    #[serde(rename = "internal2x2", with = "crate::json::f64_table_opt", default)] internal2x2: Option<Vec<f64>>,
    #[serde(default)] multibranch: Option<Multibranch>,
}

/// A dictionary whose integer keys are written as strings (that is how the encoder on the calling side writes it).
fn int_key_map<'de, D: serde::Deserializer<'de>>(d: D) -> Result<HashMap<i64, f64>, D::Error> {
    #[derive(Deserialize)]
    struct F(#[serde(deserialize_with = "crate::json::f64s::deserialize")] f64);
    let raw: HashMap<String, F> = HashMap::deserialize(d)?;
    raw.into_iter().map(|(k, v)| k.parse::<i64>().map(|k| (k, v.0)).map_err(serde::de::Error::custom)).collect()
}

/// Names of the sets that the core knows by itself ({"preset": name}).
pub const PRESETS: [&str; 1] = ["turner2004"];

impl From<ParametersIn> for Parameters {
    // An unknown set name is not a bridge error but the former invalidParameters outcome, with the explanation
    // inside it (`rejected` → `Outcome::InvalidParameters.reason`): the calling layer crashes the process on any core
    // error in rnafold.fold and rnafold.energy, so the shape of the answer stays as it was.
    fn from(p: ParametersIn) -> Self {
        match p {
            ParametersIn::Preset { preset } => {
                if preset != PRESETS[0] {
                    let why = format!("unknown parameter set “{preset}”; known sets: “{}” (the DNA set is given by the method rnafold.dnaSantaLucia2004)", PRESETS.join("”, “"));
                    return Parameters { name: format!("unknown set {preset}"), stack: vec![], rejected: Some(why), ..Parameters::default() };
                }
                turner2004().clone()
            }
            ParametersIn::Cached { cached } => {
                let sent = SENT.lock().unwrap_or_else(|e| e.into_inner());
                sent.iter().find(|x| x.0 == cached).map(|x| x.1.clone())
                    .unwrap_or_else(|| Parameters { name: format!("set {cached} not found"), stack: vec![],
                        rejected: Some(format!("parameter set number {cached} was never sent to the core (or the core restarted): send the whole set")),
                        ..Parameters::default() })
            }
            ParametersIn::Full(f) => { let f = *f; let cache_id = f.cache_id; let p = Parameters {
                name: f.name, alphabet: f.alphabet, source: f.source, caveats: f.caveats, can_pair: f.can_pair, stack: f.stack,
                hairpin_init: f.hairpin_init, bulge_init: f.bulge_init, internal_init: f.internal_init, extrapolation: f.extrapolation,
                terminal_penalty: f.terminal_penalty, triloop_closing: f.triloop_closing, bulge_closing: f.bulge_closing,
                single_bulge_closing: f.single_bulge_closing, hairpin_mismatch: f.hairpin_mismatch, internal_mismatch: f.internal_mismatch,
                internal_mismatch1n: f.internal_mismatch1n, internal_mismatch23: f.internal_mismatch23, multi_mismatch: f.multi_mismatch,
                exterior_mismatch: f.exterior_mismatch, dangle5: f.dangle5, dangle3: f.dangle3, asymmetry: f.asymmetry,
                asymmetry_max: f.asymmetry_max, max_internal_loop: f.max_internal_loop, special_hairpin_total: f.special_hairpin_total,
                special_hairpin_bonus: f.special_hairpin_bonus, internal1x1: f.internal1x1, internal1x2: f.internal1x2,
                internal2x2: f.internal2x2, multibranch: f.multibranch, rejected: None };
                if let Some(id) = cache_id {
                    let mut sent = SENT.lock().unwrap_or_else(|e| e.into_inner());
                    sent.push((id, p.clone()));
                    if sent.len() > 8 { sent.remove(0); }
                }
                p }
        }
    }
}

impl Default for Parameters {
    fn default() -> Self {
        Parameters {
            name: String::new(), alphabet: Alphabet::Rna, source: String::new(), caveats: vec![], can_pair: vec![false; 16],
            stack: inf_vec(256), hairpin_init: inf_vec(2), bulge_init: inf_vec(2), internal_init: inf_vec(2), extrapolation: 0.0,
            terminal_penalty: vec![0.0; 16], triloop_closing: vec![0.0; 16], bulge_closing: vec![0.0; 16], single_bulge_closing: false,
            hairpin_mismatch: vec![0.0; 256], internal_mismatch: vec![0.0; 256], internal_mismatch1n: vec![0.0; 256],
            internal_mismatch23: vec![0.0; 256], multi_mismatch: vec![0.0; 256], exterior_mismatch: vec![0.0; 256],
            dangle5: vec![0.0; 64], dangle3: vec![0.0; 64], asymmetry: 0.0, asymmetry_max: f64::INFINITY, max_internal_loop: 30,
            special_hairpin_total: HashMap::new(), special_hairpin_bonus: HashMap::new(), internal1x1: None, internal1x2: None,
            internal2x2: None, multibranch: None, rejected: None,
        }
    }
}

impl Parameters {
    pub fn is_complete(&self) -> bool { self.caveats.is_empty() }
    pub fn is_valid(&self) -> bool {
        if self.rejected.is_some() { return false; }
        for q in [&self.stack, &self.hairpin_mismatch, &self.internal_mismatch, &self.internal_mismatch1n, &self.internal_mismatch23, &self.multi_mismatch, &self.exterior_mismatch] {
            if q.len() != 256 { return false; }
        }
        if self.can_pair.len() != 16 || self.terminal_penalty.len() != 16 || self.triloop_closing.len() != 16 || self.bulge_closing.len() != 16 { return false; }
        if self.dangle5.len() != 64 || self.dangle3.len() != 64 { return false; }
        if self.hairpin_init.len() < 2 || self.bulge_init.len() < 2 || self.internal_init.len() < 2 || self.max_internal_loop < 0 { return false; }
        if self.internal1x1.as_ref().is_some_and(|t| t.len() != 4096) { return false; }
        if self.internal1x2.as_ref().is_some_and(|t| t.len() != 16384) { return false; }
        if self.internal2x2.as_ref().is_some_and(|t| t.len() != 65536) { return false; }
        true
    }
}

/// Missing fields are taken from `Default`: {} means a length limit of 1000 and up to 100 suboptimal structures.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct Options { pub max_length: i64, pub energy_window: Option<f64>, pub max_suboptimal: i64 }
impl Default for Options { fn default() -> Self { Options { max_length: DEFAULT_MAX_LENGTH, energy_window: None, max_suboptimal: 100 } } }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Structure { #[serde(rename = "dG37")] pub dg37: f64, pub pairs: Vec<BasePair>, pub dot_bracket: String }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Folded {
    pub length: i64,
    pub alphabet: Alphabet,
    pub parameter_set: String,
    pub caveats: Vec<String>,
    pub mfe: Structure,
    pub suboptimal: Vec<Structure>,
    pub suboptimal_truncated: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Outcome {
    #[serde(rename = "folded")] Folded { #[serde(rename = "_0")] f: Folded },
    #[serde(rename = "tooLong")] TooLong { length: i64, limit: i64 },
    #[serde(rename = "cancelled")] Cancelled {},
    #[serde(rename = "alphabetMismatch")] AlphabetMismatch {},
    /// `reason` — why the set was not accepted: an unknown name, the number of a set the core has not seen, or
    /// tables of the wrong size.
    #[serde(rename = "invalidParameters")] InvalidParameters { #[serde(default, skip_serializing_if = "Option::is_none")] reason: Option<String> },
}

pub fn working_memory_bytes(length: i64) -> i64 { 24 * length * length }

pub fn fold(bases: &[u8], params: &Parameters, options: &Options, progress: &mut dyn FnMut(f64) -> bool) -> Outcome {
    if !params.is_valid() {
        // Every unusable set has a reason (acceptance set, §5.3: a set given by number had none). The calling layer
        // reads only the outcome itself from the binary reply, and the tail with the reason does not disturb it.
        let reason = params.rejected.clone().unwrap_or_else(|| "the set’s tables have wrong sizes: the calculation did not start".into());
        return Outcome::InvalidParameters { reason: Some(reason) };
    }
    if !accepts(bases, params) { return Outcome::AlphabetMismatch {}; }
    let n = bases.len();
    if n as i64 > options.max_length { return Outcome::TooLong { length: n as i64, limit: options.max_length }; }
    let model = Model::new(&fold::encode(bases), params);
    let wanted = if options.energy_window.is_none() { 0 } else { options.max_suboptimal.max(0) as usize };
    let Some(raw) = run(&model, options.energy_window, wanted + 1, progress) else { return Outcome::Cancelled {} };
    let structure = |energy: f64, pairs: &[BasePair]| -> Structure {
        let mut sorted = pairs.to_vec();
        sorted.sort_by_key(|p| p.first);
        let db = dot_bracket(n as i64, &sorted);
        Structure { dg37: rounded(energy), pairs: sorted, dot_bracket: db }
    };
    let best = structure(raw.energy, &raw.pairs);
    let mut others: Vec<Structure> = raw.others.iter().map(|f| structure(f.energy, &f.pairs)).filter(|s| s.pairs != best.pairs).collect();
    others.sort_by(|a, b| if a.dg37 != b.dg37 { a.dg37.partial_cmp(&b.dg37).unwrap() } else { a.dot_bracket.cmp(&b.dot_bracket) });
    let mut truncated = raw.truncated;
    if others.len() > wanted { others.truncate(wanted); truncated = true; }
    Outcome::Folded { f: Folded { length: n as i64, alphabet: params.alphabet, parameter_set: params.name.clone(), caveats: params.caveats.clone(),
        mfe: best, suboptimal: others, suboptimal_truncated: truncated } }
}

pub fn energy(pairs: &[BasePair], bases: &[u8], params: &Parameters) -> Option<f64> {
    if !params.is_valid() || !accepts(bases, params) { return None; }
    evaluate(pairs, &Model::new(&fold::encode(bases), params)).map(rounded)
}

pub fn dot_bracket(length: i64, pairs: &[BasePair]) -> String {
    let mut out = vec![b'.'; length.max(0) as usize];
    for p in pairs {
        if p.first >= 0 && p.first < length && p.second >= 0 && p.second < length { out[p.first as usize] = b'('; out[p.second as usize] = b')'; }
    }
    String::from_utf8(out).unwrap()
}

pub fn loop_key(letters: &[u8]) -> Option<i64> {
    let mut key = 1i64;
    for c in fold::encode(letters) { if c >= 4 { return None; } key = key * 4 + c as i64; }
    Some(key)
}

fn accepts(bases: &[u8], p: &Parameters) -> bool { p.alphabet != Alphabet::Dna || !bases.iter().any(|&b| b == b'U' || b == b'u') }

fn rounded(e: f64) -> f64 { let r = (e * 1000.0).round() / 1000.0; if r == 0.0 { 0.0 } else { r } }

// MARK: Loop energies

pub struct Model<'a> {
    pub x: Vec<usize>,
    pub n: usize,
    pub params: &'a Parameters,
    hairpin_init: Vec<f64>,
    bulge_init: Vec<f64>,
    internal_init: Vec<f64>,
}

impl<'a> Model<'a> {
    pub fn new(codes: &[u8], params: &'a Parameters) -> Self {
        let n = codes.len();
        Model { x: codes.iter().map(|&c| c as usize).collect(), n, params,
            hairpin_init: Self::extended(&params.hairpin_init, n, params.extrapolation),
            bulge_init: Self::extended(&params.bulge_init, n, params.extrapolation),
            internal_init: Self::extended(&params.internal_init, n, params.extrapolation) }
    }

    fn extended(table: &[f64], n: usize, coefficient: f64) -> Vec<f64> {
        let last = table.len() - 1;
        (0..=n).map(|size| if size <= last { table[size] } else { table[last] + coefficient * (size as f64 / last as f64).ln() }).collect()
    }

    /// The initiation term of an internal loop of `size` unpaired bases, the table already extended to the length
    /// of the chain (`extended`). Past the end of the extension it is impossible, not free.
    pub fn internal_init(&self, size: usize) -> f64 { self.internal_init.get(size).copied().unwrap_or(f64::INFINITY) }

    /// The same for a bulge loop.
    pub fn bulge_init(&self, size: usize) -> f64 { self.bulge_init.get(size).copied().unwrap_or(f64::INFINITY) }

    pub fn pairs(&self, i: usize, j: usize) -> bool {
        let (a, c) = (self.x[i], self.x[j]);
        a < 4 && c < 4 && j as i64 - i as i64 - 1 >= MIN_HAIRPIN as i64 && self.params.can_pair[a * 4 + c]
    }

    #[inline]
    fn mismatch(table: &[f64], a: usize, b: usize, c: usize, d: usize) -> f64 { if b < 4 && d < 4 { table[a * 64 + b * 16 + c * 4 + d] } else { 0.0 } }

    pub fn helix_end(&self, table: &[f64], ia: usize, ic: usize) -> f64 {
        let (a, c) = (self.x[ia], self.x[ic]);
        let mut e = self.params.terminal_penalty[a * 4 + c];
        let has_b = ia + 1 < self.n;
        let has_d = ic >= 1;
        if has_b && has_d {
            let (b, d) = (self.x[ia + 1], self.x[ic - 1]);
            if b < 4 && d < 4 { e += table[a * 64 + b * 16 + c * 4 + d]; }
        } else if has_b {
            let b = self.x[ia + 1];
            if b < 4 { e += self.params.dangle3[a * 16 + c * 4 + b]; }
        } else if has_d {
            let d = self.x[ic - 1];
            if d < 4 { e += self.params.dangle5[a * 16 + c * 4 + d]; }
        }
        e
    }

    pub fn hairpin(&self, i: usize, j: usize) -> f64 {
        let size = j - i - 1;
        if size < MIN_HAIRPIN { return f64::INFINITY; }
        let x = &self.x;
        let p = self.params;
        let mut bonus = 0.0;
        if size <= 6 && !(p.special_hairpin_total.is_empty() && p.special_hairpin_bonus.is_empty()) {
            let (mut key, mut plain) = (1i64, true);
            for k in i..=j { key = key * 4 + x[k] as i64; plain = plain && x[k] < 4; }
            if plain {
                if let Some(&total) = p.special_hairpin_total.get(&key) { return total; }
                if let Some(&extra) = p.special_hairpin_bonus.get(&key) { bonus = extra; }
            }
        }
        let e = self.hairpin_init[size] + bonus;
        if size == 3 { return e + p.triloop_closing[x[i] * 4 + x[j]]; }
        e + Self::mismatch(&p.hairpin_mismatch, x[i], x[i + 1], x[j], x[j - 1])
    }

    fn listed(v: f64) -> f64 { if v.is_nan() { f64::INFINITY } else { v } }

    pub fn two_pair(&self, i: usize, j: usize, p: usize, q: usize) -> f64 {
        let x = &self.x;
        let pr = self.params;
        let (a, c, b, d) = (x[i], x[j], x[p], x[q]);
        let (l1, l2) = (p - i - 1, j - q - 1);
        if l1 == 0 && l2 == 0 { return pr.stack[a * 64 + b * 16 + c * 4 + d]; }
        if l1 == 0 || l2 == 0 {
            let size = l1 + l2;
            let mut e = self.bulge_init[size];
            if size == 1 {
                e += pr.stack[a * 64 + b * 16 + c * 4 + d];
                if !pr.single_bulge_closing { return e; }
            }
            return e + pr.bulge_closing[a * 4 + c] + pr.bulge_closing[d * 4 + b];
        }
        if l1 <= 2 && l2 <= 2 {
            let base = ((a * 4 + c) * 4 + b) * 4 + d;
            if l1 == 1 && l2 == 1 {
                if let Some(t) = &pr.internal1x1 { if x[i + 1] < 4 && x[j - 1] < 4 { return Self::listed(t[(base * 4 + x[i + 1]) * 4 + x[j - 1]]); } }
            } else if l1 == 1 && l2 == 2 {
                if let Some(t) = &pr.internal1x2 { if x[i + 1] < 4 && x[q + 1] < 4 && x[j - 1] < 4 { return Self::listed(t[((base * 4 + x[i + 1]) * 4 + x[q + 1]) * 4 + x[j - 1]]); } }
            } else if l1 == 2 && l2 == 1 {
                if let Some(t) = &pr.internal1x2 {
                    if x[q + 1] < 4 && x[i + 1] < 4 && x[p - 1] < 4 {
                        let flipped = ((d * 4 + b) * 4 + c) * 4 + a;
                        return Self::listed(t[((flipped * 4 + x[q + 1]) * 4 + x[i + 1]) * 4 + x[p - 1]]);
                    }
                }
            } else if let Some(t) = &pr.internal2x2 {
                if x[i + 1] < 4 && x[p - 1] < 4 && x[q + 1] < 4 && x[j - 1] < 4 {
                    return Self::listed(t[(((base * 4 + x[i + 1]) * 4 + x[p - 1]) * 4 + x[q + 1]) * 4 + x[j - 1]]);
                }
            }
        }
        let size = l1 + l2;
        let table = if l1 == 1 || l2 == 1 { &pr.internal_mismatch1n } else if size == 5 { &pr.internal_mismatch23 } else { &pr.internal_mismatch };
        self.internal_init[size] + pr.asymmetry_max.min(pr.asymmetry * (l1 as f64 - l2 as f64).abs())
            + Self::mismatch(table, a, x[i + 1], c, x[j - 1]) + Self::mismatch(table, d, x[q + 1], b, x[p - 1])
    }
}

// MARK: Dynamic programming

pub struct Found { pub energy: f64, pub pairs: Vec<BasePair> }
pub struct Raw { pub energy: f64, pub pairs: Vec<BasePair>, pub others: Vec<Found>, pub truncated: bool }

#[derive(Clone, Copy, PartialEq)]
enum Kind { Exterior, Pair, Multi, Single }
#[derive(Clone, Copy)]
struct Segment { kind: Kind, i: usize, j: usize }
struct Alternative { energy: f64, parts: Vec<Segment>, pair: Option<BasePair> }
struct Partial { pending: Vec<Segment>, energy: f64, tail: i64 }

const TOLERANCE: f64 = 1e-9;
const MAX_PARTIALS: usize = 200_000;

/// Tables for the hot loops: letters as codes 0…4 (4 — not A, C, G or U) and tables with a fifth, zero, row — so that
/// a candidate can be computed without checks. For a pair with letter 4 the value does not matter: such a pair does
/// not form, its cell has vt = ∞, and the candidate drops out by itself. The numbers are copies of the numbers of the
/// set, and the order of addition is the same as in `two_pair`.
struct Hot {
    /// stack[(a·5 + c)·25 + b·5 + d] — the same as Parameters.stack[a·64 + b·16 + c·4 + d].
    stack: Vec<f64>,
    /// bulge_closing[a·5 + c].
    bulge_closing: Vec<f64>,
    /// Terminal mismatches of an internal loop: general, 1×n and 2×3; [a·125 + b·25 + c·5 + d], zero when b or d = 4.
    mismatch: [Vec<f64>; 3],
    /// The asymmetry correction, by |l1 − l2|.
    asymmetry: Vec<f64>,
    /// The halves of the mismatch index of the inner pair (p, q): x[q]·125 + x[q+1]·25 and x[p]·5 + x[p−1].
    q_key: Vec<usize>,
    p_key: Vec<usize>,
    /// The largest loop possible at this length: min(the set's limit, n).
    longest: usize,
    /// The mismatch of the inner pair as a row over q for each of the 25 values of p_key: [t][p_key·n + q], t —
    /// general and 1×n. With p fixed the candidates run over q consecutively, and the term is read consecutively
    /// instead of by a table lookup.
    mismatch_by_q: [Vec<f64>; 2],
    /// The penalty for the closing pair of a bulge loop on the (p, q) side, as a row over q: [x[p]·n + q].
    closing_by_q: Vec<f64>,
    /// Bulge loop initiation, back to front: [longest − size] — so as to run in order of increasing q.
    bulge_reversed: Vec<f64>,
    /// Internal loop initiation + asymmetry: [l1·(longest + 1) + longest − l2], ∞ when l1 + l2 > longest.
    /// It is built while the loop limit is an ordinary one (≤ DENSE_LOOP); otherwise the table would be comparable in
    /// size to the working ones.
    start_reversed: Option<Vec<f64>>,
}

/// Up to which internal loop limit the `start_reversed` table is kept (the core's sets have a limit of 30).
const DENSE_LOOP: usize = 64;
/// How many independent minima the loops over the candidates keep.
const LANES: usize = 4;

impl Hot {
    fn new(m: &Model) -> Hot {
        let (p, x, n) = (m.params, &m.x, m.n);
        let mut stack = vec![0.0; 625];
        let mut bulge_closing = vec![0.0; 25];
        let mut mismatch = [vec![0.0; 625], vec![0.0; 625], vec![0.0; 625]];
        let sources = [&p.internal_mismatch, &p.internal_mismatch1n, &p.internal_mismatch23];
        for a in 0..4 { for c in 0..4 {
            bulge_closing[a * 5 + c] = p.bulge_closing[a * 4 + c];
            for b in 0..4 { for d in 0..4 {
                let from = a * 64 + b * 16 + c * 4 + d;
                stack[(a * 5 + c) * 25 + b * 5 + d] = p.stack[from];
                for t in 0..3 { mismatch[t][a * 125 + b * 25 + c * 5 + d] = sources[t][from]; }
            } }
        } }
        let longest = (p.max_internal_loop.max(0) as usize).min(n);
        let asymmetry: Vec<f64> = (0..=longest).map(|d| p.asymmetry_max.min(p.asymmetry * d as f64)).collect();
        let q_key: Vec<usize> = (0..n).map(|q| x[q] * 125 + if q + 1 < n { x[q + 1] } else { 4 } * 25).collect();
        let p_key: Vec<usize> = (0..n).map(|k| x[k] * 5 + if k >= 1 { x[k - 1] } else { 4 }).collect();
        let by_q = |t: usize| -> Vec<f64> { (0..25 * n).map(|k| mismatch[t][q_key[k % n.max(1)] + k / n.max(1)]).collect() };
        let mismatch_by_q = [by_q(0), by_q(1)];
        let closing_by_q = (0..5 * n).map(|k| bulge_closing[x[k % n.max(1)] * 5 + k / n.max(1)]).collect();
        let bulge_reversed = (0..=longest).map(|k| m.bulge_init[longest - k]).collect();
        let start_reversed = (longest <= DENSE_LOOP).then(|| {
            let width = longest + 1;
            let mut v = inf_vec(width * width);
            for l1 in 0..=longest { for l2 in 0..=longest - l1 {
                v[l1 * width + longest - l2] = m.internal_init[l1 + l2] + asymmetry[l1.abs_diff(l2)];
            } }
            v
        });
        Hot { stack, bulge_closing, mismatch, asymmetry, q_key, p_key, longest, mismatch_by_q, closing_by_q, bulge_reversed, start_reversed }
    }
}

/// acc[·] = min(acc[·], ((a[k] + own) + b[k]) + c[k]) over all k — the internal loop candidates with p fixed: the
/// terms in the order of `two_pair`. A tail that is not a multiple of LANES is taken as an overlapping block: a
/// repeated candidate does not change the minimum. The block's minima are separate variables rather than an array:
/// that way they stay in registers, and the block is computed in pairs (checked against the machine code).
#[inline(always)]
fn min_into(mut acc: [f64; LANES], a: &[f64], own: f64, b: &[f64], c: &[f64]) -> [f64; LANES] {
    let len = a.len();
    let (b, c) = (&b[..len], &c[..len]);
    if len < LANES {
        for k in 0..len { let s = ((a[k] + own) + b[k]) + c[k]; if s < acc[k] { acc[k] = s; } }
        return acc;
    }
    let [mut m0, mut m1, mut m2, mut m3] = acc;
    let mut block = |x: &[f64], y: &[f64], z: &[f64]| {
        let (s0, s1) = (((x[0] + own) + y[0]) + z[0], ((x[1] + own) + y[1]) + z[1]);
        let (s2, s3) = (((x[2] + own) + y[2]) + z[2], ((x[3] + own) + y[3]) + z[3]);
        if s0 < m0 { m0 = s0; }
        if s1 < m1 { m1 = s1; }
        if s2 < m2 { m2 = s2; }
        if s3 < m3 { m3 = s3; }
    };
    for ((x, y), z) in a.chunks_exact(LANES).zip(b.chunks_exact(LANES)).zip(c.chunks_exact(LANES)) { block(x, y, z); }
    if len % LANES != 0 { let at = len - LANES; block(&a[at..], &b[at..], &c[at..]); }
    [m0, m1, m2, m3]
}

/// min over k of a[k] + b[k]; ∞ for empty inputs. Eight independent minima instead of one: the terms lie
/// consecutively, and the compiler computes several of them per instruction. The minimum of a set does not depend on
/// the order of traversal, so the result is the same as that of a plain loop (NaN, as there, is never selected).
#[inline]
fn min_plus(a: &[f64], b: &[f64]) -> f64 {
    const LANES: usize = 8;
    let len = a.len().min(b.len());
    let (a, b) = (&a[..len], &b[..len]);
    let mut acc = [f64::INFINITY; LANES];
    let (mut ca, mut cb) = (a.chunks_exact(LANES), b.chunks_exact(LANES));
    for (x, y) in (&mut ca).zip(&mut cb) {
        for t in 0..LANES { let s = x[t] + y[t]; if s < acc[t] { acc[t] = s; } }
    }
    let mut best = f64::INFINITY;
    for (x, y) in ca.remainder().iter().zip(cb.remainder()) { let s = x + y; if s < best { best = s; } }
    for t in 0..LANES { if acc[t] < best { best = acc[t]; } }
    best
}

/// The filled dynamic programming tables, 24·n² bytes.
/// `vt` is laid out by rows: V(i, j) = vt[i·n + j] — internal loops read it along a row.
/// `wm` and `wm1` are laid out by columns: WM(i, j) = wm[j·n + i]. Both multibranch loop cycles run over the first
/// index with the second one fixed, and by columns this is a consecutive read rather than one with a stride of n (on
/// long chains a read with a stride of n did not fit in the cache and ate up almost all of the time).
struct Tables { n: usize, vt: Vec<f64>, wm: Vec<f64>, wm1: Vec<f64>, f: Vec<f64> }

impl Tables {
    #[inline] fn v(&self, i: usize, j: usize) -> f64 { self.vt[i * self.n + j] }
    #[inline] fn wm(&self, i: usize, j: usize) -> f64 { self.wm[j * self.n + i] }
    #[inline] fn wm1(&self, i: usize, j: usize) -> f64 { self.wm1[j * self.n + i] }
}

/// The forward pass. The value of every cell is the minimum over the same candidates as in the straightforward
/// version (see the tests: `fill_plain`), and every candidate is summed in the same order, so the tables match bit
/// for bit.
fn fill(m: &Model, progress: &mut dyn FnMut(f64) -> bool) -> Option<Tables> {
    let n = m.n;
    let params = m.params;
    let x = &m.x;
    let none = f64::INFINITY;
    let max_loop = params.max_internal_loop;
    let mb = params.multibranch;
    let hot = Hot::new(m);
    let single_bulge_closing = params.single_bulge_closing;
    let cells = (n * n).max(1);
    let mut vt = vec![none; cells];
    let mut wm = vec![none; cells];
    let mut wm1 = vec![none; cells];
    // The rows go in blocks of ROW_BLOCK, inside a block by columns j, and within a column from the bottom up (from
    // the larger i). Cell (i, j) depends only on cells (i', j') with i' > i, j' ≤ j and on its own row further left,
    // so the order is legitimate, and every cell is computed by the same code and over the same candidates as it is
    // row by row. The gain is in memory: the columns of WM and WM1 (the closing and the splitting of a multibranch
    // loop) are read once per block of rows instead of once per row; on a long chain it was exactly this read that
    // did not fit in the cache, and under load (several processes) not in the shared cache either. The WM of the
    // block's rows and of the row below it is also kept by rows: the closing of a multibranch loop reads row i + 1
    // consecutively.
    const ROW_BLOCK: usize = 8;
    let mut wm_rows = vec![none; (ROW_BLOCK + 1) * n];
    let mut branch_rows = vec![none; ROW_BLOCK * n];
    let mut ones = [none; ROW_BLOCK];
    let mut top = n as i64 - 1;
    while top >= 0 {
        let hi = top as usize;
        let lo = hi.saturating_sub(ROW_BLOCK - 1);
        let rows = hi - lo + 1;
        let done = (n - 1 - hi) as f64 / n as f64;
        if !progress(done * done * done) { return None; }
        // Row hi + 1 is already in slot rows: the previous block put it there (or it is ∞ beyond the edge).
        wm_rows[..rows * n].fill(none);
        branch_rows[..rows * n].fill(none);
        ones[..rows].fill(none);
        for j in lo + 1..n {
          for iu in (lo..=hi.min(j - 1)).rev() {
            let r = iu - lo;
            let i = iu as i64;
            let (head, tail) = wm_rows.split_at_mut((r + 1) * n);
            let cur = &mut head[r * n..];
            let below = &tail[..n];
            let rb = &mut branch_rows[r * n..(r + 1) * n];
            let mut one = ones[r];
                let mut v = none;
                if m.pairs(iu, j) {
                    v = m.hairpin(iu, j);
                    // The second pair (p, q) = (i + 1 + l1, j − 1 − l2): l1 + l2 ≤ the loop limit, and there is still
                    // room inside for a hairpin.
                    let room = j as i64 - i - 2 - MIN_HAIRPIN as i64 - 1;
                    if room >= 0 && max_loop >= 0 {
                        let longest = max_loop.min(room) as usize;
                        let (a, c) = (x[iu], x[j]);
                        let (p0, q0) = (iu + 1, j - 1);
                        let outer = (a * 5 + c) * 25;
                        let closing_ac = hot.bulge_closing[a * 5 + c];
                        let row0 = &vt[p0 * n..p0 * n + n];
                        let (b0, d0) = (x[p0], x[q0]);
                        // Several independent minima: a single common one would queue every candidate behind the previous one.
                        let mut acc = [none; LANES];
                        let cand = hot.stack[outer + b0 * 5 + d0] + row0[q0];
                        if cand < acc[0] { acc[0] = cand; }
                        if longest >= 1 {
                            // Single-nucleotide bulge loops: l2 = 1 and l1 = 1.
                            let mut e = m.bulge_init[1] + hot.stack[outer + b0 * 5 + x[q0 - 1]];
                            if single_bulge_closing { e = e + closing_ac + hot.bulge_closing[x[q0 - 1] * 5 + b0]; }
                            let cand = e + row0[q0 - 1];
                            if cand < acc[1] { acc[1] = cand; }
                            let mut e = m.bulge_init[1] + hot.stack[outer + x[p0 + 1] * 5 + d0];
                            if single_bulge_closing { e = e + closing_ac + hot.bulge_closing[d0 * 5 + x[p0 + 1]]; }
                            let cand = e + vt[(p0 + 1) * n + q0];
                            if cand < acc[2] { acc[2] = cand; }
                        }
                        if longest >= 2 {
                            // Longer bulge loops, l1 = 0: along row i + 1, consecutively.
                            let (lo, hi) = (q0 - longest, q0 - 1);
                            acc = min_into(acc, &hot.bulge_reversed[hot.longest - longest..hot.longest - 1], closing_ac,
                                &hot.closing_by_q[b0 * n + lo..b0 * n + hi], &row0[lo..hi]);
                            // The mismatch at pair (i, j) does not depend on (p, q) — one per table.
                            let own = a * 125 + x[p0] * 25 + c * 5 + x[q0];
                            let own_mismatch = [hot.mismatch[0][own], hot.mismatch[1][own], hot.mismatch[2][own]];
                            // Down the rows p = p0 + l, two columns at once: q0 — a bulge loop with l2 = 0, q0 − 1 — an l×1 loop
                            // (1×n mismatches). The two minima are independent and are computed at the same time.
                            let (mut bulge, mut one_wide) = (none, none);
                            let near_key = hot.q_key[q0 - 1];
                            let mut l = 2;
                            for cells in vt[(p0 + 2) * n + q0 - 1..].chunks(n).take(longest - 1) {
                                let p = p0 + l;
                                let cand = m.bulge_init[l] + closing_ac + hot.bulge_closing[d0 * 5 + x[p]] + cells[1];
                                if cand < bulge { bulge = cand; }
                                if l >= 3 && l < longest {
                                    let cand = m.internal_init[l + 1] + hot.asymmetry[l - 1] + own_mismatch[1] + hot.mismatch[1][near_key + hot.p_key[p]] + cells[0];
                                    if cand < one_wide { one_wide = cand; }
                                }
                                l += 1;
                            }
                            if bulge < acc[0] { acc[0] = bulge; }
                            if one_wide < acc[1] { acc[1] = one_wide; }
                            // The remaining internal loops — by rows p.
                            let width = hot.longest + 1;
                            for l1 in 1..longest {
                                let p = p0 + l1;
                                let row = &vt[p * n..p * n + n];
                                let p_key = hot.p_key[p];
                                let last = longest - l1;
                                let general = |l2: usize, t: usize| -> f64 {
                                    let q = q0 - l2;
                                    m.internal_init[l1 + l2] + hot.asymmetry[l1.abs_diff(l2)] + own_mismatch[t] + hot.mismatch[t][hot.q_key[q] + p_key] + row[q]
                                };
                                // From where in l2 a continuous stretch with a single mismatch table begins (the
                                // general one; with l1 = 1 — 1×n). Before it come the loops from the 1×1, 1×2 and 2×2
                                // tables (computed by two_pair), the single 2×3 one and the l×1 column above.
                                let (from, table) = if l1 == 1 { (3, 1) } else if l1 == 2 { (4, 0) } else if l1 == 3 { (3, 0) } else { (2, 0) };
                                if l1 <= 2 {
                                    for l2 in 1..=last.min(2) {
                                        let inner = row[q0 - l2];
                                        if inner < none {
                                            let cand = m.two_pair(iu, j, p, q0 - l2) + inner;
                                            if cand < acc[l2] { acc[l2] = cand; }
                                        }
                                    }
                                    if l1 == 2 && last >= 3 { let cand = general(3, 2); if cand < acc[3] { acc[3] = cand; } }
                                } else if l1 == 3 && last >= 2 {
                                    let cand = general(2, 2);
                                    if cand < acc[0] { acc[0] = cand; }
                                }
                                if from > last { continue; }
                                match &hot.start_reversed {
                                    Some(start) => {
                                        let (lo, hi) = (q0 - last, q0 - from + 1);
                                        let at = l1 * width + hot.longest;
                                        acc = min_into(acc, &start[at - last..at - from + 1], own_mismatch[table],
                                            &hot.mismatch_by_q[table][p_key * n + lo..p_key * n + hi], &row[lo..hi]);
                                    }
                                    None => for l2 in from..=last { let cand = general(l2, table); if cand < acc[l2 % LANES] { acc[l2 % LANES] = cand; } },
                                }
                            }
                        }
                        let mut best = none;
                        for t in 0..LANES { if acc[t] < best { best = acc[t]; } }
                        if best < v { v = best; }
                    }
                    if let Some(mb) = mb {
                        // k from i + 2 to j − 1: WM(i + 1, k − 1) + WM1(k, j − 1).
                        let best = min_plus(&below[iu + 1..j - 1], &wm1[(j - 1) * n + iu + 2..(j - 1) * n + j]);
                        if best < none {
                            let cand = best + mb.closing + mb.per_branch + m.helix_end(&params.multi_mismatch, iu, j);
                            if cand < v { v = cand; }
                        }
                    }
                }
                vt[iu * n + j] = v;
                if let Some(mb) = mb {
                    let mut branch = none;
                    if v < none { branch = v + mb.per_branch + m.helix_end(&params.multi_mismatch, j, iu); }
                    rb[j] = branch;
                    one += mb.per_unpaired;
                    if branch < one { one = branch; }
                    wm1[j * n + iu] = one;
                    let mut w = below[j] + mb.per_unpaired;
                    if one < w { w = one; }
                    // k from i + 1 to j − 1: the helix (i, k) and WM(k + 1, j).
                    let cand = min_plus(&rb[iu + 1..j], &wm[j * n + iu + 2..j * n + j + 1]);
                    if cand < w { w = cand; }
                    wm[j * n + iu] = w;
                    cur[j] = w;
                }
            ones[r] = one;
          }
        }
        // One progress call per row, as in a row-by-row pass: rows lo…hi − 1 are ready together with the block.
        for i in (lo..hi).rev() {
            let done = (n - 1 - i) as f64 / n as f64;
            if !progress(done * done * done) { return None; }
        }
        // Row lo becomes the row "below" the next block.
        if lo > 0 {
            let next_rows = lo - (lo - 1).saturating_sub(ROW_BLOCK - 1);
            wm_rows.copy_within(0..n, next_rows * n);
        }
        top = lo as i64 - 1;
    }
    let mut f = vec![0.0f64; n + 1];
    for j in 1..=n {
        let mut best = f[j - 1];
        for k in 0..j.saturating_sub(1) {
            let v = vt[k * n + j - 1];
            if v < none {
                let cand = f[k] + v + m.helix_end(&params.exterior_mismatch, j - 1, k);
                if cand < best { best = cand; }
            }
        }
        f[j] = best;
    }
    if !progress(1.0) { return None; }
    Some(Tables { n, vt, wm, wm1, f })
}

pub fn run(m: &Model, window: Option<f64>, limit: usize, progress: &mut dyn FnMut(f64) -> bool) -> Option<Raw> {
    let n = m.n;
    let params = m.params;
    let none = f64::INFINITY;
    let min_loop = MIN_HAIRPIN as i64;
    let max_loop = params.max_internal_loop;
    let mb = params.multibranch;
    let tables = fill(m, progress)?;
    let (tb, f) = (&tables, &tables.f);

    let optimum = |s: &Segment| -> f64 {
        match s.kind { Kind::Exterior => f[s.j], Kind::Pair => tb.v(s.i, s.j), Kind::Multi => tb.wm(s.i, s.j), Kind::Single => tb.wm1(s.i, s.j) }
    };
    let alternatives = |s: &Segment| -> Vec<Alternative> {
        let (i, j) = (s.i, s.j);
        let mut out = vec![];
        match s.kind {
            Kind::Exterior => {
                if j == 0 { return vec![Alternative { energy: 0.0, parts: vec![], pair: None }]; }
                out.push(Alternative { energy: 0.0, parts: vec![Segment { kind: Kind::Exterior, i: 0, j: j - 1 }], pair: None });
                for k in 0..j.saturating_sub(1) {
                    if tb.v(k, j - 1) < none {
                        out.push(Alternative { energy: m.helix_end(&params.exterior_mismatch, j - 1, k),
                            parts: vec![Segment { kind: Kind::Exterior, i: 0, j: k }, Segment { kind: Kind::Pair, i: k, j: j - 1 }], pair: None });
                    }
                }
            }
            Kind::Pair => {
                let pair = BasePair { first: i as i64, second: j as i64 };
                out.push(Alternative { energy: m.hairpin(i, j), parts: vec![], pair: Some(pair) });
                let (ii, jj) = (i as i64, j as i64);
                let p_max = (ii + max_loop + 1).min(jj - min_loop - 2);
                let mut p = ii + 1;
                while p <= p_max {
                    let q_min = (p + min_loop + 1).max(jj - 1 - (max_loop - (p - ii - 1)));
                    let mut q = jj - 1;
                    while q >= q_min {
                        if tb.v(p as usize, q as usize) < none {
                            out.push(Alternative { energy: m.two_pair(i, j, p as usize, q as usize), parts: vec![Segment { kind: Kind::Pair, i: p as usize, j: q as usize }], pair: Some(pair) });
                        }
                        q -= 1;
                    }
                    p += 1;
                }
                if let Some(mb) = mb {
                    let closing = mb.closing + mb.per_branch + m.helix_end(&params.multi_mismatch, i, j);
                    let mut k = i + 2;
                    while k < j {
                        if tb.wm(i + 1, k - 1) < none && tb.wm1(k, j - 1) < none {
                            out.push(Alternative { energy: closing, parts: vec![Segment { kind: Kind::Multi, i: i + 1, j: k - 1 }, Segment { kind: Kind::Single, i: k, j: j - 1 }], pair: Some(pair) });
                        }
                        k += 1;
                    }
                }
            }
            Kind::Multi => {
                let Some(mb) = mb else { return vec![] };
                if i + 1 < n && tb.wm(i + 1, j) < none { out.push(Alternative { energy: mb.per_unpaired, parts: vec![Segment { kind: Kind::Multi, i: i + 1, j }], pair: None }); }
                if tb.wm1(i, j) < none { out.push(Alternative { energy: 0.0, parts: vec![Segment { kind: Kind::Single, i, j }], pair: None }); }
                let mut k = i + 1;
                while k < j {
                    if tb.v(i, k) < none && tb.wm(k + 1, j) < none {
                        out.push(Alternative { energy: mb.per_branch + m.helix_end(&params.multi_mismatch, k, i),
                            parts: vec![Segment { kind: Kind::Pair, i, j: k }, Segment { kind: Kind::Multi, i: k + 1, j }], pair: None });
                    }
                    k += 1;
                }
            }
            Kind::Single => {
                let Some(mb) = mb else { return vec![] };
                if tb.wm1(i, j - 1) < none { out.push(Alternative { energy: mb.per_unpaired, parts: vec![Segment { kind: Kind::Single, i, j: j - 1 }], pair: None }); }
                if tb.v(i, j) < none {
                    out.push(Alternative { energy: mb.per_branch + m.helix_end(&params.multi_mismatch, j, i), parts: vec![Segment { kind: Kind::Pair, i, j }], pair: None });
                }
            }
        }
        out.retain(|a| a.energy < none);
        out
    };
    let bound = |a: &Alternative| -> f64 { let mut t = a.energy; for p in &a.parts { t += optimum(p); } t };

    let mut pairs = vec![];
    let mut pending = vec![Segment { kind: Kind::Exterior, i: 0, j: n }];
    while let Some(s) = pending.pop() {
        let target = optimum(&s);
        for a in alternatives(&s) {
            if (bound(&a) - target).abs() < TOLERANCE {
                if let Some(p) = a.pair { pairs.push(p); }
                pending.extend(a.parts);
                break;
            }
        }
    }

    let mut others = vec![];
    let mut truncated = false;
    if let Some(window) = window {
        if limit > 1 {
            let ceiling = f[n] + window.max(0.0) + TOLERANCE;
            let mut chain: Vec<(BasePair, i64)> = vec![];
            let mut stack = vec![Partial { pending: vec![Segment { kind: Kind::Exterior, i: 0, j: n }], energy: 0.0, tail: -1 }];
            while let Some(state) = stack.pop() {
                let Some(s) = state.pending.last().copied() else {
                    let mut found = vec![];
                    let mut at = state.tail;
                    while at >= 0 { found.push(chain[at as usize].0); at = chain[at as usize].1; }
                    others.push(Found { energy: state.energy, pairs: found });
                    if others.len() >= limit { truncated = !stack.is_empty(); break; }
                    continue;
                };
                let rest = &state.pending[..state.pending.len() - 1];
                let mut rest_optimum = 0.0;
                for r in rest { rest_optimum += optimum(r); }
                for a in alternatives(&s) {
                    if state.energy + bound(&a) + rest_optimum <= ceiling {
                        let mut tail = state.tail;
                        if let Some(p) = a.pair { chain.push((p, tail)); tail = chain.len() as i64 - 1; }
                        let mut next = rest.to_vec();
                        next.extend(a.parts.iter().copied());
                        stack.push(Partial { pending: next, energy: state.energy + a.energy, tail });
                    }
                }
                if stack.len() > MAX_PARTIALS { truncated = true; break; }
            }
        }
    }
    Some(Raw { energy: f[n], pairs, others, truncated })
}

/// An independent computation of a structure's energy by decomposing it into loops.
pub fn evaluate(pairs: &[BasePair], m: &Model) -> Option<f64> {
    let n = m.n;
    let params = m.params;
    let mut partner = vec![-1i64; n];
    for p in pairs {
        if !(p.first >= 0 && p.first < p.second && (p.second as usize) < n) { return None; }
        let (a, b) = (p.first as usize, p.second as usize);
        if partner[a] >= 0 || partner[b] >= 0 || !m.pairs(a, b) { return None; }
        partner[a] = b as i64; partner[b] = a as i64;
    }
    let mut open = vec![];
    for k in 0..n {
        if partner[k] > k as i64 { open.push(k); }
        else if partner[k] >= 0 { match open.pop() { Some(last) if last as i64 == partner[k] => {}, _ => return None } }
    }
    let children = |lo: i64, hi: i64| -> Vec<BasePair> {
        let mut out = vec![];
        let mut k = lo;
        while k <= hi {
            let ku = k as usize;
            if partner[ku] > k { out.push(BasePair { first: k, second: partner[ku] }); k = partner[ku] + 1; } else { k += 1; }
        }
        out
    };
    let mut total = 0.0;
    let mut work = children(0, n as i64 - 1);
    for b in &work { total += m.helix_end(&params.exterior_mismatch, b.second as usize, b.first as usize); }
    while let Some(outer) = work.pop() {
        let (i, j) = (outer.first, outer.second);
        let inside = children(i + 1, j - 1);
        if inside.is_empty() {
            total += m.hairpin(i as usize, j as usize);
        } else if inside.len() == 1 {
            let (p, q) = (inside[0].first, inside[0].second);
            if (p - i - 1) + (j - q - 1) > params.max_internal_loop { return None; }
            total += m.two_pair(i as usize, j as usize, p as usize, q as usize);
        } else {
            let mb = params.multibranch?;
            let mut unpaired = j - i - 1;
            for b in &inside {
                unpaired -= b.second - b.first + 1;
                total += m.helix_end(&params.multi_mismatch, b.second as usize, b.first as usize);
            }
            total += mb.closing + mb.per_branch * (inside.len() + 1) as f64 + mb.per_unpaired * unpaired as f64 + m.helix_end(&params.multi_mismatch, i as usize, j as usize);
        }
        work.extend(inside);
    }
    if total.is_finite() { Some(total) } else { None }
}

// MARK: Parameter sets

const PAIR_ROWS: [(usize, usize); 6] = [(1, 2), (2, 1), (2, 3), (3, 2), (0, 3), (3, 0)];
const SMALL_LOOP_PAIRS: [(usize, usize); 6] = [(0, 3), (1, 2), (2, 1), (3, 0), (2, 3), (3, 2)];
const SMALL_LOOP_PAIRS22: [(usize, usize); 6] = [(0, 3), (1, 2), (2, 1), (2, 3), (3, 0), (3, 2)];

fn quad_table(rows: &[[i32; 16]; 6], missing: f64) -> Vec<f64> {
    let mut v = vec![missing; 256];
    for (r, &(a, c)) in PAIR_ROWS.iter().enumerate() {
        for k in 0..16 { if rows[r][k] != t::NA { v[a * 64 + (k / 4) * 16 + c * 4 + k % 4] = rows[r][k] as f64 / 10.0; } }
    }
    v
}
fn dangle_table(rows: &[[i32; 4]; 6]) -> Vec<f64> {
    let mut v = vec![0.0; 64];
    for (r, &(a, c)) in PAIR_ROWS.iter().enumerate() { for k in 0..4 { if rows[r][k] != t::NA { v[a * 16 + c * 4 + k] = rows[r][k] as f64 / 10.0; } } }
    v
}
fn loop_table(values: &[i32]) -> Vec<f64> { values.iter().map(|&x| if x == t::NA { f64::INFINITY } else { x as f64 / 10.0 }).collect() }

fn internal1x1_table(values: &[i8]) -> Vec<f64> {
    let mut v = inf_vec(4096);
    let mut k = 0;
    for first in SMALL_LOOP_PAIRS { for x in 0..4 { for second in SMALL_LOOP_PAIRS {
        let base = ((first.0 * 4 + first.1) * 4 + second.0) * 4 + second.1;
        for y in 0..4 { v[(base * 4 + x) * 4 + y] = values[k] as f64 / 10.0; k += 1; }
    } } }
    v
}
fn internal1x2_table(values: &[i8]) -> Vec<f64> {
    let mut v = inf_vec(16384);
    let mut k = 0;
    for first in SMALL_LOOP_PAIRS { for z in 0..4 { for x in 0..4 { for second in SMALL_LOOP_PAIRS {
        let base = ((first.0 * 4 + first.1) * 4 + second.0) * 4 + second.1;
        for y in 0..4 { v[((base * 4 + x) * 4 + z) * 4 + y] = values[k] as f64 / 10.0; k += 1; }
    } } } }
    v
}
fn internal2x2_table(values: &[i8]) -> Vec<f64> {
    let mut v = inf_vec(65536);
    let mut k = 0;
    for first in SMALL_LOOP_PAIRS22 { for second in SMALL_LOOP_PAIRS22 {
        let base = ((first.0 * 4 + first.1) * 4 + second.0) * 4 + second.1;
        for row in 0..16 {
            let (x1, x2) = (row / 4, row % 4);
            for column in 0..16 {
                let (y1, y2) = (column / 4, column % 4);
                v[(((base * 4 + x1) * 4 + y1) * 4 + y2) * 4 + x2] = values[k] as f64 / 10.0;
                k += 1;
            }
        }
    } }
    v
}

/// RNA, the published Turner 2004 set (NNDB), including the 1×1, 1×2 and 2×2 internal loops.
pub fn turner2004() -> &'static Parameters {
    static P: OnceLock<Parameters> = OnceLock::new();
    P.get_or_init(|| {
        let mut p = Parameters::default();
        p.name = "Turner 2004 (NNDB)".into();
        p.alphabet = Alphabet::Rna;
        p.source = "Mathews et al. (2004) PNAS 101:7287; the published Turner 2004 tables in the NNDB database (Turner & Mathews 2010, Nucleic Acids Research 38:D280, rna.urmc.rochester.edu/NNDB); the multiloop per-helix term (−0.9) is the Turner 2004 value for a model without coaxial stacking (the same as MLintern in ViennaRNA’s rna_turner2004.par)".into();
        p.caveats = vec![
            "Helix ends in multiloops and the exterior loop follow a simplified rule (as RNAfold -d2); there is no coaxial stacking. Hence the multiloop per-helix term is −0.9, as in such a model (Mathews et al. 2004; RNAfold).".into(),
            "Not applied from the set: the bonuses and penalties for a hairpin loop with a G·U pair after two Gs, for all-C loops, for a bulged C next to a C, for the number of bulge positions, and for multiloop asymmetry and strain.".into(),
            "1×1 and 1×2 internal loops with a letter other than A, C, G, U do not form; a 2×2 loop with such a letter uses the general formula.".into(),
            "The tables are precise to 0.1 kcal/mol; 37 °C and 1 M NaCl only: no ΔH, ΔS or salt correction.".into(),
            "Check: with this set ΔG was compared with ViennaRNA 2.8.0 (RNAfold -d2) on 9592 sequences (ArchiveII 3966, bpRNA-new 5401, random 225); agreement within 0.005 kcal/mol for 100 %, 99.85 % and 100 %. Exceptions: sequences with letters other than A, C, G, U (the rules near N differ) and loops longer than 30 nt (different rounding, up to 0.01 kcal/mol). Programs that include coaxial stacking and the set’s other corrections cannot be expected to agree: they use another model.".into(),
        ];
        for &(a, c) in &PAIR_ROWS { p.can_pair[a * 4 + c] = true; }
        p.stack = quad_table(&t::STACK_ROWS, f64::INFINITY);
        p.hairpin_init = loop_table(&t::HAIRPIN_INIT_VALUES);
        p.bulge_init = loop_table(&t::BULGE_INIT_VALUES);
        p.internal_init = loop_table(&t::INTERNAL_INIT_VALUES);
        p.extrapolation = 1.079;
        let terminal_au = 5.0 / 10.0;
        for &(a, c) in &PAIR_ROWS {
            let gc = (a == 1 && c == 2) || (a == 2 && c == 1);
            if !gc { p.terminal_penalty[a * 4 + c] = terminal_au; p.triloop_closing[a * 4 + c] = terminal_au; p.bulge_closing[a * 4 + c] = terminal_au; }
        }
        p.single_bulge_closing = false;
        p.hairpin_mismatch = quad_table(&t::HAIRPIN_MISMATCH_ROWS, 0.0);
        p.internal_mismatch = quad_table(&t::INTERNAL_MISMATCH_ROWS, 0.0);
        p.internal_mismatch1n = quad_table(&t::INTERNAL_MISMATCH1N_ROWS, 0.0);
        p.internal_mismatch23 = quad_table(&t::INTERNAL_MISMATCH23_ROWS, 0.0);
        p.multi_mismatch = quad_table(&t::BRANCH_MISMATCH_ROWS, 0.0);
        p.exterior_mismatch = p.multi_mismatch.clone();
        p.dangle5 = dangle_table(&t::DANGLE5_ROWS);
        p.dangle3 = dangle_table(&t::DANGLE3_ROWS);
        p.asymmetry = 6.0 / 10.0;
        p.asymmetry_max = 30.0 / 10.0;
        p.max_internal_loop = 30;
        for &(letters, e) in t::SPECIAL_HAIRPINS { if let Some(k) = loop_key(letters.as_bytes()) { p.special_hairpin_total.insert(k, e as f64 / 10.0); } }
        p.internal1x1 = Some(internal1x1_table(&t::INTERNAL1X1_VALUES));
        p.internal1x2 = Some(internal1x2_table(&t::INTERNAL1X2_VALUES));
        p.internal2x2 = Some(internal2x2_table(&t::INTERNAL2X2_VALUES));
        p.multibranch = Some(Multibranch::TURNER2004);
        p
    })
}

/// DNA after SantaLucia & Hicks (2004), assembled from the thermodynamic and hairpin tables. `c` — the buffer (the
/// salt correction); `multibranch` — the multibranch loop parameters (the DNA tables have none; None forbids
/// branching).
pub fn dna_santalucia2004(c: Option<&TmConditions>, multibranch: Option<Multibranch>) -> Parameters {
    let mut p = Parameters::default();
    p.alphabet = Alphabet::Dna;
    p.source = "SantaLucia & Hicks (2004) Annu Rev Biophys Biomol Struct 33:415 — the tables of Thermo.swift, Folding.swift, FoldParameters.swift".into();
    if multibranch.is_none() {
        p.name = "SantaLucia & Hicks 2004 (DNA, no branching)".into();
        p.caveats = vec!["The DNA tables have no multiloop parameters: branched structures are not considered.".into()];
    } else {
        p.name = "SantaLucia & Hicks 2004 (DNA) with multiloop parameters supplied".into();
        p.caveats = vec!["The multiloop parameters are not from the DNA tables but supplied by the caller: energies of branched structures are approximate.".into()];
    }
    p.caveats.push("Measured tandem mismatches (tandem G·T) and a single mismatch with N are not taken into account.".into());
    let mut salt = 0.0;
    if let Some(c) = c {
        let na = (c.monovalent_mm + divalent_to_monovalent(c.divalent_mm, c.dntp_mm)) / 1000.0;
        if na > 0.0 { salt = -fold::T37 * 0.368 * na.ln() / 1000.0; }
    }
    let tt = t2004();
    for a in 0..4 {
        p.can_pair[a * 4 + (3 - a)] = true;
        for b in 0..4 {
            let step = tt.dh[a * 5 + b] - fold::T37 * tt.ds[a * 5 + b] / 1000.0;
            p.stack[a * 64 + b * 16 + (3 - a) * 4 + (3 - b)] = step + salt;
        }
    }
    p.hairpin_init = (0..=fold::MAX_LOOP).map(|n| fold::loop_dg(fold::LoopKind::Hairpin, n as i64)).collect();
    p.bulge_init = (0..=fold::MAX_LOOP).map(|n| fold::loop_dg(fold::LoopKind::Bulge, n as i64)).collect();
    p.internal_init = (0..=fold::MAX_LOOP).map(|n| fold::loop_dg(fold::LoopKind::Internal, n as i64) + 2.0 * salt).collect();
    p.extrapolation = 2.44 * GAS_CONSTANT / 1000.0 * fold::T37;
    p.max_internal_loop = fold::MAX_LOOP as i64;
    let terminal_at_g = 2.2 - fold::T37 * 6.9 / 1000.0;
    for a in [0usize, 3] {
        p.terminal_penalty[a * 4 + (3 - a)] = terminal_at_g;
        p.triloop_closing[a * 4 + (3 - a)] = 0.5;
        p.bulge_closing[a * 4 + (3 - a)] = 0.5;
    }
    p.single_bulge_closing = true;
    p.asymmetry = 0.3;
    p.asymmetry_max = f64::INFINITY;
    let terminal: Vec<f64> = fp::TERMINALG.iter().map(|&v| if v.is_nan() { 0.0 } else { v }).collect();
    p.hairpin_mismatch = terminal.clone(); p.internal_mismatch = terminal.clone(); p.internal_mismatch1n = terminal.clone();
    p.internal_mismatch23 = terminal.clone(); p.multi_mismatch = terminal.clone(); p.exterior_mismatch = terminal;
    for a in 0..4 {
        let partner = 3 - a;
        for other in 0..4 {
            let after = fp::DANGLE3G[a * 4 + other];
            let before = fp::DANGLE5G[partner * 4 + other];
            p.dangle3[a * 16 + partner * 4 + other] = if after.is_nan() { 0.0 } else { after };
            p.dangle5[a * 16 + partner * 4 + other] = if before.is_nan() { 0.0 } else { before };
        }
    }
    for &(key, bonus) in fp::TRILOOP { if key < 1024 { p.special_hairpin_bonus.insert(1024 + key, bonus); } }
    for &(key, dh, ds) in fp::TETRALOOP { if key < 4096 { p.special_hairpin_bonus.insert(4096 + key, dh - fold::T37 * ds / 1000.0); } }
    let mut single = inf_vec(4096);
    for a in 0..4 { for b in 0..4 { for m5 in 0..4 { for m3 in 0..4 {
        if m5 + m3 == 3 { continue; }
        let (cc, d) = (3 - a, 3 - b);
        let inner = fp::MISMATCHG[d * 64 + m3 * 16 + b * 4 + m5];
        let outer = fp::MISMATCHG[m3 * 64 + cc * 16 + m5 * 4 + a];
        if !inner.is_nan() && !outer.is_nan() { single[((((a * 4 + cc) * 4 + b) * 4 + d) * 4 + m5) * 4 + m3] = inner + outer + 2.0 * salt; }
    } } } }
    p.internal1x1 = Some(single);
    p.multibranch = multibranch;
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An own generator, so that the inputs do not change from run to run.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        fn below(&mut self, n: usize) -> usize { (self.next() >> 11) as usize % n.max(1) }
        fn unit(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
        fn seq(&mut self, n: usize, letters: &[u8]) -> Vec<u8> { (0..n).map(|_| letters[self.below(letters.len())]).collect() }
    }

    /// The straightforward forward pass — as it was written before the speed-up: every candidate through `two_pair`,
    /// the tables by rows. The reference for `fill`: all the cells must match bit for bit.
    fn fill_plain(m: &Model) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = m.n;
        let params = m.params;
        let none = f64::INFINITY;
        let min_loop = MIN_HAIRPIN as i64;
        let max_loop = params.max_internal_loop;
        let mb = params.multibranch;
        let cells = (n * n).max(1);
        let (mut vt, mut wm, mut wm1) = (vec![none; cells], vec![none; cells], vec![none; cells]);
        let mut row_branch = vec![none; n];
        let mut i = n as i64 - 1;
        while i >= 0 {
            let iu = i as usize;
            let mut j = iu + 1;
            while j < n {
                let mut v = none;
                if m.pairs(iu, j) {
                    v = m.hairpin(iu, j);
                    let p_max = (i + max_loop + 1).min(j as i64 - min_loop - 2);
                    let mut p = i + 1;
                    while p <= p_max {
                        let q_min = (p + min_loop + 1).max(j as i64 - 1 - (max_loop - (p - i - 1)));
                        let mut q = j as i64 - 1;
                        while q >= q_min {
                            let inner = vt[p as usize * n + q as usize];
                            if inner < none {
                                let cand = m.two_pair(iu, j, p as usize, q as usize) + inner;
                                if cand < v { v = cand; }
                            }
                            q -= 1;
                        }
                        p += 1;
                    }
                    if let Some(mb) = mb {
                        let mut best = none;
                        let mut k = iu + 2;
                        while k < j {
                            let cand = wm[(iu + 1) * n + k - 1] + wm1[k * n + j - 1];
                            if cand < best { best = cand; }
                            k += 1;
                        }
                        if best < none {
                            let cand = best + mb.closing + mb.per_branch + m.helix_end(&params.multi_mismatch, iu, j);
                            if cand < v { v = cand; }
                        }
                    }
                }
                vt[iu * n + j] = v;
                if let Some(mb) = mb {
                    let mut branch = none;
                    if v < none { branch = v + mb.per_branch + m.helix_end(&params.multi_mismatch, j, iu); }
                    row_branch[j] = branch;
                    let mut one = wm1[iu * n + j - 1] + mb.per_unpaired;
                    if branch < one { one = branch; }
                    wm1[iu * n + j] = one;
                    let mut w = if iu + 1 < n { wm[(iu + 1) * n + j] } else { none } + mb.per_unpaired;
                    if one < w { w = one; }
                    let mut k = iu + 1;
                    while k < j {
                        let first = row_branch[k];
                        if first < none {
                            let cand = first + wm[(k + 1) * n + j];
                            if cand < w { w = cand; }
                        }
                        k += 1;
                    }
                    wm[iu * n + j] = w;
                }
                j += 1;
            }
            i -= 1;
        }
        let mut f = vec![0.0f64; n + 1];
        for j in 1..=n {
            let mut best = f[j - 1];
            for k in 0..j.saturating_sub(1) {
                let v = vt[k * n + j - 1];
                if v < none {
                    let cand = f[k] + v + m.helix_end(&params.exterior_mismatch, j - 1, k);
                    if cand < best { best = cand; }
                }
            }
            f[j] = best;
        }
        (vt, wm, wm1, f)
    }

    /// All the finite numbers of the tables are shifted at random: the values are arbitrary, and equal energies are
    /// almost absent.
    fn noisy(base: &Parameters, g: &mut Rng) -> Parameters {
        let mut p = base.clone();
        let mut shake = |t: &mut Vec<f64>| for v in t.iter_mut() { if v.is_finite() { *v += (g.unit() - 0.5) * 0.6; } };
        for t in [&mut p.stack, &mut p.hairpin_init, &mut p.bulge_init, &mut p.internal_init, &mut p.terminal_penalty, &mut p.triloop_closing,
            &mut p.bulge_closing, &mut p.hairpin_mismatch, &mut p.internal_mismatch, &mut p.internal_mismatch1n, &mut p.internal_mismatch23,
            &mut p.multi_mismatch, &mut p.exterior_mismatch, &mut p.dangle5, &mut p.dangle3] { shake(t); }
        for t in [&mut p.internal1x1, &mut p.internal1x2, &mut p.internal2x2] { if let Some(t) = t { shake(t); } }
        p
    }

    /// The sets used for the checks: both of the core's sets and variants that go through every branch of the forward pass.
    fn parameter_sets() -> Vec<Parameters> {
        let rna = turner2004().clone();
        let mb = Multibranch { closing: 3.4, per_branch: 0.4, per_unpaired: 0.1 };
        let mut g = Rng(77);
        let mut sets = vec![rna.clone(), dna_santalucia2004(None, None), dna_santalucia2004(None, Some(Multibranch::TURNER2004)),
            dna_santalucia2004(Some(&TmConditions::default()), Some(mb))];
        let mut v = rna.clone(); v.multibranch = Some(mb); v.max_internal_loop = 12; v.single_bulge_closing = true; sets.push(v);
        let mut v = noisy(&rna, &mut g); v.max_internal_loop = 45; v.asymmetry_max = f64::INFINITY;
        v.multibranch = Some(Multibranch { closing: 4.1, per_branch: -0.37, per_unpaired: 0.013 }); sets.push(v);
        // A loop limit greater than DENSE_LOOP: the internal loops take the fallback path, without the start_reversed table.
        let mut v = noisy(&rna, &mut g); v.max_internal_loop = 100; sets.push(v);
        let mut v = rna.clone(); v.internal1x1 = None; v.internal2x2 = None; v.max_internal_loop = 3;
        v.multibranch = Some(Multibranch { closing: 2.0, per_branch: -0.9, per_unpaired: -0.05 }); sets.push(v);
        let mut v = rna.clone(); v.internal1x2 = None; v.max_internal_loop = 0; v.special_hairpin_total.clear(); sets.push(v);
        for k in 1..=2 { let mut v = rna.clone(); v.max_internal_loop = k; sets.push(v); }
        let mut v = noisy(&dna_santalucia2004(Some(&TmConditions::default()), Some(mb)), &mut g); v.max_internal_loop = 30; sets.push(v);
        // The multibranch loop is favourable: branched structures appear even on short chains.
        let mut v = rna.clone(); v.multibranch = Some(Multibranch { closing: -6.0, per_branch: -1.0, per_unpaired: 0.1 }); sets.push(v);
        sets
    }

    fn letters(p: &Parameters, with_unknown: bool) -> &'static [u8] {
        match (p.alphabet, with_unknown) {
            (Alphabet::Rna, false) => b"ACGU", (Alphabet::Rna, true) => b"ACGUACGUGCNacgu",
            (Alphabet::Dna, false) => b"ACGT", (Alphabet::Dna, true) => b"ACGTACGTGCNacgt",
        }
    }

    fn same_tables(bases: &[u8], p: &Parameters) {
        let m = Model::new(&fold::encode(bases), p);
        let n = m.n;
        let fast = fill(&m, &mut |_| true).expect("not interrupted");
        let (vt, wm, wm1, f) = fill_plain(&m);
        let text = String::from_utf8_lossy(bases);
        for i in 0..n { for j in 0..n {
            assert_eq!(fast.v(i, j).to_bits(), vt[i * n + j].to_bits(), "V({i},{j}) {} {text}", p.name);
            assert_eq!(fast.wm(i, j).to_bits(), wm[i * n + j].to_bits(), "WM({i},{j}) {} {text}", p.name);
            assert_eq!(fast.wm1(i, j).to_bits(), wm1[i * n + j].to_bits(), "WM1({i},{j}) {} {text}", p.name);
        } }
        for j in 0..=n { assert_eq!(fast.f[j].to_bits(), f[j].to_bits(), "F({j}) {} {text}", p.name); }
    }

    #[test]
    fn fill_matches_plain_forward_pass() {
        let mut g = Rng(20261116);
        for (k, p) in parameter_sets().iter().enumerate() {
            // Edge cases: empty, shorter than the smallest hairpin, exactly one pair, a single letter, nothing but pairs.
            for s in [&b""[..], b"G", b"GC", b"GAAAC", b"GGGAAACCC", b"NNNNNNNNNNNN", b"GGGGGGGGGGGGGGGGGGGG", b"GCGCGCGCGCGCGCGCGCGCGCGCGCGCGC"] {
                if p.alphabet == Alphabet::Rna || !s.contains(&b'U') { same_tables(s, p); }
            }
            for round in 0..14 {
                let n = if round < 10 { 1 + g.below(70) } else { 90 + g.below(60) };
                same_tables(&g.seq(n, letters(p, (round + k) % 3 == 0)), p);
            }
        }
    }

    /// Enumeration of all the structures of the model for a short chain: the smallest energy according to `evaluate`.
    fn brute_force(m: &Model) -> f64 {
        fn go(m: &Model, at: usize, partner: &mut Vec<i64>, open: &mut Vec<usize>, pairs: &mut Vec<BasePair>, best: &mut f64) {
            if at == m.n {
                if open.is_empty() { if let Some(e) = evaluate(pairs, m) { if e < *best { *best = e; } } }
                return;
            }
            go(m, at + 1, partner, open, pairs, best);
            open.push(at);
            go(m, at + 1, partner, open, pairs, best);
            open.pop();
            if let Some(&first) = open.last() {
                if m.pairs(first, at) {
                    open.pop();
                    pairs.push(BasePair { first: first as i64, second: at as i64 });
                    go(m, at + 1, partner, open, pairs, best);
                    pairs.pop();
                    open.push(first);
                }
            }
        }
        let mut best = f64::INFINITY;
        go(m, 0, &mut vec![], &mut vec![], &mut vec![], &mut best);
        best
    }

    #[test]
    fn fold_finds_the_brute_force_minimum() {
        let mut g = Rng(5);
        let sets = parameter_sets();
        for (k, p) in sets.iter().enumerate() {
            for round in 0..6 {
                let n = 5 + g.below(10);
                // More G and C — so that structures exist; every third chain contains N.
                let alphabet: &[u8] = if round % 3 == 2 { letters(p, true) } else if p.alphabet == Alphabet::Rna { b"GGCCAU" } else { b"GGCCAT" };
                let s = g.seq(n, alphabet);
                let m = Model::new(&fold::encode(&s), p);
                let raw = run(&m, None, 1, &mut |_| true).unwrap();
                let exact = brute_force(&m);
                assert!((raw.energy - exact).abs() < 1e-9, "set {k} {}: fold {} enumeration {exact}", String::from_utf8_lossy(&s), raw.energy);
                assert_eq!(evaluate(&raw.pairs, &m).map(|e| (e - raw.energy).abs() < 1e-9), Some(true));
            }
        }
        // A branched optimum on a short chain: the set with a favourable multibranch loop (the last one) and a chain
        // of two hairpins inside a closing pair; with an ordinary set the same chain does not fold into a multibranch loop.
        for (s, expected) in [(&b"GGAAACGAAACC"[..], Some("((...)(...))")), (b"AGGAAACGAAACGAAACCA", None), (b"GGAAACAGAAACAC", None), (b"GCGAAAGCGCAAAGCGC", None)] {
            let p = sets.last().unwrap();
            let m = Model::new(&fold::encode(s), p);
            let raw = run(&m, None, 1, &mut |_| true).unwrap();
            assert!((raw.energy - brute_force(&m)).abs() < 1e-9, "{}", String::from_utf8_lossy(s));
            let mut pairs = raw.pairs.clone();
            pairs.sort_by_key(|b| b.first);
            let found = dot_bracket(s.len() as i64, &pairs);
            if let Some(expected) = expected {
                assert_eq!(found, expected);
                assert_ne!(folded(s, turner2004(), &Options::default()).mfe.dot_bracket, expected);
            }
        }
    }

    const TRNA: &[u8] = b"GUUGUUAUAGCAUAAGAAGUGCAUUUGUUUUAAGCGUAAAAGAUAUGGGACAACUCCA";
    const TRNA_FOLD: &str = "((((((...((((.....))))...((((((........))))))...))))))....";

    fn folded(bases: &[u8], p: &Parameters, o: &Options) -> Folded {
        match fold(bases, p, o, &mut |_| true) { Outcome::Folded { f } => f, other => panic!("{other:?}") }
    }

    #[test]
    fn preset_values() {
        let p = turner2004();
        assert_eq!(p.multibranch, Some(Multibranch { closing: 9.3, per_branch: -0.9, per_unpaired: 0.0 }));
        assert_eq!(p.caveats.len(), 5);
        assert!(p.is_valid() && p.rejected.is_none());
        // GL-1 from the verification report: the tRNA tdbR00000594 (ArchiveII), three helices in the multibranch
        // loop. RNAfold -d2: −7.6 and the same structure; with the former −0.6 per helix it was −6.7.
        let f = folded(TRNA, p, &Options::default());
        assert_eq!(f.mfe.dg37, -7.6);
        assert_eq!(f.mfe.dot_bracket, TRNA_FOLD);
        assert_eq!(energy(&f.mfe.pairs, TRNA, p), Some(-7.6));
        let mut old = p.clone();
        old.multibranch = Some(Multibranch { closing: 9.3, per_branch: -0.6, per_unpaired: 0.0 });
        assert_eq!(energy(&f.mfe.pairs, TRNA, &old), Some(-6.7));
        // A random 100 nt chain: ViennaRNA 2.8.0 (RNAfold -d2) gave the same number during the verification.
        let s = b"GUUAUAUUACGAGGGGGAGGGGUCUGGCAGACAGGGUGCGGUCAUUUUUAGUCAAGAUCCGAAACCAUGCAUUGUACCCGAAAGUCCGACAUGCCUACUU";
        assert_eq!(folded(s, p, &Options { max_length: 1000, energy_window: None, max_suboptimal: 0 }).mfe.dg37, -23.5);
        // Without a structure — zero.
        assert_eq!(folded(b"AAAAAAAAAA", p, &Options::default()).mfe.dg37, 0.0);
    }

    #[test]
    fn fold_energy_is_the_energy_of_its_structure() {
        let mut g = Rng(31);
        for p in &parameter_sets()[..6] {
            for round in 0..8 {
                let n = 10 + g.below(110);
                let s = g.seq(n, letters(p, round % 4 == 3));
                let o = Options { max_length: 1000, energy_window: if round % 2 == 0 { Some(1.5) } else { None }, max_suboptimal: 40 };
                let f = folded(&s, p, &o);
                assert_eq!(energy(&f.mfe.pairs, &s, p), Some(f.mfe.dg37), "{}", String::from_utf8_lossy(&s));
                assert_eq!(dot_bracket(s.len() as i64, &f.mfe.pairs), f.mfe.dot_bracket);
                // Suboptimal structures: within the window, in increasing order, without repeats, each with its own energy.
                let mut seen = vec![f.mfe.dot_bracket.clone()];
                let mut last = f.mfe.dg37;
                for other in &f.suboptimal {
                    assert!(other.dg37 >= last && other.dg37 <= f.mfe.dg37 + 1.5 + 0.0011);
                    assert_eq!(energy(&other.pairs, &s, p), Some(other.dg37));
                    assert!(!seen.contains(&other.dot_bracket));
                    seen.push(other.dot_bracket.clone());
                    last = other.dg37;
                }
                if o.energy_window.is_none() { assert!(f.suboptimal.is_empty()); }
            }
        }
    }

    #[test]
    fn energy_rejects_what_is_outside_the_model() {
        let p = turner2004();
        let pair = |a: i64, b: i64| BasePair { first: a, second: b };
        assert_eq!(energy(&[], b"GGGAAACCC", p), Some(0.0));
        assert!(energy(&[pair(0, 8), pair(1, 7), pair(2, 6)], b"GGGAAACCC", p).is_some());
        assert_eq!(energy(&[pair(0, 8), pair(1, 9)], b"GGGAAACCCC", p), None, "crossing pairs");
        assert_eq!(energy(&[pair(0, 8), pair(0, 7)], b"GGGAAACCC", p), None, "a base in two pairs");
        assert_eq!(energy(&[pair(3, 5)], b"GGGAAACCC", p), None, "A·A not a pair, and the loop is shorter than three");
        assert_eq!(energy(&[pair(2, 5)], b"GGGAACCCC", p), None, "a hairpin loop of two nucleotides");
        assert_eq!(energy(&[pair(0, 9)], b"GGGAAACCC", p), None, "position past the end");
        assert_eq!(energy(&[pair(8, 0)], b"GGGAAACCC", p), None, "first must be smaller than second");
        assert_eq!(energy(&[pair(0, 8)], b"GGGAAACCU", &dna_santalucia2004(None, None)), None, "U with the DNA set");
        // A branched structure with a set that has no multibranch loop is outside the model.
        let f = folded(TRNA, p, &Options::default());
        let dna_letters: Vec<u8> = TRNA.iter().map(|&c| if c == b'U' { b'T' } else { c }).collect();
        assert_eq!(energy(&f.mfe.pairs, &dna_letters, &dna_santalucia2004(None, None)), None);
    }

    #[test]
    fn options_default_when_fields_are_absent() {
        let o: Options = serde_json::from_str("{}").unwrap();
        assert_eq!(o, Options { max_length: DEFAULT_MAX_LENGTH, energy_window: None, max_suboptimal: 100 });
        assert_eq!((o.max_length, o.max_suboptimal), (1000, 100));
        let o: Options = serde_json::from_str(r#"{"energyWindow": 1.5}"#).unwrap();
        assert_eq!(o, Options { max_length: 1000, energy_window: Some(1.5), max_suboptimal: 100 });
        let o: Options = serde_json::from_str(r#"{"maxLength": 50, "maxSuboptimal": 3}"#).unwrap();
        assert_eq!(o, Options { max_length: 50, energy_window: None, max_suboptimal: 3 });
        let out = crate::api::call("rnafold.fold", br#"["GGGAAACCC", {"preset": "turner2004"}, {}]"#).unwrap();
        assert!(String::from_utf8(out).unwrap().starts_with(r#"{"folded":"#));
        let long = format!(r#"["{}", {{"preset": "turner2004"}}, {{}}]"#, "A".repeat(1001));
        assert_eq!(crate::api::call("rnafold.fold", long.as_bytes()).unwrap(), br#"{"tooLong":{"length":1001,"limit":1000}}"#);
    }

    #[test]
    fn unknown_preset_keeps_the_old_shape_and_says_why() {
        // Not a bridge error: the calling layer crashes the process on a core error in these calls. The outcome is
        // the former one, the reason is inside it.
        let out = crate::api::call("rnafold.fold", br#"["GGGAAACCC", {"preset": "turner1999"}, {}]"#).expect("not a bridge error");
        let v: serde_json::Value = serde_json::from_slice(&out).unwrap();
        let reason = v["invalidParameters"]["reason"].as_str().expect("the cause is in the outcome");
        assert!(reason.contains("turner1999") && reason.contains("turner2004"), "{reason}");
        // A set given by a number the core has not seen, and tables of the wrong size, also come with a reason
        // (acceptance set, §5.3). The binary reply begins just as the former one without a reason did: the calling
        // layer reads only the outcome.
        let unknown_id = br#"["GGGAAACCC", {"cached": 987654}, {}]"#;
        let v: serde_json::Value = serde_json::from_slice(&crate::api::call("rnafold.fold", unknown_id).unwrap()).unwrap();
        assert!(v["invalidParameters"]["reason"].as_str().is_some_and(|r| r.contains("987654")), "{v}");
        let plain = crate::bin::to_vec(&Outcome::InvalidParameters { reason: None }).unwrap();
        assert!(crate::api::call_binary("rnafold.fold", unknown_id).unwrap().starts_with(&plain));
        let mut broken = turner2004().clone();
        broken.stack.pop();
        let Outcome::InvalidParameters { reason: Some(why) } = fold(b"GGGAAACCC", &broken, &Options::default(), &mut |_| true) else { panic!("outcome") };
        assert!(why.contains("size"), "{why}");
        // The energy of a structure with an unknown set is null, as it was before.
        assert_eq!(crate::api::call("rnafold.energy", br#"[[{"first":0,"second":8}], "GGGAAACCC", {"preset": "nope"}]"#).unwrap(), b"null");
        // A set handed out does not contain the `rejected` field.
        assert!(!String::from_utf8(crate::api::call("rnafold.turner2004", b"[]").unwrap()).unwrap().contains("rejected"));
    }

    #[test]
    fn full_set_with_cache_id_is_found_again() {
        // This is how the bridge works: the full set once, with a number, and after that only the number.
        let mut p = serde_json::to_value(dna_santalucia2004(None, None)).unwrap();
        // Non-numeric values in the bridge's JSON are strings; serde_json::to_value writes them as null.
        let text = String::from_utf8(crate::json::to_vec(&dna_santalucia2004(None, None)).unwrap()).unwrap();
        p = serde_json::from_str(&text).unwrap_or(p);
        p["cacheId"] = serde_json::json!(424242);
        let first = crate::api::call("rnafold.fold", format!(r#"["GGGAAAACCC", {p}, {{}}]"#).as_bytes()).unwrap();
        let again = crate::api::call("rnafold.fold", br#"["GGGAAAACCC", {"cached": 424242}, {}]"#).unwrap();
        assert!(first.starts_with(br#"{"folded":"#));
        assert_eq!(first, again);
    }

    #[test]
    fn progress_grows_and_can_cancel() {
        let mut g = Rng(9);
        let s = g.seq(60, b"ACGU");
        let mut seen = vec![];
        let r = fold(&s, turner2004(), &Options::default(), &mut |x| { seen.push(x); true });
        assert!(matches!(r, Outcome::Folded { .. }));
        assert_eq!(seen.len(), s.len() + 1, "one call per line and one at the end");
        assert!(seen.windows(2).all(|w| w[0] <= w[1]) && seen[0] == 0.0 && *seen.last().unwrap() == 1.0);
        let mut calls = 0;
        let r = fold(&s, turner2004(), &Options::default(), &mut |_| { calls += 1; calls < 10 });
        assert_eq!(r, Outcome::Cancelled {});
        assert_eq!(calls, 10);
        assert_eq!(working_memory_bytes(1000), 24_000_000);
    }
}
