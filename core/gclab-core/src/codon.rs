//! Codon usage frequencies of an organism (Kazusa CUTG; Nakamura et al. 2000), CAI (Sharp & Li 1987) and rewriting
//! a CDS for an organism with synonymous codons, repairing the problems found.

use crate::enzymes::{matches, Enzyme};
use crate::genetic_code::GeneticCode;
use crate::model::dna;
use crate::Error;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::OnceLock;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CodonUsage { pub id: String, pub name: String, pub taxid: i64, pub cds_count: i64, pub codon_count: i64, pub counts: BTreeMap<String, i64> }

pub fn library() -> &'static (String, Vec<CodonUsage>) {
    static L: OnceLock<(String, Vec<CodonUsage>)> = OnceLock::new();
    L.get_or_init(|| {
        let v: serde_json::Value = serde_json::from_str(include_str!("../data/codon_usage.json")).unwrap_or(serde_json::Value::Null);
        let source = v.get("source").and_then(|x| x.as_str()).unwrap_or("").to_string();
        let list = v.get("organisms").and_then(|x| x.as_array()).map(|a| a.iter().filter_map(|d| {
            let id = d.get("id")?.as_str()?.to_string();
            let counts: BTreeMap<String, i64> = d.get("counts")?.as_object()?.iter().filter_map(|(k, v)| v.as_i64().map(|x| (k.clone(), x))).collect();
            Some(CodonUsage { name: d.get("name").and_then(|x| x.as_str()).unwrap_or(&id).to_string(), id,
                taxid: d.get("taxid").and_then(|x| x.as_i64()).unwrap_or(0), cds_count: d.get("cds").and_then(|x| x.as_i64()).unwrap_or(0),
                codon_count: d.get("codons").and_then(|x| x.as_i64()).unwrap_or(0), counts })
        }).collect()).unwrap_or_default();
        (source, list)
    })
}

pub fn all_codons() -> &'static Vec<[u8; 3]> {
    static C: OnceLock<Vec<[u8; 3]>> = OnceLock::new();
    C.get_or_init(|| { let l = *b"TCAG"; let mut v = vec![]; for i in 0..4 { for j in 0..4 { for k in 0..4 { v.push([l[i], l[j], l[k]]); } } } v })
}

pub fn family(amino: u8, code: &GeneticCode) -> Vec<[u8; 3]> { all_codons().iter().filter(|c| code.translate_codon(c[0], c[1], c[2]) == amino).copied().collect() }

impl CodonUsage {
    pub fn count(&self, codon: &[u8]) -> i64 { std::str::from_utf8(codon).ok().and_then(|k| self.counts.get(k)).copied().unwrap_or(0) }
    pub fn per_thousand(&self, codon: &[u8]) -> f64 { if self.codon_count > 0 { self.count(codon) as f64 / self.codon_count as f64 * 1000.0 } else { 0.0 } }
    pub fn fraction(&self, codon: &[u8], code: &GeneticCode) -> f64 {
        if codon.len() != 3 { return 0.0; }
        let fam = family(code.translate_codon(codon[0], codon[1], codon[2]), code);
        let total: i64 = fam.iter().map(|c| self.count(c)).sum();
        if total > 0 { self.count(codon) as f64 / total as f64 } else { 0.0 }
    }
    pub fn adaptiveness(&self, codon: &[u8], code: &GeneticCode) -> f64 {
        if codon.len() != 3 { return 0.0; }
        let fam = family(code.translate_codon(codon[0], codon[1], codon[2]), code);
        let best = fam.iter().map(|c| self.count(c)).max().unwrap_or(0).max(0);
        if best > 0 { self.count(codon) as f64 / best as f64 } else { 0.0 }
    }
    pub fn codons(&self, amino: u8, code: &GeneticCode) -> Vec<(Vec<u8>, f64)> {
        let fam = family(amino, code);
        let total: i64 = fam.iter().map(|c| self.count(c)).sum();
        let mut rows: Vec<(Vec<u8>, f64)> = fam.iter().map(|c| (c.to_vec(), if total > 0 { self.count(c) as f64 / total as f64 } else { 0.0 })).collect();
        rows.sort_by(|a, b| if a.1 != b.1 { b.1.partial_cmp(&a.1).unwrap() } else { a.0.cmp(&b.0) });
        rows
    }
    pub fn cai(&self, bases: &[u8], code: &GeneticCode) -> Option<f64> {
        let seq: Vec<u8> = bases.iter().map(|b| b & !0x20).collect();
        let (mut sum, mut n) = (0.0f64, 0i64);
        for c in seq.chunks_exact(3) {
            let amino = code.translate_codon(c[0], c[1], c[2]);
            if amino == b'*' || amino == b'X' || family(amino, code).len() <= 1 { continue; }
            let w = self.adaptiveness(c, code);
            if !(w > 0.0) { continue; }
            sum += w.ln(); n += 1;
        }
        if n > 0 { Some((sum / n as f64).exp()) } else { None }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum ProblemKind {
    #[serde(rename = "site")] Site { #[serde(rename = "_0")] pattern: String },
    #[serde(rename = "run")] Run { #[serde(rename = "_0")] base: u8 },
    #[serde(rename = "repeated")] Repeated {},
    #[serde(rename = "windowGC")] WindowGc { #[serde(rename = "_0")] gc: f64 },
    #[serde(rename = "totalGC")] TotalGc { #[serde(rename = "_0")] gc: f64 },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CodonProblem { pub kind: ProblemKind, pub start: i64, pub length: i64 }

impl CodonProblem {
    /// Key for sets (for GC, the exact value by its bits).
    fn key(&self) -> (u8, String, u64, i64, i64) {
        match &self.kind {
            ProblemKind::Site { pattern } => (0, pattern.clone(), 0, self.start, self.length),
            ProblemKind::Run { base } => (1, String::new(), *base as u64, self.start, self.length),
            ProblemKind::Repeated {} => (2, String::new(), 0, self.start, self.length),
            ProblemKind::WindowGc { gc } => (3, String::new(), gc.to_bits(), self.start, self.length),
            ProblemKind::TotalGc { gc } => (4, String::new(), gc.to_bits(), self.start, self.length),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Style { #[serde(rename = "Most frequent codon")] Frequent, #[serde(rename = "By the organism’s frequencies")] MatchUsage }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct OptimizerSettings {
    pub usage: CodonUsage,
    pub code: i64,
    pub style: Style,
    pub min_fraction: f64,
    #[serde(default)] pub gc_range: Option<(f64, f64)>,
    pub window_size: i64,
    #[serde(default, rename = "windowGCRange")] pub window_gc_range: Option<(f64, f64)>,
    pub avoid: Vec<Vec<u8>>,
    pub avoid_enzymes: Vec<Enzyme>,
    pub max_run: i64,
    pub max_repeat: i64,
    pub keep_first_codon: bool,
    pub keep_stop_codon: bool,
    pub rounds: i64,
}

impl OptimizerSettings {
    pub fn patterns(&self) -> Vec<Vec<u8>> {
        let mut out: Vec<Vec<u8>> = self.avoid.iter().map(|p| p.iter().map(|b| b & !0x20).collect::<Vec<u8>>()).filter(|p| !p.is_empty()).collect();
        out.extend(self.avoid_enzymes.iter().map(|e| e.site.clone()));
        out
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CodonOptimization {
    pub bases: Vec<u8>, pub protein: String, pub codons: i64, pub changed: i64, pub gc_before: f64, pub gc_after: f64,
    pub cai_before: Option<f64>, pub cai_after: Option<f64>, pub removed: Vec<CodonProblem>, pub problems: Vec<CodonProblem>,
}

fn in_range(r: (f64, f64), v: f64) -> bool { v >= r.0 && v <= r.1 }

pub fn problems(bases: &[u8], s: &OptimizerSettings) -> Vec<CodonProblem> { problems_with(bases, s, &s.patterns()) }

fn problems_with(bases: &[u8], s: &OptimizerSettings, patterns: &[Vec<u8>]) -> Vec<CodonProblem> {
    let seq: Vec<u8> = bases.iter().map(|b| b & !0x20).collect();
    let n = seq.len();
    let mut out = vec![];
    if n == 0 { return out; }
    for pattern in patterns {
        let text = String::from_utf8_lossy(pattern).into_owned();
        let rc = dna::reverse_complement(pattern);
        let mut probes = vec![pattern.clone()];
        if rc != *pattern { probes.push(rc); }
        for probe in &probes {
            if probe.len() > n { continue; }
            for start in 0..=(n - probe.len()) {
                if probe.iter().enumerate().all(|(k, &p)| matches(p, seq[start + k])) {
                    out.push(CodonProblem { kind: ProblemKind::Site { pattern: text.clone() }, start: start as i64, length: probe.len() as i64 });
                }
            }
        }
    }
    if s.max_run > 0 {
        let mut start = 0;
        while start < n {
            let mut end = start + 1;
            while end < n && seq[end] == seq[start] { end += 1; }
            if (end - start) as i64 > s.max_run { out.push(CodonProblem { kind: ProblemKind::Run { base: seq[start] }, start: start as i64, length: (end - start) as i64 }); }
            start = end;
        }
    }
    if s.max_repeat > 0 && n as i64 >= s.max_repeat {
        let m = s.max_repeat as usize;
        let mut seen: HashMap<&[u8], usize> = HashMap::new();
        for start in 0..=(n - m) {
            let key = &seq[start..start + m];
            match seen.get(key) {
                Some(&first) => { if start > first { out.push(CodonProblem { kind: ProblemKind::Repeated {}, start: start as i64, length: m as i64 }); } }
                None => { seen.insert(key, start); }
            }
        }
    }
    if let Some(range) = s.window_gc_range {
        if s.window_size > 0 && n as i64 >= s.window_size {
            let w = s.window_size as usize;
            let step = 1.max(w / 5);
            let mut start = 0;
            while start + w <= n {
                let gc = dna::gc_percent(&seq[start..start + w]);
                if !in_range(range, gc) { out.push(CodonProblem { kind: ProblemKind::WindowGc { gc }, start: start as i64, length: w as i64 }); }
                start += step;
            }
        }
    }
    if let Some(range) = s.gc_range {
        let gc = dna::gc_percent(&seq);
        if !in_range(range, gc) { out.push(CodonProblem { kind: ProblemKind::TotalGc { gc }, start: 0, length: n as i64 }); }
    }
    out.sort_by_key(|p| (p.start, p.length));
    out
}

fn nearby(bases: &[u8], s: &OptimizerSettings, patterns: &[Vec<u8>], position: usize) -> usize {
    let margin = (s.window_size.max((s.max_run + 1).max(patterns.iter().map(|p| p.len() as i64).max().unwrap_or(0)))) as usize;
    let from = position.saturating_sub(margin);
    let to = bases.len().min(position + 3 + margin);
    let mut local = s.clone();
    local.gc_range = None;
    local.max_repeat = 0;
    problems_with(&bases[from..to], &local, patterns).len()
}

fn cost(list: &[CodonProblem], s: &OptimizerSettings) -> i64 {
    list.iter().map(|p| if matches!(p.kind, ProblemKind::Run { .. }) { 1.max(p.length - s.max_run) } else { 1 }).sum()
}

fn failure(case: &str, message: &str) -> Error { Error::typed("Failure", serde_json::json!({ case: {} }), message) }

pub fn optimize(cds: &[u8], s: &OptimizerSettings) -> Result<CodonOptimization, Error> {
    let seq: Vec<u8> = cds.iter().map(|b| b & !0x20).collect();
    if seq.is_empty() || seq.len() % 3 != 0 { return Err(failure("notCodons", "The sequence length is not a multiple of three")); }
    if s.usage.counts.is_empty() { return Err(failure("emptyTable", "No codon usage table")); }
    let code = GeneticCode::with(s.code);
    let patterns = s.patterns();
    let count = seq.len() / 3;
    let protein = code.translate(&seq, false);
    let mut choices: Vec<Vec<(Vec<u8>, f64)>> = Vec::with_capacity(count);
    for i in 0..count {
        let original = seq[i * 3..i * 3 + 3].to_vec();
        let amino = code.translate_codon(original[0], original[1], original[2]);
        let keep = (i == 0 && s.keep_first_codon) || (amino == b'*' && s.keep_stop_codon);
        let plain = original.iter().all(|&b| b == 65 || b == 67 || b == 71 || b == 84);
        if keep || !plain || amino == b'X' { let f = s.usage.fraction(&original, code); choices.push(vec![(original, f)]); continue; }
        let fam = s.usage.codons(amino, code);
        let mut usable: Vec<(Vec<u8>, f64)> = fam.iter().filter(|c| c.1 >= s.min_fraction).cloned().collect();
        if usable.is_empty() { if let Some(b) = fam.first() { usable = vec![b.clone()]; } }
        choices.push(usable);
    }
    let mut result = seq.clone();
    let put = |res: &mut Vec<u8>, i: usize, c: &[u8]| { res[i * 3] = c[0]; res[i * 3 + 1] = c[1]; res[i * 3 + 2] = c[2]; };
    match s.style {
        Style::Frequent => { for i in 0..count { if let Some(b) = choices[i].first() { let c = b.0.clone(); put(&mut result, i, &c); } } }
        Style::MatchUsage => {
            let mut places: BTreeMap<u8, Vec<usize>> = BTreeMap::new();
            for i in 0..count {
                if choices[i].len() <= 1 { continue; }
                let c = &result[i * 3..i * 3 + 3];
                places.entry(code.translate_codon(c[0], c[1], c[2])).or_default().push(i);
            }
            for positions in places.values() {
                let Some(&first) = positions.first() else { continue };
                let variants = choices[first].clone();
                let total: f64 = variants.iter().fold(0.0, |a, v| a + v.1);
                if !(total > 0.0) { continue; }
                let quota: Vec<f64> = variants.iter().map(|v| positions.len() as f64 * v.1 / total).collect();
                let mut whole: Vec<i64> = quota.iter().map(|q| *q as i64).collect();
                let mut left = positions.len() as i64 - whole.iter().sum::<i64>();
                let mut order: Vec<usize> = (0..quota.len()).collect();
                order.sort_by(|&a, &b| (quota[b] - whole[b] as f64, variants[b].1).partial_cmp(&(quota[a] - whole[a] as f64, variants[a].1)).unwrap_or(std::cmp::Ordering::Equal));
                for k in order { if left > 0 { whole[k] += 1; left -= 1; } }
                let mut at = 0;
                for (k, v) in variants.iter().enumerate() {
                    for _ in 0..whole[k] { if at < positions.len() { put(&mut result, positions[at], &v.0); at += 1; } }
                }
                while at < positions.len() { if let Some(b) = variants.first() { put(&mut result, positions[at], &b.0); } at += 1; }
            }
        }
    }
    let before = problems_with(&seq, s, &patterns);
    let mut skip: HashSet<(u8, String, u64, i64, i64)> = HashSet::new();
    for _ in 0..s.rounds.max(0) {
        let current = problems_with(&result, s, &patterns);
        let current_cost = cost(&current, s);
        let Some(target) = current.iter().find(|p| !skip.contains(&p.key())) else { break };
        let from = (target.start / 3).max(0) as usize;
        let to = ((count - 1) as i64).min((target.start + target.length - 1) / 3) as usize;
        // Replacement variants are checked in parallel: each one is a full recomputation of the problems.
        let mut trials: Vec<(usize, Vec<u8>, f64)> = vec![];
        for i in from..=to {
            let now = &result[i * 3..i * 3 + 3];
            let now_fraction = choices[i].iter().find(|c| c.0 == now).map(|c| c.1).unwrap_or_else(|| s.usage.fraction(now, code));
            for v in &choices[i] { if v.0 != now { trials.push((i, v.0.clone(), 0f64.max(now_fraction - v.1))); } }
        }
        let scores: Vec<i64> = crate::par::map(&trials, |(i, codon, _)| {
            let mut trial = result.clone();
            trial[i * 3..i * 3 + 3].copy_from_slice(codon);
            cost(&problems_with(&trial, s, &patterns), s)
        });
        let mut best: Option<(usize, i64, f64)> = None;
        for (k, (_, _, loss)) in trials.iter().enumerate() {
            let score = scores[k];
            if best.map_or(true, |b| score < b.1 || (score == b.1 && *loss < b.2)) { best = Some((k, score, *loss)); }
        }
        match best {
            Some((k, score, _)) if score < current_cost => { let (i, codon, _) = &trials[k]; result[i * 3..i * 3 + 3].copy_from_slice(codon); }
            _ => { skip.insert(target.key()); }
        }
    }
    if let Some(range) = s.gc_range {
        if !in_range(range, dna::gc_percent(&result)) {
            let gcc = |c: &[u8]| c.iter().filter(|&&b| b == 67 || b == 71).count() as i64;
            let need_higher = dna::gc_percent(&result) < range.0;
            let mut swaps: Vec<(usize, Vec<u8>, i64, f64)> = vec![];
            for i in 0..count {
                if choices[i].len() <= 1 { continue; }
                let now = result[i * 3..i * 3 + 3].to_vec();
                let now_fraction = choices[i].iter().find(|c| c.0 == now).map(|c| c.1).unwrap_or(0.0);
                let now_gc = gcc(&now);
                for v in &choices[i] {
                    if v.0 == now { continue; }
                    let delta = gcc(&v.0) - now_gc;
                    if if need_higher { delta > 0 } else { delta < 0 } { swaps.push((i, v.0.clone(), delta, 0f64.max(now_fraction - v.1))); }
                }
            }
            swaps.sort_by(|a, b| if a.3 != b.3 { a.3.partial_cmp(&b.3).unwrap() } else { b.2.abs().cmp(&a.2.abs()) });
            let mut done: HashSet<usize> = HashSet::new();
            for (i, codon, _, _) in swaps {
                if in_range(range, dna::gc_percent(&result)) { break; }
                if done.contains(&i) { continue; }
                let mut trial = result.clone();
                trial[i * 3..i * 3 + 3].copy_from_slice(&codon);
                if nearby(&trial, s, &patterns, i * 3) > nearby(&result, s, &patterns, i * 3) { continue; }
                result = trial;
                done.insert(i);
            }
        }
    }
    if code.translate(&result, false) != protein { return Err(failure("proteinChanged", "The rewrite changed the protein — result discarded")); }
    let after = problems_with(&result, s, &patterns);
    let changed = (0..count).filter(|&i| result[i * 3..i * 3 + 3] != seq[i * 3..i * 3 + 3]).count() as i64;
    let left: HashSet<_> = after.iter().map(|p| p.key()).collect();
    Ok(CodonOptimization { gc_before: dna::gc_percent(&seq), gc_after: dna::gc_percent(&result), cai_before: s.usage.cai(&seq, code), cai_after: s.usage.cai(&result, code),
        removed: before.into_iter().filter(|p| !left.contains(&p.key())).collect(), problems: after, bases: result, protein, codons: count as i64, changed })
}
