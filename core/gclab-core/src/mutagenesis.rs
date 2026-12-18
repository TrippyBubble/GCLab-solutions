//! Primers for site-directed mutagenesis and for assembling constructs.

use crate::assembly::{self, AssemblyPart};
use crate::codon;
use crate::enzymes::Enzyme;
use crate::fold;
use crate::genetic_code::GeneticCode;
use crate::model::{dna, SeqRecord};
use crate::num::format as nf;
use crate::primers::{DIMER_LIMIT, END_DIMER_LIMIT};
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Edit { pub start: i64, pub end: i64, pub insert: Vec<u8> }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Scheme { #[serde(rename = "Overlapping (QuikChange)")] Overlapping, #[serde(rename = "Back to back (inverse PCR)")] BackToBack }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Settings { pub scheme: Scheme, pub target_tm: f64, pub tm_tolerance: f64, pub min_arm: i64, pub max_arm: i64, pub gc_clamp: bool }
impl Default for Settings { fn default() -> Self { Settings { scheme: Scheme::Overlapping, target_tm: 60.0, tm_tolerance: 5.0, min_arm: 15, max_arm: 30, gc_clamp: true } } }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Pair {
    pub forward: Vec<u8>,
    pub reverse: Vec<u8>,
    pub scheme: Scheme, pub edit: Edit, pub forward_tm: Option<f64>, pub reverse_tm: Option<f64>, pub mutant_tm: Option<f64>,
    pub left_arm: i64, pub right_arm: i64, pub warnings: Vec<String>,
}

pub fn design(r: &SeqRecord, edit: &Edit, s: &Settings, c: &TmConditions) -> Option<Pair> {
    let n = r.length();
    if n <= 0 || edit.start < 0 || edit.end < edit.start { return None; }
    if !r.circular && edit.end > n { return None; }
    let base = |i: i64| -> Option<u8> { if r.circular { Some(r.bases[i.rem_euclid(n) as usize]) } else if i >= 0 && i < n { Some(r.bases[i as usize]) } else { None } };
    let left = |k: i64| -> Option<Vec<u8>> { (edit.start - k..edit.start).map(base).collect() };
    let right = |k: i64| -> Option<Vec<u8>> { (edit.end..edit.end + k).map(base).collect() };
    let clamped = |arm: &[u8], at3: bool| -> bool {
        if !s.gc_clamp { return true; }
        match if at3 { arm.last() } else { arm.first() } { None => true, Some(&b) => b == b'G' || b == b'C' }
    };
    let tm = |x: &[u8]| thermo::tm(x, c);
    let cat = |a: &[u8], b: &[u8], d: &[u8]| -> Vec<u8> { let mut v = a.to_vec(); v.extend_from_slice(b); v.extend_from_slice(d); v };
    match s.scheme {
        Scheme::Overlapping => {
            let mut best: Option<(Vec<u8>, i64, i64, f64, f64)> = None;
            for l in s.min_arm..=s.max_arm {
                let Some(l_arm) = left(l) else { continue };
                if !clamped(&l_arm, false) { continue; }
                for rr in s.min_arm..=s.max_arm {
                    let Some(r_arm) = right(rr) else { continue };
                    if !clamped(&r_arm, true) { continue; }
                    let Some(t) = tm(&cat(&l_arm, &r_arm, &[])) else { continue };
                    let penalty = (t - s.target_tm).abs() + ((l - rr) as f64).abs() * 0.1;
                    if best.as_ref().map_or(true, |b| penalty < b.4) { best = Some((cat(&l_arm, &edit.insert, &r_arm), l, rr, t, penalty)); }
                }
            }
            let (forward, l, rr, t, _) = best?;
            let reverse = dna::reverse_complement(&forward);
            let mut warnings = vec![];
            if (t - s.target_tm).abs() > s.tm_tolerance {
                warnings.push(format!("Annealing Tm {} °C outside the window {}–{} °C — change the arm length", nf(t, 1), nf(s.target_tm - s.tm_tolerance, 0), nf(s.target_tm + s.tm_tolerance, 0)));
            }
            if edit.insert.len() > 20 {
                warnings.push(format!("an insertion of {} nt in overlapping primers — such long insertions are better made with the back-to-back scheme", edit.insert.len()));
            }
            if let Some(d) = fold::dimer(&forward, Some(&reverse), c).0.filter(|d| d.dg37 < DIMER_LIMIT) {
                warnings.push(format!("the primers overlap completely (this is how the scheme works) — dimer ΔG {} kcal/mol; if the reaction fails, use the back-to-back scheme", nf(d.dg37, 1)));
            }
            let mutant_tm = tm(&forward);
            Some(Pair { forward, reverse, scheme: Scheme::Overlapping, edit: edit.clone(), forward_tm: Some(t), reverse_tm: Some(t), mutant_tm, left_arm: l, right_arm: rr, warnings })
        }
        Scheme::BackToBack => {
            let mut best_f: Option<(Vec<u8>, i64, f64)> = None;
            for k in s.min_arm..=s.max_arm {
                let Some(arm) = right(k) else { continue };
                if !clamped(&arm, true) { continue; }
                let Some(t) = tm(&arm) else { continue };
                if best_f.as_ref().map_or(true, |b| (t - s.target_tm).abs() < (b.2 - s.target_tm).abs()) { best_f = Some((cat(&edit.insert, &arm, &[]), k, t)); }
            }
            let mut best_r: Option<(Vec<u8>, i64, f64)> = None;
            for k in s.min_arm..=s.max_arm {
                let Some(arm) = left(k) else { continue };
                let seq = dna::reverse_complement(&arm);
                if !clamped(&seq, true) { continue; }
                let Some(t) = tm(&arm) else { continue };
                if best_r.as_ref().map_or(true, |b| (t - s.target_tm).abs() < (b.2 - s.target_tm).abs()) { best_r = Some((seq, k, t)); }
            }
            let (f, rv) = (best_f?, best_r?);
            let mut warnings = vec![];
            for (name, t) in [("forward", f.2), ("reverse", rv.2)] {
                if (t - s.target_tm).abs() > s.tm_tolerance { warnings.push(format!("Tm of the {} primer {} °C outside the window — change the arm length", name, nf(t, 1))); }
            }
            if (f.2 - rv.2).abs() > 5.0 { warnings.push(format!("Primer Tm differ by {} °C", nf((f.2 - rv.2).abs(), 1))); }
            warnings.push("the product is linear: before transformation phosphorylate the ends (kinase) and ligate them".into());
            if let Some(d) = fold::dimer(&f.0, Some(&rv.0), c).1.filter(|d| d.dg37 < END_DIMER_LIMIT) {
                warnings.push(format!("pair dimer with the 3'-end ΔG {} kcal/mol — risk of primer dimers", nf(d.dg37, 1)));
            }
            Some(Pair { forward: f.0, reverse: rv.0, scheme: Scheme::BackToBack, edit: edit.clone(), forward_tm: Some(f.2), reverse_tm: Some(rv.2), mutant_tm: None,
                left_arm: rv.1, right_arm: f.1, warnings })
        }
    }
}

pub fn apply(edit: &Edit, r: &SeqRecord) -> SeqRecord {
    let mut out = r.clone();
    let n = r.length();
    if n <= 0 || edit.start < 0 { return out; }
    if edit.end <= n { out.replace(edit.start, edit.end, &edit.insert); return out; }
    if !r.circular { return out; }
    out.set_origin(edit.start % n);
    out.replace(0, edit.end - edit.start, &edit.insert);
    out
}

pub fn amino_change(r: &SeqRecord, codon_start: i64, codon: &[u8], code: &GeneticCode, strand: i64) -> Option<(String, String)> {
    let n = r.length();
    if codon.len() != 3 || n < 3 { return None; }
    let mut old = vec![];
    for i in codon_start..codon_start + 3 {
        if !(r.circular || (i >= 0 && i < n)) { return None; }
        old.push(r.bases[i.rem_euclid(n) as usize]);
    }
    let (a, b) = if strand > 0 { (old, codon.to_vec()) } else { (dna::reverse_complement(&old), dna::reverse_complement(codon)) };
    Some((code.translate(&a, false), code.translate(&b, false)))
}

const FALLBACK: [(&str, f64); 64] = [
    ("TTT", 0.57), ("TTC", 0.43), ("TTA", 0.13), ("TTG", 0.13), ("CTT", 0.10), ("CTC", 0.10), ("CTA", 0.04), ("CTG", 0.50),
    ("ATT", 0.51), ("ATC", 0.42), ("ATA", 0.07), ("ATG", 1.00), ("GTT", 0.26), ("GTC", 0.22), ("GTA", 0.15), ("GTG", 0.37),
    ("TCT", 0.15), ("TCC", 0.15), ("TCA", 0.12), ("TCG", 0.15), ("AGT", 0.15), ("AGC", 0.28),
    ("CCT", 0.16), ("CCC", 0.12), ("CCA", 0.19), ("CCG", 0.52), ("ACT", 0.17), ("ACC", 0.44), ("ACA", 0.13), ("ACG", 0.27),
    ("GCT", 0.16), ("GCC", 0.27), ("GCA", 0.21), ("GCG", 0.36), ("TAT", 0.57), ("TAC", 0.43),
    ("CAT", 0.57), ("CAC", 0.43), ("CAA", 0.34), ("CAG", 0.66), ("AAT", 0.49), ("AAC", 0.51), ("AAA", 0.74), ("AAG", 0.26),
    ("GAT", 0.63), ("GAC", 0.37), ("GAA", 0.68), ("GAG", 0.32), ("TGT", 0.46), ("TGC", 0.54), ("TGG", 1.00),
    ("CGT", 0.38), ("CGC", 0.40), ("CGA", 0.06), ("CGG", 0.10), ("AGA", 0.04), ("AGG", 0.02),
    ("GGT", 0.34), ("GGC", 0.40), ("GGA", 0.11), ("GGG", 0.15), ("TAA", 0.64), ("TAG", 0.07), ("TGA", 0.29),
];

/// The codons of an amino acid from the most to the least frequent. `usage` — the organism id (None — the fallback E. coli table).
pub fn codons(amino: u8, code: &GeneticCode, usage: Option<&str>) -> Vec<Vec<u8>> {
    if let Some(id) = usage {
        if let Some(u) = codon::library().1.iter().find(|u| u.id == id) { return u.codons(amino, code).into_iter().map(|x| x.0).collect(); }
    }
    let mut out: Vec<(Vec<u8>, f64)> = codon::all_codons().iter().filter(|c| code.translate_codon(c[0], c[1], c[2]) == amino)
        .map(|c| (c.to_vec(), FALLBACK.iter().find(|f| f.0.as_bytes() == c).map_or(0.0, |f| f.1))).collect();
    out.sort_by(|a, b| if a.1 != b.1 { b.1.partial_cmp(&a.1).unwrap() } else { a.0.cmp(&b.0) });
    out.into_iter().map(|x| x.0).collect()
}

// MARK: assembly primers

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AssemblyPrimer { pub name: String, pub sequence: Vec<u8>, pub annealing: i64, pub tm: Option<f64>, pub note: String }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum PrimerStyle {
    #[serde(rename = "overlap")] Overlap { length: i64 },
    #[serde(rename = "goldenGate")] GoldenGate { enzyme: Enzyme, overhangs: Vec<Vec<u8>> },
}

pub fn assembly_primers(parts: &[AssemblyPart], style: &PrimerStyle, c: &TmConditions, target_tm: f64) -> Vec<(AssemblyPrimer, AssemblyPrimer)> {
    if parts.is_empty() { return vec![]; }
    let anneal = |b: &[u8], from_start: bool| -> (Vec<u8>, Option<f64>) {
        let take = |k: usize| if from_start { b[..k].to_vec() } else { dna::reverse_complement(&b[b.len() - k..]) };
        let mut best: Option<(Vec<u8>, f64)> = None;
        for k in 18..=34.min(b.len()) {
            let p = take(k);
            let Some(t) = thermo::tm(&p, c) else { continue };
            if best.as_ref().map_or(true, |x| (t - target_tm).abs() < (x.1 - target_tm).abs()) { best = Some((p, t)); }
        }
        match best { Some((p, t)) => (p, Some(t)), None => { let p = take(20.min(b.len())); let t = thermo::tm(&p, c); (p, t) } }
    };
    let m = parts.len();
    let mut out = vec![];
    for (i, part) in parts.iter().enumerate() {
        let prev = &parts[(i + m - 1) % m];
        let (f, ft) = anneal(&part.record.bases, true);
        let (rv, rt) = anneal(&part.record.bases, false);
        let (mut ftail, mut rtail, mut note) = (vec![], vec![], String::new());
        match style {
            PrimerStyle::Overlap { length } => {
                let k = 15.max((*length).min(prev.record.length())) as usize;
                let pb = &prev.record.bases;
                // The fragment may already carry this homology (tails on the user's primers): then no tail is
                // added, otherwise the overlap would appear twice in the product.
                let have = assembly::shared_ends(pb, &part.record.bases, 15, 200);
                if have > 0 {
                    note = format!("overlap {} bp with “{}” is already in the fragment — no tail needed", have, prev.name);
                } else {
                    ftail = pb[pb.len().saturating_sub(k)..].to_vec();
                    note = format!("overlap {} bp with “{}”", k, prev.name);
                }
            }
            PrimerStyle::GoldenGate { enzyme, overhangs } if !overhangs.is_empty() => {
                let lo = &overhangs[i % overhangs.len()][..];
                let ro = &overhangs[(i + 1) % overhangs.len()][..];
                ftail = [b"TT".as_slice(), &enzyme.site, b"A", lo].concat();
                rtail = [b"TT".as_slice(), &enzyme.site, b"A", &dna::reverse_complement(ro)].concat();
                note = format!("site {}, overhang {} / {}", enzyme.name, String::from_utf8_lossy(lo), String::from_utf8_lossy(ro));
            }
            _ => {}
        }
        let (fa, ra) = (f.len() as i64, rv.len() as i64);
        out.push((AssemblyPrimer { name: format!("{} F", part.name), sequence: [ftail, f].concat(), annealing: fa, tm: ft, note: note.clone() },
                  AssemblyPrimer { name: format!("{} R", part.name), sequence: [rtail, rv].concat(), annealing: ra, tm: rt, note }));
    }
    out
}

pub fn overhangs(count: i64, used: &[Vec<u8>]) -> Vec<Vec<u8>> {
    const POOL: [&str; 20] = ["AATG", "AGGT", "GCTT", "CGCT", "TGCC", "ACTC", "CAGG", "TACA", "ATCC", "GTAA", "CTGA", "TTAC",
        "GGTA", "AAGC", "CCAG", "TCTC", "ATGG", "GACT", "CATC", "TGTG"];
    let diff = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(x, y)| x != y).count();
    let mut out: Vec<Vec<u8>> = vec![];
    for cand in POOL.iter().map(|s| s.as_bytes().to_vec()) {
        if out.len() as i64 >= count { break; }
        if used.contains(&cand) || cand == dna::reverse_complement(&cand) { continue; }
        let clash = out.iter().chain(used.iter()).any(|o| diff(&cand, o) < 2 || diff(&cand, &dna::reverse_complement(o)) < 2);
        if !clash { out.push(cand); }
    }
    out
}
