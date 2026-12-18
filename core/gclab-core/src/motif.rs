//! Searching a molecule for a region by bases (degenerate symbols included) and by amino acids; bench calculations.

use crate::enzymes::matches;
use crate::genetic_code::GeneticCode;
use crate::model::{dna, SeqRecord};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct MotifHit { pub start: i64, pub length: i64, pub strand: i64, pub mismatches: i64, pub frame: i64 }

pub fn find(pattern: &[u8], r: &SeqRecord, limit: i64, both_strands: bool) -> Vec<MotifHit> {
    let im = dna::iupac_mask();
    let probe: Vec<u8> = pattern.iter().map(|b| b & !0x20).filter(|&b| im[b as usize] != 0).collect();
    let n = r.bases.len();
    let m = probe.len();
    if m == 0 || n < m { return vec![]; }
    let last = if r.circular { n - 1 } else { n - m };
    let mut out = vec![];
    let scan = |probe: &[u8], strand: i64, out: &mut Vec<MotifHit>| {
        for start in 0..=last {
            let mut bad = 0i64;
            for k in 0..m {
                let mut i = start + k; if i >= n { i -= n; }
                if !matches(probe[k], r.bases[i]) { bad += 1; if bad > limit { break; } }
            }
            if bad <= limit { out.push(MotifHit { start: start as i64, length: m as i64, strand, mismatches: bad, frame: 0 }); }
        }
    };
    scan(&probe, 1, &mut out);
    if both_strands {
        let rc = dna::reverse_complement(&probe);
        if rc != probe { scan(&rc, -1, &mut out); }
    }
    out.sort_by(|a, b| (a.start, a.strand).cmp(&(b.start, b.strand)));
    out
}

pub fn find_amino(pattern: &str, r: &SeqRecord, code: &GeneticCode, both_strands: bool) -> Vec<MotifHit> {
    let probe: Vec<u8> = crate::text::upper(pattern).bytes().filter(|&b| (65..=90).contains(&b) || b == b'*').collect();
    let n = r.bases.len();
    let m = probe.len();
    if m == 0 || n < m * 3 { return vec![]; }
    let mut out = vec![];
    for strand in if both_strands { vec![1i64, -1] } else { vec![1] } {
        let rc;
        let bases: &[u8] = if strand > 0 { &r.bases } else { rc = dna::reverse_complement(&r.bases); &rc };
        for frame in 0..3usize {
            let codons = if r.circular { n / 3 } else { n.saturating_sub(frame) / 3 };
            if codons < m { continue; }
            let protein: Vec<u8> = (0..codons).map(|c| { let i = frame + c * 3; code.translate_codon(bases[i % n], bases[(i + 1) % n], bases[(i + 2) % n]) }).collect();
            let limit = if r.circular { protein.len() as i64 - 1 } else { protein.len() as i64 - m as i64 };
            if limit < 0 { continue; }
            for start in 0..=limit as usize {
                let ok = (0..m).all(|k| probe[k] == b'X' || probe[k] == protein[(start + k) % protein.len()]);
                if !ok { continue; }
                let at = (frame + start * 3) as i64;
                let ni = n as i64;
                let position = if strand > 0 { at % ni } else { (ni - (at % ni) - m as i64 * 3 + ni).rem_euclid(ni) };
                out.push(MotifHit { start: position, length: m as i64 * 3, strand, mismatches: 0, frame: if strand > 0 { frame as i64 + 1 } else { -(frame as i64 + 1) } });
            }
        }
    }
    out.sort_by(|a, b| (a.start, a.strand).cmp(&(b.start, b.strand)));
    out
}

/// The recalculations done before every reaction.
pub mod lab_math {
    pub const BASE_PAIR_MASS: f64 = 650.0;
    pub const BASE_MASS: f64 = 330.0;

    pub fn picomoles(nanograms: f64, length: i64, ds: bool) -> f64 {
        let mass = length as f64 * if ds { BASE_PAIR_MASS } else { BASE_MASS };
        if mass <= 0.0 { return 0.0; }
        nanograms * 1000.0 / mass
    }
    pub fn nanograms(picomoles: f64, length: i64, ds: bool) -> f64 { picomoles * length as f64 * if ds { BASE_PAIR_MASS } else { BASE_MASS } / 1000.0 }
    pub fn insert_mass(vector_ng: f64, vector_len: i64, insert_len: i64, ratio: f64) -> f64 {
        if vector_len <= 0 { return 0.0; }
        vector_ng * insert_len as f64 / vector_len as f64 * ratio
    }
    pub fn take_volume(stock: f64, fin: f64, volume: f64) -> Option<f64> { if stock > 0.0 && fin <= stock { Some(fin * volume / stock) } else { None } }
    pub fn resuspend(nanomoles: f64, concentration: f64) -> Option<f64> { if concentration > 0.0 { Some(nanomoles * 1000.0 / concentration) } else { None } }
    pub fn concentration(a260: f64, factor: f64, dilution: f64) -> f64 { a260 * factor * dilution }
    pub fn purity_note(ratio: f64) -> &'static str {
        if ratio < 1.6 { "below 1.6 — protein or phenol in the sample" }
        else if ratio < 1.75 { "slightly below normal (1.8)" }
        else if ratio <= 2.05 { "normal" }
        else { "above 2.05 — looks like RNA" }
    }
    pub fn copies(nanograms_: f64, length: i64, ds: bool) -> f64 { picomoles(nanograms_, length, ds) * 6.02214076e11 }
}
