//! Guide RNA design for CRISPR: PAM search, guide properties, similar places in the molecule (the PAMs and the
//! cut positions come from the nuclease descriptions: Jinek 2012, Ran 2015, Nishimasu 2018, Zetsche 2015; the score
//! is a transparent sum of penalties, not a prediction of activity).

use crate::enzymes::matches;
use crate::fold::{self, Hairpin};
use crate::model::{dna, SeqRecord};
use crate::num::format as nf;
use crate::thermo::TmConditions;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CrisprNuclease { pub id: String, pub name: String, pub pam: Vec<u8>, #[serde(rename = "pamOn3Prime")] pub pam_on_3prime: bool, pub spacer: i64, pub cut_guide_strand: i64, pub cut_other_strand: i64 }

impl CrisprNuclease {
    fn new(id: &str, name: &str, pam: &str, on3: bool, spacer: i64, g: i64, o: i64) -> Self {
        CrisprNuclease { id: id.into(), name: name.into(), pam: pam.as_bytes().to_vec(), pam_on_3prime: on3, spacer, cut_guide_strand: g, cut_other_strand: o }
    }
    pub fn all() -> Vec<CrisprNuclease> {
        vec![Self::new("spcas9", "SpCas9 (NGG)", "NGG", true, 20, 17, 17), Self::new("spcas9ng", "SpCas9-NG (NG)", "NG", true, 20, 17, 17),
             Self::new("sacas9", "SaCas9 (NNGRRT)", "NNGRRT", true, 21, 18, 18), Self::new("ascas12a", "AsCas12a (TTTV)", "TTTV", false, 23, 18, 23)]
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CrisprOffTarget { pub start: i64, pub strand: i64, pub mismatches: i64, pub seed_mismatches: i64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CrisprGuide {
    pub nuclease: CrisprNuclease, pub spacer: Vec<u8>, pub pam: Vec<u8>, pub start: i64, pub strand: i64, pub cut_top: i64, pub cut_bottom: i64,
    pub gc: f64, pub hairpin: Option<Hairpin>, pub longest_run: i64, pub off_targets: Vec<CrisprOffTarget>, pub score: f64, pub warnings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CrisprSettings {
    pub nuclease: CrisprNuclease,
    pub gc_range: (f64, f64),
    pub max_run: i64,
    pub off_target_mismatches: i64,
    pub seed_length: i64,
    #[serde(rename = "hairpinDG")] pub hairpin_dg: f64,
    #[serde(default)] pub region: Option<(i64, i64)>,
    pub limit: i64,
    pub strict: bool,
    pub conditions: TmConditions,
}

fn base(r: &SeqRecord, i: i64) -> Option<u8> {
    let n = r.length();
    if r.circular { return Some(r.bases[i.rem_euclid(n) as usize]); }
    if i >= 0 && i < n { Some(r.bases[i as usize]) } else { None }
}
fn slice(r: &SeqRecord, from: i64, length: i64) -> Option<Vec<u8>> { (0..length).map(|k| base(r, from + k)).collect() }
fn pam_ok(pattern: &[u8], pam: &[u8]) -> bool { pam.len() == pattern.len() && pattern.iter().zip(pam).all(|(&p, &b)| matches(p, b)) }

pub fn guides(r: &SeqRecord, s: &CrisprSettings) -> Vec<CrisprGuide> {
    let nu = &s.nuclease;
    let n = r.length();
    let pl = nu.pam.len() as i64;
    if n < nu.spacer + pl || nu.spacer <= 0 { return vec![]; }
    let mut found = vec![];
    for start in 0..n {
        if let Some((lo, hi)) = s.region {
            // On a circular molecule the region may run across the coordinate origin (lo < 0 or hi > n): that is
            // how guides_near sets it.
            let inside = if r.circular { (start - lo).rem_euclid(n) < hi - lo } else { start >= lo && start < hi };
            if !inside { continue; }
        }
        for strand in [1i64, -1] {
            let Some(protospacer) = slice(r, start, nu.spacer) else { continue };
            let after = if strand > 0 { nu.pam_on_3prime } else { !nu.pam_on_3prime };
            let pam_start = if after { start + nu.spacer } else { start - pl };
            let Some(pam_top) = slice(r, pam_start, pl) else { continue };
            let pam = if strand > 0 { pam_top } else { dna::reverse_complement(&pam_top) };
            if !pam_ok(&nu.pam, &pam) { continue; }
            let spacer = if strand > 0 { protospacer } else { dna::reverse_complement(&protospacer) };
            if !spacer.iter().all(|&b| b == 65 || b == 67 || b == 71 || b == 84) { continue; }
            let gc = dna::gc_percent(&spacer);
            let (mut run, mut longest, mut prev) = (0i64, 0i64, 0u8);
            for &b in &spacer { run = if b == prev { run + 1 } else { 1 }; prev = b; longest = longest.max(run); }
            let (mut t_run, mut longest_t) = (0i64, 0i64);
            for &b in &spacer { t_run = if b == b'T' { t_run + 1 } else { 0 }; longest_t = longest_t.max(t_run); }
            let hairpin = fold::hairpin(&spacer, &s.conditions);
            let mut warnings = vec![];
            let mut penalty = 0.0;
            if !(gc >= s.gc_range.0 && gc <= s.gc_range.1) {
                let off = if gc < s.gc_range.0 { s.gc_range.0 - gc } else { gc - s.gc_range.1 };
                penalty += 0.2 + off / 100.0;
                warnings.push(format!("GC {}% outside {}–{}%", nf(gc, 0), nf(s.gc_range.0, 0), nf(s.gc_range.1, 0)));
            }
            if longest_t >= 4 { penalty += 0.5; warnings.push(format!("{longest_t} T in a row — U6 transcription will stop")); }
            else if longest > s.max_run { penalty += 0.15; warnings.push(format!("a run of {longest} identical bases")); }
            if let Some(h) = &hairpin {
                if h.dg37 < s.hairpin_dg {
                    penalty += 0.1 + 0.3f64.min((s.hairpin_dg - h.dg37) / 20.0);
                    warnings.push(format!("hairpin ΔG {} kcal/mol (estimated with DNA parameters)", nf(h.dg37, 1)));
                }
            }
            let (ct, cb) = if strand > 0 { (start + nu.cut_guide_strand, start + nu.cut_other_strand) }
                else { (start + nu.spacer - nu.cut_other_strand, start + nu.spacer - nu.cut_guide_strand) };
            found.push(CrisprGuide { nuclease: nu.clone(), spacer, pam, start, strand,
                cut_top: if r.circular { ct.rem_euclid(n) } else { ct }, cut_bottom: if r.circular { cb.rem_euclid(n) } else { cb },
                gc, hairpin, longest_run: longest, off_targets: vec![], score: 0f64.max(1.0 - penalty), warnings });
        }
    }
    if s.strict { found.retain(|g| g.warnings.is_empty()); }
    let order = |a: &CrisprGuide, b: &CrisprGuide| (b.score, -(b.start as f64)).partial_cmp(&(a.score, -(a.start as f64))).unwrap_or(std::cmp::Ordering::Equal);
    found.sort_by(order);
    found.truncate(s.limit.max(0) as usize);
    let index = OffIndex::new(r, s, found.len());
    let mut out: Vec<CrisprGuide> = crate::par::map(&found, |g| {
        let hits: Vec<CrisprOffTarget> = off_targets_in(&g.spacer, r, s, index.as_ref()).into_iter().filter(|h| !(h.start == g.start && h.strand == g.strand)).collect();
        let mut warnings = g.warnings.clone();
        let mut penalty = 1.0 - g.score;
        if !hits.is_empty() {
            let close = hits.iter().filter(|h| h.seed_mismatches == 0).count();
            penalty += 0.5f64.min(0.1 * hits.len() as f64 + 0.15 * close as f64);
            warnings.push(if close > 0 { format!("similar sites in the molecule: {}, of them {} without mismatches in the seed region", hits.len(), close) }
                else { format!("similar sites in the molecule: {}", hits.len()) });
        }
        CrisprGuide { off_targets: hits, score: 0f64.max(1.0 - penalty), warnings, ..g.clone() }
    });
    out.sort_by(order);
    out
}

pub fn off_targets(spacer: &[u8], r: &SeqRecord, s: &CrisprSettings) -> Vec<CrisprOffTarget> { off_targets_in(spacer, r, s, None) }

/// Word index of the molecule, for finding similar places for many guides at once (`guides`). A place with at most M
/// mismatches contains at least one of the M + 1 non-overlapping parts of the guide without mismatches (pigeonhole
/// principle), so it is enough to check the starts where some part of the guide (or of its reverse complement) stands
/// in the molecule exactly. The check at each such start is the same as in the scan over all starts, so the hits are
/// the same, only without a pass over the whole molecule for every guide. Words are built only from A, C, G, T; a part
/// of the guide with another letter is handled by the scan.
struct OffIndex { part: usize, key_len: usize, spacer: usize, words: Vec<u64> }

/// The largest molecule for which the index is built: 8 bytes per base, that is up to 256 MB. Longer than that — the
/// scan, as before (and the positions would then not fit in 32 bits).
const OFF_INDEX_MAX_BASES: usize = 32 << 20;
/// How many guides justify the index: for a few guides, scanning the molecule is cheaper than sorting its words.
const OFF_INDEX_MIN_GUIDES: usize = 8;

impl OffIndex {
    /// The part length is spacer / (M + 1); the index is built only if the parts are at least 8 long (otherwise there
    /// are almost as many candidate places as starts). The key is the first up to 16 bases of the part (32 bits): a
    /// match of the whole part implies a match of the key, so no needed candidate is missed. An entry packs the key
    /// and the position into one u64.
    fn new(r: &SeqRecord, s: &CrisprSettings, guides: usize) -> Option<OffIndex> {
        let m = s.nuclease.spacer.max(0) as usize;
        let parts = s.off_target_mismatches.max(0) as usize + 1;
        let part = m / parts;
        let n = r.bases.len();
        if part < 8 || guides < OFF_INDEX_MIN_GUIDES || n < m || n > OFF_INDEX_MAX_BASES { return None; }
        let key_len = part.min(16);
        let text_len = if r.circular { n + m.saturating_sub(1) } else { n };
        let at = |i: usize| r.bases[if i < n { i } else { i - n }];
        let mut words = Vec::with_capacity(text_len);
        let (mut key, mut valid) = (0u64, 0usize);
        let mask = (1u64 << (2 * key_len)) - 1;
        for i in 0..text_len {
            let Some(c) = code(at(i)) else { valid = 0; key = 0; continue };
            key = ((key << 2) | c) & mask;
            valid += 1;
            if valid >= key_len { words.push(key << 32 | (i + 1 - key_len) as u64); }
        }
        words.sort_unstable();
        Some(OffIndex { part, key_len, spacer: m, words })
    }

    /// Positions of the word `key` (the first `key_len` bases of the part).
    fn places(&self, key: u64) -> impl Iterator<Item = u32> + '_ {
        let from = self.words.partition_point(|&w| w >> 32 < key);
        self.words[from..].iter().take_while(move |&&w| w >> 32 == key).map(|&w| w as u32)
    }
}

fn code(b: u8) -> Option<u64> { match b { b'A' => Some(0), b'C' => Some(1), b'G' => Some(2), b'T' => Some(3), _ => None } }

fn off_targets_in(spacer: &[u8], r: &SeqRecord, s: &CrisprSettings, ix: Option<&OffIndex>) -> Vec<CrisprOffTarget> {
    let nu = &s.nuclease;
    let n = r.length();
    let m = spacer.len() as i64;
    let pl = nu.pam.len() as i64;
    if m <= 0 || n < m + pl { return vec![]; }
    let seed = s.seed_length.max(0).min(m);
    let rc = dna::reverse_complement(spacer);
    let mut out = vec![];
    let top = if r.circular { n - 1 } else { 0.max(n - m) };
    let check = |start: i64, strand: i64| -> Option<CrisprOffTarget> {
        let probe: &[u8] = if strand > 0 { spacer } else { &rc };
        let (mut bad, mut seed_bad) = (0i64, 0i64);
        for k in 0..m {
            let b = base(r, start + k)?;
            if b != probe[k as usize] {
                bad += 1;
                if bad > s.off_target_mismatches { return None; }
                let in_guide = if strand > 0 { k } else { m - 1 - k };
                let proximal = if nu.pam_on_3prime { in_guide >= m - seed } else { in_guide < seed };
                if proximal { seed_bad += 1; }
            }
        }
        let after = if strand > 0 { nu.pam_on_3prime } else { !nu.pam_on_3prime };
        let pam_start = if after { start + m } else { start - pl };
        let pam_top = slice(r, pam_start, pl)?;
        let pam = if strand > 0 { pam_top } else { dna::reverse_complement(&pam_top) };
        if !pam_ok(&nu.pam, &pam) { return None; }
        Some(CrisprOffTarget { start, strand, mismatches: bad, seed_mismatches: seed_bad })
    };
    // Candidate starts from the index (if it fits this guide), otherwise all starts.
    let candidates: Option<Vec<i64>> = ix.filter(|x| x.spacer as i64 == m).and_then(|x| {
        let mut starts = vec![];
        for probe in [spacer, rc.as_slice()] {
            for o in (0..=s.off_target_mismatches.max(0) as usize).map(|p| p * x.part) {
                // The whole part is from A, C, G, T (otherwise the scan: the index does not find such a part); the key
                // is its start.
                for &b in &probe[o..o + x.part] { code(b)?; }
                let mut key = 0u64;
                for &b in &probe[o..o + x.key_len] { key = (key << 2) | code(b)?; }
                for pos in x.places(key) {
                    let start = pos as i64 - o as i64;
                    if start >= 0 && start <= top { starts.push(start); }
                }
            }
        }
        starts.sort_unstable();
        starts.dedup();
        Some(starts)
    });
    match candidates {
        Some(starts) => for start in starts { for strand in [1i64, -1] { if let Some(h) = check(start, strand) { out.push(h); } } },
        None => for start in 0..=top { for strand in [1i64, -1] { if let Some(h) = check(start, strand) { out.push(h); } } },
    }
    out.sort_by_key(|o| (o.mismatches, o.start));
    out
}

pub fn guides_near(position: i64, r: &SeqRecord, window: i64, settings: &CrisprSettings) -> Vec<CrisprGuide> {
    let mut s = settings.clone();
    let n = r.length();
    if n <= 0 { return vec![]; }
    let reach = window + s.nuclease.spacer + s.nuclease.pam.len() as i64;
    // Circular molecule: the window is not clipped to [0, n] and the distance to the cut is the shortest one around
    // the circle; otherwise a guide that starts at the end of the sequence and cuts just past the coordinate origin
    // is lost (guides does find it).
    let (from, to) = if r.circular { (position - reach, position + reach) } else { (0.max(position - reach), n.min(position + reach)) };
    s.region = Some((from, (from + 1).max(to)));
    s.limit = s.limit.max(200);
    let away = |cut: i64| if r.circular { let d = (cut - position).rem_euclid(n); d.min(n - d) } else { (cut - position).abs() };
    let dist = |g: &CrisprGuide| away(g.cut_top).min(away(g.cut_bottom));
    let mut all: Vec<CrisprGuide> = guides(r, &s).into_iter().filter(|g| dist(g) <= window).collect();
    all.sort_by(|a, b| (dist(a), 1.0 - a.score).partial_cmp(&(dist(b), 1.0 - b.score)).unwrap_or(std::cmp::Ordering::Equal));
    all
}

#[cfg(test)]
mod off_target_index_tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        fn below(&mut self, n: usize) -> usize { (self.next() % n as u64) as usize }
    }

    /// Similar places found through the word index are the same as those found by scanning all starts: circular and
    /// linear molecules, 0–3 mismatches, copies of the guide with mismatches, N and lower-case letters, all nucleases
    /// of the core.
    #[test]
    fn indexed_off_targets_equal_the_scan() {
        let mut g = Rng(4242);
        for round in 0..240 {
            let nuclease = CrisprNuclease::all()[round % 4].clone();
            let m = nuclease.spacer as usize;
            let n = 200 + g.below(1500);
            let mut bases: Vec<u8> = (0..n).map(|_| b"ACGT"[g.below(4)]).collect();
            let spacer: Vec<u8> = bases[50..50 + m].to_vec();
            // Copies of the guide and its reverse complement with mismatches, including across the start of the circle.
            for c in 0..6 {
                let mut copy = if c % 2 == 0 { spacer.clone() } else { dna::reverse_complement(&spacer) };
                for _ in 0..g.below(4) { let p = g.below(m); copy[p] = b"ACGTN"[g.below(5)]; }
                let at = if c == 5 { n - m / 2 } else { g.below(n - m) };
                for (k, &b) in copy.iter().enumerate() { bases[(at + k) % n] = b; }
            }
            if round % 7 == 0 { let p = g.below(n); bases[p] = b'a'; }
            let r = SeqRecord { bases, circular: round % 3 != 0, ..SeqRecord::default() };
            let spacer: Vec<u8> = r.bases[50..50 + m].to_vec();
            let s = CrisprSettings { nuclease, gc_range: (0.0, 100.0), max_run: 4, off_target_mismatches: (round % 4) as i64, seed_length: 12,
                hairpin_dg: -9.0, region: None, limit: 10, strict: false, conditions: Default::default() };
            let index = OffIndex::new(&r, &s, OFF_INDEX_MIN_GUIDES);
            assert_eq!(off_targets_in(&spacer, &r, &s, index.as_ref()), off_targets(&spacer, &r, &s), "round {round}");
        }
    }
}
