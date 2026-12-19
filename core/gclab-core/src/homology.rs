//! Protein-level search for homologues of the element library's genes (review, §4.3, natural plasmids). A gene of a
//! natural plasmid and its laboratory variant from the library diverge at the DNA level by more than the annotation
//! threshold (rop: 68–73 % at the DNA level against 60–66 % at the protein level), and a nucleotide search does not find
//! it however far the threshold is lowered: at 70 % DNA identity, false hits already appear on a random sequence. At the
//! protein level such genes are found reliably — that is how pLannotate annotates them (McGuffie & Barrick 2021, a
//! DIAMOND search against protein databases). The same idea is applied here on a small scale: the six frames of the
//! molecule against the proteins of the element library.
//!
//! The scheme follows BLAST (Altschul et al. 1990, 1997): seeds → ungapped extension → gapped local alignment →
//! score in bits.
//! 1. A seed is four consecutive amino acids matching in a reduced alphabet of ten groups (Murphy, Wallqvist &
//!    Levy 2000, Protein Eng 13:149–152: LVIM, C, A, G, ST, P, FYW, EDNQ, KR, H).
//! 2. The seed is extended without gaps using BLOSUM62 (Henikoff & Henikoff 1992) until the score drops by `XDROP` from
//!    its maximum; a segment whose score is at least `HSP_MIN` goes on.
//! 3. The library protein is aligned locally (Smith–Waterman, affine gap penalties 11 and 1, as in the BLASTP defaults)
//!    against a window of the frame around the segment.
//! 4. A hit is counted if the score is at least `MIN_BITS` bits (λ = 0.267, K = 0.041 for BLOSUM62 with gap penalties
//!    11/1), at least `MIN_COVERAGE` of the protein is aligned, and the protein identity is not below the threshold from
//!    the settings.

use crate::annotation::KnownElement;
use crate::genetic_code::GeneticCode;
use crate::model::dna;

/// The order of the amino acids in the substitution matrix.
const AA: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";
/// BLOSUM62 (Henikoff & Henikoff 1992); the order of rows and columns is `AA`.
const BLOSUM62: [[i8; 20]; 20] = [
    [ 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0],
    [-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3],
    [-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3],
    [ 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2],
    [-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2],
    [ 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3],
    [-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1],
    [-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2],
    [ 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2],
    [ 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1],
    [ 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4],
];
/// The group of each amino acid in the reduced alphabet of Murphy et al. (2000); the order is `AA`.
const GROUP: [u8; 20] = [2, 8, 7, 7, 1, 7, 7, 3, 9, 0, 0, 8, 0, 6, 5, 4, 4, 6, 6, 0];
const UNKNOWN: u8 = 20;
const STOP: u8 = 21;

/// The seed length, in amino acids.
const SEED: usize = 4;
/// Ungapped extension stops when the score has dropped by this much from its maximum.
const XDROP: i32 = 16;
/// The minimum score of an ungapped segment at which the gapped alignment is started.
const HSP_MIN: i32 = 45;
/// The gap penalty: opening, and each amino acid (the BLASTP defaults).
const GAP_OPEN: i32 = 11;
const GAP_EXTEND: i32 = 1;
/// The two-hit window of the fast seeding, in residues. Measured 2026-12-19 on 200 RefSeq plasmids and 242 held-out
/// plasmids: 4.8-5.2 times faster than extending every seed, 14 of 6,137 hits lost (all at 30-38 % identity), none
/// gained, none on 100 shuffled plasmids; windows of 150-400 lost the same.
pub const FAST_TWO_HIT: usize = 100;
/// The single-seed score of the balanced seeding: on the same sets 2.8-3.1 times faster than the exact search,
/// 4 of 6,137 hits lost (all at 32-38 % identity), none gained.
pub const BALANCED_SINGLE_SEED: i32 = 20;
/// The minimum score of a hit, in bits. With a library of a few hundred proteins and a molecule of up to a few hundred
/// kbp, 50 bits corresponds to an expected number of chance hits on the order of 10⁻⁶.
pub const MIN_BITS: f64 = 50.0;
/// The minimum fraction of the library protein covered by the alignment. A local alignment trims the diverged ends of
/// proteins (signal peptide, C-terminus): the TEM β-lactamase from the library and KPC-2 of natural plasmids (45 %
/// identity, 195 bits) are aligned over 79 % of the length of TEM, and at a threshold of 0.8 such a pair was lost — a
/// truncated record of the same gene was found in its place. On the acceptance set (§4.3) the same natural homologues
/// are found at thresholds of 0.5–0.75 (85 out of 131 against 82 at 0.8), and the negative control is clean (180 out of
/// 180); below 0.7, hits on vectors are lost.
pub const MIN_COVERAGE: f64 = 0.7;
/// Proteins shorter than this are not searched (too few seeds, and the score does not reach `MIN_BITS`), and neither are
/// longer ones (the traceback matrix).
const MIN_PROTEIN: usize = 50;
const MAX_PROTEIN: usize = 1500;

fn residue(c: u8) -> u8 {
    if c == b'*' { return STOP; }
    AA.iter().position(|&a| a == c.to_ascii_uppercase()).map_or(UNKNOWN, |i| i as u8)
}

/// The substitution score for codes 0…21 in a single table (stop −4, unknown −1), to avoid branching in the hot loops.
const SUBSTITUTION: [[i8; 22]; 22] = {
    let mut t = [[0i8; 22]; 22];
    let mut a = 0;
    while a < 22 {
        let mut b = 0;
        while b < 22 {
            t[a][b] = if a < 20 && b < 20 { BLOSUM62[a][b] } else if a == STOP as usize || b == STOP as usize { -4 } else { -1 };
            b += 1;
        }
        a += 1;
    }
    t
};

#[inline]
fn substitution(a: u8, b: u8) -> i32 {
    if a < 22 && b < 22 { return SUBSTITUTION[a as usize][b as usize] as i32; }
    if a < 20 && b < 20 { BLOSUM62[a as usize][b as usize] as i32 } else if a == STOP || b == STOP { -4 } else { -1 }
}

fn encode(protein: &str) -> Vec<u8> { protein.bytes().map(residue).collect() }

/// A protein-level hit: the library element (its index in the list that was passed in), the span of the molecule on the
/// forward strand, the strand, the protein identity (%), how many bases of the gene are not covered by the alignment, and
/// the score in bits.
#[derive(Clone, Debug, PartialEq)]
pub struct ProteinHit { pub element: usize, pub start: i64, pub length: i64, pub strand: i64, pub identity: f64, pub missing: i64, pub bits: f64 }

struct Protein { element: usize, residues: Vec<u8> }

/// The library proteins: genes and CDSs that read in their own frame without internal stops (a stop at the end is
/// discarded).
fn proteins(elements: &[&KnownElement], longest: usize) -> Vec<Protein> {
    let code = GeneticCode::with(11);
    elements.iter().enumerate().filter_map(|(i, e)| {
        if e.kind != "gene" && e.kind != "CDS" { return None; }
        let usable = e.bases.len() / 3 * 3;
        let mut text = code.translate(&e.bases[..usable], false).into_bytes();
        if text.last() == Some(&b'*') { text.pop(); }
        if text.len() < MIN_PROTEIN || text.len() > MAX_PROTEIN || text.len() * 3 > longest || text.contains(&b'*') { return None; }
        let residues: Vec<u8> = text.iter().map(|&c| residue(c)).collect();
        if residues.iter().filter(|&&c| c >= 20).count() * 10 > residues.len() { return None; }
        Some(Protein { element: i, residues })
    }).collect()
}

fn word(residues: &[u8]) -> Option<usize> {
    let mut key = 0usize;
    for &c in residues { if c >= 20 { return None; } key = key * 10 + GROUP[c as usize] as usize; }
    Some(key)
}

/// Ungapped extension of the seed `q[i..i+SEED]` ~ `t[j..j+SEED]`: the score and the bounds of the segment in `q`.
fn extend(q: &[u8], t: &[u8], i: usize, j: usize) -> (i32, usize, usize) {
    let mut score: i32 = (0..SEED).map(|k| substitution(q[i + k], t[j + k])).sum();
    let mut best = score;
    // The same steps as with indices, but over slices: no bounds check at every step.
    // Without a branch on "it got better" (which is unpredictable): the best score and its edge are selected by a
    // conditional move. The exit condition is the same: the score has dropped by more than XDROP from its maximum (at a
    // new maximum the drop is zero).
    let (mut a, mut right) = (i + SEED, i + SEED);
    for (&x, &y) in q[i + SEED..].iter().zip(&t[j + SEED..]) {
        score += substitution(x, y); a += 1;
        let better = score > best;
        best = if better { score } else { best };
        right = if better { a } else { right };
        if best - score > XDROP { break; }
    }
    score = best;
    let (mut a, mut left) = (i, i);
    for (&x, &y) in q[..i].iter().rev().zip(t[..j].iter().rev()) {
        a -= 1; score += substitution(x, y);
        let better = score > best;
        best = if better { score } else { best };
        left = if better { a } else { left };
        if best - score > XDROP { break; }
    }
    (best, left, right)
}

struct Local { score: i32, q_start: usize, q_end: usize, t_start: usize, t_end: usize, matches: usize, columns: usize }

/// Smith–Waterman with affine gaps (Smith & Waterman 1981; Gotoh 1982) over BLOSUM62: the frame window `q` against the
/// protein `t`.
fn smith_waterman(q: &[u8], t: &[u8]) -> Option<Local> {
    let (n, m) = (q.len(), t.len());
    if n == 0 || m == 0 { return None; }
    let (open, ext) = (-(GAP_OPEN + GAP_EXTEND), -GAP_EXTEND);
    let low = i32::MIN / 4;
    let w = m + 1;
    let mut previous = vec![0i32; w];
    let mut current = vec![0i32; w];
    let mut vertical = vec![low; w];
    let mut moves = vec![0u8; (n + 1) * w];
    let (mut best, mut at) = (0i32, (0usize, 0usize));
    for i in 1..=n {
        current[0] = 0;
        let mut horizontal = low;
        let qi = q[i - 1];
        let row = &mut moves[i * w..(i + 1) * w];
        for j in 1..=m {
            let mut flags = 0u8;
            let (open_e, extend_e) = (current[j - 1] + open, horizontal + ext);
            if extend_e > open_e { horizontal = extend_e; flags |= 4; } else { horizontal = open_e; }
            let (open_f, extend_f) = (previous[j] + open, vertical[j] + ext);
            if extend_f > open_f { vertical[j] = extend_f; flags |= 8; } else { vertical[j] = open_f; }
            let mut value = previous[j - 1] + substitution(qi, t[j - 1]);
            let mut mv = 1u8;
            if vertical[j] > value { value = vertical[j]; mv = 3; }
            if horizontal > value { value = horizontal; mv = 2; }
            if value <= 0 { value = 0; mv = 0; }
            current[j] = value;
            row[j] = flags | mv;
            if value > best { best = value; at = (i, j); }
        }
        std::mem::swap(&mut previous, &mut current);
    }
    if best <= 0 { return None; }
    let (mut i, mut j, mut state) = (at.0, at.1, 0u8);
    let (mut matches, mut columns) = (0usize, 0usize);
    loop {
        if i == 0 || j == 0 { break; }
        let cell = moves[i * w + j];
        if state == 0 {
            match cell & 3 {
                0 => break,
                1 => { if q[i - 1] == t[j - 1] && q[i - 1] < 20 { matches += 1; } columns += 1; i -= 1; j -= 1; }
                2 => state = 2,
                _ => state = 3,
            }
        } else if state == 2 { columns += 1; if cell & 4 == 0 { state = 0; } j -= 1; }
        else { columns += 1; if cell & 8 == 0 { state = 0; } i -= 1; }
    }
    Some(Local { score: best, q_start: i, q_end: at.0, t_start: j, t_end: at.1, matches, columns })
}

/// The best score of `smith_waterman` (the same scores and gap penalties) without a traceback matrix; None means there
/// is no vectorised path. The score is at most 11 · the protein length (the largest BLOSUM62 score is 11), and for a
/// protein of up to `MAX_PROTEIN` it fits in an i16.
fn window_best(q: &[u8], t: &[u8]) -> Option<i32> {
    let score = |a: u8, b: u8| substitution(a, b) as i16;
    crate::annotation::local_score_with(q, t, &score, (GAP_OPEN + GAP_EXTEND) as i16, GAP_EXTEND as i16, 11 * t.len() as i64)
}

/// Seeds and ungapped extension over one frame `q`: (protein, the frame window into which the protein fits along the
/// segment's diagonal, with some slack) for every segment that scores at least `HSP_MIN`, in no particular order.
fn seed_segments(q: &[u8], library: &[Protein], (two_hit, single): (usize, i32)) -> Vec<(u32, usize, usize)> {
    let mut segments: Vec<(u32, usize, usize)> = vec![];
    // The seed matches are processed by diagonal: on each diagonal (protein p, offset i − j) in increasing order of
    // i, and a seed that falls inside an already extended segment of that diagonal is skipped. The diagonals do not
    // depend on each other, and `segments` below is sorted as a whole, so the order in which the diagonals are
    // traversed does not change the answer.
    // The frame is indexed by word (a counting sort into one array), and the library is walked protein by
    // protein, word by word in increasing j: on a diagonal i − j = const an increasing j is an increasing i, so
    // each diagonal still sees its seeds in increasing order of i. The state of the diagonals of one protein
    // (q.len() + m of them) is a small array that stays in cache, stamped with the protein so it is never
    // cleared. This replaced a list of all seed matches sorted by diagonal (hundreds of thousands of entries per
    // frame, written, radix-sorted and read back), and before that a hash map; the answer is the same bit for bit.
    let keys = 10usize.pow(SEED as u32);
    let mut starts = vec![0u32; keys + 1];
    let qwords: Vec<u32> = (0..q.len().saturating_sub(SEED - 1)).map(|i| word(&q[i..i + SEED]).map_or(u32::MAX, |k| k as u32)).collect();
    for &k in &qwords { if k != u32::MAX { starts[k as usize + 1] += 1; } }
    for k in 0..keys { starts[k + 1] += starts[k]; }
    let mut places = vec![0u32; starts[keys] as usize];
    {
        let mut fill = starts.clone();
        for (i, &k) in qwords.iter().enumerate() {
            if k != u32::MAX { places[fill[k as usize] as usize] = i as u32; fill[k as usize] += 1; }
        }
    }
    let widest = library.iter().map(|p| p.residues.len()).max().unwrap_or(0);
    // Per diagonal: the protein the entry belongs to (high half) and the end of the last extension (low half).
    let mut diagonals = vec![u64::MAX; q.len() + widest + 1];
    // For two-hit seeding: the last seed seen on each diagonal (valid while the diagonal carries the protein's stamp).
    let mut last = if two_hit > 0 { vec![0u32; q.len() + widest + 1] } else { vec![] };
    for (p, protein) in library.iter().enumerate() {
        let t = &protein.residues;
        let m = t.len();
        let stamp = (p as u64) << 32;
        for j in 0..m.saturating_sub(SEED - 1) {
            let Some(key) = word(&t[j..j + SEED]) else { continue };
            for &i in &places[starts[key] as usize..starts[key + 1] as usize] {
                let i = i as usize;
                let d = i + m - j;
                let cell = diagonals[d];
                let mine = cell >> 32 == p as u64;
                if mine && i < (cell & 0xFFFF_FFFF) as usize { continue; }
                if two_hit > 0 {
                    // Two-hit seeding (Altschul et al. 1997): extend only when an earlier seed on this diagonal, not
                    // overlapping this one, lies within `two_hit` residues; an overlapping seed is ignored.
                    let previous = if mine { Some(last[d] as usize) } else { None };
                    if !mine { diagonals[d] = stamp; }
                    let overlapping = matches!(previous, Some(pi) if i < pi + SEED);
                    if !overlapping { last[d] = i as u32; }
                    let two = matches!(previous, Some(pi) if !overlapping && i - pi <= two_hit);
                    // A seed that scores at least `single` by itself is extended without a second one.
                    if !two && !(single > 0 && (0..SEED).map(|k| substitution(q[i + k], t[j + k])).sum::<i32>() >= single) { continue; }
                }
                let (score, _, right) = extend(q, t, i, j);
                diagonals[d] = stamp | right as u64;
                if score < HSP_MIN { continue; }
                // The protein laid against the frame along this diagonal occupies [diagonal, diagonal + m); gaps
                // shift the diagonal, so the window is widened by a fifth of the protein length on each side.
                let diagonal = i as i64 - j as i64;
                let pad = 20 + m as i64 / 5;
                segments.push((p as u32, (diagonal - pad).max(0) as usize, ((diagonal + m as i64 + pad).max(0) as usize).min(q.len())));
            }
        }
    }
    segments
}

/// The score in bits for BLOSUM62 with gap penalties 11/1 (λ = 0.267, K = 0.041; Altschul et al. 1997).
fn bits(score: i32) -> f64 { (0.267 * score as f64 - (0.041f64).ln()) / std::f64::consts::LN_2 }

/// Homologues of the library genes in the molecule. `text` is the molecule (for a circular one, with the beginning
/// appended so that a gene across the junction fits whole), `n` is its length; `longest` is the greatest gene length, in
/// nt. Overlapping hits of different library proteins on the same strand are reduced to one — the one with the highest
/// score.
pub fn search(text: &[u8], n: usize, elements: &[&KnownElement], min_identity: f64, longest: usize) -> Vec<ProteinHit> {
    search_with(text, n, elements, min_identity, longest, Seeding::Exact)
}

/// How seeds are chosen for extension (`AnnotatorSettings::protein_seeding`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum Seeding {
    /// Two-hit seeding (Altschul et al. 1997): a seed is extended only when an earlier seed on the same diagonal,
    /// not overlapping it, lies within `FAST_TWO_HIT` residues.
    Fast,
    /// Two-hit seeding, or a single seed scoring at least `BALANCED_SINGLE_SEED`. The default (Kirill's choice,
    /// 2026-12-19): about three times faster than the exact search, nearly all of its hits.
    #[default]
    Balanced,
    /// Every seed is extended.
    Exact,
}
impl Seeding {
    /// (two-hit window, single-seed score threshold); (0, 0) extends every seed.
    fn parameters(self) -> (usize, i32) {
        match self { Seeding::Fast => (FAST_TWO_HIT, 0), Seeding::Balanced => (FAST_TWO_HIT, BALANCED_SINGLE_SEED), Seeding::Exact => (0, 0) }
    }
}

/// `search` with the seeding chosen.
pub fn search_with(text: &[u8], n: usize, elements: &[&KnownElement], min_identity: f64, longest: usize, seeding: Seeding) -> Vec<ProteinHit> {
    let seeding = seeding.parameters();
    let library = proteins(elements, longest);
    if library.is_empty() || text.len() < 3 * MIN_PROTEIN { return vec![]; }
    let mut index: Vec<Vec<(u32, u32)>> = vec![vec![]; 10usize.pow(SEED as u32)];
    for (p, protein) in library.iter().enumerate() {
        for j in 0..protein.residues.len().saturating_sub(SEED - 1) {
            if let Some(key) = word(&protein.residues[j..j + SEED]) { index[key].push((p as u32, j as u32)); }
        }
    }
    let reverse = dna::reverse_complement(text);
    let total = text.len();
    // The six frames are independent, so they are computed in parallel.
    let frames: Vec<(i64, usize)> = [1i64, -1].iter().flat_map(|&strand| (0..3usize).map(move |frame| (strand, frame))).collect();
    let one = |&(strand, frame): &(i64, usize)| -> Vec<ProteinHit> {
        let mut found: Vec<ProteinHit> = vec![];
        if total < frame + 3 { return found; }
        let bases: &[u8] = if strand > 0 { text } else { reverse.as_slice() };
        let code = GeneticCode::with(11);
        let usable = (total - frame) / 3 * 3;
        let q = encode(&code.translate(&bases[frame..frame + usable], false));
        // Ungapped segments: (protein, the frame window into which the protein fits along the segment's diagonal, with
        // some slack).
        let mut segments = seed_segments(&q, &library, seeding);
        segments.sort();
        let mut k = 0;
        while k < segments.len() {
            let p = segments[k].0;
            let m = library[p as usize].residues.len();
            // Overlapping windows of the same protein are one site.
            let (from, mut to) = (segments[k].1, segments[k].2);
            let mut e = k + 1;
            while e < segments.len() && segments[e].0 == p && segments[e].1 < to { to = to.max(segments[e].2); e += 1; }
            k = e;
            if to <= from { continue; }
            // First the best score without a traceback matrix (vectorised): if it is below the hit threshold, the window
            // will not pass the full alignment either — the answer is the same, and the traceback matrix and the traceback
            // itself are not needed.
            let protein = &library[p as usize].residues;
            if let Some(best) = window_best(&q[from..to], protein) {
                if best <= 0 || bits(best) < MIN_BITS { continue; }
            }
            let Some(l) = smith_waterman(&q[from..to], protein) else { continue };
            let covered = l.t_end - l.t_start;
            let identity = if l.columns > 0 { l.matches as f64 / l.columns as f64 * 100.0 } else { 0.0 };
            if bits(l.score) < MIN_BITS || (covered as f64) < MIN_COVERAGE * m as f64 || identity < min_identity { continue; }
            // The bounds of the gene: the ends of the protein that did not enter the alignment are laid out along the frame.
            let first = (from + l.q_start).saturating_sub(l.t_start);
            let last = (from + l.q_end + (m - l.t_end)).min(q.len());
            let (a, b) = (frame + 3 * first, frame + 3 * last);
            let (start, end) = if strand > 0 { (a, b) } else { (total - b, total - a) };
            // A site across the origin of the circle is also found from the side of the appended tail — the one that starts
            // inside the molecule is taken.
            if start >= n { continue; }
            found.push(ProteinHit { element: library[p as usize].element, start: start as i64, length: (end - start) as i64, strand, identity,
                missing: 3 * (m - covered) as i64, bits: bits(l.score) });
        }
        found
    };
    // `par::map` splits the work only from eight items up, and there are six frames, so the threads are started here.
    let per: Vec<Vec<ProteinHit>> = if crate::par::threads() <= 1 { frames.iter().map(one).collect() } else {
        std::thread::scope(|sc| {
            let handles: Vec<_> = frames.iter().map(|f| sc.spawn(|| one(f))).collect();
            handles.into_iter().map(|h| h.join().expect("homology")).collect()
        })
    };
    let mut found: Vec<ProteinHit> = per.into_iter().flatten().collect();
    found.sort_by(|a, b| b.bits.partial_cmp(&a.bits).unwrap_or(std::cmp::Ordering::Equal).then_with(|| a.start.cmp(&b.start)).then_with(|| a.element.cmp(&b.element)));
    let mut kept: Vec<ProteinHit> = vec![];
    let ring = n as i64;
    let overlap = |a: &ProteinHit, b: &ProteinHit| [0, ring, -ring].iter().map(|&d| (a.start + a.length).min(b.start + d + b.length) - a.start.max(b.start + d)).max().unwrap_or(0);
    for h in found {
        if kept.iter().any(|o| 2 * overlap(o, &h) > o.length.min(h.length)) { continue; }
        kept.push(h);
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The vectorised best score (the window filter) matches the score of the full Smith–Waterman: random proteins and
    /// windows with a distorted copy of the protein inserted, over all 22 letters (including unknown and the stop codon).
    #[test]
    fn window_best_equals_smith_waterman_score() {
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = |k: u64| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; s % k };
        for round in 0..1500 {
            let m = 1 + rnd(400) as usize;
            let n = 1 + rnd(700) as usize;
            let t: Vec<u8> = (0..m).map(|_| rnd(22) as u8).collect();
            let mut q: Vec<u8> = (0..n).map(|_| rnd(22) as u8).collect();
            if round % 2 == 0 && n > m {
                let at = rnd((n - m) as u64) as usize;
                for k in 0..m { if rnd(4) != 0 { q[at + k] = t[k]; } }
                // Gaps: drop a few residues of the copy.
                for _ in 0..rnd(4) { let i = at + rnd(m as u64) as usize; if i < q.len() { q.remove(i); } }
            }
            let want = smith_waterman(&q, &t).map_or(0, |l| l.score);
            if let Some(got) = window_best(&q, &t) { assert_eq!(got, want, "round {round} n {n} m {m}"); }
        }
    }

    /// The seed phase as it was before `seed_segments` (all seed matches in one list, sorted by diagonal): kept to
    /// check that the new traversal gives the same segments.
    fn seed_segments_reference(q: &[u8], library: &[Protein]) -> Vec<(u32, usize, usize)> {
        let mut segments = vec![];
        let mut first = Vec::with_capacity(library.len());
        let mut cells = 0u64;
        for protein in library { first.push(cells); cells += (protein.residues.len() + q.len()) as u64; }
        let span = q.len().max(1) as u64 - 1;
        let mut index: Vec<Vec<(u32, u32)>> = vec![vec![]; 10usize.pow(SEED as u32)];
        for (p, protein) in library.iter().enumerate() {
            for j in 0..protein.residues.len().saturating_sub(SEED - 1) {
                if let Some(key) = word(&protein.residues[j..j + SEED]) { index[key].push((p as u32, j as u32)); }
            }
        }
        let mut hits: Vec<(u64, u32, u32)> = vec![];
        for i in 0..q.len().saturating_sub(SEED - 1) {
            let Some(key) = word(&q[i..i + SEED]) else { continue };
            for &(p, j) in &index[key] { hits.push((first[p as usize] + j as u64 + span - i as u64, i as u32, p)); }
        }
        radix_sort_by_diagonal(&mut hits, cells);
        let (mut current, mut end) = (u64::MAX, 0usize);
        for &(slot, i, p) in &hits {
            if slot != current { current = slot; end = 0; }
            let i = i as usize;
            if i < end { continue; }
            let j = (slot - first[p as usize] + i as u64 - span) as usize;
            let diagonal = i as i64 - j as i64;
            let (score, _, right) = extend(q, &library[p as usize].residues, i, j);
            end = right;
            if score < HSP_MIN { continue; }
            let m = library[p as usize].residues.len() as i64;
            let pad = 20 + m / 5;
            segments.push((p, (diagonal - pad).max(0) as usize, ((diagonal + m + pad).max(0) as usize).min(q.len())));
        }
        segments
    }

    /// A stable radix sort of the matches by diagonal number (the first field, less than `limit`): the matches on one
    /// diagonal stay in the order they were added, that is, by increasing position in the frame.
    fn radix_sort_by_diagonal(v: &mut Vec<(u64, u32, u32)>, limit: u64) {
        if v.len() < 64 { v.sort_by_key(|h| h.0); return; }
        let bits = 64 - limit.max(1).leading_zeros();
        let mut spare = vec![(0u64, 0u32, 0u32); v.len()];
        let mut shift = 0;
        while shift < bits {
            let width = (bits - shift).min(11);
            let mask = (1u64 << width) - 1;
            let mut starts = vec![0usize; (1usize << width) + 1];
            for h in v.iter() { starts[((h.0 >> shift) & mask) as usize + 1] += 1; }
            for d in 0..(1usize << width) { starts[d + 1] += starts[d]; }
            for h in v.iter() {
                let d = ((h.0 >> shift) & mask) as usize;
                spare[starts[d]] = *h;
                starts[d] += 1;
            }
            std::mem::swap(v, &mut spare);
            shift += width;
        }
    }

    /// The seed phase walked protein by protein gives exactly the segments of the old diagonal-sorted traversal:
    /// random frames with mutated copies of library proteins planted in them (so that diagonals hold several seeds,
    /// some inside an earlier extension), over all 22 letters.
    #[test]
    fn seed_segments_equal_reference() {
        let mut s = 0x2545_F491_4F6C_DD1Du64;
        let mut rnd = |k: u64| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; s % k };
        for round in 0..60 {
            let library: Vec<Protein> = (0..1 + rnd(12) as usize).map(|e| {
                let m = MIN_PROTEIN + rnd(400) as usize;
                Protein { element: e, residues: (0..m).map(|_| { let a = if rnd(30) == 0 { 22 } else { 20 }; rnd(a) as u8 }).collect() }
            }).collect();
            let n = 50 + rnd(5000) as usize;
            let mut q: Vec<u8> = (0..n).map(|_| { let a = if rnd(40) == 0 { 22 } else { 20 }; rnd(a) as u8 }).collect();
            for _ in 0..rnd(6) {
                let t = &library[rnd(library.len() as u64) as usize].residues;
                if t.len() >= n { continue; }
                let at = rnd((n - t.len()) as u64) as usize;
                for k in 0..t.len() { if rnd(3) != 0 { q[at + k] = t[k]; } }
            }
            let mut a = seed_segments(&q, &library, (0, 0));
            let mut b = seed_segments_reference(&q, &library);
            a.sort(); b.sort();
            assert_eq!(a, b, "round {round}");
        }
    }

    /// The substitution matrix is symmetric, and the diagonal holds the largest value of its row (properties of BLOSUM62).
    #[test]
    fn blosum62_is_symmetric_with_dominant_diagonal() {
        for a in 0..20 { for b in 0..20 {
            assert_eq!(BLOSUM62[a][b], BLOSUM62[b][a], "{}{}", AA[a] as char, AA[b] as char);
            assert!(BLOSUM62[a][a] >= BLOSUM62[a][b]);
        } }
        // Reference values from the NCBI table.
        let s = |x: u8, y: u8| substitution(residue(x), residue(y));
        assert_eq!((s(b'W', b'W'), s(b'C', b'C'), s(b'A', b'A'), s(b'I', b'V'), s(b'D', b'E'), s(b'W', b'F'), s(b'G', b'I'), s(b'K', b'R')), (11, 9, 4, 3, 2, 1, -4, 2));
        // The sum of all cells matches BLOSUM62 from Biopython 1.88 (the matrix was checked against it cell by cell).
        assert_eq!(BLOSUM62.iter().map(|r| r.iter().map(|&v| v as i32).sum::<i32>()).sum::<i32>(), -426);
    }
}
