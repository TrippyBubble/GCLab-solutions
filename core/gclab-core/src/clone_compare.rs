//! Comparing a series of clones against a reference: a "clone → differences" table.

use crate::annotation::{self, Kind};
use crate::genetic_code::GeneticCode;
use crate::model::{dna, SeqRecord};
use crate::num::{format as nf, grouped, plural};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum EffectKind {
    #[serde(rename = "synonymous substitution")] Synonymous,
    #[serde(rename = "amino-acid substitution")] Missense,
    #[serde(rename = "stop codon")] Stop,
    #[serde(rename = "loss of the stop codon")] StopLost,
    #[serde(rename = "frameshift")] Frameshift,
    #[serde(rename = "in frame")] InFrame,
    #[serde(rename = "touches the CDS boundary")] Boundary,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProteinEffect { pub feature: String, pub kind: EffectKind, pub label: String }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CloneDifference {
    pub kind: Kind, pub position: i64,
    pub reference: Vec<u8>,
    pub clone: Vec<u8>,
    pub label: String, pub effects: Vec<ProteinEffect>,
}
impl CloneDifference {
    pub fn key(&self) -> String {
        let k = serde_json::to_value(self.kind).ok().and_then(|v| v.as_str().map(String::from)).unwrap_or_default();
        format!("{}|{}|{}|{}", k, self.position, String::from_utf8_lossy(&self.reference), String::from_utf8_lossy(&self.clone))
    }
    pub fn full_label(&self) -> String {
        if self.effects.is_empty() { return self.label.clone(); }
        format!("{} ({})", self.label, self.effects.iter().map(|e| format!("{}: {}", e.feature, e.label)).collect::<Vec<_>>().join("; "))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Status {
    #[serde(rename = "compared")] Compared,
    #[serde(rename = "too long to align")] TooLong,
    #[serde(rename = "does not resemble the reference")] Unrelated,
    #[serde(rename = "empty sequence")] Empty,
}
impl Status { fn raw(&self) -> &'static str { match self { Status::Compared => "compared", Status::TooLong => "too long to align", Status::Unrelated => "does not resemble the reference", Status::Empty => "empty sequence" } } }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CloneRow {
    pub id: i64, pub name: String, pub length: i64, pub circular: bool, pub status: Status, pub flipped: bool, pub identity: f64,
    pub differences: Vec<CloneDifference>, pub covered_start: i64, pub covered_length: i64, pub reference_length: i64,
    pub overhang_start: i64, pub overhang_end: i64, pub ambiguous: i64, pub notes: Vec<String>,
}
impl CloneRow {
    pub fn clean(&self) -> bool { self.status == Status::Compared && self.differences.is_empty() }
    pub fn covers_all(&self) -> bool { self.status == Status::Compared && self.covered_length >= self.reference_length }
    pub fn coverage(&self) -> f64 { if self.reference_length > 0 { self.covered_length.min(self.reference_length) as f64 / self.reference_length as f64 * 100.0 } else { 0.0 } }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Shared { pub difference: CloneDifference, pub rows: Vec<i64>, pub clones: Vec<String> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Settings { pub max_length: i64, pub max_differences_per100: f64, pub anchor_length: i64, pub anchor_probes: i64, pub shared_min: i64, pub list_limit: i64 }
impl Default for Settings { fn default() -> Self { Settings { max_length: 60_000, max_differences_per100: 5.0, anchor_length: 20, anchor_probes: 16, shared_min: 2, list_limit: 12 } } }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CloneSummary { pub reference: SeqRecord, pub rows: Vec<CloneRow>, pub shared: Vec<Shared>, pub settings: Settings }
impl CloneSummary {
    pub fn compared(&self) -> usize { self.rows.iter().filter(|r| r.status == Status::Compared).count() }
    pub fn clean_count(&self) -> usize { self.rows.iter().filter(|r| r.clean()).count() }
    pub fn clean_whole(&self) -> usize { self.rows.iter().filter(|r| r.clean() && r.covers_all()).count() }
}

pub fn compare(reference: &SeqRecord, clones: &[SeqRecord], s: &Settings) -> CloneSummary {
    let frames = coding_frames(reference);
    let idx: Vec<(usize, &SeqRecord)> = clones.iter().enumerate().collect();
    // The clones are independent: the (quadratic) alignments run in parallel, the order of the rows is preserved.
    let rows: Vec<CloneRow> = crate::par::map(&idx, |(i, c)| build(c, *i as i64, reference, &frames, s));
    let mut by_key: HashMap<String, (CloneDifference, Vec<i64>)> = HashMap::new();
    for line in rows.iter().filter(|r| r.status == Status::Compared) {
        for d in &line.differences { by_key.entry(d.key()).or_insert_with(|| (d.clone(), vec![])).1.push(line.id); }
    }
    let need = s.shared_min.max(2) as usize;
    let mut shared: Vec<(String, Shared)> = by_key.into_iter().filter(|(_, e)| e.1.len() >= need).map(|(k, (d, r))| {
        let clones = r.iter().map(|&i| rows[i as usize].name.clone()).collect();
        (k, Shared { difference: d, rows: r, clones })
    }).collect();
    shared.sort_by(|a, b| (a.1.difference.position, &a.0).cmp(&(b.1.difference.position, &b.0)));
    CloneSummary { reference: reference.clone(), rows, shared: shared.into_iter().map(|x| x.1).collect(), settings: s.clone() }
}

pub fn row(clone: &SeqRecord, index: i64, reference: &SeqRecord, s: &Settings) -> CloneRow { build(clone, index, reference, &coding_frames(reference), s) }

#[derive(Clone)]
struct Piece { kind: Kind, a: i64, first: Vec<u8>, second: Vec<u8> }
struct Raw { kind: Kind, position: i64, reference: Vec<u8>, clone: Vec<u8> }

fn rotate(v: &[u8], at: usize) -> Vec<u8> { let mut o = v[at..].to_vec(); o.extend_from_slice(&v[..at]); o }
fn is_gap(k: Kind) -> bool { k == Kind::Insertion || k == Kind::Deletion }

fn build(clone: &SeqRecord, index: i64, r: &SeqRecord, frames: &[Frame], s: &Settings) -> CloneRow {
    let (n, m) = (r.length(), clone.length());
    let skipped = |status: Status, identity: f64, notes: Vec<String>| CloneRow { id: index, name: clone.name.clone(), length: m, circular: clone.circular, status,
        flipped: false, identity, differences: vec![], covered_start: 0, covered_length: 0, reference_length: n, overhang_start: 0, overhang_end: 0, ambiguous: 0, notes };
    if n <= 0 || m <= 0 { return skipped(Status::Empty, 0.0, vec![]); }
    let too_long = format!("length {} nt is over the alignment limit ({} nt)", grouped(n.max(m)), grouped(s.max_length));
    if n > s.max_length || m > s.max_length { return skipped(Status::TooLong, 0.0, vec![too_long]); }

    let mut notes: Vec<String> = vec![];
    let (mut x, mut y) = (r.bases.clone(), clone.bases.clone());
    let (mut cut, mut turned, mut whole_circle) = (0i64, false, false);
    if r.circular {
        if let Some(anchor) = find_anchor(&clone.bases, &r.bases, s) {
            turned = anchor.reverse;
            if turned { y = dna::reverse_complement(&y); }
            if let Some(c) = anchor.cut.filter(|_| !clone.circular) {
                cut = c;
                notes.push("the clone fits several copies of a repeat in the reference: the place was chosen by the alignment with the fewest differences".into());
            } else if clone.circular {
                cut = anchor.reference;
                y = rotate(&y, anchor.clone as usize);
                whole_circle = true;
            } else {
                let start = (anchor.reference - anchor.clone).rem_euclid(n);
                let end = (anchor.last_reference + (m - anchor.last_clone)) % n;
                if anchor.clone == 0 { cut = start; }
                else if anchor.last_clone == m - s.anchor_length { cut = end; }
                else {
                    notes.push(format!("the clone’s ends are not tied to the ring exactly (differences or repeats in the first and last {} nt): check differences at the very ends of the clone by hand", s.anchor_length));
                    if m >= n { cut = start; } else { let free = (start - end).rem_euclid(n); cut = (end + free / 2) % n; }
                }
            }
            if cut > 0 { x = rotate(&x, cut as usize); }
        } else {
            notes.push(format!("the clone could not be tied to the ring (no exact matches of {} nt): compared from the reference’s origin, crossing the origin is not taken into account", s.anchor_length));
        }
    } else if clone.circular {
        notes.push("the reference is linear and the clone circular: the clone is compared as written, from its own origin".into());
    }

    // A circular clone anchored to the circle covers the whole reference — a global alignment. A linear clone may
    // cover only part of the reference: unpaired ends of the reference are not penalised, otherwise inside a repeat
    // it pays off to attach the edge of the clone to the far copy and get a spurious deletion (review, §4.7).
    let pair = if whole_circle { annotation::align(&x, &y, s.max_length) } else { annotation::align_within(&x, &y, s.max_length) };
    let Some(alignment) = pair else { return skipped(Status::TooLong, 0.0, vec![too_long]) };
    let flipped = turned != alignment.flipped;
    let mut pieces: Vec<Piece> = alignment.blocks.into_iter().map(|b| Piece { kind: b.kind, a: b.a, first: b.first, second: b.second }).collect();

    let (mut overhang_start, mut overhang_end) = (0i64, 0i64);
    if !whole_circle {
        let mut changed = true;
        while changed {
            changed = false;
            while pieces.last().map_or(false, |p| is_gap(p.kind)) { overhang_end += pieces.pop().unwrap().second.len() as i64; }
            if slide_tail(&mut pieces) { changed = true; }
        }
        changed = true;
        let mut start = 0usize;
        while changed {
            changed = false;
            while start < pieces.len() && is_gap(pieces[start].kind) { overhang_start += pieces[start].second.len() as i64; start += 1; }
            if slide_head(&mut pieces[start..]) { changed = true; }
        }
        pieces.drain(..start);
    }
    let (Some(head), Some(tail)) = (pieces.first().cloned(), pieces.last().cloned()) else {
        notes.push("not a single base of the clone aligned to the reference".into());
        return skipped(Status::Unrelated, 0.0, notes);
    };

    let (mut matches, mut mismatches, mut gaps) = (0i64, 0i64, 0i64);
    for p in &pieces {
        match p.kind {
            Kind::Match => matches += p.first.len() as i64,
            Kind::Mismatch => mismatches += p.first.len() as i64,
            Kind::Insertion => gaps += p.second.len() as i64,
            Kind::Deletion => gaps += p.first.len() as i64,
        }
    }
    let columns = matches + mismatches + gaps;
    let identity = if columns > 0 { matches as f64 / columns as f64 * 100.0 } else { 0.0 };

    let mask = dna::iupac_mask();
    let mut raw: Vec<Raw> = vec![];
    let mut ambiguous = 0i64;
    for p in &pieces {
        match p.kind {
            Kind::Match => {}
            Kind::Mismatch => for i in 0..p.first.len() {
                let (was, now) = (p.first[i], p.second[i]);
                if mask[was as usize] & mask[now as usize] != 0 { ambiguous += 1; continue; }
                raw.push(Raw { kind: Kind::Mismatch, position: (cut + p.a + i as i64) % n, reference: vec![was], clone: vec![now] });
            },
            Kind::Insertion => raw.push(Raw { kind: Kind::Insertion, position: (cut + p.a) % n, reference: vec![], clone: p.second.clone() }),
            Kind::Deletion => raw.push(Raw { kind: Kind::Deletion, position: (cut + p.a) % n, reference: p.first.clone(), clone: vec![] }),
        }
    }

    let pairs = matches + mismatches;
    let density = if pairs > 0 { raw.len() as f64 / pairs as f64 * 100.0 } else { 0.0 };
    if !(pairs > 0 && density <= s.max_differences_per100) {
        let count = plural(raw.len() as i64, "difference", "differences", "differences");
        notes.push(format!("{} per {} aligned bases — above the threshold {} per 100", count, grouped(pairs), nf(s.max_differences_per100, 1)));
        return skipped(Status::Unrelated, identity, notes);
    }

    let mut changed_bases = r.bases.clone();
    let mut has_subs = false;
    for d in raw.iter().filter(|d| d.kind == Kind::Mismatch) { changed_bases[d.position as usize] = d.clone[0]; has_subs = true; }
    let substituted: Vec<Vec<u8>> = frames.iter().map(|f| if has_subs { translated(&read_frame(&changed_bases, f), f.phase, f.code, f.start_rule) } else { f.protein.clone() }).collect();
    let mut numbered: Vec<(usize, CloneDifference)> = raw.iter().enumerate().map(|(order, d)| {
        let effects = frames.iter().enumerate().filter_map(|(i, f)| protein_effect(d, f, &substituted[i], n)).collect();
        (order, CloneDifference { kind: d.kind, position: d.position, reference: d.reference.clone(), clone: d.clone.clone(), label: make_label(d, n), effects })
    }).collect();
    numbered.sort_by(|a, b| (a.1.position, a.0).cmp(&(b.1.position, b.0)));

    if overhang_start + overhang_end > 0 {
        notes.push(format!("the clone has bases at its edges with no partner in the reference: {} before the covered region and {} after it", overhang_start, overhang_end));
    }
    if ambiguous > 0 {
        notes.push(format!("ambiguous bases compatible with the reference (N and other IUPAC codes): {} — not counted as differences", ambiguous));
    }
    CloneRow { id: index, name: clone.name.clone(), length: m, circular: clone.circular, status: Status::Compared, flipped, identity,
        differences: numbered.into_iter().map(|x| x.1).collect(),
        covered_start: if whole_circle { 0 } else { (cut + head.a) % n },
        covered_length: if whole_circle { n } else { tail.a + tail.first.len() as i64 - head.a },
        reference_length: n, overhang_start, overhang_end, ambiguous, notes }
}

fn make_label(d: &Raw, n: i64) -> String {
    match d.kind {
        Kind::Insertion => format!("insertion of {} nt after {}", d.clone.len(), if d.position == 0 { n } else { d.position }),
        Kind::Deletion => format!("deletion of {} nt from {}", d.reference.len(), d.position + 1),
        _ => format!("{}{}{}", String::from_utf8_lossy(&d.reference), d.position + 1, String::from_utf8_lossy(&d.clone)),
    }
}

fn slide_tail(p: &mut [Piece]) -> bool {
    let c = p.len();
    if c < 2 || p[c - 1].kind != Kind::Match { return false; }
    let (gap, run) = (p[c - 2].clone(), p[c - 1].clone());
    if !is_gap(gap.kind) { return false; }
    let deletion = gap.kind == Kind::Deletion;
    let bases = if deletion { &gap.first } else { &gap.second };
    let k = run.first.len();
    if k > bases.len() || bases[..k] != run.first[..] { return false; }
    let mut moved = bases[k..].to_vec(); moved.extend_from_slice(&run.first);
    p[c - 2] = Piece { kind: Kind::Match, a: gap.a, first: run.first.clone(), second: run.first.clone() };
    p[c - 1] = Piece { kind: gap.kind, a: gap.a + k as i64, first: if deletion { moved.clone() } else { vec![] }, second: if deletion { vec![] } else { moved } };
    true
}

fn slide_head(p: &mut [Piece]) -> bool {
    if p.len() < 2 || p[0].kind != Kind::Match { return false; }
    let (run, gap) = (p[0].clone(), p[1].clone());
    if !is_gap(gap.kind) { return false; }
    let deletion = gap.kind == Kind::Deletion;
    let bases = if deletion { &gap.first } else { &gap.second };
    let k = run.first.len();
    if k > bases.len() || bases[bases.len() - k..] != run.first[..] { return false; }
    let mut moved = run.first.clone(); moved.extend_from_slice(&bases[..bases.len() - k]);
    p[0] = Piece { kind: gap.kind, a: run.a, first: if deletion { moved.clone() } else { vec![] }, second: if deletion { vec![] } else { moved } };
    p[1] = Piece { kind: Kind::Match, a: if deletion { run.a + bases.len() as i64 } else { run.a }, first: run.first.clone(), second: run.first };
    true
}

/// The place of the clone on the circle. `clone`/`reference` and `last_clone`/`last_reference` are the first and the
/// last probe that agree with the chosen diagonal. `cut` is where to cut the circle when there are several places
/// (a repeat): in the longest gap that touches none of them, so that the alignment itself picks the best place.
struct Anchor { clone: i64, reference: i64, last_clone: i64, last_reference: i64, reverse: bool, cut: Option<i64> }

/// The largest number of occurrences of a probe that is still taken into account (a probe inside a many-fold repeat
/// does not pin down a place).
const PROBE_PLACES: usize = 8;

/// Anchoring the clone to the circle by probes voting for a diagonal (the shift of the clone relative to the
/// reference). Previously the first and the last probe with a single occurrence were taken, without checking that
/// they point at the same place: a probe covering a real substitution matched somewhere else, the circle was cut in
/// the middle of the real place of the clone, and the clone landed on a foreign copy of a repeat (acceptance set,
/// §4.7: RE000, RE003, RE201; c02 and c03 — a clone in one of four 1.7 kb copies, not a single probe is unique).
/// Votes for diagonals less than `anchor_length` apart are added together (indels in the clone).
fn find_anchor(clone: &[u8], reference: &[u8], s: &Settings) -> Option<Anchor> {
    let (n, m, k) = (reference.len() as i64, clone.len() as i64, s.anchor_length);
    if k <= 0 || m < k || n < k { return None; }
    let mut text = reference.to_vec(); text.extend_from_slice(&reference[..(k - 1) as usize]);
    let count = s.anchor_probes.max(1);
    let near = |a: i64, b: i64| { let d = (a - b).rem_euclid(n); d.min(n - d) < k };
    let mut best: Option<(i64, Anchor)> = None;
    for reverse in [false, true] {
        let y = if reverse { dna::reverse_complement(clone) } else { clone.to_vec() };
        // (probe position in the clone, place in the reference, diagonal)
        let mut hits: Vec<(i64, i64, i64)> = vec![];
        for j in 0..count {
            let q = if count == 1 { 0 } else { j * (m - k) / (count - 1) };
            let places = all_places(&y[q as usize..(q + k) as usize], &text, n as usize, PROBE_PLACES);
            for p in places { hits.push((q, p, (p - q).rem_euclid(n))); }
        }
        if hits.is_empty() { continue; }
        // A probe casts one vote for a diagonal, however many of its occurrences fall on it.
        let support = |d: i64| -> i64 {
            let mut qs: Vec<i64> = hits.iter().filter(|h| near(h.2, d)).map(|h| h.0).collect();
            qs.dedup(); qs.len() as i64
        };
        let mut diagonals: Vec<(i64, i64)> = hits.iter().map(|h| (support(h.2), h.2)).collect();
        diagonals.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        let (votes, d) = diagonals[0];
        if best.as_ref().map_or(false, |b| b.0 >= votes) { continue; }
        let agree: Vec<&(i64, i64, i64)> = hits.iter().filter(|h| near(h.2, d)).collect();
        let f = agree.iter().min_by_key(|h| h.0).unwrap();
        let l = agree.iter().max_by_key(|h| h.0).unwrap();
        // Other places with the same number of votes are copies of a repeat: the cut goes outside all such places.
        let mut rivals: Vec<i64> = vec![d];
        for &(v, e) in &diagonals { if v == votes && rivals.iter().all(|&r| !near(r, e)) { rivals.push(e); } }
        let cut = if rivals.len() > 1 && m < n { free_cut(&rivals, m, n) } else { None };
        best = Some((votes, Anchor { clone: f.0, reference: f.1, last_clone: l.0, last_reference: l.1, reverse, cut }));
    }
    best.map(|b| b.1)
}

/// The middle of the longest stretch of the circle not covered by any of the clone places `[d, d + m)`.
fn free_cut(places: &[i64], m: i64, n: i64) -> Option<i64> {
    let mut covered = vec![false; n as usize];
    for &d in places { for t in 0..m { covered[((d + t).rem_euclid(n)) as usize] = true; } }
    let start = covered.iter().position(|&c| c)?;
    let (mut best, mut run, mut run_start) = ((0i64, 0i64), 0i64, 0i64);
    for t in 1..=n {
        let p = ((start as i64 + t) % n) as usize;
        if !covered[p] { if run == 0 { run_start = p as i64; } run += 1; if run > best.0 { best = (run, run_start); } } else { run = 0; }
    }
    if best.0 == 0 { None } else { Some((best.1 + best.0 / 2) % n) }
}

/// All occurrences of `needle` starting in `[0, starts)`, if there are no more than `limit` of them (otherwise none).
fn all_places(needle: &[u8], text: &[u8], starts: usize, limit: usize) -> Vec<i64> {
    let finder = memchr::memmem::Finder::new(needle);
    let hay = &text[..(starts + needle.len() - 1).min(text.len())];
    let out: Vec<i64> = finder.find_iter(hay).take(limit + 1).map(|x| x as i64).collect();
    if out.len() > limit { vec![] } else { out }
}

struct Frame { name: String, positions: Vec<usize>, reverse: Vec<bool>, offset: HashMap<i64, usize>, phase: usize, code: &'static GeneticCode, start_rule: bool, bases: Vec<u8>, protein: Vec<u8> }

fn coding_frames(r: &SeqRecord) -> Vec<Frame> {
    let n = r.length();
    let mut out = vec![];
    for f in r.features.iter().filter(|f| f.kind == "CDS") {
        let (mut positions, mut reverse): (Vec<usize>, Vec<bool>) = (vec![], vec![]);
        for s in &f.segments {
            if s.start < 0 || s.end < 0 || s.start > n || s.end > n || s.start == s.end { continue; }
            let mut part: Vec<usize> = if s.start < s.end { (s.start as usize..s.end as usize).collect() } else { (s.start as usize..n as usize).chain(0..s.end as usize).collect() };
            if s.strand < 0 { part.reverse(); }
            reverse.extend(std::iter::repeat(s.strand < 0).take(part.len()));
            positions.extend(part);
        }
        let phase = (f.qualifier("codon_start").and_then(|v| v.parse::<i64>().ok()).unwrap_or(1) - 1).clamp(0, 2) as usize;
        if positions.len() < phase + 3 { continue; }
        let mut offset = HashMap::new();
        for (i, &p) in positions.iter().enumerate() { offset.entry(p as i64).or_insert(i); }
        let code = GeneticCode::with(f.qualifier("transl_table").and_then(|v| v.parse::<i64>().ok()).unwrap_or(1));
        let start_rule = phase == 0 && !f.partial_five_prime();
        let bases: Vec<u8> = positions.iter().zip(&reverse).map(|(&p, &rv)| if rv { dna::complement(r.bases[p]) } else { r.bases[p] }).collect();
        let protein = translated(&bases, phase, code, start_rule);
        out.push(Frame { name: f.name(), positions, reverse, offset, phase, code, start_rule, bases, protein });
    }
    out
}

fn read_frame(bases: &[u8], f: &Frame) -> Vec<u8> { f.positions.iter().zip(&f.reverse).map(|(&p, &rv)| if rv { dna::complement(bases[p]) } else { bases[p] }).collect() }

fn translated(cds: &[u8], phase: usize, code: &GeneticCode, start_rule: bool) -> Vec<u8> {
    if cds.len() < phase + 3 { return vec![]; }
    let mut out = code.translate(&cds[phase..], false).into_bytes();
    if start_rule && !out.is_empty() && code.start_kind(cds[0], cds[1], cds[2]).0 { out[0] = b'M'; }
    out
}

const AMINO_LETTERS: &[u8] = b"ARNDCQEGHILKMFPSTWYVUOBZJX*";
const AMINO_NAMES: [&str; 27] = ["Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", "Leu", "Lys", "Met", "Phe",
    "Pro", "Ser", "Thr", "Trp", "Tyr", "Val", "Sec", "Pyl", "Asx", "Glx", "Xle", "Xaa", "Ter"];

pub fn amino_name(letter: u8) -> String {
    match AMINO_LETTERS.iter().position(|&c| c == letter) { Some(i) => AMINO_NAMES[i].into(), None => String::from_utf8_lossy(&[letter]).into_owned() }
}

fn protein_effect(d: &Raw, f: &Frame, substituted: &[u8], n: i64) -> Option<ProteinEffect> {
    let eff = |kind, label: String| Some(ProteinEffect { feature: f.name.clone(), kind, label });
    match d.kind {
        Kind::Match => None,
        Kind::Mismatch => {
            let &offset = f.offset.get(&d.position)?;
            if offset < f.phase { return None; }
            let codon = (offset - f.phase) / 3;
            if codon >= f.protein.len() || codon >= substituted.len() { return None; }
            let (was, now) = (f.protein[codon], substituted[codon]);
            let place = format!("{}{}", amino_name(was), codon + 1);
            if was == now { return eff(EffectKind::Synonymous, place + "="); }
            if now == b'*' { return eff(EffectKind::Stop, place + "Ter"); }
            if was == b'*' { return eff(EffectKind::StopLost, place + &amino_name(now)); }
            eff(EffectKind::Missense, place + &amino_name(now))
        }
        Kind::Deletion => {
            let count = d.reference.len();
            let offsets: Vec<usize> = (0..count).filter_map(|k| f.offset.get(&((d.position + k as i64) % n)).copied()).collect();
            let (low, high) = (*offsets.iter().min()?, *offsets.iter().max()?);
            if offsets.len() != count || high - low + 1 != count { return eff(EffectKind::Boundary, "crosses the CDS boundary".into()); }
            let mut cds = f.bases.clone();
            cds.drain(low..=high);
            Some(indel_effect(f, &cds, -(count as i64)))
        }
        Kind::Insertion => {
            let &before = f.offset.get(&((d.position - 1 + n) % n))?;
            let &after = f.offset.get(&(d.position % n))?;
            if (before as i64 - after as i64).abs() != 1 { return None; }
            let mut cds = f.bases.clone();
            if after > before { cds.splice(after..after, d.clone.iter().copied()); }
            else { cds.splice(before..before, dna::reverse_complement(&d.clone)); }
            Some(indel_effect(f, &cds, d.clone.len() as i64))
        }
    }
}

fn indel_effect(f: &Frame, cds: &[u8], shift: i64) -> ProteinEffect {
    let now = translated(cds, f.phase, f.code, f.start_rule);
    let mut i = 0;
    while i < f.protein.len().min(now.len()) && f.protein[i] == now[i] { i += 1; }
    let eff = |kind, label: String| ProteinEffect { feature: f.name.clone(), kind, label };
    if shift % 3 != 0 {
        return eff(EffectKind::Frameshift, if i < f.protein.len() { format!("{}{}fs", amino_name(f.protein[i]), i + 1) } else { "frameshift near the end of the CDS".into() });
    }
    let old_stop = f.protein.iter().position(|&c| c == b'*').unwrap_or(f.protein.len()) as i64;
    let new_stop = now.iter().position(|&c| c == b'*').unwrap_or(now.len()) as i64;
    if new_stop < old_stop + shift / 3 { return eff(EffectKind::Stop, format!("stop codon (codon {})", new_stop + 1)); }
    eff(EffectKind::InFrame, format!("{} {} aa (from codon {})", if shift < 0 { "deletion" } else { "insertion" }, shift.abs() / 3, i + 1))
}

// MARK: report

pub fn span(start: i64, length: i64, n: i64) -> String {
    if length <= 0 || n <= 0 { return "—".into(); }
    let end = start + length;
    if end <= n { return format!("{}..{}", grouped(start + 1), grouped(end)); }
    format!("{}..{}, 1..{}", grouped(start + 1), grouped(n), grouped(end - n))
}

fn cell(t: &str) -> String { t.replace('|', "/").replace('\n', " ") }

const MONTHS: [&str; 12] = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December"];

/// Markdown report. `date` is (year, month 1–12, day).
pub fn markdown(summary: &CloneSummary, date: (i64, i64, i64)) -> String {
    let (r, s) = (&summary.reference, &summary.settings);
    let n = r.length();
    let mut out = format!("# Clones compared with the reference “{}”\n\n", r.name);
    out += &format!("{} {} {} · GCLab\n\n", date.2, MONTHS[(date.1.clamp(1, 12) - 1) as usize], date.0);
    out += "## Reference\n\n";
    out += &format!("- Length: {} bp, {}\n", grouped(n), if r.circular { "circular" } else { "linear" });
    let coding: Vec<_> = r.features.iter().filter(|f| f.kind == "CDS").collect();
    if coding.is_empty() { out += "- CDS not annotated: the effect of the differences on the protein was not assessed\n"; }
    else {
        let names = coding.iter().take(8).map(|f| cell(&f.name())).collect::<Vec<_>>().join(", ");
        out += &format!("- CDS: {} ({}{})\n", coding.len(), names, if coding.len() > 8 { ", …" } else { "" });
    }
    out += "\n## Clones\n\n";
    out += &format!("- Total: {}, compared: {}\n", summary.rows.len(), summary.compared());
    out += &format!("- Without differences: {}, of them covering the whole reference: {}\n\n", summary.clean_count(), summary.clean_whole());
    out += "| Clone | Length | Strand | Reference region | Identity | Differences |\n|---|---|---|---|---|---|\n";
    let limit = s.list_limit.max(1) as usize;
    for line in &summary.rows {
        let name = if line.name.is_empty() { "—".to_string() } else { cell(&line.name) };
        if line.status != Status::Compared {
            out += &format!("| {} | {} nt | — | {} | — | — |\n", name, grouped(line.length), line.status.raw());
            continue;
        }
        let mut found = "no".to_string();
        if !line.differences.is_empty() {
            found = line.differences.iter().take(limit).map(|d| cell(&d.full_label())).collect::<Vec<_>>().join("; ");
            if line.differences.len() > limit { found += &format!("; … (total {})", line.differences.len()); }
        }
        out += &format!("| {} | {} nt | {} | ", name, grouped(line.length), if line.flipped { "reverse" } else { "forward" });
        out += &format!("{} | {}% | {} |\n", span(line.covered_start, line.covered_length, n), nf(line.identity, 3), found);
    }
    out += "\n## Shared differences\n\n";
    if summary.shared.is_empty() { out += "No difference repeats across several clones.\n"; }
    else {
        out += "| Difference | In the protein | Clones | Which |\n|---|---|---|---|\n";
        for item in &summary.shared {
            let d = &item.difference;
            let in_protein = if d.effects.is_empty() { "—".to_string() } else { d.effects.iter().map(|e| cell(&format!("{}: {}", e.feature, e.label))).collect::<Vec<_>>().join("; ") };
            let names = item.clones.iter().map(|c| cell(c)).collect::<Vec<_>>().join(", ");
            out += &format!("| {} | {} | {} | {} |\n", cell(&d.label), in_protein, item.clones.len(), names);
        }
        out += "\nThe same difference in several clones more often means an error in the reference or a common ancestor of the clones (the template) than independent mutations.\n";
    }
    out += "\n## What to check by hand\n\n";
    let mut checks: Vec<String> = vec![];
    if !summary.shared.is_empty() { checks.push(format!("Shared differences ({}): compare the reference with the original map and with the template the clones came from.", summary.shared.len())); }
    let mut linear_diff = false;
    for line in &summary.rows {
        let name = format!("«{}»", if line.name.is_empty() { "—".to_string() } else { cell(&line.name) });
        let why = || if line.notes.is_empty() { String::new() } else { format!(" ({})", line.notes.join("; ")) };
        match line.status {
            Status::Compared => {
                if !line.covers_all() {
                    checks.push(format!("{}: read the region {} ({}% of the reference) — the rest was not checked by this clone.", name, span(line.covered_start, line.covered_length, n), nf(line.coverage(), 1)));
                }
                let mut broken = vec![];
                for d in &line.differences { for e in &d.effects {
                    if matches!(e.kind, EffectKind::Frameshift | EffectKind::Stop | EffectKind::StopLost | EffectKind::Boundary) { broken.push(format!("{} ({}: {})", d.label, e.feature, e.label)); }
                } }
                if !broken.is_empty() {
                    checks.push(format!("{}: protein broken — {}. Make sure it is not a reading error.", name, cell(&broken.iter().take(limit).cloned().collect::<Vec<_>>().join("; "))));
                }
                if !line.circular && !line.differences.is_empty() { linear_diff = true; }
                for note in &line.notes { checks.push(format!("{}: {}.", name, note)); }
            }
            Status::Unrelated => checks.push(format!("{}: does not resemble the reference{}. Check that this is the right file and the right colony.", name, why())),
            Status::TooLong => checks.push(format!("{}: not compared — too long to align{}.", name, why())),
            Status::Empty => checks.push(format!("{}: empty sequence.", name)),
        }
    }
    if linear_diff { checks.push("Check differences in linear reads, especially near their ends, against the chromatogram: the comparison uses the finished sequence and does not see the signal quality.".into()); }
    if checks.is_empty() { out += "No remarks.\n"; } else { for c in &checks { out += &format!("- {}\n", c); } }
    out += "\n## How it was calculated\n\n";
    out += "- Each clone is aligned to the whole reference on both strands; “Identity” is the share of matching positions in the covered region, insertions and deletions count as mismatches.\n";
    out += &format!("- A clone counts as a different sequence if it has more than {} differences per 100 aligned bases; molecules longer than {} nt are not compared.\n", nf(s.max_differences_per100, 1), grouped(s.max_length));
    if r.circular {
        out += &format!("- The reference is circular: before alignment it is cut outside the region covered by the clone (the clone’s place is found from exact matches of {} nt), so a different origin in the clone and reads across the origin are handled. Not handled: a linear clone longer than the ring (more than one turn) — the excess is shown as an overhanging end.\n", s.anchor_length);
    } else { out += "- The reference is linear: a circular clone is compared as written, from its own origin.\n"; }
    out += "- Insertions and deletions in repeats stand where the alignment put them.\n";
    if !coding.is_empty() { out += "- Protein: substitutions in one codon are assessed together, each insertion and deletion separately; two insertions or deletions that restore the frame together are shown as two frameshifts.\n"; }
    out
}
