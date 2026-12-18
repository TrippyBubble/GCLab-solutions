//! Sanger sequencing: reading and writing .ab1 files (ABIF, the Applied Biosystems 2006 specification) and the
//! alignment of reads to a sequence.

use crate::model::{dna, SeqRecord};
use crate::Error;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct SangerTrace {
    pub name: String,
    #[serde(with = "crate::json::ascii")] pub bases: Vec<u8>,
    #[serde(with = "crate::json::ascii")] pub qualities: Vec<u8>,
    pub peaks: Vec<i64>,
    pub channels: Vec<Vec<i16>>,
}

impl SangerTrace {
    pub fn has_signal(&self) -> bool { self.channels.first().is_some_and(|c| !c.is_empty()) }
    pub fn samples(&self) -> i64 { self.channels.first().map_or(0, |c| c.len() as i64) }
    pub fn reverse_complemented(&self) -> SangerTrace {
        let mut t = self.clone();
        t.bases = dna::reverse_complement(&self.bases);
        t.qualities = self.qualities.iter().rev().copied().collect();
        // Peaks with no signal (the channels were not recorded) are mirrored about the last peak.
        let last = if self.has_signal() { self.samples() - 1 } else { self.peaks.iter().copied().max().unwrap_or(0) };
        t.peaks = self.peaks.iter().rev().map(|p| last - p).collect();
        if self.has_signal() {
            t.channels = [3usize, 2, 1, 0].iter().map(|&k| self.channels[k].iter().rev().copied().collect()).collect();
        }
        t
    }
    /// The region whose quality is at least the threshold: the segment with the largest sum of (Q − threshold).
    pub fn good_range(&self, threshold: i64) -> (i64, i64) {
        if self.qualities.len() != self.bases.len() || self.bases.is_empty() { return (0, self.bases.len() as i64); }
        let (mut best, mut range, mut sum, mut start) = (0i64, (0i64, 0i64), 0i64, 0i64);
        for (i, &q) in self.qualities.iter().enumerate() {
            sum += q as i64 - threshold;
            if sum <= 0 { sum = 0; start = i as i64 + 1; } else if sum > best { best = sum; range = (start, i as i64 + 1); }
        }
        range
    }
}

fn not_abif() -> Error { Error::typed("SangerError", serde_json::json!({"notABIF": {}}), "This is not a sequencer file in ABIF format (.ab1)") }
fn damaged(what: &str) -> Error { Error::typed("SangerError", serde_json::json!({"damaged": {"_0": what}}), &format!("The .ab1 file is damaged: {what}")) }

struct Entry { size: usize, length: usize, offset: usize, inline: [u8; 4], count: usize }

/// Peak positions in PLOC: usually 16 bits (type 4, short), and 32 bits (type 5, long) for long reads. A peak position
/// is never negative, so a 16-bit value is read as unsigned: positions up to 65,535 from files where they are written
/// as a short with overflow then stay correct.
const PLOC_SHORT_MAX: i64 = i16::MAX as i64;

pub fn parse(b: &[u8]) -> Result<SangerTrace, Error> {
    if b.len() < 34 || &b[..4] != b"ABIF" { return Err(not_abif()); }
    let u16_ = |o: usize| -> usize { (b[o] as usize) << 8 | b[o + 1] as usize };
    let u32_ = |o: usize| -> usize { (b[o] as usize) << 24 | (b[o + 1] as usize) << 16 | (b[o + 2] as usize) << 8 | b[o + 3] as usize };
    let entry = |o: usize| -> (String, Entry) {
        let name = String::from_utf8_lossy(&b[o..o + 4]).into_owned();
        (format!("{}{}", name, u32_(o + 4)), Entry { size: u16_(o + 10), count: u32_(o + 12), length: u32_(o + 16), offset: u32_(o + 20), inline: [b[o + 20], b[o + 21], b[o + 22], b[o + 23]] })
    };
    let root = entry(6).1;
    if !(root.count > 0 && root.count < 100_000 && root.offset + root.count * 28 <= b.len()) { return Err(damaged("directory beyond the end of the file")); }
    let mut dir: HashMap<String, Entry> = HashMap::new();
    for i in 0..root.count { let (k, e) = entry(root.offset + i * 28); dir.insert(k, e); }
    let bytes = |key: &str| -> Option<Vec<u8>> {
        let e = dir.get(key)?;
        if e.length <= 4 { return Some(e.inline[..e.length].to_vec()); }
        if e.offset + e.length > b.len() { return None; }
        Some(b[e.offset..e.offset + e.length].to_vec())
    };
    let shorts = |key: &str| -> Option<Vec<i16>> {
        let raw = bytes(key)?;
        if dir.get(key)?.size != 2 { return None; }
        Some((0..raw.len() / 2).map(|k| i16::from_be_bytes([raw[2 * k], raw[2 * k + 1]])).collect())
    };
    let peaks = |key: &str| -> Option<Vec<i64>> {
        let raw = bytes(key)?;
        match dir.get(key)?.size {
            2 => Some((0..raw.len() / 2).map(|k| u16::from_be_bytes([raw[2 * k], raw[2 * k + 1]]) as i64).collect()),
            4 => Some((0..raw.len() / 4).map(|k| i32::from_be_bytes([raw[4 * k], raw[4 * k + 1], raw[4 * k + 2], raw[4 * k + 3]]) as i64).collect()),
            _ => None,
        }
    };
    let mut t = SangerTrace { channels: vec![vec![]; 4], ..Default::default() };
    let called = bytes("PBAS2").or_else(|| bytes("PBAS1")).filter(|c| !c.is_empty()).ok_or_else(|| {
        // Fragment analysis files (.fsa, GeneMapper) carry the signal and the size standard, but no called bases.
        if dir.contains_key("DATA1") || dir.contains_key("DATA9") { damaged("no called bases (PBAS): this is a fragment-analysis file, not a sequencing read") }
        else { damaged("no called bases (PBAS)") }
    })?;
    // A non-printable byte inside PBAS becomes an N rather than being dropped: otherwise the qualities (PCON) and peaks
    // (PLOC) after it shifted by one position relative to the bases (acceptance set, item 5.3). A tail of such bytes is
    // padding.
    let end = called.iter().rposition(|&x| x > 32).map_or(0, |k| k + 1);
    // A letter is a base (on a number of instruments a lowercase letter means a low-confidence call; the confidence is
    // carried by PCON anyway, and the record stores bases in uppercase). A printable character that is not a letter
    // ('-', '*', a digit) is an unknown base N: the former case folding by the bitwise operation x & !0x20 turned it
    // into a control byte.
    t.bases = called[..end].iter().map(|&x| if x.is_ascii_alphabetic() { x.to_ascii_uppercase() } else { b'N' }).collect();
    let n = t.bases.len();
    // PCON is shorter than the bases: the known qualities are kept and the missing ones become Q0 ('quality unknown').
    if let Some(q) = bytes("PCON2").or_else(|| bytes("PCON1")) {
        if !q.is_empty() { let mut v: Vec<u8> = q.iter().take(n).copied().collect(); v.resize(n, 0); t.qualities = v; }
    }
    if let Some(p) = peaks("PLOC2").or_else(|| peaks("PLOC1")) { if p.len() >= n { t.peaks = p[..n].to_vec(); } }
    if let Some(s) = bytes("SMPL1") { if let Some(&len) = s.first() { if (len as usize) < s.len() { t.name = String::from_utf8_lossy(&s[1..=len as usize]).into_owned(); } } }
    let order = bytes("FWO_1").unwrap_or_else(|| b"GATC".to_vec());
    let mut channels = vec![vec![]; 4];
    for (k, &letter) in order.iter().take(4).enumerate() {
        let Some(index) = b"ACGT".iter().position(|&c| c == letter & !0x20) else { continue };
        let Some(signal) = shorts(&format!("DATA{}", 9 + k)) else { continue };
        channels[index] = signal;
    }
    let length = channels.iter().map(|c| c.len()).max().unwrap_or(0);
    // Channels are taken only as a complete, consistent set; the PLOC peaks do not depend on the channels and are kept in any case.
    if length > 0 && channels.iter().all(|c| c.len() == length) { t.channels = channels; }
    Ok(t)
}

pub fn write(t: &SangerTrace) -> Vec<u8> {
    let shorts = |v: &[i16]| -> Vec<u8> { v.iter().flat_map(|x| x.to_be_bytes()).collect() };
    let mut entries: Vec<(&str, usize, usize, usize, usize, Vec<u8>)> = vec![];
    entries.push(("PBAS", 1, 2, 1, t.bases.len(), t.bases.clone())); entries.push(("PBAS", 2, 2, 1, t.bases.len(), t.bases.clone()));
    if !t.qualities.is_empty() {
        // One quality per base; missing ones become Q0 ('unknown'), extra ones are discarded.
        let mut q: Vec<u8> = t.qualities.iter().take(t.bases.len()).copied().collect(); q.resize(t.bases.len(), 0);
        entries.push(("PCON", 1, 2, 1, q.len(), q.clone())); entries.push(("PCON", 2, 2, 1, q.len(), q));
    }
    if t.peaks.len() == t.bases.len() {
        // Positions up to 32,767 are written as the sequencers write them, in 16 bits (type 4, short); beyond that in 32
        // bits (type 5, long) rather than overflowing silently: 40,000 used to be written as −25,536 (acceptance set, item 5.3).
        let (ty, size, p) = if t.peaks.iter().all(|&x| (0..=PLOC_SHORT_MAX).contains(&x)) {
            (4, 2, shorts(&t.peaks.iter().map(|&x| x as i16).collect::<Vec<_>>()))
        } else {
            (5, 4, t.peaks.iter().flat_map(|&x| (x.clamp(i32::MIN as i64, i32::MAX as i64) as i32).to_be_bytes()).collect())
        };
        entries.push(("PLOC", 1, ty, size, t.peaks.len(), p.clone())); entries.push(("PLOC", 2, ty, size, t.peaks.len(), p));
    }
    // SMPL is a Pascal string (its length in a single byte): no more than 255 bytes, truncated at a UTF-8 character boundary.
    let mut cut = t.name.len().min(255);
    while !t.name.is_char_boundary(cut) { cut -= 1; }
    let name: Vec<u8> = t.name.as_bytes()[..cut].to_vec();
    let mut smpl = vec![name.len() as u8]; smpl.extend(&name);
    entries.push(("SMPL", 1, 18, 1, name.len() + 1, smpl));
    if t.has_signal() && t.channels.len() == 4 {
        entries.push(("FWO_", 1, 2, 1, 4, b"GATC".to_vec()));
        for (k, ch) in [2usize, 0, 3, 1].iter().enumerate() { entries.push(("DATA", 9 + k, 4, 2, t.channels[*ch].len(), shorts(&t.channels[*ch]))); }
    }
    let be = |v: usize, w: usize| -> Vec<u8> { (0..w).rev().map(|k| (v >> (8 * k)) as u8).collect() };
    let record = |name: &str, number: usize, ty: usize, size: usize, count: usize, length: usize, field: &[u8]| -> Vec<u8> {
        let mut v = name.as_bytes().to_vec(); v.extend(be(number, 4)); v.extend(be(ty, 2)); v.extend(be(size, 2)); v.extend(be(count, 4));
        v.extend(be(length, 4)); v.extend(field); v.extend(be(0, 4)); v
    };
    let (mut body, mut directory): (Vec<u8>, Vec<u8>) = (vec![], vec![]);
    let base = 128;
    for e in &entries {
        if e.5.len() <= 4 {
            let mut f = e.5.clone(); f.resize(4, 0);
            directory.extend(record(e.0, e.1, e.2, e.3, e.4, e.5.len(), &f));
        } else {
            directory.extend(record(e.0, e.1, e.2, e.3, e.4, e.5.len(), &be(base + body.len(), 4)));
            body.extend(&e.5);
        }
    }
    let mut out = b"ABIF".to_vec();
    out.extend(be(101, 2));
    out.extend(record("tdir", 1, 1023, 28, entries.len(), entries.len() * 28, &be(base + body.len(), 4)));
    out.resize(base, 0);
    out.extend(body); out.extend(directory);
    out
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ReadKind { #[serde(rename = "substitution")] Mismatch, #[serde(rename = "insertion")] Insertion, #[serde(rename = "deletion")] Deletion }
impl ReadKind { pub fn raw(&self) -> &'static str { match self { ReadKind::Mismatch => "substitution", ReadKind::Insertion => "insertion", ReadKind::Deletion => "deletion" } } }

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ReadDifference { pub kind: ReadKind, pub position: i64, pub reference: Vec<u8>, pub read: Vec<u8>, pub read_index: i64, pub quality: Option<i64>, pub doubtful: bool }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Column { pub reference: i64, pub read: i64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ReadAlignment {
    pub strand: i64, pub start: i64, pub length: i64, pub read_start: i64, pub read_end: i64, pub matches: i64,
    pub differences: Vec<ReadDifference>, pub columns: Vec<Column>,
}

impl ReadAlignment {
    pub fn identity(&self) -> f64 { if self.columns.is_empty() { 0.0 } else { self.matches as f64 / self.columns.len() as f64 * 100.0 } }
    pub fn confirmed(&self) -> Vec<ReadDifference> { self.differences.iter().filter(|d| !d.doubtful).cloned().collect() }
}

pub const K: usize = 11;
const CODE: [i8; 256] = { let mut t = [-1i8; 256]; t[65] = 0; t[67] = 1; t[71] = 2; t[84] = 3; t };
#[inline] fn code(b: u8) -> i8 { CODE[b as usize] }

/// A sequence prepared for alignment: the index of 11-mers is built once per batch of reads.
pub struct Reference { pub record: SeqRecord, text: Vec<u8>, index: HashMap<u32, Vec<u32>> }

impl Reference {
    pub fn new(r: &SeqRecord, longest_read: i64) -> Reference {
        let n = r.bases.len();
        let extra = if r.circular { n.min((longest_read + 200).max(0) as usize) } else { 0 };
        let mut text = r.bases.clone();
        text.extend_from_slice(&r.bases[..extra]);
        let mut index: HashMap<u32, Vec<u32>> = HashMap::with_capacity(text.len());
        let mask = (1usize << (2 * K)) - 1;
        let (mut key, mut valid) = (0usize, 0usize);
        for (i, &b) in text.iter().enumerate() {
            let c = code(b);
            if c < 0 { valid = 0; key = 0; continue; }
            key = ((key << 2) | c as usize) & mask; valid += 1;
            if valid >= K { index.entry(key as u32).or_default().push((i + 1 - K) as u32); }
        }
        Reference { record: r.clone(), text, index }
    }
}

pub fn align_trimmed(trace: &SangerTrace, reference: &Reference, threshold: i64) -> Option<ReadAlignment> {
    if trace.qualities.len() != trace.bases.len() { return align(trace, reference); }
    let good = trace.good_range(threshold);
    let count = good.1 - good.0;
    if !(count >= 40 && count < trace.bases.len() as i64) { return align(trace, reference); }
    let (g0, g1) = (good.0 as usize, good.1 as usize);
    let mut cut = trace.clone();
    cut.bases = trace.bases[g0..g1].to_vec();
    cut.qualities = trace.qualities[g0..g1].to_vec();
    if trace.peaks.len() == trace.bases.len() { cut.peaks = trace.peaks[g0..g1].to_vec(); }
    let Some(a) = align(&cut, reference) else { return align(trace, reference) };
    let differences = a.differences.iter().map(|d| ReadDifference { read_index: d.read_index + good.0, ..d.clone() }).collect();
    let delta = if a.strand > 0 { good.0 } else { trace.bases.len() as i64 - good.1 };
    Some(ReadAlignment { strand: a.strand, start: a.start, length: a.length, read_start: a.read_start + delta, read_end: a.read_end + delta, matches: a.matches,
        differences, columns: a.columns.iter().map(|c| Column { reference: c.reference, read: if c.read < 0 { -1 } else { c.read + delta } }).collect() })
}

pub fn align(trace: &SangerTrace, reference: &Reference) -> Option<ReadAlignment> {
    let r = &reference.record;
    let n = r.length();
    let read = &trace.bases;
    if (n as usize) < K || read.len() < 2 * K { return None; }
    let text = &reference.text;
    let index = &reference.index;
    let mask = (1usize << (2 * K)) - 1;
    let vote = |s: &[u8]| -> (i64, i64) {
        let mut counts: HashMap<i64, i64> = HashMap::new();
        let (mut key, mut valid) = (0usize, 0usize);
        for (i, &b) in s.iter().enumerate() {
            let c = code(b);
            if c < 0 { valid = 0; key = 0; continue; }
            key = ((key << 2) | c as usize) & mask; valid += 1;
            if valid < K { continue; }
            let Some(hits) = index.get(&(key as u32)) else { continue };
            if hits.len() > 50 { continue; }
            for &h in hits { *counts.entry((h as i64 - (i as i64 + 1 - K as i64)) >> 5).or_default() += 1; }
        }
        let mut best = (0i64, 0i64);
        for (&bin, &c) in &counts {
            let total = c + counts.get(&(bin - 1)).unwrap_or(&0) + counts.get(&(bin + 1)).unwrap_or(&0);
            if total > best.1 || (total == best.1 && bin < best.0 >> 5) { best = (bin << 5, total); }
        }
        best
    };
    let reverse = dna::reverse_complement(read);
    let (fv, rv) = (vote(read), vote(&reverse));
    let strand: i64 = if fv.1 >= rv.1 { 1 } else { -1 };
    let chosen = if strand > 0 { fv } else { rv };
    if chosen.1 < 3 { return None; }
    let s: &[u8] = if strand > 0 { read } else { &reverse };
    let quality: Vec<u8> = if trace.qualities.len() == read.len() { if strand > 0 { trace.qualities.clone() } else { trace.qualities.iter().rev().copied().collect() } } else { vec![] };
    let pad = 96i64;
    let lo = 0.max(chosen.0 - pad) as usize;
    let hi = (text.len() as i64).min(chosen.0 + s.len() as i64 + pad);
    if hi <= lo as i64 { return None; }
    let w = &text[lo..hi as usize];
    let (rows, cols) = (s.len(), w.len());
    let (mt, mm, open, ext) = (2i32, -4i32, -8i32, -2i32);
    let low = i32::MIN / 2;
    let mut previous = vec![0i32; cols + 1];
    let mut current = vec![0i32; cols + 1];
    let mut vertical = vec![low; cols + 1];
    let cw = cols + 1;
    let mut moves = vec![0u8; (rows + 1) * cw];
    let (mut best, mut best_row, mut best_col) = (0i32, 0usize, 0usize);
    for i in 1..=rows {
        let a = s[i - 1];
        let ca = code(a);
        current[0] = 0;
        let mut horizontal = low;
        for j in 1..=cols {
            let b = w[j - 1];
            let step = if a == b { mt } else if ca < 0 || code(b) < 0 { 0 } else { mm };
            let mut flags = 0u8;
            let (open_e, extend_e) = (current[j - 1] + open, horizontal + ext);
            if extend_e > open_e { horizontal = extend_e; flags |= 4; } else { horizontal = open_e; }
            let (open_f, extend_f) = (previous[j] + open, vertical[j] + ext);
            if extend_f > open_f { vertical[j] = extend_f; flags |= 8; } else { vertical[j] = open_f; }
            let mut value = previous[j - 1] + step;
            let mut mv = 1u8;
            if vertical[j] > value { value = vertical[j]; mv = 3; }
            if horizontal > value { value = horizontal; mv = 2; }
            if value <= 0 { value = 0; mv = 0; }
            current[j] = value; moves[i * cw + j] = flags | mv;
            if value > best { best = value; best_row = i; best_col = j; }
        }
        std::mem::swap(&mut previous, &mut current);
    }
    if best < 40 { return None; }
    let mut columns: Vec<Column> = vec![];
    let (mut i, mut j, mut state) = (best_row, best_col, 0u8);
    while i > 0 && j > 0 {
        let cell = moves[i * cw + j];
        if state == 0 {
            let m = cell & 3;
            if m == 0 { break; }
            if m == 1 { columns.push(Column { reference: (lo + j - 1) as i64, read: i as i64 - 1 }); i -= 1; j -= 1; } else { state = m; }
        } else if state == 2 {
            columns.push(Column { reference: (lo + j - 1) as i64, read: -1 }); if cell & 4 == 0 { state = 0; } j -= 1;
        } else {
            columns.push(Column { reference: -1, read: i as i64 - 1 }); if cell & 8 == 0 { state = 0; } i -= 1;
        }
    }
    columns.reverse();
    extend_ends(&mut columns, s, text, &quality);
    left_align(&mut columns, s, text);
    let first_ref = columns.iter().find(|c| c.reference >= 0)?.reference;
    let last_ref = columns.iter().rev().find(|c| c.reference >= 0)?.reference;
    let first_read = columns.iter().find(|c| c.read >= 0)?.read;
    let last_read = columns.iter().rev().find(|c| c.read >= 0)?.read;
    let original = |index: i64| if strand > 0 { index } else { read.len() as i64 - 1 - index };
    let worst = |a: i64, b: i64| -> Option<i64> { if quality.is_empty() { None } else { (a..=b).map(|k| quality[k as usize] as i64).min() } };
    let mut differences = vec![];
    let mut matches = 0i64;
    let mut c = 0usize;
    let mut next_ref = first_ref;
    while c < columns.len() {
        let col = columns[c];
        if col.reference >= 0 && col.read >= 0 {
            let (a, b) = (s[col.read as usize], text[col.reference as usize]);
            if a == b { matches += 1; } else {
                let q = worst(col.read, col.read);
                differences.push(ReadDifference { kind: ReadKind::Mismatch, position: col.reference % n, reference: vec![b], read: vec![a], read_index: original(col.read),
                    quality: q, doubtful: code(a) < 0 || q.unwrap_or(99) < 20 });
            }
            next_ref = col.reference + 1; c += 1;
        } else if col.reference < 0 {
            let mut e = c;
            while e < columns.len() && columns[e].reference < 0 { e += 1; }
            let (from, to) = (columns[c].read, columns[e - 1].read);
            let q = worst(from, to);
            let bases = s[from as usize..=to as usize].to_vec();
            let doubtful = bases.iter().any(|&x| code(x) < 0) || q.unwrap_or(99) < 20;
            differences.push(ReadDifference { kind: ReadKind::Insertion, position: next_ref % n, reference: vec![], read: bases, read_index: original(if strand > 0 { from } else { to }), quality: q, doubtful });
            c = e;
        } else {
            let mut e = c;
            while e < columns.len() && columns[e].read < 0 { e += 1; }
            let (from, to) = (columns[c].reference, columns[e - 1].reference);
            let left = (0..c).rev().find(|&k| columns[k].read >= 0).map(|k| columns[k].read).unwrap_or(first_read);
            let right = (e..columns.len()).find(|&k| columns[k].read >= 0).map(|k| columns[k].read).unwrap_or(last_read);
            let q = worst(left.min(right), left.max(right));
            differences.push(ReadDifference { kind: ReadKind::Deletion, position: from % n, reference: text[from as usize..=to as usize].to_vec(), read: vec![],
                read_index: original(if strand > 0 { left } else { right }), quality: q, doubtful: q.unwrap_or(99) < 20 });
            next_ref = to + 1; c = e;
        }
    }
    let covered = (last_ref - first_ref + 1).min(n);
    Some(ReadAlignment { strand, start: first_ref % n, length: covered, read_start: first_read, read_end: last_read + 1, matches, differences,
        columns: columns.iter().map(|c| Column { reference: if c.reference < 0 { -1 } else { c.reference % n }, read: c.read }).collect() })
}

/// The longest gap-free extension of a local alignment towards the end of the read that is still checked.
const END_EXTENSION: usize = 12;

/// Local alignment (+2 / −4) discards a substitution at the very edge of a read: a single mismatching letter among the
/// last two or three bases costs more than the matches beyond it. Inside a good-quality region such bases are real
/// data, so the alignment is extended without gaps towards the end of the read as long as the base quality is at least
/// 20 (when the qualities are known), and is accepted if there is no more than one mismatch per three bases (at least one).
fn extend_ends(columns: &mut Vec<Column>, s: &[u8], text: &[u8], quality: &[u8]) {
    let good = |k: usize| quality.is_empty() || quality[k] >= 20;
    if let Some(&first) = columns.first() {
        if first.reference >= 0 && first.read >= 0 {
            let (r0, q0) = (first.reference as usize, first.read as usize);
            let mut add = vec![];
            let mut k = 1;
            while k <= q0.min(r0).min(END_EXTENSION) && good(q0 - k) { add.push((r0 - k, q0 - k)); k += 1; }
            let m = add.iter().filter(|&&(r, q)| s[q] != text[r]).count();
            if !add.is_empty() && m <= 1.max(add.len() / 3) {
                let mut front: Vec<Column> = add.iter().rev().map(|&(r, q)| Column { reference: r as i64, read: q as i64 }).collect();
                front.append(columns);
                *columns = front;
            }
        }
    }
    if let Some(&last) = columns.last() {
        if last.reference >= 0 && last.read >= 0 {
            let (r1, q1) = (last.reference as usize, last.read as usize);
            let mut add = vec![];
            let mut k = 1;
            while k <= END_EXTENSION && q1 + k < s.len() && r1 + k < text.len() && good(q1 + k) { add.push((r1 + k, q1 + k)); k += 1; }
            let m = add.iter().filter(|&&(r, q)| s[q] != text[r]).count();
            if !add.is_empty() && m <= 1.max(add.len() / 3) {
                columns.extend(add.iter().map(|&(r, q)| Column { reference: r as i64, read: q as i64 }));
            }
        }
    }
}

/// Gaps are shifted to their leftmost position (VCF 4.3, section 5.2): an indel in a homogeneous region or a repeat is
/// written the same way whichever strand the read comes from.
fn left_align(columns: &mut [Column], s: &[u8], text: &[u8]) {
    let pair = |c: &Column| c.reference >= 0 && c.read >= 0;
    let mut c = 0;
    while c < columns.len() {
        if pair(&columns[c]) { c += 1; continue; }
        let del = columns[c].read < 0;
        let mut e = c;
        while e < columns.len() && !pair(&columns[e]) && (columns[e].read < 0) == del { e += 1; }
        let (mut a, mut b) = (c, e);
        while a > 0 && pair(&columns[a - 1]) {
            let p = columns[a - 1];
            if del {
                let last = columns[b - 1].reference;
                if text[p.reference as usize] != text[last as usize] { break; }
                for k in 0..(b - a) { columns[a - 1 + k] = Column { reference: p.reference + k as i64, read: -1 }; }
                columns[b - 1] = Column { reference: last, read: p.read };
            } else {
                let last = columns[b - 1].read;
                if s[p.read as usize] != s[last as usize] { break; }
                for k in 0..(b - a) { columns[a - 1 + k] = Column { reference: -1, read: p.read + k as i64 }; }
                columns[b - 1] = Column { reference: p.reference, read: last };
            }
            a -= 1; b -= 1;
        }
        c = e;
    }
}

/// The stretch of the molecule under the read interval [w0, w1) (the numbers are as in the original read).
pub fn reference_span(a: &ReadAlignment, w0: i64, w1: i64, read_length: i64, n: i64) -> Option<(i64, i64)> {
    if n <= 0 || w0 >= w1 { return None; }
    let forward = a.strand > 0;
    let (mut first, mut last) = (None, None);
    for c in &a.columns {
        if c.read < 0 || c.reference < 0 { continue; }
        let index = if forward { c.read } else { read_length - 1 - c.read };
        if index < w0 || index >= w1 { continue; }
        if first.is_none() { first = Some(c.reference); }
        last = Some(c.reference);
    }
    let (from, to) = (first?, last?);
    Some((from, (to - from + n) % n + 1))
}
