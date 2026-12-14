//! Writing SnapGene (.dna).

use crate::model::{SeqFeature, SeqRecord};
use crate::Error;
use serde::{Deserialize, Serialize};

const COOKIE_FIELDS: [u16; 3] = [1, 13, 11];
const INTEGER_QUALIFIERS: &[&str] = &["codon_start", "transl_table"];
pub const PRIMER_NOTE_PREFIX: &str = "sequence: ";
/// The partial-end flags (`<` and `>` in a GenBank location). A feature in SnapGene's XML has no place of its own for
/// them, so they are written as the qualifiers `partial_start="true"` and `partial_end="true"` — the same names as the
/// attributes in GFF3 (`seqio_formats::gff3`); when a .dna file is read, such qualifiers become flags again. SnapGene
/// shows them as ordinary feature qualifiers.
pub const PARTIAL_START_KEY: &str = "partial_start";
pub const PARTIAL_END_KEY: &str = "partial_end";
/// An insertion site (a zero-length feature): .dna has no empty ranges, so a single base is written plus a `zero_length`
/// qualifier (the same name as the attribute in GFF3): "true" means the point after that base, "before" the point before
/// it (used only for point 0, which has no base to its left).
pub const ZERO_LENGTH_KEY: &str = "zero_length";
const OWN_PACKETS: [u8; 4] = [0x09, 0x00, 0x0A, 0x05];

fn err_too_long(n: usize) -> Error {
    Error::typed("SnapGeneWriteError", serde_json::json!({"packetTooLong": {"_0": n}}),
        &format!("Пакет SnapGene не записать: {n} байт не помещаются в четырёхбайтовую длину"))
}

pub fn write(r: &SeqRecord, original: Option<&[u8]>) -> Result<Vec<u8>, Error> {
    let mut cookie = b"SnapGene".to_vec();
    for v in COOKIE_FIELDS { cookie.extend_from_slice(&v.to_be_bytes()); }
    let mut dna = Vec::with_capacity(r.bases.len() + 1);
    dna.push(dna_flags(r));
    dna.extend_from_slice(&r.bases);
    let (fx, px) = annotation_xml(r);
    let mut own: Vec<(u8, Vec<u8>)> = vec![(0x00, dna)];
    if let Some(f) = fx { own.push((0x0A, f.into_bytes())); }
    if let Some(p) = px { own.push((0x05, p.into_bytes())); }
    let mut out = Vec::with_capacity(r.bases.len() + 256 + original.map_or(0, |o| o.len()));
    append(0x09, &cookie, &mut out)?;
    let mut written: Vec<u8> = vec![];
    for (t, payload) in packets(original) {
        if t == 0x09 { continue; }
        if OWN_PACKETS.contains(&t) {
            if !written.contains(&t) { if let Some(m) = own.iter().find(|m| m.0 == t) { append(m.0, &m.1, &mut out)?; } }
            if !written.contains(&t) { written.push(t); }
            continue;
        }
        append(t, payload, &mut out)?;
    }
    for m in &own { if !written.contains(&m.0) { append(m.0, &m.1, &mut out)?; } }
    Ok(out)
}

pub fn packets(data: Option<&[u8]>) -> Vec<(u8, &[u8])> {
    let Some(b) = data else { return vec![] };
    if b.len() < 13 || b[0] != 0x09 || &b[5..13] != b"SnapGene" { return vec![]; }
    let mut out = vec![];
    let mut i = 0;
    while i + 5 <= b.len() {
        let len = u32::from_be_bytes([b[i + 1], b[i + 2], b[i + 3], b[i + 4]]) as usize;
        let (start, end) = (i + 5, i + 5 + len);
        if end > b.len() { break; }
        out.push((b[i], &b[start..end]));
        i = end;
    }
    out
}

fn append(t: u8, payload: &[u8], out: &mut Vec<u8>) -> Result<(), Error> {
    let n = u32::try_from(payload.len()).map_err(|_| err_too_long(payload.len()))?;
    out.push(t);
    out.extend_from_slice(&n.to_be_bytes());
    out.extend_from_slice(payload);
    Ok(())
}

pub fn dna_flags(r: &SeqRecord) -> u8 {
    let mut f = 0u8;
    if r.circular { f |= 0x01; }
    if !r.molecule.to_lowercase().starts_with("ss-") { f |= 0x02; }
    f
}

pub fn annotation_xml(r: &SeqRecord) -> (Option<String>, Option<String>) {
    let (mut features, mut primers): (Vec<String>, Vec<String>) = (vec![], vec![]);
    for f in &r.features {
        if let Some(p) = primer(f, r.length(), r.circular) { primers.push(primer_xml(&p, primers.len())); continue; }
        let ranges = top_strand_ranges(f, r.length(), r.circular);
        if ranges.is_empty() {
            if let Some((range, mark)) = zero_length_range(f, r.length()) {
                let mut g = f.clone();
                g.qualifiers.retain(|q| q.key != ZERO_LENGTH_KEY);
                g.qualifiers.push(crate::model::SeqQualifier::new(ZERO_LENGTH_KEY, Some(mark)));
                features.push(feature_xml(&g, &[range], features.len()));
            }
            continue;
        }
        features.push(feature_xml(f, &ranges, features.len()));
    }
    let head = "<?xml version=\"1.0\"?>";
    let fx = if features.is_empty() { None } else { Some(format!("{head}<Features nextValidID=\"{}\">{}</Features>", features.len(), features.concat())) };
    let px = if primers.is_empty() { None } else { Some(format!("{head}<Primers nextValidID=\"{}\">{}</Primers>", primers.len(), primers.concat())) };
    (fx, px)
}

/// A feature that is a single insertion point: a one-base range and the mark for the `zero_length` qualifier.
fn zero_length_range(f: &SeqFeature, length: i64) -> Option<((i64, i64), &'static str)> {
    if f.segments.len() != 1 || f.segments[0].length() != 0 || length < 1 { return None; }
    let at = f.segments[0].start;
    if at < 0 || at > length { return None; }
    if at >= 1 { Some(((at - 1, at), "true")) } else { Some(((0, 1), "before")) }
}

pub fn top_strand_ranges(f: &SeqFeature, length: i64, circular: bool) -> Vec<(i64, i64)> {
    let valid: Vec<_> = f.segments.iter().filter(|s| s.start >= 0 && s.start < s.end && s.end <= length).collect();
    let top: Vec<_> = if f.strand() < 0 { valid.into_iter().rev().collect() } else { valid };
    let mut out: Vec<(i64, i64)> = vec![];
    for s in top {
        if circular {
            if let Some(&last) = out.last() {
                if last.1 == length && s.start == 0 && s.end <= last.0 { let k = out.len() - 1; out[k] = (last.0, s.end); continue; }
            }
        }
        out.push((s.start, s.end));
    }
    out
}

fn feature_xml(f: &SeqFeature, ranges: &[(i64, i64)], id: usize) -> String {
    let mut s = format!("<Feature recentID=\"{id}\" name=\"{}\"", xml_attribute(&f.name()));
    if f.strand() > 0 { s += " directionality=\"1\""; } else if f.strand() < 0 { s += " directionality=\"2\""; }
    s += &format!(" type=\"{}\">", xml_attribute(&f.kind));
    for r in ranges { s += &format!("<Segment range=\"{}-{}\" type=\"standard\"/>", r.0 + 1, r.1); }
    let mut keys: Vec<&str> = vec![];
    let mut values: Vec<Vec<Option<&str>>> = vec![];
    for q in &f.qualifiers {
        if q.key == "label" { continue; }
        // A qualifier of the same name is not repeated when the flag is set: the flag is written below.
        if (f.partial_start && q.key == PARTIAL_START_KEY) || (f.partial_end && q.key == PARTIAL_END_KEY) { continue; }
        match keys.iter().position(|k| *k == q.key) {
            Some(i) => values[i].push(q.value.as_deref()),
            None => { keys.push(&q.key); values.push(vec![q.value.as_deref()]); }
        }
    }
    for (i, key) in keys.iter().enumerate() {
        s += &format!("<Q name=\"{}\">", xml_attribute(key));
        for v in &values[i] {
            let Some(t) = v else { s += "<V/>"; continue };
            let digits = !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit());
            if digits && INTEGER_QUALIFIERS.contains(key) { s += &format!("<V int=\"{t}\"/>"); }
            else { s += &format!("<V text=\"{}\"/>", xml_attribute(t)); }
        }
        s += "</Q>";
    }
    for (flag, key) in [(f.partial_start, PARTIAL_START_KEY), (f.partial_end, PARTIAL_END_KEY)] {
        if flag { s += &format!("<Q name=\"{key}\"><V text=\"true\"/></Q>"); }
    }
    s + "</Feature>"
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PrimerEntry { pub name: Option<String>, pub sequence: String, pub start: i64, pub end: i64, pub reverse: bool }

pub fn primer(f: &SeqFeature, length: i64, circular: bool) -> Option<PrimerEntry> {
    if f.kind != "primer_bind" || f.strand() == 0 { return None; }
    let (mut name, mut sequence): (Option<String>, Option<String>) = (None, None);
    for q in &f.qualifiers {
        let v = q.value.as_ref()?;
        if q.key == "label" && name.is_none() { name = Some(v.clone()); }
        else if q.key == "note" && sequence.is_none() && v.starts_with(PRIMER_NOTE_PREFIX) { sequence = Some(v[PRIMER_NOTE_PREFIX.len()..].to_string()); }
        else { return None; }
    }
    let bases = sequence.filter(|s| !s.is_empty())?;
    let r = top_strand_ranges(f, length, circular);
    if r.len() != 1 { return None; }
    Some(PrimerEntry { name, sequence: bases, start: r[0].0, end: r[0].1, reverse: f.strand() < 0 })
}

fn primer_xml(p: &PrimerEntry, id: usize) -> String {
    let mut s = format!("<Primer recentID=\"{id}\"");
    if let Some(n) = &p.name { s += &format!(" name=\"{}\"", xml_attribute(n)); }
    s += &format!(" sequence=\"{}\">", xml_attribute(&p.sequence));
    s += &format!("<BindingSite location=\"{}-{}\" boundStrand=\"{}\"/>", p.start, p.end - 1, if p.reverse { 1 } else { 0 });
    s + "</Primer>"
}

pub fn xml_attribute(t: &str) -> String {
    let mut out = String::with_capacity(t.len() + 8);
    for u in t.chars() {
        match u {
            '&' => out += "&amp;", '<' => out += "&lt;", '>' => out += "&gt;", '"' => out += "&quot;",
            '\n' => out += "&#10;", '\r' => out += "&#13;", '\t' => out += "&#9;",
            _ => { let v = u as u32; if v < 0x20 || v == 0xFFFE || v == 0xFFFF { continue; } out.push(u); }
        }
    }
    out
}
