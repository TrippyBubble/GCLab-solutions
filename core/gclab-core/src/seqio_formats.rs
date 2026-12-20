//! GFF3 and the EMBL flat file.

use crate::model::{SeqFeature, SeqQualifier, SeqRecord, SeqSegment};
use crate::seqio::{bytes, err_bad_location, err_empty, err_not_sequence, fasta, format, genbank};
use crate::text::{self, trim_ws};
use crate::Error;
use std::collections::{HashMap, HashSet};

pub const GFF3_EXT: &[&str] = &["gff3", "gff"];
pub const EMBL_EXT: &[&str] = &["embl", "emb"];

/// Parsing of GFF3 and EMBL for `read` and `read_all`; None means a different format.
pub fn parse_extra(p: &[u8], ext: &str) -> Result<Option<Vec<SeqRecord>>, Error> {
    if p.starts_with(b"ID   ") || format::is(EMBL_EXT, ext) && bytes::contains(p, b"\nSQ   ") {
        return Ok(Some(embl::parse_all(p)?));
    }
    let fasta = p.iter().find(|&&b| b != 32 && b != 9 && b != 10 && b != 13) == Some(&62);
    if p.starts_with(b"##gff-version") || format::is(GFF3_EXT, ext) && !fasta {
        let mut all: Vec<SeqRecord> = gff3::parse_all(p)?.into_iter().filter(|r| !r.bases.is_empty()).collect();
        if all.is_empty() { return Err(err_empty()); }
        let c = all.len() as i64;
        for r in &mut all { r.records_in_file = c; }
        return Ok(Some(all));
    }
    Ok(None)
}

/// The file text to write; None means the extension is neither GFF3 nor EMBL and writing is left to the previous code.
pub fn write_extra(r: &SeqRecord, ext: &str) -> Option<String> {
    if format::is(GFF3_EXT, ext) { return Some(gff3::write(r)); }
    if format::is(EMBL_EXT, ext) { return Some(embl::write(r)); }
    if !format::is(format::FASTA, ext) && r.header_extra.iter().any(|b| embl::is_header_block(b)) {
        let mut g = r.clone();
        g.header_extra = embl::genbank_header(&r.header_extra);
        return Some(genbank::write(&g));
    }
    None
}

/// A segment whose end is less than its start is split in two.
fn split_at_origin(f: &SeqFeature, length: i64) -> SeqFeature {
    let mut f = f.clone();
    let mut segs = vec![];
    for s in &f.segments {
        if !(s.end < s.start && length > 0) { segs.push(*s); continue; }
        let mut parts: Vec<SeqSegment> = [SeqSegment::new(s.start, length, s.strand), SeqSegment::new(0, s.end, s.strand)]
            .into_iter().filter(|x| x.length() > 0).collect();
        if s.strand < 0 { parts.reverse(); }
        segs.extend(parts);
    }
    f.segments = segs;
    f
}

mod flat {
    pub fn wrap_words(t: &str, width: usize) -> Vec<String> {
        let mut lines = vec![];
        let mut line = String::new();
        for word in t.split(' ').filter(|w| !w.is_empty()) {
            if line.is_empty() { line = word.to_string(); }
            else if line.chars().count() + 1 + word.chars().count() <= width { line.push(' '); line.push_str(word); }
            else { lines.push(std::mem::take(&mut line)); line = word.to_string(); }
        }
        lines.push(line);
        lines
    }
}

pub mod gff3 {
    use super::*;

    pub const SOURCE_KEY: &str = "gff_source";
    pub const SCORE_KEY: &str = "gff_score";
    const PARTIAL_START_KEY: &str = "partial_start";
    const PARTIAL_END_KEY: &str = "partial_end";
    const ZERO_LENGTH_KEY: &str = "zero_length";
    /// An empty qualifier value: in GFF3 an attribute without a value is not allowed (`gt gff3validator` rejects it), so an
    /// empty string is written as a single escaped null byte and becomes empty again when read.
    const EMPTY_VALUE: &str = "\u{0}";
    const GENERATED_ID: &str = "gclab_join_";

    /// The tags to which the GFF3 specification (1.26, "Column 9: Attributes") gives a meaning. It reserves all other
    /// capitalised tags for itself; custom attributes must begin with a lower-case letter.
    const RESERVED_TAGS: &[&str] = &["ID", "Name", "Alias", "Parent", "Target", "Gap", "Derives_from", "Note", "Dbxref", "Ontology_term", "Is_circular"];

    /// Capitalised qualifiers whose original spelling is restored when reading: three from the INSDC table, three from NCBI
    /// (the GO annotation in GenBank records) and the ApE-specific ones (the feature colour in that application —
    /// ApEinfo_fwdcolor). For the rest, the first letter stays lower-case after a write to GFF3.
    const CAPITALISED_KEYS: &[&str] = &["EC_number", "PCR_conditions", "PCR_primers", "GO_component", "GO_function", "GO_process",
        "ApEinfo_fwdcolor", "ApEinfo_revcolor", "ApEinfo_label", "ApEinfo_graphicformat"];

    /// The first letter (ASCII) lower-cased: EC_number → eC_number, as in BioPerl and Prokka.
    fn lower_first(k: &str) -> String { let mut t = k.to_string(); t[..1].make_ascii_lowercase(); t }

    fn attribute_name(k: &str) -> String {
        match k {
            "label" => "Name".into(), "note" => "Note".into(), "db_xref" => "Dbxref".into(),
            _ if k.as_bytes().first().is_some_and(|b| b.is_ascii_uppercase()) && !RESERVED_TAGS.contains(&k) => lower_first(k),
            _ => k.into(),
        }
    }
    fn qualifier_name(k: &str) -> String {
        match k {
            "Name" => "label".into(), "Note" => "note".into(), "Dbxref" => "db_xref".into(),
            _ => CAPITALISED_KEYS.iter().find(|c| lower_first(c) == k).unwrap_or(&k).to_string(),
        }
    }

    const FLAGS: &[&str] = &["pseudo", "partial", "ribosomal_slippage", "trans_splicing", "environmental_sample",
        "focus", "germline", "macronuclear", "proviral", "rearranged", "transgenic"];

    const TERMS: &[(&str, &str)] = &[
        ("3'UTR", "three_prime_UTR"), ("5'UTR", "five_prime_UTR"), ("D-loop", "D_loop"),
        ("mat_peptide", "mature_protein_region"), ("misc_binding", "binding_site"), ("misc_difference", "sequence_difference"),
        ("misc_feature", "sequence_feature"), ("misc_structure", "sequence_secondary_structure"),
        ("mobile_element", "mobile_genetic_element"), ("modified_base", "modified_DNA_base"),
        ("prim_transcript", "primary_transcript"), ("primer_bind", "primer_binding_site"),
        ("protein_bind", "protein_binding_site"), ("rep_origin", "origin_of_replication"), ("sig_peptide", "signal_peptide"),
        ("unsure", "sequence_uncertainty"), ("variation", "sequence_alteration"),
        ("RBS", "ribosome_entry_site"), ("polyA_signal", "polyA_signal_sequence"), ("LTR", "long_terminal_repeat"),
        ("-10_signal", "minus_10_signal"), ("-35_signal", "minus_35_signal"), ("TATA_signal", "TATA_box"),
        ("GC_signal", "GC_rich_promoter_region"), ("regulatory", "regulatory_region"),
    ];

    pub fn ontology_term(key: &str) -> String { TERMS.iter().rev().find(|t| t.0 == key).map(|t| t.1).unwrap_or(key).to_string() }
    pub fn feature_key(term: &str) -> String { TERMS.iter().rev().find(|t| t.1 == term).map(|t| t.0).unwrap_or(term).to_string() }

    pub fn parse_str(t: &str) -> Result<SeqRecord, Error> { parse(t.as_bytes()) }
    pub fn parse_all_str(t: &str) -> Result<Vec<SeqRecord>, Error> { parse_all(t.as_bytes()) }

    pub fn parse(p: &[u8]) -> Result<SeqRecord, Error> { parse_all(p)?.into_iter().next().ok_or_else(err_empty) }

    struct Line {
        source: String, kind: String, start: i64, end: i64, score: String, strand: i64, phase: Option<i64>,
        attributes: Vec<SeqQualifier>, circular: bool, partial_start: bool, partial_end: bool, zero_length: bool,
    }

    pub fn parse_all(p: &[u8]) -> Result<Vec<SeqRecord>, Error> {
        let p = bytes::strip_bom(p);
        let n = p.len();
        let mut order: Vec<String> = vec![];
        let mut seen: HashSet<String> = HashSet::new();
        let mut note = |id: &str, order: &mut Vec<String>| { if seen.insert(id.to_string()) { order.push(id.to_string()); } };
        let mut lines: HashMap<String, Vec<Line>> = HashMap::new();
        let mut region_end: HashMap<String, i64> = HashMap::new();
        let mut fasta_start: Option<usize> = None;
        let mut i = 0;
        while i < n {
            let e = bytes::line_end(p, i);
            let from = i;
            i = bytes::next_line(p, e);
            let t = bytes::trim(p, from, e);
            if t.0 >= t.1 { continue; }
            if p[t.0] == 62 { fasta_start = Some(from); break; }
            if p[t.0] == 35 {
                let tx = bytes::string(p, t.0, t.1);
                if tx.starts_with("##FASTA") { fasta_start = Some(i); break; }
                let words: Vec<&str> = tx.split([' ', '\t']).filter(|w| !w.is_empty()).collect();
                if tx.starts_with("##gff-version") {
                    if words.len() > 1 && !words[1].starts_with('3') {
                        return Err(err_not_sequence(&format!("GFF version {}, only version 3 can be read", words[1])));
                    }
                } else if tx.starts_with("##sequence-region") && words.len() >= 4 {
                    if let (Some(a), Some(b)) = (text::parse_int(words[2]), text::parse_int(words[3])) {
                        let id = unescape(words[1]);
                        note(&id, &mut order);
                        if a == 1 { region_end.insert(id, b); }
                    }
                }
                continue;
            }
            // A line with an invalid location, or an incomplete line, costs one feature rather than the whole file — the
            // core behaves the same way on GenBank and EMBL.
            let Ok((id, parsed)) = line(&bytes::string(p, from, e)) else { continue };
            note(&id, &mut order);
            lines.entry(id).or_default().push(parsed);
        }
        let mut sequences: HashMap<String, SeqRecord> = HashMap::new();
        if let Some(from) = fasta_start {
            if from < n {
                match fasta::parse_all(&p[from..]) {
                    Ok(parsed) => for s in parsed {
                        let id = unescape(&s.name);
                        note(&id, &mut order);
                        sequences.entry(id).or_insert(s);
                    },
                    Err(e) if e.value.get("empty").is_some() => {}
                    Err(e) => return Err(e),
                }
            }
        }
        let mut out = vec![];
        let empty: Vec<Line> = vec![];
        for id in &order {
            let mut r = SeqRecord::default();
            r.name = id.clone();
            if let Some(s) = sequences.get(id) { r.bases = s.bases.clone(); r.definition = s.definition.clone(); }
            let own = lines.get(id).unwrap_or(&empty);
            let mut length = r.length();
            if length == 0 { length = *region_end.get(id).unwrap_or(&0); }
            if length == 0 { if let Some(l) = own.iter().find(|l| l.circular && l.start == 1) { length = l.end; } }
            r.circular = own.iter().any(|l| l.circular && l.start == 1);
            r.features = features(own, length);
            out.push(r);
        }
        if out.is_empty() { return Err(err_empty()); }
        let c = out.len() as i64;
        for r in &mut out { r.records_in_file = c; }
        Ok(out)
    }

    fn line(t: &str) -> Result<(String, Line), Error> {
        let cols: Vec<&str> = t.split('\t').collect();
        if cols.len() < 8 { return Err(err_not_sequence(text::prefix(t, 40))); }
        let (Some(mut start), Some(mut end)) = (text::parse_int(trim_ws(cols[3])), text::parse_int(trim_ws(cols[4]))) else {
            return Err(err_bad_location(text::prefix(t, 60)));
        };
        if start < 1 || end < 1 { return Err(err_bad_location(text::prefix(t, 60))); }
        if end < start { std::mem::swap(&mut start, &mut end); }
        let mut quals = attributes(if cols.len() > 8 { cols[8] } else { "" });
        let mut take = |key: &str| -> bool {
            let found = quals.iter().any(|q| q.key == key && q.value.as_deref() == Some("true"));
            if found { quals.retain(|q| q.key != key); }
            found
        };
        let circular = take("Is_circular");
        let partial_start = take(PARTIAL_START_KEY);
        let partial_end = take(PARTIAL_END_KEY);
        let zero_length = take(ZERO_LENGTH_KEY);
        let strand = if cols[6] == "+" { 1 } else if cols[6] == "-" { -1 } else { 0 };
        let mut phase = text::parse_int(trim_ws(cols[7]));
        if let Some(v) = phase { if !(0..=2).contains(&v) { phase = None; } }
        let parsed = Line { source: unescape(cols[1]), kind: feature_key(&unescape(cols[2])), start, end, score: unescape(cols[5]),
            strand, phase, attributes: quals, circular, partial_start, partial_end, zero_length };
        Ok((unescape(cols[0]), parsed))
    }

    fn attributes(field: &str) -> Vec<SeqQualifier> {
        let mut out = vec![];
        if field == "." { return out; }
        for part in field.split(';').filter(|x| !x.is_empty()) {
            let item = part.trim_start_matches(' ');
            if item.is_empty() { continue; }
            let Some(eq) = item.find('=') else {
                let key = unescape(item);
                out.push(SeqQualifier { key: qualifier_name(&key), value: None });
                continue;
            };
            let tag = unescape(&item[..eq]);
            let key = qualifier_name(&tag);
            for raw in item[eq + 1..].split(',') {
                let value = unescape(raw);
                let value = if value == EMPTY_VALUE { String::new() } else { value };
                let flag = FLAGS.contains(&key.as_str()) && value == "true";
                out.push(SeqQualifier { key: key.clone(), value: if flag { None } else { Some(value) } });
            }
        }
        out
    }

    fn features(lines: &[Line], length: i64) -> Vec<SeqFeature> {
        struct Draft { feature: SeqFeature, top: Vec<SeqSegment>, phases: Vec<Option<i64>>, source: String, score: String }
        let mut drafts: Vec<Draft> = vec![];
        let mut by_id: HashMap<String, usize> = HashMap::new();
        for l in lines {
            if l.circular && l.kind == "region" && l.attributes.is_empty() && l.source == "." && l.score == "." && l.start == 1
                && (length == 0 || l.end == length) { continue; }
            let mut segs = vec![SeqSegment::new(l.start - 1, l.end, l.strand)];
            if l.zero_length {
                segs = vec![SeqSegment::new(l.end, l.end, l.strand)];
            } else if length > 0 && l.end > length && l.start <= length {
                segs = vec![SeqSegment::new(l.start - 1, length, l.strand), SeqSegment::new(0, l.end - length, l.strand)];
            }
            let id = l.attributes.iter().find(|q| q.key == "ID").and_then(|q| q.value.clone());
            if let Some(id) = &id {
                if let Some(&k) = by_id.get(&format!("{}\t{}", l.kind, id)) {
                    drafts[k].top.extend(segs);
                    drafts[k].phases.push(l.phase);
                    for q in &l.attributes { if !drafts[k].feature.qualifiers.contains(q) { drafts[k].feature.qualifiers.push(q.clone()); } }
                    if l.partial_start { drafts[k].feature.partial_start = true; }
                    if l.partial_end { drafts[k].feature.partial_end = true; }
                    continue;
                }
                by_id.insert(format!("{}\t{}", l.kind, id), drafts.len());
            }
            let mut f = SeqFeature::new(&l.kind, vec![]);
            f.qualifiers = l.attributes.clone();
            f.partial_start = l.partial_start;
            f.partial_end = l.partial_end;
            drafts.push(Draft { feature: f, top: segs, phases: vec![l.phase], source: l.source.clone(), score: l.score.clone() });
        }
        drafts.into_iter().map(|d| {
            let mut f = d.feature;
            let minus = d.top.iter().all(|s| s.strand < 0);
            f.segments = if minus { d.top.iter().rev().copied().collect() } else { d.top.clone() };
            let lead = if minus { d.phases.last().copied().flatten() } else { d.phases.first().copied().flatten() };
            if f.kind == "CDS" && f.qualifier("codon_start").is_none() {
                if let Some(lead) = lead { if lead > 0 { f.qualifiers.push(SeqQualifier::new("codon_start", Some(&(lead + 1).to_string()))); } }
            }
            if d.source != "." && !d.source.is_empty() { f.qualifiers.push(SeqQualifier::new(SOURCE_KEY, Some(&d.source))); }
            if d.score != "." && !d.score.is_empty() { f.qualifiers.push(SeqQualifier::new(SCORE_KEY, Some(&d.score))); }
            if let Some(k) = f.qualifiers.iter().position(|q| q.key == "ID" && q.value.as_deref().unwrap_or("").starts_with(GENERATED_ID)) { f.qualifiers.remove(k); }
            f
        }).collect()
    }

    pub fn write(r: &SeqRecord) -> String {
        let seqid = escape(if r.name.is_empty() { "sequence" } else { &r.name }, Column::Seqid);
        let mut out = String::from("##gff-version 3\n");
        if r.length() > 0 { out += &format!("##sequence-region {} 1 {}\n", seqid, r.length()); }
        let features: Vec<SeqFeature> = r.features.iter().map(|f| split_at_origin(f, r.length())).filter(|f| !f.segments.is_empty()).collect();
        let mut landmark: Option<usize> = None;
        if r.circular && r.length() > 0 {
            landmark = features.iter().position(|f| {
                (f.kind == "source" || f.kind == "region") && f.segments.len() == 1
                    && f.segments[0].start == 0 && f.segments[0].end == r.length() && !attribute_pairs(f).is_empty()
            });
            if landmark.is_none() { out += &format!("{}\t.\tregion\t1\t{}\t.\t.\t.\tIs_circular=true\n", seqid, r.length()); }
        }
        let mut used: HashSet<String> = HashSet::new();
        let mut generated = 0;
        for (index, f) in features.iter().enumerate() {
            let minus = f.segments.iter().all(|s| s.strand < 0);
            let top: Vec<SeqSegment> = if minus { f.segments.iter().rev().copied().collect() } else { f.segments.clone() };
            let mut pairs = attribute_pairs(f);
            if let Some(k) = pairs.iter().position(|p| p.0 == "ID") {
                let mut id = pairs[k].1[0].clone();
                if used.contains(&id) {
                    let mut copy = 2;
                    while used.contains(&format!("{id}.{copy}")) { copy += 1; }
                    id = format!("{id}.{copy}");
                }
                used.insert(id.clone());
                pairs[k].1[0] = id;
            } else if top.len() > 1 {
                let mut id;
                loop { generated += 1; id = format!("{GENERATED_ID}{generated}"); if !used.contains(&id) { break; } }
                used.insert(id.clone());
                pairs.insert(0, ("ID".to_string(), vec![id]));
            }
            if f.partial_start { pairs.push((PARTIAL_START_KEY.into(), vec!["true".into()])); }
            if f.partial_end { pairs.push((PARTIAL_END_KEY.into(), vec!["true".into()])); }
            if f.segments.iter().all(|s| s.length() == 0) { pairs.push((ZERO_LENGTH_KEY.into(), vec!["true".into()])); }
            if Some(index) == landmark { pairs.push(("Is_circular".into(), vec!["true".into()])); }
            let column9 = if pairs.is_empty() { ".".to_string() } else {
                pairs.iter().map(|(k, vs)| format!("{}={}", escape(k, Column::Attribute), vs.iter().map(|v| escape(v, Column::Attribute)).collect::<Vec<_>>().join(","))).collect::<Vec<_>>().join(";")
            };
            let is_cds = f.kind == "CDS";
            let mut phases = vec![0i64; f.segments.len()];
            if is_cds {
                let codon_start = f.qualifier("codon_start").and_then(text::parse_int).unwrap_or(1);
                let mut phase = if (1..=3).contains(&codon_start) { codon_start - 1 } else { 0 };
                for (k, s) in f.segments.iter().enumerate() {
                    phases[k] = phase;
                    phase = ((phase - s.length()) % 3 + 3) % 3;
                }
            }
            let source = f.qualifier(SOURCE_KEY).unwrap_or("");
            let score = f.qualifier(SCORE_KEY).unwrap_or("");
            let kind = if f.kind.is_empty() { ".".to_string() } else { escape(&ontology_term(&f.kind), Column::Other) };
            for (k, s) in top.iter().enumerate() {
                let start = if s.length() == 0 { s.start.max(1) } else { s.start + 1 };
                let end = if s.length() == 0 { s.start.max(1) } else { s.end };
                let phase = if is_cds { phases[if minus { top.len() - 1 - k } else { k }].to_string() } else { ".".to_string() };
                out += &seqid; out.push('\t');
                out += &if source.is_empty() { ".".to_string() } else { escape(source, Column::Other) };
                out += &format!("\t{kind}\t{start}\t{end}\t");
                out += &if score.is_empty() { ".".to_string() } else { escape(score, Column::Other) };
                out += if s.strand > 0 { "\t+\t" } else if s.strand < 0 { "\t-\t" } else { "\t.\t" };
                out += &phase; out.push('\t'); out += &column9; out.push('\n');
            }
        }
        if r.length() > 0 {
            let definition = r.definition.replace('\n', " ").replace('\r', " ");
            out += &format!("##FASTA\n>{}{}\n", seqid, if definition.is_empty() { String::new() } else { format!(" {definition}") });
            for c in r.bases.chunks(60) { out += &String::from_utf8_lossy(c); out.push('\n'); }
        }
        out
    }

    fn attribute_pairs(f: &SeqFeature) -> Vec<(String, Vec<String>)> {
        let mut pairs: Vec<(String, Vec<String>)> = vec![];
        for q in &f.qualifiers {
            if q.key == SOURCE_KEY || q.key == SCORE_KEY { continue; }
            let key = attribute_name(&q.key);
            let mut value = q.value.clone().unwrap_or_else(|| "true".into());
            if value.is_empty() { value = EMPTY_VALUE.into(); }
            if let Some(k) = pairs.iter().position(|p| p.0 == key) { pairs[k].1.push(value); } else { pairs.push((key, vec![value])); }
        }
        pairs
    }

    #[derive(PartialEq, Clone, Copy)]
    pub enum Column { Seqid, Attribute, Other }

    const HEX: &[u8] = b"0123456789ABCDEF";

    pub fn escape(s: &str, column: Column) -> String {
        let allowed = |b: u8| b.is_ascii_alphanumeric() || b".:^*$@!+_?-|".contains(&b);
        let mut out = Vec::with_capacity(s.len());
        for b in s.bytes() {
            let mut plain = b >= 32 && b != 127 && b != 37;
            if column == Column::Attribute && (b == 59 || b == 61 || b == 38 || b == 44) { plain = false; }
            if column == Column::Seqid { plain = allowed(b); }
            if plain { out.push(b); } else { out.push(37); out.push(HEX[(b >> 4) as usize]); out.push(HEX[(b & 15) as usize]); }
        }
        String::from_utf8_lossy(&out).into_owned()
    }

    pub fn unescape(s: &str) -> String {
        if !s.contains('%') { return s.to_string(); }
        let b = s.as_bytes();
        let mut out = Vec::with_capacity(b.len());
        let hv = |c: u8| -> Option<u8> { match c { 48..=57 => Some(c - 48), 65..=70 => Some(c - 55), 97..=102 => Some(c - 87), _ => None } };
        let mut i = 0;
        while i < b.len() {
            if b[i] == 37 && i + 2 < b.len() {
                if let (Some(h), Some(l)) = (hv(b[i + 1]), hv(b[i + 2])) { out.push(h << 4 | l); i += 3; continue; }
            }
            out.push(b[i]); i += 1;
        }
        String::from_utf8_lossy(&out).into_owned()
    }
}

pub mod embl {
    use super::*;

    pub fn parse_str(t: &str) -> Result<SeqRecord, Error> { parse(t.as_bytes()) }

    pub fn parse_all(p: &[u8]) -> Result<Vec<SeqRecord>, Error> {
        let p = bytes::strip_bom(p);
        let mut out = vec![];
        let (mut start, mut i) = (0usize, 0usize);
        let n = p.len();
        while i < n {
            let e = bytes::line_end(p, i);
            let next = bytes::next_line(p, e);
            if e - i >= 2 && p[i] == 47 && p[i + 1] == 47 && (e - i == 2 || p[i + 2] == 32) {
                if let Ok(r) = parse(&p[start..next.min(n)]) { out.push(r); }
                start = next;
            }
            i = next;
        }
        if start < n { if let Ok(t) = parse(&p[start..]) { out.push(t); } }
        if out.is_empty() { out.push(parse(p)?); }
        let c = out.len() as i64;
        for r in &mut out { r.records_in_file = c; }
        Ok(out)
    }

    fn is_date(d: &str) -> bool {
        let c: Vec<char> = d.chars().collect();
        c.len() == 11 && c[0].is_ascii_digit() && c[1].is_ascii_digit() && c[2] == '-'
            && c[3..6].iter().all(|x| x.is_ascii_uppercase()) && c[6] == '-' && c[7..11].iter().all(|x| x.is_ascii_digit())
    }

    pub fn parse(p: &[u8]) -> Result<SeqRecord, Error> {
        let p = bytes::strip_bom(p);
        let mut r = SeqRecord::default();
        let n = p.len();
        let mut block: Vec<String> = vec![];
        let mut definition: Vec<String> = vec![];
        let mut date_lines: Vec<String> = vec![];
        let mut date_at = 0usize;
        let (mut version_number, mut version_line): (Option<String>, Option<String>) = (None, None);
        let mut table: Vec<u8> = vec![];
        let mut seq: Vec<u8> = Vec::with_capacity(n / 2);
        let (mut in_sequence, mut saw_id) = (false, false);
        let (mut records, mut ended) = (0i64, false);
        let mut i = 0;
        macro_rules! flush { () => { if !block.is_empty() { r.header_extra.push(block.join("\n")); block.clear(); } } }
        while i < n {
            let e = bytes::line_end(p, i);
            let lo = i;
            i = bytes::next_line(p, e);
            if e - lo >= 2 && p[lo] == 47 && p[lo + 1] == 47 {
                if e - lo == 2 || p[lo + 2] == 32 { records += 1; }
                ended = true;
            }
            if ended { continue; }
            if in_sequence {
                for &c in &p[lo..e] { let b = c & !0x20; if (65..=90).contains(&b) { seq.push(if b == 85 { 84 } else { b }); } }
                continue;
            }
            if !(e - lo >= 2 && (65..=90).contains(&p[lo]) && (65..=90).contains(&p[lo + 1]) && (e - lo == 2 || p[lo + 2] == 32)) { continue; }
            if p[lo] == 70 && p[lo + 1] == 84 {
                flush!();
                if e - lo > 2 { table.extend_from_slice(b"  "); table.extend_from_slice(&p[lo + 2..e]); table.push(10); }
                continue;
            }
            let tx = bytes::string(p, lo, e);
            let code = text::prefix(&tx, 2).to_string();
            let value = trim_ws(text::drop_first(&tx, 5)).to_string();
            match code.as_str() {
                "ID" => {
                    if saw_id { ended = true; continue; }
                    saw_id = true;
                    version_number = parse_id(&value, &mut r);
                }
                "AC" => {
                    flush!();
                    if r.accession.is_empty() && !value.starts_with('*') {
                        r.accession = value.split(';').find(|x| !x.is_empty()).map(|x| trim_ws(x).to_string()).unwrap_or_default();
                    }
                }
                "SV" => { flush!(); version_line = Some(value); }
                "DT" => { flush!(); if date_lines.is_empty() { date_at = r.header_extra.len(); } date_lines.push(tx); }
                "DE" => { flush!(); definition.push(value); }
                "XX" | "FH" => { flush!(); }
                "SQ" => { flush!(); in_sequence = true; }
                _ => block.push(tx),
            }
        }
        flush!();
        r.records_in_file = records.max(1);
        r.definition = definition.join(" ");
        match (&version_line, &version_number) {
            (Some(v), _) if !v.is_empty() => r.version = v.clone(),
            (_, Some(num)) => r.version = format!("{}.{}", if r.accession.is_empty() { &r.name } else { &r.accession }, num),
            _ => {}
        }
        if let Some(last) = date_lines.last() {
            let date = text::drop_first(last, 5).split(' ').find(|x| !x.is_empty()).unwrap_or("").to_string();
            let valid = is_date(&date);
            if valid { r.date = Some(date.clone()); }
            if !(valid && date_lines.len() == 1 && *last == format!("DT   {date}")) {
                let at = date_at.min(r.header_extra.len());
                r.header_extra.insert(at, date_lines.join("\n"));
            }
        }
        r.bases = seq;
        if r.bases.is_empty() { return Err(err_empty()); }
        r.features = features_from_table(&table, r.length(), r.circular)?;
        Ok(r)
    }

    fn parse_id(value: &str, r: &mut SeqRecord) -> Option<String> {
        let fields: Vec<String> = value.split(';').map(|f| trim_ws(f).to_string()).collect();
        let mut number = None;
        let (mut molecule, mut division) = (String::new(), String::new());
        let first_word = |s: &str| s.split(' ').find(|x| !x.is_empty()).unwrap_or("").to_string();
        if fields.len() >= 7 {
            r.name = fields[0].clone();
            let sv: Vec<&str> = fields[1].split(' ').filter(|x| !x.is_empty()).collect();
            if sv.len() == 2 && sv[0] == "SV" && is_digits(sv[1]) { number = Some(sv[1].to_string()); }
            r.circular = fields[2].to_lowercase() == "circular";
            molecule = fields[3].clone(); division = fields[5].clone();
        } else if fields.len() == 4 {
            r.name = first_word(&fields[0]);
            molecule = fields[1].clone();
            if molecule.to_lowercase().starts_with("circular") {
                r.circular = true;
                molecule = trim_ws(text::drop_first(&molecule, 8)).to_string();
            } else if molecule.to_lowercase().starts_with("linear") {
                molecule = trim_ws(text::drop_first(&molecule, 6)).to_string();
            }
            division = fields[2].clone();
        } else {
            r.name = first_word(&fields[0]);
            r.circular = fields.iter().any(|f| f.to_lowercase() == "circular");
        }
        if molecule != "XXX" { if let Some(w) = molecule.split(' ').filter(|x| !x.is_empty()).last() { r.molecule = w.to_string(); } }
        if text::char_count(&division) == 3 && division != "XXX" { r.division = division; }
        number
    }

    fn is_digits(s: &str) -> bool { !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) }

    fn features_from_table(table: &[u8], length: i64, circular: bool) -> Result<Vec<SeqFeature>, Error> {
        genbank::parse_feature_table(table, length, circular)
    }

    fn continuation() -> String { format!("FT{}", " ".repeat(19)) }

    pub fn write(r: &SeqRecord) -> String {
        let cleaned = r.name.replace(';', "_").replace('\n', " ");
        let name = if cleaned.is_empty() { "XXX".to_string() } else { cleaned };
        let accession = if r.accession == "." { "" } else { &r.accession };
        let version = if r.version == "." { "" } else { &r.version };
        let (mut sv, mut version_line) = ("XXX".to_string(), String::new());
        if !version.is_empty() {
            let base = format!("{}.", if accession.is_empty() { &name } else { accession });
            let number = if version.starts_with(&base) { text::drop_first(version, text::char_count(&base)).to_string() } else { String::new() };
            if is_digits(&number) { sv = format!("SV {number}"); } else { version_line = version.to_string(); }
        }
        let topology = if r.circular { "circular" } else { "linear" };
        let molecule = if r.molecule.is_empty() { "XXX" } else { &r.molecule };
        let division = if text::char_count(&r.division) == 3 { &r.division } else { "XXX" };
        let mut out = format!("ID   {name}; {sv}; {topology}; {molecule}; STD; {division}; {} BP.\nXX\n", r.length());
        out += &format!("AC   {accession};\nXX\n");
        if !version_line.is_empty() { out += &format!("SV   {version_line}\nXX\n"); }
        let blocks: Vec<String> = r.header_extra.iter().flat_map(|b| if is_header_block(b) { vec![b.clone()] } else { header_blocks_from_genbank(b) }).collect();
        let mut k = 0;
        while k < blocks.len() && (blocks[k].starts_with("PR") || blocks[k].starts_with("DT")) { out += &blocks[k]; out += "\nXX\n"; k += 1; }
        if let Some(date) = &r.date { if !blocks.iter().any(|b| b.starts_with("DT")) { out += &format!("DT   {date}\nXX\n"); } }
        if !r.definition.is_empty() {
            for line in flat::wrap_words(&r.definition, 75) { out += &format!("DE   {line}\n"); }
            out += "XX\n";
        }
        while k < blocks.len() { out += &blocks[k]; out += "\nXX\n"; k += 1; }
        let features: Vec<SeqFeature> = r.features.iter().map(|f| split_at_origin(f, r.length())).filter(|f| !f.segments.is_empty()).collect();
        if !features.is_empty() {
            out += "FH   Key             Location/Qualifiers\nFH\n";
            for f in &features {
                let key = if f.kind.is_empty() { "misc_feature".to_string() } else { text::prefix(&f.kind, 15).to_string() };
                out += &wrap_location(&format!("FT   {}", text::pad(&key, 16)), &genbank::location_string_on(f, if r.circular { r.length() } else { 0 }));
                for q in &f.qualifiers {
                    let Some(raw) = &q.value else { out += &format!("{}/{}\n", continuation(), q.key); continue };
                    let v = raw.replace('\n', " ").replace('\r', " ");
                    // The EMBL feature table is the same as GenBank's: the same rules for quoting and wrapping.
                    let t = format!("/{}={}", q.key, if genbank::unquoted(&q.key, &v) { v.clone() } else { format!("\"{}\"", v.replace('"', "\"\"")) });
                    out += &wrap_qualifier(&t, q.key == "translation");
                }
            }
            out += "XX\n";
        }
        let (mut a, mut c, mut g, mut t) = (0, 0, 0, 0);
        for &b in &r.bases { match b { 65 => a += 1, 67 => c += 1, 71 => g += 1, 84 => t += 1, _ => {} } }
        out += &format!("SQ   Sequence {} BP; {a} A; {c} C; {g} G; {t} T; {} other;\n", r.length(), r.length() - a - c - g - t);
        let lower: Vec<u8> = r.bases.iter().map(|b| b | 0x20).collect();
        let mut i = 0;
        while i < lower.len() {
            let end = (i + 60).min(lower.len());
            let mut line = String::from("    ");
            let mut gp = i;
            while gp < end { line.push(' '); line += &String::from_utf8_lossy(&lower[gp..(gp + 10).min(end)]); gp += 10; }
            out += &text::pad(&line, 70); out += &text::left_pad(&end.to_string(), 10); out.push('\n');
            i += 60;
        }
        out += "//\n";
        out
    }

    fn wrap_qualifier(t: &str, break_anywhere: bool) -> String {
        let c = continuation();
        genbank::wrap_lines(t, 58, break_anywhere).iter().map(|l| format!("{c}{l}\n")).collect()
    }

    fn wrap_location(first: &str, loc: &str) -> String {
        let mut lines: Vec<String> = vec![];
        let mut rest: Vec<char> = loc.chars().collect();
        while rest.len() > 58 {
            let mut cut = 58;
            if let Some(comma) = rest[..cut].iter().rposition(|&c| c == ',') { cut = comma + 1; }
            lines.push(rest[..cut].iter().collect());
            rest = rest[cut..].to_vec();
        }
        lines.push(rest.iter().collect());
        let c = continuation();
        lines.iter().enumerate().map(|(i, l)| format!("{}{}\n", if i == 0 { first } else { &c }, l)).collect()
    }

    pub fn is_header_block(block: &str) -> bool {
        let lines: Vec<&str> = block.split('\n').collect();
        !lines.is_empty() && lines.iter().all(|line| {
            let b: Vec<u8> = line.bytes().take(3).collect();
            if b.len() < 2 || !(65..=90).contains(&b[0]) || !(65..=90).contains(&b[1]) { return false; }
            b.len() == 2 || b[2] == 32
        })
    }

    pub fn genbank_header(blocks: &[String]) -> Vec<String> {
        let mut out = vec![];
        let indent = " ".repeat(12);
        for block in blocks {
            if !is_header_block(block) { out.push(block.clone()); continue; }
            let (mut keywords, mut organism, mut lineage, mut comment): (Vec<String>, Vec<String>, Vec<String>, Vec<String>) = (vec![], vec![], vec![], vec![]);
            for line in block.split('\n') {
                let t = text::drop_first(line, 5).to_string();
                match text::prefix(line, 2) {
                    "KW" => keywords.push(trim_ws(&t).to_string()),
                    "OS" => organism.push(trim_ws(&t).to_string()),
                    "OC" => lineage.push(trim_ws(&t).to_string()),
                    "CC" => comment.push(t),
                    _ => {}
                }
            }
            if !keywords.is_empty() {
                let lines = flat::wrap_words(&keywords.join(" "), 67);
                out.push(lines.iter().enumerate().map(|(i, l)| format!("{}{}", if i == 0 { "KEYWORDS    " } else { &indent }, l)).collect::<Vec<_>>().join("\n"));
            }
            if !organism.is_empty() {
                let name = organism.join(" ");
                let mut lines = vec![format!("SOURCE      {name}"), format!("  ORGANISM  {name}")];
                if !lineage.is_empty() { lines.extend(flat::wrap_words(&lineage.join(" "), 67).into_iter().map(|l| format!("{indent}{l}"))); }
                out.push(lines.join("\n"));
            }
            if !comment.is_empty() {
                out.push(comment.iter().enumerate().map(|(i, l)| format!("{}{}", if i == 0 { "COMMENT     " } else { &indent }, l)).collect::<Vec<_>>().join("\n"));
            }
        }
        out
    }

    fn header_blocks_from_genbank(block: &str) -> Vec<String> {
        let lines: Vec<&str> = block.split('\n').collect();
        let content = |l: &str| trim_ws(text::drop_first(l, 12)).to_string();
        match trim_ws(text::prefix(lines[0], 12)) {
            "KEYWORDS" => {
                let t = lines.iter().map(|l| content(l)).filter(|x| !x.is_empty()).collect::<Vec<_>>().join(" ");
                vec![flat::wrap_words(if t.is_empty() { "." } else { &t }, 75).iter().map(|l| format!("KW   {l}")).collect::<Vec<_>>().join("\n")]
            }
            "SOURCE" => {
                let (mut source, mut organism, mut lineage, mut saw) = (vec![], String::new(), vec![], false);
                for l in &lines {
                    if l.starts_with("  ORGANISM") { saw = true; organism = content(l); }
                    else if saw { lineage.push(content(l)); }
                    else { source.push(content(l)); }
                }
                let name = if organism.is_empty() { source.join(" ") } else { organism };
                if name.is_empty() { return vec![]; }
                let mut out: Vec<String> = flat::wrap_words(&name, 75).iter().map(|l| format!("OS   {l}")).collect();
                let tax = lineage.join(" ");
                if !tax.is_empty() { out.extend(flat::wrap_words(&tax, 75).iter().map(|l| format!("OC   {l}"))); }
                vec![out.join("\n")]
            }
            "COMMENT" => vec![lines.iter().map(|l| format!("CC   {}", text::drop_first(l, 12))).collect::<Vec<_>>().join("\n")],
            _ => vec![],
        }
    }
}
