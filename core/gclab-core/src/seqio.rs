//! Reading and writing GenBank and FASTA, plus SnapGene (.dna) import.

use crate::model::{SeqFeature, SeqQualifier, SeqRecord, SeqSegment};
use crate::text::{self, trim_ws};
use crate::Error;
use std::path::Path;

pub mod format {
    pub const GENBANK: &[&str] = &["gb", "gbk", "genbank", "gbff", "ape"];
    pub const FASTA: &[&str] = &["fasta", "fa", "fna", "ffn", "fas"];
    pub const SNAPGENE: &[&str] = &["dna"];
    pub fn is(list: &[&str], ext: &str) -> bool { list.contains(&ext) }
}

pub fn err_empty() -> Error { Error::typed("SeqIOError", serde_json::json!({"empty": {}}), "The file has no sequence") }
pub fn err_truncated(declared: i64, found: i64) -> Error {
    Error::typed("SeqIOError", serde_json::json!({"truncated": {"declared": declared, "found": found}}),
        &format!("The file is cut short: LOCUS declares {declared} bp, but read {found}"))
}
pub fn err_not_sequence(s: &str) -> Error {
    Error::typed("SeqIOError", serde_json::json!({"notSequence": {"_0": s}}), &format!("Does not look like a sequence: {s}"))
}
pub fn err_bad_location(s: &str) -> Error {
    Error::typed("SeqIOError", serde_json::json!({"badLocation": {"_0": s}}), &format!("Cannot parse the feature location: {s}"))
}

fn ext_of(path: &Path) -> String { path.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase() }
fn stem_of(path: &Path) -> String { path.file_stem().and_then(|e| e.to_str()).unwrap_or("").to_string() }

fn read_file(path: &Path) -> Result<Vec<u8>, Error> {
    std::fs::read(path).map_err(|e| Error::io( &format!("Cannot open the file {}: {e}", path.display())))
}

fn first_nonspace_is_gt(p: &[u8]) -> bool { p.iter().find(|&&b| b != 32 && b != 9 && b != 10 && b != 13) == Some(&62) }

fn looks_genbank(p: &[u8], ext: &str) -> bool {
    !first_nonspace_is_gt(p) && (p.starts_with(b"LOCUS") || bytes::contains(p, b"\nORIGIN") || format::is(format::GENBANK, ext) && bytes::contains(p, b"ORIGIN"))
}

pub fn read(path: &Path) -> Result<SeqRecord, Error> {
    let ext = ext_of(path);
    let data = read_file(path)?;
    read_bytes(&data, &ext, &stem_of(path))
}

/// Parsing by file content and extension (without reading from disk). `stem` is the file name without its extension.
pub fn read_bytes(data: &[u8], ext: &str, stem: &str) -> Result<SeqRecord, Error> {
    let data = bytes::strip_bom(data);
    if format::is(format::SNAPGENE, ext) { return snapgene::parse(data, stem); }
    if let Some(other) = crate::seqio_formats::parse_extra(data, ext)? {
        if let Some(first) = other.into_iter().next() { return Ok(first); }
    }
    if looks_genbank(data, ext) { return genbank::parse(data); }
    let mut r = fasta::parse(data)?;
    if r.name.is_empty() || r.name == "New" { r.name = stem.to_string(); }
    Ok(r)
}

pub fn read_all(path: &Path) -> Result<Vec<SeqRecord>, Error> {
    let ext = ext_of(path);
    let data = read_file(path)?;
    read_all_bytes(&data, &ext, &stem_of(path))
}

pub fn read_all_bytes(data: &[u8], ext: &str, stem: &str) -> Result<Vec<SeqRecord>, Error> {
    let data = bytes::strip_bom(data);
    if format::is(format::SNAPGENE, ext) { return Ok(vec![snapgene::parse(data, stem)?]); }
    if let Some(other) = crate::seqio_formats::parse_extra(data, ext)? { return Ok(other); }
    if looks_genbank(data, ext) { return genbank::parse_all(data); }
    let mut out = fasta::parse_all(data)?;
    if out.len() == 1 && (out[0].name.is_empty() || out[0].name == "New") { out[0].name = stem.to_string(); }
    Ok(out)
}

/// File text or bytes in the format given by the extension: .dna is SnapGene, FASTA by its extensions, anything else GenBank.
pub fn write_bytes(r: &SeqRecord, ext: &str, original: Option<&[u8]>) -> Result<Vec<u8>, Error> {
    let ext = ext.to_lowercase();
    if format::is(format::SNAPGENE, &ext) { return crate::snapgene_write::write(r, original); }
    let text = crate::seqio_formats::write_extra(r, &ext)
        .unwrap_or_else(|| if format::is(format::FASTA, &ext) { fasta::write(r) } else { genbank::write(r) });
    Ok(text.into_bytes())
}

pub fn write(r: &SeqRecord, path: &Path, original: Option<&[u8]>) -> Result<(), Error> {
    let data = write_bytes(r, &ext_of(path), original)?;
    // Atomic write: into a temporary file alongside it, then a rename.
    let tmp = path.with_extension(format!("{}.tmp-gclab", ext_of(path)));
    std::fs::write(&tmp, &data).map_err(|e| Error::io( &format!("Cannot write the file {}: {e}", path.display())))?;
    std::fs::rename(&tmp, path).map_err(|e| { let _ = std::fs::remove_file(&tmp); Error::io( &format!("Cannot write the file {}: {e}", path.display())) })
}

// MARK: GenBank

pub mod genbank {
    use super::*;

    pub fn parse_str(text: &str) -> Result<SeqRecord, Error> { parse(text.as_bytes()) }

    /// All records in the file: each one ends with a "//" line.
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

    pub fn parse(p: &[u8]) -> Result<SeqRecord, Error> {
        let p = bytes::strip_bom(p);
        let mut r = SeqRecord::default();
        let n = p.len();
        let mut section = "";
        let mut header_block: Vec<String> = vec![];
        let mut feature_lines: Vec<(usize, usize)> = vec![];
        let mut seq: Vec<u8> = Vec::with_capacity(n / 2);
        let (mut records, mut ended) = (0i64, false);
        let mut declared: Option<i64> = None;
        let mut i = 0;
        macro_rules! flush { () => { if !header_block.is_empty() { r.header_extra.push(header_block.join("\n")); header_block.clear(); } } }
        while i < n {
            let e = bytes::line_end(p, i);
            let (lo, hi) = (i, e);
            i = bytes::next_line(p, e);
            if hi - lo >= 2 && p[lo] == 47 && p[lo + 1] == 47 {
                if hi - lo == 2 || p[lo + 2] == 32 { records += 1; }
                ended = true;
            }
            if ended { continue; }
            if hi > lo && p[lo] != 32 {
                let text = bytes::string(p, lo, hi);
                if text.starts_with("LOCUS") { declared = parse_locus(&text, &mut r); section = "LOCUS"; continue; }
                let key = trim_ws(text::prefix(&text, 12)).to_string();
                let value = if text::char_count(&text) > 12 { text::drop_first(&text, 12).to_string() } else { String::new() };
                if section == "HEADER" && !["FEATURES", "ORIGIN", "DEFINITION", "ACCESSION", "VERSION"].contains(&key.as_str()) { flush!(); }
                match key.as_str() {
                    "DEFINITION" => { section = "DEFINITION"; r.definition = trim_ws(&value).to_string(); }
                    "ACCESSION" => { section = "ACCESSION"; r.accession = text::split_nonempty(&value, ' ').first().map(|s| s.to_string()).unwrap_or_default(); }
                    "VERSION" => { section = "VERSION"; r.version = text::split_nonempty(&value, ' ').first().map(|s| s.to_string()).unwrap_or_default(); }
                    "FEATURES" => { flush!(); section = "FEATURES"; }
                    "ORIGIN" => { flush!(); section = "ORIGIN"; }
                    "BASE COUNT" => { section = "BASE"; }
                    "CONTIG" => { section = "CONTIG"; }
                    _ => { section = "HEADER"; header_block.push(text); }
                }
                continue;
            }
            match section {
                "DEFINITION" => { r.definition.push(' '); r.definition.push_str(trim_ws(&bytes::string(p, lo, hi))); }
                "HEADER" => header_block.push(bytes::string(p, lo, hi)),
                "FEATURES" => feature_lines.push((lo, hi)),
                "ORIGIN" => {
                    for &c in &p[lo..hi] {
                        let b = c & !0x20;
                        if (65..=90).contains(&b) { seq.push(if b == 85 { 84 } else { b }); }
                    }
                }
                _ => {}
            }
        }
        r.records_in_file = records.max(1);
        flush!();
        if r.definition.ends_with('.') { r.definition.pop(); }
        r.bases = seq;
        if r.bases.is_empty() { return Err(err_empty()); }
        // A file cut off mid-ORIGIN used to load as a shorter molecule without a word, and every coordinate
        // after the cut was then wrong. Only one record's worth of bases is read here, so the check is skipped
        // for a multi-record file.
        if let Some(d) = declared {
            if records <= 1 && d != r.length() { return Err(err_truncated(d, r.length())); }
        }
        r.features = parse_features(p, &feature_lines, r.length(), r.circular)?;
        Ok(r)
    }

    fn is_date(d: &str) -> bool {
        // ^\d{2}-[A-Z]{3}-\d{4}$
        let c: Vec<char> = d.chars().collect();
        c.len() == 11 && c[0].is_ascii_digit() && c[1].is_ascii_digit() && c[2] == '-'
            && c[3..6].iter().all(|x| x.is_ascii_uppercase()) && c[6] == '-' && c[7..11].iter().all(|x| x.is_ascii_digit())
    }

    /// Returns the length declared in LOCUS (the number before `bp` or `aa`), so the caller can check the
    /// sequence it read against it: a truncated file used to load silently as a shorter molecule.
    fn parse_locus(line: &str, r: &mut SeqRecord) -> Option<i64> {
        let t = text::split_nonempty(line, ' ');
        if t.len() > 1 { r.name = t[1].to_string(); }
        r.circular = t.iter().any(|x| x.to_lowercase() == "circular");
        if let Some(m) = t.iter().find(|x| { let u = x.to_uppercase(); u.contains("DNA") || u.contains("RNA") }) { r.molecule = m.to_string(); }
        if let Some(d) = t.last() { if is_date(d) { r.date = Some(d.to_string()); } }
        if t.len() >= 2 {
            let div = t[t.len() - 2];
            if text::char_count(div) == 3 && div == div.to_uppercase() && !div.chars().any(|c| c.is_numeric()) { r.division = div.to_string(); }
        }
        t.iter().position(|x| { let u = x.to_lowercase(); u == "bp" || u == "aa" })
            .filter(|&k| k > 0)
            .and_then(|k| t[k - 1].parse::<i64>().ok())
            .filter(|&n| n > 0)
    }

    /// A feature table apart from the record (EMBL): the lines are the same as in the FEATURES section. The length and
    /// topology come from the record, otherwise a location that runs across the origin of a circle cannot be parsed.
    pub(crate) fn parse_feature_table(table: &[u8], length: i64, circular: bool) -> Result<Vec<SeqFeature>, Error> {
        let mut lines = vec![];
        let mut i = 0;
        while i < table.len() {
            let e = bytes::line_end(table, i);
            lines.push((i, e));
            i = bytes::next_line(table, e);
        }
        parse_features(table, &lines, length, circular)
    }

    fn parse_features(p: &[u8], lines: &[(usize, usize)], length: i64, circular: bool) -> Result<Vec<SeqFeature>, Error> {
        let mut features = vec![];
        let mut key = String::new();
        let mut location: Vec<u8> = vec![];
        let mut quals: Vec<(String, Option<Vec<u8>>)> = vec![];
        let mut in_location = false;
        let (mut quoted, mut quotes) = (false, 0usize);
        let finish = |key: &str, location: &[u8], quals: &[(String, Option<Vec<u8>>)], features: &mut Vec<SeqFeature>| -> Result<(), Error> {
            if key.is_empty() { return Ok(()); }
            // If the location cannot be parsed, only this feature is lost, not the whole record (Biopython warns in this
            // case and reads on). The record has no channel for warnings, so the feature is dropped silently.
            let Ok(mut f) = parse_location_on(&String::from_utf8_lossy(location), length, circular) else { return Ok(()) };
            // A location entirely on another record (`U01210.1:1212..2756`): the feature has no coordinates in this record,
            // and a feature without segments would behave like a zero-length feature at the start of the sequence. It is
            // dropped, like the feature with an unparsable location above.
            if f.segments.is_empty() { return Ok(()); }
            f.kind = key.to_string();
            f.qualifiers = quals.iter().map(|(k, raw)| {
                let Some(raw) = raw else { return SeqQualifier { key: k.clone(), value: None } };
                let mut v = String::from_utf8_lossy(raw).into_owned();
                if v.starts_with('"') && v.ends_with('"') && text::char_count(&v) >= 2 {
                    let inner: String = { let mut c = v.chars(); c.next(); c.next_back(); c.collect() };
                    v = inner.replace("\"\"", "\"");
                }
                if k == "translation" { v = v.replace(' ', ""); }
                SeqQualifier { key: k.clone(), value: Some(v) }
            }).collect();
            features.push(f);
            Ok(())
        };
        for &(lo, hi) in lines {
            let count = hi - lo;
            let mut spaces = 0;
            while spaces < 21 && lo + spaces < hi && p[lo + spaces] == 32 { spaces += 1; }
            let continuation = spaces == 21;
            if !continuation && spaces >= 5 && count > 5 {
                let k = bytes::trim(p, lo + 5, hi.min(lo + 21));
                if k.0 < k.1 {
                    finish(&key, &location, &quals, &mut features)?;
                    key = bytes::string(p, k.0, k.1);
                    let l = if count > 21 { bytes::trim(p, lo + 21, hi) } else { bytes::trim(p, lo, hi) };
                    location = p[l.0..l.1].to_vec();
                    quals.clear(); in_location = true; quoted = false; quotes = 0;
                    continue;
                }
            }
            let t = if continuation || count > 21 { bytes::trim(p, lo + 21, hi) } else { bytes::trim(p, lo, hi) };
            if t.0 < t.1 && p[t.0] == 47 && !(quoted && quotes % 2 == 1) {
                in_location = false;
                let kv = (t.0 + 1, t.1);
                if let Some(eq) = (kv.0..kv.1).find(|&x| p[x] == 61) {
                    let v = (eq + 1, kv.1);
                    quals.push((bytes::string(p, kv.0, eq), Some(p[v.0..v.1].to_vec())));
                    quoted = v.0 < v.1 && p[v.0] == 34;
                    quotes = p[v.0..v.1].iter().filter(|&&x| x == 34).count();
                } else {
                    quals.push((bytes::string(p, kv.0, kv.1), None)); quoted = false; quotes = 0;
                }
            } else if in_location {
                location.extend_from_slice(&p[t.0..t.1]);
            } else if let Some(last) = quals.last_mut() {
                if last.1.is_none() { last.1 = Some(vec![]); quoted = false; quotes = 0; }
                let v = last.1.as_mut().unwrap();
                v.push(32);
                v.extend_from_slice(&p[t.0..t.1]);
                quotes += p[t.0..t.1].iter().filter(|&&x| x == 34).count();
            }
        }
        finish(&key, &location, &quals, &mut features)?;
        Ok(features)
    }

    // MARK: Locations

    /// `ring` is the length of a circular record; 0 means linear, or topology unknown.
    struct Loc<'a> { s: &'a [char], idx: usize, raw: &'a str, partial_start: bool, partial_end: bool, ordered: bool, ring: i64 }

    impl<'a> Loc<'a> {
        fn has_prefix(&self, p: &str) -> bool {
            let mut i = self.idx;
            for c in p.chars() { if i >= self.s.len() || self.s[i] != c { return false; } i += 1; }
            true
        }
        fn bad(&self) -> Error { err_bad_location(self.raw) }
        fn parse(&mut self) -> Result<Vec<SeqSegment>, Error> {
            if self.has_prefix("complement(") {
                self.idx += 11;
                let inner = self.parse()?;
                if self.idx >= self.s.len() || self.s[self.idx] != ')' { return Err(self.bad()); }
                self.idx += 1;
                return Ok(inner.into_iter().rev().map(|x| SeqSegment::new(x.start, x.end, -(if x.strand == 0 { 1 } else { x.strand }))).collect());
            }
            for op in ["join(", "order(", "bond("] {
                if self.has_prefix(op) {
                    // order() differs from join(): the order of the segments is known, but whether they are joined is not.
                    if op == "order(" { self.ordered = true; }
                    self.idx += op.chars().count();
                    let mut parts = vec![];
                    loop {
                        parts.extend(self.parse()?);
                        if self.idx >= self.s.len() { return Err(self.bad()); }
                        if self.s[self.idx] == ',' { self.idx += 1; continue; }
                        if self.s[self.idx] == ')' { self.idx += 1; break; }
                        return Err(self.bad());
                    }
                    return Ok(parts);
                }
            }
            // A reference to another record (ACC:1..10): skipped.
            if let Some(colon) = (self.idx..self.s.len()).find(|&j| self.s[j] == ':') {
                let head = &self.s[self.idx..colon];
                if head.iter().all(|c| c.is_alphanumeric() || *c == '.' || *c == '_') && head.iter().any(|c| c.is_alphabetic()) {
                    self.idx = (colon..self.s.len()).find(|&j| self.s[j] == ',' || self.s[j] == ')').unwrap_or(self.s.len());
                    return Ok(vec![]);
                }
            }
            self.range()
        }
        fn number(&mut self) -> Result<i64, Error> {
            let start = self.idx;
            while self.idx < self.s.len() && self.s[self.idx].is_numeric() { self.idx += 1; }
            let t: String = self.s[start..self.idx].iter().collect();
            text::parse_int(&t).ok_or_else(|| self.bad())
        }
        /// The partial mark before a position. By meaning "<" goes with the start and ">" with the end, but they also occur at the other end:
        /// Biopython writes `<90..<90` (that is how it reads a single `<90`), and `>100` is a single position.
        fn mark(&mut self) {
            if self.idx >= self.s.len() { return; }
            match self.s[self.idx] { '<' => self.partial_start = true, '>' => self.partial_end = true, _ => return }
            self.idx += 1;
        }
        /// A position: a number, or the obsolete INSDC forms one-of(a,b,…) and (a.b). Of the variants the outermost is taken: the smallest
        /// for a start and the largest for an end, as in Biopython (OneOfPosition, WithinPosition); the variants themselves are not kept.
        fn position(&mut self, start: bool) -> Result<i64, Error> {
            let (skip, separator) = if self.has_prefix("one-of(") { (7, ',') } else if self.has_prefix("(") { (1, '.') } else { return self.number() };
            self.idx += skip;
            let mut values = vec![self.number()?];
            while self.idx < self.s.len() && self.s[self.idx] == separator { self.idx += 1; values.push(self.number()?); }
            if self.idx >= self.s.len() || self.s[self.idx] != ')' || values.len() < 2 || separator == '.' && values.len() != 2 { return Err(self.bad()); }
            self.idx += 1;
            Ok(if start { values.into_iter().min() } else { values.into_iter().max() }.unwrap_or(0))
        }
        fn range(&mut self) -> Result<Vec<SeqSegment>, Error> {
            self.mark();
            let a = self.position(true)?;
            if self.has_prefix("..") {
                self.idx += 2;
                self.mark();
                let b = self.position(false)?;
                // Circular, with the start greater than the end: a span across the coordinate origin, like join(a..n,1..b).
                // The order follows the top strand; complement(...) will reverse it itself.
                if self.ring > 0 && a > b {
                    let parts: Vec<SeqSegment> = [SeqSegment::new(a - 1, self.ring, 1), SeqSegment::new(0, b, 1)].into_iter().filter(|x| x.length() > 0).collect();
                    if !parts.is_empty() { return Ok(parts); }
                }
                return Ok(vec![SeqSegment::new(a - 1, b, 1)]);
            }
            if self.idx < self.s.len() && self.s[self.idx] == '^' {
                self.idx += 1; self.number()?;
                return Ok(vec![SeqSegment::new(a, a, 1)]);
            }
            if self.idx < self.s.len() && self.s[self.idx] == '>' { self.partial_end = true; self.idx += 1; }
            Ok(vec![SeqSegment::new(a - 1, a, 1)])
        }
    }

    /// complement(join(1..10,20..>30)), order(...), <1..20, 5^6, 100 — per the GenBank Feature Table specification.
    /// Topology unknown is treated as for a linear record (see `parse_location_on`).
    pub fn parse_location(raw: &str, length: i64) -> Result<SeqFeature, Error> { parse_location_on(raw, length, false) }

    /// A location in a record of known length and topology. `a..b` with a > b: on a circle this is a span across the
    /// coordinate origin (this is what SnapGene and the Addgene export write, and how Biopython reads it) — two segments,
    /// as for join(a..n,1..b); on a linear molecule the ends are swapped, as before.
    /// Sources: INSDC Feature Table Definition (the canonical spelling is join(x..n,1..y)); Bio.GenBank, location parsing.
    pub fn parse_location_on(raw: &str, length: i64, circular: bool) -> Result<SeqFeature, Error> {
        let chars: Vec<char> = raw.chars().filter(|&c| c != ' ').collect();
        let mut l = Loc { s: &chars, idx: 0, raw, partial_start: false, partial_end: false, ordered: false, ring: if circular { length.max(0) } else { 0 } };
        let mut segs = l.parse()?;
        if l.idx != chars.len() { return Err(err_bad_location(raw)); }
        for x in &mut segs { if x.end < x.start { std::mem::swap(&mut x.start, &mut x.end); } }
        let mut f = SeqFeature::new("", segs);
        f.partial_start = l.partial_start;
        f.partial_end = l.partial_end;
        f.ordered = l.ordered;
        Ok(f)
    }

    pub fn location_string(f: &SeqFeature) -> String { location_string_on(f, 0) }

    /// The location in a record whose length is known: on a circle of length `ring` the site between the last and
    /// the first base, stored as [ring, ring), is written `ring^1` (INSDC Feature Table Definition: a site between two bases is written a^b, and on a circle n^1), not `ring^ring+1`,
    /// which points past the end of the molecule. `ring` = 0: linear or unknown.
    pub fn location_string_on(f: &SeqFeature, ring: i64) -> String {
        let range = |s: &SeqSegment, first: bool, last: bool| -> String {
            let (a, b) = (s.start + 1, s.end);
            let lt = if first && f.partial_start { "<" } else { "" };
            let gt = if last && f.partial_end { ">" } else { "" };
            if s.length() == 0 {
                if ring > 0 && s.start == ring { return format!("{ring}^1"); }
                return format!("{}^{}", s.start, s.start + 1);
            }
            // A single position is written as one number even with a partial-end flag: `<80926`, not `<80926..80926`
            // (INSDC Feature Table, §3.4.3).
            if s.length() == 1 { return format!("{lt}{gt}{a}"); }
            format!("{lt}{a}..{gt}{b}")
        };
        let segs = &f.segments;
        let op = if f.ordered { "order" } else { "join" };
        if segs.iter().all(|s| s.strand < 0) {
            let top: Vec<&SeqSegment> = segs.iter().rev().collect();
            let parts: Vec<String> = top.iter().enumerate().map(|(i, s)| range(s, i == 0, i + 1 == top.len())).collect();
            return format!("complement({})", if parts.len() == 1 { parts[0].clone() } else { format!("{op}({})", parts.join(",")) });
        }
        let parts: Vec<String> = segs.iter().enumerate().map(|(i, s)| {
            let r = range(s, i == 0, i + 1 == segs.len());
            if s.strand < 0 { format!("complement({r})") } else { r }
        }).collect();
        if parts.len() == 1 { parts[0].clone() } else { format!("{op}({})", parts.join(",")) }
    }

    // MARK: Writing

    /// Qualifiers whose value is written without quotes per INSDC: numbers, enumerations, locations, references
    /// (Feature Table Definition, the qualifier descriptions; the same list is FTQUAL_NO_QUOTE in Biopython).
    const UNQUOTED_KEYS: &[&str] = &["anticodon", "citation", "codon_start", "compare", "direction", "estimated_length", "mod_base",
        "number", "rpt_type", "rpt_unit_range", "tag_peptide", "transl_except", "transl_table"];

    /// Only an unbroken value is written without quotes: with a space or a quote inside it would be read differently.
    pub(crate) fn unquoted(key: &str, value: &str) -> bool {
        UNQUOTED_KEYS.contains(&key) && !value.is_empty() && !value.chars().any(|c| c.is_whitespace() || c == '"')
    }

    pub fn today() -> String {
        // dd-MMM-yyyy, en_US_POSIX, upper case. The date is in UTC.
        let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
        let (y, m, d) = civil_from_days(secs.div_euclid(86400));
        const M: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];
        format!("{:02}-{}-{:04}", d, M[(m - 1) as usize], y)
    }

    pub fn civil_from_days(z: i64) -> (i64, i64, i64) {
        let z = z + 719468;
        let era = z.div_euclid(146097);
        let doe = z - era * 146097;
        let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        let y = yoe + era * 400;
        let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
        let mp = (5 * doy + 2) / 153;
        let d = doy - (153 * mp + 2) / 5 + 1;
        let m = if mp < 10 { mp + 3 } else { mp - 9 };
        (if m <= 2 { y + 1 } else { y }, m, d)
    }

    pub fn write(r: &SeqRecord) -> String {
        let date = r.date.clone().unwrap_or_else(today);
        let name = r.name.replace(' ', "_");
        let mol_l = r.molecule.to_lowercase();
        let has_strand = ["ss-", "ds-", "ms-"].iter().any(|p| mol_l.starts_with(p));
        let strandedness = if has_strand { text::prefix(&r.molecule, 3).to_string() } else { "   ".to_string() };
        let kind = if has_strand { text::drop_first(&r.molecule, 3).to_string() } else { r.molecule.clone() };
        let mut out = String::with_capacity(r.bases.len() * 2 + 1024);
        out += &format!("LOCUS       {} {} bp {}{} {} {} {}\n",
            text::pad(&name, 16.max(text::char_count(&name))), text::left_pad(&r.length().to_string(), 11), strandedness,
            text::pad(&kind, 7), if r.circular { "circular" } else { "linear  " }, r.division, date);
        out += &wrap("DEFINITION  ", &format!("{}.", if r.definition.is_empty() { &r.name } else { &r.definition }), 12, false);
        out += &format!("ACCESSION   {}\n", if r.accession.is_empty() { "." } else { &r.accession });
        out += &format!("VERSION     {}\n", if !r.version.is_empty() { &r.version } else if !r.accession.is_empty() { &r.accession } else { "." });
        for block in &r.header_extra { out += block; out.push('\n'); }
        if r.header_extra.is_empty() { out += "KEYWORDS    .\nSOURCE      synthetic DNA construct\n  ORGANISM  synthetic DNA construct\n"; }
        out += "FEATURES             Location/Qualifiers\n";
        let ind21 = " ".repeat(21);
        for f in &r.features {
            out += &wrap_location(&format!("     {}", text::pad(&f.kind, 16)), &location_string_on(f, if r.circular { r.length() } else { 0 }));
            for q in &f.qualifiers {
                let Some(v) = &q.value else { out += &format!("{ind21}/{}\n", q.key); continue };
                let t = format!("/{}={}", q.key, if unquoted(&q.key, v) { v.clone() } else { format!("\"{}\"", v.replace('"', "\"\"")) });
                out += &wrap(&ind21, &t, 21, q.key == "translation");
            }
        }
        out += "ORIGIN\n";
        let lower: Vec<u8> = r.bases.iter().map(|b| b | 0x20).collect();
        if lower.is_ascii() {
            // The usual case: ORIGIN lines are written as bytes, without an intermediate string for each group. The output is the same
            // as below: the number of the first base right-aligned in nine columns, then groups of ten separated by spaces.
            let mut buf = std::mem::take(&mut out).into_bytes();
            buf.reserve(lower.len() + lower.len() / 6 + 16 * (lower.len() / 60 + 1));
            for (line, chunk) in lower.chunks(60).enumerate() {
                let mut num = [b' '; 20];
                let mut at = num.len();
                let mut v = line * 60 + 1;
                loop { at -= 1; num[at] = b'0' + (v % 10) as u8; v /= 10; if v == 0 { break; } }
                let digits = num.len() - at;
                if digits < 9 { buf.extend_from_slice(&[b' '; 9][..9 - digits]); }
                buf.extend_from_slice(&num[at..]);
                for group in chunk.chunks(10) { buf.push(b' '); buf.extend_from_slice(group); }
                buf.push(b'\n');
            }
            buf.extend_from_slice(b"//\n");
            return String::from_utf8(buf).expect("ascii");
        }
        let mut i = 0;
        while i < lower.len() {
            out += &text::left_pad(&(i + 1).to_string(), 9);
            let mut g = i;
            while g < (i + 60).min(lower.len()) {
                out.push(' ');
                out += &String::from_utf8_lossy(&lower[g..(g + 10).min(lower.len())]);
                g += 10;
            }
            out.push('\n');
            i += 60;
        }
        out += "//\n";
        out
    }

    /// Lines of a value up to `width` wide. When reading, continuation lines are joined with a single space (both here and
    /// in Biopython), so a break is only possible at a lone space: that space is what comes back. A word longer than the
    /// line is not broken — the line runs past the width, but the value reads back without an inserted space
    /// (`/anticodon=(pos:…,seq:ggt)`). `break_anywhere` is for /translation: there spaces are discarded when reading.
    pub(crate) fn wrap_lines(t: &str, width: usize, break_anywhere: bool) -> Vec<String> {
        let chars: Vec<char> = t.chars().collect();
        let mut rest: &[char] = &chars;
        let mut lines: Vec<String> = vec![];
        while rest.len() > width {
            if break_anywhere { lines.push(rest[..width].iter().collect()); rest = &rest[width..]; continue; }
            let lone = |i: usize| rest[i] == ' ' && rest[i - 1] != ' ' && i + 1 < rest.len() && rest[i + 1] != ' ';
            let Some(cut) = (1..width).rev().find(|&i| lone(i)).or_else(|| (width..rest.len()).find(|&i| lone(i))) else { break };
            lines.push(rest[..cut].iter().collect());
            rest = &rest[cut + 1..];
        }
        lines.push(rest.iter().collect());
        lines
    }

    /// Word wrapping to 79 columns.
    fn wrap(first: &str, t: &str, indent: usize, break_anywhere: bool) -> String {
        // The value fits on one line (no more bytes than the width, so all the fewer characters): nothing to wrap.
        if t.len() <= 79 - indent {
            let mut s = String::with_capacity(first.len() + t.len() + 1);
            s.push_str(first);
            s.push_str(t);
            s.push('\n');
            return s;
        }
        let lines = wrap_lines(t, 79 - indent, break_anywhere);
        let pad = " ".repeat(indent);
        let mut s = lines.iter().enumerate().map(|(i, l)| format!("{}{}", if i == 0 { first } else { &pad }, l)).collect::<Vec<_>>().join("\n");
        s.push('\n');
        s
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
        let pad = " ".repeat(21);
        let mut s = lines.iter().enumerate().map(|(i, l)| format!("{}{}", if i == 0 { first } else { &pad }, l)).collect::<Vec<_>>().join("\n");
        s.push('\n');
        s
    }
}

// MARK: FASTA

pub mod fasta {
    use super::*;
    use std::sync::OnceLock;

    pub fn parse_str(text: &str) -> Result<SeqRecord, Error> { parse(text.as_bytes()) }

    fn clean_table() -> &'static [u8; 256] {
        static T: OnceLock<[u8; 256]> = OnceLock::new();
        T.get_or_init(|| {
            let m = crate::model::dna::iupac_mask();
            let mut t = [0u8; 256];
            for b in 0..256 { if m[b] != 0 { let u = (b as u8) & !0x20; t[b] = if u == 85 { 84 } else { u }; } }
            t
        })
    }

    /// The starts of the records (lines beginning with '>').
    fn record_starts(p: &[u8]) -> Vec<usize> {
        let mut starts = vec![];
        let (mut i, n) = (0, p.len());
        while i < n {
            let e = bytes::line_end(p, i);
            if e > i && p[i] == 62 { starts.push(i); }
            i = bytes::next_line(p, e);
        }
        starts
    }

    /// All records in the file. A record without a sequence (an empty header, an empty record) is skipped, like an empty
    /// record in Biopython, and the remaining records are read. A record with letters outside IUPAC fails the parse with
    /// an explicit error: silently discarding the letters would yield a plausible but wrong sequence.
    pub fn parse_all(p: &[u8]) -> Result<Vec<SeqRecord>, Error> {
        let p = bytes::strip_bom(p);
        let starts = record_starts(p);
        if starts.len() <= 1 { return Ok(vec![parse_one(p)?]); }
        let mut out = vec![];
        let mut first_err = None;
        for (k, &from) in starts.iter().enumerate() {
            let to = if k + 1 < starts.len() { starts[k + 1] } else { p.len() };
            match parse_one(&p[from..to]) {
                Ok(mut r) => { r.records_in_file = starts.len() as i64; out.push(r); }
                Err(e) if is_empty_err(&e) => { if first_err.is_none() { first_err = Some(e); } }
                Err(e) => return Err(e),
            }
        }
        if out.is_empty() { Err(first_err.unwrap_or_else(err_empty)) } else { Ok(out) }
    }

    /// The first record in the file that has a sequence.
    pub fn parse(p: &[u8]) -> Result<SeqRecord, Error> {
        let p = bytes::strip_bom(p);
        let starts = record_starts(p);
        if starts.len() <= 1 { return parse_one(p); }
        let mut first_err = None;
        for (k, &from) in starts.iter().enumerate() {
            let to = if k + 1 < starts.len() { starts[k + 1] } else { p.len() };
            match parse_one(&p[from..to]) {
                Ok(mut r) => { r.records_in_file = starts.len() as i64; return Ok(r); }
                Err(e) if is_empty_err(&e) => { if first_err.is_none() { first_err = Some(e); } }
                Err(e) => return Err(e),
            }
        }
        // the text before the first '>' (if there is one) could also have been a sequence without a header
        Err(first_err.unwrap_or_else(err_empty))
    }

    fn is_empty_err(e: &Error) -> bool { e.domain == "SeqIOError" && e.value.get("empty").is_some() }

    /// One record: a header (optional) and the sequence lines up to the next '>'.
    ///
    /// IUPAC letters in any case are allowed (U is read as T). Spaces, tabs and digits are formatting (as in GenBank's
    /// ORIGIN), and '-' and '.' are alignment gaps: all of these are skipped, and the record stores the sequence without
    /// them. Punctuation, control characters and non-ASCII bytes are garbage from a corrupted file: they are skipped too,
    /// as one corrupted line should not cost the whole file.
    ///
    /// A letter outside the IUPAC nucleotide alphabet (E F I J L O P Q X Z), however, means a different alphabet, almost
    /// always a protein FASTA: parsing stops with an error that names the letter and the line. Such letters used to be
    /// discarded silently, and a protein file was read as a short, sensible-looking but wrong DNA sequence.
    fn parse_one(p: &[u8]) -> Result<SeqRecord, Error> {
        let mut r = SeqRecord::default();
        let n = p.len();
        let (mut headers, mut started, mut done) = (0i64, false, false);
        let tab = clean_table();
        let mut seq = Vec::with_capacity(n);
        let (mut i, mut line_no) = (0, 0usize);
        // The first non-empty line before a header: if the file has neither a header nor a single nucleotide letter, it is not FASTA.
        let mut first_text: Option<String> = None;
        while i < n {
            let e = bytes::line_end(p, i);
            line_no += 1;
            let first = if e > i { p[i] } else { 0 };
            if first == 62 {
                headers += 1;
                if started { done = true; } else {
                    started = true;
                    let h = bytes::string(p, i + 1, e);
                    let h = trim_ws(&h);
                    // Split at the first space: the name is everything before it, the rest is kept as is.
                    match h.find(' ') {
                        Some(sp) => { r.name = h[..sp].to_string(); r.definition = h[sp + 1..].to_string(); }
                        None => { r.name = h.to_string(); r.definition = String::new(); }
                    }
                }
            } else if e > i && first != 59 && !done {
                started = true;
                if headers == 0 && first_text.is_none() {
                    let t = bytes::string(p, i, e.min(i + 40));
                    if !t.trim().is_empty() { first_text = Some(t.trim().to_string()); }
                }
                for &b in &p[i..e] {
                    let v = tab[b as usize];
                    if v != 0 { seq.push(v); continue; }
                    if b.is_ascii_alphabetic() { return Err(err_foreign(p, i, e, b, line_no)); }
                }
            }
            i = bytes::next_line(p, e);
        }
        r.records_in_file = headers.max(1);
        if seq.is_empty() {
            // Neither a header nor a single IUPAC letter, only digits, punctuation and spaces: the file does not look like
            // a sequence, and saying that the file contains no sequence would be imprecise.
            if headers == 0 { if let Some(t) = first_text { return Err(err_not_sequence(&format!("no FASTA header and no nucleotide letters: {t}"))); } }
            return Err(err_empty());
        }
        seq.shrink_to_fit();
        r.bases = seq;
        Ok(r)
    }

    fn err_foreign(p: &[u8], a: usize, b: usize, ch: u8, line_no: usize) -> Error {
        let line = bytes::string(p, a, b.min(a + 40));
        err_not_sequence(&format!("the letter “{}” on line {line_no} — is not an IUPAC nucleotide code; looks like a protein sequence, and the editor stores DNA only: {line}", ch as char))
    }

    pub fn write(r: &SeqRecord) -> String {
        let mut out = format!(">{}{}\n", r.name.replace(' ', "_"), if r.definition.is_empty() { String::new() } else { format!(" {}", r.definition) });
        for chunk in r.bases.chunks(60) { out += &String::from_utf8_lossy(chunk); out.push('\n'); }
        out
    }
}

// MARK: SnapGene

pub mod snapgene {
    use super::*;
    use quick_xml::events::{BytesStart, Event};
    use quick_xml::Reader;

    pub fn parse(bytes: &[u8], name: &str) -> Result<SeqRecord, Error> {
        let mut r = SeqRecord::default();
        r.name = name.to_string();
        let mut i = 0;
        let (mut fx, mut px): (Option<&[u8]>, Option<&[u8]>) = (None, None);
        while i + 5 <= bytes.len() {
            let t = bytes[i];
            let len = u32::from_be_bytes([bytes[i + 1], bytes[i + 2], bytes[i + 3], bytes[i + 4]]) as usize;
            let start = i + 5;
            // The packet length exceeds what is left of the file: the file is truncated, or the length in the packet
            // header does not match its content (for example after editing the XML by hand). What is there is taken — the
            // feature XML is parsed up to the first error — and reading ends at this packet.
            let end = (start + len).min(bytes.len());
            let truncated = start + len > bytes.len();
            match t {
                0x00 => {
                    if len > 0 {
                        r.circular = bytes[start] & 0x01 != 0;
                        r.bases = bytes[start + 1..end].iter().map(|b| b & !0x20).collect();
                    }
                }
                0x0A => fx = Some(&bytes[start..end]),
                0x05 => px = Some(&bytes[start..end]),
                _ => {}
            }
            if truncated { break; }
            i = end;
        }
        if r.bases.is_empty() { return Err(err_empty()); }
        let n = r.length();
        if let Some(x) = fx { r.features.extend(FeatureXml::new(n, false).parse(x)); }
        if let Some(x) = px { r.features.extend(FeatureXml::new(n, true).parse(x)); }
        Ok(r)
    }

    /// The text of a qualifier value: for an HTML wrapper the tags are stripped and the HTML entities are expanded.
    pub fn qualifier_text(value: &str) -> String {
        let head: String = value.trim_start_matches([' ', '\n', '\r', '\t']).chars().take(5).collect::<String>().to_lowercase();
        if head != "<html" { return value.to_string(); }
        let mut t = String::with_capacity(value.len());
        // <[^>]*> — a tag without a closing ">" is not stripped.
        let chars: Vec<char> = value.chars().collect();
        let mut i = 0;
        while i < chars.len() {
            if chars[i] == '<' {
                if let Some(j) = chars[i + 1..].iter().position(|&c| c == '>') { i += j + 2; continue; }
            }
            t.push(chars[i]);
            i += 1;
        }
        for (e, c) in [("&lt;", "<"), ("&gt;", ">"), ("&quot;", "\""), ("&#39;", "'"), ("&apos;", "'"), ("&nbsp;", "\u{00A0}"), ("&amp;", "&")] {
            t = t.replace(e, c);
        }
        t
    }

    struct FeatureXml {
        length: i64, primers: bool,
        out: Vec<SeqFeature>, current: Option<SeqFeature>, strand: i64,
        qualifier_name: Option<String>, groups: Vec<Vec<SeqSegment>>,
    }

    fn attrs(e: &BytesStart) -> Vec<(String, String)> {
        e.attributes().filter_map(|a| a.ok()).map(|a| {
            let k = String::from_utf8_lossy(a.key.as_ref()).into_owned();
            let v = a.unescape_value().map(|c| c.into_owned()).unwrap_or_else(|_| String::from_utf8_lossy(&a.value).into_owned());
            (k, v)
        }).collect()
    }
    fn get<'a>(a: &'a [(String, String)], k: &str) -> Option<&'a str> { a.iter().find(|x| x.0 == k).map(|x| x.1.as_str()) }

    impl FeatureXml {
        fn new(length: i64, primers: bool) -> Self {
            FeatureXml { length, primers, out: vec![], current: None, strand: 1, qualifier_name: None, groups: vec![] }
        }

        fn parse(mut self, data: &[u8]) -> Vec<SeqFeature> {
            let mut rd = Reader::from_reader(data);
            let mut buf = Vec::new();
            loop {
                match rd.read_event_into(&mut buf) {
                    Ok(Event::Start(e)) => { let name = String::from_utf8_lossy(e.name().as_ref()).into_owned(); let a = attrs(&e); self.start(&name, &a); }
                    Ok(Event::Empty(e)) => { let name = String::from_utf8_lossy(e.name().as_ref()).into_owned(); let a = attrs(&e); self.start(&name, &a); self.end(&name); }
                    Ok(Event::End(e)) => { let name = String::from_utf8_lossy(e.name().as_ref()).into_owned(); self.end(&name); }
                    Ok(Event::Eof) => break,
                    Err(_) => break, // XMLParser also stops at an error, keeping what it has parsed.
                    _ => {}
                }
                buf.clear();
            }
            self.out
        }

        /// A range "a-b" (1-based, both ends inclusive; b < a means across the origin of the circle). An invalid range
        /// (not two positive numbers, or out of the length) yields an empty list: one feature is lost, not the file.
        fn segments(&self, spec: &str) -> Vec<SeqSegment> {
            let raw: Vec<&str> = spec.trim().split('-').collect();
            if raw.len() != 2 { return vec![]; }
            let (Some(a), Some(b)) = (text::parse_int(raw[0].trim()), text::parse_int(raw[1].trim())) else { return vec![] };
            // for primers (BindingSite location) the coordinates are 0-based
            let (lo, hi) = if self.primers { (0, self.length - 1) } else { (1, self.length) };
            if a < lo || b < lo || a > hi || b > hi { return vec![]; }
            let (mut start, mut end) = (a - 1, b);
            if self.primers { start += 1; end += 1; }
            if start >= end {
                let mut segs = vec![SeqSegment::new(start, self.length, self.strand), SeqSegment::new(0, end, self.strand)];
                if self.strand < 0 { segs.reverse(); }
                return segs;
            }
            vec![SeqSegment::new(start, end, self.strand)]
        }

        fn start(&mut self, name: &str, a: &[(String, String)]) {
            match name {
                "Feature" => {
                    self.strand = match get(a, "directionality") { Some("1") => 1, Some("2") => -1, _ => 0 };
                    let mut f = SeqFeature::new(get(a, "type").unwrap_or("misc_feature"), vec![]);
                    self.groups.clear();
                    if let Some(n) = get(a, "name") { f.qualifiers.push(SeqQualifier::new("label", Some(n))); }
                    self.current = Some(f);
                }
                "Segment" => {
                    if get(a, "type") == Some("gap") { return; }
                    let segs = self.segments(get(a, "range").unwrap_or(""));
                    if !segs.is_empty() { self.groups.push(segs.clone()); }
                    if let Some(f) = &mut self.current { f.segments.extend(segs); }
                }
                "Q" => self.qualifier_name = get(a, "name").map(|s| s.to_string()),
                "V" => {
                    let (Some(q), Some(f)) = (self.qualifier_name.clone(), self.current.as_mut()) else { return };
                    let v = get(a, "text").or_else(|| get(a, "predef")).or_else(|| get(a, "int"));
                    if q == "label" && f.qualifier("label").is_some() { return; }
                    f.qualifiers.push(SeqQualifier { key: q, value: v.map(qualifier_text) });
                }
                "Primer" => {
                    let mut f = SeqFeature::new("primer_bind", vec![]);
                    if let Some(n) = get(a, "name") { f.qualifiers.push(SeqQualifier::new("label", Some(n))); }
                    if let Some(s) = get(a, "sequence") { f.qualifiers.push(SeqQualifier::new("note", Some(&format!("sequence: {s}")))); }
                    self.current = Some(f);
                }
                "BindingSite" => {
                    self.strand = if get(a, "boundStrand") == Some("1") { -1 } else { 1 };
                    let empty = self.current.as_ref().map(|f| f.segments.is_empty()) == Some(true);
                    if empty {
                        let segs = self.segments(get(a, "location").unwrap_or(""));
                        if let Some(f) = &mut self.current { f.segments = segs; }
                    }
                }
                _ => {}
            }
        }

        fn end(&mut self, name: &str) {
            if name == "Feature" || name == "Primer" {
                if let Some(mut f) = self.current.take() {
                    if !f.segments.is_empty() {
                        // GCLab writes the partial-end flags into .dna as qualifiers (snapgene_write): here they are turned
                        // back into flags.
                        if name == "Feature" {
                            let mut take = |key: &str| {
                                let found = f.qualifiers.iter().any(|q| q.key == key && q.value.as_deref() == Some("true"));
                                if found { f.qualifiers.retain(|q| q.key != key); }
                                found
                            };
                            let (ps, pe) = (take(crate::snapgene_write::PARTIAL_START_KEY), take(crate::snapgene_write::PARTIAL_END_KEY));
                            f.partial_start = ps;
                            f.partial_end = pe;
                            // An insertion site (a zero-length feature, a^b in GenBank) is written as a single base plus a
                            // zero_length qualifier: "true" means the point after the base, "before" the point before it.
                            if let Some(k) = f.qualifiers.iter().position(|q| q.key == crate::snapgene_write::ZERO_LENGTH_KEY) {
                                let v = f.qualifiers[k].value.clone().unwrap_or_default();
                                if (v == "true" || v == "before") && f.segments.len() == 1 && f.segments[0].length() == 1 {
                                    let sg = f.segments[0];
                                    let at = if v == "before" { sg.start } else { sg.end };
                                    f.segments = vec![SeqSegment::new(at, at, sg.strand)];
                                    f.qualifiers.remove(k);
                                }
                            }
                            // A label from the name attribute that matches the name the feature would get without it
                            // (gene, product, … or the type) is not a qualifier of the original record but a display name:
                            // SnapGene requires a name on every feature.
                            if let Some(k) = f.qualifiers.iter().position(|q| q.key == "label") {
                                let label = f.qualifiers[k].value.clone().unwrap_or_default();
                                let mut probe = f.clone();
                                probe.qualifiers.remove(k);
                                if probe.qualifiers.iter().all(|q| q.key != "label") && probe.name() == label { f.qualifiers.remove(k); }
                            }
                        }
                        if name == "Feature" && self.groups.len() > 1 && f.segments.iter().all(|s| s.strand < 0) {
                            f.segments = self.groups.iter().rev().flatten().copied().collect();
                        }
                        self.out.push(f);
                    }
                }
            }
            if name == "Q" { self.qualifier_name = None; }
        }
    }
}

// MARK: Bytes

pub mod bytes {
    /// Without a UTF-8 byte order mark (EF BB BF) at the start.
    pub fn strip_bom(p: &[u8]) -> &[u8] { if p.starts_with(&[0xEF, 0xBB, 0xBF]) { &p[3..] } else { p } }

    /// The end of the line starting at `i`: the first LF or CR, or the end of the data.
    #[inline]
    pub fn line_end(p: &[u8], i: usize) -> usize {
        if i >= p.len() { return p.len(); }
        let mut e = memchr::memchr(10, &p[i..]).map(|x| x + i).unwrap_or(p.len());
        if e > i { if let Some(cr) = memchr::memchr(13, &p[i..e]) { e = i + cr; } }
        e
    }
    /// The start of the next line: CRLF counts as one line break.
    #[inline]
    pub fn next_line(p: &[u8], e: usize) -> usize { if e + 1 < p.len() && p[e] == 13 && p[e + 1] == 10 { e + 2 } else { e + 1 } }
    pub fn string(p: &[u8], a: usize, b: usize) -> String { String::from_utf8_lossy(&p[a..b]).into_owned() }
    #[inline]
    pub fn trim(p: &[u8], a: usize, b: usize) -> (usize, usize) {
        let (mut a, mut b) = (a, b);
        while a < b && (p[a] == 32 || p[a] == 9) { a += 1; }
        while b > a && (p[b - 1] == 32 || p[b - 1] == 9) { b -= 1; }
        (a, b)
    }
    pub fn contains(p: &[u8], s: &[u8]) -> bool { memchr::memmem::find(p, s).is_some() }
}
