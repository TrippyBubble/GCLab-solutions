//! The buffer for a double digest, from the activity table that the user loads (CSV or JSON); the choice of a common
//! buffer. The program itself contains no manufacturers' figures.

use crate::enzymes::Enzyme;
use crate::num::format as nf;
use crate::text::{trim_ws, trim_ws_nl};
use crate::Error;
use serde::{Deserialize, Serialize, Serializer, Deserializer};
use std::collections::{BTreeMap, HashMap, HashSet};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct DigestActivity { pub low: f64, pub high: f64, pub is_below: bool }

impl DigestActivity {
    pub fn exact(p: f64) -> Self { DigestActivity { low: p, high: p, is_below: false } }
    pub fn label(&self) -> String {
        if self.is_below { return format!("<{}%", nf(self.high, 1)); }
        if self.low == self.high { return format!("{}%", nf(self.low, 1)); }
        format!("{}–{}%", nf(self.low, 1), nf(self.high, 1))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Level { Comfortable = 0, Acceptable = 1, Unknown = 2, Insufficient = 3 }
impl Serialize for Level { fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> { s.serialize_i64(*self as i64) } }
impl<'de> Deserialize<'de> for Level {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        Ok(match i64::deserialize(d)? { 0 => Level::Comfortable, 1 => Level::Acceptable, 2 => Level::Unknown, _ => Level::Insufficient })
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DigestBufferEntry { pub enzyme: String, pub activities: BTreeMap<String, DigestActivity>, pub recommended: Option<String>, pub temperature: Option<f64>, pub notes: String }

impl DigestBufferEntry {
    pub fn is_recommended(&self, buffer: &str) -> bool {
        let Some(mark) = &self.recommended else { return false };
        let key = normalized_buffer(mark);
        !key.is_empty() && key == normalized_buffer(buffer)
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DigestBufferTable { pub source: String, pub buffers: Vec<String>, pub entries: Vec<DigestBufferEntry> }

pub fn normalized_name(n: &str) -> String { n.to_lowercase().chars().filter(|c| c.is_alphabetic() || c.is_numeric()).collect() }
pub fn normalized_buffer(n: &str) -> String { n.to_lowercase().chars().filter(|c| !c.is_whitespace()).collect() }

impl DigestBufferTable {
    pub fn is_empty(&self) -> bool { self.buffers.is_empty() || self.entries.is_empty() }
    pub fn entry(&self, enzyme: &str) -> Option<&DigestBufferEntry> {
        let key = normalized_name(enzyme);
        if key.is_empty() { return None; }
        self.entries.iter().find(|e| { let k = normalized_name(&e.enzyme); !k.is_empty() && k == key })
    }
}

fn err_line(n: usize, what: &str) -> Error { Error::typed("DigestBufferError", serde_json::json!({"atLine": {"_0": n, "_1": what}}), &format!("Line {n}: {what}")) }
fn err_file(what: &str) -> Error { Error::typed("DigestBufferError", serde_json::json!({"file": {"_0": what}}), what) }

const CP1251: [u16; 128] = [
    0x0402, 0x0403, 0x201A, 0x0453, 0x201E, 0x2026, 0x2020, 0x2021, 0x20AC, 0x2030, 0x0409, 0x2039, 0x040A, 0x040C, 0x040B, 0x040F,
    0x0452, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014, 0xFFFD, 0x2122, 0x0459, 0x203A, 0x045A, 0x045C, 0x045B, 0x045F,
    0x00A0, 0x040E, 0x045E, 0x0408, 0x00A4, 0x0490, 0x00A6, 0x00A7, 0x0401, 0x00A9, 0x0404, 0x00AB, 0x00AC, 0x00AD, 0x00AE, 0x0407,
    0x00B0, 0x00B1, 0x0406, 0x0456, 0x0491, 0x00B5, 0x00B6, 0x00B7, 0x0451, 0x2116, 0x0454, 0x00BB, 0x0458, 0x0405, 0x0455, 0x0457,
    0x0410, 0x0411, 0x0412, 0x0413, 0x0414, 0x0415, 0x0416, 0x0417, 0x0418, 0x0419, 0x041A, 0x041B, 0x041C, 0x041D, 0x041E, 0x041F,
    0x0420, 0x0421, 0x0422, 0x0423, 0x0424, 0x0425, 0x0426, 0x0427, 0x0428, 0x0429, 0x042A, 0x042B, 0x042C, 0x042D, 0x042E, 0x042F,
    0x0430, 0x0431, 0x0432, 0x0433, 0x0434, 0x0435, 0x0436, 0x0437, 0x0438, 0x0439, 0x043A, 0x043B, 0x043C, 0x043D, 0x043E, 0x043F,
    0x0440, 0x0441, 0x0442, 0x0443, 0x0444, 0x0445, 0x0446, 0x0447, 0x0448, 0x0449, 0x044A, 0x044B, 0x044C, 0x044D, 0x044E, 0x044F,
];

pub fn decode(data: &[u8]) -> Result<String, Error> {
    if data.len() >= 2 && ((data[0] == 0xFF && data[1] == 0xFE) || (data[0] == 0xFE && data[1] == 0xFF)) {
        let le = data[0] == 0xFF;
        let units: Vec<u16> = data[2..].chunks_exact(2).map(|c| if le { u16::from_le_bytes([c[0], c[1]]) } else { u16::from_be_bytes([c[0], c[1]]) }).collect();
        if let Ok(s) = String::from_utf16(&units) { return Ok(strip_bom(&s)); }
    }
    if let Ok(s) = std::str::from_utf8(data) { return Ok(strip_bom(s)); }
    let s: String = data.iter().map(|&b| if b < 128 { b as char } else { char::from_u32(CP1251[(b - 128) as usize] as u32).unwrap_or('\u{FFFD}') }).collect();
    Ok(strip_bom(&s))
}
fn strip_bom(t: &str) -> String { t.strip_prefix('\u{FEFF}').unwrap_or(t).to_string() }

pub fn parse(data: &[u8]) -> Result<DigestBufferTable, Error> {
    let text = decode(data)?;
    let start = trim_ws_nl(&text);
    if start.starts_with('{') || start.starts_with('[') { return parse_json(&text); }
    parse_csv(&text)
}

#[derive(Clone)]
enum Column { Buffer(String), Recommended, Temperature, Notes, Unnamed }

const RECOMMENDED: &[&str] = &["recommended", "recommendedbuffer", "рекомендуемый", "рекомендуемыйбуфер", "рекомендованный", "рекомендованныйбуфер"];
const TEMPERATURE: &[&str] = &["temperature", "temp", "temp.", "temperature,°c", "temperature(°c)", "temperature°c", "incubationtemperature",
    "t,°c", "t(°c)", "t°c", "°c", "температура", "температура,°c", "температура(°c)", "температура°c", "температураинкубации"];
const NOTES: &[&str] = &["notes", "note", "comment", "comments", "примечание", "примечания", "комментарий", "комментарии"];
const UNKNOWN_MARKS: &[&str] = &["-", "\u{2013}", "\u{2014}", "\u{2212}", "?", "n/a", "na", "nd", "n.d.", "н/д", "нд", "н.д.", "нет данных", "no data", "unknown"];

fn column(title: &str) -> Column {
    let key = normalized_buffer(title).replace("°\u{0441}", "°c");
    if key.is_empty() { return Column::Unnamed; }
    if RECOMMENDED.contains(&key.as_str()) { return Column::Recommended; }
    if TEMPERATURE.contains(&key.as_str()) { return Column::Temperature; }
    if NOTES.contains(&key.as_str()) { return Column::Notes; }
    Column::Buffer(title.to_string())
}

pub fn parse_csv(text: &str) -> Result<DigestBufferTable, Error> {
    let unified = strip_bom(text).replace("\r\n", "\n").replace('\r', "\n");
    let mut source = String::new();
    let mut sep = ',';
    let mut columns: Vec<Column> = vec![];
    let mut buffers: Vec<String> = vec![];
    let mut header_line = 0usize;
    let mut entries = vec![];
    let mut seen: HashMap<String, usize> = HashMap::new();
    for (offset, raw) in unified.split('\n').enumerate() {
        let number = offset + 1;
        let trimmed = trim_ws(raw);
        if trimmed.is_empty() { continue; }
        if let Some(comment) = comment_text(trimmed) {
            if source.is_empty() { if let Some(v) = source_value(&comment) { source = v; } }
            continue;
        }
        if header_line == 0 {
            sep = detect_separator(raw);
            let titles = split_line(raw, sep).ok_or_else(|| err_line(number, "unclosed quote"))?;
            let mut keys: HashSet<String> = HashSet::new();
            let (mut has_r, mut has_t, mut has_n) = (false, false, false);
            for cell in titles.iter().skip(1) {
                let title = trim_ws(cell).to_string();
                let kind = column(&title);
                match &kind {
                    Column::Buffer(name) => {
                        let key = normalized_buffer(name);
                        if keys.contains(&key) { return Err(err_line(number, &format!("buffer “{name}” is given twice in the header"))); }
                        keys.insert(key);
                        buffers.push(name.clone());
                    }
                    Column::Recommended => { if has_r { return Err(err_line(number, "the recommended-buffer column is given twice")); } has_r = true; }
                    Column::Temperature => { if has_t { return Err(err_line(number, "the temperature column is given twice")); } has_t = true; }
                    Column::Notes => { if has_n { return Err(err_line(number, "the notes column is given twice")); } has_n = true; }
                    Column::Unnamed => {}
                }
                columns.push(kind);
            }
            if buffers.is_empty() { return Err(err_line(number, "the header has no buffer columns: the first column is the enzyme, then one column per buffer, separated by “;”, “,” or a tab")); }
            header_line = number;
            continue;
        }
        let raw_cells = split_line(raw, sep).ok_or_else(|| err_line(number, "unclosed quote"))?;
        let cells: Vec<String> = raw_cells.iter().map(|c| trim_ws(c).to_string()).collect();
        if cells.iter().all(|c| c.is_empty()) { continue; }
        let name = cells[0].clone();
        if name.is_empty() { return Err(err_line(number, "the first column has no enzyme name")); }
        let key = normalized_name(&name);
        if key.is_empty() { return Err(err_line(number, &format!("the enzyme name “{name}” has no letters"))); }
        if let Some(earlier) = seen.get(&key) { return Err(err_line(number, &format!("enzyme “{name}” was already on line {earlier}"))); }
        seen.insert(key, number);
        if cells.len() > columns.len() + 1 {
            for extra in &cells[columns.len() + 1..] {
                if !extra.is_empty() { return Err(err_line(number, &format!("more values than header columns (line {header_line}): extra “{extra}”"))); }
            }
        }
        let mut activities = BTreeMap::new();
        let (mut recommended, mut temperature, mut notes) = (None, None, String::new());
        for (c, kind) in columns.iter().enumerate() {
            let cell = cells.get(c + 1).cloned().unwrap_or_default();
            match kind {
                Column::Buffer(buffer) => match parse_activity(&cell) {
                    Cell::Unknown => {}
                    Cell::Value(a) => { activities.insert(buffer.clone(), a); }
                    Cell::Invalid(why) => return Err(err_line(number, &format!("column “{buffer}”: {why}"))),
                },
                Column::Recommended => if !cell.is_empty() { recommended = Some(cell); },
                Column::Temperature => {
                    let (v, ok) = parse_temperature(&cell);
                    if !ok { return Err(err_line(number, &format!("cannot read the temperature “{cell}”: a number of degrees Celsius is needed"))); }
                    temperature = v;
                }
                Column::Notes => notes = cell,
                Column::Unnamed => if !cell.is_empty() { return Err(err_line(number, &format!("value “{cell}” is in a column without a name (the header is line {header_line})"))); },
            }
        }
        entries.push(DigestBufferEntry { enzyme: name, activities, recommended, temperature, notes });
    }
    if header_line == 0 { return Err(err_file("The file has no table: a header line is needed — the enzyme and the buffer names")); }
    if entries.is_empty() { return Err(err_file("The table has no enzymes")); }
    Ok(DigestBufferTable { source, buffers, entries })
}

fn comment_text(trimmed: &str) -> Option<String> {
    let mut body = trimmed.to_string();
    if trimmed.starts_with("\"#") {
        if let Some(cells) = split_line(trimmed, ',') { if let Some(f) = cells.first() { body = f.clone(); } }
    } else if !trimmed.starts_with('#') { return None; }
    let t = body.trim_start_matches('#');
    Some(t.trim_matches(|c| c == ' ' || c == '\t' || c == ';' || c == ',' || c == '"').to_string())
}

fn source_value(comment: &str) -> Option<String> {
    let lower = comment.to_lowercase();
    for key in ["source", "source"] {
        if lower.starts_with(key) {
            let rest = trim_ws(crate::text::drop_first(comment, key.chars().count()));
            if rest.starts_with(':') || rest.starts_with('=') { return Some(trim_ws(&rest[1..]).to_string()); }
        }
    }
    None
}

fn detect_separator(line: &str) -> char {
    let (mut tabs, mut semis, mut commas, mut inq) = (0, 0, 0, false);
    for ch in line.chars() {
        if ch == '"' { inq = !inq; continue; }
        if inq { continue; }
        match ch { '\t' => tabs += 1, ';' => semis += 1, ',' => commas += 1, _ => {} }
    }
    if tabs > 0 && tabs >= semis && tabs >= commas { return '\t'; }
    if semis > 0 && semis >= commas { return ';'; }
    ','
}

pub fn split_line(line: &str, sep: char) -> Option<Vec<String>> {
    let chars: Vec<char> = line.chars().collect();
    let mut cells = vec![];
    let mut current = String::new();
    let mut inq = false;
    let mut i = 0;
    while i < chars.len() {
        let ch = chars[i];
        if inq {
            if ch == '"' { if i + 1 < chars.len() && chars[i + 1] == '"' { current.push(ch); i += 1; } else { inq = false; } } else { current.push(ch); }
        } else if ch == '"' { inq = true; }
        else if ch == sep { cells.push(std::mem::take(&mut current)); }
        else { current.push(ch); }
        i += 1;
    }
    if inq { return None; }
    cells.push(current);
    Some(cells)
}

pub enum Cell { Unknown, Value(DigestActivity), Invalid(String) }

fn non_negative(s: &str) -> Option<f64> { crate::text::parse_f64(s).filter(|v| v.is_finite() && *v >= 0.0) }

pub fn parse_activity(raw: &str) -> Cell {
    let s0 = raw.replace('%', "").replace('\u{00A0}', " ");
    let s1 = trim_ws(&s0).to_string();
    if s1.is_empty() || UNKNOWN_MARKS.contains(&s1.to_lowercase().as_str()) { return Cell::Unknown; }
    let mut s = s1.replace(' ', "").replace(',', ".");
    for m in ["\u{2212}", "\u{2013}", "\u{2014}"] { s = s.replace(m, "-"); }
    let bad = format!("cannot read the activity “{raw}”: a percentage is needed, written as “<10” or a range “50-100”; an empty cell means no data");
    if s.starts_with('<') || s.starts_with('\u{2264}') {
        let rest = crate::text::drop_first(&s, 1);
        return match non_negative(rest) { Some(l) if l > 0.0 => Cell::Value(DigestActivity { low: 0.0, high: l, is_below: true }), _ => Cell::Invalid(bad) };
    }
    let chars: Vec<char> = s.chars().collect();
    if let Some(dash) = (1..chars.len()).find(|&i| chars[i] == '-') {
        let lo: String = chars[..dash].iter().collect();
        let hi: String = chars[dash + 1..].iter().collect();
        return match (non_negative(&lo), non_negative(&hi)) { (Some(l), Some(h)) if l <= h => Cell::Value(DigestActivity { low: l, high: h, is_below: false }), _ => Cell::Invalid(bad) };
    }
    match non_negative(&s) { Some(p) => Cell::Value(DigestActivity::exact(p)), None => Cell::Invalid(bad) }
}

pub fn parse_temperature(raw: &str) -> (Option<f64>, bool) {
    let lowered = raw.to_lowercase().replace('\u{00A0}', " ");
    let mut s = trim_ws(&lowered).to_string();
    if s.is_empty() || UNKNOWN_MARKS.contains(&s.as_str()) { return (None, true); }
    for u in ["°", "c", "\u{0441}", " "] { s = s.replace(u, ""); }
    s = s.replace(',', ".").replace('\u{2212}', "-");
    match crate::text::parse_f64(&s) { Some(v) if v.is_finite() => (Some(v), true), _ => (None, false) }
}

pub fn parse_json(text: &str) -> Result<DigestBufferTable, Error> {
    let t = strip_bom(text);
    let parsed: serde_json::Value = serde_json::from_str(&t).map_err(|e| err_line(e.line().max(1), &format!("the file cannot be read as JSON ({e})")))?;
    let root = parsed.as_object().ok_or_else(|| err_file("The JSON needs an object with the fields source, buffers and enzymes"))?;
    let source = root.get("source").and_then(|v| v.as_str()).map(|s| trim_ws_nl(s).to_string()).unwrap_or_default();
    let raw_buffers = root.get("buffers").and_then(|v| v.as_array()).filter(|a| !a.is_empty()).ok_or_else(|| err_file("The JSON has no buffer list “buffers”"))?;
    let mut buffers = vec![];
    let mut by_key: HashMap<String, String> = HashMap::new();
    for item in raw_buffers {
        let raw = item.as_str().ok_or_else(|| err_file("The “buffers” list must hold buffer names as strings"))?;
        let name = trim_ws(raw).to_string();
        let key = normalized_buffer(&name);
        if key.is_empty() { return Err(err_file("The “buffers” list has an empty name")); }
        if by_key.contains_key(&key) { return Err(err_file(&format!("Buffer “{name}” is given twice in “buffers”"))); }
        by_key.insert(key, name.clone());
        buffers.push(name);
    }
    let raw_enzymes = root.get("enzymes").and_then(|v| v.as_array()).ok_or_else(|| err_file("The JSON has no enzyme list “enzymes”"))?;
    let number = |v: &serde_json::Value| -> Option<f64> { if v.is_string() { None } else if let Some(b) = v.as_bool() { Some(if b { 1.0 } else { 0.0 }) } else { v.as_f64() } };
    let mut entries = vec![];
    let mut seen: HashMap<String, usize> = HashMap::new();
    for (offset, item) in raw_enzymes.iter().enumerate() {
        let position = offset + 1;
        let fields = item.as_object().ok_or_else(|| err_file(&format!("Enzyme no.{position}: an object with the fields name and activity is needed")))?;
        let raw_name = fields.get("name").and_then(|v| v.as_str()).ok_or_else(|| err_file(&format!("Enzyme no.{position}: no name “name”")))?;
        let name = trim_ws(raw_name).to_string();
        let key = normalized_name(&name);
        if key.is_empty() { return Err(err_file(&format!("Enzyme no.{position}: the name “{name}” has no letters"))); }
        if let Some(e) = seen.get(&key) { return Err(err_file(&format!("Enzyme no.{position} ({name}) was already given as no.{e}"))); }
        seen.insert(key, position);
        let place = format!("Enzyme no.{position} ({name})");
        let mut activities = BTreeMap::new();
        if let Some(raw_activity) = fields.get("activity").filter(|v| !v.is_null()) {
            let cells = raw_activity.as_object().ok_or_else(|| err_file(&format!("{place}: “activity” — an object “buffer: percent”")))?;
            let mut keys: Vec<&String> = cells.keys().collect();
            keys.sort();
            for bk in keys {
                let buffer = by_key.get(&normalized_buffer(bk)).ok_or_else(|| err_file(&format!("{place}: buffer “{bk}” is not in the “buffers” list")))?;
                let value = &cells[bk];
                if value.is_null() { continue; }
                if let Some(written) = value.as_str() {
                    match parse_activity(written) {
                        Cell::Unknown => {}
                        Cell::Value(a) => { activities.insert(buffer.clone(), a); }
                        Cell::Invalid(why) => return Err(err_file(&format!("{place}, buffer “{buffer}”: {why}"))),
                    }
                } else if let Some(p) = number(value) {
                    if !p.is_finite() || p < 0.0 { return Err(err_file(&format!("{place}, buffer “{buffer}”: activity cannot be negative"))); }
                    activities.insert(buffer.clone(), DigestActivity::exact(p));
                } else { return Err(err_file(&format!("{place}, buffer “{buffer}”: activity is a number, a string or null"))); }
            }
        }
        let recommended = fields.get("recommended").and_then(|v| v.as_str()).map(|m| trim_ws(m).to_string()).filter(|m| !m.is_empty());
        let mut temperature = None;
        if let Some(rt) = fields.get("temperature").filter(|v| !v.is_null()) {
            if let Some(w) = rt.as_str() {
                let (v, ok) = parse_temperature(w);
                if !ok { return Err(err_file(&format!("{place}: cannot read the temperature “{w}”: a number of degrees Celsius is needed"))); }
                temperature = v;
            } else if let Some(d) = number(rt).filter(|d| d.is_finite()) { temperature = Some(d); }
            else { return Err(err_file(&format!("{place}: temperature is a number of degrees Celsius"))); }
        }
        let notes = fields.get("notes").and_then(|v| v.as_str()).map(|n| trim_ws_nl(n).to_string()).unwrap_or_default();
        entries.push(DigestBufferEntry { enzyme: name, activities, recommended, temperature, notes });
    }
    if entries.is_empty() { return Err(err_file("The table has no enzymes")); }
    Ok(DigestBufferTable { source, buffers, entries })
}

// MARK: Buffer choice

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Verdict { #[serde(rename = "simultaneous")] Simultaneous, #[serde(rename = "reduced")] Reduced, #[serde(rename = "sequential")] Sequential, #[serde(rename = "undetermined")] Undetermined }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DigestEnzymeStatus { pub name: String, pub entry: Option<DigestBufferEntry> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DigestEnzymeActivity { pub enzyme: String, pub activity: Option<DigestActivity>, pub level: Level, pub recommended: bool, pub temperature: Option<f64> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct DigestBufferCandidate { pub buffer: String, pub activities: Vec<DigestEnzymeActivity>, pub level: Level, pub limiting: Option<String>, pub limiting_activity: Option<DigestActivity>, pub unknown: Vec<String> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DigestSequentialStep { pub number: i64, pub buffer: String, pub enzymes: Vec<DigestEnzymeActivity>, pub level: Level }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct DigestBufferAdvice {
    pub source: String, pub enzymes: Vec<DigestEnzymeStatus>, pub missing: Vec<String>, pub candidates: Vec<DigestBufferCandidate>, pub verdict: Verdict,
    pub best: Option<DigestBufferCandidate>, pub sequential: Vec<DigestSequentialStep>, pub needs_cleanup: bool, pub temperatures_differ: bool,
    pub summary: String, pub notes: Vec<String>,
}

pub const COMFORTABLE: f64 = 75.0;
pub const ACCEPTABLE: f64 = 50.0;

pub fn level(a: Option<&DigestActivity>) -> Level {
    match a { None => Level::Unknown, Some(k) if k.low >= COMFORTABLE => Level::Comfortable, Some(k) if k.low >= ACCEPTABLE => Level::Acceptable, _ => Level::Insufficient }
}

fn row(s: &DigestEnzymeStatus, buffer: &str) -> DigestEnzymeActivity {
    let (mut activity, mut recommended, mut temperature) = (None, false, None);
    if let Some(k) = &s.entry { activity = k.activities.get(buffer).copied(); recommended = k.is_recommended(buffer); temperature = k.temperature; }
    DigestEnzymeActivity { enzyme: s.name.clone(), level: level(activity.as_ref()), activity, recommended, temperature }
}

fn listing(rows: &[DigestEnzymeActivity]) -> String {
    rows.iter().map(|r| format!("{} — {}", r.enzyme, r.activity.map(|a| a.label()).unwrap_or_else(|| "no data".into()))).collect::<Vec<_>>().join(", ")
}
fn gaps(c: &[DigestBufferCandidate]) -> Vec<String> {
    c.iter().filter(|x| x.level == Level::Unknown).map(|x| format!("“{}” — no data for {}", x.buffer, x.unknown.join(", "))).collect()
}

fn strongest(entry: &DigestBufferEntry, table: &DigestBufferTable) -> Option<String> {
    let (mut found, mut low, mut rec) = (None, -1.0f64, false);
    for b in &table.buffers {
        let Some(a) = entry.activities.get(b) else { continue };
        let r = entry.is_recommended(b);
        if a.low > low || (a.low == low && r && !rec) { found = Some(b.clone()); low = a.low; rec = r; }
    }
    found
}

pub fn sequential_steps(statuses: &[DigestEnzymeStatus], table: &DigestBufferTable, threshold: f64) -> Vec<DigestSequentialStep> {
    let mut remaining: Vec<usize> = statuses.iter().enumerate().filter(|(_, s)| s.entry.as_ref().is_some_and(|e| !e.activities.is_empty())).map(|(i, _)| i).collect();
    let mut groups: Vec<(String, Vec<usize>)> = vec![];
    while !remaining.is_empty() {
        let (mut chosen, mut cm, mut cmin, mut cmarks): (Option<String>, Vec<usize>, f64, i64) = (None, vec![], -1.0, -1);
        for b in &table.buffers {
            let (mut members, mut min_low, mut marks) = (vec![], f64::INFINITY, 0i64);
            for &i in &remaining {
                let Some(k) = &statuses[i].entry else { continue };
                let Some(a) = k.activities.get(b) else { continue };
                if a.low < threshold { continue; }
                members.push(i);
                if a.low < min_low { min_low = a.low; }
                if k.is_recommended(b) { marks += 1; }
            }
            if members.is_empty() { continue; }
            let better = if members.len() != cm.len() { members.len() > cm.len() } else if min_low != cmin { min_low > cmin } else { marks > cmarks };
            if better { chosen = Some(b.clone()); cm = members; cmin = min_low; cmarks = marks; }
        }
        if let Some(b) = chosen {
            remaining.retain(|i| !cm.contains(i));
            groups.push((b, cm));
        } else {
            let i = remaining.remove(0);
            if let Some(k) = &statuses[i].entry { if let Some(b) = strongest(k, table) { groups.push((b, vec![i])); } }
        }
    }
    groups.sort_by_key(|g| g.1.first().copied().unwrap_or(0));
    groups.iter().enumerate().map(|(o, (b, members))| {
        let rows: Vec<DigestEnzymeActivity> = members.iter().map(|&i| row(&statuses[i], b)).collect();
        let worst = rows.iter().map(|r| r.level).max().unwrap_or(Level::Comfortable).max(Level::Comfortable);
        DigestSequentialStep { number: o as i64 + 1, buffer: b.clone(), enzymes: rows, level: worst }
    }).collect()
}

pub fn advise_enzymes(list: &[Enzyme], table: &DigestBufferTable) -> DigestBufferAdvice { advise(&list.iter().map(|e| e.name.clone()).collect::<Vec<_>>(), table) }

pub fn advise(names: &[String], table: &DigestBufferTable) -> DigestBufferAdvice {
    let mut statuses = vec![];
    let mut missing = vec![];
    let mut seen: HashSet<String> = HashSet::new();
    for raw in names {
        let name = trim_ws(raw).to_string();
        let key = normalized_name(&name);
        if key.is_empty() || seen.contains(&key) { continue; }
        seen.insert(key);
        let found = table.entry(&name).cloned();
        if found.is_none() { missing.push(name.clone()); }
        statuses.push(DigestEnzymeStatus { name, entry: found });
    }
    struct Scored { c: DigestBufferCandidate, min_low: f64, sum_low: f64, marks: i64, column: usize }
    let mut scored = vec![];
    for (column, buffer) in table.buffers.iter().enumerate() {
        let (mut rows, mut unknown) = (vec![], vec![]);
        let (mut weakest, mut weakest_low): (Option<DigestEnzymeActivity>, f64) = (None, -1.0);
        let (mut sum_low, mut marks, mut any_bad, mut all_ok) = (0.0f64, 0i64, false, true);
        for s in &statuses {
            let item = row(s, buffer);
            rows.push(item.clone());
            if item.recommended { marks += 1; }
            let Some(k) = item.activity else { unknown.push(s.name.clone()); continue };
            sum_low += k.low;
            if item.level == Level::Insufficient { any_bad = true; }
            if item.level != Level::Comfortable { all_ok = false; }
            if weakest.is_none() || k.low < weakest_low { weakest_low = k.low; weakest = Some(item); }
        }
        let lvl = if any_bad { Level::Insufficient } else if rows.is_empty() || !unknown.is_empty() { Level::Unknown } else if all_ok { Level::Comfortable } else { Level::Acceptable };
        let c = DigestBufferCandidate { buffer: buffer.clone(), activities: rows, level: lvl, limiting: weakest.as_ref().map(|w| w.enzyme.clone()), limiting_activity: weakest.and_then(|w| w.activity), unknown };
        scored.push(Scored { c, min_low: weakest_low, sum_low, marks, column });
    }
    scored.sort_by(|a, b| {
        if a.c.level != b.c.level { return (a.c.level as i64).cmp(&(b.c.level as i64)); }
        if a.min_low != b.min_low { return b.min_low.partial_cmp(&a.min_low).unwrap(); }
        if a.sum_low != b.sum_low { return b.sum_low.partial_cmp(&a.sum_low).unwrap(); }
        if a.marks != b.marks { return b.marks.cmp(&a.marks); }
        a.column.cmp(&b.column)
    });
    let ranked: Vec<DigestBufferCandidate> = scored.into_iter().map(|s| s.c).collect();
    let mut verdict = Verdict::Undetermined;
    let mut best = None;
    if !table.is_empty() && !statuses.is_empty() && missing.is_empty() {
        if let Some(top) = ranked.first() {
            match top.level {
                Level::Comfortable => { verdict = Verdict::Simultaneous; best = Some(top.clone()); }
                Level::Acceptable => { verdict = Verdict::Reduced; best = Some(top.clone()); }
                Level::Unknown => verdict = Verdict::Undetermined,
                Level::Insufficient => verdict = Verdict::Sequential,
            }
        }
    }
    let mut steps = vec![];
    if statuses.len() > 1 {
        if verdict == Verdict::Sequential { steps = sequential_steps(&statuses, table, ACCEPTABLE); }
        else if verdict == Verdict::Reduced {
            let alt = sequential_steps(&statuses, table, COMFORTABLE);
            if alt.len() > 1 && alt.iter().all(|s| s.level == Level::Comfortable) { steps = alt; }
        }
    }
    let step_buffers: HashSet<&String> = steps.iter().map(|s| &s.buffer).collect();
    let needs_cleanup = step_buffers.len() > 1;
    let threshold = format!("{}%", nf(ACCEPTABLE, 0));
    let summary = if table.is_empty() {
        "Buffer unknown: no table of enzyme activity in buffers is loaded. Load your own table (CSV or JSON) — the program ships no manufacturer figures.".to_string()
    } else if statuses.is_empty() { "No enzymes selected.".into() }
    else if !missing.is_empty() {
        let who = missing.join(", ");
        if missing.len() == 1 { format!("Buffer unknown: enzyme {who} is not in the table.") } else { format!("Buffer unknown: enzymes {who} are not in the table.") }
    } else {
        match verdict {
            Verdict::Simultaneous => best.as_ref().map(|c| {
                let v = listing(&c.activities);
                if statuses.len() == 1 { format!("The enzyme works in buffer “{}”: {}.", c.buffer, v) }
                else if statuses.len() == 2 { format!("Both enzymes work in buffer “{}”: {}.", c.buffer, v) }
                else { format!("All enzymes work in buffer “{}”: {}.", c.buffer, v) }
            }).unwrap_or_default(),
            Verdict::Reduced => best.as_ref().map(|c| {
                let v = listing(&c.activities);
                if statuses.len() == 1 { format!("In buffer “{}” an enzyme works with reduced activity: {}.", c.buffer, v) }
                else { format!("A double digest is possible in buffer “{}” with reduced activity: {}. Limiting: {}.", c.buffer, v, c.limiting.clone().unwrap_or_else(|| "—".into())) }
            }).unwrap_or_default(),
            Verdict::Sequential => if statuses.len() == 1 { format!("In no buffer of the table does the enzyme reach {threshold}.") }
                else { format!("No common buffer: in every buffer of the table at least one enzyme is below {threshold}. A sequential digest is needed.") },
            Verdict::Undetermined => format!("Buffer unknown: in the buffers that could fit, the activity is not known for every enzyme ({}).", gaps(&ranked).join("; ")),
        }
    };
    let mut notes = vec![];
    if verdict == Verdict::Reduced { let h = gaps(&ranked); if !h.is_empty() { notes.push(format!("Buffers with gaps in the table were not assessed: {}.", h.join("; "))); } }
    if needs_cleanup {
        notes.push("Clean up the DNA or change the buffer between steps: the steps use different buffers.".into());
        notes.push("The order of steps is as requested: the activity table does not set it.".into());
    }
    for st in &steps { for item in &st.enzymes { if item.level == Level::Insufficient {
        notes.push(format!("{} reaches {} in no buffer of the table: at step {} the best of the known buffers is taken.", item.enzyme, threshold, st.number));
    } } }
    let (mut parts, mut distinct) = (vec![], vec![]);
    for s in &statuses {
        let Some(d) = s.entry.as_ref().and_then(|e| e.temperature) else { continue };
        parts.push(format!("{} — {} °C", s.name, nf(d, 1)));
        if !distinct.contains(&d) { distinct.push(d); }
    }
    let temperatures_differ = distinct.len() > 1;
    if temperatures_differ { notes.push(format!("The incubation temperatures in the table differ: {}.", parts.join(", "))); }
    for s in &statuses { if let Some(k) = &s.entry { if !k.notes.is_empty() { notes.push(format!("{} — note from the table: {}", s.name, k.notes)); } } }
    DigestBufferAdvice { source: table.source.clone(), enzymes: statuses, missing, candidates: ranked, verdict, best, sequential: steps, needs_cleanup, temperatures_differ, summary, notes }
}

pub fn convention_note() -> String { format!("Thresholds {}% and {}% are a GCLab convention, not manufacturer data; an entry “<10” and a range are judged by the lower bound.", nf(COMFORTABLE, 0), nf(ACCEPTABLE, 0)) }
