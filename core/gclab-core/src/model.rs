//! Sequence model: record, features, segments; nucleotides (complement, IUPAC, GC); editing.
//! Port of SeqModel.swift.

use serde::{Deserialize, Serialize};

/// A segment on the forward strand: [start, end) from zero, plus the strand (+1 forward, −1 reverse, 0 unspecified).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct SeqSegment {
    pub start: i64,
    pub end: i64,
    pub strand: i64,
}

impl SeqSegment {
    pub fn new(start: i64, end: i64, strand: i64) -> Self { SeqSegment { start, end, strand } }
    pub fn length(&self) -> i64 { self.end - self.start }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct SeqQualifier {
    pub key: String,
    /// None is a flag without a value (/pseudo).
    #[serde(default)]
    pub value: Option<String>,
}

impl SeqQualifier {
    pub fn new(key: &str, value: Option<&str>) -> Self { SeqQualifier { key: key.to_string(), value: value.map(|s| s.to_string()) } }
}

/// A new feature identifier: a version 4 UUID in upper-case letters.
/// The random bits are not taken from the system on every call (getentropy cost about 2 µs, and parsing a file with
/// hundreds of features spent up to half of its time on it), but from a per-thread counter mixed by splitmix64; the
/// thread itself is seeded from system randomness once. splitmix64 is a bijection, so within one thread the identifiers
/// do not repeat, while different threads and processes diverge by their own random seed.
pub fn new_id() -> String {
    use std::cell::Cell;
    thread_local! { static STATE: Cell<Option<(u64, u64, u64)>> = const { Cell::new(None) }; }
    fn mix(mut z: u64) -> u64 {
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    let bytes = STATE.with(|st| {
        let (a, b, n) = st.get().unwrap_or_else(|| {
            let seed = uuid::Uuid::new_v4().as_u128();
            (seed as u64, (seed >> 64) as u64, 0)
        });
        st.set(Some((a, b, n.wrapping_add(1))));
        let hi = mix(a.wrapping_add(n.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        let lo = mix(b ^ hi.rotate_left(17) ^ n);
        ((hi as u128) << 64 | lo as u128).to_be_bytes()
    });
    let id = uuid::Builder::from_random_bytes(bytes).into_uuid();
    let mut buf = [0u8; uuid::fmt::Hyphenated::LENGTH];
    id.hyphenated().encode_upper(&mut buf).to_string()
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SeqFeature {
    #[serde(default = "new_id")]
    pub id: String,
    #[serde(rename = "type")]
    pub kind: String,
    /// In biological order: for complement(join(a,b)) this is [b(−), a(−)].
    pub segments: Vec<SeqSegment>,
    #[serde(default)]
    pub qualifiers: Vec<SeqQualifier>,
    #[serde(default)]
    pub partial_start: bool,
    #[serde(default)]
    pub partial_end: bool,
    /// The segments are written with the `order()` operator, not `join()`: their order is known, but whether they are joined into one molecule
    /// is not (INSDC Feature Table, section 3.4.3). The operator used to be lost on reading, and `order()` was written as `join()`.
    #[serde(default)]
    pub ordered: bool,
}

impl SeqFeature {
    pub fn new(kind: &str, segments: Vec<SeqSegment>) -> Self {
        SeqFeature { id: new_id(), kind: kind.to_string(), segments, qualifiers: vec![], partial_start: false, partial_end: false, ordered: false }
    }

    pub fn partial_five_prime(&self) -> bool { if self.strand() < 0 { self.partial_end } else { self.partial_start } }

    pub fn strand(&self) -> i64 {
        let mut it = self.segments.iter().map(|s| s.strand);
        match it.next() {
            None => 0,
            Some(first) => if it.all(|s| s == first) { first } else { 0 },
        }
    }

    pub fn length(&self) -> i64 { self.segments.iter().map(|s| s.length()).sum() }

    pub fn qualifier(&self, key: &str) -> Option<&str> {
        self.qualifiers.iter().find(|q| q.key == key).and_then(|q| q.value.as_deref())
    }

    pub fn set_qualifier(&mut self, key: &str, value: Option<&str>) {
        if let Some(i) = self.qualifiers.iter().position(|q| q.key == key) {
            match value { Some(v) => self.qualifiers[i].value = Some(v.to_string()), None => { self.qualifiers.remove(i); } }
        } else if let Some(v) = value {
            self.qualifiers.push(SeqQualifier::new(key, Some(v)));
        }
    }

    /// Label as in SnapGene/Benchling: label → gene → product → locus_tag → standard_name → note → type.
    pub fn name(&self) -> String {
        for k in ["label", "gene", "product", "locus_tag", "standard_name", "note"] {
            if let Some(v) = self.qualifier(k) {
                if !v.is_empty() { return if k == "note" { v.chars().take(40).collect() } else { v.to_string() }; }
            }
        }
        self.kind.clone()
    }

    /// Span on the forward strand: (start, end). An end below the start means the feature runs across the origin of the circle.
    pub fn span(&self) -> (i64, i64) {
        if self.segments.is_empty() { return (0, 0); }
        if self.strand() < 0 {
            (self.segments.last().unwrap().start, self.segments.first().unwrap().end)
        } else {
            (self.segments.first().unwrap().start, self.segments.last().unwrap().end)
        }
    }
}

fn default_name() -> String { "New".to_string() }
fn default_molecule() -> String { "DNA".to_string() }
fn default_division() -> String { "SYN".to_string() }
fn one() -> i64 { 1 }

#[derive(Clone, Debug, PartialEq)]
pub struct SeqRecord {
    pub name: String,
    pub definition: String,
    pub accession: String,
    pub version: String,
    pub molecule: String,
    pub circular: bool,
    pub division: String,
    pub date: Option<String>,
    /// Upper-case ASCII (IUPAC).
    pub bases: Vec<u8>,
    pub features: Vec<SeqFeature>,
    pub header_extra: Vec<String>,
    pub records_in_file: i64,
}


/// The record in JSON. Across the bridge to the host, the record travels in binary form (`codec`), see below.
#[derive(Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
struct RecordJson {
    #[serde(default = "default_name")]
    name: String,
    #[serde(default)]
    definition: String,
    #[serde(default)]
    accession: String,
    #[serde(default)]
    version: String,
    #[serde(default = "default_molecule")]
    molecule: String,
    #[serde(default)]
    circular: bool,
    #[serde(default = "default_division")]
    division: String,
    #[serde(default)]
    date: Option<String>,
    /// Upper-case ASCII (IUPAC). In JSON it is a string.
    #[serde(with = "crate::json::ascii", default)]
    bases: Vec<u8>,
    #[serde(default)]
    features: Vec<SeqFeature>,
    #[serde(default)]
    header_extra: Vec<String>,
    #[serde(default = "one")]
    records_in_file: i64,
}


impl From<RecordJson> for SeqRecord {
    fn from(j: RecordJson) -> Self {
        SeqRecord { name: j.name, definition: j.definition, accession: j.accession, version: j.version, molecule: j.molecule,
            circular: j.circular, division: j.division, date: j.date, bases: j.bases, features: j.features,
            header_extra: j.header_extra, records_in_file: j.records_in_file }
    }
}

impl Serialize for SeqRecord {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeMap;
        // Bridge to Swift: in a binary answer, the record's bytes; in JSON with a block, a reference {"$r":[offset,length]}.
        if crate::bin::active() { return s.serialize_bytes(&codec::encode(self)); }
        if crate::json::blob::active() {
            let bytes = codec::encode(self);
            if let Some((off, len)) = crate::json::blob::output(&bytes) {
                let mut m = s.serialize_map(Some(1))?;
                m.serialize_entry("$r", &[off, len])?;
                return m.end();
            }
        }
        #[derive(Serialize)]
        #[serde(rename_all = "camelCase")]
        struct V<'a> {
            name: &'a str, definition: &'a str, accession: &'a str, version: &'a str, molecule: &'a str, circular: bool,
            division: &'a str, date: &'a Option<String>, #[serde(with = "crate::json::ascii")] bases: &'a [u8],
            features: &'a [SeqFeature], header_extra: &'a [String], records_in_file: i64,
        }
        V { name: &self.name, definition: &self.definition, accession: &self.accession, version: &self.version, molecule: &self.molecule,
            circular: self.circular, division: &self.division, date: &self.date, bases: &self.bases, features: &self.features,
            header_extra: &self.header_extra, records_in_file: self.records_in_file }.serialize(s)
    }
}

impl<'de> Deserialize<'de> for SeqRecord {
    /// An object with the record's fields (like `RecordJson`) or a reference to a binary block {"$r":[offset,length]}. This used to be
    /// `#[serde(untagged)]`, which first copies the whole object (all features and qualifiers) into an intermediate tree
    /// and only then parses it; on a 50 kb record with two hundred features that was most of the call.
    /// Here the fields are read directly, with the same rules: "$r" present means a reference, otherwise fields; missing ones take
    /// their defaults, unknown ones are skipped, a repeated field is an error.
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        use serde::de::{self, MapAccess, Visitor};
        enum Key { Ref, Name, Definition, Accession, Version, Molecule, Circular, Division, Date, Bases, Features, HeaderExtra, RecordsInFile, Other }
        impl<'de> Deserialize<'de> for Key {
            fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                struct K;
                impl<'de> Visitor<'de> for K {
                    type Value = Key;
                    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result { f.write_str("field name") }
                    fn visit_str<E: de::Error>(self, v: &str) -> Result<Key, E> {
                        Ok(match v {
                            "$r" => Key::Ref, "name" => Key::Name, "definition" => Key::Definition, "accession" => Key::Accession,
                            "version" => Key::Version, "molecule" => Key::Molecule, "circular" => Key::Circular, "division" => Key::Division,
                            "date" => Key::Date, "bases" => Key::Bases, "features" => Key::Features, "headerExtra" => Key::HeaderExtra,
                            "recordsInFile" => Key::RecordsInFile, _ => Key::Other,
                        })
                    }
                    fn visit_bytes<E: de::Error>(self, v: &[u8]) -> Result<Key, E> {
                        match std::str::from_utf8(v) { Ok(t) => self.visit_str(t), Err(_) => Ok(Key::Other) }
                    }
                }
                d.deserialize_identifier(K)
            }
        }
        struct Bases(Vec<u8>);
        impl<'de> Deserialize<'de> for Bases {
            fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> { crate::json::ascii::deserialize(d).map(Bases) }
        }
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = SeqRecord;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result { f.write_str("record object or {\"$r\":[off,len]}") }
            /// Fields in order (as the old untagged form accepted them through RecordJson): missing ones at the end take their defaults.
            fn visit_seq<S: de::SeqAccess<'de>>(self, seq: S) -> Result<SeqRecord, S::Error> {
                RecordJson::deserialize(de::value::SeqAccessDeserializer::new(seq)).map(SeqRecord::from)
            }
            fn visit_map<A: MapAccess<'de>>(self, mut m: A) -> Result<SeqRecord, A::Error> {
                macro_rules! once { ($slot:ident, $name:literal, $t:ty) => {{
                    if $slot.is_some() { return Err(de::Error::duplicate_field($name)); }
                    $slot = Some(m.next_value::<$t>()?);
                }} }
                let (mut reference, mut name, mut definition, mut accession, mut version, mut molecule) = (None, None, None, None, None, None);
                let (mut circular, mut division, mut date, mut bases, mut features, mut header_extra, mut records_in_file) =
                    (None, None, None, None, None, None, None);
                while let Some(k) = m.next_key::<Key>()? {
                    match k {
                        Key::Ref => {
                            // As before (untagged): a "$r" that is not a pair of numbers is just an unknown field of the record.
                            #[derive(Deserialize)]
                            #[serde(untagged)]
                            enum R { Pair([usize; 2]), Other(de::IgnoredAny) }
                            if reference.is_some() { return Err(de::Error::duplicate_field("$r")); }
                            if let R::Pair(r) = m.next_value::<R>()? { reference = Some(r); }
                        }
                        Key::Name => once!(name, "name", String),
                        Key::Definition => once!(definition, "definition", String),
                        Key::Accession => once!(accession, "accession", String),
                        Key::Version => once!(version, "version", String),
                        Key::Molecule => once!(molecule, "molecule", String),
                        Key::Circular => once!(circular, "circular", bool),
                        Key::Division => once!(division, "division", String),
                        Key::Date => once!(date, "date", Option<String>),
                        Key::Bases => once!(bases, "bases", Bases),
                        Key::Features => once!(features, "features", Vec<SeqFeature>),
                        Key::HeaderExtra => once!(header_extra, "headerExtra", Vec<String>),
                        Key::RecordsInFile => once!(records_in_file, "recordsInFile", i64),
                        Key::Other => { m.next_value::<de::IgnoredAny>()?; }
                    }
                }
                if let Some(r) = reference {
                    let b = crate::json::blob::input(r[0], r[1]).ok_or_else(|| de::Error::custom("bad record reference"))?;
                    return codec::decode(&b).ok_or_else(|| de::Error::custom("bad record bytes"));
                }
                Ok(SeqRecord {
                    name: name.unwrap_or_else(default_name), definition: definition.unwrap_or_default(),
                    accession: accession.unwrap_or_default(), version: version.unwrap_or_default(),
                    molecule: molecule.unwrap_or_else(default_molecule), circular: circular.unwrap_or_default(),
                    division: division.unwrap_or_else(default_division), date: date.unwrap_or_default(),
                    bases: bases.map(|b| b.0).unwrap_or_default(), features: features.unwrap_or_default(),
                    header_extra: header_extra.unwrap_or_default(), records_in_file: records_in_file.unwrap_or_else(one),
                })
            }
        }
        d.deserialize_any(V)
    }
}

/// Binary SeqRecord for the bridge (the same format is read and written by Swift, RustCore.swift):
/// strings are u32 length + UTF-8, numbers i64 LE, flags u8. Field order: name, definition, accession, version,
/// molecule, circular, division, date (flag + string), bases (u32 + bytes), headerExtra (u32 + strings),
/// recordsInFile, features (u32 + features: id, type, partialStart, partialEnd, segments (u32 + 3×i64),
/// qualifiers (u32 + key, value flag, value)).
pub mod codec {
    use super::*;

    struct W(Vec<u8>);
    impl W {
        fn u8(&mut self, v: u8) { self.0.push(v); }
        fn u32(&mut self, v: usize) { self.0.extend_from_slice(&(v as u32).to_le_bytes()); }
        fn i64(&mut self, v: i64) { self.0.extend_from_slice(&v.to_le_bytes()); }
        fn bytes(&mut self, b: &[u8]) { self.u32(b.len()); self.0.extend_from_slice(b); }
        fn str(&mut self, s: &str) { self.bytes(s.as_bytes()); }
    }

    pub fn encode(r: &SeqRecord) -> Vec<u8> {
        let mut w = W(Vec::with_capacity(r.bases.len() + 64 + r.features.len() * 96));
        for s in [&r.name, &r.definition, &r.accession, &r.version, &r.molecule] { w.str(s); }
        w.u8(r.circular as u8);
        w.str(&r.division);
        match &r.date { Some(d) => { w.u8(1); w.str(d); } None => w.u8(0) }
        w.bytes(&r.bases);
        w.u32(r.header_extra.len());
        for h in &r.header_extra { w.str(h); }
        w.i64(r.records_in_file);
        w.u32(r.features.len());
        for f in &r.features {
            w.str(&f.id); w.str(&f.kind); w.u8(f.partial_start as u8); w.u8(f.partial_end as u8 | (f.ordered as u8) << 1);
            w.u32(f.segments.len());
            for s in &f.segments { w.i64(s.start); w.i64(s.end); w.i64(s.strand); }
            w.u32(f.qualifiers.len());
            for q in &f.qualifiers {
                w.str(&q.key);
                match &q.value { Some(v) => { w.u8(1); w.str(v); } None => w.u8(0) }
            }
        }
        w.0
    }

    struct R<'a> { b: &'a [u8], i: usize }
    impl<'a> R<'a> {
        fn take(&mut self, n: usize) -> Option<&'a [u8]> { let e = self.i.checked_add(n)?; if e > self.b.len() { return None; } let s = &self.b[self.i..e]; self.i = e; Some(s) }
        fn u8(&mut self) -> Option<u8> { Some(self.take(1)?[0]) }
        fn u32(&mut self) -> Option<usize> { Some(u32::from_le_bytes(self.take(4)?.try_into().ok()?) as usize) }
        fn i64(&mut self) -> Option<i64> { Some(i64::from_le_bytes(self.take(8)?.try_into().ok()?)) }
        fn bytes(&mut self) -> Option<&'a [u8]> { let n = self.u32()?; self.take(n) }
        fn str(&mut self) -> Option<String> { Some(String::from_utf8_lossy(self.bytes()?).into_owned()) }
    }

    pub fn decode(b: &[u8]) -> Option<SeqRecord> {
        let mut r = R { b, i: 0 };
        let mut x = SeqRecord::default();
        x.name = r.str()?; x.definition = r.str()?; x.accession = r.str()?; x.version = r.str()?; x.molecule = r.str()?;
        x.circular = r.u8()? != 0;
        x.division = r.str()?;
        x.date = if r.u8()? != 0 { Some(r.str()?) } else { None };
        x.bases = r.bytes()?.to_vec();
        let nh = r.u32()?;
        x.header_extra = (0..nh).map(|_| r.str()).collect::<Option<_>>()?;
        x.records_in_file = r.i64()?;
        let nf = r.u32()?;
        x.features = Vec::with_capacity(nf.min(1 << 20));
        for _ in 0..nf {
            let id = r.str()?; let kind = r.str()?;
            let ps = r.u8()? != 0; let flags = r.u8()?;
            let ns = r.u32()?;
            let segments = (0..ns).map(|_| Some(SeqSegment { start: r.i64()?, end: r.i64()?, strand: r.i64()? })).collect::<Option<_>>()?;
            let nq = r.u32()?;
            let qualifiers = (0..nq).map(|_| {
                let key = r.str()?;
                let value = if r.u8()? != 0 { Some(r.str()?) } else { None };
                Some(SeqQualifier { key, value })
            }).collect::<Option<_>>()?;
            x.features.push(SeqFeature { id, kind, segments, qualifiers, partial_start: ps, partial_end: flags & 1 != 0, ordered: flags & 2 != 0 });
        }
        Some(x)
    }
}
impl Default for SeqRecord {
    fn default() -> Self {
        SeqRecord {
            name: default_name(), definition: String::new(), accession: String::new(), version: String::new(),
            molecule: default_molecule(), circular: false, division: default_division(), date: None, bases: vec![],
            features: vec![], header_extra: vec![], records_in_file: 1,
        }
    }
}

impl SeqRecord {
    pub fn length(&self) -> i64 { self.bases.len() as i64 }
    pub fn string(&self) -> String { String::from_utf8_lossy(&self.bases).into_owned() }

    /// [start, end) taking the circle into account: end may be less than start (a wrap across the origin).
    pub fn slice(&self, start: i64, end: i64) -> Vec<u8> {
        let n = self.length();
        if n == 0 { return vec![]; }
        if start <= end {
            let a = start.max(0).min(n) as usize;
            let b = end.min(n).max(a as i64) as usize;
            return self.bases[a..b].to_vec();
        }
        let a = start.clamp(0, n) as usize;
        let b = end.clamp(0, n) as usize;
        let mut v = self.bases[a..].to_vec();
        v.extend_from_slice(&self.bases[..b]);
        v
    }

    /// The sequence of a feature in its own orientation.
    pub fn sequence_of(&self, f: &SeqFeature) -> Vec<u8> {
        let mut out = Vec::with_capacity(f.length().max(0) as usize);
        for s in &f.segments {
            let part = self.slice(s.start, s.end);
            if s.strand < 0 { out.extend(dna::reverse_complement(&part)); } else { out.extend(part); }
        }
        out
    }

    /// Replaces [x, y) with `new`. Features shift; wholly deleted ones disappear, touched ones are trimmed,
    /// an insertion inside a feature lengthens it.
    /// Bounds are brought into the molecule: `x` and `y` are clamped to [0, length] and `y` is never below `x`.
    /// Out-of-range bounds (a stale selection, a selection across the ring origin) used to panic on the splice.
    pub fn replace(&mut self, x: i64, y: i64, new: &[u8]) {
        let len = self.bases.len() as i64;
        let x = x.clamp(0, len);
        let y = y.clamp(x, len);
        let n = new.len() as i64;
        let delta = n - (y - x);
        self.bases.splice(x as usize..y as usize, new.iter().copied());
        let feats = std::mem::take(&mut self.features);
        self.features = feats.into_iter().filter_map(|mut f| {
            f.segments = f.segments.into_iter().filter_map(|mut s| {
                let (a, b) = (s.start, s.end);
                if x == y {
                    if b <= x { return Some(s); }
                    if a >= x { s.start += n; s.end += n; return Some(s); }
                    s.end += n; return Some(s);
                }
                if b <= x { return Some(s); }
                if a >= y { s.start += delta; s.end += delta; return Some(s); }
                if a >= x && b <= y { return None; }
                if a < x && b > y { s.end += delta; return Some(s); }
                if a < x { s.end = x; return Some(s); }
                s.start = x + n; s.end = b + delta;
                if s.length() > 0 { Some(s) } else { None }
            }).collect();
            if f.segments.is_empty() { None } else { Some(f) }
        }).collect();
    }

    /// A new feature from the selection.
    pub fn add_feature(&mut self, kind: &str, name: &str, start: i64, end: i64, strand: i64) -> SeqFeature {
        let mut segs = if end >= start { vec![SeqSegment::new(start, end, strand)] }
            else { vec![SeqSegment::new(start, self.length(), strand), SeqSegment::new(0, end, strand)] };
        if strand < 0 { segs.reverse(); }
        let mut f = SeqFeature::new(kind, segs);
        f.qualifiers = vec![SeqQualifier::new("label", Some(name))];
        self.features.push(f.clone());
        f
    }

    /// A new coordinate origin for a circular sequence.
    pub fn set_origin(&mut self, pos: i64) {
        let length = self.length();
        if !self.circular || pos <= 0 || pos >= length { return; }
        self.bases.rotate_left(pos as usize);
        for f in &mut self.features {
            let segs = std::mem::take(&mut f.segments);
            for s in segs {
                let a = (s.start - pos + length).rem_euclid(length);
                // A site between two bases (`5^6`, stored as an empty segment) stays a site. It used to fall into the
                // wrap branch below and become the whole molecule. The site just before the new first base is the one
                // between the last and the first base, which the GenBank reader stores as [n, n) (`n^1`).
                if s.start == s.end {
                    let at = if a == 0 { length } else { a };
                    f.segments.push(SeqSegment::new(at, at, s.strand));
                    continue;
                }
                let b = (s.end - pos + length).rem_euclid(length);
                if b == 0 { f.segments.push(SeqSegment::new(a, length, s.strand)); continue; }
                if a < b { f.segments.push(SeqSegment::new(a, b, s.strand)); continue; }
                let mut parts = vec![SeqSegment::new(a, length, s.strand), SeqSegment::new(0, b, s.strand)];
                if s.strand < 0 { parts.reverse(); }
                f.segments.extend(parts);
            }
        }
    }

    /// A reverse-complement copy of the whole molecule (the feature coordinates are mirrored).
    pub fn reverse_complemented(&self) -> SeqRecord {
        let mut r = self.clone();
        r.bases = dna::reverse_complement(&self.bases);
        let n = self.length();
        for f in &mut r.features {
            f.segments = f.segments.iter().rev().map(|s| SeqSegment::new(n - s.end, n - s.start, -s.strand)).collect();
            std::mem::swap(&mut f.partial_start, &mut f.partial_end);
        }
        r
    }
}

pub mod dna {
    use std::sync::OnceLock;

    fn comp_table() -> &'static [u8; 256] {
        static T: OnceLock<[u8; 256]> = OnceLock::new();
        T.get_or_init(|| {
            let mut t = [0u8; 256];
            for (i, v) in t.iter_mut().enumerate() { *v = i as u8; }
            let pairs = [(b'A', b'T'), (b'C', b'G'), (b'R', b'Y'), (b'K', b'M'), (b'B', b'V'), (b'D', b'H'), (b'S', b'S'), (b'W', b'W'), (b'N', b'N')];
            for (a, b) in pairs {
                for (x, y) in [(a, b), (b, a)] {
                    t[x as usize] = y;
                    t[x.to_ascii_lowercase() as usize] = y.to_ascii_lowercase();
                }
            }
            t[b'U' as usize] = b'A';
            t[b'u' as usize] = b'a';
            t
        })
    }

    #[inline] pub fn complement(b: u8) -> u8 { comp_table()[b as usize] }

    pub fn reverse_complement(s: &[u8]) -> Vec<u8> {
        let t = comp_table();
        s.iter().rev().map(|&b| t[b as usize]).collect()
    }

    pub fn reverse_complement_str(s: &str) -> String { String::from_utf8_lossy(&reverse_complement(s.as_bytes())).into_owned() }

    /// The set of bases for an IUPAC symbol (A=1, C=2, G=4, T=8).
    pub fn iupac_mask() -> &'static [u8; 256] {
        static T: OnceLock<[u8; 256]> = OnceLock::new();
        T.get_or_init(|| {
            let mut t = [0u8; 256];
            let map: [(u8, u8); 16] = [(b'A', 1), (b'C', 2), (b'G', 4), (b'T', 8), (b'U', 8), (b'R', 5), (b'Y', 10), (b'S', 6), (b'W', 9),
                (b'K', 12), (b'M', 3), (b'B', 14), (b'D', 13), (b'H', 11), (b'V', 7), (b'N', 15)];
            for (c, m) in map { t[c as usize] = m; t[c.to_ascii_lowercase() as usize] = m; }
            t
        })
    }

    /// Normalisation of the input: upper case, U → T, IUPAC symbols only.
    pub fn clean(s: &str) -> Vec<u8> {
        let m = iupac_mask();
        // The whole string is upper-cased, then its UTF-8 bytes are taken; non-ASCII bytes are discarded (their mask is 0).
        crate::text::upper(s).bytes().filter_map(|b| {
            if b == b'U' { return Some(b'T'); }
            if m[b as usize] != 0 { Some(b) } else { None }
        }).collect()
    }

    pub fn gc_percent(s: &[u8]) -> f64 {
        // G, C, S against A, T, W. Comparisons in blocks: the compiler unrolls them into SIMD.
        // `b & !0x20` upper-cases a letter (and leaves any other byte unmatched): lower-case bases, which
        // GenBank writes in ORIGIN, counted as neither GC nor AT and the answer came out as zero.
        let (mut gc, mut at) = (0u64, 0u64);
        for chunk in s.chunks(255 * 32) {
            let (mut g, mut a) = ([0u8; 32], [0u8; 32]);
            let mut it = chunk.chunks_exact(32);
            for block in &mut it {
                for k in 0..32 {
                    let b = block[k] & !0x20;
                    g[k] += ((b == b'G') | (b == b'C') | (b == b'S')) as u8;
                    a[k] += ((b == b'A') | (b == b'T') | (b == b'W')) as u8;
                }
            }
            gc += g.iter().map(|&x| x as u64).sum::<u64>();
            at += a.iter().map(|&x| x as u64).sum::<u64>();
            for &b in it.remainder() {
                let b = b & !0x20;
                if b == b'G' || b == b'C' || b == b'S' { gc += 1; } else if b == b'A' || b == b'T' || b == b'W' { at += 1; }
            }
        }
        if gc + at == 0 { 0.0 } else { gc as f64 / (gc + at) as f64 * 100.0 }
    }

    /// The molecular mass of a single-stranded oligonucleotide (without the 5′ phosphate), g/mol — as in OligoAnalyzer.
    pub fn oligo_mw(s: &[u8]) -> f64 {
        let (mut a, mut c, mut g, mut t) = (0.0, 0.0, 0.0, 0.0);
        // Case-insensitive, like `gc_percent`: lower-case bases gave a mass of −61.96 g/mol.
        for &b in s { match b & !0x20 { b'A' => a += 1.0, b'C' => c += 1.0, b'G' => g += 1.0, b'T' => t += 1.0, _ => {} } }
        a * 313.21 + c * 289.18 + g * 329.21 + t * 304.2 - 61.96
    }
}

#[cfg(test)]
mod record_json_tests {
    use super::*;

    #[test]
    fn record_reads_fields_defaults_and_rejects_duplicates() {
        let r: SeqRecord = serde_json::from_str(r#"{"bases":"ACGT","circular":true,"extra":{"x":[1,2]},"features":[]}"#).unwrap();
        assert_eq!((r.name.as_str(), r.molecule.as_str(), r.division.as_str(), r.records_in_file), ("New", "DNA", "SYN", 1));
        assert_eq!((r.bases.as_slice(), r.circular, r.date.clone()), (&b"ACGT"[..], true, None));
        let full = SeqRecord { name: "p".into(), definition: "d".into(), accession: "A1".into(), version: "A1.2".into(), molecule: "ds-DNA".into(),
            circular: false, division: "BCT".into(), date: Some("01-JAN-2026".into()), bases: b"ACGTN".to_vec(),
            features: vec![], header_extra: vec!["KEYWORDS    .".into()], records_in_file: 3 };
        let text = crate::json::to_string(&full).unwrap();
        assert_eq!(serde_json::from_str::<SeqRecord>(&text).unwrap(), full);
        assert!(serde_json::from_str::<SeqRecord>(r#"{"name":"a","name":"b"}"#).is_err());
        assert!(serde_json::from_str::<SeqRecord>(r#"{"$r":[0,4]}"#).is_err(), "a reference without a binary block");
        let list: SeqRecord = serde_json::from_str(r#"["p","d"]"#).unwrap();
        assert_eq!((list.name.as_str(), list.definition.as_str(), list.division.as_str()), ("p", "d", "SYN"), "fields in order, as before");
        let odd: SeqRecord = serde_json::from_str(r#"{"$r":"x","bases":"AC"}"#).unwrap();
        assert_eq!(odd.bases, b"AC", "“$r” that is not a pair of numbers is an extra field, as with the former untagged");
    }

    #[test]
    fn ids_are_distinct_uppercase_v4() {
        let ids: Vec<String> = (0..5000).map(|_| new_id()).collect();
        let set: std::collections::HashSet<&String> = ids.iter().collect();
        assert_eq!(set.len(), ids.len());
        for id in &ids[..50] {
            let u = uuid::Uuid::parse_str(id).unwrap();
            assert_eq!(u.get_version_num(), 4);
            assert_eq!(*id, id.to_uppercase());
            assert_eq!(id.len(), 36);
        }
        let other = std::thread::spawn(new_id).join().unwrap();
        assert!(!set.contains(&other));
    }
}
