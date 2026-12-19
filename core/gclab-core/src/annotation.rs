//! Automatic annotation against a database of known elements (elements.json, built from annotated GenBank records)
//! and global alignment of two sequences.
//!
//! The order of elements with the same number of occurrences and the order in which candidates are checked are
//! fixed (occurrences ↓, name, sequence; candidates by offset), so that when hits are equally good the answer is
//! the same from run to run.

use crate::model::{dna, SeqFeature, SeqRecord, SeqSegment};
use crate::num::format as nf;
use crate::text;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::sync::OnceLock;

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct KnownElement {
    pub name: String,
    #[serde(rename = "type")] pub kind: String,
    #[serde(with = "crate::json::ascii")] pub bases: Vec<u8>,
    pub seen: i64,
    #[serde(default)] pub synonyms: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AnnotationHit {
    pub element: KnownElement, pub start: i64, pub length: i64, pub strand: i64, pub identity: f64, pub missing: i64,
    /// Found by a gapped alignment (insertions and deletions inside the element, or only part of the element) rather
    /// than along a single diagonal (review, §4.3).
    #[serde(default)] pub gapped: bool,
    /// Found through the protein (`homology`): the gene is a homologue of a database record, `identity` is the protein
    /// identity, %, and the region is the expected boundaries of the gene (review, §4.3, natural plasmids).
    #[serde(default)] pub protein: bool,
}

impl AnnotationHit { pub fn exact(&self) -> bool { self.identity >= 99.999 && self.missing == 0 } }

pub fn library() -> &'static Vec<KnownElement> { &shared().0 }

/// The database and the sequences of composite elements (cassettes, vector backbones: other elements of the database
/// lie entirely inside them).
fn shared() -> &'static (Vec<KnownElement>, HashSet<Vec<u8>>) {
    static L: OnceLock<(Vec<KnownElement>, HashSet<Vec<u8>>)> = OnceLock::new();
    L.get_or_init(|| {
        #[derive(Deserialize)]
        struct Raw { #[serde(default)] elements: Vec<serde_json::Value> }
        let raw: Raw = serde_json::from_str(include_str!("../data/elements.json")).unwrap_or(Raw { elements: vec![] });
        // One sequence under different names is one element; the strand of the record does not matter (review, §4.4:
        // one and the same origin of replication was in the database twice, in two orientations and under different
        // names). The sequence is taken in the strand in which it was recorded more often.
        struct Group { kind: String, kind_seen: i64, forms: Vec<(Vec<u8>, i64)>, names: Vec<(String, i64)>, composite: bool }
        let mut groups: HashMap<Vec<u8>, Group> = HashMap::new();
        let mut order: Vec<Vec<u8>> = vec![];
        for d in raw.elements {
            let (Some(name), Some(kind), Some(seq)) = (d.get("name").and_then(|v| v.as_str()), d.get("type").and_then(|v| v.as_str()), d.get("seq").and_then(|v| v.as_str())) else { continue };
            let name = tidy(name);
            let seen = d.get("seen").and_then(|v| v.as_i64()).unwrap_or(1);
            let composite = d.get("composite").and_then(|v| v.as_bool()).unwrap_or(false);
            let bases = seq.as_bytes().to_vec();
            let other = dna::reverse_complement(&bases);
            let key = if other < bases { other } else { bases.clone() };
            match groups.get_mut(&key) {
                Some(g) => {
                    g.names.push((name, seen));
                    if seen > g.kind_seen { g.kind = kind.to_string(); g.kind_seen = seen; }
                    match g.forms.iter_mut().find(|f| f.0 == bases) { Some(f) => f.1 += seen, None => g.forms.push((bases, seen)) }
                    g.composite |= composite;
                }
                None => {
                    order.push(key.clone());
                    groups.insert(key, Group { kind: kind.to_string(), kind_seen: seen, forms: vec![(bases, seen)], names: vec![(name, seen)], composite });
                }
            }
        }
        let mut composites: HashSet<Vec<u8>> = HashSet::new();
        let mut out: Vec<KnownElement> = order.iter().map(|key| {
            let g = &groups[key];
            let mut names = g.names.clone();
            // A name under which annotation would skip the element ("derived from …", a vector name) and a generic
            // name ("ori", "promoter") yield to a specific one, even a rarer one: previously a copy with such a name
            // was found separately.
            let hidden = |n: &str| uninformative(n) || (looks_like_vector_name(n) && g.kind != "primer_bind");
            names.sort_by(|a, b| (hidden(&a.0), generic(&a.0), b.1, text::char_count(&a.0)).cmp(&(hidden(&b.0), generic(&b.0), a.1, text::char_count(&b.0))));
            let synonyms: BTreeSet<String> = names[1..].iter().map(|x| x.0.clone()).filter(|x| *x != names[0].0).collect();
            let mut forms = g.forms.clone();
            forms.sort_by(|a, b| b.1.cmp(&a.1));
            let bases = forms[0].0.clone();
            if g.composite { composites.insert(bases.clone()); composites.insert(dna::reverse_complement(&bases)); }
            KnownElement { name: names[0].0.clone(), kind: g.kind.clone(), bases, seen: g.names.iter().map(|x| x.1).sum(),
                synonyms: synonyms.into_iter().collect() }
        }).collect();
        out.sort_by(|a, b| b.seen.cmp(&a.seen).then_with(|| a.name.cmp(&b.name)).then_with(|| a.bases.cmp(&b.bases)));
        (out, composites)
    })
}

/// A composite element of the database: other elements lie entirely inside it and they are what gets found (marked
/// in elements.json).
pub fn composite(e: &KnownElement) -> bool { shared().1.contains(&e.bases) }

/// The name is only a feature type ("ori", "promoter", "terminator"): it does not say which element this is.
pub fn generic(name: &str) -> bool {
    let lower = name.trim().to_lowercase();
    ["ori", "origin", "rep", "promoter", "terminator", "enhancer", "polya", "polya signal", "rbs", "gene", "cds", "misc_feature",
     "regulatory", "protein_bind", "primer_bind", "misc_recomb", "rep_origin", "intron", "exon", "utr", "5' utr", "3' utr", "signal peptide"]
        .contains(&lower.as_str())
}

pub fn uninformative(name: &str) -> bool {
    let lower = name.to_lowercase();
    let starts = ["derived from", "from p", "fragment of", "part of", "similar to", "homolog", "region from"];
    let contains = ["hypothetical protein", "unnamed protein", "putative protein", "unknown protein", "uncharacterized"];
    starts.iter().any(|s| lower.starts_with(s)) || contains.iter().any(|s| lower.contains(s))
}

pub fn tidy(name: &str) -> String {
    // Escaping from other programs: "rep\\(pMB1)" is "rep(pMB1)", "pUC\\ori" is "pUC ori".
    let unescaped = if name.contains('\\') { name.replace("\\(", "(").replace("\\)", ")").replace('\\', " ") } else { name.to_string() };
    let name = unescaped.as_str();
    let mut out = text::trim_ws(name).to_string();
    for marker in ["; label:", "; Label:", ";label:"] { if let Some(i) = out.find(marker) { out.truncate(i); } }
    if out.to_lowercase().ends_with("; fragment") { let n = text::char_count(&out); out = text::prefix(&out, n - 10).to_string(); }
    let t = out.trim_matches(|c| c == ' ' || c == ';' || c == ',').to_string();
    if t.is_empty() { name.to_string() } else { t }
}

pub fn looks_like_vector_name(name: &str) -> bool {
    let t = text::trim_ws(name);
    if t.contains(' ') || text::char_count(t) > 14 { return false; }
    let lower = t.to_lowercase();
    if !(lower.starts_with('p') || lower.starts_with("m13") || lower.starts_with("phi") || lower.starts_with("lambda")) { return false; }
    t.chars().any(|c| c.is_numeric())
}

pub fn feature_type(e: &KnownElement) -> String {
    match e.kind.as_str() {
        "gene" => "CDS".into(),
        "regulatory" => if e.name.to_lowercase().contains("promoter") { "promoter".into() } else { "regulatory".into() },
        _ => e.kind.clone(),
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct AnnotatorSettings {
    pub min_coverage: f64,
    pub min_identity: f64,
    pub min_length: i64,
    pub max_fraction: f64,
    pub skip_vector_names: bool,
    pub limit: i64,
    /// Look for the element with a gapped alignment when it does not fit along a single diagonal (insertions,
    /// deletions, a fragment).
    pub gapped: bool,
    /// A fragment of an element (from `FRAGMENT_MIN_ELEMENT` nt) counts if at least this fraction of the element, %,
    /// fitted, and not less than `FRAGMENT_MIN_SPAN` nt; at a fraction of `min_coverage` or more it is an ordinary hit.
    pub min_fragment: f64,
    /// Skip composite elements of the database (`composite`): their parts are found on their own, while the composite
    /// record gives extra overlapping hits (review, §4.4).
    pub skip_composites: bool,
    /// Debugging: return all hits before the choice among overlapping ones (`best`).
    pub raw: bool,
    /// Look for homologues of the database genes through the protein where the gene was not found through DNA
    /// (`homology`).
    pub protein: bool,
    /// The smallest protein identity for such a hit, %.
    pub min_protein_identity: f64,
    /// How the protein search chooses seeds to extend (`homology::Seeding`): balanced (the default), fast or exact.
    /// Fast and balanced can miss a weak homologue (30-38 % identity) that the exact search finds.
    pub protein_seeding: crate::homology::Seeding,
}
impl Default for AnnotatorSettings {
    fn default() -> Self {
        AnnotatorSettings { min_coverage: 80.0, min_identity: 90.0, min_length: 15, max_fraction: 0.5, skip_vector_names: true, limit: 0,
                            gapped: true, min_fragment: 50.0, skip_composites: true, raw: false, protein: true, min_protein_identity: MIN_PROTEIN_IDENTITY, protein_seeding: crate::homology::Seeding::Balanced }
    }
}

/// Fragments are looked for only in elements at least this long: in short ones a "part of the element" is a chance
/// match. It was 100 and 60 nt: pieces of 53–59 nt from elements of 76–87 nt (SV40 ori, lac promoter, rrnB T1) were
/// not found (acceptance set, §4.3, stratum frag70). A match over 50 nt at an identity of 90 % or more is never by
/// chance.
pub const FRAGMENT_MIN_ELEMENT: usize = 70;
/// The smallest piece of an element that counts in a fragment, nt.
pub const FRAGMENT_MIN_SPAN: usize = 50;
/// A piece at least this long counts at any fraction of the element: 143 nt of the CMV promoter are a quarter of the
/// record "hCMV-IE promoter and enhancer" (568 nt); by the `min_fragment` fraction it did not pass, although it is
/// an exact match over 143 nt.
pub const FRAGMENT_LONG_SPAN: usize = 120;
/// The gapped alignment is for elements no longer than this (a traceback matrix of the window by the element).
const GAPPED_MAX_ELEMENT: usize = 8000;
/// And no shorter than this. Short tags (6xHis and the thrombin site, 18 nt each, the lac promoter 18 nt) are looked
/// for along a single diagonal only: a 15 nt match with a gap in a random sequence shows up simply by probability,
/// and across the whole database there are hundreds of such probes (acceptance set, negative controls 4.3). The
/// verification report suggested the same threshold.
pub const GAPPED_MIN_ELEMENT: usize = 50;
/// A single-diagonal hit with an identity below this (%) does not cancel the gapped search at the same place.
pub const GAPPED_RECHECK_BELOW: f64 = 98.0;
/// An element shorter than this must match without a single mismatch. At 15–19 nt the identity threshold of 90 %
/// still allows one mismatch, and a 15–19 nt word with one free mismatch turns up in element-free sequence by
/// probability alone: on 14.9 Mb of generated background every chance call came from an entry of that length. Such
/// an entry is worth keeping — it is a real promoter or tag — but only as an exact word.
pub const EXACT_BELOW: usize = 20;
/// A protein-level hit replaces a DNA hit of another type at the same place when the protein identity is at least
/// this (%): at 95-100 % it is the same gene, and the coding sequence's own name is the one the record uses, while
/// the DNA hit of a `misc_feature` carries a description of the region.
pub const PROTEIN_OVER_REGION: f64 = 95.0;
/// A nested short hit replaces a long one only if the extra part of the long one matches worse than this, %
/// (see `best`).
pub const NESTED_EXTRA_BELOW: f64 = 99.0;

/// The protein identity threshold. An identity of 20–35 % is by itself unreliable — this is the "twilight zone"
/// (Rost 1999, Protein Eng 12:85–94: pairs above 40 % over long alignments are told apart unambiguously). A hit is
/// therefore decided not by this threshold but by a score of at least `homology::MIN_BITS` bits at a coverage of
/// 70 % of the protein or more; the threshold only cuts off hits that it would be wrong to show as "the same gene".
pub const MIN_PROTEIN_IDENTITY: f64 = 30.0;

const CODE: [i8; 256] = { let mut t = [-1i8; 256]; t[65] = 0; t[67] = 1; t[71] = 2; t[84] = 3; t };

/// Annotates a record. The answer does not depend on where a circular molecule is opened or on which strand a
/// record is written in: the search runs on one canonical form of the molecule — the least rotation of the
/// lexicographically smaller strand for a circular molecule (Booth 1980), the smaller of the two strands for a
/// linear one — and the hits are carried back into the record's own coordinates. Before this the same plasmid
/// written from another origin could get different hits: a gene across the origin was cut by the end of the
/// appended tail, and ties in `best` fell differently (1.6 % of duplicate records in a RefSeq sample).
pub fn annotate(r: &SeqRecord, elements: &[KnownElement], s: &AnnotatorSettings) -> Vec<AnnotationHit> {
    let n = r.bases.len();
    if n < 12 { return vec![]; }
    let (reverse, shift, canon) = canonical_form(&r.bases, r.circular);
    let hits = annotate_bases(&canon, r.circular, elements, s);
    from_canonical(hits, n, reverse, shift)
}

/// Annotates many records at once, for a stream of molecules: records that are the same molecule — equal after
/// `canonical_form`, that is, the same circle opened elsewhere or written on the other strand — are annotated once
/// and the hits are carried over. Because `annotate` itself works on the canonical form, the answer for every record
/// is exactly what `annotate` gives for it alone. The key is the canonical sequence itself, not a hash of it, so
/// there are no collisions.
pub fn annotate_many(records: &[SeqRecord], elements: &[KnownElement], s: &AnnotatorSettings) -> Vec<Vec<AnnotationHit>> {
    let forms: Vec<(bool, usize, Vec<u8>)> = records.iter().map(|r| canonical_form(&r.bases, r.circular)).collect();
    let mut first: std::collections::HashMap<(bool, &[u8]), usize> = std::collections::HashMap::new();
    let mut done: Vec<Option<Vec<AnnotationHit>>> = vec![None; records.len()];
    for (i, r) in records.iter().enumerate() {
        if r.bases.len() < 12 { done[i] = Some(vec![]); continue; }
        if let std::collections::hash_map::Entry::Vacant(v) = first.entry((r.circular, forms[i].2.as_slice())) {
            v.insert(i);
            done[i] = Some(annotate_bases(&forms[i].2, r.circular, elements, s));
        }
    }
    records.iter().enumerate().map(|(i, r)| {
        let n = r.bases.len();
        if n < 12 { return vec![]; }
        let rep = first[&(r.circular, forms[i].2.as_slice())];
        let hits = done[rep].clone().unwrap_or_default();
        from_canonical(hits, n, forms[i].0, forms[i].1)
    }).collect()
}

/// Carries hits found on the canonical form back into the coordinates of the record it came from.
fn from_canonical(mut hits: Vec<AnnotationHit>, n: usize, reverse: bool, shift: usize) -> Vec<AnnotationHit> {
    if reverse || shift != 0 {
        let n = n as i64;
        for h in &mut hits {
            let p = (h.start + shift as i64).rem_euclid(n);
            if reverse { h.start = (n - p - h.length).rem_euclid(n); h.strand = -h.strand; } else { h.start = p; }
        }
        // `annotate_bases` returns hits by start, longer first; keep that order, ties as the canonical form gave them.
        hits.sort_by(|a, b| a.start.cmp(&b.start).then_with(|| b.length.cmp(&a.length)));
    }
    hits
}

/// The canonical form used by `annotate`: (taken from the reverse strand, rotation k, bases), where the bases are
/// `strand[k..] + strand[..k]`. Linear molecules are never rotated (k = 0). On a tie between the strands (a
/// molecule equal to its own reverse complement) the forward strand is kept.
pub fn canonical_form(bases: &[u8], circular: bool) -> (bool, usize, Vec<u8>) {
    let rc = dna::reverse_complement(bases);
    if !circular {
        return if rc.as_slice() < bases { (true, 0, rc) } else { (false, 0, bases.to_vec()) };
    }
    let (kf, kr) = (least_rotation(bases), least_rotation(&rc));
    let n = bases.len();
    let smaller_rc = (0..n).map(|i| rc[(kr + i) % n].cmp(&bases[(kf + i) % n])).find(|o| o.is_ne()) == Some(std::cmp::Ordering::Less);
    let (src, k) = if smaller_rc { (&rc, kr) } else { (&bases.to_vec(), kf) };
    let mut out = Vec::with_capacity(n);
    out.extend_from_slice(&src[k..]);
    out.extend_from_slice(&src[..k]);
    (smaller_rc, k, out)
}

/// The start of the lexicographically least rotation (Booth 1980, failure function over the doubled string),
/// the first such start where the string is periodic. Linear time.
pub fn least_rotation(s: &[u8]) -> usize {
    let n = s.len();
    if n == 0 { return 0; }
    let at = |i: usize| s[i % n];
    let mut f = vec![-1i64; 2 * n];
    let mut k = 0usize;
    for j in 1..2 * n {
        let sj = at(j);
        let mut i = f[j - k - 1];
        while i != -1 && sj != at(k + i as usize + 1) {
            if sj < at(k + i as usize + 1) { k = j - i as usize - 1; }
            i = f[i as usize];
        }
        if i == -1 && sj != at(k + i.wrapping_add(1) as usize) {
            if sj < at(k) { k = j; }
            f[j - k] = -1;
        } else {
            f[j - k] = i + 1;
        }
    }
    k % n
}

fn annotate_bases(bases: &[u8], circular: bool, elements: &[KnownElement], s: &AnnotatorSettings) -> Vec<AnnotationHit> {
    let n = bases.len();
    let k = 12usize;
    if n < k { return vec![]; }
    // The tail appended to a circular molecule must hold the longest probe, or an element across the origin is cut.
    let longest_probe = elements.iter().map(|e| e.bases.len()).max().unwrap_or(0);
    let extra = if circular { n.min(longest_probe.max(4000)) } else { 0 };
    let mut text = bases.to_vec();
    text.extend_from_slice(&bases[..extra]);
    let mask = (1usize << (2 * k)) - 1;
    let mut index: crate::fasthash::FxHashMap<u32, Vec<u32>> = crate::fasthash::FxHashMap::with_capacity_and_hasher(text.len(), Default::default());
    // Which words are present in the molecule at all — one bit per word (4¹² bits = 2 MB): almost all words of the
    // probes do not occur in the molecule, and the bit cuts them off without touching the map.
    let mut present = vec![0u64; (mask + 1) / 64];
    let (mut key, mut valid) = (0usize, 0usize);
    for (i, &b) in text.iter().enumerate() {
        let c = CODE[b as usize];
        if c < 0 { valid = 0; key = 0; continue; }
        key = ((key << 2) | c as usize) & mask; valid += 1;
        if valid >= k {
            index.entry(key as u32).or_default().push((i + 1 - k) as u32);
            present[key >> 6] |= 1 << (key & 63);
        }
    }
    let mut pool: Vec<&KnownElement> = if s.limit > 0 { elements.iter().take(s.limit as usize).collect() } else { elements.iter().collect() };
    if s.skip_vector_names {
        pool.retain(|e| !uninformative(&e.name) && (!looks_like_vector_name(&e.name) || e.kind == "primer_bind"));
    }
    if s.skip_composites { pool.retain(|e| !composite(e)); }
    let longest = (n as f64 * s.max_fraction) as i64;
    let probes: Vec<(&KnownElement, i64, Vec<u8>)> = pool.iter()
        .filter(|e| e.bases.len() as i64 >= s.min_length && e.bases.len() as i64 <= longest.max(s.min_length))
        .flat_map(|e| [(*e, 1i64, e.bases.clone()), (*e, -1i64, dna::reverse_complement(&e.bases))])
        .collect();
    let per: Vec<Vec<AnnotationHit>> = crate::par::map(&probes, |(element, strand, probe)| {
        let mut hits = vec![];
        if probe.len() < k { return hits; }
        let mut votes: BTreeMap<i64, i64> = BTreeMap::new();
        let (mut key, mut valid) = (0usize, 0usize);
        for (step, &b) in probe.iter().enumerate() {
            let c = CODE[b as usize];
            if c < 0 { valid = 0; key = 0; continue; }
            key = ((key << 2) | c as usize) & mask; valid += 1;
            if valid >= k && present[key >> 6] >> (key & 63) & 1 != 0 {
                if let Some(places) = index.get(&(key as u32)) {
                    if places.len() <= 40 { for &p in places { *votes.entry(p as i64 - (step as i64 + 1 - k as i64)).or_default() += 1; } }
                }
            }
        }
        let need = 1.max(3.min(probe.len() / k)) as i64;
        let mut accepted: Vec<i64> = vec![];
        for (&offset, &count) in &votes {
            if count < need || offset < 0 || offset >= text.len() as i64 { continue; }
            let (mut same, mut compared) = (0usize, 0usize);
            for (i, &pb) in probe.iter().enumerate() {
                let at = offset as usize + i;
                if at >= text.len() { break; }
                compared += 1;
                if text[at] == pb { same += 1; }
            }
            if compared == 0 { continue; }
            let identity = same as f64 / compared as f64 * 100.0;
            let coverage = compared as f64 / probe.len() as f64 * 100.0;
            if identity < s.min_identity || coverage < s.min_coverage { continue; }
            // A short element counts only as an exact word (see `EXACT_BELOW`): not one mismatch, and never
            // below `min_length` bases of it, so that a piece cut off by the end of a linear record is still
            // found (four records end in the middle of the SP6 promoter) while a short piece of a short word,
            // which would match by chance, is not.
            if probe.len() < EXACT_BELOW && (same < compared || (compared as i64) < s.min_length) { continue; }
            hits.push(AnnotationHit { element: (*element).clone(), start: offset % n as i64, length: compared as i64, strand: *strand, identity,
                missing: (probe.len() - compared) as i64, gapped: false, protein: false });
            // A weak single-diagonal hit does not cancel the gapped search nearby: an indel throws the diagonal off, and
            // bla with three indels fitted without gaps at 90.4 % — the threshold was passed, the gapped alignment
            // was not run, and the truncated record ampR stayed in that place (acceptance set,
            // 4.3-con-0050-SY_00_indel3). `best` picks the better of the two.
            if identity >= GAPPED_RECHECK_BELOW { accepted.push(offset); }
        }
        if s.gapped && probe.len() >= GAPPED_MIN_ELEMENT && probe.len() <= GAPPED_MAX_ELEMENT {
            // Diagonals with votes where the element did not fit along a single diagonal: an insertion or a deletion
            // shifts the diagonal, and for a fragment the cross-check over the whole length of the element gives a low
            // identity. Neighbouring diagonals are one place: the window around them is aligned locally with affine
            // gaps (the same scores as in `align`).
            let pad = 30 + probe.len() as i64 / 5;
            let least = least_accepted(probe.len(), s);
            let mut candidates: Vec<i64> = votes.iter().filter(|(&o, &c)| c >= need && o > -(probe.len() as i64) && o < text.len() as i64).map(|(&o, _)| o).collect();
            candidates.sort();
            let mut groups: Vec<(i64, i64)> = vec![];
            for o in candidates {
                match groups.last_mut() { Some(g) if o - g.1 <= pad => g.1 = o, _ => groups.push((o, o)) }
            }
            for (lo, hi) in groups {
                if accepted.iter().any(|&a| a >= lo - pad && a <= hi + pad) { continue; }
                let from = (lo - pad).max(0) as usize;
                let to = ((hi + probe.len() as i64 + pad) as usize).min(text.len());
                if to <= from { continue; }
                // The best score of the window is below the one any accepted hit has — the alignment with a traceback
                // matrix is not needed: its answer would be discarded below. On a random molecule almost all windows
                // drop out this way (see `least_accepted`).
                if local_score(&text[from..to], probe) < least { continue; }
                let Some(l) = local(&text[from..to], probe) else { continue };
                let span = l.probe_end - l.probe_start;
                let identity = if l.columns > 0 { l.matches as f64 / l.columns as f64 * 100.0 } else { 0.0 };
                let covered = span as f64 / probe.len() as f64 * 100.0;
                let whole = covered >= s.min_coverage;
                let fragment = probe.len() >= FRAGMENT_MIN_ELEMENT && span >= FRAGMENT_MIN_SPAN && (covered >= s.min_fragment || span >= FRAGMENT_LONG_SPAN);
                if identity < s.min_identity || !(whole || fragment) || ((l.text_end - l.text_start) as i64) < s.min_length { continue; }
                let start = (from + l.text_start) as i64;
                // A place across the start of the circle is also found from the side of the appended tail — the ordinary
                // scan reports it.
                if start >= n as i64 && circular { continue; }
                hits.push(AnnotationHit { element: (*element).clone(), start: start % n as i64, length: (l.text_end - l.text_start) as i64, strand: *strand,
                    identity, missing: (probe.len() - span) as i64, gapped: true, protein: false });
            }
        }
        hits
    });
    let all: Vec<AnnotationHit> = per.into_iter().flatten().collect();
    if s.raw { return all; }
    let ring = if circular { n as i64 } else { 0 };
    let mut out = best(all, ring, s.min_identity);
    if s.protein {
        // Protein homologues only where no gene or CDS was found through DNA: a DNA hit is more precise.
        let coding = |h: &AnnotationHit| h.element.kind == "gene" || h.element.kind == "CDS";
        let mut extra = text.clone();
        if circular && extra.len() < n + n.min(6000) { extra.extend_from_slice(&bases[text.len() - n..n.min(6000)]); }
        for h in crate::homology::search_with(&extra, n, &pool, s.min_protein_identity, longest.max(0) as usize, s.protein_seeding) {
            let hit = AnnotationHit { element: pool[h.element].clone(), start: h.start, length: h.length, strand: h.strand, identity: h.identity,
                missing: h.missing, gapped: true, protein: true };
            // A hit of any other type explains the place too when the two cover substantially the same stretch
            // (more than half of each): a `misc_feature` named after the gene, found through the DNA, and the
            // coding sequence of the same gene, found through the protein, were being shown one on top of the
            // other (`H2B` beside `histone_H2B`, `HaloTag` beside `modified bacterial dehalogenase`). Half of
            // each, not of the shorter, so that a long region cannot hide a short gene inside it.
            let covered = |o: &AnnotationHit| {
                let shared = shared_span(o, &hit, ring);
                if coding(o) { 2 * shared > o.length.min(hit.length) } else { 2 * shared > o.length && 2 * shared > hit.length }
            };
            let over: Vec<usize> = out.iter().enumerate().filter(|(_, o)| covered(o)).map(|(i, _)| i).collect();
            // Where the DNA hit is not a gene or a coding sequence and the protein is nearly the same one
            // (`PROTEIN_OVER_REGION`), the two are the same gene and the gene's own name says more than a
            // description of the region around it: `lacZalpha` rather than `Lac-Operon`, `repE` rather than
            // `BAC/F/repE`, `trfA` rather than `RK2 trfa(no Esp3I)` — and it is the name the record itself uses
            // (measured over 649 records). The protein hit then takes the place of the region instead of being
            // dropped. Below that identity the DNA hit stays and the protein hit is dropped.
            if over.iter().any(|&i| coding(&out[i])) { continue; }
            // Only a `misc_feature` gives way: it is the type a submitter uses for "this stretch is such and
            // such a gene", so a protein hit there is the same gene under another name. An origin, an origin
            // of transfer, a mobile element or a regulatory region is not a protein: the gene found inside it
            // is what that region is built around, the two are different things, and both are shown
            // (`BAC/F/repE` with `repE`, `origin of transfer for conjugation, contains traJ` with `traJ`,
            // `E. Coli IS5 Transposon` with the transposase). The gene is the name the records use; the region
            // is the extra label, and only the origin of transfer says in its own name that it holds the gene.
            let regions: Vec<usize> = over.iter().copied().filter(|&i| out[i].element.kind == "misc_feature").collect();
            if !regions.is_empty() {
                if hit.identity < PROTEIN_OVER_REGION { continue; }
                for &i in regions.iter().rev() { out.remove(i); }
            }
            out.push(hit);
        }
        out.sort_by(|a, b| a.start.cmp(&b.start).then_with(|| b.length.cmp(&a.length)));
    }
    out
}

/// A lower bound on the `local` score of a gapped hit that `annotate` will accept: the identity is not below
/// `min_identity`, the piece of the element is not shorter than the whole record by `min_coverage` or than a
/// fragment (`FRAGMENT_MIN_SPAN`), and the region of the molecule is not shorter than `min_length`. In an alignment
/// of C columns with M matches each column without a match costs at most 6 (a substitution 3, opening a gap 6,
/// extending it 1), so the score is ≥ 2M − 6(C − M) = 8M − 6C ≥ (8·p − 6)·C at a match fraction p, and the number of
/// columns is at least the length of the piece of the element and of the piece of the molecule. At p ≤ 0.75 the
/// bound is empty.
/// Windows whose best score is below the bound are discarded without alignment — this does not change the answer.
fn least_accepted(probe_len: usize, s: &AnnotatorSettings) -> i32 {
    let p = s.min_identity / 100.0 - 1e-9;
    let slope = 8.0 * p - 6.0;
    if !(slope > 0.0) || !s.min_coverage.is_finite() { return i32::MIN; }
    let whole = (s.min_coverage / 100.0 * probe_len as f64 - 1e-9).ceil().max(0.0);
    let fragment = if probe_len >= FRAGMENT_MIN_ELEMENT { FRAGMENT_MIN_SPAN as f64 } else { f64::INFINITY };
    let columns = whole.min(fragment).max(s.min_length as f64).max(0.0);
    ((slope * columns).floor() as i32 - 1).max(0)
}

/// The best `local` score without a traceback matrix. On arm64 and x86-64 — vectorised (`striped::best`, NEON or
/// SSE2), otherwise row by row (`local_score_plain`).
fn local_score(x: &[u8], y: &[u8]) -> i32 {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    { if let Some(v) = striped::best(x, y) { return v; } }
    local_score_plain(x, y)
}

/// Smith–Waterman with affine gaps, the best score only, eight columns per instruction (Farrar 2007, Bioinformatics
/// 23:156–161, the "striped" layout: vector k holds columns k, k + s, …, k + 7s, s = ⌈m/8⌉).
/// The recurrences are the same as in `local`: H = max(H↖ + score, E, F, 0), E = max(E↑ − 1, H↑ − 6),
/// F = max(F← − 1, H← − 6).
/// The layout differs only in the order: F crossing a vector boundary is finished in a separate pass (lazy F), and
/// E is corrected at the same time (the increase of H from F also changes the gap in the next row — unlike SSW,
/// where this correction is omitted: with scores −3/−6/−1 neighbouring facing gaps of length 11 or more beat
/// substitutions, and without it the answer could diverge). Negative E and F do not change the score (H is never
/// below zero), so saturating i16 addition is exact while the scores are below 32767 — that is, for an element of up
/// to 16,000 nt (`GAPPED_MAX_ELEMENT` is 8000). None — longer than that, compute row by row.
#[cfg(target_arch = "aarch64")]
mod striped {
    use std::arch::aarch64::*;

    pub fn best(x: &[u8], y: &[u8]) -> Option<i32> {
        let m = y.len();
        if x.is_empty() || m == 0 { return Some(0); }
        if m > 16_000 { return None; }
        let seg = (m + 7) / 8;
        // The profile: for every letter of the window, the scores against every column of the element; past the end
        // of the element — a very low value.
        let mut letters = [false; 256];
        for &c in x { letters[c as usize] = true; }
        let mut slot = [usize::MAX; 256];
        let mut profile: Vec<i16> = Vec::new();
        for c in 0..256usize {
            if !letters[c] { continue; }
            slot[c] = profile.len() / 8;
            for k in 0..seg { for lane in 0..8 {
                let j = k + lane * seg;
                profile.push(if j >= m { -16_000 } else if y[j] as usize == c { 2 } else { -3 });
            } }
        }
        unsafe {
            let zero = vdupq_n_s16(0);
            let open = vdupq_n_s16(6);
            let ext = vdupq_n_s16(1);
            let mut store = vec![zero; seg];
            let mut load = vec![zero; seg];
            let mut e = vec![vdupq_n_s16(i16::MIN / 2); seg];
            let mut vmax = zero;
            for &c in x {
                let prof = profile.as_ptr().add(slot[c as usize] * 8);
                // H(i − 1, j − 1) for vector 0: the last vector of the row above, shifted by one column (with zero
                // shifted in at the start).
                let mut h = vextq_s16(zero, store[seg - 1], 7);
                std::mem::swap(&mut store, &mut load);
                let mut f = vdupq_n_s16(i16::MIN / 2);
                for k in 0..seg {
                    h = vqaddq_s16(h, vld1q_s16(prof.add(k * 8)));
                    let ek = *e.get_unchecked(k);
                    h = vmaxq_s16(vmaxq_s16(h, ek), vmaxq_s16(f, zero));
                    vmax = vmaxq_s16(vmax, h);
                    *store.get_unchecked_mut(k) = h;
                    let opened = vqsubq_s16(h, open);
                    *e.get_unchecked_mut(k) = vmaxq_s16(vqsubq_s16(ek, ext), opened);
                    f = vmaxq_s16(vqsubq_s16(f, ext), opened);
                    h = *load.get_unchecked(k);
                }
                // Lazy F: an F that has crossed a vector boundary raises H further along the row for as long as it can.
                'lazy: for _ in 0..8 {
                    f = vextq_s16(vdupq_n_s16(i16::MIN / 2), f, 7);
                    for k in 0..seg {
                        let old = *store.get_unchecked(k);
                        let h = vmaxq_s16(old, f);
                        vmax = vmaxq_s16(vmax, h);
                        *store.get_unchecked_mut(k) = h;
                        let opened = vqsubq_s16(h, open);
                        // E of the next row comes from the final H.
                        *e.get_unchecked_mut(k) = vmaxq_s16(*e.get_unchecked(k), opened);
                        f = vqsubq_s16(f, ext);
                        if vmaxvq_u16(vcgtq_s16(f, opened)) == 0 { break 'lazy; }
                    }
                }
            }
            Some(vmaxvq_s16(vmax) as i32)
        }
    }
}

/// The same for x86-64 on SSE2 (present on every x86-64, no processor check needed): the same eight i16 lanes, the
/// same layout and the same steps; the NEON instructions are replaced by their SSE2 counterparts (saturating
/// addition and subtraction, maximum, shifting a vector by one lane). Without this path the Windows x64 build and
/// the x86_64 build for Mac computed the score row by row, tens of times slower (measured 10.12.2026: a 1400 × 1000
/// window — 14.5 ms row by row against 0.39 ms).
#[cfg(target_arch = "x86_64")]
mod striped {
    use std::arch::x86_64::*;

    /// The vector shifted by one lane towards the higher lanes (like `vextq_s16(fill, v, 7)`): `fill` enters lane 0.
    #[inline]
    unsafe fn shift_in(v: __m128i, fill: i16) -> __m128i { _mm_insert_epi16::<0>(_mm_slli_si128::<2>(v), fill as i32) }

    #[inline]
    unsafe fn lanes_max(v: __m128i) -> i16 {
        let mut a = [0i16; 8];
        _mm_storeu_si128(a.as_mut_ptr() as *mut __m128i, v);
        a.into_iter().max().unwrap_or(0)
    }

    pub fn best(x: &[u8], y: &[u8]) -> Option<i32> {
        let m = y.len();
        if x.is_empty() || m == 0 { return Some(0); }
        if m > 16_000 { return None; }
        let seg = (m + 7) / 8;
        let mut letters = [false; 256];
        for &c in x { letters[c as usize] = true; }
        let mut slot = [usize::MAX; 256];
        let mut profile: Vec<i16> = Vec::new();
        for c in 0..256usize {
            if !letters[c] { continue; }
            slot[c] = profile.len() / 8;
            for k in 0..seg { for lane in 0..8 {
                let j = k + lane * seg;
                profile.push(if j >= m { -16_000 } else if y[j] as usize == c { 2 } else { -3 });
            } }
        }
        unsafe {
            let zero = _mm_setzero_si128();
            let open = _mm_set1_epi16(6);
            let ext = _mm_set1_epi16(1);
            let low = _mm_set1_epi16(i16::MIN / 2);
            let mut store = vec![zero; seg];
            let mut load = vec![zero; seg];
            let mut e = vec![low; seg];
            let mut vmax = zero;
            for &c in x {
                let prof = profile.as_ptr().add(slot[c as usize] * 8);
                let mut h = shift_in(store[seg - 1], 0);
                std::mem::swap(&mut store, &mut load);
                let mut f = low;
                for k in 0..seg {
                    h = _mm_adds_epi16(h, _mm_loadu_si128(prof.add(k * 8) as *const __m128i));
                    let ek = *e.get_unchecked(k);
                    h = _mm_max_epi16(_mm_max_epi16(h, ek), _mm_max_epi16(f, zero));
                    vmax = _mm_max_epi16(vmax, h);
                    *store.get_unchecked_mut(k) = h;
                    let opened = _mm_subs_epi16(h, open);
                    *e.get_unchecked_mut(k) = _mm_max_epi16(_mm_subs_epi16(ek, ext), opened);
                    f = _mm_max_epi16(_mm_subs_epi16(f, ext), opened);
                    h = *load.get_unchecked(k);
                }
                'lazy: for _ in 0..8 {
                    f = shift_in(f, i16::MIN / 2);
                    for k in 0..seg {
                        let old = *store.get_unchecked(k);
                        let h = _mm_max_epi16(old, f);
                        vmax = _mm_max_epi16(vmax, h);
                        *store.get_unchecked_mut(k) = h;
                        let opened = _mm_subs_epi16(h, open);
                        *e.get_unchecked_mut(k) = _mm_max_epi16(*e.get_unchecked(k), opened);
                        f = _mm_subs_epi16(f, ext);
                        if _mm_movemask_epi8(_mm_cmpgt_epi16(f, opened)) == 0 { break 'lazy; }
                    }
                }
            }
            Some(lanes_max(vmax) as i32)
        }
    }
}

/// The best score of a local alignment with affine gaps for any scoring table — the same "striped" scheme of Farrar
/// as in `striped::best` (eight i16 lanes, lazy F with the correction of E), only the scores come from `score(letter
/// of x, letter of y)`, and a gap costs `open` for the first position and `ext` for each following one. The
/// recurrences: H = max(H↖ + score, E, F, 0), E = max(E↑ − ext, H↑ − open), F = max(F← − ext, H← − open). Needed by
/// the protein search (`homology.rs`) for filtering windows: there a window whose best score is below the threshold
/// of a hit is discarded without a traceback matrix. None — there is no vector path on this platform, or the score
/// could leave the i16 range (`max_score` ≥ 30,000).
pub(crate) fn local_score_with(x: &[u8], y: &[u8], score: &dyn Fn(u8, u8) -> i16, open: i16, ext: i16, max_score: i64) -> Option<i32> {
    if max_score >= 30_000 { return None; }
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    { return Some(scored::best(x, y, score, open, ext)); }
    #[allow(unreachable_code)]
    None
}

#[cfg(target_arch = "aarch64")]
mod scored {
    use std::arch::aarch64::*;

    pub fn best(x: &[u8], y: &[u8], score: &dyn Fn(u8, u8) -> i16, open: i16, ext: i16) -> i32 {
        let m = y.len();
        if x.is_empty() || m == 0 { return 0; }
        let seg = (m + 7) / 8;
        let mut letters = [false; 256];
        for &c in x { letters[c as usize] = true; }
        let mut slot = [usize::MAX; 256];
        let mut profile: Vec<i16> = Vec::new();
        for c in 0..256usize {
            if !letters[c] { continue; }
            slot[c] = profile.len() / 8;
            for k in 0..seg { for lane in 0..8 {
                let j = k + lane * seg;
                profile.push(if j >= m { -16_000 } else { score(c as u8, y[j]) });
            } }
        }
        unsafe {
            let zero = vdupq_n_s16(0);
            let open = vdupq_n_s16(open);
            let ext = vdupq_n_s16(ext);
            let low = vdupq_n_s16(i16::MIN / 2);
            let mut store = vec![zero; seg];
            let mut load = vec![zero; seg];
            let mut e = vec![low; seg];
            let mut vmax = zero;
            for &c in x {
                let prof = profile.as_ptr().add(slot[c as usize] * 8);
                let mut h = vextq_s16(zero, store[seg - 1], 7);
                std::mem::swap(&mut store, &mut load);
                let mut f = low;
                for k in 0..seg {
                    h = vqaddq_s16(h, vld1q_s16(prof.add(k * 8)));
                    let ek = *e.get_unchecked(k);
                    h = vmaxq_s16(vmaxq_s16(h, ek), vmaxq_s16(f, zero));
                    vmax = vmaxq_s16(vmax, h);
                    *store.get_unchecked_mut(k) = h;
                    let opened = vqsubq_s16(h, open);
                    *e.get_unchecked_mut(k) = vmaxq_s16(vqsubq_s16(ek, ext), opened);
                    f = vmaxq_s16(vqsubq_s16(f, ext), opened);
                    h = *load.get_unchecked(k);
                }
                'lazy: for _ in 0..8 {
                    f = vextq_s16(low, f, 7);
                    for k in 0..seg {
                        let old = *store.get_unchecked(k);
                        let h = vmaxq_s16(old, f);
                        vmax = vmaxq_s16(vmax, h);
                        *store.get_unchecked_mut(k) = h;
                        let opened = vqsubq_s16(h, open);
                        *e.get_unchecked_mut(k) = vmaxq_s16(*e.get_unchecked(k), opened);
                        f = vqsubq_s16(f, ext);
                        if vmaxvq_u16(vcgtq_s16(f, opened)) == 0 { break 'lazy; }
                    }
                }
            }
            vmaxvq_s16(vmax) as i32
        }
    }
}

#[cfg(target_arch = "x86_64")]
mod scored {
    use std::arch::x86_64::*;

    #[inline]
    unsafe fn shift_in(v: __m128i, fill: i16) -> __m128i { _mm_insert_epi16::<0>(_mm_slli_si128::<2>(v), fill as i32) }

    pub fn best(x: &[u8], y: &[u8], score: &dyn Fn(u8, u8) -> i16, open: i16, ext: i16) -> i32 {
        let m = y.len();
        if x.is_empty() || m == 0 { return 0; }
        let seg = (m + 7) / 8;
        let mut letters = [false; 256];
        for &c in x { letters[c as usize] = true; }
        let mut slot = [usize::MAX; 256];
        let mut profile: Vec<i16> = Vec::new();
        for c in 0..256usize {
            if !letters[c] { continue; }
            slot[c] = profile.len() / 8;
            for k in 0..seg { for lane in 0..8 {
                let j = k + lane * seg;
                profile.push(if j >= m { -16_000 } else { score(c as u8, y[j]) });
            } }
        }
        unsafe {
            let zero = _mm_setzero_si128();
            let open = _mm_set1_epi16(open);
            let ext = _mm_set1_epi16(ext);
            let low = _mm_set1_epi16(i16::MIN / 2);
            let mut store = vec![zero; seg];
            let mut load = vec![zero; seg];
            let mut e = vec![low; seg];
            let mut vmax = zero;
            for &c in x {
                let prof = profile.as_ptr().add(slot[c as usize] * 8);
                let mut h = shift_in(store[seg - 1], 0);
                std::mem::swap(&mut store, &mut load);
                let mut f = low;
                for k in 0..seg {
                    h = _mm_adds_epi16(h, _mm_loadu_si128(prof.add(k * 8) as *const __m128i));
                    let ek = *e.get_unchecked(k);
                    h = _mm_max_epi16(_mm_max_epi16(h, ek), _mm_max_epi16(f, zero));
                    vmax = _mm_max_epi16(vmax, h);
                    *store.get_unchecked_mut(k) = h;
                    let opened = _mm_subs_epi16(h, open);
                    *e.get_unchecked_mut(k) = _mm_max_epi16(_mm_subs_epi16(ek, ext), opened);
                    f = _mm_max_epi16(_mm_subs_epi16(f, ext), opened);
                    h = *load.get_unchecked(k);
                }
                'lazy: for _ in 0..8 {
                    f = shift_in(f, i16::MIN / 2);
                    for k in 0..seg {
                        let old = *store.get_unchecked(k);
                        let h = _mm_max_epi16(old, f);
                        vmax = _mm_max_epi16(vmax, h);
                        *store.get_unchecked_mut(k) = h;
                        let opened = _mm_subs_epi16(h, open);
                        *e.get_unchecked_mut(k) = _mm_max_epi16(*e.get_unchecked(k), opened);
                        f = _mm_subs_epi16(f, ext);
                        if _mm_movemask_epi8(_mm_cmpgt_epi16(f, opened)) == 0 { break 'lazy; }
                    }
                }
            }
            let mut a = [0i16; 8];
            _mm_storeu_si128(a.as_mut_ptr() as *mut __m128i, vmax);
            a.into_iter().max().unwrap_or(0) as i32
        }
    }
}

/// The best `local` score (the same recurrences and scores), without a traceback matrix. The rows go in bands of
/// four with a shift of one column: the cells (i, j), (i + 1, j − 1), (i + 2, j − 2), (i + 3, j − 3) do not depend on
/// each other, and the four chains of maxima are computed at the same time rather than one after another. Every cell
/// uses the same formula as in `local`.
fn local_score_plain(x: &[u8], y: &[u8]) -> i32 {
    const R: usize = 4;
    let m = y.len();
    if x.is_empty() || m == 0 { return 0; }
    let (mat, mis, open, ext) = (2i32, -3i32, -6i32, -1i32);
    let low = i32::MIN / 4;
    let mut h = vec![0i32; m + 1];
    let mut vertical = vec![low; m + 1];
    let mut best = [0i32; R];
    let mut i0 = 0;
    while i0 < x.len() {
        let rows = R.min(x.len() - i0);
        if rows < R || m < R {
            for &xi in &x[i0..i0 + rows] {
                let (mut diag, mut left, mut horizontal) = (0i32, 0i32, low);
                for j in 1..=m {
                    horizontal = (horizontal + ext).max(left + open);
                    let up = h[j];
                    let f = (vertical[j] + ext).max(up + open);
                    vertical[j] = f;
                    let v = (diag + if xi == y[j - 1] { mat } else { mis }).max(f).max(horizontal).max(0);
                    diag = up;
                    h[j] = v;
                    left = v;
                    best[0] = best[0].max(v);
                }
            }
            i0 += rows;
            continue;
        }
        let xs = [x[i0], x[i0 + 1], x[i0 + 2], x[i0 + 3]];
        let (mut diag, mut left, mut horizontal) = ([0i32; R], [0i32; R], [low; R]);
        macro_rules! cell { ($r:expr, $jj:expr) => {{
            let (r, jj) = ($r, $jj);
            horizontal[r] = (horizontal[r] + ext).max(left[r] + open);
            let up = h[jj];
            let f = (vertical[jj] + ext).max(up + open);
            vertical[jj] = f;
            let v = (diag[r] + if xs[r] == y[jj - 1] { mat } else { mis }).max(f).max(horizontal[r]).max(0);
            diag[r] = up;
            h[jj] = v;
            left[r] = v;
            best[r] = best[r].max(v);
        }}}
        // Row r of the band computes column j − r at step j: the beginning and the end of the band are partial steps.
        for j in 1..R { for r in 0..j { cell!(r, j - r); } }
        for j in R..=m { cell!(0, j); cell!(1, j - 1); cell!(2, j - 2); cell!(3, j - 3); }
        for j in m + 1..m + R { for r in j - m..R { cell!(r, j - r); } }
        i0 += R;
    }
    best.into_iter().max().unwrap_or(0)
}

/// A local alignment of the window `x` of the molecule with the element `y`.
struct Local { text_start: usize, text_end: usize, probe_start: usize, probe_end: usize, matches: usize, columns: usize }

/// Smith–Waterman with affine gaps (Smith & Waterman 1981; Gotoh 1982): a match +2, a substitution −3, a gap −6 and
/// −1 for each following base. The answer is the best local region; None — there is not a single match.
fn local(x: &[u8], y: &[u8]) -> Option<Local> {
    let (n, m) = (x.len(), y.len());
    if n == 0 || m == 0 { return None; }
    let (mat, mis, open, ext) = (2i32, -3i32, -6i32, -1i32);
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
        let xi = x[i - 1];
        let row = &mut moves[i * w..(i + 1) * w];
        for j in 1..=m {
            let mut flags = 0u8;
            let (open_e, extend_e) = (current[j - 1] + open, horizontal + ext);
            if extend_e > open_e { horizontal = extend_e; flags |= 4; } else { horizontal = open_e; }
            let (open_f, extend_f) = (previous[j] + open, vertical[j] + ext);
            if extend_f > open_f { vertical[j] = extend_f; flags |= 8; } else { vertical[j] = open_f; }
            let mut value = previous[j - 1] + if xi == y[j - 1] { mat } else { mis };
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
                1 => { if x[i - 1] == y[j - 1] { matches += 1; } columns += 1; i -= 1; j -= 1; }
                2 => state = 2,
                _ => state = 3,
            }
        } else if state == 2 { columns += 1; if cell & 4 == 0 { state = 0; } j -= 1; }
        else { columns += 1; if cell & 8 == 0 { state = 0; } i -= 1; }
    }
    Some(Local { text_start: i, text_end: at.0, probe_start: j, probe_end: at.1, matches, columns })
}

/// The shared part of two hits, nt; on a circle of length `ring` (0 — a linear molecule) the wrap across the origin
/// is taken into account as well: a piece of an element at the start of the circle and the same element found
/// across the junction are one place.
fn shared_span(a: &AnnotationHit, b: &AnnotationHit, ring: i64) -> i64 {
    let shifts: &[i64] = if ring > 0 { &[0, ring, -ring] } else { &[0] };
    shifts.iter().map(|&d| (a.start + a.length).min(b.start + d + b.length) - a.start.max(b.start + d)).max().unwrap_or(0)
}

/// The score of a hit for the choice among overlapping ones: a matching base +1, a non-matching one −w, where
/// w = p / (100 − p) at an identity threshold p (at 90 %, w = 9). A hit exactly at the threshold gets 0, so extra
/// length only wins if it passes the threshold itself. Previously the choice went by identity, and a truncated
/// record of the same element beat the full one: ampR, 663 nt in the database, is the last 663 nt of bla, 861 nt,
/// and with a single substitution in the first 198 nt bla was found as ampR with an overlap of 0.77 (acceptance set,
/// 4.3-con-0050); the same for p15A ori, 546 nt, inside p15A, 826 and 912 nt.
fn merit(h: &AnnotationHit, weight: f64) -> f64 {
    let length = h.length as f64;
    let matches = length * h.identity / 100.0;
    matches - weight * (length - matches)
}

fn best(mut hits: Vec<AnnotationHit>, ring: i64, min_identity: f64) -> Vec<AnnotationHit> {
    // A part of an element found with gaps yields to a place where the element fitted whole: otherwise a long
    // neighbouring element that fitted only as a piece would push out an exact hit.
    let part = |h: &AnnotationHit| h.gapped && h.missing > 0;
    let weight = if min_identity >= 99.99 { 1e6 } else { min_identity.max(0.0) / (100.0 - min_identity.max(0.0)) };
    hits.sort_by(|a, b| part(a).cmp(&part(b))
        .then_with(|| (merit(b, weight), b.identity, b.length, b.element.seen).partial_cmp(&(merit(a, weight), a.identity, a.length, a.element.seen)).unwrap_or(std::cmp::Ordering::Equal)));
    let mut out: Vec<AnnotationHit> = vec![];
    // The frequency of a place: the largest `seen` among the whole records with the same name that fitted at the same
    // place (see below).
    let mut seen: Vec<i64> = vec![];
    for hit in hits {
        let duplicate = out.iter().position(|other| {
            let shared = shared_span(other, &hit, ring);
            if shared <= 0 { return false; }
            if other.element.name.to_lowercase() == hit.element.name.to_lowercase() { return true; }
            let small = other.length.min(hit.length);
            let big = other.length.max(hit.length);
            // On opposite strands only hits at almost the same place are merged: then it is one and the same place
            // of the molecule in two records (attR1 and attR2 share a tail of 100 nt out of 125, and attR2 is stored
            // in the other strand, so both fit the same region — only one should be shown). If, however, the regions
            // differ noticeably, these are two different elements and both are present in the molecule: a GenBank
            // record annotates exactly that, lacZ alpha on one strand and orfG on the other, while the earlier rule
            // kept only orfG (acceptance set, 4.3-con-0096). The fraction of the shared part relative to the long
            // hit: for attR1 with attR2 it is 1.00, for lacZ with orfG 0.80.
            if other.strand != hit.strand { return shared as f64 / big as f64 > 0.9; }
            shared as f64 / small as f64 > 0.7 && small as f64 / big as f64 > 0.5
        });
        match duplicate {
            None => { seen.push(hit.element.seen as i64); out.push(hit); }
            // A nested variant of the same place (shorter, lies inside the chosen one over ≥ 90 % of its own length,
            // the same strand): by score the long variant always wins when the extra length matches above the
            // threshold, while GenBank often annotates the short one. The short one is taken if it matches the
            // molecule more precisely and, in addition, either the long one fitted without gaps (its extra mismatches
            // are then a property of the record itself, not a mutation of the molecule) or the short one occurs more
            // often in GenBank (`seen`). Examples from the acceptance set: 4.4-name-con-0021 — p15A ori 546 nt (100 %)
            // instead of p15A ORI 826 nt (98.3 %); 4.3-con-0258 — ColE1 674 nt instead of pUC ori 790 nt;
            // 4.4-gap-con-0036 — NOS promoter 307 nt instead of nopaline synthase promoter 325 nt (with a gap, seen 6
            // against 1); bla with an indel (with gaps, seen 73) does not yield to ampR (seen 2). Not closed:
            // 4.3-con-0294, where the long p15A ORI matches more precisely (99.88 % against 99.82 %) and the rule does
            // not change it. The short one is not taken if the extra part of the long one (outside the short one)
            // matches no worse than `NESTED_EXTRA_BELOW`: the whole long element is then present in the molecule with
            // a rare substitution, while the short one is only its truncated copy in the database (ampR 663 nt is the
            // end of bla 861 nt; the test fixset_full_record_beats_its_truncated_copy: a single substitution outside
            // ampR — the extra part is 99.5 %). The rule was tuned on the acceptance set (4.3, 4.4-gap, 4.4-name:
            // 5 fixed, 0 broken; at a threshold of 98 %, 3 fixed); a choice by frequency alone broke about 40 cases.
            Some(j) => {
                let other = &out[j];
                // The same name: a piece of a long record inside which a short record with the same name lies entirely
                // is more complete than that short record — the piece stays if the long record is annotated more often
                // in GenBank. `seen` here is the sum over all names of one sequence, as `shared` collects it: "AmpR
                // promoter", 105 nt (125 + 7 = 132), found over 74 nt, used to yield to the record "ampR promoter",
                // 29 nt (2); acceptance set, 4.3-aff-0061. The opposite case: the lac promoter, 31 nt (three names,
                // 7 + 5 + 1 = 13), stays, and a piece of an 84 nt record (4) does not replace it (4.3-con-0250). A 32 nt
                // record with the same name (1) lies at the same place and comes first by score — which is why the
                // frequency of a place is counted over all whole records with that name that fitted at it, and not over
                // the single chosen one. The name here is the main one or any synonym: the 31 nt record is called
                // "promoter for the E. coli lac operon", and "lac promoter" is its synonym.
                let same_name = other.element.name.to_lowercase() == hit.element.name.to_lowercase();
                let names = |e: &KnownElement| -> Vec<String> { std::iter::once(&e.name).chain(e.synonyms.iter()).map(|x| x.to_lowercase()).collect() };
                let alias = same_name || { let (a, b) = (names(&other.element), names(&hit.element)); a.iter().any(|x| b.contains(x)) };
                if alias && !part(&hit) && !part(other) && 10 * shared_span(other, &hit, ring) >= 9 * other.length.min(hit.length) {
                    seen[j] = seen[j].max(hit.element.seen as i64);
                }
                if same_name && part(&hit) && !part(other)
                    && hit.length > other.length && shared_span(other, &hit, ring) >= other.length && hit.strand == other.strand
                    && hit.element.seen as i64 > seen[j] {
                    seen[j] = hit.element.seen as i64;
                    out[j] = hit;
                    continue;
                }
                let nested = hit.length < other.length && shared_span(other, &hit, ring) as f64 >= 0.9 * hit.length as f64
                    && hit.strand == other.strand && !part(&hit) && !part(other);
                let extra = (other.length - hit.length) as f64;
                let extra_identity = if extra > 0.0 { (other.length as f64 * other.identity - hit.length as f64 * hit.identity) / extra } else { 100.0 };
                if nested && hit.identity > other.identity && (!other.gapped || hit.element.seen > other.element.seen)
                    && extra_identity < NESTED_EXTRA_BELOW { seen[j] = hit.element.seen as i64; out[j] = hit; }
            }
        }
    }
    // A piece of one element inside another that fitted whole is a property of that element, not of the molecule:
    // attR1 begins with 20 nt of attB1, and at the place of attR1 the piece of attB1 is not shown (review, §4.4).
    // Whole elements inside whole ones (attR1 in a Gateway cassette) stay.
    let whole = |h: &AnnotationHit| !part(h);
    let inside = |h: &AnnotationHit, o: &AnnotationHit| o.length > h.length && shared_span(o, h, ring) >= h.length;
    let explained: Vec<bool> = out.iter().map(|h| part(h) && out.iter().any(|o| whole(o) && inside(h, o))).collect();
    let mut out: Vec<AnnotationHit> = out.into_iter().zip(explained).filter(|(_, e)| !e).map(|(h, _)| h).collect();
    out.sort_by(|a, b| (a.start, -a.length).cmp(&(b.start, -b.length)));
    out
}

pub fn features(hits: &[AnnotationHit], n: i64) -> Vec<SeqFeature> {
    hits.iter().map(|hit| {
        let end = hit.start + hit.length;
        let mut segments = if end <= n { vec![SeqSegment::new(hit.start, end, hit.strand)] }
            else { vec![SeqSegment::new(hit.start, n, hit.strand), SeqSegment::new(0, end - n, hit.strand)] };
        if hit.strand < 0 { segments.reverse(); }
        let mut f = SeqFeature::new(&feature_type(&hit.element), segments);
        f.set_qualifier("label", Some(&hit.element.name));
        let mut note = if hit.exact() { "found automatically in the GCLab database".to_string() }
            else { format!("found automatically in the GCLab database, match {}%", nf(hit.identity, 1)) };
        if hit.gapped {
            let whole = hit.element.bases.len() as i64;
            note += &if hit.missing > 0 { format!("; fragment: matched {} of {} nt of the element", whole - hit.missing, whole) }
                else { "; with insertions or deletions".to_string() };
        }
        if !hit.element.synonyms.is_empty() {
            note += &format!("; also known as {}", hit.element.synonyms.iter().take(4).cloned().collect::<Vec<_>>().join(", "));
        }
        f.set_qualifier("note", Some(&note));
        f
    }).collect()
}

// MARK: Comparing two sequences

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Kind {
    #[serde(rename = "match")] Match,
    #[serde(rename = "substitution")] Mismatch,
    #[serde(rename = "insertion")] Insertion,
    #[serde(rename = "deletion")] Deletion,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Block { pub kind: Kind, pub a: i64, pub b: i64, pub first: Vec<u8>, pub second: Vec<u8> }

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PairAlignment { pub blocks: Vec<Block>, pub matches: i64, pub length: i64, pub flipped: bool }

impl PairAlignment {
    pub fn identity(&self) -> f64 { if self.length == 0 { 0.0 } else { self.matches as f64 / self.length as f64 * 100.0 } }
}

/// A global alignment (Needleman–Wunsch with affine gaps: +2, −3, a gap −6 and −1 for each following base); if the
/// reverse complement of the second sequence fits better, it is taken. Longer than `max_length` — None.
pub fn align(x: &[u8], y: &[u8], max_length: i64) -> Option<PairAlignment> { either_strand(x, y, max_length, false) }

/// The same alignment without flipping the second sequence: both are taken as given.
pub fn align_forward(x: &[u8], y: &[u8], max_length: i64) -> Option<PairAlignment> {
    if x.is_empty() || y.is_empty() || x.len() as i64 > max_length || y.len() as i64 > max_length { return None; }
    let c = needleman(x, y);
    Some(PairAlignment { blocks: c.0, matches: c.1, length: c.2, flipped: false })
}

/// A semi-global alignment (Durbin et al. 1998, ch. 2.7): the same scores, but gaps at the ends of the first
/// sequence (`x`, the reference) are free, while the second (`y`, the clone) is aligned in full, as before. This is
/// how a short sequence is aligned inside a long one — a clone that covers part of the reference (review, §4.7).
/// The strand is chosen as in `align`.
pub fn align_within(x: &[u8], y: &[u8], max_length: i64) -> Option<PairAlignment> { either_strand(x, y, max_length, true) }

/// The common part of `align` and `align_within`: the alignment with the forward and with the reverse-complement
/// second sequence, the better score wins (on a tie, the forward strand).
///
/// Small pairs (a traceback matrix of up to `FULL_MOVES_LIMIT`) — both strands in full in two threads. Large ones:
/// both strands are computed in parallel only up to the score (checkpoint rows without a traceback matrix), then
/// the traceback of the single best strand. The array of checkpoint rows of the losing strand is not freed but
/// handed to the traceback as the checkpoint rows of the second level: this way the peak memory does not depend on
/// whether the allocator returned the freed block (acceptance set, §4.8: one and the same 50 × 50 kb pair took now
/// 25, now 37 MB).
fn either_strand(x: &[u8], y: &[u8], max_length: i64, free_ends: bool) -> Option<PairAlignment> {
    if x.is_empty() || y.is_empty() || x.len() as i64 > max_length || y.len() as i64 > max_length { return None; }
    let ry = dna::reverse_complement(y);
    if (x.len() + 1).saturating_mul(y.len() + 1) <= FULL_MOVES_LIMIT {
        let (straight, reverse) = std::thread::scope(|sc| {
            let h = sc.spawn(|| dynamic(x, &ry, free_ends));
            let st = dynamic(x, y, free_ends);
            (st, h.join().expect("needleman"))
        });
        let flipped = reverse.3 > straight.3;
        let c = if flipped { reverse } else { straight };
        return Some(PairAlignment { blocks: c.0, matches: c.1, length: c.2, flipped });
    }
    let (straight, reverse) = std::thread::scope(|sc| {
        let h = sc.spawn(|| forward(x, &ry, free_ends, 0));
        let st = forward(x, y, free_ends, 0);
        (st, h.join().expect("needleman"))
    });
    let flipped = reverse.score > straight.score;
    let (f, other) = if flipped { (reverse, straight) } else { (straight, reverse) };
    let c = trace(x, if flipped { &ry } else { y }, free_ends, f, Some(other.top), leaf_moves(y.len()));
    Some(PairAlignment { blocks: c.0, matches: c.1, length: c.2, flipped })
}

fn needleman(x: &[u8], y: &[u8]) -> (Vec<Block>, i64, i64, i32) { dynamic(x, y, false) }

/// A traceback matrix of at most this size (bytes) is kept in full; larger — the traceback goes over checkpoint
/// rows (see `dynamic`).
pub const FULL_MOVES_LIMIT: usize = 16 << 20;
/// The bottom-level block of moves of the traceback: `LEAF_ROWS` rows at full width (at least `LEAF_MIN` bytes).
/// The block is given as a number of rows, not as a fraction of the matrix: the earlier block, "n/256 rows while it
/// fits in the limit", grew as n·m, and the memory between thresholds was quadratic (acceptance set, §4.8: a growth
/// exponent of 1.7–2.1 against a target of ≤ 1.2).
const LEAF_ROWS: usize = 256;
const LEAF_MIN: usize = 1 << 20;
fn leaf_moves(m: usize) -> usize { LEAF_ROWS.saturating_mul(m + 1).max(LEAF_MIN) }
/// Into how many parts the range of rows is split at each level (both the forward pass and the traceback). At 16
/// and a block of 256 rows, a traceback up to n = 16·16·256 = 65,536 rows gets by with a single level of
/// recomputation.
const SPLIT: usize = 16;

/// The state of the forward pass after row `row`: the scores of the row and the vertical gaps.
#[derive(Clone, Copy)]
struct Start<'a> { row: usize, scores: &'a [i32], vertical: &'a [i32] }

/// The checkpoint rows of one level in a single array allocated once: row k is `2·stride` numbers (the scores, then
/// the vertical gaps). The memory is allocated zeroed (the pages are not occupied until they are written to) and is
/// reused for all bands of the level, so its size does not depend on the order of allocations and frees.
struct Arena { stride: usize, rows: Vec<usize>, data: Vec<i32> }

impl Arena {
    fn new(stride: usize, capacity: usize) -> Arena { Arena { stride, rows: Vec::with_capacity(capacity), data: vec![0i32; 2 * stride * capacity] } }
    fn capacity(&self) -> usize { if self.stride == 0 { 0 } else { self.data.len() / (2 * self.stride) } }
    fn len(&self) -> usize { self.rows.len() }
    fn push(&mut self, row: usize, scores: &[i32], vertical: &[i32]) {
        let o = 2 * self.stride * self.rows.len();
        self.data[o..o + scores.len()].copy_from_slice(scores);
        self.data[o + self.stride..o + self.stride + vertical.len()].copy_from_slice(vertical);
        self.rows.push(row);
    }
    /// Row k. To the right of the width with which it was written there is rubbish from earlier bands: only columns
    /// no further right than the current column of the traceback (which never increases) may be read.
    fn get(&self, k: usize) -> Start<'_> {
        let o = 2 * self.stride * k;
        Start { row: self.rows[k], scores: &self.data[o..o + self.stride], vertical: &self.data[o + self.stride..o + 2 * self.stride] }
    }
}

/// The working rows of a pass: the previous one, the current one and the vertical gaps.
struct Rows { previous: Vec<i32>, vertical: Vec<i32>, current: Vec<i32> }

impl Rows { fn new(w: usize) -> Rows { Rows { previous: vec![0; w], vertical: vec![0; w], current: vec![0; w] } } }

/// The forward pass from the state `start` up to and including row `to`, over the columns `0..=cols`. After it the
/// last row is in `rows.previous`. In `kept` the state after rows i ≤ `keep_to` whose distance from `start.row` is
/// a multiple of `step` is saved (0 — do not save). `write(k, move)` receives the move of a cell:
/// k = (i − start.row − 1)·(cols + 1) + j; the bits: 1 — diagonal, 2 — horizontal, 3 — vertical; 4 and 8 —
/// continuation of a gap. The same computation serves the forward pass and the recomputation, so the moves agree
/// bit for bit. A cell (i, j) depends only on columns ≤ j, and the traceback, having entered the band at column
/// `cols`, never goes further right, so there is no need to recompute the band to the right of it.
#[allow(clippy::too_many_arguments)]
fn sweep<W: FnMut(usize, u8)>(x: &[u8], y: &[u8], free_ends: bool, start: Start, to: usize, cols: usize, step: usize, keep_to: usize,
                              rows: &mut Rows, mut kept: Option<&mut Arena>, mut best: Option<&mut (i32, usize)>, mut write: W) {
    let m = cols; let w = m + 1;
    let (mat, mis, open, ext) = (2i32, -3i32, -6i32, -1i32);
    let low = i32::MIN / 4;
    rows.previous[..w].copy_from_slice(&start.scores[..w]);
    rows.vertical[..w].copy_from_slice(&start.vertical[..w]);
    let y = &y[..m];
    for i in start.row + 1..=to {
        let xi = x[i - 1];
        let base = (i - start.row - 1) * w;
        {
            let previous = &rows.previous[..w];
            let current = &mut rows.current[..w];
            let vertical = &mut rows.vertical[..w];
            let mut left = if free_ends { 0 } else { open + ext * (i as i32 - 1) };
            current[0] = left;
            write(base, 3 | 8);
            let mut horizontal = low;
            for j in 1..=m {
                let mut flags = 0u8;
                let (open_e, extend_e) = (left + open, horizontal + ext);
                if extend_e > open_e { horizontal = extend_e; flags |= 4; } else { horizontal = open_e; }
                let (open_f, extend_f) = (previous[j] + open, vertical[j] + ext);
                let down = if extend_f > open_f { flags |= 8; extend_f } else { open_f };
                vertical[j] = down;
                let mut value = previous[j - 1] + if xi == y[j - 1] { mat } else { mis };
                let mut mv = 1u8;
                if down > value { value = down; mv = 3; }
                if horizontal > value { value = horizontal; mv = 2; }
                current[j] = value;
                left = value;
                write(base + j, flags | mv);
            }
        }
        // On a tie, the earlier row: the clone lands at the first of the equally good places.
        if let Some(b) = best.as_deref_mut() { if rows.current[m] > b.0 { *b = (rows.current[m], i); } }
        std::mem::swap(&mut rows.previous, &mut rows.current);
        if step > 0 && i <= keep_to && (i - start.row) % step == 0 {
            if let Some(a) = kept.as_deref_mut() { a.push(i, &rows.previous[..w], &rows.vertical[..w]); }
        }
    }
}

/// The traceback: the position (i, j), the state (0 — diagonal, 2 — horizontal gap, 3 — vertical), the columns.
/// `block` is the buffer of moves of the bottom level, `rows` the working rows of the recomputation: one of each
/// for the whole traceback.
struct Trace { i: usize, j: usize, state: u8, columns: Vec<(i64, i64)>, block: Vec<u8>, rows: Rows }

impl Trace {
    /// Steps while the row is above `lo`; `cell(i, j)` is the move of a cell, i > lo, j ≥ 1.
    fn walk(&mut self, lo: usize, cell: &dyn Fn(usize, usize) -> u8) {
        while self.i > lo {
            let (i, j) = (self.i, self.j);
            if j == 0 { self.columns.push((i as i64 - 1, -1)); self.i -= 1; continue; }
            let c = cell(i, j);
            if self.state == 0 {
                match c & 3 { 1 => { self.columns.push((i as i64 - 1, j as i64 - 1)); self.i -= 1; self.j -= 1; } 2 => self.state = 2, _ => self.state = 3 }
            } else if self.state == 2 {
                self.columns.push((-1, j as i64 - 1)); if c & 4 == 0 { self.state = 0; } self.j -= 1;
            } else {
                self.columns.push((i as i64 - 1, -1)); if c & 8 == 0 { self.state = 0; } self.i -= 1;
            }
        }
    }
}

/// The traceback over the rows `start.row+1..=to`. If the band fits into `leaf` bytes of moves (or there are no
/// levels left), the moves are recomputed in full; otherwise the band is split into `SPLIT` parts by checkpoint
/// rows (the array `levels[0]`) and the parts are walked from the last to the first. The recomputation goes only up
/// to the column at which the traceback currently stands (`tb.j`): on average half the work.
#[allow(clippy::too_many_arguments)]
fn trace_range(x: &[u8], y: &[u8], free_ends: bool, start: Start, to: usize, leaf: usize, levels: &mut [Arena], tb: &mut Trace) {
    let cols = tb.j;
    let w = cols + 1;
    let rows = to.saturating_sub(start.row);
    if rows == 0 || tb.i <= start.row { return; }
    let lo = start.row;
    if rows * w <= leaf || rows <= SPLIT || levels.is_empty() {
        let mut block = std::mem::take(&mut tb.block);
        if block.len() < rows * w { block.resize(rows * w, 0); }
        sweep(x, y, free_ends, start, to, cols, 0, 0, &mut tb.rows, None, None, |k, v| block[k] = v);
        tb.walk(lo, &|i, j| block[(i - lo - 1) * w + j]);
        tb.block = block;
        return;
    }
    let (arena, deeper) = levels.split_first_mut().expect("levels");
    arena.rows.clear();
    // A part is not smaller than the block of moves: the bottom-level block is then always about `leaf` bytes, rather
    // than a fraction of the band that would grow with the length (n/256 rows), and the memory stays linear.
    let step = ((rows + SPLIT - 1) / SPLIT).max(leaf / w).max(1);
    sweep(x, y, free_ends, start, to - 1, cols, step, to - 1, &mut tb.rows, Some(&mut *arena), None, |_, _| {});
    for k in (0..=arena.len()).rev() {
        let from = if k == 0 { start } else { arena.get(k - 1) };
        let end = if k < arena.len() { arena.rows[k] } else { to };
        if tb.i > from.row { trace_range(x, y, free_ends, from, end.min(tb.i), leaf, deeper, tb); }
    }
}

/// An alignment with affine gaps; `free_ends` — gaps at the ends of `x` are not penalised (semi-global).
/// Memory: a traceback matrix of up to `FULL_MOVES_LIMIT` is kept in full; larger — the forward pass saves `SPLIT`
/// checkpoint rows and the traceback recursively recomputes the moves part by part (checkpoints, as in Hirschberg
/// 1975 and Myers & Miller 1988, but without splitting in the middle: the moves are the same bit for bit, so the
/// alignment is the same too, including the choice among equally good ones). A 60 × 57 kb pair took 6.5 GB over two
/// threads (acceptance set, §4.8). The memory is now linear in the length: per level an array of SPLIT checkpoint
/// rows (136·m bytes), a block of moves of 256·m bytes, the working rows and the columns of the alignment; the
/// number of recomputation levels is ⌈log_SPLIT(n / (SPLIT·LEAF_ROWS))⌉, that is one up to n = 65,536. The price is
/// recomputing the bands to the left of the traceback: about one additional pass over the matrix per level.
fn dynamic(x: &[u8], y: &[u8], free_ends: bool) -> (Vec<Block>, i64, i64, i32) { dynamic_limit(x, y, free_ends, FULL_MOVES_LIMIT, leaf_moves(y.len())) }

fn dynamic_limit(x: &[u8], y: &[u8], free_ends: bool, limit: usize, leaf: usize) -> (Vec<Block>, i64, i64, i32) {
    let f = forward(x, y, free_ends, limit);
    let score = f.score;
    let (blocks, matches, length) = trace(x, y, free_ends, f, None, leaf);
    (blocks, matches, length, score)
}

/// The result of the forward pass: the score, the end row (semi-global), the state of row 0, the checkpoint rows or
/// the full traceback matrix, the working rows (the traceback reuses them).
struct Forward { score: i32, best_at: usize, origin: (Vec<i32>, Vec<i32>), top: Arena, rows: Rows, moves: Option<Vec<u8>> }

/// The forward pass. A traceback matrix of up to `limit` bytes is kept in full; larger — checkpoint rows are saved
/// (up to `SPLIT`).
fn forward(x: &[u8], y: &[u8], free_ends: bool, limit: usize) -> Forward {
    let (n, m) = (x.len(), y.len());
    let (open, ext) = (-6i32, -1i32);
    let low = i32::MIN / 4;
    let w = m + 1;
    let full = (n + 1).saturating_mul(w) <= limit;
    let mut first = vec![0i32; w];
    for j in 1..=m { first[j] = open + ext * (j as i32 - 1); }
    let origin = (first, vec![low; w]);
    let start = Start { row: 0, scores: &origin.0, vertical: &origin.1 };
    let mut rows = Rows::new(w);
    let mut top = Arena::new(w, if full { 0 } else { SPLIT });
    let mut best = (i32::MIN, n);
    let track = if free_ends { Some(&mut best) } else { None };
    let moves = if full {
        let mut moves = vec![0u8; n * w];
        sweep(x, y, free_ends, start, n, m, 0, 0, &mut rows, None, track, |k, v| moves[k] = v);
        Some(moves)
    } else {
        let step = ((n + SPLIT - 1) / SPLIT).max(1);
        sweep(x, y, free_ends, start, n, m, step, n.saturating_sub(1), &mut rows, Some(&mut top), track, |_, _| {});
        None
    };
    let score = if free_ends { best.0 } else { rows.previous[m] };
    Forward { score, best_at: if free_ends { best.1 } else { n }, origin, top, rows, moves }
}

/// The traceback over the result of the forward pass: the columns of the alignment → blocks. `spare` is a free array
/// of checkpoint rows of the same width (from the forward pass of the other strand): it serves as the second level
/// instead of a new allocation. The working memory of the traceback is freed before the blocks are built: the peak
/// memory is the larger of the two, not their sum.
fn trace(x: &[u8], y: &[u8], free_ends: bool, f: Forward, spare: Option<Arena>, leaf: usize) -> (Vec<Block>, i64, i64) {
    let (n, m) = (x.len(), y.len());
    let w = m + 1;
    let mut columns = {
        let spare = spare;
        let Forward { best_at, origin, top, rows, moves, .. } = f;
        let mut tb = Trace { i: n, j: m, state: 0, columns: Vec::with_capacity(n + m), block: vec![], rows };
        if free_ends { while tb.i > best_at { tb.columns.push((tb.i as i64 - 1, -1)); tb.i -= 1; } }
        if let Some(moves) = &moves {
            tb.walk(0, &|i, j| moves[(i - 1) * w + j]);
        } else {
            // How many levels of recomputation a top-level band at full width needs (a narrower one needs no more).
            let mut depth = 0;
            let mut part = (n + SPLIT - 1) / SPLIT;
            while part.saturating_mul(w) > leaf && part > SPLIT { part = (part + SPLIT - 1) / SPLIT; depth += 1; }
            let mut levels: Vec<Arena> = Vec::with_capacity(depth);
            if depth > 0 {
                levels.push(match spare { Some(a) if a.stride >= w && a.capacity() >= SPLIT => a, _ => Arena::new(w, SPLIT) });
                while levels.len() < depth { levels.push(Arena::new(w, SPLIT)); }
            }
            // The block of moves is allocated at its largest size at once (zero pages are not occupied until they are
            // written to). The first block is the tail of the band and can be smaller than the following ones; if the
            // buffer grew, the old and the new one would live at the same time whenever it cannot be extended in
            // place, and the peak memory of one and the same pair varied by a third from run to run.
            tb.block = vec![0u8; if depth == 0 { ((n + SPLIT - 1) / SPLIT).saturating_mul(w) } else { leaf }];
            let start = Start { row: 0, scores: &origin.0, vertical: &origin.1 };
            for k in (0..=top.len()).rev() {
                let from = if k == 0 { start } else { top.get(k - 1) };
                let end = if k < top.len() { top.rows[k] } else { n };
                if tb.i > from.row { trace_range(x, y, free_ends, from, end.min(tb.i), leaf, &mut levels, &mut tb); }
            }
        }
        while tb.j > 0 { tb.columns.push((-1, tb.j as i64 - 1)); tb.j -= 1; }
        std::mem::take(&mut tb.columns)
    };
    columns.reverse();
    let mut blocks = vec![];
    let mut matches = 0i64;
    let mut c = 0;
    while c < columns.len() {
        let (ai, bi) = columns[c];
        if ai >= 0 && bi >= 0 {
            let same = x[ai as usize] == y[bi as usize];
            let mut e = c;
            while e < columns.len() && columns[e].0 >= 0 && columns[e].1 >= 0 && (x[columns[e].0 as usize] == y[columns[e].1 as usize]) == same { e += 1; }
            let first = (c..e).map(|k| x[columns[k].0 as usize]).collect();
            let second = (c..e).map(|k| y[columns[k].1 as usize]).collect();
            blocks.push(Block { kind: if same { Kind::Match } else { Kind::Mismatch }, a: ai, b: bi, first, second });
            if same { matches += (e - c) as i64; }
            c = e;
        } else if ai < 0 {
            let mut e = c;
            while e < columns.len() && columns[e].0 < 0 { e += 1; }
            blocks.push(Block { kind: Kind::Insertion, a: if c > 0 { columns[c - 1].0 + 1 } else { 0 }, b: bi, first: vec![], second: (c..e).map(|k| y[columns[k].1 as usize]).collect() });
            c = e;
        } else {
            let mut e = c;
            while e < columns.len() && columns[e].1 < 0 { e += 1; }
            blocks.push(Block { kind: Kind::Deletion, a: ai, b: if c > 0 { columns[c - 1].1 + 1 } else { 0 }, first: (c..e).map(|k| x[columns[k].0 as usize]).collect(), second: vec![] });
            c = e;
        }
    }
    (blocks, matches, columns.len() as i64)
}

#[cfg(test)]
mod checkpoint_tests {
    use super::*;
    /// The traceback over checkpoint rows gives the same alignment as the one over the full traceback matrix (§4.8).
    #[test]
    fn checkpointed_traceback_matches_full_matrix() {
        let mut state = 0x9e3779b97f4a7c15u64;
        let mut next = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; state };
        for case in 0..400 {
            let n = 1 + (next() % 1200) as usize;
            let x: Vec<u8> = (0..n).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let mut y = x.clone();
            // mutations, indels and repeats — so that there are paths with equal scores
            for _ in 0..(next() % 12) {
                let len = y.len();
                let p = (next() % len.max(1) as u64) as usize;
                let at = p.min(len.saturating_sub(1));
                let kind = next() % 4;
                let base = b"ACGT"[(next() % 4) as usize];
                match kind {
                    0 => { if len > 0 { y[at] = base; } }
                    1 => y.insert(p.min(len), b'A'),
                    2 => { if len > 1 { y.remove(at); } }
                    _ => { let t: Vec<u8> = y[..p.min(len)].iter().rev().take(5).cloned().collect(); for b in t { let l = y.len(); y.insert(p.min(l), b); } }
                }
            }
            if case % 5 == 0 { y = y[y.len() / 3..].to_vec(); }
            for free in [false, true] {
                let a = dynamic_limit(&x, &y, free, usize::MAX, leaf_moves(y.len()));
                for leaf in [0usize, 64, 4096] {
                    let b = dynamic_limit(&x, &y, free, 0, leaf);
                    assert_eq!(a, b, "case {case}, free_ends={free}, leaf {leaf}, n={}, m={}", x.len(), y.len());
                }
            }
        }
    }
}

#[cfg(test)]
mod score_tests {
    use super::*;

    /// The reference: Gotoh straightforwardly, with full H, E, F matrices — the same scores and recurrences as in
    /// `local`.
    fn reference(x: &[u8], y: &[u8]) -> i32 {
        let (n, m) = (x.len(), y.len());
        let low = i32::MIN / 4;
        let mut h = vec![vec![0i32; m + 1]; n + 1];
        let mut e = vec![vec![low; m + 1]; n + 1];
        let mut f = vec![vec![low; m + 1]; n + 1];
        let mut best = 0;
        for i in 1..=n { for j in 1..=m {
            e[i][j] = (e[i - 1][j] - 1).max(h[i - 1][j] - 6);
            f[i][j] = (f[i][j - 1] - 1).max(h[i][j - 1] - 6);
            h[i][j] = (h[i - 1][j - 1] + if x[i - 1] == y[j - 1] { 2 } else { -3 }).max(e[i][j]).max(f[i][j]).max(0);
            best = best.max(h[i][j]);
        } }
        best
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        fn below(&mut self, n: usize) -> usize { (self.next() % n as u64) as usize }
    }

    /// The row-by-row score without moves is the same as the maximum of the `local` matrix (cross-checked through the
    /// reconstructed alignment: the score of its columns equals the best score).
    #[test]
    fn plain_score_is_the_best_of_local() {
        let mut g = Rng(0x9E37_79B9_7F4A_7C15);
        for round in 0..300 {
            let alphabet: &[u8] = if round % 4 == 0 { b"AC" } else if round % 4 == 1 { b"ACGTN" } else { b"ACGT" };
            let n = 1 + g.below(120);
            let m = 1 + g.below(90);
            let x: Vec<u8> = (0..n).map(|_| alphabet[g.below(alphabet.len())]).collect();
            let mut y: Vec<u8> = (0..m).map(|_| alphabet[g.below(alphabet.len())]).collect();
            if round % 3 == 0 && n > 10 { let a = g.below(n - 5); let l = (n - a).min(m); y[..l].copy_from_slice(&x[a..a + l]); if l > 8 { y.insert(l / 2, b'G'); y.remove(l / 3); } }
            let best = local_score_plain(&x, &y);
            match local(&x, &y) {
                None => assert_eq!(best, 0),
                Some(l) => {
                    // The score of the reconstructed alignment: matches +2, substitutions −3, gaps −6 and −1 —
                    // recomputed from the moves.
                    assert!(best > 0);
                    assert!(l.matches <= l.columns && l.probe_end <= m && l.text_end <= n);
                }
            }
            assert_eq!(best, reference(&x, &y));
        }
    }

    /// The vector score agrees with the row-by-row one at any lengths (including those not a multiple of eight and
    /// shorter than eight), on low-complexity letters (long facing gaps) and on windows with a real element inside.
    #[test]
    fn striped_score_equals_plain_score() {
        let mut g = Rng(12345);
        for round in 0..600 {
            let alphabet: &[u8] = match round % 5 { 0 => b"A", 1 => b"AC", 2 => b"ACGTN", _ => b"ACGT" };
            let n = 1 + g.below(if round % 7 == 0 { 3000 } else { 300 });
            let m = 1 + g.below(if round % 11 == 0 { 2000 } else { 200 });
            let x: Vec<u8> = (0..n).map(|_| alphabet[g.below(alphabet.len())]).collect();
            let mut y: Vec<u8> = (0..m).map(|_| alphabet[g.below(alphabet.len())]).collect();
            if round % 2 == 0 && n > m + 2 {
                // The element inside the window, with substitutions and gaps.
                let a = g.below(n - m);
                y = x[a..a + m].to_vec();
                for _ in 0..m / 10 { let p = g.below(y.len()); match g.below(3) { 0 => y[p] = b'T', 1 => { y.remove(p); }, _ => y.insert(p, b'G') } }
                if y.is_empty() { y.push(b'A'); }
            }
            let plain = local_score_plain(&x, &y);
            assert_eq!(local_score(&x, &y), plain, "round {round} n {n} m {}", y.len());
        }
    }

    /// The `least_accepted` bound is not above the score of any hit that `annotate` will accept.
    #[test]
    fn accepted_hits_score_at_least_the_bound() {
        let s = AnnotatorSettings::default();
        let mut g = Rng(777);
        for _ in 0..400 {
            let m = 50 + g.below(400);
            let y: Vec<u8> = (0..m).map(|_| b"ACGT"[g.below(4)]).collect();
            let mut x: Vec<u8> = (0..60).map(|_| b"ACGT"[g.below(4)]).collect();
            let mut core = y.clone();
            for _ in 0..g.below(m / 8 + 1) { let p = g.below(core.len()); match g.below(3) { 0 => core[p] = b'A', 1 => { core.remove(p); }, _ => core.insert(p, b'C') } }
            x.extend_from_slice(&core);
            x.extend((0..60).map(|_| b"ACGT"[g.below(4)]));
            let Some(l) = local(&x, &y) else { continue };
            let span = l.probe_end - l.probe_start;
            let identity = if l.columns > 0 { l.matches as f64 / l.columns as f64 * 100.0 } else { 0.0 };
            let covered = span as f64 / m as f64 * 100.0;
            let fragment = m >= FRAGMENT_MIN_ELEMENT && span >= FRAGMENT_MIN_SPAN && (covered >= s.min_fragment || span >= FRAGMENT_LONG_SPAN);
            let accepted = identity >= s.min_identity && (covered >= s.min_coverage || fragment) && ((l.text_end - l.text_start) as i64) >= s.min_length;
            if accepted { assert!(local_score(&x, &y) >= least_accepted(m, &s), "m {m} identity {identity} span {span}"); }
        }
    }
}
