//! Restriction enzymes: the REBASE database, site search, cuts and fragments.
//! The data come from REBASE (Roberts R.J. et al.), in the Bairoch format. The cuts are as in REBASE: cd is the cut
//! of the top strand from the start of the site; cc is the cut of the bottom strand from its 5' end of the site (the
//! right edge on the top strand).

use crate::model::{dna, SeqRecord};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::OnceLock;

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Enzyme {
    pub name: String,
    #[serde(with = "crate::json::ascii")]
    pub site: Vec<u8>,
    pub cut_direct: i64,
    pub cut_complement: i64,
    #[serde(default)]
    pub cut_direct2: Option<i64>,
    #[serde(default)]
    pub cut_complement2: Option<i64>,
    #[serde(default)]
    pub suppliers: String,
}

impl Enzyme {
    pub fn site_string(&self) -> String { String::from_utf8_lossy(&self.site).into_owned() }
    pub fn palindromic(&self) -> bool { dna::reverse_complement(&self.site) == self.site }
    pub fn methylation_dependent(&self) -> bool { METHYLATION_DEPENDENT.contains(&self.name.as_str()) }

    /// The cut positions relative to the start of the site, in top-strand coordinates.
    pub fn cuts(&self) -> Vec<(i64, i64)> {
        let n = self.site.len() as i64;
        let mut out = vec![(self.cut_direct, n - self.cut_complement)];
        if let (Some(d2), Some(c2)) = (self.cut_direct2, self.cut_complement2) { out.push((d2, n - c2)); }
        out
    }

    /// The sticky ends from the first pair of cuts: ("5'", n), ("3'", n) or ("тупой", 0).
    pub fn overhang(&self) -> (String, i64) {
        let c = self.cuts()[0];
        let d = c.1 - c.0;
        if d > 0 { ("5'".into(), d) } else if d < 0 { ("3'".into(), -d) } else { ("тупой".into(), 0) }
    }

    /// Notation in the REBASE style: G^AATTC, GGTCTC(1/5) or (8/13)SITE.
    pub fn notation(&self) -> String {
        let c = self.cuts()[0];
        let n = self.site.len() as i64;
        let s = self.site_string();
        if c.0 >= 0 && c.0 <= n && c.1 >= 0 && c.1 <= n {
            let mut t = s.clone();
            t.insert(c.0 as usize, '^');
            return t;
        }
        if c.0 > n || c.1 > n { return format!("{}({}/{})", s, c.0 - n, c.1 - n); }
        format!("({}/{}){}", -c.0, -c.1, s)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct CutPair { pub top: i64, pub bottom: i64 }

/// A site that was found: the start position on the forward strand, the recognition strand, and the cut positions
/// (in forward-strand coordinates).
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct EnzymeSite {
    pub enzyme: String,
    pub position: i64,
    pub strand: i64,
    pub length: i64,
    pub cuts: Vec<CutPair>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Fragment {
    pub start: i64,
    pub end: i64,
    pub length: i64,
    pub left_enzyme: Option<String>,
    pub right_enzyme: Option<String>,
    pub left_overhang: String,
    pub right_overhang: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EnzymeData {
    pub version: String,
    pub suppliers: BTreeMap<String, String>,
    pub enzymes: Vec<Enzyme>,
}

pub const METHYLATION_DEPENDENT: &[&str] = &["BlsI", "DpnI", "GlaI", "GluI", "KroI", "MalI", "MspJI", "MteI", "PcsI", "PkrI", "SgeI"];

pub const COMMON_NAMES: &[&str] = &["AatII", "AflII", "AgeI", "ApaI", "ApaLI", "AscI", "AvrII", "BamHI", "BbsI", "BclI", "BglII", "BmtI",
    "BsaI", "BsiWI", "BsmBI", "BspEI", "BsrGI", "BstBI", "ClaI", "DraI", "EagI", "EcoRI", "EcoRV", "Esp3I",
    "FseI", "HindIII", "HpaI", "KpnI", "MfeI", "MluI", "NcoI", "NdeI", "NheI", "NotI", "NruI", "NsiI",
    "PacI", "PciI", "PmeI", "PstI", "PvuI", "PvuII", "SacI", "SacII", "SalI", "SapI", "SbfI", "ScaI",
    "SfiI", "SmaI", "SnaBI", "SpeI", "SphI", "StuI", "XbaI", "XhoI", "XmaI", "ZraI"];

pub fn db() -> &'static EnzymeData {
    static DB: OnceLock<EnzymeData> = OnceLock::new();
    DB.get_or_init(|| {
        #[derive(Deserialize)]
        struct RawE { n: String, s: String, cd: i64, cc: i64, cd2: Option<i64>, cc2: Option<i64>, #[serde(default)] sup: String }
        #[derive(Deserialize)]
        struct Raw { #[serde(default)] version: String, #[serde(default)] suppliers: BTreeMap<String, String>, #[serde(default)] enzymes: Vec<serde_json::Value> }
        let raw: Raw = match serde_json::from_str(include_str!("../data/enzymes.json")) {
            Ok(r) => r,
            Err(_) => return EnzymeData { version: "—".into(), suppliers: BTreeMap::new(), enzymes: vec![] },
        };
        let enzymes = raw.enzymes.into_iter().filter_map(|v| serde_json::from_value::<RawE>(v).ok()).map(|e| Enzyme {
            name: e.n, site: e.s.into_bytes(), cut_direct: e.cd, cut_complement: e.cc, cut_direct2: e.cd2, cut_complement2: e.cc2, suppliers: e.sup,
        }).collect();
        EnzymeData { version: raw.version, suppliers: raw.suppliers, enzymes }
    })
}

pub fn named(n: &str) -> Option<&'static Enzyme> { db().enzymes.iter().find(|e| e.name == n) }

/// One representative per group of isoschizomers (the same site and cuts): common → NEB → more suppliers →
/// alphabetical.
pub fn non_redundant() -> &'static HashSet<String> {
    static S: OnceLock<HashSet<String>> = OnceLock::new();
    S.get_or_init(|| {
        let rank = |e: &Enzyme| (if COMMON_NAMES.contains(&e.name.as_str()) { 0 } else { 1 }, if e.suppliers.contains('N') { 0 } else { 1 }, -(e.suppliers.chars().count() as i64));
        let mut best: HashMap<String, &Enzyme> = HashMap::new();
        for e in &db().enzymes {
            let key = format!("{}|{}|{}|{}|{}", e.site_string(), e.cut_direct, e.cut_complement, e.cut_direct2.unwrap_or(0), e.cut_complement2.unwrap_or(0));
            match best.get(&key) {
                Some(b) => {
                    let (rb, re) = (rank(b), rank(e));
                    if re < rb || (re == rb && e.name < b.name) { best.insert(key, e); }
                }
                None => { best.insert(key, e); }
            }
        }
        best.values().map(|e| e.name.clone()).collect()
    })
}

/// The base fits the letter of the site: all of its possible values are allowed by the site.
#[inline]
pub fn matches(pattern: u8, base: u8) -> bool {
    let m = dna::iupac_mask();
    let (p, b) = (m[pattern as usize], m[base as usize]);
    b != 0 && b & !p == 0
}

/// An index of the sequence: the positions of each of the 256 four-letter words.
pub struct Index {
    pub n: usize,
    pub circular: bool,
    pub masks: Vec<u8>,
    pub starts: Vec<u32>,
    pub positions: Vec<u32>,
    pub ambiguous: Vec<u32>,
    /// The index of six-base words (only for the analysis of many enzymes, see `Index::for_many`).
    pub six: Option<Words>,
}

/// An index of words of length `WORD6` over A, C, G, T: the places of word w are
/// `positions[starts[w]..starts[w + 1]]`; windows with ambiguous bases are in `ambiguous` (these are always checked),
/// and windows containing a non-base go nowhere (no site can lie there).
#[derive(Clone, Debug)]
pub struct Words { pub starts: Vec<u32>, pub positions: Vec<u32>, pub ambiguous: Vec<u32> }

const WORD6: usize = 6;
/// The six-base index is used for the sites whose best window of six bases has no more than this many word variants;
/// the rest (many N in the middle of the site) are searched by four-base words, as before.
const SIX_MAX_VARIANTS: u32 = 16;

impl Words {
    fn new(code: &[u8], n: usize, circular: bool) -> Words {
        let k = WORD6;
        let windows = if circular { if n >= k { n } else { 0 } } else { n.saturating_sub(k - 1) };
        let buckets = 1usize << (2 * k);
        let mut word = vec![-1i16; windows];
        let mut counts = vec![0u32; buckets + 1];
        let mut amb = vec![];
        for q in 0..windows {
            let (mut w, mut worst) = (0usize, 0u8);
            for j in 0..k {
                let mut i = q + j; if i >= n { i -= n; }
                let c = code[i];
                worst = worst.max(c);
                w = w << 2 | (c & 3) as usize;
            }
            if worst < 4 { word[q] = w as i16; counts[w + 1] += 1; } else if worst == 4 { amb.push(q as u32); }
        }
        for w in 0..buckets { counts[w + 1] += counts[w]; }
        let mut fill = counts.clone();
        let mut pos = vec![0u32; counts[buckets] as usize];
        for q in 0..windows {
            if word[q] >= 0 { let w = word[q] as usize; pos[fill[w] as usize] = q as u32; fill[w] += 1; }
        }
        Words { starts: counts, positions: pos, ambiguous: amb }
    }
}

impl Index {
    pub fn new(r: &SeqRecord) -> Index {
        let n = r.bases.len();
        let circular = r.circular;
        let im = dna::iupac_mask();
        let masks: Vec<u8> = r.bases.iter().map(|&b| im[b as usize]).collect();
        let windows = if circular { if n >= 4 { n } else { 0 } } else { n.saturating_sub(3) };
        // The base code: 0…3 for A, C, G, T; 4 — ambiguous; 5 — not a base (by table, without branching).
        const CODE: [u8; 16] = [5, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
        let code: Vec<u8> = masks.iter().map(|&m| CODE[(m & 15) as usize]).collect();
        let mut word = vec![-1i16; windows];
        let mut counts = vec![0u32; 257];
        let mut amb = vec![];
        for q in 0..windows {
            let (mut w, mut worst) = (0usize, 0u8);
            for k in 0..4 {
                let mut i = q + k; if i >= n { i -= n; }
                let c = code[i];
                worst = worst.max(c);
                w = w << 2 | (c & 3) as usize;
            }
            if worst < 4 { word[q] = w as i16; counts[w + 1] += 1; } else if worst == 4 { word[q] = -2; amb.push(q as u32); }
        }
        for w in 0..256 { counts[w + 1] += counts[w]; }
        let mut fill = counts.clone();
        let mut pos = vec![0u32; counts[256] as usize];
        for q in 0..windows {
            if word[q] >= 0 { let w = word[q] as usize; pos[fill[w] as usize] = q as u32; fill[w] += 1; }
        }
        Index { n, circular, masks, starts: counts, positions: pos, ambiguous: amb, six: None }
    }

    /// An index for many enzymes at once: six-base words in addition. For a site of six or more bases, the four-base
    /// index gives about 16 wasted checks per genuine place, the six-base index none; building the second index costs
    /// less than those checks do across hundreds of enzymes. The set of places is the same: every place where the site
    /// lies also comes up for checking through the six-base index (its word is among the site's words, or the window
    /// is in `ambiguous`), and the check of a place itself is unchanged. The order of the findings is set by the
    /// sorting in `sites_in`.
    pub fn for_many(r: &SeqRecord) -> Index {
        let mut ix = Index::new(r);
        const CODE: [u8; 16] = [5, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
        let code: Vec<u8> = ix.masks.iter().map(|&m| CODE[(m & 15) as usize]).collect();
        ix.six = Some(Words::new(&code, ix.n, ix.circular));
        ix
    }
}

pub fn sites(e: &Enzyme, r: &SeqRecord) -> Vec<EnzymeSite> { sites_in(e, &Index::new(r)) }

pub fn sites_in(e: &Enzyme, ix: &Index) -> Vec<EnzymeSite> {
    let n = ix.n;
    let len = e.site.len();
    if len < 4 || n < len { return vec![]; }
    let im = dna::iupac_mask();
    let forward: Vec<u8> = e.site.iter().map(|&b| im[b as usize]).collect();
    let reverse: Vec<u8> = dna::reverse_complement(&e.site).iter().map(|&b| im[b as usize]).collect();
    let cuts = e.cuts();
    let mut hits: Vec<(i64, i64)> = vec![];
    let seq = &ix.masks;
    let scan = |pattern: &[u8], strand: i64, hits: &mut Vec<(i64, i64)>| {
        // The window of the site with the fewest word variants: of six bases first (if the six-base index exists),
        // otherwise of four.
        let best_window = |k: usize| -> (usize, u32) {
            let (mut off, mut fewest) = (0usize, u32::MAX);
            for o in 0..=(len - k) {
                let variants: u32 = (0..k).map(|j| pattern[o + j].count_ones()).product();
                if variants < fewest { fewest = variants; off = o; }
            }
            (off, fewest)
        };
        let six = match &ix.six {
            Some(w) if len >= WORD6 => { let (o, v) = best_window(WORD6); if v <= SIX_MAX_VARIANTS { Some((w, o)) } else { None } }
            _ => None,
        };
        let (off, k) = match six { Some((_, o)) => (o, WORD6), None => (best_window(4).0, 4) };
        let check = |q: usize, hits: &mut Vec<(i64, i64)>| {
            let mut p = q as i64 - off as i64;
            if p < 0 { if !ix.circular { return; } p += n as i64; }
            let p = p as usize;
            if !ix.circular && p + len > n { return; }
            for k in 0..len {
                let mut i = p + k; if i >= n { i -= n; }
                let b = seq[i];
                if b == 0 || b & !pattern[k] != 0 { return; }
            }
            hits.push((p as i64, strand));
        };
        let mut words = vec![0usize];
        for j in 0..k {
            let m = pattern[off + j];
            let mut next = Vec::with_capacity(words.len() * 4);
            for &w in &words { for c in 0..4 { if m & (1 << c) != 0 { next.push(w << 2 | c); } } }
            words = next;
        }
        let (starts, positions, ambiguous) = match six {
            Some((w, _)) => (&w.starts, &w.positions, &w.ambiguous),
            None => (&ix.starts, &ix.positions, &ix.ambiguous),
        };
        for w in words { for t in starts[w]..starts[w + 1] { check(positions[t as usize] as usize, hits); } }
        for &q in ambiguous { check(q as usize, hits); }
    };
    let policy = crate::policy::get();
    scan(&forward, 1, &mut hits);
    if forward != reverse { scan(&reverse, -1, &mut hits); }
    hits.sort_by(|a, b| (a.0, b.1).cmp(&(b.0, a.1)));
    let mut out = Vec::with_capacity(hits.len());
    let (ni, li) = (n as i64, len as i64);
    for (p, strand) in hits {
        let mut pairs: Vec<CutPair> = cuts.iter().map(|&(top, bottom)| if strand > 0 { CutPair { top: p + top, bottom: p + bottom } }
            else { CutPair { top: p + li - bottom, bottom: p + li - top } }).collect();
        if !ix.circular {
            // The enzyme binds the site and cuts on the side where there is DNA: for a two-sided cutter (AlfI, BcgI,
            // BaeI and the like) close to the end of a linear molecule the outer cut falls outside the molecule while
            // the inner one remains. Such a site used to be lost entirely; Biopython reports the inner cut.
            pairs.retain(|c| c.top.min(c.bottom) >= 0 && c.top.max(c.bottom) <= ni);
            // The Biopython convention: a cut right at the end of a linear molecule separates nothing and is not
            // reported.
            if policy.terminal_site == crate::policy::TerminalSite::Hide {
                pairs.retain(|c| c.top.min(c.bottom) > 0 && c.top.max(c.bottom) < ni);
            }
            if pairs.is_empty() { continue; }
        }
        out.push(EnzymeSite { enzyme: e.name.clone(), position: p, strand, length: li, cuts: pairs });
    }
    out
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Summary { pub enzyme: Enzyme, pub sites: Vec<EnzymeSite> }

/// The sites of all the enzymes (the index is built once). The enzymes are processed in parallel.
pub fn analyze(r: &SeqRecord, enzymes: &[Enzyme]) -> Vec<Summary> {
    // The six-base index pays off when there are many enzymes (measured 2026-12-10, 587 enzymes, 500 kb, one thread,
    // including the building of the index: arm64 65 → 57 ms, x86-64 114 → 101 ms; the answer is byte-for-byte the
    // same).
    let ix = if enzymes.len() >= 16 { Index::for_many(r) } else { Index::new(r) };
    crate::par::map(enzymes, |e| Summary { enzyme: e.clone(), sites: sites_in(e, &ix) })
}

/// How many times the enzyme cuts the molecule: the distinct cut positions on the top strand.
pub fn cut_count(s: &Summary, n: i64, circular: bool) -> i64 {
    let mut tops: Vec<i64> = s.sites.iter().flat_map(|site| site.cuts.iter().map(move |c| if circular && n > 0 { c.top.rem_euclid(n) } else { c.top })).collect();
    if tops.len() <= 1 { return tops.len() as i64; }
    tops.sort_unstable();
    tops.dedup();
    tops.len() as i64
}

/// The fragments after digestion, from the longest to the shortest.
pub fn digest(r: &SeqRecord, sites: &[EnzymeSite]) -> Vec<Fragment> {
    let n = r.length();
    if n <= 0 { return vec![]; }
    struct Cut { top: i64, overhang: String, enzyme: String }
    let m = |x: i64| x.rem_euclid(n);
    let stretch = |a: i64, b: i64| -> String { (a..b).map(|i| r.bases[m(i) as usize] as char).collect() };
    let mut by_pos: BTreeMap<i64, Cut> = BTreeMap::new();
    for s in sites {
        for c in &s.cuts {
            let top = if r.circular { m(c.top) } else { c.top };
            if !(r.circular || (top > 0 && top < n)) { continue; }
            let end = if c.bottom > c.top { format!("5'-{}", stretch(c.top, c.bottom)) }
                else if c.bottom < c.top { format!("3'-{}", stretch(c.bottom, c.top)) } else { String::new() };
            by_pos.entry(top).or_insert(Cut { top, overhang: end, enzyme: s.enzyme.clone() });
        }
    }
    let cuts: Vec<Cut> = by_pos.into_values().collect();
    if cuts.is_empty() {
        return vec![Fragment { start: 0, end: n, length: n, left_enzyme: None, right_enzyme: None, left_overhang: String::new(), right_overhang: String::new() }];
    }
    let mut out = vec![];
    if r.circular {
        for (i, c) in cuts.iter().enumerate() {
            let next = &cuts[(i + 1) % cuts.len()];
            let length = if next.top > c.top { next.top - c.top } else { next.top - c.top + n };
            out.push(Fragment { start: c.top, end: next.top, length, left_enzyme: Some(c.enzyme.clone()), right_enzyme: Some(next.enzyme.clone()),
                left_overhang: c.overhang.clone(), right_overhang: next.overhang.clone() });
        }
    } else {
        let mut prev: Option<&Cut> = None;
        let tail = Cut { top: n, overhang: String::new(), enzyme: String::new() };
        for c in cuts.iter().chain(std::iter::once(&tail)) {
            let start = prev.map_or(0, |p| p.top);
            out.push(Fragment { start, end: c.top, length: c.top - start, left_enzyme: prev.map(|p| p.enzyme.clone()),
                right_enzyme: if c.top == n { None } else { Some(c.enzyme.clone()) },
                left_overhang: prev.map(|p| p.overhang.clone()).unwrap_or_default(), right_overhang: c.overhang.clone() });
            prev = Some(c);
        }
    }
    out.sort_by(|a, b| b.length.cmp(&a.length));
    out
}
