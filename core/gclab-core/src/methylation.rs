//! Blocking of restriction sites by methylation of the host strain (Dam, Dcm, EcoKI). The motifs come from
//! Marinus & Morris 1973, May & Hattman 1975, Kelleher 1991, Dryden 2001; the sensitivity from REBASE.
//!
//! The sensitivity to Dam, Dcm and EcoKI is taken from the REBASE table (`data/methylation.json`, 197 enzymes;
//! review, §4.10): for an enzyme it lists the placements of the methyl marks relative to the site (on which strand
//! and over which base of the site) and what the enzyme does with such a site — cuts, cuts more slowly, does not
//! cut. The placement of the marks in a site that was found is computed from the sequence itself and compared with
//! the table, so one and the same enzyme can behave differently in different contexts (TaqI, ClaI, XbaI: the mark
//! appears only with suitable neighbours). Enzymes that are not in the table are taken from the short `sensitivity`
//! list (BclI, ClaI, XbaI), and the rest are "unknown".

use crate::enzymes::{self, Enzyme, EnzymeSite};
use crate::model::{dna, SeqRecord};
use crate::motif;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Methylase { #[serde(rename = "Dam")] Dam, #[serde(rename = "Dcm")] Dcm, #[serde(rename = "EcoKI")] EcoKI }

impl Methylase {
    pub const ALL: [Methylase; 3] = [Methylase::Dam, Methylase::Dcm, Methylase::EcoKI];
    pub fn raw(&self) -> &'static str { match self { Methylase::Dam => "Dam", Methylase::Dcm => "Dcm", Methylase::EcoKI => "EcoKI" } }
    pub fn motif(&self) -> &'static [u8] { match self { Methylase::Dam => b"GATC", Methylase::Dcm => b"CCWGG", Methylase::EcoKI => b"AACNNNNNNGTGC" } }
    pub fn methylated_indices(&self) -> [i64; 2] { match self { Methylase::Dam => [1, 2], Methylase::Dcm => [1, 3], Methylase::EcoKI => [1, 10] } }
    pub fn modification(&self) -> &'static str { match self { Methylase::Dam | Methylase::EcoKI => "m6A", Methylase::Dcm => "m5C" } }
    pub fn deficient_genotype(&self) -> &'static str { match self { Methylase::Dam => "dam⁻", Methylase::Dcm => "dcm⁻", Methylase::EcoKI => "hsdM⁻ или hsdS⁻" } }
    pub fn example_strains(&self) -> &'static str {
        match self { Methylase::Dam | Methylase::Dcm => "GM2163, JM110 или NEB C2925 (dam⁻ dcm⁻)", Methylase::EcoKI => "DH10B/TOP10 (Δ(mrr-hsdRMS-mcrBC)) или HB101 (hsdS20)" }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum MethylationStatus {
    #[serde(rename = "блокирован")] Blocked,
    #[serde(rename = "не блокирован")] NotBlocked,
    #[serde(rename = "неизвестно")] Unknown,
    /// A methyl mark in the site slows the cutting down (REBASE: Impaired): it cuts, but more slowly than an
    /// unmethylated site. The same answer is given when REBASE's reports on one and the same placement of the mark
    /// range from "cuts" to "does not cut".
    #[serde(rename = "замедлен")] Impaired,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct MethylationCheck { pub enzyme: String, pub position: i64, pub strand: i64, pub status: MethylationStatus, pub overlapping: Vec<Methylase>, pub note: String, pub fix: Option<String> }

#[derive(Clone, Copy, PartialEq)]
enum Sens { Blocked, Insensitive, Impaired, Unknown, Conflicting }

/// What the enzyme does with the site at a given placement of the methyl marks (REBASE glossary: Cut, Impaired,
/// Blocked).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Deserialize)]
enum Report { Cut, Impaired, Blocked }

/// A row of the REBASE table: the site as it is drawn (lower-case letters are the bases this placement requires),
/// the marks (the index of the base of the site, zero-based, and the strand: +1 top, −1 bottom) and the answer.
#[derive(Clone, Debug, Deserialize)]
struct Context { site: String, marks: Vec<(i64, i64)>, status: Report }

type Table = BTreeMap<String, BTreeMap<String, Vec<Context>>>;

fn table() -> &'static Table {
    static T: OnceLock<Table> = OnceLock::new();
    T.get_or_init(|| {
        #[derive(Deserialize)]
        struct Raw { enzymes: Table }
        serde_json::from_str::<Raw>(include_str!("../data/methylation.json")).map(|r| r.enzymes).unwrap_or_default()
    })
}

/// The strand of a mark from the top-strand base: the methylase marks A (Dam, EcoKI) or C (Dcm); if the top strand
/// carries T or G at that place instead, the mark is on the bottom strand.
fn mark_strand(me: Methylase, top: u8) -> Option<i64> {
    match (me, top.to_ascii_uppercase()) {
        (Methylase::Dam, b'A') | (Methylase::EcoKI, b'A') | (Methylase::Dcm, b'C') => Some(1),
        (Methylase::Dam, b'T') | (Methylase::EcoKI, b'T') | (Methylase::Dcm, b'G') => Some(-1),
        _ => None,
    }
}

/// Whether a row of the table fits the site: the letters of the site (in its own orientation) are allowed by the
/// drawing, every mark of the drawing is present in the site, and the site's extra marks stand only where the drawing
/// left an N (REBASE draws a degenerate site with a single mark, for example CCNNNNNNNGG for Bsc4I, while the second
/// mark of the same CCWGG lies inside the N run).
fn fits(c: &Context, bases: &[u8], marks: &BTreeSet<(i64, i64)>) -> bool {
    let im = dna::iupac_mask();
    if c.site.len() != bases.len() { return false; }
    let letters_fit = c.site.bytes().zip(bases).all(|(d, &b)| {
        let allowed = if d.is_ascii_lowercase() { im[d.to_ascii_uppercase() as usize] } else { im[d as usize] };
        im[b as usize] != 0 && im[b as usize] & !allowed == 0 && im[b as usize].count_ones() == 1
    });
    letters_fit
        && c.marks.iter().all(|m| marks.contains(m))
        && marks.iter().all(|m| c.marks.contains(m) || c.site.as_bytes().get(m.0 as usize) == Some(&b'N'))
}

/// The answer of the REBASE table for one methylase in one site; None — the table has no entry for this enzyme and
/// this methylase.
fn rebase(site: &EnzymeSite, r: &SeqRecord, me: Methylase, positions: &BTreeSet<i64>) -> Option<Sens> {
    let rows = table().get(&site.enzyme)?.get(me.raw())?;
    let n = r.length();
    let len = site.length;
    // The bases and marks in the site's own orientation: on the reverse strand the index k is counted from the right
    // edge, and the strands swap places.
    let mut bases = Vec::with_capacity(len as usize);
    let mut marks = BTreeSet::new();
    for k in 0..len {
        let at = (site.position + k).rem_euclid(n);
        let top = r.bases[at as usize];
        if site.strand > 0 { bases.push(top.to_ascii_uppercase()); } else { bases.insert(0, dna::complement(top).to_ascii_uppercase()); }
        if positions.contains(&at) {
            let Some(strand) = mark_strand(me, top) else { continue };
            marks.insert(if site.strand > 0 { (k, strand) } else { (len - 1 - k, -strand) });
        }
    }
    let mut reports = BTreeSet::new();
    let mut look = |bases: &[u8], marks: &BTreeSet<(i64, i64)>| for c in rows { if fits(c, bases, marks) { reports.insert(c.status); } };
    look(&bases, &marks);
    // REBASE draws a palindromic site in one of the two equivalent orientations: the mirrored one is checked too.
    if enzymes::named(&site.enzyme).is_some_and(|e| e.palindromic()) {
        let mirrored: BTreeSet<(i64, i64)> = marks.iter().map(|&(k, s)| (len - 1 - k, -s)).collect();
        look(&dna::reverse_complement(&bases), &mirrored);
    }
    let blocked = reports.contains(&Report::Blocked);
    let other = reports.contains(&Report::Cut) || reports.contains(&Report::Impaired);
    Some(match (blocked, other) {
        (true, true) => Sens::Conflicting,
        (true, false) => Sens::Blocked,
        (false, true) => if reports.contains(&Report::Impaired) { Sens::Impaired } else { Sens::Insensitive },
        (false, false) => Sens::Unknown,
    })
}

/// The former short list: for the enzymes and the placements that are not in the REBASE table (of this list, only
/// BclI is missing from it), and the former entries that agree with it.
fn sensitivity(enzyme: &str, m: Methylase) -> Sens {
    match (enzyme, m) {
        ("MboI", Methylase::Dam) | ("DpnII", Methylase::Dam) | ("BclI", Methylase::Dam) | ("ClaI", Methylase::Dam) | ("XbaI", Methylase::Dam) => Sens::Blocked,
        ("Sau3AI", Methylase::Dam) | ("BamHI", Methylase::Dam) => Sens::Insensitive,
        ("EcoRII", Methylase::Dcm) => Sens::Blocked,
        ("BstNI", Methylase::Dcm) | ("MvaI", Methylase::Dcm) => Sens::Insensitive,
        _ => Sens::Unknown,
    }
}

pub type Marks = Vec<(Methylase, BTreeSet<i64>)>;

pub fn methylated_positions(r: &SeqRecord) -> Marks {
    let n = r.length();
    if n <= 0 { return vec![]; }
    Methylase::ALL.iter().map(|&me| {
        let m = me.motif().len() as i64;
        let mut set = BTreeSet::new();
        if n >= m {
            for h in motif::find(me.motif(), r, 0, true) {
                for idx in me.methylated_indices() {
                    let off = if h.strand > 0 { idx } else { m - 1 - idx };
                    set.insert((h.start + off) % n);
                }
            }
        }
        (me, set)
    }).collect()
}

pub fn check(site: &EnzymeSite, r: &SeqRecord, marks: &Marks) -> MethylationCheck {
    let n = r.length();
    let mut overlap = vec![];
    if n > 0 && site.length > 0 {
        for me in Methylase::ALL {
            let Some((_, set)) = marks.iter().find(|x| x.0 == me) else { continue };
            if set.is_empty() { continue; }
            if (0..site.length).any(|k| set.contains(&((site.position + k) % n))) { overlap.push(me); }
        }
    }
    let (mut blockers, mut slowers, mut unknowns, mut conflicts) = (vec![], vec![], vec![], vec![]);
    for &me in &overlap {
        let from_rebase = marks.iter().find(|x| x.0 == me).and_then(|(_, set)| rebase(site, r, me, set));
        // The enzyme is in the table, but that placement of the marks is not — the former list is used, if the enzyme
        // is in it.
        let sens = match from_rebase { Some(Sens::Unknown) | None => sensitivity(&site.enzyme, me), Some(x) => x };
        match sens {
            Sens::Blocked => blockers.push(me),
            Sens::Impaired => slowers.push(me),
            Sens::Insensitive => {}
            Sens::Unknown => unknowns.push(me),
            Sens::Conflicting => conflicts.push(me),
        }
    }
    let list = |ms: &[Methylase]| ms.iter().map(|m| format!("{} ({}, {})", m.raw(), String::from_utf8_lossy(m.motif()), m.modification())).collect::<Vec<_>>().join(", ");
    let fix_text = |ms: &[Methylase]| format!("возьмите штамм без метилазы — {}", ms.iter().map(|m| format!("{}: {}", m.deficient_genotype(), m.example_strains())).collect::<Vec<_>>().join("; "));
    // Whether the enzyme is in the table for this methylase: in that case "unknown" means that it is precisely this
    // placement of the mark that is missing.
    let listed = |m: &Methylase| table().get(&site.enzyme).is_some_and(|t| t.contains_key(m.raw()));
    let weakened: Vec<Methylase> = overlap.iter().copied().filter(|m| slowers.contains(m) || conflicts.contains(m)).collect();
    let (status, note, fix) = if !blockers.is_empty() {
        (MethylationStatus::Blocked, format!("Сайт {} перекрыт метилированием хозяина — {}. Плазмида из обычного штамма E. coli этим сайтом не режется. Чтобы разрезать, {}.", site.enzyme, list(&blockers), fix_text(&blockers)), Some(fix_text(&blockers)))
    } else if overlap.is_empty() {
        (MethylationStatus::NotBlocked, format!("В этом сайте {} нет метилирования хозяина — режется.", site.enzyme), None)
    } else if !unknowns.is_empty() {
        // The methylase is named in the reason only when there is more than one of them in the site.
        let whose = |ms: &[Methylase]| if overlap.len() > 1 { format!("для {} ", list(ms)) } else { String::new() };
        let (known, absent): (Vec<Methylase>, Vec<Methylase>) = unknowns.iter().copied().partition(listed);
        let mut why = vec![];
        if !known.is_empty() { why.push(format!("{}чувствительность фермента не установлена: в таблице GCLab по REBASE фермент есть, но сообщений о таком расположении метки в сайте нет", whose(&known))); }
        if !absent.is_empty() { why.push(format!("{}чувствительность фермента не установлена: в таблице GCLab по REBASE такого фермента нет", whose(&absent))); }
        (MethylationStatus::Unknown, format!("Метилирование хозяина — {} — перекрывает сайт {}; {}. Результат неизвестен: проверьте экспериментально либо {}.", list(&unknowns), site.enzyme, why.join("; "), fix_text(&unknowns)), Some(fix_text(&unknowns)))
    } else if !conflicts.is_empty() {
        // REBASE's reports on one and the same placement of the mark range from "cuts" to "does not cut" (BspHI with
        // GATC on the right): the answer is the middle of that range, Impaired, and the disagreement is named
        // in the note.
        (MethylationStatus::Impaired, format!("Метилирование хозяина — {} — перекрывает сайт {}; сообщения REBASE о таком расположении метки расходятся: от «режет» до «не режет». Считайте разрезание ненадёжным: дайте больше фермента и времени и проверьте, что разрезание полное, либо {}.", list(&weakened), site.enzyme, fix_text(&weakened)), Some(fix_text(&weakened)))
    } else if !slowers.is_empty() {
        (MethylationStatus::Impaired, format!("Метилирование хозяина — {} — перекрывает сайт {}; по REBASE фермент такой сайт режет, но медленнее. Дайте больше фермента или времени либо {}.", list(&slowers), site.enzyme, fix_text(&slowers)), Some(fix_text(&slowers)))
    } else {
        (MethylationStatus::NotBlocked, format!("Метилирование хозяина — {} — перекрывает сайт {}, но фермент к нему нечувствителен и режет.", list(&overlap), site.enzyme), None)
    };
    MethylationCheck { enzyme: site.enzyme.clone(), position: site.position, strand: site.strand, status, overlapping: overlap, note, fix }
}

pub fn analyze(r: &SeqRecord, list: &[Enzyme]) -> Vec<MethylationCheck> {
    let marks = methylated_positions(r);
    let mut out = vec![];
    for s in enzymes::analyze(r, list) {
        if s.enzyme.methylation_dependent() { continue; }
        for site in &s.sites { let c = check(site, r, &marks); if !c.overlapping.is_empty() { out.push(c); } }
    }
    out
}
