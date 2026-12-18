//! Choosing a pair of enzymes for cloning an insert into a vector: cutting and the ends come from
//! assembly::digest, end compatibility only from assembly::ligation.

use crate::assembly::{self, AssemblyPart, DnaEnd, EndKind};
use crate::enzymes::{self, Enzyme};
use crate::model::{new_id, SeqRecord};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct SeqRegion { pub start: i64, pub end: i64 }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Orientation { #[serde(rename = "forward")] Forward, #[serde(rename = "reverse")] Reverse }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Issue {
    #[serde(rename = "vectorSelfLigation")] VectorSelfLigation {},
    #[serde(rename = "bluntEnd")] BluntEnd {},
    #[serde(rename = "ambiguousOrientation")] AmbiguousOrientation {},
    #[serde(rename = "insertNeedsTails")] InsertNeedsTails {},
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Candidate {
    pub id: String, pub upstream_enzyme: String, pub downstream_enzyme: String, pub upstream_end: DnaEnd, pub downstream_end: DnaEnd,
    pub orientations: Vec<Orientation>, pub insert_needs_tails: bool, pub vector_self_ligates: bool, pub issues: Vec<Issue>, pub penalty: i64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Request { pub vector: SeqRecord, pub vector_target: SeqRegion, pub insert: SeqRecord, pub insert_core: SeqRegion, pub enzymes: Vec<Enzyme>, pub allow_single_enzyme: bool }

fn vector_cuts(e: &Enzyme, r: &SeqRecord) -> Vec<i64> {
    let n = r.length();
    let mut tops: HashSet<i64> = HashSet::new();
    for s in enzymes::sites(e, r) { for c in &s.cuts {
        let t = if r.circular { c.top.rem_euclid(n) } else { c.top };
        if r.circular || (t > 0 && t < n) { tops.insert(t); }
    } }
    tops.into_iter().collect()
}

fn within(region: &SeqRegion, p: i64, n: i64, circular: bool, strict: bool) -> bool {
    if circular && region.start > region.end {
        let l = (region.end - region.start + n) % n;
        let q = (p - region.start + n) % n;
        return if strict { q > 0 && q < l } else { q >= 0 && q <= l };
    }
    if strict { region.start < p && p < region.end } else { region.start <= p && p <= region.end }
}

fn cuts_inside(e: &Enzyme, r: &SeqRecord, region: &SeqRegion) -> bool {
    let n = r.length();
    enzymes::sites(e, r).iter().any(|s| s.cuts.iter().any(|c| within(region, if r.circular { c.top.rem_euclid(n) } else { c.top }, n, r.circular, true)))
}

fn contains(hay: &[u8], needle: &[u8]) -> bool { !needle.is_empty() && needle.len() <= hay.len() && hay.windows(needle.len()).any(|w| w == needle) }

fn fits(part: &AssemblyPart, up: &DnaEnd, down: &DnaEnd) -> Vec<Orientation> {
    let mut out = vec![];
    if assembly::ligation(up, &part.left).is_some() && assembly::ligation(&part.right, down).is_some() { out.push(Orientation::Forward); }
    let f = part.flipped();
    if assembly::ligation(up, &f.left).is_some() && assembly::ligation(&f.right, down).is_some() { out.push(Orientation::Reverse); }
    out
}

fn insert_part(ins: &SeqRecord, core: &[u8], list: &[Enzyme], up: &DnaEnd, down: &DnaEnd) -> (AssemblyPart, bool) {
    for p in assembly::digest(ins, list) {
        if contains(&p.record.bases, core) && !fits(&p, up, down).is_empty() { return (p, false); }
    }
    let mut rec = SeqRecord::default();
    rec.name = ins.name.clone(); rec.bases = core.to_vec();
    (AssemblyPart::new(&ins.name, &rec, up.clone(), down.clone(), Some(&ins.name)), true)
}

fn evaluate(list: &[Enzyme], vec: &SeqRecord, ins: &SeqRecord, core: &[u8]) -> Option<Candidate> {
    let parts = assembly::digest(vec, list);
    let mut backbone: Option<&AssemblyPart> = None;
    for p in &parts { if backbone.map_or(true, |b| b.record.length() < p.record.length()) { backbone = Some(p); } }
    let backbone = backbone?;
    if backbone.left.enzyme.is_none() || backbone.right.enzyme.is_none() { return None; }
    if list.len() == 2 {
        let ends: HashSet<&String> = [&backbone.left.enzyme, &backbone.right.enzyme].iter().filter_map(|e| e.as_ref()).collect();
        let names: HashSet<&String> = list.iter().map(|e| &e.name).collect();
        if ends != names { return None; }
    }
    let (up, down) = (backbone.right.clone(), backbone.left.clone());
    let (part, tails) = insert_part(ins, core, list, &up, &down);
    let orientations = fits(&part, &up, &down);
    if orientations.is_empty() { return None; }
    let self_lig = assembly::ligation(&up, &down).is_some();
    let blunt = up.kind == EndKind::Blunt || down.kind == EndKind::Blunt;
    let (mut issues, mut penalty) = (vec![], 0i64);
    if self_lig { issues.push(Issue::VectorSelfLigation {}); penalty += 100; }
    if blunt { issues.push(Issue::BluntEnd {}); penalty += 40; }
    if orientations.len() > 1 { issues.push(Issue::AmbiguousOrientation {}); penalty += 30; }
    if tails { issues.push(Issue::InsertNeedsTails {}); penalty += 10; }
    Some(Candidate { id: new_id(), upstream_enzyme: up.enzyme.clone().unwrap_or_default(), downstream_enzyme: down.enzyme.clone().unwrap_or_default(),
        upstream_end: up, downstream_end: down, orientations, insert_needs_tails: tails, vector_self_ligates: self_lig, issues, penalty })
}

pub fn candidates(rq: &Request) -> Vec<Candidate> {
    let (vec, ins) = (&rq.vector, &rq.insert);
    let vn = vec.length();
    if vn <= 0 || ins.length() <= 0 { return vec![]; }
    let mut usable: Vec<Enzyme> = rq.enzymes.iter().filter(|e| !e.methylation_dependent()).filter(|e| {
        let cuts = vector_cuts(e, vec);
        cuts.len() == 1 && within(&rq.vector_target, cuts[0], vn, vec.circular, false)
    }).filter(|e| !cuts_inside(e, ins, &rq.insert_core)).cloned().collect();
    usable.sort_by(|a, b| a.name.cmp(&b.name));
    let core = ins.slice(rq.insert_core.start, rq.insert_core.end);
    let mut combos: Vec<Vec<Enzyme>> = vec![];
    for i in 0..usable.len() { for j in i + 1..usable.len() { combos.push(vec![usable[i].clone(), usable[j].clone()]); } }
    if rq.allow_single_enzyme { for e in &usable { combos.push(vec![e.clone()]); } }
    // The combinations are independent — they are evaluated in parallel; the order of the result is preserved.
    let mut out: Vec<Candidate> = crate::par::map(&combos, |c| evaluate(c, vec, ins, &core)).into_iter().flatten().collect();
    out.sort_by(|a, b| (a.penalty, &a.upstream_enzyme, &a.downstream_enzyme).cmp(&(b.penalty, &b.upstream_enzyme, &b.downstream_enzyme)));
    out
}
