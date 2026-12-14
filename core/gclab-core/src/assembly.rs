//! In silico assembly of constructs: restriction and ligation, Golden Gate, overlap assembly (Gibson).

use crate::enzymes::{self, Enzyme};
use crate::model::{dna, new_id, SeqRecord, SeqSegment};
use crate::num::format as nf;
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum EndKind { #[default] #[serde(rename = "тупой")] Blunt, #[serde(rename = "5'")] Five, #[serde(rename = "3'")] Three }
impl EndKind { pub fn raw(&self) -> &'static str { match self { EndKind::Blunt => "тупой", EndKind::Five => "5'", EndKind::Three => "3'" } } }

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub struct DnaEnd { pub kind: EndKind, pub overhang: Vec<u8>, #[serde(default)] pub enzyme: Option<String> }
impl DnaEnd {
    pub fn flipped(&self) -> DnaEnd { DnaEnd { kind: self.kind, overhang: dna::reverse_complement(&self.overhang), enzyme: self.enzyme.clone() } }
    pub fn text(&self) -> String { if self.kind == EndKind::Blunt { "тупой".into() } else { format!("{}-{}", self.kind.raw(), String::from_utf8_lossy(&self.overhang)) } }
    pub fn palindromic(&self) -> bool { self.kind != EndKind::Blunt && dna::reverse_complement(&self.overhang) == self.overhang }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AssemblyPart {
    #[serde(default = "new_id")] pub id: String,
    pub name: String,
    pub source: String,
    pub record: SeqRecord,
    pub left: DnaEnd,
    pub right: DnaEnd,
}
impl AssemblyPart {
    pub fn new(name: &str, record: &SeqRecord, left: DnaEnd, right: DnaEnd, source: Option<&str>) -> AssemblyPart {
        let mut r = record.clone(); r.circular = false;
        AssemblyPart { id: new_id(), name: name.into(), source: source.unwrap_or(name).into(), record: r, left, right }
    }
    pub fn flipped(&self) -> AssemblyPart {
        let mut p = self.clone();
        p.record = self.record.reverse_complemented();
        p.left = self.right.flipped(); p.right = self.left.flipped();
        p
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Step { pub name: String, pub source: String, pub flipped: bool, pub start: i64, pub length: i64 }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum JunctionKind { #[serde(rename = "липкие концы")] Sticky, #[serde(rename = "тупые концы")] Blunt, #[serde(rename = "перекрытие")] Overlap }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Junction {
    pub position: i64, pub shared: Vec<u8>, pub boundary: i64, pub kind: JunctionKind, pub overhang: Option<EndKind>, pub tm: Option<f64>,
    pub left: String, pub right: String,
}
impl Junction { pub fn palindromic(&self) -> bool { self.kind == JunctionKind::Sticky && !self.shared.is_empty() && dna::reverse_complement(&self.shared) == self.shared } }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AssemblyProduct {
    #[serde(default = "new_id")] pub id: String,
    pub record: SeqRecord,
    pub order: Vec<Step>,
    pub junctions: Vec<Junction>,
    pub warnings: Vec<String>,
    #[serde(default)] pub left_end: Option<DnaEnd>,
    #[serde(default)] pub right_end: Option<DnaEnd>,
}

/// The linear stretch [start, start + count) with its features; features that extend past the stretch are trimmed
/// and marked.
pub fn piece(r: &SeqRecord, start: i64, count: i64) -> SeqRecord {
    let n = r.length();
    let mut out = SeqRecord::default();
    out.name = r.name.clone(); out.molecule = r.molecule.clone(); out.division = r.division.clone();
    if n <= 0 || count <= 0 { return out; }
    out.bases = (0..count).map(|k| r.bases[((start + k) % n) as usize]).collect();
    for f in &r.features {
        if f.kind == "source" { continue; }
        let mut segments = vec![];
        let mut cut = false;
        for s in &f.segments {
            let mut kept = false;
            let shifts: &[i64] = if r.circular { &[0, n, -n] } else { &[0] };
            for &shift in shifts {
                let (a, b) = (s.start - start + shift, s.end - start + shift);
                let (lo, hi) = (a.max(0), b.min(count));
                if lo >= hi { continue; }
                if lo > a || hi < b { cut = true; }
                segments.push(SeqSegment::new(lo, hi, s.strand)); kept = true;
            }
            if !kept { cut = true; }
        }
        if segments.is_empty() { continue; }
        let mut g = f.clone();
        g.id = new_id(); g.segments = segments;
        if cut { g.partial_start = true; g.partial_end = true; g.set_qualifier("translation", None); }
        out.features.push(g);
    }
    out
}

fn joined(a: &SeqRecord, other: &SeqRecord, overlap: i64) -> SeqRecord {
    let mut r = a.clone();
    let shift = a.length() - overlap;
    r.bases.extend_from_slice(&other.bases[(overlap.max(0) as usize).min(other.bases.len())..]);
    for f in &other.features {
        let mut g = f.clone();
        g.id = new_id();
        g.segments = f.segments.iter().map(|s| SeqSegment::new(s.start + shift, s.end + shift, s.strand)).collect();
        r.features.push(g);
    }
    r
}

/// Digesting a molecule with a set of enzymes: the parts with the ends as they come out physically.
///
/// A cut is a pair of positions (top strand, bottom strand); between neighbouring cuts a duplex of length
/// `next.bottom − current.top` remains. If the ranges of two cuts overlap, this duplex is negative: the material
/// between them is single-stranded fragments, they come apart at 37 °C, and no part is formed between such cuts
/// (pydna refuses to cut on such inputs: "Cuts by … overlap", "Molecule is internally split"). Overlapping cuts are
/// therefore collected into a group: outwards from the group its outermost positions on each strand are what count,
/// and everything between them is lost as fragments. For ordinary, non-overlapping cuts a group is a single cut, and
/// the answer is as before.
pub fn digest(r: &SeqRecord, list: &[Enzyme]) -> Vec<AssemblyPart> {
    let n = r.length();
    if n <= 0 { return vec![]; }
    #[derive(Clone)]
    struct Cut { top: i64, bottom: i64, enzyme: String }
    let low = |c: &Cut| c.top.min(c.bottom);
    let high = |c: &Cut| c.top.max(c.bottom);
    let mut found: BTreeMap<(i64, i64), Cut> = BTreeMap::new();
    for e in list {
        for site in enzymes::sites(e, r) {
            for c in &site.cuts {
                let (mut top, mut bottom) = (c.top, c.bottom);
                if r.circular {
                    let m = top.min(bottom);
                    let shift = m.rem_euclid(n) - m;
                    top += shift; bottom += shift;
                } else if top.min(bottom) <= 0 || top.max(bottom) >= n { continue; }
                found.entry((top, bottom)).or_insert(Cut { top, bottom, enzyme: e.name.clone() });
            }
        }
    }
    let mut cuts: Vec<Cut> = found.into_values().collect();
    if cuts.is_empty() && r.circular { return vec![]; }
    cuts.sort_by_key(|c| (low(c), high(c)));

    // Groups of overlapping cuts. On a circle a group may run across the coordinate origin: the first group is then
    // moved one turn forward (coordinates +n) and the list is re-sorted, until no group runs across the origin.
    let group_of = |cuts: &[Cut]| -> Vec<(usize, usize)> {
        let mut out: Vec<(usize, usize)> = vec![];
        let mut edge = i64::MIN;
        for (i, c) in cuts.iter().enumerate() {
            match out.last_mut() {
                Some(g) if low(c) < edge => { g.1 = i + 1; }
                _ => out.push((i, i + 1)),
            }
            edge = edge.max(high(c));
        }
        out
    };
    let mut groups = group_of(&cuts);
    if r.circular {
        for _ in 0..groups.len() {
            if groups.len() < 2 { break; }
            let first_low = low(&cuts[groups[0].0]) + n;
            let last_high = (groups[groups.len() - 1].0..groups[groups.len() - 1].1).map(|k| high(&cuts[k])).max().unwrap();
            if first_low >= last_high { break; }
            let (a, b) = groups[0];
            for c in &mut cuts[a..b] { c.top += n; c.bottom += n; }
            cuts.sort_by_key(|c| (low(c), high(c)));
            groups = group_of(&cuts);
        }
    }

    // The outward positions of a group: to the right the largest positions on each strand, to the left the smallest.
    struct Eff { in_top: i64, in_bottom: i64, out_top: i64, out_bottom: i64, enzyme: String }
    let effs: Vec<Eff> = groups.iter().map(|&(a, b)| {
        let g = &cuts[a..b];
        let mut names: Vec<&str> = vec![];
        for c in g { if !names.contains(&c.enzyme.as_str()) { names.push(&c.enzyme); } }
        Eff {
            in_top: g.iter().map(|c| c.top).min().unwrap(), in_bottom: g.iter().map(|c| c.bottom).min().unwrap(),
            out_top: g.iter().map(|c| c.top).max().unwrap(), out_bottom: g.iter().map(|c| c.bottom).max().unwrap(),
            enzyme: names.join(" + "),
        }
    }).collect();

    let kind = |top: i64, bottom: i64| if top < bottom { EndKind::Five } else if top > bottom { EndKind::Three } else { EndKind::Blunt };
    let overhang = |top: i64, bottom: i64| (top.min(bottom)..top.max(bottom)).map(|i| r.bases[i.rem_euclid(n) as usize]).collect();
    let end_in = |e: &Eff| DnaEnd { kind: kind(e.in_top, e.in_bottom), overhang: overhang(e.in_top, e.in_bottom), enzyme: Some(e.enzyme.clone()) };
    let end_out = |e: &Eff| DnaEnd { kind: kind(e.out_top, e.out_bottom), overhang: overhang(e.out_top, e.out_bottom), enzyme: Some(e.enzyme.clone()) };
    let in_high = |e: &Eff| e.in_top.max(e.in_bottom);
    let out_low = |e: &Eff| e.out_top.min(e.out_bottom);
    let part = |start: i64, count: i64, left: DnaEnd, right: DnaEnd, index: usize| {
        let mut rec = piece(r, start.rem_euclid(n), count);
        rec.name = r.name.clone();
        AssemblyPart::new(&format!("{} · {}", r.name, index), &rec, left, right, Some(&r.name))
    };
    if r.circular {
        if effs.is_empty() { return vec![]; }
        return effs.iter().enumerate().map(|(i, e)| {
            let next = &effs[(i + 1) % effs.len()];
            // The last part adds the turn: its next cut is the first one around the circle.
            let mut count = in_high(next) - out_low(e);
            if i + 1 == effs.len() { count += n; }
            part(out_low(e), count, end_out(e), end_in(next), i + 1)
        }).collect();
    }
    let mut out = vec![];
    let (mut start, mut left) = (0i64, DnaEnd::default());
    for (i, e) in effs.iter().enumerate() {
        out.push(part(start, in_high(e) - start, left.clone(), end_in(e), i + 1));
        start = out_low(e); left = end_out(e);
    }
    out.push(part(start, n - start, left, DnaEnd::default(), effs.len() + 1));
    out
}

pub fn ligation(a: &DnaEnd, b: &DnaEnd) -> Option<i64> { if a.kind == b.kind && a.overhang == b.overhang { Some(a.overhang.len() as i64) } else { None } }

type Join<'a> = dyn Fn(&AssemblyPart, &AssemblyPart) -> Option<(i64, Option<EndKind>, Option<f64>)> + 'a;

fn ligation_join(a: &AssemblyPart, b: &AssemblyPart) -> Option<(i64, Option<EndKind>, Option<f64>)> { ligation(&a.right, &b.left).map(|k| (k, Some(a.right.kind), None)) }

pub fn ligate(parts: &[AssemblyPart]) -> Vec<AssemblyProduct> { assemble(parts, true, &ligation_join) }
pub fn clone_by_ligation(parts: &[AssemblyPart]) -> Vec<AssemblyProduct> { clone_internal(parts, &ligation_join) }

/// Overlap assembly (Gibson): one reaction takes all fragments with compatible overlaps (Gibson et al. 2009), not one
/// per source — two amplicons from one template both go in (acceptance set, §4.11: it was 0 of 30). As in Golden Gate:
/// fragments are told apart by number, each goes in at most once, each source contributes at least one. If no
/// circles come out of the mixture, the answer is as before: one fragment per source, circles or chains.
pub fn clone_by_overlap(parts: &[AssemblyPart], min_overlap: i64, max_overlap: i64, c: &TmConditions) -> Vec<AssemblyProduct> {
    let j = |a: &AssemblyPart, b: &AssemblyPart| overlap_join(a, b, min_overlap, max_overlap, c);
    let mut sources: Vec<&str> = vec![];
    let owner: Vec<usize> = parts.iter().map(|p| match sources.iter().position(|s| *s == p.source) {
        Some(k) => k,
        None => { sources.push(&p.source); sources.len() - 1 }
    }).collect();
    let mut products = if parts.len() <= GOLDEN_GATE_POOL { pool_circles(parts, &owner, sources.len(), &j) } else { vec![] };
    if products.is_empty() { products = clone_internal(parts, &j); }
    for p in &mut products { let w = overlap_warnings(p); p.warnings.extend(w); }
    products
}

fn clone_internal(parts: &[AssemblyPart], join: &Join) -> Vec<AssemblyProduct> {
    let mut order: Vec<String> = vec![];
    let mut groups: std::collections::HashMap<String, Vec<AssemblyPart>> = std::collections::HashMap::new();
    for p in parts {
        if !groups.contains_key(&p.source) { order.push(p.source.clone()); }
        groups.entry(p.source.clone()).or_default().push(p.clone());
    }
    if order.len() <= 1 { return assemble(parts, true, join); }
    let mut out: Vec<AssemblyProduct> = vec![];
    let mut seen: HashSet<Vec<u8>> = HashSet::new();
    let mut budget = 20_000i64;
    fn choose(index: usize, picked: &mut Vec<AssemblyPart>, order: &[String], groups: &std::collections::HashMap<String, Vec<AssemblyPart>>,
              budget: &mut i64, join: &Join, seen: &mut HashSet<Vec<u8>>, out: &mut Vec<AssemblyProduct>) {
        if *budget <= 0 { return; }
        if index >= order.len() {
            *budget -= 1;
            for p in assemble(picked, true, join) {
                if seen.insert(canonical(&p.record.bases, p.record.circular)) { out.push(p); }
            }
            return;
        }
        for p in groups.get(&order[index]).map(|v| v.as_slice()).unwrap_or(&[]) {
            picked.push(p.clone());
            choose(index + 1, picked, order, groups, budget, join, seen, out);
            picked.pop();
        }
    }
    choose(0, &mut vec![], &order, &groups, &mut budget, join, &mut seen, &mut out);
    let circles: Vec<AssemblyProduct> = out.iter().filter(|p| p.record.circular).cloned().collect();
    let mut list = if circles.is_empty() { out } else { circles };
    list.sort_by(|a, b| b.record.length().cmp(&a.record.length()));
    list.truncate(30);
    list
}

/// The enzyme can still cut this part: the recognition sequence lies entirely within the duplex (it does not reach
/// into the single-stranded overhangs — the enzyme binds only double-stranded DNA) and at least one cut passes inside
/// the duplex rather than running into its edge. The earlier check looked for the site across the whole record of the
/// part together with the overhangs and discarded usable fragments: in the part `AGGTCTCAGTGC` (12 nt) the BsaI "site"
/// lies in the AGGT overhang and its cut (8/12) falls at the very end — such a part is not cut and must take part in
/// the assembly.
fn recuttable(p: &AssemblyPart, enzyme: &Enzyme) -> bool {
    let n = p.record.length();
    let lo = p.left.overhang.len() as i64;
    let hi = n - p.right.overhang.len() as i64;
    if hi <= lo { return false; }
    enzymes::sites(enzyme, &p.record).iter().any(|s| {
        s.position >= lo && s.position + s.length <= hi
            && s.cuts.iter().any(|c| c.top.min(c.bottom) > lo && c.top.max(c.bottom) < hi)
    })
}

/// Golden Gate: the reaction takes all fragments without sites of the enzyme from all input molecules (Engler et al.
/// 2008), not one per molecule — a donor with two cassettes gives both fragments (review, §4.11). The product is a
/// circle to which every input molecule contributed at least one fragment; each fragment goes in at most once.
pub fn golden_gate(inputs: &[SeqRecord], enzyme: &Enzyme) -> (Vec<AssemblyProduct>, Vec<String>) {
    let mut notes = vec![];
    let mut pool: Vec<AssemblyPart> = vec![];
    let mut owner: Vec<usize> = vec![];
    let mut missing = false;
    for (k, r) in inputs.iter().enumerate() {
        let pieces = digest(r, std::slice::from_ref(enzyme));
        let usable: Vec<AssemblyPart> = pieces.iter().filter(|p| p.left.enzyme.is_some() && p.right.enzyme.is_some()
            && p.left.kind != EndKind::Blunt && p.right.kind != EndKind::Blunt && !recuttable(p, enzyme)).cloned().collect();
        if usable.is_empty() {
            missing = true;
            notes.push(if pieces.len() < 2 && r.circular { format!("{}: нет двух сайтов {}", r.name, enzyme.name) }
                else { format!("{}: нет фрагмента без сайтов {} с двумя липкими концами", r.name, enzyme.name) });
        }
        // Several fragments of the same molecule are told apart in the product by number.
        let several = usable.len() > 1;
        for (i, mut p) in usable.into_iter().enumerate() {
            p.name = if several { format!("{} ({})", r.name, i + 1) } else { r.name.clone() };
            pool.push(p);
            owner.push(k);
        }
    }
    if inputs.is_empty() || missing { return (vec![], notes); }
    if pool.len() > GOLDEN_GATE_POOL {
        notes.push(format!("фрагментов без сайтов {} — больше {}: столько вариантов сборки не перебрать", pool.len(), GOLDEN_GATE_POOL));
        return (vec![], notes);
    }
    let mut products = pool_circles(&pool, &owner, inputs.len(), &ligation_join);
    // A circle with a site of the enzyme is cut again in the same reaction, so when there is a circle without sites
    // among the assembled ones, the rest are intermediate states and are not reported as products. If there is no
    // such circle (the site lies inside the insert itself), all assembled circles are reported.
    if products.iter().any(|p| enzymes::sites(enzyme, &p.record).is_empty()) {
        products.retain(|p| enzymes::sites(enzyme, &p.record).is_empty());
    }
    if products.is_empty() { notes.push("фрагменты без сайтов есть, но их выступы не складываются в кольцо".into()); }
    (products, notes)
}

/// The limit on fragments in one Golden Gate or overlap-assembly reaction for the enumeration of circles.
pub const GOLDEN_GATE_POOL: usize = 24;

/// Circles from the fragments of the mixture: each fragment at most once, at least one from each of the `inputs`
/// molecules. The chains are enumerated over the junctions `join` (sticky ends or overlaps) with a limit on the
/// number of steps; identical circles (a shift, the other strand) count as one.
fn pool_circles(pool: &[AssemblyPart], owner: &[usize], inputs: usize, join: &Join) -> Vec<AssemblyProduct> {
    let flipped: Vec<AssemblyPart> = pool.iter().map(|p| p.flipped()).collect();
    struct Search<'a> { pool: &'a [AssemblyPart], flipped: &'a [AssemblyPart], owner: &'a [usize], inputs: usize, budget: i64,
                        used: Vec<bool>, circles: Vec<(Vec<Link>, (i64, Option<EndKind>, Option<f64>))>, join: &'a Join<'a> }
    fn extend(s: &mut Search, chain: &mut Vec<Link>, first: usize) {
        if s.budget <= 0 || s.circles.len() >= 200 { return; }
        s.budget -= 1;
        // The circle closes if the end of the chain joins its beginning and all molecules are represented.
        if let Some(c) = (s.join)(&chain[chain.len() - 1].part, &chain[0].part) {
            let mut seen = vec![false; s.inputs];
            for (i, u) in s.used.iter().enumerate() { if *u { seen[s.owner[i]] = true; } }
            if seen.iter().all(|&x| x) { s.circles.push((chain.clone(), c)); }
        }
        // The first fragment of the chain is the one with the smallest number: this way one circle is not enumerated
        // from every shift.
        for i in first + 1..s.pool.len() {
            if s.used[i] { continue; }
            for fl in [false, true] {
                let cand = if fl { &s.flipped[i] } else { &s.pool[i] };
                if let Some(j) = (s.join)(&chain[chain.len() - 1].part, cand) {
                    chain.push(Link { part: cand.clone(), flipped: fl, overlap: j.0, kind: j.1, tm: j.2 });
                    s.used[i] = true;
                    extend(s, chain, first);
                    s.used[i] = false;
                    chain.pop();
                }
            }
        }
    }
    let mut search = Search { pool, flipped: &flipped, owner, inputs, budget: 200_000, used: vec![false; pool.len()], circles: vec![], join };
    for first in 0..pool.len() {
        search.used[first] = true;
        extend(&mut search, &mut vec![Link { part: pool[first].clone(), flipped: false, overlap: 0, kind: None, tm: None }], first);
        search.used[first] = false;
    }
    let mut out: Vec<AssemblyProduct> = vec![];
    let mut seen: HashSet<Vec<u8>> = HashSet::new();
    for (chain, closing) in &search.circles {
        let Some(p) = build(chain, Some(*closing)) else { continue };
        if seen.insert(canonical(&p.record.bases, true)) { out.push(p); }
    }
    out.sort_by(|a, b| b.record.length().cmp(&a.record.length()));
    out.truncate(30);
    out
}

pub fn overlap(parts: &[AssemblyPart], min_overlap: i64, max_overlap: i64, c: &TmConditions) -> Vec<AssemblyProduct> {
    let j = |a: &AssemblyPart, b: &AssemblyPart| overlap_join(a, b, min_overlap, max_overlap, c);
    let mut products = assemble(parts, true, &j);
    for p in &mut products { let w = overlap_warnings(p); p.warnings.extend(w); }
    products
}

fn overlap_join(a: &AssemblyPart, b: &AssemblyPart, min_overlap: i64, max_overlap: i64, c: &TmConditions) -> Option<(i64, Option<EndKind>, Option<f64>)> {
    let (x, y) = (&a.record.bases, &b.record.bases);
    let mut k = max_overlap.min(x.len() as i64).min(y.len() as i64);
    while k >= min_overlap {
        let ku = k as usize;
        if x[x.len() - ku..] == y[..ku] { return Some((k, None, thermo::tm(&y[..ku], c))); }
        k -= 1;
    }
    None
}

fn common_warnings(p: &AssemblyProduct) -> Vec<String> {
    let mut out = vec![];
    let blunt = p.junctions.iter().filter(|j| j.kind == JunctionKind::Blunt).count();
    if blunt > 0 { out.push(format!("тупых стыков: {blunt} — лигируются медленно и без выбора стороны, фрагмент может встать наоборот")); }
    for j in &p.junctions {
        if j.palindromic() { out.push(format!("выступ {} у позиции {} комплементарен сам себе — фрагмент может встать в любой ориентации", String::from_utf8_lossy(&j.shared), j.position + 1)); }
    }
    let sticky: Vec<String> = p.junctions.iter().filter(|j| j.kind == JunctionKind::Sticky).map(|j| String::from_utf8_lossy(&j.shared).into_owned()).collect();
    let distinct: HashSet<&String> = sticky.iter().collect();
    if distinct.len() < sticky.len() { out.push("одинаковые выступы на разных стыках — фрагменты могут собраться в другом порядке".into()); }
    if !p.record.circular { if let (Some(l), Some(r)) = (&p.left_end, &p.right_end) {
        out.push(format!("продукт линейный: концы {} и {} остались свободными — в клетку такую молекулу не возьмёшь", l.text(), r.text()));
    } }
    out
}

fn overlap_warnings(p: &AssemblyProduct) -> Vec<String> {
    let mut out = vec![];
    for j in &p.junctions {
        if j.shared.len() < 20 { out.push(format!("перекрытие {} п.н. у позиции {} короче 20 — сборка может идти плохо", j.shared.len(), j.position + 1)); }
        else if let Some(tm) = j.tm { if tm < 48.0 { out.push(format!("Tm перекрытия у позиции {} — {} °C, ниже 48 °C", j.position + 1, nf(tm, 0))); } }
    }
    out
}

pub const MAX_FRAGMENTS: usize = 10;

#[derive(Clone)]
struct Link { part: AssemblyPart, flipped: bool, overlap: i64, kind: Option<EndKind>, tm: Option<f64> }

fn assemble(parts: &[AssemblyPart], flips: bool, join: &Join) -> Vec<AssemblyProduct> {
    if parts.is_empty() || parts.len() > MAX_FRAGMENTS { return vec![]; }
    let mut circles: Vec<(Vec<Link>, (i64, Option<EndKind>, Option<f64>))> = vec![];
    let mut lines: Vec<Vec<Link>> = vec![];
    // Flipped fragments are computed once.
    let flipped: Vec<AssemblyPart> = parts.iter().map(|p| p.flipped()).collect();
    fn extend(chain: &mut Vec<Link>, used: &mut Vec<bool>, parts: &[AssemblyPart], flipped: &[AssemblyPart], flips: bool, join: &Join,
              circles: &mut Vec<(Vec<Link>, (i64, Option<EndKind>, Option<f64>))>, lines: &mut Vec<Vec<Link>>) {
        if circles.len() + lines.len() >= 200 { return; }
        if used.iter().all(|&u| u) {
            match join(&chain[chain.len() - 1].part, &chain[0].part) { Some(c) => circles.push((chain.clone(), c)), None => lines.push(chain.clone()) }
            return;
        }
        for i in 0..parts.len() {
            if used[i] { continue; }
            for &fl in if flips { &[false, true][..] } else { &[false][..] } {
                let cand = if fl { &flipped[i] } else { &parts[i] };
                if let Some(j) = join(&chain[chain.len() - 1].part, cand) {
                    chain.push(Link { part: cand.clone(), flipped: fl, overlap: j.0, kind: j.1, tm: j.2 });
                    used[i] = true;
                    extend(chain, used, parts, flipped, flips, join, circles, lines);
                    used[i] = false;
                    chain.pop();
                }
            }
        }
    }
    let mut used = vec![false; parts.len()];
    used[0] = true;
    extend(&mut vec![Link { part: parts[0].clone(), flipped: false, overlap: 0, kind: None, tm: None }], &mut used, parts, &flipped, flips, join, &mut circles, &mut lines);
    if circles.is_empty() && parts.len() > 1 {
        for start in 1..parts.len() { for fl in [false, true] {
            let mut used = vec![false; parts.len()];
            used[start] = true;
            let p = if fl { flipped[start].clone() } else { parts[start].clone() };
            extend(&mut vec![Link { part: p, flipped: fl, overlap: 0, kind: None, tm: None }], &mut used, parts, &flipped, flips, join, &mut circles, &mut lines);
        } }
    }
    let mut out = vec![];
    let mut seen: HashSet<Vec<u8>> = HashSet::new();
    for (chain, closing) in &circles {
        let Some(p) = build(chain, Some(*closing)) else { continue };
        if seen.insert(canonical(&p.record.bases, true)) { out.push(p); }
    }
    if out.is_empty() {
        for chain in &lines {
            let Some(p) = build(chain, None) else { continue };
            if seen.insert(canonical(&p.record.bases, false)) { out.push(p); }
        }
    }
    out.sort_by(|a, b| b.record.length().cmp(&a.record.length()));
    out
}

fn junction_kind(k: Option<EndKind>) -> JunctionKind { match k { None => JunctionKind::Overlap, Some(EndKind::Blunt) => JunctionKind::Blunt, Some(_) => JunctionKind::Sticky } }

/// The product from a chain of fragments; `closing` is the junction of the last fragment with the first (a circle),
/// None — a linear product.
fn build(chain: &[Link], closing: Option<(i64, Option<EndKind>, Option<f64>)>) -> Option<AssemblyProduct> {
    let mut record = chain[0].part.record.clone();
    let mut junctions = vec![];
    let mut steps = vec![Step { name: chain[0].part.name.clone(), source: chain[0].part.source.clone(), flipped: chain[0].flipped, start: 0, length: record.length() }];
    for i in 1..chain.len() {
        let link = &chain[i];
        let position = record.length() - link.overlap;
        junctions.push(Junction { position, shared: link.part.record.bases[..(link.overlap.max(0) as usize).min(link.part.record.bases.len())].to_vec(),
            boundary: position + link.overlap, kind: junction_kind(link.kind), overhang: if link.kind == Some(EndKind::Blunt) { None } else { link.kind },
            tm: link.tm, left: chain[i - 1].part.name.clone(), right: link.part.name.clone() });
        record = joined(&record, &link.part.record, link.overlap);
        steps.push(Step { name: link.part.name.clone(), source: link.part.source.clone(), flipped: link.flipped, start: position + link.overlap, length: link.part.record.length() - link.overlap });
    }
    if let Some(closing) = closing {
        if record.length() <= closing.0 { return None; }
        let shared = record.bases[..closing.0 as usize].to_vec();
        let total = record.length() - closing.0;
        record = piece(&record, 0, total);
        record.circular = true;
        junctions.push(Junction { position: 0, shared, boundary: 0, kind: junction_kind(closing.1), overhang: if closing.1 == Some(EndKind::Blunt) { None } else { closing.1 },
            tm: closing.2, left: chain[chain.len() - 1].part.name.clone(), right: chain[0].part.name.clone() });
        if let Some(last) = steps.last_mut() { last.length = 0.max(total - last.start); }
    }
    record.name = "Сборка".into();
    record.definition = format!("Сборка: {}", chain.iter().map(|l| format!("{}{}", l.part.name, if l.flipped { " (перевёрнут)" } else { "" })).collect::<Vec<_>>().join(" + "));
    let mut product = AssemblyProduct { id: new_id(), record, order: steps, junctions, warnings: vec![], left_end: None, right_end: None };
    if closing.is_none() { product.left_end = Some(chain[0].part.left.clone()); product.right_end = Some(chain[chain.len() - 1].part.right.clone()); }
    product.warnings = common_warnings(&product);
    Some(product)
}

/// A representation of the molecule that is the same for all of its representations (for a circle, the least
/// rotation over both strands, Booth's algorithm).
pub fn canonical(s: &[u8], circular: bool) -> Vec<u8> {
    let rc = dna::reverse_complement(s);
    if !circular { return if s < rc.as_slice() { s.to_vec() } else { rc }; }
    fn least(x: &[u8]) -> Vec<u8> {
        let n = x.len();
        if n <= 1 { return x.to_vec(); }
        let (mut i, mut j, mut k) = (0usize, 1usize, 0usize);
        while i < n && j < n && k < n {
            let (a, b) = (x[(i + k) % n], x[(j + k) % n]);
            if a == b { k += 1; continue; }
            if a > b { i += k + 1; } else { j += k + 1; }
            if i == j { j += 1; }
            k = 0;
        }
        let start = i.min(j);
        let mut v = x[start..].to_vec();
        v.extend_from_slice(&x[..start]);
        v
    }
    let (a, b) = (least(s), least(&rc));
    if a < b { a } else { b }
}

pub fn step_at(p: &AssemblyProduct, position: i64) -> Option<Step> {
    let n = p.record.length();
    p.order.iter().find(|s| (position - s.start + n) % n.max(1) < s.length).cloned()
}
