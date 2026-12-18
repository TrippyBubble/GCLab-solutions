//! Sanger sequencing plan: primers along the molecule placed so that every position is read from both strands.

use crate::model::{dna, SeqRecord};
use crate::primers::{self, flaw, PrimerDesignSettings, PrimerSite, SeedIndex};
use crate::sanger::SangerTrace;
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ReadStatistics { pub usable_lengths: Vec<i64>, pub lead_ins: Vec<i64> }

pub fn median(sorted: &[i64]) -> Option<i64> { if sorted.is_empty() { None } else { Some(sorted[(sorted.len() - 1) / 2]) } }

pub fn read_statistics(traces: &[SangerTrace], threshold: Option<i64>) -> ReadStatistics {
    let (mut lengths, mut leads) = (vec![], vec![]);
    for t in traces {
        if t.bases.is_empty() || t.qualities.len() != t.bases.len() { continue; }
        let g = t.good_range(threshold.unwrap_or(20));
        if g.1 <= g.0 { continue; }
        lengths.push(g.1 - g.0); leads.push(g.0);
    }
    lengths.sort(); leads.sort();
    ReadStatistics { usable_lengths: lengths, lead_ins: leads }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Settings { pub usable_length: i64, pub lead_in: i64, pub overlap: i64, pub design: PrimerDesignSettings, pub conditions: TmConditions }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Primer { pub sequence: Vec<u8>, pub tm: f64, pub penalty: f64, pub site: PrimerSite, pub read_start: i64, pub read_length: i64 }

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Segment { pub start: i64, pub length: i64, pub forward: i64, pub reverse: i64 }

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Obstacle {
    #[serde(rename = "anneals to the molecule more than once")] NotUnique,
    #[serde(rename = "ambiguous bases")] Ambiguous,
    #[serde(rename = "Tm out of tolerance")] Tm,
    #[serde(rename = "GC out of range")] Gc,
    #[serde(rename = "single-base run")] PolyX,
    #[serde(rename = "at the 3'-end is not G/C")] GcClamp,
    #[serde(rename = "dimer with the 3'-end")] EndDimer,
    #[serde(rename = "self-dimer")] SelfDimer,
    #[serde(rename = "hairpin")] Hairpin,
    #[serde(rename = "another design remark")] Other,
}
impl Obstacle {
    fn from_issue(s: &str) -> Obstacle {
        if s.starts_with("Tm ") { Obstacle::Tm } else if s.starts_with("GC ") { Obstacle::Gc } else if s.starts_with("a run of") { Obstacle::PolyX }
        else if s.starts_with("at the 3'-end") { Obstacle::GcClamp } else if s.starts_with("dimer with the 3'") { Obstacle::EndDimer }
        else if s.starts_with("self-dimer") { Obstacle::SelfDimer } else if s.starts_with("hairpin") { Obstacle::Hairpin } else { Obstacle::Other }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ProblemKind {
    #[serde(rename = "no acceptable primer")] NoPrimer,
    #[serde(rename = "overlap smaller than requested")] ShortOverlap,
    #[serde(rename = "edge of a linear molecule")] MoleculeEnd,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Problem { pub kind: ProblemKind, pub strand: i64, pub start: i64, pub length: i64, pub search_start: i64, pub search_length: i64, pub rejected: Vec<(Obstacle, i64)> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SequencingPlan { pub molecule_length: i64, pub circular: bool, #[serde(skip_serializing)] pub settings: Settings, pub primers: Vec<Primer>, pub coverage: Vec<Segment>, pub problems: Vec<Problem> }

pub fn plan(r: &SeqRecord, s: &Settings) -> Option<SequencingPlan> { plan_with(r, s, false) }

/// `plain` — the former direct route (every candidate of every window through `primers::candidates`); the tests need it as a reference.
fn plan_with(r: &SeqRecord, s: &Settings, plain: bool) -> Option<SequencingPlan> {
    let n = r.length();
    if n <= 0 || s.usable_length <= 0 || s.lead_in < 0 || s.overlap < 0 || s.overlap >= s.usable_length { return None; }
    let index = if plain { None } else { SeedIndex::new(r) };
    let work = |strand: i64| { let mut p = StrandPlanner::new(r, strand, s, index.as_ref(), plain); p.run(); p.primers.sort_by_key(|x| x.site.start); (p.primers, p.problems) };
    // The two strands are laid out independently — the second one in its own thread (`par::map` handles lists shorter
    // than eight sequentially). On a short molecule starting a thread costs more than the work itself.
    let results = if n >= PARALLEL_FROM && crate::par::threads() > 1 {
        std::thread::scope(|scope| {
            let reverse = scope.spawn(|| work(-1));
            let forward = work(1);
            [forward, reverse.join().unwrap_or_else(|e| std::panic::resume_unwind(e))]
        })
    } else { [work(1), work(-1)] };
    let (mut primers, mut problems) = (vec![], vec![]);
    for (p, q) in results { primers.extend(p); problems.extend(q); }
    let nu = n as usize;
    let (mut fw, mut rv) = (vec![0i64; nu], vec![0i64; nu]);
    for p in &primers { for k in 0..p.read_length.min(n) {
        let pos = ((p.read_start + k) % n) as usize;
        if p.site.strand > 0 { fw[pos] += 1 } else { rv[pos] += 1 }
    } }
    let mut coverage = vec![];
    let mut start = 0usize;
    for i in 1..=nu {
        if i == nu || fw[i] != fw[start] || rv[i] != rv[start] {
            coverage.push(Segment { start: start as i64, length: (i - start) as i64, forward: fw[start], reverse: rv[start] });
            start = i;
        }
    }
    Some(SequencingPlan { molecule_length: n, circular: r.circular, settings: s.clone(), primers, coverage, problems })
}

/// The molecule length from which the strands are laid out in two threads.
const PARALLEL_FROM: i64 = 1500;

struct Pick { start: i64, end: i64, sequence: Vec<u8>, tm: f64, penalty: f64, site: PrimerSite }

/// A window candidate after the cheap checks: `plain` — only A, C, G, T.
#[derive(Clone, Copy)]
struct Listed { offset: i64, len: i64, tm: f64, penalty: f64, flaws: u8, plain: bool }

/// The expensive things: self-dimers, hairpin, uniqueness of the annealing site. Filled in as needed.
#[derive(Default)]
struct Costly { dimer: Option<(Option<f64>, Option<f64>)>, hairpin: Option<Option<f64>>, unique: Option<bool> }

const FLAWS: [(u8, Obstacle); 7] = [(flaw::TM, Obstacle::Tm), (flaw::GC, Obstacle::Gc), (flaw::POLY_X, Obstacle::PolyX), (flaw::GC_CLAMP, Obstacle::GcClamp),
    (flaw::END_DIMER, Obstacle::EndDimer), (flaw::SELF_DIMER, Obstacle::SelfDimer), (flaw::HAIRPIN, Obstacle::Hairpin)];

fn by_penalty(a: &Listed, b: &Listed) -> std::cmp::Ordering { primers::by_penalty((a.penalty, a.len as usize), (b.penalty, b.len as usize)) }

struct StrandPlanner<'a> {
    record: &'a SeqRecord, strand: i64, s: &'a Settings, bases: Vec<u8>, n: i64, circular: bool, shortest: i64, longest: i64,
    primers: Vec<Primer>, problems: Vec<Problem>, rejected: BTreeMap<Obstacle, i64>,
    /// The circle written out twice: a window across the origin is taken as a slice, without a copy.
    ring: Vec<u8>,
    /// Windows (start and the candidates from `listed`) whose rejections have not been counted yet: the count is needed
    /// only for a gap. The candidates are stored rather than collected again: a Tm with several N means enumerating the
    /// variants, which costs more than the secondary structures.
    deferred: Vec<(i64, Vec<Listed>)>,
    /// Keyed by (start on the strand, length); lives from one reset of the rejection count to the next.
    costly: HashMap<(i64, i64), Costly>,
    /// The molecule's word table for checking uniqueness of the annealing site; None — the check scans (`primers::sites`).
    index: Option<&'a SeedIndex>,
    plain: bool,
}

impl<'a> StrandPlanner<'a> {
    fn new(record: &'a SeqRecord, strand: i64, s: &'a Settings, index: Option<&'a SeedIndex>, plain: bool) -> Self {
        let shortest = 8.max(s.design.min_length);
        let bases = if strand > 0 { record.bases.clone() } else { dna::reverse_complement(&record.bases) };
        let ring = if record.circular && !plain { [&bases[..], &bases[..]].concat() } else { vec![] };
        StrandPlanner { record, strand, s, bases, n: record.length(), circular: record.circular, shortest, longest: shortest.max(s.design.max_length),
            primers: vec![], problems: vec![], rejected: BTreeMap::new(), ring, deferred: vec![], costly: HashMap::new(), index, plain }
    }
    fn window(&self, start: i64, length: i64) -> Vec<u8> {
        let n = self.n;
        if n <= 0 || length <= 0 { return vec![]; }
        if self.circular { let first = start.rem_euclid(n); return (0..length.min(n)).map(|k| self.bases[((first + k) % n) as usize]).collect(); }
        if start < 0 || start >= n { return vec![]; }
        self.bases[start as usize..n.min(start + length) as usize].to_vec()
    }
    /// The length of what `window` will return.
    fn window_length(&self, start: i64, length: i64) -> i64 {
        let n = self.n;
        if n <= 0 || length <= 0 { return 0; }
        if self.circular { return length.min(n); }
        if start < 0 || start >= n { return 0; }
        n.min(start + length) - start
    }
    /// A candidate entirely inside the window — as a slice: `window(start, …)[..length]` without a copy.
    fn primer(&self, start: i64, length: i64) -> &[u8] {
        if self.circular { let first = start.rem_euclid(self.n) as usize; &self.ring[first..first + length as usize] }
        else { &self.bases[start as usize..(start + length) as usize] }
    }
    fn top(&self, start: i64, length: i64) -> i64 { (if self.strand > 0 { start } else { self.n - start - length }).rem_euclid(self.n) }
    fn reject(&mut self, o: Obstacle) { *self.rejected.entry(o).or_insert(0) += 1; }
    /// A fresh rejection count.
    fn reset(&mut self) { self.rejected.clear(); self.deferred.clear(); self.costly.clear(); }

    /// The direct route: every candidate of the window with every check, as in the original version. It remains the
    /// reference for the tests and the fallback when the Tm is not a number (inadmissible conditions): such windows all
    /// take the one simple route.
    fn best_plain(&mut self, from: i64, through: i64, min_end: i64, max_end: i64) -> Option<Pick> {
        let template = self.window(from, through - from + self.longest);
        if (template.len() as i64) < self.shortest { return None; }
        let mut design = self.s.design.clone();
        design.shift = through - from;
        let mut candidates = primers::candidates(&template, &design, &self.s.conditions);
        if candidates.is_empty() { self.reject(Obstacle::Ambiguous); return None; }
        // The enumeration order is by penalty, as on the fast route: 'suitable ones first' is what primer design needs,
        // not the plan.
        candidates.sort_by(|a, b| primers::by_penalty((a.penalty, a.sequence.len()), (b.penalty, b.sequence.len())));
        for c in candidates {
            let start = from + c.offset;
            let end = start + c.sequence.len() as i64;
            if end < min_end || end > max_end { continue; }
            if !c.sequence.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')) { self.reject(Obstacle::Ambiguous); continue; }
            if !c.issues.is_empty() {
                let mut set: Vec<Obstacle> = c.issues.iter().map(|i| Obstacle::from_issue(i)).collect();
                set.sort(); set.dedup();
                for o in set { self.reject(o); }
                continue;
            }
            let mut sites = primers::sites(&c.sequence, self.record, 15, 4);
            if sites.len() != 1 { self.reject(Obstacle::NotUnique); continue; }
            return Some(Pick { start, end, sequence: c.sequence, tm: c.tm, penalty: c.penalty, site: sites.remove(0) });
        }
        None
    }

    /// The window's candidates in `primers::candidates` order with the cheap checks; only those whose end falls in
    /// [`min_end`, `max_end`] go into the list (`best` skips the rest silently). The second value tells whether the
    /// window has any candidate at all. None — some candidate has a Tm that is not a number.
    fn listed(&self, from: i64, through: i64, min_end: i64, max_end: i64) -> Option<(Vec<Listed>, bool)> {
        let size = self.window_length(from, through - from + self.longest);
        let (design, conditions) = (&self.s.design, &self.s.conditions);
        let (mut list, mut any) = (vec![], false);
        for offset in 0..=(through - from).max(0) {
            for len in self.shortest..=self.longest {
                if offset + len > size { break; }
                let p = self.primer(from + offset, len);
                // The Tm is computed for candidates outside the range as well: it decides whether the list is empty and
                // whether the direct route is needed.
                let Some(tm) = thermo::tm(p, conditions) else { continue };
                if tm.is_nan() { return None; }
                any = true;
                let end = from + offset + len;
                if end < min_end || end > max_end { continue; }
                let (penalty, flaws) = primers::screen(p, offset, tm, design, None);
                list.push(Listed { offset, len, tm, penalty, flaws, plain: p.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')) });
            }
        }
        Some((list, any))
    }

    /// The best acceptable primer of the window. The answer is the same as from `best_plain`: an acceptable candidate
    /// has no flaws, so its penalty is known without the secondary structures, and a stable sort preserves the mutual
    /// order of such candidates. Dimers, hairpins and the annealing site are therefore computed only for those that
    /// passed the cheap checks, in order, up to the first suitable one. Rejections are not counted here: the window is
    /// remembered, and the count happens in `settle` if it is needed.
    fn best(&mut self, from: i64, through: i64, min_end: i64, max_end: i64) -> Option<Pick> {
        if self.plain { return self.best_plain(from, through, min_end, max_end); }
        if self.window_length(from, through - from + self.longest) < self.shortest { return None; }
        let Some((list, any)) = self.listed(from, through, min_end, max_end) else { return self.best_plain(from, through, min_end, max_end) };
        if !any { self.reject(Obstacle::Ambiguous); return None; }
        let mut clean: Vec<Listed> = list.iter().filter(|e| e.plain && e.flaws == 0).copied().collect();
        self.deferred.push((from, list));
        clean.sort_by(by_penalty);
        let (design, conditions) = (&self.s.design, &self.s.conditions);
        for e in clean {
            let start = from + e.offset;
            let p = if self.circular { let first = start.rem_euclid(self.n) as usize; &self.ring[first..first + e.len as usize] }
                else { &self.bases[start as usize..(start + e.len) as usize] };
            let known = self.costly.entry((start.rem_euclid(self.n), e.len)).or_default();
            let mut penalty = e.penalty;
            if primers::screen_dimer(*known.dimer.get_or_insert_with(|| primers::dimer_dg(p, conditions)), design, &mut penalty, None) != 0 { continue; }
            if design.avoid_hairpins && known.hairpin.get_or_insert_with(|| primers::hairpin_dg(p, conditions)).is_some() { continue; }
            let mut sites = primers::sites_with(p, self.record, 15, 4, self.index);
            known.unique = Some(sites.len() == 1);
            if sites.len() != 1 { continue; }
            return Some(Pick { start, end: start + e.len, sequence: p.to_vec(), tm: e.tm, penalty, site: sites.remove(0) });
        }
        None
    }

    /// Finishes counting the rejections of the deferred windows — what `best_plain` would have counted along the way:
    /// the window's candidates by increasing penalty up to the first suitable one. Candidates outside the range of ends
    /// do not affect the count, so they are not evaluated.
    fn settle(&mut self) {
        let (design, conditions) = (&self.s.design, &self.s.conditions);
        for (from, mut list) in std::mem::take(&mut self.deferred) {
            for e in &mut list {
                let start = from + e.offset;
                let p = if self.circular { let first = start.rem_euclid(self.n) as usize; &self.ring[first..first + e.len as usize] }
                    else { &self.bases[start as usize..(start + e.len) as usize] };
                let known = self.costly.entry((start.rem_euclid(self.n), e.len)).or_default();
                e.flaws |= primers::screen_dimer(*known.dimer.get_or_insert_with(|| primers::dimer_dg(p, conditions)), design, &mut e.penalty, None);
                if design.avoid_hairpins { e.flaws |= primers::screen_hairpin(*known.hairpin.get_or_insert_with(|| primers::hairpin_dg(p, conditions)), &mut e.penalty, None); }
            }
            list.sort_by(by_penalty);
            for e in list {
                if !e.plain { *self.rejected.entry(Obstacle::Ambiguous).or_insert(0) += 1; continue; }
                if e.flaws != 0 {
                    for (bit, o) in FLAWS { if e.flaws & bit != 0 { *self.rejected.entry(o).or_insert(0) += 1; } }
                    continue;
                }
                let start = from + e.offset;
                let p = if self.circular { let first = start.rem_euclid(self.n) as usize; &self.ring[first..first + e.len as usize] }
                    else { &self.bases[start as usize..(start + e.len) as usize] };
                let known = self.costly.entry((start.rem_euclid(self.n), e.len)).or_default();
                let (record, index) = (self.record, self.index);
                if *known.unique.get_or_insert_with(|| primers::sites_with(p, record, 15, 4, index).len() == 1) { break; }
                *self.rejected.entry(Obstacle::NotUnique).or_insert(0) += 1;
            }
        }
    }

    fn find(&mut self, first_start: i64, last_start: i64, min_end: i64, max_end: i64, descending: bool) -> Option<Pick> {
        let (mut low, mut high) = (first_start, last_start);
        if !self.circular { low = low.max(0); high = high.min(self.n - self.shortest); }
        if low > high || min_end > max_end { return None; }
        let block = self.s.design.shift.max(0) + 1;
        let mut edge = if descending { high } else { low };
        while edge >= low && edge <= high {
            let from = if descending { low.max(edge - block + 1) } else { edge };
            let through = if descending { edge } else { high.min(edge + block - 1) };
            if let Some(p) = self.best(from, through, min_end, max_end) { return Some(p); }
            edge = if descending { from - 1 } else { through + 1 };
        }
        None
    }

    fn seek(&mut self, min_end: i64, max_end: i64, descending: bool) -> Option<Pick> {
        self.find(min_end - self.longest, max_end - self.shortest, min_end, max_end, descending)
    }

    fn keep(&mut self, p: &Pick) {
        let begin = p.end + self.s.lead_in;
        let length = if self.circular { self.s.usable_length.min(self.n) } else { 0.max(self.s.usable_length.min(self.n - begin)) };
        self.primers.push(Primer { sequence: p.sequence.clone(), tm: p.tm, penalty: p.penalty, site: p.site.clone(),
            read_start: self.top(begin, length), read_length: length });
    }

    fn flag(&mut self, kind: ProblemKind, from: i64, to: i64, searched_from: i64, searched_to: i64) {
        let length = 0.max(to - from).min(self.n);
        let searched = 0.max(searched_to - searched_from).min(self.n);
        let rejected = if kind == ProblemKind::MoleculeEnd { vec![] } else { self.settle(); self.rejected.iter().map(|(&k, &v)| (k, v)).collect() };
        self.problems.push(Problem { kind, strand: self.strand, start: self.top(from, length), length, search_start: self.top(searched_from, searched),
            search_length: searched, rejected });
    }

    fn run(&mut self) {
        let (lead, usable, overlap, n) = (self.s.lead_in, self.s.usable_length, self.s.overlap, self.n);
        let step = usable - overlap;
        let (first, limit, goal);
        if self.circular {
            let Some(found) = self.find(0, n - 1, 0, 2 * n, false) else { self.flag(ProblemKind::NoPrimer, 0, n, 0, n); return };
            limit = found.end + n - 1;
            goal = found.end + n - step;
            first = found;
        } else {
            limit = n - lead - 1;
            goal = n - usable - lead;
            let blind = n.min(self.shortest + lead);
            let Some(found) = self.find(0, limit - self.shortest, 0, limit, false) else {
                self.flag(ProblemKind::MoleculeEnd, 0, blind, 0, 0);
                if blind < n { self.flag(ProblemKind::NoPrimer, blind, n, 0, n); }
                return;
            };
            if found.start == 0 { self.flag(ProblemKind::MoleculeEnd, 0, found.end + lead, 0, 0); }
            else { self.flag(ProblemKind::MoleculeEnd, 0, blind, 0, 0); self.flag(ProblemKind::NoPrimer, blind, found.end + lead, 0, found.start); }
            first = found;
        }
        self.keep(&first);
        let mut previous = first.end;
        while goal > previous {
            self.reset();
            let need = goal - previous;
            let more = (need + step - 1) / step;
            let target = if self.circular { previous + (need + step) / (more + 1) } else { previous + need / more };
            let lowest = goal - (more - 1) * step;
            let reach = (previous + step).min(limit);
            let mut pick = self.seek(lowest, target, true);
            if pick.is_none() { pick = self.seek(target + 1, reach, false); }
            if pick.is_none() { pick = self.seek(previous + 1, lowest - 1, true); }
            if pick.is_none() {
                pick = self.seek(reach + 1, limit, false);
                let covered = previous + lead + usable;
                let next = pick.as_ref().map_or(if self.circular { first.end + lead + n } else { n }, |p| p.end + lead);
                let searched_to = pick.as_ref().map_or(if self.circular { first.start + n } else { n }, |p| p.start);
                if next > covered { self.flag(ProblemKind::NoPrimer, covered, next, previous, searched_to); }
                else if covered - next < overlap { self.flag(ProblemKind::ShortOverlap, next, covered, previous, searched_to); }
            }
            let Some(found) = pick else { break };
            self.keep(&found);
            previous = found.end;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primers::testing::{molecule, Rng};

    fn settings(rng: &mut Rng) -> Settings {
        let usable = rng.between(60, 400);
        let mut s = Settings { usable_length: usable, lead_in: rng.between(0, 40), overlap: rng.between(0, usable / 3), design: PrimerDesignSettings::default(),
            conditions: TmConditions::default() };
        let d = &mut s.design;
        if rng.chance(40) { d.shift = rng.pick(&[3, 10]); }
        if rng.chance(40) { d.min_length = rng.pick(&[9, 16, 18, 22]); d.max_length = d.min_length + rng.pick(&[0, 4, 8]); }
        if rng.chance(40) { d.target_tm = rng.pick(&[55.0, 58.0, 62.0]); d.tm_tolerance = rng.pick(&[1.0, 3.0, 6.0]); }
        if rng.chance(30) { d.gc_clamp = false; }
        if rng.chance(30) { d.avoid_hairpins = false; }
        if rng.chance(20) { d.max_poly_x = 3; d.dimer_dg = -6.0; d.end_dimer_dg = -3.0; }
        if rng.chance(25) { s.conditions.method = thermo::TmMethod::Santalucia2004; s.conditions.oligo_nm = 250.0; s.conditions.hairpins = false; }
        if rng.chance(8) { s.overlap = s.usable_length; }
        s
    }

    /// The fast route (`best` with deferred rejection counting, the word table, two threads) against the direct one (`best_plain`).
    #[test]
    fn fast_path_matches_plain_path() {
        let mut rng = Rng(0x5A96_E12D_2026);
        let (mut primers, mut flagged, mut gaps, mut none) = (0, 0, 0, 0);
        let mut seen: BTreeMap<Obstacle, i64> = BTreeMap::new();
        for case in 0..240 {
            let n = match case % 8 { 0 => rng.below(40), 1 => PARALLEL_FROM as usize + rng.below(300), _ => 40 + rng.below(700) };
            let r = molecule(&mut rng, n);
            let s = settings(&mut rng);
            let (fast, plain) = (plan(&r, &s), plan_with(&r, &s, true));
            assert_eq!(format!("{fast:?}"), format!("{plain:?}"), "case {case}: n {n}, circular {}, {s:?}", r.circular);
            let Some(p) = fast else { none += 1; continue };
            primers += p.primers.len();
            for q in &p.problems {
                if !q.rejected.is_empty() { flagged += 1; }
                if q.kind != ProblemKind::MoleculeEnd && !p.primers.is_empty() { gaps += 1; }
                for &(o, k) in &q.rejected { *seen.entry(o).or_insert(0) += k; }
            }
        }
        // The set must touch both the primers that were designed and the gaps with a rejection count for every kind.
        assert!(primers > 300 && flagged > 60 && gaps > 40 && none > 3, "{primers} {flagged} {gaps} {none}");
        for o in [Obstacle::NotUnique, Obstacle::Ambiguous, Obstacle::Tm, Obstacle::Gc, Obstacle::PolyX, Obstacle::GcClamp, Obstacle::EndDimer, Obstacle::SelfDimer, Obstacle::Hairpin] {
            assert!(seen.get(&o).copied().unwrap_or(0) > 0, "{o:?} not found: {seen:?}");
        }
    }

    /// Row 174 of set d1: the Tm of some candidates is NaN; the plan used to fail in the candidate sort.
    #[test]
    fn plan_survives_nan_tm() {
        let (design, conditions) = crate::primers::tests::nan_case();
        let s = Settings { usable_length: 700, lead_in: 20, overlap: 40, design, conditions };
        for circular in [true, false] {
            let r = SeqRecord { bases: crate::primers::tests::NAN_CASE.to_vec(), circular, ..SeqRecord::default() };
            let (fast, plain) = (plan(&r, &s), plan_with(&r, &s, true));
            assert!(fast.is_some());
            assert_eq!(format!("{fast:?}"), format!("{plain:?}"), "circular {circular}");
        }
    }
}
