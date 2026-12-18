//! Overlap PCR (SOE): joining fragments by means of complementary tails in the second round of PCR
//! (the thresholds are this module's convention, not published constants).

use crate::assembly::{self, AssemblyPart};
use crate::model::{dna, SeqRecord};
use crate::num::format as nf;
use crate::primers::{self, PrimerReport};
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Settings {
    pub target_tm: f64, pub min_overlap: i64, pub max_overlap: i64, pub min_anneal: i64, pub max_anneal: i64, pub weak_overlap_tm: f64,
    pub strong_overlap_tm: f64, pub pair_tm_tolerance: f64, #[serde(rename = "minGC")] pub min_gc: f64, #[serde(rename = "maxGC")] pub max_gc: f64,
    pub max_run: i64, pub conditions: TmConditions,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Fragment { pub name: String, pub source: SeqRecord, pub start: i64, pub end: i64, pub reversed: bool, pub insert_after: Vec<u8> }

impl Fragment {
    pub fn length(&self) -> i64 {
        let n = self.source.length();
        if n <= 0 { return 0; }
        if self.end >= self.start { self.end - self.start } else { n - self.start + self.end }
    }
    pub fn piece(&self) -> SeqRecord {
        let mut p = assembly::piece(&self.source, self.start, self.length());
        p.name = self.name.clone();
        if self.reversed { p = p.reverse_complemented(); }
        p
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Primer { pub name: String, pub sequence: Vec<u8>, pub tail_length: i64, pub annealing_length: i64, pub tm: Option<f64>, pub report: PrimerReport }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Junction {
    pub index: i64, pub left: String, pub right: String, pub overlap: Vec<u8>, pub left_arm: i64, pub right_arm: i64, pub insert: Vec<u8>,
    pub overlap_tm: Option<f64>, #[serde(rename = "overlapGC")] pub overlap_gc: f64, pub forward_inner: Primer, pub reverse_inner: Primer,
    pub position: i64, pub unique: bool, pub site_count: i64, pub warnings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Round1 { pub fragment: String, pub template: String, pub forward_primer: String, pub reverse_primer: String, pub amplicon: Vec<u8> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct OverlapResult {
    pub product: SeqRecord, pub junctions: Vec<Junction>, pub outer_forward: Primer, pub outer_reverse: Primer, pub round1: Vec<Round1>,
    #[serde(rename = "round2Note")] pub round2_note: String, pub final_product_checks: bool, pub warnings: Vec<String>,
}

fn primer(name: &str, tail: &[u8], annealing: &[u8], c: &TmConditions) -> Primer {
    let mut seq = tail.to_vec();
    seq.extend_from_slice(annealing);
    let report = PrimerReport::analyze(&seq, Some(annealing), None, c);
    Primer { name: name.into(), sequence: seq, tail_length: tail.len() as i64, annealing_length: annealing.len() as i64, tm: thermo::tm(annealing, c), report }
}

fn suffix(b: &[u8], k: usize) -> &[u8] { &b[b.len() - k.min(b.len())..] }
fn prefix(b: &[u8], k: usize) -> &[u8] { &b[..k.min(b.len())] }

pub fn design(fragments: &[Fragment], s: &Settings) -> Option<OverlapResult> {
    if fragments.len() < 2 { return None; }
    let c = &s.conditions;
    let pieces: Vec<Vec<u8>> = fragments.iter().map(|f| f.piece().bases).collect();
    if pieces.iter().any(|p| p.is_empty()) { return None; }
    let inserts: Vec<Vec<u8>> = fragments.iter().map(|f| dna::clean(&String::from_utf8_lossy(&f.insert_after))).collect();
    let anneal = |bases: &[u8], from_start: bool| -> (Vec<u8>, Option<f64>) {
        let mut best: Option<(Vec<u8>, f64)> = None;
        let upper = s.max_anneal.min(bases.len() as i64);
        if s.min_anneal <= upper {
            for k in s.min_anneal..=upper {
                let part = if from_start { prefix(bases, k as usize).to_vec() } else { dna::reverse_complement(suffix(bases, k as usize)) };
                let Some(t) = thermo::tm(&part, c) else { continue };
                if best.as_ref().map_or(true, |b| (t - s.target_tm).abs() < (b.1 - s.target_tm).abs()) { best = Some((part, t)); }
            }
        }
        if let Some(b) = best { return (b.0, Some(b.1)); }
        let k = 20.min(bases.len());
        let part = if from_start { prefix(bases, k).to_vec() } else { dna::reverse_complement(suffix(bases, k)) };
        let t = thermo::tm(&part, c);
        (part, t)
    };
    let arms = |left: &[u8], insert: &[u8], right: &[u8]| -> (i64, i64, Vec<u8>, Option<f64>) {
        let mut best: Option<(i64, i64, Vec<u8>, f64)> = None;
        let lo = 2.max(s.min_overlap);
        let hi = lo.max(s.max_overlap);
        for ov in lo..=hi {
            let la = (ov / 2).min(left.len() as i64);
            let ra = (ov - la).min(right.len() as i64);
            if la + ra < 2 { continue; }
            let mut seq = suffix(left, la as usize).to_vec(); seq.extend_from_slice(insert); seq.extend_from_slice(prefix(right, ra as usize));
            let Some(t) = thermo::tm(&seq, c) else { continue };
            if best.as_ref().map_or(true, |b| (t - s.target_tm).abs() < (b.3 - s.target_tm).abs()) { best = Some((la, ra, seq, t)); }
        }
        if let Some(b) = best { return (b.0, b.1, b.2, Some(b.3)); }
        let la = (s.min_overlap / 2).min(left.len() as i64);
        let ra = (s.min_overlap - s.min_overlap / 2).min(right.len() as i64);
        let mut seq = suffix(left, la as usize).to_vec(); seq.extend_from_slice(insert); seq.extend_from_slice(prefix(right, ra as usize));
        let t = thermo::tm(&seq, c);
        (la, ra, seq, t)
    };
    let longest_run = |seq: &[u8]| -> i64 { let (mut best, mut run, mut prev) = (0i64, 0i64, 0u8); for &b in seq { run = if b == prev { run + 1 } else { 1 }; prev = b; best = best.max(run); } best };
    let outer_f = anneal(&pieces[0], true);
    let outer_r = anneal(&pieces[pieces.len() - 1], false);
    let outer_forward = primer("SOE outer F", &[], &outer_f.0, c);
    let outer_reverse = primer("SOE outer R", &[], &outer_r.0, c);
    struct Plan { la: i64, ra: i64, overlap: Vec<u8>, tm: Option<f64>, insert: Vec<u8>, fwd: Primer, rev: Primer, ready: bool }
    let mut plans = vec![];
    for i in 0..fragments.len() - 1 {
        let insert = inserts[i].clone();
        // The tail is already there: the fragments overlap at their ends by themselves (primers chosen by the user). Then
        // no chimeric primers are needed, and the homology must appear once in the product; assembly collapses it.
        let ready = if insert.is_empty() {
            assembly::shared_ends(&pieces[i], &pieces[i + 1], s.min_overlap, s.max_overlap.max(s.min_overlap))
        } else { 0 };
        if ready > 0 {
            let k = ready as usize;
            let fa = anneal(&pieces[i + 1], true);
            let fwd = primer(&format!("{} F", fragments[i + 1].name), &[], &fa.0, c);
            let ra = anneal(&pieces[i], false);
            let rev = primer(&format!("{} R", fragments[i].name), &[], &ra.0, c);
            let overlap = suffix(&pieces[i], k).to_vec();
            let tm = thermo::tm(&overlap, c);
            plans.push(Plan { la: ready, ra: 0, overlap, tm, insert, fwd, rev, ready: true });
            continue;
        }
        let a = arms(&pieces[i], &insert, &pieces[i + 1]);
        let fa = anneal(&pieces[i + 1], true);
        let mut f_tail = suffix(&pieces[i], a.0 as usize).to_vec(); f_tail.extend_from_slice(&insert);
        let fwd = primer(&format!("{} F (chimeric)", fragments[i + 1].name), &f_tail, &fa.0, c);
        let ra = anneal(&pieces[i], false);
        let mut rt = insert.clone(); rt.extend_from_slice(prefix(&pieces[i + 1], a.1 as usize));
        let rev = primer(&format!("{} R (chimeric)", fragments[i].name), &dna::reverse_complement(&rt), &ra.0, c);
        plans.push(Plan { la: a.0, ra: a.1, overlap: a.2, tm: a.3, insert, fwd, rev, ready: false });
    }
    let mut parts = vec![];
    let mut amplicons = vec![];
    for (i, f) in fragments.iter().enumerate() {
        let mut rec = f.piece();
        if i > 0 {
            let p = &plans[i - 1];
            if !p.ready {
                let mut left_tail = suffix(&pieces[i - 1], p.la as usize).to_vec(); left_tail.extend_from_slice(&p.insert);
                rec.replace(0, 0, &left_tail);
            }
        }
        if i < fragments.len() - 1 {
            let p = &plans[i];
            if !p.ready {
                let mut right_tail = p.insert.clone(); right_tail.extend_from_slice(prefix(&pieces[i + 1], p.ra as usize));
                let n = rec.length();
                rec.replace(n, n, &right_tail);
            }
        }
        amplicons.push(rec.bases.clone());
        parts.push(AssemblyPart::new(&f.name, &rec, Default::default(), Default::default(), None));
    }
    let lens: Vec<i64> = plans.iter().map(|p| p.la + p.insert.len() as i64 + p.ra).collect();
    let min_ov = lens.iter().copied().min().unwrap_or(s.min_overlap);
    let max_ov = lens.iter().copied().max().unwrap_or(s.max_overlap);
    // A ready homology belongs to both neighbouring fragments but appears once in the product.
    let expected = pieces.iter().map(|p| p.len() as i64).sum::<i64>() + inserts[..inserts.len() - 1].iter().map(|x| x.len() as i64).sum::<i64>()
        - plans.iter().filter(|p| p.ready).map(|p| p.overlap.len() as i64).sum::<i64>();
    let products = assembly::overlap(&parts, min_ov, max_ov, c);
    let built = products.iter().find(|p| !p.record.circular && p.record.length() == expected && p.order.len() == fragments.len())
        .or_else(|| products.iter().find(|p| !p.record.circular && p.record.length() == expected))?;
    let mut product = built.record.clone();
    product.name = format!("{}+{}", fragments[0].name, fragments[1..].iter().map(|f| f.name.clone()).collect::<Vec<_>>().join("+"));
    product.definition = format!("Overlap PCR (SOE): {}", fragments.iter().map(|f| format!("{}{}", f.name, if f.reversed { " (rev.)" } else { "" })).collect::<Vec<_>>().join(" → "));
    let mut junctions = vec![];
    let mut position = 0i64;
    for (i, p) in plans.iter().enumerate() {
        position += pieces[i].len() as i64;
        let overlap_start = position - p.la;
        let seed = 15.min(p.overlap.len() as i64);
        let site_count = primers::sites(&p.overlap, &product, seed, 4).len() as i64;
        let unique = site_count <= 1;
        let gc = dna::gc_percent(&p.overlap);
        let mut w = vec![];
        match p.tm {
            Some(t) if t < s.weak_overlap_tm => w.push(format!("weak overlap: Tm {} °C below {} °C", nf(t, 1), nf(s.weak_overlap_tm, 0))),
            Some(t) if t > s.strong_overlap_tm => w.push(format!("overlap too strong: Tm {} °C above {} °C — it can be shortened", nf(t, 1), nf(s.strong_overlap_tm, 0))),
            Some(_) => {}
            None => w.push("Tm of the overlap is not defined".into()),
        }
        if gc < s.min_gc || gc > s.max_gc { w.push(format!("GC of the overlap {}% outside {}–{}%", gc.round() as i64, s.min_gc as i64, s.max_gc as i64)); }
        if let (Some(a), Some(b)) = (p.fwd.tm, p.rev.tm) { if (a - b).abs() > s.pair_tm_tolerance { w.push(format!("Annealing Tm of the inner primers differ by {} °C", nf((a - b).abs(), 1))); } }
        if longest_run(&p.overlap) > s.max_run { w.push(format!("a run in the overlap of {} identical bases", longest_run(&p.overlap))); }
        if !unique { w.push(format!("the overlap anneals in the product at {site_count} places (PCR.sites) — it is not unique, take another length or move the junction")); }
        if p.ready { w.push(format!("the fragments already overlap by {} bp — no tails needed, ordinary primers, one homology in the product", p.overlap.len())); }
        junctions.push(Junction { index: i as i64, left: fragments[i].name.clone(), right: fragments[i + 1].name.clone(), overlap: p.overlap.clone(),
            left_arm: p.la, right_arm: p.ra, insert: p.insert.clone(), overlap_tm: p.tm, overlap_gc: gc, forward_inner: p.fwd.clone(),
            reverse_inner: p.rev.clone(), position: 0.max(overlap_start), unique, site_count, warnings: w });
        position += p.insert.len() as i64;
        if p.ready { position -= p.overlap.len() as i64; }   // the shared part is already counted in the left fragment
    }
    let round1 = fragments.iter().enumerate().map(|(i, f)| Round1 {
        fragment: f.name.clone(), template: f.source.name.clone(),
        forward_primer: if i == 0 { outer_forward.name.clone() } else { plans[i - 1].fwd.name.clone() },
        reverse_primer: if i == fragments.len() - 1 { outer_reverse.name.clone() } else { plans[i].rev.name.clone() },
        amplicon: amplicons[i].clone() }).collect();
    let round2_note = format!("Second round: mix the amplicons ({}) and run PCR with the outer primers “{}” and “{}”.",
        fragments.iter().map(|f| f.name.clone()).collect::<Vec<_>>().join(" + "), outer_forward.name, outer_reverse.name);
    let final_products = primers::products(&outer_forward.sequence, &outer_reverse.sequence, &product, 15, 2, 20_000);
    let final_ok = final_products.iter().any(|p| p.length() == product.length());
    let mut warnings = built.warnings.clone();
    if !final_ok { warnings.push("the outer primers do not give a single product of the right length — check where they anneal".into()); }
    Some(OverlapResult { product, junctions, outer_forward, outer_reverse, round1, round2_note, final_product_checks: final_ok, warnings })
}
