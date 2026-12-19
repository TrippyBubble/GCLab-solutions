//! Bacterial gene finding: the ribosome binding site (Shine & Dalgarno 1974), coding potential from a Markov model
//! with period 3 trained on the long frames of the molecule itself (the self-training scheme — Salzberg 1998,
//! Delcher 2007; the Glimmer interpolations are not present here).

use crate::genetic_code::GeneticCode;
use crate::model::{dna, SeqRecord};
use crate::orf::{self, Orf, OrfSettings};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct GeneFinderSettings {
    pub code: i64,
    pub start_codons: Vec<String>,
    pub min_length: i64,
    #[serde(rename = "antiSD")] pub anti_sd: String,
    pub min_paired: i64,
    pub spacer_best_min: i64,
    pub spacer_best_max: i64,
    pub spacer_tolerance: i64,
    pub training_min_length: i64,
    pub max_overlap: i64,
    pub min_training_bases: i64,
    pub max_order: i64,
    pub min_observations_per_context: i64,
    pub pseudocount: f64,
    pub leave_one_out: bool,
    pub coding_weight: f64,
    pub rbs_weight: f64,
    pub min_score: f64,
    /// Allow overlaps: of the candidates that overlap by more than `max_overlap`, one is kept among the genes, while
    /// the "shadow" frames (on that stretch another frame codes better according to the model) go to the rejected
    /// ones; on molecules with GC from `FRAME_BIAS_GC` upwards the training frames are checked for GC bias
    /// (review, §4.2).
    /// Off — the previous training and a list of all candidates with the overlaps marked.
    pub resolve_overlaps: bool,
    /// The overlap allowed between genes of the same strand and between genes of opposite strands with facing
    /// 3′ ends when resolving overlaps (`SAME_STRAND_OVERLAP`, `TAIL_OVERLAP`); overlap of 5′ ends — `max_overlap`.
    pub same_strand_overlap: i64,
    pub tail_overlap: i64,
    /// On a conflict with an accepted gene, try other starts of the same gene.
    pub alternative_starts: bool,
    /// Weight of the trained start model (`START_WEIGHT`; review, §4.12). Greater than zero — the start is chosen by
    /// the coding score with corrections and by the weights of the start codon and of the ribosome binding site,
    /// trained on the molecule itself (see `start_model`); `rbs_weight` then sets only the share of the binding site
    /// relative to the default value (0 — do not take it into account). Zero — the previous score
    /// `coding_weight · coding + rbs_weight · rbs`.
    pub start_weight: f64,
}
impl Default for GeneFinderSettings {
    fn default() -> Self {
        GeneFinderSettings { code: 11, start_codons: vec!["ATG".into(), "GTG".into(), "TTG".into()], min_length: 150, anti_sd: "ACCTCCTTA".into(),
            min_paired: 4, spacer_best_min: 4, spacer_best_max: 8, spacer_tolerance: 4, training_min_length: 600, max_overlap: 30,
            min_training_bases: 1500, max_order: 2, min_observations_per_context: 50, pseudocount: 1.0, leave_one_out: true,
            coding_weight: 1.0, rbs_weight: 2.0, min_score: 0.0, resolve_overlaps: true,
            same_strand_overlap: SAME_STRAND_OVERLAP, tail_overlap: TAIL_OVERLAP, alternative_starts: true, start_weight: START_WEIGHT }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RibosomeBindingSite { pub start: i64, pub end: i64, pub strand: i64, pub paired: i64, pub spacer: i64, pub score: f64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct GeneStart { pub orf: Orf, pub start_codon: String, pub site: Option<RibosomeBindingSite>, pub rbs: f64, pub coding: f64, pub score: f64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PredictedGene { pub best: GeneStart, pub alternatives: Vec<GeneStart>, pub in_training_set: bool, pub overlaps: Vec<String> }
impl PredictedGene {
    pub fn id(&self) -> String { orf_id(&self.best.orf) }
    pub fn score(&self) -> f64 { self.best.score }
}
pub fn orf_id(o: &Orf) -> String { format!("{}|{}|{}", o.strand, o.start, o.end) }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CodingModel {
    pub order: i64,
    #[serde(rename = "trainingORFs")] pub training_orfs: Vec<Orf>,
    pub training_bases: i64,
    pub background_bases: i64,
    pub pseudocount: f64,
    pub coding_counts: Vec<i64>,
    pub null_counts: Vec<i64>,
    pub table: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GenePrediction { pub model: CodingModel, pub genes: Vec<PredictedGene>, pub rejected: Vec<PredictedGene> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct GeneTrainingShortfall {
    pub molecule_length: i64,
    #[serde(rename = "trainingORFs")] pub training_orfs: Vec<Orf>,
    pub training_bases: i64,
    pub required_bases: i64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum GeneTrainingOutcome {
    #[serde(rename = "trained")] Trained { #[serde(rename = "_0")] model: CodingModel },
    #[serde(rename = "notEnoughData")] NotEnoughData { #[serde(rename = "_0")] shortfall: GeneTrainingShortfall },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum GeneFinderOutcome {
    #[serde(rename = "predicted")] Predicted { #[serde(rename = "_0")] prediction: GenePrediction },
    #[serde(rename = "notEnoughData")] NotEnoughData { #[serde(rename = "_0")] shortfall: GeneTrainingShortfall },
}

pub const HIGHEST_ORDER: i64 = 6;

const INDEX: [u8; 256] = {
    let mut t = [4u8; 256];
    let s = *b"ACGT";
    let mut i = 0;
    while i < 4 { t[s[i] as usize] = i as u8; t[(s[i] | 0x20) as usize] = i as u8; i += 1; }
    t
};
const LETTERS: [u8; 4] = *b"ACGT";

struct Strand { code: Vec<u8>, circular: bool }
impl Strand {
    fn new(bases: &[u8], circular: bool) -> Strand { Strand { code: bases.iter().map(|&b| INDEX[b as usize]).collect(), circular } }
    #[inline]
    fn at(&self, p: i64) -> usize {
        let n = self.code.len() as i64;
        if p >= 0 && p < n { return self.code[p as usize] as usize; }
        if !self.circular || n == 0 { return 4; }
        self.code[p.rem_euclid(n) as usize] as usize
    }
    #[inline]
    fn context(&self, p: i64, order: i64) -> Option<usize> {
        let mut ctx = 0usize;
        let mut back = order;
        while back >= 1 { let b = self.at(p - back); if b > 3 { return None; } ctx = ctx * 4 + b; back -= 1; }
        Some(ctx)
    }
}

struct Molecule { length: i64, circular: bool, forward: Strand, reverse: Strand }
impl Molecule {
    fn new(r: &SeqRecord) -> Molecule {
        Molecule { length: r.length(), circular: r.circular, forward: Strand::new(&r.bases, r.circular), reverse: Strand::new(&dna::reverse_complement(&r.bases), r.circular) }
    }
    fn strand(&self, sign: i64) -> &Strand { if sign > 0 { &self.forward } else { &self.reverse } }
    fn position(&self, o: &Orf) -> i64 { if o.strand > 0 { o.start } else { self.length - o.end } }
    fn forward_span(&self, p: i64, count: i64, sign: i64) -> (i64, i64) {
        let n = self.length;
        let mut lo = if sign > 0 { p } else { n - p - count };
        if self.circular { lo = lo.rem_euclid(n); }
        let hi = if lo + count > n { lo + count - n } else { lo + count };
        (lo, hi)
    }
    fn pieces(&self, o: &Orf) -> Vec<(i64, i64)> {
        if o.start + o.length <= self.length { vec![(o.start, o.start + o.length)] } else { vec![(o.start, self.length), (0, o.start + o.length - self.length)] }
    }
    fn overlap(&self, a: &Orf, b: &Orf) -> i64 {
        let mut total = 0;
        for x in self.pieces(a) { for y in self.pieces(b) { total += 0.max(x.1.min(y.1) - x.0.max(y.0)); } }
        total
    }
}

fn count(strand: &Strand, start: i64, length: i64, order: i64, counts: &mut [i64]) {
    let contexts = 1usize << (2 * order);
    for i in 0..length {
        let b = strand.at(start + i);
        if b < 4 { if let Some(ctx) = strand.context(start + i, order) { counts[(((i % 3) as usize) * contexts + ctx) * 4 + b] += 1; } }
    }
}

fn log_odds_table(order: i64, coding: &[i64], null: &[i64], pc: f64) -> Vec<f64> {
    let contexts = 1usize << (2 * order);
    let mut out = vec![0.0f64; 3 * contexts * 4];
    for ctx in 0..contexts {
        let null_sum: i64 = (0..4).map(|b| null[ctx * 4 + b]).sum();
        for phase in 0..3 {
            let row = (phase * contexts + ctx) * 4;
            let sum: i64 = (0..4).map(|b| coding[row + b]).sum();
            for b in 0..4 {
                let p_coding = (coding[row + b] as f64 + pc) / (sum as f64 + 4.0 * pc);
                let p_null = (null[ctx * 4 + b] as f64 + pc) / (null_sum as f64 + 4.0 * pc);
                out[row + b] = (p_coding / p_null).log2();
            }
        }
    }
    out
}

#[inline]
fn log_odds(table: &[f64], strand: &Strand, position: i64, phase: usize, order: i64) -> f64 {
    let b = strand.at(position);
    if b >= 4 { return 0.0; }
    let Some(ctx) = strand.context(position, order) else { return 0.0 };
    table[(phase * (1usize << (2 * order)) + ctx) * 4 + b]
}

impl CodingModel {
    fn new(order: i64, training_orfs: Vec<Orf>, training_bases: i64, background_bases: i64, pseudocount: f64, coding_counts: Vec<i64>, null_counts: Vec<i64>) -> Self {
        let table = log_odds_table(order, &coding_counts, &null_counts, pseudocount);
        CodingModel { order, training_orfs, training_bases, background_bases, pseudocount, coding_counts, null_counts, table }
    }
    pub fn contexts(&self) -> usize { 1usize << (2 * self.order) }
    pub fn coding_probability(&self, phase: usize, context: usize, base: usize) -> f64 {
        let row = (phase * self.contexts() + context) * 4;
        let sum: i64 = (0..4).map(|b| self.coding_counts[row + b]).sum();
        (self.coding_counts[row + base] as f64 + self.pseudocount) / (sum as f64 + 4.0 * self.pseudocount)
    }
    pub fn null_probability(&self, context: usize, base: usize) -> f64 {
        let row = context * 4;
        let sum: i64 = (0..4).map(|b| self.null_counts[row + b]).sum();
        (self.null_counts[row + base] as f64 + self.pseudocount) / (sum as f64 + 4.0 * self.pseudocount)
    }
    pub fn score(&self, o: &Orf, r: &SeqRecord) -> f64 {
        let m = Molecule::new(r);
        let strand = m.strand(o.strand);
        let first = m.position(o);
        let mut total = 0.0;
        let mut i = o.length - 4;
        while i >= 0 { total += log_odds(&self.table, strand, first + i, (i % 3) as usize, self.order); i -= 1; }
        total
    }
}

pub fn spacing_factor(spacer: i64, cfg: &GeneFinderSettings) -> f64 {
    let mut outside = 0;
    if spacer < cfg.spacer_best_min { outside = cfg.spacer_best_min - spacer; }
    if spacer > cfg.spacer_best_max { outside = spacer - cfg.spacer_best_max; }
    if outside == 0 { return 1.0; }
    if outside > cfg.spacer_tolerance { return 0.0; }
    1.0 - outside as f64 / (cfg.spacer_tolerance + 1) as f64
}

fn stop_key(o: &Orf) -> i64 { if o.strand > 0 { o.end } else { -o.start - 1 } }

fn start_codon(m: &Molecule, o: &Orf) -> String {
    let strand = m.strand(o.strand);
    let first = m.position(o);
    (0..3).map(|k| { let b = strand.at(first + k); if b < 4 { LETTERS[b] as char } else { 'N' } }).collect()
}

fn sd_motif(anti: &str) -> Vec<u8> {
    let a: Vec<u8> = dna::clean(anti).into_iter().filter(|&b| INDEX[b as usize] < 4).collect();
    dna::reverse_complement(&a).iter().map(|&b| INDEX[b as usize]).collect()
}

fn frames(r: &SeqRecord, m: &Molecule, cfg: &GeneFinderSettings) -> Vec<Vec<Orf>> {
    let s = OrfSettings { min_length: cfg.min_length.max(6), code: cfg.code, allow_alternative_starts: true, allow_nested: true, include_stop: true, must_terminate: true };
    let allowed: HashSet<String> = cfg.start_codons.iter().map(|c| c.to_uppercase().replace('U', "T")).collect();
    let mut groups: Vec<Vec<Orf>> = vec![];
    let mut slot: HashMap<i64, usize> = HashMap::new();
    for o in orf::find(r, &s) {
        if !allowed.is_empty() && !allowed.contains(&start_codon(m, &o)) { continue; }
        let key = stop_key(&o);
        match slot.get(&key) { Some(&i) => groups[i].push(o), None => { slot.insert(key, groups.len()); groups.push(vec![o]); } }
    }
    groups
}

/// The molecule GC threshold from which the training frames are checked by the GC of the third codon position. Only
/// for GC-rich molecules: on AT-rich genomes (H. pylori, 39 %; M. genitalium, 32 %) the mirrored rule "the third
/// position is the poorest" screened real genes out of the training set, and they then went into the shadows
/// (acceptance set, §4.2 and 4.12).
pub const FRAME_BIAS_GC: f64 = 0.6;

/// The G+C share of the molecule (over the known bases).
fn molecule_gc(m: &Molecule) -> f64 {
    let (mut gc, mut known) = (0i64, 0i64);
    for &c in &m.forward.code { if c < 4 { known += 1; if c == 1 || c == 2 { gc += 1; } } }
    if known == 0 { 0.5 } else { gc as f64 / known as f64 }
}

/// The G+C shares in the first, second and third codon positions of the frame (without the stop codon).
fn codon_gc(m: &Molecule, o: &Orf) -> [f64; 3] {
    let strand = m.strand(o.strand);
    let first = m.position(o);
    let (mut gc, mut known) = ([0i64; 3], [0i64; 3]);
    for i in 0..(o.length - 3).max(0) {
        let b = strand.at(first + i);
        if b < 4 { known[(i % 3) as usize] += 1; if b == 1 || b == 2 { gc[(i % 3) as usize] += 1; } }
    }
    [0, 1, 2].map(|k| if known[k] == 0 { 0.0 } else { gc[k] as f64 / known[k] as f64 })
}

/// GC bias across the codon positions (Bibb, Findlay, Johnson 1984, Gene 30:157; likewise Prodigal: Hyatt et al.
/// 2010): in the genes of GC-rich genomes the third codon position is the most GC-rich. In shadow frames (the
/// opposite strand, a frame shift) the first or the second position of the real gene lands in third place, so the
/// rule screens them out of the training set. Below `FRAME_BIAS_GC` the rule is not applied: in AT-rich genomes the
/// bias is weaker and ambiguous (the second codon position is GC-poor anyway), and the mirrored rule lost real genes.
fn frame_bias_ok(m: &Molecule, o: &Orf, molecule: f64) -> bool {
    if molecule < FRAME_BIAS_GC { return true; }
    let g = codon_gc(m, o);
    g[2] > g[0] && g[2] > g[1]
}

fn train_groups(m: &Molecule, groups: &[Vec<Orf>], cfg: &GeneFinderSettings) -> GeneTrainingOutcome {
    let pick = |filter: bool, gc: f64| -> Vec<Orf> {
        let mut chosen: Vec<Orf> = vec![];
        for g in groups {
            let Some(longest) = g.first() else { continue };
            if longest.length < cfg.training_min_length { continue; }
            if filter && !frame_bias_ok(m, longest, gc) { continue; }
            if chosen.iter().all(|t| m.overlap(t, longest) <= cfg.max_overlap) { chosen.push(*longest); }
        }
        chosen
    };
    // With overlap resolution (§4.2) the training frames first pass the GC bias check; if there is too little data
    // after it, the previous selection is used.
    let gc = molecule_gc(m);
    let mut chosen = if cfg.resolve_overlaps && gc >= FRAME_BIAS_GC { pick(true, gc) } else { vec![] };
    if chosen.iter().map(|o| o.length - 3).sum::<i64>() < cfg.min_training_bases.max(1) { chosen = pick(false, gc); }
    let bases: i64 = chosen.iter().map(|o| o.length - 3).sum();
    if !(bases > 0 && bases >= cfg.min_training_bases) {
        return GeneTrainingOutcome::NotEnoughData { shortfall: GeneTrainingShortfall { molecule_length: m.length, training_orfs: chosen, training_bases: bases, required_bases: cfg.min_training_bases } };
    }
    let mut order = 0.max(cfg.max_order.min(HIGHEST_ORDER));
    while order > 0 && bases < cfg.min_observations_per_context * 3 * (1 << (2 * order)) { order -= 1; }
    let contexts = 1usize << (2 * order);
    let mut coding = vec![0i64; 3 * contexts * 4];
    for o in &chosen { count(m.strand(o.strand), m.position(o), o.length - 3, order, &mut coding); }
    let mut null = vec![0i64; contexts * 4];
    let mut seen = 0i64;
    for strand in [&m.forward, &m.reverse] {
        for p in 0..m.length {
            let b = strand.at(p);
            if b < 4 { if let Some(ctx) = strand.context(p, order) { null[ctx * 4 + b] += 1; seen += 1; } }
        }
    }
    let pc = if cfg.pseudocount > 0.0 { cfg.pseudocount } else { 1.0 };
    GeneTrainingOutcome::Trained { model: CodingModel::new(order, chosen, bases, seen, pc, coding, null) }
}

pub fn train(r: &SeqRecord, cfg: &GeneFinderSettings) -> GeneTrainingOutcome {
    let m = Molecule::new(r);
    let g = frames(r, &m, cfg);
    train_groups(&m, &g, cfg)
}

fn binding(m: &Molecule, o: &Orf, motif: &[u8], cfg: &GeneFinderSettings) -> Option<RibosomeBindingSite> {
    let mm = motif.len() as i64;
    let need = cfg.min_paired.max(1);
    let nearest = 0.max(cfg.spacer_best_min - cfg.spacer_tolerance);
    let farthest = cfg.spacer_best_max + cfg.spacer_tolerance;
    if !(m.length > 0 && mm >= need && nearest <= farthest) { return None; }
    let strand = m.strand(o.strand);
    let start = m.position(o);
    let mut found = false;
    let (mut best_score, mut best_paired, mut best_spacer, mut best_at) = (0.0f64, 0i64, 0i64, 0i64);
    for spacer in nearest..=farthest {
        let factor = spacing_factor(spacer, cfg);
        if factor <= 0.0 { continue; }
        let first = start - spacer - mm;
        let (mut run, mut longest, mut longest_end) = (0i64, 0i64, 0i64);
        for j in 0..mm {
            if strand.at(first + j) == motif[j as usize] as usize { run += 1; if run > longest { longest = run; longest_end = j; } } else { run = 0; }
        }
        if longest < need { continue; }
        let score = longest as f64 * factor;
        if !found || score > best_score || (score == best_score && longest > best_paired) {
            found = true; best_score = score; best_paired = longest; best_spacer = spacer; best_at = first + longest_end - longest + 1;
        }
    }
    if !found { return None; }
    let span = m.forward_span(best_at, best_paired, o.strand);
    Some(RibosomeBindingSite { start: span.0, end: span.1, strand: o.strand, paired: best_paired, spacer: best_spacer, score: best_score })
}

pub fn binding_site(o: &Orf, r: &SeqRecord, cfg: &GeneFinderSettings) -> Option<RibosomeBindingSite> {
    binding(&Molecule::new(r), o, &sd_motif(&cfg.anti_sd), cfg)
}

pub fn find(r: &SeqRecord, cfg: &GeneFinderSettings) -> GeneFinderOutcome {
    let m = Molecule::new(r);
    let groups = frames(r, &m, cfg);
    let model = match train_groups(&m, &groups, cfg) {
        GeneTrainingOutcome::NotEnoughData { shortfall } => return GeneFinderOutcome::NotEnoughData { shortfall },
        GeneTrainingOutcome::Trained { model } => model,
    };
    let motif = sd_motif(&cfg.anti_sd);
    let trained: HashSet<i64> = model.training_orfs.iter().map(stop_key).collect();
    // The groups are scored in parallel: each one is independent of the others.
    let mut candidates: Vec<(Vec<GeneStart>, bool)> = crate::par::map(&groups, |group| {
        let longest = group[0];
        let strand = m.strand(longest.strand);
        let first = m.position(&longest);
        let in_training = trained.contains(&stop_key(&longest));
        let own_table;
        let table: &[f64] = if in_training && cfg.leave_one_out {
            let mut own = vec![0i64; model.coding_counts.len()];
            count(strand, first, longest.length - 3, model.order, &mut own);
            let rest: Vec<i64> = model.coding_counts.iter().zip(&own).map(|(a, b)| a - b).collect();
            own_table = log_odds_table(model.order, &rest, &model.null_counts, model.pseudocount);
            &own_table
        } else { &model.table };
        let codons = (longest.length - 3) / 3;
        let mut suffix = vec![0.0f64; codons as usize + 1];
        let mut c = codons - 1;
        while c >= 0 {
            let mut sum = 0.0;
            for k in 0..3 { sum += log_odds(table, strand, first + c * 3 + k, k as usize, model.order); }
            suffix[c as usize] = suffix[c as usize + 1] + sum;
            c -= 1;
        }
        let starts: Vec<GeneStart> = group.iter().map(|o| {
            let coding = suffix[((longest.length - o.length) / 3) as usize];
            let site = binding(&m, o, &motif, cfg);
            let rbs = site.as_ref().map_or(0.0, |s| s.score);
            GeneStart { orf: *o, start_codon: start_codon(&m, o), site, rbs, coding, score: cfg.coding_weight * coding + cfg.rbs_weight * rbs }
        }).collect();
        (starts, in_training)
    });
    if cfg.start_weight > 0.0 { start_model(&m, &mut candidates, &motif, cfg); }
    let mut scored: Vec<PredictedGene> = candidates.into_iter().map(|(mut starts, in_training)| {
        starts.sort_by(|a, b| (b.score, b.orf.length).partial_cmp(&(a.score, a.orf.length)).unwrap_or(std::cmp::Ordering::Equal));
        let best = starts.remove(0);
        PredictedGene { best, alternatives: starts, in_training_set: in_training, overlaps: vec![] }
    }).collect();
    let by_score = |a: &PredictedGene, b: &PredictedGene| (b.score(), b.best.orf.length, a.best.orf.start, b.best.orf.strand)
        .partial_cmp(&(a.score(), a.best.orf.length, b.best.orf.start, a.best.orf.strand)).unwrap_or(std::cmp::Ordering::Equal);
    scored.sort_by(by_score);
    let mut genes: Vec<PredictedGene> = vec![];
    let mut rejected = vec![];
    if !cfg.resolve_overlaps {
        for g in scored {
            if !(g.score() > cfg.min_score) { rejected.push(g); continue; }
            let over: Vec<String> = genes.iter().filter(|b| m.overlap(&b.best.orf, &g.best.orf) > cfg.max_overlap).map(|b| b.id()).collect();
            genes.push(PredictedGene { overlaps: over, ..g });
        }
        return GeneFinderOutcome::Predicted { prediction: GenePrediction { model, genes, rejected } };
    }
    // Overlap resolution. Greedy selection by the total score let a long frame of the opposite strand through: in
    // genomes with high GC it collects more than the real gene. Therefore, as in Glimmer (Delcher et al. 2007), the
    // stretch of every candidate is read in all six frames: if another frame codes better according to the model, the
    // candidate is a shadow of the gene of that frame. The rest are selected by score, as before: on a conflict the
    // candidate with the higher score is kept. Selection by score density (per nucleotide) was tested on five RefSeq
    // genomes and lost about 1 % of the genes in E. coli, M. tuberculosis and S. aureus.
    let shadow: Vec<bool> = crate::par::map(&scored, |g| is_shadow(&m, &model, &g.best.orf));
    let mut order: Vec<usize> = (0..scored.len()).collect();
    order.sort_by(|&a, &b| shadow[a].cmp(&shadow[b]).then_with(|| by_score(&scored[a], &scored[b])));
    let mut taken: Vec<Orf> = vec![];
    let mut accepted: Vec<(usize, Vec<String>)> = vec![];
    let mut lost: Vec<(usize, Vec<String>)> = vec![];
    let ids: Vec<String> = scored.iter().map(|g| g.id()).collect();
    // An overlap with an accepted gene is allowed according to their mutual arrangement, as in Prodigal (Hyatt et al.
    // 2010): on the same strand — up to `SAME_STRAND_OVERLAP` (60 nt, as in Prodigal), with facing 3′ ends — up to
    // `TAIL_OVERLAP`, with 5′ ends — up to `max_overlap`. The previous single threshold of 30 nt rejected real
    // neighbouring genes (acceptance set, §4.2: M. genitalium MG_RS00165 — 32 nt with facing 3′ ends).
    let mut moved: Vec<(usize, GeneStart)> = vec![];
    for &k in &order {
        let g = &scored[k];
        if !(g.score() > cfg.min_score) { lost.push((k, vec![])); continue; }
        let clash = conflicts(&m, &taken, &g.best.orf, cfg);
        if cfg.alternative_starts && !shadow[k] && !clash.is_empty() {
            // Another start of the same gene can remove the conflict: the greedy choice of the best start by score
            // knew nothing about the neighbours (MG_RS00135: the core's start 15 nt earlier than RefSeq, an overlap
            // of 35 nt instead of 20). The best by score among the starts with no conflict and a score above the
            // threshold is taken.
            if let Some(alt) = g.alternatives.iter().filter(|a| a.score > cfg.min_score && a.orf.length < g.best.orf.length)
                .find(|a| conflicts(&m, &taken, &a.orf, cfg).is_empty()) {
                moved.push((k, alt.clone()));
                taken.push(alt.orf);
                accepted.push((k, vec![]));
                continue;
            }
        }
        let over: Vec<String> = clash.iter().map(|&i| ids[accepted[i].0].clone()).collect();
        if shadow[k] || !over.is_empty() { lost.push((k, over)); continue; }
        taken.push(g.best.orf);
        accepted.push((k, vec![]));
    }
    for (k, alt) in moved {
        let g = &mut scored[k];
        let old = std::mem::replace(&mut g.best, alt.clone());
        g.alternatives.retain(|a| a.orf != alt.orf);
        g.alternatives.insert(0, old);
    }
    let mut keep: Vec<Option<PredictedGene>> = scored.into_iter().map(Some).collect();
    for (k, over) in accepted { let g = keep[k].take().unwrap(); genes.push(PredictedGene { overlaps: over, ..g }); }
    for (k, over) in lost { let g = keep[k].take().unwrap(); rejected.push(PredictedGene { overlaps: over, ..g }); }
    genes.sort_by(by_score);
    rejected.sort_by(by_score);
    GeneFinderOutcome::Predicted { prediction: GenePrediction { model, genes, rejected } }
}

/// Weight of the start model in the overall score, bits per bit of feature weight. In Prodigal (Hyatt et al. 2010,
/// BMC Bioinformatics 11:119) st_wt = 4.35 with its own coding model (hexamers); here the coding model is a different
/// one, and the weight was chosen from the acceptance set: over 70 windows of eight genomes the exact start at weights
/// 2, 3 and 4.35 came to 0.863, 0.866 and 0.861 (Prodigal 0.880; the previous score 0.787), that is, within these
/// limits the weight has almost no effect.
pub const START_WEIGHT: f64 = 3.0;
/// The default value of `rbs_weight`: with it the binding site enters the start model at full weight.
const RBS_WEIGHT_DEFAULT: f64 = 2.0;
/// The number of training passes for the start weights (Prodigal: 10).
const START_ITERATIONS: usize = 10;
/// The strength of the prior weights, in genes: when training on N genes the prior weights enter as
/// `START_PRIOR_GENES` chosen starts. For a genome (hundreds of training genes) they have almost no effect; for a
/// plasmid with three to five training frames they determine the answer, as otherwise weights from three genes would
/// be random.
const START_PRIOR_GENES: f64 = 20.0;
/// The prior weights, bits (log2 of the ratio of shares): the mean trained weights over the eight RefSeq genomes of
/// the acceptance set (M. genitalium, E. coli, H. pylori, M. tuberculosis, B. subtilis, P. aeruginosa, S. coelicolor,
/// S. aureus; GC 32–72 %). Codons: ATG, GTG, TTG, other.
const PRIOR_CODON: [f64; 4] = [1.15, -1.70, -1.97, -1.97];
/// There is no binding site.
const PRIOR_SITE_NONE: f64 = -2.31;
/// The binding site: rows — length class 3, 4, 5, 6; columns — the number of bases between the site and the start:
/// 5–10, 3–4, 11–12, 13–15.
const PRIOR_SITE: [[f64; 4]; 4] = [[0.11, -1.69, -0.96, -2.10], [2.20, 0.96, 0.76, -0.68], [3.40, 3.39, 2.22, 1.06], [3.73, 4.25, 3.24, 2.67]];
const SITE_BINS: usize = 17;

fn codon_bin(s: &GeneStart) -> usize { match s.start_codon.as_str() { "ATG" => 0, "GTG" => 1, "TTG" => 2, _ => 3 } }

/// The core of the Shine–Dalgarno motif for the start model: the most G-rich window of six bases (the first of the
/// equal ones). For the default motif TAAGGAGGT this is AGGAGG — the Prodigal motif.
fn sd_core(motif: &[u8]) -> Vec<u8> {
    if motif.len() <= 6 { return motif.to_vec(); }
    let g = |w: &[u8]| w.iter().filter(|&&b| b == 2).count();
    let mut best = 0;
    for i in 1..=motif.len() - 6 { if g(&motif[i..i + 6]) > g(&motif[best..best + 6]) { best = i; } }
    motif[best..best + 6].to_vec()
}

/// Cells of the binding site in front of the start (a bit mask; bit 0 — there is no site), as in Prodigal (node.c:
/// shine_dalgarno_exact, shine_dalgarno_mm): an exact piece of the core 3–6 long — length class 3–6; a piece 5 or 6
/// long with one substitution that is not at an edge — class 3 or 4; between the piece and the start codon 3–15
/// bases, four distance classes. The previous feature (no fewer than four paired in a row) did not see sites of three
/// bases or sites with a substitution: in 68 % of the genes where Prodigal gave the right start and the core did not,
/// the right start "had no" site.
fn site_mask(m: &Molecule, o: &Orf, core: &[u8]) -> u32 {
    let strand = m.strand(o.strand);
    let start = m.position(o);
    let n = core.len() as i64;
    let mut mask = 0u32;
    for len in 3..=n.min(6) {
        for off in 0..=(n - len) {
            for gap in 4..=15i64 {
                let first = start - gap - len;
                let (mut wrong, mut inner) = (0, true);
                for k in 0..len {
                    if strand.at(first + k) != core[(off + k) as usize] as usize { wrong += 1; if k == 0 || k == len - 1 { inner = false; } }
                }
                let class = if wrong == 0 { len } else if wrong == 1 && inner && len >= 5 { len - 2 } else { continue };
                let distance = if gap < 5 { 1 } else if gap <= 10 { 0 } else if gap <= 12 { 2 } else { 3 };
                mask |= 1 << (1 + (class - 3) * 4 + distance);
            }
        }
    }
    if mask == 0 { 1 } else { mask }
}

/// The cell of a start: among those found in front of it — the one with the greater weight (as in Prodigal); on a
/// tie — the longer one, and the one closer to the best distance.
fn best_bin(mask: u32, weights: &[f64]) -> usize {
    if mask & 1 != 0 { return 0; }
    let mut best = usize::MAX;
    for class in (0..4).rev() {
        for distance in 0..4 {
            let b = 1 + class * 4 + distance;
            if mask >> b & 1 == 1 && (best == usize::MAX || weights[b] > weights[best]) { best = b; }
        }
    }
    if best == usize::MAX { 0 } else { best }
}

/// The weight of a feature cell, bits: log2(the cell's share among the chosen starts / its share among all the starts
/// of the training genes). The share among the chosen ones is smoothed by the prior distribution p0 ∝ q · 2^w0 with a
/// strength of `START_PRIOR_GENES` genes; a cell that does not occur in the training genes gets the prior weight.
fn feature_weights(real: &[f64], all: &[f64], prior: &[f64], clamp: f64) -> Vec<f64> {
    let (nr, nb): (f64, f64) = (real.iter().sum(), all.iter().sum());
    if nb <= 0.0 { return prior.iter().map(|w| w.clamp(-clamp, clamp)).collect(); }
    let q: Vec<f64> = all.iter().map(|a| a / nb).collect();
    let z: f64 = q.iter().zip(prior).map(|(q, w)| q * w.exp2()).sum();
    (0..real.len()).map(|k| {
        if q[k] <= 0.0 || z <= 0.0 { return prior[k].clamp(-clamp, clamp); }
        let p0 = q[k] * prior[k].exp2() / z;
        (((real[k] + START_PRIOR_GENES * p0) / (nr + START_PRIOR_GENES)) / q[k]).log2().clamp(-clamp, clamp)
    }).collect()
}

/// The start model (review, §4.12): recomputes the `score` of every start of every group. The previous score — the
/// sum of the coding score from the start and of the binding site score with a constant weight — chose GTG and TTG
/// where the gene begins with ATG, and frames that were too short. Here, as in Prodigal (Hyatt et al. 2010; node.c:
/// raw_coding_score, train_starts_sd), everything is in bits:
///
/// 1. The coding score of the start with two corrections. A start upstream of which, in the same frame, there is a
///    start with a greater coding score is penalised by that difference (coding is still growing to the left — the
///    real start is upstream). A length correction is added to the score: the log2 odds that a frame of that many
///    codons without a stop is not random, relative to a frame of 80 codons (the probability of a stop codon — from
///    the GC of the molecule and the genetic code); a start shorter than the longest one loses as much again.
/// 2. The weights of the start codon and of the ribosome binding site (`site_mask`) are trained on the molecule
///    itself: on the training frames of the coding model the best start is chosen, the shares of codons and of
///    binding site cells among the chosen starts and among all starts of those genes are counted, and the weight is
///    the log2 of the ratio of the shares (no more than 4 nats in absolute value); `START_ITERATIONS` passes.
/// 3. Start score = the corrected coding score + `start_weight` · (codon weight + binding site weight).
///
/// The base composition in front of the start (Prodigal's third term) is not taken into account: in the prototype it
/// gave no gain.
fn start_model(m: &Molecule, groups: &mut [(Vec<GeneStart>, bool)], motif: &[u8], cfg: &GeneFinderSettings) {
    let ln2 = std::f64::consts::LN_2;
    let gc = molecule_gc(m);
    let code = GeneticCode::with(cfg.code);
    let p = |b: u8| if b == b'G' || b == b'C' { gc / 2.0 } else { (1.0 - gc) / 2.0 };
    let mut stop = 0.0;
    for &a in b"ACGT" { for &b in b"ACGT" { for &c in b"ACGT" { if code.is_stop(a, b, c) { stop += p(a) * p(b) * p(c); } } } }
    let no_stop = (1.0 - stop).clamp(0.5, 1.0 - 1e-9);
    let chance = |codons: f64| { let q = no_stop.powf(codons); ((1.0 - q) / q).log2() };
    let (base, long) = (chance(80.0), chance(1000.0));
    let adjusted: Vec<Vec<f64>> = groups.iter().map(|(starts, _)| {
        let mut order: Vec<usize> = (0..starts.len()).collect();
        order.sort_by(|&a, &b| starts[b].orf.length.cmp(&starts[a].orf.length));
        let mut out = vec![0.0; starts.len()];
        let (mut best_coding, mut best_length) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for k in order {
            let mut c = cfg.coding_weight * starts[k].coding;
            if c > best_coding { best_coding = c; } else { c -= best_coding - c; }
            let codons = starts[k].orf.length as f64 / 3.0;
            let mut l = if codons > 1000.0 { (long - base) * (codons - 80.0) / 920.0 } else { chance(codons) - base };
            if l > best_length { best_length = l; } else { l -= (best_length - l).min(l).max(0.0); }
            if l > 3.0 / ln2 && c < 0.5 * l { c = 0.5 * l; }
            out[k] = c + l;
        }
        out
    }).collect();
    let core = sd_core(motif);
    let bins: Vec<Vec<(usize, u32)>> = crate::par::map(&groups[..], |g| g.0.iter().map(|s| (codon_bin(s), site_mask(m, &s.orf, &core))).collect());
    let mut prior_site = vec![PRIOR_SITE_NONE; SITE_BINS];
    for (class, row) in PRIOR_SITE.iter().enumerate() { for (distance, w) in row.iter().enumerate() { prior_site[1 + class * 4 + distance] = *w; } }
    let site_share = if cfg.rbs_weight > 0.0 { cfg.rbs_weight / RBS_WEIGHT_DEFAULT } else { 0.0 };
    let clamp = 4.0 / ln2;
    let score = |g: usize, k: usize, codon: &[f64], site: &[f64]| adjusted[g][k] + cfg.start_weight * (codon[bins[g][k].0] + site_share * site[best_bin(bins[g][k].1, site)]);
    let training: Vec<usize> = (0..groups.len()).filter(|&g| groups[g].1).collect();
    let mut codon_w = vec![0.0f64; 4];
    let mut site_w = vec![0.0f64; SITE_BINS];
    for _ in 0..START_ITERATIONS {
        let (mut real_c, mut all_c) = (vec![0.0f64; 4], vec![0.0f64; 4]);
        let (mut real_s, mut all_s) = (vec![0.0f64; SITE_BINS], vec![0.0f64; SITE_BINS]);
        for &g in &training {
            let starts = &groups[g].0;
            if starts.is_empty() { continue; }
            let mut best = 0;
            for k in 1..starts.len() {
                let (a, b) = (score(g, k, &codon_w, &site_w), score(g, best, &codon_w, &site_w));
                if a > b || (a == b && starts[k].orf.length > starts[best].orf.length) { best = k; }
            }
            real_c[bins[g][best].0] += 1.0;
            real_s[best_bin(bins[g][best].1, &site_w)] += 1.0;
            for k in 0..starts.len() { all_c[bins[g][k].0] += 1.0; all_s[best_bin(bins[g][k].1, &site_w)] += 1.0; }
        }
        codon_w = feature_weights(&real_c, &all_c, &PRIOR_CODON, clamp);
        site_w = feature_weights(&real_s, &all_s, &prior_site, clamp);
    }
    let scores: Vec<Vec<f64>> = (0..groups.len()).map(|g| (0..groups[g].0.len()).map(|k| score(g, k, &codon_w, &site_w)).collect()).collect();
    for (g, (starts, _)) in groups.iter_mut().enumerate() { for (k, s) in starts.iter_mut().enumerate() { s.score = scores[g][k]; } }
}

/// The overlap on one strand that is allowed between genes (Prodigal: 60 nt).
pub const SAME_STRAND_OVERLAP: i64 = 60;
/// Overlap of genes of opposite strands with facing 3′ ends. Prodigal allows 200 nt, but with greedy selection by
/// score alone such a threshold lets shadows through on GC-rich genomes: on the acceptance set, §4.2, 200 nt gave
/// 1007/1034 affected at 321/339 controls, 90 nt — 1002 at 338, 60 nt — 992 at 339 (all the controls intact).
pub const TAIL_OVERLAP: i64 = 60;

/// The numbers of the accepted genes (in `taken` order) with which the frame `o` overlaps by more than allowed.
fn conflicts(m: &Molecule, taken: &[Orf], o: &Orf, cfg: &GeneFinderSettings) -> Vec<usize> {
    taken.iter().enumerate().filter(|(_, t)| m.overlap(t, o) > allowed_overlap(t, o, cfg)).map(|(i, _)| i).collect()
}

/// The overlap allowed between an accepted gene `a` and a candidate `b`, from their mutual arrangement.
fn allowed_overlap(a: &Orf, b: &Orf, cfg: &GeneFinderSettings) -> i64 {
    if a.strand == b.strand { return cfg.same_strand_overlap.max(cfg.max_overlap); }
    let (plus, minus) = if a.strand > 0 { (a, b) } else { (b, a) };
    // The 3′ end of a "+" gene is on the right, of a "−" gene on the left: they overlap with facing 3′ ends when
    // "+" begins further left.
    if plus.start < minus.start { cfg.tail_overlap.max(cfg.max_overlap) } else { cfg.max_overlap }
}

/// Shadow: on the stretch of frame `o` (without the stop codon) one of the five other frames of the two strands
/// scores higher according to the model than the frame itself.
fn is_shadow(m: &Molecule, model: &CodingModel, o: &Orf) -> bool {
    let length = o.length - 3;
    if length <= 0 { return false; }
    let first = m.position(o);
    let other = m.length - first - length;
    let frame = |sign: i64, from: i64, shift: i64| -> f64 {
        let strand = m.strand(sign);
        let mut total = 0.0;
        for i in 0..length { total += log_odds(&model.table, strand, from + i, ((i + 3 - shift) % 3) as usize, model.order); }
        total
    };
    let own = frame(o.strand, first, 0);
    for (sign, from) in [(o.strand, first), (-o.strand, other)] {
        for shift in 0..3 {
            if sign == o.strand && shift == 0 { continue; }
            if frame(sign, from, shift) > own { return true; }
        }
    }
    false
}

#[cfg(test)]
mod start_model_tests {
    use super::*;

    fn mask_of(upstream: &str) -> u32 {
        // 40 nt before the start, then the frame ATG…TAA
        let pad = "C".repeat(40 - upstream.len());
        let bases = format!("{pad}{upstream}ATG{}TAA", "GCT".repeat(60));
        let m = Molecule { length: bases.len() as i64, circular: false, forward: Strand::new(bases.as_bytes(), false), reverse: Strand::new(&dna::reverse_complement(bases.as_bytes()), false) };
        let o = Orf { start: 40, end: bases.len() as i64, strand: 1, frame: 1, length: bases.len() as i64 - 40, terminated: true };
        site_mask(&m, &o, &sd_core(&sd_motif("ACCTCCTTA")))
    }
    fn bit(class: usize, distance: usize) -> u32 { 1 << (1 + (class - 3) * 4 + distance) }

    /// Binding site cells: the core AGGAGG, the length class and the distance class, as in Prodigal (review, §4.12).
    #[test]
    fn site_cells_follow_motif_length_and_distance() {
        assert_eq!(sd_core(&sd_motif("ACCTCCTTA")), vec![0, 2, 2, 0, 2, 2], "motif core — AGGAGG");
        assert_eq!(mask_of("CCCCCCCCCC"), 1, "no region");
        // AGGAGG and 7 nt to the start: class 6, distance 5–10; its pieces also give lower classes
        let full = mask_of("AGGAGGCCCCCCC");
        assert!(full & bit(6, 0) != 0 && full & 1 == 0, "{full:b}");
        // GGA and 4 nt to the start: class 3, distance 3–4
        assert_eq!(mask_of("GGACCCC"), bit(3, 1));
        // AGGTGG (one substitution inside) and 6 nt: class 4, distance 5–10; the exact piece AGG — class 3, distance 5–10 (9 nt)
        let mm = mask_of("AGGTGGCCCCCC");
        assert!(mm & bit(4, 0) != 0 && mm & bit(3, 0) != 0 && mm & bit(6, 0) == 0, "{mm:b}");
        // beyond 15 nt the site is not counted
        assert_eq!(mask_of("AGGAGGCCCCCCCCCCCCCCCC"), 1);
    }

    /// Without training data the weights equal the prior ones; with data — log2 of the ratio of shares, with smoothing.
    #[test]
    fn weights_fall_back_to_prior() {
        let prior = [1.0, -1.0];
        assert_eq!(feature_weights(&[0.0, 0.0], &[0.0, 0.0], &prior, 5.0), prior.to_vec());
        let w = feature_weights(&[900.0, 100.0], &[5000.0, 5000.0], &prior, 5.0);
        assert!((w[0] - (0.9f64 / 0.5).log2()).abs() < 0.05 && (w[1] - (0.1f64 / 0.5).log2()).abs() < 0.2, "{w:?}");
    }
}
