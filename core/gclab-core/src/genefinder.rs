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
    /// How many training passes to make (`PASSES`; 1 — train once on the long frames; 2 — retrain on the genes of
    /// the first pass, §4.13).
    pub passes: i64,
    /// Weight of the junction term of the chain (§4.18), bits per bit: how a neighbouring pair of genes is arranged
    /// (same strand, 5′ ends facing, 3′ ends facing) and how far apart they are, against a random arrangement. The
    /// shares are taken from the previous pass, so this needs `passes` ≥ 2 and the chain (`JUNCTION`; 0 — no
    /// junction term).
    pub junction: f64,
    /// Exact chain of genes (§4.17): instead of the greedy pass the set of genes with the greatest total score is
    /// chosen, over all sets in which neighbouring genes keep the allowed overlap; the start of each gene is chosen in
    /// the same step (on by default). Off — the earlier greedy pass, which keeps the best-scoring gene first and
    /// drops whatever conflicts with it.
    pub chain: bool,
    /// How many coding classes to train (§4.16): 1 — one model for the whole molecule, as before; 2 — a typical and
    /// an atypical class (recently acquired genes have a codon usage of their own; GeneMark.hmm, Lukashin & Borodovsky
    /// 1998, keeps a second model for them). A candidate is scored by the class that fits it best.
    pub components: i64,
    /// Interpolated coding model (§4.15): a rare context backs off to a shorter one instead of the order of the whole
    /// model being lowered. Off — the fixed order of `max_order` as before.
    pub interpolate: bool,
    /// Weight of the empirical length prior (§4.14), bits per bit: from the second pass on, the score of a start gets
    /// `length_prior · log2(p/(1−p))`, where p is the share of the candidate frames of that length class which the
    /// previous pass accepted (`LENGTH_PRIOR`). 0 — no prior. 1 — the full Bayesian correction.
    pub length_prior: f64,
    /// Weight of the trained start model (`START_WEIGHT`; review, §4.12). Greater than zero — the start is chosen by
    /// the coding score with corrections and by the weights of the start codon and of the ribosome binding site,
    /// trained on the molecule itself (see `start_model`); `rbs_weight` then sets only the share of the binding site
    /// relative to the default value (0 — do not take it into account). Zero — the previous score
    /// `coding_weight · coding + rbs_weight · rbs`.
    pub start_weight: f64,
    /// Weight of the upstream composition (§4.19), bits per bit: from the second pass on, the score of a start gets
    /// `upstream_weight · Σ log2(p_i(b)/q(b))` over the bases at −1, −2 and −15…−44 before the start codon, where
    /// p_i is the base composition at that position before the genes of the previous pass and q the composition of
    /// the molecule (`UPSTREAM_WEIGHT`; 0 — off).
    pub upstream_weight: f64,
    /// Count the length prior by frame (§4.14, on by default): each frame is one candidate, in the class of its longest
    /// start, and every start of the frame gets the prior of that class, so the prior judges whether the frame holds a
    /// gene and leaves the choice of start to the start model. Off — every start of every frame is a candidate of its
    /// own length class; a medium-length gene then competed with all the inner starts of the long genes, and its
    /// prior came out several bits too low.
    pub prior_per_frame: bool,
    /// Scale the start evidence of short genes (§4.21, on by default), as Prodigal does: for a gene of n nt below
    /// `SHORT_START` a positive part (start codon, binding site, upstream composition) is multiplied by n/`SHORT_START`
    /// and a negative one by `SHORT_START`/n, so a short frame cannot ride in on its start alone.
    pub short_start_scaling: bool,
    /// Share λ of the background in the tempered dicodon score of the candidates (§4.24, `DICODON_MIX`). Zero turns the
    /// dicodon score off, and the candidates are scored by the Markov model as before.
    pub dicodon_mix: f64,
    /// How the model is obtained (§4.25): `single` — trained on the molecule itself, as before; `pretrained` — the
    /// ready models trained on whole genomes; `auto` — the ready models for a molecule shorter than
    /// `AUTO_SELF_TRAINING` (100 kb) or one too short to train on, otherwise the molecule itself.
    pub mode: GeneFinderMode,
}

/// See `GeneFinderSettings::mode`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "camelCase")]
pub enum GeneFinderMode { Single, Pretrained, #[default] Auto }

impl Default for GeneFinderSettings {
    fn default() -> Self {
        GeneFinderSettings { code: 11, start_codons: vec!["ATG".into(), "GTG".into(), "TTG".into()], min_length: MIN_LENGTH, anti_sd: "ACCTCCTTA".into(),
            min_paired: 4, spacer_best_min: 4, spacer_best_max: 8, spacer_tolerance: 4, training_min_length: 600, max_overlap: 30,
            min_training_bases: 1500, max_order: 2, min_observations_per_context: 50, pseudocount: 1.0, leave_one_out: true,
            coding_weight: 1.0, rbs_weight: 2.0, min_score: MIN_SCORE, resolve_overlaps: true,
            same_strand_overlap: SAME_STRAND_OVERLAP, tail_overlap: TAIL_OVERLAP, alternative_starts: true, start_weight: START_WEIGHT, passes: PASSES, length_prior: LENGTH_PRIOR, interpolate: false, components: 1, chain: true, junction: JUNCTION, upstream_weight: UPSTREAM_WEIGHT, prior_per_frame: true, short_start_scaling: true, dicodon_mix: DICODON_MIX, mode: GeneFinderMode::Auto }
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
pub struct GenePrediction {
    pub model: CodingModel,
    pub genes: Vec<PredictedGene>,
    pub rejected: Vec<PredictedGene>,
    /// Set when the genes were found with a ready model trained on another genome (§4.25), because the molecule is
    /// too short to train on; absent for a molecule trained on itself, so that answer stays as it was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pretrained: Option<PretrainedChoice>,
}

/// Which ready model a short molecule was read with (§4.25), and the total score that chose it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PretrainedChoice { pub name: String, pub accession: String, pub gc: f64, pub value: f64, pub tried: i64 }

/// A gene model trained on one whole genome and kept for molecules too short to train on (§4.25): plasmids, phages,
/// contigs. It holds what the second pass of the self-trained finder learns from its genome — the coding scores, the
/// start model, the upstream composition, the length prior and the junction term — so that a short molecule can be
/// read exactly as that genome's own genes were, only with these parameters given instead of learned. All weights
/// are in bits; the length prior and the junction term are stored at weight 1 and multiplied by the settings' weights
/// when used.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct GenomeModel {
    pub name: String,
    pub accession: String,
    /// The genetic code the genome was trained with.
    pub code: i64,
    /// The G+C share of the genome; also the background of the upstream composition.
    pub gc: f64,
    /// Order and log-odds table of the Markov coding model (one class, 3 phases × contexts × 4 bases), for the
    /// shadow test.
    pub order: i64,
    pub markov: Vec<f64>,
    /// The tempered dicodon weight of every hexamer (4096), §4.24.
    pub dicodon: Vec<f64>,
    /// Start codon weights (ATG, GTG, TTG, other) and binding site weights (`SITE_BINS` cells), §4.12.
    pub start_codon: Vec<f64>,
    pub site: Vec<f64>,
    /// Base counts at the `UPSTREAM` positions before the genes (`UPSTREAM.len()` × 4), §4.19.
    pub upstream: Vec<f64>,
    /// The length prior at weight 1 (`PRIOR_BINS` classes), §4.14.
    pub length_prior: Vec<f64>,
    /// The junction term at weight 1 (3 arrangements × `JUNCTION_BINS`), §4.18.
    pub junction: Vec<f64>,
}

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

/// Default number of training passes: the second pass retrains on the genes of the first (§4.13).
pub const PASSES: i64 = 2;

/// Default weight of the empirical length prior (§4.14; 0 — off, 1 — the full Bayesian correction). The prior and
/// the score threshold (`MIN_SCORE`) are two ways of trading real short genes against false ones: the threshold
/// takes the same amount from every candidate, the prior more from the short ones. On eight RefSeq genomes and the
/// UniProt genes confirmed at the protein level (report §1.8), the full prior with a higher threshold lost more of
/// the confirmed small proteins at the same number of false genes; 0.6 with the threshold 3 was the first setting
/// that was better than Prodigal (Pyrodigal) in found genes, false genes and F1 on the eight genomes and on three
/// genomes that took no part in the choice.
pub const LENGTH_PRIOR: f64 = 0.6;

/// Default weight of the junction term of the chain (§4.18; 0 — off). With the overlap density in its null
/// (`junction_null`), 1.5 found as many genes as 1.0 for fewer false ones (report §1.8: 1,276 against 1,297).
pub const JUNCTION: f64 = 1.5;

/// Default score threshold, bits: a start enters the chain with the weight `score − MIN_SCORE`, so every gene of
/// the chain has to pay this much. See `LENGTH_PRIOR`.
pub const MIN_SCORE: f64 = 3.0;

/// Default shortest gene, in bases with the stop codon. With the length prior and the exact chain a short frame has
/// to earn its place against the frames of its own length class, so the floor can sit lower than the 150 bases the
/// greedy pass needed.
pub const MIN_LENGTH: i64 = 90;

/// Default weight of the upstream composition (§4.19; 0 — off). Chosen on eight RefSeq genomes (report §4.23): at
/// the number of false genes that Prodigal gives, 1, 2 and 3 found 96.97, 97.02 and 97.00 % of the annotated genes
/// (none: 96.85 %).
pub const UPSTREAM_WEIGHT: f64 = 2.0;

/// The positions before the start codon read by the upstream composition: −1, −2 and −15…−44. The stretch in between
/// is the ribosome binding site, which has a model of its own; the same positions as in Prodigal (Hyatt et al. 2010,
/// `score_upstream_composition`).
const UPSTREAM_LEN: usize = 32;
const UPSTREAM: [i64; UPSTREAM_LEN] = [1, 2, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37,
    38, 39, 40, 41, 42, 43, 44];
/// A single position never moves the score by more than this many bits (as in Prodigal).
const UPSTREAM_CLAMP: f64 = 4.0;

/// Below this length (nt) the start evidence of a gene is scaled (§4.21). Prodigal uses 250; on eight RefSeq genomes
/// (report §4.23) 150, 175, 200, 250 and 350 gave F1 96.83, 96.86, 96.89, 96.84 and 96.79 % at their best threshold.
const SHORT_START: f64 = 200.0;
#[inline]
fn short_scaled(x: f64, length: i64, on: bool) -> f64 {
    let n = length.max(1) as f64;
    if !on || n >= SHORT_START { x } else if x > 0.0 { x * n / SHORT_START } else { x * SHORT_START / n }
}

/// The upstream composition (§4.19). A real start sits after an intergenic stretch whose bases are not those of the
/// molecule at large: AT-rich around −15…−44 in most bacteria, with its own preferences at −1 and −2. A candidate start
/// inside a gene, or a frame read through by chance, sees coding sequence there instead. The model is the base
/// composition at each position before the genes of the previous pass against the composition of the molecule;
/// the score of a start is the sum of the log-odds of its own bases. A gene of the previous pass is scored without
/// its own counts, so that it does not vote for itself.
struct Upstream { counts: Vec<[f64; 4]>, weight: f64, own: HashSet<(i64, i64, i64)>, table: [Vec<[f64; 4]>; 2], #[cfg(test)] totals: Vec<f64>, #[cfg(test)] background: [f64; 4] }
impl Upstream {
    /// The clamped log-odds of every position and base, without (`[0]`) and with (`[1]`) one gene's own counts taken
    /// out — the same expression the score used to evaluate per base, so the sums are the same to the bit.
    fn tables(counts: &[[f64; 4]], totals: &[f64], background: &[f64; 4]) -> [Vec<[f64; 4]>; 2] {
        let one = |mine: f64| -> Vec<[f64; 4]> { (0..counts.len()).map(|j| [0, 1, 2, 3].map(|b| {
            let p = (counts[j][b] - mine + 1.0) / (totals[j] - mine + 4.0);
            (p / background[b]).log2().clamp(-UPSTREAM_CLAMP, UPSTREAM_CLAMP)
        })).collect() };
        [one(0.0), one(1.0)]
    }
    fn new(m: &Molecule, previous: &[Orf], weight: f64) -> Option<Upstream> {
        if !(weight > 0.0) || previous.is_empty() { return None; }
        let mut counts = vec![[0.0f64; 4]; UPSTREAM.len()];
        for o in previous {
            let strand = m.strand(o.strand);
            let first = m.position(o);
            for (j, &d) in UPSTREAM.iter().enumerate() { let b = strand.at(first - d); if b < 4 { counts[j][b] += 1.0; } }
        }
        let totals: Vec<f64> = counts.iter().map(|c| c.iter().sum()).collect();
        let gc = molecule_gc(m).clamp(0.01, 0.99);
        let background = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0];
        let own = previous.iter().map(|o| (o.strand, o.start, o.length)).collect();
        let table = Upstream::tables(&counts, &totals, &background);
        Some(Upstream { counts, weight, own, table, #[cfg(test)] totals, #[cfg(test)] background })
    }
    /// The upstream composition of a ready model (§4.25): its counts, against the composition of its own genome.
    fn fixed(counts: &[f64], gc: f64, weight: f64) -> Option<Upstream> {
        if !(weight > 0.0) || counts.len() != UPSTREAM.len() * 4 { return None; }
        let counts: Vec<[f64; 4]> = counts.chunks(4).map(|c| [c[0], c[1], c[2], c[3]]).collect();
        let totals: Vec<f64> = counts.iter().map(|c| c.iter().sum()).collect();
        let gc = gc.clamp(0.01, 0.99);
        let background = [(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0];
        let table = Upstream::tables(&counts, &totals, &background);
        Some(Upstream { counts, weight, own: HashSet::new(), table, #[cfg(test)] totals, #[cfg(test)] background })
    }
    /// The score of a start from the bases before it, read once into `bases` (4 — not A/C/G/T or off the molecule).
    fn score_bases(&self, o: &Orf, bases: &[u8; UPSTREAM_LEN]) -> f64 {
        let t = &self.table[if self.own.contains(&(o.strand, o.start, o.length)) { 1 } else { 0 }];
        let mut total = 0.0;
        for (j, &b) in bases.iter().enumerate() { if b < 4 { total += t[j][b as usize]; } }
        self.weight * total
    }
    /// The score read base by base from the molecule, as before the tables: kept to check `score_bases` against.
    #[cfg(test)]
    fn score(&self, m: &Molecule, o: &Orf) -> f64 {
        let strand = m.strand(o.strand);
        let first = m.position(o);
        let mine = if self.own.contains(&(o.strand, o.start, o.length)) { 1.0 } else { 0.0 };
        let mut total = 0.0;
        for (j, &d) in UPSTREAM.iter().enumerate() {
            let b = strand.at(first - d);
            if b >= 4 { continue; }
            let p = (self.counts[j][b] - mine + 1.0) / (self.totals[j] - mine + 4.0);
            total += (p / self.background[b]).log2().clamp(-UPSTREAM_CLAMP, UPSTREAM_CLAMP);
        }
        self.weight * total
    }
}

/// Width of a length class of the empirical prior, in bases.
const PRIOR_BIN: i64 = 30;
/// Number of length classes; everything from `PRIOR_BIN · (PRIOR_BINS − 1)` bases upwards is one class.
const PRIOR_BINS: usize = 41;

fn prior_bin(length: i64) -> usize { ((0.max(length) / PRIOR_BIN) as usize).min(PRIOR_BINS - 1) }

/// The empirical prior of a length class, in bits of log-odds (§4.14). A candidate frame competes with every other
/// frame of its own length, and short frames are many: in E. coli there are about 70 000 stop-free frames of 60 bases
/// and upwards, against some 4 300 genes, so a short frame starts with odds of about 1 : 16 against. The share is
/// taken from the previous pass itself — of the candidate frames of this class, how many it accepted — so no outside
/// table is needed; `+0.5 / +1` is the Jeffreys smoothing for a class in which the previous pass accepted nothing.
fn length_prior(groups: &[Vec<Orf>], previous: &[Orf], weight: f64, per_frame: bool) -> Vec<f64> {
    let mut candidates = vec![0.0f64; PRIOR_BINS];
    let mut accepted = vec![0.0f64; PRIOR_BINS];
    if per_frame {
        let longest: HashMap<i64, i64> = groups.iter().filter(|g| !g.is_empty()).map(|g| (stop_key(&g[0]), g[0].length)).collect();
        for g in groups { if let Some(o) = g.first() { candidates[prior_bin(o.length)] += 1.0; } }
        for o in previous { accepted[prior_bin(longest.get(&stop_key(o)).copied().unwrap_or(o.length))] += 1.0; }
    } else {
        for g in groups { for o in g { candidates[prior_bin(o.length)] += 1.0; } }
        for o in previous { accepted[prior_bin(o.length)] += 1.0; }
    }
    (0..PRIOR_BINS).map(|b| {
        let p = ((accepted[b] + 0.5) / (candidates[b] + 1.0)).clamp(1e-9, 0.999);
        weight * (p / (1.0 - p)).log2()
    }).collect()
}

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

/// The probabilities of an interpolated Markov model (§4.15) for one set of counts of contexts of `order` bases.
/// A context backs off to its suffix (the same context one base shorter) with a strength of `strength` observations:
///
/// `P_k(b | ctx) = (c(ctx, b) + strength · P_{k−1}(b | suffix(ctx))) / (c(ctx) + strength)`,   `P_0(b) = (c(b) + pc) / (n + 4·pc)`.
///
/// A context seen often enough speaks for itself; a rare one slides towards the shorter context, so a sparse context
/// no longer forces the order of the whole model down (Salzberg et al. 1998, the interpolation of Glimmer — there the
/// weights come from a χ² test, here from a Dirichlet prior, which needs no threshold and keeps every row a
/// probability distribution). The counts of the shorter contexts are not stored: they are the sums of the counts of
/// the longer ones over the base that is dropped.
fn interpolated(order: i64, counts: &[i64], pc: f64, strength: f64) -> Vec<f64> {
    let order = 0.max(order) as usize;
    let mut levels: Vec<Vec<i64>> = vec![counts.to_vec()];
    let mut k = order;
    while k > 0 {
        let lower = 1usize << (2 * (k - 1));
        let mut down = vec![0i64; lower * 4];
        let current = &levels[levels.len() - 1];
        for ctx in 0..(1usize << (2 * k)) {
            let suffix = ctx & (lower - 1);
            for b in 0..4 { down[suffix * 4 + b] += current[ctx * 4 + b]; }
        }
        levels.push(down);
        k -= 1;
    }
    levels.reverse();
    let zero = &levels[0];
    let total: i64 = zero.iter().take(4).sum();
    let mut probabilities: Vec<Vec<f64>> = vec![(0..4).map(|b| (zero[b] as f64 + pc) / (total as f64 + 4.0 * pc)).collect()];
    for k in 1..=order {
        let contexts = 1usize << (2 * k);
        let mask = (1usize << (2 * (k - 1))) - 1;
        let counts = &levels[k];
        let lower = &probabilities[k - 1];
        let mut p = vec![0.0f64; contexts * 4];
        for ctx in 0..contexts {
            let suffix = ctx & mask;
            let seen: i64 = (0..4).map(|b| counts[ctx * 4 + b]).sum();
            for b in 0..4 {
                p[ctx * 4 + b] = (counts[ctx * 4 + b] as f64 + strength * lower[suffix * 4 + b]) / (seen as f64 + strength);
            }
        }
        probabilities.push(p);
    }
    probabilities.pop().unwrap_or_else(|| vec![0.25; 4])
}

/// The log-odds table of an interpolated model: the coding model is interpolated for each codon position separately,
/// the background once.
fn imm_log_odds(order: i64, coding: &[i64], null: &[i64], pc: f64, strength: f64) -> Vec<f64> {
    let contexts = 1usize << (2 * 0.max(order));
    let background = interpolated(order, null, pc, strength);
    let mut out = vec![0.0f64; 3 * contexts * 4];
    for phase in 0..3 {
        let p = interpolated(order, &coding[phase * contexts * 4..(phase + 1) * contexts * 4], pc, strength);
        for i in 0..contexts * 4 {
            let q = background[i];
            out[phase * contexts * 4 + i] = if q > 0.0 && p[i] > 0.0 { (p[i] / q).log2() } else { 0.0 };
        }
    }
    out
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

/// The cell `context · 4 + base` of the first-class Markov table at every position of both strands (u16::MAX where
/// the base or its context is not A/C/G/T), read once per prediction with a rolling context, and the table with the
/// three phases of a cell side by side. The shadow test reads six frames over the stretch of every candidate; with
/// the cells at hand each position costs three additions instead of `order + 1` base reads per frame. The values
/// are those `log_odds` gives, so the sums are the same to the bit.
struct MarkovCells { forward: Vec<u16>, reverse: Vec<u16>, table: Vec<[f64; 3]>, circular: bool, order: i64 }
impl MarkovCells {
    fn phases(model: &CodingModel, order: i64) -> Vec<[f64; 3]> {
        let row = (1usize << (2 * order)) * 4;
        (0..row).map(|c| [model.table[c], model.table[row + c], model.table[2 * row + c]]).collect()
    }
    /// The same cells with another model's table of the same order.
    fn with_table(&self, model: &CodingModel) -> MarkovCells {
        MarkovCells { forward: self.forward.clone(), reverse: self.reverse.clone(), table: MarkovCells::phases(model, self.order), circular: self.circular, order: self.order }
    }
    fn new(m: &Molecule, model: &CodingModel) -> MarkovCells {
        let order = model.order.clamp(0, HIGHEST_ORDER);
        let table = MarkovCells::phases(model, order);
        let read = |strand: &Strand| -> Vec<u16> {
            let mask = (1usize << (2 * order)) - 1;
            let (mut ctx, mut run) = (0usize, 0i64);
            let mut out = Vec::with_capacity(m.length.max(0) as usize);
            for p in -order..m.length {
                let b = strand.at(p);
                if p >= 0 { out.push(if b < 4 && run >= order { (ctx * 4 + b) as u16 } else { u16::MAX }); }
                if b < 4 { ctx = ((ctx << 2) | b) & mask; run += 1; } else { ctx = 0; run = 0; }
            }
            out
        };
        MarkovCells { forward: read(&m.forward), reverse: read(&m.reverse), table, circular: m.circular, order }
    }
    #[inline]
    fn at(&self, cells: &[u16], p: i64) -> u16 {
        let n = cells.len() as i64;
        if p >= 0 && p < n { cells[p as usize] } else if self.circular && n > 0 { cells[p.rem_euclid(n) as usize] } else { u16::MAX }
    }
}

#[inline]
fn log_odds(table: &[f64], strand: &Strand, position: i64, phase: usize, order: i64) -> f64 {
    let b = strand.at(position);
    if b >= 4 { return 0.0; }
    let Some(ctx) = strand.context(position, order) else { return 0.0 };
    table[(phase * (1usize << (2 * order)) + ctx) * 4 + b]
}

/// The share of the background in the tempered dicodon score (§4.24). On the eight RefSeq genomes of the report, at
/// threshold 0, λ = 0.3 found 97.72 % of the annotated genes (Prodigal 97.63 %, the Markov score 96.94 %) and, at the
/// number of false ones Prodigal gives, 97.62 % against 97.63 %. On three genomes that took no part in the choice
/// (C. crescentus, L. lactis, Synechocystis) it found 97.18 % against Prodigal's 97.01 %. 0.2 and 0.4 lie on almost
/// the same curve; 0.5 and above let in more false genes than they find real ones.
pub const DICODON_MIX: f64 = 0.3;

/// The codon that begins at `p`, as a number below 64, or None if a base is not A/C/G/T.
#[inline]
fn codon_code(strand: &Strand, p: i64) -> Option<usize> {
    let (a, b, c) = (strand.at(p), strand.at(p + 1), strand.at(p + 2));
    if a > 3 || b > 3 || c > 3 { None } else { Some(a * 16 + b * 4 + c) }
}

/// The hexamer (two adjacent codons) that begins at `p`, as a number below 4096, or None if a base is not A/C/G/T.
#[inline]
fn hexamer(strand: &Strand, p: i64) -> Option<usize> {
    let mut h = 0usize;
    for k in 0..6 { let b = strand.at(p + k); if b > 3 { return None; } h = h * 4 + b; }
    Some(h)
}

/// The tempered dicodon score (§4.24). Each codon step of a frame is read as the hexamer of that codon and the next
/// one, as in Prodigal; its weight is the log-odds of a two-component mixture,
///
/// `w(h) = log2(((1 − λ)·g(h) + λ·b(h)) / b(h))`,
///
/// where `g` is the share of the hexamer at the codon steps of the training genes and `b` its share among all
/// positions of both strands. λ = 0 is the plain log-odds. With λ > 0 a step unlike the training genes costs at most
/// `log2 λ` (−1.74 bits at 0.3), so a real gene with atypical codons — a horizontally acquired one, a weakly expressed
/// one — is not buried by a handful of them, while a stretch with nothing gene-like still adds up to a negative
/// score; a step that is more likely in genes than outside stays positive, one that is less likely stays negative.
///
/// Why it was needed: the genes that Prodigal found and the Markov score missed were real genes with low coding
/// scores. Prodigal's own trained table, put in place of ours, ranked the candidates better than ours and even better
/// than a table trained on the annotation itself; its implied training set was diluted with non-gene sequence, which
/// is exactly what the mixture writes down on purpose. On the same candidates the mixture gained 106 genes at a fixed
/// number of false ones, Prodigal's table 42.
///
/// The Markov model stays for the shadow test, the training set and the coding classes.
struct Dicodon { genes: Vec<f64>, total: f64, background: Vec<f64>, mix: f64, weight: Vec<f64> }
impl Dicodon {
    fn new(m: &Molecule, training: &[Orf], mix: f64) -> Option<Dicodon> {
        if !(mix > 0.0) { return None; }
        let mix = mix.min(1.0);
        let mut background = vec![0.0f64; 4096];
        let mut seen = 0.0;
        for strand in [&m.forward, &m.reverse] {
            // Rolling: the hexamer at p is the one at p − 1 shifted by a base; `run` counts the A/C/G/T bases in a row.
            let (mut h, mut run) = (0usize, 0usize);
            for p in 0..m.length.max(0) {
                let b = strand.at(p);
                if b < 4 { h = ((h << 2) | b) & 4095; run += 1; } else { h = 0; run = 0; }
                if run >= 6 && p - 5 < (m.length - 5).max(0) { background[h] += 1.0; seen += 1.0; }
            }
        }
        if seen <= 0.0 { return None; }
        for b in background.iter_mut() { *b /= seen; }
        let mut genes = vec![0.0f64; 4096];
        let mut total = 0.0;
        for t in training { Dicodon::count(m, t, &mut genes, &mut total); }
        if total <= 0.0 { return None; }
        let mut d = Dicodon { genes, total, background, mix, weight: vec![] };
        d.weight = (0..4096).map(|h| d.term(h, 0.0, 0.0)).collect();
        Some(d)
    }
    /// The dicodon score of a ready model (§4.25): the weights are given, and no frame has counts of its own.
    fn fixed(weight: &[f64]) -> Option<Dicodon> {
        if weight.len() != 4096 { return None; }
        Some(Dicodon { genes: vec![], total: 0.0, background: vec![], mix: 0.0, weight: weight.to_vec() })
    }
    /// Counts every codon step of the frame `t`: each codon but the stop, read together with the next codon.
    fn count(m: &Molecule, t: &Orf, into: &mut [f64], total: &mut f64) {
        let strand = m.strand(t.strand);
        let first = m.position(t);
        for c in 0..(t.length - 3) / 3 { if let Some(h) = hexamer(strand, first + 3 * c) { into[h] += 1.0; *total += 1.0; } }
    }
    /// The weight of hexamer `h` with `own` of its occurrences and `own_total` steps in all taken out of the training
    /// counts (leave-one-out: a training gene is not scored by its own counts).
    fn term(&self, h: usize, own: f64, own_total: f64) -> f64 {
        let b = self.background[h];
        if b <= 0.0 { return 0.0; }
        let total = self.total - own_total;
        let g = if total > 0.0 { (self.genes[h] - own).max(0.0) / total } else { 0.0 };
        (((1.0 - self.mix) * g + self.mix * b) / b).log2()
    }
    /// `suffix`, with the codons of the frame read beforehand: `codes[i]` is the codon at codon `i` (64 — not
    /// A/C/G/T), `i` from 0 to `codons` (the stop). The same steps in the same order as `suffix`.
    fn suffix_codes(&self, codes: &[u8], codons: i64, own: Option<(&[f64], f64)>) -> Vec<f64> {
        let mut out = vec![0.0f64; codons.max(0) as usize + 1];
        let mut c = codons - 1;
        let mut next = if codons >= 0 { codes[codons as usize] } else { 64 };
        while c >= 0 {
            let this = codes[c as usize];
            let hex = if this < 64 && next < 64 { Some(this as usize * 64 + next as usize) } else { None };
            next = this;
            let w = match (hex, own) {
                (Some(h), Some((counts, n))) => self.term(h, counts[h], n),
                (Some(h), None) => self.weight[h],
                (None, _) => 0.0,
            };
            out[c as usize] = out[c as usize + 1] + w;
            c -= 1;
        }
        out
    }
    /// The score of the codon steps of a frame that begins at `first` on `strand` and has `codons` codons before its
    /// stop, as suffix sums: `out[c]` is the score from codon `c` to the stop. `own` holds the counts of the frame's
    /// own training gene, if it is one.
    #[cfg(test)]
    fn suffix(&self, strand: &Strand, first: i64, codons: i64, own: Option<(&[f64], f64)>) -> Vec<f64> {
        let mut out = vec![0.0f64; codons.max(0) as usize + 1];
        let mut c = codons - 1;
        // The hexamer at codon c is codon c followed by codon c + 1; walking to the left, codon c + 1 is the one read
        // at the previous step, so each step reads three bases instead of six.
        let mut next = codon_code(strand, first + 3 * c + 3);
        while c >= 0 {
            let this = codon_code(strand, first + 3 * c);
            let hex = match (this, next) { (Some(a), Some(b)) => Some(a * 64 + b), _ => None };
            next = this;
            let w = match (hex, own) {
                (Some(h), Some((counts, n))) => self.term(h, counts[h], n),
                (Some(h), None) => self.weight[h],
                (None, _) => 0.0,
            };
            out[c as usize] = out[c as usize + 1] + w;
            c -= 1;
        }
        out
    }
}

impl CodingModel {
    fn new(order: i64, training_orfs: Vec<Orf>, training_bases: i64, background_bases: i64, pseudocount: f64, coding_counts: Vec<i64>, null_counts: Vec<i64>, interpolate: Option<f64>) -> Self {
        let per = 3 * (1usize << (2 * 0.max(order))) * 4;
        let classes = if per == 0 { 1 } else { (coding_counts.len() / per).max(1) };
        let mut table = Vec::with_capacity(classes * per);
        for c in 0..classes {
            let slice = &coding_counts[c * per..(c + 1) * per];
            table.extend(match interpolate {
                Some(strength) => imm_log_odds(order, slice, &null_counts, pseudocount, strength),
                None => log_odds_table(order, slice, &null_counts, pseudocount),
            });
        }
        CodingModel { order, training_orfs, training_bases, background_bases, pseudocount, coding_counts, null_counts, table }
    }
    pub fn contexts(&self) -> usize { 1usize << (2 * self.order) }
    /// How many coding classes the model holds (§4.16): their tables lie one after another in `table`.
    pub fn classes(&self) -> usize { let per = 3 * self.contexts() * 4; if per == 0 { 1 } else { (self.table.len() / per).max(1) } }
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
        let per = 3 * self.contexts() * 4;
        // With several classes the frame is read by the class that fits it best (§4.16).
        (0..self.classes()).map(|c| {
            let table = &self.table[c * per..(c + 1) * per];
            let mut total = 0.0;
            let mut i = o.length - 4;
            while i >= 0 { total += log_odds(table, strand, first + i, (i % 3) as usize, self.order); i -= 1; }
            total
        }).fold(f64::NEG_INFINITY, f64::max)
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
    build_model(m, chosen, cfg)
}

/// The coding model over a chosen set of frames: counts of order `max_order` (lowered while a context has fewer than
/// `min_observations_per_context` observations) in the frames, and the background over both strands of the molecule.
/// The codon usage of a frame: the shares of the 64 codons (the stop codon is not counted).
fn codon_usage(m: &Molecule, o: &Orf) -> Vec<f64> {
    let strand = m.strand(o.strand);
    let first = m.position(o);
    let mut counts = vec![0.0f64; 64];
    let mut total = 0.0;
    let mut i = 0;
    while i + 3 <= o.length - 3 {
        let (a, b, c) = (strand.at(first + i), strand.at(first + i + 1), strand.at(first + i + 2));
        if a < 4 && b < 4 && c < 4 { counts[a * 16 + b * 4 + c] += 1.0; total += 1.0; }
        i += 3;
    }
    if total > 0.0 { for v in counts.iter_mut() { *v /= total; } }
    counts
}

/// Splitting the training frames into `k` coding classes (§4.16): k-means over the codon usage, started from the
/// quantiles of the G+C share of the third codon position — the split that tells apart the genes of a genome's own
/// composition and the acquired ones. Deterministic: no random start. A class that is left with less than a fifth of
/// the frames, or with too few bases, cancels the split (the answer is then the single model as before).
fn coding_classes(m: &Molecule, chosen: &[Orf], k: usize, min_bases: i64) -> Option<Vec<usize>> {
    if k < 2 || chosen.len() < 10 * k { return None; }
    let usage: Vec<Vec<f64>> = chosen.iter().map(|o| codon_usage(m, o)).collect();
    let mut gc3: Vec<(f64, usize)> = chosen.iter().enumerate().map(|(i, o)| (codon_gc(m, o)[2], i)).collect();
    gc3.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut assignment = vec![0usize; chosen.len()];
    for (rank, &(_, i)) in gc3.iter().enumerate() { assignment[i] = rank * k / chosen.len(); }
    for _ in 0..12 {
        let mut centres = vec![vec![0.0f64; 64]; k];
        let mut sizes = vec![0.0f64; k];
        for (i, a) in assignment.iter().enumerate() {
            for c in 0..64 { centres[*a][c] += usage[i][c]; }
            sizes[*a] += 1.0;
        }
        for c in 0..k { if sizes[c] > 0.0 { for v in centres[c].iter_mut() { *v /= sizes[c]; } } }
        let mut moved = false;
        for i in 0..chosen.len() {
            let mut best = (f64::INFINITY, assignment[i]);
            for c in 0..k {
                if sizes[c] == 0.0 { continue; }
                let d: f64 = (0..64).map(|x| (usage[i][x] - centres[c][x]).powi(2)).sum();
                if d < best.0 { best = (d, c); }
            }
            if best.1 != assignment[i] { assignment[i] = best.1; moved = true; }
        }
        if !moved { break; }
    }
    let mut bases = vec![0i64; k];
    let mut members = vec![0usize; k];
    for (i, a) in assignment.iter().enumerate() { bases[*a] += chosen[i].length - 3; members[*a] += 1; }
    if (0..k).any(|c| bases[c] < min_bases || members[c] * 5 < chosen.len()) { return None; }
    Some(assignment)
}

fn build_model(m: &Molecule, chosen: Vec<Orf>, cfg: &GeneFinderSettings) -> GeneTrainingOutcome {
    let bases: i64 = chosen.iter().map(|o| o.length - 3).sum();
    if !(bases > 0 && bases >= cfg.min_training_bases) {
        return GeneTrainingOutcome::NotEnoughData { shortfall: GeneTrainingShortfall { molecule_length: m.length, training_orfs: chosen, training_bases: bases, required_bases: cfg.min_training_bases } };
    }
    let strength = if cfg.interpolate { Some(cfg.min_observations_per_context.max(1) as f64) } else { None };
    let mut order = 0.max(cfg.max_order.min(HIGHEST_ORDER));
    // Without interpolation a sparse context has nothing to fall back on, so the order of the whole model goes down
    // until every context has `min_observations_per_context` observations on average; with interpolation the order
    // stays and the backing off is per context.
    if strength.is_none() { while order > 0 && bases < cfg.min_observations_per_context * 3 * (1 << (2 * order)) { order -= 1; } }
    let contexts = 1usize << (2 * order);
    // The classes of the coding model (§4.16): the counts and the tables of the classes lie one after another in the
    // same vectors, so the shape of `CodingModel` does not change; `classes()` says how many there are.
    let classes = coding_classes(m, &chosen, cfg.components.max(1) as usize, cfg.min_training_bases.max(1));
    let class_count = classes.as_ref().map_or(1, |_| cfg.components.max(1) as usize);
    let mut coding = vec![0i64; class_count * 3 * contexts * 4];
    for (i, o) in chosen.iter().enumerate() {
        let c = classes.as_ref().map_or(0, |a| a[i]);
        count(m.strand(o.strand), m.position(o), o.length - 3, order, &mut coding[c * 3 * contexts * 4..(c + 1) * 3 * contexts * 4]);
    }
    let mut null = vec![0i64; contexts * 4];
    let mut seen = 0i64;
    for strand in [&m.forward, &m.reverse] {
        for p in 0..m.length {
            let b = strand.at(p);
            if b < 4 { if let Some(ctx) = strand.context(p, order) { null[ctx * 4 + b] += 1; seen += 1; } }
        }
    }
    let pc = if cfg.pseudocount > 0.0 { cfg.pseudocount } else { 1.0 };
    GeneTrainingOutcome::Trained { model: CodingModel::new(order, chosen, bases, seen, pc, coding, null, strength) }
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
    let pretrained = || match find_pretrained(r, cfg, ready_models()) {
        Some(prediction) => Some(GeneFinderOutcome::Predicted { prediction }),
        None => None,
    };
    match cfg.mode {
        GeneFinderMode::Single => find_self(r, cfg, None),
        GeneFinderMode::Pretrained => pretrained().unwrap_or_else(|| find_self(r, cfg, None)),
        GeneFinderMode::Auto => {
            if r.length() < AUTO_SELF_TRAINING { if let Some(out) = pretrained() { return out; } }
            match find_self(r, cfg, None) {
                GeneFinderOutcome::NotEnoughData { shortfall } => pretrained().unwrap_or(GeneFinderOutcome::NotEnoughData { shortfall }),
                out => out,
            }
        }
    }
}

/// Trains a ready model (§4.25) on a whole genome: the self-trained finder is run as usual, and what its last pass
/// learned is kept. None if the genome is too short to train on.
pub fn learn(r: &SeqRecord, cfg: &GeneFinderSettings, name: &str, accession: &str) -> Option<GenomeModel> {
    let mut c = GenomeModel { name: name.into(), accession: accession.into(), code: cfg.code, gc: 0.0, order: 0, markov: vec![], dicodon: vec![],
        start_codon: vec![], site: vec![], upstream: vec![], length_prior: vec![], junction: vec![] };
    match find_self(r, cfg, Some(&mut c)) {
        GeneFinderOutcome::Predicted { .. } if !c.dicodon.is_empty() && !c.length_prior.is_empty() => Some(c),
        _ => None,
    }
}

/// The self-trained finder: the coding model is trained on the molecule's own long frames, then on its own genes.
fn find_self(r: &SeqRecord, cfg: &GeneFinderSettings, mut capture: Option<&mut GenomeModel>) -> GeneFinderOutcome {
    let m = Molecule::new(r);
    let groups = frames(r, &m, cfg);
    let model = match train_groups(&m, &groups, cfg) {
        GeneTrainingOutcome::NotEnoughData { shortfall } => return GeneFinderOutcome::NotEnoughData { shortfall },
        GeneTrainingOutcome::Trained { model } => model,
    };
    let features = Features::new(&m, &groups, cfg, &sd_motif(&cfg.anti_sd));
    let mut prediction = predict_features(&m, &groups, model, cfg, &[], None, capture.as_deref_mut(), &features, None);
    // Further training passes (§4.13): the model of the first pass is trained on the long frames alone, so for a short
    // gene the coding score is read with a model that has never seen a short gene. The next pass trains on the genes
    // that were found, without their own counts (`leave_one_out`), as in the two-pass scheme of Prodigal
    // (Hyatt et al. 2010) and Glimmer (Delcher et al. 2007). A pass that leaves too little training data keeps the
    // previous answer.
    for _ in 1..cfg.passes.max(1) {
        let chosen: Vec<Orf> = prediction.genes.iter().map(|g| g.best.orf).collect();
        match build_model(&m, chosen, cfg) {
            GeneTrainingOutcome::Trained { model } => {
                let previous: Vec<Orf> = prediction.genes.iter().map(|g| g.best.orf).collect();
                prediction = predict_features(&m, &groups, model, cfg, &previous, None, capture.as_deref_mut(), &features, None);
            }
            GeneTrainingOutcome::NotEnoughData { .. } => break,
        }
    }
    GeneFinderOutcome::Predicted { prediction }
}

/// Below this length (bases) the `Auto` mode reads a molecule with the ready models (§4.25) even if it could be
/// trained on: a model trained on a few dozen genes misses genes that a ready one finds. Chosen on 990 windows of
/// 5–200 kb cut from eleven RefSeq genomes (report §1.9) so that the recall of `Auto` is not below Pyrodigal's
/// metagenomic mode at any length: self-trained / ready / Pyrodigal meta recall 95.69 / 96.95 / 96.56 % at 50 kb and
/// 96.52 / 97.13 / 96.86 at 75 kb, then 97.00 / 97.41 / 97.00 at 100 kb, where self-training finds as many genes as
/// Pyrodigal meta with 110 fewer extra ones (369 / 497 / 479).
pub const AUTO_SELF_TRAINING: i64 = 100_000;

/// `data/gene_models.json` as embedded in the core, `{"models": [...]}`: the data behind `ready_models`, for bindings
/// that read the same models in another language.
pub const READY_MODELS_JSON: &str = include_str!("../data/gene_models.json");

/// The ready models (§4.25), trained on whole genomes and kept in `data/gene_models.json`.
pub fn ready_models() -> &'static [GenomeModel] {
    static L: std::sync::OnceLock<Vec<GenomeModel>> = std::sync::OnceLock::new();
    L.get_or_init(|| {
        #[derive(Deserialize)]
        struct Raw { models: Vec<GenomeModel> }
        serde_json::from_str::<Raw>(READY_MODELS_JSON).map(|r| r.models).unwrap_or_default()
    })
}

/// Reads a molecule with every ready model (§4.25) and keeps the answer of the model under which the molecule's genes
/// add up to the greatest total score — the same choice Prodigal makes in its anonymous mode (Hyatt et al. 2012,
/// Bioinformatics 28:2223), only with our own models. The total is the objective of the chain: the sum of how much
/// each gene beats `min_score`, plus the junction term of every pair of neighbours. Each model is read with the
/// settings' genetic code, not its own. None if there is no ready model.
pub fn find_pretrained(r: &SeqRecord, cfg: &GeneFinderSettings, models: &[GenomeModel]) -> Option<GenePrediction> {
    if models.is_empty() { return None; }
    let m = Molecule::new(r);
    let groups = frames(r, &m, cfg);
    let mut best: Option<GenePrediction> = None;
    let mut tried = 0i64;
    let (low, high) = gc_window(molecule_gc(&m));
    let features = Features::new(&m, &groups, cfg, &sd_motif(&cfg.anti_sd));
    let mut cells: Option<MarkovCells> = None;
    for g in models {
        if g.gc < low || g.gc > high { continue; }
        let per = 3 * (1usize << (2 * g.order.clamp(0, HIGHEST_ORDER))) * 4;
        if g.markov.len() != per || g.dicodon.len() != 4096 { continue; }
        let model = CodingModel { order: g.order, training_orfs: vec![], training_bases: 0, background_bases: 0, pseudocount: cfg.pseudocount, coding_counts: vec![], null_counts: vec![], table: g.markov.clone() };
        if cells.as_ref().map_or(true, |c| c.order != g.order.clamp(0, HIGHEST_ORDER)) { cells = Some(MarkovCells::new(&m, &model)); }
        let mut p = predict_features(&m, &groups, model, cfg, &[], Some(g), None, &features, cells.as_ref());
        tried += 1;
        let value = chain_value(&m, &p.genes, cfg, g);
        if best.as_ref().map_or(true, |b| value > b.pretrained.as_ref().map_or(f64::NEG_INFINITY, |c| c.value)) {
            p.pretrained = Some(PretrainedChoice { name: g.name.clone(), accession: g.accession.clone(), gc: g.gc, value, tried: 0 });
            best = Some(p);
        }
    }
    if let Some(b) = best.as_mut() { if let Some(c) = b.pretrained.as_mut() { c.tried = tried; } }
    best
}

/// The G+C range of the ready models tried on a molecule of G+C share `gc` (§4.25): Prodigal's window for its
/// anonymous mode (Hyatt et al. 2012; main.c), about ±0.1 around the molecule, never narrower than 0.35–0.65 at the
/// extremes. A model of very different composition reads a short molecule badly anyway, and the total score of its
/// answer is not comparable: a model of an AT-rich genome gives every AT-rich frame of a GC-rich plasmid a high score.
fn gc_window(gc: f64) -> (f64, f64) {
    let low = (0.88495 * gc - 0.0102337).min(0.65);
    let high = (0.86596 * gc + 0.1131991).max(0.35);
    (low, high)
}

/// The total score of a set of genes under a ready model: how much each gene beats `min_score`, plus the junction
/// term (§4.18) of each pair of neighbours along the molecule (a gene that crosses the origin has no neighbour term).
fn chain_value(m: &Molecule, genes: &[PredictedGene], cfg: &GeneFinderSettings, g: &GenomeModel) -> f64 {
    let mut total: f64 = genes.iter().map(|x| x.best.score - cfg.min_score).sum();
    if cfg.junction > 0.0 && g.junction.len() == 3 * JUNCTION_BINS {
        let mut inside: Vec<Orf> = genes.iter().map(|x| x.best.orf).filter(|o| o.start + o.length <= m.length).collect();
        inside.sort_by_key(|o| (o.start + o.length, o.start));
        for w in inside.windows(2) {
            let gap = w[1].start - (w[0].start + w[0].length);
            total += cfg.junction * g.junction[arrangement(&w[0], &w[1]) * JUNCTION_BINS + junction_bin(gap)];
        }
    }
    total
}

/// What the prediction reads from the molecule alone, whatever the model: for every start its binding site, start
/// codon and binding site cells (§4.12) and the bases before it (§4.19); for every group the codons of its longest
/// frame. The ready models (§4.25) read one molecule many times, so these are read once and shared; the
/// self-trained finder reads them once per pass, as before, and gets the same values.
struct Features { starts: Vec<Vec<StartFeature>>, codons: Vec<Vec<u8>> }
struct StartFeature { site: Option<RibosomeBindingSite>, codon: String, bin: usize, mask: u32, upstream: [u8; UPSTREAM_LEN] }
impl Features {
    fn new(m: &Molecule, groups: &[Vec<Orf>], cfg: &GeneFinderSettings, motif: &[u8]) -> Features {
        let core = sd_core(motif);
        let per: Vec<(Vec<StartFeature>, Vec<u8>)> = crate::par::map(groups, |group| {
            let starts = group.iter().map(|o| {
                let codon = start_codon(m, o);
                let bin = match codon.as_str() { "ATG" => 0, "GTG" => 1, "TTG" => 2, _ => 3 };
                let strand = m.strand(o.strand);
                let first = m.position(o);
                let mut upstream = [4u8; UPSTREAM_LEN];
                for (j, &d) in UPSTREAM.iter().enumerate() { upstream[j] = strand.at(first - d) as u8; }
                StartFeature { site: binding(m, o, motif, cfg), codon, bin, mask: site_mask(m, o, &core), upstream }
            }).collect();
            let longest = group[0];
            let strand = m.strand(longest.strand);
            let first = m.position(&longest);
            let codons = (longest.length - 3) / 3;
            let codes = (0..=codons.max(-1)).map(|i| codon_code(strand, first + 3 * i).map_or(64u8, |c| c as u8)).collect();
            (starts, codes)
        });
        let (starts, codons) = per.into_iter().unzip();
        Features { starts, codons }
    }
}

/// The prediction itself, on the molecule's features read beforehand. `fixed` — a ready model (§4.25): its coding
/// scores, start model, upstream composition, length prior and junction term take the place of those learned from
/// the molecule. `capture` — keep what this pass learned from the molecule, to make a ready model of it. `cells` —
/// the Markov cells of the molecule for the model's order, if already read.
fn predict_features(m: &Molecule, groups: &[Vec<Orf>], model: CodingModel, cfg: &GeneFinderSettings, previous: &[Orf], fixed: Option<&GenomeModel>, mut capture: Option<&mut GenomeModel>, features: &Features, cells: Option<&MarkovCells>) -> GenePrediction {
    // The frame that went into the training set, by its stop: `leave_one_out` must subtract the counts of exactly
    // that frame. Subtracting the longest start of the group instead gave negative counts (and a NaN score) as soon
    // as the training frame was not the longest one — which happens from the second pass on.
    let trained: HashMap<i64, Orf> = model.training_orfs.iter().map(|o| (stop_key(o), *o)).collect();
    let dicodon = match fixed { Some(g) => Dicodon::fixed(&g.dicodon), None => Dicodon::new(m, &model.training_orfs, cfg.dicodon_mix) };
    if let Some(c) = capture.as_deref_mut() {
        c.dicodon = dicodon.as_ref().map_or(vec![], |d| d.weight.clone());
        c.order = model.order;
        c.markov = model.table[..(3 * (1usize << (2 * model.order)) * 4).min(model.table.len())].to_vec();
        c.gc = molecule_gc(m);
        c.code = cfg.code;
    }
    // The groups are scored in parallel: each one is independent of the others.
    let index: Vec<usize> = (0..groups.len()).collect();
    let mut candidates: Vec<(Vec<GeneStart>, bool)> = crate::par::map(&index, |&gi| {
        let group = &groups[gi];
        let longest = group[0];
        let strand = m.strand(longest.strand);
        let first = m.position(&longest);
        let own_orf = trained.get(&stop_key(&longest)).copied();
        let in_training = own_orf.is_some();
        let per = 3 * (1usize << (2 * model.order)) * 4;
        let classes = model.classes();
        let own_table;
        // The Markov table without the frame's own counts is needed only when the Markov score is the coding score.
        let table: &[f64] = if let (true, Some(t), true) = (cfg.leave_one_out, own_orf, dicodon.is_none()) {
            // Leave-one-out: the frame's own counts are taken out of the class it was trained in (with one class, the
            // only one). The class is the one that reads the frame best — the same rule by which it is scored.
            let mut own = vec![0i64; per];
            count(m.strand(t.strand), m.position(&t), t.length - 3, model.order, &mut own);
            let mine = (0..classes).map(|c| {
                let table = &model.table[c * per..(c + 1) * per];
                let mut total = 0.0;
                let mut i = t.length - 4;
                while i >= 0 { total += log_odds(table, m.strand(t.strand), m.position(&t) + i, (i % 3) as usize, model.order); i -= 1; }
                (total, c)
            }).fold((f64::NEG_INFINITY, 0usize), |a, b| if b.0 > a.0 { b } else { a }).1;
            let mut rest = model.coding_counts.clone();
            for (a, b) in rest[mine * per..(mine + 1) * per].iter_mut().zip(&own) { *a -= b; }
            let mut built = model.table.clone();
            let fresh = if cfg.interpolate { imm_log_odds(model.order, &rest[mine * per..(mine + 1) * per], &model.null_counts, model.pseudocount, cfg.min_observations_per_context.max(1) as f64) }
                else { log_odds_table(model.order, &rest[mine * per..(mine + 1) * per], &model.null_counts, model.pseudocount) };
            built[mine * per..(mine + 1) * per].copy_from_slice(&fresh);
            own_table = built;
            &own_table
        } else { &model.table };
        let codons = (longest.length - 3) / 3;
        // One suffix sum per class; a start is read by the class that gives it the higher score. The tempered dicodon
        // score (§4.24), when on, takes the place of the Markov classes.
        let mut suffixes: Vec<Vec<f64>> = Vec::with_capacity(classes);
        if let Some(d) = &dicodon {
            let mut own = vec![];
            let mut own_total = 0.0;
            if let (true, Some(t)) = (cfg.leave_one_out, own_orf) { own = vec![0.0f64; 4096]; Dicodon::count(m, &t, &mut own, &mut own_total); }
            suffixes.push(d.suffix_codes(&features.codons[gi], codons, if own_total > 0.0 { Some((&own[..], own_total)) } else { None }));
        }
        for cl in 0..(if dicodon.is_some() { 0 } else { classes }) {
            let t = &table[cl * per..(cl + 1) * per];
            let mut suffix = vec![0.0f64; codons as usize + 1];
            let mut c = codons - 1;
            while c >= 0 {
                let mut sum = 0.0;
                for k in 0..3 { sum += log_odds(t, strand, first + c * 3 + k, k as usize, model.order); }
                suffix[c as usize] = suffix[c as usize + 1] + sum;
                c -= 1;
            }
            suffixes.push(suffix);
        }
        let starts: Vec<GeneStart> = group.iter().zip(&features.starts[gi]).map(|(o, f)| {
            let at = ((longest.length - o.length) / 3) as usize;
            let coding = suffixes.iter().map(|s| s[at]).fold(f64::NEG_INFINITY, f64::max);
            let site = f.site.clone();
            let rbs = site.as_ref().map_or(0.0, |s| s.score);
            GeneStart { orf: *o, start_codon: f.codon.clone(), site, rbs, coding, score: cfg.coding_weight * coding + cfg.rbs_weight * rbs }
        }).collect();
        (starts, in_training)
    });
    if cfg.start_weight > 0.0 {
        let given = fixed.map(|g| (&g.start_codon[..], &g.site[..]));
        let bins: Vec<Vec<(usize, u32)>> = features.starts.iter().map(|g| g.iter().map(|f| (f.bin, f.mask)).collect()).collect();
        let (codon_w, site_w) = start_model(m, &mut candidates, &bins, cfg, given);
        if let Some(c) = capture.as_deref_mut() { c.start_codon = codon_w; c.site = site_w; }
    }
    // The empirical length prior (§4.14): it enters the score of every start, so the choice of start, the resolution
    // of overlaps and the acceptance all see the posterior score. Without a previous pass there is nothing to
    // estimate the prior from, and the score stays as before.
    let upstream = match fixed { Some(g) => Upstream::fixed(&g.upstream, g.gc, cfg.upstream_weight), None => Upstream::new(m, previous, cfg.upstream_weight) };
    if let Some(c) = capture.as_deref_mut() {
        c.upstream = match Upstream::new(m, previous, 1.0) { Some(up) => up.counts.iter().flat_map(|x| x.iter().copied()).collect(), None => vec![] };
        c.length_prior = if previous.is_empty() { vec![] } else { length_prior(groups, previous, 1.0, cfg.prior_per_frame) };
        c.junction = if previous.is_empty() { vec![] } else { junction_table(m, previous, 1.0) };
    }
    if let Some(up) = upstream {
        for ((starts, _), f) in candidates.iter_mut().zip(&features.starts) {
            for (s, f) in starts.iter_mut().zip(f) { s.score += short_scaled(up.score_bases(&s.orf, &f.upstream), s.orf.length, cfg.short_start_scaling); }
        }
    }
    let prior = match fixed {
        Some(g) if cfg.length_prior > 0.0 && g.length_prior.len() == PRIOR_BINS => Some(g.length_prior.iter().map(|x| cfg.length_prior * x).collect::<Vec<f64>>()),
        None if cfg.length_prior > 0.0 && !previous.is_empty() => Some(length_prior(groups, previous, cfg.length_prior, cfg.prior_per_frame)),
        _ => None,
    };
    if let Some(prior) = prior {
        for (starts, _) in candidates.iter_mut() {
            let longest = starts.iter().map(|s| s.orf.length).max().unwrap_or(0);
            for s in starts.iter_mut() { s.score += prior[prior_bin(if cfg.prior_per_frame { longest } else { s.orf.length })]; }
        }
    }
    let mut scored: Vec<PredictedGene> = candidates.into_iter().map(|(mut starts, in_training)| {
        // `total_cmp`, not `partial_cmp`: a NaN score (it can come out of the start model when both corrections are
        // infinite) made the comparison non-transitive, and Rust's sort panics on such a comparator.
        starts.sort_by(|a, b| b.score.total_cmp(&a.score).then_with(|| b.orf.length.cmp(&a.orf.length)));
        let best = starts.remove(0);
        PredictedGene { best, alternatives: starts, in_training_set: in_training, overlaps: vec![] }
    }).collect();
    let by_score = |a: &PredictedGene, b: &PredictedGene| b.score().total_cmp(&a.score())
        .then_with(|| b.best.orf.length.cmp(&a.best.orf.length))
        .then_with(|| a.best.orf.start.cmp(&b.best.orf.start))
        .then_with(|| b.best.orf.strand.cmp(&a.best.orf.strand));
    scored.sort_by(by_score);
    let mut genes: Vec<PredictedGene> = vec![];
    let mut rejected = vec![];
    if !cfg.resolve_overlaps {
        for g in scored {
            if !(g.score() > cfg.min_score) { rejected.push(g); continue; }
            let over: Vec<String> = genes.iter().filter(|b| m.overlap(&b.best.orf, &g.best.orf) > cfg.max_overlap).map(|b| b.id()).collect();
            genes.push(PredictedGene { overlaps: over, ..g });
        }
        return GenePrediction { model, genes, rejected, pretrained: None };
    }
    // Overlap resolution. Greedy selection by the total score let a long frame of the opposite strand through: in
    // genomes with high GC it collects more than the real gene. Therefore, as in Glimmer (Delcher et al. 2007), the
    // stretch of every candidate is read in all six frames: if another frame codes better according to the model, the
    // candidate is a shadow of the gene of that frame. The rest are selected by score, as before: on a conflict the
    // candidate with the higher score is kept. Selection by score density (per nucleotide) was tested on five RefSeq
    // genomes and lost about 1 % of the genes in E. coli, M. tuberculosis and S. aureus.
    let cells = match cells { Some(c) if c.order == model.order.clamp(0, HIGHEST_ORDER) => c.with_table(&model), _ => MarkovCells::new(m, &model) };
    // Only a start above `min_score` can be taken, so a candidate with no such start needs no shadow test; most
    // short frames are of that kind.
    let shadow_s: Vec<Vec<bool>> = crate::par::map(&scored, |g| {
        if std::iter::once(&g.best).chain(g.alternatives.iter()).any(|s| s.score > cfg.min_score) { shadow_starts(m, &cells, g) } else { vec![false; 1 + g.alternatives.len()] }
    });
    let shadow: Vec<bool> = shadow_s.iter().map(|v| v[0]).collect();
    if cfg.chain {
        let junction = match fixed {
            Some(g) if cfg.junction > 0.0 && g.junction.len() == 3 * JUNCTION_BINS => g.junction.iter().map(|x| cfg.junction * x).collect(),
            None if cfg.junction > 0.0 && !previous.is_empty() => junction_table(m, previous, cfg.junction),
            _ => vec![],
        };
        let (taken, rest) = chained(m, &scored, &shadow_s, cfg, &junction);
        let mut keep: Vec<Option<PredictedGene>> = scored.into_iter().map(Some).collect();
        for (k, start) in taken {
            let mut g = keep[k].take().unwrap();
            if g.best.orf != start.orf {
                let old = std::mem::replace(&mut g.best, start.clone());
                g.alternatives.retain(|a| a.orf != start.orf);
                g.alternatives.insert(0, old);
            }
            genes.push(g);
        }
        for k in rest { if let Some(g) = keep[k].take() { rejected.push(g); } }
        genes.sort_by(by_score);
        rejected.sort_by(by_score);
        return GenePrediction { model, genes, rejected, pretrained: None };
    }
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
        let clash = conflicts(m, &taken, &g.best.orf, cfg);
        if cfg.alternative_starts && !shadow[k] && !clash.is_empty() {
            // Another start of the same gene can remove the conflict: the greedy choice of the best start by score
            // knew nothing about the neighbours (MG_RS00135: the core's start 15 nt earlier than RefSeq, an overlap
            // of 35 nt instead of 20). The best by score among the starts with no conflict and a score above the
            // threshold is taken.
            if let Some(alt) = g.alternatives.iter().filter(|a| a.score > cfg.min_score && a.orf.length < g.best.orf.length)
                .find(|a| conflicts(m, &taken, &a.orf, cfg).is_empty()) {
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
    GenePrediction { model, genes, rejected, pretrained: None }
}

/// The upper bounds of the distance classes between neighbouring genes, in bases (the distance is negative when they
/// overlap). Everything above the last bound is one class, and its weight is the same for every far pair, which is
/// what lets the chain keep its running maximum (§4.17).
const JUNCTION_EDGES: [i64; 10] = [-120, -60, -30, -3, 0, 10, 30, 60, 150, 400];
const JUNCTION_BINS: usize = JUNCTION_EDGES.len() + 1;
/// How many bits the junction term may add or take away.
const JUNCTION_CLAMP: f64 = 3.0;

fn junction_bin(gap: i64) -> usize {
    let mut b = 0;
    while b < JUNCTION_EDGES.len() && gap > JUNCTION_EDGES[b] { b += 1; }
    b
}

/// How a pair of neighbouring genes is arranged: 0 — the same strand, 1 — their 5′ ends face each other
/// (the left gene on the minus strand), 2 — their 3′ ends face each other.
fn arrangement(left: &Orf, right: &Orf) -> usize {
    if left.strand == right.strand { 0 } else if left.strand < 0 { 1 } else { 2 }
}

/// The longest overlap that the random arrangement of the junction term allows, in bases.
const JUNCTION_NULL_OVERLAP: f64 = 300.0;

/// The null share of each distance class (see `junction_table`): with free space F per gene, a gap x > 0 has the
/// density e^(−x/F)/F and an overlap of up to `JUNCTION_NULL_OVERLAP` bases the density 1/F; the shares are normalised
/// by 1 + `JUNCTION_NULL_OVERLAP`/F, so they sum to one over all classes (a share below 10⁻⁴ is raised to it).
fn junction_null(free: f64) -> Vec<f64> {
    let tail = |x: i64| if x <= 0 { 1.0 } else { (-(x as f64) / free).exp() };
    let z = 1.0 + JUNCTION_NULL_OVERLAP / free;
    (0..JUNCTION_BINS).map(|b| {
        let hi = if b < JUNCTION_EDGES.len() { JUNCTION_EDGES[b] } else { i64::MAX / 4 };
        let lo = if b == 0 { i64::MIN / 4 } else { JUNCTION_EDGES[b - 1] };
        let gap = if hi > 0 { tail(lo.max(0)) - tail(hi) } else { 0.0 };
        let overlap = if lo < 0 { ((hi.min(0) as f64) - (lo as f64).max(-JUNCTION_NULL_OVERLAP)).max(0.0) / free } else { 0.0 };
        ((gap + overlap) / z).max(1e-4)
    }).collect()
}

/// The junction term of the chain (§4.18), in bits of log-odds, for each arrangement and distance class. Genes of a
/// genome are not scattered at random: in an operon the next gene starts a few bases after the previous one ends, or
/// overlaps it by four (the ATGA junction), and a pair with facing 3′ ends may overlap far more than a pair with
/// facing 5′ ends. The shares come from the genes of the previous pass; the random arrangement is a gene placed
/// independently (a half for the same strand, a quarter for each of the other two) with an exponential distribution
/// of the distance whose mean is the free space of the molecule per gene, F. Overlaps are part of that random
/// arrangement too: an overlap of x bases (0 < x ≤ `JUNCTION_NULL_OVERLAP`) has the density 1/F of a gap of zero, so
/// the null share of a class is its exponential share plus its overlap length over F, both over 1 + 300/F. The earlier
/// null gave every overlap class the same floor of 10⁻⁴, so any overlap of 30 bases or more hit the +3-bit clamp and
/// a long overlap looked as likely as an operon junction; with the overlap density a long overlap gets only what the
/// genes of the molecule show for it (eight RefSeq genomes, report §1.8: 97.77 % found, 1,275 false, against
/// 97.72 % and 1,286).
fn junction_table(m: &Molecule, previous: &[Orf], weight: f64) -> Vec<f64> {
    let mut genes: Vec<Orf> = previous.iter().copied().filter(|o| o.start + o.length <= m.length).collect();
    genes.sort_by_key(|o| o.start);
    let mut observed = vec![0.0f64; 3 * JUNCTION_BINS];
    let mut pairs = 0.0f64;
    let mut coding = 0i64;
    for o in &genes { coding += o.length; }
    for w in genes.windows(2) {
        let gap = w[1].start - (w[0].start + w[0].length);
        observed[arrangement(&w[0], &w[1]) * JUNCTION_BINS + junction_bin(gap)] += 1.0;
        pairs += 1.0;
    }
    if pairs < 20.0 { return vec![0.0; 3 * JUNCTION_BINS]; }
    let free = ((m.length - coding).max(1) as f64) / (genes.len().max(1) as f64);
    let null_gap = junction_null(free);
    let null_arrangement = [0.5, 0.25, 0.25];
    (0..3 * JUNCTION_BINS).map(|i| {
        let (a, b) = (i / JUNCTION_BINS, i % JUNCTION_BINS);
        let p = (observed[i] + 0.5) / (pairs + 0.5 * 3.0 * JUNCTION_BINS as f64);
        let q = (null_arrangement[a] * null_gap[b]).max(1e-9);
        weight * (p / q).log2().clamp(-JUNCTION_CLAMP, JUNCTION_CLAMP)
    }).collect()
}

struct Node { group: usize, start: usize, orf: Orf, weight: f64, lo: i64, hi: i64 }

/// The exact chain of genes (§4.17). The greedy pass takes the candidates by score and drops whatever conflicts with
/// what is already taken, so one strong frame can cost two real neighbours; in genomes with dense genes that is where
/// most of the losses are (M. tuberculosis: 71 of 125 genes missed at a matched number of false ones). Here the whole
/// set is chosen at once: of all sets of candidates in which neighbouring genes keep the allowed overlap
/// (`allowed_overlap`), the one with the greatest total score is taken. Dynamic programming over the candidates
/// sorted by their right end gives that maximum exactly, in O(n·log n) plus the near pairs:
///
/// `best(i) = score(i) + max(0, max { best(j) : j before i and compatible with i })`,
///
/// and a candidate that ends before the start of `i` is always compatible, so for that part a running maximum is
/// enough. The starts of a gene enter as candidates of their own, so the chain chooses the start as well; two starts
/// of one gene share the stop, overlap by more than the allowance and cannot both be in the chain.
///
/// Candidates that cross the origin of a circular molecule stay out of the chain and are added afterwards if they do
/// not conflict with it, as the greedy pass would.
fn chained(m: &Molecule, scored: &[PredictedGene], shadow: &[Vec<bool>], cfg: &GeneFinderSettings, junction: &[f64]) -> (Vec<(usize, GeneStart)>, Vec<usize>) {
    let mut nodes: Vec<Node> = vec![];
    for (k, g) in scored.iter().enumerate() {
        for (si, s) in std::iter::once(&g.best).chain(g.alternatives.iter()).enumerate() {
            if shadow[k][si] { continue; }
            if !(s.score > cfg.min_score) { continue; }
            if !cfg.alternative_starts && si > 0 { continue; }
            let (lo, hi) = (s.orf.start, s.orf.start + s.orf.length);
            if hi > m.length { continue; }
            // The weight in the chain is by how much the candidate beats the threshold: a chain of genes that only
            // just clear it is then worth more than one strong gene that blocks them, and a negative weight can never
            // get in (the chain only ever adds).
            nodes.push(Node { group: k, start: si, orf: s.orf, weight: s.score - cfg.min_score, lo, hi });
        }
    }
    nodes.sort_by(|a, b| a.hi.cmp(&b.hi).then_with(|| a.lo.cmp(&b.lo)));
    let reach = cfg.same_strand_overlap.max(cfg.tail_overlap).max(cfg.max_overlap).max(0);
    // Pairs farther apart than the last distance class all get the same junction weight, so they can still be taken
    // from the running maximum; the nearer ones are weighed one by one.
    let far_bits = if junction.is_empty() { 0.0 } else { junction[JUNCTION_BINS - 1] };
    let near = if junction.is_empty() { reach } else { reach.max(JUNCTION_EDGES[JUNCTION_EDGES.len() - 1]) };
    let bits = |j: &Node, i: &Node| -> f64 {
        if junction.is_empty() { return 0.0; }
        let gap = i.lo - j.hi;
        junction[arrangement(&j.orf, &i.orf) * JUNCTION_BINS + junction_bin(gap)]
    };
    let mut best = vec![f64::NEG_INFINITY; nodes.len()];
    let mut parent = vec![usize::MAX; nodes.len()];
    // The chain behind `j` must also leave room for `i`. Since `allowed_overlap` never lets a gene lie inside another,
    // this check cannot fail (ChainAll.lean, `walk_never_fires`) and the chain is the exact maximum; it stays as a
    // guard in case the rule changes. Before that cap, with the 3′ allowance above the shortest candidate, a short
    // start of a gene, a gene of the other strand covering it, and the long start of the first gene passed every
    // neighbour check, and two starts of one gene ended up in the chain. The walk stops at the first member that ends
    // before `i` begins, so it is short.
    let clear_of_ancestors = |j: usize, i: usize, parent: &[usize]| -> bool {
        let mut a = parent[j];
        while a != usize::MAX && nodes[a].hi > nodes[i].lo {
            if nodes[a].group == nodes[i].group || m.overlap(&nodes[a].orf, &nodes[i].orf) > allowed_overlap(&nodes[a].orf, &nodes[i].orf, cfg) { return false; }
            a = parent[a];
        }
        true
    };
    // `running[i]` — the greatest `best` among the nodes 0..=i (they are sorted by their right end), so the best
    // predecessor that does not touch the candidate at all is found by one binary search.
    let mut running = vec![f64::NEG_INFINITY; nodes.len()];
    let mut running_at = vec![usize::MAX; nodes.len()];
    for i in 0..nodes.len() {
        let mut take = 0.0f64;
        let mut from = usize::MAX;
        // the far ones: everything that ends no later than the start of this candidate
        let cut = nodes.partition_point(|n| n.hi <= nodes[i].lo - near);
        if cut > 0 && running[cut - 1] + far_bits > take { take = running[cut - 1] + far_bits; from = running_at[cut - 1]; }
        // the near ones: their distance has a weight of its own, and when they overlap they are checked by the rule of
        // their arrangement
        let mut j = cut;
        while j < i && nodes[j].hi <= nodes[i].lo + reach {
            if nodes[j].group != nodes[i].group {
                let value = best[j] + bits(&nodes[j], &nodes[i]);
                if value > take && m.overlap(&nodes[j].orf, &nodes[i].orf) <= allowed_overlap(&nodes[j].orf, &nodes[i].orf, cfg)
                    && clear_of_ancestors(j, i, &parent) {
                    take = value; from = j;
                }
            }
            j += 1;
        }
        best[i] = nodes[i].weight + take;
        parent[i] = from;
        let previous = if i > 0 { running[i - 1] } else { f64::NEG_INFINITY };
        if best[i] > previous { running[i] = best[i]; running_at[i] = i; }
        else { running[i] = previous; running_at[i] = if i > 0 { running_at[i - 1] } else { usize::MAX }; }
    }
    let mut at = (0..nodes.len()).fold(usize::MAX, |a, b| if a == usize::MAX || best[b] > best[a] { b } else { a });
    let mut taken: Vec<(usize, GeneStart)> = vec![];
    let mut chain: Vec<Orf> = vec![];
    while at != usize::MAX {
        let n = &nodes[at];
        let s = if n.start == 0 { scored[n.group].best.clone() } else { scored[n.group].alternatives[n.start - 1].clone() };
        taken.push((n.group, s));
        chain.push(n.orf);
        at = parent[at];
    }
    // the candidates that cross the origin — after the chain, as the greedy pass would
    let mut ring: Vec<usize> = (0..scored.len())
        .filter(|&k| !shadow[k][0] && scored[k].best.score > cfg.min_score && scored[k].best.orf.start + scored[k].best.orf.length > m.length)
        .collect();
    ring.sort_by(|&a, &b| scored[b].best.score.total_cmp(&scored[a].best.score));
    let chosen: HashSet<usize> = taken.iter().map(|(k, _)| *k).collect();
    for k in ring {
        if chosen.contains(&k) { continue; }
        if conflicts(m, &chain, &scored[k].best.orf, cfg).is_empty() {
            chain.push(scored[k].best.orf);
            taken.push((k, scored[k].best.clone()));
        }
    }
    let inside: HashSet<usize> = taken.iter().map(|(k, _)| *k).collect();
    let rest: Vec<usize> = (0..scored.len()).filter(|k| !inside.contains(k)).collect();
    (taken, rest)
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
    // Every piece lies in the 21 bases before the start (gap 4–15 plus a piece of at most 6), so they are read once
    // into `w`; `run[j][k]` counts the matches of w[j + t] against core[k + t] along the diagonal, so a piece of
    // length `len` from core offset `off` at window position `j` has `run[j][off] − run[j + len][off + len]` matches
    // and costs O(1) instead of `len` base reads.
    const W: usize = 21;
    let strand = m.strand(o.strand);
    let start = m.position(o);
    let n = core.len().min(6);
    let mut w = [4usize; W];
    for (j, x) in w.iter_mut().enumerate() { *x = strand.at(start - W as i64 + j as i64); }
    let mut run = [[0u8; 8]; W + 2];
    for j in (0..W).rev() { for k in (0..n).rev() { run[j][k] = run[j + 1][k + 1] + (w[j] == core[k] as usize) as u8; } }
    let eq = |j: usize, k: usize| w[j] == core[k] as usize;
    let mut mask = 0u32;
    for len in 3..=n {
        for off in 0..=(n - len) {
            for gap in 4..=15usize {
                let j = W - gap - len;
                let wrong = len - (run[j][off] - run[j + len][off + len]) as usize;
                let class = if wrong == 0 { len } else if wrong == 1 && len >= 5 && eq(j, off) && eq(j + len - 1, off + len - 1) { len - 2 } else { continue };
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
///    binding site cells among the chosen starts and among all starts of all candidates of the molecule are counted,
///    and the weight is the log2 of the ratio of the shares (no more than 4 nats in absolute value);
///    `START_ITERATIONS` passes.
/// 3. Start score = the corrected coding score + `start_weight` · (codon weight + binding site weight).
///
/// The base composition in front of the start (Prodigal's third term) is not taken into account: in the prototype it
/// gave no gain.
///
/// With `fixed` (a ready model, §4.25) the codon and binding site weights are given and not trained. The weights used
/// are returned, so that a ready model can keep them.
fn start_model(m: &Molecule, groups: &mut [(Vec<GeneStart>, bool)], bins: &[Vec<(usize, u32)>], cfg: &GeneFinderSettings, fixed: Option<(&[f64], &[f64])>) -> (Vec<f64>, Vec<f64>) {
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
    let mut prior_site = vec![PRIOR_SITE_NONE; SITE_BINS];
    for (class, row) in PRIOR_SITE.iter().enumerate() { for (distance, w) in row.iter().enumerate() { prior_site[1 + class * 4 + distance] = *w; } }
    let site_share = if cfg.rbs_weight > 0.0 { cfg.rbs_weight / RBS_WEIGHT_DEFAULT } else { 0.0 };
    let clamp = 4.0 / ln2;
    let score = |g: usize, k: usize, codon: &[f64], site: &[f64]| adjusted[g][k] + cfg.start_weight * (codon[bins[g][k].0] + site_share * site[best_bin(bins[g][k].1, site)]);
    let training: Vec<usize> = (0..groups.len()).filter(|&g| groups[g].1).collect();
    let mut codon_w = vec![0.0f64; 4];
    let mut site_w = vec![0.0f64; SITE_BINS];
    // The background is every start of every candidate of the molecule, as in Prodigal (train_starts_sd), not only
    // the starts of the training genes: the weights then measure a start against the starts of random frames, which
    // is the choice the gene/no-gene decision faces. Inside the training genes few TTG triplets stand in frame
    // (leucine is CTG there in a GC-rich genome), so with that background a TTG chosen now and then came out
    // enriched — +0.33 bits in S. coelicolor, where Prodigal gives TTG −7.2 nats of start score. Codons do not depend
    // on the weights, so their background is counted once; binding sites are counted once per distinct cell mask.
    let mut all_c = vec![0.0f64; 4];
    let mut masks: HashMap<u32, f64> = HashMap::new();
    for g in 0..groups.len() { for &(c, mask) in &bins[g] { all_c[c] += 1.0; *masks.entry(mask).or_insert(0.0) += 1.0; } }
    if let Some((codon, site)) = fixed { codon_w = codon.to_vec(); site_w = site.to_vec(); }
    for _ in 0..(if fixed.is_some() { 0 } else { START_ITERATIONS }) {
        let mut real_c = vec![0.0f64; 4];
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
        }
        for (&mask, &count) in &masks { all_s[best_bin(mask, &site_w)] += count; }
        codon_w = feature_weights(&real_c, &all_c, &PRIOR_CODON, clamp);
        site_w = feature_weights(&real_s, &all_s, &prior_site, clamp);
    }
    let on = cfg.short_start_scaling;
    let scores: Vec<Vec<f64>> = (0..groups.len()).map(|g| (0..groups[g].0.len()).map(|k| {
        let n = groups[g].0[k].orf.length;
        adjusted[g][k] + short_scaled(cfg.start_weight * codon_w[bins[g][k].0], n, on)
            + short_scaled(cfg.start_weight * site_share * site_w[best_bin(bins[g][k].1, &site_w)], n, on)
    }).collect()).collect();
    for (g, (starts, _)) in groups.iter_mut().enumerate() { for (k, s) in starts.iter_mut().enumerate() { s.score = scores[g][k]; } }
    (codon_w, site_w)
}

/// The overlap on one strand that is allowed between genes (Prodigal: 60 nt).
pub const SAME_STRAND_OVERLAP: i64 = 60;
/// Overlap of genes of opposite strands with facing 3′ ends. Prodigal allows 200 nt. With the greedy pass such a
/// threshold let shadows through on GC-rich genomes (acceptance set, §4.2: 200 nt gave 1007/1034 affected at 321/339
/// controls, 90 nt — 1002 at 338, 60 nt — 992 at 339), so it was 60. The exact chain weighs a long 3′ overlap against
/// the neighbours instead of taking the stronger gene first, and on eight RefSeq genomes (report §4.23) 120 nt found
/// 0.15 % more of the annotated genes than 60 nt for 24 more false ones (F1 96.89 against 96.86 %), while 200 nt
/// found no more than 120. A real 3′ overlap that long is common: 41 of the genes that only Prodigal found overlapped
/// a true neighbour by 62–200 nt that way.
pub const TAIL_OVERLAP: i64 = 120;

/// The numbers of the accepted genes (in `taken` order) with which the frame `o` overlaps by more than allowed.
fn conflicts(m: &Molecule, taken: &[Orf], o: &Orf, cfg: &GeneFinderSettings) -> Vec<usize> {
    taken.iter().enumerate().filter(|(_, t)| m.overlap(t, o) > allowed_overlap(t, o, cfg)).map(|(i, _)| i).collect()
}

/// The overlap allowed between an accepted gene `a` and a candidate `b`, from their mutual arrangement, and always
/// shorter than either of them: a gene never lies wholly inside another (Prodigal has the same rule, `dprog.c`).
/// Without that cap a short gene could sit inside the 120-nt allowance for facing 3′ ends; with it, every member of a
/// chain sorted by right end begins left of the next one, and checking the immediate predecessor is enough for the
/// chain to be the exact maximum (ChainAll.lean, `walk_never_fires`). On the eight RefSeq genomes of the report the
/// cap changed one gene of 30 298 (956 → 957 genes not in the annotation at threshold 0).
fn allowed_overlap(a: &Orf, b: &Orf, cfg: &GeneFinderSettings) -> i64 {
    let rule = if a.strand == b.strand { cfg.same_strand_overlap.max(cfg.max_overlap) } else {
        let (plus, minus) = if a.strand > 0 { (a, b) } else { (b, a) };
        // The 3′ end of a "+" gene is on the right, of a "−" gene on the left: they overlap with facing 3′ ends when
        // "+" begins further left.
        if plus.start < minus.start { cfg.tail_overlap.max(cfg.max_overlap) } else { cfg.max_overlap }
    };
    rule.min(a.length.min(b.length) - 1)
}

/// The shadow test for every start of a candidate (index 0 — the best start, then the alternatives, in order): on
/// the start's stretch (without the stop codon) one of the five other frames of the two strands scores higher by the
/// model than the frame itself. The test used to be made on the best start only, and a shadow verdict removed every
/// start of the candidate, so a real gene whose best start reached into a neighbour lost its shorter starts too; per
/// start, on eight RefSeq genomes (report §1.8), 97.83 % of the annotated genes were found against 97.77 %.
///
/// All starts share the stop, so the six frames are read once over the longest stretch: a start's own strand is a
/// suffix of it (the start moves the left end), the other strand a prefix (in its own coordinates the stretch ends
/// where the start is). At each position the context is built once and looked up in the three phases.
fn shadow_starts(m: &Molecule, cells: &MarkovCells, g: &PredictedGene) -> Vec<bool> {
    let starts: Vec<&Orf> = std::iter::once(&g.best.orf).chain(g.alternatives.iter().map(|a| &a.orf)).collect();
    let lens: Vec<usize> = starts.iter().map(|o| (o.length - 3).max(0) as usize).collect();
    let n = lens.iter().copied().max().unwrap_or(0);
    if n == 0 { return vec![false; starts.len()]; }
    let lo = starts[lens.iter().position(|&l| l == n).unwrap()];
    let first = m.position(lo);
    let other = m.length - first - n as i64;
    // The frame shifted by `shift` reads position i in phase (i + 3 − shift) % 3: for i % 3 = r that is r, r + 2 and
    // r + 1 (mod 3), the order in which `PHASES` lists the three phases of a cell.
    const PHASES: [[usize; 3]; 3] = [[0, 2, 1], [1, 0, 2], [2, 1, 0]];
    let step = |cell: u16, i: usize, acc: &mut [f64; 3]| {
        if cell == u16::MAX { return; }
        let (v, ph) = (&cells.table[cell as usize], &PHASES[i % 3]);
        acc[0] += v[ph[0]]; acc[1] += v[ph[1]]; acc[2] += v[ph[2]];
    };
    let mut order: Vec<usize> = (0..starts.len()).collect();
    order.sort_by_key(|&k| lens[k]);
    // Own strand: suffix sums from the right end, so the shortest start is complete first.
    let own_strand = if lo.strand >= 0 { &cells.forward } else { &cells.reverse };
    let mut own = vec![[0.0f64; 3]; starts.len()];
    let (mut acc, mut j) = ([0.0f64; 3], 0);
    while j < order.len() && lens[order[j]] == 0 { j += 1; }
    for i in (0..n).rev() {
        step(cells.at(own_strand, first + i as i64), i, &mut acc);
        while j < order.len() && n - lens[order[j]] == i { own[order[j]] = acc; j += 1; }
    }
    // Other strand: prefix sums in its own coordinates, again the shortest start first.
    let opp_strand = if lo.strand >= 0 { &cells.reverse } else { &cells.forward };
    let mut opp = vec![[0.0f64; 3]; starts.len()];
    let (mut acc, mut j) = ([0.0f64; 3], 0);
    while j < order.len() && lens[order[j]] == 0 { j += 1; }
    for i in 0..n {
        step(cells.at(opp_strand, other + i as i64), i, &mut acc);
        while j < order.len() && lens[order[j]] == i + 1 { opp[order[j]] = acc; j += 1; }
    }
    (0..starts.len()).map(|k| {
        let mine = own[k][0];
        lens[k] > 0 && (own[k][1] > mine || own[k][2] > mine || opp[k].iter().any(|&x| x > mine))
    }).collect()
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

#[cfg(test)]
mod new_algorithm_tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        fn below(&mut self, n: i64) -> i64 { (self.next() >> 11) as i64 % n.max(1) }
        fn unit(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
    }

    fn molecule(length: i64) -> Molecule {
        let bases = vec![b'A'; length as usize];
        let r = SeqRecord { bases, circular: false, ..Default::default() };
        Molecule::new(&r)
    }

    fn candidate(start: i64, length: i64, strand: i64, score: f64) -> PredictedGene {
        let orf = Orf { start, end: start + length, strand, frame: 0, length, terminated: true };
        let best = GeneStart { orf, start_codon: "ATG".into(), site: None, rbs: 0.0, coding: score, score };
        PredictedGene { best, alternatives: vec![], in_training_set: false, overlaps: vec![] }
    }

    /// Every pair of a set keeps its allowance (`allowed_overlap`), not only the neighbours.
    fn pairwise_allowed(m: &Molecule, chosen: &[&Orf], cfg: &GeneFinderSettings) -> bool {
        (0..chosen.len()).all(|a| (a + 1..chosen.len()).all(|b| m.overlap(chosen[a], chosen[b]) <= allowed_overlap(chosen[a], chosen[b], cfg)))
    }

    /// The best total over all subsets of `items` (best starts only) in which every pair keeps its allowance.
    fn full_search(m: &Molecule, items: &[PredictedGene], cfg: &GeneFinderSettings) -> f64 {
        let mut best = 0.0f64;
        for mask in 0u32..(1 << items.len()) {
            let chosen: Vec<&Orf> = (0..items.len()).filter(|i| mask >> i & 1 == 1).map(|i| &items[i].best.orf).collect();
            if !pairwise_allowed(m, &chosen, cfg) { continue; }
            let total: f64 = (0..items.len()).filter(|i| mask >> i & 1 == 1).map(|i| items[i].best.score).sum();
            if total > best { best = total; }
        }
        best
    }

    fn random_items(g: &mut Rng, n: usize, span: i64) -> Vec<PredictedGene> {
        (0..n).map(|_| {
            let length = 90 + 3 * g.below(60);
            let start = g.below(span - length);
            let strand = if g.next() % 2 == 0 { 1 } else { -1 };
            candidate(start, length, strand, 1.0 + 20.0 * g.unit())
        }).collect()
    }

    /// No start of any candidate is a shadow.
    fn no_shadow(items: &[PredictedGene]) -> Vec<Vec<bool>> {
        items.iter().map(|g| vec![false; 1 + g.alternatives.len()]).collect()
    }

    /// The chain (§4.17) must find exactly the greatest total score when every allowance is shorter than the shortest
    /// candidate (60 and 30 nt against 90): compared with a full search over all subsets of small random sets.
    #[test]
    fn chain_is_the_maximum_over_all_allowed_sets() {
        let cfg = GeneFinderSettings { chain: true, min_score: 0.0, alternative_starts: false, same_strand_overlap: 60, tail_overlap: 60, max_overlap: 30, ..Default::default() };
        let mut g = Rng(0x51ED_270F_u64 | 1);
        for case in 0..200 {
            let n = 2 + g.below(7) as usize;
            let m = molecule(900);
            let items = random_items(&mut g, n, 900);
            let (taken, rest) = chained(&m, &items, &no_shadow(&items), &cfg, &[]);
            assert_eq!(taken.len() + rest.len(), items.len(), "every candidate is either in the chain or out of it");
            let chain_total: f64 = taken.iter().map(|(_, s)| s.score).sum();
            let best = full_search(&m, &items, &cfg);
            assert!((chain_total - best).abs() < 1e-9, "case {case}: chain {chain_total}, full search {best}");
        }
    }

    /// With an allowance longer than the shortest candidate (the default 120 nt for facing 3′ ends, or Prodigal's 200)
    /// the chain must still be the exact maximum over all sets in which every pair keeps its allowance, because no gene
    /// may lie inside another (ChainAll.lean). Random sets far denser than a genome: up to nine candidates in 700 nt.
    /// Before the cap the chain reached the maximum in only 280 of these 300 cases.
    #[test]
    fn chain_with_long_overlaps_keeps_every_pair_allowed() {
        let cfg = GeneFinderSettings { chain: true, min_score: 0.0, alternative_starts: false, tail_overlap: 200, ..Default::default() };
        let mut g = Rng(0x7A11_0B5E_u64 | 1);
        let mut exact = 0;
        let cases = 300;
        for case in 0..cases {
            let n = 2 + g.below(8) as usize;
            let m = molecule(700);
            let items = random_items(&mut g, n, 700);
            let (taken, _) = chained(&m, &items, &no_shadow(&items), &cfg, &[]);
            let chosen: Vec<&Orf> = taken.iter().map(|(_, s)| &s.orf).collect();
            assert!(pairwise_allowed(&m, &chosen, &cfg), "case {case}: the chain breaks an allowance");
            let chain_total: f64 = taken.iter().map(|(_, s)| s.score).sum();
            let best = full_search(&m, &items, &cfg);
            assert!(chain_total <= best + 1e-9, "case {case}: chain {chain_total} above the full search {best}");
            if (chain_total - best).abs() < 1e-9 { exact += 1; }
        }
        assert_eq!(exact, cases, "the chain reached the maximum in only {exact} of {cases} cases");
    }

    /// A gene never lies wholly inside another, even when the overlap is within the allowance of the arrangement:
    /// a 100-nt minus-strand gene inside the 3′ end of a plus-strand gene (overlap 100 ≤ 120) is refused, the same
    /// gene sticking out by 30 nt (overlap 70) is accepted.
    #[test]
    fn a_gene_never_lies_inside_another() {
        let cfg = GeneFinderSettings::default();
        let m = molecule(3000);
        let plus = Orf { start: 1000, end: 1600, strand: 1, frame: 0, length: 600, terminated: true };
        let inside = Orf { start: 1450, end: 1550, strand: -1, frame: 0, length: 100, terminated: true };
        let out = Orf { start: 1530, end: 1630, strand: -1, frame: 0, length: 100, terminated: true };
        assert_eq!(m.overlap(&plus, &inside), 100);
        assert!(m.overlap(&plus, &inside) > allowed_overlap(&plus, &inside, &cfg));
        assert_eq!(m.overlap(&plus, &out), 70);
        assert!(m.overlap(&plus, &out) <= allowed_overlap(&plus, &out, &cfg));
        for (a, b) in [(&plus, &inside), (&plus, &out), (&inside, &out)] {
            assert_eq!(allowed_overlap(a, b, &cfg), allowed_overlap(b, a, &cfg), "the rule is symmetric");
            assert!(allowed_overlap(a, b, &cfg) < a.length.min(b.length));
        }
    }

    /// The case that used to put two starts of one gene into the chain (and panic) once the 3′ overlap allowance passed
    /// the shortest candidate: a short start of a minus-strand gene, a plus-strand gene whose 3′ end covers it, and the
    /// long start of the same minus-strand gene, each pair of neighbours within its allowance.
    #[test]
    fn two_starts_of_one_gene_never_share_the_chain() {
        let cfg = GeneFinderSettings { chain: true, min_score: 0.0, alternative_starts: true, tail_overlap: 200, ..Default::default() };
        let m = molecule(2000);
        let mut minus = candidate(1000, 600, -1, 10.0);
        minus.alternatives.push(candidate(1000, 150, -1, 10.0).best);
        let plus = candidate(900, 260, 1, 10.0);
        let items = vec![minus, plus];
        let (taken, _) = chained(&m, &items, &no_shadow(&items), &cfg, &[]);
        let groups: HashSet<usize> = taken.iter().map(|(k, _)| *k).collect();
        assert_eq!(groups.len(), taken.len(), "a gene appears twice in the chain");
        let chosen: Vec<&Orf> = taken.iter().map(|(_, s)| &s.orf).collect();
        assert!(pairwise_allowed(&m, &chosen, &cfg));
        let total: f64 = taken.iter().map(|(_, s)| s.score).sum();
        assert!((total - 20.0).abs() < 1e-9, "one start of each gene: {total}");
    }

    /// A candidate whose score is below the threshold can never be in the chain, and the chain of an empty set is empty.
    #[test]
    fn chain_leaves_out_what_is_below_the_threshold() {
        let cfg = GeneFinderSettings { chain: true, min_score: 5.0, alternative_starts: false, ..Default::default() };
        let m = molecule(600);
        let items = vec![candidate(0, 150, 1, 4.0), candidate(300, 150, 1, 9.0)];
        let (taken, rest) = chained(&m, &items, &no_shadow(&items), &cfg, &[]);
        assert_eq!(taken.len(), 1, "only the candidate above the threshold");
        assert_eq!(taken[0].0, 1);
        assert_eq!(rest, vec![0]);
        let (empty, _) = chained(&m, &[], &[], &cfg, &[]);
        assert!(empty.is_empty());
    }

    /// Every row of an interpolated model (§4.15) is a probability distribution, for any counts.
    #[test]
    fn interpolated_rows_are_distributions() {
        let mut g = Rng(0x1234_5678);
        for order in 0..4i64 {
            let contexts = 1usize << (2 * order);
            let counts: Vec<i64> = (0..contexts * 4).map(|_| g.below(40)).collect();
            let p = interpolated(order, &counts, 1.0, 50.0);
            assert_eq!(p.len(), contexts * 4);
            for ctx in 0..contexts {
                let sum: f64 = (0..4).map(|b| p[ctx * 4 + b]).sum();
                assert!((sum - 1.0).abs() < 1e-9, "order {order}, context {ctx}: sum {sum}");
                assert!((0..4).all(|b| p[ctx * 4 + b] > 0.0 || counts.iter().all(|&c| c == 0)));
            }
        }
    }

    /// With many observations the interpolated model is the maximum-likelihood one of the full context; with none it
    /// is the shorter context's model.
    #[test]
    fn interpolated_slides_between_the_orders() {
        let order = 1i64;
        let mut counts = vec![0i64; 4 * 4];
        counts[0 * 4 + 0] = 100_000;      // after A always A
        counts[1 * 4 + 1] = 10;           // after C — C, but only ten times
        counts[1 * 4 + 2] = 10;
        let p = interpolated(order, &counts, 1.0, 50.0);
        assert!(p[0] > 0.999, "a context seen often speaks for itself: {}", p[0]);
        // after G nothing was seen: the model of the empty context, whose counts are the sums over the contexts
        let short = interpolated(0, &[100_000, 10, 10, 0], 1.0, 50.0);
        for b in 0..4 { assert!((p[2 * 4 + b] - short[b]).abs() < 1e-9, "unseen context falls back to the shorter one"); }
    }

    /// Several training passes must not produce a non-finite score: the counts of the frame's own class are subtracted
    /// from that class (the error of 2026-12-19 subtracted the longest start of the group and the counts went negative,
    /// so the score became NaN and the sort of the genes panicked).
    #[test]
    fn several_passes_keep_the_scores_finite() {
        let mut g = Rng(0xA5A5_1234);
        let mut bases: Vec<u8> = (0..40_000).map(|_| b"ACGT"[g.below(4) as usize]).collect();
        // a few long frames so that there is something to train on
        let mut at = 500usize;
        while at + 1_500 < bases.len() {
            bases[at..at + 3].copy_from_slice(b"ATG");
            for k in (at + 3..at + 1_200).step_by(3) {
                let c = [b"GCT", b"AAA", b"GAT", b"TTC"][g.below(4) as usize];
                bases[k..k + 3].copy_from_slice(c);
            }
            bases[at + 1_200..at + 1_203].copy_from_slice(b"TAA");
            at += 1_800;
        }
        let record = SeqRecord { bases, circular: true, ..Default::default() };
        for passes in [1, 2, 3] {
            let cfg = GeneFinderSettings { passes, min_training_bases: 3_000, ..Default::default() };
            if let GeneFinderOutcome::Predicted { prediction } = find(&record, &cfg) {
                for gene in prediction.genes.iter().chain(prediction.rejected.iter()) {
                    assert!(gene.best.score.is_finite(), "passes {passes}: score {}", gene.best.score);
                    assert!(gene.alternatives.iter().all(|a| a.score.is_finite()));
                }
            }
        }
    }

    /// The length prior (§4.14) is the log-odds of the share of the class that the previous pass accepted: a class in
    /// which it accepted nothing is penalised, a class in which it accepted everything is rewarded.
    #[test]
    fn length_prior_follows_the_shares() {
        let groups: Vec<Vec<Orf>> = (0..100).map(|i| vec![Orf { start: i * 100, end: i * 100 + 90, strand: 1, frame: 0, length: 90, terminated: true }])
            .chain((0..10).map(|i| vec![Orf { start: 20_000 + i * 2_000, end: 20_000 + i * 2_000 + 1_500, strand: 1, frame: 0, length: 1_500, terminated: true }]))
            .collect();
        let previous: Vec<Orf> = groups.iter().skip(100).map(|g| g[0]).collect();   // only the long ones were accepted
        let table = length_prior(&groups, &previous, 1.0, false);
        assert!(table[prior_bin(90)] < -5.0, "a short class is penalised: {}", table[prior_bin(90)]);
        assert!(table[prior_bin(1_500)] > 2.0, "a long class is rewarded: {}", table[prior_bin(1_500)]);
        assert!(table.iter().all(|v| v.is_finite()));
    }

    /// The prior per frame (§4.14) counts every frame once, in the class of its longest start, so it cannot depend on
    /// which start of a frame the previous pass took: ten frames of five starts each, accepted once at the 150-base
    /// start and once at the 90-base one, give the same table, and the class of the longest start gets the reward.
    #[test]
    fn prior_per_frame_ignores_which_start_was_taken() {
        let lengths = [900i64, 600, 300, 150, 90];
        let groups: Vec<Vec<Orf>> = (0..10).map(|i| {
            let end = 1_000 + i * 2_000;
            lengths.iter().map(|&l| Orf { start: end - l, end, strand: 1, frame: 0, length: l, terminated: true }).collect()
        }).collect();
        let take = |l: i64| -> Vec<Orf> { groups.iter().map(|g| *g.iter().find(|o| o.length == l).unwrap()).collect() };
        let at_150 = length_prior(&groups, &take(150), 1.0, true);
        let at_90 = length_prior(&groups, &take(90), 1.0, true);
        assert_eq!(at_150, at_90);
        let p: f64 = (10.0 + 0.5) / (10.0 + 1.0);
        assert!((at_150[prior_bin(900)] - (p / (1.0 - p)).log2()).abs() < 1e-12);
        for l in [600, 300, 150, 90] {
            assert!((at_150[prior_bin(l)] - 1.0f64.log2()).abs() < 1e-12, "a class with no frames stays even: {l}");
        }
        // Counted by start instead, the accepted start's own class gets the reward and the longest start's class
        // is penalised.
        let by_start = length_prior(&groups, &take(150), 1.0, false);
        assert!(by_start[prior_bin(150)] > 0.0 && by_start[prior_bin(900)] < 0.0);
    }

    /// The short-gene scaling of the start evidence (§4.21): the identity from `SHORT_START` up and when switched off;
    /// below it the sign is kept, the order of two scores of one length is kept, the value tends to `x` at the limit,
    /// and a shorter gene never gains: for every `x` the scaled value does not fall as the length grows.
    #[test]
    fn short_scaling_keeps_sign_and_order() {
        let xs: Vec<f64> = (-40..=40).map(|i| i as f64 * 0.37).collect();
        for n in 1..400i64 {
            for &x in &xs {
                let y = short_scaled(x, n, true);
                assert_eq!(short_scaled(x, n, false), x);
                if n as f64 >= SHORT_START { assert_eq!(y, x); }
                assert_eq!(y.signum(), x.signum(), "sign at n={n}, x={x}");
                assert!(short_scaled(x, n + 1, true) >= y - 1e-12, "a longer gene is never scaled down more: n={n}, x={x}");
            }
            for w in xs.windows(2) { assert!(short_scaled(w[0], n, true) < short_scaled(w[1], n, true), "order at n={n}"); }
        }
        let last = SHORT_START as i64 - 1;
        for &x in &xs { assert!((short_scaled(x, last, true) - x).abs() <= x.abs() * 1.0 / (SHORT_START - 1.0) + 1e-12); }
    }

    fn record(bases: &[u8]) -> Molecule { Molecule::new(&SeqRecord { bases: bases.to_vec(), circular: false, ..Default::default() }) }

    /// A random molecule with three "genes" (frames on the forward strand) whose codons are drawn from a skewed set,
    /// so that the dicodon model has something to learn.
    fn dicodon_case(seed: u64) -> (Molecule, Vec<Orf>) {
        let mut rng = Rng(seed);
        let mut bases: Vec<u8> = (0..6_000).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
        let codons: [&[u8; 3]; 6] = [b"GCC", b"GAA", b"CTG", b"AAA", b"GGC", b"ATC"];
        let mut genes = vec![];
        for &start in &[300i64, 2_100, 3_900] {
            let n = 300i64;
            for c in 0..n { let k = codons[rng.below(6) as usize]; for i in 0..3 { bases[(start + 3 * c + i) as usize] = k[i as usize]; } }
            let stop = start + 3 * n;
            bases[stop as usize..stop as usize + 3].copy_from_slice(b"TAA");
            genes.push(Orf { start, end: stop + 3, strand: 1, frame: (start % 3) as i64, length: 3 * n + 3, terminated: true });
        }
        (record(&bases), genes)
    }

    /// The tempered dicodon weight (§4.24): never below log2 λ, positive exactly where the hexamer is more frequent in
    /// the training genes than in the molecule, and the plain log-odds shrunk towards 0 — |w| at λ is at most |w| at a
    /// smaller λ. λ = 0 turns the score off (Markov score instead), and the default is `DICODON_MIX`.
    #[test]
    fn dicodon_weight_is_bounded_and_keeps_its_sign() {
        assert_eq!(GeneFinderSettings::default().dicodon_mix, DICODON_MIX);
        let (m, genes) = dicodon_case(7);
        assert!(Dicodon::new(&m, &genes, 0.0).is_none());
        let soft = Dicodon::new(&m, &genes, 0.3).unwrap();
        let sharp = Dicodon::new(&m, &genes, 0.05).unwrap();
        let mut seen_negative = 0;
        for h in 0..4096 {
            let b = soft.background[h];
            if b <= 0.0 { assert_eq!(soft.weight[h], 0.0); continue; }
            let g = soft.genes[h] / soft.total;
            let w = soft.weight[h];
            assert!(w.is_finite());
            assert!(w >= 0.3f64.log2() - 1e-12, "weight {w} below log2 λ");
            assert_eq!(w > 1e-12, g > b + 1e-15, "sign of hexamer {h}");
            assert!(w.abs() <= sharp.weight[h].abs() + 1e-12, "mixing shrinks towards 0");
            if g == 0.0 { assert!((w - 0.3f64.log2()).abs() < 1e-12); seen_negative += 1; }
        }
        assert!(seen_negative > 0, "the case must contain hexamers absent from the genes");
    }

    /// The suffix sums are the plain sums of the weights from each codon to the stop; a training gene is scored with its
    /// own counts taken out, which is the same as a model trained without it.
    #[test]
    fn dicodon_suffix_and_leave_one_out() {
        let (m, genes) = dicodon_case(11);
        let d = Dicodon::new(&m, &genes, 0.3).unwrap();
        let t = genes[1];
        let strand = m.strand(1);
        let codons = (t.length - 3) / 3;
        let plain = d.suffix(strand, t.start, codons, None);
        for c in [0i64, 17, codons - 1] {
            let direct: f64 = (c..codons).map(|k| d.weight[hexamer(strand, t.start + 3 * k).unwrap()]).sum();
            assert!((plain[c as usize] - direct).abs() < 1e-9);
        }
        assert_eq!(plain[codons as usize], 0.0);
        let mut own = vec![0.0f64; 4096];
        let mut n = 0.0;
        Dicodon::count(&m, &t, &mut own, &mut n);
        assert_eq!(n, codons as f64);
        let loo = d.suffix(strand, t.start, codons, Some((&own[..], n)));
        let without = Dicodon::new(&m, &[genes[0], genes[2]], 0.3).unwrap();
        let reference = without.suffix(strand, t.start, codons, None);
        assert!((loo[0] - reference[0]).abs() < 1e-9, "{} vs {}", loo[0], reference[0]);
        assert!(loo[0] < plain[0], "its own counts no longer vote for it");
    }

    /// A frame with unreadable bases still gets a finite score: a step whose hexamer holds an N adds nothing.
    #[test]
    fn dicodon_skips_unknown_bases() {
        let (m0, genes) = dicodon_case(5);
        let mut bases: Vec<u8> = (0..m0.length).map(|p| LETTERS[m0.forward.at(p)]).collect();
        for p in 2_400..2_412 { bases[p as usize] = b'N'; }
        let m = record(&bases);
        let d = Dicodon::new(&m, &genes, 0.3).unwrap();
        let t = genes[1];
        let s = d.suffix(m.strand(1), t.start, (t.length - 3) / 3, None);
        assert!(s.iter().all(|x| x.is_finite()));
    }

    /// The upstream composition (§4.19): off at weight 0 or without a previous pass; a gene of the previous pass does
    /// not vote for itself (alone, at 50 % GC, it scores exactly 0); any other start with the same bases before it
    /// gets the full log-odds, here log2(1.6) per position.
    #[test]
    fn upstream_is_log_odds_without_its_own_vote() {
        let bases: Vec<u8> = b"ACGT".iter().cycle().take(2_000).copied().collect();
        let m = record(&bases);
        assert!((molecule_gc(&m) - 0.5).abs() < 1e-12);
        let gene = Orf { start: 400, end: 700, strand: 1, frame: 0, length: 300, terminated: true };
        assert!(Upstream::new(&m, &[gene], 0.0).is_none());
        assert!(Upstream::new(&m, &[], 2.0).is_none());
        let up = Upstream::new(&m, &[gene], 2.0).unwrap();
        assert_eq!(up.score(&m, &gene), 0.0);
        // Same phase of the ACGT repeat, so the same 32 bases before it.
        let other = Orf { start: 800, end: 1_100, strand: 1, frame: 0, length: 300, terminated: true };
        let expected = 2.0 * UPSTREAM.len() as f64 * 1.6f64.log2();
        assert!((up.score(&m, &other) - expected).abs() < 1e-9, "{} vs {expected}", up.score(&m, &other));
        // A start whose bases before it were never seen before a gene scores below 0 (each position log2(0.8)).
        let shifted = Orf { start: 801, end: 1_101, strand: 1, frame: 0, length: 300, terminated: true };
        let low = 2.0 * UPSTREAM.len() as f64 * 0.8f64.log2();
        assert!((up.score(&m, &shifted) - low).abs() < 1e-9);
        // No base before the molecule's start on a linear record: such positions add nothing.
        let edge = Orf { start: 0, end: 300, strand: 1, frame: 0, length: 300, terminated: true };
        assert_eq!(up.score(&m, &edge), 0.0);
    }
}

/// The fast paths (shared Markov cells, per-start shadow sums, the diagonal site table, rolling codons and hexamers)
/// against the plain versions they replaced, on random sequences of both topologies with N bases mixed in.
#[cfg(test)]
mod fast_path_tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
        fn below(&mut self, n: i64) -> i64 { (self.next() >> 11) as i64 % n.max(1) }
        fn unit(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
    }

    fn random_molecule(g: &mut Rng, length: usize, circular: bool, n_share: f64) -> Molecule {
        let bases: Vec<u8> = (0..length).map(|_| if g.unit() < n_share { b'N' } else { b"ACGT"[g.below(4) as usize] }).collect();
        Molecule::new(&SeqRecord { bases, circular, ..Default::default() })
    }

    fn random_model(g: &mut Rng, order: i64) -> CodingModel {
        let table = (0..3 * (1usize << (2 * order)) * 4).map(|_| g.unit() * 4.0 - 2.0).collect();
        CodingModel { order, training_orfs: vec![], training_bases: 0, background_bases: 0, pseudocount: 0.0, coding_counts: vec![], null_counts: vec![], table }
    }

    /// The previous shadow test, one frame at a time with `log_odds` (as it stood before §1.8).
    fn shadow_plain(m: &Molecule, model: &CodingModel, o: &Orf) -> (bool, f64) {
        let length = o.length - 3;
        if length <= 0 { return (false, f64::INFINITY); }
        let first = m.position(o);
        let other = m.length - first - length;
        let frame = |sign: i64, from: i64, shift: i64| -> f64 {
            let strand = m.strand(sign);
            (0..length).map(|i| log_odds(&model.table, strand, from + i, ((i + 3 - shift) % 3) as usize, model.order)).sum()
        };
        let own = frame(o.strand, first, 0);
        let mut best_other = f64::NEG_INFINITY;
        for (sign, from) in [(o.strand, first), (-o.strand, other)] {
            for shift in 0..3 {
                if sign == o.strand && shift == 0 { continue; }
                best_other = best_other.max(frame(sign, from, shift));
            }
        }
        (best_other > own, (best_other - own).abs())
    }

    /// The previous site search, base by base (as it stood before §1.8).
    fn site_mask_plain(m: &Molecule, o: &Orf, core: &[u8]) -> u32 {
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

    /// A stop-sharing group: one frame on `strand` ending at `end` (forward coordinates) with starts every few codons.
    fn group(g: &mut Rng, m: &Molecule, strand: i64) -> PredictedGene {
        let longest = 3 * (2 + g.below(m.length / 3 - 4));
        let end = longest + g.below(m.length - longest);
        let make = |length: i64| {
            let start = if strand > 0 { end - length } else { end - longest };
            let orf = if strand > 0 { Orf { start, end, strand, frame: 0, length, terminated: true } } else { Orf { start, end: start + length, strand, frame: 0, length, terminated: true } };
            GeneStart { orf, start_codon: "ATG".into(), site: None, rbs: 0.0, coding: 0.0, score: 0.0 }
        };
        let mut lengths = vec![longest];
        let mut l = longest - 3 * (1 + g.below(10));
        while l >= 3 { lengths.push(l); l -= 3 * (1 + g.below(15)); }
        let mut starts: Vec<GeneStart> = lengths.into_iter().map(make).collect();
        let best = starts.remove(g.below(starts.len() as i64) as usize);
        PredictedGene { best, alternatives: starts, in_training_set: false, overlaps: vec![] }
    }

    #[test]
    fn markov_cells_equal_log_odds_everywhere() {
        let mut g = Rng(0xCE11_5EED_u64 | 1);
        for case in 0..40 {
            let circular = case % 2 == 0;
            let order = g.below(HIGHEST_ORDER + 1);
            let len = 50 + g.below(400) as usize;
            let m = random_molecule(&mut g, len, circular, if case % 3 == 0 { 0.03 } else { 0.0 });
            let model = random_model(&mut g, order);
            let cells = MarkovCells::new(&m, &model);
            for (sign, cs) in [(1i64, &cells.forward), (-1, &cells.reverse)] {
                for p in -20..m.length + 20 {
                    let c = cells.at(cs, p);
                    for phase in 0..3 {
                        let want = log_odds(&model.table, m.strand(sign), p, phase, order);
                        let got = if c == u16::MAX { 0.0 } else { cells.table[c as usize][phase] };
                        assert_eq!(got.to_bits(), want.to_bits(), "case {case}, strand {sign}, p {p}, phase {phase}");
                    }
                }
            }
        }
    }

    #[test]
    fn shadow_starts_equal_the_frame_by_frame_test() {
        let mut g = Rng(0x5AAD_0F00_u64 | 1);
        let (mut checked, mut shadows) = (0, 0);
        for case in 0..60 {
            let circular = case % 2 == 1;
            let order = 1 + g.below(HIGHEST_ORDER);
            let len = 300 + g.below(1500) as usize;
            let m = random_molecule(&mut g, len, circular, if case % 4 == 0 { 0.02 } else { 0.0 });
            let model = random_model(&mut g, order);
            let cells = MarkovCells::new(&m, &model);
            for _ in 0..5 {
                let strand = if g.below(2) == 0 { 1 } else { -1 };
                let gr = group(&mut g, &m, strand);
                let fast = shadow_starts(&m, &cells, &gr);
                let all: Vec<&Orf> = std::iter::once(&gr.best.orf).chain(gr.alternatives.iter().map(|a| &a.orf)).collect();
                assert_eq!(fast.len(), all.len());
                for (k, o) in all.iter().enumerate() {
                    let (plain, margin) = shadow_plain(&m, &model, o);
                    // Sums taken in a different order can differ in the last bits; only a near-tie may flip.
                    if margin > 1e-9 { assert_eq!(fast[k], plain, "case {case}, start {k} of {}", all.len()); checked += 1; shadows += plain as usize; }
                }
            }
        }
        assert!(checked > 1000 && shadows > 100 && shadows < checked, "{checked} starts, {shadows} shadows");
    }

    #[test]
    fn site_mask_equals_the_base_by_base_search() {
        let mut g = Rng(0x0517_E5ED_u64 | 1);
        let cores: [&[u8]; 4] = [&[0, 2, 2, 0, 2, 2], &[2, 2, 0, 2, 2], &[0, 2, 2, 0], &[3, 0, 0, 2, 2, 0]];
        let mut kinds = HashSet::new();
        for case in 0..30 {
            let m = random_molecule(&mut g, 400, case % 2 == 0, if case % 5 == 0 { 0.05 } else { 0.0 });
            for core in cores {
                for start in 0..m.length - 3 {
                    for strand in [1i64, -1] {
                        let o = if strand > 0 { Orf { start, end: start + 3, strand, frame: 0, length: 3, terminated: true } } else { Orf { start: m.length - start - 3, end: m.length - start, strand, frame: 0, length: 3, terminated: true } };
                        let (fast, plain) = (site_mask(&m, &o, core), site_mask_plain(&m, &o, core));
                        assert_eq!(fast, plain, "case {case}, core {core:?}, start {start}, strand {strand}");
                        kinds.insert(fast);
                    }
                }
            }
        }
        assert!(kinds.len() > 100, "only {} distinct masks", kinds.len());
    }

    #[test]
    fn rolling_hexamers_equal_the_plain_counts() {
        let mut g = Rng(0x4E8A_3E25_u64 | 1);
        for case in 0..30 {
            let circular = case % 2 == 0;
            let len = 30 + g.below(600) as usize;
            let m = random_molecule(&mut g, len, circular, if case % 3 == 0 { 0.04 } else { 0.0 });
            let train = Orf { start: 0, end: 30, strand: 1, frame: 0, length: 30, terminated: true };
            let Some(d) = Dicodon::new(&m, &[train], 0.3) else { continue };
            let mut plain = vec![0.0f64; 4096];
            let mut seen = 0.0;
            for strand in [&m.forward, &m.reverse] {
                for p in 0..(m.length - 5).max(0) { if let Some(h) = hexamer(strand, p) { plain[h] += 1.0; seen += 1.0; } }
            }
            for h in 0..4096 { assert_eq!(d.background[h].to_bits(), (plain[h] / seen).to_bits(), "case {case}, hexamer {h}"); }
            for strand in [1i64, -1] {
                let codons = (m.length - 6) / 3;
                for first in [0i64, 1, 2] {
                    let s = d.suffix(m.strand(strand), first, codons, None);
                    let mut acc = 0.0;
                    for c in (0..codons).rev() {
                        acc += hexamer(m.strand(strand), first + 3 * c).map_or(0.0, |h| d.weight[h]);
                        assert_eq!(s[c as usize].to_bits(), acc.to_bits(), "case {case}, strand {strand}, frame {first}, codon {c}");
                    }
                }
            }
        }
    }

    /// The null shares of the junction term sum to one over all distance classes for any free space at which no share
    /// falls under the floor, and every overlap class gets the density 1/F per base.
    #[test]
    fn junction_null_is_a_distribution() {
        for free in [80.0, 100.0, 150.0, 200.0, 500.0, 1_000.0, 5_000.0] {
            let q = junction_null(free);
            assert_eq!(q.len(), JUNCTION_BINS);
            assert!(q.iter().all(|&x| x > 1e-4), "F = {free}: a share at the floor");
            let total: f64 = q.iter().sum();
            assert!((total - 1.0).abs() < 1e-12, "F = {free}: shares sum to {total}");
            let z = 1.0 + JUNCTION_NULL_OVERLAP / free;
            assert!((q[0] - 180.0 / free / z).abs() < 1e-15, "−300..−120");
            assert!((q[4] - 3.0 / free / z).abs() < 1e-15, "−3..0");
        }
    }
}

#[cfg(test)]
mod ready_model_tests {
    use super::*;

    fn record(path: &str) -> SeqRecord {
        let mut r = crate::seqio::read(std::path::Path::new(path)).expect("read");
        r.features.clear();
        r
    }

    #[test]
    fn the_ready_models_load_whole() {
        let models = ready_models();
        assert_eq!(models.len(), 50);
        let per = 3 * 16 * 4;
        for g in models {
            assert_eq!(g.order, 2, "{}", g.name);
            assert_eq!(g.markov.len(), per, "{}", g.name);
            assert_eq!(g.dicodon.len(), 4096, "{}", g.name);
            assert_eq!((g.start_codon.len(), g.site.len()), (4, SITE_BINS), "{}", g.name);
            assert_eq!(g.upstream.len(), UPSTREAM_LEN * 4, "{}", g.name);
            assert_eq!(g.length_prior.len(), PRIOR_BINS, "{}", g.name);
            assert_eq!(g.junction.len(), 3 * JUNCTION_BINS, "{}", g.name);
            assert!(g.code == 4 || g.code == 11, "{}", g.name);
            assert!(g.gc > 0.25 && g.gc < 0.75, "{}", g.name);
            for v in g.markov.iter().chain(&g.dicodon).chain(&g.start_codon).chain(&g.site).chain(&g.length_prior).chain(&g.junction) { assert!(v.is_finite(), "{}", g.name); }
        }
        // sorted by G+C, as the training example writes them
        assert!(models.windows(2).all(|w| w[0].gc <= w[1].gc));
        assert_eq!(models.iter().filter(|g| g.code == 4).count(), 3);
    }

    #[test]
    fn the_gc_window_is_prodigals() {
        for (gc, lo, hi) in [(0.5, 0.4322413, 0.5461791), (0.3, 0.2552513, 0.3729871), (0.2, 0.1667563, 0.35), (0.7, 0.6092313, 0.7193711), (0.8, 0.65, 0.8059671)] {
            let (a, b) = gc_window(gc);
            assert!((a - lo).abs() < 1e-6 && (b - hi).abs() < 1e-6, "{gc}: {a} {b}");
        }
    }

    #[test]
    fn upstream_tables_equal_the_base_by_base_score() {
        let mut rng = 0x5EED_u64;
        let mut next = || { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; rng };
        let bases: Vec<u8> = (0..3000).map(|_| b"ACGTN"[(next() % 41 / 10) as usize]).collect();
        for circular in [false, true] {
            let r = SeqRecord { bases: bases.clone(), circular, ..SeqRecord::default() };
            let m = Molecule::new(&r);
            let orf = |strand: i64, start: i64| Orf { strand, start, end: start + 300, length: 300, frame: 0, terminated: true };
            let previous: Vec<Orf> = (0..20).map(|k| orf(if k % 2 == 0 { 1 } else { -1 }, 40 + 130 * k)).collect();
            let up = Upstream::new(&m, &previous, 2.0).unwrap();
            let counts: Vec<f64> = up.counts.iter().flat_map(|x| x.iter().copied()).collect();
            let fixed = Upstream::fixed(&counts, molecule_gc(&m), 2.0).unwrap();
            for start in (0..2900).step_by(7) {
                for strand in [1, -1] {
                    let o = orf(strand, start);
                    let first = m.position(&o);
                    let mut codes = [4u8; UPSTREAM_LEN];
                    for (j, &d) in UPSTREAM.iter().enumerate() { codes[j] = m.strand(strand).at(first - d) as u8; }
                    assert_eq!(up.score(&m, &o).to_bits(), up.score_bases(&o, &codes).to_bits());
                    // the ready model's table is the trained one without the own-gene correction
                    let plain = fixed.score_bases(&o, &codes);
                    if !previous.contains(&o) { assert_eq!(plain.to_bits(), up.score(&m, &o).to_bits()); }
                }
            }
        }
    }

    #[test]
    fn codon_suffix_equals_the_strand_suffix() {
        let mut rng = 0xC0D0_u64;
        let mut next = || { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; rng };
        let bases: Vec<u8> = (0..4000).map(|_| b"ACGTACGTN"[(next() % 9) as usize]).collect();
        let r = SeqRecord { bases, circular: true, ..SeqRecord::default() };
        let m = Molecule::new(&r);
        let weight: Vec<f64> = (0..4096).map(|_| (next() % 2001) as f64 / 1000.0 - 1.0).collect();
        let d = Dicodon::fixed(&weight).unwrap();
        for strand in [1i64, -1] {
            for first in (0..4000).step_by(37) {
                let codons = 1 + (next() % 200) as i64;
                let s = m.strand(strand);
                let codes: Vec<u8> = (0..=codons).map(|i| codon_code(s, first + 3 * i).map_or(64, |c| c as u8)).collect();
                let a = d.suffix(s, first, codons, None);
                let b = d.suffix_codes(&codes, codons, None);
                assert_eq!(a.len(), b.len());
                for (x, y) in a.iter().zip(&b) { assert_eq!(x.to_bits(), y.to_bits()); }
            }
        }
    }

    /// pBR322 (4,361 bp) is far below `AUTO_SELF_TRAINING`: the default mode reads it with the ready models, which
    /// find its three genes, tet, rop and bla; the single mode trains on its two long frames alone.
    #[test]
    fn a_short_plasmid_gets_its_genes_from_the_ready_models() {
        let r = record(concat!(env!("CARGO_MANIFEST_DIR"), "/data/demo_pBR322.gb"));
        let single = GeneFinderSettings { mode: GeneFinderMode::Single, ..GeneFinderSettings::default() };
        match find(&r, &single) { GeneFinderOutcome::Predicted { prediction } => assert!(prediction.pretrained.is_none()), _ => {} }
        let GeneFinderOutcome::Predicted { prediction } = find(&r, &GeneFinderSettings::default()) else { panic!("no prediction") };
        let choice = prediction.pretrained.clone().expect("a ready model");
        assert!(choice.tried >= 1 && choice.tried <= 50);
        let (low, high) = gc_window(molecule_gc(&Molecule::new(&r)));
        assert!(choice.gc >= low && choice.gc <= high);
        let stops: HashSet<(i64, i64)> = prediction.genes.iter().map(|g| (g.best.orf.strand, if g.best.orf.strand > 0 { g.best.orf.end } else { g.best.orf.start })).collect();
        // tet 86..1276, rop 1915..2106, bla complement(3293..4153): stops at 1276, 2106 and (0-based) 3292
        for want in [(1, 1276), (1, 2106), (-1, 3292)] { assert!(stops.contains(&want), "{want:?} missing from {stops:?}"); }
        // the value that chose the model is the chain objective of its genes
        let g = ready_models().iter().find(|g| g.accession == choice.accession).unwrap();
        let v = chain_value(&Molecule::new(&r), &prediction.genes, &GeneFinderSettings::default(), g);
        assert_eq!(v.to_bits(), choice.value.to_bits());
        // the answer of the single mode is unchanged in shape: no `pretrained` key
        let json = serde_json::to_value(&GenePrediction { pretrained: None, ..prediction.clone() }).unwrap();
        assert!(json.get("pretrained").is_none());
    }

    #[test]
    fn learning_needs_a_genome() {
        let mut r = record(concat!(env!("CARGO_MANIFEST_DIR"), "/data/demo_pBR322.gb"));
        r.bases.truncate(1000);
        r.circular = false;
        assert!(learn(&r, &GeneFinderSettings::default(), "piece", "-").is_none());
        assert_eq!(chain_value(&Molecule::new(&r), &[], &GeneFinderSettings::default(), &ready_models()[0]), 0.0);
    }
}
