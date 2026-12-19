//! Multiple alignment: pairwise distances, a neighbour-joining tree, and progressive merging of profiles along the tree
//! (Feng & Doolittle 1987; Saitou & Nei 1987 in the formulation of Studier & Keppler 1988; the weights and profiles follow
//! ClustalW, Thompson et al. 1994).

use crate::annotation::{self, Kind};
use crate::msa_consistency;
use crate::model::dna;
use crate::num::format as nf;
use crate::Error;
use serde::{Deserialize, Serialize};

pub const GAP: u8 = 45;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Row {
    pub index: i64,
    pub name: String,
    #[serde(with = "crate::json::ascii")] pub bases: Vec<u8>,
    pub flipped: bool,
    #[serde(with = "crate::json::ascii")] pub aligned: Vec<u8>,
    pub weight: f64,
    pub offsets: Vec<i64>,
}

impl Row {
    pub fn new(index: i64, name: &str, bases: Vec<u8>, flipped: bool, aligned: Vec<u8>, weight: f64) -> Row {
        let mut offsets = Vec::with_capacity(aligned.len());
        let mut seen = 0i64;
        for &s in &aligned { offsets.push(seen); if s != GAP { seen += 1; } }
        Row { index, name: name.to_string(), bases, flipped, aligned, weight, offsets }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Column { pub index: i64, pub majority: u8, pub support: i64, pub tie: bool, pub differing: Vec<i64> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Difference {
    pub row: i64,
    pub kind: Kind,
    pub columns: (i64, i64),
    pub position: i64,
    pub reference_position: i64,
    pub reference: Vec<u8>,
    pub found: Vec<u8>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Tree {
    #[serde(rename = "leaf")] Leaf { row: i64, length: f64 },
    #[serde(rename = "node")] Node { left: Box<Tree>, right: Box<Tree>, length: f64 },
}

impl Tree {
    pub fn length(&self) -> f64 { match self { Tree::Leaf { length, .. } | Tree::Node { length, .. } => *length } }
    pub fn leaves(&self) -> Vec<i64> {
        match self { Tree::Leaf { row, .. } => vec![*row], Tree::Node { left, right, .. } => { let mut v = left.leaves(); v.extend(right.leaves()); v } }
    }
    pub fn newick(&self, names: Option<&[String]>) -> String { self.text(names, true) + ";" }
    fn text(&self, names: Option<&[String]>, root: bool) -> String {
        match self {
            Tree::Leaf { row, length } => format!("{}:{}", Self::label(*row, names), nf(*length, 5)),
            Tree::Node { left, right, length } => {
                let inner = format!("({},{})", left.text(names, false), right.text(names, false));
                if root { inner } else { format!("{}:{}", inner, nf(*length, 5)) }
            }
        }
    }
    fn label(row: i64, names: Option<&[String]>) -> String {
        let Some(names) = names else { return row.to_string() };
        if row < 0 || row as usize >= names.len() { return row.to_string(); }
        let reserved = " \t\n\r(),:;[]'";
        let safe: String = names[row as usize].chars().map(|c| if reserved.contains(c) { '_' } else { c }).collect();
        if safe.is_empty() { row.to_string() } else { safe }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct MultipleAlignment {
    pub rows: Vec<Row>,
    pub columns: Vec<Column>,
    pub pairwise_identity: Vec<Vec<f64>>,
    pub aligned_identity: Vec<Vec<f64>>,
    pub tree: Tree,
    /// The alignment was computed in the "thorough" mode (probabilistic consistency, `msa_consistency`).
    #[serde(default)]
    pub thorough: bool,
}

impl MultipleAlignment {
    pub fn majority_sequence(&self) -> Vec<u8> { self.columns.iter().filter(|c| c.majority != GAP).map(|c| c.majority).collect() }

    /// The differences of a row from a reference (another row, or the per-column majority), gathered into runs.
    pub fn differences(&self, row: i64, reference: Option<i64>) -> Vec<Difference> {
        if row < 0 || row as usize >= self.rows.len() { return vec![]; }
        if let Some(r) = reference { if r < 0 || r as usize >= self.rows.len() { return vec![]; } }
        let own = &self.rows[row as usize];
        let mut out = vec![];
        let mut kind = Kind::Match;
        let (mut first, mut last, mut position, mut reference_position) = (0i64, 0i64, 0i64, 0i64);
        let (mut expected, mut found): (Vec<u8>, Vec<u8>) = (vec![], vec![]);
        let mut reference_seen = 0i64;
        for c in 0..self.columns.len() {
            let e = match reference { Some(r) => self.rows[r as usize].aligned[c], None => self.columns[c].majority };
            let a = own.aligned[c];
            if a == GAP && e == GAP { continue; }
            let now = if a != e { if e == GAP { Kind::Insertion } else if a == GAP { Kind::Deletion } else { Kind::Mismatch } } else { Kind::Match };
            if now != kind {
                if kind != Kind::Match {
                    out.push(Difference { row, kind, columns: (first, last), position, reference_position, reference: std::mem::take(&mut expected), found: std::mem::take(&mut found) });
                }
                kind = now; first = c as i64; last = c as i64;
                position = own.offsets[c]; reference_position = reference_seen;
                expected.clear(); found.clear();
            }
            if now != Kind::Match {
                last = c as i64 + 1;
                if e != GAP { expected.push(e); }
                if a != GAP { found.push(a); }
            }
            if e != GAP { reference_seen += 1; }
        }
        if kind != Kind::Match {
            out.push(Difference { row, kind, columns: (first, last), position, reference_position, reference: expected, found });
        }
        out
    }
}

/// Per-column summaries of already aligned rows.
pub fn summarize(aligned: &[Vec<u8>]) -> Vec<Column> {
    let Some(first) = aligned.first() else { return vec![] };
    let width = first.len();
    if aligned.iter().any(|r| r.len() != width) { return vec![]; }
    let mut out = Vec::with_capacity(width);
    let mut counts = [0i64; 256];
    let mut seen: Vec<u8> = vec![];
    for c in 0..width {
        seen.clear();
        for row in aligned { let s = row[c]; if counts[s as usize] == 0 { seen.push(s); } counts[s as usize] += 1; }
        let mut majority = seen[0];
        let mut support = counts[majority as usize];
        let mut tie = false;
        for &s in &seen[1..] {
            let count = counts[s as usize];
            if count > support { majority = s; support = count; tie = false; } else if count == support { tie = true; }
        }
        let differing: Vec<i64> = if seen.len() > 1 { (0..aligned.len()).filter(|&r| aligned[r][c] != majority).map(|r| r as i64).collect() } else { vec![] };
        for &s in &seen { counts[s as usize] = 0; }
        out.push(Column { index: c as i64, majority, support, tie, differing });
    }
    out
}

pub fn identity(x: &[u8], y: &[u8]) -> f64 {
    let (mut same, mut total) = (0i64, 0i64);
    for c in 0..x.len().min(y.len()) {
        if x[c] == GAP && y[c] == GAP { continue; }
        total += 1;
        if x[c] == y[c] { same += 1; }
    }
    if total == 0 { 0.0 } else { same as f64 / total as f64 * 100.0 }
}

// MARK: Computation

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Input { pub name: String, #[serde(with = "crate::json::ascii")] pub bases: Vec<u8> }

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Weighting { #[default] #[serde(rename = "by tree")] Tree, #[serde(rename = "equal")] Equal }

/// The computation mode (review, §4.14). The progressive scheme with scores of +2/−3/−6/−1 locks in the errors of the
/// early steps and, on strongly diverged sequences, loses many correct pairs; the "thorough" mode aligns by posterior
/// probabilities with consistency transformation through third sequences (ProbCons, `msa_consistency`). It is slower and
/// limited by the size of the set (`msa_consistency::MAX_ROWS`, `msa_consistency::MAX_LENGTH`,
/// `msa_consistency::MAX_CELLS`); beyond those limits the fast computation is used.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Refinement {
    /// "Thorough" if the sequences diverge strongly (the mean pairwise identity is below `THOROUGH_BELOW`), the set is
    /// within the limits of the mode and no larger than `msa_consistency::AUTO_MAX_CELLS`; otherwise fast.
    #[default] #[serde(rename = "auto")] Auto,
    /// The progressive computation, as before.
    #[serde(rename = "fast")] Fast,
    /// Always "thorough", if the set is within the limits of the mode.
    #[serde(rename = "accurate")] Thorough,
    /// "Thorough" with the structure of the RNA taken into account: every row is folded, and the probability that a base
    /// pairs downstream, upstream or not at all enters the pair model as a factor on the emission of the "pair of bases"
    /// state (`msa_structure`). Each row costs a partition function, so this is the slowest mode by far and is meant for
    /// non-coding RNA, where the structure is conserved and the sequence often is not. If a row cannot be folded (too
    /// long for `msa_structure::MAX_LENGTH`), the set is aligned as in "accurate".
    #[serde(rename = "structure")] Structure,
}

/// The threshold of the "auto" mode: the mean pairwise identity, in %, below which "thorough" is chosen. On the Rfam seed
/// reference alignments (476 families), at identities of 60–80 % "thorough" gave an SP of 0.929 against 0.859 for "fast"
/// in the same time (3 s against 2 s over 150 families).
///
/// It used to be 80, on the ground that above that identity the difference in SP is under 0.01. Measured again on 300
/// Rfam seed families (2026-12-19, bench `compare_msa.py`, one thread), that ground did not hold: "thorough" everywhere
/// it fits gave an SP of 0.922 against 0.913 for "auto at 80" and 0.878 for "fast", it was better than "fast" on 235
/// families and worse on 27 (mean loss 0.013 against a mean gain of 0.058), and the number of families where MAFFT 7.505
/// `--auto` beat us fell from 99 to 63. The cost is the median time, 34 ms against 4 ms — still under MAFFT's 123 ms. So
/// the identity no longer decides: what decides is whether the set fits `msa_consistency::AUTO_MAX_CELLS`.
pub const THOROUGH_BELOW: f64 = 100.0;
/// How many passes over the branches of the tree to make while refining in the "thorough" mode (a pass without any
/// improvement stops it earlier).
pub const REFINE_PASSES: usize = 2;
/// The default weight of the structural factor in the "structure" mode. Measured on 300 Rfam seed families
/// (2026-12-19): 0.2 was the best of 0.1, 0.15, 0.2, 0.25, 0.3, 0.5 and 0.75; above 0.5 the structure starts to
/// overrule the sequence and the alignment gets worse than without it.
pub const STRUCTURE_WEIGHT: f64 = 0.2;
/// The default λ of the four-way consistency in the "structure" mode. 1 was the best of 0, 0.2, 0.5, 0.7, 1, 1.5 and
/// 3; at 3 the structural support outweighs the posteriors themselves and the alignment gets worse.
pub const STRUCTURE_FOUR_WAY: f64 = 1.0;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct Settings {
    pub max_length: i64,
    pub r#match: f64,
    pub mismatch: f64,
    pub gap_open: f64,
    pub gap_extend: f64,
    pub weighting: Weighting,
    pub min_weight: f64,
    /// Flip rows by the better match (the reverse complement, if it fits better), like the `--adjustdirection` option in
    /// MAFFT. Off by default, as in MAFFT: rows are taken on the strand they are given on. That is what is needed for RNA
    /// (which has no reverse complement) and for sets with a known strand, and a silent flip on RNA spoiled both the
    /// alignment and the accuracy estimate (review, §4.13, decision B4). Turn it on deliberately, for sets assembled from
    /// reads on different strands.
    pub adjust_direction: bool,
    pub refinement: Refinement,
    /// How far the structure is allowed to move the pair model in the "structure" mode: `(1 − w) + w·s/s̄` on the
    /// emission of the "pair of bases" state. 0 makes the mode the same as "accurate".
    pub structure_weight: f64,
    /// λ of the four-way consistency (`msa_consistency::four_way`): how strongly a pair of aligned bases supports the
    /// alignment of their pairing partners. 0 leaves the posteriors as the pair model gave them.
    pub structure_four_way: f64,
}
impl Default for Settings {
    fn default() -> Self {
        Settings { max_length: 60_000, r#match: 2.0, mismatch: -3.0, gap_open: -6.0, gap_extend: -1.0, weighting: Weighting::Tree, min_weight: 0.1,
                   adjust_direction: false, refinement: Refinement::Auto, structure_weight: STRUCTURE_WEIGHT, structure_four_way: STRUCTURE_FOUR_WAY }
    }
}

fn err(value: serde_json::Value, message: String) -> Error { Error::typed("MultipleAlignError", value, &message) }
fn too_few(n: usize) -> Error { err(serde_json::json!({"tooFew": {"_0": n}}), format!("A multiple alignment needs at least two sequences, given: {n}")) }
fn empty(name: &str) -> Error { err(serde_json::json!({"empty": {"name": name}}), format!("Sequence “{name}” is empty")) }
fn too_long(name: &str, length: usize, limit: i64) -> Error {
    err(serde_json::json!({"tooLong": {"name": name, "length": length, "limit": limit}}),
        format!("Sequence “{name}” of length {length} nt is longer than the limit {limit} nt: such molecules are compared by other means"))
}
fn gap_symbol(name: &str) -> Error { err(serde_json::json!({"gapSymbol": {"name": name}}), format!("Sequence “{name}” contains “-”: remove gaps before aligning")) }
fn too_large(columns: usize, limit: i64) -> Error { err(serde_json::json!({"tooLarge": {"columns": columns, "limit": limit}}), format!("The alignment grew to {columns} columns and does not fit the limit {limit} nt")) }
fn cancelled() -> Error { err(serde_json::json!({"cancelled": {}}), "Alignment stopped".into()) }

/// The stages reported to the progress callback: 1 — pairwise distances, 2 — the tree, 3 — merging of profiles; in the
/// "thorough" mode also 4 — pair probabilities and the consistency transformation, and 5 — refinement along the branches
/// of the tree.
pub fn align(inputs: &[Input], s: &Settings) -> Result<MultipleAlignment, Error> {
    let n = inputs.len();
    if n < 2 { return Err(too_few(n)); }
    for i in inputs {
        if i.bases.is_empty() { return Err(empty(&i.name)); }
        if i.bases.len() as i64 > s.max_length { return Err(too_long(&i.name, i.bases.len(), s.max_length)); }
        if i.bases.contains(&GAP) { return Err(gap_symbol(&i.name)); }
    }
    let pairs = n * (n - 1) / 2;
    let steps = pairs + (n - 1);
    let mut finished = 0usize;
    let report = |stage: i64, done: usize, total: usize, finished: usize| -> Result<(), Error> {
        if crate::progress::report_stage(stage, done as i64, total as i64, finished as f64 / steps as f64) { Ok(()) } else { Err(cancelled()) }
    };
    let mut identity_m = vec![vec![100.0f64; n]; n];
    let mut flips = vec![vec![false; n]; n];
    report(1, 0, pairs, finished)?;
    // The pairwise alignments run in parallel (each is independent); progress is reported as they complete.
    let list: Vec<(usize, usize)> = (0..n).flat_map(|i| ((i + 1)..n).map(move |j| (i, j))).collect();
    let pair_align = if s.adjust_direction { annotation::align } else { annotation::align_forward };
    let results = crate::par::map_progress(&list, |&(i, j)| pair_align(&inputs[i].bases, &inputs[j].bases, s.max_length),
        |done| crate::progress::report_stage(1, done as i64, pairs as i64, done as f64 / steps as f64));
    let Some(results) = results else { return Err(cancelled()) };
    for (&(i, j), pair) in list.iter().zip(results) {
        let Some(pair) = pair else {
            let longer = if inputs[i].bases.len() >= inputs[j].bases.len() { &inputs[i] } else { &inputs[j] };
            return Err(too_long(&longer.name, longer.bases.len(), s.max_length));
        };
        let id = pair.identity();
        identity_m[i][j] = id; identity_m[j][i] = id;
        flips[i][j] = pair.flipped; flips[j][i] = pair.flipped;
        finished += 1;
    }
    let flipped = orientations(&identity_m, &flips);
    let oriented: Vec<Vec<u8>> = (0..n).map(|i| if flipped[i] { dna::reverse_complement(&inputs[i].bases) } else { inputs[i].bases.clone() }).collect();
    report(2, 0, 1, finished)?;
    let mut distances = vec![vec![0.0f64; n]; n];
    for i in 0..n { for j in 0..n { if i != j { distances[i][j] = 1.0 - identity_m[i][j] / 100.0; } } }
    let tree = guide_tree(&distances);
    let weights = if s.weighting == Weighting::Tree { tree_weights(&tree, n, s.min_weight) } else { vec![1.0; n] };
    report(2, 1, 1, finished)?;
    let mut symbol_index = [-1i64; 256];
    let mut symbols = 0usize;
    for bases in &oriented { for &b in bases { if symbol_index[b as usize] < 0 { symbol_index[b as usize] = symbols as i64; symbols += 1; } } }
    fn build(node: &Tree, oriented: &[Vec<u8>], weights: &[f64], symbol_index: &[i64; 256], symbols: usize, s: &Settings,
             merged: &mut usize, finished: &mut usize, n: usize, steps: usize) -> Result<Profile, Error> {
        match node {
            Tree::Leaf { row, .. } => Ok(Profile { members: vec![*row as usize], rows: vec![oriented[*row as usize].clone()] }),
            Tree::Node { left, right, .. } => {
                let a = build(left, oriented, weights, symbol_index, symbols, s, merged, finished, n, steps)?;
                let b = build(right, oriented, weights, symbol_index, symbols, s, merged, finished, n, steps)?;
                let joined = merge(&a, &b, weights, symbol_index, symbols, s)?;
                *merged += 1; *finished += 1;
                if !crate::progress::report_stage(3, *merged as i64, (n - 1) as i64, *finished as f64 / steps as f64) { return Err(cancelled()); }
                Ok(joined)
            }
        }
    }
    let mean_identity = (0..n).flat_map(|i| ((i + 1)..n).map(move |j| (i, j))).map(|(i, j)| identity_m[i][j]).sum::<f64>() / pairs as f64;
    let thorough = msa_consistency::fits(&oriented) && match s.refinement {
        Refinement::Fast => false,
        Refinement::Thorough | Refinement::Structure => true,
        Refinement::Auto => mean_identity < THOROUGH_BELOW && msa_consistency::cells(&oriented) <= msa_consistency::AUTO_MAX_CELLS,
    };
    let aligned = if thorough {
        let same: Vec<Vec<f64>> = identity_m.iter().map(|r| r.iter().map(|v| v / 100.0).collect()).collect();
        let structure = if s.refinement == Refinement::Structure {
            let params = crate::rnafold::turner2004();
            crate::msa_structure::profiles(&oriented, params, s.structure_weight, s.structure_four_way, |_| true)
        } else { None };
        consistent(&oriented, &same, structure.as_deref(), &tree, s.max_length, finished as f64 / steps as f64)?
    } else {
        let mut merged = 0usize;
        report(3, 0, n - 1, finished)?;
        let whole = build(&tree, &oriented, &weights, &symbol_index, symbols, s, &mut merged, &mut finished, n, steps)?;
        let mut aligned = vec![vec![]; n];
        for (r, &m) in whole.members.iter().enumerate() { aligned[m] = whole.rows[r].clone(); }
        aligned
    };
    let rows: Vec<Row> = (0..n).map(|i| Row::new(i as i64, &inputs[i].name, oriented[i].clone(), flipped[i], aligned[i].clone(), weights[i])).collect();
    let mut aligned_identity = vec![vec![100.0f64; n]; n];
    for i in 0..n { for j in (i + 1)..n { let v = identity(&aligned[i], &aligned[j]); aligned_identity[i][j] = v; aligned_identity[j][i] = v; } }
    Ok(MultipleAlignment { rows, columns: summarize(&aligned), pairwise_identity: identity_m, aligned_identity, tree, thorough })
}

/// The "thorough" mode: the table of probabilities with the consistency transformation (stage 4), merging of profiles
/// along the tree (stage 3) and refinement along the branches of the tree (stage 5). The overall progress fraction runs
/// from `base` (what was done before this) to 1: stage 4 takes 70 % of the remainder, stage 3 10 % and stage 5 20 %.
fn consistent(oriented: &[Vec<u8>], same: &[Vec<f64>], structure: Option<&[crate::msa_structure::Profile]>, tree: &Tree,
              max_length: i64, base: f64) -> Result<Vec<Vec<u8>>, Error> {
    use msa_consistency as mc;
    let n = oriented.len();
    // The same table limit as in the fast mode (`merge`): no larger than the table of a pairwise alignment at the length
    // limit.
    let side = max_length as f64 + 1.0;
    let fits = |a: &mc::Profile, b: &mc::Profile| (a.width() + 1) as f64 * (b.width() + 1) as f64 <= side * side;
    let part = |from: f64, share: f64, done: usize, total: usize| base + (1.0 - base) * (from + share * done as f64 / total.max(1) as f64);
    let Some(lib) = mc::library(oriented, same, structure, |done, total| crate::progress::report_stage(4, done as i64, total as i64, part(0.0, 0.7, done, total)))
        else { return Err(cancelled()) };
    let mut merged = 0usize;
    fn build(node: &Tree, lib: &mc::Library, merged: &mut usize, n: usize, part: &dyn Fn(f64, f64, usize, usize) -> f64,
             fits: &dyn Fn(&mc::Profile, &mc::Profile) -> bool, max_length: i64) -> Result<mc::Profile, Error> {
        match node {
            Tree::Leaf { row, .. } => Ok(mc::Profile::leaf(*row as usize, lib.lengths[*row as usize])),
            Tree::Node { left, right, .. } => {
                let a = build(left, lib, merged, n, part, fits, max_length)?;
                let b = build(right, lib, merged, n, part, fits, max_length)?;
                if !fits(&a, &b) { return Err(too_large(a.width().max(b.width()), max_length)); }
                let (joined, _) = mc::merge(lib, &a, &b);
                *merged += 1;
                if !crate::progress::report_stage(3, *merged as i64, (n - 1) as i64, part(0.7, 0.1, *merged, n - 1)) { return Err(cancelled()); }
                Ok(joined)
            }
        }
    }
    let mut whole = build(tree, &lib, &mut merged, n, &part, &fits, max_length)?;
    // The branches of the tree: the group of leaves under a node against the rest; at the root both branches split the set
    // the same way.
    let mut splits: Vec<Vec<usize>> = vec![];
    fn collect(node: &Tree, root: bool, out: &mut Vec<Vec<usize>>) {
        if !root { out.push(node.leaves().into_iter().map(|r| r as usize).collect()); }
        if let Tree::Node { left, right, .. } = node { collect(left, false, out); collect(right, false, out); }
    }
    collect(tree, true, &mut splits);
    splits.retain(|g| g.len() < n);
    let mut seen = std::collections::HashSet::new();
    splits.retain(|g| { let mut key = vec![false; n]; for &i in g { key[i] = true; } if key[0] { for k in key.iter_mut() { *k = !*k; } } seen.insert(key) });
    splits.sort_by(|a, b| b.len().cmp(&a.len()));
    let total = splits.len() * REFINE_PASSES;
    let mut done = 0usize;
    for _ in 0..REFINE_PASSES {
        let mut improved = false;
        for group in &splits {
            let mut inside = vec![false; n];
            for &i in group { inside[i] = true; }
            let a: Vec<usize> = (0..n).filter(|&i| inside[i]).collect();
            let b: Vec<usize> = (0..n).filter(|&i| !inside[i]).collect();
            let (pa, pb) = (mc::sub_profile(&whole, &a), mc::sub_profile(&whole, &b));
            // A refinement that does not fit within the table limit is skipped: an alignment already exists.
            if fits(&pa, &pb) {
                let before = mc::cross(&lib, &whole, &a, &b);
                let (candidate, after) = mc::merge(&lib, &pa, &pb);
                if after > before + 1e-6 { whole = candidate; improved = true; }
            }
            done += 1;
            if !crate::progress::report_stage(5, done as i64, total as i64, part(0.8, 0.2, done, total)) { return Err(cancelled()); }
        }
        if !improved { break; }
    }
    let mut aligned = vec![vec![]; n];
    for (r, &m) in whole.members.iter().enumerate() {
        aligned[m] = whole.rows[r].iter().map(|p| p.map_or(GAP, |k| oriented[m][k as usize])).collect();
    }
    Ok(aligned)
}

/// The score of two aligned rows under the same scores: gap–gap columns are skipped, and a gap is opened anew if it was
/// not present in the same row in the previous counted column.
pub fn pair_score(x: &[u8], y: &[u8], s: &Settings) -> f64 {
    let mut total = 0.0;
    let mut last = 0u8; // 0 — a pair of bases, 1 — a gap in x, 2 — a gap in y
    for c in 0..x.len().min(y.len()) {
        let (gx, gy) = (x[c] == GAP, y[c] == GAP);
        if gx && gy { continue; }
        if gx || gy {
            let state = if gx { 1 } else { 2 };
            total += if last == state { s.gap_extend } else { s.gap_open };
            last = state;
        } else {
            total += if x[c] == y[c] { s.r#match } else { s.mismatch };
            last = 0;
        }
    }
    total
}

/// The weighted sum of the pairwise scores of the whole alignment (the weights are those of the profiles).
pub fn sum_of_pairs(aligned: &[Vec<u8>], weights: &[f64], s: &Settings) -> f64 {
    let n = aligned.len();
    let mut total = 0.0;
    for i in 0..n { for j in (i + 1)..n { total += weights[i] * weights[j] * pair_score(&aligned[i], &aligned[j], s); } }
    total
}

pub fn orientations(identity: &[Vec<f64>], flips: &[Vec<bool>]) -> Vec<bool> {
    let n = identity.len();
    let mut flipped = vec![false; n];
    if n <= 1 { return flipped; }
    let mut placed = vec![false; n];
    placed[0] = true;
    for _ in 1..n {
        let (mut best, mut from, mut best_identity) = (-1i64, -1i64, -1.0f64);
        for i in 0..n { if !placed[i] { continue; } for j in 0..n { if placed[j] { continue; } if identity[i][j] > best_identity { best_identity = identity[i][j]; best = j as i64; from = i as i64; } } }
        if best < 0 { break; }
        let (b, f) = (best as usize, from as usize);
        flipped[b] = flipped[f] != flips[f][b];
        placed[b] = true;
    }
    flipped
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Edge { pub a: usize, pub b: usize, pub length: f64 }

pub fn neighbour_joining(d: &[Vec<f64>]) -> Vec<Edge> {
    let n = d.len();
    if n < 2 { return vec![]; }
    let size = 2 * n - 2;
    let mut table = vec![vec![0.0f64; size]; size];
    for i in 0..n { for j in 0..n { table[i][j] = d[i][j]; } }
    let mut active: Vec<usize> = (0..n).collect();
    let mut edges = vec![];
    let mut next = n;
    while active.len() > 2 {
        let r = active.len();
        let mut sums = vec![0.0f64; size];
        for &i in &active { for &k in &active { sums[i] += table[i][k]; } }
        let mut best_s = f64::INFINITY;
        let (mut bx, mut by) = (0usize, 1usize);
        for x in 0..r { for y in (x + 1)..r {
            let (i, j) = (active[x], active[y]);
            let value = (r - 2) as f64 * table[i][j] - sums[i] - sums[j];
            if value < best_s { best_s = value; bx = x; by = y; }
        } }
        let (i, j) = (active[bx], active[by]);
        let to_i = table[i][j] / 2.0 + (sums[i] - sums[j]) / (2.0 * (r - 2) as f64);
        let to_j = table[i][j] - to_i;
        let u = next;
        next += 1;
        for &k in &active { if k != i && k != j { let v = (table[i][k] + table[j][k] - table[i][j]) / 2.0; table[u][k] = v; table[k][u] = v; } }
        edges.push(Edge { a: i, b: u, length: to_i.max(0.0) });
        edges.push(Edge { a: j, b: u, length: to_j.max(0.0) });
        active.remove(by);
        active.remove(bx);
        active.push(u);
    }
    edges.push(Edge { a: active[0], b: active[1], length: table[active[0]][active[1]].max(0.0) });
    edges
}

pub fn guide_tree(d: &[Vec<f64>]) -> Tree {
    let n = d.len();
    if n < 2 { return Tree::Leaf { row: 0, length: 0.0 }; }
    let nodes = 2 * n - 2;
    let mut neighbours: Vec<Vec<(usize, f64)>> = vec![vec![]; nodes];
    for e in neighbour_joining(d) { neighbours[e.a].push((e.b, e.length)); neighbours[e.b].push((e.a, e.length)); }
    let walk = |start: usize| -> (Vec<f64>, Vec<i64>) {
        let mut distance = vec![-1.0f64; nodes];
        let mut parent = vec![-1i64; nodes];
        let mut stack = vec![start];
        distance[start] = 0.0;
        while let Some(at) = stack.pop() {
            for &(node, length) in &neighbours[at] {
                if distance[node] < 0.0 { distance[node] = distance[at] + length; parent[node] = at as i64; stack.push(node); }
            }
        }
        (distance, parent)
    };
    let (mut span, mut far) = (-1.0f64, 1usize);
    let (mut distance, mut parent): (Vec<f64>, Vec<i64>) = (vec![], vec![]);
    for a in 0..n {
        let reached = walk(a);
        for b in (a + 1)..n {
            if reached.0[b] > span { span = reached.0[b]; far = b; distance = reached.0.clone(); parent = reached.1.clone(); }
        }
    }
    let half = span / 2.0;
    let mut lower = far;
    while parent[lower] >= 0 && distance[parent[lower] as usize] > half { lower = parent[lower] as usize; }
    let upper = parent[lower] as usize;
    fn subtree(node: usize, from: usize, length: f64, n: usize, neighbours: &[Vec<(usize, f64)>]) -> Tree {
        if node < n { return Tree::Leaf { row: node as i64, length }; }
        let children: Vec<Tree> = neighbours[node].iter().filter(|s| s.0 != from).map(|&(nd, l)| subtree(nd, node, l, n, neighbours)).collect();
        let mut it = children.into_iter();
        let (x, y) = (it.next().unwrap(), it.next().unwrap());
        join(x, y, length)
    }
    join(subtree(upper, lower, half - distance[upper], n, &neighbours), subtree(lower, upper, distance[lower] - half, n, &neighbours), 0.0)
}

fn join(x: Tree, y: Tree, length: f64) -> Tree {
    let fx = x.leaves().into_iter().min().unwrap_or(0);
    let fy = y.leaves().into_iter().min().unwrap_or(0);
    if fx <= fy { Tree::Node { left: Box::new(x), right: Box::new(y), length } } else { Tree::Node { left: Box::new(y), right: Box::new(x), length } }
}

pub fn raw_tree_weights(tree: &Tree, n: usize) -> Vec<f64> {
    let mut w = vec![0.0f64; n];
    fn descend(node: &Tree, inherited: f64, w: &mut Vec<f64>) {
        match node {
            Tree::Leaf { row, length } => { if *row >= 0 && (*row as usize) < w.len() { w[*row as usize] = inherited + length; } }
            Tree::Node { left, right, length } => {
                let share = inherited + length / node.leaves().len() as f64;
                descend(left, share, w); descend(right, share, w);
            }
        }
    }
    descend(tree, 0.0, &mut w);
    w
}

pub fn tree_weights(tree: &Tree, n: usize, floor: f64) -> Vec<f64> {
    let raw = raw_tree_weights(tree, n);
    let total: f64 = raw.iter().fold(0.0, |a, b| a + b);
    if !(total > 0.0) { return vec![1.0; n]; }
    let mean = total / n as f64;
    let lowest = floor.max(0.001);
    raw.iter().map(|w| (w / mean).max(lowest)).collect()
}

struct Profile { members: Vec<usize>, rows: Vec<Vec<u8>> }
impl Profile { fn length(&self) -> usize { self.rows.first().map_or(0, |r| r.len()) } }

fn composition(p: &Profile, weights: &[f64], symbol_index: &[i64; 256], symbols: usize) -> (Vec<f64>, Vec<f64>) {
    let length = p.length();
    let mut frequency = vec![0.0f64; length * symbols];
    let mut occupancy = vec![0.0f64; length];
    let mut total = 0.0;
    for &m in &p.members { total += weights[m]; }
    for (r, &m) in p.members.iter().enumerate() {
        let share = if total > 0.0 { weights[m] / total } else { 1.0 / p.members.len() as f64 };
        for (c, &symbol) in p.rows[r].iter().enumerate() {
            if symbol == GAP { continue; }
            frequency[c * symbols + symbol_index[symbol as usize] as usize] += share;
            occupancy[c] += share;
        }
    }
    (frequency, occupancy)
}

fn merge(a: &Profile, b: &Profile, weights: &[f64], symbol_index: &[i64; 256], symbols: usize, s: &Settings) -> Result<Profile, Error> {
    let (n, m) = (a.length(), b.length());
    let side = s.max_length as f64 + 1.0;
    if (n + 1) as f64 * (m + 1) as f64 > side * side { return Err(too_large(n.max(m), s.max_length)); }
    let (fa, oa) = composition(a, weights, symbol_index, symbols);
    let (fb, ob) = composition(b, weights, symbol_index, symbols);
    let bonus = s.r#match - s.mismatch;
    let low = -f64::MAX / 4.0;
    let mut previous = vec![0.0f64; m + 1];
    let mut current = vec![0.0f64; m + 1];
    let mut vertical = vec![low; m + 1];
    let w = m + 1;
    let mut moves = vec![0u8; (n + 1) * w];
    let mut edge = 0.0;
    for j in 1..=m { edge += (if j == 1 { s.gap_open } else { s.gap_extend }) * ob[j - 1]; previous[j] = edge; }
    let mut left = 0.0;
    for i in 1..=n {
        let ra = oa[i - 1];
        left += (if i == 1 { s.gap_open } else { s.gap_extend }) * ra;
        current[0] = left;
        let mut horizontal = low;
        let fai = &fa[(i - 1) * symbols..i * symbols];
        for j in 1..=m {
            let rb = ob[j - 1];
            let mut flags = 0u8;
            let (open_e, extend_e) = (current[j - 1] + s.gap_open * rb, horizontal + s.gap_extend * rb);
            if extend_e > open_e { horizontal = extend_e; flags |= 4; } else { horizontal = open_e; }
            let (open_f, extend_f) = (previous[j] + s.gap_open * ra, vertical[j] + s.gap_extend * ra);
            if extend_f > open_f { vertical[j] = extend_f; flags |= 8; } else { vertical[j] = open_f; }
            let fbj = &fb[(j - 1) * symbols..j * symbols];
            let mut shared = 0.0;
            for k in 0..symbols { shared += fai[k] * fbj[k]; }
            let mut value = previous[j - 1] + s.mismatch * ra * rb + bonus * shared;
            let mut mv = 1u8;
            if vertical[j] > value { value = vertical[j]; mv = 3; }
            if horizontal > value { value = horizontal; mv = 2; }
            current[j] = value;
            moves[i * w + j] = flags | mv;
        }
        std::mem::swap(&mut previous, &mut current);
    }
    let mut pairs: Vec<(i64, i64)> = Vec::with_capacity(n + m);
    let (mut i, mut j, mut state) = (n, m, 0u8);
    while i > 0 || j > 0 {
        if i == 0 { pairs.push((-1, j as i64 - 1)); j -= 1; continue; }
        if j == 0 { pairs.push((i as i64 - 1, -1)); i -= 1; continue; }
        let cell = moves[i * w + j];
        if state == 0 {
            match cell & 3 { 1 => { pairs.push((i as i64 - 1, j as i64 - 1)); i -= 1; j -= 1; } 2 => state = 2, _ => state = 3 }
        } else if state == 2 { pairs.push((-1, j as i64 - 1)); if cell & 4 == 0 { state = 0; } j -= 1; }
        else { pairs.push((i as i64 - 1, -1)); if cell & 8 == 0 { state = 0; } i -= 1; }
    }
    pairs.reverse();
    let mut rows = Vec::with_capacity(a.rows.len() + b.rows.len());
    for row in &a.rows { rows.push(pairs.iter().map(|p| if p.0 >= 0 { row[p.0 as usize] } else { GAP }).collect()); }
    for row in &b.rows { rows.push(pairs.iter().map(|p| if p.1 >= 0 { row[p.1 as usize] } else { GAP }).collect()); }
    let mut members = a.members.clone();
    members.extend(&b.members);
    Ok(Profile { members, rows })
}
