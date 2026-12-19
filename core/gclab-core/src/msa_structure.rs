//! Structural profiles for a multiple alignment of RNA: for every base, the probability that it pairs with a base
//! downstream, with one upstream, or with none at all, taken from the partition function of the ensemble
//! (`rnapf`) — our own folding model, not a second one.
//!
//! The profiles enter the pair model of `msa_consistency` as a factor on the emission of the "pair of bases" state,
//! so that two bases are aligned the more readily the more alike their structural roles are. The factor is the
//! Bhattacharyya coefficient of the two three-state distributions, Σₖ √(pₖ(a)·pₖ(b)), which is 1 for identical
//! profiles and 0 for disjoint ones, divided by its own mean over the matrix so that it does not shift the balance
//! between the pair state and the gap states.
//!
//! This is the idea of STRAL (Dalli, Wilm, Mainz & Steger, Bioinformatics 2006, 22:1593): align by base-pair
//! probability profiles rather than by sequence alone. The sequence term is kept as it was, and the structural term
//! multiplies it; MAFFT's X-INS-i and LocARNA instead align structures as such, which costs far more.

use crate::rnafold::{Model, Parameters};

/// The square roots of the three probabilities, one entry per base: ready for a dot product.
#[derive(Clone, Debug, Default)]
pub struct Profile {
    pub left: Vec<f64>,
    pub right: Vec<f64>,
    pub unpaired: Vec<f64>,
    /// How far the structural factor is allowed to move the emission: the factor is `(1 − w) + w·s/s̄`, so 0 is the
    /// alignment without structure and 1 is the coefficient taken at face value. A blend rather than a power, so that
    /// the mean factor stays exactly one whatever the weight.
    pub weight: f64,
    /// The base pairs the ensemble gives a probability of at least `MIN_PAIR`, as (first, second, probability).
    /// This is what the four-way consistency works on.
    pub pairs: Vec<(u32, u32, f32)>,
    /// λ of the four-way consistency; 0 leaves the posteriors as the pair model gave them.
    pub four_way: f64,
}

impl Profile {
    pub fn len(&self) -> usize { self.left.len() }
    pub fn is_empty(&self) -> bool { self.left.is_empty() }

    /// The mean of the coefficient over every cell of the matrix of this profile against `other`. Σ_{a,b} is the
    /// product of the sums, so this costs O(n + m) and not O(n·m).
    pub fn mean_against(&self, other: &Profile) -> f64 {
        let dot = |a: &[f64], b: &[f64]| a.iter().sum::<f64>() * b.iter().sum::<f64>();
        let cells = (self.len() * other.len()) as f64;
        if cells <= 0.0 { return 1.0; }
        let sum = dot(&self.left, &other.left) + dot(&self.right, &other.right) + dot(&self.unpaired, &other.unpaired);
        if sum > 0.0 { sum / cells } else { 1.0 }
    }
}

/// Longer than this a sequence is not folded: the partition function is O(n³) in time and O(n²) in memory.
pub const MAX_LENGTH: usize = 1200;
/// Base pairs below this probability are left out of the profile: they carry no weight in the four-way sum and
/// would only make it slower.
pub const MIN_PAIR: f64 = 0.01;


/// The profile of one sequence. `None` when the sequence is too long or the calculation was stopped.
pub fn profile(bases: &[u8], params: &Parameters, weight: f64, four_way: f64) -> Option<Profile> {
    let n = bases.len();
    if n == 0 || n > MAX_LENGTH { return None; }
    let codes = crate::fold::encode(bases);
    let model = Model::new(&codes, params);
    let mfe = crate::rnafold::run(&model, None, 1, &mut |_| true)?;
    let ensemble = crate::rnapf::inside(&model, mfe.energy, &mut |_| true)?;
    let p = crate::rnapf::pair_probabilities(&model, &ensemble, &mut |_| true)?;
    let mut left = vec![0f64; n];
    let mut right = vec![0f64; n];
    for i in 0..n {
        for j in i + 1..n {
            let v = p[i * n + j];
            if v > 0.0 { left[i] += v; right[j] += v; }
        }
    }
    // Rounding can push a sum a little past one; the three probabilities are kept a distribution.
    for i in 0..n {
        let paired = (left[i] + right[i]).min(1.0);
        if left[i] + right[i] > 1.0 {
            let scale = 1.0 / (left[i] + right[i]);
            left[i] *= scale; right[i] *= scale;
        }
        let _ = paired;
    }
    let unpaired: Vec<f64> = (0..n).map(|i| (1.0 - left[i] - right[i]).max(0.0).sqrt()).collect();
    let mut pairs: Vec<(u32, u32, f32)> = vec![];
    for i in 0..n {
        for j in i + 1..n {
            let v = p[i * n + j];
            if v >= MIN_PAIR { pairs.push((i as u32, j as u32, v as f32)); }
        }
    }
    Some(Profile { left: left.iter().map(|v| v.sqrt()).collect(), right: right.iter().map(|v| v.sqrt()).collect(), unpaired,
                   weight: weight.clamp(0.0, 1.0), pairs, four_way: four_way.max(0.0) })
}

/// The profiles of a whole set, folded in parallel. `None` if any one of them could not be computed — the mode then
/// falls back to the alignment without structure rather than mixing the two.
pub fn profiles(seqs: &[Vec<u8>], params: &Parameters, weight: f64, four_way: f64, report: impl FnMut(usize) -> bool) -> Option<Vec<Profile>> {
    let out = crate::par::map_progress(seqs, |s| profile(s, params, weight, four_way), report)?;
    if out.iter().any(|p| p.is_none()) { return None; }
    Some(out.into_iter().map(|p| p.unwrap()).collect())
}
