//! The ensemble of RNA secondary structures: the partition function (McCaskill 1990, Biopolymers 29:1105), the
//! probability of every base pair, and from those the structure of maximum expected accuracy (Lu, Gloor & Mathews
//! 2009, RNA 15:1805) and the centroid of the ensemble (Ding, Chan & Lawrence 2005, RNA 11:1157).
//!
//! The recursions mirror those of `rnafold::fill` candidate for candidate: where the minimum takes a candidate, the
//! sum takes its Boltzmann weight. The decomposition of `fill` is unambiguous — every structure is counted by
//! exactly one candidate in every cell — so the sums are a partition function of exactly the same energy model as
//! our minimum free energy (RNAfold -d2), with no second set of conventions to keep in step.
//!
//! All the tables are scaled by one factor per base, `b = exp(−1.07·mfe / (n·RT))`, so that a cell's value stays
//! near one however long the chain is; without it the partition function of a chain over about 1200 bases
//! overflows a `f64`. Every recursion below carries the power of `b` that the scaling leaves behind, and the
//! powers cancel exactly in the probabilities (they are ratios), which is what `pair_probabilities` relies on.

use crate::fold::{BasePair, T37};
use crate::rnafold::{Model, MIN_HAIRPIN};
use crate::thermo::GAS_CONSTANT;

/// kcal/mol at 37 °C, the temperature of the Turner 2004 set.
pub const RT37: f64 = GAS_CONSTANT / 1000.0 * T37;

/// The Boltzmann weight of an energy; an impossible loop (infinite energy) weighs nothing.
#[inline]
fn weight(e: f64) -> f64 { if e.is_finite() { (-e / RT37).exp() } else { 0.0 } }


/// The sum of the products of two equally long slices, over four independent accumulators so that the processor
/// can keep four multiplications in flight (the same trick as `min_into` in `rnafold`). Floating point addition is
/// not associative, so the order of the four lanes is part of the answer; it is fixed, and the same every run.
#[inline]
fn dot4(a: &[f64], b: &[f64]) -> f64 {
    let len = a.len().min(b.len());
    let (a, b) = (&a[..len], &b[..len]);
    let mut acc = [0.0f64; 4];
    let mut k = 0;
    while k + 4 <= len {
        acc[0] += a[k] * b[k];
        acc[1] += a[k + 1] * b[k + 1];
        acc[2] += a[k + 2] * b[k + 2];
        acc[3] += a[k + 3] * b[k + 3];
        k += 4;
    }
    let mut tail = 0.0;
    while k < len { tail += a[k] * b[k]; k += 1; }
    ((acc[0] + acc[1]) + (acc[2] + acc[3])) + tail
}

/// The Boltzmann weights of the two-pair loops, worked out once per chain. Nine tenths of the inside pass and
/// three quarters of the outside one is the walk over internal loops, and doing it through `Model::two_pair` and
/// `exp` per candidate was most of that time; here the exponentials are taken once per table entry, and a
/// candidate costs two lookups and three multiplications. The small loops (1×1, 1×2, 2×1, 2×2) keep going through
/// `two_pair`: there are at most nine of them per pair, and they come from tables of their own.
struct Hot {
    /// exp(−mismatch/RT) over five letters, `a·125 + b·25 + c·5 + d`, for the general, the 1×n and the 2×3 table
    mm: [Vec<f64>; 3],
    /// exp(−(internal_init[l1+l2] + asymmetry)/RT), by `l1 · width + l2`
    init_asym: Vec<f64>,
    /// which of the three mismatch tables a loop of `l1 · width + l2` uses
    table_of: Vec<u8>,
    width: usize,
    bulge: Vec<f64>,
    stack: Vec<f64>,
    bclose: Vec<f64>,
    single_bulge_closing: bool,
}

impl Hot {
    fn new(m: &Model) -> Hot {
        let p = m.params;
        let mm_table = |t: &[f64]| -> Vec<f64> {
            let mut out = vec![1.0f64; 625];
            for a in 0..4 {
                for b in 0..5 {
                    for c in 0..4 {
                        for d in 0..5 {
                            let e = if b < 4 && d < 4 { t[a * 64 + b * 16 + c * 4 + d] } else { 0.0 };
                            out[a * 125 + b * 25 + c * 5 + d] = weight(e);
                        }
                    }
                }
            }
            out
        };
        let longest = p.max_internal_loop.max(0) as usize;
        let width = longest + 1;
        let mut init_asym = vec![0.0f64; width * width];
        let mut table_of = vec![0u8; width * width];
        for l1 in 0..width {
            for l2 in 0..width {
                if l1 + l2 > longest || l1 == 0 || l2 == 0 { continue; }
                let size = l1 + l2;
                let e = m.internal_init(size) + p.asymmetry_max.min(p.asymmetry * (l1 as f64 - l2 as f64).abs());
                init_asym[l1 * width + l2] = weight(e);
                table_of[l1 * width + l2] = if l1 == 1 || l2 == 1 { 1 } else if size == 5 { 2 } else { 0 };
            }
        }
        Hot {
            mm: [mm_table(&p.internal_mismatch), mm_table(&p.internal_mismatch1n), mm_table(&p.internal_mismatch23)],
            init_asym,
            table_of,
            width,
            bulge: (0..=longest + 1).map(|k| weight(m.bulge_init(k))).collect(),
            stack: p.stack.iter().map(|&e| weight(e)).collect(),
            bclose: p.bulge_closing.iter().map(|&e| weight(e)).collect(),
            single_bulge_closing: p.single_bulge_closing,
        }
    }

    /// The weight of the loop between the pairs (i, j) and (p, q), the one `Model::two_pair` gives the energy of.
    #[inline]
    fn two_pair(&self, m: &Model, i: usize, j: usize, p: usize, q: usize, outer: &[f64; 3]) -> f64 {
        let x = &m.x;
        let (l1, l2) = (p - i - 1, j - q - 1);
        let (a, c, b, d) = (x[i], x[j], x[p], x[q]);
        if l1 == 0 && l2 == 0 { return self.stack[a * 64 + b * 16 + c * 4 + d]; }
        if l1 == 0 || l2 == 0 {
            let size = l1 + l2;
            let mut w = self.bulge[size];
            if size == 1 {
                w *= self.stack[a * 64 + b * 16 + c * 4 + d];
                if !self.single_bulge_closing { return w; }
            }
            return w * self.bclose[a * 4 + c] * self.bclose[d * 4 + b];
        }
        if l1 <= 2 && l2 <= 2 { return weight(m.two_pair(i, j, p, q)); }
        let t = self.table_of[l1 * self.width + l2] as usize;
        self.init_asym[l1 * self.width + l2] * outer[t] * self.mm[t][d * 125 + x[q + 1] * 25 + b * 5 + x[p - 1]]
    }

    /// The mismatch weight of the outer pair, which every candidate of that pair shares.
    #[inline]
    fn outer(&self, m: &Model, i: usize, j: usize) -> [f64; 3] {
        let x = &m.x;
        let key = x[i] * 125 + x[i + 1] * 25 + x[j] * 5 + x[j - 1];
        [self.mm[0][key], self.mm[1][key], self.mm[2][key]]
    }
}

/// The inside tables of the ensemble. `zb[i][j]` is the partition function of everything enclosed by the pair
/// (i, j), that pair included; `zm`, `zm1` are its multibranch counterparts; `z5[j]` covers the bases before `j`
/// and `z3[i]` those from `i` on, both as the exterior loop sees them.
pub struct Ensemble {
    pub n: usize,
    /// per-base scale, see the module note
    pub b: f64,
    zb: Vec<f64>,
    zm: Vec<f64>,
    /// kept for a sampler of the ensemble: a traceback that picks among the candidates by their weight needs the
    /// same table, and nothing else reads it yet
    #[allow(dead_code)] zm1: Vec<f64>,
    z5: Vec<f64>,
    z3: Vec<f64>,
}

impl Ensemble {
    #[inline] pub fn zb(&self, i: usize, j: usize) -> f64 { self.zb[i * self.n + j] }
    /// `zm` and `zm1` are kept by columns, `[j * n + i]`, for the same reason as the tables of
    /// `rnafold::fill`: every loop that walks them walks the left end `i`, which is then a consecutive read.
    #[inline] fn zm(&self, i: usize, j: usize) -> f64 { if i < j && j < self.n { self.zm[j * self.n + i] } else { 0.0 } }

    /// The partition function of the whole chain, in the scaled units: multiply by `b^n` for the true value.
    pub fn scaled_total(&self) -> f64 { self.z5[self.n] }

    /// The free energy of the ensemble, −RT·ln Z. It is never above the minimum free energy, and the difference
    /// says how much of the ensemble lies beside the one best structure.
    pub fn ensemble_energy(&self) -> f64 {
        -RT37 * (self.z5[self.n].ln() + self.n as f64 * self.b.ln())
    }

    /// The same sum taken from the other end — equal to `scaled_total` up to rounding; a cheap check that the two
    /// exterior passes agree.
    pub fn scaled_total_backward(&self) -> f64 { self.z3[0] }
}

/// The inside pass. `mfe` is the minimum free energy of the same chain, used only to choose the scale.
pub fn inside(m: &Model, mfe: f64, progress: &mut dyn FnMut(f64) -> bool) -> Option<Ensemble> {
    let n = m.n;
    let params = m.params;
    let max_loop = params.max_internal_loop;
    let min_loop = MIN_HAIRPIN as i64;
    let mb = params.multibranch;
    // The scale: one base of a typical structure. 1.07 is ViennaRNA's margin — the mean is a little below the
    // minimum, so the cells drift up a touch rather than down.
    let b = if n > 0 && mfe.is_finite() && mfe < 0.0 { (-1.07 * mfe / (n as f64 * RT37)).exp() } else { 1.0 };
    let ib = 1.0 / b;
    // ib_pow[k] = b^(−k), for the loops; the longest thing we divide by is the whole chain (a hairpin).
    let mut ib_pow = vec![1.0f64; n + 2];
    for k in 1..n + 2 { ib_pow[k] = ib_pow[k - 1] * ib; }
    let hot = Hot::new(m);
    let cells = (n * n).max(1);
    let mut zb = vec![0.0f64; cells];
    let mut zm = vec![0.0f64; cells];
    let mut zm1 = vec![0.0f64; cells];
    let mut row_branch = vec![0.0f64; n.max(1)];
    // ZM of the current row and of the row below it, kept by rows as well: the closing of a multibranch loop
    // reads the row below from left to right.
    let mut zm_row = vec![0.0f64; n.max(1)];
    let mut zm_below = vec![0.0f64; n.max(1)];
    let w_pu = mb.map(|mb| weight(mb.per_unpaired) * ib).unwrap_or(0.0);
    let mut i = n as i64 - 1;
    while i >= 0 {
        let iu = i as usize;
        let done = (n - 1 - iu) as f64 / n.max(1) as f64;
        if !progress(done * done * done) { return None; }
        // ZM(i+1, i+1) is a single base: no branch fits in it, and the row below never wrote that cell
        if iu + 1 < n { zm_below[iu + 1] = 0.0; }
        for j in iu + 1..n {
            let mut z = 0.0f64;
            if m.pairs(iu, j) {
                z += weight(m.hairpin(iu, j)) * ib_pow[j - iu + 1];
                let p_max = (i + max_loop + 1).min(j as i64 - min_loop - 2);
                let outer = hot.outer(m, iu, j);
                let mut p = i + 1;
                while p <= p_max {
                    let l1 = (p - i - 1) as usize;
                    let q_min = (p + min_loop + 1).max(j as i64 - 1 - (max_loop - (p - i - 1)));
                    let mut q = j as i64 - 1;
                    while q >= q_min {
                        let inner = zb[p as usize * n + q as usize];
                        if inner > 0.0 {
                            let l2 = (j as i64 - 1 - q) as usize;
                            z += hot.two_pair(m, iu, j, p as usize, q as usize, &outer) * inner * ib_pow[l1 + l2 + 2];
                        }
                        q -= 1;
                    }
                    p += 1;
                }
                if let Some(mb) = mb {
                    // ZM(i+1, k−1) from the row below, ZM1(k, j−1) from the column j−1: both consecutive in k
                    let mut s = 0.0;
                    if j >= iu + 3 {
                        s = dot4(&zm_below[iu + 1..j - 1], &zm1[(j - 1) * n + iu + 2..(j - 1) * n + j]);
                    }
                    if s > 0.0 {
                        z += s * weight(mb.closing + mb.per_branch + m.helix_end(&params.multi_mismatch, iu, j))
                            * ib_pow[2];
                    }
                }
            }
            zb[iu * n + j] = z;
            if let Some(mb) = mb {
                let branch = if z > 0.0 { z * weight(mb.per_branch + m.helix_end(&params.multi_mismatch, j, iu)) } else { 0.0 };
                row_branch[j] = branch;
                let one = (if j - 1 > iu { zm1[(j - 1) * n + iu] } else { 0.0 }) * w_pu + branch;
                zm1[j * n + iu] = one;
                // the helix (i, k) and ZM(k+1, j): along the column j, consecutive in k
                let w = zm_below[j] * w_pu + one
                    + dot4(&row_branch[iu + 1..j], &zm[j * n + iu + 2..j * n + j + 1]);
                zm[j * n + iu] = w;
                zm_row[j] = w;
            }
        }
        std::mem::swap(&mut zm_row, &mut zm_below);
        i -= 1;
    }
    // The exterior loop, forwards: z5[j] covers the bases 0…j−1.
    let mut z5 = vec![0.0f64; n + 1];
    z5[0] = 1.0;
    for j in 1..=n {
        let mut s = z5[j - 1] * ib;
        for k in 0..j.saturating_sub(1) {
            let v = zb[k * n + j - 1];
            if v > 0.0 { s += z5[k] * v * weight(m.helix_end(&params.exterior_mismatch, j - 1, k)); }
        }
        z5[j] = s;
    }
    // And backwards: z3[i] covers the bases i…n−1. The two must agree at the ends.
    let mut z3 = vec![0.0f64; n + 2];
    z3[n] = 1.0;
    if n + 1 < z3.len() { z3[n + 1] = 1.0; }
    let mut i = n as i64 - 1;
    while i >= 0 {
        let iu = i as usize;
        let mut s = z3[iu + 1] * ib;
        for l in iu + 1..n {
            let v = zb[iu * n + l];
            if v > 0.0 { s += v * weight(m.helix_end(&params.exterior_mismatch, l, iu)) * z3[l + 1]; }
        }
        z3[iu] = s;
        i -= 1;
    }
    if !progress(1.0) { return None; }
    Some(Ensemble { n, b, zb, zm, zm1, z5, z3 })
}

/// The probability of every base pair, by the outside pass of McCaskill: a pair's probability is what the ensemble
/// inside it is worth times what the ensemble outside it is worth, over the whole partition function.
///
/// Returned as an `n × n` table, `p[i * n + j]` for `i < j`.
///
/// The three sums over the enclosing pairs of a multibranch loop are kept as tables so that the pass stays O(n³)
/// rather than O(n⁴): `e1`, `e2` and `e3` below hold the contributions of every pair already settled, and a pair
/// joins them as soon as its own probability is final (the spans are walked from the longest down, so an enclosing
/// pair is always settled first).
pub fn pair_probabilities(m: &Model, e: &Ensemble, progress: &mut dyn FnMut(f64) -> bool) -> Option<Vec<f64>> {
    let n = e.n;
    let params = m.params;
    let max_loop = params.max_internal_loop;
    let mb = params.multibranch;
    let total = e.z5[n];
    let hot = Hot::new(m);
    let cells = (n * n).max(1);
    let mut p = vec![0.0f64; cells];
    if !(total > 0.0) { return Some(p); }
    let ib = 1.0 / e.b;
    let mut ib_pow = vec![1.0f64; n + 2];
    for k in 1..n + 2 { ib_pow[k] = ib_pow[k - 1] * ib; }
    let w_pu = mb.map(|mb| weight(mb.per_unpaired) * ib).unwrap_or(0.0);
    // e1[j][k] = Σ over l > j of coef(k, l) · (unpaired from j+1 to l−1)
    // e2[i][l] = Σ over k < i of coef(k, l) · (unpaired from k+1 to i−1)
    // e3[j][k] = Σ over l > j of coef(k, l) · zm(j+1, l−1)
    // Each is stored so that the index the sums walk — `k` for e1 and e3, `l` for e2 — runs along a row.
    let mut e1 = vec![0.0f64; cells];
    let mut e2 = vec![0.0f64; cells];
    let mut e3 = vec![0.0f64; cells];
    // Almost every pair of a real chain has a probability of nothing at all, so only the left and right ends that
    // actually carry a weight are walked.
    let mut left_ends: Vec<usize> = vec![];
    let mut right_ends: Vec<usize> = vec![];
    let mut has_left = vec![false; n.max(1)];
    let mut has_right = vec![false; n.max(1)];
    // ZM by rows as well: the sum over the right-hand branches walks the right end `l`.
    let mut zmr = vec![0.0f64; cells];
    for i in 0..n { for j in i + 1..n { zmr[i * n + j] = e.zm(i, j); } }
    let mut span = n as i64 - 1;
    while span >= 1 {
        let d = span as usize;
        let done = (n - d) as f64 / n.max(1) as f64;
        if !progress(done * done) { return None; }
        // settle every pair of this span
        for i in 0..n.saturating_sub(d) {
            let j = i + d;
            let zb = e.zb(i, j);
            if !(zb > 0.0) { continue; }
            // the exterior: everything before i, this pair, everything after j
            let mut sum = e.z5[i] * zb * weight(m.helix_end(&params.exterior_mismatch, j, i)) * e.z3[j + 1] / total;
            // one enclosing pair, as a hairpin's neighbour: a stack, a bulge or an internal loop
            let kfrom = (i as i64 - 1 - max_loop).max(0) as usize;
            for k in (kfrom..i).rev() {
                let l1 = i - k - 1;
                let room = (max_loop - l1 as i64).max(0) as usize;
                for l in j + 1..=(j + 1 + room).min(n - 1) {
                    let outer = e.zb(k, l);
                    let pk = p[k * n + l];
                    if !(pk > 0.0) || !(outer > 0.0) { continue; }
                    let l2 = l - j - 1;
                    // the mismatch of the enclosing pair depends on both of its ends, so it is taken per pair
                    let own = hot.outer(m, k, l);
                    sum += pk / outer * hot.two_pair(m, k, l, i, j, &own) * zb * ib_pow[l1 + l2 + 2];
                }
            }
            // one enclosing pair, as a branch of a multibranch loop: at least one more branch to the left, to the
            // right, or on both sides
            if let Some(mb) = mb {
                let branch = weight(mb.per_branch + m.helix_end(&params.multi_mismatch, j, i));
                if branch > 0.0 {
                    let mut s = 0.0;
                    // ≥1 branch to the left, nothing but unpaired bases to the right; and branches on both sides
                    for &k in left_ends.iter() {
                        if k + 1 >= i { continue; }
                        let left = e.zm(k + 1, i - 1);
                        if left > 0.0 { s += left * (e1[j * n + k] + e3[j * n + k]); }
                    }
                    // nothing but unpaired bases to the left, ≥1 branch to the right
                    for &l in right_ends.iter() {
                        if l < j + 2 { continue; }
                        let right = zmr[(j + 1) * n + l - 1];
                        if right > 0.0 { s += right * e2[i * n + l]; }
                    }
                    sum += s * branch * zb * ib_pow[2];
                }
            }
            p[i * n + j] = sum;
        }
        // and let them into the tables for the shorter spans
        if let Some(mb) = mb {
            for k in 0..n.saturating_sub(d) {
                let l = k + d;
                let zb = e.zb(k, l);
                let pk = p[k * n + l];
                if !(pk > 0.0) || !(zb > 0.0) { continue; }
                let c = pk / zb * weight(mb.closing + mb.per_branch + m.helix_end(&params.multi_mismatch, k, l));
                if !(c > 0.0) { continue; }
                if !has_left[k] { has_left[k] = true; left_ends.push(k); }
                if !has_right[l] { has_right[l] = true; right_ends.push(l); }
                // e1(j, k) for every j inside: the bases j+1…l−1 are unpaired
                let mut unpaired = 1.0;
                for j in (k + 1..l).rev() {
                    e1[j * n + k] += c * unpaired;
                    unpaired *= w_pu;
                }
                // e2(i, l) for every i inside: the bases k+1…i−1 are unpaired
                let mut unpaired = 1.0;
                for i in k + 1..l {
                    e2[i * n + l] += c * unpaired;
                    unpaired *= w_pu;
                }
                // e3(j, k): the branches to the right of j, inside (k, l)
                for j in k + 1..l {
                    let right = zmr[(j + 1) * n + l - 1];
                    if right > 0.0 { e3[j * n + k] += c * right; }
                }
            }
        }
        span -= 1;
    }
    if !progress(1.0) { return None; }
    Some(p)
}

/// The structure of maximum expected accuracy: the set of pairs that maximises
/// `γ · Σ 2·p(i,j) over the chosen pairs + Σ q(i) over the bases left unpaired`, where `q(i) = 1 − Σ_j p(i,j)` is
/// the probability that the base is unpaired. With `γ = 1` both halves count the same; a larger `γ` buys pairs at
/// the price of false ones.
///
/// The maximum is exact: a Nussinov-style programme over the intervals, `o(i,j)`, whose value is the best of
/// leaving `i` unpaired, pairing it with some `k`, or splitting the interval.
pub fn mea(p: &[f64], n: usize, gamma: f64) -> Vec<BasePair> {
    if n == 0 { return vec![]; }
    let mut unpaired = vec![1.0f64; n];
    for i in 0..n {
        let mut taken = 0.0;
        for j in 0..n { if i < j { taken += p[i * n + j]; } else if j < i { taken += p[j * n + i]; } }
        unpaired[i] = (1.0 - taken).max(0.0);
    }
    let cells = n * n;
    let mut o = vec![0.0f64; cells];
    // one base on its own is worth the chance that it is unpaired
    for i in 0..n { o[i * n + i] = unpaired[i]; }
    // k = 0 means "i is unpaired", k = usize::MAX − used for a split at `split`
    let mut choice = vec![usize::MAX; cells];
    let mut split = vec![usize::MAX; cells];
    for d in 1..n {
        for i in 0..n - d {
            let j = i + d;
            // i unpaired
            let mut best = unpaired[i] + if i + 1 <= j { o[(i + 1) * n + j] } else { 0.0 };
            let mut pick = usize::MAX;
            let mut at = usize::MAX;
            // i paired with k
            for k in i + 1..=j {
                let pr = p[i * n + k];
                if !(pr > 0.0) { continue; }
                let inside = if i + 1 < k { o[(i + 1) * n + k - 1] } else { 0.0 };
                let after = if k + 1 <= j { o[(k + 1) * n + j] } else { 0.0 };
                let value = 2.0 * gamma * pr + inside + after;
                if value > best { best = value; pick = k; at = usize::MAX; }
            }
            o[i * n + j] = best;
            choice[i * n + j] = pick;
            split[i * n + j] = at;
        }
    }
    // the traceback
    let mut pairs = vec![];
    let mut stack = vec![(0usize, n - 1)];
    while let Some((i, j)) = stack.pop() {
        if i >= j { continue; }
        match choice[i * n + j] {
            usize::MAX => stack.push((i + 1, j)),
            k => {
                pairs.push(BasePair { first: i as i64, second: k as i64 });
                if i + 1 < k { stack.push((i + 1, k - 1)); }
                if k + 1 <= j { stack.push((k + 1, j)); }
            }
        }
    }
    pairs.sort_by_key(|b| (b.first, b.second));
    pairs
}

/// The centroid of the ensemble: every pair that is more likely than not. No programme is needed, and none would
/// help — two pairs that cross cannot both be in one structure, so their probabilities cannot both exceed a half
/// (see `Centroid.lean`), and the result is a proper nested structure by itself.
pub fn centroid(p: &[f64], n: usize) -> Vec<BasePair> {
    let mut pairs = vec![];
    for i in 0..n {
        for j in i + 1..n {
            if p[i * n + j] > 0.5 { pairs.push(BasePair { first: i as i64, second: j as i64 }); }
        }
    }
    pairs
}

// MARK: The whole ensemble as one call

/// The probability of one base pair, as the reply carries it: the whole `n × n` table would be far too much, so
/// only the pairs above `min_probability` are listed.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PairProbability { pub first: i64, pub second: i64, pub p: f64 }

/// A structure taken from the ensemble. Its energy is missing when the loop model cannot score it at all — the
/// centroid may hold an internal loop longer than the set allows, which no energy of this model covers.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Picked {
    #[serde(rename = "dG37", default, skip_serializing_if = "Option::is_none")] pub dg37: Option<f64>,
    pub pairs: Vec<BasePair>,
    pub dot_bracket: String,
    /// the value of the expected-accuracy sum for this structure, in bases
    pub expected_accuracy: f64,
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Ensembled {
    pub length: i64,
    pub parameter_set: String,
    pub caveats: Vec<String>,
    pub gamma: f64,
    pub mfe: crate::rnafold::Structure,
    /// −RT·ln Z, the free energy of the whole ensemble; never above the minimum free energy
    #[serde(rename = "dG37ensemble")] pub ensemble_energy: f64,
    pub mea: Picked,
    pub centroid: Picked,
    pub pairs: Vec<PairProbability>,
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum EnsembleOutcome {
    #[serde(rename = "ensembled")] Ensembled { #[serde(rename = "_0")] e: Box<Ensembled> },
    #[serde(rename = "tooLong")] TooLong { length: i64, limit: i64 },
    #[serde(rename = "cancelled")] Cancelled {},
    #[serde(rename = "alphabetMismatch")] AlphabetMismatch {},
    #[serde(rename = "invalidParameters")] InvalidParameters { #[serde(default, skip_serializing_if = "Option::is_none")] reason: Option<String> },
}

/// Missing fields are taken from `Default`: a length limit of 500 (the ensemble costs about as much again as the
/// minimum free energy, and its outside pass grows with the cube of the length), `gamma` = 1 and pairs listed from
/// a probability of 0.001 up.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct EnsembleOptions { pub max_length: i64, pub gamma: f64, pub min_probability: f64 }

impl Default for EnsembleOptions {
    fn default() -> Self { EnsembleOptions { max_length: 500, gamma: 1.0, min_probability: 0.001 } }
}

fn rounded(e: f64) -> f64 { let r = (e * 1000.0).round() / 1000.0; if r == 0.0 { 0.0 } else { r } }

/// The expected accuracy of a structure: `γ · Σ 2·p(i,j)` over its pairs plus the probability of being unpaired
/// over the bases it leaves free — the sum that `mea` maximises.
pub fn expected_accuracy(p: &[f64], n: usize, gamma: f64, pairs: &[BasePair]) -> f64 {
    let mut paired = vec![false; n];
    let mut s = 0.0;
    for b in pairs {
        let (i, j) = (b.first as usize, b.second as usize);
        if i < n && j < n { s += 2.0 * gamma * p[i * n + j]; paired[i] = true; paired[j] = true; }
    }
    for i in 0..n {
        if paired[i] { continue; }
        let mut taken = 0.0;
        for j in i + 1..n { taken += p[i * n + j]; }
        for j in 0..i { taken += p[j * n + i]; }
        s += (1.0 - taken).max(0.0);
    }
    s
}

/// The whole ensemble in one call: the minimum free energy structure, the free energy of the ensemble, the
/// structure of maximum expected accuracy, the centroid, and the probability of every pair worth listing.
pub fn fold_ensemble(bases: &[u8], params: &crate::rnafold::Parameters, options: &EnsembleOptions,
    progress: &mut dyn FnMut(f64) -> bool) -> EnsembleOutcome {
    use crate::rnafold::{self as rf, Alphabet};
    if !params.is_valid() {
        let reason = params.rejected.clone()
            .unwrap_or_else(|| "the set’s tables have wrong sizes: the calculation did not start".into());
        return EnsembleOutcome::InvalidParameters { reason: Some(reason) };
    }
    if params.alphabet == Alphabet::Dna && bases.iter().any(|&b| b == b'U' || b == b'u') {
        return EnsembleOutcome::AlphabetMismatch {};
    }
    let n = bases.len();
    if n as i64 > options.max_length { return EnsembleOutcome::TooLong { length: n as i64, limit: options.max_length }; }
    let gamma = if options.gamma.is_finite() && options.gamma > 0.0 { options.gamma } else { 1.0 };
    let model = crate::rnafold::Model::new(&crate::fold::encode(bases), params);
    let Some(raw) = rf::run(&model, None, 1, &mut |f| progress(f * 0.25)) else { return EnsembleOutcome::Cancelled {} };
    let Some(ens) = inside(&model, raw.energy, &mut |f| progress(0.25 + f * 0.35)) else { return EnsembleOutcome::Cancelled {} };
    let Some(p) = pair_probabilities(&model, &ens, &mut |f| progress(0.60 + f * 0.40)) else { return EnsembleOutcome::Cancelled {} };
    let picked = |pairs: Vec<BasePair>| -> Picked {
        let mut sorted = pairs;
        sorted.sort_by_key(|b| b.first);
        Picked {
            dg37: rf::evaluate(&sorted, &model).map(rounded),
            dot_bracket: rf::dot_bracket(n as i64, &sorted),
            expected_accuracy: expected_accuracy(&p, n, gamma, &sorted),
            pairs: sorted,
        }
    };
    let mut mfe_pairs = raw.pairs.clone();
    mfe_pairs.sort_by_key(|b| b.first);
    let mfe = rf::Structure {
        dg37: rounded(raw.energy),
        dot_bracket: rf::dot_bracket(n as i64, &mfe_pairs),
        pairs: mfe_pairs,
    };
    let floor = options.min_probability.max(0.0);
    let mut listed = vec![];
    for i in 0..n {
        for j in i + 1..n {
            let v = p[i * n + j];
            if v >= floor && v > 0.0 { listed.push(PairProbability { first: i as i64, second: j as i64, p: (v * 1e6).round() / 1e6 }); }
        }
    }
    EnsembleOutcome::Ensembled { e: Box::new(Ensembled {
        length: n as i64,
        parameter_set: params.name.clone(),
        caveats: params.caveats.clone(),
        gamma,
        mfe,
        ensemble_energy: rounded(ens.ensemble_energy()),
        mea: picked(mea(&p, n, gamma)),
        centroid: picked(centroid(&p, n)),
        pairs: listed,
    }) }
}
