//! The "thorough" mode of multiple alignment (review, §4.14): probabilistic consistency following the ProbCons scheme
//! (Do, Mahabhashyam, Brudno, Batzoglou 2005, Genome Res. 15:330).
//!
//! 1. For each pair of sequences, a pair hidden Markov model (three states: a pair of bases, a gap in one, a gap in the
//!    other; Durbin et al. 1998, ch. 4) yields, by a forward and a backward pass, the posterior probability that base a of
//!    one and base b of the other stand in the same column. Probabilities no lower than `FLOOR` are stored.
//! 2. The consistency transformation (two passes): P'(x, y) = (1/N) · Σ_z P(x, z) · P(z, y), where P(x, x) is the identity
//!    matrix. A pair of bases supported by the alignments with third sequences is reinforced; a chance one fades.
//! 3. The profiles are merged along the same tree as in the fast mode, for maximum expected accuracy: the score of a pair
//!    of columns is the sum of P' over all pairs of rows, and gaps are free.
//! 4. Refinement: each branch of the tree splits the set into two groups, and the groups are aligned anew under the same
//!    score; the result is no worse than the previous one by construction, and is taken if the sum has grown.
//!
//! Memory and time grow as N² · L² (N rows of length L), so the mode is limited by `MAX_ROWS`, `MAX_LENGTH` and
//! `MAX_CELLS`.

/// The largest number of sequences for the "thorough" mode. It used to be 40: Rfam seed sets of 41–100 rows were computed
/// in the fast mode and gave an SP of 0.788 against 0.880 for MUSCLE 5 (acceptance set, §4.14: 41 sets out of 980); in the
/// "thorough" mode it is 0.882, and the mean SP over all 980 sets rose from 0.884 to 0.888 (the target was 0.887). The
/// time for these sets is 0.25 s per set.
pub const MAX_ROWS: usize = 100;
/// The largest number of cells of the pairwise matrices for the "thorough" mode (see `cells`): 40 rows of 2000 nt, the
/// previous limit of the mode (about a minute and a gigabyte of memory). Without it, 100 rows of 2000 nt would give six
/// times as many.
pub const MAX_CELLS: f64 = 3.2e9;
/// The largest sequence length for the "thorough" mode, in nt.
pub const MAX_LENGTH: usize = 2000;
/// Probabilities below this one are discarded (as in ProbCons).
const FLOOR: f32 = 0.01;
/// The grid of probabilities of opening a gap (δ) and of extending it (ε). The values for a set are chosen by the maximum
/// likelihood of the data themselves (the forward pass of the pair model on a subset of the pairs, `GRID_PAIRS`), and not
/// by fitting to a reference.
const GAP_OPEN: [f64; 4] = [0.01, 0.02, 0.04, 0.08];
const GAP_EXTEND: [f64; 3] = [0.4, 0.6, 0.8];
/// How many pairs (evenly spaced over the list) are taken to choose δ and ε. It was 24; measured on 300 Rfam seed
/// families (2026-12-19), eight pairs give the same mean SP, 0.922, and leave MAFFT 7.526 `--auto` ahead on 60
/// families instead of 63, while the median time of a thorough alignment falls from 35 ms to 24 ms. The choice of δ
/// and ε is a property of the set, not of how many of its pairs are looked at.
const GRID_PAIRS: usize = 8;
/// How many aligned cells the sample for the choice of δ and ε may hold. A pair of 500-base sequences is a quarter of
/// this on its own, so a set of long sequences is judged on three or four pairs and a set of short ones on all eight.
/// Measured on 300 Rfam seed families (2026-12-19): the mean SP stays 0.922, and the families where a thorough
/// alignment was slower than MAFFT 7.526 `--auto` on one thread drop from three to two.
const GRID_CELLS: f64 = 1.0e6;
/// The pair-HMM passes are run inside a band around the main diagonal of the matrix: for row `i` only the columns
/// within `band_half(n, m)` of `i·m/n` are computed. Homologous sequences put almost all of the probability of the
/// alignment close to that diagonal, so the band costs nothing on them and saves the rest of the matrix. It is not
/// trusted blindly: the forward pass measures how much probability sits on the band's own edge (`leak`), and if that
/// fraction exceeds `BAND_LEAK` anywhere the pair is computed again over the whole matrix. The mass the band can
/// discard is therefore below 10⁻⁵ of the total, four orders below `FLOOR`, the probability at which a pair is kept
/// at all.
const BAND_MIN: usize = 48;
const BAND_SHARE: f64 = 0.2;
const BAND_LEAK: f64 = 1.0e-5;
/// How many widths are tried before the pair is computed over the whole matrix.
const BAND_TRIES: usize = 4;
/// Above this share on the edge the band is not widened but dropped.
const BAND_GIVE_UP: f64 = 1.0e-2;
/// Below this many cells a pair is computed whole: the band saves less than the second pass would cost.
const BAND_FROM_CELLS: f64 = 2.0e4;

/// Half-width of the band, in columns, or `None` when the pair is to be computed whole.
fn band_half(n: usize, m: usize) -> Option<usize> {
    if (n as f64) * (m as f64) < BAND_FROM_CELLS { return None; }
    // The band must be at least as wide as the step the diagonal takes from one row to the next, or rows of very
    // unequal length would not connect at all.
    let slope = (m as f64 / n as f64).ceil() as usize;
    let half = BAND_MIN.max((BAND_SHARE * n.min(m) as f64).round() as usize).max(slope);
    if half * 2 >= m { None } else { Some(half) }
}

/// The inclusive column bounds of every row of the band, rows 0..=n. `None` for the half-width means the whole matrix.
fn band_bounds(n: usize, m: usize, half: Option<usize>) -> (Vec<u32>, Vec<u32>) {
    match half {
        None => (vec![0; n + 1], vec![m as u32; n + 1]),
        Some(h) => {
            let mut lo = vec![0u32; n + 1];
            let mut hi = vec![0u32; n + 1];
            for i in 0..=n {
                // The centre follows the diagonal from (0, 0) to (n, m), so row 0 always holds column 0 and row n
                // column m, and both bounds grow with i — the band is connected.
                let centre = i as f64 * m as f64 / n as f64;
                lo[i] = (centre - h as f64).max(0.0) as u32;
                hi[i] = ((centre + h as f64).ceil() as usize).min(m) as u32;
            }
            (lo, hi)
        }
    }
}

/// The bounds on the fraction of matches in the "pair of bases" state: it is taken from the pairwise identity of the fast
/// alignment.
const SAME_LOW: f64 = 0.4;
const SAME_HIGH: f64 = 0.95;

use crate::msa_structure::Profile as StructureProfile;

/// A sparse matrix of probabilities: for each base of the first sequence, (base of the second, probability).
pub type Sparse = Vec<Vec<(u32, f32)>>;

fn code(b: u8) -> u8 {
    match b { b'A' | b'a' => 0, b'C' | b'c' => 1, b'G' | b'g' => 2, b'T' | b't' | b'U' | b'u' => 3, _ => 4 }
}

/// The "auto" mode chooses "thorough" only for sets no larger than this number of cells of the pairwise matrices
/// (Σ Lᵢ·Lⱼ over the pairs): 40 rows of 1800 nt (2.5·10⁹ cells) took 60 s on four cores and occupied 950 MB, while
/// 5·10⁸ is on the order of 10 s on those same four cores.
pub const AUTO_MAX_CELLS: f64 = 5e8;

/// Whether the set is within the limits of the "thorough" mode.
pub fn fits(oriented: &[Vec<u8>]) -> bool { oriented.len() <= MAX_ROWS && oriented.iter().all(|s| s.len() <= MAX_LENGTH) && cells(oriented) <= MAX_CELLS }

/// The number of cells of all the pairwise matrices: a measure of the work of the "thorough" mode.
pub fn cells(oriented: &[Vec<u8>]) -> f64 {
    let mut total = 0f64;
    for i in 0..oriented.len() { for j in (i + 1)..oriented.len() { total += oriented[i].len() as f64 * oriented[j].len() as f64; } }
    total
}

/// The parameters of the pair model: the probabilities of opening and of extending a gap.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gaps { pub open: f64, pub extend: f64 }

/// The likelihood ratio of a pair of bases against a random pair (a background of 1/4 per base): a match is 4s, a
/// mismatch 4(1 − s)/3, and an unknown symbol 1. `same` is the fraction of matches in the pair state.
fn emissions(x: &[u8], y: &[u8], same: f64) -> (Vec<u8>, Vec<u8>, f64, f64) {
    let s = same.clamp(SAME_LOW, SAME_HIGH);
    (x.iter().map(|&b| code(b)).collect(), y.iter().map(|&b| code(b)).collect(), 4.0 * s, 4.0 * (1.0 - s) / 3.0)
}

/// The emission weights of one row of the matrix, indexed by the code of the other sequence's base: `hit` where the
/// bases agree, `miss` where they differ, 1 for an unknown symbol on either side.
#[inline]
/// The structural factor on the emission of the "pair of bases" state, one row of the matrix: the Bhattacharyya
/// coefficient of the two three-state profiles (`msa_structure`), divided by its mean over the whole matrix so that
/// the structure does not by itself make gaps cheaper or dearer. Without profiles the factor is one everywhere.
fn structure_row(st: Option<(&StructureProfile, &StructureProfile)>, i: usize, mean: f64, row: &mut [f64]) {
    match st {
        None => row.fill(1.0),
        Some((px, py)) => {
            let (l, r, u) = (px.left[i - 1], px.right[i - 1], px.unpaired[i - 1]);
            let (w, rest) = (px.weight / mean, 1.0 - px.weight);
            for (j, v) in row.iter_mut().enumerate() {
                *v = rest + w * (l * py.left[j] + r * py.right[j] + u * py.unpaired[j]);
            }
        }
    }
}

fn emission_row(a: u8, hit: f64, miss: f64) -> [f64; 5] {
    if a == 4 { return [1.0; 5]; }
    let mut t = [miss, miss, miss, miss, 1.0];
    t[a as usize] = hit;
    t
}

/// The emission weights laid out along the second sequence, one array for each of the five codes the first sequence's
/// base can take. A row of the matrix then reads them straight through instead of looking each cell up in a table,
/// which is what lets the row's multiply-adds go several at a time. The values are the same, in the same order, so the
/// answer does not change.
fn emission_rows(yc: &[u8], hit: f64, miss: f64) -> Vec<Vec<f64>> {
    (0..5u8).map(|a| { let r = emission_row(a, hit, miss); yc.iter().map(|&b| r[b as usize]).collect() }).collect()
}

/// The log-likelihood of a pair (relative to a random one) — the forward pass only, without storing the matrix.
pub fn log_likelihood(x: &[u8], y: &[u8], same: f64, g: Gaps, st: Option<(&StructureProfile, &StructureProfile)>) -> f64 {
    let (n, m) = (x.len(), y.len());
    let w = m + 1;
    let (d, e) = (g.open, g.extend);
    let (stay, back) = (1.0 - 2.0 * d, 1.0 - e);
    let (xc, yc, hit, miss) = emissions(x, y, same);
    let (mut pm, mut px, mut py) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    let (mut cm, mut cx, mut cy) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    pm[0] = 1.0;
    for j in 1..=m { py[j] = d * pm[j - 1] + e * py[j - 1]; }
    let ems = emission_rows(&yc, hit, miss);
    let mean = st.map_or(1.0, |(a, b)| a.mean_against(b));
    let mut sr = vec![1f64; m];
    let mut log = 0f64;
    for i in 1..=n {
        cm[0] = 0.0; cy[0] = 0.0;
        cx[0] = d * pm[0] + e * px[0];
        // The emissions are read straight through instead of a table lookup per cell, and the row's scaling factor is
        // taken while the row is written rather than in a second pass over it.
        let em = &ems[xc[i - 1] as usize];
        if st.is_some() { structure_row(st, i, mean, &mut sr); }
        let mut c = cm[0] + cx[0] + cy[0];
        for j in 1..=m {
            cm[j] = em[j - 1] * sr[j - 1] * (stay * pm[j - 1] + back * (px[j - 1] + py[j - 1]));
            cx[j] = d * pm[j] + e * px[j];
            cy[j] = d * cm[j - 1] + e * cy[j - 1];
            let sum = cm[j] + cx[j] + cy[j];
            if sum > c { c = sum; }
        }
        if !(c > 0.0) { c = 0.0; }
        if c <= 0.0 || !c.is_finite() { return f64::NEG_INFINITY; }
        log += c.ln();
        for j in 0..=m { cm[j] /= c; cx[j] /= c; cy[j] /= c; }
        std::mem::swap(&mut pm, &mut cm); std::mem::swap(&mut px, &mut cx); std::mem::swap(&mut py, &mut cy);
    }
    let total = pm[m] + px[m] + py[m];
    if total > 0.0 { log + total.ln() } else { f64::NEG_INFINITY }
}

/// The posterior probabilities of the base pairs x[a]–y[b] in the pair model; `same` is the fraction of matches in the
/// pair state. The pair is first computed inside a band around the main diagonal; if any row of the forward pass puts
/// more than `BAND_LEAK` of its probability on the band's own edge, the band may have cut off part of the alignment
/// and the pair is computed again over the whole matrix.
pub fn posterior(x: &[u8], y: &[u8], same: f64, g: Gaps, st: Option<(&StructureProfile, &StructureProfile)>) -> Sparse {
    let mut half = band_half(x.len(), y.len());
    // A band that leaks is widened rather than abandoned: each try costs about twice the one before it, so the tries
    // that fail together cost about as much as the one that succeeds, while going straight to the whole matrix would
    // cost the full pass on top of the band.
    for _ in 0..BAND_TRIES {
        let (out, leak) = posterior_in_band(x, y, same, g, half, st);
        if half.is_none() || leak <= BAND_LEAK { return out; }
        // Widening is worth a try only when the edge carried a little: when it carried much, the alignment really does
        // run far off the diagonal (a long insertion, a rearranged domain) and no reachable width would hold it.
        half = match half {
            Some(h) if leak < BAND_GIVE_UP && 4 * h < y.len() => Some(2 * h),
            _ => None,
        };
    }
    posterior_in_band(x, y, same, g, None, st).0
}

/// The same without the band, over the whole matrix: the answer the band is checked against.
pub fn posterior_whole(x: &[u8], y: &[u8], same: f64, g: Gaps, st: Option<(&StructureProfile, &StructureProfile)>) -> Sparse {
    posterior_in_band(x, y, same, g, None, st).0
}

/// How much of a row's probability the band's edge carried, over the band the pair would really be given; `None` when
/// the pair is computed whole in any case. For the checks.
pub fn band_leak(x: &[u8], y: &[u8], same: f64, g: Gaps, st: Option<(&StructureProfile, &StructureProfile)>) -> Option<f64> {
    band_half(x.len(), y.len()).map(|h| posterior_in_band(x, y, same, g, Some(h), st).1)
}

/// One pass of the pair model inside the given band, with the largest share of a row's probability that the band's edge
/// carried. `half` of `None` is the whole matrix, and then the share is zero by construction.
fn posterior_in_band(x: &[u8], y: &[u8], same: f64, g: Gaps, half: Option<usize>, st: Option<(&StructureProfile, &StructureProfile)>) -> (Sparse, f64) {
    let (n, m) = (x.len(), y.len());
    let w = m + 1;
    let (d, e) = (g.open, g.extend);
    let stay = 1.0 - 2.0 * d;
    let back = 1.0 - e;
    let (xc, yc, hit, miss) = emissions(x, y, same);
    let mean_for_emit = st.map_or(1.0, |(a, b)| a.mean_against(b));
    let emit = |i: usize, j: usize| -> f64 {
        let (a, b) = (xc[i - 1], yc[j - 1]);
        let seq = if a == 4 || b == 4 { 1.0 } else if a == b { hit } else { miss };
        match st {
            None => seq,
            Some((px, py)) => seq * (1.0 - px.weight + px.weight / mean_for_emit
                * (px.left[i - 1] * py.left[j - 1] + px.right[i - 1] * py.right[j - 1]
                   + px.unpaired[i - 1] * py.unpaired[j - 1])),
        }
    };
    let (lo, hi) = band_bounds(n, m, half);
    let banded = half.is_some();
    // The forward pass; each row is divided by its own factor so that the numbers do not fall to zero.
    let mut fm = vec![0f32; (n + 1) * w];
    let (mut pm, mut px, mut py) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    let (mut cm, mut cx, mut cy) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    let mut scale = vec![1f64; n + 1];
    let mut leak = 0f64;
    pm[0] = 1.0;
    for j in 1..=hi[0] as usize { py[j] = d * pm[j - 1] + e * py[j - 1]; }
    fm[0] = 1.0;
    let ems = emission_rows(&yc, hit, miss);
    let mean = st.map_or(1.0, |(a, b)| a.mean_against(b));
    let mut sr = vec![1f64; m];
    for i in 1..=n {
        let (a, b) = (lo[i] as usize, hi[i] as usize);
        // The cells this row does not write still hold row i − 2, so the part of that row which falls outside the
        // present band is cleared; both bounds grow with i, so this is only the few columns the band has left behind.
        if i >= 2 {
            let (a2, b2) = (lo[i - 2] as usize, hi[i - 2] as usize);
            for j in a2..a.min(b2 + 1) { cm[j] = 0.0; cx[j] = 0.0; cy[j] = 0.0; }
            for j in (b + 1).max(a2)..=b2 { cm[j] = 0.0; cx[j] = 0.0; cy[j] = 0.0; }
        }
        if a == 0 { cm[0] = 0.0; cy[0] = 0.0; cx[0] = d * pm[0] + e * px[0]; }
        let em = &ems[xc[i - 1] as usize];
        if st.is_some() { structure_row(st, i, mean, &mut sr); }
        let mut c = if a == 0 { cm[0] + cx[0] + cy[0] } else { 0.0 };
        let mut sum_row = c;
        let first = a.max(1);
        for j in first..=b {
            cm[j] = em[j - 1] * sr[j - 1] * (stay * pm[j - 1] + back * (px[j - 1] + py[j - 1]));
            cx[j] = d * pm[j] + e * px[j];
            cy[j] = if j > first { d * cm[j - 1] + e * cy[j - 1] } else { 0.0 };
            let sum = cm[j] + cx[j] + cy[j];
            sum_row += sum;
            if sum > c { c = sum; }
        }
        if banded && sum_row > 0.0 {
            // How much of this row sits on the band's own edge. While that share stays tiny the band holds the whole
            // alignment; the caller repeats the pair over the whole matrix as soon as it does not.
            let edge = |j: usize| cm[j] + cx[j] + cy[j];
            let mut on_edge = 0.0;
            if a > 0 { on_edge += edge(a); }
            if b < m { on_edge += edge(b); }
            leak = leak.max(on_edge / sum_row);
        }
        if !(c > 0.0) { c = 0.0; }
        if c <= 0.0 || !c.is_finite() { c = 1.0; }
        scale[i] = c;
        for j in a..=b { cm[j] /= c; cx[j] /= c; cy[j] /= c; fm[i * w + j] = cm[j] as f32; }
        std::mem::swap(&mut pm, &mut cm); std::mem::swap(&mut px, &mut cx); std::mem::swap(&mut py, &mut cy);
    }
    let total = pm[m] + px[m] + py[m];
    let mut out: Sparse = vec![vec![]; n];
    if !(total > 0.0) || !total.is_finite() { return (out, f64::INFINITY); }
    // The backward pass with the same factors: row i is expressed in units of Π_{k>i} c_k.
    let (mut nm, mut nx, mut ny) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    nm[m] = 1.0; nx[m] = 1.0; ny[m] = 1.0;
    for j in (lo[n] as usize..m).rev() { ny[j] = e * ny[j + 1]; nm[j] = d * ny[j + 1]; nx[j] = 0.0; }
    for j in (lo[n] as usize).max(1)..=m {
        let p = fm[n * w + j] as f64 * nm[j] / total;
        if p >= FLOOR as f64 && n >= 1 { out[n - 1].push(((j - 1) as u32, p as f32)); }
    }
    let (mut bm, mut bx, mut by) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    for i in (1..n).rev() {
        // Row i is computed in units of Π_{k>i+1} (like row i + 1) and then divided by c_{i+1}; `right` is the undivided
        // value of the gap to the right in the same row.
        let c = scale[i + 1];
        let (a, b) = (lo[i] as usize, hi[i] as usize);
        if i + 2 <= n {
            let (a2, b2) = (lo[i + 2] as usize, hi[i + 2] as usize);
            for j in a2..a.min(b2 + 1) { bm[j] = 0.0; bx[j] = 0.0; by[j] = 0.0; }
            for j in (b + 1).max(a2)..=b2 { bm[j] = 0.0; bx[j] = 0.0; by[j] = 0.0; }
        }
        let mut right = 0f64;
        for j in (a..=b).rev() {
            let diag = if j < m { emit(i + 1, j + 1) * nm[j + 1] } else { 0.0 };
            let raw_y = back * diag + e * right;
            bm[j] = (stay * diag + d * nx[j] + d * right) / c;
            bx[j] = (back * diag + e * nx[j]) / c;
            by[j] = raw_y / c;
            right = raw_y;
        }
        for j in a.max(1)..=b {
            let p = fm[i * w + j] as f64 * bm[j] / total;
            if p >= FLOOR as f64 { out[i - 1].push(((j - 1) as u32, p as f32)); }
        }
        std::mem::swap(&mut nm, &mut bm); std::mem::swap(&mut nx, &mut bx); std::mem::swap(&mut ny, &mut by);
    }
    (out, leak)
}

/// Transposition: the rows are indexed by the bases of the second sequence.
pub fn transpose(p: &Sparse, m: usize) -> Sparse {
    let mut t: Sparse = vec![vec![]; m];
    for (a, row) in p.iter().enumerate() { for &(b, v) in row { t[b as usize].push((a as u32, v)); } }
    t
}

/// The table of probabilities for all ordered pairs (i, j), i ≠ j, together with the chosen gap parameters.
pub struct Library { pub n: usize, pub cells: Vec<Sparse>, pub lengths: Vec<usize>, pub gaps: Gaps }
impl Library {
    pub fn get(&self, i: usize, j: usize) -> &Sparse { &self.cells[i * self.n + j] }
}

/// The pairwise probabilities (computed in parallel) and two passes of the consistency transformation. `same[i][j]` is the
/// fraction of matches for a pair. `report(done, total)` is called on the calling thread; false stops the computation, and
/// the answer is then None.
pub fn library(seqs: &[Vec<u8>], same: &[Vec<f64>], st: Option<&[StructureProfile]>, mut report: impl FnMut(usize, usize) -> bool) -> Option<Library> {
    let n = seqs.len();
    let lengths: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    let list: Vec<(usize, usize)> = (0..n).flat_map(|i| ((i + 1)..n).map(move |j| (i, j))).collect();
    let pair_of = |i: usize, j: usize| st.map(|p| (&p[i], &p[j]));
    let gaps = choose_gaps(seqs, same, st, &list);
    let steps = list.len() * 3;
    let lambda = st.and_then(|p| p.first()).map_or(0.0, |p| p.four_way);
    let pairs = crate::par::map_progress(&list, |&(i, j)| {
        let p = posterior(&seqs[i], &seqs[j], same[i][j], gaps, pair_of(i, j));
        match st {
            Some(profiles) if lambda > 0.0 => four_way(&p, &profiles[i].pairs, &profiles[j].pairs, lambda),
            _ => p,
        }
    }, |done| report(done, steps))?;
    let mut cells: Vec<Sparse> = vec![vec![]; n * n];
    for (&(i, j), p) in list.iter().zip(pairs) {
        cells[j * n + i] = transpose(&p, lengths[j]);
        cells[i * n + j] = p;
    }
    let mut lib = Library { n, cells, lengths, gaps };
    for pass in 0..2 {
        let current = &lib;
        let next = crate::par::map_progress(&list, |&(i, j)| relaxed(current, i, j), |done| report(list.len() * (pass + 1) + done, steps))?;
        let mut cells: Vec<Sparse> = vec![vec![]; n * n];
        for (&(i, j), p) in list.iter().zip(next) {
            cells[j * n + i] = transpose(&p, lib.lengths[j]);
            cells[i * n + j] = p;
        }
        lib = Library { n, cells, lengths: lib.lengths, gaps };
    }
    Some(lib)
}

/// The δ and ε with the highest total likelihood over a subset of the pairs.
pub fn choose_gaps(seqs: &[Vec<u8>], same: &[Vec<f64>], st: Option<&[StructureProfile]>, list: &[(usize, usize)]) -> Gaps {
    let step = (list.len() as f64 / GRID_PAIRS as f64).max(1.0);
    let spread: Vec<(usize, usize)> = (0..list.len().min(GRID_PAIRS)).map(|k| list[((k as f64 * step) as usize).min(list.len() - 1)]).collect();
    // What the choice rests on is how many aligned cells were looked at, not how many pairs: on long sequences two or
    // three pairs already carry more data than eight short ones. So pairs are taken, evenly spread over the list, until
    // the sample holds `GRID_CELLS` of them, and at least two in any case.
    let mut taken = 0f64;
    let mut sample: Vec<(usize, usize)> = vec![];
    for &(i, j) in &spread {
        if sample.len() >= 2 && taken >= GRID_CELLS { break; }
        taken += seqs[i].len() as f64 * seqs[j].len() as f64;
        sample.push((i, j));
    }
    let pick = |grid: &[Gaps]| -> usize {
        let jobs: Vec<(usize, (usize, usize))> = (0..grid.len()).flat_map(|g| sample.iter().map(move |&p| (g, p))).collect();
        let values = crate::par::map(&jobs, |&(g, (i, j))| log_likelihood(&seqs[i], &seqs[j], same[i][j], grid[g], st.map(|p| (&p[i], &p[j]))));
        let mut total = vec![0f64; grid.len()];
        for (&(g, _), v) in jobs.iter().zip(values) { total[g] += v; }
        (0..grid.len()).max_by(|&a, &b| total[a].partial_cmp(&total[b]).unwrap_or(std::cmp::Ordering::Equal)).unwrap_or(0)
    };
    // Two stages rather than the whole 4 x 3 grid: the opening probability at the middle extension, then the extension
    // at that opening — seven forward passes a pair instead of twelve. Measured on 300 Rfam seed families
    // (2026-12-19), the mean SP stays 0.922 while the median time of a thorough alignment falls from 24 ms to 19 ms.
    let mid = GAP_EXTEND[GAP_EXTEND.len() / 2];
    let first: Vec<Gaps> = GAP_OPEN.iter().map(|&open| Gaps { open, extend: mid }).collect();
    let open = first[pick(&first)].open;
    let second: Vec<Gaps> = GAP_EXTEND.iter().map(|&extend| Gaps { open, extend }).collect();
    second[pick(&second)]
}

/// One consistency step for the pair (x, y).
/// The four-way consistency of Katoh & Toh (Bioinformatics 2008, 24:i205 — MAFFT's X-INS-i): a base of x aligned to
/// a base of y supports the alignment of their *pairing partners* too. For every base pair (a, a′) of x and every
/// base pair (b, b′) of y, the posterior of (a, b) gains `λ · Px(a, a′) · Py(b, b′) · M(a′, b′)`, and the posterior of
/// (a′, b′) gains the same from (a, b). This is what a per-base structural profile cannot say: the profile knows that
/// a base pairs downstream, the four-way sum knows *with which base*, so a stem of x can only support a stem of y of
/// the same shape. The base-pair probabilities come from our own partition function, the posteriors from the pair
/// model; nothing else is added to the model.
fn four_way(m: &Sparse, px: &[(u32, u32, f32)], py: &[(u32, u32, f32)], lambda: f64) -> Sparse {
    let mut out = m.clone();
    if lambda <= 0.0 || px.is_empty() || py.is_empty() { return out; }
    let at = |row: &Vec<(u32, f32)>, b: u32| -> f32 {
        match row.binary_search_by_key(&b, |&(k, _)| k) { Ok(k) => row[k].1, Err(_) => 0.0 }
    };
    let lambda = lambda as f32;
    // The pairs of y are grouped by their first base, so the inner walk is over a short slice and not the whole list.
    let mut by_first: Vec<(u32, u32, f32)> = py.to_vec();
    by_first.sort_unstable_by_key(|&(b, _, _)| b);
    for &(a, a2, p) in px {
        let (a, a2) = (a as usize, a2 as usize);
        if a2 >= m.len() { continue; }
        for &(b, b2, q) in &by_first {
            let (b, b2) = (b as usize, b2 as usize);
            let w = lambda * p * q;
            if w <= 0.0 { continue; }
            let from_inner = at(&m[a2], b2 as u32);
            let from_outer = at(&m[a], b as u32);
            if from_inner > 0.0 {
                let row = &mut out[a];
                match row.binary_search_by_key(&(b as u32), |&(k, _)| k) {
                    Ok(k) => row[k].1 = (row[k].1 + w * from_inner).min(1.0),
                    Err(k) => { let v = w * from_inner; if v >= FLOOR { row.insert(k, (b as u32, v)); } }
                }
            }
            if from_outer > 0.0 {
                let row = &mut out[a2];
                match row.binary_search_by_key(&(b2 as u32), |&(k, _)| k) {
                    Ok(k) => row[k].1 = (row[k].1 + w * from_outer).min(1.0),
                    Err(k) => { let v = w * from_outer; if v >= FLOOR { row.insert(k, (b2 as u32, v)); } }
                }
            }
        }
    }
    out
}

fn relaxed(lib: &Library, x: usize, y: usize) -> Sparse {
    let n = lib.n;
    let m = lib.lengths[y];
    let mut acc = vec![0f32; m];
    let mut out: Sparse = vec![vec![]; lib.lengths[x]];
    let direct = lib.get(x, y);
    for a in 0..lib.lengths[x] {
        // z = x and z = y each give P(x, y): the identity matrix on one of the sides.
        for &(b, v) in &direct[a] { acc[b as usize] += 2.0 * v; }
        for z in 0..n {
            if z == x || z == y { continue; }
            let xz = &lib.get(x, z)[a];
            if xz.is_empty() { continue; }
            let zy = lib.get(z, y);
            for &(c, v1) in xz {
                for &(b, v2) in &zy[c as usize] {
                    acc[b as usize] += v1 * v2;
                }
            }
        }
        // The row has to come out in order of b. Sorting the touched columns is cheapest while few were touched; once
        // most of the row is in play, one sweep over the row is cheaper than the sort, and gives the same order and the
        // same values.
        // One sweep over the row: it comes out in order of b, and the hot triple loop above carries no bookkeeping.
        for b in 0..m {
            if acc[b] != 0.0 {
                let v = acc[b] / n as f32;
                if v >= FLOOR { out[a].push((b as u32, v)); }
                acc[b] = 0.0;
            }
        }
    }
    out
}

/// A profile: the row indices and their aligned rows (`None` is a gap, otherwise the index of the base in the original
/// row).
#[derive(Clone)]
pub struct Profile { pub members: Vec<usize>, pub rows: Vec<Vec<Option<u32>>> }
impl Profile {
    pub fn leaf(row: usize, length: usize) -> Profile { Profile { members: vec![row], rows: vec![(0..length as u32).map(Some).collect()] } }
    pub fn width(&self) -> usize { self.rows.first().map_or(0, |r| r.len()) }
}

/// The sum of the P' probabilities over the pairs of rows "a — b" for each pair of columns; a dense wa × wb matrix.
fn column_scores(lib: &Library, a: &Profile, b: &Profile) -> Vec<f32> {
    let (wa, wb) = (a.width(), b.width());
    let mut s = vec![0f32; wa * wb];
    for (ra, &i) in a.members.iter().enumerate() {
        let col_a: Vec<usize> = a.rows[ra].iter().enumerate().filter_map(|(c, p)| p.map(|_| c)).collect();
        for (rb, &j) in b.members.iter().enumerate() {
            let mut col_b = vec![0usize; lib.lengths[j]];
            for (c, p) in b.rows[rb].iter().enumerate() { if let Some(k) = p { col_b[*k as usize] = c; } }
            let p = lib.get(i, j);
            for (k, row) in p.iter().enumerate() {
                let ca = col_a[k];
                for &(bk, v) in row { s[ca * wb + col_b[bk as usize]] += v; }
            }
        }
    }
    s
}

/// Merging of two profiles for the maximum sum of the column scores (gaps are free). The answer is the profile and the
/// sum.
pub fn merge(lib: &Library, a: &Profile, b: &Profile) -> (Profile, f64) {
    let (n, m) = (a.width(), b.width());
    let s = column_scores(lib, a, b);
    let w = m + 1;
    let mut moves = vec![0u8; (n + 1) * w];
    let mut previous = vec![0f64; w];
    let mut current = vec![0f64; w];
    for j in 1..=m { moves[j] = 2; }
    for i in 1..=n {
        current[0] = 0.0;
        moves[i * w] = 3;
        for j in 1..=m {
            let diag = previous[j - 1] + s[(i - 1) * m + (j - 1)] as f64;
            let (up, left) = (previous[j], current[j - 1]);
            let (mut value, mut mv) = (diag, 1u8);
            if up > value { value = up; mv = 3; }
            if left > value { value = left; mv = 2; }
            current[j] = value;
            moves[i * w + j] = mv;
        }
        std::mem::swap(&mut previous, &mut current);
    }
    let total = previous[m];
    let mut pairs: Vec<(Option<usize>, Option<usize>)> = Vec::with_capacity(n + m);
    let (mut i, mut j) = (n, m);
    while i > 0 || j > 0 {
        match moves[i * w + j] {
            1 => { pairs.push((Some(i - 1), Some(j - 1))); i -= 1; j -= 1; }
            2 => { pairs.push((None, Some(j - 1))); j -= 1; }
            _ => { pairs.push((Some(i - 1), None)); i -= 1; }
        }
    }
    pairs.reverse();
    let mut rows = Vec::with_capacity(a.rows.len() + b.rows.len());
    for row in &a.rows { rows.push(pairs.iter().map(|p| p.0.and_then(|c| row[c])).collect()); }
    for row in &b.rows { rows.push(pairs.iter().map(|p| p.1.and_then(|c| row[c])).collect()); }
    let mut members = a.members.clone();
    members.extend(&b.members);
    (Profile { members, rows }, total)
}

/// The sub-profile of the rows `members` of a finished alignment (columns consisting only of gaps are removed).
pub fn sub_profile(whole: &Profile, members: &[usize]) -> Profile {
    let rows: Vec<&Vec<Option<u32>>> = members.iter().map(|m| &whole.rows[whole.members.iter().position(|x| x == m).expect("member")]).collect();
    let width = whole.width();
    let keep: Vec<usize> = (0..width).filter(|&c| rows.iter().any(|r| r[c].is_some())).collect();
    Profile { members: members.to_vec(), rows: rows.iter().map(|r| keep.iter().map(|&c| r[c]).collect()).collect() }
}

/// The sum of P' between the groups `a` and `b` in a finished alignment.
pub fn cross(lib: &Library, whole: &Profile, a: &[usize], b: &[usize]) -> f64 {
    let row = |m: usize| &whole.rows[whole.members.iter().position(|x| *x == m).expect("member")];
    let mut total = 0f64;
    for &i in a {
        let ri = row(i);
        let mut col_i = vec![0usize; lib.lengths[i]];
        for (c, p) in ri.iter().enumerate() { if let Some(k) = p { col_i[*k as usize] = c; } }
        for &j in b {
            let rj = row(j);
            for (k, r) in lib.get(i, j).iter().enumerate() {
                let c = col_i[k];
                for &(bk, v) in r { if rj[c] == Some(bk) { total += v as f64; } }
            }
        }
    }
    total
}
