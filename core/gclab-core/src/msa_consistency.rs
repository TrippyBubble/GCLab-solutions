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
/// How many pairs (evenly spaced over the list) are taken to choose δ and ε.
const GRID_PAIRS: usize = 24;
/// The bounds on the fraction of matches in the "pair of bases" state: it is taken from the pairwise identity of the fast
/// alignment.
const SAME_LOW: f64 = 0.4;
const SAME_HIGH: f64 = 0.95;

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

/// The log-likelihood of a pair (relative to a random one) — the forward pass only, without storing the matrix.
pub fn log_likelihood(x: &[u8], y: &[u8], same: f64, g: Gaps) -> f64 {
    let (n, m) = (x.len(), y.len());
    let w = m + 1;
    let (d, e) = (g.open, g.extend);
    let (stay, back) = (1.0 - 2.0 * d, 1.0 - e);
    let (xc, yc, hit, miss) = emissions(x, y, same);
    let (mut pm, mut px, mut py) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    let (mut cm, mut cx, mut cy) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    pm[0] = 1.0;
    for j in 1..=m { py[j] = d * pm[j - 1] + e * py[j - 1]; }
    let mut log = 0f64;
    for i in 1..=n {
        cm[0] = 0.0; cy[0] = 0.0;
        cx[0] = d * pm[0] + e * px[0];
        let a = xc[i - 1];
        for j in 1..=m {
            let b = yc[j - 1];
            let em = if a == 4 || b == 4 { 1.0 } else if a == b { hit } else { miss };
            cm[j] = em * (stay * pm[j - 1] + back * (px[j - 1] + py[j - 1]));
            cx[j] = d * pm[j] + e * px[j];
            cy[j] = d * cm[j - 1] + e * cy[j - 1];
        }
        let mut c = 0f64;
        for j in 0..=m { c = c.max(cm[j] + cx[j] + cy[j]); }
        if c <= 0.0 || !c.is_finite() { return f64::NEG_INFINITY; }
        log += c.ln();
        for j in 0..=m { cm[j] /= c; cx[j] /= c; cy[j] /= c; }
        std::mem::swap(&mut pm, &mut cm); std::mem::swap(&mut px, &mut cx); std::mem::swap(&mut py, &mut cy);
    }
    let total = pm[m] + px[m] + py[m];
    if total > 0.0 { log + total.ln() } else { f64::NEG_INFINITY }
}

/// The posterior probabilities of the base pairs x[a]–y[b] in the pair model; `same` is the fraction of matches in the
/// pair state.
pub fn posterior(x: &[u8], y: &[u8], same: f64, g: Gaps) -> Sparse {
    let (n, m) = (x.len(), y.len());
    let w = m + 1;
    let (d, e) = (g.open, g.extend);
    let stay = 1.0 - 2.0 * d;
    let back = 1.0 - e;
    let (xc, yc, hit, miss) = emissions(x, y, same);
    let emit = |i: usize, j: usize| -> f64 {
        let (a, b) = (xc[i - 1], yc[j - 1]);
        if a == 4 || b == 4 { 1.0 } else if a == b { hit } else { miss }
    };
    // The forward pass; each row is divided by its own factor so that the numbers do not fall to zero.
    let mut fm = vec![0f32; (n + 1) * w];
    let (mut pm, mut px, mut py) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    let (mut cm, mut cx, mut cy) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    let mut scale = vec![1f64; n + 1];
    pm[0] = 1.0;
    for j in 1..=m { py[j] = d * pm[j - 1] + e * py[j - 1]; }
    fm[0] = 1.0;
    for i in 1..=n {
        cm[0] = 0.0; cy[0] = 0.0;
        cx[0] = d * pm[0] + e * px[0];
        for j in 1..=m {
            cm[j] = emit(i, j) * (stay * pm[j - 1] + back * (px[j - 1] + py[j - 1]));
            cx[j] = d * pm[j] + e * px[j];
            cy[j] = d * cm[j - 1] + e * cy[j - 1];
        }
        let mut c = 0f64;
        for j in 0..=m { c = c.max(cm[j] + cx[j] + cy[j]); }
        if c <= 0.0 || !c.is_finite() { c = 1.0; }
        scale[i] = c;
        for j in 0..=m { cm[j] /= c; cx[j] /= c; cy[j] /= c; fm[i * w + j] = cm[j] as f32; }
        std::mem::swap(&mut pm, &mut cm); std::mem::swap(&mut px, &mut cx); std::mem::swap(&mut py, &mut cy);
    }
    let total = pm[m] + px[m] + py[m];
    let mut out: Sparse = vec![vec![]; n];
    if !(total > 0.0) || !total.is_finite() { return out; }
    // The backward pass with the same factors: row i is expressed in units of Π_{k>i} c_k.
    let (mut nm, mut nx, mut ny) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    nm[m] = 1.0; nx[m] = 1.0; ny[m] = 1.0;
    for j in (0..m).rev() { ny[j] = e * ny[j + 1]; nm[j] = d * ny[j + 1]; nx[j] = 0.0; }
    for (j, &v) in nm.iter().enumerate().skip(1) {
        let p = fm[n * w + j] as f64 * v / total;
        if p >= FLOOR as f64 && n >= 1 { out[n - 1].push(((j - 1) as u32, p as f32)); }
    }
    let (mut bm, mut bx, mut by) = (vec![0f64; w], vec![0f64; w], vec![0f64; w]);
    for i in (1..n).rev() {
        // Row i is computed in units of Π_{k>i+1} (like row i + 1) and then divided by c_{i+1}; `right` is the undivided
        // value of the gap to the right in the same row.
        let c = scale[i + 1];
        let mut right = 0f64;
        for j in (0..=m).rev() {
            let diag = if j < m { emit(i + 1, j + 1) * nm[j + 1] } else { 0.0 };
            let raw_y = back * diag + e * right;
            bm[j] = (stay * diag + d * nx[j] + d * right) / c;
            bx[j] = (back * diag + e * nx[j]) / c;
            by[j] = raw_y / c;
            right = raw_y;
        }
        for j in 1..=m {
            let p = fm[i * w + j] as f64 * bm[j] / total;
            if p >= FLOOR as f64 { out[i - 1].push(((j - 1) as u32, p as f32)); }
        }
        std::mem::swap(&mut nm, &mut bm); std::mem::swap(&mut nx, &mut bx); std::mem::swap(&mut ny, &mut by);
    }
    out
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
pub fn library(seqs: &[Vec<u8>], same: &[Vec<f64>], mut report: impl FnMut(usize, usize) -> bool) -> Option<Library> {
    let n = seqs.len();
    let lengths: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    let list: Vec<(usize, usize)> = (0..n).flat_map(|i| ((i + 1)..n).map(move |j| (i, j))).collect();
    let gaps = choose_gaps(seqs, same, &list);
    let steps = list.len() * 3;
    let pairs = crate::par::map_progress(&list, |&(i, j)| posterior(&seqs[i], &seqs[j], same[i][j], gaps), |done| report(done, steps))?;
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
pub fn choose_gaps(seqs: &[Vec<u8>], same: &[Vec<f64>], list: &[(usize, usize)]) -> Gaps {
    let step = (list.len() as f64 / GRID_PAIRS as f64).max(1.0);
    let sample: Vec<(usize, usize)> = (0..list.len().min(GRID_PAIRS)).map(|k| list[((k as f64 * step) as usize).min(list.len() - 1)]).collect();
    let grid: Vec<Gaps> = GAP_OPEN.iter().flat_map(|&open| GAP_EXTEND.iter().map(move |&extend| Gaps { open, extend })).collect();
    let jobs: Vec<(usize, (usize, usize))> = (0..grid.len()).flat_map(|g| sample.iter().map(move |&p| (g, p))).collect();
    let values = crate::par::map(&jobs, |&(g, (i, j))| log_likelihood(&seqs[i], &seqs[j], same[i][j], grid[g]));
    let mut total = vec![0f64; grid.len()];
    for (&(g, _), v) in jobs.iter().zip(values) { total[g] += v; }
    let best = (0..grid.len()).max_by(|&a, &b| total[a].partial_cmp(&total[b]).unwrap_or(std::cmp::Ordering::Equal)).unwrap_or(0);
    grid[best]
}

/// One consistency step for the pair (x, y).
fn relaxed(lib: &Library, x: usize, y: usize) -> Sparse {
    let n = lib.n;
    let m = lib.lengths[y];
    let mut acc = vec![0f32; m];
    let mut touched: Vec<u32> = vec![];
    let mut out: Sparse = vec![vec![]; lib.lengths[x]];
    let direct = lib.get(x, y);
    for a in 0..lib.lengths[x] {
        // z = x and z = y each give P(x, y): the identity matrix on one of the sides.
        for &(b, v) in &direct[a] { if acc[b as usize] == 0.0 { touched.push(b); } acc[b as usize] += 2.0 * v; }
        for z in 0..n {
            if z == x || z == y { continue; }
            let xz = &lib.get(x, z)[a];
            if xz.is_empty() { continue; }
            let zy = lib.get(z, y);
            for &(c, v1) in xz {
                for &(b, v2) in &zy[c as usize] {
                    if acc[b as usize] == 0.0 { touched.push(b); }
                    acc[b as usize] += v1 * v2;
                }
            }
        }
        touched.sort_unstable();
        for &b in &touched {
            let v = acc[b as usize] / n as f32;
            if v >= FLOOR { out[a].push((b, v)); }
            acc[b as usize] = 0.0;
        }
        touched.clear();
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
