//! The ensemble of RNA structures against an exhaustive count. For a short chain every secondary structure of the
//! model can be written out, so the partition function and the probability of every pair have an exact reference
//! that owes nothing to the recursions being tested: each structure's energy comes from `rnafold::evaluate`, the
//! independent loop-by-loop evaluation, and not from the tables.

use gclab_core::fold::{self, BasePair};
use gclab_core::rnafold::{self, Model, Parameters};
use gclab_core::rnapf::{self, RT37};
use std::collections::HashMap;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
    fn below(&mut self, n: usize) -> usize { (self.next() >> 11) as usize % n.max(1) }
    fn seq(&mut self, n: usize) -> Vec<u8> { (0..n).map(|_| b"ACGU"[self.below(4)]).collect() }
}

/// Every nested set of pairs the model allows inside `i..=j`, memoised by interval.
fn structures(m: &Model, i: usize, j: usize, memo: &mut HashMap<(usize, usize), Vec<Vec<BasePair>>>) -> Vec<Vec<BasePair>> {
    if i >= j || j >= m.n { return vec![vec![]]; }
    if let Some(v) = memo.get(&(i, j)) { return v.clone(); }
    let mut out = structures(m, i + 1, j, memo);
    for k in i + 1..=j {
        if !m.pairs(i, k) { continue; }
        let inside = if i + 1 < k { structures(m, i + 1, k - 1, memo) } else { vec![vec![]] };
        let after = if k + 1 <= j { structures(m, k + 1, j, memo) } else { vec![vec![]] };
        for a in &inside {
            for b in &after {
                let mut s = vec![BasePair { first: i as i64, second: k as i64 }];
                s.extend(a.iter().cloned());
                s.extend(b.iter().cloned());
                out.push(s);
            }
        }
    }
    memo.insert((i, j), out.clone());
    out
}

struct Exact { z: f64, p: Vec<f64>, mfe: f64, counted: usize }

fn exhaustive(m: &Model) -> Exact {
    let n = m.n;
    let mut memo = HashMap::new();
    let all = structures(m, 0, n - 1, &mut memo);
    let mut z = 0.0f64;
    let mut p = vec![0.0f64; n * n];
    let mut mfe = f64::INFINITY;
    let mut counted = 0usize;
    for s in &all {
        let Some(e) = rnafold::evaluate(s, m) else { continue };
        let w = (-e / RT37).exp();
        z += w;
        counted += 1;
        if e < mfe { mfe = e; }
        for b in s { p[b.first as usize * n + b.second as usize] += w; }
    }
    for v in p.iter_mut() { *v /= z; }
    Exact { z, p, mfe, counted }
}

fn model<'a>(bases: &[u8], params: &'a Parameters) -> Model<'a> {
    Model::new(&fold::encode(bases), params)
}

/// The partition function of the recursions is the sum over every structure, and the free energy of the ensemble
/// is never above the minimum free energy.
#[test]
fn partition_function_equals_the_exhaustive_sum() {
    let params = rnafold::turner2004();
    let mut g = Rng(0x5EED_1001);
    let mut checked = 0;
    for _ in 0..12 {
        let n = 10 + g.below(5);
        let bases = g.seq(n);
        let m = model(&bases, params);
        let exact = exhaustive(&m);
        if exact.counted < 8 { continue; }
        let e = rnapf::inside(&m, exact.mfe, &mut |_| true).expect("inside");
        let ours = e.ensemble_energy();
        let reference = -RT37 * exact.z.ln();
        assert!((ours - reference).abs() < 1e-9,
            "{}: ensemble energy {ours} against {reference} over {} structures", String::from_utf8_lossy(&bases), exact.counted);
        // the two exterior passes must meet in the middle
        assert!((e.scaled_total() - e.scaled_total_backward()).abs() <= 1e-9 * e.scaled_total().abs(),
            "the forward and backward exterior sums differ: {} against {}", e.scaled_total(), e.scaled_total_backward());
        assert!(ours <= exact.mfe + 1e-9, "the ensemble cannot be worse than its best structure");
        checked += 1;
    }
    assert!(checked >= 8, "only {checked} chains had enough structures to compare");
}

/// Every base pair's probability is what the exhaustive count says it is.
#[test]
fn pair_probabilities_equal_the_exhaustive_shares() {
    let params = rnafold::turner2004();
    let mut g = Rng(0xB0_1234_5678);
    let mut checked = 0;
    let mut worst = 0.0f64;
    for _ in 0..12 {
        let n = 10 + g.below(5);
        let bases = g.seq(n);
        let m = model(&bases, params);
        let exact = exhaustive(&m);
        if exact.counted < 8 { continue; }
        let e = rnapf::inside(&m, exact.mfe, &mut |_| true).expect("inside");
        let p = rnapf::pair_probabilities(&m, &e, &mut |_| true).expect("outside");
        for i in 0..n {
            let mut row = 0.0;
            for j in i + 1..n {
                let diff = (p[i * n + j] - exact.p[i * n + j]).abs();
                if diff > worst { worst = diff; }
                assert!(diff < 1e-9,
                    "{}: pair ({i}, {j}) has probability {} against {}", String::from_utf8_lossy(&bases), p[i * n + j], exact.p[i * n + j]);
                row += p[i * n + j];
            }
            for j in 0..i { row += p[j * n + i]; }
            assert!(row <= 1.0 + 1e-9, "base {i} is paired with a total probability of {row}");
        }
        checked += 1;
    }
    assert!(checked >= 8, "only {checked} chains were compared");
    println!("the largest difference from the exhaustive count: {worst:.3e}");
}

/// The structure of maximum expected accuracy really is the maximum: on short chains it is compared against every
/// nested set of pairs the model allows.
#[test]
fn mea_is_the_maximum_over_all_nested_sets() {
    let params = rnafold::turner2004();
    let mut g = Rng(0x7A7A_4242);
    let mut checked = 0;
    for _ in 0..10 {
        let n = 9 + g.below(4);
        let bases = g.seq(n);
        let m = model(&bases, params);
        let exact = exhaustive(&m);
        if exact.counted < 8 { continue; }
        let e = rnapf::inside(&m, exact.mfe, &mut |_| true).expect("inside");
        let p = rnapf::pair_probabilities(&m, &e, &mut |_| true).expect("outside");
        let mut unpaired = vec![1.0f64; n];
        for i in 0..n {
            let mut taken = 0.0;
            for j in i + 1..n { taken += p[i * n + j]; }
            for j in 0..i { taken += p[j * n + i]; }
            unpaired[i] = (1.0 - taken).max(0.0);
        }
        for &gamma in &[1.0f64, 2.0, 6.0] {
            let score = |pairs: &[BasePair]| -> f64 {
                let mut paired = vec![false; n];
                let mut s = 0.0;
                for b in pairs {
                    s += 2.0 * gamma * p[b.first as usize * n + b.second as usize];
                    paired[b.first as usize] = true;
                    paired[b.second as usize] = true;
                }
                for i in 0..n { if !paired[i] { s += unpaired[i]; } }
                s
            };
            let ours = rnapf::mea(&p, n, gamma);
            let mine = score(&ours);
            // every nested set the model allows, not only those with a finite energy: the programme maximises over
            // the pairs, not over the structures
            let mut memo = HashMap::new();
            let all = structures(&m, 0, n - 1, &mut memo);
            let mut best = f64::NEG_INFINITY;
            for s in &all { let v = score(s); if v > best { best = v; } }
            assert!(mine >= best - 1e-9,
                "{} at gamma {gamma}: the programme gives {mine}, a set by hand {best}", String::from_utf8_lossy(&bases));
        }
        checked += 1;
    }
    assert!(checked >= 6, "only {checked} chains were compared");
}

/// Two pairs that cross cannot both be more likely than not, so the centroid is nested without any programme.
#[test]
fn the_centroid_is_nested() {
    let params = rnafold::turner2004();
    let mut g = Rng(0xC0FFEE_77);
    for _ in 0..8 {
        let n = 10 + g.below(5);
        let bases = g.seq(n);
        let m = model(&bases, params);
        let exact = exhaustive(&m);
        if exact.counted < 8 { continue; }
        let e = rnapf::inside(&m, exact.mfe, &mut |_| true).expect("inside");
        let p = rnapf::pair_probabilities(&m, &e, &mut |_| true).expect("outside");
        let pairs = rnapf::centroid(&p, n);
        for a in &pairs {
            for b in &pairs {
                if a.first == b.first && a.second == b.second { continue; }
                let crossing = a.first < b.first && b.first < a.second && a.second < b.second;
                assert!(!crossing, "the centroid holds the crossing pairs ({}, {}) and ({}, {})", a.first, a.second, b.first, b.second);
                assert!(a.first != b.first && a.second != b.second && a.first != b.second,
                    "a base is in two pairs of the centroid");
            }
        }
    }
}
