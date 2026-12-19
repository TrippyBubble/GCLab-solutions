//! Folds every chain of a `id<TAB>sequence` file three ways — minimum free energy, maximum expected accuracy and
//! the centroid of the ensemble — and prints the structures in dot-bracket form with the time each one took.
//!
//! `rnamea <file> [gammas, comma separated] [maxLength]`

use gclab_core::fold;
use gclab_core::rnafold::{self, Model};
use gclab_core::rnapf;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).cloned().unwrap_or_default();
    let gammas: Vec<f64> = args.get(2).map(|s| s.split(',').filter_map(|x| x.parse().ok()).collect()).unwrap_or_else(|| vec![1.0]);
    let max_length: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(600);
    let text = std::fs::read_to_string(&path).expect("input");
    let mut owned = rnafold::turner2004().clone();
    if let Ok(v) = std::env::var("GCLAB_MAXLOOP") { if let Ok(x) = v.parse::<i64>() { owned.max_internal_loop = x; } }
    if std::env::var("GCLAB_NOMB").is_ok() { owned.multibranch = None; }
    let params = &owned;
    println!("id\tkind\tgamma\tenergy\tstructure\tms");
    for line in text.lines() {
        let mut parts = line.split('\t');
        let (Some(id), Some(seq)) = (parts.next(), parts.next()) else { continue };
        let bases: Vec<u8> = seq.trim().bytes().map(|c| c.to_ascii_uppercase()).collect();
        let n = bases.len();
        if n == 0 || n > max_length { continue; }
        let m = Model::new(&fold::encode(&bases), params);
        let t0 = Instant::now();
        let Some(raw) = rnafold::run(&m, None, 1, &mut |_| true) else { continue };
        let mfe_ms = t0.elapsed().as_secs_f64() * 1000.0;
        println!("{id}\tmfe\t\t{:.3}\t{}\t{:.3}", raw.energy, rnafold::dot_bracket(n as i64, &raw.pairs), mfe_ms);
        let t1 = Instant::now();
        let Some(e) = rnapf::inside(&m, raw.energy, &mut |_| true) else { continue };
        let inside_ms = t1.elapsed().as_secs_f64() * 1000.0;
        let t2 = Instant::now();
        let Some(p) = rnapf::pair_probabilities(&m, &e, &mut |_| true) else { continue };
        let outside_ms = t2.elapsed().as_secs_f64() * 1000.0;
        println!("{id}\tensemble\t\t{:.3}\t\t{:.3}", e.ensemble_energy(), inside_ms + outside_ms);
        println!("{id}\tinside\t\t\t\t{inside_ms:.3}");
        println!("{id}\toutside\t\t\t\t{outside_ms:.3}");
        if std::env::var("GCLAB_BPP").is_ok() {
            for i in 0..n { for j in i + 1..n {
                let v = p[i * n + j];
                if v >= 1e-6 { println!("{id}\tbpp\t{i}\t{j}\t{v:.9}"); }
            } }
        }
        for &g in &gammas {
            let t3 = Instant::now();
            let pairs = rnapf::mea(&p, n, g);
            let ms = t3.elapsed().as_secs_f64() * 1000.0;
            let energy = rnafold::evaluate(&pairs, &m).unwrap_or(f64::NAN);
            println!("{id}\tmea\t{g}\t{energy:.3}\t{}\t{:.3}", rnafold::dot_bracket(n as i64, &pairs), mfe_ms + inside_ms + outside_ms + ms);
        }
        let t4 = Instant::now();
        let pairs = rnapf::centroid(&p, n);
        let ms = t4.elapsed().as_secs_f64() * 1000.0;
        let energy = rnafold::evaluate(&pairs, &m).unwrap_or(f64::NAN);
        println!("{id}\tcentroid\t\t{energy:.3}\t{}\t{:.3}", rnafold::dot_bracket(n as i64, &pairs), mfe_ms + inside_ms + outside_ms + ms);
    }
}
