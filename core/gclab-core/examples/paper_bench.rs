//! Reproducible measurements of the core for the project page: speed of the heavy calls and accuracy of the
//! melting-temperature model. Prints tab-separated rows to stdout; see `docs/BENCHMARKS.md` for how they are read.
//!
//! Run as: `cargo run --release -p gclab-core --example paper_bench > bench.tsv`
use gclab_core::thermo::{self, SaltCorrection, TmConditions};
use gclab_core::{annotation, enzymes, model::SeqRecord, msa, orf, rnafold};
use std::time::Instant;

/// Deterministic pseudo-random DNA, so every run measures the same input (linear congruential generator, fixed seed).
fn dna(n: usize, seed: u64) -> Vec<u8> {
    let mut s = seed;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        v.push(b"ACGT"[((s >> 33) & 3) as usize]);
    }
    v
}

fn record(n: usize, seed: u64) -> SeqRecord {
    SeqRecord { name: format!("bench{n}"), circular: true, bases: dna(n, seed), ..Default::default() }
}

/// Median, minimum and maximum of a set of timings, in milliseconds.
fn stats(mut ms: Vec<f64>) -> (f64, f64, f64) {
    ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = ms.len();
    let med = if n % 2 == 1 { ms[n / 2] } else { (ms[n / 2 - 1] + ms[n / 2]) / 2.0 };
    (med, ms[0], ms[n - 1])
}

fn time<T>(name: &str, size: usize, reps: usize, mut f: impl FnMut() -> T) {
    f(); // warm-up: the enzyme and element tables are read from the binary on first use
    let mut ms = Vec::with_capacity(reps);
    for _ in 0..reps {
        let t = Instant::now();
        let out = f();
        ms.push(t.elapsed().as_secs_f64() * 1000.0);
        std::hint::black_box(&out);
    }
    let (med, lo, hi) = stats(ms);
    println!("speed\t{name}\t{size}\t{reps}\t{med:.3}\t{lo:.3}\t{hi:.3}");
}

fn main() {
    println!("kind\ttask\tsize\treps\tmedian_ms\tmin_ms\tmax_ms");

    // --- speed -------------------------------------------------------------------------------------------------
    let enz = &enzymes::db().enzymes;
    println!("info\tenzymes_in_set\t{}\t0\t0\t0\t0", enz.len());
    let lib = annotation::library();
    println!("info\telements_in_library\t{}\t0\t0\t0\t0", lib.len());

    for (n, reps) in [(5_000usize, 20usize), (50_000, 10), (200_000, 5)] {
        let r = record(n, 42);
        time("restriction.analyze", n, reps, || enzymes::analyze(&r, enz));
        time("orf.find", n, reps, || orf::find(&r, &orf::OrfSettings::default()));
        if n <= 50_000 {
            time("annotation.annotate", n, reps.min(5), || annotation::annotate(&r, &lib, &annotation::AnnotatorSettings::default()));
        }
    }

    let params = rnafold::turner2004();
    for (n, reps) in [(100usize, 20usize), (200, 10), (400, 5)] {
        let s = dna(n, 7).iter().map(|&b| if b == b'T' { b'U' } else { b }).collect::<Vec<u8>>();
        time("rnafold.fold", n, reps, || rnafold::fold(&s, &params, &rnafold::Options::default(), &mut gclab_core::progress::report));
    }

    // Eight sequences of 1 kb that differ from one another: a common ancestor with 5 % of the positions changed.
    let base = dna(1_000, 11);
    let rows: Vec<msa::Input> = (0..8)
        .map(|k| {
            let mut b = base.clone();
            let noise = dna(1_000, 100 + k);
            for i in 0..b.len() {
                if (noise[i] as usize + i + k as usize) % 20 == 0 { b[i] = noise[i]; }
            }
            msa::Input { name: format!("s{k}"), bases: b }
        })
        .collect();
    time("msa.align", 8 * 1_000, 5, || msa::align(&rows, &msa::Settings::default()).unwrap());

    // --- accuracy of the melting temperature --------------------------------------------------------------------
    // 92 duplexes with a measured Tm: Owczarzy et al., Biochemistry 2004, 43:3537, Table 1 (1020 mM Na+, 2 uM oligo).
    let measured = include_str!("../tests/data/owczarzy2004_92.tsv");
    for salt in [SaltCorrection::Owczarzy, SaltCorrection::Santalucia] {
        let c = TmConditions { salt, oligo_nm: 2000.0, monovalent_mm: 1020.0, divalent_mm: 0.0, dntp_mm: 0.0, ..TmConditions::default() };
        for line in measured.lines().skip(1).filter(|l| !l.trim().is_empty()) {
            let f: Vec<&str> = line.split('\t').collect();
            let exp: f64 = f[1].parse().unwrap();
            let got = thermo::tm(f[0].as_bytes(), &c).unwrap();
            println!("tm_measured\t{:?}\t{}\t{exp}\t{got:.4}\t{}\t{}", salt, f[0], f[0].len(), "");
        }
    }

    // 480 cases computed with Primer3's own calc_tm in four buffers (tests/data/primer3_tm_salt.json).
    let raw: serde_json::Value = serde_json::from_str(include_str!("../tests/data/primer3_tm_salt.json")).unwrap();
    for case in raw["cases"].as_array().unwrap() {
        let g = |k: &str| case[k].as_f64().unwrap();
        let cond = TmConditions { monovalent_mm: g("monovalentMM"), divalent_mm: g("divalentMM"), dntp_mm: g("dntpMM"), oligo_nm: g("oligoNM"), ..TmConditions::default() };
        let seq = case["seq"].as_str().unwrap();
        let ours_o = thermo::tm(seq.as_bytes(), &cond).unwrap();
        let ours_s = thermo::tm(seq.as_bytes(), &TmConditions { salt: SaltCorrection::Santalucia, ..cond.clone() }).unwrap();
        println!("tm_primer3\t{seq}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}", seq.len(), g("owczarzy"), ours_o, g("santalucia"), ours_s);
    }
}
