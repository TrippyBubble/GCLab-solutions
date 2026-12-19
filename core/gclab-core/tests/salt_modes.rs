//! Salt correction of Tm: Owczarzy 2004/2008 by default, with a "like Primer3" compatibility mode — SantaLucia 1998.
//!
//! References: `tests/data/primer3_tm_salt.json` — Primer3 `calc_tm` with both corrections in four buffers
//! (written by tools/reference/make-salt-reference.py); `tests/data/owczarzy2004_92.tsv` — 92 duplexes with measured Tm
//! (Owczarzy et al., Biochemistry 2004, 43:3537, Table 1; 1020 mM Na⁺, C_T 2 µM).

use gclab_core::thermo::{self, SaltCorrection, TmConditions, TmMethod};
use serde_json::Value;

const ZERO_C: f64 = 273.15;

fn primer3_cases() -> Vec<(String, TmConditions, f64, f64)> {
    let raw = include_str!("data/primer3_tm_salt.json");
    let v: Value = serde_json::from_str(raw).unwrap();
    v["cases"].as_array().unwrap().iter().map(|c| {
        let f = |k: &str| c[k].as_f64().unwrap();
        // Primer3 uses the SantaLucia 1998 nearest-neighbour table, so the comparison with `calc_tm` is made with that
        // table whichever salt correction is checked; the default table of the core is the 2004 one.
        let cond = TmConditions { monovalent_mm: f("monovalentMM"), divalent_mm: f("divalentMM"), dntp_mm: f("dntpMM"),
                                  oligo_nm: f("oligoNM"), method: TmMethod::Santalucia1998, ..TmConditions::default() };
        (c["seq"].as_str().unwrap().to_string(), cond, f("santalucia"), f("owczarzy"))
    }).collect()
}

/// Mean absolute error of Tm over the 92 measured duplexes for the chosen correction.
fn mae(c: &TmConditions) -> f64 {
    let rows: Vec<(String, f64)> = include_str!("data/owczarzy2004_92.tsv").lines().skip(1).filter(|l| !l.trim().is_empty())
        .map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0].to_string(), f[1].parse().unwrap()) }).collect();
    assert_eq!(rows.len(), 92);
    rows.iter().map(|(s, exp)| (thermo::tm(s.as_bytes(), c).unwrap() - exp).abs()).sum::<f64>() / rows.len() as f64
}

fn measured_mae(salt: SaltCorrection) -> f64 {
    mae(&TmConditions { salt, oligo_nm: 2000.0, monovalent_mm: 1020.0, divalent_mm: 0.0, dntp_mm: 0.0, ..TmConditions::default() })
}

#[test]
fn default_is_owczarzy_and_primer3_mode_is_santalucia() {
    assert_eq!(SaltCorrection::default(), SaltCorrection::Owczarzy);
    assert_eq!(TmConditions::default().salt, SaltCorrection::Owczarzy);
    let p3 = TmConditions::primer3();
    assert_eq!(p3.salt, SaltCorrection::Santalucia);
    // The "like Primer3" mode differs from the default in exactly two places: the table and the salt correction.
    assert_eq!(TmMethod::default(), TmMethod::Santalucia2004);
    assert_eq!(p3.method, TmMethod::Santalucia1998);
    assert_eq!(TmConditions { salt: SaltCorrection::Owczarzy, method: TmMethod::Santalucia2004, ..p3 }, TmConditions::default(),
               "the conditions are the same apart from the table and the correction");
    // Stored conditions without a salt field are read with the default; an explicit choice is preserved.
    let missing: TmConditions = serde_json::from_str(r#"{"monovalentMM":50}"#).unwrap();
    assert_eq!(missing.salt, SaltCorrection::Owczarzy);
    let chosen: TmConditions = serde_json::from_str(r#"{"salt":"SantaLucia 1998"}"#).unwrap();
    assert_eq!(chosen.salt, SaltCorrection::Santalucia);
    assert_eq!(serde_json::to_value(TmConditions::default()).unwrap()["salt"], "Owczarzy 2004/2008");
}

#[test]
fn primer3_mode_matches_primer3_santalucia() {
    let mut worst: f64 = 0.0;
    for (s, c, p3, _) in primer3_cases() {
        let t = thermo::tm(s.as_bytes(), &TmConditions { salt: SaltCorrection::Santalucia, ..c }).unwrap();
        worst = worst.max((t - p3).abs());
    }
    eprintln!("santalucia max |Δ| = {worst}");
    assert!(worst < 0.01, "the “as Primer3” mode differs from calc_tm by {worst} °C");
}

#[test]
fn default_matches_primer3_owczarzy() {
    let mut worst: f64 = 0.0;
    let mut sum = 0.0;
    let all = primer3_cases();
    for (s, c, _, p3) in &all {
        let t = thermo::tm(s.as_bytes(), c).unwrap();
        worst = worst.max((t - p3).abs());
        sum += (t - p3).abs();
    }
    eprintln!("owczarzy max |Δ| = {worst}, mean = {}", sum / all.len() as f64);
    assert!(worst < 0.001, "the Owczarzy correction differs from calc_tm(owczarzy) by {worst} °C");
}

#[test]
fn modes_differ_where_they_should() {
    // At 1 M Na⁺ without Mg²⁺ both corrections are zero — the Tm is the same.
    let one_molar = TmConditions { monovalent_mm: 1000.0, divalent_mm: 0.0, dntp_mm: 0.0, ..TmConditions::default() };
    let s = b"AGCGTACCTGATCGGATCAA";
    let a = thermo::tm(s, &one_molar).unwrap();
    let b = thermo::tm(s, &TmConditions { salt: SaltCorrection::Santalucia, ..one_molar.clone() }).unwrap();
    assert!((a - b).abs() < 1e-9, "{a} versus {b}");
    // Under PCR conditions they differ.
    let d = thermo::tm(s, &TmConditions::default()).unwrap();
    let p = thermo::tm(s, &TmConditions::primer3()).unwrap();
    assert!((d - p).abs() > 0.1, "{d} versus {p}");
}

#[test]
fn owczarzy_2004_by_hand_without_magnesium() {
    // Equation 22 from Owczarzy 2004: 1/Tm(Na) = 1/Tm(1 M) + (4.29·f(GC) − 3.95)·10⁻⁵·ln[Na⁺] + 9.40·10⁻⁶·ln²[Na⁺].
    let s = b"GTCAGGCTTACCGAATGCA";
    let base = TmConditions { divalent_mm: 0.0, dntp_mm: 0.0, ..TmConditions::default() };
    let tm1 = thermo::tm(s, &TmConditions { monovalent_mm: 1000.0, ..base.clone() }).unwrap();
    let gc = s.iter().filter(|&&b| b == b'G' || b == b'C').count() as f64 / s.len() as f64;
    for na in [10.0, 50.0, 150.0, 500.0] {
        let l = (na / 1000.0_f64).ln();
        let expected = 1.0 / (1.0 / (tm1 + ZERO_C) + (4.29 * gc - 3.95) * 1e-5 * l + 9.40e-6 * l * l) - ZERO_C;
        let got = thermo::tm(s, &TmConditions { monovalent_mm: na, ..base.clone() }).unwrap();
        assert!((got - expected).abs() < 1e-9, "Na⁺ {na} mM: {got} versus {expected}");
    }
}

#[test]
fn owczarzy_is_closer_to_measured_tm() {
    let owczarzy = measured_mae(SaltCorrection::Owczarzy);
    let santalucia = measured_mae(SaltCorrection::Santalucia);
    eprintln!("MAE on 92 duplexes: Owczarzy {owczarzy:.4} °C, SantaLucia {santalucia:.4} °C");
    assert!(owczarzy < santalucia, "{owczarzy} versus {santalucia}");
    // Cross-check report of 2026-12, with the 2004 table that became the default: 1.619 and 1.658 °C. With the
    // 1998 table the same measurement gives 1.635 and 1.674 — that is why the 2004 table is the default.
    assert!((owczarzy - 1.619).abs() < 0.0005 && (santalucia - 1.658).abs() < 0.0005, "{owczarzy} {santalucia}");
    let old_table = |salt| {
        let c = TmConditions { salt, method: TmMethod::Santalucia1998, oligo_nm: 2000.0, monovalent_mm: 1020.0,
                               divalent_mm: 0.0, dntp_mm: 0.0, ..TmConditions::default() };
        mae(&c)
    };
    assert!((old_table(SaltCorrection::Owczarzy) - 1.635).abs() < 0.0005);
    assert!((old_table(SaltCorrection::Santalucia) - 1.674).abs() < 0.0005);
}
