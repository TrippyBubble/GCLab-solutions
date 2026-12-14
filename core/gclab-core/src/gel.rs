//! Virtual agarose gel: ladders, parsing of bands, the position of a band.

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GelLadder { pub name: String, pub sizes: Vec<f64> }

pub fn ladders() -> Vec<GelLadder> {
    vec![
        GelLadder { name: "GeneRuler 1 kb (250–10 000 п.н.)".into(), sizes: vec![10000.0, 8000.0, 6000.0, 5000.0, 4000.0, 3500.0, 3000.0, 2500.0, 2000.0, 1500.0, 1000.0, 750.0, 500.0, 250.0] },
        GelLadder { name: "GeneRuler 100 bp Plus (100–3000 п.н.)".into(), sizes: vec![3000.0, 2000.0, 1500.0, 1200.0, 1000.0, 900.0, 800.0, 700.0, 600.0, 500.0, 400.0, 300.0, 200.0, 100.0] },
        GelLadder { name: "GeneRuler 50 bp (50–1000 п.н.)".into(), sizes: vec![1000.0, 750.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0, 100.0, 75.0, 50.0] },
    ]
}

/// Parsing of «5000, 2500*, 900» → [(5000, ordinary), (2500, bright), (900, ordinary)].
pub fn parse_bands(bands: &str) -> Vec<(f64, bool)> {
    bands.split([',', ';', ' ']).filter(|r| !r.is_empty()).filter_map(|raw| {
        let strong = raw.ends_with('*');
        crate::num::parse(&raw.replace('*', "")).map(|v| (v, strong))
    }).collect()
}

/// The position of a band by height (0 — the well, 1 — the front): mobility ~ log(size).
pub fn position(size: f64, ladder_sizes: &[f64]) -> f64 {
    let max = ladder_sizes.iter().copied().fold(None, |a: Option<f64>, b| Some(a.map_or(b, |a| a.max(b)))).unwrap_or(250.0);
    let min = ladder_sizes.iter().copied().fold(None, |a: Option<f64>, b| Some(a.map_or(b, |a| a.min(b)))).unwrap_or(10.0);
    let hi = (max * 1.3).ln();
    let lo = (min * 0.8).ln();
    ((hi - size.max(0.1).ln()) / (hi - lo)).max(0.02).min(0.98)
}
