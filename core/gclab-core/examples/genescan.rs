//! Gene finding on one record with a chosen coding-model order. Prints TSV: strand, start, end, score, coding, rbs.
//! Usage: genescan <file> [maxOrder] [minObs] [minLength] [code] [passes] [lengthPrior] [interpolate] [components]
//!                 [minScore] [chain] [junction] [startWeight]; a missing argument or "-" keeps the library default.
use gclab_core::genefinder::{find, GeneFinderOutcome, GeneFinderSettings};
use gclab_core::seqio;
use std::path::Path;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let path = a.get(1).expect("file");
    let mut record = seqio::read(Path::new(path)).expect("read");
    record.features.clear();
    // Every argument that is missing or "-" keeps the library default.
    let arg = |i: usize| a.get(i).filter(|s| s.as_str() != "-");
    let mut cfg = GeneFinderSettings::default();
    if let Some(c) = arg(2) { cfg.max_order = c.parse().expect("maxOrder"); }
    if let Some(c) = arg(3) { cfg.min_observations_per_context = c.parse().expect("minObs"); }
    if let Some(c) = arg(4) { cfg.min_length = c.parse().expect("minLength"); }
    if let Some(c) = arg(5) { cfg.code = c.parse().expect("code"); }
    if let Some(c) = arg(6) { cfg.passes = c.parse().expect("passes"); }
    if let Some(c) = arg(7) { cfg.length_prior = c.parse().expect("lengthPrior"); }
    if let Some(c) = arg(8) { cfg.interpolate = c == "1"; }
    if let Some(c) = arg(9) { cfg.components = c.parse().expect("components"); }
    if let Some(c) = arg(10) { cfg.min_score = c.parse().expect("minScore"); }
    if let Some(c) = arg(11) { cfg.chain = c == "1"; }
    if let Some(c) = arg(12) { cfg.junction = c.parse().expect("junction"); }
    if let Some(c) = arg(13) { cfg.start_weight = c.parse().expect("startWeight"); }
    // GCLAB_GF='{"tailOverlap": 200}' overrides any setting by its JSON name, after the arguments.
    if let Ok(extra) = std::env::var("GCLAB_GF") {
        let mut v = serde_json::to_value(&cfg).expect("settings");
        let o: serde_json::Value = serde_json::from_str(&extra).expect("GCLAB_GF is not JSON");
        for (k, x) in o.as_object().expect("GCLAB_GF must be an object") {
            if v.get(k).is_none() { panic!("unknown setting {k}"); }
            v[k] = x.clone();
        }
        cfg = serde_json::from_value(v).expect("settings");
    }
    let t = Instant::now();
    let out = find(&record, &cfg);
    let ms = t.elapsed().as_secs_f64() * 1000.0;
    match out {
        GeneFinderOutcome::NotEnoughData { shortfall } => {
            eprintln!("notEnoughData bases={} required={}", shortfall.training_bases, shortfall.required_bases);
        }
        GeneFinderOutcome::Predicted { prediction } => {
            let bad = prediction.genes.iter().chain(prediction.rejected.iter()).filter(|g| !g.best.score.is_finite()).count();
            if bad > 0 { eprintln!("WARNING non-finite scores: {}", bad); }
            eprintln!("order={} trainingBases={} trainingORFs={} genes={} rejected={} ms={:.1}{}",
                prediction.model.order, prediction.model.training_bases, prediction.model.training_orfs.len(),
                prediction.genes.len(), prediction.rejected.len(), ms,
                prediction.pretrained.as_ref().map_or(String::new(), |c| format!(" pretrained={} gc={} value={:.2} tried={}", c.accession, c.gc, c.value, c.tried)));
            for (tag, list) in [("gene", &prediction.genes), ("rejected", &prediction.rejected)] {
                for g in list {
                    let o = g.best.orf;
                    println!("{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{}", tag, o.strand, o.start, o.end, g.best.score, g.best.coding, g.best.rbs, g.overlaps.join(","));
                }
            }
        }
    }
}
