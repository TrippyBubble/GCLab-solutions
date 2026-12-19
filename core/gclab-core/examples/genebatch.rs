//! Gene finding on many records in one process, as a library user would call it. Usage:
//! genebatch <list> <outdir>, where each line of the list is `name  path  code` (tab-separated); settings may be
//! overridden with GCLAB_GF='{json}'. Writes <outdir>/<name>.tsv (the rows of genescan) and prints one line per
//! record with its time, then the total; the ready models are loaded once before the clock starts.
use gclab_core::genefinder::{find, ready_models, GeneFinderOutcome, GeneFinderSettings};
use gclab_core::seqio;
use std::path::Path;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let list = std::fs::read_to_string(&a[1]).expect("list");
    let out = Path::new(&a[2]);
    std::fs::create_dir_all(out).expect("outdir");
    let mut base = GeneFinderSettings::default();
    if let Ok(extra) = std::env::var("GCLAB_GF") {
        let mut v = serde_json::to_value(&base).expect("settings");
        let o: serde_json::Value = serde_json::from_str(&extra).expect("GCLAB_GF is not JSON");
        for (k, x) in o.as_object().expect("object") { if v.get(k).is_none() { panic!("unknown setting {k}"); } v[k] = x.clone(); }
        base = serde_json::from_value(v).expect("settings");
    }
    let t = Instant::now();
    let n = ready_models().len();
    eprintln!("models={} load_ms={:.1}", n, t.elapsed().as_secs_f64() * 1000.0);
    let mut records = vec![];
    for line in list.lines().filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let mut r = seqio::read(Path::new(f[1])).expect("read");
        r.features.clear();
        records.push((f[0].to_string(), r, f.get(2).and_then(|c| c.parse::<i64>().ok()).unwrap_or(11)));
    }
    let mut total = 0.0;
    for (name, r, code) in &records {
        let cfg = GeneFinderSettings { code: *code, ..base.clone() };
        let t = Instant::now();
        let o = find(r, &cfg);
        let ms = t.elapsed().as_secs_f64() * 1000.0;
        total += ms;
        let mut text = String::new();
        let info;
        if let GeneFinderOutcome::Predicted { prediction } = &o {
            for (tag, list) in [("gene", &prediction.genes), ("rejected", &prediction.rejected)] {
                for g in list {
                    let o = g.best.orf;
                    text.push_str(&format!("{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{}\n", tag, o.strand, o.start, o.end, g.best.score, g.best.coding, g.best.rbs, g.overlaps.join(",")));
                }
            }
            info = prediction.pretrained.as_ref().map_or("self".into(), |c| format!("{}\t{}\t{}", c.accession, c.value, c.tried));
        } else { info = "notEnoughData".into(); }
        std::fs::write(out.join(format!("{name}.tsv")), text).expect("write");
        println!("{}\t{}\t{:.3}\t{}", name, r.length(), ms, info);
    }
    eprintln!("total_ms={:.1}", total);
}
