//! Trains the ready gene models (§4.25) and writes them as `data/gene_models.json`.
//! Usage: genemodel <list.tsv> <out.json>, where each line of the list is
//! `index  accession  name  code  topology  fasta-path` (tab-separated). Weights are written rounded to 1e-4 bit,
//! base counts as whole numbers.
use gclab_core::genefinder::{learn, GeneFinderSettings, GenomeModel};
use gclab_core::seqio;
use std::path::Path;

fn round(v: &[f64], digits: i32) -> Vec<f64> {
    let k = 10f64.powi(digits);
    v.iter().map(|x| { let r = (x * k).round() / k; if r == 0.0 { 0.0 } else { r } }).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let list = std::fs::read_to_string(&a[1]).expect("list");
    let mut models: Vec<GenomeModel> = vec![];
    for line in list.lines().filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let (accession, name, code, topology, path) = (f[1], f[2], f[3].parse::<i64>().expect("code"), f[4], f[5]);
        let mut record = seqio::read(Path::new(path)).expect("read");
        record.features.clear();
        record.circular = topology == "circular";
        let cfg = GeneFinderSettings { code, ..GeneFinderSettings::default() };
        let t = std::time::Instant::now();
        match learn(&record, &cfg, name, accession) {
            Some(mut g) => {
                g.gc = (g.gc * 1e4).round() / 1e4;
                g.markov = round(&g.markov, 4);
                g.dicodon = round(&g.dicodon, 4);
                g.start_codon = round(&g.start_codon, 4);
                g.site = round(&g.site, 4);
                g.length_prior = round(&g.length_prior, 4);
                g.junction = round(&g.junction, 4);
                eprintln!("{}\t{}\tgc={:.4}\torder={}\t{:.1} s", accession, name, g.gc, g.order, t.elapsed().as_secs_f64());
                models.push(g);
            }
            None => eprintln!("{}\t{}\tNOT TRAINED", accession, name),
        }
    }
    models.sort_by(|x, y| x.gc.total_cmp(&y.gc).then_with(|| x.name.cmp(&y.name)));
    // One model per line keeps the file readable and its diffs small.
    let mut out = String::from("{\"models\": [\n");
    for (i, g) in models.iter().enumerate() {
        out.push_str(&serde_json::to_string(g).expect("json"));
        out.push_str(if i + 1 < models.len() { ",\n" } else { "\n" });
    }
    out.push_str("]}\n");
    std::fs::write(&a[2], out).expect("write");
}
