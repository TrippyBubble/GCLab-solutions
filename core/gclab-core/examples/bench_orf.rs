use std::time::Instant;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let data = std::fs::read(&p).unwrap();
    let r = gclab_core::seqio::read_bytes(&data, "gbk", "x").unwrap();
    let cfg = gclab_core::orf::OrfSettings::default();
    let t = Instant::now();
    for _ in 0..10 { let _ = gclab_core::orf::find(&r, &cfg); }
    println!("orf {:?}", t.elapsed() / 10);
    let n = r.bases.iter().filter(|&&b| !b"ACGT".contains(&b)).count();
    let t = Instant::now();
    for _ in 0..10 { let _ = gclab_core::model::dna::reverse_complement(&r.bases); }
    println!("revcomp {:?}, non-ACGT {}", t.elapsed() / 10, n);
    let mut lin = r.clone(); lin.circular = false;
    let t = Instant::now();
    for _ in 0..10 { let _ = gclab_core::orf::find(&lin, &cfg); }
    println!("orf linear {:?} circular={}", t.elapsed() / 10, r.circular);
    let enc = gclab_core::model::codec::encode(&r);
    let t = Instant::now();
    for _ in 0..10 { let _ = gclab_core::model::codec::decode(&enc); }
    println!("codec decode {:?} ({} bytes, {} features)", t.elapsed() / 10, enc.len(), r.features.len());
}
#[allow(dead_code)]
fn x() {}
