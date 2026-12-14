use std::time::Instant;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let data = std::fs::read(&p).unwrap();
    let t = Instant::now();
    let r = gclab_core::seqio::read_all_bytes(&data, "gbk", "x").unwrap();
    let t1 = t.elapsed();
    let t = Instant::now();
    let j = gclab_core::json::to_vec(&r).unwrap();
    let t2 = t.elapsed();
    let feats: usize = r.iter().map(|x| x.features.len()).sum();
    println!("parse {:?} json {:?} ({} bytes, {} records, {} features)", t1, t2, j.len(), r.len(), feats);
}
