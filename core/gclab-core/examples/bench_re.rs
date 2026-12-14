use std::time::Instant;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let data = std::fs::read(&p).unwrap();
    let r = gclab_core::seqio::read_bytes(&data, "gbk", "x").unwrap();
    let e = &gclab_core::enzymes::db().enzymes;
    let t = Instant::now();
    let a = gclab_core::enzymes::analyze(&r, e);
    let t1 = t.elapsed();
    let t = Instant::now();
    let j = gclab_core::json::to_vec(&a).unwrap();
    let t2 = t.elapsed();
    let n: usize = a.iter().map(|s| s.sites.len()).sum();
    println!("len {} analyze {:?} json {:?} {} bytes, {} sites", r.bases.len(), t1, t2, j.len(), n);
}
