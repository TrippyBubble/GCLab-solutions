use std::time::Instant;
fn main() {
    let mut s = Vec::new();
    let mut x: u64 = 1;
    for _ in 0..1000 { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); s.push(b"ACGU"[(x >> 33) as usize % 4]); }
    let p = gclab_core::rnafold::turner2004();
    let o = gclab_core::rnafold::Options::default();
    for n in [100usize, 400, 1000] {
        let t = Instant::now();
        let _ = gclab_core::rnafold::fold(&s[..n], p, &o, &mut |_| true);
        println!("{n}: {:?}", t.elapsed());
    }
    let t = Instant::now(); let c = p.clone(); println!("clone {:?} {}", t.elapsed(), c.stack.len());
}
