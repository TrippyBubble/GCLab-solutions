//! Random sweep over overlap assemblies: linear chains and rings must come out as the fragments joined once.
use gclab_core::assembly::{self, AssemblyPart, DnaEnd};
use gclab_core::model::SeqRecord;
use gclab_core::thermo::TmConditions;

struct Rng(u64);
impl Rng { fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
    fn upto(&mut self, n: u64) -> u64 { self.next() % n } }

fn dna(r: &mut Rng, n: usize) -> String { (0..n).map(|_| b"ACGT"[r.upto(4) as usize] as char).collect() }

fn part(name: &str, s: &str) -> AssemblyPart {
    let mut rec = SeqRecord::default(); rec.name = name.into(); rec.bases = s.as_bytes().to_vec();
    AssemblyPart::new(name, &rec, DnaEnd::default(), DnaEnd::default(), None)
}

#[test]
fn random_overlap_assemblies() {
    let c = TmConditions::default();
    let mut r = Rng(0x12345678);
    let mut bad = 0;
    for case in 0..400 {
        let n = 2 + r.upto(3) as usize;                       // 2..4 fragments
        let bodies: Vec<String> = (0..n).map(|_| { let k = 60 + r.upto(200) as usize; dna(&mut r, k) }).collect();
        let ovs: Vec<String> = (0..n - 1).map(|_| { let k = 18 + r.upto(25) as usize; dna(&mut r, k) }).collect();
        let mut frags = vec![];
        for i in 0..n {
            let mut s = String::new();
            if i > 0 { s.push_str(&ovs[i - 1]); }
            s.push_str(&bodies[i]);
            if i < n - 1 { s.push_str(&ovs[i]); }
            frags.push(s);
        }
        let mut expected = String::new();
        for i in 0..n { if i > 0 { expected.push_str(&ovs[i - 1]); } expected.push_str(&bodies[i]); }
        let parts: Vec<AssemblyPart> = frags.iter().enumerate().map(|(i, s)| part(&format!("F{}", i + 1), s)).collect();
        let products = assembly::clone_by_overlap(&parts, 15, 80, &c);
        match products.iter().find(|p| !p.record.circular) {
            None => { println!("case {case}: no product, n={n}"); bad += 1; }
            Some(p) if p.record.string() != expected => {
                println!("case {case}: n={n} got {} expected {}", p.record.length(), expected.len());
                bad += 1;
            }
            _ => {}
        }
    }
    assert_eq!(bad, 0, "{bad} random cases wrong");
}

#[test]
fn random_circular_assemblies() {
    let c = TmConditions::default();
    let mut r = Rng(0xBEEF);
    let (mut none, mut wrong) = (0, 0);
    for case in 0..200 {
        let n = 2 + r.upto(3) as usize;
        let bodies: Vec<String> = (0..n).map(|_| { let k = 50 + r.upto(150) as usize; dna(&mut r, k) }).collect();
        let ovs: Vec<String> = (0..n).map(|_| { let k = 15 + r.upto(30) as usize; dna(&mut r, k) }).collect();
        // fragment i = ov[i-1] + body[i] + ov[i]   (ov[n-1] closes the ring)
        let frags: Vec<String> = (0..n).map(|i| format!("{}{}{}", ovs[(i + n - 1) % n], bodies[i], ovs[i])).collect();
        let expected: String = (0..n).map(|i| format!("{}{}", ovs[(i + n - 1) % n], bodies[i])).collect();
        let parts: Vec<AssemblyPart> = frags.iter().enumerate().map(|(i, s)| part(&format!("F{}", i + 1), s)).collect();
        let products = assembly::clone_by_overlap(&parts, 15, 80, &c);
        match products.iter().find(|p| p.record.circular) {
            None => { println!("case {case}: no ring (n={n}, products {})", products.len()); none += 1; }
            Some(p) => {
                let got = assembly::canonical(&p.record.bases, true);
                if got != assembly::canonical(expected.as_bytes(), true) {
                    println!("case {case}: ring {} bp, expected {}", p.record.length(), expected.len());
                    wrong += 1;
                }
            }
        }
    }
    assert_eq!((none, wrong), (0, 0), "no ring in {none} cases, wrong ring in {wrong}");
}
