//! A fast hash for the internal maps with integer keys (the FxHash scheme from rustc: rotate, xor, multiply).
//! The standard library's SipHash protects against key guessing, but in the hot loops (the word index of the annotation,
//! the extended diagonals of the protein search) it cost most of the time. The iteration order of such maps is never
//! used anywhere, so changing the hash does not change the answers.

use std::hash::{BuildHasherDefault, Hasher};

#[derive(Default, Clone, Copy)]
pub struct Fx(u64);

const K: u64 = 0xf135_7aea_2e62_a9c5;

impl Fx {
    #[inline]
    fn add(&mut self, v: u64) { self.0 = (self.0.rotate_left(26) ^ v).wrapping_mul(K); }
}

impl Hasher for Fx {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut chunks = bytes.chunks_exact(8);
        for c in &mut chunks { self.add(u64::from_le_bytes(c.try_into().unwrap())); }
        let rest = chunks.remainder();
        if !rest.is_empty() {
            let mut b = [0u8; 8];
            b[..rest.len()].copy_from_slice(rest);
            self.add(u64::from_le_bytes(b) ^ ((rest.len() as u64) << 56));
        }
    }
    #[inline] fn write_u8(&mut self, i: u8) { self.add(i as u64); }
    #[inline] fn write_u16(&mut self, i: u16) { self.add(i as u64); }
    #[inline] fn write_u32(&mut self, i: u32) { self.add(i as u64); }
    #[inline] fn write_u64(&mut self, i: u64) { self.add(i); }
    #[inline] fn write_usize(&mut self, i: usize) { self.add(i as u64); }
    #[inline] fn write_i32(&mut self, i: i32) { self.add(i as u32 as u64); }
    #[inline] fn write_i64(&mut self, i: i64) { self.add(i as u64); }
    // The high bits of the product are mixed better than the low ones; hashbrown takes the low bits for the bucket and the high ones for the tag.
    #[inline] fn finish(&self) -> u64 { self.0.rotate_left(20) }
}

pub type FxBuild = BuildHasherDefault<Fx>;
pub type FxHashMap<K, V> = std::collections::HashMap<K, V, FxBuild>;
