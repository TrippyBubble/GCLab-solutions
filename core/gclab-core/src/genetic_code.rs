//! NCBI genetic codes: translation, start and stop codons.

use crate::model::dna;
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct GeneticCode {
    pub id: i64,
    pub name: String,
    /// 64 amino acids in NCBI order: bases 1, 2 and 3 running through TCAG.
    #[serde(with = "crate::json::ascii")]
    pub aa: Vec<u8>,
    /// «M» — a start codon, «*» — a stop, «-» — neither.
    #[serde(with = "crate::json::ascii")]
    pub starts: Vec<u8>,
}

#[derive(Deserialize)]
struct Raw { id: i64, #[serde(default)] name: String, aa: String, start: String }

impl GeneticCode {
    pub fn all() -> &'static [GeneticCode] {
        static ALL: OnceLock<Vec<GeneticCode>> = OnceLock::new();
        ALL.get_or_init(|| {
            let raw: Vec<Raw> = serde_json::from_str(include_str!("../data/genetic_codes.json")).unwrap_or_default();
            let v: Vec<GeneticCode> = raw.into_iter().map(|r| GeneticCode { id: r.id, name: r.name, aa: r.aa.into_bytes(), starts: r.start.into_bytes() }).collect();
            if v.is_empty() { vec![Self::standard_fallback()] } else { v }
        })
    }

    pub fn standard_fallback() -> GeneticCode {
        GeneticCode { id: 1, name: "Standard".into(),
            aa: b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG".to_vec(),
            starts: b"---M------**--*----M---------------M----------------------------".to_vec() }
    }

    pub fn standard() -> &'static GeneticCode { Self::with(1) }

    pub fn with(id: i64) -> &'static GeneticCode {
        let all = Self::all();
        all.iter().find(|c| c.id == id).or_else(|| all.iter().find(|c| c.id == 1)).unwrap_or(&all[0])
    }

    /// The index of a base in TCAG order (T and U — 0, C — 1, A — 2, G — 3); through a table, without branches.
    const TCAG: [u8; 256] = {
        let mut t = [4u8; 256];
        t[84] = 0; t[85] = 0; t[67] = 1; t[65] = 2; t[71] = 3;
        t
    };
    #[inline(always)]
    fn index(b: u8) -> Option<usize> { let v = Self::TCAG[b as usize]; if v < 4 { Some(v as usize) } else { None } }

    fn expand(b: u8) -> impl Iterator<Item = usize> {
        let m = dna::iupac_mask()[b as usize];
        [(8u8, 0usize), (2, 1), (1, 2), (4, 3)].into_iter().filter(move |p| m & p.0 != 0).map(|p| p.1)
    }

    /// The amino acid of a codon; with degenerate bases it is given when every variant yields the same one, otherwise X.
    #[inline]
    pub fn translate_codon(&self, c0: u8, c1: u8, c2: u8) -> u8 {
        let (a, b, c) = (Self::TCAG[c0 as usize], Self::TCAG[c1 as usize], Self::TCAG[c2 as usize]);
        if a | b | c < 4 { return self.aa[(a as usize) * 16 + (b as usize) * 4 + c as usize]; }
        if let (Some(a), Some(b), Some(c)) = (Self::index(c0), Self::index(c1), Self::index(c2)) { return self.aa[a * 16 + b * 4 + c]; }
        let mut result: Option<u8> = None;
        for x in Self::expand(c0) { for y in Self::expand(c1) { for z in Self::expand(c2) {
            let r = self.aa[x * 16 + y * 4 + z];
            match result { None => result = Some(r), Some(p) if p != r => return b'X', _ => {} }
        } } }
        result.unwrap_or(b'X')
    }

    pub fn is_stop(&self, c0: u8, c1: u8, c2: u8) -> bool { self.translate_codon(c0, c1, c2) == b'*' }

    /// (start, alternative). The main start is ATG.
    pub fn start_kind(&self, c0: u8, c1: u8, c2: u8) -> (bool, bool) {
        match (Self::index(c0), Self::index(c1), Self::index(c2)) {
            (Some(a), Some(b), Some(c)) => {
                if self.starts[a * 16 + b * 4 + c] != b'M' { return (false, false); }
                (true, !(c0 == 65 && c1 == 84 && c2 == 71))
            }
            _ => (false, false),
        }
    }

    /// Translation from frame 0; `to_stop` — up to the first stop codon.
    pub fn translate(&self, s: &[u8], to_stop: bool) -> String {
        let mut out = Vec::with_capacity(s.len() / 3);
        for c in s.chunks_exact(3) {
            let amino = self.translate_codon(c[0], c[1], c[2]);
            if to_stop && amino == b'*' { break; }
            out.push(amino);
        }
        String::from_utf8_lossy(&out).into_owned()
    }
}
