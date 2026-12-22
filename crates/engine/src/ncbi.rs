//! A record from NCBI Nucleotide by its accession (E-utilities efetch, GenBank with the sequence), saved into
//! the project folder as the text NCBI sent, with all its references and comments.

use crate::CallError;
#[cfg(not(target_family = "wasm"))]
use crate::{core_err, files};
#[cfg(not(target_family = "wasm"))]
use gclab_core::seqio;
#[cfg(not(target_family = "wasm"))]
use serde_json::json;
use serde_json::Value;
#[cfg(not(target_family = "wasm"))]
use std::io::Read;
use std::path::Path;

#[cfg(not(target_family = "wasm"))]
const MAX_BYTES: u64 = 30_000_000;

/// L09137, NC_001416.1, MN908947: one to six letters, an optional underscore, digits, an optional version.
pub fn valid(accession: &str) -> bool {
    let b = accession.as_bytes();
    let letters = b.iter().take_while(|c| c.is_ascii_alphabetic()).count();
    if !(1..=6).contains(&letters) { return false; }
    let mut i = letters;
    if b.get(i) == Some(&b'_') { i += 1; }
    let digits = b[i..].iter().take_while(|c| c.is_ascii_digit()).count();
    if !(1..=12).contains(&digits) { return false; }
    i += digits;
    if i == b.len() { return true; }
    if b[i] != b'.' { return false; }
    let version = &b[i + 1..];
    !version.is_empty() && version.iter().all(|c| c.is_ascii_digit())
}

/// In a browser the page downloads the record and hands it over with `doc.importBytes`.
#[cfg(target_family = "wasm")]
pub fn fetch(_: &str, _: &Path) -> Result<Value, CallError> { Err(CallError::msg("NCBI is reached by the page in the web version")) }

#[cfg(not(target_family = "wasm"))]
pub fn fetch(accession: &str, folder: &Path) -> Result<Value, CallError> {
    let acc = accession.trim();
    if !valid(acc) { return Err(CallError::msg("A number such as L09137, NC_001416.1, MN908947")); }
    let url = format!("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text&tool=GCLab");
    let response = match ureq::get(&url).timeout(std::time::Duration::from_secs(120)).call() {
        Ok(r) => r,
        Err(ureq::Error::Status(_, _)) => return Err(CallError::msg("NCBI answered with an error — check the number")),
        Err(e) => return Err(CallError::msg(format!("NCBI is unavailable: {e}"))),
    };
    let mut data = Vec::new();
    response.into_reader().take(MAX_BYTES + 1).read_to_end(&mut data).map_err(|e| CallError::msg(format!("The download broke off: {e}")))?;
    if data.len() as u64 > MAX_BYTES { return Err(CallError::msg("The record is too large (over 30 MB)")); }
    if !data.starts_with(b"LOCUS") { return Err(CallError::msg("Record not found")); }
    let r = seqio::genbank::parse(&data).map_err(core_err)?;
    std::fs::create_dir_all(folder).map_err(|e| CallError::msg(format!("Could not create the folder: {e}")))?;
    let mut base = if r.accession.is_empty() { acc.to_string() } else { r.accession.clone() };
    if !r.definition.is_empty() {
        base.push(' ');
        base.extend(r.definition.chars().take(50));
    }
    let name = format!("{}.gb", base.replace(['/', '\\'], "-").replace(':', " ").trim());
    let dest = files::unique(folder, &name);
    std::fs::write(&dest, &data).map_err(|e| CallError::msg(format!("Could not save: {e}")))?;
    Ok(json!(dest))
}

#[cfg(test)]
mod tests {
    #[test]
    fn accession_shapes() {
        for ok in ["L09137", "NC_001416", "NC_001416.1", "MN908947", "U00096.3"] { assert!(super::valid(ok), "{ok}"); }
        for bad in ["", "123", "NC_", "NC_001416.", "ABCDEFG1", "L09137 x", "L0913&7", "../x"] { assert!(!super::valid(bad), "{bad}"); }
    }
}
