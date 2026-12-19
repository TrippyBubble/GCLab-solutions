//! GCLab — the computational core: sequences and their formats, enzymes and restriction digests, primers and
//! thermodynamics, RNA folding, alignments, gene finding, CRISPR, qPCR and other laboratory calculations.
//! Copyright (C) 2026 Kirill Kutiavin. Licensed under the GNU General Public License v3 or later, with the
//! attribution term stated in ADDITIONAL-TERMS.md.
//!
//! The external entry point is `api::call`: a method by name, with the arguments and the result in JSON. Everything
//! outside the core — the engine, the desktop window, the development server — goes through it.

pub mod json;
pub mod lenient;
pub mod policy;
pub mod bin;
pub mod text;
pub mod model;
pub mod genetic_code;
pub mod seqio;
pub mod seqio_formats;
pub mod snapgene_write;
pub mod par;
pub mod fasthash;
pub mod enzymes;
pub mod orf;
pub mod motif;
pub mod num;
pub mod thermo;
pub mod fold_params;
pub mod fold;
pub mod primers;
pub mod rnafold_tables;
pub mod rnafold;
pub mod msa_structure;
pub mod rnapf;
pub mod progress;
pub mod annotation;
pub mod homology;
pub mod msa;
pub mod msa_consistency;
pub mod repeats;
pub mod genefinder;
pub mod assembly;
pub mod sanger;
pub mod consensus;
pub mod gel;
pub mod handles;
pub mod crispr;
pub mod qpcr;
pub mod overlap_pcr;
pub mod codon;
pub mod protein;
pub mod methylation;
pub mod digest_buffers;
pub mod cloning_strategy;
pub mod mutagenesis;
pub mod clone_compare;
pub mod sequencing_plan;
pub mod profiles;
pub mod api;

pub use model::{dna, SeqFeature, SeqQualifier, SeqRecord, SeqSegment};

/// A core error. `domain` and `value` are the error's type and case in the form the bridge encodes them in (enumerations
/// with a payload: {"case": {"_0": value}}), so that the application can restore its own error; `message` is the text
/// for a human.
#[derive(Debug, Clone, PartialEq)]
pub struct Error {
    pub domain: String,
    pub value: serde_json::Value,
    pub message: String,
}

impl Error {
    pub fn typed(domain: &str, value: serde_json::Value, message: &str) -> Self {
        Error { domain: domain.to_string(), value, message: message.to_string() }
    }
    pub fn msg(message: &str) -> Self { Error { domain: String::new(), value: serde_json::Value::Null, message: message.to_string() } }
    pub fn io(message: &str) -> Self { Error { domain: "IO".into(), value: serde_json::Value::Null, message: message.to_string() } }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { f.write_str(&self.message) }
}
impl std::error::Error for Error {}
