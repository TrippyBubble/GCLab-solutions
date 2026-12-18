# gclab-core

The computational core of GCLab, in Rust: sequences and their file formats (GenBank, FASTA, SnapGene `.dna`, EMBL,
GFF3, AB1), enzymes and restriction digests, host methylation, primers and thermodynamics, qPCR, CRISPR, open
reading frames and gene finding, protein properties, codon usage, assembly and mutagenesis, Sanger reads and
sequencing plans, annotation, clone comparison, pairwise and multiple alignment, sliding-window profiles, RNA and
DNA folding, and laboratory arithmetic.

One door for the application: `api::call(method, params)`, with positional arguments and both arguments and result
in JSON. The crate is self-contained: it has no path dependencies outside the workspace and reads no file from
outside `core/gclab-core`.

Where conventions differ between established programs, the core implements one by default and offers the other as
a mode, all of them listed in `src/policy.rs` — for example the Tm salt correction (Owczarzy 2004/2008 by default,
Primer3's SantaLucia 1998 as a mode, `tests/salt_modes.rs`) and degenerate codes in the dpal alignment (IUPAC
masks by default, libprimer3 behaviour as a mode, `tests/dpal_modes.rs`).

The sources of every parameter set and data file are listed in `../docs/THIRD-PARTY.md` and in the documentation of the
module that uses them.

Tests: `cargo test -p gclab-core`.
