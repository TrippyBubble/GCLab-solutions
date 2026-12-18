# Third-party data, parameters and references

GCLab's own source code is licensed under the GNU General Public License v3 or later. The code was written from
published models and formats; no source code of another program was copied into it. This file lists the data files
and published parameter sets that GCLab ships or relies on, so that every number in the application can be traced
to its origin.

## Data files shipped with the core (`core/gclab-core/data/`)

### `enzymes.json` — restriction enzymes (REBASE, version 610; 587 enzymes, 13 suppliers)

Recognition sites, cut positions and supplier lists come from REBASE, the Restriction Enzyme Database of New
England Biolabs, in the Bairoch format.

> Roberts R.J., Vincze T., Posfai J., Macelis D. REBASE: a database for DNA restriction and modification: enzymes,
> genes and genomes. *Nucleic Acids Research* (2023) 51:D629–D630. doi:10.1093/nar/gkac975

REBASE asks that any work using REBASE information cite the latest review (the one above). REBASE is distributed
free of charge; its pages state that New England Biolabs' general terms of use otherwise apply, and those terms
restrict redistribution of material taken from NEB's sites. Anyone redistributing GCLab together with
`enzymes.json`, or building a product on it, should confirm with REBASE (rebadmin@neb.com) that redistribution of
the derived file is acceptable for their use.

### `methylation.json` — sensitivity to Dam, Dcm and EcoKI methylation (197 enzymes)

Built from the REBASE methylation sensitivity tables; cite the REBASE review above. The methylase recognition
motifs themselves are from the primary literature: Marinus & Morris 1973, May & Hattman 1975, Kelleher et al.
1991, Dryden et al. 2001.

### `elements.json` — known sequence elements for automatic annotation (2,929 elements)

Compiled from annotated GenBank records of vectors, from the reference records of the viruses that vectors are
built from, and from RefSeq plasmid records. All of these are in the public domain; GCLab keeps the element name,
type and sequence, and for the entries added in December 2026 the accessions or reference coordinates they came
from. The method, the sources and the licences are set out in `core/gclab-core/data/ELEMENTS-SOURCES.md`.

### `genetic_codes.json` — the NCBI genetic code tables (27 codes)

From the NCBI taxonomy genetic code table (`gc.prt`). NCBI data are in the public domain.

### `codon_usage.json` — codon usage frequencies

From the Codon Usage Tabulated from GenBank (CUTG) data of the Kazusa DNA Research Institute.

> Nakamura Y., Gojobori T., Ikemura T. Codon usage tabulated from international DNA sequence databases: status for
> the year 2000. *Nucleic Acids Research* (2000) 28:292.

The codon adaptation index follows Sharp P.M., Li W.-H. *Nucleic Acids Research* (1987) 15:1281.

### `demo_pUC19.gb`, `demo_pBR322.gb` — demonstration molecules

GenBank records of two standard plasmids (public domain).

## Published parameter sets compiled into the core

### Oligonucleotide thermodynamics (`src/thermo.rs`, `src/fold.rs`, `src/fold_params.rs`)

Nearest-neighbour parameters and salt corrections from: SantaLucia 1998 (*PNAS* 95:1460); SantaLucia & Hicks 2004
(*Annu. Rev. Biophys. Biomol. Struct.* 33:415); Breslauer et al. 1986 (*PNAS* 83:3746); Owczarzy et al. 2004
(*Biochemistry* 43:3537) and 2008 (*Biochemistry* 47:5336); von Ahsen et al. 2001 (*Clin. Chem.* 47:1956);
Huguet et al. 2017 (*Nucleic Acids Research* 45:12921); Rissone et al. 2025 (*Nat. Commun.* 16:2688).

Terminal-mismatch and special-loop (triloop, tetraloop) parameters, and the mismatch enthalpies, were not printed
in SantaLucia & Hicks 2004; GCLab takes them from the SantaLucia laboratory parameter set as distributed with
Primer3 in its `primer3_config` directory (Primer3 is licensed GPL-2.0-or-later, which permits use under GPL-3.0).
One entry of that set is corrected in `fold_params.rs`, and the correction is documented there.

Primer3 itself — © Whitehead Institute for Biomedical Research, S. Rozen, A. Untergasser, H. Skaletsky — is the
reference against which GCLab's Tm, ΔG and dpal alignment scores were checked. No Primer3 code is included.

### RNA and DNA secondary structure (`src/rnafold.rs`, `src/rnafold_tables.rs`)

Algorithm: Zuker & Stiegler 1981 (*Nucleic Acids Research* 9:133); suboptimal structures: Wuchty et al. 1999
(*Biopolymers* 49:145); loop model: Mathews et al. 1999 (*J. Mol. Biol.* 288:911) and 2004 (*PNAS* 101:7287).

The Turner 2004 RNA parameters compiled into `rnafold_tables.rs` are the published values of the Nearest Neighbor
Database (NNDB) of the Turner and Mathews laboratories; every value was checked against the parameter tables
published there.

> Turner D.H., Mathews D.H. NNDB: the nearest neighbor parameter database for predicting stability of nucleic acid
> secondary structure. *Nucleic Acids Research* (2010) 38:D280–D282. doi:10.1093/nar/gkp892

DNA folding uses the SantaLucia & Hicks 2004 tables already present in the core. GCLab's folding model omits
coaxial stacking and several corrections of other implementations; the omissions are listed in the parameter set's
own `caveats` field and shown in the application.

### Gene finding (`src/genefinder.rs`)

Shine & Dalgarno 1974 (*PNAS* 71:1342) for the ribosome binding site; the self-training coding-potential scheme
follows Glimmer (Salzberg et al. 1998, *Nucleic Acids Research* 26:544; Delcher et al. 2007, *Bioinformatics*
23:673), with a fixed-order periodic Markov model instead of Glimmer's interpolation; start selection follows the
scheme of Prodigal (Hyatt et al. 2010, *BMC Bioinformatics* 11:119). The file states exactly which parts of those
methods are and are not implemented.

### Alignment and multiple alignment (`src/homology.rs`, `src/msa.rs`, `src/msa_consistency.rs`)

Smith & Waterman 1981; Gotoh 1982; Hirschberg 1975; Myers & Miller 1988; Farrar 2007; progressive alignment after
Feng & Doolittle 1987 and Saitou & Nei 1987 (in the formulation of Studier & Keppler 1988), with ClustalW-style
weights and profiles (Thompson et al. 1994). BLOSUM62 is the published matrix (Henikoff & Henikoff 1992).

### File formats

GenBank and the Feature Table specification (NCBI), FASTA, EMBL, GFF3 (Sequence Ontology), AB1 (Applied
Biosystems). The SnapGene `.dna` format is read and written according to the published description of the format
used by Biopython's `SnapGeneIO`; no Biopython code is included. Biopython and EMBOSS were used as reference
implementations for cross-checks, and the conventions where GCLab can follow either are selectable in
`src/policy.rs`.

## Runtime dependencies

The Rust dependencies (`serde`, `serde_json`, `quick-xml`, `uuid`, `memchr`, `base64`, `ureq`, `tiny_http`,
`tauri`, `tauri-plugin-dialog`) and the JavaScript dependencies (`react`, `react-dom`, `lucide-react`, `vite`,
`typescript`, `@tauri-apps/*`) are used unmodified under their own licences (MIT or Apache-2.0).

## Marks

The Model Context Protocol mark used in the interface (`ui/src/components/mcp.tsx`) and in the README image
(`.github/readme/mcp.png`) is the icon published by [Simple Icons](https://simpleicons.org), whose icon files are
released under CC0 1.0. It marks compatibility with the protocol and implies no endorsement.
