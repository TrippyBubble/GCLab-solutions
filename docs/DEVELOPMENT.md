# GCLab for developers

GCLab is a desktop application for plasmid and sequence work: restriction analysis, primer and PCR design,
CRISPR guides, gene and protein analysis, in-silico assembly, Sanger read assembly and RNA folding. All
computation is done by a self-contained Rust core (`core/gclab-core`); the user interface (TypeScript/React in a
Tauri 2 window) only asks the core and draws the answer — no biology is computed in the interface.

- The version is set in `Cargo.toml` (`workspace.package.version`), `src-tauri/tauri.conf.json` and `package.json`.
  Mac builds of one version differ by build number (`CFBundleVersion`, `tools/build-mac.sh N`).
- Licence: GNU General Public License v3 or later (see [`LICENSE`](../LICENSE)), with one additional term under section 7(b):
  the author attribution must be preserved and shown in the program's "About" screen (see [`ADDITIONAL-TERMS.md`](../ADDITIONAL-TERMS.md)).
- Third-party data and published parameter sets: see [`THIRD-PARTY.md`](THIRD-PARTY.md).
- The user interface, code, comments and documentation are in English.
- How updates are built and signed: [`updates.md`](updates.md).

## Features

**Files and the project folder.** Working-folder tree, open by dialog (⌘O) or drag-and-drop, tabs, multi-record
files, new sequences, download from NCBI by accession, autosave to GenBank, export to FASTA, GenBank, SnapGene
`.dna`, EMBL and GFF3. Reading and writing are done by the core (`seqio`).

**Map and sequence.** Circular and linear views, features by type, single-cutter and user-selected enzymes, open
reading frames, a feature inspector, sequence editing with undo/redo, change of origin, reverse complement, motif
search (IUPAC, both strands) and map image export. Zooming adds detail rather than magnifying the same picture:
the ring grows while text and bands keep their size, then exact cut positions on both strands appear, then amino
acids inside CDS features, then the bases of both strands with the recognition sites shaded. Zoom keeps the top of
the ring; if something is selected, the ring first turns that place to the top. In a file with no annotation the
elements are found by the core (`annotation.annotate`).

**Restriction.** Sites, filters by number of cuts and by supplier, digests (`restriction.digest`) with a fragment
table and a gel diagram, buffer advice for double digests, and host methylation (Dam, Dcm, EcoKI). The enzyme
activity table for buffers can be filled in and edited inside the application (or read from CSV/JSON and written
back to CSV); the figures are validated by the core (`digestBuffers.parseJSON`). GCLab ships no manufacturer's
activity figures — the table starts empty.

**Primers and PCR.** Primer report (Tm, GC, hairpins, dimers, annealing sites), pair design for a selected region,
PCR product, mutagenesis (substitutions, insertions, deletions) and probe-based qPCR. Salt correction: Owczarzy
2004/2008 by default, with a Primer3-compatible mode. Each switch in the reaction conditions states which
calculation is in force.

**CRISPR.** Guide design for four nucleases, PAM and spacer, GC, hairpins, off-targets with mismatches in the
seed, and a guide written back onto the map as a feature.

**Genes and protein.** Open reading frames; bacterial gene prediction trained on the molecule itself (with an
explicit statement of what the scores are and are not); protein properties (mass, pI, charge, extinction
coefficient, GRAVY, composition, hydropathy profile); codon optimisation for an organism while avoiding
restriction sites.

**Assembly.** Restriction and ligation, Golden Gate, overlap assembly (Gibson), assembly primers, two-round
overlap PCR (SOE) and the choice of a cloning strategy by enzyme pair.

**Sequencing.** Sanger reads (`.ab1`): alignment to the molecule, discrepancies, chromatogram, a summary over all
reads with coverage and a Markdown report; and a sequencing plan — the primers that read the molecule end to end
on both strands.

**Analysis.** Annotation against a database of known elements, comparison with another sequence, laboratory
arithmetic (masses, ligation, dilutions, spectrophotometer), comparison of a series of clones against a reference,
multiple alignment with a guide tree, sliding-window profiles (GC, GC skew, cumulative skew, complexity, Tm), and
RNA/DNA folding (Turner 2004 / SantaLucia 2004) with suboptimal structures.

**Project search.** One query across every file in the project folder: an overview, a nucleotide or amino-acid
motif, primer annealing sites and the products of a primer pair.

## Layout

| Path | What |
|---|---|
| `core/gclab-core` | the computational core, in Rust and self-contained (see [`core/README.md`](../core/README.md)) |
| `crates/engine` | `call(method, params)`: the `app.*`, `doc.*`, `fs.*`, `search.*` methods; everything else goes to `gclab_core::api::call` |
| `crates/devserver` | the same interface in a browser: `npm run web` → http://127.0.0.1:4318 |
| `crates/mcp` | the Model Context Protocol server behind `GCLab --mcp`: the tools an AI assistant sees ([docs/mcp.md](mcp.md)) |
| `src-tauri` | the desktop window: one `rpc` command and the menu |
| `ui` | the interface (`ui/src`; `lib/api.ts` is the only door to the engine) and its Vite and TypeScript configs |
| `tools` | build scripts for macOS and Linux, update packaging |
| `docs` | this file, third-party data, updates |

## Build and test

Requirements: Rust 1.89 or newer, Node 22 or newer. A macOS application bundle additionally needs Xcode (the
icon is compiled with `actool`); a Windows installer is built by Tauri with NSIS; a Linux build needs the WebKitGTK
development packages (see `tools/build-linux.sh`).

```sh
npm install
npm run web                          # the interface in a browser (development server)
npm run app                          # the Tauri window (needs a desktop)
cargo test                           # the core and the engine
npm run typecheck && npm run test:ui # types and the interface helpers
tools/build-mac.sh 1                 # dist/GCLab.app, build 1 (on macOS)
NOTARIZE=1 tools/build-mac.sh 1      # the same, notarized and stapled
tools/build-linux.sh                 # AppImage and .deb (on Linux)
```

`cargo test -p gclab-core` runs the core's own suite, which includes the comparisons against reference
implementations described in [`THIRD-PARTY.md`](THIRD-PARTY.md) and in the module documentation.

## Accuracy

The core is written from the published models; where a convention differs between well-known programs, GCLab
implements one of them by default and offers the other as a mode (see `core/gclab-core/src/policy.rs`). Values
have been compared against Primer3 (oligo Tm, ΔG, dpal), Biopython (GenBank parsing and writing, restriction
sites), ViennaRNA (RNA folding) and published measurement sets; the module documentation states, per algorithm,
what was compared, on how much data, and what was not verified.

## Citing

If GCLab is useful in your work, please cite it — see [`CITATION.cff`](../CITATION.cff) for the current release and its DOI.

## Licence

Copyright (C) 2026 Kirill Kutiavin.

GCLab is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later
version. It is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
details — a copy is in [`LICENSE`](../LICENSE), and the text is at <https://www.gnu.org/licenses/>.

One additional term applies under section 7(b) of the licence: the author attribution must be preserved and
displayed in the legal notices shown by the program. It is stated in [`ADDITIONAL-TERMS.md`](../ADDITIONAL-TERMS.md).
