# Contributing to GCLab

Thank you for your interest in GCLab. Issues and pull requests are welcome.

## Building and testing

Requirements: Rust 1.89 or newer and Node 22 or newer. See [docs/DEVELOPMENT.md](../docs/DEVELOPMENT.md) for the
layout of the code and the platform builds.

```sh
npm install
cargo test                           # the core and the engine
npm run typecheck && npm run test:ui # types and the interface helpers
npm run web                          # the interface in a browser, for a manual check
```

Please make sure `cargo test`, `npm run typecheck` and `npm run test:ui` pass before opening a pull request.

## What a change should look like

- **No biology in TypeScript.** Melting temperatures, sites, digests, designs and alignments are computed by the
  core and reach the interface through `gclab_core::api::call`. A calculation added to the interface will be asked
  to move into the core.
- **Numbers need a source.** Any constant that comes from the literature must carry a comment with the paper,
  table and value; any claim about accuracy or speed must say what was measured, on how much data, and what was
  not checked. Parameter data taken from an external source must also be entered in `docs/THIRD-PARTY.md`.
- **Behaviour changes need a test.** The core's suite lives in `core/gclab-core/tests` and in the modules
  themselves; a fix should come with the case that used to fail.
- **Conventions that differ between established programs** (Primer3, Biopython, EMBOSS, ViennaRNA) are not decided
  silently: add a switch in `core/gclab-core/src/policy.rs` with both behaviours documented.
- Code, comments, documentation, commit messages and the user interface are written in English.

## Licensing of contributions

GCLab is released under the GNU General Public License v3 or later, with the attribution term of
`ADDITIONAL-TERMS.md`, and the copyright in the project is held by
its author so that the project can also be offered under other terms (for example, as a commercially licensed
edition). To keep that possible, a contribution is accepted on these terms: by submitting a pull request you
confirm that the work is yours to license, you license it under GPL-3.0-or-later, and you grant the project's
copyright holder a perpetual, worldwide, non-exclusive, royalty-free right to use, modify and sublicense your
contribution, including as part of a release under other licence terms.

If you would rather not grant that, please open an issue describing the change instead of sending code, and it can
be implemented independently.
