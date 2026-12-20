# Changelog

Every GCLab release, newest first. The installers of each version are on its
[release page](https://github.com/TrippyBubble/GCLab-solutions/releases).

## 1.0.3 — 2026-12-20

- **Enzyme sets.** Keep several named sets of enzymes and switch between them. A set is edited by ticking enzymes in a
  searchable list, no typing. On Restriction → Sites, “Save as set…” keeps the enzymes checked now as a set of
  their own, and every set appears in the map's list of sites.
- **Clearer ring maps.** When many sites crowd one place, the labels shrink, the rarest cutters are kept, and a note
  says how many are hidden until you zoom in. Names at the map edge are shortened instead of cut off.
- **A steady feature panel.** Picking a feature no longer makes the list beside the map jump.
- **Annotation modes explained.** Settings → Annotation shows the measured speed and the hits each protein-search
  mode misses, next to the exact reference.
- **Smaller fixes.** Overlap assembly is named “Gibson / overlaps”, reaction settings that do not apply can no
  longer be changed, Settings shows a dot until first opened, and the update button no longer shifts the side rail.

## 1.0.2 — 2026-12-19

- **Works with an AI assistant.** An assistant app such as Cursor, VS Code or Codex can open your files, annotate,
  digest and design primers through GCLab; see [the README](README.md#work-with-it-from-an-ai-assistant).
- **Builds for more computers.** The Mac app now runs on Intel Macs as well as Apple silicon, and there are new
  Windows on ARM and Linux ARM64 versions.
- **Better gene finding.** 50 ready-made models trained on reference genomes. In the default Auto mode a molecule
  under 100 kb, such as a plasmid, is scored with them, and a longer one with a model trained on itself.
- **A larger element library.** Automatic annotation now knows 2,929 elements instead of 924, and finds the same
  elements wherever a circular molecule starts and on either strand. The protein search behind it has three
  speeds in the settings: balanced (default), fast and exact.
- **Primers and Tm.** Melting temperature uses the SantaLucia & Hicks 2004 table by default; the “As Primer3”
  setting switches to Primer3's table and salt correction together.
- **Reading frames** that run to the end of a sequence without a stop codon are marked as such.
- **Tidier settings**, split into sections, and window corners that match macOS.

## 1.0.1 — 2026-12-18

- **English interface.**
- **Linux build** as an AppImage (updates itself) and a .deb package.
- **In-app updates** and a bug report button.
- **Assembly from your own primers.**
- Bug fixes.

## 1.0.0 — 2026-12-14

First public release: a plasmid and sequence workbench with a Rust computational core, for macOS (Apple silicon)
and Windows x64.
