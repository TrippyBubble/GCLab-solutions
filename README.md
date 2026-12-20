<p align="center">
  <img src=".github/readme/banner.png" alt="GCLab: plasmid maps, restriction, primers, CRISPR and cloning in one free desktop app" width="100%">
</p>

<p align="center">
  <b>GCLab</b> is a free desktop app for everyday DNA work in the lab:<br>
  open a plasmid, see its map, cut it with enzymes, design primers and guides, plan a cloning.
</p>

<p align="center">
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-mac.dmg"><img src=".github/readme/btn-mac.png" alt="Download for macOS" width="270"></a>
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-windows-setup.exe"><img src=".github/readme/btn-win.png" alt="Download for Windows" width="270"></a>
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux.AppImage"><img src=".github/readme/btn-linux.png" alt="Download for Linux" width="270"></a>
</p>

<p align="center"><sub>
  Other processors:
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-windows-arm64-setup.exe">Windows on ARM</a> ·
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux-arm64.AppImage">Linux ARM64 AppImage</a> ·
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux-arm64.deb">Linux ARM64 .deb</a> ·
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux.deb">Linux x86-64 .deb</a>
</sub></p>

<p align="center">
  <a href="#whats-new-in-102">What's new</a> ·
  <a href="https://github.com/TrippyBubble/GCLab-solutions/releases">All versions</a> ·
  <a href="#install-in-three-steps">How to install</a> ·
  <a href="#help-and-feedback">Report a problem</a> ·
  <a href="#questions">Questions</a>
</p>

<p align="center"><sub>GCLab is developed and tested on macOS first. The Windows and Linux versions get less testing, so they may have bugs and rough edges in the interface: please <a href="#help-and-feedback">tell us</a> if you meet one.</sub></p>

<p align="center"><sub>Mac: one app for Apple silicon and Intel, macOS 13 or later. Windows: 10 or 11, x64 or ARM64. Linux: x86-64 or ARM64, AppImage or .deb.</sub></p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25375704"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25375704.svg" alt="DOI"></a>
  <a href="https://orcid.org/0009-0002-7807-4619"><img src="https://img.shields.io/badge/ORCID-0009--0002--7807--4619-A6CE39?logo=orcid&logoColor=white" alt="ORCID"></a>
  <a href="https://pypi.org/project/gclab/"><img src="https://img.shields.io/pypi/v/gclab?label=PyPI&logo=pypi&logoColor=white&color=2E5BFF" alt="PyPI"></a>
</p>

## What you can do

<table>
  <tr>
    <td width="50%" valign="top">
      <h3>Plasmid maps</h3>
      Circular and linear maps with genes, promoters and enzyme sites. Zoom in and the map shows more:
      exact cut positions, then amino acids, then the bases of both strands. Files without annotation get
      their known elements marked automatically.
    </td>
    <td width="50%" valign="top">
      <h3>Restriction and gel</h3>
      Enzymes that cut once, twice or not at all, filtered by supplier. Pick enzymes and see the fragments
      with their ends and a virtual gel next to a ladder. Methylation (Dam, Dcm) is taken into account.
    </td>
  </tr>
  <tr>
    <td><img src=".github/readme/shot-map-dark.png" alt="Map in dark mode"></td>
    <td><img src=".github/readme/shot-restriction.png" alt="Restriction digest with fragment table and gel"></td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <h3>Primers and PCR</h3>
      Select a region and get a primer pair with Tm, GC, hairpins and dimers checked. Also mutagenesis
      primers, qPCR with probes and the PCR product.
    </td>
    <td width="50%" valign="top">
      <h3>CRISPR guides</h3>
      Guides for four nucleases with PAM, GC, hairpins and off-targets. Put the chosen guide on the map
      with one click.
    </td>
  </tr>
  <tr>
    <td><img src=".github/readme/shot-primers.png" alt="Primer pair designed for a selected region"></td>
    <td><img src=".github/readme/shot-crispr.png" alt="List of CRISPR guides with scores"></td>
  </tr>
</table>

<p align="center">
  <img src=".github/readme/formats.png" alt="Opens and saves GenBank, FASTA, SnapGene .dna, EMBL, GFF3, Sanger traces .ab1, and downloads from NCBI by accession" width="100%">
</p>

**And more:** sequence view with translation · restriction–ligation, Golden Gate, Gibson and overlap PCR
assembly, also from your own primers · Sanger reads (.ab1) checked against your plasmid · open reading frames,
gene finding and protein properties · codon optimisation · alignment and comparison of clones · RNA folding ·
lab calculators (mass, ligation, dilutions) · search across every file in your project folder.

### Work with it from an AI assistant

<img src=".github/readme/mcp.png" alt="Your AI assistant can run GCLab directly" width="100%">

GCLab can work as a tool for an AI assistant that supports the [Model Context Protocol](https://modelcontextprotocol.io) —
Claude Desktop, Claude Code, Codex, Cursor, VS Code and others. You ask in plain words, *"which enzymes cut pUC19 once, and design
primers for the insert"*, and the assistant calls GCLab for the answer, so the numbers are the ones the app itself would
show. Open **Settings → AI assistant** in GCLab, press **Copy settings**, paste the block into your AI app and restart it.

<details>
<summary><b>How to connect it, what it can do, and what to watch out for</b></summary>
<br>

**Connecting.** The settings page in GCLab shows the block with the real paths already filled in. By hand it looks
like this:

```json
{
  "mcpServers": {
    "gclab": {
      "command": "/Applications/GCLab.app/Contents/MacOS/GCLab",
      "args": ["--mcp"],
      "env": { "GCLAB_FOLDER": "/Users/you/Documents/GCLab" }
    }
  }
}
```

The command is the GCLab program itself: `/Applications/GCLab.app/Contents/MacOS/GCLab` on macOS,
`%LOCALAPPDATA%\GCLab\GCLab.exe` on Windows, `/usr/bin/gclab` or the path of the AppImage on Linux. `GCLAB_FOLDER` is
the folder of sequence files the assistant may read; left out, GCLab uses `Documents/GCLab`. Where the block goes
depends on the app (`claude_desktop_config.json`, `.mcp.json`, an MCP settings panel). Restart the AI app afterwards:
assistants read these settings only when they start.

Started with `--mcp`, GCLab opens no window and talks to the assistant over its standard input and output. Nothing
listens on a port, there is no account and no server of ours in the middle: the assistant starts its own copy on your
machine when it needs one.

**The sixteen tools.**

| Tool | What it answers |
|---|---|
| `list_sequences` | the files in the project folder, with length and topology |
| `read_sequence` | a molecule: length, topology, GC and its annotated features |
| `get_region` | the bases of a region, either strand |
| `restriction_sites` | where enzymes cut: positions, site, ends; by default the enzymes that cut once or twice |
| `digest` | the fragments of a digest with their lengths and ends |
| `design_primers` | a primer pair for a region: sequences, Tm, GC, product, warnings |
| `analyze_primer` | one primer: length, GC, Tm, hairpin, self-dimers, where it binds |
| `pcr` | the products of a primer pair on a molecule, with the primer-dimer |
| `crispr_guides` | guides: spacer, PAM, cut position, GC, score, off-targets |
| `annotate` | known elements found by GCLab's element library, annotated file or not |
| `find_orfs` | open reading frames: position, strand, frame, length |
| `find_motif` | a motif in bases (IUPAC, mismatches allowed) or amino acids |
| `protein` | a CDS translated, with mass, pI, charge, extinction coefficient and GRAVY |
| `enzyme_info` | a restriction enzyme in REBASE: site, cut, ends, suppliers, isoschizomers |
| `dna_tools` | reverse complement, GC, melting temperature or mass of a pasted sequence |
| `save_sequence` | writes a **new** GenBank file into the project folder |

**What to watch out for.** GCLab is a desktop program with an MCP mode, not a hosted service, and that shows:

- Everything the assistant reads through GCLab it sends to its own provider. With an online assistant, do not point it
  at sequences you may not share.
- Restart the AI app after changing these settings, and again after installing a new version of GCLab.
- The assistant works beside the window, not inside it: it starts its own copy of GCLab, so save a file before asking
  about it and reopen a file it has written.
- It never edits your files. The tools read the project folder and can add new files; changing or deleting what is
  there is left to you.
- Only the project folder, unless the assistant is given a full path to a file elsewhere.
- An assistant can misread an answer or call the wrong tool. Check what matters — a primer you are about to order — in
  the GCLab window itself.

The full description, the protocol versions and the layout of the server are in [docs/mcp.md](docs/mcp.md).

</details>

**On a server or in a pipeline**, the same tools come as a Docker image for x86-64 and ARM64, with no window and no
network access needed. It sees only the folder you mount:

```sh
docker run --rm -i -v "$PWD:/data" ghcr.io/trippybubble/gclab
```

How to connect an assistant to it and call the tools from a script is in [docs/docker.md](docs/docker.md).

## Speed and accuracy

GCLab was compared with the programs labs use for the same jobs, on public reference data. These are preliminary
figures from the development of version 1.0.2; a full overnight run will replace them.

<img src=".github/readme/bench-agreement.png" alt="Same answers as Biopython, EMBOSS getorf, ViennaRNA and Primer3" width="100%">

<img src=".github/readme/bench-cores.png" alt="Time for a whole batch on one core and on four cores, GCLab against the reference programs" width="100%">

<img src=".github/readme/bench-accuracy.png" alt="Gene finding, multiple alignment and melting temperature accuracy against Pyrodigal, MAFFT, Biopython and Primer3" width="100%">

All on one cloud virtual machine (4 cores, Intel Xeon 2.10 GHz, Linux), release build. The speed figure times a whole
batch on one core and on all four, with the reference program given the same cores. Where GCLab is level rather than better, the figures say so: melting temperature matches Biopython, and gene
finding on whole genomes is within 0.1 % of Pyrodigal. The data sets, program versions and notes on every number
are in [docs/bench/README.md](docs/bench/README.md); the timings of the core alone and how to repeat them are
in [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

## What's new in 1.0.2

- **Works with an AI assistant.** An assistant app such as Cursor, VS Code or Codex can open your files, annotate,
  digest and design primers through GCLab; see [below](#work-with-it-from-an-ai-assistant).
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

The full list is on the [release page](https://github.com/TrippyBubble/GCLab-solutions/releases/tag/v1.0.2).

## Install in three steps

- **Mac** — download the `.dmg`, drag GCLab into Applications, open it.
- **Windows** — download the installer and run it; at the blue “Windows protected your PC” window click **More info → Run anyway**.
- **Linux** — download the AppImage, allow it to run as a program (or install the `.deb`), open it.

On a Windows or Linux computer with an ARM processor, take the ARM64 file from the “Other processors” line under the download buttons.

<details>
<summary>Show it in pictures</summary>
<br>
<img src=".github/readme/install-mac.png" alt="Mac: 1 download, 2 drag GCLab to Applications, 3 open GCLab" width="100%">
<img src=".github/readme/install-win.png" alt="Windows: 1 download, 2 if Windows protected your PC appears click More info then Run anyway, 3 open GCLab" width="100%">
<img src=".github/readme/install-linux.png" alt="Linux: 1 download, 2 allow executing the file as a program, 3 open GCLab" width="100%">
</details>

<details>
<summary><b>Why does Windows warn about the installer?</b></summary>
<br>
The Windows installer is not signed with a paid code-signing certificate yet. Windows shows the same blue
“Windows protected your PC” window for any new unsigned program; it does not mean a virus was found.
Click <b>More info</b>, then <b>Run anyway</b>. Each release lists the SHA-256 checksum of every file,
so you can check that the file is exactly the one we published.
</details>

<details>
<summary><b>Linux: AppImage or .deb?</b></summary>
<br>

The **AppImage** runs on most distributions without installing anything and updates itself. The
[**.deb package**](https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux.deb) installs
GCLab like any other program on Ubuntu, Debian or Linux Mint and adds it to the menu; it does not update itself, so
download the new package when a new version is out. In a terminal:

```sh
chmod +x ~/Downloads/GCLab-linux.AppImage && ~/Downloads/GCLab-linux.AppImage   # AppImage
sudo apt install ~/Downloads/GCLab-linux.deb                                     # or the .deb package
```

On an ARM64 computer the files are called `GCLab-linux-arm64.AppImage` and `GCLab-linux-arm64.deb`
([AppImage](https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux-arm64.AppImage),
[.deb](https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/GCLab-linux-arm64.deb)).

If the AppImage does not start, your system may lack FUSE: on Ubuntu 24.04 run `sudo apt install libfuse2t64`
(on older releases, `libfuse2`).
</details>

<details>
<summary><b>How to check the checksum (optional)</b></summary>
<br>

On Windows, open PowerShell in your Downloads folder and run:

```powershell
Get-FileHash .\GCLab-windows-setup.exe -Algorithm SHA256
```

On a Mac or Linux, open Terminal and run:

```sh
shasum -a 256 ~/Downloads/GCLab-mac.dmg          # Mac
sha256sum ~/Downloads/GCLab-linux.AppImage        # Linux
```

The result must match the SHA-256 shown on the [release page](https://github.com/TrippyBubble/GCLab-solutions/releases/latest).
If it does not, do not open the file.
</details>

## Help and feedback

Found a bug or something unclear? In GCLab, click the bug icon at the bottom left of the window: it
prepares a report with your version and system, and lets you send it by email or here on GitHub.

<p>
  <a href="https://github.com/TrippyBubble/GCLab-solutions/issues/new/choose"><img src=".github/readme/btn-report.png" alt="Report a problem on GitHub" width="250"></a>
  &nbsp;
  <a href="mailto:solutions@enzymed.tech?subject=GCLab"><img src=".github/readme/btn-email.png" alt="Write to solutions@enzymed.tech" width="250"></a>
</p>

Issues on GitHub are public. If your report contains unpublished sequences, send it by email instead.

## Questions

<details>
<summary><b>Is GCLab free?</b></summary>
<br>
Yes. There is no account, no subscription and no trial period. GCLab is open source under the GNU GPL v3.
</details>

<details>
<summary><b>Does it need the internet?</b></summary>
<br>
No. All calculations run on your computer and your sequences stay there. GCLab goes online only when you
download a sequence from NCBI and when it checks for updates.
</details>

<details>
<summary><b>Will it run on an Intel Mac?</b></summary>
<br>
Yes, since version 1.0.2. The Mac download is one app that runs natively on both Apple silicon and Intel Macs
with macOS 13 or later. Windows and Linux versions are available for both x86-64 and ARM64 processors.
</details>

<details>
<summary><b>Can I open my SnapGene files?</b></summary>
<br>
Yes: SnapGene <code>.dna</code>, GenBank, FASTA, EMBL and GFF3 open directly, or drag them into the window.
GCLab saves your work as GenBank and can export to all of these formats.
</details>

<details>
<summary><b>How do I cite GCLab?</b></summary>
<br>
Use the <b>Cite this repository</b> button on the right of this page, or see <a href="CITATION.cff">CITATION.cff</a>.
Every release is archived on Zenodo; the DOI that always points at the newest version is
<a href="https://doi.org/10.5281/zenodo.25375704">10.5281/zenodo.25375704</a>. The author is
Kirill Kutiavin, <a href="https://orcid.org/0009-0002-7807-4619">ORCID 0009-0002-7807-4619</a>.
</details>

<details>
<summary><b>I downloaded the source code. Where is what?</b></summary>
<br>

Every calculation lives in the Rust core. The interface only asks the core and draws the answer.

```
GCLab-solutions/
├── core/gclab-core/        the computational core, in Rust; calls no outside programs and needs no network
│   ├── src/                one file per subject: seqio (file formats), enzymes (sites, digests), primers,
│   │                       thermo (Tm), crispr, orf, genefinder, protein, codon, annotation, assembly,
│   │                       msa (alignment), rnafold / rnapf (RNA folding), sanger, gel, …
│   │                       api.rs is the single door: call(method, params)
│   ├── data/               bundled data: REBASE enzymes, annotation elements, genetic codes,
│   │                       codon usage, gene models, methylation, demo plasmids
│   ├── tests/              tests against reference programs and published values
│   └── examples/           timing and accuracy programs used for the figures in this README
├── crates/
│   ├── engine/             the core plus the app's own methods (files, project folder, search)
│   ├── mcp/                the AI-assistant server behind GCLab --mcp
│   ├── python/             the gclab Python package (bindings of the core, published on PyPI)
│   └── devserver/          the interface in a browser, for development only
├── src-tauri/              the desktop window (Tauri 2): menu, icons, updater, platform settings
├── ui/src/                 the interface (TypeScript, React)
│   ├── screens/            one file per tab: Map, Restriction, Primers, CRISPR, Genes, Assembly, …
│   ├── components/         shared pieces: gel, chromatogram, dialogs, panes, settings
│   ├── lib/                api.ts (the only link to the engine), state, sequence helpers
│   └── styles/             CSS
├── docs/                   for developers: building, MCP, Docker, updates, benchmarks, third-party data
│   └── bench/              the measured numbers behind the charts and the script that draws them
├── tools/                  build and release scripts for macOS, Windows and Linux
├── .github/                workflows (tests, releases, Docker, PyPI, Zenodo), issue forms, README images
├── Dockerfile              the headless image with the MCP server
├── CITATION.cff, .zenodo.json   how to cite, archive metadata
└── LICENSE, ADDITIONAL-TERMS.md GPL-3.0-or-later and the attribution term
```

How to build it and run the tests is in [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md).
</details>

## For developers

GCLab is a Tauri 2 app: a self-contained Rust core does every calculation, and a React interface draws the answer.
How the code is laid out, how to build it on macOS, Windows and Linux and how to run the tests is in
[docs/DEVELOPMENT.md](docs/DEVELOPMENT.md); how to contribute is in [CONTRIBUTING](.github/CONTRIBUTING.md).
The data and published parameter sets GCLab relies on are listed in [docs/THIRD-PARTY.md](docs/THIRD-PARTY.md).

## Licence

Copyright © 2026 Kirill Kutiavin ([ORCID 0009-0002-7807-4619](https://orcid.org/0009-0002-7807-4619)). GCLab is free software under the GNU General Public License v3 or later
([LICENSE](LICENSE)), with one additional term on author attribution ([ADDITIONAL-TERMS.md](ADDITIONAL-TERMS.md)).

---

<p align="center">
  <a href="https://enzymed.tech"><img src=".github/readme/icon.png" alt="" width="40"></a><br>
  <sub>GCLab · © 2026 Kirill Kutiavin · <a href="https://enzymed.tech">EnzyMed · enzymed.tech</a></sub>
</p>
