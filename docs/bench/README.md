# Comparison with reference programs: where each number comes from

These are **preliminary** figures. They were measured while the 1.0.2 algorithms were being developed and checked,
each on its own data set, before the full overnight run of the comparison bench. The full run will replace them and
may move them a little. The figures are drawn by [`make_figures.py`](make_figures.py) from the three tables in this
folder, and every number is typed in those tables, not in the script.

## Machine

A cloud virtual machine: 4 cores of an Intel Xeon at 2.10 GHz, Linux, Rust 1.97, release build. Every program,
GCLab and the reference programs alike, ran on **one thread**. Timings are of the work itself, called as a library
(GCLab's Rust core, Biopython, primer3-py and ViennaRNA from Python) or as a program (MAFFT, Pyrodigal). They are
wall-clock medians after a discarded warm-up run.

## One core and all cores

The second speed figure times a whole batch, not one task: 200 plasmids for restriction, 400 ArchiveII molecules of
up to 500 nt for RNA folding, 300 Rfam families for alignment, the E. coli genome and 200 plasmids for gene finding.
On four cores both sides get all four: the batch is split between four workers (GCLab and MAFFT as four processes
side by side, Biopython and ViennaRNA as four Python processes), Pyrodigal uses its own `-j 4`, and GCLab finds the
genes of one genome with its own threads. MAFFT's own `--thread 4`, one family after another, took 39 s, slower
than four copies side by side, so the figure shows the faster way. The plasmid gene-finding row is timed inside one
process for both programs, through GCLab's Python package and Pyrodigal; started as a separate process for each
plasmid, GCLab spends most of its time reading its 1.7 MB of gene models anew each time.

## Reference programs and versions

Biopython 1.89, primer3-py 2.4.0 (Primer3's own `calc_tm`), ViennaRNA 2.8.0 (Python package), MAFFT 7.526 (built
from source; the Ubuntu 7.505 package gives the same scores), EMBOSS 6.6.0 `getorf`, Pyrodigal 3.7.1 (the current
reimplementation of Prodigal 2.6.3, with identical gene calls on the 11 genomes it was checked on).

## Data

| Test | Data |
|---|---|
| Restriction | 200 RefSeq plasmids of 2–20 kb, all 587 commercially available enzymes; timing on an 8,234 bp plasmid |
| Reading frames | the same 200 plasmids |
| RNA folding | ArchiveII, 3,864 molecules with known structures; timing on a 349-nt molecule; ensemble on the 682 molecules of up to 500 nt |
| Multiple alignment | Rfam seed alignments: 300 families, then 300 further families held out while the method was tuned. Score: sum of pairs against the curated seed alignment |
| Melting temperature | 92 duplexes with measured Tm, Table 1 of Owczarzy R. et al., *Biochemistry* 2004, 43:3537 (1020 mM Na⁺, 2 µM oligo) |
| Gene finding, genomes | 8 bacterial genomes from RefSeq, plus 3 held out; a gene counts as found when its 3′ end matches an annotated CDS |
| Gene finding, plasmids | 200 RefSeq plasmids; GCLab's default Auto mode against Pyrodigal's metagenomic mode, which is the mode Pyrodigal uses for sequences this short |

## Notes on individual numbers

- **Restriction, 100 %.** Each of the 566 enzymes both programs know was compared on each of the 200 plasmids, site
  for site: 113,200 enzyme × plasmid pairs. 113,000 are identical (8 of them need GCLab's terminal-site setting
  that matches Biopython's convention for a site at base 1 of a linear record). The other 200 are MspJI, one pair
  on every plasmid: where its recognition sequence matches on both strands at the same place, Biopython's single
  pattern over both orientations finds it once and reports one cut, while the enzyme cuts on both strands and
  GCLab reports both. So GCLab finds every site Biopython finds, and these extra MspJI cuts besides.
- **Reading frames, 100 %.** With "stop codon required" turned off, as getorf does. With it on (GCLab's default), the
  30 frames that run off the end of a linear record are kept apart and marked as open.
- **RNA free energies, 100 %.** The minimum free energy equals ViennaRNA's on every molecule (largest difference
  0.0000 kcal/mol); 97.8 % of the structures are identical and the rest are ties of equal energy.
- **Melting temperature.** Every program on this set predicts about 1 °C too high on average. The bias depends on GC
  content and comes from the published nearest-neighbour parameters, not from any one program; nothing in GCLab is
  fitted to these 92 duplexes. The 0.0044 °C figure is the largest difference from Primer3 in GCLab's "As Primer3"
  mode on the same 92 duplexes.
- **Gene finding.** On the 3 held-out genomes GCLab finds 97.09 % against Pyrodigal's 97.01 %. On genomes the two
  are level; the clear gain is on plasmids.
- **Multiple alignment.** MAFFT X-INS-i is MAFFT's structure-aware mode for RNA; it took about 60 times longer than
  GCLab's default per family (926 ms against 16 ms median).

The comparison scripts themselves will be published with the full run in `bench/`.
