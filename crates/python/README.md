<p align="center">
  <a href="https://github.com/TrippyBubble/GCLab-solutions"><img src="https://raw.githubusercontent.com/TrippyBubble/GCLab-solutions/main/.github/readme/icon.png" alt="GCLab" width="96"></a>
</p>

<h1 align="center">GCLab for Python</h1>

<p align="center">
  The computational core of <a href="https://github.com/TrippyBubble/GCLab-solutions">GCLab</a>, compiled from Rust:<br>
  gene finding, restriction, primers, CRISPR, RNA folding, alignment, cloning and protein chemistry.
</p>

<p align="center">
  <a href="https://pypi.org/project/gclab/"><img src="https://img.shields.io/pypi/v/gclab?label=PyPI&logo=pypi&logoColor=white&color=2E5BFF" alt="PyPI"></a>
  <a href="https://doi.org/10.5281/zenodo.25375704"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25375704-2E5BFF" alt="DOI"></a>
</p>

---

GCLab is a desktop app for everyday DNA work in the lab. This package is the same core it computes with, as a
Python library: the gene finder returns native Python objects, and every other method of the core — 204 of them —
is reachable through one call, the same door the app itself uses. No service, no network, no other package.

## Install

```sh
pip install gclab
```

A wheel needs no compiler and no other package; one wheel per platform (Linux, macOS and Windows, x86-64 and ARM)
serves every CPython from 3.9. On any other platform pip builds the core from the source archive, which needs Rust
([rustup.rs](https://rustup.rs)).

## Five minutes

```python
import gclab

record = gclab.read("pUC19.gb")[0]        # GenBank, FASTA, SnapGene, EMBL, GFF3
print(record.name, len(record), "bp", "circular" if record.circular else "linear")

genes = gclab.find_genes(record)                       # bacterial gene finder
for g in genes:
    print(g.start, g.end, g.strand, round(g.score, 1), g.translate()[:30])

enzymes = {e["name"]: e for e in gclab.call("enzymes.db")["enzymes"]}
print(gclab.call("restriction.sites", enzymes["EcoRI"], record)) # one site, cut at 396
print(gclab.call("thermo.tm", "AGCGGATAACAATTTCACACAGGA", {}))   # 59.98 °C
print(gclab.call("dna.gcPercent", record.sequence))              # 50.63
```

## Contents

[Reading and writing files](#reading-and-writing-files) · [Gene finding](#gene-finding) ·
[Restriction and digestion](#restriction-and-digestion) · [Primers and PCR](#primers-and-pcr) ·
[Melting temperature and thermodynamics](#melting-temperature-and-thermodynamics) · [CRISPR](#crispr) ·
[Annotation](#annotation) · [RNA folding](#rna-folding) · [Alignment](#alignment) · [Protein](#protein) ·
[Codon optimisation](#codon-optimisation) · [Cloning and assembly](#cloning-and-assembly) ·
[Every method of the core](#every-method-of-the-core) · [Conventions](#conventions) ·
[The same gene finder in pure Python](#the-same-gene-finder-in-pure-python)

## Reading and writing files

```python
records = gclab.read("plasmids.gb")     # every record in the file
r = records[0]
r.name, r.accession, r.version, r.definition, r.circular, r.feature_count
len(r)        # bases
r.sequence    # 'TCGCGCGTTTCGGTGATGACGG...' upper case, IUPAC codes
r.to_json()   # the whole record as the core sees it: features, qualifiers, topology
```

`read` takes GenBank (`.gb`, `.gbk`), FASTA, SnapGene (`.dna`), EMBL and GFF3; the format is recognised from the
file itself, and the topology (circular or linear) is read from the file rather than guessed.

Writing and converting go through `call`:

```python
gclab.call("seqio.write", r, "out.gb", None)   # format from the extension
text = gclab.call("genbank.write", r)                    # GenBank as a string
text = gclab.call("fasta.write", r)
text = gclab.call("gff3.write", r)
r2 = gclab.call("genbank.parse", open("plasmid.gb").read())
```

## Gene finding

```python
genes = gclab.find_genes(record)
genes = gclab.find_genes(sequence, circular=True)        # a bare str or bytes works too
```

Each gene carries its coordinates, strand, score and ribosome binding site:

```python
for g in genes:
    g.start, g.end, g.strand   # 0-based, half-open, forward strand; strand is 1 or -1
    g.length, g.score       # score in bits, the total of the coding and RBS parts
    g.coding, g.rbs         # the two parts separately
    g.start_codon, g.rbs_spacer   # 'ATG' | 'GTG' | 'TTG'; bases from RBS to start
    g.overlaps, g.in_training_set
    g.sequence()            # the gene 5'→3' with its stop codon
    g.translate()           # the protein, no stop, first codon read as M
    g.translate(table=4)    # another genetic code for this gene alone

genes.ready_model   # the reference genome whose model read this molecule, or None
genes.rejected   # candidates set aside: overlaps, shadows of a better frame
genes.to_json()   # the whole answer of the core, every start tried included
```

A gene that runs across the origin of a circular molecule has `end < start`; `sequence()` and `translate()`
join the two pieces for you.

**Modes.** `mode="auto"` (the default) reads a molecule shorter than 100 kb with 50 ready models trained on
reference genomes and keeps the model under which that molecule's genes score highest; from 100 kb it trains on
the molecule itself. `mode="single"` always trains on the molecule, `mode="pretrained"` always uses the ready
models. `gclab.MODES` lists them.

```python
genes = gclab.find_genes(record, mode="single", code=4)
```

**Settings** by name, in `snake_case`:

```python
finder = gclab.GeneFinder(min_length=90, min_score=3.0, max_overlap=30)
finder.settings            # all 34 settings with their current values
genes = finder.find_genes(record)
```

**Many molecules.** Make one finder and reuse it. It holds no state between calls and releases the interpreter
lock while it works, so a thread pool runs as many molecules at once as there are cores:

```python
from concurrent.futures import ThreadPoolExecutor

finder = gclab.GeneFinder()
with ThreadPoolExecutor() as pool:
    results = list(pool.map(finder.find_genes, records))
```

Inside one call the core may use several threads of its own; `GCLAB_THREADS=1` keeps it to one.

**Writing proteins:**

```python
with open("proteins.faa", "w") as out:
    for i, g in enumerate(genes, 1):
        out.write(f">{record.name}_{i} {g.start + 1}..{g.end}\n{g.translate()}\n")
```

## Restriction and digestion

The enzyme database is REBASE 610, 587 enzymes:

```python
db = gclab.call("enzymes.db")
db["version"], db["suppliers"]                     # '610', supplier codes to names
enzymes = {e["name"]: e for e in db["enzymes"]}
enzymes["EcoRI"]
# {'name': 'EcoRI', 'site': 'GAATTC', 'cutDirect': 1, 'cutComplement': 1,
#  'cutDirect2': None, 'cutComplement2': None, 'suppliers': 'BIJNQRSVX'}

sites = gclab.call("restriction.sites", enzymes["EcoRI"], record)
# [{'enzyme': 'EcoRI', 'position': 395, 'strand': 1, 'length': 6,
#   'cuts': [{'top': 396, 'bottom': 400}]}]

chosen = [enzymes[n] for n in ("EcoRI", "HindIII", "PvuII")]
summary = gclab.call("restriction.analyze", record, chosen)   # sites of each enzyme
fragments = gclab.call("restriction.digest", record, sites)   # with overhangs
# [{'start': 396, 'end': 396, 'length': 2686, 'leftEnzyme': 'EcoRI',
#   'rightEnzyme': 'EcoRI', 'leftOverhang': "5'-AATT", 'rightOverhang': "5'-AATT"}]
```

Cuts are counted correctly across the origin of a circular molecule, and a single cut gives one linear fragment of
the full length, as above. `enzymes.nonRedundant` lists one name per recognition behaviour; `methylation.analyze`
says which sites Dam, Dcm or CpG methylation would block.

## Primers and PCR

```python
report = gclab.call("primer.analyze", "AGCGGATAACAATTTCACACAGGA", None, None, {})
report["tm"], report["gc"], report["length"]
report["selfDimer"], report["hairpin"], report["endStability"]
gclab.call("primer.warnings", report)

region = record.sequence[300:800]
pair = gclab.call("primerDesign.pair", region, {"minProduct": 300}, {})
pair["product"], pair["tmDifference"]
bytes(pair["forward"]["sequence"]).decode()   # 'GATGTGCTGCAAGGCGATTAAG'
pair["forward"]["tm"], pair["forward"]["acceptable"], pair["forward"]["issues"]

pairs = gclab.call("primerDesign.pairs", region, {}, {}, 10)         # up to 10 pairs
pair = gclab.call("primerDesign.pairOnRecord", record, 300, 800, {}, {})
```

Products of a given pair on a molecule, with mismatches allowed:

```python
products = gclab.call("pcr.products", "GTAAAACGACGGCCAGT", "CAGGAAACAGCTATGAC",
                      record, 15, 1, 10000)   # min 3' match, mismatches, max length
len(products), products[0]["forward"]["start"], products[0]["forward"]["end"]
bytes(products[0]["sequence"]).decode()[:24]   # 'GTAAAACGACGGCCAGTGAATTCG'
```

`primers.parseList` and `primers.parsePairs` read primers pasted as text or a table;
`qpcr.assays` designs qPCR assays with probes; `overlapPCR.design` designs overlap-extension PCR;
`mutagenesis.design` designs site-directed mutagenesis primers.

## Melting temperature and thermodynamics

```python
gclab.call("thermo.tm", "AGCGGATAACAATTTCACACAGGA", {})        # 59.98 °C
gclab.call("thermo.tm", seq, {"oligoNM": 200, "monovalentMM": 50,
                              "divalentMM": 1.5, "dntpMM": 0.6})
gclab.call("thermo.dG", seq)                 # ΔG of the duplex, kcal/mol
gclab.call("thermo.endStability", seq, 5)   # ΔG of the last five bases

h = gclab.call("thermo.hairpin", "GGGGAAAACCCCATAT", {})
h["dG37"], h["dH"], h["dS"], h["tm"], h["stem"], h["loop"], h["blocks3End"], h["pairs"]

d = gclab.call("thermo.dimer", "ACGTACGTACGT", None, {})   # pass b for a cross-dimer
d[0]["dG37"], d[0]["tm"], d[0]["pairs"]                  # d[1] is the 3'-end dimer

gclab.call("thermo.binding", primer, template, {})   # (mismatch penalty, ΔG of binding)
gclab.call("dpal.selfComplementarity", seq)          # (any, end) Primer3-style scores
gclab.call("dpal.pairComplementarity", forward, reverse)
```

Nearest-neighbour table: SantaLucia & Hicks 2004 by default, with Owczarzy 2004/2008 salt correction.
`{"method": "SantaLucia 1998", "salt": "SantaLucia 1998"}` is the "like Primer3" mode;
`"Breslauer 1986"` and `"Schildkraut 1965"` are there too. Omitted settings keep their defaults, so `{}` means
50 nM oligo, 50 mM Na⁺, 1.5 mM Mg²⁺, 0.6 mM dNTP.

## CRISPR

```python
nuclease = {"id": "spcas9", "name": "SpCas9 (NGG)", "pam": list(b"NGG"),
            "pamOn3Prime": True, "spacer": 20,
            "cutGuideStrand": 17, "cutOtherStrand": 17}
settings = {"nuclease": nuclease, "gcRange": [40.0, 80.0], "maxRun": 4,
            "offTargetMismatches": 3, "seedLength": 12, "hairpinDG": -3.0,
            "limit": 20, "strict": False, "conditions": {}}

guides = gclab.call("crispr.guides", record, settings)
for g in guides:
    bytes(g["spacer"]).decode(), bytes(g["pam"]).decode()
    g["start"], g["strand"], g["cutTop"], g["cutBottom"]
    g["gc"], g["score"], g["offTargets"], g["warnings"]
```

Ready nucleases, with their PAM, spacer length and cut offsets: SpCas9 (NGG), SpCas9-NG (NG), SaCas9 (NNGRRT),
AsCas12a (TTTV). `crispr.guidesNear` finds guides around one position, `crispr.offTargets` scans a molecule for
off-targets of a spacer you already have.

## Annotation

Finds known elements — promoters, origins, resistance genes, tags, cloning sites — in an unannotated sequence,
against a database of 2,748 elements (2,929 records; one sequence recorded under several names counts once):

```python
hits = gclab.call("annotation.annotate", record, None, {})
for h in hits:
    h["element"]["name"], h["element"]["type"]
    h["start"], h["length"], h["strand"], h["identity"]
# ('lacZ', 'gene', 145, 324, -1, 100)
# ('bom', 'misc_feature', 184, 52, 1, 100)

features = gclab.call("annotation.features", hits, len(record))   # as GenBank features
library = gclab.call("annotation.library")                        # all 2,748 elements
```

Settings: `{"minIdentity": 90, "minCoverage": 80, "protein": True}` turns on the protein search, which finds
homologues of the database genes where the DNA search misses them.

## RNA folding

```python
turner = {"preset": "turner2004"}        # the published Turner 2004 set (NNDB)
RNA = "GGGGAAACCCCAUAGCGGGAAACCCGC"
out = gclab.call("rnafold.fold", RNA, turner, {})["folded"]["_0"]
out["mfe"]["dG37"], out["mfe"]["dotBracket"], out["mfe"]["pairs"]
# -13.4, '((((...))))...(((((...)))))'
out["suboptimal"]                        # structures within the energy window
out["parameterSet"], out["caveats"]      # which set was used, and what it leaves out

e = gclab.call("rnafold.ensemble", RNA, turner, {})["ensembled"]["_0"]
e["dG37ensemble"], e["pairs"]            # ensemble free energy, base-pair probabilities
e["mea"], e["centroid"]                  # maximum expected accuracy, centroid structure

dna = gclab.call("rnafold.dnaSantaLucia2004", {},
                 {"closing": 9.3, "perBranch": -0.9, "perUnpaired": 0})
gclab.call("rnafold.fold", "GGGGAAACCCCATAGCGGG", dna, {})   # folding DNA
gclab.call("rnafold.energy", pairs, seq, turner)          # energy of a given structure
gclab.call("rnafold.dotBracket", len(seq), pairs)
```

Free energies agree with ViennaRNA RNAfold to 0.0000 kcal/mol on all 3,864 molecules of ArchiveII, and the
structure itself is identical for 97.8 % of them.

## Alignment

Pairwise:

```python
gclab.call("compare.align", "ACGTACGTTTGACCA", "ACGTACGATTGACCA", 10000)
# blocks: match / substitution / insertion / deletion, with the bases of each side
gclab.call("msa.identity", "ACGTACGTTTGACCA", "ACGTACGATTGACCA")    # 93.3 %
```

Multiple:

```python
rows = [{"name": "a", "bases": "ACGTACGTTTGACCA"},
        {"name": "b", "bases": "ACGTACGATTGACCA"},
        {"name": "c", "bases": "ACGTACGTTTGCCA"}]
a = gclab.call("msa.align", rows, {})
for row in a["rows"]:
    row["name"], row["aligned"], row["weight"]
a["columns"]                                   # majority base and support per column
a["pairwiseIdentity"], a["alignedIdentity"]
gclab.call("msa.differences", a, 2, 0)         # row 2 against row 0
gclab.call("msa.newick", a["tree"], [r["name"] for r in rows])
```

`refinement` chooses the method: `"auto"` (the default), `"fast"`, `"accurate"` — posterior probabilities with
consistency transformation through third sequences — or `"structure"`, which adds RNA secondary structure.
`{"adjustDirection": True}` flips rows that fit better as the reverse complement.

## Protein

```python
p = "MKTAYIAKQRQISFVKSHFSRQ"
gclab.call("protein.analyze", p)            # everything below in one answer
gclab.call("protein.mass", p, False)        # 2655.1 Da average, True for monoisotopic
gclab.call("protein.isoelectricPoint", p)   # 11.17
gclab.call("protein.charge", p, 7.0)
gclab.call("protein.extinction", p, False)   # protein.absorbance: A280 of 1 mg/mL
gclab.call("protein.gravy", p)              # and aliphaticIndex, hydropathyProfile
gclab.call("protein.formula", p)
gclab.call("protein.cdsProtein", feature, record)   # translate a CDS feature
gclab.call("geneticCode.translate", 11, "ATGGCCTAA", True)   # 'MA'
gclab.call("geneticCode.all")                              # every NCBI code
```

## Codon optimisation

```python
source, usages = gclab.call("codon.library")
ecoli = [u for u in usages if u["id"] == "e_coli"][0]

gclab.call("codon.cai", ecoli, "ATGAAAACCGCGTATATTGCG", 11)   # codon adaptation index

settings = {"usage": ecoli, "code": 11, "minFraction": 0.1,
            "style": "Most frequent codon",
            "gcRange": None, "windowSize": 60, "windowGCRange": None, "avoid": [],
            "avoidEnzymes": [], "maxRun": 6, "maxRepeat": 12,
            "keepFirstCodon": True, "keepStopCodon": True, "rounds": 3}

gclab.call("codon.problems", seq, settings)   # rare codons, runs, repeats, sites
out = gclab.call("codon.optimize", seq, settings)
bytes(out["bases"]).decode(), out["protein"], out["changed"]
out["gcBefore"], out["gcAfter"]
```

`style` is `"Most frequent codon"` or `"By the organism’s frequencies"` (with a typographic
apostrophe); `avoidEnzymes` takes enzyme records from
`enzymes.db`, so the optimised gene can be made free of a site you need for cloning. The four usage tables are
*E. coli* W3110, *S. cerevisiae*, *H. sapiens* and CHO, from the Kazusa database (Nakamura 2000).

## Cloning and assembly

```python
parts = gclab.call("assembly.digest", record, [enzymes["EcoRI"], enzymes["HindIII"]])
gclab.call("assembly.ligate", parts)                   # every product of the ends
gclab.call("assembly.cloneByLigation", parts)          # only circles with one insert
gclab.call("assembly.cloneByOverlap", parts, 15, 40, {})   # Gibson, arm 15-40 nt
gclab.call("assembly.goldenGate", [vector, insert], enzymes["BsaI"])
gclab.call("assembly.partsByPcr", rows, 15, 1, 20000)   # parts from your primers
gclab.call("cloning.candidates", {                     # which strategy fits an insert
    "vector": vector, "vectorTarget": {"start": 396, "end": 452},
    "insert": insert, "insertCore": {"start": 100, "end": 600},
    "enzymes": [enzymes[n] for n in ("EcoRI", "HindIII", "BamHI")],
    "allowSingleEnzyme": False})

plan = gclab.call("sequencing.plan", record,           # primers to read it all
                  {"usableLength": 700, "leadIn": 30, "overlap": 100,
                   "design": {}, "conditions": {}})
plan["primers"], plan["coverage"], plan["problems"]

check = gclab.call("cloneCompare.compare", reference, clones,   # what the lab sent back
                   {"maxLength": 60000, "maxDifferencesPer100": 5.0, "anchorLength": 20,
                    "anchorProbes": 16, "sharedMin": 2, "listLimit": 12})
check["rows"], check["shared"]
```

Sanger: `abif.parse` reads `.ab1` traces, `sanger.align` places a read on a reference,
`consensus.positions` and `consensus.report` build a consensus with per-position confidence.

## Every method of the core

`gclab.call(method, *arguments)` reaches all 204. Arguments are passed as JSON (a `Record` as the core's record
object), and the answer is decoded into Python. An error of the core raises `gclab.CoreError`.

| Group | Methods | What |
|---|---|---|
| `dna`, `record`, `geneticCode` | 10 | reverse complement, GC %, oligo MW, edit a record, set the origin, genetic codes |
| `seqio`, `genbank`, `fasta`, `snapgene`, `gff3`, `embl` | 33 | read, write and convert every supported format |
| `enzymes`, `restriction`, `methylation`, `digestBuffers` | 13 | REBASE 610, sites, digestion, methylation blocking, buffer choice |
| `orf`, `motif`, `genes` | 8 | reading frames, motif search in DNA or protein, gene finding |
| `thermo`, `dpal` | 16 | Tm, ΔG, hairpins, dimers, binding, Primer3-style alignment scores |
| `primer`, `pcr`, `primers`, `primerDesign`, `qpcr`, `overlapPCR`, `mutagenesis` | 20 | primer analysis and design, PCR products, qPCR, mutagenesis |
| `rnafold` | 7 | folding, ensemble, energy of a structure, parameter sets |
| `annotation`, `compare`, `repeats`, `profiles` | 19 | annotation, pairwise alignment, repeats, GC and complexity profiles |
| `msa` | 10 | multiple alignment, trees, identity, differences |
| `protein`, `codon` | 18 | protein chemistry, codon usage, CAI, optimisation |
| `assembly`, `cloning`, `cloneCompare`, `sequencing` | 16 | digestion, ligation, Gibson, Golden Gate, clone checking, sequencing plans |
| `crispr` | 3 | guides, off-targets, guides near a position |
| `abif`, `sanger`, `consensus`, `gel` | 14 | Sanger traces, alignment, consensus, gel ladders |
| `labMath`, `num`, `core`, `policy` | 17 | lab arithmetic (moles, dilutions, copies), formatting, core settings |

The exact signature of every method is in
[`core/gclab-core/src/api.rs`](https://github.com/TrippyBubble/GCLab-solutions/blob/main/core/gclab-core/src/api.rs);
`gclab.call("core.version")` gives the core's version.

## Conventions

* **Coordinates** are 0-based and half-open, like Python slices, on the forward strand. `strand` is `1` or `-1`.
  On a circular molecule a span across the origin has `end < start`.
* **Sequences you pass in** are `str` or `bytes` of IUPAC codes in any case; anything else is refused with a
  `ValueError` naming the position, so coordinates always count positions in what you gave.
* **Sequences you get back** from `call` are strings in most places, but a few fields of the core are plain byte
  arrays and arrive as lists of numbers — primer and guide sequences, overhangs, alignment differences. Turn one
  into text with `bytes(value).decode()`.
* **Settings** are dictionaries in `camelCase`. Most take `{}` and fill in their defaults; a few want every
  field — `crispr.*`, `codon.optimize`, `sequencing.plan`, `cloneCompare.*`, `qpcr.*` and `mutagenesis.*` — and
  say which one is missing if you leave it out. `gclab.find_genes` and `gclab.GeneFinder` take theirs as
  `snake_case` keyword arguments instead.
* **Errors** raise `gclab.CoreError` with the core's own message.
* **Threads.** Every call releases the interpreter lock, so a thread pool scales across cores. Inside one call the
  core may use several threads of its own; `GCLAB_THREADS=1` keeps it to one.

## The same gene finder in pure Python

`gclab.pure` is the gene finder written again in Python and NumPy (`pip install gclab[pure]`). It follows the
compiled core step for step, in the same floating-point order, so its genes and scores are the same to the bit,
and the test suite checks that they are on 1,201 molecules. It is many times slower; it is there to read and
change the algorithm.

```python
from gclab import pure
bases = record.sequence.encode()
p = pure.find_genes(bases, record.circular, pure.Settings(mode="auto"))
p.genes[0]    # (strand, start, end, length, score, coding, rbs)
```

## Tests

```sh
pip install pytest numpy ./crates/python
pytest crates/python/tests
```

## Licence

© 2026 Kirill Kutiavin ([ORCID 0009-0002-7807-4619](https://orcid.org/0009-0002-7807-4619)). GNU GPL v3 or later,
with the attribution term in `ADDITIONAL-TERMS.md`. Every release is archived on Zenodo:
[10.5281/zenodo.25375704](https://doi.org/10.5281/zenodo.25375704).
