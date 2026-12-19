# GCLab for Python

The computational core of [GCLab](https://github.com/TrippyBubble/GCLab-solutions), compiled from Rust, as a Python
package. The gene finder returns native Python objects; every other core method (file formats, restriction, primers,
thermodynamics, RNA folding, alignment, assembly) is reachable through one call, the same door the GCLab app uses.

© 2026 Kirill Kutiavin. GNU GPL v3 or later, with the attribution term in `ADDITIONAL-TERMS.md`.

## Install

```sh
pip install gclab
```

A wheel needs no compiler and no other package; one wheel per platform (Linux, macOS and Windows, x86-64 and ARM)
serves every Python from 3.9. On any other platform pip builds the core from the source archive, which needs Rust
(rustup.rs). From a clone of the repository:

```sh
pip install ./crates/python          # builds the core with Rust on the way
```

## Gene finding

```python
import gclab

record = gclab.read("plasmid.gb")[0]           # GenBank, FASTA, SnapGene, ...; topology from the file
genes = gclab.find_genes(record)

for g in genes:
    print(g.start, g.end, g.strand, round(g.score, 1), g.start_codon, g.translate())

print(genes.ready_model)    # the reference genome whose model read this molecule, or None
```

A bare sequence works too: `gclab.find_genes("ATG...", circular=True)` (a `str` or `bytes` of IUPAC letters in any
case; anything else is refused, so coordinates are always positions in the string given).

* **Coordinates** are 0-based and half-open, like Python slices, on the forward strand; `strand` is `1` or `-1`. A
  gene across the origin of a circular molecule has `end < start`. `g.sequence()` gives the gene 5′ to 3′ with its
  stop codon, `g.translate()` the protein without the stop, its first codon read as `M`.
* **Modes.** `mode="auto"` (default) reads a molecule under 100 kb with 50 ready models trained on reference
  genomes and keeps the model under which the molecule's genes score highest; from 100 kb it trains on the molecule
  itself. `mode="single"` always trains on the molecule, `mode="pretrained"` always uses the ready models.
* **Genetic code** by its NCBI number: `code=11` (default), `code=4` for Mycoplasma and Spiroplasma.
* **Other settings** by name: `gclab.GeneFinder(min_length=90, min_score=3.0)`; `GeneFinder().settings` lists them all.
* `genes.rejected` holds the candidates set aside (overlaps beyond the allowance, shadows of a better frame);
  `genes.to_json()` the whole answer of the core, every start tried included.

### Many molecules

Make one finder and reuse it. It holds no state between calls and releases the interpreter lock while it works, so
a thread pool runs as many molecules at once as there are cores:

```python
from concurrent.futures import ThreadPoolExecutor

finder = gclab.GeneFinder()
with ThreadPoolExecutor() as pool:
    results = list(pool.map(finder.find_genes, records))
```

Inside one call the core may use several threads of its own; `GCLAB_THREADS=1` keeps it to one.

### Writing proteins

```python
with open("proteins.faa", "w") as out:
    for i, g in enumerate(genes, 1):
        out.write(f">{record.name}_{i} {g.start + 1}..{g.end} strand={g.strand}\n{g.translate()}\n")
```

## Every other core method

```python
gclab.call("dna.reverseComplement", "ATGCN")         # 'NGCAT'
gclab.call("dna.gcPercent", "GGCCAT")                # 66.66...
```

`gclab.call(method, *arguments)` passes the arguments as JSON (a `Record` as the core's record object) and decodes
the answer; an error of the core raises `gclab.CoreError`.

## The same gene finder in pure Python

`gclab.pure` is the gene finder written in Python and NumPy (`pip install gclab[pure]`). It follows the compiled core
step for step, in the same floating-point order, so its genes and scores are the same to the bit, and the test suite
checks that they are. It is many times slower; it is there to read and change the algorithm.

```python
from gclab import pure
p = pure.find_genes(record.sequence.encode(), record.circular, pure.Settings(mode="auto"))
p.genes[0]      # (strand, start, end, length, score, coding, rbs)
```

## Tests

```sh
pip install pytest numpy ./crates/python
pytest crates/python/tests
```
