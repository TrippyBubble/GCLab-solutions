# Speed and accuracy: how the numbers in the README were measured

Everything below is produced by one program in this repository,
[`core/gclab-core/examples/paper_bench.rs`](../core/gclab-core/examples/paper_bench.rs). To repeat the measurement:

```sh
cargo run --release -p gclab-core --example paper_bench > bench.tsv
```

It prints tab-separated rows: `speed` rows for the timings, `tm_measured` and `tm_primer3` rows for the accuracy
checks. Nothing is fitted or tuned to these data, and no number here is taken from another tool's published table.

## Machine and build

The figures in the README were measured on a cloud virtual machine: 4 cores of an Intel Xeon at 2.10 GHz, Linux,
Rust 1.97.0, release profile (`opt-level = 3`, fat LTO, one codegen unit), GCLab 1.0.1. A laptop will usually be
faster. Timings are wall-clock time inside one process that calls the Rust core directly, so they do not include
the interface, file reading or the bridge to the window.

## Speed

Inputs are pseudo-random DNA generated from a fixed seed, so every run measures exactly the same molecule, and the
molecule is marked circular. Each call is made once as a warm-up (the enzyme table and the element library are
decoded on first use), then repeated: 20 times at 5 kb, 10 at 50 kb, 5 at 200 kb, and 20/10/5 times for RNA of
100/200/400 nt. The point in the figure is the **median** of those repeats; the thin bar spans the fastest and the
slowest repeat. All calls use their default settings.

| Call | Input | Repeats | Median | Fastest | Slowest |
|---|---|---|---|---|---|
| Restriction sites, 587 REBASE enzymes | 5 kb | 20 | 1.14 ms | 0.97 | 3.70 |
| Restriction sites, 587 REBASE enzymes | 50 kb | 10 | 5.01 ms | 4.61 | 7.91 |
| Restriction sites, 587 REBASE enzymes | 200 kb | 5 | 17.8 ms | 14.9 | 19.1 |
| Open reading frames (default 300 nt minimum) | 5 kb | 20 | 0.056 ms | 0.054 | 0.087 |
| Open reading frames | 50 kb | 10 | 0.55 ms | 0.49 | 0.65 |
| Open reading frames | 200 kb | 5 | 1.52 ms | 1.49 | 1.94 |
| Annotation against the 743-element library | 5 kb | 5 | 28.4 ms | 27.4 | 30.3 |
| Annotation against the 743-element library | 50 kb | 5 | 146 ms | 135 | 175 |
| RNA folding, Turner 2004 | 100 nt | 20 | 1.05 ms | 1.01 | 1.47 |
| RNA folding, Turner 2004 | 200 nt | 10 | 5.76 ms | 5.10 | 7.07 |
| RNA folding, Turner 2004 | 400 nt | 5 | 27.9 ms | 25.3 | 32.3 |
| Multiple alignment, 8 sequences of 1 kb | 8 kb | 5 | 84.1 ms | 73.4 | 104 |

The RNA folding times follow the cubic cost of the Zuker recursion; the restriction and ORF scans are close to
linear in length.

## Accuracy of the melting temperature

Two independent checks, both run by the same program.

**Against measured melting temperatures.** `core/gclab-core/tests/data/owczarzy2004_92.tsv` holds 92 duplexes whose
Tm was measured by UV melting (Owczarzy R. et al., *Biochemistry* 2004, 43:3537, Table 1; 1020 mM Na⁺, 2 µM oligo).
GCLab is given those same conditions and predicts each Tm from the published nearest-neighbour parameters
(SantaLucia 1998) with the salt correction under test. Over the 92 duplexes:

| Salt correction | Mean absolute error | Within 1 °C | Within 2 °C | Largest error |
|---|---|---|---|---|
| Owczarzy 2004/2008 (GCLab's default) | 1.64 °C | 39 of 92 | 66 of 92 | 6.1 °C |
| SantaLucia 1998 ("like Primer3" mode) | 1.67 °C | 36 of 92 | 66 of 92 | 6.2 °C |

The predictions are biased about 1 °C high on this set. That is a property of the published model, not a fitted
result: nothing in GCLab is tuned on these 92 duplexes.

**Against Primer3.** `core/gclab-core/tests/data/primer3_tm_salt.json` holds 480 cases computed by Primer3's own
`calc_tm` in four buffers. GCLab's default agrees with Primer3's Owczarzy mode to within **0.00007 °C** over all
480 cases, and its compatibility mode agrees with Primer3's SantaLucia mode to within **0.0034 °C**. The same two
comparisons run as ordinary tests in `core/gclab-core/tests/salt_modes.rs`, so a change that breaks them fails CI.

## What these numbers do not say

They are measurements of this core on this machine, with these inputs. They are not a comparison with other
software (no other tool was run), they say nothing about the accuracy of the restriction, annotation or folding
calls, and timings on another processor will differ.
