"""Gene finding on many records in one process, the Python twin of `core/gclab-core/examples/genebatch.rs`.

    python genebatch.py LIST OUTDIR [--pure]

Each line of LIST is `name  path  code` (tab-separated). Writes OUTDIR/<name>.tsv in the same rows as the Rust
example and prints `name  length  ms  model  value  tried` per record, then the total time, so the two outputs can
be compared file by file. `--pure` runs `gclab.pure` instead of the compiled core.
"""
import os
import sys
import time

import gclab


def main():
    lst, out = sys.argv[1], sys.argv[2]
    use_pure = "--pure" in sys.argv[3:]
    os.makedirs(out, exist_ok=True)
    t = time.perf_counter()
    if use_pure:
        from gclab import pure
        n = len(pure.ready_models())
    else:
        n = gclab._core.ready_model_count()
    print(f"models={n} load_ms={(time.perf_counter() - t) * 1000:.1f}", file=sys.stderr)
    jobs = []
    for line in open(lst):
        if line.strip():
            f = line.rstrip("\n").split("\t")
            jobs.append((f[0], gclab.read(f[1])[0], int(f[2]) if len(f) > 2 else 11))
    finders = {}
    total = 0.0
    for name, record, code in jobs:
        rows = []
        if use_pure:
            cfg = pure.Settings(code=code)
            t = time.perf_counter()
            p = pure.find_genes(record.sequence.encode(), record.circular, cfg)
            ms = (time.perf_counter() - t) * 1000.0
            if p is not None:
                for tag, items in (("gene", p.genes), ("rejected", p.rejected)):
                    rows += [f"{tag}\t{s}\t{lo}\t{hi}\t{sc:.3f}\t{co:.3f}\t{rb:.3f}\t\n" for s, lo, hi, _l, sc, co, rb in items]
                c = p.pretrained
                info = "self" if c is None else f"{c['accession']}\t{c['value']!r}\t{c['tried']}"
            else:
                info = "notEnoughData"
        else:
            gf = finders.get(code) or finders.setdefault(code, gclab.GeneFinder(code=code))
            t = time.perf_counter()
            genes = gf.find_genes(record)
            ms = (time.perf_counter() - t) * 1000.0
            if genes is not None:
                for tag, items in (("gene", list(genes)), ("rejected", genes.rejected)):
                    rows += [
                        f"{tag}\t{g.strand}\t{g.start}\t{g.end}\t{g.score:.3f}\t{g.coding:.3f}\t{g.rbs:.3f}\t{','.join(g.overlaps)}\n"
                        for g in items
                    ]
                c = genes.ready_model
                info = "self" if c is None else f"{c.accession}\t{c.value!r}\t{c.tried}"
            else:
                info = "notEnoughData"
        total += ms
        with open(os.path.join(out, f"{name}.tsv"), "w") as fh:
            fh.write("".join(rows))
        print(f"{name}\t{len(record)}\t{ms:.3f}\t{info}")
    print(f"total_ms={total:.1f}", file=sys.stderr)


if __name__ == "__main__":
    main()
