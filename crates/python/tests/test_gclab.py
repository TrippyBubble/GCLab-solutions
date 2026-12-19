"""Tests of the Python bindings. Run from the repository with `pytest crates/python/tests` after installing the
wheel (`maturin develop --release` in crates/python, or `pip install` of a built wheel)."""
import json
import pathlib
from concurrent.futures import ThreadPoolExecutor

import pytest

import gclab

DATA = pathlib.Path(__file__).resolve().parents[3] / "core" / "gclab-core" / "data"
PBR322 = DATA / "demo_pBR322.gb"
PUC19 = DATA / "demo_pUC19.gb"
STOPS_11 = {"TAA", "TAG", "TGA"}


def rows(genes):
    """The genes as plain tuples, the rejected ones after the kept ones."""
    out = []
    for tag, items in (("gene", list(genes)), ("rejected", genes.rejected)):
        out += [(tag, g.strand, g.start, g.end, g.score, g.coding, g.rbs) for g in items]
    return out


@pytest.fixture(scope="module")
def pbr322():
    (record,) = gclab.read(PBR322)
    return record


def test_version_and_models():
    assert gclab.__version__ == gclab._core.version()
    assert gclab._core.ready_model_count() == 50
    assert len(json.loads(gclab._core.ready_models_json())["models"]) == 50


def test_version_matches_core():
    """The published package version follows the core's, with .postN for a packaging-only release."""
    from importlib.metadata import version

    published = version("gclab")
    core = gclab._core.version()
    assert published == core or published.startswith(core + ".post"), (published, core)


def test_read(pbr322):
    assert len(pbr322) == 4361
    assert pbr322.circular
    assert set(pbr322.sequence) <= set("ACGT")
    assert pbr322.feature_count > 0


def test_auto_reads_a_plasmid_with_a_ready_model(pbr322):
    genes = gclab.find_genes(pbr322)
    assert genes is not None and len(genes) > 0
    model = genes.ready_model
    assert model is not None and model.tried >= 1 and 0 < model.gc < 1


def test_same_answer_as_the_core_door(pbr322):
    """The native objects carry exactly what the JSON door of the app returns."""
    native = gclab.find_genes(pbr322)
    door = gclab.call("genes.find", pbr322, json.loads(gclab.GeneFinder().settings_json()))
    assert door["predicted"]["_0"] == json.loads(native.to_json())


def test_same_answer_from_str_bytes_and_record(pbr322):
    seq = pbr322.sequence
    a = rows(gclab.find_genes(pbr322))
    assert rows(gclab.find_genes(seq, circular=True)) == a
    assert rows(gclab.find_genes(seq.encode(), circular=True)) == a
    assert rows(gclab.find_genes(seq.lower().replace("T", "U").replace("t", "u"), circular=True)) == a


def test_coordinates_sequences_and_proteins(pbr322):
    genes = gclab.find_genes(pbr322)
    seq = pbr322.sequence
    for g in list(genes) + genes.rejected:
        dna = g.sequence()
        assert len(dna) == g.length and len(dna) % 3 == 0
        assert dna[:3] == g.start_codon
        assert dna[-3:] in STOPS_11
        if g.strand == 1 and g.start < g.end:
            assert dna == seq[g.start:g.end]
        protein = g.translate()
        assert protein[0] == "M" and "*" not in protein and len(protein) == g.length // 3 - 1


def test_gene_across_the_origin(pbr322):
    """Rotating the ring so that a gene crosses the origin keeps the gene and reports it with end < start."""
    genes = gclab.find_genes(pbr322)
    g = max(genes, key=lambda x: x.length)
    cut = (g.start + g.length // 2) % len(pbr322)
    seq = pbr322.sequence
    rotated = gclab.find_genes(seq[cut:] + seq[:cut], circular=True)
    n = len(seq)
    moved = [x for x in rotated if x.end < x.start]
    assert any(
        (x.start + cut) % n == g.start and (x.end + cut) % n == g.end and x.strand == g.strand and x.sequence() == g.sequence()
        for x in moved
    )


def test_modes(pbr322):
    single = gclab.find_genes(pbr322, mode="single")
    pretrained = gclab.find_genes(pbr322, mode="pretrained")
    assert pretrained is not None and pretrained.ready_model is not None
    assert single is None or single.ready_model is None
    with pytest.raises(ValueError):
        gclab.GeneFinder(mode="meta")


def test_settings():
    gf = gclab.GeneFinder(min_score=5.0, code=4, anti_sd="ACCTCCTTA")
    s = gf.settings
    assert s["min_score"] == 5.0 and s["code"] == 4 and s["anti_sd"] == "ACCTCCTTA" and s["mode"] == "auto"
    with pytest.raises(TypeError):
        gclab.GeneFinder(no_such_setting=1)
    with pytest.raises(ValueError):
        gclab.GeneFinder(min_score="high")


def test_bad_letters_are_refused():
    with pytest.raises(ValueError, match="position 4"):
        gclab.find_genes("ACGT\nACGT")


def test_threads_give_the_serial_answer():
    records = [gclab.read(PBR322)[0], gclab.read(PUC19)[0]] * 4
    gf = gclab.GeneFinder()
    serial = [rows(gf.find_genes(r)) for r in records]
    with ThreadPoolExecutor(4) as pool:
        parallel = [rows(g) for g in pool.map(gf.find_genes, records)]
    assert parallel == serial


def test_call_errors():
    with pytest.raises(gclab.CoreError):
        gclab.call("no.such.method")
    assert gclab.call("dna.reverseComplement", "ATGCN") == "NGCAT"


def test_pure_python_gives_the_same_genes(pbr322):
    """gclab.pure is the same algorithm in Python and NumPy: the same genes and the same scores to the bit."""
    pure = pytest.importorskip("gclab.pure")
    for mode in ("auto", "single"):
        native = gclab.find_genes(pbr322, mode=mode)
        p = pure.find_genes(pbr322.sequence.encode(), True, pure.Settings(mode=mode))
        if native is None:
            assert p is None
            continue
        want = [(t, s, lo, hi, sc, co, rb) for t, s, lo, hi, sc, co, rb in rows(native)]
        got = [("gene", s, lo, hi, sc, co, rb) for (s, lo, hi, _l, sc, co, rb) in p.genes]
        got += [("rejected", s, lo, hi, sc, co, rb) for (s, lo, hi, _l, sc, co, rb) in p.rejected]
        assert got == want
        if native.ready_model is None:
            assert p.pretrained is None
        else:
            assert p.pretrained["accession"] == native.ready_model.accession
            assert p.pretrained["value"] == native.ready_model.value
