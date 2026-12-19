//! Python bindings of the GCLab core, built with PyO3 (module `gclab._core`; the package `gclab` re-exports it).
//!
//! The gene finder answers with native objects and runs with the interpreter lock released, so several threads can
//! search at once. The file readers return records that the gene finder takes without copying their bases. `call`
//! is the JSON door to every other core method, the same one the GCLab app goes through.

use gclab_core::genefinder::{self, GeneFinderOutcome, GeneFinderSettings, GenePrediction, GeneStart, PretrainedChoice};
use gclab_core::genetic_code::GeneticCode;
use gclab_core::model::{dna, SeqRecord};
use gclab_core::{api, seqio};
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyString};
use std::path::Path;
use std::sync::Arc;

pyo3::create_exception!(gclab, CoreError, pyo3::exceptions::PyException, "An error reported by the GCLab core.");

/// Letters the core accepts in a sequence: the IUPAC nucleotide codes (`U` is read as `T`).
const IUPAC: &[u8] = b"ACGTRYSWKMBDHVN";

/// Upper-cases `raw`, reads `U` as `T` and refuses anything that is not an IUPAC nucleotide code, naming the first
/// offending position, so that the coordinates of the answer are positions in the caller's own string.
fn clean_bases(raw: &[u8]) -> PyResult<Vec<u8>> {
    let mut out = Vec::with_capacity(raw.len());
    for (i, &b) in raw.iter().enumerate() {
        let u = match b.to_ascii_uppercase() { b'U' => b'T', x => x };
        if !IUPAC.contains(&u) {
            return Err(PyValueError::new_err(format!(
                "position {i}: {:?} is not an IUPAC nucleotide code (strip whitespace and line breaks first)",
                char::from(b)
            )));
        }
        out.push(u);
    }
    Ok(out)
}

/// A molecule as the core holds it, read from a file by `read`.
#[pyclass(frozen, module = "gclab")]
struct Record { inner: Arc<SeqRecord> }

#[pymethods]
impl Record {
    #[getter] fn name(&self) -> &str { &self.inner.name }
    #[getter] fn accession(&self) -> &str { &self.inner.accession }
    #[getter] fn version(&self) -> &str { &self.inner.version }
    #[getter] fn definition(&self) -> &str { &self.inner.definition }
    #[getter] fn circular(&self) -> bool { self.inner.circular }
    /// The bases, upper-case IUPAC letters.
    #[getter] fn sequence(&self) -> String { self.inner.string() }
    /// The number of annotated features in the file.
    #[getter] fn feature_count(&self) -> usize { self.inner.features.len() }
    fn __len__(&self) -> usize { self.inner.bases.len() }
    /// The record in the core's JSON form, as `call` passes records to core methods.
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&*self.inner).map_err(|e| CoreError::new_err(e.to_string()))
    }
    fn __repr__(&self) -> String {
        format!("Record(name={:?}, length={}, circular={})", self.inner.name, self.inner.bases.len(), if self.inner.circular { "True" } else { "False" })
    }
}

/// Reads every record of a sequence file: GenBank, FASTA, SnapGene and the other formats of the GCLab app. The
/// format is told by the content and the extension; topology comes from the file (a FASTA record is linear).
#[pyfunction]
fn read(py: Python<'_>, path: std::path::PathBuf) -> PyResult<Vec<Record>> {
    let records = py.detach(|| seqio::read_all(Path::new(&path))).map_err(|e| CoreError::new_err(e.message.clone()))?;
    Ok(records.into_iter().map(|r| Record { inner: Arc::new(r) }).collect())
}

/// What a gene-finding run keeps for its genes: the molecule (for sequences and translations), the genetic code and
/// the core's whole answer.
struct Run { record: Arc<SeqRecord>, code: i64, prediction: GenePrediction }

/// The ready model a molecule was read with (`mode="auto"` under 100 kb, or `mode="pretrained"`).
#[pyclass(frozen, get_all, module = "gclab")]
struct ReadyModel {
    /// Organism of the genome the model was trained on.
    name: String,
    accession: String,
    /// G+C share of that genome.
    gc: f64,
    /// Chain value of the molecule's genes under this model, in bits; the highest of the models tried.
    value: f64,
    /// How many ready models had the molecule's G+C inside their window and were tried.
    tried: i64,
}

impl ReadyModel {
    fn from(c: &PretrainedChoice) -> Self {
        ReadyModel { name: c.name.clone(), accession: c.accession.clone(), gc: c.gc, value: c.value, tried: c.tried }
    }
}

#[pymethods]
impl ReadyModel {
    fn __repr__(&self) -> String {
        format!("ReadyModel(name={:?}, accession={:?}, gc={}, value={}, tried={})", self.name, self.accession, self.gc, self.value, self.tried)
    }
}

/// One predicted gene. Coordinates are 0-based and half-open like Python slices, on the forward strand:
/// `sequence[start:end]` is the gene of a forward-strand gene and the reverse complement of the gene otherwise.
/// A gene that crosses the origin of a circular molecule has `end < start`.
#[pyclass(frozen, module = "gclab")]
struct Gene { run: Arc<Run>, rejected: bool, index: usize }

impl Gene {
    fn data(&self) -> &genefinder::PredictedGene {
        let p = &self.run.prediction;
        if self.rejected { &p.rejected[self.index] } else { &p.genes[self.index] }
    }
    fn best(&self) -> &GeneStart { &self.data().best }
}

#[pymethods]
impl Gene {
    #[getter] fn start(&self) -> i64 { self.best().orf.start }
    #[getter] fn end(&self) -> i64 { self.best().orf.end }
    /// `1` forward, `-1` reverse.
    #[getter] fn strand(&self) -> i64 { self.best().orf.strand }
    /// Length in bases, stop codon included.
    #[getter] fn length(&self) -> i64 { self.best().orf.length }
    /// Total score in bits.
    #[getter] fn score(&self) -> f64 { self.best().score }
    /// Coding part of the score, in bits.
    #[getter] fn coding(&self) -> f64 { self.best().coding }
    /// Start part of the score (ribosome binding site and start codon), in bits.
    #[getter] fn rbs(&self) -> f64 { self.best().rbs }
    #[getter] fn start_codon(&self) -> &str { &self.best().start_codon }
    /// Spacer between the ribosome binding site and the start codon, if a site was found.
    #[getter] fn rbs_spacer(&self) -> Option<i64> { self.best().site.as_ref().map(|s| s.spacer) }
    /// The genes this one overlaps beyond the allowance, as `strand|start|end`.
    #[getter] fn overlaps(&self) -> Vec<String> { self.data().overlaps.clone() }
    /// Whether the gene was among those the model was trained on.
    #[getter] fn in_training_set(&self) -> bool { self.data().in_training_set }
    /// Whether the gene was set aside (an overlap or a shadow of a better frame) rather than kept.
    #[getter] fn rejected(&self) -> bool { self.rejected }

    /// The gene's bases, 5′ to 3′, stop codon included.
    fn sequence(&self) -> String {
        String::from_utf8_lossy(&self.bases()).into_owned()
    }

    /// The protein, without the stop. The first codon is read as `M` whatever the start codon, as initiator tRNA reads
    /// it; `table` defaults to the genetic code of the search.
    #[pyo3(signature = (table = None))]
    fn translate(&self, table: Option<i64>) -> String {
        let code = GeneticCode::with(table.unwrap_or(self.run.code));
        let b = self.bases();
        let cds = &b[..b.len() - b.len() % 3];
        let mut p = code.translate(cds, false);
        if p.ends_with('*') { p.pop(); }
        if !p.is_empty() { p.replace_range(0..1, "M"); }
        p
    }

    fn __repr__(&self) -> String {
        let o = self.best().orf;
        format!("Gene(start={}, end={}, strand={}, score={:.3})", o.start, o.end, o.strand, self.best().score)
    }
}

impl Gene {
    fn bases(&self) -> Vec<u8> {
        let o = self.best().orf;
        let s = self.run.record.slice(o.start, o.end);
        if o.strand > 0 { s } else { dna::reverse_complement(&s) }
    }
}

/// The genes of one molecule (a sequence of `Gene`), with the set-aside candidates and the model used.
#[pyclass(frozen, sequence, module = "gclab")]
struct Genes { run: Arc<Run> }

#[pymethods]
impl Genes {
    fn __len__(&self) -> usize { self.run.prediction.genes.len() }
    fn __getitem__(&self, i: isize) -> PyResult<Gene> {
        let n = self.run.prediction.genes.len() as isize;
        let k = if i < 0 { i + n } else { i };
        if k < 0 || k >= n { return Err(PyIndexError::new_err("gene index out of range")); }
        Ok(Gene { run: self.run.clone(), rejected: false, index: k as usize })
    }
    /// Candidates set aside: overlaps beyond the allowance and shadows of a better frame.
    #[getter]
    fn rejected(&self) -> Vec<Gene> {
        (0..self.run.prediction.rejected.len()).map(|k| Gene { run: self.run.clone(), rejected: true, index: k }).collect()
    }
    /// The ready model used, or `None` when the molecule was trained on itself.
    #[getter]
    fn ready_model(&self) -> Option<ReadyModel> { self.run.prediction.pretrained.as_ref().map(ReadyModel::from) }
    /// Order of the Markov model of the coding score.
    #[getter]
    fn order(&self) -> i64 { self.run.prediction.model.order }
    /// The core's whole answer as JSON: every start tried, the trained model, the binding sites.
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.run.prediction).map_err(|e| CoreError::new_err(e.to_string()))
    }
    fn __repr__(&self) -> String {
        let p = &self.run.prediction;
        let model = p.pretrained.as_ref().map_or("trained on the molecule".to_string(), |c| format!("ready model {}", c.accession));
        format!("<Genes: {} genes, {} set aside, {}>", p.genes.len(), p.rejected.len(), model)
    }
}

/// The input of `find_genes`: a record from `read`, or bases as `str` or `bytes`.
#[derive(FromPyObject)]
enum Molecule<'py> {
    Record(PyRef<'py, Record>),
    Text(Bound<'py, PyString>),
    Bytes(Bound<'py, PyBytes>),
}

/// Gene finder with fixed settings; one instance can be shared by any number of threads.
#[pyclass(frozen, module = "gclab._core", name = "GeneFinder", subclass)]
struct CoreGeneFinder { settings: GeneFinderSettings }

#[pymethods]
impl CoreGeneFinder {
    /// `settings_json`: an object of the core's setting names (camelCase) and values, laid over the defaults.
    #[new]
    #[pyo3(signature = (settings_json = None))]
    fn new(settings_json: Option<&str>) -> PyResult<Self> {
        let mut v = serde_json::to_value(GeneFinderSettings::default()).map_err(|e| CoreError::new_err(e.to_string()))?;
        if let Some(text) = settings_json {
            let given: serde_json::Value = serde_json::from_str(text).map_err(|e| PyValueError::new_err(e.to_string()))?;
            let given = given.as_object().ok_or_else(|| PyValueError::new_err("settings must be an object"))?;
            for (k, x) in given {
                if v.get(k).is_none() { return Err(PyValueError::new_err(format!("unknown gene-finder setting {k:?}"))); }
                v[k] = x.clone();
            }
        }
        let settings = serde_json::from_value(v).map_err(|e| PyValueError::new_err(format!("gene-finder settings: {e}")))?;
        Ok(CoreGeneFinder { settings })
    }

    /// The settings in force, as the core's JSON object.
    fn settings_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.settings).map_err(|e| CoreError::new_err(e.to_string()))
    }

    /// Finds the genes of one molecule. `circular` is taken from a record and given for a bare sequence. Returns
    /// `None` when the molecule is too short both to train on and for the ready models (`mode="single"` refuses
    /// a molecule too short to train on).
    #[pyo3(signature = (molecule, circular = None))]
    fn find_genes(&self, py: Python<'_>, molecule: Molecule<'_>, circular: Option<bool>) -> PyResult<Option<Genes>> {
        let record = match molecule {
            Molecule::Record(r) => match circular {
                Some(c) if c != r.inner.circular => Arc::new(SeqRecord { circular: c, ..(*r.inner).clone() }),
                _ => r.inner.clone(),
            },
            Molecule::Text(s) => {
                let bases = clean_bases(s.to_cow()?.as_bytes())?;
                Arc::new(SeqRecord { bases, circular: circular.unwrap_or(false), ..SeqRecord::default() })
            }
            Molecule::Bytes(b) => {
                let bases = clean_bases(b.as_bytes())?;
                Arc::new(SeqRecord { bases, circular: circular.unwrap_or(false), ..SeqRecord::default() })
            }
        };
        let cfg = &self.settings;
        let rec = record.clone();
        let outcome = py.detach(move || genefinder::find(&rec, cfg));
        Ok(match outcome {
            GeneFinderOutcome::Predicted { prediction } => {
                Some(Genes { run: Arc::new(Run { record, code: cfg.code, prediction }) })
            }
            GeneFinderOutcome::NotEnoughData { .. } => None,
        })
    }
}

/// Calls any core method by name with its arguments as a JSON array and returns the answer as JSON (the app's door).
#[pyfunction]
fn call_json(py: Python<'_>, method: &str, args_json: &str) -> PyResult<String> {
    let answer = py.detach(|| api::call(method, args_json.as_bytes()));
    match answer {
        Ok(bytes) => String::from_utf8(bytes).map_err(|e| CoreError::new_err(e.to_string())),
        Err(bytes) => {
            let text = String::from_utf8_lossy(&bytes).into_owned();
            let message = serde_json::from_str::<serde_json::Value>(&text)
                .ok()
                .and_then(|v| v.get("message").and_then(|m| m.as_str()).map(str::to_owned))
                .unwrap_or(text);
            Err(CoreError::new_err(message))
        }
    }
}

/// Version of the core.
#[pyfunction]
fn version() -> &'static str { env!("CARGO_PKG_VERSION") }

/// Number of ready gene models built into the core (they are parsed on first use; this call parses them).
#[pyfunction]
fn ready_model_count() -> usize { genefinder::ready_models().len() }

/// The ready gene models as the core embeds them (`{"models": [...]}`), for `gclab.pure`.
#[pyfunction]
fn ready_models_json() -> &'static str { genefinder::READY_MODELS_JSON }

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("CoreError", m.py().get_type::<CoreError>())?;
    m.add_class::<Record>()?;
    m.add_class::<Gene>()?;
    m.add_class::<Genes>()?;
    m.add_class::<ReadyModel>()?;
    m.add_class::<CoreGeneFinder>()?;
    m.add_function(wrap_pyfunction!(read, m)?)?;
    m.add_function(wrap_pyfunction!(call_json, m)?)?;
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(ready_model_count, m)?)?;
    m.add_function(wrap_pyfunction!(ready_models_json, m)?)?;
    Ok(())
}
