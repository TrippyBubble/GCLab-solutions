//! External entry point of the core: a method by name, the arguments a positional JSON array, the result JSON.
//! An error is JSON {"domain": the error type, "value": the case in its Codable encoding, "message": text}.
//!
//! Sequences in the arguments are strings ("ACGT"); binary data is base64 (as JSONEncoder encodes it).

use crate::model::{dna, SeqFeature, SeqRecord};
use crate::{annotation, assembly, consensus, fold, gel, genefinder, msa, num, primers, repeats, rnafold, rnapf, sanger, thermo, thermo::TmConditions};
use crate::{enzymes, genetic_code::GeneticCode, motif, orf, seqio, seqio_formats, snapgene_write, Error};
use base64::Engine;
use serde::{de::DeserializeOwned, Deserialize, Deserializer, Serialize, Serializer};
use std::path::PathBuf;

/// A sequence: a string in JSON, bytes in the core.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Seq(pub Vec<u8>);
impl<'de> Deserialize<'de> for Seq {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> { Ok(Seq(crate::json::ascii::deserialize(d)?)) }
}
impl Seq {
    /// The letters in upper case. Core records keep bases in upper case, but a string may also come from the text of
    /// a file (in a GenBank ORIGIN the bases are lower case), and then the case must not affect the answer — EMBOSS
    /// needle and stretcher fold the case the same way.
    pub fn upper(&self) -> Vec<u8> { self.0.iter().map(|b| b.to_ascii_uppercase()).collect() }
}
impl Serialize for Seq {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> { crate::json::ascii::serialize(&self.0, s) }
}

/// The text of a file in the arguments of a parser: a JSON string or a reference to a binary block
/// {"$b":[offset,length]} (that is how large files are passed in — without escaping a megabyte of text into JSON).
/// Bytes that are not valid UTF-8 are replaced, as in a lossy UTF-8 decoding.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Text(pub String);
impl<'de> Deserialize<'de> for Text {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let b = crate::json::ascii::deserialize(d)?;
        Ok(Text(match String::from_utf8(b) { Ok(s) => s, Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned() }))
    }
}
impl std::ops::Deref for Text { type Target = String; fn deref(&self) -> &String { &self.0 } }

/// Binary data: base64 in JSON.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct B64(pub Vec<u8>);
impl<'de> Deserialize<'de> for B64 {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let s = <std::borrow::Cow<'de, str>>::deserialize(d)?;
        base64::engine::general_purpose::STANDARD.decode(s.as_bytes()).map(B64).map_err(serde::de::Error::custom)
    }
}
impl Serialize for B64 {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        if crate::bin::active() { return s.serialize_bytes(&self.0); }
        s.serialize_str(&base64::engine::general_purpose::STANDARD.encode(&self.0))
    }
}

/// A result with no value — an empty object.
#[derive(Serialize)]
pub struct Unit {}

fn err_json(e: &Error) -> Vec<u8> {
    #[derive(Serialize)]
    struct E<'a> { domain: &'a str, value: &'a serde_json::Value, message: &'a str }
    crate::json::to_vec(&E { domain: &e.domain, value: &e.value, message: &e.message }).unwrap_or_else(|_| e.message.clone().into_bytes())
}

fn args<T: DeserializeOwned>(method: &str, a: &[u8]) -> Result<T, Vec<u8>> {
    // No arguments: "[]" is the empty tuple ().
    let a: &[u8] = if a.iter().filter(|c| !c.is_ascii_whitespace()).eq(b"[]".iter()) { b"null" } else { a };
    crate::lenient::from_slice(a).map_err(|e| err_json(&Error::msg(&format!("{method}: cannot parse the arguments: {e}"))))
}

thread_local! { static BINARY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }

fn out<T: Serialize>(v: &T) -> Result<Vec<u8>, Vec<u8>> {
    let r = if BINARY.with(|b| b.get()) { crate::bin::to_vec(v) } else { crate::json::to_vec(v) };
    r.map_err(|e| err_json(&Error::msg(&format!("cannot write the result: {e}"))))
}

macro_rules! api {
    ($method:ident, $a:ident; $( $name:literal ( $($arg:ident : $t:ty),* ) $(-> ? $body_t:block)? $(=> $body:block)? )* ) => {
        match $method {
            $( $name => {
                #[allow(unused_parens)]
                let ($($arg,)*): ($($t,)*) = args($name, $a)?;
                $( let r: Result<_, Error> = $body_t; let r = r.map_err(|e| err_json(&e))?; out(&r) )?
                $( let r = $body; out(&r) )?
            } )*
            _ => Err(err_json(&Error::msg(&format!("no such core method: {}", $method)))),
        }
    };
}

/// A call whose answer is in binary form (`bin`) — for the host bridge. Errors are still JSON.
pub fn call_binary(method: &str, a: &[u8]) -> Result<Vec<u8>, Vec<u8>> {
    let prev = BINARY.with(|b| b.replace(true));
    let r = call(method, a);
    BINARY.with(|b| b.set(prev));
    r
}

/// Arguments of `genbank.parseLocation`: [location, length] or [location, length, whether the molecule is circular].
/// The third is optional: the earlier two-argument call means a linear molecule and gives the earlier answer.
#[derive(Deserialize)]
struct LocationArgs(String, i64, #[serde(default)] bool);

/// Arguments of `consensus.report`: [reads, molecule] or [reads, molecule, confidence rule].
#[derive(Deserialize)]
struct ReportArgs(Vec<consensus::ReadInput>, SeqRecord, #[serde(default)] consensus::ConsensusOptions);

pub fn call(method: &str, a: &[u8]) -> Result<Vec<u8>, Vec<u8>> {
    // Outside the common table: there the number of arguments is fixed, while here the last one may be omitted.
    // The third argument (the confidence rule) is optional: the earlier two-argument call gives the default rule.
    if method == "consensus.report" {
        let ReportArgs(reads, r, options) = args(method, a)?;
        return out(&consensus::report_with(&reads, &r, options));
    }
    if method == "genbank.parseLocation" {
        let LocationArgs(raw, length, circular) = args(method, a)?;
        return out(&seqio::genbank::parse_location_on(&raw, length, circular).map_err(|e| err_json(&e))?);
    }
    api! { method, a;
        // Core
        "core.version"() => { env!("CARGO_PKG_VERSION") }
        "policy.get"() => { crate::policy::get() }
        "policy.set"(p: crate::policy::Policies) => { crate::policy::set(p); Unit {} }
        "policy.defaults"() => { crate::policy::Policies::DEFAULT }
        "policy.reset"() => { crate::policy::reset(); Unit {} }
        "policy.options"() => { crate::policy::options() }

        // Nucleotides
        "dna.reverseComplement"(s: Seq) => { Seq(dna::reverse_complement(&s.0)) }
        "dna.clean"(s: String) => { Seq(dna::clean(&s)) }
        "dna.gcPercent"(s: Seq) => { dna::gc_percent(&s.0) }
        "dna.oligoMW"(s: Seq) => { dna::oligo_mw(&s.0) }

        // Editing a record
        "record.replace"(r: SeqRecord, x: i64, y: i64, new: Seq) => { let mut r = r; r.replace(x, y, &new.0); r }
        "record.addFeature"(r: SeqRecord, kind: String, name: String, start: i64, end: i64, strand: i64) => {
            let mut r = r; let f = r.add_feature(&kind, &name, start, end, strand); (r, f)
        }
        "record.setOrigin"(r: SeqRecord, pos: i64) => { let mut r = r; r.set_origin(pos); r }
        "record.reverseComplemented"(r: SeqRecord) => { r.reverse_complemented() }

        // Genetic codes
        "geneticCode.all"() => { GeneticCode::all() }
        "geneticCode.translate"(id: i64, s: Seq, to_stop: bool) => { GeneticCode::with(id).translate(&s.0, to_stop) }

        // Files
        "seqio.read"(path: PathBuf) -> ? { seqio::read(&path) }
        "seqio.readAll"(path: PathBuf) -> ? { seqio::read_all(&path) }
        "seqio.write"(r: SeqRecord, path: PathBuf, original: Option<B64>) -> ? { seqio::write(&r, &path, original.as_ref().map(|o| o.0.as_slice())).map(|_| Unit {}) }
        "seqio.parseExtra"(data: B64, ext: String) -> ? { seqio_formats::parse_extra(&data.0, &ext) }
        "seqio.writeExtra"(r: SeqRecord, ext: String) => { seqio_formats::write_extra(&r, &ext) }
        "genbank.parse"(t: Text) -> ? { seqio::genbank::parse_str(&t) }
        "genbank.parseAll"(t: Text) -> ? { seqio::genbank::parse_all(t.as_bytes()) }
        "genbank.write"(r: SeqRecord) => { seqio::genbank::write(&r) }
        "genbank.locationString"(f: SeqFeature) => { seqio::genbank::location_string(&f) }
        "fasta.parse"(t: Text) -> ? { seqio::fasta::parse_str(&t) }
        "fasta.parseAll"(t: Text) -> ? { seqio::fasta::parse_all(t.as_bytes()) }
        "fasta.write"(r: SeqRecord) => { seqio::fasta::write(&r) }
        "snapgene.parse"(data: B64, name: String) -> ? { seqio::snapgene::parse(&data.0, &name) }
        "snapgene.qualifierText"(v: String) => { seqio::snapgene::qualifier_text(&v) }
        "snapgene.write"(r: SeqRecord, original: Option<B64>) -> ? { snapgene_write::write(&r, original.as_ref().map(|o| o.0.as_slice())).map(B64) }
        "snapgene.annotationXML"(r: SeqRecord) => { snapgene_write::annotation_xml(&r) }
        "snapgene.dnaFlags"(r: SeqRecord) => { snapgene_write::dna_flags(&r) }
        "snapgene.xmlAttribute"(t: String) => { snapgene_write::xml_attribute(&t) }
        "snapgene.topStrandRanges"(f: SeqFeature, length: i64, circular: bool) => { snapgene_write::top_strand_ranges(&f, length, circular) }
        "snapgene.primer"(f: SeqFeature, length: i64, circular: bool) => { snapgene_write::primer(&f, length, circular) }
        "gff3.parse"(t: Text) -> ? { seqio_formats::gff3::parse_str(&t) }
        "gff3.parseAll"(t: Text) -> ? { seqio_formats::gff3::parse_all_str(&t) }
        "gff3.write"(r: SeqRecord) => { seqio_formats::gff3::write(&r) }
        "gff3.ontologyTerm"(k: String) => { seqio_formats::gff3::ontology_term(&k) }
        "gff3.featureKey"(t: String) => { seqio_formats::gff3::feature_key(&t) }
        "gff3.escape"(t: String, column: String) => {
            use seqio_formats::gff3::Column;
            seqio_formats::gff3::escape(&t, match column.as_str() { "seqid" => Column::Seqid, "attribute" => Column::Attribute, _ => Column::Other })
        }
        "gff3.unescape"(t: String) => { seqio_formats::gff3::unescape(&t) }
        "embl.parse"(t: Text) -> ? { seqio_formats::embl::parse_str(&t) }
        "embl.parseAll"(t: Text) -> ? { seqio_formats::embl::parse_all(t.as_bytes()) }
        "embl.write"(r: SeqRecord) => { seqio_formats::embl::write(&r) }
        "embl.isHeaderBlock"(b: String) => { seqio_formats::embl::is_header_block(&b) }
        "embl.genBankHeader"(b: Vec<String>) => { seqio_formats::embl::genbank_header(&b) }

        // Enzymes and restriction
        "enzymes.db"() => { enzymes::db() }
        "enzymes.nonRedundant"() => { let mut v: Vec<&String> = enzymes::non_redundant().iter().collect(); v.sort(); v }
        "restriction.sites"(e: enzymes::Enzyme, r: SeqRecord) => { enzymes::sites(&e, &r) }
        "restriction.analyze"(r: SeqRecord, list: Vec<enzymes::Enzyme>) => { enzymes::analyze(&r, &list) }
        "restriction.cutCount"(s: enzymes::Summary, n: i64, circular: bool) => { enzymes::cut_count(&s, n, circular) }
        "restriction.digest"(r: SeqRecord, sites: Vec<enzymes::EnzymeSite>) => { enzymes::digest(&r, &sites) }

        // Reading frames and region search
        "orf.find"(r: SeqRecord, cfg: orf::OrfSettings) => { orf::find(&r, &cfg) }
        "motif.find"(pattern: Seq, r: SeqRecord, limit: i64, both: bool) => { motif::find(&pattern.0, &r, limit, both) }
        "motif.findAmino"(pattern: String, r: SeqRecord, code: i64, both: bool) => { motif::find_amino(&pattern, &r, GeneticCode::with(code), both) }
        "labMath.picomoles"(ng: f64, len: i64, ds: bool) => { motif::lab_math::picomoles(ng, len, ds) }
        "labMath.nanograms"(pm: f64, len: i64, ds: bool) => { motif::lab_math::nanograms(pm, len, ds) }
        "labMath.insertMass"(v: f64, vl: i64, il: i64, ratio: f64) => { motif::lab_math::insert_mass(v, vl, il, ratio) }
        "labMath.takeVolume"(stock: f64, fin: f64, volume: f64) => { motif::lab_math::take_volume(stock, fin, volume) }
        "labMath.resuspend"(nm: f64, c: f64) => { motif::lab_math::resuspend(nm, c) }
        "labMath.concentration"(a: f64, f: f64, d: f64) => { motif::lab_math::concentration(a, f, d) }
        "labMath.purityNote"(r: f64) => { motif::lab_math::purity_note(r) }
        "labMath.copies"(ng: f64, len: i64, ds: bool) => { motif::lab_math::copies(ng, len, ds) }

        // Numbers
        "num.setGroupingSeparator"(sep: String) => { num::set_grouping_separator(&sep); Unit {} }
        "num.format"(v: f64, digits: i64) => { num::format(v, digits) }
        "num.plural"(n: i64, one: String, few: String, many: String) => { num::plural(n, &one, &few, &many) }

        // Thermodynamics
        "thermo.tm"(s: Seq, c: TmConditions) => { thermo::tm(&s.0, &c) }
        "thermo.tmRange"(s: Seq, c: TmConditions) => { thermo::tm_range(&s.0, &c) }
        "thermo.tmBatch"(s: Vec<Seq>, c: TmConditions) => { thermo::tm_batch(&s.into_iter().map(|x| x.0).collect::<Vec<_>>(), &c) }
        "thermo.longSeqTm"(s: Seq, c: TmConditions) => { thermo::long_seq_tm(&s.0, &c) }
        "thermo.dG"(s: Seq) => { thermo::dg(&s.0) }
        "thermo.dGRange"(s: Seq) => { thermo::dg_range(&s.0) }
        "thermo.endStability"(s: Seq, bases: i64) => { thermo::end_stability(&s.0, bases.max(0) as usize) }
        "thermo.isSymmetric"(s: Seq) => { thermo::is_symmetric(&s.0) }
        "thermo.divalentToMonovalent"(d: f64, n: f64) => { thermo::divalent_to_monovalent(d, n) }
        "thermo.hairpinLoopDG"(n: i64) => { fold::hairpin_loop_dg(n) }
        "thermo.hairpin"(s: Seq, c: TmConditions) => { fold::hairpin(&s.0, &c) }
        "thermo.dimer"(a: Seq, b: Option<Seq>, c: TmConditions) => { fold::dimer(&a.0, b.as_ref().map(|x| x.0.as_slice()), &c) }
        "thermo.binding"(p: Seq, t: Seq, c: TmConditions) => { fold::binding(&p.0, &t.0, &c) }
        "dpal.align"(x: Seq, y: Seq, local: bool) => { thermo::dpal::align(&x.0, &y.0, if local { thermo::dpal::Mode::Local } else { thermo::dpal::Mode::GlobalEnd }) }
        "dpal.selfComplementarity"(s: Seq) => { thermo::dpal::self_complementarity(&s.0) }
        "dpal.pairComplementarity"(a: Seq, b: Seq) => { thermo::dpal::pair_complementarity(&a.0, &b.0) }

        // Primers and PCR
        "primer.analyze"(s: Seq, annealing: Option<Seq>, target: Option<Seq>, c: TmConditions) => {
            primers::PrimerReport::analyze(&s.0, annealing.as_ref().map(|x| x.0.as_slice()), target.as_ref().map(|x| x.0.as_slice()), &c)
        }
        "primer.warnings"(r: primers::PrimerReport) => { r.warnings() }
        "pcr.sites"(p: Seq, r: SeqRecord, min3: i64, mm: i64) => { primers::sites(&p.0, &r, min3, mm) }
        "pcr.target"(site: primers::PrimerSite, r: SeqRecord) => { Seq(primers::target(&site, &r)) }
        "pcr.products"(f: Seq, rv: Seq, r: SeqRecord, min3: i64, mm: i64, max_len: i64) => { primers::products(&f.0, &rv.0, &r, min3, mm, max_len) }
        "pcr.closedCircle"(p: primers::Product, r: SeqRecord) => { primers::closed_circle(&p, &r) }
        "primers.parseList"(text: String) => { primers::parse_list(&text) }
        "primers.parsePairs"(text: String) => { primers::parse_pairs(&text) }
        "primerDesign.candidates"(t: Seq, s: primers::PrimerDesignSettings, c: TmConditions) => { primers::candidates(&t.0, &s, &c) }
        "primerDesign.pair"(region: Seq, s: primers::PrimerDesignSettings, c: TmConditions) => { primers::pair(&region.0, &s, &c) }
        "primerDesign.pairs"(region: Seq, s: primers::PrimerDesignSettings, c: TmConditions, limit: i64) => { primers::pairs(&region.0, &s, &c, limit.clamp(0, 64) as usize) }
        "primerDesign.pairOnRecord"(r: SeqRecord, start: i64, end: i64, s: primers::PrimerDesignSettings, c: TmConditions) => { primers::pair_on_record(&r, start, end, &s, &c) }

        // RNA
        "rnafold.turner2004"() => { rnafold::turner2004() }
        "rnafold.dnaSantaLucia2004"(c: Option<TmConditions>, mb: Option<rnafold::Multibranch>) => { rnafold::dna_santalucia2004(c.as_ref(), mb) }
        "rnafold.fold"(s: Seq, p: rnafold::Parameters, o: rnafold::Options) => { rnafold::fold(&s.0, &p, &o, &mut crate::progress::report) }
        "rnafold.ensemble"(s: Seq, p: rnafold::Parameters, o: rnapf::EnsembleOptions) => { rnapf::fold_ensemble(&s.0, &p, &o, &mut crate::progress::report) }
        "rnafold.energy"(pairs: Vec<fold::BasePair>, s: Seq, p: rnafold::Parameters) => { rnafold::energy(&pairs, &s.0, &p) }
        "rnafold.loopKey"(s: Seq) => { rnafold::loop_key(&s.0) }
        "rnafold.dotBracket"(n: i64, pairs: Vec<fold::BasePair>) => { rnafold::dot_bracket(n, &pairs) }

        // Annotation and comparison
        "annotation.library"() => { annotation::library() }
        "annotation.annotate"(r: SeqRecord, elements: Option<Vec<annotation::KnownElement>>, s: annotation::AnnotatorSettings) => {
            annotation::annotate(&r, elements.as_deref().unwrap_or(annotation::library()), &s)
        }
        "annotation.features"(hits: Vec<annotation::AnnotationHit>, n: i64) => { annotation::features(&hits, n) }
        "annotation.uninformative"(n: String) => { annotation::uninformative(&n) }
        "annotation.looksLikeVectorName"(n: String) => { annotation::looks_like_vector_name(&n) }
        "annotation.featureType"(e: annotation::KnownElement) => { annotation::feature_type(&e) }
        "annotation.tidy"(n: String) => { annotation::tidy(&n) }
        "compare.align"(x: Seq, y: Seq, max_length: i64) => { annotation::align(&x.upper(), &y.upper(), max_length) }

        // Multiple alignment
        "msa.align"(inputs: Vec<msa::Input>, s: msa::Settings) -> ? { msa::align(&inputs, &s) }
        "msa.summarize"(rows: Vec<Seq>) => { msa::summarize(&rows.into_iter().map(|r| r.0).collect::<Vec<_>>()) }
        "msa.identity"(x: Seq, y: Seq) => { msa::identity(&x.upper(), &y.upper()) }
        "msa.differences"(a: msa::MultipleAlignment, row: i64, reference: Option<i64>) => { a.differences(row, reference) }
        "msa.newick"(t: msa::Tree, names: Option<Vec<String>>) => { t.newick(names.as_deref()) }
        "msa.guideTree"(d: Vec<Vec<f64>>) => { msa::guide_tree(&d) }
        "msa.treeWeights"(t: msa::Tree, n: i64, floor: f64) => { msa::tree_weights(&t, n as usize, floor) }
        "msa.rawTreeWeights"(t: msa::Tree, n: i64) => { msa::raw_tree_weights(&t, n as usize) }
        "msa.neighbourJoining"(d: Vec<Vec<f64>>) => { msa::neighbour_joining(&d) }
        "msa.orientations"(identity: Vec<Vec<f64>>, flips: Vec<Vec<bool>>) => { msa::orientations(&identity, &flips) }

        // Repeats
        "repeats.find"(r: SeqRecord, s: repeats::RepeatSettings) => { repeats::find(&r, &s) }
        "repeats.effectiveSeed"(s: repeats::RepeatSettings) => { s.effective_seed() }
        "repeats.dotPlot"(x: SeqRecord, other: Option<SeqRecord>, w: i64, h: i64, word: i64, both: bool) => { repeats::dot_plot(&x, other.as_ref(), w, h, word, both) }

        // Gene finding
        "genes.find"(r: SeqRecord, c: genefinder::GeneFinderSettings) => { genefinder::find(&r, &c) }
        "genes.train"(r: SeqRecord, c: genefinder::GeneFinderSettings) => { genefinder::train(&r, &c) }
        "genes.bindingSite"(o: orf::Orf, r: SeqRecord, c: genefinder::GeneFinderSettings) => { genefinder::binding_site(&o, &r, &c) }
        "genes.spacingFactor"(s: i64, c: genefinder::GeneFinderSettings) => { genefinder::spacing_factor(s, &c) }
        "genes.score"(m: genefinder::CodingModel, o: orf::Orf, r: SeqRecord) => { m.score(&o, &r) }

        // Assembly
        "assembly.digest"(r: SeqRecord, list: Vec<enzymes::Enzyme>) => { assembly::digest(&r, &list) }
        "assembly.ligate"(parts: Vec<assembly::AssemblyPart>) => { assembly::ligate(&parts) }
        "assembly.cloneByLigation"(parts: Vec<assembly::AssemblyPart>) => { assembly::clone_by_ligation(&parts) }
        "assembly.cloneByOverlap"(parts: Vec<assembly::AssemblyPart>, lo: i64, hi: i64, c: TmConditions) => { assembly::clone_by_overlap(&parts, lo, hi, &c) }
        "assembly.overlap"(parts: Vec<assembly::AssemblyPart>, lo: i64, hi: i64, c: TmConditions) => { assembly::overlap(&parts, lo, hi, &c) }
        "assembly.goldenGate"(inputs: Vec<SeqRecord>, e: enzymes::Enzyme) => { assembly::golden_gate(&inputs, &e) }
        "assembly.partsByPcr"(rows: Vec<assembly::PcrPart>, min3: i64, mismatches: i64, max_length: i64) => { assembly::parts_by_pcr(&rows, min3, mismatches, max_length) }
        "assembly.canonical"(s: Seq, circular: bool) => { Seq(assembly::canonical(&s.0, circular)) }
        "assembly.piece"(r: SeqRecord, start: i64, length: i64) => { assembly::piece(&r, start, length) }
        "assembly.ligation"(a: assembly::DnaEnd, b: assembly::DnaEnd) => { assembly::ligation(&a, &b) }

        // Sanger and consensus
        "abif.parse"(data: B64) -> ? { sanger::parse(&data.0) }
        "abif.write"(t: sanger::SangerTrace) => { B64(sanger::write(&t)) }
        "sanger.reference"(r: SeqRecord, longest: i64) => { crate::handles::put(sanger::Reference::new(&r, longest)) }
        "sanger.dropReference"(id: u64) => { crate::handles::drop_handle(id); Unit {} }
        "sanger.align"(t: sanger::SangerTrace, reference: u64, threshold: Option<i64>) -> ? {
            crate::handles::get::<sanger::Reference>(reference).ok_or_else(|| Error::msg("the sequence handle has already been released"))
                .map(|rf| match threshold { Some(t0) => sanger::align_trimmed(&t, &rf, t0), None => sanger::align(&t, &rf) })
        }
        "sanger.alignOnce"(t: sanger::SangerTrace, r: SeqRecord, threshold: Option<i64>) => {
            let rf = sanger::Reference::new(&r, t.bases.len() as i64);
            match threshold { Some(t0) => sanger::align_trimmed(&t, &rf, t0), None => sanger::align(&t, &rf) }
        }
        "sanger.goodRange"(t: sanger::SangerTrace, threshold: i64) => { t.good_range(threshold) }
        "sanger.referenceSpan"(a: sanger::ReadAlignment, w0: i64, w1: i64, len: i64, n: i64) => { sanger::reference_span(&a, w0, w1, len, n) }
        "consensus.positions"(reads: Vec<consensus::ReadInput>, r: SeqRecord, lo: i64, hi: i64) => { consensus::positions(&reads, &r, lo, hi) }
        "consensus.markdown"(rep: consensus::ConsensusReport, r: SeqRecord, reads: Vec<consensus::ReadInput>, date: (i64, i64, i64)) => { consensus::markdown(&rep, &r, &reads, date) }

        // Gel
        "gel.ladders"() => { gel::ladders() }
        "gel.parseBands"(s: String) => { gel::parse_bands(&s) }
        "gel.position"(size: f64, sizes: Vec<f64>) => { gel::position(size, &sizes) }

        // CRISPR, qPCR, overlap-extension PCR
        "crispr.guides"(r: SeqRecord, s: crate::crispr::CrisprSettings) => { crate::crispr::guides(&r, &s) }
        "crispr.offTargets"(spacer: Seq, r: SeqRecord, s: crate::crispr::CrisprSettings) => { crate::crispr::off_targets(&spacer.0, &r, &s) }
        "crispr.guidesNear"(position: i64, r: SeqRecord, window: i64, s: crate::crispr::CrisprSettings) => { crate::crispr::guides_near(position, &r, window, &s) }
        "qpcr.assaysIn"(r: SeqRecord, start: i64, end: i64, s: crate::qpcr::QpcrSettings) => { crate::qpcr::assays_in(&r, start, end, &s) }
        "qpcr.assays"(r: SeqRecord, s: crate::qpcr::QpcrSettings) => { crate::qpcr::assays(&r, &s) }
        "qpcr.probe"(amp: Seq, f: Seq, rv: Seq, s: crate::qpcr::QpcrProbeSettings, c: TmConditions) => { crate::qpcr::probe(&amp.0, &f.0, &rv.0, &s, &c) }
        "overlapPCR.design"(fragments: Vec<crate::overlap_pcr::Fragment>, s: crate::overlap_pcr::Settings) => { crate::overlap_pcr::design(&fragments, &s) }

        // Codons and protein
        "codon.library"() => { crate::codon::library().clone() }
        "codon.cai"(u: crate::codon::CodonUsage, s: Seq, code: i64) => { u.cai(&s.0, GeneticCode::with(code)) }
        "codon.problems"(s: Seq, cfg: crate::codon::OptimizerSettings) => { crate::codon::problems(&s.0, &cfg) }
        "codon.optimize"(s: Seq, cfg: crate::codon::OptimizerSettings) -> ? { crate::codon::optimize(&s.0, &cfg) }
        "protein.clean"(p: Seq) => { Seq(crate::protein::clean(&p.0)) }
        "protein.analyze"(p: Seq) => { crate::protein::analyze(&p.0) }
        "protein.mass"(p: Seq, mono: bool) => { crate::protein::mass(&p.0, mono) }
        "protein.formula"(p: Seq) => { crate::protein::formula(&p.0) }
        "protein.charge"(p: Seq, ph: f64) => { crate::protein::charge(&p.0, ph) }
        "protein.isoelectricPoint"(p: Seq) => { crate::protein::isoelectric_point(&p.0) }
        "protein.extinction"(p: Seq, oxidized: bool) => { crate::protein::extinction(&p.0, oxidized) }
        "protein.absorbance"(p: Seq, oxidized: bool) => { crate::protein::absorbance(&p.0, oxidized) }
        "protein.gravy"(p: Seq) => { crate::protein::gravy(&p.0) }
        "protein.aliphaticIndex"(p: Seq) => { crate::protein::aliphatic_index(&p.0) }
        "protein.hydropathyProfile"(p: Seq, window: i64) => { crate::protein::hydropathy_profile(&p.0, window) }
        "protein.cdsProtein"(f: SeqFeature, r: SeqRecord) => { crate::protein::cds_protein(&f, &r) }
        "protein.aminoAcids"() => { crate::protein::amino_acids() }
        "protein.hydropathyOf"(letter: i64) => { u8::try_from(letter).ok().and_then(crate::protein::hydropathy_of) }

        // Methylation and buffers
        "methylation.positions"(r: SeqRecord) => { crate::methylation::methylated_positions(&r) }
        "methylation.check"(site: enzymes::EnzymeSite, r: SeqRecord, marks: Option<crate::methylation::Marks>) => {
            let marks = marks.unwrap_or_else(|| crate::methylation::methylated_positions(&r));
            crate::methylation::check(&site, &r, &marks)
        }
        "methylation.analyze"(r: SeqRecord, list: Vec<enzymes::Enzyme>) => { crate::methylation::analyze(&r, &list) }
        "digestBuffers.parse"(data: B64) -> ? { crate::digest_buffers::parse(&data.0) }
        "digestBuffers.parseCSV"(text: String) -> ? { crate::digest_buffers::parse_csv(&text) }
        "digestBuffers.parseJSON"(text: String) -> ? { crate::digest_buffers::parse_json(&text) }
        "digestBuffers.advise"(names: Vec<String>, table: crate::digest_buffers::DigestBufferTable) => { crate::digest_buffers::advise(&names, &table) }

        // Cloning, mutagenesis, clone comparison, sequencing plan
        "cloning.candidates"(rq: crate::cloning_strategy::Request) => { crate::cloning_strategy::candidates(&rq) }
        "mutagenesis.design"(r: SeqRecord, e: crate::mutagenesis::Edit, s: crate::mutagenesis::Settings, c: TmConditions) => { crate::mutagenesis::design(&r, &e, &s, &c) }
        "mutagenesis.apply"(e: crate::mutagenesis::Edit, r: SeqRecord) => { crate::mutagenesis::apply(&e, &r) }
        "mutagenesis.assemblyPrimers"(parts: Vec<assembly::AssemblyPart>, style: crate::mutagenesis::PrimerStyle, c: TmConditions, tm: f64) => {
            crate::mutagenesis::assembly_primers(&parts, &style, &c, tm)
        }
        "mutagenesis.overhangs"(count: i64, used: Vec<Vec<u8>>) => { crate::mutagenesis::overhangs(count, &used) }
        "cloneCompare.compare"(reference: SeqRecord, clones: Vec<SeqRecord>, s: crate::clone_compare::Settings) => { crate::clone_compare::compare(&reference, &clones, &s) }
        "cloneCompare.row"(clone: SeqRecord, index: i64, reference: SeqRecord, s: crate::clone_compare::Settings) => { crate::clone_compare::row(&clone, index, &reference, &s) }
        "cloneCompare.markdown"(summary: crate::clone_compare::CloneSummary, date: (i64, i64, i64)) => { crate::clone_compare::markdown(&summary, date) }
        "sequencing.readStatistics"(traces: Vec<sanger::SangerTrace>, threshold: Option<i64>) => { crate::sequencing_plan::read_statistics(&traces, threshold) }
        "sequencing.plan"(r: SeqRecord, s: crate::sequencing_plan::Settings) => { crate::sequencing_plan::plan(&r, &s) }

        // Profiles
        "profiles.all"(r: SeqRecord, c: crate::profiles::ProfileSettings) => { crate::profiles::all(&r, &c) }
        "profiles.gc"(r: SeqRecord, c: crate::profiles::ProfileSettings) => { crate::profiles::gc(&r, &c) }
        "profiles.gcSkew"(r: SeqRecord, c: crate::profiles::ProfileSettings) => { crate::profiles::gc_skew(&r, &c) }
        "profiles.cumulativeSkew"(r: SeqRecord, c: crate::profiles::ProfileSettings) => { crate::profiles::cumulative_skew(&r, &c) }
        "profiles.complexity"(r: SeqRecord, c: crate::profiles::ProfileSettings) => { crate::profiles::complexity(&r, &c) }
        "profiles.maxComplexity"(window: i64, word: i64) => { crate::profiles::max_complexity(window, word) }
        "profiles.tm"(r: SeqRecord, c: crate::profiles::ProfileSettings) => { crate::profiles::tm(&r, &c) }
        "profiles.summary"(p: Vec<crate::profiles::SeqProfile>, c: crate::profiles::ProfileSettings) => { crate::profiles::summary(&p, &c) }
    }
}
