//! GCLab engine: the one door from the window to the GCLab core.
//!
//! `call(method, params)` takes a method name and its arguments as JSON and answers JSON. Methods named
//! `app.*` belong to GCLab itself (opening files, the built-in examples, defaults, the restriction summary the
//! map and the enzyme list need); every other name goes straight to `gclab_core::api::call`, whose arguments
//! are a positional JSON array (see `api.rs` in the core for the method table).
//!
//! The Tauri shell (`src-tauri`) and the browser bridge (`crates/devserver`) only pass calls through: no logic
//! of the app lives there or in the TypeScript UI.

use gclab_core::{annotation, enzymes, SeqRecord};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

mod defaults;
mod docs;
mod files;
mod methyl;
mod mutagen;
mod ncbi;
mod pcr;
mod search;

/// What a failed call answers: a short Russian text for the user, plus the core's own error when there is one.
#[derive(Debug, Clone, Serialize)]
pub struct CallError {
    pub message: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub core: Option<Value>,
}

impl CallError {
    pub fn msg(m: impl Into<String>) -> Self { CallError { message: m.into(), core: None } }
}

impl std::fmt::Display for CallError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { f.write_str(&self.message) }
}

pub const APP_VERSION: &str = env!("CARGO_PKG_VERSION");

/// The examples that ship inside the core (`gclab-core/data`); a new project folder starts with them.
pub(crate) const EXAMPLE_PUC19: &str = include_str!("../../../core/gclab-core/data/demo_pUC19.gb");
pub(crate) const EXAMPLE_PBR322: &str = include_str!("../../../core/gclab-core/data/demo_pBR322.gb");

/// Every call goes through `catch_unwind`: a panic in the core or in a handler here used to take down the
/// whole window (the release profile unwinds, so the process aborted on the way out of the FFI boundary).
/// Now it comes back as an ordinary error and the user keeps their document open. The panic itself is still
/// printed by the default hook, so it stays diagnosable in the log.
pub fn call(method: &str, params: Value) -> Result<Value, CallError> {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| dispatch(method, params))) {
        Ok(r) => r,
        Err(e) => {
            let what = e.downcast_ref::<&str>().map(|s| s.to_string())
                .or_else(|| e.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown reason".to_string());
            Err(CallError { message: format!("{method}: internal error ({what})"), core: None })
        }
    }
}

fn dispatch(method: &str, params: Value) -> Result<Value, CallError> {
    if method.starts_with("fs.") { return files::call(method, params); }
    if method.starts_with("doc.") { return docs::call(method, params); }
    if method.starts_with("search.") { return search::call(method, params); }
    match method {
        "app.version" => Ok(json!({ "app": APP_VERSION, "core": core_version(), "enzymes": enzymes::db().version })),
        "app.annotate" => {
            // Known elements (promoters, resistance genes, origins…) found by the core's annotator with its
            // default settings and built-in library, returned as features ready to add to the record.
            let (record,): (Value,) = args(method, params)?;
            let r = record_of(record)?;
            let hits = annotation::annotate(&r, annotation::library(), &annotation::AnnotatorSettings::default());
            Ok(serde_json::to_value(annotation::features(&hits, r.bases.len() as i64)).map_err(|e| CallError::msg(e.to_string()))?)
        }
        // The annotator's hits with the two things the UI shows beside them (the feature type and whether the
        // element lay exactly), and the size of the library they came from.
        "app.annotationHits" => {
            let (record, settings): (Value, annotation::AnnotatorSettings) = args(method, params)?;
            let r = record_of(record)?;
            let hits = annotation::annotate(&r, annotation::library(), &settings);
            let rows: Vec<Value> = hits.iter()
                .map(|h| json!({ "hit": h, "type": annotation::feature_type(&h.element), "exact": h.exact() }))
                .collect();
            Ok(json!({ "library": annotation::library().len(), "hits": rows }))
        }
        "app.extensions" => Ok(json!({ "sequence": files::SEQUENCE_EXT, "trace": files::TRACE_EXT })),
        "app.defaults" => Ok(defaults::all()),
        "app.cutters" => {
            let (record, keep): (Value, usize) = args(method, params)?;
            cutters(record, keep)
        }
        "app.translations" => {
            let (record,): (Value,) = args(method, params)?;
            Ok(docs::translations(&record_of(record)?))
        }
        "app.enzymes" => Ok(enzyme_list()),
        "app.featureBases" => {
            // The bases of a feature in its own orientation (segments joined, the reverse strand complemented).
            let (record, feature): (Value, gclab_core::SeqFeature) = args(method, params)?;
            let r = record_of(record)?;
            Ok(json!(String::from_utf8_lossy(&r.sequence_of(&feature)).into_owned()))
        }
        "app.methylation" => {
            let (record, names, strain): (Value, Option<Vec<String>>, Vec<gclab_core::methylation::Methylase>) = args(method, params)?;
            methyl::scan(record, names, strain)
        }
        // What an AI assistant needs to start GCLab as an MCP server: the path of this very program and the
        // ready-made block for the assistant's configuration file. The Settings page shows it to copy.
        "app.mcp" => Ok(mcp_config()),
        "app.bufferTemplate" => Ok(json!(include_str!("../../../core/gclab-core/data/digest_buffers_template.csv"))),
        "app.primer" => {
            let (seq, record, c): (String, Value, gclab_core::thermo::TmConditions) = args(method, params)?;
            pcr::primer(seq, record, c)
        }
        "app.pcr" => {
            let (f, r, record, c): (String, String, Value, gclab_core::thermo::TmConditions) = args(method, params)?;
            pcr::pair(f, r, record, c)
        }
        "app.pcrRecord" => {
            let (record, product, f, r): (Value, Value, String, String) = args(method, params)?;
            pcr::product_record(record, product, f, r)
        }
        "app.pcrCircle" => {
            let (record, product): (Value, Value) = args(method, params)?;
            pcr::circle(record, product)
        }
        "app.mutagenesis" => {
            let (record, spec, scheme, target_tm, c): (Value, mutagen::Spec, Value, f64, gclab_core::thermo::TmConditions) = args(method, params)?;
            mutagen::design(record, spec, scheme, target_tm, c)
        }
        "app.mutant" => {
            let (record, edit, position): (Value, gclab_core::mutagenesis::Edit, i64) = args(method, params)?;
            mutagen::mutant(record, edit, position)
        }
        "app.batch" => {
            // Many small calls in one round trip (band positions of a gel, Tm of a list of oligos): each
            // answers `{ok}` or `{error}` at its own place.
            let (calls,): (Vec<(String, Value)>,) = args(method, params)?;
            Ok(Value::Array(calls.into_iter().map(|(m, p)| match call(&m, p) {
                Ok(v) => json!({ "ok": v }),
                Err(e) => json!({ "error": e.to_string() }),
            }).collect()))
        }
        "ncbi.fetch" => {
            let (accession, folder): (String, std::path::PathBuf) = args(method, params)?;
            ncbi::fetch(&accession, &folder)
        }
        _ => core_call(method, &params),
    }
}

pub(crate) fn record_of(v: Value) -> Result<SeqRecord, CallError> {
    serde_json::from_value(v).map_err(|e| CallError::msg(format!("cannot parse the record: {e}")))
}

fn core_version() -> String {
    gclab_core::api::call("core.version", b"[]").ok().and_then(|b| serde_json::from_slice::<String>(&b).ok()).unwrap_or_default()
}

/// A call to the core: arguments as a positional array, the answer parsed back to JSON.
fn core_call(method: &str, params: &Value) -> Result<Value, CallError> {
    let a = match params {
        Value::Null => b"[]".to_vec(),
        Value::Array(_) => serde_json::to_vec(params).map_err(|e| CallError::msg(e.to_string()))?,
        other => serde_json::to_vec(&[other]).map_err(|e| CallError::msg(e.to_string()))?,
    };
    match gclab_core::api::call(method, &a) {
        Ok(bytes) => serde_json::from_slice(&bytes).map_err(|e| CallError::msg(format!("{method}: cannot parse the core’s answer: {e}"))),
        Err(bytes) => {
            let v: Value = serde_json::from_slice(&bytes).unwrap_or_else(|_| json!({ "message": String::from_utf8_lossy(&bytes) }));
            let message = v.get("message").and_then(Value::as_str).unwrap_or("The core returned an error").to_string();
            Err(CallError { message, core: Some(v) })
        }
    }
}

pub(crate) fn core_err(e: gclab_core::Error) -> CallError {
    CallError { message: e.message.clone(), core: Some(json!({ "domain": e.domain, "value": e.value, "message": e.message })) }
}

pub(crate) fn args<T: for<'de> Deserialize<'de>>(method: &str, params: Value) -> Result<T, CallError> {
    serde_json::from_value(params).map_err(|e| CallError::msg(format!("{method}: cannot parse the arguments: {e}")))
}

pub(crate) fn b64_decode(s: &str) -> Option<Vec<u8>> {
    let t = |c: u8| -> Option<u32> {
        Some(match c { b'A'..=b'Z' => c - b'A', b'a'..=b'z' => c - b'a' + 26, b'0'..=b'9' => c - b'0' + 52, b'+' => 62, b'/' => 63, _ => return None } as u32)
    };
    let clean: Vec<u8> = s.bytes().filter(|c| !c.is_ascii_whitespace() && *c != b'=').collect();
    let mut out = Vec::with_capacity(clean.len() * 3 / 4);
    for chunk in clean.chunks(4) {
        let mut acc = 0u32;
        for (i, &c) in chunk.iter().enumerate() { acc |= t(c)? << (18 - 6 * i); }
        let bytes = [(acc >> 16) as u8, (acc >> 8) as u8, acc as u8];
        out.extend_from_slice(&bytes[..chunk.len().saturating_sub(1)]);
    }
    Some(out)
}

pub(crate) fn b64_encode(data: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for chunk in data.chunks(3) {
        let acc = (chunk[0] as u32) << 16 | (*chunk.get(1).unwrap_or(&0) as u32) << 8 | *chunk.get(2).unwrap_or(&0) as u32;
        out.push(T[(acc >> 18) as usize & 63] as char);
        out.push(T[(acc >> 12) as usize & 63] as char);
        out.push(if chunk.len() > 1 { T[(acc >> 6) as usize & 63] as char } else { '=' });
        out.push(if chunk.len() > 2 { T[acc as usize & 63] as char } else { '=' });
    }
    out
}

/// A record as the UI sees it: the core's own JSON form.
pub(crate) fn r_json(r: &SeqRecord) -> Result<Value, CallError> {
    serde_json::to_value(r).map_err(|e| CallError::msg(e.to_string()))
}

/// Every enzyme of the REBASE table with its sites on the record: what the map labels, the sequence view and
/// the enzyme list show. The core finds the sites; this adds the cut count and the flags the lists filter by
/// (`common`: the short list of popular cloning enzymes; `unique`: one enzyme per recognition site, so
/// isoschizomers are not repeated; `methyl`: cuts only methylated DNA). Molecules over 2 000 000 bp get only
/// the common enzymes, as in GCLab. Sites of an enzyme that cuts more than `keep` times are left out of the
/// answer (`omitted`), so a genome does not send millions of sites to the window; `restriction.sites` gives
/// them when they are needed.
fn cutters(record: Value, keep: usize) -> Result<Value, CallError> {
    let r = record_of(record)?;
    let db = enzymes::db();
    let n = r.bases.len() as i64;
    let reduced = n > 2_000_000;
    let list: Vec<enzymes::Enzyme> = if reduced {
        db.enzymes.iter().filter(|e| enzymes::COMMON_NAMES.contains(&e.name.as_str())).cloned().collect()
    } else {
        db.enzymes.clone()
    };
    let unique = enzymes::non_redundant();
    let summaries = enzymes::analyze(&r, &list);
    let mut out: Vec<Value> = summaries
        .iter()
        .map(|s| {
            let count = enzymes::cut_count(s, n, r.circular);
            let omitted = s.sites.len() > keep;
            let cuts: Vec<i64> = if omitted { vec![] } else {
                let mut v: Vec<i64> = s.sites.iter().flat_map(|x| x.cuts.iter().map(|c| if r.circular && n > 0 { c.top.rem_euclid(n) } else { c.top })).collect();
                v.sort_unstable();
                v.dedup();
                v
            };
            let o = s.enzyme.overhang();
            let overhang = json!({ "kind": o.0, "length": o.1 });
            json!({
                "name": s.enzyme.name,
                "site": s.enzyme.site_string(),
                "notation": s.enzyme.notation(),
                "overhang": overhang,
                "enzyme": s.enzyme,
                "suppliers": s.enzyme.suppliers,
                "common": enzymes::COMMON_NAMES.contains(&s.enzyme.name.as_str()),
                "unique": unique.contains(&s.enzyme.name),
                "methyl": s.enzyme.methylation_dependent(),
                "palindromic": s.enzyme.palindromic(),
                "count": count,
                "cuts": cuts,
                "sites": if omitted { &[][..] } else { &s.sites[..] },
                "omitted": omitted,
            })
        })
        .collect();
    out.sort_by(|a, b| a["name"].as_str().unwrap_or("").to_lowercase().cmp(&b["name"].as_str().unwrap_or("").to_lowercase()));
    Ok(json!({ "enzymes": out, "suppliers": db.suppliers, "dbVersion": db.version, "reduced": reduced }))
}

/// The settings an AI assistant needs to run `GCLab --mcp`: the program's own path, the project folder, and
/// the `mcpServers` block most assistants read, ready to paste. The folder is passed as `GCLAB_FOLDER` so the
/// assistant reads the same folder as the window, wherever the user keeps it. The server itself lives in
/// `crates/mcp`, which is built on this engine, so nothing here knows about it beyond the `--mcp` switch.
fn mcp_config() -> Value {
    let command = std::env::current_exe().map(|p| p.display().to_string()).unwrap_or_else(|_| "GCLab".into());
    let folder = files::default_folder().display().to_string();
    // Written out rather than built with json!, so that the block reads in the order a person expects
    // (command, then arguments, then folder) instead of the alphabetical order a map would give.
    let config = format!(
        "{{\n  \"mcpServers\": {{\n    \"gclab\": {{\n      \"command\": {},\n      \"args\": [\"--mcp\"],\n      \"env\": {{ \"GCLAB_FOLDER\": {} }}\n    }}\n  }}\n}}",
        Value::from(command.clone()), Value::from(folder.clone())
    );
    json!({
        "command": command,
        "args": ["--mcp"],
        "folder": folder,
        "config": config,
    })
}

/// Every enzyme of the database with its notation, for pickers that do not depend on a molecule (sites to
/// avoid in codon optimisation, the type IIS enzyme of Golden Gate).
fn enzyme_list() -> Value {
    let db = enzymes::db();
    let unique = enzymes::non_redundant();
    let mut out: Vec<Value> = db
        .enzymes
        .iter()
        .map(|e| {
            let o = e.overhang();
            json!({
                "name": e.name,
                "site": e.site_string(),
                "notation": e.notation(),
                "overhang": { "kind": o.0, "length": o.1 },
                "common": enzymes::COMMON_NAMES.contains(&e.name.as_str()),
                "unique": unique.contains(&e.name),
                "palindromic": e.palindromic(),
                "enzyme": e,
            })
        })
        .collect();
    out.sort_by(|a, b| a["name"].as_str().unwrap_or("").to_lowercase().cmp(&b["name"].as_str().unwrap_or("").to_lowercase()));
    Value::Array(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gclab_core::seqio;

    fn puc19() -> Value { serde_json::to_value(seqio::genbank::parse_str(EXAMPLE_PUC19).unwrap()).unwrap() }

    #[test]
    fn finds_cutters_and_annotates() {
        let rec = puc19();
        assert_eq!(rec["circular"], json!(true));
        assert_eq!(rec["bases"].as_str().map(str::len), Some(2686));
        let c = call("app.cutters", json!([rec.clone(), 500])).unwrap();
        let eco = c["enzymes"].as_array().unwrap().iter().find(|e| e["name"] == "EcoRI").unwrap();
        assert_eq!(eco["count"], json!(1));
        assert_eq!(eco["common"], json!(true));
        // with a low limit, a frequent cutter keeps its count but its sites are left out
        let few = call("app.cutters", json!([rec.clone(), 1])).unwrap();
        let hae = few["enzymes"].as_array().unwrap().iter().find(|e| e["name"] == "HaeIII").unwrap();
        assert_eq!(hae["omitted"], json!(true));
        assert!(hae["count"].as_i64().unwrap() > 1);
        let f = call("app.annotate", json!([rec.clone()])).unwrap();
        assert!(f.as_array().unwrap().len() >= 3, "pUC19 has at least bla, ori and lacZα: {f}");
    }

    #[test]
    fn passes_core_calls_through() {
        let rc = call("dna.reverseComplement", json!(["AACG"])).unwrap();
        assert_eq!(rc, json!("CGTT"));
        let d = call("app.defaults", Value::Null).unwrap();
        let tm = call("thermo.tm", json!(["GTAAAACGACGGCCAGT", d["tm"].clone()])).unwrap();
        assert!(tm.as_f64().unwrap() > 40.0);
        let err = call("no.such", Value::Null).unwrap_err();
        assert!(err.message.contains("no such core method"));
    }

    #[test]
    fn base64_round_trips() {
        assert_eq!(b64_decode("QUNHVA==").unwrap(), b"ACGT");
        assert_eq!(b64_decode("QUM=").unwrap(), b"AC");
        for data in [&b""[..], b"A", b"AC", b"ACG", b"ACGT", &[0u8, 255, 17, 200, 3]] {
            assert_eq!(b64_decode(&b64_encode(data)).unwrap(), data);
        }
    }
}
