//! The tools an assistant can call, and the one place that turns their arguments into engine calls.
//!
//! Each tool is a thin wrapper: it finds the file, hands the record to `gclab_engine::call` and shapes the
//! answer into the few fields that are worth reading aloud. Nothing is computed here.
//!
//! Positions in arguments and answers are 1-based and inclusive, the way GCLab shows them and GenBank writes
//! them; the engine and the core count from 0 with the end excluded, so every position crosses this module.

use serde_json::{json, Map, Value};
use std::path::{Path, PathBuf};

pub struct Tool {
    pub name: &'static str,
    pub description: &'static str,
    /// (name, JSON type, whether it is required, what it means)
    pub arguments: &'static [(&'static str, &'static str, bool, &'static str)],
}

const FILE: (&str, &str, bool, &str) = ("file", "string", true, "File name in the project folder, for example \"pUC19 (example).gb\", or a full path.");
const RECORD: (&str, &str, bool, &str) = ("record", "integer", false, "Which record of a multi-record file to use, counted from 1. Default: the first.");

pub static TOOLS: &[Tool] = &[
    Tool {
        name: "list_sequences",
        description: "The sequence files in the user's GCLab project folder, with the name, length and topology of each.",
        arguments: &[("folder", "string", false, "Another folder to look in. Default: the GCLab project folder.")],
    },
    Tool {
        name: "read_sequence",
        description: "Opens a sequence file (GenBank, FASTA, SnapGene .dna, EMBL, GFF3) and describes it: length, topology, GC and its annotated features.",
        arguments: &[FILE, RECORD,
            ("bases", "boolean", false, "Include the whole sequence in the answer. Default: false (only its length and GC)."),
            ("features", "integer", false, "How many features to list, at most. Default: 60.")],
    },
    Tool {
        name: "get_region",
        description: "The bases of one region of a molecule, 1-based and inclusive; on a circular molecule the region may run across the origin.",
        arguments: &[FILE, RECORD,
            ("start", "integer", true, "First base of the region, counted from 1."),
            ("end", "integer", true, "Last base of the region, included."),
            ("strand", "integer", false, "1 for the given strand, -1 for the reverse complement. Default: 1.")],
    },
    Tool {
        name: "restriction_sites",
        description: "Where restriction enzymes cut a molecule: cut count and positions, recognition site and the ends it leaves. Without a list of enzymes, the enzymes that cut once or twice.",
        arguments: &[FILE, RECORD,
            ("enzymes", "array", false, "Enzyme names, for example [\"EcoRI\", \"BamHI\"]. Default: every enzyme that cuts once or twice."),
            ("cuts", "integer", false, "Only enzymes that cut exactly this many times. Ignored when enzymes are named."),
            ("supplier", "string", false, "Only enzymes sold by this supplier (a REBASE supplier letter, for example N for NEB).")],
    },
    Tool {
        name: "digest",
        description: "Digests a molecule with a set of enzymes and lists the fragments with their lengths and ends, as the gel in GCLab shows them.",
        arguments: &[FILE, RECORD, ("enzymes", "array", true, "Enzyme names to cut with, for example [\"EcoRI\", \"HindIII\"].")],
    },
    Tool {
        name: "design_primers",
        description: "Designs a PCR primer pair for a region: sequences, Tm, GC, the product length and any issue with the pair.",
        arguments: &[FILE, RECORD,
            ("start", "integer", true, "First base of the region to amplify, counted from 1."),
            ("end", "integer", true, "Last base of the region, included."),
            ("target_tm", "number", false, "Melting temperature to aim for, °C. Default: the setting in GCLab (60 °C)."),
            ("min_length", "integer", false, "Shortest primer, nt."),
            ("max_length", "integer", false, "Longest primer, nt."),
            ("forward_tail", "string", false, "Bases added to the 5' end of the forward primer, for example a restriction site."),
            ("reverse_tail", "string", false, "Bases added to the 5' end of the reverse primer.")],
    },
    Tool {
        name: "analyze_primer",
        description: "Checks one primer: length, GC, Tm, hairpin, self-dimers, and — with a file — where it binds on that molecule.",
        arguments: &[("sequence", "string", true, "The primer, 5'→3'."),
            ("file", "string", false, "A molecule to look for binding sites on."), RECORD],
    },
    Tool {
        name: "pcr",
        description: "Simulates a PCR with two primers on a molecule: the products with their length, GC and the Tm of each primer, plus the primer-dimer.",
        arguments: &[FILE, RECORD,
            ("forward", "string", true, "Forward primer, 5'→3'."),
            ("reverse", "string", true, "Reverse primer, 5'→3'.")],
    },
    Tool {
        name: "crispr_guides",
        description: "CRISPR guides for a molecule or a region: spacer, PAM, cut position, GC, score and off-targets.",
        arguments: &[FILE, RECORD,
            ("start", "integer", false, "First base of the region to search, counted from 1. Default: the whole molecule."),
            ("end", "integer", false, "Last base of the region, included."),
            ("nuclease", "string", false, "Nuclease name, for example \"SpCas9 (NGG)\". Default: the one GCLab starts with."),
            ("limit", "integer", false, "How many guides to answer with, at most. Default: 20.")],
    },
    Tool {
        name: "annotate",
        description: "Finds known elements (promoters, origins, resistance genes, tags) in a molecule by GCLab's element library, whether or not the file is annotated.",
        arguments: &[FILE, RECORD,
            ("min_identity", "number", false, "Lowest identity to report, %. Default: the setting in GCLab."),
            ("limit", "integer", false, "How many elements to answer with, at most. Default: 80.")],
    },
    Tool {
        name: "find_orfs",
        description: "Open reading frames of a molecule: position, strand, frame and length.",
        arguments: &[FILE, RECORD,
            ("min_length", "integer", false, "Shortest frame to report, in bases. Default: the setting in GCLab."),
            ("limit", "integer", false, "How many frames to answer with, at most. Default: 50.")],
    },
    Tool {
        name: "find_motif",
        description: "Finds a motif in a molecule: nucleotides with IUPAC codes and mismatches allowed, or an amino-acid pattern translated in every frame.",
        arguments: &[FILE, RECORD,
            ("pattern", "string", true, "The motif: bases (IUPAC codes allowed) or amino acids when amino is true."),
            ("amino", "boolean", false, "Search the protein translation instead of the bases. Default: false."),
            ("mismatches", "integer", false, "Mismatches allowed, for a nucleotide motif. Default: 0."),
            ("both_strands", "boolean", false, "Search both strands. Default: true."),
            ("limit", "integer", false, "How many hits to answer with, at most. Default: 50.")],
    },
    Tool {
        name: "protein",
        description: "Translates a CDS feature of a molecule and gives the protein's properties: length, mass, pI, charge, extinction coefficient and GRAVY.",
        arguments: &[FILE, RECORD, ("feature", "string", true, "The feature's name, as read_sequence lists it (for example \"bla\" or \"beta-lactamase\").")],
    },
    Tool {
        name: "enzyme_info",
        description: "Looks a restriction enzyme up in REBASE: recognition site, where it cuts, the ends it leaves, suppliers and isoschizomers.",
        arguments: &[("name", "string", true, "Enzyme name, for example \"BsaI\"; part of a name lists what matches.")],
    },
    Tool {
        name: "dna_tools",
        description: "Small calculations on a pasted sequence: reverse complement, GC, melting temperature or molecular weight.",
        arguments: &[("sequence", "string", true, "The sequence, 5'→3'."),
            ("what", "string", true, "One of: reverse_complement, gc, tm, mass.")],
    },
    Tool {
        name: "save_sequence",
        description: "Writes a new sequence into the user's project folder as a GenBank file. It never changes a file that is already there: a name in use gets a number.",
        arguments: &[("name", "string", true, "Name for the new file and record."),
            ("bases", "string", true, "The sequence, 5'→3'."),
            ("circular", "boolean", false, "Circular molecule. Default: false."),
            ("folder", "string", false, "Another folder to write into. Default: the GCLab project folder.")],
    },
];

/// A tool as `tools/list` shows it, with its arguments as a JSON Schema object.
pub fn describe(t: &Tool) -> Value {
    let mut properties = Map::new();
    let mut required = vec![];
    for (name, kind, is_required, about) in t.arguments {
        let mut schema = json!({ "type": kind, "description": about });
        if *kind == "array" { schema["items"] = json!({ "type": "string" }); }
        properties.insert((*name).to_string(), schema);
        if *is_required { required.push(json!(name)); }
    }
    json!({
        "name": t.name,
        "description": t.description,
        "inputSchema": { "type": "object", "properties": Value::Object(properties), "required": required },
    })
}

pub fn call(name: &str, a: &Value) -> Result<String, String> {
    let v = match name {
        "list_sequences" => list_sequences(a),
        "read_sequence" => read_sequence(a),
        "get_region" => get_region(a),
        "restriction_sites" => restriction_sites(a),
        "digest" => digest(a),
        "design_primers" => design_primers(a),
        "analyze_primer" => analyze_primer(a),
        "pcr" => pcr(a),
        "crispr_guides" => crispr_guides(a),
        "annotate" => annotate(a),
        "find_orfs" => find_orfs(a),
        "find_motif" => find_motif(a),
        "protein" => protein(a),
        "enzyme_info" => enzyme_info(a),
        "dna_tools" => dna_tools(a),
        "save_sequence" => save_sequence(a),
        _ => Err(format!("no such tool: {name}")),
    }?;
    serde_json::to_string_pretty(&v).map_err(|e| e.to_string())
}

// MARK: Arguments

fn text(a: &Value, key: &str) -> Result<String, String> {
    match a.get(key) {
        Some(Value::String(s)) if !s.trim().is_empty() => Ok(s.trim().to_string()),
        Some(Value::Null) | None => Err(format!("{key} is needed")),
        _ => Err(format!("{key} must be text")),
    }
}

fn opt_text(a: &Value, key: &str) -> Option<String> {
    a.get(key).and_then(Value::as_str).map(str::trim).filter(|s| !s.is_empty()).map(str::to_string)
}

fn int(a: &Value, key: &str) -> Result<i64, String> {
    opt_int(a, key)?.ok_or_else(|| format!("{key} is needed"))
}

fn opt_int(a: &Value, key: &str) -> Result<Option<i64>, String> {
    match a.get(key) {
        Some(Value::Null) | None => Ok(None),
        // Assistants often send a number as text ("120"), which is still unambiguous.
        Some(Value::String(s)) => s.trim().parse::<i64>().map(Some).map_err(|_| format!("{key} must be a whole number")),
        Some(v) => v.as_i64().map(Some).ok_or_else(|| format!("{key} must be a whole number")),
    }
}

fn opt_number(a: &Value, key: &str) -> Result<Option<f64>, String> {
    match a.get(key) {
        Some(Value::Null) | None => Ok(None),
        Some(Value::String(s)) => s.trim().replace(',', ".").parse::<f64>().map(Some).map_err(|_| format!("{key} must be a number")),
        Some(v) => v.as_f64().map(Some).ok_or_else(|| format!("{key} must be a number")),
    }
}

fn flag(a: &Value, key: &str, default: bool) -> bool {
    match a.get(key) {
        Some(Value::Bool(b)) => *b,
        Some(Value::String(s)) => !matches!(s.trim().to_lowercase().as_str(), "false" | "no" | "0"),
        _ => default,
    }
}

fn limit(a: &Value, default: usize) -> usize {
    opt_int(a, "limit").ok().flatten().filter(|v| *v > 0).map(|v| v as usize).unwrap_or(default)
}

fn names(a: &Value, key: &str) -> Vec<String> {
    match a.get(key) {
        Some(Value::Array(v)) => v.iter().filter_map(|x| x.as_str()).map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect(),
        // "EcoRI, BamHI" from an assistant that did not use an array
        Some(Value::String(s)) => s.split([',', ' ']).map(str::trim).filter(|s| !s.is_empty()).map(str::to_string).collect(),
        _ => vec![],
    }
}

// MARK: The engine and the project folder

fn engine(method: &str, params: Value) -> Result<Value, String> {
    gclab_engine::call(method, params).map_err(|e| e.message)
}

/// Where the user's sequences live: the folder GCLab opens by default, or `GCLAB_FOLDER` when the user keeps
/// them elsewhere (the Settings page of the app puts that into the assistant's configuration).
pub fn project_folder() -> PathBuf {
    if let Some(p) = std::env::var_os("GCLAB_FOLDER") {
        if !p.is_empty() { return PathBuf::from(p); }
    }
    engine("fs.defaultFolder", json!([]))
        .ok()
        .and_then(|v| v.as_str().map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("."))
}

fn folder_of(a: &Value) -> PathBuf {
    opt_text(a, "folder").map(PathBuf::from).unwrap_or_else(project_folder)
}

fn file_name(p: &Path) -> String { p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default() }

/// The sequence files of a folder, as the engine lists them.
fn sequence_files(folder: &Path) -> Result<Vec<PathBuf>, String> {
    let v = engine("fs.sequences", json!([folder, "sequence"]))?;
    Ok(serde_json::from_value(v).unwrap_or_default())
}

/// Finds the file an assistant named. A path that exists is taken as it is; otherwise the name is matched
/// against the files of the project folder, first exactly, then without case, then without the extension.
fn resolve(name: &str) -> Result<PathBuf, String> {
    let given = Path::new(name);
    if given.is_file() { return Ok(given.to_path_buf()); }
    let folder = project_folder();
    let direct = folder.join(name);
    if direct.is_file() { return Ok(direct); }
    let files = sequence_files(&folder)?;
    let wanted = name.to_lowercase();
    let stem_of = |p: &Path| p.file_stem().map(|s| s.to_string_lossy().to_lowercase()).unwrap_or_default();
    let found = files.iter().find(|p| file_name(p).to_lowercase() == wanted)
        .or_else(|| files.iter().find(|p| stem_of(p) == wanted))
        .or_else(|| files.iter().find(|p| stem_of(p).starts_with(&wanted)));
    match found {
        Some(p) => Ok(p.clone()),
        None => {
            let list: Vec<String> = files.iter().map(|p| file_name(p)).take(30).collect();
            Err(if list.is_empty() {
                format!("There is no file “{name}”, and the project folder {} holds no sequences.", folder.display())
            } else {
                format!("There is no file “{name}” in {}. These are there: {}.", folder.display(), list.join(", "))
            })
        }
    }
}

/// The record a tool works on: the file is opened through the engine, and `record` picks one of a
/// multi-record file. Answers the record as JSON, its path and its index.
fn open(a: &Value) -> Result<(PathBuf, Value, usize), String> {
    let path = resolve(&text(a, "file")?)?;
    let opened = engine("doc.open", json!([path]))?;
    let records = opened["records"].as_array().cloned().unwrap_or_default();
    if records.is_empty() { return Err(format!("{} has no sequences.", file_name(&path))); }
    let index = match opt_int(a, "record")? {
        None => 0,
        Some(n) if n >= 1 && (n as usize) <= records.len() => n as usize - 1,
        Some(n) => return Err(format!("{} has {} records; record {} does not exist.", file_name(&path), records.len(), n)),
    };
    Ok((path, records[index].clone(), index))
}

fn length_of(record: &Value) -> i64 { record["bases"].as_str().map(|s| s.len() as i64).unwrap_or(0) }
fn is_circular(record: &Value) -> bool { record["circular"].as_bool().unwrap_or(false) }

fn record_head(path: &Path, record: &Value, index: usize) -> Value {
    json!({
        "file": file_name(path),
        "record": index + 1,
        "name": record["name"],
        "description": record["definition"],
        "length": length_of(record),
        "topology": if is_circular(record) { "circular" } else { "linear" },
    })
}

/// A span the core gives as [start, end) counted from 0, said the way GCLab shows it: from 1, end included.
fn span(start: i64, length: i64) -> Value { json!({ "start": start + 1, "end": start + length }) }

/// The region an assistant asked for, as the core wants it: from 0, end excluded.
fn region(a: &Value, n: i64, circular: bool) -> Result<(i64, i64), String> {
    let (start, end) = (int(a, "start")?, int(a, "end")?);
    if start < 1 || end < 1 || start > n || end > n {
        return Err(format!("The region {start}..{end} is outside the molecule, which is {n} bp long."));
    }
    if end < start && !circular { return Err(format!("The region {start}..{end} ends before it starts, and the molecule is linear.")); }
    Ok((start - 1, end))
}

/// The bases of [start, end) on a molecule, going through the origin when the end is below the start.
fn bases_of(record: &Value, start: i64, end: i64) -> String {
    let bases = record["bases"].as_str().unwrap_or("");
    let n = bases.len() as i64;
    if n == 0 { return String::new(); }
    let take = if end > start { end - start } else { n - start + end };
    bases.chars().cycle().skip(start.rem_euclid(n) as usize).take(take.max(0) as usize).collect()
}

fn defaults() -> Result<Value, String> { engine("app.defaults", json!([])) }

fn cut(v: Vec<Value>, limit: usize) -> (Vec<Value>, Option<String>) {
    let total = v.len();
    if total <= limit { return (v, None); }
    (v.into_iter().take(limit).collect(), Some(format!("{total} in all; the first {limit} are listed. Ask again with a larger limit or a narrower region for the rest.")))
}

// MARK: The tools

fn list_sequences(a: &Value) -> Result<Value, String> {
    let folder = folder_of(a);
    let files = sequence_files(&folder)?;
    let mut out = vec![];
    for path in &files {
        let row = match engine("doc.open", json!([path])) {
            Ok(opened) => {
                let records = opened["records"].as_array().cloned().unwrap_or_default();
                let first = records.first().cloned().unwrap_or(Value::Null);
                json!({
                    "file": file_name(path), "name": first["name"], "description": first["definition"],
                    "length": length_of(&first), "topology": if is_circular(&first) { "circular" } else { "linear" },
                    "features": first["features"].as_array().map(|f| f.len()).unwrap_or(0),
                    "records": records.len(),
                })
            }
            // A file GCLab cannot read is still worth naming: the user may have put anything in the folder.
            Err(e) => json!({ "file": file_name(path), "error": e }),
        };
        out.push(row);
    }
    let (rows, note) = cut(out, 200);
    Ok(json!({ "folder": folder, "sequences": rows, "note": note }))
}

fn read_sequence(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let n = length_of(&record);
    let gc = engine("dna.gcPercent", json!([record["bases"]]))?;
    let shown = opt_int(a, "features")?.filter(|v| *v > 0).map(|v| v as usize).unwrap_or(60);
    let features: Vec<Value> = record["features"].as_array().cloned().unwrap_or_default().iter().map(|f| {
        let (start, end) = feature_span(f, n);
        json!({
            "name": feature_name(f), "type": f["type"], "start": start, "end": end,
            "strand": feature_strand(f), "location": engine("genbank.locationString", json!([f])).ok(),
        })
    }).collect();
    let (features, note) = cut(features, shown);
    let mut out = record_head(&path, &record, index);
    out["gc"] = json!(round(gc.as_f64().unwrap_or(0.0), 1));
    out["path"] = json!(path);
    out["features"] = json!(features);
    out["note"] = json!(note);
    if flag(a, "bases", false) { out["bases"] = record["bases"].clone(); }
    Ok(out)
}

fn get_region(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let n = length_of(&record);
    let (start, end) = region(a, n, is_circular(&record))?;
    let bases = bases_of(&record, start, end);
    let strand = opt_int(a, "strand")?.unwrap_or(1);
    let bases = if strand < 0 { engine("dna.reverseComplement", json!([bases]))?.as_str().unwrap_or_default().to_string() } else { bases };
    let gc = engine("dna.gcPercent", json!([bases]))?;
    let mut out = record_head(&path, &record, index);
    out["region"] = json!({ "start": start + 1, "end": if end == 0 { n } else { end }, "strand": strand });
    out["length"] = json!(bases.len());
    out["gc"] = json!(round(gc.as_f64().unwrap_or(0.0), 1));
    out["bases"] = json!(bases);
    Ok(out)
}

fn restriction_sites(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let answer = engine("app.cutters", json!([record, 400]))?;
    let wanted = names(a, "enzymes");
    let only_cuts = opt_int(a, "cuts")?;
    let supplier = opt_text(a, "supplier").map(|s| s.to_uppercase());
    let rows: Vec<Value> = answer["enzymes"].as_array().cloned().unwrap_or_default().iter().filter(|e| {
        let name = e["name"].as_str().unwrap_or("");
        let count = e["count"].as_i64().unwrap_or(0);
        if !wanted.is_empty() { return wanted.iter().any(|w| w.eq_ignore_ascii_case(name)); }
        if let Some(c) = only_cuts { if count != c { return false; } } else if !(1..=2).contains(&count) { return false; }
        // Without a list of enzymes the answer keeps one enzyme per recognition site, as the app's list does:
        // otherwise every isoschizomer repeats the same cut.
        if !e["unique"].as_bool().unwrap_or(true) { return false; }
        match &supplier { Some(s) => e["suppliers"].as_str().unwrap_or("").to_uppercase().contains(s.as_str()), None => true }
    }).map(|e| json!({
        "enzyme": e["name"], "site": e["notation"], "cuts": e["count"],
        // where the top strand is cut, as GCLab's enzyme list shows it: the cut is between this base and the next
        "cutsAfterBase": e["cuts"],
        "ends": end_text(&e["overhang"]),
        "suppliers": e["suppliers"],
    })).collect();
    let missing: Vec<&String> = wanted.iter().filter(|w| !rows.iter().any(|r| r["enzyme"].as_str().unwrap_or("").eq_ignore_ascii_case(w))).collect();
    let (rows, note) = cut(rows, limit(a, 120));
    let mut out = record_head(&path, &record, index);
    out["enzymes"] = json!(rows);
    out["note"] = json!(note);
    if !missing.is_empty() { out["unknownEnzymes"] = json!(missing); }
    out["source"] = json!(format!("REBASE {}", answer["dbVersion"].as_str().unwrap_or("")));
    Ok(out)
}

fn digest(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let wanted = names(a, "enzymes");
    if wanted.is_empty() { return Err("enzymes is needed: name at least one enzyme to cut with.".to_string()); }
    let answer = engine("app.cutters", json!([record, 400]))?;
    let rows = answer["enzymes"].as_array().cloned().unwrap_or_default();
    let chosen: Vec<&Value> = wanted.iter().filter_map(|w| rows.iter().find(|e| e["name"].as_str().unwrap_or("").eq_ignore_ascii_case(w))).collect();
    let unknown: Vec<&String> = wanted.iter().filter(|w| !chosen.iter().any(|e| e["name"].as_str().unwrap_or("").eq_ignore_ascii_case(w))).collect();
    let idle: Vec<Value> = chosen.iter().filter(|e| e["count"].as_i64().unwrap_or(0) == 0).map(|e| e["name"].clone()).collect();
    let sites: Vec<Value> = chosen.iter().flat_map(|e| e["sites"].as_array().cloned().unwrap_or_default()).collect();
    let fragments: Vec<Value> = engine("restriction.digest", json!([record, sites]))?.as_array().cloned().unwrap_or_default();
    let mut lengths: Vec<i64> = fragments.iter().filter_map(|f| f["length"].as_i64()).collect();
    lengths.sort_unstable_by(|x, y| y.cmp(x));
    let rows: Vec<Value> = fragments.iter().map(|f| json!({
        "length": f["length"],
        "start": f["start"].as_i64().map(|x| x + 1), "end": f["end"],
        "leftEnzyme": f["leftEnzyme"], "rightEnzyme": f["rightEnzyme"],
        "leftEnd": f["leftOverhang"], "rightEnd": f["rightOverhang"],
    })).collect();
    let mut out = record_head(&path, &record, index);
    out["enzymes"] = json!(chosen.iter().map(|e| json!({ "enzyme": e["name"], "cuts": e["count"] })).collect::<Vec<_>>());
    out["fragments"] = json!(rows);
    out["lengthsLargestFirst"] = json!(lengths);
    if !idle.is_empty() { out["doNotCut"] = json!(idle); }
    if !unknown.is_empty() { out["unknownEnzymes"] = json!(unknown); }
    Ok(out)
}

fn design_primers(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let n = length_of(&record);
    let (start, end) = region(a, n, is_circular(&record))?;
    let d = defaults()?;
    let mut design = d["primerDesign"].clone();
    if let Some(tm) = opt_number(a, "target_tm")? { design["targetTm"] = json!(tm); }
    if let Some(v) = opt_int(a, "min_length")? { design["minLength"] = json!(v); }
    if let Some(v) = opt_int(a, "max_length")? { design["maxLength"] = json!(v); }
    let bases = bases_of(&record, start, end);
    let pair = engine("primerDesign.pair", json!([bases, design, d["tm"]]))?;
    if pair.is_null() { return Err("The region is too short for a primer pair.".to_string()); }
    let tail = |key: &str| opt_text(a, key).map(|t| engine("dna.clean", json!([t])).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default()).unwrap_or_default();
    let (ftail, rtail) = (tail("forward_tail"), tail("reverse_tail"));
    let seq = |c: &Value, tail: &str| format!("{tail}{}", ascii(&c["sequence"]));
    let forward = seq(&pair["forward"], &ftail);
    let reverse = seq(&pair["reverse"], &rtail);
    let issues: Vec<Value> = ["forward", "reverse"].iter().flat_map(|side| {
        pair[*side]["issues"].as_array().cloned().unwrap_or_default().into_iter().map(move |i| json!(format!("{side}: {}", i.as_str().unwrap_or(""))))
    }).collect();
    let mut out = record_head(&path, &record, index);
    out["region"] = json!({ "start": start + 1, "end": if end == 0 { n } else { end } });
    out["forward"] = json!({ "sequence": forward, "tm": round(pair["forward"]["tm"].as_f64().unwrap_or(0.0), 1), "length": forward.len() });
    out["reverse"] = json!({ "sequence": reverse, "tm": round(pair["reverse"]["tm"].as_f64().unwrap_or(0.0), 1), "length": reverse.len() });
    out["productLength"] = json!(pair["product"].as_i64().unwrap_or(0) + ftail.len() as i64 + rtail.len() as i64);
    out["tmDifference"] = json!(round(pair["tmDifference"].as_f64().unwrap_or(0.0), 1));
    out["acceptable"] = pair["acceptable"].clone();
    out["issues"] = json!(issues);
    out["note"] = json!("Tm is calculated under the reaction conditions set in GCLab.");
    Ok(out)
}

fn analyze_primer(a: &Value) -> Result<Value, String> {
    let sequence = text(a, "sequence")?;
    let d = defaults()?;
    // Without a file the primer is checked on an empty molecule: everything but the binding sites still holds.
    let (head, record) = match opt_text(a, "file") {
        Some(_) => { let (path, record, index) = open(a)?; (record_head(&path, &record, index), record) }
        None => (Value::Null, json!({ "bases": "", "features": [], "circular": false })),
    };
    let answer = engine("app.primer", json!([sequence, record, d["tm"]]))?;
    let r = &answer["report"];
    if r.is_null() { return Err("That does not look like a primer: no nucleotides in it.".to_string()); }
    let dg = |v: &Value| v.get("dG37").and_then(Value::as_f64).map(|x| round(x, 1));
    let sites: Vec<Value> = answer["sites"].as_array().cloned().unwrap_or_default().iter().map(|s| json!({
        "start": s["start"].as_i64().map(|x| x + 1), "strand": s["strand"], "annealed": s["bound"],
        "mismatches": s["mismatches"], "mutation": s["mutation"],
    })).collect();
    let (sites, note) = cut(sites, limit(a, 20));
    Ok(json!({
        "molecule": head,
        "primer": answer["sequence"],
        "length": r["length"], "gc": round(r["gc"].as_f64().unwrap_or(0.0), 1),
        "tm": r["tm"].as_f64().map(|x| round(x, 1)),
        "mass": r["mw"].as_f64().map(|x| round(x, 1)),
        "longestRun": r["polyX"], "gcClamp": r["gcClamp"],
        "hairpinDG": dg(&r["hairpin"]), "selfDimerDG": dg(&r["selfDimer"]), "endDimerDG": dg(&r["selfDimerEnd"]),
        "warnings": answer["warnings"],
        "bindingSites": sites,
        "note": note,
    }))
}

fn pcr(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let (forward, reverse) = (text(a, "forward")?, text(a, "reverse")?);
    let d = defaults()?;
    let answer = engine("app.pcr", json!([forward, reverse, record, d["tm"]]))?;
    let products: Vec<Value> = answer["products"].as_array().cloned().unwrap_or_default().iter().map(|p| json!({
        "length": p["length"], "gc": p["gc"].as_f64().map(|x| round(x, 1)),
        // where the product sits on the template: from the start of the forward primer's footprint to the end
        // of the reverse primer's, counted from 1
        "start": p["product"]["forward"]["start"].as_i64().map(|x| x + 1), "end": p["product"]["reverse"]["end"],
        "forwardTm": p["forwardTm"].as_f64().map(|x| round(x, 1)), "reverseTm": p["reverseTm"].as_f64().map(|x| round(x, 1)),
        "aroundTheWholeCircle": p["canCircle"],
    })).collect();
    let mut out = record_head(&path, &record, index);
    out["forward"] = json!(forward);
    out["reverse"] = json!(reverse);
    out["products"] = json!(products);
    out["pairDimerDG"] = json!(answer["dimer"]["any"].get("dG37").and_then(Value::as_f64).map(|x| round(x, 1)));
    if products.is_empty() { out["note"] = json!("No product: the primers do not both bind this molecule in the right orientation."); }
    Ok(out)
}

fn crispr_guides(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let n = length_of(&record);
    let d = defaults()?;
    let mut settings = d["crispr"].clone();
    if let Some(name) = opt_text(a, "nuclease") {
        let all = d["nucleases"].as_array().cloned().unwrap_or_default();
        match all.iter().find(|x| x["name"].as_str().unwrap_or("").eq_ignore_ascii_case(&name)) {
            Some(x) => settings["nuclease"] = x.clone(),
            None => return Err(format!("There is no nuclease “{name}”. These are there: {}.",
                all.iter().filter_map(|x| x["name"].as_str()).collect::<Vec<_>>().join(", "))),
        }
    }
    if a.get("start").is_some() && a.get("end").is_some() {
        let (start, end) = region(a, n, is_circular(&record))?;
        settings["region"] = json!([start, end]);
    }
    let guides: Vec<Value> = engine("crispr.guides", json!([record, settings]))?.as_array().cloned().unwrap_or_default();
    let rows: Vec<Value> = guides.iter().map(|g| json!({
        "spacer": ascii(&g["spacer"]), "pam": ascii(&g["pam"]),
        "start": g["start"].as_i64().map(|x| x + 1), "strand": g["strand"],
        "cutAfterBase": g["cutTop"],
        "gc": g["gc"].as_f64().map(|x| round(x, 1)),
        "score": g["score"].as_f64().map(|x| round(x, 2)),
        "offTargets": g["offTargets"].as_array().map(|v| v.len()).unwrap_or(0),
        "warnings": g["warnings"],
    })).collect();
    let (rows, note) = cut(rows, limit(a, 20));
    let mut out = record_head(&path, &record, index);
    out["nuclease"] = settings["nuclease"]["name"].clone();
    out["guides"] = json!(rows);
    out["note"] = json!(note);
    Ok(out)
}

fn annotate(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let d = defaults()?;
    let mut settings = d["annotation"].clone();
    if let Some(v) = opt_number(a, "min_identity")? { settings["minIdentity"] = json!(v); }
    let answer = engine("app.annotationHits", json!([record, settings]))?;
    let rows: Vec<Value> = answer["hits"].as_array().cloned().unwrap_or_default().iter().map(|h| {
        let hit = &h["hit"];
        let place = span(hit["start"].as_i64().unwrap_or(0), hit["length"].as_i64().unwrap_or(0));
        json!({
            "element": hit["element"]["name"], "type": h["type"],
            "start": place["start"], "end": place["end"], "strand": hit["strand"],
            "identity": hit["identity"].as_f64().map(|x| round(x, 1)), "exact": h["exact"],
        })
    }).collect();
    let (rows, note) = cut(rows, limit(a, 80));
    let mut out = record_head(&path, &record, index);
    out["elements"] = json!(rows);
    out["library"] = answer["library"].clone();
    out["note"] = json!(note);
    Ok(out)
}

fn find_orfs(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let d = defaults()?;
    let mut settings = d["orf"].clone();
    if let Some(v) = opt_int(a, "min_length")? { settings["minLength"] = json!(v); }
    let orfs: Vec<Value> = engine("orf.find", json!([record, settings]))?.as_array().cloned().unwrap_or_default();
    let rows: Vec<Value> = orfs.iter().map(|o| json!({
        "start": o["start"].as_i64().map(|x| x + 1), "end": o["end"],
        "strand": o["strand"], "frame": o["frame"], "length": o["length"],
        "aminoAcids": o["length"].as_i64().map(|l| l / 3 - 1),
    })).collect();
    let (rows, note) = cut(rows, limit(a, 50));
    let mut out = record_head(&path, &record, index);
    out["minLength"] = settings["minLength"].clone();
    out["orfs"] = json!(rows);
    out["note"] = json!(note);
    Ok(out)
}

fn find_motif(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let pattern = text(a, "pattern")?;
    let both = flag(a, "both_strands", true);
    let hits: Vec<Value> = if flag(a, "amino", false) {
        engine("motif.findAmino", json!([pattern, record, 1, both]))?
    } else {
        let mismatches = opt_int(a, "mismatches")?.unwrap_or(0);
        engine("motif.find", json!([pattern, record, mismatches, both]))?
    }.as_array().cloned().unwrap_or_default();
    let rows: Vec<Value> = hits.iter().map(|h| {
        let place = span(h["start"].as_i64().unwrap_or(0), h["length"].as_i64().unwrap_or(0));
        json!({ "start": place["start"], "end": place["end"], "strand": h["strand"], "mismatches": h["mismatches"] })
    }).collect();
    let (rows, note) = cut(rows, limit(a, 50));
    let mut out = record_head(&path, &record, index);
    out["pattern"] = json!(pattern);
    out["hits"] = json!(rows);
    out["note"] = json!(note);
    Ok(out)
}

fn protein(a: &Value) -> Result<Value, String> {
    let (path, record, index) = open(a)?;
    let wanted = text(a, "feature")?;
    let features = record["features"].as_array().cloned().unwrap_or_default();
    let matches = |f: &Value| {
        let name = feature_name(f).to_lowercase();
        let w = wanted.to_lowercase();
        name == w || f["qualifiers"].as_array().map(|q| q.iter().any(|x| x["value"].as_str().unwrap_or("").to_lowercase() == w)).unwrap_or(false)
    };
    let feature = features.iter().find(|f| matches(f) && f["type"] == "CDS")
        .or_else(|| features.iter().find(|f| matches(f)))
        .ok_or_else(|| {
            let coding: Vec<String> = features.iter().filter(|f| f["type"] == "CDS").map(feature_name).collect();
            format!("There is no feature “{wanted}” in {}. Coding features: {}.", file_name(&path),
                if coding.is_empty() { "none".to_string() } else { coding.join(", ") })
        })?;
    let answer = engine("protein.cdsProtein", json!([feature, record]))?;
    if answer.is_null() { return Err(format!("“{wanted}” cannot be translated: it has no usable coding segments.")); }
    let p = &answer["properties"];
    let (start, end) = feature_span(feature, length_of(&record));
    let mut out = record_head(&path, &record, index);
    out["feature"] = json!({ "name": feature_name(feature), "type": feature["type"], "start": start, "end": end, "strand": feature_strand(feature) });
    out["protein"] = answer["protein"].clone();
    out["aminoAcids"] = json!(answer["protein"].as_str().map(|s| s.trim_end_matches('*').len()).unwrap_or(0));
    out["geneticCode"] = answer["geneticCode"].clone();
    out["hasStopCodon"] = answer["terminated"].clone();
    out["internalStops"] = answer["internalStops"].clone();
    out["matchesTranslationInFile"] = answer["matchesAnnotation"].clone();
    if !p.is_null() {
        out["properties"] = json!({
            "residues": p["length"],
            "mass": p["averageMass"].as_f64().map(|x| round(x, 1)),
            "isoelectricPoint": p["isoelectricPoint"].as_f64().map(|x| round(x, 2)),
            "chargeAtPH7": p["chargeAtNeutral"].as_f64().map(|x| round(x, 2)),
            "extinctionReduced": p["extinctionReduced"], "gravy": p["gravy"].as_f64().map(|x| round(x, 3)),
            "aliphaticIndex": p["aliphaticIndex"].as_f64().map(|x| round(x, 1)),
        });
    }
    Ok(out)
}

fn enzyme_info(a: &Value) -> Result<Value, String> {
    let wanted = text(a, "name")?;
    let all = engine("app.enzymes", json!([]))?.as_array().cloned().unwrap_or_default();
    let exact: Vec<&Value> = all.iter().filter(|e| e["name"].as_str().unwrap_or("").eq_ignore_ascii_case(&wanted)).collect();
    let chosen: Vec<&Value> = if exact.is_empty() {
        all.iter().filter(|e| e["name"].as_str().unwrap_or("").to_lowercase().contains(&wanted.to_lowercase())).collect()
    } else { exact };
    if chosen.is_empty() { return Err(format!("There is no enzyme “{wanted}” in the REBASE table GCLab ships.")); }
    let site_of = |e: &Value| e["site"].as_str().unwrap_or("").to_string();
    let rows: Vec<Value> = chosen.iter().take(limit(a, 20)).map(|e| {
        let same_site: Vec<String> = all.iter()
            .filter(|x| site_of(x) == site_of(e) && x["name"] != e["name"])
            .filter_map(|x| x["name"].as_str().map(str::to_string)).take(12).collect();
        json!({
            "enzyme": e["name"], "site": e["notation"], "ends": end_text(&e["overhang"]),
            "palindromic": e["palindromic"], "suppliers": e["enzyme"]["suppliers"],
            "isoschizomers": same_site,
        })
    }).collect();
    Ok(json!({ "enzymes": rows, "source": "REBASE, as shipped with GCLab" }))
}

fn dna_tools(a: &Value) -> Result<Value, String> {
    let sequence = text(a, "sequence")?;
    let clean = engine("dna.clean", json!([sequence]))?;
    let what = text(a, "what")?.to_lowercase().replace(['-', ' '], "_");
    let value = match what.as_str() {
        "reverse_complement" | "revcomp" | "rc" => engine("dna.reverseComplement", json!([clean]))?,
        "gc" | "gc_percent" => json!(round(engine("dna.gcPercent", json!([clean]))?.as_f64().unwrap_or(0.0), 1)),
        "tm" | "melting_temperature" => json!(engine("thermo.tm", json!([clean, defaults()?["tm"]]))?.as_f64().map(|x| round(x, 1))),
        "mass" | "mw" | "weight" => json!(engine("dna.oligoMW", json!([clean]))?.as_f64().map(|x| round(x, 1))),
        _ => return Err("what must be one of: reverse_complement, gc, tm, mass.".to_string()),
    };
    Ok(json!({ "sequence": clean, "length": clean.as_str().map(str::len).unwrap_or(0), what: value }))
}

fn save_sequence(a: &Value) -> Result<Value, String> {
    let (name, bases) = (text(a, "name")?, text(a, "bases")?);
    let folder = folder_of(a);
    let clean = engine("dna.clean", json!([bases]))?;
    if clean.as_str().unwrap_or("").is_empty() { return Err("bases has no nucleotides (A, C, G, T and IUPAC codes).".to_string()); }
    let circular = flag(a, "circular", false);
    let path = engine("fs.newSequence", json!([folder, name, clean, circular, "gb"]))?;
    Ok(json!({
        "file": path.as_str().map(|p| file_name(Path::new(p))),
        "path": path,
        "length": clean.as_str().map(str::len).unwrap_or(0),
        "topology": if circular { "circular" } else { "linear" },
        "note": "Written as a new GenBank file. Nothing that was already in the folder was changed.",
    }))
}

// MARK: Reading a record's own JSON

fn feature_name(f: &Value) -> String {
    let q = |key: &str| f["qualifiers"].as_array().and_then(|v| v.iter()
        .find(|x| x["key"].as_str() == Some(key))
        .and_then(|x| x["value"].as_str()).map(str::to_string)).filter(|s| !s.is_empty());
    for key in ["label", "gene", "product", "locus_tag", "standard_name", "note"] {
        if let Some(v) = q(key) { return if key == "note" { v.chars().take(40).collect() } else { v }; }
    }
    f["type"].as_str().unwrap_or("feature").to_string()
}

fn feature_strand(f: &Value) -> i64 {
    f["segments"].as_array().and_then(|s| s.first()).and_then(|s| s["strand"].as_i64()).unwrap_or(0)
}

/// The feature's span as GCLab shows it: from 1, end included. A feature that runs across the origin of a
/// circle keeps its end below its start, which is how GenBank and the app show it too.
fn feature_span(f: &Value, _n: i64) -> (i64, i64) {
    let segments = f["segments"].as_array().cloned().unwrap_or_default();
    if segments.is_empty() { return (0, 0); }
    let reverse = feature_strand(f) < 0;
    let (first, last) = if reverse { (segments.last().unwrap(), segments.first().unwrap()) } else { (segments.first().unwrap(), segments.last().unwrap()) };
    (first["start"].as_i64().unwrap_or(0) + 1, last["end"].as_i64().unwrap_or(0))
}

/// Some fields of the core arrive as a list of ASCII codes rather than text (a primer's bases, a CRISPR
/// spacer): the core keeps them as bytes, and only the fields marked for it are written as strings.
fn ascii(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Array(bytes) => bytes.iter().filter_map(Value::as_u64).map(|b| b as u8 as char).collect(),
        _ => String::new(),
    }
}

fn end_text(overhang: &Value) -> String {
    let kind = overhang["kind"].as_str().unwrap_or("blunt");
    let length = overhang["length"].as_i64().unwrap_or(0);
    if length == 0 { "blunt".to_string() } else { format!("{kind} {length} nt") }
}

fn round(v: f64, digits: u32) -> f64 {
    let f = 10f64.powi(digits as i32);
    (v * f).round() / f
}


#[cfg(test)]
mod tests {
    use super::*;

    /// A folder with the two example molecules GCLab ships, as a new project folder gets them. It is made once
    /// for the whole test binary (the tests run in parallel and share the process's environment).
    fn folder() -> PathBuf {
        static DIR: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
        DIR.get_or_init(|| {
            let dir = std::env::temp_dir().join(format!("gclab-mcp-tests-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            // fs.tree fills a folder that is not there yet with the two examples, as the app does on first run
            engine("fs.tree", json!([&dir])).expect("the example folder is prepared");
            std::env::set_var("GCLAB_FOLDER", &dir);
            dir
        }).clone()
    }

    fn run(name: &str, a: Value) -> Value {
        folder();
        let text = call(name, &a).unwrap_or_else(|e| panic!("{name} failed: {e}"));
        serde_json::from_str(&text).expect("the answer is JSON")
    }

    #[test]
    fn the_project_folder_is_listed_with_the_examples() {
        let v = run("list_sequences", json!({}));
        let files: Vec<&str> = v["sequences"].as_array().unwrap().iter().filter_map(|x| x["file"].as_str()).collect();
        assert!(files.iter().any(|f| f.contains("pBR322")), "{files:?}");
        let row = v["sequences"].as_array().unwrap().iter().find(|x| x["file"].as_str().unwrap_or("").contains("pBR322")).unwrap();
        assert_eq!(row["length"], 4361);
        assert_eq!(row["topology"], "circular");
    }

    #[test]
    fn a_file_is_found_by_part_of_its_name_and_read() {
        let v = run("read_sequence", json!({ "file": "pBR322" }));
        assert_eq!(v["length"], 4361);
        assert_eq!(v["topology"], "circular");
        assert!(v["gc"].as_f64().unwrap() > 50.0 && v["gc"].as_f64().unwrap() < 56.0);
        let names: Vec<&str> = v["features"].as_array().unwrap().iter().filter_map(|f| f["name"].as_str()).collect();
        assert!(names.contains(&"bla"), "{names:?}");
        assert!(v.get("bases").is_none(), "the bases are left out unless asked for");
        // positions are 1-based: the first feature cannot start at 0
        for f in v["features"].as_array().unwrap() { assert!(f["start"].as_i64().unwrap() >= 1); }
    }

    #[test]
    fn an_unknown_file_names_what_is_there() {
        folder();
        let e = call("read_sequence", &json!({ "file": "nothing.gb" })).unwrap_err();
        assert!(e.contains("pBR322"), "{e}");
    }

    #[test]
    fn a_region_is_read_from_1_and_can_be_reverse_complemented() {
        let whole = run("read_sequence", json!({ "file": "pBR322", "bases": true }));
        let bases = whole["bases"].as_str().unwrap().to_string();
        let v = run("get_region", json!({ "file": "pBR322", "start": 1, "end": 10 }));
        assert_eq!(v["bases"].as_str().unwrap(), &bases[..10]);
        let back = run("get_region", json!({ "file": "pBR322", "start": 1, "end": 10, "strand": -1 }));
        let rc: String = back["bases"].as_str().unwrap().to_string();
        assert_eq!(rc.len(), 10);
        assert_ne!(rc, bases[..10]);
        // a region that runs across the origin of a circle
        let v = run("get_region", json!({ "file": "pBR322", "start": 4360, "end": 3 }));
        assert_eq!(v["bases"].as_str().unwrap().len(), 5);
    }

    #[test]
    fn a_region_outside_the_molecule_is_refused() {
        folder();
        let e = call("get_region", &json!({ "file": "pBR322", "start": 1, "end": 99999 })).unwrap_err();
        assert!(e.contains("4361"), "{e}");
    }

    #[test]
    fn single_cutters_and_a_named_enzyme_agree_with_the_app() {
        let v = run("restriction_sites", json!({ "file": "pBR322", "enzymes": ["EcoRI", "NotI"] }));
        let rows = v["enzymes"].as_array().unwrap();
        let eco = rows.iter().find(|e| e["enzyme"] == "EcoRI").expect("EcoRI");
        assert_eq!(eco["cuts"], 1);
        // EcoRI cuts pBR322 at 4359 (1-based, the base after the cut on the top strand)
        assert_eq!(eco["cutsAfterBase"][0], 4359);
        assert_eq!(eco["ends"], "5' 4 nt");
        let noti = rows.iter().find(|e| e["enzyme"] == "NotI").expect("NotI");
        assert_eq!(noti["cuts"], 0);
        let single = run("restriction_sites", json!({ "file": "pBR322", "cuts": 1 }));
        assert!(single["enzymes"].as_array().unwrap().iter().all(|e| e["cuts"] == 1));
    }

    #[test]
    fn a_digest_gives_fragments_that_add_up_to_the_molecule() {
        let v = run("digest", json!({ "file": "pBR322", "enzymes": ["EcoRI", "HindIII", "BamHI"] }));
        let lengths: Vec<i64> = v["lengthsLargestFirst"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
        assert_eq!(lengths.len(), 3, "three cuts on a circle give three fragments");
        assert_eq!(lengths.iter().sum::<i64>(), 4361);
        assert!(lengths.windows(2).all(|w| w[0] >= w[1]), "sorted largest first");
    }

    #[test]
    fn digest_says_which_enzymes_are_unknown_or_idle() {
        let v = run("digest", json!({ "file": "pBR322", "enzymes": ["EcoRI", "NotI", "NoSuchI"] }));
        assert_eq!(v["doNotCut"][0], "NotI");
        assert_eq!(v["unknownEnzymes"][0], "NoSuchI");
    }

    #[test]
    fn primers_are_designed_for_a_region_with_tails() {
        let v = run("design_primers", json!({ "file": "pBR322", "start": 100, "end": 600 }));
        let f = v["forward"]["sequence"].as_str().unwrap().to_string();
        assert!(f.len() >= 15 && f.chars().all(|c| "ACGT".contains(c)), "{f}");
        assert_eq!(v["productLength"], 501);
        assert!(v["tmDifference"].as_f64().unwrap() <= 5.0);
        assert!(v["issues"].is_array());
        let with_tail = run("design_primers", json!({ "file": "pBR322", "start": 100, "end": 600, "forward_tail": "gaattc" }));
        assert!(with_tail["forward"]["sequence"].as_str().unwrap().starts_with("GAATTC"));
        assert_eq!(with_tail["productLength"], 507);
    }

    #[test]
    fn a_primer_is_analyzed_and_found_on_the_molecule() {
        let region = run("get_region", json!({ "file": "pBR322", "start": 100, "end": 122 }));
        let primer = region["bases"].as_str().unwrap().to_string();
        let v = run("analyze_primer", json!({ "sequence": primer, "file": "pBR322" }));
        assert_eq!(v["length"], 23);
        assert!(v["tm"].as_f64().unwrap() > 40.0);
        let sites = v["bindingSites"].as_array().unwrap();
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0]["start"], 100);
        // without a file it still works, with no binding sites
        let alone = run("analyze_primer", json!({ "sequence": "GTAAAACGACGGCCAGT" }));
        assert_eq!(alone["length"], 17);
        assert_eq!(alone["bindingSites"].as_array().unwrap().len(), 0);
    }

    #[test]
    fn pcr_with_a_designed_pair_gives_the_expected_product() {
        let pair = run("design_primers", json!({ "file": "pBR322", "start": 100, "end": 600 }));
        let v = run("pcr", json!({
            "file": "pBR322",
            "forward": pair["forward"]["sequence"], "reverse": pair["reverse"]["sequence"],
        }));
        let products = v["products"].as_array().unwrap();
        assert_eq!(products.len(), 1);
        assert_eq!(products[0]["length"], 501);
        assert_eq!(products[0]["start"], 100);
    }

    #[test]
    fn crispr_guides_come_back_for_a_region() {
        let v = run("crispr_guides", json!({ "file": "pBR322", "start": 100, "end": 400, "limit": 5 }));
        let guides = v["guides"].as_array().unwrap();
        assert!(!guides.is_empty() && guides.len() <= 5);
        for g in guides {
            assert_eq!(g["pam"].as_str().unwrap().len(), 3);
            assert!(g["start"].as_i64().unwrap() >= 100);
            assert!(g["spacer"].as_str().unwrap().chars().all(|c| "ACGT".contains(c)), "{}", g["spacer"]);
        }
        folder();
        let e = call("crispr_guides", &json!({ "file": "pBR322", "nuclease": "NoSuchCas" })).unwrap_err();
        assert!(e.contains("SpCas9"), "{e}");
    }

    #[test]
    fn known_elements_are_found_by_the_annotator() {
        let v = run("annotate", json!({ "file": "pUC19" }));
        let names: Vec<String> = v["elements"].as_array().unwrap().iter().map(|e| e["element"].as_str().unwrap_or("").to_lowercase()).collect();
        assert!(names.iter().any(|n| n.contains("ori") || n.contains("amp") || n.contains("lac")), "{names:?}");
        for e in v["elements"].as_array().unwrap() { assert!(e["start"].as_i64().unwrap() >= 1); }
    }

    #[test]
    fn orfs_and_motifs_are_found() {
        let v = run("find_orfs", json!({ "file": "pBR322", "min_length": 300, "limit": 10 }));
        assert!(!v["orfs"].as_array().unwrap().is_empty());
        assert!(v["orfs"].as_array().unwrap().iter().all(|o| o["length"].as_i64().unwrap() >= 300));
        let m = run("find_motif", json!({ "file": "pBR322", "pattern": "GAATTC" }));
        let hits = m["hits"].as_array().unwrap();
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0]["start"], 4359);
    }

    #[test]
    fn a_cds_is_translated_with_its_properties() {
        let v = run("protein", json!({ "file": "pBR322", "feature": "bla" }));
        let p = v["protein"].as_str().unwrap();
        assert!(p.starts_with('M'), "{}", &p[..10.min(p.len())]);
        assert_eq!(v["aminoAcids"], 286);
        assert!(v["properties"]["mass"].as_f64().unwrap() > 30000.0);
        folder();
        let e = call("protein", &json!({ "file": "pBR322", "feature": "no such gene" })).unwrap_err();
        assert!(e.contains("bla"), "{e}");
    }

    #[test]
    fn an_enzyme_is_looked_up_with_its_isoschizomers() {
        let v = run("enzyme_info", json!({ "name": "BsaI" }));
        let e = &v["enzymes"][0];
        assert_eq!(e["enzyme"], "BsaI");
        assert!(e["site"].as_str().unwrap().contains("GGTCTC"));
        assert_eq!(e["palindromic"], false);
        folder();
        assert!(call("enzyme_info", &json!({ "name": "NoSuchI" })).is_err());
    }

    #[test]
    fn the_small_calculations_answer_the_same_as_the_core() {
        let v = run("dna_tools", json!({ "sequence": "acgt tt", "what": "reverse_complement" }));
        assert_eq!(v["sequence"], "ACGTTT");
        assert_eq!(v["reverse_complement"], "AAACGT");
        let gc = run("dna_tools", json!({ "sequence": "GGCC", "what": "gc" }));
        assert_eq!(gc["gc"], 100.0);
        let tm = run("dna_tools", json!({ "sequence": "GTAAAACGACGGCCAGT", "what": "tm" }));
        assert!(tm["tm"].as_f64().unwrap() > 40.0);
        folder();
        assert!(call("dna_tools", &json!({ "sequence": "ACGT", "what": "colour" })).is_err());
    }

    #[test]
    fn a_new_sequence_is_written_without_touching_what_is_there() {
        let dir = folder();
        let before = std::fs::read(dir.join("pBR322 (example).gb")).unwrap();
        let v = run("save_sequence", json!({ "name": "mcp test", "bases": "acgtacgtacgtacgt", "circular": true }));
        let path = PathBuf::from(v["path"].as_str().unwrap());
        assert!(path.is_file());
        assert_eq!(v["length"], 16);
        assert_eq!(v["topology"], "circular");
        assert_eq!(std::fs::read(dir.join("pBR322 (example).gb")).unwrap(), before);
        // the same name again does not overwrite the file
        let again = run("save_sequence", json!({ "name": "mcp test", "bases": "acgtacgtacgtacgt" }));
        assert_ne!(again["path"], v["path"]);
        let _ = std::fs::remove_file(&path);
        let _ = std::fs::remove_file(PathBuf::from(again["path"].as_str().unwrap()));
    }

    #[test]
    fn missing_and_wrong_arguments_say_what_is_wrong() {
        folder();
        assert!(call("read_sequence", &json!({})).unwrap_err().contains("file"));
        assert!(call("get_region", &json!({ "file": "pBR322", "start": 1 })).unwrap_err().contains("end"));
        assert!(call("digest", &json!({ "file": "pBR322" })).unwrap_err().contains("enzymes"));
        // a number sent as text is still understood
        let v = run("get_region", json!({ "file": "pBR322", "start": "1", "end": "4" }));
        assert_eq!(v["bases"].as_str().unwrap().len(), 4);
    }

    #[test]
    fn a_record_of_a_file_that_has_only_one_is_checked() {
        folder();
        let e = call("read_sequence", &json!({ "file": "pBR322", "record": 3 })).unwrap_err();
        assert!(e.contains("record 3"), "{e}");
    }

    /// The Settings page of the app lists the tools in the user's words; this keeps that list in step with the
    /// tools themselves, so a new tool is not silently missing from what the user is told.
    #[test]
    fn the_settings_page_lists_every_tool() {
        let page = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../ui/src/components/mcp.tsx");
        let Ok(text) = std::fs::read_to_string(&page) else { return };
        for t in TOOLS { assert!(text.contains(&format!("'{}'", t.name)), "{} is missing from {}", t.name, page.display()); }
        let listed = text.matches("', '").count();
        assert_eq!(listed, TOOLS.len(), "the settings page lists {listed} tools, the server has {}", TOOLS.len());
    }

    #[test]
    fn every_tool_has_a_description_and_is_callable() {
        for t in TOOLS {
            assert!(!t.description.is_empty(), "{} has no description", t.name);
            assert!(t.description.len() < 300, "{} has a description too long for a tool list", t.name);
            for (name, kind, _, about) in t.arguments {
                assert!(["string", "integer", "number", "boolean", "array"].contains(kind), "{}: {name} has type {kind}", t.name);
                assert!(!about.is_empty(), "{}: {name} has no description", t.name);
            }
            // an empty call must answer, not panic
            let _ = call(t.name, &json!({}));
        }
    }
}
