//! Search across the whole project folder: a motif (bases or amino acids), a primer's binding sites, a primer
//! pair's products, in every record of every sequence file. The search over the whole project folder: the walk
//! and its limits are here, the searches themselves are the core's (`motif`, `primers`, `fold::binding`).

use crate::{args, files, CallError};
use gclab_core::genetic_code::GeneticCode;
use gclab_core::primers::PrimerSite;
use gclab_core::thermo::TmConditions;
use gclab_core::{fold, motif, primers, seqio, thermo, SeqRecord};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Limits of the walk, with the values GCLab ships (chosen with room to spare for a lab's folder).
#[derive(Clone, Debug, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct Settings {
    pub recursive: bool,
    pub all_records: bool,
    pub max_entries: usize,
    pub max_files: usize,
    pub max_file_bytes: u64,
    pub max_total_bytes: u64,
    pub max_record_length: usize,
    pub max_hits_per_record: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { recursive: true, all_records: true, max_entries: 200_000, max_files: 2_000, max_file_bytes: 64 * 1024 * 1024,
            max_total_bytes: 512 * 1024 * 1024, max_record_length: 10_000_000, max_hits_per_record: 1_000 }
    }
}

struct Listing { files: Vec<PathBuf>, skipped: Vec<Value>, limits: Vec<String>, left_out: usize }

fn skip(file: &Path, text: impl Into<String>) -> Value { json!({ "file": file, "text": text.into() }) }

fn regular_size(p: &Path) -> std::io::Result<Option<u64>> {
    let m = std::fs::metadata(p)?;
    Ok(if m.is_file() { Some(m.len()) } else { None })
}

fn list(folder: &Path, s: &Settings) -> Listing {
    let mut out = Listing { files: vec![], skipped: vec![], limits: vec![], left_out: 0 };
    if !folder.is_dir() { out.skipped.push(skip(folder, "This is not a folder")); return out; }
    let mut found: Vec<PathBuf> = vec![];
    let mut seen = 0usize;
    let mut stack = vec![folder.to_path_buf()];
    'walk: while let Some(dir) = stack.pop() {
        let rd = match std::fs::read_dir(&dir) { Ok(rd) => rd, Err(e) => { out.skipped.push(skip(&dir, e.to_string())); continue } };
        for entry in rd.flatten() {
            if entry.file_name().to_string_lossy().starts_with('.') { continue; }
            seen += 1;
            if seen > s.max_entries {
                out.limits.push(format!("The folder is too large: looked through {} items, the walk stopped there", s.max_entries));
                break 'walk;
            }
            let p = entry.path();
            if p.is_dir() { if s.recursive { stack.push(p) } }
            else if files::kind_of(&p) == "sequence" { found.push(p) }
        }
    }
    found.sort();
    if found.len() > s.max_files {
        out.limits.push(format!("There are more sequence files than {0}: the first {0} are taken", s.max_files));
        out.left_out += found.len() - s.max_files;
        found.truncate(s.max_files);
    }
    let mut total = 0u64;
    let count = found.len();
    for (k, p) in found.into_iter().enumerate() {
        let bytes = match regular_size(&p) { Ok(Some(b)) => b, Ok(None) => continue, Err(_) => { out.files.push(p); continue } };
        if bytes > s.max_file_bytes { out.files.push(p); continue; }
        if total + bytes > s.max_total_bytes {
            out.limits.push(format!("The total size of the files is over {} bytes: only part is taken", s.max_total_bytes));
            out.left_out += count - k;
            break;
        }
        total += bytes;
        out.files.push(p);
    }
    out
}

/// What the lists show about a record without keeping its bases.
fn info(file: &Path, ordinal: usize, in_file: usize, r: &SeqRecord) -> Value {
    json!({ "file": file, "ordinal": ordinal, "recordsInFile": in_file, "name": r.name, "length": r.bases.len(), "circular": r.circular, "featureCount": r.features.len() })
}

/// Every record of the listed files, one file in memory at a time. Returns how many records were visited.
fn walk(listed: &[PathBuf], s: &Settings, skipped: &mut Vec<Value>, visit: &mut dyn FnMut(Value, &SeqRecord)) -> usize {
    let mut visited = 0;
    for file in listed {
        match regular_size(file) {
            Ok(None) => { skipped.push(skip(file, "This is not a regular file")); continue }
            Ok(Some(bytes)) if bytes > s.max_file_bytes => {
                skipped.push(skip(file, format!("The file is too large: {bytes} bytes with a limit of {}", s.max_file_bytes)));
                continue;
            }
            Err(e) => { skipped.push(skip(file, e.to_string())); continue }
            _ => {}
        }
        let loaded = (|| -> Result<(Vec<SeqRecord>, usize), gclab_core::Error> {
            let first = seqio::read(file)?;
            let expected = first.records_in_file.max(1) as usize;
            if s.all_records && expected > 1 { Ok((seqio::read_all(file)?, expected)) } else { Ok((vec![first], expected)) }
        })();
        let (records, expected) = match loaded { Ok(v) => v, Err(e) => { skipped.push(skip(file, e.message)); continue } };
        if s.all_records && records.len() < expected {
            skipped.push(skip(file, format!("Records parsed: {} of {expected}", records.len())));
        }
        let in_file = expected.max(records.len());
        for (ordinal, r) in records.iter().enumerate() {
            if r.bases.len() > s.max_record_length {
                skipped.push(skip(file, format!("Record “{}” is too long: {} bases with a limit of {}", r.name, r.bases.len(), s.max_record_length)));
                continue;
            }
            visit(info(file, ordinal, in_file, r), r);
            visited += 1;
        }
    }
    visited
}

/// Melting of a primer on one site: Tm of the annealing part, its shift when the duplex has mismatches, ΔG₃₇.
fn binding(primer: &[u8], site: &PrimerSite, r: &SeqRecord, c: &TmConditions, known: &mut HashMap<(Vec<u8>, Vec<u8>), (Option<f64>, Option<f64>, Option<f64>)>) -> Value {
    let bound = (site.footprint + site.arm.as_ref().map(|a| a.length + a.insertion.len() as i64).unwrap_or(0)).clamp(0, primer.len() as i64) as usize;
    let annealing = primer[primer.len() - bound..].to_vec();
    let target = primers::target(site, r);
    let mutagenic = !site.substitutions.is_empty() || site.arm.is_some();
    let (tm, shift, dg) = *known.entry((annealing.clone(), target.clone())).or_insert_with(|| {
        let mut tm = thermo::tm(&annealing, c);
        let (mut shift, mut dg) = (None, None);
        if let Some((found_shift, found_dg)) = fold::binding(&annealing, &target, c) {
            dg = Some(found_dg);
            if let Some(exact) = tm { if found_shift < -0.05 { shift = Some(found_shift); tm = Some(exact + found_shift); } }
        } else if mutagenic {
            tm = None;
        }
        (tm, shift, dg)
    });
    json!({ "site": site, "tail": primer.len() - annealing.len(), "tm": tm, "shift": shift, "dG37": dg, "exact": primer.len() == annealing.len() && !mutagenic })
}

fn upper(s: &str) -> Vec<u8> { s.bytes().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()).collect() }

fn done(groups: Vec<Value>, records: usize, listing: Listing, mut skipped: Vec<Value>) -> Value {
    let mut all = listing.skipped;
    all.append(&mut skipped);
    json!({ "groups": groups, "records": records, "files": listing.files.len(), "skipped": all, "limits": listing.limits, "leftOut": listing.left_out })
}

pub fn call(method: &str, params: Value) -> Result<Value, CallError> {
    match method {
        "search.defaults" => {
            let s = Settings::default();
            Ok(json!({ "recursive": s.recursive, "allRecords": s.all_records, "maxEntries": s.max_entries, "maxFiles": s.max_files, "maxFileBytes": s.max_file_bytes,
                "maxTotalBytes": s.max_total_bytes, "maxRecordLength": s.max_record_length, "maxHitsPerRecord": s.max_hits_per_record }))
        }
        // The index: what is in the folder (name, length, topology, feature count of every record).
        "search.scan" => {
            let (folder, s): (PathBuf, Settings) = args(method, params)?;
            let listing = list(&folder, &s);
            let (mut records, mut skipped, mut total) = (vec![], vec![], 0usize);
            walk(&listing.files, &s, &mut skipped, &mut |i, r| { total += r.bases.len(); records.push(i) });
            let mut v = done(vec![], records.len(), listing, skipped);
            v["index"] = json!(records);
            v["totalLength"] = json!(total);
            Ok(v)
        }
        "search.motif" => {
            let (folder, s, pattern, mismatches, both): (PathBuf, Settings, String, i64, bool) = args(method, params)?;
            let p = upper(&pattern);
            let listing = list(&folder, &s);
            let (mut groups, mut skipped) = (vec![], vec![]);
            let n = walk(&listing.files, &s, &mut skipped, &mut |i, r| {
                let hits = motif::find(&p, r, mismatches, both);
                if !hits.is_empty() { groups.push(json!({ "record": i, "total": hits.len(), "hits": &hits[..hits.len().min(s.max_hits_per_record)] })) }
            });
            Ok(done(groups, n, listing, skipped))
        }
        "search.amino" => {
            let (folder, s, pattern, code, both): (PathBuf, Settings, String, i64, bool) = args(method, params)?;
            let code = GeneticCode::with(code);
            let listing = list(&folder, &s);
            let (mut groups, mut skipped) = (vec![], vec![]);
            let n = walk(&listing.files, &s, &mut skipped, &mut |i, r| {
                let hits = motif::find_amino(pattern.trim(), r, code, both);
                if !hits.is_empty() { groups.push(json!({ "record": i, "total": hits.len(), "hits": &hits[..hits.len().min(s.max_hits_per_record)] })) }
            });
            Ok(done(groups, n, listing, skipped))
        }
        "search.primer" => {
            let (folder, s, primer, min3, mm, c): (PathBuf, Settings, String, i64, i64, TmConditions) = args(method, params)?;
            let p = upper(&primer);
            let listing = list(&folder, &s);
            let (mut groups, mut skipped, mut known) = (vec![], vec![], HashMap::new());
            let n = walk(&listing.files, &s, &mut skipped, &mut |i, r| {
                let mut found = primers::sites(&p, r, min3, mm);
                if found.is_empty() { return; }
                found.sort_by_key(|x| (x.start, x.strand));
                let kept: Vec<Value> = found.iter().take(s.max_hits_per_record).map(|site| binding(&p, site, r, &c, &mut known)).collect();
                groups.push(json!({ "record": i, "total": found.len(), "sites": kept }));
            });
            Ok(done(groups, n, listing, skipped))
        }
        "search.pair" => {
            let (folder, s, forward, reverse, min3, mm, max_length, c): (PathBuf, Settings, String, String, i64, i64, i64, TmConditions) = args(method, params)?;
            let (f, rv) = (upper(&forward), upper(&reverse));
            let listing = list(&folder, &s);
            let (mut groups, mut skipped, mut known) = (vec![], vec![], HashMap::new());
            let n = walk(&listing.files, &s, &mut skipped, &mut |i, r| {
                let found = primers::products(&f, &rv, r, min3, mm, max_length);
                if found.is_empty() { return; }
                let kept: Vec<Value> = found.iter().take(s.max_hits_per_record).map(|p| {
                    let (top, bottom) = if p.swapped { (&rv, &f) } else { (&f, &rv) };
                    json!({ "length": p.length(), "swapped": p.swapped, "wholeCircle": p.whole_circle,
                        "forward": binding(top, &p.forward, r, &c, &mut known), "reverse": binding(bottom, &p.reverse, r, &c, &mut known) })
                }).collect();
                groups.push(json!({ "record": i, "total": found.len(), "products": kept }));
            });
            Ok(done(groups, n, listing, skipped))
        }
        _ => Err(CallError::msg(format!("no such method: {method}"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_a_primer_and_a_motif_across_a_folder() {
        let dir = std::env::temp_dir().join(format!("gclab-search-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("sub")).unwrap();
        std::fs::write(dir.join("pUC19.gb"), crate::EXAMPLE_PUC19).unwrap();
        std::fs::write(dir.join("sub").join("pBR322.gb"), crate::EXAMPLE_PBR322).unwrap();
        std::fs::write(dir.join("notes.txt"), "not a sequence").unwrap();
        let s = json!({});
        let scan = call("search.scan", json!([dir, s])).unwrap();
        assert_eq!(scan["index"].as_array().unwrap().len(), 2);
        assert_eq!(scan["totalLength"], json!(2686 + 4361));
        // the EcoRI site: once in each plasmid
        let m = call("search.motif", json!([dir, s, "GAATTC", 0, true])).unwrap();
        assert_eq!(m["groups"].as_array().unwrap().len(), 2);
        // M13 forward (-20) binds pUC19 only
        let d = crate::defaults::all();
        let p = call("search.primer", json!([dir, s, "GTAAAACGACGGCCAGT", 15, 4, d["tm"]])).unwrap();
        let groups = p["groups"].as_array().unwrap();
        assert_eq!(groups.len(), 1, "{p}");
        assert!(groups[0]["record"]["file"].as_str().unwrap().ends_with("pUC19.gb"));
        assert_eq!(groups[0]["sites"][0]["exact"], json!(true));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
