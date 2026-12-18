//! The project folder: the tree of files, new folders and files, rename, move, copy, trash, import.
//! Everything the left panel of the window does with the disk is here.

use crate::{args, CallError};
use gclab_core::seqio;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

/// File extensions the core reads as sequences (what the open dialog offers and the tree marks as sequences).
pub const SEQUENCE_EXT: &[&str] = &["gb", "gbk", "genbank", "gbff", "ape", "fa", "fasta", "fna", "ffn", "faa", "fas", "seq", "dna", "embl", "emb", "gff", "gff3"];
pub const TRACE_EXT: &[&str] = &["ab1", "abi", "scf"];
const TABLE_EXT: &[&str] = &["csv", "tsv", "tab"];
const TEXT_EXT: &[&str] = &["txt", "md", "markdown", "log", "json", "xml", "yaml", "yml"];

fn err(what: &str, e: impl std::fmt::Display) -> CallError { CallError::msg(format!("{what}: {e}")) }

fn ext_of(p: &Path) -> String { p.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default() }

pub fn kind_of(p: &Path) -> &'static str {
    let e = ext_of(p);
    if SEQUENCE_EXT.contains(&e.as_str()) { "sequence" }
    else if TRACE_EXT.contains(&e.as_str()) { "trace" }
    else if TABLE_EXT.contains(&e.as_str()) { "table" }
    else if TEXT_EXT.contains(&e.as_str()) { "text" }
    else { "other" }
}

fn home() -> PathBuf {
    std::env::var_os("HOME").or_else(|| std::env::var_os("USERPROFILE")).map(PathBuf::from).unwrap_or_else(|| PathBuf::from("."))
}

/// ~/Documents/GCLab: where sequences live unless the user picks another folder.
pub fn default_folder() -> PathBuf { home().join("Documents").join("GCLab") }

/// A new folder gets the two examples, so there is something to start with.
fn prepare(folder: &Path) -> Result<(), CallError> {
    if folder.exists() { return Ok(()); }
    std::fs::create_dir_all(folder).map_err(|e| err("Could not create the folder", e))?;
    for (name, text) in [("pUC19 (example).gb", crate::EXAMPLE_PUC19), ("pBR322 (example).gb", crate::EXAMPLE_PBR322)] {
        let _ = std::fs::write(folder.join(name), text);
    }
    Ok(())
}

fn scan(dir: &Path, depth: usize) -> Vec<Value> {
    if depth >= 12 { return vec![]; }
    let Ok(rd) = std::fs::read_dir(dir) else { return vec![] };
    let mut items: Vec<(bool, String, PathBuf)> = rd
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            if name.starts_with('.') { return None; }
            let p = e.path();
            Some((p.is_dir(), name, p))
        })
        .collect();
    items.sort_by(|a, b| (!a.0, a.1.to_lowercase()).cmp(&(!b.0, b.1.to_lowercase())));
    items
        .into_iter()
        .map(|(is_dir, name, p)| {
            if is_dir { json!({ "path": p, "name": name, "kind": "folder", "children": scan(&p, depth + 1) }) }
            else {
                let size = std::fs::metadata(&p).map(|m| m.len()).unwrap_or(0);
                json!({ "path": p, "name": name, "kind": kind_of(&p), "size": size })
            }
        })
        .collect()
}

pub fn unique(dir: &Path, name: &str) -> PathBuf {
    let p = Path::new(name);
    let base = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let ext = p.extension().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let mut url = dir.join(name);
    let mut n = 2;
    while url.exists() {
        url = dir.join(if ext.is_empty() { format!("{base} {n}") } else { format!("{base} {n}.{ext}") });
        n += 1;
    }
    url
}

fn clean_name(name: &str) -> String { name.trim().replace(['/', '\\'], "-").replace(':', " ") }

fn copy_any(src: &Path, dst: &Path) -> std::io::Result<()> {
    if src.is_dir() {
        std::fs::create_dir_all(dst)?;
        for e in std::fs::read_dir(src)? {
            let e = e?;
            copy_any(&e.path(), &dst.join(e.file_name()))?;
        }
        Ok(())
    } else {
        std::fs::copy(src, dst).map(|_| ())
    }
}

fn move_any(src: &Path, dst: &Path) -> std::io::Result<()> {
    match std::fs::rename(src, dst) {
        Ok(()) => Ok(()),
        // another disk: copy, then remove the original
        Err(_) => { copy_any(src, dst)?; if src.is_dir() { std::fs::remove_dir_all(src) } else { std::fs::remove_file(src) } }
    }
}

/// To the system Trash where there is one (macOS: ~/.Trash, Linux: ~/.local/share/Trash/files); on other
/// systems the file goes to a `.gclab-trash` folder beside it, never deleted outright.
fn trash(p: &Path) -> std::io::Result<PathBuf> {
    let name = p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let bin = if cfg!(target_os = "macos") { home().join(".Trash") }
        else if cfg!(target_os = "linux") { home().join(".local/share/Trash/files") }
        else { p.parent().unwrap_or(Path::new(".")).join(".gclab-trash") };
    std::fs::create_dir_all(&bin)?;
    let dst = unique(&bin, &name);
    move_any(p, &dst)?;
    Ok(dst)
}

pub fn call(method: &str, params: Value) -> Result<Value, CallError> {
    match method {
        "fs.defaultFolder" => Ok(json!(default_folder())),
        "fs.tree" => {
            let (folder,): (PathBuf,) = args(method, params)?;
            prepare(&folder)?;
            Ok(json!({ "folder": folder, "name": folder.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(), "children": scan(&folder, 0) }))
        }
        "fs.createFolder" => {
            let (parent, name): (PathBuf, String) = args(method, params)?;
            let clean = clean_name(&name);
            if clean.is_empty() { return Err(CallError::msg("Empty name")); }
            let p = unique(&parent, &clean);
            std::fs::create_dir_all(&p).map_err(|e| err("Could not create the folder", e))?;
            Ok(json!(p))
        }
        "fs.createText" => {
            let (parent, name, ext, content): (PathBuf, String, String, String) = args(method, params)?;
            let clean = clean_name(&name);
            if clean.is_empty() { return Err(CallError::msg("Empty name")); }
            std::fs::create_dir_all(&parent).map_err(|e| err("Could not create the folder", e))?;
            let p = unique(&parent, &format!("{clean}.{ext}"));
            std::fs::write(&p, content).map_err(|e| err("Could not create the file", e))?;
            Ok(json!(p))
        }
        "fs.rename" => {
            let (path, name): (PathBuf, String) = args(method, params)?;
            let clean = clean_name(&name);
            if clean.is_empty() { return Err(CallError::msg("Empty name")); }
            let ext = path.extension().map(|e| e.to_string_lossy().into_owned()).unwrap_or_default();
            let file = if ext.is_empty() || path.is_dir() || clean.to_lowercase().ends_with(&format!(".{}", ext.to_lowercase())) { clean } else { format!("{clean}.{ext}") };
            let target = path.parent().unwrap_or(Path::new(".")).join(&file);
            if target == path { return Ok(json!(path)); }
            if target.exists() { return Err(CallError::msg(format!("“{file}” already exists in this folder"))); }
            move_any(&path, &target).map_err(|e| err("Could not rename", e))?;
            Ok(json!(target))
        }
        "fs.move" => {
            let (path, dir): (PathBuf, PathBuf) = args(method, params)?;
            if path.parent() == Some(dir.as_path()) || dir == path || dir.starts_with(&path) { return Ok(json!(path)); }
            let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
            let target = unique(&dir, &name);
            move_any(&path, &target).map_err(|e| err("Could not move", e))?;
            Ok(json!(target))
        }
        "fs.copy" => {
            // copies (import from outside, duplicate, paste): every source lands in `dir` under a free name
            let (sources, dir): (Vec<PathBuf>, PathBuf) = args(method, params)?;
            std::fs::create_dir_all(&dir).map_err(|e| err("Could not create the folder", e))?;
            let mut out = vec![];
            for s in sources {
                if dir == s || dir.starts_with(&s) { return Err(CallError::msg("A folder cannot be put inside itself")); }
                let name = s.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
                let dst = unique(&dir, &name);
                copy_any(&s, &dst).map_err(|e| err(&format!("Could not add “{name}”"), e))?;
                out.push(dst);
            }
            Ok(json!(out))
        }
        "fs.trash" => {
            let (path,): (PathBuf,) = args(method, params)?;
            trash(&path).map_err(|e| err("Could not move to the Trash", e))?;
            Ok(json!({}))
        }
        "fs.readText" => {
            let (path,): (PathBuf,) = args(method, params)?;
            let meta = std::fs::metadata(&path).map_err(|e| err("Cannot read the file", e))?;
            if meta.len() > 5_000_000 { return Err(CallError::msg("The file is larger than 5 MB — open it in another program.")); }
            let bytes = std::fs::read(&path).map_err(|e| err("Cannot read the file", e))?;
            Ok(json!(String::from_utf8_lossy(&bytes)))
        }
        "fs.writeText" => {
            let (path, content): (PathBuf, String) = args(method, params)?;
            std::fs::write(&path, content).map_err(|e| err("Could not write the file", e))?;
            Ok(json!({}))
        }
        "fs.writeBytes" => {
            let (path, data): (PathBuf, String) = args(method, params)?;
            let bytes = crate::b64_decode(&data).ok_or_else(|| CallError::msg("The data is damaged"))?;
            std::fs::write(&path, bytes).map_err(|e| err("Could not write the file", e))?;
            Ok(json!({}))
        }
        "fs.readBytes" => {
            let (path,): (PathBuf,) = args(method, params)?;
            let bytes = std::fs::read(&path).map_err(|e| err("Cannot read the file", e))?;
            Ok(json!(crate::b64_encode(&bytes)))
        }
        "fs.exists" => {
            let (path,): (PathBuf,) = args(method, params)?;
            Ok(json!(path.exists()))
        }
        "fs.modified" => {
            let (path,): (PathBuf,) = args(method, params)?;
            Ok(json!(modified(&path)))
        }
        // every sequence file under the folder, flat: for the "other molecule" pickers in assembly, alignment and clones
        "fs.sequences" => {
            let (folder, kind): (PathBuf, String) = args(method, params)?;
            let mut out = vec![];
            walk(&folder, 0, &mut |p| if kind_of(p) == kind { out.push(p.to_path_buf()) });
            out.sort_by_key(|p| p.file_name().map(|n| n.to_string_lossy().to_lowercase()).unwrap_or_default());
            Ok(json!(out))
        }
        "fs.newSequence" => {
            // New sequence: plain bases, FASTA or a whole GenBank record pasted into the sheet
            // `ext` is the file format: "gb" for a sequence, "fasta" for a primer (primers are kept as FASTA)
            let (folder, name, text, circular, ext): (PathBuf, String, String, bool, String) = args(method, params)?;
            let ext = if ext == "fasta" { "fasta" } else { "gb" };
            let clean = clean_name(&name);
            if clean.is_empty() { return Err(CallError::msg("A name is needed")); }
            let mut r = if text.trim_start().starts_with("LOCUS") { seqio::genbank::parse_str(&text).map_err(crate::core_err)? } else {
                let body: String = text.lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join("");
                let mut r = gclab_core::SeqRecord::default();
                r.bases = gclab_core::dna::clean(&body);
                r.circular = circular;
                r
            };
            if r.bases.is_empty() { return Err(CallError::msg("No nucleotides (A, C, G, T and IUPAC codes)")); }
            r.name = clean.replace(' ', "_");
            std::fs::create_dir_all(&folder).map_err(|e| err("Could not create the folder", e))?;
            let dest = unique(&folder, &format!("{clean}.{ext}"));
            seqio::write(&r, &dest, None).map_err(crate::core_err)?;
            Ok(json!(dest))
        }
        _ => Err(CallError::msg(format!("no such method: {method}"))),
    }
}

pub fn modified(path: &Path) -> Option<u64> {
    std::fs::metadata(path).ok()?.modified().ok()?.duration_since(std::time::UNIX_EPOCH).ok().map(|d| d.as_millis() as u64)
}

pub fn walk(dir: &Path, depth: usize, f: &mut dyn FnMut(&Path)) {
    if depth >= 12 { return; }
    let Ok(rd) = std::fs::read_dir(dir) else { return };
    let mut items: Vec<PathBuf> = rd.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| !p.file_name().map(|n| n.to_string_lossy().starts_with('.')).unwrap_or(true)).collect();
    items.sort();
    for p in items {
        if p.is_dir() { walk(&p, depth + 1, f) } else { f(&p) }
    }
}
