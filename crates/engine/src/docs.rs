//! Documents: a sequence file opened in a tab. Reading keeps every record of the file; saving writes GenBank
//! files in place (a file of several records is rewritten whole) and sends edits of any other format (FASTA,
//! SnapGene, EMBL, GFF3) to a GenBank copy beside the original.

use crate::{args, core_err, files, r_json, record_of, CallError};
use gclab_core::genetic_code::GeneticCode;
use gclab_core::{dna, seqio, SeqRecord};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn ext_of(p: &Path) -> String { p.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default() }

/// How the file is kept on disk: `genbank` files take edits in place, the rest go to a `.gb` copy.
fn source_of(p: &Path) -> &'static str {
    let e = ext_of(p);
    if seqio::format::is(seqio::format::GENBANK, &e) { "genbank" }
    else if seqio::format::is(seqio::format::SNAPGENE, &e) { "snapgene" }
    else if seqio::format::is(seqio::format::FASTA, &e) { "fasta" }
    else { "other" }
}

fn note_of(p: &Path) -> Option<String> {
    let stem = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    match source_of(p) {
        "genbank" => None,
        "fasta" => Some(format!("FASTA не хранит признаки — правки сохраняются в GenBank-копию рядом ({stem}.gb).")),
        "snapgene" => Some("Файл SnapGene открыт только для чтения — правки сохраняются в GenBank-копию рядом.".into()),
        _ => Some(format!("Правки этого формата сохраняются в GenBank-копию рядом ({stem}.gb).")),
    }
}

fn open(path: &Path) -> Result<Value, CallError> {
    let all = seqio::read_all(path).map_err(core_err)?;
    if all.is_empty() { return Err(CallError::msg("В файле нет последовательностей")); }
    let records: Vec<Value> = all.iter().map(r_json).collect::<Result<_, _>>()?;
    Ok(json!({
        "path": path,
        "name": path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default(),
        "source": source_of(path),
        "note": note_of(path),
        "records": records,
        "modified": files::modified(path),
    }))
}

/// Atomic text write: a temporary file beside the target, then a rename.
fn write_text(path: &Path, text: &str) -> Result<(), CallError> {
    let tmp = path.with_extension(format!("{}.tmp-gclab", ext_of(path)));
    std::fs::write(&tmp, text).map_err(|e| CallError::msg(format!("Не удалось сохранить: {e}")))?;
    std::fs::rename(&tmp, path).map_err(|e| { let _ = std::fs::remove_file(&tmp); CallError::msg(format!("Не удалось сохранить: {e}")) })
}

/// Translation of every CDS by its /codon_start and /transl_table; the first codon of a complete CDS reads M
/// when it is a start codon of that code. Answer: feature id → [[middle base index, amino acid letter], …].
pub fn translations(r: &SeqRecord) -> Value {
    let n = r.bases.len() as i64;
    let mut out = serde_json::Map::new();
    for f in r.features.iter().filter(|f| f.kind == "CDS") {
        let mut idx: Vec<i64> = vec![];
        for s in f.segments.iter().filter(|s| s.start >= 0 && s.end <= n && s.start < s.end) {
            if s.strand < 0 { idx.extend((s.start..s.end).rev()) } else { idx.extend(s.start..s.end) }
        }
        let shift = (f.qualifier("codon_start").and_then(|v| v.trim().parse::<i64>().ok()).unwrap_or(1) - 1).clamp(0, 2) as usize;
        if idx.len() < shift + 3 { continue; }
        let code = GeneticCode::with(f.qualifier("transl_table").and_then(|v| v.trim().parse::<i64>().ok()).unwrap_or(1));
        let reverse = f.strand() < 0;
        let base = |i: i64| -> u8 { let b = r.bases[i as usize].to_ascii_uppercase(); if reverse { dna::complement(b) } else { b } };
        let mut codons: Vec<Value> = Vec::with_capacity(idx.len() / 3);
        let mut k = shift;
        while k + 2 < idx.len() {
            let (c0, c1, c2) = (base(idx[k]), base(idx[k + 1]), base(idx[k + 2]));
            let mut aa = code.translate_codon(c0, c1, c2);
            if k == shift && shift == 0 && !f.partial_five_prime() && code.start_kind(c0, c1, c2).0 { aa = b'M'; }
            codons.push(json!([idx[k + 1], (aa as char).to_string()]));
            k += 3;
        }
        out.insert(f.id.clone(), Value::Array(codons));
    }
    Value::Object(out)
}

pub fn call(method: &str, params: Value) -> Result<Value, CallError> {
    match method {
        "doc.open" => {
            let (path,): (PathBuf,) = args(method, params)?;
            open(&path)
        }
        // A file that arrives as bytes (dropped on the window, or picked in the browser): it is copied into the
        // project folder under a free name, then opened from there.
        "doc.importBytes" => {
            let (folder, name, data): (PathBuf, String, String) = args(method, params)?;
            let bytes = crate::b64_decode(&data).ok_or_else(|| CallError::msg("Файл не прочитать: данные повреждены."))?;
            std::fs::create_dir_all(&folder).map_err(|e| CallError::msg(format!("Не удалось создать папку: {e}")))?;
            let dest = files::unique(&folder, &name);
            std::fs::write(&dest, bytes).map_err(|e| CallError::msg(format!("Не удалось добавить «{name}»: {e}")))?;
            Ok(json!(dest))
        }
        // Save the shown record. `records` is the whole file with the edit already in place at `index`.
        "doc.save" => {
            let (path, records, index): (PathBuf, Vec<Value>, usize) = args(method, params)?;
            let in_place = source_of(&path) == "genbank";
            let target = if in_place { path.clone() } else {
                let stem = path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                files::unique(path.parent().unwrap_or(Path::new(".")), &format!("{stem}.gb"))
            };
            if in_place && records.len() > 1 {
                let mut text = String::new();
                for v in records { text.push_str(&seqio::genbank::write(&record_of(v)?)); }
                write_text(&target, &text)?;
            } else {
                let v = records.into_iter().nth(index).ok_or_else(|| CallError::msg("Нет записи для сохранения"))?;
                seqio::write(&record_of(v)?, &target, None).map_err(core_err)?;
            }
            Ok(json!({ "path": target, "redirected": target != path, "modified": files::modified(&target) }))
        }
        // A record made by a tool (a PCR product, an assembled construct, an optimised gene) becomes a new
        // GenBank file in the project folder under a free name.
        "doc.create" => {
            let (folder, name, record): (PathBuf, String, Value) = args(method, params)?;
            let clean = name.trim().replace(['/', '\\'], "-").replace(':', " ");
            if clean.is_empty() { return Err(CallError::msg("Нужно название")); }
            let mut r = record_of(record)?;
            if r.bases.is_empty() { return Err(CallError::msg("В последовательности нет оснований")); }
            if r.name.is_empty() || r.name == SeqRecord::default().name { r.name = clean.replace(' ', "_"); }
            std::fs::create_dir_all(&folder).map_err(|e| CallError::msg(format!("Не удалось создать папку: {e}")))?;
            let dest = files::unique(&folder, &format!("{clean}.gb"));
            seqio::write(&r, &dest, None).map_err(core_err)?;
            Ok(json!(dest))
        }
        // Export one record to a chosen path; the extension decides the format (.fasta, .gb, .dna, .embl, .gff3).
        "doc.export" => {
            let (record, path): (Value, PathBuf) = args(method, params)?;
            seqio::write(&record_of(record)?, &path, None).map_err(core_err)?;
            Ok(json!({}))
        }
        // The same as text (base64 for SnapGene), for the browser bridge where there is no save dialog.
        "doc.exportBytes" => {
            let (record, ext): (Value, String) = args(method, params)?;
            let bytes = seqio::write_bytes(&record_of(record)?, &ext, None).map_err(core_err)?;
            Ok(json!(crate::b64_encode(&bytes)))
        }
        // A trace file (.ab1) parsed by the core: [{name, path, trace}].
        "doc.traces" => {
            let (paths,): (Vec<PathBuf>,) = args(method, params)?;
            let mut out = vec![];
            for p in paths {
                let name = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                let data = std::fs::read(&p).map_err(|e| CallError::msg(format!("Не открыть файл {}: {e}", p.display())))?;
                match gclab_core::sanger::parse(&data) {
                    Ok(t) => out.push(json!({ "name": name, "path": p, "trace": t })),
                    Err(e) => out.push(json!({ "name": name, "path": p, "error": e.message })),
                }
            }
            Ok(json!(out))
        }
        // Records of other files, for the "other molecule" pickers: [{path, name, record}] with the first record.
        "doc.records" => {
            let (paths,): (Vec<PathBuf>,) = args(method, params)?;
            let mut out = vec![];
            for p in paths {
                let name = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                match seqio::read_all(&p) {
                    Ok(all) => for (k, r) in all.iter().enumerate() {
                        let title = if all.len() > 1 { format!("{name} · {}", r.name) } else { name.clone() };
                        out.push(json!({ "path": p, "name": title, "ordinal": k, "record": r_json(r)? }));
                    },
                    Err(e) => out.push(json!({ "path": p, "name": name, "error": e.message })),
                }
            }
            Ok(json!(out))
        }
        _ => Err(CallError::msg(format!("нет такого метода: {method}"))),
    }
}
