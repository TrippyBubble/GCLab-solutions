//! Site-directed mutagenesis for the primer tab (the mutagenesis card): the edit from what the user
//! typed, the primer pair from the core and the amino-acid change when the edit is exactly one codon.

use gclab_core::genetic_code::GeneticCode;
use gclab_core::mutagenesis::{self, Edit, Settings};
use gclab_core::thermo::TmConditions;
use gclab_core::{codon, dna, SeqRecord};
use serde::Deserialize;
use serde_json::{json, Value};

use crate::{record_of, CallError};

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Spec {
    /// "substitution" | "insertion" | "deletion" | "codon"
    pub kind: String,
    /// zero-based position of the edit
    pub position: i64,
    #[serde(default)] pub bases: String,
    #[serde(default)] pub remove: i64,
    #[serde(default)] pub amino: String,
}

fn text(b: &[u8]) -> String { String::from_utf8_lossy(b).into_owned() }

/// The edit in words (GCLab's `Edit.kind`).
fn label(e: &Edit) -> String {
    let (removed, inserted) = (e.end - e.start, e.insert.len() as i64);
    if inserted == 0 { format!("{removed} bp deletion") }
    else if removed == 0 { format!("{inserted} nt insertion") }
    else if removed == inserted { if removed == 1 { "base substitution".into() } else { format!("{removed} bp substitution") } }
    else { format!("{removed} bp replaced with {inserted} nt") }
}

fn edit_of(spec: &Spec, r: &SeqRecord) -> Option<Edit> {
    let start = spec.position.clamp(0, (r.length() - 1).max(0));
    match spec.kind.as_str() {
        "substitution" => { let b = dna::clean(&spec.bases); if b.is_empty() { None } else { Some(Edit { start, end: start + b.len() as i64, insert: b }) } }
        "insertion" => { let b = dna::clean(&spec.bases); if b.is_empty() { None } else { Some(Edit { start, end: start, insert: b }) } }
        "deletion" => if spec.remove > 0 { Some(Edit { start, end: start + spec.remove, insert: vec![] }) } else { None },
        "codon" => {
            // the most frequent codon of the amino acid in E. coli (the core's usage table)
            let letter = spec.amino.to_uppercase().bytes().next()?;
            let usage = codon::library().1.iter().find(|u| u.id == "e_coli")?;
            let best = usage.codons(letter, GeneticCode::standard()).into_iter().next()?.0;
            Some(Edit { start, end: start + 3, insert: best })
        }
        _ => None,
    }
}

/// Which amino acid results when the edit is exactly one codon in the frame of the CDS around it.
fn amino_change(e: &Edit, r: &SeqRecord) -> Option<(String, String)> {
    if e.insert.len() != 3 || e.end - e.start != 3 { return None; }
    let n = r.length();
    if n < 3 { return None; }
    let cds = r.features.iter().find(|f| f.kind == "CDS" && f.segments.iter().any(|s| e.start >= s.start && e.end <= s.end));
    let strand = cds.and_then(|f| f.segments.first()).map_or(1, |s| s.strand);
    if let Some(f) = cds {
        let start = f.segments.iter().map(|s| s.start).min().unwrap_or(0);
        if (e.start - start) % 3 != 0 { return None; }
    }
    let mut old: Vec<u8> = vec![];
    for i in e.start..e.start + 3 {
        if !(r.circular || (i >= 0 && i < n)) { return None; }
        old.push(r.bases[i.rem_euclid(n) as usize]);
    }
    let (a, b) = if strand > 0 { (old, e.insert.clone()) } else { (dna::reverse_complement(&old), dna::reverse_complement(&e.insert)) };
    let code = GeneticCode::standard();
    Some((code.translate(&a, false), code.translate(&b, false)))
}

pub fn design(record: Value, spec: Spec, scheme: Value, target_tm: f64, c: TmConditions) -> Result<Value, CallError> {
    let r = record_of(record)?;
    let Some(edit) = edit_of(&spec, &r) else { return Ok(json!({ "edit": null, "label": null, "pair": null, "aminoChange": null })); };
    let mut s = Settings::default();
    s.scheme = serde_json::from_value(scheme).map_err(|e| CallError::msg(format!("mutagenesis scheme: {e}")))?;
    s.target_tm = target_tm;
    let pair = mutagenesis::design(&r, &edit, &s, &c).map(|p| json!({
        "forward": text(&p.forward), "reverse": text(&p.reverse), "forwardTm": p.forward_tm, "reverseTm": p.reverse_tm, "mutantTm": p.mutant_tm,
        "leftArm": p.left_arm, "rightArm": p.right_arm, "warnings": p.warnings,
    }));
    let change = amino_change(&edit, &r).map(|(from, to)| json!({ "from": from, "to": to }));
    Ok(json!({ "edit": edit, "label": label(&edit), "pair": pair, "aminoChange": change, "inserted": text(&edit.insert) }))
}

/// The molecule after the edit, as a new record (features move with the bases).
pub fn mutant(record: Value, edit: Edit, position: i64) -> Result<Value, CallError> {
    let r = record_of(record)?;
    let mut out = mutagenesis::apply(&edit, &r);
    out.name = format!("{}_mutant", r.name);
    out.definition = format!("Mutagenesis: {} at position {} · {}", label(&edit), position, r.name);
    serde_json::to_value(out).map_err(|e| CallError::msg(e.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use gclab_core::seqio;

    #[test]
    fn a_codon_edit_gives_a_pair_and_the_amino_change() {
        let rec = seqio::genbank::parse_str(crate::EXAMPLE_PBR322).unwrap();
        // the first CDS on the forward strand: change its second codon to alanine
        let cds = rec.features.iter().find(|f| f.kind == "CDS" && f.segments.len() == 1 && f.segments[0].strand > 0).unwrap();
        let at = cds.segments[0].start + 3;
        let v = design(serde_json::to_value(&rec).unwrap(), Spec { kind: "codon".into(), position: at, bases: String::new(), remove: 0, amino: "A".into() },
            json!("Overlapping (QuikChange)"), 60.0, TmConditions::default()).unwrap();
        assert_eq!(v["aminoChange"]["to"], "A");
        assert_eq!(v["label"], "3 bp substitution");
        assert!(v["pair"]["forward"].as_str().unwrap().len() > 20);
        let edit: Edit = serde_json::from_value(v["edit"].clone()).unwrap();
        let m: SeqRecord = serde_json::from_value(mutant(serde_json::to_value(&rec).unwrap(), edit, at + 1).unwrap()).unwrap();
        assert_eq!(m.length(), rec.length());
        assert_eq!(&m.bases[at as usize..at as usize + 3], v["inserted"].as_str().unwrap().as_bytes());
    }
}
