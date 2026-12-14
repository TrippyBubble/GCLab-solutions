//! Host methylation against restriction sites, as rows ready to show (the methylation scan).
//! The status of a site, the marks and the motifs come from the core; here they are only put together with
//! the bases around each site.

use std::collections::BTreeSet;

use gclab_core::methylation::{self, Marks, Methylase, MethylationStatus};
use gclab_core::{enzymes, motif};
use serde_json::{json, Value};

use crate::{record_of, CallError};

/// How many bases to show on each side of a site unless the methylase motif needs more.
const FLANK: i64 = 5;
const LONG: i64 = 2_000_000;

fn wrap(v: i64, n: i64) -> i64 { v.rem_euclid(n) }

fn positions(list: &[i64]) -> String {
    let mut v = list.to_vec();
    v.sort_unstable();
    v.iter().map(|p| (p + 1).to_string()).collect::<Vec<_>>().join(", ")
}

/// `names`: the enzymes to check (None — all of REBASE); `strain`: the methylases the host strain has.
pub fn scan(record: Value, names: Option<Vec<String>>, strain: Vec<Methylase>) -> Result<Value, CallError> {
    let r = record_of(record)?;
    let n = r.bases.len() as i64;
    if n == 0 { return Ok(json!({ "rows": [], "blocked": 0, "unknown": 0, "impaired": 0, "insensitive": 0, "clean": 0, "skipped": [], "reduced": false })); }
    let mut reduced = false;
    let list: Vec<enzymes::Enzyme> = match &names {
        Some(names) => names.iter().filter_map(|x| enzymes::named(x).cloned()).collect(),
        None if n > LONG => { reduced = true; enzymes::db().enzymes.iter().filter(|e| enzymes::COMMON_NAMES.contains(&e.name.as_str())).cloned().collect() }
        None => enzymes::db().enzymes.clone(),
    };
    // The marks of every methylase come from the core; a methylase the strain lacks is dropped from the map.
    let marks: Marks = methylation::methylated_positions(&r).into_iter().filter(|(me, _)| strain.contains(me)).collect();
    let hits: Vec<(Methylase, Vec<motif::MotifHit>)> = strain.iter().map(|&me| (me, motif::find(me.motif(), &r, 0, true))).collect();
    let marked: BTreeSet<i64> = marks.iter().flat_map(|(_, s)| s.iter().copied()).collect();

    let (mut blocked, mut unknown, mut impaired, mut insensitive, mut clean) = (0, 0, 0, 0, 0);
    let mut skipped: Vec<String> = vec![];
    let mut rows: Vec<(i64, String, Value)> = vec![];
    for summary in enzymes::analyze(&r, &list) {
        if summary.enzyme.methylation_dependent() {
            if !summary.sites.is_empty() { skipped.push(summary.enzyme.name.clone()); }
            continue;
        }
        for site in &summary.sites {
            let check = methylation::check(site, &r, &marks);
            let (p, len) = (site.position, site.length);
            let (mut lead, mut tail) = (FLANK, FLANK);
            let mut details: Vec<String> = vec![];
            let mut depends = false;
            for me in &check.overlapping {
                let m = me.motif().len() as i64;
                let Some((_, found)) = hits.iter().find(|(x, _)| x == me) else { continue };
                for hit in found {
                    // marks of this occurrence, as in the core: on the reverse strand the motif index counts from the end
                    let own: Vec<i64> = me.methylated_indices().iter().map(|&i| wrap(hit.start + if hit.strand > 0 { i } else { m - 1 - i }, n)).collect();
                    let inside: Vec<i64> = own.iter().copied().filter(|&q| wrap(q - p, n) < len).collect();
                    if inside.is_empty() { continue; }
                    // start of the motif relative to the site: negative — the motif begins left of the site
                    let mut shift = wrap(hit.start - p, n);
                    if shift >= len { shift -= n; }
                    let end = shift + m;
                    if shift < 0 || end > len { depends = true; }
                    lead = lead.max(2 - shift);
                    tail = tail.max(end - len + 2);
                    let stop = wrap(hit.start + m, n);
                    let mut line = format!("{}: мотив {} в {}..{}", me.raw(), String::from_utf8_lossy(me.motif()), hit.start + 1, if stop == 0 { n } else { stop });
                    if hit.strand < 0 { line.push_str(" (обратная цепь)"); }
                    line.push_str(&format!(", метка {} на парах оснований {}; в сайт попадает {}.", me.modification(), positions(&own), positions(&inside)));
                    details.push(line);
                }
            }
            // the window: up to the ends on a linear molecule, never longer than the molecule on a circle
            if r.circular {
                let room = (n - len).max(0);
                if lead + tail > room { lead = lead.min(room / 2); tail = tail.min(room - lead); }
            } else {
                lead = lead.min(p);
                tail = tail.min((n - p - len).max(0));
            }
            let mut runs: Vec<Value> = vec![];
            let mut buffer = String::new();
            let (mut run_site, mut run_marked) = (false, false);
            for k in -lead..len + tail {
                let pos = wrap(p + k, n);
                let in_site = k >= 0 && k < len;
                let is_marked = marked.contains(&pos);
                if !buffer.is_empty() && (in_site != run_site || is_marked != run_marked) {
                    runs.push(json!({ "text": buffer, "inSite": run_site, "marked": run_marked }));
                    buffer = String::new();
                }
                run_site = in_site;
                run_marked = is_marked;
                buffer.push(r.bases[pos as usize] as char);
            }
            if !buffer.is_empty() { runs.push(json!({ "text": buffer, "inSite": run_site, "marked": run_marked })); }
            let answer = match check.status {
                MethylationStatus::Blocked => { blocked += 1; "blocked" }
                MethylationStatus::Unknown => { unknown += 1; "unknown" }
                MethylationStatus::Impaired => { impaired += 1; "impaired" }
                MethylationStatus::NotBlocked if check.overlapping.is_empty() => { clean += 1; "clean" }
                MethylationStatus::NotBlocked => { insensitive += 1; "insensitive" }
            };
            rows.push((p, check.enzyme.to_lowercase(), json!({
                "check": check, "answer": answer, "start": p, "end": p + len, "runs": runs,
                "windowFirst": wrap(p - lead, n) + 1, "windowLast": wrap(p + len + tail - 1, n) + 1,
                "details": details, "dependsOnNeighbours": depends,
            })));
        }
    }
    rows.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    skipped.sort_by_key(|s| s.to_lowercase());
    let strains: Vec<Value> = Methylase::ALL.iter().map(|me| json!({
        "name": me.raw(), "motif": String::from_utf8_lossy(me.motif()), "modification": me.modification(),
        "deficient": me.deficient_genotype(), "strains": me.example_strains(),
    })).collect();
    Ok(json!({
        "rows": rows.into_iter().map(|x| x.2).collect::<Vec<_>>(), "blocked": blocked, "unknown": unknown, "impaired": impaired,
        "insensitive": insensitive, "clean": clean, "skipped": skipped, "reduced": reduced, "methylases": strains,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dam_blocks_an_overlapping_site() {
        // TGATCA is BclI, whose site holds GATC: Dam methylation blocks it (REBASE), and without Dam it is clean.
        let rec = json!({ "name": "t", "definition": "", "accession": "", "version": "", "molecule": "DNA", "circular": false, "division": "",
            "date": null, "bases": "ACGTACGTACTGATCAACGTACGTAC", "features": [], "headerExtra": [], "recordsInFile": 1 });
        let with = scan(rec.clone(), Some(vec!["BclI".into()]), vec![Methylase::Dam]).unwrap();
        assert_eq!(with["rows"].as_array().unwrap().len(), 1);
        assert_eq!(with["rows"][0]["answer"], "blocked");
        assert_eq!(with["blocked"], 1);
        let runs = with["rows"][0]["runs"].as_array().unwrap();
        assert!(runs.iter().any(|x| x["inSite"] == true && x["marked"] == true));
        let without = scan(rec, Some(vec!["BclI".into()]), vec![]).unwrap();
        assert_eq!(without["rows"][0]["answer"], "clean");
    }
}
