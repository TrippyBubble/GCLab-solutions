//! Primer report and PCR products put together for the primer tab (the work the primer panel does around
//! the core calls): where a primer anneals, which part of it counts for Tm, what a mutagenic primer changes,
//! the numbers of an amplicon and the product as a new record with the template's features carried over.

use gclab_core::model::{SeqFeature, SeqQualifier, SeqSegment};
use gclab_core::primers::{self, PrimerReport, PrimerSite, Product};
use gclab_core::thermo::{self, TmConditions};
use gclab_core::{dna, fold, SeqRecord};
use serde_json::{json, Value};

use crate::{record_of, CallError};

const MIN3: i64 = 15;

fn clean(s: &str) -> Vec<u8> { dna::clean(s) }
fn text(b: &[u8]) -> String { String::from_utf8_lossy(b).into_owned() }
fn to_value<T: serde::Serialize>(v: &T) -> Result<Value, CallError> { serde_json::to_value(v).map_err(|e| CallError::msg(e.to_string())) }

/// Bases of the primer that take part in annealing (arm, insertion and the 3' part); the rest is a 5' tail.
fn bound(s: &PrimerSite) -> i64 { s.footprint + s.arm.as_ref().map_or(0, |a| a.length + a.insertion.len() as i64) }

/// What the primer changes in the template, in words.
fn mutation(s: &PrimerSite) -> Option<String> {
    let mut parts: Vec<String> = vec![];
    if !s.substitutions.is_empty() {
        let mut list = s.substitutions.clone();
        list.sort_by_key(|x| x.position);
        let t: Vec<String> = list.iter().map(|x| format!("{} {}→{}", x.position + 1, x.from as char, x.to as char)).collect();
        parts.push(format!("{}{}", if t.len() == 1 { "substitution " } else { "substitutions " }, t.join(", ")));
    }
    if let Some(a) = &s.arm {
        let inserted = a.insertion.len() as i64;
        if a.deleted == 0 { parts.push(format!("insertion of {} nt before {}", inserted, a.gap_start + 1)); }
        else if inserted == 0 { parts.push(format!("deletion of {} bp ({}–{})", a.deleted, a.gap_start + 1, if a.gap_end == 0 { a.gap_start + a.deleted } else { a.gap_end })); }
        else { parts.push(format!("region replacement {} bp (from {}) with {} nt", a.deleted, a.gap_start + 1, inserted)); }
    }
    if parts.is_empty() { None } else { Some(parts.join("; ")) }
}

/// One primer against the open molecule: the report, its warnings and the annealing sites.
pub fn primer(seq: String, record: Value, c: TmConditions) -> Result<Value, CallError> {
    let r = record_of(record)?;
    let p = clean(&seq);
    if p.is_empty() { return Ok(json!({ "sequence": "", "report": null, "warnings": [], "sites": [] })); }
    let sites = if p.len() >= 8 { primers::sites(&p, &r, MIN3, 4) } else { vec![] };
    // Tm goes by the annealing part when the primer has a 5' tail; for a mutagenic primer it is the Tm of the
    // duplex with its mismatches at the best site.
    let best = sites.iter().max_by_key(|s| (bound(s), -s.mismatches));
    let part: Option<Vec<u8>> = best.and_then(|s| { let b = bound(s) as usize; if b < p.len() { Some(p[p.len() - b..].to_vec()) } else { None } });
    let target: Option<Vec<u8>> = best.and_then(|s| if !s.substitutions.is_empty() || s.arm.is_some() { Some(primers::target(s, &r)) } else { None });
    let report = PrimerReport::analyze(&p, part.as_deref(), target.as_deref(), &c);
    let rows: Vec<Value> = sites.iter().map(|s| {
        let mut v = serde_json::to_value(s).unwrap_or(Value::Null);
        v["bound"] = json!(bound(s));
        v["mutation"] = json!(mutation(s));
        v
    }).collect();
    Ok(json!({ "sequence": text(&p), "warnings": report.warnings(), "report": to_value(&report)?, "sites": rows }))
}

/// A pair of primers: their dimer, Tm of each and the products on the open molecule with the amplicon numbers.
pub fn pair(forward: String, reverse: String, record: Value, c: TmConditions) -> Result<Value, CallError> {
    let r = record_of(record)?;
    let (f, rv) = (clean(&forward), clean(&reverse));
    let (any, end) = fold::dimer(&f, Some(&rv), &c);
    let products = primers::products(&f, &rv, &r, MIN3, 2, 20_000);
    let rows: Vec<Value> = products.iter().map(|p| {
        let (fp, rp) = if p.swapped { (&rv, &f) } else { (&f, &rv) };
        let tail = |primer: &Vec<u8>, annealed: i64| primer[primer.len().saturating_sub(annealed.max(0) as usize)..].to_vec();
        json!({
            "product": p, "id": p.id(), "sequence": text(&p.sequence), "length": p.length(),
            "gc": dna::gc_percent(&p.sequence),
            "forwardTm": thermo::tm(&tail(fp, p.forward.annealed), &c), "reverseTm": thermo::tm(&tail(rp, p.reverse.annealed), &c),
            "forwardLength": p.forward_tail + p.forward.annealed, "reverseLength": p.reverse_tail + p.reverse.annealed,
            "forwardPrimer": fp.len(), "reversePrimer": rp.len(),
            "canCircle": r.circular && p.whole_circle,
        })
    }).collect();
    Ok(json!({ "dimer": { "any": any, "end": end }, "tmForward": thermo::tm(&f, &c), "tmReverse": thermo::tm(&rv, &c), "products": rows,
        "forwardLength": f.len(), "reverseLength": rv.len() }))
}

/// The PCR product as a record: primer tails plus the template; features of the template are carried over,
/// clipped at the ends of the product (a clipped end is marked partial, as SnapGene does).
pub fn product_record(record: Value, product: Value, forward: String, reverse: String) -> Result<Value, CallError> {
    let src = record_of(record)?;
    let p: Product = serde_json::from_value(product).map_err(|e| CallError::msg(format!("cannot parse the product: {e}")))?;
    let (f, rv) = (clean(&forward), clean(&reverse));
    let (fp, rp) = if p.swapped { (&rv, &f) } else { (&f, &rv) };
    let n = src.length();
    let length = p.length();
    let tail = fp.len() as i64 - p.forward.annealed;
    let mut r = SeqRecord { name: format!("{}_PCR_{}", src.name, length), definition: format!("PCR product {} bp on the template {}", length, src.name),
        bases: p.sequence.clone(), circular: false, molecule: "DNA".into(), ..SeqRecord::default() };
    let span = length - tail - (rp.len() as i64 - p.reverse.annealed);
    for feat in src.features.iter().filter(|x| x.kind != "source") {
        let mut segs: Vec<SeqSegment> = vec![];
        let (mut cut_left, mut cut_right) = (false, false);
        // bases cut from the biological 5' end (for /codon_start of a clipped CDS)
        let (mut removed5, mut kept_any) = (0i64, false);
        for s in &feat.segments {
            // the segment relative to the start of the template stretch; on a circle shifts by the molecule length are tried
            let base = s.start - p.forward.start;
            let shifts: Vec<i64> = if src.circular { vec![base, base - n, base + n] } else { vec![base] };
            let Some(a) = shifts.into_iter().find(|&a| a < span && a + s.length() > 0) else {
                if !kept_any { removed5 += s.length(); }
                continue;
            };
            let (lo, hi) = (a.max(0), (a + s.length()).min(span));
            if lo > a { cut_left = true; }
            if hi < a + s.length() { cut_right = true; }
            if !kept_any { removed5 += if s.strand < 0 { a + s.length() - hi } else { lo - a }; }
            kept_any = true;
            segs.push(SeqSegment::new(tail + lo, tail + hi, s.strand));
        }
        if segs.is_empty() { continue; }
        let mut g = feat.clone();
        g.id = gclab_core::model::new_id();
        let whole = segs.len() == feat.segments.len();
        g.segments = segs;
        g.partial_start = feat.partial_start || cut_left;
        g.partial_end = feat.partial_end || cut_right;
        // the protein of a clipped CDS no longer matches the stretch; the frame is kept by moving /codon_start
        if cut_left || cut_right || !whole { g.set_qualifier("translation", None); }
        if feat.kind == "CDS" && removed5 > 0 {
            let cs: i64 = feat.qualifier("codon_start").and_then(|x| x.parse().ok()).unwrap_or(1);
            g.set_qualifier("codon_start", Some(&format!("{}", (cs - 1 - removed5).rem_euclid(3) + 1)));
        }
        r.features.push(g);
    }
    let mut pf = SeqFeature::new("primer_bind", vec![SeqSegment::new(0, fp.len() as i64, 1)]);
    pf.qualifiers = vec![SeqQualifier::new("label", Some("F")), SeqQualifier::new("note", Some(&text(fp)))];
    let mut pr = SeqFeature::new("primer_bind", vec![SeqSegment::new(length - rp.len() as i64, length, -1)]);
    pr.qualifiers = vec![SeqQualifier::new("label", Some("R")), SeqQualifier::new("note", Some(&text(rp)))];
    r.features.push(pf);
    r.features.push(pr);
    to_value(&r)
}

/// A whole-plasmid product closed into a circle: the template with the changes the primers bring (mutagenesis).
pub fn circle(record: Value, product: Value) -> Result<Value, CallError> {
    let src = record_of(record)?;
    let p: Product = serde_json::from_value(product).map_err(|e| CallError::msg(format!("cannot parse the product: {e}")))?;
    match primers::closed_circle(&p, &src) {
        Some(mut m) => {
            m.name = format!("{}_mut", src.name);
            m.definition = format!("Mutagenesis: {}, primers F and R", src.name);
            to_value(&m)
        }
        None => Ok(Value::Null),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gclab_core::seqio;

    fn puc19() -> Value { serde_json::to_value(seqio::genbank::parse_str(crate::EXAMPLE_PUC19).unwrap()).unwrap() }

    #[test]
    fn m13_pair_gives_one_product_with_primers_on_its_ends() {
        let c = TmConditions::default();
        let one = primer("GTAAAACGACGGCCAGT".into(), puc19(), c.clone()).unwrap();
        assert_eq!(one["sites"].as_array().unwrap().len(), 1);
        assert_eq!(one["sites"][0]["bound"], 17);
        assert!(one["sites"][0]["mutation"].is_null());
        let both = pair("GTAAAACGACGGCCAGT".into(), "CAGGAAACAGCTATGAC".into(), puc19(), c).unwrap();
        let products = both["products"].as_array().unwrap();
        assert_eq!(products.len(), 1);
        let length = products[0]["length"].as_i64().unwrap();
        assert_eq!(length, 103);
        let rec: SeqRecord = serde_json::from_value(product_record(puc19(), products[0]["product"].clone(), "GTAAAACGACGGCCAGT".into(), "CAGGAAACAGCTATGAC".into()).unwrap()).unwrap();
        assert_eq!(rec.length(), length);
        assert!(!rec.circular);
        let labels: Vec<String> = rec.features.iter().filter(|x| x.kind == "primer_bind").map(|x| x.qualifier("label").unwrap_or("").to_string()).collect();
        assert_eq!(labels, vec!["F", "R"]);
        assert!(circle(puc19(), products[0]["product"].clone()).unwrap().is_null());
    }
}
