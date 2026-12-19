//! Regressions from the core review (section 3, P0): one test per defect, on the minimal example from the review.
//! Calls go through `api::call`, the same way the application bridge makes them.

use serde_json::{json, Value};

fn call(method: &str, args: Value) -> Value {
    let a = serde_json::to_vec(&args).unwrap();
    match gclab_core::api::call(method, &a) {
        Ok(v) => serde_json::from_slice(&v).unwrap(),
        Err(e) => panic!("{method}: {}", String::from_utf8_lossy(&e)),
    }
}

fn record(bases: &str, circular: bool) -> Value { json!({"name": "t", "bases": bases, "circular": circular}) }

fn enzyme(name: &str) -> Value {
    let db = call("enzymes.db", json!([]));
    db["enzymes"].as_array().unwrap().iter().find(|e| e["name"] == name).unwrap_or_else(|| panic!("no enzyme {name}")).clone()
}

// MARK: 3.1 — the backbone of a ring when cut ranges overlap

/// Fragment lengths and the sum of "length minus right overhang" — which must equal the length of the molecule.
fn digest_lengths(bases: &str, enzymes: &[&str]) -> (Vec<i64>, i64) {
    let list: Vec<Value> = enzymes.iter().map(|e| enzyme(e)).collect();
    let parts = call("assembly.digest", json!([record(bases, true), list]));
    let parts = parts.as_array().unwrap();
    let lengths: Vec<i64> = parts.iter().map(|p| p["record"]["bases"].as_str().unwrap().len() as i64).collect();
    let overhangs: i64 = parts.iter().map(|p| p["right"]["overhang"].as_array().unwrap().len() as i64).sum();
    (lengths.clone(), lengths.iter().sum::<i64>() - overhangs)
}

#[test]
fn p0_3_1_digest_keeps_backbone_when_cut_ranges_overlap() {
    let flank = "ATGCATGCAT".repeat(9);
    // Example from the review: a 189 bp ring, XhoI (C^TCGAG) and SacI (GAGCT^C) at neighbouring sites.
    let ring = format!("{flank}CTCGAGCTC{flank}");
    // The cuts of the two enzymes overlap: there is no duplex between them. The material between the outermost cuts
    // of the group leaves as single-stranded scraps, so the ring yields one part and not two. The former expectation
    // (7 and 190, with the length preserved) came from the "neighbouring right boundaries" rule, which is wrong for
    // overlapping cuts: the core's answer was cross-checked against an independent physical model on 177,024 single
    // and 4,664 combined digests of the corpus; on such inputs pydna refuses to cut at all ("Molecule is internally
    // split").
    let (lengths, _) = digest_lengths(&ring, &["XhoI", "SacI"]);
    assert_eq!(lengths, vec![188]);
    // The other pairs from the review give the same answer in either list order; for BglII with XbaI the cuts are
    // further apart.
    for (joint, pair, expected) in [("CTCGAGCTC", ["XhoI", "SacI"], vec![188]), ("GTCGACGTC", ["SalI", "AatII"], vec![188]),
                                    ("ACCGGTACC", ["AgeI", "KpnI"], vec![188]), ("AGATCTAGA", ["BglII", "XbaI"], vec![190])] {
        let ring = format!("{flank}{joint}{flank}");
        for order in [[pair[0], pair[1]], [pair[1], pair[0]]] {
            let (lengths, _) = digest_lengths(&ring, &order);
            assert_eq!(lengths, expected, "{order:?}");
        }
    }
    // A single cut on a ring behaves as before: the whole molecule plus the overhang.
    assert_eq!(digest_lengths(&ring, &["XhoI"]).0, vec![193]);
}

// MARK: 3.2 — an a..b location with a > b on a ring

fn genbank_text(topology: &str, features: &str) -> String {
    let mut t = format!("LOCUS       T                        100 bp    DNA     {topology} SYN 01-JAN-2020\nDEFINITION  t.\nACCESSION   .\nVERSION     .\nFEATURES             Location/Qualifiers\n{features}ORIGIN\n");
    let row = "acgttgcaat ".repeat(6);
    t += &format!("        1 {}\n       61 {}\n//\n", row.trim_end(), "acgttgcaat ".repeat(4).trim_end());
    t
}

fn segments(record: &Value) -> Vec<Vec<(i64, i64, i64)>> {
    record["features"].as_array().unwrap().iter().map(|f| {
        f["segments"].as_array().unwrap().iter().map(|s| (s["start"].as_i64().unwrap(), s["end"].as_i64().unwrap(), s["strand"].as_i64().unwrap())).collect()
    }).collect()
}

const WRAPPED: &str = "     misc_feature    90..10\n     misc_feature    complement(90..10)\n     CDS             join(95..5,20..30)\n     misc_feature    11..10\n     misc_feature    10..90\n";

#[test]
fn p0_3_2_reversed_range_on_a_ring_goes_through_the_origin() {
    // Biopython 1.88 yields the same segments: join{[89:100](+), [0:10](+)}, join{[0:10](-), [89:100](-)} and so on.
    let ring = vec![
        vec![(89, 100, 1), (0, 10, 1)],
        vec![(0, 10, -1), (89, 100, -1)],
        vec![(94, 100, 1), (0, 5, 1), (19, 30, 1)],
        vec![(10, 100, 1), (0, 10, 1)],
        vec![(9, 90, 1)],
    ];
    let r = call("genbank.parse", json!([genbank_text("circular", WRAPPED)]));
    assert_eq!(segments(&r), ring);
    // Writing produces the canonical form, and it is read back the same way.
    let written = call("genbank.write", json!([r]));
    let written = written.as_str().unwrap();
    assert!(written.contains("misc_feature    join(90..100,1..10)\n"), "{written}");
    assert!(written.contains("misc_feature    complement(join(90..100,1..10))\n"), "{written}");
    assert_eq!(segments(&call("genbank.parse", json!([written]))), ring);
    // EMBL reads the feature table with the same code and must know the record's length and topology.
    let embl = call("embl.write", json!([r]));
    let embl = embl.as_str().unwrap().replace("join(90..100,1..10)", "90..10");
    assert!(embl.contains("misc_feature    90..10\n") && embl.contains("complement(90..10)\n"), "{embl}");
    assert_eq!(segments(&call("embl.parse", json!([embl]))), ring);
}

#[test]
fn p0_3_2_reversed_range_on_a_linear_record_is_unchanged() {
    let r = call("genbank.parse", json!([genbank_text("linear  ", WRAPPED)]));
    assert_eq!(segments(&r), vec![vec![(10, 89, 1)], vec![(10, 89, -1)], vec![(5, 94, 1), (19, 30, 1)], vec![(10, 10, 1)], vec![(9, 90, 1)]]);
    // Without a topology (the location input field) the old behaviour also holds.
    let f = call("genbank.parseLocation", json!(["90..10", 100]));
    assert_eq!(f["segments"], json!([{"start": 10, "end": 89, "strand": 1}]));
}

#[test]
fn p0_3_2_location_field_can_name_the_topology() {
    // The third argument of genbank.parseLocation says whether the molecule is circular; it may be omitted.
    let of = |args: Value| -> Vec<(i64, i64, i64)> {
        call("genbank.parseLocation", args)["segments"].as_array().unwrap().iter()
            .map(|s| (s["start"].as_i64().unwrap(), s["end"].as_i64().unwrap(), s["strand"].as_i64().unwrap())).collect()
    };
    assert_eq!(of(json!(["90..10", 100, true])), [(89, 100, 1), (0, 10, 1)]);
    assert_eq!(of(json!(["complement(90..10)", 100, true])), [(0, 10, -1), (89, 100, -1)]);
    // A linear molecule and the former two-argument call give one and the same previous answer.
    assert_eq!(of(json!(["90..10", 100, false])), [(10, 89, 1)]);
    assert_eq!(of(json!(["90..10", 100])), [(10, 89, 1)]);
    // An ordinary location does not depend on the topology.
    for raw in ["10..90", "complement(join(1..10,20..>30))", "5^6", "77", "<1..20"] {
        let (mut ring, mut plain) = (call("genbank.parseLocation", json!([raw, 100, true])), call("genbank.parseLocation", json!([raw, 100])));
        ring["id"] = Value::Null; plain["id"] = Value::Null;          // every parse has its own id
        assert_eq!(ring, plain, "{raw}");
    }
    // A surplus argument or a wrong type is an argument-parsing error, as for the other methods.
    for bad in [json!(["90..10", 100, true, 1]), json!(["90..10", 100, "yes"]), json!(["90..10"])] {
        assert!(gclab_core::api::call("genbank.parseLocation", &serde_json::to_vec(&bad).unwrap()).is_err(), "{bad}");
    }
}

// MARK: 3.6 — a single unrecognized location does not bring down the record

fn kinds(record: &Value) -> Vec<String> { record["features"].as_array().unwrap().iter().map(|f| f["type"].as_str().unwrap().to_string()).collect() }

#[test]
fn p0_3_6_one_odd_location_does_not_fail_the_record() {
    let table = "     gene            5..9\n     misc_feature    one-of(10,12)..50\n     variation       complement(-2..40)\n     misc_RNA        join(<90..<90,1..10)\n     CDS             20..30\n";
    let r = call("genbank.parse", json!([genbank_text("linear  ", table)]));
    // complement(-2..40) cannot be parsed: only it is lost. one-of takes the outermost position (as in Biopython);
    // a "<" at the end marks incompleteness.
    assert_eq!(kinds(&r), ["gene", "misc_feature", "misc_RNA", "CDS"]);
    assert_eq!(segments(&r), vec![vec![(4, 9, 1)], vec![(9, 50, 1)], vec![(89, 90, 1), (0, 10, 1)], vec![(19, 30, 1)]]);
    assert_eq!(r["features"][2]["partialStart"], json!(true));
    assert_eq!(r["features"][2]["partialEnd"], json!(false));
    // The same through EMBL: the form join(<90..<90,1..10) is what Biopython writes.
    let embl = call("embl.write", json!([r]));
    // A zero-length segment with a "<" is written by the core as a single number — `join(<90,1..10)`, as in the
    // original GenBank files (line 79 of NZ_CP138193.gb). In the same place Biopython writes `join(<90..<90,1..10)`,
    // and the two-number form is still read correctly.
    let embl = embl.as_str().unwrap().replace("join(<90,1..10)", "join(<90..<90,1..10)").replace("FT   CDS             20..30", "FT   CDS             complement(-2..40)");
    assert!(embl.contains("join(<90..<90,1..10)") && embl.contains("complement(-2..40)"), "{embl}");
    let back = call("embl.parse", json!([embl]));
    assert_eq!(kinds(&back), ["gene", "misc_feature", "misc_RNA"]);
    assert_eq!(segments(&back)[2], vec![(89, 90, 1), (0, 10, 1)]);
    // The location input field still reports an error.
    let bad = gclab_core::api::call("genbank.parseLocation", br#"["complement(-2..40)", 100]"#);
    assert!(bad.is_err());
}

// MARK: 3.5 — line wrapping of a qualifier value, and quoting

fn qualifiers(record: &Value) -> Vec<(String, Option<String>)> {
    record["features"][0]["qualifiers"].as_array().unwrap().iter()
        .map(|q| (q["key"].as_str().unwrap().to_string(), q["value"].as_str().map(|v| v.to_string()))).collect()
}

#[test]
fn p0_3_5_qualifier_value_survives_genbank_round_trip() {
    let anticodon = "(pos:complement(240252..240254),aa:Thr,seq:ggt)";
    let long_word = "x".repeat(70);
    let words = format!("see https://example.org/{} and {}end", "a/b".repeat(30), "word ".repeat(30));
    let quals = json!([
        {"key": "anticodon", "value": anticodon}, {"key": "product", "value": "tRNA-Thr"}, {"key": "note", "value": long_word},
        {"key": "note", "value": words}, {"key": "citation", "value": "[1]"}, {"key": "number", "value": "exon 2"},
        {"key": "transl_except", "value": "(pos:213..215,aa:Trp)"}, {"key": "codon_start", "value": "1"}, {"key": "replace", "value": ""},
    ]);
    let r = json!({"name": "T", "bases": "ACGTTGCAAT".repeat(30), "circular": true,
        "features": [{"type": "tRNA", "segments": [{"start": 10, "end": 80, "strand": -1}], "qualifiers": quals}]});
    let want = qualifiers(&r);
    for (write, parse, indent) in [("genbank.write", "genbank.parse", "                     "), ("embl.write", "embl.parse", "FT                   ")] {
        let text = call(write, json!([r]));
        let text = text.as_str().unwrap();
        // A value without spaces is not broken up, and qualifiers that INSDC leaves unquoted are written without
        // quotes.
        assert!(text.contains(&format!("{indent}/anticodon={anticodon}\n")), "{text}");
        assert!(text.contains(&format!("{indent}/citation=[1]\n")) && text.contains(&format!("{indent}/transl_except=(pos:213..215,aa:Trp)\n")), "{text}");
        assert!(text.contains(&format!("{indent}/codon_start=1\n")), "{text}");
        // One with a space inside is quoted, otherwise the value would be read differently after wrapping.
        assert!(text.contains(&format!("{indent}/number=\"exon 2\"\n")) && text.contains(&format!("{indent}/replace=\"\"\n")), "{text}");
        // Ordinary text is still wrapped on word boundaries at 79 columns (80 for EMBL, with the line code).
        assert!(text.contains(&format!("{indent}word word word word word word word word word word word\n")), "{text}");
        assert_eq!(qualifiers(&call(parse, json!([text]))), want, "{write}");
    }
}

// MARK: 3.7 — GFF3 attribute tags

#[test]
fn p0_3_7_gff3_attribute_tags_follow_the_specification() {
    let quals = json!([
        {"key": "EC_number", "value": "3.6.1.1"}, {"key": "EC_number", "value": "1.1.1.1"}, {"key": "GO_function", "value": "GO:0005524 - ATP binding"},
        {"key": "PCR_primers", "value": "fwd_seq: acgt, rev_seq: ttgc"}, {"key": "replace", "value": ""}, {"key": "label", "value": "x"},
        {"key": "note", "value": "n"}, {"key": "db_xref", "value": "GeneID:1"}, {"key": "ApEinfo_fwdcolor", "value": "#ff0000"},
        {"key": "Ontology_term", "value": "SO:0000316"}, {"key": "Parent", "value": "g1"}, {"key": "pseudo"},
    ]);
    let r = json!({"name": "p", "bases": "ACGT".repeat(30), "circular": true, "features": [
        {"type": "CDS", "segments": [{"start": 4, "end": 40, "strand": 1}], "qualifiers": quals},
        {"type": "variation", "segments": [{"start": 50, "end": 51, "strand": 1}], "qualifiers": [{"key": "replace", "value": ""}]},
    ]});
    let text = call("gff3.write", json!([r]));
    let text = text.as_str().unwrap();
    // A qualifier with an empty value (INSDC's `replace`) is written as an escaped null byte: `gt gff3validator`
    // rejects both `replace=` and the bare tag `replace`, but accepts `replace=%00`, and on reading the value is empty
    // again. Previously such a qualifier was lost. Checked on 200 records of the corpus: all files are valid.
    assert!(text.contains("\teC_number=3.6.1.1,1.1.1.1;gO_function=GO:0005524 - ATP binding;pCR_primers=fwd_seq: acgt%2C rev_seq: ttgc;replace=%00;Name=x;Note=n;Dbxref=GeneID:1;apEinfo_fwdcolor=#ff0000;Ontology_term=SO:0000316;Parent=g1;pseudo=true\n"), "{text}");
    assert!(text.contains("\tsequence_alteration\t51\t51\t.\t+\t.\treplace=%00\n"), "{text}");
    // The rule in full: only specification tags start with a capital letter; there are no empty values.
    let reserved = ["ID", "Name", "Alias", "Parent", "Target", "Gap", "Derives_from", "Note", "Dbxref", "Ontology_term", "Is_circular"];
    for line in text.lines().take_while(|l| !l.starts_with("##FASTA")).filter(|l| !l.starts_with('#')) {
        let column9 = line.split('\t').nth(8).unwrap();
        if column9 == "." { continue; }
        for pair in column9.split(';') {
            let (tag, value) = pair.split_once('=').unwrap_or_else(|| panic!("no “=”: {pair}"));
            assert!(!value.is_empty(), "{pair}");
            assert!(!tag.starts_with(|c: char| c.is_ascii_uppercase()) || reserved.contains(&tag), "{pair}");
        }
    }
    // Our own reader returns the original qualifier names, and the empty value survives the round trip.
    let back = call("gff3.parse", json!([text]));
    assert_eq!(qualifiers(&back), qualifiers(&r));
    assert_eq!(back["features"][1]["qualifiers"].as_array().unwrap().len(), 1);
    assert_eq!(back["features"][1]["qualifiers"][0]["key"], json!("replace"));
    assert_eq!(back["features"][1]["qualifiers"][0]["value"], json!(""));
    assert_eq!(call("gff3.write", json!([back])).as_str().unwrap(), text);
}

// MARK: 3.3 — guides near the coordinate origin of a ring

fn pseudo_random_dna(n: usize, mut state: u64) -> Vec<u8> {
    (0..n).map(|_| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        b"ACGT"[(state >> 33) as usize & 3]
    }).collect()
}

fn crispr_settings(limit: i64) -> Value {
    let spcas9 = json!({"id": "spcas9", "name": "SpCas9 (NGG)", "pam": [78, 71, 71], "pamOn3Prime": true, "spacer": 20, "cutGuideStrand": 17, "cutOtherStrand": 17});
    json!({"nuclease": spcas9, "gcRange": [30.0, 80.0], "maxRun": 4, "offTargetMismatches": 3, "seedLength": 12, "hairpinDG": -3.0,
        "limit": limit, "strict": false, "conditions": {}})
}

/// (spacer, strand, start) of every guide, in order.
fn guide_keys(guides: &Value) -> Vec<(String, i64, i64)> {
    let mut keys: Vec<(String, i64, i64)> = guides.as_array().unwrap().iter()
        .map(|g| (g["spacer"].as_array().unwrap().iter().map(|b| b.as_u64().unwrap() as u8 as char).collect(), g["strand"].as_i64().unwrap(), g["start"].as_i64().unwrap())).collect();
    keys.sort();
    keys
}

#[test]
fn p0_3_3_guides_near_the_origin_of_a_ring() {
    let n = 600usize;
    let mut bases = pseudo_random_dna(n, 20261116);
    // A guide on the direct strand starting at n − 18: the protospacer runs across the coordinate origin, and the
    // PAM (NGG) occupies positions 2…4.
    bases[3] = b'G'; bases[4] = b'G';
    let ring = record(std::str::from_utf8(&bases).unwrap(), true);
    let (position, window) = (5i64, 60i64);
    let near = call("crispr.guidesNear", json!([position, ring, window, crispr_settings(50)]));
    let keys = guide_keys(&near);
    assert!(keys.iter().any(|k| k.1 == 1 && k.2 == n as i64 - 18), "no guide across the origin: {keys:?}");
    // Agreement with crispr.guides: everything that cuts no further than the window around the ring must appear here
    // as well.
    let all = call("crispr.guides", json!([ring, crispr_settings(100000)]));
    let ring_distance = |cut: i64| { let d = (cut - position).rem_euclid(n as i64); d.min(n as i64 - d) };
    let expected: Vec<Value> = all.as_array().unwrap().iter()
        .filter(|g| ring_distance(g["cutTop"].as_i64().unwrap()).min(ring_distance(g["cutBottom"].as_i64().unwrap())) <= window).cloned().collect();
    assert!(expected.iter().any(|g| g["start"].as_i64().unwrap() > n as i64 / 2), "the example has no guides on the other side of the origin");
    assert_eq!(keys, guide_keys(&Value::Array(expected)));
    // The coordinate origin of a ring is an arbitrary point: the same molecule rotated by 300 yields the same guides.
    let mut turned = bases.clone();
    turned.rotate_right(300);
    let far = call("crispr.guidesNear", json!([position + 300, record(std::str::from_utf8(&turned).unwrap(), true), window, crispr_settings(50)]));
    let spacers = |v: &[(String, i64, i64)]| { let mut s: Vec<(String, i64)> = v.iter().map(|k| (k.0.clone(), k.1)).collect(); s.sort(); s };
    assert_eq!(spacers(&keys), spacers(&guide_keys(&far)));
    // A linear molecule: the window is still clipped by the ends.
    let linear = call("crispr.guidesNear", json!([position, record(std::str::from_utf8(&bases).unwrap(), false), window, crispr_settings(50)]));
    assert!(guide_keys(&linear).iter().all(|k| k.2 < 100), "{:?}", guide_keys(&linear));
}

// MARK: 3.4 — a doubtful difference in the read summary

fn trace(bases: &[u8], quality: u8) -> Value {
    json!({"name": "r", "bases": std::str::from_utf8(bases).unwrap(), "qualities": String::from_utf8(vec![quality; bases.len()]).unwrap(), "peaks": [], "channels": []})
}

/// A single read against the molecule: (differences of the read, findings of the summary, conclusion of the report).
fn consensus_of(read: &[u8], quality: u8, molecule: &Value) -> (Value, Value, String) {
    let alignment = call("sanger.alignOnce", json!([trace(read, quality), molecule, null]));
    let reads = json!([{"name": "r", "trace": trace(read, quality), "alignment": alignment}]);
    let report = call("consensus.report", json!([reads, molecule]));
    let text = call("consensus.markdown", json!([report, molecule, reads, [2026, 11, 16]]));
    let text = text.as_str().unwrap();
    (alignment["differences"].clone(), report["findings"].clone(), text[text.find("## Conclusion").unwrap()..].to_string())
}

#[test]
fn p0_3_4_uncalled_base_is_not_a_confirmed_finding() {
    // Example from the review: a 300 nt reference, the read equal to the reference, an N at position 150, all Q = 30.
    let reference = pseudo_random_dna(300, 7);
    let molecule = record(std::str::from_utf8(&reference).unwrap(), false);
    let mut read = reference.clone();
    read[150] = b'N';
    let (differences, findings, verdict) = consensus_of(&read, 30, &molecule);
    assert_eq!(differences.as_array().unwrap().len(), 1);
    assert_eq!((&differences[0]["position"], &differences[0]["quality"], &differences[0]["doubtful"]), (&json!(150), &json!(30), &json!(true)));
    // The finding stays in the list with its real quality and the doubtful flag, but is not counted as reliable: clean,
    // the reliability estimate and the report's conclusion all take the flag into account.
    assert_eq!(findings.as_array().unwrap().len(), 1);
    assert_eq!((&findings[0]["position"], &findings[0]["quality"], &findings[0]["doubtful"]), (&json!(150), &json!(30), &json!(true)), "{findings}");
    assert!(verdict.contains("The construct is read in full and matches"), "{verdict}");
    // The reliability estimate and the verdict are computed by the core; the application only displays them.
    assert_eq!((&findings[0]["reliable"], &findings[0]["confidence"]), (&json!(false), &json!("doubtful (base not called)")));
    let alignment = call("sanger.alignOnce", json!([trace(&read, 30), molecule, null]));
    let report = call("consensus.report", json!([[{"name": "r", "trace": trace(&read, 30), "alignment": alignment}], molecule]));
    assert_eq!(report["clean"], json!(true), "{report}");
    // A report passed back without the new fields (as from an older version of the application) is judged the same
    // way.
    let mut old = report.clone();
    for f in old["findings"].as_array_mut().unwrap() { let o = f.as_object_mut().unwrap(); o.remove("reliable"); o.remove("confidence"); }
    old.as_object_mut().unwrap().remove("clean");
    let text = call("consensus.markdown", json!([old, molecule, [], [2026, 11, 17]]));
    let text = text.as_str().unwrap();
    assert!(text.contains("doubtful (base not called)") && text.contains("The construct is read in full and matches"), "{text}");
    // A genuine substitution at Q30 is not doubtful and keeps the same quality. It is seen by one read: under the
    // default rule (a majority and two reads, review, §4.5) it awaits confirmation and "matches" cannot be stated;
    // under the "majority only" rule it can be trusted. At Q10 it is doubtful, with Q10.
    read[150] = if reference[150] == b'A' { b'C' } else { b'A' };
    let (_, findings, verdict) = consensus_of(&read, 30, &molecule);
    assert_eq!((&findings[0]["quality"], &findings[0]["doubtful"], &findings[0]["reliable"], &findings[0]["unconfirmed"]), (&json!(30), &json!(false), &json!(false), &json!(true)));
    assert!(verdict.contains("Not confirmed because too few reads see them: 1") && !verdict.contains("matches"), "{verdict}");
    let alignment = call("sanger.alignOnce", json!([trace(&read, 30), molecule, null]));
    let reads = json!([{"name": "r", "trace": trace(&read, 30), "alignment": alignment}]);
    let report = call("consensus.report", json!([reads, molecule, {"minReads": 1}]));
    assert_eq!((&report["findings"][0]["reliable"], &report["minReads"]), (&json!(true), &json!(1)), "{report}");
    let text = call("consensus.markdown", json!([report, molecule, reads, [2026, 11, 17]]));
    assert!(text.as_str().unwrap().contains("Discrepancies found that can be trusted: 1"), "{text}");
    let (_, findings, _) = consensus_of(&read, 10, &molecule);
    assert_eq!((&findings[0]["quality"], &findings[0]["doubtful"]), (&json!(10), &json!(true)));
}

// MARK: 4.5 — the vote of the reads in the summary

/// Several reads against the molecule: (findings of the summary, the summary, the report).
fn consensus_many(reads: &[Vec<u8>], quality: u8, molecule: &Value) -> (Value, Value, String) {
    let reads: Vec<Value> = reads.iter().enumerate().map(|(i, r)| {
        let alignment = call("sanger.alignOnce", json!([trace(r, quality), molecule, null]));
        json!({"name": format!("r{i}"), "trace": trace(r, quality), "alignment": alignment})
    }).collect();
    let report = call("consensus.report", json!([reads, molecule]));
    let text = call("consensus.markdown", json!([report, molecule, reads, [2026, 11, 17]]));
    (report["findings"].clone(), report.clone(), text.as_str().unwrap().to_string())
}

#[test]
fn p1_4_5_finding_needs_the_majority_of_covering_reads() {
    // Position 150 is covered by six reads, all at Q30. A substitution in one read out of six is a reading error: it
    // is not counted as reliable and does not "spoil" the construct. If four reads out of six see the substitution, it
    // is a difference of the clone.
    let reference = pseudo_random_dna(300, 7);
    let molecule = record(std::str::from_utf8(&reference).unwrap(), false);
    let mut changed = reference.clone();
    changed[150] = if reference[150] == b'A' { b'C' } else { b'A' };
    let reads = |k: usize| -> Vec<Vec<u8>> { (0..6).map(|i| if i < k { changed.clone() } else { reference.clone() }).collect() };

    let (findings, report, text) = consensus_many(&reads(1), 30, &molecule);
    assert_eq!(findings.as_array().unwrap().len(), 1, "{findings}");
    let f = &findings[0];
    assert_eq!((&f["position"], &f["quality"], &f["doubtful"], &f["reads"], &f["depth"]), (&json!(150), &json!(30), &json!(false), &json!(1), &json!(6)), "{f}");
    assert_eq!((&f["reliable"], &f["confidence"]), (&json!(false), &json!("doubtful (seen in 1 of 6 reads)")));
    assert_eq!(report["clean"], json!(true), "{report}");
    assert!(text.contains("| 1 of 6 | doubtful (seen in 1 of 6 reads) |") && text.contains("The construct is read in full and matches"), "{text}");

    // Exactly half (3 of 6) is not a majority either.
    let (findings, report, _) = consensus_many(&reads(3), 30, &molecule);
    assert_eq!((&findings[0]["reliable"], &findings[0]["depth"]), (&json!(false), &json!(6)));
    assert_eq!(report["clean"], json!(true));

    // Four out of six is a reliable difference, and the report's conclusion names it.
    let (findings, report, text) = consensus_many(&reads(4), 30, &molecule);
    assert_eq!((&findings[0]["reliable"], &findings[0]["reads"], &findings[0]["depth"]), (&json!(true), &json!(4), &json!(6)));
    assert_eq!(findings[0]["confidence"], json!("confirmed by 4 reads of one strand"));
    assert_eq!(report["clean"], json!(false));
    assert!(text.contains("Discrepancies found that can be trusted: 1"), "{text}");

    // A position covered by a single read. By default two reads are required as well: the finding is unconfirmed, but
    // the report does not say "matches" either. Under the "majority only" rule (minReads 1) it can be trusted, as
    // before.
    let (findings, report, text) = consensus_many(&[changed.clone()], 30, &molecule);
    assert_eq!((&findings[0]["reliable"], &findings[0]["unconfirmed"], &findings[0]["depth"], &findings[0]["confidence"]),
               (&json!(false), &json!(true), &json!(1), &json!("not confirmed (seen in only one read)")));
    assert_eq!((&report["clean"], &report["minReads"]), (&json!(false), &json!(2)));
    assert!(text.contains("Not confirmed because too few reads see them: 1"), "{text}");
    let alignment = call("sanger.alignOnce", json!([trace(&changed, 30), molecule, null]));
    let one = json!([{"name": "r", "trace": trace(&changed, 30), "alignment": alignment}]);
    let report = call("consensus.report", json!([one, molecule, {"minReads": 1}]));
    assert_eq!((&report["findings"][0]["reliable"], &report["findings"][0]["confidence"]), (&json!(true), &json!("seen in one read")));
    // Two reads out of two: confirmed under both rules.
    let (findings, report, _) = consensus_many(&[changed.clone(), changed.clone()], 30, &molecule);
    assert_eq!((&findings[0]["reliable"], &findings[0]["unconfirmed"], &report["clean"]), (&json!(true), &json!(false), &json!(false)));

    // A summary without the new fields (as from an older version of the application) is judged the old way: the depth
    // and the rule are unknown.
    let (_, report, _) = consensus_many(&reads(1), 30, &molecule);
    let mut old = report.clone();
    for f in old["findings"].as_array_mut().unwrap() {
        let o = f.as_object_mut().unwrap();
        for k in ["depth", "unconfirmed", "reliable", "confidence"] { o.remove(k); }
    }
    old.as_object_mut().unwrap().remove("minReads");
    let text = call("consensus.markdown", json!([old, molecule, [], [2026, 11, 17]]));
    assert!(text.as_str().unwrap().contains("Discrepancies found that can be trusted: 1"), "{text}");
}

// MARK: 3.8 — SgeI in the enzyme database

#[test]
fn p0_3_8_sgei_cuts_like_its_rebase_notation() {
    // REBASE: SgeI is CNNG(9/13), MspJI is CNNR(9/13). Both cuts lie beyond the site: the top strand after 9, the
    // bottom strand after 13.
    let (sgei, mspji) = (enzyme("SgeI"), enzyme("MspJI"));
    assert_eq!((&sgei["cutDirect"], &sgei["cutComplement"]), (&json!(13), &json!(-13)));
    assert_eq!((&sgei["cutDirect"], &sgei["cutComplement"]), (&mspji["cutDirect"], &mspji["cutComplement"]));
    // A CAAG site at position 30: Bio.Restriction (Biopython 1.88) puts the SgeI top-strand cut after base 43.
    let r = record(&format!("{}CAAG{}", "A".repeat(30), "A".repeat(50)), false);
    let sites = call("restriction.sites", json!([sgei, r]));
    assert_eq!(sites, json!([{"enzyme": "SgeI", "position": 30, "strand": 1, "length": 4, "cuts": [{"top": 43, "bottom": 47}]}]));
    // For MspJI the same site in the forward orientation is cut in the same place.
    let forward: Vec<Value> = call("restriction.sites", json!([mspji, r])).as_array().unwrap().iter().filter(|s| s["strand"] == 1).map(|s| s["cuts"].clone()).collect();
    assert_eq!(forward, vec![json!([{"top": 43, "bottom": 47}])]);
}

// MARK: 3.9 — Tm of a degenerate oligonucleotide

/// The core's answer as text — so that numbers can be compared down to the last digit.
fn text(method: &str, args: Value) -> String {
    String::from_utf8(gclab_core::api::call(method, &serde_json::to_vec(&args).unwrap()).unwrap()).unwrap()
}

fn number(method: &str, args: Value) -> f64 { call(method, args).as_f64().unwrap_or_else(|| panic!("{method}: no number")) }

/// All variants of an oligonucleotide according to the IUPAC sets — computed independently of the core.
fn expand(oligo: &str) -> Vec<String> {
    let set = |c: char| match c {
        'R' => "AG", 'Y' => "CT", 'S' => "CG", 'W' => "AT", 'K' => "GT", 'M' => "AC", 'B' => "CGT", 'D' => "AGT", 'H' => "ACT", 'V' => "ACG", 'N' => "ACGT",
        'A' => "A", 'C' => "C", 'G' => "G", _ => "T",
    };
    oligo.chars().fold(vec![String::new()], |all, c| all.iter().flat_map(|s| set(c).chars().map(move |b| format!("{s}{b}"))).collect())
}

#[test]
fn p0_3_9_tm_of_a_degenerate_oligo_covers_all_iupac_codes() {
    // The values of the previous build were computed in the "like Primer3" mode: the SantaLucia 1998 nearest-neighbour
    // table and its salt correction. Since the 2004 table became the default, the mode has to be named in full.
    let c = json!({"method": "SantaLucia 1998", "salt": "SantaLucia 1998"});
    // N alone: as before, bit for bit (the values of the previous build).
    assert_eq!(text("thermo.tm", json!(["ATGNCATGCA", c])), "28.895492305142724");
    assert_eq!(text("thermo.tmRange", json!(["ATGNCATGCA", c])), "[26.142513767533387,31.648470842752033]");
    assert_eq!(text("thermo.tm", json!(["ACGTNNACGT", c])), "31.71466299550395");
    assert_eq!(text("thermo.tmRange", json!(["ACGTNNACGT", c])), "[26.51824428786682,39.3521640836413]");
    assert_eq!(text("thermo.dG", json!(["ACGTNNACGT"])), "11.503125");
    // Seven Ns: more variants than the limit, so N is treated as an averaged step and there is no range — also as
    // before.
    assert_eq!(text("thermo.tm", json!(["ACGTNNNNNNNACGT", c])), "49.93132076643951");
    assert_eq!(text("thermo.tmRange", json!(["ACGTNNNNNNNACGT", c])), "null");
    // The remaining IUPAC codes: the point value is the mean over the variants, the range is the lowest and the
    // highest Tm among them.
    for oligo in ["ACGTRYACGT", "ACGTSWACGT", "ACGTKMACGT", "ACGTBDHVACGT", "ACGTRRRRRRRRRRRRACGT"] {
        let all: Vec<f64> = expand(oligo).iter().map(|s| number("thermo.tm", json!([s, c]))).collect();
        let mean = all.iter().sum::<f64>() / all.len() as f64;
        let tm = number("thermo.tm", json!([oligo, c]));
        assert!((tm - mean).abs() < 1e-9, "{oligo}: {tm} and {mean}");
        let range = call("thermo.tmRange", json!([oligo, c]));
        assert_eq!(range[0].as_f64().unwrap(), all.iter().cloned().fold(f64::INFINITY, f64::min), "{oligo}");
        assert_eq!(range[1].as_f64().unwrap(), all.iter().cloned().fold(f64::NEG_INFINITY, f64::max), "{oligo}");
        // Lower-case letters give the same.
        assert_eq!(text("thermo.tm", json!([oligo.to_lowercase(), c])), text("thermo.tm", json!([oligo, c])));
    }
    assert_eq!(expand("ACGTBDHVACGT").len(), 81);
    // The limit is on the number of variants: 12 R positions give 4096 (which is computed), 13 no longer is.
    assert_eq!(expand("ACGTRRRRRRRRRRRRACGT").len(), 4096);
    assert_eq!(text("thermo.tm", json!(["ACGTRRRRRRRRRRRRRACGT", c])), "null");
    // A non-base gives no answer, as before.
    assert_eq!(text("thermo.tm", json!(["ACGTXACGT", c])), "null");
}

// MARK: 3.10 — Dpal and IUPAC codes

#[test]
fn p0_3_10_dpal_scores_iupac_codes_as_n() {
    // A, C, G, T: the previous values (they agree with Primer3).
    assert_eq!(text("dpal.align", json!(["ACGTACGT", "ACGTTCGT", true])), "6");
    // A degenerate code is compared by masks: a pair counts as paired if the bases are complementary in at least one
    // expansion variant. This is an upper bound over the mixture, and it coincided with the maximum over the expansion
    // on 120 inputs out of 120.
    assert_eq!(text("dpal.align", json!(["ACGNACGT", "ACGTTCGT", true])), "6");
    assert_eq!(text("dpal.selfComplementarity", json!(["ACGNACGT"])), "[8,8]");
    assert_eq!(text("dpal.pairComplementarity", json!(["ACGNACGT", "ACGTNCGT"])), "[8,8]");
    // Different codes give different answers: R and Y in the same position used to be scored identically.
    assert_ne!(text("dpal.selfComplementarity", json!(["ACGRACGT"])), text("dpal.selfComplementarity", json!(["ACGYACGT"])));
    // The libprimer3 convention (any degenerate code is an N scoring −0.25) remains in the core as a selectable
    // protocol: with it the answers agree with `ntdpal` on all 300 degenerate oligonucleotides of the test bench.
    let mut p = gclab_core::policy::get();
    p.dpal_degenerate = gclab_core::policy::DpalDegenerate::PenalizeN;
    gclab_core::policy::set(p);
    assert_eq!(text("dpal.align", json!(["ACGNACGT", "ACGTTCGT", true])), "4.75");
    assert_eq!(text("dpal.selfComplementarity", json!(["ACGNACGT"])), "[5.5,5.5]");
    assert_eq!(text("dpal.pairComplementarity", json!(["ACGNACGT", "ACGTNCGT"])), "[6.75,6.75]");
    for code in "RYSWKMBDHVryswkmbdhv".chars() {
        let x = format!("ACG{code}ACGT");
        for local in [true, false] {
            assert_eq!(text("dpal.align", json!([x, "ACGTTCGT", local])), text("dpal.align", json!(["ACGNACGT", "ACGTTCGT", local])), "{x}");
        }
        assert_eq!(text("dpal.selfComplementarity", json!([x])), "[5.5,5.5]", "{x}");
        assert_eq!(text("dpal.pairComplementarity", json!([x, format!("ACGT{code}CGT")])), "[6.75,6.75]", "{x}");
    }
    gclab_core::policy::reset();
    // A character outside the alphabet still gives 0.
    assert_eq!(text("dpal.align", json!(["ACGXACGT", "ACGTTCGT", true])), "0");
}
