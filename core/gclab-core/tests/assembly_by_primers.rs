//! Assembly straight from the user's own primers: each source is amplified with its own pair, and the amplicons
//! (tails included) go into the joining method. Also the parser for a pasted primer list.

use gclab_core::assembly::{self, PcrPart};
use gclab_core::model::{dna, SeqRecord};
use gclab_core::primers;
use gclab_core::thermo::TmConditions;

fn rec(name: &str, s: &str) -> SeqRecord {
    let mut r = SeqRecord::default();
    r.name = name.into();
    r.bases = s.as_bytes().to_vec();
    r
}

const BODY1: &str = "ATGGCATTACGCGATCATGCAATTCGGATCCTTAGCAGGCTAATTCGGCAACGTTGCATTACGGCATTACGGCATTAGCATT";
const BODY2: &str = "CCTTGGAACCAATTGGCCTAGGATCGATCGTACGTAGCTAGCTAGGCATTGGTTACCAATTCCGGAATTCGCAATTGGCCAA";
const OV: &str = "TTGCATCGATCGTTACGGCA";

/// A template with the wanted region in the middle; the primers carry the user's own overlap tails.
fn template(name: &str, body: &str) -> SeqRecord {
    rec(name, &format!("GGGGTTTTAAAACCCCGGGGTTTTAAAACCCC{body}AAAACCCCGGGGTTTTAAAACCCCGGGGTTTT"))
}

#[test]
fn amplicons_carry_their_tails_and_assemble_once() {
    let c = TmConditions::default();
    let t1 = template("T1", BODY1);
    let t2 = template("T2", BODY2);
    // F1: plain forward on body1, reverse carries the overlap; F2: forward carries the same overlap.
    let f1 = &BODY1[..22];
    let r1 = dna::reverse_complement(&[&BODY1[BODY1.len() - 22..], OV].concat().into_bytes());
    let f2 = [OV.as_bytes(), &BODY2.as_bytes()[..22]].concat();
    let r2 = dna::reverse_complement(BODY2[BODY2.len() - 22..].as_bytes());
    let rows = vec![
        PcrPart { name: "Fragment 1".into(), record: t1, forward: f1.as_bytes().to_vec(), reverse: r1 },
        PcrPart { name: "Fragment 2".into(), record: t2, forward: f2, reverse: r2 },
    ];
    let (parts, reports) = assembly::parts_by_pcr(&rows, 15, 2, 20_000);
    assert_eq!(parts.len(), 2, "{reports:?}");
    assert_eq!(parts[0].record.string(), format!("{BODY1}{OV}"));
    assert_eq!(parts[1].record.string(), format!("{OV}{BODY2}"));
    assert_eq!(reports[0].reverse_tail, OV.len() as i64);
    assert_eq!(reports[1].forward_tail, OV.len() as i64);
    assert!(reports.iter().all(|r| r.warnings.is_empty()), "{reports:?}");

    let products = assembly::clone_by_overlap(&parts, 15, 80, &c);
    let built = products.iter().find(|p| !p.record.circular).expect("no product");
    assert_eq!(built.record.string(), format!("{BODY1}{OV}{BODY2}"), "the overlap is not counted once");
}

#[test]
fn a_pair_that_does_not_sit_is_reported() {
    let rows = vec![PcrPart { name: "Fragment".into(), record: template("T", BODY1),
        forward: b"ACGTACGTACGTACGTACGTAC".to_vec(), reverse: b"TTTTTTTTTTTTTTTTTTTTTT".to_vec() }];
    let (parts, reports) = assembly::parts_by_pcr(&rows, 15, 2, 20_000);
    assert!(parts.is_empty());
    assert_eq!(reports.len(), 1);
    assert_eq!(reports[0].products, 0);
    assert!(reports[0].warnings[0].contains("give no product"));
}

#[test]
fn features_of_the_template_follow_the_amplicon() {
    let mut t = template("T", BODY1);
    let mut f = gclab_core::model::SeqFeature::new("CDS", vec![gclab_core::model::SeqSegment::new(32, 50, 1)]);
    f.set_qualifier("label", Some("probe"));
    t.features.push(f);
    let rows = vec![PcrPart { name: "Fragment".into(), record: t, forward: BODY1[..22].as_bytes().to_vec(),
        reverse: dna::reverse_complement(BODY1[BODY1.len() - 22..].as_bytes()) }];
    let (parts, _) = assembly::parts_by_pcr(&rows, 15, 2, 20_000);
    assert_eq!(parts[0].record.string(), BODY1);
    let g = parts[0].record.features.iter().find(|g| g.kind == "CDS").expect("feature lost");
    assert_eq!((g.segments[0].start, g.segments[0].end), (0, 18));
}

// MARK: pasted primer list

fn seqs(list: &[primers::ParsedPrimer]) -> Vec<String> { list.iter().map(|p| String::from_utf8(p.sequence.clone()).unwrap()).collect() }

#[test]
fn parses_a_table_paste() {
    // The way a pair comes out of a spreadsheet: name, tab, sequence.
    let text = "prom_F\tATGGCATTACGCGATCATG\nprom_R\tCATGATCGCGTAATGCCAT\ngene_F\tCCTTGGAACCAATTGGCCT\ngene_R\tAGGCCAATTGGTTCCAAGG\n";
    let out = primers::parse_pairs(text);
    assert_eq!(out.pairs.len(), 2);
    assert_eq!(out.extra.len(), 0);
    assert_eq!(out.pairs[0].0.name, "prom_F");
    assert_eq!(out.pairs[0].1.name, "prom_R");
    assert_eq!(out.pairs[1].0.name, "gene_F");
    assert!(out.notes.is_empty(), "{:?}", out.notes);
}

#[test]
fn parses_fasta_and_wrapped_lines() {
    let text = ">promoter forward\nATGGCATTACGC\nGATCATG\n>promoter reverse\nCATGATCGCGTAATGCCAT\n";
    let out = primers::parse_pairs(text);
    assert_eq!(out.pairs.len(), 1);
    assert_eq!(seqs(&[out.pairs[0].0.clone()])[0], "ATGGCATTACGCGATCATG");
    assert_eq!(out.pairs[0].1.name, "promoter reverse");
}

#[test]
fn parses_bare_sequences_in_order() {
    let text = "ATGGCATTACGCGATCATG\nCATGATCGCGTAATGCCAT\n\nCCTTGGAACCAATTGGCCT\nAGGCCAATTGGTTCCAAGG";
    let out = primers::parse_pairs(text);
    assert_eq!(out.pairs.len(), 2);
    assert_eq!(seqs(&[out.pairs[1].0.clone()])[0], "CCTTGGAACCAATTGGCCT");
}

#[test]
fn cleans_case_spaces_numbers_and_u() {
    let out = primers::parse_list("1  atg gca uta cgc gat catg\n2  catgatcgcgtaatgccat");
    assert_eq!(seqs(&out), vec!["ATGGCATTACGCGATCATG".to_string(), "CATGATCGCGTAATGCCAT".to_string()]);
}

#[test]
fn side_is_read_from_the_name_in_either_order() {
    let text = "insert reverse, CATGATCGCGTAATGCCAT\ninsert forward, ATGGCATTACGCGATCATG";
    let out = primers::parse_pairs(text);
    assert_eq!(out.pairs.len(), 1);
    assert_eq!(out.pairs[0].0.name, "insert forward", "forward and reverse were not sorted out");
    assert_eq!(out.pairs[0].1.name, "insert reverse");
}

#[test]
fn a_lone_primer_is_left_over_with_a_note() {
    let out = primers::parse_pairs("only_F\tATGGCATTACGCGATCATG");
    assert_eq!(out.pairs.len(), 0);
    assert_eq!(out.extra.len(), 1);
    assert!(out.notes.iter().any(|n| n.contains("without a pair")));
}

#[test]
fn a_name_on_its_own_line_belongs_to_the_next_sequence() {
    let out = primers::parse_list("Fragment 1 F\nATGGCATTACGCGATCATG\nFragment 1 R\nCATGATCGCGTAATGCCAT");
    assert_eq!(out.len(), 2);
    assert_eq!(out[0].name, "Fragment 1 F");
    assert_eq!(out[0].role, "forward");
    assert_eq!(out[1].role, "reverse");
}

/// A negative start must wrap instead of panicking (a window that runs through the origin).
#[test]
fn piece_takes_a_negative_start() {
    let r = rec("T", "AAAACCCCGGGGTTTT");
    assert_eq!(assembly::piece(&r, -4, 8).string(), "TTTTAAAA");
    assert_eq!(assembly::piece(&r, -20, 4).string(), "TTTT");   // -20 mod 16 = 12
}
