//! A site between two bases (`a^b`) on a circular record: a new origin keeps it a site, and the site between the
//! last and the first base is written back as `n^1`. Found by the Lean model of `set_origin` (empty segment).
use gclab_core::seqio::genbank::{location_string_on, parse_location_on};
use gclab_core::{SeqRecord, SeqSegment};

fn ring(n: usize) -> SeqRecord {
    let mut r = SeqRecord::default();
    r.bases = b"ACGT".iter().cycle().take(n).copied().collect();
    r.circular = true;
    r
}

#[test]
fn new_origin_keeps_a_site_a_site() {
    let mut r = ring(10);
    let mut f = parse_location_on("5^6", 10, true).unwrap();
    f.kind = "misc_feature".into();
    r.features.push(f);
    r.set_origin(3);
    assert_eq!(r.features[0].segments, vec![SeqSegment::new(2, 2, 1)]);
    assert_eq!(r.features[0].length(), 0);
}

#[test]
fn site_at_the_new_origin_is_the_last_first_junction() {
    let mut r = ring(10);
    let mut f = parse_location_on("5^6", 10, true).unwrap();
    f.kind = "misc_feature".into();
    r.features.push(f);
    r.set_origin(5);
    assert_eq!(r.features[0].segments, vec![SeqSegment::new(10, 10, 1)]);
    assert_eq!(location_string_on(&r.features[0], 10), "10^1");
}

#[test]
fn junction_site_round_trip() {
    let f = parse_location_on("10^1", 10, true).unwrap();
    assert_eq!(location_string_on(&f, 10), "10^1");
    // Linear or unknown length: unchanged.
    let g = parse_location_on("5^6", 10, false).unwrap();
    assert_eq!(location_string_on(&g, 0), "5^6");
}

#[test]
fn junction_site_survives_genbank_write_and_read() {
    let mut r = ring(10);
    let mut f = parse_location_on("10^1", 10, true).unwrap();
    f.kind = "misc_feature".into();
    r.features.push(f);
    let text = gclab_core::seqio::genbank::write(&r);
    assert!(text.contains("misc_feature    10^1"), "{text}");
    let back = gclab_core::seqio::genbank::parse_all(text.as_bytes()).unwrap();
    assert_eq!(back[0].features[0].segments, vec![SeqSegment::new(10, 10, 1)]);
}

#[test]
fn ordinary_segments_unchanged_by_new_origin() {
    let mut r = ring(10);
    for loc in ["2..4", "8..3", "complement(8..3)", "1..10"] {
        let mut f = parse_location_on(loc, 10, true).unwrap();
        f.kind = "misc_feature".into();
        r.features.push(f);
    }
    let before: Vec<Vec<u8>> = r.features.iter().map(|f| r.sequence_of(f)).collect();
    r.set_origin(3);
    let after: Vec<Vec<u8>> = r.features.iter().map(|f| r.sequence_of(f)).collect();
    assert_eq!(before, after);
}
