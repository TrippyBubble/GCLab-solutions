//! Protein properties from a sequence and from a CDS: mass, pI, ε280, GRAVY, aliphatic index, composition
//! (Expasy ProtParam — Gasteiger 2005; pK — Bjellqvist 1993/1994; ε — Pace 1995; hydropathy — Kyte & Doolittle 1982;
//! aliphatic index — Ikai 1980).

use crate::genetic_code::GeneticCode;
use crate::model::{SeqFeature, SeqRecord};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub struct ElementalFormula { pub c: i64, pub h: i64, pub n: i64, pub o: i64, pub s: i64, #[serde(default)] pub se: i64 }
impl ElementalFormula {
    fn add(&mut self, x: &ElementalFormula, times: i64) {
        self.c += x.c * times; self.h += x.h * times; self.n += x.n * times; self.o += x.o * times;
        self.s += x.s * times; self.se += x.se * times;
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AminoAcid { pub letter: u8, pub code: String, pub average_mass: f64, pub monoisotopic_mass: f64, pub formula: ElementalFormula,
    /// Kyte–Doolittle hydropathy; for U and O it follows the chosen `rareHydropathy` protocol, None — they are left out of the calculation.
    pub hydropathy: Option<f64> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AminoAcidCount { pub letter: u8, pub code: String, pub count: i64, pub fraction: f64 }

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct HydropathyPoint { pub position: i64, pub value: f64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ProteinProperties {
    pub sequence: String, pub length: i64, pub unknown: i64, pub composition: Vec<AminoAcidCount>, pub average_mass: f64, pub monoisotopic_mass: f64,
    pub isoelectric_point: f64, pub charge_at_neutral: f64, pub negative: i64, pub positive: i64, pub extinction_reduced: i64,
    pub extinction_oxidized: i64, pub absorbance_reduced: f64, pub absorbance_oxidized: f64, pub gravy: f64, pub aliphatic_index: f64,
    pub formula: ElementalFormula,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CdsProtein { pub protein: String, pub genetic_code: i64, pub codon_start: i64, pub terminated: bool, pub internal_stops: i64, pub matches_annotation: Option<bool>, pub properties: Option<ProteinProperties> }

const fn ef(c: i64, h: i64, n: i64, o: i64, s: i64) -> ElementalFormula { ElementalFormula { c, h, n, o, s, se: 0 } }
const fn ef_se(c: i64, h: i64, n: i64, o: i64, se: i64) -> ElementalFormula { ElementalFormula { c, h, n, o, s: 0, se } }
/// The twenty ordinary residues plus selenocysteine (U) and pyrrolysine (O) — the 21st and 22nd proteinogenic amino
/// acids (IUPAC-IUBMB, with fixed one-letter codes). Without them a residue counted as unknown and contributed zero to
/// the mass: for P07658 (715 aa, one U) the mass came out 150.0 Da below the values from EMBOSS pepstats and Biopython.
const TABLE: [(u8, &str, f64, f64, ElementalFormula, f64); 22] = [
    (b'A', "Ala", 71.0788, 71.03711, ef(3, 5, 1, 1, 0), 1.8), (b'R', "Arg", 156.1875, 156.10111, ef(6, 12, 4, 1, 0), -4.5),
    (b'N', "Asn", 114.1038, 114.04293, ef(4, 6, 2, 2, 0), -3.5), (b'D', "Asp", 115.0886, 115.02694, ef(4, 5, 1, 3, 0), -3.5),
    (b'C', "Cys", 103.1388, 103.00919, ef(3, 5, 1, 1, 1), 2.5), (b'Q', "Gln", 128.1307, 128.05858, ef(5, 8, 2, 2, 0), -3.5),
    (b'E', "Glu", 129.1155, 129.04259, ef(5, 7, 1, 3, 0), -3.5), (b'G', "Gly", 57.0519, 57.02146, ef(2, 3, 1, 1, 0), -0.4),
    (b'H', "His", 137.1411, 137.05891, ef(6, 7, 3, 1, 0), -3.2), (b'I', "Ile", 113.1594, 113.08406, ef(6, 11, 1, 1, 0), 4.5),
    (b'L', "Leu", 113.1594, 113.08406, ef(6, 11, 1, 1, 0), 3.8), (b'K', "Lys", 128.1741, 128.09496, ef(6, 12, 2, 1, 0), -3.9),
    (b'M', "Met", 131.1926, 131.04049, ef(5, 9, 1, 1, 1), 1.9), (b'F', "Phe", 147.1766, 147.06841, ef(9, 9, 1, 1, 0), 2.8),
    (b'P', "Pro", 97.1167, 97.05276, ef(5, 7, 1, 1, 0), -1.6), (b'S', "Ser", 87.0782, 87.03203, ef(3, 5, 1, 2, 0), -0.8),
    (b'T', "Thr", 101.1051, 101.04768, ef(4, 7, 1, 2, 0), -0.7), (b'W', "Trp", 186.2132, 186.07931, ef(11, 10, 2, 1, 0), -0.9),
    (b'Y', "Tyr", 163.1760, 163.06333, ef(9, 9, 1, 2, 0), -1.3), (b'V', "Val", 99.1326, 99.06841, ef(5, 9, 1, 1, 0), 4.2),
    (b'U', "Sec", 150.0379, 150.95364, ef_se(3, 5, 1, 1, 1), 2.5), (b'O', "Pyl", 237.3018, 237.14773, ef(12, 19, 3, 2, 0), -3.9),
];

pub const WATER_AVERAGE: f64 = 18.01524;
pub const WATER_MONOISOTOPIC: f64 = 18.01056;
const PK_C: f64 = 3.55;
const PK_N: f64 = 7.50;
const PK_ACIDIC: [(u8, f64); 4] = [(b'D', 4.05), (b'E', 4.45), (b'C', 9.00), (b'Y', 10.00)];
const PK_BASIC: [(u8, f64); 3] = [(b'H', 5.98), (b'K', 10.00), (b'R', 12.00)];
pub const DEFAULT_HYDROPATHY_WINDOW: i64 = 9;

fn pk_c(last: u8) -> f64 { match last { b'D' => 4.55, b'E' => 4.75, _ => PK_C } }
fn pk_n(first: u8) -> f64 { match first { b'A' => 7.59, b'M' => 7.00, b'S' => 6.93, b'P' => 8.36, b'T' => 6.82, b'V' => 7.44, b'E' => 7.70, _ => PK_N } }

pub fn amino_acids() -> Vec<AminoAcid> {
    TABLE.iter().map(|t| AminoAcid { letter: t.0, code: t.1.into(), average_mass: t.2, monoisotopic_mass: t.3, formula: t.4, hydropathy: hydropathy_of(t.0) }).collect()
}

/// The hydropathy of selenocysteine derived from related amino acids: the ionized fraction of the selenol at pH 7
/// (pKa 5.24) takes the value of the acidic residues Asp and Glu (−3.5), and the neutral fraction the value of Cys
/// (2.5). The result is −3.4 (to one decimal place, like the scale itself).
fn derived_sec() -> f64 {
    let ionized = 1.0 / (1.0 + 10f64.powf(5.24 - 7.0));
    let v = ionized * -3.5 + (1.0 - ionized) * 2.5;
    (v * 10.0).round() / 10.0
}

/// The hydropathy of a residue by its letter; None — the letter is not one of the 22, or U/O are left out of the
/// calculation (protocol `rareHydropathy = skip`). For U and O the values follow the protocol; their sources are given
/// at `policy::RareHydropathy`.
pub fn hydropathy_of(letter: u8) -> Option<f64> {
    use crate::policy::RareHydropathy as R;
    let i = index(letter)?;
    if letter != b'U' && letter != b'O' { return Some(TABLE[i].5); }
    match crate::policy::get().rare_hydropathy {
        R::Substitute => Some(TABLE[i].5),
        R::Skip => None,
        R::Derived => Some(if letter == b'U' { derived_sec() } else { -3.5 }),
    }
}

fn index(b: u8) -> Option<usize> { TABLE.iter().position(|t| t.0 == b) }

pub fn clean(p: &[u8]) -> Vec<u8> {
    let mut out: Vec<u8> = p.iter().filter_map(|&b| if (97..=122).contains(&b) { Some(b - 32) } else if (65..=90).contains(&b) || b == 42 { Some(b) } else { None }).collect();
    while out.last() == Some(&42) { out.pop(); }
    out
}

struct Tally { by: [i64; 256], known: i64, unknown: i64 }
impl Tally {
    fn new(seq: &[u8]) -> Tally {
        let mut t = Tally { by: [0; 256], known: 0, unknown: 0 };
        for &b in seq { if index(b).is_some() { t.by[b as usize] += 1; t.known += 1; } else { t.unknown += 1; } }
        t
    }
    fn c(&self, l: u8) -> i64 { self.by[l as usize] }
}

fn mass_t(t: &Tally, mono: bool) -> f64 {
    if t.known <= 0 { return 0.0; }
    let mut sum = if mono { WATER_MONOISOTOPIC } else { WATER_AVERAGE };
    for a in &TABLE { sum += t.c(a.0) as f64 * if mono { a.3 } else { a.2 }; }
    sum
}
fn formula_t(t: &Tally) -> ElementalFormula {
    let mut f = ElementalFormula::default();
    if t.known <= 0 { return f; }
    f.add(&ef(0, 2, 0, 1, 0), 1);
    for a in &TABLE { f.add(&a.4, t.c(a.0)); }
    f
}
/// The EMBOSS `Epk.dat` table and constant terminal pK values — this is how `pepstats` computes it (protocol `proteinPka = emboss`).
const EMBOSS_ACIDIC: [(u8, f64); 4] = [(b'D', 3.90), (b'E', 4.10), (b'C', 8.50), (b'Y', 10.10)];
const EMBOSS_BASIC: [(u8, f64); 3] = [(b'H', 6.50), (b'K', 10.80), (b'R', 12.50)];
const EMBOSS_PK_C: f64 = 3.60;
const EMBOSS_PK_N: f64 = 7.50;

fn charge_t(t: &Tally, first: u8, last: u8, ph: f64) -> f64 {
    let protonated = |pk: f64| 1.0 / (1.0 + 10f64.powf(ph - pk));
    let dissociated = |pk: f64| 1.0 / (1.0 + 10f64.powf(pk - ph));
    let emboss = crate::policy::get().protein_pka == crate::policy::ProteinPka::Emboss;
    let (basic, acidic): (&[(u8, f64)], &[(u8, f64)]) =
        if emboss { (&EMBOSS_BASIC, &EMBOSS_ACIDIC) } else { (&PK_BASIC, &PK_ACIDIC) };
    let mut q = protonated(if emboss { EMBOSS_PK_N } else { pk_n(first) });
    q -= dissociated(if emboss { EMBOSS_PK_C } else { pk_c(last) });
    for g in basic { q += t.c(g.0) as f64 * protonated(g.1); }
    for g in acidic { q -= t.c(g.0) as f64 * dissociated(g.1); }
    q
}
fn pi_t(t: &Tally, first: u8, last: u8) -> f64 {
    let (mut low, mut high) = (0.0f64, 14.0f64);
    while high - low > 1e-7 { let mid = (low + high) / 2.0; if charge_t(t, first, last, mid) > 0.0 { low = mid; } else { high = mid; } }
    (low + high) / 2.0
}
fn extinction_t(t: &Tally, oxidized: bool) -> i64 {
    let aromatic = 5500 * t.c(b'W') + 1490 * t.c(b'Y');
    if oxidized { aromatic + 125 * (t.c(b'C') / 2) } else { aromatic }
}
fn gravy_t(t: &Tally) -> f64 {
    let (mut sum, mut n) = (0.0, 0i64);
    for a in &TABLE { if let Some(h) = hydropathy_of(a.0) { sum += t.c(a.0) as f64 * h; n += t.c(a.0); } }
    if n > 0 { sum / n as f64 } else { 0.0 }
}
fn aliphatic_t(t: &Tally) -> f64 {
    if t.known <= 0 { return 0.0; }
    let w = t.c(b'A') as f64 + 2.9 * t.c(b'V') as f64 + 3.9 * (t.c(b'I') + t.c(b'L')) as f64;
    100.0 * w / t.known as f64
}

pub fn analyze(protein: &[u8]) -> Option<ProteinProperties> {
    let seq = clean(protein);
    let t = Tally::new(&seq);
    if t.known <= 0 { return None; }
    let (first, last) = (*seq.first()?, *seq.last()?);
    let average = mass_t(&t, false);
    let (reduced, oxidized) = (extinction_t(&t, false), extinction_t(&t, true));
    let total = t.known as f64;
    Some(ProteinProperties {
        sequence: String::from_utf8_lossy(&seq).into_owned(), length: seq.len() as i64, unknown: t.unknown,
        composition: TABLE.iter().map(|a| AminoAcidCount { letter: a.0, code: a.1.into(), count: t.c(a.0), fraction: t.c(a.0) as f64 / total }).collect(),
        average_mass: average, monoisotopic_mass: mass_t(&t, true), isoelectric_point: pi_t(&t, first, last), charge_at_neutral: charge_t(&t, first, last, 7.0),
        negative: t.c(b'D') + t.c(b'E'), positive: t.c(b'R') + t.c(b'K'), extinction_reduced: reduced, extinction_oxidized: oxidized,
        absorbance_reduced: reduced as f64 / average, absorbance_oxidized: oxidized as f64 / average, gravy: gravy_t(&t), aliphatic_index: aliphatic_t(&t),
        formula: formula_t(&t) })
}

pub fn mass(p: &[u8], mono: bool) -> f64 { mass_t(&Tally::new(&clean(p)), mono) }
pub fn formula(p: &[u8]) -> ElementalFormula { formula_t(&Tally::new(&clean(p))) }
pub fn charge(p: &[u8], ph: f64) -> f64 {
    let seq = clean(p);
    let t = Tally::new(&seq);
    if t.known <= 0 || seq.is_empty() { return 0.0; }
    charge_t(&t, seq[0], seq[seq.len() - 1], ph)
}
pub fn isoelectric_point(p: &[u8]) -> Option<f64> {
    let seq = clean(p);
    let t = Tally::new(&seq);
    if t.known <= 0 { return None; }
    Some(pi_t(&t, *seq.first()?, *seq.last()?))
}
pub fn extinction(p: &[u8], oxidized: bool) -> i64 { extinction_t(&Tally::new(&clean(p)), oxidized) }
pub fn absorbance(p: &[u8], oxidized: bool) -> Option<f64> {
    let t = Tally::new(&clean(p));
    if t.known <= 0 { return None; }
    Some(extinction_t(&t, oxidized) as f64 / mass_t(&t, false))
}
pub fn gravy(p: &[u8]) -> Option<f64> { let t = Tally::new(&clean(p)); if t.known > 0 { Some(gravy_t(&t)) } else { None } }
pub fn aliphatic_index(p: &[u8]) -> Option<f64> { let t = Tally::new(&clean(p)); if t.known > 0 { Some(aliphatic_t(&t)) } else { None } }

pub fn hydropathy_profile(p: &[u8], window: i64) -> Vec<HydropathyPoint> {
    let seq = clean(p);
    if window < 1 || (seq.len() as i64) < window { return vec![]; }
    let w = window as usize;
    let mut out = vec![];
    for start in 0..=(seq.len() - w) {
        let (mut sum, mut n) = (0.0, 0usize);
        let mut whole = true;
        for k in start..start + w {
            if index(seq[k]).is_none() { whole = false; break; }
            // U and O without a value (protocol skip): the window is averaged over the remaining residues.
            if let Some(h) = hydropathy_of(seq[k]) { sum += h; n += 1; }
        }
        if whole && n > 0 { out.push(HydropathyPoint { position: (start + w / 2) as i64, value: sum / n as f64 }); }
    }
    out
}

pub fn cds_protein(f: &SeqFeature, r: &SeqRecord) -> Option<CdsProtein> {
    let n = r.length();
    if n <= 0 || f.segments.is_empty() { return None; }
    for s in &f.segments { if !(s.start >= 0 && s.start <= n && s.end >= 0 && s.end <= n) { return None; } }
    let number = |v: Option<&str>| v.and_then(|x| crate::text::parse_int(crate::text::trim_ws(x)));
    let frame = 1.max(3.min(number(f.qualifier("codon_start")).unwrap_or(1)));
    let code = GeneticCode::with(number(f.qualifier("transl_table")).unwrap_or(1));
    let dna = r.sequence_of(f);
    if (dna.len() as i64) < frame - 1 + 3 { return None; }
    let coding = &dna[(frame - 1) as usize..];
    let mut protein = code.translate(coding, false).into_bytes();
    if protein.is_empty() { return None; }
    if f.kind == "CDS" && frame == 1 && !f.partial_five_prime() && code.start_kind(coding[0], coding[1], coding[2]).0 { protein[0] = b'M'; }
    let mut terminated = false;
    while protein.last() == Some(&b'*') { protein.pop(); terminated = true; }
    let internal = protein.iter().filter(|&&b| b == b'*').count() as i64;
    let matches = f.qualifier("translation").map(|a| clean(a.as_bytes()) == protein);
    let properties = analyze(&protein);
    Some(CdsProtein { protein: String::from_utf8_lossy(&protein).into_owned(), genetic_code: code.id, codon_start: frame, terminated, internal_stops: internal, matches_annotation: matches, properties })
}
