//! Computation protocols: the places where reference implementations disagree with one another, or where the core
//! inherits someone else's convention. The choice is the user's. The default value of every switch is the behaviour
//! from the policy table (core description, §2.10); the other variants reproduce the named reference implementation.
//! Which deviation of the cross-check report a switch belongs to can be seen in `policy.options`.
//!
//! The set applies to the whole process and is changed by calling `policy.set`: it is an application setting, not a
//! condition of an individual reaction (conditions — concentrations, salts, temperature — stay in `TmConditions`).

use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicU64, Ordering};

/// Tm of a sequence longer than 36 nt (deviation 19).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum TmLongSeq {
    /// The Bolton–McCarthy formula based on GC fraction — the Primer3 convention (`PRIMER_MAX_NN_LENGTH` = 36).
    BoltonMccarthy,
    /// The nearest-neighbour model at any length — as in Biopython `Tm_NN` and in Primer3 with `max_nn` greater
    /// than the length.
    NearestNeighbor,
}

/// Degenerate (IUPAC) codes in the Tm computation (deviation 20).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum TmDegenerate {
    /// The mean over all expansion variants: the answer for the mixture that a degenerate oligonucleotide in fact
    /// represents.
    Average,
    /// Steps containing a degenerate letter contribute nothing, and no terminal correction is charged on such a
    /// letter — this is how Biopython `Tm_NN(check=False, strict=False)` computes it.
    IgnoreSteps,
    /// The degenerate letter is removed from the sequence — this is what Biopython `Tm_NN` does by default (its input
    /// check keeps only A, C, G, T, I).
    DropDegenerate,
}

/// Which hairpin is taken as the principal one (a difference of convention with Primer3 `thal`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum HairpinSelect {
    /// The lowest ΔG₃₇ — the most stable structure.
    MinDg,
    /// The highest Tm — the choice made by `thal`.
    MaxTm,
}

/// Tm of a structure that does not exist at working temperatures (deviation 21).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum WeakStructureTm {
    /// The value of the formula is returned as is, including a negative one.
    Report,
    /// Below the warning threshold the Tm is undefined: absolute zero (−273.15 °C) is returned — the same marker of
    /// undefinedness as for a structure that does not melt.
    Undefined,
}

/// A negative complementarity score in END mode (deviation 23).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum DpalEndScore {
    /// Clamped to zero — this is what libprimer3 does inside Primer3.
    Clamped,
    /// Returned as is — this is what the standalone `ntdpal -e` binary prints.
    Raw,
}

/// Degenerate (IUPAC) codes in the `dpal` complementarity score (deviation 8).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum DpalDegenerate {
    /// Masks: a pair counts as paired if the bases are complementary in at least one expansion variant. This is an
    /// upper bound over the mixture — exactly the maximum over the expansion of the degenerate positions.
    Masks,
    /// Any degenerate code is treated as N and scores −0.25 per position — the libprimer3 convention
    /// (`PRIMER_LIBERAL_BASE`), which is also what `ntdpal` prints.
    PenalizeN,
}

/// A site at the very end of a linear molecule (deviation 16).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum TerminalSite {
    /// The site is reported, and a cut at the edge removes nothing — as in EMBOSS `restrict`.
    Report,
    /// The site is not reported — as in Biopython.
    Hide,
}

/// The pK table for protein charge and isoelectric point (deviation 25).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum ProteinPka {
    /// EXPASY (Bjellqvist) with terminal pK values depending on the residue — this is how Biopython
    /// `IsoelectricPoint` computes it.
    Expasy,
    /// The EMBOSS `Epk.dat` table with constant terminal pK values (amino 7.5, carboxyl 3.6) — this is how
    /// `pepstats` computes it.
    Emboss,
}

/// Hydropathy of selenocysteine (U) and pyrrolysine (O) in GRAVY and in the profile: the Kyte–Doolittle (1982)
/// scale does not contain them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[repr(u8)]
pub enum RareHydropathy {
    /// The values of the closest analogues: U as cysteine (2.5), O as lysine (−3.9).
    Substitute,
    /// U and O are left out of the computation: GRAVY is the mean over the remaining residues, and the profile
    /// window is averaged over the remaining ones.
    Skip,
    /// GCLab values derived from closely related amino acids (the default). U = −3.4: the selenol group (pKa 5.24,
    /// Huber and Criddle, Arch. Biochem. Biophys. 1967, 122:164) is 98.3 % ionized at pH 7, so the value is the mean of
    /// the analogues weighted by the fraction of each form: the ionized acidic group as in Asp and Glu (−3.5), the
    /// neutral one as in Cys (2.5). O = −3.5: the ε-amino group of lysine is bound by an amide to the methylpyrroline
    /// ring, so the side chain is a neutral amide, as in Gln and Asn (−3.5); the charge of the ring imine at pH 7 has
    /// not been measured, and the analogues range from −3.2 (His) to −3.9 (Lys).
    Derived,
}

/// The set of selected protocols.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct Policies {
    pub tm_long_seq: TmLongSeq,
    pub tm_degenerate: TmDegenerate,
    /// Smallest hairpin stem, in base pairs: 2 as in Primer3 `thal`, 3 the commonly accepted minimum (deviation 22).
    pub hairpin_min_stem: i64,
    pub hairpin_select: HairpinSelect,
    pub weak_structure_tm: WeakStructureTm,
    pub dpal_end_score: DpalEndScore,
    pub dpal_degenerate: DpalDegenerate,
    pub terminal_site: TerminalSite,
    pub protein_pka: ProteinPka,
    pub rare_hydropathy: RareHydropathy,
}

impl Policies {
    /// The default behaviour: what is described in the core's policy table.
    pub const DEFAULT: Policies = Policies {
        tm_long_seq: TmLongSeq::BoltonMccarthy,
        tm_degenerate: TmDegenerate::Average,
        hairpin_min_stem: 1,
        hairpin_select: HairpinSelect::MinDg,
        weak_structure_tm: WeakStructureTm::Report,
        dpal_end_score: DpalEndScore::Clamped,
        dpal_degenerate: DpalDegenerate::Masks,
        terminal_site: TerminalSite::Report,
        protein_pka: ProteinPka::Expasy,
        rare_hydropathy: RareHydropathy::Derived,
    };
}

impl Default for Policies {
    fn default() -> Self { Policies::DEFAULT }
}

/// The set is stored packed into a single word: `get` is read on every computation (inside `tm`, `dpal`, folding),
/// and a lock here proved expensive — on a parallel `thermo.tmBatch` a read under an `RwLock` doubled the time.
/// An atomic read does not make threads interfere with one another.
static CURRENT: AtomicU64 = AtomicU64::new(Policies::DEFAULT_BITS);

impl Policies {
    // hairpin_min_stem = 1, rare_hydropathy = Derived (2), the remaining fields take their zero variant
    const DEFAULT_BITS: u64 = 1 << 32 | 2 << 16;

    fn to_bits(self) -> u64 {
        let f = |v: u64, shift: u32| v << shift;
        f(self.tm_long_seq as u64, 0)
            | f(self.tm_degenerate as u64, 2)
            | f(self.hairpin_select as u64, 4)
            | f(self.weak_structure_tm as u64, 6)
            | f(self.dpal_end_score as u64, 8)
            | f(self.dpal_degenerate as u64, 10)
            | f(self.terminal_site as u64, 12)
            | f(self.protein_pka as u64, 14)
            | f(self.rare_hydropathy as u64, 16)
            | f(self.hairpin_min_stem.clamp(1, 255) as u64, 32)
    }

    fn from_bits(bits: u64) -> Policies {
        let f = |shift: u32| (bits >> shift) & 3;
        Policies {
            tm_long_seq: if f(0) == 1 { TmLongSeq::NearestNeighbor } else { TmLongSeq::BoltonMccarthy },
            tm_degenerate: match f(2) { 1 => TmDegenerate::IgnoreSteps, 2 => TmDegenerate::DropDegenerate, _ => TmDegenerate::Average },
            hairpin_min_stem: ((bits >> 32) & 0xff) as i64,
            hairpin_select: if f(4) == 1 { HairpinSelect::MaxTm } else { HairpinSelect::MinDg },
            weak_structure_tm: if f(6) == 1 { WeakStructureTm::Undefined } else { WeakStructureTm::Report },
            dpal_end_score: if f(8) == 1 { DpalEndScore::Raw } else { DpalEndScore::Clamped },
            dpal_degenerate: if f(10) == 1 { DpalDegenerate::PenalizeN } else { DpalDegenerate::Masks },
            terminal_site: if f(12) == 1 { TerminalSite::Hide } else { TerminalSite::Report },
            protein_pka: if f(14) == 1 { ProteinPka::Emboss } else { ProteinPka::Expasy },
            rare_hydropathy: match f(16) { 1 => RareHydropathy::Skip, 2 => RareHydropathy::Derived, _ => RareHydropathy::Substitute },
        }
    }
}

/// The selected protocols.
pub fn get() -> Policies { Policies::from_bits(CURRENT.load(Ordering::Relaxed)) }

/// Select the protocols (in effect until the next call).
pub fn set(p: Policies) { CURRENT.store(p.to_bits(), Ordering::Relaxed); }

/// Reset everything to the default values.
pub fn reset() { set(Policies::DEFAULT); }

/// One variant of a single switch, for the settings list.
#[derive(Clone, Debug, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Variant {
    pub value: String,
    /// Whose behaviour the variant reproduces.
    pub reference: String,
    pub note: String,
}

/// Description of a switch: its key in `Policies`, the variants, the default value and the deviation number in the
/// cross-check report.
#[derive(Clone, Debug, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Switch {
    pub key: String,
    pub title: String,
    pub default: String,
    pub deviation: Option<i64>,
    pub variants: Vec<Variant>,
}

fn v(value: &str, reference: &str, note: &str) -> Variant {
    Variant { value: value.into(), reference: reference.into(), note: note.into() }
}

/// All switches with their variants — for the settings window and for describing the computation in the article's
/// methods section.
pub fn options() -> Vec<Switch> {
    vec![
        Switch { key: "tmLongSeq".into(), title: "Tm последовательности длиннее 36 нт".into(), default: "boltonMccarthy".into(), deviation: Some(19),
            variants: vec![
                v("boltonMccarthy", "Primer3 (PRIMER_MAX_NN_LENGTH = 36)", "формула по доле GC; совпадение с Primer3 на всех входах"),
                v("nearestNeighbor", "Biopython Tm_NN", "полная NN-сумма на любой длине")] },
        Switch { key: "tmDegenerate".into(), title: "Вырожденные коды в Tm".into(), default: "average".into(), deviation: Some(20),
            variants: vec![
                v("average", "политика ядра", "среднее по разложению: ответ для смеси"),
                v("ignoreSteps", "Biopython Tm_NN(check=False, strict=False)", "шаг с вырожденной буквой не вносит вклада"),
                v("dropDegenerate", "Biopython Tm_NN по умолчанию", "вырожденная буква удаляется из последовательности")] },
        Switch { key: "hairpinMinStem".into(), title: "Наименьший стебель шпильки, п.н.".into(), default: "1".into(), deviation: Some(22),
            variants: vec![
                v("1", "политика ядра", "ограничения нет; Primer3 thal структуры со стеблем из двух пар тоже сообщает"),
                v("3", "общепринятый минимум укладки", "две пары петлю не удерживают")] },
        Switch { key: "hairpinSelect".into(), title: "Какая шпилька главная".into(), default: "minDg".into(), deviation: None,
            variants: vec![
                v("minDg", "политика ядра", "самая устойчивая структура"),
                v("maxTm", "Primer3 thal", "структура с наибольшей Tm")] },
        Switch { key: "weakStructureTm".into(), title: "Tm слабой структуры".into(), default: "report".into(), deviation: Some(21),
            variants: vec![
                v("report", "политика ядра", "значение формулы, в том числе отрицательное"),
                v("undefined", "предложение обзора", "слабее порога предупреждения Tm не определена")] },
        Switch { key: "dpalEndScore".into(), title: "Отрицательный счёт комплементарности (END)".into(), default: "clamped".into(), deviation: Some(23),
            variants: vec![
                v("clamped", "libprimer3", "обрезается до нуля"),
                v("raw", "ntdpal -e", "отдаётся как есть")] },
        Switch { key: "dpalDegenerate".into(), title: "Вырожденные коды в счёте комплементарности".into(), default: "masks".into(), deviation: Some(8),
            variants: vec![
                v("masks", "максимум по разложению", "пара спарена, если основания комплементарны хотя бы в одном варианте"),
                v("penalizeN", "libprimer3 / ntdpal", "любой вырожденный код — N со счётом −0,25 за позицию")] },
        Switch { key: "terminalSite".into(), title: "Сайт у конца линейной молекулы".into(), default: "report".into(), deviation: Some(16),
            variants: vec![
                v("report", "EMBOSS restrict", "сайт виден, разрез на краю ничего не отрезает"),
                v("hide", "Biopython", "сайт не сообщается")] },
        Switch { key: "proteinPka".into(), title: "Таблица pK белка".into(), default: "expasy".into(), deviation: Some(25),
            variants: vec![
                v("expasy", "Biopython IsoelectricPoint", "EXPASY (Bjellqvist), концевые pK по остатку"),
                v("emboss", "EMBOSS pepstats", "Epk.dat, концевые pK 7,5 и 3,6")] },
        Switch { key: "rareHydropathy".into(), title: "Гидропатия U и O (GRAVY, профиль)".into(), default: "derived".into(), deviation: None,
            variants: vec![
                v("substitute", "ближайшие аналоги", "U как цистеин (2,5), O как лизин (−3,9)"),
                v("skip", "ProteinIQ и инструменты без U и O", "U и O в расчёт не входят: среднее по остальным остаткам"),
                v("derived", "GCLab, по близким аминокислотам", "U −3,4: ионизированный при pH 7 селенол (pKa 5,24) — между Asp/Glu и Cys по доле форм; O −3,5: нейтральный амид, как Gln и Asn")] },
    ]
}
