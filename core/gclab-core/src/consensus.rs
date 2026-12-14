//! Assembly of Sanger reads into a common picture, and the construct verification report.
//! The order of findings that share a position, and of bases with equal numbers of votes, is fixed here (kind, bases;
//! base alphabetically).

use crate::model::{dna, SeqRecord};
use crate::num::{format as nf, grouped};
use crate::sanger::{ReadAlignment, ReadKind, SangerTrace};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Vote { pub base: u8, pub reads: i64, pub strands: BTreeSet<i64> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConsensusPosition { pub position: i64, pub reference: u8, pub votes: Vec<Vote> }

/// `doubtful` — the discrepancy is doubtful in every read that shows it (`ReadDifference::doubtful`): the base is not
/// called (N and other codes) or the quality is below 20. `reliable` and `confidence` are answers the core prepares for
/// the application (`is_reliable`, `confidence_text`): the wrapper only displays them. New fields come last and keep
/// their order: the binary reply used by the C bridge reads the fields in order. In the input JSON (the report that the
/// application passes to `consensus.markdown`) they may be absent; the core still judges by `doubtful` and `quality`.
/// `depth` — how many aligned reads cover the finding's position; 0 means 'unknown' (old JSON), and then voting is not
/// applied. `unconfirmed` — `needs_confirmation`: the majority sees the difference, but there are fewer reads than the
/// rule requires.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Finding {
    pub kind: ReadKind, pub position: i64, pub reference: Vec<u8>, pub read: Vec<u8>, pub reads: i64, pub strands: BTreeSet<i64>, pub quality: Option<i64>,
    #[serde(default)] pub doubtful: bool,
    #[serde(default)] pub reliable: bool,
    #[serde(default)] pub confidence: String,
    #[serde(default)] pub depth: i64,
    #[serde(default)] pub unconfirmed: bool,
}

impl Finding {
    pub fn both_strands(&self) -> bool { self.strands.len() > 1 }
    /// The finding is seen by the majority of the reads covering its position (analysis, item 4.5). A single read error
    /// in one read out of several is not repeated in the others, whereas a real difference in the clone is visible in
    /// every read over that place (Gordon et al. 1998, Consed; Ewing & Green 1998: Q20 is one error per hundred bases,
    /// so at deep coverage a single erroneous call is to be expected). Depth 0 — unknown: no vote is taken.
    pub fn has_majority(&self) -> bool { self.depth <= 0 || 2 * self.reads > self.depth }
    /// The finding can be trusted: the quality is at least 20, the base is called in at least one read, the majority of
    /// the covering reads see it, and at least `min_reads` reads do (two by default: 'a discrepancy is confirmed when
    /// two reads see it', core description, 2.7; analysis, item 4.5). For an N at Q ≥ 20 the Q scale does not apply
    /// (Ewing & Green 1998: Q is the error probability of a called base), so such a finding is doubtful at any quality
    /// (analysis, item 3.4).
    pub fn is_reliable(&self, min_reads: i64) -> bool { self.is_supported() && self.reads >= min_reads }
    /// The quality is at least 20, the base is called, and the majority of the covering reads see it: this is not a read
    /// error, but while there are fewer reads than `min_reads` the difference is not confirmed.
    fn is_supported(&self) -> bool { !self.doubtful && self.quality.unwrap_or(99) >= 20 && self.has_majority() }
    /// The difference looks real, but there are not enough reads: it is too early to trust it, and 'the construct
    /// matches' cannot be said either — the place needs to be read by one more read.
    pub fn needs_confirmation(&self, min_reads: i64) -> bool { self.is_supported() && self.reads < min_reads }
    /// 'k of n reads' when the depth is known, otherwise just the number of reads.
    pub fn support_text(&self) -> String {
        if self.depth > 0 { format!("{} из {}", self.reads, self.depth.max(self.reads)) } else { self.reads.to_string() }
    }
    pub fn confidence_text(&self, min_reads: i64) -> String {
        if self.quality.unwrap_or(99) < 20 { return "сомнительное (слабый сигнал)".into(); }
        if self.doubtful { return "сомнительное (основание не определено)".into(); }
        if !self.has_majority() { return format!("сомнительное (видно в {} ридах)", self.support_text()); }
        if self.reads < min_reads {
            return if self.reads == 1 { "не подтверждено (видно только в одном риде)".into() }
                else { format!("не подтверждено (видно в {} ридах, нужно {})", self.reads, min_reads) };
        }
        if self.both_strands() { return "подтверждено с обеих цепей".into(); }
        if self.reads > 1 { return format!("подтверждено {} ридами одной цепи", self.reads); }
        "видно в одном риде".into()
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Segment { pub start: i64, pub length: i64, pub depth: i64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ConsensusReport {
    pub molecule_length: i64, pub reads: i64, pub aligned: i64, pub covered: f64, pub gaps: Vec<Segment>, pub both_strands: f64, pub findings: Vec<Finding>,
    /// The `is_clean` answer prepared for the application.
    #[serde(default)] pub clean: bool,
    /// How many reads must see a finding for it to be trusted (`ConsensusOptions::min_reads`). In a report that arrived
    /// without this field (0) there is no such requirement, as in earlier versions. The fields keep the order in which
    /// the binary reply used by the C bridge reads them.
    #[serde(default)] pub min_reads: i64,
}
impl ConsensusReport {
    /// The construct is confirmed: covered in full and without reliable discrepancies.
    /// The construct is confirmed: read in full, with no reliable discrepancies and none awaiting one more read.
    pub fn is_clean(&self) -> bool {
        self.covered >= 99.9 && self.findings.iter().all(|f| !f.is_reliable(self.min_reads) && !f.needs_confirmation(self.min_reads))
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ReadInput { #[serde(default)] pub name: String, pub trace: SangerTrace, pub alignment: Option<ReadAlignment> }

/// The reliability rule for a finding in the per-read summary (analysis, item 4.5). By default a finding is trusted
/// when the majority of the reads over that place see it and at least two reads do; `min_reads: 1` leaves only the
/// majority (the 'one read is enough' setting of the Sanger panel).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct ConsensusOptions { pub min_reads: i64 }
impl Default for ConsensusOptions { fn default() -> Self { ConsensusOptions { min_reads: 2 } } }

pub fn report(reads: &[ReadInput], r: &SeqRecord) -> ConsensusReport { report_with(reads, r, ConsensusOptions::default()) }

pub fn report_with(reads: &[ReadInput], r: &SeqRecord, options: ConsensusOptions) -> ConsensusReport {
    let min_reads = options.min_reads.max(1);
    let n = r.length();
    let size = n.max(1) as usize;
    let mut depth = vec![0i64; size];
    let mut strands_at = vec![0u8; size];
    // The value: the discrepancy, the number of reads, the strands, the best quality, and 'in at least one read it is
    // not doubtful'.
    let mut by_key: BTreeMap<String, (crate::sanger::ReadDifference, i64, BTreeSet<i64>, Option<i64>, bool)> = BTreeMap::new();
    let mut aligned = 0;
    for x in reads {
        let Some(a) = &x.alignment else { continue };
        if n <= 0 { continue; }
        aligned += 1;
        for k in 0..a.length.min(n) {
            let p = ((a.start + k) % n) as usize;
            depth[p] += 1;
            strands_at[p] |= if a.strand > 0 { 1 } else { 2 };
        }
        for d in &a.differences {
            let key = format!("{}|{}|{}|{}", d.kind.raw(), d.position, String::from_utf8_lossy(&d.reference), String::from_utf8_lossy(&d.read));
            let e = by_key.entry(key).or_insert_with(|| (d.clone(), 0, BTreeSet::new(), d.quality, false));
            e.1 += 1;
            e.2.insert(a.strand);
            if let Some(q) = d.quality { e.3 = Some(e.3.unwrap_or(q).max(q)); }
            e.4 |= !d.doubtful;
        }
    }
    let covered_count = depth.iter().filter(|&&d| d > 0).count();
    let both_count = strands_at.iter().filter(|&&s| s == 3).count();
    let mut gaps = vec![];
    let mut start: Option<usize> = None;
    for i in 0..size {
        if depth[i] == 0 { if start.is_none() { start = Some(i); } }
        else if let Some(s) = start { gaps.push(Segment { start: s as i64, length: (i - s) as i64, depth: 0 }); start = None; }
    }
    if let Some(s) = start { gaps.push(Segment { start: s as i64, length: (size - s) as i64, depth: 0 }); }
    // A finding is doubtful if it is doubtful in every read (analysis, item 3.4); the quality stays as it really is.
    let mut findings: Vec<Finding> = by_key.into_values().map(|e| Finding { kind: e.0.kind, position: e.0.position, reference: e.0.reference, read: e.0.read, reads: e.1, strands: e.2, quality: e.3, doubtful: !e.4, reliable: false, confidence: String::new(), depth: 0, unconfirmed: false }).collect();
    // The depth is taken at the finding's position; a read that shows the finding covers that place itself.
    for f in &mut findings { f.depth = depth[(f.position.rem_euclid(n.max(1))) as usize].max(f.reads); }
    for f in &mut findings {
        f.reliable = f.is_reliable(min_reads); f.unconfirmed = f.needs_confirmation(min_reads); f.confidence = f.confidence_text(min_reads);
    }
    findings.sort_by_key(|f| f.position);
    let mut out = ConsensusReport { molecule_length: n, reads: reads.len() as i64, aligned,
        covered: if n > 0 { covered_count as f64 / n as f64 * 100.0 } else { 0.0 }, gaps,
        both_strands: if n > 0 { both_count as f64 / n as f64 * 100.0 } else { 0.0 }, findings, clean: false, min_reads };
    out.clean = out.is_clean();
    out
}

pub fn positions(reads: &[ReadInput], r: &SeqRecord, lo: i64, hi: i64) -> Vec<ConsensusPosition> {
    let n = r.length();
    if n <= 0 || lo >= hi { return vec![]; }
    let mut tally: BTreeMap<i64, BTreeMap<u8, (i64, BTreeSet<i64>)>> = BTreeMap::new();
    for x in reads {
        let Some(a) = &x.alignment else { continue };
        let read = if a.strand > 0 { x.trace.bases.clone() } else { dna::reverse_complement(&x.trace.bases) };
        for c in &a.columns {
            if c.read < 0 || c.reference < 0 { continue; }
            if c.reference < lo || c.reference >= hi || c.read as usize >= read.len() { continue; }
            let e = tally.entry(c.reference).or_default().entry(read[c.read as usize]).or_insert((0, BTreeSet::new()));
            e.0 += 1; e.1.insert(a.strand);
        }
    }
    (lo..hi).filter_map(|p| {
        let votes = tally.get(&p)?;
        let mut v: Vec<Vote> = votes.iter().map(|(&b, (c, s))| Vote { base: b, reads: *c, strands: s.clone() }).collect();
        v.sort_by(|a, b| b.reads.cmp(&a.reads));
        Some(ConsensusPosition { position: p, reference: r.bases[p as usize], votes: v })
    }).collect()
}

const MONTHS: [&str; 12] = ["января", "февраля", "марта", "апреля", "мая", "июня", "июля", "августа", "сентября", "октября", "ноября", "декабря"];

/// The construct verification report in Markdown. `date` — (year, month 1–12, day) in the application's local time.
pub fn markdown(report: &ConsensusReport, r: &SeqRecord, reads: &[ReadInput], date: (i64, i64, i64)) -> String {
    let mut out = format!("# Проверка конструкции «{}»\n\n", r.name);
    out += &format!("{} {} {} · GCLab\n\n", date.2, MONTHS[(date.1.clamp(1, 12) - 1) as usize], date.0);
    out += "## Молекула\n\n";
    out += &format!("- Длина: {} п.н., {}\n", grouped(r.length()), if r.circular { "кольцевая" } else { "линейная" });
    out += &format!("- GC: {}%\n", nf(dna::gc_percent(&r.bases), 1));
    let features: Vec<_> = r.features.iter().filter(|f| f.kind != "source").collect();
    if !features.is_empty() {
        out += &format!("- Признаков: {}", features.len());
        let named: Vec<&str> = features.iter().filter_map(|f| f.qualifier("label").or_else(|| f.qualifier("gene"))).take(8).collect();
        if !named.is_empty() { out += &format!(" ({}{})", named.join(", "), if features.len() > 8 { ", …" } else { "" }); }
        out += "\n";
    }
    out += "\n## Чем проверяли\n\n";
    out += "| Рид | Длина | Цепь | Участок | Совпадение | Расхождения |\n|---|---|---|---|---|---|\n";
    for read in reads {
        let name = if read.name.is_empty() { "—" } else { &read.name };
        let Some(a) = &read.alignment else {
            out += &format!("| {} | {} нт | — | не выровнен | — | — |\n", name, read.trace.bases.len());
            continue;
        };
        let end = (a.start + a.length) % r.length().max(1);
        out += &format!("| {} | {} нт | {} | ", name, read.trace.bases.len(), if a.strand > 0 { "прямая" } else { "обратная" });
        out += &format!("{}..{} | {}% | {} |\n", grouped(a.start + 1), grouped(if end == 0 { r.length() } else { end }), nf(a.identity(), 1), a.confirmed().len());
    }
    out += "\n## Покрытие\n\n";
    out += &format!("- Прочитано: {}% молекулы", nf(report.covered, 1));
    out += &if report.both_strands > 0.0 { format!(", с обеих цепей {}%\n", nf(report.both_strands, 1)) } else { "\n".to_string() };
    if report.gaps.is_empty() { out += "- Пропусков нет\n"; } else {
        out += &format!("- Не прочитано ({}): ", report.gaps.len());
        out += &report.gaps.iter().take(10).map(|g| format!("{}..{}", grouped(g.start + 1), grouped(g.start + g.length))).collect::<Vec<_>>().join(", ");
        out += if report.gaps.len() > 10 { ", …\n" } else { "\n" };
    }
    out += "\n## Расхождения\n\n";
    if report.findings.is_empty() { out += "Расхождений с ожидаемой последовательностью нет.\n"; } else {
        out += "| Место | Что | В молекуле | В ридах | Ридов | Надёжность |\n|---|---|---|---|---|---|\n";
        for f in &report.findings {
            let was = if f.reference.is_empty() { "—".to_string() } else { String::from_utf8_lossy(&f.reference).into_owned() };
            let now = if f.read.is_empty() { "—".to_string() } else { String::from_utf8_lossy(&f.read).into_owned() };
            out += &format!("| {} | {} | {} | {} | {} | {} |\n", grouped(f.position + 1), f.kind.raw(), was, now, f.support_text(), f.confidence_text(report.min_reads));
        }
    }
    out += "\n## Вывод\n\n";
    if report.is_clean() { out += "Конструкция прочитана целиком и совпадает с ожидаемой последовательностью.\n"; }
    else if report.findings.iter().any(|f| f.is_reliable(report.min_reads) || f.needs_confirmation(report.min_reads)) {
        let solid = report.findings.iter().filter(|f| f.is_reliable(report.min_reads)).count();
        let pending = report.findings.iter().filter(|f| f.needs_confirmation(report.min_reads)).count();
        if solid > 0 { out += &format!("Найдены расхождения, которым можно верить: {solid}. Их стоит проверить отдельно или взять другой клон.\n"); }
        if pending > 0 {
            if solid > 0 { out += "\n"; }
            out += &format!("Не подтверждены, потому что их видит слишком мало ридов: {pending}. Эти места стоит прочитать ещё одним ридом.\n");
        }
    } else {
        out += &format!("Надёжных расхождений нет, но прочитано {}% молекулы — непрочитанные участки стоит досеквенировать.\n", nf(report.covered, 1));
    }
    out
}
