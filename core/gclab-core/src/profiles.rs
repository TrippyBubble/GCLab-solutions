//! Profiles along the molecule in a sliding window: GC, GC skew and cumulative skew, complexity (Wootton & Federhen
//! 1993), Tm; a summary of the extreme regions.

use crate::model::SeqRecord;
use crate::thermo::{self, TmConditions};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum ProfileKind {
    #[serde(rename = "GC, %")] Gc, #[serde(rename = "GC-перекос")] Skew, #[serde(rename = "Накопленный GC-перекос")] CumulativeSkew,
    #[serde(rename = "Сложность")] Complexity, #[serde(rename = "Tm, °C")] Tm,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase", default)]
pub struct ProfileSettings {
    pub window: i64, pub step: i64, pub complexity_word: i64, pub tm_window: i64, pub tm: TmConditions, pub min_determined: f64,
    #[serde(rename = "gcLow")] pub gc_low: f64, #[serde(rename = "gcHigh")] pub gc_high: f64, pub complexity_low: f64, pub tm_low: f64, pub tm_high: f64,
}
impl Default for ProfileSettings {
    fn default() -> Self { ProfileSettings { window: 100, step: 10, complexity_word: 3, tm_window: 20, tm: TmConditions::default(), min_determined: 0.5,
        gc_low: 30.0, gc_high: 70.0, complexity_low: 0.7, tm_low: 45.0, tm_high: 75.0 } }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProfilePoint { pub start: i64, pub end: i64, pub length: i64, pub value: Option<f64> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProfileExtremes { pub min: ProfilePoint, pub max: ProfilePoint }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SeqProfile { pub kind: ProfileKind, pub window: i64, pub step: i64, pub molecule_length: i64, pub circular: bool, pub points: Vec<ProfilePoint> }
impl SeqProfile {
    pub fn extremes(&self) -> Option<ProfileExtremes> {
        let (mut low, mut high): (Option<&ProfilePoint>, Option<&ProfilePoint>) = (None, None);
        let (mut lv, mut hv) = (0.0, 0.0);
        for p in &self.points {
            let Some(v) = p.value else { continue };
            if low.is_none() || v < lv { low = Some(p); lv = v; }
            if high.is_none() || v > hv { high = Some(p); hv = v; }
        }
        Some(ProfileExtremes { min: low?.clone(), max: high?.clone() })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Reason {
    #[serde(rename = "Низкий GC")] LowGc, #[serde(rename = "Высокий GC")] HighGc, #[serde(rename = "Низкая сложность")] LowComplexity,
    #[serde(rename = "Низкая Tm")] LowTm, #[serde(rename = "Высокая Tm")] HighTm,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ProfileRegion { pub reason: Reason, pub start: i64, pub end: i64, pub length: i64, pub windows: i64, pub extreme: f64, pub extreme_start: i64 }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProfileSummary { pub extremes: Vec<(ProfileKind, ProfileExtremes)>, pub regions: Vec<ProfileRegion> }

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ProfileSet { pub gc: SeqProfile, pub skew: SeqProfile, pub cumulative_skew: SeqProfile, pub complexity: SeqProfile, pub tm: SeqProfile, pub summary: ProfileSummary }

pub const MIN_TM_WINDOW: i64 = 8;
pub const MAX_COMPLEXITY_WORD: i64 = 6;

pub fn all(r: &SeqRecord, cfg: &ProfileSettings) -> ProfileSet {
    // The profiles are independent — they are built in parallel.
    let jobs: [u8; 4] = [0, 1, 2, 3];
    let mut out = crate::par::map(&jobs, |&j| match j {
        0 => { let (a, b) = composition(r, cfg); vec![a, b] }
        1 => vec![cumulative_skew(r, cfg)],
        2 => vec![complexity(r, cfg)],
        _ => vec![tm(r, cfg)],
    }).into_iter().flatten();
    let (gc, skew, walk, words, melting) = (out.next().unwrap(), out.next().unwrap(), out.next().unwrap(), out.next().unwrap(), out.next().unwrap());
    let summary = summary(&[gc.clone(), skew.clone(), walk.clone(), words.clone(), melting.clone()], cfg);
    ProfileSet { gc, skew, cumulative_skew: walk, complexity: words, tm: melting, summary }
}

pub fn gc(r: &SeqRecord, cfg: &ProfileSettings) -> SeqProfile { composition(r, cfg).0 }
pub fn gc_skew(r: &SeqRecord, cfg: &ProfileSettings) -> SeqProfile { composition(r, cfg).1 }

fn classes() -> &'static [u8; 256] {
    static T: std::sync::OnceLock<[u8; 256]> = std::sync::OnceLock::new();
    T.get_or_init(|| { let mut t = [6u8; 256]; for (i, &c) in b"ACGTSW".iter().enumerate() { t[c as usize] = i as u8; t[(c | 0x20) as usize] = i as u8; } t })
}

pub fn cumulative_skew(r: &SeqRecord, cfg: &ProfileSettings) -> SeqProfile {
    let n = r.length();
    let step = cfg.step.max(1).min(n.max(1));
    let t = classes();
    let mut points = vec![];
    let (mut sum, mut start) = (0.0, 0i64);
    while start < n {
        let end = (start + step).min(n);
        let (mut g, mut c) = (0i64, 0i64);
        for &b in &r.bases[start as usize..end as usize] { match t[b as usize] { 2 => g += 1, 1 => c += 1, _ => {} } }
        if g + c > 0 { sum += (g - c) as f64 / (g + c) as f64; }
        points.push(ProfilePoint { start, end, length: end - start, value: Some(sum) });
        start = end;
    }
    SeqProfile { kind: ProfileKind::CumulativeSkew, window: step.min(n), step, molecule_length: n, circular: r.circular, points }
}

#[derive(Clone, Copy)]
struct Layout { n: i64, window: i64, step: i64, count: i64, circular: bool }

fn layout(r: &SeqRecord, window: i64, step: i64) -> Layout {
    let n = r.length();
    if n <= 0 || window <= 0 { return Layout { n, window: 0, step: 1, count: 0, circular: r.circular }; }
    let w = window.min(n);
    let s = step.max(1).min(n);
    let count = if r.circular { (n - 1) / s + 1 } else { (n - w) / s + 1 };
    Layout { n, window: w, step: s, count, circular: r.circular }
}

fn point(start: i64, l: &Layout, value: Option<f64>) -> ProfilePoint { let e = start + l.window; ProfilePoint { start, end: if e > l.n { e - l.n } else { e }, length: l.window, value } }
fn profile(kind: ProfileKind, l: &Layout, points: Vec<ProfilePoint>) -> SeqProfile { SeqProfile { kind, window: l.window, step: l.step, molecule_length: l.n, circular: l.circular, points } }

/// A sliding window: `enter`/`leave` for positions and `emit` for the start of a finished window.
fn roll(l: &Layout, items: i64, modulus: i64, mut enter: impl FnMut(usize, bool), mut emit: impl FnMut(i64)) {
    if l.count <= 0 || items <= 0 || modulus <= 0 { return; }
    for p in 0..items { enter((p % modulus) as usize, true); }
    emit(0);
    let mut start = 0i64;
    for _ in 1..l.count {
        for d in 0..l.step {
            enter(((start + d) % modulus) as usize, false);
            enter(((start + items + d) % modulus) as usize, true);
        }
        start += l.step;
        emit(start);
    }
}

fn composition(r: &SeqRecord, cfg: &ProfileSettings) -> (SeqProfile, SeqProfile) {
    let l = layout(r, cfg.window.max(1), cfg.step);
    let t = classes();
    let mut counts = [0i64; 7];
    let need = cfg.min_determined * l.window as f64;
    let (mut gp, mut sp) = (Vec::with_capacity(l.count.max(0) as usize), Vec::with_capacity(l.count.max(0) as usize));
    let bases = &r.bases;
    let counts_ptr = std::cell::RefCell::new(&mut counts);
    roll(&l, l.window, l.n, |p, add| { let k = t[bases[p] as usize] as usize; if add { counts_ptr.borrow_mut()[k] += 1 } else { counts_ptr.borrow_mut()[k] -= 1 } }, |start| {
        let c = counts_ptr.borrow();
        let strong = c[1] + c[2] + c[4];
        let known = strong + c[0] + c[3] + c[5];
        let enough = known > 0 && known as f64 >= need;
        let (g, cc) = (c[2], c[1]);
        let (mut gv, mut sv) = (None, None);
        if enough { gv = Some(strong as f64 / known as f64 * 100.0); if g + cc > 0 { sv = Some((g - cc) as f64 / (g + cc) as f64); } }
        gp.push(point(start, &l, gv)); sp.push(point(start, &l, sv));
    });
    (profile(ProfileKind::Gc, &l, gp), profile(ProfileKind::Skew, &l, sp))
}

fn word_codes(bases: &[u8], k: usize, circular: bool) -> Vec<i32> {
    let n = bases.len();
    if n < k { return vec![]; }
    let mut out = vec![-1i32; if circular { n } else { n - k + 1 }];
    let t = classes();
    let mask = (1usize << (2 * k)) - 1;
    let (mut code, mut run) = (0usize, 0usize);
    let last = if circular { n + k - 1 } else { n };
    for i in 0..last {
        let c = t[bases[i % n] as usize] as usize;
        if c < 4 { code = ((code << 2) | c) & mask; run += 1; } else { code = 0; run = 0; }
        if run >= k { out[i + 1 - k] = code as i32; }
    }
    out
}

pub fn complexity(r: &SeqRecord, cfg: &ProfileSettings) -> SeqProfile {
    let k = cfg.complexity_word.clamp(1, MAX_COMPLEXITY_WORD) as usize;
    let l = layout(r, cfg.window.max(1), cfg.step);
    let per_window = l.window - k as i64 + 1;
    if l.count <= 0 || per_window < 2 { return profile(ProfileKind::Complexity, &l, vec![]); }
    let words = word_codes(&r.bases, k, l.circular);
    let mut ln_fact = vec![0.0f64; per_window as usize + 1];
    for i in 2..=per_window as usize { ln_fact[i] = ln_fact[i - 1] + (i as f64).ln(); }
    let ln_types = k as f64 * 4f64.ln();
    let need = 2f64.max(cfg.min_determined * per_window as f64);
    let state = std::cell::RefCell::new((vec![0usize; 1 << (2 * k)], 0usize, 0.0f64));
    let mut points = Vec::with_capacity(l.count as usize);
    roll(&l, per_window, words.len() as i64, |p, add| {
        let code = words[p];
        if code < 0 { return; }
        let mut st = state.borrow_mut();
        let c = st.0[code as usize];
        if add { st.2 += ln_fact[c + 1] - ln_fact[c]; st.0[code as usize] = c + 1; st.1 += 1; }
        else { st.2 += ln_fact[c - 1] - ln_fact[c]; st.0[code as usize] = c - 1; st.1 -= 1; }
    }, |start| {
        let st = state.borrow();
        let mut value = None;
        if st.1 as f64 >= need { value = Some(((ln_fact[st.1] - st.2) / (st.1 as f64 * ln_types)).clamp(0.0, 1.0)); }
        points.push(point(start, &l, value));
    });
    profile(ProfileKind::Complexity, &l, points)
}

pub fn max_complexity(window: i64, word: i64) -> f64 {
    let k = word.clamp(1, MAX_COMPLEXITY_WORD);
    let m = window - k + 1;
    if m < 2 { return 0.0; }
    let types = 1i64 << (2 * k);
    let (q, rest) = (m / types, m % types);
    let (mut ln, mut ln_q, mut ln_next) = (0.0, 0.0, 0.0);
    for i in 2..=m {
        ln += (i as f64).ln();
        if i == q { ln_q = ln; }
        if i == q + 1 { ln_next = ln; }
    }
    (ln - rest as f64 * ln_next - (types - rest) as f64 * ln_q) / (m as f64 * k as f64 * 4f64.ln())
}

pub fn tm_window(cfg: &ProfileSettings) -> i64 { cfg.tm_window.max(MIN_TM_WINDOW).min(thermo::MAX_NN_LENGTH as i64) }

pub fn tm(r: &SeqRecord, cfg: &ProfileSettings) -> SeqProfile {
    let w = tm_window(cfg);
    let n = r.length();
    if n < w { return SeqProfile { kind: ProfileKind::Tm, window: w, step: cfg.step.max(1).min(n.max(1)), molecule_length: n, circular: r.circular, points: vec![] }; }
    let l = layout(r, w, cfg.step);
    let t = classes();
    let bases = &r.bases;
    // The windows are independent: where a window holds only A, C, G, T, the Tm is computed for all windows in parallel.
    let starts: Vec<i64> = (0..l.count).map(|i| i * l.step).collect();
    let other = std::cell::Cell::new(0i64);
    let mut ok = Vec::with_capacity(l.count as usize);
    roll(&l, l.window, l.n, |p, add| { if t[bases[p] as usize] > 3 { other.set(other.get() + if add { 1 } else { -1 }); } }, |_| ok.push(other.get() == 0));
    let values = crate::par::map(&starts, |&s| {
        if !ok[(s / l.step) as usize] { return None; }
        let (a, e) = (s as usize, (s + l.window) as usize);
        // A window inside the molecule is read in place; a copy is needed only for a window across the start of the circle.
        let tm = if e <= bases.len() { thermo::tm(&bases[a..e], &cfg.tm) }
            else { thermo::tm(&[&bases[a..], &bases[..e - bases.len()]].concat(), &cfg.tm) };
        tm.filter(|x| x.is_finite())
    });
    profile(ProfileKind::Tm, &l, starts.iter().zip(values).map(|(&s, v)| point(s, &l, v)).collect())
}

pub fn summary(profiles: &[SeqProfile], cfg: &ProfileSettings) -> ProfileSummary {
    let mut extremes: Vec<(ProfileKind, ProfileExtremes)> = vec![];
    let (mut low, mut high, mut simple, mut cold, mut hot) = (vec![], vec![], vec![], vec![], vec![]);
    for p in profiles {
        if let Some(e) = p.extremes() { if let Some(x) = extremes.iter_mut().find(|x| x.0 == p.kind) { x.1 = e; } else { extremes.push((p.kind, e)); } }
        match p.kind {
            ProfileKind::Gc => { low.extend(regions(p, Reason::LowGc, true, |v| v < cfg.gc_low)); high.extend(regions(p, Reason::HighGc, false, |v| v > cfg.gc_high)); }
            ProfileKind::Complexity => { let limit = cfg.complexity_low * max_complexity(p.window, cfg.complexity_word); simple.extend(regions(p, Reason::LowComplexity, true, |v| v < limit)); }
            ProfileKind::Tm => { cold.extend(regions(p, Reason::LowTm, true, |v| v < cfg.tm_low)); hot.extend(regions(p, Reason::HighTm, false, |v| v > cfg.tm_high)); }
            _ => {}
        }
    }
    extremes.sort_by_key(|x| x.0);
    ProfileSummary { extremes, regions: [low, high, simple, cold, hot].concat() }
}

fn regions(p: &SeqProfile, reason: Reason, lowest: bool, hit: impl Fn(f64) -> bool) -> Vec<ProfileRegion> {
    let (pts, n) = (&p.points, p.molecule_length);
    let m = pts.len();
    if m == 0 { return vec![]; }
    let merge = p.step <= p.window;
    let ok = |i: usize| pts[i].value.map_or(false, |v| hit(v));
    let mut series: Vec<(usize, usize)> = vec![];
    let mut i = 0;
    while i < m {
        if !ok(i) { i += 1; continue; }
        let mut j = i;
        if merge { while j + 1 < m && ok(j + 1) { j += 1; } }
        series.push((i, j));
        i = j + 1;
    }
    if p.circular && merge && series.len() >= 2 && series[0].0 == 0 && series[series.len() - 1].1 == m - 1 {
        let last = series.len() - 1;
        series[last] = (series[last].0, series[0].1);
        series.remove(0);
    }
    series.into_iter().map(|(first, last)| {
        let wrapped = first > last;
        let indices: Vec<usize> = if wrapped { (first..m).chain(0..=last).collect() } else { (first..=last).collect() };
        let (mut extreme, mut extreme_start, mut found) = (0.0, pts[first].start, false);
        for &k in &indices {
            let Some(v) = pts[k].value else { continue };
            if !found || (if lowest { v < extreme } else { v > extreme }) { extreme = v; extreme_start = pts[k].start; found = true; }
        }
        let a = pts[first].start;
        let mut span = pts[last].start - a;
        if wrapped { span += n; }
        let length = (span + p.window).min(n);
        let e = a + length;
        ProfileRegion { reason, start: a, end: if e > n { e - n } else { e }, length, windows: indices.len() as i64, extreme, extreme_start }
    }).collect()
}
