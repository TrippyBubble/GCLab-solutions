//! Number formatting: a point as the separator, no grouping, trailing zeros dropped.

use std::sync::RwLock;

static GROUPING: RwLock<String> = RwLock::new(String::new());

/// The digit-group separator used by `plural` (as formatted for the current locale); the application supplies it.
pub fn set_grouping_separator(s: &str) { if let Ok(mut g) = GROUPING.write() { *g = s.to_string(); } }

/// An integer with a digit-group separator every three digits.
pub fn grouped(n: i64) -> String {
    let sep = GROUPING.read().map(|g| if g.is_empty() { ",".to_string() } else { g.clone() }).unwrap_or_else(|_| ",".into());
    let digits = n.unsigned_abs().to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 { out.push_str(&sep); }
        out.push(c);
    }
    if n < 0 { format!("-{out}") } else { out }
}

/// A number with its noun in the English singular or plural: plural(1, "read", "reads", "reads") → "1 read",
/// 3 → "3 reads". `few` is kept so that callers written for languages with three forms still compile; English uses
/// `one` for exactly one and `many` otherwise.
pub fn plural(n: i64, one: &str, few: &str, many: &str) -> String {
    let _ = few;
    let word = if n.abs() == 1 { one } else { many };
    format!("{} {}", grouped(n), word)
}

/// A number with at most `digits` digits after the point, without trailing zeros.
pub fn format(v: f64, digits: i64) -> String {
    if !v.is_finite() {
        return if v.is_nan() { "nan".into() } else if v > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let d = digits.clamp(0, 15) as i32;
    let scaled = v.abs() * 10f64.powi(d);
    if scaled < 9e15 && scaled - scaled.floor() != 0.5 {
        let mut n = scaled.round() as u64;
        if n == 0 { return "0".into(); }
        let mut buf: Vec<u8> = Vec::with_capacity(24);
        let (mut frac, mut started) = (d, false);
        while frac > 0 {
            let digit = (n % 10) as u8; n /= 10; frac -= 1;
            if digit != 0 || started { buf.push(b'0' + digit); started = true; }
        }
        if started { buf.push(b'.'); }
        if n == 0 { buf.push(b'0'); }
        while n > 0 { buf.push(b'0' + (n % 10) as u8); n /= 10; }
        if v < 0.0 { buf.push(b'-'); }
        buf.reverse();
        return String::from_utf8(buf).unwrap();
    }
    let mut s = format!("{:.*}", d as usize, v);
    if s.contains('.') {
        while s.ends_with('0') { s.pop(); }
        if s.ends_with('.') { s.pop(); }
    }
    if s == "-0" { "0".into() } else { s }
}

pub fn parse(s: &str) -> Option<f64> {
    let t = crate::text::trim_ws(s).replace(',', ".").replace('−', "-");
    if t.is_empty() { None } else { crate::text::parse_f64(&t) }
}
