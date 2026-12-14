//! String helpers: trimming, case conversion, splitting without empty parts.

/// Whitespace: spaces (Zs) and the tab, without line breaks.
pub fn is_ws(c: char) -> bool {
    c == ' ' || c == '\t' || (c.is_whitespace() && !matches!(c, '\n' | '\r' | '\u{0b}' | '\u{0c}' | '\u{85}' | '\u{2028}' | '\u{2029}'))
}

/// CharacterSet.whitespacesAndNewlines.
pub fn is_ws_nl(c: char) -> bool { c.is_whitespace() }

pub fn trim_ws(s: &str) -> &str { s.trim_matches(is_ws) }
pub fn trim_ws_nl(s: &str) -> &str { s.trim_matches(is_ws_nl) }

pub fn upper(s: &str) -> String { s.to_uppercase() }
pub fn lower(s: &str) -> String { s.to_lowercase() }

/// Split on a separator: empty parts are discarded.
pub fn split_nonempty(s: &str, sep: char) -> Vec<&str> { s.split(sep).filter(|p| !p.is_empty()).collect() }

/// The number of characters (for ASCII this matches the number of user-perceived characters).
pub fn char_count(s: &str) -> usize { s.chars().count() }

/// The first n characters.
pub fn prefix(s: &str, n: usize) -> &str {
    match s.char_indices().nth(n) { Some((i, _)) => &s[..i], None => s }
}

/// Everything but the first n characters.
pub fn drop_first(s: &str, n: usize) -> &str {
    match s.char_indices().nth(n) { Some((i, _)) => &s[i..], None => "" }
}

/// Pads with spaces or truncates to n characters.
pub fn pad(s: &str, n: usize) -> String {
    let c = char_count(s);
    if c >= n { prefix(s, n).to_string() } else { let mut t = s.to_string(); t.extend(std::iter::repeat(' ').take(n - c)); t }
}

pub fn left_pad(s: &str, n: usize) -> String {
    let c = char_count(s);
    if c >= n { s.to_string() } else { " ".repeat(n - c) + s }
}

/// Parsing a floating-point number: decimal notation, an exponent is allowed, as are inf/nan; whitespace is not allowed.
pub fn parse_f64(s: &str) -> Option<f64> {
    if s.is_empty() || s.starts_with('+') && s.len() == 1 { return None; }
    let t = s;
    if t.chars().any(|c| c.is_whitespace()) { return None; }
    match t.to_ascii_lowercase().as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => return Some(f64::INFINITY),
        "-inf" | "-infinity" => return Some(f64::NEG_INFINITY),
        "nan" | "+nan" | "-nan" => return Some(f64::NAN),
        _ => {}
    }
    if t.starts_with("0x") || t.starts_with("-0x") || t.starts_with("+0x") { return None; }
    t.parse::<f64>().ok()
}

/// Parsing an integer: an optional sign and ASCII decimal digits.
pub fn parse_int(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    if b.is_empty() { return None; }
    let digits = if b[0] == b'+' || b[0] == b'-' { &b[1..] } else { b };
    if digits.is_empty() || !digits.iter().all(|c| c.is_ascii_digit()) { return None; }
    s.parse::<i64>().ok()
}
