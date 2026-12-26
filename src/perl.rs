//! Small emulations of Perl semantics that VEP's behaviour depends on.

/// Perl's numeric value of a string: leading whitespace, an optional sign,
/// a decimal number with optional exponent, or Inf/NaN; anything else
/// (after the longest such prefix) is ignored, and no number at all is 0.
pub fn num(s: &str) -> f64 {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let neg = i > 0 && b[0] == b'-';
    let rest = &t[i..];
    let lower = rest.to_ascii_lowercase();
    if lower.starts_with("inf") {
        return if neg { f64::NEG_INFINITY } else { f64::INFINITY };
    }
    if lower.starts_with("nan") {
        return f64::NAN;
    }
    let digits_start = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut had = i > digits_start;
    if i < b.len() && b[i] == b'.' {
        let j = i + 1;
        let mut k = j;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k > j || had {
            had = had || k > j;
            i = k;
        }
    }
    if !had {
        return 0.0;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut k = i + 1;
        if k < b.len() && (b[k] == b'+' || b[k] == b'-') {
            k += 1;
        }
        let ds = k;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k > ds {
            i = k;
        }
    }
    t[..i].parse::<f64>().unwrap_or(0.0)
}

/// Perl truthiness of an optional string: undef, "" and "0" are false.
pub fn truthy(s: Option<&str>) -> bool {
    matches!(s, Some(v) if !v.is_empty() && v != "0")
}

/// Perl's `split /$d/, $s`: trailing empty fields are removed.
pub fn split_drop_trailing<'a>(s: &'a str, d: char) -> Vec<&'a str> {
    let mut v: Vec<&str> = s.split(d).collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert_eq!(num("12abc"), 12.0);
        assert_eq!(num(" -.5"), -0.5);
        assert_eq!(num("1e3x"), 1000.0);
        assert_eq!(num("1e"), 1.0);
        assert_eq!(num("abc"), 0.0);
        assert_eq!(num("0.05"), 0.05);
        assert_eq!(num("5."), 5.0);
        assert!(num("Inf") > 1e300);
    }
}

/// Perl's default stringification of a floating point number (`%.15g`).
pub fn fmt_num(f: f64) -> String {
    if f.is_nan() {
        return "NaN".into();
    }
    if f.is_infinite() {
        return if f > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    if f == f.trunc() && f.abs() < 1e15 {
        return format!("{}", f as i64);
    }
    // %.15g
    let e = f.abs().log10().floor() as i32;
    if !(-5..15).contains(&e) {
        let s = format!("{:.14e}", f);
        let (m, ex) = s.split_once('e').unwrap();
        let m = if m.contains('.') { m.trim_end_matches('0').trim_end_matches('.') } else { m };
        let ex: i32 = ex.parse().unwrap();
        format!("{m}e{}{:02}", if ex < 0 { '-' } else { '+' }, ex.abs())
    } else {
        let s = format!("{:.*}", (14 - e).max(0) as usize, f);
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s }
    }
}

/// C's `%.<p>g` (as Perl's sprintf).
pub fn sprintf_g(f: f64, p: usize) -> String {
    if f.is_nan() {
        return "NaN".into();
    }
    if f.is_infinite() {
        return if f > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    let p = p.max(1);
    if f == 0.0 {
        return if f.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    let s = format!("{:.*e}", p - 1, f);
    let (m, ex) = s.split_once('e').unwrap();
    let x: i32 = ex.parse().unwrap();
    let strip = |s: &str| if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() };
    if x < -4 || x >= p as i32 {
        format!("{}e{}{:02}", strip(m), if x < 0 { '-' } else { '+' }, x.abs())
    } else {
        strip(&format!("{:.*}", (p as i32 - 1 - x).max(0) as usize, f))
    }
}

/// C's `%.<p>f`.
pub fn sprintf_f(f: f64, p: usize) -> String {
    format!("{:.*}", p, f)
}

/// Perl's looks_like_number (Scalar::Util).
pub fn looks_like_number(s: &str) -> bool {
    crate::json::looks_like_number(s)
}

/// Perl's `$!` text for an I/O error ("No such file or directory").
pub fn errno_text(e: &std::io::Error) -> String {
    let s = e.to_string();
    match s.rfind(" (os error ") {
        Some(i) => s[..i].to_string(),
        None => s,
    }
}
