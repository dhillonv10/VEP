//! Minimal JSON value with Perl-compatible `numberify` and number
//! formatting (Bio::EnsEMBL::VEP::Utils::numberify + JSON::XS).

use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq)]
pub enum J {
    Null,
    S(String),
    /// A number already in its Perl string form.
    N(String),
    A(Vec<J>),
    O(BTreeMap<String, J>),
    /// Pre-encoded JSON.
    Raw(String),
}

/// Scalar::Util::looks_like_number
pub fn looks_like_number(s: &str) -> bool {
    let t = s.trim_start_matches([' ', '\t', '\n', '\r', '\x0c']);
    let t = t.trim_end_matches([' ', '\t', '\n', '\r', '\x0c']);
    if t.is_empty() {
        return false;
    }
    let b = t.as_bytes();
    let mut i = 0;
    if b[0] == b'+' || b[0] == b'-' {
        i = 1;
    }
    let rest = &t[i..];
    let lr = rest.to_ascii_lowercase();
    if lr == "inf" || lr == "infinity" || lr == "nan" {
        return true;
    }
    let mut digits = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
        digits += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return false;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let save = i;
        i += 1;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        let ds = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == ds {
            i = save;
            return i == b.len() && false;
        }
    }
    i == b.len()
}

/// Perl's `%.15g` stringification of an NV.
pub fn fmt_g15(f: f64) -> String {
    if f == 0.0 {
        return "0".into();
    }
    if !f.is_finite() {
        return if f.is_nan() { "NaN".into() } else if f > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    let e = f.abs().log10().floor() as i32;
    if e < -4 || e >= 15 {
        let s = format!("{:.14e}", f);
        let (m, ex) = s.split_once('e').unwrap();
        let m = if m.contains('.') { m.trim_end_matches('0').trim_end_matches('.') } else { m };
        let exn: i32 = ex.parse().unwrap();
        format!("{}e{}{:02}", m, if exn < 0 { '-' } else { '+' }, exn.abs())
    } else {
        let prec = (14 - e).max(0) as usize;
        let s = format!("{:.*}", prec, f);
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    }
}

/// `$x + 0` for a string that looks like a number, as Perl prints it.
pub fn perl_numify(s: &str) -> String {
    let t = s.trim_matches([' ', '\t', '\n', '\r', '\x0c']);
    let lt = t.trim_start_matches(['+', '-']).to_ascii_lowercase();
    if lt.starts_with("inf") || lt == "nan" {
        let neg = t.starts_with('-');
        return if lt == "nan" { "NaN".into() } else if neg { "-Inf".into() } else { "Inf".into() };
    }
    let is_int = !t.contains(['.', 'e', 'E']);
    if is_int {
        if let Ok(v) = t.parse::<i64>() {
            return v.to_string();
        }
        if let Ok(v) = t.trim_start_matches('+').parse::<u64>() {
            return v.to_string();
        }
    }
    let f: f64 = t.parse().unwrap_or(0.0);
    if f.fract() == 0.0 && f.abs() < 1e15 {
        return format!("{}", f as i64);
    }
    fmt_g15(f)
}

impl J {
    /// Utils::numberify, with keys exempt at hash level.
    pub fn numberify(&mut self, exempt: &[&str]) {
        match self {
            J::O(m) => {
                for (k, v) in m.iter_mut() {
                    match v {
                        J::O(_) | J::A(_) => v.numberify(exempt),
                        J::S(s) if !exempt.contains(&k.as_str()) && looks_like_number(s) => {
                            *v = J::N(perl_numify(s));
                        }
                        _ => {}
                    }
                }
            }
            J::A(a) => {
                for v in a.iter_mut() {
                    match v {
                        J::O(_) | J::A(_) => v.numberify(exempt),
                        J::S(s) if looks_like_number(s) => {
                            *v = J::N(perl_numify(s));
                        }
                        _ => {}
                    }
                }
            }
            _ => {}
        }
    }

    pub fn encode(&self, out: &mut String) {
        match self {
            J::Null => out.push_str("null"),
            J::N(n) => out.push_str(n),
            J::Raw(r) => out.push_str(r),
            J::S(s) => encode_str(s, out),
            J::A(a) => {
                out.push('[');
                for (i, v) in a.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    v.encode(out);
                }
                out.push(']');
            }
            J::O(m) => {
                out.push('{');
                for (i, (k, v)) in m.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    encode_str(k, out);
                    out.push(':');
                    v.encode(out);
                }
                out.push('}');
            }
        }
    }

    pub fn to_string(&self) -> String {
        let mut s = String::new();
        self.encode(&mut s);
        s
    }
}

pub fn encode_str(s: &str, out: &mut String) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\x08' => out.push_str("\\b"),
            '\x0c' => out.push_str("\\f"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
}

/// A small JSON parser (used by tests and by the parity comparer).
pub fn parse(s: &str) -> Result<J, String> {
    let b = s.as_bytes();
    let mut i = 0;
    let v = parse_val(b, &mut i)?;
    skip_ws(b, &mut i);
    if i != b.len() {
        return Err(format!("trailing data at {i}"));
    }
    Ok(v)
}

fn skip_ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && b[*i].is_ascii_whitespace() {
        *i += 1;
    }
}

fn parse_val(b: &[u8], i: &mut usize) -> Result<J, String> {
    skip_ws(b, i);
    if *i >= b.len() {
        return Err("eof".into());
    }
    match b[*i] {
        b'{' => {
            *i += 1;
            let mut m = BTreeMap::new();
            skip_ws(b, i);
            if b.get(*i) == Some(&b'}') {
                *i += 1;
                return Ok(J::O(m));
            }
            loop {
                skip_ws(b, i);
                let k = match parse_val(b, i)? {
                    J::S(s) => s,
                    _ => return Err("bad key".into()),
                };
                skip_ws(b, i);
                if b.get(*i) != Some(&b':') {
                    return Err("expected :".into());
                }
                *i += 1;
                let v = parse_val(b, i)?;
                m.insert(k, v);
                skip_ws(b, i);
                match b.get(*i) {
                    Some(b',') => *i += 1,
                    Some(b'}') => {
                        *i += 1;
                        return Ok(J::O(m));
                    }
                    _ => return Err("expected , or }".into()),
                }
            }
        }
        b'[' => {
            *i += 1;
            let mut a = Vec::new();
            skip_ws(b, i);
            if b.get(*i) == Some(&b']') {
                *i += 1;
                return Ok(J::A(a));
            }
            loop {
                a.push(parse_val(b, i)?);
                skip_ws(b, i);
                match b.get(*i) {
                    Some(b',') => *i += 1,
                    Some(b']') => {
                        *i += 1;
                        return Ok(J::A(a));
                    }
                    _ => return Err("expected , or ]".into()),
                }
            }
        }
        b'"' => {
            *i += 1;
            let mut s = String::new();
            while *i < b.len() && b[*i] != b'"' {
                if b[*i] == b'\\' {
                    *i += 1;
                    match b.get(*i) {
                        Some(b'n') => s.push('\n'),
                        Some(b't') => s.push('\t'),
                        Some(b'r') => s.push('\r'),
                        Some(b'b') => s.push('\x08'),
                        Some(b'f') => s.push('\x0c'),
                        Some(b'u') => {
                            let h = std::str::from_utf8(&b[*i + 1..*i + 5]).map_err(|e| e.to_string())?;
                            let c = u32::from_str_radix(h, 16).map_err(|e| e.to_string())?;
                            s.push(char::from_u32(c).unwrap_or('?'));
                            *i += 4;
                        }
                        Some(&c) => s.push(c as char),
                        None => return Err("eof in string".into()),
                    }
                    *i += 1;
                } else {
                    let st = *i;
                    while *i < b.len() && b[*i] != b'"' && b[*i] != b'\\' {
                        *i += 1;
                    }
                    s.push_str(std::str::from_utf8(&b[st..*i]).map_err(|e| e.to_string())?);
                }
            }
            *i += 1;
            Ok(J::S(s))
        }
        b'n' => {
            *i += 4;
            Ok(J::Null)
        }
        b't' => {
            *i += 4;
            Ok(J::N("true".into()))
        }
        b'f' => {
            *i += 5;
            Ok(J::N("false".into()))
        }
        _ => {
            let st = *i;
            while *i < b.len() && (b[*i].is_ascii_digit() || b"+-.eE".contains(&b[*i])) {
                *i += 1;
            }
            Ok(J::N(String::from_utf8_lossy(&b[st..*i]).into_owned()))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert!(looks_like_number("12"));
        assert!(looks_like_number(" 1.5e3"));
        assert!(looks_like_number("-.5"));
        assert!(!looks_like_number("1/2"));
        assert!(!looks_like_number("rs12"));
        assert!(!looks_like_number("1e"));
        assert_eq!(perl_numify("007"), "7");
        assert_eq!(perl_numify("0.50"), "0.5");
        assert_eq!(perl_numify("1e3"), "1000");
        assert_eq!(perl_numify("1.0"), "1");
        assert_eq!(fmt_g15(0.1 + 0.2), "0.3");
        assert_eq!(fmt_g15(1e20), "1e+20");
        assert_eq!(fmt_g15(0.000012), "1.2e-05");
    }

    #[test]
    fn roundtrip() {
        let j = parse("{\"a\":[1,\"x\"],\"b\":null}").unwrap();
        assert_eq!(j.to_string(), "{\"a\":[1,\"x\"],\"b\":null}");
    }
}
