//! Sequence utilities: reverse complement, codon tables and translation.
//!
//! Translation reproduces BioPerl's `Bio::Tools::CodonTable::translate`
//! semantics, which VEP relies on: trailing partial codons are ignored,
//! IUPAC-ambiguous codons resolve to an amino acid when every expansion
//! agrees (B for D/N, Z for E/Q, otherwise X).

pub fn revcomp(s: &str) -> String {
    s.bytes().rev().map(|b| comp(b) as char).collect()
}

pub fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A',
        b'a' => b't', b'c' => b'g', b'g' => b'c', b't' => b'a',
        b'R' => b'Y', b'Y' => b'R', b'K' => b'M', b'M' => b'K',
        b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
        b'r' => b'y', b'y' => b'r', b'k' => b'm', b'm' => b'k',
        b'b' => b'v', b'v' => b'b', b'd' => b'h', b'h' => b'd',
        other => other,
    }
}

/// NCBI translation tables, codon index = 16*b1 + 4*b2 + b3 with T=0,C=1,A=2,G=3.
/// Bio::Tools::CodonTable @TABLES and @STARTS, by NCBI table id (unused ids empty).
const TABLES: [&[u8]; 32] = [
    b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"",
    b"",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    b"",
    b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"",
    b"",
    b"",
    b"",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYQQCCWWLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYQQCCWWLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYYYCC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYEECC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    b"FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
];
const STARTS: [&[u8]; 32] = [
    b"----------**--*--------------------M----------------------------",
    b"---M------**--*----M---------------M----------------------------",
    b"----------**--------------------MMMM----------**---M------------",
    b"----------**----------------------MM----------------------------",
    b"--MM------**-------M------------MMMM---------------M------------",
    b"---M------**--------------------MMMM---------------M------------",
    b"--------------*--------------------M----------------------------",
    b"",
    b"",
    b"----------**-----------------------M---------------M------------",
    b"----------**-----------------------M----------------------------",
    b"---M------**--*----M------------MMMM---------------M------------",
    b"----------**--*----M---------------M----------------------------",
    b"---M------**----------------------MM---------------M------------",
    b"-----------*-----------------------M----------------------------",
    b"",
    b"----------*---*--------------------M----------------------------",
    b"",
    b"",
    b"",
    b"",
    b"----------**-----------------------M---------------M------------",
    b"------*---*---*--------------------M----------------------------",
    b"--*-------**--*-----------------M--M---------------M------------",
    b"---M------**-------M---------------M---------------M------------",
    b"---M------**-----------------------M---------------M------------",
    b"----------**--*----M---------------M----------------------------",
    b"--------------*--------------------M----------------------------",
    b"----------**--*--------------------M----------------------------",
    b"--------------*--------------------M----------------------------",
    b"--------------*--------------------M----------------------------",
    b"----------**-----------------------M----------------------------",
];

/// BioPerl falls back to the standard table for ids it does not know.
fn table_id(id: u8) -> usize {
    let i = id as usize;
    if i < TABLES.len() && TABLES[i].len() == 64 { i } else { 1 }
}

fn table(id: u8) -> &'static [u8] {
    TABLES[table_id(id)]
}

fn starts(id: u8) -> &'static [u8] {
    STARTS[table_id(id)]
}

fn base_idx(b: u8) -> Option<usize> {
    match b.to_ascii_lowercase() {
        b't' | b'u' => Some(0),
        b'c' => Some(1),
        b'a' => Some(2),
        b'g' => Some(3),
        _ => None,
    }
}

fn expand(b: u8) -> &'static [usize] {
    match b.to_ascii_lowercase() {
        b't' | b'u' => &[0],
        b'c' => &[1],
        b'a' => &[2],
        b'g' => &[3],
        b'r' => &[2, 3],
        b'y' => &[1, 0],
        b'k' => &[3, 0],
        b'm' => &[2, 1],
        b's' => &[1, 3],
        b'w' => &[2, 0],
        b'b' => &[1, 3, 0],
        b'd' => &[2, 3, 0],
        b'h' => &[2, 1, 0],
        b'v' => &[2, 1, 3],
        b'n' | b'x' => &[0, 1, 2, 3],
        _ => &[],
    }
}

fn codon_aas(id: u8, c: &[u8]) -> Vec<u8> {
    let t = table(id);
    let mut out = Vec::new();
    for &a in expand(c[0]) {
        for &b in expand(c[1]) {
            for &d in expand(c[2]) {
                let aa = t[16 * a + 4 * b + d];
                if !out.contains(&aa) {
                    out.push(aa);
                }
            }
        }
    }
    out
}

pub fn translate_codon(id: u8, c: &[u8]) -> u8 {
    if c == b"---" {
        return b'-';
    }
    if let (Some(a), Some(b), Some(d)) = (base_idx(c[0]), base_idx(c[1]), base_idx(c[2])) {
        return table(id)[16 * a + 4 * b + d];
    }
    let aas = codon_aas(id, c);
    match aas.len() {
        1 => aas[0],
        2 if aas.contains(&b'D') && aas.contains(&b'N') => b'B',
        2 if aas.contains(&b'E') && aas.contains(&b'Q') => b'Z',
        _ => b'X',
    }
}

/// BioPerl translate: complete codons only.
pub fn translate(id: u8, seq: &str) -> String {
    let b = seq.as_bytes();
    let mut out = String::with_capacity(b.len() / 3);
    let mut i = 0;
    while i + 3 <= b.len() {
        out.push(translate_codon(id, &b[i..i + 3]) as char);
        i += 3;
    }
    out
}

pub fn is_ter_codon(id: u8, c: &str) -> bool {
    let c = c.as_bytes();
    c.len() == 3 && codon_aas(id, c).contains(&b'*')
}

pub fn is_start_codon(id: u8, c: &str) -> bool {
    let c = c.as_bytes();
    if c.len() != 3 {
        return false;
    }
    let starts = starts(id);
    for &a in expand(c[0]) {
        for &b in expand(c[1]) {
            for &d in expand(c[2]) {
                if starts[16 * a + 4 * b + d] == b'M' {
                    return true;
                }
            }
        }
    }
    false
}

/// Ensembl `Transcript::translate`: drop partial codon, translate, chop a
/// terminal stop and force an initial M when the first codon is a start codon.
pub fn translate_transcript(id: u8, mrna: &str) -> Option<String> {
    let delta = mrna.len() % 3;
    let mrna = &mrna[..mrna.len() - delta];
    if mrna.is_empty() {
        return None;
    }
    let mut p = translate(id, mrna);
    if is_ter_codon(id, &mrna[mrna.len() - 3..]) {
        p.pop();
    }
    if !p.starts_with('M') && is_start_codon(id, &mrna[..3]) {
        p.replace_range(0..1, "M");
    }
    Some(p)
}

pub fn three_letter(aa: char) -> &'static str {
    match aa.to_ascii_uppercase() {
        'A' => "Ala", 'B' => "Asx", 'C' => "Cys", 'D' => "Asp", 'E' => "Glu",
        'F' => "Phe", 'G' => "Gly", 'H' => "His", 'I' => "Ile", 'J' => "Xle",
        'K' => "Lys", 'L' => "Leu", 'M' => "Met", 'N' => "Asn", 'O' => "Pyl",
        'P' => "Pro", 'Q' => "Gln", 'R' => "Arg", 'S' => "Ser", 'T' => "Thr",
        'U' => "Sec", 'V' => "Val", 'W' => "Trp", 'Y' => "Tyr", 'Z' => "Glx",
        '*' => "Ter",
        _ => "Xaa",
    }
}

/// BioPerl `Bio::SeqUtils->seq3`.
pub fn seq3(s: &str) -> String {
    s.chars().map(three_letter).collect()
}

pub fn is_all_nucleotides(s: &str) -> bool {
    !s.is_empty()
        && s.bytes().all(|b| b"ACGTUMRWSYKVHDBXNacgtumrwsykvhdbxn-.".contains(&b))
}

pub fn is_unambiguous_dna(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b"ACGTUacgtu-".contains(&b))
}

/// Perl `substr($s, $off, $len)` as an rvalue. Returns None where Perl
/// would return undef (offset outside the string).
pub fn psubstr(s: &str, off: i64, len: Option<i64>) -> Option<&str> {
    let n = s.len() as i64;
    let start = if off < 0 { n + off } else { off };
    if start < 0 || start > n {
        return None;
    }
    let end = match len {
        None => n,
        Some(l) if l < 0 => (n + l).max(start),
        Some(l) => (start + l).min(n),
    };
    Some(&s[start as usize..end.max(start) as usize])
}

/// Perl lvalue `substr($s, $off, $len) = $rep`. None where Perl would die.
pub fn psubstr_replace(s: &str, off: i64, len: i64, rep: &str) -> Option<String> {
    let n = s.len() as i64;
    let start = if off < 0 { n + off } else { off };
    if start < 0 || start > n {
        return None;
    }
    let end = if len < 0 { (n + len).max(start) } else { (start + len).min(n) };
    let mut out = String::with_capacity(s.len() + rep.len());
    out.push_str(&s[..start as usize]);
    out.push_str(rep);
    out.push_str(&s[end as usize..]);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translation_rules() {
        assert_eq!(translate(1, "ATGGCNTAAGC"), "MA*");
        assert_eq!(translate(1, "GAY"), "D");
        assert_eq!(translate(1, "RAY"), "B");
        assert_eq!(translate(1, "NNN"), "X");
        assert_eq!(translate(2, "AGATGA"), "*W");
        assert_eq!(translate_transcript(1, "CTGAAATAG").unwrap(), "MK");
        assert_eq!(seq3("MK*X"), "MetLysTerXaa");
    }

    #[test]
    fn perl_substr() {
        assert_eq!(psubstr("ABCDE", 1, Some(2)), Some("BC"));
        assert_eq!(psubstr("ABCDE", 5, Some(2)), Some(""));
        assert_eq!(psubstr("ABCDE", 6, Some(2)), None);
        assert_eq!(psubstr("ABCDE", -2, None), Some("DE"));
        assert_eq!(psubstr_replace("ABCDE", 2, 0, "XX").unwrap(), "ABXXCDE");
        assert_eq!(psubstr_replace("ABCDE", 1, 2, "").unwrap(), "ADE");
    }
}

/// Bio::Tools::CodonTable::revtranslate for a one-letter amino acid (or
/// a three-letter code): the codons coding it, lower case, in the
/// table's TCAG order.
pub fn revtranslate(id: u8, aa: &str) -> Vec<String> {
    let mut v = aa.to_string();
    if v.chars().count() == 3 {
        let l = v.to_ascii_lowercase();
        let t: String = l[..1].to_ascii_uppercase() + &l[1..];
        let Some(one) = (1..=26u8).map(|i| (b'A' + i - 1) as char).chain(['*']).find(|&c| three_letter(c) == t) else { return vec![] };
        v = one.to_string();
    }
    if v.chars().count() != 1 {
        return vec![];
    }
    let c = v.chars().next().unwrap();
    if !(c.is_ascii_uppercase() || c == '*') {
        return vec![];
    }
    let aas: Vec<u8> = match c {
        'B' => vec![b'D', b'N'],
        'J' => vec![b'I', b'L'],
        'Z' => vec![b'E', b'Q'],
        x => vec![x as u8],
    };
    let t = table(id);
    let nucs = [b't', b'c', b'a', b'g'];
    let mut out = Vec::new();
    for a in aas {
        for (i, &x) in t.iter().enumerate() {
            if x == a {
                out.push(String::from_utf8(vec![nucs[i / 16], nucs[(i / 4) % 4], nucs[i % 4]]).unwrap());
            }
        }
    }
    out
}
