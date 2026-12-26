//! VariationFeature-level helpers: ambiguity codes, HGVS genomic (g.)
//! notation, SPDI, GA4GH VRS and the VCF record conversion
//! (Bio::EnsEMBL::Variation::VariationFeature and Utils::Sequence).

use crate::effects::Notation;
use crate::fasta::subseq;
use crate::hgvs::variant_notation_display;
use crate::seq::{psubstr, revcomp};
use crate::variant::{trim_sequences, Vf};
use std::collections::BTreeSet;
use std::collections::HashMap;

/// Utils::Sequence::ambiguity_code
pub fn ambiguity_code(alleles: &str) -> Option<String> {
    let mut set: BTreeSet<String> = BTreeSet::new();
    for a in alleles.split(['|', '/', '\\']) {
        if a == "N" {
            for b in ["A", "C", "G", "T"] {
                set.insert(b.into());
            }
        } else {
            set.insert(a.to_string());
        }
    }
    let k: String = set.into_iter().collect::<Vec<_>>().join("").to_uppercase();
    let v = match k.as_str() {
        "AC" => "M",
        "ACG" => "V",
        "ACGT" => "N",
        "ACT" => "H",
        "AG" => "R",
        "AGT" => "D",
        "AT" => "W",
        "CG" => "S",
        "CGT" => "B",
        "CT" => "Y",
        "GT" => "K",
        "C" => "C",
        "A" => "A",
        "T" => "T",
        "G" => "G",
        "-" => "-",
        _ => return None,
    };
    Some(v.to_string())
}

/// VariationFeature::ambig_code (allele string on the VF strand).
pub fn ambig_code(vf: &Vf) -> Option<String> {
    ambiguity_code(&vf.allele_string)
}

/// Bio::EnsEMBL::Variation::Utils::Sequence::get_3prime_seq_offset
pub fn get_3prime_seq_offset(seq: &str, post: &str) -> (String, i64) {
    let mut s: Vec<u8> = seq.as_bytes().to_vec();
    let p = post.as_bytes();
    let mut off = 0;
    let check = p.len() as i64 - s.len() as i64;
    let mut n = 0i64;
    while n <= check {
        let a = s.first().copied();
        let r = p.get(n as usize).copied();
        if a != r || a.is_none() {
            break;
        }
        off += 1;
        s.remove(0);
        s.push(r.unwrap());
        n += 1;
    }
    (String::from_utf8_lossy(&s).into_owned(), off)
}

/// VariationFeature::_clip_alleles (genomic variant).
fn clip_alleles_vf(mut n: Notation) -> Notation {
    let mut preseq = String::new();
    while !n.ref_.is_empty() && !n.alt.is_empty() && n.ref_.as_bytes()[0] == n.alt.as_bytes()[0] {
        preseq.push(n.ref_.as_bytes()[0] as char);
        n.ref_.remove(0);
        n.alt.remove(0);
        n.start += 1;
    }
    while !n.ref_.is_empty() && !n.alt.is_empty() && n.ref_.as_bytes()[n.ref_.len() - 1] == n.alt.as_bytes()[n.alt.len() - 1] {
        n.ref_.pop();
        n.alt.pop();
        n.end -= 1;
    }
    if n.ref_.is_empty() {
        n.ref_ = "-".into();
    }
    if n.alt.is_empty() {
        n.alt = "-".into();
    }
    if n.ref_ == n.alt {
        n.typ = "=".into();
    } else if n.ref_ != "-" && n.ref_.len() == 1 && n.alt.len() == 1 {
        n.typ = ">".into();
    } else if n.ref_ == "-" && !n.alt.is_empty() {
        let prev = psubstr(&preseq, preseq.len() as i64 - n.alt.len() as i64, None).unwrap_or("");
        if n.alt == prev {
            n.typ = "dup".into();
            n.start -= n.alt.len() as i64;
        } else {
            n.typ = "ins".into();
            n.start -= 1;
            n.end = n.start + 1;
        }
    } else if !n.ref_.is_empty() && n.alt == "-" {
        n.typ = "del".into();
    }
    n
}

/// Utils::Sequence::format_hgvs_string
pub fn format_hgvs_string(ref_name: &str, numbering: &str, n: &Notation) -> Option<String> {
    let mut h = format!("{ref_name}:{numbering}.");
    let coords = if n.start == n.end { n.start.to_string() } else { format!("{}_{}", n.start, n.end) };
    match n.typ.as_str() {
        ">" => h.push_str(&format!("{}{}>{}", n.start, n.ref_, n.alt)),
        "inv" if n.ref_.len() == 1 => h.push_str(&format!("{}{}>{}", n.start, n.ref_, n.alt)),
        "del" | "inv" | "dup" => h.push_str(&format!("{coords}{}", n.typ)),
        "delins" => h.push_str(&format!("{coords}delins{}", n.alt)),
        "ins" => h.push_str(&format!("{coords}ins{}", n.alt)),
        t if t.starts_with('[') => h.push_str(&format!("{coords}{t}")),
        _ => return None,
    }
    Some(h)
}

/// Var class display term for an allele pair (var_allele_class).
fn var_allele_class(allele_string: &str) -> &'static str {
    crate::vcf::var_class_display(crate::vcf::so_variation_class(allele_string))
}

/// VariationFeature::hgvs_genomic over the whole chromosome slice.
/// Returns allele -> HGVSg.
pub fn hgvs_genomic(vf: &Vf, chrom: &[u8], ref_name: &str, shift_hgvs: bool) -> HashMap<String, String> {
    let mut out = HashMap::new();
    let ref_length = chrom.len() as i64;
    if vf.start < 1 || vf.end < 1 || vf.start > ref_length || vf.end > ref_length {
        return out;
    }
    // _get_flank_seq
    let mut add_length = 100i64;
    let shift_length = 50;
    let flank_length = add_length - shift_length;
    for al in vf.allele_string.split('/') {
        if al.len() as i64 > flank_length {
            add_length = al.len() as i64 + shift_length;
        }
    }
    let mut seq_start = vf.start - add_length;
    let seq_end = vf.end + add_length;
    let mut ref_start = add_length;
    let mut ref_end = add_length + vf.end - vf.start;
    if seq_start < 0 {
        ref_start += seq_start;
        ref_end += seq_start;
        seq_start = 0;
    }
    let ref_seq = subseq(chrom, seq_start + 1, seq_end);

    let mut all: Vec<&str> = vf.allele_string.split('/').collect();
    let original_ref = all.remove(0).to_string();
    let (orig_rs, orig_re) = (ref_start, ref_end);
    let multi = all.len() > 1;
    let numbering = if vf.chr == "MT" { "m" } else { "g" };
    for original in all {
        let mut allele = original.to_string();
        if allele.bytes().any(|b| !b"ACGTacgt-".contains(&b)) {
            continue;
        }
        let flip = vf.strand < 0;
        let mut chr_start = vf.start;
        let mut chr_end = vf.end;
        let mut ref_allele = original_ref.clone();
        let mut offset = 0;
        let mut lookup_order = 1;
        // Perl takes $check_allele before trimming: substitutions in a
        // multi-allelic record keep the untrimmed allele.
        let untrimmed = allele.clone();
        if multi {
            let (os, oe) = (chr_start, chr_end);
            let (r, a, s, e, _) = trim_sequences(&original_ref, &allele, chr_start, chr_end, false);
            ref_allele = if r.is_empty() { "-".into() } else { r };
            allele = if a.is_empty() { "-".into() } else { a };
            chr_start = s;
            chr_end = e;
            ref_start = orig_rs + (chr_start - os);
            ref_end = orig_re + (chr_end - oe);
        }
        let var_class = var_allele_class(&format!("{ref_allele}/{allele}"));
        let mut check = untrimmed;
        if shift_hgvs && (var_class == "deletion" || var_class == "insertion") {
            let mut to_check = if var_class == "deletion" { ref_allele.clone() } else { allele.clone() };
            if flip {
                to_check = revcomp(&to_check);
            }
            let downstream = psubstr(&ref_seq, ref_end, None).unwrap_or("");
            let (three, off) = get_3prime_seq_offset(&to_check, downstream);
            offset = off;
            check = if var_class == "insertion" { three } else { "-".into() };
        } else if flip {
            check = revcomp(&check);
            lookup_order = -1;
        }
        let Some(mut n) = variant_notation_display(
            &check,
            &ref_seq,
            ref_start + offset,
            ref_end + offset,
            chr_start + offset,
            chr_end + offset,
            lookup_order,
        ) else {
            continue;
        };
        if n.typ == "delins" {
            n = clip_alleles_vf(n);
        }
        if let Some(h) = format_hgvs_string(ref_name, numbering, &n) {
            out.insert(original.to_string(), h);
        }
    }
    out
}

/// VariationFeature::spdi_genomic. Returns allele -> SPDI.
pub fn spdi_genomic(vf: &Vf, ref_name: &str) -> HashMap<String, String> {
    let mut out = HashMap::new();
    if vf.start < 1 || vf.end < 1 {
        return out;
    }
    let mut all: Vec<&str> = vf.allele_string.split('/').collect();
    if all.is_empty() {
        return out;
    }
    let ref_allele = all.remove(0).to_string();
    if ref_allele.bytes().last().is_some_and(|b| !b"ACGTNacgtn-".contains(&b)) {
        return out;
    }
    for alt in all {
        if alt.bytes().any(|b| !b"ACGTNacgtn-".contains(&b)) {
            continue;
        }
        let mut pos = vf.start - 1;
        let (mut r, mut a): (String, String);
        if vf.start == vf.end {
            r = ref_allele.clone();
            a = if alt == "-" { String::new() } else { alt.to_string() };
        } else if ref_allele == "-" {
            pos = vf.end;
            r = String::new();
            a = alt.to_string();
        } else if alt == "-" {
            r = ref_allele.clone();
            if r.len() > 20 {
                r = r.len().to_string();
            }
            a = String::new();
        } else {
            r = ref_allele.clone();
            a = alt.to_string();
        }
        if vf.strand == -1 && r.bytes().all(|b| b"ACGTNacgtn".contains(&b)) {
            r = revcomp(&r);
            a = revcomp(&a);
        }
        out.insert(alt.to_string(), format!("{ref_name}:{pos}:{r}:{a}"));
    }
    out
}

/// Utils::Sequence::ga4gh_vrs_from_spdi, encoded as JSON (keys sorted).
/// Perl keeps `start` as a string (regex capture) and `end` as a number.
pub fn ga4gh_vrs_from_spdi(spdi: &str) -> Option<String> {
    if !spdi.starts_with("NC") {
        return None;
    }
    let parts: Vec<&str> = spdi.split(':').collect();
    if parts.len() != 4 {
        return None;
    }
    let (ac, pos, del, ins) = (parts[0], parts[1], parts[2], parts[3]);
    if !pos.bytes().all(|b| b.is_ascii_digit()) || pos.is_empty() {
        return None;
    }
    if !ins.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
        return None;
    }
    let del_len: i64 = if !del.is_empty() && del.bytes().all(|b| b.is_ascii_digit()) { del.parse().ok()? } else { del.len() as i64 };
    let start: i64 = pos.parse().ok()?;
    let end = start + del_len;
    Some(format!(
        "{{\"location\":{{\"interval\":{{\"end\":{end},\"start\":\"{pos}\",\"type\":\"SimpleInterval\"}},\"sequence_id\":\"refseq:{ac}\",\"type\":\"SequenceLocation\"}},\"state\":{{\"sequence\":\"{ins}\",\"type\":\"SequenceState\"}},\"type\":\"Allele\"}}"
    ))
}

/// Utils::Sequence::trim_right
fn trim_right(alleles: Vec<String>) -> Vec<String> {
    if alleles.len() <= 1 {
        return alleles;
    }
    let mut cur = alleles.clone();
    loop {
        if cur.iter().any(|a| a.len() <= 1) {
            return cur;
        }
        let last: BTreeSet<u8> = cur.iter().map(|a| *a.as_bytes().last().unwrap()).collect();
        if last.len() == 1 {
            for a in cur.iter_mut() {
                a.pop();
            }
        } else {
            return cur;
        }
    }
}

/// VariationFeature::to_VCF_record (first five columns plus '.' x3).
pub fn to_vcf_record(vf: &Vf, chrom: Option<&[u8]>) -> Vec<String> {
    let mut alleles: Vec<String> = vf.allele_string.split('/').map(|s| s.to_string()).collect();
    if vf.strand < 0 {
        for a in alleles.iter_mut() {
            if !a.is_empty() && a.bytes().all(|b| b"ACGTN".contains(&b)) {
                *a = revcomp(a);
            }
        }
    }
    let mut lens = BTreeSet::new();
    let mut non_acgt = false;
    for a in alleles.iter_mut() {
        *a = a.replace('-', "");
        lens.insert(a.len());
        if !a.is_empty() && !a.bytes().all(|b| b"ACGTN.".contains(&b)) {
            non_acgt = true;
        }
    }
    let name = vf.variation_name.clone().unwrap_or_else(|| ".".into());
    if non_acgt || lens.len() > 1 {
        if !non_acgt {
            alleles = trim_right(alleles);
        }
        if alleles.len() == 1 {
            alleles.insert(0, "-".into());
        }
        let mut vcf_start = vf.start;
        let first: BTreeSet<char> = alleles.iter().filter(|a| !a.contains('*')).map(|a| a.chars().next().unwrap_or('\0')).collect();
        let prev = if first.len() == 1 {
            String::new()
        } else {
            vcf_start -= 1;
            chrom.map(|c| subseq(c, vf.start - 1, vf.start - 1)).unwrap_or_else(|| "N".into())
        };
        for a in alleles.iter_mut() {
            let b = a.replace('-', "");
            if b.is_empty() || b.bytes().all(|c| b"ACGTN".contains(&c)) {
                *a = format!("{prev}{b}");
            } else {
                *a = format!("<{b}>");
            }
        }
        let r = alleles.remove(0);
        let alt = if alleles.is_empty() { ".".into() } else { alleles.join(",") };
        return vec![vf.chr.clone(), vcf_start.to_string(), name, r, alt, ".".into(), ".".into(), ".".into()];
    }
    let r = alleles.remove(0);
    let alt = if alleles.is_empty() || alleles.iter().all(|a| a.is_empty()) { ".".into() } else { alleles.join(",") };
    vec![vf.chr.clone(), vf.start.to_string(), name, r, alt, ".".into(), ".".into(), ".".into()]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ambiguity() {
        assert_eq!(ambiguity_code("G/T").as_deref(), Some("K"));
        assert_eq!(ambiguity_code("A/C/G").as_deref(), Some("V"));
        assert_eq!(ambiguity_code("AT/A"), None);
    }

    #[test]
    fn three_prime() {
        assert_eq!(get_3prime_seq_offset("A", "AAC"), ("A".to_string(), 2));
        assert_eq!(get_3prime_seq_offset("CA", "CAG"), ("CA".to_string(), 2));
    }

    #[test]
    fn spdi() {
        let vf = Vf { chr: "21".into(), start: 10, end: 10, strand: 1, allele_string: "G/T".into(), ..Default::default() };
        assert_eq!(spdi_genomic(&vf, "21").get("T").unwrap(), "21:9:G:T");
        let vf = Vf { chr: "21".into(), start: 11, end: 10, strand: 1, allele_string: "-/AC".into(), ..Default::default() };
        assert_eq!(spdi_genomic(&vf, "21").get("AC").unwrap(), "21:10::AC");
    }
}
