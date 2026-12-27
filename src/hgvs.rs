//! HGVS transcript notation (c./n.), ported from
//! TranscriptVariationAllele::hgvs_transcript and
//! Utils::Sequence::{hgvs_variant_notation, format_hgvs_string}.

use crate::effects::{clip_alleles, HgvsCtx, Notation, Shift};
use crate::seq::{psubstr, revcomp};
use crate::transcript::Transcript;

/// hgvs_variant_notation: classify the change in feature-slice coordinates.
pub fn variant_notation(alt: &str, ref_seq: &str, ref_start: i64, ref_end: i64) -> Option<Notation> {
    variant_notation_display(alt, ref_seq, ref_start, ref_end, ref_start, ref_end, 1)
}

/// hgvs_variant_notation with separate display coordinates and lookup order.
pub fn variant_notation_display(
    alt: &str,
    ref_seq: &str,
    ref_start: i64,
    ref_end: i64,
    display_start: i64,
    display_end: i64,
    lookup_order: i64,
) -> Option<Notation> {
    let ref_length = (ref_end - ref_start + 1).max(0);
    let alt = alt.replace('-', "");
    let alt_length = alt.len() as i64;
    let ref_allele = psubstr(ref_seq, ref_start - 1, Some(ref_length)).unwrap_or("").to_string();
    if ref_allele == alt {
        return None;
    }
    let mut n = Notation { start: display_start, end: display_end, ref_: ref_allele.clone(), alt: alt.clone(), ..Default::default() };
    if alt_length == 0 {
        n.typ = "del".into();
        return Some(n);
    }
    if ref_length == alt_length {
        if ref_length == 1 {
            n.typ = ">".into();
        } else if alt == revcomp(&ref_allele) {
            n.typ = "inv".into();
        } else {
            n.typ = "delins".into();
        }
        return Some(n);
    }
    if ref_length == 0 {
        let dirs: [i64; 2] = if lookup_order == 1 { [1, -1] } else { [-1, 1] };
        for dir in dirs {
            let prev = if dir == 1 {
                psubstr(ref_seq, ref_end, Some(alt_length))
            } else {
                psubstr(ref_seq, ref_end - alt_length, Some(alt_length))
            };
            if prev == Some(alt.as_str()) {
                if dir == 1 {
                    n.end = display_start + alt_length - 1;
                } else {
                    n.start = display_end - alt_length + 1;
                }
                n.typ = "dup".into();
                return Some(n);
            }
        }
        n.start = display_end;
        n.end = display_start;
        n.typ = "ins".into();
        return Some(n);
    }
    if alt_length % ref_length == 0 {
        let m = alt_length / ref_length;
        if alt == ref_allele.repeat(m as usize) {
            n.typ = if m == 2 { "dup".into() } else { format!("[{m}]") };
            return Some(n);
        }
    }
    n.typ = "delins".into();
    Some(n)
}

/// _get_cDNA_position: slice position -> c./n. coordinate string.
pub fn cdna_position(tr: &Transcript, slice_pos: i64) -> Option<String> {
    let strand = tr.strand;
    let pos = if strand > 0 { tr.start + slice_pos - 1 } else { tr.end - slice_pos + 1 };
    let mut sorted: Vec<&crate::transcript::Exon> = tr.exons.iter().collect();
    sorted.sort_by_key(|e| e.start);
    let n = sorted.len();
    let mut coord: Option<(i64, Option<String>)> = None;
    for i in 0..n {
        let ex = sorted[i];
        if pos > ex.end {
            continue;
        }
        if pos >= ex.start {
            let c = ex.cdna_start + if strand > 0 { pos - ex.start } else { ex.end - pos };
            coord = Some((c, None));
        } else {
            let prev = sorted[if i == 0 { n - 1 } else { i - 1 }];
            let up = (pos - prev.end).abs();
            let down = (ex.start - pos).abs();
            if up < down || (up == down && strand >= 0) {
                coord = Some(if strand >= 0 {
                    (prev.cdna_end, Some(format!("+{up}")))
                } else {
                    (prev.cdna_start, Some(format!("-{up}")))
                });
            } else {
                coord = Some(if strand >= 0 {
                    (ex.cdna_start, Some(format!("-{down}")))
                } else {
                    (ex.cdna_end, Some(format!("+{down}")))
                });
            }
        }
        break;
    }
    let (c, mut off) = coord?;
    if c == 0 {
        return None;
    }
    let mut cs = c.to_string();
    let mut starred = false;
    if let Some(cd) = &tr.coding {
        let stop = cd.cdna_coding_end;
        if c > stop {
            cs = format!("*{}", c - stop);
            starred = true;
        } else if c == stop && off.is_some() {
            off = off.map(|o| o.replace('+', ""));
            cs = "*".into();
            starred = true;
        }
        if !starred {
            let start = cd.cdna_coding_start;
            let v = if c >= start { c - start + 1 } else { c - start };
            cs = v.to_string();
        }
    }
    Some(format!("{}{}", cs, off.unwrap_or_default()))
}

/// Mimic `m/(\-?[0-9]+)\+?(\-?[0-9]+)?/` on a position string.
fn parse_pos(s: &str) -> (i64, i64) {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let neg = b[i] == b'-' && i + 1 < b.len() && b[i + 1].is_ascii_digit();
        if b[i].is_ascii_digit() || neg {
            break;
        }
        i += 1;
    }
    let read_num = |j: &mut usize| -> Option<i64> {
        let st = *j;
        if *j < b.len() && b[*j] == b'-' {
            *j += 1;
        }
        let ds = *j;
        while *j < b.len() && b[*j].is_ascii_digit() {
            *j += 1;
        }
        if *j == ds {
            *j = st;
            return None;
        }
        s[st..*j].parse().ok()
    };
    let mut j = i;
    let first = read_num(&mut j).unwrap_or(0);
    if j < b.len() && b[j] == b'+' {
        j += 1;
    }
    let second = read_num(&mut j).unwrap_or(0);
    (first, second)
}

pub fn hgvs_transcript(t: &HgvsCtx, shift: Option<&Shift>, var_class: &str, shift_hgvs: bool) -> Option<String> {
    hgvs_transcript_full(t, shift, var_class, shift_hgvs, &mut None)
}

/// hgvs_transcript, also giving the intron start/end offsets and the HGVS
/// reference sequence (hgvs_transcript_reference) when they get set.
pub fn hgvs_transcript_full(
    t: &HgvsCtx,
    shift: Option<&Shift>,
    var_class: &str,
    shift_hgvs: bool,
    extra: &mut Option<(i64, i64, Option<String>)>,
) -> Option<String> {
    let tr = t.tr;
    if t.alt_vfs.bytes().any(|b| !b"ACGTacgt-".contains(&b)) {
        return None;
    }
    let mut vfs = t.alt_vfs.to_string();
    if let Some(s) = shift {
        if var_class == "insertion" {
            vfs = s.hgvs_allele.clone();
        }
    }
    let offset = shift.map(|s| s.length).unwrap_or(0);
    // _var2transcript_slice_coords
    let tlen = tr.end - tr.start + 1;
    let (ss, se) = if tr.strand < 1 { (tr.end - t.ve + 1, tr.end - t.vs + 1) } else { (t.vs - tr.start + 1, t.ve - tr.start + 1) };
    if ss < 1 || se < 1 || ss > tlen || se > tlen {
        return None;
    }
    let mut lookup_order = 1;
    if !vfs.is_empty() && tr.strand != 1 {
        vfs = revcomp(&vfs);
    }
    // Perl compares the variant's strand with the transcript's
    if !vfs.is_empty() && t.vf_strand != tr.strand && !shift_hgvs {
        lookup_order = -1;
    }
    if tlen < se + offset {
        return None;
    }
    let mut n = variant_notation_display(&vfs, &t.sq.feature_slice, ss + offset, se + offset, ss + offset, se + offset, lookup_order)?;
    if n.typ != "dup" {
        n = clip_alleles(n, false);
    }
    let same_pos = n.start == n.end;
    let (start, end) = if var_class == "SNP" && t.exon && t.cds_s.is_some() && t.cds_e.is_some() {
        let c = t.cds_s.unwrap().to_string();
        (c.clone(), c)
    } else {
        let s = cdna_position(tr, n.start)?;
        let e = if same_pos { s.clone() } else { cdna_position(tr, n.end)? };
        (s, e)
    };
    let (sc, so) = parse_pos(&start);
    let (ec, eo) = if same_pos { (sc, so) } else { parse_pos(&end) };
    let (start, end) = if (sc > ec || (sc == ec && so > eo)) && !end.contains('*') { (end, start) } else { (start, end) };
    let t_ref = if n.typ == "dup" { n.alt.clone() } else { n.ref_.clone() };
    *extra = Some((so, eo, Some(t_ref)));
    let numbering = if tr.coding.is_some() { "c" } else { "n" };
    let mut h = format!("{}:{}.", tr.versioned_id(), numbering);
    let coords = if start == end { start.clone() } else { format!("{start}_{end}") };
    match n.typ.as_str() {
        ">" => h.push_str(&format!("{}{}>{}", start, n.ref_, n.alt)),
        "inv" if n.ref_.len() == 1 => h.push_str(&format!("{}{}>{}", start, n.ref_, n.alt)),
        "del" | "inv" | "dup" => h.push_str(&format!("{coords}{}", n.typ)),
        "delins" => h.push_str(&format!("{coords}delins{}", n.alt)),
        "ins" => h.push_str(&format!("{coords}ins{}", n.alt)),
        t if t.starts_with('[') => h.push_str(&format!("{coords}{t}")),
        _ => return None,
    }
    Some(h)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions() {
        assert_eq!(parse_pos("123+5"), (123, 5));
        assert_eq!(parse_pos("123-5"), (123, -5));
        assert_eq!(parse_pos("-14"), (-14, 0));
        assert_eq!(parse_pos("*15+3"), (15, 3));
        assert_eq!(parse_pos("*5"), (5, 0));
    }

    #[test]
    fn notation() {
        let r = "ACGTTTGCA";
        let n = variant_notation("T", r, 7, 6).unwrap();
        assert_eq!((n.typ.as_str(), n.start, n.end), ("dup", 6, 6));
        let n = variant_notation("C", r, 7, 6).unwrap();
        assert_eq!((n.typ.as_str(), n.start, n.end), ("ins", 6, 7));
        let n = variant_notation("G", r, 7, 6).unwrap();
        assert_eq!((n.typ.as_str(), n.start, n.end), ("dup", 7, 7));
    }
}
