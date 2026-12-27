//! Input parsers that look variants up in the Ensembl databases:
//! Parser::SPDI, Parser::HGVS and Parser::CAID (VariationFeatureAdaptor's
//! fetch_by_spdi_notation, fetch_by_hgvs_notation and fetch_all_by_caid).

use crate::dbmode::DbMode;
use crate::variant::Vf;

/// A Bio::EnsEMBL throw: the message of its exception block.
pub fn exception(msg: &str, stack: &[&str]) -> String {
    let mut s = format!("\n-------------------- EXCEPTION --------------------\nMSG: {msg}\n");
    for f in stack {
        s.push_str(&format!("STACK {f}\n"));
    }
    s.push_str(&format!(
        "Date (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
        crate::runner::localtime_string(),
        crate::of::API_VERSION
    ));
    s
}

fn is_word(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

fn is_acgtn(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b"ACGTNacgtn".contains(&b))
}

/// The reference sequence of `chr` between 1-based `start` and `end`.
fn ref_seq(db: &DbMode, chr: &str, start: i64, end: i64) -> String {
    let Some(seq) = db.core.chrom_seq(chr) else { return String::new() };
    if end < start {
        return String::new();
    }
    let (s, e) = ((start - 1).max(0) as usize, (end as usize).min(seq.len()));
    if s >= e {
        return String::new();
    }
    String::from_utf8_lossy(&seq[s..e]).into_owned()
}

/// VariationFeatureAdaptor::fetch_by_spdi_notation. Err is the message
/// of the exception it throws.
pub fn spdi(db: &DbMode, spdi: &str) -> Result<Vf, String> {
    let parts: Vec<&str> = spdi.split(':').collect();
    let n_sep = spdi.matches(':').count();
    if n_sep > 3 {
        return Err(format!("Could not parse the SPDI notation {spdi}. Too many elements present"));
    } else if n_sep < 3 {
        return Err(format!("Could not parse the SPDI notation {spdi}. Too few elements present"));
    }
    let raw_id = parts[0];
    let mut seq_id = raw_id.to_string();
    let up = raw_id.to_ascii_uppercase();
    if seq_id.contains('.') && (up.starts_with("LRG") || up.starts_with("NT")) {
        seq_id = regex::Regex::new(r"\.\d+").unwrap().replace_all(&seq_id, "").into_owned();
    }
    let (pos_s, del, ins) = (parts[1], parts[2], parts[3]);
    let pos_ok = !pos_s.is_empty() && pos_s.bytes().all(|b| b.is_ascii_digit());
    if seq_id.is_empty() || !pos_ok || !(is_word(del) || del.is_empty()) || !(is_word(ins) || ins.is_empty()) {
        return Err(format!("Could not parse the SPDI notation {spdi}"));
    }
    let position: i64 = pos_s.parse().map_err(|_| format!("Could not parse the SPDI notation {spdi}"))?;
    let del_digit = !del.is_empty() && del.bytes().all(|b| b.is_ascii_digit());
    let del_letters = is_acgtn(del);
    let ins_letters = is_acgtn(ins);
    let start = position + 1;
    let Some(chr) = db.core.region(&seq_id).map(|r| r.name.clone()) else {
        return Err(format!("Sequence name {raw_id} not valid"));
    };
    let (end, ref_allele, alt_allele);
    if del == "0" && ins == "0" {
        return Err(format!("Could not parse the SPDI notation {spdi}. SPDI notation not supported."));
    } else if (del.is_empty() || del == "0") && ins_letters {
        end = position;
        ref_allele = "-".to_string();
        alt_allele = ins.to_ascii_uppercase();
    } else if (del_digit || del_letters) && (ins.is_empty() || ins == "0") {
        if del_letters {
            ref_allele = del.to_ascii_uppercase();
            end = position + del.len() as i64;
            let r = ref_seq(db, &chr, start, end);
            if ref_allele != r {
                return Err(format!(
                    "Reference allele extracted from {seq_id}:{start}-{end} ({r}) does not match reference allele given by SPDI notation {spdi} ({ref_allele})"
                ));
            }
        } else {
            end = position + del.parse::<i64>().unwrap_or(0);
            ref_allele = ref_seq(db, &chr, start, end);
        }
        alt_allele = "-".to_string();
    } else if (del_digit || del_letters) && ins_letters {
        if del_letters {
            ref_allele = del.to_ascii_uppercase();
            end = position + del.len() as i64;
            let r = ref_seq(db, &chr, start, end);
            if ref_allele != r {
                return Err(format!(
                    "Reference allele extracted from {seq_id}:{start}-{end} ({r}) does not match reference allele given by SPDI notation {spdi} ({ref_allele})"
                ));
            }
        } else {
            let n: i64 = del.parse().unwrap_or(0);
            if ins.len() as i64 != n {
                return Err(format!(
                    "Could not parse the SPDI notation {spdi}. Deleted sequence length ({del}) does not match inserted sequence length ({}).",
                    ins.len()
                ));
            }
            end = position + n;
            ref_allele = ref_seq(db, &chr, start, end);
        }
        alt_allele = ins.to_ascii_uppercase();
        if ref_allele == alt_allele {
            return Err(format!(
                "Reference allele given by SPDI notation {spdi} ({ref_allele}) matches alt allele given by SPDI notation {spdi} ({alt_allele})"
            ));
        }
    } else {
        return Err(format!("Could not parse the SPDI notation {spdi}. SPDI notation not supported."));
    }
    Ok(Vf {
        chr,
        start,
        end,
        strand: 1,
        allele_string: format!("{ref_allele}/{alt_allele}"),
        variation_name: Some(spdi.to_string()),
        line: Some(vec![spdi.to_string()]),
        ..Default::default()
    })
}

/// What fetch_by_hgvs_notation dies with: an Ensembl throw, or a Perl
/// error (printed without its source location).
#[derive(Clone, Debug)]
pub enum HgvsErr {
    Throw(String),
    Die(String),
}

impl HgvsErr {
    /// The text of $@.
    pub fn text(&self) -> String {
        match self {
            HgvsErr::Throw(m) => exception(m, &["Bio::EnsEMBL::Variation::DBSQL::VariationFeatureAdaptor::fetch_by_hgvs_notation"]),
            HgvsErr::Die(m) => format!("{m}\n"),
        }
    }
    pub fn msg(&self) -> &str {
        match self {
            HgvsErr::Throw(m) | HgvsErr::Die(m) => m,
        }
    }
}

type HResult<T> = Result<T, HgvsErr>;

fn throw<T>(m: impl Into<String>) -> HResult<T> {
    Err(HgvsErr::Throw(m.into()))
}

fn re(p: &str) -> regex::Regex {
    regex::Regex::new(p).unwrap()
}

/// Slice::subseq on a whole region (N beyond its ends), reverse
/// complemented on the reverse strand.
fn subseq(db: &DbMode, chr: &str, start: i64, end: i64, strand: i64) -> String {
    let Some(seq) = db.core.chrom_seq(chr) else { return String::new() };
    let mut s = String::new();
    for p in start..=end {
        s.push(if p >= 1 && (p as usize) <= seq.len() { seq[p as usize - 1] as char } else { 'N' });
    }
    if strand < 0 {
        crate::seq::revcomp(&s)
    } else {
        s
    }
}

/// Bio::EnsEMBL::Variation::Utils::Sequence::get_hgvs_alleles
fn hgvs_alleles(hgvs: &str) -> HResult<(Option<String>, Option<String>)> {
    let main = re(r"(?i)^([^:]+):.*?([cgmnrp]?)\.?(.*?[*\-0-9]+.*)$");
    let mut d = main.captures(hgvs).and_then(|c| c.get(3)).map(|m| m.as_str().to_string()).unwrap_or_default();
    if d.ends_with("(p.=)") {
        d.truncate(d.len() - 5);
    }
    let cap = |p: &str, i: usize| re(p).captures(&d).and_then(|c| c.get(i)).map(|m| m.as_str().to_string());
    let has = |p: &str| re(p).is_match(&d);
    let (mut r, a): (Option<String>, Option<String>);
    if d.contains('>') {
        r = cap(r"(?i)([A-Z]+)>([A-Z]+)$", 1);
        a = cap(r"(?i)([A-Z]+)>([A-Z]+)$", 2);
    } else if has(r"(?i)del.*ins") {
        r = cap(r"(?i)del(.*?)ins([A-Z]+)$", 1);
        a = cap(r"(?i)del(.*?)ins([A-Z]+)$", 2);
    } else if has(r"(?i)del") {
        r = cap(r"(?i)del([A-Z]*)$", 1);
        a = Some("-".into());
    } else if has(r"(?i)dup") {
        r = Some("-".into());
        a = cap(r"(?i)dup([A-Z]*)$", 1);
    } else if has(r"(?i)inv") {
        r = cap(r"(?i)inv([A-Z]*)$", 1);
        a = Some(crate::seq::revcomp(r.as_deref().unwrap_or("")));
    } else if has(r"(?i)ins") {
        a = cap(r"(?i)ins([A-Z]*)$", 1);
        r = Some("-".into());
    } else if d.contains('[') {
        let (mut n, mut s) = (cap(r"(?i)\[(\d+)\]([A-Z]*)$", 1), cap(r"(?i)\[(\d+)\]([A-Z]*)$", 2).unwrap_or_default());
        if s.is_empty() {
            s = cap(r"(?i)([A-Z]*)\[(\d+)\]$", 1).unwrap_or_default();
            n = cap(r"(?i)([A-Z]*)\[(\d+)\]$", 2);
        }
        let n: usize = n.and_then(|x| x.parse().ok()).unwrap_or(0);
        a = (n > 0).then(|| s.repeat(n));
        r = Some(s);
    } else if d.contains('=') {
        r = cap(r"(?i)([A-Z]*)=$", 1);
        a = r.clone();
    } else {
        return throw(format!("The variant class for HGVS notation '{hgvs}' is unknown or could not be correctly recognized"));
    }
    if r.as_deref().is_some_and(|x| x.bytes().any(|b| b.is_ascii_digit())) {
        r = None;
    }
    Ok((r, a))
}

/// Bio::EnsEMBL::Variation::Utils::Sequence::trim_sequences (empty to
/// dash, start first).
fn trim(r: Option<String>, a: Option<String>, mut start: i64, mut end: i64, strand: i64) -> HResult<(String, String, i64, i64)> {
    let (Some(mut r), Some(mut a)) = (r, a) else { return throw("Missing reference or alternate sequence") };
    if end == 0 {
        end = start + r.len() as i64 - 1;
    }
    while !r.is_empty() && !a.is_empty() && r.as_bytes()[0] == a.as_bytes()[0] {
        r.remove(0);
        a.remove(0);
        if strand == -1 {
            end -= 1;
        } else {
            start += 1;
        }
    }
    while !r.is_empty() && !a.is_empty() && r.as_bytes()[r.len() - 1] == a.as_bytes()[a.len() - 1] {
        r.pop();
        a.pop();
        if strand == -1 {
            start += 1;
        } else {
            end -= 1;
        }
    }
    if r.is_empty() {
        r = "-".into();
    }
    if a.is_empty() {
        a = "-".into();
    }
    Ok((r, a, start, end))
}

struct Comp<'a> {
    hgvs: &'a str,
    reference: &'a str,
    typ: &'a str,
    desc: &'a str,
    replace_ref: bool,
}

/// VariationFeatureAdaptor::_hgvs_from_components
fn from_components(db: &DbMode, c: &Comp, chr: Option<&str>, r: Option<String>, a: Option<String>, mut start: i64, mut end: i64, strand: i64) -> HResult<Vf> {
    let Some(chr) = chr else { return Err(HgvsErr::Die("Can't call method \"subseq\" on an undefined value".into())) };
    let refseq = if start > end { subseq(db, chr, end, start, strand) } else { subseq(db, chr, start, end, strand) };
    let (mut r, mut a) = (r, a);
    if re("g|c|n|m").is_match(c.typ) && c.desc.contains("del") {
        r = Some(refseq.clone());
    }
    if r.as_deref().is_some_and(|x| x.is_empty()) {
        r = None;
    }
    let low = c.desc.to_ascii_lowercase();
    if c.desc.contains("dup") {
        if strand == 1 {
            end = start - 1;
        } else {
            start = end + 1;
        }
        r = Some("-".into());
        a = Some(refseq.clone());
    } else if low.contains("ins") && low.contains("del") {
        let (x, y, s, e) = trim(r, a, start, end, strand)?;
        r = Some(x);
        a = Some(y);
        start = s;
        end = e;
    } else if low.contains("ins") {
        if end > start {
            std::mem::swap(&mut start, &mut end);
        }
    } else if low.contains("inv") {
        r = Some(refseq.clone());
        a = Some(crate::seq::revcomp(&refseq));
    } else if c.replace_ref && r.is_some() {
        r = Some(refseq.clone());
    } else if let Some(x) = r.as_deref().filter(|x| *x != refseq) {
        return throw(format!(
            "Reference allele extracted from {}:{start}-{end} ({refseq}) does not match reference allele given by HGVS notation {} ({x})",
            c.reference, c.hgvs
        ));
    }
    if let Some(x) = r.as_deref().filter(|x| Some(*x) == a.as_deref()) {
        return throw(format!(
            "Reference allele extracted from {}:{start}-{end} ({refseq}) matches alt allele given by HGVS notation {} ({x})",
            c.reference, c.hgvs
        ));
    }
    Ok(Vf {
        chr: chr.to_string(),
        start,
        end,
        strand,
        allele_string: format!("{}/{}", r.unwrap_or_default(), a.unwrap_or_default()),
        ..Default::default()
    })
}

/// The leading number of a Perl string.
fn pnum(s: &str) -> i64 {
    crate::perl::num(s) as i64
}

/// VariationFeatureAdaptor::_parse_hgvs_transcript_position
fn transcript_position(desc: &str, t: &crate::transcript::Transcript) -> HResult<(i64, i64, i64)> {
    let c = re(r"^([\-*]?\d+)((?:[+\-]\d+)?)(?:_([\-*]?\d+)((?:[+\-]\d+)?))?").captures(desc);
    let g = |i: usize| c.as_ref().and_then(|c| c.get(i)).map(|m| m.as_str().to_string());
    let start_s = g(1).unwrap_or_default();
    let start_off_s = g(2).unwrap_or_default();
    let end_s = g(3);
    let end_off_s = g(4).unwrap_or_default();
    let truthy = |s: &str| !s.is_empty() && s != "0";
    let (mut sdir, mut edir) = ("0".to_string(), "0".to_string());
    let soff: i64 = if truthy(&start_off_s) {
        sdir = start_off_s[..1].to_string();
        pnum(&start_off_s[1..])
    } else {
        0
    };
    let eoff: i64 = if truthy(&end_off_s) {
        edir = end_off_s[..1].to_string();
        pnum(&end_off_s[1..])
    } else {
        soff
    };
    let end_s = match end_s {
        Some(e) => e,
        None => {
            edir = sdir.clone();
            start_s.clone()
        }
    };
    let (ccs, cce) = t.coding.as_ref().map(|c| (Some(c.cdna_coding_start), c.cdna_coding_end)).unwrap_or((None, 0));
    let conv = |s: &str| -> i64 {
        if let Some(x) = s.strip_prefix('*') {
            (cce - ccs.unwrap_or(0) + 1) + pnum(x)
        } else if let Some(x) = s.strip_prefix('-') {
            -pnum(x)
        } else {
            pnum(s)
        }
    };
    let (start, end) = (conv(&start_s), conv(&end_s));
    let (cs, ce) = match ccs {
        Some(ccs) => (start + ccs - i64::from(start > 0), end + ccs - i64::from(end > 0)),
        None => (start, end),
    };
    let coords = t.cdna2genomic(cs, ce);
    if coords.first().is_none_or(|c| c.2) {
        return throw(format!("Unable to map the cDNA coordinates {start}-{end} to genomic coordinates for Transcript {}", t.id));
    }
    let strand = t.strand;
    let (mut gs, mut ge);
    if coords.len() != 1 {
        let pieces: Vec<_> = coords.iter().filter(|c| !c.2).collect();
        let gaps: Vec<_> = coords.iter().filter(|c| c.2).collect();
        let n = pieces.len();
        gs = if strand == 1 { pieces[0].0 } else { pieces[n - 1].0 };
        ge = if strand == 1 { pieces[n - 1].1 } else { pieces[0].1 };
        if let Some(gp) = gaps.first() {
            let diff = gp.1 - gp.0 + 1;
            if strand == 1 {
                ge += diff;
            } else {
                gs = ge - diff;
            }
        }
    } else {
        gs = coords[0].0;
        ge = coords[0].1;
    }
    if sdir != "0" || edir != "0" {
        if strand == 1 {
            if sdir == "+" {
                gs += soff;
            }
            if edir == "+" {
                ge += eoff;
            }
            if sdir == "-" {
                gs -= soff;
            }
            if edir == "-" {
                ge -= eoff;
            }
        } else if strand == -1 {
            if edir == "+" {
                gs -= eoff;
            }
            if sdir == "+" {
                ge -= soff;
            }
            if edir == "-" {
                gs += eoff;
            }
            if sdir == "-" {
                ge += soff;
            }
        }
    }
    Ok((gs, ge, strand))
}

/// Bio::SeqUtils %ONECODE
fn onecode(s: &str) -> Option<&'static str> {
    Some(match s {
        "Ala" => "A",
        "Asx" => "B",
        "Cys" => "C",
        "Asp" => "D",
        "Glu" => "E",
        "Phe" => "F",
        "Gly" => "G",
        "His" => "H",
        "Ile" => "I",
        "Lys" => "K",
        "Leu" => "L",
        "Met" => "M",
        "Asn" => "N",
        "Pro" => "P",
        "Gln" => "Q",
        "Arg" => "R",
        "Ser" => "S",
        "Thr" => "T",
        "Val" => "V",
        "Trp" => "W",
        "Xaa" => "X",
        "Tyr" => "Y",
        "Glx" => "Z",
        "Ter" => "*",
        "Sec" => "U",
        "Pyl" => "O",
        "Xle" => "J",
        _ => return None,
    })
}

/// get_cds_reference: the reference codon(s), the genomic pieces of
/// pep2genomic and their strand.
fn cds_reference(db: &DbMode, t: &crate::transcript::Transcript, pos: i64, pos2: Option<i64>) -> HResult<(String, Vec<(i64, i64)>, i64)> {
    let coords = t.pep2genomic(pos, pos2.unwrap_or(pos));
    let gap_strand = || HgvsErr::Die("Can't locate object method \"strand\" via package \"Bio::EnsEMBL::Mapper::Gap\"".into());
    if coords.first().is_none_or(|c| c.2) {
        return Err(gap_strand());
    }
    let mut s = String::new();
    for c in &coords {
        if c.2 {
            return Err(gap_strand());
        }
        s.push_str(&subseq(db, &t.chrom, c.0, c.1, t.strand));
    }
    Ok((s, coords.iter().map(|c| (c.0, c.1)).collect(), t.strand))
}

type Possible = (String, String, i64, i64, i64);

/// _parse_hgvs_protein_position
fn protein_position(db: &DbMode, desc: &str, reference: &str, t: &crate::transcript::Transcript) -> HResult<Vec<Possible>> {
    let c = re(r"^([A-Za-z]+?)?(\d+)(?:delins)?(\w+|\*|=|\?)$").captures(desc);
    let g = |i: usize| c.as_ref().and_then(|c| c.get(i)).map(|m| m.as_str().to_string());
    let mut from = g(1);
    let pos = g(2);
    let mut to = g(3);
    if to.as_deref() == Some("=") {
        to = from.clone();
    }
    let Some(pos_n) = pos.as_deref().map(pnum) else { return throw("Must call with start and end") };
    let (from_codon, coords, strand) = cds_reference(db, t, pos_n, None)?;
    let check = crate::seq::translate(t.codon_table, &from_codon);
    if from.is_none() && desc.contains("delins") {
        from = Some(check.clone());
    }
    let ok = |x: &Option<String>| x.as_deref().is_some_and(|s| !s.is_empty() && s != "0");
    if !(ok(&from) && ok(&pos) && ok(&to)) {
        return throw(format!("Could not parse HGVS protein notation {reference}:p.{desc}"));
    }
    let from = from.unwrap();
    let to = to.unwrap();
    let from = onecode(&from).map(str::to_string).unwrap_or(from);
    let to = onecode(&to).map(str::to_string).unwrap_or(to);
    if check != from {
        return throw(format!("Sequence translated from reference ({from_codon} -> {check}) does not match input sequence ({from})"));
    }
    let to_codons = crate::seq::revtranslate(t.codon_table, &to);
    // paths by from_to codon key, in BioPerl's codon order
    let mut paths: Vec<String> = Vec::new();
    for tc in &to_codons {
        let (fb, tb) = (from_codon.as_bytes(), tc.as_bytes());
        let same = from_codon.eq_ignore_ascii_case(tc);
        let mut p: Vec<String> = Vec::new();
        for i in 0..3 {
            let (a, b) = (fb.get(i).copied().unwrap_or(b' '), tb[i]);
            if a.eq_ignore_ascii_case(&b) && !same {
                continue;
            }
            p.push(format!("{i}_{}/{}", (a as char).to_ascii_uppercase(), (b as char).to_ascii_uppercase()));
        }
        if p.len() == 2 && p[0].starts_with('0') && p[1].starts_with('2') {
            p.insert(1, format!("1_{}/{}", fb[1] as char, fb[1] as char));
        }
        paths.push(p.join(","));
    }
    let Some(shortest) = paths.iter().map(|p| p.len()).min() else {
        return throw(format!("Could not determine nucleotide change from peptide change {from} -> {to}"));
    };
    let mut best: Vec<&String> = Vec::new();
    for p in paths.iter().filter(|p| p.len() == shortest) {
        if !best.contains(&p) {
            best.push(p);
        }
    }
    let mut out = Vec::new();
    for bp in best {
        // uniq sort: positions as strings
        let mut all: Vec<String> = coords.iter().flat_map(|&(s, e)| (s..=e).map(|x| x.to_string())).collect();
        all.sort();
        all.dedup();
        let mut positions: Vec<i64> = all.iter().map(|x| x.parse().unwrap()).collect();
        if strand < 0 {
            positions.reverse();
        }
        let path: Vec<(usize, String)> = bp
            .split(',')
            .map(|x| {
                let f: Vec<&str> = x.split(['_', '/']).collect();
                (f[0].parse().unwrap_or(0), f.get(2).copied().unwrap_or("").to_string())
            })
            .collect();
        let sel: Vec<i64> = path.iter().filter_map(|(i, _)| positions.get(*i).copied()).collect();
        let (s, e) = (*sel.iter().min().unwrap_or(&0), *sel.iter().max().unwrap_or(&0));
        let r = subseq(db, &t.chrom, s, e, strand);
        let a: String = path.iter().map(|(_, b)| b.as_str()).collect();
        out.push((r, a, s, e, strand));
    }
    Ok(out)
}

/// _parse_hgvs_protein_position_del
fn protein_position_del(db: &DbMode, desc: &str, t: &crate::transcript::Transcript) -> HResult<Vec<Possible>> {
    let (pos, pos2) = if desc.contains('_') {
        let (a, b) = desc.split_once('_').unwrap();
        let p = re(r"^(\w+?)(\d+)$").captures(a).and_then(|c| c.get(2)).map(|m| pnum(m.as_str()));
        let p2 = re(r"^(\w+?)(\d+)(\w+?|\*)$").captures(b).and_then(|c| c.get(2)).map(|m| pnum(m.as_str()));
        (p, p2)
    } else {
        (re(r"^(\w+?)(\d+)(\w+?|\*)$").captures(desc).and_then(|c| c.get(2)).map(|m| pnum(m.as_str())), None)
    };
    let Some(pos) = pos else { return throw("Must call with start and end") };
    let (r, coords, strand) = cds_reference(db, t, pos, pos2)?;
    Ok(vec![(r, "-".into(), coords[0].0, coords[0].1, strand)])
}

/// VariationFeatureAdaptor::_pick_likely_transcript
fn pick_likely(trs: Vec<crate::transcript::Transcript>) -> Vec<crate::transcript::Transcript> {
    if trs.len() <= 1 {
        return trs;
    }
    let key = |t: &crate::transcript::Transcript| -> [i64; 8] {
        let attr = |code: &str| t.cache.as_ref().and_then(|c| c.attribs.iter().find(|(k, _)| k.eq_ignore_ascii_case(code)).map(|(_, v)| v.clone()));
        let mut tsl = 100;
        if let Some(v) = attr("TSL") {
            if let Some(c) = re(r"tsl(\d+)").captures(&v) {
                let n = pnum(&c[1]);
                if n != 0 {
                    tsl = n;
                }
            }
        }
        let mut appris = 100;
        if let Some(v) = attr("APPRIS") {
            if let Some(c) = re(r"(.+?)(\d+)").captures(&v) {
                let mut n = pnum(&c[2]);
                if n != 0 {
                    if &c[1] != "principal" {
                        n += 10;
                    }
                    appris = n;
                }
            }
        }
        let has = |code: &str| attr(code).is_some();
        [
            i64::from(!has("MANE_Select")),
            i64::from(!has("MANE_Plus_Clinical")),
            appris,
            tsl,
            i64::from(!t.canonical),
            i64::from(t.biotype != "protein_coding"),
            i64::from(!t.ccds.as_deref().is_some_and(|c| !c.is_empty() && c != "-")),
            -t.length,
        ]
    };
    let mut info: Vec<([i64; 8], crate::transcript::Transcript)> = trs.into_iter().map(|t| (key(&t), t)).collect();
    // mane_select mane_plus_clinical appris tsl canonical biotype ccds rank length
    for cat in [0usize, 1, 2, 3, 4, 5, 6, usize::MAX, 7] {
        if cat == usize::MAX {
            // "rank" is no key: all tie
            continue;
        }
        info.sort_by_key(|(k, _)| k[cat]);
        let first = info[0].0[cat];
        info.retain(|(k, _)| k[cat] == first);
        if info.len() == 1 {
            break;
        }
    }
    vec![info.swap_remove(0).1]
}

/// VariationFeatureAdaptor::fetch_by_hgvs_notation (multiple_ok: the
/// fetch_all_possible_ form).
/// VariationFeatureAdaptor::fetch_by_hgvs_notation with the slice and
/// transcript adaptors of one database group (`otherfeatures`: the RefSeq
/// database, or the core's when there is none, as the adaptor falls back
/// to its dnadb).
pub fn hgvs(db: &DbMode, input: &str, multiple_ok: bool, replace_ref: bool, max_size: i64, otherfeatures: bool) -> HResult<Vec<Vf>> {
    let core: &crate::dbcore::Core = match (otherfeatures, &db.ofeat) {
        (true, Some(o)) => o,
        _ => &db.core,
    };
    let of = otherfeatures && db.ofeat.is_some();
    let mut h = re(r"\(.+\):").replace(input, ":").into_owned();
    h = re(r"\(p\..+\)").replace(&h, "").into_owned();
    let Some(c) = re(r"(?i)^([^:]+):.*?([cgmnrp]?)\.?(.*?[*\-0-9]+.*)$").captures(&h) else {
        return throw(format!("Could not parse the HGVS notation {h}"));
    };
    let mut reference = c[1].to_string();
    let typ = c[2].to_string();
    let mut desc = c[3].to_string();
    if re(r"(\-\?_.+\?)|(\(\?_.+\))").is_match(&desc) {
        return throw("HGVS notation for variation with unknown location is not supported");
    }
    if re(r"\(.+_.+\)ins|ins\(?\d+\)?").is_match(&desc) {
        return throw(format!("HGVS notation for insertion '{desc}' is not supported"));
    }
    if re(r"\(.+\)").is_match(&desc) {
        let c2 = re(r"(.+?)(\(.+\))").captures(&desc).map(|c| (c[1].to_string(), c[2].to_string()));
        if let Some((d, extra)) = c2 {
            if extra != "(p.=)" {
                return throw(format!("Could not parse the HGVS notation {h} - can't interpret '{extra}'"));
            }
            desc = d;
        }
    }
    if re(r"^ENS|^LRG_\d+").is_match(&reference) {
        reference = re(r"\.\d+").replace_all(&reference, "").into_owned();
    }
    let comp = Comp { hgvs: &h, reference: &reference, typ: &typ, desc: &desc, replace_ref };
    let tr = |id: i64| -> HResult<Option<crate::transcript::Transcript>> { db.transcript_by_dbid_in(of, id).map_err(HgvsErr::Throw) };
    let collect = |ids: Vec<i64>| -> HResult<Vec<crate::transcript::Transcript>> {
        let mut v = Vec::new();
        for id in ids {
            if let Some(t) = tr(id)? {
                v.push(t);
            }
        }
        Ok(v)
    };
    let dberr = HgvsErr::Throw;
    let lt = typ.to_ascii_lowercase();
    if lt == "c" || lt == "n" {
        let found = core.transcript_id_by_stable_id(&reference).map_err(dberr)?;
        let mut trs = Vec::new();
        if found.is_none() && (reference.contains("NM_") || reference.contains("XM_")) {
            trs = collect(core.transcript_ids_by_external_name(&reference, None).map_err(dberr)?)?;
        }
        match found {
            Some(id) => trs.extend(tr(id)?),
            None => {
                let g = collect(core.gene_transcript_ids(&reference).map_err(dberr)?)?;
                trs.extend(if multiple_ok { g } else { pick_likely(g) });
            }
        }
        if trs.is_empty() {
            return throw(format!("Could not get a Transcript object for '{reference}'"));
        }
        let mut results = Vec::new();
        let mut errors: Vec<HgvsErr> = Vec::new();
        for t in &trs {
            let r = (|| {
                let (s, e, strand) = transcript_position(&desc, t)?;
                let (ra, aa) = hgvs_alleles(&h)?;
                from_components(db, &comp, Some(&t.chrom), ra, aa, s, e, strand)
            })();
            match r {
                Ok(v) => results.push(v),
                Err(e) => {
                    if !errors.iter().any(|x| x.msg() == e.msg()) {
                        errors.push(e);
                    }
                }
            }
        }
        if results.is_empty() {
            return throw(errors.iter().map(|e| e.text()).collect::<Vec<_>>().join("\n"));
        }
        return Ok(if multiple_ok { results } else { results.into_iter().take(1).collect() });
    }
    if lt == "g" || lt == "m" {
        let gc = re(r"^([\-*]?\d+)((?:[+\-]\d+)?)(?:_([\-*]?\d+)((?:[+\-]\d+)?))?").captures(&desc);
        let start = gc.as_ref().and_then(|c| c.get(1)).map(|m| pnum(m.as_str())).unwrap_or(0);
        let end = gc.as_ref().and_then(|c| c.get(3)).map(|m| pnum(m.as_str())).filter(|&e| e != 0).unwrap_or(start);
        if end - start >= max_size {
            return throw(format!("Region requested must be smaller than {max_size}"));
        }
        let chr = core.region(&reference).map(|r| r.name.clone());
        let (ra, aa) = hgvs_alleles(&h)?;
        return Ok(vec![from_components(db, &comp, chr.as_deref(), ra, aa, start, end, 1)?]);
    }
    if lt == "p" {
        if re(r"[A-Za-z]+[0-9]+[A-Za-z]+fs").is_match(&desc) {
            return throw("Frameshifts are not supported for HGVS protein input");
        }
        let found = core.transcript_id_by_translation_stable_id(&reference).map_err(dberr)?;
        let mut trs = Vec::new();
        if found.is_none() && ["NP", "XP", "NM"].iter().any(|x| reference.contains(x)) {
            trs = collect(core.transcript_ids_by_external_name(&reference, None).map_err(dberr)?)?;
        }
        match found {
            Some(id) => trs.extend(tr(id)?),
            None if reference.contains("ENST") => {
                if let Some(id) = core.transcript_id_by_stable_id(&reference).map_err(dberr)? {
                    trs.extend(tr(id)?);
                }
            }
            None => {
                trs.extend(collect(core.transcript_ids_by_external_name(&reference, Some("Uniprot/SWISSPROT")).map_err(dberr)?)?);
                if trs.is_empty() {
                    trs.extend(collect(core.gene_transcript_ids(&reference).map_err(dberr)?)?);
                }
            }
        }
        if trs.is_empty() {
            return throw(format!("Could not get a Transcript object for '{reference}'"));
        }
        let mut results = Vec::new();
        let mut errors: Vec<HgvsErr> = Vec::new();
        let push_err = |e: HgvsErr, errors: &mut Vec<HgvsErr>| {
            if !errors.iter().any(|x| x.msg() == e.msg()) {
                errors.push(e);
            }
        };
        for t in &trs {
            let poss = if desc.ends_with("del") { protein_position_del(db, &desc, t) } else { protein_position(db, &desc, &reference, t) };
            let poss = match poss {
                Ok(p) if p.len() > 1 && !multiple_ok => {
                    push_err(HgvsErr::Throw(format!("Could not uniquely determine nucleotide change from {h}")), &mut errors);
                    continue;
                }
                Ok(p) => p,
                Err(e) => {
                    push_err(e, &mut errors);
                    continue;
                }
            };
            for (r, a, s, e, strand) in poss {
                match from_components(db, &comp, Some(&t.chrom), Some(r), Some(a), s, e, strand) {
                    Ok(v) => results.push(v),
                    Err(e) => push_err(e, &mut errors),
                }
            }
        }
        if results.is_empty() {
            return throw(errors.iter().map(|e| e.text()).collect::<Vec<_>>().join("\n"));
        }
        return Ok(if multiple_ok { results } else { results.into_iter().take(1).collect() });
    }
    throw(format!("HGVS type {typ} not recognised for {h}"))
}
