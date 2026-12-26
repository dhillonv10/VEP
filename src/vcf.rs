//! VCF input with VEP's allele normalisation (Parser::VCF +
//! Parser::post_process_vfs + minimise_alleles for biallelic indels).

#[derive(Clone, Debug)]
pub struct Variant {
    pub chrom: String,
    pub id: Option<String>,
    pub start: i64,
    pub end: i64,
    /// Reference allele as VEP stores it ('-' when empty).
    pub ref_allele: String,
    pub alts: Vec<String>,
    /// ref/alt1/alt2 after trimming.
    pub allele_string: String,
    /// Untrimmed VCF alleles joined with '/'.
    pub original_allele_string: String,
    pub minimised: bool,
    /// Original VCF columns.
    pub fields: Vec<String>,
    /// Why this record is passed through without annotation.
    pub skip: Option<String>,
}

fn trim_sequences(r: &str, a: &str, mut start: i64, mut end: i64) -> (String, String, i64, i64) {
    let (mut r, mut a) = (r.to_string(), a.to_string());
    while !r.is_empty() && !a.is_empty() && r.as_bytes()[0] == a.as_bytes()[0] {
        r.remove(0);
        a.remove(0);
        start += 1;
    }
    while !r.is_empty() && !a.is_empty() && r.as_bytes()[r.len() - 1] == a.as_bytes()[a.len() - 1] {
        r.pop();
        a.pop();
        end -= 1;
    }
    if r.is_empty() {
        r = "-".into();
    }
    if a.is_empty() {
        a = "-".into();
    }
    (r, a, start, end)
}

fn is_symbolic(r: &str, alts: &[String], info: &str) -> bool {
    let all = format!("{r}{}", alts.concat());
    if all.bytes().all(|b| b"ACGT".contains(&b)) {
        return false;
    }
    if info.split(';').any(|kv| kv.starts_with("SVTYPE=")) {
        return true;
    }
    alts.iter().any(|a| {
        let b = a.as_bytes();
        (a.contains('<') && a.contains('>'))
            || a.contains('[')
            || a.contains(']')
            || (b.first() == Some(&b'.') && b.len() > 1)
            || (b.last() == Some(&b'.') && b.len() > 1)
    })
}

pub fn parse_record(line: &str) -> Option<Variant> {
    let fields: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
    if fields.len() < 5 {
        return None;
    }
    let chrom = fields[0].clone();
    let pos: i64 = fields[1].parse().ok()?;
    let id = if fields[2] == "." || fields[2].is_empty() { None } else { Some(fields[2].split(';').next().unwrap().to_string()) };
    let mut r = fields[3].to_uppercase();
    let mut alts: Vec<String> = fields[4].split(',').map(|s| s.to_uppercase()).collect();
    let info = fields.get(7).cloned().unwrap_or_else(|| ".".into());
    let original = std::iter::once(r.clone()).chain(alts.iter().cloned()).collect::<Vec<_>>().join("/");
    let mut v = Variant {
        chrom,
        id,
        start: pos,
        end: pos + r.len() as i64 - 1,
        ref_allele: String::new(),
        alts: vec![],
        allele_string: String::new(),
        original_allele_string: original.clone(),
        minimised: false,
        fields,
        skip: None,
    };
    if alts[0] == "." {
        return None; // non-variant sites are skipped, as VEP does by default
    }
    if is_symbolic(&r, &alts, &info) {
        v.skip = Some("structural/symbolic alleles are not supported yet".into());
        v.ref_allele = r;
        v.alts = alts;
        return Some(v);
    }
    let is_indel = alts.iter().any(|a| a.starts_with('D') || a.starts_with('I') || a.len() != r.len());
    let mut start = pos;
    if alts.len() > 1 {
        if is_indel {
            let firsts: std::collections::HashSet<u8> = std::iter::once(&r)
                .chain(alts.iter())
                .filter(|a| !a.contains('*'))
                .map(|a| a.as_bytes()[0])
                .collect();
            if firsts.len() == 1 {
                r = if r.len() > 1 { r[1..].to_string() } else { "-".into() };
                start += 1;
                alts = alts
                    .into_iter()
                    .map(|a| {
                        if a.contains('*') {
                            a
                        } else if a.len() > 1 {
                            a[1..].to_string()
                        } else {
                            "-".into()
                        }
                    })
                    .collect();
            }
        }
    } else if is_indel && r.as_bytes()[0] == alts[0].as_bytes()[0] {
        r = if r.len() > 1 { r[1..].to_string() } else { "-".into() };
        alts[0] = if alts[0].len() > 1 { alts[0][1..].to_string() } else { "-".into() };
        start += 1;
    }
    v.start = start;
    v.ref_allele = r;
    v.alts = alts;
    v.allele_string = std::iter::once(v.ref_allele.clone()).chain(v.alts.iter().cloned()).collect::<Vec<_>>().join("/");

    // post_process_vfs: minimise non-minimised biallelic indels
    let orig: Vec<&str> = original.split('/').collect();
    let non_min = !original.contains('-') && orig[1..].iter().any(|a| a.len() != orig[0].len());
    if non_min && v.alts.len() == 1 {
        let (nr, na, ns, ne) = trim_sequences(&v.ref_allele, &v.alts[0], v.start, v.end);
        v.ref_allele = nr;
        v.alts = vec![na];
        v.start = ns;
        v.end = ne;
        v.allele_string = format!("{}/{}", v.ref_allele, v.alts[0]);
        v.minimised = true;
    }
    Some(v)
}

/// SO variant class (Utils::Sequence::SO_variation_class).
pub fn so_variation_class(allele_string: &str) -> &'static str {
    let parts: Vec<&str> = allele_string.split('/').collect();
    let single = |a: &str| a.len() == 1 && a.as_bytes()[0].is_ascii_uppercase();
    if parts.len() > 1 && parts.iter().all(|a| single(a)) {
        return "SNV";
    }
    let word = |a: &str| !a.is_empty() && a.bytes().all(|b| b.is_ascii_uppercase());
    if parts.len() > 1 {
        let (r, alts) = (parts[0], &parts[1..]);
        if r == "-" {
            if alts.iter().all(|a| word(a) || a.contains("INS")) {
                return "insertion";
            }
        } else if word(r) {
            if alts.iter().all(|a| a.contains('-') || a.contains("DEL")) {
                return "deletion";
            }
            if alts.iter().all(|a| word(a)) {
                return if alts.iter().all(|a| a.len() == r.len()) { "substitution" } else { "indel" };
            }
        }
    }
    "sequence_alteration"
}

/// Display term used by `var_class` ("SNP" for SNVs).
pub fn var_class_display(so: &str) -> &'static str {
    match so {
        "SNV" => "SNP",
        "insertion" => "insertion",
        "deletion" => "deletion",
        "substitution" => "substitution",
        "indel" => "indel",
        _ => "sequence_alteration",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(r: &str, a: &str) -> Variant {
        parse_record(&format!("1\t100\t.\t{r}\t{a}\t.\t.\t.")).unwrap()
    }

    #[test]
    fn normalisation() {
        let v = rec("AT", "A");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 101, "T/-"));
        let v = rec("A", "AT");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 100, "-/T"));
        let v = rec("ATG", "AG");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 101, "T/-"));
        let v = rec("ATG", "ACG");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (100, 102, "ATG/ACG"));
        let v = rec("ATT", "A,AT");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 102, "TT/-/T"));
        assert_eq!(so_variation_class("T/-"), "deletion");
        assert_eq!(so_variation_class("-/T"), "insertion");
        assert_eq!(so_variation_class("A/G"), "SNV");
        assert_eq!(so_variation_class("TT/-/T"), "sequence_alteration");
        assert_eq!(so_variation_class("AT/GC"), "substitution");
        assert_eq!(so_variation_class("AT/GCC"), "indel");
    }
}
