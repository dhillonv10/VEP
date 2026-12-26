//! Score lookups from tabix files: CADD.

use super::tabixdata::{get_data, Rec, TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("CADD", cadd), ("REVEL", revel), ("AlphaMissense", alpha_missense), ("MPC", mpc), ("ClinPred", clinpred),
        ("BayesDel", bayesdel),
        ("FATHMM_MKL", fathmm_mkl),
        ("MTR", mtr),
        ("CAPICE", capice),
        ("EVE", eve),
        ("VARITY", varity),
        ("PrimateAI", primate_ai),
        ("dbscSNV", dbscsnv),
        ("gnomADc", gnomadc),
    ]
}

fn assembly(cfg: &Config) -> Option<String> {
    super::init_assembly(cfg).map(String::from)
}

// ------------------------------------------------------------------ CADD

const CADD_COLS: &[(&str, &str, &str)] = &[
    ("PHRED", "CADD_PHRED", "PHRED-like scaled CADD score."),
    ("RawScore", "CADD_RAW", "Raw CADD score."),
    ("CADD-SV_PHRED-score", "CADD_PHRED", "PHRED-like scaled CADD score."),
    ("CADD-SV_Raw-score", "CADD_RAW", "Raw CADD score."),
];
const NON_COMMERCIAL: &str = "CADD is only available here for non-commercial use. See CADD website for more information.";

struct Cadd {
    files: Vec<(TabixFile, Vec<String>)>,
    header: Vec<(String, String)>,
    non_sv_ann_file: bool,
    force_annotate: bool,
}

fn cadd(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let mut files = Vec::new();
    let mut non_sv = false;
    let force;
    if h.is_empty() {
        files = params.iter().filter(|p| p.as_str() != "1").cloned().collect();
        force = params.last().is_some_and(|p| p == "1");
    } else {
        for (k, v) in &h {
            if k == "force_annotate" {
                continue;
            }
            files.push(v.clone());
            if k == "snv" || k == "indels" {
                non_sv = true;
            }
        }
        force = h.get("force_annotate").is_some_and(|v| crate::perl::truthy(Some(v)));
    }
    if files.is_empty() {
        return Err("\nERROR: No CADD files specified\nTip: Add a file after command, example:\nvep ... --plugin CADD,/FULL_PATH_TO_CADD_FILE/whole_genome_SNVs.tsv.gz\n".into());
    }
    let mut opened = Vec::new();
    for f in &files {
        opened.push(TabixFile::open(f)?);
    }
    if force {
        eprintln!("WARNING: Using snv and/or indels CADD annotation file with structural variant can increase run time exponentially. Consider creating separate input files for SNV/indels and SV and use appropriate CADD annotation file.");
    }
    let asm = assembly(cfg);
    let mut header: Vec<(String, String)> = Vec::new();
    let mut out = Vec::new();
    for t in opened {
        if let Some(a) = &asm {
            if !t.header.iter().any(|l| l.contains(a.as_str())) {
                return Err(format!("\nERROR: Assembly is {a} but CADD file does not contain {a} in header.\n"));
            }
        }
        let Some(cols) = t.header.iter().rev().find(|l| l.starts_with("#Chrom")) else {
            return Err("'#Chrom' was not found on header".into());
        };
        let cols: Vec<String> = cols.split('\t').map(String::from).collect();
        let mut ok = false;
        for c in &cols {
            if let Some((_, name, desc)) = CADD_COLS.iter().find(|(k, _, _)| k == c) {
                ok = true;
                let d = format!("{desc} {NON_COMMERCIAL}");
                match header.iter_mut().find(|(n, _)| n == name) {
                    Some(e) => e.1 = d,
                    None => header.push((name.to_string(), d)),
                }
            }
        }
        if !ok {
            return Err(format!("\nERROR: {} does not have a known column to be included", t.path));
        }
        out.push((t, cols));
    }
    Ok(Box::new(Cadd { files: out, header, non_sv_ann_file: non_sv, force_annotate: force }))
}

struct CaddRec {
    r: String,
    alt: String,
    start: i64,
    result: Vec<(String, String)>,
}

impl Plugin for Cadd {
    fn name(&self) -> &str {
        "CADD"
    }
    fn header(&self) -> Vec<(String, String)> {
        self.header.clone()
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["VariationFeature", "StructuralVariationFeature"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let (start, end, allele, r);
        if !vf.is_sv() {
            start = vf.start;
            end = vf.end;
            let a = p.a.allele.clone();
            if a.is_empty() || !a.bytes().all(|c| b"ACGT-".contains(&c)) {
                return Out::none();
            }
            allele = Some(a);
            r = vf.ref_allele();
        } else {
            if self.non_sv_ann_file && !self.force_annotate {
                return Out::none();
            }
            start = vf.start - 1;
            end = vf.end;
            allele = match vf.class_so_term().as_str() {
                "insertion" => Some("INS".to_string()),
                "deletion" => Some("DEL".to_string()),
                "duplication" => Some("DUP".to_string()),
                _ => None,
            };
            r = "-".to_string();
        }
        let mut data: Vec<CaddRec> = Vec::new();
        for (f, cols) in &self.files {
            data.extend(get_data(std::slice::from_ref(f), &vf.chr, start - 2, end, |l, _| Some(parse_cadd(l, cols))));
        }
        if data.len() > 100000 && !self.force_annotate {
            eprintln!(
                "WARNING: too many match found ({}) for CADD variant with location {}_{}_{}. No CADD annotation will be made. Make sure you are not using SNVs/Indels CADD annotation file with structural variant as input. If you still want to annotate please use force_annotate=1.",
                data.len(),
                vf.chr,
                start,
                end
            );
            return Out::none();
        }
        let Some(allele) = allele else {
            // trim_sequences throws on the undefined allele
            return if data.is_empty() { Out::none() } else { Out::Error("Missing reference or alternate sequence".into()) };
        };
        let a_as = format!("{r}/{allele}");
        for d in data {
            let b_as = format!("{}/{}", d.r, d.alt);
            if !crate::colocated::matched_variant_alleles(&a_as, start, vf.strand, &b_as, d.start, 1).is_empty() {
                return Out::Fields(d.result.into_iter().map(|(k, v)| (k, V::S(v))).collect());
            }
        }
        Out::none()
    }
}

fn parse_cadd(line: &str, cols: &[String]) -> CaddRec {
    let vals: Vec<&str> = line.split('\t').collect();
    let get = |k: &str| cols.iter().position(|c| c == k).and_then(|i| vals.get(i).copied()).filter(|v| crate::perl::truthy(Some(v)));
    let mut s: i64 = get("Pos").or(get("Start")).and_then(|v| v.parse().ok()).unwrap_or(0);
    let mut r = get("Ref").unwrap_or("-").to_string();
    let mut alt = get("Alt").or(get("Type")).unwrap_or("").to_string();
    let mut result: Vec<(String, String)> = Vec::new();
    for (k, name, _) in CADD_COLS {
        if let Some(i) = cols.iter().position(|c| c == k) {
            let v = vals.get(i).copied().unwrap_or("").to_string();
            match result.iter_mut().find(|(n, _)| n == name) {
                Some(e) => e.1 = v,
                None => result.push((name.to_string(), v)),
            }
        }
    }
    if alt.len() != r.len() && !r.is_empty() && !alt.is_empty() && r.as_bytes()[0] == alt.as_bytes()[0] {
        s += 1;
        r = r[1..].to_string();
        alt = alt[1..].to_string();
        if r.is_empty() {
            r = "-".into();
        }
        if alt.is_empty() {
            alt = "-".into();
        }
    }
    CaddRec { r, alt, start: s, result }
}

/// BaseVepTabixPlugin::files: file\d+ parameters, else parameters that
/// end in .gz or exist.
pub fn files_from_params(params: &[String]) -> Vec<String> {
    let h = params_to_hash(params).unwrap_or_default();
    let mut keys: Vec<&String> = h.keys().filter(|k| k.starts_with("file") && k[4..].starts_with(|c: char| c.is_ascii_digit())).collect();
    keys.sort();
    let mut files: Vec<String> = keys.into_iter().map(|k| h[k].clone()).collect();
    if files.is_empty() {
        files = params.iter().filter(|p| p.ends_with(".gz") || std::path::Path::new(p.as_str()).exists()).cloned().collect();
    }
    files
}

/// A record with a position and a result hash, as most score plugins parse.
#[derive(Clone, Debug, Default)]
pub struct ScoreRec {
    pub start: i64,
    pub end: i64,
    pub r: String,
    pub alt: String,
    /// other parsed values (transcript ids, amino acids, ...)
    pub extra: Vec<String>,
    pub result: Vec<(String, V)>,
}

impl Rec for ScoreRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

fn fields(result: &[(String, V)]) -> Out {
    Out::Fields(result.to_vec())
}

/// A parsed value: Some -> the string, None -> undef.
pub fn pv(v: Option<&str>) -> V {
    match v {
        Some(x) => V::S(x.to_string()),
        None => V::Undef,
    }
}

/// Trims a shared first base off an indel (the VCF-style padding most score
/// files carry): `if(length($alt) != length($ref))`.
pub fn trim_first_base(start: &mut i64, r: &mut String, alt: &mut String) {
    if alt.len() != r.len() && !r.is_empty() && !alt.is_empty() && r.as_bytes()[0] == alt.as_bytes()[0] {
        *start += 1;
        *r = r[1..].to_string();
        *alt = alt[1..].to_string();
        if r.is_empty() {
            *r = "-".into();
        }
        if alt.is_empty() {
            *alt = "-".into();
        }
    }
}

// ----------------------------------------------------------------- REVEL

struct Revel {
    src: TabixSource<ScoreRec>,
    cols: usize,
    no_match: bool,
    grch37: bool,
}

fn revel(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let (file, no_match) = if h.is_empty() {
        (params.first().cloned().unwrap_or_default(), params.get(1).cloned())
    } else {
        (h.get("file").cloned().unwrap_or_default(), h.get("no_match").cloned())
    };
    let mut src = TabixSource::open(&[file.clone()])?.no_expand();
    src.user_params(&h);
    let headers: Vec<String> = src.files[0].header.last().map(|l| l.trim_start_matches('#').split_whitespace().map(String::from).collect()).unwrap_or_default();
    if headers.is_empty() {
        return Err(format!("ERROR: Could not read headers from {file}\n"));
    }
    let n = headers.len();
    if n != 7 && n != 8 && n != 9 {
        return Err("ERROR: Column count must be 8 or 9 for REVEL files with GRCh38 positions or 7 for REVEL files with GRCh37 positions only .\n".into());
    }
    let Some(asm) = super::init_assembly(cfg).or(cfg.s("human_assembly")).map(String::from) else {
        return Err("specify assembly using --assembly [assembly]\n".into());
    };
    let want = match asm.as_str() {
        "GRCh37" => Some("hg19_pos"),
        "GRCh38" => Some("grch38_pos"),
        _ => None,
    };
    if !want.is_some_and(|w| headers.iter().any(|x| x == w)) {
        return Err(format!("ERROR: Assembly is {asm} but REVEL file does not contain {} in header.\n", want.unwrap_or("")));
    }
    let grch37 = super::init_assembly(cfg).is_some_and(|a| a.contains("37"));
    Ok(Box::new(Revel { src, cols: n, no_match: no_match.is_some_and(|v| crate::perl::truthy(Some(&v))), grch37 }))
}

impl Plugin for Revel {
    fn name(&self) -> &str {
        "REVEL"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("REVEL".into(), "Rare Exome Variant Ensemble Learner".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let cols = self.cols;
        let parse = move |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            match cols {
                8 | 9 => Some(ScoreRec {
                    r: g(3),
                    alt: g(4),
                    // start_grch37, start_grch38, altaa, transcript_ids
                    extra: vec![g(1), g(2), g(6), if v.len() > 8 { g(8) } else { String::new() }],
                    result: vec![("REVEL".into(), pv(v.get(7).copied()))],
                    ..Default::default()
                }),
                7 => Some(ScoreRec { r: g(2), alt: g(3), extra: vec![g(1), String::new(), g(5), String::new()], result: vec![("REVEL".into(), pv(v.get(6).copied()))], ..Default::default() }),
                _ => None,
            }
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let pep = p.peptides().1.unwrap_or_default();
        for d in data {
            let pos = crate::perl::num(if self.grch37 { &d.extra[0] } else { &d.extra[1] }) as i64;
            if !p.vf_matches(&d.r, &d.alt, pos) {
                continue;
            }
            if !d.extra[3].is_empty() && !self.no_match {
                for id in d.extra[3].split(';') {
                    if id == t.id && d.extra[2] == pep {
                        return fields(&d.result);
                    }
                }
            } else if d.extra[2] == pep {
                return fields(&d.result);
            }
        }
        Out::none()
    }
}

// --------------------------------------------------------- AlphaMissense

struct AlphaMissense {
    src: TabixSource<ScoreRec>,
    colnames: Vec<String>,
    cols: Vec<String>,
    transcript_match: bool,
    json: bool,
}

fn alpha_missense(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file") else {
        return Err("\n  ERROR: No file specified\nTry using 'file=path/to/file.tsv.gz'\n".into());
    };
    let mut src = TabixSource::open(&[file.clone()])?.no_expand();
    src.user_params(&h);
    let am = |c: &str| if c.starts_with("am_") { c.to_string() } else { format!("am_{c}") };
    let colnames: Vec<String> = src.files[0].columns().into_iter().skip(4).map(|c| am(&c)).collect();
    let spec = h.get("cols").filter(|c| crate::perl::truthy(Some(c))).cloned().unwrap_or_else(|| "am_pathogenicity:am_class".into());
    let cols: Vec<String> = if spec == "all" { colnames.clone() } else { spec.split(':').map(am).collect() };
    let invalid: Vec<&String> = cols.iter().filter(|c| !colnames.contains(c)).collect();
    if !invalid.is_empty() {
        return Err(format!(
            "\n\n  The following columns were not found in file header: {}\n\n  Valid columns are: {}\n",
            invalid.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", "),
            colnames.join(", ")
        ));
    }
    Ok(Box::new(AlphaMissense {
        src,
        colnames,
        cols,
        transcript_match: h.get("transcript_match").is_some_and(|v| crate::perl::truthy(Some(v))),
        json: cfg.s("output_format") == Some("json") || cfg.on("json") || cfg.on("rest"),
    }))
}

impl Plugin for AlphaMissense {
    fn name(&self) -> &str {
        "AlphaMissense"
    }
    fn header(&self) -> Vec<(String, String)> {
        let suffix = format!("column from {}", self.src.files[0].path);
        self.cols
            .iter()
            .map(|k| {
                let d = match k.as_str() {
                    "am_pathogenicity" => format!("Continuous AlphaMissense score between 0 and 1 which can be interpreted as the predicted probability of the variant being pathogenic; {suffix}"),
                    "am_class" => format!("The AlphaMissense thresholds are: 'Likely benign' if score < 0.34, 'Likely pathogenic' if score > 0.564, 'ambiguous' otherwise -- see doi.org/10.1126/science.adg7492 for details; {suffix}"),
                    "am_protein_variant" => format!("Amino acid change used in AlphaMissense prediction; {suffix}"),
                    "am_uniprot_id" => format!("Protein isoform used in AlphaMissense prediction; {suffix}"),
                    "am_transcript_id" => format!("Transcript sequence in AlphaMissense prediction; {suffix}"),
                    _ => suffix.clone(),
                };
                (k.clone(), d)
            })
            .collect()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let colnames = self.colnames.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let mut start = crate::perl::num(v.get(1).copied().unwrap_or("")) as i64;
            let mut r = v.get(2).copied().unwrap_or("").to_string();
            let mut alt = v.get(3).copied().unwrap_or("").to_string();
            trim_first_base(&mut start, &mut r, &mut alt);
            let result = colnames.iter().enumerate().map(|(i, c)| (c.clone(), pv(v.get(4 + i).copied()))).collect();
            Some(ScoreRec { start, end: start, r, alt, result, ..Default::default() })
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let (rp, ap) = p.peptides();
        let tl = p.a.r.translation_start;
        for d in data {
            let get = |k: &str| d.result.iter().find(|(n, _)| n == k).and_then(|(_, v)| match v {
                V::S(s) => Some(s.as_str()),
                _ => None,
            });
            let pvar = get("am_protein_variant").unwrap_or("");
            // _aminoacid_changes_match
            let ok = (|| {
                if pvar.is_empty() {
                    return false;
                }
                let (r0, a0) = (&pvar[..1], &pvar[pvar.len() - 1..]);
                let pos = if pvar.len() >= 2 { &pvar[1..pvar.len() - 1] } else { "" };
                match (&rp, &ap, tl) {
                    (Some(r), Some(a), Some(t)) => t.to_string() == pos && r == r0 && a == a0,
                    _ => false,
                }
            })();
            if !ok {
                continue;
            }
            if self.transcript_match {
                let mut id = get("am_transcript_id").unwrap_or("").to_string();
                while let Some(i) = id.find(|c: char| c == '.').filter(|&i| id[i + 1..].starts_with(|c: char| c.is_ascii_digit())) {
                    id.replace_range(i..i + 2, "");
                }
                if id != t.id {
                    continue;
                }
            }
            if p.vf_matches(&d.r, &d.alt, d.start) {
                let res: Vec<(String, V)> = self.cols.iter().map(|c| (c.clone(), pv(get(c)))).collect();
                return if self.json {
                    Out::Fields(vec![("AlphaMissense".into(), V::H(res))])
                } else {
                    fields(&res)
                };
            }
        }
        Out::none()
    }
}

// ------------------------------------------------------------ MPC, ClinPred

const MISSENSE_LIKE: &[&str] = &["missense_variant", "stop_lost", "stop_gained", "start_lost"];

struct Mpc {
    src: TabixSource<ScoreRec>,
}

fn mpc(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut src = TabixSource::open_lazy(&files_from_params(&params)).no_expand();
    src.user_params(&params_to_hash(&params)?);
    Ok(Box::new(Mpc { src }))
}

impl Plugin for Mpc {
    fn name(&self) -> &str {
        "MPC"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("MPC".into(), "MPC score".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !MISSENSE_LIKE.iter().any(|t| p.has_term(t)) {
            return Out::none();
        }
        let vf = p.vf;
        if vf.start != vf.end {
            return Out::none();
        }
        let mut allele = p.a.allele.clone();
        if vf.strand < 0 {
            allele = crate::seq::revcomp(&allele);
        }
        if !(allele.len() == 1 && b"ACGT".contains(&allele.as_bytes()[0])) {
            return Out::none();
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let parse = |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let pos = crate::perl::num(v.get(1).copied().unwrap_or("")) as i64;
            Some(ScoreRec {
                start: pos,
                end: pos,
                alt: v.get(3).copied().unwrap_or("").to_string(),
                extra: vec![v.get(5).copied().unwrap_or("").to_string()],
                result: vec![("MPC".into(), pv(v.last().copied()))],
                ..Default::default()
            })
        };
        let data = match self.src.get_data(&vf.chr, vf.start, vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        match data.into_iter().find(|d| d.start == vf.start && d.alt == allele && d.extra[0] == t.id) {
            Some(d) => fields(&d.result),
            None => Out::none(),
        }
    }
}

struct ClinPred {
    src: TabixSource<ScoreRec>,
}

fn clinpred(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let file = if h.is_empty() { params.first().cloned().unwrap_or_default() } else { h.get("file").cloned().unwrap_or_default() };
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&h);
    Ok(Box::new(ClinPred { src }))
}

impl Plugin for ClinPred {
    fn name(&self) -> &str {
        "ClinPred"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("ClinPred".into(), "Prediction tool to identify disease-relevant nonsynonymous single-nucleotide variants".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !MISSENSE_LIKE.iter().any(|t| p.has_term(t)) {
            return Out::none();
        }
        let allele = &p.a.allele;
        if !(allele.len() == 1 && b"ACGT".contains(&allele.as_bytes()[0])) {
            return Out::none();
        }
        let (s, e) = (p.vf.start.min(p.vf.end), p.vf.start.max(p.vf.end));
        let parse = |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let pos = crate::perl::num(v.get(1).copied().unwrap_or("")) as i64;
            Some(ScoreRec {
                start: pos,
                end: pos,
                alt: v.get(3).copied().unwrap_or("").to_string(),
                result: vec![("ClinPred".into(), pv(v.get(4).copied()))],
                ..Default::default()
            })
        };
        let data = match self.src.get_data(&p.vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        match data.into_iter().find(|d| &d.alt == allele && d.start == s && d.end == e) {
            Some(d) => fields(&d.result),
            None => Out::none(),
        }
    }
}

fn snv_allele(p: &Pctx) -> Option<String> {
    let mut a = p.a.allele.clone();
    if p.vf.strand < 0 {
        a = crate::seq::revcomp(&a);
    }
    (a.len() == 1 && b"ACGT".contains(&a.as_bytes()[0])).then_some(a)
}

fn col<'a>(v: &[&'a str], i: usize) -> Option<&'a str> {
    v.get(i).copied()
}

fn num_col(v: &[&str], i: usize) -> i64 {
    crate::perl::num(v.get(i).copied().unwrap_or("")) as i64
}

// -------------------------------------------------------------- BayesDel

struct BayesDel {
    src: TabixSource<ScoreRec>,
}

fn bayesdel(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let mut files = Vec::new();
    if let Some(f) = h.get("file") {
        if !std::path::Path::new(f).exists() {
            return Err("ERROR: BayesDel file not not found!\n".into());
        }
        files.push(f.clone());
    }
    let src = TabixSource::open(&files)?.no_expand();
    if src.files.first().is_none_or(|f| f.header.is_empty()) {
        return Err(format!("ERROR: Could not read headers from {}\n", h.get("file").map(|s| s.as_str()).unwrap_or("")));
    }
    Ok(Box::new(BayesDel { src }))
}

impl Plugin for BayesDel {
    fn name(&self) -> &str {
        "BayesDel"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("BayesDel".into(), "Deleteriousness meta-score".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let (s, e) = (vf.start.min(vf.end), vf.start.max(vf.end));
        let (mut r, mut a) = (vf.ref_allele(), p.a.allele.clone());
        if vf.strand == -1 {
            r = crate::seq::revcomp(&r);
            a = crate::seq::revcomp(&a);
        }
        let parse = |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let pos = num_col(&v, 1);
            Some(ScoreRec { start: pos, end: pos, r: col(&v, 2).unwrap_or("").into(), alt: col(&v, 3).unwrap_or("").into(), result: vec![("BayesDel".into(), pv(col(&v, 4)))], ..Default::default() })
        };
        match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => match d.into_iter().find(|d| d.start == s && d.r == r && d.alt == a) {
                Some(d) => fields(&d.result),
                None => Out::none(),
            },
            Err(e) => Out::Die(e),
        }
    }
}

// ------------------------------------------------------------ FATHMM_MKL

struct FathmmMkl {
    src: TabixSource<ScoreRec>,
}

fn fathmm_mkl(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Ok(Box::new(FathmmMkl { src: TabixSource::open_lazy(&files_from_params(&params)).no_expand() }))
}

impl Plugin for FathmmMkl {
    fn name(&self) -> &str {
        "FATHMM_MKL"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("FATHMM_MKL_C".into(), "FATHMM-MKL coding score".into()), ("FATHMM_MKL_NC".into(), "FATHMM-MKL non-coding score".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        if vf.start != vf.end {
            return Out::none();
        }
        let (s, e) = (vf.start, vf.end + 1);
        let parse = |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            Some(ScoreRec {
                start: num_col(&v, 1),
                end: num_col(&v, 2) - 1,
                alt: col(&v, 4).unwrap_or("").into(),
                result: vec![("FATHMM_MKL_C".into(), pv(col(&v, 7))), ("FATHMM_MKL_NC".into(), pv(col(&v, 5)))],
                ..Default::default()
            })
        };
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let mut alleles = p.alt_alleles();
        for d in data {
            for a in alleles.iter_mut() {
                // reverse_comp(\$allele) aliases the list: it flips again
                // for every data line
                if vf.strand < 0 {
                    *a = crate::seq::revcomp(a);
                }
                if d.start == s && *a == d.alt {
                    return fields(&d.result);
                }
            }
        }
        Out::none()
    }
}

// ------------------------------------------------------------------- MTR

#[derive(Clone)]
struct MtrRec {
    pos: i64,
    vals: Vec<(String, String)>,
}
impl Rec for MtrRec {
    fn start(&self) -> i64 {
        self.pos
    }
    fn end(&self) -> i64 {
        self.pos
    }
}

struct Mtr {
    src: TabixSource<MtrRec>,
    headers: Vec<String>,
}

fn mtr(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    let src = TabixSource::open(&[file])?;
    if super::init_assembly(cfg) != Some("GRCh37") {
        return Err("Assembly is not GRCh37, MTR only works with GRCh37. \n".into());
    }
    let headers: Vec<String> = src.files[0].header.last().map(|l| l.trim_start_matches('#').split_whitespace().map(String::from).collect()).unwrap_or_default();
    if !headers.iter().any(|h| h == "Genomic_position") {
        return Err("Required header Genomic_position not found.\n".into());
    }
    Ok(Box::new(Mtr { src, headers }))
}

impl Plugin for Mtr {
    fn name(&self) -> &str {
        "MTR"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("MTR".into(), "MTR score".into()),
            ("FDR".into(), "MTR false discovery rate adjusted binomial exact test.".into()),
            ("MTR_centile".into(), "MTR gene-specific percentile".into()),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let Some(allele) = snv_allele(p) else { return Out::none() };
        let Some(t) = p.transcript() else { return Out::none() };
        let headers = self.headers.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<MtrRec> {
            let l = l.trim_end_matches('\r');
            let v: Vec<&str> = l.split('\t').collect();
            let vals: Vec<(String, String)> = headers.iter().enumerate().filter_map(|(i, h)| v.get(i).map(|x| (h.clone(), x.to_string()))).collect();
            let pos = vals.iter().find(|(k, _)| k == "Genomic_position").map(|(_, x)| crate::perl::num(x) as i64).unwrap_or(0);
            Some(MtrRec { pos, vals })
        };
        let data = match self.src.get_data(&vf.chr, vf.start, vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let g = |d: &MtrRec, k: &str| d.vals.iter().find(|(n, _)| n == k).map(|(_, v)| v.clone());
        for d in data {
            if d.pos == vf.start && d.pos == vf.end && g(&d, "alt").as_deref() == Some(&allele) && g(&d, "Feature").as_deref() == Some(t.id.as_str()) {
                let out = ["MTR", "FDR", "MTR_centile"]
                    .iter()
                    .filter_map(|k| g(&d, k).filter(|v| v != ".").map(|v| (k.to_string(), V::S(v))))
                    .collect();
                return Out::Fields(out);
            }
        }
        Out::none()
    }
}

// ---------------------------------------------------------------- CAPICE

struct Capice {
    src: TabixSource<ScoreRec>,
}

fn capice(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let files: Vec<String> = if h.is_empty() { params.clone() } else { h.values().cloned().collect() };
    if files.is_empty() {
        return Err("ERROR: No CAPICE files specified\n".into());
    }
    let mut src = TabixSource::open(&files)?.no_expand();
    src.user_params(&h);
    Ok(Box::new(Capice { src }))
}

/// chrom, start, ref, alt, score with the first base trimmed off indels
fn parse_pos_ref_alt(l: &str, key: &str, score_col: usize) -> ScoreRec {
    let v: Vec<&str> = l.split('\t').collect();
    let mut start = num_col(&v, 1);
    let mut r = col(&v, 2).unwrap_or("").to_string();
    let mut alt = col(&v, 3).unwrap_or("").to_string();
    trim_first_base(&mut start, &mut r, &mut alt);
    ScoreRec { start, end: start, r, alt, result: vec![(key.into(), pv(col(&v, score_col)))], ..Default::default() }
}

impl Plugin for Capice {
    fn name(&self) -> &str {
        "CAPICE"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("CAPICE_SCORE".into(), "CAPICE score to predict the pathogenicity of SNVs and InDels".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let parse = |l: &str, _: &TabixFile| Some(parse_pos_ref_alt(l, "CAPICE_SCORE", 4));
        match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => match d.into_iter().find(|d| p.vf_matches(&d.r, &d.alt, d.start)) {
                Some(d) => fields(&d.result),
                None => Out::none(),
            },
            Err(e) => Out::Die(e),
        }
    }
}

// ------------------------------------------------------------------- EVE

struct Eve {
    src: TabixSource<ScoreRec>,
    class_number: String,
}

fn eve(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let asm = super::init_assembly(cfg).or(cfg.s("human_assembly")).unwrap_or("");
    if asm != "GRCh38" {
        return Err("\nAssembly is not GRCh38, EVE only works with GRCh38. \n".into());
    }
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file") else {
        return Err("\nERROR: No EVE file specified\nTry using 'file=<path-to>/eve_file.vcf.gz'\n".into());
    };
    let src = TabixSource::open(&[file.clone()])?.no_expand();
    let valid = ["10", "20", "25", "30", "40", "50", "60", "70", "75", "80", "90"];
    let class_number = match h.get("class_number") {
        Some(c) if valid.contains(&c.as_str()) => c.clone(),
        Some(c) => {
            return Err(format!("\nERROR: This class_number: '{c}' does not exists.\nTry any of these numbers: {}", valid.join(", ")));
        }
        None => "75".into(),
    };
    Ok(Box::new(Eve { src, class_number }))
}

impl Plugin for Eve {
    fn name(&self) -> &str {
        "EVE"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("EVE_SCORE".into(), "Score from EVE model".into()),
            ("EVE_CLASS".into(), format!("Classification (Benign, Uncertain, or Pathogenic) when setting {}% as uncertain", self.class_number)),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let cn = self.class_number.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let info = col(&v, 7).unwrap_or("");
            // EVE=(.*?);  and  Class75=(.*?)([;]|$)
            let score = info.find("EVE=").and_then(|i| info[i + 4..].find(';').map(|j| info[i + 4..i + 4 + j].to_string()));
            let key = format!("Class{cn}=");
            let class = info.find(&key).map(|i| {
                let r = &info[i + key.len()..];
                r.split(';').next().unwrap_or("").to_string()
            });
            Some(ScoreRec {
                start: num_col(&v, 1),
                r: col(&v, 3).unwrap_or("").into(),
                alt: col(&v, 4).unwrap_or("").into(),
                result: vec![("EVE_SCORE".into(), pv(score.as_deref())), ("EVE_CLASS".into(), pv(class.as_deref()))],
                ..Default::default()
            })
        };
        match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => match d.into_iter().find(|d| p.vf_matches(&d.r, &d.alt, d.start)) {
                Some(d) => fields(&d.result),
                None => Out::none(),
            },
            Err(e) => Out::Die(e),
        }
    }
}

/// Last header line split on whitespace (`[split]` of tabix -h output).
fn ws_headers(f: &TabixFile) -> Vec<String> {
    f.header.last().map(|l| l.trim_start_matches('#').split_whitespace().map(String::from).collect()).unwrap_or_default()
}

/// A line as a hash of its columns.
#[derive(Clone, Debug, Default)]
pub struct ColRec {
    pub pos: i64,
    pub cols: Vec<(String, String)>,
}
impl Rec for ColRec {
    fn start(&self) -> i64 {
        self.pos
    }
    fn end(&self) -> i64 {
        self.pos
    }
}
impl ColRec {
    pub fn get(&self, k: &str) -> Option<&str> {
        self.cols.iter().find(|(n, _)| n == k).map(|(_, v)| v.as_str())
    }
    pub fn parse(line: &str, headers: &[String], pos_col: &str) -> ColRec {
        let line = line.trim_end_matches('\r');
        let v: Vec<&str> = line.split('\t').collect();
        let cols: Vec<(String, String)> = headers.iter().enumerate().filter_map(|(i, h)| v.get(i).map(|x| (h.clone(), x.to_string()))).collect();
        let pos = cols.iter().find(|(k, _)| k == pos_col).map(|(_, x)| crate::perl::num(x) as i64).unwrap_or(0);
        ColRec { pos, cols }
    }
}

// ---------------------------------------------------------------- VARITY

struct Varity {
    src: TabixSource<ScoreRec>,
}

fn varity(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let file = if h.is_empty() { params.first().cloned().unwrap_or_default() } else { h.get("file").cloned().unwrap_or_default() };
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&h);
    if super::init_assembly(cfg) != Some("GRCh37") {
        return Err("Assembly is not GRCh37, VARITY only works with GRCh37. \n".into());
    }
    Ok(Box::new(Varity { src }))
}

impl Plugin for Varity {
    fn name(&self) -> &str {
        "VARITY"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("VARITY_R".into(), "Pathogenicity score predicted by the VARITY_R model, specialized in rare missense variants (MAF < 0.5%)".into()),
            ("VARITY_ER".into(), "Prediction by VARITY_ER model which was specialized in predicting extremely rare missense variants (No Allele count in gnomAD database)".into()),
            ("VARITY_R_LOO".into(), "Pathogenicity score predicted by the VARITY_R model with the Leave-one-variant-out (LOO) strategy.".into()),
            ("VARITY_ER_LOO".into(), "Pathogenicity score predicted by the VARITY_ER model with the Leave-one-variant-out (LOO) strategy.".into()),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let parse = |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            Some(ScoreRec {
                start: num_col(&v, 1),
                r: col(&v, 2).unwrap_or("").into(),
                alt: col(&v, 3).unwrap_or("").into(),
                extra: (5..8).map(|i| col(&v, i).unwrap_or("").to_string()).collect(),
                result: vec![
                    ("VARITY_R".into(), pv(col(&v, 8))),
                    ("VARITY_ER".into(), pv(col(&v, 9))),
                    ("VARITY_R_LOO".into(), pv(col(&v, 10))),
                    ("VARITY_ER_LOO".into(), pv(col(&v, 11))),
                ],
                ..Default::default()
            })
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let (rp, ap) = p.peptides();
        let tl = p.a.r.translation_start.map(|t| t.to_string());
        for d in data {
            let ok = tl.as_deref() == Some(d.extra[0].as_str()) && rp.as_deref() == Some(d.extra[1].as_str()) && ap.as_deref() == Some(d.extra[2].as_str());
            if ok && p.vf_matches(&d.r, &d.alt, d.start) {
                return fields(&d.result);
            }
        }
        Out::none()
    }
}

// ------------------------------------------------------------- PrimateAI

struct PrimateAi {
    src: TabixSource<ScoreRec>,
    cols: (usize, usize, usize),
}

fn primate_ai(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    if file.is_empty() || !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: PrimateAI scores file {file} not found\n"));
    }
    let asm = super::init_assembly(cfg).unwrap_or("");
    let src = TabixSource::open(&[file.clone()])?.no_expand();
    if file.contains("GRCh37") && asm != "GRCh37" {
        return Err("The PrimateAI scores file contains GRCh37 coordinates, but you have not selected the GRCh37 assembly in your input. Please check and try again.\n".into());
    } else if !file.contains("GRCh37") && file.contains("GRCh38") && asm != "GRCh38" {
        return Err("The PrimateAI scores file contains GRCh38 coordinates, but you have not selected the GRCh38 assembly in your input. Please check and try again.\n".into());
    }
    let Some(hl) = src.files[0].header.iter().rev().find(|l| l.starts_with("#chr")) else {
        return Err(format!("ERROR: Could not read headers from {file}\n"));
    };
    let headers: Vec<&str> = hl[1..].split('\t').collect();
    let idx = |h: &str| headers.iter().rposition(|x| *x == h);
    for h in ["pos", "alt", "primateDL_score"] {
        if idx(h).is_none() {
            return Err(format!("ERROR: The required {h} header is missing from {file}\n"));
        }
    }
    let cols = (idx("pos").unwrap(), idx("alt").unwrap(), idx("primateDL_score").unwrap());
    Ok(Box::new(PrimateAi { src, cols }))
}

impl Plugin for PrimateAi {
    fn name(&self) -> &str {
        "PrimateAI"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("PrimateAI".into(), "PrimateAI score for variants".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let mut allele = p.a.allele.clone();
        if !(allele.len() == 1 && b"ACGT".contains(&allele.as_bytes()[0])) {
            return Out::none();
        }
        let vf = p.vf;
        let (s, e) = (vf.start.min(vf.end), vf.start.max(vf.end));
        if vf.strand < 0 {
            allele = crate::seq::revcomp(&allele);
        }
        let (pc, ac, sc) = self.cols;
        let bad = std::cell::Cell::new(false);
        let parse = |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let (Some(pos), Some(alt), Some(score)) = (col(&v, pc), col(&v, ac), col(&v, sc)) else {
                bad.set(true);
                return None;
            };
            let pos = crate::perl::num(pos) as i64;
            Some(ScoreRec { start: pos, end: pos, alt: alt.into(), result: vec![("PrimateAI".into(), V::S(score.into()))], ..Default::default() })
        };
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        if bad.get() {
            return Out::Die("ERROR: one or more necessary values (pos, alt or primateDL_score) are missing from the input file \n".into());
        }
        match data.into_iter().find(|d| d.start == s && d.end == e && d.alt == allele) {
            Some(d) => fields(&d.result),
            None => Out::none(),
        }
    }
}

// --------------------------------------------------------------- dbscSNV

struct DbscSnv {
    src: TabixSource<ColRec>,
    headers: Vec<String>,
    pos_column: String,
}

fn dbscsnv(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    let src = TabixSource::open(&[file.clone()])?.no_expand();
    let headers = ws_headers(&src.files[0]);
    for h in ["alt", "Ensembl_gene"] {
        if !headers.iter().any(|x| x == h) {
            return Err(format!("ERROR: Could not find required column {h} in {file}\n"));
        }
    }
    let asm = params.get(1).filter(|a| crate::perl::truthy(Some(a))).cloned().or_else(|| super::init_assembly(cfg).map(String::from));
    let pos_column = match asm.as_deref() {
        Some("GRCh37") => "pos".to_string(),
        Some("GRCh38") => "hg38_pos".to_string(),
        Some(a) => return Err(format!("ERROR: Assembly \"{a}\" is not compatible with this plugin\n")),
        None => return Err("ERROR: Could not establish which position column to use based on assembly; try setting assembly manually with --assembly\n".into()),
    };
    if pos_column == "hg38_pos" && !headers.iter().any(|x| x == "hg38_pos") {
        return Err(format!("ERROR: Could not find hg38_pos column in {file}\n"));
    }
    Ok(Box::new(DbscSnv { src, headers, pos_column }))
}

impl Plugin for DbscSnv {
    fn name(&self) -> &str {
        "dbscSNV"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("ada_score".into(), "dbscSNV ADA score".into()), ("rf_score".into(), "dbscSNV RF score".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        if vf.start != vf.end {
            return Out::none();
        }
        let Some(allele) = snv_allele(p) else { return Out::none() };
        let headers = self.headers.clone();
        let pc = self.pos_column.clone();
        let parse = move |l: &str, _: &TabixFile| Some(ColRec::parse(l, &headers, &pc));
        let data = match self.src.get_data(&vf.chr, vf.start - 1, vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let Some(d) = data.into_iter().find(|d| d.pos == vf.start && d.get("alt") == Some(allele.as_str())) else { return Out::none() };
        Out::Fields(["ada_score", "rf_score"].iter().filter_map(|k| d.get(k).filter(|v| *v != ".").map(|v| (k.to_string(), V::S(v.into())))).collect())
    }
}

// --------------------------------------------------------------- gnomADc

struct GnomadC {
    src: TabixSource<ScoreRec>,
    keys: Vec<String>,
}

fn gnomadc(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&params_to_hash(&params)?);
    let n = src.files[0].header.iter().rev().find(|l| l.starts_with('#')).map(|l| l[1..].split_whitespace().count()).unwrap_or(0);
    let names: &[&str] = if n == 14 {
        &["mean", "median_approx", "total_DP", "1x", "5x", "10x", "15x", "20x", "25x", "30x", "50x", "100x"]
    } else {
        &["mean", "median", "1x", "5x", "10x", "15x", "20x", "25x", "30x", "50x", "100x"]
    };
    Ok(Box::new(GnomadC { src, keys: names.iter().map(|k| format!("gnomAD_{k}_cov")).collect() }))
}

impl Plugin for GnomadC {
    fn name(&self) -> &str {
        "gnomADc"
    }
    fn header(&self) -> Vec<(String, String)> {
        self.keys
            .iter()
            .map(|k| {
                let n = k.trim_start_matches("gnomAD_").trim_end_matches("_cov");
                let d = if n.ends_with('x') && n[..n.len() - 1].bytes().all(|b| b.is_ascii_digit()) {
                    format!("Fraction of samples at {n} coverage")
                } else {
                    format!("{n} coverage")
                };
                (k.clone(), d)
            })
            .collect()
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let chr = p.vf.chr.strip_prefix("chr").unwrap_or(&p.vf.chr).to_string();
        let (s, mut e) = (p.vf.start, p.vf.end);
        if s > e {
            e = s;
        }
        let keys = self.keys.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let result = keys.iter().enumerate().map(|(i, k)| (k.clone(), pv(col(&v, i + 2)))).collect();
            Some(ScoreRec { result, ..Default::default() })
        };
        let data = match self.src.get_data(&chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        if data.is_empty() {
            return Out::none();
        }
        let n = data.len() as f64;
        let out = self
            .keys
            .iter()
            .map(|k| {
                let sum: f64 = data.iter().map(|d| d.result.iter().find(|(n, _)| n == k).map(|(_, v)| crate::perl::num(&v.join(""))).unwrap_or(0.0)).sum();
                (k.clone(), V::S(format!("{:.4}", sum / n)))
            })
            .collect();
        Out::Fields(out)
    }
}
