//! Score lookups from tabix files: CADD.

use super::tabixdata::{get_data, Rec, TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("CADD", cadd), ("REVEL", revel), ("AlphaMissense", alpha_missense), ("MPC", mpc), ("ClinPred", clinpred)]
}

fn assembly(cfg: &Config) -> Option<String> {
    cfg.s("assembly").map(String::from)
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
    pub result: Vec<(String, String)>,
}

impl Rec for ScoreRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

fn fields(result: &[(String, String)]) -> Out {
    Out::Fields(result.iter().map(|(k, v)| (k.clone(), V::S(v.clone()))).collect())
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
    let Some(asm) = cfg.s("assembly").or(cfg.s("human_assembly")).map(String::from) else {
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
    let grch37 = cfg.s("assembly").is_some_and(|a| a.contains("37"));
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
                    result: vec![("REVEL".into(), g(7))],
                    ..Default::default()
                }),
                7 => Some(ScoreRec { r: g(2), alt: g(3), extra: vec![g(1), String::new(), g(5), String::new()], result: vec![("REVEL".into(), g(6))], ..Default::default() }),
                _ => None,
            }
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Error(e),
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
            let result = colnames.iter().enumerate().filter_map(|(i, c)| v.get(4 + i).map(|x| (c.clone(), x.to_string()))).collect();
            Some(ScoreRec { start, end: start, r, alt, result, ..Default::default() })
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Error(e),
        };
        let (rp, ap) = p.peptides();
        let tl = p.a.r.translation_start;
        for d in data {
            let get = |k: &str| d.result.iter().find(|(n, _)| n == k).map(|(_, v)| v.as_str());
            let pv = get("am_protein_variant").unwrap_or("");
            // _aminoacid_changes_match
            let ok = (|| {
                if pv.is_empty() {
                    return false;
                }
                let (r0, a0) = (&pv[..1], &pv[pv.len() - 1..]);
                let pos = if pv.len() >= 2 { &pv[1..pv.len() - 1] } else { "" };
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
                let res: Vec<(String, String)> = self.cols.iter().filter_map(|c| get(c).map(|v| (c.clone(), v.to_string()))).collect();
                return if self.json {
                    Out::Fields(vec![("AlphaMissense".into(), V::H(res.into_iter().map(|(k, v)| (k, V::S(v))).collect()))])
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
    let mut src = TabixSource::open(&files_from_params(&params))?.no_expand();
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
                result: vec![("MPC".into(), v.last().copied().unwrap_or("").to_string())],
                ..Default::default()
            })
        };
        let data = match self.src.get_data(&vf.chr, vf.start, vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Error(e),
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
                result: vec![("ClinPred".into(), v.get(4).copied().unwrap_or("").to_string())],
                ..Default::default()
            })
        };
        let data = match self.src.get_data(&p.vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Error(e),
        };
        match data.into_iter().find(|d| &d.alt == allele && d.start == s && d.end == e) {
            Some(d) => fields(&d.result),
            None => Out::none(),
        }
    }
}
