//! Score lookups from tabix files: CADD.

use super::tabixdata::{get_data, TabixFile};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("CADD", cadd)]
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
