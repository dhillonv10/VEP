//! Plugins that build an indexed file on first use: GWAS (from the
//! NHGRI-EBI GWAS Catalog or a summary statistics file) and GO (a GFF of
//! GO terms, read from a file; building it needs the Ensembl database).

use super::tabixdata::{TabixFile, TabixSource};
use super::tabixmisc::{perl_split_tab, KeyedRec};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::bgzf::{self, SortBy};
use crate::config::Config;
use crate::of::{Hash, V};
use regex::Regex;
use std::collections::HashMap;
use std::io::{BufRead, Read};
use std::path::Path;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("GWAS", gwas), ("GO", go), ("Phenotypes", phenotypes)]
}

fn basename(p: &str) -> String {
    Path::new(p).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| p.to_string())
}

/// Perl `split /RE/, $s`: trailing empty fields dropped.
fn split_re(re: &Regex, s: &str) -> Vec<String> {
    let mut v: Vec<String> = re.split(s).map(String::from).collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

/// Perl truthiness of a string.
fn truthy(s: &str) -> bool {
    !s.is_empty() && s != "0"
}

/// Lines of a text file, gunzipped when the name ends in gz.
fn read_lines(path: &str) -> Result<Vec<String>, String> {
    let mut bytes = Vec::new();
    if path.ends_with("gz") {
        // `zcat FILE |`: a missing file reads as empty
        let Ok(f) = std::fs::File::open(path) else {
            eprintln!("gzip: {path}: No such file or directory");
            return Ok(vec![]);
        };
        flate2::read::MultiGzDecoder::new(f).read_to_end(&mut bytes).map_err(|e| e.to_string())?;
    } else {
        let f = std::fs::File::open(path).map_err(|e| format!("Could not open {path} for reading: {}\n", crate::perl::errno_text(&e)))?;
        std::io::BufReader::new(f).read_to_end(&mut bytes).map_err(|e| e.to_string())?;
    }
    Ok(String::from_utf8_lossy(&bytes).lines().map(String::from).collect())
}

// ------------------------------------------------------------------ GWAS

struct Gwas {
    src: TabixSource<KeyedRec>,
    sstate: bool,
    colmap: Vec<(usize, String)>,
    pmid: Option<String>,
    study: Option<String>,
    accession: Option<String>,
}

const GWAS_KEYS: [&str; 8] = [
    "GWAS_associated_gene",
    "GWAS_risk_allele",
    "GWAS_p_value",
    "GWAS_study",
    "GWAS_pmid",
    "GWAS_accessions",
    "GWAS_beta_coef",
    "GWAS_odds_ratio",
];

fn gwas(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params).unwrap_or_default();
    let Some(file) = h.get("file").cloned() else {
        return Err("ERROR: please supply a file of NHGRI-EBI GWAS Catalog data using the 'file' parameter to use the GWAS plugin\n".into());
    };
    let typ = h.get("type").filter(|t| truthy(t)).cloned().unwrap_or_else(|| "curated".into());
    if typ != "curated" && typ != "sstate" {
        return Err(format!("ERROR: provided type ({typ}) is not recognized\n"));
    }
    let verbose = h.get("verbose").is_some_and(|v| truthy(v));
    let db = h.get("db").is_some_and(|v| truthy(v));
    let dir = cfg.s("dir").unwrap_or("").to_string();
    let mut processed = format!("{dir}/{}", basename(&file));
    if !processed.ends_with("gz") {
        processed.push_str(".gz");
    }
    let mut g = Gwas { src: TabixSource::new(vec![]), sstate: typ == "sstate", colmap: vec![], pmid: None, study: None, accession: None };
    if !g.sstate {
        if !Path::new(&processed).exists() {
            if db {
                return Err("ERROR: the GWAS plugin's 'db' option needs the Ensembl variation database, which vep-rs reaches only in --database mode\n".into());
            }
            create_curated(&file, &processed, verbose)?;
        }
    } else {
        g.colmap = sstate_header(&file)?;
        let col = |n: &str| g.colmap.iter().rev().find(|(_, c)| c == n).map(|(i, _)| i + 1);
        let (c, p) = (col("hm_chrom"), col("hm_pos"));
        if !Path::new(&processed).exists() {
            create_sstate(&file, &processed, c, p)?;
        }
        let re = Regex::new(r"(.+?)-(.+?)-(.+?)\.(.+)").unwrap();
        if let Some(m) = re.captures(&basename(&file)) {
            g.pmid = Some(m[1].to_string());
            g.study = Some(m[2].to_string());
            g.accession = Some(m[3].to_string());
        }
    }
    g.src = TabixSource::open(&[processed])?.no_expand();
    Ok(Box::new(g))
}

/// parse_curated_file + create_curated_processed_file
fn create_curated(input: &str, processed: &str, verbose: bool) -> Result<(), String> {
    // VEP opens the output before reading the input
    if let Some(d) = Path::new(processed).parent() {
        if !d.as_os_str().is_empty() && !d.is_dir() {
            return Err(format!("Could not open {processed} for writing: No such file or directory\n"));
        }
    }
    let lines = read_lines(input)?;
    let header_re = Regex::new(r"^DATE[\t\n\x0B\x0C\r ]+ADDED[\t\n\x0B\x0C\r ]+TO[\t\n\x0B\x0C\r ]+CATALOG").unwrap();
    let ratio_re = Regex::new(r"([0-9]+)?(\.[0-9]+)$").unwrap();
    let info_re = Regex::new(r"^[\t\n\x0B\x0C\r ]*(\[.+\])?[\t\n\x0B\x0C\r ]*(.+)$").unwrap();
    let loc_re = Regex::new("[;,x]").unwrap();
    let rs_re = Regex::new("rs[0-9]+").unwrap();
    let dash = Regex::new("-").unwrap();
    let ws = |s: &str| s.chars().filter(|c| !matches!(c, ' ' | '\t' | '\n' | '\x0B' | '\x0C' | '\r')).collect::<String>();
    let mut headers: HashMap<String, usize> = HashMap::new();
    let mut out: Vec<String> = Vec::new();
    for line in lines {
        let row = split_re(&Regex::new("\t").unwrap(), &line);
        if header_re.is_match(&line) {
            for (i, c) in row.iter().enumerate() {
                headers.insert(c.to_uppercase(), i);
            }
            continue;
        }
        if headers.is_empty() {
            return Err("ERROR: Could not find header data\n".into());
        }
        let get = |k: &str| headers.get(k).and_then(|&i| row.get(i)).cloned().unwrap_or_default();
        let (pmid, study, phenotype) = (get("PUBMEDID"), get("STUDY ACCESSION"), get("DISEASE/TRAIT"));
        let mut gene = get("REPORTED GENE(S)");
        if gene.contains('?') {
            gene.clear();
        }
        let mut risk = get("STRONGEST SNP-RISK ALLELE");
        if risk.contains('?') {
            risk.clear();
        }
        let rs_id = get("SNPS");
        let pvalue = get("P-VALUE");
        let ratio = get("OR OR BETA");
        let ratio_info = get("95% CI (TEXT)");
        let accessions = get("MAPPED_TRAIT_URI").trim_end_matches(',').to_string();
        let (chr, pos) = (get("CHR_ID"), get("CHR_POS"));
        if phenotype.is_empty() {
            if verbose {
                eprintln!("INFO: 'DISEASE/TRAIT' entry is empty for '{rs_id}'");
            }
            continue;
        }
        gene = ws(&gene).replace('\u{2013}', "-").chars().filter(|c| c.is_ascii()).collect();
        if gene == "-" || gene == "NR" {
            gene.clear();
        }
        let (mut beta, mut odds) = (String::new(), String::new());
        if let Some(m) = ratio_re.captures(&ratio) {
            let post = &m[2];
            let mut r = match m.get(1) {
                Some(pre) => format!("{}{post}", pre.as_str()),
                None => format!("0{post}"),
            };
            if r == "0.00" {
                r = "0".into();
            }
            match info_re.captures(&ratio_info) {
                Some(c) => {
                    let unit = c[2].replace(['(', ')'], "").replace('\u{b5}', "micro");
                    if unit.contains("decrease") || unit.contains("increase") {
                        beta = format!("{r} {unit}");
                    } else {
                        odds = r;
                    }
                }
                None => odds = r,
            }
        }
        if odds == "0" {
            odds.clear();
        }
        let ids: Vec<&str> = rs_re.find_iter(&rs_id).map(|m| m.as_str()).collect();
        if ids.is_empty() {
            if verbose {
                eprintln!("INFO: Could not parse any rsIds from string '{rs_id}'");
            }
            continue;
        }
        let chrs: Vec<String> = split_re(&loc_re, &chr).iter().map(|s| ws(s)).collect();
        let starts: Vec<String> = split_re(&loc_re, &pos).iter().map(|s| ws(s)).collect();
        let locs: Vec<(String, String)> =
            if chrs.len() != starts.len() { vec![] } else { chrs.into_iter().zip(starts).collect() };
        for id in ids {
            let mut allele: Option<String> = None;
            for piece in split_re(&loc_re, &risk) {
                if piece.contains(id) {
                    allele = split_re(&dash, &piece).get(1).cloned();
                }
            }
            let Some(allele) = allele.filter(|a| truthy(a)) else { continue };
            for (c, p) in &locs {
                let f = |s: &str| if truthy(s) { s.to_string() } else { String::new() };
                out.push(
                    [c.as_str(), p, p, "N", &f(&gene), &allele, &f(&pvalue), &f(&study), &f(&pmid), &f(&accessions), &f(&beta), &f(&odds)]
                        .join("\t"),
                );
            }
        }
    }
    bgzf::gnu_sort(&mut out, &[(1, false), (2, true), (3, true)]);
    bgzf::write_indexed(Path::new(processed), &[], out, bgzf::generic(1, 2, 3), SortBy::Given)
        .map_err(|e| format!("Failed to create index {processed}: {e}\n"))
}

/// parse_sstate_header: (column index, required column it names)
fn sstate_header(file: &str) -> Result<Vec<(usize, String)>, String> {
    // `head -n 1 FILE`, read as bytes
    let mut first = Vec::new();
    if let Ok(f) = std::fs::File::open(file) {
        let _ = std::io::BufReader::new(f).read_until(b'\n', &mut first);
    }
    if first.is_empty() {
        return Err(format!("Cannot get header from {file}: 256\n"));
    }
    let header = String::from_utf8_lossy(&first).into_owned();
    let header = header.strip_prefix('#').unwrap_or(&header);
    let required = ["hm_chrom", "hm_pos", "p_value", "hm_beta", "hm_odds_ratio", "hm_effect_allele"];
    let mut map = Vec::new();
    for (i, col) in perl_split_tab(header).iter().enumerate() {
        // the column name is the pattern
        let Ok(re) = Regex::new(&format!("^(?:{col})$")) else { continue };
        if let Some(r) = required.iter().find(|r| re.is_match(r)) {
            map.push((i, r.to_string()));
        }
    }
    Ok(map)
}

/// create_state_processed_file: `tail -n +2 | awk` drops rows whose
/// chromosome or position is NA, then sort, bgzip and tabix.
fn create_sstate(file: &str, processed: &str, c: Option<usize>, p: Option<usize>) -> Result<(), String> {
    let (Some(c), Some(p)) = (c, p) else { return Err(format!("Failed to filter {file}: 512\n")) };
    let f = std::fs::File::open(file).map_err(|_| format!("Failed to filter {file}: 256\n"))?;
    let mut bytes = Vec::new();
    std::io::BufReader::new(f).read_to_end(&mut bytes).map_err(|e| e.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut rows: Vec<String> = Vec::new();
    for l in text.lines().skip(1) {
        let w: Vec<&str> = l.split([' ', '\t']).filter(|x| !x.is_empty()).collect();
        let fld = |i: usize| w.get(i - 1).copied().unwrap_or("");
        if fld(c) != "NA" && fld(p) != "NA" {
            rows.push(l.to_string());
        }
    }
    bgzf::gnu_sort(&mut rows, &[(c, false), (p, true)]);
    bgzf::write_indexed(Path::new(processed), &[], rows, bgzf::generic(c as i32, p as i32, p as i32), SortBy::Given)
        .map_err(|_| format!("Failed to create index for {}.sorted.gz: 256\n", file))
}

impl Gwas {
    fn parse(&self, line: &str) -> Option<KeyedRec> {
        let cols = perl_split_tab(line);
        // `my (12 scalars) = split /\t/` splits with LIMIT 13: trailing
        // empty fields are kept
        let fixed: Vec<String> = line.splitn(13, '\t').map(String::from).collect();
        let get = |i: usize| fixed.get(i).cloned();
        let (start, end, r, vals): (i64, i64, String, Vec<Option<String>>);
        if !self.sstate {
            start = crate::perl::num(&get(1).unwrap_or_default()) as i64;
            end = crate::perl::num(&get(2).unwrap_or_default()) as i64;
            r = get(3).unwrap_or_default();
            vals = (4..12).map(get).collect();
        } else {
            let col = |n: &str| {
                self.colmap.iter().filter(|(i, c)| c == n && *i < cols.len()).last().map(|(i, _)| cols[*i].clone())
            };
            let or_empty = |n: &str| Some(col(n).filter(|v| truthy(v)).unwrap_or_default());
            start = crate::perl::num(&col("hm_pos").unwrap_or_default()) as i64;
            end = start;
            r = String::new();
            vals = vec![
                Some(String::new()),
                or_empty("hm_effect_allele"),
                or_empty("p_value"),
                self.study.clone(),
                self.pmid.clone(),
                self.accession.clone(),
                or_empty("hm_beta"),
                or_empty("hm_odds_ratio"),
            ];
        }
        let alt = vals[1].clone().unwrap_or_default();
        let result = GWAS_KEYS.iter().zip(vals).map(|(k, v)| (k.to_string(), v.map(V::S).unwrap_or(V::Undef))).collect();
        Some(KeyedRec { start, end, r, alt, id: String::new(), result })
    }
}

impl Plugin for Gwas {
    fn name(&self) -> &str {
        "GWAS"
    }
    fn header(&self) -> Vec<(String, String)> {
        [
            ("GWAS_associated_gene", "Gene(s) reported by author in the NHGRI-EBI GWAS Catalog"),
            ("GWAS_risk_allele", "Allele associated with the variant that is strongly associated with the trait"),
            ("GWAS_p_value", "P-value reported for the variant"),
            ("GWAS_study", "GWAS study id"),
            ("GWAS_pmid", "Pubmed identifier of the paper published"),
            ("GWAS_accessions", "URI with trait mapped to a ontology term"),
            ("GWAS_beta_coef", "Beta co-efficient reported for the variant"),
            ("GWAS_odds_ratio", "Odds ratio reported for the variant"),
        ]
        .iter()
        .map(|(k, d)| (k.to_string(), d.to_string()))
        .collect()
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let parse = |l: &str, _: &TabixFile| self.parse(l);
        let data = match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let vref = p.vf.ref_allele();
        for d in data {
            let r = if d.r.is_empty() || d.r == "N" { vref.clone() } else { d.r.clone() };
            if p.vf_matches(&r, &d.alt, d.start) {
                return Out::Fields(d.result);
            }
        }
        Out::none()
    }
}

// -------------------------------------------------------------------- GO

struct Go {
    src: TabixSource<KeyedRec>,
    matching: String,
    json: bool,
}

fn go(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let remote = params.iter().any(|p| p == "remote");
    if remote && cfg.on("offline") {
        return Err("ERROR: cannot run 'remote' in offline mode\n".into());
    }
    if remote {
        return Err("ERROR: the GO plugin's 'remote' mode needs the Ensembl core database, which vep-rs reaches only in --database mode\n".into());
    }
    let h = params_to_hash(&params).unwrap_or_default();
    let (mut file, mut dir, mut matching) = (None, None, None);
    if !h.is_empty() {
        file = h.get("file").cloned();
        dir = h.get("dir").cloned();
        matching = h.get("match").cloned();
        let modes = ["transcript", "translation", "gene", "gene_symbol"];
        if let Some(m) = &matching {
            let ok = Regex::new(&format!("^{m}$")).map(|re| modes.iter().any(|x| re.is_match(x))).unwrap_or(false);
            if !ok {
                return Err(format!("match argument {m} is not valid -- available options are: {}\n", modes.join(", ")));
            }
        }
    } else if let Some(p) = params.first() {
        dir = Some(p.clone());
    }
    let matching = matching.filter(|m| truthy(m)).unwrap_or_else(|| "transcript".into());
    let mut dir = dir.unwrap_or_default();
    if !dir.is_empty() {
        if !dir.ends_with('/') {
            dir.push('/');
        }
        if !Path::new(&dir).is_dir() {
            return Err(format!("ERROR: directory {dir} not found\n"));
        }
    }
    let file = match file.filter(|f| truthy(f)) {
        Some(f) => f,
        None => {
            let species = cfg.s("species").unwrap_or("homo_sapiens");
            let version = cfg.s("db_version").filter(|v| truthy(v)).unwrap_or(crate::constants::VEP_VERSION);
            let mut parts = vec!["GO.pm".to_string(), species.to_string(), version.to_string()];
            if species == "homo_sapiens" || species == "human" {
                let Some(a) = super::init_assembly(cfg) else { return Err("specify assembly using --assembly [assembly]\n".into()) };
                parts.push(a.to_string());
            }
            if matching.contains("gene") {
                parts.push(matching.clone());
            }
            format!("{}.gff.gz", parts.join("_"))
        }
    };
    let file = format!("{dir}{file}");
    if !Path::new(&file).exists() && !Path::new(&format!("{file}.lock")).exists() {
        if cfg.on("offline") {
            return Err("ERROR: Cannot create GFF file in offline mode\n".into());
        }
        if cfg.on("rest") {
            return Err("ERROR: Cannot create GFF file in REST mode\n".into());
        }
        return Err("ERROR: Ensembl core database not available\n".into());
    }
    let mut src = TabixSource::open(&[file])?;
    src.user_params(&h);
    let json = cfg.s("output_format") == Some("json") || cfg.on("json") || cfg.on("rest");
    Ok(Box::new(Go { src, matching, json }))
}

impl Plugin for Go {
    fn name(&self) -> &str {
        "GO"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut d = "GO terms associated with transcript or protein product".to_string();
        if self.matching.contains("gene") {
            d.push_str(&format!(" ('{}' mode)", self.matching));
        }
        vec![("GO".into(), d)]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        let id = match self.matching.as_str() {
            "gene" => tr.gene_id.clone(),
            "gene_symbol" => tr.symbol.clone().filter(|s| s != "-"),
            _ => Some(tr.id.clone()),
        };
        let Some(id) = id else { return Out::none() };
        let json = self.json;
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let f: Vec<&str> = l.split('\t').collect();
            let num = |i: usize| crate::perl::num(f.get(i).copied().unwrap_or("")) as i64;
            let (mut rid, mut terms) = (None, None);
            for pair in f.get(8).copied().unwrap_or("").split(';') {
                let mut kv = pair.split('=');
                let (Some(k), Some(v)) = (kv.next(), kv.next()) else { continue };
                if v.is_empty() {
                    continue;
                }
                if k == "ID" {
                    rid = Some(v.to_string());
                } else if k == "Ontology_term" {
                    terms = Some(v.to_string());
                }
            }
            let terms: Vec<String> = split_re(&Regex::new(",").unwrap(), terms.as_deref().unwrap_or(""));
            let v = if json {
                V::A(
                    terms
                        .iter()
                        .map(|t| {
                            let it = split_re(&Regex::new(":").unwrap(), t);
                            let g = |i: usize| it.get(i).cloned();
                            let term = format!("{}:{}", g(0).unwrap_or_default(), g(1).unwrap_or_default());
                            V::H(vec![("go_term".into(), V::S(term)), ("description".into(), g(2).map(V::S).unwrap_or(V::Undef))])
                        })
                        .collect(),
                )
            } else {
                V::A(terms.into_iter().map(V::S).collect())
            };
            Some(KeyedRec {
                start: num(3),
                end: num(4),
                r: String::new(),
                alt: String::new(),
                id: rid.unwrap_or_default(),
                result: vec![("GO".into(), v)],
            })
        };
        let data = match self.src.get_data(&tr.chrom, tr.start, tr.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        for d in data {
            if d.id == id {
                return Out::Fields(d.result);
            }
        }
        Out::none()
    }
}

// ------------------------------------------------------------ Phenotypes

#[derive(Clone)]
struct PhenoRec {
    start: i64,
    end: i64,
    /// the parsed fields, in insertion order
    data: Vec<(String, String)>,
}

impl super::tabixdata::Rec for PhenoRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

impl PhenoRec {
    fn get(&self, k: &str) -> Option<&str> {
        self.data.iter().find(|(x, _)| x == k).map(|(_, v)| v.as_str())
    }
}

struct Phenotypes {
    src: TabixSource<PhenoRec>,
    conf: HashMap<String, String>,
    cols: Vec<String>,
    fields_order: Vec<String>,
    json: bool,
    vcf: bool,
    phenotype_feature: bool,
    id_match: bool,
}

const PHENO_FIELDS: [&str; 10] = ["seq_region_name", "source", "type", "start", "end", "score", "strand", "frame", "attributes", "comments"];

fn phenotypes(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut conf: HashMap<String, String> = [
        ("exclude_sources", "HGMD-PUBLIC&COSMIC"),
        ("exclude_types", "StructuralVariation&SupportingStructuralVariation"),
        ("expand_right", "100000"),
        ("phenotype_feature", "0"),
    ]
    .iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect();
    let h = params_to_hash(&params).unwrap_or_default();
    conf.extend(h.clone());
    let fmt = cfg.s("output_format").filter(|f| truthy(f)).map(String::from).or_else(|| conf.get("output_format").cloned());
    let (json, vcf) = (fmt.as_deref() == Some("json"), fmt.as_deref() == Some("vcf"));
    let species = cfg.s("species").unwrap_or("homo_sapiens").to_string();
    let refresh = conf.get("species").is_some_and(|s| *s != species);
    if !(conf.get("file").is_some_and(|f| truthy(f)) && !refresh) {
        let version = cfg.s("db_version").filter(|v| truthy(v)).unwrap_or(crate::constants::VEP_VERSION);
        let version = crate::perl::num(version) as i64;
        let assembly = super::init_assembly(cfg).unwrap_or("").to_string();
        let file = match conf.get("dir").filter(|d| Path::new(d).is_dir()) {
            Some(d) => {
                let d = if d.ends_with('/') { d.clone() } else { format!("{d}/") };
                format!("{d}Phenotypes.pm_{species}_{version}_{assembly}.gvf.gz")
            }
            None => {
                let pd = cfg.s("dir_plugins").unwrap_or("");
                format!("{}/Phenotypes.pm_{species}_{version}_{assembly}.gvf.gz", pd.trim_end_matches('/'))
            }
        };
        conf.insert("file".into(), file);
        conf.insert("species".into(), species.clone());
    }
    let split_amp = |k: &str| -> Vec<String> {
        let v = conf.get(k).cloned().unwrap_or_default();
        let mut out: Vec<String> = v.split('&').map(String::from).collect();
        while out.last().is_some_and(|x| x.is_empty()) {
            out.pop();
        }
        out
    };
    let phenotype_feature = conf.get("phenotype_feature").is_some_and(|v| truthy(v));
    let (cols, fields_order): (Vec<String>, Vec<String>) = if conf.get("cols").is_some_and(|v| truthy(v)) {
        let order = split_amp("cols");
        let mut uniq: Vec<String> = Vec::new();
        for c in &order {
            if !uniq.contains(c) {
                uniq.push(c.clone());
            }
        }
        (uniq, order)
    } else if phenotype_feature {
        let v: Vec<String> = ["phenotype", "source", "id"].iter().map(|s| s.to_string()).collect();
        (v.clone(), v)
    } else {
        (vec!["phenotype".into()], vec!["phenotype".into()])
    };
    let file = conf["file"].clone();
    if !Path::new(&file).exists() || Path::new(&format!("{file}.lock")).exists() {
        if cfg.on("offline") {
            return Err(format!("ERROR: File not found ({file}) and unable to generate GFF file in offline mode\n"));
        }
        if cfg.on("rest") {
            return Err("ERROR: Not allowed to generate GFF file in rest mode\n".into());
        }
        return Err("ERROR: no variation db found, please check that it exists for this release \n".into());
    }
    let mut src = TabixSource::open(&[file])?;
    src.user_params(&h);
    let id_match = conf.get("id_match").is_some_and(|v| truthy(v));
    Ok(Box::new(Phenotypes { src, conf, cols, fields_order, json, vcf, phenotype_feature, id_match }))
}

impl Phenotypes {
    fn set(&self, k: &str) -> Vec<String> {
        let v = self.conf.get(k).cloned().unwrap_or_default();
        v.split('&').filter(|x| !x.is_empty()).map(String::from).collect()
    }

    fn parse(&self, line: &str, is_sv: bool) -> Option<PhenoRec> {
        let split = perl_split_tab(line);
        let mut data: Vec<(String, String)> = Vec::new();
        let put = |data: &mut Vec<(String, String)>, k: String, v: String| match data.iter_mut().find(|(x, _)| *x == k) {
            Some(e) => e.1 = v,
            None => data.push((k, v)),
        };
        for (i, v) in split.iter().enumerate() {
            if let Some(f) = PHENO_FIELDS.get(i) {
                put(&mut data, f.to_string(), v.clone());
            }
        }
        let get = |data: &Vec<(String, String)>, k: &str| data.iter().find(|(x, _)| x == k).map(|(_, v)| v.clone());
        let source = get(&data, "source").filter(|s| truthy(s));
        let inc = self.set("include_sources");
        if !inc.is_empty() {
            if source.as_ref().is_some_and(|s| !inc.contains(s)) {
                return None;
            }
        } else if source.as_ref().is_some_and(|s| self.set("exclude_sources").contains(s)) {
            return None;
        }
        let typ = get(&data, "type").filter(|s| truthy(s));
        let inc = self.set("include_types");
        if !inc.is_empty() {
            if typ.as_ref().is_some_and(|t| !inc.contains(t)) {
                return None;
            }
        } else if typ.as_ref().is_some_and(|t| self.set("exclude_types").contains(t) || (is_sv && t == "Variation")) {
            return None;
        }
        if let Some(attrs) = get(&data, "attributes") {
            let attrs = attrs.trim_start_matches([' ', '\t', '\n', '\r', '\x0B', '\x0C']).to_string();
            let sep = Regex::new(r";[\t\n\x0B\x0C\r ]*").unwrap();
            for pair in split_re(&sep, &attrs) {
                let mut kv = pair.split('=');
                let (Some(k), Some(v)) = (kv.next(), kv.next()) else { continue };
                if k == "submitter_id" {
                    continue;
                }
                let v = v.replace('"', "");
                let key = if get(&data, &k.to_lowercase()).is_some() { format!("attrib_{k}") } else { k.to_string() };
                put(&mut data, key.to_lowercase(), v);
            }
            data.retain(|(k, _)| k != "attributes");
        }
        data.retain(|(_, v)| v != "." && !v.is_empty());
        let num = |k: &str| crate::perl::num(&get(&data, k).unwrap_or_default()) as i64;
        Some(PhenoRec { start: num("start"), end: num("end"), data })
    }
}

impl Plugin for Phenotypes {
    fn name(&self) -> &str {
        "Phenotypes"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("PHENOTYPES".into(), "Phenotypes associated with overlapping genomic features".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["BaseVariationFeature"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let is_sv = vf.is_sv();
        if p.transcript().is_none() && (is_sv || p.a.reg.is_some()) {
            // only IntergenicVariationAllele is spared the ->transcript call
            let pkg = match (is_sv, p.a.reg.is_some()) {
                (true, false) => "IntergenicStructuralVariationAllele",
                (true, true) => "StructuralVariationOverlapAllele",
                _ => "RegulatoryFeatureVariationAllele",
            };
            return Out::Die(format!("Can't locate object method \"transcript\" via package \"Bio::EnsEMBL::Variation::{pkg}\""));
        }
        let gene_stable_id = p.transcript().and_then(|t| t.gene_id.clone()).unwrap_or_default();
        let (mut s, mut e) = (vf.start, vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let parse = |l: &str, _: &TabixFile| self.parse(l, is_sv);
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        if data.is_empty() {
            return Out::none();
        }
        let mut f_data = data;
        if self.id_match {
            let name = vf.variation_name.clone().unwrap_or_default();
            f_data.retain(|d| {
                let want = if d.get("type") == Some("Gene") { gene_stable_id.as_str() } else { name.as_str() };
                d.get("id").unwrap_or("") == want
            });
        }
        if self.json && !self.phenotype_feature {
            let v = f_data.iter().map(|d| V::H(d.data.iter().map(|(k, v)| (k.clone(), V::S(v.clone()))).collect())).collect();
            return Out::Fields(vec![("PHENOTYPES".into(), V::A(v))]);
        }
        let mut seen: std::collections::HashSet<Vec<String>> = std::collections::HashSet::new();
        let mut strs: Vec<String> = Vec::new();
        let mut hashes: Vec<V> = Vec::new();
        for d in &f_data {
            let mut tmp: Vec<(String, String)> =
                self.cols.iter().map(|c| (c.clone(), d.get(c).filter(|v| truthy(v)).unwrap_or("").to_string())).collect();
            if !self.json {
                for (_, v) in tmp.iter_mut() {
                    *v = v.chars().map(|c| if matches!(c, ' ' | ';' | ',' | ')' | '(') { '_' } else { c }).collect();
                    if self.vcf {
                        *v = v.replacen('+', "%2B", 1);
                    }
                }
                let key: Vec<String> = tmp.iter().map(|(_, v)| v.clone()).collect();
                if !seen.insert(key) {
                    continue;
                }
                let g = |k: &str| tmp.iter().find(|(x, _)| x == k).map(|(_, v)| v.clone()).unwrap_or_default();
                strs.push(self.fields_order.iter().map(|f| g(f)).collect::<Vec<_>>().join(if self.vcf { "+" } else { "|" }));
            }
            hashes.push(V::H(tmp.into_iter().map(|(k, v)| (k, V::S(v))).collect()));
        }
        if self.json {
            Out::Fields(vec![("PHENOTYPES".into(), V::A(hashes))])
        } else {
            Out::Fields(vec![("PHENOTYPES".into(), V::L(strs))])
        }
    }
}
