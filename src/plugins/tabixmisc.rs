//! Tabix-file lookups keyed on variant and feature: TranscriptAnnotator.

use std::collections::HashMap;
use super::scores::pv;
use super::tabixdata::{Rec, TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![
        ("TranscriptAnnotator", transcript_annotator), ("PhenotypeOrthologous", phenotype_orthologous),
        ("FunMotifs", funmotifs),
        ("Geno2MP", geno2mp),
        ("PON_P2", pon_p2),
        ("Enformer", enformer),
        ("satMutMPRA", sat_mut_mpra),
        ("AVADA", avada),
        ("Mastermind", mastermind),
        ("MaveDB", mavedb),
        ("SpliceVault", splicevault),
        ("OpenTargets", opentargets),
        ("IntAct", intact),
        ("ReferenceQuality", reference_quality),
        ("StructuralVariantOverlap", sv_overlap),
    ]
}

/// Perl `split /\t/`: trailing empty fields are dropped.
pub fn perl_split_tab(l: &str) -> Vec<String> {
    let mut v: Vec<String> = l.split('\t').map(String::from).collect();
    while v.last().is_some_and(|s| s.is_empty()) {
        v.pop();
    }
    v
}

/// The last line `tabix -h FILE 1:1-1` prints, '#' included.
pub fn raw_last_header_line(f: &TabixFile) -> String {
    let mut last = f.header.last().cloned().unwrap_or_default();
    if let Some(l) = f.query_exact("1", 1, 1).pop() {
        last = l;
    }
    last
}

/// The last line `tabix -h FILE 1:1-1` prints, without a leading '#'.
pub fn last_header_line(f: &TabixFile) -> String {
    let last = raw_last_header_line(f);
    last.strip_prefix('#').map(String::from).unwrap_or(last)
}

/// File::Basename basename with `s/\.[^.]*?(.gz)?$//g`
pub fn basename_without_ext(file: &str) -> String {
    let b = file.rsplit('/').next().unwrap_or(file);
    let re = regex::Regex::new(r"\.[^.]*?(.gz)?$").unwrap();
    re.replace_all(b, "").into_owned()
}

/// A record with a position, alleles, a feature id and result values.
#[derive(Clone, Debug, Default)]
pub struct KeyedRec {
    pub start: i64,
    pub end: i64,
    pub r: String,
    pub alt: String,
    pub id: String,
    pub result: Vec<(String, V)>,
}

impl Rec for KeyedRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

// --------------------------------------------------- TranscriptAnnotator

struct TranscriptAnnotator {
    src: TabixSource<KeyedRec>,
    colnames: Vec<String>,
    cols: Vec<String>,
    trim: bool,
}

fn transcript_annotator(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let trim = h.get("trim").map(|v| crate::perl::truthy(Some(v))).unwrap_or(true);
    let Some(file) = h.get("file").cloned() else {
        return Err("\nERROR: No file specified\nTry using 'file=path/to/file.txt.gz'\n".into());
    };
    let mut src = TabixSource::open(&[file.clone()])?;
    src.user_params(&h);
    let last = last_header_line(&src.files[0]);
    let mut cols: Vec<String> = perl_split_tab(&last);
    if trim {
        cols = cols.into_iter().map(|c| c.trim().to_string()).collect();
    }
    for (i, v) in ["chr", "pos", "ref", "alt", "tr"].iter().enumerate() {
        let re = regex::Regex::new(&format!("(?i)^{v}")).unwrap();
        if !cols.iter().any(|c| re.is_match(c)) {
            eprintln!("WARNING: Name of column {i} ('{}') should start with '{v}'", cols.get(i).map(|s| s.as_str()).unwrap_or(""));
        }
    }
    let mut colnames: Vec<String> = cols.into_iter().skip(5).collect();
    let mut sel: Vec<String> = Vec::new();
    if let Some(c) = h.get("cols").filter(|c| crate::perl::truthy(Some(c))) {
        let mut invalid = Vec::new();
        for col in c.split(':') {
            let ok = regex::Regex::new(&format!("^{col}$")).map(|re| colnames.iter().any(|n| re.is_match(n))).unwrap_or(false);
            if ok {
                sel.push(col.to_string());
            } else {
                invalid.push(col.to_string());
            }
        }
        let valid = format!("Valid column names: {}\n", colnames.join(", "));
        if sel.is_empty() {
            return Err(format!("ERROR: no valid columns selected. {valid}"));
        } else if !invalid.is_empty() {
            eprint!("WARNING: columns {} not found in {file}. {valid}", invalid.join(", "));
        }
    } else {
        sel = colnames.clone();
    }
    if h.get("prefix").map(|p| p.as_str()) != Some("0") {
        let pre = h.get("prefix").filter(|p| crate::perl::truthy(Some(p))).cloned().unwrap_or_else(|| basename_without_ext(&file));
        colnames = colnames.into_iter().map(|c| format!("{pre}_{c}")).collect();
        sel = sel.into_iter().map(|c| format!("{pre}_{c}")).collect();
    }
    Ok(Box::new(TranscriptAnnotator { src, colnames, cols: sel, trim }))
}

impl Plugin for TranscriptAnnotator {
    fn name(&self) -> &str {
        "TranscriptAnnotator"
    }
    fn header(&self) -> Vec<(String, String)> {
        let f = &self.src.files[0].path;
        let mut out: Vec<(String, String)> = Vec::new();
        for c in &self.cols {
            if !out.iter().any(|(k, _)| k == c) {
                // keys missing from colnames come out undef
                let d = if self.colnames.contains(c) { format!("column from {f}") } else { String::new() };
                out.push((c.clone(), d));
            }
        }
        out
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let mut ids = vec![t.id.clone()];
        if let Some(r) = t.cache.as_ref().and_then(|c| c.refseq.clone()).filter(|r| r != "-") {
            ids.extend(r.split(',').map(String::from).filter(|s| !s.is_empty()));
        }
        let (colnames, cols, trim) = (self.colnames.clone(), self.cols.clone(), self.trim);
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let mut d = perl_split_tab(l);
            if trim {
                d = d.into_iter().map(|x| x.trim().to_string()).collect();
            }
            let g = |i: usize| d.get(i).cloned().unwrap_or_default();
            let start = crate::perl::num(&g(1)) as i64;
            let result = cols
                .iter()
                .map(|c| (c.clone(), pv(colnames.iter().position(|n| n == c).and_then(|i| d.get(5 + i)).map(|s| s.as_str()))))
                .collect();
            Some(KeyedRec { start, end: start, r: g(2), alt: g(3), id: g(4), result })
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        for d in data {
            if ids.contains(&d.id) && p.vf_matches(&d.r, &d.alt, d.start) {
                return Out::Fields(d.result);
            }
        }
        Out::none()
    }
}

// -------------------------------------------------- PhenotypeOrthologous

struct PhenoOrtho {
    src: TabixSource<KeyedRec>,
    model: Option<String>,
    all_headers: bool,
    json: bool,
}

fn phenotype_orthologous(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file").filter(|f| crate::perl::truthy(Some(f))).cloned() else {
        return Err("File needs to be specified to run the PhenotypeOrthologus plugin. \n".into());
    };
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&h);
    if super::init_assembly(cfg) != Some("GRCh38") {
        return Err("Assembly is not GRCh38, PhenotypeOrthologous only works with GRCh38. \n".into());
    }
    let mut model = h.get("model").cloned();
    if let Some(m) = &model {
        if !["rattus_norvegicus", "rat", "mouse", "mus_musculus"].contains(&m.as_str()) {
            return Err("PhenotypeOrthologous plugin reports phenotypes for mouse or rat orthologs only\n".into());
        }
        model = Some(if m == "rattus_norvegicus" { "rat".into() } else if m == "mus_musculus" { "mouse".into() } else { m.clone() });
    }
    Ok(Box::new(PhenoOrtho {
        src,
        model,
        all_headers: h.len() == 1,
        json: cfg.s("output_format") == Some("json") || cfg.on("json"),
    }))
}

const PO_RAT: [(&str, &str); 2] = [
    ("PhenotypeOrthologous_Rat_geneid", "PhenotypeOrthologous RatGene associated with Rat"),
    ("PhenotypeOrthologous_Rat_phenotype", "PhenotypeOrthologous RatPhenotypes associated with orthologous genes in Rat"),
];
const PO_MOUSE: [(&str, &str); 2] = [
    ("PhenotypeOrthologous_Mouse_geneid", "PhenotypeOrthologous MouseGene associated with Mouse"),
    ("PhenotypeOrthologous_Mouse_phenotype", "PhenotypeOrthologous MousePhenotypes associated with orthologous genes in Mouse"),
];

impl Plugin for PhenoOrtho {
    fn name(&self) -> &str {
        "PhenotypeOrthologous"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut out: Vec<(String, String)> = Vec::new();
        let rat = self.all_headers || self.model.as_deref() == Some("rat");
        let mouse = self.all_headers || self.model.as_deref() == Some("mouse");
        if rat {
            out.extend(PO_RAT.iter().map(|(k, d)| (k.to_string(), d.to_string())));
        }
        if mouse {
            out.extend(PO_MOUSE.iter().map(|(k, d)| (k.to_string(), d.to_string())));
        }
        out
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let gene = t.gene_id.clone().unwrap_or_default();
        let model = self.model.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("");
            let mut f: Vec<(String, Option<String>)> = Vec::new();
            for field in g(8).split(';') {
                let mut it = field.split('=');
                let k = it.next().unwrap_or("").to_string();
                let val = it.next().map(String::from);
                match f.iter_mut().find(|(x, _)| *x == k) {
                    Some(e) => e.1 = val,
                    None => f.push((k, val)),
                }
            }
            let get = |k: &str| f.iter().find(|(x, _)| x == k).and_then(|(_, v)| v.clone());
            let mut result = Vec::new();
            let mut put = |key: &str, src: &str, only_true: bool| {
                let v = get(src);
                if only_true && !crate::perl::truthy(v.as_deref()) {
                    return;
                }
                result.push((key.to_string(), pv(v.as_deref())));
            };
            match model.as_deref() {
                None => {
                    put("PhenotypeOrthologous_Rat_geneid", "Rat_gene_id", true);
                    put("PhenotypeOrthologous_Rat_phenotype", "Rat_Orthologous_phenotype", true);
                    put("PhenotypeOrthologous_Mouse_geneid", "Mouse_gene_id", true);
                    put("PhenotypeOrthologous_Mouse_phenotype", "Mouse_Orthologous_phenotype", true);
                }
                Some("rat") => {
                    put("PhenotypeOrthologous_Rat_geneid", "Rat_gene_id", false);
                    put("PhenotypeOrthologous_Rat_phenotype", "Rat_Orthologous_phenotype", false);
                }
                _ => {
                    put("PhenotypeOrthologous_Mouse_geneid", "Mouse_gene_id", false);
                    put("PhenotypeOrthologous_Mouse_phenotype", "Mouse_Orthologous_phenotype", false);
                }
            }
            Some(KeyedRec {
                start: crate::perl::num(g(3)) as i64,
                end: crate::perl::num(g(4)) as i64,
                id: get("gene_id").unwrap_or_default(),
                result,
                ..Default::default()
            })
        };
        let (mut s, mut e) = (p.vf.start, p.vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let data = match self.src.get_data(&p.vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let res = data.into_iter().find(|d| d.id == gene);
        if !self.json {
            return Out::Fields(res.map(|r| r.result).unwrap_or_default());
        }
        let split = res
            .map(|r| r.result)
            .unwrap_or_default()
            .into_iter()
            .map(|(k, v)| match (&v, k.contains("Phenotype")) {
                (V::S(s), true) => {
                    let re = regex::Regex::new(r"\|\s*").unwrap();
                    let mut parts: Vec<String> = re.split(s).map(String::from).collect();
                    while parts.last().is_some_and(|x| x.is_empty()) {
                        parts.pop();
                    }
                    (k, V::L(parts))
                }
                (V::Undef, true) => (k, V::L(vec![])),
                _ => (k, v),
            })
            .collect();
        Out::Fields(vec![("PhenotypeOrthologous".into(), V::H(split))])
    }
}

// ------------------------------------------------------------- FunMotifs

#[derive(Clone, Debug, Default)]
struct MapRec {
    start: i64,
    end: i64,
    vals: Vec<(String, Option<String>)>,
}

impl Rec for MapRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

struct FunMotifs {
    src: TabixSource<MapRec>,
    headers: Vec<String>,
    /// run() shifts the file name off its parameters
    params: std::sync::Mutex<Vec<String>>,
}

fn funmotifs(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if params.len() < 2 {
        return Err("Insufficient input parameters found for FunMotifs plugin\n".into());
    }
    let h = params_to_hash(&params).unwrap_or_default();
    let file = params[0].clone();
    let mut src = TabixSource::open(&[file.clone()])?.no_expand();
    src.user_params(&h);
    // `bgzip -d -s 10000 FILE | head -n 1`
    let mut headers = Vec::new();
    if let Ok(f) = std::fs::File::open(&file) {
        use std::io::BufRead;
        let mut r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f));
        let mut l = String::new();
        if r.read_line(&mut l).is_ok() && !l.is_empty() {
            headers = l.split('\t').map(|x| x.trim_end().to_string()).collect();
            while headers.last().is_some_and(|x| x.is_empty()) {
                headers.pop();
            }
        }
    }
    if headers.is_empty() {
        eprintln!("Unable to find header information within {file}");
    }
    Ok(Box::new(FunMotifs { src, headers, params: std::sync::Mutex::new(params) }))
}

impl Plugin for FunMotifs {
    fn name(&self) -> &str {
        "FunMotifs"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("FunMotifs".into(), "Annotated Transcription Factor Motifs".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let (mut s, mut e) = (p.vf.start, p.vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let headers = self.headers.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<MapRec> {
            let v = perl_split_tab(l);
            let vals: Vec<(String, Option<String>)> = headers.iter().enumerate().map(|(i, h)| (h.clone(), v.get(i).cloned())).collect();
            let get = |k: &str| vals.iter().rev().find(|(h, _)| h == k).and_then(|(_, v)| v.clone());
            let start = crate::perl::num(&get("start").unwrap_or_default()) as i64;
            let end = crate::perl::num(&get("end").unwrap_or_default()) as i64;
            Some(MapRec { start, end, vals })
        };
        let data = match self.src.get_data(&p.vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let params = {
            let mut ps = self.params.lock().unwrap();
            let re = regex::Regex::new("(?i).gz").unwrap();
            if ps.first().is_some_and(|x| re.is_match(x)) {
                ps.remove(0);
            }
            ps.clone()
        };
        let res = data.into_iter().next();
        let mut out: Vec<(String, V)> = Vec::new();
        for para in params {
            if !self.headers.contains(&para) {
                continue;
            }
            let v = res.as_ref().and_then(|r| r.vals.iter().rev().find(|(h, _)| *h == para).and_then(|(_, v)| v.clone()));
            if let Some(v) = v {
                let k = format!("FM{para}");
                out.retain(|(x, _)| *x != k);
                out.push((k, V::S(v)));
            }
        }
        Out::Fields(out)
    }
}

// --------------------------------------------------------------- Geno2MP

struct Geno2Mp {
    src: TabixSource<KeyedRec>,
    cols: Vec<String>,
    url: bool,
    header: Vec<(String, String)>,
}

fn geno2mp(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file").cloned() else {
        return Err("\nERROR: No Geno2MP file specified\nTry using 'file=path/to/Geno2MP/file.vcf.gz'\n".into());
    };
    let src = TabixSource::open(&[file])?.no_expand();
    let url = h.get("url").is_some_and(|v| crate::perl::truthy(Some(v)));
    let cols: Vec<String> = match h.get("cols").filter(|c| crate::perl::truthy(Some(c))) {
        Some(c) => c.split(':').map(String::from).collect(),
        None => vec!["HPO_CT".into()],
    };
    let re = regex::Regex::new(r#".*ID=(.*?),.*,Description="(.*)".*"#).unwrap();
    let mut header: Vec<(String, String)> = Vec::new();
    let mut lines = src.files[0].header.clone();
    lines.extend(src.files[0].query_exact("1", 1, 1));
    for l in &lines {
        if !l.contains("##INFO") {
            continue;
        }
        let Some(m) = re.captures(l) else { continue };
        let (mut col, mut desc) = (m[1].to_string(), m[2].to_string());
        if !cols.contains(&col) {
            continue;
        }
        if col.contains("HPO_CT") {
            col = "HPO_count".into();
            desc = "Number of phenotypic profiles in Geno2MP".into();
        }
        let k = format!("Geno2MP_{col}");
        header.retain(|(x, _)| *x != k);
        header.push((k, desc));
    }
    if url {
        header.retain(|(x, _)| x != "Geno2MP_URL");
        header.push(("Geno2MP_URL".into(), "Link to Geno2MP variant page".into()));
    }
    Ok(Box::new(Geno2Mp { src, cols, url, header }))
}

impl Plugin for Geno2Mp {
    fn name(&self) -> &str {
        "Geno2MP"
    }
    fn header(&self) -> Vec<(String, String)> {
        self.header.clone()
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let (cols, url) = (self.cols.clone(), self.url);
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("");
            let (chrom, pos, r, alt) = (g(0), g(1), g(3), g(4));
            let mut res: Vec<(String, V)> = Vec::new();
            let mut grch37: Option<String> = None;
            for att in g(7).split(';') {
                let mut it = att.split('=');
                let col = it.next().unwrap_or("").to_string();
                let val = it.next().map(String::from);
                if col == "GRCh37" {
                    grch37 = val.clone();
                }
                if cols.contains(&col) {
                    let c = if col.contains("HPO_CT") { "HPO_count".to_string() } else { col };
                    let k = format!("Geno2MP_{c}");
                    res.retain(|(x, _)| *x != k);
                    res.push((k, pv(val.as_deref())));
                }
            }
            if url {
                let typ = if alt.len() == 1 && r.len() == 1 { "snp" } else { "indel" };
                let (c, p) = match grch37.as_deref().filter(|g| crate::perl::truthy(Some(g))) {
                    Some(g) => {
                        let mut it = g.split('_');
                        (it.next().unwrap_or("").to_string(), it.next().unwrap_or("").to_string())
                    }
                    None => (chrom.to_string(), pos.to_string()),
                };
                res.retain(|(x, _)| x != "Geno2MP_URL");
                res.push(("Geno2MP_URL".into(), V::S(format!("https://geno2mp.gs.washington.edu/Geno2MP/#/variant/{c}/{p}/{r}%3E{alt}/{typ}"))));
            }
            let start = crate::perl::num(pos) as i64;
            Some(KeyedRec { start, end: 0, r: r.into(), alt: alt.into(), id: String::new(), result: res })
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        for d in data {
            if p.vf_matches(&d.r, &d.alt, d.start) {
                return Out::Fields(d.result);
            }
        }
        Out::none()
    }
}

// ---------------------------------------------------------------- PON_P2

struct PonP2 {
    src: Option<TabixSource<KeyedRec>>,
    command: Option<String>,
    hg: Option<String>,
}

fn pon_p2(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let (mut pyscript, mut hg, mut src) = (None, None, None);
    if h.is_empty() {
        pyscript = params.first().cloned();
        hg = params.get(1).cloned();
    } else if let Some(f) = h.get("file") {
        if !std::path::Path::new(f).exists() {
            return Err("\nERROR: No PON_P2 file specified\nTry using 'file=path/to/file.txt.gz'\n".into());
        }
        src = Some(TabixSource::open(&[f.clone()])?);
    } else {
        pyscript = h.get("pyscript").cloned();
        hg = h.get("hg").cloned();
    }
    if src.is_none() {
        let Some(py) = &pyscript else {
            return Err("ERROR: Path to python script not specified! Specify path to python script e.g. --plugin PON_P2,/path/to/python/client/for/ponp2.py,[hg37/hg38]\\n".into());
        };
        let Some(g) = &hg else {
            return Err("ERROR: Reference genome not specified! Specify the reference genome after the path to python file e.g. --plugin PON_P2,/path/to/python/client/for/ponp2.py,[hg37/hg38]\\n".into());
        };
        if g != "hg37" && g != "hg38" {
            return Err("ERROR: Wrong reference genome specified! It should be either 'hg37' or 'hg38'\n".into());
        }
        if !std::path::Path::new(py).exists() {
            return Err("ERROR: Incorrect path to ponp2.py\\n".into());
        }
    }
    Ok(Box::new(PonP2 { src, command: pyscript, hg }))
}

impl Plugin for PonP2 {
    fn name(&self) -> &str {
        "PON_P2"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("PON_P2".into(), "PON-P2 prediction and score for amino acid substitutions".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let vf = p.vf;
        if vf.start != vf.end {
            return Out::none();
        }
        let r = vf.ref_allele();
        if !(r.len() == 1 && b"ACGT".contains(&r.as_bytes()[0])) {
            return Out::none();
        }
        if let Some(src) = &self.src {
            let parse = |l: &str, _: &TabixFile| -> Option<KeyedRec> {
                let v: Vec<&str> = l.split('\t').collect();
                let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
                Some(KeyedRec {
                    start: crate::perl::num(&g(1)) as i64,
                    end: crate::perl::num(&g(2)) as i64,
                    r: g(3),
                    alt: g(4),
                    id: g(6),
                    result: vec![("pred".into(), V::S(g(7))), ("class".into(), V::S(g(9)))],
                })
            };
            let data = match src.get_data(&vf.chr, vf.start, vf.end, None, &parse) {
                Ok(d) => d,
                Err(e) => return Out::Die(e),
            };
            for d in data {
                if !p.vf_matches(&d.r, &d.alt, d.start) {
                    continue;
                }
                let ps = p.a.r.translation_start.map(|x| x.to_string()).unwrap_or_default();
                let pa = p.pep_allele_string().unwrap_or("");
                let aa: Vec<&str> = pa.split('/').collect();
                let (a0, a1) = (aa.first().copied().unwrap_or(""), aa.get(1).copied().unwrap_or(""));
                if d.id == format!("{a0}{ps}{a1}") || d.id == format!("{a1}{ps}{a0}") {
                    let s = |k: &str| match d.result.iter().find(|(x, _)| x == k) {
                        Some((_, V::S(v))) => v.clone(),
                        _ => String::new(),
                    };
                    return Out::one("PON_P2", format!("{}({})", s("pred"), s("class")));
                }
                return Out::none();
            }
            return Out::none();
        }
        // the PON-P2 python client
        for alt in p.alt_alleles() {
            let v = format!("{}_{}_{}_{}", vf.chr, vf.start, r, alt);
            let out = std::process::Command::new("python2").arg(self.command.as_deref().unwrap_or("")).arg(&v).arg(self.hg.as_deref().unwrap_or("")).output();
            let Ok(o) = out else { return Out::none() };
            let res: String = String::from_utf8_lossy(&o.stdout).replace(['\r', '\n'], "");
            if res.is_empty() || res == "0" {
                return Out::none();
            }
            let mut it = res.split('\t');
            let (pred, prob) = (it.next().unwrap_or(""), it.next().unwrap_or(""));
            if pred == "cannot" {
                return Out::none();
            }
            return if crate::perl::truthy(Some(pred)) && crate::perl::truthy(Some(prob)) {
                Out::one("PON_P2", format!("{pred}({prob})"))
            } else {
                Out::none()
            };
        }
        Out::none()
    }
}

// -------------------------------------------------------------- Enformer

struct Enformer {
    src: TabixSource<KeyedRec>,
    sad: bool,
    sar: bool,
    pc: bool,
    only_file: bool,
}

fn enformer(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut h = params_to_hash(&params)?;
    if h.is_empty() {
        return Err("File needs to be specified to run the Enformer plugin. File can be downloaded from  https://ftp.ensembl.org/pub/current_variation/Enformer \n".into());
    }
    let file = h.get("file").cloned().unwrap_or_default();
    let t = |k: &str| h.get(k).is_some_and(|v| crate::perl::truthy(Some(v)));
    let (sad, sar, pc) = (t("SAD"), t("SAR"), t("PC"));
    for k in ["SAD", "SAR", "PC"] {
        if h.get(k).map(|v| v.as_str()) == Some("0") {
            h.remove(k);
        }
    }
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&h);
    Ok(Box::new(Enformer { src, sad, sar, pc, only_file: h.len() == 1 }))
}

impl Plugin for Enformer {
    fn name(&self) -> &str {
        "Enformer"
    }
    fn header(&self) -> Vec<(String, String)> {
        let sad = ("Enformer_SAD".to_string(), "Predictions of variant impact on gene expression. SNP Activity Difference (SAD) scores".to_string());
        let sar = ("Enformer_SAR".to_string(), "Predictions of variant impact on gene expression. SNP Activity Difference logarithm computing".to_string());
        let pc = ("Enformer_PC".to_string(), "Predictions of variant impact on gene expression. Principal components of variant-effect scores".to_string());
        let mut out = Vec::new();
        if self.only_file || self.sad || self.pc {
            out.push(sad);
        }
        if self.only_file || self.sar || self.pc {
            out.push(sar);
        }
        if self.pc {
            out.push(pc);
        }
        out
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let parse = |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("");
            let data = g(7);
            let parts: Vec<&str> = data.split("SAD").collect();
            let poc = parts.first().copied().unwrap_or("").to_string();
            let other: Vec<&str> = parts.get(1).map(|x| x.split(';').collect()).unwrap_or_default();
            let sad = other.first().map(|x| x.replacen('=', "", 1)).unwrap_or_default();
            let sar = other
                .get(1)
                .map(|x| match x.rfind('=') {
                    Some(i) if i > 0 => x[i + 1..].to_string(),
                    _ => x.to_string(),
                })
                .unwrap_or_default();
            Some(KeyedRec {
                start: crate::perl::num(g(1)) as i64,
                end: 0,
                r: g(3).into(),
                alt: g(4).into(),
                id: poc,
                result: vec![("Enformer_SAD".into(), V::S(sad)), ("Enformer_SAR".into(), V::S(sar))],
            })
        };
        let (mut s, mut e) = (p.vf.start, p.vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let data = match self.src.get_data(&p.vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        for d in data {
            if !p.vf_matches(&d.r, &d.alt, d.start) {
                continue;
            }
            if self.only_file {
                return Out::Fields(d.result);
            }
            if self.pc {
                let mut r = d.result.clone();
                r.push(("Enformer_PC".into(), V::S(d.id.clone())));
                return Out::Fields(r);
            }
            if self.sad {
                return Out::Fields(vec![d.result[0].clone()]);
            }
            if self.sar {
                return Out::Fields(vec![d.result[1].clone()]);
            }
        }
        Out::none()
    }
}

// ------------------------------------------------------------ satMutMPRA

const MPRA_REPL: [&str; 8] = ["LDLR.2", "SORT1.2", "SORT1-flip", "PKLR-48h", "ZRSh-13h2", "TERT-GAa", "TERT-GBM", "TERT-GSc"];

struct SatMutMpra {
    src: TabixSource<MapRec>,
    headers: Vec<String>,
    /// selected columns, in output order
    fields: Vec<String>,
    pvalue: f64,
    incl_repl: bool,
    sep: &'static str,
    json: bool,
}

fn sat_mut_mpra(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let file = h.get("file").cloned().unwrap_or_default();
    let src = TabixSource::open(&[file.clone()])?.no_expand();
    let vcf = cfg.s("output_format") == Some("vcf") || cfg.on("vcf");
    let json = cfg.s("output_format") == Some("json") || cfg.on("json");
    let headers: Vec<String> = raw_last_header_line(&src.files[0]).split_whitespace().map(String::from).collect();
    if headers.is_empty() {
        return Err(format!("ERROR: Could not read headers from {file}\n"));
    }
    let mut cols: Vec<(String, usize)> = Vec::new();
    let set = |cols: &mut Vec<(String, usize)>, k: &str, i: usize| match cols.iter_mut().find(|(x, _)| x == k) {
        Some(e) => e.1 = i,
        None => cols.push((k.to_string(), i)),
    };
    match h.get("cols").filter(|c| crate::perl::truthy(Some(c))) {
        Some(c) => {
            let mut i = 0usize;
            for col in c.split(':') {
                if col.is_empty() {
                    continue;
                }
                if col == "ALL" {
                    cols.clear();
                    for hd in &headers {
                        set(&mut cols, hd, i);
                        i += 1;
                    }
                    break;
                }
                if !headers.iter().any(|x| x == col) {
                    return Err(format!("ERROR: Column {col} not found in header for file {file}. Available columns are:\n{}\n", headers.join(",")));
                }
                set(&mut cols, col, i);
                i += 1;
            }
        }
        None => {
            for (k, i) in [("Value", 1), ("P-Value", 2), ("Element", 3)] {
                set(&mut cols, k, i);
            }
        }
    }
    cols.sort_by_key(|(_, i)| *i);
    let pvalue = h.get("pvalue").map(|v| crate::perl::num(v)).unwrap_or(0.00001);
    let incl_repl = h.get("incl_repl").is_some_and(|v| crate::perl::truthy(Some(v)));
    Ok(Box::new(SatMutMpra {
        src,
        headers,
        fields: cols.into_iter().map(|(k, _)| k).collect(),
        pvalue,
        incl_repl,
        sep: if vcf { "+" } else { "|" },
        json,
    }))
}

impl Plugin for SatMutMpra {
    fn name(&self) -> &str {
        "satMutMPRA"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("satMutMPRA".into(), format!("satMutMPRA data for variation in 21 regulatory features. Format: {}", self.fields.join(self.sep)))]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let r = vf.ref_allele();
        let alts = p.alt_alleles();
        let (mut s, mut e) = (vf.start, vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let headers = self.headers.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<MapRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let mut vals: Vec<(String, Option<String>)> = Vec::new();
            for (i, hd) in headers.iter().enumerate() {
                let x = v.get(i).map(|x| x.to_string());
                match vals.iter_mut().find(|(k, _)| k == hd) {
                    Some(e) => e.1 = x,
                    None => vals.push((hd.clone(), x)),
                }
            }
            // BaseVepTabixPlugin's default get_start/get_end read the
            // 'start'/'end' keys
            let num = |k: &str| vals.iter().find(|(x, _)| x == k).and_then(|(_, v)| v.as_deref()).map(|v| crate::perl::num(v) as i64).unwrap_or(0);
            Some(MapRec { start: num("start"), end: num("end"), vals })
        };
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let mut seen: std::collections::HashSet<Vec<Option<String>>> = Default::default();
        let (mut res_h, mut res_s) = (Vec::new(), Vec::new());
        for d in data {
            let get = |k: &str| d.vals.iter().find(|(x, _)| x == k).and_then(|(_, v)| v.clone());
            if crate::perl::num(&get("P-Value").unwrap_or_default()) >= self.pvalue {
                continue;
            }
            if get("Ref").as_deref().unwrap_or("") != r || !alts.iter().any(|a| Some(a.as_str()) == get("Alt").as_deref()) {
                continue;
            }
            if !self.incl_repl && MPRA_REPL.contains(&get("Element").unwrap_or_default().as_str()) {
                continue;
            }
            let sel: Vec<(String, Option<String>)> = d.vals.iter().filter(|(k, _)| self.fields.contains(k)).cloned().collect();
            // VEP keys this on `join(",", values %tmp_return)`, which only
            // catches a repeat when Perl happens to order both hashes alike;
            // repeats are always removed here.
            if !seen.insert(sel.iter().map(|(_, v)| v.clone()).collect()) {
                continue;
            }
            res_s.push(
                self.fields
                    .iter()
                    .map(|f| sel.iter().find(|(k, _)| k == f).and_then(|(_, v)| v.clone()).unwrap_or_default())
                    .collect::<Vec<_>>()
                    .join(self.sep),
            );
            res_h.push(V::H(sel.into_iter().map(|(k, v)| (k, pv(v.as_deref()))).collect()));
        }
        if res_s.is_empty() {
            return Out::none();
        }
        if self.json {
            Out::Fields(vec![("satMutMPRA".into(), V::A(res_h))])
        } else {
            Out::Fields(vec![("satMutMPRA".into(), V::L(res_s))])
        }
    }
}

// ----------------------------------------------------------------- AVADA

struct Avada {
    src: TabixSource<MapRec>,
    feature_match_by: Option<String>,
    variant_string: bool,
    json: bool,
}

fn avada(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file").cloned() else {
        return Err("\n  ERROR: No file specified\nTry using 'AVADA,file=path/to/file.tsv.gz'\n".into());
    };
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&h);
    let fmb = h.get("feature_match_by").cloned();
    if fmb.as_deref() == Some("refseq_id") && cfg.s("refseq").is_none() && cfg.s("merged").is_none() {
        return Err("\n ERROR: Matching by Refseq ID requires the option --refseq or --merged \n".into());
    }
    Ok(Box::new(Avada {
        src,
        feature_match_by: fmb.filter(|f| crate::perl::truthy(Some(f))),
        variant_string: h.get("original_variant_string").is_some_and(|v| crate::perl::truthy(Some(v))),
        json: cfg.s("output_format") == Some("json") || cfg.on("json"),
    }))
}

impl Avada {
    fn out_key(&self) -> &'static str {
        match (self.feature_match_by.is_some(), self.variant_string) {
            (false, false) => "AVADA_PMID",
            (false, true) => "AVADA_PMID_WITH_VARIANT",
            (true, false) => "AVADA_PMID_WITH_FEATURE",
            (true, true) => "AVADA_PMID_WITH_FEATURE_AND_VARIANT",
        }
    }
}

impl Plugin for Avada {
    fn name(&self) -> &str {
        "AVADA"
    }
    fn header(&self) -> Vec<(String, String)> {
        let d = match self.out_key() {
            "AVADA_PMID" => "PubMed ID evidence for the variant as reported by AVADA",
            "AVADA_PMID_WITH_VARIANT" => "PubMed ID evidence for the variant as reported by AVADA along with original variant string. The string is of format: PMID%variant_string",
            "AVADA_PMID_WITH_FEATURE" => "PubMed ID evidence for the variant as reported by AVADA along with feature id. The string is of format: PMID%feature_id",
            _ => "PubMed ID evidence for the variant as reported by AVADA along with feature id and original variant string. The string is of format: PMID%feature_id%variant_string",
        };
        vec![(self.out_key().into(), d.into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if p.has_term("downstream_gene_variant") || p.has_term("upstream_gene_variant") {
            return Out::none();
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let (mut s, mut e) = (p.vf.start, p.vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let parse = |l: &str, _: &TabixFile| -> Option<MapRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("");
            let (mut pmid, mut gid, mut sym, mut rs, mut ovs): (Option<&str>, Option<&str>, Option<&str>, Option<&str>, Option<&str>) = (None, None, None, None, None);
            for val in g(7).split(';') {
                if val.contains("PMID") {
                    pmid = Some(val);
                }
                if val.contains("ENSEMBL_ID") {
                    gid = Some(val);
                }
                if val.contains("GENE_SYMBOL") {
                    sym = Some(val);
                }
                if val.contains("REFSEQ_ID") {
                    rs = Some(val);
                }
                if val.contains("ORIGINAL_VARIANT_STRING") {
                    ovs = Some(val);
                }
            }
            let strip = |x: Option<&str>, pre: &str| x.map(|x| x.replacen(pre, "", 1));
            Some(MapRec {
                start: crate::perl::num(g(1)) as i64,
                end: crate::perl::num(g(1)) as i64,
                vals: vec![
                    ("AVADA_ALT".into(), Some(g(4).to_string())),
                    ("AVADA_PMID".into(), strip(pmid, "PMID=")),
                    ("AVADA_ENSEMBL_ID".into(), strip(gid, "ENSEMBL_ID=")),
                    ("AVADA_GENE_SYMBOL".into(), strip(sym, "GENE_SYMBOL=")),
                    ("AVADA_REFSEQ_ID".into(), strip(rs, "REFSEQ_ID=")),
                    ("AVADA_VARIANT_STRING".into(), strip(ovs, "ORIGINAL_VARIANT_STRING=")),
                ],
            })
        };
        let get = |d: &MapRec, k: &str| d.vals.iter().find(|(x, _)| x == k).and_then(|(_, v)| v.clone());
        let fetch = || self.src.get_data(&p.vf.chr, s, e, None, &parse);
        let (data, feature_key) = match self.feature_match_by.as_deref() {
            None => (fetch(), ""),
            Some("gene_symbol") => {
                let sym = t.symbol.clone().unwrap_or_default();
                (fetch().map(|d| d.into_iter().filter(|x| get(x, "AVADA_GENE_SYMBOL").unwrap_or_default() == sym).collect()), "AVADA_GENE_SYMBOL")
            }
            Some("ensembl_gene_id") => {
                let g = t.gene_id.clone().unwrap_or_default();
                (fetch().map(|d| d.into_iter().filter(|x| get(x, "AVADA_ENSEMBL_ID").unwrap_or_default() == g).collect()), "AVADA_ENSEMBL_ID")
            }
            // the plugin filters a list it never filled
            Some("refseq_id") => (Ok(vec![]), "AVADA_REFSEQ_ID"),
            Some(_) => {
                // a die without a newline (Perl adds its source location)
                return Out::Die("ERROR: feature_match_by can only take one of the options gene_symbol|ensembl_gene_id|refseq_id\n".into());
            }
        };
        let data = match data {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let alt = &p.a.allele;
        let mut seen = std::collections::HashSet::new();
        let mut out: Vec<V> = Vec::new();
        for d in &data {
            if get(d, "AVADA_ALT").as_deref() != Some(alt.as_str()) {
                continue;
            }
            let pmid = get(d, "AVADA_PMID");
            let feat = if self.feature_match_by.is_some() { Some(get(d, feature_key)) } else { None };
            let vs = if self.variant_string { Some(get(d, "AVADA_VARIANT_STRING")) } else { None };
            let (key, val) = if !self.json {
                let mut parts = vec![pmid.clone().unwrap_or_default()];
                if let Some(f) = &feat {
                    parts.push(f.clone().unwrap_or_default());
                }
                if let Some(v) = &vs {
                    parts.push(v.clone().unwrap_or_default());
                }
                let j = parts.join("%");
                (j.clone(), V::S(j))
            } else {
                let mut hh = vec![("avada_pmid".to_string(), pv(pmid.as_deref()))];
                if let Some(v) = &vs {
                    hh.push(("avada_variant_string".into(), pv(v.as_deref())));
                }
                if let Some(f) = &feat {
                    hh.push(("avada_feature_id".into(), pv(f.as_deref())));
                }
                // VEP joins the values in hash order; any fixed order serves
                // to find repeats
                let k = [pmid.clone(), vs.clone().flatten(), feat.clone().flatten()].iter().map(|x| x.clone().unwrap_or_default()).collect::<Vec<_>>().join("%");
                (k, V::H(hh))
            };
            if !seen.insert(key) {
                continue;
            }
            out.push(val);
        }
        if out.is_empty() {
            return Out::none();
        }
        let v = if self.json {
            V::A(out)
        } else {
            V::L(out.into_iter().map(|x| x.join(",")).collect())
        };
        Out::Fields(vec![(self.out_key().into(), v)])
    }
}

// ------------------------------------------------------------ Mastermind

#[derive(Clone, Debug, Default)]
struct MmRec {
    start: i64,
    r: String,
    alt: String,
    aa: Vec<String>,
    result: Vec<(String, V)>,
    is_fs: bool,
    is_nonsense: bool,
    is_only_utr: bool,
    is_utr: bool,
    is_other: bool,
}

impl Rec for MmRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        // BaseVepTabixPlugin::get_end reads the absent 'end' key
        0
    }
}

struct Mastermind {
    src: TabixSource<MmRec>,
    mutation_off: bool,
    only_mmid3: bool,
    url: bool,
    nc: NcName,
}

fn mastermind(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let t = |x: Option<&String>| x.is_some_and(|v| crate::perl::truthy(Some(v)));
    let (file, m, o, u) = if h.is_empty() {
        (params.first().cloned().unwrap_or_default(), t(params.get(1)), t(params.get(2)), t(params.get(3)))
    } else {
        (h.get("file").cloned().unwrap_or_default(), t(h.get("mutations")), t(h.get("var_iden")), t(h.get("url")))
    };
    let mut src = TabixSource::open(&[file])?.no_expand();
    src.user_params(&h);
    Ok(Box::new(Mastermind {
        src,
        mutation_off: m,
        only_mmid3: o,
        url: u,
        nc: NcName::new(cfg),
    }))
}

/// The RefSeq (NC_) name of a chromosome, from the cache's chromosome
/// synonyms, as Mastermind and ReferenceQuality look it up.
struct NcName {
    cache: bool,
    synonyms_file: Option<String>,
    syn: std::sync::Mutex<Option<HashMap<String, Vec<String>>>>,
    found: std::sync::Mutex<HashMap<String, String>>,
}

impl NcName {
    fn new(cfg: &Config) -> NcName {
        NcName { cache: cfg.on("cache"), synonyms_file: cfg.s("synonyms").map(String::from), syn: Default::default(), found: Default::default() }
    }
    /// VEP's chromosome_synonyms (split on whitespace, both directions)
    fn synonyms(&self, chr: &str) -> Vec<String> {
        let mut g = self.syn.lock().unwrap();
        let m = g.get_or_insert_with(|| {
            let mut m: HashMap<String, Vec<String>> = HashMap::new();
            if let Some(f) = &self.synonyms_file {
                if let Ok(txt) = std::fs::read_to_string(f) {
                    for l in txt.lines() {
                        let mut it = l.split_whitespace();
                        let Some(r) = it.next() else { continue };
                        for s in it {
                            for (a, b) in [(r, s), (s, r)] {
                                let e = m.entry(a.to_string()).or_default();
                                if !e.iter().any(|x| x == b) {
                                    e.push(b.to_string());
                                }
                            }
                        }
                    }
                }
            }
            m
        });
        m.get(chr).cloned().unwrap_or_default()
    }
    fn get(&self, chr: &str) -> Option<String> {
        if let Some(c) = self.found.lock().unwrap().get(chr) {
            return Some(c.clone());
        }
        if !self.cache {
            return None;
        }
        let mut nc: Vec<String> = self.synonyms(chr).into_iter().filter(|s| s.contains("NC_")).collect();
        if nc.is_empty() && chr.starts_with("chr") {
            let tmp = regex::Regex::new("(?i)^chr").unwrap().replace(chr, "").into_owned();
            nc = self.synonyms(&tmp).into_iter().filter(|s| s.contains("NC_")).collect();
        }
        let c = nc.into_iter().next()?;
        self.found.lock().unwrap().insert(chr.to_string(), c.clone());
        Some(c)
    }
}

impl Plugin for Mastermind {
    fn name(&self) -> &str {
        "Mastermind"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h = Vec::new();
        if !self.only_mmid3 {
            h.push(("Mastermind_counts".into(), "Mastermind number of citations in the medical literature. Output includes three unique counts: MMCNT1|MMCNT2|MMCNT3. MMCNT1 - Count of Mastermind articles with cDNA matches for this specific variant; MMCNT2 - Count of Mastermind articles with variants either explicitly matching at the cDNA level or given only at protein level; MMCNT3 - Count of Mastermind articles including other DNA-level variants resulting in the same amino acid change.".into()));
        }
        h.push(("Mastermind_MMID3".into(), "Mastermind MMID3 variant identifier(s), as gene:key. Link to the Genomenon Mastermind Genomic Search Engine.".into()));
        if self.url {
            h.push(("Mastermind_URL".into(), "Mastermind URL".into()));
        }
        h
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let vf = p.vf;
        let Some(new_chr) = self.nc.get(&vf.chr) else { return Out::none() };
        let (only_mmid3, url) = (self.only_mmid3, self.url);
        let parse = move |l: &str, _: &TabixFile| -> Option<MmRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("");
            let (mut c1, mut c2, mut c3, mut id) = ("", "", "", "");
            for val in g(7).split(';') {
                if val.contains("MMCNT1") {
                    c1 = val;
                }
                if val.contains("MMCNT2") {
                    c2 = val;
                }
                if val.contains("MMCNT3") {
                    c3 = val;
                }
                if val.contains("MMID3") {
                    id = val;
                }
            }
            let re = |p: &str| regex::Regex::new(p).unwrap();
            let is_fs = id.contains("fs");
            let mut r = MmRec { start: crate::perl::num(g(1)) as i64, r: g(3).into(), alt: g(4).into(), is_fs, ..Default::default() };
            if re("[0-9]+X").is_match(id) {
                r.is_nonsense = true;
            } else if re("UTR$").is_match(id) {
                r.is_only_utr = true;
            } else if re("UTRs|UTRi").is_match(id) {
                r.is_utr = true;
            } else if re("sa|sd|int|sra|srd").is_match(id) {
                r.is_other = true;
            }
            let c1 = c1.replacen("MMCNT1=", "", 1);
            let c2 = c2.replacen("MMCNT2=", "", 1);
            let c3 = c3.replacen("MMCNT3=", "", 1);
            let id = id.replacen("MMID3=", "", 1);
            if !only_mmid3 {
                r.result.push(("Mastermind_counts".into(), V::S(format!("{c1}|{c2}|{c3}"))));
            }
            r.result.push(("Mastermind_MMID3".into(), V::S(id.clone())));
            let (r1, r2) = (re(r".*:[A-Za-z]+"), re(r"[A-Za-z]+|\*"));
            let mut parts: Vec<&str> = id.split(',').collect();
            while parts.last().is_some_and(|x| x.is_empty()) {
                parts.pop();
            }
            r.aa = parts
                .into_iter()
                .map(|a| {
                    let a = r1.replacen(a, 1, "").into_owned();
                    r2.replacen(&a, 1, "").into_owned()
                })
                .collect();
            if url {
                let u: Vec<String> = id.split(',').filter(|x| !x.is_empty()).map(|x| format!("https://mastermind.genomenon.com/detail?mutation={x}")).collect();
                r.result.push(("Mastermind_URL".into(), V::S(u.join(","))));
            }
            Some(r)
        };
        let (mut s, mut e) = (vf.start, vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let data = match self.src.get_data(&new_chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        if data.is_empty() {
            return Out::none();
        }
        let mut ref_allele = vf.ref_allele();
        let mut alt_allele = p.alt_alleles().join(",");
        let r = &p.a.r;
        let tl_s = r.translation_start;
        let tl_e = r.translation_end;
        let aa_string = p.pep_allele_string();
        let is_intron = r.intron_number.is_some();
        let has_cdna = r.cdna_start.is_some();
        let (utr5, utr3) = match &t.coding {
            Some(c) => (c.cdna_coding_start > 1, c.cdna_coding_end < t.length),
            None => (false, false),
        };
        let mut result: Option<Vec<(String, V)>> = None;
        for d in &data {
            if vf.allele_string.contains('-') {
                let seq = p.ctx.map(|c| c.seq).filter(|s| !s.is_empty());
                let rec = crate::genomic::to_vcf_record(vf, seq);
                ref_allele = rec[3].clone();
                alt_allele = rec[4].clone();
            }
            let ref_comp = crate::seq::revcomp(&ref_allele);
            for alt in alt_allele.split(',') {
                let alt_comp = crate::seq::revcomp(alt);
                if !((ref_allele == d.r && alt == d.alt) || (ref_comp == d.r && alt_comp == d.alt)) {
                    continue;
                }
                if self.mutation_off {
                    result = Some(d.result.clone());
                    continue;
                }
                for aa in &d.aa {
                    let num = |x: &str| crate::perl::num(x) as i64;
                    if d.is_only_utr && !is_intron && has_cdna && (utr5 || utr3) {
                        result = Some(d.result.clone());
                    }
                    // `defined(grep ...)` always holds
                    if d.is_utr {
                        result = Some(d.result.clone());
                    } else if d.is_fs && aa_string.is_some_and(|a| a.contains('X')) {
                        result = Some(d.result.clone());
                    } else if d.is_nonsense && tl_s.is_some() && aa_string.is_some_and(|a| a.contains('*')) && regex::Regex::new(r"^-?\d+$").unwrap().is_match(aa) {
                        if tl_s == Some(num(aa)) {
                            result = Some(d.result.clone());
                        }
                    } else if d.is_other && is_intron {
                        result = Some(d.result.clone());
                    }
                    if aa.contains("UTR") || !has_cdna {
                        continue;
                    }
                    if let (Some(ps), Some(pe)) = (tl_s, tl_e) {
                        if ps as f64 == crate::perl::num(aa) || pe as f64 == crate::perl::num(aa) {
                            result = Some(d.result.clone());
                        }
                    }
                }
            }
        }
        Out::Fields(result.unwrap_or_default())
    }
}

// ---------------------------------------------------------------- MaveDB

/// Bio::SeqUtils::seq3
pub fn seq3(s: &str) -> String {
    s.chars()
        .map(|c| match c {
            'A' => "Ala",
            'B' => "Asx",
            'C' => "Cys",
            'D' => "Asp",
            'E' => "Glu",
            'F' => "Phe",
            'G' => "Gly",
            'H' => "His",
            'I' => "Ile",
            'J' => "Xle",
            'K' => "Lys",
            'L' => "Leu",
            'M' => "Met",
            'N' => "Asn",
            'O' => "Pyl",
            'P' => "Pro",
            'Q' => "Gln",
            'R' => "Arg",
            'S' => "Ser",
            'T' => "Thr",
            'U' => "Sec",
            'V' => "Val",
            'W' => "Trp",
            'Y' => "Tyr",
            'Z' => "Glx",
            '*' => "Ter",
            _ => "Xaa",
        })
        .collect()
}

struct MaveDb {
    src: TabixSource<KeyedRec>,
    colnames: Vec<String>,
    cols: Vec<String>,
    base: String,
    transcript_match: bool,
    single_aa: bool,
    json: bool,
}

fn mavedb(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let flag = |k: &str| h.get(k).map(|v| crate::perl::truthy(Some(v))).unwrap_or(true);
    let Some(file) = h.get("file").cloned() else {
        return Err("\n  ERROR: No file specified\nTry using 'file=path/to/file.csv.gz'\n".into());
    };
    let mut src = TabixSource::open(&[file.clone()])?.no_expand();
    src.user_params(&h);
    let last = raw_last_header_line(&src.files[0]);
    let last = regex::Regex::new(r"(^#|\n$)").unwrap().replace_all(&last, "").into_owned();
    let pre = |c: &str| if c.starts_with("MaveDB_") { c.to_string() } else { format!("MaveDB_{c}") };
    let colnames: Vec<String> = perl_split_tab(&last).into_iter().skip(5).map(|c| pre(&c)).collect();
    let spec = h.get("cols").filter(|c| crate::perl::truthy(Some(c))).cloned().unwrap_or_else(|| "urn:score:nt:pro:doi".into());
    let cols: Vec<String> = if spec == "all" {
        colnames.clone()
    } else {
        let mut parts: Vec<&str> = spec.split(':').collect();
        while parts.last().is_some_and(|x| x.is_empty()) {
            parts.pop();
        }
        let cols: Vec<String> = parts.into_iter().map(pre).collect();
        let invalid: Vec<String> = cols
            .iter()
            .filter(|c| {
                let re = regex::Regex::new(&format!("^{c}$")).ok();
                !colnames.iter().any(|n| match &re {
                    Some(r) => r.is_match(n),
                    None => n == *c,
                })
            })
            .cloned()
            .collect();
        if !invalid.is_empty() {
            return Err(format!("\n  ERROR: The following columns were not found in file header: {}\n", invalid.join(", ")));
        }
        cols
    };
    Ok(Box::new(MaveDb {
        src,
        colnames,
        cols,
        base: file.rsplit('/').next().unwrap_or(&file).to_string(),
        transcript_match: flag("transcript_match"),
        single_aa: flag("single_aminoacid_changes"),
        json: cfg.s("output_format") == Some("json") || cfg.on("json") || cfg.on("rest"),
    }))
}

impl MaveDb {
    fn aa_match(&self, p: &Pctx, protein_var: &str) -> bool {
        let re = regex::Regex::new(r"([A-Za-z]+)([0-9]+)([A-Za-z=*]+)").unwrap();
        let Some(m) = re.captures(protein_var) else { return false };
        let (aa_ref, aa_pos) = (m[1].to_string(), m[2].to_string());
        let aa_alt = match &m[3] {
            "=" => aa_ref.clone(),
            "*" => "Ter".to_string(),
            x => x.to_string(),
        };
        let Some(pep) = p.pep_allele_string() else { return false };
        let mut it = pep.split('/');
        let vref = it.next().unwrap_or("").to_string();
        let valt = it.next().map(String::from).unwrap_or_else(|| vref.clone());
        let Some(vpos) = p.a.r.translation_start else { return false };
        vpos.to_string() == aa_pos && (vref == aa_ref || seq3(&vref) == aa_ref) && (valt == aa_alt || seq3(&valt) == aa_alt)
    }
    fn transcripts_match(&self, p: &Pctx, tr: &str) -> bool {
        let Some(t) = p.transcript() else { return false };
        let mut ids = vec![t.id.clone()];
        if let Some(r) = t.cache.as_ref().and_then(|c| c.refseq.clone()).filter(|r| r != "-") {
            ids.extend(r.split(',').map(String::from));
        }
        let re = regex::Regex::new(r"\.[0-9]+").unwrap();
        ids.iter().any(|i| re.replace_all(i, "") == tr)
    }
}

impl Plugin for MaveDb {
    fn name(&self) -> &str {
        "MaveDB"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h: Vec<(String, String)> = Vec::new();
        let set = |h: &mut Vec<(String, String)>, k: &str, v: String| match h.iter_mut().find(|(x, _)| x == k) {
            Some(e) => e.1 = v,
            None => h.push((k.to_string(), v)),
        };
        for k in &self.colnames {
            set(&mut h, k, format!("column from {}", self.base));
        }
        let get = |h: &Vec<(String, String)>, k: &str| h.iter().find(|(x, _)| x == k).map(|(_, v)| v.clone()).unwrap_or_default();
        let urn = get(&h, "MaveDB_urn");
        set(&mut h, "MaveDB_score", format!("MaveDB score - see MaveDB for interpretation of scores; {urn}"));
        set(&mut h, "MaveDB_nt", format!("MaveDB HGVS (nucleotide); {urn}"));
        set(&mut h, "MaveDB_pro", format!("MaveDB HGVS (protein); {urn}"));
        set(&mut h, "MaveDB_urn", format!("MaveDB database identifier; {urn}"));
        let urn = get(&h, "MaveDB_urn");
        set(&mut h, "MaveDB_doi", format!("MaveDB experiment DOI; {urn}"));
        let mut out: Vec<(String, String)> = Vec::new();
        for c in &self.cols {
            set(&mut out, c, get(&h, c));
        }
        out
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let colnames = self.colnames.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            let (mut start, mut r, mut a) = (crate::perl::num(&g(1)) as i64, g(3), g(4));
            if a.len() != r.len() && r.get(..1) == a.get(..1) {
                start += 1;
                r = r.get(1..).unwrap_or("").to_string();
                a = a.get(1..).unwrap_or("").to_string();
                if r.is_empty() {
                    r = "-".into();
                }
                if a.is_empty() {
                    a = "-".into();
                }
            }
            let mut result: Vec<(String, V)> = Vec::new();
            for (i, c) in colnames.iter().enumerate() {
                let val = v.get(i + 5).map(|x| V::S(x.to_string())).unwrap_or(V::Undef);
                match result.iter_mut().find(|(k, _)| k == c) {
                    Some(e) => e.1 = val,
                    None => result.push((c.clone(), val)),
                }
            }
            Some(KeyedRec { start, end: 0, r, alt: a, id: String::new(), result })
        };
        let vf = p.vf;
        let data = match self.src.get_data(&vf.chr, vf.start - 2, vf.end + 1, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let sval = |d: &KeyedRec, k: &str| match d.result.iter().find(|(x, _)| x == k) {
            Some((_, V::S(s))) => Some(s.clone()),
            _ => None,
        };
        let mut lists: Vec<(String, Vec<String>)> = Vec::new();
        let mut json: Vec<V> = Vec::new();
        for d in &data {
            if !p.vf_matches(&d.r, &d.alt, d.start) {
                continue;
            }
            let hgvsp = sval(d, "MaveDB_hgvs");
            let is_p = hgvsp.as_deref().is_some_and(|h| h.contains(":p."));
            let single = hgvsp.as_deref().is_some_and(|h| !h.contains(';'));
            if self.single_aa && is_p && !single {
                continue;
            }
            if is_p && single && self.single_aa && !self.aa_match(p, hgvsp.as_deref().unwrap()) {
                continue;
            }
            if self.transcript_match {
                let t = sval(d, "MaveDB_refseq").unwrap_or_default();
                if !(t.is_empty() || self.transcripts_match(p, &t)) {
                    continue;
                }
            }
            let res: Vec<(String, V)> = self
                .cols
                .iter()
                .map(|c| (c.clone(), d.result.iter().find(|(k, _)| k == c).map(|(_, v)| v.clone()).unwrap_or(V::Undef)))
                .collect();
            if self.json {
                json.push(V::H(res));
            } else {
                for (k, v) in res {
                    let s = match v {
                        V::S(s) if crate::perl::truthy(Some(&s)) => s,
                        _ => "NA".to_string(),
                    };
                    match lists.iter_mut().find(|(x, _)| *x == k) {
                        Some(e) => e.1.push(s),
                        None => lists.push((k, vec![s])),
                    }
                }
            }
        }
        if self.json {
            if json.is_empty() {
                return Out::none();
            }
            return Out::Fields(vec![("MaveDB".into(), V::A(json))]);
        }
        Out::Fields(lists.into_iter().map(|(k, v)| (k, V::L(v))).collect())
    }
}

// ----------------------------------------------------------- SpliceVault

#[derive(Clone, Debug, Default)]
struct SvRec {
    start: i64,
    r: String,
    alt: String,
    feature: String,
    fields: Vec<(String, V)>,
    top_events: Vec<String>,
    /// the JSON output replaced the events list with a hash, in the cache
    converted: Option<V>,
}

impl Rec for SvRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        0
    }
}

struct SpliceVault {
    src: TabixSource<SvRec>,
    json: bool,
}

fn splicevault(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let files: Vec<String> = h.values().cloned().collect();
    if files.is_empty() {
        return Err("ERROR: add Tabix-indexed file, for example:\n  --plugin SpliceVault,file=/path/to/SpliceVault_data_GRCh38.tsv.gz \n".into());
    }
    let mut src = TabixSource::open(&files)?.no_expand();
    src.user_params(&h);
    Ok(Box::new(SpliceVault { src, json: cfg.s("output_format") == Some("json") || cfg.on("json") || cfg.on("rest") }))
}

const SV_HEADER: [(&str, &str); 7] = [
    ("SpliceVault_top_events", "List of SpliceVault top events with the following colon-separated fields per event: rank:type:transcript_impact:percent_of_supporting_samples:frame"),
    ("SpliceVault_site_sample_count", "Number of SpliceVault annotated splicing samples"),
    ("SpliceVault_site_max_depth", "Maximum number of reads seen in any one sample representing annotated splicing in GTEx"),
    ("SpliceVault_out_of_frame_events", "Fraction of SpliceVault top events that cause a frameshift"),
    ("SpliceVault_site_pos", "Genomic position of splice-site predicted to be lost by SpliceAI"),
    ("SpliceVault_site_type", "Type of splice-site predicted to be lost by SpliceAI"),
    ("SpliceVault_SpliceAI_delta", "SpliceVault-provided SpliceAI delta score"),
];

impl Plugin for SpliceVault {
    fn name(&self) -> &str {
        "SpliceVault"
    }
    fn header(&self) -> Vec<(String, String)> {
        SV_HEADER.iter().map(|(k, d)| (k.to_string(), d.to_string())).collect()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let parse = |l: &str, _: &TabixFile| -> Option<SvRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).map(|x| V::S(x.to_string())).unwrap_or(V::Undef);
            let gs = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            let te = gs(9).replace(' ', "_").replace(';', ":");
            let mut events: Vec<String> = te.split('|').map(String::from).collect();
            while events.last().is_some_and(|x| x.is_empty()) {
                events.pop();
            }
            Some(SvRec {
                start: crate::perl::num(&gs(1)) as i64,
                r: gs(2),
                alt: gs(3),
                feature: gs(4),
                fields: vec![
                    ("SpliceVault_site_sample_count".into(), g(10)),
                    ("SpliceVault_site_max_depth".into(), g(11)),
                    ("SpliceVault_SpliceAI_delta".into(), g(7)),
                    ("SpliceVault_out_of_frame_events".into(), g(8)),
                    ("SpliceVault_site_pos".into(), g(6)),
                    ("SpliceVault_site_type".into(), g(5)),
                ],
                top_events: events,
                converted: None,
            })
        };
        let vf = p.vf;
        let (s, e) = (vf.start - 2, vf.end);
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        for (i, d) in data.iter().enumerate() {
            if d.feature != t.id || !p.vf_matches(&d.r, &d.alt, d.start) {
                continue;
            }
            let mut res = d.fields.clone();
            if !self.json {
                res.push(("SpliceVault_top_events".into(), V::L(d.top_events.clone())));
                return Out::Fields(res);
            }
            if d.converted.is_some() {
                return Out::Die("Not an ARRAY reference\n".into());
            }
            let mut ranks: Vec<(String, V)> = Vec::new();
            for ev in &d.top_events {
                let f: Vec<&str> = ev.split(':').collect();
                let g = |i: usize| f.get(i).map(|x| V::S(x.to_string())).unwrap_or(V::Undef);
                let rank = f.first().copied().unwrap_or("").to_string();
                let entry = vec![
                    ("site_type".to_string(), g(1)),
                    ("transcript_impact".to_string(), g(2)),
                    ("percent_of_supporting_samples".to_string(), g(3)),
                    ("frame".to_string(), g(4)),
                ];
                match ranks.iter_mut().find(|(k, _)| *k == rank) {
                    Some(x) => x.1 = V::H(entry),
                    None => ranks.push((rank, V::H(entry))),
                }
            }
            let conv = V::H(ranks);
            self.src.update_cached(&vf.chr, s, e, None, |v| {
                if let Some(x) = v.get_mut(i) {
                    x.converted = Some(conv.clone());
                }
            });
            res.push(("SpliceVault_top_events".into(), conv));
            return Out::Fields(vec![("SpliceVault".into(), V::H(res))]);
        }
        Out::none()
    }
}

// ----------------------------------------------------------- OpenTargets

struct OpenTargets {
    src: TabixSource<KeyedRec>,
    colnames: Vec<String>,
    cols: Vec<String>,
    base: String,
    json: bool,
}

fn opentargets(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file").cloned() else {
        return Err("\n  ERROR: No file specified\nTry using 'file=path/to/data.tsv.bz'\n".into());
    };
    let mut src = TabixSource::open(&[file.clone()])?.no_expand();
    src.user_params(&h);
    // `tabix -H`: the header lines only
    let last = src.files[0].header.last().cloned().unwrap_or_default();
    let last = regex::Regex::new(r"(^#|\n$)").unwrap().replace_all(&last, "").into_owned();
    let colnames: Vec<String> = perl_split_tab(&last).into_iter().skip(4).collect();
    let spec = h.get("cols").filter(|c| crate::perl::truthy(Some(c))).cloned().unwrap_or_else(|| "l2g:geneId".into());
    let cols: Vec<String> = if spec == "all" {
        colnames.clone()
    } else {
        let mut parts: Vec<String> = spec.split(':').map(String::from).collect();
        while parts.last().is_some_and(|x| x.is_empty()) {
            parts.pop();
        }
        let invalid: Vec<String> = parts
            .iter()
            .filter(|c| {
                let re = regex::Regex::new(&format!("^{c}$")).ok();
                !colnames.iter().any(|n| re.as_ref().map(|r| r.is_match(n)).unwrap_or(n == *c))
            })
            .cloned()
            .collect();
        if !invalid.is_empty() {
            return Err(format!("\n  ERROR: The following columns were not found in file header: {}\n", invalid.join(", ")));
        }
        parts
    };
    let pre = |v: Vec<String>| -> Vec<String> {
        let re = regex::Regex::new("^OpenTargets_").unwrap();
        v.into_iter().map(|c| if re.is_match(&c) { c } else { format!("OpenTargets_{c}") }).collect()
    };
    Ok(Box::new(OpenTargets {
        src,
        colnames: pre(colnames),
        cols: pre(cols),
        base: file.rsplit('/').next().unwrap_or(&file).to_string(),
        json: cfg.s("output_format") == Some("json") || cfg.on("json") || cfg.on("rest"),
    }))
}

impl Plugin for OpenTargets {
    fn name(&self) -> &str {
        "OpenTargets"
    }
    fn header(&self) -> Vec<(String, String)> {
        let d = format!("column from {}", self.base);
        let mut out: Vec<(String, String)> = Vec::new();
        for c in &self.cols {
            let v = if c == "OpenTargets_l2g" {
                format!("Locus-to-gene (L2G) scores to predict causal genes at GWAS loci; {d}")
            } else if self.colnames.contains(c) {
                d.clone()
            } else {
                String::new()
            };
            out.retain(|(k, _)| k != c);
            out.push((c.clone(), v));
        }
        out
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let colnames = self.colnames.clone();
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            let (mut start, mut r, mut a) = (crate::perl::num(&g(1)) as i64, g(2), g(3));
            if a.len() != r.len() && r.get(..1) == a.get(..1) {
                start += 1;
                r = r.get(1..).unwrap_or("").to_string();
                a = a.get(1..).unwrap_or("").to_string();
                if r.is_empty() {
                    r = "-".into();
                }
                if a.is_empty() {
                    a = "-".into();
                }
            }
            let mut result: Vec<(String, V)> = Vec::new();
            for (i, c) in colnames.iter().enumerate() {
                let val = v.get(i + 4).map(|x| V::S(x.to_string())).unwrap_or(V::Undef);
                match result.iter_mut().find(|(k, _)| k == c) {
                    Some(e) => e.1 = val,
                    None => result.push((c.clone(), val)),
                }
            }
            Some(KeyedRec { start, end: crate::perl::num(&g(1)) as i64, r, alt: a, id: String::new(), result })
        };
        let vf = p.vf;
        let data = match self.src.get_data(&vf.chr, vf.start - 2, vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let mut lists: Vec<(String, Vec<String>)> = Vec::new();
        let mut json: Vec<V> = Vec::new();
        for d in &data {
            if !p.vf_matches(&d.r, &d.alt, d.start) {
                continue;
            }
            let res: Vec<(String, V)> = self
                .cols
                .iter()
                .map(|c| (c.clone(), d.result.iter().find(|(k, _)| k == c).map(|(_, v)| v.clone()).unwrap_or(V::Undef)))
                .collect();
            if self.json {
                json.push(V::H(res));
                continue;
            }
            for (k, v) in res {
                let s = match v {
                    V::S(s) if crate::perl::truthy(Some(&s)) => s,
                    _ => "NA".to_string(),
                };
                match lists.iter_mut().find(|(x, _)| *x == k) {
                    Some(e) => e.1.push(s),
                    None => lists.push((k, vec![s])),
                }
            }
        }
        if self.json {
            if json.is_empty() {
                return Out::none();
            }
            return Out::Fields(vec![("OpenTargets".into(), V::A(json))]);
        }
        Out::Fields(lists.into_iter().map(|(k, v)| (k, V::L(v))).collect())
    }
}

// ---------------------------------------------------------------- IntAct

const INTACT_FIELDS: [&str; 15] = [
    "feature_ac",
    "feature_short_label",
    "feature_range",
    "original_sequence",
    "resulting_sequence",
    "feature_type",
    "feature_annotation",
    "ap_ac",
    "ap_symbol",
    "ap_full_name",
    "ap_organism",
    "interaction_participants",
    "pmid",
    "figure_legend",
    "interaction_ac",
];

struct IntAct {
    src: TabixSource<KeyedRec>,
    mutation_file: String,
    mutations: std::sync::OnceLock<Result<Vec<String>, String>>,
    selected: Vec<&'static str>,
    tax_id: &'static str,
    vcf: bool,
    json: bool,
}

fn intact(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(mutation_file) = h.get("mutation_file").cloned() else {
        return Err("ERROR: mutation_file is not specified which is a mandatory parameter\n".into());
    };
    let Some(mapping) = h.get("mapping_file").cloned() else {
        return Err("ERROR: mapping_file is not specified which is a mandatory parameter\n".into());
    };
    let mut src = TabixSource::open(&[mapping])?.no_expand();
    src.user_params(&h);
    let t = |k: &str| h.get(k).is_some_and(|v| crate::perl::truthy(Some(v)));
    let all = t("all");
    let mut selected = vec!["interaction_ac"];
    if !h.contains_key("minimal") || all {
        selected.push("feature_type");
    }
    for f in ["feature_ac", "feature_short_label", "feature_annotation", "ap_ac", "interaction_participants", "pmid"] {
        if t(f) || all {
            selected.push(f);
        }
    }
    let tax_id = match cfg.str_or("species", "") {
        "homo_sapiens" => "9606",
        "mus_musculus" => "10090",
        "rattus_norvegicus" => "10116",
        "gallus_gallus_gca000002315v5" => "9031",
        "saccharomyces_cerevisiae" => "559292",
        "arabidopsis_thaliana" => "3702",
        "drosophila_melanogaster" => "7227",
        _ => return Err("ERROR: could not get species taxonomy id\n".into()),
    };
    Ok(Box::new(IntAct {
        src,
        mutation_file,
        mutations: std::sync::OnceLock::new(),
        selected,
        tax_id,
        vcf: cfg.s("output_format") == Some("vcf") || cfg.on("vcf"),
        json: cfg.s("output_format") == Some("json") || cfg.on("json") || cfg.on("rest"),
    }))
}

const INTACT_DESC: [(&str, &str); 8] = [
    ("feature_ac", "Feature AC - Accession number for that particular mutation feature; "),
    ("feature_short_label", "Feature short label - Human-readable short label summarizing the amino acid changes and their positions (HGVS compliant); "),
    ("feature_type", "Feature type - Mutation type following the PSI-MI controlled vocabularies; "),
    ("feature_annotation", "Feature annotation - Specific comments about the feature that can be of interest; "),
    ("ap_ac", "Affected protein AC - Affected protein identifier (preferably UniProtKB accession, if available); "),
    ("interaction_participants", "Interaction participants- Identifiers for all participants in the affected interaction along with their species and molecule type between brackets; "),
    ("pmid", "PubMedID - Reference to the publication where the interaction evidence was reported; "),
    ("interaction_ac", "Interaction AC - Interaction accession within IntAct databases; "),
];

impl IntAct {
    fn sel(&self, f: &str) -> bool {
        self.selected.contains(&f)
    }
    /// The mutation file's lines (VEP rereads it for every lookup).
    fn mutation_lines(&self) -> Result<&Vec<String>, String> {
        self.mutations
            .get_or_init(|| {
                let txt = std::fs::read(&self.mutation_file).map_err(|_| format!("ERROR: couldn't open file {}\n", self.mutation_file))?;
                let txt = String::from_utf8_lossy(&txt).into_owned();
                Ok(txt.split_inclusive('\n').map(String::from).collect())
            })
            .as_ref()
            .map_err(|e| e.clone())
    }
    fn parse(&self, line: &str) -> Vec<(&'static str, Option<String>)> {
        let parts: Vec<&str> = line.split('\t').collect();
        let mut out: Vec<(&'static str, Option<String>)> = INTACT_FIELDS.iter().enumerate().map(|(i, f)| (*f, parts.get(i).map(|x| x.to_string()))).collect();
        for (f, v) in out.iter_mut() {
            let Some(val) = v.as_mut() else { continue };
            if *f == "interaction_participants" && val.contains(['(', ')', '|']) {
                *val = val.split('|').map(|x| x.split('(').next().unwrap_or("").to_string()).collect::<Vec<_>>().join(" and ");
            }
            if *f == "feature_type" && val.contains(['(', ')']) {
                *val = regex::Regex::new(r"\([^)]+\)").unwrap().replace_all(val, "").into_owned();
            }
        }
        out
    }
}

fn chomp(s: &str) -> String {
    s.strip_suffix('\n').unwrap_or(s).to_string()
}

impl Plugin for IntAct {
    fn name(&self) -> &str {
        "IntAct"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut main = "Molecular interaction data from IntAct database. Output may contain multiple interaction data separated by ,. Fields in each interaction data are separated by |. Output field includes: ".to_string();
        let mut out = Vec::new();
        for f in INTACT_FIELDS {
            if !self.sel(f) || f == "ap_organism" {
                continue;
            }
            let d = INTACT_DESC.iter().find(|(k, _)| *k == f).map(|(_, d)| *d).unwrap_or("");
            if self.vcf {
                out.push((format!("IntAct_{f}"), d.to_string()));
            } else {
                main.push_str(d);
            }
        }
        if !self.vcf {
            out.push(("IntAct".into(), main));
        }
        out
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(hgvs) = p.hgvs_protein_call(false).filter(|h| !h.is_empty() && h != "0") else { return Out::none() };
        let vf = p.vf;
        let parse = |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            Some(KeyedRec { start: crate::perl::num(&g(1)) as i64, end: crate::perl::num(&g(2)) as i64, r: g(3), alt: String::new(), id: g(6), result: vec![] })
        };
        let data = match self.src.get_data(&vf.chr, vf.start - 2, vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let hgvs_des = hgvs.split(':').nth(1).unwrap_or("").to_string();
        for d in &data {
            let mut it = d.id.split(':');
            let id_ref = it.next().unwrap_or("").to_string();
            let id_des = it.next().unwrap_or("").to_string();
            if id_des != hgvs_des {
                continue;
            }
            // _match_id
            let id_des = id_des.replacen("p.", "", 1);
            let Ok(re) = regex::Regex::new(&id_des) else { return Out::Die(format!("Invalid regex: {id_des}\n")) };
            let lines = match self.mutation_lines() {
                Ok(l) => l,
                Err(e) => return Out::Die(e),
            };
            let pdot = regex::Regex::new(r"p\.").unwrap();
            let mut matches: Vec<&String> = Vec::new();
            for l in lines {
                let f: Vec<&str> = l.split('\t').collect();
                let r = f.get(8).copied().unwrap_or("");
                let des = f.get(1).and_then(|x| x.split(':').nth(1)).unwrap_or("");
                if r.is_empty() || des.is_empty() || des == "0" {
                    continue;
                }
                let des = pdot.replacen(des, 1, "").into_owned();
                if re.is_match(&des) && r == id_ref {
                    matches.push(l);
                }
            }
            // _remove_duplicates
            let mut taken: HashMap<&str, Vec<String>> = HashMap::new();
            let mut uniq: Vec<Vec<(&'static str, Option<String>)>> = Vec::new();
            for l in matches {
                let pd = self.parse(l);
                let org = pd.iter().find(|(k, _)| *k == "ap_organism").and_then(|(_, v)| v.clone()).unwrap_or_default();
                let tax = org.split('-').next().unwrap_or("").to_string();
                let tax = regex::Regex::new(r"^\s+|\s+$").unwrap().replacen(&tax, 1, "").into_owned();
                if tax != self.tax_id {
                    continue;
                }
                let mut unique = false;
                for (k, v) in &pd {
                    if !self.sel(k) {
                        continue;
                    }
                    let val = chomp(v.as_deref().unwrap_or(""));
                    let t = taken.entry(k).or_default();
                    if !t.iter().any(|x| x.contains(&val)) {
                        t.push(val);
                        unique = true;
                    }
                }
                if unique {
                    uniq.push(pd);
                }
            }
            // _filter_fields
            let mut arr: Vec<V> = Vec::new();
            let mut hash: Vec<(String, V)> = Vec::new();
            let mut text: Option<String> = None;
            for m in &uniq {
                let mut s: Option<String> = None;
                for f in INTACT_FIELDS {
                    if !self.sel(f) {
                        continue;
                    }
                    let val = chomp(m.iter().find(|(k, _)| *k == f).and_then(|(_, v)| v.as_deref()).unwrap_or(""));
                    if self.json {
                        hash.retain(|(k, _)| k != f);
                        hash.push((f.to_string(), V::S(val)));
                    } else if self.vcf {
                        let k = format!("IntAct_{f}");
                        match hash.iter_mut().find(|(x, _)| *x == k) {
                            Some((_, V::S(prev))) if crate::perl::truthy(Some(prev)) => *prev = format!("{prev},{val}"),
                            Some(e) => e.1 = V::S(val),
                            None => hash.push((k, V::S(val))),
                        }
                    } else {
                        s = Some(match s {
                            Some(x) if crate::perl::truthy(Some(&x)) => format!("{x}|{val}"),
                            _ => val,
                        });
                    }
                }
                if self.json {
                    arr.push(V::H(hash.clone()));
                } else if !self.vcf {
                    let s = s.unwrap_or_default();
                    text = Some(match text {
                        Some(x) if crate::perl::truthy(Some(&x)) => format!("{x},{s}"),
                        _ => s,
                    });
                }
            }
            if self.json {
                return Out::Fields(vec![("IntAct".into(), V::A(arr))]);
            }
            if let Some(t) = text {
                hash.push(("IntAct".into(), V::S(t)));
            }
            return Out::Fields(hash);
        }
        Out::none()
    }
}

// ------------------------------------------------------ ReferenceQuality

struct ReferenceQuality {
    src: TabixSource<KeyedRec>,
    nc: NcName,
    joined: bool,
}

fn reference_quality(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params).unwrap_or_default();
    let mut src = TabixSource::open_lazy(&super::scores::files_from_params(&params)).no_expand();
    src.user_params(&h);
    Ok(Box::new(ReferenceQuality { src, nc: NcName::new(cfg), joined: cfg.on("vcf") || cfg.on("tab") }))
}

impl Plugin for ReferenceQuality {
    fn name(&self) -> &str {
        "ReferenceQuality"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("ReferenceQuality".into(), "Indicates quality of reference genome at input position - https://www.ncbi.nlm.nih.gov/grc/human/issues".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let Some(new_chr) = self.nc.get(&vf.chr) else { return Out::none() };
        let (mut s, mut e) = (vf.start, vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let parse = |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            Some(KeyedRec { start: crate::perl::num(&g(3)) as i64, end: crate::perl::num(&g(4)) as i64, r: String::new(), alt: String::new(), id: g(8), result: vec![] })
        };
        let data = match self.src.get_data(&new_chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let mut combined: std::collections::BTreeMap<String, Option<String>> = Default::default();
        let mut counter = 1;
        let re = regex::Regex::new("[;=]").unwrap();
        for d in &data {
            if !crate::perl::truthy(Some(&d.id)) {
                continue;
            }
            let mut parts: Vec<&str> = re.split(&d.id).collect();
            while parts.last().is_some_and(|x| x.is_empty()) {
                parts.pop();
            }
            let mut single: Vec<(String, Option<String>)> = Vec::new();
            for kv in parts.chunks(2) {
                let k = kv[0].to_string();
                let v = kv.get(1).map(|x| x.to_string());
                single.retain(|(x, _)| *x != k);
                single.push((k, v));
            }
            let status = single.iter().find(|(k, _)| k == "status").map(|(_, v)| v.clone());
            if let Some(Some(st)) = &status {
                if st == "Resolved" {
                    continue;
                }
            }
            for (k, v) in single {
                if ["chr", "status", "affectVersion", "fixVersion"].contains(&k.as_str()) {
                    continue;
                }
                combined.insert(format!("ReferenceQuality_Issue{counter}_{k}"), v);
            }
            counter += 1;
        }
        if !self.joined {
            return Out::Fields(combined.into_iter().map(|(k, v)| (k, pv(v.as_deref()))).collect());
        }
        let s: Vec<String> = combined.into_iter().map(|(k, v)| format!("{k}={}", v.unwrap_or_default())).collect();
        Out::one("ReferenceQuality", s.join("~"))
    }
}

// ---------------------------------------------- StructuralVariantOverlap

struct SvOverlap {
    file: TabixFile,
    distance: Option<f64>,
    match_type: Option<String>,
    percent: f64,
    same_type: bool,
    label: String,
    reciprocal: bool,
    cols: Vec<String>,
    desc: HashMap<String, String>,
}

/// One record as the legacy parse_line({format => 'vcf'}) reads it.
pub(super) struct LegacyVf {
    pub start: i64,
    pub end: i64,
    pub name: Option<String>,
    pub class: Option<String>,
    pub line: String,
    /// None for a structural variant
    pub allele_string: Option<String>,
}

/// %Bio::EnsEMBL::Variation::Utils::Config::SO_TERMS
fn legacy_so_term(t: &str) -> Option<&'static str> {
    Some(match t {
        "INS" => "insertion",
        "INS_ME" => "mobile_element_insertion",
        "INS_ALU" => "Alu_insertion",
        "INS_HERV" => "HERV_insertion",
        "INS_LINE1" => "LINE1_insertion",
        "INS_SVA" => "SVA_insertion",
        "DEL" => "deletion",
        "DEL_ME" => "mobile_element_deletion",
        "DEL_ALU" => "Alu_deletion",
        "DEL_HERV" => "HERV_deletion",
        "DEL_LINE1" => "LINE1_deletion",
        "DEL_SVA" => "SVA_deletion",
        "TREP" => "tandem_repeat",
        "TDUP" => "tandem_duplication",
        "DUP" => "duplication",
        "CNV" => "copy_number_variation",
        "INV" => "inversion",
        "BND" => "chromosome_breakpoint",
        _ => return None,
    })
}

pub(super) fn legacy_parse_vcf(line: &str) -> Option<LegacyVf> {
    let d: Vec<&str> = line.split_whitespace().collect();
    let g = |i: usize| d.get(i).copied().unwrap_or("");
    let (r, mut alt) = (g(3).to_string(), g(4).to_string());
    let mut start = crate::perl::num(g(1)) as i64;
    if !crate::perl::truthy(Some(g(0))) || start == 0 || !crate::perl::truthy(Some(&r)) || !crate::perl::truthy(Some(&alt)) {
        return None;
    }
    if alt == "." {
        return None;
    }
    let mut end = start + r.len() as i64 - 1;
    let name = Some(g(2).to_string()).filter(|n| n != ".");
    let acgt = regex::Regex::new(r"^[ACGT,]+$").unwrap();
    if !acgt.is_match(&format!("{r}{alt}")) && g(7).contains("SVTYPE") {
        let mut info: HashMap<&str, Option<&str>> = HashMap::new();
        for bit in g(7).split(';') {
            let mut it = bit.split('=');
            info.insert(it.next().unwrap_or(""), it.next());
        }
        start += 1;
        if let Some(Some(e)) = info.get("END") {
            end = crate::perl::num(e) as i64;
        } else if let Some(Some(l)) = info.get("SVLEN") {
            end = start + (crate::perl::num(l) as i64).abs() - 1;
        }
        let typ: Option<String> = if alt.contains(['<', '[', ']', '>']) {
            let t = alt.replace(['<', '>'], "");
            let t = regex::Regex::new(":.+").unwrap().replace_all(&t, "").into_owned();
            if start >= end && t.to_lowercase().contains("del") {
                return None;
            }
            Some(t)
        } else {
            info.get("SVTYPE").copied().flatten().map(String::from)
        };
        let class = typ.map(|t| legacy_so_term(&t).map(String::from).unwrap_or(t));
        return Some(LegacyVf { start, end, name, class, line: line.to_string(), allele_string: None });
    }
    let alts: Vec<&str> = alt.split(',').collect();
    let is_indel = alts.iter().any(|a| a.starts_with(['D', 'I']) || a.len() != r.len());
    let mut rr = r.clone();
    if alt.contains(',') {
        if is_indel {
            let firsts: std::collections::HashSet<&str> = std::iter::once(r.as_str()).chain(alts.iter().copied()).filter(|x| !x.contains('*')).map(|x| x.get(..1).unwrap_or("")).collect();
            if firsts.len() == 1 {
                rr = r.get(1..).filter(|x| !x.is_empty()).unwrap_or("-").to_string();
                start += 1;
                alt = alts
                    .iter()
                    .map(|a| {
                        let a = if a.contains('*') { a.to_string() } else { a.get(1..).unwrap_or("").to_string() };
                        if a.is_empty() { "-".to_string() } else { a }
                    })
                    .collect::<Vec<_>>()
                    .join("/");
            } else {
                alt = alts.join("/");
            }
        } else {
            alt = alt.replace(',', "/");
        }
    } else if is_indel && r.get(..1) == alt.get(..1) {
        rr = r.get(1..).filter(|x| !x.is_empty()).unwrap_or("-").to_string();
        alt = alt.get(1..).filter(|x| !x.is_empty()).unwrap_or("-").to_string();
        start += 1;
    }
    let class = Some(crate::vcf::so_variation_class(&format!("{rr}/{alt}")).to_string());
    Some(LegacyVf { start, end, name, class, line: line.to_string(), allele_string: Some(format!("{rr}/{alt}")) })
}

fn sv_overlap(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file").filter(|f| crate::perl::truthy(Some(f))).cloned() else {
        return Err("ERROR: file of annotations needed\n".into());
    };
    if !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: file {file} not found\n"));
    }
    if !std::path::Path::new(&format!("{file}.tbi")).exists() {
        return Err(format!("ERROR: Tabix index file {file}.tbi not found\n"));
    }
    if let Some(m) = h.get("match_type") {
        if m != "within" && m != "surrounding" {
            return Err(format!("ERROR: StructuralVariantOverlap match type : {m}not recognised . Select within or surrounding\n"));
        }
    }
    let t = |k: &str| h.get(k).filter(|v| crate::perl::truthy(Some(v))).cloned();
    let f = TabixFile::open(&file)?;
    let mut cols: Vec<String> = Vec::new();
    if let Some(c) = t("cols") {
        for x in c.split(':') {
            if !cols.iter().any(|y| y == x) {
                cols.push(x.to_string());
            }
        }
        while cols.last().is_some_and(|x| x.is_empty()) {
            cols.pop();
        }
    }
    // get_header_desc: INFO lines of `tabix -h FILE 1:1-1`
    let mut desc = HashMap::new();
    if !cols.is_empty() {
        let mut lines = f.header.clone();
        lines.extend(f.query_exact("1", 1, 1));
        let re = regex::Regex::new("[,><]").unwrap();
        for l in lines {
            if !l.contains("INFO") {
                continue;
            }
            let mut key: Option<String> = None;
            for d in re.split(&format!("{l}\n")) {
                if d.contains("ID") {
                    key = d.split('=').nth(1).map(String::from);
                } else if d.contains("Description") {
                    desc.insert(key.clone().unwrap_or_default(), d.replacen("Description=", "", 1));
                }
            }
        }
    }
    let num = |k: &str| t(k).map(|v| crate::perl::num(&v));
    Ok(Box::new(SvOverlap {
        file: f,
        distance: num("distance"),
        match_type: t("match_type"),
        percent: num("percentage").unwrap_or(80.0),
        same_type: num("same_type") == Some(1.0),
        label: t("label").unwrap_or_else(|| "SV_overlap".into()),
        reciprocal: num("reciprocal") == Some(1.0),
        cols,
        desc,
    }))
}

impl Plugin for SvOverlap {
    fn name(&self) -> &str {
        "StructuralVariantOverlap"
    }
    fn header(&self) -> Vec<(String, String)> {
        let l = &self.label;
        let od = if self.reciprocal { "minimum reciprocal overlap as a percent" } else { "percent of input SV covered by reference SV" };
        let mut h = vec![(format!("{l}_name"), "name of overlapping SV".to_string()), (format!("{l}_AF"), "frequency of overlapping SV".to_string()), (format!("{l}_PC"), od.to_string())];
        for c in &self.cols {
            let k = format!("{l}_{c}");
            h.retain(|(x, _)| *x != k);
            h.push((k, self.desc.get(c).cloned().unwrap_or_default()));
        }
        h
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["BaseVariationFeature"]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let class = vf.class_so_term();
        if class == "BND" {
            return Out::none();
        }
        let (start, end) = (vf.start, vf.end);
        let length = end - start + 1;
        if length <= 0 {
            return Out::none();
        }
        let first_chr = self.file.seqnames().first().is_some_and(|n| n.contains("chr"));
        let chr = if first_chr { format!("chr{}", vf.chr) } else { vf.chr.clone() };
        let mut overlaps: Vec<(LegacyVf, f64)> = Vec::new();
        for l in self.file.query_exact(&chr, start - 1, end) {
            let Some(o) = legacy_parse_vcf(&l) else { continue };
            if o.class.as_deref() == Some("BND") {
                continue;
            }
            if self.same_type && o.class.as_deref() != Some(class.as_str()) {
                continue;
            }
            match self.match_type.as_deref() {
                Some("within") if start > o.start || end < o.end => continue,
                Some("surrounding") if start < o.start || end > o.end => continue,
                _ => {}
            }
            let mut found = f64::NAN;
            if self.percent > 0.0 {
                let os = start.max(o.start);
                let oe = end.min(o.end);
                found = 100.0 * (1 + oe - os) as f64 / length as f64;
                if found <= self.percent {
                    continue;
                }
                if self.reciprocal {
                    let rl = o.end - o.start + 1;
                    let rf = 100.0 * (1 + oe - os) as f64 / rl as f64;
                    if rf <= self.percent {
                        continue;
                    }
                    if rf < found {
                        found = rf;
                    }
                }
            }
            if let Some(d) = self.distance {
                if ((start - o.start).abs() as f64) >= d || ((end - o.end).abs() as f64) >= d {
                    continue;
                }
            }
            overlaps.push((o, found));
        }
        if overlaps.is_empty() {
            return Out::none();
        }
        let l = &self.label;
        let mut save: Vec<(String, Vec<String>)> = Vec::new();
        let mut push = |k: String, v: String| match save.iter_mut().find(|(x, _)| *x == k) {
            Some(e) => e.1.push(v),
            None => save.push((k, vec![v])),
        };
        for (o, found) in &overlaps {
            push(format!("{l}_name"), o.name.clone().unwrap_or_default());
            push(format!("{l}_PC"), if found.is_nan() { String::new() } else { crate::perl::fmt_num(*found) });
            let info_col = o.line.split_whitespace().nth(7).unwrap_or("").to_string();
            let mut info: HashMap<String, Option<String>> = HashMap::new();
            for att in info_col.split(';') {
                let mut it = att.split('=');
                info.insert(it.next().unwrap_or("").to_string(), it.next().map(String::from));
            }
            if !self.cols.is_empty() {
                for c in &self.cols {
                    push(format!("{l}_{c}"), info.get(c).cloned().flatten().unwrap_or_default());
                }
            } else {
                push(format!("{l}_AF"), info.get("AF").cloned().flatten().unwrap_or_else(|| "-".into()));
            }
        }
        Out::Fields(save.into_iter().map(|(k, v)| (k, V::S(v.join(",")))).collect())
    }
}
