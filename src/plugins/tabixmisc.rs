//! Tabix-file lookups keyed on variant and feature: TranscriptAnnotator.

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
