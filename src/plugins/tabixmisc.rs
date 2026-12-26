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

/// The last line `tabix -h FILE 1:1-1` prints.
pub fn last_header_line(f: &TabixFile) -> String {
    let mut last = f.header.last().cloned().unwrap_or_default();
    if let Some(l) = f.query_exact("1", 1, 1).pop() {
        last = l;
    }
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
