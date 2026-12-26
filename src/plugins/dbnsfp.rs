//! dbNSFP: per-variant scores from a tabix-indexed dbNSFP file.

use super::tabixdata::{Rec, TabixFile, TabixSource};
use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::HashMap;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("dbNSFP", dbnsfp)]
}

const NON_TRANSCRIPT_SPECIFIC: &[&str] = &[
    "MutationTaster_score",
    "MutationTaster_converted_rankscore",
    "MutationTaster_pred",
    "MutationTaster_model",
    "Interpro_domain",
    "MutPred_Top5features",
    "Transcript_id_VEST3",
    "Transcript_var_VEST3",
    "VEST3_score",
];
const EXAMPLE_REGION: (&str, i64, i64) = ("1", 1008170, 1082927);

#[derive(Clone, Debug)]
struct NsfpRec {
    start: i64,
    vals: Vec<Option<String>>,
}

impl Rec for NsfpRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.start
    }
}

type Replace = Vec<(String, String)>;

struct DbNsfp {
    src: TabixSource<NsfpRec>,
    headers: Vec<String>,
    /// (column, valid), in the order given
    cols: Vec<(String, bool)>,
    version: String,
    include_so: Vec<String>,
    consequence_all: bool,
    pep_match: bool,
    transcript_match: bool,
    tr_specific: Vec<String>,
    replace: HashMap<String, Replace>,
    assembly: Option<String>,
    descs: HashMap<String, String>,
}

fn parse_line(l: &str, n: usize) -> Vec<Option<String>> {
    let l = l.strip_suffix('\r').unwrap_or(l);
    // Perl split drops trailing empty fields
    let mut v: Vec<&str> = l.split('\t').collect();
    while v.last() == Some(&"") {
        v.pop();
    }
    (0..n).map(|i| v.get(i).map(|s| s.to_string())).collect()
}

fn dbnsfp(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut pos: Vec<String> = params.iter().filter(|p| !p.contains('=')).cloned().collect();
    let file = if pos.is_empty() { String::new() } else { pos.remove(0) };
    let basename = {
        let b = file.rsplit('/').next().unwrap_or(&file);
        b.strip_suffix(".gz").unwrap_or(b).to_string()
    };
    let re = |pat: &str| regex::Regex::new(pat).unwrap();
    let version = if file.contains("2.9") {
        "2.9".to_string()
    } else if file.contains("4.0b1") {
        "4.0.1".to_string()
    } else if let Some(m) = re(r"([3-9]\.\d+(?:\.\d+)?[ac])").captures(&file) {
        m[1].to_string()
    } else if let Some(m) = re(r"([3-9]\.\d+(?:\.\d+)?)").captures(&file) {
        eprintln!("WARNING: Specific suffix 'a' or 'c' not found for version {}. Proceeding with general version.", &m[1]);
        m[1].to_string()
    } else {
        return Err(format!("ERROR: Could not retrieve dbNSFP version from filename {file}\n"));
    };
    let src: TabixSource<NsfpRec> = TabixSource::open(&[file.clone()])?.no_expand();
    // get_dbNSFP_file_header: `tabix -fh FILE 1:1008170-1082927`
    let f = &src.files[0];
    let mut headers: Vec<String> = Vec::new();
    for l in &f.header {
        if let Some(h) = l.strip_prefix('#') {
            headers = h.split_whitespace().map(String::from).collect();
        }
    }
    let mut tr_specific: Option<Vec<String>> = None;
    for l in f.query_exact(EXAMPLE_REGION.0, EXAMPLE_REGION.1, EXAMPLE_REGION.2) {
        if !l.contains(';') {
            continue;
        }
        if headers.is_empty() {
            return Err("ERROR: No headers found before data\n".into());
        }
        let row = parse_line(&l, headers.len());
        tr_specific = Some(
            headers
                .iter()
                .zip(row.iter())
                .filter(|(k, v)| v.as_deref().is_some_and(|v| v.contains(';')) && !NON_TRANSCRIPT_SPECIFIC.contains(&k.as_str()))
                .map(|(k, _)| k.clone())
                .collect(),
        );
        break;
    }
    // add_replacement_logic
    let mut replace: HashMap<String, Replace> = HashMap::new();
    let rfile = match pos.first() {
        Some(p) if std::path::Path::new(p).exists() => {
            let p = p.clone();
            pos.remove(0);
            p
        }
        _ => "dbNSFP_replacement_logic".to_string(),
    };
    match std::fs::read_to_string(&rfile) {
        Ok(text) => {
            for l in text.split_inclusive('\n') {
                let l = l.strip_suffix('\n').unwrap_or(l);
                if l.starts_with("colname") {
                    continue;
                }
                let v: Vec<&str> = l.split_whitespace().collect();
                let t = |i: usize| v.get(i).copied().filter(|s| crate::perl::truthy(Some(s)));
                let (Some(c), Some(fr), Some(to)) = (t(0), t(1), t(2)) else {
                    return Err("ERROR: replacement logic file requires 3 values separated by whitespace in this format: colname from to.\n".into());
                };
                replace.entry(c.to_string()).or_default().push((fr.to_string(), to.to_string()));
            }
            if !replace.contains_key("default") {
                return Err("ERROR: No default replacement logic has been specified.\n".into());
            }
        }
        Err(_) => {
            replace.insert("default".into(), vec![(";".into(), ",".into()), ("|".into(), "&".into())]);
        }
    }
    if headers.is_empty() {
        return Err(format!("ERROR: Could not read headers from {rfile}\n"));
    }
    for h in ["alt", "Ensembl_transcriptid"] {
        if !headers.iter().any(|x| x == h) {
            return Err(format!("ERROR: Could not find required column {h} in {rfile}\n"));
        }
    }
    // get_named_params
    let mut include_so: Vec<String> = ["missense_variant", "stop_lost", "stop_gained", "start_lost"].iter().map(|s| s.to_string()).collect();
    let mut consequence_all = false;
    let mut pep_match = "1".to_string();
    let mut transcript_match = "0".to_string();
    for p in params.iter().filter(|p| p.contains('=')) {
        let mut it = p.split('=');
        let name = it.next().unwrap_or("");
        let value = it.next().unwrap_or("").to_string();
        match name {
            "consequence" => {
                if value.to_uppercase() == "ALL" {
                    consequence_all = true;
                } else {
                    include_so = value.split('&').map(String::from).collect();
                }
            }
            "pep_match" => pep_match = value,
            "transcript_match" => transcript_match = value,
            _ => return Err(format!("ERROR: Invalid parameter {name}\n")),
        }
    }
    let pep_match = crate::perl::truthy(Some(&pep_match));
    let transcript_match = crate::perl::truthy(Some(&transcript_match));
    if pep_match {
        for h in ["aaalt", "aaref"] {
            if !headers.iter().any(|x| x == h) {
                return Err(format!("ERROR: Could not find the required column {h} for pep_match option in dbNSFP file\n"));
            }
        }
    }
    if transcript_match && tr_specific.is_none() {
        return Err("ERROR: transcript_match parameter specified but transcript-specific field detection failed\n".into());
    }
    let mut cols: Vec<(String, bool)> = Vec::new();
    let mut invalid = Vec::new();
    for c in &pos {
        if c == "ALL" {
            cols = headers.iter().map(|h| (h.clone(), true)).collect();
            break;
        }
        let valid = headers.contains(c);
        match cols.iter_mut().find(|(n, _)| n == c) {
            Some(e) => e.1 = valid,
            None => cols.push((c.clone(), valid)),
        }
        if !valid {
            invalid.push(c.clone());
        }
    }
    if cols.is_empty() {
        return Err(format!("ERROR: no input columns were found in file header. Available columns are:\n{}\n", headers.join(",")));
    }
    if !invalid.is_empty() {
        eprintln!("WARNING: the following columns were not found in file header: {}", invalid.join(","));
    }
    let descs = readme_descs(&file, &basename);
    Ok(Box::new(DbNsfp {
        src,
        headers,
        cols,
        version,
        include_so,
        consequence_all,
        pep_match,
        transcript_match,
        tr_specific: tr_specific.unwrap_or_default(),
        replace,
        assembly: cfg.s("assembly").map(String::from),
        descs,
    }))
}

/// Column descriptions from a dbNSFP readme next to the data file.
fn readme_descs(file: &str, basename: &str) -> HashMap<String, String> {
    let mut out: HashMap<String, String> = HashMap::new();
    if file.contains("tp://") {
        return out;
    }
    let dir = match file.rfind('/') {
        Some(i) => file[..=i].to_string(),
        None => file.to_string(),
    };
    let Ok(rd) = std::fs::read_dir(&dir) else { return out };
    let re = regex::Regex::new(r"(?i)dbnsfp.*readme\.txt").unwrap();
    let Some(name) = rd.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).find(|n| re.is_match(n)) else {
        return out;
    };
    let Ok(bytes) = std::fs::read(format!("{dir}{name}")) else { return out };
    let text = String::from_utf8_lossy(&bytes);
    let start = regex::Regex::new(r"^\d+\s").unwrap();
    let line_re = regex::Regex::new(r"^\d+\s+(.+?):\s+(.+)").unwrap();
    let mut col: Option<String> = None;
    let mut reading = false;
    for l in text.split_inclusive('\n') {
        let l = l.strip_suffix('\n').unwrap_or(l);
        let l = l.strip_suffix('\r').unwrap_or(l);
        if start.is_match(l) {
            reading = true;
            if let Some(m) = line_re.captures(l) {
                col = Some(m[1].to_string());
                out.insert(m[1].to_string(), format!("(from {basename}) {}", &m[2]));
            }
        } else if reading && l.chars().any(|c| c.is_alphanumeric() || c == '_') {
            let t = l.trim_start();
            out.entry(col.clone().unwrap_or_default()).or_default().push_str(&format!(" {t}"));
        } else {
            reading = false;
        }
    }
    for v in out.values_mut() {
        *v = v.split_whitespace().collect::<Vec<_>>().join(" ");
    }
    out
}

impl Plugin for DbNsfp {
    fn name(&self) -> &str {
        "dbNSFP"
    }
    fn header(&self) -> Vec<(String, String)> {
        self.cols.iter().map(|(c, _)| (c.clone(), self.descs.get(c).cloned().unwrap_or_else(|| format!("{c} from dbNSFP file")))).collect()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !self.consequence_all && !p.terms().any(|t| self.include_so.iter().any(|s| s == t)) {
            return Out::none();
        }
        let (vs, ve) = p.vf_coords();
        if vs != ve {
            return Out::none();
        }
        let mut allele = p.a.allele.clone();
        if p.vf.strand < 0 {
            allele = crate::seq::revcomp(&allele);
        }
        if !(allele.len() == 1 && b"ACGT".contains(&allele.as_bytes()[0])) {
            return Out::none();
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let chr = if p.vf.chr.to_uppercase().contains("MT") { "M".to_string() } else { p.vf.chr.clone() };
        let idx = |k: &str| self.headers.iter().position(|h| h == k);
        let n = self.headers.len();
        let pos_col = idx("pos(1-based)");
        let parse = move |l: &str, _: &TabixFile| {
            let vals = parse_line(l, n);
            let start = pos_col.and_then(|i| vals[i].as_deref()).map(crate::perl::num).unwrap_or(0.0) as i64;
            Some(NsfpRec { start, vals })
        };
        let data = match self.src.get_data(&chr, vs - 1, ve, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let get = |d: &NsfpRec, k: &str| idx(k).and_then(|i| d.vals[i].clone());
        let has = |k: &str| idx(k).is_some();
        let mut found: Option<HashMap<String, Option<String>>> = None;
        for d in &data {
            let pos = if self.assembly.as_deref() == Some("GRCh37") {
                if has("pos(1-coor)") && self.version == "2.9" {
                    get(d, "pos(1-coor)")
                } else if has("hg19_pos(1-based)") {
                    get(d, "hg19_pos(1-based)")
                } else {
                    return Out::Die("dbNSFP file does not contain required columns (pos(1-coor) for version 2.9.1 or hg19_pos(1-based) for the other versions) to use with GRCh37\n".into());
                }
            } else if has("pos(1-based)") {
                get(d, "pos(1-based)")
            } else if has("pos(1-coor)") && self.version == "4.0.1" {
                get(d, "pos(1-coor)")
            } else {
                return Out::Die(format!(
                    "dbNSFP file does not contain required column pos(1-based) to use with GRCh38 or pos(1-coor) for dbNSFP version {}\n",
                    self.version
                ));
            };
            let pos = crate::perl::num(pos.as_deref().unwrap_or("")) as i64;
            if pos != vs || get(d, "alt").as_deref() != Some(allele.as_str()) {
                continue;
            }
            if self.pep_match {
                let s = format!("{}/{}", get(d, "aaref").unwrap_or_default(), get(d, "aaalt").unwrap_or_default()).replace('X', "*");
                match p.pep_allele_string() {
                    Some(pa) if !pa.is_empty() && pa == s => {}
                    _ => continue,
                }
            }
            let mut data: HashMap<String, Option<String>> = self.headers.iter().cloned().zip(d.vals.iter().cloned()).collect();
            if self.transcript_match {
                let ids: Vec<String> =
                    data.get("Ensembl_transcriptid").cloned().flatten().unwrap_or_default().split(';').map(String::from).collect();
                let ti = ids.iter().position(|x| *x == t.id);
                if ti.is_none() {
                    for k in &self.tr_specific {
                        data.remove(k);
                    }
                }
                let refine: Vec<&String> = self
                    .tr_specific
                    .iter()
                    .filter(|k| data.get(*k).is_some_and(|v| v.is_some()) && self.cols.iter().any(|(c, _)| c == *k))
                    .collect();
                for k in refine {
                    let v = data[k].clone().unwrap_or_default();
                    if v == "." {
                        continue;
                    }
                    let split: Vec<&str> = perl_split(&v, ';');
                    let ti = ti.unwrap_or(0);
                    if ti + 1 > split.len() {
                        eprintln!("ERROR: Transcript index out of range for field {k}");
                        continue;
                    }
                    if split.len() != ids.len() {
                        eprintln!("ERROR: Number of transcript IDs does not match number of data entries for field {k}");
                        continue;
                    }
                    data.insert(k.clone(), Some(split[ti].to_string()));
                }
            }
            found = Some(data);
            break;
        }
        let Some(data) = found else { return Out::none() };
        if data.is_empty() {
            return Out::none();
        }
        let mut out = Vec::new();
        for (c, valid) in &self.cols {
            if !valid {
                out.push((c.clone(), V::S("invalid_field".into())));
                continue;
            }
            let Some(Some(v)) = data.get(c) else { continue };
            if v == "." {
                continue;
            }
            let rules = self.replace.get(c).or_else(|| self.replace.get("default")).cloned().unwrap_or_default();
            let mut v = v.clone();
            for (fr, to) in &rules {
                v = v.replace(fr.as_str(), to);
            }
            out.push((c.clone(), V::S(v)));
        }
        Out::Fields(out)
    }
}

/// Perl split on a literal character: trailing empty fields are dropped.
fn perl_split(s: &str, c: char) -> Vec<&str> {
    let mut v: Vec<&str> = s.split(c).collect();
    while v.last() == Some(&"") {
        v.pop();
    }
    v
}
