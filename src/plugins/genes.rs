//! Gene and transcript level scores: LOEUF, pLI, LoFtool.

use super::scores::ScoreRec;
use super::tabixdata::{TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::HashMap;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("LOEUF", loeuf), ("pLI", pli), ("LoFtool", loftool)]
}

/// A data file shipped next to the plugin (`$INC{'X.pm'}` dir).
fn plugin_dir_file(cfg: &Config, name: &str) -> String {
    let dir = cfg.s("dir_plugins").map(String::from).unwrap_or_else(|| format!("{}/Plugins", cfg.str_or("dir", ".")));
    format!("{dir}//{name}")
}

// ----------------------------------------------------------------- LOEUF

struct Loeuf {
    src: TabixSource<ScoreRec>,
    idx: [usize; 3],
    match_by: String,
}

fn loeuf(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let Some(file) = h.get("file").filter(|f| std::path::Path::new(f.as_str()).exists()) else {
        return Err("ERROR: LOEUF file not provided or not found!\n".into());
    };
    let src = TabixSource::open(&[file.clone()])?.no_expand();
    let headers: Vec<String> = src.files[0].header.last().map(|l| l.trim_start_matches('#').split_whitespace().map(String::from).collect()).unwrap_or_default();
    if headers.is_empty() {
        return Err(format!("ERROR: Could not read headers from {file}\n"));
    }
    // v2 and v4 layouts (Perl tries them in hash order; one matches at most)
    let versions: [([usize; 3], [&str; 3]); 2] =
        [([1, 30, 64], ["transcript", "oe_lof_upper", "gene_id"]), ([2, 22, 1], ["transcript", "lof.oe_ci.upper", "gene_id"])];
    let mut idx = None;
    let mut missing = Vec::new();
    for (ix, names) in versions.iter() {
        missing = ix.iter().zip(names.iter()).filter(|(i, n)| headers.get(**i).map(|s| s.as_str()).unwrap_or("") != **n).map(|(_, n)| n.to_string()).collect();
        if missing.is_empty() {
            idx = Some(*ix);
            break;
        }
    }
    let Some(idx) = idx else {
        return Err(format!("ERROR: Missing columns: {}\n", missing.join(", ")));
    };
    let Some(match_by) = h.get("match_by").cloned() else {
        return Err("ERROR: Argument 'match_by' is undefined\n".into());
    };
    Ok(Box::new(Loeuf { src, idx, match_by }))
}

impl Plugin for Loeuf {
    fn name(&self) -> &str {
        "LOEUF"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("LOEUF".into(), "Loss-of-function observed/expected upper bound fraction".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if p.has_term("downstream_gene_variant") || p.has_term("upstream_gene_variant") {
            return Out::none();
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let (s, e) = (p.vf.start.min(p.vf.end), p.vf.start.max(p.vf.end));
        let idx = self.idx;
        let parse = move |l: &str, _: &TabixFile| -> Option<ScoreRec> {
            let v: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| v.get(i).copied().unwrap_or("").to_string();
            Some(ScoreRec { extra: vec![g(idx[0]), g(idx[2])], result: vec![("LOEUF".into(), super::scores::pv(v.get(idx[1]).copied()))], ..Default::default() })
        };
        let data = match self.src.get_data(&p.vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        match self.match_by.as_str() {
            "transcript" => match data.into_iter().find(|d| d.extra[0] == t.id) {
                Some(d) => Out::Fields(d.result),
                None => Out::none(),
            },
            "gene" => {
                let gid = t.gene_id.as_deref().unwrap_or("");
                let mut min: Option<(f64, String)> = None;
                for d in data.iter().filter(|d| d.extra[1] == gid) {
                    let V::S(v) = &d.result[0].1 else { continue };
                    if !crate::perl::looks_like_number(v) {
                        continue;
                    }
                    let n = crate::perl::num(v);
                    if min.as_ref().is_none_or(|(m, _)| n < *m) {
                        min = Some((n, v.clone()));
                    }
                }
                match min {
                    Some((_, v)) if crate::perl::truthy(Some(&v)) => Out::one("LOEUF", v),
                    _ => Out::none(),
                }
            }
            _ => Out::none(),
        }
    }
}

// ------------------------------------------------------------------- pLI

struct Pli {
    scores: HashMap<String, String>,
    header: Vec<(String, String)>,
    by_gene: bool,
}

fn read_lines(file: &str) -> Result<Vec<String>, String> {
    let s = std::fs::read(file).map_err(|e| format!("{file}: {e}"))?;
    Ok(String::from_utf8_lossy(&s).lines().map(String::from).collect())
}

fn pli(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().filter(|f| !f.is_empty()).cloned().unwrap_or_else(|| plugin_dir_file(cfg, "pLI_values.txt"));
    if !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: pLI values file {file} not found\n"));
    }
    let lines = read_lines(&file)?;
    let mut headers: Option<Vec<String>> = None;
    for l in &lines {
        if l.contains("gene") || l.contains("transcript") {
            headers = Some(l.split_whitespace().map(String::from).collect());
        }
    }
    let Some(headers) = headers else {
        return Err(format!("ERROR: Could not read headers from {file}\n"));
    };
    let has = |h: &str| headers.iter().any(|x| x == h);
    let mut scores = HashMap::new();
    let mut header = Vec::new();
    let load = |scores: &mut HashMap<String, String>| {
        for l in &lines {
            let mut it = l.split_whitespace();
            let (k, v) = (it.next().unwrap_or(""), it.next());
            if v == Some("pLI") {
                continue;
            }
            scores.insert(k.to_lowercase(), crate::perl::sprintf_f(v.map(crate::perl::num).unwrap_or(0.0), 2));
        }
    };
    if has("gene") {
        header.push(("pLI_gene_value".to_string(), "pLI value by gene".to_string()));
        load(&mut scores);
    }
    if has("transcript") {
        load(&mut scores);
    }
    let opt = params.get(1).cloned();
    if opt.is_none() && !has("gene") {
        return Err("Error: File does not have a gene column\n".into());
    }
    if opt.as_deref() == Some("transcript") {
        if !has("transcript") {
            return Err("Error: Could not find transcript in the headers\n".into());
        }
        header.push(("pLI_transcript_value".to_string(), "pLI value by transcript".to_string()));
    }
    if scores.is_empty() {
        return Err(format!("ERROR: No scores read from {file}\n"));
    }
    Ok(Box::new(Pli { scores, header, by_gene: opt.is_none() }))
}

impl Plugin for Pli {
    fn name(&self) -> &str {
        "pLI"
    }
    fn header(&self) -> Vec<(String, String)> {
        self.header.clone()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        // the second parameter, whatever it says, selects transcripts
        let (key, name) = if self.by_gene {
            let Some(sym) = t.symbol.as_deref().filter(|s| !s.is_empty()) else { return Out::none() };
            (sym.to_lowercase(), "pLI_gene_value")
        } else {
            (t.id.to_lowercase(), "pLI_transcript_value")
        };
        match self.scores.get(&key) {
            Some(v) if crate::perl::truthy(Some(v)) => Out::Fields(vec![(name.into(), V::S(v.clone()))]),
            _ => Out::none(),
        }
    }
}

// --------------------------------------------------------------- LoFtool

struct LoFtool {
    scores: HashMap<String, String>,
}

fn loftool(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().filter(|f| !f.is_empty()).cloned().unwrap_or_else(|| plugin_dir_file(cfg, "LoFtool_scores.txt"));
    if !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: LoFtool scores file {file} not found\n"));
    }
    let mut scores = HashMap::new();
    for l in read_lines(&file)? {
        let mut it = l.split_whitespace();
        let (Some(g), Some(s)) = (it.next(), it.next()) else { continue };
        if s == "LoFtool_percentile" {
            continue;
        }
        scores.insert(g.to_lowercase(), crate::perl::sprintf_g(crate::perl::num(s), 6));
    }
    if scores.is_empty() {
        return Err(format!("ERROR: No scores read from {file}\n"));
    }
    Ok(Box::new(LoFtool { scores }))
}

impl Plugin for LoFtool {
    fn name(&self) -> &str {
        "LoFtool"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("LoFtool".into(), "LoFtool score for gene".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(sym) = p.transcript().and_then(|t| t.symbol.as_deref()).filter(|s| !s.is_empty()) else { return Out::none() };
        match self.scores.get(&sym.to_lowercase()) {
            Some(v) if crate::perl::truthy(Some(v)) => Out::one("LoFtool", v.clone()),
            _ => Out::none(),
        }
    }
}
