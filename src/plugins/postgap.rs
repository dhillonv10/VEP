//! PostGAP (post-GWAS gene prioritisation records from a tabix file) and
//! GXA (which VEP ships disabled).

use super::tabixdata::{Rec, TabixFile, TabixSource};
use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::{HashMap, HashSet};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("PostGAP", postgap), ("GXA", gxa)]
}

fn gxa(_: &Config, _: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Err("ERROR: This plugin is currently non-functional due to changes in the Gene Expression Atlas API".into())
}

/// parse_data: header name => field (undef past the line's end).
#[derive(Clone)]
struct Row(Vec<(String, Option<String>)>);

impl Rec for Row {
    // no data cache (expand 0), so get_start/get_end are never asked
    fn start(&self) -> i64 {
        0
    }
    fn end(&self) -> i64 {
        0
    }
}

struct PostGap {
    src: TabixSource<Row>,
    headers: Vec<String>,
    cols: HashMap<String, i64>,
    order: Vec<String>,
    sep: &'static str,
    json: bool,
}

fn postgap(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    let src = TabixSource::<Row>::open(std::slice::from_ref(&file))?.no_expand();
    let fmt = cfg.s("output_format").unwrap_or("");
    let sep = if fmt == "vcf" { "+" } else { "|" };
    // `tabix -fh FILE 1:1-1`: the last line, split on whitespace
    let tf: &TabixFile = &src.files[0];
    let mut lines = tf.header.clone();
    lines.extend(tf.query_exact("1", 1, 1));
    let headers: Vec<String> = lines.last().map(|l| l.split_whitespace().map(String::from).collect()).unwrap_or_default();
    if headers.is_empty() {
        return Err(format!("ERROR: Could not read headers from {file}\n"));
    }
    let n_default = 4i64;
    let mut cols: HashMap<String, i64> = HashMap::new();
    let mut i = 1i64;
    while let Some(col) = params.get(i as usize) {
        if col == "ALL" {
            // the map replaces the columns chosen so far with every other one
            i = n_default + 1;
            let mut new = HashMap::new();
            for h in headers.iter().filter(|h| !cols.contains_key(*h)) {
                new.insert(h.clone(), i);
                i += 1;
            }
            cols = new;
            break;
        }
        if !headers.iter().any(|h| h == col) {
            return Err(format!("ERROR: Column {col} not found in header for file {file}. Available columns are:\n{}\n", headers.join(",")));
        }
        cols.insert(col.clone(), n_default + i);
        i += 1;
    }
    for (k, v) in [("disease_efo_id", 1), ("disease_name", 2), ("gene_id", 3), ("score", 4)] {
        cols.insert(k.into(), v);
    }
    let mut order: Vec<String> = cols.keys().cloned().collect();
    order.sort_by(|a, b| cols[a].cmp(&cols[b]).then_with(|| a.cmp(b)));
    Ok(Box::new(PostGap { src, headers, cols, order, sep, json: fmt == "json" }))
}

impl Plugin for PostGap {
    fn name(&self) -> &str {
        "PostGAP"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("PostGAP".into(), format!("PostGAP data for variation - phenotype association. Format: {}", self.order.join(self.sep)))]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let (s, e) = (vf.start.min(vf.end), vf.start.max(vf.end));
        let headers = &self.headers;
        let parse = |l: &str, _: &TabixFile| -> Option<Row> {
            let f: Vec<&str> = l.split('\t').collect();
            // trailing empty fields go with split's default limit
            let n = f.iter().rposition(|x| !x.is_empty()).map(|k| k + 1).unwrap_or(0);
            Some(Row(headers.iter().enumerate().map(|(k, h)| (h.clone(), if k < n { Some(f[k].to_string()) } else { None })).collect()))
        };
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(m) => return Out::Die(m),
        };
        if data.is_empty() {
            return Out::none();
        }
        let mut seen = HashSet::new();
        let (mut res, mut res_str) = (Vec::new(), Vec::new());
        for row in &data {
            // a hash: a repeated header name keeps its last field
            let mut h: Vec<(String, Option<String>)> = Vec::new();
            for (k, v) in &row.0 {
                if !self.cols.contains_key(k) {
                    continue;
                }
                match h.iter_mut().find(|x| &x.0 == k) {
                    Some(x) => x.1 = v.clone(),
                    None => h.push((k.clone(), v.clone())),
                }
            }
            for x in h.iter_mut() {
                if x.0 == "score" {
                    if let Some(v) = &x.1 {
                        x.1 = Some(crate::perl::sprintf_f(crate::perl::num(v), 3));
                    }
                }
            }
            h.sort_by(|a, b| a.0.cmp(&b.0));
            let line = h.iter().map(|x| x.1.clone().unwrap_or_default()).collect::<Vec<_>>().join(",");
            if !seen.insert(line) {
                continue;
            }
            let get = |k: &str| h.iter().find(|x| x.0 == k).and_then(|x| x.1.clone()).unwrap_or_default();
            res_str.push(self.order.iter().map(|k| get(k)).collect::<Vec<_>>().join(self.sep));
            res.push(V::H(h.into_iter().map(|(k, v)| (k, v.map(V::S).unwrap_or(V::Undef))).collect()));
        }
        if self.json {
            Out::Fields(vec![("PostGAP".into(), V::A(res))])
        } else {
            Out::Fields(vec![("PostGAP".into(), V::L(res_str))])
        }
    }
}
