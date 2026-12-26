//! FlagLRG, and plugins that query the Ensembl databases at run time
//! (NearestGene, SameCodon): offline they fail as VEP's do.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::HashMap;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("FlagLRG", flag_lrg), ("NearestGene", nearest_gene), ("SameCodon", same_codon)]
}

// --------------------------------------------------------------- FlagLRG

struct FlagLrg {
    header: String,
    map: HashMap<String, String>,
}

/// One Text::CSV (sep_char tab) record: None on a parse error.
fn csv_fields(line: &str) -> Option<Vec<String>> {
    let mut out = Vec::new();
    let b: Vec<char> = line.chars().collect();
    let mut i = 0;
    loop {
        let mut f = String::new();
        if i < b.len() && b[i] == '"' {
            i += 1;
            loop {
                if i >= b.len() {
                    return None;
                }
                if b[i] == '"' {
                    if i + 1 < b.len() && b[i + 1] == '"' {
                        f.push('"');
                        i += 2;
                        continue;
                    }
                    i += 1;
                    break;
                }
                f.push(b[i]);
                i += 1;
            }
            if i < b.len() && b[i] != '\t' {
                return None;
            }
        } else {
            while i < b.len() && b[i] != '\t' {
                if b[i] == '"' {
                    return None;
                }
                f.push(b[i]);
                i += 1;
            }
        }
        out.push(f);
        if i >= b.len() {
            break;
        }
        i += 1;
    }
    Some(out)
}

fn flag_lrg(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    if file.is_empty() || !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: FlagLRG {file} not found\n"));
    }
    let text = std::fs::read(&file).map_err(|e| crate::perl::errno_text(&e))?;
    let text = String::from_utf8_lossy(&text);
    let mut lines = text.split_inclusive('\n').map(|l| l.strip_suffix('\n').unwrap_or(l));
    let strip = |l: &str| {
        let l = l.strip_prefix('#').map(|x| x.trim_start_matches([' ', '\t', '\r', '\x0B', '\x0C', '\n'])).unwrap_or(l);
        l.to_string()
    };
    let header = strip(lines.next().unwrap_or(""));
    let cols = csv_fields(&strip(lines.next().unwrap_or(""))).unwrap_or_default();
    let mut map = HashMap::new();
    for l in lines {
        let l = l.strip_suffix('\r').unwrap_or(l);
        let Some(f) = csv_fields(l) else {
            eprintln!("# CSV_XS ERROR: 2034 - EIF - Loose unescaped quote");
            break;
        };
        let get = |k: &str| cols.iter().rposition(|c| c == k).and_then(|i| f.get(i)).cloned().unwrap_or_default();
        let lrg = format!("{}{}", get("LRG"), get("LRG_TRANSCRIPT"));
        for k in ["REFSEQ_TRANSCRIPT", "ENSEMBL_TRANSCRIPT"] {
            let t = get(k);
            if t != "-" {
                map.insert(t, lrg.clone());
            }
        }
    }
    Ok(Box::new(FlagLrg { header, map }))
}

impl Plugin for FlagLrg {
    fn name(&self) -> &str {
        "FlagLRG"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("FlagLRG".into(), self.header.clone())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        let mut id = tr.id.clone();
        let versioned = id.rsplit_once('.').is_some_and(|(_, v)| !v.is_empty() && v.bytes().all(|c| c.is_ascii_digit()));
        if !versioned {
            id = format!("{id}.{}", tr.version.clone().unwrap_or_default());
        }
        match self.map.get(&id) {
            Some(l) => Out::Fields(vec![("FlagLRG".into(), V::S(l.clone()))]),
            None => Out::none(),
        }
    }
}

// ----------------------------------------------------------- NearestGene

struct NearestGene {
    offline: bool,
}

fn nearest_gene(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    for p in &params {
        let mut it = p.split('=');
        let (k, v) = (it.next(), it.next());
        if k.is_none() || v.is_none() {
            return Err(format!("ERROR: Failed to parse parameter {p}\n"));
        }
    }
    Ok(Box::new(NearestGene { offline: cfg.on("offline") }))
}

impl Plugin for NearestGene {
    fn name(&self) -> &str {
        "NearestGene"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("NearestGene".into(), "Ensembl identifier of nearest gene".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Intergenic", "MotifFeature", "RegulatoryFeature"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["BaseVariationFeature"]
    }
    fn run(&self, _: &Pctx, _: &Hash) -> Out {
        if self.offline {
            return Out::Die("ERROR: the plugin NearestGene does not work in --offline mode\n".into());
        }
        Out::Die("ERROR: Could not get gene adaptor\n".into())
    }
}

// ------------------------------------------------------------- SameCodon

struct SameCodon {
    offline: bool,
}

fn same_codon(cfg: &Config, _: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Ok(Box::new(SameCodon { offline: cfg.on("offline") }))
}

impl Plugin for SameCodon {
    fn name(&self) -> &str {
        "SameCodon"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("SameCodon".into(), "Existing variant IDs that fall in the same codon".into())]
    }
    fn run(&self, _: &Pctx, _: &Hash) -> Out {
        if self.offline {
            return Out::Die("A connection to the database is required to use the plugin SameCodon\n".into());
        }
        Out::Die("A connection to the database is required to use the plugin SameCodon\n".into())
    }
}
