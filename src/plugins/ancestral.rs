//! AncestralAllele: the ancestral base(s) from an Ensembl ancestral FASTA.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::Hash;
use std::collections::HashMap;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("AncestralAllele", ancestral_allele)]
}

struct AncestralAllele {
    file: String,
    /// third ':' field of each sequence id -> id
    map: HashMap<String, String>,
    db: Mutex<crate::fasta::Genome>,
    gz: bool,
    /// per variant: the answer is computed once
    seen: Mutex<HashMap<(String, i64, i64, i64), String>>,
}

fn ancestral_allele(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    if file.is_empty() || !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: Ancestral FASTA file {file} not provided or found\n"));
    }
    let mut db = crate::fasta::Genome::open(std::path::Path::new(&file)).map_err(|e| format!("ERROR: Unable to create FASTA DB\n{e}"))?;
    db.keep_case = true;
    // Bio::DB::Fasta skips ids starting "__"; later ids win on collisions
    let gz = file.ends_with(".gz");
    let mut map = HashMap::new();
    for id in db.names() {
        if !gz && id.starts_with("__") {
            continue;
        }
        map.insert(id.split(':').nth(2).unwrap_or("").to_string(), id.clone());
    }
    Ok(Box::new(AncestralAllele { file, map, db: Mutex::new(db), gz, seen: Mutex::new(HashMap::new()) }))
}

impl AncestralAllele {
    fn sr_name(&self, name: &str) -> Option<&String> {
        if let Some(v) = self.map.get(name).filter(|v| !v.is_empty()) {
            return Some(v);
        }
        let alts: Vec<String> = if name.len() >= 3 && name[..3].eq_ignore_ascii_case("chr") {
            vec![name[3..].to_string()]
        } else {
            vec![format!("chr{name}"), format!("CHR{name}")]
        };
        alts.iter().find_map(|a| self.map.get(a).filter(|v| !v.is_empty()))
    }
}

impl Plugin for AncestralAllele {
    fn name(&self) -> &str {
        "AncestralAllele"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("AA".into(), format!("Ancestral allele from {}", self.file))]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let key = (vf.chr.clone(), vf.start, vf.end, vf.strand);
        if let Some(v) = self.seen.lock().unwrap().get(&key) {
            return Out::one("AA", v.clone());
        }
        let v = if vf.start > vf.end {
            "-".to_string()
        } else {
            match self.sr_name(&vf.chr).cloned() {
                None => "?".to_string(),
                Some(id) => {
                    let seq = self
                        .db
                        .lock()
                        .unwrap()
                        .chrom(&id)
                        .map(|c| {
                            if self.gz || c.is_empty() {
                                crate::fasta::subseq(&c, vf.start, vf.end)
                            } else {
                                // Bio::DB::Fasta clamps both ends into the sequence
                                let n = c.len() as i64;
                                crate::fasta::subseq(&c, vf.start.clamp(1, n), vf.end.clamp(1, n))
                            }
                        })
                        .unwrap_or_default();
                    if vf.strand < 0 { crate::seq::revcomp(&seq) } else { seq }
                }
            }
        };
        self.seen.lock().unwrap().insert(key, v.clone());
        Out::one("AA", v)
    }
}
