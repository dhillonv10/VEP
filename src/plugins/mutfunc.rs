//! mutfunc: motif, interface and structure stability predictions from the
//! mutfunc SQLite file, keyed by the md5 of the translation.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use md5::Digest;
use std::io::Read;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("mutfunc", mutfunc)]
}

const ALL_AAS: &str = "ACDEFGHIKLMNPQRSTVWY";

fn field_order(item: &str) -> &'static [&'static str] {
    match item {
        "motif" => &["elm", "lost"],
        "int" => &["evidence", "dG_wt", "dG_mt", "ddG", "dG_wt_sd", "dG_mt_sd", "ddG_sd"],
        _ => &["dG_wt", "dG_mt", "ddG", "dG_wt_sd", "dG_mt_sd", "ddG_sd"],
    }
}

/// The rows for one translation, matrices expanded (None: memGunzip failed).
type Rows = std::sync::Arc<Vec<(Option<String>, Option<String>, Option<Vec<u8>>)>>;

struct Mutfunc {
    db: Mutex<rusqlite::Connection>,
    /// the last translations looked up (VEP reads and expands them for
    /// every allele; the answer is the same)
    recent: Mutex<std::collections::VecDeque<(String, Rows)>>,
    prepared: bool,
    motif: bool,
    int: bool,
    md: bool,
    exp: bool,
    extended: bool,
    json: bool,
    vcf: bool,
    species: String,
}

fn mutfunc(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = super::params_to_hash(&params).unwrap_or_default();
    if cfg.on("offline") && cfg.s("fasta").is_none() {
        return Err("The mutfunc plugin cannot annotate without translation sequence, please provide a FASTA if --offline is used\n".into());
    }
    let t = |k: &str| h.get(k).is_some_and(|v| crate::perl::truthy(Some(v)));
    let all = !["motif", "int", "mod", "exp"].iter().any(|k| h.contains_key(*k));
    let Some(db) = h.get("db") else {
        return Err("ERROR: please provide the SQLite database using 'db' parameter\n".into());
    };
    // DBI connect creates a missing file; the statement then fails to
    // prepare and every run dies calling it
    let conn = rusqlite::Connection::open(db).map_err(|e| super::sqlplug::sqlite_msg(&e))?;
    let prepared = match conn.prepare("SELECT species, md5, item, matrix FROM consequences WHERE md5 = ?") {
        Ok(_) => true,
        Err(e) => {
            eprintln!("DBD::SQLite::db prepare failed: {}", super::sqlplug::sqlite_msg(&e));
            false
        }
    };
    let fmt = cfg.s("output_format").unwrap_or("");
    Ok(Box::new(Mutfunc {
        db: Mutex::new(conn),
        recent: Mutex::new(std::collections::VecDeque::new()),
        prepared,
        motif: t("motif") || all,
        int: t("int") || all,
        md: t("mod") || all,
        exp: t("exp") || all,
        extended: t("extended"),
        json: fmt == "json" || cfg.on("rest"),
        vcf: fmt == "vcf",
        species: cfg.s("species").unwrap_or("").to_string(),
    }))
}

/// Perl substr on bytes: None where Perl gives undef.
fn substr(m: &[u8], off: i64, len: i64) -> Option<&[u8]> {
    let n = m.len() as i64;
    let start = if off < 0 { n + off } else { off };
    if start > n || start + len < 0 {
        return None;
    }
    let s = start.max(0);
    let e = (start + len).min(n).max(s);
    Some(&m[s as usize..e as usize])
}

/// unpack "A<n>": the bytes with trailing whitespace and NULs removed.
fn unpack_a(b: &[u8]) -> String {
    let mut e = b.len();
    while e > 0 && (b[e - 1] == 0 || b[e - 1].is_ascii_whitespace()) {
        e -= 1;
    }
    String::from_utf8_lossy(&b[..e]).into_owned()
}

/// unpack "v": a little-endian u16, if two bytes are there.
fn unpack_v(b: &[u8]) -> Option<u16> {
    (b.len() >= 2).then(|| u16::from_le_bytes([b[0], b[1]]))
}

/// unpack "A8A8A8A8A8": past the data's end each field is empty.
fn a8s(b: &[u8]) -> Vec<Option<String>> {
    (0..5)
        .map(|k| {
            let s = (k * 8).min(b.len());
            let e = (s + 8).min(b.len());
            let v = unpack_a(&b[s..e]);
            (v != "10000000").then_some(v)
        })
        .collect()
}

impl Mutfunc {
    fn rows(&self, md5: &str) -> Rows {
        if let Some((_, r)) = self.recent.lock().unwrap().iter().find(|(k, _)| k == md5) {
            return r.clone();
        }
        let db = self.db.lock().unwrap();
        let mut out = Vec::new();
        if let Ok(mut st) = db.prepare_cached("SELECT species, md5, item, matrix FROM consequences WHERE md5 = ?") {
            if let Ok(mut q) = st.query([md5]) {
                while let Ok(Some(r)) = q.next() {
                    let text = |i: usize| r.get::<_, rusqlite::types::Value>(i).ok().and_then(|v| super::sqlite_text(&v));
                    let blob = match r.get_ref(3) {
                        Ok(rusqlite::types::ValueRef::Blob(b)) | Ok(rusqlite::types::ValueRef::Text(b)) => b.to_vec(),
                        _ => vec![],
                    };
                    // Compress::Zlib::memGunzip
                    let mut m = Vec::new();
                    let m = flate2::read::GzDecoder::new(&blob[..]).read_to_end(&mut m).ok().map(|_| m);
                    out.push((text(0), text(2), m));
                }
            }
        }
        let r = std::sync::Arc::new(out);
        let mut recent = self.recent.lock().unwrap();
        recent.push_front((md5.to_string(), r.clone()));
        recent.truncate(32);
        r
    }

    fn format(&self, out: &mut Vec<(String, V)>, data: Vec<(&str, Option<String>)>, item: &str) {
        let val = |k: &str| data.iter().find(|d| d.0 == k).and_then(|d| d.1.clone());
        let keys: Vec<&str> = if self.extended { field_order(item).to_vec() } else { data.iter().map(|d| d.0).collect() };
        let (key, v) = if self.json {
            let h: Vec<(String, V)> = keys.iter().map(|k| (k.to_string(), val(k).map(V::S).unwrap_or(V::Undef))).collect();
            (item.to_string(), V::H(h))
        } else {
            let s = keys.iter().map(|k| val(k).unwrap_or_default()).collect::<Vec<_>>().join(",");
            (format!("mutfunc_{item}"), V::S(s))
        };
        match out.iter_mut().find(|x| x.0 == key) {
            Some(x) => x.1 = v,
            None => out.push((key, v)),
        }
    }
}

impl Plugin for Mutfunc {
    fn name(&self) -> &str {
        "mutfunc"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h = Vec::new();
        let sep = if self.vcf { "(fields are separated by '&') " } else { "(fields are separated by ',') " };
        if self.motif {
            let mut s = "Impact on linear motif. ".to_string();
            if self.extended {
                s += "Output field(s) include: ";
                s += sep;
                s += "elm - ELM accession of the linear motif, lost - '1' if the mutation causes the motif to be lost and '0' otherwise";
            } else {
                s += "(1 = lost)";
            }
            h.push(("mutfunc_motif".to_string(), s));
        }
        for (item, on) in [("int", self.int), ("mod", self.md), ("exp", self.exp)] {
            if !on {
                continue;
            }
            let mut s = match item {
                "int" => "Impact on protein interaction interface. ",
                "mod" => "Impact on protein structure. ",
                _ => "Impact on protein structure (experimental). ",
            }
            .to_string();
            if self.extended {
                s += "Output field(s) include: ";
                s += sep;
                if item == "int" {
                    s += "evidence - 'EXP' for experimental model and 'MDL' for homology models and 'MDD' for domain-domain homology models, ";
                }
                s += "dG_wt - reference interface energy (kcal/mol), ";
                s += "dG_mt - mutated interface energy (kcal/mol), ";
                s += "ddG - change in interface stability between mutated and reference structure (kcal/mol) mutations where ddG >= 2 kcal/mol can be considered deleterious, ";
                s += "dG_wt_sd - dG_wt standard deviation (kcal/mol), ";
                s += "dG_mt_sd - dG_mt standard deviation (kcal/mol), ";
                s += "ddG_sd - ddG standard deviation (kcal/mol), ";
            } else {
                s += "(ddG >= 2 deleterious)";
            }
            h.push((format!("mutfunc_{item}"), s));
        }
        h
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Transcript"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let (Some(_tr), Some((c, ti))) = (p.transcript(), p.tr) else { return Out::none() };
        let Some(pep) = c.tr_seqs(ti).peptide.clone().filter(|s| !s.is_empty()) else { return Out::none() };
        if !self.prepared {
            return Out::Die("Can't call method \"execute\" on an undefined value\n".into());
        }
        let md5 = format!("{:x}", md5::Md5::digest(pep.as_bytes()));
        let rows = self.rows(&md5);
        let mut res: Vec<(String, V)> = Vec::new();
        for (species, item, matrix) in rows.iter() {
            if species.as_deref().unwrap_or("") != self.species {
                continue;
            }
            let item = item.clone().unwrap_or_default();
            let Some(m) = matrix else { return Out::Error("Failed to gunzip: ".into()) };
            let pos = p.a.r.translation_start.unwrap_or(0) - 1;
            let Some(peptide) = p.peptides().1.filter(|s| crate::perl::truthy(Some(s))) else { continue };
            let aa = ALL_AAS.find(peptide.as_str()).filter(|_| peptide.len() == 1).map(|i| i as i64).unwrap_or(-1);
            let get = |len: i64| substr(&m, pos * len * 20 + aa * len, len).filter(|v| !v.is_empty() && *v != b"0");
            if item == "motif" && self.motif {
                let Some(v) = get(26) else { continue };
                let mut elm = Some(unpack_a(&v[..v.len().min(24)]));
                if elm.as_deref() == Some("undefined") {
                    elm = None;
                }
                let lost = if v.len() > 24 { unpack_v(&v[24..]) } else { None }.filter(|x| *x != 0xFFFF);
                if elm.is_some() || lost.is_some() {
                    let lost = lost.map(|x| x.to_string());
                    let data = if self.extended { vec![("elm", elm), ("lost", lost)] } else { vec![("lost", lost)] };
                    self.format(&mut res, data, "motif");
                }
            } else if (item == "int" && self.int) || (item == "mod" && self.md) || (item == "exp" && self.exp) {
                let len = if item == "int" { 42 } else { 40 };
                let Some(mut v) = get(len) else { continue };
                let mut evidence = None;
                if item == "int" {
                    evidence = unpack_v(v).filter(|x| *x != 0xFFFF).and_then(|x| ["EXP", "MDD", "MDL"].get(x as usize).map(|s| s.to_string()));
                    v = substr(v, 2, i64::MAX / 4).unwrap_or(&[]);
                }
                let f = a8s(v);
                let (dg_wt, ddg, dg_wt_sd, dg_mt_sd, ddg_sd) = (f[0].clone(), f[1].clone(), f[2].clone(), f[3].clone(), f[4].clone());
                let dg_mt = match (&dg_wt, &ddg) {
                    (Some(a), Some(b)) => Some(crate::perl::fmt_num(crate::perl::num(a) + crate::perl::num(b))),
                    _ => None,
                };
                if evidence.is_some() || dg_wt.is_some() || ddg.is_some() || dg_wt_sd.is_some() || dg_mt_sd.is_some() || ddg_sd.is_some() {
                    let mut data = if self.extended {
                        vec![("dG_wt", dg_wt), ("dG_mt", dg_mt), ("ddG", ddg), ("dG_wt_sd", dg_wt_sd), ("dG_mt_sd", dg_mt_sd), ("ddG_sd", ddg_sd)]
                    } else {
                        vec![("ddG", ddg)]
                    };
                    if evidence.is_some() && item == "int" && self.extended {
                        data.push(("evidence", evidence));
                    }
                    self.format(&mut res, data, &item);
                }
            }
        }
        if res.is_empty() {
            return Out::none();
        }
        if self.json {
            Out::Fields(vec![("mutfunc".into(), V::H(res))])
        } else {
            Out::Fields(res)
        }
    }
}
