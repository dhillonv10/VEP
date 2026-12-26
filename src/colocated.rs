//! Known (co-located) variants from the VEP cache: `--check_existing` and
//! the allele frequency options. A port of
//! AnnotationSource::Cache::VariationTabix / BaseCacheVariation,
//! AnnotationType::Variation and the colocated parts of OutputFactory.

use crate::seq::revcomp;
use crate::tabix::Tabix;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Arc;

#[derive(Debug, Clone)]
pub struct Match {
    pub a_allele: String,
    pub a_index: usize,
    pub b_allele: String,
    pub b_index: usize,
}

/// One cached variant (parse_variation), plus the alleles it matched.
#[derive(Debug, Clone)]
pub struct Existing {
    /// column name -> value ('.' read as undef), in cache column order
    pub cols: Vec<(String, Option<String>)>,
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    pub matched: Option<Vec<Match>>,
}

impl Existing {
    pub fn get(&self, k: &str) -> Option<&str> {
        self.cols.iter().find(|(c, _)| c == k).and_then(|(_, v)| v.as_deref())
    }
    pub fn variation_name(&self) -> &str {
        self.get("variation_name").unwrap_or("")
    }
    pub fn allele_string(&self) -> &str {
        self.get("allele_string").unwrap_or("")
    }
    /// Perl numeric value of a flag column (failed, somatic, ...)
    pub fn num(&self, k: &str) -> f64 {
        self.get(k).and_then(crate::config::perl_num).unwrap_or(0.0)
    }
    pub fn truthy(&self, k: &str) -> bool {
        self.get(k).is_some_and(|v| !v.is_empty() && v != "0")
    }
}

pub struct VariationCache {
    dir: PathBuf,
    cols: Vec<String>,
    tabix: Vec<(String, Option<Tabix>)>,
    failed: f64,
    exclude_null_alleles: bool,
    no_check_alleles: bool,
}

impl VariationCache {
    pub fn new(dir: PathBuf, cols: Vec<String>, failed: f64, exclude_null_alleles: bool, no_check_alleles: bool) -> Self {
        VariationCache { dir, cols, tabix: Vec::new(), failed, exclude_null_alleles, no_check_alleles }
    }

    fn tabix(&mut self, chr: &str) -> Option<&mut Tabix> {
        if let Some(i) = self.tabix.iter().position(|(c, _)| c == chr) {
            return self.tabix[i].1.as_mut();
        }
        let f = self.dir.join(chr).join("all_vars.gz");
        let t = if f.exists() { Tabix::open(&f).ok() } else { None };
        self.tabix.push((chr.to_string(), t));
        while self.tabix.len() > 5 {
            self.tabix.remove(0);
        }
        self.tabix.last_mut().and_then(|(_, t)| t.as_mut())
    }

    /// parse_variation
    pub fn parse(&self, line: &str) -> Existing {
        let data: Vec<&str> = line.split('\t').collect();
        let n = data.len().min(self.cols.len());
        let mut cols: Vec<(String, Option<String>)> =
            (0..n).map(|i| (self.cols[i].clone(), if data[i] == "." { None } else { Some(data[i].to_string()) })).collect();
        for k in ["failed", "somatic", "phenotype_or_disease"] {
            match cols.iter_mut().find(|(c, _)| c == k) {
                Some((_, v)) => {
                    if v.as_deref().map(|s| s.is_empty() || s == "0").unwrap_or(true) {
                        *v = Some("0".into());
                    }
                }
                None => cols.push((k.to_string(), Some("0".into()))),
            }
        }
        let num = |k: &str| cols.iter().find(|(c, _)| c == k).and_then(|(_, v)| v.as_deref()).and_then(crate::config::perl_num);
        let start = num("start").unwrap_or(0.0) as i64;
        let end = num("end").filter(|&e| e != 0.0).map(|e| e as i64).unwrap_or(start);
        let strand = num("strand").filter(|&s| s != 0.0).map(|s| s as i64).unwrap_or(1);
        for (k, v) in [("end", end), ("strand", strand)] {
            match cols.iter_mut().find(|(c, _)| c == k) {
                Some((_, x)) => {
                    if x.as_deref().and_then(crate::config::perl_num).unwrap_or(0.0) == 0.0 {
                        *x = Some(v.to_string());
                    }
                }
                None => cols.push((k.to_string(), Some(v.to_string()))),
            }
        }
        Existing { cols, start, end, strand, matched: None }
    }

    /// _annotate_pm for one VF: (start, end, strand, allele_string) of the
    /// input; returns the matched existing variants in file order.
    pub fn lookup(&mut self, chr: &str, start: i64, end: i64, strand: i64, allele_string: &str) -> Vec<Arc<Existing>> {
        let lines = match self.tabix(chr) {
            Some(t) => t.query(chr, start - 1, end + 1).unwrap_or_default(),
            None => return vec![],
        };
        let mut out: Vec<Arc<Existing>> = Vec::new();
        for l in lines {
            let ex = self.parse(&l);
            // filter_variation
            if ex.num("failed") > self.failed {
                continue;
            }
            if out.iter().any(|e| e.variation_name() == ex.variation_name()) {
                continue;
            }
            if let Some(m) = self.compare_existing(start, end, strand, allele_string, ex) {
                out.push(Arc::new(m));
            }
        }
        out
    }

    /// AnnotationType::Variation::compare_existing
    fn compare_existing(&self, start: i64, end: i64, strand: i64, allele_string: &str, mut ex: Existing) -> Option<Existing> {
        if !ex.allele_string().contains('/') {
            if self.exclude_null_alleles {
                return None;
            } else if ex.start == start && ex.end == end {
                return Some(ex);
            }
        } else if self.no_check_alleles {
            return if ex.start == start && ex.end == end { Some(ex) } else { None };
        }
        let m = matched_variant_alleles(allele_string, start, strand, ex.allele_string(), ex.start, ex.strand);
        if m.is_empty() {
            return None;
        }
        ex.matched = Some(m);
        Some(ex)
    }
}

/// Utils::Sequence::trim_sequences(ref, alt, pos, undef, 1, end_first)
fn trim(r: &str, a: &str, mut pos: i64, end_first: bool) -> (String, String, i64) {
    let mut r = r.as_bytes().to_vec();
    let mut a = a.as_bytes().to_vec();
    let truthy = |v: &[u8]| !v.is_empty() && v != b"0";
    let right = |r: &mut Vec<u8>, a: &mut Vec<u8>| {
        while truthy(r) && truthy(a) && r.last() == a.last() {
            r.pop();
            a.pop();
        }
    };
    let left = |r: &mut Vec<u8>, a: &mut Vec<u8>, pos: &mut i64| {
        while truthy(r) && truthy(a) && r.first() == a.first() {
            r.remove(0);
            a.remove(0);
            *pos += 1;
        }
    };
    if end_first {
        right(&mut r, &mut a);
        left(&mut r, &mut a, &mut pos);
    } else {
        left(&mut r, &mut a, &mut pos);
        right(&mut r, &mut a);
    }
    let s = |v: Vec<u8>| if v.is_empty() { "-".to_string() } else { String::from_utf8_lossy(&v).into_owned() };
    (s(r), s(a), pos)
}

fn trim_directions(r: &str, a: &str) -> &'static [bool] {
    if r.len() > 1 || a.len() > 1 {
        &[false, true]
    } else {
        &[false]
    }
}

/// Utils::Sequence::get_matched_variant_alleles
pub fn matched_variant_alleles(a_as: &str, a_pos: i64, a_strand: i64, b_as: &str, b_pos: i64, b_strand: i64) -> Vec<Match> {
    let split = |s: &str| -> Option<(String, Vec<String>)> {
        if s.is_empty() || (s.starts_with('/') && s.len() > 1) {
            return None;
        }
        let mut it = s.split('/').map(|x| x.to_string());
        let r = it.next()?;
        Some((r, it.collect()))
    };
    let (Some((a_ref, a_alts)), Some((b_ref, b_alts))) = (split(a_as), split(b_as)) else { return vec![] };
    if a_pos == 0 || b_pos == 0 {
        return vec![];
    }
    let flip = a_strand != b_strand;
    let a_ref = if flip { revcomp(&a_ref) } else { a_ref };
    let mut minimised: HashMap<String, String> = HashMap::new();
    let mut a_index: HashMap<String, usize> = HashMap::new();
    for (i, alt) in a_alts.iter().enumerate() {
        a_index.insert(alt.clone(), i);
        let rev = if flip { revcomp(alt) } else { alt.clone() };
        for &dir in trim_directions(&a_ref, alt) {
            let (r, a, p) = trim(&a_ref, &rev, a_pos, dir);
            minimised.insert(format!("{r}_{a}_{p}"), alt.clone());
        }
    }
    let mut out = Vec::new();
    for (i, alt) in b_alts.iter().enumerate() {
        for &dir in trim_directions(&b_ref, alt) {
            let (r, a, p) = trim(&b_ref, alt, b_pos, dir);
            if let Some(orig) = minimised.get(&format!("{r}_{a}_{p}")).filter(|s| !s.is_empty() && s.as_str() != "0") {
                out.push(Match { a_allele: orig.clone(), a_index: a_index[orig], b_allele: alt.clone(), b_index: i });
                break;
            }
        }
    }
    out
}

/// OutputFactory %FREQUENCY_KEYS
pub const FREQUENCY_KEYS: &[(&str, &[&str])] = &[
    ("af", &["AF"]),
    ("af_1kg", &["AF", "AFR", "AMR", "ASN", "EAS", "EUR", "SAS"]),
    (
        "af_gnomad",
        &["gnomADe", "gnomADe_AFR", "gnomADe_AMR", "gnomADe_ASJ", "gnomADe_EAS", "gnomADe_FIN", "gnomADe_MID", "gnomADe_NFE", "gnomADe_REMAINING", "gnomADe_SAS"],
    ),
    (
        "af_gnomade",
        &["gnomADe", "gnomADe_AFR", "gnomADe_AMR", "gnomADe_ASJ", "gnomADe_EAS", "gnomADe_FIN", "gnomADe_MID", "gnomADe_NFE", "gnomADe_REMAINING", "gnomADe_SAS"],
    ),
    (
        "af_gnomadg",
        &[
            "gnomADg", "gnomADg_AFR", "gnomADg_AMI", "gnomADg_AMR", "gnomADg_ASJ", "gnomADg_EAS", "gnomADg_FIN", "gnomADg_MID", "gnomADg_NFE",
            "gnomADg_REMAINING", "gnomADg_SAS",
        ],
    ),
];

/// JSON @FREQ_FIELDS
pub const FREQ_FIELDS: &[&str] = &[
    "AF", "AFR", "AMR", "ASN", "EAS", "SAS", "EUR", "AA", "EA", "ExAC", "ExAC_Adj", "ExAC_AFR", "ExAC_AMR", "ExAC_EAS", "ExAC_FIN", "ExAC_NFE",
    "ExAC_OTH", "ExAC_SAS", "gnomADe", "gnomADe_AFR", "gnomADe_AMR", "gnomADe_ASJ", "gnomADe_EAS", "gnomADe_FIN", "gnomADe_MID", "gnomADe_NFE",
    "gnomADe_REMAINING", "gnomADe_SAS", "gnomADg", "gnomADg_AFR", "gnomADg_AMI", "gnomADg_AMR", "gnomADg_ASJ", "gnomADg_EAS", "gnomADg_FIN",
    "gnomADg_MID", "gnomADg_NFE", "gnomADg_REMAINING", "gnomADg_SAS",
];
