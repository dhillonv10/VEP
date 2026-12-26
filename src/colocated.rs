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
    /// --database: variants from the variation database
    db: Option<Arc<crate::dbmode::DbMode>>,
}

impl VariationCache {
    pub fn new(dir: PathBuf, cols: Vec<String>, failed: f64, exclude_null_alleles: bool, no_check_alleles: bool) -> Self {
        VariationCache { dir, cols, tabix: Vec::new(), failed, exclude_null_alleles, no_check_alleles, db: None }
    }

    pub fn from_db(db: Arc<crate::dbmode::DbMode>, failed: f64, exclude_null_alleles: bool, no_check_alleles: bool) -> Self {
        VariationCache { dir: PathBuf::new(), cols: crate::dbmode::var_cols(), tabix: Vec::new(), failed, exclude_null_alleles, no_check_alleles, db: Some(db) }
    }

    /// AnnotationType::Variation::annotate_InputBuffer with the database
    /// source: the variants of the regions around the input that overlap
    /// it, in region and row order.
    fn lookup_db(&self, db: &crate::dbmode::DbMode, chr: &str, start: i64, end: i64, strand: i64, allele_string: &str) -> Vec<Arc<Existing>> {
        let mut out: Vec<Arc<Existing>> = Vec::new();
        let (vs, ve) = (start, end);
        let (lo, hi) = if start > end { (end, start) } else { (start, end) };
        let t = |x: i64| ((x - 1) as f64 / crate::dbmode::REGION_SIZE as f64).trunc() as i64;
        for r in t(lo - 1)..=t(hi + 1) {
            let Ok(vars) = db.region_variants(chr, r, self.failed) else { continue };
            for ex in vars.iter() {
                let (es, ee) = if ex.start > ex.end { (ex.end, ex.start) } else { (ex.start, ex.end) };
                // get_overlapping_vfs
                if !(ve >= es && vs <= ee) {
                    continue;
                }
                if let Some(m) = self.compare_existing(start, end, strand, allele_string, ex.clone()) {
                    if !out.iter().any(|e| e.variation_name() == m.variation_name()) {
                        out.push(Arc::new(m));
                    }
                }
            }
        }
        out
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
        if let Some(db) = self.db.clone() {
            return self.lookup_db(&db, chr, start, end, strand, allele_string);
        }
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

// ------------------------------------------------------- --check_frequency

/// BaseCacheVariation::check_frequency_filter / get_frequency_data /
/// _add_check_freq_data_to_vf / frequency_check_buffer.
pub struct FreqFilter {
    /// population as looked up (get_frequency_data's freq_pop_full)
    full: String,
    /// its second part (the population of a group), tried next
    short: Option<String>,
    /// uc(freq_pop): the label in FREQS
    label: String,
    freq: f64,
    gt: bool,
    lt: bool,
    include: bool,
}

impl FreqFilter {
    pub fn new(cfg: &crate::config::Config, valid: &[String]) -> Result<FreqFilter, String> {
        let pop = cfg.s("freq_pop").unwrap_or("").to_string();
        if pop.is_empty() {
            return Err("ERROR: No population specified".into());
        }
        // check_frequency_filter (its substitutions are case sensitive)
        let mut chk = pop.to_uppercase();
        for (a, b) in [("EXAC", "ExAC"), ("ADJ", "Adj"), ("GNOMADE", "gnomADe"), ("GNOMADg", "gnomADg")] {
            chk = chk.replacen(a, b, 1);
        }
        let mut parts = chk.split('_');
        let (group, p) = (parts.next().unwrap_or(""), parts.next());
        let ok = chk == "1KG_ALL" || valid.iter().any(|v| *v == chk) || (group == "1KG" && valid.iter().any(|v| Some(v.as_str()) == p));
        if !ok {
            return Err(format!("ERROR: Invalid population {pop} specified"));
        }
        // get_frequency_data (case insensitive substitutions)
        let mut full = pop.to_uppercase();
        for (a, b) in [("EXAC", "ExAC"), ("GNOMADG", "gnomADg"), ("GNOMADE", "gnomADe")] {
            if let Some(i) = full.to_uppercase().find(a) {
                full.replace_range(i..i + a.len(), b);
            }
        }
        let short = full.split('_').nth(1).map(String::from);
        let gl = cfg.s("freq_gt_lt").unwrap_or("").to_string();
        Ok(FreqFilter {
            full,
            short,
            label: pop.to_uppercase(),
            freq: cfg.s("freq_freq").and_then(crate::config::perl_num).unwrap_or(0.0),
            gt: gl == "gt",
            lt: gl == "lt",
            include: cfg.s("freq_filter").unwrap_or("") == "include",
        })
    }

    fn pass(&self, f: &str) -> bool {
        let f = crate::config::perl_num(f).unwrap_or(0.0);
        (f >= self.freq && self.gt) || (f <= self.freq && self.lt)
    }

    /// The frequencies used for each alt allele and whether each passed
    /// (None: no frequency data).
    fn check(&self, vf: &crate::variant::Vf) -> Option<Vec<(String, String, bool)>> {
        let existing = vf.existing.as_ref()?;
        let vf_strand = if vf.strand == 0 { 1 } else { vf.strand };
        let mut freq: Vec<(String, String)> = Vec::new();
        let set = |freq: &mut Vec<(String, String)>, a: String, f: String| match freq.iter_mut().find(|(x, _)| *x == a) {
            Some(e) => e.1 = f,
            None => freq.push((a, f)),
        };
        let mut matched: std::collections::HashMap<String, String> = std::collections::HashMap::new();
        for ex in existing {
            let ex_strand = if ex.strand == 0 { 1 } else { ex.strand };
            let flip = |a: &str| if vf_strand != ex_strand { crate::seq::revcomp(a) } else { a.to_string() };
            let mut ex_alleles: Vec<String> = Vec::new();
            for a in ex.allele_string().split('/') {
                let a = flip(a);
                if !ex_alleles.contains(&a) {
                    ex_alleles.push(a);
                }
            }
            if let Some(m) = &ex.matched {
                for x in m {
                    matched.insert(x.a_allele.clone(), x.b_allele.clone());
                }
            }
            let mut total = 0.0;
            let tmp = ex.get(&self.full).filter(|v| crate::perl::truthy(Some(v))).or_else(|| {
                self.short.as_deref().and_then(|s| ex.get(s)).filter(|v| crate::perl::truthy(Some(v)))
            });
            // (the 1KG_ALL minor allele columns are not in current caches)
            if let Some(tmp) = tmp {
                for af in tmp.split(',') {
                    let mut it = af.splitn(2, ':');
                    let a = flip(it.next().unwrap_or(""));
                    let f = it.next().unwrap_or("").to_string();
                    total += crate::config::perl_num(&f).unwrap_or(0.0);
                    ex_alleles.retain(|x| *x != a);
                    set(&mut freq, a, f);
                }
            }
            if ex_alleles.len() == 1 {
                let a = ex_alleles.pop().unwrap();
                set(&mut freq, a, crate::perl::fmt_num(1.0 - total));
            }
        }
        if freq.is_empty() {
            return None;
        }
        let get = |a: &str| freq.iter().find(|(x, _)| x == a).map(|(_, f)| f.clone()).filter(|f| crate::perl::truthy(Some(f)));
        let mut out = Vec::new();
        for alt in vf.allele_string.split('/').skip(1) {
            let (f, pass) = match get(alt) {
                Some(f) => {
                    let p = self.pass(&f);
                    (f, p)
                }
                None => match matched.get(alt).and_then(|b| get(b)) {
                    Some(f) => {
                        let p = self.pass(&f);
                        (f, p)
                    }
                    None => ("NA".to_string(), false),
                },
            };
            out.push((alt.to_string(), f, pass));
        }
        Some(out)
    }

    /// frequency_check_buffer: the variants kept, and how many were dropped.
    pub fn apply(&self, vfs: Vec<crate::variant::Vf>) -> (Vec<crate::variant::Vf>, usize) {
        let n = vfs.len();
        let mut out = Vec::with_capacity(n);
        for mut vf in vfs {
            if vf.is_sv() {
                // only sequence variants are looked up
                if !self.include {
                    out.push(vf);
                }
                continue;
            }
            let res = self.check(&vf);
            if let Some(r) = &res {
                vf.freq_check = Some((self.label.clone(), r.iter().map(|(a, f, _)| (a.clone(), f.clone())).collect()));
            }
            let all_passed = res.as_ref().is_some_and(|r| r.iter().all(|x| x.2));
            let all_failed = res.as_ref().is_some_and(|r| r.iter().all(|x| !x.2));
            let ref_a = vf.allele_string.split('/').next().unwrap_or("").to_string();
            match (&res, self.include) {
                (None, true) => {}
                (Some(_), true) if all_passed => out.push(vf),
                (Some(r), true) => {
                    // the allele string changes but the variant is dropped
                    let alts: Vec<&str> = r.iter().filter(|x| x.2).map(|x| x.0.as_str()).collect();
                    vf.freq_allele_string = Some(std::iter::once(ref_a.as_str()).chain(alts).collect::<Vec<_>>().join("/"));
                }
                (None, false) => out.push(vf),
                (Some(_), false) if all_failed => out.push(vf),
                (Some(r), false) if !all_passed => {
                    let alts: Vec<&str> = r.iter().filter(|x| !x.2).map(|x| x.0.as_str()).collect();
                    vf.freq_allele_string = Some(std::iter::once(ref_a.as_str()).chain(alts).collect::<Vec<_>>().join("/"));
                    out.push(vf);
                }
                _ => {}
            }
        }
        let dropped = n - out.len();
        (out, dropped)
    }
}
