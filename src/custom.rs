//! `--custom` annotation from tabix-indexed VCF and BED files and from
//! bigWig files: a port of AnnotationSource::File and its VCF, BED and
//! BigWig subclasses, with the Bio::EnsEMBL::IO parser semantics they rely
//! on (coordinates, names, scores, and the parser state carried between
//! variants).

use crate::bigwig::BigWig;
use crate::runner::CustomSpec;
use crate::tabix::Tabix;
use crate::variant::Vf;
use std::collections::{HashMap, VecDeque};
use std::io::BufRead;
use std::path::Path;

#[derive(Debug, Clone, PartialEq)]
pub enum FieldVal {
    Undef,
    S(String),
    /// FILTER, split on ';'
    L(Vec<String>),
}

#[derive(Debug, Clone)]
pub struct CustomRec {
    pub name: String,
    pub allele: Option<String>,
    /// Some(None): the score key is set but undefined (BED/bigWig)
    pub score: Option<Option<String>>,
    pub fields: Vec<(String, FieldVal)>,
    /// the '...' marker pushed once num_records is reached
    pub ellipsis: bool,
}

/// Per-VF custom annotations, by short name in insertion order.
#[derive(Debug, Clone, Default)]
pub struct CustomAnn {
    pub recs: Vec<(String, Vec<CustomRec>)>,
    /// summary statistics: short name -> [(stat, value)]
    pub stats: Vec<(String, Vec<(String, f64, String)>)>,
}

impl CustomAnn {
    pub fn recs_mut(&mut self, name: &str) -> &mut Vec<CustomRec> {
        if let Some(i) = self.recs.iter().position(|(n, _)| n == name) {
            return &mut self.recs[i].1;
        }
        self.recs.push((name.to_string(), vec![]));
        &mut self.recs.last_mut().unwrap().1
    }
    pub fn get(&self, name: &str) -> Option<&Vec<CustomRec>> {
        self.recs.iter().find(|(n, _)| n == name).map(|(_, r)| r)
    }
    pub fn stats_of(&self, name: &str) -> Option<&Vec<(String, f64, String)>> {
        self.stats.iter().find(|(n, _)| n == name).map(|(_, s)| s)
    }
    fn stats_mut(&mut self, name: &str) -> &mut Vec<(String, f64, String)> {
        if let Some(i) = self.stats.iter().position(|(n, _)| n == name) {
            return &mut self.stats[i].1;
        }
        self.stats.push((name.to_string(), vec![]));
        &mut self.stats.last_mut().unwrap().1
    }
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Fmt {
    Vcf,
    Bed,
    BigWig,
}

enum Reader {
    Tabix(Tabix),
    BigWig(BigWig),
}

/// One parsed record: tab-split columns (bigWig: chr, start-1, end, value).
type Rec = Vec<String>;

pub struct CustomSource {
    pub spec: CustomSpec,
    fmt: Fmt,
    reader: Reader,
    valid: Vec<String>,
    /// chr-stripped name -> name in the bigWig file
    bw_chroms: HashMap<String, String>,
    chr_map: HashMap<String, String>,
    synonyms: HashMap<String, Vec<String>>,
    multi_allelic: bool,
    is_clinvar: bool,
    pub field_descriptions: HashMap<String, String>,
    // Bio::EnsEMBL::IO parser state
    queue: VecDeque<Rec>,
    waiting: Option<Rec>,
    current: Option<Rec>,
    record: Option<Rec>,
}

fn perl_num(s: &str) -> f64 {
    crate::config::perl_num(s).unwrap_or(0.0)
}

/// The '##' header lines of a bgzipped file.
fn read_header(path: &Path) -> Vec<String> {
    let Ok(f) = std::fs::File::open(path) else { return vec![] };
    let r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f));
    let mut out = Vec::new();
    for l in r.lines() {
        let Ok(l) = l else { break };
        if !l.starts_with('#') {
            break;
        }
        out.push(l);
    }
    out
}

/// get_metadata_by_pragma('INFO'): ID -> Description
fn info_descriptions(header: &[String]) -> HashMap<String, String> {
    let mut out = HashMap::new();
    for l in header {
        let Some(body) = l.strip_prefix("##INFO=<").and_then(|b| b.strip_suffix('>')) else { continue };
        let mut id = None;
        let mut desc = None;
        // key=value pairs, values optionally quoted
        let b = body.as_bytes();
        let mut i = 0;
        while i < b.len() {
            let ks = i;
            while i < b.len() && b[i] != b'=' && b[i] != b',' {
                i += 1;
            }
            let key = &body[ks..i];
            if i >= b.len() || b[i] == b',' {
                i += 1;
                continue;
            }
            i += 1;
            let val;
            if i < b.len() && b[i] == b'"' {
                i += 1;
                let vs = i;
                while i < b.len() && !(b[i] == b'"' && b[i - 1] != b'\\') {
                    i += 1;
                }
                val = body[vs..i.min(b.len())].to_string();
                i += 1;
            } else {
                let vs = i;
                while i < b.len() && b[i] != b',' {
                    i += 1;
                }
                val = body[vs..i].to_string();
            }
            if i < b.len() && b[i] == b',' {
                i += 1;
            }
            match key {
                "ID" => id = Some(val),
                "Description" => desc = Some(val),
                _ => {}
            }
        }
        if let (Some(i), Some(d)) = (id, desc) {
            out.insert(i, d);
        }
    }
    out
}

impl CustomSource {
    pub fn open(spec: CustomSpec, multi_allelic: bool, synonyms: HashMap<String, Vec<String>>) -> Result<CustomSource, String> {
        let fmt = match spec.format.as_str() {
            "vcf" => Fmt::Vcf,
            "bed" => Fmt::Bed,
            "bigwig" => Fmt::BigWig,
            f => return Err(format!("ERROR: Unknown or unsupported format {f}\n")),
        };
        let path = Path::new(&spec.file);
        let mut field_descriptions = HashMap::new();
        let mut is_clinvar = false;
        let mut bw_chroms = HashMap::new();
        let (reader, valid) = match fmt {
            Fmt::BigWig => {
                let bw = BigWig::open(path).map_err(|_| format!("ERROR: Failed to open {}\n", spec.file))?;
                let mut valid = Vec::new();
                for (n, _, size) in &bw.chroms {
                    if !n.is_empty() && *size > 0 {
                        let s = n.strip_prefix("chr").unwrap_or(n).to_string();
                        bw_chroms.insert(s.clone(), n.clone());
                        valid.push(s);
                    }
                }
                (Reader::BigWig(bw), valid)
            }
            _ => {
                if !(spec.file.ends_with(".gz") || spec.file.ends_with(".bgz")) {
                    return Err("ERROR: Input file is not bgzipped, cannot use tabix\n".into());
                }
                let remote = crate::tabix::is_remote(&spec.file);
                if !remote && !path.exists() {
                    return Err(format!("ERROR: Could not open {}: No such file or directory", spec.file));
                }
                let mut t = match Tabix::open_any(&spec.file) {
                    Ok(t) => t,
                    // Bio::DB::HTS::Tabix->new
                    Err(_) if remote => {
                        eprintln!("[E::hts_open_format] Failed to open file \"{}\" : No such file or directory", spec.file);
                        eprintln!("[E::idx_find_and_load] Could not retrieve index file for '{}'", spec.file);
                        return Err(format!("Couldn't find index for file {} at Bio/DB/HTS/Tabix.pm line 53.\n", spec.file));
                    }
                    Err(e) => return Err(e),
                };
                let valid = t.seqnames().to_vec();
                // the INFO descriptions come from opening the file locally:
                // none for a URL
                let header = if remote { Vec::new() } else { read_header(path) };
                if fmt == Fmt::Vcf {
                    is_clinvar = header.iter().any(|l| l == "##source=ClinVar");
                    let lf = spec.file.to_ascii_lowercase();
                    if lf.ends_with(".vcf") || lf.ends_with(".vcf.gz") || lf.ends_with(".vcf.bgz") {
                        field_descriptions = info_descriptions(&header);
                    }
                }
                (Reader::Tabix(t), valid)
            }
        };
        Ok(CustomSource {
            spec,
            fmt,
            reader,
            valid,
            bw_chroms,
            chr_map: HashMap::new(),
            synonyms,
            multi_allelic,
            is_clinvar,
            field_descriptions,
            queue: VecDeque::new(),
            waiting: None,
            current: None,
            record: None,
        })
    }

    /// BaseVEP::get_source_chr_name
    fn source_chr(&mut self, chr: &str) -> String {
        if let Some(m) = self.chr_map.get(chr) {
            return m.clone();
        }
        let valid = |c: &str| self.valid.iter().any(|v| v == c);
        let mut mapped = chr.to_string();
        if !valid(chr) {
            if let Some(syns) = self.synonyms.get(chr) {
                if let Some(s) = syns.iter().find(|s| valid(s)) {
                    mapped = s.clone();
                }
            }
            if mapped == chr {
                if chr.len() >= 3 && chr[..3].eq_ignore_ascii_case("chr") {
                    let t = &chr[3..];
                    if valid(t) {
                        mapped = t.to_string();
                    }
                } else if valid(&format!("chr{chr}")) {
                    mapped = format!("chr{chr}");
                }
            }
        }
        self.chr_map.insert(chr.to_string(), mapped.clone());
        mapped
    }

    fn shift_block(&mut self) {
        self.current = self.waiting.take();
        self.waiting = self.queue.pop_front();
    }

    /// Parser::next
    fn next(&mut self) -> bool {
        self.record = None;
        self.shift_block();
        if self.current.is_some() {
            self.record = self.current.clone();
            true
        } else {
            false
        }
    }

    /// TabixParser::seek / BigWig::seek
    fn seek(&mut self, chr: &str, start: i64, end: i64) -> Result<bool, String> {
        match &mut self.reader {
            Reader::Tabix(t) => {
                let mut found = None;
                for c in [chr.to_string(), format!("chr{chr}")] {
                    if t.seqnames().iter().any(|s| *s == c) {
                        found = Some(c);
                        break;
                    }
                }
                let Some(c) = found else { return Ok(false) };
                let lines = t.query(&c, start, end)?;
                self.queue = lines.into_iter().map(|l| l.split('\t').map(String::from).collect()).collect();
                self.shift_block();
                Ok(true)
            }
            Reader::BigWig(bw) => {
                let Some(seq) = self.bw_chroms.get(chr).cloned() else { return Ok(false) };
                let s = start.max(0) as u32;
                let e = end.max(0) as u32;
                for iv in bw.query(&seq, s, e)? {
                    self.queue.push_back(vec![
                        chr.to_string(),
                        (iv.start as i64 - 1).to_string(),
                        iv.end.to_string(),
                        crate::perl::fmt_num(iv.value as f64),
                        // exact value (Perl keeps the C double, not its string)
                        format!("{}", iv.value as f64),
                    ]);
                }
                self.shift_block();
                Ok(self.waiting.is_some())
            }
        }
    }

    // ----- record accessors (parser get_* methods)
    fn rec(&self) -> &Rec {
        self.record.as_ref().unwrap()
    }
    fn col(&self, i: usize) -> &str {
        self.rec().get(i).map(|s| s.as_str()).unwrap_or("")
    }
    fn raw_seqname(&self) -> &str {
        self.col(0)
    }
    fn seqname(&self) -> String {
        let r = self.raw_seqname();
        match self.fmt {
            Fmt::Bed if r.len() >= 3 && r[..3].eq_ignore_ascii_case("chr") => r[3..].to_string(),
            _ => r.to_string(),
        }
    }
    fn info(&self) -> Vec<(String, Option<String>)> {
        let raw = self.col(7);
        let mut out: Vec<(String, Option<String>)> = Vec::new();
        for kv in raw.split(';') {
            let mut p = kv.split('=');
            let k = p.next().unwrap_or("").to_string();
            let v = p.next().map(String::from);
            match out.iter_mut().find(|(x, _)| *x == k) {
                Some(e) => e.1 = v,
                None => out.push((k, v)),
            }
        }
        out
    }
    fn info_get(&self, k: &str) -> Option<Option<String>> {
        self.info().into_iter().find(|(x, _)| x == k).map(|(_, v)| v)
    }
    fn alts(&self) -> Vec<String> {
        let a = self.col(4);
        if a.is_empty() || a == "0" {
            vec![]
        } else {
            a.split(',').map(String::from).collect()
        }
    }
    fn vcf_is_sv_like(&self) -> bool {
        self.col(7).contains("SVTYPE") || self.alts().join(",").contains(['<', '[', ']', '>'])
    }
    fn get_start(&self) -> i64 {
        match self.fmt {
            Fmt::Vcf => {
                let mut s = perl_num(self.col(1)) as i64;
                if self.vcf_is_sv_like() {
                    s += 1;
                } else {
                    let r = self.col(3).len();
                    if self.alts().iter().any(|a| a.len() != r) {
                        s += 1;
                    }
                }
                s
            }
            _ => perl_num(self.col(1)) as i64 + 1,
        }
    }
    fn get_end(&self) -> i64 {
        match self.fmt {
            Fmt::Vcf => {
                if let Some(Some(svlen)) = self.info_get("SVLEN") {
                    let l = perl_num(svlen.split(',').next().unwrap_or("")) as i64;
                    return self.get_start() + l.abs() - 1;
                }
                if let Some(Some(e)) = self.info_get("END") {
                    return perl_num(&e) as i64;
                }
                if self.vcf_is_sv_like() {
                    return self.get_start();
                }
                perl_num(self.col(1)) as i64 + self.col(3).len() as i64 - 1
            }
            _ => perl_num(self.col(2)) as i64,
        }
    }
    fn get_name(&self) -> Option<String> {
        match self.fmt {
            Fmt::Bed => self.rec().get(3).cloned(),
            _ => None,
        }
    }
    /// get_score
    fn get_score(&self) -> Option<String> {
        match self.fmt {
            Fmt::Bed => self.rec().get(4).filter(|s| s.as_str() != ".").cloned(),
            Fmt::BigWig => self.rec().get(3).cloned(),
            Fmt::Vcf => self.rec().get(5).filter(|s| s.as_str() != ".").cloned(),
        }
    }

    fn coords_name(&self) -> String {
        format!("{}:{}-{}", self.seqname(), self.get_start(), self.get_end())
    }

    /// _get_record_name
    fn record_name(&self) -> String {
        match self.fmt {
            Fmt::Vcf => {
                let id = self.col(2).split(';').next().unwrap_or("").to_string();
                if self.spec.coords || id.is_empty() || id == "0" || id == "." {
                    self.coords_name()
                } else {
                    id
                }
            }
            Fmt::Bed => match self.get_name() {
                Some(n) if !self.spec.coords => n,
                _ => self.coords_name(),
            },
            Fmt::BigWig => {
                if self.spec.coords {
                    self.coords_name()
                } else {
                    self.get_score().unwrap_or_default()
                }
            }
        }
    }

    fn overlap_def(&self) -> bool {
        self.spec.reciprocal
    }

    /// File::_record_overlaps_VF: (result, percentage)
    fn base_overlaps(&self, vf: &Vf) -> (Overlap, Option<String>) {
        let (mut rs, re) = (self.get_start(), self.get_end());
        if self.fmt == Fmt::BigWig {
            rs += 1;
        }
        let t = self.spec.typ.as_str();
        if t == "overlap" || t == "within" || t == "surrounding" {
            let (mut vs, mut ve) = (vf.start, vf.end);
            if vs > ve {
                std::mem::swap(&mut vs, &mut ve);
            }
            let length = ve - vs + 1;
            if t == "within" && (vs > rs || ve < re) {
                return (Overlap::No, None);
            }
            if t == "surrounding" && (vs < rs || ve > re) {
                return (Overlap::No, None);
            }
            if let Some(d) = self.spec.distance {
                if (vs - rs).abs() > d || (ve - re).abs() > d {
                    return (Overlap::No, None);
                }
            }
            let os = vs.max(rs);
            let oe = ve.min(re);
            let mut pct = if length != 0 { 100.0 * (1 + oe - os) as f64 / length as f64 } else { 100.0 };
            if pct < self.spec.overlap_cutoff {
                return (Overlap::No, None);
            }
            if self.spec.reciprocal {
                let rl = re - rs + 1;
                let rp = if rl != 0 { 100.0 * (1 + oe - os) as f64 / rl as f64 } else { 100.0 };
                if rp < self.spec.overlap_cutoff {
                    return (Overlap::No, None);
                }
                if rp < pct {
                    pct = rp;
                }
            }
            let ov = re >= vs && rs <= ve;
            (if ov { Overlap::Yes } else { Overlap::No }, Some(format!("{pct:.3}")))
        } else if t == "exact" {
            let m = rs == vf.start && re == vf.end;
            (if m { Overlap::Yes } else { Overlap::No }, Some(if m { "100" } else { "0" }.into()))
        } else {
            (Overlap::No, None)
        }
    }

    /// VCF::_record_overlaps_VF
    fn vcf_overlaps(&self, vf: &Vf) -> (Overlap, Option<String>) {
        let t = self.spec.typ.as_str();
        let ref_class = crate::vcf::sv_so_term(&self.alts().join(","));
        let vf_class = Some(vf.class_so_term()).filter(|s| !s.is_empty());
        let exact_bp = t == "exact" && vf_class.as_deref().is_some_and(|c| c.contains("breakpoint"));
        if self.spec.same_type || exact_bp {
            if ref_class.is_some() != vf_class.is_some() {
                return (Overlap::No, None);
            }
            if let (Some(a), Some(b)) = (ref_class, vf_class.as_deref()) {
                if a != b {
                    return (Overlap::No, None);
                }
            }
        }
        let raw_alt = self.col(4);
        let acgtn = !raw_alt.is_empty() && raw_alt.bytes().all(|c| b"ACGTN".contains(&c));
        static SVRE: std::sync::LazyLock<regex::Regex> =
            std::sync::LazyLock::new(|| regex::Regex::new(r"[<\[\]][^*]+[>\]\[]|^\.\w+|\w+\.$").unwrap());
        if vf.is_sv() || (!acgtn && (self.info_get("SVTYPE").and_then(|v| v).is_some_and(|v| !v.is_empty() && v != "0") || SVRE.is_match(raw_alt))) {
            return self.base_overlaps(vf);
        }
        if t == "overlap" {
            let ps = perl_num(self.col(1)) as i64;
            let pe = ps + self.col(3).len() as i64 - 1;
            let (mut vs, mut ve) = (vf.start, vf.end);
            if vs > ve {
                std::mem::swap(&mut vs, &mut ve);
            }
            let length = ve - vs + 1;
            let os = vs.max(ps);
            let oe = ve.min(pe);
            let pct = format!("{:.3}", 100.0 * (1 + oe - os) as f64 / length as f64);
            let ov = pe >= vs && ps <= ve;
            (if ov { Overlap::Yes } else { Overlap::No }, Some(pct))
        } else if t == "exact" {
            let b_as = std::iter::once(self.col(3).to_string()).chain(self.alts()).collect::<Vec<_>>().join("/");
            let a_as = vf_ref_alts(vf);
            let m = crate::colocated::matched_variant_alleles(&a_as, vf.start, vf.strand, &b_as, perl_num(self.col(1)) as i64, 1);
            if m.is_empty() {
                (Overlap::No, None)
            } else {
                (Overlap::Matches(m), None)
            }
        } else {
            (Overlap::No, None)
        }
    }

    /// _create_records
    fn create_records(&self, ov: &Overlap, get_scores: bool) -> Vec<CustomRec> {
        if self.fmt != Fmt::Vcf {
            return vec![CustomRec {
                name: self.record_name(),
                allele: None,
                score: if get_scores { Some(self.get_score()) } else { None },
                fields: vec![],
                ellipsis: false,
            }];
        }
        // VCF fields: value per field, or per ALT index
        enum Data {
            One(FieldVal),
            PerAlt(Vec<String>),
        }
        let mut data: Vec<(String, Data)> = Vec::new();
        if !self.spec.fields.is_empty() {
            let info = self.info();
            let alt_count = self.alts().len();
            for f in &self.spec.fields {
                let Some((_, v)) = info.iter().find(|(k, _)| k == f) else { continue };
                let value = v.clone().unwrap_or_else(|| "1".into());
                let d = if !(self.multi_allelic || self.is_clinvar) && value.contains(',') {
                    let mut split: Vec<String> = value.split(',').map(String::from).collect();
                    // Perl split drops trailing empty fields
                    while split.last().is_some_and(|s| s.is_empty()) {
                        split.pop();
                    }
                    if split.len() == alt_count + 1 {
                        split.remove(0);
                    }
                    if split.len() == alt_count {
                        Data::PerAlt(split)
                    } else {
                        Data::One(FieldVal::S(value))
                    }
                } else {
                    Data::One(FieldVal::S(value))
                };
                match data.iter_mut().find(|(k, _)| k == f) {
                    Some(e) => e.1 = d,
                    None => data.push((f.clone(), d)),
                }
            }
            let filt = self.col(6).to_string();
            let prev = data.iter().position(|(k, _)| k == "FILTER");
            let mut s = match prev.map(|i| &data[i].1) {
                Some(Data::One(FieldVal::S(v))) => v.clone(),
                _ => String::new(),
            };
            s.push_str(&filt);
            let mut l: Vec<String> = s.split(';').map(String::from).collect();
            while l.last().is_some_and(|x| x.is_empty()) {
                l.pop();
            }
            let fv = Data::One(FieldVal::L(l));
            match prev {
                Some(i) => data[i].1 = fv,
                None => data.push(("FILTER".into(), fv)),
            }
        }
        // VCF sets score only when _get_score is true
        let score = if get_scores { self.get_score().filter(|s| crate::perl::truthy(Some(s.as_str()))).map(Some) } else { None };
        let name = self.record_name();
        match ov {
            Overlap::Matches(ms) => ms
                .iter()
                .map(|m| CustomRec {
                    name: name.clone(),
                    allele: Some(m.a_allele.clone()),
                    score: score.clone(),
                    fields: data
                        .iter()
                        .map(|(k, d)| {
                            let v = match d {
                                Data::One(v) => v.clone(),
                                Data::PerAlt(l) => l.get(m.b_index).map(|s| FieldVal::S(s.clone())).unwrap_or(FieldVal::Undef),
                            };
                            (k.clone(), v)
                        })
                        .collect(),
                    ellipsis: false,
                })
                .collect(),
            _ => vec![CustomRec {
                name,
                allele: None,
                score,
                fields: data
                    .iter()
                    .map(|(k, d)| {
                        let v = match d {
                            Data::One(v) => v.clone(),
                            Data::PerAlt(l) => FieldVal::S(l.join(",")),
                        };
                        (k.clone(), v)
                    })
                    .collect(),
                ellipsis: false,
            }],
        }
    }

    /// annotate_VariationFeature; returns whether the record counted.
    fn annotate_vf(&self, vf: &mut Vf, record_count: f64) -> bool {
        let (ov, pct) = match self.fmt {
            Fmt::Vcf => self.vcf_overlaps(vf),
            _ => self.base_overlaps(vf),
        };
        if matches!(ov, Overlap::No) {
            return false;
        }
        let stats = &self.spec.summary_stats;
        let get_scores = !stats.is_empty();
        let mut recs = self.create_records(&ov, get_scores);
        if recs.is_empty() {
            return false;
        }
        let short = self.spec.short_name.clone();
        let ann = vf.custom.get_or_insert_with(Default::default);
        if recs[0].name.starts_with("COSV") {
            let first = recs[0].clone();
            let list = ann.recs_mut(&short);
            if let Some(m) = list.iter_mut().find(|r| r.name == first.name) {
                for (k, v) in first.fields {
                    if !m.fields.iter().any(|(x, _)| *x == k) {
                        m.fields.push((k, v));
                    }
                }
                return true;
            }
        }
        if self.spec.fields.iter().any(|f| f == "PC") {
            let v = pct.clone().map(FieldVal::S).unwrap_or(FieldVal::Undef);
            match recs[0].fields.iter_mut().find(|(k, _)| k == "PC") {
                Some(e) => e.1 = v,
                None => recs[0].fields.push(("PC".into(), v)),
            }
        }
        if get_scores {
            if let Some(Some(value)) = recs[0].score.clone() {
                let v = if self.fmt == Fmt::BigWig { perl_num(self.col(4)) } else { perl_num(&value) };
                let st = ann.stats_mut(&short);
                let get = |st: &Vec<(String, f64, String)>, k: &str| st.iter().find(|(x, _, _)| x == k).map(|(_, n, s)| (*n, s.clone()));
                let set = |st: &mut Vec<(String, f64, String)>, k: &str, n: f64, s: String| match st.iter_mut().find(|(x, _, _)| x == k) {
                    Some(e) => {
                        e.1 = n;
                        e.2 = s;
                    }
                    None => st.push((k.to_string(), n, s)),
                };
                if stats.iter().any(|s| s == "min") {
                    let cur = get(st, "min").filter(|(_, s)| crate::perl::truthy(Some(s.as_str()))).map(|(n, _)| n).unwrap_or(f64::INFINITY);
                    if v < cur {
                        set(st, "min", v, value.clone());
                    }
                }
                if stats.iter().any(|s| s == "max") {
                    let cur = get(st, "max").filter(|(_, s)| crate::perl::truthy(Some(s.as_str()))).map(|(n, _)| n).unwrap_or(f64::NEG_INFINITY);
                    if v > cur {
                        set(st, "max", v, value.clone());
                    }
                }
                if stats.iter().any(|s| s == "sum" || s == "mean") {
                    let cur = get(st, "sum").map(|(n, _)| n).unwrap_or(0.0);
                    let n = cur + v;
                    set(st, "sum", n, crate::perl::fmt_num(n));
                }
            }
        }
        let num = num_records(&self.spec.num_records);
        let list = ann.recs_mut(&short);
        if record_count < num {
            list.extend(recs);
        } else if record_count == num {
            list.push(CustomRec { name: "...".into(), allele: None, score: None, fields: vec![], ellipsis: true });
        }
        true
    }

    /// annotate_InputBuffer
    pub fn annotate(&mut self, vfs: &mut [Vf]) -> Result<(), String> {
        let mut order: Vec<String> = Vec::new();
        for v in vfs.iter() {
            if !order.contains(&v.chr) {
                order.push(v.chr.clone());
            }
        }
        let has_stats = !self.spec.summary_stats.is_empty();
        let num = num_records(&self.spec.num_records);
        for chr in order {
            let src = self.source_chr(&chr);
            for vf in vfs.iter_mut().filter(|v| v.chr == chr) {
                if vf.vep_skip {
                    continue;
                }
                let (vs, ve) = (vf.start, vf.end);
                if self.seek(&src, vs - 1, ve + 1)? {
                    self.next();
                }
                let mut count = 0.0f64;
                while self.record.is_some() && (self.seqname() == src || self.raw_seqname() == src) && self.get_start() <= ve + 1 {
                    if !has_stats && count > num {
                        break;
                    }
                    if self.annotate_vf(vf, count) {
                        count += 1.0;
                    }
                    self.next();
                }
                if has_stats {
                    let stats = self.spec.summary_stats.clone();
                    let short = self.spec.short_name.clone();
                    let ann = vf.custom.get_or_insert_with(Default::default);
                    let st = ann.stats_mut(&short);
                    let set = |st: &mut Vec<(String, f64, String)>, k: &str, n: f64, s: String| match st.iter_mut().find(|(x, _, _)| x == k) {
                        Some(e) => {
                            e.1 = n;
                            e.2 = s;
                        }
                        None => st.push((k.to_string(), n, s)),
                    };
                    if stats.iter().any(|s| s == "count") {
                        set(st, "count", count, crate::perl::fmt_num(count));
                    }
                    let sum = st.iter().find(|(k, _, _)| k == "sum").map(|(_, n, _)| *n);
                    if stats.iter().any(|s| s == "mean") {
                        if let Some(s) = sum {
                            let m = s / count;
                            set(st, "mean", m, crate::perl::fmt_num(m));
                        }
                    }
                    if !stats.iter().any(|s| s == "sum") {
                        st.retain(|(k, _, _)| k != "sum");
                    }
                }
            }
        }
        Ok(())
    }

    /// Header rows for get_custom_headers.
    pub fn masked_file(&self) -> String {
        masked(&self.spec.file)
    }

    pub fn overlap_def_text(&self) -> &'static str {
        if self.overlap_def() {
            "Percentage of minimum reciprocal overlap between input variant and reference variant"
        } else {
            "Percentage of input variant covered by reference variant"
        }
    }
}

pub fn masked(file: &str) -> String {
    if file.contains('/') {
        format!("[PATH]/{}", Path::new(file).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default())
    } else {
        file.to_string()
    }
}

fn num_records(s: &str) -> f64 {
    match s {
        "inf" => f64::INFINITY,
        x => perl_num(x),
    }
}

/// ref/alt allele string of a VF as ref_allele_string and alt_alleles give it.
fn vf_ref_alts(vf: &Vf) -> String {
    vf.allele_string.clone()
}

enum Overlap {
    No,
    Yes,
    Matches(Vec<crate::colocated::Match>),
}
