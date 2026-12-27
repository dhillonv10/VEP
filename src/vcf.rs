//! Input parsing: Bio::EnsEMBL::VEP::Parser::{VCF, VEP_input, Region}
//! together with format detection (Utils::VEP::check_format).

use crate::config::Config;
use crate::variant::{post_process, Breakend, SvInfo, Vf};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Vcf,
    Ensembl,
    Region,
    Spdi,
    Hgvs,
    Id,
    Caid,
}

impl Format {
    pub fn from_name(s: &str) -> Option<Format> {
        Some(match s.to_ascii_lowercase().as_str() {
            "vcf" => Format::Vcf,
            "ensembl" => Format::Ensembl,
            "region" => Format::Region,
            "spdi" => Format::Spdi,
            "hgvs" => Format::Hgvs,
            "id" => Format::Id,
            "caid" => Format::Caid,
            _ => return None,
        })
    }
    pub fn name(&self) -> &'static str {
        match self {
            Format::Vcf => "vcf",
            Format::Ensembl => "ensembl",
            Format::Region => "region",
            Format::Spdi => "spdi",
            Format::Hgvs => "hgvs",
            Format::Id => "id",
            Format::Caid => "caid",
        }
    }
    pub fn unsortable(&self) -> bool {
        matches!(self, Format::Id | Format::Hgvs | Format::Spdi | Format::Region)
    }
}

fn region_regex_match(s: &str) -> Option<(String, i64, i64, Option<String>, String)> {
    // ^([^:]+):(\d+)-(\d+)(:[-\+]?1)?[\/:]([a-z0-9:]{3,}|[ACGTN-]+)$  (case-insensitive)
    let (chr, rest) = s.split_once(':')?;
    if chr.is_empty() {
        return None;
    }
    let (a, rest) = rest.split_once('-')?;
    if a.is_empty() || !a.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let db = rest.bytes().take_while(|b| b.is_ascii_digit()).count();
    if db == 0 {
        return None;
    }
    let b = &rest[..db];
    let mut rest = &rest[db..];
    let mut strand = None;
    // optional (:[-+]?1)
    for pre in [":-1", ":+1", ":1"] {
        if let Some(r) = rest.strip_prefix(pre) {
            if r.starts_with('/') || r.starts_with(':') {
                strand = Some(pre[1..].to_string());
                rest = r;
                break;
            }
        }
    }
    let sep = rest.chars().next()?;
    if sep != '/' && sep != ':' {
        return None;
    }
    let allele = &rest[1..];
    let ok1 = allele.len() >= 3 && allele.chars().all(|c| c.is_ascii_alphanumeric() || c == ':');
    let ok2 = !allele.is_empty() && allele.chars().all(|c| "ACGTNacgtn-".contains(c));
    if !(ok1 || ok2) {
        return None;
    }
    Some((chr.to_string(), a.parse().ok()?, b.parse().ok()?, strand, allele.to_string()))
}

/// Utils::VEP::check_format
pub fn check_format(data: &[&str]) -> Option<Format> {
    if data.len() == 1 {
        let l = data[0];
        if region_regex_match(l).is_some() {
            return Some(Format::Region);
        }
        // ^(.*?\:){2}([^\:]+|)$: at least two colons
        if l.matches(':').count() >= 2 {
            return Some(Format::Spdi);
        }
        if l.len() > 2 && (l.starts_with("CA") || l.starts_with("ca")) && l[2..].bytes().all(|b| b.is_ascii_digit()) {
            return Some(Format::Caid);
        }
        if let Some((a, b)) = l.split_once(':') {
            if !a.is_empty() && b.chars().any(|c| c.is_ascii_digit() || c == '*' || c == '-') {
                return Some(Format::Hgvs);
            }
        }
        return Some(Format::Id);
    }
    let w = |s: &str| s.chars().any(|c| c.is_alphanumeric() || c == '_');
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    if data.len() >= 5 && w(data[0]) && digits(data[1]) && !data[3].is_empty() && data[3].chars().all(|c| "ACGTNacgtn-.".contains(c)) {
        return Some(Format::Vcf);
    }
    if data.len() >= 4 && w(data[0]) && digits(data[1]) && digits(data[2]) {
        // /([a-z]{2,})|([ACGTN-]+\/[ACGTN-]+)/i
        static ENS: std::sync::LazyLock<regex::Regex> = std::sync::LazyLock::new(|| regex::Regex::new(r"(?i)([a-z]{2,})|([ACGTN-]+/[ACGTN-]+)").unwrap());
        if ENS.is_match(data[3]) {
            return Some(Format::Ensembl);
        }
    }
    None
}

/// Utils::get_SO_term for SV descriptions (Parser::get_SO_term).
pub fn sv_so_term(t: &str) -> Option<&'static str> {
    use regex::Regex;
    use std::sync::LazyLock;
    // Parser::get_SO_term
    static ME: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)(INS|DEL):(ME):?([A-Z0-9]+)?").unwrap());
    static CN: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)CN=?[0-9]").unwrap());
    static CN0: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^<?CN=?0>?$").unwrap());
    static CN2: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^<?CN=?2>?$").unwrap());
    static BND: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"[\[\]]|^\.|\.$").unwrap());
    let lc = t.to_ascii_lowercase();
    let abbrev: String = if let Some(c) = ME.captures(t) {
        let mut sub = c[2].to_ascii_uppercase();
        if let Some(e) = c.get(3) {
            let mut el = e.as_str().to_ascii_uppercase();
            if el == "L1" {
                el = "LINE1".into();
            }
            if ["ALU", "HERV", "LINE1", "SVA"].contains(&el.as_str()) {
                sub = el;
            }
        }
        format!("{}_{sub}", c[1].to_ascii_uppercase())
    } else if lc.contains("dup:tandem") {
        "TDUP".into()
    } else if lc.contains("cnv:tr") {
        "TREP".into()
    } else if CN.is_match(t) {
        if CN0.is_match(t) {
            "DEL".into()
        } else if CN2.is_match(t) {
            "DUP".into()
        } else {
            "CNV".into()
        }
    } else if lc.contains("cnv") {
        "CNV".into()
    } else if BND.is_match(t) {
        "BND".into()
    } else if t.starts_with('<') || t.ends_with('>') {
        let s = t.replace(['<', '>'], "");
        s.split(':').next().unwrap_or("").to_string()
    } else {
        t.to_string()
    };
    // %Bio::EnsEMBL::Variation::Utils::Config::SO_TERMS
    Some(match abbrev.as_str() {
        "INS" => "insertion",
        "DEL" => "deletion",
        "TDUP" => "tandem_duplication",
        "DUP" => "duplication",
        "CNV" => "copy_number_variation",
        "INV" => "inversion",
        "BND" => "chromosome_breakpoint",
        "INS_ME" => "mobile_element_insertion",
        "DEL_ME" => "mobile_element_deletion",
        "INS_ALU" => "Alu_insertion",
        "DEL_ALU" => "Alu_deletion",
        "INS_HERV" => "HERV_insertion",
        "DEL_HERV" => "HERV_deletion",
        "INS_LINE1" => "LINE1_insertion",
        "DEL_LINE1" => "LINE1_deletion",
        "INS_SVA" => "SVA_insertion",
        "DEL_SVA" => "SVA_deletion",
        "TREP" => "tandem_repeat",
        _ => return None,
    })
}

/// Perl truthiness of an INFO value: absent, "" and "0" are false.
fn info_true(info: &BTreeMap<String, Option<String>>, k: &str) -> Option<String> {
    info.get(k).cloned().flatten().filter(|v| !v.is_empty() && v != "0")
}

/// Parser::VCF::_expand_tandem_repeat_allele_string: the allele string of
/// a tandem repeat built from its RUS and RUC (or RB) INFO fields.
pub fn expand_tandem_repeat(typ: &str, info: &BTreeMap<String, Option<String>>, ref_: &str, max_sv_size: i64, w: &mut Warn) -> Option<String> {
    let rus = info_true(info, "RUS")?;
    let ruc = info_true(info, "RUC");
    let rb = info_true(info, "RB");
    if ruc.is_none() && rb.is_none() {
        return None;
    }
    if info_true(info, "CIRUC").is_some() || info_true(info, "CIRB").is_some() {
        w.msgs.push("WARNING: CIRUC and CIRB INFO fields are ignored when calculating alternative alleles in tandem repeats".into());
    }
    let rn: Vec<String> = match info_true(info, "RN") {
        Some(v) => v.split(',').map(String::from).collect(),
        None => vec!["1".into(); typ.to_ascii_uppercase().matches("CNV:TR").count()],
    };
    let mut rus: std::collections::VecDeque<&str> = rus.split(',').collect();
    let mut ruc: std::collections::VecDeque<f64> = ruc.as_deref().unwrap_or("").split(',').filter(|x| !x.is_empty()).map(perl_num).collect();
    let mut rb: std::collections::VecDeque<f64> = rb.as_deref().unwrap_or("").split(',').filter(|x| !x.is_empty()).map(perl_num).collect();
    let use_ruc = !ruc.is_empty();
    let mut oversized = false;
    let mut repeats: Vec<String> = Vec::new();
    for records in &rn {
        if records == "." {
            continue;
        }
        let mut repeat = String::new();
        for _ in 0..perl_num(records).max(0.0) as i64 {
            let seq = match rus.pop_front() {
                Some(".") => "N",
                Some(x) => x,
                None => "",
            };
            let num = if use_ruc { ruc.pop_front().unwrap_or(0.0) } else { rb.pop_front().unwrap_or(0.0) / seq.len().max(1) as f64 };
            oversized = seq.len() as f64 * num > max_sv_size as f64;
            if oversized {
                break;
            }
            repeat.push_str(&seq.repeat(num.max(0.0) as usize));
        }
        if oversized {
            break;
        }
        repeats.push(repeat);
    }
    if oversized {
        return None;
    }
    Some(format!("{ref_}/{}", repeats.join("/")))
}

/// Perl's numeric conversion of a string (leading number, else 0).
fn perl_num(s: &str) -> f64 {
    let t = s.trim_start();
    let mut end = 0;
    let b = t.as_bytes();
    if end < b.len() && (b[end] == b'+' || b[end] == b'-') {
        end += 1;
    }
    while end < b.len() && (b[end].is_ascii_digit() || b[end] == b'.') {
        end += 1;
    }
    let mut v = t[..end].parse::<f64>().ok();
    while v.is_none() && end > 0 {
        end -= 1;
        v = t[..end].parse::<f64>().ok();
    }
    v.unwrap_or(0.0)
}

pub struct Warn {
    pub msgs: Vec<String>,
    /// (line_number, line, description) for --skipped_variants_file
    pub skipped: Vec<(usize, String, String)>,
}

pub struct InputParser {
    pub format: Format,
    pub headers: Vec<String>,
    pub samples: Vec<String>,
    pub line_number: usize,
    pub delimiter: String,
    allow_non_variant: bool,
    gp: bool,
    individual: Vec<String>,
    individual_zyg: Vec<String>,
    process_ref_homs: bool,
    phased: bool,
    minimal: bool,
    next_record_id: usize,
    /// ID input through the LocalID plugin's SQLite file
    pub id_db: Option<IdDb>,
    /// ID, SPDI, HGVS and CAid input: the Ensembl databases
    pub db: Option<std::sync::Arc<crate::dbmode::DbMode>>,
    ambiguous_hgvs: bool,
    lookup_ref: bool,
    max_sv_size: i64,
}

/// LocalID's redefinition of Parser::ID: its file (None when the plugin
/// compiled but was not constructed) and the open connection.
pub struct IdDb {
    pub path: Option<String>,
    conn: Option<rusqlite::Connection>,
}

impl IdDb {
    pub fn new(path: Option<String>) -> IdDb {
        IdDb { path, conn: None }
    }
}

pub fn split_line<'a>(line: &'a str, delim: &str) -> Vec<&'a str> {
    match delim {
        "\t" => line.split('\t').collect(),
        " +" => line.split(' ').filter(|s| !s.is_empty()).collect(),
        // Perl's split with an expression that is " " (awk mode): runs of
        // whitespace, leading whitespace ignored
        " " => line.split_whitespace().collect(),
        d => line.split(d).collect(),
    }
}

impl InputParser {
    pub fn new(cfg: &Config, format: Format, delimiter: &str) -> InputParser {
        InputParser {
            format,
            headers: vec![],
            samples: vec![],
            line_number: 0,
            delimiter: delimiter.to_string(),
            allow_non_variant: cfg.on("allow_non_variant"),
            gp: cfg.on("gp"),
            individual: cfg.list("individual"),
            individual_zyg: cfg.list("individual_zyg"),
            process_ref_homs: cfg.on("process_ref_homs"),
            phased: cfg.on("phased"),
            minimal: cfg.on("minimal"),
            next_record_id: 0,
            id_db: None,
            db: None,
            ambiguous_hgvs: cfg.on("ambiguous_hgvs"),
            lookup_ref: cfg.on("lookup_ref"),
            max_sv_size: cfg.s("max_sv_size").map(|s| crate::perl::num(s) as i64).filter(|&n| n != 0).unwrap_or(10_000_000),
        }
    }

    /// Feed one header line (VCF '#'-lines). Returns true if consumed.
    pub fn header_line(&mut self, line: &str) -> bool {
        if !line.starts_with('#') {
            return false;
        }
        if self.format == Format::Vcf {
            self.headers.push(line.to_string());
            if line.starts_with("#CHROM") {
                let f: Vec<&str> = line.split('\t').collect();
                if f.len() > 9 {
                    self.samples = f[9..].iter().map(|s| s.to_string()).collect();
                }
            }
        }
        true
    }

    /// Parse one data line into VariationFeatures (before validation).
    pub fn parse(&mut self, line: &str, w: &mut Warn) -> Result<Vec<Vf>, String> {
        self.line_number += 1;
        let rid = self.next_record_id;
        self.next_record_id += 1;
        let mut out = match self.format {
            Format::Vcf => self.parse_vcf(line, w)?,
            Format::Ensembl => self.parse_ensembl(line),
            Format::Region => self.parse_region(line),
            Format::Id if self.id_db.is_some() => self.parse_local_id(line, w)?,
            Format::Id if self.db.is_some() => self.parse_db_id(line, w)?,
            Format::Spdi if self.db.is_some() => self.parse_spdi(line, w),
            Format::Hgvs if self.db.is_some() => self.parse_hgvs(line, w),
            Format::Caid if self.db.is_some() => self.parse_caid(line, w)?,
            _ => vec![],
        };
        for v in out.iter_mut() {
            v.line_number = self.line_number;
            v.record_id = rid;
        }
        Ok(out)
    }

    fn parse_ensembl(&mut self, line: &str) -> Vec<Vf> {
        let f: Vec<String> = split_line(line, &self.delimiter).iter().map(|s| s.trim_end().to_string()).collect();
        if f.len() < 4 {
            return vec![];
        }
        let strand = if f.get(4).map(|s| s.contains('-')).unwrap_or(false) { -1 } else { 1 };
        let start = f[1].parse().unwrap_or(i64::MIN);
        let end = f[2].parse().unwrap_or(i64::MIN);
        let mut vf = Vf {
            chr: f[0].clone(),
            start,
            end,
            strand,
            variation_name: f.get(5).filter(|s| !s.is_empty()).cloned(),
            line: Some(f.clone()),
            ..Default::default()
        };
        if !f[3].contains('/') {
            let so = sv_so_term(&f[3]).map(|s| s.to_string()).unwrap_or(f[3].clone());
            vf.sv = Some(SvInfo { class_so_term: so, ..Default::default() });
        } else {
            vf.allele_string = f[3].clone();
        }
        post_process(vec![vf], self.minimal)
    }

    /// Parser::ID as LocalID redefines it: the id's rows in the ids table.
    fn parse_local_id(&mut self, line: &str, w: &mut Warn) -> Result<Vec<Vf>, String> {
        let id: String = line.chars().filter(|c| !c.is_whitespace()).collect();
        let db = self.id_db.as_mut().expect("id db");
        if db.conn.is_none() {
            let Some(path) = db.path.clone() else {
                return Err("ERROR: ID database not defined or detected - possible plugin compile failure\n".into());
            };
            if !std::path::Path::new(&path).exists() {
                return Err(format!("ERROR: ID database file {path} not found - you need to download or create it first, see documentation in plugin file\n"));
            }
            db.conn = Some(rusqlite::Connection::open(&path).map_err(|e| e.to_string())?);
        }
        let conn = db.conn.as_ref().unwrap();
        let mut vfs = Vec::new();
        let text = |v: rusqlite::types::Value| crate::plugins::sqlite_text(&v);
        if let Ok(mut st) = conn.prepare("SELECT chr, start, end, alleles, strand FROM ids WHERE id = ?") {
            if let Ok(mut q) = st.query([&id]) {
                while let Ok(Some(r)) = q.next() {
                    let g = |i: usize| r.get::<_, rusqlite::types::Value>(i).ok().and_then(text);
                    let num = |v: Option<String>| v.map(|x| crate::perl::num(&x) as i64).unwrap_or(0);
                    vfs.push(Vf {
                        chr: g(0).unwrap_or_default(),
                        start: num(g(1)),
                        end: num(g(2)),
                        allele_string: g(3).unwrap_or_default(),
                        strand: num(g(4)),
                        variation_name: Some(id.clone()),
                        ..Default::default()
                    });
                }
            }
        }
        if vfs.is_empty() {
            w.msgs.push(format!("WARNING: No mappings found for variant '{id}'"));
            return Ok(vec![]);
        }
        Ok(post_process(vfs, self.minimal))
    }

    /// Parser::ID
    fn parse_db_id(&mut self, line: &str, w: &mut Warn) -> Result<Vec<Vf>, String> {
        let id: String = line.chars().filter(|c| !c.is_whitespace()).collect();
        let db = self.db.clone().expect("db");
        match db.lookup_id(&id)? {
            crate::dbmode::IdLookup::Found(vfs) => Ok(post_process(vfs, self.minimal)),
            crate::dbmode::IdLookup::NoVariant => {
                db.include_failed.store(true, std::sync::atomic::Ordering::Relaxed);
                w.msgs.push(format!("WARNING: No variant found with ID '{id}'"));
                Ok(vec![])
            }
            crate::dbmode::IdLookup::NoMappings => {
                db.include_failed.store(true, std::sync::atomic::Ordering::Relaxed);
                w.msgs.push(format!("WARNING: No mappings found for variant '{id}'"));
                Ok(vec![])
            }
        }
    }

    /// Parser::SPDI
    fn parse_spdi(&mut self, line: &str, w: &mut Warn) -> Vec<Vf> {
        let spdi: String = line.chars().filter(|c| !c.is_whitespace()).collect();
        let db = self.db.clone().expect("db");
        match crate::dbinput::spdi(&db, &spdi) {
            Ok(vf) => post_process(vec![vf], self.minimal),
            Err(msg) => {
                w.msgs.push(format!(
                    "WARNING: Unable to parse SPDI notation '{spdi}'\n{}",
                    crate::dbinput::exception(&msg, &["Bio::EnsEMBL::Variation::DBSQL::VariationFeatureAdaptor::fetch_by_spdi_notation"])
                ));
                vec![]
            }
        }
    }

    /// Parser::CAID: a failed lookup dies, as Perl's does.
    fn parse_caid(&mut self, line: &str, w: &mut Warn) -> Result<Vec<Vf>, String> {
        let caid: String = line.chars().filter(|c| !c.is_whitespace()).collect();
        let db = self.db.clone().expect("db");
        let vfs = db.lookup_caid(&caid).map_err(|m| crate::dbinput::exception(&m, &["Bio::EnsEMBL::Variation::DBSQL::VariationFeatureAdaptor::fetch_all_by_caid"]).trim_start_matches('\n').to_string())?;
        if vfs.is_empty() {
            db.include_failed.store(true, std::sync::atomic::Ordering::Relaxed);
            w.msgs.push(format!("WARNING: No variants found for CAid '{caid}'"));
            return Ok(vec![]);
        }
        Ok(post_process(vfs, self.minimal))
    }

    /// Parser::HGVS
    fn parse_hgvs(&mut self, line: &str, w: &mut Warn) -> Vec<Vf> {
        let hgvs: String = line.chars().filter(|c| !c.is_whitespace()).collect();
        if hgvs.contains(['[', ']']) {
            w.msgs.push(format!("WARNING: Unable to parse HGVS notation '{hgvs}'\n"));
            return vec![];
        }
        let db = self.db.clone().expect("db");
        let max = self.max_sv_size;
        // the core_type group first, then the other; NM_/XM_ notations
        // skip the core
        let groups: &[bool] = if db.opts.otherfeatures { &[true, false] } else { &[false, true] };
        let mut found: Vec<Vf> = Vec::new();
        let mut errors: Vec<crate::dbinput::HgvsErr> = Vec::new();
        for &of in groups {
            if !of && (hgvs.contains("NM_") || hgvs.contains("XM_")) {
                continue;
            }
            match crate::dbinput::hgvs(&db, &hgvs, self.ambiguous_hgvs, self.lookup_ref, max, of) {
                Ok(v) => found.extend(v),
                Err(e) => {
                    if !errors.iter().any(|x| x.text() == e.text()) {
                        errors.push(e);
                    }
                }
            }
            if !found.is_empty() {
                break;
            }
        }
        let res = if !found.is_empty() || errors.is_empty() { Ok(found) } else { Err(errors) };
        match res {
            Ok(mut vfs) if !vfs.is_empty() => {
                if regex::Regex::new(r":[cnp]\.").unwrap().is_match(&hgvs) && !regex::Regex::new(r"^(ENS|[NX][CGMRP]_|LRG_)").unwrap().is_match(&hgvs) {
                    let r = hgvs.split(':').next().unwrap_or("");
                    w.msgs.push(format!(
                        "WARNING: Possible invalid use of gene or protein identifier '{r}' as HGVS reference; {}",
                        if self.ambiguous_hgvs { format!("{hgvs} may resolve to multiple genomic locations") } else { "most likely transcript will be selected".to_string() }
                    ));
                }
                for v in vfs.iter_mut() {
                    v.variation_name = Some(hgvs.clone());
                    v.line = Some(vec![hgvs.clone()]);
                }
                post_process(vfs, self.minimal)
            }
            Ok(_) => vec![],
            Err(errs) => {
                let size = format!("Region requested must be smaller than {max}");
                let detail = if matches!(&errs[0], crate::dbinput::HgvsErr::Throw(m) if *m == size) {
                    format!("MSG: {size}. This value can be adjusted with --max_sv_size.")
                } else {
                    errs.iter().map(|e| e.text()).collect::<Vec<_>>().join("\n")
                };
                w.msgs.push(format!("WARNING: Unable to parse HGVS notation '{hgvs}'\n{detail}"));
                vec![]
            }
        }
    }

    fn parse_region(&mut self, line: &str) -> Vec<Vf> {
        let region = line.trim();
        let Some((chr, start, end, strand, allele)) = region_regex_match(region) else { return vec![] };
        let allele = allele.to_ascii_uppercase();
        let strand = if strand.map(|s| s.contains('-')).unwrap_or(false) { -1 } else { 1 };
        let mut vf = Vf { chr, start, end, strand, variation_name: Some(region.to_string()), line: Some(vec![region.to_string()]), ..Default::default() };
        if allele.chars().all(|c| "ACGTN-".contains(c)) {
            let n = end - start + 1;
            let r = if n > 0 { "N".repeat(n as usize) } else { "-".into() };
            vf.allele_string = format!("{r}/{allele}");
        } else {
            let Some(so) = sv_so_term(&allele) else { return vec![] };
            vf.sv = Some(SvInfo { class_so_term: so.into(), ..Default::default() });
        }
        post_process(vec![vf], self.minimal)
    }

    fn parse_vcf(&mut self, line: &str, w: &mut Warn) -> Result<Vec<Vf>, String> {
        let record: Vec<String> = split_line(line, &self.delimiter).iter().map(|s| s.to_string()).collect();
        if record.len() < 5 {
            return Ok(vec![]);
        }
        let r_raw = record[3].clone();
        let alts_raw: Vec<String> = if record[4].is_empty() { vec![] } else { record[4].split(',').map(String::from).collect() };
        let info_raw = record.get(7).cloned().unwrap_or_default();
        let mut info: BTreeMap<String, Option<String>> = BTreeMap::new();
        for kv in info_raw.split(';') {
            let mut it = kv.splitn(3, '=');
            let k = it.next().unwrap_or("").to_string();
            let v = it.next().map(String::from);
            info.insert(k, v);
        }
        let all = format!("{}{}", r_raw, alts_raw.concat());
        let is_sv = !all.bytes().all(|b| b"ACGT".contains(&b))
            && (info.contains_key("SVTYPE") || {
                let j = alts_raw.join(",");
                sv_alt_regex(&j)
            });
        if is_sv {
            return Ok(self.parse_vcf_sv(record, &info, w));
        }
        let chr = record[0].clone();
        let mut start: i64 = record[1].parse().unwrap_or(i64::MIN);
        let mut end = start + r_raw.len() as i64 - 1;
        let mut chr = chr;
        let mut alts = alts_raw.clone();
        let mut r = r_raw.clone();
        let mut non_variant = false;
        if alts.first().map(|a| a == ".").unwrap_or(true) {
            if self.allow_non_variant {
                non_variant = true;
            } else {
                return Ok(vec![]);
            }
        }
        if self.gp {
            match info.get("GP").cloned().flatten() {
                Some(gp) if gp.contains(':') => {
                    let (c, s) = gp.split_once(':').unwrap();
                    chr = c.to_string();
                    start = s.parse().unwrap_or(i64::MIN);
                    end = start;
                }
                _ => {
                    w.skipped.push((self.line_number, line.to_string(), "No GP flag found in INFO column".into()));
                    return Ok(vec![]);
                }
            }
        }
        let original: Vec<String> = std::iter::once(r.clone()).chain(alts.iter().cloned()).collect();
        let is_indel = alts.iter().any(|a| a.starts_with('D') || a.starts_with('I') || a.len() != r.len());
        if alts.len() > 1 {
            if is_indel {
                let firsts: std::collections::HashSet<char> = std::iter::once(&r)
                    .chain(alts.iter())
                    .filter(|a| !a.contains('*'))
                    .filter_map(|a| a.chars().next())
                    .collect();
                if firsts.len() == 1 {
                    r = if r.len() > 1 { r[1..].to_string() } else { "-".into() };
                    start += 1;
                    alts = alts
                        .into_iter()
                        .map(|a| {
                            if a.contains('*') {
                                a
                            } else if a.len() > 1 {
                                a[1..].to_string()
                            } else {
                                "-".into()
                            }
                        })
                        .collect();
                }
            }
        } else if is_indel && r.chars().next() == alts[0].chars().next() {
            r = if r.len() > 1 { r[1..].to_string() } else { "-".into() };
            alts[0] = if alts[0].len() > 1 { alts[0][1..].to_string() } else { "-".into() };
            start += 1;
        }
        let ids: Vec<&str> = record[2].split(';').collect();
        let vf = Vf {
            chr,
            start,
            end,
            strand: 1,
            allele_string: if non_variant { r.clone() } else { format!("{}/{}", r, alts.join("/")) },
            nontrimmed_allele_string: Some(if non_variant { original[0].clone() } else { original.join("/") }),
            variation_name: ids.first().filter(|s| !s.is_empty()).map(|s| s.to_string()),
            line: Some(record.clone()),
            non_variant,
            ..Default::default()
        };
        if !self.individual.is_empty() || !self.individual_zyg.is_empty() {
            let changed: Vec<String> = std::iter::once(r.clone()).chain(alts.iter().cloned()).collect();
            let map: BTreeMap<String, String> = original.iter().cloned().zip(changed).collect();
            let mut outv = vec![];
            for v in post_process(vec![vf], self.minimal) {
                if !self.individual.is_empty() {
                    outv.extend(self.individual_vfs(v, &map, &record, &r_raw, &alts_raw)?);
                } else {
                    outv.extend(self.individual_zyg_vf(v, &map, &record, &r_raw, &alts_raw)?);
                }
            }
            return Ok(outv);
        }
        Ok(post_process(vec![vf], self.minimal))
    }

    /// get_samples_genotypes(include, non_ref_only)
    fn sample_genotypes(&self, record: &[String], include: &[String], r: &str, alts: &[String], non_ref_only: bool) -> BTreeMap<String, String> {
        let mut out = BTreeMap::new();
        let formats: Vec<&str> = record.get(8).map(|f| f.split(':').collect()).unwrap_or_default();
        let Some(gi) = formats.iter().position(|f| *f == "GT") else { return out };
        let alleles: Vec<&str> = std::iter::once(r).chain(alts.iter().map(|s| s.as_str())).collect();
        for (i, s) in self.samples.iter().enumerate() {
            if !include.contains(s) {
                continue;
            }
            let Some(col) = record.get(9 + i) else { continue };
            let gt = col.split(':').nth(gi).unwrap_or("");
            if non_ref_only && is_all_ref(gt) {
                continue;
            }
            let phased = gt.contains('|');
            let parts: Vec<&str> = if phased { gt.split('|').collect() } else { gt.split('/').collect() };
            let tr: Vec<String> = parts
                .iter()
                .filter(|p| **p != ".")
                .map(|p| p.parse::<usize>().ok().and_then(|n| alleles.get(n)).map(|s| s.to_string()).unwrap_or_default())
                .collect();
            let t = tr.join(if phased { "|" } else { "/" });
            if t.is_empty() || t == "0" {
                continue;
            }
            out.insert(s.clone(), t);
        }
        out
    }

    fn include_list(&self, given: &[String]) -> Result<Vec<String>, String> {
        if given.first().map(|s| s.eq_ignore_ascii_case("all")).unwrap_or(false) {
            return Ok(self.samples.clone());
        }
        for s in given {
            if !self.samples.contains(s) {
                return Err(format!(
                    "Sample IDs given ({}) do not match samples from VCF ({})",
                    given.join(","),
                    self.samples.join(",")
                ));
            }
        }
        Ok(given.to_vec())
    }

    fn individual_vfs(&self, vf: Vf, map: &BTreeMap<String, String>, record: &[String], r_raw: &str, alts_raw: &[String]) -> Result<Vec<Vf>, String> {
        let include = self.include_list(&self.individual)?;
        let gts = self.sample_genotypes(record, &include, r_raw, alts_raw, !self.allow_non_variant);
        let r = vf.allele_string.split('/').next().unwrap_or("").to_string();
        let mut out = vec![];
        for ind in &include {
            let Some(gt) = gts.get(ind) else { continue };
            let bits: Vec<String> = gt.split(['|', '/', '\\']).map(|b| map.get(b).cloned().unwrap_or_default()).collect();
            let phased = gt.contains('|');
            let mut c = vf.clone();
            let mut non_ref: Vec<String> = vec![];
            for b in &bits {
                if *b != r && !b.contains('*') && !non_ref.contains(b) {
                    non_ref.push(b.clone());
                }
            }
            if !non_ref.is_empty() {
                c.allele_string = format!("{}/{}", r, non_ref.join("/"));
            } else {
                c.allele_string = r.clone();
                c.hom_ref = true;
                if self.process_ref_homs {
                    c.allele_string = format!("{r}/{r}");
                } else {
                    c.non_variant = true;
                }
            }
            c.phased = self.phased || phased;
            c.genotype = Some(bits);
            c.individual = Some(ind.clone());
            out.push(c);
        }
        Ok(out)
    }

    fn individual_zyg_vf(&self, mut vf: Vf, map: &BTreeMap<String, String>, record: &[String], r_raw: &str, alts_raw: &[String]) -> Result<Vec<Vf>, String> {
        let include = self.include_list(&self.individual_zyg)?;
        let gts = self.sample_genotypes(record, &include, r_raw, alts_raw, !self.allow_non_variant);
        let r = vf.allele_string.split('/').next().unwrap_or("").to_string();
        let n = include.len();
        for ind in &include {
            let Some(gt) = gts.get(ind) else { continue };
            let bits: Vec<String> = gt.split(['|', '/', '\\']).map(|b| map.get(b).cloned().unwrap_or_default()).collect();
            let non_ref = bits.iter().any(|b| *b != r && !b.contains('*'));
            if !non_ref {
                vf.hom_ref_samples.insert(ind.clone());
                if n == 1 {
                    vf.allele_string = format!("{r}/{r}");
                    vf.unique_ind = true;
                }
            }
            vf.genotype_ind.insert(ind.clone(), bits);
            vf.sample_order.push(ind.clone());
        }
        Ok(vec![vf])
    }

    fn parse_vcf_sv(&mut self, mut record: Vec<String>, info: &BTreeMap<String, Option<String>>, w: &mut Warn) -> Vec<Vf> {
        while record.len() < 8 {
            record.push(".".into());
        }
        for i in 5..8 {
            if record[i].is_empty() {
                record[i] = ".".into();
            }
        }
        let ref_ = record[3].clone();
        let alts: Vec<String> = record[4].split(',').map(String::from).collect();
        let raw_start: i64 = record[1].parse().unwrap_or(i64::MIN);
        let altj = alts.join(",");
        let sym = info.contains_key("SVTYPE") || altj.contains(['<', '[', ']', '>']);
        let start = if sym || alts.iter().any(|a| a.len() != ref_.len()) { raw_start + 1 } else { raw_start };
        let get = |k: &str| info.get(k).cloned().flatten();
        let mut end = if let Some(svlen) = get("SVLEN") {
            let l: i64 = svlen.split(',').next().unwrap_or("0").parse().unwrap_or(0);
            start + l.abs() - 1
        } else if let Some(e) = get("END") {
            e.parse().unwrap_or(start)
        } else if sym {
            start
        } else {
            raw_start + ref_.len() as i64 - 1
        };
        let mut alt = alts.join("/");
        let mut typ = alt.clone();
        if let Some(t) = get("SVTYPE") {
            let a = alt.trim_start_matches('<');
            let known = ["DEL", "INS", "DUP", "INV", "CNV", "CN"].iter().any(|p| a.starts_with(p));
            if !known {
                typ = t;
            }
        }
        let mut skip = false;
        let so = match sv_so_term(&typ) {
            Some(s) => s.to_string(),
            None => {
                let abbrev = typ.clone();
                w.skipped.push((self.line_number, record.join(" "), format!("{abbrev} is not a supported structural variant type")));
                skip = true;
                typ.clone()
            }
        };
        let mut breakends = vec![];
        if so.contains("breakpoint") {
            if get("END").is_some() {
                // END is ignored for breakends
                end = if sym { start } else { raw_start + ref_.len() as i64 - 1 };
            }
            if let Some(chr2) = get("CHR2") {
                if let Some(pos2) = get("END2").or(get("END")) {
                    alt = if alt.eq_ignore_ascii_case("<BND>") || alt.eq_ignore_ascii_case("BND") { "N".into() } else { format!("{alt}/N") };
                    alt = format!("{alt}[{chr2}:{pos2}[");
                }
            }
            if !(alt.starts_with('.') || alt.ends_with('.')) {
                alt = format!("{ref_}/{alt}");
            }
            breakends = parse_breakends(&alt);
        }
        let mut tandem = None;
        if !so.contains("breakpoint") && so.contains("tandem") {
            if let Some(svlen) = get("SVLEN") {
                let mut u: Vec<&str> = Vec::new();
                for x in svlen.split(',') {
                    if !u.contains(&x) {
                        u.push(x);
                    }
                }
                if u.len() > 1 {
                    w.msgs.push(format!(
                        "WARNING: found tandem repeats with different references per alternative allele: SVLEN={svlen}; only using reference with largest size"
                    ));
                }
                let m = u.iter().map(|x| perl_num(x)).fold(f64::NEG_INFINITY, f64::max);
                end = start + m as i64 - 1;
            }
            tandem = Some(Box::new(crate::variant::TandemReq { typ: typ.clone(), info: info.clone() }));
        }
        let cipos = get("CIPOS");
        let ciend = get("CIEND");
        let ci = |v: &Option<String>, idx: usize| v.as_ref().and_then(|s| s.split(',').nth(idx)).and_then(|x| x.parse::<i64>().ok());
        let (outer_start, inner_start) = (ci(&cipos, 0).map(|d| start + d), ci(&cipos, 1).map(|d| start + d));
        let (inner_end, outer_end) = (ci(&ciend, 0).map(|d| end + d), ci(&ciend, 1).map(|d| end + d));
        if (start > end || (get("SVLEN").is_none() && get("END").is_none())) && so.to_ascii_lowercase().contains("del") {
            w.skipped.push((self.line_number, record.join(" "), "deletion looks incomplete".into()));
            skip = true;
        }
        let ids: Vec<&str> = record[2].split(';').collect();
        let vf = Vf {
            chr: record[0].clone(),
            start,
            end,
            strand: 1,
            allele_string: alt,
            variation_name: ids.first().filter(|s| !s.is_empty()).map(|s| s.to_string()),
            line: Some(record.clone()),
            vep_skip: skip,
            sv: Some(SvInfo {
                class_so_term: so,
                inner_start: inner_start.or(Some(start)),
                outer_start: outer_start.or(Some(start)),
                inner_end: inner_end.or(Some(end)),
                outer_end: outer_end.or(Some(end)),
                breakends,
                tandem,
            }),
            ..Default::default()
        };
        // tandem repeats are post-processed once their alleles are known
        if vf.sv.as_ref().is_some_and(|s| s.tandem.is_some()) {
            return vec![vf];
        }
        post_process(vec![vf], self.minimal)
    }
}

fn is_all_ref(gt: &str) -> bool {
    // /^(0[\\\|\/]?)+$/
    if gt.is_empty() {
        return false;
    }
    let b = gt.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] != b'0' {
            return false;
        }
        i += 1;
        if i < b.len() && matches!(b[i], b'\\' | b'|' | b'/') {
            i += 1;
        }
    }
    true
}

/// `[<\[\]][^\*]+[>\]\[]|^\.\w+|\w+\.$`
fn sv_alt_regex(s: &str) -> bool {
    let b = s.as_bytes();
    for (i, &c) in b.iter().enumerate() {
        if matches!(c, b'<' | b'[' | b']') {
            // need at least one non-* char then a closing char
            let mut j = i + 1;
            let mut n = 0;
            while j < b.len() && b[j] != b'*' {
                if n > 0 && matches!(b[j], b'>' | b']' | b'[') {
                    return true;
                }
                n += 1;
                j += 1;
            }
        }
    }
    let wc = |c: u8| c.is_ascii_alphanumeric() || c == b'_';
    if b.len() >= 2 && b[0] == b'.' && wc(b[1]) {
        return true;
    }
    if b.len() >= 2 && b[b.len() - 1] == b'.' && wc(b[b.len() - 2]) {
        return true;
    }
    false
}

/// StructuralVariationFeature::get_breakends (VCF breakend notation).
pub fn parse_breakends(allele_string: &str) -> Vec<Breakend> {
    let mut out = vec![];
    for a in allele_string.split('/').skip(1) {
        // t[p[  t]p]  ]p]t  [p[t
        let (open, close) = match (a.find('['), a.find(']')) {
            (Some(i), _) => (i, '['),
            (None, Some(i)) => (i, ']'),
            _ => continue,
        };
        let rest = &a[open + 1..];
        let Some(j) = rest.find(close) else { continue };
        let pos = &rest[..j];
        let Some((chr, p)) = pos.rsplit_once(':') else { continue };
        let inner_first = open == 0;
        out.push(Breakend {
            string: a.to_string(),
            chr: chr.to_string(),
            pos: p.parse().unwrap_or(0),
            inner_first,
            inner_second: close == ']',
            allele: Some(a.to_string()),
        });
    }
    out
}

/// SO variant class (Utils::Sequence::SO_variation_class).
pub fn so_variation_class(allele_string: &str) -> &'static str {
    let parts: Vec<&str> = allele_string.split('/').collect();
    let single = |a: &str| a.len() == 1 && a.as_bytes()[0].is_ascii_uppercase();
    if parts.len() > 1 && parts.iter().all(|a| single(a)) {
        return "SNV";
    }
    let word = |a: &str| !a.is_empty() && a.bytes().all(|b| b.is_ascii_uppercase());
    if parts.len() > 1 {
        let (r, alts) = (parts[0], &parts[1..]);
        if r == "-" {
            if alts.iter().all(|a| word(a) || a.contains("INS")) {
                return "insertion";
            }
        } else if word(r) {
            if alts.iter().all(|a| a.contains('-') || a.contains("DEL")) {
                return "deletion";
            }
            if alts.iter().all(|a| word(a)) {
                return if alts.iter().all(|a| a.len() == r.len()) { "substitution" } else { "indel" };
            }
        }
    }
    "sequence_alteration"
}

/// Display term used by `var_class` ("SNP" for SNVs).
pub fn var_class_display(so: &str) -> &'static str {
    match so {
        "SNV" => "SNP",
        "insertion" => "insertion",
        "deletion" => "deletion",
        "substitution" => "substitution",
        "indel" => "indel",
        _ => "sequence_alteration",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Config;

    fn rec(r: &str, a: &str) -> Vf {
        let cfg = Config::default();
        let mut p = InputParser::new(&cfg, Format::Vcf, "\t");
        let mut w = Warn { msgs: vec![], skipped: vec![] };
        p.parse(&format!("1\t100\t.\t{r}\t{a}\t.\t.\t."), &mut w).unwrap().remove(0)
    }

    #[test]
    fn normalisation() {
        let v = rec("AT", "A");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 101, "T/-"));
        let v = rec("A", "AT");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 100, "-/T"));
        let v = rec("ATG", "AG");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 101, "T/-"));
        let v = rec("ATG", "ACG");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (100, 102, "ATG/ACG"));
        let v = rec("ATT", "A,AT");
        assert_eq!((v.start, v.end, v.allele_string.as_str()), (101, 102, "TT/-/T"));
        assert_eq!(so_variation_class("T/-"), "deletion");
        assert_eq!(so_variation_class("-/T"), "insertion");
        assert_eq!(so_variation_class("A/G"), "SNV");
        assert_eq!(so_variation_class("TT/-/T"), "sequence_alteration");
        assert_eq!(so_variation_class("AT/GC"), "substitution");
        assert_eq!(so_variation_class("AT/GCC"), "indel");
    }

    #[test]
    fn formats() {
        assert_eq!(check_format(&["1", "100", ".", "A", "T"]), Some(Format::Vcf));
        assert_eq!(check_format(&["1", "100", "100", "A/T", "+"]), Some(Format::Ensembl));
        assert_eq!(check_format(&["1:100-100:1/A"]), Some(Format::Region));
        assert_eq!(check_format(&["NC_000001.11:99:A:T"]), Some(Format::Spdi));
        assert_eq!(check_format(&["ENST00000123:c.100A>T"]), Some(Format::Hgvs));
        assert_eq!(check_format(&["rs123"]), Some(Format::Id));
    }
}
