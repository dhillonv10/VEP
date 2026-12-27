//! Port of Bio::EnsEMBL::VEP::Runner / BaseRunner / InputBuffer and the
//! validation half of Parser: set up annotation sources, read and buffer
//! input, annotate buffers in parallel, write output, warnings and stats.

use crate::annotation::{self, ChromIndex};
use crate::config::{mask_paths, Config};
use crate::fasta::Genome;
use crate::json::J;
use crate::of::{self, ChromCtx, HeaderInfo, OutCfg, OutFmt, VfAnn, Vis};
use crate::stats::{RunInfo, Stats};
use crate::transcript::{TrSeqs, Transcript};
use crate::variant::{trim_sequences, Vf};
use crate::vcf::{self, Format, InputParser, Warn};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::{Arc, OnceLock};

const MAX_NOT_ORDERED_VARIANTS: usize = 100;
const MAX_NOT_ORDERED_VARIANTS_DISTANCE: i64 = 100;

pub struct ChromData {
    pub index: ChromIndex,
    pub seqs: Vec<OnceLock<Arc<TrSeqs>>>,
    pub regs: crate::regfeat::RegIndex,
}

/// One annotation source as reported in headers (custom_info).
#[derive(Clone, Debug)]
pub struct SourceInfo {
    pub short_name: String,
    pub file: String,
    pub format: String,
    pub typ: String,
    pub fields: Vec<String>,
    pub summary_stats: Vec<String>,
    pub field_descriptions: HashMap<String, String>,
    pub reciprocal: bool,
}

/// BaseVEP::warning_msg: de-duplicated, written to the warnings file and STDERR.
pub struct Warner {
    path: Option<String>,
    fh: Option<BufWriter<File>>,
    seen: HashSet<String>,
    quiet: bool,
    pub skipped: Vec<(usize, String, String)>,
    /// Runner::internalise_warnings (variant_recoder): warnings are kept
    /// here instead of being written
    pub capture: Option<Vec<String>>,
}

impl Warner {
    fn new(cfg: &Config) -> Warner {
        let path = match cfg.s("warning_file") {
            Some(f) if f.eq_ignore_ascii_case("stderr") => None,
            Some(f) => Some(f.to_string()),
            None => Some(format!("{}_warnings.txt", cfg.s("output_file").unwrap_or("vep"))),
        };
        Warner { path, fh: None, seen: HashSet::new(), quiet: cfg.on("quiet"), skipped: vec![], capture: None }
    }

    pub fn warn(&mut self, text: &str) {
        let mut t = text.to_string();
        if !t.to_lowercase().starts_with("warn") {
            t = format!("WARNING: {t}");
        }
        if !t.ends_with('\n') {
            t.push('\n');
        }
        let key = {
            let k = t.trim_end_matches('\n');
            match k.rfind("line ") {
                Some(i) if k[i + 5..].bytes().all(|b| b.is_ascii_digit()) && i + 5 < k.len() => k[..i].to_string(),
                _ => t.clone(),
            }
        };
        if !self.seen.insert(key) {
            return;
        }
        if let Some(c) = self.capture.as_mut() {
            c.push(t);
            return;
        }
        match &self.path {
            Some(p) => {
                if self.fh.is_none() {
                    if let Ok(f) = File::create(p) {
                        self.fh = Some(BufWriter::new(f));
                    }
                }
                if let Some(fh) = self.fh.as_mut() {
                    // flushed as written, as Perl's: a process abort keeps them
                    let _ = fh.write_all(t.as_bytes());
                    let _ = fh.flush();
                }
                if !self.quiet {
                    eprint!("{t}");
                }
            }
            None => eprint!("{t}"),
        }
    }

    /// BaseVEP::skipped_variant_msg
    pub fn skipped(&mut self, desc: &str, line_number: usize, line: Option<&str>) {
        let mut msg = desc.to_string();
        if let Some(l) = line {
            let mut l = collapse(l);
            if l.chars().count() > 50 {
                l = format!("{}...", l.chars().take(46).collect::<String>());
            }
            msg = format!("({l}): {msg}");
        }
        let msg = format!("line {line_number} skipped {msg}");
        self.warn(&format!("WARNING: {msg}"));
        self.skipped.push((line_number, line.unwrap_or("").to_string(), desc.to_string()));
    }

    fn finish(&mut self) {
        if let Some(fh) = self.fh.as_mut() {
            let _ = fh.flush();
        }
    }
}

fn collapse(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    let mut ws = false;
    for c in s.chars() {
        if c.is_whitespace() {
            if !ws {
                o.push(' ');
            }
            ws = true;
        } else {
            o.push(c);
            ws = false;
        }
    }
    o
}

/// Perl's scalar(localtime) as Bio::EnsEMBL::Utils::Exception prints it:
/// "Sat Dec 26 06:51:32 2026" (UTC here).
pub fn localtime_string() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
    let t = get_time();
    let (y, m, d) = (&t[0..4], t[5..7].parse::<usize>().unwrap_or(1), t[8..10].parse::<u32>().unwrap_or(1));
    const MON: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    const DAY: [&str; 7] = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"];
    let wd = DAY[(secs.div_euclid(86400).rem_euclid(7)) as usize];
    format!("{wd} {} {:>2} {} {y}", MON[m - 1], d, &t[11..19])
}

/// Utils::get_time: "YYYY-MM-DD HH:MM:SS" (UTC).
pub fn get_time() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
    let days = secs.div_euclid(86400);
    let rem = secs.rem_euclid(86400);
    // civil_from_days (Howard Hinnant)
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!("{:04}-{:02}-{:02} {:02}:{:02}:{:02}", y, m, d, rem / 3600, (rem % 3600) / 60, rem % 60)
}

/// One `--custom` specification (AnnotationSourceAdaptor::get_all_custom).
#[derive(Clone, Debug, Default)]
pub struct CustomSpec {
    pub file: String,
    pub short_name: String,
    pub format: String,
    pub typ: String,
    pub coords: bool,
    pub fields: Vec<String>,
    pub overlap_cutoff: f64,
    pub reciprocal: bool,
    pub distance: Option<i64>,
    pub same_type: bool,
    pub num_records: String,
    pub summary_stats: Vec<String>,
    pub gff_type: String,
}

pub fn parse_custom(s: &str) -> Result<CustomSpec, String> {
    const VALID: &[&str] = &[
        "file", "format", "short_name", "fields", "type", "overlap_cutoff", "reciprocal", "distance", "coords", "same_type",
        "num_records", "summary_stats", "gff_type",
    ];
    let mut h: HashMap<String, String> = HashMap::new();
    let mut fields: Vec<String> = vec![];
    if s.contains('=') {
        let mut invalid = vec![];
        for p in s.split(',') {
            let mut kv = p.splitn(3, '=');
            let (k, v) = (kv.next(), kv.next());
            match (k, v) {
                (Some(k), Some(v)) => {
                    if !VALID.contains(&k) {
                        invalid.push(k.to_string());
                    }
                    h.insert(k.to_string(), v.to_string());
                }
                _ => return Err(format!("ERROR: Failed to parse parameter {p}; Please add <VALUE_OF_PARAMETER>={p}")),
            }
        }
        if !invalid.is_empty() {
            return Err(format!(
                "ERROR: The following options are not supported for custom annotations: {}\nLINE: --custom {s}",
                invalid.join(", ")
            ));
        }
    } else {
        let parts: Vec<&str> = s.split(',').collect();
        for (i, k) in ["file", "short_name", "format", "type", "coords"].iter().enumerate() {
            if let Some(v) = parts.get(i) {
                h.insert(k.to_string(), v.to_string());
            }
        }
        fields = parts.iter().skip(5).map(|x| x.to_string()).collect();
    }
    let file = h.get("file").cloned().ok_or_else(|| format!("ERROR: No file was added for custom annotation source.\nLINE: --custom {s}"))?;
    let format = h.get("format").cloned().ok_or_else(|| format!("ERROR: No format specified for custom annotation source.\nLINE: --custom {s}"))?;
    let truthy = |k: &str| h.get(k).is_some_and(|v| !v.is_empty() && v != "0");
    let mut spec = CustomSpec {
        short_name: h.get("short_name").cloned().filter(|x| !x.is_empty()).unwrap_or_else(|| {
            Path::new(&file).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or(file.clone())
        }),
        file,
        format: format.to_lowercase(),
        typ: h.get("type").cloned().filter(|x| !x.is_empty()).unwrap_or_else(|| "overlap".into()),
        coords: truthy("coords"),
        fields: vec![],
        overlap_cutoff: h.get("overlap_cutoff").and_then(|x| x.parse().ok()).unwrap_or(0.0),
        reciprocal: truthy("reciprocal"),
        distance: h.get("distance").and_then(|x| x.parse().ok()),
        same_type: truthy("same_type"),
        num_records: match h.get("num_records").map(|s| s.as_str()) {
            None => "50".into(),
            Some("all") => "inf".into(),
            Some(x) => x.into(),
        },
        summary_stats: vec![],
        gff_type: h.get("gff_type").cloned().unwrap_or_else(|| "transcript".into()),
    };
    if let Some(f) = h.get("fields").filter(|f| !f.is_empty()) {
        spec.fields = f.split('%').map(String::from).collect();
    }
    if !fields.is_empty() {
        spec.fields = fields;
    }
    if let Some(ss) = h.get("summary_stats").filter(|x| x.as_str() != "none" && !x.is_empty()) {
        let stats: Vec<String> = ss.split('%').map(String::from).collect();
        let bad: Vec<&String> = stats.iter().filter(|k| !["min", "max", "mean", "count", "sum"].contains(&k.as_str())).collect();
        if !bad.is_empty() {
            return Err(format!(
                "ERROR: The following summary statistics for custom annotations are not supported: {}. Available options are: min, max, mean, count, sum.\nLINE: --custom {s}",
                bad.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", ")
            ));
        }
        spec.summary_stats = stats;
    }
    Ok(spec)
}

fn open_maybe_gz(p: &str) -> Result<Box<dyn BufRead>, String> {
    if p == "-" || p.eq_ignore_ascii_case("STDIN") {
        return Ok(Box::new(BufReader::new(std::io::stdin())));
    }
    if !Path::new(p).exists() {
        return Err(format!("ERROR: File \"{p}\" does not exist"));
    }
    let mut f = File::open(p).map_err(|e| format!("ERROR: Could not open {p}: {e}"))?;
    let mut m = [0u8; 2];
    let n = f.read(&mut m).map_err(|e| e.to_string())?;
    let f = File::open(p).map_err(|e| e.to_string())?;
    if n == 2 && m == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

/// Parser::detect_format: (format, delimiter) from the first data line.
pub fn detect_format(lines: &[String]) -> Option<(Format, String)> {
    for l in lines {
        if l.starts_with('#') {
            continue;
        }
        let l = l.trim_end_matches(['\r', '\n']);
        let mut delim = "\t".to_string();
        if !l.contains('\t') {
            if l.contains("  ") {
                delim = " +".into();
            } else if l.contains(' ') {
                delim = " ".into();
            }
        }
        let data = vcf::split_line(l, &delim);
        if data.is_empty() {
            continue;
        }
        return vcf::check_format(&data).map(|f| (f, delim));
    }
    None
}

/// Expand `--chr 1-5,X` (Config.pm).
fn expand_chr_list(list: &[String]) -> Vec<String> {
    let mut out = vec![];
    for c in list {
        if let Some((a, b)) = c.split_once('-') {
            if let (Ok(x), Ok(y)) = (a.parse::<i64>(), b.parse::<i64>()) {
                for i in x..=y {
                    out.push(i.to_string());
                }
                continue;
            }
        }
        out.push(c.clone());
    }
    out
}

/// Feature types a GFF/GTF source skips, per region bin, for VEP's
/// warning on reading one.
pub struct GffSkips {
    name: String,
    bins: HashMap<String, std::collections::BTreeMap<i64, Vec<String>>>,
    seen: HashSet<(String, i64)>,
}

pub struct Runner {
    cfg: Config,
    oc: OutCfg,
    chroms: HashMap<String, ChromData>,
    valid_chroms: HashSet<String>,
    synonyms: HashMap<String, HashSet<String>>,
    genome: Option<Genome>,
    sources: Vec<SourceInfo>,
    pub warner: Warner,
    gff_skips: Vec<GffSkips>,
    stats: Stats,
    threads: usize,
    chr_filter: Vec<String>,
    max_sv_size: i64,
    cur_seq: Option<(String, Arc<Vec<u8>>)>,
    /// Last mate chromosome sequence loaded for breakend transcripts.
    mate_seq: Option<(String, Arc<Vec<u8>>)>,
    /// per chromosome: this buffer's regulatory region order
    reg_rank: HashMap<String, HashMap<i64, usize>>,
    cache: Option<CacheState>,
    variation: Option<crate::colocated::VariationCache>,
    /// the Ensembl databases outside --database mode (Perl's registry,
    /// when online): for ID/HGVS/SPDI/CAid input and --check_svs
    online_db: Option<Arc<crate::dbmode::DbMode>>,
    freq_filter: Option<crate::colocated::FreqFilter>,
    customs: Vec<crate::custom::CustomSource>,
    /// output written here instead of the output file (variant_recoder)
    sink: Option<Arc<std::sync::Mutex<Vec<u8>>>>,
}

/// Lines a Runner writes to a sink after each buffer when warnings were
/// captured: this prefix, then the warnings as a JSON array.
pub const VR_WARNINGS: &str = "\u{1}WARNINGS";
/// The same, for warnings after the last buffer.
pub const VR_WARNINGS_END: &str = "\u{1}ENDWARNINGS";

struct SinkWriter(Arc<std::sync::Mutex<Vec<u8>>>);

impl Write for SinkWriter {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// OutputFactory::get_custom_headers
fn custom_headers(sources: &[SourceInfo]) -> Vec<(String, String)> {
    let mut h: Vec<(String, String)> = Vec::new();
    let add = |h: &mut Vec<(String, String)>, id: String, desc: String, masked: &str| match h.iter_mut().find(|(n, _)| *n == id) {
        Some((_, d)) => {
            d.push(',');
            d.push_str(masked);
        }
        None => h.push((id, desc)),
    };
    for s in sources {
        let masked = crate::custom::masked(&s.file);
        add(&mut h, s.short_name.clone(), masked.clone(), &masked);
        for f in &s.fields {
            let id = format!("{}_{}", s.short_name, f);
            let desc = if f == "PC" {
                let def = if s.reciprocal {
                    "Percentage of minimum reciprocal overlap between input variant and reference variant"
                } else {
                    "Percentage of input variant covered by reference variant"
                };
                format!("{def} from {masked}")
            } else {
                let base = s.field_descriptions.get(f).cloned().unwrap_or_else(|| {
                    let mut c = f.chars();
                    match c.next() {
                        Some(x) => x.to_uppercase().collect::<String>() + c.as_str(),
                        None => String::new(),
                    }
                });
                format!("{base}. {f} field from {masked}")
            };
            add(&mut h, id, desc, &masked);
        }
        for st in &s.summary_stats {
            add(&mut h, format!("{}_{}", s.short_name, st), format!("{st} data from {masked}"), &masked);
        }
    }
    h
}

/// The resident part of a VEP cache.
struct CacheState {
    dir: crate::cache::CacheDir,
    /// chromosome -> region index -> transcripts (file order)
    loaded: HashMap<String, std::collections::BTreeMap<i64, Vec<Transcript>>>,
    /// chromosome -> region index -> regulatory features (--regulatory)
    reg_loaded: HashMap<String, std::collections::BTreeMap<i64, Vec<crate::regfeat::RegFeature>>>,
    regulatory: bool,
    /// regulatory regions of the previous buffer (still in VEP's memory)
    reg_prev: HashSet<(String, i64)>,
    /// loaded regions, least recently used first
    lru: std::collections::VecDeque<(String, i64)>,
    max_regions: usize,
    filter: Option<crate::filter::FilterSet>,
    gencode_basic: bool,
    gencode_primary: bool,
    source_type: String,
    all_refseq: bool,
    /// database mode with --merged: the core's and the otherfeatures
    /// database's transcripts are separate annotation sources
    db_merged: bool,
    /// database mode: VEP's in-memory regions of the last buffer, each with
    /// the generation of its transcript objects (db_lazy_domains)
    perl_regions: HashMap<(String, i64), u64>,
    perl_gen: u64,
    /// protein features as each transcript object's lazy load ordered them,
    /// by (generation, dbID, from the otherfeatures database)
    lazy_domains: HashMap<(u64, i64, bool), Arc<Vec<crate::cache::ProteinFeature>>>,
}

impl CacheState {
    fn new(dir: crate::cache::CacheDir, cfg: &Config) -> Result<CacheState, String> {
        let tf = cfg.list("transcript_filter");
        let filter = if tf.is_empty() { None } else { Some(crate::filter::FilterSet::new(&tf)?) };
        let source_type = if cfg.on("merged") {
            "merged"
        } else if cfg.on("refseq") {
            "refseq"
        } else {
            "ensembl"
        };
        let regulatory = cfg.on("regulatory") && dir.info.get("regulatory").is_some_and(|v| crate::perl::truthy(Some(v)));
        if regulatory {
            // AnnotationType::RegFeat::check_cell_types
            let avail: Vec<&str> = dir.info.get("cell_types").map(|s| s.split(',').collect()).unwrap_or_default();
            for ct in cfg.list("cell_type") {
                if !avail.contains(&ct.as_str()) {
                    return Err(format!(
                        "ERROR: Cell type \"{ct}\" unavailable; available cell types are:\n{}\n",
                        avail.join(",")
                    ));
                }
            }
        }
        Ok(CacheState {
            dir,
            loaded: HashMap::new(),
            reg_loaded: HashMap::new(),
            regulatory,
            reg_prev: HashSet::new(),
            lru: Default::default(),
            max_regions: 24,
            filter,
            gencode_basic: cfg.on("gencode_basic"),
            gencode_primary: cfg.on("gencode_primary"),
            source_type: source_type.to_string(),
            all_refseq: cfg.on("all_refseq"),
            db_merged: cfg.on("database") && cfg.on("merged"),
            perl_regions: HashMap::new(),
            perl_gen: 0,
            lazy_domains: HashMap::new(),
        })
    }

    /// AnnotationType::Transcript::filter_transcript and --transcript_filter.
    fn filter(&self, trs: Vec<Transcript>) -> Result<Vec<Transcript>, String> {
        let mut out = Vec::with_capacity(trs.len());
        for t in trs {
            let c = t.cache.as_ref().unwrap();
            if self.gencode_basic && !c.has_attrib("gencode_basic") {
                continue;
            }
            if self.gencode_primary && !c.has_attrib("gencode_primary") {
                continue;
            }
            if !self.all_refseq
                && (self.source_type == "refseq"
                    || (self.source_type == "merged" && c.source_cache.as_deref() == Some("RefSeq")))
            {
                let id = &t.id;
                let rs = regex_like_refseq(id)
                    || (t.chrom == "MT" && mt_refseq_id(id))
                    || c.display_xref.as_deref().is_some_and(|d| regex_like_refseq(d) || (d.len() == 4 && d.bytes().all(|b| b.is_ascii_digit())));
                if !rs {
                    continue;
                }
            }
            if let Some(f) = &self.filter {
                if !f.passes(&crate::filter::transcript_record(&t))? {
                    continue;
                }
            }
            out.push(t);
        }
        Ok(out)
    }
}

/// /^[A-Z]{2}\_\d+/
fn regex_like_refseq(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() >= 4 && b[0].is_ascii_uppercase() && b[1].is_ascii_uppercase() && b[2] == b'_' && b[3].is_ascii_digit()
}

/// /^\d{4}$|^(rna-)?[A-Z0-9]{3,}$/
fn mt_refseq_id(s: &str) -> bool {
    if s.len() == 4 && s.bytes().all(|b| b.is_ascii_digit()) {
        return true;
    }
    let r = s.strip_prefix("rna-").unwrap_or(s);
    r.len() >= 3 && r.bytes().all(|b| b.is_ascii_uppercase() || b.is_ascii_digit())
}

/// AnnotationType::Transcript::merge_features, for the transcripts of one
/// annotation source: one copy of each transcript (by dbID), HGNC ids
/// shared across transcripts of a symbol, and for a RefSeq or merged source
/// gene symbols shared across a gene's transcripts and one transcript per
/// stable id.
fn merge_features(trs: Vec<Transcript>, refseq: bool) -> Vec<Transcript> {
    // Perl's ||=: a value that is set and true
    fn truthy(v: &Option<String>) -> bool {
        v.as_deref().is_some_and(|s| !s.is_empty() && s != "0")
    }
    fn gene_key(t: &Transcript) -> String {
        let c = t.cache.as_ref().unwrap();
        c.gene_key.clone().or_else(|| t.gene_id.clone()).unwrap_or_default()
    }
    let mut seen = HashSet::new();
    let mut hgnc: HashMap<String, String> = HashMap::new();
    type Stuff = (Option<String>, Option<String>, Option<String>);
    let mut stuff: HashMap<String, Stuff> = HashMap::new();
    let mut out = Vec::new();
    for t in trs {
        let c = t.cache.as_ref().unwrap();
        if !seen.insert(c.db_id) {
            continue;
        }
        if let (Some(s), Some(h)) = (&t.symbol, &c.hgnc_id) {
            hgnc.insert(s.clone(), h.clone());
        }
        if refseq {
            let e = stuff.entry(gene_key(&t)).or_default();
            for (dst, src) in [(&mut e.0, &t.symbol), (&mut e.1, &c.symbol_source), (&mut e.2, &c.hgnc_id)] {
                if !truthy(dst) {
                    *dst = src.clone();
                }
            }
        }
        out.push(t);
    }
    for t in out.iter_mut() {
        let mut nc = (**t.cache.as_ref().unwrap()).clone();
        if let Some(h) = t.symbol.as_ref().and_then(|s| hgnc.get(s)) {
            nc.hgnc_id = Some(h.clone());
        }
        if refseq {
            if let Some(e) = stuff.get(&gene_key(t)) {
                if !truthy(&t.symbol) {
                    t.symbol = e.0.clone();
                }
                if !truthy(&nc.symbol_source) {
                    nc.symbol_source = e.1.clone();
                }
                if !truthy(&nc.hgnc_id) {
                    nc.hgnc_id = e.2.clone();
                }
            }
        }
        let c = t.cache.as_ref().unwrap();
        if c.hgnc_id != nc.hgnc_id || c.symbol_source != nc.symbol_source {
            t.cache = Some(Arc::new(nc));
        }
    }
    if !refseq {
        return out;
    }
    // one transcript per stable id: the one from source 'ensembl', else the
    // lowest dbID
    let mut by_id: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, t) in out.iter().enumerate() {
        by_id.entry(t.id.clone()).or_default().push(i);
    }
    let mut keep = vec![false; out.len()];
    let mut done = HashSet::new();
    for t in &out {
        if !done.insert(t.id.clone()) {
            continue;
        }
        let all = &by_id[&t.id];
        let k = if all.len() == 1 {
            all[0]
        } else if let Some(&e) = all.iter().find(|&&i| out[i].source == "ensembl") {
            e
        } else {
            *all.iter().min_by_key(|&&i| out[i].cache.as_ref().unwrap().db_id).unwrap()
        };
        keep[k] = true;
    }
    // @new is in the order of first appearance of each stable id
    let mut firsts: Vec<(usize, usize)> = Vec::new();
    let mut seen_id = HashSet::new();
    for (i, t) in out.iter().enumerate() {
        if seen_id.insert(t.id.clone()) {
            let k = (0..out.len()).find(|&k| keep[k] && out[k].id == t.id).unwrap();
            firsts.push((i, k));
        }
    }
    let mut slots: Vec<Option<Transcript>> = out.into_iter().map(Some).collect();
    firsts.into_iter().map(|(_, k)| slots[k].take().unwrap()).collect()
}

impl Runner {
    pub fn new(mut cfg: Config) -> Result<Runner, String> {
        let init_warnings = cfg.runner_init();
        let mut warner = Warner::new(&cfg);
        for w in init_warnings {
            warner.warn(&w);
        }
        let mut cache: Option<CacheState> = None;
        let mut dbmode: Option<Arc<crate::dbmode::DbMode>> = None;
        if cfg.on("database") {
            let db = crate::dbmode::DbMode::shared(&cfg)?;
            // BaseRunner::setup_db_connection
            if let Some(a) = db.core.assembly() {
                if let Some(ca) = cfg.s("assembly").filter(|ca| *ca != a) {
                    return Err(format!(
                        "ERROR: Assembly version specified by --assembly ({ca}) and assembly version in coord_system table ({a}) do not match\n\n You can use --offline to avoid a database connection entirely\n"
                    ));
                }
                cfg.set("assembly", &a);
            }
            if cfg.on("check_frequency") && db.var.is_some() && cfg.on("check_existing") {
                return Err("ERROR: --check_frequency is not supported using database variation annotation source".into());
            }
            if cfg.on("nearest") {
                warner.warn("WARNING: --nearest is not currently compatible with database annotation type");
            }
            if !cfg.on("no_update_check") && !cfg.on("quiet") {
                let dir = cfg.str_or("dir", ".").to_string();
                if let Some(w) = db.release_notice(Path::new(&dir), !cfg.on("offline")) {
                    eprint!("{w}");
                }
            }
            // a local copy without a regulation database annotates no
            // regulatory features, where the Ensembl server would
            if cfg.on("regulatory") && !db.has_funcgen() && db.local_core.is_some() && !cfg.on("quiet") {
                let sp = crate::dbmode::species_alias(cfg.str_or("species", "homo_sapiens"));
                eprintln!(
                    "WARNING: --regulatory: no regulation (funcgen) database is installed for {sp}, so no regulatory features will be reported; add one with: vep-rs db install --species {sp} --regulatory"
                );
            }
            cache = Some(CacheState::new(crate::cache::CacheDir::from_db(db.clone()), &cfg)?);
            dbmode = Some(db);
        }
        let mut variation: Option<crate::colocated::VariationCache> = None;
        let mut freq_filter: Option<crate::colocated::FreqFilter> = None;
        if cfg.on("cache") {
            let root = cfg.s("dir_cache").or(cfg.s("dir")).unwrap_or(".").to_string();
            let cd = crate::cache::CacheDir::open(&crate::cache::CacheOpts {
                root_dir: root.clone(),
                species: cfg.s("species").unwrap_or("homo_sapiens").to_string(),
                cache_version: cfg.s("cache_version").or(cfg.s("db_version")).unwrap_or(of::API_VERSION).to_string(),
                version_is_default: cfg.s("cache_version").is_none() && cfg.s("db_version").is_none(),
                assembly: cfg.s("assembly").map(|s| s.to_string()),
                refseq: cfg.on("refseq"),
                merged: cfg.on("merged"),
            })?;
            // the version found, when it fell back to the newest installed
            if cfg.s("cache_version").is_none() && cfg.s("db_version").is_none() {
                let leaf = cd.dir.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
                if let Some(v) = leaf.split('_').next().filter(|v| *v != of::API_VERSION && v.parse::<u32>().is_ok()) {
                    cfg.set("cache_version", v);
                }
            }
            if let Some(a) = &cd.assembly {
                if cfg.s("assembly").is_none() {
                    cfg.set("assembly", a);
                    // plugins are created before VEP reads the cache info
                    cfg.set("_assembly_from_cache", "1");
                }
            }
            if cfg.s("fasta").is_none() && !cfg.on("no_fasta") {
                if let Some(f) = cd.fasta() {
                    cfg.set("fasta", &f.to_string_lossy());
                    if cfg.on("verbose") {
                        eprintln!("Auto-detected FASTA file in cache directory");
                    }
                }
            }
            if cfg.s("synonyms").is_none() {
                if let Some(f) = cd.synonyms_file() {
                    cfg.set("synonyms", &f.to_string_lossy());
                }
            }
            if !cfg.on("no_update_check") && !cfg.on("quiet") {
                let ver: u32 = cfg.s("cache_version").or(cfg.s("db_version")).unwrap_or(of::API_VERSION).parse().unwrap_or(0);
                let species = cfg.s("species").unwrap_or("homo_sapiens");
                let how = format!("vep-rs install --cache --species {species} --assembly {}", cd.assembly.as_deref().unwrap_or("ASSEMBLY"));
                // --offline runs stay off the network; they still warn from the last check
                if let Some(w) = crate::ensdb::release_notice(Path::new(&root), ver, "the VEP cache", &how, !cfg.on("offline")) {
                    eprint!("{w}");
                }
            }
            cache = Some(CacheState::new(cd, &cfg)?);
        }
        let compat = cfg.on("gff_vep_compat");
        // annotation sources
        let mut sources = Vec::new();
        let mut customs: Vec<crate::custom::CustomSource> = Vec::new();
        let mut all_trs: Vec<Transcript> = Vec::new();
        let mut valid_chroms = HashSet::new();
        let mut gff_skips: Vec<GffSkips> = Vec::new();
        for c in cfg.list("custom") {
            let spec = parse_custom(&c)?;
            if cfg.on("no_remote") && (spec.file.starts_with("http://") || spec.file.starts_with("ftp://")) {
                return Err("ERROR: Access to remote data files disabled".into());
            }
            match spec.format.as_str() {
                "gff" | "gtf" => {
                    let t0 = std::time::Instant::now();
                    let (trs, st) = annotation::load(Path::new(&spec.file), compat)?;
                    if compat && !st.skipped_bins.is_empty() {
                        // VEP warns as its region scans meet the records
                        gff_skips.push(GffSkips { name: spec.short_name.clone(), bins: st.skipped_bins.clone(), seen: HashSet::new() });
                    }
                    if cfg.on("verbose") {
                        eprintln!("Loaded {} transcripts from {} in {:.1}s", st.transcripts, spec.file, t0.elapsed().as_secs_f64());
                    }
                    valid_chroms.extend(st.seqnames.iter().cloned());
                    all_trs.extend(trs);
                    sources.push(SourceInfo {
                        short_name: spec.short_name.clone(),
                        file: spec.file.clone(),
                        format: spec.format.clone(),
                        typ: spec.typ.clone(),
                        fields: spec.fields.clone(),
                        summary_stats: spec.summary_stats.clone(),
                        field_descriptions: HashMap::new(),
                        reciprocal: spec.reciprocal,
                    });
                }
                "vcf" | "bed" | "bigwig" => {
                    let syn: HashMap<String, Vec<String>> = match cfg.s("synonyms") {
                        Some(f) => read_synonyms(f)?.into_iter().map(|(k, v)| (k, v.into_iter().collect())).collect(),
                        None => HashMap::new(),
                    };
                    let src = crate::custom::CustomSource::open(spec.clone(), cfg.on("custom_multi_allelic"), syn)?;
                    sources.push(SourceInfo {
                        short_name: spec.short_name.clone(),
                        file: spec.file.clone(),
                        format: spec.format.clone(),
                        typ: spec.typ.clone(),
                        fields: spec.fields.clone(),
                        summary_stats: spec.summary_stats.clone(),
                        field_descriptions: src.field_descriptions.clone(),
                        reciprocal: spec.reciprocal,
                    });
                    customs.push(src);
                }
                f => return Err(format!("ERROR: Unknown or unsupported format {f}")),
            }
        }
        if cfg.on("custom") && cfg.s("fasta").is_none() && !cfg.on("cache") && !cfg.on("database") {
            return Err("ERROR: Cannot use GFF/GTF annotation without a FASTA file (see --fasta)".into());
        }
        // --transcript_filter (and the option sets that add one, such as
        // --exclude_predicted), as AnnotationType::Transcript applies it
        let tfilters = cfg.list("transcript_filter");
        if !tfilters.is_empty() {
            let fs = crate::filter::FilterSet::new(&tfilters)?;
            let mut kept = Vec::with_capacity(all_trs.len());
            for t in all_trs {
                if fs.passes(&crate::filter::transcript_record(&t))? {
                    kept.push(t);
                }
            }
            all_trs = kept;
        }
        let mut by_chrom: HashMap<String, Vec<Transcript>> = HashMap::new();
        for t in all_trs {
            by_chrom.entry(t.chrom.clone()).or_default().push(t);
        }
        if let Some(c) = &cache {
            for ch in &c.dir.valid_chromosomes {
                valid_chroms.insert(ch.clone());
                by_chrom.entry(ch.clone()).or_default();
            }
        }
        let chroms = by_chrom
            .into_iter()
            .map(|(k, v)| {
                let index = ChromIndex::new(v);
                let n = index.transcripts.len();
                (k, ChromData { index, seqs: (0..n).map(|_| OnceLock::new()).collect(), regs: Default::default() })
            })
            .collect();
        let genome = match (cfg.s("fasta"), &dbmode) {
            (Some(f), _) => Some(Genome::open(Path::new(f))?),
            // --database: sequence from the core database's slices
            (None, Some(db)) => {
                let d = db.clone();
                Some(Genome::from_loader(db.core.names().to_vec(), db.core.lengths(), Arc::new(move |c: &str| d.core.chrom_seq(c))))
            }
            (None, None) => None,
        };
        // offline checks (Runner::post_setup_checks)
        if cfg.on("offline") && genome.is_none() {
            if cfg.on("hgvs") || cfg.on("hgvsc") || cfg.on("hgvsp") || cfg.on("hgvsg") {
                return Err("ERROR: Cannot generate HGVS coordinates (--hgvs and --hgvsg) in offline mode without a FASTA file (see --fasta)".into());
            }
            if cfg.on("check_ref") {
                return Err("ERROR: Cannot check reference sequences (--check_ref) without a FASTA file (see --fasta)".into());
            }
            if cfg.on("lookup_ref") {
                return Err("ERROR: Cannot look up reference sequences (--lookup_ref) without a FASTA file (see --fasta)".into());
            }
        }
        if cfg.on("lrg") && cfg.on("offline") {
            return Err("ERROR: Cannot map to LRGs in offline mode".into());
        }
        let synonyms = match cfg.s("synonyms") {
            Some(f) => read_synonyms(f)?,
            None => HashMap::new(),
        };
        let custom_headers = custom_headers(&sources);
        let threads = cfg
            .int("fork")
            .or(cfg.int("threads"))
            .map(|x| x.max(1) as usize)
            .unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
        let (plugin_set, plugin_warns) = crate::plugins::PluginSet::load(&cfg)?;
        for w in plugin_warns {
            warner.warn(&w);
        }
        for (k, v) in &plugin_set.failed_config {
            cfg.set(k, v);
        }
        for p in &plugin_set.plugins {
            for (k, v) in p.config_set() {
                cfg.set(k, &v);
            }
        }
        // the cache's annotation sources come after the plugins, whose
        // constructors may switch on check_existing, sift and the like
        if let Some(cd) = cache.as_ref().map(|c| &c.dir) {
            // check_sift_polyphen
            for (tool, lc) in [("SIFT", "sift"), ("PolyPhen", "polyphen")] {
                if cfg.on(lc) && cd.info.get(lc).map(|v| v.is_empty() || v == "0").unwrap_or(true) {
                    if cfg.on("everything") || cfg.on("safe") {
                        if !cfg.on("quiet") {
                            eprintln!("{} - INFO: disabling {tool}", get_time());
                        }
                        cfg.set(lc, "0");
                    } else {
                        return Err(format!("ERROR: {tool} not available\n"));
                    }
                }
            }
            if cfg.on("af_gnomad") && !cfg.on("everything") && cfg.on("check_existing") && !cd.variation_cols.is_empty() && cd.db.is_none()
                && !cd.variation_cols.iter().any(|c| c == "gnomADe")
            {
                return Err("ERROR: gnomAD data is not available in this cache\n".into());
            }
            if cfg.on("check_frequency") && !cd.variation_cols.is_empty() && cd.db.is_none() {
                freq_filter = Some(crate::colocated::FreqFilter::new(&cfg, &cd.variation_cols)?);
            }
            if let (true, Some(db)) = (cfg.on("check_existing"), cd.db.clone().filter(|d| d.var.is_some())) {
                variation = Some(crate::colocated::VariationCache::from_db(
                    db,
                    cfg.s("failed").and_then(crate::config::perl_num).unwrap_or(0.0),
                    cfg.on("exclude_null_alleles"),
                    cfg.on("no_check_alleles"),
                ));
            } else if cfg.on("check_existing") && !cd.variation_cols.is_empty() {
                variation = Some(crate::colocated::VariationCache::new(
                    cd.dir.clone(),
                    cd.variation_cols.clone(),
                    cfg.s("failed").and_then(crate::config::perl_num).unwrap_or(0.0),
                    cfg.on("exclude_null_alleles"),
                    cfg.on("no_check_alleles"),
                ));
            }
        }
        // ProteinSeqs and the like turn forking off
        let threads = if plugin_set.plugins.iter().any(|p| p.sequential()) { 1 } else { threads };
        // a plugin that wants regulatory or motif features turns --regulatory on
        let wants_reg = plugin_set.plugins.iter().any(|p| {
            p.feature_types().iter().any(|t| {
                let t = t.to_lowercase();
                t.contains("motif") || t.contains("regulatory")
            })
        });
        if wants_reg && !cfg.on("regulatory") {
            cfg.set("regulatory", "1");
            if let Some(c) = cache.as_mut() {
                c.regulatory = c.dir.info.get("regulatory").is_some_and(|v| crate::perl::truthy(Some(v)));
            }
        }
        let oc = OutCfg::new(&cfg, custom_headers, std::sync::Arc::new(plugin_set), false);
        let chr_filter = expand_chr_list(&cfg.list("chr"));
        let max_sv_size = cfg.int("max_sv_size").unwrap_or(10_000_000);
        Ok(Runner {
            cfg,
            oc,
            chroms,
            valid_chroms,
            synonyms,
            genome,
            sources,
            warner,
            gff_skips,
            stats: Stats::default(),
            threads,
            chr_filter,
            max_sv_size,
            cur_seq: None,
            mate_seq: None,
            reg_rank: HashMap::new(),
            cache,
            variation,
            online_db: None,
            freq_filter,
            customs,
            sink: None,
        })
    }

    /// get_output_header_info version_data, sorted by key.
    fn version_data(&self) -> Vec<(String, String)> {
        let mut v: Vec<(String, String)> = Vec::new();
        if let Some(c) = &self.cache {
            for (k, val) in &c.dir.version_data {
                if !v.iter().any(|(x, _)| x == k) {
                    v.push((k.clone(), val.clone()));
                }
            }
        }
        v.sort();
        v
    }

    /// Database mode with --domains: the order of each transcript's protein
    /// features depends on when VEP lazy-loads it (Core::
    /// group_protein_features). This replays VEP's per-buffer walk: regions
    /// kept from the last buffer, then new ones (fresh transcript objects),
    /// their transcripts filtered by the buffer's span, merged per source,
    /// and each one with an overlapping variant lazy-loaded once per object.
    fn db_lazy_domains(&mut self, vfs: &[Vf]) {
        if !self.oc.domains || self.cache.as_ref().is_none_or(|c| c.dir.db.is_none()) {
            return;
        }
        let ud = self.oc.up.max(self.oc.down);
        let (up, down) = (self.oc.up, self.oc.down);
        let mut spans_all: Vec<Vec<(String, i64, i64)>> = Vec::new();
        let mut pos: Vec<(String, i64, i64)> = Vec::new();
        for vf in vfs.iter().filter(|v| !v.vep_skip) {
            let mut spans = vec![(vf.chr.clone(), vf.start, vf.end)];
            for b in of::sv_breakends(vf) {
                spans.push((b.chr.clone(), b.pos, b.pos));
            }
            spans_all.push(spans.into_iter().filter_map(|(c, s, e)| Some((self.chrom_key(&c)?, s, e))).collect());
        }
        for vf in vfs {
            if let Some(k) = self.chrom_key(&vf.chr) {
                pos.push((k, vf.start.min(vf.end), vf.start.max(vf.end)));
            }
        }
        let cache = self.cache.as_mut().unwrap();
        let db = cache.dir.db.clone().unwrap();
        if db.opts.no_prefetch {
            return;
        }
        // get_all_regions_by_InputBuffer
        let mut order: Vec<(String, i64)> = Vec::new();
        let mut min_max: HashMap<String, (i64, i64)> = HashMap::new();
        for spans in spans_all {
            for (k, s, e) in spans {
                let mm = min_max.entry(k.clone()).or_insert((10_000_000_000, 0));
                mm.0 = mm.0.min(s);
                mm.1 = mm.1.max(e);
                for r in cache.dir.regions(s, e, ud) {
                    if !order.iter().any(|(x, y)| *x == k && *y == r) {
                        order.push((k.clone(), r));
                    }
                }
            }
        }
        // cached regions keep their objects; the others are loaded afresh
        let mut gens: Vec<((String, i64), u64)> = Vec::new();
        let (cached, fresh): (Vec<_>, Vec<_>) = order.iter().cloned().partition(|k| cache.perl_regions.contains_key(k));
        for k in cached {
            let g = cache.perl_regions[&k];
            gens.push((k, g));
        }
        for k in fresh {
            cache.perl_gen += 1;
            gens.push((k, cache.perl_gen));
        }
        let refseq_all = db.opts.otherfeatures;
        let mut assign: HashMap<(i64, bool), Arc<Vec<crate::cache::ProteinFeature>>> = HashMap::new();
        for source in [false, true] {
            let mut seen = HashSet::new();
            for ((chr, r), g) in &gens {
                let Some(trs) = cache.loaded.get(chr).and_then(|m| m.get(r)) else { continue };
                let (lo, hi) = min_max[chr];
                for t in trs {
                    let c = t.cache.as_ref().unwrap();
                    let of = refseq_all || c.source_cache.as_deref() == Some("RefSeq");
                    if of != source || t.end < lo - ud || t.start > hi + ud || !seen.insert(c.db_id) {
                        continue;
                    }
                    let (fs, fe) = if t.strand == 1 { (t.start - up, t.end + down) } else { (t.start - down, t.end + up) };
                    if !pos.iter().any(|(pc, s, e)| pc == chr && *s <= fe && *e >= fs) {
                        continue;
                    }
                    let res = cache
                        .lazy_domains
                        .entry((*g, c.db_id, of))
                        .or_insert_with(|| Arc::new(db.order_domains(of, &c.protein_features)))
                        .clone();
                    assign.insert((c.db_id, of), res);
                }
            }
        }
        let live: HashSet<u64> = gens.iter().map(|(_, g)| *g).collect();
        cache.lazy_domains.retain(|(g, _, _), _| live.contains(g));
        cache.perl_regions = gens.into_iter().collect();
        for cd in self.chroms.values_mut() {
            for t in cd.index.transcripts.iter_mut() {
                let Some(c) = t.cache.as_ref() else { continue };
                let of = refseq_all || c.source_cache.as_deref() == Some("RefSeq");
                if let Some(pf) = assign.get(&(c.db_id, of)) {
                    let mut nc = (**c).clone();
                    nc.protein_features = (**pf).clone();
                    t.cache = Some(Arc::new(nc));
                }
            }
        }
    }

    /// AnnotationSource::get_all_features_by_InputBuffer for the cache:
    /// make the transcripts of every cache region this buffer touches
    /// resident, dropping the others (clean_cache).
    fn load_cache_regions(&mut self, vfs: &[Vf]) -> Result<(), String> {
        if self.cache.is_none() {
            return Ok(());
        }
        let ud = self.oc.up.max(self.oc.down);
        let keys: Vec<(Option<String>, i64, i64)> = vfs
            .iter()
            .filter(|v| !v.vep_skip)
            .flat_map(|vf| {
                let mut v = vec![(self.chrom_key(&vf.chr), vf.start, vf.end)];
                for b in of::sv_breakends(vf) {
                    v.push((self.chrom_key(&b.chr), b.pos, b.pos));
                }
                v
            })
            .collect();
        let cache = self.cache.as_mut().unwrap();
        if cache.regulatory {
            // RegFeat regions (up_down_size 0) in buffer order; those kept
            // in memory from the previous buffer come first
            let mut order: Vec<(String, i64)> = Vec::new();
            for (k, s, e) in &keys {
                let Some(k) = k else { continue };
                for r in cache.dir.regions(*s, *e, 0) {
                    if !order.iter().any(|(c, x)| c == k && *x == r) {
                        order.push((k.clone(), r));
                    }
                }
            }
            let (mut first, rest): (Vec<_>, Vec<_>) = order.iter().cloned().partition(|x| cache.reg_prev.contains(x));
            first.extend(rest);
            self.reg_rank.clear();
            for (i, (c, r)) in first.into_iter().enumerate() {
                self.reg_rank.entry(c).or_default().insert(r, i);
            }
            cache.reg_prev = order.into_iter().collect();
        }
        let mut want: HashMap<String, Vec<i64>> = HashMap::new();
        for (k, s, e) in keys {
            let Some(k) = k else { continue };
            let w = want.entry(k).or_default();
            for r in cache.dir.regions(s, e, ud) {
                if !w.contains(&r) {
                    w.push(r);
                }
            }
        }
        // VEP's clean_cache keeps only this buffer's regions; we keep the
        // most recently used ones too (the vis filter makes the extra
        // transcripts invisible), so unsorted input does not reparse files.
        let mut changed: HashSet<String> = HashSet::new();
        for (chr, regs) in &want {
            for &r in regs {
                cache.lru.retain(|(c, x)| !(c == chr && *x == r));
                cache.lru.push_back((chr.clone(), r));
                let have = cache.loaded.get(chr).is_some_and(|m| m.contains_key(&r));
                if !have {
                    let trs = cache.dir.load_region(chr, r)?;
                    let trs = cache.filter(trs)?;
                    cache.loaded.entry(chr.clone()).or_default().insert(r, trs);
                    if cache.regulatory {
                        let mut regs = cache.dir.load_reg_region(chr, r, !self.cfg.list("cell_type").is_empty())?;
                        for (i, f) in regs.iter_mut().enumerate() {
                            f.occ = vec![(r, i)];
                        }
                        cache.reg_loaded.entry(chr.clone()).or_default().insert(r, regs);
                    }
                    changed.insert(chr.clone());
                }
            }
        }
        let keep = cache.max_regions.max(want.values().map(|v| v.len()).sum());
        while cache.lru.len() > keep {
            let (c, r) = cache.lru.pop_front().unwrap();
            if let Some(m) = cache.reg_loaded.get_mut(&c) {
                m.remove(&r);
            }
            if let Some(m) = cache.loaded.get_mut(&c) {
                m.remove(&r);
                changed.insert(c);
            }
        }
        for chr in changed {
            let regs = cache.loaded.get(&chr);
            let all: Vec<Transcript> = regs.map(|m| m.values().flatten().cloned().collect()).unwrap_or_default();
            let trs = if cache.db_merged {
                // database --merged: two annotation sources, the core's and
                // then the otherfeatures (RefSeq) one, merged separately
                let (rs, ens): (Vec<_>, Vec<_>) = all.into_iter().partition(|t| t.cache.as_ref().unwrap().source_cache.as_deref() == Some("RefSeq"));
                let mut v = merge_features(ens, false);
                v.extend(merge_features(rs, true));
                v
            } else {
                merge_features(all, matches!(cache.source_type.as_str(), "refseq" | "merged"))
            };
            let index = ChromIndex::new(trs);
            let n = index.transcripts.len();
            let regs = crate::regfeat::RegIndex::new(crate::regfeat::merge(
                cache.reg_loaded.get(&chr).map(|m| m.values().flatten().cloned().collect::<Vec<_>>()).unwrap_or_default(),
            ));
            self.chroms.insert(chr, ChromData { index, seqs: (0..n).map(|_| OnceLock::new()).collect(), regs });
        }
        Ok(())
    }

    fn have_chr(&self, vf: &mut Vf) -> bool {
        let c = vf.chr.clone();
        if self.valid_chroms.contains(&c) {
            return true;
        }
        for v in &self.valid_chroms {
            if self.synonyms.get(v).is_some_and(|s| s.contains(&c)) {
                return true;
            }
        }
        let tmp = c.strip_prefix("chr").or_else(|| c.strip_prefix("CHR")).or_else(|| c.strip_prefix("Chr")).unwrap_or(&c);
        if self.valid_chroms.contains(&format!("chr{c}")) || self.valid_chroms.contains(tmp) {
            return true;
        }
        if c == "M" && self.valid_chroms.contains("MT") {
            vf.chr = "MT".into();
            return true;
        }
        false
    }

    /// The annotation index name for a VF chromosome.
    fn chrom_key(&self, chr: &str) -> Option<String> {
        if self.chroms.contains_key(chr) {
            return Some(chr.to_string());
        }
        let mut cands: Vec<String> = vec![];
        if let Some(s) = self.synonyms.get(chr) {
            cands.extend(s.iter().cloned());
        }
        match chr {
            "MT" => cands.extend(["chrM".into(), "M".into(), "chrMT".into()]),
            "chrM" | "M" => cands.extend(["MT".into(), "chrMT".into()]),
            _ => {
                if let Some(s) = chr.strip_prefix("chr") {
                    cands.push(s.to_string());
                } else {
                    cands.push(format!("chr{chr}"));
                }
            }
        }
        cands.into_iter().find(|c| self.chroms.contains_key(c))
    }

    fn chrom_seq(&mut self, chr: &str) -> Option<Arc<Vec<u8>>> {
        if let Some((n, s)) = &self.cur_seq {
            if n == chr {
                return Some(s.clone());
            }
        }
        let g = self.genome.as_mut()?;
        let mut s = g.chrom(chr);
        if s.is_none() {
            if let Some(syns) = self.synonyms.get(chr) {
                for alt in syns {
                    s = g.chrom(alt);
                    if s.is_some() {
                        break;
                    }
                }
            }
        }
        if let Some(s) = &s {
            self.cur_seq = Some((chr.to_string(), s.clone()));
        }
        s
    }

    /// Parser::VCF::create_StructuralVariationFeatures, tandem branch:
    /// tandem repeats whose alleles can be spelled out from RUS/RUC/RB
    /// become sequence VariationFeatures.
    fn expand_tandem_repeats(&mut self, vfs: Vec<Vf>, w: &mut Warn) -> Vec<Vf> {
        let mut out = Vec::with_capacity(vfs.len());
        for vf in vfs {
            let Some(req) = vf.sv.as_ref().and_then(|s| s.tandem.as_ref()) else {
                out.push(vf);
                continue;
            };
            let line = vf.line.clone().unwrap_or_default();
            let mut ref_ = line.get(3).cloned().unwrap_or_default();
            let allele_string = if self.genome.is_some() {
                // a FASTA-backed slice; out-of-range sub-slices keep REF
                if let Some(seq) = self.chrom_seq(&vf.chr) {
                    let len = seq.len() as i64;
                    if vf.start >= 1 && vf.start <= len && vf.end >= vf.start && vf.end <= len {
                        ref_ = String::from_utf8_lossy(&seq[(vf.start - 1) as usize..vf.end as usize]).into_owned();
                    }
                }
                vcf::expand_tandem_repeat(&req.typ, &req.info, &ref_, self.max_sv_size, w)
            } else if self.cfg.on("offline") {
                w.msgs.push(
                    "WARNING: could not fetch sequence for tandem repeats; consequence calculation for tandem repeats is less precise when using --offline without --fasta\n"
                        .into(),
                );
                None
            } else {
                w.msgs.push("WARNING: could not fetch sequence for tandem repeat".into());
                None
            };
            match allele_string {
                Some(a) => {
                    let nv = Vf {
                        chr: vf.chr.clone(),
                        start: vf.start,
                        end: vf.end,
                        strand: 1,
                        allele_string: a,
                        variation_name: vf.variation_name.clone(),
                        line: vf.line.clone(),
                        line_number: vf.line_number,
                        record_id: vf.record_id,
                        ..Default::default()
                    };
                    out.extend(crate::variant::post_process(vec![nv], self.cfg.on("minimal")));
                }
                None => {
                    let mut vf = vf;
                    if let Some(s) = vf.sv.as_mut() {
                        s.tandem = None;
                    }
                    out.extend(crate::variant::post_process(vec![vf], self.cfg.on("minimal")));
                }
            }
        }
        out
    }

    /// Parser::validate_vf
    fn validate_vf(&mut self, vf: &mut Vf, raw_line: &str) -> bool {
        if vf.variation_name.as_deref().map(|s| s.is_empty()).unwrap_or(true) {
            vf.variation_name = Some(vf.default_name());
        }
        if !self.chr_filter.is_empty() && !self.chr_filter.contains(&vf.chr) {
            return false;
        }
        let ln = vf.line_number;
        if vf.start == i64::MIN || vf.end == i64::MIN {
            let f: Vec<&str> = raw_line.split('\t').collect();
            let msg = format!("Invalid start '{}' or end '{}' coordinate", f.get(1).unwrap_or(&""), f.get(2).unwrap_or(&""));
            self.warner.skipped(&msg, ln, Some(raw_line));
            return false;
        }
        if vf.start > vf.end + 1 {
            self.warner.skipped(&format!("start > end+1 : (START={}, END={})", vf.start, vf.end), ln, Some(raw_line));
            return false;
        }
        let len = vf.end - vf.start;
        if len > self.max_sv_size {
            self.warner.skipped(&format!("variant size ({len}) is bigger than --max_sv_size ({})", self.max_sv_size), ln, Some(raw_line));
            vf.vep_skip = true;
            // --json sets rest, which drops the variant outright
            if self.cfg.on("rest") {
                return false;
            }
        }
        if !self.have_chr(vf) {
            self.warner.skipped(
                &format!(
                    "Chromosome {} not found in annotation sources or synonyms; chromosome {} does not overlap any features",
                    vf.chr, vf.chr
                ),
                ln,
                Some(raw_line),
            );
            return false;
        }
        if vf.is_sv() {
            return true;
        }
        vf.allele_string = vf.allele_string.to_uppercase();
        if !vf.allele_string.bytes().any(|b| b"ACGTN-".contains(&b)) {
            self.warner.skipped(&format!("Invalid allele string {} or possible parsing error", vf.allele_string), ln, Some(raw_line));
            return false;
        }
        if vf.allele_string.starts_with("-/") && vf.start != vf.end + 1 {
            let name = vf.variation_name.as_ref().map(|n| format!("for variant ({n}) ")).unwrap_or_default();
            self.warner.skipped(
                &format!(
                    "Alleles look like an insertion ({}) but coordinates are not start = end + 1 (START={}, END={}) {name}",
                    vf.allele_string, vf.start, vf.end
                ),
                ln,
                Some(raw_line),
            );
            return false;
        }
        let alleles: Vec<String> = vf.allele_string.split('/').map(|a| a.replace('-', "")).collect();
        let ref_allele = alleles[0].clone();
        let alts: Vec<String> = alleles[1..].to_vec();
        if ref_allele.bytes().all(|b| b"ACGT".contains(&b)) && (vf.end - vf.start) + 1 != ref_allele.len() as i64 {
            self.warner.skipped(
                &format!(
                    "Length of reference allele ({} length {}) does not match coordinates {}-{}",
                    ref_allele,
                    ref_allele.len(),
                    vf.start,
                    vf.end
                ),
                ln,
                Some(raw_line),
            );
            return false;
        }
        if self.cfg.on("check_ref") {
            let ok = if ref_allele.is_empty() {
                true
            } else {
                match self.chrom_seq(&vf.chr.clone()) {
                    Some(s) => {
                        let r = crate::fasta::subseq(&s, vf.start, vf.end);
                        let r = if vf.strand < 0 { crate::seq::revcomp(&r) } else { r };
                        r.eq_ignore_ascii_case(&ref_allele)
                    }
                    None => {
                        self.warner.skipped(
                            &format!("Could not fetch sub-slice from {}:{}-{}({})", vf.chr, vf.start, vf.end, vf.strand),
                            ln,
                            Some(raw_line),
                        );
                        false
                    }
                }
            };
            if !ok {
                vf.check_ref_failed = true;
                self.warner.skipped(
                    &format!("Specified reference allele {ref_allele} does not match Ensembl reference allele"),
                    ln,
                    Some(raw_line),
                );
                return false;
            }
        } else if self.cfg.on("lookup_ref") {
            let r = if ref_allele.is_empty() {
                Some(String::new())
            } else {
                self.chrom_seq(&vf.chr.clone()).map(|s| {
                    let r = crate::fasta::subseq(&s, vf.start, vf.end);
                    if vf.strand < 0 { crate::seq::revcomp(&r) } else { r }
                })
            };
            match r {
                Some(r) => {
                    let mut all = vec![r];
                    all.extend(alts);
                    vf.allele_string = all.iter().map(|a| if a.is_empty() { "-".to_string() } else { a.clone() }).collect::<Vec<_>>().join("/");
                }
                None => {
                    self.warner.skipped(
                        &format!("Could not fetch reference allele for {}:{}-{}({})", vf.chr, vf.start, vf.end, vf.strand),
                        ln,
                        Some(raw_line),
                    );
                    return false;
                }
            }
        }
        true
    }

    /// Write the output to `sink` instead of a file, keeping warnings for
    /// the sink too (Runner::internalise_warnings).
    pub fn with_sink(mut self, sink: Arc<std::sync::Mutex<Vec<u8>>>) -> Self {
        self.sink = Some(sink);
        self.warner.capture = Some(Vec::new());
        self
    }

    /// The captured warnings so far, as a sink line.
    fn flush_captured(&mut self, out: &mut Box<dyn Write>) -> Result<(), String> {
        self.flush_captured_as(out, VR_WARNINGS)
    }

    fn flush_captured_as(&mut self, out: &mut Box<dyn Write>, prefix: &str) -> Result<(), String> {
        let Some(c) = self.warner.capture.as_mut() else { return Ok(()) };
        if c.is_empty() {
            return Ok(());
        }
        let j = J::A(c.drain(..).map(J::S).collect());
        out.write_all(format!("{prefix}{}\n", j.to_string()).as_bytes()).map_err(|e| e.to_string())
    }

    pub fn run(mut self) -> Result<(), String> {
        let start_time = get_time();
        let t0 = std::time::Instant::now();
        let input_file = self.cfg.s("input_file").map(|s| s.to_string());
        let input_data = self.cfg.s("input_data").map(|s| s.to_string());
        let mut reader: Box<dyn BufRead> = match (&input_data, &input_file) {
            (Some(d), _) => Box::new(std::io::Cursor::new(d.clone().into_bytes())),
            (None, Some(f)) => open_maybe_gz(f)?,
            (None, None) => Box::new(BufReader::new(std::io::stdin())),
        };
        // peek lines for format detection
        let mut pending: std::collections::VecDeque<String> = Default::default();
        let mut fmt_name = self.cfg.str_or("format", "guess").to_lowercase();
        let mut delimiter = self.cfg.s("delimiter").map(|s| s.to_string());
        if ["guess", "detect", "auto"].contains(&fmt_name.as_str()) {
            if input_file.as_deref().is_some_and(|f| f == "-" || f.eq_ignore_ascii_case("stdin")) && input_data.is_none() {
                return Err("Cannot detect format from STDIN - specify format with --format [format]".into());
            }
            let mut buf = String::new();
            loop {
                buf.clear();
                let n = reader.read_line(&mut buf).map_err(|e| e.to_string())?;
                if n == 0 {
                    break;
                }
                let l = buf.trim_end_matches(['\n']).to_string();
                let is_data = !l.starts_with('#');
                pending.push_back(l);
                if is_data {
                    break;
                }
            }
            let (f, d) = detect_format(&pending.iter().cloned().collect::<Vec<_>>()).ok_or("ERROR: Can't detect input format")?;
            fmt_name = f.name().to_string();
            if delimiter.is_none() {
                delimiter = Some(d);
            }
            self.cfg.set("format", &fmt_name);
        }
        let format = Format::from_name(&fmt_name).ok_or_else(|| format!("ERROR: Unknown or unsupported input format '{fmt_name}'"))?;
        let delim = delimiter.unwrap_or_else(|| "\t".into());
        self.cfg.set("delimiter", &delim);
        if format == Format::Region {
            // Parser::Region: needs a reference and always looks it up
            if self.cfg.on("offline") && self.cfg.s("fasta").is_none() {
                return Err("ERROR: Cannot use Region format in offline mode without a FASTA file".into());
            }
            if self.cfg.on("check_ref") {
                return Err("ERROR: Region format is not compatible with --check_ref".into());
            }
            self.cfg.set("lookup_ref", "1");
        }
        let mut parser = InputParser::new(&self.cfg, format, &delim);
        // the parsers that look variants up need the database
        let db_format = match format {
            Format::Id => Some("ID"),
            Format::Hgvs => Some("HGVS"),
            Format::Spdi => Some("SPDI"),
            Format::Caid => Some("CAid"),
            _ => None,
        };
        if format == Format::Id && self.oc.plugins.localid {
            // LocalID redefines the ID parser to read its own file
            parser.id_db = Some(crate::vcf::IdDb::new(self.oc.plugins.plugins.iter().find_map(|p| p.id_db())));
        } else if let Some(f) = db_format.filter(|_| self.cfg.on("offline")) {
            return Err(format!("ERROR: Cannot use {f} format in offline mode"));
        } else if db_format.is_some() {
            // the parser's database: the annotation one, or (with --cache)
            // a connection made for it as Perl's registry does
            parser.db = Some(self.online_db()?);
        }
        self.oc = OutCfg::new(&self.cfg, self.oc.custom_headers.clone(), self.oc.plugins.clone(), format == Format::Vcf);

        // output
        let out_name = self.cfg.str_or("output_file", "variant_effect_output.txt").to_string();
        let to_stdout = out_name.eq_ignore_ascii_case("stdout");
        if self.sink.is_none() && !to_stdout && Path::new(&out_name).exists() && !self.cfg.on("force_overwrite") {
            return Err(format!(
                "ERROR: Output file {out_name} already exists. Specify a different output file with --output_file or overwrite existing file with --force_overwrite"
            ));
        }
        let raw_out: Box<dyn Write> = if let Some(sk) = &self.sink {
            Box::new(SinkWriter(sk.clone()))
        } else if to_stdout {
            Box::new(std::io::stdout())
        } else {
            Box::new(File::create(&out_name).map_err(|e| format!("ERROR: Could not write to output file {out_name}: {e}"))?)
        };
        let mut out: Box<dyn Write> = match self.cfg.s("compress_output") {
            Some("gzip") | Some("bgzip") => Box::new(BufWriter::with_capacity(
                1 << 20,
                flate2::write::GzEncoder::new(raw_out, flate2::Compression::default()),
            )),
            Some(c) => return Err(format!("ERROR: {c} not found in path")),
            None => Box::new(BufWriter::with_capacity(1 << 20, raw_out)),
        };
        let stats_on = !self.cfg.on("no_stats");
        let mut header_done = false;
        let info_time = start_time.clone();
        let full_command = self.cfg.full_command.clone();

        let buffer_size = self.cfg.int("buffer_size").unwrap_or(5000).max(1) as usize;
        let vr_synonyms = self.oc.is_vr && self.oc.var_synonyms;
        let check_order = !self.cfg.on("no_check_variants_order") && !format.unsortable();
        let mut buffer: Vec<Vf> = Vec::new();
        let mut prev_chr: Option<String> = None;
        let mut prev_start = 0i64;
        let mut not_ordered = 0usize;
        let mut empty_run = 0usize;
        let mut line = String::new();
        let mut w = Warn { msgs: vec![], skipped: vec![] };
        loop {
            let l = if let Some(l) = pending.pop_front() {
                Some(l)
            } else {
                line.clear();
                let n = reader.read_line(&mut line).map_err(|e| e.to_string())?;
                if n == 0 { None } else { Some(line.trim_end_matches('\n').to_string()) }
            };
            let Some(l) = l else { break };
            let l = l.trim_end_matches('\r').to_string();
            if l.starts_with('#') {
                parser.header_line(&l);
                continue;
            }
            if !l.bytes().any(|b| b.is_ascii_alphanumeric() || b == b'_') {
                empty_run += 1;
                parser.line_number += 1;
                continue;
            }
            if empty_run > 0 {
                let ln = parser.line_number;
                self.warner.warn(&format!(
                    "Skipped {} empty line{} from line {}",
                    empty_run,
                    if empty_run > 1 { "s" } else { "" },
                    ln - empty_run + 1
                ));
                empty_run = 0;
            }
            let vfs = match parser.parse(&l, &mut w) {
                Ok(v) => v,
                Err(e) => {
                    // VEP prints the headers before it reads the first buffer
                    if !header_done {
                        self.write_header(&mut out, &parser, &info_time, &full_command)?;
                    }
                    return Err(e);
                }
            };
            let vfs = self.expand_tandem_repeats(vfs, &mut w);
            for m in w.msgs.drain(..) {
                self.warner.warn(&m);
            }
            for (ln, line, desc) in w.skipped.drain(..) {
                self.warner.skipped(&desc, ln, Some(&line));
            }
            for mut vf in vfs {
                let ok = self.validate_vf(&mut vf, &l);
                if !ok && !self.cfg.on("dont_skip") {
                    continue;
                }
                if !header_done {
                    self.write_header(&mut out, &parser, &info_time, &full_command)?;
                    header_done = true;
                }
                if check_order && not_ordered > MAX_NOT_ORDERED_VARIANTS {
                    return Err("Exiting the program. The input file appears to be unsorted. Please sort by chromosome and by location and re-submit.".into());
                }
                let chr_changed = prev_chr.as_ref().is_some_and(|p| *p != vf.chr);
                if chr_changed || buffer.len() >= buffer_size {
                    let b = std::mem::take(&mut buffer);
                    self.process_buffer(b, &mut out)?;
                    if chr_changed {
                        prev_start = 0;
                    }
                }
                if check_order {
                    let with_range = (prev_start - MAX_NOT_ORDERED_VARIANTS_DISTANCE).max(1);
                    let with_range = if prev_start - MAX_NOT_ORDERED_VARIANTS_DISTANCE < 0 { 1 } else { with_range };
                    if with_range > vf.start {
                        not_ordered += 1;
                    }
                }
                prev_start = vf.start;
                prev_chr = Some(vf.chr.clone());
                if vr_synonyms {
                    let syn = match (format == Format::Id, self.cache.as_ref().and_then(|c| c.dir.db.clone())) {
                        (true, Some(db)) => db.variation_synonyms(vf.variation_name.as_deref().unwrap_or(""))?,
                        _ => vec![],
                    };
                    vf.vr_synonyms = Some(syn);
                }
                buffer.push(vf);
                // variant_recoder: a buffer is processed as soon as it is
                // full, so its warnings go with its own lines
                if self.sink.is_some() && buffer.len() >= buffer_size {
                    let b = std::mem::take(&mut buffer);
                    self.process_buffer(b, &mut out)?;
                }
            }
        }
        if check_order && not_ordered > MAX_NOT_ORDERED_VARIANTS {
            return Err("Exiting the program. The input file appears to be unsorted. Please sort by chromosome and by location and re-submit.".into());
        }
        if !header_done {
            self.write_header(&mut out, &parser, &info_time, &full_command)?;
        }
        if !buffer.is_empty() {
            let b = std::mem::take(&mut buffer);
            self.process_buffer(b, &mut out)?;
        }
        self.flush_captured_as(&mut out, VR_WARNINGS_END)?;
        out.flush().map_err(|e| e.to_string())?;
        drop(out);
        // Runner::finish: each plugin's finish(), then the stats
        for p in &self.oc.plugins.plugins {
            p.finish()?;
        }
        if stats_on {
            let end_time = get_time();
            let info = RunInfo {
                species: self.cfg.str_or("species", "homo_sapiens").to_string(),
                command_opts: self.cfg.raw_opts.clone(),
                start_time,
                end_time,
                run_time: t0.elapsed().as_secs(),
                input: input_file.clone().unwrap_or_default(),
                output: out_name.clone(),
                sources: self
                    .cache
                    .iter()
                    .map(|c| match &c.dir.db {
                        Some(d) => format!("{} on {}", d.core_name, d.host),
                        None => format!("Cache: <kbd>{}</kbd>", c.dir.dir.display()),
                    })
                    .chain(self.sources.iter().map(|s| format!("Custom: {} ({})", s.file, s.typ)))
                    .collect(),
                lines_read: parser.line_number as u64,
                chr_lengths: self.genome.as_ref().map(|g| g.lengths()).unwrap_or_default(),
                sift: self.cfg.on("sift"),
                polyphen: self.cfg.on("polyphen"),
                regulatory: self.cfg.on("regulatory"),
                version_data: self.version_data(),
            };
            let root = self.cfg.s("stats_file").map(|s| s.to_string()).unwrap_or_else(|| format!("{out_name}_summary"));
            for (typ, on) in [("txt", self.cfg.on("stats_text")), ("html", self.cfg.on("stats_html"))] {
                if !on {
                    continue;
                }
                let name = stats_file_name(&root, typ);
                if Path::new(&name).exists() && !self.cfg.on("force_overwrite") {
                    return Err(format!(
                        "ERROR: Stats file {name} already exists. Specify a different output file with --stats_file, overwrite existing file with --force_overwrite or disable stats with --no_stats"
                    ));
                }
                let body = if typ == "txt" { self.stats.dump_text(&info) } else { self.stats.dump_html(&info) };
                std::fs::write(&name, body).map_err(|e| format!("ERROR: Could not write to stats file {name}: {e}"))?;
            }
        }
        if let Some(f) = self.cfg.s("skipped_variants_file") {
            let mut s = String::new();
            for (ln, line, desc) in &self.warner.skipped {
                s.push_str(&format!("{ln}\t{line}\t{desc}\n"));
            }
            std::fs::write(f, s).map_err(|e| e.to_string())?;
        }
        self.warner.finish();
        Ok(())
    }

    fn write_header(&self, out: &mut Box<dyn Write>, parser: &InputParser, time: &str, cmd: &str) -> Result<(), String> {
        let info = HeaderInfo {
            time: time.to_string(),
            full_command: cmd.to_string(),
            input_headers: parser.headers.clone(),
            version_data: self.version_data(),
            cache_dir: self.cache.as_ref().filter(|c| c.dir.db.is_none()).map(|c| c.dir.dir.display().to_string()),
            db: self.cache.as_ref().and_then(|c| c.dir.db.as_ref()).map(|d| (d.core_name.clone(), d.host.clone(), d.core.schema_version().unwrap_or_else(|| "?".into()))),
        };
        let lines = match self.oc.fmt {
            OutFmt::Json => vec![],
            OutFmt::Vcf => of::vcf_headers(&self.oc, &info),
            _ => of::tab_headers(&self.oc, &info),
        };
        for l in lines {
            out.write_all(l.as_bytes()).map_err(|e| e.to_string())?;
            out.write_all(b"\n").map_err(|e| e.to_string())?;
        }
        Ok(())
    }

    /// InputBuffer::split_variants (--minimal)
    fn split_variants(&self, vfs: Vec<Vf>) -> (Vec<Vf>, bool) {
        let n0 = vfs.len();
        let mut out: Vec<Vf> = Vec::with_capacity(n0);
        for vf in vfs {
            let parts: Vec<&str> = vf.allele_string.split('/').collect();
            if vf.is_sv() || parts.len() < 3 || parts.iter().any(|p| p.is_empty()) {
                out.push(vf);
                continue;
            }
            let orig_ref = parts[0].to_string();
            let mut tmp: Vec<Vf> = Vec::new();
            let mut changed = 0;
            let mut base = 1;
            let first_idx = out.len();
            let mut first_class: Option<String> = None;
            for alt in &parts[1..] {
                let (r, a, s, e, c) = trim_sequences(&orig_ref, alt, vf.start, vf.end, true);
                if c {
                    changed += 1;
                }
                let mut nv = vf.clone();
                nv.allele_string = format!("{r}/{a}");
                nv.start = s;
                nv.end = e;
                if tmp.is_empty() {
                    // the rejoin restores the first piece's coordinates, and
                    // its positions are recomputed from them
                    nv.split_coords = Some((vf.start, vf.end));
                    nv.original_allele_string = Some(vf.allele_string.clone());
                    nv.original_start = Some(vf.start);
                    nv.original_end = Some(vf.end);
                    nv.minimised = true;
                    nv.first = true;
                    first_class = Some(crate::vcf::var_class_display(&nv.class_so_term()).to_string());
                } else {
                    nv.merge_with = Some(first_idx);
                    nv.split_class = first_class.clone();
                    // the tab writer resets positions after the rejoin, so
                    // merged pieces are recomputed at the original
                    // coordinates too; the VCF and JSON writers reset first
                    if !self.cfg.on("vcf") && !self.cfg.on("json") {
                        nv.split_coords = Some((vf.start, vf.end));
                    }
                    nv.base_allele_number = base;
                    base += 1;
                }
                tmp.push(nv);
            }
            if changed > 0 {
                out.extend(tmp);
            } else {
                out.push(vf);
            }
        }
        let rejoin = out.len() != n0;
        (out, rejoin)
    }

    /// The skipped-feature-type warnings of the GFF/GTF region bins
    /// (1 Mb, with the up/downstream margin) this buffer makes VEP read.
    fn warn_gff_skips(&mut self, vfs: &[Vf], ud: i64) {
        let mut spans: Vec<(String, i64, i64)> = Vec::new();
        for vf in vfs.iter().filter(|v| !v.vep_skip) {
            spans.push((vf.chr.clone(), vf.start, vf.end));
            for b in of::sv_breakends(vf) {
                spans.push((b.chr.clone(), b.pos, b.pos));
            }
        }
        let mut msgs = Vec::new();
        for g in self.gff_skips.iter_mut() {
            for (c, s, e) in &spans {
                let Some(bins) = g.bins.get(c.as_str()) else { continue };
                let (lo, hi) = ((s - ud - 1).div_euclid(1_000_000), (e + ud - 1).div_euclid(1_000_000));
                for b in lo.max(0)..=hi {
                    if !g.seen.insert((c.clone(), b)) {
                        continue;
                    }
                    for t in bins.get(&b).into_iter().flatten() {
                        msgs.push(format!(
                            "Ignoring '{}' feature_type from {} GFF/GTF file. This feature_type is not supported in VEP.",
                            t, g.name
                        ));
                    }
                }
            }
        }
        for m in msgs {
            self.warner.warn(&m);
        }
    }

    /// The database connection: --database's, else one made as Perl's
    /// registry would (once).
    fn online_db(&mut self) -> Result<Arc<crate::dbmode::DbMode>, String> {
        if let Some(d) = self.cache.as_ref().and_then(|c| c.dir.db.clone()).or_else(|| self.online_db.clone()) {
            return Ok(d);
        }
        let d = crate::dbmode::DbMode::shared(&self.cfg)?;
        self.online_db = Some(d.clone());
        Ok(d)
    }

    /// AnnotationSource::Database::StructuralVariation. It keeps no
    /// region cache (every buffer is fetched afresh), and it matches the
    /// features to the buffer by position alone, as InputBuffer's
    /// interval tree does (a buffer holds one chromosome and the mates of
    /// its breakends).
    fn annotate_svs(&mut self, vfs: &mut [Vf]) -> Result<(), String> {
        let db = self.online_db()?;
        if !db.has_variation() {
            return Ok(());
        }
        const SIZE: i64 = 50_000;
        const UP_DOWN: i64 = 1;
        // get_all_regions_by_InputBuffer
        let mut regions: Vec<(String, i64)> = Vec::new();
        let mut min_max: HashMap<String, (i64, i64)> = HashMap::new();
        let mut add = |chr: &str, a: i64, b: i64| {
            let (s, e) = (a.min(b), a.max(b));
            let mm = min_max.entry(chr.to_string()).or_insert((10_000_000_000, 0));
            mm.0 = mm.0.min(s);
            mm.1 = mm.1.max(e);
            for r in (s - UP_DOWN - 1) / SIZE..=(e + UP_DOWN - 1) / SIZE {
                let k = (chr.to_string(), r);
                if !regions.contains(&k) {
                    regions.push(k);
                }
            }
        };
        for vf in vfs.iter().filter(|v| !v.vep_skip) {
            add(&vf.chr, vf.start, vf.end);
            for b in of::sv_breakends(vf) {
                add(&b.chr, b.pos, b.pos);
            }
        }
        let mut svfs = Vec::new();
        for (chr, r) in &regions {
            let (lo, hi) = min_max[chr];
            // filter_features_by_min_max
            svfs.extend(db.region_svs(chr, *r)?.into_iter().filter(|f| f.start <= hi + UP_DOWN && f.end >= lo - UP_DOWN));
        }
        let ov = |a: i64, b: i64, s: i64, e: i64| a.min(b) <= e && a.max(b) >= s;
        for svf in svfs {
            let (s, e) = (svf.start.min(svf.end), svf.start.max(svf.end));
            for vf in vfs.iter_mut() {
                if ov(vf.start, vf.end, s, e) || of::sv_breakends(vf).iter().any(|b| ov(b.pos, b.pos, s, e)) {
                    vf.overlapping_svs.insert(svf.name.clone());
                }
            }
        }
        Ok(())
    }

    fn process_buffer(&mut self, vfs: Vec<Vf>, out: &mut Box<dyn Write>) -> Result<(), String> {
        if vfs.is_empty() {
            return Ok(());
        }
        self.process_buffer_inner(vfs, out)?;
        if self.sink.is_some() {
            self.flush_captured(out)?;
        }
        Ok(())
    }

    /// --hgvsg_use_accession: each new chromosome's reference name, from
    /// the RefSeq_genomic synonym (database) or an NC_ synonym (offline).
    fn hgvsg_refs(&mut self, vfs: &[Vf]) -> Result<(), String> {
        if !(self.oc.hgvsg && self.oc.hgvsg_use_accession) {
            return Ok(());
        }
        for vf in vfs {
            if self.oc.hgvsg_ref.contains_key(&vf.chr) {
                continue;
            }
            let db = self.cache.as_ref().and_then(|c| c.dir.db.clone());
            let name = match db {
                Some(db) => db.core.refseq_genomic_name(&vf.chr)?,
                None => {
                    let mut nc: Vec<&String> = self.synonyms.get(&vf.chr).map(|s| s.iter().filter(|x| x.contains("NC_")).collect()).unwrap_or_default();
                    nc.sort();
                    nc.first().map(|s| s.to_string())
                }
            };
            self.oc.hgvsg_ref.insert(vf.chr.clone(), name.unwrap_or_else(|| vf.chr.clone()));
        }
        Ok(())
    }

    fn process_buffer_inner(&mut self, vfs: Vec<Vf>, out: &mut Box<dyn Write>) -> Result<(), String> {
        self.hgvsg_refs(&vfs)?;
        let (mut vfs, rejoin) = if self.oc.minimal { self.split_variants(vfs) } else { (vfs, false) };
        self.load_cache_regions(&vfs)?;
        self.db_lazy_domains(&vfs);
        if self.cfg.on("check_svs") && !self.cfg.on("offline") {
            self.annotate_svs(&mut vfs)?;
        }
        for c in self.customs.iter_mut() {
            c.annotate(&mut vfs)?;
        }
        if self.variation.is_some() {
            for vf in vfs.iter_mut().filter(|v| !v.is_sv()) {
                let key = self.chrom_key(&vf.chr).unwrap_or_else(|| vf.chr.clone());
                let v = self.variation.as_mut().unwrap();
                vf.existing = Some(v.lookup(&key, vf.start, vf.end, vf.strand, &vf.allele_string));
            }
        }
        if let Some(ff) = &self.freq_filter {
            let (kept, dropped) = ff.apply(vfs);
            self.stats.filtered_variants += dropped as u64;
            vfs = kept;
            if vfs.is_empty() {
                return Ok(());
            }
        }
        let chr = vfs[0].chr.clone();
        let key = self.chrom_key(&chr);
        let seq = self.chrom_seq(&chr);
        let empty: Vec<u8> = vec![];
        let seq_ref: &[u8] = seq.as_deref().map(|s| s.as_slice()).unwrap_or(&empty);
        // the transcripts VEP loads for this buffer, per source chromosome
        let ud = self.oc.up.max(self.oc.down);
        if !self.gff_skips.is_empty() {
            self.warn_gff_skips(&vfs, ud);
        }
        let mut vis: HashMap<String, Vis> = HashMap::new();
        let mut mate_keys: Vec<String> = Vec::new();
        for vf in &vfs {
            let bnds = of::sv_breakends(vf);
            if !vf.vep_skip {
                if let Some(k) = &key {
                    vis.entry(k.clone()).or_insert_with(|| Vis { up_down: ud, ..Default::default() }).add(vf.start, vf.end);
                }
            }
            for b in bnds {
                let Some(k) = self.chrom_key(&b.chr) else { continue };
                if !vf.vep_skip {
                    vis.entry(k.clone()).or_insert_with(|| Vis { up_down: ud, ..Default::default() }).add(b.pos, b.pos);
                }
                if Some(&k) != key.as_ref() && !mate_keys.contains(&k) {
                    mate_keys.push(k);
                }
            }
        }
        mate_keys.retain(|k| self.chroms.contains_key(k) && vis.contains_key(k));
        // transcript sequences on mate chromosomes are built up front, so the
        // contexts below need no chromosome sequence
        for mk in &mate_keys {
            let cd = &self.chroms[mk];
            let probe = ChromCtx {
                chr: mk.clone(),
                index: &cd.index,
                seqs: &cd.seqs,
                seq: &[],
                vep_compat: self.oc.vep_compat,
                vis: vis.get(mk),
                regs: None,
                reg_rank: None,
                mates: vec![],
            };
            let mut need: Vec<usize> = Vec::new();
            for vf in vfs.iter().filter(|v| v.is_sv()) {
                need.extend(of::sv_candidates(vf, &probe, &self.oc).into_iter().filter(|&ti| cd.seqs[ti].get().is_none()));
            }
            if need.is_empty() {
                continue;
            }
            let mseq = match &self.mate_seq {
                Some((n, s)) if n == mk => Some(s.clone()),
                _ => {
                    let s = self.genome.as_mut().and_then(|g| g.chrom(mk));
                    if let Some(s) = &s {
                        self.mate_seq = Some((mk.clone(), s.clone()));
                    }
                    s
                }
            };
            let cd = &self.chroms[mk];
            let mseq = mseq.unwrap_or_default();
            for ti in need {
                cd.seqs[ti].get_or_init(|| Arc::new(cd.index.transcripts[ti].build_seqs(&mseq, self.oc.vep_compat)));
            }
        }
        let cd = key.as_ref().and_then(|k| self.chroms.get(k));
        let mates: Vec<ChromCtx> = mate_keys
            .iter()
            .map(|mk| {
                let cd = &self.chroms[mk];
                ChromCtx { chr: mk.clone(), index: &cd.index, seqs: &cd.seqs, seq: &[], vep_compat: self.oc.vep_compat, vis: vis.get(mk), regs: None, reg_rank: None, mates: vec![] }
            })
            .collect();
        let ctx = cd.map(|cd| ChromCtx {
            chr: key.clone().unwrap_or_default(),
            index: &cd.index,
            seqs: &cd.seqs,
            seq: seq_ref,
            vep_compat: self.oc.vep_compat,
            vis: key.as_ref().and_then(|k| vis.get(k)),
            regs: Some(&cd.regs),
            reg_rank: key.as_ref().and_then(|k| self.reg_rank.get(k)),
            mates,
        });
        let oc = &self.oc;
        let threads = self.threads;
        // annotate (variants VEP skips still meet the transcripts loaded for
        // the rest of the buffer)
        let mut anns: Vec<VfAnn> = par_map(&vfs, threads, |_, vf| of::annotate_vf(vf, ctx.as_ref(), oc));
        // rejoin split multi-allelic variants
        if rejoin {
            let mut keep_v: Vec<Vf> = Vec::new();
            let mut keep_a: Vec<VfAnn> = Vec::new();
            let mut map: HashMap<usize, usize> = HashMap::new();
            for (i, (mut vf, a)) in vfs.into_iter().zip(anns.into_iter()).enumerate() {
                if vf.first {
                    vf.class_cache = Some(vf.class_so_term());
                    vf.allele_string = vf.original_allele_string.clone().unwrap_or(vf.allele_string);
                    vf.start = vf.original_start.unwrap_or(vf.start);
                    vf.end = vf.original_end.unwrap_or(vf.end);
                    map.insert(i, keep_v.len());
                    keep_v.push(vf);
                    keep_a.push(a);
                } else if let Some(fi) = vf.merge_with {
                    let ti = map[&fi];
                    of::rejoin(&mut keep_a[ti], a, &vf.allele_string, (vf.start, vf.end));
                } else {
                    keep_v.push(vf);
                    keep_a.push(a);
                }
            }
            vfs = keep_v;
            anns = keep_a;
        }
        // output
        let items: Vec<(usize, &Vf)> = vfs.iter().enumerate().collect();
        let stats_on = !self.cfg.on("no_stats");
        let results: Vec<(String, Option<Stats>, Vec<String>)> = par_chunks(&items, threads, |chunk| {
            let mut st = if stats_on { Some(Stats::default()) } else { None };
            let mut warn = Vec::new();
            let mut s = String::new();
            for &(i, vf) in chunk {
                let va = &anns[i];
                render_vf(vf, va, oc, ctx.as_ref(), st.as_mut(), &mut warn, &mut s);
            }
            (s, st, warn)
        });
        for (s, st, warn) in results {
            out.write_all(s.as_bytes()).map_err(|e| e.to_string())?;
            if let Some(st) = st {
                self.stats.merge(st);
            }
            for w in warn {
                self.warner.warn(&w);
            }
        }
        Ok(())
    }
}

/// The most severe SO term over all alternate alleles of all overlaps.
fn display_consequence(vf: &Vf, va: &VfAnn) -> String {
    let mut best: Option<crate::effects::Csq> = None;
    // StructuralVariationFeature::get_all_OverlapConsequences only looks at
    // the transcript overlaps, defaulting to intergenic_variant
    let inter = if vf.is_sv() { None } else { va.intergenic.as_ref() };
    for vfo in va.tvs.iter().chain(inter) {
        for a in vfo.alleles.iter().filter(|a| !a.is_reference) {
            for c in &a.r.consequences {
                if best.is_none_or(|b| c.rank() < b.rank()) {
                    best = Some(*c);
                }
            }
        }
    }
    match best {
        Some(c) => c.term().to_string(),
        None if vf.is_sv() => "intergenic_variant".into(),
        None => String::new(),
    }
}

fn render_vf(vf: &Vf, va: &VfAnn, oc: &OutCfg, ctx: Option<&ChromCtx>, mut st: Option<&mut Stats>, warn: &mut Vec<String>, s: &mut String) {
    let vfh = of::vf_hash(vf, oc);
    let log_vf = |st: &mut Option<&mut Stats>| {
        if let Some(st) = st.as_mut() {
            st.log_vf_cons(vf, &display_consequence(vf, va));
        }
    };
    match oc.fmt {
        OutFmt::Vcf => {
            let hashes = if vf.vep_skip {
                vec![]
            } else {
                log_vf(&mut st);
                of::vf_output_hashes(vf, va, oc, ctx, Some(vfh.clone()), warn, st.as_deref_mut())
            };
            s.push_str(&of::vcf_line(vf, &hashes, oc, ctx.map(|c| c.seq)));
            s.push('\n');
        }
        OutFmt::Json => {
            let j = if vf.vep_skip {
                let mut m = std::collections::BTreeMap::new();
                if let Some(l) = &vf.line {
                    m.insert("input".to_string(), J::S(l.join(&oc.delimiter)));
                }
                J::O(m)
            } else {
                log_vf(&mut st);
                let hashes = of::vf_output_hashes(vf, va, oc, ctx, Some(of::Hash::new()), warn, st.as_deref_mut());
                let mut j = of::json_record(vf, hashes, &vfh, oc);
                if oc.vcf_string {
                    if let J::O(m) = &mut j {
                        m.insert("vcf_string".into(), of::vcf_string(vf, oc, ctx.map(|c| c.seq)));
                    }
                }
                j
            };
            j.encode(s);
            s.push('\n');
        }
        _ => {
            log_vf(&mut st);
            let hashes = of::vf_output_hashes(vf, va, oc, ctx, Some(vfh), warn, st.as_deref_mut());
            for h in hashes {
                if oc.fmt == OutFmt::Tab {
                    s.push_str(&of::tab_line(&h, oc));
                } else {
                    s.push_str(&of::vep_line(&h, oc));
                }
                s.push('\n');
            }
        }
    }
}

fn stats_file_name(root: &str, typ: &str) -> String {
    if let Some((r, ext)) = root.rsplit_once('.') {
        if !r.is_empty() && !ext.is_empty() {
            let le = ext.to_lowercase();
            if le == typ {
                return root.to_string();
            } else if le == "txt" || le == "html" {
                return format!("{r}.{typ}");
            }
        }
    }
    format!("{root}.{typ}")
}

fn read_synonyms(f: &str) -> Result<HashMap<String, HashSet<String>>, String> {
    let r = open_maybe_gz(f)?;
    let mut m: HashMap<String, HashSet<String>> = HashMap::new();
    for l in r.lines() {
        let l = l.map_err(|e| e.to_string())?;
        if l.starts_with('#') {
            continue;
        }
        let p: Vec<&str> = l.split('\t').collect();
        if p.len() < 2 {
            continue;
        }
        let (a, b) = (p[0].to_string(), p[1].to_string());
        m.entry(a.clone()).or_default().insert(b.clone());
        m.entry(b).or_default().insert(a);
    }
    Ok(m)
}

pub fn par_map<T: Sync, R: Send>(items: &[T], threads: usize, f: impl Fn(usize, &T) -> R + Sync) -> Vec<R> {
    if threads <= 1 || items.len() < 64 {
        return items.iter().enumerate().map(|(i, x)| f(i, x)).collect();
    }
    let n = items.len();
    let chunk = n.div_ceil(threads * 4).max(16);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut slots: Vec<Option<Vec<R>>> = (0..n.div_ceil(chunk)).map(|_| None).collect();
    let results = std::sync::Mutex::new(&mut slots);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let c = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let s = c * chunk;
                if s >= n {
                    break;
                }
                let e = (s + chunk).min(n);
                let v: Vec<R> = (s..e).map(|i| f(i, &items[i])).collect();
                results.lock().unwrap()[c] = Some(v);
            });
        }
    });
    slots.into_iter().flat_map(|v| v.unwrap()).collect()
}

pub fn par_chunks<T: Sync, R: Send>(items: &[T], threads: usize, f: impl Fn(&[T]) -> R + Sync) -> Vec<R> {
    if threads <= 1 || items.len() < 64 {
        return vec![f(items)];
    }
    let n = items.len();
    let chunk = n.div_ceil(threads * 4).max(16);
    let chunks: Vec<&[T]> = items.chunks(chunk).collect();
    par_map(&chunks, threads.min(chunks.len()), |_, c| f(c))
}

pub fn mask(s: &str) -> String {
    mask_paths(s)
}

/// What haplo (Haplosaurus) needs from the annotation sources the Runner
/// set up: the transcript tree, and the transcripts of a buffer in the
/// order VEP's get_all_features_by_InputBuffer gives them.
impl Runner {
    pub fn config(&self) -> &Config {
        &self.cfg
    }

    /// Parser::validate_chr's _have_chr.
    pub fn haplo_have_chr(&self, chr: &str) -> bool {
        let mut vf = Vf { chr: chr.to_string(), ..Default::default() };
        self.have_chr(&mut vf)
    }

    /// The cache directory (not in database mode).
    pub fn haplo_cache_dir(&self) -> Option<std::path::PathBuf> {
        let c = self.cache.as_ref()?;
        if c.dir.db.is_some() {
            return None;
        }
        Some(c.dir.dir.clone())
    }

    /// TranscriptTree::populate_tree: (chromosome, start, end) of the
    /// transcripts the tree is built from. A cache's come from its
    /// transcript_coords.txt, written by scanning the cache when missing
    /// (Cache::Transcript::tree_file); a database's are its protein_coding
    /// transcripts; a GFF/GTF file's every transcript it holds.
    pub fn haplo_tree(&mut self) -> Result<Vec<(String, i64, i64)>, String> {
        if let Some(c) = &self.cache {
            if let Some(db) = &c.dir.db {
                return db.core.protein_coding_spans();
            }
            let file = c.dir.dir.join("transcript_coords.txt");
            if !file.exists() {
                if !self.cfg.on("quiet") {
                    println!("INFO: Scanning cache for transcript coordinates. This may take a while but will only run once per cache.");
                }
                let tmp = c.dir.dir.join(format!("transcript_coords.txt.tmp{}", std::process::id()));
                let mut out = String::new();
                let mut chrs: Vec<String> = std::fs::read_dir(&c.dir.dir)
                    .map_err(|e| e.to_string())?
                    .flatten()
                    .filter(|e| e.path().is_dir())
                    .map(|e| e.file_name().to_string_lossy().into_owned())
                    .filter(|n| !n.starts_with('.'))
                    .collect();
                chrs.sort();
                for chr in chrs {
                    let mut files: Vec<String> = std::fs::read_dir(c.dir.dir.join(&chr))
                        .map_err(|e| e.to_string())?
                        .flatten()
                        .map(|e| e.file_name().to_string_lossy().into_owned())
                        .collect();
                    files.sort();
                    for f in files {
                        // /\d+\-\d+\.gz/
                        let Some(s) = region_file_start(&f) else { continue };
                        for t in c.dir.load_region(&chr, (s - 1) / c.dir.region_size)? {
                            if t.biotype == "protein_coding" {
                                out.push_str(&format!("{chr}\t{}\t{}\n", t.start, t.end));
                            }
                        }
                    }
                }
                std::fs::write(&tmp, out).map_err(|e| format!("ERROR: Could not write to transcript coords file: {e}"))?;
                std::fs::rename(&tmp, &file).map_err(|e| e.to_string())?;
            }
            let text = std::fs::read_to_string(&file).map_err(|e| e.to_string())?;
            let mut v = Vec::new();
            for l in text.lines() {
                let f: Vec<&str> = l.split('\t').collect();
                if f.len() >= 3 {
                    if let (Ok(s), Ok(e)) = (f[1].parse(), f[2].parse()) {
                        v.push((f[0].to_string(), s, e));
                    }
                }
            }
            return Ok(v);
        }
        let mut v = Vec::new();
        for (chr, cd) in &self.chroms {
            for t in &cd.index.transcripts {
                v.push((chr.clone(), t.start, t.end));
            }
        }
        Ok(v)
    }

    /// The protein function prediction matrices of a database translation
    /// (by its peptide's MD5); None outside database mode.
    pub fn haplo_db_predictions(&self, peptide: &str) -> Option<HashMap<String, crate::cache::PredMatrix>> {
        let db = self.cache.as_ref()?.dir.db.as_ref()?;
        db.predictions(peptide).ok().map(|p| (*p).clone())
    }

    /// TranscriptHaplotypeContainer::_default_ploidy: in database mode the
    /// variation database's meta ploidy (2 when it has none), else 2.
    pub fn haplo_ploidy(&self) -> usize {
        let Some(db) = self.cache.as_ref().and_then(|c| c.dir.db.as_ref()) else { return 2 };
        let Some(v) = &db.var else { return 2 };
        let rows = v.query("SELECT meta_value FROM meta WHERE meta_key = 'ploidy' ORDER BY meta_id", &[]).unwrap_or_default();
        rows.first().and_then(|r| r[0].text()).and_then(|t| t.trim().parse().ok()).filter(|&p: &usize| p > 0).unwrap_or(2)
    }

    /// The source's name for a VF chromosome (get_source_chr_name).
    pub fn haplo_source_chr(&self, chr: &str) -> String {
        self.chrom_key(chr).unwrap_or_else(|| chr.to_string())
    }

    /// AnnotationSource::get_all_features_by_InputBuffer for a buffer of
    /// variants on one chromosome: the transcripts of each cache region
    /// in turn (in file order), duplicates merged, those beyond the
    /// buffer's span (plus the up/downstream distance) dropped; each with
    /// its sequences.
    /// The GFF/GTF sources' transcript order (haplo in GFF mode); None
    /// with a cache or database.
    pub fn haplo_gxf_orders(&self) -> Result<Option<Vec<crate::annotation::GxfOrder>>, String> {
        if self.cache.is_some() {
            return Ok(None);
        }
        let mut v = Vec::new();
        for c in self.cfg.list("custom") {
            let spec = parse_custom(&c)?;
            if matches!(spec.format.as_str(), "gff" | "gtf") {
                v.push(crate::annotation::GxfOrder::load(Path::new(&spec.file), self.oc.vep_compat)?);
            }
        }
        Ok(Some(v))
    }

    pub fn haplo_features(&mut self, chr: &str, coords: &[(i64, i64)], gxf: Option<&[crate::annotation::GxfOrder]>) -> Result<Vec<(Transcript, TrSeqs)>, String> {
        let ud = self.oc.up.max(self.oc.down);
        let (min, max) = coords.iter().fold((i64::MAX, i64::MIN), |(a, b), &(s, e)| (a.min(s.min(e)), b.max(s.max(e))));
        let trs: Vec<Transcript> = if self.cache.is_some() {
            let vfs: Vec<Vf> = coords.iter().map(|&(s, e)| Vf { chr: chr.to_string(), start: s, end: e, strand: 1, ..Default::default() }).collect();
            self.load_cache_regions(&vfs)?;
            let Some(key) = self.chrom_key(chr) else { return Ok(vec![]) };
            let cache = self.cache.as_ref().unwrap();
            let mut regions: Vec<i64> = Vec::new();
            for &(s, e) in coords {
                for r in cache.dir.regions(s, e, ud) {
                    if !regions.contains(&r) {
                        regions.push(r);
                    }
                }
            }
            let all: Vec<Transcript> = regions
                .iter()
                .flat_map(|r| cache.loaded.get(&key).and_then(|m| m.get(r)).cloned().unwrap_or_default())
                .collect();
            if cache.db_merged {
                let (rs, ens): (Vec<_>, Vec<_>) = all.into_iter().partition(|t| t.cache.as_ref().unwrap().source_cache.as_deref() == Some("RefSeq"));
                let mut v = merge_features(ens, false);
                v.extend(merge_features(rs, true));
                v
            } else {
                merge_features(all, matches!(cache.source_type.as_str(), "refseq" | "merged"))
            }
        } else {
            let Some(key) = self.chrom_key(chr) else { return Ok(vec![]) };
            let mut trs = self.chroms[&key].index.transcripts.clone();
            if let Some(gxf) = gxf {
                // VEP's order: bins as the buffer meets them, each bin's
                // transcripts in its hash order
                let mut bins: Vec<i64> = Vec::new();
                for &(s, e) in coords {
                    for b in (s - ud - 1).div_euclid(1_000_000)..=(e + ud - 1).div_euclid(1_000_000) {
                        if !bins.contains(&b) {
                            bins.push(b);
                        }
                    }
                }
                let mut rank: HashMap<String, usize> = HashMap::new();
                for g in gxf {
                    for id in g.order(&key, &bins) {
                        let n = rank.len();
                        rank.entry(id).or_insert(n);
                    }
                }
                trs.sort_by_key(|t| rank.get(&t.id).copied().unwrap_or(usize::MAX));
            }
            trs
        };
        let trs: Vec<Transcript> = trs.into_iter().filter(|t| t.start <= max + ud && t.end >= min - ud).collect();
        let seq = self.chrom_seq(chr).or_else(|| {
            let k = self.chrom_key(chr)?;
            self.chrom_seq(&k)
        });
        let empty: Vec<u8> = Vec::new();
        let seq_ref: &[u8] = seq.as_deref().map(|s| s.as_slice()).unwrap_or(&empty);
        let vep_compat = self.oc.vep_compat;
        Ok(trs.into_iter().map(|t| {
            let sq = t.build_seqs(seq_ref, vep_compat);
            (t, sq)
        }).collect())
    }
}

/// The start of a transcript region file name, N-M.gz (Perl's scan,
/// /\d+\-\d+\.gz/, misses the N-M.sereal files of a Sereal cache, which
/// left their tree empty).
fn region_file_start(f: &str) -> Option<i64> {
    let stem = f.strip_suffix(".gz").or_else(|| f.strip_suffix(".sereal"))?;
    let (s, e) = stem.split_once('-')?;
    if s.is_empty() || e.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) || !e.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse().ok()
}
