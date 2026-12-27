//! Genotype VCF collections and linkage disequilibrium, as the variation
//! API computes them for the LD plugin: a port of VCFCollectionAdaptor
//! and VCFCollection (the collections of vcf_config.json, their samples
//! and populations), of LDFeatureContainerAdaptor::_fetch_by_Slice_VCF,
//! and of Ensembl's `ld_vcf` C program, which it ran for the statistics.
//! The VCF files are read directly (locally or over HTTP); no external
//! program is involved.

use crate::dbmode::DbMode;
use crate::perlhash::{key_order, PHash};
use crate::sql::Val;
use crate::tabix::Tabix;
use std::collections::HashMap;
use std::sync::Arc;

/// The vcf_config.json bundled with ensembl-variation 115.
const BUNDLED_CONFIG: &str = include_str!("data/vcf_config.json");

// ------------------------------------------------------------ ordered JSON

/// A JSON value with object keys in document order (as JSON::XS inserts
/// them into a Perl hash).
#[derive(Clone, Debug)]
pub enum OJ {
    Null,
    B(bool),
    N(String),
    S(String),
    A(Vec<OJ>),
    O(Vec<(String, OJ)>),
}

impl OJ {
    pub fn get(&self, k: &str) -> Option<&OJ> {
        match self {
            OJ::O(v) => v.iter().rev().find(|(kk, _)| kk == k).map(|(_, v)| v),
            _ => None,
        }
    }
    /// The value as Perl would stringify it (undef for null).
    pub fn text(&self) -> Option<String> {
        match self {
            OJ::S(s) | OJ::N(s) => Some(s.clone()),
            OJ::B(b) => Some(if *b { "1".into() } else { "0".into() }),
            _ => None,
        }
    }
    pub fn s(&self, k: &str) -> Option<String> {
        self.get(k).and_then(|v| v.text())
    }
    pub fn truthy(&self, k: &str) -> bool {
        crate::perl::truthy(self.s(k).as_deref())
    }
    /// The keys of an object in Perl hash order (duplicates keep the last
    /// value, at the first key's place).
    pub fn keys_perl(&self) -> Vec<String> {
        match self {
            OJ::O(v) => key_order(&v.iter().map(|(k, _)| k.as_str()).collect::<Vec<_>>()),
            _ => vec![],
        }
    }
    pub fn list(&self) -> Vec<String> {
        match self {
            OJ::A(v) => v.iter().filter_map(|x| x.text()).collect(),
            _ => vec![],
        }
    }
}

pub fn parse_ordered(s: &str) -> Result<OJ, String> {
    let b = s.as_bytes();
    let mut i = 0;
    let v = value(b, &mut i)?;
    ws(b, &mut i);
    if i != b.len() {
        return Err(format!("trailing characters at offset {i}"));
    }
    Ok(v)
}

fn ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && b[*i].is_ascii_whitespace() {
        *i += 1;
    }
}

fn string(b: &[u8], i: &mut usize) -> Result<String, String> {
    *i += 1;
    let mut out = Vec::new();
    while *i < b.len() {
        match b[*i] {
            b'"' => {
                *i += 1;
                return Ok(String::from_utf8_lossy(&out).into_owned());
            }
            b'\\' => {
                *i += 1;
                let c = *b.get(*i).ok_or("bad escape")?;
                match c {
                    b'n' => out.push(b'\n'),
                    b't' => out.push(b'\t'),
                    b'r' => out.push(b'\r'),
                    b'b' => out.push(8),
                    b'f' => out.push(12),
                    b'u' => {
                        let h = std::str::from_utf8(b.get(*i + 1..*i + 5).ok_or("bad \\u")?).map_err(|e| e.to_string())?;
                        let mut cp = u32::from_str_radix(h, 16).map_err(|e| e.to_string())?;
                        *i += 4;
                        if (0xD800..0xDC00).contains(&cp) && b.get(*i + 1) == Some(&b'\\') && b.get(*i + 2) == Some(&b'u') {
                            let h2 = std::str::from_utf8(b.get(*i + 3..*i + 7).ok_or("bad \\u")?).map_err(|e| e.to_string())?;
                            let lo = u32::from_str_radix(h2, 16).map_err(|e| e.to_string())?;
                            cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                            *i += 6;
                        }
                        let mut buf = [0u8; 4];
                        out.extend_from_slice(char::from_u32(cp).unwrap_or('\u{fffd}').encode_utf8(&mut buf).as_bytes());
                    }
                    c => out.push(c),
                }
                *i += 1;
            }
            c => {
                out.push(c);
                *i += 1;
            }
        }
    }
    Err("unterminated string".into())
}

fn value(b: &[u8], i: &mut usize) -> Result<OJ, String> {
    ws(b, i);
    match b.get(*i) {
        Some(b'{') => {
            *i += 1;
            let mut v = Vec::new();
            loop {
                ws(b, i);
                match b.get(*i) {
                    Some(b'}') => {
                        *i += 1;
                        return Ok(OJ::O(v));
                    }
                    Some(b',') => *i += 1,
                    Some(b'"') => {
                        let k = string(b, i)?;
                        ws(b, i);
                        if b.get(*i) != Some(&b':') {
                            return Err(format!("expected ':' at offset {i}"));
                        }
                        *i += 1;
                        let x = value(b, i)?;
                        v.push((k, x));
                    }
                    _ => return Err(format!("unexpected character at offset {i}")),
                }
            }
        }
        Some(b'[') => {
            *i += 1;
            let mut v = Vec::new();
            loop {
                ws(b, i);
                match b.get(*i) {
                    Some(b']') => {
                        *i += 1;
                        return Ok(OJ::A(v));
                    }
                    Some(b',') => *i += 1,
                    _ => v.push(value(b, i)?),
                }
            }
        }
        Some(b'"') => Ok(OJ::S(string(b, i)?)),
        Some(b't') if b[*i..].starts_with(b"true") => {
            *i += 4;
            Ok(OJ::B(true))
        }
        Some(b'f') if b[*i..].starts_with(b"false") => {
            *i += 5;
            Ok(OJ::B(false))
        }
        Some(b'n') if b[*i..].starts_with(b"null") => {
            *i += 4;
            Ok(OJ::Null)
        }
        Some(_) => {
            let s = *i;
            while *i < b.len() && matches!(b[*i], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9') {
                *i += 1;
            }
            if s == *i {
                return Err(format!("unexpected character at offset {s}"));
            }
            Ok(OJ::N(String::from_utf8_lossy(&b[s..*i]).into_owned()))
        }
        None => Err("unexpected end of JSON".into()),
    }
}

// ------------------------------------------------------------ collections

/// Open tabix handles by file name, kept for the run (a remote file's
/// index and pages are fetched once).
static HANDLES: std::sync::Mutex<Option<HashMap<String, Tabix>>> = std::sync::Mutex::new(None);

fn with_tabix<R>(file: &str, f: impl FnOnce(&mut Tabix) -> R) -> Result<R, String> {
    let mut g = HANDLES.lock().unwrap_or_else(|e| e.into_inner());
    let m = g.get_or_insert_with(HashMap::new);
    if !m.contains_key(file) {
        let t = Tabix::open_any(file)?;
        if m.len() >= 64 {
            m.clear();
        }
        m.insert(file.to_string(), t);
    }
    Ok(f(m.get_mut(file).unwrap()))
}

/// A population of a collection: from the database (with its dbID), or
/// made from the config (no adaptor: its samples cannot be fetched).
#[derive(Clone, Debug)]
pub struct Pop {
    pub name: String,
    pub db_id: i64,
    pub in_db: bool,
}

pub struct Collection {
    pub id: String,
    pub strict_name_match: bool,
    pub filename_template: String,
    pub chromosomes: Option<Vec<String>>,
    pub sample_prefix: String,
    pub population_prefix: String,
    /// sample_populations: sample => population names, in Perl hash order
    pub sample_populations: Option<Vec<(String, Vec<String>)>>,
    pub config_populations: Option<Vec<Pop>>,
    pub use_seq_region_synonyms: bool,
    /// "local" or "remote": a local collection's files must exist
    pub kind: String,
    populations: std::sync::OnceLock<Result<Vec<Pop>, String>>,
    population_names: std::sync::OnceLock<Result<Vec<String>, String>>,
}

fn obj_pairs(o: &OJ) -> Vec<(String, OJ)> {
    let keys = o.keys_perl();
    keys.into_iter().filter_map(|k| o.get(&k).map(|v| (k, v.clone()))).collect()
}

impl Collection {
    /// _get_vcf_by_chr: a local collection's file must exist.
    fn readable(&self, f: &str) -> bool {
        self.kind != "local" || std::path::Path::new(f).exists()
    }

    pub fn vcf_filename(&self, chr: &str) -> String {
        self.filename_template.replacen("###CHR###", chr, 1)
    }

    /// The sample names of the VCF header (of the first chromosome's file).
    fn vcf_samples(&self) -> Result<Vec<String>, String> {
        let chr = match &self.chromosomes {
            Some(c) => c.first().cloned().unwrap_or_default(),
            None => {
                let dummy = format!("{}_dummy_VCFCollection_chr", std::process::id());
                let f = self.vcf_filename(&dummy);
                if f.contains(&dummy) {
                    String::new()
                } else {
                    with_tabix(&f, |t| t.seqnames().first().cloned()).ok().flatten().unwrap_or_default()
                }
            }
        };
        let f = self.vcf_filename(&chr);
        if !self.readable(&f) {
            return Err(format!("ERROR: VCF file {f} not found\n"));
        }
        let header = with_tabix(&f, |t| t.header_lines()).map_err(|_| format!("ERROR: VCF file {f} not found\n"))??;
        Ok(header
            .iter()
            .find(|l| l.starts_with("#CHROM"))
            .map(|l| l.split('\t').skip(9).map(String::from).collect())
            .unwrap_or_default())
    }

    /// get_all_Samples: (name with prefix, raw VCF name, database dbID or
    /// a negative one).
    fn samples(&self, db: &DbMode) -> Result<Vec<(String, String, i64)>, String> {
        let names = self.vcf_samples()?;
        let v = db.var.clone().ok_or("no variation database")?;
        let mut objs: HashMap<String, i64> = HashMap::new();
        let mut syn: HashMap<String, String> = HashMap::new();
        for chunk in names.chunks(500) {
            if chunk.is_empty() {
                continue;
            }
            let q = vec!["?"; chunk.len()].join(",");
            let params: Vec<Val> = chunk.iter().map(|n| Val::Text(format!("{}{n}", self.sample_prefix))).collect();
            for r in v.query(&format!("SELECT sample_id, name FROM sample WHERE name IN ({q})"), &params)? {
                objs.insert(r[1].text().unwrap_or_default(), r[0].int().unwrap_or(0));
            }
        }
        if !objs.is_empty() {
            let ids: Vec<String> = objs.values().map(|i| i.to_string()).collect();
            if let Ok(rows) = v.query(&format!("SELECT ss.sample_id, ss.name FROM sample_synonym ss WHERE ss.sample_id IN ({})", ids.join(",")), &[]) {
                let by_id: HashMap<i64, &String> = objs.iter().map(|(n, i)| (*i, n)).collect();
                for r in rows {
                    if let Some(n) = by_id.get(&r[0].int().unwrap_or(0)) {
                        syn.insert(r[1].text().unwrap_or_default(), (*n).clone());
                    }
                }
            }
        }
        let mut next_id = 0i64;
        let mut out = Vec::new();
        for raw in names {
            let sname = syn.get(&raw).cloned().unwrap_or_else(|| raw.clone());
            let full = format!("{}{sname}", self.sample_prefix);
            let full = if syn.contains_key(&raw) { sname.clone() } else { full };
            match objs.get(&full) {
                Some(&id) => out.push((full, raw, id)),
                None => {
                    // a Sample and its Individual each take an id
                    next_id -= 2;
                    out.push((full, raw, next_id + 1));
                }
            }
        }
        Ok(out)
    }

    /// get_all_Populations
    pub fn populations(&self, db: &DbMode) -> Result<Vec<Pop>, String> {
        self.populations
            .get_or_init(|| {
                if let Some(p) = self.config_populations.as_ref().filter(|p| !p.is_empty()) {
                    return Ok(p.clone());
                }
                let v = db.var.clone().ok_or("no variation database")?;
                let samples = self.samples(db)?;
                let pop_ids: Vec<i64> = if let Some(sp) = &self.sample_populations {
                    let mut ids = Vec::new();
                    let mut fake = 0i64;
                    let mut seen: HashMap<String, i64> = HashMap::new();
                    for (name, raw, _) in &samples {
                        let pops = sp.iter().find(|(s, _)| s == name).or_else(|| sp.iter().find(|(s, _)| s == raw)).map(|(_, p)| p.clone()).unwrap_or_default();
                        for p in pops {
                            let id = match seen.get(&p) {
                                Some(&id) => id,
                                None => {
                                    let r = v.query("SELECT population_id FROM population WHERE name = ?", &[Val::Text(format!("{}{p}", self.population_prefix))])?;
                                    let id = match r.first().and_then(|r| r[0].int()) {
                                        Some(id) => id,
                                        None => {
                                            fake -= 1;
                                            fake
                                        }
                                    };
                                    seen.insert(p.clone(), id);
                                    id
                                }
                            };
                            ids.push(id);
                        }
                    }
                    ids
                } else {
                    let ids: Vec<String> = samples.iter().map(|s| s.2.to_string()).collect();
                    if ids.is_empty() {
                        vec![]
                    } else {
                        v.query(&format!("SELECT population_id FROM sample_population WHERE sample_id IN ({})", ids.join(",")), &[])?.iter().filter_map(|r| r[0].int()).collect()
                    }
                };
                let mut ids: Vec<i64> = pop_ids.into_iter().filter(|i| *i > 0).collect();
                ids.sort();
                ids.dedup();
                if ids.is_empty() {
                    return Ok(vec![]);
                }
                let list = ids.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
                Ok(v.query(&format!("SELECT population_id, name FROM population WHERE population_id IN ({list}) ORDER BY population_id"), &[])?
                    .iter()
                    .map(|r| Pop { name: r[1].text().unwrap_or_default(), db_id: r[0].int().unwrap_or(0), in_db: true })
                    .collect())
            })
            .clone()
    }

    /// _get_all_population_names
    fn population_names(&self, db: &DbMode) -> Result<Vec<String>, String> {
        self.population_names
            .get_or_init(|| {
                if let Some(sp) = &self.sample_populations {
                    return Ok(sp.iter().flat_map(|(_, p)| p.iter().map(|p| format!("{}{p}", self.population_prefix))).collect());
                }
                Ok(self.populations(db)?.into_iter().map(|p| p.name).collect())
            })
            .clone()
    }

    pub fn has_population(&self, db: &DbMode, name: &str) -> Result<bool, String> {
        Ok(self.population_names(db)?.iter().any(|n| n == name))
    }

    /// get_location_to_name_map: VCF POS => the name of a database variant
    /// starting there whose alleles match.
    fn location_to_name(&self, db: &DbMode, chr: &str, start: i64, end: i64) -> Result<HashMap<i64, String>, String> {
        let mut out = HashMap::new();
        let f = self.vcf_filename(chr);
        if !self.readable(&f) {
            return Ok(out);
        }
        let Ok(recs) = with_tabix(&f, |t| t.query(chr, (start - 1).max(0), end)) else { return Ok(out) };
        let recs = recs?;
        if recs.is_empty() {
            return Ok(out);
        }
        let mut by_pos: HashMap<i64, Vec<crate::dbmode::DbVf>> = HashMap::new();
        for vf in db.vfs_in_slice(chr, start, end)? {
            by_pos.entry(vf.start).or_default().push(vf);
        }
        for l in recs {
            let c: Vec<&str> = l.split('\t').collect();
            if c.len() < 5 {
                continue;
            }
            let pos = crate::perl::num(c[1]) as i64;
            let alts: Vec<&str> = if c[4].is_empty() || c[4] == "0" { vec![] } else { c[4].split(',').collect() };
            let sv_like = c.get(7).is_some_and(|i| i.contains("SVTYPE")) || alts.join(",").contains(['<', '[', ']', '>']);
            let gs = if sv_like || alts.iter().any(|a| a.len() != c[3].len()) { pos + 1 } else { pos };
            if gs > end {
                break;
            }
            if by_pos.is_empty() {
                continue;
            }
            let b_as = format!("{}/{}", c[3], alts.join("/"));
            for vf in by_pos.get(&gs).map(|v| v.as_slice()).unwrap_or(&[]) {
                let vpos = if vf.start != 0 { vf.start } else { vf.start };
                if !crate::colocated::matched_variant_alleles(&vf.allele_string, vpos, vf.strand, &b_as, pos, 1).is_empty() {
                    out.insert(pos, vf.name.clone());
                    break;
                }
            }
        }
        Ok(out)
    }
}

/// VCFCollectionAdaptor: the collections configured for the database's
/// species and assembly.
pub fn collections(db: &DbMode) -> Result<Vec<Collection>, String> {
    let text = match std::env::var("ENSEMBL_VARIATION_VCF_CONFIG_FILE") {
        Ok(f) if !f.is_empty() => std::fs::read_to_string(&f).map_err(|e| format!("Failed to read VCF config file {f}: {e}\n"))?,
        _ => BUNDLED_CONFIG.to_string(),
    };
    let config = parse_ordered(&text).map_err(|e| format!("Failed to parse VCF config: {e}\n"))?;
    let root = match std::env::var("ENSEMBL_VARIATION_VCF_ROOT_DIR") {
        Ok(d) if !d.is_empty() => format!("{d}/"),
        _ => String::new(),
    };
    let species = db.species().to_ascii_lowercase();
    let assembly = db.core.assembly().unwrap_or_default().to_ascii_lowercase();
    let mut out = Vec::new();
    let colls = match config.get("collections") {
        Some(OJ::A(v)) => v.clone(),
        _ => vec![],
    };
    for h in colls {
        if h.get("annotation_type").is_some_and(|v| !matches!(v, OJ::Null)) {
            continue;
        }
        let id = h.s("id").unwrap_or_default();
        let Some(sp) = h.s("species") else { return Err(format!("ERROR: No species defined in collection {id}\n")) };
        if !species.contains(&sp.to_ascii_lowercase()) {
            continue;
        }
        match h.s("assembly") {
            Some(a) if !a.is_empty() => {
                if a.to_ascii_lowercase() != assembly {
                    continue;
                }
            }
            _ => eprintln!("WARNING: No assembly defined in collection {id}"),
        }
        let tmpl = h.s("filename_template").unwrap_or_default();
        let tmpl = if tmpl.contains("http") || tmpl.contains("nfs") || tmpl.contains("ftp:") { tmpl } else { format!("{root}{tmpl}") };
        let has_chr_marker = regex::Regex::new("[#]+[^#]+[#]+").unwrap().is_match(&tmpl);
        if !has_chr_marker && !crate::tabix::is_remote(&tmpl) && !std::path::Path::new(&tmpl).exists() {
            eprint!("WARNING: Cannot read from file {tmpl} for species {sp}");
        }
        let prefix = h.s("population_prefix").unwrap_or_default();
        let config_populations = match h.get("populations") {
            Some(p @ OJ::O(_)) => {
                let mut v = Vec::new();
                for (pid, r) in obj_pairs(p) {
                    let (mut name, db_id, raw) = match &r {
                        OJ::O(_) => {
                            let Some(n) = r.s("name").filter(|n| !n.is_empty()) else { return Err("ERROR: No name given in population from VCF config\n".into()) };
                            (n, r.s("dbID").unwrap_or(pid.clone()), r.get("_raw_name").is_some())
                        }
                        other => (other.text().unwrap_or_default(), pid.clone(), false),
                    };
                    if !prefix.is_empty() && !raw {
                        name = format!("{prefix}{name}");
                    }
                    v.push(Pop { name, db_id: crate::perl::num(&db_id) as i64, in_db: false });
                }
                Some(v)
            }
            _ => None,
        };
        let sample_populations = match h.get("sample_populations") {
            Some(p @ OJ::O(_)) => Some(obj_pairs(p).into_iter().map(|(s, v)| (s, v.list())).collect()),
            _ => None,
        };
        out.push(Collection {
            id,
            strict_name_match: h.truthy("strict_name_match"),
            filename_template: tmpl,
            chromosomes: match h.get("chromosomes") {
                Some(a @ OJ::A(_)) => Some(a.list()),
                _ => None,
            },
            sample_prefix: h.s("sample_prefix").unwrap_or_default(),
            population_prefix: prefix,
            sample_populations,
            config_populations,
            use_seq_region_synonyms: h.truthy("use_seq_region_synonyms"),
            kind: h.s("type").unwrap_or_default(),
            populations: Default::default(),
            population_names: Default::default(),
        });
    }
    Ok(out)
}

// ------------------------------------------------------------------ ld_vcf

struct Locus {
    position: i64,
    id: String,
    /// (person id, genotype as two bits: AA 0, Aa 1, aa 3)
    genotypes: Vec<(u32, u8)>,
}

/// A line of ld_vcf's output.
#[derive(Clone, Debug)]
pub struct LdLine {
    pub pos1: i64,
    pub id1: String,
    pub pos2: i64,
    pub id2: String,
    pub r2: String,
    pub d_prime: String,
    pub n: i64,
}

/// Which variant ld_vcf computes LD around: -p (a position) or -v (an ID).
pub enum LdTarget<'a> {
    Position(i64),
    Variant(&'a str),
}

const MIN_GENOTYPES_LOCUS: i64 = 40;
const MIN_R2: f32 = 0.05;

/// hts_parse_region for "chr:beg-end": (chr, 0-based begin, end), None
/// when htslib rejects it.
fn parse_region(r: &str) -> Option<(String, i64, i64)> {
    let (chr, rest) = match r.rfind(':') {
        Some(i) => (&r[..i], &r[i + 1..]),
        None => return Some((r.to_string(), 0, i64::MAX)),
    };
    let clean: String = rest.chars().filter(|c| *c != ',').collect();
    let (b, e) = match clean.find('-') {
        Some(0) => return None,
        Some(i) => (&clean[..i], &clean[i + 1..]),
        None => (clean.as_str(), ""),
    };
    let b: i64 = b.parse().ok()?;
    let e: i64 = if e.is_empty() { i64::MAX } else { e.parse().ok()? };
    if b < 0 || e < 0 {
        return None;
    }
    Some((chr.to_string(), (b - 1).max(0), e))
}

/// bcf_is_snp
fn is_snp(r: &str, alts: &[&str]) -> bool {
    std::iter::once(r).chain(alts.iter().copied()).all(|a| (a.len() == 1 && a != "*") || a == "<X>" || a == "<*>")
}

/// get_genotypes: the locus of a VCF line, None when skipped.
fn genotypes(cols: &[&str], keep: &[usize], position: i64) -> Option<Locus> {
    let fmt = cols.get(8)?;
    let gti = fmt.split(':').position(|f| f == "GT")?;
    // bcf_get_genotypes: alleles per sample, padded to the largest ploidy
    let mut per: Vec<Vec<i32>> = Vec::with_capacity(keep.len());
    let mut maxp = 0;
    for &k in keep {
        let s = cols.get(9 + k).copied().unwrap_or(".");
        let gt = s.split(':').nth(gti).unwrap_or(".");
        let mut v = Vec::new();
        for a in gt.split(['/', '|']) {
            v.push(if a == "." || a.is_empty() { -1 } else { a.parse::<i32>().unwrap_or(-1) });
        }
        maxp = maxp.max(v.len());
        per.push(v);
    }
    if keep.is_empty() || !per.iter().flatten().any(|&a| a >= 1) {
        return None;
    }
    if maxp != 2 {
        return None;
    }
    let mut out = Vec::new();
    for (i, v) in per.iter().enumerate() {
        if v.len() != 2 {
            continue;
        }
        let mut g = [false; 2];
        let mut bad = false;
        for (j, a) in v.iter().enumerate() {
            match a {
                0 => g[j] = false,
                1 => g[j] = true,
                _ => {
                    bad = true;
                    break;
                }
            }
        }
        if bad {
            continue;
        }
        if g[0] && !g[1] {
            g = [false, true];
        }
        out.push(((i + 1) as u32, (u8::from(g[0]) << 1) | u8::from(g[1])));
    }
    Some(Locus { position, id: cols[2].to_string(), genotypes: out })
}

/// calculate_pairwise_stats(first, second)
fn pairwise(first: &Locus, second: &Locus, out: &mut Vec<LdLine>) {
    let mut c = [0i64; 16];
    let mut haps = Vec::new();
    let (a, b) = (&second.genotypes, &first.genotypes);
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i].0 == b[j].0 {
            let h = (a[i].1 << 2) | b[j].1;
            c[h as usize] += 1;
            haps.push(h);
            i += 1;
            j += 1;
        } else if a[i].0 < b[j].0 {
            i += 1;
        } else {
            j += 1;
        }
    }
    // the nine genotype pairs (first locus << 2 | second)
    let (aabb2, aabb1, aabb0) = (c[0x0], c[0x1], c[0x3]); // AABB AABb AAbb
    let (ahbb2, ahbh, ahbb0) = (c[0x4], c[0x5], c[0x7]); // AaBB AaBb Aabb
    let (abb2, abb1, abb0) = (c[0xc], c[0xd], c[0xf]); // aaBB aaBb aabb
    let n_ab = 2 * aabb2 + ahbb2 + aabb1; // nAB
    let n_ab_low = 2 * abb0 + ahbb0 + abb1; // nab
    let n_a_b = 2 * aabb0 + ahbb0 + aabb1; // nAb
    let n_ab_mix = 2 * abb2 + ahbb2 + abb1; // naB
    let dh = ahbh; // AaBb
    let n = n_ab + n_ab_low + n_a_b + n_ab_mix + 2 * dh;
    if n < MIN_GENOTYPES_LOCUS {
        return;
    }
    let (nab_c, nab_l, nab_m, nab_x, dhf) = (n_ab as f64, n_ab_low as f64, n_a_b as f64, n_ab_mix as f64, dh as f64);
    let mut theta = 0.5f64;
    let mut prev = 2.0f64;
    while (theta - prev).abs() > 0.0001 {
        prev = theta;
        let tmp = (nab_c + (1.0 - theta) * dhf) * (nab_l + (1.0 - theta) * dhf) + (nab_m + theta * dhf) * (nab_x + theta * dhf);
        theta = if tmp == 0.0 { 0.5 } else { ((nab_m + theta * dhf) * (nab_x + theta * dhf)) / tmp };
    }
    // major_freqs
    let (mut f_a_tmp, mut f_b_tmp, mut total) = (0i64, 0i64, 0i64);
    for &h in &haps {
        let t = (((h & 0x8) >> 3) + ((h & 0x4) >> 2)) as i64;
        f_a_tmp += 2 - t;
        let t = (((h & 0x2) >> 1) + (h & 0x1)) as i64;
        f_b_tmp += 2 - t;
        total += 2;
    }
    let (fa, fb) = if total == 0 { (0.0, 0.0) } else { (f_a_tmp as f64 / total as f64, f_b_tmp as f64 / total as f64) };
    let d = (nab_c + (1.0 - theta) * dhf) / n as f64 - (fa * fb);
    let tmp = fa * fb * (1.0 - fa) * (1.0 - fb);
    let r2 = if tmp == 0.0 { 0.0 } else { d * d / tmp };
    let dmax = if d < 0.0 {
        if fa * fb < (1.0 - fa) * (1.0 - fb) {
            fa * fb
        } else {
            (1.0 - fa) * (1.0 - fb)
        }
    } else if d > 0.0 {
        if fa * (1.0 - fb) < (1.0 - fa) * fb {
            fa * (1.0 - fb)
        } else {
            (1.0 - fa) * fb
        }
    } else {
        0.0
    };
    let d_prime = if dmax == 0.0 { 0.0 } else { d / dmax };
    if (r2 as f32) < MIN_R2 || (r2 as f32) > 1.0 || (d_prime as f32) > 1.0 {
        return;
    }
    let (p1, p2) = if second.position <= first.position { (second, first) } else { (first, second) };
    out.push(LdLine {
        pos1: p1.position,
        id1: p1.id.clone(),
        pos2: p2.position,
        id2: p2.id.clone(),
        r2: crate::perl::sprintf_f(r2, 6),
        d_prime: crate::perl::sprintf_f(d_prime.abs(), 6),
        n,
    });
}

/// `ld_vcf -f FILE -r REGION -s 1 -l SAMPLES -w WINDOW (-p POS | -v ID)`,
/// keeping only the lines that involve the target (the only ones its
/// callers read). `samples` is the -l argument's list.
pub fn ld_vcf(file: &str, region: &str, samples: &[String], window: i64, target: &LdTarget) -> Vec<LdLine> {
    // a list without a comma is a file name (and an empty one leaves -l
    // to take the next option as its value)
    let names: Vec<String> = if samples.len() >= 2 {
        samples.to_vec()
    } else {
        let f = samples.first().cloned().unwrap_or_else(|| "-w".into());
        match std::fs::read_to_string(&f) {
            Ok(t) => t.lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty()).collect(),
            Err(_) => {
                eprintln!("Failed to read samples list {f}");
                return vec![];
            }
        }
    };
    let parsed = parse_region(region);
    let got = with_tabix(file, |t| -> Option<(Vec<String>, Vec<String>)> {
        let (chr, beg, end) = parsed.clone()?;
        if !t.seqnames().iter().any(|s| *s == chr) {
            return None;
        }
        let header = t.header_lines().unwrap_or_default();
        let lines = if end <= beg { vec![] } else { t.query(&chr, beg + 1, end.min(1 << 31)).unwrap_or_default() };
        Some((header, lines))
    });
    let Ok(got) = got else {
        eprintln!("[E::hts_open_format] Failed to open file \"{file}\" : No such file or directory");
        eprintln!("Unable to open file {file}");
        return vec![];
    };
    if parsed.is_none() {
        eprintln!("[E::hts_parse_region] Coordinates must be > 0");
    }
    let Some((header, lines)) = got else { return vec![] };
    let hs: Vec<&str> = header.iter().find(|l| l.starts_with("#CHROM")).map(|l| l.split('\t').skip(9).collect()).unwrap_or_default();
    let want: std::collections::HashSet<&str> = names.iter().map(|s| s.as_str()).collect();
    let keep: Vec<usize> = hs.iter().enumerate().filter(|(_, s)| want.contains(*s)).map(|(i, _)| i).collect();

    let mut loci: Vec<Locus> = Vec::new();
    let mut variant_index: i64 = -1;
    let mut position = 0i64;
    for l in &lines {
        let cols: Vec<&str> = l.split('\t').collect();
        if cols.len() < 8 {
            continue;
        }
        let alts: Vec<&str> = if cols[4] == "." { vec![] } else { cols[4].split(',').collect() };
        let pos0 = crate::perl::num(cols[1]) as i64 - 1;
        position = pos0 + 2 - i64::from(is_snp(cols[3], &alts));
        if window != 0 && variant_index > 0 && (position - loci[variant_index as usize].position).abs() > window {
            continue;
        }
        if let Some(locus) = genotypes(&cols, &keep, position) {
            loci.push(locus);
            let tail = loci.len() - 1;
            match target {
                LdTarget::Variant(v) => {
                    if loci[tail].id == *v {
                        variant_index = tail as i64;
                    }
                }
                LdTarget::Position(p) => {
                    if *p == position {
                        variant_index = tail as i64;
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    match target {
        LdTarget::Position(p) => {
            // process_window(windowsize 0): each head against the loci after
            // it, until a head at the last line's position
            for h in 0..loci.len() {
                if (loci[h].position - position).abs() == 0 {
                    break;
                }
                for l in h + 1..loci.len() {
                    if loci[h].position == *p || loci[l].position == *p {
                        pairwise(&loci[l], &loci[h], &mut out);
                    }
                }
            }
        }
        LdTarget::Variant(_) => {
            if variant_index >= 0 {
                let vi = variant_index as usize;
                for l in 0..loci.len() {
                    if l == vi || (window > 0 && (loci[vi].position - loci[l].position).abs() > window) {
                        continue;
                    }
                    pairwise(&loci[l], &loci[vi], &mut out);
                }
            }
        }
    }
    out
}

// --------------------------------------------- LDFeatureContainerAdaptor

/// An LD feature container: "pos1-pos2" => population dbID => (r2,
/// d_prime, sample count), with positions named.
pub struct LdContainer {
    pub ld: PHash<PHash<(String, String, i64)>>,
    pub pos2name: HashMap<i64, String>,
    pub vf_name: Option<String>,
}

static PAD_BUCKETS: std::sync::Mutex<usize> = std::sync::Mutex::new(8);

/// LDFeatureContainerAdaptor::fetch_by_VariationFeature for one population
/// with the VCF collections. Err for a population that cannot list its
/// samples (one of the config's, not of the database).
pub fn fetch_by_vf(db: &DbMode, colls: &[Collection], vf: &crate::dbmode::DbVf, pop: &Pop, distance: i64) -> Result<LdContainer, String> {
    let (s, e) = (vf.start - distance, vf.end + distance);
    let mut pos2name: HashMap<i64, String> = HashMap::new();
    let mut container: Option<PHash<PHash<(String, String, i64)>>> = None;
    let mut any = false;
    for vc in colls {
        if !vc.has_population(db, &pop.name)? {
            continue;
        }
        any = true;
        if !pop.in_db {
            return Err("Can't call method \"db\" on an undefined value at Bio/EnsEMBL/Variation/Population.pm line 372.\n".into());
        }
        let v = db.var.clone().ok_or("no variation database")?;
        let rows = v.query(
            &format!("SELECT s.name FROM sample s JOIN sample_population sp ON sp.sample_id = s.sample_id WHERE sp.population_id = ?{}", v.natural_order("sp")),
            &[Val::Int(pop.db_id)],
        )?;
        let samples: Vec<String> = rows
            .iter()
            .map(|r| {
                let n = r[0].text().unwrap_or_default();
                if vc.sample_prefix.is_empty() {
                    n
                } else {
                    regex::Regex::new(&format!("^{}", vc.sample_prefix)).map(|re| re.replace(&n, "").into_owned()).unwrap_or(n)
                }
            })
            .collect();
        let strict = vc.strict_name_match;
        let loc2name = if strict { HashMap::new() } else { vc.location_to_name(db, &vf.chr, s, e)? };
        let file = vc.vcf_filename(&vf.chr);
        let region = format!("{}:{s}-{e}", vf.chr);
        let target = if strict { LdTarget::Variant(&vf.name) } else { LdTarget::Position(vf.start) };
        // `my %feature_container` in the loop: Perl reuses the pad's hash,
        // cleared but with the bucket array it grew to, unless the last one
        // was kept (as the container)
        let mut pad = PAD_BUCKETS.lock().unwrap_or_else(|e| e.into_inner());
        let mut fc: PHash<PHash<(String, String, i64)>> = PHash::with_buckets(*pad);
        let lines = ld_vcf(&file, &region, &samples, distance, &target);
        for l in lines {
            if l.pos1 != vf.start && l.pos2 != vf.start {
                continue;
            }
            if strict && l.id1 != vf.name && l.id2 != vf.name {
                continue;
            }
            let strip = |s: &str| s.split_once(';').map(|(a, _)| a.to_string()).unwrap_or_else(|| s.to_string());
            if strict {
                pos2name.insert(l.pos1, strip(&l.id1));
                pos2name.insert(l.pos2, strip(&l.id2));
            } else {
                let (Some(a), Some(b)) = (loc2name.get(&l.pos1).filter(|s| crate::perl::truthy(Some(s))), loc2name.get(&l.pos2).filter(|s| crate::perl::truthy(Some(s)))) else { continue };
                pos2name.insert(l.pos1, a.clone());
                pos2name.insert(l.pos2, b.clone());
            }
            fc.entry_or(&format!("{}-{}", l.pos1, l.pos2), PHash::new).insert(&pop.db_id.to_string(), (l.r2, l.d_prime, l.n));
        }
        match &mut container {
            None => {
                container = Some(fc);
                *pad = 8;
            }
            Some(c1) => {
                *pad = fc.bucket_count();
                for k in fc.keys().into_iter().map(String::from).collect::<Vec<_>>() {
                    let v2 = fc.get(&k).unwrap();
                    if let Some(v1) = c1.get_mut(&k) {
                        for pk in v2.keys().into_iter().map(String::from).collect::<Vec<_>>() {
                            if !v1.contains_key(&pk) {
                                v1.insert(&pk, v2.get(&pk).unwrap().clone());
                            }
                        }
                    } else {
                        let mut copy = PHash::new();
                        for (pk, pv) in v2.iter() {
                            copy.insert(pk, pv.clone());
                        }
                        c1.insert(&k, copy);
                    }
                }
            }
        }
    }
    if !any {
        eprintln!(
            "\n-------------------- WARNING ----------------------\nMSG: The population is not represented in the configured VCF file for fetching genotypes for LD computation.\nFILE: Bio/EnsEMBL/Variation/DBSQL/LDFeatureContainerAdaptor.pm LINE: 586\nCALLED BY: Bio/EnsEMBL/Variation/DBSQL/LDFeatureContainerAdaptor.pm  LINE: 211\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------",
            crate::runner::localtime_string(),
            crate::of::API_VERSION
        );
    }
    Ok(LdContainer { ld: container.unwrap_or_default(), pos2name, vf_name: Some(vf.name.clone()) })
}

impl LdContainer {
    /// get_all_ld_values(1): (name1, name2, r2) with name1 the container
    /// variant's side, in key order.
    pub fn ld_values(&self) -> Vec<(String, String, String)> {
        // _get_major_population: the population with most pairs
        let mut counts: PHash<i64> = PHash::new();
        for (_, pops) in self.ld.iter() {
            for (p, _) in pops.iter() {
                *counts.entry_or(p, || 0) += 1;
            }
        }
        let mut pops: Vec<(String, i64)> = counts.iter().map(|(k, v)| (k.to_string(), *v)).collect();
        pops.sort_by(|a, b| b.1.cmp(&a.1));
        let Some((major, _)) = pops.first().cloned() else { return vec![] };
        let mut out = Vec::new();
        for (key, vals) in self.ld.iter() {
            let Some(v) = vals.get(&major) else { continue };
            let (p1, p2) = key.split_once('-').unwrap_or((key, ""));
            let n1 = self.pos2name.get(&(crate::perl::num(p1) as i64)).cloned();
            let n2 = self.pos2name.get(&(crate::perl::num(p2) as i64)).cloned();
            let (a, b) = match &self.vf_name {
                Some(vn) if n1.as_deref() != Some(vn.as_str()) => (n2, n1),
                _ => (n1, n2),
            };
            let (Some(a), Some(b)) = (a.filter(|s| crate::perl::truthy(Some(s))), b.filter(|s| crate::perl::truthy(Some(s)))) else { continue };
            out.push((a, b, v.0.clone()));
        }
        out
    }
}

pub type Shared = Arc<Vec<Collection>>;
