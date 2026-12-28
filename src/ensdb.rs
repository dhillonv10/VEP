//! Local copies of Ensembl databases, built from the MySQL dumps Ensembl
//! publishes on its FTP site, with commands to keep them current.
//!
//! `vep-rs db install` downloads a database's table dumps over HTTPS,
//! verifies each against the release's CHECKSUMS file (BSD `sum`) as it
//! streams, and loads it into one SQLite file per database
//! (`{dir}/ensembl_db/{species}_{group}_{release}_{assembly}.sqlite`).
//! Nothing needs a MySQL server or a connection to port 3306.
//!
//! Each file carries a manifest (release, source, tables, checksums, when it
//! was built and last checked). `vep-rs db status` compares it with the
//! newest Ensembl release; `vep-rs db update` reloads tables whose dumps
//! changed and rebuilds databases for a newer release. Every build goes to
//! a temporary file that replaces the old one only once it is complete, so
//! an interrupted download never leaves a half-updated database. At run
//! time `freshness` warns when a database is older than the newest release.

use crate::http;
use rusqlite::{params, Connection};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

pub const DEFAULT_FTP: &str = "https://ftp.ensembl.org/pub";
const REST: &str = "https://rest.ensembl.org";
/// How long a "newest release" answer is trusted before asking again.
pub const CHECK_INTERVAL_SECS: u64 = 24 * 3600;

/// The tables vep-rs reads from each kind of database; `--tables all` loads
/// every table in the dump instead.
pub fn default_tables(group: &str) -> Option<&'static [&'static str]> {
    const CORE: &[&str] = &[
        "meta", "meta_coord", "coord_system", "seq_region", "seq_region_attrib", "seq_region_synonym", "seq_region_mapping",
        "mapping_set", "attrib_type", "assembly", "assembly_exception", "karyotype", "analysis", "analysis_description", "biotype",
        "gene", "gene_attrib", "transcript", "transcript_attrib", "exon", "exon_transcript", "translation", "translation_attrib",
        "xref", "object_xref", "external_db", "external_synonym", "identity_xref", "ontology_xref", "dependent_xref",
        "protein_feature", "interpro", "alt_allele", "alt_allele_attrib", "alt_allele_group", "dna", "data_file", "rnaproduct",
        "rnaproduct_type", "rnaproduct_attrib", "supporting_feature", "transcript_supporting_feature", "dna_align_feature",
        "protein_align_feature",
    ];
    const VARIATION: &[&str] = &[
        "meta", "meta_coord", "seq_region", "attrib", "attrib_set", "attrib_type", "source", "variation", "variation_feature",
        "variation_synonym", "variation_attrib", "failed_variation", "failed_description", "failed_variation_feature",
        "allele", "allele_code", "population", "population_synonym", "population_structure", "display_group",
        "population_genotype", "genotype_code", "publication", "variation_citation", "phenotype", "phenotype_ontology_accession",
        "phenotype_feature", "phenotype_feature_attrib", "structural_variation", "structural_variation_feature",
        "structural_variation_association", "failed_structural_variation", "variation_set", "variation_set_structure",
        "variation_set_variation", "variation_set_structural_variation", "sample", "individual", "sample_population",
        "study", "submitter", "submitter_handle", "subsnp_handle", "subsnp_map", "variation_genename", "variation_hgvs",
        // SIFT and PolyPhen (--sift, --polyphen)
        "protein_function_predictions", "translation_md5",
        // CAid input (--format caid)
        "allele_synonym",
    ];
    // --regulatory: the current regulatory build, activities and motifs
    const FUNCGEN: &[&str] = &[
        "meta", "meta_coord", "regulatory_build", "regulatory_build_epigenome", "epigenome", "feature_type",
        "regulatory_feature", "regulatory_activity", "motif_feature", "motif_feature_regulatory_feature", "binding_matrix",
        "binding_matrix_frequencies", "binding_matrix_transcription_factor_complex", "transcription_factor_complex",
        "transcription_factor_complex_composition", "transcription_factor",
    ];
    match group {
        "core" | "otherfeatures" | "cdna" | "rnaseq" => Some(CORE),
        "variation" => Some(VARIATION),
        "funcgen" => Some(FUNCGEN),
        _ => None,
    }
}

/// For a region-limited install: tables without seq_region_id that are kept
/// only for rows whose key appears in a table loaded before them.
/// (table, column, parent table, parent column)
const DEPENDENT: &[(&str, &str, &str, &str)] = &[
    ("exon_transcript", "transcript_id", "transcript", "transcript_id"),
    ("translation", "transcript_id", "transcript", "transcript_id"),
    ("transcript_attrib", "transcript_id", "transcript", "transcript_id"),
    ("gene_attrib", "gene_id", "gene", "gene_id"),
    ("translation_attrib", "translation_id", "translation", "translation_id"),
    ("protein_feature", "translation_id", "translation", "translation_id"),
    ("transcript_supporting_feature", "transcript_id", "transcript", "transcript_id"),
    ("supporting_feature", "exon_id", "exon", "exon_id"),
    ("rnaproduct", "transcript_id", "transcript", "transcript_id"),
    ("rnaproduct_attrib", "rnaproduct_id", "rnaproduct", "rnaproduct_id"),
    ("alt_allele", "gene_id", "gene", "gene_id"),
    ("variation", "variation_id", "variation_feature", "variation_id"),
    ("variation_synonym", "variation_id", "variation_feature", "variation_id"),
    ("variation_attrib", "variation_id", "variation_feature", "variation_id"),
    ("failed_variation", "variation_id", "variation_feature", "variation_id"),
    ("failed_variation_feature", "variation_feature_id", "variation_feature", "variation_feature_id"),
    ("allele", "variation_id", "variation_feature", "variation_id"),
    ("population_genotype", "variation_id", "variation_feature", "variation_id"),
    ("variation_citation", "variation_id", "variation_feature", "variation_id"),
    ("variation_set_variation", "variation_id", "variation_feature", "variation_id"),
    ("variation_genename", "variation_id", "variation_feature", "variation_id"),
    ("variation_hgvs", "variation_id", "variation_feature", "variation_id"),
    ("subsnp_map", "variation_id", "variation_feature", "variation_id"),
    ("transcript_variation", "variation_feature_id", "variation_feature", "variation_feature_id"),
    ("motif_feature_variation", "variation_feature_id", "variation_feature", "variation_feature_id"),
    ("regulatory_feature_variation", "variation_feature_id", "variation_feature", "variation_feature_id"),
    ("structural_variation", "structural_variation_id", "structural_variation_feature", "structural_variation_id"),
    ("failed_structural_variation", "structural_variation_id", "structural_variation_feature", "structural_variation_id"),
    ("variation_set_structural_variation", "structural_variation_id", "structural_variation_feature", "structural_variation_id"),
    ("structural_variation_association", "structural_variation_id", "structural_variation_feature", "structural_variation_id"),
    ("phenotype_feature_attrib", "phenotype_feature_id", "phenotype_feature", "phenotype_feature_id"),
    ("regulatory_activity", "regulatory_feature_id", "regulatory_feature", "regulatory_feature_id"),
    ("motif_feature_regulatory_feature", "motif_feature_id", "motif_feature", "motif_feature_id"),
];

// ------------------------------------------------------------ checksums

/// BSD `sum` (the algorithm of Ensembl's CHECKSUMS files) over a stream.
#[derive(Default, Clone, Copy)]
pub struct BsdSum {
    sum: u32,
    bytes: u64,
}

impl BsdSum {
    pub fn update(&mut self, buf: &[u8]) {
        let mut s = self.sum;
        for &b in buf {
            s = (s >> 1) + ((s & 1) << 15);
            s = (s + b as u32) & 0xffff;
        }
        self.sum = s;
        self.bytes += buf.len() as u64;
    }
    /// (checksum, 1 KiB blocks), as `sum` prints them.
    pub fn value(&self) -> (u32, u64) {
        (self.sum, self.bytes.div_ceil(1024))
    }
}

/// A reader that checksums what passes through it.
pub(crate) struct Summing<R> {
    pub(crate) inner: R,
    pub(crate) sum: std::sync::Arc<std::sync::Mutex<BsdSum>>,
}

impl<R: Read> Read for Summing<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.sum.lock().unwrap().update(&buf[..n]);
        Ok(n)
    }
}

/// CHECKSUMS lines: "sum blocks file".
pub fn parse_checksums(text: &str) -> HashMap<String, (u32, u64)> {
    let mut m = HashMap::new();
    for l in text.lines() {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() >= 3 {
            if let (Ok(s), Ok(b)) = (f[0].parse(), f[1].parse()) {
                m.insert(f[2].to_string(), (s, b));
            }
        }
    }
    m
}

// --------------------------------------------------------------- schema

#[derive(Debug, Clone)]
pub struct Table {
    pub name: String,
    /// column name and SQLite type
    pub cols: Vec<(String, &'static str)>,
    /// (unique, columns)
    pub keys: Vec<(bool, Vec<String>)>,
}

fn sqlite_type(mysql: &str) -> &'static str {
    let t = mysql.to_ascii_lowercase();
    if t.starts_with("int") || t.starts_with("tinyint") || t.starts_with("smallint") || t.starts_with("mediumint") || t.starts_with("bigint") {
        "INTEGER"
    } else if t.starts_with("float") || t.starts_with("double") || t.starts_with("decimal") || t.starts_with("real") {
        "REAL"
    } else {
        "TEXT"
    }
}

fn key_cols(s: &str) -> Vec<String> {
    let (Some(a), Some(b)) = (s.find('('), s.rfind(')')) else { return vec![] };
    s[a + 1..b].split(',').map(|c| c.trim().split('(').next().unwrap_or("").trim_matches('`').to_string()).filter(|c| !c.is_empty()).collect()
}

/// The CREATE TABLE statements of a MySQL schema dump.
pub fn parse_schema(sql: &str) -> Vec<Table> {
    let mut out = Vec::new();
    let mut cur: Option<Table> = None;
    for l in sql.lines() {
        let t = l.trim();
        if let Some(rest) = t.strip_prefix("CREATE TABLE ") {
            let name = rest.trim_start_matches("IF NOT EXISTS ").split_whitespace().next().unwrap_or("").trim_matches('`').to_string();
            cur = Some(Table { name, cols: vec![], keys: vec![] });
            continue;
        }
        let Some(tb) = cur.as_mut() else { continue };
        if t.starts_with(')') {
            out.push(cur.take().unwrap());
        } else if let Some(r) = t.strip_prefix('`') {
            let name = r.split('`').next().unwrap_or("").to_string();
            let ty = r[name.len() + 1..].split_whitespace().next().unwrap_or("");
            tb.cols.push((name, sqlite_type(ty)));
        } else if t.starts_with("PRIMARY KEY") || t.starts_with("UNIQUE KEY") || t.starts_with("UNIQUE INDEX") {
            tb.keys.push((true, key_cols(t)));
        } else if t.starts_with("KEY ") || t.starts_with("INDEX ") {
            tb.keys.push((false, key_cols(t)));
        }
    }
    out
}

// ---------------------------------------------------------- row parsing

/// Rows of a MySQL `SELECT ... INTO OUTFILE` dump: tab-separated fields,
/// newline-terminated rows, backslash escapes, `\N` for NULL.
pub struct DumpRows<R: BufRead> {
    r: R,
    buf: Vec<u8>,
}

impl<R: BufRead> DumpRows<R> {
    pub fn new(r: R) -> Self {
        DumpRows { r, buf: Vec::new() }
    }

    /// The next row, or None at the end.
    pub fn next_row(&mut self) -> std::io::Result<Option<Vec<Option<Vec<u8>>>>> {
        let mut fields: Vec<Option<Vec<u8>>> = Vec::new();
        let mut field: Vec<u8> = Vec::new();
        let mut null = false;
        let mut started = false;
        loop {
            if self.buf.is_empty() {
                let n = self.r.read_until(b'\n', &mut self.buf)?;
                if n == 0 {
                    if started {
                        fields.push(if null { None } else { Some(field) });
                        return Ok(Some(fields));
                    }
                    return Ok(None);
                }
            }
            let line = std::mem::take(&mut self.buf);
            let mut i = 0;
            while i < line.len() {
                started = true;
                let c = line[i];
                match c {
                    b'\\' => {
                        if i + 1 >= line.len() {
                            // the escape continues on the next read
                            break;
                        }
                        let e = line[i + 1];
                        if e == b'N' && field.is_empty() && !null {
                            null = true;
                        } else {
                            field.push(match e {
                                b'0' => 0,
                                b'b' => 8,
                                b'n' => b'\n',
                                b'r' => b'\r',
                                b't' => b'\t',
                                b'Z' => 26,
                                x => x,
                            });
                        }
                        i += 2;
                    }
                    b'\t' => {
                        fields.push(if null { None } else { Some(std::mem::take(&mut field)) });
                        field.clear();
                        null = false;
                        i += 1;
                    }
                    b'\n' => {
                        fields.push(if null { None } else { Some(field) });
                        self.buf = line[i + 1..].to_vec();
                        return Ok(Some(fields));
                    }
                    _ => {
                        field.push(c);
                        i += 1;
                    }
                }
            }
            if i < line.len() {
                // a backslash at the end of the buffer: an escaped newline
                // follows in the next line
                let mut more = Vec::new();
                let n = self.r.read_until(b'\n', &mut more)?;
                if n == 0 {
                    field.push(b'\\');
                    continue;
                }
                let mut l = vec![b'\\'];
                l.extend_from_slice(&more);
                self.buf = l;
            }
        }
    }
}

// ------------------------------------------------------------- manifest

#[derive(Debug, Clone, Default)]
pub struct Manifest {
    pub db_name: String,
    pub species: String,
    pub group: String,
    pub release: u32,
    pub assembly_suffix: String,
    pub division: String,
    pub source: String,
    pub regions: Vec<String>,
    /// "default", "all" or a comma-separated list
    pub tables_spec: String,
    pub built_at: u64,
    pub checked_at: u64,
    pub latest_seen: u32,
    /// table → (checksum, blocks, rows)
    pub tables: Vec<(String, u32, u64, u64)>,
}

pub(crate) fn now() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)
}

impl Manifest {
    pub fn read(c: &Connection) -> Result<Manifest, String> {
        let mut kv: HashMap<String, String> = HashMap::new();
        let mut st = c.prepare("SELECT key, value FROM _vep_rs_manifest").map_err(|_| "not a vep-rs Ensembl database (no manifest)".to_string())?;
        let rows = st.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, String>(1)?))).map_err(|e| e.to_string())?;
        for r in rows.flatten() {
            kv.insert(r.0, r.1);
        }
        let g = |k: &str| kv.get(k).cloned().unwrap_or_default();
        let n = |k: &str| g(k).parse::<u64>().unwrap_or(0);
        let mut m = Manifest {
            db_name: g("db_name"),
            species: g("species"),
            group: g("group"),
            release: n("release") as u32,
            assembly_suffix: g("assembly_suffix"),
            division: { let d = g("division"); if d.is_empty() { "vertebrates".into() } else { d } },
            source: g("source"),
            regions: g("regions").split(',').filter(|s| !s.is_empty()).map(String::from).collect(),
            tables_spec: g("tables_spec"),
            built_at: n("built_at"),
            checked_at: n("checked_at"),
            latest_seen: n("latest_seen") as u32,
            tables: vec![],
        };
        let mut st = c.prepare("SELECT name, checksum, blocks, row_count FROM _vep_rs_tables ORDER BY name").map_err(|e| e.to_string())?;
        let rows = st
            .query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, i64>(1)? as u32, r.get::<_, i64>(2)? as u64, r.get::<_, i64>(3)? as u64)))
            .map_err(|e| e.to_string())?;
        m.tables = rows.flatten().collect();
        Ok(m)
    }

    fn write(&self, c: &Connection) -> Result<(), String> {
        let e = |e: rusqlite::Error| e.to_string();
        c.execute_batch(
            "CREATE TABLE IF NOT EXISTS _vep_rs_manifest (key TEXT PRIMARY KEY, value TEXT);
             CREATE TABLE IF NOT EXISTS _vep_rs_tables (name TEXT PRIMARY KEY, checksum INTEGER, blocks INTEGER, row_count INTEGER);",
        )
        .map_err(e)?;
        let kv = [
            ("db_name", self.db_name.clone()),
            ("species", self.species.clone()),
            ("group", self.group.clone()),
            ("release", self.release.to_string()),
            ("assembly_suffix", self.assembly_suffix.clone()),
            ("division", self.division.clone()),
            ("source", self.source.clone()),
            ("regions", self.regions.join(",")),
            ("tables_spec", self.tables_spec.clone()),
            ("built_at", self.built_at.to_string()),
            ("checked_at", self.checked_at.to_string()),
            ("latest_seen", self.latest_seen.to_string()),
        ];
        for (k, v) in kv {
            c.execute("INSERT OR REPLACE INTO _vep_rs_manifest VALUES (?1, ?2)", params![k, v]).map_err(e)?;
        }
        c.execute("DELETE FROM _vep_rs_tables", []).map_err(e)?;
        for (n, s, b, r) in &self.tables {
            c.execute("INSERT INTO _vep_rs_tables VALUES (?1, ?2, ?3, ?4)", params![n, *s as i64, *b as i64, *r as i64]).map_err(e)?;
        }
        Ok(())
    }
}

// --------------------------------------------------------------- remote

pub const DEFAULT_EG_FTP: &str = "https://ftp.ensemblgenomes.ebi.ac.uk/pub";
/// Ensembl Genomes divisions, searched when a database is not in the main
/// (vertebrate) release. Their release number is Ensembl's minus 53.
pub const EG_DIVISIONS: &[&str] = &["fungi", "plants", "metazoa", "protists"];
const EG_OFFSET: u32 = 53;

/// The FTP sites to download from.
#[derive(Clone)]
pub struct Sites {
    pub ens: String,
    pub eg: String,
}

impl Default for Sites {
    fn default() -> Self {
        Sites { ens: DEFAULT_FTP.into(), eg: DEFAULT_EG_FTP.into() }
    }
}

/// Where a release's dumps are for a division: human GRCh37 lives under
/// /grch37; Ensembl Genomes divisions number their releases separately.
pub fn release_base(sites: &Sites, division: &str, species: &str, assembly: Option<&str>, release: u32) -> String {
    if division != "vertebrates" {
        return format!("{}/{division}/release-{}/mysql", sites.eg, release.saturating_sub(EG_OFFSET));
    }
    let grch37 = assembly.is_some_and(|a| a.eq_ignore_ascii_case("GRCh37") || a == "37") && species == "homo_sapiens";
    if grch37 {
        format!("{}/grch37/release-{release}/mysql", sites.ens)
    } else {
        format!("{}/release-{release}/mysql", sites.ens)
    }
}

pub(crate) fn fetch_text(url: &str) -> Result<String, String> {
    fetch_text_t(url, 120)
}

fn fetch_text_t(url: &str, secs: u64) -> Result<String, String> {
    let r = http::get(url, &http::Request { timeout_secs: Some(secs), ..Default::default() })?;
    if !(200..300).contains(&r.status) {
        return Err(format!("HTTP {} for {url}", r.status));
    }
    Ok(String::from_utf8_lossy(&r.body).into_owned())
}

/// The href targets of an HTML directory listing.
pub(crate) fn listing(url: &str) -> Result<Vec<String>, String> {
    let t = fetch_text(&format!("{}/", url.trim_end_matches('/')))?;
    Ok(t.split("href=\"").skip(1).filter_map(|s| s.split('"').next()).map(|s| s.trim_end_matches('/').to_string()).collect())
}

/// The newest Ensembl release: the REST server's answer, else the highest
/// release-N directory on the FTP site.
pub fn latest_release(ftp: &str) -> Result<u32, String> {
    latest_release_t(ftp, 120)
}

fn latest_release_t(ftp: &str, secs: u64) -> Result<u32, String> {
    if ftp == DEFAULT_FTP {
        if let Ok(t) = fetch_text_t(&format!("{REST}/info/data?content-type=application/json"), secs) {
            if let Ok(crate::json::J::O(m)) = crate::json::parse(t.trim()) {
                if let Some(crate::json::J::A(a)) = m.get("releases") {
                    if let Some(r) = a.iter().filter_map(|x| if let crate::json::J::N(n) = x { n.parse::<u32>().ok() } else { None }).max() {
                        return Ok(r);
                    }
                }
            }
        }
    }
    listing(ftp)?
        .iter()
        .filter_map(|h| h.strip_prefix("release-").and_then(|n| n.parse::<u32>().ok()))
        .max()
        .ok_or_else(|| format!("no release-N directories at {ftp}"))
}

/// The database directory of a release for a species and group in one
/// listing: {species}_{group}_{release}_{asm}, or with an Ensembl Genomes
/// release first ({species}_{group}_{eg}_{release}_{asm}).
pub fn find_db(names: &[String], species: &str, group: &str, release: u32, assembly: Option<&str>) -> Option<String> {
    let prefix = format!("{species}_{group}_");
    let cands: Vec<&String> = names
        .iter()
        .filter(|h| {
            let Some(rest) = h.strip_prefix(&prefix) else { return false };
            let f: Vec<&str> = rest.split('_').collect();
            let rel = release.to_string();
            let eg = release.saturating_sub(EG_OFFSET).to_string();
            match f.len() {
                2 => f[0] == rel,
                3 => f[0] == eg && f[1] == rel,
                _ => false,
            }
        })
        .collect();
    if cands.len() > 1 {
        if let Some(a) = assembly {
            let digits: String = a.chars().filter(|c| c.is_ascii_digit()).collect();
            if let Some(c) = cands.iter().find(|c| c.ends_with(&format!("_{digits}"))) {
                return Some(c.to_string());
            }
        }
    }
    cands.first().map(|c| c.to_string())
}

/// Find a database: in `division` first, then the main release, then the
/// Ensembl Genomes divisions. Returns (division, base URL, name).
pub fn locate(sites: &Sites, division: &str, species: &str, group: &str, release: u32, assembly: Option<&str>) -> Result<(String, String, String), String> {
    let mut order: Vec<&str> = vec![division];
    for d in std::iter::once("vertebrates").chain(EG_DIVISIONS.iter().copied()) {
        if !order.contains(&d) {
            order.push(d);
        }
    }
    let mut tried = Vec::new();
    for d in order {
        let base = release_base(sites, d, species, assembly, release);
        match listing(&base) {
            Ok(names) => {
                if let Some(n) = find_db(&names, species, group, release, assembly) {
                    return Ok((d.to_string(), base, n));
                }
            }
            Err(e) => tried.push(format!("{d}: {e}")),
        }
        if !tried.iter().any(|t| t.starts_with(d)) {
            tried.push(format!("{d}: not listed"));
        }
    }
    Err(format!("no {group} database for {species} in Ensembl release {release} ({})", tried.join("; ")))
}

// ---------------------------------------------------------------- build

pub struct InstallOpts {
    pub dir: PathBuf,
    pub sites: Sites,
    pub division: String,
    pub species: String,
    pub assembly: Option<String>,
    pub groups: Vec<String>,
    /// groups skipped with a note when the species has none
    pub optional: Vec<String>,
    pub release: Option<u32>,
    pub regions: Vec<String>,
    pub tables: String,
    pub quiet: bool,
}

pub fn db_dir(dir: &Path) -> PathBuf {
    dir.join("ensembl_db")
}

fn say(quiet: bool, m: &str) {
    if !quiet {
        eprintln!("{m}");
    }
}

fn choose_tables(spec: &str, group: &str, schema: &[Table]) -> Vec<String> {
    let all: Vec<String> = schema.iter().map(|t| t.name.clone()).collect();
    let mut want: Vec<String> = match spec {
        "all" => all.clone(),
        "" | "default" => match default_tables(group) {
            Some(d) => d.iter().map(|s| s.to_string()).collect(),
            None => all.clone(),
        },
        s => {
            let mut base: Vec<String> = Vec::new();
            for t in s.split(',') {
                if let Some(x) = t.strip_prefix('+') {
                    if base.is_empty() {
                        base = default_tables(group).map(|d| d.iter().map(|s| s.to_string()).collect()).unwrap_or_else(|| all.clone());
                    }
                    base.push(x.to_string());
                } else {
                    base.push(t.to_string());
                }
            }
            base
        }
    };
    want.retain(|t| all.contains(t));
    // meta is always needed (release and assembly checks)
    if !want.iter().any(|t| t == "meta") && all.iter().any(|t| t == "meta") {
        want.push("meta".into());
    }
    if !want.iter().any(|t| t == "seq_region") && all.iter().any(|t| t == "seq_region") {
        want.push("seq_region".into());
    }
    want.sort();
    want.dedup();
    want
}

/// Load order: seq_region, then tables with seq_region_id, then the tables
/// that depend on them, then everything else.
fn load_order(tables: &[String], schema: &[Table]) -> Vec<String> {
    let has_sr = |t: &str| schema.iter().find(|s| s.name == t).is_some_and(|s| s.cols.iter().any(|(c, _)| c == "seq_region_id"));
    let rank = |t: &str| -> usize {
        if t == "seq_region" {
            0
        } else if t == "assembly" {
            // maps the chosen regions to the contigs that hold their sequence
            1
        } else if has_sr(t) {
            2
        } else if let Some(d) = DEPENDENT.iter().position(|d| d.0 == t) {
            // dependents of dependents (translation → translation_attrib)
            let parent = DEPENDENT[d].2;
            if DEPENDENT.iter().any(|x| x.0 == parent) { 4 } else { 3 }
        } else {
            5
        }
    };
    let mut v = tables.to_vec();
    v.sort_by_key(|t| (rank(t), t.clone()));
    v
}

struct Loader<'a> {
    conn: &'a Connection,
    regions: &'a [String],
    /// seq_region_ids in the regions
    sr_ids: Option<HashSet<i64>>,
    /// (table, column) → kept values, for dependents
    kept: HashMap<(String, String), HashSet<i64>>,
}

impl Loader<'_> {
    fn load(&mut self, url: &str, t: &Table, expect: Option<(u32, u64)>, quiet: bool) -> Result<(u32, u64, u64), String> {
        let e = |e: rusqlite::Error| format!("{}: {e}", t.name);
        let cols: Vec<String> = t.cols.iter().map(|(c, ty)| format!("\"{c}\" {ty}")).collect();
        self.conn.execute(&format!("DROP TABLE IF EXISTS \"{}\"", t.name), []).map_err(e)?;
        self.conn.execute(&format!("CREATE TABLE \"{}\" ({})", t.name, cols.join(", ")), []).map_err(e)?;
        let sum = std::sync::Arc::new(std::sync::Mutex::new(BsdSum::default()));
        let mut tries = 0;
        let reader = loop {
            match http::get_reader(url) {
                Ok(r) => break r,
                Err(err) if tries < 3 => {
                    tries += 1;
                    say(quiet, &format!("  retrying {} ({err})", t.name));
                    std::thread::sleep(std::time::Duration::from_secs(5 * tries));
                }
                Err(err) => return Err(err),
            }
        };
        let summing = Summing { inner: reader, sum: sum.clone() };
        let gz = flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, summing));
        let mut rows = DumpRows::new(BufReader::with_capacity(1 << 20, gz));
        // region filters
        let sr_col = if self.sr_ids.is_some() && t.name != "seq_region" { t.cols.iter().position(|(c, _)| c == "seq_region_id") } else { None };
        let dep = if self.regions.is_empty() || sr_col.is_some() {
            None
        } else {
            DEPENDENT
                .iter()
                .find(|d| d.0 == t.name)
                .and_then(|d| Some((t.cols.iter().position(|(c, _)| c == d.1)?, self.kept.get(&(d.2.to_string(), d.3.to_string()))?)))
        };
        // columns other tables are filtered by
        let record: Vec<(usize, String)> = if self.regions.is_empty() {
            vec![]
        } else {
            DEPENDENT.iter().filter(|d| d.2 == t.name).filter_map(|d| Some((t.cols.iter().position(|(c, _)| c == d.3)?, d.3.to_string()))).collect()
        };
        let mut recorded: HashMap<String, HashSet<i64>> = HashMap::new();
        let ph: Vec<String> = (1..=t.cols.len()).map(|i| format!("?{i}")).collect();
        let tx = self.conn.unchecked_transaction().map_err(e)?;
        let mut n = 0u64;
        {
            let mut ins = tx.prepare(&format!("INSERT INTO \"{}\" VALUES ({})", t.name, ph.join(","))).map_err(e)?;
            let num = |v: &Option<Vec<u8>>| v.as_ref().and_then(|b| std::str::from_utf8(b).ok()).and_then(|s| s.parse::<i64>().ok());
            while let Some(mut row) = rows.next_row().map_err(|err| format!("{}: {err}", t.name))? {
                row.resize(t.cols.len(), None);
                if let Some(i) = sr_col {
                    if !num(&row[i]).is_some_and(|id| self.sr_ids.as_ref().unwrap().contains(&id)) {
                        continue;
                    }
                }
                if let Some((i, set)) = dep {
                    if !num(&row[i]).is_some_and(|id| set.contains(&id)) {
                        continue;
                    }
                }
                for (i, c) in &record {
                    if let Some(v) = num(&row[*i]) {
                        recorded.entry(c.clone()).or_default().insert(v);
                    }
                }
                let vals: Vec<rusqlite::types::Value> = row
                    .into_iter()
                    .zip(&t.cols)
                    .map(|(v, (_, ty))| match v {
                        None => rusqlite::types::Value::Null,
                        Some(b) => match String::from_utf8(b) {
                            Ok(s) => match *ty {
                                "INTEGER" => s.parse::<i64>().map(rusqlite::types::Value::Integer).unwrap_or(rusqlite::types::Value::Text(s)),
                                "REAL" => s.parse::<f64>().map(rusqlite::types::Value::Real).unwrap_or(rusqlite::types::Value::Text(s)),
                                _ => rusqlite::types::Value::Text(s),
                            },
                            Err(b) => rusqlite::types::Value::Blob(b.into_bytes()),
                        },
                    })
                    .collect();
                ins.execute(rusqlite::params_from_iter(vals)).map_err(e)?;
                n += 1;
            }
        }
        tx.commit().map_err(e)?;
        // drain anything after the gzip members, so the checksum covers the file
        let got = sum.lock().unwrap().value();
        if let Some(x) = expect {
            if x != got {
                return Err(format!("{}: checksum mismatch (expected {} {}, got {} {}); the download was damaged or the dump changed during it", t.name, x.0, x.1, got.0, got.1));
            }
        }
        for (c, set) in recorded {
            self.kept.insert((t.name.clone(), c), set);
        }
        if t.name == "assembly" {
            self.expand_assembly()?;
        }
        if t.name == "seq_region" && !self.regions.is_empty() {
            let mut ids = HashSet::new();
            let mut st = self.conn.prepare("SELECT seq_region_id, name FROM seq_region").map_err(e)?;
            let r = st.query_map([], |r| Ok((r.get::<_, i64>(0)?, r.get::<_, String>(1)?))).map_err(e)?;
            for (id, name) in r.flatten() {
                let bare = name.strip_prefix("chr").unwrap_or(&name);
                if self.regions.iter().any(|x| x == &name || x.strip_prefix("chr").unwrap_or(x) == bare) {
                    ids.insert(id);
                }
            }
            if ids.is_empty() {
                return Err(format!("none of the regions {} is a seq_region of this database", self.regions.join(",")));
            }
            self.sr_ids = Some(ids);
        }
        Ok((got.0, got.1, n))
    }

    /// Add the seq_regions assembled into the chosen ones (contigs and
    /// other components, all levels down) and those they are part of.
    fn expand_assembly(&mut self) -> Result<(), String> {
        let Some(ids) = self.sr_ids.as_mut() else { return Ok(()) };
        let e = |e: rusqlite::Error| format!("assembly: {e}");
        let mut st = self.conn.prepare("SELECT asm_seq_region_id, cmp_seq_region_id FROM assembly").map_err(e)?;
        let pairs: Vec<(i64, i64)> = st.query_map([], |r| Ok((r.get(0)?, r.get(1)?))).map_err(e)?.flatten().collect();
        let chosen = ids.clone();
        let mut changed = true;
        while changed {
            changed = false;
            for (a, c) in &pairs {
                if ids.contains(a) && ids.insert(*c) {
                    changed = true;
                }
            }
        }
        // assemblies a chosen component belongs to (a region named by contig)
        for (a, c) in &pairs {
            if chosen.contains(c) {
                ids.insert(*a);
            }
        }
        Ok(())
    }

    fn index(&self, t: &Table) -> Result<(), String> {
        for (i, (uniq, cols)) in t.keys.iter().enumerate() {
            if cols.is_empty() {
                continue;
            }
            let cl: Vec<String> = cols.iter().map(|c| format!("\"{c}\"")).collect();
            // uniqueness is not enforced: a region-limited copy may hold
            // partial rows, and the dumps are already consistent
            let _ = uniq;
            self.conn
                .execute(&format!("CREATE INDEX IF NOT EXISTS \"{}_k{i}\" ON \"{}\" ({})", t.name, t.name, cl.join(",")), [])
                .map_err(|e| format!("{}: {e}", t.name))?;
        }
        Ok(())
    }
}

fn fetch_schema(url: &str) -> Result<Vec<Table>, String> {
    let mut gz = flate2::read::MultiGzDecoder::new(http::get_reader(url)?);
    let mut s = String::new();
    gz.read_to_string(&mut s).map_err(|e| format!("{url}: {e}"))?;
    Ok(parse_schema(&s))
}

/// Build (or rebuild) one database into `path`, reusing tables of `old`
/// whose checksums have not changed.
fn build(m: &mut Manifest, path: &Path, old: Option<&Path>, quiet: bool) -> Result<(), String> {
    let base = &m.source;
    let sums = parse_checksums(&fetch_text(&format!("{base}/CHECKSUMS"))?);
    let schema = fetch_schema(&format!("{base}/{}.sql.gz", m.db_name))?;
    let tables = choose_tables(&m.tables_spec, &m.group, &schema);
    let tmp = path.with_extension("sqlite.partial");
    let _ = std::fs::remove_file(&tmp);
    // start from the old file so unchanged tables need no download
    let old_manifest = match old {
        Some(o) if o.exists() => {
            std::fs::copy(o, &tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
            let c = Connection::open(&tmp).map_err(|e| e.to_string())?;
            Manifest::read(&c).ok()
        }
        _ => None,
    };
    let conn = Connection::open(&tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
    conn.execute_batch("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA cache_size=-200000;").map_err(|e| e.to_string())?;
    let mut loader = Loader { conn: &conn, regions: &m.regions, sr_ids: None, kept: HashMap::new() };
    // a regulation database has no seq_region table: its features use the
    // core's ids, so a region-limited copy takes them from the core copy
    if m.group == "funcgen" && !m.regions.is_empty() {
        let core = path.with_file_name(format!("{}.sqlite", m.db_name.replacen("_funcgen_", "_core_", 1)));
        let c = Connection::open_with_flags(&core, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY)
            .map_err(|e| format!("--regions for {} needs the core database installed first ({}): {e}", m.db_name, core.display()))?;
        let mut st = c.prepare("SELECT seq_region_id, name FROM seq_region").map_err(|e| e.to_string())?;
        let mut ids = HashSet::new();
        for (id, name) in st.query_map([], |r| Ok((r.get::<_, i64>(0)?, r.get::<_, String>(1)?))).map_err(|e| e.to_string())?.flatten() {
            let bare = name.strip_prefix("chr").unwrap_or(&name);
            if m.regions.iter().any(|x| x == &name || x.strip_prefix("chr").unwrap_or(x) == bare) {
                ids.insert(id);
            }
        }
        loader.sr_ids = Some(ids);
    }
    let same_regions = old_manifest.as_ref().is_some_and(|o| o.regions == m.regions);
    let order = load_order(&tables, &schema);
    m.tables.clear();
    let mut reloaded = false;
    for name in &order {
        let t = schema.iter().find(|s| &s.name == name).unwrap();
        let file = format!("{name}.txt.gz");
        let expect = sums.get(&file).copied();
        let prev = old_manifest.as_ref().and_then(|o| o.tables.iter().find(|x| &x.0 == name).cloned());
        // a reloaded parent changes which rows its dependents keep
        let parent_reloaded = reloaded && !m.regions.is_empty();
        if let (Some(p), Some(x)) = (&prev, expect) {
            if (p.1, p.2) == x && same_regions && !parent_reloaded {
                say(quiet, &format!("  {name}: unchanged"));
                m.tables.push(p.clone());
                if !m.regions.is_empty() {
                    // rebuild the filter sets from what is stored
                    let mut l2 = Loader { conn: &conn, regions: &m.regions, sr_ids: loader.sr_ids.take(), kept: std::mem::take(&mut loader.kept) };
                    remember(&mut l2, t)?;
                    loader.sr_ids = l2.sr_ids;
                    loader.kept = l2.kept;
                }
                continue;
            }
        }
        if expect.is_none() {
            say(quiet, &format!("  {name}: no dump in this release, skipped"));
            continue;
        }
        say(quiet, &format!("  {name}: downloading"));
        let (s, b, n) = loader.load(&format!("{base}/{file}"), t, expect, quiet)?;
        loader.index(t)?;
        reloaded = true;
        m.tables.push((name.clone(), s, b, n));
    }
    // drop tables no longer wanted
    if let Some(o) = &old_manifest {
        for (n, ..) in &o.tables {
            if !tables.contains(n) {
                let _ = conn.execute(&format!("DROP TABLE IF EXISTS \"{n}\""), []);
            }
        }
    }
    // table statistics, so SQLite plans the API's joins (xref lookups by
    // name, above all) as MySQL would
    if reloaded || !conn.query_row("SELECT count(*) FROM sqlite_master WHERE name = 'sqlite_stat1'", [], |r| r.get::<_, i64>(0)).is_ok_and(|n| n > 0) {
        say(quiet, "  analysing tables");
        conn.execute_batch("ANALYZE").map_err(|e| e.to_string())?;
    }
    m.built_at = now();
    m.checked_at = now();
    m.write(&conn)?;
    drop(loader);
    conn.close().map_err(|(_, e)| e.to_string())?;
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(())
}

/// Rebuild the region filter sets from a table already in the database.
fn remember(l: &mut Loader, t: &Table) -> Result<(), String> {
    let e = |e: rusqlite::Error| format!("{}: {e}", t.name);
    if t.name == "seq_region" {
        let mut ids = HashSet::new();
        let mut st = l.conn.prepare("SELECT seq_region_id FROM seq_region").map_err(e)?;
        for id in st.query_map([], |r| r.get::<_, i64>(0)).map_err(e)?.flatten() {
            ids.insert(id);
        }
        // a region-limited copy keeps all seq_regions; narrow to the regions
        let mut st = l.conn.prepare("SELECT seq_region_id, name FROM seq_region").map_err(e)?;
        let mut keep = HashSet::new();
        for (id, name) in st.query_map([], |r| Ok((r.get::<_, i64>(0)?, r.get::<_, String>(1)?))).map_err(e)?.flatten() {
            let bare = name.strip_prefix("chr").unwrap_or(&name).to_string();
            if l.regions.iter().any(|x| x == &name || x.strip_prefix("chr").unwrap_or(x) == bare) {
                keep.insert(id);
            }
        }
        l.sr_ids = Some(keep);
        return Ok(());
    }
    if t.name == "assembly" {
        return l.expand_assembly();
    }
    for d in DEPENDENT.iter().filter(|d| d.2 == t.name) {
        if t.cols.iter().any(|(c, _)| c == d.3) {
            let mut set = HashSet::new();
            let mut st = l.conn.prepare(&format!("SELECT \"{}\" FROM \"{}\"", d.3, t.name)).map_err(e)?;
            for v in st.query_map([], |r| r.get::<_, Option<i64>>(0)).map_err(e)?.flatten().flatten() {
                set.insert(v);
            }
            l.kept.insert((t.name.clone(), d.3.to_string()), set);
        }
    }
    Ok(())
}

pub fn db_path(dir: &Path, db_name: &str) -> PathBuf {
    db_dir(dir).join(format!("{db_name}.sqlite"))
}

pub fn install(o: &InstallOpts) -> Result<Vec<PathBuf>, String> {
    let release = match o.release {
        Some(r) => r,
        None => latest_release(&o.sites.ens)?,
    };
    std::fs::create_dir_all(db_dir(&o.dir)).map_err(|e| format!("{}: {e}", db_dir(&o.dir).display()))?;
    let mut out = Vec::new();
    for g in &o.groups {
        let (division, base, name) = match locate(&o.sites, &o.division, &o.species, g, release, o.assembly.as_deref()) {
            Ok(x) => x,
            Err(e) if o.optional.contains(g) => {
                say(o.quiet, &format!("No {g} database for {} in release {release}; skipping it ({e})", o.species));
                continue;
            }
            Err(e) => return Err(e),
        };
        let path = db_path(&o.dir, &name);
        say(o.quiet, &format!("Installing {name} (Ensembl release {release}, {division}) into {}", path.display()));
        let mut m = Manifest {
            db_name: name.clone(),
            species: o.species.clone(),
            group: g.clone(),
            release,
            assembly_suffix: name.rsplit('_').next().unwrap_or("").to_string(),
            division,
            source: format!("{base}/{name}"),
            regions: o.regions.clone(),
            tables_spec: o.tables.clone(),
            latest_seen: release,
            ..Default::default()
        };
        let old = path.exists().then_some(path.as_path());
        build(&mut m, &path, old, o.quiet)?;
        say(o.quiet, &format!("Done: {} tables, {} rows", m.tables.len(), m.tables.iter().map(|t| t.3).sum::<u64>()));
        out.push(path);
    }
    Ok(out)
}

/// The installed databases in a directory.
pub fn installed(dir: &Path) -> Vec<(PathBuf, Manifest)> {
    let mut v = Vec::new();
    if let Ok(rd) = std::fs::read_dir(db_dir(dir)) {
        for e in rd.flatten() {
            let p = e.path();
            if p.extension().is_some_and(|x| x == "sqlite") {
                if let Ok(c) = Connection::open_with_flags(&p, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY) {
                    if let Ok(m) = Manifest::read(&c) {
                        v.push((p, m));
                    }
                }
            }
        }
    }
    v.sort_by(|a, b| a.1.db_name.cmp(&b.1.db_name));
    v
}

#[derive(Debug, PartialEq)]
pub enum Fresh {
    Current,
    /// a newer release is published
    Outdated { latest: u32 },
    /// the dumps of this release changed since the build
    Changed(Vec<String>),
    /// could not ask (offline, network error)
    Unknown(String),
}

/// Compare a database with the newest release, asking the network at most
/// once per CHECK_INTERVAL_SECS unless `force`. Records the answer.
pub fn freshness(path: &Path, sites: &Sites, force: bool) -> Result<(Manifest, Fresh), String> {
    let c = Connection::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut m = Manifest::read(&c)?;
    if !force && now().saturating_sub(m.checked_at) < CHECK_INTERVAL_SECS {
        let f = if m.latest_seen > m.release { Fresh::Outdated { latest: m.latest_seen } } else { Fresh::Current };
        return Ok((m, f));
    }
    let latest = match latest_release(&sites.ens) {
        Ok(l) => l,
        Err(e) => return Ok((m, Fresh::Unknown(e))),
    };
    m.latest_seen = latest;
    m.checked_at = now();
    let f = if latest > m.release {
        Fresh::Outdated { latest }
    } else if force {
        match fetch_text(&format!("{}/CHECKSUMS", m.source)) {
            Ok(t) => {
                let sums = parse_checksums(&t);
                let changed: Vec<String> = m
                    .tables
                    .iter()
                    .filter(|(n, s, b, _)| sums.get(&format!("{n}.txt.gz")).is_some_and(|x| *x != (*s, *b)))
                    .map(|t| t.0.clone())
                    .collect();
                if changed.is_empty() { Fresh::Current } else { Fresh::Changed(changed) }
            }
            Err(e) => Fresh::Unknown(e),
        }
    } else {
        Fresh::Current
    };
    // record the check; a read-only file just skips this
    let _ = c.execute("INSERT OR REPLACE INTO _vep_rs_manifest VALUES ('checked_at', ?1)", params![m.checked_at.to_string()]);
    let _ = c.execute("INSERT OR REPLACE INTO _vep_rs_manifest VALUES ('latest_seen', ?1)", params![m.latest_seen.to_string()]);
    Ok((m, f))
}

/// Bring one installed database up to date: rebuild it for the newest
/// release (replacing the old file once the new one is complete), or
/// reload the tables whose dumps changed.
pub fn update(path: &Path, sites: &Sites, to_release: Option<u32>, keep_old: bool, quiet: bool) -> Result<PathBuf, String> {
    let c = Connection::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let m = Manifest::read(&c)?;
    drop(c);
    let latest = match to_release {
        Some(r) => r,
        None => latest_release(&sites.ens)?,
    };
    let dir = path.parent().and_then(|p| p.parent()).unwrap_or(Path::new(".")).to_path_buf();
    if latest > m.release {
        let assembly = Some(m.assembly_suffix.as_str());
        let (division, base, name) = locate(sites, &m.division, &m.species, &m.group, latest, assembly)?;
        let new_path = db_path(&dir, &name);
        say(quiet, &format!("Updating {} (release {}) to {name} (release {latest})", m.db_name, m.release));
        if division != m.division {
            say(quiet, &format!("  {} moved from Ensembl {} to Ensembl {division}", m.species, m.division));
        }
        let mut nm = Manifest {
            db_name: name.clone(),
            species: m.species.clone(),
            group: m.group.clone(),
            release: latest,
            assembly_suffix: name.rsplit('_').next().unwrap_or("").to_string(),
            division,
            source: format!("{base}/{name}"),
            regions: m.regions.clone(),
            tables_spec: m.tables_spec.clone(),
            latest_seen: latest,
            ..Default::default()
        };
        build(&mut nm, &new_path, None, quiet)?;
        if !keep_old && new_path != path {
            std::fs::remove_file(path).map_err(|e| format!("{}: {e}", path.display()))?;
            say(quiet, &format!("Removed {}", path.display()));
        }
        return Ok(new_path);
    }
    say(quiet, &format!("Checking {} (release {}) for changed dumps", m.db_name, m.release));
    let mut nm = m.clone();
    build(&mut nm, path, Some(path), quiet)?;
    Ok(path.to_path_buf())
}

// ------------------------------------------- run-time release checks

/// The newest Ensembl release as last seen, from `{dir}/.vep_rs_release`,
/// asking the network (briefly) when that answer is over a day old and
/// `online`. None when it is unknown.
pub fn known_latest(dir: &Path, online: bool) -> Option<u32> {
    let f = dir.join(".vep_rs_release");
    let saved = std::fs::read_to_string(&f).ok().and_then(|t| {
        let mut it = t.split_whitespace();
        Some((it.next()?.parse::<u32>().ok()?, it.next()?.parse::<u64>().ok()?))
    });
    if let Some((r, at)) = saved {
        if now().saturating_sub(at) < CHECK_INTERVAL_SECS || !online {
            return Some(r);
        }
    }
    if !online || std::env::var_os("VEP_RS_NO_UPDATE_CHECK").is_some() {
        return saved.map(|s| s.0);
    }
    match latest_release_t(DEFAULT_FTP, 5) {
        Ok(r) => {
            // remembered for a day, even before anything is installed in dir
            let _ = std::fs::create_dir_all(dir);
            let _ = std::fs::write(&f, format!("{r} {}\n", now()));
            Some(r)
        }
        Err(_) => saved.map(|s| s.0),
    }
}

/// A warning when data of release `have` is older than the newest release.
pub fn release_notice(dir: &Path, have: u32, what: &str, how: &str, online: bool) -> Option<String> {
    if std::env::var_os("VEP_RS_NO_UPDATE_CHECK").is_some() {
        return None;
    }
    let latest = known_latest(dir, online)?;
    (latest > have).then(|| format!("WARNING: {what} is from Ensembl release {have}, but release {latest} is available; update with: {how}\n"))
}

// ------------------------------------------------------------------ CLI

pub const USAGE: &str = "\
vep-rs db: local copies of Ensembl databases (no MySQL server needed)

  vep-rs db install --species SPECIES [--assembly ASM] [--groups core,variation] [--regulatory]
                    [--release N] [--regions 21,22] [--tables default|all|t1,t2|+t3]
  vep-rs db status  [--check]        installed databases and whether they are current
  vep-rs db update  [--db NAME] [--release N] [--keep_old]
  vep-rs db remove  NAME

Common options:
  --dir DIR      data directory (default $HOME/.vep); databases go in DIR/ensembl_db
  --division D   vertebrates (default), fungi, plants, metazoa or protists;
                 a database not found there is looked for in the others
  --url URL      Ensembl FTP base (default https://ftp.ensembl.org/pub)
  --eg_url URL   Ensembl Genomes FTP base (default https://ftp.ensemblgenomes.ebi.ac.uk/pub)
  --quiet        no progress messages

Releases are Ensembl release numbers (Ensembl Genomes = Ensembl - 53).
install fetches the core and variation databases (variation only where the
species has one) unless --groups names others, such as otherfeatures or
funcgen; --regulatory adds the regulation (funcgen) database where the species
has one, for --database --regulatory. It downloads the newest release unless --release is given. --regions
keeps only the rows on those sequences (the full dumps are still streamed).
update rebuilds a database for the newest release, or reloads the tables
whose dumps changed; the old file is replaced only after the new one is
complete and verified.
";

pub fn cli(args: &[String]) -> Result<(), String> {
    let mut opts: HashMap<String, String> = HashMap::new();
    let mut pos: Vec<String> = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        if let Some(k) = a.strip_prefix("--") {
            let flag = matches!(k, "quiet" | "keep_old" | "check" | "help" | "regulatory");
            if flag {
                opts.insert(k.into(), "1".into());
            } else {
                let v = args.get(i + 1).ok_or_else(|| format!("--{k} needs a value"))?;
                opts.insert(k.into(), v.clone());
                i += 1;
            }
        } else {
            pos.push(a.clone());
        }
        i += 1;
    }
    let dir = opts
        .get("dir")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(std::env::var("HOME").unwrap_or_else(|_| ".".into())).join(".vep"));
    let sites = Sites {
        ens: opts.get("url").map(|u| u.trim_end_matches('/').to_string()).unwrap_or_else(|| DEFAULT_FTP.to_string()),
        eg: opts.get("eg_url").map(|u| u.trim_end_matches('/').to_string()).unwrap_or_else(|| DEFAULT_EG_FTP.to_string()),
    };
    let quiet = opts.contains_key("quiet");
    let list = |k: &str| -> Vec<String> { opts.get(k).map(|s| s.split(',').filter(|x| !x.is_empty()).map(String::from).collect()).unwrap_or_default() };
    let release = match opts.get("release") {
        Some(r) => Some(r.parse::<u32>().map_err(|_| format!("--release {r}: not a release number"))?),
        None => None,
    };
    match pos.first().map(String::as_str) {
        Some("install") => {
            let species = opts.get("species").ok_or("db install needs --species")?.to_ascii_lowercase();
            let species = crate::dbmode::species_alias(&species);
            let default_groups = list("groups").is_empty();
            // --database reads both; a species without variation data gets core only
            let mut groups = if default_groups { vec!["core".to_string(), "variation".to_string()] } else { list("groups") };
            // --regulatory adds the regulation database, where there is one
            let regulatory = opts.contains_key("regulatory");
            if regulatory && !groups.iter().any(|g| g == "funcgen") {
                groups.push("funcgen".to_string());
            }
            let mut optional = if default_groups { vec!["variation".to_string()] } else { vec![] };
            if regulatory {
                optional.push("funcgen".to_string());
            }
            install(&InstallOpts {
                dir,
                sites,
                division: opts.get("division").cloned().unwrap_or_else(|| "vertebrates".into()),
                species,
                assembly: opts.get("assembly").cloned(),
                groups,
                release,
                regions: list("regions"),
                tables: opts.get("tables").cloned().unwrap_or_else(|| "default".into()),
                optional,
                quiet,
            })?;
            Ok(())
        }
        Some("status") => {
            let dbs = installed(&dir);
            if dbs.is_empty() {
                println!("No Ensembl databases in {}", db_dir(&dir).display());
                return Ok(());
            }
            for (p, _) in dbs {
                let (m, f) = freshness(&p, &sites, opts.contains_key("check"))?;
                let state = match f {
                    Fresh::Current => "current".to_string(),
                    Fresh::Outdated { latest } => format!("OUTDATED: release {latest} is available (vep-rs db update)"),
                    Fresh::Changed(t) => format!("CHANGED: dumps updated since the build for {} (vep-rs db update)", t.join(",")),
                    Fresh::Unknown(e) => format!("could not check for updates: {e}"),
                };
                let size = std::fs::metadata(&p).map(|x| x.len()).unwrap_or(0);
                let regions = if m.regions.is_empty() { "all regions".to_string() } else { format!("regions {}", m.regions.join(",")) };
                println!(
                    "{}\trelease {}\t{} tables\t{}\t{:.1} MB\tbuilt {}\t{}",
                    m.db_name,
                    m.release,
                    m.tables.len(),
                    regions,
                    size as f64 / 1e6,
                    fmt_time(m.built_at),
                    state
                );
            }
            Ok(())
        }
        Some("update") => {
            let dbs = installed(&dir);
            let only = opts.get("db");
            let mut n = 0;
            for (p, m) in dbs {
                if only.is_some_and(|o| *o != m.db_name) {
                    continue;
                }
                n += 1;
                update(&p, &sites, release, opts.contains_key("keep_old"), quiet)?;
            }
            if n == 0 {
                return Err(match only {
                    Some(o) => format!("no installed database named {o} in {}", db_dir(&dir).display()),
                    None => format!("no Ensembl databases in {}; use vep-rs db install", db_dir(&dir).display()),
                });
            }
            Ok(())
        }
        Some("remove") => {
            let name = pos.get(1).ok_or("db remove needs a database name")?;
            let p = db_path(&dir, name);
            std::fs::remove_file(&p).map_err(|e| format!("{}: {e}", p.display()))?;
            println!("Removed {}", p.display());
            Ok(())
        }
        _ => {
            print!("{USAGE}");
            Ok(())
        }
    }
}

fn fmt_time(t: u64) -> String {
    // UTC date from a unix time (civil-from-days)
    let days = (t / 86400) as i64;
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    format!("{:04}-{:02}-{:02}", if m <= 2 { y + 1 } else { y }, m, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bsd_sum() {
        let mut s = BsdSum::default();
        s.update(b"hello world\n");
        // `printf "hello world\n" | sum` prints 03762 1
        assert_eq!(s.value(), (3762, 1));
    }

    #[test]
    fn dump_rows() {
        let data = b"1\tab\\tc\t\\N\n2\tline\\\nbreak\t\\\\\n3\t\t\\0x\n";
        let mut r = DumpRows::new(&data[..]);
        let row = r.next_row().unwrap().unwrap();
        assert_eq!(row, vec![Some(b"1".to_vec()), Some(b"ab\tc".to_vec()), None]);
        let row = r.next_row().unwrap().unwrap();
        assert_eq!(row, vec![Some(b"2".to_vec()), Some(b"line\nbreak".to_vec()), Some(b"\\".to_vec())]);
        let row = r.next_row().unwrap().unwrap();
        assert_eq!(row, vec![Some(b"3".to_vec()), Some(vec![]), Some(b"\0x".to_vec())]);
        assert!(r.next_row().unwrap().is_none());
    }

    #[test]
    fn schema() {
        let sql = "CREATE TABLE `seq_region` (\n  `seq_region_id` int(10) unsigned NOT NULL AUTO_INCREMENT,\n  `name` varchar(255) NOT NULL,\n  `score` double DEFAULT NULL,\n  PRIMARY KEY (`seq_region_id`),\n  UNIQUE KEY `name_cs_idx` (`name`(10),`coord_system_id`),\n  KEY `cs_idx` (`coord_system_id`)\n) ENGINE=MyISAM;\n";
        let t = parse_schema(sql);
        assert_eq!(t.len(), 1);
        assert_eq!(t[0].cols, vec![("seq_region_id".into(), "INTEGER"), ("name".into(), "TEXT"), ("score".into(), "REAL")]);
        assert_eq!(t[0].keys[1], (true, vec!["name".to_string(), "coord_system_id".to_string()]));
    }
}
