//! Reader for VEP's offline cache (`--cache`): the directory layout and
//! info.txt of `AnnotationSource::CacheDir`, and the Storable-serialised
//! transcript region files of `AnnotationSource::Cache::Transcript`, turned
//! into this crate's transcript model.

use crate::storable::{self, Id, Store};
use crate::transcript::{Coding, Exon, Transcript};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

/// The predictions VEP stores for one translation
/// (`ProteinFunctionPredictionMatrix`, gzip-compressed).
#[derive(Debug, Default, Clone)]
pub struct PredMatrix {
    pub analysis: String,
    compressed: Vec<u8>,
    expanded: OnceLock<Option<Vec<u8>>>,
}

const ALL_AAS: &str = "ACDEFGHIKLMNPQRSTVWY";
const HEADER: &[u8] = b"VEP";

impl PredMatrix {
    pub fn new(analysis: String, compressed: Vec<u8>) -> PredMatrix {
        PredMatrix { analysis, compressed, expanded: OnceLock::new() }
    }

    fn matrix(&self) -> Option<&[u8]> {
        self.expanded
            .get_or_init(|| {
                let mut out = Vec::new();
                if self.compressed.starts_with(HEADER) {
                    return Some(self.compressed.clone());
                }
                MultiGzDecoder::new(&self.compressed[..]).read_to_end(&mut out).ok()?;
                out.starts_with(HEADER).then_some(out)
            })
            .as_deref()
    }

    /// prediction_from_matrix: (prediction, score) for an amino acid at a
    /// 1-based peptide position.
    pub fn get(&self, pos: i64, aa: char) -> Option<(String, f64)> {
        let m = self.matrix()?;
        let ai = ALL_AAS.find(aa.to_ascii_uppercase())? as i64;
        if pos < 1 {
            return None;
        }
        let off = HEADER.len() as i64 + ((pos - 1) * 20 + ai) * 2;
        if off as usize + 2 > m.len() {
            return None;
        }
        let v = u16::from_le_bytes([m[off as usize], m[off as usize + 1]]);
        if v == 0xFFFF {
            return None;
        }
        let pred_val = v >> 14;
        let pred = match (self.analysis.as_str(), pred_val) {
            ("sift", 0) => "tolerated",
            ("sift", 1) => "deleterious",
            ("sift", 2) => "tolerated - low confidence",
            ("sift", 3) => "deleterious - low confidence",
            (_, 0) => "probably damaging",
            (_, 1) => "possibly damaging",
            (_, 2) => "benign",
            (_, 3) => "unknown",
            _ => return None,
        };
        let prob = (v & 1023) as f64 / 1000.0;
        Some((pred.to_string(), prob))
    }
}

#[derive(Debug, Clone)]
pub struct ProteinFeature {
    /// analysis display_label:hseqname, as the DOMAINS field shows it.
    pub label: String,
    pub start: i64,
    pub end: i64,
    /// analysis_id (database mode; 0 from a cache)
    pub analysis: i64,
}

/// What a cached transcript carries beyond the GFF transcript model.
#[derive(Debug, Default, Clone)]
pub struct CacheInfo {
    pub db_id: i64,
    /// the translation's stable id (database transcripts)
    pub tl_stable_id: Option<String>,
    pub symbol_source: Option<String>,
    pub hgnc_id: Option<String>,
    pub protein: Option<String>,
    pub refseq: Option<String>,
    pub swissprot: Option<String>,
    pub trembl: Option<String>,
    pub uniparc: Option<String>,
    pub uniprot_isoform: Option<String>,
    pub gene_phenotype: bool,
    pub source_cache: Option<String>,
    /// the stable_id of the transcript's gene object when it differs from
    /// the gene id reported (database RefSeq transcripts report their
    /// EntrezGene id)
    pub gene_key: Option<String>,
    /// (code, value) of each transcript attribute.
    pub attribs: Vec<(String, String)>,
    pub protein_features: Vec<ProteinFeature>,
    pub predictions: HashMap<String, PredMatrix>,
    pub translateable_seq: Option<String>,
    pub peptide: Option<String>,
    pub five_prime_utr: Option<String>,
    pub three_prime_utr: Option<String>,
    pub display_xref: Option<String>,
    /// Every top-level member of the Perl object, as `--transcript_filter`
    /// sees it (references shown the way Perl stringifies them).
    pub members: Vec<(String, Option<String>)>,
}

impl CacheInfo {
    pub fn attrib(&self, code: &str) -> Option<&str> {
        self.attribs.iter().find(|(c, _)| c == code).map(|(_, v)| v.as_str())
    }
    pub fn has_attrib(&self, code: &str) -> bool {
        self.attribs.iter().any(|(c, _)| c == code)
    }
}

/// A cache file's values: Sereal (`.sereal`) or gzipped Storable; None
/// when the file is missing.
pub fn load_serialized(p: &Path) -> Result<Option<Store>, String> {
    let Ok(raw) = std::fs::read(p) else { return Ok(None) };
    let st = if raw.starts_with(b"=\xF3rl") || raw.starts_with(b"=srl") {
        crate::sereal::parse(&raw)
    } else {
        let mut buf = Vec::new();
        MultiGzDecoder::new(&raw[..]).read_to_end(&mut buf).map_err(|e| format!("ERROR: Could not read cache file {}: {e}", p.display()))?;
        storable::parse(&buf)
    };
    st.map(Some).map_err(|e| format!("ERROR: Could not parse cache file {}: {e}", p.display()))
}

/// A resolved cache directory (CacheDir.pm).
#[derive(Debug, Clone)]
pub struct CacheDir {
    pub dir: PathBuf,
    pub info: HashMap<String, String>,
    pub variation_cols: Vec<String>,
    /// source_* lines of info.txt, in file order.
    pub version_data: Vec<(String, String)>,
    pub valid_chromosomes: Vec<String>,
    pub region_size: i64,
    pub assembly: Option<String>,
    /// --database: transcripts come from the Ensembl databases
    pub db: Option<std::sync::Arc<crate::dbmode::DbMode>>,
}

#[derive(Clone)]
pub struct CacheOpts {
    pub root_dir: String,
    pub species: String,
    pub cache_version: String,
    /// no --cache_version was given
    pub version_is_default: bool,
    pub assembly: Option<String>,
    pub refseq: bool,
    pub merged: bool,
}

impl CacheDir {
    /// The stand-in for a cache under --database: regions of the database
    /// source's size, read from SQL.
    pub fn from_db(db: std::sync::Arc<crate::dbmode::DbMode>) -> CacheDir {
        let mut info = HashMap::new();
        // RegFeat: with a regulation database, --regulatory reads it
        if db.has_funcgen() {
            info.insert("regulatory".to_string(), "1".to_string());
            info.insert("cell_types".to_string(), db.available_cell_types().unwrap_or_default().join(","));
        }
        if db.sift {
            info.insert("sift".to_string(), "1".to_string());
        }
        if db.polyphen {
            info.insert("polyphen".to_string(), "1".to_string());
        }
        CacheDir {
            dir: PathBuf::new(),
            info,
            variation_cols: if db.var.is_some() { crate::dbmode::var_cols() } else { vec![] },
            version_data: db.version_data.clone(),
            valid_chromosomes: db.valid_chromosomes(),
            region_size: crate::dbmode::REGION_SIZE,
            assembly: db.core.assembly(),
            db: Some(db),
        }
    }

    /// CacheDir::dir + info.
    pub fn open(o: &CacheOpts) -> Result<CacheDir, String> {
        let sp = &o.species;
        if sp == "homo_sapiens_refseq" || sp == "homo_sapiens_merged" {
            return Err(format!(
                "Should not use {sp} as --species.\nTry using flags --refseq or --merged with --species homo_sapiens\n"
            ));
        }
        let mut name = sp.clone();
        if o.refseq {
            name.push_str("_refseq");
        }
        if o.merged {
            name.push_str("_merged");
        }
        let mut dir = format!("{}/{}", o.root_dir, name);
        if !Path::new(&dir).exists() {
            return Err(format!("ERROR: Cache directory {dir} not found\n"));
        }
        let mut contents: Vec<String> = std::fs::read_dir(&dir)
            .map_err(|e| format!("ERROR: {dir}: {e}"))?
            .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().into_owned()))
            .filter(|n| !n.starts_with('.'))
            .collect();
        contents.sort();
        let mut matched: Vec<&String> = contents.iter().filter(|n| n.starts_with(&o.cache_version)).collect();
        let mut assembly = o.assembly.clone();
        let mut o = o.clone();
        if matched.is_empty() && o.version_is_default {
            // after `vep-rs install --update` only a newer release may be
            // installed: use the newest version that has the assembly
            let mut vers: Vec<(u32, &String)> = contents
                .iter()
                .filter_map(|n| {
                    let (v, a) = n.split_once('_')?;
                    let ok = o.assembly.as_ref().is_none_or(|x| x == a);
                    ok.then_some((v.parse::<u32>().ok()?, n))
                })
                .collect();
            vers.sort();
            if let Some((v, _)) = vers.last() {
                eprintln!("Using cache version {v}, the newest installed for {name} (version {} not found)", o.cache_version);
                o.cache_version = v.to_string();
                matched = contents.iter().filter(|n| n.starts_with(&format!("{v}_"))).collect();
            }
        }
        let o = &o;
        if matched.is_empty() {
            return Err(format!("ERROR: No cache found for {name}, version {}\n", o.cache_version));
        } else if matched.len() == 1 {
            dir = format!("{}/{}", dir, matched[0]);
            if let Some((_, a)) = matched[0].split_once('_').filter(|(v, _)| v.chars().all(|c| c.is_ascii_digit())) {
                if let Some(ca) = &o.assembly {
                    if ca != a {
                        return Err(format!(
                            "ERROR: Cache assembly version ({a}) and database or selected assembly version ({ca}) do not match\n\n You can use --offline to avoid a database connection entirely\n"
                        ));
                    }
                }
                assembly.get_or_insert_with(|| a.to_string());
            }
        } else if let Some(ca) = &o.assembly {
            dir = format!("{}/{}_{}", dir, o.cache_version, ca);
            if !Path::new(&dir).exists() {
                return Err(format!("ERROR: No cache found for {sp}, version {}, assembly {ca}\n", o.cache_version));
            }
        } else {
            let p: Vec<String> =
                matched.iter().map(|m| m.strip_prefix(&format!("{}_", o.cache_version)).unwrap_or(m).to_string()).collect();
            return Err(format!(
                "ERROR: Multiple assemblies found for cache version {} ({}) - specify one using --assembly [assembly]\n",
                o.cache_version,
                p.join(", ")
            ));
        }
        while dir.contains("//") {
            dir = dir.replace("//", "/");
        }
        let mut cd = CacheDir {
            dir: PathBuf::from(&dir),
            info: HashMap::new(),
            variation_cols: vec![],
            version_data: vec![],
            valid_chromosomes: vec![],
            region_size: 1_000_000,
            assembly,
            db: None,
        };
        cd.read_info()?;
        if let (Some(ca), Some(ia)) = (&o.assembly, cd.info.get("assembly")) {
            if ca != ia {
                return Err(format!(
                    "ERROR: Mismatch in assembly versions from config ({ca}) and cache info.txt file ({ia})\n"
                ));
            }
        }
        if cd.assembly.is_none() {
            cd.assembly = cd.info.get("assembly").cloned();
        }
        let mut chroms: Vec<String> = std::fs::read_dir(&cd.dir)
            .map_err(|e| format!("ERROR: {dir}: {e}"))?
            .filter_map(|e| e.ok())
            .filter(|e| e.path().is_dir())
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .filter(|n| !n.starts_with('.'))
            .collect();
        chroms.sort();
        cd.valid_chromosomes = chroms;
        if let Some(s) = cd.info.get("cache_region_size").and_then(|s| s.parse().ok()) {
            cd.region_size = s;
        }
        Ok(cd)
    }

    fn read_info(&mut self) -> Result<(), String> {
        let Ok(text) = std::fs::read_to_string(self.dir.join("info.txt")) else {
            return Ok(());
        };
        for line in text.lines() {
            if line.starts_with('#') {
                continue;
            }
            let mut it = line.split('\t');
            let (Some(param), value) = (it.next(), it.next()) else { continue };
            if let Some(p) = param.strip_prefix("source_") {
                self.version_data.push((p.to_string(), value.unwrap_or("").to_string()));
            } else if param.contains("variation_col") {
                self.variation_cols = value.unwrap_or("").split(',').map(|s| s.to_string()).collect();
            } else if value != Some("-") {
                self.info.insert(param.to_string(), value.unwrap_or("").to_string());
            }
        }
        Ok(())
    }

    /// The first FASTA file in the cache directory (CacheDir::init).
    pub fn fasta(&self) -> Option<PathBuf> {
        let mut names: Vec<String> = std::fs::read_dir(&self.dir)
            .ok()?
            .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().into_owned()))
            .filter(|n| n.ends_with(".fa") || n.ends_with(".fa.gz"))
            .collect();
        names.sort();
        names.first().map(|n| self.dir.join(n))
    }

    pub fn synonyms_file(&self) -> Option<PathBuf> {
        let p = self.dir.join("chr_synonyms.txt");
        p.exists().then_some(p)
    }

    /// `.sereal` for caches `vep_convert_cache --sereal` converted
    /// (BaseSerialized::file_suffix), else `.gz`.
    fn suffix(&self) -> &'static str {
        if self.info.get("serialiser_type").map(String::as_str) == Some("sereal") { "sereal" } else { "gz" }
    }

    pub fn region_file(&self, chr: &str, region: i64) -> PathBuf {
        let s = region * self.region_size + 1;
        let e = (region + 1) * self.region_size;
        self.dir.join(chr).join(format!("{s}-{e}.{}", self.suffix()))
    }

    /// The regulatory features file of a region (`{s}-{e}_reg.gz`).
    /// A region's regulatory and motif features: the cache's `_reg` file,
    /// or the regulation database.
    pub fn load_reg_region(&self, chr: &str, region: i64, cell_types: bool) -> Result<Vec<crate::regfeat::RegFeature>, String> {
        match &self.db {
            Some(db) => db.region_regfeats(chr, region, cell_types),
            None => crate::regfeat::load_reg_file(&self.reg_file(chr, region)),
        }
    }

    pub fn reg_file(&self, chr: &str, region: i64) -> PathBuf {
        let s = region * self.region_size + 1;
        let e = (region + 1) * self.region_size;
        self.dir.join(chr).join(format!("{s}-{e}_reg.{}", self.suffix()))
    }

    /// Region indices `get_regions_from_coords` touches for [start, end].
    pub fn regions(&self, start: i64, end: i64, up_down: i64) -> std::ops::RangeInclusive<i64> {
        let (s, e) = if start > end { (end, start) } else { (start, end) };
        // Perl's int() truncates toward zero
        let t = |x: i64| ((x - 1) as f64 / self.region_size as f64).trunc() as i64;
        t(s - up_down)..=t(e + up_down)
    }

    /// Transcripts of one region file (`deserialized_obj_to_features`), in
    /// file order. A missing file is an empty region.
    pub fn load_region(&self, chr: &str, region: i64) -> Result<Vec<Transcript>, String> {
        if let Some(db) = &self.db {
            return db.load_region(chr, region);
        }
        let p = self.region_file(chr, region);
        let Some(st) = load_serialized(&p)? else { return Ok(vec![]) };
        let mut out = Vec::new();
        let Some(h) = st.hash(st.root) else { return Ok(out) };
        for (c, v) in h {
            let chr_name = String::from_utf8_lossy(c).into_owned();
            let Some(arr) = st.array(*v) else { continue };
            for &t in arr {
                if let Some(tr) = convert_transcript(&st, t, &chr_name) {
                    out.push(tr);
                }
            }
        }
        Ok(out)
    }
}

fn opt_str(st: &Store, id: Id, key: &str) -> Option<String> {
    st.get(id, key).and_then(|v| st.str(st.deref(v)))
}

/// A sequence stored either as a plain string or as a Bio::Seq object.
fn seq_value(st: &Store, id: Option<Id>) -> Option<String> {
    let id = id?;
    let d = st.deref(id);
    if let Some(s) = st.str(d) {
        return Some(s);
    }
    st.hash(d)?;
    // Bio::Seq keeps its sequence in a Bio::PrimarySeq
    if let Some(p) = st.get(d, "primary_seq") {
        return seq_value(st, Some(p));
    }
    opt_str(st, d, "seq").or_else(|| opt_str(st, d, "_seq"))
}

fn convert_transcript(st: &Store, t: Id, chr: &str) -> Option<Transcript> {
    let t = st.deref(t);
    let id = opt_str(st, t, "stable_id")?;
    let start = st.get_int(t, "start")?;
    let end = st.get_int(t, "end")?;
    let strand = st.get_int(t, "strand").unwrap_or(1);
    let vc = st.get(t, "_variation_effect_feature_cache").map(|v| st.deref(v));
    let mut info = CacheInfo {
        db_id: st.get_int(t, "dbID").unwrap_or(0),
        symbol_source: opt_str(st, t, "_gene_symbol_source"),
        hgnc_id: opt_str(st, t, "_gene_hgnc_id"),
        protein: opt_str(st, t, "_protein"),
        refseq: opt_str(st, t, "_refseq"),
        swissprot: opt_str(st, t, "_swissprot"),
        trembl: opt_str(st, t, "_trembl"),
        uniparc: opt_str(st, t, "_uniparc"),
        uniprot_isoform: opt_str(st, t, "_uniprot_isoform"),
        gene_phenotype: st.get_true(t, "_gene_phenotype"),
        source_cache: opt_str(st, t, "_source_cache"),
        ..Default::default()
    };
    if let Some(h) = st.hash(t) {
        for (k, v) in h {
            let d = st.deref(*v);
            let shown = if d != *v || !matches!(st.node(d).val, storable::Val::Str(_) | storable::Val::Int(_) | storable::Val::Num(_) | storable::Val::Undef) {
                let kind = match st.node(d).val {
                    storable::Val::Array(_) => "ARRAY",
                    storable::Val::Hash(_) => "HASH",
                    _ => "SCALAR",
                };
                Some(match st.class(*v) {
                    Some(c) => format!("{c}={kind}(0x0)"),
                    None => format!("{kind}(0x0)"),
                })
            } else {
                st.str(d)
            };
            info.members.push((String::from_utf8_lossy(k).into_owned(), shown));
        }
    }
    if let Some(dx) = st.get(t, "display_xref").filter(|&v| st.hash(v).is_some()) {
        info.display_xref = opt_str(st, st.deref(dx), "display_id");
    }
    if let Some(arr) = st.get(t, "attributes").and_then(|a| st.array(a)) {
        for &a in arr {
            let a = st.deref(a);
            if let Some(code) = opt_str(st, a, "code") {
                info.attribs.push((code, opt_str(st, a, "value").unwrap_or_default()));
            }
        }
    }
    let mut codon_table = 1u8;
    if let Some(vc) = vc {
        codon_table = st.get_int(vc, "codon_table").unwrap_or(1) as u8;
        info.translateable_seq = seq_value(st, st.get(vc, "translateable_seq"));
        info.peptide = seq_value(st, st.get(vc, "peptide"));
        info.five_prime_utr = seq_value(st, st.get(vc, "five_prime_utr"));
        info.three_prime_utr = seq_value(st, st.get(vc, "three_prime_utr"));
        if let Some(arr) = st.get(vc, "protein_features").and_then(|a| st.array(a)) {
            for &f in arr {
                let f = st.deref(f);
                let dl = st.get(f, "analysis").and_then(|a| opt_str(st, st.deref(a), "_display_label"));
                let hs = opt_str(st, f, "hseqname");
                let mut label =
                    [dl, hs].into_iter().flatten().filter(|s| !s.is_empty() && s != "0").collect::<Vec<_>>().join(":");
                label = label.chars().map(|c| if c.is_whitespace() || c == ';' || c == '=' { '_' } else { c }).collect();
                let (Some(s), Some(e)) = (st.get_int(f, "start"), st.get_int(f, "end")) else { continue };
                info.protein_features.push(ProteinFeature { label, start: s, end: e, analysis: 0 });
            }
        }
        if let Some(h) = st.get(vc, "protein_function_predictions").and_then(|p| st.hash(p)) {
            for (k, v) in h {
                let m = st.deref(*v);
                let Some(bytes) = st.get(m, "matrix").and_then(|x| st.bytes(st.deref(x))) else { continue };
                let analysis = opt_str(st, m, "analysis").unwrap_or_else(|| String::from_utf8_lossy(k).into_owned());
                info.predictions.insert(String::from_utf8_lossy(k).into_owned(), PredMatrix::new(analysis, bytes.to_vec()));
            }
        }
    }
    // exons, in transcript order
    let mut exons = Vec::new();
    let mut exon_ids: Vec<Id> = Vec::new();
    if let Some(arr) = st.get(t, "_trans_exon_array").and_then(|a| st.array(a)) {
        for &e in arr {
            let e = st.deref(e);
            let (Some(s), Some(en)) = (st.get_int(e, "start"), st.get_int(e, "end")) else { continue };
            exons.push(Exon {
                start: s,
                end: en,
                phase: st.get_int(e, "phase").unwrap_or(-1) as i32,
                cdna_start: 0,
                cdna_end: 0,
                id: opt_str(st, e, "stable_id").map(|x| x.into_boxed_str()),
            });
            exon_ids.push(e);
        }
    }
    let gene_symbol = opt_str(st, t, "_gene_symbol").filter(|s| !s.is_empty()).or_else(|| opt_str(st, t, "_gene_hgnc"));
    let tsl = info.attrib("TSL").and_then(|v| {
        let i = v.find("tsl")?;
        let d: String = v[i + 3..].chars().take_while(|c| c.is_ascii_digit()).collect();
        (!d.is_empty()).then_some(d)
    });
    let mut tr = Transcript {
        id,
        version: opt_str(st, t, "version"),
        chrom: chr.to_string(),
        start,
        end,
        strand,
        biotype: opt_str(st, t, "biotype").unwrap_or_default(),
        gene_id: opt_str(st, t, "_gene_stable_id"),
        gene_version: opt_str(st, t, "_gene_version"),
        symbol: gene_symbol,
        canonical: st.get_true(t, "is_canonical"),
        mane_select: info.has_attrib("MANE_Select"),
        mane_plus_clinical: info.has_attrib("MANE_Plus_Clinical"),
        tsl,
        ccds: opt_str(st, t, "_ccds"),
        source: info.source_cache.clone().unwrap_or_default(),
        exons,
        introns: vec![],
        coding: None,
        has_frameshift_intron: false,
        codon_table,
        first_exon_phase: -1,
        length: 0,
        cache: None,
    };
    tr.finalise();
    if let Some(tl) = st.get(t, "translation").filter(|&v| st.hash(v).is_some()).map(|v| st.deref(v)) {
        let cs = st.get_int(t, "cdna_coding_start");
        let ce = st.get_int(t, "cdna_coding_end");
        let start_exon = st.get(tl, "start_exon").map(|v| st.deref(v));
        let end_exon = st.get(tl, "end_exon").map(|v| st.deref(v));
        let se = start_exon.and_then(|x| exon_ids.iter().position(|&e| e == x));
        let ee = end_exon.and_then(|x| exon_ids.iter().position(|&e| e == x));
        let (cs, ce) = match (cs, ce, se, ee) {
            (Some(a), Some(b), _, _) => (a, b),
            (_, _, Some(si), Some(ei)) => {
                let off_s = st.get_int(tl, "start").unwrap_or(1);
                let off_e = st.get_int(tl, "end").unwrap_or(1);
                (tr.exons[si].cdna_start + off_s - 1, tr.exons[ei].cdna_start + off_e - 1)
            }
            _ => return Some(finish(tr, info)),
        };
        let to_genomic = |c: i64| -> Option<i64> {
            let e = tr.exons.iter().find(|e| e.cdna_start <= c && c <= e.cdna_end)?;
            Some(if strand == 1 { e.start + (c - e.cdna_start) } else { e.end - (c - e.cdna_start) })
        };
        let (g1, g2) = (to_genomic(cs), to_genomic(ce));
        let (region_start, region_end) = match (g1, g2) {
            (Some(a), Some(b)) => (a.min(b), a.max(b)),
            _ => (start, end),
        };
        let start_exon_phase = se.map(|i| tr.exons[i].phase).unwrap_or(-1);
        tr.coding = Some(Coding {
            cdna_coding_start: cs,
            cdna_coding_end: ce,
            region_start,
            region_end,
            start_exon_phase,
            protein_id: opt_str(st, tl, "stable_id"),
            protein_version: opt_str(st, tl, "version"),
        });
    }
    Some(finish(tr, info))
}

fn finish(mut tr: Transcript, info: CacheInfo) -> Transcript {
    tr.cache = Some(std::sync::Arc::new(info));
    tr
}
