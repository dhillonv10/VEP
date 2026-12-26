//! Paralogues: variants found at the matching position of a paralogue
//! protein. The paralogue alignments come from an annotation file (the
//! Compara homologies the plugin downloads, as tab-separated rows with
//! CIGAR lines), the paralogue transcripts from the VEP cache and the
//! variants from the cache, a VCF, or a "matches" file prepared from an
//! earlier run's output.
//!
//! The alignment arithmetic follows the BioPerl objects the plugin builds
//! (Bio::SimpleAlign / Bio::LocatableSeq column and residue mapping) and
//! TranscriptMapper::pep2genomic. Cache variants are turned into
//! VariationFeatures on a slice that starts at the variant, so their
//! seq_region_start is 2*start-1, as the plugin reports it.

use super::tabixdata::{check_file, Rec, TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use crate::perl::num;
use crate::transcript::Transcript;
use std::collections::HashMap;
use std::io::{BufRead, Read};
use std::sync::{Arc, Mutex};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("Paralogues", paralogues)]
}

const MATCHES_FIELDS: &[&str] = &["identifier", "chromosome", "start", "end", "alleles", "clinical_significance", "perc_cov", "perc_pos"];
const VCF_FIELDS: &[&str] = &["identifier", "chromosome", "start", "alleles", "quality", "filter", "clinical_significance", "perc_cov", "perc_pos"];
const CACHE_FIELDS: &[&str] = &["identifier", "chromosome", "start", "end", "strand", "alleles", "clinical_significance", "perc_cov", "perc_pos"];
const API_EXTRA: &[&str] = &["source", "consequence", "gene_symbol"];
const MATCHES_HEADER: &[&str] =
    &["#chr", "start", "end", "feature", "perc_cov", "perc_pos", "var_id", "var_chr", "var_start", "var_end", "var_ref", "var_alt", "var_feature"];

/// A parsed VCF or matches record: field -> value (undef as None).
#[derive(Clone, Debug, Default)]
struct VarRec {
    start: i64,
    end: i64,
    feature: String,
    perc_cov: String,
    perc_pos: String,
    data: HashMap<String, Option<String>>,
}

impl Rec for VarRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

#[derive(Clone, Debug)]
struct Line(String);

impl Rec for Line {
    // get_start/get_end of a raw line die in Perl; only the data cache
    // (expand_left/right) calls them
    fn start(&self) -> i64 {
        0
    }
    fn end(&self) -> i64 {
        0
    }
}

/// Where the alignments and the variants come from.
struct Mode {
    /// matches=FILE: precomputed paralogue variants (no alignments)
    matches: Option<(TabixSource<VarRec>, Vec<String>)>,
    /// vcf=FILE: variants from a VCF instead of the cache
    vcf: Option<TabixSource<VarRec>>,
    /// the paralogue annotation file
    annot: Option<TabixSource<Line>>,
    /// paralogues=remote: homologies from the Compara database
    remote: bool,
}

/// A pairwise alignment (Bio::SimpleAlign of the two LocatableSeqs).
struct Aln {
    ref_id: String,
    ref_aln: String,
    par_id: String,
    par_aln: String,
    perc_cov: String,
    perc_pos: String,
}

#[derive(Default)]
struct State {
    /// protein id -> transcript (`$self->{_cache}`)
    transcripts: HashMap<String, Arc<Transcript>>,
    /// protein id -> its alignments (`_cache_homologies`)
    homologies: HashMap<String, Arc<Vec<Aln>>>,
    cache: Option<Result<Arc<CacheSrc>, String>>,
    skip_slow_warning: bool,
    /// cache region files read: protein id -> transcript (first in file order)
    regions: HashMap<(String, i64), Arc<HashMap<String, Arc<Transcript>>>>,
    /// all_vars.gz readers by chromosome
    var_tabix: HashMap<String, Option<crate::tabix::Tabix>>,
}

struct CacheSrc {
    dir: crate::cache::CacheDir,
    var: Option<crate::colocated::VariationCache>,
    tabix: bool,
}

struct Paralogues {
    min_perc_cov: f64,
    min_perc_pos: f64,
    regions: bool,
    clnsig: Option<regex::Regex>,
    clnsig_col: Option<String>,
    fields: Vec<String>,
    mode: Mode,
    source: String,
    is_rest: bool,
    cache_on: bool,
    offline: bool,
    cache_opts: crate::cache::CacheOpts,
    state: Mutex<State>,
}

fn valid_fields(selected: &str, available: &[String]) -> Result<Vec<String>, String> {
    if selected == "all" {
        return Ok(available.to_vec());
    }
    let (mut valid, mut invalid) = (Vec::new(), Vec::new());
    for f in selected.split(':').filter(|f| !f.is_empty()) {
        if available.iter().any(|a| a == f) {
            valid.push(f.to_string());
        } else {
            invalid.push(f.to_string());
        }
    }
    if valid.is_empty() {
        return Err(format!("ERROR: all fields given are invalid. Available fields are:\n{}\n", available.join(", ")));
    }
    if !invalid.is_empty() {
        eprintln!("Paralogues plugin: WARNING: the following fields are not valid and were ignored: {}", invalid.join(", "));
    }
    Ok(valid)
}

fn basename(p: &str) -> &str {
    p.trim_end_matches('/').rsplit('/').next().unwrap_or(p)
}

/// The '#' lines at the head of a bgzipped file.
fn header_lines(file: &str) -> Vec<String> {
    let mut out = Vec::new();
    if let Ok(f) = std::fs::File::open(file) {
        for l in std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f)).lines() {
            let Ok(l) = l else { break };
            if !l.starts_with('#') {
                break;
            }
            out.push(l);
        }
    }
    out
}

fn paralogues(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let get = |k: &str| h.get(k).cloned();
    let min_perc_cov = get("min_perc_cov").map(|v| num(&v)).unwrap_or(0.0);
    let min_perc_pos = get("min_perc_pos").map(|v| num(&v)).unwrap_or(50.0);
    let regions = get("regions").map(|v| crate::perl::truthy(Some(&v))).unwrap_or(true);
    let no_clnsig = get("clnsig").as_deref() == Some("ignore");
    let clnsig_term = if no_clnsig { None } else { Some(get("clnsig").filter(|v| crate::perl::truthy(Some(v))).unwrap_or("pathogenic".into())) };
    let mut clnsig = None;
    if let Some(t) = &clnsig_term {
        let m = get("clnsig_match").filter(|v| crate::perl::truthy(Some(v))).unwrap_or("partial".into());
        let pat = match m.as_str() {
            "partial" => regex::escape(t),
            "exact" => format!("^{}$", regex::escape(t)),
            "regex" => t.clone(),
            _ => return Err("ERROR: clnsig_match only accepts 'exact', 'partial' or 'regex'\n".into()),
        };
        clnsig = Some(regex::RegexBuilder::new(&pat).case_insensitive(true).build().map_err(|e| format!("ERROR: invalid clnsig regex: {e}\n"))?);
    }
    let mut fields: Vec<String> = ["identifier", "alleles", "clinical_significance"].iter().map(|s| s.to_string()).collect();
    let mut clnsig_col = None;
    let cache_on = cfg.on("cache");
    let mut mode = Mode { matches: None, vcf: None, annot: None, remote: false };
    if let Some(file) = get("matches") {
        clnsig_col = Some("CLNSIG".to_string());
        check_file(&file)?;
        if get("paralogues").is_some() {
            return Err("ERROR: options 'matches' and 'paralogues' are incompatible\n".into());
        }
        if get("vcf").is_some() {
            return Err("ERROR: options 'matches' and 'vcf' are incompatible\n".into());
        }
        // `tabix -H`, chomped and split on tabs
        let hdr = header_lines(&file).join("\n");
        let mut cols: Vec<String> = hdr.split('\t').map(String::from).collect();
        cols.retain(|c| !MATCHES_HEADER.contains(&c.as_str()));
        if let Some(f) = get("fields") {
            let mut avail: Vec<String> = MATCHES_FIELDS.iter().map(|s| s.to_string()).collect();
            avail.extend(cols.iter().cloned());
            fields = valid_fields(&f, &avail)?;
        }
        let mut src = TabixSource::new(vec![TabixFile::open(&file)?]).no_expand();
        src.user_params(&h);
        mode.matches = Some((src, cols));
    } else if let Some(vcf) = get("vcf") {
        check_file(&vcf)?;
        let info_ids: Vec<String> = header_lines(&vcf)
            .iter()
            .filter_map(|l| l.strip_prefix("##INFO=<"))
            .filter_map(|l| l.split(',').find_map(|kv| kv.strip_prefix("ID=")).map(|s| s.trim_end_matches('>').to_string()))
            .collect();
        if let Some(f) = get("fields") {
            let mut avail: Vec<String> = VCF_FIELDS.iter().map(|s| s.to_string()).collect();
            avail.extend(info_ids.iter().cloned());
            fields = valid_fields(&f, &avail)?;
        }
        if clnsig_term.is_some() || get("clnsig_col").is_some() {
            clnsig_col = get("clnsig_col");
            if clnsig_col.is_none() && !no_clnsig {
                return Err("ERROR: clnsig_col must be set when using a custom VCF unless clnsig=ignore\n".into());
            }
            let c = clnsig_col.clone().unwrap_or_default();
            if !info_ids.contains(&c) {
                return Err(format!(
                    "ERROR: clnsig_col {c} not found in {}. Available INFO fields are:\n{}\n",
                    basename(&vcf),
                    info_ids.join(", ")
                ));
            }
        }
        if clnsig_col.is_none() && fields.iter().any(|f| f == "clinical_significance") {
            eprintln!("WARNING: clnsig_col not defined; clinical significance of paralogue variants will be empty");
        }
        let mut src = TabixSource::new(vec![TabixFile::open(&vcf)?]).no_expand();
        src.user_params(&h);
        mode.vcf = Some(src);
    } else if let Some(f) = get("fields") {
        let mut avail: Vec<String> = CACHE_FIELDS.iter().map(|s| s.to_string()).collect();
        if !cache_on {
            avail.extend(API_EXTRA.iter().map(|s| s.to_string()));
        }
        fields = valid_fields(&f, &avail)?;
    }
    if mode.matches.is_none() {
        if get("paralogues").as_deref() == Some("remote") {
            mode.remote = true;
        } else {
            let mut annot = match get("paralogues") {
                Some(p) => p,
                None => {
                    let species = cfg.s("species").unwrap_or("homo_sapiens");
                    let version = cfg.s("db_version").filter(|v| crate::perl::truthy(Some(v))).unwrap_or(crate::of::API_VERSION);
                    let mut name = vec!["Paralogues.pm".to_string(), species.to_string(), version.to_string()];
                    if species == "homo_sapiens" || species == "human" {
                        match super::init_assembly(cfg) {
                            Some(a) => name.push(a.to_string()),
                            None => return Err("specify assembly using --assembly [assembly]\n".into()),
                        }
                    }
                    format!("{}.tsv.gz", name.join("_"))
                }
            };
            if let Some(dir) = get("dir") {
                if !std::path::Path::new(&dir).is_dir() {
                    return Err(format!("ERROR: directory {dir} not found"));
                }
                annot = format!("{}/{annot}", dir.trim_end_matches('/'));
            }
            if !std::path::Path::new(&annot).exists() && !std::path::Path::new(&format!("{annot}.lock")).exists() {
                if cfg.on("offline") {
                    return Err("ERROR: Cannot generate paralogue annotation in offline mode\n".into());
                }
                if cfg.on("rest") {
                    return Err("ERROR: Cannot generate paralogue annotation in REST mode\n".into());
                }
                return Err("ERROR: generating the paralogue annotation needs the Ensembl Compara database, which this build cannot reach; download the annotation file and pass it with paralogues=FILE\n".into());
            }
            let mut src = TabixSource::new(vec![TabixFile::open(&annot)?]).no_expand();
            src.user_params(&h);
            mode.annot = Some(src);
        }
    }
    let source = match () {
        _ if mode.matches.is_some() => basename(&get("matches").unwrap_or_default()).to_string(),
        _ if mode.vcf.is_some() => basename(&get("vcf").unwrap_or_default()).to_string(),
        _ if cache_on => "VEP cache".into(),
        _ if cfg.on("database") => "Ensembl API".into(),
        _ => String::new(),
    };
    let cache_opts = crate::cache::CacheOpts {
        root_dir: cfg.s("dir_cache").or(cfg.s("dir")).unwrap_or(".").to_string(),
        species: cfg.s("species").unwrap_or("homo_sapiens").to_string(),
        cache_version: cfg.s("cache_version").or(cfg.s("db_version")).unwrap_or(crate::of::API_VERSION).to_string(),
        version_is_default: false,
        assembly: cfg.s("assembly").map(|s| s.to_string()),
        refseq: cfg.on("refseq"),
        merged: cfg.on("merged"),
    };
    Ok(Box::new(Paralogues {
        min_perc_cov,
        min_perc_pos,
        regions,
        clnsig,
        clnsig_col,
        fields,
        mode,
        source,
        is_rest: cfg.s("output_format") == Some("json") || cfg.on("rest"),
        cache_on,
        offline: cfg.on("offline"),
        cache_opts,
        state: Mutex::new(State::default()),
    }))
}

/// _compose_alignment_from_cigar
fn compose(seq: &str, cigar: &str) -> Result<String, String> {
    if cigar.is_empty() || !cigar.bytes().all(|b| b.is_ascii_digit() || b == b'M' || b == b'D') {
        return Err(format!("Unsupported characters found in CIGAR line: {cigar}\n"));
    }
    let mut aln = seq.as_bytes().to_vec();
    let mut index = 0usize;
    let mut n = String::new();
    for c in cigar.chars() {
        if c.is_ascii_digit() {
            n.push(c);
            continue;
        }
        let k = n.parse::<usize>().ok().filter(|&x| x > 0).unwrap_or(1);
        n.clear();
        if c == 'D' {
            if index > aln.len() {
                return Err("substr outside of string".into());
            }
            aln.splice(index..index, std::iter::repeat_n(b'-', k));
        }
        index += k;
    }
    Ok(String::from_utf8_lossy(&aln).into_owned())
}

fn is_residue(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'*'
}
fn is_gap(b: u8) -> bool {
    matches!(b, b'-' | b'.' | b'=' | b'~')
}

/// Bio::LocatableSeq::column_from_residue_number (start 1, strand 0)
fn column_from_residue(aln: &str, res: i64) -> Option<i64> {
    let len = aln.bytes().filter(|&b| !is_gap(b)).count() as i64;
    if res < 1 || res > len {
        return None;
    }
    let (mut col, mut cur) = (0i64, 0i64);
    let b = aln.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let kind = if is_residue(b[i]) { 1 } else if is_gap(b[i]) { 2 } else { 0 };
        let mut j = i;
        while j < b.len() && kind != 0 && (if kind == 1 { is_residue(b[j]) } else { is_gap(b[j]) }) {
            j += 1;
        }
        if kind == 0 {
            i += 1;
            continue;
        }
        let l = (j - i) as i64;
        if kind == 2 {
            col += l;
        } else if cur + l < res {
            col += l;
            cur += l;
        } else {
            return Some(col + res - cur);
        }
        i = j;
    }
    None
}

/// Bio::LocatableSeq::location_from_column: the residue number of an
/// EXACT location (None for a gap or before the first residue).
fn location_from_column(aln: &str, col: i64) -> Result<Option<i64>, String> {
    if col < 1 || col as usize > aln.len() {
        return Err(format!("Column number [{col}] is larger than sequence length [{}]", aln.len()));
    }
    let b = &aln.as_bytes()[..col as usize];
    let pos = b.iter().filter(|&&c| c.is_ascii_alphabetic() || c == b'*').count() as i64;
    let c = b[col as usize - 1];
    Ok(if c.is_ascii_alphabetic() || c == b'*' { Some(pos) } else { None })
}

impl Paralogues {
    fn cache_src(&self, st: &mut State) -> Result<Arc<CacheSrc>, String> {
        if st.cache.is_none() {
            let r = crate::cache::CacheDir::open(&self.cache_opts).map(|dir| {
                let vt = dir.info.get("var_type").map(String::as_str);
                let has_var = !dir.variation_cols.is_empty() || vt.is_some();
                let var = has_var.then(|| crate::colocated::VariationCache::new(dir.dir.clone(), dir.variation_cols.clone(), 1.0, false, false));
                Arc::new(CacheSrc { tabix: vt == Some("tabix"), var, dir })
            });
            st.cache = Some(r);
        }
        st.cache.clone().unwrap()
    }

    /// _get_transcript_from_translation
    fn transcript_for(&self, st: &mut State, protein: &str, chr: Option<&str>, start: Option<i64>, strand_defined: bool) -> Result<Arc<Transcript>, String> {
        if let Some(t) = st.transcripts.get(protein) {
            return Ok(t.clone());
        }
        if self.cache_on {
            if let (Some(chr), Some(start), true) = (chr, start, strand_defined) {
                let cs = self.cache_src(st).map_err(|_| "ERROR: could not get transcripts from VEP cache".to_string())?;
                let up_down = 5000;
                for r in cs.dir.regions(start, start, up_down) {
                    let key = (chr.to_string(), r);
                    if !st.regions.contains_key(&key) {
                        let mut m = HashMap::new();
                        for t in cs.dir.load_region(chr, r)? {
                            if let Some(pid) = t.coding.as_ref().and_then(|c| c.protein_id.clone()) {
                                m.entry(pid).or_insert_with(|| Arc::new(t));
                            }
                        }
                        st.regions.insert(key.clone(), Arc::new(m));
                    }
                    if let Some(t) = st.regions[&key].get(protein).cloned() {
                        st.transcripts.insert(protein.to_string(), t.clone());
                        return Ok(t);
                    }
                }
            }
        }
        if self.offline {
            return Err(format!("Translation {protein} not cached; avoid using --offline to allow to connect to database\n"));
        }
        Err(format!("Translation {protein} not cached and the Ensembl database is not available in this build\n"))
    }

    /// _get_paralogues: the alignments of the rows for this protein
    fn alignments(&self, st: &mut State, p: &Pctx, protein: &str, ref_seq: &str) -> Result<Arc<Vec<Aln>>, String> {
        if let Some(a) = st.homologies.get(protein) {
            return Ok(a.clone());
        }
        let Some(src) = &self.mode.annot else { return Ok(Arc::new(vec![])) };
        let rows = src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &|l, _| Some(Line(l.to_string())))?;
        let mut out = Vec::new();
        for Line(l) in rows {
            let f: Vec<&str> = l.split('\t').collect();
            let g = |i: usize| f.get(i).copied().unwrap_or("");
            if g(5) != protein {
                continue;
            }
            if num(g(7)) < self.min_perc_cov || num(g(9)) < self.min_perc_pos {
                continue;
            }
            let (para_id, para_chr) = (g(15), g(11));
            let para = self.transcript_for(st, para_id, f.get(11).copied(), f.get(12).map(|s| num(s) as i64), f.get(13).is_some())?;
            let par_seq = para.cache.as_ref().and_then(|c| c.peptide.clone()).unwrap_or_default();
            let _ = para_chr;
            out.push(Aln {
                ref_id: protein.to_string(),
                ref_aln: compose(ref_seq, g(10))?,
                par_id: para_id.to_string(),
                par_aln: compose(&par_seq, g(17).trim_end_matches(['\r', '\n']))?,
                perc_cov: g(7).to_string(),
                perc_pos: g(9).to_string(),
            });
        }
        let a = Arc::new(out);
        st.homologies.insert(protein.to_string(), a.clone());
        Ok(a)
    }

    /// _fetch_cache_vars: the cache variants of a region, as summarised
    /// VariationFeatures (clinical significance states, fields).
    fn cache_vars(&self, st: &mut State, chr: &str, start: i64, end: i64) -> Result<Vec<crate::colocated::Existing>, String> {
        let cs = self.cache_src(st)?;
        let Some(vc) = &cs.var else { return Err("ERROR: could not get variants from VEP cache".into()) };
        let mut out = Vec::new();
        if cs.tabix && (start - 1 < 0 || end + 1 < 0) {
            return Err("You must specify a region in the format chr, chr:start or chr:start-end".into());
        }
        if cs.tabix {
            let t = st.var_tabix.entry(chr.to_string()).or_insert_with(|| crate::tabix::Tabix::open(&cs.dir.dir.join(chr).join("all_vars.gz")).ok());
            let Some(t) = t else { return Ok(out) };
            for l in t.query(chr, start - 1, end + 1).unwrap_or_default() {
                out.push(vc.parse(l.trim_end_matches('\n')));
            }
        } else {
            if !st.skip_slow_warning {
                eprintln!("Using non-indexed VEP cache is slow; for optimal performance, please use indexed VEP cache");
            }
            st.skip_slow_warning = true;
            let size = cs.dir.region_size;
            for r in cs.dir.regions(start, end, 1) {
                let p = cs.dir.dir.join(chr).join(format!("{}-{}_var.gz", r * size + 1, (r + 1) * size));
                let Ok(fh) = std::fs::File::open(&p) else { continue };
                let mut s = String::new();
                if flate2::read::MultiGzDecoder::new(fh).read_to_string(&mut s).is_err() {
                    continue;
                }
                for l in s.lines() {
                    let mut v = vc.parse(l);
                    if let Some(c) = v.cols.iter_mut().find(|(k, _)| k == "chr") {
                        c.1 = Some(chr.to_string());
                    }
                    if v.start <= end && v.end >= start {
                        out.push(v);
                    }
                }
            }
        }
        Ok(out)
    }

    /// _summarise_vf for a cache variant (a VariationFeature on a slice
    /// that starts at the variant)
    fn summarise_cache(&self, v: &crate::colocated::Existing, cov: &str, pos: &str) -> Vec<String> {
        let (s, e, strand) = (v.start, v.end, v.strand);
        let (rs, re) = if strand == 1 { (s + s - 1, s + e - 1) } else { (e - e + 1, e - s + 1) };
        let clin = v.get("clin_sig").filter(|c| crate::perl::truthy(Some(c))).map(|c| c.split(',').collect::<Vec<_>>().join("/")).unwrap_or_default();
        self.fields
            .iter()
            .map(|f| {
                let x = match f.as_str() {
                    "identifier" => v.variation_name().to_string(),
                    "chromosome" => v.get("chr").unwrap_or("").to_string(),
                    "start" => rs.to_string(),
                    "end" => re.to_string(),
                    "strand" => strand.to_string(),
                    "alleles" => v.allele_string().to_string(),
                    "clinical_significance" => clin.clone(),
                    "perc_cov" => cov.to_string(),
                    "perc_pos" => pos.to_string(),
                    _ => String::new(),
                };
                if crate::perl::truthy(Some(&x)) {
                    x
                } else {
                    String::new()
                }
            })
            .collect()
    }

    fn significant(&self, states: &[Option<&str>]) -> bool {
        let Some(re) = &self.clnsig else { return true };
        if !states.iter().any(|s| s.is_some()) {
            return false;
        }
        states.iter().any(|s| re.is_match(s.unwrap_or("")))
    }

    fn render(&self, vals: Vec<String>) -> V {
        if self.is_rest {
            V::H(self.fields.iter().cloned().zip(vals.into_iter().map(V::S)).collect())
        } else {
            V::S(vals.join(":"))
        }
    }

    /// _prepare_vcf_info
    fn vcf_info(&self, d: &VarRec, cov: &str, pos: &str) -> Vec<String> {
        self.fields
            .iter()
            .map(|f| {
                let v = match f.as_str() {
                    "perc_cov" => Some(cov.to_string()),
                    "perc_pos" => Some(pos.to_string()),
                    _ => d.data.get(f).cloned().flatten(),
                };
                v.unwrap_or_default().replace(',', " ").replace([':', '|'], "_")
            })
            .collect()
    }
}

/// _join_results with _obj_in_arrayref
fn join(all: &mut Vec<(String, Vec<V>)>, key: &str, v: V) {
    let i = match all.iter().position(|(k, _)| k == key) {
        Some(i) => i,
        None => {
            all.push((key.to_string(), vec![]));
            all.len() - 1
        }
    };
    let same = |a: &V, b: &V| match (a, b) {
        (V::H(x), V::H(y)) => {
            let mut x: Vec<_> = x.iter().collect();
            let mut y: Vec<_> = y.iter().collect();
            x.sort_by(|a, b| a.0.cmp(&b.0));
            y.sort_by(|a, b| a.0.cmp(&b.0));
            x.len() == y.len() && x.iter().zip(&y).all(|(a, b)| a.0 == b.0 && a.1 == b.1)
        }
        (V::H(_), _) | (_, V::H(_)) => false,
        _ => a == b,
    };
    if !all[i].1.iter().any(|x| same(x, &v)) {
        all[i].1.push(v);
    }
}

fn parse_vcf(l: &str, col: Option<&str>) -> VarRec {
    let f: Vec<&str> = l.split('\t').collect();
    let g = |i: usize| f.get(i).copied().unwrap_or("").to_string();
    let (mut start, mut r, mut a) = (num(&g(1)) as i64, g(3), g(4));
    if a.len() != r.len() && !r.is_empty() && !a.is_empty() && r.as_bytes()[0] == a.as_bytes()[0] {
        start += 1;
        r = r[1..].to_string();
        a = a[1..].to_string();
        if r.is_empty() {
            r = "-".into();
        }
        if a.is_empty() {
            a = "-".into();
        }
    }
    let mut d: HashMap<String, Option<String>> = HashMap::new();
    for (k, v) in [
        ("chromosome", g(0)),
        ("start", start.to_string()),
        ("identifier", g(2)),
        ("alleles", format!("{r}/{a}")),
        ("ref", r.clone()),
        ("alt", a.clone()),
        ("quality", g(5)),
        ("filter", g(6)),
    ] {
        d.insert(k.into(), Some(v));
    }
    for fld in g(7).split(';') {
        let mut kv = fld.split('=');
        let k = kv.next().unwrap_or("").to_string();
        d.insert(k, kv.next().map(String::from));
    }
    if let Some(c) = col {
        let v = d.get(c).cloned().flatten();
        d.insert("clinical_significance".into(), v);
    }
    VarRec { start, end: 0, data: d, ..Default::default() }
}

fn parse_matches(l: &str, cols: &[String], col: Option<&str>) -> VarRec {
    let f: Vec<&str> = l.split('\t').collect();
    let g = |i: usize| f.get(i).map(|s| s.to_string());
    let mut d: HashMap<String, Option<String>> = HashMap::new();
    d.insert("chr".into(), g(7));
    d.insert("chromosome".into(), g(7));
    d.insert("start".into(), g(8));
    d.insert("end".into(), g(9));
    d.insert("identifier".into(), g(6));
    d.insert("alleles".into(), Some(format!("{}/{}", g(10).unwrap_or_default(), g(11).unwrap_or_default())));
    d.insert("feature".into(), g(12));
    for (i, c) in cols.iter().enumerate() {
        d.insert(c.clone(), g(13 + i));
    }
    if let Some(c) = col {
        let v = d.get(c).cloned().flatten();
        d.insert("clinical_significance".into(), v);
    }
    VarRec {
        start: g(1).map(|s| num(&s) as i64).unwrap_or(0),
        end: g(2).map(|s| num(&s) as i64).unwrap_or(0),
        feature: g(3).unwrap_or_default(),
        perc_cov: g(4).unwrap_or_default(),
        perc_pos: g(5).unwrap_or_default(),
        data: d,
    }
}

impl Plugin for Paralogues {
    fn name(&self) -> &str {
        "Paralogues"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h = vec![(
            "PARALOGUE_VARIANTS".to_string(),
            format!("Variants from {} in paralogue locations (colon-separated fields: {})", self.source, self.fields.join(":")),
        )];
        if self.regions {
            h.push((
                "PARALOGUE_REGIONS".into(),
                "Genomic location of paralogue regions (colon-separated fields: chromosome:start:end:transcript_id:perc_cov:perc_pos)".into(),
            ));
        }
        h
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature"]
    }
    fn run(&self, p: &Pctx, _line: &Hash) -> Out {
        let Some(tr) = p.transcript() else {
            return Out::Die("Can't locate object method \"translation_start\" via package \"Bio::EnsEMBL::Variation::RegulatoryFeatureVariation\"".into());
        };
        let (ts, te) = match p.tr {
            Some((c, ti)) if p.hgvsp_calls.get() > 0 && (p.a.r.translation_start.is_some() || p.a.r.hgvsp.is_some()) => crate::of::plugin_hgvs_translation_coords(p.vf, p.a, c, ti, p.oc, p.hgvsp_calls.get() - 1),
            _ => (p.a.r.translation_start, p.a.r.translation_end),
        };
        let (Some(ts), Some(te)) = (ts, te) else { return Out::none() };
        if ts != te {
            return Out::none();
        }
        let r = match &self.mode.matches {
            Some((src, cols)) => self.from_matches(p, tr, src, cols),
            None => self.from_annotation(p, tr, ts),
        };
        match r {
            Ok(all) => Out::Fields(all.into_iter().map(|(k, v)| (k, if self.is_rest { V::A(v) } else { V::L(v.into_iter().map(|x| x.join(",")).collect()) })).collect()),
            Err(e) => Out::Die(e),
        }
    }
}

type Results = Vec<(String, Vec<V>)>;

impl Paralogues {
    fn regions_out(&self, all: &mut Results, vals: [String; 6]) {
        if !self.regions {
            return;
        }
        let v = if self.is_rest {
            let keys = ["chromosome", "start", "end", "transcript_id", "perc_cov", "perc_pos"];
            V::H(keys.iter().map(|k| k.to_string()).zip(vals.into_iter().map(V::S)).collect())
        } else {
            V::S(vals.join(":"))
        };
        join(all, "PARALOGUE_REGIONS", v);
    }

    fn from_matches(&self, p: &Pctx, tr: &Transcript, src: &TabixSource<VarRec>, cols: &[String]) -> Result<Results, String> {
        let (s, e) = if p.vf.start < p.vf.end { (p.vf.start, p.vf.end) } else { (p.vf.end, p.vf.start) };
        let col = self.clnsig_col.as_deref();
        let data = src.get_data(&p.vf.chr, s, e, None, &|l, _| Some(parse_matches(l, cols, col)))?;
        let mut all = Results::new();
        for d in data {
            if d.feature != tr.id {
                continue;
            }
            let clin = d.data.get("clinical_significance").cloned().flatten();
            if self.significant(&[clin.as_deref()]) {
                let v = self.render(self.vcf_info(&d, &d.perc_cov, &d.perc_pos));
                join(&mut all, "PARALOGUE_VARIANTS", v);
            }
            let g = |k: &str| d.data.get(k).cloned().flatten().unwrap_or_default();
            self.regions_out(&mut all, [g("chr"), g("start"), g("end"), g("feature"), d.perc_cov.clone(), d.perc_pos.clone()]);
        }
        Ok(all)
    }

    fn from_annotation(&self, p: &Pctx, tr: &Transcript, ts: i64) -> Result<Results, String> {
        if self.mode.remote {
            return Err("ERROR: paralogues=remote needs the Ensembl Compara database, which this build cannot reach\n".into());
        }
        let Some(protein) = tr.coding.as_ref().and_then(|c| c.protein_id.clone()) else { return Ok(vec![]) };
        let ref_seq = match p.tr {
            Some((c, ti)) => c.tr_seqs(ti).peptide.clone().unwrap_or_default(),
            None => String::new(),
        };
        let mut st = self.state.lock().unwrap();
        let alns = self.alignments(&mut st, p, &protein, &ref_seq)?;
        let mut all = Results::new();
        for aln in alns.iter() {
            // _get_paralogue_coords
            if ts > ref_seq.len() as i64 {
                return Ok(all);
            }
            if protein != aln.ref_id && protein != aln.par_id {
                continue;
            }
            let Some(col) = column_from_residue(&aln.ref_aln, ts) else {
                return Err(format!("Could not find a sequence segment in {protein} containing residue number {ts}"));
            };
            let Some(res) = location_from_column(&aln.par_aln, col)? else { continue };
            let para = self.transcript_for(&mut st, &aln.par_id, None, None, false)?;
            let Some(&(gs, ge, _)) = para.pep2genomic(res, res).first() else { continue };
            let (chr, tid) = (para.chrom.clone(), para.id.clone());
            let variants: Vec<V> = match &self.mode.vcf {
                Some(src) => {
                    let col = self.clnsig_col.as_deref();
                    let data = src.get_data(&chr, gs, ge, None, &|l, _| Some(parse_vcf(l, col)))?;
                    data.iter()
                        .filter(|d| self.significant(&[d.data.get("clinical_significance").cloned().flatten().as_deref()]))
                        .map(|d| self.render(self.vcf_info(d, &aln.perc_cov, &aln.perc_pos)))
                        .collect()
                }
                None => {
                    let vars = if self.cache_on {
                        self.cache_vars(&mut st, &chr, gs, ge)?
                    } else {
                        return Err("ERROR: cannot fetch variants from cache (no cache available?) neither from Ensembl API (database mode must be enabled)".into());
                    };
                    vars.iter()
                        .filter(|v| {
                            let states: Vec<Option<&str>> = match v.get("clin_sig").filter(|c| crate::perl::truthy(Some(c))) {
                                Some(c) => c.split(',').map(Some).collect(),
                                None => vec![],
                            };
                            self.significant(&states)
                        })
                        .map(|v| self.render(self.summarise_cache(v, &aln.perc_cov, &aln.perc_pos)))
                        .collect()
                }
            };
            for v in variants {
                join(&mut all, "PARALOGUE_VARIANTS", v);
            }
            self.regions_out(&mut all, [chr, gs.to_string(), ge.to_string(), tid, aln.perc_cov.clone(), aln.perc_pos.clone()]);
        }
        Ok(all)
    }
}

/// Perl's `split /SEP/`: trailing empty fields dropped.
fn perl_split<'a>(s: &'a str, sep: char) -> Vec<&'a str> {
    let mut v: Vec<&str> = s.split(sep).collect();
    while v.last() == Some(&"") {
        v.pop();
    }
    v
}

/// Paralogues::prepare_matches_file: the paralogue regions of an annotated
/// (bgzipped or plain) VCF, one row per region and variant, sorted, bgzipped
/// and tabix-indexed as OUTFILE.gz (default: paralogues_matches.tsv next to
/// the input).
pub fn prepare_matches_file(results: &str, outfile: Option<&str>) -> Result<(), String> {
    use crate::bgzf::{gnu_sort_keys, SortKey};
    let dir = match results.rfind('/') {
        Some(0) => "/".to_string(),
        Some(i) => results[..i].to_string(),
        None => ".".to_string(),
    };
    let outfile = outfile.map(String::from).unwrap_or(format!("{dir}/paralogues_matches.tsv"));
    let abs = if results.starts_with('/') {
        results.to_string()
    } else {
        format!("{}/{results}", std::env::current_dir().map(|d| d.display().to_string()).unwrap_or_default())
    };
    if !std::path::Path::new(&abs).exists() {
        return Err(format!("File not found: {abs}\n"));
    }
    let f = std::fs::File::open(&abs).map_err(|_| format!("Not able to open file: {abs}\n"))?;
    let mut raw = Vec::new();
    std::io::BufReader::new(f).read_to_end(&mut raw).map_err(|_| format!("Not able to open file: {abs}\n"))?;
    let text = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut s = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut s).map_err(|e| e.to_string())?;
        s
    } else {
        raw
    };
    let text = String::from_utf8_lossy(&text);
    let mut info_fields: Vec<String> = Vec::new();
    let mut csq_cols: Option<Vec<String>> = None;
    let mut header: Option<String> = None;
    let mut rows: Vec<String> = Vec::new();
    let mut progress = 0usize;
    let info_re = regex::Regex::new(r"^##INFO=<ID=(.*?),").unwrap();
    let fmt_re = regex::Regex::new(r#".*Format: (.*)">"#).unwrap();
    for line in text.split_inclusive('\n') {
        let line = line.strip_suffix('\n').unwrap_or(line);
        if let Some(c) = info_re.captures(line) {
            if &c[1] == "CSQ" {
                if let Some(m) = fmt_re.captures(line) {
                    csq_cols = Some(perl_split(&m[1], '|').into_iter().map(String::from).collect());
                }
            } else {
                info_fields.push(c[1].to_string());
            }
        }
        if line.starts_with('#') {
            continue;
        }
        let Some(cols) = &csq_cols else { return Err("Could not find INFO attribute for CSQ; check if VCF header is okay\n".into()) };
        if progress % 100000 == 0 {
            println!("Processing line {progress}...");
        }
        progress += 1;
        if header.is_none() {
            let mut h: Vec<String> = MATCHES_HEADER.iter().map(|s| s.trim_start_matches('#').to_string()).collect();
            h.extend(info_fields.iter().cloned());
            header = Some(format!("#{}", h.join("\t")));
        }
        let f = perl_split(line, '\t');
        let g = |i: usize| f.get(i).copied().unwrap_or("");
        let (chr, start, id, r, alt) = (g(0), g(1), g(2), g(3), g(4));
        // `{ map { split /=/ } split /;/ }`: a flag shifts the pairs
        let flat: Vec<&str> = perl_split(g(7), ';').into_iter().flat_map(|x| perl_split(x, '=')).collect();
        let mut info: HashMap<&str, Option<&str>> = HashMap::new();
        for p in flat.chunks(2) {
            info.insert(p[0], p.get(1).copied());
        }
        let csq = info.get("CSQ").copied().flatten().unwrap_or("");
        for each in perl_split(csq, ',') {
            let vals = perl_split(each, '|');
            let res = |k: &str| cols.iter().position(|c| c == k).and_then(|i| vals.get(i).copied());
            let Some(reg) = res("PARALOGUE_REGIONS").filter(|r| *r != "-") else { continue };
            for region in perl_split(reg, '&') {
                let end = num(start) as i64 + alt.len() as i64 - 1;
                let mut d = vec![region.replace(':', "\t"), id.into(), chr.into(), start.into(), end.to_string(), r.into(), alt.into(), res("Feature").unwrap_or("").into()];
                for k in &info_fields {
                    d.push(match info.get(k.as_str()).copied().flatten() {
                        Some(v) if k != "CSQ" => v.to_string(),
                        _ => "NA".into(),
                    });
                }
                rows.push(d.join("\t"));
            }
        }
    }
    println!("Sorting file...");
    gnu_sort_keys(
        &mut rows,
        &[(1, SortKey::Version), (2, SortKey::Numeric), (3, SortKey::Numeric), (7, SortKey::Version), (8, SortKey::Numeric), (9, SortKey::Numeric)],
    );
    println!("Compressing file with bgzip...");
    println!("Indexing file with tabix...");
    let out_gz = format!("{outfile}.gz");
    crate::bgzf::write_indexed(
        std::path::Path::new(&out_gz),
        &header.into_iter().collect::<Vec<_>>(),
        rows,
        crate::bgzf::generic(1, 2, 3),
        crate::bgzf::SortBy::Given,
    )
}
