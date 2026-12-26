//! G2P: filters variants on genes from a Gene2Phenotype (or PanelApp)
//! panel, checks whether each individual's variants fulfil the gene's
//! allelic requirement, and writes TXT and HTML reports when the run ends.
//!
//! The plugin keeps VEP's own bookkeeping, quirks included: the per-run
//! log file it writes while annotating and re-reads in finish(), the
//! variant cache that empties whenever a new variant arrives, and the
//! hash orders of its reports (reproduced with crate::perlhash).

use super::tabixdata::{Rec, TabixSource};
use super::tabixmisc::legacy_parse_vcf;
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use crate::perlhash::{key_order, PHash};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("G2P", g2p)]
}

const AF_KEYS: &[&str] = &[
    "AA", "AFR", "AMR", "EA", "EAS", "EUR", "SAS", "gnomAD", "gnomAD_AFR", "gnomAD_AMR", "gnomAD_ASJ", "gnomAD_EAS", "gnomAD_FIN",
    "gnomAD_NFE", "gnomAD_OTH", "gnomAD_SAS", "gnomADg", "gnomADg_AFR", "gnomADg_AMR", "gnomADg_ASJ", "gnomADg_EAS", "gnomADg_FIN",
    "gnomADg_NFE", "gnomADg_OTH", "gnomADg_SAS", "gnomADg_EAS", "gnomADg_REMAINING", "gnomADg_MID", "gnomADe", "gnomADe_AFR",
    "gnomADe_AMR", "gnomADe_ASJ", "gnomADe_EAS", "gnomADe_FIN", "gnomADe_NFE", "gnomADe_OTH", "gnomADe_SAS", "gnomADe_EAS",
    "gnomADe_REMAINING", "gnomADe_MID",
];
const AF_FROM_VCF_KEYS: &[&str] = &["uk10k", "topmed", "gnomADe", "gnomADe_r2.1.1", "gnomADg", "gnomADg_v3.1.2", "gnomADe_v4.1", "gnomADg_v4.1"];
const DEFAULT_CONFIDENCE: &[&str] = &["confirmed", "probable", "definitive", "strong", "moderate"];
const DEFAULT_TYPES: &[&str] = &[
    "splice_donor_variant", "splice_acceptor_variant", "stop_gained", "frameshift_variant", "stop_lost", "initiator_codon_variant",
    "inframe_insertion", "inframe_deletion", "missense_variant", "coding_sequence_variant", "start_lost", "transcript_ablation",
    "transcript_amplification", "protein_altering_variant",
];
const SUPPORTED_CONFIDENCE: &[&str] = &["confirmed", "definitive", "probable", "strong", "moderate", "possible", "limited", "both RD and IF"];
const AFVCF_KEYS: &[&str] = &[
    "uk10k_GRCh37", "uk10k_GRCh38", "topmed_GRCh37", "topmed_GRCh38", "gnomADe_GRCh37", "gnomADe_r2.1.1_GRCh38", "gnomADg_GRCh37",
    "gnomADg_v3.1.2_GRCh38", "gnomADg_v4.1_GRCh37", "gnomADe_v4.1_GRCh37", "gnomADg_v4.1_GRCh38", "gnomADe_v4.1_GRCh38",
];
const A_KEYS: &[&str] = &["uk10k", "topmed", "gnomADe", "gnomADe_r2.1.1", "gnomADg", "gnomADg_v3.1.2", "gnomADg_v4.1", "gnomADe_v4.1"];

/// $af_key_2_population_name
fn population_description(k: &str) -> Option<&'static str> {
    Some(match k {
        "minor_allele_freq" => "global allele frequency (AF) from 1000 Genomes Phase 3 data",
        "AFR" => "1000GENOMES:phase_3:AFR",
        "AMR" => "1000GENOMES:phase_3:AMR",
        "EAS" => "1000GENOMES:phase_3:EAS",
        "EUR" => "1000GENOMES:phase_3:EUR",
        "SAS" => "1000GENOMES:phase_3:SAS",
        "AA" => "Exome Sequencing Project 6500:African_American",
        "EA" => "Exome Sequencing Project 6500:European_American",
        "gnomAD" => "Genome Aggregation Database:Total",
        "gnomAD_AFR" => "Genome Aggregation Database exomes v2.1:African/African American",
        "gnomAD_AMR" => "Genome Aggregation Database exomes v2.1:Latino/Admixed American",
        "gnomAD_ASJ" => "Genome Aggregation Database exomes v2.1:Ashkenazi Jewish",
        "gnomAD_EAS" => "Genome Aggregation Database exomes v2.1:East Asian",
        "gnomAD_FIN" => "Genome Aggregation Database exomes v2.1:Finnish",
        "gnomAD_NFE" => "Genome Aggregation Database exomes v2.1:Non-Finnish European",
        "gnomAD_OTH" => "Genome Aggregation Database exomes v2.1:Other (population not assigned)",
        "gnomAD_SAS" => "Genome Aggregation Database exomes v2.1:South Asian",
        "gnomADe_MID" => "Genome Aggregation Database exomes Mid Eastern",
        "gnomADg_MID" => "Genome Aggregation Database genomes Mid Eastern",
        "gnomADe_REMAINING" => "Genome Aggregation Database exomes Remaining",
        "gnomADg_REMAINING" => "Genome Aggregation Database genomes Remaining",
        _ => return None,
    })
}

/// One allelic requirement: its frequency threshold (as Perl prints it,
/// and as a number) and the variant counts by zygosity that fulfil it.
#[derive(Clone, Debug)]
struct ArRule {
    af: String,
    af_num: f64,
    het: usize,
    hom: usize,
}

/// $allelic_requirements, keyed in the order the source lists them.
fn allelic_requirements() -> Vec<(&'static str, ArRule)> {
    let r = |af: &str, het: usize| ArRule { af: af.to_string(), af_num: crate::perl::num(af), het, hom: 1 };
    vec![
        ("biallelic", r("0.005", 2)),
        ("biallelic_autosomal", r("0.005", 2)),
        ("biallelic_PAR", r("0.005", 2)),
        ("monoallelic", r("0.0001", 1)),
        ("monoallelic_autosomal", r("0.0001", 1)),
        ("hemizygous", r("0.0001", 1)),
        ("hemizygous_biallelic", r("0.0001", 2)),
        ("monoallelic_X_hem", r("0.0001", 1)),
        ("monoallelic_Y_hem", r("0.0001", 1)),
        ("x-linked dominant", r("0.0001", 1)),
        ("monoallelic_X_het", r("0.0001", 1)),
        ("x-linked over-dominance", r("0.0001", 1)),
        ("mitochondrial", r("0.0001", 1)),
        ("monoallelic_PAR", r("0.0001", 1)),
    ]
}

/// The GenCC variant consequences each SO term satisfies.
fn gencc_terms(consequence: &str, broad: bool) -> Option<Vec<&'static str>> {
    let mut v: Vec<&'static str> = match consequence {
        "absent gene product" => vec!["splice_donor_variant", "start_lost", "frameshift_variant", "stop_gained"],
        "altered gene product structure" => {
            vec!["stop_gained", "splice_donor_variant", "stop_lost", "missense_variant", "inframe_insertion", "inframe_deletion"]
        }
        "increased gene product level" => vec![],
        "decreased gene product level" => {
            vec!["splice_acceptor_variant", "splice_donor_variant", "start_lost", "frameshift_variant", "stop_gained"]
        }
        "altered gene product level" => vec!["splice_donor_variant", "start_lost", "frameshift_variant", "stop_gained"],
        _ => return None,
    };
    if broad {
        v.extend(match consequence {
            "absent gene product" | "altered gene product structure" => vec!["splice_acceptor_variant"],
            "increased gene product level" | "decreased gene product level" => vec!["splice_region_variant"],
            "altered gene product level" => vec!["splice_region_variant", "splice_acceptor_variant"],
            _ => vec![],
        });
    }
    Some(v)
}

/// One panel gene. A list is None until the file gave it a value
/// (`defined $gene_data->{...}`).
#[derive(Clone, Debug, Default)]
struct GeneData {
    xrefs: Option<Vec<String>>,
    hgnc: Option<Vec<Option<String>>>,
    confidence_category: Option<Vec<Option<String>>>,
    ar: Option<Vec<String>>,
    confidence_value: Option<Vec<String>>,
    gencc: Option<Vec<String>>,
}

fn push<T>(l: &mut Option<Vec<T>>, v: T) {
    l.get_or_insert_with(Vec::new).push(v);
}

/// Perl's split(/;\s*/, $s): trailing empty fields go.
fn split_semi(s: &str) -> Vec<String> {
    let re = regex::Regex::new(r";\s*").unwrap();
    let mut v: Vec<String> = re.split(s).map(String::from).collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

/// Text::CSV getline over a whole file: quoted fields, doubled quotes and
/// line breaks inside quotes.
fn parse_csv(text: &str, sep: char) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    let mut row = Vec::new();
    let mut field = String::new();
    let mut quoted = false;
    let mut started = false;
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if quoted {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    field.push('"');
                    chars.next();
                } else {
                    quoted = false;
                }
            } else {
                field.push(c);
            }
            continue;
        }
        match c {
            '"' if field.is_empty() => {
                quoted = true;
                started = true;
            }
            c if c == sep => {
                row.push(std::mem::take(&mut field));
                started = true;
            }
            '\r' if chars.peek() == Some(&'\n') => {}
            '\n' => {
                row.push(std::mem::take(&mut field));
                rows.push(std::mem::take(&mut row));
                started = false;
            }
            c => {
                field.push(c);
                started = true;
            }
        }
    }
    if started || !field.is_empty() {
        row.push(field);
        rows.push(row);
    }
    rows
}

/// A record of the variant include list (legacy parse_line, minimal).
#[derive(Clone, Debug)]
struct IncludeRec {
    start: i64,
    end: i64,
    allele_string: String,
}

impl Rec for IncludeRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

/// minimise_alleles for one VF
fn minimise(start: i64, end: i64, als: &str) -> (i64, i64, String) {
    let n = als.split('/').count();
    if als.is_empty() || n != 2 || als.starts_with('/') || als.ends_with('/') {
        return (start, end, als.to_string());
    }
    let (mut r, mut a) = als.split_once('/').map(|(r, a)| (r.to_string(), a.to_string())).unwrap();
    let (mut s, mut e) = (start, end);
    while !r.is_empty() && !a.is_empty() && r.as_bytes()[0] == a.as_bytes()[0] && r != "0" && a != "0" {
        r.remove(0);
        a.remove(0);
        s += 1;
    }
    while !r.is_empty() && !a.is_empty() && r.as_bytes()[r.len() - 1] == a.as_bytes()[a.len() - 1] && r != "0" && a != "0" {
        r.pop();
        a.pop();
        e -= 1;
    }
    let r = if r.is_empty() { "-".to_string() } else { r };
    let a = if a.is_empty() { "-".to_string() } else { a };
    (s, e, format!("{r}/{a}"))
}

#[derive(Default, Debug)]
struct VfCache {
    include: bool,
    pass: Option<bool>,
}

#[derive(Default)]
struct State {
    /// None: undef (looked up again next time)
    gene_cache: HashMap<String, Option<bool>>,
    vf_cache: HashMap<String, VfCache>,
    transcript_cache: HashSet<String>,
    ar: HashMap<String, PHash<()>>,
    /// individual -> transcript -> zygosity -> variant names
    per_individual: HashMap<String, HashMap<String, HashMap<String, PHash<()>>>>,
    highest: HashMap<String, f64>,
    vf_cache_name: String,
    tmp_gene_symbol: Option<String>,
}

struct G2P {
    file: String,
    log_dir: String,
    log_file: String,
    txt_report: String,
    html_report: String,
    by_symbol: bool,
    only_mane: bool,
    types: HashSet<String>,
    filter_cm: Option<String>,
    flag_cm: Option<String>,
    assembly: String,
    ars: Vec<(&'static str, ArRule)>,
    frequency_threshold: f64,
    gene_data: PHash<GeneData>,
    prev_symbols: HashMap<String, String>,
    hgnc_mapping: PHash<String>,
    include: Option<TabixSource<IncludeRec>>,
    /// the config values new() sets
    cfg_sets: Vec<(&'static str, String)>,
    state: Mutex<State>,
}

/// BaseVepPlugin::params_to_hash, keeping the order params came in.
fn g2p(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut h: HashMap<String, String> = params_to_hash(&params)?;
    let mut by_symbol: Option<String> = None;
    let mut ars = allelic_requirements();
    let keyed = !h.is_empty();
    let file = if !keyed {
        params.first().cloned().unwrap_or_default()
    } else {
        // `close $file` with no file name dies
        let Some(f) = h.get("file").cloned() else {
            return Err("Can't use an undefined value as a symbol reference".into());
        };
        if let Ok(t) = std::fs::read(&f) {
            let t = String::from_utf8_lossy(&t);
            if t.split_inclusive('\n').next().is_some_and(|l| l.contains("Model_Of_Inheritance")) {
                by_symbol = Some("1".into());
            }
        }
        for af in ["af_monoallelic", "af_biallelic"] {
            if let Some(v) = h.get(af) {
                if crate::perl::truthy(Some(v)) {
                    let n = crate::config::perl_num(v);
                    if !n.is_some_and(|n| (0.0..=1.0).contains(&n)) {
                        return Err(format!("ERROR: Invalid value for af: {v}\n"));
                    }
                }
                let name = &af[3..];
                if let Some((_, r)) = ars.iter_mut().find(|(n, _)| *n == name) {
                    r.af = v.clone();
                    r.af_num = crate::perl::num(v);
                }
            }
        }
        f
    };
    if let Some(v) = h.get("filter_by_gene_symbol") {
        by_symbol = Some(v.clone());
    }
    // log directory and report names
    let t = crate::runner::get_time();
    let n = |a: usize, b: usize| t[a..b].parse::<u32>().unwrap_or(0).to_string();
    let stamp = [n(0, 4), n(5, 7), n(8, 10), n(11, 13), n(14, 16), n(17, 19)].join("_");
    let cwd = std::env::current_dir().map(|d| d.to_string_lossy().into_owned()).unwrap_or_default();
    let log_dir = h.get("log_dir").filter(|v| crate::perl::truthy(Some(v))).cloned().unwrap_or_else(|| format!("{cwd}/g2p_log_dir_{stamp}"));
    let p = std::path::Path::new(&log_dir);
    if !p.is_dir() {
        if let Err(e) = std::fs::create_dir(p) {
            return Err(format!("ERROR: Couldn't create log_dir {log_dir} {}\n", crate::perl::errno_text(&e)));
        }
    } else {
        let rd = std::fs::read_dir(p).map_err(|e| format!("ERROR: There was a problem opening the log_dir: {}\n", crate::perl::errno_text(&e)))?;
        if rd.count() != 0 {
            return Err(format!("ERROR: The log directory ({log_dir}) is not empty. You need to empty directory before using the plugin \n"));
        }
    }
    let report = |k: &str, ext: &str| -> String {
        h.get(k).filter(|v| crate::perl::truthy(Some(v))).cloned().unwrap_or_else(|| format!("{cwd}/{k}_{stamp}.{ext}"))
    };
    let txt_report = report("txt_report", "txt");
    let html_report = report("html_report", "html");
    // confidence levels
    let mut levels: Vec<String> = DEFAULT_CONFIDENCE.iter().map(|s| s.to_string()).collect();
    if h.get("all_confidence_levels").is_some_and(|v| crate::perl::truthy(Some(v))) {
        if h.get("confidence_levels").is_some_and(|v| crate::perl::truthy(Some(v))) {
            eprintln!("Option all_confidence_levels set to 1 overwrites confidence levels provided with confidence_levels option. at G2P.pm line 1.");
        }
        levels.insert(0, "possible".into());
    } else if let Some(c) = h.get("confidence_levels").filter(|v| crate::perl::truthy(Some(v))) {
        let mut l = Vec::new();
        for x in regex::Regex::new(r"[;&|]").unwrap().split(c) {
            if !SUPPORTED_CONFIDENCE.contains(&x) {
                return Err(format!(
                    "{x} is not a supported value for supported confidence levels. Supported values are: {}",
                    key_order(SUPPORTED_CONFIDENCE).join(", ")
                ));
            }
            l.push(x.to_string());
            if x == "both RD and IF" {
                l.push("both DD and IF".into());
            }
        }
        if !l.is_empty() {
            levels = l;
        }
    }
    let on = |k: &str| h.get(k).is_some_and(|v| crate::perl::truthy(Some(v)));
    if on("only_vcf_freq") && !on("af_from_vcf") {
        return Err("only_vcf_freq option can only be used with af_from_vcf".into());
    }
    let assembly = super::init_assembly(cfg).map(String::from);
    if on("af_from_vcf") {
        let Some(asm) = assembly.as_deref() else {
            return Err("Assembly needs to be defined to use af_from_vcf option".into());
        };
        let keys: Vec<String> = match h.get("af_from_vcf_keys").filter(|v| crate::perl::truthy(Some(v))) {
            Some(k) => regex::Regex::new(r"[;&|]").unwrap().split(k).map(String::from).collect(),
            None => AF_FROM_VCF_KEYS.iter().map(|s| s.to_string()).collect(),
        };
        for k in &keys {
            if h.contains_key("af_from_vcf_keys") && !AFVCF_KEYS.contains(&format!("{k}_{asm}").as_str()) {
                return Err(format!(
                    "{k} is not a supported key. Supported keys and assembly are: {}.\n\n                 gnomADe, gnomADg, gnomADg_v4.1 and gnomADe_v4.1 is supported for assembly GRCh37 \n\n                 gnomADe_r2.1.1, gnomADg_v3.1.2 and gnomADg_v4.1 and gnomADe_v4.1 is supported for assembly GRCh38 \n",
                    key_order(A_KEYS).join(",")
                ));
            }
        }
        // the frequencies come from Ensembl's remote VCF collections
        return Err("ERROR: G2P af_from_vcf reads remote VCF collections, which this build cannot reach yet\n".into());
    }
    let mut include = None;
    if let Some(f) = h.get("variant_include_list").filter(|v| crate::perl::truthy(Some(v))) {
        if !std::path::Path::new(f).is_file() {
            return Err(format!("Variant include list ({f}) does not exist."));
        }
        include = Some(TabixSource::open_lazy(std::slice::from_ref(f)));
    }
    if let Some(v) = &by_symbol {
        if crate::perl::num(v) != 1.0 {
            return Err("The option --filter_by_gene_symbol needs to be set to 1 \n".into());
        }
    }
    if let Some(v) = h.get("only_mane") {
        if crate::perl::num(v) != 1.0 {
            return Err("The option --only_mane needs to be set to 1 \n".into());
        }
        if assembly.as_deref() != Some("GRCh38") {
            return Err("The option --only_mane only works with GRCh38 assembly \n".into());
        }
    }
    let filter_cm = h.get("filter_consequence_match").cloned();
    let flag_cm = h.get("flag_consequence_match").cloned();
    if filter_cm.is_some() && flag_cm.is_some() {
        return Err("The options --filter_consequence_match and --flag_consequence_match are incompatible\n".into());
    }
    if let Some(v) = &filter_cm {
        if v != "strict" && v != "broad" {
            return Err("The option --filter_consequence_match only supports values 'strict' or 'broad'\n".into());
        }
    }
    if let Some(v) = &flag_cm {
        if v != "strict" && v != "broad" {
            return Err("The option --flag_consequence_match only supports values 'strict' or 'broad'\n".into());
        }
    }
    let types: HashSet<String> = match h.get("types").filter(|v| keyed && crate::perl::truthy(Some(v))) {
        Some(t) => regex::Regex::new(r"[;&|]").unwrap().split(t).map(String::from).collect(),
        None => DEFAULT_TYPES.iter().map(|s| s.to_string()).collect(),
    };
    h.remove("types");
    let frequency_threshold = ars.iter().map(|(_, r)| r.af_num).fold(0.0, f64::max);
    let log_file = format!("{log_dir}/{}.txt", std::process::id());
    let mut g = G2P {
        file: file.clone(),
        log_dir,
        log_file,
        txt_report,
        html_report,
        by_symbol: by_symbol.is_some(),
        only_mane: h.contains_key("only_mane"),
        types,
        filter_cm,
        flag_cm,
        assembly: assembly.unwrap_or_default(),
        ars,
        frequency_threshold,
        gene_data: PHash::new(),
        prev_symbols: HashMap::new(),
        hgnc_mapping: PHash::new(),
        include,
        cfg_sets: {
            let mut v: Vec<(&'static str, String)> = Vec::new();
            if cfg.s("individual").is_none() {
                v.push(("individual", "all".into()));
            }
            for k in ["symbol", "check_existing", "failed", "af", "af_1kg", "af_gnomad"] {
                v.push((k, "1".into()));
            }
            v.push(("sift", "b".into()));
            v.push(("polyphen", "b".into()));
            v
        },
        state: Mutex::new(State::default()),
    };
    g.gene_data = g.read_gene_data(&file, &levels)?;
    for (sym, d) in g.gene_data.iter() {
        for x in d.xrefs.iter().flatten() {
            g.prev_symbols.insert(x.clone(), sym.to_string());
        }
    }
    let mut hm = PHash::new();
    for (sym, d) in g.gene_data.iter() {
        for x in d.hgnc.iter().flatten() {
            hm.insert(x.as_deref().unwrap_or(""), sym.to_string());
        }
    }
    g.hgnc_mapping = hm;
    Ok(Box::new(g))
}

impl G2P {
    fn log(&self, line: &str) {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(&self.log_file) {
            let _ = f.write_all(line.as_bytes());
        }
    }

    fn read_gene_data(&self, file: &str, levels: &[String]) -> Result<PHash<GeneData>, String> {
        if file.is_empty() || !std::path::Path::new(file).exists() {
            return Err(format!("ERROR: No file specified or could not read from file {file}\n"));
        }
        let bytes = std::fs::read(file).unwrap_or_default();
        let text = String::from_utf8_lossy(&bytes).into_owned();
        let first = text.split_inclusive('\n').next().unwrap_or("");
        let ftype = if first.contains("Model_Of_Inheritance") {
            "panelapp"
        } else if first.contains("allelic requirement") {
            "g2p"
        } else if file.ends_with("gz") {
            return Err("ERROR: G2P plugin can only read uncompressed data\n".into());
        } else {
            return Err("ERROR: Could not recognize input file format. Format must be one of panelapp, g2p or custom. Check website for details: https://www.ebi.ac.uk/gene2phenotype/g2p_vep_plugin\n".into());
        };
        let mut gd: PHash<GeneData> = PHash::new();
        if ftype == "panelapp" {
            let rows = parse_csv(&text, '\t');
            let mut headers: Vec<String> = Vec::new();
            for row in rows {
                if headers.is_empty() {
                    headers = row;
                    continue;
                }
                let mut tmp: HashMap<&str, Option<&str>> = HashMap::new();
                for (i, k) in headers.iter().enumerate() {
                    tmp.insert(k.as_str(), row.get(i).map(|s| s.as_str()));
                }
                let col = |k: &str| tmp.get(k).copied().flatten();
                let ens = if self.assembly == "GRCh37" { col("EnsemblId(GRch37)") } else { col("EnsemblId(GRch38)") };
                match ens.filter(|e| crate::perl::truthy(Some(e))) {
                    Some(ens) => {
                        for c in ["Gene Entity Symbol", "Gene Symbol"] {
                            if let Some(v) = col(c) {
                                push(&mut gd.entry_or(ens, GeneData::default).xrefs, v.to_string());
                                self.log(&format!("G2P_list\t{v}\tNot assigned\n"));
                            }
                        }
                        let moi = col("Model_Of_Inheritance").unwrap_or("");
                        let ars: Vec<&str> = if moi.contains("BOTH monoallelic and biallelic") {
                            vec!["monoallelic", "biallelic"]
                        } else if moi == "X-LINKED: hemizygous mutation in males, biallelic mutations in females" {
                            vec!["hemizygous"]
                        } else if moi == "X-LINKED: hemizygous mutation in males, monoallelic mutations in females may cause disease (may be less severe, later onset than males)" {
                            vec!["x-linked dominant"]
                        } else if moi.contains("MONOALLELIC") {
                            vec!["monoallelic"]
                        } else if moi.contains("BIALLELIC") {
                            vec!["biallelic"]
                        } else if moi.contains("MITOCHONDRIAL") {
                            vec!["mitochondrial"]
                        } else {
                            self.log(&format!("log\tno allelelic_requirement for {ens}\n"));
                            vec![]
                        };
                        for a in ars {
                            push(&mut gd.entry_or(ens, GeneData::default).ar, a.to_string());
                        }
                    }
                    None => self.log("log\tno ensembl gene id\n"),
                }
            }
        } else {
            let rows = parse_csv(&text, ',');
            let mut headers: Vec<String> = Vec::new();
            for row in rows {
                if headers.is_empty() {
                    headers = row.into_iter().map(|h| h.replace('"', "")).collect();
                    continue;
                }
                let mut tmp: HashMap<&str, Option<&str>> = HashMap::new();
                for (i, k) in headers.iter().enumerate() {
                    tmp.insert(k.as_str(), row.get(i).map(|s| s.as_str()));
                }
                let col = |k: &str| tmp.get(k).copied().flatten();
                let truthy = |k: &str| col(k).filter(|v| crate::perl::truthy(Some(v)));
                let Some(sym) = truthy("gene symbol") else {
                    return Err("ERROR: Gene symbol column not found\n".into());
                };
                let hgnc = col("hgnc id");
                self.log(&format!("G2P_list\t{sym}\t{}\n", hgnc.filter(|v| crate::perl::truthy(Some(v))).unwrap_or("Not assigned")));
                let cat = truthy("DDD category").or(truthy("confidence category")).or(col("confidence"));
                if !levels.iter().any(|l| Some(l.as_str()) == cat) {
                    continue;
                }
                let d = gd.entry_or(sym, GeneData::default);
                for k in ["prev symbols", "previous gene symbols"] {
                    if let Some(v) = col(k) {
                        for x in split_semi(v) {
                            push(&mut d.xrefs, x);
                        }
                    }
                }
                push(&mut d.xrefs, sym.to_string());
                push(&mut d.hgnc, hgnc.map(String::from));
                push(&mut d.confidence_category, cat.map(String::from));
                if let Some(v) = truthy("allelic requirement") {
                    push(&mut d.ar, v.to_string());
                }
                if let Some(v) = truthy("confidence value flag") {
                    push(&mut d.confidence_value, v.to_string());
                }
                if let Some(v) = truthy("variant consequence") {
                    for x in split_semi(v) {
                        push(&mut d.gencc, x);
                    }
                }
            }
        }
        Ok(gd)
    }

    /// gene_data($symbol): the gene, or the gene that lists it as a
    /// previous symbol
    fn gene_data(&self, sym: &str) -> Option<&GeneData> {
        match self.gene_data.get(sym) {
            Some(d) => Some(d),
            None => self.prev_symbols.get(sym).and_then(|p| self.gene_data.get(p)),
        }
    }

    fn write_gene_data(&self, gene_id: &str, d: &GeneData, hgnc: Option<&[Option<String>]>) {
        let ar = d.ar.as_deref().unwrap_or(&[]).join(",");
        let mut uniq: Vec<String> = key_order(d.xrefs.as_deref().unwrap_or(&[]));
        uniq.sort();
        let xrefs = uniq.into_iter().filter(|x| !x.starts_with("ENS")).collect::<Vec<_>>().join(",");
        let hgnc_id = hgnc.map(|h| format!("HGNC:{};", h.first().cloned().flatten().unwrap_or_default()));
        let conf = d.confidence_value.as_ref().map(|c| format!("Note:{}", c.first().cloned().unwrap_or_default()));
        let cat = d
            .confidence_category
            .as_ref()
            .map(|c| format!("G2P confidence category:{}", c.first().cloned().flatten().unwrap_or_default()));
        let f = "G2P_gene_data";
        let mut out = String::new();
        let mut line = |parts: &[&str]| {
            out.push_str(&format!("{f}\t{gene_id}\t{ar}\t{xrefs}"));
            for p in parts {
                out.push('\t');
                out.push_str(p);
            }
            out.push('\n');
        };
        match (&hgnc_id, &conf, &cat) {
            (Some(h), Some(c), Some(k)) => line(&[h, k, c]),
            (None, Some(c), Some(k)) => line(&[k, c]),
            _ => {}
        }
        if let (Some(h), Some(c)) = (&hgnc_id, &conf) {
            line(&[h, c]);
        }
        match (&hgnc_id, &conf, &cat) {
            (Some(h), None, Some(k)) => line(&[h, k]),
            (None, None, Some(k)) => line(&[k]),
            (None, None, None) => line(&[]),
            _ => {}
        }
        self.log(&out);
    }

    fn cache_name(vf: &crate::variant::Vf) -> String {
        let als = if vf.allele_string.is_empty() { vf.class_so_term() } else { vf.allele_string.clone() };
        format!("{}_{}_{}", vf.original_chr.as_deref().filter(|c| !c.is_empty()).unwrap_or(&vf.chr), vf.start, als)
    }

    fn gene_overlap(&self, st: &mut State, p: &Pctx, gene: &str) -> bool {
        let tr = p.transcript().unwrap();
        let mut pass = st.gene_cache.get(gene).copied().flatten();
        if pass.is_none() && !self.by_symbol {
            let hgnc_id = tr.cache.as_ref().and_then(|c| c.hgnc_id.as_deref()).and_then(|h| h.split(':').nth(1)).map(String::from);
            if let Some(hgnc_id) = hgnc_id {
                let want = crate::perl::num(&hgnc_id);
                for (id, sym) in self.hgnc_mapping.iter() {
                    if want == crate::perl::num(id) {
                        st.tmp_gene_symbol = Some(sym.clone());
                        if let Some(d) = self.gene_data(sym) {
                            if d.ar.as_ref().is_some_and(|a| !a.is_empty()) {
                                let arh = st.ar.entry(gene.to_string()).or_default();
                                for a in d.ar.iter().flatten() {
                                    arh.insert(a, ());
                                }
                                self.write_gene_data(gene, d, Some(d.hgnc.as_deref().unwrap_or(&[])).filter(|_| d.hgnc.is_some()));
                            }
                            self.log(&format!("G2P_in_vcf\t{gene}\n"));
                            pass = Some(true);
                            break;
                        }
                    }
                }
            }
            st.gene_cache.insert(gene.to_string(), pass);
        }
        if pass.is_none() && self.by_symbol {
            let sym = tr.symbol.clone();
            st.tmp_gene_symbol = sym.clone();
            pass = Some(false);
            for id in [sym.as_deref(), Some(gene)] {
                let Some(id) = id else { continue };
                if let Some(d) = self.gene_data(id) {
                    if d.ar.as_ref().is_some_and(|a| !a.is_empty()) {
                        let arh = st.ar.entry(gene.to_string()).or_default();
                        for a in d.ar.iter().flatten() {
                            arh.insert(a, ());
                        }
                        self.write_gene_data(gene, d, None);
                    }
                    self.log(&format!("G2P_in_vcf\t{gene}\n"));
                    pass = Some(true);
                    break;
                }
            }
            st.gene_cache.insert(gene.to_string(), pass);
        }
        if pass == Some(true) && !st.transcript_cache.contains(&tr.id) {
            if tr.canonical {
                self.log(&format!("G2P_transcript_data\t{gene}\t{}\tis_canonical\n", tr.id));
            }
            st.transcript_cache.insert(tr.id.clone());
        }
        st.gene_cache.get(gene).copied().flatten() == Some(true)
    }

    fn set_include_flag(&self, st: &mut State, p: &Pctx) -> Result<(), String> {
        let Some(src) = &self.include else { return Ok(()) };
        let vf = p.vf;
        let parse = |l: &str, _: &super::tabixdata::TabixFile| -> Option<IncludeRec> {
            let v = legacy_parse_vcf(l)?;
            let als = v.allele_string?;
            let (s, e, a) = minimise(v.start, v.end, &als);
            Some(IncludeRec { start: s, end: e, allele_string: a })
        };
        let alts = p.alt_alleles();
        let a_as = format!("{}/{}", vf.ref_allele(), alts.join("/"));
        for r in src.get_data(&vf.chr, vf.start - 1, vf.end, None, &parse)? {
            if !crate::colocated::matched_variant_alleles(&a_as, vf.start, vf.strand, &r.allele_string, r.start, 1).is_empty() {
                let name = Self::cache_name(vf);
                st.vf_cache.entry(name).or_default().include = true;
                break;
            }
        }
        Ok(())
    }

    /// consequence_filtering; its `||` reads the variant's cache entry
    /// (creating it) only when no term matched
    fn consequence_ok(&self, st: &mut State, p: &Pctx) -> bool {
        if p.terms().any(|t| self.types.contains(t)) {
            return true;
        }
        st.vf_cache.entry(Self::cache_name(p.vf)).or_default().include
    }

    fn gencc_match(&self, st: &State, p: &Pctx, kind: &str) -> bool {
        let Some(d) = st.tmp_gene_symbol.as_deref().and_then(|s| self.gene_data.get(s)) else { return false };
        for c in d.gencc.iter().flatten() {
            let list = gencc_terms(c, kind != "strict").unwrap_or_default();
            if p.terms().any(|t| list.contains(&t)) {
                return true;
            }
        }
        false
    }

    fn set_highest(st: &mut State, name: &str, f: f64) {
        match st.highest.get(name) {
            Some(&h) if h >= f => {}
            _ => {
                st.highest.insert(name.to_string(), f);
            }
        }
    }

    fn frequency_ok(&self, st: &mut State, p: &Pctx) -> bool {
        let name = Self::cache_name(p.vf);
        st.vf_cache_name = name.clone();
        if !st.vf_cache.contains_key(&name) {
            st.vf_cache.clear();
        }
        if let Some(pass) = st.vf_cache.get(&name).and_then(|c| c.pass) {
            return pass;
        }
        let pass = self.cache_frequency_ok(st, p, &name);
        st.vf_cache.entry(name).or_default().pass = Some(pass);
        pass
    }

    fn cache_frequency_ok(&self, st: &mut State, p: &Pctx, name: &str) -> bool {
        // the input's alt alleles (an array: it matches no allele) until a
        // known variant's matched alleles name one
        let mut allele: Option<String> = None;
        let mut dumped = false;
        let empty = vec![];
        for ex in p.vf.existing.as_ref().unwrap_or(&empty) {
            let freqs: Vec<&str> = AF_KEYS.iter().filter_map(|k| ex.get(k)).collect();
            if let Some(m) = ex.matched.as_ref().and_then(|m| m.first()) {
                allele = Some(m.b_allele.clone());
            }
            if freqs.is_empty() {
                continue;
            }
            let pairs = |f: &str| -> Vec<(String, Option<String>)> {
                f.split(',').filter(|x| !x.is_empty()).map(|x| {
                    let mut it = x.split(':');
                    (it.next().unwrap_or("").to_string(), it.next().map(String::from))
                }).collect()
            };
            let exceeds = freqs.iter().any(|f| {
                pairs(f).iter().any(|(a, fr)| Some(a.as_str()) == allele.as_deref() && fr.as_deref().is_some_and(|fr| crate::perl::num(fr) > self.frequency_threshold))
            });
            let include = st.vf_cache.get(name).is_some_and(|c| c.include);
            if exceeds && !include {
                return false;
            }
            // _dump_existing_vf_frequencies
            let mut out = Vec::new();
            let mut high = 0.0f64;
            for k in AF_KEYS {
                let Some(af) = ex.get(k) else { continue };
                for (a, f) in pairs(af) {
                    if Some(a.as_str()) == allele.as_deref() {
                        if let Some(f) = f {
                            out.push(format!("{k}={f}"));
                            let n = crate::perl::num(&f);
                            if n > high {
                                high = n;
                            }
                        }
                    }
                }
            }
            Self::set_highest(st, name, high);
            self.log(&format!("G2P_frequencies\t{name}\t{}\n", out.join(",")));
            self.dump_existing(name, Some(ex));
            dumped = true;
        }
        if !dumped {
            self.dump_existing(name, None);
        }
        true
    }

    fn dump_existing(&self, name: &str, ex: Option<&crate::colocated::Existing>) {
        let (clin, failed, ename, novel) = match ex {
            Some(e) => (
                e.get("clin_sig").filter(|v| crate::perl::truthy(Some(v))).unwrap_or("NA").to_string(),
                if e.truthy("failed") { "yes" } else { "no" },
                Some(e.variation_name()).filter(|v| crate::perl::truthy(Some(v))).unwrap_or("NA").to_string(),
                "no",
            ),
            None => ("NA".to_string(), "NA", "NA".to_string(), "yes"),
        };
        self.log(&format!("G2P_existing_vf_annotations\t{name}\tclin_sig={clin};existing_name={ename};failed={failed};novel={novel}\n"));
    }

    fn passing(&self, st: &mut State, threshold: Option<f64>, vars: &[String]) -> Vec<String> {
        let mut out = Vec::new();
        for v in vars {
            let h = st.highest.get(v).copied();
            // the include flag is read (creating the entry) last
            if h.is_none() || threshold.is_some_and(|t| h.unwrap() <= t) || st.vf_cache.entry(v.clone()).or_default().include {
                out.push(v.clone());
            }
        }
        out
    }

    fn rule(&self, ar: &str) -> Option<&ArRule> {
        self.ars.iter().find(|(n, _)| *n == ar).map(|(_, r)| r)
    }

    /// zyg2var_filtered_by_allelic_requirement_rule: zygosity -> passing
    /// variants, in the rule hash's key order
    fn filtered_zyg2var(
        &self,
        st: &mut State,
        ar: &str,
        zyg2var: impl Fn(&str) -> Vec<String>,
    ) -> Option<Vec<(String, Vec<String>)>> {
        let rule = self.rule(ar).cloned();
        let threshold = rule.as_ref().map(|r| r.af_num);
        let mut res = Vec::new();
        if let Some(r) = rule {
            for (zyg, count) in rule_order(&r) {
                let all = zyg2var(zyg);
                let vars = self.passing(st, threshold, &all);
                if vars.len() >= count {
                    res.push((zyg.to_string(), vars));
                }
            }
        }
        if res.is_empty() {
            None
        } else {
            Some(res)
        }
    }

    fn run_inner(&self, p: &Pctx, line: &Hash) -> Result<Vec<(String, V)>, String> {
        let zyg = match line.get("ZYG") {
            Some(V::S(s)) if crate::perl::truthy(Some(s)) => s.clone(),
            Some(V::L(l)) if !l.is_empty() => l.join(","),
            _ => return Ok(vec![]),
        };
        let Some(tr) = p.transcript() else { return Ok(vec![]) };
        if self.only_mane && !(tr.mane_select || tr.mane_plus_clinical) {
            return Ok(vec![]);
        }
        // get_gene_stable_id: GFF/GTF transcripts carry no gene object
        if tr.cache.is_none() {
            return Err("Can't call method \"stable_id\" on an undefined value".into());
        }
        let gene = tr.gene_id.clone().unwrap_or_default();
        let mut st = self.state.lock().unwrap();
        let st = &mut *st;
        if !self.gene_overlap(st, p, &gene) {
            return Ok(vec![]);
        }
        self.set_include_flag(st, p)?;
        if !self.consequence_ok(st, p) {
            return Ok(vec![]);
        }
        if !self.frequency_ok(st, p) {
            return Ok(vec![]);
        }
        let mut vcm = "NA".to_string();
        if let Some(k) = &self.filter_cm {
            if !self.gencc_match(st, p, k) {
                return Ok(vec![]);
            }
            vcm = "yes".into();
        }
        let mut results: Vec<(String, V)> = Vec::new();
        if let Some(k) = &self.flag_cm {
            let m = self.gencc_match(st, p, k);
            if m {
                results.push(("G2P_variant_consequence_match".into(), V::S("yes".into())));
            }
            vcm = if m { "yes" } else { "no" }.into();
        }
        self.dump_vf_annotations(st, p, &vcm);
        let name = st.vf_cache_name.clone();
        let ind = p.vf.individual.clone().unwrap_or_default();
        self.log(&format!("G2P_individual_annotations\t{gene}\t{}\t{name}\t{zyg}\t{ind}\n", tr.id));
        // is_g2p_complete
        st.per_individual
            .entry(ind.clone())
            .or_default()
            .entry(tr.id.clone())
            .or_default()
            .entry(zyg.clone())
            .or_default()
            .insert(&name, ());
        let ars: Vec<String> = st.ar.get(&gene).map(|h| h.keys().into_iter().map(String::from).collect()).unwrap_or_default();
        let mut complete = Vec::new();
        for ar in &ars {
            let z2v: HashMap<String, Vec<String>> = st.per_individual[&ind][&tr.id]
                .iter()
                .map(|(z, h)| (z.clone(), h.keys().into_iter().map(String::from).collect()))
                .collect();
            if let Some(f) = self.filtered_zyg2var(st, ar, |z| z2v.get(z).cloned().unwrap_or_default()) {
                let parts: Vec<String> = f.iter().map(|(z, vs)| vs.iter().map(|v| format!("{z}:{v}")).collect::<Vec<_>>().join("&")).collect();
                complete.push(format!("{ar}={}", parts.join(",")));
            }
        }
        // is_valid_g2p_variant
        let mut flag = Vec::new();
        for ar in &ars {
            let threshold = self.rule(ar).map(|r| r.af_num);
            if !self.passing(st, threshold, std::slice::from_ref(&name)).is_empty() {
                flag.push(format!("{ar}={zyg}"));
            }
        }
        if !complete.is_empty() {
            results.push(("G2P_complete".into(), V::S(complete.join("\\|"))));
        }
        if !flag.is_empty() {
            results.push(("G2P_flag".into(), V::S(flag.join(","))));
        }
        Ok(results)
    }

    fn dump_vf_annotations(&self, st: &State, p: &Pctx, vcm: &str) {
        let tr = p.transcript().unwrap();
        let vf = p.vf;
        let cons: Vec<&str> = p.oc_terms();
        let name = &st.vf_cache_name;
        let mut als = vf.allele_string.split('/');
        let r = als.next().unwrap_or("");
        let a = als.next().unwrap_or("");
        let include = st.vf_cache.get(name).is_some_and(|c| c.include);
        let refseq = tr.cache.as_ref().and_then(|c| c.refseq.clone()).filter(|v| crate::perl::truthy(Some(v))).unwrap_or("NA".into());
        let hgvs_t = p.hgvs_transcript().map(String::from).filter(|v| crate::perl::truthy(Some(v))).unwrap_or("NA".into());
        let hgvs_p = p.hgvs_protein_call(false).filter(|v| crate::perl::truthy(Some(v))).unwrap_or("NA".into());
        let pred = |a: &str| super::predict::prediction(p, a);
        let (pph_pred, pph_score) = match pred("polyphen_humvar") {
            Some((pr, s)) => (pr, crate::perl::fmt_num(s)),
            None => ("NA".into(), "NA".into()),
        };
        let (sift_pred, sift_score) = match pred("sift") {
            Some((pr, s)) => (pr, crate::perl::fmt_num(s)),
            None => ("NA".into(), "NA".into()),
        };
        let data = [
            ("consequence_types", cons.join(",")),
            ("hgvs_p", hgvs_p),
            ("hgvs_t", hgvs_t),
            ("is_on_variant_include_list", if include { "1" } else { "0" }.to_string()),
            ("polyphen_prediction", pph_pred),
            ("polyphen_score", pph_score),
            ("refseq", refseq),
            ("sift_prediction", sift_pred),
            ("sift_score", sift_score),
            ("transcript_stable_id", tr.id.clone()),
            ("variant_consequence_match", vcm.to_string()),
            ("vf_location", format!("{}:{}-{} {r}/{a}", vf.chr, vf.start, vf.end)),
            ("vf_name", vf.variation_name.clone().unwrap_or_default()),
        ];
        let d = data.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(";");
        let mut out = format!("G2P_tva_annotations\t{name}\t{}\t{d}\n", tr.id);
        if include {
            out.push_str(&format!("is_on_variant_include_list\t{name}\n"));
        }
        self.log(&out);
    }
}

/// keys %{$rules}: the zygosities of {HET => n, HOM => 1}
fn rule_order(r: &ArRule) -> Vec<(&'static str, usize)> {
    let order = key_order(&["HET", "HOM"]);
    order.iter().map(|z| if z == "HET" { ("HET", r.het) } else { ("HOM", r.hom) }).collect()
}

impl Plugin for G2P {
    fn name(&self) -> &str {
        "G2P"
    }
    fn needs(&self) -> super::Needs {
        super::Needs { hgvs: true }
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h = vec![
            ("G2P_flag".to_string(), "Flags zygosity of valid variants for a G2P gene".to_string()),
            ("G2P_complete".to_string(), "Indicates this variant completes the allelic requirements for a G2P gene".to_string()),
            ("G2P_gene_req".to_string(), "MONO or BI depending on the context in which this gene has been explored".to_string()),
        ];
        if self.flag_cm.as_deref().is_some_and(|v| crate::perl::truthy(Some(v))) {
            h.push((
                "G2P_variant_consequence_match".to_string(),
                "Indicates this variant matches G2P gene-disease variant consequence (GenCC term)".to_string(),
            ));
        }
        h
    }
    fn sequential(&self) -> bool {
        true
    }
    fn config_set(&self) -> Vec<(&'static str, String)> {
        self.cfg_sets.clone()
    }
    fn run(&self, p: &Pctx, line: &Hash) -> Out {
        match self.run_inner(p, line) {
            Ok(f) => Out::Fields(f),
            Err(e) => Out::Die(e),
        }
    }
    fn finish(&self) -> Result<(), String> {
        let mut st = self.state.lock().unwrap();
        let st = &mut *st;
        let summary = self.parse_log_files(st);
        let (html, txt) = self.html_and_txt_data(st, &summary);
        self.write_html(&summary, &html)?;
        self.write_txt(&summary, &txt)?;
        Ok(())
    }
}

/// What parse_log_files collects.
#[derive(Default)]
struct Summary {
    frequency_data: HashMap<String, PHash<()>>,
    vf_annotation: HashMap<String, String>,
    tva_annotation: HashMap<String, HashMap<String, String>>,
    canonical: HashSet<String>,
    /// individual -> gene -> ar -> transcript -> [(zygosity, variants)]
    results: PHash<PHash<PHash<PHash<Vec<(String, Vec<String>)>>>>>,
    gene2ar: HashMap<String, PHash<()>>,
    gene_xrefs: HashMap<String, String>,
    in_vcf: PHash<()>,
    complete_genes: PHash<()>,
    g2p_list: PHash<()>,
    population_names: PHash<()>,
}

/// Perl's split /\t/: trailing empty fields go.
fn split_tab(l: &str) -> Vec<&str> {
    let mut v: Vec<&str> = l.split('\t').collect();
    while v.last().is_some_and(|x| x.is_empty()) {
        v.pop();
    }
    v
}

type HtmlRow = (Vec<(Option<String>, Option<String>)>, bool);

struct TxtEntry {
    is_canonical: bool,
    req: String,
    variants: Vec<String>,
}

impl G2P {
    fn parse_log_files(&self, st: &mut State) -> Summary {
        let mut s = Summary::default();
        // individual -> gene -> transcript -> zygosity -> variants
        let mut ind_data: PHash<PHash<PHash<PHash<PHash<()>>>>> = PHash::new();
        let mut files: Vec<String> = std::fs::read_dir(&self.log_dir)
            .map(|rd| rd.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).filter(|n| !n.starts_with('.')).collect())
            .unwrap_or_default();
        files.sort();
        for f in files {
            let text = std::fs::read_to_string(format!("{}/{f}", self.log_dir)).unwrap_or_default();
            for l in text.lines() {
                if l.starts_with("log") {
                    continue;
                }
                let c = split_tab(l);
                let g = |i: usize| c.get(i).copied();
                if l.starts_with("G2P_list") {
                    s.g2p_list.insert(g(1).unwrap_or(""), ());
                } else if l.starts_with("G2P_individual_annotations") {
                    let (gene, tr, name, zyg, ind) = (g(1).unwrap_or(""), g(2).unwrap_or(""), g(3).unwrap_or(""), g(4).unwrap_or(""), g(5).unwrap_or(""));
                    ind_data
                        .entry_or(ind, PHash::new)
                        .entry_or(gene, PHash::new)
                        .entry_or(tr, PHash::new)
                        .entry_or(zyg, PHash::new)
                        .insert(name, ());
                } else if l.starts_with("G2P_frequencies") {
                    let (name, freqs) = (g(1).unwrap_or(""), g(2));
                    s.frequency_data.entry(name.to_string()).or_default().insert(freqs.unwrap_or(""), ());
                    let mut high = 0.0f64;
                    for fa in freqs.unwrap_or("").split(',').filter(|x| !x.is_empty()) {
                        let mut parts: Vec<&str> = fa.split('=').collect();
                        while parts.last().is_some_and(|x| x.is_empty()) {
                            parts.pop();
                        }
                        s.population_names.insert(parts.first().copied().unwrap_or(""), ());
                        let f = crate::perl::num(parts.last().copied().unwrap_or(""));
                        if f > high {
                            high = f;
                        }
                    }
                    Self::set_highest(st, name, high);
                } else if l.starts_with("G2P_tva_annotations") {
                    s.tva_annotation.entry(g(1).unwrap_or("").to_string()).or_default().insert(g(2).unwrap_or("").to_string(), g(3).unwrap_or("").to_string());
                } else if l.starts_with("G2P_existing_vf_annotations") {
                    s.vf_annotation.insert(g(1).unwrap_or("").to_string(), g(2).unwrap_or("").to_string());
                } else if l.starts_with("G2P_gene_data") {
                    let (gene, ars, xrefs, hgnc, con) = (g(1).unwrap_or(""), g(2).unwrap_or(""), g(3).unwrap_or(""), g(4), g(5));
                    let h = s.gene2ar.entry(gene.to_string()).or_default();
                    for a in ars.split(',').filter(|x| !x.is_empty()) {
                        h.insert(a, ());
                    }
                    if let (Some(hg), false) = (hgnc, self.by_symbol) {
                        let x = match con {
                            Some(c) => format!("{xrefs} {hg}  {c}"),
                            None => format!("{xrefs} {hg} "),
                        };
                        s.gene_xrefs.insert(gene.to_string(), x);
                    }
                    if hgnc.is_none() && self.by_symbol {
                        let x = match con {
                            Some(c) => format!("{xrefs} {c}"),
                            None => xrefs.to_string(),
                        };
                        s.gene_xrefs.insert(gene.to_string(), x);
                    }
                } else if l.starts_with("G2P_in_vcf") {
                    s.in_vcf.insert(g(1).unwrap_or(""), ());
                } else if l.starts_with("G2P_transcript_data") {
                    s.canonical.insert(g(2).unwrap_or("").to_string());
                } else if l.starts_with("is_on_variant_include_list") {
                    st.vf_cache.entry(g(1).unwrap_or("").to_string()).or_default().include = true;
                }
            }
        }
        // get_results_by_individual
        for (ind, genes) in ind_data.iter() {
            for (gene, trs) in genes.iter() {
                for (tr, zygs) in trs.iter() {
                    let ars: Vec<String> = s.gene2ar.get(gene).map(|h| h.keys().into_iter().map(String::from).collect()).unwrap_or_default();
                    for ar in ars {
                        let z2v: HashMap<String, Vec<String>> =
                            zygs.iter().map(|(z, h)| (z.to_string(), h.keys().into_iter().map(String::from).collect())).collect();
                        if let Some(f) = self.filtered_zyg2var(st, &ar, |z| z2v.get(z).cloned().unwrap_or_default()) {
                            s.results.entry_or(ind, PHash::new).entry_or(gene, PHash::new).entry_or(&ar, PHash::new).insert(tr, f);
                        }
                    }
                }
            }
        }
        for (_, genes) in s.results.iter() {
            for (gene, _) in genes.iter() {
                s.complete_genes.insert(gene, ());
            }
        }
        s
    }

    #[allow(clippy::type_complexity)]
    fn html_and_txt_data(
        &self,
        st: &mut State,
        s: &Summary,
    ) -> (PHash<PHash<PHash<PHash<Vec<HtmlRow>>>>>, PHash<PHash<PHash<PHash<TxtEntry>>>>) {
        let mut pops: Vec<String> = s.population_names.keys().into_iter().map(String::from).collect();
        pops.sort();
        let mut html: PHash<PHash<PHash<PHash<Vec<HtmlRow>>>>> = PHash::new();
        let mut txt: PHash<PHash<PHash<PHash<TxtEntry>>>> = PHash::new();
        let color = |p: &str| -> Option<String> {
            Some(
                match p {
                    "probably damaging" | "deleterious" => "danger",
                    "possibly damaging" | "unknown" => "warning",
                    "benign" | "tolerated" => "success",
                    _ => return None,
                }
                .to_string(),
            )
        };
        let mut inds: Vec<&str> = s.results.keys();
        inds.sort();
        for ind in inds {
            let genes = s.results.get(ind).unwrap();
            for (gene, ars) in genes.iter() {
                let req = s.gene2ar.get(gene).map(|h| h.keys().join(",")).unwrap_or_default();
                for (ar, trs) in ars.iter() {
                    for (tr, z2v) in trs.iter() {
                        for (zyg, names) in z2v {
                            for vf_name in names {
                                let tva = s.tva_annotation.get(vf_name).and_then(|m| m.get(tr)).cloned().unwrap_or_default();
                                let vfd = s.vf_annotation.get(vf_name);
                                if vfd.is_none() {
                                    eprintln!("No vf_data for: {vf_name}");
                                }
                                let joined = match vfd {
                                    Some(v) => format!("{tva};{v}"),
                                    None => tva,
                                };
                                let mut hm: HashMap<String, String> = HashMap::new();
                                for pair in crate::perl::split_drop_trailing(&joined, ';') {
                                    let (k, v) = match pair.split_once('=') {
                                        Some((k, v)) => (k.to_string(), v.to_string()),
                                        None => (pair.to_string(), String::new()),
                                    };
                                    hm.insert(k, v);
                                }
                                let get = |k: &str| hm.get(k).cloned();
                                let vf_location = get("vf_location").unwrap_or_default();
                                let mut existing = get("existing_name");
                                let url = if self.assembly == "GRCh37" { "https://grch37.ensembl.org" } else { "https://ensembl.org" };
                                if let Some(e) = existing.clone().filter(|e| e != "NA") {
                                    existing = Some(format!("<a href=\"{url}/Homo_sapiens/Variation/Explore?v={e}\">{e}</a>"));
                                }
                                let include = get("is_on_variant_include_list").is_some_and(|v| crate::perl::truthy(Some(&v)));
                                let score = |k: &str| get(k).filter(|v| crate::perl::truthy(Some(v))).unwrap_or("0.0".into());
                                let (sift_score, sift_pred) = (score("sift_score"), get("sift_prediction").unwrap_or_default());
                                let (mut sift, mut sift_class) = ("NA".to_string(), Some(String::new()));
                                if sift_pred != "NA" {
                                    sift = format!("{sift_pred}({sift_score})");
                                    sift_class = color(&sift_pred);
                                }
                                let (pph_score, pph_pred) = (score("polyphen_score"), get("polyphen_prediction").unwrap_or_default());
                                let (mut pph, mut pph_class) = ("NA".to_string(), Some(String::new()));
                                if pph_pred != "NA" {
                                    pph = format!("{pph_pred}({pph_score})");
                                    pph_class = color(&pph_pred);
                                }
                                let freqs = s.frequency_data.get(vf_name).map(|h| h.keys().join(",")).filter(|f| !f.is_empty()).unwrap_or("NA".into());
                                let mut fh: HashMap<String, String> = HashMap::new();
                                if freqs != "NA" {
                                    let parts: Vec<&str> = regex::Regex::new("[,=]").unwrap().split(&freqs).collect();
                                    let mut parts = parts;
                                    while parts.last().is_some_and(|x| x.is_empty()) {
                                        parts.pop();
                                    }
                                    for kv in parts.chunks(2) {
                                        fh.insert(kv[0].to_string(), kv.get(1).copied().unwrap_or("").to_string());
                                    }
                                }
                                let mut cells_f = Vec::new();
                                let mut txt_f = Vec::new();
                                for pop in &pops {
                                    let f = fh.get(pop).filter(|v| crate::perl::truthy(Some(v))).cloned().unwrap_or_default();
                                    if !f.is_empty() {
                                        txt_f.push(format!("{pop}={f}"));
                                    }
                                    cells_f.push((Some(f), None));
                                }
                                let is_canonical = s.canonical.contains(tr);
                                let mut it = vf_location.split_whitespace();
                                let location = it.next().unwrap_or("").replacen('-', ":", 1);
                                let alleles = it.next().unwrap_or("").replacen('/', ":", 1);
                                let shown = if include { format!("{vf_name}*") } else { vf_name.clone() };
                                let consequence_types = get("consequence_types");
                                let vcm = get("variant_consequence_match");
                                let mut row: Vec<(Option<String>, Option<String>)> = vec![
                                    (Some(vf_location.clone()), None),
                                    (Some(shown), None),
                                    (existing, None),
                                    (Some(zyg.clone()), None),
                                    (Some(req.clone()), None),
                                    (consequence_types.clone(), None),
                                    (vcm.clone(), None),
                                    (get("clin_sig"), None),
                                    (Some(sift.clone()), sift_class),
                                    (Some(pph.clone()), pph_class),
                                    (get("novel"), None),
                                    (get("failed"), None),
                                ];
                                row.extend(cells_f);
                                row.push((get("hgvs_t"), None));
                                row.push((get("hgvs_p"), None));
                                row.push((get("refseq"), None));
                                html.entry_or(ind, PHash::new)
                                    .entry_or(gene, PHash::new)
                                    .entry_or(ar, PHash::new)
                                    .entry_or(tr, Vec::new)
                                    .push((row, is_canonical));
                                let mut tv = format!(
                                    "{location}:{alleles}:{zyg}:{}:SIFT={sift}:PolyPhen={pph}",
                                    consequence_types.unwrap_or_default()
                                );
                                if vcm.as_deref() != Some("NA") {
                                    tv.push_str(&format!(":G2P_variant_consequence_match={}", vcm.unwrap_or_default()));
                                }
                                if !txt_f.is_empty() {
                                    tv.push(':');
                                    tv.push_str(&txt_f.join(","));
                                }
                                let e = txt.entry_or(ind, PHash::new).entry_or(gene, PHash::new).entry_or(ar, PHash::new).entry_or(tr, || TxtEntry {
                                    is_canonical,
                                    req: req.clone(),
                                    variants: vec![],
                                });
                                e.is_canonical = is_canonical;
                                e.req = req.clone();
                                e.variants.push(tv);
                            }
                        }
                    }
                }
            }
        }
        let _ = st;
        (html, txt)
    }

    fn gene_title(s: &Summary, gene: &str) -> String {
        match s.gene_xrefs.get(gene) {
            Some(x) => format!("{gene}({x})"),
            None => gene.to_string(),
        }
    }

    fn write_txt(&self, s: &Summary, txt: &PHash<PHash<PHash<PHash<TxtEntry>>>>) -> Result<(), String> {
        let mut out = String::new();
        let mut inds = txt.keys();
        inds.sort();
        for ind in inds {
            for (gene, ars) in txt.get(ind).unwrap().iter() {
                let title = Self::gene_title(s, gene);
                for (ar, trs) in ars.iter() {
                    for (tr, e) in trs.iter() {
                        let tag = if e.is_canonical { "is_canonical" } else { "not_canonical" };
                        out.push_str(&format!("{ind}\t{title}\t{tr}\t{tag}\tOBS={ar}\tREQ={}\t{}\n", e.req, e.variants.join(";")));
                    }
                }
            }
        }
        // FileHandle->new(..., 'w') failing leaves an undef handle: the
        // prints go nowhere
        let _ = std::fs::write(&self.txt_report, out);
        Ok(())
    }

    fn write_html(&self, s: &Summary, html: &PHash<PHash<PHash<PHash<Vec<HtmlRow>>>>>) -> Result<(), String> {
        let mut o = String::new();
        let mut pops: Vec<&str> = s.population_names.keys();
        pops.sort();
        let freq_header: Vec<String> = pops
            .iter()
            .map(|p| {
                let text = population_description(p).unwrap_or("No description");
                format!("<a style=\"cursor: pointer\" data-placement=\"top\" data-toggle=\"tooltip\" data-container=\"body\" title=\"{text}\">{p}</a>")
            })
            .collect();
        let mut header: Vec<String> = [
            "Variant location and alleles (REF/ALT)",
            "Variant name (* indicates that variant is on variant include list)",
            "Existing name",
            "Zygosity",
            "All allelic requirements from G2P DB",
            "Consequence types",
            "G2P variant consequence match",
            "ClinVar annotation",
            "SIFT",
            "PolyPhen",
            "Novel variant",
            "Has been failed by Ensembl",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        header.extend(freq_header);
        header.extend(["HGVS transcript", "HGVS protein", "RefSeq IDs"].iter().map(|s| s.to_string()));
        o.push_str(STATS_HTML_HEAD);
        o.push_str("<div class='main_content container'>");
        o.push_str("<h1>G2P report</h1>");
        o.push_str("<p>Input and output files:</p>");
        o.push_str("<dl class='dl-horizontal'>");
        o.push_str(&format!("<dt>G2P list</dt><dd>{}</dd>", self.file));
        o.push_str(&format!("<dt>Log directory</dt><dd>{}</dd>", self.log_dir));
        o.push_str(&format!("<dt>HTML report</dt><dd>{}</dd>", self.html_report));
        o.push_str(&format!("<dt>TXT report</dt><dd>{}</dd>", self.txt_report));
        o.push_str("</dl>");
        o.push_str("<p>Counts:</p>");
        o.push_str("<dl class='dl-horizontal text-overflow'>");
        o.push_str(&format!("<dt>{}</dt><dd>G2P genes</dd>", s.g2p_list.len()));
        o.push_str(&format!("<dt>{}</dt><dd>G2P genes in input VCF file</dd>", s.in_vcf.len()));
        o.push_str(&format!("<dt>{}</dt><dd>G2P complete genes in input VCF file</dd>", s.complete_genes.len()));
        o.push_str("</dl>");
        o.push_str("<h1>Summary of G2P complete genes per individual</h1>");
        o.push_str("<p>G2P complete gene: A sufficient number of variant hits for the observed allelic requirement in at least one of the gene's transcripts. Variants are filtered by frequency.</p>");
        if !self.by_symbol {
            o.push_str("<p>G2P gene was filtered using HGNC_id</p>");
        }
        o.push_str("<p>Frequency thresholds and number of required variant hits for each allelic requirement:</p>");
        o.push_str("<table class='table table-bordered'>");
        o.push_str("<thead>");
        o.push_str("<tr><th>Allelic requirement</th><th>Frequency threshold for filtering</th><th>Variant counts by zygosity</th></tr>");
        o.push_str("</thead>");
        o.push_str("<tbody>");
        let mut ars = self.ars.clone();
        ars.sort_by(|a, b| a.0.cmp(b.0));
        for (ar, r) in &ars {
            let rule = rule_order(r).iter().map(|(z, n)| format!("{z} >= {n}")).collect::<Vec<_>>().join(" OR ");
            o.push_str(&format!("<tr><td>{ar}</td><td>{}</td><td>{rule}</td></tr>", r.af));
        }
        o.push_str("</tbody>");
        o.push_str("</table>");
        if !self.only_mane {
            o.push_str("<form>\n<div class=\"checkbox\">\n  <label>\n    <input class=\"target\" type=\"checkbox\"> Show only canonical transcript\n  </label>\n</div>\n</form>\n");
        }
        let mut inds = html.keys();
        inds.sort();
        for ind in &inds {
            for (gene, ars) in html.get(ind).unwrap().iter() {
                let title = Self::gene_title(s, gene);
                for (ar, trs) in ars.iter() {
                    o.push_str("<ul>\n");
                    for (tr, _) in trs.iter() {
                        let class = if s.canonical.contains(tr) { "is_canonical" } else { "not_canonical" };
                        o.push_str(&format!(
                            "<li><a class=\"{class}\" href=\"#{ind}_{title}_{ar}_{tr}\">{ind} &gt; {title} &gt; {ar} &gt; {tr}</a> </li>\n"
                        ));
                    }
                    o.push_str("</ul>\n");
                }
            }
        }
        for ind in &inds {
            for (gene, ars) in html.get(ind).unwrap().iter() {
                let title = Self::gene_title(s, gene);
                for (ar, trs) in ars.iter() {
                    for (tr, rows) in trs.iter() {
                        let class = if s.canonical.contains(tr) { "is_canonical" } else { "not_canonical" };
                        o.push_str(&format!("<div class=\"{class}\">"));
                        let name = format!("{ind}_{title}_{ar}_{tr}");
                        let t = format!("{ind} &gt; {title} &gt; {ar} &gt; {tr}");
                        o.push_str(&format!("<h3><a name=\"{name}\"></a>{t} <a title=\"Back to Top\" data-toggle=\"tooltip\" href='#top'><span class=\"glyphicon glyphicon-arrow-up\" aria-hidden=\"true\"></span></a></h3>\n"));
                        o.push_str("<div class=\"table-responsive\" style=\"width:100%\">\n");
                        o.push_str("<TABLE  class=\"table table-bordered table-condensed\" style=\"margin-left: 2em\">");
                        o.push_str("<thead>\n");
                        o.push_str(&format!("<tr>{}</tr>\n", header.iter().map(|h| format!("<th>{h}</th>")).collect::<String>()));
                        o.push_str("</thead>\n");
                        o.push_str("<tbody>\n");
                        for (row, _) in rows {
                            let tds: String = row
                                .iter()
                                .map(|(v, c)| match c.as_deref().filter(|c| !c.is_empty()) {
                                    Some(c) => format!("<td class=\"{c}\">{}</td>", v.clone().unwrap_or_default()),
                                    None => match v {
                                        Some(v) => format!("<td>{v}</td>"),
                                        None => "<td>NA</td>".to_string(),
                                    },
                                })
                                .collect();
                            o.push_str(&format!("<tr>{tds}</tr>\n"));
                        }
                        o.push_str("</tbody>\n");
                        o.push_str("</TABLE>\n");
                        o.push_str("</div>\n");
                        o.push_str("</div>\n");
                    }
                }
            }
        }
        o.push_str(STATS_HTML_TAIL);
        let _ = std::fs::write(&self.html_report, o);
        Ok(())
    }
}

const STATS_HTML_HEAD: &str = r#"<html>
<head>
  <title>VEP summary</title>
  <link rel="stylesheet" href="https://maxcdn.bootstrapcdn.com/bootstrap/3.3.7/css/bootstrap.min.css" integrity="sha384-BVYiiSIFeK1dGmJRAkycuHAHRg32OmUcww7on3RYdg4Va+PmSTsz/K68vbdEjh4u" crossorigin="anonymous">
  <style>
    a.inactive {
      color: grey;
      pointer-events:none;
    }
  </style>
</head>
<body>
"#;

const STATS_HTML_TAIL: &str = r#"
</div>
  <script src="https://ajax.googleapis.com/ajax/libs/jquery/1.12.4/jquery.min.js"></script>
  <script src="https://maxcdn.bootstrapcdn.com/bootstrap/3.3.7/js/bootstrap.min.js"></script>
  <script type="text/javascript" src="https://www.google.com/jsapi"></script>
  <script>
    $( "input[type=checkbox]" ).on( "click", function(){
      if ($('.target').is(':checked')) {
        $( "div.not_canonical" ).hide();
        $("a.not_canonical").addClass("inactive");
      } else {
        $( "div.not_canonical" ).show();
        $("a.not_canonical").removeClass("inactive");
      }
    } );
  $(document).ready(function(){
    $('[data-toggle="tooltip"]').tooltip(); 
  });
  </script>

</body>
</html>
"#;
