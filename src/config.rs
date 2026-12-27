//! Port of Bio::EnsEMBL::VEP::Config: command-line parsing with
//! Getopt::Long semantics, config files, VEP_* environment variables,
//! option sets, validation and the reconstructed "full command".

use std::collections::{BTreeMap, HashMap};

/// A parameter value: Perl scalar or array ref.
#[derive(Clone, Debug, PartialEq)]
pub enum PVal {
    S(String),
    L(Vec<String>),
}

impl PVal {
    pub fn truthy(&self) -> bool {
        match self {
            PVal::S(s) => !s.is_empty() && s != "0",
            PVal::L(l) => !l.is_empty(),
        }
    }
}

/// VEP_PARAMS from Config.pm, followed by vep-rs extensions.
const PARAM_SPEC: &str = "help config=s input_file|i=s input_data|id=s format=s output_format=s delimiter=s \
no_check_variants_order species|s=s registry=s host=s port=s user|u=s password|pass=s db_version=i assembly|a=s \
grch37 genomes refseq merged all_refseq gencode_basic gencode_primary is_multispecies=i transcript_filter=s@ \
exclude_predicted minimal most_severe summary pick pick_allele per_gene pick_allele_gene flag_pick flag_pick_allele \
flag_pick_allele_gene flag_gencode_primary pick_order=s buffer_size=i failed=i gp chr=s check_ref lookup_ref \
check_existing check_svs no_check_alleles exclude_null_alleles check_frequency af af_1kg af_gnomade af_gnomad \
af_gnomadg old_maf max_af pubmed freq_filter=s freq_freq=f freq_gt_lt=s freq_pop=s filter_common allow_non_variant \
process_ref_homs individual=s individual_zyg=s phased fork=i dont_skip nearest=s distance=s clin_sig_allele=i \
clinvar_somatic_classification overlaps max_sv_size=i remove_hgvsp_version verbose|v quiet|q no_progress everything|e \
output_file|o=s@ compress_output=s no_headers stats_file|sf=s stats_text stats_html no_stats warning_file=s \
skipped_variants_file=s force_overwrite|force terms|t=s coding_only canonical mane mane_select tsl appris ccds \
xref_refseq uniprot protein biotype hgnc symbol transcript_version gene_version gene_phenotype mirna spdi ga4gh_vrs \
hgvs hgvsg hgvsg_use_accession hgvsp_use_prediction shift_hgvs=i ambiguous_hgvs sift=s polyphen=s humdiv condel=s \
variant_class regulatory cell_type=s convert=s no_intergenic vcf solr json tab vcf_info_field=s keep_csq keep_ann lrg \
fields=s domains numbers total_length allele_number show_ref_allele no_escape ambiguity var_synonyms shift_3prime=i \
shift_genomic=i shift_length uploaded_allele database cache:s cache_version=i show_cache_info dir=s dir_cache=s \
full_cache_dir=s dir_plugins=s offline fasta|fa=s fasta_dir=s no_fasta sereal synonyms=s bam=s use_transcript_ref \
use_given_ref custom=s@ tmpdir=s gff=s gtf=s bigwig=s phyloP=s@ phastCons=s@ ucsc_assembly=s ucsc_data_root=s \
custom_multi_allelic plugin=s@ safe debug \
gff_vep_compat vep_compat threads=i version no_update_check is_vr vcf_string";

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Flag,
    Str,
    Int,
    Float,
    OptStr,
}

#[derive(Clone, Debug)]
struct Spec {
    name: String,
    aliases: Vec<String>,
    kind: Kind,
    multi: bool,
}

fn specs() -> Vec<Spec> {
    specs_from(PARAM_SPEC)
}

fn specs_from(spec: &str) -> Vec<Spec> {
    spec.split_whitespace()
        .map(|s| {
            let (names, kind, multi) = if let Some((n, t)) = s.split_once('=') {
                let multi = t.ends_with('@');
                let t = t.trim_end_matches('@');
                let k = match t {
                    "s" => Kind::Str,
                    "i" => Kind::Int,
                    "f" => Kind::Float,
                    _ => Kind::Str,
                };
                (n, k, multi)
            } else if let Some((n, _)) = s.split_once(':') {
                (n, Kind::OptStr, false)
            } else {
                (s, Kind::Flag, false)
            };
            let mut parts = names.split('|').map(|x| x.to_string());
            let name = parts.next().unwrap();
            Spec { name, aliases: parts.collect(), kind, multi }
        })
        .collect()
}

pub const LIST_FLAGS: &[&str] = &["individual", "individual_zyg", "cell_type", "pick_order", "fields", "chr", "distance", "dont_export"];
pub const ALLOW_MULTIPLE: &[&str] = &["plugin", "custom", "phyloP", "phastCons", "transcript_filter"];

fn defaults() -> Vec<(&'static str, PVal)> {
    let s = |x: &str| PVal::S(x.to_string());
    let home = std::env::var("HOME").unwrap_or_else(|_| ".".into());
    vec![
        ("database", s("1")),
        ("host", s("ensembldb.ensembl.org")),
        ("user", s("anonymous")),
        ("port", s("3306")),
        ("species", s("homo_sapiens")),
        ("no_slice_cache", s("0")),
        ("dir", PVal::S(format!("{home}/.vep"))),
        ("chunk_size", s("50000")),
        ("cache_region_size", s("1000000")),
        ("distance", s("5000,5000")),
        ("buffer_size", s("5000")),
        ("input_file", s("STDIN")),
        ("delimiter", s("\t")),
        ("output_file", s("variant_effect_output.txt")),
        ("tmpdir", s("/tmp")),
        ("format", s("guess")),
        ("output_format", s("vep")),
        ("terms", s("SO")),
        ("failed", s("0")),
        ("core_type", s("core")),
        ("polyphen_analysis", s("humvar")),
        (
            "pick_order",
            PVal::L(
                "mane_select mane_plus_clinical canonical appris tsl biotype ccds rank length ensembl refseq"
                    .split(' ')
                    .map(String::from)
                    .collect(),
            ),
        ),
        ("terminal_width", s("48")),
        ("vcf_info_field", s("CSQ")),
        ("ucsc_data_root", s("http://hgdownload.cse.ucsc.edu/goldenpath/")),
        ("max_sv_size", s("10000000")),
        ("clin_sig_allele", s("1")),
        ("freq_freq", s("0.01")),
        ("freq_filter", s("exclude")),
        ("freq_pop", s("1KG_ALL")),
        ("freq_gt_lt", s("gt")),
    ]
}

/// OPTION_SETS from Config.pm, in order.
fn option_sets() -> Vec<(Vec<&'static str>, Vec<(&'static str, &'static str)>)> {
    vec![
        (
            vec!["everything"],
            vec![
                ("sift", "b"),
                ("polyphen", "b"),
                ("ccds", "1"),
                ("hgvs", "1"),
                ("symbol", "1"),
                ("numbers", "1"),
                ("domains", "1"),
                ("regulatory", "1"),
                ("canonical", "1"),
                ("protein", "1"),
                ("biotype", "1"),
                ("af", "1"),
                ("af_1kg", "1"),
                ("af_gnomade", "1"),
                ("af_gnomadg", "1"),
                ("max_af", "1"),
                ("pubmed", "1"),
                ("uniprot", "1"),
                ("mane", "1"),
                ("tsl", "1"),
                ("appris", "1"),
                ("variant_class", "1"),
                ("gene_phenotype", "1"),
                ("mirna", "1"),
            ],
        ),
        (vec!["hgvs"], vec![("hgvsc", "1"), ("hgvsp", "1")]),
        (vec!["genomes"], vec![("host", "mysql-eg-publicsql.ebi.ac.uk"), ("port", "4157")]),
        (vec!["grch37"], vec![("port", "3337"), ("assembly", "GRCh37")]),
        (vec!["refseq"], vec![("core_type", "otherfeatures")]),
        (vec!["individual"], vec![("allow_non_variant", "1")]),
        (vec!["individual_zyg"], vec![("allow_non_variant", "1")]),
        (vec!["cell_type"], vec![("regulatory", "1")]),
        (vec!["filter_common"], vec![("check_frequency", "1")]),
        (
            vec!["check_frequency", "af", "af_1kg", "af_gnomad", "af_gnomade", "af_gnomadg", "max_af", "pubmed"],
            vec![("check_existing", "1")],
        ),
        (vec!["show_cache_info"], vec![("offline", "1"), ("format", "ensembl")]),
        (vec!["offline"], vec![("cache", "1"), ("database", "0")]),
        (vec!["cache"], vec![("no_slice_cache", "1")]),
        (vec!["convert"], vec![("no_stats", "1")]),
        (vec!["json"], vec![("rest", "1"), ("output_format", "json")]),
        (vec!["rest"], vec![("no_escape", "1")]),
        (vec!["vcf"], vec![("output_format", "vcf"), ("symbol", "1"), ("biotype", "1"), ("numbers", "1")]),
        (vec!["tab"], vec![("output_format", "tab")]),
        (vec!["humdiv"], vec![("polyphen_analysis", "humdiv")]),
        (vec!["minimal"], vec![("allele_number", "1")]),
        (vec!["gff"], vec![("custom", "file=%gff%,format=gff")]),
        (vec!["gtf"], vec![("custom", "file=%gtf%,format=gtf")]),
        (vec!["bigwig"], vec![("custom", "%bigwig%,,bigwig,exact")]),
        (
            vec!["phyloP"],
            vec![(
                "custom",
                "%ucsc_data_root%%ucsc_assembly%/phyloP%phyloP%way/%ucsc_assembly%.phyloP%phyloP%way.bw,phlyoP%phyloP%way,bigwig,exact",
            )],
        ),
        (
            vec!["phastCons"],
            vec![(
                "custom",
                "%ucsc_data_root%%ucsc_assembly%/phastCons%phastCons%way/%ucsc_assembly%.phastCons%phastCons%way.bw,phastCons%phastCons%way,bigwig,exact",
            )],
        ),
        (vec!["exclude_predicted"], vec![("transcript_filter", "not stable_id match ^X._")]),
        (vec!["bam"], vec![("use_transcript_ref", "1"), ("bam_edited", "1")]),
        (vec!["mane"], vec![("mane_select", "1"), ("mane_plus_clinical", "1")]),
        (vec!["use_given_ref"], vec![("use_transcript_ref", "0")]),
    ]
}

const VALID: &[(&str, &[&str])] = &[
    ("format", &["ensembl", "vcf", "hgvs", "id", "spdi", "region", "guess"]),
    ("terms", &["SO", "display", "NCBI"]),
    ("sift", &["s", "p", "b"]),
    ("polyphen", &["s", "p", "b"]),
    (
        "pick_order",
        &["mane_select", "mane_plus_clinical", "canonical", "appris", "tsl", "biotype", "ccds", "rank", "length", "ensembl", "refseq"],
    ),
    ("nearest", &["transcript", "gene", "symbol"]),
    ("compress_output", &["gzip", "bgzip"]),
];

const REQUIRES: &[(&str, &[&str])] = &[
    ("original", &["filters"]),
    ("phyloP", &["ucsc_assembly"]),
    ("phastCons", &["ucsc_assembly"]),
    ("custom_multi_allelic", &["custom"]),
];

const INCOMPATIBLE: &[(&str, &[&str])] = &[
    (
        "most_severe",
        &[
            "biotype", "no_intergenic", "protein", "symbol", "sift", "polyphen", "coding_only", "ccds", "mane", "mane_select", "canonical",
            "xref_refseq", "numbers", "domains", "tsl", "appris", "uniprot", "pick", "flag_pick", "pick_allele", "flag_pick_allele", "vcf",
            "summary",
        ],
    ),
    (
        "summary",
        &[
            "biotype", "no_intergenic", "protein", "symbol", "sift", "polyphen", "coding_only", "ccds", "mane", "mane_select", "canonical",
            "xref_refseq", "numbers", "domains", "tsl", "appris", "uniprot", "pick", "flag_pick", "pick_allele", "flag_pick_allele", "vcf",
            "most_severe",
        ],
    ),
    (
        "database",
        &["af_1kg", "af_gnomad", "af_gnomade", "af_gnomadg", "af_esp", "af_exac", "max_af", "pubmed", "var_synonyms", "offline", "cache"],
    ),
    ("af_gnomade", &["af_gnomad"]),
    ("quiet", &["verbose"]),
    ("refseq", &["gencode_basic", "merged"]),
    ("gencode_primary", &["gencode_basic", "refseq"]),
    ("json", &["vcf", "tab"]),
    ("vcf", &["json", "tab"]),
    ("tab", &["vcf", "json"]),
    ("individual", &["minimal", "individual_zyg"]),
    ("check_ref", &["lookup_ref"]),
    ("check_svs", &["offline"]),
    ("ga4gh_vrs", &["vcf"]),
    ("shift_hgvs", &["shift_3prime", "shift_genomic"]),
    ("lrg", &["offline"]),
];

#[derive(Clone, Debug, Default)]
pub struct Config {
    pub p: HashMap<String, PVal>,
    pub full_command: String,
    /// Stats::generate_run_stats "Command line options" (raw config).
    pub raw_opts: String,
}

impl Config {
    pub fn get(&self, k: &str) -> Option<&PVal> {
        self.p.get(k)
    }
    /// Perl truthiness of a parameter (`$self->param(k)` in boolean context,
    /// or `_is_flag_active` for list parameters).
    pub fn on(&self, k: &str) -> bool {
        self.p.get(k).map(|v| v.truthy()).unwrap_or(false)
    }
    pub fn s(&self, k: &str) -> Option<&str> {
        match self.p.get(k) {
            Some(PVal::S(s)) => Some(s.as_str()),
            Some(PVal::L(l)) => l.last().map(|s| s.as_str()),
            None => None,
        }
    }
    pub fn str_or<'a>(&'a self, k: &str, d: &'a str) -> &'a str {
        self.s(k).unwrap_or(d)
    }
    pub fn int(&self, k: &str) -> Option<i64> {
        self.s(k).and_then(|s| perl_num(s).map(|f| f as i64))
    }
    pub fn list(&self, k: &str) -> Vec<String> {
        match self.p.get(k) {
            Some(PVal::L(l)) => l.clone(),
            Some(PVal::S(s)) if !s.is_empty() => vec![s.clone()],
            _ => vec![],
        }
    }
    pub fn set(&mut self, k: &str, v: &str) {
        self.p.insert(k.to_string(), PVal::S(v.to_string()));
    }
    pub fn unset(&mut self, k: &str) {
        self.p.remove(k);
    }
}

/// Perl's looks_like_number + numeric value (leading/trailing whitespace allowed).
pub fn perl_num(s: &str) -> Option<f64> {
    let t = s.trim();
    if t.is_empty() {
        return None;
    }
    let l = t.to_ascii_lowercase();
    if matches!(l.trim_start_matches(['+', '-']), "inf" | "infinity" | "nan") {
        return l.parse::<f64>().ok().or(Some(f64::NAN));
    }
    if l.starts_with("0x") {
        return None;
    }
    // strict decimal: [+-]? (digits [. digits?] | . digits) ([eE][+-]?digits)?
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let ds = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut nd = i - ds;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let fs = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        nd += i - fs;
    }
    if nd == 0 {
        return None;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let save = i;
        i += 1;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        let es = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == es {
            i = save;
        }
    }
    if i != b.len() {
        return None;
    }
    t.parse::<f64>().ok()
}

/// Raw options as parsed (before defaults), in a Perl-hash-like map.
type Raw = BTreeMap<String, PVal>;

fn find_spec<'a>(specs: &'a [Spec], name: &str) -> Result<&'a Spec, String> {
    let lname = name.to_ascii_lowercase();
    // exact (case-insensitive) match on names or aliases
    for s in specs {
        if s.name.to_ascii_lowercase() == lname || s.aliases.iter().any(|a| a.to_ascii_lowercase() == lname) {
            return Ok(s);
        }
    }
    // unique abbreviation (Getopt::Long auto_abbrev)
    let mut hits: Vec<&Spec> = vec![];
    for s in specs {
        let all = std::iter::once(&s.name).chain(s.aliases.iter());
        if all.into_iter().any(|n| n.to_ascii_lowercase().starts_with(&lname)) && !hits.iter().any(|h| h.name == s.name) {
            hits.push(s);
        }
    }
    match hits.len() {
        1 => Ok(hits[0]),
        0 => Err(format!("Unknown option: {name}")),
        _ => Err(format!(
            "Option {name} is ambiguous ({})",
            hits.iter().map(|h| h.name.as_str()).collect::<Vec<_>>().join(", ")
        )),
    }
}

fn store(raw: &mut Raw, spec: &Spec, val: String) -> Result<(), String> {
    match spec.kind {
        Kind::Int => {
            if !val.trim().trim_start_matches(['-', '+']).chars().all(|c| c.is_ascii_digit()) || val.trim().is_empty() {
                return Err(format!("Value \"{val}\" invalid for option {} (number expected)", spec.name));
            }
        }
        Kind::Float => {
            if perl_num(&val).is_none() {
                return Err(format!("Value \"{val}\" invalid for option {} (real number expected)", spec.name));
            }
        }
        _ => {}
    }
    if spec.multi {
        match raw.entry(spec.name.clone()).or_insert_with(|| PVal::L(vec![])) {
            PVal::L(l) => l.push(val),
            other => *other = PVal::L(vec![val]),
        }
    } else {
        raw.insert(spec.name.clone(), PVal::S(val));
    }
    Ok(())
}

/// Parse argv like Getopt::Long::GetOptions($config, @VEP_PARAMS).
fn parse_argv(args: &[String], specs: &[Spec]) -> Result<Raw, String> {
    let mut raw = Raw::new();
    let mut i = 0;
    let mut extra = vec![];
    while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "--" {
            extra.extend(args[i..].iter().cloned());
            break;
        }
        if !a.starts_with('-') || a == "-" {
            extra.push(a.clone());
            continue;
        }
        let body = a.trim_start_matches('-');
        let (name, inline) = match body.split_once('=') {
            Some((n, v)) => (n, Some(v.to_string())),
            None => (body, None),
        };
        let spec = find_spec(specs, name)?;
        match spec.kind {
            Kind::Flag => {
                if inline.is_some() {
                    return Err(format!("Option {} does not take an argument", spec.name));
                }
                raw.insert(spec.name.clone(), PVal::S("1".into()));
            }
            Kind::OptStr => {
                let v = if let Some(v) = inline {
                    v
                } else if i < args.len() && !(args[i].starts_with('-') && args[i].len() > 1) {
                    i += 1;
                    args[i - 1].clone()
                } else {
                    String::new()
                };
                store(&mut raw, spec, v)?;
            }
            _ => {
                let v = if let Some(v) = inline {
                    v
                } else if i < args.len() {
                    i += 1;
                    args[i - 1].clone()
                } else {
                    return Err(format!("Option {} requires an argument", spec.name));
                };
                store(&mut raw, spec, v)?;
            }
        }
    }
    if !extra.is_empty() {
        return Err(format!("Unexpected extra command-line parameter(s): {}", extra.join(", ")));
    }
    Ok(raw)
}

/// Getopt::Long::GetOptions over a whitespace-separated option spec
/// (`name|alias=s`, `=i`, `=f`, `=s@`, flags), for the companion tools.
pub fn getopt(args: &[String], spec: &str) -> Result<BTreeMap<String, PVal>, String> {
    parse_argv(args, &specs_from(spec))
}

fn is_valid_param(specs: &[Spec], key: &str, value: &str) -> bool {
    let args = vec![format!("--{key}"), value.to_string()];
    // GetOptions with a flag and a trailing value leaves the value in @ARGV
    // but still sets the flag, so validity only requires the key to parse.
    let Ok(spec) = find_spec(specs, key) else { return false };
    match spec.kind {
        Kind::Flag => true,
        _ => parse_argv(&args, specs).is_ok(),
    }
}

fn read_config_file(path: &str, raw: &mut Raw, specs: &[Spec]) -> Result<(), String> {
    let text = std::fs::read_to_string(path).map_err(|_| format!("Could not open config file \"{path}\""))?;
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        // protect spaces inside double quotes
        let mut prot = String::new();
        let mut inq = false;
        for c in line.chars() {
            if c == '"' {
                inq = !inq;
            }
            if c.is_whitespace() && inq {
                prot.push_str("___SPACE___");
            } else {
                prot.push(c);
            }
        }
        let mut split = prot.split_whitespace();
        let Some(key) = split.next() else { continue };
        let key = key.trim_start_matches('-').to_string();
        let vals: Vec<String> = split.map(|s| s.replace("___SPACE___", " ").replace(['"', '\''], "")).collect();
        let Ok(spec) = find_spec(specs, &key) else { continue };
        if ALLOW_MULTIPLE.contains(&spec.name.as_str()) {
            let v = vals.join(" ");
            if !is_valid_param(specs, &key, &v) {
                continue;
            }
            match raw.entry(spec.name.clone()).or_insert_with(|| PVal::L(vec![])) {
                PVal::L(l) => l.push(v),
                o => *o = PVal::L(vec![v]),
            }
        } else {
            let v = vals.first().cloned().unwrap_or_default();
            if !is_valid_param(specs, &key, &v) {
                continue;
            }
            let cur = raw.get(&spec.name).map(|x| x.truthy()).unwrap_or(false);
            if !cur {
                let v = if spec.multi { PVal::L(vec![v]) } else { PVal::S(v) };
                raw.insert(spec.name.clone(), v);
            }
        }
    }
    Ok(())
}

fn read_env(raw: &mut Raw, specs: &[Spec]) {
    let mut vars: Vec<(String, String)> = std::env::vars().filter(|(k, _)| k.starts_with("VEP_")).collect();
    vars.sort();
    for (k, v) in vars {
        if v.is_empty() {
            continue;
        }
        let key = k[4..].to_ascii_lowercase();
        if !is_valid_param(specs, &key, &v) {
            continue;
        }
        let Ok(spec) = find_spec(specs, &key) else { continue };
        if ALLOW_MULTIPLE.contains(&spec.name.as_str()) {
            match raw.entry(spec.name.clone()).or_insert_with(|| PVal::L(vec![])) {
                PVal::L(l) => l.push(v),
                o => *o = PVal::L(vec![v]),
            }
        } else if !raw.get(&spec.name).map(|x| x.truthy()).unwrap_or(false) {
            raw.insert(spec.name.clone(), if spec.multi { PVal::L(vec![v]) } else { PVal::S(v) });
        }
    }
}

/// `s|[^,=]+/(?! )(?!,)(?!$)|[PATH]/|g`
pub fn mask_paths(v: &str) -> String {
    let b: Vec<char> = v.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == ',' || b[i] == '=' {
            out.push(b[i]);
            i += 1;
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j] != ',' && b[j] != '=' {
            j += 1;
        }
        // run is b[i..j]; find last '/' at p (p>i) with valid lookahead
        let mut hit = None;
        for p in (i + 1..j).rev() {
            if b[p] == '/' {
                let nx = b.get(p + 1);
                if !matches!(nx, None | Some(' ') | Some(',')) {
                    hit = Some(p);
                    break;
                }
            }
        }
        match hit {
            Some(p) => {
                out.push_str("[PATH]/");
                out.extend(&b[p + 1..j]);
            }
            None => out.extend(&b[i..j]),
        }
        i = j;
    }
    out
}

fn build_raw_opts(raw: &Raw) -> String {
    let mut keys: Vec<&String> = raw.keys().collect();
    keys.sort();
    let mut opts: Vec<String> = Vec::new();
    for k in keys {
        match &raw[k] {
            PVal::L(l) => {
                for v in l {
                    opts.push(format!("--{k}"));
                    opts.push(v.clone());
                }
            }
            PVal::S(v) => {
                if v == "0" {
                    continue;
                }
                opts.push(format!("--{k}"));
                if v != "1" {
                    opts.push(v.clone());
                }
            }
        }
    }
    opts.join(" ")
}

fn build_full_command(raw: &Raw) -> String {
    let defs: HashMap<&str, PVal> = defaults().into_iter().collect();
    let skip = ["web_output", "host", "port", "stats_file", "user", "warning_file", "input_data"];
    let mut cmd = String::new();
    for (flag, value) in raw {
        if let (Some(PVal::S(d)), PVal::S(v)) = (defs.get(flag.as_str()), value) {
            if d == v {
                continue;
            }
        }
        if let PVal::L(l) = value {
            if l.is_empty() {
                continue;
            }
        }
        if skip.iter().any(|s| s.contains(flag.as_str())) {
            continue;
        }
        let v = match value {
            PVal::S(s) => s.clone(),
            PVal::L(l) => l.join(&format!(" --{flag} ")),
        };
        let v = mask_paths(&v);
        if v == "1" {
            cmd.push_str(&format!("--{flag} "));
        } else {
            cmd.push_str(&format!("--{flag} {v} "));
        }
    }
    format!("vep {cmd}").trim_end().to_string()
}

impl Config {
    /// Build the configuration exactly as `vep` + Config->new + Runner::init do.
    pub fn from_args(args: &[String]) -> Result<Config, String> {
        let raw = parse_argv(args, &specs())?;
        Self::from_raw(raw)
    }

    /// Config::new on already-parsed options (as variant_recoder and haplo
    /// pass their own option hash).
    pub fn from_raw(mut raw: BTreeMap<String, PVal>) -> Result<Config, String> {
        let specs = specs();
        // vep script: output_file is "=s@"; keep the last value
        if let Some(PVal::L(l)) = raw.get("output_file").cloned() {
            if l.len() > 1 {
                eprintln!(
                    "WARNING: More than one output file command-line flag provided. Using the last value provided: '{}' ",
                    l.last().unwrap()
                );
            }
            match l.last() {
                Some(v) => raw.insert("output_file".into(), PVal::S(v.clone())),
                None => raw.remove("output_file"),
            };
        }
        if !raw.get("database").map(|v| v.truthy()).unwrap_or(false) {
            raw.insert("database".into(), PVal::S("0".into()));
        }
        if let Some(PVal::S(c)) = raw.get("config").cloned() {
            read_config_file(&c, &mut raw, &specs)?;
        }
        let dir = match raw.get("dir") {
            Some(PVal::S(d)) => d.clone(),
            _ => defaults().into_iter().find(|(k, _)| *k == "dir").map(|(_, v)| if let PVal::S(s) = v { s } else { String::new() }).unwrap(),
        };
        let ini = format!("{dir}/vep.ini");
        if std::path::Path::new(&ini).exists() {
            read_config_file(&ini, &mut raw, &specs)?;
        }
        read_env(&mut raw, &specs);
        let assembly37 = raw.get("assembly").map(|v| matches!(v, PVal::S(s) if s.eq_ignore_ascii_case("grch37"))).unwrap_or(false);
        if assembly37 && raw.contains_key("database") && !raw.contains_key("port") {
            raw.insert("port".into(), PVal::S("3337".into()));
        }
        if let Some(PVal::S(c)) = raw.get("cache").cloned() {
            if c != "0" {
                if std::path::Path::new(&c).is_dir() && !raw.contains_key("dir_cache") {
                    raw.insert("dir_cache".into(), PVal::S(c));
                }
                raw.insert("cache".into(), PVal::S("1".into()));
            }
        }
        let full_command = build_full_command(&raw);
        let host_given = raw.contains_key("host");
        let raw_opts = build_raw_opts(&raw);
        let mut p: HashMap<String, PVal> = raw.into_iter().collect();
        for (k, v) in defaults() {
            p.entry(k.to_string()).or_insert(v);
        }
        for k in ALLOW_MULTIPLE {
            p.entry(k.to_string()).or_insert(PVal::L(vec![]));
        }
        for k in LIST_FLAGS {
            if let Some(PVal::S(s)) = p.get(*k).cloned() {
                p.insert(k.to_string(), PVal::L(s.split(',').map(String::from).filter(|x| !x.is_empty()).collect()));
            }
        }
        if host_given {
            // --database looks for local copies unless a server is named
            p.insert("_host_given".into(), PVal::S("1".into()));
        }
        let mut cfg = Config { p, full_command, raw_opts };
        cfg.apply_option_sets();
        cfg.check()?;
        Ok(cfg)
    }

    fn apply_option_sets(&mut self) {
        for (flags, set) in option_sets() {
            for flag in flags {
                if !self.on(flag) {
                    continue;
                }
                let instances = match self.p.get(flag) {
                    Some(PVal::L(l)) => l.len(),
                    _ => 1,
                };
                for i in 0..instances {
                    for (key, val) in &set {
                        let mut v = val.to_string();
                        // %name% substitution
                        let mut out = String::new();
                        let mut rest = v.as_str();
                        while let Some(a) = rest.find('%') {
                            if let Some(b) = rest[a + 1..].find('%') {
                                let name = &rest[a + 1..a + 1 + b];
                                let sub = match self.p.get(name) {
                                    Some(PVal::L(l)) => l.get(i).or(l.first()).cloned(),
                                    Some(PVal::S(s)) => Some(s.clone()),
                                    None => None,
                                };
                                out.push_str(&rest[..a]);
                                match sub {
                                    Some(s) if !s.is_empty() && s != "0" => out.push_str(&s),
                                    _ => out.push_str(&format!("%{name}%")),
                                }
                                rest = &rest[a + 2 + b..];
                            } else {
                                break;
                            }
                        }
                        out.push_str(rest);
                        v = out;
                        match self.p.get_mut(*key) {
                            Some(PVal::L(l)) => l.push(v),
                            _ => {
                                self.p.insert(key.to_string(), PVal::S(v));
                            }
                        }
                    }
                }
            }
        }
    }

    fn check(&mut self) -> Result<(), String> {
        if self.s("output_file").map(|o| o.to_ascii_lowercase().contains("stdout")).unwrap_or(false) {
            self.unset("verbose");
            self.set("quiet", "1");
        }
        if self.on("everything") && self.on("database") {
            for k in ["af_1kg", "af_gnomad", "af_gnomade", "af_gnomadg", "max_af", "pubmed"] {
                self.unset(k);
            }
        }
        for (flag, valid) in VALID {
            if !self.on(flag) {
                continue;
            }
            let vals = match self.p.get(*flag) {
                Some(PVal::L(l)) => l.clone(),
                Some(PVal::S(s)) => s.split(',').map(String::from).collect(),
                None => vec![],
            };
            for v in vals {
                if !valid.contains(&v.as_str()) {
                    return Err(format!("ERROR: \"{v}\" is not a valid value for --{flag}\nValid values: {}", valid.join(", ")));
                }
            }
        }
        if !self.on("safe") {
            for (flag, inc) in INCOMPATIBLE {
                if !self.on(flag) {
                    continue;
                }
                for i in *inc {
                    // variant_recoder fetches synonyms from the database
                    if *flag == "database" && *i == "var_synonyms" && self.on("is_vr") {
                        continue;
                    }
                    if self.on(i) {
                        return Err(format!("Can't use --{flag} and --{i} together"));
                    }
                }
            }
        }
        for (flag, req) in REQUIRES {
            if self.on(flag) {
                for r in *req {
                    if !self.on(r) {
                        return Err(format!("You must set --{r} to use --{flag}"));
                    }
                }
            }
        }
        if self.on("convert") {
            return Err("--convert has been deprecated".into());
        }
        if !["database", "cache", "offline", "custom"].iter().any(|k| self.on(k)) {
            return Err("vep-rs needs gene data: use --cache/--offline (VEP cache), --gff/--gtf (annotation file), or --database".into());
        }
        Ok(())
    }

    /// The parts of Runner::init / post_setup_checks / setup_db_connection
    /// that adjust parameters.
    pub fn runner_init(&mut self) -> Vec<String> {
        let mut warnings = Vec::new();
        if self.p.contains_key("var_synonyms") && !self.on("check_existing") {
            self.set("check_existing", "1");
        }
        if !self.on("offline") && !(self.on("database") || self.on("cache")) {
            warnings.push("Setting offline mode. To create database connection use either --database or --cache.".to_string());
            self.set("offline", "1");
        }
        if !(self.on("stats_html") || self.on("stats_text")) {
            self.set("stats_html", "1");
        }
        if self.s("shift_hgvs") == Some("0") {
            self.set("shift_3prime", "0");
        }
        warnings
    }

    pub fn distances(&self) -> (i64, i64) {
        let d = self.list("distance");
        let u = d.first().and_then(|x| perl_num(x)).map(|x| x as i64).unwrap_or(5000);
        let dn = d.get(1).and_then(|x| perl_num(x)).map(|x| x as i64).filter(|&x| x != 0).unwrap_or(u);
        (u, dn)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mask() {
        assert_eq!(mask_paths("truth/matrix/x.out"), "[PATH]/x.out");
        assert_eq!(mask_paths("file=/a/b/c.gff,format=gff"), "file=[PATH]/c.gff,format=gff");
        assert_eq!(mask_paths("plain.vcf"), "plain.vcf");
    }

    #[test]
    fn abbreviations() {
        let s = specs();
        assert_eq!(find_spec(&s, "i").unwrap().name, "input_file");
        assert_eq!(find_spec(&s, "force").unwrap().name, "force_overwrite");
        assert_eq!(find_spec(&s, "everyth").unwrap().name, "everything");
        assert!(find_spec(&s, "pick_a").is_err());
    }

    #[test]
    fn perl_numbers() {
        assert_eq!(perl_num("1.5"), Some(1.5));
        assert_eq!(perl_num(" 3 "), Some(3.0));
        assert_eq!(perl_num("1e-5"), Some(1e-5));
        assert_eq!(perl_num("1/2"), None);
        assert_eq!(perl_num("."), None);
        assert_eq!(perl_num("5."), Some(5.0));
    }
}
