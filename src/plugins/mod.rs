//! VEP plugins, ported to Rust. The framework follows
//! Bio::EnsEMBL::Variation::Utils::BaseVepPlugin and OutputFactory's
//! run_plugins: each plugin declares the feature and variant feature types
//! it wants, a header of the fields it adds, and a `run` that returns
//! fields for one output line or asks for the line to be dropped.

use crate::config::Config;
use crate::of::{Ann, ChromCtx, Hash, OutCfg, V};
use crate::transcript::Transcript;
use crate::variant::Vf;

mod dbnsfp;
mod genes;
mod protein;
mod scores;
mod simple;
mod splice;
mod tabixmisc;
mod gwas_go;
mod subsetvcf;
mod dbonly;
mod exonseq;
mod genetab;
mod predict;
mod ancestral;
mod sqlplug;
mod riboseq;
mod postgap;
mod localid;
mod mutfunc;
mod lof;
mod denovo;
mod utr;
mod conservation;
mod g2p;
mod paralogues;
mod rest;
mod ld;
mod gsplice;
mod draw;
pub mod tabixdata;

/// Everything a plugin may look at for one VariationFeatureOverlapAllele.
pub struct Pctx<'a> {
    pub vf: &'a Vf,
    pub a: &'a Ann,
    /// The overlapped transcript, with its chromosome context.
    pub tr: Option<(&'a ChromCtx<'a>, usize)>,
    /// The chromosome (reference sequence, transcripts), when loaded.
    pub ctx: Option<&'a ChromCtx<'a>>,
    pub oc: &'a OutCfg,
    /// hgvs_protein calls made on the allele so far
    pub hgvsp_calls: std::cell::Cell<usize>,
    /// All alleles of the allele's VariationFeatureOverlap, reference first
    /// (empty where not known).
    pub siblings: &'a [Ann],
}

impl<'a> Pctx<'a> {
    pub fn new(vf: &'a Vf, a: &'a Ann, ctx: Option<&'a ChromCtx<'a>>, oc: &'a OutCfg) -> Pctx<'a> {
        Pctx { vf, a, tr: ctx.and_then(|c| c.at(a)), ctx, oc, hgvsp_calls: std::cell::Cell::new(usize::from(oc.hgvsp)), siblings: &[] }
    }
    /// TVA::hgvs_protein(undef, undef, !one_letter), unescaped. Every call
    /// counts: VEP recomputes, from a changed allele state.
    pub fn hgvs_protein_call(&self, one_letter: bool) -> Option<String> {
        let (c, ti) = self.tr?;
        let n = self.hgvsp_calls.get();
        self.hgvsp_calls.set(n + 1);
        crate::of::plugin_hgvs_protein(self.vf, self.a, c, ti, self.oc, n, one_letter)
    }
    pub fn transcript(&self) -> Option<&'a Transcript> {
        self.tr.map(|(c, i)| &c.index.transcripts[i])
    }
    /// The VF the allele was annotated on (the --minimal split piece).
    pub fn vf_coords(&self) -> (i64, i64) {
        self.a.vf_coords.unwrap_or((self.vf.start, self.vf.end))
    }
    /// pep_allele_string
    pub fn pep_allele_string(&self) -> Option<&str> {
        self.a.r.amino_acids.as_deref()
    }
    /// TVA::hgvs_transcript (computed whether or not --hgvsc is on)
    pub fn hgvs_transcript(&self) -> Option<&str> {
        self.a.r.hgvsc.as_deref()
    }
    /// The VF's reference sequence on the forward strand, 1-based inclusive.
    pub fn ref_seq(&self, s: i64, e: i64) -> Option<String> {
        self.ctx.filter(|c| !c.seq.is_empty()).map(|c| crate::fasta::subseq(c.seq, s, e))
    }
    /// (reference TVA peptide, this TVA's peptide)
    pub fn peptides(&self) -> (Option<String>, Option<String>) {
        if let Some((c, ti)) = self.tr {
            if let Some(p) = crate::of::plugin_shifted_peptides(self.vf, self.a, c, ti, self.oc) {
                return p;
            }
        }
        match self.a.r.amino_acids.as_deref() {
            Some(aa) => match aa.split_once('/') {
                Some((r, a)) => (Some(r.to_string()), Some(a.to_string())),
                None => (Some(aa.to_string()), Some(aa.to_string())),
            },
            None => (None, None),
        }
    }
    pub fn has_term(&self, t: &str) -> bool {
        self.terms().any(|x| x == t)
    }
    /// base_variation_feature->alt_alleles
    pub fn alt_alleles(&self) -> Vec<String> {
        self.vf.allele_string.split('/').skip(1).map(String::from).collect()
    }
    /// get_matched_variant_alleles({ref, alts, pos, strand => vf strand},
    /// {ref, alts => [alt], pos}) is non-empty
    pub fn matches(&self, r: &str, alts: &[String], pos: i64, b_ref: &str, b_alt: &str, b_pos: i64) -> bool {
        let a_as = format!("{r}/{}", alts.join("/"));
        !crate::colocated::matched_variant_alleles(&a_as, pos, self.vf.strand, &format!("{b_ref}/{b_alt}"), b_pos, 1).is_empty()
    }
    /// The usual VF-against-record test of the score plugins.
    pub fn vf_matches(&self, b_ref: &str, b_alt: &str, b_pos: i64) -> bool {
        self.matches(&self.vf.ref_allele(), &self.alt_alleles(), self.vf.start, b_ref, b_alt, b_pos)
    }
    pub fn terms(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.a.r.consequences.iter().map(|c| c.term())
    }
    /// get_all_OverlapConsequences as VEP lists them: by tier, and within
    /// a tier in the key order of %OVERLAP_CONSEQUENCES.
    pub fn oc_terms(&self) -> Vec<&'static str> {
        let mut t: Vec<&'static str> = self.terms().collect();
        t.sort_by_key(|x| SORTED_OCS.iter().position(|y| y == x).unwrap_or(usize::MAX));
        t
    }
}

/// @SORTED_OVERLAP_CONSEQUENCES under PERL_HASH_SEED=0.
const SORTED_OCS: &[&str] = &[
    "transcript_amplification", "transcript_ablation", "TF_binding_site_variant", "regulatory_region_amplification",
    "mature_miRNA_variant", "regulatory_region_ablation", "TFBS_ablation", "TFBS_amplification", "regulatory_region_variant",
    "non_coding_transcript_exon_variant", "start_retained_variant", "downstream_gene_variant", "splice_acceptor_variant",
    "NMD_transcript_variant", "feature_truncation", "synonymous_variant", "splice_region_variant", "3_prime_UTR_variant",
    "splice_donor_region_variant", "missense_variant", "coding_sequence_variant", "incomplete_terminal_codon_variant",
    "5_prime_UTR_variant", "intron_variant", "feature_elongation", "frameshift_variant", "non_coding_transcript_variant",
    "inframe_deletion", "splice_donor_5th_base_variant", "coding_transcript_variant", "splice_polypyrimidine_tract_variant",
    "start_lost", "stop_gained", "inframe_insertion", "splice_donor_variant", "upstream_gene_variant",
    "stop_retained_variant", "protein_altering_variant", "stop_lost", "sequence_variant", "intergenic_variant",
];

/// What run returns: fields to add to the line, or skip the line.
pub enum Out {
    Fields(Vec<(String, V)>),
    Skip,
    /// The plugin died with a Bio::EnsEMBL throw: VEP warns and goes on.
    Error(String),
    /// The plugin died with a plain die (message ends in a newline).
    Die(String),
}

impl Out {
    pub fn none() -> Out {
        Out::Fields(vec![])
    }
    pub fn one(k: &str, v: impl Into<String>) -> Out {
        Out::Fields(vec![(k.to_string(), V::S(v.into()))])
    }
}

/// Per-allele values a plugin reads that VEP computes lazily.
#[derive(Default, Clone, Copy, Debug)]
pub struct Needs {
    /// hgvs_transcript (and its offsets and reference sequence)
    pub hgvs: bool,
}

pub trait Plugin: Send + Sync {
    fn name(&self) -> &str;
    fn needs(&self) -> Needs {
        Needs::default()
    }
    /// get_header_info, as (key, description)
    fn header(&self) -> Vec<(String, String)> {
        vec![]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Transcript"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["VariationFeature"]
    }
    fn run(&self, p: &Pctx, line: &Hash) -> Out;
    /// The plugin's run calls must come one at a time, in output order
    /// (VEP plugins that turn --fork off).
    fn sequential(&self) -> bool {
        false
    }
    /// The protein function prediction matrices the plugin put in a
    /// transcript's cache in place of its own.
    /// LocalID: the SQLite file the ID parser reads.
    fn id_db(&self) -> Option<String> {
        None
    }
    /// Config values the plugin's constructor sets (`$self->{config}->{x} = ...`).
    fn config_set(&self) -> Vec<(&'static str, String)> {
        vec![]
    }
    /// BaseVepPlugin::finish, called once after the last line is written.
    fn finish(&self) -> Result<(), String> {
        Ok(())
    }
    fn replaced_predictions(&self, _tr_id: &str) -> Option<std::sync::Arc<std::collections::HashMap<String, crate::cache::PredMatrix>>> {
        None
    }
}

/// Helper functions plugins ship for preparing their data, run as
/// `vep-rs plugin_tool PLUGIN FUNCTION ARGS...`.
pub fn run_tool(args: &[String]) -> Result<(), String> {
    let usage = "usage: vep-rs plugin_tool Paralogues prepare_matches_file RESULTS_VCF [OUTFILE]";
    match (args.first().map(String::as_str), args.get(1).map(String::as_str)) {
        (Some("Paralogues"), Some("prepare_matches_file")) => {
            let f = args.get(2).ok_or(usage)?;
            paralogues::prepare_matches_file(f, args.get(3).map(String::as_str))
        }
        _ => Err(usage.into()),
    }
}

/// An SQLite value as DBI hands it to Perl (undef for NULL).
pub fn sqlite_text(v: &rusqlite::types::Value) -> Option<String> {
    sqlplug::perl_value(v)
}

/// `$self->{config}->{assembly}` as a plugin's new() sees it: VEP creates
/// plugins before it reads the cache's info.txt.
pub fn init_assembly(cfg: &Config) -> Option<&str> {
    if cfg.on("_assembly_from_cache") {
        None
    } else {
        cfg.s("assembly")
    }
}

/// Filter plugins (BaseVepFilterPlugin): run returns {} or undef.
pub fn filter(keep: bool) -> Out {
    if keep {
        Out::none()
    } else {
        Out::Skip
    }
}

#[derive(Default)]
pub struct PluginSet {
    pub plugins: Vec<Box<dyn Plugin>>,
    /// LocalID was compiled (whether or not it was constructed): it
    /// redefines the ID input parser to read its SQLite file.
    pub localid: bool,
    /// Config values set by constructors that then died (the settings
    /// made before the die stay).
    pub failed_config: Vec<(String, String)>,
}

static CTOR_CONFIG: std::sync::Mutex<Vec<(String, String)>> = std::sync::Mutex::new(Vec::new());

/// `$self->{config}->{k} = v` in a constructor, kept even if the
/// constructor dies afterwards.
pub fn ctor_config_set(k: &str, v: &str) {
    CTOR_CONFIG.lock().unwrap_or_else(|e| e.into_inner()).push((k.to_string(), v.to_string()));
}

impl std::fmt::Debug for PluginSet {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list().entries(self.plugins.iter().map(|p| p.name())).finish()
    }
}

/// BaseVepPlugin::params_to_hash
pub fn params_to_hash(params: &[String]) -> Result<std::collections::HashMap<String, String>, String> {
    let mut h = std::collections::HashMap::new();
    if !params.iter().any(|p| p.contains('=')) {
        return Ok(h);
    }
    for p in params {
        let mut it = p.split('=');
        match (it.next(), it.next()) {
            (Some(k), Some(v)) => {
                h.insert(k.to_string(), v.to_string());
            }
            _ => return Err(format!("ERROR: Failed to parse parameter {p}\n")),
        }
    }
    Ok(h)
}

type Ctor = fn(&Config, Vec<String>) -> Result<Box<dyn Plugin>, String>;

/// The names of the built-in plugins.
pub fn names() -> Vec<&'static str> {
    registry().into_iter().map(|(n, _)| n).collect()
}

fn registry() -> Vec<(&'static str, Ctor)> {
    let mut r = simple::registry();
    r.extend(scores::registry());
    r.extend(genes::registry());
    r.extend(splice::registry());
    r.extend(dbnsfp::registry());
    r.extend(protein::registry());
    r.extend(tabixmisc::registry());
    r.extend(gwas_go::registry());
    r.extend(subsetvcf::registry());
    r.extend(dbonly::registry());
    r.extend(exonseq::registry());
    r.extend(genetab::registry());
    r.extend(predict::registry());
    r.extend(ancestral::registry());
    r.extend(sqlplug::registry());
    r.extend(riboseq::registry());
    r.extend(postgap::registry());
    r.extend(localid::registry());
    r.extend(mutfunc::registry());
    r.extend(lof::registry());
    r.extend(denovo::registry());
    r.extend(utr::registry());
    r.extend(conservation::registry());
    r.extend(g2p::registry());
    r.extend(paralogues::registry());
    r.extend(rest::registry());
    r.extend(ld::registry());
    r.extend(gsplice::registry());
    r.extend(draw::registry());
    r
}

impl PluginSet {
    /// Runner::get_all_Plugins. Returns the set and the warnings to print.
    pub fn load(cfg: &Config) -> Result<(PluginSet, Vec<String>), String> {
        let mut set = PluginSet::default();
        let mut warns = Vec::new();
        let reg = registry();
        for spec in cfg.list("plugin") {
            let mut parts = spec.split(',').map(String::from);
            let module = parts.next().unwrap_or_default();
            let params: Vec<String> = parts.collect();
            let Some((_, ctor)) = reg.iter().find(|(n, _)| *n == module) else {
                let inc = cfg.s("dir_plugins").map(String::from).unwrap_or_else(|| format!("{}/Plugins", cfg.str_or("dir", ".")));
                let msg = format!(
                    "Failed to compile plugin {module}: Can't locate {module}.pm in @INC (you may need to install the {module} module) (@INC contains: {inc} .) at (eval 67) line 2.\nBEGIN failed--compilation aborted at (eval 67) line 2.\n\n"
                );
                if cfg.on("safe") {
                    return Err(msg);
                }
                warns.push(msg);
                continue;
            };
            if module == "LocalID" {
                set.localid = true;
            }
            CTOR_CONFIG.lock().unwrap_or_else(|e| e.into_inner()).clear();
            let res = ctor(cfg, params);
            let sets = std::mem::take(&mut *CTOR_CONFIG.lock().unwrap_or_else(|e| e.into_inner()));
            match res {
                Ok(p) => set.plugins.push(p),
                Err(e) => {
                    set.failed_config.extend(sets);
                    // a die without a newline gets Perl's " at FILE line N.\n"
                    let e = if e.ends_with('\n') { e } else { format!("{e}\n") };
                    let msg = format!("Failed to instantiate plugin {module}: {e}\n");
                    if cfg.on("safe") {
                        return Err(msg);
                    }
                    warns.push(msg);
                }
            }
        }
        Ok((set, warns))
    }

    /// OutputFactory::get_plugin_headers
    pub fn headers(&self) -> Vec<(String, String)> {
        let mut out = Vec::new();
        for p in &self.plugins {
            let mut h = p.header();
            h.sort();
            out.extend(h);
        }
        out
    }

    pub fn needs(&self) -> Needs {
        let mut n = Needs::default();
        for p in &self.plugins {
            let x = p.needs();
            n.hgvs |= x.hgvs;
        }
        n
    }

    pub fn wants_regulatory(&self) -> bool {
        self.plugins.iter().any(|p| p.feature_types().iter().any(|t| t.to_lowercase().contains("motif") || t.to_lowercase().contains("regulatory")))
    }

    /// OutputFactory::run_plugins: None when a plugin filtered the line.
    pub fn run(&self, p: &Pctx, mut line: Hash, feature: &str, warn: &mut Vec<String>) -> Option<Hash> {
        let vtype = if p.vf.is_sv() { "StructuralVariationFeature" } else { "VariationFeature" };
        for pl in &self.plugins {
            if !check_variant_type(&pl.variant_feature_types(), vtype) || !check_feature_type(&pl.feature_types(), feature) {
                continue;
            }
            match pl.run(p, &line) {
                Out::Fields(f) => {
                    for (k, v) in f {
                        line.insert(k, v);
                    }
                }
                Out::Skip => return None,
                Out::Die(msg) => warn.push(format!("Plugin '{}' went wrong: {msg}", pl.name())),
                Out::Error(msg) => warn.push(format!(
                    "Plugin '{}' went wrong: \n-------------------- EXCEPTION --------------------\nMSG: {msg}\nSTACK {}::run\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
                    pl.name(),
                    pl.name(),
                    crate::runner::localtime_string(),
                    crate::of::API_VERSION
                )),
            }
        }
        Some(line)
    }
}

/// BaseVepPlugin::_check_types for variant features
fn check_variant_type(wanted: &[&str], t: &str) -> bool {
    wanted.iter().any(|w| {
        let w = w.rsplit("::").next().unwrap_or(w);
        w == t || w == "BaseVariationFeature"
    })
}

/// BaseVepPlugin::_check_types for features: Transcript, RegulatoryFeature
/// and MotifFeature are all Bio::EnsEMBL::Feature; Intergenic only matches
/// itself.
fn check_feature_type(wanted: &[&str], t: &str) -> bool {
    wanted.iter().any(|w| {
        let w = w.rsplit("::").next().unwrap_or(w);
        if t == "Intergenic" {
            w == "Intergenic"
        } else {
            w == t || w == "Feature"
        }
    })
}
