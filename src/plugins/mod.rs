//! VEP plugins, ported to Rust. The framework follows
//! Bio::EnsEMBL::Variation::Utils::BaseVepPlugin and OutputFactory's
//! run_plugins: each plugin declares the feature and variant feature types
//! it wants, a header of the fields it adds, and a `run` that returns
//! fields for one output line or asks for the line to be dropped.

use crate::config::Config;
use crate::of::{Ann, ChromCtx, Hash, OutCfg, V};
use crate::transcript::Transcript;
use crate::variant::Vf;

mod scores;
mod simple;
pub mod tabixdata;

/// Everything a plugin may look at for one VariationFeatureOverlapAllele.
pub struct Pctx<'a> {
    pub vf: &'a Vf,
    pub a: &'a Ann,
    /// The overlapped transcript, with its chromosome context.
    pub tr: Option<(&'a ChromCtx<'a>, usize)>,
    pub oc: &'a OutCfg,
}

impl<'a> Pctx<'a> {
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
    pub fn terms(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.a.r.consequences.iter().map(|c| c.term())
    }
}

/// What run returns: fields to add to the line, or skip the line.
pub enum Out {
    Fields(Vec<(String, V)>),
    Skip,
    /// The plugin died (a Bio::EnsEMBL throw): VEP warns and goes on.
    Error(String),
}

impl Out {
    pub fn none() -> Out {
        Out::Fields(vec![])
    }
    pub fn one(k: &str, v: impl Into<String>) -> Out {
        Out::Fields(vec![(k.to_string(), V::S(v.into()))])
    }
}

pub trait Plugin: Send + Sync {
    fn name(&self) -> &str;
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

fn registry() -> Vec<(&'static str, Ctor)> {
    let mut r = simple::registry();
    r.extend(scores::registry());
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
            match ctor(cfg, params) {
                Ok(p) => set.plugins.push(p),
                Err(e) => {
                    let msg = format!("Failed to instantiate plugin {module}: {e}");
                    let msg = if msg.ends_with('\n') { msg } else { msg + "\n" };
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
