//! LD: variants in linkage disequilibrium with the input's existing
//! variants, computed from genotype VCF collections (crate::vcfcoll) for
//! populations of the variation database.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use crate::perlhash::{key_order, PHash};
use crate::vcfcoll::{Collection, Pop};
use std::collections::VecDeque;
use std::sync::{Arc, Mutex};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("LD", ld)]
}

/// LDFeatureContainerAdaptor MAX_SNP_DISTANCE
const MAX_SNP_DISTANCE: i64 = 100_000;

struct Ld {
    db: Arc<crate::dbmode::DbMode>,
    colls: Vec<Collection>,
    pops: Vec<Pop>,
    cutoff: String,
    state: Mutex<State>,
}

#[derive(Default)]
struct State {
    /// the input variant of the last call and the ALT alleles left on it:
    /// the plugin shifts one off per database variant it looks at
    vf_key: Option<(usize, usize, String, i64)>,
    alts: VecDeque<String>,
    /// (variant name, population => linked variants), the last 50
    cache: VecDeque<(String, Arc<PHash<Vec<String>>>)>,
}

fn ld(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if cfg.on("offline") {
        eprintln!("Warning: a connection to the database is required to calculate LD");
    }
    super::ctor_config_set("check_existing", "1");
    let run = crate::dbmode::species_alias(cfg.str_or("species", "homo_sapiens"));
    let run = cfg.s("registry").and_then(|f| crate::registry::Registry::load(f).ok()).and_then(|r| r.species(cfg.str_or("species", "homo_sapiens")).map(String::from)).unwrap_or(run);
    match super::dbonly::registry_species(cfg, "human") {
        Some(s) if s == run => {}
        Some(s) => return Err(format!("Failed to get population adaptor: the LD plugin reads the variation database of the run's species, not {s}\n")),
        None => return Err(super::dbonly::registry_exception("human", "LD")),
    }
    let mut pop_name = params.first().cloned().unwrap_or_default();
    if !crate::perl::truthy(Some(&pop_name)) {
        pop_name = "1000GENOMES:phase_3:CEU".into();
    }
    let pop_names: Vec<String> = match pop_name.strip_prefix("populations=") {
        Some(l) => key_order(&l.split('&').filter(|s| !s.is_empty()).collect::<Vec<_>>()),
        None => vec![pop_name],
    };
    let cutoff = params.get(1).cloned().unwrap_or_else(|| "0.8".into());
    let db = crate::dbmode::DbMode::shared(cfg)?;
    if db.var.is_none() {
        return Err("Failed to get population adaptor\n".into());
    }
    let colls = crate::vcfcoll::collections(&db)?;
    let mut valid = Vec::new();
    for c in &colls {
        valid.extend(c.populations(&db)?);
    }
    let mut pops = Vec::new();
    for n in &pop_names {
        match valid.iter().find(|p| p.name == *n) {
            Some(p) => pops.push(p.clone()),
            None => {
                return Err(format!(
                    "Invalid population '{n}'; valid populations are:\n{}\n",
                    valid.iter().map(|p| p.name.as_str()).collect::<Vec<_>>().join(", ")
                ))
            }
        }
    }
    if let Some(bin) = params.get(2).filter(|b| !b.is_empty()) {
        if !std::path::Path::new(bin).exists() {
            return Err(format!("Specified LD binary \"{bin}\" does not exist\n"));
        }
    }
    Ok(Box::new(Ld { db, colls, pops, cutoff, state: Mutex::new(State::default()) }))
}

impl Plugin for Ld {
    fn name(&self) -> &str {
        "LD"
    }
    fn header(&self) -> Vec<(String, String)> {
        let many = self.pops.len() > 1;
        self.pops
            .iter()
            .map(|p| {
                let key = if many { format!("LinkedVariants_{}", p.name) } else { "LinkedVariants".into() };
                (key, format!("Variants in LD (r2 >= {}) with overlapping existing variants from the {} population", self.cutoff, p.name))
            })
            .collect()
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn sequential(&self) -> bool {
        true
    }
    fn config_set(&self) -> Vec<(&'static str, String)> {
        vec![("check_existing", "1".into())]
    }
    fn run(&self, p: &Pctx, line: &Hash) -> Out {
        let vars: Vec<String> = match line.get("Existing_variation") {
            Some(V::S(s)) if crate::perl::truthy(Some(s)) => s.split(',').map(String::from).collect(),
            Some(V::L(l)) if !l.is_empty() => l.clone(),
            _ => return Out::none(),
        };
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        let key = (p.vf as *const _ as usize, p.vf.line_number, p.vf.allele_string.clone(), p.vf.start);
        if st.vf_key.as_ref() != Some(&key) {
            st.vf_key = Some(key);
            st.alts = p.vf.allele_string.split(['/', '|', '\\']).skip(1).map(String::from).collect();
        }
        let cutoff = crate::perl::num(&self.cutoff);
        let mut result: Option<Arc<PHash<Vec<String>>>> = None;
        for var in &vars {
            if let Some((_, r)) = st.cache.iter().find(|(v, _)| v == var) {
                result = Some(r.clone());
                break;
            }
            let vfs = match self.db.variation_features_by_name(var) {
                Ok(Some(v)) => v,
                Ok(None) => continue,
                Err(e) => return Out::Die(format!("{e}\n")),
            };
            let mut linked: PHash<Vec<String>> = PHash::new();
            let mut pushes = 0;
            for vf in &vfs {
                let alt = st.alts.pop_front();
                let vf_alts: Vec<&str> = vf.allele_string.split(['/', '|', '\\']).skip(1).collect();
                if vf.chr == p.vf.chr && alt.as_deref().is_some_and(|a| vf_alts.contains(&a)) {
                    for pop in &self.pops {
                        let c = match crate::vcfcoll::fetch_by_vf(&self.db, &self.colls, vf, pop, MAX_SNP_DISTANCE) {
                            Ok(c) => c,
                            Err(e) => return Out::Die(e),
                        };
                        let mut this = Vec::new();
                        for (n1, n2, r2) in c.ld_values() {
                            if crate::perl::num(&r2) >= cutoff {
                                let other = if n1 == *var { n2 } else { n1 };
                                this.push(format!("{other}:{}", crate::perl::sprintf_f(crate::perl::num(&r2), 3)));
                            }
                        }
                        if !this.is_empty() {
                            linked.insert(&pop.name, this);
                        }
                    }
                }
                if !linked.is_empty() {
                    pushes += 1;
                }
            }
            if pushes > 0 {
                let r = Arc::new(linked);
                for _ in 0..pushes {
                    st.cache.push_back((var.clone(), r.clone()));
                    while st.cache.len() > 50 {
                        st.cache.pop_front();
                    }
                }
                result = Some(r);
                break;
            }
        }
        let Some(r) = result else { return Out::none() };
        let many = r.len() > 1;
        Out::Fields(
            r.iter()
                .map(|(pop, l)| (if many { format!("LinkedVariants_{pop}") } else { "LinkedVariants".to_string() }, V::S(l.join(","))))
                .collect(),
        )
    }
}
