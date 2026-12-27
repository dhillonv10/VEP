//! FlagLRG, and plugins that query the Ensembl databases at run time
//! (NearestGene, SameCodon, RefSeqHGVS): offline they fail as VEP's do.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::HashMap;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("FlagLRG", flag_lrg), ("NearestGene", nearest_gene), ("SameCodon", same_codon), ("RefSeqHGVS", refseq_hgvs)]
}

// --------------------------------------------------------------- FlagLRG

struct FlagLrg {
    header: String,
    map: HashMap<String, String>,
}

/// One Text::CSV (sep_char tab) record: None on a parse error.
fn csv_fields(line: &str) -> Option<Vec<String>> {
    let mut out = Vec::new();
    let b: Vec<char> = line.chars().collect();
    let mut i = 0;
    loop {
        let mut f = String::new();
        if i < b.len() && b[i] == '"' {
            i += 1;
            loop {
                if i >= b.len() {
                    return None;
                }
                if b[i] == '"' {
                    if i + 1 < b.len() && b[i + 1] == '"' {
                        f.push('"');
                        i += 2;
                        continue;
                    }
                    i += 1;
                    break;
                }
                f.push(b[i]);
                i += 1;
            }
            if i < b.len() && b[i] != '\t' {
                return None;
            }
        } else {
            while i < b.len() && b[i] != '\t' {
                if b[i] == '"' {
                    return None;
                }
                f.push(b[i]);
                i += 1;
            }
        }
        out.push(f);
        if i >= b.len() {
            break;
        }
        i += 1;
    }
    Some(out)
}

fn flag_lrg(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let file = params.first().cloned().unwrap_or_default();
    if file.is_empty() || !std::path::Path::new(&file).exists() {
        return Err(format!("ERROR: FlagLRG {file} not found\n"));
    }
    let text = std::fs::read(&file).map_err(|e| crate::perl::errno_text(&e))?;
    let text = String::from_utf8_lossy(&text);
    let mut lines = text.split_inclusive('\n').map(|l| l.strip_suffix('\n').unwrap_or(l));
    let strip = |l: &str| {
        let l = l.strip_prefix('#').map(|x| x.trim_start_matches([' ', '\t', '\r', '\x0B', '\x0C', '\n'])).unwrap_or(l);
        l.to_string()
    };
    let header = strip(lines.next().unwrap_or(""));
    let cols = csv_fields(&strip(lines.next().unwrap_or(""))).unwrap_or_default();
    let mut map = HashMap::new();
    for l in lines {
        let l = l.strip_suffix('\r').unwrap_or(l);
        let Some(f) = csv_fields(l) else {
            eprintln!("# CSV_XS ERROR: 2034 - EIF - Loose unescaped quote");
            break;
        };
        let get = |k: &str| cols.iter().rposition(|c| c == k).and_then(|i| f.get(i)).cloned().unwrap_or_default();
        let lrg = format!("{}{}", get("LRG"), get("LRG_TRANSCRIPT"));
        for k in ["REFSEQ_TRANSCRIPT", "ENSEMBL_TRANSCRIPT"] {
            let t = get(k);
            if t != "-" {
                map.insert(t, lrg.clone());
            }
        }
    }
    Ok(Box::new(FlagLrg { header, map }))
}

impl Plugin for FlagLrg {
    fn name(&self) -> &str {
        "FlagLRG"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("FlagLRG".into(), self.header.clone())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        let mut id = tr.id.clone();
        let versioned = id.rsplit_once('.').is_some_and(|(_, v)| !v.is_empty() && v.bytes().all(|c| c.is_ascii_digit()));
        if !versioned {
            id = format!("{id}.{}", tr.version.clone().unwrap_or_default());
        }
        match self.map.get(&id) {
            Some(l) => Out::Fields(vec![("FlagLRG".into(), V::S(l.clone()))]),
            None => Out::none(),
        }
    }
}

// ----------------------------------------------------------- NearestGene

struct NearestGene {
    offline: bool,
}

fn nearest_gene(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    for p in &params {
        let mut it = p.split('=');
        let (k, v) = (it.next(), it.next());
        if k.is_none() || v.is_none() {
            return Err(format!("ERROR: Failed to parse parameter {p}\n"));
        }
    }
    Ok(Box::new(NearestGene { offline: cfg.on("offline") }))
}

impl Plugin for NearestGene {
    fn name(&self) -> &str {
        "NearestGene"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("NearestGene".into(), "Ensembl identifier of nearest gene".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Intergenic", "MotifFeature", "RegulatoryFeature"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["BaseVariationFeature"]
    }
    fn run(&self, _: &Pctx, _: &Hash) -> Out {
        if self.offline {
            return Out::Die("ERROR: the plugin NearestGene does not work in --offline mode\n".into());
        }
        Out::Die("ERROR: Could not get gene adaptor\n".into())
    }
}

// ------------------------------------------------------------- SameCodon

struct SameCodon {
    offline: bool,
}

fn same_codon(cfg: &Config, _: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Ok(Box::new(SameCodon { offline: cfg.on("offline") }))
}

impl Plugin for SameCodon {
    fn name(&self) -> &str {
        "SameCodon"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("SameCodon".into(), "Existing variant IDs that fall in the same codon".into())]
    }
    fn run(&self, _: &Pctx, _: &Hash) -> Out {
        if self.offline {
            return Out::Die("A connection to the database is required to use the plugin SameCodon\n".into());
        }
        Out::Die("A connection to the database is required to use the plugin SameCodon\n".into())
    }
}

// ------------------------------------------------------------- RefSeqHGVS

/// RefSeqHGVS 2.3: HGVSc and HGVSp with the accessions of the RefSeq (NM_)
/// transcripts of the otherfeatures database that have exactly the CDS and
/// the coding exons of the Ensembl transcript. The plugin as VEP 115 ships
/// it calls TranscriptVariationAllele::hgvs_coding, which the API no longer
/// has, so it only warns; this does what it means to, with hgvs_transcript.
struct RefSeqHgvs {
    db: std::sync::Arc<crate::dbmode::DbMode>,
    /// %mt_cache: Ensembl stable id -> (NM_ id, translation stable id)
    cache: std::sync::Mutex<HashMap<String, std::sync::Arc<Vec<(String, Option<String>)>>>>,
}

fn registry_exception(species: &str, plugin: &str) -> String {
    eprintln!(
        "\n-------------------- WARNING ----------------------\nMSG: {species} is not a valid species name (check DB and API version)\nFILE: Bio/EnsEMBL/Registry.pm LINE: 1324\nCALLED BY: Bio/EnsEMBL/Registry.pm  LINE: 1099\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------",
        crate::runner::localtime_string(),
        crate::of::API_VERSION
    );
    format!(
        "\n-------------------- EXCEPTION --------------------\nMSG: Can not find internal name for species '{species}'\nSTACK Bio::EnsEMBL::Registry::get_adaptor\nSTACK {plugin}::new\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
        crate::runner::localtime_string(),
        crate::of::API_VERSION
    )
}

/// The species a registry name stands for, as Registry::get_alias finds it
/// among the species VEP loaded (none offline; with --database or an online
/// cache, only the run's species, or those of --registry).
pub fn registry_species(cfg: &Config, name: &str) -> Option<String> {
    if !(cfg.on("database") || (cfg.on("cache") && !cfg.on("offline"))) {
        return None;
    }
    let run = crate::dbmode::species_alias(cfg.str_or("species", "homo_sapiens"));
    if let Some(f) = cfg.s("registry") {
        let reg = crate::registry::Registry::load(f).ok()?;
        return reg.species(name).map(String::from);
    }
    (crate::dbmode::species_alias(name) == run || name.eq_ignore_ascii_case(&run)).then_some(run)
}

fn refseq_hgvs(cfg: &Config, _params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let run = cfg.s("registry").and_then(|f| crate::registry::Registry::load(f).ok()).and_then(|r| r.species(cfg.str_or("species", "homo_sapiens")).map(String::from)).unwrap_or_else(|| crate::dbmode::species_alias(cfg.str_or("species", "homo_sapiens")));
    match registry_species(cfg, "Human") {
        Some(s) if s == run => {}
        Some(_) => return Err("Failed to create transcript adaptor in human otherfeatures database\n".into()),
        None => return Err(registry_exception("Human", "RefSeqHGVS")),
    }
    let db = std::sync::Arc::new(crate::dbmode::DbMode::connect(cfg)?);
    if db.ofeat.is_none() {
        return Err("Failed to create transcript adaptor in human otherfeatures database\n".into());
    }
    Ok(Box::new(RefSeqHgvs { db, cache: Default::default() }))
}

/// __tx_exon_str: the coding parts of the exons, in transcript order.
fn tx_exon_str(t: &crate::transcript::Transcript) -> String {
    let Some(c) = &t.coding else { return String::new() };
    t.exons
        .iter()
        .filter(|e| e.end >= c.region_start && e.start <= c.region_end)
        .map(|e| format!("[{},{}]", e.start.max(c.region_start), e.end.min(c.region_end)))
        .collect::<Vec<_>>()
        .join(",")
}

impl RefSeqHgvs {
    fn mappable(&self, t: &crate::transcript::Transcript, cds: &str) -> std::sync::Arc<Vec<(String, Option<String>)>> {
        if let Some(v) = self.cache.lock().unwrap().get(&t.id) {
            return v.clone();
        }
        let v = std::sync::Arc::new(if cds.is_empty() { vec![] } else { self.find(t, cds) });
        self.cache.lock().unwrap().insert(t.id.clone(), v.clone());
        v
    }

    fn find(&self, t: &crate::transcript::Transcript, cds: &str) -> Vec<(String, Option<String>)> {
        let Some(of) = &self.db.ofeat else { return vec![] };
        let exon_str = tx_exon_str(t);
        let nm = regex::Regex::new(r"^NM_\d+\.\d+$").unwrap();
        let seq = of.chrom_seq(&t.chrom);
        let mut seen = std::collections::HashSet::new();
        let mut out = Vec::new();
        for (ot, tl) in self.db.ofeat_overlapping(&t.chrom, t.start, t.end) {
            if !seen.insert(ot.id.clone()) || !nm.is_match(&ot.id) {
                continue;
            }
            let ocds = match ot.cache.as_ref().and_then(|c| c.translateable_seq.clone()) {
                Some(s) if ot.coding.is_some() => s,
                _ => match (&seq, ot.coding.is_some()) {
                    (Some(sq), true) => ot.build_seqs(sq, false).translateable,
                    _ => String::new(),
                },
            };
            if ocds != cds || tx_exon_str(&ot) != exon_str {
                continue;
            }
            out.push((ot.id.clone(), tl));
        }
        out
    }
}

/// __subst_hgvs_ac
fn subst_ac(hgvs: &str, ac: &str) -> String {
    match hgvs.find(':') {
        Some(i) if i > 0 => format!("{ac}:{}", &hgvs[i + 1..]),
        _ => hgvs.to_string(),
    }
}

impl Plugin for RefSeqHgvs {
    fn name(&self) -> &str {
        "RefSeqHGVS"
    }
    fn needs(&self) -> super::Needs {
        super::Needs { hgvs: true }
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("HGVSc-RefSeq".into(), "HGVSc using RefSeq transcripts accessions".into()),
            ("HGVSp-RefSeq".into(), "HGVSp using RefSeq protein accessions".into()),
        ]
    }
    fn run(&self, p: &Pctx, _line: &Hash) -> Out {
        let Some((c, ti)) = p.tr else { return Out::none() };
        let t = &c.index.transcripts[ti];
        let cds = if t.coding.is_some() { c.tr_seqs(ti).translateable.clone() } else { String::new() };
        let maps = self.mappable(t, &cds);
        let mut out = Vec::new();
        if let Some(h) = p.hgvs_transcript() {
            let v: Vec<String> = maps.iter().map(|(ac, _)| subst_ac(h, ac)).collect();
            if !v.is_empty() {
                out.push(("HGVSc-RefSeq".to_string(), V::S(v.join(";"))));
            }
        }
        if let Some(h) = p.hgvs_protein_call(false) {
            let v: Vec<String> = maps.iter().filter_map(|(_, pr)| pr.as_ref()).map(|ac| subst_ac(&h, ac)).collect();
            if !v.is_empty() {
                out.push(("HGVSp-RefSeq".to_string(), V::S(v.join(";"))));
            }
        }
        Out::Fields(out)
    }
}
