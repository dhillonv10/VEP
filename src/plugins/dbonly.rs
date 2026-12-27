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

/// NearestGene: the nearest genes of the core_type database, by
/// GeneAdaptor::fetch_all_by_outward_search (fetch_all_nearest_by_Feature
/// over growing ranges).
struct NearestGene {
    offline: bool,
    cfg: Config,
    both: bool,
    /// %CONFIG, as rearrange reads it (keys lower case)
    opts: HashMap<String, String>,
    sep: &'static str,
    cache: std::sync::Mutex<HashMap<String, Option<String>>>,
}

fn nearest_gene(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut opts: HashMap<String, String> = [("limit", "1"), ("range", "1000"), ("max_range", "50000")].iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
    let mut both = false;
    for p in &params {
        let mut it = p.split('=');
        let (k, v) = (it.next(), it.next());
        let (Some(k), Some(v)) = (k, v) else {
            return Err(format!("ERROR: Failed to parse parameter {p}\n"));
        };
        if k == "both_directions" {
            both = true;
        } else {
            opts.insert(k.to_ascii_lowercase(), v.to_string());
        }
    }
    let sep = if cfg.s("output_format") == Some("vcf") || cfg.on("vcf") { ":" } else { "|" };
    Ok(Box::new(NearestGene { offline: cfg.on("offline"), cfg: cfg.clone(), both, opts, sep, cache: Default::default() }))
}

/// One candidate of select_nearest.
struct Near {
    id: String,
    dist: Option<i64>,
    adj: Option<i64>,
    len: i64,
}

/// fetch_all_nearest_by_Feature on candidates fetched for a wider range:
/// those overlapping the search region of `range`, then select_nearest.
#[allow(clippy::too_many_arguments)]
fn nearest_by_feature(genes: &[(String, i64, i64, i64)], vs: i64, ve: i64, vstrand: i64, range: i64, o: &NearOpts, circular: Option<i64>) -> Vec<(String, Option<i64>)> {
    let len = ve - vs + 1;
    let (five, three) = if o.upstream {
        (range, -len)
    } else if o.downstream {
        (-len, range)
    } else {
        (range, range)
    };
    let (sshift, eshift) = if vstrand == 1 { (five, three) } else { (three, five) };
    let (mut rs, mut re) = if five == 0 && three == 0 { (vs, ve) } else { (vs - sshift, ve + eshift) };
    // Slice::expand of a circular sequence wraps round its origin
    if let Some(len) = circular {
        let wrap = |x: i64| if x <= 0 { x + len } else if x > len { x - len } else { x };
        if rs <= 0 || rs > len || re <= 0 || re > len {
            rs = wrap(rs);
            re = wrap(re);
        }
    }
    let mut cand: Vec<&(String, i64, i64, i64)> = if rs > re && circular.is_some() {
        genes.iter().filter(|g| g.2 >= rs || g.1 <= re).collect()
    } else {
        genes.iter().filter(|g| g.1 <= re && g.2 >= rs).collect()
    };
    if o.same_strand {
        cand.retain(|g| g.3 == vstrand);
    }
    if o.opposite_strand {
        cand.retain(|g| g.3 != vstrand);
    }
    if (o.upstream && vstrand == 1) || (o.downstream && vstrand == -1) {
        if o.five_prime {
            cand.retain(|g| if g.3 == 1 { g.1 < vs } else { g.2 < vs });
        } else if o.three_prime {
            cand.retain(|g| if g.3 == 1 { g.2 < vs } else { g.1 < vs });
        }
    }
    if (o.downstream && vstrand == 1) || (o.upstream && vstrand == -1) {
        if o.five_prime {
            cand.retain(|g| if g.3 == 1 { g.1 > ve } else { g.2 > ve });
        } else if o.three_prime {
            cand.retain(|g| if g.3 == 1 { g.2 > ve } else { g.1 > ve });
        }
    }
    // select_nearest
    let mid = |s: i64, e: i64| if s > e { e + (s - e) / 2 } else { s + (e - s) / 2 };
    let ref_start = if vs < ve { vs } else { vs - len };
    let ref_end = ve;
    let ref_mid = mid(vs, ve);
    let mut m: Vec<Near> = Vec::new();
    for g in cand {
        let glen = g.2 - g.1 + 1;
        let ns = if g.1 < g.2 { g.1 } else { g.1 - glen };
        let ne = g.2;
        let nm = mid(g.1, g.2);
        if o.not_overlapping && ((ns >= ref_start && ne <= ref_end) || (ne <= ref_end && ne >= ref_start)) {
            continue;
        }
        let (d, adj) = if o.five_prime || o.three_prime {
            let fc = if o.five_prime == (g.3 == 1) { ns } else { ne };
            let r = if ref_start > fc {
                (Some(fc - ref_start), (ne < ref_start).then_some(fc - ref_mid))
            } else if ref_end < fc && ns > ref_end {
                (Some(ref_end - fc), Some(fc - ref_mid))
            } else if ref_start < fc && ref_end > fc {
                (Some(0), Some(fc - ref_mid))
            } else {
                (None, None)
            };
            if r.0.unwrap_or(0) == 0 && r.1.unwrap_or(0) == 0 {
                continue;
            }
            r
        } else if ref_start > ne {
            (Some(ne - ref_start), None)
        } else if ref_end < ns {
            (Some(ns - ref_end), None)
        } else {
            (Some(0), Some(nm - ref_mid))
        };
        if o.not_overlapping && d.unwrap_or(0) == 0 {
            continue;
        }
        m.push(Near { id: g.0.clone(), dist: d, adj, len: glen });
    }
    let a = |x: Option<i64>| x.unwrap_or(0).abs();
    m.sort_by(|x, y| {
        a(x.dist)
            .cmp(&a(y.dist))
            .then(a(x.adj).cmp(&a(y.adj)))
            .then(x.len.cmp(&y.len))
            .then(crate::perl::num(&x.id).partial_cmp(&crate::perl::num(&y.id)).unwrap_or(std::cmp::Ordering::Equal))
    });
    // _discard_excess_features_from_matrix
    let limit = o.limit.max(0) as usize;
    if m.len() > 1 && limit <= m.len() {
        let spares = m.split_off(limit);
        if let Some(t) = m.last().map(|x| x.dist.unwrap_or(0)) {
            for sp in spares {
                if sp.dist.unwrap_or(0) != t {
                    break;
                }
                m.push(sp);
            }
        }
    }
    m.into_iter().map(|x| (x.id, x.dist)).collect()
}

#[derive(Clone, Default)]
struct NearOpts {
    limit: i64,
    range: i64,
    max_range: i64,
    upstream: bool,
    downstream: bool,
    same_strand: bool,
    opposite_strand: bool,
    not_overlapping: bool,
    five_prime: bool,
    three_prime: bool,
}

impl NearestGene {
    fn near_opts(&self) -> NearOpts {
        let t = |k: &str| crate::perl::truthy(self.opts.get(k).map(String::as_str));
        let n = |k: &str| self.opts.get(k).map(|v| crate::perl::num(v) as i64).unwrap_or(0);
        NearOpts {
            limit: n("limit"),
            range: n("range"),
            max_range: n("max_range"),
            upstream: t("upstream"),
            downstream: t("downstream"),
            same_strand: t("same_strand"),
            opposite_strand: t("opposite_strand"),
            not_overlapping: t("not_overlapping"),
            five_prime: t("five_prime"),
            three_prime: t("three_prime"),
        }
    }

    /// fetch_all_by_outward_search
    fn outward(&self, db: &crate::dbmode::DbMode, chr: &str, vs: i64, ve: i64, o: &NearOpts) -> Result<Vec<(String, Option<i64>)>, String> {
        let limit = if o.limit == 0 { 1 } else { o.limit };
        let start = if o.range == 0 { 1000 } else { o.range };
        let max = if o.max_range == 0 { 10000 } else { o.max_range };
        if start >= max {
            return Ok(vec![]);
        }
        // every range the search can reach, fetched once
        let top = start * ((max + start - 1) / start).max(1);
        let circular = db.circular_length(chr);
        let genes = match circular {
            Some(len) => db.genes_overlapping(chr, 1, len)?,
            None => db.genes_overlapping(chr, vs - top - 1, ve + top + 1)?,
        };
        let o = NearOpts { limit, ..o.clone() };
        let mut cur = start;
        let mut factor = 1;
        let mut res = Vec::new();
        while (res.len() as i64) < limit && cur < max {
            cur = start * factor;
            res = nearest_by_feature(&genes, vs, ve, 1, cur, &o, circular);
            factor += 1;
        }
        Ok(res)
    }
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
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if self.offline {
            return Out::Die("ERROR: the plugin NearestGene does not work in --offline mode\n".into());
        }
        let vf = p.vf;
        let key = format!("{}:{}-{}", vf.chr, vf.start, vf.end);
        let cached = self.cache.lock().unwrap().get(&key).cloned();
        let val = match cached {
            Some(v) => v,
            None => {
                let Ok(db) = crate::dbmode::DbMode::shared(&self.cfg) else {
                    return Out::Die("ERROR: Could not get gene adaptor\n".into());
                };
                let o = self.near_opts();
                let mut result: Vec<String> = Vec::new();
                if self.both {
                    if o.downstream {
                        return Out::Error("Do not specify both -upstream and -downstream. This is the same as no arguments".into());
                    }
                    for (up, down) in [(true, false), (false, true)] {
                        let oo = NearOpts { limit: 1, upstream: up || o.upstream, downstream: down, ..o.clone() };
                        if oo.upstream && oo.downstream {
                            return Out::Error("Do not specify both -upstream and -downstream. This is the same as no arguments".into());
                        }
                        match self.outward(&db, &vf.chr, vf.start, vf.end, &oo) {
                            Ok(r) => result.extend(r.into_iter().map(|(g, d)| format!("{g}{}{}", self.sep, d.map(|x| x.to_string()).unwrap_or_default()))),
                            Err(e) => return Out::Die(format!("{e}\n")),
                        }
                    }
                } else {
                    if o.upstream && o.downstream {
                        return Out::Error("Do not specify both -upstream and -downstream. This is the same as no arguments".into());
                    }
                    match self.outward(&db, &vf.chr, vf.start, vf.end, &o) {
                        Ok(r) => result.extend(r.into_iter().map(|(g, _)| g)),
                        Err(e) => return Out::Die(format!("{e}\n")),
                    }
                }
                let v = (!result.is_empty()).then(|| result.join(","));
                self.cache.lock().unwrap().insert(key, v.clone());
                v
            }
        };
        match val {
            Some(v) if crate::perl::truthy(Some(&v)) => Out::one("NearestGene", v),
            _ => Out::none(),
        }
    }
}

// ------------------------------------------------------------- SameCodon

/// SameCodon 3.0: the known variants of the variation database in the
/// codons of the variant (variants at neither of its ends).
struct SameCodon {
    offline: bool,
    cfg: Config,
}

fn same_codon(cfg: &Config, _: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Ok(Box::new(SameCodon { offline: cfg.on("offline"), cfg: cfg.clone() }))
}

impl Plugin for SameCodon {
    fn name(&self) -> &str {
        "SameCodon"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("SameCodon".into(), "Existing variant IDs that fall in the same codon".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if self.offline {
            return Out::Die("A connection to the database is required to use the plugin SameCodon\n".into());
        }
        let Some(t) = p.transcript() else { return Out::none() };
        let (Some(ps), Some(pe)) = (p.a.r.translation_start, p.a.r.translation_end) else { return Out::none() };
        let coords = t.pep2genomic(ps, pe);
        if coords.is_empty() || coords.iter().any(|c| c.2) {
            return Out::none();
        }
        let Ok(db) = crate::dbmode::DbMode::shared(&self.cfg) else {
            return Out::Die("A connection to the database is required to use the plugin SameCodon\n".into());
        };
        let vf = p.vf;
        let mut out = Vec::new();
        let len = db.core.region(&vf.chr).map(|r| r.length).unwrap_or(i64::MAX);
        for (s, e, _) in coords {
            // sub_Slice gives undef outside the chromosome
            if s < 1 || s > len || e < s || e > len {
                return Out::Error("Bio::EnsEMBL::Slice arg expected".into());
            }
            let vfs = match db.variants_overlapping(&vf.chr, s, e) {
                Ok(v) => v,
                Err(e) => return Out::Die(format!("{e}\n")),
            };
            for (name, a, b) in vfs {
                // genomic2cds always gives at least a gap
                if name != vf.variation_name.as_deref().unwrap_or("") && a != vf.start && b != vf.end {
                    out.push(name);
                }
            }
        }
        if out.is_empty() {
            return Out::none();
        }
        Out::one("SameCodon", out.join(","))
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

pub fn registry_exception(species: &str, plugin: &str) -> String {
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
    let db = crate::dbmode::DbMode::shared(cfg)?;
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
