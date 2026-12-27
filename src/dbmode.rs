//! `--database`: annotation read from Ensembl core and variation databases
//! (AnnotationSource::Database::{Transcript,Variation}). The databases are
//! either on a MySQL server, as with Perl VEP (ensembldb.ensembl.org by
//! default), or local copies made by `vep-rs db install`, which are used
//! when no --host is given.

use crate::cache::PredMatrix;
use crate::colocated::Existing;
use crate::config::Config;
use crate::dbcore::{Core, LoadOpts};
use crate::sql::{mysql_databases, Db, Mysql, MysqlOpts, Sqlite, Val};
use std::collections::{HashMap, HashSet, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// AnnotationSource::Database cache_region_size
pub const REGION_SIZE: i64 = 50000;

impl std::fmt::Debug for DbMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "DbMode({} on {})", self.core_name, self.host)
    }
}

/// Database::Variation @VAR_CACHE_COLS
const VAR_COLS: &[&str] = &["variation_name", "failed", "somatic", "start", "end", "allele_string", "strand", "clin_sig", "phenotype_or_disease"];

pub struct DbMode {
    /// the variation adaptor's include_failed_variations: the ID and CAid
    /// parsers set it and restore it only on success, so after a lookup
    /// that warns it stays on (for the API's queries: --check_svs)
    pub include_failed: std::sync::atomic::AtomicBool,
    pub core: Arc<Core>,
    /// the otherfeatures database (RefSeq transcripts), for --refseq and
    /// --merged
    pub ofeat: Option<Arc<Core>>,
    pub var: Option<Arc<dyn Db>>,
    /// the regulation (funcgen) database, for --regulatory
    pub fg: Option<Arc<dyn Db>>,
    /// binding matrices by dbID
    matrices: Mutex<HashMap<i64, Arc<crate::regfeat::BindingMatrix>>>,
    /// the host named in the output header ("Connected to X on HOST")
    pub host: String,
    pub core_name: String,
    /// a local copy: its file (for the freshness check)
    pub local_core: Option<PathBuf>,
    pub opts: LoadOpts,
    pub sift: bool,
    pub polyphen: bool,
    pheno_genes: HashSet<String>,
    preds: Mutex<VecDeque<(String, Arc<HashMap<String, PredMatrix>>)>>,
    /// variation seq_region ids, for names the core does not resolve
    var_sr: HashMap<String, i64>,
    var_sr_names: HashMap<i64, String>,
    phenotype_attrib_id: i64,
    clinvar_source: Option<i64>,
    var_regions: Mutex<VecDeque<((String, i64), Arc<Vec<Existing>>)>>,
    /// regions built for input parsers' transcript lookups
    tr_regions: Mutex<VecDeque<((String, i64, bool), Arc<Vec<crate::transcript::Transcript>>)>>,
    /// source versions for the header (Database::Transcript/Variation info)
    pub version_data: Vec<(String, String)>,
}

/// Species names for the common aliases Perl's registry knows from each
/// core database's species.alias meta entries.
pub fn species_alias(s: &str) -> String {
    let l = s.to_ascii_lowercase();
    let m = match l.as_str() {
        "human" | "hsapiens" | "homo_sapiens" => "homo_sapiens",
        "mouse" | "mmusculus" => "mus_musculus",
        "rat" | "rnorvegicus" => "rattus_norvegicus",
        "zebrafish" | "drerio" => "danio_rerio",
        "chicken" | "ggallus" => "gallus_gallus",
        "pig" | "sscrofa" => "sus_scrofa",
        "cow" | "btaurus" => "bos_taurus",
        "dog" | "cfamiliaris" => "canis_lupus_familiaris",
        "horse" | "ecaballus" => "equus_caballus",
        "sheep" | "oaries" => "ovis_aries",
        "macaque" | "mmulatta" => "macaca_mulatta",
        "chimp" | "chimpanzee" | "ptroglodytes" => "pan_troglodytes",
        "fly" | "fruitfly" | "dmelanogaster" => "drosophila_melanogaster",
        "worm" | "celegans" => "caenorhabditis_elegans",
        "yeast" | "scerevisiae" => "saccharomyces_cerevisiae",
        _ => return l,
    };
    m.to_string()
}

fn i(v: &Val) -> i64 {
    v.int().unwrap_or(0)
}

/// The newest database of `group` for `species` among a server's names.
fn pick(names: &[String], species: &str, group: &str, version: &str) -> Option<String> {
    let prefix = format!("{species}_{group}_");
    let mut c: Vec<&String> = names
        .iter()
        .filter(|n| n.starts_with(&prefix))
        .filter(|n| {
            // {sp}_{group}_{ver}_{asm} or {sp}_{group}_{eg}_{ver}_{asm}
            let rest: Vec<&str> = n[prefix.len()..].split('_').collect();
            (rest.len() == 2 && rest[0] == version) || (rest.len() == 3 && rest[1] == version)
        })
        .collect();
    c.sort();
    c.last().map(|s| s.to_string())
}

type Conns = (Arc<dyn Db>, Option<Arc<dyn Db>>, Option<Arc<dyn Db>>, Option<Arc<dyn Db>>, String, Option<PathBuf>);

/// The databases a registry file gives a species: its own DBAdaptors
/// first, then those of its load_registry_from_db servers.
fn registry_conns(reg: &crate::registry::Registry, species: &str, version: &str) -> Result<Conns, String> {
    let open_db = |d: &crate::registry::RegDb| -> Result<Arc<dyn Db>, String> {
        if d.driver == "sqlite" {
            return Ok(Arc::new(Sqlite::open(std::path::Path::new(&d.dbname), &d.dbname)?));
        }
        let o = MysqlOpts { host: d.host.clone(), port: d.port, user: d.user.clone(), password: d.pass.clone(), db: Some(d.dbname.clone()) };
        Ok(Arc::new(Mysql::open(&o)?))
    };
    let mut server_names: Vec<Option<Vec<String>>> = vec![None; reg.servers.len()];
    let mut find = |group: &str| -> Result<Option<(Arc<dyn Db>, String)>, String> {
        if let Some(d) = reg.db(species, group) {
            return Ok(Some((open_db(d)?, d.host.clone())));
        }
        for (i, s) in reg.servers.iter().enumerate() {
            let o = MysqlOpts { host: s.host.clone(), port: s.port, user: s.user.clone(), password: s.pass.clone(), db: None };
            if server_names[i].is_none() {
                server_names[i] = Some(
                    mysql_databases(&o, &format!("{species}_"))
                        .map_err(|e| format!("ERROR: Could not connect to database server {}:{}: {e}", o.host, o.port))?,
                );
            }
            let v = s.db_version.as_deref().unwrap_or(version);
            if let Some(n) = pick(server_names[i].as_ref().unwrap(), species, group, v) {
                let o = MysqlOpts { db: Some(n), ..o };
                return Ok(Some((Arc::new(Mysql::open(&o)?) as Arc<dyn Db>, s.host.clone())));
            }
        }
        Ok(None)
    };
    let (core, host) = find("core")?.ok_or_else(|| format!("ERROR: No core database for species {species} in the registry file"))?;
    let var = find("variation")?.map(|x| x.0);
    let fg = find("funcgen")?.map(|x| x.0);
    let of = find("otherfeatures")?.map(|x| x.0);
    Ok((core, var, fg, of, host, None))
}

static SHARED: std::sync::OnceLock<Arc<DbMode>> = std::sync::OnceLock::new();

impl DbMode {
    /// The run's connections (VEP's one registry), made on first use and
    /// shared by the annotation sources, the input parsers and plugins.
    pub fn shared(cfg: &Config) -> Result<Arc<DbMode>, String> {
        if let Some(d) = SHARED.get() {
            return Ok(d.clone());
        }
        let d = Arc::new(DbMode::connect(cfg)?);
        Ok(SHARED.get_or_init(|| d).clone())
    }

    /// The shared connections, if made.
    pub fn shared_if_open() -> Option<Arc<DbMode>> {
        SHARED.get().cloned()
    }

    /// GeneAdaptor::fetch_all_by_Slice of the core_type database: current
    /// genes overlapping a span, as (stable_id, start, end, strand).
    pub fn genes_overlapping(&self, chr: &str, start: i64, end: i64) -> Result<Vec<(String, i64, i64, i64)>, String> {
        let core = match (&self.ofeat, self.opts.otherfeatures) {
            (Some(o), true) => o.clone(),
            _ => self.core.clone(),
        };
        core.genes_overlapping(chr, start, end)
    }

    /// The length of a circular chromosome of the core database.
    pub fn circular_length(&self, chr: &str) -> Option<i64> {
        self.core.circular_length(chr)
    }

    /// VariationFeatureAdaptor::fetch_all_by_Slice: the germline variants
    /// overlapping a span, failed ones left out unless the adaptor
    /// includes them, as (name, start, end).
    pub fn variants_overlapping(&self, chr: &str, start: i64, end: i64) -> Result<Vec<(String, i64, i64)>, String> {
        let (Some(v), Some(sr)) = (self.var.clone(), self.var_region_id(chr)) else { return Ok(vec![]) };
        let failed = if self.include_failed.load(std::sync::atomic::Ordering::Relaxed) {
            ""
        } else {
            " AND NOT EXISTS (SELECT 1 FROM failed_variation fv WHERE fv.variation_id = vf.variation_id)"
        };
        let rows = v.query(
            &format!(
                "SELECT vf.variation_name, vf.seq_region_start, vf.seq_region_end FROM variation_feature vf \
                 WHERE vf.seq_region_id = ? AND vf.seq_region_start <= ? AND vf.seq_region_end >= ? AND vf.somatic = 0{failed}{}",
                v.order_by("vf.seq_region_start, vf.variation_feature_id")
            ),
            &[Val::Int(sr), Val::Int(end), Val::Int(start)],
        )?;
        Ok(rows.iter().map(|r| (r[0].text().unwrap_or_default(), i(&r[1]), i(&r[2]))).collect())
    }

    pub fn connect(cfg: &Config) -> Result<DbMode, String> {
        let registry = match cfg.s("registry") {
            Some(f) => Some(crate::registry::Registry::load(f)?),
            None => None,
        };
        let species = match registry.as_ref().and_then(|r| r.species(cfg.str_or("species", "homo_sapiens"))) {
            Some(s) => s.to_string(),
            None => species_alias(cfg.str_or("species", "homo_sapiens")),
        };
        let version = cfg.s("db_version").unwrap_or(crate::of::API_VERSION).to_string();
        // a registry file names the databases: no local copy is looked for
        let host_given = cfg.on("_host_given") || registry.is_some();
        let dir = PathBuf::from(cfg.str_or("dir", "."));
        let mut local = None;
        if !host_given {
            let inst = crate::ensdb::installed(&dir);
            let want = cfg.s("db_version").and_then(|v| v.parse::<u32>().ok());
            let core = inst
                .iter()
                .filter(|(_, m)| m.species == species && m.group == "core" && want.is_none_or(|w| m.release == w))
                .max_by_key(|(_, m)| m.release);
            if let Some((p, m)) = core {
                let var = inst.iter().find(|(_, v)| v.species == species && v.group == "variation" && v.release == m.release);
                let fg = inst.iter().find(|(_, v)| v.species == species && v.group == "funcgen" && v.release == m.release);
                let of = inst.iter().find(|(_, v)| v.species == species && v.group == "otherfeatures" && v.release == m.release);
                local = Some((
                    p.clone(),
                    m.db_name.clone(),
                    var.map(|(p, v)| (p.clone(), v.db_name.clone())),
                    fg.map(|(p, v)| (p.clone(), v.db_name.clone())),
                    of.map(|(p, v)| (p.clone(), v.db_name.clone())),
                ));
            }
        }
        let (core_db, var_db, fg_db, of_db, host, local_core): Conns = match (local, registry) {
            (_, Some(reg)) => registry_conns(&reg, &species, &version)?,
            (Some((cp, cn, var, fg, of)), None) => {
                let core: Arc<dyn Db> = Arc::new(Sqlite::open(&cp, &cn)?);
                let var = match var {
                    Some((vp, vn)) => Some(Arc::new(Sqlite::open(&vp, &vn)?) as Arc<dyn Db>),
                    None => None,
                };
                let fg = match fg {
                    Some((fp, fname)) => Some(Arc::new(Sqlite::open(&fp, &fname)?) as Arc<dyn Db>),
                    None => None,
                };
                let of = match of {
                    Some((op, oname)) => Some(Arc::new(Sqlite::open(&op, &oname)?) as Arc<dyn Db>),
                    None => None,
                };
                (core, var, fg, of, "local".to_string(), Some(cp))
            }
            (None, None) => {
                let mut o = MysqlOpts {
                    host: cfg.str_or("host", "ensembldb.ensembl.org").to_string(),
                    port: cfg.str_or("port", "3306").parse().map_err(|_| "ERROR: --port must be a number".to_string())?,
                    user: cfg.str_or("user", "anonymous").to_string(),
                    password: cfg.str_or("password", "").to_string(),
                    db: None,
                };
                let names = mysql_databases(&o, &format!("{species}_"))
                    .map_err(|e| format!("ERROR: Could not connect to database server {}:{}: {e}", o.host, o.port))?;
                let core = pick(&names, &species, "core", &version).ok_or_else(|| {
                    let mut m = format!("ERROR: No core database for species {species} version {version} on {}:{}", o.host, o.port);
                    if !host_given {
                        m.push_str(&format!(
                            "\n\nNo local copy was found in {} either; make one with: vep-rs db install --species {species}",
                            crate::ensdb::db_dir(&dir).display()
                        ));
                    }
                    m
                })?;
                if cfg.s("db_version").is_some() && !names.iter().any(|n| n.contains(&version)) {
                    eprintln!("WARNING: No database names in {}:{} contain version {version}", o.host, o.port);
                }
                o.db = Some(core.clone());
                let core_db: Arc<dyn Db> = Arc::new(Mysql::open(&o)?);
                let var_db = match pick(&names, &species, "variation", &version) {
                    Some(v) => {
                        o.db = Some(v);
                        Some(Arc::new(Mysql::open(&o)?) as Arc<dyn Db>)
                    }
                    None => None,
                };
                let fg_db = match pick(&names, &species, "funcgen", &version) {
                    Some(v) => {
                        o.db = Some(v);
                        Some(Arc::new(Mysql::open(&o)?) as Arc<dyn Db>)
                    }
                    None => None,
                };
                let of_db = match pick(&names, &species, "otherfeatures", &version) {
                    Some(v) => {
                        o.db = Some(v);
                        Some(Arc::new(Mysql::open(&o)?) as Arc<dyn Db>)
                    }
                    None => None,
                };
                (core_db, var_db, fg_db, of_db, o.host.clone(), None)
            }
        };
        let core = Arc::new(Core::open(core_db, None)?);
        let core_name = core.db.name().to_string();
        // the RefSeq transcripts' database; its sequence is the core's (dnadb)
        let ofeat = match of_db {
            Some(d) => Some(Arc::new(Core::open(d, Some(core.clone()))?)),
            None => None,
        };
        let opts = LoadOpts {
            uniprot: cfg.on("uniprot"),
            protein: cfg.on("protein"),
            xref_refseq: cfg.on("xref_refseq"),
            domains: cfg.on("domains"),
            otherfeatures: cfg.s("core_type") == Some("otherfeatures"),
            merged: cfg.on("merged"),
            no_prefetch: cfg.on("no_prefetch"),
            raw: false,
        };
        let mut d = DbMode {
            include_failed: Default::default(),
            core,
            ofeat,
            var: var_db,
            fg: fg_db,
            matrices: Mutex::new(HashMap::new()),
            host,
            core_name,
            local_core,
            opts,
            sift: cfg.on("sift"),
            polyphen: cfg.on("polyphen"),
            pheno_genes: HashSet::new(),
            preds: Mutex::new(VecDeque::new()),
            var_sr: HashMap::new(),
            var_sr_names: HashMap::new(),
            phenotype_attrib_id: 0,
            clinvar_source: None,
            var_regions: Mutex::new(VecDeque::new()),
            tr_regions: Mutex::new(VecDeque::new()),
            version_data: Vec::new(),
        };
        d.load_variation_meta()?;
        d.version_data = d.info(cfg)?;
        Ok(d)
    }

    fn load_variation_meta(&mut self) -> Result<(), String> {
        let Some(v) = self.var.clone() else { return Ok(()) };
        // seq_region_cache: the last row of a name wins, as in Perl
        for r in v.query(&format!("SELECT s.seq_region_id, s.name FROM seq_region s{}", v.natural_order("s")), &[])? {
            let (id, name) = (i(&r[0]), r[1].text().unwrap_or_default());
            self.var_sr.insert(name.clone(), id);
            self.var_sr_names.insert(id, name);
        }
        self.phenotype_attrib_id = v
            .query("SELECT attrib_id FROM attrib WHERE value = 'Phenotype_or_Disease'", &[])?
            .first()
            .map(|r| i(&r[0]))
            .unwrap_or(0);
        self.clinvar_source = v.query("SELECT source_id FROM source WHERE name = 'ClinVar'", &[])?.last().map(|r| i(&r[0]));
        // PhenotypeFeatureAdaptor::fetch_all_by_Gene: significant
        // associations of any phenotype class
        for r in v.query(
            "SELECT DISTINCT pf.object_id FROM phenotype_feature pf JOIN phenotype p ON p.phenotype_id = pf.phenotype_id \
             WHERE pf.type = 'Gene' AND pf.is_significant = 1 AND p.class_attrib_id IN \
             (SELECT a.attrib_id FROM attrib a JOIN attrib_type t ON t.attrib_type_id = a.attrib_type_id WHERE t.code = 'phenotype_type')",
            &[],
        )? {
            if let Some(g) = r[0].text() {
                self.pheno_genes.insert(g);
            }
        }
        Ok(())
    }

    /// Database::Transcript::info and Database::Variation::info, with
    /// check_sift_polyphen.
    fn info(&mut self, cfg: &Config) -> Result<Vec<(String, String)>, String> {
        let mut info: Vec<(String, String)> = Vec::new();
        let set = |info: &mut Vec<(String, String)>, k: &str, v: String| match info.iter_mut().find(|(x, _)| x == k) {
            Some(e) => e.1 = v,
            None => info.push((k.to_string(), v)),
        };
        for key in ["assembly.name", "gencode.version", "genebuild.initial_release_date", "genebuild.version"] {
            if let Some(v) = self.core.meta(key).first() {
                set(&mut info, key.split('.').next().unwrap(), v.to_string());
            }
        }
        if let Some(v) = self.var.clone() {
            for (tool, on) in [("sift", self.sift), ("polyphen", self.polyphen)] {
                if !on {
                    continue;
                }
                let rows = v.query("SELECT meta_value FROM meta WHERE meta_key = ?", &[Val::Text(format!("{tool}_version"))])?;
                if let Some(x) = rows.first().and_then(|r| r[0].text()) {
                    set(&mut info, tool, x);
                }
            }
            // Database::Variation::info: that source exists with --check_existing
            for src in ["dbSNP", "COSMIC", "ClinVar", "ESP", "HGMD-PUBLIC"].into_iter().filter(|_| cfg.on("check_existing")) {
                let rows = v.query("SELECT version FROM source WHERE name = ?", &[Val::Text(src.into())])?;
                if let Some(x) = rows.first().and_then(|r| r[0].text()).filter(|x| !x.is_empty() && x != "0") {
                    set(&mut info, src, x);
                }
            }
        }
        // the RefSeq source (core_type otherfeatures, or the second source
        // of --merged): the version of its import analysis
        if self.opts.otherfeatures || self.opts.merged {
            if let Some(of) = &self.ofeat {
                let assembly = info.iter().find(|(k, _)| k == "assembly").map(|(_, v)| v.as_str()).unwrap_or("");
                let logic = if assembly.contains("GRCh37") { "refseq_import_grch38" } else { "refseq_import" };
                let rows = of.db.query("SELECT db_version, db_file FROM analysis WHERE logic_name = ?", &[Val::Text(logic.into())])?;
                // CONCAT(db_version, IF(db_file IS NOT NULL, CONCAT(' - ', db_file), '')): NULL with a NULL db_version
                if let Some(r) = rows.first() {
                    if let Some(v) = r[0].text() {
                        set(&mut info, "refseq", match r[1].text() {
                            Some(f) => format!("{v} - {f}"),
                            None => v,
                        });
                    }
                }
            }
        }
        // AnnotationSource::Database::RegFeat::info
        if cfg.on("regulatory") {
            if let Some(v) = self.regbuild_version()? {
                set(&mut info, "regbuild", v);
            }
        }
        // check_sift_polyphen happens in the runner, from these versions
        self.sift &= info.iter().any(|(k, _)| k == "sift");
        self.polyphen &= info.iter().any(|(k, _)| k == "polyphen");
        Ok(info)
    }

    pub fn valid_chromosomes(&self) -> Vec<String> {
        let mut v = self.core.names().to_vec();
        v.sort();
        v
    }

    /// Database::Transcript::get_features_by_regions_uncached for one region.
    pub fn load_region(&self, chr: &str, region: i64) -> Result<Vec<crate::transcript::Transcript>, String> {
        let mut trs = self.region_transcripts(chr, region)?;
        if self.sift || self.polyphen {
            for t in trs.iter_mut() {
                let Some(c) = t.cache.as_mut() else { continue };
                let Some(pep) = c.peptide.clone() else { continue };
                let preds = self.predictions(&pep)?;
                if !preds.is_empty() {
                    Arc::make_mut(c).predictions = (*preds).clone();
                }
            }
        }
        Ok(trs)
    }

    /// The protein features of a transcript in the order VEP's lazy load
    /// leaves them (Core::group_protein_features), from its database.
    pub fn order_domains(&self, otherfeatures: bool, raw: &[crate::cache::ProteinFeature]) -> Vec<crate::cache::ProteinFeature> {
        match (otherfeatures, &self.ofeat) {
            (true, Some(o)) => o.group_protein_features(raw),
            _ => self.core.group_protein_features(raw),
        }
    }

    /// The transcript annotation sources (AnnotationSourceAdaptor): the
    /// core_type database, and with --merged the otherfeatures one after
    /// the core, each with its options.
    fn tr_sources(&self) -> Vec<(&Core, LoadOpts)> {
        let mut v = Vec::new();
        if self.opts.otherfeatures {
            if let Some(o) = &self.ofeat {
                v.push((&**o, self.opts.clone()));
            }
        } else {
            v.push((&*self.core, self.opts.clone()));
            if self.opts.merged {
                if let Some(o) = &self.ofeat {
                    v.push((&**o, LoadOpts { otherfeatures: true, ..self.opts.clone() }));
                }
            }
        }
        v
    }

    fn region_transcripts(&self, chr: &str, region: i64) -> Result<Vec<crate::transcript::Transcript>, String> {
        let pheno = |g: &str| self.pheno_genes.contains(g);
        let mut trs = Vec::new();
        for (c, o) in self.tr_sources() {
            trs.extend(c.region_transcripts(chr, region, REGION_SIZE, &o, &pheno)?);
        }
        Ok(trs)
    }

    /// get_sift_polyphen: the matrices for a peptide, by its MD5.
    pub fn predictions(&self, peptide: &str) -> Result<Arc<HashMap<String, PredMatrix>>, String> {
        let md5 = format!("{:x}", <md5::Md5 as md5::Digest>::digest(peptide.as_bytes()));
        if let Some((_, d)) = self.preds.lock().unwrap().iter().find(|(m, _)| *m == md5) {
            return Ok(d.clone());
        }
        let mut data = HashMap::new();
        if let Some(v) = &self.var {
            let rows = v.query(
                "SELECT a.value, p.prediction_matrix FROM protein_function_predictions p \
                 JOIN translation_md5 t ON p.translation_md5_id = t.translation_md5_id \
                 JOIN attrib a ON p.analysis_attrib_id = a.attrib_id \
                 WHERE t.translation_md5 = ? AND a.value IN ('sift', 'polyphen_humvar', 'polyphen_humdiv')",
                &[Val::Text(md5.clone())],
            )?;
            for r in rows {
                let (Some(a), Some(m)) = (r[0].text(), r[1].bytes()) else { continue };
                if m.is_empty() {
                    continue;
                }
                let sup = if a.starts_with("dbnsfp") { a.clone() } else { a.split('_').next().unwrap_or("").to_string() };
                data.entry(a).or_insert_with(|| PredMatrix::new(sup, m));
            }
        }
        let d = Arc::new(data);
        let mut c = self.preds.lock().unwrap();
        c.push_back((md5, d.clone()));
        if c.len() > 50 {
            c.pop_front();
        }
        Ok(d)
    }

    /// The variation seq_region_id of a chromosome. The core's id is used
    /// when the variation database has it under the same name (the two
    /// share ids); Perl's name hash keeps the last of several same-named
    /// regions, which loses every variant of yeast chromosomes.
    fn var_region_id(&self, chr: &str) -> Option<i64> {
        if let Some(sr) = self.core.region(chr) {
            if self.var_sr_names.get(&sr.id).is_some_and(|n| *n == sr.name) {
                return Some(sr.id);
            }
        }
        self.var_sr.get(chr).copied()
    }

    /// Database::Variation::get_features_by_regions_uncached for one region:
    /// the variants starting in it, filtered by --failed.
    pub fn region_variants(&self, chr: &str, region: i64, failed: f64) -> Result<Arc<Vec<Existing>>, String> {
        let key = (chr.to_string(), region);
        if let Some((_, v)) = self.var_regions.lock().unwrap().iter().find(|(k, _)| *k == key) {
            return Ok(v.clone());
        }
        let mut out = Vec::new();
        if let (Some(v), Some(sr)) = (self.var.clone(), self.var_region_id(chr)) {
            let (s, e) = (region * REGION_SIZE + 1, (region + 1) * REGION_SIZE);
            let (clin, impact) = match self.clinvar_source {
                Some(src) => (self.clinsig_alleles(&v, sr, s, e, src)?, self.somatic_impact(&v, sr, s, e, src)?),
                None => (HashMap::new(), HashMap::new()),
            };
            let rows = v.query(
                &format!(
                    "SELECT vf.variation_id, vf.variation_name, CASE WHEN fv.variation_id IS NULL THEN 0 ELSE 1 END, \
                     vf.somatic, vf.seq_region_start, vf.seq_region_end, vf.allele_string, vf.seq_region_strand, \
                     REPLACE(vf.clinical_significance, ' ', '_'), vf.evidence_attribs \
                     FROM variation_feature vf LEFT JOIN failed_variation fv ON fv.variation_id = vf.variation_id \
                     WHERE vf.seq_region_id = ? AND vf.seq_region_start >= ? AND vf.seq_region_start <= ?{}",
                    v.order_by("vf.seq_region_start, vf.rowid")
                ),
                &[Val::Int(sr), Val::Int(s), Val::Int(e)],
            )?;
            let pa = self.phenotype_attrib_id.to_string();
            for r in rows {
                let text = |k: usize| r[k].text();
                let pod = text(9).is_some_and(|ev| ev.split(',').any(|x| x == pa));
                let mut allele = text(6).unwrap_or_default();
                allele = allele.split_whitespace().collect::<Vec<_>>().join("_");
                if allele.ends_with('/') {
                    allele = allele.trim_end_matches('/').to_string();
                }
                if let Some(p) = allele.find("//") {
                    allele.replace_range(p..p + 2, "/");
                }
                let name = text(1).unwrap_or_default();
                let (vs, ve) = (i(&r[4]), i(&r[5]));
                let vals: Vec<Option<String>> = vec![
                    Some(name.clone()),
                    Some(i(&r[2]).to_string()),
                    Some(text(3).unwrap_or_else(|| "0".into())),
                    Some(vs.to_string()),
                    Some(ve.to_string()),
                    Some(allele),
                    Some(text(7).unwrap_or_else(|| "1".into())),
                    text(8).filter(|x| !x.is_empty()),
                    Some(if pod { "1" } else { "0" }.to_string()),
                ];
                let mut cols: Vec<(String, Option<String>)> = VAR_COLS.iter().map(|c| c.to_string()).zip(vals).collect();
                let k = format!("{sr}:{vs}-{ve}");
                if let Some(pfas) = clin.get(&k) {
                    let mut sigs: Vec<String> = pfas
                        .iter()
                        .filter(|p| p.get("id").is_some_and(|id| *id == name))
                        .filter_map(|p| Some(format!("{}:{}", p.get("risk_allele").map(|s| s.as_str()).unwrap_or(""), p.get("clinvar_clin_sig")?.replace(' ', "_"))))
                        .collect();
                    // Perl joins hash keys (random order); sorted here
                    sigs.sort();
                    sigs.dedup();
                    if !sigs.is_empty() {
                        cols.push(("clin_sig_allele".into(), Some(sigs.join(";"))));
                    }
                }
                if let Some(pfs) = impact.get(&k) {
                    let mut l = Vec::new();
                    for p in pfs {
                        let ph = p.get("phenotype").map(|s| s.as_str()).unwrap_or("");
                        if let Some(s) = p.get("somatic_clin_sig").filter(|s| !s.is_empty()) {
                            l.push(format!("{ph}({})", s.replace(',', ";")));
                        }
                        if let Some(s) = p.get("oncogenic_clin_sig").filter(|s| !s.is_empty()) {
                            l.push(format!("{ph}(oncogenicity:{s})"));
                        }
                    }
                    if !l.is_empty() {
                        cols.push(("clinical_impact".into(), Some(l.join(";"))));
                    }
                }
                cols.push(("variation_id".into(), Some(i(&r[0]).to_string())));
                let strand = i(&r[7]);
                let ex = Existing { cols, start: vs, end: ve, strand: if strand == 0 { 1 } else { strand }, matched: None };
                // filter_variation
                if ex.num("failed") > failed {
                    continue;
                }
                out.push(ex);
            }
        }
        let a = Arc::new(out);
        let mut c = self.var_regions.lock().unwrap();
        c.push_back((key, a.clone()));
        if c.len() > 20 {
            c.pop_front();
        }
        Ok(a)
    }

    /// Phenotype features of ClinVar in a region, each as the key=value
    /// pairs Perl splits out of its CONCAT_WS string.
    fn pf_attribs(&self, v: &Arc<dyn Db>, sr: i64, s: i64, e: i64, src: i64, somatic: bool) -> Result<HashMap<String, Vec<HashMap<String, String>>>, String> {
        let dna = if somatic { "pf.DNA_type = 'Somatic'" } else { "(pf.DNA_type = 'Germline' OR pf.DNA_type IS NULL) AND EXISTS (SELECT 1 FROM phenotype_feature_attrib x WHERE x.phenotype_feature_id = pf.phenotype_feature_id AND x.attrib_type_id = 483)" };
        let codes = if somatic { ["somatic_clin_sig", "oncogenic_clin_sig"] } else { ["risk_allele", "clinvar_clin_sig"] };
        let rows = v.query(
            &format!(
                "SELECT pf.phenotype_feature_id, pf.seq_region_id, pf.seq_region_start, pf.seq_region_end, pf.object_id, p.description, at.code, pfa.value \
                 FROM phenotype_feature pf JOIN phenotype p ON pf.phenotype_id = p.phenotype_id \
                 LEFT JOIN phenotype_feature_attrib pfa ON pf.phenotype_feature_id = pfa.phenotype_feature_id \
                 LEFT JOIN attrib_type at ON pfa.attrib_type_id = at.attrib_type_id \
                 WHERE pf.seq_region_id = ? AND pf.seq_region_start >= ? AND pf.seq_region_end <= ? AND pf.source_id = ? AND {dna} \
                 ORDER BY pf.seq_region_id, pf.seq_region_start, pf.seq_region_end, pf.phenotype_feature_id"
            ),
            &[Val::Int(sr), Val::Int(s), Val::Int(e), Val::Int(src)],
        )?;
        // group by phenotype feature, keeping query order
        let mut order: Vec<i64> = Vec::new();
        let mut by: HashMap<i64, (String, String, String, Vec<String>)> = HashMap::new();
        for r in rows {
            let id = i(&r[0]);
            let ent = by.entry(id).or_insert_with(|| {
                order.push(id);
                (format!("{}:{}-{}", i(&r[1]), i(&r[2]), i(&r[3])), r[4].text().unwrap_or_default(), r[5].text().unwrap_or_default(), Vec::new())
            });
            if let (Some(c), Some(val)) = (r[6].text(), r[7].text()) {
                if codes.contains(&c.as_str()) {
                    ent.3.push(format!("{c}={val}"));
                }
            }
        }
        let mut out: HashMap<String, Vec<HashMap<String, String>>> = HashMap::new();
        for id in order {
            let (k, obj, desc, attrs) = by.remove(&id).unwrap();
            let mut parts = vec![format!("id={obj}"), format!("pf_id={id}")];
            if !attrs.is_empty() {
                parts.push(attrs.join("; "));
            }
            if somatic {
                parts.push(format!("phenotype={desc}"));
            }
            let mut h = HashMap::new();
            for p in parts.join("; ").split(';') {
                let mut kv = p.split('=');
                let key = kv.next().unwrap_or("").trim().to_string();
                h.insert(key, kv.next().unwrap_or("").to_string());
            }
            out.entry(k).or_default().push(h);
        }
        Ok(out)
    }

    fn clinsig_alleles(&self, v: &Arc<dyn Db>, sr: i64, s: i64, e: i64, src: i64) -> Result<HashMap<String, Vec<HashMap<String, String>>>, String> {
        self.pf_attribs(v, sr, s, e, src, false)
    }

    fn somatic_impact(&self, v: &Arc<dyn Db>, sr: i64, s: i64, e: i64, src: i64) -> Result<HashMap<String, Vec<HashMap<String, String>>>, String> {
        self.pf_attribs(v, sr, s, e, src, true)
    }

    /// The freshness warning for a local copy, or for a server whose
    /// databases are older than the newest Ensembl release.
    pub fn release_notice(&self, dir: &Path, online: bool) -> Option<String> {
        let have: u32 = self.core.schema_version()?.parse().ok()?;
        let how = match &self.local_core {
            Some(_) => "vep-rs db update".to_string(),
            None => "--db_version N (or a newer server)".to_string(),
        };
        crate::ensdb::release_notice(dir, have, &format!("the Ensembl database {}", self.core_name), &how, online)
    }
}

/// The variation columns of database variants.
pub fn var_cols() -> Vec<String> {
    VAR_COLS.iter().map(|s| s.to_string()).collect()
}

/// What an input ID resolves to (Parser::ID).
pub enum IdLookup {
    Found(Vec<crate::variant::Vf>),
    /// no variant or structural variant of that name
    NoVariant,
    /// a variant without locations
    NoMappings,
}

impl DbMode {
    /// The name of a sequence region of the variation database, as the
    /// core names it.
    fn sr_name(&self, id: i64) -> Option<String> {
        self.core.region_by_id(id).map(|r| r.name.clone()).or_else(|| self.var_sr_names.get(&id).cloned())
    }

    /// Variation::get_all_synonyms('', 1) of the variant named `name`:
    /// "Source: syn1,syn2" per source, in Perl hash order.
    pub fn variation_synonyms(&self, name: &str) -> Result<Vec<String>, String> {
        let Some(v) = self.var.clone() else { return Ok(vec![]) };
        let mut vid = v.query("SELECT variation_id FROM variation WHERE name = ?", &[Val::Text(name.into())])?.first().and_then(|r| r[0].int());
        if vid.is_none() {
            vid = v
                .query("SELECT variation_id FROM variation_synonym WHERE name = ? LIMIT 1", &[Val::Text(name.into())])?
                .first()
                .and_then(|r| r[0].int());
        }
        let Some(vid) = vid else { return Ok(vec![]) };
        let rows = v.query(
            "SELECT s.name, vs.name FROM variation_synonym vs JOIN source s ON s.source_id = vs.source_id WHERE vs.variation_id = ? ORDER BY vs.variation_synonym_id",
            &[Val::Int(vid)],
        )?;
        let mut by_source: crate::perlhash::PHash<crate::perlhash::PHash<()>> = crate::perlhash::PHash::new();
        for r in rows {
            let (Some(src), Some(syn)) = (r[0].text(), r[1].text()) else { continue };
            by_source.entry_or(&src, crate::perlhash::PHash::new).insert(&syn, ());
        }
        Ok(by_source.iter().map(|(src, syns)| format!("{src}: {}", syns.keys().join(","))).collect())
    }

    /// VariationAdaptor::fetch_by_name (failed variants included), then
    /// get_all_VariationFeatures; StructuralVariationAdaptor otherwise.
    pub fn lookup_id(&self, id: &str) -> Result<IdLookup, String> {
        let Some(v) = self.var.clone() else { return Ok(IdLookup::NoVariant) };
        let one = |sql: &str, p: Val| -> Result<Option<i64>, String> { Ok(v.query(sql, &[p])?.first().and_then(|r| r[0].int())) };
        let mut vid = one("SELECT variation_id FROM variation WHERE name = ?", Val::Text(id.into()))?;
        if vid.is_none() {
            vid = one("SELECT vs.variation_id FROM variation_synonym vs JOIN source s ON s.source_id = vs.source_id WHERE vs.name = ? LIMIT 1", Val::Text(id.into()))?;
        }
        if vid.is_none() {
            if let Some(ss) = id.strip_prefix("ss").filter(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())) {
                vid = one("SELECT variation_id FROM allele WHERE subsnp_id = ? LIMIT 1", Val::Int(ss.parse().unwrap_or(0))).unwrap_or(None);
            }
        }
        if let Some(vid) = vid {
            let rows = v.query(
                &format!(
                    "SELECT vf.seq_region_id, vf.seq_region_start, vf.seq_region_end, vf.seq_region_strand, vf.allele_string \
                     FROM variation_feature vf JOIN source s ON vf.source_id = s.source_id WHERE vf.variation_id = ?{}",
                    v.natural_order("vf")
                ),
                &[Val::Int(vid)],
            )?;
            let mut out = Vec::new();
            for r in rows {
                let Some(chr) = self.sr_name(i(&r[0])) else { continue };
                out.push(crate::variant::Vf {
                    chr,
                    start: i(&r[1]),
                    end: i(&r[2]),
                    strand: i(&r[3]),
                    allele_string: r[4].text().unwrap_or_default(),
                    variation_name: Some(id.to_string()),
                    line: Some(vec![id.to_string()]),
                    ..Default::default()
                });
            }
            return Ok(if out.is_empty() { IdLookup::NoMappings } else { IdLookup::Found(out) });
        }
        // StructuralVariationAdaptor::fetch_by_name
        let svid = one("SELECT structural_variation_id FROM structural_variation WHERE variation_name = ? AND is_evidence = 0", Val::Text(id.into())).unwrap_or(None);
        let Some(svid) = svid else { return Ok(IdLookup::NoVariant) };
        let rows = v.query(
            &format!(
                "SELECT svf.seq_region_id, svf.seq_region_start, svf.seq_region_end, svf.seq_region_strand, svf.outer_start, svf.inner_start, svf.inner_end, svf.outer_end, a.value \
                 FROM structural_variation_feature svf LEFT JOIN attrib a ON a.attrib_id = svf.class_attrib_id WHERE svf.structural_variation_id = ?{}",
                v.natural_order("svf")
            ),
            &[Val::Int(svid)],
        )?;
        let mut out = Vec::new();
        for r in rows {
            let Some(chr) = self.sr_name(i(&r[0])) else { continue };
            let opt = |k: usize| r[k].int();
            out.push(crate::variant::Vf {
                chr,
                start: i(&r[1]),
                end: i(&r[2]),
                strand: i(&r[3]),
                variation_name: Some(id.to_string()),
                line: Some(vec![id.to_string()]),
                sv: Some(crate::variant::SvInfo {
                    class_so_term: r[8].text().unwrap_or_default(),
                    outer_start: opt(4),
                    inner_start: opt(5),
                    inner_end: opt(6),
                    outer_end: opt(7),
                    ..Default::default()
                }),
                ..Default::default()
            });
        }
        Ok(if out.is_empty() { IdLookup::NoMappings } else { IdLookup::Found(out) })
    }
}

impl DbMode {
    /// A transcript as database mode builds it, by transcript_id.
    pub fn transcript_by_dbid(&self, id: i64) -> Result<Option<crate::transcript::Transcript>, String> {
        self.transcript_by_dbid_in(self.opts.otherfeatures, id)
    }

    /// The transcripts of the otherfeatures database that overlap a span
    /// (TranscriptAdaptor::fetch_all_by_Slice), each with its
    /// translation's stable id.
    pub fn ofeat_overlapping(&self, chr: &str, start: i64, end: i64) -> Vec<(crate::transcript::Transcript, Option<String>)> {
        let Some(of) = &self.ofeat else { return vec![] };
        let opts = LoadOpts { otherfeatures: true, no_prefetch: false, raw: true, ..self.opts.clone() };
        let pheno = |_: &str| false;
        let mut out = Vec::new();
        for r in (start - 1).max(0) / REGION_SIZE..=(end - 1).max(0) / REGION_SIZE {
            let Ok(trs) = of.region_transcripts(chr, r, REGION_SIZE, &opts, &pheno) else { continue };
            for t in trs {
                if t.end >= start && t.start <= end {
                    let tl = t.cache.as_ref().and_then(|c| c.tl_stable_id.clone());
                    out.push((t, tl));
                }
            }
        }
        out
    }

    /// A transcript of the core (or the otherfeatures) database by
    /// transcript_id, built as that database's annotation source builds it.
    pub fn transcript_by_dbid_in(&self, otherfeatures: bool, id: i64) -> Result<Option<crate::transcript::Transcript>, String> {
        let (core, opts) = match (otherfeatures, &self.ofeat) {
            (true, Some(o)) => (&**o, LoadOpts { otherfeatures: true, ..self.opts.clone() }),
            _ => (&*self.core, LoadOpts { otherfeatures: false, ..self.opts.clone() }),
        };
        let of = otherfeatures && self.ofeat.is_some();
        let Some((chr, start)) = core.transcript_location(id)? else { return Ok(None) };
        let key = (chr.clone(), (start - 1).max(0) / REGION_SIZE, of);
        let cached = self.tr_regions.lock().unwrap().iter().find(|(k, _)| *k == key).map(|(_, v)| v.clone());
        let trs = match cached {
            Some(t) => t,
            None => {
                let pheno = |g: &str| self.pheno_genes.contains(g);
                let t = Arc::new(core.region_transcripts(&chr, key.1, REGION_SIZE, &opts, &pheno)?);
                let mut c = self.tr_regions.lock().unwrap();
                c.push_back((key, t.clone()));
                if c.len() > 10 {
                    c.pop_front();
                }
                t
            }
        };
        Ok(trs.iter().find(|t| t.cache.as_ref().is_some_and(|c| c.db_id == id)).cloned())
    }
}

impl DbMode {
    /// VariationFeatureAdaptor::fetch_all_by_caid (failed variants
    /// included). Err: the message of the exception it throws.
    pub fn lookup_caid(&self, caid: &str) -> Result<Vec<crate::variant::Vf>, String> {
        if caid.is_empty() {
            return Err("No CAid provided. Expected CAid with format CA\\d{1,} e.g. CA127784".into());
        }
        if !caid.strip_prefix("CA").is_some_and(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit())) {
            return Err("CAid has an invalid format. Expected format CA\\d{1,} e.g. CA127784".into());
        }
        let Some(v) = self.var.clone() else { return Ok(vec![]) };
        let syns = v.query(
            &format!("SELECT variation_id, hgvs_genomic FROM allele_synonym WHERE name = ?{}", v.natural_order("allele_synonym")),
            &[Val::Text(caid.into())],
        )?;
        let mut out = Vec::new();
        for s in syns {
            let want = s[1].text().unwrap_or_default();
            let rows = v.query(
                &format!(
                    "SELECT vf.seq_region_id, vf.seq_region_start, vf.seq_region_end, vf.seq_region_strand, vf.allele_string \
                     FROM variation_feature vf JOIN source s ON vf.source_id = s.source_id WHERE vf.variation_id = ?{}",
                    v.natural_order("vf")
                ),
                &[Val::Int(i(&s[0]))],
            )?;
            for r in rows {
                let Some(chr) = self.sr_name(i(&r[0])) else { continue };
                let Some(seq) = self.core.chrom_seq(&chr) else { continue };
                let ref_name = self.core.refseq_genomic_name(&chr)?.unwrap_or_else(|| chr.clone());
                let mut vf = crate::variant::Vf {
                    chr,
                    start: i(&r[1]),
                    end: i(&r[2]),
                    strand: i(&r[3]),
                    allele_string: r[4].text().unwrap_or_default(),
                    variation_name: Some(caid.to_string()),
                    line: Some(vec![caid.to_string()]),
                    ..Default::default()
                };
                let hg = crate::genomic::hgvs_genomic(&vf, &seq, &ref_name, true);
                // the alleles in allele-string order (Perl: hash order)
                let alts: Vec<String> = vf.allele_string.split('/').skip(1).map(str::to_string).collect();
                if let Some(a) = alts.iter().find(|a| hg.get(*a).is_some_and(|h| *h == want)) {
                    let r0 = vf.allele_string.split('/').next().unwrap_or("").to_string();
                    vf.allele_string = format!("{r0}/{a}");
                    out.push(vf);
                }
            }
        }
        Ok(out)
    }
}

/// A structural variation feature as AnnotationSource::Database::
/// StructuralVariation keeps it.
#[derive(Clone, Debug)]
pub struct DbSvf {
    pub id: i64,
    pub start: i64,
    pub end: i64,
    pub name: String,
}

impl DbMode {
    /// StructuralVariationFeatureAdaptor::fetch_all_by_Slice over one
    /// cache region: germline, not CNV probes, not supporting evidence,
    /// not failed.
    pub fn region_svs(&self, chr: &str, region: i64) -> Result<Vec<DbSvf>, String> {
        let Some(v) = self.var.clone() else { return Ok(vec![]) };
        let Some(sr) = self.var_region_id(chr) else { return Ok(vec![]) };
        // BaseFeatureAdaptor::_get_by_Slice queries only the coordinate
        // systems meta_coord lists for the table
        let mc = v.query("SELECT max_length FROM meta_coord WHERE table_name = 'structural_variation_feature'", &[])?;
        if mc.is_empty() {
            return Ok(vec![]);
        }
        let len = self.core.region(chr).map(|r| r.length).unwrap_or(i64::MAX);
        let (s, e) = ((region * REGION_SIZE + 1).max(1), ((region + 1) * REGION_SIZE).min(len));
        let probe = v
            .query("SELECT a.attrib_id FROM attrib a JOIN attrib_type t ON t.attrib_type_id = a.attrib_type_id WHERE t.code = 'SO_term' AND a.value = 'probe'", &[])?
            .first()
            .and_then(|r| r[0].int())
            .unwrap_or(-1);
        let rows = v.query(
            &format!(
                "SELECT svf.structural_variation_feature_id, svf.seq_region_start, svf.seq_region_end, svf.variation_name \
                 FROM structural_variation_feature svf JOIN source s ON svf.source_id = s.source_id \
                 LEFT JOIN failed_structural_variation fsv ON fsv.structural_variation_id = svf.structural_variation_id \
                 WHERE {}svf.somatic = 0 AND svf.class_attrib_id != ? AND svf.is_evidence = 0 \
                 AND svf.seq_region_id = ? AND svf.seq_region_start <= ? AND svf.seq_region_end >= ?{}",
                if self.include_failed.load(std::sync::atomic::Ordering::Relaxed) { "" } else { "fsv.structural_variation_id IS NULL AND " },
                v.order_by("svf.seq_region_start, svf.structural_variation_feature_id")
            ),
            &[Val::Int(probe), Val::Int(sr), Val::Int(e), Val::Int(s)],
        )?;
        Ok(rows.iter().map(|r| DbSvf { id: i(&r[0]), start: i(&r[1]), end: i(&r[2]), name: r[3].text().unwrap_or_default() }).collect())
    }
}

impl DbMode {
    pub fn has_variation(&self) -> bool {
        self.var.is_some()
    }
}

impl DbMode {
    pub fn has_funcgen(&self) -> bool {
        self.fg.is_some()
    }

    /// RegFeat::get_available_cell_types: the short names of the current
    /// regulatory build's epigenomes, spaces made underscores, sorted.
    pub fn available_cell_types(&self) -> Result<Vec<String>, String> {
        let Some(fg) = &self.fg else { return Ok(vec![]) };
        let rows = fg.query(
            "SELECT e.short_name FROM regulatory_build rb \
             JOIN regulatory_build_epigenome rbe ON rbe.regulatory_build_id = rb.regulatory_build_id \
             JOIN epigenome e ON e.epigenome_id = rbe.epigenome_id WHERE rb.is_current = 1",
            &[],
        )?;
        let mut v: Vec<String> = rows.iter().filter_map(|r| r[0].text()).map(|s| s.replace(' ', "_")).collect();
        v.sort();
        Ok(v)
    }

    /// RegFeat::info: meta regbuild.version, else the first build's version.
    pub fn regbuild_version(&self) -> Result<Option<String>, String> {
        let Some(fg) = &self.fg else { return Ok(None) };
        let m = fg.query("SELECT meta_value FROM meta WHERE meta_key = 'regbuild.version'", &[])?;
        if let Some(v) = m.first().and_then(|r| r[0].text()).filter(|v| !v.is_empty() && v != "0") {
            return Ok(Some(v));
        }
        Ok(fg.query("SELECT version FROM regulatory_build", &[])?.first().and_then(|r| r[0].text()))
    }

    /// The meta_coord max_length of a feature table (None: the table has
    /// no coordinate system, so the API finds no features in it).
    fn fg_max_len(fg: &Arc<dyn Db>, table: &str) -> Result<Option<Option<i64>>, String> {
        let r = fg.query("SELECT max_length FROM meta_coord WHERE table_name = ?", &[Val::Text(table.into())])?;
        Ok(r.first().map(|r| r[0].int().filter(|&x| x > 0)))
    }

    fn binding_matrix(&self, fg: &Arc<dyn Db>, id: i64) -> Result<Option<Arc<crate::regfeat::BindingMatrix>>, String> {
        if let Some(m) = self.matrices.lock().unwrap().get(&id) {
            return Ok(Some(m.clone()));
        }
        let Some(row) = fg.query("SELECT stable_id FROM binding_matrix WHERE binding_matrix_id = ?", &[Val::Int(id)])?.into_iter().next() else {
            return Ok(None);
        };
        let mut freqs: std::collections::BTreeMap<i64, [f64; 4]> = std::collections::BTreeMap::new();
        for r in fg.query("SELECT position, nucleotide, frequency FROM binding_matrix_frequencies WHERE binding_matrix_id = ?", &[Val::Int(id)])? {
            let e = freqs.entry(i(&r[0])).or_insert([0.0; 4]);
            let k = match r[1].text().as_deref() {
                Some("A") => 0,
                Some("C") => 1,
                Some("G") => 2,
                Some("T") => 3,
                _ => continue,
            };
            e[k] = r[2].real().unwrap_or(0.0);
        }
        // TranscriptionFactorComplexAdaptor::fetch_all_by_BindingMatrix
        let ids: Vec<i64> = fg
            .query(
                &format!(
                    "SELECT transcription_factor_complex_id FROM binding_matrix_transcription_factor_complex b WHERE binding_matrix_id = ?{}",
                    fg.natural_order("b")
                ),
                &[Val::Int(id)],
            )?
            .iter()
            .map(|r| i(&r[0]))
            .collect();
        let mut tfs = Vec::new();
        if !ids.is_empty() {
            let list = ids.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
            for r in fg.query(
                &format!(
                    "SELECT display_name FROM transcription_factor_complex WHERE transcription_factor_complex_id IN ({list}) ORDER BY transcription_factor_complex_id"
                ),
                &[],
            )? {
                tfs.push(r[0].text().unwrap_or_default());
            }
        }
        let m = Arc::new(crate::regfeat::BindingMatrix::new(row[0].text().unwrap_or_default(), &freqs, tfs));
        self.matrices.lock().unwrap().insert(id, m.clone());
        Ok(Some(m))
    }

    /// Database::RegFeat::get_features_by_regions_uncached for one region:
    /// the regulatory features of the current build (but not epigenetically
    /// modified regions), then the motif features. A region with no
    /// current regulatory feature yields nothing at all: the adaptor then
    /// returns undef and VEP skips the region's motifs too.
    pub fn region_regfeats(&self, chr: &str, region: i64, cell_types: bool) -> Result<Vec<crate::regfeat::RegFeature>, String> {
        let Some(fg) = self.fg.clone() else { return Ok(vec![]) };
        let Some(sr) = self.core.region(chr) else { return Ok(vec![]) };
        let (s, e) = ((region * REGION_SIZE + 1).max(1), ((region + 1) * REGION_SIZE).min(sr.length));
        if s > e {
            return Ok(vec![]);
        }
        let mut out = Vec::new();
        let Some(rf_max) = Self::fg_max_len(&fg, "regulatory_feature")? else { return Ok(out) };
        let min_start = rf_max.map(|m| format!(" AND rf.seq_region_start >= {}", s - m)).unwrap_or_default();
        let rows = fg.query(
            &format!(
                "SELECT rf.regulatory_feature_id, rf.seq_region_start, rf.seq_region_end, rf.seq_region_strand, rf.stable_id, ft.so_term \
                 FROM regulatory_feature rf JOIN regulatory_build rb ON rf.regulatory_build_id = rb.regulatory_build_id \
                 LEFT JOIN feature_type ft ON ft.feature_type_id = rf.feature_type_id \
                 WHERE rb.is_current = 1 AND rf.seq_region_id = ? AND rf.seq_region_start <= ? AND rf.seq_region_end >= ?{min_start}{}",
                fg.order_by("rf.seq_region_start, rf.regulatory_feature_id")
            ),
            &[Val::Int(sr.id), Val::Int(e), Val::Int(s)],
        )?;
        if rows.is_empty() {
            return Ok(out);
        }
        for r in rows {
            let id = i(&r[0]);
            if r[5].text().as_deref() == Some("epigenetically_modified_region") {
                continue;
            }
            let mut cts = Vec::new();
            if cell_types {
                for a in fg.query(
                    &format!(
                        "SELECT e.short_name, ra.activity FROM regulatory_activity ra JOIN epigenome e ON e.epigenome_id = ra.epigenome_id \
                         WHERE ra.regulatory_feature_id = ?{}",
                        fg.natural_order("ra")
                    ),
                    &[Val::Int(id)],
                )? {
                    let k = a[0].text().unwrap_or_default().replace(' ', "_");
                    let v = a[1].text().unwrap_or_default();
                    match cts.iter_mut().find(|(x, _): &&mut (String, String)| *x == k) {
                        Some(c) => c.1 = v,
                        None => cts.push((k, v)),
                    }
                }
                cts.sort();
            }
            out.push(crate::regfeat::RegFeature {
                stable_id: r[4].text().unwrap_or_default(),
                db_id: id,
                start: i(&r[1]),
                end: i(&r[2]),
                strand: i(&r[3]),
                kind: "RegulatoryFeature".into(),
                // FeatureType objects carry no so_name: no BIOTYPE
                feature_type: None,
                cell_types: cts,
                ord: 0,
                occ: vec![],
                matrix: None,
                biotype_undef: true,
            });
        }
        let Some(mf_max) = Self::fg_max_len(&fg, "motif_feature")? else { return Ok(out) };
        let min_start = mf_max.map(|m| format!(" AND mf.seq_region_start >= {}", s - m)).unwrap_or_default();
        let rows = fg.query(
            &format!(
                "SELECT mf.motif_feature_id, mf.seq_region_start, mf.seq_region_end, mf.seq_region_strand, mf.stable_id, mf.binding_matrix_id \
                 FROM motif_feature mf WHERE mf.seq_region_id = ? AND mf.seq_region_start <= ? AND mf.seq_region_end >= ?{min_start} \
                 ORDER BY mf.seq_region_id, mf.seq_region_start, mf.seq_region_end, mf.motif_feature_id"
            ),
            &[Val::Int(sr.id), Val::Int(e), Val::Int(s)],
        )?;
        for r in rows {
            // OutputFactory skips a motif without a binding matrix
            let Some(matrix) = self.binding_matrix(&fg, i(&r[5]))? else { continue };
            let matrix = Some(matrix);
            out.push(crate::regfeat::RegFeature {
                stable_id: r[4].text().unwrap_or_default(),
                db_id: i(&r[0]),
                start: i(&r[1]),
                end: i(&r[2]),
                strand: i(&r[3]),
                kind: "MotifFeature".into(),
                feature_type: None,
                cell_types: vec![],
                ord: 0,
                occ: vec![],
                matrix,
                biotype_undef: false,
            });
        }
        Ok(out)
    }
}

/// A variation feature as the variation API returns it.
#[derive(Clone, Debug)]
pub struct DbVf {
    pub name: String,
    pub chr: String,
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    pub allele_string: String,
}

impl DbMode {
    fn display_clause(&self, alias: &str) -> String {
        if self.include_failed.load(std::sync::atomic::Ordering::Relaxed) {
            String::new()
        } else {
            format!(" AND {alias}.display = 1")
        }
    }

    fn db_vfs(&self, rows: Vec<crate::sql::Row>) -> Vec<DbVf> {
        rows.iter()
            .filter_map(|r| {
                Some(DbVf {
                    name: r[0].text().unwrap_or_default(),
                    chr: self.sr_name(i(&r[1]))?,
                    start: i(&r[2]),
                    end: i(&r[3]),
                    strand: i(&r[4]),
                    allele_string: r[5].text().unwrap_or_default(),
                })
            })
            .collect()
    }

    /// VariationAdaptor::fetch_by_name (by name, synonym or ss ID; failed
    /// variants only with include_failed), then
    /// VariationFeatureAdaptor::fetch_all_by_Variation. None when no
    /// variant has the name.
    pub fn variation_features_by_name(&self, name: &str) -> Result<Option<Vec<DbVf>>, String> {
        let Some(v) = self.var.clone() else { return Ok(None) };
        let disp = self.display_clause("v");
        let one = |sql: &str, p: Val| -> Result<Option<i64>, String> { Ok(v.query(sql, &[p])?.first().and_then(|r| r[0].int())) };
        let mut vid = one(&format!("SELECT v.variation_id FROM variation v WHERE v.name = ?{disp}"), Val::Text(name.into()))?;
        if vid.is_none() {
            if let Some(id) = one("SELECT vs.variation_id FROM variation_synonym vs JOIN source s ON s.source_id = vs.source_id WHERE vs.name = ? LIMIT 1", Val::Text(name.into()))? {
                vid = one(&format!("SELECT v.variation_id FROM variation v WHERE v.variation_id = ?{disp}"), Val::Int(id))?;
            }
        }
        if vid.is_none() {
            if let Some(ss) = name.strip_prefix("ss").filter(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())) {
                if let Some(id) = one("SELECT variation_id FROM allele WHERE subsnp_id = ? LIMIT 1", Val::Int(ss.parse().unwrap_or(0))).unwrap_or(None) {
                    vid = one(&format!("SELECT v.variation_id FROM variation v WHERE v.variation_id = ?{disp}"), Val::Int(id))?;
                }
            }
        }
        let Some(vid) = vid else { return Ok(None) };
        let rows = v.query(
            &format!(
                "SELECT vf.variation_name, vf.seq_region_id, vf.seq_region_start, vf.seq_region_end, vf.seq_region_strand, vf.allele_string \
                 FROM variation_feature vf JOIN source s ON vf.source_id = s.source_id WHERE vf.variation_id = ?{}{}",
                self.display_clause("vf"),
                v.natural_order("vf")
            ),
            &[Val::Int(vid)],
        )?;
        Ok(Some(self.db_vfs(rows)))
    }

    /// VariationFeatureAdaptor::fetch_all_by_Slice: the germline variants
    /// overlapping a region.
    pub fn vfs_in_slice(&self, chr: &str, start: i64, end: i64) -> Result<Vec<DbVf>, String> {
        let (Some(v), Some(sr)) = (self.var.clone(), self.var_region_id(chr)) else { return Ok(vec![]) };
        let rows = v.query(
            &format!(
                "SELECT vf.variation_name, vf.seq_region_id, vf.seq_region_start, vf.seq_region_end, vf.seq_region_strand, vf.allele_string \
                 FROM variation_feature vf WHERE vf.seq_region_id = ? AND vf.seq_region_start <= ? AND vf.seq_region_end >= ? AND vf.somatic = 0{}{}",
                self.display_clause("vf"),
                v.order_by("vf.seq_region_start, vf.variation_feature_id")
            ),
            &[Val::Int(sr), Val::Int(end), Val::Int(start)],
        )?;
        Ok(self.db_vfs(rows))
    }

    /// The species of the core database (its name before `_core_`).
    pub fn species(&self) -> String {
        self.core_name.split("_core_").next().unwrap_or("").to_string()
    }
}
