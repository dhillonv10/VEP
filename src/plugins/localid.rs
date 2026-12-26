//! LocalID: variant identifiers as input, looked up in a local SQLite file
//! (built from a VEP cache or the variation database) instead of the
//! database the ID input format needs.
//!
//! The plugin itself adds nothing to the output; it points the ID input
//! parser (`crate::vcf::IdDb`) at its file.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::Hash;
use std::io::{BufRead, Write};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("LocalID", localid)]
}

struct LocalId {
    db: String,
}

fn localid(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = super::params_to_hash(&params).unwrap_or_default();
    let get = |k: &str| h.get(k).filter(|v| crate::perl::truthy(Some(v))).cloned();
    let species = cfg.s("species").filter(|s| crate::perl::truthy(Some(s))).unwrap_or("homo_sapiens").to_string();
    let db = match get("db") {
        Some(d) => d,
        None => {
            // db_version || cache_version || the VEP version
            let version = cfg
                .s("db_version")
                .filter(|v| crate::perl::truthy(Some(v)))
                .or(cfg.s("cache_version").filter(|v| crate::perl::truthy(Some(v))))
                .map(|v| crate::perl::num(v) as i64)
                .unwrap_or(crate::of::API_VERSION.parse().unwrap_or(115));
            let Some(assembly) = super::init_assembly(cfg).filter(|a| crate::perl::truthy(Some(a))) else {
                return Err("ERROR: Unable to determine assembly version - if using --offline, add --assembly [version] or add the ID database name to your --plugin string as \"db=[file]\"\n".into());
            };
            let dir = get("dir").or_else(|| cfg.s("dir").map(String::from)).unwrap_or_default();
            format!("{dir}/{species}_{version}_{assembly}.variant_ids.sqlite3")
        }
    };
    if get("create_db").is_some() {
        create_db(cfg, &db, &species, &h)?;
    }
    if !std::path::Path::new(&db).exists() {
        return Err(format!("ERROR: DB file {db} not found - you need to download or create it first, see documentation in plugin file\n"));
    }
    Ok(Box::new(LocalId { db }))
}

/// LocalID::create_db. VEP's plugin loads the rows with the sqlite3 command;
/// here they go in through the bundled SQLite library, so no sqlite3
/// program is needed.
fn create_db(cfg: &Config, db: &str, species: &str, h: &std::collections::HashMap<String, String>) -> Result<(), String> {
    let quiet = cfg.on("quiet");
    let say = |m: &str| {
        if !quiet {
            eprint!("{m}");
        }
    };
    if std::path::Path::new(db).exists() {
        return Err(format!("ERROR: DB file {db} already exists - remove and re-run to overwrite\n"));
    }
    say("## LocalID plugin\n # Creating database of variant IDs - this may take some time\n");
    let tmpfile = format!("{db}.tmp{}", std::process::id());
    let f = std::fs::File::create(&tmpfile).map_err(|_| format!("ERROR: Unable to write to {tmpfile}\n"))?;
    let mut tmp = std::io::BufWriter::new(f);
    match h.get("from_cache").filter(|v| crate::perl::truthy(Some(v))) {
        Some(cd) => {
            let cache_dir = if cd == "1" {
                let version = cfg
                    .s("cache_version")
                    .filter(|v| crate::perl::truthy(Some(v)))
                    .or(cfg.s("db_version").filter(|v| crate::perl::truthy(Some(v))))
                    .map(String::from)
                    .unwrap_or_else(|| crate::of::API_VERSION.to_string());
                let assembly = super::init_assembly(cfg).unwrap_or("");
                let dir = cfg.s("dir_cache").filter(|v| crate::perl::truthy(Some(v))).or(cfg.s("dir")).unwrap_or("");
                format!("{dir}/{species}/{version}_{assembly}")
            } else {
                cd.clone()
            };
            say(&format!(" # attempting to create from {cache_dir}\n"));
            tmp_file_from_cache(&cache_dir, &mut tmp)?;
        }
        None => {
            say(&format!(" # attempting to create from variation database for {species}\n"));
            drop(tmp);
            // the registry holds no database offline
            eprintln!(
                "\n-------------------- WARNING ----------------------\nMSG: {species} is not a valid species name (check DB and API version)\nFILE: Bio/EnsEMBL/Registry.pm LINE: 1324\nCALLED BY: Bio/EnsEMBL/Registry.pm  LINE: 1099\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------",
                crate::runner::localtime_string(),
                crate::of::API_VERSION
            );
            return Err(format!(
                "\n-------------------- EXCEPTION --------------------\nMSG: Can not find internal name for species '{species}'\nSTACK Bio::EnsEMBL::Registry::get_adaptor\nSTACK LocalID::_tmp_file_from_var_db\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
                crate::runner::localtime_string(),
                crate::of::API_VERSION
            ));
        }
    }
    tmp.flush().map_err(|e| e.to_string())?;
    drop(tmp);
    let mut conn = rusqlite::Connection::open(db).map_err(|e| super::sqlplug::sqlite_msg(&e))?;
    conn.execute_batch("CREATE TABLE ids(id, chr, start, end, alleles, strand)").map_err(|e| super::sqlplug::sqlite_msg(&e))?;
    say(" # loading database\n");
    import(&mut conn, &tmpfile).map_err(|_| format!("ERROR: Failed to import {tmpfile} to {db}\n"))?;
    let _ = std::fs::remove_file(&tmpfile);
    say(" # indexing database\n");
    conn.execute_batch("CREATE INDEX id_idx ON ids(id)").map_err(|e| super::sqlplug::sqlite_msg(&e))?;
    say(&format!(" # successfully built database {db}\n"));
    Ok(())
}

/// `sqlite3 DB '.import FILE ids'`: '|'-separated rows into an existing
/// table, every value as text.
fn import(conn: &mut rusqlite::Connection, file: &str) -> Result<(), String> {
    let f = std::fs::File::open(file).map_err(|e| e.to_string())?;
    let tx = conn.transaction().map_err(|e| e.to_string())?;
    {
        let mut st = tx.prepare("INSERT INTO ids VALUES(?, ?, ?, ?, ?, ?)").map_err(|e| e.to_string())?;
        for l in std::io::BufReader::new(f).lines() {
            let l = l.map_err(|e| e.to_string())?;
            let l = l.strip_suffix('\r').unwrap_or(&l);
            let v: Vec<&str> = l.split('|').collect();
            if v.len() != 6 {
                return Err("column count".into());
            }
            st.execute(rusqlite::params_from_iter(v.iter())).map_err(|e| e.to_string())?;
        }
    }
    tx.commit().map_err(|e| e.to_string())
}

/// LocalID::_tmp_file_from_cache: one id|chr|start|end|alleles|strand row
/// per variant in the cache's variation files.
fn tmp_file_from_cache(cache_dir: &str, tmp: &mut impl Write) -> Result<(), String> {
    if !std::path::Path::new(cache_dir).is_dir() {
        return Err(format!("ERROR: Cache dir {cache_dir} not found or not a directory\n"));
    }
    let info = std::fs::read_to_string(format!("{cache_dir}/info.txt")).map_err(|_| format!("ERROR: No info.txt file found in {cache_dir}\n"))?;
    let mut cols = std::collections::HashMap::new();
    for l in info.lines() {
        if l.starts_with("variation_cols") {
            let v = l.split('\t').nth(1).unwrap_or("");
            for (i, c) in v.split(',').enumerate() {
                cols.insert(c.to_string(), i);
            }
            break;
        }
    }
    // readdir order, as Perl's readdir gives it
    let rd = std::fs::read_dir(cache_dir).map_err(|_| format!("ERROR: Could not read dir {cache_dir}\n"))?;
    let chrs: Vec<String> = rd
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| !n.starts_with('.') && std::path::Path::new(&format!("{cache_dir}/{n}")).is_dir())
        .collect();
    let col = |k: &str| cols.get(k).copied();
    for chr in chrs {
        let all: Vec<String> = match std::fs::read_dir(format!("{cache_dir}/{chr}")) {
            Ok(rd) => rd
                .filter_map(|e| e.ok())
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.contains("var") && !n.ends_with(".tbi") && !n.ends_with(".csi"))
                .collect(),
            Err(_) => vec![],
        };
        let mut files: Vec<String> = all.iter().filter(|n| n.contains("all_vars")).cloned().collect();
        if files.is_empty() {
            files = all;
        }
        for file in files {
            let path = format!("{cache_dir}/{chr}/{file}");
            // get_compressed_filehandle(FILE, 1): every gzip member
            if !super::genetab::perl_is_binary(&path) {
                return Err(format!("ERROR: File {path} does not look like a binary file\n"));
            }
            let fh = std::fs::File::open(&path).map_err(|e| format!("ERROR: {}", crate::perl::errno_text(&e)))?;
            let r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(std::io::BufReader::new(fh)));
            let mut delim: Option<char> = None;
            for l in r.split(b'\n') {
                let Ok(l) = l else { break };
                let l = String::from_utf8_lossy(&l).into_owned();
                let d = *delim.get_or_insert(if l.contains('\t') { '\t' } else { ' ' });
                let split = crate::perl::split_drop_trailing(&l, d);
                let get = |k: &str| -> Option<&str> { col(k).and_then(|i| split.get(i).copied()).filter(|v| *v != ".") };
                let or = |a: Option<&str>, b: &str| a.filter(|v| crate::perl::truthy(Some(v))).map(String::from).unwrap_or_else(|| b.to_string());
                let start = get("start").unwrap_or("");
                writeln!(
                    tmp,
                    "{}|{}|{}|{}|{}|{}",
                    get("variation_name").unwrap_or(""),
                    chr,
                    start,
                    or(get("end"), start),
                    or(get("allele_string"), ""),
                    or(get("strand"), "1")
                )
                .map_err(|e| e.to_string())?;
            }
        }
    }
    Ok(())
}

impl Plugin for LocalId {
    fn name(&self) -> &str {
        "LocalID"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![]
    }
    fn id_db(&self) -> Option<String> {
        Some(self.db.clone())
    }
    fn run(&self, _: &Pctx, _: &Hash) -> Out {
        Out::none()
    }
}
