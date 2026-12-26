//! Plugins that read SQLite databases: TissueExpression.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::Hash;
use rusqlite::types::Value;
use std::collections::HashMap;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("TissueExpression", tissue_expression)]
}

/// A column value as DBD::SQLite hands it to Perl, stringified.
pub(crate) fn perl_value(v: &Value) -> Option<String> {
    match v {
        Value::Null => None,
        Value::Integer(i) => Some(i.to_string()),
        Value::Real(f) => Some(crate::perl::fmt_num(*f)),
        Value::Text(s) => Some(s.clone()),
        Value::Blob(b) => Some(String::from_utf8_lossy(b).into_owned()),
    }
}

/// Rows of a query as column-name -> value maps (fetchrow_hashref).
pub(crate) fn rows(db: &rusqlite::Connection, sql: &str, params: &[String]) -> Result<Vec<HashMap<String, Option<String>>>, String> {
    let mut st = db.prepare(sql).map_err(|e| sqlite_msg(&e))?;
    let names: Vec<String> = st.column_names().map(|s| s.to_string()).collect();
    let mut q = st.query(rusqlite::params_from_iter(params.iter())).map_err(|e| sqlite_msg(&e))?;
    let mut out = Vec::new();
    while let Some(r) = q.next().map_err(|e| sqlite_msg(&e))? {
        let mut h = HashMap::new();
        for (i, n) in names.iter().enumerate() {
            let v: Value = r.get(i).unwrap_or(Value::Null);
            h.insert(n.clone(), perl_value(&v));
        }
        out.push(h);
    }
    Ok(out)
}

/// SQLite's own message for an error (as DBD::SQLite reports it).
pub(crate) fn sqlite_msg(e: &rusqlite::Error) -> String {
    match e {
        rusqlite::Error::SqliteFailure(_, Some(m)) => m.clone(),
        rusqlite::Error::SqlInputError { msg, .. } => msg.clone(),
        e => e.to_string(),
    }
}

// ------------------------------------------------------- TissueExpression

struct TissueExpression {
    db: Mutex<rusqlite::Connection>,
    tissues: String,
    cutoff: f64,
    tissues_only: String,
    cache: Mutex<HashMap<String, String>>,
}

fn tissue_expression(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut h: HashMap<String, String> = HashMap::new();
    for p in &params {
        let f: Vec<&str> = p.split(':').collect();
        if f.len() == 2 {
            h.insert(f[0].to_string(), f[1].to_string());
        }
    }
    let get = |k: &str, d: &str| h.get(k).filter(|v| crate::perl::truthy(Some(v))).cloned().unwrap_or_else(|| d.to_string());
    let loc = get("db_location", "gtex.db");
    let tissues = get("tissues", "all");
    let cutoff = crate::perl::num(&get("expressed_cutoff", "0.1"));
    if loc == "mysql" {
        return Err("Cannot connect to mysql using DBI:mysql:mysql_read_default_group=loftee;mysql_read_default_file=~/.my.cnf\n".into());
    }
    // DBI->connect creates a missing SQLite file
    let db = rusqlite::Connection::open(&loc).map_err(|_| "Cannot find gtex.db\n".to_string())?;
    let tissues_only = get("tissues_only", "false");
    // the plugin's $debug dump of its settings
    println!("Read LOFTEE parameters");
    for (k, v) in [("db_location", &loc), ("tissues", &tissues), ("expressed_cutoff", &crate::perl::fmt_num(cutoff)), ("tissues_only", &tissues_only)] {
        println!("{k} : {v}");
    }
    Ok(Box::new(TissueExpression { db: Mutex::new(db), tissues, cutoff, tissues_only, cache: Mutex::new(HashMap::new()) }))
}

impl Plugin for TissueExpression {
    fn name(&self) -> &str {
        "TissueExpression"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("TissueExpression".into(), "GTEx data".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        if let Some(v) = self.cache.lock().unwrap().get(&tr.id) {
            return Out::one("TissueExpression", v.clone());
        }
        let (sql, params) = if self.tissues == "all" {
            ("SELECT * FROM tissues WHERE transcript = ?".to_string(), vec![tr.id.clone()])
        } else {
            let t: Vec<String> = self.tissues.split(',').map(String::from).collect();
            let q = vec!["?"; t.len()].join(", ");
            let mut ps = vec![tr.id.clone()];
            ps.extend(t);
            (format!("SELECT * FROM tissues WHERE transcript = ? AND tissue IN {q}"), ps)
        };
        let res = rows(&self.db.lock().unwrap(), &sql, &params);
        let rs = match res {
            Ok(r) => r,
            Err(m) => {
                // DBI's PrintError, then the call on the undefined handle
                eprintln!("DBD::SQLite::db prepare failed: {m}");
                return Out::Die("Can't call method \"execute\" on an undefined value".into());
            }
        };
        let mut entries = Vec::new();
        for r in rs {
            let tissue = r.get("tissue").cloned().flatten().unwrap_or_default().replace(' ', "_");
            let expr = r.get("expression").cloned().flatten().unwrap_or_default();
            if crate::perl::num(&expr) > self.cutoff {
                if self.tissues_only.to_lowercase() != "false" {
                    entries.push(tissue);
                } else {
                    entries.push(format!("{tissue}:{expr}"));
                }
            }
        }
        let v = entries.join("&");
        self.cache.lock().unwrap().insert(tr.id.clone(), v.clone());
        Out::one("TissueExpression", v)
    }
}
