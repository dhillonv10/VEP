//! --registry: an Ensembl registry file, which VEP loads with
//! Bio::EnsEMBL::Registry->load_all (it runs the file as Perl). A registry
//! file is in practice declarative, and this reads the statements such
//! files are made of:
//!
//! ```perl
//! use Bio::EnsEMBL::DBSQL::DBAdaptor;
//! my $host = 'ensembldb.ensembl.org';
//! Bio::EnsEMBL::DBSQL::DBAdaptor->new(-host => $host, -user => 'anonymous',
//!   -port => 3306, -dbname => 'homo_sapiens_core_115_38',
//!   -species => 'homo_sapiens', -group => 'core');
//! new Bio::EnsEMBL::Variation::DBSQL::DBAdaptor(...);
//! Bio::EnsEMBL::Registry->load_registry_from_db(-host => ..., -user => ...);
//! Bio::EnsEMBL::Registry->add_alias('homo_sapiens', 'human');
//! ```
//!
//! Adaptor constructors (core, variation, funcgen, otherfeatures and other
//! groups of Bio::EnsEMBL::DBSQL::DBAdaptor), load_registry_from_db and
//! add_alias are understood, with string, number and scalar-variable
//! arguments; anything else that would connect to a database is an error
//! rather than being skipped silently.

use std::collections::HashMap;

/// One DBAdaptor of the registry.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RegDb {
    pub group: String,
    pub species: String,
    pub host: String,
    pub port: u16,
    pub user: String,
    pub pass: String,
    pub dbname: String,
    /// "mysql" or "sqlite" (-driver)
    pub driver: String,
}

/// One load_registry_from_db call.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RegServer {
    pub host: String,
    pub port: u16,
    pub user: String,
    pub pass: String,
    pub db_version: Option<String>,
}

#[derive(Debug, Clone, Default)]
pub struct Registry {
    pub dbs: Vec<RegDb>,
    pub servers: Vec<RegServer>,
    /// alias (lower case) -> species
    pub aliases: HashMap<String, String>,
}

impl Registry {
    pub fn load(path: &str) -> Result<Registry, String> {
        let abs = std::fs::canonicalize(path).map(|p| p.display().to_string()).unwrap_or_else(|_| path.to_string());
        let text = std::fs::read_to_string(path).map_err(|_| format!("ERROR: Registry file {abs} not found"))?;
        parse(&text).map_err(|e| format!("ERROR: Registry file {abs}: {e}"))
    }

    /// Registry::get_alias: the species a name stands for.
    pub fn species(&self, name: &str) -> Option<&str> {
        self.aliases.get(&name.to_ascii_lowercase()).map(String::as_str)
    }

    /// The adaptor of a species and group.
    pub fn db(&self, species: &str, group: &str) -> Option<&RegDb> {
        self.dbs.iter().rev().find(|d| d.species.eq_ignore_ascii_case(species) && d.group == group)
    }
}

/// Removes comments and POD.
fn strip(text: &str) -> String {
    let mut out = String::new();
    let mut pod = false;
    for line in text.lines() {
        if line.starts_with('=') {
            pod = !line.starts_with("=cut");
            continue;
        }
        if pod {
            continue;
        }
        // a # outside quotes starts a comment
        let mut q: Option<char> = None;
        let mut cut = line.len();
        for (i, c) in line.char_indices() {
            match q {
                Some(x) if c == x => q = None,
                Some(_) => {}
                None if c == '\'' || c == '"' => q = Some(c),
                None if c == '#' => {
                    cut = i;
                    break;
                }
                None => {}
            }
        }
        out.push_str(&line[..cut]);
        out.push('\n');
    }
    out
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Word(String),
    Var(String),
    Str(String),
    Num(String),
    Punct(String),
}

fn tokens(s: &str) -> Result<Vec<Tok>, String> {
    let b: Vec<char> = s.chars().collect();
    let mut i = 0;
    let mut v = Vec::new();
    while i < b.len() {
        let c = b[i];
        if c.is_whitespace() {
            i += 1;
        } else if c == '\'' || c == '"' {
            let q = c;
            i += 1;
            let mut t = String::new();
            while i < b.len() && b[i] != q {
                if b[i] == '\\' && i + 1 < b.len() {
                    i += 1;
                }
                t.push(b[i]);
                i += 1;
            }
            if i >= b.len() {
                return Err("unterminated string".into());
            }
            i += 1;
            v.push(Tok::Str(t));
        } else if c == '$' {
            i += 1;
            let st = i;
            while i < b.len() && (b[i].is_alphanumeric() || b[i] == '_') {
                i += 1;
            }
            v.push(Tok::Var(b[st..i].iter().collect()));
        } else if c.is_ascii_digit() {
            let st = i;
            while i < b.len() && (b[i].is_ascii_alphanumeric() || b[i] == '.') {
                i += 1;
            }
            v.push(Tok::Num(b[st..i].iter().collect()));
        } else if c.is_alphabetic() || c == '_' || (c == '-' && i + 1 < b.len() && b[i + 1].is_alphabetic()) {
            let st = i;
            i += 1;
            while i < b.len() && (b[i].is_alphanumeric() || b[i] == '_' || (b[i] == ':' && i + 1 < b.len() && b[i + 1] == ':')) {
                i += if b[i] == ':' { 2 } else { 1 };
            }
            v.push(Tok::Word(b[st..i].iter().collect()));
        } else if c == '=' && i + 1 < b.len() && b[i + 1] == '>' {
            v.push(Tok::Punct("=>".into()));
            i += 2;
        } else if c == '-' && i + 1 < b.len() && b[i + 1] == '>' {
            v.push(Tok::Punct("->".into()));
            i += 2;
        } else {
            v.push(Tok::Punct(c.to_string()));
            i += 1;
        }
    }
    Ok(v)
}

/// The value of an argument token.
fn value(t: &Tok, vars: &HashMap<String, String>) -> Result<String, String> {
    match t {
        Tok::Str(s) | Tok::Num(s) => Ok(s.clone()),
        Tok::Word(w) => Ok(w.clone()),
        Tok::Var(n) => vars.get(n).cloned().ok_or_else(|| format!("${n} has no value this reader can see")),
        Tok::Punct(p) => Err(format!("unexpected '{p}'")),
    }
}

/// The arguments of a call, from the token after '(' to the matching ')':
/// named (-key => value) and positional.
fn args(t: &[Tok], vars: &HashMap<String, String>) -> Result<(HashMap<String, String>, Vec<String>, usize), String> {
    let mut named = HashMap::new();
    let mut pos = Vec::new();
    let mut i = 0;
    let mut depth = 0;
    while i < t.len() {
        match &t[i] {
            Tok::Punct(p) if p == ")" && depth == 0 => return Ok((named, pos, i + 1)),
            Tok::Punct(p) if p == "(" || p == "{" => depth += 1,
            Tok::Punct(p) if (p == ")" || p == "}") && depth > 0 => depth -= 1,
            Tok::Punct(p) if p == "," => {}
            tok => {
                if matches!(t.get(i + 1), Some(Tok::Punct(p)) if p == "=>") {
                    let k = value(tok, vars)?.trim_start_matches('-').to_ascii_lowercase();
                    let v = value(t.get(i + 2).ok_or("missing value")?, vars)?;
                    named.insert(k, v);
                    i += 3;
                    continue;
                }
                pos.push(value(tok, vars)?);
            }
        }
        i += 1;
    }
    Err("unbalanced parentheses".into())
}

fn port(s: Option<&String>) -> Result<u16, String> {
    match s {
        Some(p) => p.parse().map_err(|_| format!("bad port {p}")),
        None => Ok(3306),
    }
}

pub fn parse(text: &str) -> Result<Registry, String> {
    let t = tokens(&strip(text))?;
    let mut reg = Registry::default();
    let mut vars: HashMap<String, String> = HashMap::new();
    let mut i = 0;
    while i < t.len() {
        // my $x = 'value'; / $x = 'value';
        if let Tok::Var(n) = &t[i] {
            if matches!(t.get(i + 1), Some(Tok::Punct(p)) if p == "=") {
                if let Some(v @ (Tok::Str(_) | Tok::Num(_))) = t.get(i + 2) {
                    if matches!(t.get(i + 3), Some(Tok::Punct(p)) if p == ";") {
                        vars.insert(n.clone(), value(v, &vars)?);
                        i += 4;
                        continue;
                    }
                }
            }
        }
        // Module->method( or new Module(
        let call = match (&t[i], t.get(i + 1), t.get(i + 2), t.get(i + 3)) {
            (Tok::Word(m), Some(Tok::Punct(a)), Some(Tok::Word(f)), Some(Tok::Punct(p))) if a == "->" && p == "(" => Some((m.clone(), f.clone(), i + 4)),
            (Tok::Word(n), Some(Tok::Word(m)), Some(Tok::Punct(p)), _) if n == "new" && p == "(" => Some((m.clone(), "new".to_string(), i + 3)),
            _ => None,
        };
        let Some((module, func, at)) = call else {
            i += 1;
            continue;
        };
        let (named, pos, used) = args(&t[at..], &vars)?;
        let get = |k: &str| named.get(k).cloned().unwrap_or_default();
        match (module.as_str(), func.as_str()) {
            (m, "new") if m.ends_with("DBAdaptor") => {
                let group = if m.contains("::Variation::") {
                    "variation".to_string()
                } else if m.contains("::Funcgen::") {
                    "funcgen".to_string()
                } else if m.contains("::Compara::") {
                    "compara".to_string()
                } else {
                    named.get("group").cloned().unwrap_or_else(|| "core".into())
                };
                let species = named.get("species").cloned().ok_or_else(|| format!("{m}->new without -species"))?;
                let dbname = named.get("dbname").cloned().ok_or_else(|| format!("{m}->new without -dbname"))?;
                let driver = named.get("driver").map(|d| d.to_ascii_lowercase()).unwrap_or_else(|| "mysql".into());
                reg.dbs.push(RegDb {
                    group,
                    species,
                    host: get("host"),
                    port: port(named.get("port"))?,
                    user: get("user"),
                    pass: get("pass"),
                    dbname,
                    driver,
                });
            }
            (_, "load_registry_from_db") => {
                reg.servers.push(RegServer {
                    host: named.get("host").cloned().ok_or("load_registry_from_db without -host")?,
                    port: port(named.get("port"))?,
                    user: get("user"),
                    pass: get("pass"),
                    db_version: named.get("db_version").cloned(),
                });
            }
            (_, "add_alias") => {
                let (sp, al) = match (named.get("species"), named.get("alias")) {
                    (Some(s), Some(a)) => (s.clone(), a.clone()),
                    _ if pos.len() >= 2 => (pos[0].clone(), pos[1].clone()),
                    _ => return Err("add_alias needs a species and an alias".into()),
                };
                reg.aliases.insert(al.to_ascii_lowercase(), sp.clone());
                reg.aliases.insert(sp.to_ascii_lowercase(), sp);
            }
            (_, "load_registry_from_url" | "load_registry_from_multiple_dbs" | "load_all") => {
                return Err(format!("{func} is not supported; list the databases with DBAdaptor->new or load_registry_from_db"));
            }
            _ => {}
        }
        i = at + used;
    }
    for d in &reg.dbs {
        reg.aliases.entry(d.species.to_ascii_lowercase()).or_insert_with(|| d.species.clone());
    }
    Ok(reg)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn statements() {
        let r = parse(
            r#"
use Bio::EnsEMBL::DBSQL::DBAdaptor; # comment
my $host = '127.0.0.1';
Bio::EnsEMBL::DBSQL::DBAdaptor->new(-host => $host, -user => 'ens', -port => 3307,
  -dbname => 'saccharomyces_cerevisiae_core_115_4', -species => 'saccharomyces_cerevisiae', -group => 'core');
new Bio::EnsEMBL::Variation::DBSQL::DBAdaptor(-host => $host, -user => "ens", -dbname => 'v', -species => 'saccharomyces_cerevisiae');
Bio::EnsEMBL::Registry->load_registry_from_db(-host => 'h', -user => 'u', -port => 3306);
Bio::EnsEMBL::Registry->add_alias('saccharomyces_cerevisiae', 'Human');
1;
"#,
        )
        .unwrap();
        assert_eq!(r.dbs.len(), 2);
        assert_eq!(r.dbs[0].port, 3307);
        assert_eq!(r.dbs[0].host, "127.0.0.1");
        assert_eq!(r.dbs[1].group, "variation");
        assert_eq!(r.servers[0].host, "h");
        assert_eq!(r.species("human"), Some("saccharomyces_cerevisiae"));
        assert!(parse("my $x; Bio::EnsEMBL::DBSQL::DBAdaptor->new(-host => $y, -dbname => 'a', -species => 'b');").is_err());
    }
}
