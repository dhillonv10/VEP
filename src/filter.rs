//! Bio::EnsEMBL::VEP::FilterSet: the filter language of filter_vep and
//! --transcript_filter.
//!
//! A filter string such as `SIFT < 0.1 and (Consequence is missense_variant
//! or IMPACT is HIGH)` is parsed into a tree of nodes; each leaf compares a
//! field of a record (a Perl hash of optional strings) with a value. The
//! tokenizer, operator synonyms, field synonym lookup, numeric extraction
//! from values like `tolerated(0.05)`, multi-value fields and the and/or
//! arithmetic all follow the Perl module, quirks included.

use crate::perl;
use regex::Regex;
use std::collections::{HashMap, HashSet};
use std::sync::Mutex;

/// A record: field name to value (`None` is Perl's undef; a missing key
/// is a field that does not exist).
pub type Data = HashMap<std::sync::Arc<str>, Option<String>, FxBuild>;

/// A fast, non-keyed hash (FxHash) for field maps: filter_vep builds one
/// per consequence of every line, and nothing depends on their order.
#[derive(Default, Clone, Copy)]
pub struct FxBuild;

pub struct FxHasher(u64);

impl std::hash::BuildHasher for FxBuild {
    type Hasher = FxHasher;
    fn build_hasher(&self) -> FxHasher {
        FxHasher(0)
    }
}

impl std::hash::Hasher for FxHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        let mut c = bytes.chunks_exact(8);
        for w in &mut c {
            self.0 = (self.0.rotate_left(5) ^ u64::from_le_bytes(w.try_into().unwrap())).wrapping_mul(K);
        }
        for &b in c.remainder() {
            self.0 = (self.0.rotate_left(5) ^ b as u64).wrapping_mul(K);
        }
    }
    fn write_u8(&mut self, i: u8) {
        self.write(&[i]);
    }
}

/// Descendant term names of an ontology term, for `is_child`.
pub type Ontology = Box<dyn Fn(&str) -> Result<Vec<String>, String> + Send + Sync>;

#[derive(Clone, Debug)]
enum Val {
    S(String),
    /// `in` lists: the set, and its members in input order.
    Set(HashSet<String>, Vec<String>),
}

#[derive(Debug, Default)]
struct Node {
    or: bool,
    not: bool,
    field: Option<String>,
    op: String,
    value: Option<Val>,
    components: Vec<usize>,
    parent: Option<usize>,
    is_root: bool,
}

pub struct FilterSet {
    nodes: Vec<Node>,
    synonyms: Mutex<HashMap<String, Option<String>>>,
    limit_synonym_search: std::sync::atomic::AtomicBool,
    ontology: Option<Ontology>,
    descendants: Mutex<HashMap<String, Vec<String>>>,
    regexes: Mutex<HashMap<String, Option<Regex>>>,
}

const OPERATORS: &[&str] = &["eq", "ne", "gt", "lt", "gte", "lte", "ex", "nex", "re", "nre", "in", "is_child"];

fn op_synonym(w: &str) -> Option<&'static str> {
    Some(match w {
        ">" => "gt",
        ">=" => "gte",
        "<" => "lt",
        "<=" => "lte",
        "is" => "eq",
        "=" => "eq",
        "!=" => "ne",
        "exists" => "ex",
        "defined" => "ex",
        "match" | "matches" | "regex" => "re",
        _ => return None,
    })
}

fn is_word_char(c: char) -> bool {
    !(c == '(' || c == ')' || c == '^' || c.is_whitespace())
}

/// One step of `m/([^\(^\)^\s]*?)(\s|\(|\)|$)/g` from byte `p`: the word,
/// the separator and the end of the match. `zero_at_end` says whether the
/// previous match was the zero-length one at the end of the string.
fn next_token(s: &str, p: usize, zero_at_end: bool) -> Option<(&str, &str, usize)> {
    let mut start = p;
    loop {
        if start >= s.len() {
            return if zero_at_end { None } else { Some(("", "", s.len())) };
        }
        let rest = &s[start..];
        let wlen: usize = rest.chars().take_while(|&c| is_word_char(c)).map(|c| c.len_utf8()).sum();
        let i = start + wlen;
        match s[i..].chars().next() {
            None => return Some((&s[start..i], "", i)),
            Some(c) if c == '(' || c == ')' || c.is_whitespace() => return Some((&s[start..i], &s[i..i + c.len_utf8()], i + c.len_utf8())),
            Some(_) => {
                // a '^' stops the word: no match starting here
                start += s[start..].chars().next().map(|c| c.len_utf8()).unwrap_or(1);
            }
        }
    }
}

impl FilterSet {
    pub fn new(filters: &[String]) -> Result<FilterSet, String> {
        let mut fs = FilterSet {
            nodes: vec![Node { is_root: true, ..Default::default() }],
            synonyms: Mutex::new(HashMap::new()),
            limit_synonym_search: false.into(),
            ontology: None,
            descendants: Mutex::new(HashMap::new()),
            regexes: Mutex::new(HashMap::new()),
        };
        for f in filters {
            fs.parse(f)?;
        }
        Ok(fs)
    }

    fn new_node(&mut self, or: bool, parent: Option<usize>) -> usize {
        self.nodes.push(Node { or, parent, ..Default::default() });
        self.nodes.len() - 1
    }

    fn parse(&mut self, s: &str) -> Result<(), String> {
        let mut cur = self.new_node(false, Some(0));
        let mut p = 0;
        let mut zero = false;
        while let Some((word, sep, end)) = next_token(s, p, zero) {
            zero = word.is_empty() && sep.is_empty();
            p = end;
            if word.is_empty() && sep.is_empty() {
                let parent = self.nodes[cur].parent;
                if !parent.is_some_and(|q| self.nodes[q].is_root) {
                    return Err("ERROR: Error parsing filter string - incomplete parentheses sets?\n".into());
                }
                self.finish(cur)?;
                self.nodes[parent.unwrap()].components.push(cur);
            }
            if !word.is_empty() {
                if word == "and" || word == "or" {
                    let parent = self.nodes[cur].parent.ok_or("ERROR: Error parsing filter string - incomplete parentheses sets?\n")?;
                    self.finish(cur)?;
                    self.nodes[parent].components.push(cur);
                    cur = self.new_node(word == "or", Some(parent));
                } else if word == "not" {
                    self.nodes[cur].not = true;
                } else if !perl::truthy(self.nodes[cur].field.as_deref()) {
                    self.nodes[cur].field = Some(word.to_string());
                } else if self.nodes[cur].op.is_empty() {
                    let op = if OPERATORS.contains(&word) {
                        word
                    } else {
                        op_synonym(word).ok_or_else(|| format!("ERROR: No such operator \"{word}\"\n"))?
                    };
                    self.nodes[cur].op = op.to_string();
                } else if self.nodes[cur].value.is_none() {
                    self.nodes[cur].value = Some(Val::S(word.to_string()));
                }
            }
            if sep == "(" {
                cur = self.new_node(false, Some(cur));
            } else if sep == ")" {
                let parent = self.nodes[cur].parent.ok_or("ERROR: Error parsing filter string - incomplete parentheses sets?\n")?;
                self.finish(cur)?;
                self.nodes[parent].components.push(cur);
                cur = parent;
            }
        }
        Ok(())
    }

    fn finish(&mut self, i: usize) -> Result<(), String> {
        let n = &mut self.nodes[i];
        if n.op.is_empty() {
            n.op = "ex".into();
        }
        if n.value.is_none() {
            if n.op == "ne" {
                n.op = "nex".into();
            }
            if n.op == "is" {
                n.op = "ex".into();
            }
        }
        if n.op == "in" {
            let list = match &n.value {
                Some(Val::S(s)) if perl::truthy(Some(s)) => s.clone(),
                Some(Val::Set(..)) => return Ok(()),
                _ => return Err("ERROR: No list/file given\n".into()),
            };
            let members: Vec<String> = if list.find(',').is_some_and(|k| k > 0 && k + 1 < list.len()) {
                perl::split_drop_trailing(&list, ',').into_iter().map(String::from).collect()
            } else if std::path::Path::new(&list).exists() {
                let text = std::fs::read(&list).map_err(|_| format!("ERROR: Could not read from file {list}\n"))?;
                // while(<IN>) { chomp; s/\r|(?>\v|\x0D\x0A)//g }
                String::from_utf8_lossy(&text)
                    .split_inclusive('\n')
                    .map(|l| l.chars().filter(|&c| !matches!(c, '\r' | '\n' | '\x0B' | '\x0C' | '\u{85}' | '\u{2028}' | '\u{2029}')).collect())
                    .collect()
            } else {
                return Err(format!("ERROR: Could not find/parse list {list}\n"));
            };
            n.value = Some(Val::Set(members.iter().cloned().collect(), members));
        }
        Ok(())
    }

    /// Use the given ontology for `is_child`.
    pub fn set_ontology(&mut self, o: Ontology) {
        self.ontology = Some(o);
    }

    /// When on, a field name that matches no data field is remembered as
    /// missing after the first lookup.
    pub fn limit_synonym_search(&self, on: bool) {
        self.limit_synonym_search.store(on, std::sync::atomic::Ordering::Relaxed);
    }

    /// Whether any leaf of the filter uses `is_child`.
    pub fn uses_is_child(&self) -> bool {
        self.nodes.iter().any(|n| n.op == "is_child")
    }

    /// FilterSet::evaluate: a count, true when non-zero.
    pub fn evaluate(&self, data: &Data) -> Result<i64, String> {
        self.eval_node(0, data)
    }

    pub fn passes(&self, data: &Data) -> Result<bool, String> {
        Ok(self.evaluate(data)? != 0)
    }

    fn eval_node(&self, i: usize, data: &Data) -> Result<i64, String> {
        let n = &self.nodes[i];
        let mut ret: i64 = 1;
        if !n.components.is_empty() {
            for &c in &n.components {
                let v = self.eval_node(c, data)?;
                if self.nodes[c].or {
                    ret += v;
                } else {
                    ret *= v;
                }
            }
        } else {
            let field = n.field.as_deref().unwrap_or("");
            let input = self.get_input(field, n.value.as_ref(), data)?;
            let mut value = n.value.clone();
            if let Some(Val::S(v)) = &n.value {
                if let Some(f) = v.strip_prefix('#') {
                    match self.get_input(f, None, data)? {
                        Some(x) => value = Some(Val::S(x)),
                        None => return Ok(0),
                    }
                }
            }
            if value.is_some() && input.is_none() {
                ret = 0;
            } else {
                let multi = input.as_deref().and_then(|s| {
                    let b = s.as_bytes();
                    (1..b.len()).find(|&k| b[k - 1].is_ascii_digit() && (b[k] == b',' || b[k] == b'&')).map(|k| b[k] as char)
                });
                ret = match (multi, input.as_deref()) {
                    (Some(d), Some(s)) => {
                        let mut found = 0;
                        for part in perl::split_drop_trailing(s, d) {
                            if self.predicate(&n.op, Some(part), value.as_ref())? != 0 {
                                found = 1;
                            }
                        }
                        found
                    }
                    _ => self.predicate(&n.op, input.as_deref(), value.as_ref())?,
                };
            }
        }
        if n.not {
            ret = (ret == 0) as i64;
        }
        Ok(ret)
    }

    fn regex(&self, pat: &str) -> Option<Regex> {
        let mut c = self.regexes.lock().unwrap();
        c.entry(pat.to_string()).or_insert_with(|| Regex::new(&format!("(?i){pat}")).ok()).clone()
    }

    fn predicate(&self, op: &str, input: Option<&str>, value: Option<&Val>) -> Result<i64, String> {
        let vs: Option<&str> = match value {
            Some(Val::S(s)) => Some(s),
            _ => None,
        };
        let b = |x: bool| x as i64;
        let numc = |f: fn(f64, f64) -> bool| f(perl::num(input.unwrap_or("")), perl::num(vs.unwrap_or("")));
        Ok(match op {
            "eq" => b(input.unwrap_or("") == vs.unwrap_or("")),
            "ne" => b(input.unwrap_or("") != vs.unwrap_or("")),
            "gt" => b(numc(|a, c| a > c)),
            "lt" => b(numc(|a, c| a < c)),
            "gte" => b(numc(|a, c| a >= c)),
            "lte" => b(numc(|a, c| a <= c)),
            "ex" => b(input.is_some()),
            "nex" => b(input.is_none()),
            "re" | "nre" => {
                let m = match self.regex(vs.unwrap_or("")) {
                    Some(r) => r.is_match(input.unwrap_or("")),
                    None => return Err(format!("ERROR: Invalid regular expression \"{}\"\n", vs.unwrap_or(""))),
                };
                b(if op == "re" { m } else { !m })
            }
            "in" => match value {
                Some(Val::Set(s, _)) => b(s.contains(input.unwrap_or(""))),
                _ => 0,
            },
            "is_child" => {
                let child = input.unwrap_or("");
                let parent = vs.unwrap_or("");
                if self.predicate("re", input, value)? != 0 {
                    return Ok(1);
                }
                let mut cache = self.descendants.lock().unwrap();
                if !cache.contains_key(parent) {
                    let o = self.ontology.as_ref().ok_or("ERROR: No ontology adaptor set")?;
                    cache.insert(parent.to_string(), o(parent)?);
                }
                cache[parent].iter().filter(|d| d.eq_ignore_ascii_case(child)).count() as i64
            }
            _ => 0,
        })
    }

    /// FilterSet::get_input
    fn get_input(&self, field: &str, value: Option<&Val>, data: &Data) -> Result<Option<String>, String> {
        let mut input: Option<String> = None;
        if let Some(v) = data.get(field) {
            input = v.clone();
        } else {
            let mut syn = self.synonyms.lock().unwrap();
            if let Some(s) = syn.get(field) {
                input = s.as_ref().and_then(|k| data.get(k.as_str()).cloned().flatten());
            } else {
                let lc = field.to_lowercase();
                let uc = field.to_uppercase();
                let us = format!("_{field}");
                if let Some(k) = [lc, uc, us].into_iter().find(|k| data.contains_key(k.as_str())) {
                    input = data[k.as_str()].clone();
                    syn.insert(field.to_string(), Some(k));
                } else {
                    let re = Regex::new(&format!("(?i)^{field}")).or_else(|_| Regex::new(&format!("(?i)^{}", regex::escape(field)))).unwrap();
                    let matches: Vec<&str> = data.keys().map(|k| &**k).filter(|k| re.is_match(k)).collect();
                    if matches.len() == 1 {
                        // remembered, but this lookup still returns undef
                        syn.insert(field.to_string(), Some(matches[0].to_string()));
                    } else if matches.len() > 1 {
                        let mut m: Vec<&str> = matches;
                        m.sort();
                        return Err(format!("ERROR: Multiple data fields found matching query field \"{field}\": {}", m.join(", ")));
                    } else if self.limit_synonym_search.load(std::sync::atomic::Ordering::Relaxed) {
                        syn.insert(field.to_string(), None);
                    }
                }
            }
        }
        // mixed text/number values such as "tolerated(0.05)"
        if let Some(inp) = &input {
            if field != "CELL_TYPE" && !field.contains("HGVS") {
                let (text, num) = split_text_num(inp);
                if !num.is_empty() {
                    let v: Option<String> = match value {
                        Some(Val::S(s)) => Some(s.clone()),
                        Some(Val::Set(_, l)) => l.first().cloned(),
                        None => None,
                    };
                    let numeric = v.as_deref().is_some_and(|v| perl::truthy(Some(v)) && v.bytes().all(|c| c == b'-' || c.is_ascii_digit() || c == b'.' || c == b'e'));
                    if numeric {
                        let t = text.unwrap_or("");
                        input = Some(if is_number(t) { t.to_string() } else { num.to_string() });
                    }
                }
            }
        }
        Ok(input)
    }
}

/// `/([\w\.\-]+)?\:?\(?([\-\d\.e]*)\)?/` at the start of the string.
fn split_text_num(s: &str) -> (Option<&str>, &str) {
    let tl: usize = s.chars().take_while(|&c| c.is_alphanumeric() || c == '_' || c == '.' || c == '-').map(|c| c.len_utf8()).sum();
    let text = if tl > 0 { Some(&s[..tl]) } else { None };
    let mut r = &s[tl..];
    r = r.strip_prefix(':').unwrap_or(r);
    r = r.strip_prefix('(').unwrap_or(r);
    let nl = r.bytes().take_while(|&c| c == b'-' || c.is_ascii_digit() || c == b'.' || c == b'e').count();
    (text, &r[..nl])
}

/// `/^\-?\d+\.?\d*(e\-?\d+)?$/`
fn is_number(s: &str) -> bool {
    static RE: std::sync::LazyLock<Regex> = std::sync::LazyLock::new(|| Regex::new(r"^-?\d+\.?\d*(e-?\d+)?$").unwrap());
    RE.is_match(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(kv: &[(&str, Option<&str>)]) -> Data {
        kv.iter().map(|(k, v)| (std::sync::Arc::from(*k), v.map(String::from))).collect()
    }

    fn ev(f: &str, data: &Data) -> i64 {
        FilterSet::new(&[f.to_string()]).unwrap().evaluate(data).unwrap()
    }

    #[test]
    fn basics() {
        let data = d(&[("SIFT", Some("deleterious(0.01)")), ("IMPACT", Some("HIGH")), ("Consequence", Some("missense_variant&splice_region_variant")), ("AF", Some("0.2,0.4"))]);
        assert_eq!(ev("SIFT < 0.05", &data), 1);
        // the full value is compared, as in VEP
        assert_eq!(ev("SIFT is deleterious", &data), 0);
        assert_eq!(ev("SIFT match deleterious", &data), 1);
        assert_eq!(ev("IMPACT is HIGH and SIFT > 0.5", &data), 0);
        assert_eq!(ev("IMPACT is LOW or SIFT < 0.5", &data), 1);
        assert_eq!(ev("not IMPACT is LOW", &data), 1);
        assert_eq!(ev("Consequence match splice", &data), 1);
        assert_eq!(ev("AF > 0.3", &data), 1);
        assert_eq!(ev("AF > 0.5", &data), 0);
        assert_eq!(ev("impact = HIGH", &data), 1);
        assert_eq!(ev("IMPACT in HIGH,MODERATE", &data), 1);
        assert_eq!(ev("(IMPACT is LOW or IMPACT is HIGH) and SIFT", &data), 1);
        assert_eq!(ev("PolyPhen", &data), 0);
        assert_eq!(ev("not PolyPhen", &data), 1);
        assert!(FilterSet::new(&["(IMPACT is HIGH".to_string()]).is_err());
        assert!(FilterSet::new(&["IMPACT foo HIGH".to_string()]).is_err());
    }

    #[test]
    fn caret_dropped() {
        let data = d(&[("SYMBOL", Some("BRCA2"))]);
        assert_eq!(ev("SYMBOL match ^BRCA", &data), 1);
    }
}

/// The fields of a GFF/GTF-built transcript as --transcript_filter sees
/// them: the keys of VEP's Bio::EnsEMBL::Transcript hash at filter time.
/// References (slice, translation, ...) are present but opaque.
pub fn transcript_record(tr: &crate::transcript::Transcript) -> Data {
    let mut d = Data::default();
    let mut put = |k: &str, v: Option<String>| {
        d.insert(k.into(), v);
    };
    let opaque = |class: &str| Some(format!("{class}=HASH(0x0)"));
    if let Some(c) = &tr.cache {
        for (k, v) in &c.members {
            put(k, v.clone());
        }
        return d;
    }
    put("stable_id", Some(tr.id.clone()));
    put("version", tr.version.clone());
    put("biotype", Some(tr.biotype.clone()));
    put("start", Some(tr.start.to_string()));
    put("end", Some(tr.end.to_string()));
    put("strand", Some(tr.strand.to_string()));
    put("_gene_stable_id", tr.gene_id.clone());
    put("_gene_symbol", tr.symbol.clone().filter(|s| s != "-"));
    put("_gene_version", tr.gene_version.clone());
    put("_source_cache", Some(tr.source.clone()));
    put("slice", opaque("Bio::EnsEMBL::Slice"));
    put("attributes", Some("ARRAY(0x0)".into()));
    put("_trans_exon_array", Some("ARRAY(0x0)".into()));
    if tr.canonical {
        put("is_canonical", Some("1".into()));
    }
    if let Some(c) = &tr.coding {
        put("cdna_coding_start", Some(c.cdna_coding_start.to_string()));
        put("cdna_coding_end", Some(c.cdna_coding_end.to_string()));
        put("translation", opaque("Bio::EnsEMBL::Translation"));
        put("_variation_effect_feature_cache", Some("HASH(0x0)".into()));
        if let Some(p) = &c.protein_id {
            put("_protein", Some(p.clone()));
        }
    }
    d
}
