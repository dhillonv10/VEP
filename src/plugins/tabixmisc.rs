//! Tabix-file lookups keyed on variant and feature: TranscriptAnnotator.

use super::scores::pv;
use super::tabixdata::{Rec, TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("TranscriptAnnotator", transcript_annotator)]
}

/// Perl `split /\t/`: trailing empty fields are dropped.
pub fn perl_split_tab(l: &str) -> Vec<String> {
    let mut v: Vec<String> = l.split('\t').map(String::from).collect();
    while v.last().is_some_and(|s| s.is_empty()) {
        v.pop();
    }
    v
}

/// The last line `tabix -h FILE 1:1-1` prints.
pub fn last_header_line(f: &TabixFile) -> String {
    let mut last = f.header.last().cloned().unwrap_or_default();
    if let Some(l) = f.query_exact("1", 1, 1).pop() {
        last = l;
    }
    last.strip_prefix('#').map(String::from).unwrap_or(last)
}

/// File::Basename basename with `s/\.[^.]*?(.gz)?$//g`
pub fn basename_without_ext(file: &str) -> String {
    let b = file.rsplit('/').next().unwrap_or(file);
    let re = regex::Regex::new(r"\.[^.]*?(.gz)?$").unwrap();
    re.replace_all(b, "").into_owned()
}

/// A record with a position, alleles, a feature id and result values.
#[derive(Clone, Debug, Default)]
pub struct KeyedRec {
    pub start: i64,
    pub end: i64,
    pub r: String,
    pub alt: String,
    pub id: String,
    pub result: Vec<(String, V)>,
}

impl Rec for KeyedRec {
    fn start(&self) -> i64 {
        self.start
    }
    fn end(&self) -> i64 {
        self.end
    }
}

// --------------------------------------------------- TranscriptAnnotator

struct TranscriptAnnotator {
    src: TabixSource<KeyedRec>,
    colnames: Vec<String>,
    cols: Vec<String>,
    trim: bool,
}

fn transcript_annotator(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let trim = h.get("trim").map(|v| crate::perl::truthy(Some(v))).unwrap_or(true);
    let Some(file) = h.get("file").cloned() else {
        return Err("\nERROR: No file specified\nTry using 'file=path/to/file.txt.gz'\n".into());
    };
    let mut src = TabixSource::open(&[file.clone()])?;
    src.user_params(&h);
    let last = last_header_line(&src.files[0]);
    let mut cols: Vec<String> = perl_split_tab(&last);
    if trim {
        cols = cols.into_iter().map(|c| c.trim().to_string()).collect();
    }
    for (i, v) in ["chr", "pos", "ref", "alt", "tr"].iter().enumerate() {
        let re = regex::Regex::new(&format!("(?i)^{v}")).unwrap();
        if !cols.iter().any(|c| re.is_match(c)) {
            eprintln!("WARNING: Name of column {i} ('{}') should start with '{v}'", cols.get(i).map(|s| s.as_str()).unwrap_or(""));
        }
    }
    let mut colnames: Vec<String> = cols.into_iter().skip(5).collect();
    let mut sel: Vec<String> = Vec::new();
    if let Some(c) = h.get("cols").filter(|c| crate::perl::truthy(Some(c))) {
        let mut invalid = Vec::new();
        for col in c.split(':') {
            let ok = regex::Regex::new(&format!("^{col}$")).map(|re| colnames.iter().any(|n| re.is_match(n))).unwrap_or(false);
            if ok {
                sel.push(col.to_string());
            } else {
                invalid.push(col.to_string());
            }
        }
        let valid = format!("Valid column names: {}\n", colnames.join(", "));
        if sel.is_empty() {
            return Err(format!("ERROR: no valid columns selected. {valid}"));
        } else if !invalid.is_empty() {
            eprint!("WARNING: columns {} not found in {file}. {valid}", invalid.join(", "));
        }
    } else {
        sel = colnames.clone();
    }
    if h.get("prefix").map(|p| p.as_str()) != Some("0") {
        let pre = h.get("prefix").filter(|p| crate::perl::truthy(Some(p))).cloned().unwrap_or_else(|| basename_without_ext(&file));
        colnames = colnames.into_iter().map(|c| format!("{pre}_{c}")).collect();
        sel = sel.into_iter().map(|c| format!("{pre}_{c}")).collect();
    }
    Ok(Box::new(TranscriptAnnotator { src, colnames, cols: sel, trim }))
}

impl Plugin for TranscriptAnnotator {
    fn name(&self) -> &str {
        "TranscriptAnnotator"
    }
    fn header(&self) -> Vec<(String, String)> {
        let f = &self.src.files[0].path;
        let mut out: Vec<(String, String)> = Vec::new();
        for c in &self.cols {
            if !out.iter().any(|(k, _)| k == c) {
                // keys missing from colnames come out undef
                let d = if self.colnames.contains(c) { format!("column from {f}") } else { String::new() };
                out.push((c.clone(), d));
            }
        }
        out
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let mut ids = vec![t.id.clone()];
        if let Some(r) = t.cache.as_ref().and_then(|c| c.refseq.clone()).filter(|r| r != "-") {
            ids.extend(r.split(',').map(String::from).filter(|s| !s.is_empty()));
        }
        let (colnames, cols, trim) = (self.colnames.clone(), self.cols.clone(), self.trim);
        let parse = move |l: &str, _: &TabixFile| -> Option<KeyedRec> {
            let mut d = perl_split_tab(l);
            if trim {
                d = d.into_iter().map(|x| x.trim().to_string()).collect();
            }
            let g = |i: usize| d.get(i).cloned().unwrap_or_default();
            let start = crate::perl::num(&g(1)) as i64;
            let result = cols
                .iter()
                .map(|c| (c.clone(), pv(colnames.iter().position(|n| n == c).and_then(|i| d.get(5 + i)).map(|s| s.as_str()))))
                .collect();
            Some(KeyedRec { start, end: start, r: g(2), alt: g(3), id: g(4), result })
        };
        let data = match self.src.get_data(&p.vf.chr, p.vf.start - 2, p.vf.end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        for d in data {
            if ids.contains(&d.id) && p.vf_matches(&d.r, &d.alt, d.start) {
                return Out::Fields(d.result);
            }
        }
        Out::none()
    }
}
