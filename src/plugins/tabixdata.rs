//! BaseVepTabixPlugin: reads data lines from tabix-indexed files, mapping
//! chromosome names the way _get_source_chr_name does.

use crate::tabix::Tabix;
use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;
use std::sync::Mutex;

pub struct TabixFile {
    pub path: String,
    tbx: Mutex<Tabix>,
    valid: Vec<String>,
    chr_map: Mutex<HashMap<String, String>>,
    /// '#' header lines
    pub header: Vec<String>,
}

/// BaseVepTabixPlugin::check_file
pub fn check_file(file: &str) -> Result<(), String> {
    if file.is_empty() {
        return Err("ERROR: No file specified\n".into());
    }
    if !file.contains("tp://") {
        if !Path::new(file).exists() {
            return Err(format!("ERROR: Data file {file} not found\n"));
        }
        if !Path::new(&format!("{file}.tbi")).exists() {
            return Err(format!("ERROR: Tabix index file {file}.tbi not found - perhaps you need to create it first?\n"));
        }
    }
    Ok(())
}

impl TabixFile {
    pub fn open(file: &str) -> Result<TabixFile, String> {
        check_file(file)?;
        let t = Tabix::open(Path::new(file))?;
        let valid = t.seqnames().to_vec();
        let mut header = Vec::new();
        if let Ok(f) = std::fs::File::open(file) {
            let r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f));
            for l in r.lines() {
                let Ok(l) = l else { break };
                if !l.starts_with('#') {
                    break;
                }
                header.push(l);
            }
        }
        Ok(TabixFile { path: file.to_string(), tbx: Mutex::new(t), valid, chr_map: Mutex::new(HashMap::new()), header })
    }

    /// _get_source_chr_name (no synonyms)
    pub fn source_chr(&self, chr: &str) -> String {
        let mut m = self.chr_map.lock().unwrap();
        if let Some(c) = m.get(chr) {
            return c.clone();
        }
        let valid = |c: &str| self.valid.iter().any(|v| v == c);
        let mut mapped = chr.to_string();
        if !valid(chr) {
            if chr.len() >= 3 && chr[..3].eq_ignore_ascii_case("chr") {
                if valid(&chr[3..]) {
                    mapped = chr[3..].to_string();
                }
            } else if valid(&format!("chr{chr}")) {
                mapped = format!("chr{chr}");
            }
        }
        m.insert(chr.to_string(), mapped.clone());
        mapped
    }

    /// Lines of chr:s-e (1-based inclusive, as a tabix region string).
    pub fn query(&self, chr: &str, s: i64, e: i64) -> Vec<String> {
        let c = self.source_chr(chr);
        let mut t = self.tbx.lock().unwrap();
        t.query(&c, s, e).unwrap_or_default().into_iter().map(|l| l.trim_end_matches('\r').to_string()).collect()
    }
}

/// get_data over several files (expand_left/right 0: no data cache).
pub fn get_data<T>(files: &[TabixFile], chr: &str, s: i64, e: i64, mut parse: impl FnMut(&str, &TabixFile) -> Option<T>) -> Vec<T> {
    let mut out = Vec::new();
    for f in files {
        for l in f.query(chr, s, e) {
            if let Some(p) = parse(&l, f) {
                out.push(p);
            }
        }
    }
    out
}
