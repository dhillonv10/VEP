//! Reference FASTA access. Plain FASTA uses a `.fai` index (created in
//! memory if absent); gzip FASTA is streamed once per requested chromosome.
//! Whole chromosomes are held in memory, one at a time, upper-cased.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

struct FaiEntry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

pub struct Genome {
    path: PathBuf,
    gz: bool,
    index: HashMap<String, FaiEntry>,
    names: Vec<String>,
    lens: HashMap<String, i64>,
    current: Option<(String, Arc<Vec<u8>>)>,
    /// keep soft-masked (lower case) bases as they are
    pub keep_case: bool,
    /// sequences from elsewhere (the core database under --database)
    loader: Option<Loader>,
}

pub type Loader = Arc<dyn Fn(&str) -> Option<Arc<Vec<u8>>> + Send + Sync>;

fn is_gz(p: &Path) -> std::io::Result<bool> {
    let mut f = File::open(p)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

impl Genome {
    pub fn open(path: &Path) -> Result<Genome, String> {
        let gz = is_gz(path).map_err(|e| format!("cannot open FASTA {}: {e}", path.display()))?;
        let mut g = Genome { path: path.to_path_buf(), gz, index: HashMap::new(), names: vec![], lens: HashMap::new(), current: None, keep_case: false, loader: None };
        if gz {
            g.scan_names_gz()?;
        } else {
            let fai = PathBuf::from(format!("{}.fai", path.display()));
            if fai.exists() {
                g.read_fai(&fai)?;
            } else {
                g.build_fai()?;
            }
        }
        Ok(g)
    }

    /// A genome whose sequences come from a function.
    pub fn from_loader(names: Vec<String>, lens: HashMap<String, i64>, loader: Loader) -> Genome {
        Genome { path: PathBuf::new(), gz: false, index: HashMap::new(), names, lens, current: None, keep_case: false, loader: Some(loader) }
    }

    fn read_fai(&mut self, fai: &Path) -> Result<(), String> {
        let f = File::open(fai).map_err(|e| e.to_string())?;
        for line in BufReader::new(f).lines() {
            let line = line.map_err(|e| e.to_string())?;
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() < 5 {
                continue;
            }
            let num = |s: &str| s.parse::<u64>().map_err(|e| format!("bad .fai line '{line}': {e}"));
            self.names.push(p[0].to_string());
            self.index.insert(
                p[0].to_string(),
                FaiEntry { len: num(p[1])?, offset: num(p[2])?, line_bases: num(p[3])?, line_bytes: num(p[4])? },
            );
        }
        Ok(())
    }

    fn build_fai(&mut self) -> Result<(), String> {
        let f = File::open(&self.path).map_err(|e| e.to_string())?;
        let mut r = BufReader::with_capacity(1 << 20, f);
        let mut pos: u64 = 0;
        let mut line = Vec::new();
        let mut cur: Option<(String, FaiEntry)> = None;
        loop {
            line.clear();
            let n = r.read_until(b'\n', &mut line).map_err(|e| e.to_string())? as u64;
            if n == 0 {
                break;
            }
            if line[0] == b'>' {
                if let Some((name, e)) = cur.take() {
                    self.names.push(name.clone());
                    self.index.insert(name, e);
                }
                let name = String::from_utf8_lossy(&line[1..])
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                cur = Some((name, FaiEntry { len: 0, offset: pos + n, line_bases: 0, line_bytes: 0 }));
            } else if let Some((_, e)) = cur.as_mut() {
                let bases = line.iter().filter(|b| !b.is_ascii_whitespace()).count() as u64;
                if e.line_bases == 0 {
                    e.line_bases = bases;
                    e.line_bytes = n;
                }
                e.len += bases;
            }
            pos += n;
        }
        if let Some((name, e)) = cur.take() {
            self.names.push(name.clone());
            self.index.insert(name, e);
        }
        Ok(())
    }

    fn scan_names_gz(&mut self) -> Result<(), String> {
        let f = File::open(&self.path).map_err(|e| e.to_string())?;
        let r = BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f));
        let mut cur: Option<String> = None;
        let mut n = 0i64;
        for line in r.split(b'\n') {
            let line = line.map_err(|e| e.to_string())?;
            if line.first() == Some(&b'>') {
                if let Some(c) = cur.take() {
                    self.lens.insert(c, n);
                }
                let name = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
                self.names.push(name.clone());
                cur = Some(name);
                n = 0;
            } else {
                n += line.iter().filter(|b| !b.is_ascii_whitespace()).count() as i64;
            }
        }
        if let Some(c) = cur.take() {
            self.lens.insert(c, n);
        }
        Ok(())
    }

    /// Sequence lengths by name.
    pub fn lengths(&self) -> HashMap<String, i64> {
        let mut m = self.lens.clone();
        for (k, e) in &self.index {
            m.insert(k.clone(), e.len as i64);
        }
        m
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Resolve a VCF/GFF chromosome name to a name present in the FASTA.
    pub fn resolve(&self, name: &str) -> Option<String> {
        let has = |n: &str| self.names.iter().any(|x| x == n);
        if has(name) {
            return Some(name.to_string());
        }
        let alts: Vec<String> = match name {
            "MT" => vec!["chrM".into(), "M".into(), "chrMT".into()],
            "chrM" | "M" => vec!["MT".into(), "chrMT".into()],
            _ => {
                if let Some(s) = name.strip_prefix("chr") {
                    vec![s.to_string()]
                } else {
                    vec![format!("chr{name}")]
                }
            }
        };
        alts.into_iter().find(|n| has(n))
    }

    /// Load (and cache) a whole chromosome.
    pub fn chrom(&mut self, name: &str) -> Option<Arc<Vec<u8>>> {
        let real = self.resolve(name)?;
        if let Some((n, s)) = &self.current {
            if *n == real {
                return Some(s.clone());
            }
        }
        let arc = match &self.loader {
            Some(l) => l(&real)?,
            None => Arc::new(if self.gz { self.load_gz(&real) } else { self.load_plain(&real) }?),
        };
        self.current = Some((real, arc.clone()));
        Some(arc)
    }

    fn load_plain(&self, name: &str) -> Option<Vec<u8>> {
        let e = self.index.get(name)?;
        let mut f = File::open(&self.path).ok()?;
        f.seek(SeekFrom::Start(e.offset)).ok()?;
        let nlines = if e.line_bases == 0 { 0 } else { e.len.div_ceil(e.line_bases) };
        let mut raw = vec![0u8; (nlines * e.line_bytes).max(e.len) as usize];
        let mut got = 0;
        while got < raw.len() {
            let n = f.read(&mut raw[got..]).ok()?;
            if n == 0 {
                break;
            }
            got += n;
        }
        raw.truncate(got);
        let mut seq: Vec<u8> = Vec::with_capacity(e.len as usize);
        for &b in &raw {
            if b == b'>' {
                break;
            }
            if !b.is_ascii_whitespace() {
                seq.push(if self.keep_case { b } else { b.to_ascii_uppercase() });
                if seq.len() as u64 == e.len {
                    break;
                }
            }
        }
        Some(seq)
    }

    fn load_gz(&self, name: &str) -> Option<Vec<u8>> {
        let f = File::open(&self.path).ok()?;
        let r = BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f));
        let mut seq = Vec::new();
        let mut inside = false;
        for line in r.split(b'\n') {
            let line = line.ok()?;
            if line.first() == Some(&b'>') {
                if inside {
                    break;
                }
                let n = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
                inside = n == name;
            } else if inside {
                seq.extend(line.iter().filter(|b| !b.is_ascii_whitespace()).map(|b| if self.keep_case { *b } else { b.to_ascii_uppercase() }));
            }
        }
        if inside { Some(seq) } else { None }
    }
}

/// 1-based inclusive fetch from a chromosome; positions outside are dropped.
pub fn subseq(chrom: &[u8], start: i64, end: i64) -> String {
    if end < start {
        return String::new();
    }
    let s = (start.max(1) - 1) as usize;
    let e = (end.min(chrom.len() as i64)).max(0) as usize;
    if s >= e {
        return String::new();
    }
    String::from_utf8_lossy(&chrom[s..e]).into_owned()
}
