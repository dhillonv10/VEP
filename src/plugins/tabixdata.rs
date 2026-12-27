//! BaseVepTabixPlugin: data lines from tabix-indexed files, with its
//! expand_left/expand_right region cache, result cache and the chromosome
//! name mapping of _get_source_chr_name.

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
        if !Path::new(&format!("{file}.tbi")).exists() && !Path::new(&format!("{file}.csi")).exists() {
            return Err(format!("ERROR: Tabix index file {file}.tbi not found - perhaps you need to create it first?\n"));
        }
    }
    Ok(())
}

impl TabixFile {
    pub fn open(file: &str) -> Result<TabixFile, String> {
        check_file(file)?;
        let mut t = Tabix::open_any(file)?;
        let valid = t.seqnames().to_vec();
        // tabix -h: the leading lines that start with the comment character
        // (lines skipped with -S are not printed)
        let (meta, _) = t.meta_skip();
        let mut header = Vec::new();
        if crate::tabix::is_remote(file) {
            header = t.header_lines().unwrap_or_default();
        } else if let Ok(f) = std::fs::File::open(file) {
            let r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f));
            for l in r.lines() {
                let Ok(l) = l else { break };
                if l.as_bytes().first() != Some(&meta) {
                    break;
                }
                header.push(l);
            }
        }
        Ok(TabixFile { path: file.to_string(), tbx: Mutex::new(t), valid, chr_map: Mutex::new(HashMap::new()), header })
    }

    /// `tabix -l`
    pub fn seqnames(&self) -> &[String] {
        &self.valid
    }

    /// The last '#' header line, without the '#', split on tabs
    /// (`tabix -h file 1:1-1`, last line).
    pub fn columns(&self) -> Vec<String> {
        self.header.last().map(|l| l.trim_start_matches('#').split('\t').map(String::from).collect()).unwrap_or_default()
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

    /// `tabix FILE chr:s-e` as the command line reads it: no chromosome
    /// name mapping.
    pub fn query_exact(&self, chr: &str, s: i64, e: i64) -> Vec<String> {
        if !self.valid.iter().any(|v| v == chr) {
            return vec![];
        }
        let mut t = self.tbx.lock().unwrap();
        t.query(chr, s.max(1), e).unwrap_or_default().into_iter().map(|l| l.trim_end_matches('\r').to_string()).collect()
    }

    /// Lines of chr:s-e (a tabix region: 1-based inclusive; s < 1 reads as 1).
    pub fn query(&self, chr: &str, s: i64, e: i64) -> Vec<String> {
        let c = self.source_chr(chr);
        let mut t = self.tbx.lock().unwrap();
        t.query(&c, s.max(1), e).unwrap_or_default().into_iter().map(|l| l.trim_end_matches('\r').to_string()).collect()
    }
}

/// get_data over several files with expand_left/right 0 (no data cache).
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

/// Records parsed by a plugin: `start`/`end` are its get_start/get_end.
pub trait Rec: Clone + Send {
    fn start(&self) -> i64;
    fn end(&self) -> i64;
}

type Region<T> = (i64, i64, Vec<(String, T)>);

struct Cache<T> {
    /// per chromosome: regions and their data, oldest first
    regions: HashMap<String, Vec<Region<T>>>,
    results: HashMap<String, Vec<T>>,
    order: Vec<String>,
}

/// A BaseVepTabixPlugin's files and caches.
pub struct TabixSource<T> {
    pub files: Vec<TabixFile>,
    pub expand_left: i64,
    pub expand_right: i64,
    pub cache_size: usize,
    cache: Mutex<HashMap<Option<usize>, Cache<T>>>,
    /// files() checks the files when data is first read: a bad file makes
    /// every run fail rather than the plugin
    err: Option<String>,
}

impl<T: Rec> TabixSource<T> {
    pub fn new(files: Vec<TabixFile>) -> TabixSource<T> {
        TabixSource { files, expand_left: 0, expand_right: 1_000_000, cache_size: 1, cache: Mutex::new(HashMap::new()), err: None }
    }

    /// Files from BaseVepTabixPlugin::files, checked on first use.
    pub fn open_lazy(paths: &[String]) -> TabixSource<T> {
        match Self::open(paths) {
            Ok(s) => s,
            Err(e) => {
                let mut s = Self::new(vec![]);
                s.err = Some(e);
                s
            }
        }
    }

    pub fn open(paths: &[String]) -> Result<TabixSource<T>, String> {
        let mut files = Vec::new();
        for p in paths {
            files.push(TabixFile::open(p)?);
        }
        Ok(Self::new(files))
    }

    /// expand_left(0); expand_right(0)
    pub fn no_expand(mut self) -> Self {
        self.expand_left = 0;
        self.expand_right = 0;
        self
    }

    /// get_user_params: expand_left, expand_right, cache_size
    pub fn user_params(&mut self, h: &HashMap<String, String>) {
        if let Some(v) = h.get("expand_left") {
            self.expand_left = crate::perl::num(v) as i64;
        }
        if let Some(v) = h.get("expand_right") {
            self.expand_right = crate::perl::num(v) as i64;
        }
        if let Some(v) = h.get("cache_size") {
            self.cache_size = crate::perl::num(v) as usize;
        }
    }

    pub fn file_names(&self) -> Vec<String> {
        self.files.iter().map(|f| f.path.clone()).collect()
    }

    /// BaseVepTabixPlugin::get_data; `file` limits it to one file.
    /// Changes the cached result of a query in place, as a plugin that
    /// modifies the records get_data returned does.
    pub fn update_cached(&self, c: &str, s: i64, e: i64, file: Option<usize>, f: impl FnOnce(&mut Vec<T>)) {
        let pos = format!("{c}_{s}_{e}");
        let mut all = self.cache.lock().unwrap();
        if let Some(r) = all.get_mut(&file).and_then(|cache| cache.results.get_mut(&pos)) {
            f(r);
        }
    }

    pub fn get_data(&self, c: &str, s: i64, e: i64, file: Option<usize>, parse: &dyn Fn(&str, &TabixFile) -> Option<T>) -> Result<Vec<T>, String> {
        if let Some(e) = &self.err {
            return Err(e.clone());
        }
        if c.is_empty() {
            return Err("ERROR: No chromosome specified\n".into());
        }
        if s == 0 {
            return Err("ERROR: No start specified\n".into());
        }
        if e == 0 {
            return Err("ERROR: No end specified\n".into());
        }
        let pos = format!("{c}_{s}_{e}");
        let mut all = self.cache.lock().unwrap();
        let cache = all.entry(file).or_insert_with(|| Cache { regions: HashMap::new(), results: HashMap::new(), order: vec![] });
        if let Some(r) = cache.results.get(&pos) {
            return Ok(r.clone());
        }
        let use_cache = self.expand_left != 0 || self.expand_right != 0;
        let filter = |list: &[(String, T)]| -> Vec<(String, T)> {
            let mut out = Vec::new();
            for d in list {
                let st = d.1.start();
                if st <= e && d.1.end() >= s {
                    out.push(d.clone());
                }
                if st > e {
                    break;
                }
            }
            out
        };
        let mut result: Vec<(String, T)> = Vec::new();
        let mut missing = Vec::new();
        let mut regions_used = 0;
        let mut hit = false;
        if use_cache {
            if let Some(regs) = cache.regions.get(c) {
                for (rs, re, data) in regs.iter().rev() {
                    if s <= *re && e >= *rs {
                        hit = true;
                        if s < *rs {
                            missing.push((s, rs - 1));
                        }
                        if e > *re {
                            missing.push((re + 1, e));
                        }
                        let f = filter(data);
                        if !f.is_empty() {
                            regions_used += 1;
                        }
                        result.extend(f);
                    }
                }
            }
        }
        if !hit {
            missing.push((s, e));
        }
        for (rs, re) in missing {
            let (rs, re) = (rs - self.expand_left, re + self.expand_right);
            // Bio::DB::HTS::Tabix::query: "chr:-5-10" does not parse
            if rs < 0 || re < 0 {
                return Err("You must specify a region in the format chr, chr:start or chr:start-end".into());
            }
            let mut data = Vec::new();
            for (i, f) in self.files.iter().enumerate() {
                if file.is_some_and(|x| x != i) {
                    continue;
                }
                for l in f.query(c, rs, re) {
                    if let Some(p) = parse(&l, f) {
                        data.push((l, p));
                    }
                }
            }
            if use_cache {
                result.extend(filter(&data));
                let regs = cache.regions.entry(c.to_string()).or_default();
                regs.push((rs, re, data));
                if regs.len() > self.cache_size {
                    regs.remove(0);
                }
            } else {
                result.extend(data);
            }
            regions_used += 1;
        }
        let out: Vec<T> = if regions_used > 1 {
            let mut seen = std::collections::HashSet::new();
            result.into_iter().filter(|(k, _)| seen.insert(k.clone())).map(|(_, d)| d).collect()
        } else {
            result.into_iter().map(|(_, d)| d).collect()
        };
        cache.results.insert(pos.clone(), out.clone());
        cache.order.push(pos);
        if cache.order.len() > self.cache_size {
            let d = cache.order.remove(0);
            cache.results.remove(&d);
        }
        Ok(out)
    }
}
