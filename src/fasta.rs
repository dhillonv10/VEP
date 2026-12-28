//! Reference FASTA access. Plain FASTA uses a `.fai` index (created in
//! memory if absent). bgzip FASTA is read at random through its `.fai` and
//! `.gzi` indexes, which are written beside it when absent, as htslib's
//! faidx does; plain gzip FASTA is streamed once per requested chromosome.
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
    /// bgzip: (compressed, uncompressed) offsets of the blocks
    bgzf: Option<Vec<(u64, u64)>>,
    index: HashMap<String, FaiEntry>,
    names: Vec<String>,
    lens: HashMap<String, i64>,
    current: Option<(String, Arc<Vec<u8>>)>,
    /// keep soft-masked (lower case) bases as they are
    pub keep_case: bool,
    /// sequences from elsewhere (the core database under --database)
    loader: Option<Loader>,
    /// the .fai was found not to fit and has been rebuilt
    reindexed: bool,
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
        let mut g = Genome { path: path.to_path_buf(), gz, bgzf: None, index: HashMap::new(), names: vec![], lens: HashMap::new(), current: None, keep_case: false, loader: None, reindexed: false };
        if gz && is_bgzf(path) {
            g.open_bgzf()?;
        } else if gz {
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
        Genome { path: PathBuf::new(), gz: false, bgzf: None, index: HashMap::new(), names, lens, current: None, keep_case: false, loader: Some(loader), reindexed: false }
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
        self.build_fai_from(BufReader::with_capacity(1 << 20, f))
    }

    /// bgzip FASTA: the .gzi and .fai indexes, read or made (and saved
    /// beside the file when it can be written there).
    fn open_bgzf(&mut self) -> Result<(), String> {
        let gzi = PathBuf::from(format!("{}.gzi", self.path.display()));
        let blocks = match std::fs::read(&gzi).ok().and_then(|b| parse_gzi(&b)) {
            Some(b) if gzi_matches(&self.path, &b) => b,
            stale => {
                let b = scan_bgzf_blocks(&self.path)?;
                if stale.is_some() {
                    // htslib (and so Perl VEP) cannot read the file through
                    // such an index; replace it where we can
                    let saved = std::fs::write(&gzi, gzi_bytes(&b)).is_ok();
                    eprintln!(
                        "WARNING: {} does not match {} (made for another compression of it); {}",
                        gzi.display(),
                        self.path.display(),
                        if saved { "rebuilt it" } else { "using a rebuilt index in memory" }
                    );
                } else {
                    let _ = std::fs::write(&gzi, gzi_bytes(&b));
                }
                b
            }
        };
        self.bgzf = Some(blocks);
        let fai = PathBuf::from(format!("{}.fai", self.path.display()));
        if fai.exists() {
            self.read_fai(&fai)
        } else {
            let f = File::open(&self.path).map_err(|e| e.to_string())?;
            self.build_fai_from(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f)))?;
            let mut text = String::new();
            for n in &self.names {
                let e = &self.index[n];
                text.push_str(&format!("{n}\t{}\t{}\t{}\t{}\n", e.len, e.offset, e.line_bases, e.line_bytes));
            }
            let _ = std::fs::write(&fai, text);
            Ok(())
        }
    }

    fn build_fai_from<R: BufRead>(&mut self, mut r: R) -> Result<(), String> {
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
            None if self.gz && self.bgzf.is_none() => Arc::new(self.load_gz(&real)?),
            None => match self.load_plain(&real) {
                Some(s) => Arc::new(s),
                None if self.reindexed => return None,
                None => {
                    // a .fai that does not fit the file: index it afresh
                    self.reindexed = true;
                    eprintln!("WARNING: {}.fai does not match {}; indexing it again in memory", self.path.display(), self.path.display());
                    self.index.clear();
                    self.names.clear();
                    let f = File::open(&self.path).ok()?;
                    let r = BufReader::with_capacity(1 << 20, f);
                    let ok = if self.bgzf.is_some() { self.build_fai_from(BufReader::new(flate2::read::MultiGzDecoder::new(r))) } else { self.build_fai_from(r) };
                    ok.ok()?;
                    let real = self.resolve(name)?;
                    Arc::new(self.load_plain(&real)?)
                }
            },
        };
        self.current = Some((real, arc.clone()));
        Some(arc)
    }

    fn load_plain(&self, name: &str) -> Option<Vec<u8>> {
        let e = self.index.get(name)?;
        let mut f: Box<dyn Read> = match &self.bgzf {
            Some(blocks) => {
                // the last block starting at or before the byte before the
                // sequence (its header line's newline)
                let at = e.offset.saturating_sub(1);
                let i = blocks.partition_point(|b| b.1 <= at).saturating_sub(1);
                let (c, u) = blocks.get(i).copied().unwrap_or((0, 0));
                let mut file = File::open(&self.path).ok()?;
                file.seek(SeekFrom::Start(c)).ok()?;
                let mut d = flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, file));
                std::io::copy(&mut (&mut d).take(at - u), &mut std::io::sink()).ok()?;
                Box::new(d)
            }
            None => {
                let mut file = File::open(&self.path).ok()?;
                file.seek(SeekFrom::Start(e.offset.saturating_sub(1))).ok()?;
                Box::new(file)
            }
        };
        if e.offset > 0 {
            let mut nl = [0u8; 1];
            if f.read_exact(&mut nl).is_err() || nl[0] != b'\n' {
                return None;
            }
        }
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

/// A BGZF file: gzip members carrying the BC extra subfield.
fn is_bgzf(p: &Path) -> bool {
    let mut h = [0u8; 16];
    File::open(p).and_then(|mut f| f.read_exact(&mut h)).is_ok() && h[0] == 0x1f && h[1] == 0x8b && h[3] & 4 != 0 && h[12] == b'B' && h[13] == b'C'
}

/// A .gzi index: a count, then (compressed, uncompressed) offset pairs
/// after the first block's (0, 0).
fn parse_gzi(b: &[u8]) -> Option<Vec<(u64, u64)>> {
    let u = |i: usize| b.get(i..i + 8).map(|x| u64::from_le_bytes(x.try_into().unwrap()));
    let n = u(0)? as usize;
    let mut out = vec![(0, 0)];
    for k in 0..n {
        out.push((u(8 + 16 * k)?, u(16 + 16 * k)?));
    }
    Some(out)
}

/// Whether a .gzi block list fits a BGZF file. Up to 64 entries spread
/// over the list, and the last, are checked: each must start a BGZF block
/// whose size leads to the next entry, with the uncompressed size the
/// offsets imply; the last block must end at the EOF block or the end.
pub fn gzi_matches(p: &Path, blocks: &[(u64, u64)]) -> bool {
    let Ok(mut f) = File::open(p) else { return false };
    let Ok(len) = f.metadata().map(|m| m.len()) else { return false };
    let mut block_at = |c: u64| -> Option<(u64, u64)> {
        let mut h = [0u8; 18];
        f.seek(SeekFrom::Start(c)).ok()?;
        f.read_exact(&mut h).ok()?;
        if h[0] != 0x1f || h[1] != 0x8b || h[3] & 4 == 0 || h[12] != b'B' || h[13] != b'C' {
            return None;
        }
        let bsize = u16::from_le_bytes([h[16], h[17]]) as u64 + 1;
        let mut t = [0u8; 4];
        f.seek(SeekFrom::Start(c + bsize - 4)).ok()?;
        f.read_exact(&mut t).ok()?;
        Some((bsize, u32::from_le_bytes(t) as u64))
    };
    let n = blocks.len();
    if n == 0 {
        return false;
    }
    let step = n.div_ceil(64).max(1);
    let mut idx: Vec<usize> = (0..n).step_by(step).collect();
    if idx.last() != Some(&(n - 1)) {
        idx.push(n - 1);
    }
    for i in idx {
        let (c, u) = blocks[i];
        let Some((bsize, isize)) = block_at(c) else { return false };
        match blocks.get(i + 1) {
            Some(&(c2, u2)) => {
                if c + bsize != c2 || u + isize != u2 {
                    return false;
                }
            }
            None => {
                if c + bsize != len && c + bsize + 28 != len {
                    return false;
                }
            }
        }
    }
    true
}

/// Check a bgzip FASTA's .gzi against the file and rewrite it when it
/// does not fit; true when it was rewritten.
pub fn repair_gzi(p: &Path) -> Result<bool, String> {
    if !is_bgzf(p) {
        return Ok(false);
    }
    let gzi = PathBuf::from(format!("{}.gzi", p.display()));
    let Some(b) = std::fs::read(&gzi).ok().and_then(|b| parse_gzi(&b)) else { return Ok(false) };
    if gzi_matches(p, &b) {
        return Ok(false);
    }
    let b = scan_bgzf_blocks(p)?;
    std::fs::write(&gzi, gzi_bytes(&b)).map_err(|e| format!("{}: {e}", gzi.display()))?;
    Ok(true)
}

fn gzi_bytes(blocks: &[(u64, u64)]) -> Vec<u8> {
    let rest = &blocks[1.min(blocks.len())..];
    let mut out = (rest.len() as u64).to_le_bytes().to_vec();
    for (c, u) in rest {
        out.extend(c.to_le_bytes());
        out.extend(u.to_le_bytes());
    }
    out
}

/// The blocks of a BGZF file from their headers (BSIZE) and trailers
/// (ISIZE), without inflating them; the empty end-of-file block is left
/// out, as bgzip leaves it out of its index.
fn scan_bgzf_blocks(p: &Path) -> Result<Vec<(u64, u64)>, String> {
    let mut f = BufReader::new(File::open(p).map_err(|e| e.to_string())?);
    let (mut c, mut u) = (0u64, 0u64);
    let mut out = Vec::new();
    loop {
        let mut h = [0u8; 18];
        match f.read_exact(&mut h) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e.to_string()),
        }
        if h[12] != b'B' || h[13] != b'C' {
            return Err(format!("{} is not a BGZF file", p.display()));
        }
        let bsize = u16::from_le_bytes([h[16], h[17]]) as u64 + 1;
        f.seek_relative(bsize as i64 - 18 - 4).map_err(|e| e.to_string())?;
        let mut t = [0u8; 4];
        f.read_exact(&mut t).map_err(|e| e.to_string())?;
        let isize = u32::from_le_bytes(t) as u64;
        if isize > 0 {
            out.push((c, u));
        }
        c += bsize;
        u += isize;
    }
    if out.is_empty() {
        out.push((0, 0));
    }
    Ok(out)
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn stale_gzi_is_rebuilt() {
        let d = std::env::temp_dir().join(format!("vep_rs_gzi_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("g.fa.gz");
        let mut text = String::new();
        for (n, len) in [("A", 150_000usize), ("B", 90_000)] {
            text.push_str(&format!(">{n} test\n"));
            let seq: String = (0..len).map(|i| b"ACGT"[(i * 7 + i / 13) % 4] as char).collect();
            for l in seq.as_bytes().chunks(60) {
                text.push_str(std::str::from_utf8(l).unwrap());
                text.push('\n');
            }
        }
        let mut w = crate::bgzf::BgzfWriter::new(std::fs::File::create(&p).unwrap());
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
        let good = scan_bgzf_blocks(&p).unwrap();
        assert!(good.len() > 3);
        assert!(gzi_matches(&p, &good));
        // an index of a different compression: offsets shifted
        let bad: Vec<(u64, u64)> = good.iter().map(|&(c, u)| if c == 0 { (0, 0) } else { (c + 100, u) }).collect();
        assert!(!gzi_matches(&p, &bad));
        std::fs::write(format!("{}.gzi", p.display()), gzi_bytes(&bad)).unwrap();
        let mut g = Genome::open(&p).unwrap();
        let b = g.chrom("B").unwrap();
        assert_eq!(b.len(), 90_000);
        assert_eq!(&b[..8], &text.as_bytes()[text.find(">B").unwrap() + 8..][..8]);
        assert!(!repair_gzi(&p).unwrap(), "the open rewrote the index");
        // a .fai that does not fit is replaced in memory
        std::fs::write(format!("{}.fai", p.display()), "A\t150000\t9\t60\t61\nB\t90000\t152510\t60\t61\n").unwrap();
        let mut g = Genome::open(&p).unwrap();
        assert_eq!(g.chrom("B").unwrap().as_slice(), b.as_slice());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
