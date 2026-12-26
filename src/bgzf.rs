//! BGZF compression and tabix (.tbi) index creation: what VEP and its
//! plugins run `bgzip` and `tabix` for, done in-process.

use crate::tabix::TbxConf;
use flate2::write::DeflateEncoder;
use flate2::{Compression, Crc};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// Uncompressed bytes per block, as bgzip writes them.
const BLOCK: usize = 0xff00;
/// The empty block that ends a BGZF file.
const EOF_BLOCK: [u8; 28] = [31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0];

/// A BGZF stream writer; `voffset` gives the virtual offset of the next
/// byte written.
pub struct BgzfWriter<W: Write> {
    out: W,
    buf: Vec<u8>,
    /// compressed bytes written so far
    coff: u64,
    level: Compression,
}

impl<W: Write> BgzfWriter<W> {
    pub fn new(out: W) -> Self {
        BgzfWriter { out, buf: Vec::with_capacity(BLOCK), coff: 0, level: Compression::default() }
    }

    pub fn voffset(&self) -> u64 {
        (self.coff << 16) | self.buf.len() as u64
    }

    fn flush_block(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let mut enc = DeflateEncoder::new(Vec::with_capacity(self.buf.len()), self.level);
        enc.write_all(&self.buf)?;
        let mut cdata = enc.finish()?;
        if cdata.len() + 26 > 0x10000 {
            // incompressible data: store it
            let mut enc = DeflateEncoder::new(Vec::new(), Compression::none());
            enc.write_all(&self.buf)?;
            cdata = enc.finish()?;
        }
        let mut crc = Crc::new();
        crc.update(&self.buf);
        let bsize = (cdata.len() + 25) as u16;
        let mut hdr = vec![31u8, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0];
        hdr.extend_from_slice(&bsize.to_le_bytes());
        self.out.write_all(&hdr)?;
        self.out.write_all(&cdata)?;
        self.out.write_all(&crc.sum().to_le_bytes())?;
        self.out.write_all(&(self.buf.len() as u32).to_le_bytes())?;
        self.coff += bsize as u64 + 1;
        self.buf.clear();
        Ok(())
    }

    /// Writes `data`, starting a new block first if it would not fit in
    /// this one (so a short record never straddles two blocks).
    pub fn write_record(&mut self, data: &[u8]) -> io::Result<()> {
        if !self.buf.is_empty() && self.buf.len() + data.len() > BLOCK && data.len() <= BLOCK {
            self.flush_block()?;
        }
        self.write_all(data)
    }

    pub fn finish(mut self) -> io::Result<W> {
        self.flush_block()?;
        self.out.write_all(&EOF_BLOCK)?;
        self.out.flush()?;
        Ok(self.out)
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let mut rest = data;
        while !rest.is_empty() {
            let n = (BLOCK - self.buf.len()).min(rest.len());
            self.buf.extend_from_slice(&rest[..n]);
            rest = &rest[n..];
            if self.buf.len() >= BLOCK {
                self.flush_block()?;
            }
        }
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

/// htslib hts_reg2bin for the tabix scheme (min_shift 14, depth 5).
fn reg2bin(beg: i64, end: i64) -> u32 {
    let end = end - 1;
    let mut l = 5;
    let mut s = 14;
    let mut t = ((1 << (l * 3)) - 1) / 7;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1 << (l * 3);
    }
    0
}

#[derive(Default)]
struct RefBuild {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    off_beg: u64,
    off_end: u64,
    n_mapped: u64,
}

/// tabix's record interval for a line under `conf` (0-based, half-open).
fn interval(conf: &TbxConf, line: &str) -> Option<(String, i64, i64)> {
    let f: Vec<&str> = line.split('\t').collect();
    let chr = f.get((conf.col_seq - 1) as usize)?.to_string();
    let raw: i64 = f.get((conf.col_beg - 1) as usize)?.trim().parse().ok()?;
    let ucsc = conf.preset & 0x10000 != 0;
    let beg = if ucsc { raw } else { raw - 1 };
    let mut end = beg + 1;
    match conf.preset & 0xffff {
        2 => {
            end = beg + f.get(3).map(|s| s.len() as i64).unwrap_or(1).max(1);
            if let Some(info) = f.get(7) {
                for kv in info.split(';') {
                    if let Some(e) = kv.strip_prefix("END=").and_then(|e| e.parse::<i64>().ok()) {
                        if e > beg {
                            end = e;
                        }
                    }
                }
            }
        }
        1 => {}
        _ => {
            if conf.col_end > 0 && conf.col_end != conf.col_beg {
                if let Some(e) = f.get((conf.col_end - 1) as usize).and_then(|s| s.trim().parse::<i64>().ok()) {
                    end = if e > beg { e } else { beg + 1 };
                }
            }
        }
    }
    Some((chr, beg.max(0), end))
}

/// How write_indexed orders the records.
#[derive(Clone, Copy, PartialEq)]
pub enum SortBy {
    /// as given (already sorted)
    Given,
    /// by chromosome name, then start and end
    Name,
    /// chromosomes in first-seen order, then start and end
    FirstSeen,
}

/// `sort | bgzip > path; tabix path`: writes the header lines and then the
/// records as a BGZF file with a .tbi index.
pub fn write_indexed(path: &Path, header: &[String], records: Vec<String>, conf: TbxConf, sort: SortBy) -> Result<(), String> {
    let mut recs: Vec<(String, i64, i64, String)> = Vec::with_capacity(records.len());
    for l in records {
        let l = l.trim_end_matches('\n').to_string();
        if l.is_empty() {
            continue;
        }
        let Some((c, b, e)) = interval(&conf, &l) else { return Err(format!("Failed to parse TBX format, line: {l}")) };
        recs.push((c, b, e, l));
    }
    let mut chr_order: Vec<String> = Vec::new();
    if sort == SortBy::Given {
    } else if sort == SortBy::Name {
        recs.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    } else {
        for r in &recs {
            if !chr_order.contains(&r.0) {
                chr_order.push(r.0.clone());
            }
        }
        let rank: std::collections::HashMap<&String, usize> = chr_order.iter().enumerate().map(|(i, c)| (c, i)).collect();
        let mut keyed: Vec<(usize, (String, i64, i64, String))> = recs.into_iter().map(|r| (rank[&r.0], r)).collect();
        keyed.sort_by(|a, b| a.0.cmp(&b.0).then(a.1 .1.cmp(&b.1 .1)).then(a.1 .2.cmp(&b.1 .2)));
        recs = keyed.into_iter().map(|(_, r)| r).collect();
    }
    let f = File::create(path).map_err(|e| format!("Could not open {} for writing: {e}", path.display()))?;
    let mut w = BgzfWriter::new(BufWriter::new(f));
    for h in header {
        w.write_record(format!("{}\n", h.trim_end_matches('\n')).as_bytes()).map_err(|e| e.to_string())?;
    }
    let mut names: Vec<String> = Vec::new();
    let mut refs: Vec<RefBuild> = Vec::new();
    for (c, b, e, l) in &recs {
        if names.last() != Some(c) {
            names.push(c.clone());
            refs.push(RefBuild::default());
        }
        let r = refs.last_mut().unwrap();
        let start = w.voffset();
        w.write_record(format!("{l}\n").as_bytes()).map_err(|e| e.to_string())?;
        let stop = w.voffset();
        if r.n_mapped == 0 {
            r.off_beg = start;
        }
        r.off_end = stop;
        r.n_mapped += 1;
        let bin = reg2bin(*b, *e);
        let chunks = r.bins.entry(bin).or_default();
        match chunks.last_mut() {
            // htslib merges chunks that touch the same compressed block
            Some(last) if last.1 >> 16 == start >> 16 || last.1 == start => last.1 = stop,
            _ => chunks.push((start, stop)),
        }
        let (wb, we) = ((*b >> 14) as usize, ((*e - 1).max(*b) >> 14) as usize);
        if r.linear.len() <= we {
            r.linear.resize(we + 1, 0);
        }
        for x in wb..=we {
            if r.linear[x] == 0 {
                r.linear[x] = start;
            }
        }
    }
    w.finish().map_err(|e| e.to_string())?;
    // the index, itself BGZF compressed
    let mut idx: Vec<u8> = Vec::new();
    idx.extend_from_slice(b"TBI\x01");
    idx.extend_from_slice(&(names.len() as i32).to_le_bytes());
    for v in [conf.preset, conf.col_seq, conf.col_beg, conf.col_end, conf.meta as i32, conf.skip] {
        idx.extend_from_slice(&v.to_le_bytes());
    }
    let mut nm: Vec<u8> = Vec::new();
    for n in &names {
        nm.extend_from_slice(n.as_bytes());
        nm.push(0);
    }
    idx.extend_from_slice(&(nm.len() as i32).to_le_bytes());
    idx.extend_from_slice(&nm);
    for r in &mut refs {
        // fill empty linear windows from the following ones, as htslib does
        let mut last = 0u64;
        for x in r.linear.iter_mut() {
            if *x == 0 {
                *x = last;
            } else {
                last = *x;
            }
        }
        idx.extend_from_slice(&((r.bins.len() + 1) as i32).to_le_bytes());
        for (bin, chunks) in &r.bins {
            idx.extend_from_slice(&bin.to_le_bytes());
            idx.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
            for (a, b) in chunks {
                idx.extend_from_slice(&a.to_le_bytes());
                idx.extend_from_slice(&b.to_le_bytes());
            }
        }
        // pseudo-bin with the reference's offsets and record counts
        idx.extend_from_slice(&37450u32.to_le_bytes());
        idx.extend_from_slice(&2i32.to_le_bytes());
        for v in [r.off_beg, r.off_end, r.n_mapped, 0u64] {
            idx.extend_from_slice(&v.to_le_bytes());
        }
        idx.extend_from_slice(&(r.linear.len() as i32).to_le_bytes());
        for v in &r.linear {
            idx.extend_from_slice(&v.to_le_bytes());
        }
    }
    idx.extend_from_slice(&0u64.to_le_bytes());
    let tbi = format!("{}.tbi", path.display());
    let f = File::create(&tbi).map_err(|e| format!("Failed to create index {tbi}: {e}"))?;
    let mut w = BgzfWriter::new(BufWriter::new(f));
    w.write_all(&idx).map_err(|e| e.to_string())?;
    w.finish().map_err(|e| e.to_string())?;
    Ok(())
}

/// GNU `sort` (C locale) with keys `-k N,N` (numeric when the flag is
/// set): fields are blank-separated, a field keeps its leading blanks, and
/// lines whose keys tie compare whole.
pub fn gnu_sort(lines: &mut [String], keys: &[(usize, bool)]) {
    let k: Vec<(usize, SortKey)> = keys.iter().map(|&(k, n)| (k, if n { SortKey::Numeric } else { SortKey::Text })).collect();
    gnu_sort_keys(lines, &k);
}

/// How a `sort -k` key compares.
#[derive(Clone, Copy, PartialEq)]
pub enum SortKey {
    Text,
    /// -n
    Numeric,
    /// -V (gnulib filevercmp)
    Version,
}

/// gnulib filenvercmp (coreutils 9)
pub fn filevercmp(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    fn prefixlen(s: &[u8]) -> usize {
        let n = s.len();
        let mut prefix = 0;
        let mut i = 0;
        loop {
            if i == n {
                return prefix;
            }
            i += 1;
            prefix = i;
            while i + 1 < n && s[i] == b'.' && (s[i + 1].is_ascii_alphabetic() || s[i + 1] == b'~') {
                i += 2;
                while i < n && (s[i].is_ascii_alphanumeric() || s[i] == b'~') {
                    i += 1;
                }
            }
        }
    }
    fn order(s: &[u8], pos: usize) -> i32 {
        if pos >= s.len() {
            return -1;
        }
        let c = s[pos];
        if c.is_ascii_digit() {
            0
        } else if c.is_ascii_alphabetic() {
            c as i32
        } else if c == b'~' {
            -2
        } else {
            c as i32 + 256
        }
    }
    fn verrevcmp(s1: &[u8], s2: &[u8]) -> i32 {
        let (l1, l2) = (s1.len(), s2.len());
        let (mut p1, mut p2) = (0, 0);
        while p1 < l1 || p2 < l2 {
            let mut first_diff = 0;
            while (p1 < l1 && !s1[p1].is_ascii_digit()) || (p2 < l2 && !s2[p2].is_ascii_digit()) {
                let (c1, c2) = (order(s1, p1), order(s2, p2));
                if c1 != c2 {
                    return c1 - c2;
                }
                p1 += 1;
                p2 += 1;
            }
            while p1 < l1 && s1[p1] == b'0' {
                p1 += 1;
            }
            while p2 < l2 && s2[p2] == b'0' {
                p2 += 1;
            }
            while p1 < l1 && p2 < l2 && s1[p1].is_ascii_digit() && s2[p2].is_ascii_digit() {
                if first_diff == 0 {
                    first_diff = s1[p1] as i32 - s2[p2] as i32;
                }
                p1 += 1;
                p2 += 1;
            }
            if p1 < l1 && s1[p1].is_ascii_digit() {
                return 1;
            }
            if p2 < l2 && s2[p2].is_ascii_digit() {
                return -1;
            }
            if first_diff != 0 {
                return first_diff;
            }
        }
        0
    }
    use std::cmp::Ordering::*;
    let r = (|| {
        if a.is_empty() {
            return if b.is_empty() { 0 } else { -1 };
        }
        if b.is_empty() {
            return 1;
        }
        if a[0] == b'.' {
            if b[0] != b'.' {
                return -1;
            }
            let (ad, bd) = (a.len() == 1, b.len() == 1);
            if ad {
                return if bd { 0 } else { -1 };
            }
            if bd {
                return 1;
            }
            let (add, bdd) = (a[1] == b'.' && a.len() == 2, b[1] == b'.' && b.len() == 2);
            if add {
                return if bdd { 0 } else { -1 };
            }
            if bdd {
                return 1;
            }
        } else if b[0] == b'.' {
            return 1;
        }
        let (ap, bp) = (prefixlen(a), prefixlen(b));
        let one_pass = ap == a.len() && bp == b.len();
        let r = verrevcmp(&a[..ap], &b[..bp]);
        if r != 0 || one_pass {
            r
        } else {
            verrevcmp(a, b)
        }
    })();
    match r {
        x if x < 0 => Less,
        0 => Equal,
        _ => Greater,
    }
}

/// GNU `sort` (C locale) with `-k N,N` keys of the given kinds.
pub fn gnu_sort_keys(lines: &mut [String], keys: &[(usize, SortKey)]) {
    fn field(l: &str, k: usize) -> &str {
        let b = l.as_bytes();
        let blank = |c: u8| c == b' ' || c == b'\t';
        let mut i = 0;
        for _ in 1..k {
            while i < b.len() && blank(b[i]) {
                i += 1;
            }
            while i < b.len() && !blank(b[i]) {
                i += 1;
            }
        }
        let st = i;
        while i < b.len() && blank(b[i]) {
            i += 1;
        }
        while i < b.len() && !blank(b[i]) {
            i += 1;
        }
        &l[st..i]
    }
    fn num(f: &str) -> f64 {
        let t = f.trim_start_matches([' ', '\t']);
        let b = t.as_bytes();
        let mut i = 0;
        if i < b.len() && b[i] == b'-' {
            i += 1;
        }
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i < b.len() && b[i] == b'.' {
            i += 1;
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
        }
        t[..i].parse::<f64>().unwrap_or(0.0)
    }
    lines.sort_by(|a, b| {
        for &(k, n) in keys {
            let (fa, fb) = (field(a, k), field(b, k));
            let o = match n {
                SortKey::Numeric => num(fa).partial_cmp(&num(fb)).unwrap_or(std::cmp::Ordering::Equal),
                SortKey::Version => filevercmp(fa.as_bytes(), fb.as_bytes()),
                SortKey::Text => fa.as_bytes().cmp(fb.as_bytes()),
            };
            if o != std::cmp::Ordering::Equal {
                return o;
            }
        }
        a.as_bytes().cmp(b.as_bytes())
    });
}

/// Presets of `tabix -p`.
pub fn preset(name: &str) -> TbxConf {
    match name {
        "gff" => TbxConf { preset: 0, col_seq: 1, col_beg: 4, col_end: 5, meta: b'#', skip: 0 },
        "vcf" => TbxConf { preset: 2, col_seq: 1, col_beg: 2, col_end: 0, meta: b'#', skip: 0 },
        "bed" => TbxConf { preset: 0x10000, col_seq: 1, col_beg: 2, col_end: 3, meta: b'#', skip: 0 },
        _ => TbxConf { preset: 0, col_seq: 1, col_beg: 4, col_end: 5, meta: b'#', skip: 0 },
    }
}

/// `tabix -s c -b b -e e`
pub fn generic(c: i32, b: i32, e: i32) -> TbxConf {
    TbxConf { preset: 0, col_seq: c, col_beg: b, col_end: e, meta: b'#', skip: 0 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let dir = std::env::temp_dir().join(format!("vep_rs_bgzf_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.bed.gz");
        let mut recs = Vec::new();
        for i in 0..20000 {
            recs.push(format!("{}\t{}\t{}\tname{i}", if i % 3 == 0 { "2" } else { "1" }, i * 50 + 1, i * 50 + 60));
        }
        write_indexed(&p, &["#c\ts\te\tn".into()], recs, generic(1, 2, 3), SortBy::Name).unwrap();
        let mut t = crate::tabix::Tabix::open(&p).unwrap();
        let got = t.query("1", 100_001, 100_100).unwrap();
        assert!(!got.is_empty());
        for l in &got {
            let f: Vec<&str> = l.split('\t').collect();
            let (s, e): (i64, i64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
            assert!(s <= 100_100 && e >= 100_001, "{l}");
        }
        let all = t.query("2", 1, 2_000_000).unwrap();
        assert_eq!(all.len(), 6667);
        std::fs::remove_dir_all(&dir).ok();
    }
}
