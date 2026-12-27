//! htslib's index builder (hts_idx_push / hts_idx_finish / idx_save_core),
//! for the CSI indexes `tabix -C` writes. Bins are written in ascending
//! order (htslib writes them in hash order; readers do not care).

use crate::bgzf::BgzfWriter;
use crate::tabix::TbxConf;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

const UNSET: u64 = u64::MAX;
const MIN_MARKER_DIST: u64 = 0x10000;

#[derive(Default, Clone)]
struct Bin {
    loff: u64,
    list: Vec<(u64, u64)>,
}

#[derive(Default, Clone)]
struct RefIdx {
    bins: Option<BTreeMap<u32, Bin>>,
    lidx: Vec<u64>,
}

pub struct HtsIdx {
    min_shift: u32,
    n_lvls: u32,
    n_bins: u32,
    refs: Vec<RefIdx>,
    save_tid: i64,
    last_tid: i64,
    save_bin: u32,
    last_bin: u32,
    save_off: u64,
    last_off: u64,
    off_beg: u64,
    off_end: u64,
    last_coor: i64,
    n_mapped: u64,
    n_unmapped: u64,
}

fn reg2bin(beg: i64, end: i64, min_shift: u32, n_lvls: u32) -> u32 {
    let end = end - 1;
    let mut s = min_shift;
    let mut t: i64 = ((1i64 << (3 * n_lvls)) - 1) / 7;
    let mut l = n_lvls;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << (3 * l);
    }
    0
}

fn bin_first(l: u32) -> u32 {
    (((1u64 << (3 * l)) - 1) / 7) as u32
}
fn bin_parent(b: u32) -> u32 {
    (b - 1) >> 3
}
fn bin_level(b: u32) -> u32 {
    let (mut l, mut b) = (0, b);
    while b != 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}
fn bin_bot(b: u32, n_lvls: u32) -> u64 {
    let l = bin_level(b);
    ((b - bin_first(l)) as u64) << ((n_lvls - l) * 3)
}

impl HtsIdx {
    pub fn new(offset0: u64, min_shift: u32, n_lvls: u32) -> Self {
        HtsIdx {
            min_shift,
            n_lvls,
            n_bins: (((1u64 << (3 * n_lvls + 3)) - 1) / 7) as u32,
            refs: Vec::new(),
            save_tid: -1,
            last_tid: -1,
            save_bin: u32::MAX,
            last_bin: u32::MAX,
            save_off: offset0,
            last_off: offset0,
            off_beg: offset0,
            off_end: offset0,
            last_coor: u32::MAX as i64,
            n_mapped: 0,
            n_unmapped: 0,
        }
    }
    fn meta_bin(&self) -> u32 {
        self.n_bins + 1
    }
    fn insert_b(&mut self, tid: i64, bin: u32, a: u64, b: u64) {
        self.refs[tid as usize].bins.get_or_insert_with(BTreeMap::new).entry(bin).or_default().list.push((a, b));
    }

    /// One record at [beg, end) of reference `tid`; `offset` is the
    /// virtual offset just past it.
    pub fn push(&mut self, tid: usize, beg: i64, end: i64, offset: u64) -> Result<(), String> {
        let maxpos = 1i64 << (self.min_shift + self.n_lvls * 3);
        if beg > maxpos || end > maxpos {
            return Err(format!("Region {beg}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth"));
        }
        if self.refs.len() < tid + 1 {
            self.refs.resize(tid + 1, RefIdx::default());
        }
        let tid_i = tid as i64;
        if self.last_tid != tid_i {
            if self.refs[tid].bins.is_some() {
                return Err("Chromosome blocks not continuous".into());
            }
            self.last_tid = tid_i;
            self.last_bin = u32::MAX;
        } else if self.last_coor > beg {
            return Err(format!("Unsorted positions on sequence #{}: {} followed by {}", tid + 1, self.last_coor + 1, beg + 1));
        }
        if end < beg {
            return Err(format!("Invalid record on sequence #{}: end {} < begin {}", tid + 1, end, beg + 1));
        }
        if self.refs[tid].bins.is_none() {
            self.refs[tid].bins = Some(BTreeMap::new());
        }
        let (beg, end) = (beg.max(0), if end <= 0 { 1 } else { end });
        {
            let l = &mut self.refs[tid].lidx;
            let (b, e) = ((beg >> self.min_shift) as usize, ((end - 1) >> self.min_shift) as usize);
            if l.len() < e + 1 {
                l.resize(e + 1, UNSET);
            }
            for x in &mut l[b..=e] {
                if *x == UNSET {
                    *x = self.last_off;
                }
            }
        }
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls);
        if self.last_bin != bin {
            if self.save_bin != u32::MAX {
                let (t, sb, so, lo) = (self.save_tid, self.save_bin, self.save_off, self.last_off);
                self.insert_b(t, sb, so, lo);
            }
            if self.last_bin == u32::MAX && self.save_bin != u32::MAX {
                self.off_end = self.last_off;
                let (t, mb, ob, oe, nm, nu) = (self.save_tid, self.meta_bin(), self.off_beg, self.off_end, self.n_mapped, self.n_unmapped);
                self.insert_b(t, mb, ob, oe);
                self.insert_b(t, mb, nm, nu);
                self.n_mapped = 0;
                self.n_unmapped = 0;
                self.off_beg = self.off_end;
            }
            self.save_off = self.last_off;
            self.save_bin = bin;
            self.last_bin = bin;
            self.save_tid = tid_i;
        }
        self.n_mapped += 1;
        self.last_off = offset;
        self.last_coor = beg;
        Ok(())
    }

    pub fn finish(&mut self, final_offset: u64) {
        if self.save_tid >= 0 {
            let (t, sb, so, mb, ob, nm, nu) = (self.save_tid, self.save_bin, self.save_off, self.meta_bin(), self.off_beg, self.n_mapped, self.n_unmapped);
            self.insert_b(t, sb, so, final_offset);
            self.insert_b(t, mb, ob, final_offset);
            self.insert_b(t, mb, nm, nu);
        }
        let (n_bins, n_lvls) = (self.n_bins, self.n_lvls);
        for r in &mut self.refs {
            // update_loff
            for l in (0..r.lidx.len().saturating_sub(1)).rev() {
                if r.lidx[l] == UNSET {
                    r.lidx[l] = r.lidx[l + 1];
                }
            }
            let Some(bins) = &mut r.bins else { continue };
            for (&k, b) in bins.iter_mut() {
                b.loff = if k < n_bins {
                    let bot = bin_bot(k, n_lvls) as usize;
                    if bot < r.lidx.len() { r.lidx[bot] } else { 0 }
                } else {
                    0
                };
            }
            // compress_binning: merge small bins into their parents
            for l in (1..=n_lvls).rev() {
                let start = bin_first(l);
                let keys: Vec<u32> = bins.keys().copied().filter(|&k| k < n_bins && k >= start && bin_level(k) == l).collect();
                for k in keys {
                    let p = bins.get_mut(&k).unwrap();
                    if l < n_lvls && p.list.len() > 1 {
                        p.list.sort();
                    }
                    let (first, last) = (p.list[0].0, p.list[p.list.len() - 1].1);
                    if (last >> 16) - (first >> 16) < MIN_MARKER_DIST {
                        let parent = bin_parent(k);
                        if !bins.contains_key(&parent) {
                            continue;
                        }
                        let moved = bins.remove(&k).unwrap().list;
                        bins.get_mut(&parent).unwrap().list.extend(moved);
                    }
                }
            }
            if let Some(b) = bins.get_mut(&0) {
                b.list.sort();
            }
            // merge adjacent chunks that start in the same BGZF block
            for (&k, b) in bins.iter_mut() {
                if k >= n_bins || b.list.is_empty() {
                    continue;
                }
                let mut m = 0;
                for l in 1..b.list.len() {
                    if b.list[m].1 >> 16 >= b.list[l].0 >> 16 {
                        if b.list[m].1 < b.list[l].1 {
                            b.list[m].1 = b.list[l].1;
                        }
                    } else {
                        m += 1;
                        b.list[m] = b.list[l];
                    }
                }
                b.list.truncate(m + 1);
            }
        }
    }

    /// The CSI image (uncompressed) with `aux` as its auxiliary data.
    pub fn csi_bytes(&self, aux: &[u8]) -> Vec<u8> {
        let mut o = b"CSI\x01".to_vec();
        for v in [self.min_shift as i32, self.n_lvls as i32, aux.len() as i32] {
            o.extend_from_slice(&v.to_le_bytes());
        }
        o.extend_from_slice(aux);
        o.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
        for r in &self.refs {
            let bins = r.bins.as_ref();
            o.extend_from_slice(&(bins.map_or(0, |b| b.len()) as i32).to_le_bytes());
            for (k, b) in bins.into_iter().flatten() {
                o.extend_from_slice(&k.to_le_bytes());
                o.extend_from_slice(&b.loff.to_le_bytes());
                o.extend_from_slice(&(b.list.len() as i32).to_le_bytes());
                for (a, e) in &b.list {
                    o.extend_from_slice(&a.to_le_bytes());
                    o.extend_from_slice(&e.to_le_bytes());
                }
            }
        }
        o.extend_from_slice(&0u64.to_le_bytes());
        o
    }
}

/// tabix's record interval (tbx_parse1) for `conf`: 0-based, half-open.
fn tbx_interval<'a>(conf: &TbxConf, line: &'a str) -> Option<(&'a str, i64, i64)> {
    let f: Vec<&str> = line.split('\t').collect();
    let chr = *f.get((conf.col_seq - 1) as usize)?;
    let int = |s: &str| -> Option<i64> {
        let t = s.trim_start();
        let n = t.bytes().take_while(|c| c.is_ascii_digit() || *c == b'-' || *c == b'+').count();
        t[..n].parse().ok()
    };
    let b = int(f.get((conf.col_beg - 1) as usize)?)?;
    let ucsc = conf.preset & 0x10000 != 0;
    let mut end = if conf.col_beg <= conf.col_end { b } else { -1 };
    let mut beg = b;
    if !ucsc {
        beg -= 1;
    } else if conf.col_beg <= conf.col_end {
        end += 1;
    }
    beg = beg.max(0);
    if end < 1 {
        end = 1;
    }
    if conf.col_end > 0 && conf.col_end != conf.col_beg {
        end = int(f.get((conf.col_end - 1) as usize)?)?;
    }
    if beg < 0 || end < 0 {
        return None;
    }
    Some((chr, beg, end))
}

/// `tabix -C` (min_shift 14) of a bgzipped file with a generic
/// configuration: writes `path.csi`.
pub fn tabix_csi(path: &Path, conf: &TbxConf) -> Result<(), String> {
    let f = File::open(path).map_err(|e| format!("[tabix] fail to open {}: {e}", path.display()))?;
    let mut r = BgzfLines::new(BufReader::new(f));
    let min_shift = 14u32;
    let mut n_lvls = (31 - min_shift + 2) / 3;
    // no contig lengths in a generic file: htslib assumes 100G
    let max_len: i64 = 100 * 1024 * 1024 * 1024 + 256;
    let mut s = 1i64 << (min_shift + n_lvls * 3);
    while max_len > s {
        n_lvls += 1;
        s <<= 3;
    }
    let mut idx: Option<HtsIdx> = None;
    let mut names: Vec<String> = Vec::new();
    let mut tids: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    let mut last_off = 0u64;
    let mut line = Vec::new();
    let mut lineno = 0;
    loop {
        if r.line(&mut line)?.is_none() {
            break;
        }
        lineno += 1;
        let off = r.voffset();
        let text = String::from_utf8_lossy(&line);
        let text = &*text;
        if lineno <= conf.skip || text.as_bytes().first() == Some(&conf.meta) {
            last_off = off;
            continue;
        }
        let ix = idx.get_or_insert_with(|| HtsIdx::new(last_off, min_shift, n_lvls));
        let Some((chr, beg, end)) = tbx_interval(conf, text) else { continue };
        let tid = match tids.get(chr) {
            Some(&t) => t,
            None => {
                names.push(chr.to_string());
                tids.insert(chr.to_string(), names.len() - 1);
                names.len() - 1
            }
        };
        ix.push(tid, beg, end, off)?;
    }
    let mut ix = idx.unwrap_or_else(|| HtsIdx::new(last_off, min_shift, n_lvls));
    ix.finish(r.voffset());
    let mut aux = Vec::new();
    let mut nm = Vec::new();
    for n in &names {
        nm.extend_from_slice(n.as_bytes());
        nm.push(0);
    }
    for v in [conf.preset, conf.col_seq, conf.col_beg, conf.col_end, conf.meta as i32, conf.skip, nm.len() as i32] {
        aux.extend_from_slice(&v.to_le_bytes());
    }
    aux.extend_from_slice(&nm);
    let out = format!("{}.csi", path.display());
    let f = File::create(&out).map_err(|e| format!("[tabix] failed to create {out}: {e}"))?;
    let mut w = BgzfWriter::new(BufWriter::new(f));
    w.write_all(&ix.csi_bytes(&aux)).map_err(|e| e.to_string())?;
    w.finish().map_err(|e| e.to_string())?;
    Ok(())
}

/// Sequential BGZF reading with htslib's bgzf_getline / bgzf_tell
/// offsets: a line ending a block leaves the offset at the next block.
pub struct BgzfLines<R: Read> {
    inner: R,
    block: Vec<u8>,
    boff: usize,
    /// compressed address of the current block, and of the next one
    addr: u64,
    next: u64,
}

impl<R: Read> BgzfLines<R> {
    pub fn new(inner: R) -> Self {
        BgzfLines { inner, block: Vec::new(), boff: 0, addr: 0, next: 0 }
    }
    pub fn voffset(&self) -> u64 {
        (self.addr << 16) | self.boff as u64
    }
    /// Read the next block; false at end of file.
    fn read_block(&mut self) -> Result<bool, String> {
        self.addr = self.next;
        let mut hdr = [0u8; 18];
        let mut got = 0;
        while got < 18 {
            let n = self.inner.read(&mut hdr[got..]).map_err(|e| e.to_string())?;
            if n == 0 {
                if got == 0 {
                    self.block.clear();
                    self.boff = 0;
                    return Ok(false);
                }
                return Err("truncated BGZF block".into());
            }
            got += n;
        }
        if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[12] != b'B' || hdr[13] != b'C' {
            return Err("not a BGZF file".into());
        }
        let bsize = u16::from_le_bytes([hdr[16], hdr[17]]) as usize + 1;
        let mut rest = vec![0u8; bsize - 18];
        self.inner.read_exact(&mut rest).map_err(|e| e.to_string())?;
        let mut full = hdr.to_vec();
        full.extend(rest);
        self.block.clear();
        flate2::read::GzDecoder::new(&full[..]).read_to_end(&mut self.block).map_err(|e| e.to_string())?;
        self.boff = 0;
        self.next = self.addr + bsize as u64;
        Ok(true)
    }
    /// One line without its newline (and without a trailing CR); None at
    /// end of file.
    pub fn line(&mut self, out: &mut Vec<u8>) -> Result<Option<()>, String> {
        out.clear();
        let mut done = false;
        loop {
            if self.boff >= self.block.len() {
                if !self.read_block()? || self.block.is_empty() {
                    break;
                }
            }
            let rest = &self.block[self.boff..];
            let l = match rest.iter().position(|&c| c == b'\n') {
                Some(i) => {
                    done = true;
                    i
                }
                None => rest.len(),
            };
            out.extend_from_slice(&rest[..l]);
            self.boff += l + 1;
            if self.boff >= self.block.len() {
                self.addr = self.next;
                self.boff = 0;
                self.block.clear();
            }
            if done {
                break;
            }
        }
        if out.is_empty() && !done {
            return Ok(None);
        }
        if out.last() == Some(&b'\r') {
            out.pop();
        }
        Ok(Some(()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A CSI image as (header, per reference: bin -> (loff, chunks)).
    type Parsed = (Vec<u8>, Vec<BTreeMap<u32, (u64, Vec<(u64, u64)>)>>);

    fn parse_csi(raw: &[u8]) -> Parsed {
        let mut d = Vec::new();
        flate2::read::MultiGzDecoder::new(raw).read_to_end(&mut d).unwrap();
        let i32_at = |p: usize| i32::from_le_bytes(d[p..p + 4].try_into().unwrap());
        let u64_at = |p: usize| u64::from_le_bytes(d[p..p + 8].try_into().unwrap());
        let l_aux = i32_at(12) as usize;
        let header = d[..16 + l_aux].to_vec();
        let mut p = 16 + l_aux;
        let n_ref = i32_at(p);
        p += 4;
        let mut refs = Vec::new();
        for _ in 0..n_ref {
            let n_bin = i32_at(p);
            p += 4;
            let mut m = BTreeMap::new();
            for _ in 0..n_bin {
                let bin = i32_at(p) as u32;
                let loff = u64_at(p + 4);
                let n = i32_at(p + 12) as usize;
                p += 16;
                let mut ch = Vec::new();
                for _ in 0..n {
                    ch.push((u64_at(p), u64_at(p + 8)));
                    p += 16;
                }
                m.insert(bin, (loff, ch));
            }
            refs.push(m);
        }
        (header, refs)
    }

    /// CSI_TEST=a.gz:col[,b.gz:col...]: our index of each file must equal
    /// the .csi beside it (from htslib's tabix -C), bins in any order.
    #[test]
    fn against_tabix() {
        let Ok(list) = std::env::var("CSI_TEST") else { return };
        for item in list.split(',') {
            let (file, col) = item.rsplit_once(':').unwrap();
            let col: i32 = col.parse().unwrap();
            let tmp = std::env::temp_dir().join(format!("csi_test_{}.gz", std::process::id()));
            std::fs::copy(file, &tmp).unwrap();
            let conf = TbxConf { preset: 0, col_seq: 1, col_beg: col, col_end: col, meta: b'#', skip: 0 };
            tabix_csi(&tmp, &conf).unwrap();
            let ours = parse_csi(&std::fs::read(format!("{}.csi", tmp.display())).unwrap());
            let theirs = parse_csi(&std::fs::read(format!("{file}.csi")).unwrap());
            assert_eq!(ours.0, theirs.0, "{file}: header");
            assert_eq!(ours.1.len(), theirs.1.len(), "{file}: references");
            for (a, b) in ours.1.iter().zip(&theirs.1) {
                assert_eq!(a, b, "{file}");
            }
            let _ = std::fs::remove_file(format!("{}.csi", tmp.display()));
            let _ = std::fs::remove_file(&tmp);
            eprintln!("{file}: same");
        }
    }
}
