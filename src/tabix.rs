//! BGZF random access with tabix (.tbi) and CSI (.csi) indexes, as htslib's
//! `tbx_itr_queryi` serves VEP's cached variants and `--custom` files.

use flate2::{Decompress, FlushDecompress};
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Copy)]
pub struct TbxConf {
    /// 0 generic, 1 SAM, 2 VCF; | 0x10000 for 0-based (UCSC) starts.
    pub preset: i32,
    pub col_seq: i32,
    pub col_beg: i32,
    pub col_end: i32,
    pub meta: u8,
    pub skip: i32,
}

#[derive(Debug, Default)]
struct RefIdx {
    /// bin -> chunks (virtual offsets, [beg, end))
    bins: HashMap<u32, Vec<(u64, u64)>>,
    /// TBI linear index (16 kb windows)
    linear: Vec<u64>,
    /// CSI per-bin smallest virtual offset
    loff: HashMap<u32, u64>,
}

#[derive(Debug)]
pub struct Index {
    pub min_shift: u32,
    pub depth: u32,
    pub conf: TbxConf,
    pub names: Vec<String>,
    name_ix: HashMap<String, usize>,
    refs: Vec<RefIdx>,
    is_csi: bool,
}

fn rd_i32(b: &[u8], p: &mut usize) -> Result<i32, String> {
    let v = b.get(*p..*p + 4).ok_or("truncated index")?;
    *p += 4;
    Ok(i32::from_le_bytes(v.try_into().unwrap()))
}
fn rd_u32(b: &[u8], p: &mut usize) -> Result<u32, String> {
    Ok(rd_i32(b, p)? as u32)
}
fn rd_u64(b: &[u8], p: &mut usize) -> Result<u64, String> {
    let v = b.get(*p..*p + 8).ok_or("truncated index")?;
    *p += 8;
    Ok(u64::from_le_bytes(v.try_into().unwrap()))
}

fn parse_conf(b: &[u8], p: &mut usize) -> Result<(TbxConf, Vec<String>), String> {
    let preset = rd_i32(b, p)?;
    let col_seq = rd_i32(b, p)?;
    let col_beg = rd_i32(b, p)?;
    let col_end = rd_i32(b, p)?;
    let meta = rd_i32(b, p)? as u8;
    let skip = rd_i32(b, p)?;
    let l_nm = rd_i32(b, p)? as usize;
    let nm = b.get(*p..*p + l_nm).ok_or("truncated index names")?;
    *p += l_nm;
    let names = nm.split(|&c| c == 0).filter(|s| !s.is_empty()).map(|s| String::from_utf8_lossy(s).into_owned()).collect();
    Ok((TbxConf { preset, col_seq, col_beg, col_end, meta, skip }, names))
}

impl Index {
    pub fn read(path: &Path) -> Result<Index, String> {
        let mut raw = Vec::new();
        flate2::read::MultiGzDecoder::new(File::open(path).map_err(|e| format!("{}: {e}", path.display()))?)
            .read_to_end(&mut raw)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let b = &raw[..];
        let mut p = 4;
        let (min_shift, depth, conf, names, is_csi, n_ref);
        if b.starts_with(b"CSI\x01") {
            min_shift = rd_i32(b, &mut p)? as u32;
            depth = rd_i32(b, &mut p)? as u32;
            let l_aux = rd_i32(b, &mut p)? as usize;
            let aux = b.get(p..p + l_aux).ok_or("truncated CSI aux")?;
            p += l_aux;
            let mut q = 0;
            let (c, n) = if l_aux >= 28 { parse_conf(aux, &mut q)? } else { (TbxConf { preset: 0, col_seq: 1, col_beg: 2, col_end: 3, meta: b'#', skip: 0 }, vec![]) };
            conf = c;
            names = n;
            is_csi = true;
            n_ref = rd_i32(b, &mut p)? as usize;
        } else if b.starts_with(b"TBI\x01") {
            n_ref = rd_i32(b, &mut p)? as usize;
            let (c, n) = parse_conf(b, &mut p)?;
            conf = c;
            names = n;
            min_shift = 14;
            depth = 5;
            is_csi = false;
        } else {
            return Err(format!("{}: not a tabix/CSI index", path.display()));
        }
        let mut refs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let mut r = RefIdx::default();
            let n_bin = rd_i32(b, &mut p)?;
            for _ in 0..n_bin {
                let bin = rd_u32(b, &mut p)?;
                if is_csi {
                    let lo = rd_u64(b, &mut p)?;
                    r.loff.insert(bin, lo);
                }
                let n_chunk = rd_i32(b, &mut p)?;
                let mut chunks = Vec::with_capacity(n_chunk.max(0) as usize);
                for _ in 0..n_chunk {
                    chunks.push((rd_u64(b, &mut p)?, rd_u64(b, &mut p)?));
                }
                r.bins.insert(bin, chunks);
            }
            if !is_csi {
                let n_intv = rd_i32(b, &mut p)?;
                for _ in 0..n_intv {
                    r.linear.push(rd_u64(b, &mut p)?);
                }
            }
            refs.push(r);
        }
        let name_ix = names.iter().enumerate().map(|(i, n)| (n.clone(), i)).collect();
        Ok(Index { min_shift, depth, conf, names, name_ix, refs, is_csi })
    }

    /// hts_reg2bins for a 0-based half-open region.
    fn reg2bins(&self, beg: i64, end: i64) -> Vec<u32> {
        let mut out = Vec::new();
        let end = end - 1;
        let mut s = self.min_shift + self.depth * 3;
        let mut t: i64 = 0;
        for l in 0..=self.depth {
            let b = t + (beg >> s);
            let e = t + (end >> s);
            for i in b..=e {
                out.push(i as u32);
            }
            if s >= 3 {
                s -= 3;
            }
            t += 1 << (l * 3);
        }
        out
    }

    /// Merged chunks to read for a 0-based half-open region.
    fn chunks(&self, tid: usize, beg: i64, end: i64) -> Vec<(u64, u64)> {
        let Some(r) = self.refs.get(tid) else { return vec![] };
        let min_off = if !self.is_csi && !r.linear.is_empty() {
            let i = ((beg >> 14) as usize).min(r.linear.len() - 1);
            r.linear[i]
        } else if self.is_csi {
            // htslib: the loffset of the deepest existing bin holding beg
            let first = ((1u64 << (3 * self.depth)) - 1) / 7;
            let mut bin = (first + ((beg as u64) >> self.min_shift)) as u32;
            loop {
                if r.bins.contains_key(&bin) || bin == 0 {
                    break;
                }
                bin = (bin - 1) >> 3;
            }
            r.loff.get(&bin).copied().unwrap_or(0)
        } else {
            0
        };
        let mut cs: Vec<(u64, u64)> = Vec::new();
        for bin in self.reg2bins(beg, end) {
            if let Some(c) = r.bins.get(&bin) {
                cs.extend(c.iter().filter(|c| c.1 > min_off).copied());
            }
        }
        cs.sort();
        let mut merged: Vec<(u64, u64)> = Vec::new();
        for c in cs {
            match merged.last_mut() {
                Some(l) if c.0 <= l.1 => l.1 = l.1.max(c.1),
                _ => merged.push(c),
            }
        }
        merged
    }
}

pub struct Tabix {
    pub path: PathBuf,
    file: File,
    pub idx: Index,
    /// current decompressed block: (compressed offset, data, compressed size)
    block: Option<(u64, std::sync::Arc<Vec<u8>>, u64)>,
    /// recently decompressed blocks, by compressed offset
    recent: HashMap<u64, (std::sync::Arc<Vec<u8>>, u64)>,
    recent_order: std::collections::VecDeque<u64>,
    /// records of the last query's chunks: (tid, chunks, [(beg, end, line)])
    last: Option<(usize, Vec<(u64, u64)>, Vec<(i64, i64, String)>)>,
}

impl Tabix {
    /// Open a bgzipped file with its .csi or .tbi index.
    pub fn open(path: &Path) -> Result<Tabix, String> {
        let csi = PathBuf::from(format!("{}.csi", path.display()));
        let tbi = PathBuf::from(format!("{}.tbi", path.display()));
        let ip = if csi.exists() {
            csi
        } else if tbi.exists() {
            tbi
        } else {
            return Err(format!("ERROR: No index found for {}", path.display()));
        };
        let idx = Index::read(&ip)?;
        let file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(Tabix { path: path.to_path_buf(), file, idx, block: None, recent: HashMap::new(), recent_order: Default::default(), last: None })
    }

    /// The index's comment character and number of skipped header lines.
    pub fn meta_skip(&self) -> (u8, i32) {
        (self.idx.conf.meta, self.idx.conf.skip)
    }

    pub fn seqnames(&self) -> &[String] {
        &self.idx.names
    }

    fn load_block(&mut self, coff: u64) -> Result<(), String> {
        if matches!(&self.block, Some((o, _, _)) if *o == coff) {
            return Ok(());
        }
        if let Some((d, c)) = self.recent.get(&coff) {
            self.block = Some((coff, d.clone(), *c));
            return Ok(());
        }
        let err = |e: std::io::Error| format!("{}: {e}", self.path.display());
        self.file.seek(SeekFrom::Start(coff)).map_err(err)?;
        let mut hdr = [0u8; 18];
        if self.file.read_exact(&mut hdr).is_err() {
            self.block = Some((coff, Default::default(), 0));
            return Ok(());
        }
        if hdr[0] != 31 || hdr[1] != 139 {
            return Err(format!("{}: not BGZF compressed", self.path.display()));
        }
        let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
        // BSIZE from the BC extra subfield (assumed first, as bgzip writes)
        let bsize = u16::from_le_bytes([hdr[16], hdr[17]]) as usize + 1;
        let mut rest = vec![0u8; bsize - 18];
        self.file.read_exact(&mut rest).map_err(|e| format!("{}: {e}", self.path.display()))?;
        let cdata = &rest[xlen - 6..rest.len() - 8];
        let isize = u32::from_le_bytes(rest[rest.len() - 4..].try_into().unwrap()) as usize;
        let mut out = Vec::with_capacity(isize);
        let mut d = Decompress::new(false);
        d.decompress_vec(cdata, &mut out, FlushDecompress::Finish).map_err(|e| format!("{}: {e}", self.path.display()))?;
        let out = std::sync::Arc::new(out);
        const KEEP: usize = 128;
        if self.recent_order.len() >= KEEP {
            if let Some(old) = self.recent_order.pop_front() {
                self.recent.remove(&old);
            }
        }
        self.recent.insert(coff, (out.clone(), bsize as u64));
        self.recent_order.push_back(coff);
        self.block = Some((coff, out, bsize as u64));
        Ok(())
    }

    /// Raw lines in [voff_beg, voff_end).
    fn read_chunk(&mut self, vbeg: u64, vend: u64, out: &mut Vec<String>) -> Result<(), String> {
        let mut coff = vbeg >> 16;
        let mut uoff = (vbeg & 0xffff) as usize;
        let mut line: Vec<u8> = Vec::new();
        let mut line_start: u64 = vbeg;
        loop {
            self.load_block(coff)?;
            let (data, csize) = {
                let b = self.block.as_ref().unwrap();
                (b.1.clone(), b.2)
            };
            if csize == 0 || data.is_empty() && csize <= 28 {
                break;
            }
            let mut i = uoff;
            while i < data.len() {
                let v = (coff << 16) | i as u64;
                if line.is_empty() {
                    line_start = v;
                    if v >= vend {
                        return Ok(());
                    }
                }
                let c = data[i];
                if c == b'\n' {
                    let mut l = String::from_utf8_lossy(&line).into_owned();
                    if l.ends_with('\r') {
                        l.pop();
                    }
                    out.push(l);
                    line.clear();
                } else {
                    line.push(c);
                }
                i += 1;
            }
            let _ = line_start;
            coff += csize;
            uoff = 0;
            if (coff << 16) >= vend && line.is_empty() {
                break;
            }
        }
        if !line.is_empty() {
            out.push(String::from_utf8_lossy(&line).into_owned());
        }
        Ok(())
    }

    /// The 0-based half-open interval htslib's tbx_parse1 gives a record.
    pub fn record_interval(&self, line: &str) -> Option<(String, i64, i64)> {
        let c = &self.idx.conf;
        let need = if c.preset & 0xffff == 2 { 8 } else { c.col_seq.max(c.col_beg).max(c.col_end).max(1) as usize };
        let fields: Vec<&str> = line.splitn(need + 1, '\t').collect();
        let chr = fields.get((c.col_seq - 1) as usize)?.to_string();
        let raw_beg: i64 = fields.get((c.col_beg - 1) as usize)?.trim().parse().ok()?;
        let ucsc = c.preset & 0x10000 != 0;
        let beg = if ucsc { raw_beg } else { raw_beg - 1 };
        let mut end = beg + 1;
        match c.preset & 0xffff {
            2 => {
                // VCF: end from REF length, or INFO END
                let r = fields.get(3).map(|s| s.len() as i64).unwrap_or(1);
                end = beg + r.max(1);
                if let Some(info) = fields.get(7) {
                    for kv in info.split(';') {
                        if let Some(e) = kv.strip_prefix("END=") {
                            if let Ok(e) = e.parse::<i64>() {
                                if e > beg {
                                    end = e;
                                }
                            }
                        }
                    }
                }
            }
            1 => {}
            _ => {
                if c.col_end > 0 {
                    if let Some(e) = fields.get((c.col_end - 1) as usize).and_then(|s| s.trim().parse::<i64>().ok()) {
                        end = e;
                        if end <= beg {
                            end = beg + 1;
                        }
                    }
                }
            }
        }
        Some((chr, beg, end))
    }

    /// Lines overlapping chr:beg-end (1-based inclusive, as a tabix
    /// region string), in file order.
    pub fn query(&mut self, chr: &str, beg: i64, end: i64) -> Result<Vec<String>, String> {
        let Some(&tid) = self.idx.name_ix.get(chr) else { return Ok(vec![]) };
        let qbeg = (beg - 1).max(0);
        let qend = end.max(qbeg + 1).min(1 << 31);
        let chunks = self.idx.chunks(tid, qbeg, qend);
        // nearby queries usually read the same chunks: keep the parsed records
        let hit = matches!(&self.last, Some((t, c, _)) if *t == tid && *c == chunks);
        if !hit {
            let mut lines = Vec::new();
            for &(a, b) in &chunks {
                self.read_chunk(a, b, &mut lines)?;
            }
            let meta = self.idx.conf.meta;
            let mut recs = Vec::with_capacity(lines.len());
            for l in lines {
                if l.as_bytes().first() == Some(&meta) || l.is_empty() {
                    continue;
                }
                if let Some((c, b, e)) = self.record_interval(&l) {
                    if c == chr {
                        recs.push((b, e, l));
                    }
                }
            }
            self.last = Some((tid, chunks, recs));
        }
        let recs = &self.last.as_ref().unwrap().2;
        Ok(recs.iter().filter(|(b, e, _)| *b < qend && *e > qbeg).map(|(_, _, l)| l.clone()).collect())
    }
}
