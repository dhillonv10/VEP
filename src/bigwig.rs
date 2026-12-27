//! A bigWig reader (UCSC bbi format): chromosome B+ tree, R-tree index and
//! zlib-compressed data blocks. Interval queries follow kent's
//! bigWigIntervalQuery, which clips intervals to the query range.

use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

const BIGWIG_MAGIC: u32 = 0x888F_FC26;
const BPT_MAGIC: u32 = 0x78CA_8C91;
const CIRTREE_MAGIC: u32 = 0x2468_ACE0;

#[derive(Debug, Clone, Copy)]
pub struct Interval {
    /// 0-based start
    pub start: u32,
    /// exclusive end
    pub end: u32,
    pub value: f32,
}

pub struct BigWig {
    f: crate::tabix::SourceReader,
    swap: bool,
    uncompress_buf_size: u32,
    index_offset: u64,
    /// (name, id, size)
    pub chroms: Vec<(String, u32, u32)>,
    /// zoom levels: (reductionLevel, index offset)
    zooms: Vec<(u32, u64)>,
    /// R-tree nodes read so far, by file offset
    nodes: std::collections::HashMap<u64, std::sync::Arc<RNode>>,
    /// the last data blocks expanded, by file offset
    blocks_seen: std::collections::VecDeque<(u64, std::sync::Arc<Vec<u8>>)>,
}

struct RNode {
    leaf: bool,
    /// (start chrom, start base, end chrom, end base, offset, size)
    items: Vec<(u32, u32, u32, u32, u64, u64)>,
}

/// One element of bigWigSummaryArrayExtended.
#[derive(Debug, Clone, Copy, Default)]
pub struct SummaryElement {
    pub valid_count: u32,
    pub sum_data: f64,
}

fn rd<const N: usize>(f: &mut crate::tabix::SourceReader) -> std::io::Result<[u8; N]> {
    let mut b = [0u8; N];
    f.read_exact(&mut b)?;
    Ok(b)
}

impl BigWig {
    pub fn open(path: &Path) -> Result<BigWig, String> {
        let mut f = crate::tabix::SourceReader::open(&path.display().to_string()).map_err(|e| format!("ERROR: Failed to open {}: {e}", path.display()))?;
        let err = |e: std::io::Error| format!("ERROR: Failed to open {}: {e}", path.display());
        let m = rd::<4>(&mut f).map_err(err)?;
        let swap = if u32::from_le_bytes(m) == BIGWIG_MAGIC {
            false
        } else if u32::from_be_bytes(m) == BIGWIG_MAGIC {
            true
        } else {
            return Err(format!("ERROR: Failed to open {}\n", path.display()));
        };
        let mut bw = BigWig {
            f,
            swap,
            uncompress_buf_size: 0,
            index_offset: 0,
            chroms: vec![],
            zooms: vec![],
            nodes: Default::default(),
            blocks_seen: Default::default(),
        };
        bw.f.seek(SeekFrom::Start(6)).map_err(err)?;
        let zoom_levels = bw.u16().map_err(err)?;
        let chrom_tree = bw.u64().map_err(err)?;
        let _full_data = bw.u64().map_err(err)?;
        bw.index_offset = bw.u64().map_err(err)?;
        bw.f.seek(SeekFrom::Start(52)).map_err(err)?;
        bw.uncompress_buf_size = bw.u32().map_err(err)?;
        bw.f.seek(SeekFrom::Start(64)).map_err(err)?;
        for _ in 0..zoom_levels {
            let reduction = bw.u32().map_err(err)?;
            let _reserved = bw.u32().map_err(err)?;
            let _data = bw.u64().map_err(err)?;
            let index = bw.u64().map_err(err)?;
            bw.zooms.push((reduction, index));
        }
        bw.read_chroms(chrom_tree).map_err(err)?;
        Ok(bw)
    }

    fn u16(&mut self) -> std::io::Result<u16> {
        let b = rd::<2>(&mut self.f)?;
        Ok(if self.swap { u16::from_be_bytes(b) } else { u16::from_le_bytes(b) })
    }
    fn u32(&mut self) -> std::io::Result<u32> {
        let b = rd::<4>(&mut self.f)?;
        Ok(if self.swap { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) })
    }
    fn u64(&mut self) -> std::io::Result<u64> {
        let b = rd::<8>(&mut self.f)?;
        Ok(if self.swap { u64::from_be_bytes(b) } else { u64::from_le_bytes(b) })
    }

    fn read_chroms(&mut self, off: u64) -> std::io::Result<()> {
        self.f.seek(SeekFrom::Start(off))?;
        if self.u32()? != BPT_MAGIC {
            return Err(std::io::Error::other("bad chromosome tree"));
        }
        let _block = self.u32()?;
        let key_size = self.u32()? as usize;
        let _val_size = self.u32()?;
        let _items = self.u64()?;
        let _res = self.u64()?;
        let root = self.f.stream_position()?;
        self.read_bpt_node(root, key_size)
    }

    fn read_bpt_node(&mut self, off: u64, key_size: usize) -> std::io::Result<()> {
        self.f.seek(SeekFrom::Start(off))?;
        let hdr = rd::<2>(&mut self.f)?;
        let is_leaf = hdr[0] != 0;
        let n = self.u16()?;
        let mut children = Vec::new();
        for _ in 0..n {
            let mut key = vec![0u8; key_size];
            self.f.read_exact(&mut key)?;
            if is_leaf {
                let id = self.u32()?;
                let size = self.u32()?;
                let end = key.iter().position(|&c| c == 0).unwrap_or(key.len());
                self.chroms.push((String::from_utf8_lossy(&key[..end]).into_owned(), id, size));
            } else {
                children.push(self.u64()?);
            }
        }
        for c in children {
            self.read_bpt_node(c, key_size)?;
        }
        Ok(())
    }

    /// Leaf blocks (offset, size) of the R-tree overlapping chrom:[start, end).
    fn blocks(&mut self, id: u32, start: u32, end: u32) -> std::io::Result<Vec<(u64, u64)>> {
        self.blocks_at(self.index_offset, id, start, end)
    }

    fn blocks_at(&mut self, index: u64, id: u32, start: u32, end: u32) -> std::io::Result<Vec<(u64, u64)>> {
        self.f.seek(SeekFrom::Start(index))?;
        if self.u32()? != CIRTREE_MAGIC {
            return Err(std::io::Error::other("bad R-tree index"));
        }
        let mut out = Vec::new();
        self.rtree_node(index + 48, id, start, end, &mut out)?;
        Ok(out)
    }

    fn block_data(&mut self, off: u64, size: u64) -> Result<std::sync::Arc<Vec<u8>>, String> {
        if let Some((_, b)) = self.blocks_seen.iter().find(|(o, _)| *o == off) {
            return Ok(b.clone());
        }
        self.f.seek(SeekFrom::Start(off)).map_err(|e| e.to_string())?;
        let mut raw = vec![0u8; size as usize];
        self.f.read_exact(&mut raw).map_err(|e| e.to_string())?;
        let d = if self.uncompress_buf_size > 0 {
            let mut d = Vec::with_capacity(self.uncompress_buf_size as usize);
            flate2::read::ZlibDecoder::new(&raw[..]).read_to_end(&mut d).map_err(|e| e.to_string())?;
            d
        } else {
            raw
        };
        let d = std::sync::Arc::new(d);
        self.blocks_seen.push_front((off, d.clone()));
        self.blocks_seen.truncate(64);
        Ok(d)
    }

    pub fn chrom_size(&self, chrom: &str) -> Option<u32> {
        self.chroms.iter().find(|(n, _, _)| n == chrom).map(|c| c.2)
    }

    /// bbiSummaryArrayExtended(chrom, start, end, 1): the one summary
    /// element (None where kent finds no data). Zoom levels are used as
    /// kent uses them, data scaled by the overlapped fraction of a record.
    pub fn summary(&mut self, chrom: &str, start: u32, end: u32) -> Result<Option<SummaryElement>, String> {
        if start >= end {
            return Ok(None);
        }
        let zoom_level = ((end - start) / 2) as i64;
        // bbiBestZoom as Bio::DB::BigFile builds it (kent v335): the
        // closest level at or below the wanted reduction
        let mut zoom = None;
        if zoom_level > 1 {
            let mut closest = u32::MAX;
            for &(red, idx) in &self.zooms {
                if zoom_level >= red as i64 {
                    let diff = (zoom_level - red as i64) as u32;
                    if diff < closest {
                        closest = diff;
                        zoom = Some(idx);
                    }
                }
            }
        }
        let Some(&(_, id, _)) = self.chroms.iter().find(|(n, _, _)| n == chrom) else { return Ok(None) };
        let normalize = |cf: f64, sum: f64| {
            let vc = cf.ceil() as u32;
            let nf = vc as f64 / cf;
            SummaryElement { valid_count: vc, sum_data: sum * nf }
        };
        if let Some(index) = zoom {
            // bbiSummariesInRegion
            let blocks = self.blocks_at(index, id, start, end).map_err(|e| e.to_string())?;
            let mut sums: Vec<(u32, u32, u32, f64)> = Vec::new();
            for (off, size) in blocks {
                let d = self.block_data(off, size)?;
                let u32_at = |p: usize| -> u32 {
                    let b: [u8; 4] = d[p..p + 4].try_into().unwrap();
                    if self.swap { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) }
                };
                for k in 0..d.len() / 32 {
                    let p = k * 32;
                    let (cid, s, e, vc) = (u32_at(p), u32_at(p + 4), u32_at(p + 8), u32_at(p + 12));
                    let sum_data = f32::from_bits(u32_at(p + 24)) as f64;
                    if cid == id && s.max(start) < e.min(end) {
                        sums.push((s, e, vc, sum_data));
                    }
                }
            }
            if sums.is_empty() {
                return Ok(None);
            }
            // bbiSummarySlice over [start, end)
            let (mut cf, mut sd) = (0f64, 0f64);
            for &(s, e, vc, sum) in sums.iter().skip_while(|x| x.1 <= start).take_while(|x| x.0 < end) {
                let overlap = e.min(end) as i64 - s.max(start) as i64;
                if overlap > 0 {
                    let factor = overlap as f64 / (e - s) as f64;
                    cf += vc as f64 * factor;
                    sd += sum * factor;
                }
            }
            return Ok((cf > 0.0).then(|| normalize(cf, sd)));
        }
        let ivs = self.query(chrom, start, end)?;
        if ivs.is_empty() {
            return Ok(None);
        }
        // bbiIntervalSlice over [start, end)
        let (mut cf, mut sd) = (0f64, 0f64);
        for iv in ivs.iter().skip_while(|x| x.end <= start).take_while(|x| x.start < end) {
            let overlap = iv.end.min(end) as i64 - iv.start.max(start) as i64;
            if overlap > 0 {
                let size = (iv.end - iv.start) as f64;
                let w = size * (overlap as f64 / size);
                cf += w;
                sd += iv.value as f64 * w;
            }
        }
        let el = normalize(cf, sd);
        Ok(Some(el).filter(|e| e.valid_count > 0))
    }

    fn node(&mut self, off: u64) -> std::io::Result<std::sync::Arc<RNode>> {
        if let Some(n) = self.nodes.get(&off) {
            return Ok(n.clone());
        }
        self.f.seek(SeekFrom::Start(off))?;
        let hdr = rd::<2>(&mut self.f)?;
        let leaf = hdr[0] != 0;
        let n = self.u16()? as usize;
        let item = if leaf { 32 } else { 24 };
        let mut buf = vec![0u8; n * item];
        self.f.read_exact(&mut buf)?;
        let u32_at = |p: usize| -> u32 {
            let b: [u8; 4] = buf[p..p + 4].try_into().unwrap();
            if self.swap { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) }
        };
        let u64_at = |p: usize| -> u64 {
            let b: [u8; 8] = buf[p..p + 8].try_into().unwrap();
            if self.swap { u64::from_be_bytes(b) } else { u64::from_le_bytes(b) }
        };
        let items = (0..n)
            .map(|k| {
                let p = k * item;
                (u32_at(p), u32_at(p + 4), u32_at(p + 8), u32_at(p + 12), u64_at(p + 16), if leaf { u64_at(p + 24) } else { 0 })
            })
            .collect();
        let node = std::sync::Arc::new(RNode { leaf, items });
        if self.nodes.len() > 200_000 {
            self.nodes.clear();
        }
        self.nodes.insert(off, node.clone());
        Ok(node)
    }

    fn rtree_node(&mut self, off: u64, id: u32, start: u32, end: u32, out: &mut Vec<(u64, u64)>) -> std::io::Result<()> {
        let node = self.node(off)?;
        let mut children = Vec::new();
        for &(sc, sb, ec, eb, o, size) in &node.items {
            // cirTreeOverlaps: (qChrom, qStart) < (eChrom, eBase) && (qChrom, qEnd) > (sChrom, sBase)
            let overlaps = (id, start) < (ec, eb) && (id, end) > (sc, sb);
            if overlaps {
                if node.leaf {
                    out.push((o, size));
                } else {
                    children.push(o);
                }
            }
        }
        for c in children {
            self.rtree_node(c, id, start, end, out)?;
        }
        Ok(())
    }

    /// bigWigIntervalQuery(chrom, start, end), 0-based half-open.
    pub fn query(&mut self, chrom: &str, start: u32, end: u32) -> Result<Vec<Interval>, String> {
        let Some(&(_, id, _)) = self.chroms.iter().find(|(n, _, _)| n == chrom) else { return Ok(vec![]) };
        let blocks = self.blocks(id, start, end).map_err(|e| e.to_string())?;
        let mut out = Vec::new();
        for (off, size) in blocks {
            let data = self.block_data(off, size)?;
            self.parse_block(&data, id, start, end, &mut out);
        }
        Ok(out)
    }

    fn parse_block(&self, d: &[u8], id: u32, qs: u32, qe: u32, out: &mut Vec<Interval>) {
        let u32_at = |p: usize| -> u32 {
            let b: [u8; 4] = d[p..p + 4].try_into().unwrap();
            if self.swap { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) }
        };
        let f32_at = |p: usize| f32::from_bits(u32_at(p));
        if d.len() < 24 {
            return;
        }
        let chrom = u32_at(0);
        let chrom_start = u32_at(4);
        let step = u32_at(12);
        let span = u32_at(16);
        let typ = d[20];
        let count = if self.swap { u16::from_be_bytes([d[22], d[23]]) } else { u16::from_le_bytes([d[22], d[23]]) } as usize;
        if chrom != id {
            return;
        }
        let mut push = |s: u32, e: u32, v: f32| {
            let s = s.max(qs);
            let e = e.min(qe);
            if s < e {
                out.push(Interval { start: s, end: e, value: v });
            }
        };
        let mut p = 24;
        for i in 0..count {
            match typ {
                1 => {
                    if p + 12 > d.len() {
                        break;
                    }
                    push(u32_at(p), u32_at(p + 4), f32_at(p + 8));
                    p += 12;
                }
                2 => {
                    if p + 8 > d.len() {
                        break;
                    }
                    let s = u32_at(p);
                    push(s, s + span, f32_at(p + 4));
                    p += 8;
                }
                3 => {
                    if p + 4 > d.len() {
                        break;
                    }
                    let s = chrom_start + i as u32 * step;
                    push(s, s + span, f32_at(p));
                    p += 4;
                }
                _ => break,
            }
        }
    }
}
