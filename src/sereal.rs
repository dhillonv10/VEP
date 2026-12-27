//! Sereal (the serialiser VEP caches use after `vep_convert_cache
//! --sereal`): a decoder into the same value arena as crate::storable, an
//! encoder from it (protocol 3, Snappy-compressed as Sereal::Encoder's
//! `compress => 1` writes), and Snappy itself.

use crate::storable::{Id, Node, Store, Val};
use std::collections::HashMap;

type R<T> = Result<T, String>;

const MAGIC_V3: &[u8; 4] = b"=\xF3rl";
const MAGIC_V1: &[u8; 4] = b"=srl";
const TRACK: u8 = 0x80;

// ------------------------------------------------------------- decoding

/// Decode a Sereal document. The root is the referent of the top-level
/// reference, as crate::storable::parse gives it.
pub fn parse(doc: &[u8]) -> R<Store> {
    if doc.len() < 6 {
        return Err("Sereal: document too short".into());
    }
    let magic = &doc[..4];
    let vt = doc[4];
    let (version, kind) = (vt & 0x0f, vt >> 4);
    if !((magic == MAGIC_V1 && version <= 2) || (magic == MAGIC_V3 && version >= 3)) {
        return Err("Sereal: bad magic".into());
    }
    if kind & 8 != 0 {
        return Err("Sereal: checksummed documents are not supported".into());
    }
    let mut p = 5;
    let suffix = varint(doc, &mut p)? as usize;
    p = p.checked_add(suffix).filter(|&x| x <= doc.len()).ok_or("Sereal: bad header suffix")?;
    let body: Vec<u8> = match kind {
        0 => doc[p..].to_vec(),
        1 => snappy_decompress(&doc[p..])?,
        2 => {
            let n = varint(doc, &mut p)? as usize;
            let end = p.checked_add(n).filter(|&x| x <= doc.len()).ok_or("Sereal: truncated Snappy body")?;
            snappy_decompress(&doc[p..end])?
        }
        3 => {
            let _ulen = varint(doc, &mut p)?;
            let n = varint(doc, &mut p)? as usize;
            let end = p.checked_add(n).filter(|&x| x <= doc.len()).ok_or("Sereal: truncated zlib body")?;
            let mut out = Vec::new();
            std::io::Read::read_to_end(&mut flate2::read::ZlibDecoder::new(&doc[p..end]), &mut out).map_err(|e| format!("Sereal: {e}"))?;
            out
        }
        4 => return Err("Sereal: Zstandard-compressed documents are not supported".into()),
        k => return Err(format!("Sereal: unknown document type {k}")),
    };
    // offsets are 1-based positions in the body (v2+), or 0-based from the
    // document start (v1)
    let base = if version >= 2 { 1 } else { p };
    let mut d = Dec { b: &body, p: 0, base, nodes: Vec::new(), tracked: HashMap::new() };
    let top = d.item()?;
    let root = match d.nodes[top].val {
        Val::Ref(t) => t,
        _ => top,
    };
    Ok(Store { nodes: d.nodes, root })
}

fn varint(b: &[u8], p: &mut usize) -> R<u64> {
    let mut v = 0u64;
    let mut shift = 0;
    loop {
        let x = *b.get(*p).ok_or("Sereal: truncated varint")?;
        *p += 1;
        if shift < 64 {
            v |= ((x & 0x7f) as u64) << shift;
        }
        if x & 0x80 == 0 {
            return Ok(v);
        }
        shift += 7;
        if shift > 70 {
            return Err("Sereal: varint too long".into());
        }
    }
}

struct Dec<'a> {
    b: &'a [u8],
    p: usize,
    base: usize,
    nodes: Vec<Node>,
    /// offset (as written in the document) of a tracked tag -> its value
    tracked: HashMap<usize, Id>,
}

impl Dec<'_> {
    fn node(&mut self, val: Val) -> Id {
        self.nodes.push(Node { val, class: None });
        self.nodes.len() - 1
    }
    fn byte(&mut self) -> R<u8> {
        let x = *self.b.get(self.p).ok_or("Sereal: unexpected end of data")?;
        self.p += 1;
        Ok(x)
    }
    fn bytes(&mut self, n: usize) -> R<&[u8]> {
        let end = self.p.checked_add(n).filter(|&e| e <= self.b.len()).ok_or("Sereal: unexpected end of data")?;
        let s = &self.b[self.p..end];
        self.p = end;
        Ok(s)
    }
    fn varint(&mut self) -> R<u64> {
        varint(self.b, &mut self.p)
    }
    fn offset(&mut self) -> R<usize> {
        let o = self.varint()? as usize;
        o.checked_sub(self.base).filter(|&x| x < self.b.len()).ok_or_else(|| "Sereal: bad offset".to_string())
    }
    /// The string an offset (or the current position) holds, for COPY,
    /// class names and hash keys.
    fn string_at(&mut self, at: usize) -> R<Vec<u8>> {
        let save = self.p;
        self.p = at;
        let r = self.string();
        self.p = save;
        r
    }
    fn string(&mut self) -> R<Vec<u8>> {
        let t = self.byte()? & !TRACK;
        match t {
            0x60..=0x7f => Ok(self.bytes((t & 0x1f) as usize)?.to_vec()),
            0x26 | 0x27 => {
                let n = self.varint()? as usize;
                Ok(self.bytes(n)?.to_vec())
            }
            0x2f => {
                let at = self.offset()?;
                self.string_at(at)
            }
            _ => Err(format!("Sereal: expected a string, found tag {t:#x}")),
        }
    }

    /// One item; its value's node.
    fn item(&mut self) -> R<Id> {
        let start = self.p;
        let raw = self.byte()?;
        let t = raw & !TRACK;
        let id = match t {
            0x00..=0x0f => self.node(Val::Int(t as i64)),
            0x10..=0x1f => self.node(Val::Int(t as i64 - 32)),
            0x20 => {
                let v = self.varint()?;
                self.node(if v > i64::MAX as u64 { Val::Num(v as f64) } else { Val::Int(v as i64) })
            }
            0x21 => {
                let z = self.varint()?;
                self.node(Val::Int(((z >> 1) as i64) ^ -((z & 1) as i64)))
            }
            0x3c => {
                let v = self.varint()?;
                self.node(Val::Int((v as i64).wrapping_neg()))
            }
            0x22 => {
                let s = self.bytes(4)?;
                let v = f32::from_le_bytes([s[0], s[1], s[2], s[3]]) as f64;
                self.node(Val::Num(v))
            }
            0x23 => {
                let s = self.bytes(8)?;
                let v = f64::from_le_bytes(s.try_into().unwrap());
                self.node(Val::Num(v))
            }
            0x24 => return Err("Sereal: long doubles are not supported".into()),
            0x38 => return Err("Sereal: 128-bit floats are not supported".into()),
            0x25 | 0x39 => self.node(Val::Undef),
            0x3a | 0x34 => self.node(Val::Str(Vec::new())),
            0x3b | 0x35 => self.node(Val::Int(1)),
            0x26 | 0x27 | 0x60..=0x7f | 0x2f => {
                self.p = start;
                let s = self.string()?;
                self.node(Val::Str(s))
            }
            0x28 => {
                let r = self.node(Val::Pending);
                if raw & TRACK != 0 {
                    self.tracked.insert(start, r);
                }
                let target = self.referent()?;
                self.nodes[r].val = Val::Ref(target);
                return Ok(r);
            }
            0x29 => {
                let at = self.offset()?;
                let target = *self.tracked.get(&at).ok_or("Sereal: REFP to an untracked item")?;
                self.node(Val::Ref(target))
            }
            0x40..=0x4f | 0x50..=0x5f => {
                let r = self.node(Val::Pending);
                if raw & TRACK != 0 {
                    self.tracked.insert(start, r);
                }
                let n = (t & 0x0f) as usize;
                let agg = if t < 0x50 { self.array_body(n, None)? } else { self.hash_body(n, None)? };
                self.nodes[r].val = Val::Ref(agg);
                return Ok(r);
            }
            0x2c | 0x2d | 0x32 | 0x33 => {
                let class = if t == 0x2c || t == 0x32 {
                    self.string()?
                } else {
                    let at = self.offset()?;
                    self.string_at(at)?
                };
                let r = self.item()?;
                let target = match self.nodes[r].val {
                    Val::Ref(x) => x,
                    _ => r,
                };
                self.nodes[target].class = Some(String::from_utf8_lossy(&class).into_owned());
                r
            }
            0x2e => {
                let at = self.offset()?;
                return self.tracked.get(&at).copied().ok_or_else(|| "Sereal: ALIAS to an untracked item".to_string());
            }
            0x30 => return self.item(),
            0x3f => {
                let id = self.item()?;
                if raw & TRACK != 0 {
                    self.tracked.insert(start, id);
                }
                return Ok(id);
            }
            0x31 => return Err("Sereal: regexps are not supported".into()),
            0x3e => return Err("Sereal: extended tags are not supported".into()),
            0x2a | 0x2b => return Err("Sereal: a bare HASH or ARRAY outside a reference".into()),
            _ => return Err(format!("Sereal: unknown tag {t:#x}")),
        };
        if raw & TRACK != 0 {
            self.tracked.insert(start, id);
        }
        Ok(id)
    }

    /// What REFN points to: an aggregate (HASH/ARRAY) or any other item.
    fn referent(&mut self) -> R<Id> {
        loop {
            let start = self.p;
            let raw = *self.b.get(self.p).ok_or("Sereal: unexpected end of data")?;
            let t = raw & !TRACK;
            if t == 0x3f {
                self.p += 1;
                continue;
            }
            if t == 0x2a || t == 0x2b {
                self.p += 1;
                let n = self.varint()? as usize;
                let track = (raw & TRACK != 0).then_some(start);
                return if t == 0x2a { self.hash_body(n, track) } else { self.array_body(n, track) };
            }
            return self.item();
        }
    }

    fn array_body(&mut self, n: usize, track: Option<usize>) -> R<Id> {
        let id = self.node(Val::Pending);
        if let Some(at) = track {
            self.tracked.insert(at, id);
        }
        let mut items = Vec::with_capacity(n.min(1 << 20));
        for _ in 0..n {
            items.push(self.item()?);
        }
        self.nodes[id].val = Val::Array(items);
        Ok(id)
    }

    fn hash_body(&mut self, n: usize, track: Option<usize>) -> R<Id> {
        let id = self.node(Val::Pending);
        if let Some(at) = track {
            self.tracked.insert(at, id);
        }
        let mut items = Vec::with_capacity(n.min(1 << 20));
        for _ in 0..n {
            let k = self.string()?;
            let v = self.item()?;
            items.push((k, v));
        }
        self.nodes[id].val = Val::Hash(items);
        Ok(id)
    }
}

// ------------------------------------------------------------- encoding

/// Encode a value arena (its root as the referent of the top-level
/// reference) as a Snappy-compressed protocol 3 document.
pub fn encode(st: &Store) -> Vec<u8> {
    let n = st.nodes.len();
    // how often each node is a reference target, and a container slot
    let mut refs = vec![0u32; n];
    let mut slots = vec![0u32; n];
    refs[st.root] += 1;
    for node in &st.nodes {
        match &node.val {
            Val::Ref(t) => refs[*t] += 1,
            Val::Array(a) => a.iter().for_each(|&i| slots[i] += 1),
            Val::Hash(h) => h.iter().for_each(|(_, i)| slots[*i] += 1),
            _ => {}
        }
    }
    let mut e = Enc { st, body: Vec::new(), refs, slots, done: vec![usize::MAX; n], as_slot: vec![usize::MAX; n], strings: HashMap::new(), classes: HashMap::new() };
    e.reference(st.root);
    let body = e.body;
    let mut out = MAGIC_V3.to_vec();
    out.push((2 << 4) | 3);
    out.push(0);
    let comp = snappy_compress(&body);
    put_varint(&mut out, comp.len() as u64);
    out.extend(comp);
    out
}

fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

struct Enc<'a> {
    st: &'a Store,
    body: Vec<u8>,
    refs: Vec<u32>,
    slots: Vec<u32>,
    /// body offset of a node's tag once written as a referent
    done: Vec<usize>,
    /// body offset of a node written in a container slot
    as_slot: Vec<usize>,
    /// strings written so far (for COPY): bytes -> offset
    strings: HashMap<Vec<u8>, usize>,
    classes: HashMap<String, usize>,
}

impl Enc<'_> {
    fn off(&self) -> usize {
        self.body.len()
    }
    fn tag(&mut self, t: u8, track: bool) {
        self.body.push(if track { t | TRACK } else { t });
    }
    fn string(&mut self, s: &[u8], track: bool) {
        // reuse a long enough earlier string, as Sereal::Encoder does for keys
        if !track && s.len() > 3 {
            if let Some(&at) = self.strings.get(s) {
                self.body.push(0x2f);
                put_varint(&mut self.body, at as u64 + 1);
                return;
            }
        }
        let at = self.off();
        if s.len() < 32 {
            self.tag(0x60 | s.len() as u8, track);
        } else {
            self.tag(0x26, track);
            put_varint(&mut self.body, s.len() as u64);
        }
        self.body.extend_from_slice(s);
        if s.len() > 3 {
            self.strings.entry(s.to_vec()).or_insert(at);
        }
    }
    fn int(&mut self, v: i64, track: bool) {
        if (0..16).contains(&v) {
            self.tag(v as u8, track);
        } else if (-16..0).contains(&v) {
            self.tag((v + 32) as u8, track);
        } else if v >= 0 {
            self.tag(0x20, track);
            put_varint(&mut self.body, v as u64);
        } else {
            self.tag(0x21, track);
            put_varint(&mut self.body, ((v << 1) ^ (v >> 63)) as u64);
        }
    }

    /// A container slot holding node `id`.
    fn slot(&mut self, id: Id) {
        if self.as_slot[id] != usize::MAX {
            self.body.push(0x2e);
            put_varint(&mut self.body, self.as_slot[id] as u64 + 1);
            return;
        }
        let track = self.slots[id] > 1;
        self.as_slot[id] = self.off();
        self.scalar(id, track);
    }

    /// A scalar node (plain value or reference).
    fn scalar(&mut self, id: Id, track: bool) {
        match &self.st.nodes[id].val {
            Val::Undef | Val::Pending => self.tag(0x25, track),
            Val::Int(v) => self.int(*v, track),
            Val::Num(f) => {
                self.tag(0x23, track);
                self.body.extend_from_slice(&f.to_le_bytes());
            }
            Val::Str(s) => {
                let s = s.clone();
                self.string(&s, track)
            }
            Val::Ref(t) => {
                let t = *t;
                if track {
                    // a tracked slot holding a reference: wrap it so the
                    // track bit sits on the reference's own tag
                    self.tag(0x3f, true);
                }
                self.reference(t)
            }
            // an aggregate in a slot (Storable gives these for arrays of
            // arrays without references): store it as a reference
            Val::Array(_) | Val::Hash(_) => {
                if track {
                    self.tag(0x3f, true);
                }
                self.reference(id)
            }
        }
    }

    /// A reference to node `t`.
    fn reference(&mut self, t: Id) {
        if self.done[t] != usize::MAX {
            self.body.push(0x29);
            put_varint(&mut self.body, self.done[t] as u64 + 1);
            return;
        }
        if let Some(c) = self.st.nodes[t].class.clone() {
            match self.classes.get(&c) {
                Some(&at) => {
                    self.body.push(0x2d);
                    put_varint(&mut self.body, at as u64 + 1);
                }
                None => {
                    self.body.push(0x2c);
                    let at = self.off();
                    let cb = c.as_bytes().to_vec();
                    // the class string itself, never as COPY (OBJECTV needs a string tag)
                    if cb.len() < 32 {
                        self.body.push(0x60 | cb.len() as u8);
                    } else {
                        self.body.push(0x26);
                        put_varint(&mut self.body, cb.len() as u64);
                    }
                    self.body.extend_from_slice(&cb);
                    self.classes.insert(c, at);
                }
            }
        }
        self.body.push(0x28);
        let track = self.refs[t] > 1 || self.slots[t] > 0;
        self.done[t] = self.off();
        match &self.st.nodes[t].val {
            Val::Array(a) => {
                let a = a.clone();
                self.tag(0x2b, track);
                put_varint(&mut self.body, a.len() as u64);
                for i in a {
                    self.slot(i);
                }
            }
            Val::Hash(h) => {
                let h = h.clone();
                self.tag(0x2a, track);
                put_varint(&mut self.body, h.len() as u64);
                for (k, v) in h {
                    self.string(&k, false);
                    self.slot(v);
                }
            }
            _ => {
                // a reference to a scalar: the scalar is also the node a
                // container slot may hold
                if self.as_slot[t] == usize::MAX {
                    self.as_slot[t] = self.done[t];
                }
                self.scalar(t, track)
            }
        }
    }
}

// --------------------------------------------------------------- Snappy

/// Snappy decompression of one raw block (length preamble included).
pub fn snappy_decompress(b: &[u8]) -> R<Vec<u8>> {
    let mut p = 0;
    let n = varint(b, &mut p)? as usize;
    let mut out: Vec<u8> = Vec::with_capacity(n.min(1 << 28));
    let err = || "Sereal: corrupt Snappy data".to_string();
    while p < b.len() {
        let tag = b[p];
        p += 1;
        match tag & 3 {
            0 => {
                let mut len = (tag >> 2) as usize;
                if len >= 60 {
                    let k = len - 59;
                    let s = b.get(p..p + k).ok_or_else(err)?;
                    len = s.iter().rev().fold(0usize, |a, &x| (a << 8) | x as usize);
                    p += k;
                }
                len += 1;
                out.extend_from_slice(b.get(p..p + len).ok_or_else(err)?);
                p += len;
            }
            k => {
                let (len, off) = match k {
                    1 => {
                        let o = ((tag as usize >> 5) << 8) | *b.get(p).ok_or_else(err)? as usize;
                        p += 1;
                        (((tag >> 2) & 7) as usize + 4, o)
                    }
                    2 => {
                        let s = b.get(p..p + 2).ok_or_else(err)?;
                        p += 2;
                        ((tag >> 2) as usize + 1, u16::from_le_bytes([s[0], s[1]]) as usize)
                    }
                    _ => {
                        let s = b.get(p..p + 4).ok_or_else(err)?;
                        p += 4;
                        ((tag >> 2) as usize + 1, u32::from_le_bytes([s[0], s[1], s[2], s[3]]) as usize)
                    }
                };
                if off == 0 || off > out.len() {
                    return Err(err());
                }
                let start = out.len() - off;
                for i in 0..len {
                    let x = out[start + i];
                    out.push(x);
                }
            }
        }
    }
    if out.len() != n {
        return Err(err());
    }
    Ok(out)
}

/// Snappy compression (greedy, a 4-byte hash table over 64 KiB blocks).
pub fn snappy_compress(input: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(input.len() / 2 + 16);
    put_varint(&mut out, input.len() as u64);
    for block in input.chunks(1 << 16) {
        compress_block(block, &mut out);
    }
    out
}

fn literal(out: &mut Vec<u8>, s: &[u8]) {
    if s.is_empty() {
        return;
    }
    let n = s.len() - 1;
    if n < 60 {
        out.push((n as u8) << 2);
    } else {
        let bytes = if n < 1 << 8 { 1 } else if n < 1 << 16 { 2 } else if n < 1 << 24 { 3 } else { 4 };
        out.push(((59 + bytes) as u8) << 2);
        out.extend_from_slice(&(n as u32).to_le_bytes()[..bytes]);
    }
    out.extend_from_slice(s);
}

fn copy(out: &mut Vec<u8>, off: usize, mut len: usize) {
    while len > 0 {
        let l = if len > 64 { if len - 64 < 4 { 60 } else { 64 } } else { len };
        if (4..12).contains(&l) && off < 2048 {
            out.push(1 | (((l - 4) as u8) << 2) | (((off >> 8) as u8) << 5));
            out.push(off as u8);
        } else {
            out.push(2 | (((l - 1) as u8) << 2));
            out.extend_from_slice(&(off as u16).to_le_bytes());
        }
        len -= l;
    }
}

fn compress_block(b: &[u8], out: &mut Vec<u8>) {
    const BITS: u32 = 14;
    let mut table = vec![0u32; 1 << BITS];
    let hash = |i: usize| (u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]).wrapping_mul(0x1e35_a7bd) >> (32 - BITS)) as usize;
    let (mut i, mut lit) = (0usize, 0usize);
    while i + 4 <= b.len() {
        let h = hash(i);
        let cand = table[h] as usize;
        table[h] = i as u32;
        if cand < i && b[cand..cand + 4] == b[i..i + 4] {
            let mut len = 4;
            while i + len < b.len() && b[cand + len] == b[i + len] {
                len += 1;
            }
            literal(out, &b[lit..i]);
            copy(out, i - cand, len);
            i += len;
            lit = i;
        } else {
            i += 1;
        }
    }
    literal(out, &b[lit..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn snappy_round_trip() {
        let mut data = Vec::new();
        for i in 0..200000u32 {
            data.extend_from_slice(format!("key{} value{} ", i % 97, i % 13).as_bytes());
        }
        let c = snappy_compress(&data);
        assert!(c.len() < data.len() / 3);
        assert_eq!(snappy_decompress(&c).unwrap(), data);
        assert_eq!(snappy_decompress(&snappy_compress(b"")).unwrap(), b"");
        assert_eq!(snappy_decompress(&snappy_compress(b"abc")).unwrap(), b"abc");
    }

    #[test]
    fn sereal_round_trip() {
        // { a => [1, -5, 300, -300, 1.5, "x", undef, \"s"], b => $obj, c => $obj }
        let mut nodes = Vec::new();
        let mut node = |v: Val, c: Option<&str>| {
            nodes.push(Node { val: v, class: c.map(String::from) });
            nodes.len() - 1
        };
        let ints: Vec<Id> = [1i64, -5, 300, -300].iter().map(|&v| node(Val::Int(v), None)).collect();
        let f = node(Val::Num(1.5), None);
        let s = node(Val::Str(b"x".to_vec()), None);
        let u = node(Val::Undef, None);
        let sc = node(Val::Str(b"s".to_vec()), None);
        let rsc = node(Val::Ref(sc), None);
        let mut items = ints.clone();
        items.extend([f, s, u, rsc]);
        let arr = node(Val::Array(items), None);
        let ra = node(Val::Ref(arr), None);
        let k = node(Val::Str(b"v".to_vec()), None);
        let obj = node(Val::Hash(vec![(b"name".to_vec(), k)]), Some("Bio::Thing"));
        let r1 = node(Val::Ref(obj), None);
        let r2 = node(Val::Ref(obj), None);
        let root = node(Val::Hash(vec![(b"a".to_vec(), ra), (b"b".to_vec(), r1), (b"c".to_vec(), r2)]), None);
        let st = Store { nodes, root };
        let doc = encode(&st);
        let back = parse(&doc).unwrap();
        let a = back.deref(back.get(back.root, "a").unwrap());
        let arr = back.array(a).unwrap();
        let vals: Vec<Option<i64>> = arr[..4].iter().map(|&i| back.int(i)).collect();
        assert_eq!(vals, vec![Some(1), Some(-5), Some(300), Some(-300)]);
        assert!(matches!(back.node(arr[4]).val, Val::Num(x) if x == 1.5));
        assert_eq!(back.str(arr[5]).as_deref(), Some("x"));
        assert!(back.is_undef(arr[6]));
        assert_eq!(back.str(back.deref(arr[7])).as_deref(), Some("s"));
        let b = back.deref(back.get(back.root, "b").unwrap());
        let c = back.deref(back.get(back.root, "c").unwrap());
        assert_eq!(b, c);
        assert_eq!(back.class(b), Some("Bio::Thing"));
        assert_eq!(back.get_str(b, "name").as_deref(), Some("v"));
    }
}
