//! A reader for Perl's Storable binary format (as written by `nstore` /
//! `nstore_fd`, the format of VEP's cache files), producing an arena of Perl
//! values so shared and cyclic references survive.
//!
//! Only retrieval is implemented. Both network order (VEP caches) and native
//! little-endian order are understood.

use std::collections::HashMap;

pub type Id = usize;

#[derive(Clone, Debug)]
pub enum Val {
    Undef,
    /// A string scalar (bytes; utf8 flag dropped).
    Str(Vec<u8>),
    Int(i64),
    Num(f64),
    /// A reference to another value.
    Ref(Id),
    Array(Vec<Id>),
    /// Insertion-ordered keys.
    Hash(Vec<(Vec<u8>, Id)>),
    /// Placeholder while a value is being read.
    Pending,
}

#[derive(Clone, Debug)]
pub struct Node {
    pub val: Val,
    /// Package the value is blessed into.
    pub class: Option<String>,
}

#[derive(Debug)]
pub struct Store {
    pub nodes: Vec<Node>,
    pub root: Id,
}

const SX_OBJECT: u8 = 0;
const SX_LSCALAR: u8 = 1;
const SX_ARRAY: u8 = 2;
const SX_HASH: u8 = 3;
const SX_REF: u8 = 4;
const SX_UNDEF: u8 = 5;
const SX_INTEGER: u8 = 6;
const SX_DOUBLE: u8 = 7;
const SX_BYTE: u8 = 8;
const SX_NETINT: u8 = 9;
const SX_SCALAR: u8 = 10;
const SX_TIED_ARRAY: u8 = 11;
const SX_TIED_HASH: u8 = 12;
const SX_TIED_SCALAR: u8 = 13;
const SX_SV_UNDEF: u8 = 14;
const SX_SV_YES: u8 = 15;
const SX_SV_NO: u8 = 16;
const SX_BLESS: u8 = 17;
const SX_IX_BLESS: u8 = 18;
const SX_HOOK: u8 = 19;
const SX_OVERLOAD: u8 = 20;
const SX_TIED_KEY: u8 = 21;
const SX_TIED_IDX: u8 = 22;
const SX_UTF8STR: u8 = 23;
const SX_LUTF8STR: u8 = 24;
const SX_FLAG_HASH: u8 = 25;
const SX_CODE: u8 = 26;
const SX_WEAKREF: u8 = 27;
const SX_WEAKOVERLOAD: u8 = 28;
const SX_VSTRING: u8 = 29;
const SX_LVSTRING: u8 = 30;
const SX_SVUNDEF_ELEM: u8 = 31;
const SX_REGEXP: u8 = 32;
const SX_LOBJECT: u8 = 33;
const SX_BOOLEAN_TRUE: u8 = 34;
const SX_BOOLEAN_FALSE: u8 = 35;

struct Reader<'a> {
    b: &'a [u8],
    p: usize,
    net: bool,
    /// Native integer/pointer sizes from the header (native order only).
    int_size: usize,
    nv_size: usize,
    nodes: Vec<Node>,
    classes: Vec<String>,
}

type R<T> = Result<T, String>;

impl<'a> Reader<'a> {
    fn byte(&mut self) -> R<u8> {
        let v = *self.b.get(self.p).ok_or("Storable: unexpected end of data")?;
        self.p += 1;
        Ok(v)
    }
    fn bytes(&mut self, n: usize) -> R<&'a [u8]> {
        if self.p + n > self.b.len() {
            return Err("Storable: unexpected end of data".into());
        }
        let s = &self.b[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    /// A length or count: 4 bytes, network or native order.
    fn len32(&mut self) -> R<usize> {
        let s = self.bytes(4)?;
        let a = [s[0], s[1], s[2], s[3]];
        let v = if self.net { i32::from_be_bytes(a) } else { i32::from_le_bytes(a) };
        if v < 0 {
            return Err("Storable: negative length".into());
        }
        Ok(v as usize)
    }
    fn netint(&mut self) -> R<i64> {
        let s = self.bytes(4)?;
        Ok(i32::from_be_bytes([s[0], s[1], s[2], s[3]]) as i64)
    }
    fn new_node(&mut self, val: Val) -> Id {
        self.nodes.push(Node { val, class: None });
        self.nodes.len() - 1
    }
    fn set(&mut self, id: Id, val: Val) {
        self.nodes[id].val = val;
    }
    /// A class name for SX_BLESS: a length byte (high bit: 4-byte length).
    fn classname(&mut self) -> R<String> {
        let l = self.byte()?;
        let n = if l & 0x80 != 0 { self.len32()? } else { l as usize };
        Ok(String::from_utf8_lossy(self.bytes(n)?).into_owned())
    }

    fn retrieve(&mut self, class: Option<String>) -> R<Id> {
        let op = self.byte()?;
        let id = match op {
            SX_OBJECT => {
                let s = self.bytes(4)?;
                let tag = u32::from_be_bytes([s[0], s[1], s[2], s[3]]) as usize;
                if tag >= self.nodes.len() {
                    return Err(format!("Storable: bad object tag {tag}"));
                }
                return Ok(tag);
            }
            SX_LOBJECT => return Err("Storable: large objects are not supported".into()),
            SX_BLESS => {
                let c = self.classname()?;
                self.classes.push(c.clone());
                return self.retrieve(Some(c));
            }
            SX_IX_BLESS => {
                let l = self.byte()?;
                let i = if l & 0x80 != 0 { self.len32()? } else { l as usize };
                let c = self.classes.get(i).cloned().ok_or("Storable: bad class index")?;
                return self.retrieve(Some(c));
            }
            SX_REF | SX_WEAKREF | SX_OVERLOAD | SX_WEAKOVERLOAD => {
                let id = self.new_node(Val::Pending);
                self.nodes[id].class = class.clone();
                let target = self.retrieve(None)?;
                self.set(id, Val::Ref(target));
                id
            }
            SX_UNDEF | SX_SV_UNDEF | SX_SVUNDEF_ELEM => self.new_node(Val::Undef),
            SX_SV_YES | SX_BOOLEAN_TRUE => self.new_node(Val::Int(1)),
            SX_SV_NO | SX_BOOLEAN_FALSE => self.new_node(Val::Str(Vec::new())),
            SX_BYTE => {
                let v = self.byte()? as i64 - 128;
                self.new_node(Val::Int(v))
            }
            SX_NETINT => {
                let v = self.netint()?;
                self.new_node(Val::Int(v))
            }
            SX_INTEGER => {
                let s = self.bytes(self.int_size)?;
                let mut a = [0u8; 8];
                a[..s.len()].copy_from_slice(s);
                let v = i64::from_le_bytes(a);
                self.new_node(Val::Int(v))
            }
            SX_DOUBLE => {
                let s = self.bytes(self.nv_size)?;
                let v = if s.len() == 8 { f64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]]) } else { 0.0 };
                self.new_node(Val::Num(v))
            }
            SX_SCALAR | SX_UTF8STR => {
                let n = self.byte()? as usize;
                let s = self.bytes(n)?.to_vec();
                self.new_node(Val::Str(s))
            }
            SX_LSCALAR | SX_LUTF8STR => {
                let n = self.len32()?;
                let s = self.bytes(n)?.to_vec();
                self.new_node(Val::Str(s))
            }
            SX_VSTRING => {
                let n = self.byte()? as usize;
                self.bytes(n)?;
                return self.retrieve(class);
            }
            SX_LVSTRING => {
                let n = self.len32()?;
                self.bytes(n)?;
                return self.retrieve(class);
            }
            SX_ARRAY => {
                let n = self.len32()?;
                let id = self.new_node(Val::Pending);
                self.nodes[id].class = class.clone();
                let mut items = Vec::with_capacity(n);
                for _ in 0..n {
                    items.push(self.retrieve(None)?);
                }
                self.set(id, Val::Array(items));
                id
            }
            SX_HASH => {
                let n = self.len32()?;
                let id = self.new_node(Val::Pending);
                self.nodes[id].class = class.clone();
                let mut items = Vec::with_capacity(n);
                for _ in 0..n {
                    let v = self.retrieve(None)?;
                    let kl = self.len32()?;
                    let k = self.bytes(kl)?.to_vec();
                    items.push((k, v));
                }
                self.set(id, Val::Hash(items));
                id
            }
            SX_FLAG_HASH => {
                let _flags = self.byte()?;
                let n = self.len32()?;
                let id = self.new_node(Val::Pending);
                self.nodes[id].class = class.clone();
                let mut items = Vec::with_capacity(n);
                for _ in 0..n {
                    let v = self.retrieve(None)?;
                    let kflags = self.byte()?;
                    if kflags & 0x02 != 0 {
                        // SHV_K_ISSV: the key is a stored scalar
                        let kid = self.retrieve(None)?;
                        let k = match &self.nodes[kid].val {
                            Val::Str(s) => s.clone(),
                            Val::Int(i) => i.to_string().into_bytes(),
                            _ => Vec::new(),
                        };
                        items.push((k, v));
                    } else {
                        let kl = self.len32()?;
                        let k = self.bytes(kl)?.to_vec();
                        items.push((k, v));
                    }
                }
                self.set(id, Val::Hash(items));
                id
            }
            SX_TIED_ARRAY | SX_TIED_HASH | SX_TIED_SCALAR => {
                let id = self.new_node(Val::Pending);
                let inner = self.retrieve(None)?;
                self.set(id, Val::Ref(inner));
                id
            }
            SX_TIED_KEY | SX_TIED_IDX => {
                let id = self.new_node(Val::Pending);
                let inner = self.retrieve(None)?;
                if op == SX_TIED_KEY {
                    self.retrieve(None)?;
                } else {
                    self.len32()?;
                }
                self.set(id, Val::Ref(inner));
                id
            }
            SX_HOOK => return Err("Storable: STORABLE_freeze hooks are not supported".into()),
            SX_CODE => return Err("Storable: code references are not supported".into()),
            SX_REGEXP => {
                let pl = self.byte()?;
                let pn = if pl & 0x80 != 0 { self.len32()? } else { pl as usize };
                let _ = pn;
                return Err("Storable: regexps are not supported".into());
            }
            o => return Err(format!("Storable: unknown opcode {o}")),
        };
        if let Some(c) = class {
            if self.nodes[id].class.is_none() {
                self.nodes[id].class = Some(c);
            }
        }
        Ok(id)
    }
}

/// Parse a complete Storable image (with the `pst0` file magic, as written to
/// a file, or without it, as from `freeze`).
pub fn parse(b: &[u8]) -> Result<Store, String> {
    let mut p = 0;
    if b.starts_with(b"pst0") {
        p = 4;
    }
    let hdr = *b.get(p).ok_or("Storable: empty")?;
    p += 1;
    let net = hdr & 1 == 1;
    let major = hdr >> 1;
    let mut int_size = 8;
    let mut nv_size = 8;
    if major >= 2 {
        let _minor = *b.get(p).ok_or("Storable: truncated header")?;
        p += 1;
    }
    if !net {
        // byteorder string, then sizeof(int), sizeof(long), sizeof(ptr), sizeof(NV)
        let l = *b.get(p).ok_or("Storable: truncated header")? as usize;
        p += 1;
        let order = &b[p..p + l];
        if order != b"12345678" && order != b"1234" {
            return Err("Storable: only little-endian native images are supported".into());
        }
        p += l;
        let _isz = b[p];
        let lsz = b[p + 1];
        let _psz = b[p + 2];
        int_size = lsz as usize;
        p += 3;
        if major >= 2 {
            nv_size = b[p] as usize;
            p += 1;
        }
    }
    let mut r = Reader { b, p, net, int_size, nv_size, nodes: Vec::new(), classes: Vec::new() };
    let root = r.retrieve(None)?;
    Ok(Store { nodes: r.nodes, root })
}

impl Store {
    pub fn node(&self, id: Id) -> &Node {
        &self.nodes[id]
    }
    /// Follow references.
    pub fn deref(&self, mut id: Id) -> Id {
        let mut n = 0;
        while let Val::Ref(t) = self.nodes[id].val {
            id = t;
            n += 1;
            if n > 64 {
                break;
            }
        }
        id
    }
    /// Class of the referenced value (blessing is on the referent).
    pub fn class(&self, id: Id) -> Option<&str> {
        let t = self.deref(id);
        self.nodes[t].class.as_deref().or(self.nodes[id].class.as_deref())
    }
    pub fn hash(&self, id: Id) -> Option<&[(Vec<u8>, Id)]> {
        match &self.nodes[self.deref(id)].val {
            Val::Hash(h) => Some(h),
            _ => None,
        }
    }
    pub fn array(&self, id: Id) -> Option<&[Id]> {
        match &self.nodes[self.deref(id)].val {
            Val::Array(a) => Some(a),
            _ => None,
        }
    }
    pub fn get(&self, id: Id, key: &str) -> Option<Id> {
        self.hash(id)?.iter().find(|(k, _)| k == key.as_bytes()).map(|(_, v)| *v)
    }
    /// A defined scalar as a string (numbers stringified as Perl does for
    /// integers).
    pub fn str(&self, id: Id) -> Option<String> {
        match &self.nodes[id].val {
            Val::Str(s) => Some(String::from_utf8_lossy(s).into_owned()),
            Val::Int(i) => Some(i.to_string()),
            Val::Num(f) => Some(crate::perl::fmt_num(*f)),
            _ => None,
        }
    }
    pub fn bytes(&self, id: Id) -> Option<&[u8]> {
        match &self.nodes[id].val {
            Val::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn int(&self, id: Id) -> Option<i64> {
        match &self.nodes[id].val {
            Val::Int(i) => Some(*i),
            Val::Num(f) => Some(*f as i64),
            Val::Str(s) => std::str::from_utf8(s).ok().and_then(|s| s.trim().parse::<f64>().ok()).map(|f| f as i64),
            _ => None,
        }
    }
    pub fn is_undef(&self, id: Id) -> bool {
        matches!(self.nodes[id].val, Val::Undef)
    }
    pub fn get_str(&self, id: Id, key: &str) -> Option<String> {
        self.get(id, key).and_then(|v| self.str(v))
    }
    pub fn get_int(&self, id: Id, key: &str) -> Option<i64> {
        self.get(id, key).and_then(|v| self.int(v))
    }
    /// Perl truthiness of a hash member.
    pub fn get_true(&self, id: Id, key: &str) -> bool {
        match self.get(id, key) {
            None => false,
            Some(v) => match &self.nodes[v].val {
                Val::Undef | Val::Pending => false,
                Val::Int(i) => *i != 0,
                Val::Num(f) => *f != 0.0,
                Val::Str(s) => !(s.is_empty() || s == b"0"),
                _ => true,
            },
        }
    }

    /// A readable dump, for debugging (depth-limited, shared values shown once).
    pub fn dump(&self, id: Id, depth: usize, out: &mut String) {
        let mut seen = HashMap::new();
        self.dump_rec(id, 0, depth, &mut seen, out);
    }

    fn dump_rec(&self, id: Id, ind: usize, depth: usize, seen: &mut HashMap<Id, ()>, out: &mut String) {
        let n = &self.nodes[id];
        let cls = n.class.as_ref().map(|c| format!("<{c}> ")).unwrap_or_default();
        match &n.val {
            Val::Undef => out.push_str("undef"),
            Val::Pending => out.push_str("?"),
            Val::Str(s) => {
                let t = String::from_utf8_lossy(s);
                if t.len() > 80 {
                    out.push_str(&format!("{:?}...({} bytes)", &t[..t.char_indices().nth(80).map(|x| x.0).unwrap_or(t.len())], s.len()));
                } else {
                    out.push_str(&format!("{t:?}"));
                }
            }
            Val::Int(i) => out.push_str(&i.to_string()),
            Val::Num(f) => out.push_str(&f.to_string()),
            Val::Ref(t) => {
                out.push_str(&format!("{cls}\\"));
                self.dump_rec(*t, ind, depth, seen, out);
            }
            Val::Array(a) => {
                if seen.insert(id, ()).is_some() {
                    out.push_str(&format!("{cls}[#{id}]"));
                    return;
                }
                if depth == 0 {
                    out.push_str(&format!("{cls}[...{} items]", a.len()));
                    return;
                }
                out.push_str(&format!("{cls}[ #{id}\n"));
                for (i, x) in a.iter().enumerate() {
                    if i >= 6 {
                        out.push_str(&format!("{}... {} more\n", " ".repeat(ind + 2), a.len() - i));
                        break;
                    }
                    out.push_str(&" ".repeat(ind + 2));
                    self.dump_rec(*x, ind + 2, depth - 1, seen, out);
                    out.push('\n');
                }
                out.push_str(&" ".repeat(ind));
                out.push(']');
            }
            Val::Hash(h) => {
                if seen.insert(id, ()).is_some() {
                    out.push_str(&format!("{cls}{{#{id}}}"));
                    return;
                }
                if depth == 0 {
                    out.push_str(&format!("{cls}{{...{} keys}}", h.len()));
                    return;
                }
                out.push_str(&format!("{cls}{{ #{id}\n"));
                let mut keys: Vec<&(Vec<u8>, Id)> = h.iter().collect();
                keys.sort_by(|a, b| a.0.cmp(&b.0));
                for (k, v) in keys {
                    out.push_str(&format!("{}{} => ", " ".repeat(ind + 2), String::from_utf8_lossy(k)));
                    self.dump_rec(*v, ind + 2, depth - 1, seen, out);
                    out.push('\n');
                }
                out.push_str(&" ".repeat(ind));
                out.push('}');
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nstore_hash() {
        // perl -MStorable=nfreeze -e 'print nfreeze({a=>[1,"xy",undef], b=>\-3})'
        let b: Vec<u8> = vec![
            0x05, 0x0a, 0x03, 0, 0, 0, 2, // hash of 2
            0x04, 0x02, 0, 0, 0, 3, 0x08, 0x81, 0x0a, 2, b'x', b'y', 0x05, 0, 0, 0, 1, b'a', // a => [1,"xy",undef]
            0x04, 0x08, 125, 0, 0, 0, 1, b'b', // b => \-3
        ];
        let s = parse(&b).unwrap();
        let a = s.get(s.root, "a").unwrap();
        let arr = s.array(a).unwrap();
        assert_eq!(s.int(arr[0]), Some(1));
        assert_eq!(s.str(arr[1]).as_deref(), Some("xy"));
        assert!(s.is_undef(arr[2]));
        let bb = s.get(s.root, "b").unwrap();
        assert_eq!(s.int(s.deref(bb)), Some(-3));
    }
}
