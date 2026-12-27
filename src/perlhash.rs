//! Perl 5.32 hash iteration order, as VEP runs under PERL_HASH_SEED=0
//! and PERL_PERTURB_KEYS=0 (the deterministic setting the parity suite
//! uses).
//!
//! Several plugins print the keys of a hash in `keys %h` order, and that
//! order is part of their output. This module reproduces it exactly:
//! the SBOX32 hash for keys of up to 24 bytes and STADTX for longer keys,
//! both seeded with zeros, plus Perl's bucket array (8 buckets to start,
//! doubled when a collision pushes the load past 2/3), head-of-chain
//! inserts, the order-reversing bucket split, and the iterator's
//! xor-scrambled bucket walk.

use std::sync::OnceLock;

const SBOX32_MAX_LEN: usize = 24;
/// PL_hash_rand_bits from a zero seed; with perturbation off it never
/// changes, so every iterator uses it as its xhv_rand.
const ITER_RAND: usize = 0xbe49d17f;

fn sbox_state() -> &'static [u32] {
    static S: OnceLock<Vec<u32>> = OnceLock::new();
    S.get_or_init(|| {
        let (mut s0, mut s1, mut s2): (u32, u32, u32) = (0x68736168, 0x786f6273, 0x646f6f67);
        if s0 == 0 {
            s0 = 1;
        }
        if s1 == 0 {
            s1 = 2;
        }
        if s2 == 0 {
            s2 = 4;
        }
        for _ in 0..5 {
            // SBOX32_MIX3
            s0 = s0.rotate_left(16).wrapping_sub(s2);
            s1 = s1.rotate_right(13) ^ s2;
            s2 = s2.rotate_left(17).wrapping_add(s1);
            s0 = s0.rotate_right(2).wrapping_add(s1);
            s1 = s1.rotate_right(17).wrapping_sub(s0);
            s2 = s2.rotate_right(7) ^ s0;
        }
        let xs = |x: &mut u32, y: &mut u32, z: &mut u32| -> u32 {
            let t = *x ^ (*x << 10);
            *x = *y;
            *y = *z;
            *z = (*z ^ (*z >> 26)) ^ (t ^ (t >> 5));
            *z
        };
        let n = 1 + 256 * SBOX32_MAX_LEN;
        let mut st = vec![0u32; n];
        for v in st.iter_mut().skip(1) {
            *v = xs(&mut s0, &mut s1, &mut s2);
        }
        st[0] = xs(&mut s0, &mut s1, &mut s2);
        st
    })
}

fn stadtx_state() -> [u64; 4] {
    fn scramble(mut v: u64, prime: u64) -> u64 {
        v ^= v >> 13;
        v ^= v << 35;
        v ^= v >> 30;
        v = v.wrapping_mul(prime);
        v ^= v >> 19;
        v ^= v << 15;
        v ^= v >> 46;
        v
    }
    let mut s = [0x43f6a8885a308d31u64, 0x3198a2e03707344a, 0x4093822299f31d00, 0x82efa98ec4e6c894];
    for (i, v) in s.iter_mut().enumerate() {
        if *v == 0 {
            *v = [1, 2, 4, 8][i];
        }
    }
    s[0] = scramble(scramble(s[0], 0x801178846e899d17), 0xdd51e5d1c9a5a151);
    s[1] = scramble(scramble(s[1], 0x93a7d6c8c62e4835), 0x803340f36895c2b5);
    s[2] = scramble(scramble(s[2], 0xbea9344eb7565eeb), 0xcd95d1e509b995cd);
    s[3] = scramble(scramble(s[3], 0x9999791977e30c13), 0xaab8b6b05abfc6cd);
    s
}

fn le64(k: &[u8]) -> u64 {
    u64::from_le_bytes(k[..8].try_into().unwrap())
}
fn le32(k: &[u8]) -> u64 {
    u32::from_le_bytes(k[..4].try_into().unwrap()) as u64
}
fn le16(k: &[u8]) -> u64 {
    u16::from_le_bytes(k[..2].try_into().unwrap()) as u64
}

fn stadtx(key: &[u8]) -> u64 {
    const K0: u64 = 0xb89b0f8e1655514f;
    const K1: u64 = 0x8c6f736011bd5127;
    const K2: u64 = 0x8f29bd94edce7b39;
    const K3: u64 = 0x9c1b8e1e9628323f;
    const K2_32: u64 = 0x802910e3;
    const K3_32: u64 = 0x819b13af;
    const K4_32: u64 = 0x91cb27e5;
    const K5_32: u64 = 0xc1a269c1;
    let st = stadtx_state();
    let kl = key.len() as u64;
    let mut v0 = st[0] ^ (kl + 1).wrapping_mul(K0);
    let mut v1 = st[1] ^ (kl + 2).wrapping_mul(K1);
    let mut k = key;
    if key.len() < 32 {
        for _ in 0..(k.len() >> 3) {
            v0 = v0.wrapping_add(le64(k).wrapping_mul(K3));
            v0 = v0.rotate_right(17) ^ v1;
            v1 = v1.rotate_right(53).wrapping_add(v0);
            k = &k[8..];
        }
        let r = k.len() & 7;
        if r == 7 {
            v0 = v0.wrapping_add((k[6] as u64) << 32);
        }
        if r >= 6 {
            v1 = v1.wrapping_add((k[5] as u64) << 48);
        }
        if r >= 5 {
            v0 = v0.wrapping_add((k[4] as u64) << 16);
        }
        if r >= 4 {
            v1 = v1.wrapping_add(le32(k));
        } else {
            if r == 3 {
                v0 = v0.wrapping_add((k[2] as u64) << 48);
            }
            if r >= 2 {
                v1 = v1.wrapping_add(le16(k));
            } else {
                if r == 1 {
                    v0 = v0.wrapping_add(k[0] as u64);
                }
                v1 = v1.rotate_left(32) ^ 0xFF;
            }
        }
        v1 ^= v0;
        v0 = v0.rotate_right(33).wrapping_add(v1);
        v1 = v1.rotate_left(17) ^ v0;
        v0 = v0.rotate_left(43).wrapping_add(v1);
        v1 = v1.rotate_left(31).wrapping_sub(v0);
        v0 = v0.rotate_left(13) ^ v1;
        v1 = v1.wrapping_sub(v0);
        v0 = v0.rotate_left(41).wrapping_add(v1);
        v1 = v1.rotate_left(37) ^ v0;
        v0 = v0.rotate_right(39).wrapping_add(v1);
        v1 = v1.rotate_right(15).wrapping_add(v0);
        v0 = v0.rotate_left(15) ^ v1;
        v1 = v1.rotate_right(5);
        v0 ^ v1
    } else {
        let mut v2 = st[2] ^ (kl + 3).wrapping_mul(K2);
        let mut v3 = st[3] ^ (kl + 4).wrapping_mul(K3);
        loop {
            v0 = v0.wrapping_add(le64(k).wrapping_mul(K2_32));
            v0 = v0.rotate_left(57) ^ v3;
            v1 = v1.wrapping_add(le64(&k[8..]).wrapping_mul(K3_32));
            v1 = v1.rotate_left(63) ^ v2;
            v2 = v2.wrapping_add(le64(&k[16..]).wrapping_mul(K4_32));
            v2 = v2.rotate_right(47).wrapping_add(v0);
            v3 = v3.wrapping_add(le64(&k[24..]).wrapping_mul(K5_32));
            v3 = v3.rotate_right(11).wrapping_sub(v1);
            k = &k[32..];
            if k.len() < 32 {
                break;
            }
        }
        let words = k.len() >> 3;
        // the tail length counts the words consumed below
        let len = k.len() as u64;
        if words >= 3 {
            v0 = v0.wrapping_add(le64(k).wrapping_mul(K2_32));
            k = &k[8..];
            v0 = v0.rotate_left(57) ^ v3;
        }
        if words >= 2 {
            v1 = v1.wrapping_add(le64(k).wrapping_mul(K3_32));
            k = &k[8..];
            v1 = v1.rotate_left(63) ^ v2;
        }
        if words >= 1 {
            v2 = v2.wrapping_add(le64(k).wrapping_mul(K4_32));
            k = &k[8..];
            v2 = v2.rotate_right(47).wrapping_add(v0);
        }
        v3 = v3.rotate_right(11).wrapping_sub(v1);
        v0 ^= (len + 1).wrapping_mul(K3);
        match k.len() & 7 {
            7 | 6 => {
                if k.len() & 7 == 7 {
                    v1 = v1.wrapping_add(k[6] as u64);
                }
                v2 = v2.wrapping_add(le16(&k[4..]));
                v3 = v3.wrapping_add(le32(k));
            }
            5 | 4 => {
                if k.len() & 7 == 5 {
                    v1 = v1.wrapping_add(k[4] as u64);
                }
                v2 = v2.wrapping_add(le32(k));
            }
            3 | 2 => {
                if k.len() & 7 == 3 {
                    v3 = v3.wrapping_add(k[2] as u64);
                }
                v1 = v1.wrapping_add(le16(k));
            }
            r => {
                if r == 1 {
                    v2 = v2.wrapping_add(k[0] as u64);
                }
                v3 = v3.rotate_left(32) ^ 0xFF;
            }
        }
        v1 = v1.wrapping_sub(v2);
        v0 = v0.rotate_right(19);
        v1 = v1.wrapping_sub(v0);
        v1 = v1.rotate_right(53);
        v3 ^= v1;
        v0 = v0.wrapping_sub(v3);
        v3 = v3.rotate_left(43);
        v0 = v0.wrapping_add(v3);
        v0 = v0.rotate_right(3);
        v3 = v3.wrapping_sub(v0);
        v2 = v2.rotate_right(43).wrapping_sub(v3);
        v2 = v2.rotate_left(55) ^ v0;
        v1 = v1.wrapping_sub(v2);
        v3 = v3.rotate_right(7).wrapping_sub(v2);
        v2 = v2.rotate_right(31);
        v3 = v3.wrapping_add(v2);
        v2 = v2.wrapping_sub(v1);
        v3 = v3.rotate_right(39);
        v2 ^= v3;
        v3 = v3.rotate_right(17) ^ v2;
        v1 = v1.wrapping_add(v3);
        v1 = v1.rotate_right(9);
        v2 ^= v1;
        v2 = v2.rotate_left(24);
        v3 ^= v2;
        v3 = v3.rotate_right(59);
        v0 = v0.rotate_right(1).wrapping_sub(v1);
        v0 ^ v1 ^ v2 ^ v3
    }
}

/// PERL_HASH of a key's bytes.
pub fn hash(key: &[u8]) -> u32 {
    if key.len() <= SBOX32_MAX_LEN {
        let st = sbox_state();
        let mut h = st[0];
        for (i, &b) in key.iter().enumerate() {
            h ^= st[1 + 256 * i + b as usize];
        }
        h
    } else {
        stadtx(key) as u32
    }
}

/// A hash with Perl's key order. Values are kept alongside; lookups go
/// through a side index so they stay O(1).
#[derive(Clone, Debug)]
pub struct PHash<V> {
    entries: Vec<Option<(String, V, u32)>>,
    /// bucket -> entry ids, head of the chain first
    buckets: Vec<Vec<usize>>,
    index: std::collections::HashMap<String, usize>,
    keys: usize,
}

impl<V> Default for PHash<V> {
    fn default() -> Self {
        PHash { entries: Vec::new(), buckets: Vec::new(), index: Default::default(), keys: 0 }
    }
}

impl<V> PHash<V> {
    pub fn new() -> Self {
        Self::default()
    }
    /// An empty hash with an allocated bucket array of `n` (a power of two)
    /// buckets: a lexical `my %h` that Perl reuses from an earlier call keeps
    /// the array it grew to then (hv_clear does not shrink it).
    pub fn with_buckets(n: usize) -> Self {
        PHash { buckets: vec![Vec::new(); n.max(8).next_power_of_two()], ..Self::default() }
    }
    /// The size of the bucket array (8 before the first key).
    pub fn bucket_count(&self) -> usize {
        self.buckets.len().max(8)
    }
    pub fn len(&self) -> usize {
        self.keys
    }
    pub fn is_empty(&self) -> bool {
        self.keys == 0
    }
    pub fn contains_key(&self, k: &str) -> bool {
        self.index.contains_key(k)
    }
    pub fn get(&self, k: &str) -> Option<&V> {
        self.index.get(k).and_then(|&i| self.entries[i].as_ref()).map(|e| &e.1)
    }
    pub fn get_mut(&mut self, k: &str) -> Option<&mut V> {
        match self.index.get(k) {
            Some(&i) => self.entries[i].as_mut().map(|e| &mut e.1),
            None => None,
        }
    }
    /// $h{k} = v: replaces the value in place, or adds the key.
    pub fn insert(&mut self, k: &str, v: V) {
        if let Some(x) = self.get_mut(k) {
            *x = v;
            return;
        }
        self.add(k, v);
    }
    /// $h{k} //= default, returning the slot (autovivification).
    pub fn entry_or(&mut self, k: &str, default: impl FnOnce() -> V) -> &mut V {
        if !self.index.contains_key(k) {
            self.add(k, default());
        }
        self.get_mut(k).unwrap()
    }
    fn add(&mut self, k: &str, v: V) {
        if self.buckets.is_empty() {
            self.buckets = vec![Vec::new(); 8];
        }
        let h = hash(k.as_bytes());
        let id = self.entries.len();
        self.entries.push(Some((k.to_string(), v, h)));
        self.index.insert(k.to_string(), id);
        let max = self.buckets.len() - 1;
        let b = &mut self.buckets[h as usize & max];
        let collision = !b.is_empty();
        b.insert(0, id);
        self.keys += 1;
        if collision && self.keys + (self.keys >> 1) > max {
            self.split();
        }
    }
    fn split(&mut self) {
        let old = self.buckets.len();
        let newmax = old * 2 - 1;
        self.buckets.resize(old * 2, Vec::new());
        for i in 0..old {
            let chain = std::mem::take(&mut self.buckets[i]);
            let mut keep = Vec::new();
            for id in chain {
                let h = self.entries[id].as_ref().unwrap().2 as usize;
                let j = h & newmax;
                if j != i {
                    self.buckets[j].insert(0, id);
                } else {
                    keep.push(id);
                }
            }
            self.buckets[i] = keep;
        }
    }
    pub fn remove(&mut self, k: &str) -> Option<V> {
        let id = self.index.remove(k)?;
        let (_, v, h) = self.entries[id].take()?;
        let max = self.buckets.len() - 1;
        self.buckets[h as usize & max].retain(|&x| x != id);
        self.keys -= 1;
        Some(v)
    }
    /// `keys %h` order.
    pub fn keys(&self) -> Vec<&str> {
        self.iter().map(|(k, _)| k).collect()
    }
    /// `each`/`keys` order with values.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &V)> {
        let max = self.buckets.len().saturating_sub(1);
        let n = self.buckets.len();
        (0..n).flat_map(move |r| {
            self.buckets[(r ^ ITER_RAND) & max].iter().map(move |&id| {
                let e = self.entries[id].as_ref().unwrap();
                (e.0.as_str(), &e.1)
            })
        })
    }
    pub fn values(&self) -> impl Iterator<Item = &V> {
        self.iter().map(|(_, v)| v)
    }
    /// %h = () : keys go, the bucket array keeps its size.
    pub fn clear(&mut self) {
        for b in &mut self.buckets {
            b.clear();
        }
        self.entries.clear();
        self.index.clear();
        self.keys = 0;
    }
}

/// `keys %{{ map { $_ => 1 } @list }}` order of a list (later duplicates
/// do not move a key).
pub fn key_order<S: AsRef<str>>(list: &[S]) -> Vec<String> {
    let mut h = PHash::new();
    for k in list {
        h.insert(k.as_ref(), ());
    }
    h.keys().into_iter().map(String::from).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reused_pad_hash() {
        // sub f { my %h; $h{$_}=1 for @_; join(" ", keys %h) } after a call
        // with 20 keys, the array has 32 buckets
        let mut h: PHash<u8> = PHash::with_buckets(32);
        for k in ["8530488", "8532324", "YAL067W-A", "YAL068C", "YAL068W-A", "YAL069W"] {
            h.insert(k, 1);
        }
        assert_eq!(h.keys().join(" "), "YAL068C YAL069W YAL068W-A YAL067W-A 8532324 8530488");
    }
    #[test]
    fn small_set() {
        // PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0 perl -e 'my %h=map{$_=>1} qw(a b c d e f g h); print join(",",keys %h)'
        assert_eq!(key_order(&["a", "b", "c", "d", "e", "f", "g", "h"]).join(","), "c,h,g,a,b,d,e,f");
    }
}
