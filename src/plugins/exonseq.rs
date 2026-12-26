//! NearestExonJB and ProteinSeqs.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("NearestExonJB", nearest_exon_jb), ("ProteinSeqs", protein_seqs)]
}

// --------------------------------------------------------- NearestExonJB

struct NearestExonJb {
    sep: &'static str,
    max_range: f64,
    intronic: bool,
    cache: Mutex<HashMap<String, Option<String>>>,
}

fn nearest_exon_jb(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut conf: HashMap<String, String> = [("max_range", "10000"), ("intronic", "0")].iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
    for p in &params {
        let mut it = p.split('=');
        let (Some(k), Some(v)) = (it.next(), it.next()) else { return Err(format!("ERROR: Failed to parse parameter {p}\n")) };
        conf.insert(k.to_string(), v.to_string());
    }
    let sep = if cfg.s("output_format") == Some("vcf") { "+" } else { "|" };
    Ok(Box::new(NearestExonJb {
        sep,
        max_range: crate::perl::num(&conf["max_range"]),
        intronic: crate::perl::num(&conf["intronic"]) == 1.0,
        cache: Mutex::new(HashMap::new()),
    }))
}

impl Plugin for NearestExonJb {
    fn name(&self) -> &str {
        "NearestExonJB"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h = if self.intronic {
            "Nearest Exon Junction Boundary. Format:".to_string()
        } else {
            "Nearest Exon Junction Boundary (coding sequence variants only). Format:".to_string()
        };
        h.push_str(&["ExonID", "distance", "start/end", "length"].join(self.sep));
        vec![("NearestExonJB".into(), h)]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        let vf = p.vf;
        let key = format!("{}:{}-{}-{}", tr.id, vf.chr, vf.start, vf.end);
        if let Some(r) = self.cache.lock().unwrap().get(&key) {
            return r.clone().map(|v| Out::Fields(vec![("NearestExonJB".into(), V::S(v))])).unwrap_or_else(Out::none);
        }
        // _sorted_exons: by start
        let mut sorted: Vec<&crate::transcript::Exon> = tr.exons.iter().collect();
        sorted.sort_by_key(|e| e.start);
        // _overlapped_exons: sorted VF bounds, frameshift-intron stretch
        let (min, max) = (vf.start.min(vf.end), vf.start.max(vf.end));
        let stretch = if tr.has_frameshift_intron { 12 } else { 0 };
        // Set::IntervalTree->fetch: the exons in the tree's pre-order
        let order = rb_preorder(&tr.exons.iter().map(|e| e.start - 1).collect::<Vec<_>>());
        let mut exons: Vec<&crate::transcript::Exon> =
            order.into_iter().map(|i| &tr.exons[i]).filter(|e| max >= e.start - stretch && min <= e.end + stretch).collect();
        if exons.is_empty() && self.intronic {
            if let Some(n) = &p.a.r.intron_number {
                if p.terms().any(|t| t.contains("intron")) {
                    let num: i64 = n.split('/').next().and_then(|x| x.parse().ok()).unwrap_or(0);
                    let len = sorted.len() as i64;
                    let at = |i: i64| -> Option<&crate::transcript::Exon> {
                        let i = if i < 0 { len + i } else { i };
                        if i < 0 || i >= len {
                            None
                        } else {
                            Some(sorted[i as usize])
                        }
                    };
                    let pick = if tr.strand < 0 { [at(-num), at(-(num + 1))] } else { [at(num - 1), at(num)] };
                    if pick.iter().any(|e| e.is_none()) {
                        return Out::Die("Can't call method \"seq_region_start\" on an undefined value".into());
                    }
                    exons = pick.into_iter().flatten().collect();
                }
            }
        }
        // exon id -> (distance -> type, in insertion order), len
        let mut dists: Vec<(String, Vec<(i64, &'static str)>, i64)> = Vec::new();
        let mut min = self.max_range;
        for e in &exons {
            let sd = (vf.start - e.start).abs();
            let ed = (vf.end - e.end).abs();
            let (d, t) = if sd < ed {
                (sd, "start")
            } else if sd > ed {
                (ed, "end")
            } else {
                (sd, "start_end")
            };
            if min > d as f64 {
                min = d as f64;
            }
            let id = e.id.as_deref().unwrap_or("").to_string();
            let len = e.end - e.start + 1;
            match dists.iter_mut().find(|(x, _, _)| *x == id) {
                Some(entry) => {
                    match entry.1.iter_mut().find(|(x, _)| *x == d) {
                        Some(dt) => dt.1 = t,
                        None => entry.1.push((d, t)),
                    }
                    entry.2 = len;
                }
                None => dists.push((id, vec![(d, t)], len)),
            }
        }
        let s = self.sep;
        let mut res: Vec<String> = Vec::new();
        if exons.len() == 2 && self.intronic {
            for (id, ds, len) in &dists {
                // one distance per exon id unless ids collide (Perl hash order)
                let (d, t) = ds.last().copied().unwrap();
                res.push(format!("{id}{s}{d}{s}{t}{s}{len}"));
            }
        } else {
            for (id, ds, len) in &dists {
                if let Some((d, t)) = ds.iter().find(|(d, _)| *d as f64 == min) {
                    res.push(format!("{id}{s}{d}{s}{t}{s}{len}"));
                }
            }
        }
        let v = if res.is_empty() { None } else { Some(res.join(",")) };
        self.cache.lock().unwrap().insert(key, v.clone());
        v.filter(|x| crate::perl::truthy(Some(x))).map(|v| Out::Fields(vec![("NearestExonJB".into(), V::S(v))])).unwrap_or_else(Out::none)
    }
}

/// Insert `keys` in order into a red-black tree as Set::IntervalTree does
/// (equal keys go right) and return their indices in pre-order, the order
/// its fetch reports overlapping intervals in.
pub(crate) fn rb_preorder(keys: &[i64]) -> Vec<usize> {
    const NIL: usize = usize::MAX;
    struct N {
        key: i64,
        red: bool,
        p: usize,
        l: usize,
        r: usize,
    }
    let mut t: Vec<N> = Vec::with_capacity(keys.len());
    let mut root = NIL;
    fn rot_left(t: &mut [N], root: &mut usize, x: usize) {
        let y = t[x].r;
        t[x].r = t[y].l;
        if t[y].l != NIL {
            let yl = t[y].l;
            t[yl].p = x;
        }
        t[y].p = t[x].p;
        let xp = t[x].p;
        if xp == NIL {
            *root = y;
        } else if t[xp].l == x {
            t[xp].l = y;
        } else {
            t[xp].r = y;
        }
        t[y].l = x;
        t[x].p = y;
    }
    fn rot_right(t: &mut [N], root: &mut usize, x: usize) {
        let y = t[x].l;
        t[x].l = t[y].r;
        if t[y].r != NIL {
            let yr = t[y].r;
            t[yr].p = x;
        }
        t[y].p = t[x].p;
        let xp = t[x].p;
        if xp == NIL {
            *root = y;
        } else if t[xp].r == x {
            t[xp].r = y;
        } else {
            t[xp].l = y;
        }
        t[y].r = x;
        t[x].p = y;
    }
    let red = |t: &[N], i: usize| i != NIL && t[i].red;
    for (z, &key) in keys.iter().enumerate() {
        let (mut y, mut x) = (NIL, root);
        while x != NIL {
            y = x;
            x = if key < t[x].key { t[x].l } else { t[x].r };
        }
        t.push(N { key, red: true, p: y, l: NIL, r: NIL });
        if y == NIL {
            root = z;
        } else if key < t[y].key {
            t[y].l = z;
        } else {
            t[y].r = z;
        }
        let mut z = z;
        while red(&t, t[z].p) {
            let p = t[z].p;
            let g = t[p].p;
            if p == t[g].l {
                let u = t[g].r;
                if red(&t, u) {
                    t[p].red = false;
                    t[u].red = false;
                    t[g].red = true;
                    z = g;
                } else {
                    if z == t[p].r {
                        z = p;
                        rot_left(&mut t, &mut root, z);
                    }
                    let p = t[z].p;
                    let g = t[p].p;
                    t[p].red = false;
                    t[g].red = true;
                    rot_right(&mut t, &mut root, g);
                }
            } else {
                let u = t[g].l;
                if red(&t, u) {
                    t[p].red = false;
                    t[u].red = false;
                    t[g].red = true;
                    z = g;
                } else {
                    if z == t[p].l {
                        z = p;
                        rot_right(&mut t, &mut root, z);
                    }
                    let p = t[z].p;
                    let g = t[p].p;
                    t[p].red = false;
                    t[g].red = true;
                    rot_left(&mut t, &mut root, g);
                }
            }
        }
        t[root].red = false;
    }
    let mut out = Vec::with_capacity(keys.len());
    let mut stack = vec![root];
    while let Some(i) = stack.pop() {
        if i == NIL {
            continue;
        }
        out.push(i);
        stack.push(t[i].r);
        stack.push(t[i].l);
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn interval_tree_order() {
        let f = |k: &[i64]| super::rb_preorder(k).into_iter().map(|i| k[i]).collect::<Vec<_>>();
        assert_eq!(f(&[1, 2, 3, 4, 5, 6, 7]), [2, 1, 4, 3, 6, 5, 7]);
        assert_eq!(f(&[7, 6, 5, 4, 3, 2, 1]), [6, 4, 2, 1, 3, 5, 7]);
        assert_eq!(f(&[3, 1, 4, 7, 5, 2, 6]), [3, 1, 2, 5, 4, 7, 6]);
        assert_eq!(super::rb_preorder(&[5, 5, 5, 3, 5]), [1, 0, 3, 2, 4]);
        assert_eq!(
            f(&[10, 20, 30, 40, 50, 60, 70, 80, 90, 15, 25, 35, 45]),
            [40, 20, 10, 15, 30, 25, 35, 60, 50, 45, 80, 70, 90]
        );
    }
}

// ----------------------------------------------------------- ProteinSeqs

struct ProteinSeqs {
    files: Mutex<(std::io::BufWriter<std::fs::File>, std::io::BufWriter<std::fs::File>, HashSet<String>)>,
}

fn protein_seqs(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if (cfg.on("fork") || cfg.int("fork").is_some()) && !cfg.on("quiet") {
        eprintln!("WARNING: Plugin ProteinSeqs is disabling forking");
    }
    let h = super::params_to_hash(&params).unwrap_or_default();
    let (r, m) = if h.is_empty() {
        let t = |i: usize, d: &str| params.get(i).filter(|x| crate::perl::truthy(Some(x))).cloned().unwrap_or_else(|| d.to_string());
        (t(0, "reference.fa"), t(1, "mutated.fa"))
    } else {
        (h.get("reference").cloned().unwrap_or_default(), h.get("mutated").cloned().unwrap_or_default())
    };
    let open = |f: &str| std::fs::File::create(f).map(std::io::BufWriter::new).map_err(|_| format!("Failed to open {f}"));
    let rf = open(&r)?;
    let mf = open(&m)?;
    Ok(Box::new(ProteinSeqs { files: Mutex::new((rf, mf, HashSet::new())) }))
}

fn fasta(w: &mut impl Write, id: &str, pep: &str) {
    let mut s = String::new();
    for (i, c) in pep.chars().enumerate() {
        s.push(c);
        if (i + 1) % 80 == 0 {
            s.push('\n');
        }
    }
    if s.ends_with('\n') {
        s.pop();
    }
    let _ = writeln!(w, ">{id}\n{s}");
}

impl Plugin for ProteinSeqs {
    fn name(&self) -> &str {
        "ProteinSeqs"
    }
    fn sequential(&self) -> bool {
        true
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let (_, alt) = p.peptides();
        let Some(mut mut_aa) = alt.filter(|a| crate::perl::truthy(Some(a))) else { return Out::none() };
        // `return {} if !defined($tva->hgvs_protein)`; the FASTA header calls it again
        if p.hgvs_protein_call(false).is_none() {
            return Out::none();
        }
        if p.has_term("frameshift_variant") {
            return Out::none();
        }
        let (Some((c, ti)), Some(tr)) = (p.tr, p.transcript()) else { return Out::none() };
        let (Some(s), Some(e)) = crate::of::plugin_hgvs_translation_coords(p.vf, p.a, c, ti, p.oc, p.hgvsp_calls.get() - 1) else { return Out::none() };
        let ref_seq = c.tr_seqs(ti).peptide.clone().unwrap_or_default();
        if !p.has_term("stop_lost") {
            mut_aa = mut_aa.replace('-', "");
        }
        let off = (s - 1).max(0) as usize;
        if off > ref_seq.len() {
            return Out::Die("substr outside of string".into());
        }
        let len = ((e - s + 1).max(0) as usize).min(ref_seq.len() - off);
        let mut_seq = format!("{}{}{}", &ref_seq[..off], mut_aa, &ref_seq[off + len..]);
        let tid = tr.coding.as_ref().and_then(|cd| cd.protein_id.clone()).unwrap_or_default();
        let hgvsp = p.hgvs_protein_call(false).unwrap_or_default();
        let mut g = self.files.lock().unwrap();
        if g.2.insert(tid.clone()) {
            fasta(&mut g.0, &tid, &ref_seq);
        }
        fasta(&mut g.1, &hgvsp, &mut_seq);
        Out::none()
    }
}

impl Drop for ProteinSeqs {
    fn drop(&mut self) {
        if let Ok(mut g) = self.files.lock() {
            let _ = g.0.flush();
            let _ = g.1.flush();
        }
    }
}
