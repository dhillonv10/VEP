//! GeneSplicer (Pertea et al., TIGR 2001): splice site prediction with
//! maximal dependence decomposition trees and first-order Markov models
//! over a species' training directory. A port of genesplicer.cpp and
//! sites.c (version 1.0) for the GeneSplicer plugin, so the C++ program is
//! not needed: only its training data (e.g. `GeneSplicer/human`).

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

const ACCEPTOR_LEN: usize = 29;
const DONOR_LEN: usize = 16;
const CODING_LEN: usize = 80;

/// An MDD tree node: (leaf file number, consensus base, position,
/// children); a node without consensus (-1) is a leaf.
#[derive(Debug)]
struct Tree {
    val: i32,
    consens: i32,
    poz: usize,
    left: Option<Box<Tree>>,
    right: Option<Box<Tree>>,
}

impl Tree {
    fn parse(s: &str) -> Option<Tree> {
        let b = s.as_bytes();
        let mut i = 0;
        Self::node(b, &mut i)
    }
    fn skip(b: &[u8], i: &mut usize) {
        while *i < b.len() && b[*i] == b' ' {
            *i += 1;
        }
    }
    fn int(b: &[u8], i: &mut usize) -> Option<i32> {
        Self::skip(b, i);
        let s = *i;
        while *i < b.len() && (b[*i] == b'-' || b[*i].is_ascii_digit()) {
            *i += 1;
        }
        std::str::from_utf8(&b[s..*i]).ok()?.parse().ok()
    }
    fn node(b: &[u8], i: &mut usize) -> Option<Tree> {
        Self::skip(b, i);
        if b.get(*i) != Some(&b'(') {
            return None;
        }
        *i += 1;
        let val = Self::int(b, i)?;
        let consens = Self::int(b, i)?;
        let poz = Self::int(b, i)?;
        let _no = Self::int(b, i)?;
        let mut kids = [None, None];
        for (k, tag) in [b'l', b'r'].into_iter().enumerate() {
            Self::skip(b, i);
            if b.get(*i) == Some(&tag) {
                *i += 1;
                if b.get(*i) == Some(&b'(') {
                    kids[k] = Self::node(b, i).map(Box::new);
                }
            }
        }
        Self::skip(b, i);
        if b.get(*i) == Some(&b')') {
            *i += 1;
        }
        let [left, right] = kids;
        Some(Tree { val, consens, poz: poz.max(0) as usize, left, right })
    }
    /// findfile
    fn leaf(&self, s: &[u8]) -> i32 {
        if self.consens == -1 {
            return self.val;
        }
        let next = if s.get(self.poz).map(|&x| x as i32) == Some(self.consens) { &self.left } else { &self.right };
        next.as_ref().map(|t| t.leaf(s)).unwrap_or(self.val)
    }
}

/// Positive and negative tables: [position][base][previous base].
struct Markov {
    pos: Vec<[[f32; 4]; 4]>,
    neg: Vec<[[f32; 4]; 4]>,
}

impl Markov {
    fn load(path: &Path, len: usize) -> Option<Markov> {
        let text = std::fs::read_to_string(path).ok()?;
        let mut it = text.split_ascii_whitespace().map(|w| w.parse::<f32>());
        let mut read = || -> Option<Vec<[[f32; 4]; 4]>> {
            let mut t = vec![[[0f32; 4]; 4]; len];
            for row in t.iter_mut() {
                for k in 0..4 {
                    for cell in row.iter_mut() {
                        cell[k] = it.next()?.ok()?;
                    }
                }
            }
            Some(t)
        };
        let pos = read()?;
        let neg = read()?;
        Some(Markov { pos, neg })
    }
    fn score(&self, s: &[u8]) -> f64 {
        let mut sub = s[0] as usize;
        let mut p = self.pos[0][0][sub] as f64;
        let mut n = self.neg[0][0][sub] as f64;
        for i in 1..s.len().min(self.pos.len()) {
            let j = s[i] as usize;
            p += self.pos[i][j][sub] as f64;
            n += self.neg[i][j][sub] as f64;
            sub = j;
        }
        p - n
    }
}

/// A predicted site, as genesplicer prints it.
#[derive(Clone, Debug)]
pub struct Site {
    pub end5: i64,
    pub end3: i64,
    pub score: String,
    pub confidence: String,
    pub kind: String,
}

/// A loaded training directory.
pub struct GeneSplicer {
    dir: PathBuf,
    acc_high: f64,
    don_high: f64,
    acc_thr: f64,
    don_thr: f64,
    dista: i64,
    distd: i64,
    tacc: Option<Tree>,
    tdon: Option<Tree>,
    tables: Mutex<HashMap<String, Option<Arc<Markov>>>>,
    broken: bool,
}

impl GeneSplicer {
    /// None when the directory has no readable config_file (genesplicer
    /// then exits before writing results).
    pub fn open(dir: &str) -> Option<GeneSplicer> {
        let dir = PathBuf::from(dir);
        let cfg = std::fs::read_to_string(dir.join("config_file")).ok()?;
        let w: Vec<&str> = cfg.split_ascii_whitespace().collect();
        // fscanf %f into a float, then widened
        let f = |i: usize| w.get(i).and_then(|x| x.parse::<f32>().ok()).unwrap_or(0.0) as f64;
        let d = |i: usize| w.get(i).map(|x| crate::perl::num(x) as i64).unwrap_or(0);
        let tree = |name: &str| -> Option<Tree> {
            let t = std::fs::read_to_string(dir.join(name)).ok()?;
            Tree::parse(t.lines().next().unwrap_or(""))
        };
        let (donor_tree, acceptor_tree) = (d(4) != 0, d(5) != 0);
        let tacc = if acceptor_tree { tree("outex") } else { None };
        let tdon = if donor_tree { tree("outin") } else { None };
        Some(GeneSplicer {
            // a tree file that cannot be read stops the program
            broken: (acceptor_tree && tacc.is_none()) || (donor_tree && tdon.is_none()),
            acc_high: f(0),
            don_high: f(1),
            acc_thr: f(2),
            don_thr: f(3),
            dista: d(6),
            distd: d(7),
            tacc,
            tdon,
            dir,
            tables: Mutex::new(HashMap::new()),
        })
    }

    fn table(&self, name: &str, len: usize) -> Option<Arc<Markov>> {
        let mut g = self.tables.lock().unwrap_or_else(|e| e.into_inner());
        g.entry(name.to_string()).or_insert_with(|| Markov::load(&self.dir.join(name), len).map(Arc::new)).clone()
    }

    /// Is_Acceptor / Is_Donor on the 162 bases around a signal: the score,
    /// None when a table is missing (genesplicer exits).
    fn site_score(&self, b: &[u8; 162], acceptor: bool) -> Option<f64> {
        let (s, e, len, tree, file, mar) =
            if acceptor { (56, 84, ACCEPTOR_LEN, &self.tacc, "acc", "acc1.mar") } else { (75, 90, DONOR_LEN, &self.tdon, "don", "don1.mar") };
        let t = &b[s..=e];
        let s1 = self.table(mar, len)?.score(t);
        let score1 = match tree {
            Some(tr) => {
                let s2 = self.table(&format!("{file}{}", tr.leaf(t)), len)?.score(t);
                (s1 + s2) / 2.0
            }
            None => s1,
        };
        let (first, second) = if acceptor { (("score_ex.acc", 82), ("score_in.acc", 0)) } else { (("score_ex.don", 0), ("score_in.don", 82)) };
        let score2 = self.table(first.0, CODING_LEN)?.score(&b[first.1..first.1 + CODING_LEN]);
        let score3 = self.table(second.0, CODING_LEN)?.score(&b[second.1..second.1 + CODING_LEN]);
        Some(score1 + score2 + score3)
    }

    /// genesplicer on one sequence: the sites it prints.
    pub fn predict(&self, seq: &str) -> Vec<Site> {
        if self.broken {
            return vec![];
        }
        let data: Vec<u8> = seq.bytes().map(filter).collect();
        let n = data.len() as i64;
        let code = |c: u8| -> u8 {
            match c {
                b'a' => 0,
                b'c' => 1,
                b'g' => 2,
                b't' => 3,
                _ => 1,
            }
        };
        // (type 1 acceptor / 2 donor / 0 dropped, pos, score, dir)
        let mut sites: Vec<(u8, i64, f64, i8)> = Vec::new();
        let mut i = 80i64;
        while i <= n - 82 {
            let u = i as usize;
            let (c0, c1) = (data[u], data[u + 1]);
            let fwd = |b: &mut [u8; 162]| {
                for (k, x) in b.iter_mut().enumerate() {
                    *x = code(data[u - 80 + k]);
                }
            };
            let rev = |b: &mut [u8; 162]| {
                for (k, x) in b.iter_mut().enumerate() {
                    *x = 3 - code(data[u + 81 - k]);
                }
            };
            for (want, acceptor, dir) in [((b'a', b'g'), true, 1i8), ((b'g', b't'), false, 1), ((b'c', b't'), true, -1), ((b'a', b'c'), false, -1)] {
                if (c0, c1) != want {
                    continue;
                }
                let mut b = [0u8; 162];
                if dir == 1 {
                    fwd(&mut b)
                } else {
                    rev(&mut b)
                }
                let Some(score) = self.site_score(&b, acceptor) else { return vec![] };
                let thr = if acceptor { self.acc_thr } else { self.don_thr };
                if score >= thr {
                    sites.push((if acceptor { 1 } else { 2 }, i + 1, score, dir));
                }
            }
            i += 1;
        }
        // printsites: drop sites outscored by one of their type nearby,
        // looking back, then forward
        let dist = |t: u8| if t == 1 { self.dista } else { self.distd };
        for a in 0..sites.len() {
            let t = sites[a].0;
            if t == 0 {
                continue;
            }
            let mut s = a;
            while s > 0 {
                s -= 1;
                if sites[a].1 - sites[s].1 > dist(t) {
                    break;
                }
                if sites[s].0 == t && sites[s].2 < sites[a].2 {
                    sites[s].0 = 0;
                }
            }
        }
        for a in (0..sites.len()).rev() {
            let t = sites[a].0;
            if t == 0 {
                continue;
            }
            for s in a + 1..sites.len() {
                if sites[s].1 - sites[a].1 > dist(t) {
                    break;
                }
                if sites[s].0 == t && sites[s].2 < sites[a].2 {
                    sites[s].0 = 0;
                }
            }
        }
        sites
            .into_iter()
            .filter(|s| s.0 != 0)
            .map(|(t, pos, score, dir)| {
                let high = if t == 1 { self.acc_high } else { self.don_high };
                let (end5, end3) = if dir == 1 { (pos, pos + 1) } else { (pos + 1, pos) };
                Site {
                    end5,
                    end3,
                    score: crate::perl::sprintf_f(score, 6),
                    confidence: if score >= high { "High" } else { "Medium" }.into(),
                    kind: if t == 1 { "acceptor" } else { "donor" }.into(),
                }
            })
            .collect()
    }
}

/// Filter: IUPAC codes to one base, lower case.
fn filter(c: u8) -> u8 {
    match c.to_ascii_lowercase() {
        x @ (b'a' | b'c' | b'g' | b't') => x,
        b'r' => b'g',
        b'y' | b's' | b'm' | b'b' | b'h' | b'v' => b'c',
        b'w' | b'k' => b't',
        b'd' => b'g',
        _ => b'c',
    }
}

#[cfg(test)]
mod tests {
    /// Compares with the genesplicer program when GENESPLICER_TEST names
    /// a file of "training_dir<TAB>sequence" lines; prints the sites.
    #[test]
    fn against_program() {
        let Ok(f) = std::env::var("GENESPLICER_TEST") else { return };
        for l in std::fs::read_to_string(f).unwrap().lines() {
            let (dir, seq) = l.split_once('\t').unwrap();
            let gs = super::GeneSplicer::open(dir).unwrap();
            println!("SEQ");
            for s in gs.predict(seq) {
                println!("{} {} {} {} {}", s.end5, s.end3, s.score, s.confidence, s.kind);
            }
        }
    }
}
