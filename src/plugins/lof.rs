//! LoF (LOFTEE): loss-of-function filtering of stop-gained, frameshift and
//! essential splice variants, with LOFTEE's splice models (MaxEntScan
//! scores, splice regulatory element counts, the de novo donor SVM), GERP
//! distances from a bigWig, PhyloCSF exon scores from SQLite and the
//! ancestral allele from a FASTA (read natively: no samtools).

use super::splice::MaxEnt;
use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use crate::perl::{fmt_num, num, truthy};
use crate::transcript::Transcript;
use std::collections::{HashMap, HashSet};
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("LoF", lof)]
}

const STOPS: [&str; 3] = ["TAG", "TAA", "TGA"];

/// Perl substr($s, $off[, $len]) (None where Perl gives undef).
fn ss(s: &str, off: i64, len: Option<i64>) -> Option<&str> {
    let n = s.len() as i64;
    let mut p1 = if off < 0 && n > 0 { off + n } else { off };
    if p1 > n {
        return None;
    }
    let mut p2 = match len {
        None => n,
        Some(l) if l < 0 => n + l,
        Some(l) if p1 < 0 => p1 + l,
        Some(l) => (p1 + l).min(n),
    };
    if p2 < 0 {
        if p1 < 0 {
            return None;
        }
        p2 = 0;
    } else if p1 < 0 {
        p1 = 0;
    }
    let p2 = p2.max(p1).min(n);
    Some(&s[p1 as usize..p2 as usize])
}

fn sst(s: &str, off: i64, len: Option<i64>) -> String {
    ss(s, off, len).unwrap_or("").to_string()
}

/// $array[$i], negative indices counting from the end
fn at<T>(v: &[T], i: i64) -> Option<&T> {
    let i = if i < 0 { v.len() as i64 + i } else { i };
    if i < 0 {
        None
    } else {
        v.get(i as usize)
    }
}

/// VariationEffect::overlap
fn overlap(s1: i64, e1: i64, s2: i64, e2: i64) -> bool {
    e1 >= s2 && s1 <= e2
}

/// A Perl scalar as LOFTEE pushes it into the info list.
#[derive(Clone, Debug)]
enum Pv {
    I(i64),
    F(f64),
    S(String),
    U,
}

impl Pv {
    fn text(&self) -> String {
        match self {
            Pv::I(i) => i.to_string(),
            Pv::F(f) => fmt_num(*f),
            Pv::S(s) => s.clone(),
            Pv::U => String::new(),
        }
    }
    fn num(&self) -> f64 {
        match self {
            Pv::I(i) => *i as f64,
            Pv::F(f) => *f,
            Pv::S(s) => num(s),
            Pv::U => 0.0,
        }
    }
    fn defined(&self) -> bool {
        !matches!(self, Pv::U)
    }
}

type Feats = Vec<(String, Pv)>;

fn feat<'a>(f: &'a Feats, k: &str) -> Option<&'a Pv> {
    f.iter().find(|(x, _)| x == k).map(|(_, v)| v)
}

/// File::Spec catdir/catfile (canonpath)
fn catpath(a: &str, b: &str) -> String {
    let j = if a.is_empty() { b.to_string() } else { format!("{a}/{b}") };
    let mut out = String::new();
    for (i, part) in j.split('/').enumerate() {
        if part.is_empty() && i > 0 || part == "." && i > 0 {
            continue;
        }
        if i > 0 && !out.ends_with('/') {
            out.push('/');
        }
        out.push_str(part);
    }
    if out.is_empty() && j.starts_with('/') {
        out.push('/');
    }
    out
}

fn open_err(path: &str, e: &std::io::Error) -> String {
    format!("Can't open {path}: {}\n", crate::perl::errno_text(e))
}

fn read_lines(path: &str) -> Result<Vec<String>, String> {
    let t = std::fs::read_to_string(path).map_err(|e| open_err(path, &e))?;
    Ok(t.lines().map(String::from).collect())
}

struct Motifs {
    sets: HashMap<&'static str, HashSet<String>>,
}

fn motifs(dir: &str) -> Result<Motifs, String> {
    let mut sets = HashMap::new();
    for m in ["ese", "ess", "ise", "iss"] {
        let f = catpath(dir, &format!("{m}.txt"));
        sets.insert(m, read_lines(&f)?.into_iter().collect());
    }
    Ok(Motifs { sets })
}

/// scan_seq: hexamer, heptamer and octamer hits of one motif class
fn scan_seq(m: &Motifs, seq: &str, kind: &str) -> i64 {
    let set = &m.sets[kind];
    let n = seq.len() as i64;
    let mut hits = 0;
    for i in 0..n {
        let k6 = sst(seq, i, Some(6));
        if k6.len() == 6 && set.contains(&k6) {
            hits += 1;
        }
        let k7 = sst(seq, i, Some(7));
        if k7.len() == 6 {
            break;
        }
        if k7.len() == 7 && set.contains(&k7) {
            hits += 1;
        }
        let k8 = sst(seq, i, Some(8));
        if k8.len() == 8 && set.contains(&k8) {
            hits += 1;
        }
    }
    hits
}

struct Svm {
    header: Vec<String>,
    rows: Vec<Vec<f64>>,
    center: HashMap<String, f64>,
    scale: HashMap<String, f64>,
    misc: HashMap<String, f64>,
}

fn read_kv(path: &str, tab: bool) -> Result<Vec<(String, String)>, String> {
    Ok(read_lines(path)?
        .into_iter()
        .map(|l| {
            let mut it: Vec<&str> = if tab { l.split('\t').collect() } else { l.split_whitespace().collect() };
            it.resize(2, "");
            (it[0].to_string(), it[1].to_string())
        })
        .collect())
}

fn svm_info(dir: &str) -> Result<Svm, String> {
    let lines = read_lines(&catpath(dir, "sv.txt"))?;
    let mut it = lines.iter();
    let header = it.next().map(|l| l.split_whitespace().map(String::from).collect()).unwrap_or_default();
    let rows = it.map(|l| l.split_whitespace().map(num).collect()).collect();
    let h = |f: &str| -> Result<HashMap<String, f64>, String> {
        Ok(read_kv(&catpath(dir, f), true)?.into_iter().map(|(k, v)| (k, num(&v))).collect())
    };
    Ok(Svm { header, rows, center: h("center.txt")?, scale: h("scale.txt")?, misc: h("misc.txt")? })
}

impl Svm {
    /// svm(..., "radial") then svm_logreg
    fn prob(&self, f: &[(&str, f64)]) -> f64 {
        let nc = self.header.len();
        let names = &self.header[..nc.saturating_sub(1)];
        let get = |m: &HashMap<String, f64>, k: &str| m.get(k).copied().unwrap_or(0.0);
        let scaled: Vec<f64> = names
            .iter()
            .map(|n| {
                let v = f.iter().find(|(k, _)| k == n).map(|x| x.1).unwrap_or(0.0);
                (v - get(&self.center, n)) / get(&self.scale, n)
            })
            .collect();
        let gamma = get(&self.misc, "gamma");
        let mut margin = 0.0;
        for row in &self.rows {
            let alpha = row.last().copied().unwrap_or(0.0);
            let mut k = 0.0;
            for (i, s) in scaled.iter().enumerate() {
                let d = s - row.get(i).copied().unwrap_or(0.0);
                k += d * d;
            }
            margin += alpha * (-gamma * k).exp();
        }
        margin -= get(&self.misc, "rho");
        let logit = get(&self.misc, "probA") * margin + get(&self.misc, "probB");
        1.0 / (1.0 + (-logit).exp())
    }
}

fn logreg(f: &Feats, model: &[(String, f64)]) -> f64 {
    let mut logit = 0.0;
    for (k, c) in model {
        let x = if k == "(Intercept)" { 1.0 } else { feat(f, k).map(|v| v.num()).unwrap_or(0.0) };
        logit += c * x;
    }
    1.0 / (1.0 + (-logit).exp())
}

struct Lof {
    min_intron_size: f64,
    fast_length: bool,
    human_ancestor_fa: Option<String>,
    check_complete_cds: bool,
    gerp_end_trunc_cutoff: f64,
    use_gerp_end_trunc: bool,
    filter_position: f64,
    get_splice_features: bool,
    weak_donor_cutoff: f64,
    donor_motifs: Motifs,
    acceptor_motifs: Motifs,
    me: MaxEnt,
    run_splice_predictions: bool,
    donor_disruption_mes_cutoff: f64,
    acceptor_disruption_mes_cutoff: f64,
    donor_disruption_cutoff: f64,
    acceptor_disruption_cutoff: f64,
    donor_model: Vec<(String, f64)>,
    acceptor_model: Vec<(String, f64)>,
    max_scan_distance: i64,
    donor_rescue_cutoff: f64,
    acceptor_rescue_cutoff: f64,
    exonic_denovo_only: bool,
    max_denovo_donor_distance: f64,
    denovo_donor_cutoff: f64,
    sre_flanksize: i64,
    donor_svm: Svm,
    /// conservation_file is not 'false' (exact case, as the splice model checks it)
    conservation_set: bool,
    /// lc(conservation_file) ne 'false'
    conservation_on: bool,
    conservation: Option<Mutex<rusqlite::Connection>>,
    gerp_bigwig: String,
    apply_all: bool,
    debug: bool,
    donor_cache: Mutex<HashMap<String, f64>>,
    acceptor_cache: Mutex<HashMap<String, f64>>,
    ancestor: Mutex<Option<(String, crate::fasta::Genome)>>,
    nagnag: Mutex<std::collections::VecDeque<((usize, i64, i64), String)>>,
    bigwig: Mutex<Option<(String, crate::bigwig::BigWig)>>,
}

fn lof(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut p: HashMap<String, String> = HashMap::new();
    for prm in &params {
        let parts: Vec<&str> = crate::perl::split_drop_trailing(prm, ':');
        if parts.len() == 2 {
            p.insert(parts[0].to_string(), parts[1].to_string());
        }
    }
    let s = |k: &str, d: &str| p.get(k).cloned().unwrap_or_else(|| d.to_string());
    let n = |k: &str, d: f64| p.get(k).map(|v| num(v)).unwrap_or(d);
    let t = |k: &str, d: bool| p.get(k).map(|v| truthy(Some(v))).unwrap_or(d);
    let lp = s("loftee_path", "/vep/loftee/");
    let donor_motifs = motifs(&catpath(&lp, "splice_data/donor_motifs"))?;
    let acceptor_motifs = motifs(&catpath(&lp, "splice_data/acceptor_motifs"))?;
    let med = catpath(&lp, "maxEntScan");
    let sm = catpath(&lp, "maxEntScan/splicemodels/");
    for k in 1..=9 {
        if std::fs::File::open(catpath(&sm, &format!("me2x3acc{k}"))).is_err() {
            return Err(format!("Can't open me2x3acc{k}!\n"));
        }
    }
    for f in [catpath(&lp, "maxEntScan/me2x5"), catpath(&lp, "maxEntScan/splicemodels/splice5sequences")] {
        if std::fs::File::open(&f).is_err() {
            return Err(format!("Can't open {f}!\n"));
        }
    }
    let me = MaxEnt::load(&med)?;
    let model = |f: &str| -> Result<Vec<(String, f64)>, String> {
        let mut seen = HashSet::new();
        let mut out: Vec<(String, f64)> = Vec::new();
        for (k, v) in read_kv(&catpath(&lp, f), false)? {
            if seen.insert(k.clone()) {
                out.push((k, num(&v)));
            } else if let Some(e) = out.iter_mut().find(|e| e.0 == k) {
                e.1 = num(&v);
            }
        }
        Ok(out)
    };
    let donor_model = model("splice_data/donor_model.txt")?;
    let acceptor_model = model("splice_data/acceptor_model.txt")?;
    let donor_svm = svm_info(&catpath(&lp, "splice_data/de_novo_donor_SVM"))?;
    let cf = s("conservation_file", "false");
    let mut conservation = None;
    if cf != "false" {
        if cf == "mysql" {
            return Err(format!(
                "Cannot connect to mysql using DBI:mysql:mysql_read_default_group=loftee;mysql_read_default_file=~/.my.cnf\n"
            ));
        }
        let c = rusqlite::Connection::open(&cf).map_err(|_| format!("Cannot connect to {cf}\n"))?;
        conservation = Some(Mutex::new(c));
    }
    let gerp_bigwig = p.get("gerp_bigwig").cloned().unwrap_or_else(|| format!("{lp}gerp_conservation_scores.homo_sapiens.GRCh38.bw"));
    let haf = s("human_ancestor_fa", "false");
    let debug = p.get("debug").is_some_and(|v| truthy(Some(v)));
    if debug {
        println!("Read LOFTEE parameters");
        let mut keys: Vec<_> = p.iter().collect();
        keys.sort();
        for (k, v) in keys {
            println!("{k} : {v}");
        }
    }
    Ok(Box::new(Lof {
        min_intron_size: n("min_intron_size", 15.0),
        fast_length: s("fast_length_calculation", "fast") == "fast",
        human_ancestor_fa: (haf.to_lowercase() != "false").then_some(haf),
        check_complete_cds: s("check_complete_cds", "false").to_lowercase() == "true",
        gerp_end_trunc_cutoff: n("gerp_end_trunc_cutoff", -58.0),
        use_gerp_end_trunc: t("use_gerp_end_trunc", true),
        filter_position: n("filter_position", 0.05),
        get_splice_features: t("get_splice_features", true),
        weak_donor_cutoff: n("weak_donor_cutoff", -4.0),
        donor_motifs,
        acceptor_motifs,
        me,
        run_splice_predictions: t("run_splice_predictions", false),
        donor_disruption_mes_cutoff: n("donor_disruption_mes_cutoff", 6.0),
        acceptor_disruption_mes_cutoff: n("acceptor_disruption_mes_cutoff", 7.0),
        donor_disruption_cutoff: n("donor_disruption_cutoff", 0.98),
        acceptor_disruption_cutoff: n("acceptor_disruption_cutoff", 0.99),
        donor_model,
        acceptor_model,
        max_scan_distance: n("max_scan_distance", 15.0) as i64,
        donor_rescue_cutoff: n("donor_rescue_cutoff", 8.5),
        acceptor_rescue_cutoff: n("acceptor_rescue_cutoff", 8.5),
        exonic_denovo_only: t("exonic_denovo_only", true),
        max_denovo_donor_distance: n("max_denovo_donor_distance", 200.0),
        denovo_donor_cutoff: n("denovo_donor_cutoff", 0.995),
        sre_flanksize: n("sre_flanksize", 100.0) as i64,
        donor_svm,
        conservation_set: cf != "false",
        conservation_on: cf.to_lowercase() != "false",
        conservation,
        gerp_bigwig,
        apply_all: s("apply_all", "false") != "false" && truthy(p.get("apply_all").map(|s| s.as_str())),
        debug,
        donor_cache: Mutex::new(HashMap::new()),
        acceptor_cache: Mutex::new(HashMap::new()),
        ancestor: Mutex::new(None),
        nagnag: Mutex::new(std::collections::VecDeque::new()),
        bigwig: Mutex::new(None),
    }))
}

/// The transcript variation as LOFTEE reads it.
struct Tv<'a> {
    tr: &'a Transcript,
    chrom: &'a [u8],
    chr: &'a str,
    strand: i64,
    /// feature_Slice of the variation feature
    ss: i64,
    se: i64,
    exon_number: Option<&'a str>,
    intron_number: Option<&'a str>,
}

/// "n/N" → (n, N) as Perl numbers
fn num_pair(s: &str) -> (i64, i64) {
    let mut it = s.split('/');
    let a = num(it.next().unwrap_or("")) as i64;
    let b = num(it.next().unwrap_or("")) as i64;
    (a, b)
}

impl<'a> Tv<'a> {
    fn crs(&self) -> i64 {
        self.tr.coding.as_ref().map(|c| c.region_start).unwrap_or(0)
    }
    fn cre(&self) -> i64 {
        self.tr.coding.as_ref().map(|c| c.region_end).unwrap_or(0)
    }

    /// Forward-strand genomic sequence (FastaSequence's Slice::seq: Ns off
    /// the ends of the sequence, Ns everywhere without a FASTA)
    fn genomic(&self, s: i64, e: i64) -> String {
        if s > e {
            return String::new();
        }
        let n = self.chrom.len() as i64;
        if n == 0 {
            return "N".repeat((e - s + 1) as usize);
        }
        let mut pre = String::new();
        let mut post = String::new();
        let mut s = s;
        let mut e = e;
        if s < 1 {
            pre = "N".repeat((1 - s) as usize);
            s = 1;
        }
        if s > n {
            return "N".into();
        }
        if e > n {
            post = "N".repeat((e - n) as usize);
            e = n;
        }
        format!("{pre}{}{post}", crate::fasta::subseq(self.chrom, s, e).to_uppercase())
    }

    /// $slice->{strand} = 1; uc($slice->expand($left, $right)->seq())
    fn expand(&self, left: i64, right: i64) -> Result<String, String> {
        let (ns, ne) = (self.ss - left, self.se + right);
        if ns > ne {
            return Err("THROW:Slice start cannot be greater than slice end".into());
        }
        if ns == ne + 1 {
            return Ok(String::new());
        }
        Ok(self.genomic(ns, ne))
    }

    /// Feature::seq on the transcript's strand
    fn feature_seq(&self, s: i64, e: i64) -> String {
        let g = self.genomic(s, e);
        if self.strand < 0 {
            crate::seq::revcomp(&g)
        } else {
            g
        }
    }
}

fn rc(s: &str) -> String {
    crate::seq::revcomp(s)
}

/// mutate_seq
fn mutate_seq(wt: &str, allele: &str, strand: i64, up_flank: i64) -> (String, i64) {
    let mut it = allele.split('/');
    let r = it.next().unwrap_or("");
    let a = it.next().unwrap_or("");
    let start = if up_flank > 0 { up_flank } else { 0 };
    if r == "-" {
        let alt = if strand == -1 { rc(a) } else { a.to_string() };
        let delta = alt.len() as i64;
        let alt = sst(&alt, if up_flank < 0 { -up_flank } else { 0 }, None);
        (format!("{}{}{}", sst(wt, 0, Some(start)), alt, sst(wt, start, None)), delta)
    } else if a == "-" {
        (format!("{}{}", sst(wt, 0, Some(start)), sst(wt, up_flank + r.len() as i64, None)), -(r.len() as i64))
    } else {
        let alt = if strand == -1 { rc(a) } else { a.to_string() };
        (format!("{}{}{}", sst(wt, 0, Some(start)), alt, sst(wt, start + 1, None)), 0)
    }
}

fn junctions_for_intron(i: &crate::transcript::Intron, tv: &Tv) -> (i64, i64, i64) {
    let (fs, fe, ts, te) = if tv.strand > 0 {
        (i.start - 3, i.start + 5, i.end - 19, i.end + 3)
    } else {
        (i.end - 5, i.end + 3, i.start - 3, i.start + 19)
    };
    if overlap(tv.ss, tv.se, fs, fe) {
        return (5, fs, fe);
    }
    if overlap(tv.ss, tv.se, ts, te) {
        return (3, ts, te);
    }
    (0, 0, 0)
}

fn junctions_for_exon(e: &crate::transcript::Exon, tv: &Tv, num: i64, total: i64) -> (i64, i64, i64) {
    let (fs, fe, ts, te) = if tv.strand > 0 {
        (e.end - 2, e.end + 6, e.start - 20, e.start + 2)
    } else {
        (e.start - 6, e.start + 2, e.end - 2, e.end + 20)
    };
    if overlap(tv.ss, tv.se, fs, fe) && num < total {
        return (5, fs, fe);
    }
    if overlap(tv.ss, tv.se, ts, te) && num > 1 {
        return (3, ts, te);
    }
    (0, 0, 0)
}

/// check_extended_splice_junctions_for_all_introns: (intron index, ss, start, end)
fn junctions_all_introns(tv: &Tv) -> Option<(i64, i64, i64, i64)> {
    for (i, intron) in tv.tr.introns.iter().enumerate() {
        let (ss, s, e) = junctions_for_intron(intron, tv);
        if ss != 0 {
            return Some((i as i64, ss, s, e));
        }
    }
    None
}

/// check_if_extended_splice_variant: (intron index, ss, start, end)
fn extended_splice_variant(tv: &Tv) -> Result<(i64, i64, i64, i64), String> {
    let introns = &tv.tr.introns;
    if let Some(inum) = tv.intron_number {
        let (n, _) = num_pair(inum);
        let Some(intron) = at(introns, n - 1) else { return Err("Can't call method \"start\" on an undefined value".into()) };
        let (ss, s, e) = junctions_for_intron(intron, tv);
        Ok((n - 1, ss, s, e))
    } else if let Some(enm) = tv.exon_number {
        let (n, total) = num_pair(enm);
        let Some(exon) = at(&tv.tr.exons, n - 1) else { return Err("Can't call method \"end\" on an undefined value".into()) };
        let (ss, s, e) = junctions_for_exon(exon, tv, n, total);
        let idx = if ss == 5 { n - 1 } else { n - 2 };
        Ok((idx, ss, s, e))
    } else {
        Ok(junctions_all_introns(tv).unwrap_or((0, 0, 0, 0)))
    }
}

/// get_cds_dist_to_exon
fn cds_dist_to_exon(tv: &Tv, exon_idx: i64) -> i64 {
    let cds_start = if tv.strand == 1 { tv.crs() } else { tv.cre() };
    let mut d = 0;
    for i in 0..exon_idx {
        let Some(ex) = at(&tv.tr.exons, i) else { continue };
        if tv.strand == 1 {
            if cds_start > ex.end {
                continue;
            } else if cds_start > ex.start {
                d += ex.end - cds_start + 1;
            } else {
                d += ex.end - ex.start + 1;
            }
        } else if tv.strand == -1 {
            if cds_start < ex.start {
                continue;
            } else if cds_start < ex.end {
                d += cds_start - ex.start + 1;
            } else {
                d += ex.end - ex.start + 1;
            }
        }
    }
    d
}

struct SpliceInfo {
    donor: bool,
    intron_idx: i64,
    exon_idx: i64,
    #[allow(dead_code)]
    ref_mes: f64,
}

impl SpliceInfo {
    fn kind(&self) -> &'static str {
        if self.donor {
            "DONOR"
        } else {
            "ACCEPTOR"
        }
    }
}

enum Splice {
    /// (0, undef, undef)
    None,
    /// (0, {ERROR => ...}, 1)
    Inconsistent(Feats),
    Info { disrupting: bool, feats: Option<Feats>, info: SpliceInfo },
}

impl Lof {
    fn mes_donor(&self, s: &str) -> Result<f64, String> {
        if let Some(v) = self.donor_cache.lock().unwrap().get(s) {
            return Ok(*v);
        }
        let v = self.me.score5(s)?;
        self.donor_cache.lock().unwrap().insert(s.to_string(), v);
        Ok(v)
    }
    fn mes_acceptor(&self, s: &str) -> Result<f64, String> {
        if let Some(v) = self.acceptor_cache.lock().unwrap().get(s) {
            return Ok(*v);
        }
        let v = self.me.score3(s)?;
        self.acceptor_cache.lock().unwrap().insert(s.to_string(), v);
        Ok(v)
    }
    fn mes(&self, donor: bool, s: &str) -> Result<f64, String> {
        if donor {
            self.mes_donor(s)
        } else {
            self.mes_acceptor(s)
        }
    }

    /// get_interval_gerp
    fn interval_gerp(&self, chrom: &str, a: i64, b: i64, file: Option<&str>) -> Result<f64, String> {
        let Some(file) = file.filter(|f| !f.is_empty() && *f != "0") else { return Err("-bigwig argument required".into()) };
        if !std::path::Path::new(file).exists() {
            return Err(format!("{file} does not exist"));
        }
        // VEP opens the file for every interval; the handle is kept here
        let mut guard = self.bigwig.lock().unwrap();
        if guard.as_ref().is_none_or(|(f, _)| f != file) {
            let bw = crate::bigwig::BigWig::open(std::path::Path::new(file)).map_err(|_| format!("{file} open: "))?;
            *guard = Some((file.to_string(), bw));
        }
        let bw = &mut guard.as_mut().unwrap().1;
        let Some(size) = bw.chrom_size(chrom) else { return Ok(0.0) };
        let size = size as i64;
        let mut s = if a == 0 { 1 } else { a };
        let mut e = if b == 0 { size } else { b };
        if s < 1 {
            s = 1;
        }
        if e > size {
            e = size;
        }
        if s == 0 || e == 0 {
            return Ok(0.0);
        }
        if e < s {
            std::mem::swap(&mut s, &mut e);
        }
        let len = (e - s + 1) as f64;
        let Some(el) = bw.summary(chrom, (s - 1).max(0) as u32, e as u32)? else { return Ok(0.0) };
        if el.valid_count == 0 {
            return Ok(0.0);
        }
        Ok(len * (el.sum_data / el.valid_count as f64))
    }

    /// get_effect_on_splice
    fn effect_on_splice(&self, tv: &Tv, allele: &str, splice_lof: bool) -> Result<Splice, String> {
        let (intron_idx, ss_kind, lb, rb) = extended_splice_variant(tv)?;
        if ss_kind == 0 {
            return Ok(Splice::None);
        }
        let strand = tv.strand;
        let mut left = tv.ss - lb;
        let mut right = rb - tv.se;
        let mut wt = tv.expand(left, right)?;
        if strand == -1 {
            wt = rc(&wt);
        }
        let donor = ss_kind == 5;
        let ss_length = if donor { 9 } else { 23 };
        if wt.len() != ss_length || wt.contains('N') {
            return Ok(Splice::None);
        }
        let ref_mes = self.mes(donor, &wt)?;
        let info = SpliceInfo { donor, intron_idx, exon_idx: if donor { intron_idx } else { intron_idx + 1 }, ref_mes };
        let kind = info.kind();
        let Some(intron) = at(&tv.tr.introns, intron_idx) else { return Err("Can't call method \"start\" on an undefined value".into()) };
        let exon = at(&tv.tr.exons, info.exon_idx);
        if allele.contains('-') && splice_lof {
            return Ok(Splice::Info { disrupting: true, feats: None, info });
        }
        let up = if strand == -1 { right } else { left };
        let (mut var, nt_delta) = mutate_seq(&wt, allele, strand, up);
        if nt_delta < 0 {
            let r = allele.split('/').next().unwrap_or("");
            if tv.se - tv.ss + 1 != r.len() as i64 {
                return Ok(Splice::Inconsistent(vec![(
                    "ERROR".into(),
                    Pv::S("VariationFeature slice inconsistent with allele (try splitting multi-allelic sites?)".into()),
                )]));
            }
        }
        let delta = var.len() as i64 - wt.len() as i64;
        let exonic_tv = tv.exon_number.is_some();
        let intronic_tv = tv.intron_number.is_some();
        if delta < 0 {
            let adj_left = if strand == 1 { (exonic_tv && donor) || (intronic_tv && !donor) } else { (intronic_tv && donor) || (exonic_tv && !donor) };
            if strand == 1 || strand == -1 {
                if adj_left {
                    left = left - if left < 0 { left } else { 0 } - delta;
                } else {
                    right = right - if right < 0 { right } else { 0 } - delta;
                }
            }
            let mut input = tv.expand(left, right)?;
            let mut upf = left;
            if strand == -1 {
                input = rc(&input);
                upf = right;
            }
            var = mutate_seq(&input, allele, strand, upf).0;
        } else if delta > 0 {
            let exonic = exonic_tv || !intronic_tv;
            if (exonic && donor) || (!exonic && !donor) {
                var = sst(&var, delta, None);
                if strand == 1 {
                    left -= delta;
                } else {
                    right -= delta;
                }
            } else {
                var = sst(&var, 0, Some(var.len() as i64 - delta));
                if strand == 1 {
                    right -= delta;
                } else {
                    left -= delta;
                }
            }
        }
        if var.len() != ss_length || var.contains('N') {
            return Ok(Splice::None);
        }
        let mut bp_dist = Pv::S("NA".into());
        if !donor {
            bp_dist = Pv::I(60);
            let flank = self.upstream_acceptor_flank(tv, left, right, 43, allele)?;
            static BP: std::sync::OnceLock<regex::Regex> = std::sync::OnceLock::new();
            let re = BP.get_or_init(|| regex::Regex::new("[CT]T[AGCT]A[CT]").unwrap());
            for m in re.find_iter(&flank) {
                let d = flank.len() as i64 - m.start() as i64 - 3;
                if d > 15 {
                    bp_dist = Pv::I(d);
                }
            }
        }
        let var_mes = self.mes(donor, &var)?;
        let mes_diff = ref_mes - var_mes;
        let mut gerp_diff = Pv::S("NA".into());
        if self.conservation_set {
            let mut pos = Vec::new();
            for i in 0..=wt.len() as i64 {
                if ss(&wt, i, Some(1)) != ss(&var, i, Some(1)) {
                    pos.push(if strand > 0 { lb + i } else { rb - i });
                }
            }
            let mut tot = 0.0;
            for p in &pos {
                // the splice model reads the score file from an unset key
                tot += self.interval_gerp(tv.chr, *p, *p, None)?;
            }
            gerp_diff = Pv::F(tot);
        }
        let m = if donor { &self.donor_motifs } else { &self.acceptor_motifs };
        let (ex, inn) = self.sre_flanks(tv, left, right, allele, self.sre_flanksize, donor)?;
        let mut f: Feats = vec![
            (format!("{kind}_ESE"), Pv::I(scan_seq(m, &ex, "ese"))),
            (format!("{kind}_ESS"), Pv::I(scan_seq(m, &ex, "ess"))),
            (format!("{kind}_ISE"), Pv::I(scan_seq(m, &inn, "ise"))),
            (format!("{kind}_ISS"), Pv::I(scan_seq(m, &inn, "iss"))),
            (format!("{kind}_MES_DIFF"), Pv::F(mes_diff)),
            (format!("{kind}_GERP_DIFF"), gerp_diff.clone()),
            ("BRANCHPOINT_DISTANCE".into(), bp_dist),
            ("INTRON_START".into(), Pv::I(intron.start)),
            ("INTRON_END".into(), Pv::I(intron.end)),
            ("EXON_START".into(), exon.map(|e| Pv::I(e.start)).unwrap_or(Pv::U)),
            ("EXON_END".into(), exon.map(|e| Pv::I(e.end)).unwrap_or(Pv::U)),
            (format!("MUTANT_{kind}_MES"), Pv::F(var_mes)),
        ];
        let na = matches!(gerp_diff, Pv::S(_));
        let (cutoff, score) = if na {
            (if donor { self.donor_disruption_mes_cutoff } else { self.acceptor_disruption_mes_cutoff }, mes_diff)
        } else {
            let sc = logreg(&f, if donor { &self.donor_model } else { &self.acceptor_model });
            f.push((format!("{kind}_DISRUPTION_PROB"), Pv::F(sc)));
            (if donor { self.donor_disruption_cutoff } else { self.acceptor_disruption_cutoff }, sc)
        };
        Ok(Splice::Info { disrupting: score > cutoff, feats: Some(f), info })
    }

    fn sre_flanks(&self, tv: &Tv, left: i64, right: i64, allele: &str, fs: i64, donor: bool) -> Result<(String, String), String> {
        let mut pre = tv.expand(left + fs, right + fs)?;
        let mut up = left + fs;
        if tv.strand != 1 {
            pre = rc(&pre);
            up = right + fs;
        }
        let (alt, _) = mutate_seq(&pre, allele, tv.strand, up);
        let u = sst(&alt, 0, Some(fs));
        let d = sst(&alt, -fs, None);
        Ok(if donor { (u, d) } else { (d, u) })
    }

    fn upstream_acceptor_flank(&self, tv: &Tv, left: i64, right: i64, ext: i64, allele: &str) -> Result<String, String> {
        let (mut l, mut r) = (left, right);
        if tv.strand == 1 {
            l += ext;
        } else {
            r += ext;
        }
        let mut pre = tv.expand(l, r)?;
        let mut up = l;
        if tv.strand != 1 {
            pre = rc(&pre);
            up = r;
        }
        let (alt, _) = mutate_seq(&pre, allele, tv.strand, up);
        let n = alt.len() as i64;
        Ok(sst(&alt, 0, Some(n - 3)))
    }

    /// scan_for_alternative_splice_sites: (features, rescued, lof_pos)
    fn alternative_sites(&self, tv: &Tv, info: &SpliceInfo, allele: &str) -> Result<(Feats, bool, i64), String> {
        let exons = &tv.tr.exons;
        let Some(exon) = at(exons, info.exon_idx) else { return Err("Can't call method \"start\" on an undefined value".into()) };
        let Some(intron) = at(&tv.tr.introns, info.intron_idx) else { return Err("Can't call method \"start\" on an undefined value".into()) };
        let strand = tv.strand;
        let donor = info.donor;
        let (lb, rb) = match (donor, strand == 1) {
            (true, true) => (exon.start - 200, intron.end + 200),
            (true, false) => (intron.start - 200, exon.end + 200),
            (false, true) => (intron.start - 200, exon.end + 200),
            (false, false) => (exon.start - 200, intron.end + 200),
        };
        let cutoff = if donor { self.donor_rescue_cutoff } else { self.acceptor_rescue_cutoff };
        let left = tv.ss - lb;
        let right = rb - tv.se;
        let mut wt = tv.expand(left, right)?;
        let mut up = left;
        if strand == -1 {
            wt = rc(&wt);
            up = right;
        }
        let (var, nt_delta) = mutate_seq(&wt, allele, strand, up);
        let mut exon_delta = 0;
        if tv.exon_number.is_some() || tv.intron_number.is_none() {
            if nt_delta < 0 {
                exon_delta = if donor {
                    if strand == 1 {
                        tv.ss - intron.start + (intron.start - tv.se - 1).max(0)
                    } else {
                        intron.end - tv.se + (tv.ss - intron.end - 1).max(0)
                    }
                } else if strand == 1 {
                    intron.end - tv.se + (tv.ss - intron.end - 1).max(0)
                } else {
                    tv.ss - intron.start + (intron.start - tv.se - 1).max(0)
                };
            } else {
                exon_delta = nt_delta;
            }
        }
        let sites = self.scan_for_splice_sites(tv, &var, info, exon_delta)?;
        let kind = info.kind();
        let (mut cpos, mut cmes, mut rpos, mut rmes): (Option<i64>, Option<f64>, Option<i64>, Option<f64>) = (None, None, None, None);
        for (dist, lof, mes) in sites {
            if lof {
                if cmes.is_none_or(|b| mes > b) {
                    cmes = Some(mes);
                    cpos = Some(dist);
                }
            } else if rmes.is_none_or(|b| mes > b) {
                rmes = Some(mes);
                rpos = Some(dist);
            }
        }
        let o = |x: Option<i64>| x.map(Pv::I).unwrap_or(Pv::U);
        let of = |x: Option<f64>| x.map(Pv::F).unwrap_or(Pv::U);
        let f = vec![
            (format!("CRYPTIC_{kind}_POS"), o(cpos)),
            (format!("CRYPTIC_{kind}_MES"), of(cmes)),
            (format!("RESCUE_{kind}_POS"), o(rpos)),
            (format!("RESCUE_{kind}_MES"), of(rmes)),
        ];
        let rescued = rmes.is_some_and(|m| m > cutoff);
        let lof_pos = if (donor && strand == 1) || (!donor && strand != 1) { exon.end } else { exon.start };
        Ok((f, rescued, lof_pos))
    }

    fn scan_for_splice_sites(&self, tv: &Tv, seq: &str, info: &SpliceInfo, exon_delta: i64) -> Result<Vec<(i64, bool, f64)>, String> {
        let exons = &tv.tr.exons;
        let Some(exon) = at(exons, info.exon_idx) else { return Err("Can't call method \"end\" on an undefined value".into()) };
        let exon_length = exon.end - exon.start + 1;
        let cds_dist = cds_dist_to_exon(tv, info.exon_idx);
        let leading = (3 - cds_dist.rem_euclid(3)).rem_euclid(3);
        let w = self.max_scan_distance;
        let n = seq.len() as i64;
        let mut sites = Vec::new();
        let mut stop_introduced = false;
        let is_stop = |c: Option<&str>| c.is_some_and(|c| STOPS.contains(&c));
        if info.donor {
            let tailing = (exon_length - leading).rem_euclid(3);
            let Some(next) = at(exons, info.exon_idx + 1) else { return Err("Can't call method \"seq\" on an undefined value".into()) };
            let ns = tv.feature_seq(next.start, next.end);
            let cc = sst(&ns, 0, Some(3 - tailing));
            let tf = 3 - cc.len() as i64;
            let origin = 200 + exon_length + exon_delta;
            let start = (origin - 3 - w).max(200);
            let end = origin - 3 + w + 1;
            let mut i = start;
            while i < end {
                let cons = sst(seq, i, Some(9));
                let junc = i + 3;
                if n - 200 - junc < 70 {
                    break;
                }
                if cons.len() != 9 || cons.contains('N') {
                    i += 1;
                    continue;
                }
                let mes = self.mes_donor(&cons)?;
                let dist = junc - origin;
                let cur_exon_length = junc - 200;
                let lof = if (exon_length - cur_exon_length).abs() % 3 == 0 {
                    if dist > 0 && !stop_introduced && is_stop(ss(seq, junc - tf - 3, Some(3))) {
                        stop_introduced = true;
                    }
                    let cur = format!("{}{}", sst(seq, junc - tf, Some(tf)), cc);
                    stop_introduced || STOPS.contains(&cur.as_str())
                } else {
                    true
                };
                sites.push((dist, lof, mes));
                i += 1;
            }
        } else {
            let Some(prev) = at(exons, info.exon_idx - 1) else { return Err("Can't call method \"seq\" on an undefined value".into()) };
            let ps = tv.feature_seq(prev.start, prev.end);
            let cc = sst(&ps, -(3 - leading), None);
            let lf = 3 - cc.len() as i64;
            let origin = n - 200 - (exon_length + exon_delta);
            let start = (origin - 20 - w).max(200);
            let end = origin - 20 + w;
            let mut i = end;
            while i >= start {
                let cons = sst(seq, i, Some(23));
                let junc = i + 20;
                if junc + 1 - 200 < 70 {
                    break;
                }
                if cons.len() != 23 || cons.contains('N') {
                    i -= 1;
                    continue;
                }
                let mes = self.mes_acceptor(&cons)?;
                let dist = junc - origin;
                let cur_exon_length = n - 200 - junc;
                let lof = if (exon_length - cur_exon_length).abs() % 3 == 0 {
                    if dist < 0 && !stop_introduced && is_stop(ss(seq, junc + lf, Some(3))) {
                        stop_introduced = true;
                    }
                    let cur = format!("{}{}", cc, sst(seq, junc, Some(lf)));
                    stop_introduced || STOPS.contains(&cur.as_str())
                } else {
                    true
                };
                sites.push((dist, lof, mes));
                i -= 1;
            }
        }
        Ok(sites)
    }

    /// check_for_denovo_donor: (probability, features, lof, lof position)
    fn denovo_donor(&self, tv: &Tv, allele: &str) -> Result<(f64, Option<Feats>, bool, Option<i64>), String> {
        let null = Ok((0.0, None, false, None));
        let alt = allele.split('/').nth(1).unwrap_or("");
        if alt == "*" {
            return null;
        }
        let strand = tv.strand;
        let number: i64;
        if let Some(e) = tv.exon_number {
            let (n, total) = num_pair(e);
            if n == total {
                return null;
            }
            number = n;
        } else if let Some(i) = tv.intron_number {
            number = num_pair(i).0;
        } else {
            match junctions_all_introns(tv) {
                Some((i, ..)) => number = i,
                None => return null,
            }
        }
        let Some(intron) = at(&tv.tr.introns, number - 1) else { return Err("Can't use an undefined value as a HASH reference".into()) };
        let Some(exon) = at(&tv.tr.exons, number - 1) else { return Err("Can't use an undefined value as a HASH reference".into()) };
        let exon_length = (exon.start - exon.end).abs() + 1;
        if self.exonic_denovo_only {
            if strand == 1 {
                if tv.ss - 6 > exon.end {
                    return null;
                }
            } else if tv.se + 6 < exon.start {
                return null;
            }
        }
        let max_dist = self.max_denovo_donor_distance;
        let (lb, rb);
        if strand == 1 {
            if (tv.ss - exon.end) as f64 > max_dist || (exon.end - tv.se) as f64 > max_dist {
                return null;
            }
            lb = exon.start - 200;
            rb = intron.end + 200;
        } else {
            if (exon.start - tv.se) as f64 > max_dist || (tv.ss - exon.start) as f64 > max_dist {
                return null;
            }
            lb = intron.start - 200;
            rb = exon.end + 200;
        }
        let left = tv.ss - lb;
        let right = rb - tv.se;
        let mut wt = tv.expand(left, right)?;
        let mut up = left;
        if strand == -1 {
            wt = rc(&wt);
            up = right;
        }
        let (var, nt_delta) = mutate_seq(&wt, allele, strand, up);
        let exon_delta = if tv.intron_number.is_none() { nt_delta } else { 0 };
        let ref_junc = 200 + exon_length + exon_delta;
        let var_pos = up;
        let rf = sst(&var, ref_junc - 3, Some(9));
        if rf.len() != 9 || rf.contains('N') {
            return null;
        }
        let ref_mes = self.mes_donor(&rf)?;
        if ref_mes < self.weak_donor_cutoff || sst(&rf, 3, Some(2)) != "GT" {
            return null;
        }
        let adj = if nt_delta < 0 { -1 } else if nt_delta > 0 { nt_delta - 1 } else { 0 };
        let fs = self.sre_flanksize;
        let mut best_prob = 0.0;
        let mut best_mes_abs = -500.0;
        let mut best_delta: Option<i64> = None;
        let mut best_mes_delta: Option<i64> = None;
        let m = &self.donor_motifs;
        let vlen = var.len() as i64;
        let mut pos = var_pos - 8;
        while pos <= var_pos + adj {
            let new_junc = pos + 3;
            let intron_length = vlen - 200 - new_junc;
            let cur_exon_length = new_junc - 200;
            let delta = new_junc - ref_junc;
            let invalid = cur_exon_length <= 0 || new_junc == ref_junc || intron_length < 70;
            let also = self.exonic_denovo_only && delta > 0;
            if invalid || also {
                pos += 1;
                continue;
            }
            let alt = sst(&var, pos, Some(9));
            if alt.len() != 9 || alt.contains('N') {
                pos += 1;
                continue;
            }
            let alt_mes = self.mes_donor(&alt)?;
            if alt_mes - ref_mes < -15.0 {
                pos += 1;
                continue;
            }
            // Perl's sort compares as strings
            let (u, d) = if ref_junc.to_string() <= new_junc.to_string() { (ref_junc, new_junc) } else { (new_junc, ref_junc) };
            let l1 = (u - 3 - fs).max(0);
            let upup = sst(&var, l1, Some(u - 3 - l1));
            let downup = sst(&var, u + 6, Some(fs));
            let l2 = (d - 3 - fs).max(0);
            let updown = sst(&var, l2, Some(d - 3 - l2));
            let downdown = sst(&var, d + 6, Some(fs));
            let f = [
                ("ese", (scan_seq(m, &updown, "ese") - scan_seq(m, &upup, "ese")) as f64),
                ("ess", (scan_seq(m, &updown, "ess") - scan_seq(m, &upup, "ess")) as f64),
                ("ise", (scan_seq(m, &downdown, "ise") - scan_seq(m, &downup, "ise")) as f64),
                ("iss", (scan_seq(m, &downdown, "iss") - scan_seq(m, &downup, "iss")) as f64),
                ("MESdiff", if new_junc > ref_junc { alt_mes - ref_mes } else { ref_mes - alt_mes }),
            ];
            let mut pr = self.donor_svm.prob(&f);
            if new_junc < ref_junc {
                pr = 1.0 - pr;
            }
            if pr > best_prob {
                best_prob = pr;
                best_delta = Some(delta);
            }
            if alt_mes > best_mes_abs {
                best_mes_abs = alt_mes;
                best_mes_delta = Some(delta);
            }
            pos += 1;
        }
        let lof = match best_delta {
            Some(bd) if bd.abs() % 3 == 0 => {
                let best_junc = ref_junc + bd;
                let cds_dist = cds_dist_to_exon(tv, number - 1);
                let leading = (3 - cds_dist.rem_euclid(3)).rem_euclid(3);
                let tailing = (exon_length - leading).rem_euclid(3);
                let Some(next) = at(&tv.tr.exons, number) else { return Err("Can't call method \"seq\" on an undefined value".into()) };
                let nseq = tv.feature_seq(next.start, next.end);
                let cc = sst(&nseq, 0, Some(3 - tailing));
                let cur = format!("{}{}", sst(&var, best_junc - tailing, Some(tailing)), cc);
                let mut stop = false;
                if best_junc > ref_junc {
                    let ext = sst(&var, ref_junc - tailing, Some(bd));
                    let mut k = 0;
                    while k < ext.len() as i64 {
                        if ss(&ext, k, Some(3)).is_some_and(|c| STOPS.contains(&c)) {
                            stop = true;
                            break;
                        }
                        k += 3;
                    }
                }
                stop || STOPS.contains(&cur.as_str())
            }
            _ => true,
        };
        let f: Feats = vec![
            ("DE_NOVO_DONOR_PROB".into(), Pv::F(best_prob)),
            ("DE_NOVO_DONOR_POS".into(), best_delta.map(Pv::I).unwrap_or(Pv::U)),
            ("DE_NOVO_DONOR_MES".into(), Pv::F(best_mes_abs)),
            ("DE_NOVO_DONOR_MES_POS".into(), best_mes_delta.map(Pv::I).unwrap_or(Pv::U)),
            ("MUTANT_DONOR_MES".into(), Pv::F(ref_mes)),
            ("INTRON_START".into(), Pv::I(intron.start)),
            ("INTRON_END".into(), Pv::I(intron.end)),
            ("EXON_START".into(), Pv::I(exon.start)),
            ("EXON_END".into(), Pv::I(exon.end)),
        ];
        let bd = best_delta.unwrap_or(0);
        let lof_pos = if strand == 1 { (exon.end + bd).min(exon.end) } else { (exon.start - bd).max(exon.start) };
        Ok((best_prob, Some(f), lof, Some(lof_pos)))
    }

    /// get_gerp_weighted_dist
    fn gerp_weighted_dist(&self, tv: &Tv, pos: i64) -> Result<(f64, i64), String> {
        let strand = tv.strand;
        let (stop, _start) = if strand == 1 { (tv.cre(), tv.crs()) } else { (tv.crs(), tv.cre()) };
        let mut wd = 0.0;
        let mut dist = 0;
        for ex in &tv.tr.exons {
            if strand == -1 {
                if pos < ex.start {
                    continue;
                }
            } else if pos > ex.end {
                continue;
            }
            let last = if strand == 1 { ex.start < stop && ex.end >= stop } else { ex.end > stop && ex.start <= stop };
            let in_aff = pos >= ex.start && pos <= ex.end;
            let (s, e) = if last {
                (if in_aff { pos } else if strand == 1 { ex.start } else { ex.end }, stop)
            } else if in_aff {
                (pos, if strand == 1 { ex.end } else { ex.start })
            } else {
                (ex.start, ex.end)
            };
            wd += self.interval_gerp(tv.chr, s, e, Some(&self.gerp_bigwig))?;
            dist += (e - s).abs();
        }
        Ok((wd, dist))
    }

    /// get_last_exon_coding_length
    fn last_exon_coding_length(&self, tv: &Tv) -> i64 {
        let (idx, total) = num_pair(tv.exon_number.unwrap_or(""));
        let idx = idx - 1;
        let stop = if tv.strand == 1 { tv.cre() } else { tv.crs() };
        let mut len = -1000;
        let mut i = total - 1;
        while i >= idx {
            if let Some(ex) = at(&tv.tr.exons, i) {
                if tv.strand == 1 {
                    if ex.start > stop {
                        i -= 1;
                        continue;
                    } else if ex.end >= stop {
                        len = stop - ex.start;
                        break;
                    }
                } else if ex.end < stop {
                    i -= 1;
                    continue;
                } else if ex.start <= stop {
                    len = ex.end - stop;
                    break;
                }
            }
            i -= 1;
        }
        len
    }

    fn intron_seq(&self, tv: &Tv, idx: i64) -> String {
        match at(&tv.tr.introns, idx) {
            Some(i) => tv.feature_seq(i.start, i.end),
            None => String::new(),
        }
    }

    /// check_for_ancestral_allele: `samtools faidx` of the VF's region
    fn ancestral(&self, p: &Pctx, path: &str) -> bool {
        let vf = p.vf;
        if vf.allele_string.contains('-') || vf.allele_string.len() != 3 {
            return false;
        }
        let (s, e) = (vf.start, vf.end);
        let mut g = self.ancestor.lock().unwrap();
        if g.as_ref().is_none_or(|(f, _)| f != path) {
            match crate::fasta::Genome::open(std::path::Path::new(path)) {
                Ok(gn) => *g = Some((path.to_string(), gn)),
                Err(_) => {
                    eprintln!("[faidx] Could not load fai index of {path}");
                    return false;
                }
            }
        }
        let gn = &mut g.as_mut().unwrap().1;
        let known = gn.names().iter().any(|n| *n == vf.chr);
        let Some(seq) = gn.chrom(&vf.chr).filter(|_| known) else {
            eprintln!("[faidx] Failed to fetch sequence in {}:{s}-{e}", vf.chr);
            return false;
        };
        let n = seq.len() as i64;
        let s0 = s.max(1);
        let e0 = e.min(n);
        let anc = if s0 > e0 || s0 > n { String::new() } else { crate::fasta::subseq(&seq, s0, e0).to_uppercase() };
        anc == p.a.allele
    }

    fn run_inner(&self, p: &Pctx) -> Result<Vec<(String, String)>, String> {
        let Some((c, ti)) = p.tr else { return Ok(vec![]) };
        let tr = &c.index.transcripts[ti];
        if tr.biotype != "protein_coding" {
            return Ok(vec![]);
        }
        let (vs, ve) = p.vf_coords();
        let tv = Tv {
            tr,
            chrom: c.seq,
            chr: &tr.chrom,
            strand: tr.strand,
            ss: vs,
            se: ve,
            exon_number: p.a.r.exon_number.as_deref(),
            intron_number: p.a.r.intron_number.as_deref(),
        };
        let has = |t: &str| p.has_term(t);
        let ref_allele = p.vf.allele_string.split('/').next().unwrap_or("").to_string();
        let allele = format!("{ref_allele}/{}", p.a.allele);
        let mut filters: Vec<String> = Vec::new();
        let mut flags: Vec<String> = Vec::new();
        let mut info: Vec<String> = Vec::new();
        let genic = !(has("upstream_gene_variant") || has("downstream_gene_variant"));
        let five = if tv.strand == 1 { tv.se < tv.crs() } else if tv.strand == -1 { tv.ss > tv.cre() } else { false };
        let three = if tv.strand == 1 { tv.ss > tv.cre() } else if tv.strand == -1 { tv.se < tv.crs() } else { false };
        let utr = five || three;
        let other_lof = has("stop_gained") || has("frameshift_variant");
        let vep_splice_lof = has("splice_acceptor_variant") || has("splice_donor_variant");
        let mut loftee_splice_lof = false;
        let mut lof_position: i64 = -1;
        if self.run_splice_predictions && genic && !(utr || other_lof) {
            let res = self.effect_on_splice(&tv, &allele, vep_splice_lof)?;
            let mut disrupting = false;
            match res {
                Splice::None => {}
                Splice::Inconsistent(f) => {
                    if self.get_splice_features {
                        info.extend(f.iter().map(|(k, v)| format!("{k}:{}", v.text())));
                    }
                    if vep_splice_lof {
                        return Err("Can't use string (\"1\") as a HASH ref while \"strict refs\" in use".into());
                    }
                }
                Splice::Info { disrupting: d, feats, info: si } => {
                    disrupting = d;
                    if self.get_splice_features {
                        if let Some(f) = &feats {
                            info.extend(f.iter().map(|(k, v)| format!("{k}:{}", v.text())));
                        }
                    }
                    if d {
                        loftee_splice_lof = true;
                        info.push(format!("{}_DISRUPTING", si.kind()));
                        let (f, rescued, lp) = self.alternative_sites(&tv, &si, &allele)?;
                        if self.get_splice_features {
                            info.extend(f.iter().filter(|(_, v)| v.defined()).map(|(k, v)| format!("{k}:{}", v.text())));
                        }
                        if rescued {
                            filters.push(format!("RESCUE_{}", si.kind()));
                        } else {
                            lof_position = lp;
                        }
                    } else if vep_splice_lof {
                        filters.push(format!("NON_{}_DISRUPTING", si.kind()));
                    }
                }
            }
            if !disrupting {
                let (pd, f, lof, lp) = self.denovo_donor(&tv, &allele)?;
                if pd > self.denovo_donor_cutoff {
                    info.push("DE_NOVO_DONOR".into());
                    lof_position = lp.unwrap_or(0);
                    loftee_splice_lof = lof;
                }
                if pd > 0.0 && self.get_splice_features {
                    for (k, v) in f.unwrap_or_default() {
                        let item = format!("{k}:{}", v.text());
                        if !info.contains(&item) {
                            info.push(item);
                        }
                    }
                }
            }
        }
        let confidence;
        if vep_splice_lof || other_lof {
            confidence = "HC";
        } else if loftee_splice_lof {
            confidence = "OS";
        } else {
            if !self.apply_all {
                return Ok(if info.is_empty() { vec![] } else { vec![("LoF_info".into(), info.join(","))] });
            }
            confidence = "";
        }
        let cds_end = p.a.r.cds_end.filter(|&e| e != 0);
        if other_lof {
            if let Some(cds_end) = cds_end {
                let cl = match &tr.coding {
                    Some(cd) if self.fast_length => cd.cdna_coding_end - cd.cdna_coding_start + 1,
                    Some(_) => c.tr_seqs(ti).translateable.len() as i64,
                    None => 1,
                };
                let pct = cds_end as f64 / cl as f64;
                info.push(format!("PERCENTILE:{}", fmt_num(pct)));
                if !self.use_gerp_end_trunc {
                    if pct >= 1.0 - self.filter_position {
                        filters.push("END_TRUNC".into());
                    }
                } else {
                    if lof_position < 0 {
                        lof_position = tv.ss;
                    }
                    let (gd, dist) = self.gerp_weighted_dist(&tv, lof_position)?;
                    info.push(format!("GERP_DIST:{}", fmt_num(gd)));
                    info.push(format!("BP_DIST:{dist}"));
                    if tv.exon_number.is_some() {
                        let d = dist - self.last_exon_coding_length(&tv);
                        info.push(format!("DIST_FROM_LAST_EXON:{d}"));
                        info.push(format!("50_BP_RULE:{}", if d <= 50 { "FAIL" } else { "PASS" }));
                        if d <= 50 && gd <= self.gerp_end_trunc_cutoff {
                            filters.push("END_TRUNC".into());
                        }
                    } else {
                        flags.push("NO_EXON_NUMBER".into());
                    }
                }
            }
        }
        if other_lof {
            if let Some(en) = tv.exon_number {
                let (_, total) = num_pair(en);
                if total == 1 {
                    flags.push("SINGLE_EXON".into());
                } else if self.check_complete_cds {
                    // get_all_Attributes returns an array ref, always defined
                    filters.push("INCOMPLETE_CDS".into());
                }
                if self.conservation_on {
                    let row = self.conservation_row(&tr.id, en.split('/').next().unwrap_or(""))?;
                    match row {
                        None => info.push("PHYLOCSF_TOO_SHORT".into()),
                        Some((ann, max)) => {
                            info.push(format!("ANN_ORF:{}", ann.clone().unwrap_or_default()));
                            info.push(format!("MAX_ORF:{}", max.clone().unwrap_or_default()));
                            if ann.as_deref().map(num).unwrap_or(0.0) < 0.0 {
                                flags.push(if max.as_deref().map(num).unwrap_or(0.0) > 0.0 { "PHYLOCSF_UNLIKELY_ORF" } else { "PHYLOCSF_WEAK" }.into());
                            }
                        }
                    }
                }
            }
        }
        if let Some(inum) = tv.intron_number {
            let (n, _) = num_pair(inum);
            let idx = n - 1;
            let size = at(&tr.introns, idx).map(|i| i.end - i.start + 1).unwrap_or(0);
            info.push(format!("INTRON_SIZE:{size}"));
            if (size as f64) < self.min_intron_size {
                filters.push("SMALL_INTRON".into());
            }
            if vep_splice_lof {
                let iseq = self.intron_seq(&tv, idx);
                if has("splice_donor_variant") {
                    // the reference and alternate TVAs' feature_seq
                    let fseq = |x: &str| if tv.strand < 0 { rc(x) } else { x.to_string() };
                    let r = fseq(&ref_allele);
                    let a = fseq(p.vf.allele_string.split('/').nth(1).unwrap_or(""));
                    if sst(&iseq, 0, Some(2)) == "GC" && r == "C" && a == "T" {
                        filters.push("GC_TO_GT_DONOR".into());
                    }
                }
                if self.debug && sst(&iseq, 0, Some(2)) != "GT" {
                    println!("Intron starts with: {}", sst(&iseq, 0, Some(2)));
                }
                let n2 = iseq.len() as i64;
                if sst(&iseq, 0, Some(2)) != "GT" || sst(&iseq, n2 - 2, Some(2)) != "AG" {
                    flags.push("NON_CAN_SPLICE".into());
                }
                if five {
                    filters.push("5UTR_SPLICE".into());
                }
                if three {
                    filters.push("3UTR_SPLICE".into());
                }
            }
            if has("splice_acceptor_variant") {
                // cached on the variation feature: the first transcript's
                // strand decides
                let key = (p.vf as *const crate::variant::Vf as usize, p.vf.start, p.vf.end);
                let cached = self.nagnag.lock().unwrap().iter().find(|(k, _)| *k == key).map(|x| x.1.clone());
                let s = match cached {
                    Some(s) => s,
                    None => {
                        let mut s = tv.expand(4, 4)?;
                        if tv.strand == -1 {
                            s = rc(&s);
                        }
                        let mut c = self.nagnag.lock().unwrap();
                        c.push_front((key, s.clone()));
                        c.truncate(64);
                        s
                    }
                };
                static NAG: std::sync::OnceLock<regex::Regex> = std::sync::OnceLock::new();
                let re = NAG.get_or_init(|| regex::Regex::new("AG.AG").unwrap());
                if s.len() == 9 && re.is_match(&s) {
                    flags.push("NAGNAG_SITE".into());
                }
            }
        }
        if let Some(path) = &self.human_ancestor_fa {
            if self.ancestral(p, path) {
                filters.push("ANC_ALLELE".into());
            }
        }
        let mut confidence = confidence.to_string();
        let mut out = Vec::new();
        if !confidence.is_empty() && !filters.is_empty() {
            confidence = "LC".into();
            out.push(("LoF_filter".to_string(), filters.join(",")));
        }
        out.push(("LoF".to_string(), confidence));
        if !flags.is_empty() {
            out.push(("LoF_flags".to_string(), flags.join(",")));
        }
        if !info.is_empty() {
            out.push(("LoF_info".to_string(), info.join(",")));
        }
        Ok(out)
    }

    /// check_for_conservation: (corresponding_orf_score, max_score)
    fn conservation_row(&self, tid: &str, exon: &str) -> Result<Option<(Option<String>, Option<String>)>, String> {
        let Some(db) = &self.conservation else { return Ok(None) };
        let db = db.lock().unwrap();
        let mut st = match db.prepare_cached("SELECT * FROM phylocsf_summary WHERE transcript = ? AND exon = ?;") {
            Ok(s) => s,
            Err(e) => {
                eprintln!("DBD::SQLite::db prepare failed: {}", super::sqlplug::sqlite_msg(&e));
                return Err("Can't call method \"execute\" on an undefined value".into());
            }
        };
        let cols: Vec<String> = st.column_names().map(|s| s.to_string()).collect();
        let mut q = st.query([tid, exon]).map_err(|e| super::sqlplug::sqlite_msg(&e))?;
        let Some(r) = q.next().map_err(|e| super::sqlplug::sqlite_msg(&e))? else { return Ok(None) };
        let get = |k: &str| -> Option<String> {
            let i = cols.iter().position(|c| c == k)?;
            r.get::<_, rusqlite::types::Value>(i).ok().and_then(|v| super::sqlite_text(&v))
        };
        Ok(Some((get("corresponding_orf_score"), get("max_score"))))
    }
}

impl Plugin for Lof {
    fn name(&self) -> &str {
        "LoF"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("LoF".into(), "Loss-of-function annotation (HC = High Confidence; LC = Low Confidence)".into()),
            ("LoF_filter".into(), "Reason for LoF not being HC".into()),
            ("LoF_flags".into(), "Possible warning flags for LoF".into()),
            ("LoF_info".into(), "Info used for LoF annotation".into()),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        match self.run_inner(p) {
            Ok(f) => Out::Fields(f.into_iter().map(|(k, v)| (k, V::S(v))).collect()),
            Err(e) => match e.strip_prefix("THROW:") {
                Some(m) => Out::Error(m.to_string()),
                None if e.ends_with('\n') => Out::Die(e),
                None => Out::Die(format!("{e}\n")),
            },
        }
    }
}
