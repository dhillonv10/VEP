//! Splicing predictions: SpliceAI.

use super::scores::ScoreRec;
use super::tabixdata::{TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("SpliceAI", spliceai), ("MaxEntScan", maxentscan)]
}

fn fmt_is(cfg: &Config, f: &str) -> bool {
    cfg.s("output_format") == Some(f) || cfg.on(f)
}

// -------------------------------------------------------------- SpliceAI

struct SpliceAi {
    src: TabixSource<ScoreRec>,
    cutoff: Option<f64>,
    vcf: bool,
    json: bool,
    split: bool,
    version: String,
}

fn spliceai(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let mut paths = Vec::new();
    for k in ["snv", "indel"] {
        // add_file checks each file (an undef one is "No file specified")
        let f = h.get(k).cloned().unwrap_or_default();
        super::tabixdata::check_file(&f)?;
        paths.push(f);
    }
    let src = TabixSource::open(&paths)?.no_expand();
    let mut cutoff = None;
    if let Some(c) = h.get("cutoff") {
        let c = crate::perl::num(c);
        if !(0.0..=1.0).contains(&c) {
            return Err("ERROR: Cutoff score must be between 0 and 1!\n".into());
        }
        cutoff = Some(c);
    }
    // `tabix -H`: the version in the first ##INFO line naming SpliceAIvN
    let mut version = String::new();
    for l in &src.files[0].header {
        if !l.starts_with('#') {
            break;
        }
        if l.starts_with("##INFO") {
            if let Some(i) = l.find("SpliceAIv") {
                let rest = &l[i + 9..];
                let n = rest.find(|c: char| !(c.is_ascii_digit() || c == '.')).unwrap_or(rest.len());
                version = format!("v{}", &rest[..n]);
            }
        }
    }
    Ok(Box::new(SpliceAi {
        src,
        cutoff: cutoff.filter(|c| *c != 0.0),
        vcf: fmt_is(cfg, "vcf"),
        json: fmt_is(cfg, "json") || cfg.on("rest"),
        split: h.contains_key("split_output"),
        version,
    }))
}

const SPLICEAI_KEYS: [(&str, &str); 9] = [
    ("SYMBOL", "gene symbol"),
    ("DS_AG", "predicted effect on splicing. Delta score for acceptor gain"),
    ("DS_AL", "predicted effect on splicing. Delta score for acceptor loss"),
    ("DS_DG", "predicted effect on splicing. Delta score for donor gain"),
    ("DS_DL", "predicted effect on splicing. Delta score for donor loss"),
    ("DP_AG", "predicted effect on splicing. Delta position for acceptor gain"),
    ("DP_AL", "predicted effect on splicing. Delta position for acceptor loss"),
    ("DP_DG", "predicted effect on splicing. Delta position for donor gain"),
    ("DP_DL", "predicted effect on splicing. Delta position for donor loss"),
];

fn parse_spliceai(l: &str, want_max: bool) -> Option<ScoreRec> {
    let v: Vec<&str> = l.split('\t').collect();
    let mut info = v.get(7).copied().unwrap_or("").to_string();
    if let Some(i) = info.find("SpliceAI=") {
        info.replace_range(i..i + 9, "");
    }
    let parts: Vec<&str> = info.splitn(3, '|').collect();
    let gene = parts.get(1).copied().unwrap_or("").to_string();
    let data = format!("{}|{}", gene, parts.get(2).copied().unwrap_or(""));
    let mut extra = vec![gene, data.clone()];
    if want_max {
        let s: Vec<&str> = data.split('|').collect();
        let m = s.iter().skip(1).take(4).map(|x| crate::perl::num(x)).fold(f64::NEG_INFINITY, f64::max);
        extra.push(m.to_string());
    }
    let start = crate::perl::num(v.get(1).copied().unwrap_or("")) as i64;
    Some(ScoreRec {
        start,
        end: start,
        r: v.get(3).copied().unwrap_or("").to_string(),
        alt: v.get(4).copied().unwrap_or("").to_string(),
        extra,
        result: vec![],
    })
}

impl Plugin for SpliceAi {
    fn name(&self) -> &str {
        "SpliceAI"
    }
    fn header(&self) -> Vec<(String, String)> {
        let ver = &self.version;
        let mut h = Vec::new();
        if self.vcf || self.split {
            for (k, d) in SPLICEAI_KEYS {
                h.push((format!("SpliceAI_pred_{k}"), format!("SpliceAI ({ver}) {d}")));
            }
        } else {
            h.push(("SpliceAI_pred".into(), format!("SpliceAI ({ver}) predicted effect on splicing. These include delta scores (DS) and delta positions (DP) for acceptor gain (AG), acceptor loss (AL), donor gain (DG), and donor loss (DL). Format: SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL")));
        }
        if self.cutoff.is_some() {
            h.push(("SpliceAI_cutoff".into(), "Flag if delta score pass the cutoff (PASS) or if it does not (FAIL)".into()));
        }
        h
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let (mut start, mut end) = (vf.start, vf.end);
        if start > end {
            std::mem::swap(&mut start, &mut end);
        }
        let want_max = self.cutoff.is_some();
        let parse = move |l: &str, _: &TabixFile| parse_spliceai(l, want_max);
        let data = match self.src.get_data(&vf.chr, start, end, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        if data.is_empty() {
            return Out::none();
        }
        let n = p.a.allele_number.max(1);
        let mut ref_allele = vf.ref_allele();
        let mut alt = p.alt_alleles().get(n - 1).cloned().unwrap_or_default();
        if vf.allele_string.contains('-') {
            let seq = p.ctx.map(|c| c.seq).filter(|s| !s.is_empty());
            let rec = crate::genomic::to_vcf_record(vf, seq);
            start = crate::perl::num(&rec[1]) as i64;
            ref_allele = rec[3].clone();
            alt = rec[4].split(',').nth(n - 1).unwrap_or("").to_string();
        }
        let mut by_gene: Vec<(String, Vec<(String, V)>)> = Vec::new();
        for d in &data {
            if !(start == d.start && ref_allele == d.r && alt == d.alt) {
                continue;
            }
            let mut fields: Vec<(String, V)> = Vec::new();
            if self.vcf || self.json || self.split {
                let vals: Vec<&str> = d.extra[1].split('|').collect();
                let prefix = if self.vcf || (self.split && !self.json) { "SpliceAI_pred_" } else { "" };
                for (i, (k, _)) in SPLICEAI_KEYS.iter().enumerate() {
                    fields.push((format!("{prefix}{k}"), super::scores::pv(vals.get(i).copied())));
                }
            } else {
                fields.push(("SpliceAI_pred".into(), V::S(d.extra[1].clone())));
            }
            if let Some(c) = self.cutoff {
                let m: f64 = d.extra[2].parse().unwrap_or(0.0);
                fields.push(("SpliceAI_cutoff".into(), V::S(if m >= c { "PASS" } else { "FAIL" }.into())));
            }
            match by_gene.iter_mut().find(|(g, _)| *g == d.extra[0]) {
                Some(e) => e.1 = fields,
                None => by_gene.push((d.extra[0].clone(), fields)),
            }
        }
        let Some(sym) = p.transcript().and_then(|t| t.symbol.clone()).filter(|s| !s.is_empty()) else {
            return Out::none();
        };
        match by_gene.into_iter().find(|(g, _)| *g == sym) {
            Some((_, f)) if self.json => Out::Fields(vec![("SpliceAI".into(), V::H(f))]),
            Some((_, f)) => Out::Fields(f),
            None => Out::none(),
        }
    }
}

// ------------------------------------------------------------ MaxEntScan

struct MaxEnt {
    me2x5: Vec<f64>,
    seq5: std::collections::HashMap<String, usize>,
    me3: Vec<std::collections::HashMap<usize, f64>>,
}

/// One line per entry, `s/\s//` (the first whitespace character) removed.
fn read_table(path: &str) -> Result<Vec<String>, String> {
    let text = std::fs::read_to_string(path).map_err(|_| format!("Can't open {path}!\n"))?;
    Ok(text
        .lines()
        .map(|l| {
            let mut l = l.to_string();
            if let Some(i) = l.find(char::is_whitespace) {
                l.remove(i);
            }
            l
        })
        .collect())
}

impl MaxEnt {
    fn load(dir: &str) -> Result<MaxEnt, String> {
        let me2x5 = read_table(&format!("{dir}/me2x5"))?.iter().map(|v| crate::perl::num(v)).collect();
        let seq5 = read_table(&format!("{dir}/splicemodels/splice5sequences"))?.into_iter().enumerate().map(|(i, s)| (s, i)).collect();
        let mut me3 = Vec::new();
        for k in 1..=9 {
            let f = format!("{dir}/splicemodels/me2x3acc{k}");
            let t = read_table(&f).map_err(|_| format!("Can't open me2x3acc{k}!\n"))?;
            me3.push(t.iter().enumerate().map(|(i, v)| (i, crate::perl::num(v))).collect());
        }
        Ok(MaxEnt { me2x5, seq5, me3 })
    }

    fn bgd(c: u8) -> f64 {
        match c {
            b'A' | b'T' => 0.27,
            b'C' | b'G' => 0.23,
            _ => f64::NAN,
        }
    }

    fn pick(c: u8, a: f64, cc: f64, g: f64, t: f64) -> f64 {
        match c {
            b'A' => a,
            b'C' => cc,
            b'G' => g,
            b'T' => t,
            _ => f64::NAN,
        }
    }

    fn score5(&self, seq: &str) -> Result<f64, String> {
        let s = seq.to_uppercase().into_bytes();
        let at = |i: usize| s.get(i).copied().unwrap_or(0);
        let a = Self::pick(at(3), 0.004, 0.0032, 0.9896, 0.0032) * Self::pick(at(4), 0.0034, 0.0039, 0.0042, 0.9884)
            / (Self::bgd(at(3)) * Self::bgd(at(4)));
        let rest: String = [0, 1, 2, 5, 6, 7, 8].iter().filter_map(|&i| s.get(i).map(|&b| b as char)).collect();
        let Some(&c) = self.seq5.get(&rest) else { return Err(format!("ERROR: No score5_seq for {rest}\n")) };
        let Some(&d) = self.me2x5.get(c) else { return Err(format!("ERROR: No score5_me2x5 for {c}\n")) };
        Ok((a * d).ln() / 2f64.ln())
    }

    fn hashseq(s: &str) -> usize {
        let b = s.as_bytes();
        let n = b.len();
        let mut sum = 0usize;
        for (i, &c) in b.iter().enumerate() {
            let v = match c.to_ascii_uppercase() {
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 0,
            };
            sum += v * 4usize.pow((n - i - 1) as u32);
        }
        sum
    }

    fn score3(&self, seq: &str) -> Result<f64, String> {
        let s = seq.to_uppercase();
        let b = s.as_bytes();
        let at = |i: usize| b.get(i).copied().unwrap_or(0);
        let a = Self::pick(at(18), 0.9903, 0.0032, 0.0034, 0.0030) * Self::pick(at(19), 0.0027, 0.0037, 0.9905, 0.0030)
            / (Self::bgd(at(18)) * Self::bgd(at(19)));
        let sub = |s: &str, o: usize, l: usize| s.get(o..(o + l).min(s.len())).unwrap_or("").to_string();
        let rest = format!("{}{}", sub(seq, 0, 18), sub(seq, 20, 3));
        let parts = [(0, 7), (7, 7), (14, 7), (4, 7), (11, 7), (4, 3), (7, 4), (11, 3), (14, 4)];
        let sc: Vec<f64> =
            parts.iter().enumerate().map(|(k, &(o, l))| self.me3[k].get(&Self::hashseq(&sub(&rest, o, l))).copied().unwrap_or(0.0)).collect();
        let c = sc[0] * sc[1] * sc[2] * sc[3] * sc[4] / (sc[5] * sc[6] * sc[7] * sc[8]);
        Ok((a * c).ln() / 2f64.ln())
    }

    /// get_max_donor / get_max_acceptor: (seq, frame, score)
    fn get_max(&self, seq: &str, win: usize, five: bool) -> Result<(Option<String>, Option<usize>, Option<f64>), String> {
        let mut best: (Option<String>, Option<usize>, Option<f64>) = (None, None, None);
        if seq.len() + 1 > win {
            for i in 0..=(seq.len() - win) {
                let k = &seq[i..i + win];
                let sc = if five { self.score5(k)? } else { self.score3(k)? };
                if best.2.is_none_or(|m| m == 0.0 || sc > m) {
                    best = (Some(k.to_string()), Some(i + 1), Some(sc));
                }
            }
        }
        Ok(best)
    }
}

struct MaxEntScan {
    me: MaxEnt,
    swa: bool,
    ncss: bool,
    verbose: bool,
}

fn maxentscan(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if cfg.on("offline") && cfg.s("fasta").is_none() {
        return Err("ERROR: cannot function in offline mode without a FASTA file\n".into());
    }
    let mut params = params;
    let dir = if params.is_empty() { String::new() } else { params.remove(0) };
    if dir.is_empty() {
        return Err("ERROR: MaxEntScan directory not specified\n".into());
    }
    if !std::path::Path::new(&dir).is_dir() {
        return Err("ERROR: MaxEntScan directory not found\n".into());
    }
    let me = MaxEnt::load(&dir)?;
    let has = |k: &str| params.iter().any(|p| p == k);
    Ok(Box::new(MaxEntScan { me, swa: has("SWA"), ncss: has("NCSS"), verbose: has("verbose") }))
}

const MES_SCORES: &[(&str, &str)] = &[
    ("MaxEntScan_ref", "MaxEntScan reference sequence score"),
    ("MaxEntScan_alt", "MaxEntScan alternate sequence score"),
    ("MaxEntScan_diff", "MaxEntScan score difference"),
];
const MES_SEQS: &[(&str, &str)] =
    &[("MaxEntScan_ref_seq", "MaxEntScan reference sequence"), ("MaxEntScan_alt_seq", "MaxEntScan alternate sequence")];
const SWA_SCORES: &[(&str, &str)] = &[
    ("MES-SWA_donor_ref", "Highest splice donor reference sequence score"),
    ("MES-SWA_donor_alt", "Highest splice donor alternate sequence score"),
    ("MES-SWA_donor_ref_comp", "Donor reference comparison sequence score"),
    ("MES-SWA_donor_diff", "Difference between the donor reference comparison and alternate sequence scores"),
    ("MES-SWA_acceptor_ref", "Highest splice acceptor reference sequence score"),
    ("MES-SWA_acceptor_alt", "Highest splice acceptor alternate sequence score"),
    ("MES-SWA_acceptor_ref_comp", "Acceptor reference comparison sequence score"),
    ("MES-SWA_acceptor_diff", "Difference between the acceptor reference comparison and alternate sequence scores"),
];
const SWA_SEQS: &[(&str, &str)] = &[
    ("MES-SWA_donor_ref_seq", "Highest splice donor reference sequence"),
    ("MES-SWA_donor_ref_frame", "Position of the highest splice donor reference sequence"),
    ("MES-SWA_donor_ref_context", "Selected donor sequence context containing the reference allele"),
    ("MES-SWA_donor_alt_seq", "Highest splice donor alternate sequence"),
    ("MES-SWA_donor_alt_frame", "Position of the highest splice donor alternate sequence"),
    ("MES-SWA_donor_alt_context", "Selected donor sequence context containing the alternate allele"),
    ("MES-SWA_donor_ref_comp_seq", "Donor reference comparison sequence"),
    ("MES-SWA_acceptor_ref_seq", "Highest splice acceptor reference sequence"),
    ("MES-SWA_acceptor_ref_frame", "Position of the highest splice acceptor reference sequence"),
    ("MES-SWA_acceptor_ref_context", "Selected acceptor sequence context containing the reference allele"),
    ("MES-SWA_acceptor_alt_seq", "Highest splice acceptor alternate sequence"),
    ("MES-SWA_acceptor_alt_frame", "Position of the highest splice acceptor alternate sequence"),
    ("MES-SWA_acceptor_alt_context", "Selected acceptor sequence context containing the alternate allele"),
    ("MES-SWA_acceptor_ref_comp_seq", "Acceptor reference comparison sequence"),
];
const NCSS_SCORES: &[(&str, &str)] = &[
    ("MES-NCSS_upstream_acceptor", "Nearest upstream canonical splice acceptor sequence score"),
    ("MES-NCSS_upstream_donor", "Nearest upstream canonical splice donor sequence score"),
    ("MES-NCSS_downstream_acceptor", "Nearest downstream canonical splice acceptor sequence score"),
    ("MES-NCSS_downstream_donor", "Nearest downstream canonical splice donor sequence score"),
];
const NCSS_SEQS: &[(&str, &str)] = &[
    ("MES-NCSS_upstream_acceptor_seq", "Nearest upstream canonical splice acceptor sequence"),
    ("MES-NCSS_upstream_donor_seq", "Nearest upstream canonical splice donor sequence"),
    ("MES-NCSS_downstream_acceptor_seq", "Nearest downstream canonical splice acceptor sequence"),
    ("MES-NCSS_downstream_donor_seq", "Nearest downstream canonical splice donor sequence"),
];

/// A result value: a score, or a sequence / frame (None: undef).
enum R {
    Score(Option<f64>),
    Text(Option<String>),
}

fn fmt3(f: Option<f64>) -> String {
    let f = f.unwrap_or(0.0);
    if f.is_nan() {
        "NaN".into()
    } else if f.is_infinite() {
        if f > 0.0 { "Inf" } else { "-Inf" }.into()
    } else {
        crate::perl::sprintf_f(f, 3)
    }
}

fn only_acgt(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b"ACGT".contains(&b))
}

impl MaxEntScan {
    /// Slice::sub_Slice(start, end, strand)->seq on the chromosome
    fn slice(p: &Pctx, s: i64, e: i64, strand: i64) -> Option<String> {
        let c = p.ctx.filter(|c| !c.seq.is_empty())?;
        let len = c.seq.len() as i64;
        if s < 1 || s > len || e < s || e > len {
            return None;
        }
        let seq = crate::fasta::subseq(c.seq, s, e);
        Some(if strand < 0 { crate::seq::revcomp(&seq) } else { seq })
    }

    /// the TVA's feature_seq ('' for a deletion)
    fn feature_seq(p: &Pctx, tr_strand: i64) -> String {
        let mut a = match &p.a.shift {
            Some(s) if s.length > 0 && !s.shifted_allele.is_empty() && p.a.allele != "-" => s.shifted_allele.clone(),
            _ => {
                let a = p.a.allele.clone();
                if p.vf.strand < 0 && a != "-" { crate::seq::revcomp(&a) } else { a }
            }
        };
        if a == "-" {
            return String::new();
        }
        if tr_strand < 0 {
            a = crate::seq::revcomp(&a);
        }
        a
    }

    fn get_seqs(p: &Pctx, s: i64, e: i64, tr_strand: i64) -> (Option<String>, Option<String>) {
        let Some(r) = Self::slice(p, s, e, tr_strand) else { return (None, None) };
        let (vs, ve) = (p.vf.start, p.vf.end);
        let off = if tr_strand > 0 { vs - s } else { e - ve };
        let fs = Self::feature_seq(p, tr_strand);
        let len = (ve - vs + 1).max(0) as usize;
        let mut alt = r.clone();
        if off >= 0 && (off as usize) <= alt.len() {
            let o = off as usize;
            let end = (o + len).min(alt.len());
            alt.replace_range(o..end, &fs);
        }
        (Some(r.clone()), Some(alt))
    }

    fn is_snv(p: &Pctx, tr_strand: i64) -> bool {
        p.vf.start == p.vf.end && {
            let f = Self::feature_seq(p, tr_strand);
            f.len() == 1 && only_acgt(&f)
        }
    }

    fn run_mes(&self, p: &Pctx, t: &crate::transcript::Transcript, out: &mut Vec<(String, R)>) -> Result<(), String> {
        let st = t.strand;
        if !Self::is_snv(p, st) {
            return Ok(());
        }
        let (vs, ve) = (p.vf.start, p.vf.end);
        // _overlapped_introns was cached with the VF's own coordinates while
        // the consequences were worked out (the intron tree spans each intron
        // +-3 bp); only outside the transcript is the +-21 window used
        let within = ve >= t.start && vs <= t.end;
        let (lo, hi) = if within { (vs, ve) } else { (vs - 21, ve + 21) };
        for i in t.introns.iter().filter(|i| i.start <= i.end && lo <= i.end + 3 && hi >= i.start - 3) {
            let (five, three) =
                if st > 0 { ((i.start - 3, i.start + 5), (i.end - 19, i.end + 3)) } else { ((i.end - 5, i.end + 3), (i.start - 3, i.start + 19)) };
            for (k, (s, e)) in [(true, five), (false, three)] {
                if !(ve >= s && vs <= e) {
                    continue;
                }
                let (r, a) = Self::get_seqs(p, s, e, st);
                let (Some(r), Some(a)) = (r, a) else { return Ok(()) };
                if !only_acgt(&r) || !only_acgt(&a) {
                    return Ok(());
                }
                let (rs, as_) = if k { (self.me.score5(&r)?, self.me.score5(&a)?) } else { (self.me.score3(&r)?, self.me.score3(&a)?) };
                out.push(("MaxEntScan_ref".into(), R::Score(Some(rs))));
                out.push(("MaxEntScan_ref_seq".into(), R::Text(Some(r))));
                out.push(("MaxEntScan_alt".into(), R::Score(Some(as_))));
                out.push(("MaxEntScan_alt_seq".into(), R::Text(Some(a))));
                out.push(("MaxEntScan_diff".into(), R::Score(Some(rs - as_))));
                return Ok(());
            }
        }
        Ok(())
    }

    fn run_swa(&self, p: &Pctx, t: &crate::transcript::Transcript, out: &mut Vec<(String, R)>) -> Result<(), String> {
        let st = t.strand;
        let snv = Self::is_snv(p, st);
        for (name, flank, win, five) in [("donor", 8, 9usize, true), ("acceptor", 22, 23usize, false)] {
            let (rc, ac) = Self::get_seqs(p, p.vf.start - flank, p.vf.end + flank, st);
            let mut ref_seq: Option<String> = None;
            if let Some(rc) = &rc {
                out.push((format!("MES-SWA_{name}_ref_context"), R::Text(Some(rc.clone()))));
                if only_acgt(rc) {
                    let (s, f, sc) = self.me.get_max(rc, win, five)?;
                    ref_seq = s.clone();
                    out.push((format!("MES-SWA_{name}_ref_seq"), R::Text(s)));
                    out.push((format!("MES-SWA_{name}_ref_frame"), R::Text(f.map(|x| x.to_string()))));
                    out.push((format!("MES-SWA_{name}_ref"), R::Score(sc)));
                }
            }
            if let Some(ac) = &ac {
                out.push((format!("MES-SWA_{name}_alt_context"), R::Text(Some(ac.clone()))));
                if only_acgt(ac) {
                    let (s, f, sc) = self.me.get_max(ac, win, five)?;
                    out.push((format!("MES-SWA_{name}_alt_seq"), R::Text(s)));
                    out.push((format!("MES-SWA_{name}_alt_frame"), R::Text(f.map(|x| x.to_string()))));
                    out.push((format!("MES-SWA_{name}_alt"), R::Score(sc)));
                    if let Some(mut comp) = ref_seq.clone() {
                        if snv {
                            if let (Some(rc), Some(f)) = (&rc, f) {
                                comp = rc.get(f - 1..(f - 1 + win).min(rc.len())).unwrap_or("").to_string();
                            }
                        }
                        let cs = if five { self.me.score5(&comp)? } else { self.me.score3(&comp)? };
                        out.push((format!("MES-SWA_{name}_ref_comp_seq"), R::Text(Some(comp))));
                        out.push((format!("MES-SWA_{name}_ref_comp"), R::Score(Some(cs))));
                        out.push((format!("MES-SWA_{name}_diff"), R::Score(Some(cs - sc.unwrap_or(0.0)))));
                    }
                }
            }
        }
        Ok(())
    }

    fn run_ncss(&self, p: &Pctx, t: &crate::transcript::Transcript, out: &mut Vec<(String, R)>) -> Result<(), String> {
        let (vs, ve) = (p.vf.start, p.vf.end);
        let st = t.strand;
        let ov = |s: i64, e: i64| ve >= s && vs <= e;
        let mut push = |me: &MaxEnt, key: &str, seq: Option<String>, five: bool| -> Result<(), String> {
            if let Some(s) = seq {
                let sc = if only_acgt(&s) { Some(if five { me.score5(&s)? } else { me.score3(&s)? }) } else { None };
                out.push((format!("{key}_seq"), R::Text(Some(s))));
                if let Some(sc) = sc {
                    out.push((key.to_string(), R::Score(Some(sc))));
                }
            }
            Ok(())
        };
        // (start, end) of a splice site sequence, on the transcript strand
        let intron_donor = |i: &crate::transcript::Intron| if st > 0 { (i.start - 3, i.start + 5) } else { (i.end - 5, i.end + 3) };
        let intron_acc = |i: &crate::transcript::Intron| if st > 0 { (i.end - 19, i.end + 3) } else { (i.start - 3, i.start + 19) };
        let exon_donor = |e: &crate::transcript::Exon| if st > 0 { (e.end - 2, e.end + 6) } else { (e.start - 6, e.start + 2) };
        let exon_acc = |e: &crate::transcript::Exon| if st > 0 { (e.start - 20, e.start + 2) } else { (e.end - 2, e.end + 20) };
        let sl = |(s, e): (i64, i64)| Self::slice(p, s, e, st);
        // intron_number: the introns overlapping the VF (of those within 3 bp)
        let intron = t.introns.iter().filter(|i| i.start <= i.end).find(|i| ov(i.start, i.end));
        let exon = t.exons.iter().position(|e| ov(e.start, e.end));
        if let Some(i) = intron {
            let n = i.number;
            let total = t.introns.len();
            let idx = n - 1;
            push(&self.me, "MES-NCSS_upstream_donor", sl(intron_donor(&t.introns[idx])), true)?;
            push(&self.me, "MES-NCSS_downstream_acceptor", sl(intron_acc(&t.introns[idx])), false)?;
            if n != 1 {
                push(&self.me, "MES-NCSS_upstream_acceptor", sl(intron_acc(&t.introns[idx - 1])), false)?;
            }
            if n != total {
                push(&self.me, "MES-NCSS_downstream_donor", sl(intron_donor(&t.introns[idx + 1])), true)?;
            }
        } else if let Some(idx) = exon {
            let n = idx + 1;
            let total = t.exons.len();
            if n != 1 {
                push(&self.me, "MES-NCSS_upstream_donor", sl(exon_donor(&t.exons[idx - 1])), true)?;
                push(&self.me, "MES-NCSS_upstream_acceptor", sl(exon_acc(&t.exons[idx])), false)?;
            }
            if n != total {
                push(&self.me, "MES-NCSS_downstream_donor", sl(exon_donor(&t.exons[idx])), true)?;
                push(&self.me, "MES-NCSS_downstream_acceptor", sl(exon_acc(&t.exons[idx + 1])), false)?;
            }
        }
        Ok(())
    }
}

impl Plugin for MaxEntScan {
    fn name(&self) -> &str {
        "MaxEntScan"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h: Vec<(String, String)> = Vec::new();
        let mut add = |l: &[(&str, &str)]| h.extend(l.iter().map(|(k, d)| (k.to_string(), d.to_string())));
        add(MES_SCORES);
        if self.verbose {
            add(MES_SEQS);
        }
        if self.swa {
            add(SWA_SCORES);
            if self.verbose {
                add(SWA_SEQS);
            }
        }
        if self.ncss {
            add(NCSS_SCORES);
            if self.verbose {
                add(NCSS_SEQS);
            }
        }
        h
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let mut res: Vec<(String, R)> = Vec::new();
        let r = (|| -> Result<(), String> {
            self.run_mes(p, t, &mut res)?;
            if self.swa {
                self.run_swa(p, t, &mut res)?;
            }
            if self.ncss {
                self.run_ncss(p, t, &mut res)?;
            }
            Ok(())
        })();
        if let Err(e) = r {
            return Out::Die(e);
        }
        let mut scores: Vec<&str> = MES_SCORES.iter().map(|x| x.0).collect();
        if self.swa {
            scores.extend(SWA_SCORES.iter().map(|x| x.0));
        }
        if self.ncss {
            scores.extend(NCSS_SCORES.iter().map(|x| x.0));
        }
        let mut out = Vec::new();
        for (k, v) in res {
            let is_score = scores.contains(&k.as_str());
            match v {
                R::Score(s) if is_score => out.push((k, V::S(fmt3(s)))),
                R::Text(t) if self.verbose && !is_score => out.push((k, t.map(V::S).unwrap_or(V::Undef))),
                _ => {}
            }
        }
        Out::Fields(out)
    }
}
