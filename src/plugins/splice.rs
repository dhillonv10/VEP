//! Splicing predictions: SpliceAI.

use super::scores::ScoreRec;
use super::tabixdata::{TabixFile, TabixSource};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("SpliceAI", spliceai)]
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
