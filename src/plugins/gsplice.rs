//! GeneSplicer: splice site gains, losses and score changes around the
//! variant, from crate::genesplicer (no external binary).

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::genesplicer::{GeneSplicer, Site};
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("GeneSplicer", gene_splicer)]
}

struct Gs {
    gs: Option<GeneSplicer>,
    context: i64,
}

fn gene_splicer(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if cfg.on("offline") && cfg.s("fasta").is_none() {
        return Err("ERROR: cannot function in offline mode without a FASTA file\n".into());
    }
    let (mut bin, mut training): (Option<String>, Option<String>) = (None, None);
    let mut context = "100".to_string();
    for p in &params {
        if p == "1" {
            continue;
        }
        let mut kv = p.splitn(3, '=');
        let key = kv.next().unwrap_or("");
        let Some(val) = kv.next() else {
            if bin.is_none() {
                bin = Some(p.clone());
            } else if training.is_none() {
                training = Some(p.clone());
            }
            continue;
        };
        match key {
            "binary" => bin = Some(val.to_string()),
            "training" => training = Some(val.to_string()),
            "context" => context = val.to_string(),
            _ => {}
        }
    }
    // the binary is not needed: genesplicer is built in (a binary given
    // is accepted and ignored)
    let _ = bin;
    let Some(dir) = training.filter(|t| crate::perl::truthy(Some(t))) else { return Err("ERROR: training directory not specified\n".into()) };
    if !std::path::Path::new(&dir).is_dir() {
        return Err("ERROR: training directory not found\n".into());
    }
    Ok(Box::new(Gs { gs: GeneSplicer::open(&dir), context: crate::perl::num(&context) as i64 }))
}

/// compare_results: (lost, diff) going from a to b
fn compare(a: &[Site], b: &[Site]) -> (Vec<Site>, Vec<Site>) {
    let (mut lost, mut diff) = (Vec::new(), Vec::new());
    for r in a {
        let m: Vec<&Site> = b.iter().filter(|x| x.end5 == r.end5 && x.end3 == r.end3 && x.kind == r.kind).collect();
        match m.len() {
            0 => lost.push(r.clone()),
            1 => {
                if crate::perl::num(&m[0].score) != crate::perl::num(&r.score) {
                    let mut d = r.clone();
                    d.score = format!("{}-{}", r.score, m[0].score);
                    d.confidence = format!("{}-{}", r.confidence, m[0].confidence);
                    diff.push(d);
                }
            }
            _ => eprintln!("WARNING: Found two matches?"),
        }
    }
    (lost, diff)
}

fn acgt(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b"ACGT".contains(&b))
}

impl Plugin for Gs {
    fn name(&self) -> &str {
        "GeneSplicer"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("GeneSplicer".into(), "GeneSplicer predictions".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let vf = p.vf;
        // Slice::sub_Slice(...)->seq on the variant's chromosome
        let slice = |s: i64, e: i64| -> Option<String> {
            let c = p.ctx.filter(|c| !c.seq.is_empty())?;
            let len = c.seq.len() as i64;
            if s < 1 || s > len || e < s || e > len {
                return None;
            }
            let seq = crate::fasta::subseq(c.seq, s, e);
            Some(if vf.strand < 0 { crate::seq::revcomp(&seq) } else { seq })
        };
        let Some(up) = slice(vf.start - self.context, vf.start - 1) else { return Out::Die("Can't call method \"seq\" on an undefined value".into()) };
        let Some(down) = slice(vf.end + 1, vf.end + self.context) else { return Out::Die("Can't call method \"seq\" on an undefined value".into()) };
        let ref_allele = vf.allele_string.split('/').next().unwrap_or("");
        let mut ref_seq = format!("{up}{ref_allele}{down}");
        if !acgt(&ref_seq) {
            return Out::none();
        }
        let alt = p.a.allele.replace('-', "");
        let mut alt_seq = format!("{up}{alt}{down}");
        if !acgt(&alt_seq) {
            return Out::none();
        }
        if t.strand != vf.strand {
            ref_seq = crate::seq::revcomp(&ref_seq);
            alt_seq = crate::seq::revcomp(&alt_seq);
        }
        let Some(gs) = &self.gs else { return Out::none() };
        let refr = gs.predict(&ref_seq);
        let altr = gs.predict(&alt_seq);
        let (lost_ra, diff_ra) = compare(&refr, &altr);
        let (lost_ar, _) = compare(&altr, &refr);
        let (vs, ve) = (self.context + 1, self.context + (vf.end - vf.start) + 1);
        let overlaps = |s: &Site| ve >= s.end5 && vs <= s.end3;
        let map = |c: i64| (c - self.context) + vf.start - 1;
        let fmt = |gl: &str, s: &Site| format!("{gl}/{}/{}-{}/{}/{}", s.kind, map(s.end5), map(s.end3), s.confidence, s.score);
        let mut out: Vec<String> = Vec::new();
        for (gl, list) in [("loss", &lost_ra), ("gain", &lost_ar), ("diff", &diff_ra)] {
            out.extend(list.iter().filter(|s| overlaps(s)).map(|s| fmt(gl, s)));
        }
        if out.is_empty() {
            out.extend(refr.iter().filter(|s| overlaps(s)).map(|s| fmt("no_change", s)));
        }
        if out.is_empty() {
            return Out::none();
        }
        Out::Fields(vec![("GeneSplicer".into(), V::S(out.join(",")))])
    }
}
