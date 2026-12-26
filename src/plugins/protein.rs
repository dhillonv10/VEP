//! Protein level plugins: Downstream.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("Downstream", downstream)]
}

/// The TVA's feature_seq: the allele on the transcript strand ('' for a
/// deletion).
pub fn tva_feature_seq(p: &Pctx, tr_strand: i64) -> String {
    let a = p.a.allele.clone();
    if a == "-" {
        return String::new();
    }
    // the allele on the forward strand, then the transcript's
    let mut fwd = if p.vf.strand < 0 { crate::seq::revcomp(&a) } else { a };
    // once shifted (--shift_3prime, or shift_feature_seqs from the HGVS
    // protein notation) the feature_seq is the 3' shifted allele, as the
    // consequence engine uses it
    if let Some(sh) = p.a.shift.as_ref().filter(|s| s.length != 0 && !s.shifted_allele.is_empty()) {
        if p.oc.shift_3prime || p.a.r.allele_override.is_some() {
            if !(tr_strand == -1 && sh.length > fwd.len() as i64) {
                fwd = sh.shifted_allele.clone();
            }
        }
    }
    if tr_strand < 0 { crate::seq::revcomp(&fwd) } else { fwd }
}

/// Perl 4-argument substr on a string (positions in bytes), as an lvalue.
fn substr_replace(s: &mut String, off: i64, len: i64, with: &str) -> bool {
    let n = s.len() as i64;
    if off > n || off < 0 {
        return false;
    }
    let end = (off + len.max(0)).min(n);
    s.replace_range(off as usize..end as usize, with);
    true
}

// ------------------------------------------------------------ Downstream

struct Downstream;

fn downstream(cfg: &Config, _: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if cfg.on("offline") && cfg.s("fasta").is_none() {
        return Err("ERROR: cannot function in offline mode without a FASTA file\n".into());
    }
    Ok(Box::new(Downstream))
}

impl Plugin for Downstream {
    fn name(&self) -> &str {
        "Downstream"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("DownstreamProtein".into(), "Predicted downstream translation for frameshift mutations".into()),
            ("ProteinLengthChange".into(), "Predicted change in protein product length".into()),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("frameshift_variant") || p.terms().any(|t| t.contains("splice")) {
            return Out::none();
        }
        let Some((c, ti)) = p.tr else { return Out::none() };
        let t = &c.index.transcripts[ti];
        let sq = c.tr_seqs(ti);
        let mut cds = sq.translateable.clone();
        let (Some(start), Some(end)) = (p.a.r.cds_start, p.a.r.cds_end) else { return Out::none() };
        let fs = tva_feature_seq(p, t.strand);
        if !substr_replace(&mut cds, start - 1, end - start + 1, &fs) {
            return Out::Die("substr outside of string".into());
        }
        let low = start.min(end);
        let lcc = low - low % 3;
        let lcc_u = lcc.max(0) as usize;
        let down = cds.get(lcc_u.min(cds.len())..).unwrap_or("").to_string();
        // Transcript::three_prime_utr reads the spliced sequence (not the
        // _variation_effect_feature_cache copy)
        let utr3 = match &t.coding {
            Some(cd) => sq.spliced.get(cd.cdna_coding_end.max(0) as usize..).unwrap_or("").to_string(),
            None => String::new(),
        };
        let codon_seq = format!("{down}{utr3}");
        let full = format!("{}{}", cds.get(..lcc_u.min(cds.len())).unwrap_or(""), codon_seq);
        let tr = |s: &str| {
            let mut p = crate::seq::translate(t.codon_table, &s.to_uppercase());
            if let Some(i) = p.find('*') {
                p.truncate(i);
            }
            p
        };
        let new_pep = tr(&codon_seq);
        let with_var = tr(&full);
        let plen = sq.peptide.as_deref().map(|s| s.len()).unwrap_or(0) as i64;
        Out::Fields(vec![
            ("DownstreamProtein".into(), V::S(new_pep)),
            ("ProteinLengthChange".into(), V::S((with_var.len() as i64 - plen).to_string())),
        ])
    }
}
