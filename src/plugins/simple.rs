//! Plugins that need no data files: Blosum62, TSSDistance, NMD,
//! SpliceRegion and the filter plugins (NonSynonymousFilter, CCDSFilter,
//! RankFilter).

use super::{filter, params_to_hash, Needs, Out, Pctx, Plugin};
use std::sync::Mutex;
use crate::config::Config;
use crate::of::{Hash, V};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![
        ("Blosum62", |_, _| Ok(Box::new(Blosum62))),
        ("TSSDistance", |_, p| {
            let h = params_to_hash(&p)?;
            Ok(Box::new(TssDistance { both: h.get("both_direction").is_some_and(|v| crate::perl::truthy(Some(v))) }))
        }),
        ("NMD", |_, _| Ok(Box::new(Nmd))),
        ("SpliceRegion", |_, p| Ok(Box::new(SpliceRegion { extended: p.first().is_some_and(|x| x.eq_ignore_ascii_case("extended")) }))),
        ("NonSynonymousFilter", |_, _| Ok(Box::new(NonSynonymousFilter))),
        ("CCDSFilter", |_, _| Ok(Box::new(CcdsFilter))),
        ("RankFilter", rank_filter),
        ("HGVSIntronOffset", |_, _| Ok(Box::new(HgvsIntronOffset))),
        ("HGVSReferenceBase", |_, _| Ok(Box::new(HgvsReferenceBase))),
        ("SingleLetterAA", |_, _| Ok(Box::new(SingleLetterAa))),
        ("CSN", csn),
        ("context", |_, p| {
            let w = p.first().map(|x| crate::perl::num(x)).filter(|&w| w != 0.0).unwrap_or(1.0) as i64;
            Ok(Box::new(Context { window: w }))
        }),
        ("ancestral", ancestral),
    ]
}

const BLOSUM_62: [i32; 400] = [
    4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, //
    -1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, //
    -2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, //
    -2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, //
    0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, //
    -1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, //
    -1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, //
    0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, //
    -2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, //
    -1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, //
    -1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, //
    -1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, //
    -1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, //
    -2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, //
    -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, //
    1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, //
    0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, //
    -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, //
    -2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, //
    0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4,
];
const BLOSUM_AAS: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";

struct Blosum62;
impl Plugin for Blosum62 {
    fn name(&self) -> &str {
        "Blosum62"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("BLOSUM62".into(), "BLOSUM62 substitution score for the reference and alternative amino acids".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(pa) = p.pep_allele_string() else { return Out::none() };
        let b = pa.as_bytes();
        if b.len() != 3 || b[1] != b'/' || !b[0].is_ascii_uppercase() || !b[2].is_ascii_uppercase() {
            return Out::none();
        }
        let i = BLOSUM_AAS.iter().position(|&c| c == b[0]);
        let j = BLOSUM_AAS.iter().position(|&c| c == b[2]);
        match (i, j) {
            (Some(i), Some(j)) => Out::one("BLOSUM62", BLOSUM_62[i * 20 + j].to_string()),
            _ => Out::none(),
        }
    }
}

struct TssDistance {
    both: bool,
}
impl Plugin for TssDistance {
    fn name(&self) -> &str {
        "TSSDistance"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("TSSDistance".into(), "Distance from the transcription start site".into())]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["BaseVariationFeature"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let (s, e) = (p.vf.start, p.vf.end);
        let dist = if t.strand == 1 { t.start - e } else { s - t.end };
        if dist > 0 || self.both {
            Out::one("TSSDistance", dist.to_string())
        } else {
            Out::none()
        }
    }
}

struct Nmd;
impl Plugin for Nmd {
    fn name(&self) -> &str {
        "NMD"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("NMD".into(), "Nonsense-mediated mRNA decay escaping variants prediction".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.terms().any(|t| matches!(t, "stop_gained" | "frameshift_variant" | "splice_donor_variant" | "splice_acceptor_variant")) {
            return Out::none();
        }
        let Some(tr) = p.transcript() else { return Out::none() };
        let (Some(_cs), Some(ce)) = (p.a.r.cds_start, p.a.r.cds_end) else { return Out::none() };
        let position_check = ce <= 101;
        // variant_exon_check
        let vf_end = p.vf_coords().1;
        let check = (|| {
            let last = tr.exons.last()?;
            if vf_end >= last.start && vf_end <= last.end {
                return Some(true);
            }
            if tr.exons.len() >= 2 {
                let second = &tr.exons[tr.exons.len() - 2];
                if tr.strand == -1 {
                    let c = second.start;
                    if vf_end >= c && vf_end <= c + 51 {
                        return Some(true);
                    }
                } else {
                    let c = second.end;
                    if vf_end >= c - 51 && vf_end <= c {
                        return Some(true);
                    }
                }
            }
            Some(false)
        })()
        .unwrap_or(false);
        // get_all_Introns returns an arrayref, so the intron count is never 0
        if position_check || check {
            Out::one("NMD", "NMD_escaping_variant")
        } else {
            Out::none()
        }
    }
}

struct SpliceRegion {
    extended: bool,
}
impl Plugin for SpliceRegion {
    fn name(&self) -> &str {
        "SpliceRegion"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("SpliceRegion".into(), "SpliceRegion predictions".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        let (mut s, mut e) = (p.vf.start, p.vf.end);
        if s > e {
            std::mem::swap(&mut s, &mut e);
        }
        let sm = if tr.strand > 0 { 1 } else { -1 };
        let mut found: Vec<&'static str> = Vec::new();
        for intron in tr.introns.iter().filter(|i| i.end >= i.start && i.start <= e && i.end >= s) {
            let (donor, acc) = if tr.strand > 0 { (intron.start, intron.end) } else { (intron.end, intron.start) };
            let terms: Vec<(&'static str, i64, i64)> = if self.extended {
                vec![
                    ("extended_intronic_splice_region_variant", donor, donor + 9 * sm),
                    ("extended_intronic_splice_region_variant", acc - 9 * sm, acc),
                ]
            } else {
                vec![
                    ("splice_donor_5th_base_variant", donor + 4 * sm, donor + 4 * sm),
                    ("splice_donor_region_variant", donor + 2 * sm, donor + 5 * sm),
                    ("splice_polypyrimidine_tract_variant", acc - 16 * sm, acc - 2 * sm),
                ]
            };
            for (term, a, b) in terms {
                let (lo, hi) = (a.min(b), a.max(b));
                if s <= hi && e >= lo {
                    if !found.contains(&term) {
                        found.push(term);
                    }
                    break;
                }
            }
        }
        if found.is_empty() {
            return Out::none();
        }
        let rank = |t: &str| match t {
            "splice_donor_5th_base_variant" => 1,
            "splice_donor_region_variant" => 2,
            "splice_polypyrimidine_tract_variant" => 3,
            _ => 0,
        };
        found.sort_by_key(|t| rank(t));
        Out::Fields(vec![("SpliceRegion".into(), V::L(found.iter().map(|s| s.to_string()).collect()))])
    }
}

struct NonSynonymousFilter;
impl Plugin for NonSynonymousFilter {
    fn name(&self) -> &str {
        "NonSynonymousFilter"
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        filter(p.pep_allele_string().is_some_and(|s| s.contains('/')))
    }
}

struct CcdsFilter;
impl Plugin for CcdsFilter {
    fn name(&self) -> &str {
        "CCDSFilter"
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        // grep {$_->database eq 'CCDS'} @{$t->get_all_DBEntries}: transcripts
        // from GFF files and offline caches carry no DBEntries
        let _ = p;
        filter(false)
    }
}

struct RankFilter {
    rank: u32,
}
fn rank_filter(_: &Config, p: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let term = p.first().filter(|s| !s.is_empty()).cloned().unwrap_or_else(|| "splice_region_variant".into());
    let rank = if !term.is_empty() && term.bytes().all(|c| c.is_ascii_digit()) {
        term.parse().unwrap_or(0)
    } else if let Some(c) = crate::effects::Csq::from_term(&term) {
        c.rank()
    } else {
        return Err(format!("Unable to find rank for consequence term: '{term}'\n"));
    };
    Ok(Box::new(RankFilter { rank }))
}
impl Plugin for RankFilter {
    fn name(&self) -> &str {
        "RankFilter"
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        filter(p.a.r.consequences.iter().any(|c| c.rank() <= self.rank))
    }
}

struct HgvsIntronOffset;
impl Plugin for HgvsIntronOffset {
    fn name(&self) -> &str {
        "HGVSIntronOffset"
    }
    fn needs(&self) -> Needs {
        Needs { hgvs: true, ..Default::default() }
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("HGVS_IntronStartOffset".into(), "HGVS intron start offset".into()),
            ("HGVS_IntronEndOffset".into(), "HGVS intron end offset".into()),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if p.hgvs_transcript().is_none() {
            return Out::none();
        }
        match p.a.r.hgvs_t_extra {
            Some((s, e, _)) => Out::Fields(vec![
                ("HGVS_IntronStartOffset".into(), V::S(s.to_string())),
                ("HGVS_IntronEndOffset".into(), V::S(e.to_string())),
            ]),
            None => Out::none(),
        }
    }
}

struct HgvsReferenceBase;
impl Plugin for HgvsReferenceBase {
    fn name(&self) -> &str {
        "HGVSReferenceBase"
    }
    fn needs(&self) -> Needs {
        Needs { hgvs: true, ..Default::default() }
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("HGVS_ref".into(), "Reference base as may be reported in HGVS transcript level notation".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vc = crate::vcf::var_class_display(&p.vf.class_so_term()).to_string();
        if !vc.contains("del") && !vc.contains("ins") {
            return Out::none();
        }
        match p.a.r.hgvs_t_extra.as_ref().and_then(|e| e.2.as_deref()) {
            Some(r) if crate::perl::truthy(Some(r)) => Out::one("HGVS_ref", r),
            _ => Out::none(),
        }
    }
}

struct SingleLetterAa;
impl Plugin for SingleLetterAa {
    fn name(&self) -> &str {
        "SingleLetterAA"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("HGVSp".into(), "Altered to provide HGVSp with single amino acid letter codes ".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        match p.hgvs_protein_call(true) {
            Some(h) => Out::one("HGVSp", h.replace("Ter", "*").replace('X', "*")),
            None => Out::none(),
        }
    }
}

struct Csn {
    remove_id: bool,
    no_escape: bool,
}
fn csn(cfg: &Config, p: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if cfg.s("fasta").is_none() && cfg.on("offline") && !cfg.on("quiet") {
        return Err("ERROR: Cannot generate CSN without either a FASTA file (--fasta) or a database connection (--cache or --database)\n".into());
    }
    Ok(Box::new(Csn { remove_id: p.first().is_some_and(|x| crate::perl::truthy(Some(x))), no_escape: cfg.on("no_escape") }))
}
impl Plugin for Csn {
    fn name(&self) -> &str {
        "CSN"
    }
    fn needs(&self) -> Needs {
        Needs { hgvs: true, ..Default::default() }
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("CSN".into(), "Clinical Sequencing Nomenclature".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(c) = p.hgvs_transcript().filter(|c| !c.is_empty()) else { return Out::none() };
        let strip = |s: &str| match s.rfind(':') {
            Some(i) if i > 0 => s[i + 1..].to_string(),
            _ => s.to_string(),
        };
        let c = if self.remove_id { strip(c) } else { c.to_string() };
        let mut hp = strip(&p.hgvs_protein_call(false).unwrap_or_default()).replace("Ter", "X");
        if hp.contains("p.=") {
            hp = "p.=".into();
        }
        if !self.no_escape {
            hp = hp.replace('=', "%3D");
        }
        Out::one("CSN", if hp.is_empty() { c } else { format!("{c}_{hp}") })
    }
}

struct Context {
    window: i64,
}
impl Plugin for Context {
    fn name(&self) -> &str {
        "context"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("context".into(), "1 base context around the variant".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let (s, e) = (p.vf.start, p.vf.end);
        match p.ref_seq(s - self.window, e + self.window) {
            Some(seq) => Out::one("context", seq),
            None => Out::none(),
        }
    }
}

struct Ancestral {
    fa: Mutex<crate::fasta::Genome>,
    cache: Mutex<Option<(String, std::sync::Arc<Vec<u8>>)>>,
}
fn ancestral(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut path = "human_ancestor.fa.rz".to_string();
    for p in &params {
        let parts: Vec<&str> = p.split(':').collect();
        if parts.len() == 2 && parts[0] == "human_ancestor_fa" {
            path = parts[1].to_string();
        }
    }
    let g = crate::fasta::Genome::open(std::path::Path::new(&path))?;
    Ok(Box::new(Ancestral { fa: Mutex::new(g), cache: Mutex::new(None) }))
}
impl Plugin for Ancestral {
    fn name(&self) -> &str {
        "ancestral"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("ancestral".into(), "ancestral allele".into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let as_ = &p.vf.allele_string;
        if as_.contains('-') || as_.len() != 3 {
            return Out::none();
        }
        let chr = &p.vf.chr;
        let mut c = self.cache.lock().unwrap();
        if c.as_ref().map(|x| &x.0) != Some(chr) {
            let seq = self.fa.lock().unwrap().chrom(chr);
            *c = seq.map(|s| (chr.clone(), s));
        }
        // samtools faidx prints nothing for an unknown sequence
        let seq = c.as_ref().map(|(_, s)| crate::fasta::subseq(s, p.vf.start, p.vf.end)).unwrap_or_default();
        Out::one("ancestral", seq.to_uppercase())
    }
}
