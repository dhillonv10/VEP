//! Regulatory features from the cache's `_reg` files
//! (AnnotationSource::Cache::RegFeat, AnnotationType::RegFeat) and their
//! consequences (RegulatoryFeatureVariationAllele).

use crate::effects::Csq;
use crate::storable::{self, Id, Store};
use flate2::read::MultiGzDecoder;
use std::io::Read;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct RegFeature {
    pub stable_id: String,
    pub db_id: i64,
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    /// `_vep_feature_type`: RegulatoryFeature or MotifFeature
    pub kind: String,
    /// feature_type (promoter, enhancer, ...), or its so_name
    pub feature_type: Option<String>,
    /// cell type -> activity, in key order
    pub cell_types: Vec<(String, String)>,
    /// position in the loaded feature list (cache region and file order)
    pub ord: usize,
    /// (cache region, index in its file) of every file holding the feature
    pub occ: Vec<(i64, usize)>,
    /// a motif feature's binding matrix (from the regulation database)
    pub matrix: Option<std::sync::Arc<BindingMatrix>>,
    /// a feature_type object without so_name (regulation database): the
    /// BIOTYPE key is set, to undef
    pub biotype_undef: bool,
}

/// Bio::EnsEMBL::Funcgen::BindingMatrix, with what VEP derives from its
/// frequencies (Converter: probabilities with pseudocount 0.1, weights
/// against an even background, information content).
#[derive(Debug)]
pub struct BindingMatrix {
    pub stable_id: String,
    /// display names of the associated transcription factor complexes
    pub tfs: Vec<String>,
    /// weights by position (from 1), A C G T
    weights: Vec<[f64; 4]>,
    min_score: f64,
    max_score: f64,
    /// is_position_informative (default threshold 1.5), by position
    informative: Vec<bool>,
}

fn log2(n: f64) -> f64 {
    n.ln() / 2f64.ln()
}

fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

impl BindingMatrix {
    /// `freqs`: position -> frequencies of A C G T (a missing one counts
    /// as 0, as Perl's undef does). The length is the number of positions.
    pub fn new(stable_id: String, freqs: &std::collections::BTreeMap<i64, [f64; 4]>, tfs: Vec<String>) -> BindingMatrix {
        let len = freqs.len() as i64;
        let (mut weights, mut informative) = (Vec::new(), Vec::new());
        let (mut min_score, mut max_score) = (0.0, 0.0);
        for pos in 1..=len {
            let f = freqs.get(&pos).copied().unwrap_or([0.0; 4]);
            let mut sum = 0.0;
            for x in f {
                sum += x;
            }
            let p: Vec<f64> = f.iter().map(|x| (x + 0.1) / (sum + 4.0 * 0.1)).collect();
            let w = [log2(p[0] / 0.25), log2(p[1] / 0.25), log2(p[2] / 0.25), log2(p[3] / 0.25)];
            min_score += w.iter().cloned().fold(f64::INFINITY, f64::min);
            max_score += w.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            weights.push(w);
            let mut h = 0.0;
            for &x in &p {
                h -= x * log2(x);
            }
            let ic = 2.0 - h;
            let mut bits = 0.0;
            for &x in &p {
                bits += x * ic;
            }
            informative.push(bits > 1.5);
        }
        BindingMatrix { stable_id, tfs, weights, min_score, max_score, informative }
    }

    pub fn len(&self) -> i64 {
        self.weights.len() as i64
    }

    pub fn is_empty(&self) -> bool {
        self.weights.is_empty()
    }

    /// relative_sequence_similarity_score; None where Perl throws (a
    /// sequence of the wrong length or with other bases than ACGT)
    pub fn relative_score(&self, seq: &[u8]) -> Option<f64> {
        if seq.len() != self.weights.len() {
            return None;
        }
        let mut score = 0.0;
        for (i, &b) in seq.iter().enumerate() {
            score += self.weights[i][base_index(b.to_ascii_uppercase())?];
        }
        Some((score - self.min_score) / (self.max_score - self.min_score))
    }

    pub fn is_position_informative(&self, pos: i64) -> bool {
        pos >= 1 && self.informative.get(pos as usize - 1).copied().unwrap_or(false)
    }
}

/// MotifFeatureVariationAllele's MOTIF_POS, HIGH_INF_POS and
/// MOTIF_SCORE_CHANGE for one allele.
#[derive(Debug, Default, Clone)]
pub struct MotifAllele {
    pub motif_start: Option<i64>,
    pub informative: bool,
    pub delta: Option<f64>,
}

/// `allele`/`ref_allele`: the variant's allele sequences on its own
/// strand; `mf_seq`: the motif feature's sequence on the feature strand.
pub fn motif_allele(vs: i64, ve: i64, vf_strand: i64, allele: &str, ref_allele: &str, f: &RegFeature, m: &BindingMatrix, mf_seq: &[u8]) -> MotifAllele {
    let mf_len = f.end - f.start + 1;
    let motif_start = {
        let mut x = vs - f.start + 1;
        if f.strand < 0 {
            x = m.len() - x + 1;
        }
        Some(x).filter(|&x| x <= mf_len && x >= 1)
    };
    let motif_end = {
        let mut x = ve - f.start + 1;
        if f.strand < 0 {
            x = m.len() - x + 1;
        }
        Some(x).filter(|&x| x >= 1)
    };
    let informative = vs == ve && allele != "-" && motif_start.is_some_and(|s| s >= 1 && s <= mf_len && m.is_position_informative(s));
    // feature_seq: the allele on the feature's strand
    let feature_seq = |s: &str| if vf_strand != f.strand && s != "-" { crate::seq::revcomp(s) } else { s.to_string() };
    let (mut a, r) = (feature_seq(allele), feature_seq(ref_allele));
    let delta = (|| {
        if a == "-" || r == "-" || a.len() != r.len() {
            return None;
        }
        let (mut s, mut e) = (motif_start?, motif_end?);
        let len = mf_seq.len() as i64;
        if s < 1 {
            a = a.get((1 - s) as usize..).unwrap_or("").to_string();
            s = 1;
        }
        if e > len {
            a = a.get(..((len - s + 1).max(0) as usize).min(a.len())).unwrap_or("").to_string();
            e = len;
        }
        let _ = e;
        if a.len() as i64 > mf_len {
            return None;
        }
        let ref_aff = m.relative_score(mf_seq)?;
        let mut v = mf_seq.to_vec();
        let off = (s - 1) as usize;
        if off > v.len() {
            return None;
        }
        let end = (off + a.len()).min(v.len());
        v.splice(off..end, a.bytes());
        if v.len() != mf_seq.len() {
            return None;
        }
        Some(m.relative_score(&v)? - ref_aff)
    })();
    MotifAllele { motif_start, informative, delta }
}

/// The TFBS term of a regulatory consequence (the predicates are shared).
pub fn motif_csq(c: Csq) -> Csq {
    match c {
        Csq::RegulatoryAblation => Csq::TfbsAblation,
        Csq::RegulatoryAmplification => Csq::TfbsAmplification,
        Csq::RegulatoryRegion => Csq::TfBindingSite,
        x => x,
    }
}

impl RegFeature {
    pub fn is_motif(&self) -> bool {
        self.kind == "MotifFeature"
    }

    /// OutputFactory::get_cell_types
    pub fn cell_types_for(&self, wanted: &[String]) -> Vec<String> {
        wanted
            .iter()
            .filter_map(|ct| {
                let v = self.cell_types.iter().find(|(k, _)| k == ct).map(|(_, v)| v.as_str())?;
                if !crate::perl::truthy(Some(v)) {
                    return None;
                }
                let s = format!("{ct}:{v}");
                Some(s.split_whitespace().collect::<Vec<_>>().join("_"))
            })
            .collect()
    }
}

/// Regulatory features of one chromosome, sorted by start.
#[derive(Default)]
pub struct RegIndex {
    pub feats: Vec<RegFeature>,
    max_len: i64,
}

impl RegIndex {
    pub fn new(mut feats: Vec<RegFeature>) -> RegIndex {
        for (i, f) in feats.iter_mut().enumerate() {
            f.ord = i;
        }
        feats.sort_by(|a, b| a.start.cmp(&b.start).then(a.end.cmp(&b.end)));
        let max_len = feats.iter().map(|f| f.end - f.start + 1).max().unwrap_or(0);
        RegIndex { feats, max_len }
    }

    /// Features for which InputBuffer::get_overlapping_vfs(start, end)
    /// returns a variant at [vs, ve] (either coordinate pair).
    pub fn overlapping(&self, coords: &[(i64, i64)]) -> Vec<usize> {
        let lo = coords.iter().map(|c| c.0.min(c.1)).min().unwrap_or(0);
        let hi = coords.iter().map(|c| c.0.max(c.1)).max().unwrap_or(0);
        let first = self.feats.partition_point(|f| f.start < lo - self.max_len - 1);
        let mut out = Vec::new();
        for (i, f) in self.feats.iter().enumerate().skip(first) {
            if f.start > hi + 1 {
                break;
            }
            let (s, e) = (f.start.min(f.end), f.start.max(f.end));
            if coords.iter().any(|&(vs, ve)| ve >= s && vs <= e) {
                out.push(i);
            }
        }
        out
    }
}

fn opt_str(st: &Store, id: Id, key: &str) -> Option<String> {
    st.get(id, key).and_then(|v| st.str(st.deref(v)))
}

/// Features of one `_reg` file (deserialized_obj_to_features): per
/// chromosome, types in reverse sorted order.
pub fn load_reg_file(p: &Path) -> Result<Vec<RegFeature>, String> {
    let Ok(f) = std::fs::File::open(p) else { return Ok(vec![]) };
    let mut buf = Vec::new();
    MultiGzDecoder::new(std::io::BufReader::new(f))
        .read_to_end(&mut buf)
        .map_err(|e| format!("ERROR: Could not read cache file {}: {e}", p.display()))?;
    let st = storable::parse(&buf).map_err(|e| format!("ERROR: Could not parse cache file {}: {e}", p.display()))?;
    let mut out = Vec::new();
    let Some(h) = st.hash(st.root) else { return Ok(out) };
    for (_, v) in h {
        let Some(types) = st.hash(st.deref(*v)) else { continue };
        let mut types: Vec<(String, Id)> = types.iter().map(|(k, v)| (String::from_utf8_lossy(k).into_owned(), *v)).collect();
        types.sort_by(|a, b| b.0.cmp(&a.0));
        for (ty, arr) in types {
            let Some(arr) = st.array(st.deref(arr)) else { continue };
            for &f in arr {
                let f = st.deref(f);
                let (Some(start), Some(end)) = (st.get_int(f, "start"), st.get_int(f, "end")) else { continue };
                let feature_type = match st.get(f, "feature_type") {
                    Some(ft) => {
                        let d = st.deref(ft);
                        if st.hash(d).is_some() {
                            opt_str(&st, d, "so_name")
                        } else {
                            st.str(d)
                        }
                    }
                    None => None,
                };
                let mut cell_types = Vec::new();
                if let Some(ct) = st.get(f, "cell_types").and_then(|c| st.hash(st.deref(c))) {
                    for (k, v) in ct {
                        cell_types.push((String::from_utf8_lossy(k).into_owned(), st.str(st.deref(*v)).unwrap_or_default()));
                    }
                }
                out.push(RegFeature {
                    stable_id: opt_str(&st, f, "stable_id").unwrap_or_default(),
                    db_id: st.get_int(f, "dbID").unwrap_or(0),
                    start,
                    end,
                    strand: st.get_int(f, "strand").unwrap_or(0),
                    kind: opt_str(&st, f, "_vep_feature_type").unwrap_or_else(|| ty.clone()),
                    feature_type,
                    cell_types,
                    ord: 0,
                    occ: vec![],
                    matrix: None,
                    biotype_undef: false,
                });
            }
        }
    }
    Ok(out)
}

/// merge_features: unique by type and dbID, first seen wins (keeping where
/// the others were found).
pub fn merge(feats: impl IntoIterator<Item = RegFeature>) -> Vec<RegFeature> {
    let mut seen: std::collections::HashMap<(String, i64), usize> = std::collections::HashMap::new();
    let mut out: Vec<RegFeature> = Vec::new();
    for f in feats {
        match seen.get(&(f.kind.clone(), f.db_id)) {
            Some(&i) => {
                let occ = f.occ;
                out[i].occ.extend(occ);
            }
            None => {
                seen.insert((f.kind.clone(), f.db_id), out.len());
                out.push(f);
            }
        }
    }
    out
}

/// The order AnnotationSource::get_all_features_by_InputBuffer returns a
/// feature in: regions still in memory first, then those read from disk,
/// each in the buffer's region order, then file order.
pub fn buffer_order(f: &RegFeature, rank: Option<&std::collections::HashMap<i64, usize>>) -> (usize, usize) {
    let Some(rank) = rank else { return (0, f.ord) };
    f.occ.iter().map(|&(r, i)| (rank.get(&r).copied().unwrap_or(usize::MAX), i)).min().unwrap_or((usize::MAX, f.ord))
}

/// Consequences of a sequence variant allele on a regulatory feature:
/// regulatory_region_ablation / _amplification / _variant (all tier 2).
pub fn small_consequences(vs: i64, ve: i64, ref_seq: &str, alt_seq: &str, f: &RegFeature) -> Vec<Csq> {
    let strip = |s: &str| if s == "-" { String::new() } else { s.to_string() };
    let (r, a) = (strip(ref_seq), strip(alt_seq));
    let ref_len = ve - vs + 1;
    let alt_len = a.len() as i64;
    let complete = vs <= f.start && ve >= f.end;
    let within = ve >= f.start && vs <= f.end;
    let mut out = Vec::new();
    // feature_ablation: complete overlap and a deletion
    if ref_len > alt_len && complete && !r.is_empty() && (a.is_empty() || a.len() < r.len()) {
        out.push(Csq::RegulatoryAblation);
    }
    // feature_amplification: complete overlap and a copy number gain
    if ref_len < alt_len && complete && is_gain(&r, &a) {
        out.push(Csq::RegulatoryAmplification);
    }
    if within {
        out.push(Csq::RegulatoryRegion);
    }
    if out.is_empty() {
        out.push(Csq::Intergenic);
    }
    out
}

/// copy_number_gain for sequence alleles: tandem_repeat (a sequence
/// variant's class is never a duplication or a gain)
fn is_gain(r: &str, a: &str) -> bool {
    if r.is_empty() || a.is_empty() || a.len() <= r.len() {
        return false;
    }
    a.len() % r.len() == 0 && a == r.repeat(a.len() / r.len())
}

/// Consequences of a structural variant allele (breakend `a`) on a
/// regulatory feature: tier 2 ablation / amplification / variant, else
/// tier 3 feature_truncation (feature_elongation needs within_feature).
pub fn sv_consequences(vs: i64, ve: i64, c: &crate::effects::SvClass, a: &crate::effects::SvAllele, f: &RegFeature) -> Vec<Csq> {
    let complete = vs <= f.start && ve >= f.end;
    let within = ve >= f.start && vs <= f.end;
    let mut out = Vec::new();
    if c.del_pred && complete && c.deletion {
        out.push(Csq::RegulatoryAblation);
    }
    if c.ins_pred && complete && c.copy_number_gain {
        out.push(Csq::RegulatoryAmplification);
    }
    if within {
        out.push(Csq::RegulatoryRegion);
    }
    if out.is_empty() && c.bp_pred && c.breakpoint && a.same_chr && a.end >= f.start && a.start <= f.end {
        out.push(Csq::FeatureTruncation);
    }
    if out.is_empty() {
        out.push(Csq::Intergenic);
    }
    out
}
