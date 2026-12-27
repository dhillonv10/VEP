//! Input variants (Bio::EnsEMBL::Variation::VariationFeature as VEP builds
//! them) and the shared post-processing in Bio::EnsEMBL::VEP::Parser.

use std::collections::BTreeMap;

/// Breakend / SV information for structural variant input.
#[derive(Clone, Debug, Default)]
pub struct SvInfo {
    pub class_so_term: String,
    pub inner_start: Option<i64>,
    pub outer_start: Option<i64>,
    pub inner_end: Option<i64>,
    pub outer_end: Option<i64>,
    /// Breakend strings and positions (for BND alleles).
    pub breakends: Vec<Breakend>,
    /// A tandem repeat whose alleles the runner expands from the reference.
    pub tandem: Option<Box<TandemReq>>,
}

/// Parser::VCF tandem-repeat input awaiting its reference sequence.
#[derive(Clone, Debug, Default)]
pub struct TandemReq {
    pub typ: String,
    pub info: std::collections::BTreeMap<String, Option<String>>,
}

#[derive(Clone, Debug, Default)]
pub struct Breakend {
    pub string: String,
    pub chr: String,
    pub pos: i64,
    pub inner_first: bool,
    pub inner_second: bool,
    pub allele: Option<String>,
}

#[derive(Clone, Debug, Default)]
pub struct Vf {
    pub chr: String,
    pub original_chr: Option<String>,
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    /// "REF/ALT1/ALT2" (or just "REF" for a non-variant site); for SVs the
    /// raw allele description.
    pub allele_string: String,
    pub variation_name: Option<String>,
    pub original_allele_string: Option<String>,
    pub nontrimmed_allele_string: Option<String>,
    pub original_start: Option<i64>,
    pub original_end: Option<i64>,
    pub minimised: bool,
    /// Raw input fields of the line this variant came from.
    pub line: Option<Vec<String>>,
    pub line_number: usize,
    /// variant_recoder --var_synonyms: the input variant's synonyms
    /// ("Source: a,b"), when it has a variation record
    pub vr_synonyms: Option<Vec<String>>,
    pub non_variant: bool,
    // --individual
    pub individual: Option<String>,
    pub genotype: Option<Vec<String>>,
    pub hom_ref: bool,
    pub phased: bool,
    // --individual_zyg
    pub genotype_ind: BTreeMap<String, Vec<String>>,
    pub sample_order: Vec<String>,
    pub hom_ref_samples: std::collections::HashSet<String>,
    pub unique_ind: bool,
    pub vep_skip: bool,
    pub check_ref_failed: bool,
    pub sv: Option<SvInfo>,
    // --minimal split/rejoin
    pub first: bool,
    pub merge_with: Option<usize>,
    /// Coordinates of the unsplit record, on the first --minimal piece.
    pub split_coords: Option<(i64, i64)>,
    /// --minimal merged piece: the variant class of the record's first
    /// piece, which the restored record keeps.
    pub split_class: Option<String>,
    /// Co-located known variants (`--check_existing`), None when not looked up.
    pub existing: Option<Vec<std::sync::Arc<crate::colocated::Existing>>>,
    /// --check_svs: names of the structural variants overlapping it
    pub overlapping_svs: std::collections::BTreeSet<String>,
    /// --check_frequency: (population label, [(alt, frequency used)])
    pub freq_check: Option<(String, Vec<(String, String)>)>,
    /// --check_frequency changed the allele string after the transcript
    /// and regulatory overlaps were made (only the intergenic one sees it)
    pub freq_allele_string: Option<String>,
    /// `--custom` annotations from VCF/BED/bigWig sources
    pub custom: Option<crate::custom::CustomAnn>,
    pub base_allele_number: usize,
    /// Input sequence number of the original record (for rejoining).
    pub record_id: usize,
    /// Given reference (for --use_given_ref / use_transcript_ref).
    pub given_ref: Option<String>,
    pub nearest: Vec<String>,
    /// VariationFeature {class_SO_term} once cached (survives --minimal rejoin).
    pub class_cache: Option<String>,
}

impl Vf {
    pub fn is_sv(&self) -> bool {
        self.sv.is_some()
    }

    pub fn alleles(&self) -> Vec<String> {
        self.allele_string.split('/').map(String::from).collect()
    }

    pub fn ref_allele(&self) -> String {
        self.allele_string.split('/').next().unwrap_or("").to_string()
    }

    /// The default variation name VEP assigns in Parser::validate_vf.
    pub fn default_name(&self) -> String {
        format!(
            "{}_{}_{}",
            self.original_chr.as_deref().unwrap_or(&self.chr),
            self.start,
            if self.allele_string.is_empty() {
                self.sv.as_ref().map(|s| s.class_so_term.as_str()).unwrap_or("")
            } else {
                &self.allele_string
            }
        )
    }

    pub fn class_so_term(&self) -> String {
        if let Some(c) = &self.class_cache {
            return c.clone();
        }
        if let Some(sv) = &self.sv {
            return sv.class_so_term.clone();
        }
        crate::vcf::so_variation_class(&self.allele_string).to_string()
    }
}

/// Bio::EnsEMBL::Variation::Utils::Sequence::trim_sequences(ref, alt, start, end, empty_to_dash=1)
/// Returns (ref, alt, start, end, changed).
pub fn trim_sequences(r: &str, a: &str, mut start: i64, mut end: i64, empty_to_dash: bool) -> (String, String, i64, i64, bool) {
    let mut r: Vec<u8> = r.as_bytes().to_vec();
    let mut a: Vec<u8> = a.as_bytes().to_vec();
    let mut changed = false;
    // trim from left, then right (end_first = 0)
    while !r.is_empty() && !a.is_empty() && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
        start += 1;
        changed = true;
    }
    while !r.is_empty() && !a.is_empty() && r[r.len() - 1] == a[a.len() - 1] {
        r.pop();
        a.pop();
        end -= 1;
        changed = true;
    }
    let mut rs = String::from_utf8(r).unwrap_or_default();
    let mut as_ = String::from_utf8(a).unwrap_or_default();
    if empty_to_dash {
        if rs.is_empty() {
            rs = "-".into();
        }
        if as_.is_empty() {
            as_ = "-".into();
        }
    }
    (rs, as_, start, end, changed)
}

/// Parser::minimise_alleles for a single VF.
pub fn minimise_alleles(vf: Vf) -> Vec<Vf> {
    if vf.allele_string.is_empty() || !vf.allele_string.contains('/') {
        return vec![vf];
    }
    let parts: Vec<&str> = vf.allele_string.split('/').collect();
    if parts.len() < 2 || parts[0].is_empty() || parts[1].is_empty() {
        return vec![vf];
    }
    if parts.len() > 2 {
        let mut v = vf.clone();
        v.original_allele_string = Some(vf.nontrimmed_allele_string.clone().unwrap_or(vf.allele_string.clone()));
        return vec![v];
    }
    let (r, a, s, e, _) = trim_sequences(parts[0], parts[1], vf.start, vf.end, true);
    let mut n = vf.clone();
    n.allele_string = format!("{r}/{a}");
    n.start = s;
    n.end = e;
    n.original_allele_string = Some(vf.nontrimmed_allele_string.clone().unwrap_or(vf.allele_string.clone()));
    n.original_start = Some(vf.start);
    n.original_end = Some(vf.end);
    n.minimised = true;
    vec![n]
}

/// Parser::post_process_vfs (without LRG mapping).
pub fn post_process(vfs: Vec<Vf>, minimal: bool) -> Vec<Vf> {
    let vfs: Vec<Vf> = if minimal { vfs.into_iter().flat_map(minimise_alleles).collect() } else { vfs };
    let mut out = Vec::with_capacity(vfs.len());
    for vf in vfs {
        if vf.is_sv() || !vf.allele_string.contains('/') {
            out.push(vf);
            continue;
        }
        let orig = vf.nontrimmed_allele_string.clone().unwrap_or(vf.allele_string.clone());
        let mut alleles = orig.split('/');
        let r = alleles.next().unwrap_or("");
        let mut non_min = false;
        for alt in alleles {
            if orig.contains('-') {
                break;
            }
            if r.len() != alt.len() {
                non_min = true;
                break;
            }
        }
        if non_min {
            out.extend(minimise_alleles(vf));
        } else {
            out.push(vf);
        }
    }
    out
}
