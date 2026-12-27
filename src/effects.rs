//! Transcript consequence engine: a line-by-line port of VEP 115's
//! `Bio::EnsEMBL::Variation::Utils::VariationEffect` predicates together
//! with the TranscriptVariation(Allele) codon, peptide and HGVS logic.

use crate::seq::{is_all_nucleotides, is_unambiguous_dna, psubstr, psubstr_replace, revcomp, seq3, translate, translate_codon};
mod sv;
pub use sv::{annotate_sv, SvAllele, SvClass};

use crate::transcript::{first_last, Seg, TrSeqs, Transcript};
use std::cell::Cell;

pub const UPSTREAM_DISTANCE: i64 = 5000;
pub const DOWNSTREAM_DISTANCE: i64 = 5000;

#[inline]
pub fn overlap(a1: i64, a2: i64, b1: i64, b2: i64) -> bool {
    a2 >= b1 && a1 <= b2
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Impact {
    High,
    Moderate,
    Low,
    Modifier,
}

impl Impact {
    pub fn as_str(&self) -> &'static str {
        match self {
            Impact::High => "HIGH",
            Impact::Moderate => "MODERATE",
            Impact::Low => "LOW",
            Impact::Modifier => "MODIFIER",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Csq {
    TranscriptAblation,
    SpliceAcceptor,
    SpliceDonor,
    StopGained,
    Frameshift,
    StopLost,
    StartLost,
    TranscriptAmplification,
    InframeInsertion,
    InframeDeletion,
    Missense,
    ProteinAltering,
    SpliceDonor5thBase,
    SpliceRegion,
    SpliceDonorRegion,
    SplicePolypyrimidine,
    IncompleteTerminalCodon,
    StartRetained,
    StopRetained,
    Synonymous,
    CodingSequence,
    MatureMirna,
    FivePrimeUtr,
    ThreePrimeUtr,
    NonCodingExon,
    Intron,
    Nmd,
    NonCodingTranscript,
    CodingTranscript,
    Upstream,
    Downstream,
    Intergenic,
    SequenceVariant,
    FeatureElongation,
    FeatureTruncation,
    TfbsAblation,
    TfbsAmplification,
    TfBindingSite,
    RegulatoryAblation,
    RegulatoryAmplification,
    RegulatoryRegion,
}

impl Csq {
    pub const ALL: [Csq; 41] = {
        use Csq::*;
        [
            TranscriptAblation, SpliceAcceptor, SpliceDonor, StopGained, Frameshift, StopLost, StartLost,
            TranscriptAmplification, InframeInsertion, InframeDeletion, Missense, ProteinAltering,
            SpliceDonor5thBase, SpliceRegion, SpliceDonorRegion, SplicePolypyrimidine, IncompleteTerminalCodon,
            StartRetained, StopRetained, Synonymous, CodingSequence, MatureMirna, FivePrimeUtr, ThreePrimeUtr,
            NonCodingExon, Intron, Nmd, NonCodingTranscript, CodingTranscript, Upstream, Downstream, Intergenic,
            SequenceVariant, FeatureElongation, FeatureTruncation, TfbsAblation, TfbsAmplification, TfBindingSite,
            RegulatoryAblation, RegulatoryAmplification, RegulatoryRegion,
        ]
    };
    pub fn rank(&self) -> u32 {
        use Csq::*;
        match self {
            TranscriptAblation => 1, SpliceAcceptor => 2, SpliceDonor => 3, StopGained => 4,
            Frameshift => 5, StopLost => 6, StartLost => 7, TranscriptAmplification => 8,
            InframeInsertion => 11, InframeDeletion => 12, Missense => 13, ProteinAltering => 14,
            SpliceDonor5thBase => 15, SpliceRegion => 16, SpliceDonorRegion => 17,
            SplicePolypyrimidine => 18, IncompleteTerminalCodon => 19, StartRetained => 20,
            StopRetained => 21, Synonymous => 22, CodingSequence => 23, MatureMirna => 24,
            FivePrimeUtr => 25, ThreePrimeUtr => 26, NonCodingExon => 27, Intron => 28, Nmd => 29,
            NonCodingTranscript => 30, CodingTranscript => 31, Upstream => 32, Downstream => 33,
            Intergenic => 40, SequenceVariant => 41, FeatureElongation => 9, FeatureTruncation => 10,
            TfbsAblation => 34, TfbsAmplification => 35, TfBindingSite => 36, RegulatoryAblation => 37,
            RegulatoryAmplification => 38, RegulatoryRegion => 39,
        }
    }

    pub fn term(&self) -> &'static str {
        use Csq::*;
        match self {
            TranscriptAblation => "transcript_ablation",
            SpliceAcceptor => "splice_acceptor_variant",
            SpliceDonor => "splice_donor_variant",
            StopGained => "stop_gained",
            Frameshift => "frameshift_variant",
            StopLost => "stop_lost",
            StartLost => "start_lost",
            TranscriptAmplification => "transcript_amplification",
            InframeInsertion => "inframe_insertion",
            InframeDeletion => "inframe_deletion",
            Missense => "missense_variant",
            ProteinAltering => "protein_altering_variant",
            SpliceDonor5thBase => "splice_donor_5th_base_variant",
            SpliceRegion => "splice_region_variant",
            SpliceDonorRegion => "splice_donor_region_variant",
            SplicePolypyrimidine => "splice_polypyrimidine_tract_variant",
            IncompleteTerminalCodon => "incomplete_terminal_codon_variant",
            StartRetained => "start_retained_variant",
            StopRetained => "stop_retained_variant",
            Synonymous => "synonymous_variant",
            CodingSequence => "coding_sequence_variant",
            MatureMirna => "mature_miRNA_variant",
            FivePrimeUtr => "5_prime_UTR_variant",
            ThreePrimeUtr => "3_prime_UTR_variant",
            NonCodingExon => "non_coding_transcript_exon_variant",
            Intron => "intron_variant",
            Nmd => "NMD_transcript_variant",
            NonCodingTranscript => "non_coding_transcript_variant",
            CodingTranscript => "coding_transcript_variant",
            Upstream => "upstream_gene_variant",
            Downstream => "downstream_gene_variant",
            Intergenic => "intergenic_variant",
            SequenceVariant => "sequence_variant",
            FeatureElongation => "feature_elongation",
            FeatureTruncation => "feature_truncation",
            TfbsAblation => "TFBS_ablation",
            TfbsAmplification => "TFBS_amplification",
            TfBindingSite => "TF_binding_site_variant",
            RegulatoryAblation => "regulatory_region_ablation",
            RegulatoryAmplification => "regulatory_region_amplification",
            RegulatoryRegion => "regulatory_region_variant",
        }
    }

    pub fn impact(&self) -> Impact {
        use Csq::*;
        match self {
            TranscriptAblation | SpliceAcceptor | SpliceDonor | StopGained | Frameshift | StopLost | StartLost
            | TranscriptAmplification | FeatureElongation | FeatureTruncation => Impact::High,
            InframeInsertion | InframeDeletion | Missense | ProteinAltering | TfbsAblation => Impact::Moderate,
            SpliceDonor5thBase | SpliceRegion | SpliceDonorRegion | SplicePolypyrimidine | IncompleteTerminalCodon
            | StartRetained | StopRetained | Synonymous => Impact::Low,
            _ => Impact::Modifier,
        }
    }

    fn oc(&self) -> &'static (&'static str, u32, &'static str, &'static str, &'static str, &'static str, &'static str, &'static str) {
        let t = self.term();
        crate::constants::OVERLAP_CONSEQUENCES.iter().find(|o| o.0 == t).expect("consequence in table")
    }
    pub fn display_term(&self) -> &'static str {
        self.oc().2
    }
    pub fn ncbi_term(&self) -> &'static str {
        self.oc().3
    }
    pub fn so_accession(&self) -> &'static str {
        self.oc().4
    }
    pub fn label(&self) -> &'static str {
        self.oc().5
    }
    pub fn description(&self) -> &'static str {
        self.oc().7
    }
    /// `$oc->$term_method || $oc->SO_term` for --terms SO/display/NCBI.
    pub fn term_for(&self, terms: &str) -> &'static str {
        let t = match terms {
            "display" => self.display_term(),
            "NCBI" => self.ncbi_term(),
            _ => self.term(),
        };
        if t.is_empty() { self.term() } else { t }
    }
    pub fn from_term(t: &str) -> Option<Csq> {
        use Csq::*;
        const ALL: &[Csq] = &[
            TranscriptAblation, SpliceAcceptor, SpliceDonor, StopGained, Frameshift, StopLost, StartLost,
            TranscriptAmplification, FeatureElongation, FeatureTruncation, InframeInsertion, InframeDeletion,
            Missense, ProteinAltering, SpliceDonor5thBase, SpliceRegion, SpliceDonorRegion, SplicePolypyrimidine,
            IncompleteTerminalCodon, StartRetained, StopRetained, Synonymous, CodingSequence, MatureMirna,
            FivePrimeUtr, ThreePrimeUtr, NonCodingExon, Intron, Nmd, NonCodingTranscript, CodingTranscript,
            Upstream, Downstream, TfbsAblation, TfbsAmplification, TfBindingSite, RegulatoryAblation,
            RegulatoryAmplification, RegulatoryRegion, Intergenic, SequenceVariant,
        ];
        ALL.iter().copied().find(|c| c.term() == t)
    }

    /// The consequence's `include` hash requires `coding`.
    pub fn is_coding(&self) -> bool {
        self.include().iter().any(|(k, v)| *k == "coding" && *v == 1)
    }

    fn tier(&self) -> u32 {
        match self {
            Csq::TranscriptAblation | Csq::TranscriptAmplification => 1,
            Csq::MatureMirna => 2,
            _ => 3,
        }
    }

    /// The consequence's `include` hash from Utils::Constants.
    fn include(&self) -> &'static [(&'static str, i32)] {
        use Csq::*;
        match self {
            TranscriptAblation => &[("complete_overlap", 1), ("deletion", 1)],
            SpliceAcceptor | SpliceDonor | SpliceDonor5thBase | SpliceRegion | SpliceDonorRegion => {
                &[("intron_boundary", 1)]
            }
            Frameshift => &[("coding", 1), ("snp", 0)],
            TranscriptAmplification => &[("complete_overlap", 1), ("increase_length", 1)],
            InframeInsertion => &[("coding", 1), ("insertion", 1)],
            InframeDeletion => &[("coding", 1), ("deletion", 1)],
            Missense => &[("coding", 1), ("decrease_length", 0), ("increase_length", 0)],
            StopGained | StopLost | StartLost | ProteinAltering | IncompleteTerminalCodon | StartRetained
            | StopRetained | Synonymous | CodingSequence => &[("coding", 1)],
            SplicePolypyrimidine => &[("exon", 0), ("intron", 1)],
            MatureMirna => &[("nonsense_mediated_decay", 0), ("protein_coding", 0), ("within_feature", 1)],
            FivePrimeUtr | ThreePrimeUtr => &[("exon", 1), ("utr", 1)],
            NonCodingExon => &[("exon", 1), ("protein_coding", 0), ("within_feature", 1)],
            Intron => &[("intron", 1)],
            Nmd => &[("nonsense_mediated_decay", 1), ("within_feature", 1)],
            NonCodingTranscript => &[("protein_coding", 0), ("within_feature", 1)],
            CodingTranscript => &[("protein_coding", 1), ("within_feature", 1)],
            Upstream | Downstream | Intergenic | SequenceVariant => &[("within_feature", 0)],
            FeatureElongation => &[("increase_length", 1), ("sv", 1)],
            FeatureTruncation => &[("decrease_length", 1), ("sv", 1)],
            _ => &[],
        }
    }
}

const TRANSCRIPT_CSQS: &[Csq] = &[
    Csq::TranscriptAblation, Csq::TranscriptAmplification, Csq::MatureMirna,
    Csq::SpliceAcceptor, Csq::SpliceDonor, Csq::StopGained, Csq::Frameshift, Csq::StopLost,
    Csq::StartLost, Csq::InframeInsertion, Csq::InframeDeletion, Csq::Missense,
    Csq::ProteinAltering, Csq::SpliceDonor5thBase, Csq::SpliceRegion, Csq::SpliceDonorRegion,
    Csq::SplicePolypyrimidine, Csq::IncompleteTerminalCodon, Csq::StartRetained,
    Csq::StopRetained, Csq::Synonymous, Csq::CodingSequence, Csq::FivePrimeUtr,
    Csq::ThreePrimeUtr, Csq::NonCodingExon, Csq::Intron, Csq::Nmd, Csq::NonCodingTranscript,
    Csq::CodingTranscript, Csq::Upstream, Csq::Downstream,
];

/// Result of VEP's genomic 3' shift (TranscriptVariationAllele::_genomic_shift).
#[derive(Clone, Debug)]
pub struct Shift {
    pub length: i64,
    /// The shifted (rotated) deleted or inserted sequence, genomic strand.
    pub shifted_allele: String,
    /// The rotated alt allele used for HGVS insertions.
    pub hgvs_allele: String,
}

/// perform_shift + _genomic_shift. `strand` selects the direction.
pub fn genomic_shift(chrom: &[u8], vs: i64, ve: i64, ref_vfs: &str, alt_vfs: &str, var_class: &str, strand: i64) -> Option<Shift> {
    if var_class != "insertion" && var_class != "deletion" {
        return None;
    }
    let both = format!("{ref_vfs}/{alt_vfs}").to_uppercase();
    if ["INS", "DEL", "HGMD", "COSM", "CNV"].iter().any(|k| both.contains(k)) {
        return None;
    }
    let n = chrom.len() as i64;
    let s = (vs - 1000).max(1);
    let e = (ve + 1000).min(n);
    let seqs = if s <= e { &chrom[(s - 1) as usize..e as usize] } else { &chrom[0..0] };
    let pre: &[u8] = &seqs[..seqs.len().min(1000)];
    let post: &[u8] = &seqs[seqs.len().saturating_sub(1000)..];
    let mut seq: Vec<u8> = if var_class == "deletion" { ref_vfs.as_bytes().to_vec() } else { alt_vfs.as_bytes().to_vec() };
    let mut hgvs: Vec<u8> = alt_vfs.as_bytes().to_vec();
    let indel = seq.len() as i64;
    let reverse = strand == -1;
    let mut limit = if reverse { pre.len() as i64 - indel + 1 } else { post.len() as i64 - indel };
    if limit < 0 {
        limit = post.len() as i64;
    }
    let mut shift = 0;
    let mut nn = if reverse { 1 } else { 0 };
    while nn <= limit {
        if seq.is_empty() {
            break;
        }
        let (next, against) = if reverse {
            let idx = pre.len() as i64 - nn;
            (seq[seq.len() - 1], if idx >= 0 && (idx as usize) < pre.len() { Some(pre[idx as usize]) } else { None })
        } else {
            (seq[0], post.get(nn as usize).copied())
        };
        if Some(next) != against {
            break;
        }
        shift += 1;
        if reverse {
            seq.pop();
            seq.insert(0, next);
            if let Some(h) = hgvs.pop() {
                hgvs.insert(0, h);
            }
        } else {
            seq.remove(0);
            seq.push(next);
            if !hgvs.is_empty() {
                let h = hgvs.remove(0);
                hgvs.push(h);
            }
        }
        nn += 1;
    }
    Some(Shift {
        length: shift,
        shifted_allele: String::from_utf8_lossy(&seq).into_owned(),
        hgvs_allele: String::from_utf8_lossy(&hgvs).into_owned(),
    })
}

#[derive(Default, Clone, Debug)]
pub struct TvaOut {
    pub consequences: Vec<Csq>,
    /// The Allele column when VEP's --minimal rejoin pass rotated the TVA's
    /// variation_feature_seq (shift_feature_seqs).
    pub allele_override: Option<String>,
    pub exon: Option<String>,
    pub intron: Option<String>,
    /// TranscriptVariation::intron_number, whether or not --numbers is on
    pub intron_number: Option<String>,
    /// TranscriptVariation::exon_number, whether or not --numbers is on
    pub exon_number: Option<String>,
    pub cdna_position: Option<String>,
    pub cds_position: Option<String>,
    pub protein_position: Option<String>,
    pub amino_acids: Option<String>,
    pub codons: Option<String>,
    pub hgvsc: Option<String>,
    pub hgvsp: Option<String>,
    pub hgvs_offset: Option<i64>,
    /// hgvs_intron_start_offset, hgvs_intron_end_offset, hgvs_transcript_reference
    pub hgvs_t_extra: Option<(i64, i64, Option<String>)>,
    pub distance: Option<i64>,
    pub within_cds: bool,
    /// Unshifted translation start (for run statistics).
    pub translation_start: Option<i64>,
    pub translation_end: Option<i64>,
    pub cdna_start: Option<i64>,
    pub cdna_end: Option<i64>,
    pub cds_start: Option<i64>,
    pub cds_end: Option<i64>,
    /// _pre_consequence_predicates coding
    pub coding: bool,
    /// MotifFeatureVariationAllele: motif position, informative position
    /// and score change
    pub motif: Option<crate::regfeat::MotifAllele>,
}

pub fn format_coords(s: Option<i64>, e: Option<i64>) -> String {
    match (s, e) {
        (Some(a), Some(b)) if a > b => format!("{b}-{a}"),
        (Some(a), Some(b)) if a == b => format!("{a}"),
        (Some(a), Some(b)) => format!("{a}-{b}"),
        (Some(a), None) => format!("{a}-?"),
        (None, Some(b)) => format!("?-{b}"),
        (None, None) => "-".into(),
    }
}

#[derive(Clone, Copy, Default, Debug)]
struct Coords {
    cdna_s: Option<i64>,
    cdna_e: Option<i64>,
    cds_s: Option<i64>,
    cds_e: Option<i64>,
    tl_s: Option<i64>,
    tl_e: Option<i64>,
}

#[derive(Default, Debug, Clone)]
struct Pre {
    complete_overlap: bool,
    ref_length: i64,
    alt_length: i64,
    within_feature: bool,
    intron: bool,
    intron_boundary: bool,
    exon: bool,
    utr: bool,
    coding: bool,
    non_coding: bool,
}

#[derive(Default, Debug)]
struct IntronFx {
    within_frameshift_intron: bool,
    intronic: bool,
    polypyrimidine: bool,
    polypyrimidine_rev: bool,
    start_splice_site: bool,
    end_splice_site: bool,
    fifth_base: bool,
    fifth_base_rev: bool,
    donor_region: bool,
    donor_region_rev: bool,
    splice_region: bool,
}

/// Per transcript/allele evaluation state (BaseTranscriptVariationAllele).
struct Tva<'a> {
    /// The 3' shift length when predicting on the shifted variant: VEP's
    /// _inv_start_altered adds it to already-shifted cDNA coordinates.
    inv_shift: i64,
    /// Unshifted VF start: _intron_effects also tests the unshifted region.
    unshifted_vs: Option<i64>,
    /// _overlaps_start_codon tests the unshifted cDNA coordinates plus the
    /// shift length (an unmapped end counting as 0, as in Perl).
    unshifted_cdna: Option<(Option<i64>, Option<i64>)>,
    /// Upstream/downstream predicate distances (VariationEffect globals,
    /// set from --distance, plus the VF's maximum 3' shift length).
    up_dist: i64,
    down_dist: i64,
    tr: &'a Transcript,
    sq: &'a TrSeqs,
    vs: i64,
    ve: i64,
    ref_vfs: String,
    alt_vfs: String,
    pre: Pre,
    cdna: Vec<Seg>,
    cds: Vec<Seg>,
    c: Coords,
    introns_ov: Vec<usize>,
    boundary_ov: Vec<usize>,
    exons_ov: Vec<usize>,
    ie: IntronFx,
    ref_codon: Option<String>,
    alt_codon: Option<String>,
    ref_pep: Option<String>,
    alt_pep: Option<String>,
    // predicate caches
    c_start_lost: Cell<Option<bool>>,
    c_stop_lost: Cell<Option<bool>>,
    c_stop_retained: Cell<Option<bool>>,
    c_stop_gained: Cell<Option<bool>>,
    c_partial: Cell<Option<bool>>,
    c_frameshift: Cell<Option<bool>>,
    c_ins_del_stop: Cell<Option<bool>>,
    c_ins_del_start: Cell<Option<bool>>,
    /// --hgvsp_use_prediction
    pub prediction: bool,
    /// hgvs_protein(undef, undef, 0): one-letter codes, no parentheses
    one_letter: Cell<bool>,
    /// The alleles a repeated hgvs_protein call sees (alt, ref on the VF
    /// strand): the first call's shift_feature_seqs left them rotated.
    hgvs_state: Option<(String, String)>,
    /// --remove_hgvsp_version
    pub remove_hgvsp_version: bool,
    pub vf_strand: i64,
    /// Structural variant class predicates (TranscriptStructuralVariation).
    sv: Option<sv::SvClass>,
    /// _bvfo_preds returned early: the SV covers the whole transcript, so
    /// only complete_overlap, within_feature and the biotype are set.
    sv_early: bool,
}

/// Perl-style predicate cache: the slot is set to false *before* computing,
/// so re-entrant calls (e.g. start_lost -> inframe_insertion -> start_lost)
/// see 0 exactly as in VariationEffect.pm.
fn cached(cell: &Cell<Option<bool>>, f: impl FnOnce() -> bool) -> bool {
    if let Some(v) = cell.get() {
        return v;
    }
    cell.set(Some(false));
    let v = f();
    cell.set(Some(v));
    v
}

fn seq_length(vfs: &str) -> Option<i64> {
    if is_all_nucleotides(vfs) {
        Some(if vfs == "-" { 0 } else { vfs.len() as i64 })
    } else {
        None
    }
}

fn strip_dash(s: &str) -> &str {
    if s == "-" { "" } else { s }
}

impl<'a> Tva<'a> {
    fn coords_at(&self, offset: i64) -> (Vec<Seg>, Vec<Seg>, Coords) {
        let (s, e) = (self.vs + offset, self.ve + offset);
        let cdna = self.tr.genomic2cdna(s, e);
        let cds = self.tr.genomic2cds(s, e);
        let pep = self.tr.genomic2pep(s, e);
        let phase = self.tr.cds_phase_shift();
        let (cs, ce) = first_last(&cdna);
        let (ds, de) = first_last(&cds);
        let (ps, pe) = first_last(&pep);
        let c = Coords { cdna_s: cs, cdna_e: ce, cds_s: ds.map(|x| x + phase), cds_e: de.map(|x| x + phase), tl_s: ps, tl_e: pe };
        (cdna, cds, c)
    }

    /// feature_seq: allele on the transcript strand.
    fn feature_seq(&self, vfs: &str) -> String {
        if self.tr.strand == -1 && is_all_nucleotides(vfs) { revcomp(vfs) } else { vfs.to_string() }
    }

    /// _get_alternate_cds (before the 3' UTR is appended, plus with it).
    fn alternate_cds(&self, c: &Coords, vfs: &str) -> Option<String> {
        let (cs, ce) = (c.cds_s?, c.cds_e?);
        let t = &self.sq.translateable;
        let up = psubstr(t, 0, Some(cs - 1))?;
        let down = psubstr(t, ce, None)?;
        let mut alt = vfs.replacen('-', "", 1);
        if !alt.is_empty() && self.tr.strand == -1 {
            alt = revcomp(&alt);
        }
        let seq = format!("{up}{alt}{down}");
        // _trim_incomplete_codon: never trims except for very short sequences
        let mut seq = if seq.is_empty() {
            String::new()
        } else if seq.len() < 3 {
            String::new()
        } else {
            seq
        };
        if let Some(u) = &self.sq.three_utr {
            seq.push_str(u);
        }
        Some(seq)
    }

    fn codon_for(&self, c: &Coords, vfs: &str, is_ref: bool) -> Option<String> {
        let (ts, te) = (c.tl_s?, c.tl_e?);
        if ts == 0 || te == 0 || !is_all_nucleotides(vfs) || vfs.contains('.') {
            return None;
        }
        let codon_start = ts * 3 - 2;
        let codon_end = te * 3;
        let codon_len = codon_end - codon_start + 1;
        let (cs, ce) = (c.cds_s?, c.cds_e?);
        let vf_nt_len = ce - cs + 1;
        let allele_len = seq_length(vfs)?;
        let alt_cds = self.alternate_cds(c, vfs)?;
        let codon = if is_ref {
            psubstr(&self.sq.translateable, codon_start - 1, Some(codon_len)).unwrap_or("").to_string()
        } else {
            psubstr(&alt_cds, codon_start - 1, Some(codon_len + (allele_len - vf_nt_len))).unwrap_or("").to_string()
        };
        Some(if codon.is_empty() { "-".to_string() } else { codon })
    }

    fn peptide_for(&self, codon: Option<&str>, vfs: &str) -> Option<String> {
        if !is_unambiguous_dna(vfs) {
            return None;
        }
        let codon = codon?;
        if codon == "-" {
            return Some("-".into());
        }
        let whole = codon.len() / 3 * 3;
        let mut pep = translate(self.tr.codon_table, &codon[..whole]);
        if whole < codon.len() && pep != "*" {
            pep.push('X');
        }
        if pep.is_empty() {
            pep = "-".into();
        }
        Some(pep)
    }

    fn new_with(tr: &'a Transcript, sq: &'a TrSeqs, vs: i64, ve: i64, ref_vfs: &str, alt_vfs: &str, opts: &Options) -> Tva<'a> {
        Self::build(tr, sq, vs, ve, ref_vfs, alt_vfs, opts.up + opts.max_shift, opts.down + opts.max_shift, opts.default_starts)
    }

    #[allow(clippy::too_many_arguments)]
    fn build(tr: &'a Transcript, sq: &'a TrSeqs, vs: i64, ve: i64, ref_vfs: &str, alt_vfs: &str, up_dist: i64, down_dist: i64, starts1: bool) -> Tva<'a> {
        let mut t = Self::build_bare(tr, sq, vs, ve, ref_vfs, alt_vfs, up_dist, down_dist, starts1);
        // RiboseqORFs asks the allele for its codons directly, without the
        // output's within-feature test
        if (t.pre.within_feature || starts1) && t.tr.coding.is_some() {
            let c = t.c;
            t.ref_codon = t.codon_for(&c, &t.ref_vfs.clone(), true);
            t.alt_codon = t.codon_for(&c, &t.alt_vfs.clone(), false);
            t.ref_pep = t.peptide_for(t.ref_codon.as_deref(), &t.ref_vfs.clone());
            t.alt_pep = t.peptide_for(t.alt_codon.as_deref(), &t.alt_vfs.clone());
        }
        t
    }

    /// Coordinates, pre-consequence predicates and intron effects only.
    #[allow(clippy::too_many_arguments)]
    /// `starts1`: missing translation, cDNA and CDS starts read as 1, as
    /// RiboseqORFs sets them before predicting.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn build_bare(tr: &'a Transcript, sq: &'a TrSeqs, vs: i64, ve: i64, ref_vfs: &str, alt_vfs: &str, up_dist: i64, down_dist: i64, starts1: bool) -> Tva<'a> {
        let mut t = Tva {
            tr,
            sq,
            vs,
            ve,
            ref_vfs: ref_vfs.to_string(),
            alt_vfs: alt_vfs.to_string(),
            pre: Pre::default(),
            cdna: vec![],
            cds: vec![],
            c: Coords::default(),
            introns_ov: vec![],
            boundary_ov: vec![],
            exons_ov: vec![],
            ie: IntronFx::default(),
            ref_codon: None,
            alt_codon: None,
            ref_pep: None,
            alt_pep: None,
            c_start_lost: Cell::new(None),
            c_stop_lost: Cell::new(None),
            c_stop_retained: Cell::new(None),
            c_stop_gained: Cell::new(None),
            c_partial: Cell::new(None),
            c_frameshift: Cell::new(None),
            c_ins_del_stop: Cell::new(None),
            c_ins_del_start: Cell::new(None),
            prediction: false,
            one_letter: Cell::new(false),
            hgvs_state: None,
            remove_hgvsp_version: false,
            vf_strand: 1,
            up_dist,
            down_dist,
            inv_shift: 0,
            unshifted_vs: None,
            unshifted_cdna: None,
            sv: None,
            sv_early: false,
        };
        let (cdna, cds, mut c) = t.coords_at(0);
        if starts1 {
            c.tl_s.get_or_insert(1);
            c.cdna_s.get_or_insert(1);
            c.cds_s.get_or_insert(1);
        }
        t.cdna = cdna;
        t.cds = cds;
        t.c = c;
        t.compute_pre();
        t.compute_intron_effects();
        t
    }

    fn compute_pre(&mut self) {
        let tr = self.tr;
        let (vs, ve) = (self.vs, self.ve);
        let p = &mut self.pre;
        p.complete_overlap = vs <= tr.start && ve >= tr.end;
        p.ref_length = ve - vs + 1;
        p.alt_length = strip_dash(&self.alt_vfs).len() as i64;
        p.within_feature = overlap(vs, ve, tr.start, tr.end);
        if !p.within_feature {
            return;
        }
        let (min, max) = if vs > ve { (ve, vs) } else { (vs, ve) };
        for (i, intr) in tr.introns.iter().enumerate() {
            if intr.start > intr.end {
                continue;
            }
            if overlap(min, max, intr.start - 3, intr.end + 3) {
                self.introns_ov.push(i);
            }
            if overlap(min, max, intr.start - 3, intr.start + 7) || overlap(min, max, intr.end - 7, intr.end + 3) {
                self.boundary_ov.push(i);
            }
        }
        let stretch = if tr.has_frameshift_intron { 12 } else { 0 };
        for (i, ex) in tr.exons.iter().enumerate() {
            if overlap(min, max, ex.start - stretch, ex.end + stretch) {
                self.exons_ov.push(i);
            }
        }
        let p = &mut self.pre;
        p.intron = !self.introns_ov.is_empty();
        p.intron_boundary = !self.boundary_ov.is_empty();
        p.exon = !self.exons_ov.is_empty();
        if let Some(c) = &tr.coding {
            let (crs, cre) = (c.region_start, c.region_end);
            if !overlap(min, max, crs, cre) {
                p.utr = true;
            } else {
                if min < crs || max > cre {
                    p.utr = true;
                }
                if !p.exon {
                    p.non_coding = true;
                } else if self.cds.len() == 1 && self.cds[0].is_coord() {
                    p.coding = true;
                } else if self.cds.is_empty() {
                    p.non_coding = true;
                } else {
                    p.coding = true;
                }
            }
        } else {
            p.non_coding = true;
        }
    }

    fn pre_value(&self, key: &str) -> Option<i32> {
        let p = &self.pre;
        let b = |x: bool| if x { Some(1) } else { None };
        if let Some(sv) = &self.sv {
            match key {
                "sv" => return Some(1),
                "deletion" => return b(sv.del_pred),
                "decrease_length" => return b(sv.del_pred || sv.bp_pred),
                "insertion" | "increase_length" => return b(sv.ins_pred),
                "chromosome_breakpoint" => return b(sv.bp_pred),
                "snp" | "ref_length" | "alt_length" => return None,
                _ => {}
            }
            if self.sv_early {
                return match key {
                    "complete_overlap" | "within_feature" => Some(1),
                    other if other == self.tr.biotype => Some(1),
                    _ => None,
                };
            }
        }
        match key {
            "complete_overlap" => b(p.complete_overlap),
            "deletion" | "decrease_length" => b(p.ref_length > p.alt_length),
            "insertion" | "increase_length" => b(p.ref_length < p.alt_length),
            "snp" => b(p.ref_length == p.alt_length),
            "within_feature" => Some(p.within_feature as i32),
            "intron" if p.within_feature => Some(p.intron as i32),
            "intron_boundary" if p.within_feature => Some(p.intron_boundary as i32),
            "exon" if p.within_feature => Some(p.exon as i32),
            "utr" => b(p.utr),
            "coding" => b(p.coding),
            "non_coding" => b(p.non_coding),
            other if p.within_feature && other == self.tr.biotype => Some(1),
            _ => None,
        }
    }

    fn skip(&self, c: Csq) -> bool {
        for &(k, v) in c.include() {
            let have = self.pre_value(k);
            if v == 0 {
                if matches!(have, Some(h) if h != 0) {
                    return true;
                }
            } else if have != Some(v) {
                return true;
            }
        }
        false
    }

    fn differing_regions(&self) -> Vec<(i64, i64)> {
        let (rl, al) = (self.pre.ref_length, self.pre.alt_length);
        if al > 1 && rl > 1 {
            let a = strip_dash(&self.ref_vfs).as_bytes();
            let b = strip_dash(&self.alt_vfs).as_bytes();
            let n = a.len().max(b.len());
            let mut out: Vec<(i64, i64)> = Vec::new();
            for i in 0..n {
                let x = a.get(i).copied().unwrap_or(0);
                let y = b.get(i).copied().unwrap_or(0);
                if x ^ y != 0 {
                    let i = i as i64;
                    match out.last_mut() {
                        Some(r) if r.1 + 1 == i => r.1 = i,
                        _ => out.push((i, i)),
                    }
                }
            }
            out
        } else {
            vec![(0, rl - 1)]
        }
    }

    fn compute_intron_effects(&mut self) {
        let mut fx = IntronFx::default();
        let regions = self.differing_regions();
        for (rs, re) in regions {
            let (r_start, r_end) = (self.vs + rs, self.vs + re);
            let insertion = r_start == r_end + 1;
            for &i in &self.introns_ov {
                let intr = &self.tr.introns[i];
                let (is, iend) = (intr.start, intr.end);
                if intr.frameshift && overlap(r_start, r_end, is, iend) {
                    fx.within_frameshift_intron = true;
                    continue;
                }
                let (us, ue) = match self.unshifted_vs {
                    Some(u) => (u + rs, u + re),
                    None => (r_start, r_end),
                };
                if overlap(r_start, r_end, is + 2, iend - 2)
                    || (insertion && (r_start == is + 2 || r_end == iend - 2))
                    || overlap(us, ue, is + 2, iend - 2)
                    || (insertion && (us == is + 2 || ue == iend - 2))
                {
                    fx.intronic = true;
                }
                let (s, e) = if r_start > r_end { (r_end, r_start) } else { (r_start, r_end) };
                if overlap(s, e, iend - 16, iend - 2) {
                    fx.polypyrimidine = true;
                }
                if overlap(s, e, is + 2, is + 16) {
                    fx.polypyrimidine_rev = true;
                }
            }
            for &i in &self.boundary_ov {
                let intr = &self.tr.introns[i];
                let (is, iend) = (intr.start, intr.end);
                if intr.frameshift && overlap(r_start, r_end, is, iend) {
                    fx.within_frameshift_intron = true;
                    continue;
                }
                if overlap(r_start, r_end, is, is + 1) {
                    fx.start_splice_site = true;
                }
                if overlap(r_start, r_end, iend - 1, iend) {
                    fx.end_splice_site = true;
                }
                if overlap(r_start, r_end, is + 4, is + 4) {
                    fx.fifth_base = true;
                }
                if overlap(r_start, r_end, is + 2, is + 5) {
                    fx.donor_region = true;
                }
                if overlap(r_start, r_end, iend - 16, iend - 2) {
                    fx.polypyrimidine = true;
                }
                if overlap(r_start, r_end, iend - 4, iend - 4) {
                    fx.fifth_base_rev = true;
                }
                if overlap(r_start, r_end, iend - 5, iend - 2) {
                    fx.donor_region_rev = true;
                }
                if overlap(r_start, r_end, is + 2, is + 16) {
                    fx.polypyrimidine_rev = true;
                }
                if !(fx.start_splice_site || fx.end_splice_site) {
                    fx.splice_region = intron_overlap(r_start, r_end, is, iend, insertion);
                }
            }
        }
        self.ie = fx;
    }

    // ---- simple predicates ----

    fn has_translation(&self) -> bool {
        self.tr.coding.is_some()
    }

    fn peptide_alleles(&self) -> Option<(String, String)> {
        let alt = self.alt_pep.as_deref().filter(|s| !s.is_empty())?;
        let r = self.ref_pep.as_deref().filter(|s| !s.is_empty())?;
        Some((strip_dash(r).to_string(), strip_dash(alt).to_string()))
    }

    fn codon_alleles(&self) -> Option<(String, String)> {
        if self.frameshift() {
            return None;
        }
        let alt = self.alt_codon.as_deref()?;
        let r = self.ref_codon.as_deref()?;
        Some((strip_dash(r).to_string(), strip_dash(alt).to_string()))
    }

    fn within_cds(&self) -> bool {
        let tl = self.sq.translateable.len() as i64;
        for s in &self.cds {
            if let Seg::C(a, b) = *s {
                if b > 0 && a <= tl {
                    return true;
                }
            }
        }
        if let Some(c) = &self.tr.coding {
            if self.ie.within_frameshift_intron {
                return overlap(self.vs, self.ve, c.region_start, c.region_end);
            }
        }
        false
    }

    fn within_cdna(&self) -> bool {
        for s in &self.cdna {
            if let Seg::C(a, b) = *s {
                if b > 0 && a <= self.tr.length {
                    return true;
                }
            }
        }
        if self.ie.within_frameshift_intron {
            return self.pre.within_feature;
        }
        false
    }

    fn before_coding(&self) -> bool {
        let Some(c) = &self.tr.coding else { return false };
        let (s, e) = (self.vs, self.ve);
        if s == e + 1 && s == c.region_start {
            return true;
        }
        overlap(s, e, self.tr.start, c.region_start - 1)
    }

    fn after_coding(&self) -> bool {
        let Some(c) = &self.tr.coding else { return false };
        let (s, e) = (self.vs, self.ve);
        if s == e + 1 && e == c.region_end {
            return true;
        }
        overlap(s, e, c.region_end + 1, self.tr.end)
    }

    fn five_utr(&self) -> bool {
        let five = if self.tr.strand == 1 { self.before_coding() } else { self.after_coding() };
        five && self.within_cdna()
    }

    fn three_utr(&self) -> bool {
        let three = if self.tr.strand == 1 { self.after_coding() } else { self.before_coding() };
        three && self.within_cdna()
    }

    fn non_coding_exon(&self) -> bool {
        if self.pre.complete_overlap || self.has_translation() {
            return false;
        }
        self.exons_ov.iter().any(|&i| {
            let e = &self.tr.exons[i];
            overlap(self.vs, self.ve, e.start, e.end)
        })
    }

    fn donor(&self) -> bool {
        if self.tr.strand == 1 { self.ie.start_splice_site } else { self.ie.end_splice_site }
    }

    fn acceptor(&self) -> bool {
        if self.tr.strand == 1 { self.ie.end_splice_site } else { self.ie.start_splice_site }
    }

    fn fifth_base(&self) -> bool {
        if self.tr.strand == 1 { self.ie.fifth_base } else { self.ie.fifth_base_rev }
    }

    fn donor_region(&self) -> bool {
        if self.fifth_base() {
            return false;
        }
        if self.tr.strand == 1 { self.ie.donor_region } else { self.ie.donor_region_rev }
    }

    fn polypyrimidine(&self) -> bool {
        if self.tr.strand == 1 { self.ie.polypyrimidine } else { self.ie.polypyrimidine_rev }
    }

    fn splice_region(&self) -> bool {
        if self.donor() || self.acceptor() || self.donor_region() || self.fifth_base() {
            return false;
        }
        self.ie.splice_region
    }

    fn deletion_allele(&self) -> bool {
        let r = strip_dash(&self.ref_vfs);
        let a = strip_dash(&self.alt_vfs);
        !r.is_empty() && (a.is_empty() || a.len() < r.len())
    }

    fn tandem_repeat(&self) -> bool {
        let r = strip_dash(&self.ref_vfs);
        let a = strip_dash(&self.alt_vfs);
        if r.is_empty() || a.is_empty() || a.len() <= r.len() || a.len() % r.len() != 0 {
            return false;
        }
        a == r.repeat(a.len() / r.len())
    }

    fn upstream(&self) -> bool {
        if self.tr.strand == 1 { self.before_start(self.up_dist) } else { self.after_end(self.up_dist) }
    }

    fn downstream(&self) -> bool {
        if self.tr.strand == 1 { self.after_end(self.down_dist) } else { self.before_start(self.down_dist) }
    }

    fn before_start(&self, d: i64) -> bool {
        self.ve >= self.tr.start - d && self.ve < self.tr.start
    }

    fn after_end(&self, d: i64) -> bool {
        self.vs <= self.tr.end + d && self.vs > self.tr.end
    }

    // ---- coding predicates (VariationEffect.pm) ----

    fn partial_codon(&self) -> bool {
        cached(&self.c_partial, || match self.c.tl_s {
            None => false,
            Some(ts) => {
                let cds_len = self.sq.translateable.len() as i64;
                let last = cds_len - (ts * 3 - 2 - 1);
                last < 3 && last > 0
            }
        })
    }

    /// within_mature_miRNA: the miRNA attribute's cDNA range mapped to the
    /// genome overlaps the variant.
    fn within_mature_mirna(&self) -> bool {
        let tr = self.tr;
        if tr.biotype != "miRNA" || !self.pre.within_feature {
            return false;
        }
        let Some(ci) = tr.cache.as_ref() else { return false };
        let (vs, ve) = match self.unshifted_vs {
            Some(u) => (u, u + (self.ve - self.vs)),
            None => (self.vs, self.ve),
        };
        for (k, v) in &ci.attribs {
            if k != "miRNA" {
                continue;
            }
            let Some(caps) = regex_lite_range(v) else { continue };
            let (cs, ce) = caps;
            for ex in &tr.exons {
                let (a, b) = (cs.max(ex.cdna_start), ce.min(ex.cdna_end));
                if a > b {
                    continue;
                }
                let (gs, ge) = if tr.strand == 1 {
                    (ex.start + (a - ex.cdna_start), ex.start + (b - ex.cdna_start))
                } else {
                    (ex.end - (b - ex.cdna_start), ex.end - (a - ex.cdna_start))
                };
                if overlap(vs, ve, gs, ge) {
                    return true;
                }
            }
        }
        false
    }

    fn overlaps_start_codon(&self) -> bool {
        let Some(c) = &self.tr.coding else { return false };
        if self.tr.cache.as_ref().is_some_and(|ci| ci.attribs.iter().any(|(k, _)| k == "cds_start_NF")) {
            return false;
        }
        if let Some((us, ue)) = self.unshifted_cdna {
            let (s, e) = (us.unwrap_or(0) + self.inv_shift, ue.unwrap_or(0) + self.inv_shift);
            return s != 0 && e != 0 && overlap(s, e, c.cdna_coding_start, c.cdna_coding_start + 2);
        }
        match (self.c.cdna_s, self.c.cdna_e) {
            (Some(s), Some(e)) if s != 0 && e != 0 => overlap(s, e, c.cdna_coding_start, c.cdna_coding_start + 2),
            _ => false,
        }
    }

    fn overlaps_stop_codon(&self) -> bool {
        let Some(c) = &self.tr.coding else { return false };
        match (self.c.cdna_s, self.c.cdna_e) {
            (Some(s), Some(e)) if s != 0 && e != 0 => overlap(s, e, c.cdna_coding_end - 2, c.cdna_coding_end),
            _ => false,
        }
    }

    fn length_changes(&self) -> bool {
        self.pre.ref_length != self.pre.alt_length
    }

    /// 5' UTR + translateable with the allele applied at the cDNA position.
    fn edited_utr5(&self) -> Option<(String, Option<&str>)> {
        let (s, e) = (self.c.cdna_s?, self.c.cdna_e?);
        if s == 0 || e == 0 {
            return None;
        }
        let utr = self.sq.five_utr.as_deref();
        let full = format!("{}{}", utr.unwrap_or(""), self.sq.translateable);
        let fs = self.feature_seq(&self.alt_vfs);
        let edited = psubstr_replace(&full, s - 1, e - s + 1, strip_dash(&fs))?;
        Some((edited, utr))
    }

    fn snp_start_altered(&self) -> bool {
        if !is_unambiguous_dna(&self.alt_vfs) {
            return false;
        }
        let Some((edited, _)) = self.edited_utr5() else { return false };
        let tl = self.sq.translateable.len() as i64;
        let sc = psubstr(&edited, -tl, Some(3)).unwrap_or("");
        sc != "ATG"
    }

    fn ins_del_start_altered(&self) -> bool {
        cached(&self.c_ins_del_start, || (|| {
            if !is_unambiguous_dna(&self.alt_vfs) || !self.overlaps_start_codon() || !self.length_changes() {
                return false;
            }
            let Some((edited, utr)) = self.edited_utr5() else { return false };
            let t = &self.sq.translateable;
            if let Some(u) = utr {
                let atg = u.len() as i64;
                let new_sc = psubstr(&edited, atg, Some(3)).unwrap_or("");
                let new_utr = psubstr(&edited, 0, Some(atg)).unwrap_or("");
                if new_utr == u && new_sc == "ATG" {
                    return false;
                }
            }
            if edited.len() < t.len() {
                return true;
            }
            *t != edited[edited.len() - t.len()..]
        })())
    }

    fn inv_start_altered(&self) -> bool {
        if !is_unambiguous_dna(&self.alt_vfs) || !self.overlaps_start_codon() {
            return false;
        }
        let (Some(s), Some(e)) = (self.c.cdna_s, self.c.cdna_e) else { return false };
        if s == 0 || e == 0 {
            return false;
        }
        let (s, e) = (s + self.inv_shift, e + self.inv_shift);
        let Some(utr) = self.sq.five_utr.as_deref() else { return false };
        let full = format!("{}{}", utr, self.sq.translateable);
        if e > full.len() as i64 {
            return false;
        }
        let fs = self.feature_seq(&self.alt_vfs);
        let Some(edited) = psubstr_replace(&full, s - 1, e - s + 1, strip_dash(&fs)) else { return false };
        psubstr(&edited, utr.len() as i64, Some(3)).unwrap_or("") != "ATG"
    }

    fn start_lost(&self) -> bool {
        cached(&self.c_start_lost, || (|| {
            if !self.overlaps_start_codon() {
                return false;
            }
            if self.ins_del_start_altered() && !(self.inframe_insertion() || self.inframe_deletion()) {
                return true;
            }
            if self.inv_start_altered() {
                return true;
            }
            let Some((r, a)) = self.peptide_alleles() else { return false };
            if r.is_empty() || a.is_empty() || a == "X" {
                return false;
            }
            self.c.tl_s == Some(1) && !a.ends_with(&r) && !a.starts_with(&r)
        })())
    }

    fn start_retained(&self) -> bool {
        if !self.overlaps_start_codon() {
            return false;
        }
        if self.pre.ref_length == self.pre.alt_length {
            !self.snp_start_altered()
        } else {
            !self.ins_del_start_altered()
        }
    }

    fn ins_del_stop_altered(&self) -> bool {
        cached(&self.c_ins_del_stop, || (|| {
            if !is_unambiguous_dna(&self.alt_vfs) || !self.overlaps_stop_codon() || !self.length_changes() {
                return false;
            }
            let (Some(cs), Some(ce), Some(ds)) = (self.c.cdna_s, self.c.cdna_e, self.c.cds_s) else { return false };
            if cs == 0 || ce == 0 || ds == 0 {
                return false;
            }
            let t = &self.sq.translateable;
            let full = format!("{}{}", t, self.sq.three_utr.as_deref().unwrap_or(""));
            let fs = self.feature_seq(&self.alt_vfs);
            let Some(edited) = psubstr_replace(&full, ds - 1, ce - cs + 1, strip_dash(&fs)) else { return false };
            if edited.len() < t.len() {
                return true;
            }
            let codon = psubstr(&edited, t.len() as i64 - 3, Some(3)).unwrap_or("");
            let pep = translate(self.tr.codon_table, codon);
            !(pep == "*")
        })())
    }

    fn stop_lost(&self) -> bool {
        cached(&self.c_stop_lost, || match self.peptide_alleles() {
            Some((r, a)) => !a.contains('*') && r.contains('*'),
            None => self.ins_del_stop_altered(),
        })
    }

    fn ref_eq_alt_sequence(&self) -> bool {
        let Some(ref_seq) = self.sq.peptide.as_deref() else { return false };
        let (r, a) = self.peptide_alleles().unwrap_or_default();
        if r == "X" && a == "X" {
            return false;
        }
        let (Some(ts), Some(te)) = (self.c.tl_s, self.c.tl_e) else { return false };
        if ts > ref_seq.len() as i64 && a.starts_with('*') {
            return true;
        }
        let Some(mut_seq) = psubstr_replace(ref_seq, ts - 1, te - ts + 1, &a) else { return false };
        let mut_sub = &mut_seq[..ref_seq.len().min(mut_seq.len())];
        let final_stop_len = if ref_seq.len() < mut_seq.len() { Some(mut_seq.len() - ref_seq.len()) } else { None };
        (Some(r.as_str()) == a.get(..1) && a.contains('*') && !r.is_empty())
            || (r.is_empty() && a.starts_with("") && a.contains('*') && false)
            || (ref_seq == mut_sub && matches!(final_stop_len, Some(l) if l < 3))
            || (r.contains('*') && r.find('*') == a.find('*'))
    }

    fn stop_retained(&self) -> bool {
        if self.partial_codon() || self.stop_lost() {
            return false;
        }
        cached(&self.c_stop_retained, || match self.peptide_alleles().map(|p| p.1) {
            Some(a) if !a.is_empty() => self.ref_eq_alt_sequence(),
            _ => self.length_changes() && self.overlaps_stop_codon() && !self.ins_del_stop_altered(),
        })
    }

    fn stop_gained(&self) -> bool {
        cached(&self.c_stop_gained, || if self.stop_retained() {
            false
        } else {
            match self.peptide_alleles() {
                Some((r, a)) => a.contains('*') && !r.contains('*'),
                None => false,
            }
        })
    }

    fn frameshift(&self) -> bool {
        cached(&self.c_frameshift, || (|| {
            if self.partial_codon() || self.stop_retained() {
                return false;
            }
            let (Some(s), Some(e)) = (self.c.cds_s, self.c.cds_e) else { return false };
            let Some(al) = seq_length(&self.alt_vfs) else { return false };
            (al - (e - s + 1)).abs() % 3 != 0
        })())
    }

    fn inframe_insertion(&self) -> bool {
        let codons = self.codon_alleles();
        if self.start_lost() {
            return false;
        }
        let Some((rc, ac)) = codons else { return false };
        if ac.len() <= rc.len() {
            return false;
        }
        let Some((r, mut a)) = self.peptide_alleles() else { return false };
        if self.start_retained() && a.ends_with(&r) {
            return false;
        }
        if let Some(i) = a.find('*') {
            if a.len() > i + 1 {
                a.truncate(i + 1);
            }
        }
        a.starts_with(&r) || a.ends_with(&r)
    }

    fn inframe_deletion(&self) -> bool {
        if self.partial_codon() {
            return false;
        }
        let Some((rc, ac)) = self.codon_alleles() else { return false };
        if ac.len() >= rc.len() {
            return false;
        }
        if rc.starts_with(&ac) || rc.ends_with(&ac) {
            return true;
        }
        let (r, a) = trim_seqs(&rc, &ac);
        a.is_empty() && r.len() % 3 == 0
    }

    fn missense(&self) -> bool {
        let Some((r, a)) = self.peptide_alleles() else { return false };
        if self.start_lost() || self.stop_lost() || self.stop_gained() || self.partial_codon() || self.stop_retained() {
            return false;
        }
        r != a && r.len() == a.len()
    }

    fn synonymous(&self) -> bool {
        let Some((r, a)) = self.peptide_alleles() else { return false };
        if r.is_empty() {
            return false;
        }
        a == r && !self.stop_retained() && !self.start_retained() && !a.contains('X') && !r.contains('X')
    }

    fn protein_altering(&self) -> bool {
        let Some((r, a)) = self.peptide_alleles() else { return false };
        if a.len() == r.len() {
            return false;
        }
        if r.starts_with('*') || a.starts_with('*') {
            return false;
        }
        if a.starts_with(&r) || a.ends_with(&r) {
            return false;
        }
        !(self.inframe_deletion() || self.start_lost() || self.frameshift())
    }

    fn coding_unknown(&self) -> bool {
        if self.pre.complete_overlap {
            return false;
        }
        let alt_pep_ok = self.alt_pep.as_deref().is_some_and(|p| !p.is_empty());
        let pa = self.peptide_alleles();
        let cond = !alt_pep_ok
            || pa.is_none()
            || self.alt_pep.as_deref().is_some_and(|p| p.contains('X'))
            || pa.as_ref().is_some_and(|(r, _)| r.contains('X'));
        self.within_cds()
            && cond
            && !(self.frameshift()
                || self.inframe_deletion()
                || self.protein_altering()
                || self.start_retained()
                || self.start_lost()
                || self.stop_retained()
                || self.stop_lost())
    }

    fn eval(&self, c: Csq) -> bool {
        use Csq::*;
        let tr = self.tr;
        match c {
            TranscriptAblation => self.pre.complete_overlap && self.deletion_allele(),
            TranscriptAmplification => self.pre.complete_overlap && self.tandem_repeat(),
            MatureMirna => self.within_mature_mirna(),
            SpliceAcceptor => self.acceptor(),
            SpliceDonor => self.donor(),
            StopGained => self.stop_gained(),
            Frameshift => self.frameshift(),
            StopLost => self.stop_lost(),
            StartLost => self.start_lost(),
            InframeInsertion => self.inframe_insertion(),
            InframeDeletion => self.inframe_deletion(),
            Missense => self.missense(),
            ProteinAltering => self.protein_altering(),
            SpliceDonor5thBase => self.fifth_base(),
            SpliceRegion => self.splice_region(),
            SpliceDonorRegion => self.donor_region(),
            SplicePolypyrimidine => self.polypyrimidine(),
            IncompleteTerminalCodon => self.partial_codon(),
            StartRetained => self.start_retained(),
            StopRetained => self.stop_retained(),
            Synonymous => self.synonymous(),
            CodingSequence => self.coding_unknown(),
            FivePrimeUtr => self.five_utr(),
            ThreePrimeUtr => self.three_utr(),
            NonCodingExon => self.non_coding_exon(),
            Intron => self.ie.intronic,
            Nmd => self.pre.within_feature && tr.biotype == "nonsense_mediated_decay",
            NonCodingTranscript => {
                self.pre.within_feature && !self.has_translation() && !self.non_coding_exon()
            }
            CodingTranscript => {
                !self.coding_unknown() && self.pre.complete_overlap && self.pre.within_feature && self.has_translation()
            }
            Upstream => self.upstream(),
            Downstream => self.downstream(),
            Intergenic | SequenceVariant => false,
            _ => false,
        }
    }

    fn consequences(&self) -> Vec<Csq> {
        let mut out = Vec::new();
        let mut assigned: Option<u32> = None;
        for &c in TRANSCRIPT_CSQS {
            if let Some(t) = assigned {
                if c.tier() > t {
                    break;
                }
            }
            if self.skip(c) {
                continue;
            }
            if self.eval(c) {
                out.push(c);
                if c.tier() <= 2 {
                    assigned = Some(c.tier());
                }
            }
        }
        if out.is_empty() {
            out.push(Csq::Intergenic);
        }
        out.sort_by_key(|c| c.rank());
        out
    }

    fn numbers(&self, exons: bool) -> Option<String> {
        let mut nums: Vec<usize> = if exons {
            self.exons_ov
                .iter()
                .filter(|&&i| overlap(self.vs, self.ve, self.tr.exons[i].start, self.tr.exons[i].end))
                .map(|&i| i + 1)
                .collect()
        } else {
            self.introns_ov
                .iter()
                .filter(|&&i| overlap(self.vs, self.ve, self.tr.introns[i].start, self.tr.introns[i].end))
                .map(|&i| i + 1)
                .collect()
        };
        if nums.is_empty() {
            return None;
        }
        nums.sort();
        let total = if exons { self.tr.exons.len() } else { self.tr.introns.len() };
        Some(if nums.len() > 1 {
            format!("{}-{}/{}", nums[0], nums[nums.len() - 1], total)
        } else {
            format!("{}/{}", nums[0], total)
        })
    }

    fn display_codon(&self, codon: Option<&str>, vfs: &str) -> Option<String> {
        let codon = codon.filter(|c| !c.is_empty())?;
        let mut d = codon.to_lowercase();
        let c = self.tr.coding.as_ref()?;
        if let Some(cs) = self.c.cdna_s {
            let phase = self.tr.first_exon_phase.max(0) as i64;
            let pos = (cs - c.cdna_coding_start + phase).rem_euclid(3);
            let fs = self.feature_seq(vfs);
            if fs != "-" {
                let p = pos as usize;
                if p <= d.len() {
                    let end = (p + fs.len()).min(d.len());
                    let up = d[p..end].to_uppercase();
                    d.replace_range(p..end, &up);
                }
            }
        }
        Some(d)
    }
}

fn intron_overlap(s: i64, e: i64, is: i64, ie: i64, insertion: bool) -> bool {
    overlap(s, e, is + 2, is + 7)
        || overlap(s, e, ie - 7, ie - 2)
        || overlap(s, e, is - 3, is - 1)
        || overlap(s, e, ie + 1, ie + 3)
        || (insertion && (s == is || e == ie || s == is + 2 || e == ie - 2))
}

fn trim_seqs(r: &str, a: &str) -> (String, String) {
    let (mut r, mut a) = (r.as_bytes(), a.as_bytes());
    while !r.is_empty() && !a.is_empty() && r[0] == a[0] {
        r = &r[1..];
        a = &a[1..];
    }
    while !r.is_empty() && !a.is_empty() && r[r.len() - 1] == a[a.len() - 1] {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    (String::from_utf8_lossy(r).into_owned(), String::from_utf8_lossy(a).into_owned())
}

#[derive(Clone, Debug)]
pub struct Options {
    pub hgvsc: bool,
    pub hgvsp: bool,
    pub numbers: bool,
    pub no_escape: bool,
    pub prediction: bool,
    pub remove_hgvsp_version: bool,
    pub is_reference: bool,
    /// --shift_3prime 1: consequences are predicted on the shifted variant.
    pub shift_3prime: bool,
    /// --shift_hgvs (default on)
    pub shift_hgvs: bool,
    /// The VF is a piece of a --minimal split: VEP's rejoin runs a first
    /// output pass over it whose HGVS calls leave shifted positions behind.
    pub split_piece: bool,
    /// The writer resets transcript coordinates before the --minimal rejoin
    /// (VCF and JSON output) rather than after it.
    pub split_reset_first: bool,
    /// The 3' shift from the restored record coordinates (see split_coords).
    pub split_shift: Option<Shift>,
    /// The unsplit record's coordinates for a --minimal piece: after the
    /// rejoin VEP resets the transcript variation's cached positions and
    /// recomputes them from the rejoined (original) feature.
    pub split_coords: Option<(i64, i64)>,
    pub up: i64,
    pub down: i64,
    /// get_max_shift_length: added to the up/downstream distances.
    pub max_shift: i64,
    /// Strand the input gave the alleles on. Alleles reach the engine on the
    /// forward strand; VEP's shift_feature_seqs rotates them on this strand.
    pub vf_strand: i64,
    /// RiboseqORFs: missing translation, cDNA and CDS starts read as 1.
    pub default_starts: bool,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            hgvsc: false,
            hgvsp: false,
            numbers: false,
            no_escape: false,
            prediction: false,
            remove_hgvsp_version: false,
            is_reference: false,
            shift_3prime: false,
            shift_hgvs: true,
            split_piece: false,
            split_reset_first: false,
            split_shift: None,
            split_coords: None,
            up: UPSTREAM_DISTANCE,
            down: DOWNSTREAM_DISTANCE,
            max_shift: 0,
            vf_strand: 1,
            default_starts: false,
        }
    }
}

/// Annotate one allele against one transcript.
pub fn annotate(
    tr: &Transcript,
    sq: &TrSeqs,
    vs: i64,
    ve: i64,
    ref_vfs: &str,
    alt_vfs: &str,
    var_class: &str,
    shift: Option<&Shift>,
    opts: &Options,
) -> TvaOut {
    // With --shift_3prime the predicates, positions and alleles are those of
    // the variant shifted 3' relative to the transcript; HGVS is computed from
    // the unshifted variant and the shift.
    let shifted = match shift {
        Some(sh) if opts.shift_3prime && !opts.is_reference && sh.length != 0 => {
            let off = sh.length * tr.strand;
            // shift_feature_seqs rotates the feature sequence by
            // seq_length - shift_length on the reverse strand, which is no
            // rotation at all once the shift is longer than the allele.
            let orig = if var_class == "deletion" { ref_vfs } else { alt_vfs };
            let seq_len = orig.len() as i64;
            let rotated = if tr.strand == -1 && sh.length > seq_len { orig.to_string() } else { sh.shifted_allele.clone() };
            let (r, a) = if var_class == "deletion" {
                (rotated, alt_vfs.to_string())
            } else {
                (ref_vfs.to_string(), rotated)
            };
            Some((vs + off, ve + off, r, a))
        }
        _ => None,
    };
    let mut t = match &shifted {
        Some((s, e, r, a)) => Tva::new_with(tr, sq, *s, *e, r, a, opts),
        None => Tva::new_with(tr, sq, vs, ve, ref_vfs, alt_vfs, opts),
    };
    t.prediction = opts.prediction;
    t.remove_hgvsp_version = opts.remove_hgvsp_version;
    t.vf_strand = opts.vf_strand;
    if shifted.is_some() {
        t.inv_shift = shift.map(|s| s.length).unwrap_or(0);
        t.unshifted_vs = Some(vs);
        let (_, _, uc) = t.coords_at(vs - t.vs);
        t.unshifted_cdna = Some((uc.cdna_s, uc.cdna_e));
        t.compute_intron_effects();
    }
    let t0 = if shifted.is_some() {
        let mut t0 = Tva::new_with(tr, sq, vs, ve, ref_vfs, alt_vfs, opts);
        // the TVA's pre-consequence predicates, and the predicate results
        // HGVS reuses from its cache, are those of the shifted variant
        t0.pre = t.pre.clone();
        t.start_lost();
        t.stop_lost();
        t.stop_retained();
        t.stop_gained();
        t.partial_codon();
        t.frameshift();
        t.ins_del_stop_altered();
        t.ins_del_start_altered();
        for (dst, src) in [
            (&t0.c_start_lost, &t.c_start_lost),
            (&t0.c_stop_lost, &t.c_stop_lost),
            (&t0.c_stop_retained, &t.c_stop_retained),
            (&t0.c_stop_gained, &t.c_stop_gained),
            (&t0.c_partial, &t.c_partial),
            (&t0.c_frameshift, &t.c_frameshift),
            (&t0.c_ins_del_stop, &t.c_ins_del_stop),
            (&t0.c_ins_del_start, &t.c_ins_del_start),
        ] {
            dst.set(src.get());
        }
        t0.prediction = opts.prediction;
        t0.remove_hgvsp_version = opts.remove_hgvsp_version;
        t0.vf_strand = opts.vf_strand;
        Some(t0)
    } else {
        None
    };
    let mut out = TvaOut { consequences: t.consequences(), within_cds: t.within_cds(), ..Default::default() };
    let pre = &t.pre;
    if pre.coding {
        out.translation_start = t.c.tl_s;
        out.translation_end = t.c.tl_e;
    }
    out.coding = pre.coding;
    out.cdna_start = t.c.cdna_s;
    out.cdna_end = t.c.cdna_e;
    out.cds_start = t.c.cds_s;
    out.cds_end = t.c.cds_e;
    if pre.intron {
        let n = t.numbers(false);
        out.intron_number = n.clone();
        if opts.numbers {
            out.intron = n;
        }
    }
    if pre.exon {
        out.exon_number = t.numbers(true);
        if opts.numbers {
            out.exon = out.exon_number.clone();
        }
    }
    if opts.default_starts {
        // the TranscriptVariation's own coordinates, codons and peptides
        out.translation_start = t.c.tl_s;
        out.translation_end = t.c.tl_e;
        if let (Some(a), Some(r)) = (t.alt_pep.as_deref().filter(|s| !s.is_empty()), t.ref_pep.as_deref().filter(|s| !s.is_empty())) {
            out.amino_acids = Some(if r != a { format!("{r}/{a}") } else { a.to_string() });
        }
        if let (Some(ad), Some(rd)) = (t.display_codon(t.alt_codon.as_deref(), &t.alt_vfs), t.display_codon(t.ref_codon.as_deref(), &t.ref_vfs)) {
            out.codons = Some(format!("{rd}/{ad}"));
        }
    }
    if out.consequences.iter().any(|c| matches!(c, Csq::Upstream | Csq::Downstream)) {
        let d = [vs - tr.start, vs - tr.end, ve - tr.start, ve - tr.end].iter().map(|x| x.abs()).min().unwrap();
        out.distance = Some(d);
    }
    if pre.within_feature {
        if pre.exon {
            out.cdna_position = Some(format_coords(t.c.cdna_s, t.c.cdna_e));
            if pre.coding {
                if let (Some(a), Some(r)) = (t.alt_pep.as_deref().filter(|s| !s.is_empty()), t.ref_pep.as_deref().filter(|s| !s.is_empty())) {
                    out.amino_acids = Some(if r != a { format!("{r}/{a}") } else { a.to_string() });
                }
                if let (Some(ad), Some(rd)) = (
                    t.display_codon(t.alt_codon.as_deref(), &t.alt_vfs),
                    t.display_codon(t.ref_codon.as_deref(), &t.ref_vfs),
                ) {
                    out.codons = Some(format!("{rd}/{ad}"));
                }
                // codon() runs shift_feature_seqs, which rotates the
                // variation_feature_seq the Allele column shows
                if let (Some(sh), true) = (shift.filter(|_| shifted.is_some()), t.c.tl_s.unwrap_or(0) != 0 && t.c.tl_e.unwrap_or(0) != 0) {
                    let n = if tr.strand == -1 { seq_length(alt_vfs).unwrap_or(0) - sh.length } else { sh.length };
                    if n > 0 && alt_vfs != "-" && !alt_vfs.is_empty() && is_all_nucleotides(alt_vfs) {
                        let a = if opts.vf_strand < 0 { revcomp(alt_vfs) } else { alt_vfs.to_string() };
                        let k = (n % a.len() as i64) as usize;
                        out.allele_override = Some(format!("{}{}", &a[k..], &a[..k]));
                    }
                }
                out.cds_position = Some(format_coords(t.c.cds_s, t.c.cds_e));
                out.protein_position = Some(format_coords(t.c.tl_s, t.c.tl_e));
            }
            if let Some((os, oe)) = opts.split_coords.filter(|&c| c != (vs, ve)) {
                let off = t.vs - vs;
                let tp = Tva::new_with(tr, sq, os + off, oe + off, &t.ref_vfs, &t.alt_vfs, opts);
                out.cdna_position = Some(format_coords(tp.c.cdna_s, tp.c.cdna_e));
                if pre.coding {
                    out.cds_position = Some(format_coords(tp.c.cds_s, tp.c.cds_e));
                    out.protein_position = Some(format_coords(tp.c.tl_s, tp.c.tl_e));
                }
            }
        }
        let offset = shift.map(|s| s.length).unwrap_or(0);
        let th = t0.as_ref().unwrap_or(&t);
        if opts.hgvsc && !opts.is_reference {
            let mut extra = None;
            out.hgvsc = crate::hgvs::hgvs_transcript_full(&th.hgvs_ctx(), shift, var_class, opts.shift_hgvs, &mut extra);
            out.hgvs_t_extra = extra;
            if offset != 0 && out.hgvsc.is_some() {
                out.hgvs_offset = Some(offset * tr.strand);
            }
        }
        if opts.hgvsp && !opts.is_reference {
            // tab output after a --minimal rejoin: the final hgvs_protein
            // runs on the original record's coordinates
            let tsplit = opts
                .split_coords
                .filter(|&c| c != (vs, ve) && t0.is_none())
                .map(|(os, oe)| Tva::new_with(tr, sq, os + t.vs - vs, oe + t.vs - vs, &t.ref_vfs, &t.alt_vfs, opts));
            let pshift = if tsplit.is_some() { opts.split_shift.as_ref() } else { shift };
            out.hgvsp = th.hgvs_protein_at(pshift, var_class, tsplit.as_ref(), shift).map(|p| if opts.no_escape { p } else { p.replace('=', "%3D") });
            if offset != 0 && out.hgvsp.is_some() {
                out.hgvs_offset = Some(offset * tr.strand);
            }
        }
        if opts.split_piece && opts.hgvsp && !opts.is_reference && pre.coding && shifted.is_none() {
            if let Some(sh) = shift.filter(|s| s.length != 0) {
                second_pass_positions(&mut out, tr, sq, vs, ve, ref_vfs, alt_vfs, var_class, sh, opts);
            }
        }
    }
    out
}

/// The n-th (from 0) TVA::hgvs_protein call on an allele, as plugins make
/// them. hgvs_protein keeps no result: each call recomputes, and from the
/// second on the alleles carry the first call's rotation
/// (shift_feature_seqs runs once) and the reference allele the previous
/// call's shifted sequence, so the variant is shifted again from its
/// original position as that different allele string.
#[allow(clippy::too_many_arguments)]
pub fn hgvs_protein_call(
    tr: &Transcript,
    sq: &TrSeqs,
    chrom: &[u8],
    vs: i64,
    ve: i64,
    ref_fwd: &str,
    alt_fwd: &str,
    var_class: &str,
    first_shift: Option<&Shift>,
    opts: &Options,
    n: usize,
    one_letter: bool,
) -> Option<String> {
    let mut t = Tva::new_with(tr, sq, vs, ve, ref_fwd, alt_fwd, opts);
    t.prediction = opts.prediction;
    t.remove_hgvsp_version = opts.remove_hgvsp_version;
    t.vf_strand = opts.vf_strand;
    t.one_letter.set(one_letter);
    match hgvs_call_state(tr, chrom, vs, ve, ref_fwd, alt_fwd, var_class, first_shift, opts, n) {
        None => t.hgvs_protein_at(first_shift, var_class, None, first_shift),
        Some((cur, state)) => {
            t.hgvs_state = Some(state);
            t.hgvs_protein_at(Some(&cur), var_class, None, Some(&cur))
        }
    }
}

/// The shift the n-th hgvs_protein call on an allele works with, and the
/// (alt, ref) alleles it sees, when it differs from the first call's.
#[allow(clippy::too_many_arguments)]
fn hgvs_call_state(
    tr: &Transcript,
    chrom: &[u8],
    vs: i64,
    ve: i64,
    ref_fwd: &str,
    alt_fwd: &str,
    var_class: &str,
    first_shift: Option<&Shift>,
    opts: &Options,
    n: usize,
) -> Option<(Shift, (String, String))> {
    let shift1 = first_shift.filter(|s| s.length != 0);
    let repeat = n > 0 && !opts.shift_3prime && opts.vf_strand == 1 && (var_class == "deletion" || var_class == "insertion");
    let sh1 = shift1.filter(|_| repeat)?;
    let len = alt_fwd.len() as i64;
    let rot = (if tr.strand == -1 { len - sh1.length } else { sh1.length }).max(0);
    let alt_state = if alt_fwd == "-" { alt_fwd.to_string() } else { rotate_left(alt_fwd, rot) };
    let shifted_ref = |sh: &Shift| if var_class == "deletion" { sh.shifted_allele.clone() } else { ref_fwd.to_string() };
    let mut cur = sh1.clone();
    for _ in 0..n {
        let r = shifted_ref(&cur);
        if let Some(sh) = genomic_shift(chrom, vs, ve, &r, &alt_state, var_class, tr.strand).filter(|s| s.length != 0) {
            cur = sh;
        }
    }
    let r = shifted_ref(&cur);
    Some((cur, (alt_state, r)))
}

/// The translation coordinates the n-th hgvs_protein call leaves on the
/// TranscriptVariation.
#[allow(clippy::too_many_arguments)]
pub fn hgvs_call_translation_coords(
    tr: &Transcript,
    chrom: &[u8],
    vs: i64,
    ve: i64,
    ref_fwd: &str,
    alt_fwd: &str,
    var_class: &str,
    first_shift: Option<&Shift>,
    opts: &Options,
    n: usize,
) -> Option<(Option<i64>, Option<i64>)> {
    let len = match hgvs_call_state(tr, chrom, vs, ve, ref_fwd, alt_fwd, var_class, first_shift, opts, n) {
        Some((cur, _)) => cur.length,
        None => first_shift.map(|s| s.length).unwrap_or(0),
    };
    if len == 0 {
        return None;
    }
    let off = tr.strand * len;
    Some(crate::transcript::first_last(&tr.genomic2pep(vs + off, ve + off)))
}

/// VEP's rejoin of --minimal split variants renders every piece once before
/// the real output. That first pass's hgvs_protein leaves the transcript
/// variation's CDS and translation coordinates, and both alleles' peptides,
/// recomputed at the 3' shifted position; the final output then shows those
/// for CDS_position, Protein_position and Amino_acids, while cDNA_position
/// and Codons keep their first-pass (unshifted) values.
#[allow(clippy::too_many_arguments)]
fn second_pass_positions(
    out: &mut TvaOut,
    tr: &Transcript,
    sq: &TrSeqs,
    vs: i64,
    ve: i64,
    ref_vfs: &str,
    alt_vfs: &str,
    var_class: &str,
    sh: &Shift,
    opts: &Options,
) {
    let off = sh.length * tr.strand;
    let orig = if var_class == "deletion" { ref_vfs } else { alt_vfs };
    let rotated = if tr.strand == -1 && sh.length > orig.len() as i64 { orig.to_string() } else { sh.shifted_allele.clone() };
    let (r, a) = if var_class == "deletion" { (rotated, alt_vfs.to_string()) } else { (ref_vfs.to_string(), rotated) };
    let ts = Tva::new_with(tr, sq, vs + off, ve + off, &r, &a, opts);
    // the tab writer resets the coordinates after the rejoin; the VCF and
    // JSON writers reset them before it, so the shifted ones survive
    let positions = opts.split_reset_first;
    if positions {
        out.protein_position = Some(format_coords(ts.c.tl_s, ts.c.tl_e));
    }
    if ts.c.tl_s.unwrap_or(0) == 0 || ts.c.tl_e.unwrap_or(0) == 0 {
        // hgvs_protein returned before recomputing the peptides
        return;
    }
    if positions {
        out.cds_position = Some(format_coords(ts.c.cds_s, ts.c.cds_e));
    }
    // shift_feature_seqs rotates variation_feature_seq too
    let n = if tr.strand == -1 { seq_length(alt_vfs).unwrap_or(0) - sh.length } else { sh.length };
    if n > 0 && alt_vfs != "-" && !alt_vfs.is_empty() {
        // the Allele column is on the input's strand
        let a = if opts.vf_strand < 0 { revcomp(alt_vfs) } else { alt_vfs.to_string() };
        let len = a.len() as i64;
        let k = (n % len) as usize;
        out.allele_override = Some(format!("{}{}", &a[k..], &a[..k]));
    }
    out.amino_acids = match (ts.alt_pep.as_deref().filter(|s| !s.is_empty()), ts.ref_pep.as_deref().filter(|s| !s.is_empty())) {
        (Some(a), Some(r)) => Some(if r != a { format!("{r}/{a}") } else { a.to_string() }),
        _ => None,
    };
}

/// The (ref, alt) peptides an allele holds after hgvs_protein deleted and
/// recomputed them at the 3' shifted position.
#[allow(clippy::too_many_arguments)]
pub fn shifted_peptides(
    tr: &Transcript,
    sq: &TrSeqs,
    vs: i64,
    ve: i64,
    ref_vfs: &str,
    alt_vfs: &str,
    var_class: &str,
    sh: &Shift,
    opts: &Options,
) -> (Option<String>, Option<String>) {
    let off = sh.length * tr.strand;
    let orig = if var_class == "deletion" { ref_vfs } else { alt_vfs };
    let rotated = if tr.strand == -1 && sh.length > orig.len() as i64 { orig.to_string() } else { sh.shifted_allele.clone() };
    let (r, a) = if var_class == "deletion" { (rotated, alt_vfs.to_string()) } else { (ref_vfs.to_string(), rotated) };
    let ts = Tva::new_with(tr, sq, vs + off, ve + off, &r, &a, opts);
    (ts.ref_pep.clone().filter(|s| !s.is_empty()), ts.alt_pep.clone().filter(|s| !s.is_empty()))
}

pub struct HgvsCtx<'a> {
    pub tr: &'a Transcript,
    pub sq: &'a TrSeqs,
    pub vs: i64,
    pub ve: i64,
    pub alt_vfs: &'a str,
    pub exon: bool,
    pub cds_s: Option<i64>,
    pub cds_e: Option<i64>,
    /// the variant's own strand (HGVS input on a reverse-strand transcript
    /// keeps strand -1)
    pub vf_strand: i64,
}

impl<'a> Tva<'a> {
    fn hgvs_ctx(&self) -> HgvsCtx<'_> {
        HgvsCtx {
            tr: self.tr,
            sq: self.sq,
            vs: self.vs,
            ve: self.ve,
            alt_vfs: &self.alt_vfs,
            exon: self.pre.exon,
            cds_s: self.c.cds_s,
            cds_e: self.c.cds_e,
            vf_strand: self.vf_strand,
        }
    }

    /// TranscriptVariationAllele::hgvs_protein
    /// `at`: the transcript variation's coordinates belong to another VF
    /// position (a --minimal piece whose record coordinates were restored).
    /// An unshifted allele keeps its cached codons and peptides; only the
    /// translation coordinates move.
    fn hgvs_protein_at(&self, shift: Option<&Shift>, var_class: &str, at: Option<&Tva>, piece: Option<&Shift>) -> Option<String> {
        if self.alt_vfs.bytes().any(|b| !b"ACGTacgt-".contains(&b)) {
            return None;
        }
        let tr = self.tr;
        let coding = tr.coding.as_ref()?;
        if !self.pre.coding {
            return None;
        }
        let l = shift.map(|s| s.length).unwrap_or(0);
        let len = seq_length(&self.alt_vfs).unwrap_or(0);
        // shift_feature_seqs rotates the VF-strand allele; on the reverse VF
        // strand that is the opposite rotation of ours
        let rotated = |l: i64| {
            let rot = (if tr.strand == -1 { len - l } else { l }).max(0);
            let rot = if self.vf_strand < 0 && len > 0 { (len - rot % len) % len } else { rot };
            rotate_left(&self.alt_vfs, rot)
        };
        // the shifted (forward-strand) deletion is stored as the ref's
        // variation_feature_seq, i.e. read on the VF strand
        let shifted_ref = |sh: &Shift| {
            if var_class == "deletion" {
                if self.vf_strand < 0 { revcomp(&sh.shifted_allele) } else { sh.shifted_allele.clone() }
            } else {
                self.ref_vfs.clone()
            }
        };
        // c: transcript variation coordinates; pc: where the peptides were
        // computed (they stay cached on the allele when nothing shifts)
        let (c, pc, alt_vfs, ref_vfs) = if let Some(a) = at {
            let pl = piece.map(|s| s.length).unwrap_or(0);
            let (alt1, ref1, c1) = match piece {
                Some(p) if pl != 0 => (rotated(pl), shifted_ref(p), self.coords_at(pl * tr.strand).2),
                _ => (self.alt_vfs.clone(), self.ref_vfs.clone(), self.c),
            };
            if l != 0 {
                let (_, _, c) = a.coords_at(l * tr.strand);
                let alt = if pl != 0 { alt1 } else { rotated(l) };
                (c, c, alt, shifted_ref(shift.unwrap()))
            } else {
                (a.c, c1, alt1, ref1)
            }
        } else if l != 0 {
            let (_, _, c) = self.coords_at(l * tr.strand);
            match &self.hgvs_state {
                Some((a, r)) => (c, c, a.clone(), r.clone()),
                None => (c, c, rotated(l), shifted_ref(shift.unwrap())),
            }
        } else {
            (self.c, self.c, self.alt_vfs.clone(), self.ref_vfs.clone())
        };
        let (ts, te) = (c.tl_s?, c.tl_e?);
        if ts == 0 || te == 0 {
            return None;
        }
        let pid = coding.protein_id.clone().unwrap_or_default();
        let ref_name = crate::transcript::versioned(&pid, if self.remove_hgvsp_version { None } else { coding.protein_version.as_deref() });
        let alt_codon = self.codon_for(&pc, &alt_vfs, false);
        let ref_codon = self.codon_for(&pc, &ref_vfs, true);
        let alt_pep = self.peptide_for(alt_codon.as_deref(), &alt_vfs);
        let ref_pep = self.peptide_for(ref_codon.as_deref(), &ref_vfs)?;
        if ref_pep.is_empty() {
            return None;
        }
        let mut n = Notation { start: ts, end: te, ref_: ref_pep.clone(), alt: alt_pep.clone().unwrap_or_default(), ..Default::default() };
        let alt_defined = alt_pep.is_some();
        if alt_defined && n.alt != n.ref_ {
            n = clip_alleles(n, true);
        }
        // _get_hgvs_protein_type
        let frameshift = self.frameshift_at(&c);
        if frameshift {
            n.typ = "fs".into();
        } else if alt_defined {
            n.ref_ = n.ref_.replacen('*', "X", 1);
            n.alt = n.alt.replacen('*', "X", 1);
            n.typ = if n.ref_ == "-" || n.ref_.is_empty() {
                "ins"
            } else if n.alt.is_empty() || n.alt == "-" {
                "del"
            } else if n.ref_.len() == 1 && n.alt.len() == 1 {
                ">"
            } else if (n.alt.len() != n.ref_.len()) || (n.alt.len() > 1 && n.ref_.len() > 1) {
                "delins"
            } else {
                ">"
            }
            .into();
        } else {
            let rl = strip_dash(&self.ref_vfs.replacen('-', "", 1)).len();
            let al = alt_vfs.replacen('-', "", 1).len();
            if al > 1 {
                n.typ = if n.start == n.end + 1 { "ins" } else if n.start != n.end { "delins" } else { ">" }.into();
            } else if rl > 1 {
                n.typ = "del".into();
            } else {
                return None;
            }
        }
        // _get_hgvs_peptides
        let alt_cds = self.alternate_cds(&c, &alt_vfs);
        if n.typ == "fs" {
            let alt_cds = alt_cds.as_deref()?;
            if !alt_cds.bytes().any(|b| b"ACGT-".contains(&b)) {
                return None;
            }
            let alt_trans = translate(1, alt_cds);
            let ref_trans = format!("{}*", self.sq.peptide.as_deref().unwrap_or(""));
            n.start = ts;
            if n.start > alt_trans.len() as i64 {
                n.alt = "del".into();
                n.typ = "del".into();
            } else {
                while n.start <= alt_trans.len() as i64 {
                    n.ref_ = psubstr(&ref_trans, n.start - 1, Some(1)).unwrap_or("").to_string();
                    n.alt = psubstr(&alt_trans, n.start - 1, Some(1)).unwrap_or("").to_string();
                    if n.ref_ == "*" && n.alt == "*" {
                        n.typ = "=".into();
                        break;
                    }
                    if n.ref_ != n.alt {
                        break;
                    }
                    n.start += 1;
                }
            }
        } else if n.typ == "ins" {
            n = self.check_peptides_post_var(n);
            if !n.alt.contains('*') {
                n = self.check_for_peptide_duplication(n);
            }
            if n.typ == "dup" {
                return Some(self.format_protein(&ref_name, n, alt_cds.as_deref()));
            }
            let min = n.start.min(n.end);
            n.ref_ = self.surrounding_peptides(min, n.original_ref.as_deref(), Some(2))?;
            if n.ref_.is_empty() {
                return None;
            }
        } else if n.typ == "del" {
            n = self.check_peptides_post_var(n);
        }
        let three = !self.one_letter.get();
        if three && n.ref_ != "-" {
            n.ref_ = seq3(&n.ref_);
        }
        if three && n.alt != "-" {
            n.alt = seq3(&n.alt);
        }
        if n.alt == "-" {
            n.alt = "del".into();
        }
        if self.start_lost() {
            n.alt = "?".into();
            n.typ = String::new();
        } else if n.typ == "del" {
            if n.ref_.bytes().any(|b| b.is_ascii_alphanumeric() || b == b'_') {
                n.alt = "del".into();
            } else {
                // _get_del_peptides
                let alt_cds = alt_cds.as_deref()?;
                let start = ts - 1;
                let at = translate(1, alt_cds);
                let a = psubstr(&at, start, None).unwrap_or("");
                n.alt = a.split('*').next().unwrap_or("").to_string();
                let full_ref = self.sq.peptide.as_deref().unwrap_or("");
                n.ref_ = psubstr(full_ref, start, None).unwrap_or("").to_string();
                n.start = ts;
                n = clip_alleles(n, true);
                n.alt = seq3(&n.alt);
                n.ref_ = seq3(&n.ref_);
            }
        } else if n.typ == "fs" {
            n.ref_ = n.ref_.chars().take(3).collect();
        }
        n.ref_ = n.ref_.replace("Xaa", "Ter");
        n.alt = n.alt.replace("Xaa", "Ter");
        Some(self.format_protein(&ref_name, n, alt_cds.as_deref()))
    }

    fn frameshift_at(&self, c: &Coords) -> bool {
        if self.partial_codon() || self.stop_retained() {
            return false;
        }
        let (Some(s), Some(e)) = (c.cds_s, c.cds_e) else { return false };
        let Some(al) = seq_length(&self.alt_vfs) else { return false };
        (al - (e - s + 1)).abs() % 3 != 0
    }

    fn surrounding_peptides(&self, pos: i64, original_ref: Option<&str>, len: Option<i64>) -> Option<String> {
        let mut rt = self.sq.peptide.clone().unwrap_or_default();
        if let Some(o) = original_ref {
            if o.starts_with('*') {
                rt.push_str(o);
            }
        }
        if rt.len() as i64 <= pos {
            return None;
        }
        Some(psubstr(&rt, pos - 1, len).unwrap_or("").to_string())
    }

    fn check_peptides_post_var(&self, mut n: Notation) -> Notation {
        let Some(post) = self.surrounding_peptides(n.end + 1, n.original_ref.as_deref(), None) else { return n };
        let mut seq = match n.typ.as_str() {
            "ins" => n.alt.clone(),
            "del" => n.ref_.clone(),
            _ => return n,
        };
        let post = post.as_bytes();
        let dl = seq.len() as i64;
        let mut k: i64 = 0;
        while k <= post.len() as i64 - dl {
            let Some(&first) = seq.as_bytes().first() else { break };
            if post.get(k as usize) == Some(&first) {
                n.start += 1;
                n.end += 1;
                seq.remove(0);
                seq.push(first as char);
            } else {
                break;
            }
            k += 1;
        }
        if n.typ == "ins" {
            n.alt = seq;
        } else {
            n.ref_ = seq;
        }
        n
    }

    fn check_for_peptide_duplication(&self, mut n: Notation) -> Notation {
        let ref_trans = translate(1, &self.sq.translateable);
        let mut up = psubstr(&ref_trans, 0, Some(n.start - 1)).unwrap_or("").to_string();
        up.push_str(&n.preseq);
        let al = n.alt.len() as i64;
        let tns = n.start - al - 1;
        if up.len() as i64 >= tns + al && tns >= 0 {
            let test = psubstr(&up, tns, Some(al)).unwrap_or("");
            if test == n.alt {
                n.typ = "dup".into();
                n.end = n.start - 1;
                n.start -= al;
                n.alt = seq3(&n.alt);
            }
        }
        n
    }

    fn stop_loss_extra_aa(&self, ref_var_pos: i64, fs: bool, alt_cds: Option<&str>) -> Option<i64> {
        if ref_var_pos == 0 {
            return None;
        }
        let alt_trans = translate(1, alt_cds?);
        let ref_len = self.sq.peptide.as_deref().map(|p| p.len()).unwrap_or(0) as i64;
        let idx = alt_trans.find('*')? as i64 + 1;
        let extra = if fs { idx - ref_var_pos } else { idx - 1 - ref_len };
        if extra > 0 { Some(extra) } else { None }
    }

    fn format_protein(&self, ref_name: &str, mut n: Notation, alt_cds: Option<&str>) -> String {
        let three = !self.one_letter.get();
        let prediction = self.prediction && three;
        let mut h = format!("{ref_name}:p.");
        if prediction {
            h.push('(');
        }
        let k = if three { 3 } else { 1 };
        let first3 = |s: &str| s.chars().take(k).collect::<String>();
        let last3 = |s: &str| {
            let c: Vec<char> = s.chars().collect();
            c[c.len().saturating_sub(k)..].iter().collect::<String>()
        };
        if n.ref_ == n.alt && n.typ != "fs" && n.typ != "ins" {
            h.push_str(&format!("{}{}=", n.ref_, n.start));
        } else if self.stop_lost() && (n.typ == "del" || n.typ == ">") {
            n.alt = first3(&n.alt);
            let extra = self.stop_loss_extra_aa(n.start - 1, false, alt_cds).map(|x| x.to_string()).unwrap_or("?".into());
            n.alt.push_str(&format!("extTer{extra}"));
            if three && n.ref_.len() > 3 && n.typ == "del" {
                h.push_str(&format!("{}{}_{}{}{}", first3(&n.ref_), n.start, last3(&n.ref_), n.end, n.alt));
            } else {
                h.push_str(&format!("{}{}{}", n.ref_, n.start, n.alt));
            }
        } else if n.typ == "dup" {
            if n.start < n.end {
                let d = if three { &n.alt } else { &n.ref_ };
                h.push_str(&format!("{}{}_{}{}dup", first3(d), n.start, last3(d), n.end));
            } else {
                h.push_str(&format!("{}{}dup", n.alt, n.start));
            }
        } else if n.typ == ">" {
            h.push_str(&format!("{}{}{}", n.ref_, n.start, n.alt));
        } else if n.typ == "delins" || n.typ == "ins" {
            if let Some(i) = n.alt.find("Ter") {
                let rest = &n.alt[i + 3..];
                let wlen = rest.bytes().take_while(|b| b.is_ascii_alphanumeric() || *b == b'_').count();
                if wlen > 0 {
                    n.alt = format!("{}Ter{}", &n.alt[..i], &rest[wlen..]);
                }
            }
            let rf = first3(&n.ref_);
            let rl = if n.ref_.ends_with('X') { "Ter".to_string() } else { last3(&n.ref_) };
            if n.ref_.ends_with('X') {
                if let Some(x) = self.stop_loss_extra_aa(n.start - 1, false, alt_cds) {
                    n.alt.push_str(&format!("extTer{x}"));
                }
            }
            if n.start == n.end && n.typ == "delins" {
                h.push_str(&format!("{}{}{}{}", rf, n.start, n.typ, n.alt));
            } else {
                if n.start > n.end {
                    std::mem::swap(&mut n.start, &mut n.end);
                }
                h.push_str(&format!("{}{}_{}{}{}{}", rf, n.start, rl, n.end, n.typ, n.alt));
            }
        } else if n.typ == "fs" {
            if n.alt == "Ter" {
                h.push_str(&format!("{}{}{}", n.ref_, n.start, n.alt));
            } else {
                let extra = self.stop_loss_extra_aa(n.start - 1, true, alt_cds).map(|x| x.to_string()).unwrap_or("?".into());
                h.push_str(&format!("{}{}{}fsTer{}", n.ref_, n.start, n.alt, extra));
            }
        } else if n.typ == "del" {
            if n.ref_.len() > 3 {
                h.push_str(&format!("{}{}_{}{}del", first3(&n.ref_), n.start, last3(&n.ref_), n.end));
            } else {
                h.push_str(&format!("{}{}del", n.ref_, n.start));
            }
        } else if n.start != n.end {
            h.push_str(&format!("{}{}_{}{}", n.ref_, n.start, n.alt, n.end));
        } else {
            h.push_str(&format!("{}{}{}", n.ref_, n.start, n.alt));
        }
        if prediction {
            h.push(')');
        }
        h
    }
}

pub fn rotate_left(s: &str, n: i64) -> String {
    if s.is_empty() {
        return String::new();
    }
    let mut v: Vec<u8> = s.as_bytes().to_vec();
    for _ in 0..n.max(0) {
        let c = v.remove(0);
        v.push(c);
    }
    String::from_utf8_lossy(&v).into_owned()
}

#[derive(Default, Clone, Debug)]
pub struct Notation {
    pub start: i64,
    pub end: i64,
    pub ref_: String,
    pub alt: String,
    pub typ: String,
    pub preseq: String,
    pub original_ref: Option<String>,
}

/// TranscriptVariationAllele::_clip_alleles. `protein` = numbering 'p'.
pub fn clip_alleles(mut n: Notation, protein: bool) -> Notation {
    let mut r = n.ref_.clone();
    let mut a = n.alt.clone();
    let (mut s, mut e) = (n.start, n.end);
    n.original_ref = Some(n.ref_.clone());
    let mut preseq = String::new();
    for _ in 0..n.ref_.len() {
        let nr = r.chars().next().map(|c| c.to_string()).unwrap_or_default();
        let na = a.chars().next().map(|c| c.to_string()).unwrap_or_default();
        if protein && nr == "*" && na == "*" {
            n.typ = "=".into();
            return n;
        }
        if nr == na {
            s += 1;
            if !r.is_empty() {
                r.remove(0);
            }
            if !a.is_empty() {
                a.remove(0);
            }
            preseq.push_str(&nr);
        } else {
            break;
        }
    }
    let len = r.len();
    for _ in 0..len {
        let nr = r.chars().last();
        let na = a.chars().last();
        if nr == na {
            r.pop();
            a.pop();
            e -= 1;
        } else {
            break;
        }
    }
    n.alt = a.clone();
    n.ref_ = r.clone();
    n.start = s;
    n.end = e;
    n.preseq = preseq.clone();
    if protein && r == a {
        n.typ = "=".into();
    } else if r != "-" && r.len() == 1 && a.len() == 1 && n.alt != n.ref_ {
        n.typ = ">".into();
    } else if r.is_empty() && !a.is_empty() {
        let prev = if preseq.len() >= a.len() { &preseq[preseq.len() - a.len()..] } else { preseq.as_str() };
        // numbering is unset when called from hgvs_transcript, so never a dup there
        let _ = prev;
        n.typ = "ins".into();
    } else if !r.is_empty() && a.is_empty() {
        n.typ = "del".into();
    }
    n
}

#[allow(dead_code)]
pub fn codon_translate(id: u8, c: &str) -> char {
    translate_codon(id, c.as_bytes()) as char
}

/// The first `(\d+)-(\d+)` in a string.
fn regex_lite_range(v: &str) -> Option<(i64, i64)> {
    let b = v.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_digit() {
            let s = i;
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
            if i < b.len() && b[i] == b'-' && i + 1 < b.len() && b[i + 1].is_ascii_digit() {
                let m = i + 1;
                let mut j = m;
                while j < b.len() && b[j].is_ascii_digit() {
                    j += 1;
                }
                return Some((v[s..i].parse().ok()?, v[m..j].parse().ok()?));
            }
        } else {
            i += 1;
        }
    }
    None
}
