//! Structural variant consequences: TranscriptStructuralVariation(Allele)
//! and the StructuralVariationFeature branches of VariationEffect.pm.
//!
//! The transcript mapping, intron/exon overlaps and UTR predicates are the
//! ones small variants use (BaseTranscriptVariation is shared in Perl too);
//! what differs is the pre-consequence predicates (_bvf_preds/_bvfo_preds
//! for SVs), the overlap consequence list (only those whose
//! variant_feature_class is BaseVariationFeature) and the SV branches of
//! the predicates themselves.

use super::{format_coords, overlap, Csq, Options, Tva, TvaOut};
use crate::transcript::{TrSeqs, Transcript};

/// Class-derived predicates of a StructuralVariationFeature.
#[derive(Clone, Debug)]
pub struct SvClass {
    pub term: String,
    /// _bvf_preds: deletion / decrease_length (class =~ /deletion|loss/i)
    pub del_pred: bool,
    /// _bvf_preds: insertion / increase_length (/insertion|duplication|gain|tandem/i)
    pub ins_pred: bool,
    /// _bvf_preds: chromosome_breakpoint (+ decrease_length)
    pub bp_pred: bool,
    // VariationEffect predicates on the SVF
    pub deletion: bool,
    pub insertion: bool,
    pub copy_number_gain: bool,
    pub copy_number_loss: bool,
    pub breakpoint: bool,
    /// StructuralVariationFeature::length (undef unless copy/deletion/
    /// duplication/inversion).
    pub length: Option<i64>,
}

fn has(s: &str, pat: &str) -> bool {
    s.to_ascii_lowercase().contains(pat)
}

impl SvClass {
    pub fn new(term: &str, start: i64, end: i64) -> SvClass {
        let loss = has(term, "loss");
        let tandem = term == "tandem_duplication" || term == "tandem_repeat" || has(term, "tandem");
        let duplication = has(term, "duplication") && !tandem;
        let gain = duplication || tandem || has(term, "gain");
        let deletion = loss || has(term, "deletion");
        let insertion = gain || has(term, "insertion");
        let breakpoint = has(term, "chromosome_breakpoint");
        let del_pred = has(term, "deletion") || has(term, "loss");
        let ins_pred = !del_pred && ["insertion", "duplication", "gain", "tandem"].iter().any(|p| has(term, p));
        let bp_pred = !del_pred && !ins_pred && term.contains("chromosome_breakpoint");
        let length = if ["copy", "deletion", "duplication", "inversion"].iter().any(|p| has(term, p)) {
            Some(end - start + 1)
        } else {
            None
        };
        SvClass {
            term: term.to_string(),
            del_pred,
            ins_pred,
            bp_pred,
            deletion,
            insertion,
            copy_number_gain: gain,
            copy_number_loss: loss,
            breakpoint,
            length,
        }
    }
}

/// One StructuralVariationOverlapAllele: the breakend it stands for
/// (the SVF itself when the variant has no breakends, or for allele 0).
#[derive(Clone, Debug)]
pub struct SvAllele {
    /// _compare_seq_region_names(breakend chr, feature chr)
    pub same_chr: bool,
    pub start: i64,
    pub end: i64,
}

/// Overlap consequences that apply to a StructuralVariationFeature on a
/// transcript, in @SORTED_OVERLAP_CONSEQUENCES (tier) order.
const SV_CSQS: &[Csq] = &[
    Csq::TranscriptAblation,
    Csq::TranscriptAmplification,
    Csq::MatureMirna,
    Csq::Frameshift,
    Csq::StopLost,
    Csq::StartLost,
    Csq::FeatureElongation,
    Csq::FeatureTruncation,
    Csq::InframeInsertion,
    Csq::InframeDeletion,
    Csq::SplicePolypyrimidine,
    Csq::StartRetained,
    Csq::CodingSequence,
    Csq::FivePrimeUtr,
    Csq::ThreePrimeUtr,
    Csq::NonCodingExon,
    Csq::Intron,
    Csq::Nmd,
    Csq::NonCodingTranscript,
    Csq::CodingTranscript,
    Csq::Upstream,
    Csq::Downstream,
];

impl<'a> Tva<'a> {
    fn sv_build(tr: &'a Transcript, sq: &'a TrSeqs, vs: i64, ve: i64, class: &SvClass, up: i64, down: i64) -> Tva<'a> {
        // An empty alternate keeps _get_differing_regions at [0, end-start],
        // as StructuralVariationOverlapAllele defines it.
        let mut t = Tva::build_bare(tr, sq, vs, ve, "", "", up, down, false);
        t.sv = Some(class.clone());
        if t.pre.complete_overlap {
            t.sv_early = true;
            let p = &mut t.pre;
            p.intron = false;
            p.intron_boundary = false;
            p.exon = false;
            p.utr = false;
            p.coding = false;
            p.non_coding = false;
        }
        t
    }

    fn svc(&self) -> &SvClass {
        self.sv.as_ref().expect("SV predicates on a non-SV")
    }

    fn complete_within(&self, s: i64, e: i64) -> bool {
        self.vs >= s && self.ve <= e
    }

    fn sv_exon_complete_within(&self) -> bool {
        self.tr.exons.iter().any(|e| self.complete_within(e.start, e.end))
    }

    fn sv_frameshift(&self) -> bool {
        let c = self.svc();
        (c.deletion || c.copy_number_loss) && self.sv_exon_complete_within() && c.length.unwrap_or(0) % 3 != 0
    }

    fn sv_inframe_deletion(&self) -> bool {
        let c = self.svc();
        c.deletion
            && self.cds.len() == 1
            && self.cds[0].is_coord()
            && self.sv_exon_complete_within()
            && c.length.unwrap_or(0) % 3 == 0
    }

    fn sv_start_lost(&self) -> bool {
        if !self.overlaps_start_codon() {
            return false;
        }
        let Some(c) = &self.tr.coding else { return false };
        let (crs, cre) = (c.region_start, c.region_end);
        if self.tr.strand == 1 {
            overlap(crs, crs + 2, self.vs, self.ve)
        } else {
            overlap(cre - 2, cre, self.vs, self.ve)
        }
    }

    fn sv_stop_lost(&self) -> bool {
        if !self.svc().deletion {
            return false;
        }
        let Some(c) = &self.tr.coding else { return false };
        let (crs, cre) = (c.region_start, c.region_end);
        if self.tr.strand == 1 {
            overlap(cre - 2, cre, self.vs, self.ve)
        } else {
            overlap(crs, crs + 2, self.vs, self.ve)
        }
    }

    fn sv_coding_unknown(&self) -> bool {
        if self.pre.complete_overlap {
            return false;
        }
        self.within_cds() && !(self.sv_inframe_deletion() || self.sv_frameshift())
    }

    fn sv_feature_truncation(&self, a: &SvAllele) -> bool {
        let c = self.svc();
        let tr = self.tr;
        if c.breakpoint && a.same_chr && overlap(a.start, a.end, tr.start, tr.end) {
            return true;
        }
        if !self.within_cdna() {
            return false;
        }
        let within = self.pre.within_feature;
        let partial = within && !self.pre.complete_overlap && (self.ve > tr.end || self.vs < tr.start);
        (partial || self.complete_within(tr.start, tr.end)) && (c.copy_number_loss || c.deletion)
    }

    fn sv_eval(&self, csq: Csq, a: &SvAllele) -> bool {
        use Csq::*;
        let c = self.svc();
        let tr = self.tr;
        match csq {
            TranscriptAblation => self.pre.complete_overlap && c.deletion,
            TranscriptAmplification => self.pre.complete_overlap && c.copy_number_gain,
            MatureMirna => self.within_mature_mirna(),
            Frameshift => self.sv_frameshift(),
            StopLost => self.sv_stop_lost(),
            StartLost => self.sv_start_lost(),
            FeatureElongation => {
                self.within_cdna() && self.complete_within(tr.start, tr.end) && (c.copy_number_gain || c.insertion)
            }
            FeatureTruncation => self.sv_feature_truncation(a),
            InframeInsertion => false,
            InframeDeletion => self.sv_inframe_deletion(),
            SplicePolypyrimidine => self.polypyrimidine(),
            // _ins_del_start_altered is 0 for SV alleles
            StartRetained => self.overlaps_start_codon(),
            CodingSequence => self.sv_coding_unknown(),
            FivePrimeUtr => self.five_utr(),
            ThreePrimeUtr => self.three_utr(),
            NonCodingExon => self.non_coding_exon(),
            Intron => self.ie.intronic,
            Nmd => self.pre.within_feature && tr.biotype == "nonsense_mediated_decay",
            NonCodingTranscript => self.pre.within_feature && !self.has_translation() && !self.non_coding_exon(),
            CodingTranscript => {
                !self.sv_coding_unknown() && self.pre.complete_overlap && self.pre.within_feature && self.has_translation()
            }
            Upstream => self.upstream(),
            Downstream => self.downstream(),
            _ => false,
        }
    }

    fn sv_consequences(&self, a: &SvAllele) -> Vec<Csq> {
        let mut out = Vec::new();
        let mut assigned: Option<u32> = None;
        for &c in SV_CSQS {
            if let Some(t) = assigned {
                if c.tier() > t {
                    break;
                }
            }
            if self.skip(c) {
                continue;
            }
            if self.sv_eval(c, a) {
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
}

/// Annotate a structural variant (`vs`..`ve`) against one transcript, one
/// result per StructuralVariationOverlapAllele.
#[allow(clippy::too_many_arguments)]
pub fn annotate_sv(
    tr: &Transcript,
    sq: &TrSeqs,
    vs: i64,
    ve: i64,
    class: &SvClass,
    alleles: &[SvAllele],
    opts: &Options,
) -> Vec<TvaOut> {
    let t = Tva::sv_build(tr, sq, vs, ve, class, opts.up, opts.down);
    let pre = &t.pre;
    let mut base = TvaOut { within_cds: t.within_cds(), ..Default::default() };
    if pre.coding {
        base.translation_start = t.c.tl_s;
        base.translation_end = t.c.tl_e;
        base.coding = true;
    }
    if opts.numbers {
        if pre.exon {
            base.exon = t.numbers(true);
        }
        if pre.intron {
            base.intron = t.numbers(false);
        }
    }
    base.cdna_start = t.c.cdna_s;
    base.cdna_end = t.c.cdna_e;
    if pre.within_feature && pre.exon {
        base.cdna_position = Some(format_coords(t.c.cdna_s, t.c.cdna_e));
        if pre.coding {
            base.cds_position = Some(format_coords(t.c.cds_s, t.c.cds_e));
            base.protein_position = Some(format_coords(t.c.tl_s, t.c.tl_e));
        }
    }
    alleles
        .iter()
        .map(|a| {
            let mut o = base.clone();
            o.consequences = t.sv_consequences(a);
            if o.consequences.iter().any(|c| matches!(c, Csq::Upstream | Csq::Downstream)) {
                let d = [vs - tr.start, vs - tr.end, ve - tr.start, ve - tr.end].iter().map(|x| x.abs()).min().unwrap();
                o.distance = Some(d);
            }
            o
        })
        .collect()
}
