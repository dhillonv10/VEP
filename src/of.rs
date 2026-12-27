//! Port of Bio::EnsEMBL::VEP::OutputFactory and its VEP_output, Tab, VCF
//! and JSON subclasses: per-allele output hashes, the pick family of
//! filters, and line formatting.

use crate::annotation::ChromIndex;
use crate::config::Config;
use crate::constants::{field_description, DEFAULT_OUTPUT_COLS, FLAG_FIELDS};
use crate::effects::{annotate, format_coords, genomic_shift, overlap, Csq, Options, Shift, TvaOut};
use crate::genomic;
use crate::json::J;
use crate::seq::revcomp;
use crate::transcript::{TrSeqs, Transcript};
use crate::variant::Vf;
use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, OnceLock};

/// An output value: scalar or list (Perl arrayref).
#[derive(Clone, Debug, PartialEq)]
pub enum V {
    S(String),
    L(Vec<String>),
    /// Pre-encoded JSON (GA4GH VRS object in JSON output).
    Raw(String),
    /// A nested hash (plugin results in JSON output).
    H(Vec<(String, V)>),
    /// undef (a plugin result without a value)
    Undef,
    /// A list of nested values (plugin results in JSON output).
    A(Vec<V>),
}

impl V {
    pub fn s(x: impl Into<String>) -> V {
        V::S(x.into())
    }
    /// convert_arrayref
    pub fn join(&self, sep: &str) -> String {
        match self {
            V::S(s) | V::Raw(s) => s.clone(),
            V::L(l) => l.join(sep),
            V::H(_) => "HASH".into(),
            V::A(l) => l.iter().map(|x| if matches!(x, V::H(_)) { "HASH".into() } else { x.join(sep) }).collect::<Vec<_>>().join(sep),
            V::Undef => String::new(),
        }
    }
}

pub type Hash = BTreeMap<String, V>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFmt {
    Vep,
    Tab,
    Vcf,
    Json,
}

/// Output-relevant parameters, resolved once.
pub struct OutCfg {
    pub fmt: OutFmt,
    pub terms: String,
    pub no_escape: bool,
    pub pick_order: Vec<String>,
    pub most_severe: bool,
    pub summary: bool,
    pub pick: bool,
    pub pick_allele: bool,
    pub per_gene: bool,
    pub pick_allele_gene: bool,
    pub flag_pick: bool,
    pub flag_pick_allele: bool,
    pub flag_pick_allele_gene: bool,
    pub coding_only: bool,
    /// --cell_type, split on commas
    pub cell_type: Vec<String>,
    pub no_intergenic: bool,
    pub process_ref_homs: bool,
    pub variant_class: bool,
    pub allele_number: bool,
    pub show_ref_allele: bool,
    pub uploaded_allele: bool,
    pub minimal: bool,
    pub ambiguity: bool,
    pub hgvsg: bool,
    /// --hgvsg_use_accession: chromosome -> the reference name HGVSg uses
    /// (its RefSeq_genomic / NC_ synonym); others use the chromosome name
    pub hgvsg_ref: HashMap<String, String>,
    pub hgvsg_use_accession: bool,
    /// variant_recoder's vcf_string (VariationFeature_to_output_hash)
    pub vcf_string: bool,
    /// variant_recoder (is_vr): var_synonyms is the input variant's own
    /// synonym list
    pub is_vr: bool,
    pub hgvsc: bool,
    pub hgvsp: bool,
    pub spdi: bool,
    pub ga4gh_vrs: bool,
    pub numbers: bool,
    pub symbol: bool,
    pub ccds: bool,
    pub protein: bool,
    pub canonical: bool,
    pub biotype: bool,
    pub mane_select: bool,
    pub mane_plus_clinical: bool,
    pub tsl: bool,
    pub appris: bool,
    pub transcript_version: bool,
    pub gene_version: bool,
    pub total_length: bool,
    pub shift_3prime: bool,
    pub shift_genomic: bool,
    /// --shift_hgvs (default on): 3' shift indels for HGVS notation
    pub shift_hgvs: bool,
    pub shift_length: bool,
    pub hgvsp_use_prediction: bool,
    pub remove_hgvsp_version: bool,
    pub keep_csq: bool,
    pub vcf_info_field: String,
    pub flag_fields: Vec<String>,
    /// Columns for tab / vcf output.
    pub fields: Vec<String>,
    /// Custom header pairs [name, description] (GFF/GTF sources and --custom).
    pub custom_headers: Vec<(String, String)>,
    pub plugins: std::sync::Arc<crate::plugins::PluginSet>,
    pub plugin_headers: Vec<(String, String)>,
    pub field_order: HashMap<String, usize>,
    pub input_is_vcf: bool,
    pub delimiter: String,
    pub assembly: Option<String>,
    pub vep_compat: bool,
    pub up: i64,
    pub down: i64,
    pub no_stats: bool,
    pub uniprot: bool,
    pub domains: bool,
    pub gene_phenotype: bool,
    pub xref_refseq: bool,
    pub refseq_or_merged: bool,
    pub flag_gencode_primary: bool,
    pub mirna: bool,
    /// --sift / --polyphen mode (p, s or b)
    pub sift: Option<String>,
    pub polyphen: Option<String>,
    pub polyphen_analysis: String,
    pub var_synonyms: bool,
    pub clinvar_somatic_classification: bool,
    pub clin_sig_allele: bool,
    pub pubmed: bool,
    pub max_af: bool,
    /// enabled %FREQUENCY_KEYS groups
    pub freq_groups: Vec<String>,
}

pub const VCF_COLS: &[&str] = &[
    "Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature_type", "Feature", "BIOTYPE", "EXON", "INTRON",
    "HGVSc", "HGVSp", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons",
    "Existing_variation",
];

/// OutputFactory::flag_fields
pub fn flag_fields(cfg: &Config) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for (flag, fields) in FLAG_FIELDS {
        if cfg.on(flag) {
            for f in *fields {
                if !out.iter().any(|x| x == f) {
                    out.push(f.to_string());
                }
            }
        }
    }
    out
}

impl OutCfg {
    pub fn new(cfg: &Config, custom_headers: Vec<(String, String)>, plugins: std::sync::Arc<crate::plugins::PluginSet>, input_is_vcf: bool) -> OutCfg {
        let plugin_headers = plugins.headers();
        let fmt = match cfg.str_or("output_format", "vep") {
            "vcf" => OutFmt::Vcf,
            "tab" => OutFmt::Tab,
            "json" => OutFmt::Json,
            _ => OutFmt::Vep,
        };
        let ff = flag_fields(cfg);
        let user_fields = cfg.list("fields");
        let fields: Vec<String> = if !user_fields.is_empty() {
            user_fields
        } else {
            match fmt {
                OutFmt::Vcf => {
                    let mut f: Vec<String> = VCF_COLS.iter().map(|s| s.to_string()).collect();
                    for x in &ff {
                        if !VCF_COLS.contains(&x.as_str()) {
                            f.push(x.clone());
                        }
                    }
                    f.extend(plugin_headers.iter().map(|h| h.0.clone()));
                    f.extend(custom_headers.iter().map(|h| h.0.clone()));
                    f
                }
                OutFmt::Tab => {
                    let mut f: Vec<String> = DEFAULT_OUTPUT_COLS.iter().map(|s| s.to_string()).collect();
                    f.extend(ff.iter().cloned());
                    f.extend(plugin_headers.iter().map(|h| h.0.clone()));
                    f.extend(custom_headers.iter().map(|h| h.0.clone()));
                    f
                }
                _ => ff.clone(),
            }
        };
        let field_order = ff.iter().enumerate().map(|(i, f)| (f.clone(), i)).collect();
        let (up, down) = cfg.distances();
        OutCfg {
            fmt,
            terms: cfg.str_or("terms", "SO").to_string(),
            no_escape: cfg.on("no_escape"),
            pick_order: cfg.list("pick_order"),
            most_severe: cfg.on("most_severe"),
            summary: cfg.on("summary"),
            pick: cfg.on("pick"),
            pick_allele: cfg.on("pick_allele"),
            per_gene: cfg.on("per_gene"),
            pick_allele_gene: cfg.on("pick_allele_gene"),
            flag_pick: cfg.on("flag_pick"),
            flag_pick_allele: cfg.on("flag_pick_allele"),
            flag_pick_allele_gene: cfg.on("flag_pick_allele_gene"),
            coding_only: cfg.on("coding_only"),
            cell_type: cfg.list("cell_type"),
            no_intergenic: cfg.on("no_intergenic"),
            process_ref_homs: cfg.on("process_ref_homs"),
            variant_class: cfg.on("variant_class"),
            allele_number: cfg.on("allele_number"),
            show_ref_allele: cfg.on("show_ref_allele"),
            uploaded_allele: cfg.on("uploaded_allele"),
            minimal: cfg.int("minimal") == Some(1),
            ambiguity: cfg.on("ambiguity"),
            hgvsg: cfg.on("hgvsg"),
            hgvsg_ref: HashMap::new(),
            hgvsg_use_accession: cfg.on("hgvsg_use_accession"),
            vcf_string: cfg.on("vcf_string"),
            is_vr: cfg.on("is_vr"),
            hgvsc: cfg.on("hgvsc"),
            hgvsp: cfg.on("hgvsp"),
            spdi: cfg.on("spdi"),
            ga4gh_vrs: cfg.on("ga4gh_vrs"),
            numbers: cfg.on("numbers"),
            symbol: cfg.on("symbol"),
            ccds: cfg.on("ccds"),
            protein: cfg.on("protein"),
            canonical: cfg.on("canonical"),
            biotype: cfg.on("biotype"),
            mane_select: cfg.on("mane_select"),
            mane_plus_clinical: cfg.on("mane_plus_clinical"),
            tsl: cfg.on("tsl"),
            appris: cfg.on("appris"),
            transcript_version: cfg.on("transcript_version"),
            gene_version: cfg.on("gene_version"),
            total_length: cfg.on("total_length"),
            shift_3prime: cfg.on("shift_3prime"),
            shift_genomic: cfg.on("shift_genomic"),
            shift_hgvs: cfg.s("shift_hgvs") != Some("0"),
            shift_length: cfg.on("shift_length"),
            hgvsp_use_prediction: cfg.on("hgvsp_use_prediction"),
            remove_hgvsp_version: cfg.on("remove_hgvsp_version"),
            keep_csq: cfg.on("keep_csq"),
            uniprot: cfg.on("uniprot"),
            domains: cfg.on("domains"),
            gene_phenotype: cfg.on("gene_phenotype"),
            xref_refseq: cfg.on("xref_refseq"),
            refseq_or_merged: cfg.on("refseq") || cfg.on("merged"),
            flag_gencode_primary: cfg.on("flag_gencode_primary"),
            mirna: cfg.on("mirna"),
            sift: cfg.s("sift").filter(|v| cfg.on("sift") && !v.is_empty()).map(|v| v.to_string()),
            polyphen: cfg.s("polyphen").filter(|v| cfg.on("polyphen") && !v.is_empty()).map(|v| v.to_string()),
            polyphen_analysis: cfg.str_or("polyphen_analysis", "humvar").to_string(),
            var_synonyms: cfg.on("var_synonyms"),
            clinvar_somatic_classification: cfg.on("clinvar_somatic_classification"),
            clin_sig_allele: cfg.s("clin_sig_allele").map(|v| v != "0").unwrap_or(true),
            pubmed: cfg.on("pubmed"),
            max_af: cfg.on("max_af"),
            // OutputFactory::JSON::new turns on af_1kg and all gnomAD groups
            freq_groups: crate::colocated::FREQUENCY_KEYS
                .iter()
                .filter(|(g, _)| cfg.on(g) || (cfg.s("output_format") == Some("json") && *g != "af"))
                .map(|(g, _)| g.to_string())
                .collect(),
            vcf_info_field: cfg.s("vcf_info_field").filter(|s| !s.is_empty()).unwrap_or("CSQ").to_string(),
            flag_fields: ff,
            fields,
            custom_headers,
            plugins,
            plugin_headers,
            field_order,
            input_is_vcf,
            delimiter: match cfg.s("delimiter") {
                Some(d) if d.contains('+') => " ".to_string(),
                Some(d) => d.to_string(),
                None => "\t".to_string(),
            },
            assembly: cfg.s("assembly").map(|s| s.to_string()),
            vep_compat: cfg.on("gff_vep_compat"),
            up,
            down,
            no_stats: cfg.on("no_stats"),
        }
    }

    fn any_pick(&self) -> bool {
        self.pick || self.pick_allele || self.per_gene || self.pick_allele_gene
    }
}

/// The transcripts VEP would load for one input buffer on one chromosome:
/// those in the cache regions of the buffer's (non-skipped) variants and
/// breakends, filtered to the variants' min/max range
/// (AnnotationSource::get_all_features_by_InputBuffer). Variants VEP skips
/// (vep_skip) still meet any of these transcripts that they overlap.
#[derive(Clone, Debug, Default)]
pub struct Vis {
    pub blocks: std::collections::HashSet<i64>,
    pub min: i64,
    pub max: i64,
    pub up_down: i64,
}

pub const CACHE_REGION_SIZE: i64 = 1_000_000;

impl Vis {
    /// get_regions_from_coords
    pub fn add(&mut self, start: i64, end: i64) {
        let (start, end) = if start > end { (end, start) } else { (start, end) };
        if self.blocks.is_empty() && self.min == 0 && self.max == 0 {
            self.min = start;
            self.max = end;
        } else {
            self.min = self.min.min(start);
            self.max = self.max.max(end);
        }
        // int(($_ - 1) / $cache_region_size) truncates toward zero
        let rs = (start - self.up_down - 1) / CACHE_REGION_SIZE;
        let re = (end + self.up_down - 1) / CACHE_REGION_SIZE;
        for b in rs..=re {
            self.blocks.insert(b);
        }
    }

    pub fn visible(&self, tr: &Transcript) -> bool {
        if self.blocks.is_empty() || !overlap(tr.start, tr.end, self.min - self.up_down, self.max + self.up_down) {
            return false;
        }
        // features fetched for block b overlap [b*size+1, (b+1)*size]
        let b0 = (tr.start - 1).div_euclid(CACHE_REGION_SIZE);
        let b1 = (tr.end - 1).div_euclid(CACHE_REGION_SIZE);
        (b0..=b1).any(|b| self.blocks.contains(&b))
    }
}

/// Per-chromosome annotation context.
pub struct ChromCtx<'a> {
    /// Chromosome name of the annotation source.
    pub chr: String,
    pub index: &'a ChromIndex,
    pub seqs: &'a [OnceLock<Arc<TrSeqs>>],
    pub seq: &'a [u8],
    pub vep_compat: bool,
    pub vis: Option<&'a Vis>,
    /// Regulatory features (--regulatory with a cache).
    pub regs: Option<&'a crate::regfeat::RegIndex>,
    /// This buffer's regulatory region order (see regfeat::buffer_order).
    pub reg_rank: Option<&'a HashMap<i64, usize>>,
    /// Other chromosomes named by breakends in the buffer: VEP loads their
    /// transcripts too, and compares them with the buffer's variants by
    /// position alone (InputBuffer::get_overlapping_vfs).
    pub mates: Vec<ChromCtx<'a>>,
}

impl<'a> ChromCtx<'a> {
    pub fn tr_seqs(&self, i: usize) -> Arc<TrSeqs> {
        self.seqs[i].get_or_init(|| Arc::new(self.index.transcripts[i].build_seqs(self.seq, self.vep_compat))).clone()
    }

    /// The context and transcript index an allele was annotated against.
    pub fn at(&self, a: &Ann) -> Option<(&ChromCtx<'a>, usize)> {
        let ti = a.tr?;
        match a.mate {
            Some(m) => self.mates.get(m).map(|c| (c, ti)),
            None => Some((self, ti)),
        }
    }

    pub fn transcript(&self, a: &Ann) -> Option<&Transcript> {
        self.at(a).map(|(c, ti)| &c.index.transcripts[ti])
    }

    fn visible(&self, ti: usize) -> bool {
        self.vis.is_some_and(|v| v.visible(&self.index.transcripts[ti]))
    }
}

/// One VariationFeatureOverlapAllele.
#[derive(Clone, Debug)]
pub struct Ann {
    /// Transcript index in the chromosome index (None: intergenic).
    pub tr: Option<usize>,
    pub allele: String,
    pub allele_number: usize,
    pub is_reference: bool,
    pub r: TvaOut,
    pub shift: Option<Shift>,
    pub pick: bool,
    /// Coordinates of the split VF this allele was annotated on, when it was
    /// merged into another VF by --minimal rejoin (VEP keeps the piece as
    /// the TranscriptVariation's variation feature).
    pub vf_coords: Option<(i64, i64)>,
    /// Index into ChromCtx::mates when the transcript is on another
    /// chromosome (structural variant breakends).
    pub mate: Option<usize>,
    /// Regulatory feature index in ChromCtx::regs (tr is None then).
    pub reg: Option<usize>,
}

/// One VariationFeatureOverlap (a transcript, or the intergenic region).
#[derive(Clone, Debug)]
pub struct Vfo {
    pub key: String,
    /// a MotifFeatureVariation (listed after the RegulatoryFeatureVariations)
    pub motif: bool,
    pub tr: Option<usize>,
    /// Reference allele first, then alternates.
    pub alleles: Vec<Ann>,
    pub affects_cds: bool,
}

#[derive(Clone, Debug, Default)]
pub struct VfAnn {
    pub tvs: Vec<Vfo>,
    /// RegulatoryFeatureVariations (by stable id), then MotifFeatureVariations
    pub regs: Vec<Vfo>,
    pub intergenic: Option<Vfo>,
}

/// _raw_allele_hashes: (seq, is_reference, allele_number)
pub fn raw_alleles(vf: &Vf) -> Vec<(String, bool, usize)> {
    let alleles: Vec<&str> = vf.allele_string.split('/').collect();
    let mut ref_allele = alleles.first().copied().unwrap_or("").to_string();
    if ref_allele.is_empty() {
        ref_allele = "-".into();
    }
    let mut seen = std::collections::HashSet::new();
    let mut uniq: Vec<String> = Vec::new();
    for a in &alleles {
        let a = if a.is_empty() { "-".to_string() } else { a.to_string() };
        if seen.insert(a.clone()) {
            uniq.push(a);
        }
    }
    let mut out = vec![(ref_allele.clone(), true, 0usize)];
    let mut n = vf.base_allele_number;
    for a in uniq {
        if a == ref_allele {
            continue;
        }
        n += 1;
        if a == "*" || a == "<DEL:*>" {
            continue;
        }
        out.push((a, false, n));
    }
    out
}

/// StructuralVariationFeature::get_breakends: only breakpoint classes
/// have breakends.
pub fn sv_breakends(vf: &Vf) -> &[crate::variant::Breakend] {
    match &vf.sv {
        Some(sv) if sv.class_so_term.contains("breakpoint") => &sv.breakends,
        _ => &[],
    }
}

/// The SVF's own breakend string set by _parse_breakends: ".REF" when any
/// breakend is placed left of its mate, "REF." otherwise.
fn sv_own_string(vf: &Vf) -> String {
    let bnds = sv_breakends(vf);
    let mut r: Option<String> = None;
    for a in vf.allele_string.split('/') {
        if bnds.iter().any(|b| b.string == a) {
            continue;
        }
        // ^[\.]?([ACGTN]+)[\.]?$
        let t = a.strip_prefix('.').unwrap_or(a);
        let t = t.strip_suffix('.').unwrap_or(t);
        r = if !t.is_empty() && t.bytes().all(|b| b"ACGTN".contains(&b)) { Some(t.to_string()) } else { None };
    }
    let r = r.unwrap_or_else(|| "N".into());
    let left = bnds.iter().any(|b| b.string.starts_with('[') || b.string.starts_with(']'));
    if left { format!(".{r}") } else { format!("{r}.") }
}

/// Transcripts a structural variant meets in one chromosome context:
/// those whose up/downstream-extended span overlaps the variant or one of
/// its breakend positions (compared by position alone, as VEP does),
/// among the transcripts VEP loaded for the buffer.
pub fn sv_candidates(vf: &Vf, c: &ChromCtx, oc: &OutCfg) -> Vec<usize> {
    let (up, down) = (oc.up, oc.down);
    let flank = up.max(down);
    let span = |ti: usize| {
        let tr = &c.index.transcripts[ti];
        (tr.start - if tr.strand == 1 { up } else { down }, tr.end + if tr.strand == 1 { down } else { up })
    };
    let mut out: Vec<usize> = Vec::new();
    let (lo, hi) = (vf.start.min(vf.end), vf.start.max(vf.end));
    for ti in c.index.query(lo, hi, flank) {
        let (fs, fe) = span(ti);
        if overlap(vf.start, vf.end, fs, fe) {
            out.push(ti);
        }
    }
    for b in sv_breakends(vf) {
        for ti in c.index.query(b.pos, b.pos, flank) {
            let (fs, fe) = span(ti);
            if overlap(b.pos, b.pos, fs, fe) {
                out.push(ti);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out.retain(|&ti| c.visible(ti));
    out
}

/// Annotate a StructuralVariationFeature (TranscriptStructuralVariation
/// and IntergenicStructuralVariation).
fn annotate_sv_vf(vf: &Vf, ctx: Option<&ChromCtx>, oc: &OutCfg) -> VfAnn {
    use crate::effects::{annotate_sv, SvAllele, SvClass};
    let term = vf.class_so_term();
    let class = SvClass::new(&term, vf.start, vf.end);
    let opts = Options { numbers: oc.numbers, up: oc.up, down: oc.down, ..Default::default() };
    let bnds = sv_breakends(vf);
    let own = if bnds.is_empty() { String::new() } else { sv_own_string(vf) };
    let mut out = VfAnn::default();
    if let Some(ctx) = ctx {
        let all = std::iter::once((None, ctx)).chain(ctx.mates.iter().enumerate().map(|(i, c)| (Some(i), c)));
        for (mate, c) in all {
            // the SVF's own chromosome is the buffer's (source) chromosome
            let vf_same = mate.is_none();
            for ti in sv_candidates(vf, c, oc) {
                let tr: &Transcript = &c.index.transcripts[ti];
                // StructuralVariationOverlap::new
                let mut items: Vec<(String, usize, SvAllele)> = Vec::new();
                if bnds.is_empty() {
                    // its breakend is an empty hash: never within the feature
                    items.push((term.clone(), 1, SvAllele { same_chr: false, start: vf.start, end: vf.end }));
                } else {
                    let close = |same: bool, s: i64, e: i64| same && overlap(s, e, tr.start - 5000, tr.end + 5000);
                    if close(vf_same, vf.start, vf.end) {
                        items.push((own.clone(), 0, SvAllele { same_chr: vf_same, start: vf.start, end: vf.end }));
                    }
                    for (i, b) in bnds.iter().enumerate() {
                        let same = b.chr.eq_ignore_ascii_case(&tr.chrom);
                        if close(same, b.pos, b.pos) {
                            items.push((b.string.clone(), i + 1, SvAllele { same_chr: same, start: b.pos, end: b.pos }));
                        }
                    }
                }
                let svas: Vec<SvAllele> = items.iter().map(|x| x.2.clone()).collect();
                let rs = if svas.is_empty() { vec![] } else { annotate_sv(tr, &c.tr_seqs(ti), vf.start, vf.end, &class, &svas, &opts) };
                let affects_cds = rs.iter().any(|r| r.within_cds);
                let anns: Vec<Ann> = items
                    .into_iter()
                    .zip(rs)
                    .map(|((allele, num, _), r)| Ann {
                        tr: Some(ti),
                        allele,
                        allele_number: num,
                        is_reference: false,
                        r,
                        shift: None,
                        pick: false,
                        vf_coords: None,
                        mate,
                        reg: None,
                    })
                    .collect();
                // transcript_structural_variations is keyed by transcript
                if let Some(p) = out.tvs.iter().position(|v| v.key == tr.tv_key()) {
                    out.tvs.remove(p);
                }
                out.tvs.push(Vfo { motif: false, key: tr.tv_key(), tr: Some(ti), alleles: anns, affects_cds });
            }
        }
    }
    // regulation_structural_variations, in feature order
    if let Some(ri) = ctx.and_then(|c| c.regs) {
        let mut coords = vec![(vf.start, vf.end)];
        coords.extend(bnds.iter().filter(|b| b.chr == vf.chr).map(|b| (b.pos, b.pos)));
        let mut hits = ri.overlapping(&coords);
        let rank = ctx.and_then(|c| c.reg_rank);
        // get_all_RegulatoryFeatureStructuralVariations, then the motif ones
        hits.sort_by_key(|&fi| (ri.feats[fi].is_motif(), crate::regfeat::buffer_order(&ri.feats[fi], rank)));
        for fi in hits {
            let f = &ri.feats[fi];
            let mut items: Vec<(String, usize, SvAllele)> = Vec::new();
            if bnds.is_empty() {
                items.push((term.clone(), 1, SvAllele { same_chr: false, start: vf.start, end: vf.end }));
            } else {
                let close = |s: i64, e: i64| overlap(s, e, f.start - 5000, f.end + 5000);
                if close(vf.start, vf.end) {
                    items.push((own.clone(), 0, SvAllele { same_chr: true, start: vf.start, end: vf.end }));
                }
                for (i, b) in bnds.iter().enumerate() {
                    if b.chr == vf.chr && close(b.pos, b.pos) {
                        items.push((b.string.clone(), i + 1, SvAllele { same_chr: true, start: b.pos, end: b.pos }));
                    }
                }
            }
            let anns: Vec<Ann> = items
                .into_iter()
                .map(|(allele, num, sva)| {
                    let mut cons = crate::regfeat::sv_consequences(vf.start, vf.end, &class, &sva, f);
                    if f.is_motif() {
                        cons = cons.into_iter().map(crate::regfeat::motif_csq).collect();
                    }
                    let r = TvaOut { consequences: cons, ..Default::default() };
                    Ann { tr: None, allele, allele_number: num, is_reference: false, r, shift: None, pick: false, vf_coords: None, mate: None, reg: Some(fi) }
                })
                .collect();
            out.regs.push(Vfo { motif: f.is_motif(), key: f.stable_id.clone(), tr: None, alleles: anns, affects_cds: false });
        }
    }
    out.tvs.sort_by(|a, b| a.key.cmp(&b.key));
    if out.tvs.is_empty() {
        // IntergenicStructuralVariation: with breakends no allele is close
        // to the (absent) feature, so it has none.
        let mut anns = Vec::new();
        if bnds.is_empty() {
            let r = TvaOut { consequences: vec![Csq::Intergenic], ..Default::default() };
            anns.push(Ann { tr: None, allele: term.clone(), allele_number: 1, is_reference: false, r, shift: None, pick: false, vf_coords: None, mate: None, reg: None });
        }
        out.intergenic = Some(Vfo { motif: false, key: String::new(), tr: None, alleles: anns, affects_cds: false });
    }
    out
}

/// The n-th TVA::hgvs_protein call on an annotated allele (for plugins).
/// The translation coordinates the n-th hgvs_protein call leaves on the
/// TranscriptVariation: those of the HGVS-shifted variant.
pub fn plugin_hgvs_translation_coords(vf: &Vf, a: &Ann, ctx: &ChromCtx, ti: usize, oc: &OutCfg, n: usize) -> (Option<i64>, Option<i64>) {
    let tr = &ctx.index.transcripts[ti];
    let fwd = |s: &str| if vf.strand < 0 && s != "-" { crate::seq::revcomp(s) } else { s.to_string() };
    let ref_seq = raw_alleles(vf)[0].0.clone();
    let so_class = vf.class_so_term();
    let var_class = crate::vcf::var_class_display(&so_class);
    let opts = Options { shift_3prime: oc.shift_3prime, shift_hgvs: oc.shift_hgvs, up: oc.up, down: oc.down, vf_strand: vf.strand, ..Options::default() };
    let shift = if oc.shift_hgvs || oc.shift_3prime {
        a.shift.clone().or_else(|| genomic_shift(ctx.seq, vf.start, vf.end, &fwd(&ref_seq), &fwd(&a.allele), var_class, tr.strand))
    } else {
        None
    };
    crate::effects::hgvs_call_translation_coords(tr, ctx.seq, vf.start, vf.end, &fwd(&ref_seq), &fwd(&a.allele), var_class, shift.as_ref(), &opts, n)
        .unwrap_or((a.r.translation_start, a.r.translation_end))
}

/// The peptides a plugin sees when the output's hgvs_protein already ran
/// with a 3' shift: None when they are still the unshifted ones.
pub fn plugin_shifted_peptides(vf: &Vf, a: &Ann, ctx: &ChromCtx, ti: usize, oc: &OutCfg) -> Option<(Option<String>, Option<String>)> {
    if !oc.hgvsp || a.r.hgvsp.is_none() || !(oc.shift_hgvs || oc.shift_3prime) {
        return None;
    }
    let tr = &ctx.index.transcripts[ti];
    let sq = ctx.tr_seqs(ti);
    let fwd = |s: &str| if vf.strand < 0 && s != "-" { crate::seq::revcomp(s) } else { s.to_string() };
    let ref_seq = raw_alleles(vf)[0].0.clone();
    let so_class = vf.class_so_term();
    let var_class = crate::vcf::var_class_display(&so_class);
    let shift = a.shift.clone().or_else(|| genomic_shift(ctx.seq, vf.start, vf.end, &fwd(&ref_seq), &fwd(&a.allele), var_class, tr.strand))?;
    if shift.length == 0 {
        return None;
    }
    let opts = Options { shift_hgvs: oc.shift_hgvs, shift_3prime: oc.shift_3prime, up: oc.up, down: oc.down, vf_strand: vf.strand, ..Options::default() };
    Some(crate::effects::shifted_peptides(tr, &sq, vf.start, vf.end, &fwd(&ref_seq), &fwd(&a.allele), var_class, &shift, &opts))
}

pub fn plugin_hgvs_protein(vf: &Vf, a: &Ann, ctx: &ChromCtx, ti: usize, oc: &OutCfg, n: usize, one_letter: bool) -> Option<String> {
    if a.is_reference || vf.is_sv() {
        return None;
    }
    let tr = &ctx.index.transcripts[ti];
    let sq = ctx.tr_seqs(ti);
    let (vs, ve) = (vf.start, vf.end);
    let fwd = |s: &str| if vf.strand < 0 && s != "-" { crate::seq::revcomp(s) } else { s.to_string() };
    let ref_seq = raw_alleles(vf)[0].0.clone();
    let so_class = vf.class_so_term();
    let var_class = crate::vcf::var_class_display(&so_class);
    let opts = Options {
        prediction: oc.hgvsp_use_prediction && !one_letter,
        remove_hgvsp_version: oc.remove_hgvsp_version,
        shift_3prime: oc.shift_3prime,
        shift_hgvs: oc.shift_hgvs,
        up: oc.up,
        down: oc.down,
        vf_strand: vf.strand,
        ..Options::default()
    };
    let shift = if oc.shift_hgvs || oc.shift_3prime {
        a.shift.clone().or_else(|| genomic_shift(ctx.seq, vs, ve, &fwd(&ref_seq), &fwd(&a.allele), var_class, tr.strand))
    } else {
        None
    };
    crate::effects::hgvs_protein_call(tr, &sq, ctx.seq, vs, ve, &fwd(&ref_seq), &fwd(&a.allele), var_class, shift.as_ref(), &opts, n, one_letter)
}

/// Annotate one variation feature against the transcripts of its chromosome.
pub fn annotate_vf(vf: &Vf, ctx: Option<&ChromCtx>, oc: &OutCfg) -> VfAnn {
    if vf.is_sv() {
        return annotate_sv_vf(vf, ctx, oc);
    }
    let alleles = raw_alleles(vf);
    let need_ref = oc.process_ref_homs || vf.unique_ind;
    let so_class = vf.class_so_term();
    let var_class = crate::vcf::var_class_display(&so_class);
    let ref_seq = alleles[0].0.clone();
    // alleles are given on the VF's strand; the engine works on the forward
    // strand (a TVA's feature_seq is the allele flipped to the transcript)
    let fwd = |s: &str| if vf.strand < 0 && s != "-" { crate::seq::revcomp(s) } else { s.to_string() };
    let fref = fwd(&ref_seq);
    let opts = Options {
        hgvsc: oc.hgvsc || oc.plugins.needs().hgvs,
        hgvsp: oc.hgvsp,
        numbers: oc.numbers,
        no_escape: oc.no_escape,
        prediction: oc.hgvsp_use_prediction,
        remove_hgvsp_version: oc.remove_hgvsp_version,
        is_reference: false,
        shift_3prime: oc.shift_3prime,
        shift_hgvs: oc.shift_hgvs,
        split_piece: vf.first || vf.merge_with.is_some(),
        split_reset_first: matches!(oc.fmt, OutFmt::Vcf | OutFmt::Json),
        split_shift: None,
        split_coords: vf.split_coords,
        up: oc.up,
        down: oc.down,
        max_shift: 0,
        vf_strand: vf.strand,
        default_starts: false,
    };
    let mut opts = opts;
    let want_shift = ((oc.hgvsc || oc.hgvsp || oc.plugins.needs().hgvs) && oc.shift_hgvs) || oc.shift_3prime;
    let mut out = VfAnn::default();
    if let Some(ctx) = ctx {
        let (up, down) = (oc.up, oc.down);
        let flank = up.max(down);
        let (lo, hi) = (vf.start.min(vf.end), vf.start.max(vf.end));
        let mut shift_cache: HashMap<(String, i64), Option<Shift>> = HashMap::new();
        let overlapping: Vec<usize> = ctx
            .index
            .query(lo, hi, flank)
            .into_iter()
            .filter(|&ti| {
                let tr: &Transcript = &ctx.index.transcripts[ti];
                let fs = tr.start - if tr.strand == 1 { up } else { down };
                let fe = tr.end + if tr.strand == 1 { down } else { up };
                overlap(vf.start, vf.end, fs, fe)
            })
            // variants VEP skipped only meet transcripts loaded for others
            .filter(|&ti| !vf.vep_skip || ctx.visible(ti))
            .collect();
        if oc.shift_3prime {
            // TranscriptVariation::new shifts every allele for every
            // transcript before any consequence is predicted, so the
            // up/downstream predicates see the VF's maximum shift length.
            let mut max = 0;
            for &ti in &overlapping {
                let strand = ctx.index.transcripts[ti].strand;
                for (seq, is_ref, _) in &alleles {
                    if *is_ref {
                        continue;
                    }
                    let sh = shift_cache
                        .entry((seq.clone(), strand))
                        .or_insert_with(|| genomic_shift(ctx.seq, vf.start, vf.end, &fref, &fwd(seq), var_class, strand));
                    if let Some(sh) = sh {
                        max = max.max(sh.length);
                    }
                }
            }
            opts.max_shift = max;
        }
        for ti in overlapping {
            let tr: &Transcript = &ctx.index.transcripts[ti];
            let sq = ctx.tr_seqs(ti);
            let mut anns = Vec::new();
            let mut affects_cds = false;
            for (seq, is_ref, num) in &alleles {
                if *is_ref && !need_ref {
                    continue;
                }
                let shift = if want_shift && !*is_ref {
                    shift_cache
                        .entry((seq.clone(), tr.strand))
                        .or_insert_with(|| genomic_shift(ctx.seq, vf.start, vf.end, &fref, &fwd(seq), var_class, tr.strand))
                        .clone()
                } else {
                    None
                };
                // after the tab writer's rejoin, hgvs_protein shifts again
                // from the record's restored coordinates
                // (the first piece finds its own shift again; the others are
                // shifted as the first piece's class, against the record)
                let split_shift = match vf.split_coords {
                    Some(_) if vf.first => shift.clone(),
                    Some((os, oe)) if want_shift && !*is_ref && !opts.split_reset_first && (os, oe) != (vf.start, vf.end) => {
                        let class = vf.split_class.as_deref().unwrap_or(var_class);
                        genomic_shift(ctx.seq, os, oe, &fref, &fwd(seq), class, tr.strand)
                    }
                    _ => None,
                };
                let o = Options { is_reference: *is_ref, split_shift, ..opts.clone() };
                let r = annotate(tr, &sq, vf.start, vf.end, &fref, &fwd(seq), var_class, shift.as_ref(), &o);
                if !*is_ref && r.within_cds {
                    affects_cds = true;
                }
                anns.push(Ann { tr: Some(ti), allele: seq.clone(), allele_number: *num, is_reference: *is_ref, r, shift, pick: false, vf_coords: None, mate: None, reg: None });
            }
            out.tvs.push(Vfo { motif: false, key: tr.tv_key(), tr: Some(ti), alleles: anns, affects_cds });
        }
        // AnnotationType::RegFeat::annotate_InputBuffer
        if let Some(ri) = ctx.regs {
            for fi in ri.overlapping(&[(vf.start, vf.end)]) {
                let f = &ri.feats[fi];
                // the motif feature's sequence, on its strand
                let mf_seq = f.matrix.as_ref().map(|_| {
                    let s = ctx.seq.get((f.start - 1).max(0) as usize..(f.end as usize).min(ctx.seq.len())).unwrap_or(&[]);
                    let s = String::from_utf8_lossy(s).to_uppercase();
                    if f.strand < 0 { crate::seq::revcomp(&s) } else { s }
                });
                let mut anns = Vec::new();
                for (seq, is_ref, num) in &alleles {
                    if *is_ref && !need_ref {
                        continue;
                    }
                    let mut cons = crate::regfeat::small_consequences(vf.start, vf.end, &ref_seq, seq, f);
                    let mut motif = None;
                    if let (Some(m), Some(ms)) = (&f.matrix, &mf_seq) {
                        cons = cons.into_iter().map(crate::regfeat::motif_csq).collect();
                        motif = Some(crate::regfeat::motif_allele(vf.start, vf.end, vf.strand, seq, &ref_seq, f, m, ms.as_bytes()));
                    }
                    let r = TvaOut { consequences: cons, motif, ..Default::default() };
                    anns.push(Ann { tr: None, allele: seq.clone(), allele_number: *num, is_reference: *is_ref, r, shift: None, pick: false, vf_coords: None, mate: None, reg: Some(fi) });
                }
                // MotifFeatureVariations are keyed by dbID (sorted as text)
                let key = if f.is_motif() { f.db_id.to_string() } else { f.stable_id.clone() };
                out.regs.push(Vfo { motif: f.is_motif(), key, tr: None, alleles: anns, affects_cds: false });
            }
            sort_regs(&mut out.regs, ri);
        }
    }
    out.tvs.sort_by(|a, b| a.key.cmp(&b.key));
    if out.tvs.is_empty() {
        let mut anns = Vec::new();
        // the IntergenicVariation is made once the allele string is final
        let alleles = match &vf.freq_allele_string {
            Some(a) => raw_alleles(&Vf { allele_string: a.clone(), ..vf.clone() }),
            None => alleles,
        };
        for (seq, is_ref, num) in &alleles {
            if *is_ref && !need_ref {
                continue;
            }
            let r = TvaOut { consequences: vec![Csq::Intergenic], ..Default::default() };
            // IntergenicVariationAllele_to_output_hash runs genomic_shift
            // when shifting with --shift_genomic
            let shift = match ctx {
                Some(ctx) if oc.shift_3prime && oc.shift_genomic && !*is_ref => {
                    genomic_shift(ctx.seq, vf.start, vf.end, &fref, &fwd(seq), var_class, 1)
                }
                _ => None,
            };
            anns.push(Ann { tr: None, allele: seq.clone(), allele_number: *num, is_reference: *is_ref, r, shift, pick: false, vf_coords: None, mate: None, reg: None });
        }
        out.intergenic = Some(Vfo { motif: false, key: String::new(), tr: None, alleles: anns, affects_cds: false });
    }
    out
}

/// 0 for RegulatoryFeatureVariations, 1 for MotifFeatureVariations (the
/// latter are not produced: VEP 115 caches carry no motif features)
fn reg_kind(v: &Vfo) -> u8 {
    u8::from(v.motif)
}

/// get_all_RegulatoryFeatureVariations, then get_all_MotifFeatureVariations:
/// each sorted by key.
fn sort_regs(v: &mut [Vfo], _ri: &crate::regfeat::RegIndex) {
    v.sort_by(|a, b| reg_kind(a).cmp(&reg_kind(b)).then(a.key.cmp(&b.key)));
}

/// rejoin_variants_in_InputBuffer: merge the annotations of split
/// multi-allelic records back into the first piece.
pub fn rejoin(first: &mut VfAnn, other: VfAnn, other_allele_string: &str, coords: (i64, i64)) {
    for mut tv in other.tvs {
        tv.key = format!("{}_{}", other_allele_string, tv.key);
        for a in tv.alleles.iter_mut() {
            a.vf_coords = Some(coords);
        }
        first.tvs.push(tv);
    }
    first.tvs.sort_by(|a, b| a.key.cmp(&b.key));
    for mut rv in other.regs {
        rv.key = format!("{}_{}", other_allele_string, rv.key);
        for a in rv.alleles.iter_mut() {
            a.vf_coords = Some(coords);
        }
        first.regs.push(rv);
    }
    first.regs.sort_by(|a, b| reg_kind(a).cmp(&reg_kind(b)).then(a.key.cmp(&b.key)));
    if let Some(iv) = other.intergenic {
        match first.intergenic.as_mut() {
            Some(oiv) => oiv.alleles.extend(iv.alleles.into_iter().filter(|a| !a.is_reference)),
            None => first.intergenic = Some(iv),
        }
    }
}

// ---------------------------------------------------------------- pick

#[derive(Clone, Debug)]
struct PickInfo {
    idx: usize,
    vals: HashMap<&'static str, i64>,
}

fn pick_info(idx: usize, a: &Ann, ctx: Option<&ChromCtx>) -> PickInfo {
    let mut v: HashMap<&'static str, i64> = HashMap::new();
    for (k, d) in [
        ("mane_select", 1),
        ("mane_plus_clinical", 1),
        ("canonical", 1),
        ("ccds", 1),
        ("length", 0),
        ("biotype", 1),
        ("tsl", 100),
        ("appris", 100),
        ("ensembl", 1),
        ("refseq", 1),
    ] {
        v.insert(k, d);
    }
    if let Some((ctx, ti)) = ctx.and_then(|c| c.at(a)) {
        let tr = &ctx.index.transcripts[ti];
        v.insert("mane_select", if tr.mane_select { 0 } else { 1 });
        v.insert("mane_plus_clinical", if tr.mane_plus_clinical { 0 } else { 1 });
        v.insert("canonical", if tr.canonical { 0 } else { 1 });
        v.insert("biotype", if tr.biotype == "protein_coding" { 0 } else { 1 });
        v.insert("ccds", if !ctx.vep_compat && tr.ccds.as_deref().is_some_and(|c| c != "-") { 0 } else { 1 });
        match tr.source.to_lowercase().as_str() {
            "ensembl" => {
                v.insert("ensembl", 0);
            }
            "refseq" => {
                v.insert("refseq", 0);
            }
            _ => {}
        }
        let len = if tr.coding.is_some() { ctx.tr_seqs(ti).translateable.len() as i64 } else { tr.length };
        v.insert("length", -len);
        if let Some(t) = &tr.tsl {
            let s = format!("tsl{t}");
            if let Some(d) = tsl_digits(&s) {
                v.insert("tsl", d);
            }
        }
        // lower APPRIS is best: m/([A-Za-z]).+(\d+)/, alternatives + 10
        if let Some((_, val)) = tr.cache.as_ref().and_then(|c| c.attribs.iter().find(|(k, _)| k == "appris")) {
            if let Some(g) = appris_grade(val) {
                v.insert("appris", g);
            }
        }
    }
    PickInfo { idx, vals: v }
}

fn appris_grade(val: &str) -> Option<i64> {
    let b = val.as_bytes();
    let first = b.iter().position(|c| c.is_ascii_alphabetic())?;
    // greedy .+ leaves the last digit for (\d+), after at least one char
    let last = b.iter().rposition(|c| c.is_ascii_digit())?;
    if last < first + 2 {
        return None;
    }
    let mut g = (b[last] - b'0') as i64;
    if b[first] == b'a' {
        g += 10;
    }
    if g == 0 {
        None
    } else {
        Some(g)
    }
}

fn tsl_digits(s: &str) -> Option<i64> {
    let i = s.find("tsl")?;
    let d: String = s[i + 3..].chars().take_while(|c| c.is_ascii_digit()).collect();
    let n: i64 = d.parse().ok()?;
    if n == 0 {
        None
    } else {
        Some(n)
    }
}

/// pick_worst_VariationFeatureOverlapAllele over `cands` (indices into `all`).
fn pick_worst(cands: &[usize], all: &[&Ann], order: &[String], ctx: Option<&ChromCtx>) -> Option<usize> {
    if cands.is_empty() {
        return None;
    }
    if cands.len() == 1 {
        return Some(cands[0]);
    }
    let mut infos: Vec<PickInfo> = cands.iter().map(|&i| pick_info(i, all[i], ctx)).collect();
    for cat in order {
        let key: &'static str = match cat.as_str() {
            "mane_select" => "mane_select",
            "mane_plus_clinical" => "mane_plus_clinical",
            "canonical" => "canonical",
            "ccds" => "ccds",
            "length" => "length",
            "biotype" => "biotype",
            "tsl" => "tsl",
            "appris" => "appris",
            "ensembl" => "ensembl",
            "refseq" => "refseq",
            "rank" => "rank",
            _ => "__unknown",
        };
        if key == "rank" {
            for inf in infos.iter_mut() {
                let a = all[inf.idx];
                let r = a.r.consequences.iter().map(|c| c.rank() as i64).min().unwrap_or(1000);
                inf.vals.insert("rank", r);
            }
        }
        let get = |i: &PickInfo| i.vals.get(key).copied().unwrap_or(0);
        infos.sort_by_key(|i| get(i));
        let first = get(&infos[0]);
        let n = infos.iter().take_while(|i| get(i) == first).count();
        if n == 1 {
            return Some(infos[0].idx);
        }
        infos.truncate(n);
    }
    Some(infos[0].idx)
}

/// pick_VariationFeatureOverlapAllele_per_gene
fn pick_per_gene(cands: &[usize], all: &[&Ann], order: &[String], ctx: Option<&ChromCtx>) -> Vec<usize> {
    thread_local! {
        /// the bucket array of the sub's `my %by_gene`, which Perl clears
        /// and reuses call after call without shrinking it
        static BY_GENE_BUCKETS: std::cell::Cell<usize> = const { std::cell::Cell::new(8) };
    }
    let mut ret = Vec::new();
    // %by_gene, walked in keys order
    let mut by_gene: crate::perlhash::PHash<Vec<usize>> = crate::perlhash::PHash::with_buckets(BY_GENE_BUCKETS.with(|c| c.get()));
    for &i in cands {
        match ctx.and_then(|c| c.transcript(all[i])) {
            Some(tr) => {
                let g = tr.gene_id.clone().unwrap_or_default();
                by_gene.entry_or(&g, Vec::new).push(i);
            }
            _ => ret.push(i),
        }
    }
    BY_GENE_BUCKETS.with(|c| c.set(c.get().max(by_gene.bucket_count())));
    for v in by_gene.values() {
        if let Some(p) = pick_worst(v, all, order, ctx) {
            ret.push(p);
        }
    }
    ret
}

fn group_by_allele(cands: &[usize], all: &[&Ann]) -> Vec<Vec<usize>> {
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    for &i in cands {
        let k = &all[i].allele;
        match groups.iter_mut().find(|(a, _)| a == k) {
            Some((_, v)) => v.push(i),
            None => groups.push((k.clone(), vec![i])),
        }
    }
    groups.into_iter().map(|g| g.1).collect()
}

/// get_all_VariationFeatureOverlapAlleles + filter_VariationFeatureOverlapAlleles.
/// Returns the selected alleles with their PICK flags.
pub fn select_vfoas<'b>(vf: &Vf, va: &'b VfAnn, oc: &OutCfg, ctx: Option<&ChromCtx>) -> Vec<(&'b Ann, bool)> {
    if oc.no_intergenic && va.intergenic.is_some() {
        return vec![];
    }
    let mut vfos: Vec<&Vfo> = va.tvs.iter().collect();
    vfos.extend(va.regs.iter());
    if oc.coding_only {
        vfos.retain(|v| v.affects_cds);
    } else if let Some(iv) = &va.intergenic {
        vfos.push(iv);
    }
    let all: Vec<&Ann> = if vf.unique_ind {
        vfos.iter().filter_map(|v| v.alleles.iter().find(|a| a.is_reference)).collect()
    } else if oc.process_ref_homs {
        vfos.iter().flat_map(|v| v.alleles.iter()).collect()
    } else {
        vfos.iter().flat_map(|v| v.alleles.iter().filter(|a| !a.is_reference)).collect()
    };
    if all.is_empty() {
        return vec![];
    }
    let idx: Vec<usize> = (0..all.len()).collect();
    let order = &oc.pick_order;
    let keep: Vec<usize> = if oc.pick {
        pick_worst(&idx, &all, order, ctx).into_iter().collect()
    } else if oc.pick_allele {
        group_by_allele(&idx, &all).iter().filter_map(|g| pick_worst(g, &all, order, ctx)).collect()
    } else if oc.per_gene {
        pick_per_gene(&idx, &all, order, ctx)
    } else if oc.pick_allele_gene {
        group_by_allele(&idx, &all).iter().flat_map(|g| pick_per_gene(g, &all, order, ctx)).collect()
    } else {
        idx.clone()
    };
    let mut picked = vec![false; all.len()];
    if !oc.any_pick() {
        if oc.flag_pick {
            if let Some(w) = pick_worst(&idx, &all, order, ctx) {
                picked[w] = true;
            }
        } else if oc.flag_pick_allele {
            for g in group_by_allele(&idx, &all) {
                if let Some(w) = pick_worst(&g, &all, order, ctx) {
                    picked[w] = true;
                }
            }
        } else if oc.flag_pick_allele_gene {
            for g in group_by_allele(&idx, &all) {
                for w in pick_per_gene(&g, &all, order, ctx) {
                    picked[w] = true;
                }
            }
        }
    }
    keep.into_iter().map(|i| (all[i], picked[i])).collect()
}

// ---------------------------------------------------------------- hashes

pub struct VfExtra {
    pub hgvsg: Option<HashMap<String, String>>,
    pub spdi: Option<HashMap<String, String>>,
}

/// VariationFeature_to_output_hash
pub fn vf_hash(vf: &Vf, oc: &OutCfg) -> Hash {
    let mut h = Hash::new();
    let chr = vf.original_chr.as_deref().unwrap_or(&vf.chr);
    let so = vf.class_so_term();
    let as_or = |s: &str| if s.is_empty() { so.clone() } else { s.to_string() };
    let var_name = format!("{}_{}_{}", chr, vf.start, as_or(&vf.allele_string));
    let name = vf.variation_name.clone().unwrap_or_default();
    let uploaded = if name != "." && name != var_name {
        name
    } else {
        format!("{}_{}_{}", chr, vf.start, as_or(vf.original_allele_string.as_deref().unwrap_or(&vf.allele_string)))
    };
    h.insert("Uploaded_variation".into(), V::S(uploaded));
    h.insert("Location".into(), V::S(format!("{}:{}", vf.chr, format_coords(Some(vf.start), Some(vf.end)))));
    if !vf.overlapping_svs.is_empty() {
        h.insert("SV".into(), V::L(vf.overlapping_svs.iter().cloned().collect()));
    }
    if oc.variant_class {
        h.insert("VARIANT_CLASS".into(), V::S(so.clone()));
    }
    if let Some(ind) = &vf.individual {
        h.insert("IND".into(), V::S(ind.clone()));
        if let Some(g) = &vf.genotype {
            let u: std::collections::BTreeSet<&String> = g.iter().collect();
            let z = format!("{}{}", if u.len() > 1 { "HET" } else { "HOM" }, if vf.hom_ref { "REF" } else { "" });
            h.insert("ZYG".into(), V::S(z));
        }
    }
    if !vf.genotype_ind.is_empty() {
        let mut tmp = Vec::new();
        for (ind, g) in &vf.genotype_ind {
            let u: std::collections::BTreeSet<&String> = g.iter().collect();
            tmp.push(format!(
                "{}:{}{}",
                ind,
                if u.len() > 1 { "HET" } else { "HOM" },
                if vf.hom_ref_samples.contains(ind) { "REF" } else { "" }
            ));
        }
        h.insert("ZYG".into(), V::L(tmp));
    }
    if vf.minimised && oc.minimal {
        h.insert("MINIMISED".into(), V::s("1"));
    }
    if oc.ambiguity && !vf.is_sv() {
        if let Some(a) = genomic::ambig_code(vf) {
            h.insert("AMBIGUITY".into(), V::S(a));
        }
    }
    if !vf.nearest.is_empty() {
        h.insert("NEAREST".into(), V::L(vf.nearest.clone()));
    }
    if vf.check_ref_failed {
        h.insert("CHECK_REF".into(), V::s("failed"));
    }
    if oc.fmt != OutFmt::Json {
        if let Some(c) = &vf.custom {
            for (name, recs) in &c.recs {
                add_custom_to_hash(&mut h, name, recs.iter().filter(|r| r.allele.is_none()), c.stats_of(name));
            }
        }
    }
    h
}

/// OutputFactory::_add_custom_annotations_to_hash
fn add_custom_to_hash<'a>(
    h: &mut Hash,
    name: &str,
    recs: impl Iterator<Item = &'a crate::custom::CustomRec>,
    stats: Option<&Vec<(String, f64, String)>>,
) {
    use crate::custom::FieldVal;
    let push = |h: &mut Hash, k: String, v: String| match h.get_mut(&k) {
        Some(V::L(l)) => l.push(v),
        _ => {
            h.insert(k, V::L(vec![v]));
        }
    };
    for r in recs {
        push(h, name.to_string(), r.name.clone());
        for (f, v) in &r.fields {
            let v = match v {
                FieldVal::Undef => String::new(),
                FieldVal::S(s) => s.clone(),
                FieldVal::L(l) => l.join(";"),
            };
            push(h, format!("{name}_{f}"), v);
        }
    }
    for (k, _, v) in stats.into_iter().flatten() {
        h.insert(format!("{name}_{k}"), V::S(v.clone()));
    }
}

/// The JSON custom_annotations object (JSON::get_all_output_hashes_by_VariationFeature).
fn json_custom(c: &crate::custom::CustomAnn) -> J {
    use crate::custom::FieldVal;
    let mut o: BTreeMap<String, J> = BTreeMap::new();
    for (name, recs) in &c.recs {
        let mut list = Vec::new();
        for r in recs {
            let mut m: BTreeMap<String, J> = BTreeMap::new();
            m.insert("name".into(), J::S(r.name.clone()));
            if let Some(a) = &r.allele {
                m.insert("allele".into(), J::S(a.clone()));
            }
            if let Some(sc) = &r.score {
                m.insert("score".into(), sc.clone().map(J::S).unwrap_or(J::Null));
            }
            if !r.fields.is_empty() {
                let mut f: BTreeMap<String, J> = BTreeMap::new();
                for (k, v) in &r.fields {
                    f.insert(
                        k.clone(),
                        match v {
                            FieldVal::Undef => J::Null,
                            FieldVal::S(s) => J::S(s.clone()),
                            FieldVal::L(l) => J::A(l.iter().map(|x| J::S(x.clone())).collect()),
                        },
                    );
                }
                m.insert("fields".into(), J::O(f));
            }
            list.push(J::O(m));
        }
        o.insert(name.clone(), J::A(list));
    }
    for (name, st) in &c.stats {
        let mut m: BTreeMap<String, J> = BTreeMap::new();
        for (k, _, v) in st {
            m.insert(k.clone(), J::S(v.clone()));
        }
        match o.get_mut(name) {
            Some(J::A(l)) => l.insert(0, J::O(m)),
            _ => {
                o.insert(name.clone(), J::A(vec![J::O(m)]));
            }
        }
    }
    J::O(o)
}

fn term(c: &Csq, terms: &str) -> String {
    c.term_for(terms).to_string()
}

/// VariationFeatureOverlapAllele_to_output_hash + the Transcript /
/// Intergenic specialisations.
pub fn vfoa_hash(
    mut h: Hash,
    a: &Ann,
    pick: bool,
    vf: &Vf,
    oc: &OutCfg,
    ctx: Option<&ChromCtx>,
    extra: &mut VfExtra,
) -> Hash {
    let mut ocs = a.r.consequences.clone();
    ocs.sort_by_key(|c| c.rank());
    h.insert("Consequence".into(), V::L(ocs.iter().map(|c| term(c, &oc.terms)).collect()));
    if let Some(c) = ocs.first() {
        h.insert("IMPACT".into(), V::s(c.impact().as_str()));
    }
    if vf.is_sv() {
        return sv_vfoa_hash(h, a, pick, vf, oc, ctx);
    }
    let mut allele = a.r.allele_override.clone().unwrap_or_else(|| a.allele.clone());
    if oc.shift_genomic && oc.shift_3prime {
        if let Some(s) = &a.shift {
            allele = s.hgvs_allele.clone();
        }
    }
    h.insert("Allele".into(), V::S(allele.clone()));
    if oc.allele_number {
        h.insert("ALLELE_NUM".into(), V::S(a.allele_number.to_string()));
    }
    if oc.show_ref_allele {
        h.insert("REF_ALLELE".into(), V::S(vf.ref_allele()));
    }
    if oc.uploaded_allele {
        let u = vf.original_allele_string.clone().unwrap_or_else(|| if vf.allele_string.is_empty() { vf.class_so_term() } else { vf.allele_string.clone() });
        h.insert("UPLOADED_ALLELE".into(), V::S(u));
    }
    if pick {
        h.insert("PICK".into(), V::s("1"));
    }
    if oc.hgvsg {
        let m = extra.hgvsg.get_or_insert_with(|| match ctx {
            Some(c) => genomic::hgvs_genomic(vf, c.seq, oc.hgvsg_ref.get(&vf.chr).unwrap_or(&vf.chr), oc.shift_hgvs),
            None => HashMap::new(),
        });
        let all: Vec<&str> = vf.allele_string.split('/').collect();
        let key = if all.len() > 2 { all.get(a.allele_number).copied() } else { all.get(1).copied() };
        if let Some(g) = key.and_then(|k| m.get(k)) {
            h.insert("HGVSg".into(), V::S(g.clone()));
        }
    }
    if oc.spdi || oc.ga4gh_vrs {
        let m = extra.spdi.get_or_insert_with(|| genomic::spdi_genomic(vf, &vf.chr));
        if let Some(s) = m.get(&allele) {
            if oc.spdi {
                h.insert("SPDI".into(), V::S(s.clone()));
            }
            if oc.ga4gh_vrs {
                if let Some(j) = genomic::ga4gh_vrs_from_spdi(s) {
                    h.insert("GA4GH_VRS".into(), if oc.fmt == OutFmt::Json { V::Raw(j) } else { V::S(j) });
                }
            }
        }
    }
    if oc.fmt != OutFmt::Json {
        if let Some(c) = &vf.custom {
            for (name, recs) in &c.recs {
                add_custom_to_hash(&mut h, name, recs.iter().filter(|r| r.allele.as_deref() == Some(allele.as_str())), None);
            }
        }
        if let Some(ex) = &vf.existing {
            add_colocated_variant_info(&mut h, ex, oc, &allele);
            if let (false, Some((pop, fr))) = (ex.is_empty(), &vf.freq_check) {
                h.insert("FREQS".into(), V::L(fr.iter().map(|(a, f)| format!("{pop}:{a}:{f}")).collect()));
            }
            let unshifted = a.shift.as_ref().map(|_| a.allele.clone());
            for e in ex {
                add_colocated_frequency_data(&mut h, e, oc, &allele, unshifted.as_deref());
            }
        }
    }
    if let Some(f) = a.reg.and_then(|fi| ctx.and_then(|c| c.regs).map(|r| &r.feats[fi])) {
        if let Some(m) = &f.matrix {
            // MotifFeatureVariationAllele_to_output_hash
            h.insert("Feature_type".into(), V::s("MotifFeature"));
            h.insert("Feature".into(), V::S(f.stable_id.clone()));
            h.insert("MOTIF_NAME".into(), V::S(m.stable_id.clone()));
            h.insert("TRANSCRIPTION_FACTORS".into(), V::L(m.tfs.clone()));
            h.insert("STRAND".into(), V::S(f.strand.to_string()));
            if !oc.cell_type.is_empty() {
                h.insert("CELL_TYPE".into(), V::L(f.cell_types_for(&oc.cell_type)));
            }
            let ma = a.r.motif.clone().unwrap_or_default();
            if let Some(p) = ma.motif_start {
                h.insert("MOTIF_POS".into(), V::S(p.to_string()));
            }
            h.insert("HIGH_INF_POS".into(), V::s(if ma.informative { "Y" } else { "N" }));
            if let Some(d) = ma.delta.filter(|_| !a.allele.is_empty() && a.allele.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))) {
                h.insert("MOTIF_SCORE_CHANGE".into(), V::S(crate::perl::sprintf_f(d, 3)));
            }
            return h;
        }
        // RegulatoryFeatureVariationAllele_to_output_hash
        h.insert("Feature_type".into(), V::s("RegulatoryFeature"));
        h.insert("Feature".into(), V::S(f.stable_id.clone()));
        if !oc.cell_type.is_empty() {
            h.insert("CELL_TYPE".into(), V::L(f.cell_types_for(&oc.cell_type)));
        }
        if let Some(ft) = &f.feature_type {
            h.insert("BIOTYPE".into(), V::S(ft.clone()));
        } else if f.biotype_undef {
            h.insert("BIOTYPE".into(), V::Undef);
        }
        return h;
    }
    let Some((ctx, ti)) = ctx.and_then(|c| c.at(a)) else {
        // IntergenicVariationAllele
        if oc.shift_3prime && oc.shift_genomic {
            if let Some(s) = &a.shift {
                h.insert(
                    "Location".into(),
                    V::S(format!("{}:{}", vf.chr, format_coords(Some(vf.start + s.length), Some(vf.end + s.length)))),
                );
            }
        }
        return h;
    };
    let tr = &ctx.index.transcripts[ti];
    base_transcript_hash(&mut h, a, vf, oc, tr);
    // TranscriptVariationAllele_to_output_hash
    let shift_len = if oc.shift_3prime { a.shift.as_ref().map(|s| s.length).unwrap_or(0) } else { 0 };
    if oc.shift_3prime && oc.shift_length {
        h.insert("SHIFT_LENGTH".into(), V::S(shift_len.to_string()));
    }
    if oc.shift_genomic {
        h.insert(
            "Location".into(),
            V::S(format!(
                "{}:{}",
                vf.chr,
                format_coords(Some(vf.start + shift_len * tr.strand), Some(vf.end + shift_len * tr.strand))
            )),
        );
    }
    let sq = ctx.tr_seqs(ti);
    if let Some(c) = &a.r.cdna_position {
        let mut c = c.clone();
        if oc.total_length {
            c = format!("{}/{}", c, tr.length);
        }
        h.insert("cDNA_position".into(), V::S(c));
    }
    if let Some(x) = &a.r.amino_acids {
        h.insert("Amino_acids".into(), V::S(x.clone()));
    }
    if let Some(x) = &a.r.codons {
        h.insert("Codons".into(), V::S(x.clone()));
    }
    if let Some(c) = &a.r.cds_position {
        let mut c = c.clone();
        if oc.total_length && !sq.translateable.is_empty() {
            c = format!("{}/{}", c, sq.translateable.len());
        }
        h.insert("CDS_position".into(), V::S(c));
    }
    if let Some(c) = &a.r.protein_position {
        let mut c = c.clone();
        if oc.total_length {
            if let Some(p) = sq.peptide.as_ref().filter(|p| !p.is_empty()) {
                c = format!("{}/{}", c, p.len());
            }
        }
        h.insert("Protein_position".into(), V::S(c));
    }
    add_sift_polyphen(&mut h, a, oc, tr);
    if let Some(x) = a.r.hgvsc.as_ref().filter(|_| oc.hgvsc) {
        h.insert("HGVSc".into(), V::S(x.clone()));
    }
    if let Some(x) = a.r.hgvsp.as_ref().filter(|_| oc.hgvsp) {
        h.insert("HGVSp".into(), V::S(x.clone()));
    }
    if let Some(o) = a.r.hgvs_offset.filter(|_| oc.hgvsc || oc.hgvsp) {
        h.insert("HGVS_OFFSET".into(), V::S(o.to_string()));
    }
    h
}

/// BaseTranscriptVariationAllele_to_output_hash
fn base_transcript_hash(h: &mut Hash, a: &Ann, vf: &Vf, oc: &OutCfg, tr: &Transcript) {
    h.insert("Feature_type".into(), V::s("Transcript"));
    let mut feat = tr.id.clone();
    if oc.transcript_version && tr.version.is_some() && !ends_with_version(&feat) {
        feat = format!("{}.{}", feat, tr.version.as_ref().unwrap());
    }
    h.insert("Feature".into(), V::S(feat));
    if let Some(g) = &tr.gene_id {
        let mut g = g.clone();
        if oc.gene_version && tr.gene_version.is_some() && !ends_with_version(&g) {
            g = format!("{}.{}", g, tr.gene_version.as_ref().unwrap());
        }
        h.insert("Gene".into(), V::S(g));
    }
    h.insert("STRAND".into(), V::S(tr.strand.to_string()));
    let cache = tr.cache.as_deref();
    if let Some(c) = cache {
        let flags: Vec<String> = c.attribs.iter().filter(|(k, _)| k.starts_with("cds_")).map(|(k, _)| k.clone()).collect();
        if !flags.is_empty() {
            h.insert("FLAGS".into(), V::L(flags));
        }
    }
    if let Some(e) = &a.r.exon {
        h.insert("EXON".into(), V::S(e.clone()));
    }
    if let Some(i) = &a.r.intron {
        h.insert("INTRON".into(), V::S(i.clone()));
    }
    if oc.domains && a.r.coding {
        if let (Some(c), Some(ts), Some(te)) = (cache, a.r.translation_start, a.r.translation_end) {
            // overlap() on the raw (possibly inverted, for insertions) span
            let d: Vec<String> =
                c.protein_features.iter().filter(|f| f.start <= te && f.end >= ts).map(|f| f.label.clone()).collect();
            if !d.is_empty() {
                h.insert("DOMAINS".into(), V::L(d));
            }
        }
    }
    let cons_terms: Vec<String> = match h.get("Consequence") {
        Some(V::L(l)) => l.clone(),
        _ => vec![],
    };
    if cons_terms.iter().any(|t| t == "upstream_gene_variant" || t == "downstream_gene_variant") {
        // distance_to_transcript is cached on the transcript variation when
        // first rendered, i.e. at a --minimal piece's own coordinates
        let (vs, ve) = a.vf_coords.unwrap_or((vf.start, vf.end));
        let d = a.r.distance.unwrap_or_else(|| [vs - tr.start, vs - tr.end, ve - tr.start, ve - tr.end].iter().map(|x| x.abs()).min().unwrap());
        h.insert("DISTANCE".into(), V::S(d.to_string()));
    }
    if oc.symbol {
        if let Some(s) = tr.symbol.as_ref().filter(|s| s.as_str() != "-") {
            let s = if oc.fmt == OutFmt::Vcf && !oc.no_escape { escape_ws(s) } else { s.clone() };
            h.insert("SYMBOL".into(), V::S(s));
        }
        if let Some(c) = cache {
            if let Some(s) = c.symbol_source.as_ref().filter(|s| s.as_str() != "-") {
                h.insert("SYMBOL_SOURCE".into(), V::S(s.clone()));
            }
            if let Some(s) = c.hgnc_id.as_ref().filter(|s| s.as_str() != "-") {
                h.insert("HGNC_ID".into(), V::S(s.clone()));
            }
        }
    }
    if oc.ccds && (!oc.vep_compat || cache.is_some()) {
        if let Some(c) = tr.ccds.as_ref().filter(|c| c.as_str() != "-") {
            h.insert("CCDS".into(), V::S(c.clone()));
        }
    }
    let split_list = |v: &str| V::L(v.split(',').filter(|x| !x.is_empty()).map(|x| x.to_string()).collect());
    if let Some(c) = cache {
        if oc.xref_refseq {
            if let Some(r) = c.refseq.as_ref().filter(|r| r.as_str() != "-") {
                h.insert("RefSeq".into(), split_list(r));
            }
        }
        if oc.refseq_or_merged {
            let r: Vec<String> = c.attribs.iter().filter(|(k, _)| k.starts_with("rseq")).map(|(k, _)| k.clone()).collect();
            if !r.is_empty() {
                h.insert("REFSEQ_MATCH".into(), V::L(r));
            }
        }
    }
    if oc.protein {
        let p = match cache {
            Some(c) => c.protein.clone(),
            None => tr.coding.as_ref().and_then(|c| c.protein_id.clone()),
        };
        if let Some(p) = p.filter(|p| p != "-") {
            h.insert("ENSP".into(), V::S(p));
        }
    }
    if let (true, Some(c)) = (oc.uniprot, cache) {
        for (k, v) in [
            ("SWISSPROT", &c.swissprot),
            ("TREMBL", &c.trembl),
            ("UNIPARC", &c.uniparc),
            ("UNIPROT_ISOFORM", &c.uniprot_isoform),
        ] {
            if let Some(v) = v.as_ref().filter(|v| v.as_str() != "-") {
                h.insert(k.into(), split_list(v));
            }
        }
    }
    if oc.canonical && tr.canonical {
        h.insert("CANONICAL".into(), V::s("YES"));
    }
    if oc.biotype && !tr.biotype.is_empty() {
        h.insert("BIOTYPE".into(), V::S(tr.biotype.clone()));
    }
    match cache {
        Some(c) => {
            if let Some(s) = &c.source_cache {
                h.insert("SOURCE".into(), V::S(s.clone()));
            }
        }
        None => {
            h.insert("SOURCE".into(), V::S(tr.source.clone()));
        }
    }
    if let (true, Some(c)) = (oc.gene_phenotype, cache) {
        if c.gene_phenotype {
            h.insert("GENE_PHENO".into(), V::s("1"));
        }
    }
    let mut mane = Vec::new();
    if oc.mane_select && tr.mane_select {
        if let Some(v) = cache.and_then(|c| c.attrib("MANE_Select")).filter(|v| perl_true(v)) {
            h.insert("MANE_SELECT".into(), V::S(v.to_string()));
        }
        mane.push("MANE_Select".to_string());
    }
    if oc.mane_plus_clinical && tr.mane_plus_clinical {
        if let Some(v) = cache.and_then(|c| c.attrib("MANE_Plus_Clinical")).filter(|v| perl_true(v)) {
            h.insert("MANE_PLUS_CLINICAL".into(), V::S(v.to_string()));
        }
        mane.push("MANE_Plus_Clinical".to_string());
    }
    if !mane.is_empty() {
        h.insert("MANE".into(), V::L(mane));
    }
    if let (true, Some(c)) = (oc.flag_gencode_primary, cache) {
        if c.has_attrib("gencode_primary") {
            h.insert("GENCODE_PRIMARY".into(), V::s("1"));
        }
    }
    if oc.tsl {
        if let Some(d) = tr.tsl.as_ref().and_then(|t| tsl_digits(&format!("tsl{t}"))) {
            h.insert("TSL".into(), V::S(d.to_string()));
        }
    }
    if let (true, Some(c)) = (oc.appris, cache) {
        if let Some(v) = c.attrib("appris").filter(|v| perl_true(v)) {
            h.insert("APPRIS".into(), V::S(v.replacen("principal", "P", 1).replacen("alternative", "A", 1)));
        }
    }
    if let (true, Some(c)) = (oc.mirna, cache) {
        if tr.biotype == "miRNA" {
            if let Some(v) = c.attrib("ncRNA") {
                if let Some(m) = mirna_structure(v, a.r.cdna_start, a.r.cdna_end) {
                    h.insert("miRNA".into(), V::L(m));
                }
            }
        }
    }
}

/// OutputFactory::add_colocated_variant_info
fn add_colocated_variant_info(h: &mut Hash, existing: &[std::sync::Arc<crate::colocated::Existing>], oc: &OutCfg, this_allele: &str) {
    if existing.is_empty() {
        return;
    }
    let rank = |n: &str| match n.get(..2).map(|p| p.to_lowercase()).as_deref() {
        Some("rs") => 1,
        Some("cm") | Some("ci") | Some("cd") => 2,
        Some("co") => 3,
        _ => 100,
    };
    let mut sorted: Vec<&crate::colocated::Existing> = existing.iter().map(|e| e.as_ref()).collect();
    // Perl's sort is a stable merge sort
    sorted.sort_by(|a, b| {
        (a.num("somatic") as i64)
            .cmp(&(b.num("somatic") as i64))
            .then(rank(a.variation_name()).cmp(&rank(b.variation_name())))
    });
    let mut ev: Vec<String> = Vec::new();
    let mut syn: Vec<String> = Vec::new();
    let mut tmp: Vec<(&str, Vec<String>)> = vec![("CLIN_SIG", vec![]), ("PUBMED", vec![]), ("SOMATIC", vec![]), ("PHENO", vec![])];
    let mut clin_sig_allele_exists = false;
    let mut clin_sigs: Vec<String> = Vec::new();
    for ex in sorted {
        if let Some(m) = &ex.matched {
            if !m.iter().any(|x| x.a_allele == this_allele) {
                continue;
            }
        }
        if !ex.variation_name().is_empty() && ex.variation_name() != "0" {
            ev.push(ex.variation_name().to_string());
        }
        if oc.var_synonyms {
            if let Some(v) = ex.get("var_synonyms").filter(|v| perl_true(v)) {
                syn.push(v.to_string());
            }
        }
        if oc.clinvar_somatic_classification {
            if let Some(v) = ex.get("clinical_impact") {
                h.insert("CLINVAR_SOMATIC_CLASSIFICATION".into(), V::S(v.to_string()));
            }
        }
        if oc.clin_sig_allele {
            if let Some(csa) = ex.get("clin_sig_allele") {
                let mut cs: Vec<(String, String)> = Vec::new();
                for c in csa.split(';') {
                    let mut p = c.split(':');
                    let k = p.next().unwrap_or("").to_string();
                    let v = p.next().unwrap_or("").to_string();
                    match cs.iter_mut().find(|(x, _)| *x == k) {
                        Some((_, e)) => {
                            if !e.is_empty() {
                                e.push(',');
                            }
                            e.push_str(&v);
                        }
                        None => cs.push((k, v)),
                    }
                }
                if let Some((_, v)) = cs.iter().find(|(k, _)| k == this_allele) {
                    if !clin_sigs.contains(v) {
                        clin_sigs.push(v.clone());
                    }
                }
                clin_sig_allele_exists = true;
            }
        }
        if let Some(c) = ex.get("clin_sig").filter(|v| perl_true(v)) {
            if !clin_sig_allele_exists {
                tmp[0].1.extend(c.split(',').map(String::from));
            }
        }
        if oc.pubmed {
            if let Some(p) = ex.get("pubmed").filter(|v| perl_true(v)) {
                tmp[1].1.extend(p.split(',').map(String::from));
            }
        }
        tmp[2].1.push(if ex.truthy("somatic") { "1" } else { "0" }.into());
        tmp[3].1.push(if ex.truthy("phenotype_or_disease") { "1" } else { "0" }.into());
    }
    if !ev.is_empty() {
        h.insert("Existing_variation".into(), V::L(ev));
    }
    if !syn.is_empty() {
        h.insert("VAR_SYNONYMS".into(), V::S(syn.join("--")));
    }
    for (k, v) in tmp {
        if v.iter().any(|x| perl_true(x)) {
            h.insert(k.into(), V::L(v));
        }
    }
    if !clin_sigs.is_empty() && oc.clin_sig_allele {
        // keys(%clin_sigs): Perl hash order; one key is the common case
        h.insert("CLIN_SIG".into(), V::S(clin_sigs.join(";")));
    }
}

/// OutputFactory::add_colocated_frequency_data
fn add_colocated_frequency_data(h: &mut Hash, ex: &crate::colocated::Existing, oc: &OutCfg, this_allele: &str, unshifted: Option<&str>) {
    if oc.freq_groups.is_empty() && !oc.max_af {
        return;
    }
    let groups: Vec<&str> = if oc.max_af {
        crate::colocated::FREQUENCY_KEYS.iter().map(|(g, _)| *g).collect()
    } else {
        oc.freq_groups.iter().map(|s| s.as_str()).collect()
    };
    let this_allele = if this_allele.is_empty() { "-" } else { this_allele };
    let unshifted = unshifted.unwrap_or("");
    let matched = ex.matched.as_ref().and_then(|m| m.iter().find(|x| x.a_allele == this_allele || x.a_allele == unshifted));
    if matched.is_none() && !groups.contains(&"af") {
        return;
    }
    let ex_alleles: Vec<&str> = ex.allele_string().split('/').collect();
    let mut gs = groups.clone();
    gs.sort();
    let mut max_af = 0.0f64;
    let mut max_af_str = String::new();
    let mut max_pops: Vec<String> = Vec::new();
    for g in gs {
        let Some((_, keys)) = crate::colocated::FREQUENCY_KEYS.iter().find(|(x, _)| *x == g) else { continue };
        for key in keys.iter().filter(|k| ex.get(k).is_some_and(perl_true)) {
            let mut freq: Vec<(String, String)> = Vec::new();
            let mut total = 0.0;
            let mut remaining: Vec<&str> = ex_alleles.clone();
            for pair in ex.get(key).unwrap().split(',') {
                let mut p = pair.split(':');
                let a = p.next().unwrap_or("").to_string();
                let mut f = p.next().unwrap_or("").to_string();
                if *key == "AF" {
                    f = format!("{:.4}", crate::config::perl_num(&f).unwrap_or(0.0));
                }
                total += crate::config::perl_num(&f).unwrap_or(0.0);
                remaining.retain(|x| *x != a);
                match freq.iter_mut().find(|(x, _)| *x == a) {
                    Some((_, v)) => *v = f,
                    None => freq.push((a, f)),
                }
            }
            let mut interpolated = false;
            if ex_alleles.len() == 2 && remaining.len() == 1 && *key == "AF" {
                let r = remaining[0].to_string();
                let v = crate::perl::fmt_num(1.0 - total);
                match freq.iter_mut().find(|(x, _)| *x == r) {
                    Some((_, x)) => *x = v,
                    None => freq.push((r, v)),
                }
                interpolated = true;
            }
            let get = |a: &str| freq.iter().find(|(x, _)| x == a).map(|(_, v)| v.clone());
            let f = match matched.and_then(|m| get(&m.b_allele)) {
                Some(f) => Some(f),
                None if interpolated => get(this_allele).filter(|v| perl_true(v)),
                None => None,
            };
            let Some(f) = f else { continue };
            if oc.freq_groups.iter().any(|x| x == g) {
                let out_key = if *key == "AF" { "AF".to_string() } else { format!("{key}_AF") };
                match h.get_mut(&out_key) {
                    Some(V::L(l)) => {
                        if !l.contains(&f) {
                            l.push(f.clone());
                        }
                    }
                    _ => {
                        h.insert(out_key, V::L(vec![f.clone()]));
                    }
                }
            }
            if oc.max_af && !matches!(*key, "AF" | "ExAC" | "ExAC_Adj" | "gnomADe" | "gnomADg") {
                let fv = crate::config::perl_num(&f).unwrap_or(0.0);
                if fv > max_af {
                    max_af = fv;
                    max_af_str = f.clone();
                    max_pops = vec![key.to_string()];
                } else if fv == max_af && !max_pops.iter().any(|x| x == key) {
                    max_pops.push(key.to_string());
                }
            }
        }
    }
    if oc.max_af && !max_pops.is_empty() {
        let cur = match h.get("MAX_AF") {
            Some(V::S(s)) => crate::config::perl_num(s).unwrap_or(0.0),
            _ => 0.0,
        };
        if !h.contains_key("MAX_AF") {
            h.insert("MAX_AF".into(), V::s("0"));
        }
        if max_af > cur {
            h.insert("MAX_AF".into(), V::S(max_af_str));
            h.insert("MAX_AF_POPS".into(), V::L(vec![]));
        }
        if max_af >= cur {
            if let Some(V::L(l)) = h.get_mut("MAX_AF_POPS") {
                l.extend(max_pops);
            } else {
                h.insert("MAX_AF_POPS".into(), V::L(max_pops));
            }
        }
    }
}

/// OutputFactory::add_sift_polyphen
fn add_sift_polyphen(h: &mut Hash, a: &Ann, oc: &OutCfg, tr: &Transcript) {
    for (tool, v, _) in sift_polyphen(a, oc, tr) {
        h.insert(tool.into(), V::S(v));
    }
}

/// (tool, output value, prediction as run statistics log it) for each
/// enabled tool with a prediction.
fn sift_polyphen(a: &Ann, oc: &OutCfg, tr: &Transcript) -> Vec<(&'static str, String, String)> {
    let mut out = Vec::new();
    // a plugin (PolyPhen_SIFT) may have replaced the transcript's matrices
    let replaced = oc.plugins.plugins.iter().find_map(|p| p.replaced_predictions(&tr.id));
    let preds = match (&replaced, tr.cache.as_deref()) {
        (Some(r), _) => &**r,
        (None, Some(c)) => &c.predictions,
        (None, None) => return out,
    };
    if !(a.r.coding && a.r.cds_position.is_some()) {
        return out;
    }
    let pa = format!("polyphen_{}", oc.polyphen_analysis);
    for (tool, opt, analysis) in [("SIFT", &oc.sift, "sift"), ("PolyPhen", &oc.polyphen, pa.as_str())] {
        let Some(opt) = opt else { continue };
        let o = opt.to_ascii_lowercase();
        let (want_pred, want_score) = if o.starts_with('b') { (true, true) } else { (o.starts_with('p'), o.starts_with('s')) };
        if !want_pred && !want_score {
            continue;
        }
        // _protein_function_prediction
        let Some(aa) = a.r.amino_acids.as_deref() else { continue };
        let b = aa.as_bytes();
        if !(b.len() == 3 && b[0].is_ascii_uppercase() && b[1] == b'/' && b[2].is_ascii_uppercase()) {
            continue;
        }
        let alt = b[2] as char;
        let Some(m) = preds.get(analysis) else { continue };
        let Some(pos) = a.r.translation_start else { continue };
        let Some((mut pred, score)) = m.get(pos, alt) else { continue };
        let mut v = String::new();
        if want_pred {
            pred = pred.split_whitespace().collect::<Vec<_>>().join("_").replace("_-_", "_");
            v = pred.clone();
        }
        if want_score {
            let sc = crate::perl::fmt_num(score);
            v = if want_pred { format!("{v}({sc})") } else { sc };
        }
        out.push((tool, v, pred));
    }
    out
}

/// Predictions logged by add_sift_polyphen for the run statistics.
pub fn sift_polyphen_log(a: &Ann, oc: &OutCfg, ctx: Option<&ChromCtx>) -> Vec<(&'static str, String)> {
    match ctx.and_then(|c| c.at(a)) {
        Some((ctx, ti)) => sift_polyphen(a, oc, &ctx.index.transcripts[ti]).into_iter().map(|(t, _, p)| (t, p)).collect(),
        None => vec![],
    }
}

fn perl_true(v: &str) -> bool {
    !v.is_empty() && v != "0"
}

/// The miRNA field: which secondary-structure parts the variant's cDNA
/// span touches (ncRNA attribute "start:end structure").
fn mirna_structure(v: &str, cs: Option<i64>, ce: Option<i64>) -> Option<Vec<String>> {
    let parts: Vec<&str> = v.split(|c: char| c.is_whitespace() || c == ':').collect();
    let start: i64 = parts.first()?.parse().ok()?;
    let end: i64 = parts.get(1)?.parse().ok()?;
    let st = parts.get(2)?;
    let (cs, ce) = (cs?, ce?);
    if !st.contains(['(', '.', ')']) || start == 0 || end == 0 || cs == 0 || ce == 0 {
        return None;
    }
    if !(cs.min(ce) <= end && cs.max(ce) >= start) {
        return None;
    }
    let (cs, ce) = if cs > ce { (ce, cs) } else { (cs, ce) };
    let mut chars: Vec<char> = Vec::new();
    let b: Vec<char> = st.chars().collect();
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        i += 1;
        if !matches!(c, '.' | '(' | ')') {
            continue;
        }
        let mut n = String::new();
        while i < b.len() && b[i].is_ascii_digit() {
            n.push(b[i]);
            i += 1;
        }
        let k: usize = n.parse().ok().filter(|&x| x > 0).unwrap_or(1);
        chars.extend(std::iter::repeat(c).take(k));
    }
    let mut seen: Vec<&str> = Vec::new();
    for pos in cs..=ce {
        let p = pos - start;
        if p < 0 || p > chars.len() as i64 {
            continue;
        }
        let Some(c) = chars.get(p as usize) else { continue };
        let m = if *c == '.' { "miRNA_loop" } else { "miRNA_stem" };
        if !seen.contains(&m) {
            seen.push(m);
        }
    }
    seen.sort();
    Some(seen.into_iter().map(String::from).collect())
}

/// BaseStructuralVariationOverlapAllele_to_output_hash and the
/// StructuralVariationOverlapAllele / TranscriptStructuralVariationAllele /
/// IntergenicStructuralVariationAllele specialisations.
fn sv_vfoa_hash(mut h: Hash, a: &Ann, pick: bool, vf: &Vf, oc: &OutCfg, ctx: Option<&ChromCtx>) -> Hash {
    h.insert("Allele".into(), V::S(a.allele.clone()));
    if oc.allele_number {
        h.insert("ALLELE_NUM".into(), V::S(a.allele_number.to_string()));
    }
    if pick {
        h.insert("PICK".into(), V::s("1"));
    }
    if let Some(f) = a.reg.and_then(|fi| ctx.and_then(|c| c.regs).map(|r| &r.feats[fi])) {
        h.insert("Feature_type".into(), V::S(f.kind.clone()));
        h.insert("Feature".into(), V::S(f.stable_id.clone()));
        if !vf.class_so_term().contains("breakpoint") {
            let os = vf.start.max(f.start);
            let oe = vf.end.min(f.end);
            let len = oe - os + 1;
            let pc = 100.0 * (len as f64 / (f.end - f.start + 1) as f64);
            if len > 0 {
                h.insert("OverlapBP".into(), V::S(len.to_string()));
            }
            if pc > 0.0 {
                h.insert("OverlapPC".into(), V::S(format!("{pc:.2}")));
            }
        }
        if !oc.cell_type.is_empty() {
            h.insert("CELL_TYPE".into(), V::L(f.cell_types_for(&oc.cell_type)));
        }
        return h;
    }
    let Some((ctx, ti)) = ctx.and_then(|c| c.at(a)) else {
        return h;
    };
    let tr = &ctx.index.transcripts[ti];
    h.insert("Feature_type".into(), V::s("Transcript"));
    if !vf.class_so_term().contains("breakpoint") {
        let os = vf.start.max(tr.start);
        let oe = vf.end.min(tr.end);
        let len = oe - os + 1;
        let pc = 100.0 * (len as f64 / (tr.end - tr.start + 1) as f64);
        if len > 0 {
            h.insert("OverlapBP".into(), V::S(len.to_string()));
        }
        if pc > 0.0 {
            h.insert("OverlapPC".into(), V::S(format!("{pc:.2}")));
        }
    }
    base_transcript_hash(&mut h, a, vf, oc, tr);
    let sq = ctx.tr_seqs(ti);
    if let Some(c) = &a.r.cdna_position {
        let mut c = c.clone();
        if oc.total_length {
            c = format!("{}/{}", c, tr.length);
        }
        h.insert("cDNA_position".into(), V::S(c));
    }
    if let Some(c) = &a.r.cds_position {
        let mut c = c.clone();
        if oc.total_length && !sq.translateable.is_empty() {
            c = format!("{}/{}", c, sq.translateable.len());
        }
        h.insert("CDS_position".into(), V::S(c));
    }
    if let Some(c) = &a.r.protein_position {
        let mut c = c.clone();
        if oc.total_length {
            if let Some(p) = sq.peptide.as_ref().filter(|p| !p.is_empty()) {
                c = format!("{}/{}", c, p.len());
            }
        }
        h.insert("Protein_position".into(), V::S(c));
    }
    h
}

fn ends_with_version(id: &str) -> bool {
    id.rsplit_once('.').is_some_and(|(_, v)| !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()))
}

fn escape_ws(s: &str) -> String {
    s.chars().map(|c| if c.is_whitespace() { "%20".to_string() } else { c.to_string() }).collect()
}

/// summary_only (--summary / --most_severe)
pub fn summary_hash(mut h: Hash, sel: &[(&Ann, bool)], oc: &OutCfg, warn: &mut Vec<String>) -> Hash {
    let mut ocs: Vec<Csq> = sel.iter().flat_map(|(a, _)| a.r.consequences.iter().copied()).collect();
    ocs.sort_by_key(|c| c.rank());
    if ocs.is_empty() {
        warn.push("Unable to assign consequence type".into());
        return h;
    }
    if oc.summary {
        let mut seen = std::collections::HashSet::new();
        let mut cons = Vec::new();
        for c in &ocs {
            let t = term(c, &oc.terms);
            if seen.insert(t.clone()) {
                cons.push(t);
            }
        }
        h.insert("Consequence".into(), V::L(cons));
    } else {
        h.insert("Consequence".into(), V::L(vec![term(&ocs[0], &oc.terms)]));
    }
    h
}

/// All output hashes for one VF (get_all_output_hashes_by_VariationFeature).
pub fn vf_output_hashes(
    vf: &Vf,
    va: &VfAnn,
    oc: &OutCfg,
    ctx: Option<&ChromCtx>,
    base: Option<Hash>,
    warn: &mut Vec<String>,
    stats: Option<&mut crate::stats::Stats>,
) -> Vec<Hash> {
    let vfh = base.unwrap_or_else(|| vf_hash(vf, oc));
    let sel = select_vfoas(vf, va, oc, ctx);
    if let Some(st) = stats.as_deref() {
        let _ = st;
    }
    let mut stats = stats;
    if let Some(st) = stats.as_mut() {
        st.log_vf(vf, &vfh);
    }
    if oc.summary || oc.most_severe {
        return vec![summary_hash(vfh, &sel, oc, warn)];
    }
    let mut extra = VfExtra { hgvsg: None, spdi: None };
    let mut out = Vec::with_capacity(sel.len());
    for (a, pick) in sel {
        let h = vfoa_hash(vfh.clone(), a, pick, vf, oc, ctx, &mut extra);
        // hgvs_protein calls so far: each leaves its (shifted) translation
        // coordinates on the TranscriptVariation, which stats then reads
        let mut hgvsp_calls = usize::from(oc.hgvsp);
        let h = if oc.plugins.plugins.is_empty() {
            h
        } else {
            let mut p = crate::plugins::Pctx::new(vf, a, ctx, oc);
            if let Some(v) = va.tvs.iter().chain(va.regs.iter()).chain(va.intergenic.iter()).find(|v| v.alleles.iter().any(|x| std::ptr::eq(x, a))) {
                p.siblings = &v.alleles;
            }
            let feature = if a.tr.is_some() {
                "Transcript"
            } else if a.reg.is_some() {
                "RegulatoryFeature"
            } else {
                "Intergenic"
            };
            let r = oc.plugins.run(&p, h, feature, warn);
            hgvsp_calls = p.hgvsp_calls.get();
            match r {
                Some(h) => h,
                None => continue,
            }
        };
        if let Some(st) = stats.as_mut() {
            let tl = match ctx.and_then(|c| c.at(a)) {
                Some((c, ti)) if hgvsp_calls > 0 && a.r.coding => Some(plugin_hgvs_translation_coords(vf, a, c, ti, oc, hgvsp_calls - 1).0),
                _ => None,
            };
            st.log_vfoa(a, &h, ctx, tl);
            for (tool, pred) in sift_polyphen_log(a, oc, ctx) {
                st.log_sift_polyphen(tool, &pred);
            }
        }
        out.push(h);
    }
    out
}

// ---------------------------------------------------------------- lines

/// VEP_output::output_hash_to_line
pub fn vep_line(h: &Hash, oc: &OutCfg) -> String {
    let mut line: Vec<String> = DEFAULT_OUTPUT_COLS.iter().map(|c| h.get(*c).map(|v| v.join(",")).unwrap_or_else(|| "-".into())).collect();
    let mut extra: Vec<(&String, &V)> = h.iter().filter(|(k, _)| !DEFAULT_OUTPUT_COLS.contains(&k.as_str())).collect();
    extra.sort_by(|a, b| {
        let oa = oc.field_order.get(a.0).copied().unwrap_or(100);
        let ob = oc.field_order.get(b.0).copied().unwrap_or(100);
        oa.cmp(&ob).then(a.0.cmp(b.0))
    });
    let e: Vec<String> = extra.iter().map(|(k, v)| format!("{}={}", k, v.join(",").replace(';', "%3B"))).collect();
    line.push(if e.is_empty() { "-".into() } else { e.join(";") });
    line.join("\t")
}

/// Tab::output_hash_to_line
pub fn tab_line(h: &Hash, oc: &OutCfg) -> String {
    oc.fields.iter().map(|c| h.get(c).filter(|v| !matches!(v, V::Undef)).map(|v| v.join(",")).unwrap_or_else(|| "-".into())).collect::<Vec<_>>().join("\t")
}

fn collapse_ws(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    let mut ws = false;
    for ch in s.chars() {
        if ch.is_whitespace() {
            if !ws {
                o.push('_');
            }
            ws = true;
        } else {
            o.push(ch);
            ws = false;
        }
    }
    o
}

/// VCF::output_hash_to_vcf_info_chunk
pub fn vcf_chunk(h: &Hash, oc: &OutCfg, strand: i64) -> String {
    let mut parts = Vec::with_capacity(oc.fields.len());
    for col in &oc.fields {
        let raw = h.get(col).filter(|v| !matches!(v, V::Undef)).map(|v| v.join("&"));
        match raw {
            Some(d) if !d.is_empty() && d != "0" => {
                let mut d = d;
                if col == "Allele" {
                    if strand < 0 {
                        d = revcomp(&d);
                    }
                } else if d == "-" {
                    d = String::new();
                }
                d = d.replace(',', "&").replace(';', "%3B");
                if d.bytes().any(|b| b.is_ascii_whitespace()) {
                    d = collapse_ws(&d);
                }
                parts.push(d.replace('|', "&"));
            }
            Some(d) if d == "0" => parts.push(d),
            _ => parts.push(String::new()),
        }
    }
    parts.join("|")
}

// ---------------------------------------------------------------- JSON

const JSON_RENAME: &[(&str, &str)] = &[
    ("consequence", "consequence_terms"),
    ("gene", "gene_id"),
    ("allele", "variant_allele"),
    ("symbol", "gene_symbol"),
    ("symbol_source", "gene_symbol_source"),
    ("overlapbp", "bp_overlap"),
    ("overlappc", "percentage_overlap"),
    ("refseq", "refseq_transcript_ids"),
    ("ensp", "protein_id"),
    ("chr", "seq_region_name"),
    ("variation_name", "id"),
    ("sv", "colocated_structural_variants"),
    ("clinical_impact", "clinvar_somatic_classification"),
];

const NUMBERIFY_EXEMPT: &[&str] = &["seq_region_name", "id", "gene_id", "gene_symbol", "transcript_id", "SYMBOL"];

fn v_to_j(v: &V) -> J {
    match v {
        V::S(s) => J::S(s.clone()),
        V::L(l) => J::A(l.iter().map(|s| J::S(s.clone())).collect()),
        V::Raw(r) => J::Raw(r.clone()),
        V::H(h) => J::O(h.iter().map(|(k, v)| (k.clone(), v_to_j(v))).collect()),
        V::Undef => J::Null,
        V::A(l) => J::A(l.iter().map(v_to_j).collect()),
    }
}

/// is "\d+(/\d)?\d*" fully
fn pos_like(s: &str) -> bool {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == 0 {
        return false;
    }
    if i < b.len() && b[i] == b'/' {
        if i + 1 < b.len() && b[i + 1].is_ascii_digit() {
            i += 2;
        } else {
            return false;
        }
    }
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    i == b.len()
}

/// JSON::add_VariationFeatureOverlapAllele_info for one per-feature hash.
fn json_vfoa(h: Hash) -> (String, Vec<String>, BTreeMap<String, J>) {
    let mut m: BTreeMap<String, J> = BTreeMap::new();
    let mut ftype = "intergenic".to_string();
    for (key, v) in h {
        let lk = key.to_lowercase();
        if let V::S(s) = &v {
            if key != "Allele" && lk != "used_ref" && lk != "given_ref" && s == "-" {
                continue;
            }
        }
        let v = match v {
            V::S(s) if s == "YES" => V::S("1".into()),
            x => x,
        };
        if key == "Feature_type" {
            ftype = v.join(",").to_lowercase();
            continue;
        }
        if let Some(ct) = key.strip_suffix("_position").or_else(|| key.strip_suffix("_Position")) {
            if !ct.is_empty() && ct.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
                let ct = ct.to_lowercase();
                let s = v.join(",");
                let mut it = s.splitn(3, '-');
                let a = it.next().unwrap_or("").to_string();
                let e = it.next().map(|x| x.to_string());
                let e = match e {
                    Some(x) if !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit()) => x,
                    _ => a.clone(),
                };
                if pos_like(&a) {
                    m.insert(format!("{ct}_start"), J::S(a));
                }
                if pos_like(&e) {
                    m.insert(format!("{ct}_end"), J::S(e));
                }
                continue;
            }
        }
        if !matches!(v, V::Undef) {
            m.insert(lk, v_to_j(&v));
        }
    }
    let ftype = ftype.replacen("feature", "_feature", 1);
    for tool in ["sift", "polyphen"] {
        if let Some(J::S(s)) = m.get(tool).cloned() {
            let (pred, score) = split_pred_score(&s);
            if let Some(p) = pred {
                m.insert(format!("{tool}_prediction"), J::S(p));
            }
            if let Some(sc) = score {
                m.insert(format!("{tool}_score"), J::S(sc));
            }
            m.remove(tool);
        }
    }
    // fix domains: m/(\w+)\:(\w+)/ per label; a failed match leaves the
    // previous label's captures in place, as Perl does
    if let Some(J::A(ds)) = m.get("domains").cloned() {
        static RE: std::sync::OnceLock<regex::Regex> = std::sync::OnceLock::new();
        let re = RE.get_or_init(|| regex::Regex::new(r"(\w+):(\w+)").unwrap());
        let mut last: Option<(String, String)> = None;
        let mut dom = Vec::new();
        for d in ds {
            let J::S(d) = d else { continue };
            if let Some(c) = re.captures(&d) {
                last = Some((c[1].to_string(), c[2].to_string()));
            }
            if let Some((db, name)) = &last {
                if perl_true(db) && perl_true(name) {
                    let mut o = BTreeMap::new();
                    o.insert("db".to_string(), J::S(db.clone()));
                    o.insert("name".to_string(), J::S(name.clone()));
                    dom.push(J::O(o));
                }
            }
        }
        m.insert("domains".into(), J::A(dom));
    }
    let cons: Vec<String> = match m.get("consequence") {
        Some(J::A(a)) => a.iter().filter_map(|x| if let J::S(s) = x { Some(s.clone()) } else { None }).collect(),
        _ => vec![],
    };
    let feat_key = format!("{}_id", ftype);
    for (from, to) in JSON_RENAME.iter().copied().chain(std::iter::once(("feature", feat_key.as_str()))) {
        if let Some(v) = m.remove(from) {
            m.insert(to.to_string(), v);
        }
    }
    (ftype, cons, m)
}

/// JSON::add_colocated_variant_info_JSON
fn json_colocated(e: &crate::colocated::Existing, alts: &[String], oc: &OutCfg) -> J {
    let mut ex: Vec<(String, Option<String>)> = e.cols.iter().filter(|(k, _)| k != "failed").cloned().collect();
    let mut freqs: BTreeMap<String, J> = BTreeMap::new();
    for a in alts {
        let mut fh: Hash = Hash::default();
        fh.insert("Allele".into(), V::S(a.clone()));
        add_colocated_frequency_data(&mut fh, e, oc, a, None);
        let mut am: BTreeMap<String, J> = BTreeMap::new();
        if let Some(V::L(l)) = fh.get("AF") {
            if let Some(f) = l.first() {
                am.insert("af".into(), J::S(f.clone()));
            }
        }
        for pop in crate::colocated::FREQ_FIELDS {
            if let Some(V::L(l)) = fh.get(&format!("{pop}_AF")) {
                if let Some(f) = l.first() {
                    am.insert(pop.to_lowercase(), J::S(f.clone()));
                }
                ex.retain(|(k, _)| k != pop);
            }
        }
        if !am.is_empty() {
            freqs.insert(a.clone(), J::O(am));
        }
    }
    let mut o: BTreeMap<String, J> = BTreeMap::new();
    for (k, v) in ex {
        let Some(v) = v else { continue };
        if v.is_empty() || (!k.contains("af") && v == "0") || crate::colocated::FREQ_FIELDS.contains(&k.as_str()) {
            continue;
        }
        o.insert(k, J::S(v));
    }
    if !freqs.is_empty() {
        o.insert("frequencies".into(), J::O(freqs));
    }
    for (from, to) in JSON_RENAME {
        if let Some(v) = o.remove(*from) {
            o.insert(to.to_string(), v);
        }
    }
    for f in ["clin_sig", "pubmed", "var_synonyms"] {
        let Some(J::S(v)) = o.get(f).cloned() else { continue };
        if f == "var_synonyms" {
            let mut sm: BTreeMap<String, J> = BTreeMap::new();
            for src in v.split("--") {
                let mut it = src.split("::");
                let name = it.next().unwrap_or("").to_string();
                let syns = it.next().unwrap_or("").split(',').filter(|x| !x.is_empty()).map(|x| J::S(x.to_string())).collect();
                sm.insert(name, J::A(syns));
            }
            o.insert(f.into(), J::O(sm));
        } else {
            o.insert(f.into(), J::A(v.split(',').filter(|x| !x.is_empty()).map(|x| J::S(x.to_string())).collect()));
        }
    }
    J::O(o)
}

fn split_pred_score(s: &str) -> (Option<String>, Option<String>) {
    // m/([a-z\_]+)?\(?([\d\.]+)?\)?/i
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && (b[i].is_ascii_alphabetic() || b[i] == b'_') {
        i += 1;
    }
    let pred = if i > 0 { Some(s[..i].to_string()) } else { None };
    let mut j = i;
    if j < b.len() && b[j] == b'(' {
        j += 1;
    }
    let st = j;
    while j < b.len() && (b[j].is_ascii_digit() || b[j] == b'.') {
        j += 1;
    }
    let score = if j > st { Some(s[st..j].to_string()) } else { None };
    (pred, score)
}

/// Build the JSON object for one VF (JSON::get_all_output_hashes_by_InputBuffer).
pub fn json_record(vf: &Vf, hashes: Vec<Hash>, vfh: &Hash, oc: &OutCfg) -> J {
    let mut m: BTreeMap<String, J> = BTreeMap::new();
    if let Some(l) = &vf.line {
        m.insert("input".into(), J::S(l.join(&oc.delimiter)));
    }
    if vf.vep_skip {
        return J::O(m);
    }
    m.insert("id".into(), vf.variation_name.clone().map(J::S).unwrap_or(J::Null));
    m.insert("seq_region_name".into(), J::S(vf.chr.clone()));
    m.insert("start".into(), J::S(vf.start.to_string()));
    m.insert("end".into(), J::S(vf.end.to_string()));
    m.insert("strand".into(), J::S(vf.strand.to_string()));
    let as_ = if vf.allele_string.is_empty() { vf.class_so_term() } else { vf.allele_string.clone() };
    m.insert("allele_string".into(), J::S(as_));
    m.insert("assembly_name".into(), oc.assembly.clone().map(J::S).unwrap_or(J::Null));
    if oc.is_vr && oc.var_synonyms {
        if let Some(syn) = &vf.vr_synonyms {
            m.insert("var_synonyms".into(), J::A(syn.iter().cloned().map(J::S).collect()));
        }
    }
    for (k, v) in vfh {
        if k == "Uploaded_variation" || k == "Location" {
            continue;
        }
        m.insert(k.to_lowercase(), v_to_j(v));
    }
    let mut all_cons: Vec<String> = Vec::new();
    for h in hashes {
        // per-feature hashes are built from an empty base hash
        let h: Hash = h.into_iter().filter(|(k, _)| !vfh.contains_key(k) || k == "Consequence").collect();
        let (ftype, cons, fm) = json_vfoa(h);
        all_cons.extend(cons);
        let key = format!("{ftype}_consequences");
        match m.get_mut(&key) {
            Some(J::A(a)) => a.push(J::O(fm)),
            _ => {
                m.insert(key, J::A(vec![J::O(fm)]));
            }
        }
    }
    for (from, to) in JSON_RENAME {
        if let Some(v) = m.remove(*from) {
            if !matches!(v, J::Null) {
                m.insert(to.to_string(), v);
            } else {
                m.insert(from.to_string(), v);
            }
        }
    }
    if let Some(c) = vf.custom.as_ref().filter(|c| !c.is_empty()) {
        m.insert("custom_annotations".into(), json_custom(c));
    }
    if let Some(ex) = &vf.existing {
        let alts: Vec<String> = match m.get("allele_string") {
            Some(J::S(a)) => a.split('/').skip(1).map(String::from).collect(),
            _ => vec![],
        };
        let mut list = Vec::new();
        for e in ex {
            list.push(json_colocated(e, &alts, oc));
        }
        if !list.is_empty() {
            m.insert("colocated_variants".into(), J::A(list));
        }
    }
    let ms = all_cons
        .iter()
        .filter(|t| t.as_str() != "?")
        .filter_map(|t| Csq::from_term(t).map(|c| (c.rank(), t.clone())).or(Some((u32::MAX, t.clone()))))
        .min_by_key(|x| x.0)
        .map(|x| x.1)
        .unwrap_or_else(|| "?".into());
    m.insert("most_severe_consequence".into(), J::S(ms));
    let mut j = J::O(m);
    j.numberify(NUMBERIFY_EXEMPT);
    j
}

// ---------------------------------------------------------------- headers

pub struct HeaderInfo {
    pub time: String,
    pub full_command: String,
    pub input_headers: Vec<String>,
    pub version_data: Vec<(String, String)>,
    pub cache_dir: Option<String>,
    /// --database: (database name, host, schema version)
    pub db: Option<(String, String, String)>,
}

pub const VEP_VERSION: &str = "115.2";
pub const API_VERSION: &str = "115";

/// BaseTab::headers (vep and tab formats)
pub fn tab_headers(oc: &OutCfg, info: &HeaderInfo) -> Vec<String> {
    let mut h = vec![
        format!("## ENSEMBL VARIANT EFFECT PREDICTOR v{VEP_VERSION}"),
        format!("## Output produced at {}", info.time),
    ];
    if let Some((n, host, _)) = &info.db {
        h.push(format!("## Connected to {n} on {host}"));
    }
    if let Some(d) = &info.cache_dir {
        h.push(format!("## Using cache in {d}"));
    }
    h.extend([
        format!("## Using API version {API_VERSION}, DB version {}", info.db.as_ref().map(|d| d.2.as_str()).unwrap_or("?")),
        format!("## vep-rs version {}", env!("CARGO_PKG_VERSION")),
    ]);
    for (k, v) in &info.version_data {
        h.push(format!("## {k} version {v}"));
    }
    let desc = |f: &str| field_description(f).map(|s| s.to_string());
    let other: HashMap<&str, &str> = oc.plugin_headers.iter().chain(oc.custom_headers.iter()).map(|(a, b)| (a.as_str(), b.as_str())).collect();
    h.push("## Column descriptions:".into());
    match oc.fmt {
        OutFmt::Tab => {
            for f in &oc.fields {
                let d = desc(f).or_else(|| other.get(f.as_str()).map(|s| s.to_string())).unwrap_or_else(|| "?".into());
                h.push(format!("## {f} : {d}"));
            }
        }
        _ => {
            for f in DEFAULT_OUTPUT_COLS {
                h.push(format!("## {} : {}", f, desc(f).unwrap_or_else(|| "?".into())));
            }
            h.push("## Extra column keys:".into());
            for f in &oc.fields {
                h.push(format!("## {} : {}", f, desc(f).unwrap_or_else(|| "?".into())));
            }
            for (a, b) in oc.plugin_headers.iter().chain(oc.custom_headers.iter()) {
                h.push(format!("## {a} : {b}"));
            }
        }
    }
    h.push(format!("## VEP command-line: {}", info.full_command));
    match oc.fmt {
        OutFmt::Tab => h.push(format!("#{}", oc.fields.join("\t"))),
        _ => {
            let mut c: Vec<&str> = DEFAULT_OUTPUT_COLS.to_vec();
            c.push("Extra");
            h.push(format!("#{}", c.join("\t")));
        }
    }
    h
}

/// VCF::headers
pub fn vcf_headers(oc: &OutCfg, info: &HeaderInfo) -> Vec<String> {
    let mut headers: Vec<String> = Vec::new();
    let col_heading;
    if !info.input_headers.is_empty() {
        if !info.input_headers.iter().any(|l| l.to_lowercase().starts_with("##fileformat=vcfv4")) {
            headers.push("##fileformat=VCFv4.1".into());
        }
        let pat = format!("id={},", oc.vcf_info_field.to_lowercase());
        for l in &info.input_headers {
            if oc.keep_csq || !(l.to_lowercase().contains(&pat) || l.starts_with("##VEP")) {
                headers.push(l.clone());
            }
        }
        col_heading = headers.pop().unwrap_or_default();
    } else {
        headers.push("##fileformat=VCFv4.1".into());
        col_heading = format!("#{}", ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"].join("\t"));
    }
    let mut v = format!("##VEP=\"v{VEP_VERSION}\" API=\"v{API_VERSION}\" time=\"{}\"", info.time);
    if let Some(d) = &info.cache_dir {
        v.push_str(&format!(" cache=\"{d}\""));
    }
    if let Some((n, host, _)) = &info.db {
        v.push_str(&format!(" db=\"{n}@{host}\""));
    }
    v.push_str(&format!(" vep-rs={}", env!("CARGO_PKG_VERSION")));
    for (k, val) in &info.version_data {
        v.push_str(&format!(" {k}=\"{val}\""));
    }
    headers.push(v);
    headers.push(format!(
        "##INFO=<ID={},Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: {}\">",
        oc.vcf_info_field,
        oc.fields.join("|")
    ));
    for (a, b) in &oc.plugin_headers {
        headers.push(format!("##{a}={b}"));
    }
    for (a, b) in &oc.custom_headers {
        headers.push(format!("##INFO=<ID={a},Number=.,Type=String,Description=\"{b}\">"));
    }
    headers.push(format!("##VEP-command-line='{}'", info.full_command));
    headers.push(col_heading);
    headers
}

/// variant_recoder's vcf_string: CHR-POS-REF-ALT from to_VCF_record, a
/// list when there are several ALTs.
pub fn vcf_string(vf: &Vf, oc: &OutCfg, chrom: Option<&[u8]>) -> J {
    let _ = oc;
    // VEP's parsers keep no vcf_record, so this is always rebuilt
    let rec: Vec<String> = genomic::to_vcf_record(vf, chrom);
    let one = |alt: &str| format!("{}-{}-{}-{}", vf.chr, rec[1], rec[3], alt);
    if rec[4].contains(',') {
        J::A(rec[4].split(',').map(|a| J::S(one(a))).collect())
    } else {
        J::S(one(&rec[4]))
    }
}

/// The VCF output line for one VF.
pub fn vcf_line(vf: &Vf, hashes: &[Hash], oc: &OutCfg, chrom: Option<&[u8]>) -> String {
    let mut line: Vec<String> = match (&vf.line, oc.input_is_vcf) {
        (Some(l), true) => l.clone(),
        _ => genomic::to_vcf_record(vf, chrom),
    };
    while line.len() < 8 {
        line.push(".".into());
    }
    let field = &oc.vcf_info_field;
    if line[7] == "." {
        line[7] = String::new();
    }
    if !oc.keep_csq {
        line[7] = strip_info_field(&line[7], field);
    }
    let chunks: Vec<String> = if vf.vep_skip { vec![] } else { hashes.iter().map(|h| vcf_chunk(h, oc, vf.strand)).collect() };
    if !chunks.is_empty() {
        if !line[7].is_empty() {
            line[7].push(';');
        }
        line[7].push_str(&format!("{}={}", field, chunks.join(",")));
    } else if line[7].is_empty() {
        line[7] = ".".into();
    }
    line.join("\t")
}

/// `s/(^|\;)$fieldname\=\S+?(\;\S|$)/$2/; s/^\;//`
fn strip_info_field(info: &str, field: &str) -> String {
    let pat = format!("{field}=");
    let b = info.as_bytes();
    let mut pos = None;
    let mut i = 0;
    while let Some(off) = info[i..].find(&pat) {
        let p = i + off;
        if p == 0 || b[p - 1] == b';' {
            pos = Some(p);
            break;
        }
        i = p + 1;
    }
    let Some(p) = pos else { return info.to_string() };
    // need at least one non-space char after '='
    let vstart = p + pat.len();
    if vstart >= b.len() || b[vstart].is_ascii_whitespace() {
        return info.to_string();
    }
    let lead = if p > 0 { p - 1 } else { 0 };
    // minimal \S+? then (;\S|$)
    let mut j = vstart + 1;
    let mut end = None;
    while j <= b.len() {
        if j == b.len() {
            end = Some((j, String::new()));
            break;
        }
        if b[j].is_ascii_whitespace() {
            break;
        }
        if b[j] == b';' && j + 1 < b.len() && !b[j + 1].is_ascii_whitespace() {
            end = Some((j + 2, info[j..j + 2].to_string()));
            break;
        }
        j += 1;
    }
    let Some((e, keep)) = end else { return info.to_string() };
    let mut out = String::new();
    out.push_str(&info[..lead.min(p)]);
    if p > 0 {
        // the ';' before the field is consumed by the match
    }
    out.push_str(&keep);
    out.push_str(&info[e..]);
    if let Some(s) = out.strip_prefix(';') {
        s.to_string()
    } else {
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strip_csq() {
        assert_eq!(strip_info_field("A=1;CSQ=xx;B=2", "CSQ"), "A=1;B=2");
        assert_eq!(strip_info_field("CSQ=xx;B=2", "CSQ"), "B=2");
        assert_eq!(strip_info_field("A=1;CSQ=xx", "CSQ"), "A=1");
        assert_eq!(strip_info_field("A=1", "CSQ"), "A=1");
        assert_eq!(strip_info_field("XCSQ=1", "CSQ"), "XCSQ=1");
    }

    #[test]
    fn positions() {
        assert!(pos_like("12"));
        assert!(pos_like("12/345"));
        assert!(!pos_like("?"));
        assert!(!pos_like(""));
    }
}
