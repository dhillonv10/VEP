//! Output formatting: VCF CSQ (OutputFactory::VCF) and the per-allele
//! output hash.

use std::collections::BTreeMap;

/// VEP's fixed leading VCF columns.
pub const VCF_COLS: &[&str] = &[
    "Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature_type", "Feature", "BIOTYPE", "EXON", "INTRON",
    "HGVSc", "HGVSp", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons",
    "Existing_variation",
];

/// Constants::FLAG_FIELDS, in order.
pub const FLAG_FIELDS: &[(&str, &[&str])] = &[
    ("individual", &["IND", "ZYG"]),
    ("individual_zyg", &["ZYG"]),
    ("allele_number", &["ALLELE_NUM"]),
    ("show_ref_allele", &["REF_ALLELE"]),
    ("uploaded_allele", &["UPLOADED_ALLELE"]),
    ("user", &["IMPACT", "DISTANCE", "STRAND", "FLAGS"]),
    ("flag_pick", &["PICK"]),
    ("flag_pick_allele", &["PICK"]),
    ("flag_pick_allele_gene", &["PICK"]),
    ("variant_class", &["VARIANT_CLASS"]),
    ("minimal", &["MINIMISED"]),
    ("spdi", &["SPDI"]),
    ("ga4gh_vrs", &["GA4GH_VRS"]),
    ("clinvar_somatic_classification", &["CLINVAR_SOMATIC_CLASSIFICATION"]),
    ("symbol", &["SYMBOL", "SYMBOL_SOURCE", "HGNC_ID"]),
    ("biotype", &["BIOTYPE"]),
    ("canonical", &["CANONICAL"]),
    ("mane_select", &["MANE", "MANE_SELECT"]),
    ("mane", &["MANE", "MANE_SELECT", "MANE_PLUS_CLINICAL"]),
    ("tsl", &["TSL"]),
    ("flag_gencode_primary", &["GENCODE_PRIMARY"]),
    ("appris", &["APPRIS"]),
    ("ccds", &["CCDS"]),
    ("protein", &["ENSP"]),
    ("uniprot", &["SWISSPROT", "TREMBL", "UNIPARC", "UNIPROT_ISOFORM"]),
    ("xref_refseq", &["RefSeq"]),
    ("refseq", &["REFSEQ_MATCH", "REFSEQ_OFFSET"]),
    ("merged", &["REFSEQ_MATCH", "SOURCE", "REFSEQ_OFFSET"]),
    ("use_transcript_ref", &["GIVEN_REF", "USED_REF"]),
    ("bam_edited", &["BAM_EDIT"]),
    ("custom", &["SOURCE"]),
    ("gene_phenotype", &["GENE_PHENO"]),
    ("nearest", &["NEAREST"]),
    ("ambiguity", &["AMBIGUITY"]),
    ("sift", &["SIFT"]),
    ("polyphen", &["PolyPhen"]),
    ("numbers", &["EXON", "INTRON"]),
    ("domains", &["DOMAINS"]),
    ("mirna", &["miRNA"]),
    ("hgvs", &["HGVSc", "HGVSp", "HGVS_OFFSET"]),
    ("hgvsg", &["HGVSg"]),
    ("af", &["AF"]),
    ("af_1kg", &["AF", "AFR_AF", "AMR_AF", "EAS_AF", "EUR_AF", "SAS_AF"]),
    ("max_af", &["MAX_AF", "MAX_AF_POPS"]),
    ("check_frequency", &["FREQS"]),
    ("check_existing", &["CLIN_SIG", "SOMATIC", "PHENO"]),
    ("pubmed", &["PUBMED"]),
    ("check_svs", &["SV"]),
    ("dont_skip", &["CHECK_REF"]),
    ("overlaps", &["OverlapBP", "OverlapPC"]),
    ("shift_length", &["SHIFT_LENGTH"]),
    ("var_synonyms", &["VAR_SYNONYMS"]),
    ("regulatory", &["BIOTYPE", "MOTIF_NAME", "MOTIF_POS", "HIGH_INF_POS", "MOTIF_SCORE_CHANGE", "TRANSCRIPTION_FACTORS"]),
    ("cell_type", &["CELL_TYPE"]),
];

pub fn field_description(f: &str) -> &'static str {
    match f {
        "Allele" => "The variant allele used to calculate the consequence",
        "Consequence" => "Consequence type",
        "IMPACT" => "Subjective impact classification of consequence type",
        "SYMBOL" => "Gene symbol (e.g. HGNC)",
        "Gene" => "Stable ID of affected gene",
        "Feature_type" => "Type of feature - Transcript, RegulatoryFeature or MotifFeature",
        "Feature" => "Stable ID of feature",
        "BIOTYPE" => "Biotype of transcript or regulatory feature",
        "EXON" => "Exon number(s) / total",
        "INTRON" => "Intron number(s) / total",
        "HGVSc" => "HGVS coding sequence name",
        "HGVSp" => "HGVS protein sequence name",
        "cDNA_position" => "Relative position of base pair in cDNA sequence",
        "CDS_position" => "Relative position of base pair in coding sequence",
        "Protein_position" => "Relative position of amino acid in protein",
        "Amino_acids" => "Reference and variant amino acids",
        "Codons" => "Reference and variant codon sequence",
        "Existing_variation" => "Identifier(s) of co-located known variants",
        "DISTANCE" => "Shortest distance from variant to transcript",
        "STRAND" => "Strand of the feature (1/-1)",
        "FLAGS" => "Transcript quality flags",
        "VARIANT_CLASS" => "SO variant class",
        "SYMBOL_SOURCE" => "Source of gene symbol",
        "HGNC_ID" => "Stable identifer of HGNC gene symbol",
        "CANONICAL" => "Indicates if transcript is canonical for this gene",
        "MANE" => "MANE (Matched Annotation from NCBI and EMBL-EBI) set(s) the transcript belongs to",
        "MANE_SELECT" => "MANE Select (Matched Annotation from NCBI and EMBL-EBI) Transcript",
        "MANE_PLUS_CLINICAL" => "MANE Plus Clinical (Matched Annotation from NCBI and EMBL-EBI) Transcript",
        "TSL" => "Transcript support level",
        "CCDS" => "Indicates if transcript is a CCDS transcript",
        "ENSP" => "Protein identifer",
        "SOURCE" => "Source of transcript",
        "HGVS_OFFSET" => "Indicates by how many bases the HGVS notations for this variant have been shifted",
        _ => "",
    }
}

pub fn build_fields(flags: &[&str], custom_names: &[String]) -> Vec<String> {
    let mut out: Vec<String> = VCF_COLS.iter().map(|s| s.to_string()).collect();
    for (flag, fields) in FLAG_FIELDS {
        if flags.contains(flag) {
            for f in *fields {
                if !out.iter().any(|x| x == f) {
                    out.push(f.to_string());
                }
            }
        }
    }
    out.extend(custom_names.iter().cloned());
    out
}

/// One output record (per allele and feature).
pub type Hash = BTreeMap<&'static str, String>;

pub fn vcf_chunk(fields: &[String], h: &Hash) -> String {
    let mut parts = Vec::with_capacity(fields.len());
    for f in fields {
        let v = h.get(f.as_str()).map(|s| s.as_str()).unwrap_or("");
        if v.is_empty() {
            parts.push(String::new());
            continue;
        }
        let mut d = if f != "Allele" && v == "-" { String::new() } else { v.to_string() };
        if d.contains(',') {
            d = d.replace(',', "&");
        }
        if d.contains(';') {
            d = d.replace(';', "%3B");
        }
        if d.bytes().any(|b| b.is_ascii_whitespace()) {
            let mut o = String::with_capacity(d.len());
            let mut ws = false;
            for ch in d.chars() {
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
            d = o;
        }
        if d.contains('|') {
            d = d.replace('|', "&");
        }
        parts.push(d);
    }
    parts.join("|")
}
