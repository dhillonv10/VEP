//! RiboseqORFs: consequences recalculated against Ribo-seq ORFs, each built
//! into a transcript of its own and run through the consequence engine.

use super::tabixdata::{Rec, TabixFile, TabixSource};
use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::effects::{annotate, format_coords, Options};
use crate::of::{Hash, V};
use crate::transcript::{Coding, Exon, Transcript};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("RiboseqORFs", riboseq_orfs)]
}

const COLS: [&str; 26] = [
    "chrom", "chromStart", "chromEnd", "name", "score", "strand", "thickStart", "thickEnd", "reserved", "blockCount", "blockSize", "chromStarts", "name2",
    "cdsStartStat", "cdsEndStat", "exonFrames", "type", "geneName", "geneName2", "geneType", "transcript_biotype", "sequence", "all_transcript_ids",
    "all_gene_ids", "replicated", "ref_studies",
];

#[derive(Clone)]
struct Orf {
    f: Vec<Option<String>>,
}

impl Orf {
    fn g(&self, k: &str) -> &str {
        COLS.iter().position(|c| *c == k).and_then(|i| self.f.get(i)).and_then(|x| x.as_deref()).unwrap_or("")
    }
}

impl Rec for Orf {
    // get_start/get_end read keys parse_data never sets: no overlap filter
    fn start(&self) -> i64 {
        i64::MIN
    }
    fn end(&self) -> i64 {
        i64::MAX
    }
}

struct RiboseqOrfs {
    src: TabixSource<Orf>,
    json: bool,
}

fn riboseq_orfs(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = super::params_to_hash(&params).unwrap_or_default();
    if cfg.s("fasta").is_none() {
        // there is no database to fetch sequence from
        return Err("ERROR: Cannot generate sequences in offline mode without FASTA file (--fasta)\n".into());
    }
    let Some(file) = h.get("file") else {
        return Err("\n  ERROR: No file specified\nTry using 'file=path/to/Ribo-seq_ORFs.bed.gz'\n".into());
    };
    let mut src = TabixSource::open(std::slice::from_ref(file))?.no_expand();
    src.user_params(&h);
    let json = cfg.s("output_format") == Some("json") || cfg.on("rest");
    Ok(Box::new(RiboseqOrfs { src, json }))
}

fn num(s: &str) -> i64 {
    crate::perl::num(s) as i64
}

impl RiboseqOrfs {
    fn orf_hash(&self, p: &Pctx, orf: &Orf) -> Result<Vec<(String, V)>, String> {
        let ctx = p.ctx.ok_or("no sequence")?;
        let vf = p.vf;
        let strand = if orf.g("strand") == "+" { 1 } else { -1 };
        let cs = num(orf.g("chromStart"));
        let starts: Vec<&str> = orf.g("chromStarts").split(',').collect();
        let sizes: Vec<&str> = orf.g("blockSize").split(',').collect();
        let frames: Vec<&str> = orf.g("exonFrames").split(',').collect();
        let mut exons = Vec::new();
        for k in 0..num(orf.g("blockCount")).max(0) as usize {
            let s = cs + num(starts.get(k).copied().unwrap_or("0"));
            let e = s + num(sizes.get(k).copied().unwrap_or("0"));
            let phase = frames.get(k).map(|x| num(x) as i32).unwrap_or(0);
            exons.push(Exon { start: s + 1, end: e, phase, cdna_start: 0, cdna_end: 0, id: None });
        }
        if strand == -1 {
            exons.reverse();
        }
        if exons.is_empty() {
            return Err("no exons".into());
        }
        let (first, last) = (exons[0].clone(), exons[exons.len() - 1].clone());
        let mut tr = Transcript {
            id: orf.g("name").to_string(),
            version: Some("1".into()),
            chrom: vf.chr.clone(),
            start: exons.iter().map(|e| e.start).min().unwrap(),
            end: exons.iter().map(|e| e.end).max().unwrap(),
            strand,
            biotype: orf.g("transcript_biotype").to_string(),
            gene_id: None,
            gene_version: None,
            symbol: None,
            canonical: false,
            mane_select: false,
            mane_plus_clinical: false,
            tsl: None,
            ccds: None,
            source: String::new(),
            exons,
            introns: vec![],
            coding: None,
            has_frameshift_intron: false,
            codon_table: 1,
            first_exon_phase: 0,
            length: 0,
            cache: None,
        };
        tr.finalise();
        // SEQ_END is the whole spliced length, counted in the end exon
        let len = tr.length;
        let (rs, re) = if strand == 1 { (first.start, last.start + len - 1) } else { (last.end - len + 1, first.end) };
        let before_end = tr.exons.last().map(|e| e.cdna_start - 1).unwrap_or(0);
        tr.coding = Some(Coding {
            cdna_coding_start: 1,
            cdna_coding_end: before_end + len,
            region_start: rs,
            region_end: re,
            start_exon_phase: first.phase,
            protein_id: None,
            protein_version: Some("1".into()),
        });
        let sq = tr.build_seqs(ctx.seq, false);
        let pred = sq.peptide.clone().unwrap_or_default();
        let annot = orf.g("sequence");
        if pred != annot {
            let var = vf.variation_name.clone().unwrap_or_default();
            return Err(format!("Unexpected translation sequence for {var}:\n  - Predicted: {pred}\n  - Annotated: {annot}\n"));
        }
        let alleles = crate::of::raw_alleles(vf);
        let fwd = |s: &str| if vf.strand < 0 && s != "-" { crate::seq::revcomp(s) } else { s.to_string() };
        let fref = fwd(&alleles[0].0);
        let so_class = vf.class_so_term();
        let var_class = crate::vcf::var_class_display(&so_class);
        let opts = Options { up: p.oc.up, down: p.oc.down, vf_strand: vf.strand, default_starts: true, ..Options::default() };
        // get_all_alternate_TranscriptVariationAlleles->[0]: the VF's first alt
        let first_alt = alleles.iter().find(|a| !a.1).map(|a| a.0.clone()).unwrap_or_default();
        let r0 = annotate(&tr, &sq, vf.start, vf.end, &fref, &fwd(&first_alt), var_class, None, &opts);
        let r = annotate(&tr, &sq, vf.start, vf.end, &fref, &fwd(&p.a.allele), var_class, None, &opts);
        let mut ocs = r0.consequences.clone();
        ocs.sort_by_key(|c| c.rank());
        let impact = ocs.first().map(|c| V::s(c.impact().as_str())).unwrap_or(V::Undef);
        let ts = r.translation_start.or(Some(1));
        let cds = r.cds_start.or(Some(1));
        let cdna = r.cdna_start.or(Some(1));
        let mut h: Vec<(String, V)> = vec![
            ("RiboseqORFs_CDS_position".into(), V::s(format_coords(cds, r.cds_end))),
            ("RiboseqORFs_cDNA_position".into(), V::s(format_coords(cdna, r.cdna_end))),
            ("RiboseqORFs_consequences".into(), V::L(ocs.iter().map(|c| c.term().to_string()).collect())),
            ("RiboseqORFs_id".into(), V::s(tr.id.clone())),
            ("RiboseqORFs_impact".into(), impact),
            ("RiboseqORFs_protein_position".into(), V::s(format_coords(ts, r.translation_end))),
            ("RiboseqORFs_publications".into(), V::L(orf.g("ref_studies").split(',').filter(|s| !s.is_empty()).map(String::from).collect())),
        ];
        if let Some(aa) = r.amino_acids.clone().filter(|s| crate::perl::truthy(Some(s))) {
            h.push(("RiboseqORFs_amino_acids".into(), V::S(aa)));
        }
        if let Some(c) = r.codons.clone().filter(|s| crate::perl::truthy(Some(s))) {
            h.push(("RiboseqORFs_codons".into(), V::S(c)));
        }
        h.sort_by(|a, b| a.0.cmp(&b.0));
        Ok(h)
    }
}

impl Plugin for RiboseqOrfs {
    fn name(&self) -> &str {
        "RiboseqORFs"
    }
    fn header(&self) -> Vec<(String, String)> {
        [
            ("RiboseqORFs_id", "Ribo-seq ORF identifier"),
            ("RiboseqORFs_consequences", "Recalculated consequences based on Ribo-seq ORF evidence"),
            ("RiboseqORFs_cDNA_position", "Recalculated position of base pair in cDNA sequence"),
            ("RiboseqORFs_CDS_position", "Recalculated position of base pair in coding sequence"),
            ("RiboseqORFs_protein_position", "Recalculated position of amino acid in protein"),
            ("RiboseqORFs_amino_acids", "Reference and recalculated variant codon sequence"),
            ("RiboseqORFs_codons", "Reference and recalculated variant amino acids"),
            ("RiboseqORFs_impact", "Subjective impact classification of recalculated consequence type"),
            ("RiboseqORFs_publications", "Associated publications"),
        ]
        .iter()
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect()
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let (s, e) = (vf.start.min(vf.end), vf.start.max(vf.end));
        let parse = |l: &str, _: &TabixFile| -> Option<Orf> {
            // `@output_hash{@header} = split /\t/` drops trailing empty fields
            let mut f: Vec<Option<String>> = l.split('\t').map(|x| Some(x.to_string())).collect();
            while f.last().is_some_and(|x| x.as_deref() == Some("")) {
                f.pop();
            }
            Some(Orf { f })
        };
        let data = match self.src.get_data(&vf.chr, s, e, None, &parse) {
            Ok(d) => d,
            Err(m) => return Out::Die(m),
        };
        for orf in &data {
            if let Some(pkg) = super::genetab::no_transcript_pkg(p) {
                return super::genetab::transcript_die(pkg);
            }
            let tid = p.transcript().map(|t| t.id.clone()).unwrap_or_default();
            if !orf.g("all_transcript_ids").split(',').any(|x| x == tid) {
                continue;
            }
            return match self.orf_hash(p, orf) {
                Ok(h) if self.json => Out::Fields(vec![("RiboseqORFs".into(), V::H(h))]),
                Ok(h) => Out::Fields(h),
                Err(m) => Out::Die(m),
            };
        }
        Out::none()
    }
}
