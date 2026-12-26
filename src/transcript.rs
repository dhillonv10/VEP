//! Transcript model and a faithful port of Ensembl's `TranscriptMapper`
//! (genomic -> cDNA -> CDS -> peptide), including its insertion and gap
//! semantics, which VEP's consequence predicates depend on.

use crate::fasta::subseq;
use crate::seq::{revcomp, translate_transcript};

#[derive(Clone, Debug)]
pub struct Exon {
    pub start: i64,
    pub end: i64,
    /// Ensembl exon phase (-1 when the exon has no CDS).
    pub phase: i32,
    pub cdna_start: i64,
    pub cdna_end: i64,
    /// stable_id (cache exons; GFF/GTF exons have none in VEP)
    pub id: Option<Box<str>>,
}

#[derive(Clone, Debug)]
pub struct Intron {
    pub start: i64,
    pub end: i64,
    pub frameshift: bool,
    /// 1-based intron number in transcript order.
    pub number: usize,
}

#[derive(Clone, Debug)]
pub struct Coding {
    pub cdna_coding_start: i64,
    pub cdna_coding_end: i64,
    pub region_start: i64,
    pub region_end: i64,
    /// Phase of the translation's start exon (pads translateable seq with N).
    pub start_exon_phase: i32,
    pub protein_id: Option<String>,
    pub protein_version: Option<String>,
}

#[derive(Clone, Debug)]
pub struct Transcript {
    pub id: String,
    pub version: Option<String>,
    pub chrom: String,
    pub start: i64,
    pub end: i64,
    pub strand: i64,
    pub biotype: String,
    pub gene_id: Option<String>,
    pub gene_version: Option<String>,
    pub symbol: Option<String>,
    pub canonical: bool,
    pub mane_select: bool,
    pub mane_plus_clinical: bool,
    pub tsl: Option<String>,
    pub ccds: Option<String>,
    pub source: String,
    /// Exons in transcript order.
    pub exons: Vec<Exon>,
    /// Introns in transcript order (zero-length ones included for numbering).
    pub introns: Vec<Intron>,
    pub coding: Option<Coding>,
    pub has_frameshift_intron: bool,
    pub codon_table: u8,
    /// Phase of the first exon (TranscriptMapper start_phase / cds_start shift).
    pub first_exon_phase: i32,
    /// Spliced (cDNA) length.
    pub length: i64,
    /// Fields only VEP cache transcripts carry.
    pub cache: Option<std::sync::Arc<crate::cache::CacheInfo>>,
}

pub fn versioned(id: &str, version: Option<&str>) -> String {
    let has_ver = id.rsplit_once('.').is_some_and(|(_, v)| !v.is_empty() && v.chars().all(|c| c.is_ascii_digit()));
    match version {
        Some(v) if !has_ver => format!("{id}.{v}"),
        _ => id.to_string(),
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Seg {
    C(i64, i64),
    Gap,
}

impl Seg {
    pub fn is_coord(&self) -> bool {
        matches!(self, Seg::C(..))
    }
}

pub fn first_last(segs: &[Seg]) -> (Option<i64>, Option<i64>) {
    let s = match segs.first() {
        Some(Seg::C(a, _)) => Some(*a),
        _ => None,
    };
    let e = match segs.last() {
        Some(Seg::C(_, b)) => Some(*b),
        _ => None,
    };
    (s, e)
}

/// Per-transcript sequences used by the effect predicates.
#[derive(Debug, Default)]
pub struct TrSeqs {
    pub spliced: String,
    pub translateable: String,
    pub five_utr: Option<String>,
    pub three_utr: Option<String>,
    pub peptide: Option<String>,
    /// Genomic span of the transcript on its own strand (feature slice).
    pub feature_slice: String,
}

impl Transcript {
    /// Finalise derived fields once exons/coding are set.
    pub fn finalise(&mut self) {
        let mut pos = 0;
        for e in self.exons.iter_mut() {
            e.cdna_start = pos + 1;
            pos += e.end - e.start + 1;
            e.cdna_end = pos;
        }
        self.length = pos;
        self.first_exon_phase = self.exons.first().map(|e| e.phase).unwrap_or(-1);
        self.introns.clear();
        for i in 0..self.exons.len().saturating_sub(1) {
            let (a, b) = (&self.exons[i], &self.exons[i + 1]);
            let (s, e) = if self.strand == 1 { (a.end + 1, b.start - 1) } else { (b.end + 1, a.start - 1) };
            let fs = s <= e && (e - s).abs() <= 12;
            if fs {
                self.has_frameshift_intron = true;
            }
            self.introns.push(Intron { start: s, end: e, frameshift: fs, number: i + 1 });
        }
    }

    /// BaseVariationFeature::_get_transcript_key (stable_id_dbID).
    pub fn tv_key(&self) -> String {
        match self.cache.as_ref().map(|c| c.db_id).filter(|&d| d != 0) {
            Some(d) => format!("{}_{}", self.id, d),
            None => self.id.clone(),
        }
    }

    pub fn display_id(&self) -> String {
        self.id.clone()
    }

    /// `stable_id.version` unless the id already ends in `.N` or has no version.
    pub fn versioned_id(&self) -> String {
        versioned(&self.id, self.version.as_deref())
    }

    fn map_coords(&self, start: i64, end: i64) -> Vec<Seg> {
        let mut pairs: Vec<&Exon> = self.exons.iter().filter(|e| e.start <= end && e.end >= start).collect();
        pairs.sort_by_key(|e| e.start);
        let mut out = Vec::new();
        let mut cur = start;
        let mut last: Option<&Exon> = None;
        for e in pairs {
            if cur < e.start {
                out.push(Seg::Gap);
                cur = e.start;
            }
            let (ts, te);
            if self.strand == 1 {
                ts = e.cdna_start + (cur - e.start);
                te = if end > e.end { e.cdna_end } else { e.cdna_start + (end - e.start) };
            } else {
                te = e.cdna_end - (cur - e.start);
                ts = if end > e.end { e.cdna_start } else { e.cdna_end - (end - e.start) };
            }
            out.push(Seg::C(ts, te));
            cur = e.end + 1;
            last = Some(e);
        }
        match last {
            None => out.push(Seg::Gap),
            Some(l) if l.end < end => out.push(Seg::Gap),
            _ => {}
        }
        if self.strand == -1 {
            out.reverse();
        }
        out
    }

    /// Bio::EnsEMBL::Mapper::map_coordinates incl. map_insert.
    pub fn genomic2cdna(&self, start: i64, end: i64) -> Vec<Seg> {
        if start != end + 1 {
            return self.map_coords(start, end);
        }
        let coords = self.map_coords(end, start);
        if coords.len() == 1 {
            return match coords[0] {
                Seg::C(a, b) => vec![Seg::C(b, a)],
                Seg::Gap => vec![Seg::Gap],
            };
        }
        if coords.len() != 2 {
            return coords;
        }
        let (c1, c2) = if self.strand == -1 { (coords[1], coords[0]) } else { (coords[0], coords[1]) };
        let mut out = Vec::new();
        if let Seg::C(a, b) = c1 {
            out.push(if self.strand == -1 { Seg::C(a, b - 1) } else { Seg::C(a + 1, b) });
        }
        if let Seg::C(a, b) = c2 {
            if self.strand == -1 {
                out.insert(0, Seg::C(a + 1, b));
            } else {
                out.push(Seg::C(a, b - 1));
            }
        }
        out
    }

    /// TranscriptMapper::cdna2genomic: (start, end, is_gap) pieces in cDNA
    /// order; a gap carries the cDNA coordinates it could not map.
    pub fn cdna2genomic(&self, start: i64, end: i64) -> Vec<(i64, i64, bool)> {
        let mut ex: Vec<&Exon> = self.exons.iter().filter(|e| e.cdna_start <= end && e.cdna_end >= start).collect();
        ex.sort_by_key(|e| e.cdna_start);
        let mut out = Vec::new();
        let mut cur = start;
        for e in ex {
            if cur < e.cdna_start {
                out.push((cur, e.cdna_start - 1, true));
                cur = e.cdna_start;
            }
            let last = end.min(e.cdna_end);
            if self.strand == 1 {
                out.push((e.start + (cur - e.cdna_start), e.start + (last - e.cdna_start), false));
            } else {
                out.push((e.end - (last - e.cdna_start), e.end - (cur - e.cdna_start), false));
            }
            cur = last + 1;
        }
        if cur <= end {
            out.push((cur, end, true));
        }
        out
    }

    /// TranscriptMapper::pep2genomic
    pub fn pep2genomic(&self, start: i64, end: i64) -> Vec<(i64, i64, bool)> {
        let cs = self.coding.as_ref().map(|c| c.cdna_coding_start).unwrap_or(0);
        let shift = self.first_exon_phase.max(0) as i64;
        self.cdna2genomic(3 * start - 2 + (cs - 1) - shift, 3 * end + (cs - 1) - shift)
    }

    pub fn genomic2cds(&self, start: i64, end: i64) -> Vec<Seg> {
        let Some(c) = &self.coding else { return vec![Seg::Gap] };
        let (cs, ce) = (c.cdna_coding_start, c.cdna_coding_end);
        let mut out = Vec::new();
        for seg in self.genomic2cdna(start, end) {
            match seg {
                Seg::Gap => out.push(Seg::Gap),
                Seg::C(s, e) => {
                    if e < cs || s > ce {
                        out.push(Seg::Gap);
                    } else {
                        let mut a = s - cs + 1;
                        let mut b = e - cs + 1;
                        if s < cs {
                            out.push(Seg::Gap);
                            a = 1;
                        }
                        let end_gap = e > ce;
                        if end_gap {
                            b = ce - cs + 1;
                        }
                        out.push(Seg::C(a, b));
                        if end_gap {
                            out.push(Seg::Gap);
                        }
                    }
                }
            }
        }
        out
    }

    pub fn genomic2pep(&self, start: i64, end: i64) -> Vec<Seg> {
        let shift = self.first_exon_phase.max(0) as i64;
        self.genomic2cds(start, end)
            .into_iter()
            .map(|s| match s {
                Seg::C(a, b) => Seg::C((a + shift + 2).div_euclid(3), (b + shift + 2).div_euclid(3)),
                g => g,
            })
            .collect()
    }

    pub fn cds_phase_shift(&self) -> i64 {
        self.first_exon_phase.max(0) as i64
    }

    /// Build the sequences the predicates need. With `vep_compat`, the UTR
    /// sequences of minus-strand transcripts reproduce a VEP 115 GFF/FASTA
    /// mode bug: BaseTranscriptVariation::_generic_utr transfers the
    /// transcript onto its reverse-strand feature slice and the FASTA-backed
    /// slice then reads each exon from the mirror-image genomic interval
    /// [tr.start + tr.end - exon.end, tr.start + tr.end - exon.start].
    pub fn build_seqs(&self, chrom: &[u8], vep_compat: bool) -> TrSeqs {
        let mut spliced = String::with_capacity(self.length as usize);
        for e in &self.exons {
            let s = subseq(chrom, e.start, e.end);
            if self.strand == 1 {
                spliced.push_str(&s);
            } else {
                spliced.push_str(&revcomp(&s));
            }
        }
        let mut seqs = TrSeqs { spliced, ..Default::default() };
        let fs = subseq(chrom, self.start, self.end);
        seqs.feature_slice = if self.strand == 1 { fs } else { revcomp(&fs) };
        if let Some(c) = &self.coding {
            let (s, e) = (c.cdna_coding_start, c.cdna_coding_end);
            let sp = &seqs.spliced;
            // substr: a coding end past the transcript (as a translation
            // whose SEQ_END counts the whole transcript) stops at its end
            let e = e.min(sp.len() as i64);
            let mut t = if s >= 1 && e >= s {
                sp[(s - 1) as usize..e as usize].to_string()
            } else {
                String::new()
            };
            if c.start_exon_phase > 0 {
                t = "N".repeat(c.start_exon_phase as usize) + &t;
            }
            let utr_src: String = if vep_compat && self.strand == -1 {
                let m = self.start + self.end;
                self.exons.iter().map(|ex| revcomp(&subseq(chrom, m - ex.end, m - ex.start))).collect()
            } else {
                sp.clone()
            };
            let five = if s > 1 { utr_src.get(..(s - 1) as usize).unwrap_or("").to_string() } else { String::new() };
            let three = utr_src.get(e as usize..).unwrap_or("").to_string();
            seqs.five_utr = if five.is_empty() { None } else { Some(five) };
            seqs.three_utr = if three.is_empty() { None } else { Some(three) };
            seqs.peptide = translate_transcript(self.codon_table, &t);
            seqs.translateable = t;
        }
        if let Some(c) = &self.cache {
            // the cache's _variation_effect_feature_cache wins over sequence
            // derived from the genome
            if self.coding.is_some() {
                if let Some(t) = &c.translateable_seq {
                    seqs.translateable = t.clone();
                }
                if c.peptide.is_some() {
                    seqs.peptide = c.peptide.clone();
                }
            }
            seqs.five_utr = c.five_prime_utr.clone().filter(|s| !s.is_empty());
            seqs.three_utr = c.three_prime_utr.clone().filter(|s| !s.is_empty());
        }
        seqs
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tr(strand: i64) -> Transcript {
        let mut t = Transcript {
            id: "T".into(), version: None, chrom: "1".into(), start: 100, end: 400, strand,
            biotype: "protein_coding".into(), gene_id: None, gene_version: None, symbol: None,
            canonical: false, mane_select: false, mane_plus_clinical: false, tsl: None, ccds: None,
            source: String::new(), exons: vec![], introns: vec![], coding: None,
            has_frameshift_intron: false, codon_table: 1, first_exon_phase: -1, length: 0, cache: None,
        };
        let ex = [(100, 199), (300, 400)];
        t.exons = ex.iter().map(|&(s, e)| Exon { start: s, end: e, phase: -1, cdna_start: 0, cdna_end: 0, id: None }).collect();
        if strand == -1 {
            t.exons.reverse();
        }
        t.finalise();
        t
    }

    #[test]
    fn mapping_plus() {
        let t = tr(1);
        assert_eq!(t.genomic2cdna(150, 150), vec![Seg::C(51, 51)]);
        assert_eq!(t.genomic2cdna(195, 305), vec![Seg::C(96, 100), Seg::Gap, Seg::C(101, 106)]);
        // insertion between 199 and 200 (last exon base / intron)
        assert_eq!(t.genomic2cdna(200, 199), vec![Seg::C(101, 100)]);
        // insertion inside the intron
        assert_eq!(t.genomic2cdna(250, 249), vec![Seg::Gap]);
    }

    #[test]
    fn mapping_minus() {
        let t = tr(-1);
        // exon 300-400 is first in transcript: cdna 1..101
        assert_eq!(t.genomic2cdna(400, 400), vec![Seg::C(1, 1)]);
        assert_eq!(t.genomic2cdna(150, 150), vec![Seg::C(151, 151)]);
        assert_eq!(t.genomic2cdna(195, 305), vec![Seg::C(96, 101), Seg::Gap, Seg::C(102, 106)]);
        assert_eq!(t.genomic2cdna(301, 300), vec![Seg::C(101, 100)]);
    }
}
