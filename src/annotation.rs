//! GFF3 / GTF loading into `Transcript`s, following VEP's
//! `AnnotationSource::File::{BaseGXF,GFF,GTF}` rules (parent/child tree,
//! biotype inference, identifiers, tags, translation from CDS records).
//!
//! `vep_compat` reproduces VEP's feature-type whitelist exactly. With it
//! off (the default) transcripts under feature types VEP ignores, such as
//! Ensembl's own `ncRNA_gene`, are kept.

use crate::transcript::{Coding, Exon, Transcript};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Format {
    Gff,
    Gtf,
}

const GFF_INCLUDE: &[&str] = &[
    "aberrant_processed_transcript", "CDS", "C_gene_segment", "exon", "gene", "J_gene_segment",
    "lnc_RNA", "lincRNA", "lincRNA_gene", "miRNA", "miRNA_gene", "mt_gene", "nc_primary_transcript",
    "NMD_transcript_variant", "processed_pseudogene", "processed_transcript", "protein_coding_gene",
    "pseudogene", "pseudogenic_transcript", "RNA", "rRNA", "rRNA_gene", "snoRNA", "snoRNA_gene",
    "snRNA", "snRNA_gene", "supercontig", "transcript", "VD_gene_segment", "V_gene_segment",
    "D_gene_segment", "mRNA", "ncRNA", "primary_transcript", "tRNA",
];
const GTF_INCLUDE: &[&str] = &["cds", "CDS", "stop_codon", "exon", "gene", "transcript"];
/// Never transcripts or genes; skipped even outside compat mode.
const ALWAYS_SKIP: &[&str] = &[
    "chromosome", "region", "biological_region", "five_prime_UTR", "three_prime_UTR", "UTR",
    "start_codon", "Selenocysteine", "five_prime_utr", "three_prime_utr", "scaffold", "contig",
];

struct Rec {
    chrom: String,
    source: String,
    ftype: String,
    start: i64,
    end: i64,
    strand: i64,
    phase: i32,
    attrs: HashMap<String, String>,
    id: String,
    parents: Vec<String>,
}

fn url_decode(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' && i + 2 < b.len() {
            if let Ok(v) = u8::from_str_radix(&s[i + 1..i + 3], 16) {
                out.push(v);
                i += 3;
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn parse_attrs(fmt: Format, s: &str) -> HashMap<String, String> {
    let mut m: HashMap<String, String> = HashMap::new();
    if fmt == Format::Gff {
        for kv in s.trim().split(';') {
            let kv = kv.trim();
            if kv.is_empty() {
                continue;
            }
            if let Some((k, v)) = kv.split_once('=') {
                m.insert(k.to_string(), url_decode(v));
            }
        }
    } else {
        for kv in s.trim().split(';') {
            let kv = kv.trim();
            if kv.is_empty() {
                continue;
            }
            let (k, v) = match kv.split_once(char::is_whitespace) {
                Some((k, v)) => (k, v.trim().trim_matches('"')),
                None => (kv, ""),
            };
            m.entry(k.to_string())
                .and_modify(|e| {
                    e.push(',');
                    e.push_str(v)
                })
                .or_insert_with(|| v.to_string());
        }
    }
    m
}

pub fn detect_format(path: &Path) -> Format {
    let n = path.to_string_lossy().to_lowercase();
    if n.contains(".gtf") { Format::Gtf } else { Format::Gff }
}

fn open_text(path: &Path) -> Result<Box<dyn BufRead>, String> {
    let mut f = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(|e| e.to_string())?;
    let f = File::open(path).map_err(|e| e.to_string())?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

fn convert_phase(p: i32) -> i32 {
    match p {
        1 => 2,
        2 => 1,
        x => x,
    }
}

fn strip_prefix_id(s: &str) -> String {
    let l = s.to_lowercase();
    if l.starts_with("gene:") {
        s[5..].to_string()
    } else if l.starts_with("transcript:") {
        s[11..].to_string()
    } else {
        s.to_string()
    }
}

pub struct LoadStats {
    pub seqnames: std::collections::HashSet<String>,
    pub transcripts: usize,
    pub skipped_types: HashMap<String, usize>,
    /// chr -> 1 Mb region bin -> skipped feature types with a record VEP's
    /// region scan of that bin reads, in file order
    pub skipped_bins: HashMap<String, std::collections::BTreeMap<i64, Vec<String>>>,
    pub orphans: usize,
}

pub fn load(path: &Path, vep_compat: bool) -> Result<(Vec<Transcript>, LoadStats), String> {
    let fmt = detect_format(path);
    let short_name = path.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let include: &[&str] = if fmt == Format::Gff { GFF_INCLUDE } else { GTF_INCLUDE };
    let mut stats = LoadStats { seqnames: Default::default(), transcripts: 0, skipped_types: HashMap::new(), skipped_bins: HashMap::new(), orphans: 0 };

    let mut recs: Vec<Rec> = Vec::new();
    let mut seen_lines: std::collections::HashSet<u64> = std::collections::HashSet::new();
    let reader = open_text(path)?;
    for line in reader.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        if !stats.seqnames.contains(f[0]) {
            stats.seqnames.insert(f[0].to_string());
        }
        let ftype = f[2];
        let included = include.contains(&ftype);
        if (vep_compat && !included) || (!vep_compat && ALWAYS_SKIP.contains(&ftype)) {
            *stats.skipped_types.entry(ftype.to_string()).or_default() += 1;
            if let (Ok(st), Ok(en)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) {
                // a scan of bin b covers starts up to (b+1) Mb and ends from b Mb
                let bins = stats.skipped_bins.entry(f[0].to_string()).or_default();
                for b in ((st - 1).max(0) / 1_000_000)..=(en.max(st) / 1_000_000) {
                    let v = bins.entry(b).or_default();
                    if !v.iter().any(|t| t == ftype) {
                        v.push(ftype.to_string());
                    }
                }
            }
            continue;
        }
        // VEP de-duplicates identical records by md5 of the line.
        let h = {
            use std::hash::{Hash, Hasher};
            let mut s = std::collections::hash_map::DefaultHasher::new();
            line.hash(&mut s);
            s.finish()
        };
        if !seen_lines.insert(h) {
            continue;
        }
        let attrs = parse_attrs(fmt, f[8]);
        let start: i64 = f[3].parse().map_err(|_| format!("bad start in line: {line}"))?;
        let end: i64 = f[4].parse().map_err(|_| format!("bad end in line: {line}"))?;
        let strand = if f[6] == "-" { -1 } else { 1 };
        let phase = f[7].parse::<i32>().unwrap_or(0);
        let (id, parents) = match fmt {
            Format::Gff => {
                let id = attrs
                    .get("ID")
                    .or_else(|| attrs.get("Name"))
                    .or_else(|| attrs.get("id"))
                    .or_else(|| attrs.get("name"))
                    .cloned()
                    .unwrap_or_else(|| format!("__anon{}", recs.len()));
                let p = attrs.get("Parent").or_else(|| attrs.get("parent"));
                let parents = p.map(|p| p.split(',').map(|s| s.to_string()).collect()).unwrap_or_default();
                (id, parents)
            }
            Format::Gtf => {
                let lt = ftype.to_lowercase();
                let id = attrs.get(&format!("{ftype}_id")).cloned().unwrap_or_else(|| format!("__anon{}", recs.len()));
                let parent_key = match lt.as_str() {
                    "exon" | "cds" | "stop_codon" => Some("transcript_id"),
                    "transcript" => Some("gene_id"),
                    _ => None,
                };
                let parents = parent_key
                    .and_then(|k| attrs.get(k))
                    .map(|p| p.split(',').map(|s| s.to_string()).collect())
                    .unwrap_or_default();
                (id, parents)
            }
        };
        recs.push(Rec {
            chrom: f[0].to_string(),
            source: f[1].to_string(),
            ftype: ftype.to_string(),
            start,
            end,
            strand,
            phase,
            attrs,
            id,
            parents,
        });
    }

    // Build the parent/child tree. Records are keyed by id; later records
    // with the same id replace earlier ones in the lookup (as in VEP).
    let mut by_id: HashMap<&str, usize> = HashMap::new();
    for (i, r) in recs.iter().enumerate() {
        by_id.insert(r.id.as_str(), i);
    }
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); recs.len()];
    let mut has_missing_parent = vec![false; recs.len()];
    for (i, r) in recs.iter().enumerate() {
        for p in &r.parents {
            if p.is_empty() {
                continue;
            }
            match by_id.get(p.as_str()) {
                Some(&pi) => children[pi].push(i),
                None => has_missing_parent[i] = true,
            }
        }
    }
    let is_gene = |r: &Rec| r.ftype.contains("gene") || r.ftype == "processed_transcript" || r.ftype == "RNA";
    let is_sub = |r: &Rec| {
        let t = r.ftype.to_lowercase();
        t == "exon" || t == "cds" || t == "stop_codon"
    };

    let mut out = Vec::new();
    // top-level records: those without (non-empty) parents
    for (i, r) in recs.iter().enumerate() {
        let top = r.parents.iter().all(|p| p.is_empty());
        let mut tr_list: Vec<(usize, Option<usize>)> = Vec::new();
        if top {
            if is_gene(r) {
                for &c in &children[i] {
                    tr_list.push((c, Some(i)));
                }
            } else {
                tr_list.push((i, None));
            }
        } else if !vep_compat && has_missing_parent[i] && !is_sub(r) {
            // Parent gene missing or filtered: keep the transcript anyway.
            if !children[i].is_empty() {
                stats.orphans += 1;
                tr_list.push((i, None));
            }
        }
        for (ti, gi) in tr_list {
            if let Some(t) = build_transcript(vep_compat, fmt, &recs, &children, ti, gi, &short_name) {
                out.push(t);
            }
        }
    }
    stats.transcripts = out.len();
    Ok((out, stats))
}

fn build_transcript(
    vep_compat: bool,
    fmt: Format,
    recs: &[Rec],
    children: &[Vec<usize>],
    ti: usize,
    gi: Option<usize>,
    short_name: &str,
) -> Option<Transcript> {
    let tr = &recs[ti];
    let kids = &children[ti];
    if kids.is_empty() {
        return None;
    }
    let gene = gi.map(|g| &recs[g]);
    let a = &tr.attrs;
    let id = strip_prefix_id(a.get("transcript_id").map(|s| s.as_str()).unwrap_or(&tr.id));
    let biotype = match fmt {
        Format::Gtf => a
            .get("transcript_biotype")
            .or_else(|| a.get("transcript_type"))
            .or_else(|| a.get("biotype"))
            .cloned()
            .or_else(|| Some(tr.source.clone())),
        Format::Gff => a
            .get("biotype")
            .or_else(|| a.get("transcript_type"))
            .or_else(|| a.get("transcript_biotype"))
            .cloned()
            .or_else(|| {
                let t = tr.ftype.to_lowercase();
                if t == "mrna" {
                    Some("protein_coding".to_string())
                } else if t == "ncrna" {
                    a.get("ncrna_class").cloned()
                } else if let Some(seg) = t.strip_suffix("_gene_segment") {
                    Some(format!("IG_{}_gene", seg.to_uppercase()))
                } else if gene.and_then(|g| g.attrs.get("description")).is_some_and(|d| d.starts_with("microRNA")) {
                    Some("miRNA".to_string())
                } else {
                    a.get("gbkey").cloned()
                }
            }),
    }
    .filter(|b| !b.is_empty())?;

    let mut exons: Vec<&Rec> = Vec::new();
    let mut cdss: Vec<&Rec> = Vec::new();
    for &k in kids {
        let c = &recs[k];
        match c.ftype.to_lowercase().as_str() {
            "exon" => exons.push(c),
            "cds" | "stop_codon" => {
                // keyed by start, last one wins
                if let Some(pos) = cdss.iter().position(|x| x.start == c.start) {
                    cdss[pos] = c;
                } else {
                    cdss.push(c);
                }
            }
            _ => {}
        }
    }
    if exons.is_empty() {
        return None;
    }
    let strand = tr.strand;
    let has_rank = exons.iter().all(|e| e.attrs.get("rank").and_then(|r| r.parse::<i64>().ok()).is_some());
    if strand > 0 {
        exons.sort_by_key(|e| e.start);
    } else {
        exons.sort_by_key(|e| -e.start);
    }
    if has_rank {
        exons.sort_by_key(|e| e.attrs.get("rank").and_then(|r| r.parse::<i64>().ok()).unwrap_or(0));
    } else {
        for w in exons.windows(2) {
            let (a, b) = (w[0], w[1]);
            if a.start <= b.end && b.start <= a.end {
                return None; // overlapping exons: Ensembl add_Exon throws
            }
        }
    }

    let mut model_exons = Vec::new();
    let mut ordered: Vec<(&Rec, usize)> = Vec::new();
    let mut pool = cdss.clone();
    for (ei, e) in exons.iter().enumerate() {
        let mut here: Vec<&Rec> = Vec::new();
        pool.retain(|c| {
            if c.start >= e.start && c.start <= e.end {
                here.push(c);
                false
            } else {
                true
            }
        });
        if strand > 0 {
            here.sort_by_key(|c| c.start);
        } else {
            here.sort_by_key(|c| -c.start);
        }
        let phase = here.first().map(|c| convert_phase(c.phase)).unwrap_or(-1);
        for c in here {
            ordered.push((c, ei));
        }
        model_exons.push(Exon { start: e.start, end: e.end, phase, cdna_start: 0, cdna_end: 0, id: None });
    }

    let gene_id = a
        .get("gene_id")
        .cloned()
        .or_else(|| {
            a.get("dbxref").or_else(|| a.get("Dbxref")).and_then(|d| {
                d.split(',').find_map(|p| p.split_once(':').filter(|(k, _)| *k == "GeneID").map(|(_, v)| v.to_string()))
            })
        })
        .or_else(|| gene.and_then(|g| g.attrs.get("gene_id").cloned().or_else(|| Some(strip_prefix_id(&g.id)))))
        .or_else(|| tr.parents.first().map(|p| strip_prefix_id(p)));
    let symbol = a
        .get("gene_name")
        .or_else(|| a.get("gene"))
        .cloned()
        .filter(|s| !s.is_empty())
        .or_else(|| gene.and_then(|g| g.attrs.get("name").or_else(|| g.attrs.get("Name")).cloned()));
    let tags: Vec<&str> = a.get("tag").map(|t| t.split(',').collect()).unwrap_or_default();
    let codon_table = if matches!(tr.chrom.as_str(), "MT" | "chrM" | "M" | "chrMT") { 2 } else { 1 };

    let mut t = Transcript {
        id,
        version: a.get("version").cloned(),
        chrom: tr.chrom.clone(),
        start: tr.start,
        end: tr.end,
        strand,
        biotype,
        gene_id,
        gene_version: gene.and_then(|g| g.attrs.get("version").cloned()),
        symbol,
        canonical: tags.contains(&"Ensembl_canonical"),
        mane_select: tags.contains(&"MANE_Select"),
        mane_plus_clinical: tags.contains(&"MANE_Plus_Clinical"),
        tsl: a.get("transcript_support_level").or_else(|| a.get("tsl")).cloned(),
        ccds: a.get("ccdsid").cloned(),
        source: short_name.to_string(),
        exons: model_exons,
        introns: vec![],
        coding: None,
        has_frameshift_intron: false,
        codon_table,
        first_exon_phase: -1,
        length: 0,
        cache: None,
    };
    t.finalise();

    if let (Some(&(first, fe)), Some(&(last, le))) = (ordered.first(), ordered.last()) {
        let ex = &t.exons;
        let tl_start = if first.strand > 0 { first.start - ex[fe].start + 1 } else { ex[fe].end - first.end + 1 };
        let tl_end = if last.strand > 0 { last.end - ex[le].start + 1 } else { ex[le].end - last.start + 1 };
        let cdna_coding_start = ex[..fe].iter().map(|e| e.end - e.start + 1).sum::<i64>() + tl_start;
        let cdna_coding_end = ex[..le].iter().map(|e| e.end - e.start + 1).sum::<i64>() + tl_end;
        let (region_start, region_end) = if strand > 0 {
            (ex[fe].start + tl_start - 1, ex[le].start + tl_end - 1)
        } else {
            (ex[le].end - tl_end + 1, ex[fe].end - tl_start + 1)
        };
        t.coding = Some(Coding {
            cdna_coding_start,
            cdna_coding_end,
            region_start,
            region_end,
            start_exon_phase: ex[fe].phase,
            protein_id: first.attrs.get("protein_id").cloned(),
            // VEP (BaseGXF.pm) always creates GFF/GTF translations with
            // -VERSION => 1; by default use the real version from the CDS.
            protein_version: if vep_compat {
                Some("1".to_string())
            } else {
                first.attrs.get("version").cloned().or_else(|| first.attrs.get("protein_version").cloned())
            },
        });
    }
    if t.biotype == "protein_coding" && t.exons.is_empty() {
        return None;
    }
    Some(t)
}

/// Transcripts of one chromosome, sorted, with a simple window index.
pub struct ChromIndex {
    pub transcripts: Vec<Transcript>,
    max_len: i64,
}

impl ChromIndex {
    pub fn new(mut transcripts: Vec<Transcript>) -> ChromIndex {
        transcripts.sort_by(|a, b| a.start.cmp(&b.start).then(a.end.cmp(&b.end)).then(a.id.cmp(&b.id)));
        let max_len = transcripts.iter().map(|t| t.end - t.start + 1).max().unwrap_or(0);
        ChromIndex { transcripts, max_len }
    }

    /// Indices of transcripts whose [start - flank, end + flank] overlaps [lo, hi].
    pub fn query(&self, lo: i64, hi: i64, flank: i64) -> Vec<usize> {
        let min_start = lo - flank - self.max_len;
        let first = self.transcripts.partition_point(|t| t.start < min_start);
        let mut out = Vec::new();
        for (i, t) in self.transcripts.iter().enumerate().skip(first) {
            if t.start - flank > hi {
                break;
            }
            if t.end + flank >= lo {
                out.push(i);
            }
        }
        out
    }
}
