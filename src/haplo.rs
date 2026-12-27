//! haplo (Haplosaurus): from phased VCF genotypes, each sample's two
//! haplotype sequences of every protein-coding transcript (CDS and
//! protein), with their differences from the reference, counts and
//! frequencies; written as tab-separated lines or JSON.
//!
//! Ports the haplo script, Bio::EnsEMBL::VEP::Haplo::* (Runner,
//! InputBuffer, Parser::VCF, AnnotationType::Transcript, the annotation
//! sources' transcript trees) and Bio::EnsEMBL::Variation's
//! TranscriptHaplotypeContainer, TranscriptHaplotype, CDSHaplotype and
//! ProteinHaplotype.
//!
//! Where Perl's behaviour is a plain bug the port does what the code
//! means instead:
//! - a missing allele ("./1", "1|.", a haploid "1" or an allele index
//!   past ALT) leaves that haplotype's reference sequence alone; Perl
//!   read the undefined allele as an empty one and deleted the reference
//!   bases (with "uninitialized value" warnings);
//! - a CDS difference is matched to the variant behind it with this
//!   transcript's CDS coordinates; Perl used whatever coordinates the
//!   last transcript of the buffer had left on the shared variant.

use crate::config::{Config, PVal};
use crate::effects::{self, Options};
use crate::json::{fmt_g15, J};
use crate::perlhash::PHash;
use crate::runner::Runner;
use crate::seq::revcomp;
use crate::transcript::{Seg, TrSeqs, Transcript};
use md5::Digest;
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Write};

const SPEC: &str = "help config=s input_file|i=s format=s output_format=s delimiter=s haplotype_frequencies=s species=s \
registry=s host=s port=s user|u=s password|pass=s db_version=i assembly|a=s genomes refseq merged all_refseq gencode_basic \
is_multispecies=i chr=s phased dont_skip transcript_filter=s verbose|v quiet|q output_file|o=s warning_file=s \
force_overwrite|force json dont_export=s database cache cache_version=i show_cache_info dir=s dir_cache=s offline \
custom=s@ gff=s gtf=s fasta=s sereal synonyms=s debug";

const USAGE: &str = "#---------------#
# Haplosaurus   #
#---------------#

Versions:
  ensembl-vep : 115.2 (vep-rs)

Help: dev@ensembl.org , helpdesk@ensembl.org
Twitter: @ensembl

Usage:
perl haplo.pl [--cache|--offline|--database] [arguments]

Basic options
=============

--help                 Display this message and quit

-i | --input_file      Input file
-o | --output_file     Output file
--force_overwrite      Force overwriting of output file
--species [species]    Species to use [default: \"human\"]

--cache                Enables use of the cache. Add --refseq or --merged to use the refseq or merged cache, (if installed).
--database             Enable VEP to use local or remote databases.
--offline              Enable offline mode. No database connections will be made, and a cache file or GFF/GTF file is required for annotation

--json                 Write output in JSON format
--haplotype_frequencies [file]
                       File of observed protein haplotype frequencies (by hex)
";

fn md5_hex(s: &str) -> String {
    format!("{:x}", md5::Md5::digest(s.as_bytes()))
}

/// Getopt::Long under pass_through (Config.pm sets it): unknown options
/// and stray words are dropped.
fn pass_through(args: &[String]) -> Vec<String> {
    let specs: Vec<(Vec<&str>, bool)> = SPEC
        .split_whitespace()
        .map(|s| match s.split_once('=') {
            Some((n, _)) => (n.split('|').collect(), true),
            None => (s.split('|').collect(), false),
        })
        .collect();
    let find = |name: &str| -> Option<bool> {
        if let Some(s) = specs.iter().find(|s| s.0.contains(&name)) {
            return Some(s.1);
        }
        let hits: Vec<_> = specs.iter().filter(|s| s.0.iter().any(|n| n.starts_with(name))).collect();
        (hits.len() == 1 && !name.is_empty()).then(|| hits[0].1)
    };
    let mut out = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        i += 1;
        let Some(body) = a.strip_prefix("--").or_else(|| a.strip_prefix('-')).filter(|b| !b.is_empty()) else { continue };
        let (name, inline) = match body.split_once('=') {
            Some((n, _)) => (n, true),
            None => (body, false),
        };
        if let Some(takes) = find(name) {
            out.push(a.clone());
            if takes && !inline && i < args.len() {
                out.push(args[i].clone());
                i += 1;
            }
        }
    }
    out
}

/// One VCF line (Parser::VCF::create_VariationFeatures).
struct HVf {
    chr: String,
    start: i64,
    end: i64,
    /// REF then the ALTs
    alleles: Vec<String>,
    /// ids->[0] || undef
    name: Option<String>,
    /// _vf_identifier: start_end_allelestring
    ident: String,
    /// sample => genotype alleles (None: missing), in Perl's key order
    gts: Vec<(String, Vec<Option<String>>)>,
}

impl HVf {
    fn allele_string(&self) -> String {
        self.alleles.join("/")
    }
}

/// The VCF reader of Haplo::Parser::VCF (BaseVCF4 underneath).
struct VcfIn {
    lines: Box<dyn BufRead>,
    samples: Vec<String>,
    line_number: usize,
    pending: Option<String>,
}

fn open_input(p: &str) -> Result<Box<dyn BufRead>, String> {
    let f = std::fs::File::open(p).map_err(|e| format!("ERROR: Could not open input file {p}: {e}"))?;
    let mut r = std::io::BufReader::new(f);
    let gz = r.fill_buf().map(|b| b.starts_with(&[0x1f, 0x8b])).unwrap_or(false);
    Ok(if gz { Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(r))) } else { Box::new(r) })
}

impl VcfIn {
    fn open(path: &str) -> Result<VcfIn, String> {
        let mut lines: Box<dyn BufRead> = if path == "STDIN" || path == "-" {
            Box::new(std::io::BufReader::new(std::io::stdin()))
        } else {
            open_input(path)?
        };
        let mut samples = Vec::new();
        let mut line_number = 0;
        let mut pending = None;
        let mut buf = String::new();
        loop {
            buf.clear();
            if lines.read_line(&mut buf).map_err(|e| e.to_string())? == 0 {
                break;
            }
            line_number += 1;
            let l = buf.trim_end_matches(['\n', '\r']);
            if let Some(h) = l.strip_prefix("#CHROM") {
                samples = h.split('\t').skip(9).map(String::from).collect();
                continue;
            }
            if l.starts_with('#') {
                continue;
            }
            pending = Some(l.to_string());
            break;
        }
        if samples.is_empty() {
            return Err("ERROR: VCF file contains no sample/individual entries\n".into());
        }
        Ok(VcfIn { lines, samples, line_number, pending })
    }

    fn next_line(&mut self) -> Result<Option<String>, String> {
        if let Some(p) = self.pending.take() {
            return Ok(Some(p));
        }
        let mut buf = String::new();
        loop {
            buf.clear();
            if self.lines.read_line(&mut buf).map_err(|e| e.to_string())? == 0 {
                return Ok(None);
            }
            self.line_number += 1;
            let l = buf.trim_end_matches(['\n', '\r']);
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            return Ok(Some(l.to_string()));
        }
    }

    /// Parser::VCF::next, with get_samples_genotypes(undef, 1).
    fn next(&mut self) -> Result<Option<HVf>, String> {
        let Some(l) = self.next_line()? else { return Ok(None) };
        let rec: Vec<&str> = l.split('\t').collect();
        let get = |i: usize| rec.get(i).copied().unwrap_or("");
        let chr = get(0).to_string();
        let start: i64 = get(1).parse().unwrap_or(0);
        let r = get(3);
        let alt = get(4);
        let alts: Vec<String> = if alt.is_empty() { vec![] } else { alt.split(',').map(String::from).collect() };
        let info = get(7);
        // BaseVCF4::get_end
        let svlen = info.split(';').find_map(|kv| kv.strip_prefix("SVLEN="));
        let end_tag = info.split(';').find_map(|kv| kv.strip_prefix("END="));
        let end = if let Some(l) = svlen {
            start + l.split(',').next().unwrap_or("0").parse::<i64>().unwrap_or(0).abs() - 1
        } else if let Some(e) = end_tag {
            e.parse().unwrap_or(start)
        } else if info.contains("SVTYPE") || alt.contains(['<', '[', ']', '>']) {
            start
        } else {
            start + r.len() as i64 - 1
        };
        let ids: Vec<&str> = get(2).split(';').collect();
        let name = ids.first().filter(|s| !s.is_empty() && **s != "0").map(|s| s.to_string());
        let mut alleles = vec![r.to_string()];
        alleles.extend(alts);
        let ident = format!("{start}_{end}_{}", alleles.join("/"));
        // get_samples_info: the GT of each sample column, keyed (and
        // iterated) as Perl's hashes are
        let gt_index = get(8).split(':').position(|f| f == "GT");
        let mut info_h: PHash<Option<String>> = PHash::new();
        for (k, s) in self.samples.iter().enumerate() {
            let v = gt_index.and_then(|gi| rec.get(9 + k).and_then(|c| c.split(':').nth(gi)).map(String::from));
            info_h.insert(s, v);
        }
        let mut gts_h: PHash<Vec<Option<String>>> = PHash::new();
        if gt_index.is_some() {
            for (s, gt) in info_h.iter() {
                let Some(gt) = gt else { continue };
                // non_ref_only: /^(0[\\\|\/]?)+$/
                if is_all_ref(gt) {
                    continue;
                }
                let phased = gt.contains('|');
                let parts: Vec<&str> = gt.split(if phased { '|' } else { '/' }).collect();
                let g: Vec<Option<String>> = parts
                    .iter()
                    .map(|p| if *p == "." { None } else { p.parse::<usize>().ok().and_then(|i| alleles.get(i).cloned()) })
                    .collect();
                if g.iter().all(|a| a.as_deref().is_none_or(|a| a.is_empty())) {
                    continue;
                }
                gts_h.insert(s, g);
            }
        }
        let gts = gts_h.iter().map(|(s, g)| (s.to_string(), g.clone())).collect();
        Ok(Some(HVf { chr, start, end, alleles, name, ident, gts }))
    }
}

fn is_all_ref(gt: &str) -> bool {
    let b = gt.as_bytes();
    if b.is_empty() {
        return false;
    }
    let mut i = 0;
    while i < b.len() {
        if b[i] != b'0' {
            return false;
        }
        i += 1;
        if i < b.len() && matches!(b[i], b'\\' | b'|' | b'/') {
            i += 1;
        }
    }
    true
}

/// TranscriptTree: per chromosome, the merged spans of the tree's
/// transcripts (Set::IntervalTree [s-1, e) intervals, merged on overlap).
struct Tree {
    spans: HashMap<String, Vec<(i64, i64)>>,
}

impl Tree {
    fn new(items: Vec<(String, i64, i64)>) -> Tree {
        let mut by: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
        for (c, s, e) in items {
            by.entry(c).or_default().push((s, e));
        }
        let mut spans = HashMap::new();
        for (c, mut v) in by {
            v.sort();
            let mut m: Vec<(i64, i64)> = Vec::new();
            for (s, e) in v {
                match m.last_mut() {
                    // [s-1, e) meets [ms-1, me) when s - 1 < me
                    Some(last) if s - 1 < last.1 => last.1 = last.1.max(e),
                    _ => m.push((s, e)),
                }
            }
            spans.insert(c, m);
        }
        Tree { spans }
    }

    /// Spans meeting the interval [lo, hi) (Set::IntervalTree::fetch).
    fn fetch(&self, chr: &str, lo: i64, hi: i64) -> Vec<(i64, i64)> {
        let Some(v) = self.spans.get(chr) else { return vec![] };
        let i = v.partition_point(|&(_, e)| e <= lo);
        v[i..].iter().take_while(|&&(s, _)| s - 1 < hi).copied().collect()
    }

    /// InputBuffer::get_max_from_tree
    fn max_from(&self, chr: &str, mut s: i64, mut e: i64) -> i64 {
        let mut prev = 0;
        loop {
            // TranscriptTree::fetch($c, $s - 1, $e) queries [$s - 2, $e)
            let regions = self.fetch(chr, s - 2, e);
            if regions.is_empty() {
                break;
            }
            for r in regions {
                if r.1 > e {
                    (s, e) = r;
                }
            }
            if prev == e {
                break;
            }
            prev = e;
        }
        prev
    }
}

/// One CDS or protein haplotype (TranscriptHaplotype).
#[derive(Clone)]
struct Hap {
    cds: bool,
    seq: String,
    hex: String,
    has_indel: bool,
    length_diff: i64,
    frameshift: bool,
    samples: PHash<i64>,
    /// "allele|vf identifier" => variant
    contributing: PHash<usize>,
    other_hexes: PHash<i64>,
}

impl Hap {
    fn new(cds: bool, seq: String, hex: String, indel: bool, length_diff: i64, frameshift: bool) -> Hap {
        Hap { cds, seq, hex, has_indel: indel, length_diff, frameshift, samples: PHash::new(), contributing: PHash::new(), other_hexes: PHash::new() }
    }
}

/// A raw difference: the aligned bases and the 0-based position of the last.
struct RawDiff {
    a1: String,
    a2: String,
    p: i64,
}

/// What a haplotype shows: name, diffs, flags.
struct HapView {
    name: String,
    diffs: Vec<J>,
    diff_names: Vec<String>,
    aligned: (String, String),
    flags: Vec<String>,
}

/// Utils::Sequence::align_seqs: Needleman-Wunsch, match 10, mismatch and
/// gap -10, ties going to the gaps.
fn align_seqs(s1: &[u8], s2: &[u8]) -> (String, String) {
    let (l1, l2) = (s1.len(), s2.len());
    let w = l2 + 1;
    // traceback: 0 diagonal, 1 gap in seq2 (ins), 2 gap in seq1 (del)
    let mut tb = vec![0u8; (l1 + 1) * w / 4 + 1];
    let set = |tb: &mut Vec<u8>, i: usize, j: usize, v: u8| {
        let k = i * w + j;
        tb[k / 4] |= v << ((k % 4) * 2);
    };
    let get = |tb: &Vec<u8>, i: usize, j: usize| -> u8 {
        let k = i * w + j;
        (tb[k / 4] >> ((k % 4) * 2)) & 3
    };
    let mut prev: Vec<i32> = (0..=l2).map(|j| -10 * j as i32).collect();
    let mut cur = vec![0i32; l2 + 1];
    for j in 0..=l2 {
        set(&mut tb, 0, j, 2);
    }
    for i in 1..=l1 {
        cur[0] = -10 * i as i32;
        set(&mut tb, i, 0, 1);
        for j in 1..=l2 {
            let s = if s1[i - 1] == s2[j - 1] { 10 } else { -10 };
            let sub = prev[j - 1] + s;
            let del = cur[j - 1] - 10;
            let ins = prev[j] - 10;
            if sub > del && sub > ins {
                cur[j] = sub;
            } else if del > ins {
                cur[j] = del;
                set(&mut tb, i, j, 2);
            } else {
                cur[j] = ins;
                set(&mut tb, i, j, 1);
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let (mut i, mut j) = (l1, l2);
    let mut a1 = Vec::with_capacity(l1.max(l2));
    let mut a2 = Vec::with_capacity(l1.max(l2));
    while !(i == 0 && j == 0) {
        match get(&tb, i, j) {
            0 => {
                i -= 1;
                j -= 1;
                a1.push(s1[i]);
                a2.push(s2[j]);
            }
            2 => {
                j -= 1;
                a1.push(b'-');
                a2.push(s2[j]);
            }
            _ => {
                i -= 1;
                a1.push(s1[i]);
                a2.push(b'-');
            }
        }
    }
    a1.reverse();
    a2.reverse();
    (String::from_utf8_lossy(&a1).into_owned(), String::from_utf8_lossy(&a2).into_owned())
}

/// TranscriptHaplotype::_get_raw_diffs over the aligned sequences.
fn raw_diffs(al1: &str, al2: &str) -> Vec<RawDiff> {
    let mut out = Vec::new();
    if al1 == al2 {
        return out;
    }
    let b1 = al1.as_bytes();
    let mut b2 = al2.as_bytes().to_vec();
    if b2.len() < b1.len() {
        b2.resize(b1.len(), b'-');
    }
    let n = b1.len().max(b2.len());
    let at = |b: &[u8], i: usize| b.get(i).copied();
    let mut cur: Option<RawDiff> = None;
    let mut pp: i64 = -2;
    let (mut g1p, mut g2p) = (false, false);
    for i in 0..n {
        let (c1, c2) = (at(b1, i), at(&b2, i));
        if c1 == c2 {
            continue;
        }
        let (c1, c2) = (c1.map(|c| c as char), c2.map(|c| c as char));
        let g1 = c1 == Some('-');
        let g2 = c2 == Some('-');
        let p = i as i64;
        match cur.as_mut() {
            Some(d) if pp == p - 1 && g1 == g1p && g2 == g2p => {
                d.a1.extend(c1);
                d.a2.extend(c2);
                d.p = p;
            }
            _ => {
                if let Some(d) = cur.take() {
                    out.push(d);
                }
                cur = Some(RawDiff { a1: c1.map(String::from).unwrap_or_default(), a2: c2.map(String::from).unwrap_or_default(), p });
            }
        }
        pp = p;
        g1p = g1;
        g2p = g2;
    }
    out.extend(cur);
    out
}

/// TranscriptHaplotype::_format_diff
fn format_diff(d: &RawDiff) -> String {
    let pos = d.p - d.a1.len() as i64 + 2;
    if d.a1.contains('-') {
        let a2 = if d.a2.len() > 3 { format!("{{{}}}", d.a2.len()) } else { d.a2.clone() };
        format!("{pos}ins{a2}")
    } else if d.a2.contains('-') {
        let a1 = if d.a1.len() > 3 { format!("{{{}}}", d.a1.len()) } else { d.a1.clone() };
        format!("{pos}del{a1}")
    } else {
        format!("{pos}{}>{}", d.a1, d.a2)
    }
}

/// get_aligned_sequences
fn aligned(reference: &str, h: &Hap) -> (String, String) {
    let (a, b) = if h.has_indel { align_seqs(reference.as_bytes(), h.seq.as_bytes()) } else { (reference.to_string(), h.seq.clone()) };
    let longest = a.len().max(b.len());
    let pad = |s: String| {
        let n = longest - s.len();
        s + &"-".repeat(n)
    };
    (pad(a), pad(b))
}

/// The prediction matrices of a transcript (_get_prediction_matrices).
struct Matrices {
    sift: Option<crate::cache::PredMatrix>,
    polyphen: Option<crate::cache::PredMatrix>,
}

/// One transcript's haplotypes (TranscriptHaplotypeContainer).
struct Thc {
    tr: Transcript,
    sq: TrSeqs,
    /// Perl's $tr->{cds} and $tr->{protein}
    cds: String,
    protein: String,
    cds_haps: PHash<Hap>,
    prot_haps: PHash<Hap>,
    counts: PHash<i64>,
    /// the buffer's variants this transcript maps, with their CDS coordinates
    mapped: Vec<(usize, i64, i64)>,
    total_population: i64,
}

struct Ctx<'a> {
    vfs: &'a [HVf],
    samples: &'a [String],
    ploidy: usize,
}

fn substr_bytes(s: &[u8], off: usize, len: usize) -> &[u8] {
    let a = off.min(s.len());
    let b = (off + len).min(s.len());
    &s[a..b]
}

impl Thc {
    /// TranscriptHaplotypeContainer::new: None without a translation.
    fn new(tr: Transcript, sq: TrSeqs, gts: &[(usize, usize)], cx: &Ctx) -> Option<Thc> {
        tr.coding.as_ref()?;
        let cds = sq.translateable.clone();
        let last = if cds.len() >= 3 { &cds[cds.len() - 3..] } else { cds.as_str() };
        let has_stop = matches!(last, "TAA" | "TAG" | "TGA");
        let protein = sq.peptide.clone().unwrap_or_default() + if has_stop { "*" } else { "" };
        // _variation_features: unique by identifier, in Perl's order
        let mut by_id: PHash<usize> = PHash::new();
        for &(vi, _) in gts {
            by_id.insert(&cx.vfs[vi].ident, vi);
        }
        let mut mapped = Vec::new();
        let mut mapping: HashMap<usize, (i64, i64)> = HashMap::new();
        for (_, &vi) in by_id.iter() {
            let v = &cx.vfs[vi];
            let segs = tr.genomic2cds(v.start, v.end);
            if segs.len() == 1 {
                if let Seg::C(a, b) = segs[0] {
                    mapping.insert(vi, (a, b));
                    mapped.push((vi, a, b));
                }
            } else if segs.iter().any(|s| s.is_coord()) {
                eprintln!("WARNING: genomic coord {}-{} possibly maps across coding/non-coding boundary in {}", v.start, v.end, tr.id);
            }
        }
        let mut thc = Thc {
            tr,
            sq,
            cds,
            protein,
            cds_haps: PHash::new(),
            prot_haps: PHash::new(),
            counts: PHash::new(),
            mapped,
            total_population: (cx.ploidy * cx.samples.len()) as i64,
        };
        let ploidy = cx.ploidy;
        let mut by_sample: PHash<Vec<(usize, usize)>> = PHash::new();
        for &g in gts {
            let sample = &cx.vfs[g.0].gts[g.1].0;
            by_sample.entry_or(sample, Vec::new).push(g);
        }
        let mut memo: HashMap<String, Vec<(String, Option<String>, PHash<usize>, (bool, i64, bool))>> = HashMap::new();
        let samples: Vec<String> = by_sample.keys().iter().map(|s| s.to_string()).collect();
        for sample in samples {
            let list = by_sample.get(&sample).unwrap();
            // _filter_and_sort_genotypes: mapped ones, by CDS start, last first
            let mut sorted: Vec<(usize, usize, i64, i64)> =
                list.iter().filter_map(|&(vi, gi)| mapping.get(&vi).map(|&(a, b)| (vi, gi, a, b))).collect();
            sorted.sort_by(|x, y| y.2.cmp(&x.2));
            let fp: String = sorted.iter().map(|&(vi, gi, ..)| format!("{}:{:?};", cx.vfs[vi].ident, cx.vfs[vi].gts[gi].1)).collect();
            let objs = memo.entry(fp).or_insert_with(|| thc.mutate(&sorted, ploidy, cx)).clone();
            for (cds_seq, prot, vfs, flags) in objs {
                let Some(prot) = prot else { continue };
                let hexes = [md5_hex(&cds_seq), md5_hex(&prot)];
                for (k, seq) in [cds_seq, prot].into_iter().enumerate() {
                    let is_cds = k == 0;
                    let hex = hexes[k].clone();
                    if thc.hap(&hex).is_none() {
                        let h = Hap::new(is_cds, seq, hex.clone(), flags.0, flags.1, flags.2);
                        if is_cds {
                            thc.cds_haps.insert(&hex, h);
                        } else {
                            thc.prot_haps.insert(&hex, h);
                        }
                    }
                    let h = thc.hap_mut(&hex).unwrap();
                    *h.samples.entry_or(&sample, || 0) += 1;
                    for (key, &vi) in vfs.iter() {
                        h.contributing.insert(key, vi);
                    }
                    h.other_hexes.insert(&hexes[1 - k], 1);
                    *thc.counts.entry_or(&hex, || 0) += 1;
                }
            }
        }
        thc.add_reference(cx, gts);
        Some(thc)
    }

    fn hap(&self, hex: &str) -> Option<&Hap> {
        self.cds_haps.get(hex).or_else(|| self.prot_haps.get(hex))
    }

    fn hap_mut(&mut self, hex: &str) -> Option<&mut Hap> {
        if self.cds_haps.contains_key(hex) {
            return self.cds_haps.get_mut(hex);
        }
        self.prot_haps.get_mut(hex)
    }

    /// _mutate_sequences for one sample: each haplotype's CDS, protein,
    /// contributing variants and flags (indel, length_diff, frameshift).
    #[allow(clippy::type_complexity)]
    fn mutate(&self, gts: &[(usize, usize, i64, i64)], ploidy: usize, cx: &Ctx) -> Vec<(String, Option<String>, PHash<usize>, (bool, i64, bool))> {
        let mut out = Vec::new();
        for hap in 0..ploidy {
            let mut seq: Vec<u8> = self.cds.as_bytes().to_vec();
            let (mut indel, mut length_diff, mut frameshift) = (false, 0i64, false);
            let mut vfs: PHash<usize> = PHash::new();
            for &(vi, gi, ms, me) in gts {
                let Some(Some(a)) = cx.vfs[vi].gts[gi].1.get(hap) else { continue };
                let mut allele: String = a.chars().filter(|&c| c != '-').collect();
                if !allele.bytes().all(|b| b"ACGT".contains(&b)) {
                    continue;
                }
                if self.tr.strand != 1 {
                    allele = revcomp(&allele);
                }
                let replace_len = (me - ms + 1).max(0) as usize;
                if allele.len() != replace_len {
                    indel = true;
                }
                let d = allele.len() as i64 - replace_len as i64;
                length_diff += d;
                if d % 3 != 0 {
                    frameshift = true;
                }
                let off = (ms - 1).max(0) as usize;
                if substr_bytes(&seq, off, replace_len) != allele.as_bytes() {
                    let a0 = off.min(seq.len());
                    let b0 = (off + replace_len).min(seq.len());
                    seq.splice(a0..b0, allele.bytes());
                    let key = format!("{}|{}", if allele.is_empty() { "-" } else { allele.as_str() }, cx.vfs[vi].ident);
                    vfs.insert(&key, vi);
                }
            }
            let seq = String::from_utf8_lossy(&seq).into_owned();
            let mut protein = crate::seq::translate(self.tr.codon_table, &seq);
            // s/\*.+/\*/
            if let Some(p) = protein.find('*') {
                if p + 1 < protein.len() {
                    protein.truncate(p + 1);
                }
            }
            let prot = (!protein.is_empty() && protein != "0").then_some(protein);
            out.push((seq, prot, vfs, (indel, length_diff, frameshift)));
        }
        out
    }

    /// _add_reference_haplotypes: samples with no genotypes here carry the
    /// reference, once per copy.
    fn add_reference(&mut self, cx: &Ctx, gts: &[(usize, usize)]) {
        let have: std::collections::HashSet<&str> = gts.iter().map(|&(vi, gi)| cx.vfs[vi].gts[gi].0.as_str()).collect();
        let refs: Vec<&String> = cx.samples.iter().filter(|s| !have.contains(s.as_str())).collect();
        if refs.is_empty() {
            return;
        }
        let ch = md5_hex(&self.cds);
        let ph = md5_hex(&self.protein);
        if self.hap(&ch).is_none() {
            self.cds_haps.insert(&ch, Hap::new(true, self.cds.clone(), ch.clone(), false, 0, false));
        }
        if self.hap(&ph).is_none() {
            self.prot_haps.insert(&ph, Hap::new(false, self.protein.clone(), ph.clone(), false, 0, false));
        }
        self.hap_mut(&ch).unwrap().other_hexes.insert(&ph, 1);
        self.hap_mut(&ph).unwrap().other_hexes.insert(&ch, 1);
        for s in refs {
            for hex in [&ch, &ph] {
                *self.hap_mut(hex).unwrap().samples.entry_or(s, || 0) += cx.ploidy as i64;
                *self.counts.entry_or(hex, || 0) += cx.ploidy as i64;
            }
        }
    }


    fn total_haplotype_count_f(&self) -> f64 {
        let n: i64 = self.counts.values().sum();
        if self.prot_haps.is_empty() { n as f64 } else { n as f64 / 2.0 }
    }

    /// _get_diff_to_VariationFeature_hash
    fn diff_to_vf(&self, cx: &Ctx) -> HashMap<String, usize> {
        let mut m = HashMap::new();
        for &(vi, ms, _) in &self.mapped {
            let v = &cx.vfs[vi];
            let mut r = v.alleles[0].clone();
            let flip = self.tr.strand != 1;
            if flip {
                r = revcomp(&r);
            }
            for alt in &v.alleles[1..] {
                let mut alt = alt.clone();
                if r == "-" {
                    if flip {
                        alt = revcomp(&alt);
                    }
                    m.insert(format!("{ms}ins{alt}"), vi);
                } else if alt == "-" {
                    m.insert(format!("{ms}del{r}"), vi);
                } else {
                    if flip {
                        alt = revcomp(&alt);
                    }
                    m.insert(format!("{ms}{r}>{alt}"), vi);
                }
            }
        }
        m
    }

    fn matrices(&self, runner: &Runner) -> Matrices {
        let from = |m: &HashMap<String, crate::cache::PredMatrix>| Matrices {
            sift: m.get("sift").cloned(),
            polyphen: m.get("polyphen_humvar").or_else(|| m.get("polyphen")).cloned(),
        };
        if let Some(m) = self.sq.peptide.as_deref().and_then(|p| runner.haplo_db_predictions(p)) {
            return from(&m);
        }
        match self.tr.cache.as_ref() {
            Some(c) => from(&c.predictions),
            None => Matrices { sift: None, polyphen: None },
        }
    }

    /// name, diffs and flags of a haplotype.
    fn view(&self, h: &Hap, cx: &Ctx, mats: &Matrices, d2v: &HashMap<String, usize>) -> HapView {
        let reference = if h.cds { &self.cds } else { &self.protein };
        let al = aligned(reference, h);
        let raw = raw_diffs(&al.0, &al.1);
        let mut diffs = Vec::new();
        let mut names = Vec::new();
        let mut seen_indel = false;
        let ref_len = reference.len() as i64;
        for rd in &raw {
            let f = format_diff(rd);
            let mut o = BTreeMap::new();
            o.insert("diff".to_string(), J::S(f.clone()));
            if h.cds {
                if let Some(&vi) = d2v.get(&f) {
                    o.insert("variation_feature".into(), cx.vfs[vi].name.clone().map(J::S).unwrap_or(J::Null));
                    o.insert("variation_feature_id".into(), J::Null);
                }
            } else if !seen_indel && rd.a1.len() == 1 && rd.a2.len() == 1 && rd.a2.as_bytes()[0].is_ascii_uppercase() {
                let pos = rd.p + 1;
                let aa = rd.a2.chars().next().unwrap();
                if pos <= ref_len {
                    for (tool, m) in [("sift", &mats.sift), ("polyphen", &mats.polyphen)] {
                        if let Some((pred, score)) = m.as_ref().and_then(|m| m.get(pos, aa)) {
                            o.insert(format!("{tool}_score"), J::N(fmt_g15(score)));
                            o.insert(format!("{tool}_prediction"), J::S(pred));
                        }
                    }
                }
            } else if f.contains("ins") || f.contains("del") {
                seen_indel = true;
            }
            names.push(f);
            diffs.push(J::O(o));
        }
        let ref_name = if h.cds {
            self.tr.id.clone()
        } else {
            self.tr.cache.as_ref().and_then(|c| c.protein.clone().or_else(|| c.tl_stable_id.clone())).or_else(|| self.tr.coding.as_ref().and_then(|c| c.protein_id.clone())).filter(|p| !p.is_empty()).unwrap_or_else(|| format!("{}.p", self.tr.id))
        };
        let name = format!("{ref_name}:{}", if names.is_empty() { "REF".to_string() } else { names.join(",") });
        let mut flags = Vec::new();
        if h.cds {
            let m3 = h.length_diff % 3 != 0;
            if h.frameshift && m3 {
                flags.push("frameshift".to_string());
            }
            if h.frameshift && !m3 {
                flags.push("resolved_frameshift".to_string());
            }
        } else {
            let del = diffs.iter().any(|d| {
                let J::O(o) = d else { return false };
                matches!(o.get("sift_prediction"), Some(J::S(s)) if s == "deleterious")
                    || matches!(o.get("polyphen_prediction"), Some(J::S(s)) if s == "probably damaging")
            });
            if del {
                flags.push("deleterious_sift_or_polyphen".to_string());
            }
            if names.iter().any(|n| n.contains('*')) {
                flags.push("stop_change".to_string());
            }
        }
        if h.has_indel {
            flags.push("indel".to_string());
        }
        HapView { name, diffs, diff_names: names, aligned: al, flags }
    }

    /// TranscriptHaplotype::get_all_VariationFeatures: the contributing
    /// variants by position (descending on the reverse strand); for a
    /// protein haplotype only those whose allele changes the peptide.
    fn haplotype_vfs(&self, h: &Hap, cx: &Ctx) -> Vec<usize> {
        let mut v: Vec<(usize, i64)> = Vec::new();
        for (key, &vi) in h.contributing.iter() {
            if !h.cds && !self.affects_peptide(key, vi, cx) {
                continue;
            }
            v.push((vi, cx.vfs[vi].start));
        }
        if self.tr.strand > 0 {
            v.sort_by_key(|x| x.1);
        } else {
            v.sort_by(|a, b| b.1.cmp(&a.1));
        }
        v.into_iter().map(|x| x.0).collect()
    }

    /// The alternate TranscriptVariationAllele of this allele affects the
    /// peptide (a stop, missense, frameshift, inframe or initiator
    /// consequence).
    fn affects_peptide(&self, key: &str, vi: usize, cx: &Ctx) -> bool {
        let allele = key.split('|').next().unwrap_or("");
        let allele = if allele.is_empty() { "-" } else { allele };
        if !self.mapped.iter().any(|m| m.0 == vi) {
            return false;
        }
        let v = &cx.vfs[vi];
        let so = crate::vcf::so_variation_class(&v.allele_string()).to_string();
        let class = crate::vcf::var_class_display(&so);
        for alt in &v.alleles[1..] {
            let fs = if self.tr.strand == 1 { alt.clone() } else { revcomp(alt) };
            let fs = if fs.is_empty() { "-".to_string() } else { fs };
            if fs != allele {
                continue;
            }
            let r = effects::annotate(&self.tr, &self.sq, v.start, v.end, &v.alleles[0], alt, class, None, &Options::default());
            if r.consequences.iter().any(|c| {
                let t = c.term();
                t.contains("stop") || t.contains("missense") || t.contains("frameshift") || t.contains("inframe") || t.contains("initiator")
            }) {
                return true;
            }
        }
        false
    }

    /// The JSON record (TranscriptHaplotypeContainer::TO_JSON).
    fn to_json(&self, cx: &Ctx, runner: &Runner, dont: &[String]) -> J {
        let mats = self.matrices(runner);
        let d2v = self.diff_to_vf(cx);
        let total = self.total_haplotype_count_f();
        let mut o = BTreeMap::new();
        o.insert("transcript_id".into(), J::S(self.tr.id.clone()));
        let mut pops = BTreeMap::new();
        pops.insert("_all".to_string(), J::N(self.total_population.to_string()));
        let have_haps = !self.cds_haps.is_empty() || !self.prot_haps.is_empty();
        if have_haps {
            o.insert("total_haplotype_count".into(), num(total));
            o.insert("total_population_counts".into(), J::O(pops));
        }
        for (key, haps) in [("cds_haplotypes", &self.cds_haps), ("protein_haplotypes", &self.prot_haps)] {
            let mut list: Vec<&Hap> = haps.values().collect();
            list.sort_by(|a, b| self.count(b).cmp(&self.count(a)).then(a.hex.cmp(&b.hex)));
            let arr = list.into_iter().map(|h| self.hap_json(h, cx, &mats, &d2v, total, dont)).collect();
            o.insert(key.into(), J::A(arr));
        }
        for k in dont {
            o.remove(k);
        }
        J::O(o)
    }

    fn count(&self, h: &Hap) -> i64 {
        self.counts.get(&h.hex).copied().unwrap_or(0)
    }

    fn hap_json(&self, h: &Hap, cx: &Ctx, mats: &Matrices, d2v: &HashMap<String, usize>, total: f64, dont: &[String]) -> J {
        let v = self.view(h, cx, mats, d2v);
        let count = self.count(h);
        let mut o = BTreeMap::new();
        o.insert("type".to_string(), J::S(if h.cds { "cds" } else { "protein" }.into()));
        o.insert("seq".into(), J::S(h.seq.clone()));
        o.insert("has_indel".into(), J::N(if h.has_indel { "1" } else { "0" }.into()));
        o.insert("hex".into(), J::S(h.hex.clone()));
        o.insert("other_hexes".into(), J::O(h.other_hexes.iter().map(|(k, v)| (k.to_string(), J::N(v.to_string()))).collect()));
        o.insert("samples".into(), J::O(h.samples.iter().map(|(k, v)| (k.to_string(), J::N(v.to_string()))).collect()));
        o.insert("name".into(), J::S(v.name.clone()));
        o.insert("count".into(), J::N(count.to_string()));
        o.insert("frequency".into(), num(count as f64 / total));
        o.insert("diffs".into(), J::A(v.diffs.clone()));
        let pc: i64 = h.samples.values().sum();
        let mut pcs = BTreeMap::new();
        pcs.insert("_all".to_string(), J::N(pc.to_string()));
        o.insert("population_counts".into(), J::O(pcs));
        let mut pfs = BTreeMap::new();
        pfs.insert("_all".to_string(), num(pc as f64 / self.total_population as f64));
        o.insert("population_frequencies".into(), J::O(pfs));
        o.insert("aligned_sequences".into(), J::A(vec![J::S(v.aligned.0.clone()), J::S(v.aligned.1.clone())]));
        if !h.cds {
            o.insert("flags".into(), J::A(v.flags.iter().cloned().map(J::S).collect()));
        }
        let names = self.haplotype_vfs(h, cx).into_iter().map(|vi| cx.vfs[vi].name.clone().map(J::S).unwrap_or(J::Null)).collect();
        o.insert("contributing_variants".into(), J::A(names));
        for k in dont {
            o.remove(k);
        }
        J::O(o)
    }
}

/// A Perl number: integers as integers, others as %.15g.
fn num(f: f64) -> J {
    J::N(fmt_g15(f))
}

/// Runner::haplotype_frequencies: rows of observed frequencies by
/// protein haplotype hex.
fn read_frequencies(file: &str) -> Result<HashMap<String, Vec<PHash<String>>>, String> {
    let mut out: HashMap<String, Vec<PHash<String>>> = HashMap::new();
    let r = open_input(file).map_err(|_| format!("ERROR: {}", std::io::Error::from(std::io::ErrorKind::NotFound)))?;
    let mut headers: Vec<String> = Vec::new();
    for l in r.lines() {
        let l = l.map_err(|e| e.to_string())?;
        if l.starts_with('#') {
            let h = l.trim_start_matches('#').trim_start();
            headers = h.split_whitespace().map(String::from).collect();
            if !headers.iter().any(|h| h == "hex") {
                return Err(format!("ERROR: No hex header found in haplotype frequency file {file}\n"));
            }
            continue;
        }
        let data: Vec<&str> = l.split_whitespace().collect();
        if data.is_empty() {
            continue;
        }
        if headers.is_empty() {
            let is_hex = data[0].len() == 32 && data[0].bytes().all(|b| b.is_ascii_hexdigit());
            if !is_hex {
                return Err(format!("ERROR: Cannot parse haplotype frequency file {file}, first column should be an md5sum\n"));
            }
            headers.push("hex".into());
            let (mut f, mut u) = (1, 1);
            for d in &data[1..] {
                let is_freq = crate::json::looks_like_number(d) && d.parse::<f64>().is_ok_and(|x| (0.0..=1.0).contains(&x));
                if is_freq {
                    headers.push(format!("freq{f}"));
                    f += 1;
                } else {
                    headers.push(format!("unknown{u}"));
                    u += 1;
                }
            }
            if f == 1 {
                return Err(format!("ERROR: Could not find any data that looks like frequencies in haplotype frequency file {file}\n"));
            }
        }
        if data.len() != headers.len() {
            return Err(format!("ERROR: Number of columns ({}) does not match headers ({})\n", data.len(), headers.len()));
        }
        let mut row: PHash<String> = PHash::new();
        for (h, d) in headers.iter().zip(&data) {
            row.insert(h, d.to_string());
        }
        let hex = row.remove("hex").unwrap_or_default();
        out.entry(hex).or_default().push(row);
    }
    Ok(out)
}

/// The FREQS column of a text line.
fn freqs_for(rows: &[PHash<String>], tr_id: &str) -> String {
    let row: Option<&PHash<String>> = if rows.len() > 1 {
        if rows[0].contains_key("transcript") {
            rows.iter().find(|r| r.get("transcript").is_some_and(|t| t == tr_id))
        } else {
            None
        }
    } else {
        rows.first()
    };
    let Some(row) = row else { return String::new() };
    row.iter().filter(|(k, _)| *k != "transcript").map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(",")
}

/// Output, opened at the first record (BaseRunner::get_output_file_handle).
struct Out {
    path: String,
    force: bool,
    w: Option<Box<dyn Write>>,
    lines: usize,
}

impl Out {
    fn get(&mut self) -> Result<&mut Box<dyn Write>, String> {
        if self.w.is_none() {
            let w: Box<dyn Write> = if self.path.eq_ignore_ascii_case("stdout") {
                Box::new(std::io::BufWriter::new(std::io::stdout()))
            } else {
                if std::path::Path::new(&self.path).exists() && !self.force {
                    return Err(format!(
                        "ERROR: Output file {} already exists. Specify a different output file with --output_file or overwrite existing file with --force_overwrite\n",
                        self.path
                    ));
                }
                Box::new(std::io::BufWriter::new(std::fs::File::create(&self.path).map_err(|_| format!("ERROR: Could not write to output file {}\n", self.path))?))
            };
            self.w = Some(w);
        }
        Ok(self.w.as_mut().unwrap())
    }
}

fn perl_warning(msg: &str) {
    eprintln!(
        "\n-------------------- WARNING ----------------------\nMSG: {msg}\nDate (localtime)    = {}\nEnsembl API version = 115\n---------------------------------------------------",
        crate::runner::localtime_string()
    );
}

pub fn cli(args: &[String]) -> Result<(), String> {
    let mut raw = crate::config::getopt(&pass_through(args), SPEC).map_err(|e| format!("{e}\nERROR: Failed to parse command-line flags\n"))?;
    if args.is_empty() || raw.contains_key("help") {
        print!("{USAGE}");
        return Ok(());
    }
    let json = raw.contains_key("json");
    let freq_file = match raw.remove("haplotype_frequencies") {
        Some(PVal::S(s)) => Some(s),
        _ => None,
    };
    if let Some(PVal::S(tf)) = raw.get("transcript_filter").cloned() {
        raw.insert("transcript_filter".into(), PVal::L(vec![tf]));
    }
    raw.entry("output_file".into()).or_insert(PVal::S("haplo_output.txt".into()));
    // nothing but the transcripts is wanted from the annotation sources
    raw.insert("no_stats".into(), PVal::S("1".into()));
    raw.insert("no_check_variants_order".into(), PVal::S("1".into()));
    let input = match raw.get("input_file") {
        Some(PVal::S(s)) => s.clone(),
        _ => "STDIN".to_string(),
    };
    let out_path = match raw.get("output_file") {
        Some(PVal::S(s)) => s.clone(),
        _ => "haplo_output.txt".into(),
    };
    let force = raw.contains_key("force_overwrite");
    let cfg = Config::from_raw(raw)?;
    let dont: Vec<String> = cfg.list("dont_export");
    let mut runner = Runner::new(cfg)?;
    // a cache's own haplotype_frequencies.txt.gz wins
    let mut freq_file = freq_file;
    if let Some(d) = runner.haplo_cache_dir() {
        let f = d.join("haplotype_frequencies.txt.gz");
        if f.exists() {
            freq_file = Some(f.to_string_lossy().into_owned());
        }
    }
    let freqs = match &freq_file {
        Some(f) => read_frequencies(f)?,
        None => HashMap::new(),
    };
    let ploidy = runner.haplo_ploidy();
    let tree_items = runner.haplo_tree()?;
    let gxf = runner.haplo_gxf_orders()?;
    let tree = Tree::new(tree_items);
    let mut vcf = VcfIn::open(&input)?;
    let samples = vcf.samples.clone();
    let mut out = Out { path: out_path, force, w: None, lines: 0 };
    let mut pre: Option<HVf> = None;
    let mut warned_chr: Vec<String> = Vec::new();
    let mut read = |vcf: &mut VcfIn, runner: &Runner| -> Result<Option<HVf>, String> {
        let v = vcf.next()?;
        if let Some(v) = &v {
            if !runner.haplo_have_chr(&v.chr) {
                let msg = format!("WARNING: Chromosome {} not found in annotation sources on line {}", v.chr, vcf.line_number);
                if !warned_chr.contains(&msg) {
                    eprintln!("{msg}");
                    warned_chr.push(msg);
                }
            }
        }
        Ok(v)
    };
    loop {
        // Haplo::InputBuffer::next
        let mut max = 0;
        let mut first: Option<HVf> = None;
        while max == 0 {
            let v = match pre.take() {
                Some(v) => Some(v),
                None => read(&mut vcf, &runner)?,
            };
            let Some(v) = v else { break };
            let src = runner.haplo_source_chr(&v.chr);
            max = tree.max_from(&src, v.start, v.end);
            first = Some(v);
        }
        if max == 0 {
            break;
        }
        let first = first.unwrap();
        let chr = first.chr.clone();
        let mut buffer = vec![first];
        loop {
            let Some(v) = read(&mut vcf, &runner)? else { break };
            if v.start <= max && v.chr == chr {
                buffer.push(v);
            } else {
                pre = Some(v);
                break;
            }
        }
        let coords: Vec<(i64, i64)> = buffer.iter().map(|v| (v.start, v.end)).collect();
        let features = runner.haplo_features(&chr, &coords, gxf.as_deref())?;
        let cx = Ctx { vfs: &buffer, samples: &samples, ploidy };
        let mut thcs = Vec::new();
        for (tr, sq) in features {
            if tr.biotype != "protein_coding" {
                continue;
            }
            // the buffer's variants overlapping each exon, exon by exon
            let mut gts: Vec<(usize, usize)> = Vec::new();
            let mut any = false;
            let mut exons: Vec<(i64, i64)> = tr.exons.iter().map(|e| (e.start, e.end)).collect();
            exons.sort();
            for (es, ee) in exons {
                for (vi, v) in buffer.iter().enumerate() {
                    if v.start <= ee && v.end >= es {
                        any = true;
                        for gi in 0..v.gts.len() {
                            gts.push((vi, gi));
                        }
                    }
                }
            }
            if !any || gts.is_empty() {
                continue;
            }
            if let Some(t) = Thc::new(tr, sq, &gts, &cx) {
                thcs.push(t);
            }
        }
        for thc in &thcs {
            if json {
                let j = thc.to_json(&cx, &runner, &dont);
                let w = out.get()?;
                writeln!(w, "{}", j.to_string()).map_err(|e| e.to_string())?;
                out.lines += 1;
                continue;
            }
            let mats = thc.matrices(&runner);
            let d2v = thc.diff_to_vf(&cx);
            let mut list: Vec<(&Hap, HapView)> = Vec::new();
            for h in thc.cds_haps.values() {
                let v = thc.view(h, &cx, &mats, &d2v);
                if !v.diff_names.is_empty() {
                    list.push((h, v));
                }
            }
            list.sort_by(|a, b| thc.count(b.0).cmp(&thc.count(a.0)).then(a.1.name.cmp(&b.1.name)));
            // several CDS haplotypes can share one protein haplotype
            let mut pviews: HashMap<String, HapView> = HashMap::new();
            for (h, v) in list {
                let ph_hex = h.other_hexes.keys().first().map(|s| s.to_string()).unwrap_or_default();
                let Some(ph) = thc.prot_haps.get(&ph_hex) else { continue };
                let pv = pviews.entry(ph_hex.clone()).or_insert_with(|| thc.view(ph, &cx, &mats, &d2v));
                let fr = freqs.get(&ph.hex).map(|rows| freqs_for(rows, &thc.tr.id)).unwrap_or_default();
                let vfs: Vec<String> = thc.haplotype_vfs(h, &cx).into_iter().map(|vi| buffer[vi].name.clone().unwrap_or_default()).collect();
                let mut sc: Vec<(&str, &i64)> = h.samples.iter().collect();
                sc.sort_by(|a, b| a.0.cmp(b.0));
                let sc: Vec<String> = sc.into_iter().map(|(s, c)| format!("{s}:{c}")).collect();
                let line = [
                    thc.tr.id.clone(),
                    v.name.clone(),
                    v.flags.join(","),
                    pv.name.clone(),
                    pv.flags.join(","),
                    fr,
                    vfs.join(","),
                    sc.join(","),
                ]
                .join("\t");
                let w = out.get()?;
                writeln!(w, "{line}").map_err(|e| e.to_string())?;
                out.lines += 1;
            }
        }
    }
    if out.lines == 0 {
        perl_warning("Haplosaurus can't find transcripts overlapping your variant(s). The output is empty.");
    }
    if let Some(w) = out.w.as_mut() {
        w.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn align_and_diff() {
        let (a, b) = align_seqs(b"ACGTACGT", b"ACGACGT");
        assert_eq!(a.len(), b.len());
        let d = raw_diffs(&a, &b);
        assert_eq!(d.len(), 1);
        assert!(format_diff(&d[0]).contains("del"));
        let d = raw_diffs("MAVK*", "MAIK*");
        assert_eq!(format_diff(&d[0]), "3V>I");
        let d = raw_diffs("MAVKL", "MA*--");
        assert_eq!(d.iter().map(format_diff).collect::<Vec<_>>(), vec!["3V>*", "4delKL"]);
    }

    #[test]
    fn tree_max() {
        let t = Tree::new(vec![("1".into(), 100, 200), ("1".into(), 150, 300), ("1".into(), 400, 500)]);
        assert_eq!(t.max_from("1", 120, 120), 300);
        assert_eq!(t.max_from("1", 350, 350), 0);
        assert_eq!(t.max_from("1", 301, 301), 301);
        assert!(is_all_ref("0|0"));
        assert!(!is_all_ref("0|1"));
    }
}
