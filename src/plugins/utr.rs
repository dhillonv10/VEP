//! UTRAnnotator: 5' UTR variants that create or disrupt upstream ORFs
//! (uAUG gained or lost, uORF stop gained or lost, uORF frameshift).

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use crate::perl::num;
use std::collections::{HashMap, HashSet};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("UTRAnnotator", utr)]
}

struct Utr {
    evidence: Option<HashSet<String>>,
    max_overlap: String,
    json: bool,
}

fn utr(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    use std::io::Write;
    let mut so = std::io::stdout();
    if cfg.s("fasta").unwrap_or("").is_empty() {
        let _ = write!(so, "\nWarning: no FASTA file specified (--fasta). VEP running will take a long time.");
    }
    let h = super::params_to_hash(&params)?;
    let mut evidence = None;
    match h.get("file").filter(|f| std::path::Path::new(f).exists()) {
        Some(f) => {
            let text = std::fs::read(f).map_err(|e| crate::perl::errno_text(&e))?;
            let text = String::from_utf8_lossy(&text).into_owned();
            let mut ev = HashSet::new();
            for line in text.split_inclusive('\n') {
                let line = line.strip_suffix('\n').unwrap_or(line);
                let c = crate::perl::split_drop_trailing(line, '\t');
                let (chr, pos) = (c.first().copied(), c.get(1).copied());
                if chr == Some("chr") && pos == Some("pos") {
                    continue;
                }
                let chr = chr.unwrap_or("");
                // /^(chr*)/
                if !chr.starts_with("ch") {
                    return Err(format!("{chr} does not exist; Check your reference file."));
                }
                let pos = pos.unwrap_or("");
                if !crate::perl::looks_like_number(pos) {
                    return Err(format!("Position {pos} is not a number; Check your reference file."));
                }
                ev.insert(format!("{chr}:{pos}"));
            }
            evidence = Some(ev);
        }
        None => {
            let _ = write!(
                so,
                "Warning: small ORF file not found. For human, you could use the curated list of uORFs found in the repository (https://github.com/Ensembl/UTRannotator):\n'uORF_starts_ends_GRCh37_PUBLIC.txt' for GRCh37 or 'uORF_starts_ends_GRCh38_PUBLIC.txt' for GRCh38.\n"
            );
        }
    }
    let _ = so.flush();
    let max_overlap = h.get("max_overlap").cloned().unwrap_or_else(|| "100".into());
    let json = cfg.s("output_format") == Some("json") || cfg.on("rest");
    Ok(Box::new(Utr { evidence, max_overlap, json }))
}

/// Perl array element: negative indexes count from the end
fn at(s: &[u8], i: i64) -> Option<u8> {
    let n = s.len() as i64;
    let j = if i < 0 { i + n } else { i };
    if j < 0 || j >= n {
        None
    } else {
        Some(s[j as usize])
    }
}

fn atg_pos(s: &[u8]) -> Vec<i64> {
    s.windows(3).enumerate().filter(|(_, w)| *w == b"ATG").map(|(i, _)| i as i64).collect()
}

fn is_stop(w: &[u8]) -> bool {
    w == b"TAA" || w == b"TAG" || w == b"TGA"
}

/// existing_uORF: each ATG with an in-frame stop downstream -> the first
/// such stop
fn existing_uorf(s: &[u8]) -> HashMap<i64, i64> {
    let mut next: [Option<i64>; 3] = [None; 3];
    let mut first = vec![None; s.len()];
    for i in (0..s.len()).rev() {
        if i + 3 <= s.len() && is_stop(&s[i..i + 3]) {
            next[i % 3] = Some(i as i64);
        }
        first[i] = next[i % 3];
    }
    atg_pos(s).into_iter().filter_map(|a| first[a as usize].map(|st| (a, st))).collect()
}

fn kozak(seq: &[u8], p: i64, strength: &mut String) -> (String, String) {
    let k = if p - 3 >= 0 && at(seq, p + 3).is_some() {
        let c = |i: i64| at(seq, i).map(|b| (b as char).to_string()).unwrap_or_default();
        format!("{}{}{}ATG{}", c(p - 3), c(p - 2), c(p - 1), c(p + 3))
    } else {
        "-".to_string()
    };
    if !k.contains('-') {
        let b = k.as_bytes();
        let ag = matches!(b.first(), Some(b'A') | Some(b'G'));
        let g6 = b.get(6) == Some(&b'G');
        *strength = if ag && g6 { "3" } else if ag || g6 { "2" } else { "1" }.into();
    }
    let s = match strength.as_str() {
        "1" => "Weak".to_string(),
        "2" => "Moderate".to_string(),
        "3" => "Strong".to_string(),
        x => x.to_string(),
    };
    (k, s)
}

type Effect = Vec<(&'static str, String)>;

struct Ctx<'a> {
    seq: &'a [u8],
    mutated: &'a [u8],
    cds: &'a [u8],
    mut_pos: i64,
    end_pos: i64,
    lr: i64,
    la: i64,
    ref_uorf: &'a HashMap<i64, i64>,
    mut_uorf: &'a HashMap<i64, i64>,
    starts: &'a [i64],
    /// UTR index -> genomic position
    chr_pos: &'a dyn Fn(i64) -> Option<i64>,
    chr: &'a str,
    evidence: Option<&'a HashSet<String>>,
}

fn cat(a: &[u8], b: &[u8]) -> Vec<u8> {
    let mut v = a.to_vec();
    v.extend_from_slice(b);
    v
}

impl Ctx<'_> {
    fn evidence(&self, start: i64) -> String {
        let Some(ev) = self.evidence else { return "NA".into() };
        let p = (self.chr_pos)(start).map(|p| p.to_string()).unwrap_or_default();
        let q = if self.chr.to_lowercase().contains("chr") { format!("{}:{p}", self.chr) } else { format!("chr{}:{p}", self.chr) };
        if ev.contains(&q) { "True" } else { "False" }.into()
    }

    fn check_point(&self, start: i64) -> i64 {
        match self.ref_uorf.get(&start) {
            Some(s) => s - 1,
            None => self.seq.len() as i64 - 1,
        }
    }

    fn ref_type(&self, start: i64, ulen: i64, uorf: &HashMap<i64, i64>) -> &'static str {
        if uorf.contains_key(&start) {
            "uORF"
        } else if (ulen - start).rem_euclid(3) != 0 {
            "OutOfFrame_oORF"
        } else {
            "InFrame_oORF"
        }
    }

    fn uaug_gained(&self) -> (Option<String>, Vec<Effect>) {
        // the slice length follows the reference allele (alt_coding is set
        // from ref_coding)
        let lo = self.mut_pos - 2;
        let hi = self.mut_pos + self.lr + 1;
        let joined: Vec<u8> = (lo..=hi).filter_map(|i| at(self.mutated, i)).collect();
        let Some(&first) = atg_pos(&joined).first() else { return (Some(String::new()), vec![]) };
        let pa = lo + first;
        let mlen = self.mutated.len() as i64;
        let mut strength = String::new();
        let (k, ks) = kozak(self.mutated, pa, &mut strength);
        let ty = if self.mut_uorf.contains_key(&pa) {
            "uORF"
        } else if (mlen - pa).rem_euclid(3) != 0 {
            "OutOfFrame_oORF"
        } else {
            "inFrame_oORF"
        };
        let ov = existing_uorf(&cat(self.mutated, self.cds));
        let dstop = ov.get(&pa).map(|s| (s - pa).to_string()).unwrap_or_else(|| "NA".into());
        let e = vec![
            ("KozakContext", k),
            ("KozakStrength", ks),
            ("DistanceToCDS", (mlen - pa).to_string()),
            ("type", ty.to_string()),
            ("DistanceToStop", dstop),
            ("CapDistanceToStart", pa.to_string()),
        ];
        (Some("5_prime_UTR_premature_start_codon_gain_variant".into()), vec![e])
    }

    fn ustop_gained(&self) -> (Option<String>, Vec<Effect>) {
        if self.lr != self.la {
            return (None, vec![]);
        }
        let ulen = self.seq.len() as i64;
        let mlen = self.mutated.len() as i64;
        let mut flag = Some("0".to_string());
        let mut out = vec![];
        let mut strength = String::new();
        for &st in self.starts {
            let cp = self.check_point(st);
            if self.mut_pos < st + 3 || self.end_pos > cp {
                continue;
            }
            let Some(&ms) = self.mut_uorf.get(&st) else { continue };
            if ms < cp {
                let (k, ks) = kozak(self.seq, st, &mut strength);
                out.push(vec![
                    ("ref_type", self.ref_type(st, ulen, self.ref_uorf).to_string()),
                    ("ref_StartDistanceToCDS", (ulen - st).to_string()),
                    ("newSTOPDistanceToCDS", (mlen - ms).to_string()),
                    ("KozakContext", k),
                    ("KozakStrength", ks),
                    ("Evidence", self.evidence(st)),
                ]);
                flag = Some("5_prime_UTR_uORF_stop_codon_gain_variant".into());
            }
        }
        (flag, out)
    }

    fn ustop_lost(&self) -> (Option<String>, Vec<Effect>) {
        let mlen = self.mutated.len() as i64;
        let mut starts: Vec<i64> = self.ref_uorf.keys().copied().collect();
        starts.sort_unstable();
        let mut flag = Some(String::new());
        let mut out = vec![];
        let mut strength = String::new();
        for st in starts {
            let sp = self.ref_uorf[&st];
            if self.mut_pos - sp > 2 || self.mut_pos + self.lr - 1 < sp {
                continue;
            }
            if self.la != 0 {
                let codon: Vec<u8> = (sp..sp + 3).filter_map(|i| at(self.mutated, i)).collect();
                if is_stop(&codon) {
                    continue;
                }
            }
            let (k, ks) = kozak(self.seq, st, &mut strength);
            let (alt, ad) = match self.mut_uorf.get(&st) {
                Some(m) => ("True", (mlen - m).to_string()),
                None => ("False", "NA".to_string()),
            };
            let frame = if (mlen - st).rem_euclid(3) != 0 { "outOfFrame" } else { "inFrame" };
            out.push(vec![
                ("AltStop", alt.to_string()),
                ("AltStopDistanceToCDS", ad),
                ("FrameWithCDS", frame.to_string()),
                ("KozakContext", k),
                ("KozakStrength", ks),
                ("Evidence", self.evidence(st)),
            ]);
            flag = Some("5_prime_UTR_uORF_stop_codon_loss_variant".into());
        }
        (flag, out)
    }

    fn uaug_lost(&self) -> (Option<String>, Vec<Effect>) {
        let ulen = self.seq.len() as i64;
        let mut flag = Some(String::new());
        let mut out = vec![];
        let mut strength = String::new();
        let mut ov: Option<HashMap<i64, i64>> = None;
        for &st in self.starts {
            if self.mut_pos - st > 2 {
                continue;
            }
            if self.lr != 0 && self.mut_pos + self.lr - 1 < st {
                continue;
            }
            if self.mut_pos < st {
                continue;
            }
            if self.la != 0 {
                let codon: Vec<u8> = (st..st + 3).filter_map(|i| at(self.mutated, i)).collect();
                if codon == b"ATG" {
                    continue;
                }
            }
            let (k, ks) = kozak(self.seq, st, &mut strength);
            let ov = ov.get_or_insert_with(|| existing_uorf(&cat(self.seq, self.cds)));
            let dstop = ov.get(&st).map(|s| (s - st).to_string()).unwrap_or_else(|| "NA".into());
            out.push(vec![
                ("type", self.ref_type(st, ulen, self.ref_uorf).to_string()),
                ("CapDistanceToStart", st.to_string()),
                ("DistanceToCDS", (ulen - st).to_string()),
                ("DistanceToStop", dstop),
                ("KozakContext", k),
                ("KozakStrength", ks),
                ("Evidence", self.evidence(st)),
            ]);
            flag = Some("5_prime_UTR_premature_start_codon_loss_variant".into());
        }
        (flag, out)
    }

    fn uframeshift(&self) -> (Option<String>, Vec<Effect>) {
        if self.lr == self.la {
            return (None, vec![]);
        }
        let ulen = self.seq.len() as i64;
        let mlen = self.mutated.len() as i64;
        let mut flag = Some(String::new());
        let mut out = vec![];
        let mut strength = String::new();
        let (mut ref_ov, mut alt_ov): (Option<HashMap<i64, i64>>, Option<HashMap<i64, i64>>) = (None, None);
        for &st in self.starts {
            let cp = self.check_point(st);
            if !(self.mut_pos >= st + 3 && self.end_pos <= cp) || (self.lr - self.la).abs() % 3 == 0 {
                continue;
            }
            let (k, ks) = kozak(self.seq, st, &mut strength);
            let r = ref_ov.get_or_insert_with(|| existing_uorf(&cat(self.seq, self.cds)));
            let rl = r.get(&st).map(|s| (s - st + 3).to_string()).unwrap_or_else(|| "NA".into());
            let a = alt_ov.get_or_insert_with(|| existing_uorf(&cat(self.mutated, self.cds)));
            let al = a.get(&st).map(|s| (s - st + 3).to_string()).unwrap_or_else(|| "NA".into());
            out.push(vec![
                ("ref_type", self.ref_type(st, ulen, self.ref_uorf).to_string()),
                ("ref_type_length", rl),
                ("ref_StartDistanceToCDS", (ulen - st).to_string()),
                ("alt_type", self.ref_type(st, mlen, self.mut_uorf).to_string()),
                ("alt_type_length", al),
                ("KozakContext", k),
                ("KozakStrength", ks),
                ("Evidence", self.evidence(st)),
            ]);
            flag = Some("5_prime_UTR_uORF_frameshift_variant".into());
        }
        (flag, out)
    }
}

/// count_number_ATG
fn count_atg(s: &[u8]) -> (usize, usize, usize) {
    let uorf = existing_uorf(s);
    let len = s.len() as i64;
    let (mut stop, mut oof, mut inf) = (0, 0, 0);
    for a in atg_pos(s) {
        if uorf.contains_key(&a) {
            stop += 1;
        } else if (len - a) % 3 != 0 {
            oof += 1;
        } else {
            inf += 1;
        }
    }
    (stop, oof, inf)
}

/// Perl substr($s, $off, $len) for in-range offsets
fn substr(s: &str, off: i64, len: i64) -> String {
    let n = s.len() as i64;
    if off > n || off < 0 {
        return String::new();
    }
    let end = if len < 0 { (n + len).max(off) } else { (off + len).min(n) };
    s.get(off as usize..end as usize).unwrap_or("").to_string()
}

impl Plugin for Utr {
    fn name(&self) -> &str {
        "UTRAnnotator"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("5UTR_consequence".into(), "Variant consequence from UTRAnnotator".into()),
            ("5UTR_annotation".into(), "Variant annotation from UTRAnnotator".into()),
            ("Existing_uORFs".into(), "The number of existing uORFs with a stop codon within the 5 prime UTR".into()),
            ("Existing_OutOfFrame_oORFs".into(), "The number of existing out-of-frame overlapping ORFs (OutOfFrame oORF) at the 5 prime UTR".into()),
            ("Existing_InFrame_oORFs".into(), "The number of existing inFrame overlapping ORFs (inFrame oORF) at the 5 prime UTR".into()),
        ]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Transcript"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["VariationFeature", "StructuralVariationFeature"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("5_prime_UTR_variant") {
            return Out::none();
        }
        let Some((c, ti)) = p.tr else { return Out::none() };
        let t = &c.index.transcripts[ti];
        let vf = p.vf;
        let (pos, pos_end) = p.vf_coords();
        let chr = vf.chr.as_str();
        let reference = vf.allele_string.split('/').next().unwrap_or("").to_string();
        let alt = if vf.is_sv() { String::new() } else { p.a.allele.clone() };
        let strand = t.strand;
        let Some(cd) = &t.coding else { return Out::none() };
        let sq = c.tr_seqs(ti);
        let spliced = &sq.spliced;
        let (cs, ce) = (cd.cdna_coding_start, cd.cdna_coding_end);
        // Transcript::translateable_seq, from the spliced sequence
        let cds = if cs == 0 || ce == 0 {
            String::new()
        } else {
            let m = substr(spliced, cs - 1, ce - cs + 1);
            if cd.start_exon_phase > 0 {
                "N".repeat(cd.start_exon_phase as usize) + &m
            } else {
                m
            }
        };
        // Transcript::five_prime_utr
        let five: Option<String> = if cs == 0 {
            None
        } else {
            let s = substr(spliced, 0, cs - 1);
            crate::perl::truthy(Some(&s)).then_some(s)
        };
        // get_all_five_prime_UTRs, filtered by the overlap
        let mut starts = vec![];
        let mut ends = vec![];
        if cs > 1 {
            for e in &t.exons {
                let (a, b) = (e.cdna_start.max(1), e.cdna_end.min(cs - 1));
                if a > b {
                    continue;
                }
                let (gs, ge) = if strand == 1 {
                    (e.start + (a - e.cdna_start), e.start + (b - e.cdna_start))
                } else {
                    (e.end - (b - e.cdna_start), e.end - (a - e.cdna_start))
                };
                let len = ge - gs + 1;
                let ov = 100.0 * (ge.min(pos_end) - gs.max(pos)) as f64 / len as f64;
                if ov >= num(&self.max_overlap) {
                    continue;
                }
                starts.push(gs);
                ends.push(ge);
            }
        }
        if starts.is_empty() {
            return Out::none();
        }
        starts.sort_unstable();
        ends.sort_unstable();
        // UTR index <-> genomic position
        let mut order: Vec<(i64, i64)> = Vec::new();
        let n = starts.len();
        if strand == 1 {
            for m in 0..n {
                order.push((starts[m], ends[m]));
            }
        } else if strand == -1 {
            for m in (0..n).rev() {
                order.push((starts[m], ends[m]));
            }
        }
        let g2u = |g: i64| -> Option<i64> {
            let mut base = 0;
            for &(s, e) in &order {
                if e >= s && g >= s && g <= e {
                    return Some(base + if strand == 1 { g - s } else { e - g });
                }
                base += (e - s + 1).max(0);
            }
            None
        };
        let u2g = |u: i64| -> Option<i64> {
            if u < 0 {
                return None;
            }
            let mut base = 0;
            for &(s, e) in &order {
                let l = (e - s + 1).max(0);
                if u < base + l {
                    return Some(if strand == 1 { s + (u - base) } else { e - (u - base) });
                }
                base += l;
            }
            None
        };
        let ref_coding = if reference == "-" { String::new() } else { reference.clone() };
        let mut alt_coding = if alt == "-" { String::new() } else { alt.clone() };
        if strand < 0 {
            alt_coding = crate::seq::revcomp(&alt_coding);
        }
        let lr = ref_coding.len() as i64;
        let la = alt_coding.len() as i64;
        let (mp, ep) = if strand == 1 {
            let s = g2u(pos);
            (s, if lr > 0 { g2u(pos + lr - 1) } else { s })
        } else {
            let s = g2u(pos + lr - 1);
            (s, if lr > 0 { g2u(pos) } else { s })
        };
        let five_s = five.clone().unwrap_or_default();
        let seq = five_s.as_bytes();
        let mut flags: Vec<(Option<String>, Vec<Effect>)> = vec![];
        if let (Some(mp), Some(ep)) = (mp, ep) {
            let n = seq.len() as i64;
            let pre = &seq[..(mp.clamp(0, n)) as usize];
            let post = &seq[((mp + lr).clamp(0, n)) as usize..];
            let mutated = [pre, alt_coding.as_bytes(), post].concat();
            let ref_uorf = existing_uorf(seq);
            let mut_uorf = existing_uorf(&mutated);
            let st = atg_pos(seq);
            let cx = Ctx {
                seq,
                mutated: &mutated,
                cds: cds.as_bytes(),
                mut_pos: mp,
                end_pos: ep,
                lr,
                la,
                ref_uorf: &ref_uorf,
                mut_uorf: &mut_uorf,
                starts: &st,
                chr_pos: &u2g,
                chr,
                evidence: self.evidence.as_ref(),
            };
            // the last set flag wins, in the iteration order of the Perl hash
            // holding them (the order Perl gives with key perturbation off;
            // with it on, VEP's choice between two set flags is random)
            let (gained, stop_lost, aug_lost, stop_gained, fs) =
                (cx.uaug_gained(), cx.ustop_lost(), cx.uaug_lost(), cx.ustop_gained(), cx.uframeshift());
            flags = vec![aug_lost, stop_lost, gained, fs, stop_gained];
        }
        let mut chosen: Option<(String, Vec<Effect>)> = None;
        for (f, e) in flags {
            if let Some(f) = f.filter(|f| crate::perl::truthy(Some(f))) {
                chosen = Some((f, e));
            }
        }
        let mut out = vec![];
        if self.json {
            match chosen {
                Some((f, e)) => {
                    out.push(("5UTR_consequence".to_string(), V::S(f)));
                    let h = e
                        .into_iter()
                        .enumerate()
                        .map(|(i, e)| ((i + 1).to_string(), V::H(e.into_iter().map(|(k, v)| (k.to_string(), V::S(v))).collect())))
                        .collect();
                    out.push(("5UTR_annotation".to_string(), V::H(h)));
                }
                None => {
                    out.push(("5UTR_consequence".to_string(), V::Undef));
                    out.push(("5UTR_annotation".to_string(), V::Undef));
                }
            }
        } else {
            let (f, a) = match chosen {
                Some((f, e)) => {
                    let a = e.iter().map(|e| e.iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>().join(":")).collect::<Vec<_>>().join(",");
                    (f, if a.is_empty() { "-".to_string() } else { a })
                }
                None => ("-".to_string(), "-".to_string()),
            };
            out.push(("5UTR_consequence".to_string(), V::S(f)));
            out.push(("5UTR_annotation".to_string(), V::S(a)));
        }
        let (s, o, i) = count_atg(five.as_deref().unwrap_or("").as_bytes());
        out.push(("Existing_uORFs".into(), V::S(s.to_string())));
        out.push(("Existing_OutOfFrame_oORFs".into(), V::S(o.to_string())));
        out.push(("Existing_InFrame_oORFs".into(), V::S(i.to_string())));
        Out::Fields(out)
    }
}
