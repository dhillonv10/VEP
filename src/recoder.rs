//! variant_recoder (Bio::EnsEMBL::VEP::VariantRecoder): every input
//! variant (ID, HGVS, SPDI, VCF...) translated into its other names (IDs,
//! HGVS, SPDI, VCF strings, synonyms, MANE HGVS, GA4GH VRS), as JSON.
//!
//! The Runner does the annotation in database mode with a buffer of one
//! variant, writing JSON records (and the warnings each produced) to
//! memory; the per-allele grouping of _get_all_results is done here.

use crate::config::{Config, PVal};
use crate::json::J;
use crate::perlhash::PHash;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

const SPEC: &str = "help config=s input_file|i=s input_data|id=s format=s delimiter=s pretty species|s=s registry=s \
host=s port=s user|u=s password|pass=s db_version=i assembly|a=s grch37 genomes refseq merged all_refseq gencode_basic \
is_multispecies=i transcript_filter=s@ exclude_predicted minimal pick pick_allele per_gene pick_allele_gene pick_order=s \
buffer_size=i failed=i warning_file=s shift_hgvs=i lrg fields=s synonyms=s vcf_string var_synonyms mane_select ga4gh_vrs \
bam=s use_transcript_ref use_given_ref debug dir=s";

const USAGE: &str = "#----------------------#
# Variant Recoder      #
#----------------------#

Versions:
  ensembl-vep : 115.2 (vep-rs)

Help: dev@ensembl.org , helpdesk@ensembl.org

Example usage:
./variant_recoder --input_data \"rs699\"

Basic options
=============

--help                 Display this message and quit

--input_data | --id    Input as string
--input_file | -i      Input file
--species [species]    Species to use [default: \"human\"]

--pretty               Print prettified JSON

For full option documentation see:
https://www.ensembl.org/info/docs/tools/vep/recoder/index.html#vr_options

";

/// A result value: kept apart from crate::json::J because objects keep
/// Perl's hash order.
#[derive(Clone, Debug)]
enum V {
    Null,
    S(String),
    N(String),
    Raw(String),
    A(Vec<V>),
    O(PHash<V>),
}

impl V {
    fn from_j(j: &J) -> V {
        match j {
            J::Null => V::Null,
            J::S(s) => V::S(s.clone()),
            J::N(n) => V::N(n.clone()),
            J::Raw(r) => V::Raw(r.clone()),
            J::A(a) => V::A(a.iter().map(V::from_j).collect()),
            J::O(m) => {
                let mut h = PHash::new();
                for (k, v) in m {
                    h.insert(k, V::from_j(v));
                }
                V::O(h)
            }
        }
    }
    /// How Perl stringifies it (merge_arrays' duplicate check).
    fn key(&self) -> String {
        match self {
            V::Null => String::new(),
            V::S(s) | V::N(s) | V::Raw(s) => s.clone(),
            V::A(_) | V::O(_) => format!("{:p}", self),
        }
    }
    fn encode(&self, pretty: bool, ind: usize, out: &mut String) {
        let pad = |n: usize| " ".repeat(n * 3);
        match self {
            V::Null => out.push_str("null"),
            V::S(s) => crate::json::encode_str(s, out),
            V::N(n) => out.push_str(n),
            V::Raw(r) => out.push_str(r),
            V::A(a) => {
                if a.is_empty() {
                    out.push_str("[]");
                    return;
                }
                out.push('[');
                for (i, v) in a.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    if pretty {
                        out.push('\n');
                        out.push_str(&pad(ind + 1));
                    }
                    v.encode(pretty, ind + 1, out);
                }
                if pretty {
                    out.push('\n');
                    out.push_str(&pad(ind));
                }
                out.push(']');
            }
            V::O(h) => {
                if h.is_empty() {
                    out.push_str("{}");
                    return;
                }
                out.push('{');
                for (i, (k, v)) in h.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    if pretty {
                        out.push('\n');
                        out.push_str(&pad(ind + 1));
                    }
                    crate::json::encode_str(k, out);
                    out.push_str(if pretty { " : " } else { ":" });
                    v.encode(pretty, ind + 1, out);
                }
                if pretty {
                    out.push('\n');
                    out.push_str(&pad(ind));
                }
                out.push('}');
            }
        }
    }
}

type Obj = PHash<V>;

/// Utils::merge_arrays: append the values of `y` not already in `x`.
fn merge_arrays(x: &mut Vec<V>, y: Vec<V>) {
    for v in y {
        let k = v.key();
        if !x.iter().any(|e| e.key() == k) {
            x.push(v);
        }
    }
}

fn list_mut<'a>(ret: &'a mut Obj, key: &str) -> &'a mut Vec<V> {
    let v = ret.entry_or(key, || V::A(Vec::new()));
    if !matches!(v, V::A(_)) {
        *v = V::A(Vec::new());
    }
    match v {
        V::A(a) => a,
        _ => unreachable!(),
    }
}

/// Utils::find_in_ref: every scalar under a wanted key, anywhere below.
fn find_in_ref(r: &V, want: &PHash<()>, ret: &mut Obj, this_key: Option<&str>) {
    match r {
        V::O(h) => {
            for (k, v) in h.iter() {
                match v {
                    V::O(_) | V::A(_) => find_in_ref(v, want, ret, Some(k)),
                    _ => {
                        if want.contains_key(k) {
                            merge_arrays(list_mut(ret, k), vec![v.clone()]);
                        }
                    }
                }
            }
        }
        V::A(a) => {
            for el in a {
                match el {
                    V::O(_) | V::A(_) => find_in_ref(el, want, ret, None),
                    _ => {
                        if let Some(k) = this_key.filter(|k| want.contains_key(k)) {
                            merge_arrays(list_mut(ret, k), vec![el.clone()]);
                        }
                    }
                }
            }
        }
        _ => {
            if let Some(k) = this_key.filter(|k| want.contains_key(k)) {
                merge_arrays(list_mut(ret, k), vec![r.clone()]);
            }
        }
    }
}

fn s_of(j: Option<&J>) -> Option<String> {
    match j? {
        J::S(s) | J::N(s) => Some(s.clone()),
        _ => None,
    }
}

/// Utils::VEP::minimise_alleles of a REF/ALT at start-end.
fn minimise(allele_string: &str, start: i64, end: i64, strand: i64) -> String {
    let vf = crate::variant::Vf { chr: String::new(), start, end, strand, allele_string: allele_string.to_string(), ..Default::default() };
    crate::variant::minimise_alleles(vf).into_iter().next().map(|v| v.allele_string).unwrap_or_default()
}

/// _minimise_allele: minimised "REF/ALT" -> ALT for each ALT (flag), or
/// the last ALT's minimised "REF/ALT".
fn minimise_allele_map(allele_string: &str, start: i64, end: i64, strand: i64) -> PHash<String> {
    let mut h = PHash::new();
    let mut parts = allele_string.split('/');
    let r = parts.next().unwrap_or("");
    for alt in parts {
        h.insert(&minimise(&format!("{r}/{alt}"), start, end, strand), alt.to_string());
    }
    h
}

fn minimise_allele_last(allele_string: &str, start: i64, end: i64, strand: i64) -> String {
    let mut parts = allele_string.split('/');
    let r = parts.next().unwrap_or("");
    let mut out = String::new();
    for alt in parts {
        out = minimise(&format!("{r}/{alt}"), start, end, strand);
    }
    out
}

/// _convert_allele_to_vcf: "REF/ALT" as VCF (without a padding base) ->
/// the ALT it came from.
fn convert_allele_to_vcf(allele_string: &str, start: i64, end: i64, strand: i64) -> PHash<String> {
    let mut h = PHash::new();
    let mut parts = allele_string.split('/');
    let r = parts.next().unwrap_or("");
    for alt in parts {
        let vf = crate::variant::Vf { chr: String::new(), start, end, strand, allele_string: format!("{r}/{alt}"), ..Default::default() };
        let rec = crate::genomic::to_vcf_record(&vf, None);
        let fix = |s: &str| {
            let s = s.replacen('N', "", 1);
            if s.is_empty() { "-".to_string() } else { s }
        };
        let (rv, av) = (fix(&rec[3]), fix(&rec[4]));
        for a in av.split(',') {
            h.insert(&format!("{rv}/{a}"), alt.to_string());
        }
    }
    h
}

/// _minimise_allele_vcf
fn minimise_allele_vcf(vcf: &str, start: i64, end: i64, strand: i64, min: &PHash<String>, vcfh: &PHash<String>, reverse: bool) -> Option<String> {
    let sp: Vec<&str> = vcf.split('-').collect();
    let (r, a) = if !reverse { (sp.get(2).copied().unwrap_or(""), *sp.last().unwrap_or(&"")) } else { (*sp.last().unwrap_or(&""), sp.get(2).copied().unwrap_or("")) };
    let after = minimise(&format!("{r}/{a}"), start, end, strand);
    min.get(&after).or_else(|| vcfh.get(&after)).cloned()
}

/// `\s*(.+)$` after a colon: leading blanks dropped, though one is kept
/// when nothing else follows (the regex backtracks).
fn regex_tail(rest: &str) -> Option<String> {
    let t = rest.trim_start();
    if !t.is_empty() {
        Some(t.to_string())
    } else {
        rest.chars().last().map(String::from)
    }
}

/// Runner::warnings: the messages of captured warning text.
fn warning_msgs(texts: &[String]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let mut cur: Option<String> = None;
    for t in texts {
        for line in t.split('\n').filter(|l| !l.is_empty()) {
            let head = ["WARNING", "ERROR"].iter().find(|h| line.starts_with(*h));
            if let Some(h) = head {
                let rest = line[h.len()..].trim_start();
                if let Some(m) = rest.strip_prefix(':').and_then(regex_tail) {
                    {
                        if let Some(c) = cur.take() {
                            out.push(c);
                        }
                        cur = Some(m.to_string());
                        continue;
                    }
                }
            }
            if let Some(m) = line.strip_prefix("MSG").map(str::trim_start).and_then(|r| r.strip_prefix(':')).and_then(regex_tail) {
                if let Some(c) = cur.as_mut() {
                    c.push_str(": ");
                    c.push_str(&m);
                }
            }
        }
    }
    if let Some(c) = cur {
        out.push(c);
    }
    out
}

struct Recoder {
    want: PHash<()>,
    no_allele: PHash<()>,
    mane: bool,
    ga4gh: bool,
    results: PHash<Obj>,
    order: Vec<String>,
    mane_seen: std::collections::HashSet<String>,
    cfg: Config,
}

impl Recoder {
    fn record(&mut self, line: &BTreeMap<String, J>) -> Result<String, String> {
        let line_id = s_of(line.get("input")).unwrap_or_default();
        let cons: Vec<&J> = match line.get("transcript_consequences").or_else(|| line.get("intergenic_consequences")) {
            Some(J::A(a)) => a.iter().collect(),
            _ => vec![],
        };
        let mut by_allele: PHash<Vec<V>> = PHash::new();
        for c in &cons {
            let a = if let J::O(m) = c { s_of(m.get("variant_allele")).unwrap_or_default() } else { String::new() };
            by_allele.entry_or(&a, Vec::new).push(V::from_j(c));
        }
        let start: i64 = s_of(line.get("start")).and_then(|s| s.parse().ok()).unwrap_or(0);
        let end: i64 = s_of(line.get("end")).and_then(|s| s.parse().ok()).unwrap_or(0);
        let strand: i64 = s_of(line.get("strand")).and_then(|s| s.parse().ok()).unwrap_or(1);
        let allele_string = s_of(line.get("allele_string")).unwrap_or_default();
        let mut extra: PHash<Obj> = PHash::new();

        // vcf_string
        if self.no_allele.contains_key("vcf_string") {
            let min = minimise_allele_map(&allele_string, start, end, strand);
            let vcfh = convert_allele_to_vcf(&allele_string, start, end, strand);
            let list: Vec<String> = match line.get("vcf_string") {
                Some(J::A(a)) => a.iter().filter_map(|x| s_of(Some(x))).collect(),
                other => s_of(other).into_iter().collect(),
            };
            for vs in list {
                let sp: Vec<&str> = vs.split('-').collect();
                let key = format!("{}/{}", sp.get(2).unwrap_or(&""), sp.get(3).unwrap_or(&""));
                let alt = vcfh.get(&key).cloned().or_else(|| {
                    minimise_allele_vcf(&vs, start, end, strand, &min, &vcfh, false).or_else(|| minimise_allele_vcf(&vs, start, end, strand, &min, &vcfh, true))
                });
                extra.entry_or(&alt.unwrap_or_default(), PHash::new).insert("vcf_string", V::S(vs));
            }
        }

        // IDs of colocated variants, by allele
        let mut id_bk: Option<String> = None;
        if self.no_allele.contains_key("id") {
            let mut no_allele_ids: Vec<V> = Vec::new();
            if let Some(J::A(cos)) = line.get("colocated_variants") {
                for co in cos {
                    let J::O(co) = co else { continue };
                    let cas = s_of(co.get("allele_string")).unwrap_or_default();
                    let id = co.get("id").map(V::from_j).unwrap_or(V::Null);
                    if cas.contains("COSMIC") || cas.contains("HGMD") {
                        no_allele_ids.push(id);
                        continue;
                    }
                    id_bk = Some(id.key());
                    for allele in cas.split('/').skip(1) {
                        let key = if by_allele.contains_key(allele) {
                            allele.to_string()
                        } else {
                            let rev = crate::seq::revcomp(allele);
                            if by_allele.contains_key(&rev) {
                                rev
                            } else {
                                let m = minimise_allele_last(&cas, start, end, strand);
                                m.rsplit('/').next().unwrap_or("").to_string()
                            }
                        };
                        let o = extra.entry_or(&key, PHash::new);
                        match o.entry_or("id", || V::A(vec![])) {
                            V::A(a) => a.push(id.clone()),
                            v => *v = V::A(vec![id.clone()]),
                        }
                    }
                }
            }
            if !no_allele_ids.is_empty() {
                for a in by_allele.keys() {
                    let o = extra.entry_or(a, PHash::new);
                    if let V::A(l) = o.entry_or("id", || V::A(vec![])) {
                        l.extend(no_allele_ids.iter().cloned());
                    }
                }
            }
        }

        // variant synonyms
        if self.no_allele.contains_key("var_synonyms") {
            if let Some(J::A(syn)) = line.get("var_synonyms") {
                let mut syn: Vec<V> = syn.iter().map(V::from_j).collect();
                if syn.is_empty() {
                    if let Some(id) = &id_bk {
                        let db = crate::dbmode::DbMode::shared(&self.cfg)?;
                        syn = db.variation_synonyms(id)?.into_iter().map(V::S).collect();
                    }
                }
                for a in by_allele.keys() {
                    extra.entry_or(a, PHash::new).insert("var_synonyms", V::A(syn.clone()));
                }
            }
        }

        // MANE Select HGVS
        let mut mane: PHash<Vec<V>> = PHash::new();
        for (a, list) in by_allele.iter() {
            for c in list {
                let V::O(o) = c else { continue };
                if !o.keys().iter().any(|k| k.contains("mane_select")) {
                    continue;
                }
                let g = o.get("hgvsg").map(|v| v.key());
                let cc = o.get("hgvsc").map(|v| v.key());
                let uk = format!("{line_id}-{}-{}", g.clone().unwrap_or_default(), cc.clone().unwrap_or_default());
                if self.mane_seen.insert(uk) {
                    let dash = |x: Option<String>| V::S(x.filter(|s| !s.is_empty() && s != "0").unwrap_or_else(|| "-".into()));
                    let mut m = PHash::new();
                    m.insert("hgvsg", dash(g));
                    m.insert("hgvsc", dash(cc));
                    m.insert("hgvsp", dash(o.get("hgvsp").map(|v| v.key())));
                    mane.entry_or(a, Vec::new).push(V::O(m));
                }
            }
        }

        if !self.order.contains(&line_id) {
            self.order.push(line_id.clone());
        }
        let alleles: Vec<String> = by_allele.keys().into_iter().map(String::from).collect();
        if alleles.is_empty() && !self.ga4gh {
            return Ok(line_id);
        }
        let res_line = self.results.entry_or(&line_id, PHash::new);
        for a in &alleles {
            let ret = match res_line.entry_or(a, || V::O(PHash::new())) {
                V::O(o) => o,
                _ => unreachable!(),
            };
            if ret.is_empty() {
                ret.insert("input", V::S(line_id.clone()));
            }
            find_in_ref(&V::A(by_allele.get(a).cloned().unwrap_or_default()), &self.want, ret, None);
            if let Some(e) = extra.get(a) {
                find_in_ref(&V::O(e.clone()), &self.no_allele, ret, None);
            }
            if self.mane {
                if let Some(list) = mane.get(a) {
                    list_mut(ret, "mane_select").extend(list.iter().cloned());
                }
            }
        }
        if self.ga4gh {
            let keys: Vec<String> = res_line.keys().into_iter().map(String::from).collect();
            for a in keys {
                let Some(V::O(ret)) = res_line.get_mut(&a) else { continue };
                let Some(V::A(spdis)) = ret.get("spdi").cloned() else { continue };
                let l = list_mut(ret, "ga4gh_vrs");
                for s in spdis {
                    if let Some(j) = crate::genomic::ga4gh_vrs_from_spdi(&s.key()) {
                        l.push(V::Raw(j));
                    }
                }
            }
        }
        Ok(line_id)
    }
}

/// Getopt::Long with pass_through (Config.pm configures it so): options
/// it does not know, and stray words, are left behind and ignored.
fn pass_through(args: &[String]) -> Vec<String> {
    let specs: Vec<(Vec<&str>, bool)> = SPEC
        .split_whitespace()
        .map(|s| {
            let (names, takes) = match s.split_once('=') {
                Some((n, _)) => (n, true),
                None => (s, false),
            };
            (names.split('|').collect(), takes)
        })
        .collect();
    let find = |name: &str| -> Option<bool> {
        if let Some(s) = specs.iter().find(|s| s.0.contains(&name)) {
            return Some(s.1);
        }
        let hits: Vec<&(Vec<&str>, bool)> = specs.iter().filter(|s| s.0.iter().any(|n| n.starts_with(name))).collect();
        if hits.len() == 1 && !name.is_empty() { Some(hits[0].1) } else { None }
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
        match find(name) {
            Some(takes) => {
                out.push(a.clone());
                if takes && !inline && i < args.len() {
                    out.push(args[i].clone());
                    i += 1;
                }
            }
            None => {}
        }
    }
    out
}

pub fn cli(args: &[String]) -> Result<(), String> {
    let mut raw = crate::config::getopt(&pass_through(args), SPEC).map_err(|e| format!("{e}\nERROR: Failed to parse command-line flags\n"))?;
    if args.is_empty() || raw.contains_key("help") {
        print!("{USAGE}");
        return Ok(());
    }
    if raw.contains_key("mane_select") {
        if let Some(PVal::S(sp)) = raw.get("species") {
            if !sp.contains("homo_sapiens") && !sp.contains("human") {
                return Err("ERROR: MANE Select is only available for human\n".into());
            }
        }
    }
    let pretty = raw.remove("pretty").is_some();
    // VariantRecoder::new
    for k in [
        "database",
        "merged",
        "lrg",
        "check_existing",
        "failed",
        "no_prefetch",
        "hgvsg_use_accession",
        "ambiguous_hgvs",
        "no_stats",
        "json",
        "quiet",
        "buffer_size",
    ] {
        raw.entry(k.to_string()).or_insert(PVal::S("1".into()));
    }
    let mut fields = match raw.get("fields") {
        Some(PVal::S(f)) if !f.is_empty() && f != "0" => f.clone(),
        _ => "id,hgvsg,hgvsc,hgvsp,spdi".to_string(),
    };
    raw.insert("is_vr".into(), PVal::S("1".into()));
    for f in fields.split(',').map(String::from).collect::<Vec<_>>() {
        if f.starts_with("hgvs") || f.starts_with("spdi") || f.starts_with("ga4gh_vrs") {
            raw.insert(f.clone(), PVal::S("1".into()));
        }
        if f == "id" {
            raw.insert("check_existing".into(), PVal::S("1".into()));
        }
    }
    raw.insert("distance".into(), PVal::S("0".into()));
    let on = |raw: &BTreeMap<String, PVal>, k: &str| raw.get(k).is_some_and(|v| v.truthy());
    if on(&raw, "vcf_string") {
        fields.push_str(",vcf_string");
    }
    if on(&raw, "var_synonyms") && !fields.contains("var_synonyms") {
        fields.push_str(",var_synonyms");
    }
    if on(&raw, "mane_select") {
        fields.push_str(",mane_select");
        for k in ["hgvsg", "hgvsc", "hgvsp"] {
            raw.insert(k.into(), PVal::S("1".into()));
        }
    }
    if on(&raw, "ga4gh_vrs") {
        fields.push_str(",ga4gh_vrs");
    }
    raw.insert("fields".into(), PVal::S(fields.clone()));
    // output stays in memory
    raw.insert("output_file".into(), PVal::S("variant_recoder_output".into()));
    raw.insert("force_overwrite".into(), PVal::S("1".into()));

    let cfg = Config::from_raw(raw)?;
    let mut want: PHash<()> = PHash::new();
    for f in fields.split(',').filter(|f| !f.is_empty()) {
        want.insert(f, ());
    }
    let mut no_allele: PHash<()> = PHash::new();
    for k in ["id", "vcf_string", "var_synonyms"] {
        if want.remove(k).is_some() {
            no_allele.insert(k, ());
        }
    }
    let mane = want.remove("mane_select").is_some();
    let ga4gh = want.contains_key("ga4gh_vrs");
    if ga4gh {
        want.insert("spdi", ());
    }

    let sink = Arc::new(Mutex::new(Vec::new()));
    let runner = crate::runner::Runner::new(cfg.clone())?.with_sink(sink.clone());
    runner.run()?;
    let data = std::mem::take(&mut *sink.lock().unwrap());
    let text = String::from_utf8_lossy(&data);

    let mut rc = Recoder { want, no_allele, mane, ga4gh, results: PHash::new(), order: vec![], mane_seen: Default::default(), cfg };
    let mut last: Option<String> = None;
    let mut leftover: Vec<String> = Vec::new();
    for l in text.lines() {
        if let Some(w) = l.strip_prefix(crate::runner::VR_WARNINGS_END) {
            // after the last variant: kept only for an empty result
            if let Ok(J::A(a)) = crate::json::parse(w) {
                leftover.extend(a.iter().filter_map(|x| s_of(Some(x))));
            }
            continue;
        }
        if let Some(w) = l.strip_prefix(crate::runner::VR_WARNINGS) {
            let texts: Vec<String> = match crate::json::parse(w) {
                Ok(J::A(a)) => a.iter().filter_map(|x| s_of(Some(x))).collect(),
                _ => vec![],
            };
            match last.take() {
                Some(id) => {
                    let msgs = warning_msgs(&texts);
                    rc.results.entry_or(&id, PHash::new).insert("warnings", V::A(msgs.into_iter().map(V::S).collect()));
                }
                None => leftover.extend(texts),
            }
            continue;
        }
        let Ok(J::O(m)) = crate::json::parse(l) else { continue };
        last = Some(rc.record(&m)?);
    }
    let mut out_list: Vec<V> = rc.order.iter().map(|id| rc.results.get(id).cloned().map(V::O).unwrap_or(V::Null)).collect();
    if out_list.is_empty() {
        let mut h = PHash::new();
        h.insert("warnings", V::A(warning_msgs(&leftover).into_iter().map(V::S).collect()));
        out_list.push(V::O(h));
    }
    let mut s = String::new();
    V::A(out_list).encode(pretty, 0, &mut s);
    if pretty {
        s.push('\n');
    }
    print!("{s}");
    Ok(())
}
