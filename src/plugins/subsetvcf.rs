//! SubsetVCF: fields of the matching record of a VCF file.

use super::tabixdata::{Rec, TabixFile, TabixSource};
use super::tabixmisc::{legacy_parse_vcf, perl_split_tab};
use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::HashMap;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("SubsetVCF", subset_vcf)]
}

#[derive(Clone)]
struct SubRec {
    /// false: a record filter=1 drops (not PASS) or one with no alleles
    ok: bool,
    pos: i64,
    end: i64,
    r: String,
    alts: Vec<String>,
    line: Vec<String>,
}

impl Rec for SubRec {
    fn start(&self) -> i64 {
        self.pos
    }
    fn end(&self) -> i64 {
        self.end
    }
}

struct SubsetVcf {
    src: TabixSource<SubRec>,
    name: String,
    /// INFO field -> description, in header order
    fields: Vec<(String, String)>,
}

fn subset_vcf(_: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    let t = |k: &str| h.get(k).filter(|v| crate::perl::truthy(Some(v))).cloned();
    let Some(file) = t("file") else { return Err("ERROR: no value for 'file' specified".into()) };
    let Some(name) = t("name") else { return Err("ERROR: no value for 'name' specified".into()) };
    let mut src = TabixSource::open(&[file.clone()])?.no_expand();
    src.user_params(&h);
    let mut fields: Vec<(String, String)> = Vec::new();
    if let Some(f) = t("fields") {
        let pat = f.replace('%', "|").replace('*', "[^,]*");
        let re = regex::Regex::new(&format!("^##INFO=<ID=({pat}),.*Description=\"([^\"]+).*"))
            .map_err(|e| format!("Invalid fields pattern {pat}: {e}\n"))?;
        // `tabix -fh FILE 1:1-1`
        let tf = &src.files[0];
        let mut lines = tf.header.clone();
        lines.extend(tf.query_exact("1", 1, 1));
        for l in lines {
            if let Some(c) = re.captures(&l) {
                let (k, d) = (c[1].to_string(), c[2].to_string());
                match fields.iter_mut().find(|(x, _)| *x == k) {
                    Some(e) => e.1 = d,
                    None => fields.push((k, d)),
                }
            }
        }
        if fields.is_empty() {
            return Err("Could not find any valid info fields".into());
        }
    }
    Ok(Box::new(SubsetVcf { src, name, fields }))
}

/// Utils::VEP::minimise_alleles on a single-alt allele string.
fn minimise(start: i64, end: i64, allele_string: &str) -> (i64, i64, String) {
    let parts: Vec<&str> = allele_string.split('/').collect();
    if parts.len() != 2 || parts.iter().any(|p| p.is_empty()) {
        return (start, end, allele_string.to_string());
    }
    let (mut r, mut a) = (parts[0].to_string(), parts[1].to_string());
    let (mut s, mut e) = (start, end);
    let t = |x: &str| crate::perl::truthy(Some(x));
    while t(&r) && t(&a) && r[..1] == a[..1] {
        r.remove(0);
        a.remove(0);
        s += 1;
    }
    while t(&r) && t(&a) && r[r.len() - 1..] == a[a.len() - 1..] {
        r.pop();
        a.pop();
        e -= 1;
    }
    if !t(&r) {
        r = "-".into();
    }
    if !t(&a) {
        a = "-".into();
    }
    (s, e, format!("{r}/{a}"))
}

fn parse(l: &str) -> Option<SubRec> {
    let line = perl_split_tab(l);
    let bad = SubRec { ok: false, pos: 0, end: 0, r: String::new(), alts: vec![], line: vec![] };
    let Some(vf) = legacy_parse_vcf(l) else { return Some(bad) };
    let Some(as_) = &vf.allele_string else {
        // a structural variant: no alleles to match
        return Some(SubRec { pos: vf.start, end: vf.end, ..bad });
    };
    let (start, end, as_) = minimise(vf.start, vf.end, as_);
    let mut alleles: Vec<String> = as_.split('/').map(String::from).collect();
    let r = alleles.remove(0);
    let pass = line.get(6).map(|s| s.as_str()) == Some("PASS");
    Some(SubRec { ok: pass, pos: start, end, r, alts: alleles, line })
}

impl Plugin for SubsetVcf {
    fn name(&self) -> &str {
        "SubsetVCF"
    }
    fn header(&self) -> Vec<(String, String)> {
        let n = &self.name;
        let mut h: Vec<(String, String)> = self.fields.iter().map(|(f, d)| (format!("{n}_{f}"), d.clone())).collect();
        h.push((format!("{n}_ID"), "Original ID".into()));
        h.push((format!("{n}_POS"), "Original POS".into()));
        h.push((format!("{n}_REF"), "Original refrance allele".into()));
        h.push((format!("{n}_ALT"), "Original alternatives as they appear in the VCF file".into()));
        h.push((format!("{n}_alt_index"), "Index of matching alternative (zero-based)".into()));
        h
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let vf = p.vf;
        let mut alleles: Vec<String> = vf.allele_string.split('/').map(String::from).collect();
        let mut r = if alleles.is_empty() { String::new() } else { alleles.remove(0) };
        if !p.a.allele.is_empty() {
            alleles = vec![p.a.allele.clone()];
        }
        if vf.strand < 0 {
            alleles = alleles.iter().map(|a| crate::seq::revcomp(a)).collect();
            r = crate::seq::revcomp(&r);
        }
        let parse = |l: &str, _: &TabixFile| parse(l);
        let data = match self.src.get_data(&vf.chr, vf.start - 1, vf.end + 1, None, &parse) {
            Ok(d) => d,
            Err(e) => return Out::Die(e),
        };
        let a_as = format!("{r}/{}", alleles.join("/"));
        for d in data.iter().filter(|d| d.ok) {
            let b_as = format!("{}/{}", d.r, d.alts.join("/"));
            let m = crate::colocated::matched_variant_alleles(&a_as, vf.start, 1, &b_as, d.pos, 1);
            if m.is_empty() {
                continue;
            }
            let n = &self.name;
            let mut out: Vec<(String, V)> = Vec::new();
            if !self.fields.is_empty() {
                let mut found: HashMap<String, Vec<String>> = HashMap::new();
                let mut order: Vec<String> = Vec::new();
                for dat in d.line.get(7).map(|s| s.as_str()).unwrap_or("").split(';') {
                    let mut it = dat.split('=');
                    let f = it.next().unwrap_or("").to_string();
                    let v = it.next();
                    if self.fields.iter().any(|(x, _)| *x == f) {
                        let mut vals: Vec<String> = v.map(|v| v.split(',').map(String::from).collect()).unwrap_or_default();
                        while vals.last().is_some_and(|x| x.is_empty()) {
                            vals.pop();
                        }
                        if !order.contains(&f) {
                            order.push(f.clone());
                        }
                        found.insert(f, vals);
                    }
                }
                for f in order {
                    out.push((format!("{n}_{f}"), V::L(found.remove(&f).unwrap_or_default())));
                }
            }
            out.push((format!("{n}_ID"), d.line.get(2).cloned().map(V::S).unwrap_or(V::Undef)));
            out.push((format!("{n}_POS"), V::S(d.pos.to_string())));
            out.push((format!("{n}_REF"), V::S(d.r.clone())));
            out.push((format!("{n}_ALT"), V::L(d.alts.clone())));
            out.push((format!("{n}_alt_index"), V::L(m.iter().map(|x| x.b_index.to_string()).collect())));
            return Out::Fields(out);
        }
        Out::none()
    }
}
