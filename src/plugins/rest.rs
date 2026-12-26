//! Plugins that query web services per variant: GeneBe (ACMG
//! classification), LOVD (variant IDs), neXtProt (protein annotations,
//! SPARQL) and DAS (features from a DAS server). Responses are cached per
//! locus for the run, as the Perl plugins do.

use super::{params_to_hash, Out, Pctx, Plugin};
use crate::config::Config;
use crate::http;
use crate::json::J;
use crate::of::{Hash, V};
use crate::perlhash::key_order;
use std::collections::HashMap;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("GeneBe", genebe), ("LOVD", lovd), ("neXtProt", nextprot), ("DAS", das)]
}

fn species_is_human(cfg_species: &str) -> bool {
    let s = cfg_species.to_ascii_lowercase();
    s.contains("human") || s.contains("homo")
}

/// A JSON scalar as Perl prints it after decode_json.
fn jstr(j: &J) -> Option<String> {
    match j {
        J::S(s) => Some(s.clone()),
        J::N(n) => Some(crate::perl::fmt_num(crate::perl::num(n))),
        J::Null => None,
        _ => Some(String::new()),
    }
}

fn jget<'a>(j: &'a J, k: &str) -> Option<&'a J> {
    match j {
        J::O(m) => m.get(k),
        _ => None,
    }
}

/// The VF's chromosome without a leading "chr".
fn chr_of(p: &Pctx) -> String {
    let c = &p.vf.chr;
    c.strip_prefix("chr").unwrap_or(c).to_string()
}

// ------------------------------------------------------------------ GeneBe

struct GeneBe {
    user: Option<String>,
    password: Option<String>,
    species: String,
    cache: Mutex<HashMap<String, (String, String, Vec<String>)>>,
}

fn genebe(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    Ok(Box::new(GeneBe {
        user: h.get("user").cloned(),
        password: h.get("password").cloned(),
        species: cfg.s("species").unwrap_or("homo_sapiens").to_string(),
        cache: Mutex::new(HashMap::new()),
    }))
}

impl Plugin for GeneBe {
    fn name(&self) -> &str {
        "GeneBe"
    }
    fn header(&self) -> Vec<(String, String)> {
        let d: HashMap<&str, &str> = [
            ("GeneBe_ACMG_score", "ACMG score automatically assigned by GeneBe algorithm"),
            ("GeneBe_ACMG_classification", "ACMG classification automatically assigned by GeneBe algorithm"),
            ("GeneBe_ACMG_criteria", "ACMG criteria applied by GeneBe algorithm"),
        ]
        .into_iter()
        .collect();
        key_order(&["GeneBe_ACMG_score", "GeneBe_ACMG_classification", "GeneBe_ACMG_criteria"]).into_iter().map(|k| (k.clone(), d[k.as_str()].to_string())).collect()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let assembly = p.oc.assembly.clone().unwrap_or_default().to_ascii_lowercase();
        if !species_is_human(&self.species) {
            return Out::Die("ERROR: GeneBe ACMG plugin works only on human data".into());
        }
        if assembly != "grch38" {
            return Out::Die("ERROR: GeneBe ACMG plugin works only on human assembly hg38 grch38".into());
        }
        let chr = chr_of(p);
        let start = p.vf.start;
        let ref_allele = p.vf.allele_string.split('/').next().unwrap_or("").to_string();
        let alts: Vec<String> = p.vf.allele_string.split('/').skip(1).map(String::from).collect();
        let alt = alts.get(p.a.allele_number.saturating_sub(1)).cloned().unwrap_or_default();
        let locus = format!("chr{chr}-{start}-{ref_allele}-{alt}");
        let fields = |(s, c, cr): &(String, String, Vec<String>)| {
            Out::Fields(vec![
                ("GeneBe_ACMG_score".into(), V::S(s.clone())),
                ("GeneBe_ACMG_classification".into(), V::S(c.clone())),
                ("GeneBe_ACMG_criteria".into(), V::L(cr.clone())),
            ])
        };
        if let Some(c) = self.cache.lock().unwrap().get(&locus) {
            return fields(c);
        }
        let url = format!("https://api.genebe.net/cloud/api-public/v1/variant?chr={chr}&pos={start}&ref={ref_allele}&alt={alt}&genome=hg38");
        let auth = match (&self.user, &self.password) {
            (Some(u), Some(pw)) if !u.is_empty() && !pw.is_empty() => Some((u.clone(), pw.clone())),
            _ => http::netrc("api.genebe.net"),
        };
        let Ok(r) = http::get(&url, &http::Request { user_agent: Some("GeneBe_VEP_plugin"), basic_auth: auth, ..Default::default() }) else {
            return Out::none();
        };
        let body = String::from_utf8_lossy(&r.body);
        let j = match crate::json::parse(body.trim()) {
            Ok(j) => j,
            Err(_) => return Out::Die(format!("malformed JSON string, neither tag, array, object, number, string or atom, at character offset 0 (before \"{}\")", body.chars().take(20).collect::<String>())),
        };
        let Some(J::A(vars)) = jget(&j, "variants") else { return Out::none() };
        let Some(v) = vars.first() else { return Out::none() };
        let score = jget(v, "acmg_score").and_then(jstr).unwrap_or_default();
        let class = jget(v, "acmg_classification").and_then(jstr).unwrap_or_default();
        let crit = jget(v, "acmg_criteria").and_then(jstr).unwrap_or(".".into());
        let crit: Vec<String> = crate::perl::split_drop_trailing(&crit, ',').into_iter().map(String::from).collect();
        let e = (score, class, crit);
        let out = fields(&e);
        self.cache.lock().unwrap().insert(locus, e);
        out
    }
}

// -------------------------------------------------------------------- LOVD

struct Lovd {
    species: String,
    cache: Mutex<HashMap<String, Option<String>>>,
}

fn lovd(cfg: &Config, _params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Ok(Box::new(Lovd { species: cfg.s("species").unwrap_or("homo_sapiens").to_string(), cache: Mutex::new(HashMap::new()) }))
}

impl Plugin for Lovd {
    fn name(&self) -> &str {
        "LOVD"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("LOVD".into(), "LOVD variant ID".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let assembly = p.oc.assembly.clone().unwrap_or_default().to_ascii_lowercase();
        if !species_is_human(&self.species) {
            return Out::Die("ERROR: LOVD plugin works only on human data".into());
        }
        let build = match assembly.as_str() {
            "grch37" => "hg19",
            "grch38" => "hg38",
            _ => {
                let keys = key_order(&["grch37", "grch38"]);
                return Out::Die(format!("ERROR: LOVD plugin works only on human assemblies {}", keys.join(" and ")));
            }
        };
        let locus = format!("chr{}:{}_{}", chr_of(p), p.vf.start, p.vf.end);
        let cached = self.cache.lock().unwrap().get(&locus).cloned();
        let data = match cached {
            Some(d) => d,
            None => {
                let url = format!("http://www.lovd.nl/search.php?build={build}&position={locus}");
                match http::get(&url, &http::Request::default()) {
                    Ok(r) if (200..300).contains(&r.status) => {
                        let mut data = None;
                        let body = String::from_utf8_lossy(&r.body).into_owned();
                        for l in crate::perl::split_drop_trailing(&body, '\n').into_iter().filter(|l| !l.contains("hg_build")) {
                            let l = l.replace('"', "");
                            let f: Vec<&str> = l.split('\t').collect();
                            let g = |i: usize| f.get(i).copied().unwrap_or("");
                            data = Some(format!("{},{},{}", g(2), g(3), g(4)));
                        }
                        self.cache.lock().unwrap().insert(locus, data.clone());
                        data
                    }
                    _ => None,
                }
            }
        };
        match data.filter(|d| crate::perl::truthy(Some(d))) {
            Some(d) => Out::one("LOVD", d),
            None => Out::none(),
        }
    }
}

// ---------------------------------------------------------------- neXtProt

const NEXTPROT_DEFAULT: &[(&str, &str)] = &[
    ("neXtProt_MatureProtein", "Extent of an active peptide or a polypetide chain in the mature protein"),
    ("neXtProt_NucleotidePhosphateBindingRegion", "Nucleotide phosphate binding region"),
    ("neXtProt_Variant", "Variant-specific annotations"),
    ("neXtProt_MiscellaneousRegion", "Region of interest in the sequence"),
    ("neXtProt_TopologicalDomain", "Location of non-membrane regions of membrane-spanning proteins"),
    ("neXtProt_InteractingRegion", "Region interacting with another macromolecule"),
];

struct NextProt {
    url: bool,
    /// the output fields and descriptions, in Perl hash order
    outputs: Vec<(String, String)>,
    all_labels: bool,
    position: bool,
}

fn nextprot(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = params_to_hash(&params)?;
    if cfg.s("offline").is_some() {
        return Err("This plugin requires a connection to the Ensembl database, and can not be used in offline mode. \n".into());
    }
    if h.contains_key("max_set") && h.contains_key("return_values") {
        return Err("ERROR: Can't use max_set and return_values simultaneously!\n".into());
    }
    let mut default: Vec<(String, String)> = NEXTPROT_DEFAULT.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect();
    let mut chosen: Vec<(String, String)> = Vec::new();
    let url = h.contains_key("url");
    if url {
        if h.contains_key("max_set") || h.contains_key("return_values") {
            chosen.push(("neXtProt_url".into(), "neXtProt URL".into()));
        } else {
            default.push(("neXtProt_url".into(), "neXtProt URL".into()));
        }
    }
    let headers_file = || -> Result<Vec<(String, String)>, String> {
        let dir = cfg.s("dir_plugins").unwrap_or(".");
        let file = format!("{dir}//neXtProt_headers.txt");
        let text = std::fs::read_to_string(&file).map_err(|_| format!("ERROR: neXtProt_headers file is not available in {dir}/"))?;
        let mut out: Vec<(String, String)> = Vec::new();
        for l in text.lines() {
            let mut f = l.split('\t');
            let v = f.next().unwrap_or("");
            if v.is_empty() {
                return Err("ERROR: neXtProt value is missing from file.".into());
            }
            let d = f.next().unwrap_or("").to_string();
            match out.iter_mut().find(|(k, _)| k == v) {
                Some(e) => e.1 = d,
                None => out.push((v.to_string(), d)),
            }
        }
        Ok(out)
    };
    if h.contains_key("max_set") {
        let hf = headers_file()?;
        let keys = key_order(&hf.iter().map(|(k, _)| k.clone()).collect::<Vec<_>>());
        for k in keys {
            let d = hf.iter().find(|(x, _)| *x == k).map(|(_, d)| d.clone()).unwrap_or_default();
            chosen.push((format!("neXtProt_{k}"), d));
        }
    }
    if let Some(rv) = h.get("return_values") {
        let hf = headers_file()?;
        for v in rv.split([';', '&', '|']) {
            match hf.iter().find(|(k, _)| k == v).filter(|(_, d)| !d.is_empty() && d != "0") {
                Some((_, d)) => {
                    let k = format!("neXtProt_{v}");
                    if !chosen.iter().any(|(x, _)| *x == k) {
                        chosen.push((k, d.clone()));
                    }
                }
                None => {
                    return Err(format!(
                        "ERROR: {v} is not available in neXtProt. Check file 'neXtProt_headers.txt' to see the data that is valid to query.\n"
                    ))
                }
            }
        }
    }
    let base = if h.contains_key("max_set") || h.contains_key("return_values") { chosen } else { default };
    let order = key_order(&key_order(&base.iter().map(|(k, _)| k.clone()).collect::<Vec<_>>()));
    let outputs = order.into_iter().map(|k| (k.clone(), base.iter().find(|(x, _)| *x == k).unwrap().1.clone())).collect();
    Ok(Box::new(NextProt {
        url,
        outputs,
        all_labels: h.get("all_labels").is_some(),
        position: h.get("position").is_some_and(|v| crate::perl::truthy(Some(v))),
    }))
}

impl NextProt {
    fn query(peptide_start: i64, isoform: &str) -> String {
        format!(
            "PREFIX : <http://nextprot.org/rdf#>
               PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
               PREFIX up: <http://purl.uniprot.org/core/>
               PREFIX isoform: <http://nextprot.org/rdf/isoform/>
               PREFIX proteoform: <http://nextprot.org/rdf/proteoform/>
               PREFIX cv: <http://nextprot.org/rdf/terminology/>
               select distinct ?iso ?nx_lnk ?spos ?epos ?annot_type str(?txt) as ?annot_descr where {{
                 values ?upiso {{'{isoform}'}}
                 BIND(IRI(CONCAT('http://nextprot.org/rdf/isoform/NX_',?upiso)) AS ?iso) .
                 ?entry :isoform ?iso .
                 values ?poi {{{peptide_start}}}
                 {{
                   ?iso :positionalAnnotation ?statement .
                   ?statement rdfs:comment ?txt .
	           bind(replace(str(?iso),'http://nextprot.org/rdf/isoform/','') as  ?iso_ac) .
                   bind(concat('https://www.nextprot.org/entry/', ?iso_ac, '/sequence?isoform=', ?iso_ac) as ?nx_lnk) .
                   ?statement a ?annot_type .
                   ?statement :start ?spos; :end ?epos .
                 }}
                 union
                 {{
                   ?iso :proteoform ?pf .
                   ?pf :modification ?varmut; :phenotypicVariation ?phvar .
                   ?varmut :start ?spos; :end ?epos.
                   ?phvar :term ?phtype; :impactedObject / :term / rdfs:label ?ioTermlab .
                   ?phvar a ?annot_type; :entryAnnotationId ?eid .
                   ?phtype :childOf cv:ME_0000002; rdfs:label ?effect .
                   bind (concat(CONCAT(?effect,' '),?ioTermlab) as ?txt)
                 }}
                 filter((?spos <= ?poi) && (?epos >= ?poi))
                 }} order by ?spos"
        )
    }
}

fn urlencode(s: &str) -> String {
    let mut o = String::new();
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || b"-_.~".contains(&b) {
            o.push(b as char);
        } else {
            o.push_str(&format!("%{b:02X}"));
        }
    }
    o
}

impl Plugin for NextProt {
    fn name(&self) -> &str {
        "neXtProt"
    }
    fn header(&self) -> Vec<(String, String)> {
        self.outputs.clone()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.terms().any(|t| t.contains("missense_variant") || t.contains("stop_gain")) {
            return Out::none();
        }
        let Some(tr) = p.transcript() else { return Out::none() };
        let Some(start) = p.a.r.translation_start else { return Out::none() };
        let Some(iso) = tr.cache.as_ref().and_then(|c| c.uniprot_isoform.clone()).filter(|s| !s.is_empty()) else { return Out::none() };
        let iso = iso.split(',').next().unwrap_or("").to_string();
        let q = Self::query(start, &iso);
        let body = format!("query={}", urlencode(&q));
        let resp = http::post("https://sparql.nextprot.org/", &body, "application/x-www-form-urlencoded", &[("Accept", "application/sparql-results+json")]);
        let text = resp.map(|r| String::from_utf8_lossy(&r.body).into_owned()).unwrap_or_default();
        let Ok(j) = crate::json::parse(text.trim()) else {
            return Out::Die("malformed JSON string, neither tag, array, object, number, string or atom, at character offset 0".into());
        };
        let Some(J::A(list)) = jget(&j, "results").and_then(|r| jget(r, "bindings")) else { return Out::none() };
        if list.is_empty() {
            return Out::none();
        }
        let val = |r: &J, k: &str| jget(r, k).and_then(|v| jget(v, "value")).and_then(jstr).unwrap_or_default();
        let mut res: Vec<(String, Vec<String>)> = Vec::new();
        for r in list {
            let link = val(r, "nx_lnk");
            let (sp, ep) = (val(r, "spos"), val(r, "epos"));
            let mut at = val(r, "annot_type");
            if let Some(i) = at.rfind('#') {
                at = at[i + 1..].to_string();
            }
            let mut data = val(r, "annot_descr");
            if data.contains(';') {
                data = if at == "Variant" { data.replace(';', ".") } else { data.replace(';', "") };
            }
            if let Some(d) = data.strip_suffix('.') {
                data = d.to_string();
            }
            if self.url && !res.iter().any(|(k, _)| k == "neXtProt_url") {
                res.push(("neXtProt_url".into(), vec![link]));
            }
            let d = if self.position { format!("{sp},{ep},{data}") } else { data };
            let k = format!("neXtProt_{at}");
            match res.iter_mut().find(|(x, _)| *x == k) {
                Some((_, l)) => {
                    if !l.contains(&d) {
                        l.push(d);
                    }
                }
                None => res.push((k, vec![d])),
            }
        }
        let mut out = Vec::new();
        for (k, _) in &self.outputs {
            match res.iter().find(|(x, _)| x == k) {
                Some((_, l)) => out.push((k.clone(), V::S(l.join("|")))),
                None if self.all_labels => out.push((k.clone(), V::S("-".into()))),
                None => {}
            }
        }
        Out::Fields(out)
    }
}

// --------------------------------------------------------------------- DAS

struct Das {
    server: String,
    source: String,
    cache: Mutex<HashMap<String, Vec<String>>>,
}

fn das(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let server = params.first().cloned().unwrap_or_default();
    let server = server.strip_suffix('/').unwrap_or(&server).to_string();
    let source = params.get(1).cloned().unwrap_or_default();
    Ok(Box::new(Das { server, source, cache: Mutex::new(HashMap::new()) }))
}

/// The FEATURE elements of a DASGFF document: label (or id) and TYPE text.
fn das_features(xml: &str) -> Vec<String> {
    let mut out = Vec::new();
    let attr = |tag: &str, name: &str| -> Option<String> {
        let i = tag.find(&format!("{name}=\""))? + name.len() + 2;
        let j = tag[i..].find('"')?;
        Some(tag[i..i + j].to_string())
    };
    let mut rest = xml;
    while let Some(i) = rest.find("<FEATURE") {
        rest = &rest[i..];
        let Some(close) = rest.find("</FEATURE>") else { break };
        let block = &rest[..close];
        let head = &block[..block.find('>').unwrap_or(block.len())];
        let label = attr(head, "label").or_else(|| attr(head, "id")).unwrap_or_default();
        let ty = block.find("<TYPE").and_then(|t| {
            let b = &block[t..];
            let gt = b.find('>')?;
            if b[..gt].ends_with('/') {
                return attr(&b[..gt], "id");
            }
            let end = b.find("</TYPE>")?;
            let txt = b[gt + 1..end].trim().to_string();
            Some(if txt.is_empty() { attr(&b[..gt], "id").unwrap_or_default() } else { txt })
        });
        out.push(format!("{label}({})", ty.unwrap_or_default()));
        rest = &rest[close + 10..];
    }
    out
}

impl Plugin for Das {
    fn name(&self) -> &str {
        "DAS"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![(format!("DAS_{}", self.source), format!("{} features from DAS server {}", self.source, self.server))]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Transcript", "RegulatoryFeature", "MotifFeature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let segment = format!("{}:{},{}", p.vf.chr, p.vf.start, p.vf.end);
        let mut c = self.cache.lock().unwrap();
        let feats = c
            .entry(segment.clone())
            .or_insert_with(|| {
                let url = format!("{}/{}/features?segment={segment}", self.server, self.source);
                match http::get(&url, &http::Request { timeout_secs: Some(10000), ..Default::default() }) {
                    Ok(r) if (200..300).contains(&r.status) => das_features(&String::from_utf8_lossy(&r.body)),
                    _ => vec![],
                }
            })
            .clone();
        let res = feats.join(",");
        if res.is_empty() {
            Out::none()
        } else {
            Out::one(&format!("DAS_{}", self.source), res)
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn das_xml() {
        let x = r#"<DASGFF><GFF><SEGMENT id="1"><FEATURE id="f1" label="Gene A"><TYPE id="exon">exon</TYPE></FEATURE><FEATURE id="f2"><TYPE id="snp"/></FEATURE></SEGMENT></GFF></DASGFF>"#;
        assert_eq!(super::das_features(x), vec!["Gene A(exon)", "f2(snp)"]);
    }
}
