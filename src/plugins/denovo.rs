//! DeNovo (de novo variants from the samples' zygosities and a PED file,
//! with per-family report files) and MechPredict (gene-level dominant
//! negative, gain and loss of function mechanism probabilities).

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use crate::perl::num;
use std::collections::{BTreeSet, HashMap};
use std::io::Write;
use std::sync::Mutex;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("DeNovo", denovo), ("MechPredict", mechpredict)]
}

// ------------------------------------------------------------- DeNovo

struct Ind {
    family: String,
    has_parents: bool,
}

struct DeNovo {
    linkage: HashMap<String, Ind>,
    /// PED order of the individual ids (the order VEP's error lists them in
    /// is Perl hash order)
    ind_order: Vec<String>,
    families: Vec<String>,
    report_dir: String,
    full: bool,
    lock: Mutex<()>,
}

fn denovo(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = super::params_to_hash(&params)?;
    let Some(ped) = h.get("ped").filter(|p| std::path::Path::new(p).exists()) else {
        return Err("ERROR: Please provide a valid PED file\n".into());
    };
    let text = std::fs::read(ped).map_err(|e| format!("Could not open file {ped} {}\n", crate::perl::errno_text(&e)))?;
    let text = String::from_utf8_lossy(&text).into_owned();
    let mut linkage: HashMap<String, Ind> = HashMap::new();
    let mut ind_order = Vec::new();
    let mut families: Vec<String> = Vec::new();
    for line in text.split_inclusive('\n') {
        let line = line.strip_suffix('\n').unwrap_or(line);
        // split /\s+|\t/: a leading empty field kept, trailing ones dropped
        static WS: std::sync::OnceLock<regex::Regex> = std::sync::OnceLock::new();
        let re = WS.get_or_init(|| regex::Regex::new(r"\s+").unwrap());
        let mut g: Vec<&str> = re.split(line).collect();
        while g.last().is_some_and(|x| x.is_empty()) {
            g.pop();
        }
        let get = |i: usize| g.get(i).copied();
        // defined($family_id && $ind_id && $paternal_id && $maternal_id && $sex)
        for i in 0..5 {
            match get(i) {
                None => return Err("ERROR: PED file requires five columns: family ID, individual ID, paternal ID, maternal ID, sex\n".into()),
                Some(v) if !crate::perl::truthy(Some(v)) => break,
                _ => {}
            }
        }
        let (fam, ind) = (get(0).unwrap_or(""), get(1).unwrap_or(""));
        let t = |i: usize| get(i).is_some_and(|v| crate::perl::truthy(Some(v)));
        let parents = t(2) || t(3);
        match linkage.get_mut(ind) {
            Some(e) => {
                e.family = fam.to_string();
                e.has_parents |= parents;
            }
            None => {
                ind_order.push(ind.to_string());
                linkage.insert(ind.to_string(), Ind { family: fam.to_string(), has_parents: parents });
            }
        }
        if !families.iter().any(|x| x == fam) {
            families.push(fam.to_string());
        }
    }
    let report_dir = match h.get("report_dir") {
        Some(d) => {
            if !std::path::Path::new(d).is_dir() {
                std::fs::create_dir(d).map_err(|e| format!("ERROR: Couldn't create report_dir {d} {}\n", crate::perl::errno_text(&e)))?;
            }
            let rd = std::fs::read_dir(d).map_err(|e| format!("Cannot open directory {d}{}", crate::perl::errno_text(&e)))?;
            for e in rd.flatten() {
                let n = e.file_name().to_string_lossy().into_owned();
                // /.txt$/
                if n.len() >= 4 && n.ends_with("txt") {
                    return Err(format!("ERROR: Report directory is not empty please empty directory before running the plugin: {d}\n"));
                }
            }
            d.clone()
        }
        None => std::env::current_dir().map(|p| p.to_string_lossy().into_owned()).unwrap_or_else(|_| ".".into()),
    };
    let full = h.contains_key("full_report");
    let write_header = |file: &str, flag: bool| -> Result<(), String> {
        let mut line = "Uploaded_variation\tLocation\tAllele\tGene\tFeature\tFeature_type\tConsequence\tcDNA_position\tProtein_position\n            Amino_acids\tCodons".to_string();
        if flag {
            line.push_str("\tde_novo_sample\tde_novo_zygosity");
        }
        std::fs::write(file, format!("{line}\n")).map_err(|e| format!("Could not open file {file} {}\n", crate::perl::errno_text(&e)))
    };
    for fam in &families {
        write_header(&format!("{report_dir}/{fam}_variants_de_novo.txt"), true)?;
        if full {
            write_header(&format!("{report_dir}/{fam}_variants_both_parents.txt"), false)?;
            write_header(&format!("{report_dir}/{fam}_variants_child_and_both_parents.txt"), false)?;
        }
    }
    Ok(Box::new(DeNovo { linkage, ind_order, families, report_dir, full, lock: Mutex::new(()) }))
}

fn vtext(v: Option<&V>) -> String {
    match v {
        Some(V::S(s)) => s.clone(),
        Some(V::L(l)) => l.join(","),
        _ => String::new(),
    }
}

impl DeNovo {
    fn write_report(&self, file: &str, line: &Hash, p: &Pctx, geno_ind: Option<&str>) -> Result<(), String> {
        let dash = || "-".to_string();
        let (mut cdna, mut pep, mut codon, mut aa, mut gene, mut feature, mut ftype) = (dash(), dash(), dash(), dash(), dash(), dash(), dash());
        if p.a.tr.is_some() || p.a.reg.is_some() {
            let r = &p.a.r;
            if let Some(c) = r.cdna_start {
                cdna = c.to_string();
            }
            if let Some(t) = r.translation_start {
                pep = t.to_string();
            }
            if let Some(c) = self.tv_codons(p) {
                codon = c;
            }
            if let Some(a) = &r.amino_acids {
                aa = a.clone();
            }
            gene = vtext(line.get("Gene"));
            feature = vtext(line.get("Feature"));
            ftype = vtext(line.get("Feature_type"));
        }
        let mut out = format!(
            "{}\t{}\t{}\t{gene}\t{feature}\t{ftype}\t{}\t{cdna}\t{pep}\t{aa}\t{codon}",
            vtext(line.get("Uploaded_variation")),
            vtext(line.get("Location")),
            vtext(line.get("Allele")),
            vtext(line.get("Consequence")),
        );
        if let Some(g) = geno_ind {
            let mut it = g.split(':');
            let ind = it.next().unwrap_or("");
            let geno = it.next().unwrap_or("");
            out.push_str(&format!("\tde_novo_sample={ind}\tde_novo_zyg={geno}"));
        }
        let _g = self.lock.lock().unwrap();
        let mut f = std::fs::OpenOptions::new()
            .append(true)
            .create(true)
            .open(file)
            .map_err(|e| format!("Could not open file {file} {}\n", crate::perl::errno_text(&e)))?;
        writeln!(f, "{out}").map_err(|e| e.to_string())
    }

    /// TranscriptVariation::codons: the display codons of every allele
    fn tv_codons(&self, p: &Pctx) -> Option<String> {
        let alts: Vec<&crate::of::Ann> = if p.siblings.is_empty() { vec![p.a] } else { p.siblings.iter().filter(|a| !a.is_reference).collect() };
        let mut parts: Vec<String> = Vec::new();
        let ref_codon = alts.iter().find_map(|a| a.r.codons.as_deref().and_then(|c| c.split('/').next()).map(String::from));
        if let Some(r) = ref_codon {
            parts.push(r);
        }
        for a in alts {
            if let Some(c) = a.r.codons.as_deref() {
                if let Some(x) = c.split('/').nth(1) {
                    parts.push(x.to_string());
                }
            }
        }
        // join of no codons: '' (defined)
        Some(parts.join("/"))
    }

    /// _check_multi_allelic
    fn multi_allelic(&self, p: &Pctx, ref_allele: &str, alt: &str, child: Option<&str>, parents: &[String]) -> Option<&'static str> {
        let gi = &p.vf.genotype_ind;
        let found_child = child.is_some_and(|c| gi.get(c).is_some_and(|g| g.iter().any(|x| x != ref_allele && x == alt)));
        let mut n_parents = 0;
        for pg in parents {
            let pi = pg.split(':').next().unwrap_or("");
            let u: BTreeSet<&String> = gi.get(pi).map(|g| g.iter().collect()).unwrap_or_default();
            n_parents += u.iter().filter(|x| x.as_str() != ref_allele && x.as_str() == alt).count();
        }
        let r = match (found_child, n_parents) {
            (true, 0) => "de_novo_alt",
            (true, 2) => "in_child_and_both_parents",
            (true, 1) => "in_child_and_one_parent",
            (false, 1) => "only_in_one_parent",
            (false, 2) => "only_in_both_parents",
            _ => "not_found",
        };
        // `$result ne 'de_novo_alt' || $result ne 'not_found'` always holds
        self.full.then_some(r)
    }

    fn report_for(&self, fam: &str, r: &str, line: &Hash, p: &Pctx, child: Option<&str>) -> Result<(), String> {
        let d = &self.report_dir;
        match r {
            "de_novo_alt" => self.write_report(&format!("{d}/{fam}_variants_de_novo.txt"), line, p, child),
            "in_child_and_both_parents" => self.write_report(&format!("{d}/{fam}_variants_child_and_both_parents.txt"), line, p, None),
            "only_in_both_parents" => self.write_report(&format!("{d}/{fam}_variants_both_parents.txt"), line, p, None),
            _ => Ok(()),
        }
    }

    fn run_inner(&self, p: &Pctx, line: &Hash) -> Result<Option<String>, String> {
        let zyg: Vec<String> = match line.get("ZYG") {
            Some(V::L(l)) if !l.is_empty() => l.clone(),
            Some(V::S(s)) if crate::perl::truthy(Some(s)) => vec![s.clone()],
            _ => return Ok(None),
        };
        let mut alleles = p.vf.allele_string.split('/');
        let ref_allele = alleles.next().unwrap_or("").to_string();
        let n_alt = alleles.count();
        let alt = p.a.allele.clone();
        // family -> (child, parents)
        let mut list: HashMap<&str, (Option<String>, Option<Vec<String>>)> = HashMap::new();
        for gi in &zyg {
            let mut it = gi.split(':');
            let ind = it.next().unwrap_or("");
            let geno = it.next().unwrap_or("");
            let Some(l) = self.linkage.get(ind) else {
                return Err(format!(
                    "ERROR: VCF and PED individuals do not match. Please check the individual IDs in PED file: {}\n",
                    self.ind_order.join(",")
                ));
            };
            if geno == "HOM" || geno == "HET" {
                let e = list.entry(l.family.as_str()).or_default();
                if l.has_parents {
                    e.0 = Some(gi.clone());
                } else {
                    e.1.get_or_insert_with(Vec::new).push(gi.clone());
                }
            }
        }
        let mut result: Vec<String> = Vec::new();
        for fam in &self.families {
            let (child, parents) = list.get(fam.as_str()).cloned().unwrap_or_default();
            let nkeys = usize::from(child.is_some()) + usize::from(parents.is_some());
            let parents_v = parents.clone().unwrap_or_default();
            let child_ind = child.as_deref().map(|c| c.split(':').next().unwrap_or("").to_string());
            if nkeys == 1 {
                if n_alt == 2 {
                    let r = self.multi_allelic(p, &ref_allele, &alt, child_ind.as_deref(), &parents_v);
                    if let Some(r) = r {
                        result.push(format!("{fam}:{r}"));
                        self.report_for(fam, r, line, p, child.as_deref())?;
                    }
                } else if child.is_some() {
                    result.push(format!("{fam}:de_novo_alt"));
                    self.report_for(fam, "de_novo_alt", line, p, child.as_deref())?;
                } else if parents_v.len() == 1 {
                    if self.full {
                        result.push(format!("{fam}:only_in_one_parent"));
                    }
                } else if self.full {
                    result.push(format!("{fam}:only_in_both_parents"));
                    self.report_for(fam, "only_in_both_parents", line, p, None)?;
                }
            } else if nkeys == 2 {
                let child_geno = child.as_deref().and_then(|c| c.split(':').nth(1)).unwrap_or("");
                let het = parents_v.iter().filter(|x| x.split(':').nth(1) == Some("HET")).count();
                let hom = parents_v.iter().filter(|x| x.split(':').nth(1) == Some("HOM")).count();
                let multi = |res: &mut Vec<String>| -> Result<(), String> {
                    if let Some(r) = self.multi_allelic(p, &ref_allele, &alt, child_ind.as_deref(), &parents_v) {
                        res.push(format!("{fam}:{r}"));
                        self.report_for(fam, r, line, p, child.as_deref())?;
                    }
                    Ok(())
                };
                if parents_v.len() == 2 {
                    if child_geno == "HET" && hom == 2 && n_alt == 1 {
                        result.push(format!("{fam}:de_novo_alt"));
                        self.report_for(fam, "de_novo_alt", line, p, child.as_deref())?;
                    } else if n_alt == 1 {
                        if self.full {
                            result.push(format!("{fam}:in_child_and_both_parents"));
                            self.report_for(fam, "in_child_and_both_parents", line, p, None)?;
                        }
                    } else {
                        multi(&mut result)?;
                    }
                } else if child_geno == "HOM" && het == 1 && n_alt == 1 {
                    if self.full {
                        result.push(format!("{fam}:in_child_hom_and_one_parent_het"));
                    }
                } else if n_alt == 1 {
                    if self.full {
                        result.push(format!("{fam}:in_child_and_one_parent"));
                    }
                } else {
                    multi(&mut result)?;
                }
            } else {
                result.push(format!("{fam}:not_found"));
            }
        }
        let fin = result.join("&");
        Ok((!fin.is_empty() && fin != "0").then_some(fin))
    }
}

impl Plugin for DeNovo {
    fn name(&self) -> &str {
        "DeNovo"
    }
    fn header(&self) -> Vec<(String, String)> {
        let t = if self.full {
            "De novo variants identified. The output includes the following flags: de_novo_alt - variant only found in the proband, only_in_one_parent - variant found in one parent, only_in_both_parents - variant found in both parents, in_child_and_one_parent - variant found in proband and one parent, in_child_hom_and_one_parent_het - variant found in proband (homozygous) and one parent (heterozygous), in_child_and_both_parents - variant found in proband and both parents, in_child_het_and_both_parents_hom - variant found in proband (heterozygous) and both parents (homozygous),not_found - variant not found in any sample"
        } else {
            "De novo variants identified. The output includes the following flags: de_novo_alt - variant only found in the proband, not_found - variant not found in any sample"
        };
        vec![("DeNovo".into(), t.into())]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn sequential(&self) -> bool {
        true
    }
    fn config_set(&self) -> Vec<(&'static str, String)> {
        vec![("individual_zyg", "all".into())]
    }
    fn run(&self, p: &Pctx, line: &Hash) -> Out {
        match self.run_inner(p, line) {
            Ok(Some(v)) => Out::one("DeNovo", v),
            Ok(None) => Out::none(),
            Err(e) => Out::Die(e),
        }
    }
}

// --------------------------------------------------------- MechPredict

struct MechPredict {
    data: HashMap<String, [Option<String>; 3]>,
}

fn mechpredict(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let mut h: HashMap<String, String> = HashMap::new();
    for p in &params {
        if let Some((k, v)) = p.split_once('=') {
            h.insert(k.to_string(), v.to_string());
        }
    }
    let Some(file) = h.get("file").filter(|f| crate::perl::truthy(Some(f))) else {
        return Err("Error: No data file supplied to MechPredict.\n".into());
    };
    let text = std::fs::read(file).map_err(|e| format!("Could not open file '{file}': {}", crate::perl::errno_text(&e)))?;
    let text = String::from_utf8_lossy(&text).into_owned();
    let mut data = HashMap::new();
    for line in text.split_inclusive('\n') {
        let line = line.strip_suffix('\n').unwrap_or(line);
        let f = crate::perl::split_drop_trailing(line, '\t');
        let g = |i: usize| f.get(i).map(|s| s.to_string());
        data.insert(g(0).unwrap_or_default(), [g(2), g(3), g(4)]);
    }
    Ok(Box::new(MechPredict { data }))
}

impl Plugin for MechPredict {
    fn name(&self) -> &str {
        "MechPredict"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("MechPredict_pDN".into(), "Probability that the gene is associated with a dominant-negative (DN) mechanism.".into()),
            ("MechPredict_pGOF".into(), "Probability that the gene is associated with a gain-of-function (GOF) mechanism.".into()),
            ("MechPredict_pLOF".into(), "Probability that the gene is associated with a loss-of-function (LOF) mechanism.".into()),
            ("MechPredict_prediction".into(), "The likely disease mechanism(s) predicted for this gene, if it is disease associated.".into()),
        ]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(t) = p.transcript() else { return Out::none() };
        let Some(sym) = t.symbol.as_deref().filter(|s| crate::perl::truthy(Some(s))) else { return Out::none() };
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let Some([dn, gof, lof]) = self.data.get(sym) else { return Out::none() };
        let n = |v: &Option<String>| v.as_deref().map(num).unwrap_or(0.0);
        let mut pred = String::new();
        if n(dn) >= 0.61 {
            pred.push_str("gene_predicted_as_associated_with_dominant_negative_mechanism, ");
        }
        if n(gof) >= 0.63 {
            pred.push_str("gene_predicted_as_associated_with_gain_of_function_mechanism, ");
        }
        if n(lof) >= 0.64 {
            pred.push_str("gene_predicted_as_associated_with_loss_of_function_mechanism, ");
        }
        if let Some(x) = pred.strip_suffix(", ") {
            pred = x.to_string();
        }
        if pred.is_empty() {
            pred = "no_conclusive_mechanism_predicted".into();
        }
        let v = |x: &Option<String>| x.clone().map(V::S).unwrap_or(V::Undef);
        Out::Fields(vec![
            ("MechPredict_pDN".into(), v(dn)),
            ("MechPredict_pGOF".into(), v(gof)),
            ("MechPredict_pLOF".into(), v(lof)),
            ("MechPredict_prediction".into(), V::S(pred)),
        ])
    }
}
