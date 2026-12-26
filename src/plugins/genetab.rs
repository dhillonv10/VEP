//! Gene-keyed table plugins: DosageSensitivity.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::of::{Hash, V};
use std::collections::HashMap;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("DosageSensitivity", dosage_sensitivity)]
}

/// Perl's -B file test on the first block: empty files and those holding a
/// NUL, or more than a third of odd bytes, are binary.
pub(crate) fn perl_is_binary(path: &str) -> bool {
    use std::io::Read;
    let Ok(mut f) = std::fs::File::open(path) else { return false };
    let mut buf = vec![0u8; 512];
    let n = f.read(&mut buf).unwrap_or(0);
    let b = &buf[..n];
    if b.is_empty() {
        return true;
    }
    if b.contains(&0) {
        return true;
    }
    if std::str::from_utf8(b).is_ok() && b.iter().any(|&c| c >= 0x80) {
        return false;
    }
    let odd = b.iter().filter(|&&c| !(32..127).contains(&c) && !matches!(c, b'\n' | b'\r' | b'\t' | 8 | 12 | 27)).count();
    odd * 3 > b.len()
}

/// Bio::EnsEMBL::VEP::Utils::get_compressed_filehandle: the lines of a
/// gzip file read through PerlIO::gzip, which stops after the first
/// member (so a bgzipped file yields only its first block).
pub(crate) fn compressed_lines(file: &str) -> Result<Vec<String>, String> {
    use std::io::Read;
    if file.is_empty() {
        return Err("ERROR: No file given\n".into());
    }
    if !std::path::Path::new(file).exists() {
        return Err(format!("ERROR: File {file} does not exist\n"));
    }
    if !perl_is_binary(file) {
        return Err(format!("ERROR: File {file} does not look like a binary file\n"));
    }
    let f = std::fs::File::open(file).map_err(|e| format!("ERROR: {}", crate::perl::errno_text(&e)))?;
    let mut s = Vec::new();
    let _ = flate2::read::GzDecoder::new(std::io::BufReader::new(f)).read_to_end(&mut s);
    let text = String::from_utf8_lossy(&s);
    let mut lines: Vec<String> = text.split_inclusive('\n').map(|l| l.strip_suffix('\n').unwrap_or(l).to_string()).collect();
    if lines.last().is_some_and(|l| l.is_empty()) {
        lines.pop();
    }
    Ok(lines)
}

/// The package a plugin's `$tva->transcript` call dies in for alleles
/// without a transcript.
pub(crate) fn no_transcript_pkg(p: &Pctx) -> Option<&'static str> {
    if p.transcript().is_some() {
        return None;
    }
    Some(match (p.vf.is_sv(), p.a.reg.is_some()) {
        (true, true) => "StructuralVariationOverlapAllele",
        (true, false) => "IntergenicStructuralVariationAllele",
        (false, true) => "RegulatoryFeatureVariationAllele",
        (false, false) => "IntergenicVariationAllele",
    })
}

pub(crate) fn transcript_die(pkg: &str) -> Out {
    Out::Die(format!("Can't locate object method \"transcript\" via package \"Bio::EnsEMBL::Variation::{pkg}\""))
}

// ----------------------------------------------------- DosageSensitivity

const REMAP: &[(&str, &str)] = &[
    ("ENSG00000235478", "AC006946.15"),
    ("ENSG00000218672", "AC008060.7"),
    ("ENSG00000177340", "AC024940.1"),
    ("ENSG00000222007", "AC064874.1"),
    ("ENSG00000228919", "AC097381.1"),
    ("ENSG00000268218", "AC137932.1"),
    ("ENSG00000267270", "AC139100.2"),
    ("ENSG00000245317", "CTC-241N9.1"),
    ("ENSG00000264278", "RP11-162A12.2"),
    ("ENSG00000272297", "RP11-215A19.2"),
    ("ENSG00000271949", "RP11-302M6.4"),
    ("ENSG00000204398", "RP11-65D24.2"),
    ("ENSG00000267127", "RP11-795F19.5"),
    ("ENSG00000259658", "RP11-89K11.1"),
];

struct DosageSensitivity {
    cover: bool,
    /// gene -> (pHaplo, pTriplo)
    m: HashMap<String, (Option<String>, Option<String>)>,
}

fn dosage_sensitivity(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = super::params_to_hash(&params)?;
    let Some(file) = h.get("file") else {
        return Err("ERROR: file must be specified, such as file=/FULL_PATH_TO/dosage_sensitivity_scores.tsv.gz\n".into());
    };
    let cover = h.get("cover").map(String::as_str) == Some("1");
    let mut m = HashMap::new();
    for l in compressed_lines(file)? {
        // `($gene, $pHaplo, $pTriplo) = split /\t/` (LIMIT 4)
        let mut it = l.splitn(4, '\t');
        let Some(gene) = it.next() else { continue };
        if gene.starts_with('#') {
            continue;
        }
        let ph = it.next().map(String::from);
        let pt = it.next().map(String::from);
        m.insert(gene.to_string(), (ph, pt));
    }
    Ok(Box::new(DosageSensitivity { cover, m }))
}

impl Plugin for DosageSensitivity {
    fn name(&self) -> &str {
        "DosageSensitivity"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![
            ("pHaplo".into(), "Probability of haploinsufficiency (deletion intolerance) of the affected gene".into()),
            ("pTriplo".into(), "Probability of triplosensitivity (duplication intolerance) of the affected gene".into()),
        ]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature"]
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["VariationFeature", "StructuralVariationFeature"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if let Some(pkg) = no_transcript_pkg(p) {
            return transcript_die(pkg);
        }
        let tr = p.transcript().unwrap();
        let mut gene = tr.symbol.clone().filter(|g| self.m.contains_key(g));
        if gene.is_none() {
            let gid = tr.gene_id.as_deref().unwrap_or("");
            gene = REMAP.iter().find(|(k, _)| *k == gid).map(|(_, v)| v.to_string()).or(tr.symbol.clone());
        }
        let Some(gene) = gene else { return Out::none() };
        if self.cover && !(p.vf.start <= tr.start && p.vf.end >= tr.end) {
            return Out::none();
        }
        match self.m.get(&gene) {
            Some((ph, pt)) => {
                let v = |x: &Option<String>| x.clone().map(V::S).unwrap_or(V::Undef);
                Out::Fields(vec![("pHaplo".into(), v(ph)), ("pTriplo".into(), v(pt))])
            }
            None => Out::none(),
        }
    }
}
