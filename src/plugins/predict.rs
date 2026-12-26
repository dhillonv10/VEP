//! Protein-function predictor plugins built on SIFT and PolyPhen-2:
//! Carol, Condel and FATHMM.

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::cache::PredMatrix;
use crate::of::{Hash, V};
use md5::Digest;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("Carol", carol), ("Condel", condel), ("FATHMM", fathmm), ("PolyPhen_SIFT", polyphen_sift)]
}

/// TranscriptVariationAllele::pep_allele_string
fn pep_allele_string(p: &Pctx) -> Option<String> {
    let (r, a) = p.peptides();
    let a = a.filter(|s| !s.is_empty())?;
    let r = r.filter(|s| !s.is_empty())?;
    Some(if r != a { format!("{r}/{a}") } else { a })
}

/// TranscriptVariationAllele::_protein_function_prediction(analysis):
/// (prediction, score) from the transcript's cached matrix.
pub(super) fn prediction(p: &Pctx, analysis: &str) -> Option<(String, f64)> {
    let pas = pep_allele_string(p)?;
    let b = pas.as_bytes();
    if !(b.len() == 3 && b[0].is_ascii_uppercase() && b[1] == b'/' && b[2].is_ascii_uppercase()) {
        return None;
    }
    let tr = p.transcript()?;
    let c = tr.cache.as_deref()?;
    let m = c.predictions.get(analysis)?;
    m.get(p.a.r.translation_start?, b[2] as char)
}

/// _protein_function_prediction against a given set of matrices.
fn prediction_in(p: &Pctx, preds: &HashMap<String, PredMatrix>, analysis: &str) -> Option<(String, f64)> {
    let pas = pep_allele_string(p)?;
    let b = pas.as_bytes();
    if !(b.len() == 3 && b[0].is_ascii_uppercase() && b[1] == b'/' && b[2].is_ascii_uppercase()) {
        return None;
    }
    preds.get(analysis)?.get(p.a.r.translation_start?, b[2] as char)
}

// ---------------------------------------------------- PolyPhen_SIFT

type Preds = Arc<HashMap<String, PredMatrix>>;

/// PolyPhen_SIFT: SIFT and PolyPhen-2 predictions from an SQLite file
/// keyed by the md5 of the translation.
struct PolyPhenSift {
    db: Mutex<rusqlite::Connection>,
    /// sift, polyphen (humvar) and humdiv modes: b, p, s or o
    sift: String,
    polyphen: String,
    humdiv: String,
    /// the transcripts whose cached predictions the plugin replaced
    replaced: Mutex<HashMap<String, Preds>>,
    by_md5: Mutex<HashMap<String, Preds>>,
    stateful: bool,
}

fn polyphen_sift(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let h = super::params_to_hash(&params).unwrap_or_default();
    let get = |k: &str| h.get(k).filter(|v| crate::perl::truthy(Some(v))).cloned();
    let species = cfg.s("species").filter(|s| crate::perl::truthy(Some(s))).unwrap_or("homo_sapiens").to_string();
    let dir = get("dir").or_else(|| cfg.s("dir").map(String::from)).unwrap_or_default();
    let db = get("db").unwrap_or_else(|| format!("{dir}/{species}.PolyPhen_SIFT.db"));
    if get("create_db").is_some() {
        if std::path::Path::new(&db).exists() {
            return Err(format!("ERROR: DB file {db} already exists - remove and re-run to overwrite\n"));
        }
        let _c = rusqlite::Connection::open(&db).map_err(|e| super::sqlplug::sqlite_msg(&e))?;
        // the variation adaptor comes from the registry, which knows no
        // species offline
        eprintln!(
            "\n-------------------- WARNING ----------------------\nMSG: {species} is not a valid species name (check DB and API version)\nFILE: Bio/EnsEMBL/Registry.pm LINE: 1324\nCALLED BY: Bio/EnsEMBL/Registry.pm  LINE: 1099\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------",
            crate::runner::localtime_string(),
            crate::of::API_VERSION
        );
        return Err(format!(
            "\n-------------------- EXCEPTION --------------------\nMSG: Can not find internal name for species '{species}'\nSTACK Bio::EnsEMBL::Registry::get_adaptor\nSTACK PolyPhen_SIFT::new\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
            crate::runner::localtime_string(),
            crate::of::API_VERSION
        ));
    }
    if !std::path::Path::new(&db).exists() {
        return Err(format!("ERROR: DB file {db} not found - you need to download or create it first, see documentation in plugin file\n"));
    }
    let conn = rusqlite::Connection::open(&db).map_err(|e| super::sqlplug::sqlite_msg(&e))?;
    let mode = |k: &str| get(k).unwrap_or_else(|| "b".into());
    Ok(Box::new(PolyPhenSift {
        db: Mutex::new(conn),
        sift: mode("sift"),
        polyphen: mode("polyphen"),
        humdiv: mode("humdiv"),
        replaced: Mutex::new(HashMap::new()),
        by_md5: Mutex::new(HashMap::new()),
        stateful: cfg.on("cache") || cfg.s("sift").is_some() || cfg.s("polyphen").is_some(),
    }))
}

impl PolyPhenSift {
    fn fetch(&self, md5: &str) -> Preds {
        if let Some(d) = self.by_md5.lock().unwrap().get(md5) {
            return d.clone();
        }
        let mut data = HashMap::new();
        let db = self.db.lock().unwrap();
        if let Ok(mut st) = db.prepare("SELECT md5, analysis, matrix FROM predictions WHERE md5 = ?") {
            if let Ok(mut q) = st.query([md5]) {
                while let Ok(Some(r)) = q.next() {
                    let an = match r.get::<_, rusqlite::types::Value>(1) {
                        Ok(v) => super::sqlplug::perl_value(&v).unwrap_or_default(),
                        Err(_) => continue,
                    };
                    if !an.to_ascii_lowercase().contains("sift") && !an.to_ascii_lowercase().contains("polyphen") {
                        continue;
                    }
                    let blob = match r.get_ref(2) {
                        Ok(rusqlite::types::ValueRef::Blob(b)) | Ok(rusqlite::types::ValueRef::Text(b)) => b.to_vec(),
                        _ => vec![],
                    };
                    let sup = an.split('_').next().unwrap_or("").to_string();
                    data.insert(an, PredMatrix::new(sup, blob));
                }
            }
        }
        let d = Arc::new(data);
        self.by_md5.lock().unwrap().insert(md5.to_string(), d.clone());
        d
    }
}

impl Plugin for PolyPhenSift {
    fn name(&self) -> &str {
        "PolyPhen_SIFT"
    }
    fn header(&self) -> Vec<(String, String)> {
        let mut h = Vec::new();
        let on = |m: &str, c: &str| m == "b" || m == c;
        for (mode, key, what) in [(&self.humdiv, "PolyPhen_humdiv", "PolyPhen humdiv"), (&self.polyphen, "PolyPhen_humvar", "PolyPhen humvar"), (&self.sift, "SIFT", "SIFT")] {
            if on(mode, "s") {
                h.push((format!("{key}_score"), format!("{what} score from PolyPhen_SIFT plugin")));
            }
            if on(mode, "p") {
                h.push((format!("{key}_pred"), format!("{what} prediction from PolyPhen_SIFT plugin")));
            }
        }
        h
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Transcript"]
    }
    fn sequential(&self) -> bool {
        // replacing a transcript's cached predictions affects the variants
        // after it
        self.stateful
    }
    fn replaced_predictions(&self, tr_id: &str) -> Option<Preds> {
        self.replaced.lock().unwrap().get(tr_id).cloned()
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if self.sift == "o" && self.polyphen == "o" && self.humdiv == "o" {
            return Out::none();
        }
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let (Some(tr), Some((c, ti))) = (p.transcript(), p.tr) else { return Out::none() };
        let replaced = self.replaced.lock().unwrap().get(&tr.id).cloned();
        let empty = HashMap::new();
        // the transcript's protein_function_predictions as they stand
        let cur: Option<&HashMap<String, PredMatrix>> = match &replaced {
            Some(r) => Some(r),
            None => tr.cache.as_deref().map(|c| &c.predictions),
        };
        // values this allele computed (and kept) before: VEP's own SIFT and
        // PolyPhen columns, then the plugin's check
        let mut kept: HashMap<&str, Option<(String, f64)>> = HashMap::new();
        let curm = cur.unwrap_or(&empty);
        if p.oc.sift.is_some() {
            kept.insert("sift", prediction_in(p, curm, "sift"));
        }
        let vep_pa = format!("polyphen_{}", p.oc.polyphen_analysis);
        if p.oc.polyphen.is_some() {
            kept.insert(if vep_pa == "polyphen_humdiv" { "polyphen_humdiv" } else { "polyphen_humvar" }, prediction_in(p, curm, &vep_pa));
        }
        let mut use_cur = false;
        if cur.is_some() {
            let s = kept.entry("sift").or_insert_with(|| prediction_in(p, curm, "sift")).is_some();
            if s {
                let pv = kept.entry("polyphen_humvar").or_insert_with(|| prediction_in(p, curm, "polyphen_humvar")).is_some();
                use_cur = pv;
            }
        }
        let fin: Preds = if use_cur {
            Arc::new(curm.clone())
        } else {
            let pep = tr.cache.as_deref().and_then(|c| c.peptide.clone()).filter(|s| !s.is_empty()).or_else(|| c.tr_seqs(ti).peptide.clone());
            let Some(pep) = pep.filter(|s| !s.is_empty()) else { return Out::none() };
            let md5 = format!("{:x}", md5::Md5::digest(pep.as_bytes()));
            let d = self.fetch(&md5);
            self.replaced.lock().unwrap().insert(tr.id.clone(), d.clone());
            d
        };
        let mut out = Vec::new();
        for (tool, analysis, mode) in [("SIFT", "sift", &self.sift), ("PolyPhen_humdiv", "polyphen_humdiv", &self.humdiv), ("PolyPhen_humvar", "polyphen_humvar", &self.polyphen)] {
            let want_p = mode == "b" || mode == "p";
            let want_s = mode == "b" || mode == "s";
            if !want_p && !want_s {
                continue;
            }
            // a kept value stands; an undefined one is computed again
            let v = match kept.get(analysis) {
                Some(Some(v)) => Some(v.clone()),
                _ => prediction_in(p, &fin, analysis),
            };
            let Some((pred, score)) = v else { continue };
            if want_p && !pred.is_empty() {
                let pred = pred.split_whitespace().collect::<Vec<_>>().join("_").replace("_-_", "_");
                out.push((format!("{tool}_pred"), V::S(pred)));
            }
            if want_s {
                out.push((format!("{tool}_score"), V::S(crate::perl::fmt_num(score))));
            }
        }
        Out::Fields(out)
    }
}

// ------------------------------------------------------- normal CDF

/// DCDFLIB cumnor (W. J. Cody's ANORM): (cum, ccum).
pub(crate) fn cumnor(arg: f64) -> (f64, f64) {
    const A: [f64; 5] = [2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, 0.065682337918207449113];
    const B: [f64; 4] = [47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956];
    const C: [f64; 9] = [
        0.39894151208813466764,
        8.8831497943883759412,
        93.506656132177855979,
        597.27027639480026226,
        2494.5375852903726711,
        6848.1904505362823326,
        11602.651437647350124,
        9842.7148383839780218,
        1.0765576773720192317e-8,
    ];
    const D: [f64; 8] = [
        22.266688044328115691,
        235.38790178262499861,
        1519.377599407554805,
        6485.558298266760755,
        18615.571640885098091,
        34900.952721145977266,
        38912.003286093271411,
        19685.429676859990727,
    ];
    const P: [f64; 6] = [0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466, 2.9112874951168792e-5, 0.02307344176494017303];
    const Q: [f64; 5] = [1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244, 7.29751555083966205e-5];
    const SIXTEN: f64 = 1.6;
    const SQRPI: f64 = 0.39894228040143267794;
    const THRSH: f64 = 0.66291;
    const ROOT32: f64 = 5.656854248;
    let eps = f64::EPSILON * 0.5;
    let min = f64::MIN_POSITIVE;
    let x = arg;
    let y = x.abs();
    let (mut result, mut ccum);
    if y <= THRSH {
        let xsq = if y > eps { x * x } else { 0.0 };
        let mut xnum = A[4] * xsq;
        let mut xden = xsq;
        for i in 0..3 {
            xnum = (xnum + A[i]) * xsq;
            xden = (xden + B[i]) * xsq;
        }
        result = x * (xnum + A[3]) / (xden + B[3]);
        let temp = result;
        result = 0.5 + temp;
        ccum = 0.5 - temp;
    } else if y <= ROOT32 {
        let mut xnum = C[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        result = (xnum + C[7]) / (xden + D[7]);
        let xsq = (y * SIXTEN).trunc() / SIXTEN;
        let del = (y - xsq) * (y + xsq);
        result = (-xsq * xsq * 0.5).exp() * (-del * 0.5).exp() * result;
        ccum = 1.0 - result;
        if x > 0.0 {
            std::mem::swap(&mut result, &mut ccum);
        }
    } else {
        let xsq = 1.0 / (x * x);
        let mut xnum = P[5] * xsq;
        let mut xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        result = xsq * (xnum + P[4]) / (xden + Q[4]);
        result = (SQRPI - result) / y;
        let xsq = (x * SIXTEN).trunc() / SIXTEN;
        let del = (x - xsq) * (x + xsq);
        result = (-xsq * xsq * 0.5).exp() * (-del * 0.5).exp() * result;
        ccum = 1.0 - result;
        if x > 0.0 {
            std::mem::swap(&mut result, &mut ccum);
        }
    }
    if result < min {
        result = 0.0;
    }
    if ccum < min {
        ccum = 0.0;
    }
    (result, ccum)
}

/// Math::CDF::pnorm
pub(crate) fn pnorm(x: f64) -> f64 {
    cumnor(x).0
}

/// DCDFLIB stvaln
fn stvaln(p: f64) -> f64 {
    const XDEN: [f64; 5] = [0.993484626060e-1, 0.588581570495e0, 0.531103462366e0, 0.103537752850e0, 0.38560700634e-2];
    const XNUM: [f64; 5] = [-0.322232431088e0, -1.000000000000e0, -0.342242088547e0, -0.204231210245e-1, -0.453642210148e-4];
    let devlpl = |a: &[f64; 5], x: f64| a.iter().rev().fold(0.0, |t, &c| c + t * x);
    let (sign, z) = if p <= 0.5 { (-1.0, p) } else { (1.0, 1.0 - p) };
    let y = (-2.0 * z.ln()).sqrt();
    sign * (y + devlpl(&XNUM, y) / devlpl(&XDEN, y))
}

/// Math::CDF::qnorm (DCDFLIB dinvnr by Newton iteration)
pub(crate) fn qnorm(p: f64) -> f64 {
    let q = 1.0 - p;
    let pp = p.min(q);
    let strtx = stvaln(pp);
    let mut xcur = strtx;
    for _ in 0..100 {
        let (cum, _) = cumnor(xcur);
        let dx = (cum - pp) / (0.3989422804014326 * (-0.5 * xcur * xcur).exp());
        xcur -= dx;
        if (dx / xcur).abs() < 1.0e-13 {
            return if p <= q { xcur } else { -xcur };
        }
    }
    if p <= q { strtx } else { -strtx }
}

// ------------------------------------------------------------------ Carol

struct Carol {
    mode: Option<String>,
}

fn carol(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    Ok(Box::new(Carol { mode: params.first().cloned() }))
}

fn compute_carol(pph: Option<f64>, sift: Option<f64>) -> Option<(&'static str, f64)> {
    let pph = pph.map(|s| if s == 1.0 { 0.999 } else if s == 0.0 { 0.0001 } else { s });
    let sift = sift.map(|s| 1.0 - s).map(|s| if s == 1.0 { 0.999 } else if s == 0.0 { 0.0001 } else { s });
    let score = match (pph, sift) {
        (Some(p), Some(s)) => {
            let pw = (1.0 / (1.0 - p)).ln();
            let sw = (1.0 / (1.0 - s)).ln();
            let pz = -qnorm(p);
            let sz = -qnorm(s);
            let num = pw * pz + sw * sz;
            let den = (pw * pw + sw * sw).sqrt();
            1.0 - pnorm(num / den)
        }
        (Some(p), None) => p,
        (None, s) => s?,
    };
    Some((if score < 0.98 { "Neutral" } else { "Deleterious" }, score))
}

impl Plugin for Carol {
    fn name(&self) -> &str {
        "Carol"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("CAROL".into(), "Combined Annotation scoRing toOL prediction".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let pph = prediction(p, "polyphen_humvar");
        let pph_score = match &pph {
            Some((pred, s)) if crate::perl::truthy(Some(pred)) => (pred != "unknown").then_some(*s),
            _ => None,
        };
        let sift_score = prediction(p, "sift").map(|x| x.1);
        let Some((pred, score)) = compute_carol(pph_score, sift_score) else { return Out::none() };
        let score = format!("{score:.3}");
        let mut r = format!("{pred}({score})");
        if let Some(m) = &self.mode {
            let l = m.to_ascii_lowercase();
            if l.starts_with('p') {
                r = pred.to_string();
            }
            if l.starts_with('s') {
                r = score;
            }
        }
        Out::one("CAROL", r)
    }
}

// ----------------------------------------------------------------- Condel

const CONDEL_SIFT: &str = include_str!("../data/condel/sift.data");
const CONDEL_POLYPHEN: &str = include_str!("../data/condel/polyphen.data");
const CONDEL_CONF: &str = include_str!("../data/condel/condel_SP.conf");

struct Condel {
    output: String,
    v2: bool,
    conf: HashMap<String, f64>,
    /// tool -> score -> (tp, tn)
    sift: HashMap<String, (f64, f64)>,
    polyphen: HashMap<String, (f64, f64)>,
}

fn method_dist(text: &str) -> HashMap<String, (f64, f64)> {
    let re = regex::Regex::new(r"(\S+)\s+(\S+)\s+(\S+)").unwrap();
    let mut m = HashMap::new();
    for l in text.split_inclusive('\n') {
        if let Some(c) = re.captures(l) {
            m.insert(c[1].to_string(), (crate::perl::num(&c[2]), crate::perl::num(&c[3])));
        }
    }
    m
}

fn condel(_cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    let output = params.get(1).filter(|s| crate::perl::truthy(Some(s))).cloned().unwrap_or_else(|| "b".into());
    let version = params.get(2).filter(|s| crate::perl::truthy(Some(s))).cloned().unwrap_or_else(|| "2".into());
    // the bundled config/Condel/config unless a config directory is given
    let dir = params.first().filter(|d| crate::perl::truthy(Some(d)) && std::path::Path::new(d).is_dir()).cloned();
    let conf_text = match &dir {
        Some(d) => {
            let f = format!("{d}/condel_SP.conf");
            std::fs::read(&f).map(|b| String::from_utf8_lossy(&b).into_owned()).map_err(|_| format!("Could not open {f}"))?
        }
        None => CONDEL_CONF.to_string(),
    };
    let re_dir = regex::Regex::new(r"condel\.dir='(\S+)'").unwrap();
    let re_cut = regex::Regex::new(r"(cutoff\.HumVar\.\w+)='(\S+)'").unwrap();
    let re_max = regex::Regex::new(r"(max\.HumVar\.\w+)='(\S+)'").unwrap();
    let mut conf = HashMap::new();
    // None: the bundled data
    let mut data_dir: Option<Option<String>> = None;
    let mut safe = 0;
    for l in conf_text.split_inclusive('\n') {
        if let Some(c) = re_dir.captures(l) {
            let d = c[1].to_string();
            if d == "path/to/config/Condel/" {
                data_dir = Some(None);
                safe += 1;
            } else {
                if std::path::Path::new(&d).is_dir() {
                    safe += 1;
                }
                data_dir = Some(Some(d));
            }
        } else if let Some(c) = re_cut.captures(l).or_else(|| re_max.captures(l)) {
            conf.insert(c[1].to_string(), crate::perl::num(&c[2]));
            safe += 1;
        }
    }
    if safe < 3 {
        return Err("Malformed config file!!!\n\n".into());
    }
    let read = |name: &str, bundled: &str| match &data_dir {
        Some(Some(d)) => std::fs::read(format!("{d}/methdist/{name}")).map(|b| String::from_utf8_lossy(&b).into_owned()).unwrap_or_default(),
        _ => bundled.to_string(),
    };
    let sift = method_dist(&read("sift.data", CONDEL_SIFT));
    let polyphen = method_dist(&read("polyphen.data", CONDEL_POLYPHEN));
    Ok(Box::new(Condel { output, v2: crate::perl::num(&version) == 2.0, conf, sift, polyphen }))
}

/// sprintf("%.3f", x) read back as a number
fn r3(x: f64) -> f64 {
    format!("{x:.3}").parse().unwrap_or(0.0)
}

impl Condel {
    fn compute(&self, sift: f64, pph: f64) -> (Option<&'static str>, f64) {
        let c = |k: &str| self.conf.get(k).copied().unwrap_or(0.0);
        let (ss, ps) = (format!("{sift:.3}"), format!("{pph:.3}"));
        let (sift, pph) = (r3(sift), r3(pph));
        let st = self.sift.get(&ss).copied().unwrap_or((0.0, 0.0));
        let pt = self.polyphen.get(&ps).copied().unwrap_or((0.0, 0.0));
        let mut base = 0.0;
        let mut int = 0.0;
        let w = if sift <= c("cutoff.HumVar.sift") { st.1 } else { st.0 };
        int += r3((1.0 - sift / c("max.HumVar.sift")) * (1.0 - w));
        base += if self.v2 { 1.0 } else { 1.0 - w };
        let w = if pph >= c("cutoff.HumVar.polyphen") { pt.1 } else { pt.0 };
        int += r3(pph / c("max.HumVar.polyphen") * (1.0 - w));
        base += if self.v2 { 1.0 } else { 1.0 - w };
        let mut class = None;
        let int = if base == 0.0 {
            class = Some("not_computable_was");
            -1.0
        } else {
            r3(int / base)
        };
        if int >= 0.469 {
            class = Some("deleterious");
        } else if (0.0..0.469).contains(&int) {
            class = Some("neutral");
        }
        (class, int)
    }
}

impl Plugin for Condel {
    fn name(&self) -> &str {
        "Condel"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("Condel".into(), "Consensus deleteriousness score for an amino acid substitution based on SIFT and PolyPhen-2".into())]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let pph = prediction(p, "polyphen_humvar");
        let sift = prediction(p, "sift");
        let (Some((pph_pred, pph_score)), Some((_, sift_score))) = (pph, sift) else { return Out::none() };
        if pph_pred == "unknown" {
            return Out::none();
        }
        let (class, score) = self.compute(sift_score, pph_score);
        let score = format!("{score:.3}");
        let class = class.unwrap_or("");
        let mut out = format!("{class}({score})");
        if self.output.starts_with('p') {
            out = class.to_string();
        }
        if self.output.starts_with('s') {
            out = score;
        }
        Out::one("Condel", out)
    }
}

// ----------------------------------------------------------------- FATHMM

struct Fathmm {
    command: String,
    tmpdir: String,
}

fn fathmm(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    // single-quoted in the Perl source: "\n" stays literal
    let Some(command) = params.first().cloned() else {
        return Err(r#"ERROR: No FATHMM command specified. Specify path to FATHMM with e.g. --plugin FATHMM,"python2 /path/to/fathmm/fathmm.py"\n"#.into());
    };
    if !regex::Regex::new(r"python2.+fathmm\.py").unwrap().is_match(&command) {
        return Err(r#"ERROR: Your FATHMM command does not look correct; it should looks something like "python2 /path/to/fathmm/fathmm.py"\n"#.into());
    }
    let tmpdir = cfg.s("tmpdir").unwrap_or("/tmp").to_string();
    if !std::path::Path::new(&tmpdir).is_dir() {
        return Err(format!(r"ERROR: Temporary directory {tmpdir} not found - specify an existing directory with --tmpdir [dir]\n"));
    }
    Ok(Box::new(Fathmm { command, tmpdir }))
}

impl Plugin for Fathmm {
    fn name(&self) -> &str {
        "FATHMM"
    }
    fn header(&self) -> Vec<(String, String)> {
        vec![("FATHMM".into(), "FATHMM prediction (score)".into())]
    }
    fn sequential(&self) -> bool {
        // one pair of temporary files per process
        true
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if !p.has_term("missense_variant") {
            return Out::none();
        }
        let Some(tr) = p.transcript() else { return Out::none() };
        // `$command =~ m/(\s.+)\/.+/` keeps the last match's directory
        let dir = regex::Regex::new(r"(\s.+)/.+").unwrap().captures(&self.command).map(|c| c[1].to_string()).unwrap_or_default();
        let pid = std::process::id();
        let fin = format!("{}/fathmm_{pid}.in", self.tmpdir);
        let fout = format!("{}/fatmm_{pid}.out", self.tmpdir);
        let protein = tr.coding.as_ref().and_then(|c| c.protein_id.clone()).unwrap_or_default();
        let aa_pos = p.a.r.translation_start.map(|x| x.to_string()).unwrap_or_default();
        let aa_change = pep_allele_string(p).unwrap_or_default().replacen('/', &aa_pos, 1);
        if protein.is_empty() || !regex::Regex::new(r"^[A-Z]\d+[A-Z]$").unwrap().is_match(&aa_change) {
            return Out::none();
        }
        if std::fs::write(&fin, format!("{protein} {aa_change}\n")).is_err() {
            return Out::Die(format!("ERROR: Could not write to file {fin}\n"));
        }
        let _ = std::process::Command::new("sh")
            .arg("-c")
            .arg(format!("cd {dir}; {} {fin} {fout};", self.command))
            .stderr(std::process::Stdio::inherit())
            .output();
        let Ok(text) = std::fs::read(&fout) else {
            return Out::Die(format!("ERROR: Could not read from file {fout}\n"));
        };
        let (mut pred, mut score) = (None, None);
        for l in String::from_utf8_lossy(&text).lines() {
            if l.starts_with('#') {
                continue;
            }
            let d: Vec<&str> = l.split_whitespace().collect();
            pred = d.get(4).map(|s| s.to_string());
            score = d.get(5).map(|s| s.to_string());
        }
        let _ = std::fs::remove_file(&fin);
        let _ = std::fs::remove_file(&fout);
        match (pred, score) {
            (Some(p), Some(s)) if crate::perl::truthy(Some(&p)) && crate::perl::truthy(Some(&s)) => Out::one("FATHMM", format!("{p}({s})")),
            _ => Out::none(),
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn normal_cdf() {
        for &(x, p) in &[(0.0, 0.5), (1.0, 0.8413447460685429), (-1.96, 0.024997895148220435), (3.0, 0.9986501019683699), (-7.0, 1.279812543885835e-12)] {
            assert!((super::pnorm(x) - p).abs() < 1e-15 * p.max(1e-3), "{x}");
        }
        for &p in &[0.0001, 0.025, 0.3, 0.5, 0.8, 0.999] {
            assert!((super::pnorm(super::qnorm(p)) - p).abs() < 1e-12, "{p}");
        }
    }
}
