//! Run statistics (Bio::EnsEMBL::VEP::Stats): counters collected while
//! writing output, and the text / HTML summary files.

use crate::constants::consequence_colour;
use crate::effects::Csq;
use crate::of::{Ann, ChromCtx, Hash, V};
use crate::variant::Vf;
use std::collections::{BTreeMap, HashMap, HashSet};

#[derive(Default, Clone, Debug)]
pub struct Stats {
    pub var_count: u64,
    pub existing: Option<u64>,
    pub chr: HashMap<String, HashMap<i64, u64>>,
    pub var_cons: HashMap<String, u64>,
    pub classes: HashMap<String, u64>,
    pub allele_changes: HashMap<String, u64>,
    pub consequences: HashMap<String, u64>,
    pub transcripts: HashSet<String>,
    /// Feature of every RegulatoryFeature line
    pub regfeats: HashSet<String>,
    pub genes: HashSet<String>,
    pub protein_pos: HashMap<i64, u64>,
    pub filtered_variants: u64,
    pub sift: HashMap<String, u64>,
    pub polyphen: HashMap<String, u64>,
}

impl Stats {
    pub fn merge(&mut self, o: Stats) {
        self.var_count += o.var_count;
        if let Some(e) = o.existing {
            *self.existing.get_or_insert(0) += e;
        }
        for (c, m) in o.chr {
            let t = self.chr.entry(c).or_default();
            for (k, v) in m {
                *t.entry(k).or_default() += v;
            }
        }
        let add = |a: &mut HashMap<String, u64>, b: HashMap<String, u64>| {
            for (k, v) in b {
                *a.entry(k).or_default() += v;
            }
        };
        add(&mut self.var_cons, o.var_cons);
        add(&mut self.classes, o.classes);
        add(&mut self.allele_changes, o.allele_changes);
        add(&mut self.consequences, o.consequences);
        add(&mut self.sift, o.sift);
        add(&mut self.polyphen, o.polyphen);
        self.transcripts.extend(o.transcripts);
        self.regfeats.extend(o.regfeats);
        self.genes.extend(o.genes);
        for (k, v) in o.protein_pos {
            *self.protein_pos.entry(k).or_default() += v;
        }
        self.filtered_variants += o.filtered_variants;
    }

    /// log_VariationFeature. `display_consequence` is the VF's most severe
    /// SO term over all of its overlaps.
    pub fn log_vf_cons(&mut self, vf: &Vf, display_consequence: &str) {
        self.var_count += 1;
        let bin = 1_000_000 * (vf.start / 1_000_000);
        *self.chr.entry(vf.chr.clone()).or_default().entry(bin).or_default() += 1;
        *self.var_cons.entry(display_consequence.to_string()).or_default() += 1;
        // known variants: $vf->{existing} exists once a match was pushed
        if vf.existing.as_ref().is_some_and(|e| !e.is_empty()) {
            *self.existing.get_or_insert(0) += 1;
        }
        let so = vf.class_so_term();
        if !so.is_empty() {
            *self.classes.entry(so.clone()).or_default() += 1;
            if so == "SNV" {
                let mut a = vf.allele_string.split('/');
                let r = a.next().unwrap_or("");
                for x in a {
                    *self.allele_changes.entry(format!("{r}/{x}")).or_default() += 1;
                }
            }
        }
    }

    pub fn log_vf(&mut self, _vf: &Vf, _h: &Hash) {}

    pub fn log_sift_polyphen(&mut self, tool: &str, pred: &str) {
        let m = if tool == "SIFT" { &mut self.sift } else { &mut self.polyphen };
        *m.entry(pred.to_string()).or_default() += 1;
    }

    /// log_VariationFeatureOverlapAllele
    /// `tl_start`: the translation start hgvs_protein left on the
    /// TranscriptVariation, when it ran.
    pub fn log_vfoa(&mut self, a: &Ann, h: &Hash, ctx: Option<&ChromCtx>, tl_start: Option<Option<i64>>) {
        if let Some(V::L(c)) = h.get("Consequence") {
            for t in c {
                *self.consequences.entry(t.clone()).or_default() += 1;
            }
        }
        if let (Some(V::S(ft)), Some(V::S(f))) = (h.get("Feature_type"), h.get("Feature")) {
            if ft == "Transcript" {
                self.transcripts.insert(f.clone());
            } else if ft == "RegulatoryFeature" && !f.is_empty() {
                self.regfeats.insert(f.clone());
            }
        }
        if let Some((ctx, ti)) = ctx.and_then(|c| c.at(a)) {
            if let Some(tp) = tl_start.unwrap_or(a.r.translation_start).filter(|&x| x != 0 && a.r.coding) {
                // the cached peptide when the transcript has one
                let cached = ctx.index.transcripts[ti].cache.as_ref().and_then(|c| c.peptide.as_ref()).map(|p| p.len());
                let plen = cached.unwrap_or_else(|| ctx.tr_seqs(ti).peptide.as_ref().map(|p| p.len()).unwrap_or(0)) as i64;
                if plen > 0 {
                    let bin = (10.0 * (tp as f64 / plen as f64)).trunc() as i64;
                    *self.protein_pos.entry(bin).or_default() += 1;
                }
            }
            let g = match h.get("Gene") {
                Some(v) => v.join(","),
                None => String::new(),
            };
            self.genes.insert(g);
        }
    }
}

/// A finished chart (generate_chart_data).
struct Chart {
    id: String,
    title: String,
    header: [String; 2],
    data: Vec<(String, String)>,
    typ: &'static str,
    height: Option<u32>,
    colours: Option<fn(&str) -> Option<&'static str>>,
    options: Option<String>,
    no_table: bool,
    no_link: bool,
}

pub struct RunInfo {
    pub species: String,
    pub command_opts: String,
    pub start_time: String,
    pub end_time: String,
    pub run_time: u64,
    pub input: String,
    pub output: String,
    pub sources: Vec<String>,
    pub lines_read: u64,
    pub chr_lengths: HashMap<String, i64>,
    pub sift: bool,
    pub polyphen: bool,
    pub regulatory: bool,
    pub version_data: Vec<(String, String)>,
}

fn ts_tv(change: &str) -> Option<&'static str> {
    match change {
        "A/G" | "G/A" | "C/T" | "T/C" => Some("Ts"),
        "A/C" | "C/A" | "G/T" | "T/G" | "A/T" | "T/A" | "C/G" | "G/C" => Some("Tv"),
        _ => None,
    }
}

fn cons_rank(t: &str) -> i64 {
    Csq::from_term(t).map(|c| c.rank() as i64).unwrap_or(0)
}

fn chr_key(s: &str) -> i64 {
    let t = s.replacen("chr", "", 1);
    if !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit()) {
        t.parse().unwrap_or(0)
    } else {
        t.bytes().next().map(|b| b as i64).unwrap_or(0)
    }
}

fn sort_value(m: &HashMap<String, u64>) -> Vec<(String, String)> {
    let mut v: Vec<(&String, &u64)> = m.iter().collect();
    v.sort_by(|a, b| a.1.cmp(b.1).then(a.0.cmp(b.0)));
    v.into_iter().map(|(k, n)| (k.clone(), n.to_string())).collect()
}

fn sort_rank(m: &HashMap<String, u64>) -> Vec<(String, String)> {
    let mut v: Vec<(&String, &u64)> = m.iter().collect();
    v.sort_by(|a, b| cons_rank(a.0).cmp(&cons_rank(b.0)).then(a.0.cmp(b.0)));
    v.into_iter().map(|(k, n)| (k.clone(), n.to_string())).collect()
}

fn sort_chr<T: ToString>(m: Vec<(String, T)>) -> Vec<(String, String)> {
    let mut v = m;
    v.sort_by(|a, b| chr_key(&a.0).cmp(&chr_key(&b.0)).then(a.0.cmp(&b.0)));
    v.into_iter().map(|(k, n)| (k, n.to_string())).collect()
}

/// Perl's numeric-or-string chromosome sort used for the per-chromosome charts.
fn chr_chart_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    let num = |s: &str| !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit());
    let digit_word = |s: &str| {
        let b = s.as_bytes();
        b.len() > 1 && b[0].is_ascii_digit() && (b[1].is_ascii_alphanumeric() || b[1] == b'_')
    };
    let leading_digits = |s: &str| s.as_bytes().first().is_some_and(|c| c.is_ascii_digit());
    if !num(a) || !leading_digits(b) || digit_word(a) || digit_word(b) {
        a.cmp(b)
    } else {
        let x: f64 = a.parse().unwrap_or(0.0);
        let y: f64 = b.bytes().take_while(|c| c.is_ascii_digit()).map(|c| c as char).collect::<String>().parse().unwrap_or(0.0);
        x.partial_cmp(&y).unwrap_or(std::cmp::Ordering::Equal)
    }
}

impl Stats {
    fn charts(&self, info: &RunInfo) -> Vec<Chart> {
        let mut charts = Vec::new();
        let pie = |id: &str, title: &str, h0: &str, data: Vec<(String, String)>, height: Option<u32>, colours: bool| Chart {
            id: id.into(),
            title: title.into(),
            header: [h0.into(), "Count".into()],
            data,
            typ: "pie",
            height,
            colours: if colours { Some(consequence_colour) } else { None },
            options: None,
            no_table: false,
            no_link: false,
        };
        charts.push(pie("var_class", "Variant classes", "Variant class", sort_value(&self.classes), Some(200), false));
        charts.push(pie("var_cons", "Consequences (most severe)", "Consequence type", sort_rank(&self.var_cons), None, true));
        charts.push(pie("consequences", "Consequences (all)", "Consequence type", sort_rank(&self.consequences), None, true));
        let coding: HashMap<String, u64> =
            self.consequences.iter().filter(|(k, _)| Csq::from_term(k).is_some_and(|c| c.is_coding())).map(|(k, v)| (k.clone(), *v)).collect();
        charts.push(pie("coding", "Coding consequences", "Consequence type", sort_rank(&coding), None, true));
        if info.sift {
            let mut c = pie("sift", "SIFT summary", "Prediction", sort_value(&self.sift), Some(200), false);
            c.colours = Some(sift_colour);
            charts.push(c);
        }
        if info.polyphen {
            let mut c = pie("polyphen", "PolyPhen summary", "Prediction", sort_value(&self.polyphen), Some(200), false);
            c.colours = Some(polyphen_colour);
            charts.push(c);
        }
        let mut totals: Vec<(String, u64)> = Vec::new();
        for (c, m) in &self.chr {
            totals.push((c.clone(), m.values().sum()));
        }
        if !totals.is_empty() {
            charts.push(Chart {
                id: "chr".into(),
                title: "Variants by chromosome".into(),
                header: ["Chromosome".into(), "Count".into()],
                data: sort_chr(totals),
                typ: "bar",
                height: None,
                colours: None,
                options: Some("{legend: {position: \"none\"}}".into()),
                no_table: false,
                no_link: false,
            });
        }
        let mut chrs: Vec<&String> = self.chr.keys().filter(|c| info.chr_lengths.get(*c).is_some_and(|l| *l > 0)).collect();
        chrs.sort_by(|a, b| chr_chart_cmp(a, b));
        for c in chrs {
            let len = info.chr_lengths[c];
            let m = &self.chr[c];
            let mut data = Vec::new();
            let mut s = 0i64;
            while s <= len {
                data.push(((s / 1_000_000).to_string(), m.get(&s).copied().unwrap_or(0)));
                s += 1_000_000;
            }
            let id = c.replace(['.', '-'], "_");
            charts.push(Chart {
                id: format!("chr_{id}"),
                title: format!("Distribution of variants on chromosome {c}"),
                header: ["Position (mb)".into(), "Count".into()],
                data: sort_chr(data),
                typ: "area",
                height: None,
                colours: None,
                options: Some("{hAxis: {title: \"Position (mb)\", textStyle: {fontSize: 8}}, legend: {position: \"none\"}}".into()),
                no_table: true,
                no_link: true,
            });
        }
        if !self.protein_pos.is_empty() {
            let mut pp = self.protein_pos.clone();
            if let Some(x) = pp.remove(&10) {
                *pp.entry(9).or_default() += x;
            }
            for i in 0..10 {
                pp.entry(i).or_default();
            }
            let data: Vec<(String, u64)> = pp.into_iter().map(|(k, v)| (format!("{}0-{}0%", k, k + 1), v)).collect();
            charts.push(Chart {
                id: "protein".into(),
                title: "Position in protein".into(),
                header: ["Position in protein (percentile)".into(), "Count".into()],
                data: sort_chr(data),
                typ: "bar",
                height: None,
                colours: None,
                options: Some("{hAxis: {title: \"Position in protein (percentile)\", textStyle: {fontSize: 10}}, legend: {position: \"none\"}}".into()),
                no_table: true,
                no_link: false,
            });
        }
        charts
    }

    fn run_stats(&self, info: &RunInfo) -> Vec<[String; 2]> {
        let mut v = vec![
            ["VEP version (API)".to_string(), format!(" {} ({})", crate::of::VEP_VERSION, crate::of::API_VERSION)],
            ["Annotation sources".into(), info.sources.join("; ")],
            ["Species".into(), info.species.clone()],
            ["Command line options".into(), format!("<pre>{}</pre>", info.command_opts)],
            ["Start time".into(), info.start_time.clone()],
            ["End time".into(), info.end_time.clone()],
            ["Run time".into(), format!("{} seconds", info.run_time)],
            ["Input file".into(), format!("<pre>{}</pre>", info.input)],
            ["Output file".into(), format!("<pre>{}</pre>", info.output)],
        ];
        v.insert(1, ["vep-rs version".into(), env!("CARGO_PKG_VERSION").into()]);
        v
    }

    fn general_stats(&self, info: &RunInfo) -> Vec<[String; 2]> {
        let existing = match self.existing {
            Some(e) => {
                let n = self.var_count;
                format!(
                    "{} ({:.1}) / {} ({:.1})",
                    n - e,
                    100.0 * ((n - e) as f64 / n as f64),
                    e,
                    100.0 * (e as f64 / n as f64)
                )
            }
            None => "-".into(),
        };
        vec![
            ["Lines of input read".into(), info.lines_read.to_string()],
            ["Variants processed".into(), self.var_count.to_string()],
            ["Variants filtered out".into(), self.filtered_variants.to_string()],
            ["Novel / existing variants".into(), existing],
            ["Overlapped genes".into(), self.genes.len().to_string()],
            ["Overlapped transcripts".into(), self.transcripts.len().to_string()],
            // $stats->{regulatoryfeature} || ($self->param('regulatory') ? 0 : '-')
            [
                "Overlapped regulatory features".into(),
                if !self.regfeats.is_empty() {
                    self.regfeats.len().to_string()
                } else if info.regulatory {
                    "0".into()
                } else {
                    "-".into()
                },
            ],
        ]
    }

    pub fn ts_tv(&self) -> BTreeMap<&'static str, u64> {
        let mut m = BTreeMap::new();
        for (k, v) in &self.allele_changes {
            if let Some(t) = ts_tv(k) {
                *m.entry(t).or_default() += v;
            }
        }
        m
    }

    pub fn dump_text(&self, info: &RunInfo) -> String {
        let strip = |s: &str| {
            let mut o = String::new();
            let mut in_tag = false;
            let b: Vec<char> = s.chars().collect();
            let mut i = 0;
            while i < b.len() {
                if b[i] == '<' && b[i + 1..].contains(&'>') && !in_tag {
                    // minimal match up to the next '>' with at least one char inside
                    if let Some(j) = b[i + 2..].iter().position(|c| *c == '>') {
                        i += j + 3;
                        continue;
                    }
                }
                o.push(b[i]);
                i += 1;
                in_tag = false;
            }
            o
        };
        let mut o = String::from("[VEP run statistics]\n");
        for r in self.run_stats(info) {
            o.push_str(&format!("{}\t{}\n", strip(&r[0]), strip(&r[1])));
        }
        o.push_str("\n[Data version]\n");
        if info.version_data.is_empty() {
            o.push_str("No data version information available.\n");
        } else {
            for (k, v) in &info.version_data {
                o.push_str(&format!("{k}\t{v}\n"));
            }
        }
        o.push_str("\n[General statistics]\n");
        for r in self.general_stats(info) {
            o.push_str(&format!("{}\t{}\n", r[0], r[1]));
        }
        for c in self.charts(info) {
            o.push_str(&format!("\n[{}]\n", c.title));
            for (k, v) in &c.data {
                o.push_str(&format!("{k}\t{v}\n"));
            }
        }
        o
    }

    pub fn dump_html(&self, info: &RunInfo) -> String {
        let charts = self.charts(info);
        let mut js = String::new();
        for c in &charts {
            let typ = {
                let mut t = c.typ.to_string();
                t[..1].make_ascii_uppercase();
                t
            };
            let mut options = c.options.clone();
            if let Some(col) = c.colours {
                let co = format!(
                    "slices: [{}]",
                    c.data.iter().map(|(k, _)| col(k).map(|x| format!("{{color: \"{x}\"}}")).unwrap_or_else(|| "{}".into())).collect::<Vec<_>>().join(", ")
                );
                options = Some(match options {
                    Some(o) if o.ends_with('}') => format!("{}, {co}}}", &o[..o.len() - 1]),
                    Some(o) => o,
                    None => format!("{{{co}}}"),
                });
            }
            let rows = c.data.iter().map(|(k, v)| format!("['{k}',{v}]")).collect::<Vec<_>>().join(",");
            let cid = format!("{}_{}", c.id, c.typ);
            js.push_str(&format!(
                "var {cid} = draw{typ}('{cid}', '{}', google.visualization.arrayToDataTable([['{}','{}'],{rows}]), {});\n",
                c.title,
                c.header[0],
                c.header[1],
                options.as_deref().unwrap_or("null")
            ));
            if !c.no_table {
                let tid = format!("{}_table", c.id);
                js.push_str(&format!(
                    "var {tid} = drawTable('{tid}', '{}', google.visualization.arrayToDataTable([['{}','{}'],{rows}]));\n",
                    c.title, c.header[0], c.header[1]
                ));
                js.push_str(&format!(
                    "\n          google.visualization.events.addListener({cid}, 'select', function() {{\n            {tid}.setSelection({cid}.getSelection());\n          }});\n          google.visualization.events.addListener({tid}, 'select', function() {{\n            {cid}.setSelection({tid}.getSelection());\n          }});\n        "
                ));
            }
        }
        let mut o = HTML_HEAD.replace("$js", &js);
        let mut links = vec![
            ("masthead".to_string(), "Top of page".to_string()),
            ("run_stats".into(), "VEP run statistics".into()),
            ("data_version".into(), "Data version".into()),
            ("gen_stats".into(), "General statistics".into()),
        ];
        for c in &charts {
            if !c.no_link {
                links.push((c.id.clone(), c.title.clone()));
            }
        }
        o.push_str("<div class=\"sidemenu\"><div class=\"sidemenu_head\">Links</div><div class=\"sidemenu_body\"><ul>");
        for (a, b) in links {
            o.push_str(&format!("<li><a href=\"#{a}\">{b}</a></li>"));
        }
        o.push_str("</ul></div></div>");
        o.push_str("<div class='main_content'>");
        o.push_str("<h3 id=\"run_stats\">VEP run statistics</h3><table class=\"stats_table\">");
        for r in self.run_stats(info) {
            o.push_str(&format!("<tr><td>{}</td><td>{}</td></tr>", r[0], r[1]));
        }
        o.push_str("</table>");
        o.push_str("<h3 id=\"data_version\">Data version</h3>");
        if info.version_data.is_empty() {
            o.push_str("No data version information available.");
        } else {
            o.push_str("<table class=\"stats_table\">");
            for (k, v) in &info.version_data {
                o.push_str(&format!("<tr><td>{k}</td><td>{v}</td></tr>"));
            }
            o.push_str("</table>");
        }
        o.push_str("<h3 id=\"gen_stats\">General statistics</h3><table class=\"stats_table\">");
        for r in self.general_stats(info) {
            let f = |s: &str| if s.is_empty() || s == "0" { "0".to_string() } else { s.to_string() };
            o.push_str(&format!("<tr><td>{}</td><td>{}</td></tr>", f(&r[0]), f(&r[1])));
        }
        o.push_str("</table>");
        for c in &charts {
            let height = c.height.unwrap_or(if c.typ == "pie" { 400 } else { 200 });
            o.push_str(&format!(
                "<hr/><h3 id=\"{}\">{}</h3><div id=\"{}_{}\" style=\"width: 800px; height: {}px\">&nbsp;</div>",
                c.id, c.title, c.id, c.typ, height
            ));
            if !c.no_table {
                o.push_str(&format!("<div id=\"{}_table\" style=\"width: 800px; height: 200px\">&nbsp;</div>", c.id));
            }
        }
        o.push_str("</div>");
        o.push_str("\n</div></body>\n</html>\n");
        o
    }
}

fn sift_colour(k: &str) -> Option<&'static str> {
    match k {
        "deleterious" => Some("red"),
        "tolerated" => Some("green"),
        _ => None,
    }
}

fn polyphen_colour(k: &str) -> Option<&'static str> {
    match k {
        "probably damaging" => Some("red"),
        "possibly damaging" => Some("orange"),
        "benign" => Some("green"),
        "unknown" => Some("blue"),
        _ => None,
    }
}

const HTML_HEAD: &str = include_str!("stats_head.html");
