//! filter_vep: filter VEP output (VCF or tab/default format) on its
//! annotation fields. A port of ensembl-vep's filter_vep script.

use std::sync::Arc;
use flate2::read::MultiGzDecoder;
use regex::Regex;
use std::collections::{BTreeSet, HashMap};
use std::io::{BufRead, BufReader, Read, Write};
use vep_rs::config::{getopt, PVal};
use vep_rs::filter::{Data, FilterSet, Ontology};
use vep_rs::perl;

const SPEC: &str = "help|h test=i count|c list|l input_file|i=s output_file|o=s force_overwrite format=s gz \
only_matched vcf_info_field=s soft_filter no_missing_consequence_warning ontology|y host=s user=s pass=s port=i \
version=i registry=s start|s=i limit=i filter|f=s@";

const USAGE: &str = "#---------------#
# filter_vep.pl #
#---------------#

By Will McLaren (wm2\\@ebi.ac.uk)

Usage: filter_vep [arguments]

--help               -h   Print usage message and exit

--input_file [file]  -i   Specify the input file (i.e. the VEP output file). If no input
                          file is specified, filter_vep will attempt to read from STDIN.
                          Input may be gzipped - to force the script to read a file as
                          gzipped, use --gz
--format [vcf|tab]        Specify input file format (vcf or tab for any tab-delimited format)

--output_file [file] -o   Specify the output file to write to. If no output file is
                          specified, filter_vep will write to STDOUT
--force_overwrite         Force overwriting of output file if already exists

--filter [filters]   -f   Add filter. Multiple --filter flags may be used, and are treated
                          as logical ANDs, i.e. all filters must pass for a line to be
                          printed

--list               -l   List allowed fields from the input file
--count              -c   Print only a count of matched lines

--only_matched            In VCF files, the CSQ field that contains the consequence data
                          will often contain more than one 'block' of consequence data,
                          where each block corresponds to a variant/feature overlap. Using
                          --only_matched will remove blocks that do not pass the filters.
                          By default, filter_vep prints out the entire VCF line if any of
                          the blocks pass the filters.

--vcf_info_field [key]    With VCF input files, by default filter_vep expects to find VEP
                          annotations encoded in the CSQ INFO key; VEP itself can be
                          configured to write to a different key (with the equivalent
                          --vcf_info_field flag). Use this flag to change the INFO key
                          that filter_vep looks for

--soft_filter             Variants not passing given filters will not be removed from the
                          output. Instead, the filter_vep_pass or filter_vep_fail flag
                          will be added to the VCF FILTER column.

--ontology           -y   Use Sequence Ontology to match consequence terms. Use with
                          operator \"is\" to match against all child terms of your value.
                          e.g. \"Consequence is coding_sequence_variant\" will match
                          missense_variant, synonymous_variant etc. The ontology is built
                          in; no database connection is needed

--start [n]          -s   Skip first n results
--limit [n]               Return a maximum of n results
--test [n]                Run test on first n lines of input

--no_missing_consequence_warning
                          Do not warn about input lines without the annotation INFO field
";

const SO_GRAPH: &str = include_str!("../data/so_graph.tsv");

fn die(msg: &str) -> ! {
    let m = msg.trim_end_matches('\n');
    eprintln!("\n-------------------- EXCEPTION --------------------\nMSG: {m}\n---------------------------------------------------");
    std::process::exit(255);
}

/// The built-in Sequence Ontology: descendants (is_a and part_of) of the
/// unique term whose name matches like SQL `LIKE`, as Ensembl's
/// OntologyTermAdaptor::fetch_all_by_name does.
fn so_ontology() -> Ontology {
    let mut children: HashMap<String, Vec<String>> = HashMap::new();
    let mut names: Vec<String> = Vec::new();
    for line in SO_GRAPH.lines().filter(|l| !l.starts_with('#')) {
        let (name, parents) = line.split_once('\t').unwrap_or((line, ""));
        names.push(name.to_string());
        for p in parents.split(',').filter(|p| !p.is_empty()) {
            children.entry(p.to_string()).or_default().push(name.to_string());
        }
    }
    Box::new(move |parent: &str| {
        let pat: String = parent
            .chars()
            .map(|c| match c {
                '%' => ".*".to_string(),
                '_' => ".".to_string(),
                c => regex::escape(&c.to_string()),
            })
            .collect();
        let re = Regex::new(&format!("(?i)^{pat}$")).map_err(|e| e.to_string())?;
        let hits: Vec<&String> = names.iter().filter(|n| re.is_match(n)).collect();
        if hits.is_empty() {
            return Err(format!("ERROR: No matching SO terms found for {parent}\n"));
        }
        if hits.len() > 1 {
            return Err(format!(
                "ERROR: Found more than one SO term matching {parent}: {}\n",
                hits.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", ")
            ));
        }
        let mut out: BTreeSet<String> = BTreeSet::new();
        let mut stack = vec![hits[0].clone()];
        while let Some(t) = stack.pop() {
            for c in children.get(&t).into_iter().flatten() {
                if out.insert(c.clone()) {
                    stack.push(c.clone());
                }
            }
        }
        Ok(out.into_iter().collect())
    })
}

/// filter_vep's parse_line.
fn parse_line(line: &str, headers: &[Arc<str>], delim: char, main: Option<&Data>) -> Data {
    let mut d: Data = match main {
        Some(m) => {
            let mut d = Data::with_capacity_and_hasher(m.len() + headers.len() + 8, Default::default());
            d.extend(m.iter().map(|(k, v)| (k.clone(), v.clone())));
            d
        }
        None => Data::with_capacity_and_hasher(headers.len() + 8, Default::default()),
    };
    // split($delimiter, $line, -1): an empty line has no fields
    let fields: Vec<&str> = if line.is_empty() { vec![] } else { line.split(delim).collect() };
    for (i, v) in fields.into_iter().enumerate() {
        let k = headers.get(i).cloned().unwrap_or_else(|| Arc::from(""));
        d.insert(k, Some(v.to_string()));
    }
    d.insert("INFO".into(), None);
    if let Some(Some(extra)) = d.get("Extra").cloned() {
        for chunk in perl::split_drop_trailing(&extra, ';') {
            let mut kv = chunk.split('=');
            let k = kv.next().unwrap_or("").to_string();
            let v = kv.next().map(String::from);
            d.insert(k.into(), v);
        }
    }
    for (k, v) in d.iter_mut() {
        if v.as_deref().is_some_and(|x| x.is_empty() || (&**k != "Allele" && x == "-")) {
            *v = None;
        }
    }
    for h in headers {
        if !d.contains_key(&**h) {
            d.insert(h.clone(), None);
        }
    }
    d
}

/// The values `m/WORD=(.+?)(;|$|\s)/g` captures: after each `WORD=`, its
/// first character whatever it is, then up to a `;`, whitespace or the
/// end; the search resumes after the terminator.
fn info_values<'a>(line: &'a str, word_eq: &str) -> Vec<&'a str> {
    let b = line.as_bytes();
    let mut out = Vec::new();
    let mut from = 0;
    while let Some(k) = line[from..].find(word_eq) {
        let v0 = from + k + word_eq.len();
        // `.` matches any character but a newline
        let Some(c) = line[v0..].chars().next().filter(|&c| c != '\n') else {
            from += k + 1;
            continue;
        };
        let mut e = v0 + c.len_utf8();
        // Perl's \s: space, \t, \n, \r, \f, \v (and $ before a final newline)
        while e < b.len() && !matches!(b[e], b';' | b' ' | b'\t' | b'\n' | b'\r' | 0x0c | 0x0b) {
            e += 1;
        }
        out.push(&line[v0..e]);
        from = if e < b.len() { e + 1 } else { e };
        if from >= b.len() {
            break;
        }
    }
    out
}

fn detect_format(line: &str) -> &'static str {
    let data: Vec<&str> = line.split_whitespace().collect();
    let g = |i: usize| data.get(i).copied().unwrap_or("");
    let w = g(0).chars().any(|c| c.is_alphanumeric() || c == '_');
    let pos = !g(1).is_empty() && g(1).bytes().all(|b| b.is_ascii_digit());
    let r = !g(3).is_empty() && g(3).bytes().all(|b| b"ACGTN-.acgtn".contains(&b));
    if w && pos && r && perl::truthy(Some(g(4))) { "vcf" } else { "tab" }
}

#[derive(Default)]
struct Headers {
    headers: Option<Vec<String>>,
    col_headers: Option<Vec<String>>,
    allowed: BTreeSet<String>,
}

fn parse_headers(raw: &[String], vcf_info_field: &str) -> Headers {
    let mut h = Headers::default();
    let csq = Regex::new(&format!("INFO=<ID=({vcf_info_field}),")).ok();
    let info = Regex::new(r"INFO=<ID=(.+?),").unwrap();
    let fmt = Regex::new(r#"Format: (.+?)""#).unwrap();
    let desc = Regex::new(r" (.+?) :").unwrap();
    for r in raw {
        let hashes = r.matches('#').count();
        let line = r.replace('#', "");
        if hashes == 2 {
            if csq.as_ref().is_some_and(|c| c.is_match(&line)) {
                if let Some(m) = fmt.captures(&line) {
                    h.headers = Some(m[1].split('|').map(String::from).collect());
                }
            } else if let Some(m) = info.captures(&line) {
                h.allowed.insert(m[1].to_string());
            } else if let Some(m) = desc.captures(&line) {
                h.allowed.insert(m[1].to_string());
            }
        } else {
            h.col_headers = Some(line.split('\t').map(String::from).collect());
        }
    }
    for l in h.headers.iter().chain(h.col_headers.iter()) {
        h.allowed.extend(l.iter().cloned());
    }
    h
}

fn open_input(path: Option<&str>, gz: bool) -> Box<dyn BufRead> {
    let Some(p) = path else {
        return Box::new(BufReader::with_capacity(1 << 20, std::io::stdin()));
    };
    if !std::path::Path::new(p).exists() {
        die(&format!("ERROR: Could not find input file {p}\n"));
    }
    let mut f = std::fs::File::open(p).unwrap_or_else(|_| die(&format!("ERROR: Could not read from input file {p}\n")));
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).unwrap_or(0);
    let f = std::fs::File::open(p).unwrap_or_else(|_| die(&format!("ERROR: Could not read from input file {p}\n")));
    if p.ends_with(".gz") || gz || (n == 2 && magic == [0x1f, 0x8b]) {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f))))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let opts = getopt(&args, SPEC).unwrap_or_else(|e| die(&format!("{e}\nERROR: Failed to parse command-line flags\n")));
    let s = |k: &str| match opts.get(k) {
        Some(PVal::S(v)) => Some(v.clone()),
        _ => None,
    };
    let on = |k: &str| opts.contains_key(k);
    let int = |k: &str, d: f64| s(k).map(|v| perl::num(&v)).unwrap_or(d);
    if on("help") || args.is_empty() {
        print!("{USAGE}");
        return;
    }
    let mut filters: Vec<String> = match opts.get("filter") {
        Some(PVal::L(l)) => l.clone(),
        Some(PVal::S(v)) => vec![v.clone()],
        None => vec![],
    };
    if filters.is_empty() && !on("list") {
        die("ERROR: No valid filters given\n");
    }
    if on("ontology") {
        let re = Regex::new(r"(?i)(con[a-z]+)\sis(_child)?").unwrap();
        for f in filters.iter_mut() {
            if let Some(m) = re.find(f) {
                let whole = m.as_str().to_string();
                *f = f.replace(&whole, "Consequence is_child");
            }
        }
    }
    let mut filter_set = FilterSet::new(&filters).unwrap_or_else(|e| die(&e));
    // the ontology is built in, so is_child works with or without --ontology
    filter_set.set_ontology(so_ontology());

    let vcf_info_field = s("vcf_info_field").unwrap_or_else(|| "CSQ".into());
    let output_file = s("output_file").unwrap_or_else(|| "stdout".into());
    let count_only = on("count");
    let list = on("list");
    let soft = on("soft_filter");
    let only_matched = on("only_matched");
    let test = int("test", 0.0);
    let mut start = int("start", 1.0);
    let limit = int("limit", 1e12);
    let mut format = s("format").filter(|f| perl::truthy(Some(f)));

    let mut input = open_input(s("input_file").as_deref(), on("gz"));
    if std::path::Path::new(&output_file).exists() && !on("force_overwrite") {
        die(&format!(
            "ERROR: Output file {output_file} already exists. Specify a different output file with --output_file or overwrite existing file with --force_overwrite\n"
        ));
    }
    let mut out: Box<dyn Write> = if output_file.to_lowercase().contains("stdout") {
        Box::new(std::io::BufWriter::with_capacity(1 << 20, std::io::stdout()))
    } else {
        Box::new(std::io::BufWriter::with_capacity(1 << 20, 
            std::fs::File::create(&output_file).unwrap_or_else(|_| die(&format!("ERROR: Could not write to output file {output_file}\n"))),
        ))
    };

    let csq_re = Regex::new(&format!(r"({vcf_info_field})=(.+?)(;|$|\s)")).unwrap_or_else(|e| die(&e.to_string()));
    // a plain field name is found without the regex engine, whose
    // backtracking capture of `(.+?)` is slow on long annotated lines
    let csq_word = (!vcf_info_field.is_empty() && vcf_info_field.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')).then(|| format!("{vcf_info_field}="));
    let mut raw_headers: Vec<String> = Vec::new();
    let mut hdr: Option<Headers> = None;
    let mut headers: Vec<Arc<str>> = Vec::new();
    let mut col_keys: Vec<Arc<str>> = Vec::new();
    let mut line_number: u64 = 0;
    let mut count: f64 = 0.0;
    let mut missing = 0u64;
    let mut buf = Vec::new();
    loop {
        buf.clear();
        match input.read_until(b'\n', &mut buf) {
            Ok(0) => break,
            Ok(_) => {}
            Err(e) => die(&format!("ERROR: {e}\n")),
        }
        if buf.last() == Some(&b'\n') {
            buf.pop();
        }
        let line = String::from_utf8_lossy(&buf).into_owned();
        if line.starts_with('#') {
            raw_headers.push(line);
            continue;
        }
        line_number += 1;
        if test > 0.0 && line_number as f64 > test {
            break;
        }
        if hdr.is_none() {
            if raw_headers.is_empty() {
                die("ERROR: No headers found in input file\n");
            }
            if soft {
                let chr = raw_headers.pop().unwrap();
                raw_headers.push("##FILTER=<ID=filter_vep_pass,Description=\"Variant passes filter_vep\">".into());
                raw_headers.push("##FILTER=<ID=filter_vep_fail,Description=\"Variant fails filter_vep\">".into());
                raw_headers.push(chr);
            }
            if !count_only && !list {
                writeln!(out, "{}", raw_headers.join("\n")).ok();
            }
            let h = parse_headers(&raw_headers, &vcf_info_field);
            headers = h.headers.clone().or_else(|| h.col_headers.clone()).unwrap_or_else(|| die("ERROR: No headers found in input file\n")).iter().map(|x| Arc::from(x.as_str())).collect();
            col_keys = h.col_headers.iter().flatten().map(|x| Arc::from(x.as_str())).collect();
            if list {
                out.flush().ok();
                println!("Available fields:\n");
                for f in &h.allowed {
                    println!("{f}");
                }
                return;
            }
            hdr = Some(h);
        }
        let _ = hdr.as_ref().unwrap();
        let fmt = format.get_or_insert_with(|| detect_format(&line).to_string()).clone();
        if fmt != "vcf" && only_matched {
            die("ERROR: --only_matched is compatible only with VCF files\n");
        }
        if fmt != "vcf" && soft {
            die("ERROR: --soft_filter is compatible only with VCF files\n");
        }
        if soft {
            start = 0.0;
        }
        let mut data: Vec<Data> = Vec::new();
        let mut chunks: Vec<String> = Vec::new();
        if fmt == "tab" {
            data.push(parse_line(&line, &headers, '\t', None));
            chunks.push(line.clone());
            if !headers.iter().any(|x| &**x == "Extra") {
                filter_set.limit_synonym_search(true);
            }
        } else if fmt == "vcf" {
            let mut main = parse_line(&line, &col_keys, '\t', None);
            let ws: Vec<&str> = {
                let mut v: Vec<&str> = line.split(|c: char| c.is_whitespace()).collect();
                // split /\s+/: runs of whitespace are one separator, a
                // leading run gives an empty first field
                let lead = line.starts_with(|c: char| c.is_whitespace());
                v.retain(|x| !x.is_empty());
                if lead {
                    v.insert(0, "");
                }
                v
            };
            for info in perl::split_drop_trailing(ws.get(7).copied().unwrap_or(""), ';') {
                let parts = perl::split_drop_trailing(info, '=');
                let field = parts.first().copied().unwrap_or("");
                if field == "CSQ" {
                    continue;
                }
                main.insert(field.into(), parts.get(1).map(|x| x.to_string()));
            }
            let values: Vec<&str> = match &csq_word {
                Some(w) => info_values(&line, w),
                None => csq_re.captures_iter(&line).map(|c| c.get(2).unwrap().as_str()).collect(),
            };
            for v in values {
                chunks.extend(perl::split_drop_trailing(v, ',').into_iter().map(String::from));
                data.extend(chunks.iter().map(|ch| parse_line(ch, &headers, '|', Some(&main))));
            }
            if data.is_empty() {
                data.push(main);
                missing += 1;
            }
            filter_set.limit_synonym_search(true);
        } else {
            die(&format!("ERROR: Unable to parse data in format {fmt}\n"));
        }
        let mut line_pass: i64 = 0;
        let mut new_chunks: Vec<String> = Vec::new();
        for (i, d) in data.iter().enumerate() {
            let p = filter_set.evaluate(d).unwrap_or_else(|e| die(&e));
            line_pass += p;
            if p != 0 {
                new_chunks.push(chunks.get(i).cloned().unwrap_or_default());
            }
        }
        let mut line = line;
        if only_matched && new_chunks.len() != chunks.len() {
            let new_csq = new_chunks.join(",");
            let re = Regex::new(&format!(r"{vcf_info_field}=(.+?)(;|\s|$)")).unwrap();
            if let Some(c) = re.captures(&line) {
                let m = c.get(0).unwrap();
                let sep = c.get(2).map(|x| x.as_str()).unwrap_or("");
                line = format!("{}{vcf_info_field}={new_csq}{sep}{}", &line[..m.start()], &line[m.end()..]);
            }
        }
        if line_pass != 0 {
            count += 1.0;
        }
        if count < start {
            continue;
        }
        if soft {
            let split = perl::split_drop_trailing(&line, '\t');
            let mut option = if line_pass != 0 { "filter_vep_pass".to_string() } else { "filter_vep_fail".to_string() };
            let f6 = split.get(6).copied().unwrap_or("");
            if f6 != "." {
                option = format!("{f6};{option}");
            }
            let mut parts: Vec<&str> = split.iter().take(6).copied().collect();
            while parts.len() < 6 {
                parts.push("");
            }
            let mut new_line = parts.join("\t");
            new_line.push('\t');
            new_line.push_str(&option);
            for p in split.iter().skip(7) {
                new_line.push('\t');
                new_line.push_str(p);
            }
            writeln!(out, "{new_line}").ok();
        } else if line_pass != 0 && !count_only {
            writeln!(out, "{line}").ok();
        }
        if count >= limit + start - 1.0 {
            break;
        }
    }
    if line_number == 0 && !count_only && !list {
        writeln!(out, "{}", raw_headers.join("\n")).ok();
    }
    if line_number == 0 && list {
        let h = parse_headers(&raw_headers, &vcf_info_field);
        out.flush().ok();
        println!("Available fields:\n");
        for f in &h.allowed {
            println!("{f}");
        }
        return;
    }
    if count_only {
        writeln!(out, "{count}").ok();
    }
    out.flush().ok();
    if missing > 0 && !on("no_missing_consequence_warning") {
        eprintln!(
            "\n-------------------- WARNING ----------------------\nMSG: The script 'filter_vep' couldn't find the VEP annotations INFO field {vcf_info_field} in {missing} lines of the input file\n---------------------------------------------------"
        );
    }
}
