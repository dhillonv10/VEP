//! vep_convert_cache: converts a VEP cache's per-region variant files
//! (`N-M_var.gz`) into one bgzipped, CSI-indexed `all_vars.gz` per
//! chromosome, and with --sereal re-encodes the transcript and regulatory
//! files as Sereal. bgzip and tabix are built in; --bgzip, --tabix and
//! --compress are accepted and ignored.
//!
//! Two fixes over the Perl script: an empty file set does not end in
//! "Illegal division by zero" from the progress bar, and a --sereal run on
//! a cache whose variants are already tabix-indexed leaves variation_cols
//! and var_type alone (the script prefixes `chr` a second time and repeats
//! var_type, which breaks the cache).

use crate::bgzf::BgzfWriter;
use crate::runner::get_time;
use crate::tabix::TbxConf;
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};

const USAGE: &str = r#"#---------------#
# convert_cache.pl #
#---------------#

http://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html#convert

Usage:
perl convert_cache.pl [arguments]

--help               -h   Print usage message and exit
--quiet              -q   Shhh!
--force_overwrite    -f   Overwrite existing cache files if found
--remove             -r   Remove old cache files after conversion

--dir [dir]          -d   Cache directory (default: $HOME/.vep)
--species [species]  -s   Species cache to convert ("all" to do all found)
--version [version]  -v   Cache version to convert ("all" to do all found)

--compress [cmd]     -c   Path to binary/command to decompress gzipped files.
                          Defaults to "gzip -dc", some systems may prefer "zcat"
--bgzip [cmd]        -b   Path to bgzip binary (default: bgzip)
--tabix [cmd]        -t   Path to tabix binary (default: tabix)
"#;

#[derive(Default)]
struct Opts {
    help: bool,
    quiet: bool,
    force: bool,
    remove: bool,
    fork: usize,
    species: Option<String>,
    dir: Option<String>,
    version: Option<String>,
    sereal: bool,
}

/// (long name, short alias, takes a value)
const SPECS: &[(&str, &str, bool)] = &[
    ("help", "h", false),
    ("quiet", "q", false),
    ("force_overwrite", "f", false),
    ("remove", "r", false),
    ("fork", "", true),
    ("species", "s", true),
    ("dir", "d", true),
    ("version", "v", true),
    ("compress", "c", true),
    ("bgzip", "b", true),
    ("tabix", "t", true),
    ("sereal", "", false),
];

/// Getopt::Long: `--name`, `-name`, unique prefixes, `=value` or the next
/// argument.
fn parse_opts(args: &[String]) -> Result<Opts, String> {
    let mut o = Opts { fork: 1, ..Default::default() };
    let mut i = 0;
    let fail = || "ERROR: Failed to parse command-line flags\n".to_string();
    while i < args.len() {
        let a = &args[i];
        i += 1;
        let Some(body) = a.strip_prefix("--").or_else(|| a.strip_prefix('-')) else { continue };
        let (name, inline) = match body.split_once('=') {
            Some((n, v)) => (n, Some(v.to_string())),
            None => (body, None),
        };
        let hits: Vec<&(&str, &str, bool)> = SPECS.iter().filter(|s| s.0 == name || s.1 == name).collect();
        let hits = if hits.is_empty() { SPECS.iter().filter(|s| s.0.starts_with(name) && !name.is_empty()).collect() } else { hits };
        if hits.len() != 1 {
            eprintln!("{} option: {name}", if hits.is_empty() { "Unknown" } else { "Option" });
            return Err(fail());
        }
        let (long, _, takes) = *hits[0];
        let val = if takes {
            match inline {
                Some(v) => Some(v),
                None if i < args.len() => {
                    i += 1;
                    Some(args[i - 1].clone())
                }
                None => {
                    eprintln!("Option {long} requires an argument");
                    return Err(fail());
                }
            }
        } else {
            None
        };
        match long {
            "help" => o.help = true,
            "quiet" => o.quiet = true,
            "force_overwrite" => o.force = true,
            "remove" => o.remove = true,
            "sereal" => o.sereal = true,
            "fork" => {
                o.fork = val.unwrap().parse().map_err(|_| {
                    eprintln!("Value \"{}\" invalid for option fork (number expected)", args[i - 1]);
                    fail()
                })?
            }
            "species" => o.species = val,
            "dir" => o.dir = val,
            "version" => o.version = val,
            _ => {}
        }
    }
    Ok(o)
}

fn subdirs(dir: &Path) -> Vec<String> {
    let Ok(rd) = std::fs::read_dir(dir) else { return vec![] };
    rd.filter_map(|e| e.ok())
        .filter(|e| e.path().is_dir())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| !n.starts_with('.'))
        .collect()
}

struct Progress {
    quiet: bool,
    prev: Option<String>,
}

impl Progress {
    fn show(&mut self, i: usize, total: usize) {
        if self.quiet || total == 0 {
            return;
        }
        let i = i.min(total);
        let width = 60i64;
        let frac = i as f64 / total as f64;
        let percent = (frac * 100.0) as i64;
        let blobs = (frac * width as f64 - 2.0) as i64;
        let key = format!("{blobs}-{percent}");
        if self.prev.as_deref() == Some(&key) {
            return;
        }
        self.prev = Some(key);
        let bar = format!("[{}{}", "=".repeat(blobs.max(0) as usize), if blobs == width - 2 { '=' } else { '>' });
        print!("\r{bar:<60}]{:>10}", format!("[ {percent}% ]"));
        let _ = std::io::stdout().flush();
    }
    fn end(&mut self) {
        if self.quiet {
            return;
        }
        self.show(1, 1);
        println!();
        self.prev = None;
    }
}

fn debug(quiet: bool, text: &str) {
    if !quiet {
        println!("{} - {}", get_time(), text);
    }
}

/// get_chr_files: a chromosome's files of one type, by region start.
fn chr_files(dir: &Path, chr: &str, typ: &str) -> Result<Vec<String>, String> {
    let t = if typ == "_tr" { "" } else { typ };
    let suffix = format!("{t}.gz");
    let d = dir.join(chr);
    let mut tmp: Vec<(u64, String)> = Vec::new();
    for e in std::fs::read_dir(&d).into_iter().flatten().flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if !e.path().is_file() {
            continue;
        }
        // /\d+$type\.gz$/
        let Some(stem) = name.strip_suffix(&suffix) else { continue };
        if !stem.ends_with(|c: char| c.is_ascii_digit()) {
            continue;
        }
        // m/(\d+)\-\d+$type\.gz/
        let start = regex_start(&name, &suffix).ok_or_else(|| format!("ERROR: Filename {name} doesn't look right\n"))?;
        tmp.push((start, name));
    }
    tmp.sort_by_key(|x| x.0);
    Ok(tmp.into_iter().map(|x| x.1).collect())
}

/// The first `(\d+)-\d+SUFFIX` in a file name: its leading number.
fn regex_start(name: &str, suffix: &str) -> Option<u64> {
    let b = name.as_bytes();
    for i in 0..b.len() {
        if !b[i].is_ascii_digit() || (i > 0 && b[i - 1].is_ascii_digit()) {
            continue;
        }
        let mut j = i;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        // backtracking over shorter digit runs cannot help: '-' must follow
        if j < b.len() && b[j] == b'-' {
            let mut k = j + 1;
            while k < b.len() && b[k].is_ascii_digit() {
                k += 1;
            }
            if k > j + 1 && name[k..].starts_with(suffix) {
                return name[i..j].parse().ok();
            }
        }
    }
    None
}

fn read_gz(p: &Path) -> Result<Vec<u8>, String> {
    let f = std::fs::File::open(p).map_err(|_| format!("ERROR: Could not read from file {}\n", p.display()))?;
    let mut v = Vec::new();
    MultiGzDecoder::new(BufReader::new(f)).read_to_end(&mut v).map_err(|_| format!("ERROR: Could not read from file {}\n", p.display()))?;
    Ok(v)
}

/// process_var: one region file's lines, `.`-filled, tab-separated and
/// prefixed with the chromosome, stably sorted by position.
fn process_var(chr: &str, path: &Path, pos_col: usize, out: &mut Vec<u8>) -> Result<(), String> {
    let data = read_gz(path)?;
    let mut tmp: Vec<(f64, String)> = Vec::new();
    for raw in data.split_inclusive(|&c| c == b'\n') {
        let mut l = String::from_utf8_lossy(raw).into_owned();
        if l.ends_with('\n') {
            l.pop();
        }
        let mut len = l.len();
        loop {
            l = l.replace("  ", " . ");
            if l.ends_with(' ') {
                l.push('.');
            }
            if l.len() == len {
                break;
            }
            len = l.len();
        }
        let l = l.replace(' ', "\t");
        let pos = l.split('\t').nth(pos_col).map(crate::perl::num).unwrap_or(0.0);
        tmp.push((pos, format!("{chr}\t{l}\n")));
    }
    tmp.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    for (_, d) in tmp {
        out.extend_from_slice(d.as_bytes());
    }
    Ok(())
}

/// process_tr / process_reg: Storable to Sereal, beside the original.
fn process_serial(path: &Path, force: bool) -> Result<(), String> {
    let data = read_gz(path)?;
    let st = crate::storable::parse(&data).map_err(|e| format!("ERROR: {e}\n"))?;
    let s = path.to_string_lossy();
    let out = s.replacen(".gz", ".sereal", 1);
    if !force && Path::new(&out).exists() {
        return Err(format!("ERROR: File {out} already exists - use --force_overwrite to overwrite\n"));
    }
    std::fs::write(&out, crate::sereal::encode(&st)).map_err(|_| format!("ERROR: Could not write to dump file {out}"))?;
    Ok(())
}

struct Job<'a> {
    dir: &'a Path,
    typ: &'a str,
    pos_col: usize,
    force: bool,
    remove: bool,
}

/// process_chr_type
fn process_chr(job: &Job, chr: &str, files: &[String]) -> Result<(), String> {
    let outfile = job.dir.join(chr).join(format!("all{}s", job.typ));
    let o = outfile.to_string_lossy().into_owned();
    for f in [format!("{o}.gz"), format!("{o}.gz.tbi"), format!("{o}.gz.csi")] {
        if Path::new(&f).exists() {
            if job.force {
                std::fs::remove_file(&f).map_err(|_| format!("ERROR: Failed to delete file {f}\n"))?;
            } else {
                return Err(format!("ERROR: File {f} already exists - use --force_overwrite to overwrite\n"));
            }
        }
    }
    let mut var_out: Vec<u8> = Vec::new();
    let mut removes = Vec::new();
    for f in files {
        let p = job.dir.join(chr).join(f);
        if job.typ == "_var" {
            process_var(chr, &p, job.pos_col, &mut var_out)?;
        } else {
            process_serial(&p, job.force)?;
        }
        if job.remove {
            removes.push(p);
        }
    }
    if job.typ == "_var" {
        // bgzip, then tabix -C -s 1 -b P -e P
        let gz = PathBuf::from(format!("{o}.gz"));
        let f = std::fs::File::create(&gz).map_err(|_| format!("ERROR: Could not write to file {o}\n"))?;
        let mut w = BgzfWriter::new(std::io::BufWriter::new(f));
        w.write_all(&var_out).map_err(|e| format!("ERROR: bgzip failed\n{e}\n"))?;
        w.finish().map_err(|e| format!("ERROR: bgzip failed\n{e}\n"))?;
        let c = (job.pos_col + 2) as i32;
        let conf = TbxConf { preset: 0, col_seq: 1, col_beg: c, col_end: c, meta: b'#', skip: 0 };
        crate::htsidx::tabix_csi(&gz, &conf).map_err(|e| format!("ERROR: tabix failed\n{e}\n"))?;
    }
    for p in removes {
        let _ = std::fs::remove_file(p);
    }
    Ok(())
}

fn read_info(dir: &Path) -> HashMap<String, String> {
    let mut h = HashMap::new();
    if let Ok(f) = std::fs::File::open(dir.join("info.txt")) {
        for l in BufReader::new(f).lines().map_while(Result::ok) {
            if l.starts_with('#') {
                continue;
            }
            let mut it = l.split('\t');
            let k = it.next().unwrap_or("").to_string();
            let v = it.next().map(String::from);
            match v {
                Some(v) if v != "-" => {
                    h.insert(k, v);
                }
                Some(_) => {}
                None => {
                    h.entry(k).or_insert_with(String::new);
                }
            }
        }
    }
    h
}

pub fn cli(args: &[String]) -> Result<(), String> {
    let o = parse_opts(args)?;
    if o.help || args.is_empty() {
        print!("{USAGE}");
        return Ok(());
    }
    let base = o.dir.clone().unwrap_or_else(|| format!("{}/.vep", std::env::var("HOME").unwrap_or_default()));
    let base = PathBuf::from(base);
    if !base.is_dir() {
        return Err(format!("ERROR: directory {} not found\n", base.display()));
    }
    let all_species = subdirs(&base);
    let species: Vec<String> = match o.species.as_deref() {
        None => {
            let msg = if all_species.is_empty() { String::new() } else { format!(" or select one of the following:\n{}\n", all_species.join("\n")) };
            return Err(format!("ERROR: No species specified (--species). Use \"--species all\"{msg}\n"));
        }
        Some("all") => all_species.clone(),
        Some(s) => {
            let v: Vec<String> = s.split(',').map(String::from).collect();
            for sp in &v {
                if !all_species.contains(sp) {
                    return Err(format!("ERROR: Species {sp} not found\n"));
                }
            }
            v
        }
    };
    let mut versions: Vec<(String, Vec<String>)> = species.iter().map(|sp| (sp.clone(), subdirs(&base.join(sp)))).collect();
    let count: usize = versions.iter().map(|v| v.1.len()).sum();
    if count == 0 {
        return Err("ERROR: No valid directories found\n".into());
    }
    match o.version.as_deref() {
        None if count > 1 => {
            let mut all: Vec<&String> = Vec::new();
            for (_, vs) in &versions {
                for v in vs {
                    if !all.contains(&v) {
                        all.push(v);
                    }
                }
            }
            let list: Vec<&str> = all.iter().map(|s| s.as_str()).collect();
            return Err(format!("ERROR: No version specified (--version). Use \"--version all\" or select one of the following:\n{}\n\n", list.join("\n")));
        }
        None | Some("all") => {}
        _ if count == 1 => {}
        Some(v) => {
            let want: Vec<String> = v.split(',').map(String::from).collect();
            for w in &want {
                if !versions.iter().any(|(_, vs)| vs.contains(w)) {
                    return Err(format!("ERROR: Version {w} not found\n"));
                }
            }
            for (_, vs) in versions.iter_mut() {
                *vs = want.clone();
            }
        }
    }

    for (sp, vs) in &versions {
        debug(o.quiet, &format!("Processing {sp}"));
        for v in vs {
            let dir = base.join(sp).join(v);
            if !dir.is_dir() {
                continue;
            }
            debug(o.quiet, &format!("Processing version {v}"));
            let info = read_info(&dir);
            let cols: Vec<String> = info.get("variation_cols").map(|c| c.split(',').map(String::from).collect()).unwrap_or_default();
            let tabix = info.get("var_type").map(String::as_str) == Some("tabix");
            let mut types: Vec<&str> = Vec::new();
            let do_var = !tabix && !cols.is_empty();
            if do_var {
                types.push("_var");
            }
            if o.sereal && info.get("serialiser_type").map(String::as_str) != Some("sereal") {
                types.extend(["_tr", "_reg"]);
            }
            if types.is_empty() {
                debug(o.quiet, "No unprocessed types remaining, skipping");
                continue;
            }
            let chrs = subdirs(&dir);
            let pos_col = cols.iter().position(|c| c == "start").unwrap_or(0);
            for t in &types {
                debug(o.quiet, &format!("Processing {t} cache type"));
                let mut files: Vec<(String, Vec<String>)> = Vec::new();
                for c in &chrs {
                    files.push((c.clone(), chr_files(&dir, c, t)?));
                }
                let total: usize = files.iter().map(|f| f.1.len()).sum();
                let job = Job { dir: &dir, typ: t, pos_col, force: o.force, remove: o.remove };
                let mut prog = Progress { quiet: o.quiet, prev: None };
                let mut i = 0;
                if o.fork <= 1 {
                    for (c, fs) in &files {
                        prog.show(i, total);
                        process_chr(&job, c, fs)?;
                        i += fs.len();
                    }
                } else {
                    // chromosomes in parallel, at most `fork` at a time
                    let queue = std::sync::Mutex::new(files.iter());
                    let (tx, rx) = std::sync::mpsc::channel::<Result<usize, String>>();
                    std::thread::scope(|s| {
                        for _ in 0..o.fork.min(files.len().max(1)) {
                            let tx = tx.clone();
                            let (queue, job) = (&queue, &job);
                            s.spawn(move || loop {
                                let next = queue.lock().unwrap().next();
                                let Some((c, fs)) = next else { break };
                                let r = process_chr(job, c, fs).map(|_| fs.len());
                                let _ = tx.send(r);
                            });
                        }
                        drop(tx);
                    });
                    let mut err = None;
                    for r in rx {
                        match r {
                            Ok(n) => {
                                prog.show(i, total);
                                i += n;
                            }
                            Err(e) => {
                                err.get_or_insert(e);
                            }
                        }
                    }
                    if let Some(e) = err {
                        eprint!("{e}");
                        return Err("ERROR: Forked process(es) died\n".into());
                    }
                }
                prog.end();
            }

            // info.txt
            let mut out = format!("# CACHE UPDATED {}\n", get_time());
            let old = std::fs::read_to_string(dir.join("info.txt")).map_err(|e| e.to_string())?;
            let mut have_var_type = false;
            for l in old.split_inclusive('\n') {
                if l.starts_with("variation_cols") {
                    if do_var {
                        out.push_str(&format!("variation_cols\t{}\n", std::iter::once("chr").chain(cols.iter().map(String::as_str)).collect::<Vec<_>>().join(",")));
                    } else {
                        out.push_str(l);
                    }
                } else if l.contains("# CACHE UPDATED") {
                    continue;
                } else {
                    if l.starts_with("var_type\ttabix") {
                        have_var_type = true;
                    }
                    out.push_str(l);
                }
            }
            if !have_var_type {
                out.push_str("var_type\ttabix\n");
            }
            if o.sereal {
                out.push_str("serialiser_type\tsereal\n");
            }
            std::fs::write(dir.join("info.txt.new"), out).map_err(|_| "ERROR: Could not write to info.txt.new\n".to_string())?;
            std::fs::rename(dir.join("info.txt"), dir.join("info.txt.bak")).map_err(|e| e.to_string())?;
            std::fs::rename(dir.join("info.txt.new"), dir.join("info.txt")).map_err(|e| e.to_string())?;
        }
    }
    debug(o.quiet, "All done!");
    Ok(())
}
