//! `vep-rs install`: download VEP caches and reference FASTA from Ensembl,
//! the work of VEP's INSTALL.pl without Perl, htslib or a compiler, and keep
//! them current.
//!
//! Every download is streamed, checked against the directory's CHECKSUMS
//! file, and unpacked into a temporary directory that replaces the old one
//! only once it is complete. Each installed cache records where it came
//! from (`.vep_rs_install`), so `--update` can tell when Ensembl has
//! published a newer release or changed the file, and `--status` lists what
//! is installed and whether it is current.

use crate::ensdb::{self, BsdSum, Sites, Summing};
use crate::http;
use std::collections::HashMap;
use std::io::{BufReader, Read, Write};
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, Mutex};

pub const USAGE: &str = "\
vep-rs install: download VEP caches and FASTA files (replaces INSTALL.pl)

  vep-rs install --cache --species homo_sapiens --assembly GRCh38 [--fasta]
  vep-rs install --fasta --species saccharomyces_cerevisiae
  vep-rs install --status [--check]     installed caches and whether they are current
  vep-rs install --update [--remove_old] refresh every installed cache (and its FASTA)

Options (INSTALL.pl names work too, in any case; VEP_{OPTION} environment
variables such as VEP_CACHEDIR fill in options not given, as in INSTALL.pl):
  --cache | --fasta | --AUTO cf     what to install (c = cache, f = FASTA; a, l and p
                                    are accepted: there is no API to install and the
                                    plugins are built in)
  --species LIST                    comma-separated species (default homo_sapiens;
                                    homo_sapiens_refseq / _merged; all)
  --assembly NAME                   e.g. GRCh38, GRCh37 (default: the newest)
  --cache_version N                 Ensembl release (default: the newest)
  --refseq | --merged               the RefSeq or merged cache
  --division D                      vertebrates (default), fungi, plants, metazoa, protists
  --dir_cache | --CACHEDIR DIR      default $HOME/.vep
  --url URL / --eg_url URL          Ensembl / Ensembl Genomes FTP bases (or a local mirror)
  --CACHEURL URL | -u               the indexed_vep_cache directory itself (URL or directory)
  --FASTAURL URL | -f               the directory holding {species}/dna/
  --CONVERT | -t                    run convert_cache on each installed cache
  --PLUGINS LIST | -g               check plugin names (all are built in)
  --remove_old                      after --update, delete the older releases
  --quiet

With no options in a terminal, vep-rs install asks which caches to install,
as INSTALL.pl does.

The same checks run on every vep-rs annotation run: when the cache is
older than the newest Ensembl release, vep-rs warns and names the command
that updates it.
";

fn say(quiet: bool, m: &str) {
    if !quiet {
        eprintln!("{m}");
    }
}

// ------------------------------------------------------------------ tar

/// Unpack a tar stream into `dest`. Paths that are absolute or climb out
/// of `dest` are refused.
pub fn untar<R: Read>(mut r: R, dest: &Path) -> Result<u64, String> {
    let mut hdr = [0u8; 512];
    let mut long_name: Option<String> = None;
    let mut files = 0u64;
    let octal = |b: &[u8]| -> u64 {
        if b[0] & 0x80 != 0 {
            // base-256 (GNU, large sizes)
            b[1..].iter().fold(0u64, |a, &x| (a << 8) | x as u64)
        } else {
            let s: String = b.iter().take_while(|&&c| c != 0 && c != b' ').map(|&c| c as char).collect();
            u64::from_str_radix(s.trim(), 8).unwrap_or(0)
        }
    };
    let cstr = |b: &[u8]| String::from_utf8_lossy(&b[..b.iter().position(|&c| c == 0).unwrap_or(b.len())]).into_owned();
    loop {
        if let Err(e) = r.read_exact(&mut hdr) {
            if e.kind() == std::io::ErrorKind::UnexpectedEof {
                return Err("truncated tar archive".into());
            }
            return Err(e.to_string());
        }
        if hdr.iter().all(|&b| b == 0) {
            return Ok(files);
        }
        let size = octal(&hdr[124..136]);
        let kind = hdr[156];
        let mut name = cstr(&hdr[0..100]);
        if &hdr[257..262] == b"ustar" {
            let prefix = cstr(&hdr[345..500]);
            if !prefix.is_empty() {
                name = format!("{prefix}/{name}");
            }
        }
        if let Some(n) = long_name.take() {
            name = n;
        }
        let padded = size.div_ceil(512) * 512;
        let read_data = |r: &mut R| -> Result<Vec<u8>, String> {
            let mut v = vec![0u8; padded as usize];
            r.read_exact(&mut v).map_err(|e| format!("tar: {e}"))?;
            v.truncate(size as usize);
            Ok(v)
        };
        match kind {
            b'L' => {
                long_name = Some(cstr(&read_data(&mut r)?));
                continue;
            }
            b'x' => {
                let d = read_data(&mut r)?;
                let t = String::from_utf8_lossy(&d);
                for rec in t.split('\n') {
                    if let Some(p) = rec.split_once(' ').and_then(|(_, kv)| kv.strip_prefix("path=")) {
                        long_name = Some(p.to_string());
                    }
                }
                continue;
            }
            b'g' => {
                read_data(&mut r)?;
                continue;
            }
            _ => {}
        }
        let rel = Path::new(&name);
        if rel.is_absolute() || rel.components().any(|c| matches!(c, Component::ParentDir)) {
            return Err(format!("tar: refusing unsafe path {name}"));
        }
        let out = dest.join(rel);
        match kind {
            b'5' => {
                std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
            }
            b'0' | 0 | b'7' => {
                if let Some(p) = out.parent() {
                    std::fs::create_dir_all(p).map_err(|e| format!("{}: {e}", p.display()))?;
                }
                let mut f = std::io::BufWriter::new(std::fs::File::create(&out).map_err(|e| format!("{}: {e}", out.display()))?);
                let mut left = size;
                let mut buf = vec![0u8; 1 << 16];
                while left > 0 {
                    let n = left.min(buf.len() as u64) as usize;
                    r.read_exact(&mut buf[..n]).map_err(|e| format!("tar: {e}"))?;
                    f.write_all(&buf[..n]).map_err(|e| format!("{}: {e}", out.display()))?;
                    left -= n as u64;
                }
                f.flush().map_err(|e| e.to_string())?;
                let pad = (padded - size) as usize;
                r.read_exact(&mut buf[..pad]).map_err(|e| format!("tar: {e}"))?;
                files += 1;
            }
            _ => {
                // links and devices: VEP caches have none
                read_data(&mut r)?;
            }
        }
    }
}

// --------------------------------------------------------------- remote

/// The indexed VEP cache directory of a release for a division.
fn cache_base(sites: &Sites, division: &str, release: u32) -> String {
    if division == "vertebrates" {
        format!("{}/release-{release}/variation/indexed_vep_cache", sites.ens)
    } else {
        format!("{}/{division}/release-{}/variation/indexed_vep_cache", sites.eg, release.saturating_sub(53))
    }
}

fn fasta_base(sites: &Sites, division: &str, release: u32, species: &str) -> String {
    if division == "vertebrates" {
        format!("{}/release-{release}/fasta/{species}", sites.ens)
    } else {
        format!("{}/{division}/release-{}/fasta/{species}", sites.eg, release.saturating_sub(53))
    }
}

#[derive(Debug, Clone)]
pub struct CacheFile {
    pub division: String,
    pub base: String,
    pub file: String,
    /// the release number in the file name (Ensembl Genomes numbering for
    /// Ensembl Genomes divisions)
    pub version: u32,
    pub assembly: String,
}

/// The cache tarballs for a species in one listing.
fn cache_files(names: &[String], species: &str, kind: &str) -> Vec<(u32, String, String)> {
    let prefix = if kind.is_empty() { format!("{species}_vep_") } else { format!("{species}_{kind}_vep_") };
    let mut out = Vec::new();
    for n in names {
        let Some(rest) = n.strip_prefix(&prefix).and_then(|r| r.strip_suffix(".tar.gz")) else { continue };
        let Some((v, asm)) = rest.split_once('_') else { continue };
        if let Ok(v) = v.parse::<u32>() {
            out.push((v, asm.to_string(), n.clone()));
        }
    }
    out
}

/// Find the cache tarball for a species, release and assembly: in
/// `division` first, then the other divisions.
pub fn locate_cache(sites: &Sites, division: &str, species: &str, kind: &str, release: u32, assembly: Option<&str>) -> Result<CacheFile, String> {
    let mut order = vec![division.to_string()];
    for d in std::iter::once("vertebrates").chain(ensdb::EG_DIVISIONS.iter().copied()) {
        if !order.iter().any(|x| x == d) {
            order.push(d.to_string());
        }
    }
    let mut seen_assemblies: Vec<String> = Vec::new();
    for d in &order {
        let base = cache_base(sites, d, release);
        let Ok(names) = ensdb::listing(&base) else { continue };
        let files = cache_files(&names, species, kind);
        for (v, asm, f) in &files {
            seen_assemblies.push(asm.clone());
            if assembly.is_none_or(|a| a.eq_ignore_ascii_case(asm)) {
                return Ok(CacheFile { division: d.clone(), base, file: f.clone(), version: *v, assembly: asm.clone() });
            }
        }
    }
    if !seen_assemblies.is_empty() {
        return Err(format!(
            "no {species} cache for assembly {} in release {release}; available: {}",
            assembly.unwrap_or("?"),
            seen_assemblies.join(", ")
        ));
    }
    Err(format!("no {}cache for {species} in Ensembl release {release}", if kind.is_empty() { String::new() } else { format!("{kind} ") }))
}

/// Download `url` through `f`, checking it against `expect` as it streams.
fn stream_checked<T>(url: &str, expect: Option<(u32, u64)>, f: impl FnOnce(&mut dyn Read) -> Result<T, String>) -> Result<T, String> {
    let sum = Arc::new(Mutex::new(BsdSum::default()));
    let mut tries = 0;
    let reader = loop {
        match http::get_reader(url) {
            Ok(r) => break r,
            Err(e) if tries < 3 => {
                tries += 1;
                eprintln!("  retrying ({e})");
                std::thread::sleep(std::time::Duration::from_secs(5 * tries));
            }
            Err(e) => return Err(e),
        }
    };
    let mut s = Summing { inner: reader, sum: sum.clone() };
    let out = f(&mut s)?;
    // read to the end so the checksum covers the whole file
    std::io::copy(&mut s, &mut std::io::sink()).map_err(|e| e.to_string())?;
    let got = sum.lock().unwrap().value();
    if let Some(x) = expect {
        if x != got {
            return Err(format!("{url}: checksum mismatch (expected {} {}, got {} {}); the download was damaged", x.0, x.1, got.0, got.1));
        }
    }
    Ok(out)
}

fn checksums(base: &str) -> HashMap<String, (u32, u64)> {
    ensdb::fetch_text(&format!("{base}/CHECKSUMS")).map(|t| ensdb::parse_checksums(&t)).unwrap_or_default()
}

// --------------------------------------------------------------- record

/// Where an installed cache came from.
#[derive(Debug, Clone, Default)]
pub struct Record {
    pub url: String,
    pub checksum: (u32, u64),
    pub release: u32,
    pub division: String,
    pub installed_at: u64,
    pub fasta: Option<(String, (u32, u64))>,
}

impl Record {
    fn read(dir: &Path) -> Option<Record> {
        let t = std::fs::read_to_string(dir.join(".vep_rs_install")).ok()?;
        let kv: HashMap<&str, &str> = t.lines().filter_map(|l| l.split_once('\t')).collect();
        let sum = |s: &str| -> (u32, u64) {
            let mut it = s.split(' ');
            (it.next().and_then(|x| x.parse().ok()).unwrap_or(0), it.next().and_then(|x| x.parse().ok()).unwrap_or(0))
        };
        Some(Record {
            url: kv.get("url")?.to_string(),
            checksum: sum(kv.get("checksum").copied().unwrap_or("")),
            release: kv.get("release").and_then(|x| x.parse().ok()).unwrap_or(0),
            division: kv.get("division").unwrap_or(&"vertebrates").to_string(),
            installed_at: kv.get("installed_at").and_then(|x| x.parse().ok()).unwrap_or(0),
            fasta: kv.get("fasta_url").map(|u| (u.to_string(), sum(kv.get("fasta_checksum").copied().unwrap_or("")))),
        })
    }

    fn write(&self, dir: &Path) -> Result<(), String> {
        let mut t = format!(
            "url\t{}\nchecksum\t{} {}\nrelease\t{}\ndivision\t{}\ninstalled_at\t{}\n",
            self.url, self.checksum.0, self.checksum.1, self.release, self.division, self.installed_at
        );
        if let Some((u, s)) = &self.fasta {
            t.push_str(&format!("fasta_url\t{u}\nfasta_checksum\t{} {}\n", s.0, s.1));
        }
        std::fs::write(dir.join(".vep_rs_install"), t).map_err(|e| e.to_string())
    }
}

// -------------------------------------------------------------- install

pub struct Opts {
    pub cache_dir: PathBuf,
    pub sites: Sites,
    pub division: String,
    pub species: Vec<String>,
    pub assembly: Option<String>,
    pub release: Option<u32>,
    pub kind: String,
    pub cache: bool,
    pub fasta: bool,
    pub quiet: bool,
    /// INSTALL.pl --CACHEURL: the indexed cache directory itself (a URL or
    /// a local directory)
    pub cache_url: Option<String>,
    /// INSTALL.pl --FASTAURL: the directory holding {species}/dna/
    pub fasta_url: Option<String>,
    /// INSTALL.pl --CONVERT: run convert_cache on each installed cache
    pub convert: bool,
}

/// The cache directory name for a kind: 115_GRCh38, 115_GRCh38 under
/// homo_sapiens_refseq, ...
fn species_dir(species: &str, kind: &str) -> String {
    if kind.is_empty() { species.to_string() } else { format!("{species}_{kind}") }
}

/// Install one cache, replacing any copy of the same version.
pub fn install_cache(o: &Opts, species: &str, cf: &CacheFile, release: u32) -> Result<PathBuf, String> {
    let sums = checksums(&cf.base);
    let expect = sums.get(&cf.file).copied();
    let url = format!("{}/{}", cf.base, cf.file);
    let sdir = o.cache_dir.join(species_dir(species, &o.kind));
    let final_dir = sdir.join(format!("{}_{}", cf.version, cf.assembly));
    let tmp = o.cache_dir.join(format!(".partial_{}", cf.file.trim_end_matches(".tar.gz")));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
    say(o.quiet, &format!("Downloading {url}"));
    let n = stream_checked(&url, expect, |r| {
        let gz = flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, r));
        untar(BufReader::with_capacity(1 << 20, gz), &tmp)
    })
    .inspect_err(|_| {
        let _ = std::fs::remove_dir_all(&tmp);
    })?;
    // the archive holds {species_dir}/{version}_{assembly}/...
    let unpacked = tmp.join(species_dir(species, &o.kind)).join(format!("{}_{}", cf.version, cf.assembly));
    let unpacked = if unpacked.is_dir() {
        unpacked
    } else {
        // some archives name the species directory without the kind
        let alt = tmp.join(species).join(format!("{}_{}", cf.version, cf.assembly));
        if alt.is_dir() {
            alt
        } else {
            let _ = std::fs::remove_dir_all(&tmp);
            return Err(format!("{url}: the archive does not hold {}/{}_{}", species_dir(species, &o.kind), cf.version, cf.assembly));
        }
    };
    let mut rec = Record { url: url.clone(), checksum: expect.unwrap_or((0, 0)), release, division: cf.division.clone(), installed_at: ensdb::now(), fasta: None };
    // keep the FASTA of the copy being replaced
    if let Some(old) = Record::read(&final_dir) {
        if let Some(f) = old.fasta {
            if let Some(name) = f.0.rsplit('/').next() {
                for ext in ["", ".fai", ".gzi"] {
                    let p = final_dir.join(format!("{name}{ext}"));
                    if p.exists() {
                        let _ = std::fs::rename(&p, unpacked.join(format!("{name}{ext}")));
                    }
                }
                rec.fasta = Some(f);
            }
        }
    }
    rec.write(&unpacked)?;
    std::fs::create_dir_all(&sdir).map_err(|e| format!("{}: {e}", sdir.display()))?;
    let old = sdir.join(format!(".old_{}_{}", cf.version, cf.assembly));
    let _ = std::fs::remove_dir_all(&old);
    if final_dir.exists() {
        std::fs::rename(&final_dir, &old).map_err(|e| format!("{}: {e}", final_dir.display()))?;
    }
    std::fs::rename(&unpacked, &final_dir).map_err(|e| format!("{}: {e}", final_dir.display()))?;
    let _ = std::fs::remove_dir_all(&old);
    let _ = std::fs::remove_dir_all(&tmp);
    say(o.quiet, &format!("Installed {} files into {}", n, final_dir.display()));
    Ok(final_dir)
}

/// Install the toplevel (or primary assembly) FASTA, bgzipped with its
/// indexes where Ensembl provides them, into `dir`.
pub fn install_fasta(o: &Opts, species: &str, division: &str, release: u32, assembly: &str, dir: &Path) -> Result<PathBuf, String> {
    let base = match &o.fasta_url {
        Some(u) => format!("{}/{species}", u.trim_end_matches('/')),
        None => fasta_base(&o.sites, division, release, species),
    };
    let pick = |names: &[String]| -> Option<String> {
        let asm = format!(".{assembly}.");
        let ok = |n: &&String| n.contains(&asm) || assembly.is_empty();
        names
            .iter()
            .filter(ok)
            .find(|n| n.ends_with(".dna.primary_assembly.fa.gz"))
            .or_else(|| names.iter().filter(ok).find(|n| n.ends_with(".dna.toplevel.fa.gz")))
            .cloned()
    };
    // dna_index has bgzipped files with .fai and .gzi
    let (sub, file) = match ensdb::listing(&format!("{base}/dna_index")).ok().and_then(|n| pick(&n)) {
        Some(f) => ("dna_index", f),
        None => {
            let names = ensdb::listing(&format!("{base}/dna"))?;
            ("dna", pick(&names).ok_or_else(|| format!("no FASTA for {species} {assembly} at {base}/dna"))?)
        }
    };
    let dbase = format!("{base}/{sub}");
    let sums = checksums(&dbase);
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut main_sum = (0, 0);
    let exts: &[&str] = if sub == "dna_index" { &["", ".fai", ".gzi"] } else { &[""] };
    for ext in exts {
        let f = format!("{file}{ext}");
        let url = format!("{dbase}/{f}");
        let dest = dir.join(&f);
        let part = dir.join(format!(".{f}.partial"));
        say(o.quiet, &format!("Downloading {url}"));
        let expect = sums.get(&f).copied();
        stream_checked(&url, expect, |r| {
            let mut out = std::io::BufWriter::new(std::fs::File::create(&part).map_err(|e| format!("{}: {e}", part.display()))?);
            std::io::copy(r, &mut out).map_err(|e| format!("{url}: {e}"))?;
            out.flush().map_err(|e| e.to_string())
        })
        .inspect_err(|_| {
            let _ = std::fs::remove_file(&part);
        })?;
        std::fs::rename(&part, &dest).map_err(|e| format!("{}: {e}", dest.display()))?;
        if ext.is_empty() {
            main_sum = expect.unwrap_or((0, 0));
        }
    }
    // Ensembl has published .gzi indexes made for another compression of
    // the file (release 116), which htslib cannot use
    if crate::fasta::repair_gzi(&dir.join(&file))? {
        say(o.quiet, &format!("Note: the published {file}.gzi does not match {file}; rebuilt it"));
    }
    if let Some(mut rec) = Record::read(dir) {
        rec.fasta = Some((format!("{dbase}/{file}"), main_sum));
        rec.write(dir)?;
    }
    Ok(dir.join(file))
}

/// The installed caches: (species directory, version, assembly, path).
pub fn installed(cache_dir: &Path) -> Vec<(String, u32, String, PathBuf)> {
    let mut v = Vec::new();
    let Ok(rd) = std::fs::read_dir(cache_dir) else { return v };
    for s in rd.flatten() {
        let sname = s.file_name().to_string_lossy().into_owned();
        if sname.starts_with('.') || !s.path().is_dir() {
            continue;
        }
        let Ok(rd2) = std::fs::read_dir(s.path()) else { continue };
        for d in rd2.flatten() {
            let dn = d.file_name().to_string_lossy().into_owned();
            let Some((ver, asm)) = dn.split_once('_') else { continue };
            let Ok(ver) = ver.parse::<u32>() else { continue };
            if d.path().join("info.txt").exists() {
                v.push((sname.clone(), ver, asm.to_string(), d.path()));
            }
        }
    }
    v.sort();
    v
}

fn split_kind(species_dir: &str) -> (String, String) {
    for k in ["refseq", "merged"] {
        if let Some(s) = species_dir.strip_suffix(&format!("_{k}")) {
            return (s.to_string(), k.to_string());
        }
    }
    (species_dir.to_string(), String::new())
}

/// The Ensembl release number of an installed cache.
fn ensembl_release(ver: u32, division: &str) -> u32 {
    if division == "vertebrates" || ver > 80 { ver } else { ver + 53 }
}

pub fn status(cache_dir: &Path, check: bool) -> Result<(), String> {
    let caches = installed(cache_dir);
    if caches.is_empty() {
        println!("No VEP caches in {}", cache_dir.display());
        return Ok(());
    }
    let latest = if check { ensdb::latest_release(ensdb::DEFAULT_FTP).ok() } else { ensdb::known_latest(cache_dir, true) };
    for (sd, ver, asm, path) in caches {
        let rec = Record::read(&path);
        let div = rec.as_ref().map(|r| r.division.clone()).unwrap_or_else(|| "vertebrates".into());
        let rel = ensembl_release(ver, &div);
        let state = match latest {
            Some(l) if l > rel => format!("OUTDATED: release {l} is available (vep-rs install --update)"),
            Some(_) => "current".into(),
            None => "unknown (could not check)".into(),
        };
        let fasta = match rec.as_ref().and_then(|r| r.fasta.clone()) {
            Some(_) => "with FASTA",
            None => "no FASTA",
        };
        let source = if rec.is_some() { "" } else { " (not installed by vep-rs)" };
        println!("{sd}\t{ver}_{asm}\t{fasta}\t{state}{source}");
    }
    Ok(())
}

/// Refresh every installed cache: install the newest release where one is
/// published, or reinstall a cache whose file changed on the server.
pub fn update(o: &Opts, remove_old: bool) -> Result<(), String> {
    let caches = installed(&o.cache_dir);
    if caches.is_empty() {
        return Err(format!("no VEP caches in {}; use vep-rs install --cache", o.cache_dir.display()));
    }
    let latest = ensdb::latest_release(&o.sites.ens)?;
    let _ = std::fs::write(o.cache_dir.join(".vep_rs_release"), format!("{latest} {}\n", ensdb::now()));
    // the newest installed copy of each species/kind/assembly
    let mut newest: HashMap<(String, String), (u32, PathBuf)> = HashMap::new();
    for (sd, ver, asm, path) in &caches {
        let e = newest.entry((sd.clone(), asm.clone())).or_insert((*ver, path.clone()));
        if *ver > e.0 {
            *e = (*ver, path.clone());
        }
    }
    let mut keys: Vec<_> = newest.into_iter().collect();
    keys.sort();
    for ((sd, asm), (ver, path)) in keys {
        let (species, kind) = split_kind(&sd);
        let rec = Record::read(&path);
        let div = rec.as_ref().map(|r| r.division.clone()).unwrap_or_else(|| o.division.clone());
        let rel = ensembl_release(ver, &div);
        let so = Opts { kind: kind.clone(), species: vec![species.clone()], ..o.clone_opts() };
        if latest > rel {
            say(o.quiet, &format!("{sd} {ver}_{asm}: release {latest} is available"));
            let cf = locate_cache(&o.sites, &div, &species, &kind, latest, Some(&asm))?;
            let dir = install_cache(&so, &species, &cf, latest)?;
            if rec.as_ref().is_some_and(|r| r.fasta.is_some()) || has_fasta(&path) {
                install_fasta(&so, &species, &cf.division, latest, &asm, &dir)?;
            }
            if remove_old {
                for (sd2, v2, a2, p2) in &caches {
                    if *sd2 == sd && *a2 == asm && *v2 < cf.version {
                        std::fs::remove_dir_all(p2).map_err(|e| format!("{}: {e}", p2.display()))?;
                        say(o.quiet, &format!("Removed {}", p2.display()));
                    }
                }
            }
            continue;
        }
        // same release: has the file changed on the server?
        match &rec {
            Some(r) => {
                let base = r.url.rsplit_once('/').map(|x| x.0.to_string()).unwrap_or_default();
                let file = r.url.rsplit('/').next().unwrap_or("").to_string();
                match checksums(&base).get(&file) {
                    Some(s) if *s != r.checksum => {
                        say(o.quiet, &format!("{sd} {ver}_{asm}: the cache file changed on the server; reinstalling"));
                        let cf = CacheFile { division: r.division.clone(), base, file, version: ver, assembly: asm.clone() };
                        install_cache(&so, &species, &cf, rel)?;
                    }
                    _ => say(o.quiet, &format!("{sd} {ver}_{asm}: current")),
                }
                if let Some((furl, fsum)) = &r.fasta {
                    let fbase = furl.rsplit_once('/').map(|x| x.0.to_string()).unwrap_or_default();
                    let ffile = furl.rsplit('/').next().unwrap_or("");
                    if checksums(&fbase).get(ffile).is_some_and(|s| s != fsum) {
                        say(o.quiet, &format!("{sd} {ver}_{asm}: the FASTA changed on the server; reinstalling it"));
                        install_fasta(&so, &species, &r.division, rel, &asm, &path)?;
                    }
                }
            }
            None => say(o.quiet, &format!("{sd} {ver}_{asm}: current (not installed by vep-rs, so changes to the file cannot be checked)")),
        }
    }
    Ok(())
}

fn has_fasta(dir: &Path) -> bool {
    std::fs::read_dir(dir).map(|rd| rd.flatten().any(|e| e.file_name().to_string_lossy().contains(".fa"))).unwrap_or(false)
}

impl Opts {
    fn clone_opts(&self) -> Opts {
        Opts {
            cache_dir: self.cache_dir.clone(),
            sites: self.sites.clone(),
            division: self.division.clone(),
            species: self.species.clone(),
            assembly: self.assembly.clone(),
            release: self.release,
            kind: self.kind.clone(),
            cache: self.cache,
            fasta: self.fasta,
            quiet: self.quiet,
            cache_url: self.cache_url.clone(),
            fasta_url: self.fasta_url.clone(),
            convert: self.convert,
        }
    }
}

/// The cache to install: from --CACHEURL when given (the newest release
/// there unless one was asked for), else from the release's directory.
fn locate(o: &Opts, species: &str, release: Option<u32>) -> Result<(CacheFile, u32), String> {
    if let Some(base) = &o.cache_url {
        let base = base.trim_end_matches('/').to_string();
        let names = ensdb::listing(&base)?;
        let mut files: Vec<(u32, String, String)> = cache_files(&names, species, &o.kind)
            .into_iter()
            .filter(|(v, asm, _)| release.is_none_or(|r| r == *v) && o.assembly.as_deref().is_none_or(|a| a.eq_ignore_ascii_case(asm)))
            .collect();
        files.sort();
        let (v, asm, f) = files.pop().ok_or_else(|| format!("no {species} cache at {base}"))?;
        let division = if o.division.is_empty() { "vertebrates".into() } else { o.division.clone() };
        return Ok((CacheFile { division, base, file: f, version: v, assembly: asm }, release.unwrap_or(v)));
    }
    let release = match release {
        Some(r) => r,
        None => ensdb::latest_release(&o.sites.ens)?,
    };
    Ok((locate_cache(&o.sites, &o.division, species, &o.kind, release, o.assembly.as_deref())?, release))
}

pub fn run(o: &Opts) -> Result<(), String> {
    let release = match (o.release, &o.cache_url) {
        (Some(r), _) => Some(r),
        (None, Some(_)) => None,
        (None, None) => Some(ensdb::latest_release(&o.sites.ens)?),
    };
    if let Some(release) = release {
        if release > crate::of::API_VERSION.parse::<u32>().unwrap_or(0) && !o.quiet {
            eprintln!(
                "Note: vep-rs implements VEP {} annotation; release {release} data uses the same formats",
                crate::of::API_VERSION
            );
        }
    }
    for species in &o.species {
        // INSTALL.pl's names for the RefSeq and merged caches
        let (species, kind) = match species.rsplit_once('_') {
            Some((sp, k)) if k == "refseq" || k == "merged" => (sp.to_string(), k.to_string()),
            _ => (species.clone(), o.kind.clone()),
        };
        let o = &Opts { kind, species: vec![], ..o.clone_opts() };
        let mut dir: Option<(PathBuf, String, String, u32)> = None;
        if o.cache {
            let (cf, rel) = locate(o, &species, release)?;
            let d = install_cache(o, &species, &cf, rel)?;
            if o.convert {
                let args: Vec<String> = ["--dir", &o.cache_dir.to_string_lossy(), "--species", &species_dir(&species, &o.kind), "--version", &format!("{}_{}", cf.version, cf.assembly), "--quiet"]
                    .iter()
                    .map(|s| s.to_string())
                    .collect();
                crate::convert_cache::cli(&args)?;
            }
            dir = Some((d, cf.division.clone(), cf.assembly.clone(), rel));
        }
        if o.fasta {
            let (d, div, asm, rel) = match dir {
                Some(x) => x,
                None => {
                    // FASTA only: into the cache directory it would belong to
                    let (cf, rel) = locate(o, &species, release)?;
                    let d = o.cache_dir.join(species_dir(&species, &o.kind)).join(format!("{}_{}", cf.version, cf.assembly));
                    (d, cf.division, cf.assembly, rel)
                }
            };
            let f = install_fasta(o, &species, &div, rel, &asm, &d)?;
            say(o.quiet, &format!("Installed FASTA {}", f.display()));
        }
    }
    Ok(())
}

/// INSTALL.pl's options and ours: (name, aliases, takes a value).
const OPTS: &[(&str, &[&str], bool)] = &[
    ("auto", &["a"], true),
    ("species", &["s"], true),
    ("assembly", &["y"], true),
    ("dir_cache", &["c", "cachedir", "cache_dir", "dir"], true),
    ("cache_version", &["e", "v", "version"], true),
    ("cache_url", &["u", "cacheurl"], true),
    ("fasta_url", &["f", "fastaurl"], true),
    ("url", &[], true),
    ("eg_url", &[], true),
    ("division", &[], true),
    ("plugins", &["g"], true),
    ("pluginsdir", &["r", "plugins_dir"], true),
    ("pluginurl", &["plugin_url"], true),
    ("skip_plugins", &[], true),
    ("destdir", &["d", "dest_dir"], true),
    ("bioperl", &["b", "bioperl_url"], true),
    ("githubtoken", &["github_token"], true),
    ("cache", &[], false),
    ("fasta", &[], false),
    ("refseq", &[], false),
    ("merged", &[], false),
    ("update", &[], false),
    ("status", &[], false),
    ("check", &[], false),
    ("remove_old", &[], false),
    ("quiet", &["q"], false),
    ("help", &["h"], false),
    ("no_update", &["n"], false),
    ("no_plugins", &[], false),
    ("convert", &["t"], false),
    ("prefer_bin", &["p"], false),
    ("test", &[], false),
    ("no_test", &[], false),
    ("no_htslib", &["l"], false),
    ("no_bioperl", &[], false),
    ("use_https_proto", &[], false),
];

/// INSTALL.pl reads VEP_{OPTION} environment variables for options not
/// given (its option names, e.g. VEP_CACHEDIR, VEP_SPECIES, VEP_AUTO).
const ENV_OPTS: &[(&str, &str)] = &[
    ("AUTO", "auto"), ("SPECIES", "species"), ("ASSEMBLY", "assembly"), ("CACHEDIR", "dir_cache"),
    ("CACHE_VERSION", "cache_version"), ("CACHEURL", "cache_url"), ("FASTAURL", "fasta_url"),
    ("PLUGINS", "plugins"), ("PLUGINSDIR", "pluginsdir"), ("DESTDIR", "destdir"), ("QUIET", "quiet"),
    ("NO_UPDATE", "no_update"), ("CONVERT", "convert"), ("NO_PLUGINS", "no_plugins"),
];

fn parse_opts(args: &[String]) -> Result<HashMap<String, String>, String> {
    let mut opts: HashMap<String, String> = HashMap::new();
    let mut i = 0;
    while i < args.len() {
        let a = args[i].trim_start_matches('-').to_ascii_lowercase();
        let (k, inline) = match a.split_once('=') {
            Some((k, v)) => (k.to_string(), Some(v.to_string())),
            None => (a.clone(), None),
        };
        let Some(&(name, _, takes)) = OPTS.iter().find(|(n, al, _)| *n == k || al.contains(&k.as_str())) else {
            return Err(format!("Unknown option: {k}\nERROR: Failed to parse arguments"));
        };
        if takes {
            let v = match inline {
                Some(v) => v,
                None => {
                    i += 1;
                    args.get(i).cloned().ok_or_else(|| format!("Option {k} requires an argument\nERROR: Failed to parse arguments"))?
                }
            };
            opts.insert(name.to_string(), v);
        } else {
            opts.insert(name.to_string(), "1".into());
        }
        i += 1;
    }
    for (env, name) in ENV_OPTS {
        if let Ok(v) = std::env::var(format!("VEP_{env}")) {
            if !v.is_empty() && !opts.contains_key(*name) {
                opts.insert(name.to_string(), v);
            }
        }
    }
    Ok(opts)
}

/// INSTALL.pl --AUTO p / --PLUGINS: the plugins are compiled into vep-rs,
/// so this only checks the names.
fn plugins_step(list: &str, quiet: bool) -> Result<(), String> {
    let names = crate::plugins::names();
    let wanted: Vec<&str> = if list.eq_ignore_ascii_case("all") { names.clone() } else { list.split(',').map(str::trim).filter(|s| !s.is_empty()).collect() };
    for w in &wanted {
        if !names.iter().any(|n| n.eq_ignore_ascii_case(w)) {
            return Err(format!("ERROR: No plugin named {w} (vep-rs has: {})", names.join(", ")));
        }
    }
    say(quiet, &format!("{} plugin(s) requested; all are built into vep-rs, nothing to download. Their data files are still needed.", wanted.len()));
    Ok(())
}

fn ask(prompt: &str) -> String {
    print!("{prompt}");
    let _ = std::io::stdout().flush();
    let mut s = String::new();
    let _ = std::io::stdin().read_line(&mut s);
    s.trim().to_string()
}

/// INSTALL.pl's questions, for a run in a terminal with nothing to do
/// given: which caches, then FASTA for them.
fn interactive(o: &mut Opts) -> Result<(), String> {
    println!("\nvep-rs needs no API, BioPerl or htslib installation: only data.");
    println!("\nThe VEP can either connect to remote or local databases, or use local cache files.\nUsing local cache files is the fastest and most efficient way to run the VEP");
    println!("Cache files will be stored in {}", o.cache_dir.display());
    if !ask("Do you want to install any cache files (y/n)? ").to_ascii_lowercase().starts_with('y') {
        println!("Skipping cache installation");
        return Ok(());
    }
    println!(" - getting list of available cache files");
    let (base, release) = match &o.cache_url {
        Some(u) => (u.trim_end_matches('/').to_string(), o.release),
        None => {
            let r = match o.release {
                Some(r) => r,
                None => ensdb::latest_release(&o.sites.ens)?,
            };
            (cache_base(&o.sites, &o.division, r), Some(r))
        }
    };
    let mut files: Vec<String> = ensdb::listing(&base)?.into_iter().filter(|n| n.ends_with(".tar.gz")).collect();
    files.sort_by(|a, b| a.contains("homo_sapiens").cmp(&b.contains("homo_sapiens")).then(a.cmp(b)));
    files.dedup();
    if files.is_empty() {
        return Err(format!("no cache files at {base}"));
    }
    for (i, f) in files.iter().enumerate() {
        println!("{} : {f}", i + 1);
    }
    let pick = ask("\nThe following species/files are available; which do you want (specify multiple separated by spaces or 0 for all): ");
    let mut chosen: Vec<&String> = Vec::new();
    for t in pick.split_whitespace() {
        let n: usize = t.parse().map_err(|_| format!("ERROR: {t} is not a number"))?;
        if n == 0 {
            chosen = files.iter().collect();
            break;
        }
        chosen.push(files.get(n - 1).ok_or_else(|| format!("ERROR: no file numbered {n}"))?);
    }
    let fasta = ask("\nThe FASTA file should be installed if you wish to use --hgvs and --check_ref.\nDo you want to install FASTA files for these caches (y/n)? ").to_ascii_lowercase().starts_with('y');
    for f in chosen {
        // {species}[_refseq|_merged]_vep_{version}_{assembly}.tar.gz
        let Some((sp, rest)) = f.split_once("_vep_") else { continue };
        let asm = rest.trim_end_matches(".tar.gz").split_once('_').map(|x| x.1.to_string());
        let run_o = Opts { species: vec![sp.to_string()], assembly: asm, cache_url: Some(base.clone()), release, cache: true, fasta, ..o.clone_opts() };
        run(&run_o)?;
    }
    println!("\nAll done");
    Ok(())
}

pub fn cli(args: &[String]) -> Result<(), String> {
    let opts = parse_opts(args)?;
    if opts.contains_key("help") {
        print!("{USAGE}");
        return Ok(());
    }
    let auto = opts.get("auto").cloned().unwrap_or_default().to_ascii_lowercase();
    if opts.contains_key("auto") && (auto.is_empty() || !auto.chars().all(|c| "alcfp".contains(c))) {
        return Err("ERROR: Failed to parse AUTO string - must contain any of a (API), l (FAIDX/htslib), c (cache), f (FASTA), p (plugins)".into());
    }
    let quiet = opts.contains_key("quiet");
    if auto.contains('a') || auto.contains('l') {
        say(quiet, "vep-rs has no Perl API, BioPerl or htslib to install: skipping those steps");
    }
    let cache = opts.contains_key("cache") || auto.contains('c');
    let fasta = opts.contains_key("fasta") || auto.contains('f');
    let cache_dir = opts
        .get("dir_cache")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(std::env::var("HOME").unwrap_or_else(|_| ".".into())).join(".vep"));
    let sites = Sites {
        ens: opts.get("url").map(|u| u.trim_end_matches('/').to_string()).unwrap_or_else(|| ensdb::DEFAULT_FTP.into()),
        eg: opts.get("eg_url").map(|u| u.trim_end_matches('/').to_string()).unwrap_or_else(|| ensdb::DEFAULT_EG_FTP.into()),
    };
    if opts.contains_key("status") {
        return status(&cache_dir, opts.contains_key("check"));
    }
    if auto.contains('p') || (opts.contains_key("plugins") && !opts.contains_key("no_plugins")) {
        let list = opts.get("plugins").ok_or("ERROR: No plugins specified")?;
        plugins_step(list, quiet)?;
    }
    if auto.contains(['c', 'f']) && !opts.contains_key("species") {
        return Err("ERROR: No species specified".into());
    }
    let species: Vec<String> = opts
        .get("species")
        .map(|s| s.split(',').map(|x| x.trim().to_ascii_lowercase()).map(|x| if x == "human" { "homo_sapiens".into() } else { x }).collect())
        .unwrap_or_else(|| vec!["homo_sapiens".into()]);
    let release = match opts.get("cache_version") {
        Some(v) => Some(v.parse::<u32>().map_err(|_| format!("--cache_version {v}: not a release number"))?),
        None => None,
    };
    let mut o = Opts {
        cache_dir,
        sites,
        division: opts.get("division").cloned().unwrap_or_else(|| "vertebrates".into()),
        species,
        assembly: opts.get("assembly").cloned(),
        release,
        kind: if opts.contains_key("refseq") {
            "refseq".into()
        } else if opts.contains_key("merged") {
            "merged".into()
        } else {
            String::new()
        },
        cache,
        fasta,
        quiet,
        cache_url: opts.get("cache_url").cloned(),
        fasta_url: opts.get("fasta_url").cloned(),
        convert: opts.contains_key("convert"),
    };
    if opts.contains_key("update") {
        return update(&o, opts.contains_key("remove_old"));
    }
    if !cache && !fasta {
        if opts.contains_key("auto") || opts.contains_key("plugins") {
            return Ok(());
        }
        use std::io::IsTerminal;
        if std::io::stdin().is_terminal() {
            return interactive(&mut o);
        }
        print!("{USAGE}");
        return Err("nothing to install: give --cache and/or --fasta (or --AUTO cf)".into());
    }
    // --SPECIES all: every cache in the listing
    if o.species.iter().any(|s| s == "all") && cache {
        let base = match &o.cache_url {
            Some(u) => u.trim_end_matches('/').to_string(),
            None => cache_base(&o.sites, &o.division, match o.release {
                Some(r) => r,
                None => ensdb::latest_release(&o.sites.ens)?,
            }),
        };
        let mut sp: Vec<String> = ensdb::listing(&base)?
            .into_iter()
            .filter(|n| n.ends_with(".tar.gz"))
            .filter_map(|n| n.split_once("_vep_").map(|x| x.0.to_string()))
            .collect();
        sp.sort();
        sp.dedup();
        o.species = sp;
    }
    run(&o)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header(name: &str, size: usize, kind: u8) -> Vec<u8> {
        let mut h = vec![0u8; 512];
        h[..name.len()].copy_from_slice(name.as_bytes());
        let s = format!("{size:011o}\0");
        h[124..136].copy_from_slice(s.as_bytes());
        h[156] = kind;
        h[257..262].copy_from_slice(b"ustar");
        h
    }

    #[test]
    fn untar_files_and_refuses_escapes() {
        let mut t = header("a/", 0, b'5');
        t.extend(header("a/b.txt", 5, b'0'));
        let mut d = b"hello".to_vec();
        d.resize(512, 0);
        t.extend(d);
        t.extend(vec![0u8; 1024]);
        let dir = std::env::temp_dir().join(format!("vep_rs_untar_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        assert_eq!(untar(&t[..], &dir).unwrap(), 1);
        assert_eq!(std::fs::read_to_string(dir.join("a/b.txt")).unwrap(), "hello");
        let mut bad = header("../x", 0, b'0');
        bad.extend(vec![0u8; 1024]);
        assert!(untar(&bad[..], &dir).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn cache_names() {
        let n = vec!["homo_sapiens_vep_115_GRCh38.tar.gz".to_string(), "homo_sapiens_refseq_vep_115_GRCh37.tar.gz".into()];
        assert_eq!(cache_files(&n, "homo_sapiens", ""), vec![(115, "GRCh38".into(), n[0].clone())]);
        assert_eq!(cache_files(&n, "homo_sapiens", "refseq"), vec![(115, "GRCh37".into(), n[1].clone())]);
    }
}
