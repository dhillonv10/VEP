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

Options (INSTALL.pl names work too, in any case):
  --cache | --fasta | --AUTO cf     what to install (c = cache, f = FASTA)
  --species LIST                    comma-separated species (default homo_sapiens)
  --assembly NAME                   e.g. GRCh38, GRCh37 (default: the newest)
  --cache_version N                 Ensembl release (default: the newest)
  --refseq | --merged               the RefSeq or merged cache
  --division D                      vertebrates (default), fungi, plants, metazoa, protists
  --dir_cache | --CACHEDIR DIR      default $HOME/.vep
  --url URL / --eg_url URL          Ensembl / Ensembl Genomes FTP bases
  --remove_old                      after --update, delete the older releases
  --quiet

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
    let base = fasta_base(&o.sites, division, release, species);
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
        }
    }
}

pub fn run(o: &Opts) -> Result<(), String> {
    let release = match o.release {
        Some(r) => r,
        None => ensdb::latest_release(&o.sites.ens)?,
    };
    if release > crate::of::API_VERSION.parse::<u32>().unwrap_or(0) && !o.quiet {
        eprintln!(
            "Note: vep-rs implements VEP {} annotation; release {release} data uses the same formats",
            crate::of::API_VERSION
        );
    }
    for species in &o.species {
        let mut dir: Option<(PathBuf, String, String)> = None;
        if o.cache {
            let cf = locate_cache(&o.sites, &o.division, species, &o.kind, release, o.assembly.as_deref())?;
            let d = install_cache(o, species, &cf, release)?;
            dir = Some((d, cf.division.clone(), cf.assembly.clone()));
        }
        if o.fasta {
            let (d, div, asm) = match dir {
                Some(x) => x,
                None => {
                    // FASTA only: into the cache directory it would belong to
                    let cf = locate_cache(&o.sites, &o.division, species, &o.kind, release, o.assembly.as_deref())?;
                    let d = o.cache_dir.join(species_dir(species, &o.kind)).join(format!("{}_{}", cf.version, cf.assembly));
                    (d, cf.division, cf.assembly)
                }
            };
            let f = install_fasta(o, species, &div, release, &asm, &d)?;
            say(o.quiet, &format!("Installed FASTA {}", f.display()));
        }
    }
    Ok(())
}

pub fn cli(args: &[String]) -> Result<(), String> {
    let mut opts: HashMap<String, String> = HashMap::new();
    let flags = ["cache", "fasta", "refseq", "merged", "update", "status", "check", "remove_old", "quiet", "help", "no_update"];
    let mut i = 0;
    while i < args.len() {
        let a = args[i].trim_start_matches('-').to_ascii_lowercase();
        let (k, inline) = match a.split_once('=') {
            Some((k, v)) => (k.to_string(), Some(v.to_string())),
            None => (a.clone(), None),
        };
        let k = match k.as_str() {
            "a" => "auto".into(),
            "s" => "species".into(),
            "y" => "assembly".into(),
            "c" | "cachedir" => "dir_cache".into(),
            "v" | "version" => "cache_version".into(),
            "q" => "quiet".into(),
            "u" => "update".into(),
            _ => k,
        };
        if flags.contains(&k.as_str()) {
            opts.insert(k, "1".into());
        } else {
            let v = match inline {
                Some(v) => v,
                None => {
                    i += 1;
                    args.get(i).cloned().ok_or_else(|| format!("--{k} needs a value"))?
                }
            };
            opts.insert(k, v);
        }
        i += 1;
    }
    if opts.contains_key("help") {
        print!("{USAGE}");
        return Ok(());
    }
    let auto = opts.get("auto").cloned().unwrap_or_default().to_ascii_lowercase();
    let cache = opts.contains_key("cache") || auto.contains('c') || auto.contains('a');
    let fasta = opts.contains_key("fasta") || auto.contains('f') || auto.contains('a');
    let cache_dir = opts
        .get("dir_cache")
        .or(opts.get("dir"))
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(std::env::var("HOME").unwrap_or_else(|_| ".".into())).join(".vep"));
    let sites = Sites {
        ens: opts.get("url").map(|u| u.trim_end_matches('/').to_string()).unwrap_or_else(|| ensdb::DEFAULT_FTP.into()),
        eg: opts.get("eg_url").map(|u| u.trim_end_matches('/').to_string()).unwrap_or_else(|| ensdb::DEFAULT_EG_FTP.into()),
    };
    let quiet = opts.contains_key("quiet");
    if opts.contains_key("status") {
        return status(&cache_dir, opts.contains_key("check"));
    }
    let species: Vec<String> = opts
        .get("species")
        .map(|s| s.split(',').map(|x| x.trim().to_ascii_lowercase()).map(|x| if x == "human" { "homo_sapiens".into() } else { x }).collect())
        .unwrap_or_else(|| vec!["homo_sapiens".into()]);
    let release = match opts.get("cache_version") {
        Some(v) => Some(v.parse::<u32>().map_err(|_| format!("--cache_version {v}: not a release number"))?),
        None => None,
    };
    let o = Opts {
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
    };
    if opts.contains_key("update") {
        return update(&o, opts.contains_key("remove_old"));
    }
    if !cache && !fasta {
        print!("{USAGE}");
        return Err("nothing to install: give --cache and/or --fasta (or --AUTO cf)".into());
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
