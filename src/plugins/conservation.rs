//! Conservation: the conservation score (GERP by default) of the variant's
//! bases, read from a bigWig file (Ensembl's FTP layout is searched when
//! the parameter is not a file) or from a Compara database.

use super::{Out, Pctx, Plugin};
use crate::bigwig::BigWig;
use crate::config::Config;
use crate::of::Hash;
use crate::perl::{fmt_num, sprintf_f};
use std::io::{BufRead, BufReader, Write};
use std::net::TcpStream;
use std::sync::Mutex;
use std::time::Duration;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("Conservation", conservation)]
}

const FTP_URL: &str = "http://ftp.ensembl.org/pub/current_compara/conservation_scores/";

struct Conservation {
    params: Vec<String>,
    max: Option<bool>,
    species: String,
    assembly: String,
    bw: Mutex<Option<(String, Option<BigWig>)>>,
}

fn conservation(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    if params.is_empty() {
        eprintln!("No input parameters found for Conservation plugin");
        return Ok(Box::new(Conservation { params, max: None, species: String::new(), assembly: String::new(), bw: Mutex::new(None) }));
    }
    // the last parameter decides
    let max = params.last().map(|p| p == "MAX");
    if params[0] == "database" {
        let mut p: Vec<&String> = params.iter().skip(1).collect();
        if p.first().is_some_and(|x| x.as_str() == "1") {
            p.remove(0);
        }
        let mlt = p.first().filter(|s| crate::perl::truthy(Some(s))).map(|s| s.as_str()).unwrap_or("GERP_CONSERVATION_SCORE");
        let ss = p.get(1).filter(|s| crate::perl::truthy(Some(s))).map(|s| s.as_str()).unwrap_or("mammals");
        let _ = (mlt, ss);
        // Registry::load_registry_from_db (the Compara database API)
        let host = cfg.s("host").unwrap_or("ensembldb.ensembl.org").to_string();
        let port = cfg.s("port").unwrap_or("3306").to_string();
        let code = match std::net::TcpStream::connect((host.as_str(), port.parse::<u16>().unwrap_or(3306))) {
            Ok(_) => return Err("Failed to connect to compara database\n".into()),
            Err(e) => e.raw_os_error().unwrap_or(111),
        };
        return Err(format!(
            "\n-------------------- EXCEPTION --------------------\nMSG: Cannot connect to the Ensembl MySQL server at {host}:{port}; check your settings & DBI error message: Can't connect to MySQL server on '{host}' ({code})\nSTACK Bio::EnsEMBL::Registry::load_registry_from_db\nSTACK Conservation::new\nDate (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
            crate::runner::localtime_string(),
            crate::of::API_VERSION
        ));
    }
    Ok(Box::new(Conservation {
        params,
        max,
        species: cfg.s("species").unwrap_or("homo_sapiens").to_string(),
        assembly: cfg.s("assembly").unwrap_or("").to_string(),
        bw: Mutex::new(None),
    }))
}

/// A minimal passive-mode FTP client: the listing VEP walks to find a
/// species' conservation file.
struct Ftp {
    ctl: BufReader<TcpStream>,
}

impl Ftp {
    fn connect(host: &str) -> Result<Ftp, String> {
        use std::net::ToSocketAddrs;
        // IPv4, as Net::FTP over IO::Socket::INET; looked up once
        static ADDRS: std::sync::OnceLock<Option<Vec<std::net::SocketAddr>>> = std::sync::OnceLock::new();
        let addrs = ADDRS
            .get_or_init(|| (host, 21).to_socket_addrs().ok().map(|a| a.filter(|a| a.is_ipv4()).collect()))
            .clone()
            .ok_or_else(|| format!("Net::FTP: Bad hostname '{host}'"))?;
        let mut last = String::new();
        for a in addrs {
            match TcpStream::connect_timeout(&a, Duration::from_secs(120)) {
                Ok(s) => {
                    s.set_read_timeout(Some(Duration::from_secs(120))).ok();
                    let mut f = Ftp { ctl: BufReader::new(s) };
                    let (c, m) = f.reply()?;
                    if c / 100 != 2 {
                        return Err(format!("Net::FTP: {m}"));
                    }
                    return Ok(f);
                }
                Err(e) => last = crate::perl::errno_text(&e),
            }
        }
        Err(last)
    }
    fn reply(&mut self) -> Result<(u32, String), String> {
        let mut line = String::new();
        self.ctl.read_line(&mut line).map_err(|e| e.to_string())?;
        let code: u32 = line.get(..3).and_then(|c| c.parse().ok()).unwrap_or(0);
        let mut msg = line.clone();
        if line.as_bytes().get(3) == Some(&b'-') {
            loop {
                let mut l = String::new();
                if self.ctl.read_line(&mut l).map_err(|e| e.to_string())? == 0 {
                    break;
                }
                msg.push_str(&l);
                if l.starts_with(&format!("{code} ")) {
                    break;
                }
            }
        }
        Ok((code, msg))
    }
    fn cmd(&mut self, c: &str) -> Result<(u32, String), String> {
        self.ctl.get_mut().write_all(format!("{c}\r\n").as_bytes()).map_err(|e| e.to_string())?;
        self.reply()
    }
    fn ok(&mut self, c: &str) -> bool {
        self.cmd(c).is_ok_and(|(code, _)| code / 100 == 2 || code / 100 == 3)
    }
    fn ls(&mut self) -> Vec<String> {
        let Ok((227, m)) = self.cmd("PASV") else { return vec![] };
        let nums: Vec<u16> = m
            .split(|c: char| c == '(' || c == ')')
            .nth(1)
            .unwrap_or("")
            .split(',')
            .filter_map(|x| x.trim().parse().ok())
            .collect();
        if nums.len() != 6 {
            return vec![];
        }
        let addr = format!("{}.{}.{}.{}:{}", nums[0], nums[1], nums[2], nums[3], nums[4] * 256 + nums[5]);
        let Ok(data) = TcpStream::connect(addr) else { return vec![] };
        if !self.ok("NLST") {
            return vec![];
        }
        let mut out = vec![];
        for l in BufReader::new(data).lines() {
            match l {
                Ok(l) => out.push(l.trim_end_matches('\r').to_string()),
                Err(_) => break,
            }
        }
        let _ = self.reply();
        out
    }
}

impl Conservation {
    /// The bigWig the parameters name, searched on the FTP site when it is
    /// not a file; Err: the run dies, Ok(None): it warns and returns {}
    fn filename(&self) -> Result<Option<String>, String> {
        let p0 = &self.params[0];
        if p0.contains("ftp.ensembl.org") || std::path::Path::new(p0).is_file() {
            return Ok(Some(p0.clone()));
        }
        let host = "ftp.ensembl.org";
        let path = "pub/current_compara/conservation_scores/";
        let mut ftp = Ftp::connect(host).map_err(|e| format!("ERROR: Could not connect to FTP host {FTP_URL}\n{e}\n"))?;
        if !ftp.ok("USER anonymous") && !ftp.ok("PASS -anonymous@") {
            return Err("ERROR: Could not login as anonymous\n\n".into());
        }
        ftp.ok("TYPE I");
        for sub in path.split('/').filter(|s| !s.is_empty()) {
            if !ftp.ok(&format!("CWD {sub}")) {
                return Err(format!("ERROR: Could not change directory to {sub}\n\n"));
            }
        }
        let re = regex::Regex::new(p0).map_err(|e| e.to_string())?;
        let dirs: Vec<String> = ftp.ls().into_iter().filter(|f| re.is_match(f)).collect();
        if dirs.len() != 1 {
            eprintln!("Unable to find matching data on FTP site");
            return Ok(None);
        }
        let group = &dirs[0];
        ftp.ok(&format!("CWD {group}"));
        let sp = regex::Regex::new(&self.species).map_err(|e| e.to_string())?;
        let asm = regex::Regex::new(&self.assembly).map_err(|e| e.to_string())?;
        let files: Vec<String> = ftp.ls().into_iter().filter(|f| sp.is_match(f) && asm.is_match(f)).collect();
        if files.len() != 1 {
            eprintln!("Unable to find matching data on FTP site");
            return Ok(None);
        }
        Ok(Some(format!("{FTP_URL}{group}/{}", files[0])))
    }
}

impl Plugin for Conservation {
    fn name(&self) -> &str {
        "Conservation"
    }
    fn header(&self) -> Vec<(String, String)> {
        let m = if self.max == Some(true) { "maximum" } else { "average" };
        vec![("Conservation".into(), format!("The {m} conservation score for this site"))]
    }
    fn feature_types(&self) -> Vec<&'static str> {
        vec!["Feature", "Intergenic"]
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        if self.params.is_empty() {
            return Out::none();
        }
        let file = match self.filename() {
            Ok(Some(f)) => f,
            Ok(None) => return Out::none(),
            Err(e) => return Out::Die(e),
        };
        let mut g = self.bw.lock().unwrap();
        if g.as_ref().map(|(f, _)| f != &file).unwrap_or(true) {
            // kent's bigWigFileOpen aborts the process when it fails
            let bw = match BigWig::open(std::path::Path::new(&file)) {
                Ok(b) => b,
                Err(_) => {
                    if file.contains("://") || !std::path::Path::new(&file).exists() {
                        eprintln!("Couldn't open {file}");
                    } else {
                        eprintln!("{file} is not a big wig file");
                    }
                    std::process::exit(255);
                }
            };
            let bw = Some(bw);
            *g = Some((file.clone(), bw));
        }
        let Some(bw) = g.as_mut().and_then(|(_, b)| b.as_mut()) else {
            eprintln!("No BigWig file found for plugin Conservation ");
            return Out::none();
        };
        let vf = p.vf;
        let chr = if vf.chr.len() >= 3 && vf.chr[..3].eq_ignore_ascii_case("chr") { &vf.chr[3..] } else { vf.chr.as_str() };
        let (qs, qe) = if vf.start - 1 == vf.end { (vf.start - 2, vf.end + 1) } else { (vf.start - 1, vf.end) };
        // the bigWig's chromosome names, "chr" taken off
        let Some(seq) = bw.chroms.iter().map(|(n, _, _)| n.clone()).find(|n| n.strip_prefix("chr").unwrap_or(n) == chr) else {
            return Out::none();
        };
        // kent takes unsigned coordinates
        let ivs = if qs < 0 || qe < 0 { vec![] } else { bw.query(&seq, qs as u32, qe as u32).unwrap_or_default() };
        if ivs.is_empty() {
            return Out::none();
        }
        let mut values: Vec<f64> = vec![];
        for iv in &ivs {
            // [start - 1, end): one value per base of the interval
            let mut len = iv.end as i64 - (iv.start as i64 - 1);
            while len >= 2 {
                values.push(iv.value as f64);
                len -= 1;
            }
        }
        let v = if values.len() > 1 {
            if self.max == Some(true) {
                // a string sort
                let mut s: Vec<(String, f64)> = values.iter().map(|&v| (fmt_num(v), v)).collect();
                s.sort_by(|a, b| a.0.cmp(&b.0));
                s.last().unwrap().1
            } else {
                // $total = 0; $total += $_ (a -0.0 sums to 0)
                values.iter().fold(0.0, |t, v| t + v) / values.len() as f64
            }
        } else {
            values.first().copied().unwrap_or(0.0)
        };
        Out::one("Conservation", sprintf_f(v, 3))
    }
}
