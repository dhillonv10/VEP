//! A small HTTPS client for the remote data VEP reads over the network
//! (REST APIs plugins call, remote tabix/bigWig files). It goes through
//! the proxy named in HTTPS_PROXY/ALL_PROXY and trusts the system's
//! certificate store (SSL_CERT_FILE included).

use std::io::Read;
use std::sync::OnceLock;
use std::time::Duration;

pub struct Response {
    pub status: u16,
    pub body: Vec<u8>,
}

#[derive(Default)]
pub struct Request<'a> {
    pub user_agent: Option<&'a str>,
    /// HTTP basic authentication (user, password)
    pub basic_auth: Option<(String, String)>,
    pub headers: Vec<(&'a str, String)>,
    pub timeout_secs: Option<u64>,
}

/// The proxy for a URL, as curl and LWP choose it: https_proxy for https
/// URLs, http_proxy for http ones, nothing for hosts in no_proxy.
fn proxy_for(url: &str) -> Option<String> {
    let env = |k: &str| std::env::var(k).ok().or_else(|| std::env::var(k.to_ascii_uppercase()).ok()).filter(|v| !v.is_empty());
    let https = url.starts_with("https://");
    let host = url.split("://").nth(1).unwrap_or("").split(['/', ':', '?']).next().unwrap_or("").to_ascii_lowercase();
    if let Some(np) = env("no_proxy") {
        for d in np.split(',').map(|d| d.trim().trim_start_matches("*.").trim_start_matches('.').to_ascii_lowercase()) {
            if !d.is_empty() && (d == "*" || host == d || host.ends_with(&format!(".{d}"))) {
                return None;
            }
        }
    }
    if https { env("https_proxy") } else { env("http_proxy") }.or_else(|| env("all_proxy"))
}

fn agent(url: &str) -> ureq::Agent {
    static A: OnceLock<std::sync::Mutex<std::collections::HashMap<Option<String>, ureq::Agent>>> = OnceLock::new();
    let proxy = proxy_for(url);
    let mut m = A.get_or_init(Default::default).lock().unwrap();
    m.entry(proxy.clone())
        .or_insert_with(|| {
            let mut b = ureq::AgentBuilder::new().timeout_connect(Duration::from_secs(30));
            if let Some(p) = proxy.as_deref().and_then(|p| ureq::Proxy::new(p).ok()) {
                b = b.proxy(p);
            }
            if let Ok(tls) = native_tls_config() {
                b = b.tls_config(std::sync::Arc::new(tls));
            }
            b.build()
        })
        .clone()
}

/// rustls with the system roots plus SSL_CERT_FILE, when set.
/// rustls with the system roots (and SSL_CERT_FILE), for other TLS users.
pub fn rustls_config() -> Result<rustls::ClientConfig, String> {
    native_tls_config()
}

#[allow(deprecated)]
fn native_tls_config() -> Result<rustls::ClientConfig, String> {
    let mut roots = rustls::RootCertStore::empty();
    for c in rustls_native_certs::load_native_certs().unwrap_or_default() {
        let _ = roots.add(c);
    }
    if let Ok(f) = std::env::var("SSL_CERT_FILE") {
        if let Ok(pem) = std::fs::read(&f) {
            for c in rustls_pemfile::certs(&mut &pem[..]).flatten() {
                let _ = roots.add(c);
            }
        }
    }
    if roots.is_empty() {
        return Err("no root certificates".into());
    }
    let provider = std::sync::Arc::new(rustls::crypto::ring::default_provider());
    Ok(rustls::ClientConfig::builder_with_provider(provider)
        .with_safe_default_protocol_versions()
        .map_err(|e| e.to_string())?
        .with_root_certificates(roots)
        .with_no_client_auth())
}

/// A local path given where a URL is expected: `file://PATH`, or any
/// location without a scheme (a mirror of the Ensembl FTP site on disk,
/// as INSTALL.pl's --CACHEURL accepts).
pub fn local_path(url: &str) -> Option<std::path::PathBuf> {
    if let Some(p) = url.strip_prefix("file://") {
        return Some(p.into());
    }
    if url.contains("://") {
        return None;
    }
    Some(url.into())
}

/// A local file as a response (200, or 404 when missing); a directory as
/// an HTML index with one href per entry, as a web server lists it.
fn get_local(p: &std::path::Path) -> Response {
    if p.is_dir() {
        let mut names: Vec<String> = std::fs::read_dir(p)
            .map(|d| d.flatten().map(|e| {
                let n = e.file_name().to_string_lossy().into_owned();
                if e.path().is_dir() { format!("{n}/") } else { n }
            }).collect())
            .unwrap_or_default();
        names.sort();
        let body: String = names.iter().map(|n| format!("<a href=\"{n}\">{n}</a>\n")).collect();
        return Response { status: 200, body: body.into_bytes() };
    }
    match std::fs::read(p) {
        Ok(b) => Response { status: 200, body: b },
        Err(_) => Response { status: 404, body: Vec::new() },
    }
}

/// GET a URL. A response with an HTTP error status is returned as such
/// (status and body); only transport failures are errors.
pub fn get(url: &str, r: &Request) -> Result<Response, String> {
    if let Some(p) = local_path(url) {
        return Ok(get_local(&p));
    }
    let mut req = agent(url).get(url);
    if let Some(ua) = r.user_agent {
        req = req.set("User-Agent", ua);
    }
    if let Some((u, p)) = &r.basic_auth {
        req = req.set("Authorization", &format!("Basic {}", base64(format!("{u}:{p}").as_bytes())));
    }
    for (k, v) in &r.headers {
        req = req.set(k, v);
    }
    if let Some(t) = r.timeout_secs {
        req = req.timeout(Duration::from_secs(t));
    }
    let resp = match req.call() {
        Ok(r) => r,
        Err(ureq::Error::Status(_, r)) => r,
        Err(e) => return Err(e.to_string()),
    };
    let status = resp.status();
    let mut body = Vec::new();
    resp.into_reader().read_to_end(&mut body).map_err(|e| e.to_string())?;
    Ok(Response { status, body })
}

/// POST a body with a content type and extra headers.
pub fn post(url: &str, body: &str, content_type: &str, headers: &[(&str, &str)]) -> Result<Response, String> {
    let mut req = agent(url).post(url).set("Content-Type", content_type);
    for (k, v) in headers {
        req = req.set(k, v);
    }
    let resp = match req.send_string(body) {
        Ok(r) => r,
        Err(ureq::Error::Status(_, r)) => r,
        Err(e) => return Err(e.to_string()),
    };
    let status = resp.status();
    let mut out = Vec::new();
    resp.into_reader().read_to_end(&mut out).map_err(|e| e.to_string())?;
    Ok(Response { status, body: out })
}

/// GET a URL and stream its body. Non-2xx statuses are errors.
pub fn get_reader(url: &str) -> Result<Box<dyn Read + Send + Sync>, String> {
    if let Some(p) = local_path(url) {
        return std::fs::File::open(&p).map(|f| Box::new(f) as Box<dyn Read + Send + Sync>).map_err(|e| format!("{}: {e}", p.display()));
    }
    match agent(url).get(url).call() {
        Ok(r) => Ok(Box::new(r.into_reader())),
        Err(ureq::Error::Status(c, _)) => Err(format!("HTTP {c} for {url}")),
        Err(e) => Err(format!("{e} ({url})")),
    }
}

pub fn base64(b: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::new();
    for c in b.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            if i <= c.len() {
                out.push(T[(n >> (18 - 6 * i) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

/// The login and password ~/.netrc holds for a host (curl --netrc).
pub fn netrc(host: &str) -> Option<(String, String)> {
    let home = std::env::var("HOME").ok()?;
    let text = std::fs::read_to_string(format!("{home}/.netrc")).ok()?;
    let toks: Vec<&str> = text.split_whitespace().collect();
    let (mut i, mut cur): (usize, Option<bool>) = (0, None);
    let (mut login, mut pass) = (None, None);
    while i < toks.len() {
        match toks[i] {
            "machine" => {
                if cur == Some(true) {
                    break;
                }
                cur = Some(toks.get(i + 1) == Some(&host));
                i += 1;
            }
            "default" => {
                if cur == Some(true) {
                    break;
                }
                cur = Some(true);
            }
            "login" if cur == Some(true) => {
                login = toks.get(i + 1).map(|s| s.to_string());
                i += 1;
            }
            "password" if cur == Some(true) => {
                pass = toks.get(i + 1).map(|s| s.to_string());
                i += 1;
            }
            _ => {}
        }
        i += 1;
    }
    Some((login?, pass.unwrap_or_default()))
}

#[cfg(test)]
mod tests {
    #[test]
    fn b64() {
        assert_eq!(super::base64(b"user:pass"), "dXNlcjpwYXNz");
        assert_eq!(super::base64(b"ab"), "YWI=");
    }
}

/// FTP (htslib's hfile reads ftp:// URLs too): up to `len` bytes of a file
/// from `start` (to the end when `len` is None), by passive-mode RETR after
/// REST on a fresh anonymous session (or the URL's or .netrc's login).
/// None when the server says the file is not there.
pub fn ftp_get(url: &str, start: u64, len: Option<u64>) -> Result<Option<Vec<u8>>, String> {
    use std::io::{BufRead, BufReader, Write};
    use std::net::TcpStream;
    let rest = url.strip_prefix("ftp://").or_else(|| url.strip_prefix("FTP://")).ok_or("not an ftp URL")?;
    let (auth_host, path) = rest.split_once('/').map(|(h, p)| (h, format!("/{p}"))).unwrap_or((rest, "/".into()));
    let (login, hostport) = match auth_host.rsplit_once('@') {
        Some((l, h)) => (Some(l), h),
        None => (None, auth_host),
    };
    let (host, port) = match hostport.rsplit_once(':') {
        Some((h, p)) if p.parse::<u16>().is_ok() => (h.to_string(), p.parse::<u16>().unwrap()),
        _ => (hostport.to_string(), 21),
    };
    let (user, pass) = match login {
        Some(l) => match l.split_once(':') {
            Some((u, p)) => (u.to_string(), p.to_string()),
            None => (l.to_string(), String::new()),
        },
        None => netrc(&host).unwrap_or(("anonymous".into(), "anonymous@".into())),
    };
    let path = percent_decode(&path);
    let err = |e: std::io::Error| format!("{url}: {e}");
    let ctrl = TcpStream::connect((host.as_str(), port)).map_err(err)?;
    ctrl.set_read_timeout(Some(Duration::from_secs(120))).map_err(err)?;
    let mut w = ctrl.try_clone().map_err(err)?;
    let mut r = BufReader::new(ctrl);
    // a reply: (code, text), multi-line replies read to their last line
    let reply = |r: &mut BufReader<TcpStream>| -> Result<(u32, String), String> {
        let mut line = String::new();
        r.read_line(&mut line).map_err(err)?;
        let code: u32 = line.get(..3).and_then(|c| c.parse().ok()).ok_or_else(|| format!("{url}: bad FTP reply '{}'", line.trim_end()))?;
        let mut text = line.clone();
        if line.as_bytes().get(3) == Some(&b'-') {
            loop {
                line.clear();
                if r.read_line(&mut line).map_err(err)? == 0 {
                    break;
                }
                text.push_str(&line);
                if line.starts_with(&format!("{code} ")) {
                    break;
                }
            }
        }
        Ok((code, text))
    };
    let cmd = |r: &mut BufReader<TcpStream>, w: &mut TcpStream, c: &str| -> Result<(u32, String), String> {
        w.write_all(format!("{c}\r\n").as_bytes()).map_err(err)?;
        reply(r)
    };
    let (c, t) = reply(&mut r)?;
    if c != 220 {
        return Err(format!("{url}: FTP server says {}", t.trim_end()));
    }
    let (c, t) = cmd(&mut r, &mut w, &format!("USER {user}"))?;
    if c == 331 {
        let (c, t) = cmd(&mut r, &mut w, &format!("PASS {pass}"))?;
        if c != 230 && c != 202 {
            return Err(format!("{url}: FTP login failed: {}", t.trim_end()));
        }
    } else if c != 230 {
        return Err(format!("{url}: FTP login failed: {}", t.trim_end()));
    }
    cmd(&mut r, &mut w, "TYPE I")?;
    // the data connection: EPSV, else PASV
    let (c, t) = cmd(&mut r, &mut w, "EPSV")?;
    let data_addr = if c == 229 {
        let p = t.split("|||").nth(1).and_then(|s| s.split('|').next()).and_then(|s| s.parse::<u16>().ok()).ok_or_else(|| format!("{url}: bad EPSV reply"))?;
        (host.clone(), p)
    } else {
        let (c, t) = cmd(&mut r, &mut w, "PASV")?;
        if c != 227 {
            return Err(format!("{url}: FTP passive mode refused: {}", t.trim_end()));
        }
        let inner = t.split('(').nth(1).and_then(|s| s.split(')').next()).ok_or_else(|| format!("{url}: bad PASV reply"))?;
        let n: Vec<u16> = inner.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        if n.len() != 6 {
            return Err(format!("{url}: bad PASV reply"));
        }
        // the control connection's host: servers behind NAT give private addresses
        (host.clone(), n[4] * 256 + n[5])
    };
    let mut data = TcpStream::connect((data_addr.0.as_str(), data_addr.1)).map_err(err)?;
    data.set_read_timeout(Some(Duration::from_secs(120))).map_err(err)?;
    if start > 0 {
        let (c, t) = cmd(&mut r, &mut w, &format!("REST {start}"))?;
        if c != 350 {
            return Err(format!("{url}: FTP server cannot resume: {}", t.trim_end()));
        }
    }
    let (c, t) = cmd(&mut r, &mut w, &format!("RETR {path}"))?;
    if c == 550 {
        return Ok(None);
    }
    if c != 150 && c != 125 {
        return Err(format!("{url}: FTP RETR failed: {}", t.trim_end()));
    }
    let mut body = Vec::new();
    match len {
        Some(n) => {
            (&mut data).take(n).read_to_end(&mut body).map_err(err)?;
        }
        None => {
            data.read_to_end(&mut body).map_err(err)?;
            let _ = reply(&mut r);
        }
    }
    drop(data);
    let _ = w.write_all(b"QUIT\r\n");
    Ok(Some(body))
}

fn percent_decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' && i + 2 < b.len() {
            if let Ok(v) = u8::from_str_radix(&s[i + 1..i + 3], 16) {
                out.push(v);
                i += 3;
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}
