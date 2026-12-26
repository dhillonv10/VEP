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

/// GET a URL. A response with an HTTP error status is returned as such
/// (status and body); only transport failures are errors.
pub fn get(url: &str, r: &Request) -> Result<Response, String> {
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
