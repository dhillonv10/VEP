//! SQL access for database mode: one small interface over a local SQLite
//! copy of an Ensembl database (see `ensdb`) and a live MySQL server
//! (ensembldb.ensembl.org or a local mirror).
//!
//! The MySQL side is a minimal client for the text protocol: handshake,
//! mysql_native_password and caching_sha2_password authentication (the
//! full caching_sha2 exchange needs TLS, which is used when the server
//! offers it), COM_QUERY and result sets. That is all the Ensembl
//! adaptors need, without a C client library.

use rusqlite::types::Value as SqlValue;
use sha1::Digest;
use std::io::{BufReader, BufWriter, Read, Write};
use std::net::TcpStream;
use std::sync::Mutex;
use std::time::Duration;

#[derive(Debug, Clone, PartialEq)]
pub enum Val {
    Null,
    Int(i64),
    Real(f64),
    Text(String),
    Blob(Vec<u8>),
}

impl Val {
    pub fn int(&self) -> Option<i64> {
        match self {
            Val::Int(i) => Some(*i),
            Val::Real(f) => Some(*f as i64),
            Val::Text(s) => s.trim().parse().ok(),
            _ => None,
        }
    }
    pub fn real(&self) -> Option<f64> {
        match self {
            Val::Int(i) => Some(*i as f64),
            Val::Real(f) => Some(*f),
            Val::Text(s) => s.trim().parse().ok(),
            _ => None,
        }
    }
    /// The value as text (numbers as MySQL prints them).
    pub fn text(&self) -> Option<String> {
        match self {
            Val::Null => None,
            Val::Int(i) => Some(i.to_string()),
            Val::Real(f) => Some(crate::perl::fmt_num(*f)),
            Val::Text(s) => Some(s.clone()),
            Val::Blob(b) => Some(String::from_utf8_lossy(b).into_owned()),
        }
    }
    pub fn bytes(&self) -> Option<Vec<u8>> {
        match self {
            Val::Blob(b) => Some(b.clone()),
            Val::Text(s) => Some(s.as_bytes().to_vec()),
            Val::Null => None,
            v => v.text().map(|s| s.into_bytes()),
        }
    }
    pub fn is_null(&self) -> bool {
        matches!(self, Val::Null)
    }
}

impl From<i64> for Val {
    fn from(i: i64) -> Val {
        Val::Int(i)
    }
}
impl From<&str> for Val {
    fn from(s: &str) -> Val {
        Val::Text(s.to_string())
    }
}
impl From<String> for Val {
    fn from(s: String) -> Val {
        Val::Text(s)
    }
}

pub type Row = Vec<Val>;

/// A connection to one database.
pub trait Db: Send + Sync {
    /// Run a query with `?` placeholders.
    fn query(&self, sql: &str, params: &[Val]) -> Result<Vec<Row>, String>;
    /// The database name (e.g. homo_sapiens_core_115_38).
    fn name(&self) -> &str;
    /// An ORDER BY clause giving a table's rows in storage order, which
    /// is what MySQL (MyISAM) returns for a query without ORDER BY and
    /// what the Ensembl API therefore sees. Empty for MySQL itself.
    fn natural_order(&self, _alias: &str) -> String {
        String::new()
    }
    /// An ORDER BY clause standing in for the index order MySQL scans a
    /// range in. Empty for MySQL itself.
    fn order_by(&self, _cols: &str) -> String {
        String::new()
    }
}

// --------------------------------------------------------------- SQLite

pub struct Sqlite {
    conn: Mutex<rusqlite::Connection>,
    name: String,
}

impl Sqlite {
    pub fn open(path: &std::path::Path, name: &str) -> Result<Sqlite, String> {
        let c = rusqlite::Connection::open_with_flags(path, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY | rusqlite::OpenFlags::SQLITE_OPEN_NO_MUTEX)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let _ = c.execute_batch("PRAGMA cache_size=-100000; PRAGMA mmap_size=1073741824;");
        Ok(Sqlite { conn: Mutex::new(c), name: name.to_string() })
    }
}

impl Db for Sqlite {
    fn query(&self, sql: &str, params: &[Val]) -> Result<Vec<Row>, String> {
        let c = self.conn.lock().unwrap();
        let mut st = c.prepare_cached(sql).map_err(|e| format!("{}: {e} in {sql}", self.name))?;
        let n = st.column_count();
        let p: Vec<SqlValue> = params
            .iter()
            .map(|v| match v {
                Val::Null => SqlValue::Null,
                Val::Int(i) => SqlValue::Integer(*i),
                Val::Real(f) => SqlValue::Real(*f),
                Val::Text(s) => SqlValue::Text(s.clone()),
                Val::Blob(b) => SqlValue::Blob(b.clone()),
            })
            .collect();
        let mut rows = st.query(rusqlite::params_from_iter(p)).map_err(|e| format!("{}: {e}", self.name))?;
        let mut out = Vec::new();
        while let Some(r) = rows.next().map_err(|e| format!("{}: {e}", self.name))? {
            let mut row = Vec::with_capacity(n);
            for i in 0..n {
                row.push(match r.get_ref(i).map_err(|e| e.to_string())? {
                    rusqlite::types::ValueRef::Null => Val::Null,
                    rusqlite::types::ValueRef::Integer(i) => Val::Int(i),
                    rusqlite::types::ValueRef::Real(f) => Val::Real(f),
                    rusqlite::types::ValueRef::Text(t) => Val::Text(String::from_utf8_lossy(t).into_owned()),
                    rusqlite::types::ValueRef::Blob(b) => Val::Blob(b.to_vec()),
                });
            }
            out.push(row);
        }
        Ok(out)
    }
    fn name(&self) -> &str {
        &self.name
    }
    fn natural_order(&self, alias: &str) -> String {
        format!(" ORDER BY {alias}.rowid")
    }
    fn order_by(&self, cols: &str) -> String {
        format!(" ORDER BY {cols}")
    }
}

// ---------------------------------------------------------------- MySQL

const CLIENT_LONG_PASSWORD: u32 = 1;
const CLIENT_CONNECT_WITH_DB: u32 = 8;
const CLIENT_PROTOCOL_41: u32 = 0x200;
const CLIENT_SSL: u32 = 0x800;
const CLIENT_TRANSACTIONS: u32 = 0x2000;
const CLIENT_SECURE_CONNECTION: u32 = 0x8000;
const CLIENT_MULTI_RESULTS: u32 = 0x20000;
const CLIENT_PLUGIN_AUTH: u32 = 0x80000;
const CLIENT_PLUGIN_AUTH_LENENC: u32 = 0x200000;

trait Stream: Read + Write + Send {}
impl<T: Read + Write + Send> Stream for T {}

struct Wire {
    s: Box<dyn Stream>,
    seq: u8,
}

impl Wire {
    fn read_packet(&mut self) -> Result<Vec<u8>, String> {
        let mut out = Vec::new();
        loop {
            let mut h = [0u8; 4];
            self.s.read_exact(&mut h).map_err(|e| format!("MySQL read: {e}"))?;
            let len = u32::from_le_bytes([h[0], h[1], h[2], 0]) as usize;
            self.seq = h[3].wrapping_add(1);
            let start = out.len();
            out.resize(start + len, 0);
            self.s.read_exact(&mut out[start..]).map_err(|e| format!("MySQL read: {e}"))?;
            if len < 0xFF_FFFF {
                return Ok(out);
            }
        }
    }

    fn write_packet(&mut self, p: &[u8]) -> Result<(), String> {
        let mut chunks = p.chunks(0xFF_FFFF).peekable();
        if p.is_empty() {
            self.s.write_all(&[0, 0, 0, self.seq]).map_err(|e| e.to_string())?;
            self.seq = self.seq.wrapping_add(1);
        }
        while let Some(c) = chunks.next() {
            let l = c.len() as u32;
            self.s.write_all(&[l as u8, (l >> 8) as u8, (l >> 16) as u8, self.seq]).map_err(|e| e.to_string())?;
            self.s.write_all(c).map_err(|e| e.to_string())?;
            self.seq = self.seq.wrapping_add(1);
            if chunks.peek().is_none() && c.len() == 0xFF_FFFF {
                self.s.write_all(&[0, 0, 0, self.seq]).map_err(|e| e.to_string())?;
                self.seq = self.seq.wrapping_add(1);
            }
        }
        self.s.flush().map_err(|e| e.to_string())
    }
}

fn lenenc(p: &[u8], i: &mut usize) -> Option<u64> {
    let b = *p.get(*i)?;
    *i += 1;
    let n = match b {
        0..=0xfa => return Some(b as u64),
        0xfb => return None,
        0xfc => 2,
        0xfd => 3,
        _ => 8,
    };
    let mut v = 0u64;
    for k in 0..n {
        v |= (*p.get(*i + k)? as u64) << (8 * k);
    }
    *i += n;
    Some(v)
}

fn lenenc_str<'a>(p: &'a [u8], i: &mut usize) -> Option<&'a [u8]> {
    let n = lenenc(p, i)? as usize;
    let s = p.get(*i..*i + n)?;
    *i += n;
    Some(s)
}

fn put_lenenc(out: &mut Vec<u8>, n: u64) {
    if n < 251 {
        out.push(n as u8);
    } else if n < 1 << 16 {
        out.push(0xfc);
        out.extend_from_slice(&(n as u16).to_le_bytes());
    } else if n < 1 << 24 {
        out.push(0xfd);
        out.extend_from_slice(&(n as u32).to_le_bytes()[..3]);
    } else {
        out.push(0xfe);
        out.extend_from_slice(&n.to_le_bytes());
    }
}

fn err_packet(p: &[u8]) -> String {
    let code = u16::from_le_bytes([p.get(1).copied().unwrap_or(0), p.get(2).copied().unwrap_or(0)]);
    let msg = if p.get(3) == Some(&b'#') { &p[9.min(p.len())..] } else { &p[3.min(p.len())..] };
    format!("MySQL error {code}: {}", String::from_utf8_lossy(msg))
}

fn native_password(pw: &[u8], scramble: &[u8]) -> Vec<u8> {
    if pw.is_empty() {
        return vec![];
    }
    let h1 = sha1::Sha1::digest(pw);
    let h2 = sha1::Sha1::digest(h1);
    let mut h = sha1::Sha1::new();
    h.update(scramble);
    h.update(h2);
    let h3 = h.finalize();
    h1.iter().zip(h3.iter()).map(|(a, b)| a ^ b).collect()
}

fn caching_sha2(pw: &[u8], scramble: &[u8]) -> Vec<u8> {
    if pw.is_empty() {
        return vec![];
    }
    let h1 = sha2::Sha256::digest(pw);
    let h2 = sha2::Sha256::digest(h1);
    let mut h = sha2::Sha256::new();
    h.update(h2);
    h.update(scramble);
    let h3 = h.finalize();
    h1.iter().zip(h3.iter()).map(|(a, b)| a ^ b).collect()
}

const NEED_TLS: &str = "needs TLS for full authentication";

pub struct MysqlConn {
    wire: Wire,
    tls: bool,
}

#[derive(Clone, Debug)]
pub struct MysqlOpts {
    pub host: String,
    pub port: u16,
    pub user: String,
    pub password: String,
    pub db: Option<String>,
}

impl MysqlConn {
    pub fn connect(o: &MysqlOpts) -> Result<MysqlConn, String> {
        match Self::connect_with(o, false) {
            // the full caching_sha2 exchange sends the password: only over TLS
            Err(e) if e == NEED_TLS => Self::connect_with(o, true).map_err(|e| {
                if e.contains("certificate") || e.contains("Certificate") {
                    format!("{e} (the MySQL server's TLS certificate is not trusted; add its CA with SSL_CERT_FILE)")
                } else {
                    e
                }
            }),
            r => r,
        }
    }

    fn connect_with(o: &MysqlOpts, want_tls: bool) -> Result<MysqlConn, String> {
        let addr = format!("{}:{}", o.host, o.port);
        let sock = {
            use std::net::ToSocketAddrs;
            let a = addr.to_socket_addrs().map_err(|e| format!("{addr}: {e}"))?.next().ok_or_else(|| format!("{addr}: no address"))?;
            TcpStream::connect_timeout(&a, Duration::from_secs(30)).map_err(|e| format!("Can't connect to MySQL server on '{}' ({e})", o.host))?
        };
        sock.set_nodelay(true).ok();
        sock.set_read_timeout(Some(Duration::from_secs(600))).ok();
        let raw = sock.try_clone().map_err(|e| e.to_string())?;
        let mut wire = Wire { s: Box::new(BufStream::new(sock)), seq: 0 };
        let hs = wire.read_packet()?;
        if hs.first() == Some(&0xff) {
            return Err(err_packet(&hs));
        }
        if hs.first() != Some(&10) {
            return Err("unsupported MySQL handshake".into());
        }
        let mut i = 1;
        while i < hs.len() && hs[i] != 0 {
            i += 1;
        }
        i += 1 + 4; // version NUL, connection id
        let mut scramble = hs.get(i..i + 8).ok_or("short handshake")?.to_vec();
        i += 8 + 1;
        let cap_lo = u16::from_le_bytes([hs[i], hs[i + 1]]) as u32;
        i += 2 + 1 + 2;
        let cap_hi = u16::from_le_bytes([hs[i], hs[i + 1]]) as u32;
        i += 2;
        let caps = cap_lo | (cap_hi << 16);
        let auth_len = hs[i] as usize;
        i += 1 + 10;
        let part2 = auth_len.saturating_sub(8).max(13);
        if let Some(p) = hs.get(i..i + part2) {
            scramble.extend_from_slice(&p[..p.len() - 1]); // trailing NUL
        }
        i += part2;
        let mut plugin = String::new();
        if caps & CLIENT_PLUGIN_AUTH != 0 {
            let end = hs[i..].iter().position(|&b| b == 0).map(|p| i + p).unwrap_or(hs.len());
            plugin = String::from_utf8_lossy(&hs[i.min(end)..end]).into_owned();
        }
        let mut flags = CLIENT_LONG_PASSWORD | CLIENT_PROTOCOL_41 | CLIENT_TRANSACTIONS | CLIENT_SECURE_CONNECTION | CLIENT_MULTI_RESULTS | CLIENT_PLUGIN_AUTH | CLIENT_PLUGIN_AUTH_LENENC;
        if o.db.is_some() {
            flags |= CLIENT_CONNECT_WITH_DB;
        }
        let mut tls = false;
        if want_tls {
            if caps & CLIENT_SSL == 0 {
                return Err("MySQL server needs full caching_sha2_password authentication, which vep-rs only does over TLS; the server does not offer TLS".into());
            }
            flags |= CLIENT_SSL;
            let mut req = Vec::new();
            req.extend_from_slice(&flags.to_le_bytes());
            req.extend_from_slice(&(1u32 << 24).to_le_bytes());
            req.push(45);
            req.extend_from_slice(&[0u8; 23]);
            wire.write_packet(&req)?;
            let seq = wire.seq;
            wire = Wire { s: tls_stream(raw, &o.host)?, seq };
            tls = true;
        }
        let pw = o.password.as_bytes();
        let auth = match plugin.as_str() {
            "caching_sha2_password" => caching_sha2(pw, &scramble),
            _ => native_password(pw, &scramble),
        };
        let mut resp = Vec::new();
        resp.extend_from_slice(&flags.to_le_bytes());
        resp.extend_from_slice(&(1u32 << 24).to_le_bytes());
        resp.push(45); // utf8mb4
        resp.extend_from_slice(&[0u8; 23]);
        resp.extend_from_slice(o.user.as_bytes());
        resp.push(0);
        put_lenenc(&mut resp, auth.len() as u64);
        resp.extend_from_slice(&auth);
        if let Some(db) = &o.db {
            resp.extend_from_slice(db.as_bytes());
            resp.push(0);
        }
        resp.extend_from_slice(if plugin.is_empty() { b"mysql_native_password" } else { plugin.as_bytes() });
        resp.push(0);
        wire.write_packet(&resp)?;
        let mut conn = MysqlConn { wire, tls };
        conn.finish_auth(o, plugin, scramble)?;
        Ok(conn)
    }

    fn finish_auth(&mut self, o: &MysqlOpts, mut plugin: String, _scramble: Vec<u8>) -> Result<(), String> {
        let pw = o.password.as_bytes();
        loop {
            let p = self.wire.read_packet()?;
            match p.first() {
                Some(0x00) => return Ok(()),
                Some(0xff) => return Err(err_packet(&p)),
                Some(0xfe) => {
                    // auth switch
                    let end = p[1..].iter().position(|&b| b == 0).map(|x| x + 1).unwrap_or(p.len());
                    plugin = String::from_utf8_lossy(&p[1..end]).into_owned();
                    let mut scramble = p.get(end + 1..).unwrap_or(&[]).to_vec();
                    if scramble.last() == Some(&0) {
                        scramble.pop();
                    }
                    let a = match plugin.as_str() {
                        "caching_sha2_password" => caching_sha2(pw, &scramble),
                        "mysql_native_password" => native_password(pw, &scramble),
                        "mysql_clear_password" if self.tls => {
                            let mut v = pw.to_vec();
                            v.push(0);
                            v
                        }
                        other => return Err(format!("MySQL authentication method {other} is not supported")),
                    };
                    self.wire.write_packet(&a)?;
                }
                Some(0x01) => match p.get(1) {
                    Some(3) => continue, // fast auth succeeded; OK follows
                    Some(4) => {
                        if !self.tls {
                            return Err(NEED_TLS.into());
                        }
                        let mut v = pw.to_vec();
                        v.push(0);
                        self.wire.write_packet(&v)?;
                    }
                    _ => return Err("unexpected MySQL authentication data".into()),
                },
                _ => return Err(format!("unexpected MySQL authentication packet ({plugin})")),
            }
        }
    }

    /// Run a text query; numbers come back typed by their column type.
    pub fn query(&mut self, sql: &str) -> Result<Vec<Row>, String> {
        self.wire.seq = 0;
        let mut p = vec![0x03];
        p.extend_from_slice(sql.as_bytes());
        self.wire.write_packet(&p)?;
        let first = self.wire.read_packet()?;
        match first.first() {
            Some(0x00) => return Ok(vec![]),
            Some(0xff) => return Err(err_packet(&first)),
            _ => {}
        }
        let mut i = 0;
        let ncol = lenenc(&first, &mut i).ok_or("bad column count")? as usize;
        // column types: (is integer, is float, is binary blob)
        let mut kinds = Vec::with_capacity(ncol);
        for _ in 0..ncol {
            let c = self.wire.read_packet()?;
            let mut j = 0;
            for _ in 0..6 {
                lenenc_str(&c, &mut j);
            }
            j += 1; // length of fixed fields
            let charset = u16::from_le_bytes([c[j], c[j + 1]]);
            let ty = c[j + 6];
            let int = matches!(ty, 1 | 2 | 3 | 8 | 9 | 13);
            let float = matches!(ty, 0 | 4 | 5 | 246);
            let blob = charset == 63 && matches!(ty, 249..=252 | 253 | 254 | 15);
            kinds.push((int, float, blob));
        }
        // EOF after the column definitions
        let e = self.wire.read_packet()?;
        if e.first() != Some(&0xfe) {
            return Err("unexpected MySQL packet after columns".into());
        }
        let mut rows = Vec::new();
        loop {
            let r = self.wire.read_packet()?;
            if r.first() == Some(&0xfe) && r.len() < 9 {
                break;
            }
            if r.first() == Some(&0xff) {
                return Err(err_packet(&r));
            }
            let mut j = 0;
            let mut row = Vec::with_capacity(ncol);
            for &(int, float, blob) in &kinds {
                if r.get(j) == Some(&0xfb) {
                    j += 1;
                    row.push(Val::Null);
                    continue;
                }
                let v = lenenc_str(&r, &mut j).ok_or("bad MySQL row")?;
                row.push(if int {
                    std::str::from_utf8(v).ok().and_then(|s| s.parse().ok()).map(Val::Int).unwrap_or_else(|| Val::Text(String::from_utf8_lossy(v).into_owned()))
                } else if float {
                    std::str::from_utf8(v).ok().and_then(|s| s.parse().ok()).map(Val::Real).unwrap_or_else(|| Val::Text(String::from_utf8_lossy(v).into_owned()))
                } else if blob {
                    Val::Blob(v.to_vec())
                } else {
                    Val::Text(String::from_utf8(v.to_vec()).unwrap_or_else(|e| e.into_bytes().iter().map(|&b| b as char).collect()))
                });
            }
            rows.push(row);
        }
        Ok(rows)
    }
}

/// A buffered read/write stream over a TCP socket.
struct BufStream {
    r: BufReader<TcpStream>,
    w: BufWriter<TcpStream>,
}

impl BufStream {
    fn new(s: TcpStream) -> BufStream {
        let w = s.try_clone().expect("clone socket");
        BufStream { r: BufReader::with_capacity(1 << 16, s), w: BufWriter::new(w) }
    }
}

impl Read for BufStream {
    fn read(&mut self, b: &mut [u8]) -> std::io::Result<usize> {
        self.r.read(b)
    }
}

impl Write for BufStream {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.w.write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.w.flush()
    }
}

fn tls_stream(sock: TcpStream, host: &str) -> Result<Box<dyn Stream>, String> {
    let cfg = crate::http::rustls_config()?;
    let name = rustls::pki_types::ServerName::try_from(host.to_string()).map_err(|e| format!("{host}: {e}"))?;
    let c = rustls::ClientConnection::new(std::sync::Arc::new(cfg), name).map_err(|e| e.to_string())?;
    Ok(Box::new(rustls::StreamOwned::new(c, sock)))
}

/// Quote a value as a MySQL literal.
pub fn mysql_literal(v: &Val) -> String {
    match v {
        Val::Null => "NULL".into(),
        Val::Int(i) => i.to_string(),
        Val::Real(f) => format!("{f}"),
        Val::Text(s) => {
            let mut o = String::with_capacity(s.len() + 2);
            o.push('\'');
            for c in s.chars() {
                match c {
                    '\'' => o.push_str("\\'"),
                    '\\' => o.push_str("\\\\"),
                    '\0' => o.push_str("\\0"),
                    '\n' => o.push_str("\\n"),
                    '\r' => o.push_str("\\r"),
                    '\x1a' => o.push_str("\\Z"),
                    c => o.push(c),
                }
            }
            o.push('\'');
            o
        }
        Val::Blob(b) => {
            let mut o = String::from("X'");
            for x in b {
                o.push_str(&format!("{x:02x}"));
            }
            o.push('\'');
            o
        }
    }
}

/// Replace `?` placeholders outside quotes with literals.
pub fn interpolate(sql: &str, params: &[Val]) -> Result<String, String> {
    let mut out = String::with_capacity(sql.len() + params.len() * 8);
    let mut it = params.iter();
    let mut quote: Option<char> = None;
    for c in sql.chars() {
        match (quote, c) {
            (None, '\'' | '"' | '`') => {
                quote = Some(c);
                out.push(c);
            }
            (Some(q), c) if c == q => {
                quote = None;
                out.push(c);
            }
            (None, '?') => out.push_str(&mysql_literal(it.next().ok_or("too few SQL parameters")?)),
            _ => out.push(c),
        }
    }
    if it.next().is_some() {
        return Err("too many SQL parameters".into());
    }
    Ok(out)
}

/// One database on a MySQL server. Each worker thread gets its own
/// connection from a small pool.
pub struct Mysql {
    opts: MysqlOpts,
    pool: Mutex<Vec<MysqlConn>>,
    name: String,
}

impl Mysql {
    pub fn open(opts: &MysqlOpts) -> Result<Mysql, String> {
        let c = MysqlConn::connect(opts)?;
        Ok(Mysql { name: opts.db.clone().unwrap_or_default(), opts: opts.clone(), pool: Mutex::new(vec![c]) })
    }
}

impl Db for Mysql {
    fn query(&self, sql: &str, params: &[Val]) -> Result<Vec<Row>, String> {
        let q = interpolate(sql, params)?;
        let mut c = match self.pool.lock().unwrap().pop() {
            Some(c) => c,
            None => MysqlConn::connect(&self.opts)?,
        };
        let r = match c.query(&q) {
            Ok(r) => r,
            Err(e) if e.starts_with("MySQL read") => {
                // the server dropped the connection: once more on a new one
                c = MysqlConn::connect(&self.opts)?;
                c.query(&q)?
            }
            Err(e) => return Err(format!("{}: {e}", self.name)),
        };
        self.pool.lock().unwrap().push(c);
        Ok(r)
    }
    fn name(&self) -> &str {
        &self.name
    }
}

/// The databases on a server whose names start with `prefix`.
pub fn mysql_databases(o: &MysqlOpts, prefix: &str) -> Result<Vec<String>, String> {
    let mut c = MysqlConn::connect(&MysqlOpts { db: None, ..o.clone() })?;
    let like = prefix.replace('\\', "\\\\").replace('_', "\\_").replace('%', "\\%");
    let rows = c.query(&format!("SHOW DATABASES LIKE {}", mysql_literal(&Val::Text(format!("{like}%")))))?;
    Ok(rows.into_iter().filter_map(|r| r.into_iter().next().and_then(|v| v.text())).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolation() {
        let q = interpolate("SELECT * FROM t WHERE a = ? AND b = '?' AND c IN (?, ?)", &[Val::Int(3), "x'y".into(), Val::Null, Val::Real(1.5)]).unwrap();
        assert_eq!(q, "SELECT * FROM t WHERE a = 3 AND b = '?' AND c IN (NULL, 1.5)");
        let q = interpolate("? ?", &["a\\b".into(), "c'd".into()]).unwrap();
        assert_eq!(q, "'a\\\\b' 'c\\'d'");
    }

    #[test]
    fn scrambles() {
        // mysql_native_password of "pw" with a fixed scramble, computed with
        // the documented formula
        let s = b"12345678901234567890";
        assert_eq!(native_password(b"", s), Vec::<u8>::new());
        assert_eq!(native_password(b"pw", s).len(), 20);
        assert_eq!(caching_sha2(b"pw", s).len(), 32);
    }
}
