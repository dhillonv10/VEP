//! Developer tool: print the structure of a VEP cache file (Storable or
//! Sereal); with --sereal OUT, re-encode it as Sereal instead.
//! Usage: vep_cache_dump FILE.gz [depth] [transcript_index]
use std::io::Read;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let path = a.get(1).expect("usage: vep_cache_dump FILE [depth] [index]");
    let depth: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(3);
    let mut raw = Vec::new();
    std::fs::File::open(path).expect("open").read_to_end(&mut raw).expect("read");
    let data = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut d = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut d).expect("gunzip");
        d
    } else {
        raw
    };
    let s = if data.starts_with(b"=\xF3rl") || data.starts_with(b"=srl") {
        vep_rs::sereal::parse(&data)
    } else {
        vep_rs::storable::parse(&data)
    }
    .unwrap_or_else(|e| panic!("{e}"));
    if a.get(2).map(String::as_str) == Some("--sereal") {
        std::fs::write(&a[3], vep_rs::sereal::encode(&s)).expect("write");
        return;
    }
    let mut out = String::new();
    let mut root = s.root;
    if let Some(i) = a.get(3).and_then(|x| x.parse::<usize>().ok()) {
        // first chromosome's i-th feature
        let h = s.hash(root).expect("hash root");
        let arr = s.array(h[0].1).expect("array");
        root = arr[i];
    }
    s.dump(root, depth, &mut out);
    println!("{out}");
    eprintln!("{} values", s.nodes.len());
}
