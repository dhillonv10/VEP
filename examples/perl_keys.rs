//! Print stdin lines (hash keys, inserted in order) in Perl's `keys` order.
//! With an argument N, every N-th inserted key is deleted afterwards.
use std::io::BufRead;
fn main() {
    let del: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(0);
    let mut h = vep_rs::perlhash::PHash::new();
    let keys: Vec<String> = std::io::stdin().lock().lines().map(|l| l.unwrap()).collect();
    for k in &keys {
        h.insert(k, ());
    }
    if del > 0 {
        for k in keys.iter().step_by(del) {
            h.remove(k);
        }
    }
    println!("{}", h.keys().join(","));
}
