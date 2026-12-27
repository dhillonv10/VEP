//! vep_convert_cache: see vep_rs::convert_cache.
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(e) = vep_rs::convert_cache::cli(&args) {
        eprint!("{e}");
        std::process::exit(255);
    }
}
