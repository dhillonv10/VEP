//! vep-rs: a Rust port of the Ensembl Variant Effect Predictor.

mod annotation;
mod config;
mod constants;
mod effects;
mod fasta;
mod genomic;
mod hgvs;
mod json;
mod of;
mod runner;
mod seq;
mod stats;
mod transcript;
mod variant;
mod vcf;

const USAGE: &str = "\
vep-rs: a Rust port of the Ensembl Variant Effect Predictor (VEP 115)

Usage: vep-rs [options] -i <input> -o <output>

Basic options (all VEP command-line options are accepted; see
https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html):
  -i, --input_file FILE      Input file (VCF, VEP default, region, HGVS, SPDI); gzip ok
  -o, --output_file FILE     Output file (default variant_effect_output.txt; 'stdout')
  --format FORMAT            Input format (default: guess)
  --vcf | --tab | --json     Output format (default: VEP default format)
  --gff FILE | --gtf FILE    Gene annotation (GFF3/GTF, gzip ok)
  --fasta FILE               Reference genome FASTA (plain or gzip)
  --everything               Enable a large set of annotation flags
  --fork N                   Worker threads (default: all CPUs)
  --force_overwrite          Overwrite existing output files
  --gff_vep_compat           Reproduce VEP's GFF-mode quirks exactly
  --help                     Show this message
";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "--help" || a == "-help" || a == "-h") {
        print!("{USAGE}");
        return;
    }
    if args.iter().any(|a| a == "--version") {
        println!("vep-rs {} (Ensembl VEP {})", env!("CARGO_PKG_VERSION"), constants::VEP_VERSION);
        return;
    }
    let cfg = match config::Config::from_args(&args) {
        Ok(c) => c,
        Err(e) => die(&e),
    };
    let r = runner::Runner::new(cfg).and_then(|r| r.run());
    if let Err(e) = r {
        die(&e);
    }
}

fn die(e: &str) -> ! {
    let e = e.trim_end();
    if e.starts_with("ERROR") || e.starts_with("Exiting") {
        eprintln!("\n-------------------- EXCEPTION --------------------\nMSG: {e}\n---------------------------------------------------");
    } else {
        eprintln!("ERROR: {e}");
    }
    std::process::exit(2);
}
