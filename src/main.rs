//! vep-rs: a Rust port of the Ensembl Variant Effect Predictor.

use vep_rs::{config, constants, runner};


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
  --fasta FILE               Reference genome FASTA (plain or bgzip)
  --everything               Enable a large set of annotation flags
  --fork N                   Worker threads (default: all CPUs)
  --force_overwrite          Overwrite existing output files
  --gff_vep_compat           Reproduce VEP's GFF-mode quirks exactly
  --help                     Show this message

Caches and FASTA (replaces INSTALL.pl; see vep-rs install --help):
  vep-rs install --cache --fasta --species SPECIES --assembly ASM
  vep-rs install --status | vep-rs install --update

Ensembl databases (local copies, kept current; see vep-rs db --help):
  vep-rs db install --species SPECIES [--groups core,variation] [--regions 21]
  vep-rs db status | vep-rs db update

Variant recoding (replaces variant_recoder; also the variant_recoder binary):
  vep-rs variant_recoder --id rs699 [--species SPECIES] [--pretty]

Haplotypes (replaces haplo / Haplosaurus; also the haplo binary):
  vep-rs haplo -i phased.vcf --cache [--json] [-o OUT]

Cache conversion (replaces vep_convert_cache; also the vep_convert_cache binary):
  vep-rs convert_cache --dir DIR --species all --version all [--sereal]

Plugin data tools:
  vep-rs plugin_tool Paralogues prepare_matches_file RESULTS_VCF [OUTFILE]
";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || (args[0] != "db" && args[0] != "install" && args[0] != "convert_cache" && args[0] != "variant_recoder" && args[0] != "recode" && args[0] != "haplo" && args.iter().any(|a| a == "--help" || a == "-help" || a == "-h")) {
        print!("{USAGE}");
        return;
    }
    if args[0] == "install" {
        if let Err(e) = vep_rs::install::cli(&args[1..]) {
            let e = e.trim_end();
            if e.starts_with("ERROR") || e.contains("\nERROR") {
                eprintln!("{e}");
            } else {
                eprintln!("ERROR: {e}");
            }
            std::process::exit(2);
        }
        return;
    }
    if args[0] == "variant_recoder" || args[0] == "recode" {
        if let Err(e) = vep_rs::recoder::cli(&args[1..]) {
            die(&e);
        }
        return;
    }
    if args[0] == "haplo" {
        if let Err(e) = vep_rs::haplo::cli(&args[1..]) {
            die(&e);
        }
        return;
    }
    if args[0] == "convert_cache" {
        if let Err(e) = vep_rs::convert_cache::cli(&args[1..]) {
            eprint!("{e}");
            std::process::exit(255);
        }
        return;
    }
    if args[0] == "db" {
        if let Err(e) = vep_rs::ensdb::cli(&args[1..]) {
            eprintln!("ERROR: {}", e.trim_end());
            std::process::exit(2);
        }
        return;
    }
    if args[0] == "plugin_tool" {
        if let Err(e) = vep_rs::plugins::run_tool(&args[1..]) {
            eprint!("{e}");
            if !e.ends_with('\n') {
                eprintln!();
            }
            std::process::exit(2);
        }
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
