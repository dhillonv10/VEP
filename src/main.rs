mod annotation;
mod effects;
mod fasta;
mod hgvs;
mod output;
mod seq;
mod transcript;
mod vcf;

use annotation::ChromIndex;
use clap::Parser;
use effects::{annotate, genomic_shift, Csq, Options, Shift};
use fasta::Genome;
use output::{build_fields, field_description, vcf_chunk, Hash};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::PathBuf;
use std::sync::Arc;
use transcript::{TrSeqs, Transcript};

/// Variant Effect Predictor, reimplemented in Rust.
#[derive(Parser, Debug)]
#[command(name = "vep-rs", version, about)]
struct Cli {
    /// Input file (VCF, optionally gzipped). Use '-' for STDIN.
    #[arg(short = 'i', long = "input_file", alias = "input-file", default_value = "-")]
    input: String,
    /// Output file ('-' or STDOUT for standard output).
    #[arg(short = 'o', long = "output_file", alias = "output-file", default_value = "variant_effect_output.txt")]
    output: String,
    /// GFF3 annotation (plain or gzip).
    #[arg(long)]
    gff: Option<PathBuf>,
    /// GTF annotation (plain or gzip).
    #[arg(long)]
    gtf: Option<PathBuf>,
    /// Reference FASTA (plain or gzip).
    #[arg(long)]
    fasta: Option<PathBuf>,
    /// Write VCF output.
    #[arg(long)]
    vcf: bool,
    #[arg(long)]
    hgvs: bool,
    #[arg(long)]
    symbol: bool,
    #[arg(long)]
    canonical: bool,
    #[arg(long)]
    biotype: bool,
    #[arg(long)]
    numbers: bool,
    #[arg(long)]
    mane: bool,
    #[arg(long = "mane_select", alias = "mane-select")]
    mane_select: bool,
    #[arg(long)]
    protein: bool,
    #[arg(long)]
    ccds: bool,
    #[arg(long)]
    tsl: bool,
    #[arg(long = "variant_class", alias = "variant-class")]
    variant_class: bool,
    #[arg(long = "force_overwrite", alias = "force-overwrite")]
    force_overwrite: bool,
    #[arg(long = "no_stats", alias = "no-stats")]
    no_stats: bool,
    /// Accepted for compatibility; vep-rs is always offline unless a database is given.
    #[arg(long)]
    offline: bool,
    /// Reproduce VEP's GFF feature-type whitelist exactly (drops e.g. ncRNA_gene children).
    #[arg(long = "gff_vep_compat", alias = "gff-vep-compat")]
    gff_vep_compat: bool,
}

struct ChromData {
    index: ChromIndex,
    seqs: HashMap<usize, Arc<TrSeqs>>,
}

fn open_input(p: &str) -> std::io::Result<Box<dyn BufRead>> {
    if p == "-" || p == "STDIN" {
        return Ok(Box::new(BufReader::new(std::io::stdin())));
    }
    let mut f = File::open(p)?;
    let mut m = [0u8; 2];
    let n = f.read(&mut m)?;
    let f = File::open(p)?;
    if n == 2 && m == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

fn chrom_aliases(name: &str) -> Vec<String> {
    let mut v = vec![name.to_string()];
    match name {
        "MT" => v.extend(["chrM".into(), "M".into()]),
        "chrM" | "M" => v.push("MT".into()),
        _ => {
            if let Some(s) = name.strip_prefix("chr") {
                v.push(s.to_string());
            } else {
                v.push(format!("chr{name}"));
            }
        }
    }
    v
}

fn main() {
    let cli = Cli::parse();
    if let Err(e) = run(cli) {
        eprintln!("ERROR: {e}");
        std::process::exit(1);
    }
}

fn run(cli: Cli) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    let ann_path = cli.gff.clone().or(cli.gtf.clone()).ok_or("an annotation source is required (--gff or --gtf)")?;
    let fasta_path = cli.fasta.clone().ok_or("--fasta is required with --gff/--gtf")?;
    if !cli.force_overwrite && cli.output != "-" && cli.output != "STDOUT" && std::path::Path::new(&cli.output).exists() {
        return Err(format!("output file {} already exists; use --force_overwrite", cli.output));
    }
    let (trs, stats) = annotation::load(&ann_path, cli.gff_vep_compat)?;
    eprintln!("Loaded {} transcripts from {} ({:.1}s)", stats.transcripts, ann_path.display(), t0.elapsed().as_secs_f64());
    let mut by_chrom: HashMap<String, Vec<Transcript>> = HashMap::new();
    for t in trs {
        by_chrom.entry(t.chrom.clone()).or_default().push(t);
    }
    let mut chroms: HashMap<String, ChromData> = by_chrom
        .into_iter()
        .map(|(k, v)| (k, ChromData { index: ChromIndex::new(v), seqs: HashMap::new() }))
        .collect();
    let mut genome = Genome::open(&fasta_path)?;
    let source_name = ann_path.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();

    let mut flags: Vec<&str> = vec!["user"];
    let fl = [
        (cli.variant_class, "variant_class"),
        (cli.symbol, "symbol"),
        (cli.biotype, "biotype"),
        (cli.canonical, "canonical"),
        (cli.mane_select, "mane_select"),
        (cli.mane, "mane"),
        (cli.tsl, "tsl"),
        (cli.ccds, "ccds"),
        (cli.protein, "protein"),
        (true, "custom"),
        (cli.numbers, "numbers"),
        (cli.hgvs, "hgvs"),
    ];
    for (on, f) in fl {
        if on {
            flags.push(f);
        }
    }
    let fields = build_fields(&flags, &[source_name.clone()]);
    let opts = Options { hgvs: cli.hgvs, numbers: cli.numbers };

    let input = open_input(&cli.input).map_err(|e| format!("cannot open input {}: {e}", cli.input))?;
    let out: Box<dyn Write> = if cli.output == "-" || cli.output == "STDOUT" {
        Box::new(BufWriter::new(std::io::stdout()))
    } else {
        Box::new(BufWriter::with_capacity(1 << 20, File::create(&cli.output).map_err(|e| e.to_string())?))
    };
    let mut out = out;
    let w = |o: &mut Box<dyn Write>, s: &str| o.write_all(s.as_bytes()).map_err(|e| e.to_string());

    let mut n_var = 0usize;
    let mut saw_fileformat = false;
    let mut cur_chrom_seq: Option<(String, Arc<Vec<u8>>)> = None;
    for line in input.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with("##") {
            if line.starts_with("##fileformat=") {
                saw_fileformat = true;
            }
            if line.starts_with("##INFO=<ID=CSQ,") || line.starts_with("##VEP") {
                continue;
            }
            w(&mut out, &line)?;
            w(&mut out, "\n")?;
            continue;
        }
        if line.starts_with('#') {
            if !saw_fileformat {
                w(&mut out, "##fileformat=VCFv4.1\n")?;
            }
            w(&mut out, &format!("##VEP=\"v115\" vep-rs=\"{}\"\n", env!("CARGO_PKG_VERSION")))?;
            w(&mut out, &format!("##VEP-command-line='vep-rs {}'\n", std::env::args().skip(1).collect::<Vec<_>>().join(" ")))?;
            w(
                &mut out,
                &format!(
                    "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: {}\">\n",
                    fields.join("|")
                ),
            )?;
            for f in &fields {
                let d = field_description(f);
                if !d.is_empty() {
                    w(&mut out, &format!("##{f}={d}\n"))?;
                }
            }
            w(&mut out, &line)?;
            w(&mut out, "\n")?;
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        // Non-variant sites (ALT '.') and malformed lines are skipped, as in VEP.
        let Some(v) = vcf::parse_record(&line) else {
            continue;
        };
        n_var += 1;
        if v.skip.is_some() {
            w(&mut out, &line)?;
            w(&mut out, "\n")?;
            continue;
        }
        let so_class = vcf::so_variation_class(&v.allele_string);
        let var_class = vcf::var_class_display(so_class);
        // locate chromosome data
        let ckey = chrom_aliases(&v.chrom).into_iter().find(|c| chroms.contains_key(c));
        let chrom_seq: Option<Arc<Vec<u8>>> = match &cur_chrom_seq {
            Some((n, s)) if *n == v.chrom => Some(s.clone()),
            _ => {
                let s = genome.chrom(&v.chrom);
                if let Some(s) = &s {
                    cur_chrom_seq = Some((v.chrom.clone(), s.clone()));
                }
                s
            }
        };
        let mut chunks: Vec<String> = Vec::new();
        let empty: Vec<usize> = vec![];
        let (lo, hi) = (v.start.min(v.end), v.start.max(v.end));
        let hits = match ckey.as_ref() {
            Some(k) => chroms[k].index.query(lo, hi, 5000),
            None => empty.clone(),
        };
        let hits: Vec<usize> = match ckey.as_ref() {
            Some(k) => hits
                .into_iter()
                .filter(|&i| {
                    let t = &chroms[k].index.transcripts[i];
                    effects::overlap(v.start, v.end, t.start - 5000, t.end + 5000)
                })
                .collect(),
            None => vec![],
        };
        for alt in &v.alts {
            let mut shift_cache: HashMap<i64, Option<Shift>> = HashMap::new();
            if hits.is_empty() {
                let mut h = Hash::new();
                h.insert("Allele", alt.clone());
                h.insert("Consequence", Csq::Intergenic.term().into());
                h.insert("IMPACT", "MODIFIER".into());
                if cli.variant_class {
                    h.insert("VARIANT_CLASS", so_class.into());
                }
                chunks.push(vcf_chunk(&fields, &h));
                continue;
            }
            let k = ckey.as_ref().unwrap();
            for &ti in &hits {
                let cd = chroms.get_mut(k).unwrap();
                let tr = &cd.index.transcripts[ti];
                let sq = match (cd.seqs.get(&ti), &chrom_seq) {
                    (Some(s), _) => s.clone(),
                    (None, Some(cs)) => {
                        let s = Arc::new(tr.build_seqs(cs, cli.gff_vep_compat));
                        cd.seqs.insert(ti, s.clone());
                        s
                    }
                    (None, None) => Arc::new(TrSeqs::default()),
                };
                let shift = if cli.hgvs {
                    let cs = chrom_seq.as_deref().map(|c| c.as_slice()).unwrap_or(&[]);
                    shift_cache
                        .entry(tr.strand)
                        .or_insert_with(|| genomic_shift(cs, v.start, v.end, &v.ref_allele, alt, var_class, tr.strand))
                        .clone()
                } else {
                    None
                };
                let r = annotate(tr, &sq, v.start, v.end, &v.ref_allele, alt, var_class, shift.as_ref(), &opts);
                let mut h = Hash::new();
                h.insert("Allele", alt.clone());
                h.insert("Consequence", r.consequences.iter().map(|c| c.term()).collect::<Vec<_>>().join("&"));
                h.insert("IMPACT", r.consequences[0].impact().as_str().into());
                h.insert("Feature_type", "Transcript".into());
                h.insert("Feature", tr.id.clone());
                if let Some(g) = &tr.gene_id {
                    h.insert("Gene", g.clone());
                }
                h.insert("STRAND", tr.strand.to_string());
                if cli.symbol {
                    if let Some(s) = &tr.symbol {
                        h.insert("SYMBOL", s.replace(' ', "%20"));
                    }
                }
                if cli.biotype {
                    h.insert("BIOTYPE", tr.biotype.clone());
                }
                if cli.canonical && tr.canonical {
                    h.insert("CANONICAL", "YES".into());
                }
                if cli.mane || cli.mane_select {
                    let mut m = vec![];
                    if tr.mane_select {
                        m.push("MANE_Select");
                    }
                    if cli.mane && tr.mane_plus_clinical {
                        m.push("MANE_Plus_Clinical");
                    }
                    if !m.is_empty() {
                        h.insert("MANE", m.join("&"));
                    }
                }
                if cli.tsl {
                    if let Some(t) = &tr.tsl {
                        let d: String = t.trim_start_matches("tsl").chars().take_while(|c| c.is_ascii_digit()).collect();
                        if !d.is_empty() && d != "0" {
                            h.insert("TSL", d);
                        }
                    }
                }
                if cli.ccds {
                    if let Some(c) = &tr.ccds {
                        h.insert("CCDS", c.clone());
                    }
                }
                if cli.protein {
                    if let Some(p) = tr.coding.as_ref().and_then(|c| c.protein_id.clone()) {
                        h.insert("ENSP", p);
                    }
                }
                h.insert("SOURCE", tr.source.clone());
                if cli.variant_class {
                    h.insert("VARIANT_CLASS", so_class.into());
                }
                let mut put = |k: &'static str, v: Option<String>| {
                    if let Some(v) = v {
                        h.insert(k, v);
                    }
                };
                put("EXON", r.exon);
                put("INTRON", r.intron);
                put("cDNA_position", r.cdna_position);
                put("CDS_position", r.cds_position);
                put("Protein_position", r.protein_position);
                put("Amino_acids", r.amino_acids);
                put("Codons", r.codons);
                put("HGVSc", r.hgvsc);
                put("HGVSp", r.hgvsp);
                put("HGVS_OFFSET", r.hgvs_offset.map(|x| x.to_string()));
                put("DISTANCE", r.distance.map(|x| x.to_string()));
                chunks.push(vcf_chunk(&fields, &h));
            }
        }
        let mut cols: Vec<String> = v.fields.clone();
        while cols.len() < 8 {
            cols.push(".".into());
        }
        let csq = format!("CSQ={}", chunks.join(","));
        let info: Vec<&str> = cols[7].split(';').filter(|kv| !kv.is_empty() && *kv != "." && !kv.starts_with("CSQ=")).collect();
        cols[7] = if info.is_empty() { csq } else { format!("{};{}", info.join(";"), csq) };
        w(&mut out, &cols.join("\t"))?;
        w(&mut out, "\n")?;
    }
    out.flush().map_err(|e| e.to_string())?;
    if !cli.no_stats {
        eprintln!("Processed {n_var} variants in {:.1}s", t0.elapsed().as_secs_f64());
    }
    Ok(())
}
