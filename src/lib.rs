//! vep-rs: a Rust port of the Ensembl Variant Effect Predictor (VEP 115).

pub mod annotation;
pub mod cache;
pub mod bgzf;
pub mod bigwig;
pub mod colocated;
pub mod custom;
pub mod config;
pub mod constants;
pub mod effects;
pub mod fasta;
pub mod filter;
pub mod genomic;
pub mod hgvs;
pub mod json;
pub mod of;
pub mod perl;
pub mod plugins;
pub mod regfeat;
pub mod runner;
pub mod seq;
pub mod stats;
pub mod storable;
pub mod tabix;
pub mod transcript;
pub mod variant;
pub mod vcf;
