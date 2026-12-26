//! Input parsers that look variants up in the Ensembl databases:
//! Parser::SPDI, Parser::HGVS and Parser::CAID (VariationFeatureAdaptor's
//! fetch_by_spdi_notation, fetch_by_hgvs_notation and fetch_all_by_caid).

use crate::dbmode::DbMode;
use crate::variant::Vf;

/// A Bio::EnsEMBL throw: the message of its exception block.
pub fn exception(msg: &str, stack: &[&str]) -> String {
    let mut s = format!("\n-------------------- EXCEPTION --------------------\nMSG: {msg}\n");
    for f in stack {
        s.push_str(&format!("STACK {f}\n"));
    }
    s.push_str(&format!(
        "Date (localtime)    = {}\nEnsembl API version = {}\n---------------------------------------------------\n",
        crate::runner::localtime_string(),
        crate::of::API_VERSION
    ));
    s
}

fn is_word(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

fn is_acgtn(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b"ACGTNacgtn".contains(&b))
}

/// The reference sequence of `chr` between 1-based `start` and `end`.
fn ref_seq(db: &DbMode, chr: &str, start: i64, end: i64) -> String {
    let Some(seq) = db.core.chrom_seq(chr) else { return String::new() };
    if end < start {
        return String::new();
    }
    let (s, e) = ((start - 1).max(0) as usize, (end as usize).min(seq.len()));
    if s >= e {
        return String::new();
    }
    String::from_utf8_lossy(&seq[s..e]).into_owned()
}

/// VariationFeatureAdaptor::fetch_by_spdi_notation. Err is the message
/// of the exception it throws.
pub fn spdi(db: &DbMode, spdi: &str) -> Result<Vf, String> {
    let parts: Vec<&str> = spdi.split(':').collect();
    let n_sep = spdi.matches(':').count();
    if n_sep > 3 {
        return Err(format!("Could not parse the SPDI notation {spdi}. Too many elements present"));
    } else if n_sep < 3 {
        return Err(format!("Could not parse the SPDI notation {spdi}. Too few elements present"));
    }
    let raw_id = parts[0];
    let mut seq_id = raw_id.to_string();
    let up = raw_id.to_ascii_uppercase();
    if seq_id.contains('.') && (up.starts_with("LRG") || up.starts_with("NT")) {
        seq_id = regex::Regex::new(r"\.\d+").unwrap().replace_all(&seq_id, "").into_owned();
    }
    let (pos_s, del, ins) = (parts[1], parts[2], parts[3]);
    let pos_ok = !pos_s.is_empty() && pos_s.bytes().all(|b| b.is_ascii_digit());
    if seq_id.is_empty() || !pos_ok || !(is_word(del) || del.is_empty()) || !(is_word(ins) || ins.is_empty()) {
        return Err(format!("Could not parse the SPDI notation {spdi}"));
    }
    let position: i64 = pos_s.parse().map_err(|_| format!("Could not parse the SPDI notation {spdi}"))?;
    let del_digit = !del.is_empty() && del.bytes().all(|b| b.is_ascii_digit());
    let del_letters = is_acgtn(del);
    let ins_letters = is_acgtn(ins);
    let start = position + 1;
    let Some(chr) = db.core.region(&seq_id).map(|r| r.name.clone()) else {
        return Err(format!("Sequence name {raw_id} not valid"));
    };
    let (end, ref_allele, alt_allele);
    if del == "0" && ins == "0" {
        return Err(format!("Could not parse the SPDI notation {spdi}. SPDI notation not supported."));
    } else if (del.is_empty() || del == "0") && ins_letters {
        end = position;
        ref_allele = "-".to_string();
        alt_allele = ins.to_ascii_uppercase();
    } else if (del_digit || del_letters) && (ins.is_empty() || ins == "0") {
        if del_letters {
            ref_allele = del.to_ascii_uppercase();
            end = position + del.len() as i64;
            let r = ref_seq(db, &chr, start, end);
            if ref_allele != r {
                return Err(format!(
                    "Reference allele extracted from {seq_id}:{start}-{end} ({r}) does not match reference allele given by SPDI notation {spdi} ({ref_allele})"
                ));
            }
        } else {
            end = position + del.parse::<i64>().unwrap_or(0);
            ref_allele = ref_seq(db, &chr, start, end);
        }
        alt_allele = "-".to_string();
    } else if (del_digit || del_letters) && ins_letters {
        if del_letters {
            ref_allele = del.to_ascii_uppercase();
            end = position + del.len() as i64;
            let r = ref_seq(db, &chr, start, end);
            if ref_allele != r {
                return Err(format!(
                    "Reference allele extracted from {seq_id}:{start}-{end} ({r}) does not match reference allele given by SPDI notation {spdi} ({ref_allele})"
                ));
            }
        } else {
            let n: i64 = del.parse().unwrap_or(0);
            if ins.len() as i64 != n {
                return Err(format!(
                    "Could not parse the SPDI notation {spdi}. Deleted sequence length ({del}) does not match inserted sequence length ({}).",
                    ins.len()
                ));
            }
            end = position + n;
            ref_allele = ref_seq(db, &chr, start, end);
        }
        alt_allele = ins.to_ascii_uppercase();
        if ref_allele == alt_allele {
            return Err(format!(
                "Reference allele given by SPDI notation {spdi} ({ref_allele}) matches alt allele given by SPDI notation {spdi} ({alt_allele})"
            ));
        }
    } else {
        return Err(format!("Could not parse the SPDI notation {spdi}. SPDI notation not supported."));
    }
    Ok(Vf {
        chr,
        start,
        end,
        strand: 1,
        allele_string: format!("{ref_allele}/{alt_allele}"),
        variation_name: Some(spdi.to_string()),
        line: Some(vec![spdi.to_string()]),
        ..Default::default()
    })
}
