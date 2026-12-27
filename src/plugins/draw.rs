//! Draw: a PNG per variant and transcript showing the transcript's exons,
//! introns and coding region, the variant and a scale bar (Draw.pm 2.4,
//! drawn as libgd draws it: crate::gd).

use super::{Out, Pctx, Plugin};
use crate::config::Config;
use crate::gd::Image;
use crate::of::Hash;

pub fn registry() -> Vec<(&'static str, super::Ctor)> {
    vec![("Draw", draw)]
}

const MAX_DISTANCE_FROM_TRANSCRIPT: i64 = 5000;

struct Draw {
    prefix: String,
    width: f64,
    height: f64,
    transcript: Option<String>,
    variant: Option<String>,
    force: bool,
}

fn draw(cfg: &Config, params: Vec<String>) -> Result<Box<dyn Plugin>, String> {
    // `$params[n] || default`
    let p = |i: usize| params.get(i).filter(|s| crate::perl::truthy(Some(s.as_str()))).cloned();
    Ok(Box::new(Draw {
        prefix: p(0).unwrap_or_else(|| cfg.s("output_file").unwrap_or("variant_effect_output.txt").to_string()),
        width: p(1).map(|s| crate::perl::num(&s)).unwrap_or(1000.0),
        height: p(2).map(|s| crate::perl::num(&s)).unwrap_or(100.0),
        transcript: p(3),
        variant: p(4),
        force: cfg.on("force_overwrite"),
    }))
}

/// A Perl number passed to an XS int: truncated toward zero.
fn xs(f: f64) -> i32 {
    if f.is_nan() {
        0
    } else {
        f.trunc().clamp(i32::MIN as f64, i32::MAX as f64) as i32
    }
}

/// Perl's int()
fn pint(f: f64) -> f64 {
    f.trunc()
}

/// 1234567 -> 1,234,567 (`1 while s/^(-?\d+)(\d\d\d)/$1,$2/`)
fn commify(n: i64) -> String {
    let s = n.to_string();
    let (sign, digits) = s.split_at(if n < 0 { 1 } else { 0 });
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    format!("{sign}{out}")
}

impl Plugin for Draw {
    fn name(&self) -> &str {
        "Draw"
    }
    fn variant_feature_types(&self) -> Vec<&'static str> {
        vec!["BaseVariationFeature"]
    }
    fn sequential(&self) -> bool {
        // files already written stop later ones of the same name
        true
    }
    fn run(&self, p: &Pctx, _: &Hash) -> Out {
        let Some(tr) = p.transcript() else { return Out::none() };
        let vf = p.vf;
        let vname = vf.variation_name.clone().filter(|n| !n.is_empty()).unwrap_or_else(|| vf.default_name());
        if self.transcript.as_ref().is_some_and(|t| *t != tr.id) || self.variant.as_ref().is_some_and(|v| *v != vname) {
            return Out::none();
        }
        let (vstart, vend) = p.vf_coords();
        let width = (tr.end - tr.start + 1 + 2 * MAX_DISTANCE_FROM_TRANSCRIPT) as f64;
        let tr_start = tr.start - MAX_DISTANCE_FROM_TRANSCRIPT;
        let tr_end = tr.end + MAX_DISTANCE_FROM_TRANSCRIPT;
        let x_scale = (self.width - 20.0) / width;
        let y_scale = (self.height - 30.0) / 100.0;
        let (x_off, y_off) = (10.0, 20.0);
        let h = self.height;
        let mut img = Image::new(xs(self.width), xs(self.height));
        let mut col = |r, g, b| img.color_allocate(r, g, b);
        let _white = col(255, 255, 255);
        let black = col(0, 0, 0);
        let grey = col(200, 200, 200);
        let _darkgrey = col(150, 150, 150);
        let vlightgrey = col(235, 235, 235);
        let blue = col(0, 0, 200);
        let lightblue = col(200, 200, 255);
        let red = col(200, 0, 0);
        let _lightred = col(255, 200, 200);
        let green = col(0, 200, 0);
        let _lightgreen = col(220, 255, 220);
        let _yellow = col(236, 164, 26);
        let _purple = col(195, 50, 212);
        let x = |pos: f64| x_off + (pos - tr_start as f64) * x_scale;
        let y = |v: f64| y_off + v * y_scale;

        // scale bar
        if x_scale == 0.0 {
            return Out::Die("Illegal division by zero".into());
        }
        let zeros = (pint(100.0 / x_scale) as i64).to_string().len().saturating_sub(1);
        let zero_string = "0".repeat(zeros);
        let bpb = 10f64.powi(zeros as i32);
        let mut start = pint(tr_start as f64 / bpb) * bpb;
        let mut end = (pint(tr_start as f64 / bpb) + 1.0) * bpb;
        let mut hollow = false;
        while start < tr_end as f64 {
            let (x1, x2) = (xs(x(start)), xs(x(end)));
            if hollow {
                img.rectangle(x1, xs(h - 15.0), x2, xs(h - 10.0), grey);
            } else {
                img.filled_rectangle(x1, xs(h - 15.0), x2, xs(h - 10.0), grey);
            }
            let s = (start as i64).to_string();
            let five = s.ends_with(&format!("5{zero_string}"));
            if five || s.ends_with(&format!("0{zero_string}")) {
                img.string_tiny(xs(x(start) + 2.0), xs(h - 8.0), commify(start as i64).as_bytes(), black);
                img.line(x1, xs(h - 15.0), x1, xs(h), if five { grey } else { black });
                img.dashed_line(x1, 0, x1, xs(h - 15.0), if five { vlightgrey } else { grey });
            }
            hollow = !hollow;
            start += bpb;
            end += bpb;
        }

        // the transcript
        for i in &tr.introns {
            let mid = (i.start + i.end) as f64 / 2.0;
            img.line(xs(x(i.start as f64)), xs(y(20.0)), xs(x(mid)), xs(y(10.0)), lightblue);
            img.line(xs(x(mid)), xs(y(10.0)), xs(x(i.end as f64)), xs(y(20.0)), lightblue);
        }
        for e in &tr.exons {
            img.rectangle(xs(x(e.start as f64)), xs(y(10.0)), xs(x(e.end as f64)), xs(y(30.0)), lightblue);
            if let Some(c) = &tr.coding {
                // Exon::coding_region_start / _end
                let cs = if c.region_start < e.start {
                    (c.region_end >= e.start).then_some(e.start)
                } else {
                    (c.region_start <= e.end).then_some(c.region_start)
                };
                let ce = if c.region_end > e.end {
                    (c.region_start <= e.end).then_some(e.end)
                } else {
                    (c.region_end >= e.start).then_some(c.region_end)
                };
                if let (Some(cs), Some(ce)) = (cs, ce) {
                    img.filled_rectangle(xs(x(cs as f64)), xs(y(0.0)), xs(x(ce as f64)), xs(y(40.0)), blue);
                }
            }
        }
        if tr.strand == 1 {
            let tx = x(tr.start as f64);
            img.line(xs(tx), xs(y(-5.0)), xs(tx), xs(y(20.0)), lightblue);
            img.line(xs(tx), xs(y(-5.0)), xs(tx + 20.0), xs(y(-5.0)), lightblue);
            img.line(xs(tx + 17.0), xs(y(-8.0)), xs(tx + 20.0), xs(y(-5.0)), lightblue);
            img.line(xs(tx + 17.0), xs(y(-1.0)), xs(tx + 20.0), xs(y(-5.0)), lightblue);
            img.string_tiny(xs(tx + 25.0), xs(y(-12.0)), tr.id.as_bytes(), blue);
        } else {
            let tx = x(tr.end as f64);
            img.line(xs(tx), xs(y(20.0)), xs(tx), xs(y(47.0)), lightblue);
            img.line(xs(tx), xs(y(47.0)), xs(tx - 20.0), xs(y(47.0)), lightblue);
            img.line(xs(tx - 17.0), xs(y(50.0)), xs(tx - 20.0), xs(y(47.0)), lightblue);
            img.line(xs(tx - 17.0), xs(y(43.0)), xs(tx - 20.0), xs(y(47.0)), lightblue);
            img.string_tiny(xs(tx - 100.0), xs(y(43.0)), tr.id.as_bytes(), blue);
        }

        // the variant
        let vc = if vf.class_so_term().contains("deletion") { red } else { green };
        img.filled_rectangle(xs(x(vstart as f64)), xs(y(60.0)), xs(x(vend as f64)), xs(y(70.0)), vc);
        img.string_tiny(xs(x(vstart as f64)), xs(y(75.0)), vname.as_bytes(), vc);

        let file = format!("{}_{}_{}.png", self.prefix, tr.id, vname.replace('/', "_"));
        if !self.force && std::path::Path::new(&file).exists() {
            return Out::Die(format!(
                "ERROR: Image file {file} already exists - choose a different file name stem or use --force_overwrite\n"
            ));
        }
        if std::fs::write(&file, img.png()).is_err() {
            return Out::Die(format!("ERROR: Could not write to file {file}\n"));
        }
        Out::none()
    }
}
