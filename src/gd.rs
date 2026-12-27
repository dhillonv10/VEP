//! A palette image with the drawing primitives of libgd 2.3 (thickness 1)
//! that the Draw plugin uses through Perl's GD module, pixel for pixel,
//! and a PNG encoder.

include!("data/tiny_font.rs");

pub struct Image {
    pub w: i32,
    pub h: i32,
    pixels: Vec<u8>,
    palette: Vec<[u8; 3]>,
}

/// gdDashSize
const DASH_SIZE: i32 = 4;

impl Image {
    /// gdImageCreate: a palette image, every pixel colour 0
    pub fn new(w: i32, h: i32) -> Image {
        Image { w, h, pixels: vec![0; (w.max(0) * h.max(0)) as usize], palette: vec![] }
    }

    /// colorAllocate: the new index (-1 once the 256 are taken)
    pub fn color_allocate(&mut self, r: u8, g: u8, b: u8) -> i32 {
        if self.palette.len() >= 256 {
            return -1;
        }
        self.palette.push([r, g, b]);
        self.palette.len() as i32 - 1
    }

    pub fn set_pixel(&mut self, x: i32, y: i32, c: i32) {
        if x >= 0 && y >= 0 && x < self.w && y < self.h && c >= 0 {
            self.pixels[(y * self.w + x) as usize] = c as u8;
        }
    }

    pub fn get_pixel(&self, x: i32, y: i32) -> u8 {
        self.pixels[(y * self.w + x) as usize]
    }

    fn hline(&mut self, y: i32, mut x1: i32, mut x2: i32, c: i32) {
        if x2 < x1 {
            std::mem::swap(&mut x1, &mut x2);
        }
        for x in x1..=x2 {
            self.set_pixel(x, y, c);
        }
    }

    fn vline(&mut self, x: i32, mut y1: i32, mut y2: i32, c: i32) {
        if y2 < y1 {
            std::mem::swap(&mut y1, &mut y2);
        }
        for y in y1..=y2 {
            self.set_pixel(x, y, c);
        }
    }

    /// gdImageLine (Bresenham, after clipping to the image)
    pub fn line(&mut self, mut x1: i32, mut y1: i32, mut x2: i32, mut y2: i32, c: i32) {
        if !clip_1d(&mut x1, &mut y1, &mut x2, &mut y2, 0, self.w - 1) {
            return;
        }
        if !clip_1d(&mut y1, &mut x1, &mut y2, &mut x2, 0, self.h - 1) {
            return;
        }
        let dx = (x2 - x1).abs();
        let dy = (y2 - y1).abs();
        if dx == 0 {
            return self.vline(x1, y1, y2, c);
        }
        if dy == 0 {
            return self.hline(y1, x1, x2, c);
        }
        // thickness 1: wid is 1 either way
        if dy <= dx {
            let mut d = 2 * dy - dx;
            let (incr1, incr2) = (2 * dy, 2 * (dy - dx));
            let (mut x, mut y, ydir, xend) = if x1 > x2 { (x2, y2, -1, x1) } else { (x1, y1, 1, x2) };
            self.set_pixel(x, y, c);
            let step = if (y2 - y1) * ydir > 0 { 1 } else { -1 };
            while x < xend {
                x += 1;
                if d < 0 {
                    d += incr1;
                } else {
                    y += step;
                    d += incr2;
                }
                self.set_pixel(x, y, c);
            }
        } else {
            let mut d = 2 * dx - dy;
            let (incr1, incr2) = (2 * dx, 2 * (dx - dy));
            let (mut y, mut x, yend, xdir) = if y1 > y2 { (y2, x2, y1, -1) } else { (y1, x1, y2, 1) };
            self.set_pixel(x, y, c);
            let step = if (x2 - x1) * xdir > 0 { 1 } else { -1 };
            while y < yend {
                y += 1;
                if d < 0 {
                    d += incr1;
                } else {
                    x += step;
                    d += incr2;
                }
                self.set_pixel(x, y, c);
            }
        }
    }

    /// gdImageDashedLine (no clipping; 4 on, 4 off, starting 3 on)
    pub fn dashed_line(&mut self, x1: i32, y1: i32, x2: i32, y2: i32, c: i32) {
        let dx = (x2 - x1).abs();
        let dy = (y2 - y1).abs();
        let (mut step, mut on) = (0, true);
        // wid = thick / sin(atan2(dy, dx)): 1 / sin, or 1 when sin is 0
        let as_ = (dy as f64).atan2(dx as f64).sin();
        let wid = if as_ != 0.0 { (1.0 / as_) as i32 } else { 1 };
        let mut dash = |im: &mut Image, x: i32, y: i32, vert: bool| {
            step += 1;
            if step == DASH_SIZE {
                step = 0;
                on = !on;
            }
            if on {
                let ws = if vert { y } else { x } - wid / 2;
                for w in ws..ws + wid {
                    if vert {
                        im.set_pixel(x, w, c)
                    } else {
                        im.set_pixel(w, y, c)
                    }
                }
            }
        };
        if dy <= dx {
            let mut d = 2 * dy - dx;
            let (incr1, incr2) = (2 * dy, 2 * (dy - dx));
            let (mut x, mut y, ydir, xend) = if x1 > x2 { (x2, y2, -1, x1) } else { (x1, y1, 1, x2) };
            dash(self, x, y, true);
            let st = if (y2 - y1) * ydir > 0 { 1 } else { -1 };
            while x < xend {
                x += 1;
                if d < 0 {
                    d += incr1;
                } else {
                    y += st;
                    d += incr2;
                }
                dash(self, x, y, true);
            }
        } else {
            let mut d = 2 * dx - dy;
            let (incr1, incr2) = (2 * dx, 2 * (dx - dy));
            let (mut y, mut x, yend, xdir) = if y1 > y2 { (y2, x2, y1, -1) } else { (y1, x1, y2, 1) };
            dash(self, x, y, false);
            let st = if (x2 - x1) * xdir > 0 { 1 } else { -1 };
            while y < yend {
                y += 1;
                if d < 0 {
                    d += incr1;
                } else {
                    x += st;
                    d += incr2;
                }
                dash(self, x, y, false);
            }
        }
    }

    /// gdImageRectangle
    pub fn rectangle(&mut self, mut x1: i32, mut y1: i32, mut x2: i32, mut y2: i32, c: i32) {
        if x1 == x2 && y1 == y2 {
            return self.set_pixel(x1, y1, c);
        }
        if y2 < y1 {
            std::mem::swap(&mut y1, &mut y2);
        }
        if x2 < x1 {
            std::mem::swap(&mut x1, &mut x2);
        }
        if x1 == x2 || y1 == y2 {
            self.line(x1, y1, x2, y2, c);
        } else {
            self.line(x1, y1, x2, y1, c);
            self.line(x1, y2, x2, y2, c);
            self.line(x1, y1 + 1, x1, y2 - 1, c);
            self.line(x2, y1 + 1, x2, y2 - 1, c);
        }
    }

    /// gdImageFilledRectangle
    pub fn filled_rectangle(&mut self, mut x1: i32, mut y1: i32, mut x2: i32, mut y2: i32, c: i32) {
        if x1 == x2 && y1 == y2 {
            return self.set_pixel(x1, y1, c);
        }
        if x1 > x2 {
            std::mem::swap(&mut x1, &mut x2);
        }
        if y1 > y2 {
            std::mem::swap(&mut y1, &mut y2);
        }
        let (x1, x2) = (x1.max(0), x2.min(self.w - 1));
        let (y1, y2) = (y1.max(0), y2.min(self.h - 1));
        for y in y1..=y2 {
            for x in x1..=x2 {
                self.set_pixel(x, y, c);
            }
        }
    }

    /// gdImageString with gdTinyFont (5x8), byte by byte
    pub fn string_tiny(&mut self, mut x: i32, y: i32, s: &[u8], c: i32) {
        for &ch in s {
            let rows = &TINY_FONT[ch as usize * 8..ch as usize * 8 + 8];
            for (cy, &row) in rows.iter().enumerate() {
                for cx in 0..5 {
                    if row & (0x10 >> cx) != 0 {
                        self.set_pixel(x.saturating_add(cx), y.saturating_add(cy as i32), c);
                    }
                }
            }
            x = x.saturating_add(5);
        }
    }

    /// The image as a palette PNG (bit depth from the number of colours,
    /// as gd writes it).
    pub fn png(&self) -> Vec<u8> {
        let colors = self.palette.len().max(1);
        let depth: u8 = match colors {
            0..=2 => 1,
            3..=4 => 2,
            5..=16 => 4,
            _ => 8,
        };
        let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
        let mut ihdr = Vec::new();
        ihdr.extend((self.w as u32).to_be_bytes());
        ihdr.extend((self.h as u32).to_be_bytes());
        ihdr.extend([depth, 3, 0, 0, 0]);
        chunk(&mut out, b"IHDR", &ihdr);
        let mut plte: Vec<u8> = self.palette.iter().flatten().copied().collect();
        if plte.is_empty() {
            plte = vec![0, 0, 0];
        }
        chunk(&mut out, b"PLTE", &plte);
        let per = 8 / depth as usize;
        let row_bytes = (self.w as usize).div_ceil(per);
        let mut raw = Vec::with_capacity((row_bytes + 1) * self.h as usize);
        for y in 0..self.h {
            raw.push(0);
            let mut row = vec![0u8; row_bytes];
            for x in 0..self.w as usize {
                let v = self.pixels[y as usize * self.w as usize + x];
                let shift = 8 - depth as usize * (x % per + 1);
                row[x / per] |= v << shift;
            }
            raw.extend(row);
        }
        let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        std::io::Write::write_all(&mut z, &raw).expect("zlib");
        chunk(&mut out, b"IDAT", &z.finish().expect("zlib"));
        chunk(&mut out, b"IEND", &[]);
        out
    }
}

fn chunk(out: &mut Vec<u8>, kind: &[u8; 4], data: &[u8]) {
    out.extend((data.len() as u32).to_be_bytes());
    let start = out.len();
    out.extend(kind);
    out.extend(data);
    let crc = crc32(&out[start..]);
    out.extend(crc.to_be_bytes());
}

fn crc32(b: &[u8]) -> u32 {
    let mut c = 0xffff_ffffu32;
    for &x in b {
        c ^= x as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
        }
    }
    !c
}

/// clip_1d: clip the line to [mindim, maxdim] in its first coordinate;
/// false when it misses.
fn clip_1d(x0: &mut i32, y0: &mut i32, x1: &mut i32, y1: &mut i32, mindim: i32, maxdim: i32) -> bool {
    let slope = |x0: i32, y0: i32, x1: i32, y1: i32| (y1 - y0) as f64 / (x1 - x0) as f64;
    if *x0 < mindim {
        if *x1 < mindim {
            return false;
        }
        let m = slope(*x0, *y0, *x1, *y1);
        *y0 -= (m * (*x0 - mindim) as f64) as i32;
        *x0 = mindim;
        if *x1 > maxdim {
            *y1 = (*y1 as f64 + m * (maxdim - *x1) as f64) as i32;
            *x1 = maxdim;
        }
        return true;
    }
    if *x0 > maxdim {
        if *x1 > maxdim {
            return false;
        }
        let m = slope(*x0, *y0, *x1, *y1);
        *y0 += (m * (maxdim - *x0) as f64) as i32;
        *x0 = maxdim;
        if *x1 < mindim {
            *y1 -= (m * (*x1 - mindim) as f64) as i32;
            *x1 = mindim;
        }
        return true;
    }
    if *x1 > maxdim {
        let m = slope(*x0, *y0, *x1, *y1);
        *y1 += (m * (maxdim - *x1) as f64) as i32;
        *x1 = maxdim;
        return true;
    }
    if *x1 < mindim {
        let m = slope(*x0, *y0, *x1, *y1);
        *y1 -= (m * (*x1 - mindim) as f64) as i32;
        *x1 = mindim;
        return true;
    }
    true
}
