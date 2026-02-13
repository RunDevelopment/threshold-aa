use image::GrayImage;
use threshold_aa::*;

pub fn measure(data: &dyn DataSource, strategy: impl AreaStrategy) -> TestResult {
    let mut tester = Tester::new(0.5, strategy);
    data.consume(&mut |k| {
        tester.test_kernel(k);
    });
    tester.get_result()
}

pub struct TestResult {
    #[allow(unused)]
    pub count: u32,
    #[allow(unused)]
    pub mse: f64,
    pub psnr: f64,
    pub max_error: (f64, Bilinear),
}
impl TestResult {
    #[allow(unused)]
    fn print(&self, name: &str) {
        println!("{name}: PSNR={:.2} MAX={:.4}", self.psnr, self.max_error.0);
    }
}

struct Tester<A> {
    threshold: f32,
    strategy: A,

    mse_sum: f64,
    count: u32,
    max_error: (f64, Bilinear),
}
impl<A: AreaStrategy> Tester<A> {
    fn new(threshold: f32, strategy: A) -> Self {
        Tester {
            threshold,
            strategy,

            mse_sum: 0.0,
            count: 0,
            max_error: (
                0.0,
                Bilinear {
                    x0y0: 0.0,
                    x1y0: 0.0,
                    x0y1: 0.0,
                    x1y1: 0.0,
                },
            ),
        }
    }

    fn test_kernel(&mut self, k: Bilinear) {
        let area = self.strategy.get_area(k, self.threshold);
        let ref_area = ReferenceArea.get_area(k, self.threshold);

        let e = area as f64 - ref_area as f64;
        self.mse_sum += e * e;
        self.count += 1;

        let e_abs = e.abs();
        if e_abs > self.max_error.0 {
            self.max_error = (e_abs, k);
        }
    }

    fn get_result(&self) -> TestResult {
        let mse = self.mse_sum / self.count as f64;
        let psnr = 10.0 * (1.0 / mse).log10();
        TestResult {
            count: self.count,
            mse,
            psnr,
            max_error: self.max_error,
        }
    }
}

pub trait DataSource {
    fn consume(&self, f: &mut dyn FnMut(Bilinear));
}

pub struct Synthetic;
impl DataSource for Synthetic {
    fn consume(&self, f: &mut dyn FnMut(Bilinear)) {
        let values = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
        for x0y0 in values {
            for x1y0 in values {
                for x0y1 in values {
                    for x1y1 in values {
                        f(Bilinear {
                            x0y0,
                            x1y0,
                            x0y1,
                            x1y1,
                        });
                    }
                }
            }
        }
    }
}

impl DataSource for &GrayImage {
    fn consume(&self, f: &mut dyn FnMut(Bilinear)) {
        for_each_edge_kernel(self, |mut k| {
            k.x0y0 /= 255.0;
            k.x1y0 /= 255.0;
            k.x0y1 /= 255.0;
            k.x1y1 /= 255.0;
            let min = k.x0y0.min(k.x1y0).min(k.x0y1).min(k.x1y1);
            let max = k.x0y0.max(k.x1y0).max(k.x0y1).max(k.x1y1);
            if max < 0.5 || min > 0.5 {
                // skip kernels that are completely below or above the threshold
                return;
            }
            f(k);
        });
    }
}
impl DataSource for GrayImage {
    fn consume(&self, f: &mut dyn FnMut(Bilinear)) {
        (&self).consume(f);
    }
}

fn for_each_edge_kernel(img: &GrayImage, mut f: impl FnMut(Bilinear)) {
    let w = img.width() as usize;
    let h = img.height() as usize;

    let mut binary = img.clone();
    threshold_no_aa(img, &mut binary, 128);

    // detect edges
    let edges = crate::edges::find_edges(binary.as_ref(), w, h);
    let src = img.as_ref();

    // AA edges
    for y in 0..h {
        let y_t = y.saturating_sub(1);
        let y_c = y;
        let y_b = usize::min(y + 1, h - 1);

        let mut last_x = usize::MAX;
        let mut p_tl: f32;
        let mut p_tc: f32 = 0.0;
        let mut p_tr: f32 = 0.0;
        let mut p_cl: f32;
        let mut p_cc: f32 = 0.0;
        let mut p_cr: f32 = 0.0;
        let mut p_bl: f32;
        let mut p_bc: f32 = 0.0;
        let mut p_br: f32 = 0.0;

        for x in edges.iter_x(y) {
            let x_l = x.saturating_sub(1);
            let x_c = x;
            let x_r = usize::min(x + 1, w - 1);

            // the 9 pixels we need to sample
            if x > 0 && last_x == x - 1 {
                // reuse the last pixel values and fetch the 3 new ones
                (p_tl, p_cl, p_bl) = (p_tc, p_cc, p_bc);
                (p_tc, p_cc, p_bc) = (p_tr, p_cr, p_br);
            } else {
                // fetch all 9 pixels
                p_tl = src[y_t * w + x_l] as f32;
                p_tc = src[y_t * w + x_c] as f32;
                p_cl = src[y_c * w + x_l] as f32;
                p_cc = src[y_c * w + x_c] as f32;
                p_bl = src[y_b * w + x_l] as f32;
                p_bc = src[y_b * w + x_c] as f32;
            }
            p_tr = src[y_t * w + x_r] as f32;
            p_cr = src[y_c * w + x_r] as f32;
            p_br = src[y_b * w + x_r] as f32;
            last_x = x;

            // setup the 4 quadrants for bilinear interpolation
            let h_l = (p_cc + p_cl) * 0.5;
            let h_r = (p_cc + p_cr) * 0.5;
            let h_t = (p_cc + p_tc) * 0.5;
            let h_b = (p_cc + p_bc) * 0.5;
            let h_tl = (p_cc + p_cl + p_tl + p_tc) * 0.25;
            let h_tr = (p_cc + p_cr + p_tr + p_tc) * 0.25;
            let h_bl = (p_cc + p_cl + p_bl + p_bc) * 0.25;
            let h_br = (p_cc + p_cr + p_br + p_bc) * 0.25;

            let q_tl = Bilinear {
                x0y0: h_tl,
                x1y0: h_t,
                x0y1: h_l,
                x1y1: p_cc,
            };
            let q_tr = Bilinear {
                x0y0: h_t,
                x1y0: h_tr,
                x0y1: p_cc,
                x1y1: h_r,
            };
            let q_bl = Bilinear {
                x0y0: h_l,
                x1y0: p_cc,
                x0y1: h_bl,
                x1y1: h_b,
            };
            let q_br = Bilinear {
                x0y0: p_cc,
                x1y0: h_r,
                x0y1: h_b,
                x1y1: h_br,
            };

            f(q_tl);
            f(q_tr);
            f(q_bl);
            f(q_br);
        }
    }
}
