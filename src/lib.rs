use std::ops::{Deref, DerefMut};

use image::GrayImage;

mod bi;
mod edges;
mod resize_util;

pub use bi::*;
use resize_util::*;

pub fn get_image(name: &str) -> GrayImage {
    image::open(name).expect("Failed to open image").to_luma8()
}
pub fn get_flower_image() -> GrayImage {
    get_image("flower.png")
}

pub fn threshold_no_aa(src: &GrayImage, dest: &mut GrayImage, threshold: u8) {
    let w = src.width();
    let h = src.height();
    assert_eq!(dest.width(), w);
    assert_eq!(dest.height(), h);

    let src = src.deref();
    let dest = dest.deref_mut();

    for (i, &pixel) in src.iter().enumerate() {
        dest[i] = if pixel < threshold { 0 } else { 255 };
    }
}

pub fn threshold_resize(src: &GrayImage, dest: &mut GrayImage, threshold: u8, scale: u32) {
    let w = src.width();
    let h = src.height();
    assert_eq!(dest.width(), w);
    assert_eq!(dest.height(), h);

    // upscale with linear (triangle) interpolation
    let mut src_up = GrayImage::new(w * scale, h * scale);
    resize_gray(src, &mut src_up, ResizeFilter::Linear);

    // threshold the updated image in place
    for p in src_up.iter_mut() {
        *p = if *p < threshold { 0 } else { 255 };
    }

    // downscale with box filter
    resize_gray(&src_up, dest, ResizeFilter::Box);
}

pub fn threshold_interp_full(
    src: &GrayImage,
    dest: &mut GrayImage,
    threshold: u8,
    stategy: impl AreaStrategy,
) {
    let w = src.width() as usize;
    let h = src.height() as usize;
    assert_eq!(dest.width() as usize, w);
    assert_eq!(dest.height() as usize, h);

    let src = src.deref();
    let dest = dest.deref_mut();
    let threshold_f = threshold as f32;

    for y in 0..h {
        let y_t = y.saturating_sub(1);
        let y_c = y;
        let y_b = usize::min(y + 1, h - 1);

        let mut p_tl: f32;
        let mut p_tc: f32;
        let mut p_tr: f32;
        let mut p_cl: f32;
        let mut p_cc: f32;
        let mut p_cr: f32;
        let mut p_bl: f32;
        let mut p_bc: f32;
        let mut p_br: f32;

        // prepare the samples for the first pixel
        p_tr = src[y_t * w] as f32;
        p_cr = src[y_c * w] as f32;
        p_br = src[y_b * w] as f32;
        (p_tc, p_cc, p_bc) = (p_tr, p_cr, p_br);

        for x in 0..w {
            let x_r = usize::min(x + 1, w - 1);

            // the 9 pixels we need to sample
            // reuse the last pixel values and fetch the 3 new ones
            (p_tl, p_cl, p_bl) = (p_tc, p_cc, p_bc);
            (p_tc, p_cc, p_bc) = (p_tr, p_cr, p_br);

            p_tr = src[y_t * w + x_r] as f32;
            p_cr = src[y_c * w + x_r] as f32;
            p_br = src[y_b * w + x_r] as f32;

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

            let sum_area = stategy.get_area(q_tl, threshold_f)
                + stategy.get_area(q_tr, threshold_f)
                + stategy.get_area(q_bl, threshold_f)
                + stategy.get_area(q_br, threshold_f);
            dest[y * w + x] = (sum_area * (0.25 * 255.0) + 0.5) as u8;
        }
    }
}

pub fn threshold_edges(
    src: &GrayImage,
    dest: &mut GrayImage,
    threshold: u8,
    stategy: impl AreaStrategy,
) {
    let w = src.width() as usize;
    let h = src.height() as usize;
    assert_eq!(dest.width() as usize, w);
    assert_eq!(dest.height() as usize, h);

    let src = src.deref();
    let dest = dest.deref_mut();
    let threshold_f = threshold as f32;

    // apply simple thresholding first
    for (i, &pixel) in src.iter().enumerate() {
        dest[i] = if pixel < threshold { 0 } else { 255 };
    }

    // detect edges
    let edges = edges::find_edges(dest, w, h);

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

            let sum_area = stategy.get_area(q_tl, threshold_f)
                + stategy.get_area(q_tr, threshold_f)
                + stategy.get_area(q_bl, threshold_f)
                + stategy.get_area(q_br, threshold_f);
            dest[y * w + x] = (sum_area * (0.25 * 255.0) + 0.5) as u8;
        }
    }
}
