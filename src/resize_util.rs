use std::{
    collections::HashMap,
    ops::{Deref, DerefMut},
    sync::{LazyLock, Mutex},
};

use image::GrayImage;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ResizeFilter {
    Linear,
    Box,
}
impl ResizeFilter {
    fn to_resize_type(self) -> resize::Type {
        match self {
            ResizeFilter::Linear => resize::Type::Triangle,
            ResizeFilter::Box => resize::Type::Custom(resize::Filter::box_filter(0.5)),
        }
    }
}

struct GrayFormat;
impl resize::PixelFormat for GrayFormat {
    type InputPixel = u8;
    type OutputPixel = u8;
    type Accumulator = f32;

    #[inline(always)]
    fn new() -> Self::Accumulator {
        0.0
    }
    #[inline(always)]
    fn add(&self, acc: &mut Self::Accumulator, inp: u8, coeff: f32) {
        *acc += inp as f32 * coeff;
    }
    #[inline(always)]
    fn add_acc(acc: &mut Self::Accumulator, inp: Self::Accumulator, coeff: f32) {
        *acc += inp * coeff;
    }
    #[inline(always)]
    fn into_pixel(&self, acc: Self::Accumulator) -> u8 {
        acc as u8
    }
}

type CacheKey = (u32, u32, u32, u32, ResizeFilter);
static RESIZER_CACHE: LazyLock<Mutex<HashMap<CacheKey, resize::Resizer<GrayFormat>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

pub fn resize_gray(src: &GrayImage, dest: &mut GrayImage, filter: ResizeFilter) {
    let cache_key: CacheKey = (
        src.width(),
        src.height(),
        dest.width(),
        dest.height(),
        filter,
    );

    let mut cache = RESIZER_CACHE.lock().unwrap();

    let resizer = cache.entry(cache_key).or_insert_with(|| {
        resize::new(
            src.width() as usize,
            src.height() as usize,
            dest.width() as usize,
            dest.height() as usize,
            GrayFormat,
            filter.to_resize_type(),
        )
        .expect("Failed to create resizer")
    });

    resizer
        .resize(src.deref(), dest.deref_mut())
        .expect("Failed to resize image");
}
