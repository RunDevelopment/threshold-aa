use criterion::{Criterion, criterion_group, criterion_main};
use std::hint::black_box;
use threshold_aa::*;

fn criterion_benchmark(c: &mut Criterion) {
    let image = get_flower_image();
    let mut output = image.clone();

    c.bench_function("threshold_simple", |b| {
        b.iter(|| {
            threshold_no_aa(black_box(&image), &mut output, 128);
            black_box(&output);
        })
    });

    c.bench_function("threshold_aa_resize 800%", |b| {
        b.iter(|| {
            threshold_resize(black_box(&image), &mut output, 128, 8);
            black_box(&output);
        })
    });

    c.bench_function("threshold_aa_interp 4x4x4", |b| {
        b.iter(|| {
            threshold_interp_full(black_box(&image), &mut output, 128, PointSampler::<4>);
            black_box(&output);
        })
    });

    c.bench_function("threshold_aa_interp_edges 4x4x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, PointSampler::<4>);
            black_box(&output);
        })
    });

    c.bench_function("threshold_aa_interp_edges 1x1x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, PointSampler::<1>);
            black_box(&output);
        })
    });
    c.bench_function("threshold_aa_interp_edges 2x2x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, PointSampler::<2>);
            black_box(&output);
        })
    });
    c.bench_function("threshold_aa_interp_edges 16x16x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, PointSampler::<16>);
            black_box(&output);
        })
    });

    c.bench_function("lines 1x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, LineSampler::<1>);
            black_box(&output);
        })
    });

    c.bench_function("lines 2x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, LineSampler::<2>);
            black_box(&output);
        })
    });

    c.bench_function("lines 4x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, LineSampler::<4>);
            black_box(&output);
        })
    });

    c.bench_function("lines 8x4", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, LineSampler::<8>);
            black_box(&output);
        })
    });

    c.bench_function("exact", |b| {
        b.iter(|| {
            threshold_edges(black_box(&image), &mut output, 128, ExactArea);
            black_box(&output);
        })
    });
}

criterion_group!(benches, criterion_benchmark);
criterion_main!(benches);
