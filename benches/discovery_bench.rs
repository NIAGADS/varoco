//! Benchmarks for allele discovery.

use criterion::{criterion_group, criterion_main, Criterion};
use glnexus_core::types::{TopAQ, ZygosityGQ};
use std::hint::black_box;

fn bench_top_aq_insert(c: &mut Criterion) {
    c.bench_function("top_aq_insert", |b| {
        b.iter(|| {
            let mut top_aq = TopAQ::new();
            for i in 0..100 {
                top_aq.add(black_box(i));
            }
            black_box(top_aq.best())
        })
    });
}

fn bench_zygosity_gq_copy_number(c: &mut Criterion) {
    c.bench_function("zygosity_gq_copy_number", |b| {
        let mut zgq = ZygosityGQ::new();
        for i in 0..1000 {
            zgq.add(i % 100, if i % 2 == 0 { 1 } else { 2 });
        }

        b.iter(|| black_box(zgq.copy_number(black_box(30))))
    });
}

criterion_group!(benches, bench_top_aq_insert, bench_zygosity_gq_copy_number);
criterion_main!(benches);
