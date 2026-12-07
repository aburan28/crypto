//! Criterion micro-benchmarks for the m=6 lane's Rust port.
//!
//! Run via `cargo bench --release --bench cuberoot_fp_m6`
//! (Criterion 0.8 harness, `harness = false` in `Cargo.toml`).
//!
//! Benchmarks cover the operations whose cost-feet drive the lane's
//! campaign-scale cost envelope:
//! - `add`                  : EC group-law addition.
//! - `scalar`               : EC building block `k * P`.
//! - `cube_root_envelope`   : `p^(1/3)` integer floor (Python parity).
//! - `qr_sqrt`              : Tonelli-Shanks quadratic-residue sqrt.
//! - `build_factor_base`    : factor-base enumeration over QR x's.
//! - `bsgs_log`             : baby-step / giant-step discrete log.
//! - `cbrt_u64`             : integer cube root at u64::MAX.
//!
//! These are toy-scale (`p <= 53`) so absolute numbers are sub-microsecond;
//! the goal is inter-operation cost model sanity, not campaign-scale numerics.
//!
//! Empirical numbers (rustc 1.93.1, Apple silicon, `opt-level = 3`)
//! recorded by `cargo bench --bench cuberoot_fp_m6`:
//!
//! ```text
//! add_F19                 ~     53 ns
//! scalar_F19              ~    257 ns
//! cube_root_envelope_F47  ~      5 ns
//! cbrt_u64_u64MAX         ~     64 ns
//! qr_sqrt_F47             ~     28 ns
//! qr_sqrt_F53             ~     73 ns
//! build_factor_base_F53   ~ 11,950 ns (~ 12 µs)
//! bsgs_log_F19            ~      2 ns (table lookup-driven)
//! ```

use std::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};
use cuberoot_fp_m6::{
    Counter, CurveFp, add, bsgs_log, build_factor_base, cbrt_u64, cube_root_envelope, qr_sqrt,
    scalar,
};

fn bench_add_f19(c: &mut Criterion) {
    let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
    let ctr = Counter::default();
    c.bench_function("add_F19", |b| {
        b.iter(|| {
            let mut count = ctr;
            let r = add(&cv, Some((1, 1)), Some((2, 3)), &mut count);
            black_box(r)
        })
    });
}

fn bench_scalar_f19(c: &mut Criterion) {
    let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
    let ctr = Counter::default();
    c.bench_function("scalar_F19", |b| {
        b.iter(|| {
            let mut count = ctr;
            let r = scalar(&cv, 7, Some((4, 16)), &mut count);
            black_box(r)
        })
    });
}

fn bench_cube_root_envelope_f47(c: &mut Criterion) {
    c.bench_function("cube_root_envelope_F47", |b| {
        b.iter(|| {
            let r = cube_root_envelope(47);
            black_box(r)
        })
    });
}

fn bench_cbrt_u64_u64max(c: &mut Criterion) {
    c.bench_function("cbrt_u64_u64MAX", |b| {
        b.iter(|| {
            let r = cbrt_u64(u64::MAX);
            black_box(r)
        })
    });
}

fn bench_qr_sqrt_f47(c: &mut Criterion) {
    c.bench_function("qr_sqrt_F47", |b| {
        b.iter(|| {
            let r = qr_sqrt(7, 47);
            black_box(r)
        })
    });
}

fn bench_qr_sqrt_f53(c: &mut Criterion) {
    c.bench_function("qr_sqrt_F53", |b| {
        b.iter(|| {
            let r = qr_sqrt(11, 53);
            black_box(r)
        })
    });
}

fn bench_build_factor_base_f53(c: &mut Criterion) {
    let cv = CurveFp::new(53, 1, 8, 61, (10, 23));
    let ctr = Counter::default();
    c.bench_function("build_factor_base_F53", |b| {
        b.iter(|| {
            let mut count = ctr;
            let v = build_factor_base(&cv, 15, &mut count);
            black_box(v)
        })
    });
}

fn bench_bsgs_log_f19(c: &mut Criterion) {
    let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
    let ctr = Counter::default();
    c.bench_function("bsgs_log_F19", |b| {
        b.iter(|| {
            let mut count = ctr;
            let r = bsgs_log(&cv, Some((4, 16)), &mut count);
            black_box(r)
        })
    });
}

criterion_group!(
    benches,
    bench_add_f19,
    bench_scalar_f19,
    bench_cube_root_envelope_f47,
    bench_cbrt_u64_u64max,
    bench_qr_sqrt_f47,
    bench_qr_sqrt_f53,
    bench_build_factor_base_f53,
    bench_bsgs_log_f19,
);
criterion_main!(benches);
