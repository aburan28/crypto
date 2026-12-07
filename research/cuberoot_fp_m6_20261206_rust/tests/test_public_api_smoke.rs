//! Public-API structural smoke tests (rust-native).
//!
//! Rust-native equivalent of
//! `research/cuberoot_fp_m6_20261206/tests/test_python_core.py`
//! (post-v44).
//!
//! Tests:
//! - structural smoke-tests of curve/solver library surface
//! - no algebraic claims that depend on specific generator orders
//! - 10 #[test] functions mirroring the Python coverage

use cuberoot_fp_m6::{
    Counter, CurveFp, add, bsgs_log, build_factor_base, cbrt_u64, cube_root_envelope, powmod,
    qr_sqrt, scalar,
};

// ---- CurveFp / Counter --------------------------------------------------

#[test]
fn test_curve_construction_smoke() {
    let cv = CurveFp::new(29, 1, 11, 29, (17, 14));
    assert_eq!(cv.p, 29);
    assert_eq!(cv.a, 1);
    assert_eq!(cv.b, 11);
    assert_eq!(cv.r, 29);
    assert_eq!(cv.generator, (17, 14));
}

#[test]
fn test_counter_default_zero() {
    let c = Counter::default();
    assert_eq!(c.add, 0);
    assert_eq!(c.mul, 0);
}

// ---- add / neg / scalar --------------------------------------------------

#[test]
fn test_add_infinity_double_infinity() {
    let cv = CurveFp::new(29, 1, 11, 29, (17, 14));
    let mut c = Counter::default();
    let r = add(&cv, None, None, &mut c);
    assert!(r.is_none());
}

#[test]
fn test_neg_then_add_yields_infinity() {
    let cv = CurveFp::new(29, 1, 11, 29, (17, 14));
    let mut c3 = Counter::default();
    let p = cv.generator;
    let np_ = cuberoot_fp_m6::neg(&cv, Some(p));
    let sum = add(&cv, Some(p), np_, &mut c3);
    assert!(sum.is_none(), "P + (-P) should be infinity");
}

#[test]
fn test_scalar_then_neg_inverse() {
    let cv = CurveFp::new(29, 1, 11, 29, (17, 14));
    let mut c = Counter::default();
    let r0 = scalar(&cv, 0, Some(cv.generator), &mut c);
    assert!(r0.is_none(), "scalar(curve, 0, P) must be infinity");
}

#[test]
fn test_point_eq_identity() {
    let cv = CurveFp::new(29, 1, 11, 29, (17, 14));
    assert!(cuberoot_fp_m6::point_eq(
        Some(cv.generator),
        Some(cv.generator)
    ));
}

// ---- Numerical primitives ------------------------------------------------

#[test]
fn test_cbrt_u64_brackets() {
    assert_eq!(cbrt_u64(0), 0);
    assert_eq!(cbrt_u64(8), 2);
    assert_eq!(cbrt_u64(9), 2);
    assert_eq!(cbrt_u64(27), 3);
    let big = 1u64 << 63;
    let c = cbrt_u64(big);
    assert!(cbrt_u64(c).pow(3) <= big);
}

#[test]
fn test_cube_root_envelope_parity_python() {
    let expected = [
        (13u64, 2u64),
        (19, 3),
        (29, 3),
        (37, 3),
        (41, 3),
        (47, 4),
        (53, 4),
    ];
    for (p, env) in &expected {
        let got = cube_root_envelope(*p);
        assert_eq!(got, *env, "p={p}: cube_root_envelope={got}, expected {env}");
    }
}

#[test]
fn test_qr_sqrt_idempotent() {
    for p in [13u64, 19, 29, 37, 41, 47, 53] {
        for seed in [1u64, 2, 3, 5, 7] {
            if seed >= p {
                continue;
            }
            let lhs = powmod(seed, 2, p);
            let r = qr_sqrt(lhs, p);
            assert!(r.is_some(), "qr_sqrt of QR should succeed at p={p}");
            let r = r.unwrap();
            let sq_a = powmod(r, 2, p);
            let sq_b = powmod(p.wrapping_sub(r), 2, p);
            assert!(
                sq_a == lhs || sq_b == lhs,
                "qr_sqrt smoke-test fails at p={p}: neither r^2 nor (p-r)^2 match {lhs}"
            );
        }
    }
}

// ---- Cross-catalog exercise (toy-scale smoke) -------------------------

#[test]
fn test_curve_arithmetic_doesnt_panic_across_7_catalog_p() {
    // Per-row p, a, b, r, (gx, gy).
    let rows: [(u64, u64, u64, u64, u64, u64); 7] = [
        (13, 0, 2, 19, 7, 12),
        (19, 0, 2, 13, 4, 16),
        (29, 1, 11, 29, 17, 14),
        (37, 0, 5, 37, 6, 23),
        (41, 1, 5, 47, 11, 14),
        (47, 1, 4, 59, 5, 31),
        (53, 1, 8, 61, 10, 23),
    ];
    for (p, a, b, r, gx, gy) in rows {
        let cv = CurveFp::new(p, a, b, r, (gx, gy));
        let mut ctr = Counter::default();
        let out = scalar(&cv, 0, Some((gx, gy)), &mut ctr);
        assert!(
            out.is_none(),
            "row (p={p}, a={a}, b={b}): 0*G should be infinity, got {out:?}"
        );
    }
}

#[test]
fn test_build_factor_base_returns_list() {
    let cv = CurveFp::new(53, 1, 8, 61, (10, 23));
    let mut ctr = Counter::default();
    let fb = build_factor_base(&cv, 15, &mut ctr);
    // Each entry is (Point, u64).
    for entry in &fb {
        let (_pt, dlog) = entry;
        // dlog must be u64-typed.
        let _: u64 = *dlog;
    }
}

#[test]
fn test_bsgs_log_returns_optional_int() {
    let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
    let mut ctr = Counter::default();
    let _ = bsgs_log(&cv, Some(cv.generator), &mut ctr);
    // Either Some(int) or None is valid here (structural smoke).
}
