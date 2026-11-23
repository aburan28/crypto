//! Smoke tests for the generic graph-based index-calculus engine.
//!
//! These run against the library (not the lib-test target, which has
//! pre-existing unrelated failures), so they exercise the public API only.

use crypto_lib::cryptanalysis::ec_ic_graph::{
    build_factor_base, build_pair_graph, curve_order_bsgs, find_prime_order_curve, graph_ic_dlp,
    is_prime_u64, pollard_rho_u64, Curve64, Fp, GraphIcOptions,
};
use num_bigint::BigUint;

fn big(x: u64) -> BigUint {
    BigUint::from(x)
}

/// Independent affine arithmetic in BigUint, to cross-check the Montgomery
/// path instead of trusting it.
fn big_add(
    p: &BigUint,
    a: &BigUint,
    x1: &BigUint,
    y1: &BigUint,
    x2: &BigUint,
    y2: &BigUint,
) -> Option<(BigUint, BigUint)> {
    if x1 == x2 {
        if y1 != y2 || y1 == &big(0) {
            return None;
        }
        let num = (big(3) * x1 * x1 + a) % p;
        let den = (big(2) * y1) % p;
        let den_inv = den.modpow(&(p - 2u32), p);
        let l = (num * den_inv) % p;
        let x3 = (&l * &l + p + p - x1 - x2) % p;
        let y3 = (&l * (x1 + p - &x3) + p - y1) % p;
        return Some((x3, y3));
    }
    let num = (y2 + p - y1) % p;
    let den = (x2 + p - x1) % p;
    let den_inv = den.modpow(&(p - 2u32), p);
    let l = (num * den_inv) % p;
    let x3 = (&l * &l + p + p - x1 - x2) % p;
    let y3 = (&l * (x1 + p - &x3) + p - y1) % p;
    Some((x3, y3))
}

fn big_mul(p: &BigUint, a: &BigUint, k: u64, x: &BigUint, y: &BigUint) -> Option<(BigUint, BigUint)> {
    let mut acc: Option<(BigUint, BigUint)> = None;
    let mut base = Some((x.clone(), y.clone()));
    let mut e = k;
    while e > 0 {
        if e & 1 == 1 {
            acc = match (acc, base.clone()) {
                (None, b) => b,
                (Some((ax, ay)), Some((bx, by))) => big_add(p, a, &ax, &ay, &bx, &by),
                (Some(_), None) => None,
            };
        }
        base = base.and_then(|(bx, by)| big_add(p, a, &bx, &by, &bx, &by));
        e >>= 1;
    }
    acc
}

#[test]
fn montgomery_matches_biguint_on_a_real_bench_curve() {
    let p = 65353u64;
    let a = 0u64;
    let b = 5u64;
    let n = 65521u64;
    let curve = Curve64::new(p, a, b, n);
    let g = curve.lift_x(1).expect("lift");
    assert!(curve.is_on_curve(g));
    assert_eq!(curve.scalar_mul(n, g), None, "[n]G must vanish");

    let bp = big(p);
    let ba = big(a);
    let gx = big(1); // F_B point 0 is the lift of x = 1
    let gy = big(curve.fp.from_mont(g.y));

    for k in [2u64, 3, 5, 7, 12345, 65520] {
        let mine = curve.scalar_mul(k, g);
        let theirs = big_mul(&bp, &ba, k, &gx, &gy);
        match (mine, theirs) {
            (Some(m), Some((tx, ty))) => {
                assert_eq!(big(curve.fp.from_mont(m.x)), tx, "x mismatch at k={k}");
                assert_eq!(big(curve.fp.from_mont(m.y)), ty, "y mismatch at k={k}");
            }
            (None, None) => {}
            _ => panic!("infinity disagreement at k={k}"),
        }
    }
}

#[test]
fn rho_recovers_a_small_known_scalar() {
    let curve = Curve64::new(65353, 0, 5, 65521);
    let g = curve.lift_x(1).unwrap();
    let d_true = 33566u64;
    let q = curve.scalar_mul(d_true, g).unwrap();
    let d = pollard_rho_u64(&curve, g, q, 5_000_000).expect("rho");
    assert_eq!(curve.scalar_mul(d, g), Some(q), "rho result must be a valid dlog");
    assert_eq!(d, d_true);
}

#[test]
fn bsgs_order_matches_published_bench_curve() {
    // j0-bench-16bit publishes p=65353, n=65521, b=5.
    let probe = Curve64::new(65353, 0, 5, 1);
    let (order, gen) = curve_order_bsgs(&probe).expect("order");
    assert_eq!(order, 65521);
    assert!(is_prime_u64(order));
    assert!(probe.scalar_mul(order, gen).is_none());
}

#[test]
fn prime_order_curve_search_at_31_bits() {
    let p = 2_147_483_647u64;
    let curve = find_prime_order_curve(p, p - 3, 1, 5_000).expect("curve");
    assert!(is_prime_u64(curve.n));
    assert!(curve.n > p && curve.n < p + 3 * 46341);
    let g = curve.lift_x(1).unwrap();
    assert!(curve.is_on_curve(g));
    assert!(curve.scalar_mul(curve.n, g).is_none());
}

#[test]
fn graph_engine_end_to_end_16_bits() {
    let curve = Curve64::new(65353, 0, 5, 65521);
    let g = curve.lift_x(1).unwrap();
    let d_true = 1234u64;
    let q = curve.scalar_mul(d_true, g).unwrap();
    let opts = GraphIcOptions {
        fb_size: 64,
        max_trials: 5_000_000,
        seed: 99,
        restart_every: 1 << 12,
    };
    let report = graph_ic_dlp(&curve, g, q, &opts, "test");
    assert!(report.verified_dg_eq_q, "{report:?}");
    assert_eq!(report.recovered_d, d_true.to_string());
}

#[test]
fn fp_batch_inversion_matches_pointwise() {
    let fp = Fp::new(65_353);
    let vals: Vec<u64> = (1..=64u64).map(|x| fp.to_mont(x)).collect();
    let mut batch = vals.clone();
    fp.batch_inv(&mut batch);
    for (i, v) in vals.iter().enumerate() {
        assert_eq!(batch[i], fp.inv(*v));
    }
}

#[test]
fn pair_graph_counts_are_consistent() {
    let curve = Curve64::new(65353, 0, 5, 65521);
    let fb = build_factor_base(&curve, 24);
    let graph = build_pair_graph(&curve, &fb.points);
    assert_eq!(graph.entries, 24 * 25 / 2);
    // every stored entry must reproduce the sum
    for (key, (i, j, _y)) in graph.table.iter().take(50) {
        let sum = curve.add(fb.points[*i as usize], fb.points[*j as usize]);
        let sum = sum.expect("finite sum");
        assert_eq!(curve.fp.from_mont(sum.x), *key);
    }
}
