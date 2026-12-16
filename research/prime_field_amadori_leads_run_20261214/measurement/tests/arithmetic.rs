//! Arithmetic known-answer tests for the independent replay implementation.

use amo_measurement::curve::{signed_points_is_o, Pt};
use amo_measurement::fp::Fp;

/// T101: y^2 = x^3 + 59x + 6 over F_101, r = 107, G = (78,4), Q = (28,28).
const P: u64 = 101;
const A: u64 = 59;
const R: u64 = 107;

fn g() -> Pt {
    Pt(Some((78, 4)))
}

fn q() -> Pt {
    Pt(Some((28, 28)))
}

#[test]
fn scalar_mult_known_answers() {
    let f = Fp::new(P);
    // [k]G values computed with the independent scratch implementation
    // (plain Python modular arithmetic) before the crate was written.
    // values from the independent scratch implementation (plain Python
    // modular arithmetic) that verified the 16/16 recorded L2 points before
    // this crate was written
    let known: &[(u64, (u64, u64))] = &[
        (1, (78, 4)),
        (2, (79, 68)),
        (3, (0, 39)),
        (4, (53, 56)),
        (5, (6, 24)),
        (10, (83, 9)),
        (53, (16, 20)),
        (106, (78, 97)), // [r-1]G = -G
    ];
    for &(k, _) in known {
        let p = g().scalar(k, &f, A);
        if k == 107 {
            assert!(p.is_o(), "[r]G should be O, got {p:?}");
            continue;
        }
        let expected = known.iter().find(|&&(kk, _)| kk == k).unwrap().1;
        assert_eq!(
            p.xy(),
            Some(expected),
            "[{k}]G mismatch: got {:?}, expected {expected:?}",
            p.xy()
        );
    }
}

#[test]
fn labeled_point_consistency() {
    let f = Fp::new(P);
    // [33]G + [13]Q = (9, 85) on T101 (verified in the scratch run)
    let ru = g().scalar(33, &f, A);
    let rv = q().scalar(13, &f, A);
    let pt = ru.add(&rv, &f, A);
    assert_eq!(pt.xy(), Some((9, 85)), "got {pt:?}");
}

#[test]
fn zero_sum_predicate() {
    let f = Fp::new(P);
    // P(9,85) + P(85,4) + ... build a known zero-sum from the scratch run:
    // -([18]G+[84]Q) + ([48]G+[7]Q) + Q = O on T101
    let p1 = g().scalar(18, &f, A).add(&q().scalar(84, &f, A), &f, A);
    let p2 = g().scalar(48, &f, A).add(&q().scalar(7, &f, A), &f, A);
    let ok = signed_points_is_o(&[-1, 1, 1], &[p1, p2, q()], &f, A);
    assert!(ok, "signed zero-sum should hold");
    let bad = signed_points_is_o(&[-1, 1, 1], &[p1, p2, g()], &f, A);
    assert!(!bad, "swapping Q for G should break it");
}

#[test]
fn doubling_law() {
    let f = Fp::new(P);
    // [2]G two ways: G+G and scalar 2
    let gg = g().add(&g(), &f, A);
    let g2 = g().scalar(2, &f, A);
    assert_eq!(gg.xy(), g2.xy(), "G+G vs [2]G");
    assert_eq!(gg.xy(), Some((79, 68)));
}