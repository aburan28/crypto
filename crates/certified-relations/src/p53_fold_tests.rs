//! Arithmetic checks only; fixed selection instances and existing tests stay intact.
use super::*;

const P53: u64 = (1u64 << 53) - 111;
const MASK: u64 = (1u64 << 53) - 1;

#[test]
fn both_fold_stages_fit_and_one_subtraction_suffices() {
    let first_max = MASK.checked_mul(112).unwrap();
    assert!(first_max < (1u64 << 60));
    assert_eq!(first_max >> 53, 111);
    let second_max = MASK.checked_add(111 * (first_max >> 53)).unwrap();
    assert!(second_max < P53.checked_mul(2).unwrap());
    let product_max = u128::from(MASK).checked_mul(u128::from(MASK)).unwrap();
    assert!(product_max < (1u128 << 106));
}

#[test]
fn arbitrary_and_canonical_limb_sweep_matches_ordinary_remainder() {
    let mut comparisons = 0u64;
    for limb in 0..=u16::MAX {
        for shift in [0, 16, 32, 48] {
            let a = u64::from(limb) << shift;
            let b = !a.rotate_left(17);
            for p in [17, (1u64 << 31) - 1, P53, 18446744073709551557] {
                for (a, b) in [(a, b), (a % p, b % p), (a, b & MASK)] {
                    assert_eq!(
                        mul(a, b, p),
                        ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64,
                        "a={a}, b={b}, p={p}"
                    );
                    comparisons += 1;
                }
            }
        }
    }
    assert_eq!(comparisons, 3_145_728);
}

#[test]
fn boundary_and_generic_fallback_semantics_are_preserved() {
    let mut values = vec![
        0,
        1,
        2,
        (1u64 << 31) - 1,
        P53 / 2,
        P53 - 1,
        P53,
        P53 + 1,
        MASK - 1,
        MASK,
        MASK + 1,
        u64::MAX - 1,
        u64::MAX,
    ];
    for k in 0..64 {
        values.push(1u64 << k);
    }
    for p in [1, 2, 17, (1u64 << 31) - 1, P53, u64::MAX] {
        for &a in &values {
            for &b in &values {
                assert_eq!(
                    mul(a, b, p),
                    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
                );
            }
        }
    }
    let p = std::hint::black_box(0);
    assert!(std::panic::catch_unwind(|| mul(7, 9, p)).is_err());
    assert!(std::panic::catch_unwind(|| (7u128 * 9) % u128::from(p)).is_err());
}

#[cfg(feature = "count-field-ops")]
#[test]
fn one_old_product_charge_survives_each_dispatch_branch() {
    reset_counters();
    for (a, b, p) in [
        (7, 9, P53),
        (MASK, MASK, P53),
        (MASK + 1, MASK, P53),
        (7, 9, (1u64 << 31) - 1),
        (u64::MAX, 19, 17),
    ] {
        let _ = mul(a, b, p);
    }
    let c = counters();
    assert_eq!(c.modular_products, 5);
    assert_eq!(c.coefficient_updates, 0);
    assert_eq!(c.nontrivial_inversions, 0);
}
