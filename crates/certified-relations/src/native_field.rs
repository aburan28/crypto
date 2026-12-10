//! Counter-free guarded products. Native callers retain their original charge
//! and generic fallback, including unsupported moduli and zero-modulus panics.

const M31: u64 = (1u64 << 31) - 1;
const P53: u64 = (1u64 << 53) - 111;
const MASK53: u64 = (1u64 << 53) - 1;

/// Return a canonical residue only in a proved bounded special-prime domain.
/// `None` requires the caller's original fallback. This function does not charge
/// any field operation, touch counters/TLS, allocate or validate other moduli.
#[inline]
pub fn guarded_product(a: u64, b: u64, p: u64) -> Option<u64> {
    if p == M31 && (a | b) <= M31 {
        let x = a * b;
        let folded = (x & M31) + (x >> 31);
        Some(if folded >= M31 { folded - M31 } else { folded })
    } else if p == P53 && (a | b) <= MASK53 {
        let x = u128::from(a) * u128::from(b);
        let first = ((x as u64) & MASK53) + 111 * ((x >> 53) as u64);
        let second = (first & MASK53) + 111 * (first >> 53);
        Some(if second >= P53 { second - P53 } else { second })
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn compare(a: u64, b: u64, p: u64) {
        let eligible =
            (p == M31 && a <= M31 && b <= M31) || (p == P53 && a <= MASK53 && b <= MASK53);
        match guarded_product(a, b, p) {
            Some(value) => {
                assert!(eligible);
                assert!(value < p);
                assert_eq!(
                    value,
                    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
                );
            }
            None => assert!(!eligible),
        }
    }

    #[test]
    fn checked_stage_bounds_cover_both_guard_domains() {
        let product = u128::from(M31).checked_mul(u128::from(M31)).unwrap();
        let folded_bound = M31.checked_add((product >> 31) as u64).unwrap();
        assert!(folded_bound < M31.checked_mul(2).unwrap());
        let first = MASK53.checked_mul(112).unwrap();
        assert!(first < (1u64 << 60));
        assert_eq!(first >> 53, 111);
        let second = MASK53.checked_add(111 * (first >> 53)).unwrap();
        assert!(second < P53.checked_mul(2).unwrap());
    }

    #[test]
    fn deterministic_limb_sweep_checks_eligibility_and_residues() {
        let mut comparisons = 0u64;
        for limb in 0..=u16::MAX {
            for shift in [0, 16, 32, 48] {
                let a = u64::from(limb) << shift;
                let b = !a.rotate_left(17);
                for p in [17, M31, P53, 18446744073709551557] {
                    for (a, b) in [(a, b), (a % p, b % p), (a, b & MASK53)] {
                        compare(a, b, p);
                        comparisons += 1;
                    }
                }
            }
        }
        assert_eq!(comparisons, 3_145_728);
    }

    #[test]
    fn boundaries_and_all_fallback_classes_are_explicit() {
        let mut values = vec![
            0,
            1,
            2,
            M31 - 1,
            M31,
            M31 + 1,
            P53 - 1,
            P53,
            P53 + 1,
            MASK53 - 1,
            MASK53,
            MASK53 + 1,
            u64::MAX - 1,
            u64::MAX,
        ];
        for k in 0..64 {
            values.push(1u64 << k);
        }
        for p in [0, 1, 2, 17, M31, P53, u64::MAX] {
            for &a in &values {
                for &b in &values {
                    compare(a, b, p);
                }
            }
        }
        assert_eq!(guarded_product(M31 + 1, 1, M31), None);
        assert_eq!(guarded_product(MASK53 + 1, 1, P53), None);
        assert_eq!(guarded_product(1, 1, 0), None);
    }

    #[cfg(feature = "count-field-ops")]
    #[test]
    fn pure_helper_does_not_double_charge_producer_counters() {
        crate::reset_counters();
        assert_eq!(guarded_product(7, 9, M31), Some(63));
        assert_eq!(guarded_product(7, 9, P53), Some(63));
        assert_eq!(guarded_product(7, 9, 17), None);
        let c = crate::counters();
        assert_eq!(
            (
                c.modular_products,
                c.coefficient_updates,
                c.nontrivial_inversions
            ),
            (0, 0, 0)
        );
    }
}
