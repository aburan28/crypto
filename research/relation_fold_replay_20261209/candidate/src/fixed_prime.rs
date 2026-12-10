//! Special-form reduction, HAC §14.3.4. Every u128 input is supported.
//! This is public-certificate arithmetic; no constant-time claim is made.
const P31: u128 = (1u128 << 31) - 1;
const MASK53: u128 = (1u128 << 53) - 1;
const P53: u128 = (1u128 << 53) - 111;

#[inline(always)]
pub fn reduce<const P: u64>(mut x: u128) -> u64 {
    if P == P31 as u64 {
        // After four folds: x < 2^31+128 < 2*P31. Each fold is congruent.
        x = (x & P31) + (x >> 31);
        x = (x & P31) + (x >> 31);
        x = (x & P31) + (x >> 31);
        x = (x & P31) + (x >> 31);
        if x >= P31 {
            (x - P31) as u64
        } else {
            x as u64
        }
    } else if P == P53 as u64 {
        // First fold <2^82, second <2^53+2^36 <2*P53, for ANY u128.
        x = (x & MASK53) + 111 * (x >> 53);
        x = (x & MASK53) + 111 * (x >> 53);
        if x >= P53 {
            (x - P53) as u64
        } else {
            x as u64
        }
    } else {
        // Preserve generic internal arithmetic; public replay still rejects P.
        (x % u128::from(P)) as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn check<const P: u64>(x: u128) {
        let r = reduce::<P>(x);
        assert_eq!(u128::from(r), x % u128::from(P));
        assert!(r < P);
    }
    #[test]
    fn exhaustive_sixteen_bit_limbs_and_complements_both_fields() {
        let mut comparisons = 0usize;
        for shift in (0..128).step_by(16) {
            for limb in 0u128..=65535 {
                let x = limb << shift;
                for y in [x, !x] {
                    check::<2147483647>(y);
                    check::<9007199254740881>(y);
                    comparisons += 2;
                }
            }
        }
        assert_eq!(comparisons, 2_097_152);
        println!("primitive limb/complement comparisons: {comparisons}; no PRNG/selection seed");
    }
    fn boundaries<const P: u64>() {
        let p = u128::from(P);
        let product = (p - 1).checked_mul(p - 1).unwrap();
        let budget = product.checked_mul(1_000_000).unwrap();
        for x in [
            0,
            1,
            p - 1,
            p,
            p + 1,
            2 * p - 1,
            2 * p,
            product - 1,
            product,
            product + 1,
            budget - 1,
            budget,
            budget + 1,
            u128::from(u64::MAX),
            u128::MAX,
        ] {
            check::<P>(x);
        }
        for bit in 0..128 {
            let x = 1u128 << bit;
            for y in [x - 1, x, x + 1] {
                check::<P>(y);
            }
        }
        for a in [0, 1, p - 2, p - 1, p, p + 1, u128::from(u64::MAX)] {
            for b in [0, 1, p - 2, p - 1, p, p + 1, u128::from(u64::MAX)] {
                check::<P>(a.checked_mul(b).unwrap());
            }
        }
    }
    #[test]
    fn products_power_boundaries_and_lazy_budget_extremes() {
        boundaries::<2147483647>();
        boundaries::<9007199254740881>();
    }
    #[test]
    fn full_width_stage_bounds_justify_one_final_subtraction() {
        let mut bound = u128::MAX;
        for _ in 0..4 {
            bound = (bound >> 31).checked_add(P31).unwrap();
        }
        assert!(bound < 2 * P31);
        let mut bound = u128::MAX;
        for _ in 0..2 {
            bound = (bound >> 53)
                .checked_mul(111)
                .unwrap()
                .checked_add(MASK53)
                .unwrap();
        }
        assert!(bound < 2 * P53);
    }
    #[test]
    fn generic_internal_fallback_unchanged_and_public_field_still_refuses() {
        for x in [0, 1, 16, 17, 18, u128::from(u64::MAX), u128::MAX] {
            check::<17>(x);
        }
        let input = br#"{"prime":17,"variables":["x","y","z"],"polynomials":[]}"#;
        let wire=br#"{"version":1,"definitions":[],"basis":[],"input_reductions":[],"pair_reductions":[]}"#;
        assert!(crate::packed::verify_json(input, wire)
            .unwrap_err()
            .contains("unsupported prime"));
    }
}
