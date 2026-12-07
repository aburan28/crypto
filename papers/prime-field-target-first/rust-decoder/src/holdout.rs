//! Deterministic qualification of small public control curves.
//!
//! Qualification selects the first eligible curve by public field and
//! cardinality data. Candidate guard results and discrete-log scores are absent
//! from this interface. Its exhaustive fixture-generation work is separate
//! from a solver supplied with the resulting curve parameters.

use crate::curve::{Curve, Point};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct HoldoutCurve {
    pub prime: u64,
    pub coefficient_a: u64,
    pub coefficient_b: u64,
    pub order: u64,
    pub generator: Point,
    pub candidates_tested: u64,
    pub cardinality_x_evaluations: u64,
    pub square_table_entries: u64,
}

impl HoldoutCurve {
    /// Validate a fresh instance of the selected public parameters.
    pub fn instantiate(&self) -> Result<Curve, String> {
        Curve::new(
            self.prime,
            self.coefficient_a,
            self.coefficient_b,
            self.order,
            self.generator,
        )
    }
}

/// Examine at most max_b nonzero coefficients in ascending order at a=2.
///
/// The field is limited to 100,003 for exhaustive qualification. Each y is
/// visited once to build the square table. Every nonsingular candidate then
/// visits all x values to obtain its exact cardinality. Prime-field validation
/// uses at most sqrt(p) trial divisions within this bounded fixture generator.
/// For small fields the candidate range ends at p-1 to keep b canonical.
pub fn qualify(prime: u64, max_b: u64) -> Result<HoldoutCurve, String> {
    if !(5..=100_003).contains(&prime) || !small_prime(prime) {
        return Err("qualification requires a prime field between 5 and 100003".into());
    }
    if !(1..=64).contains(&max_b) {
        return Err("qualification candidate budget must be between one and 64".into());
    }

    let mut smallest_root = vec![None; prime as usize];
    for y in 0..prime {
        let square = (u128::from(y) * u128::from(y) % u128::from(prime)) as usize;
        if smallest_root[square].is_none() {
            smallest_root[square] = Some(y);
        }
    }

    let coefficient_a = 2_u64;
    let mut candidates_tested = 0;
    let mut cardinality_x_evaluations = 0;
    for coefficient_b in 1..=max_b.min(prime - 1) {
        candidates_tested += 1;
        let discriminant = (4 * u128::from(coefficient_a).pow(3)
            + 27 * u128::from(coefficient_b).pow(2))
            % u128::from(prime);
        if discriminant == 0 {
            continue;
        }

        let mut order = 1_u64;
        let mut generator = None;
        for x in 0..prime {
            cardinality_x_evaluations += 1;
            let value = (u128::from(x).pow(3)
                + u128::from(coefficient_a) * u128::from(x)
                + u128::from(coefficient_b))
                % u128::from(prime);
            if let Some(y) = smallest_root[value as usize] {
                order += if y == 0 { 1 } else { 2 };
                generator.get_or_insert(Point::Affine { x, y });
            }
        }
        // For p>3, trace zero is the supersingular case in a prime field.
        if order == prime || order == prime + 1 {
            continue;
        }
        let Some(generator) = generator else {
            continue;
        };
        let selected = HoldoutCurve {
            prime,
            coefficient_a,
            coefficient_b,
            order,
            generator,
            candidates_tested,
            cardinality_x_evaluations,
            square_table_entries: prime,
        };
        // The exact group cardinality is the proposed subgroup order.
        // Curve::new checks primality and the generator's order.
        if selected.instantiate().is_ok() {
            return Ok(selected);
        }
    }

    Err(format!(
        "no eligible curve within {candidates_tested} candidates \
         ({cardinality_x_evaluations} x evaluations and {prime} square entries)"
    ))
}

fn small_prime(value: u64) -> bool {
    if value % 2 == 0 {
        return value == 2;
    }
    let mut divisor = 3;
    while divisor * divisor <= value {
        if value % divisor == 0 {
            return false;
        }
        divisor += 2;
    }
    value >= 2
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_cardinality(selected: &HoldoutCurve) -> u64 {
        let mut count = 1;
        for x in 0..selected.prime {
            for y in 0..selected.prime {
                let left = y * y % selected.prime;
                let right = (x.pow(3) + selected.coefficient_a * x + selected.coefficient_b)
                    % selected.prime;
                count += u64::from(left == right);
            }
        }
        count
    }

    #[test]
    fn selection_is_deterministic_and_has_exact_prime_cardinality() {
        for prime in [101, 211] {
            let selected = qualify(prime, 64).unwrap();
            assert_eq!(selected, qualify(prime, 64).unwrap());
            assert_eq!(selected.order, naive_cardinality(&selected));
            assert_ne!(selected.order, prime);
            assert_ne!(selected.order, prime + 1);
            assert_eq!(selected.square_table_entries, prime);
            assert!(selected.candidates_tested <= 64);
            assert!(selected.cardinality_x_evaluations <= prime * selected.candidates_tested);
            let curve = selected.instantiate().unwrap();
            assert_eq!(
                curve.mul(selected.order, selected.generator),
                Point::Infinity
            );
        }
    }

    #[test]
    fn rejects_invalid_fields_and_checks_a_one_candidate_budget() {
        for prime in [0, 3, 9, 100_005] {
            assert!(qualify(prime, 64).is_err());
        }
        assert!(qualify(101, 0).is_err());
        assert!(qualify(101, 65).is_err());
        let selected = qualify(5, 1).unwrap();
        assert_eq!(selected.candidates_tested, 1);
        assert_eq!(selected.cardinality_x_evaluations, 5);
        assert_eq!(selected.order, 7);
        assert_eq!(selected.order, naive_cardinality(&selected));
        let exhausted = qualify(101, 1).unwrap_err();
        assert!(exhausted.contains("within 1 candidates"));
        assert!(exhausted.contains("101 x evaluations and 101 square entries"));
    }

    #[test]
    fn qualifies_the_public_fresh_field_catalog() {
        for prime in [2003, 4001, 8009, 16001] {
            let selected = qualify(prime, 64).unwrap();
            assert_eq!(selected.prime, prime);
            assert!(selected.order > prime / 2);
            assert!(selected.instantiate().is_ok());
        }
    }
}
