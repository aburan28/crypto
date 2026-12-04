//! Exact signed rational reconstruction with an explicit Euclidean work ledger.
//!
//! Membership uses Euclid, not enumeration of possible denominators. For a
//! prime p and 2H² < p, at most one primitive fraction |u| <= H, 1 <= v <= H
//! represents a residue. The same uniqueness statement applies to unit
//! denominators for a composite modulus. Prime validation belongs to the
//! supplied curve boundary; it is not repeated by this module.

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct ArithmeticStats {
    pub reconstruction_calls: u64,
    /// All divisions in reconstruction, gcd, and modular-inverse Euclid loops.
    pub euclidean_divisions: u64,
    /// Calls to this module's actual modular-multiplication helper.
    pub modular_multiplications: u64,
    /// Accepted reconstructions whose congruence/unit/primitive checks passed.
    pub certificates: u64,
    pub fraction_pairs_tested: u64,
    pub square_root_calls: u64,
    pub nonresidue_trials: u64,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Fraction {
    pub numerator: i64,
    pub denominator: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct RationalHeight {
    modulus: u64,
    bound: u64,
}

impl RationalHeight {
    pub fn new(modulus: u64, bound: u64) -> Result<Self, String> {
        if !(3..=u64::from(u32::MAX)).contains(&modulus) {
            return Err("rational reconstruction modulus must be between 3 and u32::MAX".into());
        }
        if bound == 0 || u128::from(bound) * u128::from(bound) >= u128::from(modulus).div_ceil(2) {
            return Err("rational reconstruction requires a positive H and 2H² < modulus".into());
        }
        Ok(Self { modulus, bound })
    }

    pub fn modulus(self) -> u64 {
        self.modulus
    }

    pub fn bound(self) -> u64 {
        self.bound
    }

    /// Return the unique bounded primitive unit fraction, if one exists.
    ///
    /// Extended Euclid maintains r = s*p + t*x and stops at the first remainder
    /// no larger than H. Rational-reconstruction uniqueness then makes the
    /// normalized pair (sign(t)*r, |t|) the only possible bounded certificate.
    pub fn reconstruct(
        self,
        residue: u64,
        work: &mut ArithmeticStats,
    ) -> Result<Option<Fraction>, String> {
        if residue >= self.modulus {
            return Err("rational reconstruction residue must be canonical".into());
        }
        work.reconstruction_calls += 1;
        let (mut old_r, mut r) = (self.modulus, residue);
        let (mut old_t, mut t) = (0_i128, 1_i128);
        while r > self.bound {
            let quotient = old_r / r;
            work.euclidean_divisions += 1;
            let next_r = old_r % r;
            let next_t = i128::from(quotient)
                .checked_mul(t)
                .and_then(|product| old_t.checked_sub(product))
                .ok_or("rational reconstruction coefficient overflow")?;
            (old_r, r) = (r, next_r);
            (old_t, t) = (t, next_t);
        }
        let denominator = u64::try_from(t.unsigned_abs())
            .map_err(|_| "rational reconstruction denominator overflow")?;
        if denominator == 0 || denominator > self.bound {
            return Ok(None);
        }
        let numerator = if t < 0 { -(r as i64) } else { r as i64 };
        if gcd(r, denominator, work) != 1 || gcd(denominator, self.modulus, work) != 1 {
            return Ok(None);
        }
        let reconstructed = mul_mod(residue, denominator, self.modulus, work);
        if reconstructed != i128::from(numerator).rem_euclid(i128::from(self.modulus)) as u64 {
            return Err("rational reconstruction certificate has an invalid congruence".into());
        }
        work.certificates += 1;
        Ok(Some(Fraction {
            numerator,
            denominator,
        }))
    }

    /// Enumerate primitive fractions for finite controls, ordered by residue.
    ///
    /// On prime input this materializes Θ(H²) records. Gcds, modular inverses,
    /// and sorting add their own work. Its deliberate cap does not constrain
    /// the Euclidean membership evaluator above.
    pub fn fractions(self, work: &mut ArithmeticStats) -> Result<Vec<(u64, Fraction)>, String> {
        let pairs = (2 * u128::from(self.bound) + 1) * u128::from(self.bound);
        if pairs > 1_000_000 {
            return Err(
                "explicit fraction enumeration exceeds the one-million-pair audit cap".into(),
            );
        }
        let mut fractions = Vec::new();
        fractions
            .try_reserve(pairs as usize)
            .map_err(|_| "could not reserve the explicit fraction support")?;
        fractions.push((
            0,
            Fraction {
                numerator: 0,
                denominator: 1,
            },
        ));
        for denominator in 1..=self.bound {
            let Some(inverse) = inverse_mod(denominator, self.modulus, work) else {
                continue;
            };
            for magnitude in 1..=self.bound {
                work.fraction_pairs_tested += 2;
                if gcd(magnitude, denominator, work) != 1 {
                    continue;
                }
                let residue = mul_mod(magnitude, inverse, self.modulus, work);
                fractions.push((
                    residue,
                    Fraction {
                        numerator: magnitude as i64,
                        denominator,
                    },
                ));
                fractions.push((
                    self.modulus - residue,
                    Fraction {
                        numerator: -(magnitude as i64),
                        denominator,
                    },
                ));
            }
        }
        fractions.sort_unstable_by_key(|&(residue, _)| residue);
        if fractions.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err("primitive fraction residues unexpectedly collide".into());
        }
        Ok(fractions)
    }
}

pub(crate) fn gcd(mut left: u64, mut right: u64, work: &mut ArithmeticStats) -> u64 {
    while right != 0 {
        work.euclidean_divisions += 1;
        (left, right) = (right, left % right);
    }
    left
}

pub(crate) fn inverse_mod(value: u64, modulus: u64, work: &mut ArithmeticStats) -> Option<u64> {
    let (mut old_r, mut r) = (modulus, value % modulus);
    let (mut old_t, mut t) = (0_i128, 1_i128);
    while r != 0 {
        let quotient = old_r / r;
        work.euclidean_divisions += 1;
        (old_r, r) = (r, old_r % r);
        (old_t, t) = (t, old_t - i128::from(quotient) * t);
    }
    (old_r == 1).then(|| old_t.rem_euclid(i128::from(modulus)) as u64)
}

pub(crate) fn mul_mod(left: u64, right: u64, modulus: u64, work: &mut ArithmeticStats) -> u64 {
    work.modular_multiplications += 1;
    (u128::from(left) * u128::from(right) % u128::from(modulus)) as u64
}

pub(crate) fn pow_mod(
    mut base: u64,
    mut exponent: u64,
    modulus: u64,
    work: &mut ArithmeticStats,
) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul_mod(result, base, modulus, work);
        }
        base = mul_mod(base, base, modulus, work);
        exponent >>= 1;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn reference_gcd(mut a: u64, mut b: u64) -> u64 {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    }

    fn reference_fractions(modulus: u64, bound: u64) -> BTreeMap<u64, Fraction> {
        let mut result = BTreeMap::new();
        for denominator in 1..=bound {
            let Some(inverse) = (1..modulus).find(|&x| denominator * x % modulus == 1) else {
                continue;
            };
            for numerator in -(bound as i64)..=bound as i64 {
                if reference_gcd(numerator.unsigned_abs(), denominator) != 1 {
                    continue;
                }
                let residue = (i128::from(numerator) * i128::from(inverse))
                    .rem_euclid(i128::from(modulus)) as u64;
                assert!(result
                    .insert(
                        residue,
                        Fraction {
                            numerator,
                            denominator,
                        }
                    )
                    .is_none());
            }
        }
        result
    }

    #[test]
    fn euclidean_membership_matches_independent_primitive_fraction_oracle() {
        for modulus in [3, 5, 19, 101, 509] {
            for bound in 1..=8 {
                if 2 * bound * bound >= modulus {
                    continue;
                }
                let height = RationalHeight::new(modulus, bound).unwrap();
                let expected = reference_fractions(modulus, bound);
                let enumerated: BTreeMap<_, _> = height
                    .fractions(&mut ArithmeticStats::default())
                    .unwrap()
                    .into_iter()
                    .collect();
                assert_eq!(enumerated, expected);
                let mut work = ArithmeticStats::default();
                for residue in 0..modulus {
                    let actual = height.reconstruct(residue, &mut work).unwrap();
                    assert_eq!(actual, expected.get(&residue).copied());
                }
                assert_eq!(work.reconstruction_calls, modulus);
                assert_eq!(work.certificates, expected.len() as u64);
                assert!(work.euclidean_divisions > 0);
            }
        }
    }

    #[test]
    fn primitive_unit_certificates_work_for_composite_moduli_too() {
        for modulus in [9, 15, 21, 35, 121] {
            for bound in 1..=5 {
                if 2 * bound * bound >= modulus {
                    continue;
                }
                let height = RationalHeight::new(modulus, bound).unwrap();
                let expected = reference_fractions(modulus, bound);
                for residue in 0..modulus {
                    assert_eq!(
                        height
                            .reconstruct(residue, &mut ArithmeticStats::default())
                            .unwrap(),
                        expected.get(&residue).copied()
                    );
                }
            }
        }
    }

    #[test]
    fn signed_zero_boundary_and_invalid_inputs_are_explicit() {
        let height = RationalHeight::new(101, 7).unwrap();
        let mut work = ArithmeticStats::default();
        assert_eq!(
            height.reconstruct(0, &mut work).unwrap(),
            Some(Fraction {
                numerator: 0,
                denominator: 1
            })
        );
        assert_eq!(
            height.reconstruct(100, &mut work).unwrap(),
            Some(Fraction {
                numerator: -1,
                denominator: 1
            })
        );
        assert!(height.reconstruct(101, &mut work).is_err());
        for (modulus, bound) in [(2, 1), (101, 0), (98, 7), (101, 8), (u64::MAX, 1)] {
            assert!(RationalHeight::new(modulus, bound).is_err());
        }
        let large = RationalHeight::new(u64::from(u32::MAX), 46_340).unwrap();
        assert!(large.fractions(&mut work).is_err());
    }

    #[test]
    fn explicit_prime_support_has_the_totient_cardinality() {
        for bound in 1..=7 {
            let actual = RationalHeight::new(101, bound)
                .unwrap()
                .fractions(&mut ArithmeticStats::default())
                .unwrap();
            let phi_sum: u64 = (1..=bound)
                .map(|v| (1..=v).filter(|&u| reference_gcd(u, v) == 1).count() as u64)
                .sum();
            assert_eq!(actual.len() as u64, 4 * phi_sum - 1);
        }
    }
}
