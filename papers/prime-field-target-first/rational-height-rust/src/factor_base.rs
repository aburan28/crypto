//! Direct primitive-fraction enumeration and rational curve lifting.
//!
//! Abscissas are generated directly, without a discrete-log table. Square roots
//! use Tonelli--Shanks on the prime validated by `Curve`. The Curve membership
//! boundary may enumerate a small subgroup when rank-two rational torsion is
//! possible; that validation work remains in the library's arithmetic ledger.

use crate::rational::{mul_mod, pow_mod, ArithmeticStats, RationalHeight};
use interval_hint_decoder::curve::{Curve, Point};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BasePoint {
    pub point: Point,
    pub column: usize,
    pub sign: i64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FactorBase {
    pub height: u64,
    pub modulus: u64,
    pub raw_residue_count: usize,
    /// Only abscissas that lift inside the selected subgroup; one matrix column each.
    pub abscissas: Vec<u64>,
    /// Both orientations; sign +1 uses the smaller canonical ordinate.
    pub points: Vec<BasePoint>,
}

pub fn build(
    curve: &Curve,
    coefficient_a: u64,
    coefficient_b: u64,
    height: u64,
    work: &mut ArithmeticStats,
) -> Result<FactorBase, String> {
    let prime = curve.field_modulus();
    let reconstructed = Curve::new(
        prime,
        coefficient_a,
        coefficient_b,
        curve.order(),
        curve.generator(),
    )?;
    if reconstructed != *curve {
        return Err("factor-base coefficients do not match the supplied curve".into());
    }
    let residues = RationalHeight::new(prime, height)?.fractions(work)?;
    let mut base = FactorBase {
        height,
        modulus: prime,
        raw_residue_count: residues.len(),
        abscissas: Vec::new(),
        points: Vec::new(),
    };
    for (x, _) in residues {
        let x_squared = mul_mod(x, x, prime, work);
        let x_cubed = mul_mod(x_squared, x, prime, work);
        let ax = mul_mod(coefficient_a, x, prime, work);
        let rhs = (x_cubed + ax + coefficient_b) % prime;
        let Some(y) = sqrt_mod(rhs, prime, work)? else {
            continue;
        };
        // This filters actual subgroup membership; [n]P=O is not substituted
        // for the Curve boundary's stronger check on rank-two torsion.
        let Ok(point) = curve.point(x, y) else {
            continue;
        };
        let column = base.abscissas.len();
        base.abscissas.push(x);
        base.points.push(BasePoint {
            point,
            column,
            sign: 1,
        });
        if y != 0 {
            let opposite = curve.point(x, prime - y)?;
            base.points.push(BasePoint {
                point: opposite,
                column,
                sign: -1,
            });
        }
    }
    Ok(base)
}

/// Prime is supplied by an already validated Curve, never by an untrusted
/// primality guess. The deterministic nonresidue search is counted separately;
/// no polylogarithmic worst-case bound for that search is asserted.
fn sqrt_mod(value: u64, prime: u64, work: &mut ArithmeticStats) -> Result<Option<u64>, String> {
    if prime < 3 || prime % 2 == 0 || value >= prime {
        return Err("Tonelli--Shanks expects a canonical residue and an odd prime".into());
    }
    work.square_root_calls += 1;
    if value == 0 {
        return Ok(Some(0));
    }
    if pow_mod(value, (prime - 1) / 2, prime, work) != 1 {
        return Ok(None);
    }
    let root = if prime % 4 == 3 {
        pow_mod(value, (prime + 1) / 4, prime, work)
    } else {
        let powers_of_two = (prime - 1).trailing_zeros();
        let odd_part = (prime - 1) >> powers_of_two;
        let mut nonresidue = 2;
        loop {
            if nonresidue >= prime {
                return Err("no quadratic nonresidue found for the validated prime".into());
            }
            work.nonresidue_trials += 1;
            if pow_mod(nonresidue, (prime - 1) / 2, prime, work) == prime - 1 {
                break;
            }
            nonresidue += 1;
        }
        let mut c = pow_mod(nonresidue, odd_part, prime, work);
        let mut x = pow_mod(value, odd_part.div_ceil(2), prime, work);
        let mut t = pow_mod(value, odd_part, prime, work);
        let mut m = powers_of_two;
        while t != 1 {
            let mut power = t;
            let mut i = 0;
            while power != 1 && i < m {
                power = mul_mod(power, power, prime, work);
                i += 1;
            }
            if i == 0 || i >= m {
                return Err("Tonelli--Shanks order descent failed".into());
            }
            let b = pow_mod(c, 1_u64 << (m - i - 1), prime, work);
            x = mul_mod(x, b, prime, work);
            let b_squared = mul_mod(b, b, prime, work);
            t = mul_mod(t, b_squared, prime, work);
            c = b_squared;
            m = i;
        }
        x
    };
    if mul_mod(root, root, prime, work) != value {
        return Err("Tonelli--Shanks root certificate failed".into());
    }
    Ok(Some(root.min(prime - root)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    #[test]
    fn tonelli_shanks_matches_exhaustive_square_sets() {
        for prime in [3, 5, 7, 13, 17, 31, 41, 73, 101, 127, 257, 509] {
            let squares: BTreeSet<_> = (0..prime).map(|y| y * y % prime).collect();
            for value in 0..prime {
                let mut work = ArithmeticStats::default();
                let actual = sqrt_mod(value, prime, &mut work).unwrap();
                assert_eq!(actual.is_some(), squares.contains(&value));
                if let Some(root) = actual {
                    assert_eq!(root * root % prime, value);
                    assert!(root <= prime - root);
                }
                assert_eq!(work.square_root_calls, 1);
            }
        }
    }

    #[test]
    fn direct_base_matches_selected_subgroup_without_using_its_logs() {
        let curve = fixture();
        for height in [1, 2, 3] {
            let mut work = ArithmeticStats::default();
            let base = build(&curve, 6, 9, height, &mut work).unwrap();
            let membership = RationalHeight::new(101, height).unwrap();
            let mut expected = BTreeSet::new();
            for scalar in 1..curve.order() {
                let point = curve.mul(scalar, curve.generator());
                let Point::Affine { x, .. } = point else {
                    unreachable!()
                };
                if membership
                    .reconstruct(x, &mut ArithmeticStats::default())
                    .unwrap()
                    .is_some()
                {
                    expected.insert(point);
                }
            }
            let actual: BTreeSet<_> = base.points.iter().map(|entry| entry.point).collect();
            assert_eq!(actual, expected);
            assert_eq!(base.points.len(), 2 * base.abscissas.len());
            for pair in base.points.chunks_exact(2) {
                assert_eq!(pair[0].sign, 1);
                assert_eq!(pair[1].sign, -1);
                assert_eq!(pair[0].column, pair[1].column);
                assert_eq!(curve.add(pair[0].point, pair[1].point), Point::Infinity);
                let Point::Affine { x, y } = pair[0].point else {
                    unreachable!()
                };
                assert_eq!(base.abscissas[pair[0].column], x);
                assert!(y < 101 - y);
            }
            assert_eq!(work.square_root_calls, base.raw_residue_count as u64);
            assert!(work.modular_multiplications > 0);
            assert!(base.abscissas.windows(2).all(|pair| pair[0] < pair[1]));
        }
    }

    #[test]
    fn subgroup_filter_keeps_a_single_order_two_orientation() {
        let curve = Curve::new(5, 0, 1, 2, Point::Affine { x: 4, y: 0 }).unwrap();
        let base = build(&curve, 0, 1, 1, &mut ArithmeticStats::default()).unwrap();
        assert_eq!(base.raw_residue_count, 3);
        assert_eq!(base.abscissas, vec![4]);
        assert_eq!(
            base.points,
            vec![BasePoint {
                point: Point::Affine { x: 4, y: 0 },
                column: 0,
                sign: 1
            }]
        );
    }

    #[test]
    fn rejects_mismatched_curve_coefficients_and_invalid_bounds() {
        let curve = fixture();
        assert!(build(&curve, 6, 10, 2, &mut ArithmeticStats::default()).is_err());
        assert!(build(&curve, 6, 9, 8, &mut ArithmeticStats::default()).is_err());
    }
}
