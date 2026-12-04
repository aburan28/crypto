//! Exact, budgeted isolation of bounded integer roots by Sturm bisection.
//!
//! Integer bins use half-integer boundaries. Variations ignore zero entries,
//! so V(a)-V(b) counts distinct squarefree roots in (a,b], including when a
//! boundary is itself a noninteger root. Each remaining singleton bin is
//! checked against the original integer polynomial.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

pub const MAX_DEGREE: usize = 16;
pub const MAX_STEPS: u64 = 100_000;

#[derive(Clone, Debug, Default)]
pub struct RootWork {
    /// Charged sequence divisions, polynomial evaluations, and visited nodes.
    pub steps: u64,
    pub rational_divisions: u64,
    pub rational_multiplications: u64,
    pub rational_additions: u64,
    pub polynomial_divisions: u64,
    pub polynomial_evaluations: u64,
    /// Completed evaluations of the entire Sturm sign-variation function.
    pub variation_evaluations: u64,
    pub nodes: u64,
    pub bisections: u64,
    pub candidates: u64,
    /// Largest observed stored coefficient, rational numerator/denominator,
    /// or Horner intermediate. Hidden bigint-library temporaries are excluded.
    pub peak_integer_bits: u64,
}

#[derive(Clone, Debug)]
pub struct RootReport {
    pub roots: Vec<i64>,
    /// False means unprocessed construction/search work remains at the cap.
    pub complete: bool,
    pub work: RootWork,
}

enum Stop {
    Budget,
    Invalid(&'static str),
}

type WorkResult<T> = Result<T, Stop>;
type Polynomial = Vec<BigRational>;

struct Context {
    max_steps: u64,
    work: RootWork,
}

impl Context {
    fn charge(&mut self) -> WorkResult<()> {
        if self.work.steps >= self.max_steps {
            return Err(Stop::Budget);
        }
        self.work.steps += 1;
        Ok(())
    }

    fn observe_integer(&mut self, value: &BigInt) {
        self.work.peak_integer_bits = self.work.peak_integer_bits.max(value.bits());
    }

    fn observe(&mut self, value: &BigRational) {
        self.observe_integer(value.numer());
        self.observe_integer(value.denom());
    }

    fn divide(&mut self, left: &BigRational, right: &BigRational) -> WorkResult<BigRational> {
        if right.is_zero() {
            return Err(Stop::Invalid("Sturm arithmetic attempted division by zero"));
        }
        self.charge()?;
        self.work.rational_divisions += 1;
        let result = left / right;
        self.observe(&result);
        Ok(result)
    }

    fn multiply(&mut self, left: &BigRational, right: &BigRational) -> BigRational {
        self.work.rational_multiplications += 1;
        let result = left * right;
        self.observe(&result);
        result
    }

    fn subtract(&mut self, left: &BigRational, right: &BigRational) -> BigRational {
        self.work.rational_additions += 1;
        let result = left - right;
        self.observe(&result);
        result
    }
}

fn trim(polynomial: &mut Polynomial) {
    while polynomial.last().is_some_and(Zero::is_zero) {
        polynomial.pop();
    }
}

fn derivative(polynomial: &[BigRational], context: &mut Context) -> Polynomial {
    polynomial
        .iter()
        .enumerate()
        .skip(1)
        .map(|(degree, coefficient)| {
            context.multiply(
                coefficient,
                &BigRational::from_integer(BigInt::from(degree)),
            )
        })
        .collect()
}

/// Normalize gcd polynomials to monic, or Sturm polynomials by a positive
/// factor only. Multiplication by a negative scalar can change variations.
fn normalize(
    polynomial: &mut Polynomial,
    preserve_sign: bool,
    context: &mut Context,
) -> WorkResult<()> {
    trim(polynomial);
    let Some(leading) = polynomial.last() else {
        return Ok(());
    };
    let divisor = if preserve_sign {
        leading.abs()
    } else {
        leading.clone()
    };
    if divisor.is_one() {
        return Ok(());
    }
    for coefficient in polynomial.iter_mut().filter(|value| !value.is_zero()) {
        *coefficient = context.divide(coefficient, &divisor)?;
    }
    Ok(())
}

fn divide_polynomials(
    dividend: &[BigRational],
    divisor: &[BigRational],
    context: &mut Context,
) -> WorkResult<(Polynomial, Polynomial)> {
    if divisor.is_empty() || divisor.last().is_some_and(Zero::is_zero) {
        return Err(Stop::Invalid(
            "Sturm polynomial divisor is zero or untrimmed",
        ));
    }
    context.work.polynomial_divisions += 1;
    let mut remainder = dividend.to_vec();
    trim(&mut remainder);
    if remainder.len() < divisor.len() {
        return Ok((Vec::new(), remainder));
    }
    let mut quotient = vec![BigRational::zero(); remainder.len() - divisor.len() + 1];
    while !remainder.is_empty() && remainder.len() >= divisor.len() {
        let shift = remainder.len() - divisor.len();
        let factor = context.divide(
            remainder.last().expect("nonempty remainder"),
            divisor.last().expect("nonempty divisor"),
        )?;
        quotient[shift] = factor.clone();
        for (degree, coefficient) in divisor.iter().enumerate() {
            let product = context.multiply(&factor, coefficient);
            remainder[shift + degree] = context.subtract(&remainder[shift + degree], &product);
        }
        trim(&mut remainder);
    }
    trim(&mut quotient);
    Ok((quotient, remainder))
}

fn squarefree(polynomial: &[BigRational], context: &mut Context) -> WorkResult<Polynomial> {
    let mut f = polynomial.to_vec();
    normalize(&mut f, false, context)?;
    if f.len() <= 2 {
        return Ok(f);
    }
    let mut previous = f.clone();
    let mut current = derivative(&f, context);
    while current.len() > 1 {
        let (_, mut remainder) = divide_polynomials(&previous, &current, context)?;
        normalize(&mut remainder, false, context)?;
        previous = current;
        current = remainder;
    }
    let mut gcd = if current.is_empty() {
        previous
    } else {
        vec![BigRational::one()]
    };
    normalize(&mut gcd, false, context)?;
    if gcd.len() == 1 {
        return Ok(f);
    }
    let (mut result, remainder) = divide_polynomials(&f, &gcd, context)?;
    if !remainder.is_empty() {
        return Err(Stop::Invalid(
            "Sturm squarefree gcd did not divide the input",
        ));
    }
    normalize(&mut result, false, context)?;
    Ok(result)
}

fn sturm_sequence(
    polynomial: &[BigRational],
    context: &mut Context,
) -> WorkResult<Vec<Polynomial>> {
    let f = squarefree(polynomial, context)?;
    if f.len() < 2 {
        return Err(Stop::Invalid("Sturm sequence expects a nonconstant input"));
    }
    let mut first_derivative = derivative(&f, context);
    normalize(&mut first_derivative, true, context)?;
    let mut sequence = vec![f, first_derivative];
    while sequence.last().expect("two initial polynomials").len() > 1 {
        let length = sequence.len();
        let (_, mut remainder) =
            divide_polynomials(&sequence[length - 2], &sequence[length - 1], context)?;
        if remainder.is_empty() {
            return Err(Stop::Invalid(
                "Sturm squarefree sequence has a nonconstant gcd",
            ));
        }
        for coefficient in &mut remainder {
            *coefficient = -coefficient.clone();
        }
        normalize(&mut remainder, true, context)?;
        sequence.push(remainder);
    }
    Ok(sequence)
}

fn evaluate(
    polynomial: &[BigRational],
    value: &BigRational,
    context: &mut Context,
) -> WorkResult<BigRational> {
    context.charge()?;
    context.work.polynomial_evaluations += 1;
    let mut result = BigRational::zero();
    for coefficient in polynomial.iter().rev() {
        let product = context.multiply(&result, value);
        context.work.rational_additions += 1;
        result = product + coefficient;
        context.observe(&result);
    }
    Ok(result)
}

fn variations(
    sequence: &[Polynomial],
    half_numerator: i64,
    context: &mut Context,
) -> WorkResult<usize> {
    let value = BigRational::new(BigInt::from(half_numerator), BigInt::from(2_u8));
    let mut previous = 0_i8;
    let mut variations = 0;
    for polynomial in sequence {
        let evaluation = evaluate(polynomial, &value, context)?;
        let sign = if evaluation.is_positive() {
            1
        } else if evaluation.is_negative() {
            -1
        } else {
            0
        };
        if sign != 0 {
            if previous != 0 && sign != previous {
                variations += 1;
            }
            previous = sign;
        }
    }
    context.work.variation_evaluations += 1;
    Ok(variations)
}

fn evaluate_candidate(
    polynomial: &[BigInt],
    value: i64,
    context: &mut Context,
) -> WorkResult<bool> {
    context.charge()?;
    context.work.polynomial_evaluations += 1;
    context.work.candidates += 1;
    let value = BigInt::from(value);
    let mut result = BigInt::zero();
    for coefficient in polynomial.iter().rev() {
        result *= &value;
        context.observe_integer(&result);
        result += coefficient;
        context.observe_integer(&result);
    }
    Ok(result.is_zero())
}

#[derive(Clone, Copy)]
struct Node {
    lower: i64,
    upper: i64,
    left_variations: usize,
    right_variations: usize,
}

/// Return all integer roots in [-bound,bound], or an explicitly partial report.
///
/// The zero polynomial is rejected rather than represented as a finite root
/// set. Repeated roots are returned once. No integer interval scan is used:
/// real-root counts prune every root-free node before further bisection.
/// Budget units are sequence coefficient divisions, polynomial evaluations,
/// and visited nodes; each has degree at most 16. Rational multiplication and
/// addition counters are separate, and this is not a total bit-cost certificate.
pub fn isolate_integer_roots(
    coefficients: &[BigInt],
    bound: u64,
    max_steps: u64,
) -> Result<RootReport, String> {
    if bound > u64::from(u32::MAX) {
        return Err("integer root bound must fit in u32".into());
    }
    if max_steps > MAX_STEPS {
        return Err("integer root work budget exceeds 100000".into());
    }
    let Some(last_nonzero) = coefficients
        .iter()
        .rposition(|coefficient| !coefficient.is_zero())
    else {
        return Err("zero polynomial does not define a finite root set".into());
    };
    if last_nonzero > MAX_DEGREE {
        return Err("integer root polynomial degree exceeds 16".into());
    }
    let input = &coefficients[..=last_nonzero];
    let mut context = Context {
        max_steps,
        work: RootWork::default(),
    };
    for coefficient in input {
        context.observe_integer(coefficient);
    }
    if last_nonzero == 0 {
        return Ok(RootReport {
            roots: Vec::new(),
            complete: true,
            work: context.work,
        });
    }
    let mut roots = Vec::new();
    let outcome = (|| -> WorkResult<()> {
        if max_steps == 0 {
            return Err(Stop::Budget);
        }
        let polynomial: Vec<_> = input
            .iter()
            .cloned()
            .map(BigRational::from_integer)
            .collect();
        let sequence = sturm_sequence(&polynomial, &mut context)?;
        let bound = bound as i64;
        // The u32 bound makes all doubled endpoints and interval widths fit i64.
        let left_variations = variations(&sequence, -2 * bound - 1, &mut context)?;
        let right_variations = variations(&sequence, 2 * bound + 1, &mut context)?;
        if left_variations < right_variations {
            return Err(Stop::Invalid(
                "Sturm variations increased across the root interval",
            ));
        }
        let mut stack = Vec::new();
        if left_variations > right_variations {
            stack.push(Node {
                lower: -bound,
                upper: bound,
                left_variations,
                right_variations,
            });
        }
        while let Some(node) = stack.last().copied() {
            context.charge()?;
            context.work.nodes += 1;
            stack.pop();
            if node.lower == node.upper {
                if evaluate_candidate(input, node.lower, &mut context)? {
                    roots.push(node.lower);
                }
                continue;
            }
            let middle = node.lower + (node.upper - node.lower) / 2;
            let middle_variations = variations(&sequence, 2 * middle + 1, &mut context)?;
            if node.left_variations < middle_variations || middle_variations < node.right_variations
            {
                return Err(Stop::Invalid(
                    "Sturm variations increased inside a root interval",
                ));
            }
            context.work.bisections += 1;
            // Right is pushed first so completed roots are visited from left to right.
            if middle_variations > node.right_variations {
                stack.push(Node {
                    lower: middle + 1,
                    upper: node.upper,
                    left_variations: middle_variations,
                    right_variations: node.right_variations,
                });
            }
            if node.left_variations > middle_variations {
                stack.push(Node {
                    lower: node.lower,
                    upper: middle,
                    left_variations: node.left_variations,
                    right_variations: middle_variations,
                });
            }
        }
        Ok(())
    })();
    roots.sort_unstable();
    roots.dedup();
    match outcome {
        Ok(()) | Err(Stop::Budget) => Ok(RootReport {
            roots,
            complete: outcome.is_ok(),
            work: context.work,
        }),
        Err(Stop::Invalid(error)) => Err(error.into()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn multiply(left: &[BigInt], right: &[BigInt]) -> Vec<BigInt> {
        let mut result = vec![BigInt::zero(); left.len() + right.len() - 1];
        for (i, a) in left.iter().enumerate() {
            for (j, b) in right.iter().enumerate() {
                result[i + j] += a * b;
            }
        }
        result
    }

    fn integers(values: &[i64]) -> Vec<BigInt> {
        values.iter().copied().map(BigInt::from).collect()
    }

    fn direct_zero(polynomial: &[BigInt], value: i64) -> bool {
        polynomial
            .iter()
            .rev()
            .fold(BigInt::zero(), |sum, coefficient| sum * value + coefficient)
            .is_zero()
    }

    #[test]
    fn large_interval_is_bisected_and_repeated_integer_roots_are_unique() {
        let bound = 1_000_000_000_i64;
        let mut polynomial = integers(&[1]);
        for root in [-bound, 0, 17, bound, bound] {
            polynomial = multiply(&polynomial, &integers(&[-root, 1]));
        }
        polynomial = multiply(&polynomial, &integers(&[-1, 2]));
        let report = isolate_integer_roots(&polynomial, bound as u64, MAX_STEPS).unwrap();
        assert!(report.complete);
        assert_eq!(report.roots, [-bound, 0, 17, bound]);
        assert!(report.work.nodes < 400, "{:?}", report.work);
        assert!(report.work.steps < 10_000, "{:?}", report.work);
        assert!(report.work.peak_integer_bits > 64);

        let partial =
            isolate_integer_roots(&polynomial, bound as u64, report.work.steps - 1).unwrap();
        assert!(!partial.complete);
        assert!(!partial.roots.is_empty());
        assert!(partial.roots.len() < report.roots.len());
        assert!(partial
            .roots
            .iter()
            .all(|&root| direct_zero(&polynomial, root)));
    }

    #[test]
    fn half_integer_split_roots_do_not_hide_integer_endpoints() {
        // x(x-1)(2x-1)^2, including a repeated root exactly at +1/2.
        let polynomial = integers(&[0, -1, 5, -8, 4]);
        let positive = isolate_integer_roots(&polynomial, 1, MAX_STEPS).unwrap();
        assert!(positive.complete);
        assert_eq!(positive.roots, [0, 1]);
        let mirrored: Vec<_> = polynomial
            .iter()
            .enumerate()
            .map(|(degree, value)| {
                if degree % 2 == 0 {
                    value.clone()
                } else {
                    -value
                }
            })
            .collect();
        let negative = isolate_integer_roots(&mirrored, 1, MAX_STEPS).unwrap();
        assert!(negative.complete);
        assert_eq!(negative.roots, [-1, 0]);
        let only_half = isolate_integer_roots(&integers(&[-1, 0, 4]), 1, MAX_STEPS).unwrap();
        assert!(only_half.complete);
        assert!(only_half.roots.is_empty());
    }

    #[test]
    fn small_exact_oracle_covers_signs_multiplicities_and_boundaries() {
        let mut polynomials = vec![
            integers(&[1, 0, 1]),
            integers(&[-2, 0, 1]),
            integers(&[0, -2, 0, 1]),
        ];
        for root in -3..=3 {
            for multiplicity in 1..=3 {
                let mut polynomial = integers(&[-1]);
                for _ in 0..multiplicity {
                    polynomial = multiply(&polynomial, &integers(&[-root, 1]));
                }
                polynomial = multiply(&polynomial, &integers(&[1, 2]));
                polynomials.push(polynomial);
            }
        }
        for polynomial in polynomials {
            for bound in 0..=5 {
                let report = isolate_integer_roots(&polynomial, bound, MAX_STEPS).unwrap();
                let expected: Vec<_> = (-(bound as i64)..=bound as i64)
                    .filter(|&value| direct_zero(&polynomial, value))
                    .collect();
                assert!(report.complete);
                assert_eq!(report.roots, expected);
            }
        }
    }

    #[test]
    fn constants_zero_input_and_resource_limits_are_explicit() {
        let constant = isolate_integer_roots(&integers(&[-7, 0, 0]), u32::MAX.into(), 0).unwrap();
        assert!(constant.complete);
        assert!(constant.roots.is_empty());
        assert_eq!(constant.work.steps, 0);
        assert!(isolate_integer_roots(&[], 1, 10).is_err());
        assert!(isolate_integer_roots(&integers(&[0, 0]), 1, 10).is_err());
        let partial = isolate_integer_roots(&integers(&[0, 1]), 10, 0).unwrap();
        assert!(!partial.complete);
        assert!(partial.roots.is_empty());
        let mut large_degree = vec![BigInt::zero(); MAX_DEGREE + 2];
        *large_degree.last_mut().unwrap() = BigInt::one();
        assert!(isolate_integer_roots(&large_degree, 1, 10).is_err());
        assert!(isolate_integer_roots(&integers(&[0, 1]), u64::from(u32::MAX) + 1, 10).is_err());
        assert!(isolate_integer_roots(&integers(&[0, 1]), 1, MAX_STEPS + 1).is_err());
    }
}
