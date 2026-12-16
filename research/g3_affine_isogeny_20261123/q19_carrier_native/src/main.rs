//! Native certificate for the descended q=19 cubic-carrier plane quartic.
//!
//! The program uses no external crates.  It verifies the final F_19 equation,
//! rather than rerunning the much larger theta/bitangent reconstruction:
//!
//! * projective smoothness by Buchberger unit-ideal checks for the three
//!   partial derivatives on each standard affine chart;
//! * point counts over F_19, F_(19^2), and F_(19^3), using polynomial gcds
//!   with Y^(q^d)-Y for each vertical line;
//! * the genus-three L-polynomial, Jacobian order, and odd-subgroup gates.

use std::collections::{BTreeMap, VecDeque};

const PRIME: u16 = 19;

#[derive(Clone, Copy, Debug)]
struct Term {
    coefficient: u16,
    exponents: [u8; 3],
}

const QUARTIC: [Term; 15] = [
    Term {
        coefficient: 1,
        exponents: [4, 0, 0],
    },
    Term {
        coefficient: 14,
        exponents: [3, 1, 0],
    },
    Term {
        coefficient: 13,
        exponents: [3, 0, 1],
    },
    Term {
        coefficient: 7,
        exponents: [2, 2, 0],
    },
    Term {
        coefficient: 4,
        exponents: [2, 1, 1],
    },
    Term {
        coefficient: 9,
        exponents: [2, 0, 2],
    },
    Term {
        coefficient: 7,
        exponents: [1, 3, 0],
    },
    Term {
        coefficient: 16,
        exponents: [1, 2, 1],
    },
    Term {
        coefficient: 17,
        exponents: [1, 1, 2],
    },
    Term {
        coefficient: 16,
        exponents: [1, 0, 3],
    },
    Term {
        coefficient: 13,
        exponents: [0, 4, 0],
    },
    Term {
        coefficient: 4,
        exponents: [0, 3, 1],
    },
    Term {
        coefficient: 6,
        exponents: [0, 2, 2],
    },
    Term {
        coefficient: 16,
        exponents: [0, 1, 3],
    },
    Term {
        coefficient: 12,
        exponents: [0, 0, 4],
    },
];

#[derive(Clone, Debug)]
struct Field {
    degree: usize,
    size: u16,
    /// Low-to-high coefficients of x^degree modulo the defining polynomial.
    modulus: Vec<u16>,
    exp: Vec<u16>,
    log: Vec<i32>,
}

impl Field {
    fn new(degree: usize) -> Self {
        let modulus = match degree {
            1 => vec![0],
            // x^2 + 1 and x^3 + x^2 + 1 are irreducible over F_19.
            2 => vec![1, 0],
            3 => vec![1, 0, 1],
            _ => panic!("unsupported extension degree"),
        };
        let size = PRIME.pow(degree as u32);
        let order = size - 1;
        let prime_factors = distinct_prime_factors(order);
        let mut field = Self {
            degree,
            size,
            modulus,
            exp: Vec::new(),
            log: vec![-1; size as usize],
        };
        let generator = (2..size)
            .find(|&candidate| {
                prime_factors
                    .iter()
                    .all(|&factor| field.raw_pow(candidate, (order / factor) as u32) != 1)
            })
            .expect("finite-field generator");
        let mut value = 1;
        for exponent in 0..order {
            field.exp.push(value);
            field.log[value as usize] = exponent as i32;
            value = field.raw_mul(value, generator);
        }
        assert_eq!(value, 1);
        assert!(field.log[1..].iter().all(|&entry| entry >= 0));
        field
    }

    fn add(&self, mut left: u16, mut right: u16) -> u16 {
        let mut output = 0;
        let mut place = 1;
        for _ in 0..self.degree {
            output += place * ((left % PRIME + right % PRIME) % PRIME);
            left /= PRIME;
            right /= PRIME;
            place *= PRIME;
        }
        output
    }

    fn neg(&self, mut value: u16) -> u16 {
        let mut output = 0;
        let mut place = 1;
        for _ in 0..self.degree {
            let digit = value % PRIME;
            output += place * ((PRIME - digit) % PRIME);
            value /= PRIME;
            place *= PRIME;
        }
        output
    }

    fn sub(&self, left: u16, right: u16) -> u16 {
        self.add(left, self.neg(right))
    }

    fn raw_mul(&self, mut left: u16, mut right: u16) -> u16 {
        let mut output = 0;
        for _ in 0..self.degree {
            let coefficient = right % PRIME;
            right /= PRIME;
            if coefficient != 0 {
                let mut value = left;
                let mut scaled = 0;
                let mut place = 1;
                for _ in 0..self.degree {
                    scaled += place * ((value % PRIME) * coefficient % PRIME);
                    value /= PRIME;
                    place *= PRIME;
                }
                output = self.add(output, scaled);
            }
            let lead = left / (self.size / PRIME);
            left = ((PRIME as u32 * left as u32) % self.size as u32) as u16;
            if lead != 0 {
                let mut reduction = 0;
                let mut place = 1;
                for &coefficient in &self.modulus {
                    reduction += place * ((PRIME - (lead * coefficient) % PRIME) % PRIME);
                    place *= PRIME;
                }
                left = self.add(left, reduction);
            }
        }
        output
    }

    fn raw_pow(&self, mut value: u16, mut exponent: u32) -> u16 {
        let mut output = 1;
        while exponent != 0 {
            if exponent & 1 == 1 {
                output = self.raw_mul(output, value);
            }
            value = self.raw_mul(value, value);
            exponent >>= 1;
        }
        output
    }

    fn mul(&self, left: u16, right: u16) -> u16 {
        if left == 0 || right == 0 {
            return 0;
        }
        let order = (self.size - 1) as i32;
        let exponent = (self.log[left as usize] + self.log[right as usize]) % order;
        self.exp[exponent as usize]
    }

    fn pow(&self, value: u16, mut exponent: u32) -> u16 {
        if exponent == 0 {
            return 1;
        }
        if value == 0 {
            return 0;
        }
        let mut output = 1;
        let mut base = value;
        while exponent != 0 {
            if exponent & 1 == 1 {
                output = self.mul(output, base);
            }
            base = self.mul(base, base);
            exponent >>= 1;
        }
        output
    }

    fn inverse(&self, value: u16) -> u16 {
        assert_ne!(value, 0);
        self.pow(value, (self.size - 2) as u32)
    }
}

fn distinct_prime_factors(mut value: u16) -> Vec<u16> {
    let mut factors = Vec::new();
    let mut candidate = 2;
    while candidate * candidate <= value {
        if value.is_multiple_of(candidate) {
            factors.push(candidate);
            while value.is_multiple_of(candidate) {
                value /= candidate;
            }
        }
        candidate += 1;
    }
    if value > 1 {
        factors.push(value);
    }
    factors
}

type UniPoly = Vec<u16>;

fn trim(polynomial: &mut UniPoly) {
    while polynomial.last() == Some(&0) {
        polynomial.pop();
    }
}

fn poly_sub(field: &Field, left: &[u16], right: &[u16]) -> UniPoly {
    let mut output = vec![0; left.len().max(right.len())];
    for (index, slot) in output.iter_mut().enumerate() {
        *slot = field.sub(
            left.get(index).copied().unwrap_or(0),
            right.get(index).copied().unwrap_or(0),
        );
    }
    trim(&mut output);
    output
}

fn poly_mul(field: &Field, left: &[u16], right: &[u16]) -> UniPoly {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut output = vec![0; left.len() + right.len() - 1];
    for (i, &a) in left.iter().enumerate() {
        for (j, &b) in right.iter().enumerate() {
            output[i + j] = field.add(output[i + j], field.mul(a, b));
        }
    }
    trim(&mut output);
    output
}

fn poly_divrem(field: &Field, numerator: &[u16], denominator: &[u16]) -> (UniPoly, UniPoly) {
    assert!(!denominator.is_empty());
    let mut remainder = numerator.to_vec();
    trim(&mut remainder);
    let denominator_degree = denominator.len() - 1;
    let denominator_lead_inverse = field.inverse(*denominator.last().unwrap());
    let quotient_length = remainder
        .len()
        .checked_sub(denominator.len())
        .map_or(0, |difference| difference + 1);
    let mut quotient = vec![0; quotient_length];
    while !remainder.is_empty() && remainder.len() >= denominator.len() {
        let degree = remainder.len() - 1 - denominator_degree;
        let scale = field.mul(*remainder.last().unwrap(), denominator_lead_inverse);
        quotient[degree] = scale;
        for (index, &coefficient) in denominator.iter().enumerate() {
            remainder[index + degree] =
                field.sub(remainder[index + degree], field.mul(scale, coefficient));
        }
        trim(&mut remainder);
    }
    trim(&mut quotient);
    (quotient, remainder)
}

fn poly_mod(field: &Field, numerator: &[u16], modulus: &[u16]) -> UniPoly {
    poly_divrem(field, numerator, modulus).1
}

fn poly_pow_mod(field: &Field, base: &[u16], mut exponent: u32, modulus: &[u16]) -> UniPoly {
    let mut output = vec![1];
    let mut power = poly_mod(field, base, modulus);
    while exponent != 0 {
        if exponent & 1 == 1 {
            output = poly_mod(field, &poly_mul(field, &output, &power), modulus);
        }
        power = poly_mod(field, &poly_mul(field, &power, &power), modulus);
        exponent >>= 1;
    }
    output
}

fn poly_monic(field: &Field, mut polynomial: UniPoly) -> UniPoly {
    trim(&mut polynomial);
    if let Some(&lead) = polynomial.last() {
        let inverse = field.inverse(lead);
        for coefficient in &mut polynomial {
            *coefficient = field.mul(*coefficient, inverse);
        }
    }
    polynomial
}

fn poly_gcd(field: &Field, mut left: UniPoly, mut right: UniPoly) -> UniPoly {
    trim(&mut left);
    trim(&mut right);
    while !right.is_empty() {
        let remainder = poly_divrem(field, &left, &right).1;
        left = right;
        right = remainder;
    }
    poly_monic(field, left)
}

fn root_count(field: &Field, polynomial: &[u16]) -> u64 {
    let mut polynomial = polynomial.to_vec();
    trim(&mut polynomial);
    if polynomial.is_empty() {
        return field.size as u64;
    }
    if polynomial.len() == 1 {
        return 0;
    }
    let y = vec![0, 1];
    let y_to_q = poly_pow_mod(field, &y, field.size as u32, &polynomial);
    let vanishing = poly_sub(field, &y_to_q, &y);
    let gcd = poly_gcd(field, polynomial, vanishing);
    gcd.len().saturating_sub(1) as u64
}

fn quartic_value(field: &Field, coordinates: [u16; 3]) -> u16 {
    let mut output = 0;
    for term in QUARTIC {
        let mut value = term.coefficient;
        for (&coordinate, &exponent) in coordinates.iter().zip(term.exponents.iter()) {
            value = field.mul(value, field.pow(coordinate, exponent as u32));
        }
        output = field.add(output, value);
    }
    output
}

fn quartic_point_count(extension_degree: usize) -> u64 {
    let field = Field::new(extension_degree);
    let mut count = 0;

    // Affine chart Z=1, counted a vertical line at a time.
    for x in 0..field.size {
        let mut in_y = vec![0; 5];
        for term in QUARTIC {
            in_y[term.exponents[1] as usize] = field.add(
                in_y[term.exponents[1] as usize],
                field.mul(term.coefficient, field.pow(x, term.exponents[0] as u32)),
            );
        }
        count += root_count(&field, &in_y);
    }

    // Points at infinity: [x:1:0] and the remaining point [1:0:0].
    for x in 0..field.size {
        if quartic_value(&field, [x, 1, 0]) == 0 {
            count += 1;
        }
    }
    if quartic_value(&field, [1, 0, 0]) == 0 {
        count += 1;
    }
    count
}

type Monomial = (u8, u8);

#[derive(Clone, Debug, Eq, PartialEq)]
struct BiPoly(BTreeMap<Monomial, u8>);

impl BiPoly {
    fn new() -> Self {
        Self(BTreeMap::new())
    }

    fn add_term(&mut self, monomial: Monomial, coefficient: i32) {
        let coefficient = coefficient.rem_euclid(PRIME as i32) as u8;
        if coefficient == 0 {
            return;
        }
        let old = self.0.get(&monomial).copied().unwrap_or(0);
        let new = ((old as u16 + coefficient as u16) % PRIME) as u8;
        if new == 0 {
            self.0.remove(&monomial);
        } else {
            self.0.insert(monomial, new);
        }
    }

    fn lead(&self) -> Option<(Monomial, u8)> {
        self.0
            .iter()
            .next_back()
            .map(|(&monomial, &coefficient)| (monomial, coefficient))
    }

    fn monic(mut self) -> Self {
        if let Some((_, lead)) = self.lead() {
            let inverse = prime_inverse(lead);
            for coefficient in self.0.values_mut() {
                *coefficient = ((*coefficient as u16 * inverse as u16) % PRIME) as u8;
            }
        }
        self
    }

    fn scaled_monomial(&self, monomial: Monomial, scale: u8) -> Self {
        let mut output = Self::new();
        for (&(a, b), &coefficient) in &self.0 {
            output.add_term(
                (a + monomial.0, b + monomial.1),
                coefficient as i32 * scale as i32,
            );
        }
        output
    }

    fn subtract_assign(&mut self, other: &Self) {
        for (&monomial, &coefficient) in &other.0 {
            self.add_term(monomial, -(coefficient as i32));
        }
    }

    fn is_constant_nonzero(&self) -> bool {
        self.0.len() == 1 && self.0.contains_key(&(0, 0))
    }
}

fn prime_inverse(value: u8) -> u8 {
    assert_ne!(value, 0);
    (1..PRIME as u8)
        .find(|candidate| (*candidate as u16 * value as u16) % PRIME == 1)
        .unwrap()
}

fn monomial_divides(divisor: Monomial, dividend: Monomial) -> bool {
    divisor.0 <= dividend.0 && divisor.1 <= dividend.1
}

fn monomial_quotient(dividend: Monomial, divisor: Monomial) -> Monomial {
    assert!(monomial_divides(divisor, dividend));
    (dividend.0 - divisor.0, dividend.1 - divisor.1)
}

fn normal_form(mut polynomial: BiPoly, basis: &[BiPoly]) -> BiPoly {
    let mut remainder = BiPoly::new();
    while let Some((lead_monomial, lead_coefficient)) = polynomial.lead() {
        if let Some(divisor) = basis.iter().find(|candidate| {
            let (candidate_lead, _) = candidate.lead().unwrap();
            monomial_divides(candidate_lead, lead_monomial)
        }) {
            let (divisor_lead, divisor_coefficient) = divisor.lead().unwrap();
            let scale = ((lead_coefficient as u16 * prime_inverse(divisor_coefficient) as u16)
                % PRIME) as u8;
            polynomial.subtract_assign(
                &divisor.scaled_monomial(monomial_quotient(lead_monomial, divisor_lead), scale),
            );
        } else {
            polynomial.0.remove(&lead_monomial);
            remainder.add_term(lead_monomial, lead_coefficient as i32);
        }
    }
    remainder
}

fn s_polynomial(left: &BiPoly, right: &BiPoly) -> BiPoly {
    let (left_lead, left_coefficient) = left.lead().unwrap();
    let (right_lead, right_coefficient) = right.lead().unwrap();
    let lcm = (left_lead.0.max(right_lead.0), left_lead.1.max(right_lead.1));
    let mut output = left.scaled_monomial(
        monomial_quotient(lcm, left_lead),
        prime_inverse(left_coefficient),
    );
    output.subtract_assign(&right.scaled_monomial(
        monomial_quotient(lcm, right_lead),
        prime_inverse(right_coefficient),
    ));
    output
}

fn groebner_unit_ideal(generators: Vec<BiPoly>) -> (bool, usize) {
    let mut basis: Vec<_> = generators
        .into_iter()
        .filter(|polynomial| !polynomial.0.is_empty())
        .map(BiPoly::monic)
        .collect();
    if basis.iter().any(BiPoly::is_constant_nonzero) {
        return (true, basis.len());
    }
    let mut pairs = VecDeque::new();
    for right in 0..basis.len() {
        for left in 0..right {
            pairs.push_back((left, right));
        }
    }
    while let Some((left, right)) = pairs.pop_front() {
        let remainder = normal_form(s_polynomial(&basis[left], &basis[right]), &basis);
        if remainder.0.is_empty() {
            continue;
        }
        let remainder = remainder.monic();
        if remainder.is_constant_nonzero() {
            basis.push(remainder);
            return (true, basis.len());
        }
        if basis.contains(&remainder) {
            continue;
        }
        let new_index = basis.len();
        for old_index in 0..new_index {
            pairs.push_back((old_index, new_index));
        }
        basis.push(remainder);
    }
    (false, basis.len())
}

fn partial_on_chart(fixed_coordinate: usize, derivative: usize) -> BiPoly {
    let free: Vec<_> = (0..3)
        .filter(|&coordinate| coordinate != fixed_coordinate)
        .collect();
    let mut output = BiPoly::new();
    for term in QUARTIC {
        let exponent = term.exponents[derivative];
        if exponent == 0 {
            continue;
        }
        let mut exponents = term.exponents;
        exponents[derivative] -= 1;
        output.add_term(
            (exponents[free[0]], exponents[free[1]]),
            term.coefficient as i32 * exponent as i32,
        );
    }
    output
}

fn smoothness_certificate() -> [(bool, usize); 3] {
    std::array::from_fn(|fixed_coordinate| {
        groebner_unit_ideal(
            (0..3)
                .map(|derivative| partial_on_chart(fixed_coordinate, derivative))
                .collect(),
        )
    })
}

fn gcd(mut left: u64, mut right: u64) -> u64 {
    while right != 0 {
        (left, right) = (right, left % right);
    }
    left
}

fn l_polynomial(counts: [u64; 3]) -> [i64; 7] {
    let q = PRIME as i64;
    let power_sums = [
        q + 1 - counts[0] as i64,
        q.pow(2) + 1 - counts[1] as i64,
        q.pow(3) + 1 - counts[2] as i64,
    ];
    let e1 = power_sums[0];
    let e2_numerator = e1 * power_sums[0] - power_sums[1];
    assert_eq!(e2_numerator % 2, 0);
    let e2 = e2_numerator / 2;
    let e3_numerator = e2 * power_sums[0] - e1 * power_sums[1] + power_sums[2];
    assert_eq!(e3_numerator % 3, 0);
    let e3 = e3_numerator / 3;
    [1, -e1, e2, -e3, q * e2, -q.pow(2) * e1, q.pow(3)]
}

fn main() {
    let smoothness = smoothness_certificate();
    assert!(smoothness.iter().all(|&(unit_ideal, _)| unit_ideal));

    let counts = [
        quartic_point_count(1),
        quartic_point_count(2),
        quartic_point_count(3),
    ];
    assert_eq!(counts, [20, 362, 6848]);
    let l = l_polynomial(counts);
    assert_eq!(l, [1, 0, 0, -4, 0, 0, 6859]);
    let jacobian_order: i64 = l.iter().sum();
    assert_eq!(jacobian_order, 6856);
    assert_eq!(jacobian_order, 8 * 857);
    assert_eq!(gcd(857, 4), 1);
    assert_eq!(gcd(857, 8), 1);

    println!("field=F_19");
    println!("quartic_coefficients=1,14,13,7,4,9,7,16,17,16,13,4,6,16,12");
    for (chart, (unit_ideal, basis_size)) in ["X=1", "Y=1", "Z=1"].into_iter().zip(smoothness) {
        println!("smoothness_chart_{chart}: unit_ideal={unit_ideal} basis_size={basis_size}");
    }
    println!("point_counts={},{},{}", counts[0], counts[1], counts[2]);
    println!("L(T)=1-4*T^3+6859*T^6");
    println!("jacobian_order={jacobian_order}=8*857");
    println!("odd_subgroup_gcds=gcd(857,4)=1,gcd(857,8)=1");
    println!("status=ok");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extension_fields_are_complete() {
        for degree in 1..=3 {
            let field = Field::new(degree);
            assert_eq!(field.exp.len(), (field.size - 1) as usize);
            assert!(field.log[1..].iter().all(|&entry| entry >= 0));
            for value in 1..field.size {
                assert_eq!(field.mul(value, field.inverse(value)), 1);
            }
        }
    }

    #[test]
    fn gcd_root_counts_match_enumeration() {
        let field = Field::new(2);
        let polynomial = vec![3, 7, 5, 0, 1];
        let brute = (0..field.size)
            .filter(|&value| {
                let mut evaluation = 0;
                for &coefficient in polynomial.iter().rev() {
                    evaluation = field.add(field.mul(evaluation, value), coefficient);
                }
                evaluation == 0
            })
            .count() as u64;
        assert_eq!(root_count(&field, &polynomial), brute);
    }

    #[test]
    fn certified_quartic_is_smooth() {
        assert!(smoothness_certificate().iter().all(|&(unit, _)| unit));
    }

    #[test]
    fn groebner_unit_ideal_distinguishes_common_zeros() {
        let mut u = BiPoly::new();
        u.add_term((1, 0), 1);
        let mut v = BiPoly::new();
        v.add_term((0, 1), 1);
        assert!(!groebner_unit_ideal(vec![u.clone(), v]).0);

        let mut one_minus_u = BiPoly::new();
        one_minus_u.add_term((0, 0), 1);
        one_minus_u.add_term((1, 0), -1);
        assert!(groebner_unit_ideal(vec![u, one_minus_u]).0);
    }

    #[test]
    fn counts_and_order_match_fixture() {
        let counts = [
            quartic_point_count(1),
            quartic_point_count(2),
            quartic_point_count(3),
        ];
        assert_eq!(counts, [20, 362, 6848]);
        assert_eq!(l_polynomial(counts), [1, 0, 0, -4, 0, 0, 6859]);
    }
}
