//! Exact E40 root-base pair-spectrum producer. No external dependencies.
//!
//! The four deterministic cells and output columns are frozen in the parent
//! protocol. This binary does not receive target scalars or relation labels.

use std::collections::HashMap;
use std::env;

#[derive(Clone, Copy)]
struct Field {
    p: u64,
    k: u32,
}

impl Field {
    fn new(k: u32) -> Self {
        assert!([17, 19, 31, 61].contains(&k));
        Self {
            p: (1_u64 << k) - 1,
            k,
        }
    }

    fn add(self, a: u64, b: u64) -> u64 {
        let sum = a + b;
        if sum >= self.p {
            sum - self.p
        } else {
            sum
        }
    }

    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    fn mul(self, a: u64, b: u64) -> u64 {
        let mask = u128::from(self.p);
        let product = u128::from(a) * u128::from(b);
        let folded = (product & mask) + (product >> self.k);
        let folded = (folded & mask) + (folded >> self.k);
        let reduced = if folded >= mask {
            folded - mask
        } else {
            folded
        };
        reduced as u64
    }

    fn square(self, a: u64) -> u64 {
        self.mul(a, a)
    }

    fn pow(self, mut base: u64, mut exponent: u64) -> u64 {
        let mut result = 1_u64;
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base);
            }
            base = self.square(base);
            exponent >>= 1;
        }
        result
    }

    fn inv(self, value: u64) -> u64 {
        assert_ne!(value, 0);
        self.pow(value, self.p - 2)
    }

    fn curve_rhs(self, x: u64) -> u64 {
        let cube = self.mul(self.square(x), x);
        let triple = self.add(self.add(x, x), x);
        self.add(self.sub(cube, triple), 40)
    }
}

fn primitive_factors(k: u32) -> &'static [u64] {
    match k {
        17 => &[2, 3, 5, 17, 257],
        19 => &[2, 3, 7, 19, 73],
        31 => &[2, 3, 7, 11, 31, 151, 331],
        61 => &[2, 3, 5, 7, 11, 13, 31, 41, 61, 151, 331, 1321],
        _ => panic!("unsupported Mersenne exponent"),
    }
}

fn distinct_prime_factors(mut value: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    let mut divisor = 2;
    while divisor * divisor <= value {
        if value % divisor == 0 {
            factors.push(divisor);
            while value % divisor == 0 {
                value /= divisor;
            }
        }
        divisor += if divisor == 2 { 1 } else { 2 };
    }
    if value > 1 {
        factors.push(value);
    }
    factors
}

fn least_primitive_root(field: Field) -> u64 {
    assert_eq!(
        distinct_prime_factors(field.p - 1),
        primitive_factors(field.k)
    );
    for candidate in 2..field.p {
        if primitive_factors(field.k)
            .iter()
            .all(|&factor| field.pow(candidate, (field.p - 1) / factor) != 1)
        {
            return candidate;
        }
    }
    panic!("primitive root not found")
}

#[derive(Clone, Copy)]
struct Point {
    x: u64,
    y: u64,
}

fn base(field: Field, n: usize) -> (u64, Vec<u64>, Vec<u8>, Vec<Point>) {
    assert_eq!((field.p - 1) % n as u64, 0);
    let generator = least_primitive_root(field);
    let zeta = field.pow(generator, (field.p - 1) / n as u64);
    assert_eq!(field.pow(zeta, n as u64), 1);
    for factor in distinct_prime_factors(n as u64) {
        assert_ne!(field.pow(zeta, n as u64 / factor), 1);
    }
    let mut roots = Vec::with_capacity(n);
    let mut mask = Vec::with_capacity(n);
    let mut points = Vec::with_capacity(n / 2 + 16);
    let mut x = 1;
    for _ in 0..n {
        roots.push(x);
        let rhs = field.curve_rhs(x);
        let valid = rhs != 0 && field.pow(rhs, (field.p - 1) / 2) == 1;
        mask.push(u8::from(valid));
        if valid {
            // All four selected Mersenne primes are 3 modulo 4.
            let root = field.pow(rhs, (field.p + 1) / 4);
            assert_eq!(field.square(root), rhs);
            points.push(Point {
                x,
                y: root.min(field.p - root),
            });
        }
        x = field.mul(x, zeta);
    }
    assert_eq!(x, 1);
    (generator, roots, mask, points)
}

fn batch_inverse(field: Field, values: &[u64]) -> Vec<u64> {
    let mut prefix = Vec::with_capacity(values.len() + 1);
    prefix.push(1);
    for &value in values {
        assert_ne!(value, 0);
        prefix.push(field.mul(*prefix.last().expect("prefix"), value));
    }
    let mut inverse_product = field.inv(*prefix.last().expect("prefix"));
    let mut inverses = vec![0; values.len()];
    for index in (0..values.len()).rev() {
        inverses[index] = field.mul(inverse_product, prefix[index]);
        inverse_product = field.mul(inverse_product, values[index]);
    }
    assert_eq!(inverse_product, 1);
    inverses
}

fn pair_spectrum(field: Field, points: &[Point]) -> (Vec<u64>, u64, u64) {
    let b = points.len();
    let mut spectrum = Vec::with_capacity(b * (b - 1));
    let mut additions = 0_u64;
    let mut identity_checks = 0_u64;
    for i in 0..b {
        let left = points[i];
        let denominators: Vec<u64> = points[i + 1..]
            .iter()
            .map(|right| field.sub(right.x, left.x))
            .collect();
        let inverses = batch_inverse(field, &denominators);
        for (offset, &inverse) in inverses.iter().enumerate() {
            let right = points[i + 1 + offset];
            let xsum = field.add(left.x, right.x);
            let uvsum = field.mul(field.mul(left.x, right.x), xsum);
            let three_sum = field.add(field.add(xsum, xsum), xsum);
            let fixed_numerator = field.add(field.sub(uvsum, three_sum), 80);
            let ordinate_cross = field.add(field.mul(left.y, right.y), field.mul(left.y, right.y));
            let squared_gap = field.square(field.sub(left.x, right.x));
            for sign in [1_i8, -1_i8] {
                let signed_y = if sign == 1 {
                    right.y
                } else {
                    field.sub(0, right.y)
                };
                let slope = field.mul(field.sub(signed_y, left.y), inverse);
                let result_x = field.sub(field.square(slope), xsum);
                let result_y = field.sub(field.mul(slope, field.sub(left.x, result_x)), left.y);
                assert_eq!(field.square(result_y), field.curve_rhs(result_x));
                let numerator = if sign == 1 {
                    field.sub(fixed_numerator, ordinate_cross)
                } else {
                    field.add(fixed_numerator, ordinate_cross)
                };
                assert_eq!(field.mul(squared_gap, result_x), numerator);
                spectrum.push(result_x);
                additions += 1;
                identity_checks += 1;
            }
        }
    }
    spectrum.sort_unstable();
    spectrum.dedup();
    (spectrum, additions, identity_checks)
}

fn dft_support(field: Field, roots: &[u64], mask: &[u8]) -> usize {
    let n = roots.len();
    assert_eq!(mask.len(), n);
    let mut nonzero = 0;
    for frequency in 0..n {
        let step = roots[(n - frequency) % n];
        let mut power = 1;
        let mut coefficient = 0;
        for &bit in mask {
            if bit != 0 {
                coefficient = field.add(coefficient, power);
            }
            power = field.mul(power, step);
        }
        assert_eq!(power, 1);
        if coefficient != 0 {
            nonzero += 1;
        }
    }
    nonzero
}

struct OrbitSummary {
    touched: usize,
    singletons: usize,
    complete: usize,
    max_occupancy: usize,
    overlap_min: u64,
    overlap_median_twice: u64,
    overlap_max: u64,
    overlap_nonempty_shifts: usize,
    zero_in_spectrum: usize,
}

fn orbit_summary(field: Field, n: usize, roots: &[u64], spectrum: &[u64]) -> OrbitSummary {
    let root_exponents: HashMap<u64, usize> = roots
        .iter()
        .copied()
        .enumerate()
        .map(|(exponent, root)| (root, exponent))
        .collect();
    assert_eq!(root_exponents.len(), n);
    // Zero is fixed by every scaling but belongs to no multiplicative orbit.
    let zero_in_spectrum = usize::from(spectrum.contains(&0));
    let mut keyed: Vec<(u64, u64)> = spectrum
        .iter()
        .copied()
        .filter(|&x| x != 0)
        .map(|x| (field.pow(x, n as u64), x))
        .collect();
    keyed.sort_unstable();
    let mut overlaps = vec![0_u64; n];
    if zero_in_spectrum == 1 {
        for value in overlaps.iter_mut().skip(1) {
            *value += 1;
        }
    }
    let mut touched = 0;
    let mut singletons = 0;
    let mut complete = 0;
    let mut max_occupancy = 0;
    let mut start = 0;
    while start < keyed.len() {
        let key = keyed[start].0;
        let mut end = start + 1;
        while end < keyed.len() && keyed[end].0 == key {
            end += 1;
        }
        let occupancy = end - start;
        touched += 1;
        singletons += usize::from(occupancy == 1);
        complete += usize::from(occupancy == n);
        max_occupancy = max_occupancy.max(occupancy);
        assert_ne!(key, 0);
        if occupancy > 1 {
            assert!(occupancy <= n);
            let representative_inverse = field.inv(keyed[start].1);
            let exponents: Vec<usize> = keyed[start..end]
                .iter()
                .map(|(_, x)| {
                    let ratio = field.mul(*x, representative_inverse);
                    *root_exponents.get(&ratio).expect("same x^n orbit")
                })
                .collect();
            for &first in &exponents {
                for &second in &exponents {
                    if first != second {
                        overlaps[(second + n - first) % n] += 1;
                    }
                }
            }
        }
        start = end;
    }
    assert!(n >= 2);
    let overlap_nonempty_shifts = overlaps.iter().skip(1).filter(|&&value| value != 0).count();
    let mut nonidentity = overlaps[1..].to_vec();
    nonidentity.sort_unstable();
    let len = nonidentity.len();
    let median_twice = if len % 2 == 1 {
        2 * nonidentity[len / 2]
    } else {
        nonidentity[len / 2 - 1] + nonidentity[len / 2]
    };
    OrbitSummary {
        touched,
        singletons,
        complete,
        max_occupancy,
        overlap_min: nonidentity[0],
        overlap_median_twice: median_twice,
        overlap_max: nonidentity[len - 1],
        overlap_nonempty_shifts,
        zero_in_spectrum,
    }
}

fn run_cell(k: u32, n: usize) {
    let field = Field::new(k);
    let (generator, roots, mask, points) = base(field, n);
    let (spectrum, additions, identity_checks) = pair_spectrum(field, &points);
    let dft_nonzero = dft_support(field, &roots, &mask);
    let orbit = orbit_summary(field, n, &roots, &spectrum);
    let positive_mask = vec![1_u8; n];
    let positive_dft_nonzero = dft_support(field, &roots, &positive_mask);
    let positive = orbit_summary(field, n, &roots, &roots);
    assert_eq!(positive_dft_nonzero, 1);
    assert_eq!(positive.touched, 1);
    assert_eq!(positive.complete, 1);
    assert_eq!(positive.overlap_min, n as u64);
    assert_eq!(positive.overlap_max, n as u64);
    assert_eq!(additions, (points.len() * (points.len() - 1)) as u64);
    assert_eq!(identity_checks, additions);
    println!(
        "{k}\t{}\t{n}\t{generator}\t{}\t{additions}\t0\t{}\t{dft_nonzero}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{identity_checks}\t0\t{positive_dft_nonzero}\t{}\t{}\t{}\t{}",
        field.p,
        points.len(),
        spectrum.len(),
        orbit.touched,
        orbit.singletons,
        orbit.complete,
        orbit.max_occupancy,
        orbit.overlap_min,
        orbit.overlap_median_twice,
        orbit.overlap_max,
        orbit.overlap_nonempty_shifts,
        positive.complete,
        positive.overlap_min,
        positive.overlap_max,
        orbit.zero_in_spectrum,
    );
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let cells: &[(u32, usize)] = match args.as_slice() {
        [] => &[(17, 102), (19, 171), (31, 231), (61, 4950)],
        [one] if one == "--all" => &[(17, 102), (19, 171), (31, 231), (61, 4950)],
        [one] if one == "--toy" => &[(17, 102), (19, 171), (31, 231)],
        _ => panic!("usage: m61_root_spectrum_producer [--all|--toy]"),
    };
    println!("k\tp\tn\tg\tB\tpair_additions\tinfinity_outputs\tD\tdft_nonzero\tnonzero_orbit_keys\torbit_singletons\torbit_complete\torbit_max\toverlap_min\toverlap_median_twice\toverlap_max\toverlap_nonempty_shifts\tdisplacement_checks\tdisplacement_failures\tpositive_dft_nonzero\tpositive_complete_orbits\tpositive_overlap_min\tpositive_overlap_max\tzero_in_spectrum");
    for &(k, n) in cells {
        run_cell(k, n);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mersenne_product_matches_reference() {
        for k in [17, 19, 31, 61] {
            let field = Field::new(k);
            let values = [0, 1, 2, 3, 40, field.p / 2, field.p - 2, field.p - 1];
            for &a in &values {
                for &b in &values {
                    assert_eq!(
                        field.mul(a, b),
                        ((a as u128 * b as u128) % field.p as u128) as u64
                    );
                }
            }
        }
    }

    #[test]
    fn batch_inverse_matches_scalar_inverse() {
        let field = Field::new(61);
        let values = [1, 2, 3, 37, 123_456_789, field.p - 1];
        let batch = batch_inverse(field, &values);
        for (value, inverse) in values.into_iter().zip(batch) {
            assert_eq!(inverse, field.inv(value));
            assert_eq!(field.mul(value, inverse), 1);
        }
    }

    #[test]
    fn positive_root_orbit_and_fourier_control() {
        let field = Field::new(17);
        let (_generator, roots, _mask, _points) = base(field, 102);
        assert_eq!(dft_support(field, &roots, &vec![1; 102]), 1);
        let result = orbit_summary(field, 102, &roots, &roots);
        assert_eq!(result.touched, 1);
        assert_eq!(result.complete, 1);
        assert_eq!(result.overlap_min, 102);
        assert_eq!(result.overlap_max, 102);
    }
}
