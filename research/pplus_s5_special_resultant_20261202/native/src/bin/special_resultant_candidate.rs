use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::env;
use std::io::{self, BufWriter, Write};

const P: u64 = 2_147_483_647;
const CURVE_A: u64 = 2_147_483_644;
const CURVE_B: u64 = 21;
const G_X: u64 = 1_391_443_431;
const G17_X: u64 = 1_960_828_035;
const SIDE: usize = 17;
const TERM_CAP: usize = 262_144;
const DEPTHS: [usize; 3] = [2, 4, 8];

fn add(left: u64, right: u64) -> u64 {
    let value = left + right;
    if value >= P {
        value - P
    } else {
        value
    }
}

fn neg(value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        P - value
    }
}

fn sub(left: u64, right: u64) -> u64 {
    add(left, neg(right))
}

fn mul(left: u64, right: u64) -> u64 {
    ((left as u128 * right as u128) % P as u128) as u64
}

fn power(mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul(result, base);
        }
        base = mul(base, base);
        exponent >>= 1;
    }
    result
}

fn inverse(value: u64) -> u64 {
    assert_ne!(value, 0);
    power(value, P - 2)
}

#[derive(Clone, Copy, Debug, Default)]
struct Work {
    additions: u128,
    multiplications: u128,
    inversions: u128,
}

impl Work {
    fn delta(self, earlier: Self) -> Self {
        Self {
            additions: self.additions - earlier.additions,
            multiplications: self.multiplications - earlier.multiplications,
            inversions: self.inversions - earlier.inversions,
        }
    }
}

fn work_add(left: u64, right: u64, work: &mut Work) -> u64 {
    work.additions += 1;
    add(left, right)
}

fn work_sub(left: u64, right: u64, work: &mut Work) -> u64 {
    work.additions += 1;
    sub(left, right)
}

fn work_mul(left: u64, right: u64, work: &mut Work) -> u64 {
    work.multiplications += 1;
    mul(left, right)
}

fn work_inv(value: u64, work: &mut Work) -> u64 {
    work.inversions += 1;
    inverse(value)
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
struct Sparse<const N: usize> {
    terms: BTreeMap<[i16; N], u64>,
}

impl<const N: usize> Sparse<N> {
    fn zero() -> Self {
        Self::default()
    }

    fn constant(value: u64) -> Self {
        let mut result = Self::zero();
        if value != 0 {
            result.terms.insert([0; N], value);
        }
        result
    }

    fn variable(index: usize) -> Self {
        let mut exponent = [0; N];
        exponent[index] = 1;
        let mut result = Self::zero();
        result.terms.insert(exponent, 1);
        result
    }

    fn plus(&self, other: &Self, work: &mut Work) -> Result<Self, String> {
        let mut result = self.clone();
        for (&exponent, &coefficient) in &other.terms {
            let value = work_add(
                result.terms.get(&exponent).copied().unwrap_or(0),
                coefficient,
                work,
            );
            if value == 0 {
                result.terms.remove(&exponent);
            } else {
                result.terms.insert(exponent, value);
                if result.terms.len() > TERM_CAP {
                    return Err("candidate term cap exceeded".to_string());
                }
            }
        }
        Ok(result)
    }

    fn negative(&self) -> Self {
        Self {
            terms: self.terms.iter().map(|(&e, &c)| (e, neg(c))).collect(),
        }
    }

    fn minus(&self, other: &Self, work: &mut Work) -> Result<Self, String> {
        self.plus(&other.negative(), work)
    }

    fn scaled(&self, scalar: u64, work: &mut Work) -> Self {
        if scalar == 0 {
            return Self::zero();
        }
        if scalar == 1 {
            return self.clone();
        }
        Self {
            terms: self
                .terms
                .iter()
                .filter_map(|(&e, &c)| {
                    let value = work_mul(c, scalar, work);
                    (value != 0).then_some((e, value))
                })
                .collect(),
        }
    }

    fn times(&self, other: &Self, work: &mut Work) -> Result<Self, String> {
        if self.terms.is_empty() || other.terms.is_empty() {
            return Ok(Self::zero());
        }
        let mut result = BTreeMap::new();
        for (&left_e, &left_c) in &self.terms {
            for (&right_e, &right_c) in &other.terms {
                let mut exponent = [0; N];
                for index in 0..N {
                    exponent[index] = left_e[index]
                        .checked_add(right_e[index])
                        .ok_or_else(|| "candidate exponent overflow".to_string())?;
                }
                let product = work_mul(left_c, right_c, work);
                let value = work_add(result.get(&exponent).copied().unwrap_or(0), product, work);
                if value == 0 {
                    result.remove(&exponent);
                } else {
                    result.insert(exponent, value);
                    if result.len() > TERM_CAP {
                        return Err("candidate term cap exceeded".to_string());
                    }
                }
            }
        }
        Ok(Self { terms: result })
    }

    fn pow(&self, exponent: usize, work: &mut Work) -> Result<Self, String> {
        let mut result = Self::constant(1);
        for _ in 0..exponent {
            result = result.times(self, work)?;
        }
        Ok(result)
    }
}

type P5 = Sparse<5>;
type P4 = Sparse<4>;
type P2 = Sparse<2>;

fn pair_coefficients(s: &P5, q: &P5, work: &mut Work) -> Result<[P5; 3], String> {
    let c2 = s.times(s, work)?.minus(&q.scaled(4, work), work)?;
    let q_plus_a = q.plus(&P5::constant(CURVE_A), work)?;
    let inner = s
        .times(&q_plus_a, work)?
        .plus(&P5::constant(mul(2, CURVE_B)), work)?;
    let c1 = inner.scaled(neg(2), work);
    let q_minus_a = q.minus(&P5::constant(CURVE_A), work)?;
    let c0 = q_minus_a
        .times(&q_minus_a, work)?
        .minus(&s.scaled(mul(4, CURVE_B), work), work)?;
    Ok([c0, c1, c2])
}

fn vector_sub(left: &[P5], right: &[P5], work: &mut Work) -> Result<Vec<P5>, String> {
    let size = left.len().max(right.len());
    let mut result = Vec::with_capacity(size);
    for index in 0..size {
        result.push(
            left.get(index)
                .cloned()
                .unwrap_or_else(P5::zero)
                .minus(right.get(index).unwrap_or(&P5::zero()), work)?,
        );
    }
    Ok(result)
}

fn vector_scale(values: &[P5], scalar: &P5, work: &mut Work) -> Result<Vec<P5>, String> {
    values
        .iter()
        .map(|value| value.times(scalar, work))
        .collect()
}

fn sparse_convolution(left: &[P5], right: &[P5], work: &mut Work) -> Result<Vec<P5>, String> {
    let mut result = vec![P5::zero(); left.len() + right.len() - 1];
    for (i, x) in left.iter().enumerate() {
        for (j, y) in right.iter().enumerate() {
            result[i + j] = result[i + j].plus(&x.times(y, work)?, work)?;
        }
    }
    Ok(result)
}

fn s4_coefficients(pair: &[P5; 3], r: &P5, work: &mut Work) -> Result<Vec<P5>, String> {
    let r2 = r.times(r, work)?;
    let b2 = vec![r2.clone(), r.scaled(neg(2), work), P5::constant(1)];
    let b1 = vec![
        r.scaled(CURVE_A, work)
            .plus(&P5::constant(mul(2, CURVE_B)), work)?
            .scaled(neg(2), work),
        r2.plus(&P5::constant(CURVE_A), work)?.scaled(neg(2), work),
        r.scaled(neg(2), work),
    ];
    let b0 = vec![
        P5::constant(mul(CURVE_A, CURVE_A)).minus(&r.scaled(mul(4, CURVE_B), work), work)?,
        r.scaled(mul(2, CURVE_A), work)
            .plus(&P5::constant(mul(4, CURVE_B)), work)?
            .negative(),
        r2,
    ];
    let at = vector_sub(
        &vector_scale(&b0, &pair[2], work)?,
        &vector_scale(&b2, &pair[0], work)?,
        work,
    )?;
    let bt = vector_sub(
        &vector_scale(&b1, &pair[2], work)?,
        &vector_scale(&b2, &pair[1], work)?,
        work,
    )?;
    let ct = vector_sub(
        &vector_scale(&b0, &pair[1], work)?,
        &vector_scale(&b1, &pair[0], work)?,
        work,
    )?;
    vector_sub(
        &sparse_convolution(&at, &at, work)?,
        &sparse_convolution(&bt, &ct, work)?,
        work,
    )
}

fn sylvester(quartic: &[P5], quadratic: &[P5]) -> Vec<Vec<P5>> {
    let mut matrix = vec![vec![P5::zero(); 6]; 6];
    for shift in 0..2 {
        for index in 0..5 {
            matrix[shift][shift + index] = quartic[4 - index].clone();
        }
    }
    for shift in 0..4 {
        for index in 0..3 {
            matrix[2 + shift][shift + index] = quadratic[2 - index].clone();
        }
    }
    matrix
}

fn determinant_subset(matrix: &[Vec<P5>], work: &mut Work) -> Result<P5, String> {
    let size = matrix.len();
    let mut states = vec![P5::zero(); 1 << size];
    states[0] = P5::constant(1);
    for mask in 0usize..(1usize << size) {
        let row = mask.count_ones() as usize;
        if row == size || states[mask].terms.is_empty() {
            continue;
        }
        for (column, entry) in matrix[row].iter().enumerate().take(size) {
            if mask & (1 << column) != 0 || entry.terms.is_empty() {
                continue;
            }
            let mut term = states[mask].times(entry, work)?;
            if (mask >> (column + 1)).count_ones() & 1 == 1 {
                term = term.negative();
            }
            let next = mask | (1 << column);
            states[next] = states[next].plus(&term, work)?;
        }
    }
    Ok(states[(1 << size) - 1].clone())
}

fn build_pair_polar(work: &mut Work) -> Result<P5, String> {
    let left = pair_coefficients(&P5::variable(0), &P5::variable(1), work)?;
    let right = pair_coefficients(&P5::variable(2), &P5::variable(3), work)?;
    let quartic = s4_coefficients(&right, &P5::variable(4), work)?;
    determinant_subset(&sylvester(&quartic, &left), work)
}

fn specialize_target(source: &P5, target: u64, work: &mut Work) -> Result<P4, String> {
    let mut result = P4::zero();
    for (&exponent, &coefficient) in &source.terms {
        if exponent.iter().any(|&value| value < 0) {
            return Err("negative exponent in ordinary polar".to_string());
        }
        let value = work_mul(coefficient, power(target, exponent[4] as u64), work);
        let key = [exponent[0], exponent[1], exponent[2], exponent[3]];
        let sum = work_add(result.terms.get(&key).copied().unwrap_or(0), value, work);
        if sum == 0 {
            result.terms.remove(&key);
        } else {
            result.terms.insert(key, sum);
        }
    }
    Ok(result)
}

fn pair_generators() -> (P2, P2) {
    let s = P2 {
        terms: [([-1, 0], 1), ([0, -1], 1), ([0, 1], 1), ([1, 0], 1)]
            .into_iter()
            .collect(),
    };
    let q = P2 {
        terms: [([-1, -1], 1), ([-1, 1], 1), ([1, -1], 1), ([1, 1], 1)]
            .into_iter()
            .collect(),
    };
    (s, q)
}

fn pair_basis(keys: &[(i16, i16)], work: &mut Work) -> Result<Vec<P2>, String> {
    let (s, q) = pair_generators();
    keys.iter()
        .map(|&(left, right)| {
            s.pow(left as usize, work)?
                .times(&q.pow(right as usize, work)?, work)
        })
        .collect()
}

fn accumulate<const N: usize>(
    map: &mut BTreeMap<[i16; N], u64>,
    exponent: [i16; N],
    coefficient: u64,
    work: &mut Work,
) -> Result<(), String> {
    let value = work_add(map.get(&exponent).copied().unwrap_or(0), coefficient, work);
    if value == 0 {
        map.remove(&exponent);
    } else {
        map.insert(exponent, value);
        if map.len() > TERM_CAP {
            return Err("candidate term cap exceeded".to_string());
        }
    }
    Ok(())
}

fn substitute_pairs(source: &P4, work: &mut Work) -> Result<P4, String> {
    let left_keys: Vec<_> = source
        .terms
        .keys()
        .map(|exponent| (exponent[0], exponent[1]))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let right_keys: Vec<_> = source
        .terms
        .keys()
        .map(|exponent| (exponent[2], exponent[3]))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let left_index: HashMap<_, _> = left_keys
        .iter()
        .copied()
        .enumerate()
        .map(|(index, key)| (key, index))
        .collect();
    let right_index: HashMap<_, _> = right_keys
        .iter()
        .copied()
        .enumerate()
        .map(|(index, key)| (key, index))
        .collect();
    let left_basis = pair_basis(&left_keys, work)?;
    let right_basis = pair_basis(&right_keys, work)?;

    let mut middle = BTreeMap::<([i16; 2], usize), u64>::new();
    for (&exponent, &coefficient) in &source.terms {
        let row = left_index[&(exponent[0], exponent[1])];
        let column = right_index[&(exponent[2], exponent[3])];
        for (&left_e, &left_c) in &left_basis[row].terms {
            let value = work_mul(coefficient, left_c, work);
            let key = (left_e, column);
            let sum = work_add(middle.get(&key).copied().unwrap_or(0), value, work);
            if sum == 0 {
                middle.remove(&key);
            } else {
                middle.insert(key, sum);
            }
        }
    }

    let mut output = BTreeMap::new();
    for ((left_e, column), coefficient) in middle {
        for (&right_e, &right_c) in &right_basis[column].terms {
            let value = work_mul(coefficient, right_c, work);
            accumulate(
                &mut output,
                [left_e[0], left_e[1], right_e[0], right_e[1]],
                value,
                work,
            )?;
        }
    }
    Ok(P4 { terms: output })
}

fn tensor_index(e0: usize, e1: usize, e2: usize, e3: usize) -> usize {
    (((e0 * SIDE + e1) * SIDE + e2) * SIDE) + e3
}

fn cleared_tensor(laurent: &P4) -> Result<Vec<u64>, String> {
    let mut tensor = vec![0; SIDE.pow(4)];
    for (&exponent, &coefficient) in &laurent.terms {
        let mut cleared = [0usize; 4];
        for index in 0..4 {
            if !(-8..=8).contains(&exponent[index]) {
                return Err("Laurent exponent outside frozen box".to_string());
            }
            cleared[index] = (exponent[index] + 8) as usize;
        }
        tensor[tensor_index(cleared[0], cleared[1], cleared[2], cleared[3])] = coefficient;
    }
    Ok(tensor)
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn add_assign(target: &mut Vec<u64>, source: &[u64], work: &mut Work) {
    if target.len() < source.len() {
        target.resize(source.len(), 0);
    }
    for (entry, &value) in target.iter_mut().zip(source) {
        *entry = work_add(*entry, value, work);
    }
    trim(target);
}

fn sub_assign(target: &mut Vec<u64>, source: &[u64], work: &mut Work) {
    if target.len() < source.len() {
        target.resize(source.len(), 0);
    }
    for (entry, &value) in target.iter_mut().zip(source) {
        *entry = work_sub(*entry, value, work);
    }
    trim(target);
}

fn scale_poly(poly: &mut [u64], scalar: u64, work: &mut Work) {
    for coefficient in poly {
        *coefficient = work_mul(*coefficient, scalar, work);
    }
}

fn schoolbook_equal(left: &[u64], right: &[u64], work: &mut Work) -> Vec<u64> {
    let mut result = vec![0; left.len() + right.len()];
    for (i, &x) in left.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in right.iter().enumerate() {
            if y == 0 {
                continue;
            }
            let product = work_mul(x, y, work);
            result[i + j] = work_add(result[i + j], product, work);
        }
    }
    result
}

fn karatsuba_equal(left: &[u64], right: &[u64], work: &mut Work) -> Vec<u64> {
    debug_assert_eq!(left.len(), right.len());
    let size = left.len();
    if size <= 16 {
        return schoolbook_equal(left, right, work);
    }
    let half = size / 2;
    let low = karatsuba_equal(&left[..half], &right[..half], work);
    let high = karatsuba_equal(&left[half..], &right[half..], work);
    let mut left_sum = vec![0; half];
    let mut right_sum = vec![0; half];
    for index in 0..half {
        left_sum[index] = work_add(left[index], left[index + half], work);
        right_sum[index] = work_add(right[index], right[index + half], work);
    }
    let mut middle = karatsuba_equal(&left_sum, &right_sum, work);
    sub_assign(&mut middle, &low, work);
    sub_assign(&mut middle, &high, work);

    let mut result = vec![0; size * 2];
    for (index, &value) in low.iter().enumerate() {
        result[index] = work_add(result[index], value, work);
    }
    for (index, &value) in middle.iter().enumerate() {
        result[index + half] = work_add(result[index + half], value, work);
    }
    for (index, &value) in high.iter().enumerate() {
        result[index + size] = work_add(result[index + size], value, work);
    }
    result
}

fn poly_mul(left: &[u64], right: &[u64], work: &mut Work) -> Vec<u64> {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let output_len = left.len() + right.len() - 1;
    let size = left.len().max(right.len()).next_power_of_two();
    let mut padded_left = vec![0; size];
    let mut padded_right = vec![0; size];
    padded_left[..left.len()].copy_from_slice(left);
    padded_right[..right.len()].copy_from_slice(right);
    let mut result = karatsuba_equal(&padded_left, &padded_right, work);
    result.truncate(output_len);
    trim(&mut result);
    result
}

fn square_poly_vector(values: &[Vec<u64>], work: &mut Work) -> Vec<Vec<u64>> {
    if values.is_empty() {
        return Vec::new();
    }
    let mut result = vec![Vec::new(); values.len() * 2 - 1];
    for left in 0..values.len() {
        for right in left..values.len() {
            if values[left].is_empty() || values[right].is_empty() {
                continue;
            }
            let mut product = poly_mul(&values[left], &values[right], work);
            if left != right {
                scale_poly(&mut product, 2, work);
            }
            add_assign(&mut result[left + right], &product, work);
        }
    }
    result
}

fn norm_step(values: &[Vec<u64>], work: &mut Work) -> Vec<Vec<u64>> {
    let even: Vec<_> = values.iter().step_by(2).cloned().collect();
    let odd: Vec<_> = values.iter().skip(1).step_by(2).cloned().collect();
    let even_square = square_poly_vector(&even, work);
    let odd_square = square_poly_vector(&odd, work);
    let mut result = vec![Vec::new(); even_square.len().max(odd_square.len() + 1)];
    for (index, value) in even_square.iter().enumerate() {
        add_assign(&mut result[index], value, work);
    }
    for (index, value) in odd_square.iter().enumerate() {
        sub_assign(&mut result[index + 1], value, work);
    }
    while result.last().is_some_and(Vec::is_empty) {
        result.pop();
    }
    result
}

fn graeffe_resultant_poly(
    coefficients: &[Vec<u64>],
    modulus_degree: usize,
    work: &mut Work,
) -> Result<Vec<u64>, String> {
    if !modulus_degree.is_power_of_two() {
        return Err("binomial degree must be a power of two".to_string());
    }
    let mut current = coefficients.to_vec();
    for _ in 0..modulus_degree.trailing_zeros() {
        current = norm_step(&current, work);
    }
    let mut result = Vec::new();
    for (index, value) in current.iter().enumerate() {
        if index & 1 == 0 {
            add_assign(&mut result, value, work);
        } else {
            sub_assign(&mut result, value, work);
        }
    }
    Ok(result)
}

fn scalar_square(values: &[u64], work: &mut Work) -> Vec<u64> {
    if values.is_empty() {
        return Vec::new();
    }
    let mut result = vec![0; values.len() * 2 - 1];
    for left in 0..values.len() {
        for right in left..values.len() {
            if values[left] == 0 || values[right] == 0 {
                continue;
            }
            let mut product = work_mul(values[left], values[right], work);
            if left != right {
                product = work_mul(product, 2, work);
            }
            result[left + right] = work_add(result[left + right], product, work);
        }
    }
    trim(&mut result);
    result
}

fn graeffe_resultant_scalar(
    coefficients: &[u64],
    modulus_degree: usize,
    work: &mut Work,
) -> Result<u64, String> {
    if !modulus_degree.is_power_of_two() {
        return Err("binomial degree must be a power of two".to_string());
    }
    let mut current = coefficients.to_vec();
    trim(&mut current);
    for _ in 0..modulus_degree.trailing_zeros() {
        let even: Vec<_> = current.iter().step_by(2).copied().collect();
        let odd: Vec<_> = current.iter().skip(1).step_by(2).copied().collect();
        let even_square = scalar_square(&even, work);
        let odd_square = scalar_square(&odd, work);
        let mut next = vec![0; even_square.len().max(odd_square.len() + 1)];
        for (index, &value) in even_square.iter().enumerate() {
            next[index] = work_add(next[index], value, work);
        }
        for (index, &value) in odd_square.iter().enumerate() {
            next[index + 1] = work_sub(next[index + 1], value, work);
        }
        trim(&mut next);
        current = next;
    }
    let mut result = 0;
    for (index, &value) in current.iter().enumerate() {
        result = if index & 1 == 0 {
            work_add(result, value, work)
        } else {
            work_sub(result, value, work)
        };
    }
    Ok(result)
}

fn powers(value: u64) -> [u64; SIDE] {
    let mut result = [1; SIDE];
    for index in 1..SIDE {
        result[index] = mul(result[index - 1], value);
    }
    result
}

fn collapse_first_coordinate(tensor: &[u64], value: u64, work: &mut Work) -> Vec<u64> {
    let value_powers = powers(value);
    let mut result = vec![0; SIDE.pow(3)];
    for e1 in 0..SIDE {
        for e2 in 0..SIDE {
            for e3 in 0..SIDE {
                let mut sum = 0;
                for e0 in 0..SIDE {
                    let contribution =
                        work_mul(tensor[tensor_index(e0, e1, e2, e3)], value_powers[e0], work);
                    sum = work_add(sum, contribution, work);
                }
                result[(e1 * SIDE + e2) * SIDE + e3] = sum;
            }
        }
    }
    result
}

fn evaluate_second_coordinate(collapsed: &[u64], value: u64, work: &mut Work) -> Vec<Vec<u64>> {
    let value_powers = powers(value);
    let mut result = vec![vec![0; SIDE]; SIDE];
    for e2 in 0..SIDE {
        for e3 in 0..SIDE {
            let mut sum = 0;
            for e1 in 0..SIDE {
                let coefficient = collapsed[(e1 * SIDE + e2) * SIDE + e3];
                sum = work_add(sum, work_mul(coefficient, value_powers[e1], work), work);
            }
            result[e3][e2] = sum;
        }
    }
    result
}

fn interpolate_forward(values: &[u64], work: &mut Work) -> Vec<u64> {
    let mut differences = values.to_vec();
    let mut deltas = Vec::with_capacity(values.len());
    while !differences.is_empty() {
        deltas.push(differences[0]);
        for index in 0..differences.len() - 1 {
            differences[index] = work_sub(differences[index + 1], differences[index], work);
        }
        differences.pop();
    }

    let mut result = vec![0; values.len()];
    let mut basis = vec![1u64];
    for (degree, &coefficient) in deltas.iter().enumerate() {
        for (index, &value) in basis.iter().enumerate() {
            let term = work_mul(coefficient, value, work);
            result[index] = work_add(result[index], term, work);
        }
        if degree + 1 < values.len() {
            let mut next = vec![0; basis.len() + 1];
            let shift = degree as u64;
            for (index, &value) in basis.iter().enumerate() {
                next[index] = work_sub(next[index], work_mul(value, shift, work), work);
                next[index + 1] = work_add(next[index + 1], value, work);
            }
            let scale = work_inv((degree + 1) as u64, work);
            for value in &mut next {
                *value = work_mul(*value, scale, work);
            }
            basis = next;
        }
    }
    result
}

fn pad(mut coefficients: Vec<u64>, length: usize) -> Result<Vec<u64>, String> {
    if coefficients.len() > length {
        return Err("resultant exceeded prospective degree bound".to_string());
    }
    coefficients.resize(length, 0);
    Ok(coefficients)
}

fn exact_degree(coefficients: &[u64]) -> usize {
    coefficients
        .iter()
        .rposition(|&value| value != 0)
        .unwrap_or(0)
}

fn hankel_rank_and_determinant(
    coefficients: &[u64],
    dimension: usize,
    work: &mut Work,
) -> (usize, u64) {
    let mut matrix = vec![vec![0; dimension]; dimension];
    for row in 0..dimension {
        matrix[row][..dimension].copy_from_slice(&coefficients[row..(dimension + row)]);
    }
    let mut rank = 0;
    let mut determinant = 1;
    let mut odd_swaps = false;
    for column in 0..dimension {
        let Some(pivot) = (rank..dimension).find(|&row| matrix[row][column] != 0) else {
            continue;
        };
        if pivot != rank {
            matrix.swap(pivot, rank);
            odd_swaps = !odd_swaps;
        }
        let pivot_value = matrix[rank][column];
        determinant = work_mul(determinant, pivot_value, work);
        let scale = work_inv(pivot_value, work);
        for entry in &mut matrix[rank][column..] {
            *entry = work_mul(*entry, scale, work);
        }
        for row in rank + 1..dimension {
            let factor = matrix[row][column];
            if factor == 0 {
                continue;
            }
            for index in column..dimension {
                let product = work_mul(factor, matrix[rank][index], work);
                matrix[row][index] = work_sub(matrix[row][index], product, work);
            }
        }
        rank += 1;
        if rank == dimension {
            break;
        }
    }
    if rank != dimension {
        determinant = 0;
    } else if odd_swaps {
        determinant = neg(determinant);
    }
    (rank, determinant)
}

fn displacement_rank(coefficients: &[u64], dimension: usize) -> usize {
    if dimension <= 1 {
        return 0;
    }
    if coefficients[..dimension - 1]
        .iter()
        .all(|&value| value == 0)
    {
        0
    } else {
        2
    }
}

fn digest_values(values: &[u64]) -> u128 {
    let mut state = 0x6a09e667f3bcc908bb67ae8584caa73bu128;
    for (index, &value) in values.iter().enumerate() {
        state ^= value as u128;
        state = state.rotate_left(17).wrapping_mul(0x100000001b3);
        state ^= index as u128;
        state = state.rotate_left(11).wrapping_mul(0x9e3779b185ebca87);
    }
    state
}

fn write_coefficients(
    writer: &mut impl Write,
    label: &str,
    modulus_degree: usize,
    coefficients: &[u64],
) -> io::Result<()> {
    write!(writer, "{label} M={modulus_degree} coefficients=")?;
    for (index, coefficient) in coefficients.iter().enumerate() {
        if index != 0 {
            writer.write_all(b",")?;
        }
        write!(writer, "{coefficient}")?;
    }
    writeln!(writer)
}

fn main() -> Result<(), String> {
    let arguments: Vec<String> = env::args().collect();
    if arguments.len() != 3 || arguments[1] != "--target" {
        return Err("usage: special-resultant-candidate --target g|g17".to_string());
    }
    let (target_name, target_x) = match arguments[2].as_str() {
        "g" => ("g", G_X),
        "g17" => ("g17", G17_X),
        _ => return Err("target must be g or g17".to_string()),
    };

    let mut work = Work::default();
    let formal = build_pair_polar(&mut work)?;
    let specialized = specialize_target(&formal, target_x, &mut work)?;
    let laurent = substitute_pairs(&specialized, &mut work)?;
    let tensor = cleared_tensor(&laurent)?;
    if tensor.contains(&0) {
        return Err("cleared tensor is not the frozen complete box".to_string());
    }
    let collapsed = collapse_first_coordinate(&tensor, 2, &mut work);

    let stdout = io::stdout();
    let mut output = BufWriter::new(stdout.lock());
    writeln!(
        output,
        "META schema=pplus-s5-special-resultant-v1 role=candidate target={target_name} target_x={target_x} seed_manifest=null cross_target_cache=0 root_grid_materialized=0 pair_tensor_materialized=0 fft_used=0 s3_oracle=0 zkp=0 proof_model=public_replay"
    )
    .map_err(|error| error.to_string())?;
    writeln!(
        output,
        "SOURCE formal_terms={} specialized_terms={} tensor_terms={} tensor_digest={:032x}",
        formal.terms.len(),
        specialized.terms.len(),
        tensor.iter().filter(|&&value| value != 0).count(),
        digest_values(&tensor)
    )
    .map_err(|error| error.to_string())?;
    for e0 in 0..SIDE {
        for e1 in 0..SIDE {
            for e2 in 0..SIDE {
                for e3 in 0..SIDE {
                    writeln!(
                        output,
                        "TENSOR e0={e0} e1={e1} e2={e2} e3={e3} coefficient={}",
                        tensor[tensor_index(e0, e1, e2, e3)]
                    )
                    .map_err(|error| error.to_string())?;
                }
            }
        }
    }

    for modulus_degree in DEPTHS {
        let before = work;
        let fixed_bivariate = evaluate_second_coordinate(&collapsed, 3, &mut work);
        let first = pad(
            graeffe_resultant_poly(&fixed_bivariate, modulus_degree, &mut work)?,
            16 * modulus_degree + 1,
        )?;

        let second_bound = 16 * modulus_degree * modulus_degree;
        let mut second_values = Vec::with_capacity(second_bound + 1);
        for value in 0..=second_bound {
            let bivariate = evaluate_second_coordinate(&collapsed, value as u64, &mut work);
            let first_at_value = pad(
                graeffe_resultant_poly(&bivariate, modulus_degree, &mut work)?,
                16 * modulus_degree + 1,
            )?;
            second_values.push(graeffe_resultant_scalar(
                &first_at_value,
                modulus_degree,
                &mut work,
            )?);
        }
        let second = interpolate_forward(&second_values, &mut work);
        let first_dimension = 8 * modulus_degree;
        let second_dimension = 8 * modulus_degree * modulus_degree;
        let (first_rank, first_determinant) =
            hankel_rank_and_determinant(&first, first_dimension, &mut work);
        let (second_rank, second_determinant) =
            hankel_rank_and_determinant(&second, second_dimension, &mut work);
        let spent = work.delta(before);
        writeln!(
            output,
            "DEPTH M={modulus_degree} first_degree={} first_nonzero={} first_dimension={first_dimension} first_rank={first_rank} first_determinant={first_determinant} first_displacement={} first_digest={:032x} second_degree={} second_nonzero={} second_dimension={second_dimension} second_rank={second_rank} second_determinant={second_determinant} second_displacement={} second_digest={:032x} additions={} multiplications={} inversions={}",
            exact_degree(&first),
            first.iter().filter(|&&value| value != 0).count(),
            displacement_rank(&first, first_dimension),
            digest_values(&first),
            exact_degree(&second),
            second.iter().filter(|&&value| value != 0).count(),
            displacement_rank(&second, second_dimension),
            digest_values(&second),
            spent.additions,
            spent.multiplications,
            spent.inversions
        )
        .map_err(|error| error.to_string())?;
        write_coefficients(&mut output, "FIRST", modulus_degree, &first)
            .map_err(|error| error.to_string())?;
        write_coefficients(&mut output, "SECOND", modulus_degree, &second)
            .map_err(|error| error.to_string())?;
    }
    writeln!(
        output,
        "END target={target_name} exact_internal=1 additions={} multiplications={} inversions={}",
        work.additions, work.multiplications, work.inversions
    )
    .map_err(|error| error.to_string())?;
    output.flush().map_err(|error| error.to_string())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn evaluate(poly: &[u64], value: u64) -> u64 {
        poly.iter().rev().fold(0, |accumulator, &coefficient| {
            add(mul(accumulator, value), coefficient)
        })
    }

    #[test]
    fn forward_interpolation_recovers_polynomial() {
        let expected = vec![7, 11, 19, 23, 29];
        let values: Vec<_> = (0..expected.len())
            .map(|point| evaluate(&expected, point as u64))
            .collect();
        let mut work = Work::default();
        assert_eq!(interpolate_forward(&values, &mut work), expected);
    }

    #[test]
    fn graeffe_matches_small_known_resultants() {
        let mut work = Work::default();
        assert_eq!(graeffe_resultant_scalar(&[0, 1], 2, &mut work).unwrap(), 1);
        assert_eq!(graeffe_resultant_scalar(&[1, 1], 2, &mut work).unwrap(), 2);
        assert_eq!(
            graeffe_resultant_scalar(&[1, 0, 1], 2, &mut work).unwrap(),
            0
        );
        assert_eq!(graeffe_resultant_scalar(&[1, 1], 4, &mut work).unwrap(), 2);
    }

    #[test]
    fn polynomial_graeffe_commutes_with_specialization() {
        let coefficients = vec![vec![3, 5, 7], vec![11, 13], vec![17, 19, 23, 29], vec![31]];
        for modulus_degree in DEPTHS {
            let mut polynomial_work = Work::default();
            let resultant =
                graeffe_resultant_poly(&coefficients, modulus_degree, &mut polynomial_work)
                    .unwrap();
            for point in [0, 1, 7, 101] {
                let specialized: Vec<_> = coefficients
                    .iter()
                    .map(|coefficient| evaluate(coefficient, point))
                    .collect();
                let mut scalar_work = Work::default();
                let expected =
                    graeffe_resultant_scalar(&specialized, modulus_degree, &mut scalar_work)
                        .unwrap();
                assert_eq!(evaluate(&resultant, point), expected);
            }
        }
    }

    #[test]
    fn karatsuba_matches_schoolbook() {
        let left = vec![1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17];
        let right = vec![19, 23, 29, 31, 37, 41, 43, 47, 53];
        let mut first_work = Work::default();
        let observed = poly_mul(&left, &right, &mut first_work);
        let mut second_work = Work::default();
        let mut padded_left = left.clone();
        let mut padded_right = right.clone();
        let size = padded_left.len().max(padded_right.len());
        padded_left.resize(size, 0);
        padded_right.resize(size, 0);
        let mut expected = schoolbook_equal(&padded_left, &padded_right, &mut second_work);
        expected.truncate(left.len() + right.len() - 1);
        trim(&mut expected);
        assert_eq!(observed, expected);
    }
}
