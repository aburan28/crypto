use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs;
use std::io::{self, BufWriter, Write};

const MODULUS: u64 = 2_147_483_647;
const CURVE_A: u64 = 2_147_483_644;
const CURVE_B: u64 = 21;
const GENERATOR_X: u64 = 1_391_443_431;
const GENERATOR_17_X: u64 = 1_960_828_035;
const SIDE: usize = 17;
const LIMIT: usize = 262_144;
const DEPTHS: [usize; 3] = [2, 4, 8];

fn fp_add(left: u64, right: u64) -> u64 {
    let result = left + right;
    if result >= MODULUS {
        result - MODULUS
    } else {
        result
    }
}

fn fp_neg(value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        MODULUS - value
    }
}

fn fp_sub(left: u64, right: u64) -> u64 {
    fp_add(left, fp_neg(right))
}

fn fp_mul(left: u64, right: u64) -> u64 {
    ((left as u128 * right as u128) % MODULUS as u128) as u64
}

fn fp_pow(mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = fp_mul(result, base);
        }
        base = fp_mul(base, base);
        exponent >>= 1;
    }
    result
}

fn fp_inv(value: u64) -> u64 {
    assert_ne!(value, 0);
    fp_pow(value, MODULUS - 2)
}

#[derive(Clone, Copy, Debug, Default)]
struct Count {
    additions: u128,
    multiplications: u128,
    inversions: u128,
}

fn counted_add(left: u64, right: u64, count: &mut Count) -> u64 {
    count.additions += 1;
    fp_add(left, right)
}

fn counted_sub(left: u64, right: u64, count: &mut Count) -> u64 {
    count.additions += 1;
    fp_sub(left, right)
}

fn counted_mul(left: u64, right: u64, count: &mut Count) -> u64 {
    count.multiplications += 1;
    fp_mul(left, right)
}

fn counted_inv(value: u64, count: &mut Count) -> u64 {
    count.inversions += 1;
    fp_inv(value)
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
struct Polynomial<const N: usize>(BTreeMap<[i16; N], u64>);

impl<const N: usize> Polynomial<N> {
    fn zero() -> Self {
        Self::default()
    }

    fn one() -> Self {
        Self::constant(1)
    }

    fn constant(value: u64) -> Self {
        let mut result = BTreeMap::new();
        if value != 0 {
            result.insert([0; N], value);
        }
        Self(result)
    }

    fn indeterminate(index: usize) -> Self {
        let mut exponent = [0; N];
        exponent[index] = 1;
        let mut result = BTreeMap::new();
        result.insert(exponent, 1);
        Self(result)
    }

    fn sum(&self, other: &Self) -> Result<Self, String> {
        let mut result = self.0.clone();
        for (&exponent, &coefficient) in &other.0 {
            let value = fp_add(result.get(&exponent).copied().unwrap_or(0), coefficient);
            if value == 0 {
                result.remove(&exponent);
            } else {
                result.insert(exponent, value);
                if result.len() > LIMIT {
                    return Err("verifier term cap exceeded".to_string());
                }
            }
        }
        Ok(Self(result))
    }

    fn opposite(&self) -> Self {
        Self(self.0.iter().map(|(&e, &c)| (e, fp_neg(c))).collect())
    }

    fn difference(&self, other: &Self) -> Result<Self, String> {
        self.sum(&other.opposite())
    }

    fn scalar_product(&self, scalar: u64) -> Self {
        if scalar == 0 {
            return Self::zero();
        }
        Self(
            self.0
                .iter()
                .filter_map(|(&e, &c)| {
                    let value = fp_mul(c, scalar);
                    (value != 0).then_some((e, value))
                })
                .collect(),
        )
    }

    fn product(&self, other: &Self) -> Result<Self, String> {
        if self.0.is_empty() || other.0.is_empty() {
            return Ok(Self::zero());
        }
        let mut result = BTreeMap::new();
        for (&left_e, &left_c) in &self.0 {
            for (&right_e, &right_c) in &other.0 {
                let mut exponent = [0; N];
                for index in 0..N {
                    exponent[index] = left_e[index]
                        .checked_add(right_e[index])
                        .ok_or_else(|| "verifier exponent overflow".to_string())?;
                }
                let value = fp_add(
                    result.get(&exponent).copied().unwrap_or(0),
                    fp_mul(left_c, right_c),
                );
                if value == 0 {
                    result.remove(&exponent);
                } else {
                    result.insert(exponent, value);
                    if result.len() > LIMIT {
                        return Err("verifier term cap exceeded".to_string());
                    }
                }
            }
        }
        Ok(Self(result))
    }
}

type Ordinary5 = Polynomial<5>;
type Ordinary4 = Polynomial<4>;

fn s3_coefficients(x: &Ordinary5, y: &Ordinary5) -> Result<[Ordinary5; 3], String> {
    let sum = x.sum(y)?;
    let product = x.product(y)?;
    let c2 = sum.product(&sum)?.difference(&product.scalar_product(4))?;
    let c1 = sum
        .product(&product.sum(&Ordinary5::constant(CURVE_A))?)?
        .sum(&Ordinary5::constant(fp_mul(2, CURVE_B)))?
        .scalar_product(fp_neg(2));
    let shifted = product.difference(&Ordinary5::constant(CURVE_A))?;
    let c0 = shifted
        .product(&shifted)?
        .difference(&sum.scalar_product(fp_mul(4, CURVE_B)))?;
    Ok([c0, c1, c2])
}

fn scale_vector(values: &[Ordinary5], scalar: &Ordinary5) -> Result<Vec<Ordinary5>, String> {
    values.iter().map(|value| value.product(scalar)).collect()
}

fn subtract_vectors(left: &[Ordinary5], right: &[Ordinary5]) -> Result<Vec<Ordinary5>, String> {
    let size = left.len().max(right.len());
    (0..size)
        .map(|index| {
            left.get(index)
                .cloned()
                .unwrap_or_else(Ordinary5::zero)
                .difference(right.get(index).unwrap_or(&Ordinary5::zero()))
        })
        .collect()
}

fn multiply_vectors(left: &[Ordinary5], right: &[Ordinary5]) -> Result<Vec<Ordinary5>, String> {
    let mut result = vec![Ordinary5::zero(); left.len() + right.len() - 1];
    for (i, x) in left.iter().enumerate() {
        for (j, y) in right.iter().enumerate() {
            result[i + j] = result[i + j].sum(&x.product(y)?)?;
        }
    }
    Ok(result)
}

fn direct_s4(pair: &[Ordinary5; 3], target: &Ordinary5) -> Result<Vec<Ordinary5>, String> {
    let target_squared = target.product(target)?;
    let b2 = vec![
        target_squared.clone(),
        target.scalar_product(fp_neg(2)),
        Ordinary5::one(),
    ];
    let b1 = vec![
        target
            .scalar_product(CURVE_A)
            .sum(&Ordinary5::constant(fp_mul(2, CURVE_B)))?
            .scalar_product(fp_neg(2)),
        target_squared
            .sum(&Ordinary5::constant(CURVE_A))?
            .scalar_product(fp_neg(2)),
        target.scalar_product(fp_neg(2)),
    ];
    let b0 = vec![
        Ordinary5::constant(fp_mul(CURVE_A, CURVE_A))
            .difference(&target.scalar_product(fp_mul(4, CURVE_B)))?,
        target
            .scalar_product(fp_mul(2, CURVE_A))
            .sum(&Ordinary5::constant(fp_mul(4, CURVE_B)))?
            .opposite(),
        target_squared,
    ];
    let at = subtract_vectors(&scale_vector(&b0, &pair[2])?, &scale_vector(&b2, &pair[0])?)?;
    let bt = subtract_vectors(&scale_vector(&b1, &pair[2])?, &scale_vector(&b2, &pair[1])?)?;
    let ct = subtract_vectors(&scale_vector(&b0, &pair[1])?, &scale_vector(&b1, &pair[0])?)?;
    subtract_vectors(&multiply_vectors(&at, &at)?, &multiply_vectors(&bt, &ct)?)
}

fn is_odd_permutation(permutation: &[usize]) -> bool {
    let mut odd = false;
    for left in 0..permutation.len() {
        for right in left + 1..permutation.len() {
            if permutation[left] > permutation[right] {
                odd = !odd;
            }
        }
    }
    odd
}

fn permutations(values: &mut [usize], offset: usize, output: &mut Vec<Vec<usize>>) {
    if offset == values.len() {
        output.push(values.to_vec());
        return;
    }
    for index in offset..values.len() {
        values.swap(offset, index);
        permutations(values, offset + 1, output);
        values.swap(offset, index);
    }
}

fn determinant_720(matrix: &[Vec<Ordinary5>]) -> Result<Ordinary5, String> {
    let mut base: Vec<_> = (0..matrix.len()).collect();
    let mut all = Vec::with_capacity(720);
    permutations(&mut base, 0, &mut all);
    let mut determinant = Ordinary5::zero();
    for columns in all {
        if columns
            .iter()
            .enumerate()
            .any(|(row, &column)| matrix[row][column].0.is_empty())
        {
            continue;
        }
        let mut term = Ordinary5::one();
        for (row, &column) in columns.iter().enumerate() {
            term = term.product(&matrix[row][column])?;
        }
        if is_odd_permutation(&columns) {
            term = term.opposite();
        }
        determinant = determinant.sum(&term)?;
    }
    Ok(determinant)
}

fn build_s5_in_x() -> Result<Ordinary5, String> {
    let x1 = Ordinary5::indeterminate(0);
    let x2 = Ordinary5::indeterminate(1);
    let x3 = Ordinary5::indeterminate(2);
    let x4 = Ordinary5::indeterminate(3);
    let target = Ordinary5::indeterminate(4);
    let left = s3_coefficients(&x1, &x2)?;
    let right = s3_coefficients(&x3, &x4)?;
    let quartic = direct_s4(&right, &target)?;
    let mut matrix = vec![vec![Ordinary5::zero(); 6]; 6];
    for shift in 0..2 {
        for index in 0..5 {
            matrix[shift][shift + index] = quartic[4 - index].clone();
        }
    }
    for shift in 0..4 {
        for index in 0..3 {
            matrix[2 + shift][shift + index] = left[2 - index].clone();
        }
    }
    determinant_720(&matrix)
}

fn fix_target(source: &Ordinary5, target: u64) -> Result<Ordinary4, String> {
    let mut result = BTreeMap::new();
    for (&exponent, &coefficient) in &source.0 {
        if exponent.iter().any(|&value| value < 0) {
            return Err("ordinary verifier polynomial had a negative exponent".to_string());
        }
        let key = [exponent[0], exponent[1], exponent[2], exponent[3]];
        let value = fp_mul(coefficient, fp_pow(target, exponent[4] as u64));
        let sum = fp_add(result.get(&key).copied().unwrap_or(0), value);
        if sum == 0 {
            result.remove(&key);
        } else {
            result.insert(key, sum);
        }
    }
    Ok(Polynomial::<4>(result))
}

fn binomial_expansion(degree: usize) -> Vec<(i16, u64)> {
    let mut result = Vec::with_capacity(degree + 1);
    let mut coefficient = 1u64;
    for index in 0..=degree {
        result.push((degree as i16 - 2 * index as i16, coefficient));
        if index < degree {
            coefficient = fp_mul(coefficient, (degree - index) as u64);
            coefficient = fp_mul(coefficient, fp_inv((index + 1) as u64));
        }
    }
    result
}

fn laurent_from_x(source: &Ordinary4) -> Result<Ordinary4, String> {
    let maximum = source.0.keys().fold([0usize; 4], |mut current, exponent| {
        for index in 0..4 {
            current[index] = current[index].max(exponent[index] as usize);
        }
        current
    });
    let expansions: Vec<Vec<Vec<(i16, u64)>>> = maximum
        .iter()
        .map(|&bound| (0..=bound).map(binomial_expansion).collect())
        .collect();
    let mut result = BTreeMap::new();
    for (&ordinary_e, &ordinary_c) in &source.0 {
        for &(e0, c0) in &expansions[0][ordinary_e[0] as usize] {
            for &(e1, c1) in &expansions[1][ordinary_e[1] as usize] {
                for &(e2, c2) in &expansions[2][ordinary_e[2] as usize] {
                    for &(e3, c3) in &expansions[3][ordinary_e[3] as usize] {
                        let exponent = [e0, e1, e2, e3];
                        let contribution =
                            fp_mul(ordinary_c, fp_mul(fp_mul(c0, c1), fp_mul(c2, c3)));
                        let value =
                            fp_add(result.get(&exponent).copied().unwrap_or(0), contribution);
                        if value == 0 {
                            result.remove(&exponent);
                        } else {
                            result.insert(exponent, value);
                            if result.len() > LIMIT {
                                return Err("verifier Laurent term cap exceeded".to_string());
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(Polynomial::<4>(result))
}

fn tensor_index(e0: usize, e1: usize, e2: usize, e3: usize) -> usize {
    (((e0 * SIDE + e1) * SIDE + e2) * SIDE) + e3
}

fn cleared_tensor(laurent: &Ordinary4) -> Result<Vec<u64>, String> {
    let mut tensor = vec![0; SIDE.pow(4)];
    for (&exponent, &coefficient) in &laurent.0 {
        let mut cleared = [0usize; 4];
        for index in 0..4 {
            if !(-8..=8).contains(&exponent[index]) {
                return Err("verifier exponent outside frozen box".to_string());
            }
            cleared[index] = (exponent[index] + 8) as usize;
        }
        tensor[tensor_index(cleared[0], cleared[1], cleared[2], cleared[3])] = coefficient;
    }
    Ok(tensor)
}

fn trim(polynomial: &mut Vec<u64>) {
    while polynomial.last() == Some(&0) {
        polynomial.pop();
    }
}

fn polynomial_remainder(mut dividend: Vec<u64>, divisor: &[u64], count: &mut Count) -> Vec<u64> {
    trim(&mut dividend);
    let mut normalized_divisor = divisor.to_vec();
    trim(&mut normalized_divisor);
    assert!(!normalized_divisor.is_empty());
    let inverse_leading = counted_inv(*normalized_divisor.last().unwrap(), count);
    while dividend.len() >= normalized_divisor.len() && !dividend.is_empty() {
        let shift = dividend.len() - normalized_divisor.len();
        let factor = counted_mul(*dividend.last().unwrap(), inverse_leading, count);
        for (index, &coefficient) in normalized_divisor.iter().enumerate() {
            let product = counted_mul(factor, coefficient, count);
            dividend[index + shift] = counted_sub(dividend[index + shift], product, count);
        }
        trim(&mut dividend);
    }
    dividend
}

fn scalar_resultant(left: &[u64], right: &[u64], count: &mut Count) -> u64 {
    let mut first = left.to_vec();
    let mut second = right.to_vec();
    trim(&mut first);
    trim(&mut second);
    if first.is_empty() || second.is_empty() {
        return 0;
    }
    let mut accumulator = 1;
    loop {
        let first_degree = first.len() - 1;
        let second_degree = second.len() - 1;
        if second_degree == 0 {
            return counted_mul(accumulator, fp_pow(second[0], first_degree as u64), count);
        }
        if first_degree < second_degree {
            if (first_degree * second_degree) & 1 == 1 {
                accumulator = fp_neg(accumulator);
            }
            std::mem::swap(&mut first, &mut second);
            continue;
        }
        let remainder = polynomial_remainder(first.clone(), &second, count);
        if remainder.is_empty() {
            return 0;
        }
        let remainder_degree = remainder.len() - 1;
        let mut factor = fp_pow(
            *second.last().unwrap(),
            (first_degree - remainder_degree) as u64,
        );
        if (first_degree * second_degree) & 1 == 1 {
            factor = fp_neg(factor);
        }
        accumulator = counted_mul(accumulator, factor, count);
        first = second;
        second = remainder;
    }
}

fn binomial(modulus_degree: usize) -> Vec<u64> {
    let mut result = vec![0; modulus_degree + 1];
    result[0] = 1;
    result[modulus_degree] = 1;
    result
}

fn evaluate_univariate(coefficients: &[u64], value: u64, count: &mut Count) -> u64 {
    coefficients
        .iter()
        .rev()
        .fold(0, |accumulator, &coefficient| {
            counted_add(counted_mul(accumulator, value, count), coefficient, count)
        })
}

fn interpolate_divided(values: &[u64], count: &mut Count) -> Vec<u64> {
    let mut divided = values.to_vec();
    for order in 1..values.len() {
        let scale = counted_inv(order as u64, count);
        for index in (order..values.len()).rev() {
            divided[index] = counted_mul(
                counted_sub(divided[index], divided[index - 1], count),
                scale,
                count,
            );
        }
    }
    let mut result = vec![0; values.len()];
    let mut basis = vec![1u64];
    for (degree, &coefficient) in divided.iter().enumerate() {
        for (index, &value) in basis.iter().enumerate() {
            let term = counted_mul(coefficient, value, count);
            result[index] = counted_add(result[index], term, count);
        }
        if degree + 1 < values.len() {
            let mut next = vec![0; basis.len() + 1];
            for (index, &value) in basis.iter().enumerate() {
                let shifted = counted_mul(value, degree as u64, count);
                next[index] = counted_sub(next[index], shifted, count);
                next[index + 1] = counted_add(next[index + 1], value, count);
            }
            basis = next;
        }
    }
    result
}

fn coordinate_powers(value: u64) -> [u64; SIDE] {
    let mut result = [1; SIDE];
    for index in 1..SIDE {
        result[index] = fp_mul(result[index - 1], value);
    }
    result
}

fn collapse_z1(tensor: &[u64], value: u64, count: &mut Count) -> Vec<u64> {
    let powers = coordinate_powers(value);
    let mut result = vec![0; SIDE.pow(3)];
    for e1 in 0..SIDE {
        for e2 in 0..SIDE {
            for e3 in 0..SIDE {
                let mut sum = 0;
                for e0 in 0..SIDE {
                    let product =
                        counted_mul(tensor[tensor_index(e0, e1, e2, e3)], powers[e0], count);
                    sum = counted_add(sum, product, count);
                }
                result[(e1 * SIDE + e2) * SIDE + e3] = sum;
            }
        }
    }
    result
}

fn evaluate_z2(collapsed: &[u64], value: u64, count: &mut Count) -> Vec<Vec<u64>> {
    let powers = coordinate_powers(value);
    let mut result = vec![vec![0; SIDE]; SIDE];
    for z3_degree in 0..SIDE {
        for z4_degree in 0..SIDE {
            let mut sum = 0;
            for z2_degree in 0..SIDE {
                let coefficient = collapsed[(z2_degree * SIDE + z3_degree) * SIDE + z4_degree];
                let product = counted_mul(coefficient, powers[z2_degree], count);
                sum = counted_add(sum, product, count);
            }
            result[z4_degree][z3_degree] = sum;
        }
    }
    result
}

fn first_resultant_by_samples(
    bivariate: &[Vec<u64>],
    modulus_degree: usize,
    count: &mut Count,
) -> Vec<u64> {
    let degree_bound = 16 * modulus_degree;
    let modulus = binomial(modulus_degree);
    let mut values = Vec::with_capacity(degree_bound + 1);
    for point in 0..=degree_bound {
        let mut in_z4 = vec![0; SIDE];
        for z4_degree in 0..SIDE {
            in_z4[z4_degree] = evaluate_univariate(&bivariate[z4_degree], point as u64, count);
        }
        values.push(scalar_resultant(&in_z4, &modulus, count));
    }
    interpolate_divided(&values, count)
}

fn hankel_rank_and_determinant(
    coefficients: &[u64],
    dimension: usize,
    count: &mut Count,
) -> (usize, u64) {
    let mut matrix = vec![vec![0; dimension]; dimension];
    for row in 0..dimension {
        matrix[row][..dimension].copy_from_slice(&coefficients[row..(dimension + row)]);
    }
    let mut rank = 0;
    let mut determinant = 1;
    let mut swap_sign = false;
    for column in 0..dimension {
        let Some(pivot) = (rank..dimension).find(|&row| matrix[row][column] != 0) else {
            continue;
        };
        if pivot != rank {
            matrix.swap(pivot, rank);
            swap_sign = !swap_sign;
        }
        let pivot_value = matrix[rank][column];
        determinant = counted_mul(determinant, pivot_value, count);
        let scale = counted_inv(pivot_value, count);
        for entry in &mut matrix[rank][column..] {
            *entry = counted_mul(*entry, scale, count);
        }
        for row in rank + 1..dimension {
            let factor = matrix[row][column];
            if factor == 0 {
                continue;
            }
            for index in column..dimension {
                let product = counted_mul(factor, matrix[rank][index], count);
                matrix[row][index] = counted_sub(matrix[row][index], product, count);
            }
        }
        rank += 1;
        if rank == dimension {
            break;
        }
    }
    if rank != dimension {
        determinant = 0;
    } else if swap_sign {
        determinant = fp_neg(determinant);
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

fn exact_degree(coefficients: &[u64]) -> usize {
    coefficients
        .iter()
        .rposition(|&value| value != 0)
        .unwrap_or(0)
}

fn digest(values: &[u64]) -> u128 {
    let mut state = 0x6a09e667f3bcc908bb67ae8584caa73bu128;
    for (index, &value) in values.iter().enumerate() {
        state ^= value as u128;
        state = state.rotate_left(17).wrapping_mul(0x100000001b3);
        state ^= index as u128;
        state = state.rotate_left(11).wrapping_mul(0x9e3779b185ebca87);
    }
    state
}

fn field<'a>(line: &'a str, name: &str) -> Result<&'a str, String> {
    let prefix = format!("{name}=");
    line.split_whitespace()
        .find_map(|piece| piece.strip_prefix(&prefix))
        .ok_or_else(|| format!("missing {name}"))
}

fn parse_coefficients(line: &str) -> Result<Vec<u64>, String> {
    let text = line
        .split_once("coefficients=")
        .ok_or_else(|| "missing coefficient list".to_string())?
        .1;
    text.split(',')
        .map(|value| {
            let coefficient: u64 = value.parse().map_err(|_| "bad coefficient".to_string())?;
            if coefficient >= MODULUS {
                return Err("coefficient outside field".to_string());
            }
            Ok(coefficient)
        })
        .collect()
}

fn parse_digest(line: &str, name: &str) -> Result<u128, String> {
    u128::from_str_radix(field(line, name)?, 16).map_err(|_| format!("bad {name}"))
}

#[derive(Clone, Debug)]
struct CandidateMetrics {
    first_degree: usize,
    first_nonzero: usize,
    first_dimension: usize,
    first_rank: usize,
    first_determinant: u64,
    first_displacement: usize,
    first_digest: u128,
    second_degree: usize,
    second_nonzero: usize,
    second_dimension: usize,
    second_rank: usize,
    second_determinant: u64,
    second_displacement: usize,
    second_digest: u128,
    additions: u128,
    multiplications: u128,
    inversions: u128,
}

#[derive(Clone, Debug)]
struct CandidateDepth {
    first: Vec<u64>,
    second: Vec<u64>,
    metrics: CandidateMetrics,
}

#[derive(Clone, Debug)]
struct CandidateRecord {
    target: String,
    target_x: u64,
    tensor: Vec<u64>,
    depths: HashMap<usize, CandidateDepth>,
    total_additions: u128,
    total_multiplications: u128,
    total_inversions: u128,
}

fn parse_candidate(text: &str) -> Result<CandidateRecord, String> {
    let mut target = None;
    let mut target_x = None;
    let mut tensor = Vec::with_capacity(SIDE.pow(4));
    let mut metrics = HashMap::<usize, CandidateMetrics>::new();
    let mut first = HashMap::<usize, Vec<u64>>::new();
    let mut second = HashMap::<usize, Vec<u64>>::new();
    let mut ended = false;
    let mut end_target = None;
    let mut totals = None;
    let mut metadata_seen = false;
    for line in text.lines() {
        if line.starts_with("META ") {
            if metadata_seen {
                return Err("duplicate candidate metadata".to_string());
            }
            metadata_seen = true;
            if field(line, "schema")? != "pplus-s5-special-resultant-v1"
                || field(line, "role")? != "candidate"
                || field(line, "seed_manifest")? != "null"
                || field(line, "cross_target_cache")? != "0"
                || field(line, "root_grid_materialized")? != "0"
                || field(line, "pair_tensor_materialized")? != "0"
                || field(line, "fft_used")? != "0"
                || field(line, "s3_oracle")? != "0"
                || field(line, "zkp")? != "0"
                || field(line, "proof_model")? != "public_replay"
            {
                return Err("candidate metadata rejected".to_string());
            }
            target = Some(field(line, "target")?.to_string());
            target_x = Some(
                field(line, "target_x")?
                    .parse()
                    .map_err(|_| "bad target_x")?,
            );
        } else if line.starts_with("TENSOR ") {
            let e0: usize = field(line, "e0")?.parse().map_err(|_| "bad e0")?;
            let e1: usize = field(line, "e1")?.parse().map_err(|_| "bad e1")?;
            let e2: usize = field(line, "e2")?.parse().map_err(|_| "bad e2")?;
            let e3: usize = field(line, "e3")?.parse().map_err(|_| "bad e3")?;
            if [e0, e1, e2, e3].iter().any(|&exponent| exponent >= SIDE) {
                return Err("candidate tensor exponent out of range".to_string());
            }
            if tensor_index(e0, e1, e2, e3) != tensor.len() {
                return Err("candidate tensor order mismatch".to_string());
            }
            let coefficient: u64 = field(line, "coefficient")?
                .parse()
                .map_err(|_| "bad tensor value")?;
            if coefficient >= MODULUS {
                return Err("candidate tensor value outside field".to_string());
            }
            tensor.push(coefficient);
        } else if line.starts_with("DEPTH ") {
            let modulus_degree = field(line, "M")?.parse().map_err(|_| "bad M")?;
            if metrics
                .insert(
                    modulus_degree,
                    CandidateMetrics {
                        first_degree: field(line, "first_degree")?
                            .parse()
                            .map_err(|_| "bad first degree")?,
                        first_nonzero: field(line, "first_nonzero")?
                            .parse()
                            .map_err(|_| "bad first nonzero count")?,
                        first_dimension: field(line, "first_dimension")?
                            .parse()
                            .map_err(|_| "bad first dimension")?,
                        first_rank: field(line, "first_rank")?
                            .parse()
                            .map_err(|_| "bad first rank")?,
                        first_determinant: field(line, "first_determinant")?
                            .parse()
                            .map_err(|_| "bad first determinant")?,
                        first_displacement: field(line, "first_displacement")?
                            .parse()
                            .map_err(|_| "bad first displacement")?,
                        first_digest: parse_digest(line, "first_digest")?,
                        second_degree: field(line, "second_degree")?
                            .parse()
                            .map_err(|_| "bad second degree")?,
                        second_nonzero: field(line, "second_nonzero")?
                            .parse()
                            .map_err(|_| "bad second nonzero count")?,
                        second_dimension: field(line, "second_dimension")?
                            .parse()
                            .map_err(|_| "bad second dimension")?,
                        second_rank: field(line, "second_rank")?
                            .parse()
                            .map_err(|_| "bad second rank")?,
                        second_determinant: field(line, "second_determinant")?
                            .parse()
                            .map_err(|_| "bad second determinant")?,
                        second_displacement: field(line, "second_displacement")?
                            .parse()
                            .map_err(|_| "bad second displacement")?,
                        second_digest: parse_digest(line, "second_digest")?,
                        additions: field(line, "additions")?
                            .parse()
                            .map_err(|_| "bad addition count")?,
                        multiplications: field(line, "multiplications")?
                            .parse()
                            .map_err(|_| "bad multiplication count")?,
                        inversions: field(line, "inversions")?
                            .parse()
                            .map_err(|_| "bad inversion count")?,
                    },
                )
                .is_some()
            {
                return Err("duplicate candidate depth metrics".to_string());
            }
        } else if line.starts_with("FIRST ") {
            let modulus_degree = field(line, "M")?.parse().map_err(|_| "bad first M")?;
            if first
                .insert(modulus_degree, parse_coefficients(line)?)
                .is_some()
            {
                return Err("duplicate candidate first coefficients".to_string());
            }
        } else if line.starts_with("SECOND ") {
            let modulus_degree = field(line, "M")?.parse().map_err(|_| "bad second M")?;
            if second
                .insert(modulus_degree, parse_coefficients(line)?)
                .is_some()
            {
                return Err("duplicate candidate second coefficients".to_string());
            }
        } else if line.starts_with("END ") {
            if ended || field(line, "exact_internal")? != "1" {
                return Err("candidate end marker rejected".to_string());
            }
            ended = true;
            end_target = Some(field(line, "target")?.to_string());
            totals = Some((
                field(line, "additions")?
                    .parse()
                    .map_err(|_| "bad total addition count")?,
                field(line, "multiplications")?
                    .parse()
                    .map_err(|_| "bad total multiplication count")?,
                field(line, "inversions")?
                    .parse()
                    .map_err(|_| "bad total inversion count")?,
            ));
        }
    }
    if !metadata_seen || tensor.len() != SIDE.pow(4) || !ended {
        return Err("candidate record incomplete".to_string());
    }
    let mut depths = HashMap::new();
    for modulus_degree in DEPTHS {
        let depth_metrics = metrics
            .remove(&modulus_degree)
            .ok_or_else(|| "missing candidate metrics".to_string())?;
        let first_coefficients = first
            .remove(&modulus_degree)
            .ok_or_else(|| "missing first coefficients".to_string())?;
        let second_coefficients = second
            .remove(&modulus_degree)
            .ok_or_else(|| "missing second coefficients".to_string())?;
        if first_coefficients.len() != 16 * modulus_degree + 1
            || second_coefficients.len() != 16 * modulus_degree * modulus_degree + 1
        {
            return Err("candidate coefficient length mismatch".to_string());
        }
        depths.insert(
            modulus_degree,
            CandidateDepth {
                first: first_coefficients,
                second: second_coefficients,
                metrics: depth_metrics,
            },
        );
    }
    if !metrics.is_empty() || !first.is_empty() || !second.is_empty() {
        return Err("unexpected candidate depth".to_string());
    }
    let target = target.ok_or_else(|| "missing target".to_string())?;
    if end_target.as_deref() != Some(target.as_str()) {
        return Err("candidate end target mismatch".to_string());
    }
    let (total_additions, total_multiplications, total_inversions) =
        totals.ok_or_else(|| "missing candidate totals".to_string())?;
    let summed = depths.values().fold((0u128, 0u128, 0u128), |sum, depth| {
        (
            sum.0 + depth.metrics.additions,
            sum.1 + depth.metrics.multiplications,
            sum.2 + depth.metrics.inversions,
        )
    });
    if summed.0 > total_additions
        || summed.1 > total_multiplications
        || summed.2 > total_inversions
        || total_additions == 0
        || total_multiplications == 0
        || total_inversions == 0
    {
        return Err("candidate operation counts inconsistent".to_string());
    }
    Ok(CandidateRecord {
        target,
        target_x: target_x.ok_or_else(|| "missing target_x".to_string())?,
        tensor,
        depths,
        total_additions,
        total_multiplications,
        total_inversions,
    })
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
    if arguments.len() != 2 {
        return Err("usage: special-resultant-verify CANDIDATE.txt".to_string());
    }
    let candidate =
        parse_candidate(&fs::read_to_string(&arguments[1]).map_err(|error| error.to_string())?)?;
    let expected_target = match candidate.target.as_str() {
        "g" => GENERATOR_X,
        "g17" => GENERATOR_17_X,
        _ => return Err("unknown candidate target".to_string()),
    };
    if candidate.target_x != expected_target {
        return Err("candidate target coordinate mismatch".to_string());
    }

    let direct = build_s5_in_x()?;
    let fixed = fix_target(&direct, expected_target)?;
    let laurent = laurent_from_x(&fixed)?;
    let tensor = cleared_tensor(&laurent)?;
    if tensor != candidate.tensor {
        let mismatch = tensor
            .iter()
            .zip(&candidate.tensor)
            .position(|(left, right)| left != right)
            .unwrap_or(usize::MAX);
        return Err(format!("candidate tensor mismatch at {mismatch}"));
    }

    let mut count = Count::default();
    let collapsed = collapse_z1(&tensor, 2, &mut count);
    let stdout = io::stdout();
    let mut output = BufWriter::new(stdout.lock());
    writeln!(
        output,
        "META schema=pplus-s5-special-resultant-v1 role=verifier target={} target_x={} seed_manifest=null cross_target_cache=0 root_grid_materialized=0 pair_tensor_materialized=0 fft_used=0 s3_oracle=0 zkp=0 proof_model=public_replay independent_permutation_determinant=1 euclidean_resultant=1",
        candidate.target, candidate.target_x
    )
    .map_err(|error| error.to_string())?;
    writeln!(
        output,
        "SOURCE direct_terms={} fixed_terms={} tensor_terms={} tensor_digest={:032x} tensor_match=1",
        direct.0.len(),
        fixed.0.len(),
        tensor.iter().filter(|&&value| value != 0).count(),
        digest(&tensor)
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
        let fixed_bivariate = evaluate_z2(&collapsed, 3, &mut count);
        let first = first_resultant_by_samples(&fixed_bivariate, modulus_degree, &mut count);
        let second_bound = 16 * modulus_degree * modulus_degree;
        let modulus = binomial(modulus_degree);
        let mut second_values = Vec::with_capacity(second_bound + 1);
        for point in 0..=second_bound {
            let bivariate = evaluate_z2(&collapsed, point as u64, &mut count);
            let first_at_point = first_resultant_by_samples(&bivariate, modulus_degree, &mut count);
            second_values.push(scalar_resultant(&first_at_point, &modulus, &mut count));
        }
        let second = interpolate_divided(&second_values, &mut count);
        let expected = candidate
            .depths
            .get(&modulus_degree)
            .ok_or_else(|| "missing candidate depth".to_string())?;
        if first != expected.first {
            return Err(format!("first coefficient mismatch at M={modulus_degree}"));
        }
        if second != expected.second {
            return Err(format!("second coefficient mismatch at M={modulus_degree}"));
        }
        let first_dimension = 8 * modulus_degree;
        let second_dimension = 8 * modulus_degree * modulus_degree;
        let (first_rank, first_determinant) =
            hankel_rank_and_determinant(&first, first_dimension, &mut count);
        let (second_rank, second_determinant) =
            hankel_rank_and_determinant(&second, second_dimension, &mut count);
        let first_degree = exact_degree(&first);
        let first_nonzero = first.iter().filter(|&&value| value != 0).count();
        let first_displacement = displacement_rank(&first, first_dimension);
        let first_digest = digest(&first);
        let second_degree = exact_degree(&second);
        let second_nonzero = second.iter().filter(|&&value| value != 0).count();
        let second_displacement = displacement_rank(&second, second_dimension);
        let second_digest = digest(&second);
        let metrics = &expected.metrics;
        if first_degree != metrics.first_degree
            || first_nonzero != metrics.first_nonzero
            || first_dimension != metrics.first_dimension
            || first_rank != metrics.first_rank
            || first_determinant != metrics.first_determinant
            || first_displacement != metrics.first_displacement
            || first_digest != metrics.first_digest
            || second_degree != metrics.second_degree
            || second_nonzero != metrics.second_nonzero
            || second_dimension != metrics.second_dimension
            || second_rank != metrics.second_rank
            || second_determinant != metrics.second_determinant
            || second_displacement != metrics.second_displacement
            || second_digest != metrics.second_digest
        {
            return Err(format!(
                "candidate metric certificate mismatch at M={modulus_degree}"
            ));
        }
        writeln!(
            output,
            "VERIFY_DEPTH M={modulus_degree} first_degree={} first_nonzero={} first_dimension={first_dimension} first_rank={first_rank} first_determinant={first_determinant} first_displacement={} first_digest={:032x} second_degree={} second_nonzero={} second_dimension={second_dimension} second_rank={second_rank} second_determinant={second_determinant} second_displacement={} second_digest={:032x} coefficient_match=1 rank_match=1",
            first_degree,
            first_nonzero,
            first_displacement,
            first_digest,
            second_degree,
            second_nonzero,
            second_displacement,
            second_digest
        )
        .map_err(|error| error.to_string())?;
        write_coefficients(&mut output, "FIRST_VERIFY", modulus_degree, &first)
            .map_err(|error| error.to_string())?;
        write_coefficients(&mut output, "SECOND_VERIFY", modulus_degree, &second)
            .map_err(|error| error.to_string())?;
    }
    writeln!(
        output,
        "VERIFY_END target={} tensor_match=1 coefficient_match=1 rank_match=1 candidate_counter_consistency=1 errors=0 exactness_ok=1 additions={} multiplications={} inversions={} candidate_additions={} candidate_multiplications={} candidate_inversions={}",
        candidate.target,
        count.additions,
        count.multiplications,
        count.inversions,
        candidate.total_additions,
        candidate.total_multiplications,
        candidate.total_inversions
    )
    .map_err(|error| error.to_string())?;
    output.flush().map_err(|error| error.to_string())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn evaluate(coefficients: &[u64], point: u64) -> u64 {
        coefficients
            .iter()
            .rev()
            .fold(0, |accumulator, &coefficient| {
                fp_add(fp_mul(accumulator, point), coefficient)
            })
    }

    #[test]
    fn divided_interpolation_recovers_polynomial() {
        let expected = vec![7, 11, 19, 23, 29];
        let values: Vec<_> = (0..expected.len())
            .map(|point| evaluate(&expected, point as u64))
            .collect();
        let mut count = Count::default();
        assert_eq!(interpolate_divided(&values, &mut count), expected);
    }

    #[test]
    fn euclidean_resultant_matches_known_values() {
        let mut count = Count::default();
        assert_eq!(scalar_resultant(&[0, 1], &[1, 0, 1], &mut count), 1);
        assert_eq!(scalar_resultant(&[1, 1], &[1, 0, 1], &mut count), 2);
        assert_eq!(scalar_resultant(&[1, 0, 1], &[1, 0, 1], &mut count), 0);
        assert_eq!(scalar_resultant(&[1, 1], &[1, 0, 0, 0, 1], &mut count), 2);
    }
}
