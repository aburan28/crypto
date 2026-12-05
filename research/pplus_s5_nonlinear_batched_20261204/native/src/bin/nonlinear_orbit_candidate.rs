use std::time::Instant;
use std::{env, process};

const P: u64 = 2_147_483_647;
const A: u64 = 2_147_483_644;
const B: u64 = 21;
const TARGET: u64 = 1_391_443_431;
const REPS: usize = 3;

fn add(a: u64, b: u64) -> u64 {
    let mut x = a + b;
    x = (x & P) + (x >> 31);
    if x >= P { x - P } else { x }
}

fn neg(a: u64) -> u64 {
    if a == 0 { 0 } else { P - a }
}

fn sub(a: u64, b: u64) -> u64 {
    add(a, neg(b))
}

fn mul(a: u64, b: u64) -> u64 {
    let x = a * b;
    let mut y = (x & P) + (x >> 31);
    y = (y & P) + (y >> 31);
    if y >= P { y - P } else { y }
}

fn pow(mut a: u64, mut e: u64) -> u64 {
    let mut out = 1;
    while e != 0 {
        if e & 1 != 0 {
            out = mul(out, a);
        }
        a = mul(a, a);
        e >>= 1;
    }
    out
}

fn inv(a: u64) -> u64 {
    assert_ne!(a, 0);
    pow(a, P - 2)
}

fn pair(s: u64, q: u64) -> [u64; 3] {
    let c2 = sub(mul(s, s), mul(4, q));
    let c1 = neg(mul(2, add(mul(s, add(q, A)), mul(2, B))));
    let c0 = sub(mul(sub(q, A), sub(q, A)), mul(mul(4, B), s));
    [c0, c1, c2]
}

fn poly_sub(x: &[u64], y: &[u64]) -> Vec<u64> {
    (0..x.len().max(y.len()))
        .map(|i| sub(*x.get(i).unwrap_or(&0), *y.get(i).unwrap_or(&0)))
        .collect()
}

fn poly_scale(x: &[u64], c: u64) -> Vec<u64> {
    x.iter().map(|&v| mul(v, c)).collect()
}

fn poly_mul(x: &[u64], y: &[u64]) -> Vec<u64> {
    let mut out = vec![0; x.len() + y.len() - 1];
    for (i, &a) in x.iter().enumerate() {
        for (j, &b) in y.iter().enumerate() {
            out[i + j] = add(out[i + j], mul(a, b));
        }
    }
    out
}

fn quartic(pair: [u64; 3], r: u64) -> Vec<u64> {
    let r2 = mul(r, r);
    let b2 = vec![r2, neg(mul(2, r)), 1];
    let b1 = vec![
        neg(mul(2, add(mul(A, r), mul(2, B)))),
        neg(mul(2, add(r2, A))),
        neg(mul(2, r)),
    ];
    let b0 = vec![
        sub(mul(A, A), mul(mul(4, B), r)),
        neg(add(mul(mul(2, A), r), mul(4, B))),
        r2,
    ];
    let at = poly_sub(&poly_scale(&b0, pair[2]), &poly_scale(&b2, pair[0]));
    let bt = poly_sub(&poly_scale(&b1, pair[2]), &poly_scale(&b2, pair[1]));
    let ct = poly_sub(&poly_scale(&b0, pair[1]), &poly_scale(&b1, pair[0]));
    poly_sub(&poly_mul(&at, &at), &poly_mul(&bt, &ct))
}

fn determinant(mut matrix: Vec<Vec<u64>>) -> u64 {
    let mut out = 1;
    for col in 0..matrix.len() {
        let Some(pivot) = (col..matrix.len()).find(|&row| matrix[row][col] != 0) else {
            return 0;
        };
        if pivot != col {
            matrix.swap(pivot, col);
            out = neg(out);
        }
        let value = matrix[col][col];
        out = mul(out, value);
        let scale = inv(value);
        for row in col + 1..matrix.len() {
            let factor = mul(matrix[row][col], scale);
            for j in col..matrix.len() {
                matrix[row][j] = sub(matrix[row][j], mul(factor, matrix[col][j]));
            }
        }
    }
    out
}

fn s5_value(x: u64, y: u64, z: u64) -> u64 {
    let left = pair(x, 0);
    let right = pair(add(y, z), mul(y, z));
    let q4 = quartic(right, TARGET);
    let mut sylvester = vec![vec![0; 6]; 6];
    for shift in 0..2 {
        for i in 0..5 {
            sylvester[shift][shift + i] = q4[4 - i];
        }
    }
    for shift in 0..4 {
        for i in 0..3 {
            sylvester[2 + shift][shift + i] = left[2 - i];
        }
    }
    determinant(sylvester)
}

fn inverse_vandermonde() -> Vec<Vec<u64>> {
    let mut matrix = vec![vec![0; 18]; 9];
    for row in 0..9 {
        for col in 0..9 {
            matrix[row][col] = pow(row as u64, col as u64);
        }
        matrix[row][9 + row] = 1;
    }
    for col in 0..9 {
        let pivot = (col..9).find(|&row| matrix[row][col] != 0).unwrap();
        matrix.swap(col, pivot);
        let scale = inv(matrix[col][col]);
        for j in 0..18 {
            matrix[col][j] = mul(matrix[col][j], scale);
        }
        for row in 0..9 {
            if row == col {
                continue;
            }
            let factor = matrix[row][col];
            for j in 0..18 {
                matrix[row][j] = sub(matrix[row][j], mul(factor, matrix[col][j]));
            }
        }
    }
    (0..9).map(|i| matrix[i][9..].to_vec()).collect()
}

fn index(dims: [usize; 3], i: usize, j: usize, k: usize) -> usize {
    (i * dims[1] + j) * dims[2] + k
}

fn interpolate() -> Vec<u64> {
    let inverse = inverse_vandermonde();
    let mut values = vec![0; 729];
    for x in 0..9 {
        for y in 0..9 {
            for z in 0..9 {
                values[index([9, 9, 9], x, y, z)] = s5_value(x as u64, y as u64, z as u64);
            }
        }
    }
    for axis in 0..3 {
        let old = values.clone();
        for i in 0..9 {
            for j in 0..9 {
                for k in 0..9 {
                    let coordinate = [i, j, k];
                    let degree = coordinate[axis];
                    let mut value = 0;
                    for point in 0..9 {
                        let mut source = coordinate;
                        source[axis] = point;
                        value = add(
                            value,
                            mul(
                                inverse[degree][point],
                                old[index([9, 9, 9], source[0], source[1], source[2])],
                            ),
                        );
                    }
                    values[index([9, 9, 9], i, j, k)] = value;
                }
            }
        }
    }
    values
}

fn choose(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let mut out = 1u64;
    for i in 0..k.min(n - k) {
        out = out * (n - i) as u64 / (i + 1) as u64;
    }
    out
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Tensor {
    dims: [usize; 3],
    mins: [i32; 3],
    data: Vec<u64>,
}

impl Tensor {
    fn zero(dims: [usize; 3], mins: [i32; 3]) -> Self {
        Self {
            dims,
            mins,
            data: vec![0; dims.into_iter().product()],
        }
    }

    fn at(&self, c: [usize; 3]) -> u64 {
        self.data[index(self.dims, c[0], c[1], c[2])]
    }

    fn put_add(&mut self, c: [usize; 3], value: u64) {
        let at = index(self.dims, c[0], c[1], c[2]);
        self.data[at] = add(self.data[at], value);
    }
}

fn laurent_tensor() -> Tensor {
    let ordinary = interpolate();
    let mut out = Tensor::zero([17, 17, 17], [-8, -8, -8]);
    for dx in 0..9 {
        for dy in 0..9 {
            for dz in 0..9 {
                let coefficient = ordinary[index([9, 9, 9], dx, dy, dz)];
                for i in 0..=dx {
                    for j in 0..=dy {
                        for k in 0..=dz {
                            let exponent = [
                                dx as i32 - 2 * i as i32,
                                dy as i32 - 2 * j as i32,
                                dz as i32 - 2 * k as i32,
                            ];
                            let coordinate = [
                                (exponent[0] + 8) as usize,
                                (exponent[1] + 8) as usize,
                                (exponent[2] + 8) as usize,
                            ];
                            out.put_add(
                                coordinate,
                                mul(
                                    coefficient,
                                    mul(choose(dx, i), mul(choose(dy, j), choose(dz, k))),
                                ),
                            );
                        }
                    }
                }
            }
        }
    }
    assert!(out.data.iter().all(|&x| x != 0));
    out
}

fn ordinary_tensor() -> Tensor {
    Tensor {
        dims: [9, 9, 9],
        mins: [0, 0, 0],
        data: interpolate(),
    }
}

fn convolve(left: &Tensor, right: &Tensor) -> (Tensor, u128) {
    let dims = [
        left.dims[0] + right.dims[0] - 1,
        left.dims[1] + right.dims[1] - 1,
        left.dims[2] + right.dims[2] - 1,
    ];
    let mins = [
        left.mins[0] + right.mins[0],
        left.mins[1] + right.mins[1],
        left.mins[2] + right.mins[2],
    ];
    let mut out = Tensor::zero(dims, mins);
    for i in 0..left.dims[0] {
        for j in 0..left.dims[1] {
            for k in 0..left.dims[2] {
                let a = left.at([i, j, k]);
                for x in 0..right.dims[0] {
                    for y in 0..right.dims[1] {
                        for z in 0..right.dims[2] {
                            let at = index(dims, i + x, j + y, k + z);
                            out.data[at] = add(out.data[at], mul(a, right.at([x, y, z])));
                        }
                    }
                }
            }
        }
    }
    (out, left.data.len() as u128 * right.data.len() as u128)
}

fn flip(input: &Tensor, axis: usize) -> Tensor {
    let mut out = input.clone();
    for i in 0..input.dims[0] {
        for j in 0..input.dims[1] {
            for k in 0..input.dims[2] {
                let c = [i, j, k];
                let exponent = input.mins[axis] + c[axis] as i32;
                if exponent.rem_euclid(2) == 1 {
                    let at = index(input.dims, i, j, k);
                    out.data[at] = neg(out.data[at]);
                }
            }
        }
    }
    out
}

fn descend_even(input: &Tensor, axis: usize) -> Tensor {
    let min_exp = input.mins[axis];
    let max_exp = min_exp + input.dims[axis] as i32 - 1;
    assert_eq!(min_exp.rem_euclid(2), 0);
    assert_eq!(max_exp.rem_euclid(2), 0);
    let mut dims = input.dims;
    dims[axis] = ((max_exp - min_exp) / 2 + 1) as usize;
    let mut mins = input.mins;
    mins[axis] /= 2;
    let mut out = Tensor::zero(dims, mins);
    for i in 0..input.dims[0] {
        for j in 0..input.dims[1] {
            for k in 0..input.dims[2] {
                let c = [i, j, k];
                let exponent = input.mins[axis] + c[axis] as i32;
                let value = input.at(c);
                if exponent.rem_euclid(2) == 1 {
                    assert_eq!(value, 0);
                    continue;
                }
                let mut target = c;
                target[axis] = ((exponent / 2) - mins[axis]) as usize;
                out.put_add(target, value);
            }
        }
    }
    out
}

fn split_parity(input: &Tensor, axis: usize) -> (Tensor, Tensor) {
    let min_exp = input.mins[axis];
    let max_exp = min_exp + input.dims[axis] as i32 - 1;
    let even_min = (min_exp..=max_exp).find(|e| e.rem_euclid(2) == 0).unwrap() / 2;
    let even_max = (min_exp..=max_exp)
        .rev()
        .find(|e| e.rem_euclid(2) == 0)
        .unwrap()
        / 2;
    let odd_first = (min_exp..=max_exp).find(|e| e.rem_euclid(2) == 1).unwrap();
    let odd_last = (min_exp..=max_exp)
        .rev()
        .find(|e| e.rem_euclid(2) == 1)
        .unwrap();
    let odd_min = (odd_first - 1) / 2;
    let odd_max = (odd_last - 1) / 2;
    let mut even_dims = input.dims;
    even_dims[axis] = (even_max - even_min + 1) as usize;
    let mut odd_dims = input.dims;
    odd_dims[axis] = (odd_max - odd_min + 1) as usize;
    let mut even_mins = input.mins;
    even_mins[axis] = even_min;
    let mut odd_mins = input.mins;
    odd_mins[axis] = odd_min;
    let mut even = Tensor::zero(even_dims, even_mins);
    let mut odd = Tensor::zero(odd_dims, odd_mins);
    for i in 0..input.dims[0] {
        for j in 0..input.dims[1] {
            for k in 0..input.dims[2] {
                let c = [i, j, k];
                let exponent = input.mins[axis] + c[axis] as i32;
                let (target, new_exp) = if exponent.rem_euclid(2) == 0 {
                    (&mut even, exponent / 2)
                } else {
                    (&mut odd, (exponent - 1) / 2)
                };
                let mut tc = c;
                tc[axis] = (new_exp - target.mins[axis]) as usize;
                target.put_add(tc, input.at(c));
            }
        }
    }
    (even, odd)
}

fn subtract_shifted(mut left: Tensor, right: &Tensor, axis: usize) -> Tensor {
    for i in 0..right.dims[0] {
        for j in 0..right.dims[1] {
            for k in 0..right.dims[2] {
                let c = [i, j, k];
                let mut exponent = [
                    right.mins[0] + i as i32,
                    right.mins[1] + j as i32,
                    right.mins[2] + k as i32,
                ];
                exponent[axis] += 1;
                let target = [
                    (exponent[0] - left.mins[0]) as usize,
                    (exponent[1] - left.mins[1]) as usize,
                    (exponent[2] - left.mins[2]) as usize,
                ];
                let at = index(left.dims, target[0], target[1], target[2]);
                left.data[at] = sub(left.data[at], right.at(c));
            }
        }
    }
    left
}

fn parity_norm(input: &Tensor, axis: usize) -> (Tensor, u128) {
    let (even, odd) = split_parity(input, axis);
    let (even_square, a) = convolve(&even, &even);
    let (odd_square, b) = convolve(&odd, &odd);
    (subtract_shifted(even_square, &odd_square, axis), a + b)
}

fn paired(input: &Tensor) -> (Tensor, u128) {
    let (first, a) = convolve(input, &flip(input, 0));
    let first = descend_even(&first, 0);
    let (second, b) = convolve(&first, &flip(&first, 1));
    (descend_even(&second, 1), a + b)
}

fn fused(input: &Tensor) -> (Tensor, u128) {
    let (first, a) = parity_norm(input, 0);
    let (second, b) = parity_norm(&first, 1);
    (second, a + b)
}

fn translate_plus_two(input: &Tensor, axis: usize) -> (Tensor, u128) {
    assert_eq!(input.mins[axis], 0);
    let mut out = Tensor::zero(input.dims, input.mins);
    let mut products = 0;
    for i in 0..input.dims[0] {
        for j in 0..input.dims[1] {
            for k in 0..input.dims[2] {
                let base = [i, j, k];
                if base[axis] != 0 {
                    continue;
                }
                let mut high = base;
                high[axis] = input.dims[axis] - 1;
                let mut accumulator = vec![input.at(high)];
                for degree in (0..input.dims[axis] - 1).rev() {
                    let mut next = vec![0; accumulator.len() + 1];
                    for (power, &coefficient) in accumulator.iter().enumerate() {
                        next[power] = add(next[power], mul(2, coefficient));
                        next[power + 1] = add(next[power + 1], coefficient);
                        products += 1;
                    }
                    let mut source = base;
                    source[axis] = degree;
                    next[0] = add(next[0], input.at(source));
                    accumulator = next;
                }
                for (degree, coefficient) in accumulator.into_iter().enumerate() {
                    let mut target = base;
                    target[axis] = degree;
                    out.put_add(target, coefficient);
                }
            }
        }
    }
    (out, products)
}

fn dickson_form(input: &Tensor, paired_arm: bool) -> (Tensor, u128) {
    let (norm, mut products) = if paired_arm {
        paired(input)
    } else {
        fused(input)
    };
    let (shifted_u, first) = translate_plus_two(&norm, 0);
    let (shifted_v, second) = translate_plus_two(&shifted_u, 1);
    products += first + second;
    (shifted_v, products)
}

fn digest(tensor: &Tensor) -> u128 {
    let mut h = 0x6a09_e667_f3bc_c909_bb67_ae85_84ca_a73bu128;
    for value in tensor
        .dims
        .into_iter()
        .map(|x| x as u64)
        .chain(tensor.mins.into_iter().map(|x| x as u64))
        .chain(tensor.data.iter().copied())
    {
        h = (h.rotate_left(17) ^ value as u128)
            .wrapping_mul(0x9e37_79b9_7f4a_7c15_f39c_c060_5ced_c835);
    }
    h
}

fn median(mut values: Vec<u128>) -> u128 {
    values.sort_unstable();
    values[values.len() / 2]
}

fn run_laurent() {
    let input = laurent_tensor();
    let mut paired_times = Vec::new();
    let mut fused_times = Vec::new();
    let mut expected = None;
    let mut paired_count = 0;
    let mut fused_count = 0;
    for rep in 0..REPS {
        let order = [rep % 2 == 0, rep % 2 != 0];
        for run_paired in order {
            let start = Instant::now();
            let (out, count) = if run_paired {
                paired(&input)
            } else {
                fused(&input)
            };
            let elapsed = start.elapsed().as_nanos();
            if let Some(ref prior) = expected {
                assert_eq!(&out, prior);
            } else {
                expected = Some(out.clone());
            }
            if run_paired {
                paired_times.push(elapsed);
                paired_count = count;
            } else {
                fused_times.push(elapsed);
                fused_count = count;
            }
        }
    }
    let output = expected.unwrap();
    assert_eq!(input.dims, [17, 17, 17]);
    assert_eq!(output.dims, [33, 33, 65]);
    assert_eq!(paired_count, 366_868_738);
    assert_eq!(fused_count, 183_633_490);
    let paired_ns = median(paired_times);
    let fused_ns = median(fused_times);
    println!(
        "META schema=pplus-s5-nonlinear-orbit-v1 role=candidate p={P} target={TARGET} fixed=0 reps={REPS} seed_manifest=null s3_oracle=0 pair_enumeration=0 root_grid=0 cross_target_cache=0 zkp=0 proof_model=public_replay"
    );
    println!(
        "INPUT dims=17,17,17 scalars={} digest={:032x}",
        input.data.len(),
        digest(&input)
    );
    println!(
        "OUTPUT dims=33,33,65 scalars={} digest={:032x} coefficient_match=1",
        output.data.len(),
        digest(&output)
    );
    println!(
        "COST paired_mul={paired_count} fused_mul={fused_count} exact_ratio={:.9} paired_median_ns={paired_ns} fused_median_ns={fused_ns} runtime_ratio={:.9}",
        paired_count as f64 / fused_count as f64,
        paired_ns as f64 / fused_ns as f64
    );
    println!(
        "RECURRENCE widths=2Lu-1,2Lv-1,4Lw-3 finite_state_ratio={:.9} asymptotic_state_factor=16 selector_complete=0 algorithm_pass=0 m7_admitted=0",
        output.data.len() as f64 / input.data.len() as f64
    );
    println!(
        "VERDICT label=NONLINEAR_ORBIT_STATE16_STOP_WITH_COMPONENT_ADVANTAGE exact_component_advantage=1 wall_clock_advantage={} algorithm_pass=0",
        usize::from(paired_ns > fused_ns)
    );
}

fn run_dickson() {
    let input = ordinary_tensor();
    let mut paired_times = Vec::new();
    let mut fused_times = Vec::new();
    let mut expected = None;
    let mut paired_count = 0;
    let mut fused_count = 0;
    for rep in 0..REPS {
        let order = [rep % 2 == 0, rep % 2 != 0];
        for run_paired in order {
            let start = Instant::now();
            let (out, count) = dickson_form(&input, run_paired);
            let elapsed = start.elapsed().as_nanos();
            if let Some(ref prior) = expected {
                assert_eq!(&out, prior);
            } else {
                expected = Some(out.clone());
            }
            if run_paired {
                paired_times.push(elapsed);
                paired_count = count;
            } else {
                fused_times.push(elapsed);
                fused_count = count;
            }
        }
    }
    let output = expected.unwrap();
    assert_eq!(input.dims, [9, 9, 9]);
    assert_eq!(output.dims, [17, 17, 33]);
    assert_eq!(paired_count, 7_449_234);
    assert_eq!(fused_count, 3_815_898);
    let paired_ns = median(paired_times);
    let fused_ns = median(fused_times);
    println!(
        "META schema=pplus-s5-dickson-basis-v2 role=candidate p={P} target={TARGET} fixed=0 reps={REPS} custody_mode=git_only_owner_override_20261202 registered=0 checkpoint_s3_admitted=0 seed_manifest=null s3_oracle=0 pair_enumeration=0 root_grid=0 cross_target_cache=0 zkp=0 proof_model=public_replay"
    );
    println!(
        "INPUT basis=ordinary dims=9,9,9 scalars={} digest={:032x}",
        input.data.len(),
        digest(&input)
    );
    println!(
        "OUTPUT basis=dickson dims=17,17,33 scalars={} digest={:032x} coefficient_match=1 translation=U_to_D2_plus_2",
        output.data.len(),
        digest(&output)
    );
    println!(
        "COST paired_norm_mul=7296642 fused_norm_mul=3663306 translation_mul=152592 paired_total_mul={paired_count} fused_total_mul={fused_count} laurent_fused_mul=183633490 paired_ratio={:.9} representation_ratio={:.9} paired_median_ns={paired_ns} fused_median_ns={fused_ns} runtime_ratio={:.9}",
        paired_count as f64 / fused_count as f64,
        183_633_490f64 / fused_count as f64,
        paired_ns as f64 / fused_ns as f64
    );
    println!(
        "RECURRENCE widths=2Lx-1,2Ly-1,4Lz-3 finite_state_ratio={:.9} asymptotic_state_factor=16 selector_complete=0 algorithm_pass=0 m7_admitted=0",
        output.data.len() as f64 / input.data.len() as f64
    );
    println!(
        "VERDICT label=DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE exact_component_advantage=1 wall_clock_advantage={} algorithm_pass=0",
        usize::from(paired_ns > fused_ns)
    );
}

fn main() {
    match env::args().nth(1).as_deref() {
        None | Some("--laurent") => run_laurent(),
        Some("--dickson") => run_dickson(),
        Some(_) => {
            eprintln!("usage: nonlinear-orbit-candidate [--laurent|--dickson]");
            process::exit(2);
        }
    }
}
