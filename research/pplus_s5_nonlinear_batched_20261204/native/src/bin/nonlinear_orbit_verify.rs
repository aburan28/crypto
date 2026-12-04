use std::env;
use std::fs;

const MODULUS: u64 = 2_147_483_647;
const CURVE_A: u64 = 2_147_483_644;
const CURVE_B: u64 = 21;
const TARGET_X: u64 = 1_391_443_431;

fn plus(a: u64, b: u64) -> u64 {
    let mut x = a + b;
    x = (x & MODULUS) + (x >> 31);
    if x >= MODULUS { x - MODULUS } else { x }
}
fn opposite(a: u64) -> u64 {
    if a == 0 { 0 } else { MODULUS - a }
}
fn minus(a: u64, b: u64) -> u64 {
    plus(a, opposite(b))
}
fn product(a: u64, b: u64) -> u64 {
    let x = a * b;
    let mut y = (x & MODULUS) + (x >> 31);
    y = (y & MODULUS) + (y >> 31);
    if y >= MODULUS { y - MODULUS } else { y }
}
fn power(mut a: u64, mut e: u64) -> u64 {
    let mut o = 1;
    while e != 0 {
        if e & 1 != 0 {
            o = product(o, a);
        }
        a = product(a, a);
        e >>= 1;
    }
    o
}
fn reciprocal(a: u64) -> u64 {
    assert_ne!(a, 0);
    power(a, MODULUS - 2)
}

fn pair_coefficients(s: u64, q: u64) -> [u64; 3] {
    [
        minus(
            product(minus(q, CURVE_A), minus(q, CURVE_A)),
            product(product(4, CURVE_B), s),
        ),
        opposite(product(
            2,
            plus(product(s, plus(q, CURVE_A)), product(2, CURVE_B)),
        )),
        minus(product(s, s), product(4, q)),
    ]
}
fn subtract_polys(a: &[u64], b: &[u64]) -> Vec<u64> {
    (0..a.len().max(b.len()))
        .map(|i| minus(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0)))
        .collect()
}
fn scale_poly(a: &[u64], c: u64) -> Vec<u64> {
    a.iter().map(|&x| product(x, c)).collect()
}
fn multiply_polys(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut o = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            o[i + j] = plus(o[i + j], product(x, y));
        }
    }
    o
}
fn fourth_coefficients(pair: [u64; 3], r: u64) -> Vec<u64> {
    let r2 = product(r, r);
    let b2 = vec![r2, opposite(product(2, r)), 1];
    let b1 = vec![
        opposite(product(2, plus(product(CURVE_A, r), product(2, CURVE_B)))),
        opposite(product(2, plus(r2, CURVE_A))),
        opposite(product(2, r)),
    ];
    let b0 = vec![
        minus(product(CURVE_A, CURVE_A), product(product(4, CURVE_B), r)),
        opposite(plus(product(product(2, CURVE_A), r), product(4, CURVE_B))),
        r2,
    ];
    let x = subtract_polys(&scale_poly(&b0, pair[2]), &scale_poly(&b2, pair[0]));
    let y = subtract_polys(&scale_poly(&b1, pair[2]), &scale_poly(&b2, pair[1]));
    let z = subtract_polys(&scale_poly(&b0, pair[1]), &scale_poly(&b1, pair[0]));
    subtract_polys(&multiply_polys(&x, &x), &multiply_polys(&y, &z))
}
fn determinant_permutations(matrix: &[Vec<u64>]) -> u64 {
    fn visit(row: usize, used: u32, value: u64, matrix: &[Vec<u64>], out: &mut u64) {
        if row == matrix.len() {
            *out = plus(*out, value);
            return;
        }
        for col in 0..matrix.len() {
            if used & (1 << col) != 0 {
                continue;
            }
            let mut term = product(value, matrix[row][col]);
            if (used >> (col + 1)).count_ones() & 1 != 0 {
                term = opposite(term);
            }
            visit(row + 1, used | (1 << col), term, matrix, out);
        }
    }
    let mut out = 0;
    visit(0, 0, 1, matrix, &mut out);
    out
}
fn evaluate_s5(x: u64, y: u64, z: u64) -> u64 {
    let left = pair_coefficients(x, 0);
    let right = pair_coefficients(plus(y, z), product(y, z));
    let q = fourth_coefficients(right, TARGET_X);
    let mut matrix = vec![vec![0; 6]; 6];
    for shift in 0..2 {
        for i in 0..5 {
            matrix[shift][shift + i] = q[4 - i];
        }
    }
    for shift in 0..4 {
        for i in 0..3 {
            matrix[2 + shift][shift + i] = left[2 - i];
        }
    }
    determinant_permutations(&matrix)
}

fn position(d: [usize; 3], i: usize, j: usize, k: usize) -> usize {
    (i * d[1] + j) * d[2] + k
}
fn inverse_vandermonde() -> Vec<Vec<u64>> {
    let mut a = vec![vec![0; 18]; 9];
    for r in 0..9 {
        for c in 0..9 {
            a[r][c] = power(r as u64, c as u64);
        }
        a[r][9 + r] = 1;
    }
    for c in 0..9 {
        let p = (c..9).find(|&r| a[r][c] != 0).unwrap();
        a.swap(c, p);
        let s = reciprocal(a[c][c]);
        for j in 0..18 {
            a[c][j] = product(a[c][j], s);
        }
        for r in 0..9 {
            if r == c {
                continue;
            }
            let f = a[r][c];
            for j in 0..18 {
                a[r][j] = minus(a[r][j], product(f, a[c][j]));
            }
        }
    }
    (0..9).map(|i| a[i][9..].to_vec()).collect()
}
fn coefficients() -> Vec<u64> {
    let inverse = inverse_vandermonde();
    let mut values = vec![0; 729];
    for x in 0..9 {
        for y in 0..9 {
            for z in 0..9 {
                values[position([9, 9, 9], x, y, z)] = evaluate_s5(x as u64, y as u64, z as u64);
            }
        }
    }
    for axis in 0..3 {
        let old = values.clone();
        for i in 0..9 {
            for j in 0..9 {
                for k in 0..9 {
                    let c = [i, j, k];
                    let mut v = 0;
                    for point in 0..9 {
                        let mut s = c;
                        s[axis] = point;
                        v = plus(
                            v,
                            product(
                                inverse[c[axis]][point],
                                old[position([9, 9, 9], s[0], s[1], s[2])],
                            ),
                        );
                    }
                    values[position([9, 9, 9], i, j, k)] = v;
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
    let mut o = 1;
    for i in 0..k.min(n - k) {
        o = o * (n - i) as u64 / (i + 1) as u64;
    }
    o
}

#[derive(Clone, PartialEq, Eq)]
struct Dense {
    dims: [usize; 3],
    mins: [i32; 3],
    data: Vec<u64>,
}
impl Dense {
    fn zero(dims: [usize; 3], mins: [i32; 3]) -> Self {
        Self {
            dims,
            mins,
            data: vec![0; dims.into_iter().product()],
        }
    }
    fn get(&self, c: [usize; 3]) -> u64 {
        self.data[position(self.dims, c[0], c[1], c[2])]
    }
    fn add_at(&mut self, c: [usize; 3], v: u64) {
        let i = position(self.dims, c[0], c[1], c[2]);
        self.data[i] = plus(self.data[i], v);
    }
}
fn actual_tensor() -> Dense {
    let ordinary = coefficients();
    let mut out = Dense::zero([17, 17, 17], [-8, -8, -8]);
    for dx in 0..9 {
        for dy in 0..9 {
            for dz in 0..9 {
                let c = ordinary[position([9, 9, 9], dx, dy, dz)];
                for i in 0..=dx {
                    for j in 0..=dy {
                        for k in 0..=dz {
                            let e = [
                                dx as i32 - 2 * i as i32,
                                dy as i32 - 2 * j as i32,
                                dz as i32 - 2 * k as i32,
                            ];
                            out.add_at(
                                [
                                    (e[0] + 8) as usize,
                                    (e[1] + 8) as usize,
                                    (e[2] + 8) as usize,
                                ],
                                product(
                                    c,
                                    product(choose(dx, i), product(choose(dy, j), choose(dz, k))),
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

fn ordinary_tensor() -> Dense {
    Dense {
        dims: [9, 9, 9],
        mins: [0, 0, 0],
        data: coefficients(),
    }
}
fn convolution(a: &Dense, b: &Dense) -> Dense {
    let dims = [
        a.dims[0] + b.dims[0] - 1,
        a.dims[1] + b.dims[1] - 1,
        a.dims[2] + b.dims[2] - 1,
    ];
    let mins = [
        a.mins[0] + b.mins[0],
        a.mins[1] + b.mins[1],
        a.mins[2] + b.mins[2],
    ];
    let mut out = Dense::zero(dims, mins);
    for i in 0..a.dims[0] {
        for j in 0..a.dims[1] {
            for k in 0..a.dims[2] {
                let x = a.get([i, j, k]);
                for p in 0..b.dims[0] {
                    for q in 0..b.dims[1] {
                        for r in 0..b.dims[2] {
                            let at = position(dims, i + p, j + q, k + r);
                            out.data[at] = plus(out.data[at], product(x, b.get([p, q, r])));
                        }
                    }
                }
            }
        }
    }
    out
}
fn split(input: &Dense, axis: usize) -> (Dense, Dense) {
    let lo = input.mins[axis];
    let hi = lo + input.dims[axis] as i32 - 1;
    let elo = (lo..=hi).find(|x| x.rem_euclid(2) == 0).unwrap() / 2;
    let ehi = (lo..=hi).rev().find(|x| x.rem_euclid(2) == 0).unwrap() / 2;
    let of = (lo..=hi).find(|x| x.rem_euclid(2) == 1).unwrap();
    let ol = (lo..=hi).rev().find(|x| x.rem_euclid(2) == 1).unwrap();
    let olo = (of - 1) / 2;
    let ohi = (ol - 1) / 2;
    let mut ed = input.dims;
    ed[axis] = (ehi - elo + 1) as usize;
    let mut od = input.dims;
    od[axis] = (ohi - olo + 1) as usize;
    let mut em = input.mins;
    em[axis] = elo;
    let mut om = input.mins;
    om[axis] = olo;
    let mut even = Dense::zero(ed, em);
    let mut odd = Dense::zero(od, om);
    for i in 0..input.dims[0] {
        for j in 0..input.dims[1] {
            for k in 0..input.dims[2] {
                let c = [i, j, k];
                let e = input.mins[axis] + c[axis] as i32;
                let (t, n) = if e.rem_euclid(2) == 0 {
                    (&mut even, e / 2)
                } else {
                    (&mut odd, (e - 1) / 2)
                };
                let mut d = c;
                d[axis] = (n - t.mins[axis]) as usize;
                t.add_at(d, input.get(c));
            }
        }
    }
    (even, odd)
}
fn subtract_shift(mut a: Dense, b: &Dense, axis: usize) -> Dense {
    for i in 0..b.dims[0] {
        for j in 0..b.dims[1] {
            for k in 0..b.dims[2] {
                let mut e = [
                    b.mins[0] + i as i32,
                    b.mins[1] + j as i32,
                    b.mins[2] + k as i32,
                ];
                e[axis] += 1;
                let c = [
                    (e[0] - a.mins[0]) as usize,
                    (e[1] - a.mins[1]) as usize,
                    (e[2] - a.mins[2]) as usize,
                ];
                let at = position(a.dims, c[0], c[1], c[2]);
                a.data[at] = minus(a.data[at], b.get([i, j, k]));
            }
        }
    }
    a
}
fn norm(input: &Dense, axis: usize) -> Dense {
    let (e, o) = split(input, axis);
    let es = convolution(&e, &e);
    let os = convolution(&o, &o);
    subtract_shift(es, &os, axis)
}
fn fused(input: &Dense) -> Dense {
    norm(&norm(input, 0), 1)
}

fn translate_plus_two(input: &Dense, axis: usize) -> Dense {
    assert_eq!(input.mins[axis], 0);
    let mut out = Dense::zero(input.dims, input.mins);
    for i in 0..input.dims[0] {
        for j in 0..input.dims[1] {
            for k in 0..input.dims[2] {
                let base = [i, j, k];
                if base[axis] != 0 {
                    continue;
                }
                let mut high = base;
                high[axis] = input.dims[axis] - 1;
                let mut accumulator = vec![input.get(high)];
                for degree in (0..input.dims[axis] - 1).rev() {
                    let mut next = vec![0; accumulator.len() + 1];
                    for (power, &coefficient) in accumulator.iter().enumerate() {
                        next[power] = plus(next[power], product(2, coefficient));
                        next[power + 1] = plus(next[power + 1], coefficient);
                    }
                    let mut source = base;
                    source[axis] = degree;
                    next[0] = plus(next[0], input.get(source));
                    accumulator = next;
                }
                for (degree, coefficient) in accumulator.into_iter().enumerate() {
                    let mut target = base;
                    target[axis] = degree;
                    out.add_at(target, coefficient);
                }
            }
        }
    }
    out
}

fn dickson_fused(input: &Dense) -> Dense {
    let norm = fused(input);
    translate_plus_two(&translate_plus_two(&norm, 0), 1)
}
fn digest(t: &Dense) -> u128 {
    let mut h = 0x6a09_e667_f3bc_c909_bb67_ae85_84ca_a73bu128;
    for v in t
        .dims
        .into_iter()
        .map(|x| x as u64)
        .chain(t.mins.into_iter().map(|x| x as u64))
        .chain(t.data.iter().copied())
    {
        h = (h.rotate_left(17) ^ v as u128).wrapping_mul(0x9e37_79b9_7f4a_7c15_f39c_c060_5ced_c835);
    }
    h
}
fn evaluate(t: &Dense, points: [u64; 3]) -> u64 {
    let mut sum = 0;
    for i in 0..t.dims[0] {
        for j in 0..t.dims[1] {
            for k in 0..t.dims[2] {
                let e = [
                    t.mins[0] + i as i32,
                    t.mins[1] + j as i32,
                    t.mins[2] + k as i32,
                ];
                let mut term = t.get([i, j, k]);
                for axis in 0..3 {
                    let p = if e[axis] >= 0 {
                        power(points[axis], e[axis] as u64)
                    } else {
                        power(reciprocal(points[axis]), (-e[axis]) as u64)
                    };
                    term = product(term, p);
                }
                sum = plus(sum, term);
            }
        }
    }
    sum
}
fn field<'a>(line: &'a str, key: &str) -> &'a str {
    line.split_whitespace()
        .find_map(|token| token.strip_prefix(&format!("{key}=")))
        .unwrap_or_else(|| panic!("missing {key}"))
}

fn validate_transcript(
    transcript: &str,
    input_digest: u128,
    output_digest: u128,
) -> Result<(), String> {
    let find = |prefix: &str| {
        transcript
            .lines()
            .find(|line| line.starts_with(prefix))
            .ok_or_else(|| format!("missing {prefix}"))
    };
    let meta = find("META ")?;
    let input = find("INPUT ")?;
    let output = find("OUTPUT ")?;
    let cost = find("COST ")?;
    let recurrence = find("RECURRENCE ")?;
    let verdict = find("VERDICT ")?;

    let expect = |line: &str, key: &str, value: &str| {
        let actual = field(line, key);
        if actual == value {
            Ok(())
        } else {
            Err(format!("{key}: expected {value}, found {actual}"))
        }
    };
    expect(meta, "schema", "pplus-s5-nonlinear-orbit-v1")?;
    expect(meta, "role", "candidate")?;
    expect(meta, "p", "2147483647")?;
    expect(meta, "target", "1391443431")?;
    expect(meta, "fixed", "0")?;
    expect(meta, "seed_manifest", "null")?;
    expect(meta, "s3_oracle", "0")?;
    expect(meta, "pair_enumeration", "0")?;
    expect(meta, "root_grid", "0")?;
    expect(meta, "cross_target_cache", "0")?;
    expect(meta, "zkp", "0")?;
    expect(meta, "proof_model", "public_replay")?;
    expect(input, "dims", "17,17,17")?;
    expect(input, "scalars", "4913")?;
    expect(input, "digest", &format!("{input_digest:032x}"))?;
    expect(output, "dims", "33,33,65")?;
    expect(output, "scalars", "70785")?;
    expect(output, "digest", &format!("{output_digest:032x}"))?;
    expect(output, "coefficient_match", "1")?;
    expect(cost, "paired_mul", "366868738")?;
    expect(cost, "fused_mul", "183633490")?;
    expect(recurrence, "asymptotic_state_factor", "16")?;
    expect(recurrence, "selector_complete", "0")?;
    expect(recurrence, "algorithm_pass", "0")?;
    expect(recurrence, "m7_admitted", "0")?;
    expect(
        verdict,
        "label",
        "NONLINEAR_ORBIT_STATE16_STOP_WITH_COMPONENT_ADVANTAGE",
    )?;
    expect(verdict, "exact_component_advantage", "1")?;
    expect(verdict, "algorithm_pass", "0")?;
    Ok(())
}

fn validate_dickson_transcript(
    transcript: &str,
    input_digest: u128,
    output_digest: u128,
) -> Result<(), String> {
    let find = |prefix: &str| {
        transcript
            .lines()
            .find(|line| line.starts_with(prefix))
            .ok_or_else(|| format!("missing {prefix}"))
    };
    let meta = find("META ")?;
    let input = find("INPUT ")?;
    let output = find("OUTPUT ")?;
    let cost = find("COST ")?;
    let recurrence = find("RECURRENCE ")?;
    let verdict = find("VERDICT ")?;
    let expect = |line: &str, key: &str, value: &str| {
        let actual = field(line, key);
        if actual == value {
            Ok(())
        } else {
            Err(format!("{key}: expected {value}, found {actual}"))
        }
    };
    expect(meta, "schema", "pplus-s5-dickson-basis-v2")?;
    expect(meta, "role", "candidate")?;
    expect(meta, "p", "2147483647")?;
    expect(meta, "target", "1391443431")?;
    expect(meta, "fixed", "0")?;
    expect(meta, "custody_mode", "git_only_owner_override_20261202")?;
    expect(meta, "registered", "0")?;
    expect(meta, "checkpoint_s3_admitted", "0")?;
    expect(meta, "seed_manifest", "null")?;
    expect(meta, "s3_oracle", "0")?;
    expect(meta, "pair_enumeration", "0")?;
    expect(meta, "root_grid", "0")?;
    expect(meta, "cross_target_cache", "0")?;
    expect(meta, "zkp", "0")?;
    expect(meta, "proof_model", "public_replay")?;
    expect(input, "basis", "ordinary")?;
    expect(input, "dims", "9,9,9")?;
    expect(input, "scalars", "729")?;
    expect(input, "digest", &format!("{input_digest:032x}"))?;
    expect(output, "basis", "dickson")?;
    expect(output, "dims", "17,17,33")?;
    expect(output, "scalars", "9537")?;
    expect(output, "digest", &format!("{output_digest:032x}"))?;
    expect(output, "coefficient_match", "1")?;
    expect(output, "translation", "U_to_D2_plus_2")?;
    expect(cost, "paired_norm_mul", "7296642")?;
    expect(cost, "fused_norm_mul", "3663306")?;
    expect(cost, "translation_mul", "152592")?;
    expect(cost, "paired_total_mul", "7449234")?;
    expect(cost, "fused_total_mul", "3815898")?;
    expect(cost, "laurent_fused_mul", "183633490")?;
    expect(recurrence, "asymptotic_state_factor", "16")?;
    expect(recurrence, "selector_complete", "0")?;
    expect(recurrence, "algorithm_pass", "0")?;
    expect(recurrence, "m7_admitted", "0")?;
    expect(
        verdict,
        "label",
        "DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE",
    )?;
    expect(verdict, "exact_component_advantage", "1")?;
    expect(verdict, "algorithm_pass", "0")?;
    Ok(())
}

fn verify_laurent(transcript: &str) {
    let input = actual_tensor();
    let output = fused(&input);
    assert_eq!(output.dims, [33, 33, 65]);
    validate_transcript(&transcript, digest(&input), digest(&output))
        .expect("candidate transcript");
    let controls = [[2, 3, 5], [7, 11, 13], [17, 19, 23]];
    for p in controls {
        let x = [
            plus(p[0], reciprocal(p[0])),
            plus(p[1], reciprocal(p[1])),
            plus(p[2], reciprocal(p[2])),
        ];
        assert_eq!(evaluate(&input, p), evaluate_s5(x[0], x[1], x[2]));
        let mut orbit = 1;
        for su in [p[0], opposite(p[0])] {
            for sv in [p[1], opposite(p[1])] {
                orbit = product(orbit, evaluate(&input, [su, sv, p[2]]));
            }
        }
        assert_eq!(
            evaluate(&output, [product(p[0], p[0]), product(p[1], p[1]), p[2]]),
            orbit
        );
    }
    let mut corrupted = transcript.to_string();
    let needle = "coefficient_match=1";
    let at = corrupted.find(needle).unwrap();
    corrupted.replace_range(at..at + needle.len(), "coefficient_match=0");
    assert!(validate_transcript(&corrupted, digest(&input), digest(&output)).is_err());
    println!(
        "VERIFIED schema=pplus-s5-nonlinear-orbit-v1 controls=3 determinant_method=permutation candidate_shared_module=0 input_match=1 output_match=1 evaluation_match=1 exact_cost_match=1 corruption_rejected=1 verdict=NONLINEAR_ORBIT_STATE16_STOP_WITH_COMPONENT_ADVANTAGE"
    );
}

fn verify_dickson(transcript: &str) {
    let input = ordinary_tensor();
    let output = dickson_fused(&input);
    assert_eq!(output.dims, [17, 17, 33]);
    validate_dickson_transcript(transcript, digest(&input), digest(&output))
        .expect("Dickson candidate transcript");
    let controls = [[2, 3, 5], [7, 11, 13], [17, 19, 23]];
    for point in controls {
        assert_eq!(
            evaluate(&input, point),
            evaluate_s5(point[0], point[1], point[2])
        );
        let mut orbit = 1;
        for x in [point[0], opposite(point[0])] {
            for y in [point[1], opposite(point[1])] {
                orbit = product(orbit, evaluate(&input, [x, y, point[2]]));
            }
        }
        let dickson = [
            minus(product(point[0], point[0]), 2),
            minus(product(point[1], point[1]), 2),
            point[2],
        ];
        assert_eq!(evaluate(&output, dickson), orbit);
    }
    let mut corrupted = transcript.to_string();
    let needle = "coefficient_match=1";
    let at = corrupted.find(needle).unwrap();
    corrupted.replace_range(at..at + needle.len(), "coefficient_match=0");
    assert!(validate_dickson_transcript(&corrupted, digest(&input), digest(&output)).is_err());
    println!(
        "VERIFIED schema=pplus-s5-dickson-basis-v2 controls=3 determinant_method=permutation candidate_shared_module=0 input_match=1 output_match=1 dickson_translation_match=1 evaluation_match=1 exact_cost_match=1 corruption_rejected=1 verdict=DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE"
    );
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 2, "usage: nonlinear-orbit-verify CANDIDATE.txt");
    let transcript = fs::read_to_string(&args[1]).expect("read transcript");
    if transcript.contains("schema=pplus-s5-dickson-basis-v2") {
        verify_dickson(&transcript);
    } else {
        verify_laurent(&transcript);
    }
}

#[cfg(test)]
mod tests {
    use super::{validate_dickson_transcript, validate_transcript};

    const VALID: &str = "META schema=pplus-s5-nonlinear-orbit-v1 role=candidate p=2147483647 target=1391443431 fixed=0 reps=3 seed_manifest=null s3_oracle=0 pair_enumeration=0 root_grid=0 cross_target_cache=0 zkp=0 proof_model=public_replay\n\
INPUT dims=17,17,17 scalars=4913 digest=00000000000000000000000000000001\n\
OUTPUT dims=33,33,65 scalars=70785 digest=00000000000000000000000000000002 coefficient_match=1\n\
COST paired_mul=366868738 fused_mul=183633490 exact_ratio=1.0 paired_median_ns=2 fused_median_ns=1 runtime_ratio=2.0\n\
RECURRENCE widths=2Lu-1,2Lv-1,4Lw-3 finite_state_ratio=1.0 asymptotic_state_factor=16 selector_complete=0 algorithm_pass=0 m7_admitted=0\n\
VERDICT label=NONLINEAR_ORBIT_STATE16_STOP_WITH_COMPONENT_ADVANTAGE exact_component_advantage=1 wall_clock_advantage=1 algorithm_pass=0\n";

    const DICKSON_VALID: &str = "META schema=pplus-s5-dickson-basis-v2 role=candidate p=2147483647 target=1391443431 fixed=0 reps=3 custody_mode=git_only_owner_override_20261202 registered=0 checkpoint_s3_admitted=0 seed_manifest=null s3_oracle=0 pair_enumeration=0 root_grid=0 cross_target_cache=0 zkp=0 proof_model=public_replay\n\
INPUT basis=ordinary dims=9,9,9 scalars=729 digest=00000000000000000000000000000001\n\
OUTPUT basis=dickson dims=17,17,33 scalars=9537 digest=00000000000000000000000000000002 coefficient_match=1 translation=U_to_D2_plus_2\n\
COST paired_norm_mul=7296642 fused_norm_mul=3663306 translation_mul=152592 paired_total_mul=7449234 fused_total_mul=3815898 laurent_fused_mul=183633490 paired_ratio=1.0 representation_ratio=1.0 paired_median_ns=2 fused_median_ns=1 runtime_ratio=2.0\n\
RECURRENCE widths=2Lx-1,2Ly-1,4Lz-3 finite_state_ratio=1.0 asymptotic_state_factor=16 selector_complete=0 algorithm_pass=0 m7_admitted=0\n\
VERDICT label=DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE exact_component_advantage=1 wall_clock_advantage=1 algorithm_pass=0\n";

    #[test]
    fn transcript_contract_accepts_exact_fixture() {
        validate_transcript(VALID, 1, 2).unwrap();
    }

    #[test]
    fn transcript_contract_rejects_claim_mutation() {
        let corrupted = VALID.replace("coefficient_match=1", "coefficient_match=0");
        assert!(validate_transcript(&corrupted, 1, 2).is_err());
    }

    #[test]
    fn dickson_transcript_contract_accepts_exact_fixture() {
        validate_dickson_transcript(DICKSON_VALID, 1, 2).unwrap();
    }

    #[test]
    fn dickson_transcript_contract_rejects_custody_mutation() {
        let corrupted =
            DICKSON_VALID.replace("checkpoint_s3_admitted=0", "checkpoint_s3_admitted=1");
        assert!(validate_dickson_transcript(&corrupted, 1, 2).is_err());
    }
}
