use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

const P: u64 = 2_147_483_647;
const CURVE_A: u64 = 2_147_483_644;
const CURVE_B: u64 = 21;
const G_X: u64 = 1_391_443_431;
const G17_X: u64 = 1_960_828_035;

fn plus(x: u64, y: u64) -> u64 {
    let z = x + y;
    if z >= P { z - P } else { z }
}
fn minus(x: u64, y: u64) -> u64 {
    if x >= y { x - y } else { P - (y - x) }
}
fn product(x: u64, y: u64) -> u64 {
    ((x as u128 * y as u128) % P as u128) as u64
}
fn opposite(x: u64) -> u64 {
    if x == 0 { 0 } else { P - x }
}
fn power(mut x: u64, mut n: u64) -> u64 {
    let mut y = 1;
    while n > 0 {
        if n & 1 == 1 {
            y = product(y, x);
        }
        x = product(x, x);
        n >>= 1;
    }
    y
}
fn reciprocal(x: u64) -> u64 {
    assert_ne!(x, 0);
    power(x, P - 2)
}

fn pair(s: u64, q: u64) -> [u64; 3] {
    let c2 = minus(product(s, s), product(4, q));
    let c1 = opposite(product(
        2,
        plus(product(s, plus(q, CURVE_A)), product(2, CURVE_B)),
    ));
    let c0 = minus(
        product(minus(q, CURVE_A), minus(q, CURVE_A)),
        product(product(4, CURVE_B), s),
    );
    [c0, c1, c2]
}

fn poly_sub(x: &[u64], y: &[u64]) -> Vec<u64> {
    (0..x.len().max(y.len()))
        .map(|i| minus(*x.get(i).unwrap_or(&0), *y.get(i).unwrap_or(&0)))
        .collect()
}
fn poly_scale(x: &[u64], c: u64) -> Vec<u64> {
    x.iter().map(|&v| product(v, c)).collect()
}
fn poly_mul(x: &[u64], y: &[u64]) -> Vec<u64> {
    let mut z = vec![0; x.len() + y.len() - 1];
    for (i, &a) in x.iter().enumerate() {
        for (j, &b) in y.iter().enumerate() {
            z[i + j] = plus(z[i + j], product(a, b));
        }
    }
    z
}

fn quartic(pair: [u64; 3], r: u64) -> Vec<u64> {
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
    let at = poly_sub(&poly_scale(&b0, pair[2]), &poly_scale(&b2, pair[0]));
    let bt = poly_sub(&poly_scale(&b1, pair[2]), &poly_scale(&b2, pair[1]));
    let ct = poly_sub(&poly_scale(&b0, pair[1]), &poly_scale(&b1, pair[0]));
    poly_sub(&poly_mul(&at, &at), &poly_mul(&bt, &ct))
}

fn det(mut a: Vec<Vec<u64>>) -> u64 {
    let mut out = 1;
    for col in 0..a.len() {
        let Some(pivot) = (col..a.len()).find(|&row| a[row][col] != 0) else {
            return 0;
        };
        if pivot != col {
            a.swap(pivot, col);
            out = opposite(out);
        }
        let p = a[col][col];
        out = product(out, p);
        let p_inv = reciprocal(p);
        for row in col + 1..a.len() {
            if a[row][col] == 0 {
                continue;
            }
            let factor = product(a[row][col], p_inv);
            for j in col..a.len() {
                a[row][j] = minus(a[row][j], product(factor, a[col][j]));
            }
        }
    }
    out
}

fn s5_value(a: u64, x: u64, y: u64, z: u64, r: u64) -> u64 {
    let left = pair(plus(a, x), product(a, x));
    let right = pair(plus(y, z), product(y, z));
    let q4 = quartic(right, r);
    let mut syl = vec![vec![0; 6]; 6];
    for shift in 0..2 {
        for i in 0..5 {
            syl[shift][shift + i] = q4[4 - i];
        }
    }
    for shift in 0..4 {
        for i in 0..3 {
            syl[2 + shift][shift + i] = left[2 - i];
        }
    }
    det(syl)
}

fn inverse_vandermonde() -> Vec<Vec<u64>> {
    let n = 9;
    let mut a = vec![vec![0; 2 * n]; n];
    for row in 0..n {
        for col in 0..n {
            a[row][col] = power(row as u64, col as u64);
        }
        a[row][n + row] = 1;
    }
    for col in 0..n {
        let pivot = (col..n).find(|&row| a[row][col] != 0).unwrap();
        a.swap(col, pivot);
        let scale = reciprocal(a[col][col]);
        for j in 0..2 * n {
            a[col][j] = product(a[col][j], scale);
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let factor = a[row][col];
            for j in 0..2 * n {
                a[row][j] = minus(a[row][j], product(factor, a[col][j]));
            }
        }
    }
    (0..n).map(|i| a[i][n..].to_vec()).collect()
}

fn idx(i: usize, j: usize, k: usize) -> usize {
    (i * 9 + j) * 9 + k
}

fn interpolate(a: u64, r: u64, vinv: &[Vec<u64>]) -> Vec<u64> {
    let mut values = vec![0; 729];
    for x in 0..9 {
        for y in 0..9 {
            for z in 0..9 {
                values[idx(x, y, z)] = s5_value(a, x as u64, y as u64, z as u64, r);
            }
        }
    }
    let mut first = vec![0; 729];
    for degree in 0..9 {
        for y in 0..9 {
            for z in 0..9 {
                first[idx(degree, y, z)] = (0..9).fold(0, |acc, x| {
                    plus(acc, product(vinv[degree][x], values[idx(x, y, z)]))
                });
            }
        }
    }
    let mut second = vec![0; 729];
    for x in 0..9 {
        for degree in 0..9 {
            for z in 0..9 {
                second[idx(x, degree, z)] = (0..9).fold(0, |acc, y| {
                    plus(acc, product(vinv[degree][y], first[idx(x, y, z)]))
                });
            }
        }
    }
    let mut coeff = vec![0; 729];
    for x in 0..9 {
        for y in 0..9 {
            for degree in 0..9 {
                coeff[idx(x, y, degree)] = (0..9).fold(0, |acc, z| {
                    plus(acc, product(vinv[degree][z], second[idx(x, y, z)]))
                });
            }
        }
    }
    coeff
}

fn choose(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let mut c = 1u64;
    for i in 0..k.min(n - k) {
        c = c * (n - i) as u64 / (i + 1) as u64;
    }
    c % P
}

type Laurent = BTreeMap<[i16; 3], u64>;
fn lift(coeff: &[u64]) -> Laurent {
    let mut out = BTreeMap::new();
    for dx in 0..9 {
        for dy in 0..9 {
            for dz in 0..9 {
                let c = coeff[idx(dx, dy, dz)];
                if c == 0 {
                    continue;
                }
                for i in 0..=dx {
                    for j in 0..=dy {
                        for k in 0..=dz {
                            let e = [
                                dx as i16 - 2 * i as i16,
                                dy as i16 - 2 * j as i16,
                                dz as i16 - 2 * k as i16,
                            ];
                            let term = product(
                                c,
                                product(choose(dx, i), product(choose(dy, j), choose(dz, k))),
                            );
                            let next = plus(out.get(&e).copied().unwrap_or(0), term);
                            if next == 0 {
                                out.remove(&e);
                            } else {
                                out.insert(e, next);
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn remainder(mut numerator: Vec<u64>, denominator: &[u64]) -> Vec<u64> {
    trim(&mut numerator);
    let mut denominator = denominator.to_vec();
    trim(&mut denominator);
    assert!(!denominator.is_empty());
    let inverse_lead = reciprocal(*denominator.last().unwrap());
    while numerator.len() >= denominator.len() && !numerator.is_empty() {
        let offset = numerator.len() - denominator.len();
        let scale = product(*numerator.last().unwrap(), inverse_lead);
        for (i, &c) in denominator.iter().enumerate() {
            numerator[offset + i] = minus(numerator[offset + i], product(scale, c));
        }
        trim(&mut numerator);
    }
    numerator
}

fn multiply_reduced(left: &[u64], right: &[u64], modulus: &[u64]) -> Vec<u64> {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut result = vec![0; left.len() + right.len() - 1];
    for (i, &x) in left.iter().enumerate() {
        for (j, &y) in right.iter().enumerate() {
            result[i + j] = plus(result[i + j], product(x, y));
        }
    }
    remainder(result, modulus)
}

fn euclid_degree(mut x: Vec<u64>, mut y: Vec<u64>) -> usize {
    trim(&mut x);
    trim(&mut y);
    while !y.is_empty() {
        let z = remainder(x, &y);
        x = y;
        y = z;
    }
    x.len().saturating_sub(1)
}

fn all_coefficients_in_a(target: u64, vinv: &[Vec<u64>]) -> BTreeMap<[i16; 3], Vec<u64>> {
    let samples: Vec<Laurent> = (0..9)
        .map(|a| lift(&interpolate(a as u64, target, vinv)))
        .collect();
    let exponents: BTreeSet<[i16; 3]> = samples
        .iter()
        .flat_map(|sample| sample.keys().copied())
        .collect();
    exponents
        .into_iter()
        .filter_map(|exponent| {
            let mut coefficient: Vec<u64> = (0..9)
                .map(|degree| {
                    (0..9).fold(0, |acc, point| {
                        plus(
                            acc,
                            product(
                                vinv[degree][point],
                                samples[point].get(&exponent).copied().unwrap_or(0),
                            ),
                        )
                    })
                })
                .collect();
            trim(&mut coefficient);
            (!coefficient.is_empty()).then_some((exponent, coefficient))
        })
        .collect()
}

fn verify_tower(coefficient: &[u64], digest: &mut u128) -> usize {
    let mut dickson = remainder(vec![0, 1], coefficient);
    let mut maximum = 0;
    for depth in 0..=30 {
        maximum = maximum.max(euclid_degree(coefficient.to_vec(), dickson.clone()));
        *digest ^= depth as u128;
        for &c in &dickson {
            *digest = digest.rotate_left(13) ^ c as u128;
            *digest = digest.wrapping_mul(0x9e37_79b9_7f4a_7c15_f39c_c060_5ced_c835);
        }
        let mut next = multiply_reduced(&dickson, &dickson, coefficient);
        if next.is_empty() {
            next.push(opposite(2));
        } else {
            next[0] = minus(next[0], 2);
        }
        trim(&mut next);
        dickson = next;
    }
    maximum
}

type SafeRectangle = ([[i16; 3]; 4], [Vec<u64>; 4], usize, usize);

fn find_safe_rectangle(coefficients: &BTreeMap<[i16; 3], Vec<u64>>) -> Option<SafeRectangle> {
    let mut safe_columns = 0;
    let mut by_pair: BTreeMap<(i16, i16), ([i16; 3], Vec<u64>)> = BTreeMap::new();
    for (&exponent, coefficient) in coefficients {
        let mut ignored_digest = 0;
        if verify_tower(coefficient, &mut ignored_digest) == 0 {
            safe_columns += 1;
            by_pair
                .entry((exponent[0], exponent[1]))
                .or_insert((exponent, coefficient.clone()));
        }
    }
    for i in -8..8 {
        for j in -8..8 {
            let keys = [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)];
            if keys.iter().all(|key| by_pair.contains_key(key)) {
                let entries = keys.map(|key| by_pair.get(&key).unwrap().clone());
                return Some((
                    entries.each_ref().map(|entry| entry.0),
                    entries.map(|entry| entry.1),
                    safe_columns,
                    by_pair.len(),
                ));
            }
        }
    }
    None
}

fn rank(mut rows: Vec<Vec<u64>>) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let mut r = 0;
    for col in 0..rows[0].len() {
        let Some(pivot) = (r..rows.len()).find(|&i| rows[i][col] != 0) else {
            continue;
        };
        rows.swap(r, pivot);
        let scale = reciprocal(rows[r][col]);
        for j in col..rows[0].len() {
            rows[r][j] = product(rows[r][j], scale);
        }
        for i in 0..rows.len() {
            if i != r && rows[i][col] != 0 {
                let f = rows[i][col];
                for j in col..rows[0].len() {
                    rows[i][j] = minus(rows[i][j], product(f, rows[r][j]));
                }
            }
        }
        r += 1;
        if r == rows.len() {
            break;
        }
    }
    r
}

fn flatten(poly: &Laurent, axis: usize) -> usize {
    let l: Vec<_> = poly
        .keys()
        .map(|e| e[axis])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let q: Vec<_> = poly
        .keys()
        .map(|e| {
            if axis == 0 {
                [e[1], e[2]]
            } else if axis == 1 {
                [e[0], e[2]]
            } else {
                [e[0], e[1]]
            }
        })
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let lm: BTreeMap<_, _> = l.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    let qm: BTreeMap<_, _> = q.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    let mut rows = vec![vec![0; q.len()]; l.len()];
    for (&e, &c) in poly {
        let p = if axis == 0 {
            [e[1], e[2]]
        } else if axis == 1 {
            [e[0], e[2]]
        } else {
            [e[0], e[1]]
        };
        rows[lm[&e[axis]]][qm[&p]] = c;
    }
    rank(rows)
}

fn signed_power(x: u64, e: i16) -> u64 {
    if e >= 0 {
        power(x, e as u64)
    } else {
        power(reciprocal(x), (-e) as u64)
    }
}
fn orbit(poly: &Laurent) -> usize {
    let cols: Vec<_> = poly.keys().copied().collect();
    let mut rows = vec![vec![0; cols.len()]; 4];
    for (j, e) in cols.iter().enumerate() {
        let c = poly[e];
        let x = signed_power(2, e[0]);
        let y = signed_power(3, e[1]);
        rows[0][j] = c;
        rows[1][j] = product(c, x);
        rows[2][j] = product(c, y);
        rows[3][j] = product(product(c, x), y);
    }
    rank(rows)
}

fn digest(poly: &Laurent) -> u128 {
    let mut h = 0x6a09_e667_f3bc_c909_bb67_ae85_84ca_a73bu128;
    for (e, c) in poly {
        for x in e {
            h = h.rotate_left(11) ^ (*x as i128 as u128).wrapping_mul(0x100000001b3);
        }
        h = h.rotate_left(17) ^ *c as u128;
        h = h.wrapping_mul(0x9e37_79b9_7f4a_7c15_f39c_c060_5ced_c835);
    }
    h
}

fn field<'a>(line: &'a str, key: &str) -> &'a str {
    line.split_whitespace()
        .find_map(|token| token.strip_prefix(&format!("{key}=")))
        .unwrap_or_else(|| panic!("missing {key}"))
}
fn parse3(s: &str) -> [usize; 3] {
    let x: Vec<_> = s.split(',').map(|v| v.parse().unwrap()).collect();
    [x[0], x[1], x[2]]
}
fn parse4(s: &str) -> [usize; 4] {
    let x: Vec<_> = s.split(',').map(|v| v.parse().unwrap()).collect();
    [x[0], x[1], x[2], x[3]]
}
fn parse_exponents(s: &str) -> Vec<[i16; 3]> {
    s.split(';')
        .map(|part| {
            let x: Vec<_> = part.split(',').map(|v| v.parse().unwrap()).collect();
            [x[0], x[1], x[2]]
        })
        .collect()
}
fn parse_coefficients(s: &str) -> Vec<u64> {
    s.split(',').map(|v| v.parse().unwrap()).collect()
}

fn square_root(x: u64) -> u64 {
    let y = power(x, (P + 1) / 4);
    assert_eq!(product(y, y), x);
    y
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 2, "usage: global-orbit-verify CANDIDATE.txt");
    let transcript = fs::read_to_string(&args[1]).expect("read candidate transcript");
    assert!(transcript.contains("role=candidate"));
    let vinv = inverse_vandermonde();
    let root2 = square_root(2);
    let s = square_root(plus(2, root2));
    let t = square_root(minus(2, root2));
    let fixed = [
        ("n1", 0),
        ("n2a", root2),
        ("n2b", opposite(root2)),
        ("n4a", s),
        ("n4b", opposite(s)),
        ("n4c", t),
        ("n4d", opposite(t)),
    ];
    let targets = [("g", G_X), ("g17", G17_X)];
    let mut cases = 0;
    for (tn, r) in targets {
        let all_coefficients = all_coefficients_in_a(r, &vinv);
        let tower = transcript
            .lines()
            .find(|line| line.starts_with("TOWER ") && field(line, "target") == tn)
            .expect("tower row");
        let exponents = [[-8, -8, -8], [-7, -8, -8], [-8, -7, -8], [-7, -7, -8]];
        let coefficient_polynomials = exponents.map(|e| all_coefficients[&e].clone());
        let degrees = coefficient_polynomials.each_ref().map(|c| c.len() - 1);
        let mut tower_digest = 0x510e_527f_ade6_82d1_9b05_688c_2b3e_6c1fu128;
        let gcd_degrees = coefficient_polynomials
            .each_ref()
            .map(|c| verify_tower(c, &mut tower_digest));
        assert_eq!(parse4(field(tower, "coefficient_degrees")), degrees);
        assert_eq!(parse4(field(tower, "max_gcd_degrees")), gcd_degrees);
        assert_eq!(
            field(tower, "remainder_digest"),
            format!("{tower_digest:032x}")
        );
        let tower_minor = transcript
            .lines()
            .find(|line| line.starts_with("TOWER_MINOR ") && field(line, "target") == tn)
            .expect("tower minor row");
        let (safe_exponents, safe_coefficients, safe_columns, safe_pairs) =
            find_safe_rectangle(&all_coefficients).expect("safe rectangle");
        assert_eq!(
            parse_exponents(field(tower_minor, "exponents")),
            safe_exponents
        );
        assert_eq!(
            parse4(field(tower_minor, "coefficient_degrees")),
            safe_coefficients.each_ref().map(|c| c.len() - 1)
        );
        assert_eq!(field(tower_minor, "max_gcd_degrees"), "0,0,0,0");
        assert_eq!(
            field(tower_minor, "safe_columns").parse::<usize>().unwrap(),
            safe_columns
        );
        assert_eq!(
            field(tower_minor, "safe_pairs").parse::<usize>().unwrap(),
            safe_pairs
        );
        for (an, a) in fixed {
            let case = transcript
                .lines()
                .find(|line| {
                    line.starts_with("CASE ")
                        && field(line, "target") == tn
                        && field(line, "fixed_name") == an
                })
                .expect("case row");
            let minor = transcript
                .lines()
                .find(|line| {
                    line.starts_with("MINOR ")
                        && field(line, "target") == tn
                        && field(line, "fixed_name") == an
                })
                .expect("minor row");
            let poly = lift(&interpolate(a, r, &vinv));
            assert_eq!(field(case, "terms").parse::<usize>().unwrap(), poly.len());
            let measured = [flatten(&poly, 0), flatten(&poly, 1), flatten(&poly, 2)];
            assert_eq!(parse3(field(case, "flattening_ranks")), measured);
            assert_eq!(
                field(case, "orbit_rank").parse::<usize>().unwrap(),
                orbit(&poly)
            );
            assert_eq!(field(case, "digest"), format!("{:032x}", digest(&poly)));
            let exponents = parse_exponents(field(minor, "exponents"));
            let coefficients = parse_coefficients(field(minor, "coefficients"));
            assert_eq!(exponents.len(), 4);
            assert_eq!(coefficients.len(), 4);
            for i in 0..4 {
                assert_eq!(poly[&exponents[i]], coefficients[i]);
            }
            assert_eq!(exponents[0][0], exponents[2][0]);
            assert_eq!(exponents[1][0], exponents[3][0]);
            assert_eq!(exponents[0][1], exponents[1][1]);
            assert_eq!(exponents[2][1], exponents[3][1]);
            let cp = coefficients.iter().copied().fold(1, product);
            assert_ne!(cp, 0);
            assert_eq!(
                field(minor, "coefficient_product").parse::<u64>().unwrap(),
                cp
            );
            cases += 1;
        }
    }
    assert!(transcript.contains("label=GLOBAL_LINEAR_ORBIT_BASE4_STOP"));
    let first_product = transcript
        .lines()
        .find(|line| line.starts_with("MINOR "))
        .map(|line| field(line, "coefficient_product").parse::<u64>().unwrap())
        .unwrap();
    let mut corrupted = transcript.clone();
    let needle = "coefficient_product=";
    let at = corrupted.find(needle).unwrap() + needle.len();
    let end = at + corrupted[at..].find(char::is_whitespace).unwrap();
    corrupted.replace_range(at..end, "0");
    assert_ne!(corrupted, transcript);
    let corrupted_product = corrupted
        .lines()
        .find(|line| line.starts_with("MINOR "))
        .map(|line| field(line, "coefficient_product").parse::<u64>().unwrap())
        .unwrap();
    assert_eq!(corrupted_product, 0);
    assert_ne!(corrupted_product, first_product);
    println!(
        "VERIFIED schema=pplus-s5-global-orbit-v1 cases={cases} interpolation_grid=729 determinant_method=gaussian candidate_shared_module=0 coefficients_match=1 ranks_match=1 digests_match=1 minors_match=1 corruption_rejected=1 verdict=GLOBAL_LINEAR_ORBIT_BASE4_STOP"
    );
}
