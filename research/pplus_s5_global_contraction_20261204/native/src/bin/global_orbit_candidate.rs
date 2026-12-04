use std::collections::{BTreeMap, BTreeSet};

const P: u64 = 2_147_483_647;
const A: u64 = 2_147_483_644;
const B: u64 = 21;
const G_X: u64 = 1_391_443_431;
const G17_X: u64 = 1_960_828_035;

fn add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P { s - P } else { s }
}

fn neg(a: u64) -> u64 {
    if a == 0 { 0 } else { P - a }
}

fn sub(a: u64, b: u64) -> u64 {
    add(a, neg(b))
}

fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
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

fn binomial(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let mut out = 1u64;
    for i in 0..k.min(n - k) {
        out = out * (n - i) as u64 / (i + 1) as u64;
    }
    out % P
}

#[derive(Clone, Default)]
struct Sparse<const N: usize> {
    terms: BTreeMap<[i16; N], u64>,
}

impl<const N: usize> Sparse<N> {
    fn constant(c: u64) -> Self {
        let mut out = Self::default();
        if c != 0 {
            out.terms.insert([0; N], c);
        }
        out
    }

    fn variable(i: usize) -> Self {
        let mut out = Self::default();
        let mut e = [0; N];
        e[i] = 1;
        out.terms.insert(e, 1);
        out
    }

    fn plus(&self, rhs: &Self) -> Self {
        let mut out = self.clone();
        for (&e, &c) in &rhs.terms {
            let v = add(out.terms.get(&e).copied().unwrap_or(0), c);
            if v == 0 {
                out.terms.remove(&e);
            } else {
                out.terms.insert(e, v);
            }
        }
        out
    }

    fn negated(&self) -> Self {
        Self {
            terms: self.terms.iter().map(|(&e, &c)| (e, neg(c))).collect(),
        }
    }

    fn minus(&self, rhs: &Self) -> Self {
        self.plus(&rhs.negated())
    }

    fn scale(&self, c: u64) -> Self {
        if c == 0 {
            return Self::default();
        }
        Self {
            terms: self.terms.iter().map(|(&e, &v)| (e, mul(c, v))).collect(),
        }
    }

    fn times(&self, rhs: &Self) -> Self {
        let mut terms = BTreeMap::new();
        for (&ea, &ca) in &self.terms {
            for (&eb, &cb) in &rhs.terms {
                let mut e = [0; N];
                for i in 0..N {
                    e[i] = ea[i] + eb[i];
                }
                let v = add(terms.get(&e).copied().unwrap_or(0), mul(ca, cb));
                if v == 0 {
                    terms.remove(&e);
                } else {
                    terms.insert(e, v);
                }
            }
        }
        Self { terms }
    }
}

type P5 = Sparse<5>;

fn pair_coefficients(s: &P5, q: &P5) -> [P5; 3] {
    let c2 = s.times(s).minus(&q.scale(4));
    let c1 = s
        .times(&q.plus(&P5::constant(A)))
        .plus(&P5::constant(mul(2, B)))
        .scale(neg(2));
    let c0 = q
        .minus(&P5::constant(A))
        .times(&q.minus(&P5::constant(A)))
        .minus(&s.scale(mul(4, B)));
    [c0, c1, c2]
}

fn vec_sub(a: &[P5], b: &[P5]) -> Vec<P5> {
    let n = a.len().max(b.len());
    (0..n)
        .map(|i| {
            a.get(i)
                .cloned()
                .unwrap_or_default()
                .minus(b.get(i).unwrap_or(&P5::default()))
        })
        .collect()
}

fn vec_scale(a: &[P5], c: &P5) -> Vec<P5> {
    a.iter().map(|x| x.times(c)).collect()
}

fn convolution(a: &[P5], b: &[P5]) -> Vec<P5> {
    let mut out = vec![P5::default(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = out[i + j].plus(&x.times(y));
        }
    }
    out
}

fn s4_coefficients(pair: &[P5; 3], r: &P5) -> Vec<P5> {
    let r2 = r.times(r);
    let b2 = vec![r2.clone(), r.scale(neg(2)), P5::constant(1)];
    let b1 = vec![
        r.scale(A).plus(&P5::constant(mul(2, B))).scale(neg(2)),
        r2.plus(&P5::constant(A)).scale(neg(2)),
        r.scale(neg(2)),
    ];
    let b0 = vec![
        P5::constant(mul(A, A)).minus(&r.scale(mul(4, B))),
        r.scale(mul(2, A)).plus(&P5::constant(mul(4, B))).negated(),
        r2,
    ];
    let at = vec_sub(&vec_scale(&b0, &pair[2]), &vec_scale(&b2, &pair[0]));
    let bt = vec_sub(&vec_scale(&b1, &pair[2]), &vec_scale(&b2, &pair[1]));
    let ct = vec_sub(&vec_scale(&b0, &pair[1]), &vec_scale(&b1, &pair[0]));
    vec_sub(&convolution(&at, &at), &convolution(&bt, &ct))
}

fn determinant(matrix: &[Vec<P5>]) -> P5 {
    fn visit(row: usize, used: usize, matrix: &[Vec<P5>], acc: &P5, out: &mut P5) {
        if row == matrix.len() {
            *out = out.plus(acc);
            return;
        }
        for col in 0..matrix.len() {
            if used & (1 << col) != 0 || matrix[row][col].terms.is_empty() {
                continue;
            }
            let mut term = acc.times(&matrix[row][col]);
            if (used >> (col + 1)).count_ones() & 1 != 0 {
                term = term.negated();
            }
            visit(row + 1, used | (1 << col), matrix, &term, out);
        }
    }
    let mut out = P5::default();
    visit(0, 0, matrix, &P5::constant(1), &mut out);
    out
}

fn build_s5() -> P5 {
    let left = pair_coefficients(&P5::variable(0), &P5::variable(1));
    let right = pair_coefficients(&P5::variable(2), &P5::variable(3));
    let quartic = s4_coefficients(&right, &P5::variable(4));
    let mut matrix = vec![vec![P5::default(); 6]; 6];
    for shift in 0..2 {
        for i in 0..5 {
            matrix[shift][shift + i] = quartic[4 - i].clone();
        }
    }
    for shift in 0..4 {
        for i in 0..3 {
            matrix[2 + shift][shift + i] = left[2 - i].clone();
        }
    }
    determinant(&matrix)
}

// Keys are Laurent exponents in u,v,w followed by ordinary exponents in a,r.
fn laurent_lift(formal: &P5) -> Sparse<5> {
    let mut ordinary: BTreeMap<[usize; 5], u64> = BTreeMap::new();
    for (&e, &coefficient) in &formal.terms {
        let sl = e[0] as usize;
        let ql = e[1] as usize;
        let sr = e[2] as usize;
        let qr = e[3] as usize;
        let tr = e[4] as usize;
        for i in 0..=sl {
            for j in 0..=sr {
                let key = [i + ql, j + qr, sr - j + qr, sl - i + ql, tr];
                let c = mul(coefficient, mul(binomial(sl, i), binomial(sr, j)));
                let v = add(ordinary.get(&key).copied().unwrap_or(0), c);
                if v == 0 {
                    ordinary.remove(&key);
                } else {
                    ordinary.insert(key, v);
                }
            }
        }
    }
    let mut out = Sparse::<5>::default();
    for (degree, coefficient) in ordinary {
        for ku in 0..=degree[0] {
            for kv in 0..=degree[1] {
                for kw in 0..=degree[2] {
                    let key = [
                        degree[0] as i16 - 2 * ku as i16,
                        degree[1] as i16 - 2 * kv as i16,
                        degree[2] as i16 - 2 * kw as i16,
                        degree[3] as i16,
                        degree[4] as i16,
                    ];
                    let c = mul(
                        coefficient,
                        mul(
                            binomial(degree[0], ku),
                            mul(binomial(degree[1], kv), binomial(degree[2], kw)),
                        ),
                    );
                    let v = add(out.terms.get(&key).copied().unwrap_or(0), c);
                    if v == 0 {
                        out.terms.remove(&key);
                    } else {
                        out.terms.insert(key, v);
                    }
                }
            }
        }
    }
    out
}

type Laurent = BTreeMap<[i16; 3], u64>;

fn specialize(lifted: &Sparse<5>, a: u64, r: u64) -> Laurent {
    let mut out = BTreeMap::new();
    for (&e, &c) in &lifted.terms {
        let key = [e[0], e[1], e[2]];
        let value = mul(c, mul(pow(a, e[3] as u64), pow(r, e[4] as u64)));
        let next = add(out.get(&key).copied().unwrap_or(0), value);
        if next == 0 {
            out.remove(&key);
        } else {
            out.insert(key, next);
        }
    }
    out
}

fn symbolic_coefficient(lifted: &Sparse<5>, exponent: [i16; 3]) -> Vec<(i16, i16, u64)> {
    lifted
        .terms
        .iter()
        .filter_map(|(e, &c)| ([e[0], e[1], e[2]] == exponent).then_some((e[3], e[4], c)))
        .collect()
}

fn print_symbolic_coefficient(lifted: &Sparse<5>, exponent: [i16; 3]) {
    let terms = symbolic_coefficient(lifted, exponent);
    let encoded = terms
        .iter()
        .map(|(a, r, c)| format!("{a},{r},{c}"))
        .collect::<Vec<_>>()
        .join(";");
    println!(
        "SYMBOLIC exponent={},{},{} terms={} coefficient_terms={encoded}",
        exponent[0],
        exponent[1],
        exponent[2],
        terms.len()
    );
}

fn coefficient_in_a(lifted: &Sparse<5>, exponent: [i16; 3], r: u64) -> Vec<u64> {
    let mut out = Vec::new();
    for (a_degree, r_degree, c) in symbolic_coefficient(lifted, exponent) {
        let a_degree = a_degree as usize;
        if out.len() <= a_degree {
            out.resize(a_degree + 1, 0);
        }
        out[a_degree] = add(out[a_degree], mul(c, pow(r, r_degree as u64)));
    }
    trim(&mut out);
    out
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn poly_rem(mut dividend: Vec<u64>, divisor: &[u64]) -> Vec<u64> {
    trim(&mut dividend);
    let mut divisor = divisor.to_vec();
    trim(&mut divisor);
    assert!(!divisor.is_empty());
    let leading_inverse = inv(*divisor.last().unwrap());
    while dividend.len() >= divisor.len() && !dividend.is_empty() {
        let shift = dividend.len() - divisor.len();
        let factor = mul(*dividend.last().unwrap(), leading_inverse);
        for (i, &c) in divisor.iter().enumerate() {
            dividend[shift + i] = sub(dividend[shift + i], mul(factor, c));
        }
        trim(&mut dividend);
    }
    dividend
}

fn poly_mul_mod(left: &[u64], right: &[u64], modulus: &[u64]) -> Vec<u64> {
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    let mut product_poly = vec![0; left.len() + right.len() - 1];
    for (i, &x) in left.iter().enumerate() {
        for (j, &y) in right.iter().enumerate() {
            product_poly[i + j] = add(product_poly[i + j], mul(x, y));
        }
    }
    poly_rem(product_poly, modulus)
}

fn gcd_degree(mut left: Vec<u64>, mut right: Vec<u64>) -> usize {
    trim(&mut left);
    trim(&mut right);
    while !right.is_empty() {
        let remainder = poly_rem(left, &right);
        left = right;
        right = remainder;
    }
    left.len().saturating_sub(1)
}

fn tower_check(coefficient: &[u64], max_depth: usize, digest: &mut u128) -> usize {
    assert!(!coefficient.is_empty());
    let mut dickson = poly_rem(vec![0, 1], coefficient);
    let mut max_gcd_degree = 0;
    for depth in 0..=max_depth {
        max_gcd_degree = max_gcd_degree.max(gcd_degree(coefficient.to_vec(), dickson.clone()));
        *digest ^= depth as u128;
        for &c in &dickson {
            *digest = digest.rotate_left(13) ^ c as u128;
            *digest = digest.wrapping_mul(0x9e37_79b9_7f4a_7c15_f39c_c060_5ced_c835);
        }
        let mut next = poly_mul_mod(&dickson, &dickson, coefficient);
        if next.is_empty() {
            next.push(neg(2));
        } else {
            next[0] = sub(next[0], 2);
        }
        trim(&mut next);
        dickson = next;
    }
    max_gcd_degree
}

type SafeRectangle = ([[i16; 3]; 4], [Vec<u64>; 4], usize, usize);

fn safe_rectangle(lifted: &Sparse<5>, target: u64) -> Option<SafeRectangle> {
    let exponents: BTreeSet<[i16; 3]> = lifted.terms.keys().map(|e| [e[0], e[1], e[2]]).collect();
    let mut safe_columns = 0;
    let mut by_pair: BTreeMap<(i16, i16), ([i16; 3], Vec<u64>)> = BTreeMap::new();
    for exponent in exponents {
        let coefficient = coefficient_in_a(lifted, exponent, target);
        if coefficient.is_empty() {
            continue;
        }
        let mut ignored_digest = 0;
        if tower_check(&coefficient, 30, &mut ignored_digest) == 0 {
            safe_columns += 1;
            by_pair
                .entry((exponent[0], exponent[1]))
                .or_insert((exponent, coefficient));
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

fn signed_pow(a: u64, e: i16) -> u64 {
    if e >= 0 {
        pow(a, e as u64)
    } else {
        pow(inv(a), (-e) as u64)
    }
}

fn matrix_rank(mut rows: Vec<Vec<u64>>) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let cols = rows[0].len();
    let mut rank = 0;
    for col in 0..cols {
        let Some(pivot) = (rank..rows.len()).find(|&i| rows[i][col] != 0) else {
            continue;
        };
        rows.swap(rank, pivot);
        let scale = inv(rows[rank][col]);
        for x in &mut rows[rank][col..] {
            *x = mul(*x, scale);
        }
        for i in 0..rows.len() {
            if i == rank || rows[i][col] == 0 {
                continue;
            }
            let factor = rows[i][col];
            for j in col..cols {
                rows[i][j] = sub(rows[i][j], mul(factor, rows[rank][j]));
            }
        }
        rank += 1;
        if rank == rows.len() {
            break;
        }
    }
    rank
}

fn flattening_rank(poly: &Laurent, axis: usize) -> usize {
    let left: Vec<i16> = poly
        .keys()
        .map(|e| e[axis])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let right: Vec<[i16; 2]> = poly
        .keys()
        .map(|e| match axis {
            0 => [e[1], e[2]],
            1 => [e[0], e[2]],
            _ => [e[0], e[1]],
        })
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let li: BTreeMap<_, _> = left.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    let ri: BTreeMap<_, _> = right.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    let mut rows = vec![vec![0; right.len()]; left.len()];
    for (&e, &c) in poly {
        let pair = match axis {
            0 => [e[1], e[2]],
            1 => [e[0], e[2]],
            _ => [e[0], e[1]],
        };
        rows[li[&e[axis]]][ri[&pair]] = c;
    }
    matrix_rank(rows)
}

fn orbit_rank(poly: &Laurent, alpha: u64, beta: u64) -> usize {
    let columns: Vec<_> = poly.keys().copied().collect();
    let mut rows = vec![vec![0; columns.len()]; 4];
    for (j, e) in columns.iter().enumerate() {
        let c = poly[e];
        rows[0][j] = c;
        rows[1][j] = mul(c, signed_pow(alpha, e[0]));
        rows[2][j] = mul(c, signed_pow(beta, e[1]));
        rows[3][j] = mul(rows[1][j], signed_pow(beta, e[1]));
    }
    matrix_rank(rows)
}

#[derive(Clone, Copy)]
struct Rectangle {
    e: [[i16; 3]; 4],
    c: [u64; 4],
}

fn rectangle(poly: &Laurent) -> Option<Rectangle> {
    let keys: Vec<_> = poly.keys().copied().collect();
    for &a in &keys {
        for &b in &keys {
            if a[0] == b[0] || a[1] != b[1] {
                continue;
            }
            for &c in &keys {
                if a[0] != c[0] || a[1] == c[1] {
                    continue;
                }
                if let Some(&dcoef) = poly
                    .iter()
                    .find_map(|(d, value)| (d[0] == b[0] && d[1] == c[1]).then_some(value))
                {
                    let d = *poly.keys().find(|d| d[0] == b[0] && d[1] == c[1]).unwrap();
                    return Some(Rectangle {
                        e: [a, b, c, d],
                        c: [poly[&a], poly[&b], poly[&c], dcoef],
                    });
                }
            }
        }
    }
    None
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

fn sqrt(a: u64) -> u64 {
    let x = pow(a, (P + 1) / 4);
    assert_eq!(mul(x, x), a);
    x
}

fn main() {
    let formal = build_s5();
    let lifted = laurent_lift(&formal);
    println!(
        "META schema=pplus-s5-global-orbit-v1 role=candidate p={P} seed_manifest=null s3_oracle=0 pair_enumeration=0 root_grid=0 cross_target_cache=0 zkp=0 proof_model=public_replay"
    );
    println!(
        "SOURCE formal_terms={} symbolic_laurent_terms={}",
        formal.terms.len(),
        lifted.terms.len()
    );
    for exponent in [[-8, -8, -8], [-7, -8, -8], [-8, -7, -8], [-7, -7, -8]] {
        print_symbolic_coefficient(&lifted, exponent);
    }
    let r2 = sqrt(2);
    let s = sqrt(add(2, r2));
    let t = sqrt(sub(2, r2));
    let fixed_panel = [
        ("n1", 0),
        ("n2a", r2),
        ("n2b", neg(r2)),
        ("n4a", s),
        ("n4b", neg(s)),
        ("n4c", t),
        ("n4d", neg(t)),
    ];
    let targets = [("g", G_X), ("g17", G17_X)];
    let mut all_rank_four = true;
    for (target_name, target) in targets {
        let exponents = [[-8, -8, -8], [-7, -8, -8], [-8, -7, -8], [-7, -7, -8]];
        let coefficient_polynomials = exponents.map(|e| coefficient_in_a(&lifted, e, target));
        let mut tower_digest = 0x510e_527f_ade6_82d1_9b05_688c_2b3e_6c1fu128;
        let tower_gcd_degrees = coefficient_polynomials
            .each_ref()
            .map(|c| tower_check(c, 30, &mut tower_digest));
        println!(
            "TOWER target={target_name} target_x={target} max_depth=30 coefficient_degrees={},{},{},{} max_gcd_degrees={},{},{},{} remainder_digest={tower_digest:032x}",
            coefficient_polynomials[0].len() - 1,
            coefficient_polynomials[1].len() - 1,
            coefficient_polynomials[2].len() - 1,
            coefficient_polynomials[3].len() - 1,
            tower_gcd_degrees[0],
            tower_gcd_degrees[1],
            tower_gcd_degrees[2],
            tower_gcd_degrees[3]
        );
        if let Some((safe_exponents, safe_coefficients, safe_columns, safe_pairs)) =
            safe_rectangle(&lifted, target)
        {
            println!(
                "TOWER_MINOR target={target_name} exponents={},{},{};{},{},{};{},{},{};{},{},{} coefficient_degrees={},{},{},{} max_gcd_degrees=0,0,0,0 safe_columns={safe_columns} safe_pairs={safe_pairs} phase_deltas=1,1",
                safe_exponents[0][0],
                safe_exponents[0][1],
                safe_exponents[0][2],
                safe_exponents[1][0],
                safe_exponents[1][1],
                safe_exponents[1][2],
                safe_exponents[2][0],
                safe_exponents[2][1],
                safe_exponents[2][2],
                safe_exponents[3][0],
                safe_exponents[3][1],
                safe_exponents[3][2],
                safe_coefficients[0].len() - 1,
                safe_coefficients[1].len() - 1,
                safe_coefficients[2].len() - 1,
                safe_coefficients[3].len() - 1
            );
        } else {
            println!("TOWER_MINOR target={target_name} absent=1");
            all_rank_four = false;
        }
        for (fixed_name, fixed) in fixed_panel {
            let poly = specialize(&lifted, fixed, target);
            let ranks = [
                flattening_rank(&poly, 0),
                flattening_rank(&poly, 1),
                flattening_rank(&poly, 2),
            ];
            let rank = orbit_rank(&poly, 2, 3);
            let rect = rectangle(&poly).expect("nonzero rectangle");
            let coeff_product = rect.c.into_iter().fold(1, mul);
            all_rank_four &= rank == 4 && coeff_product != 0;
            println!(
                "CASE target={target_name} target_x={target} fixed_name={fixed_name} fixed={fixed} terms={} flattening_ranks={},{},{} orbit_rank={rank} digest={:032x}",
                poly.len(),
                ranks[0],
                ranks[1],
                ranks[2],
                digest(&poly)
            );
            println!(
                "MINOR target={target_name} fixed_name={fixed_name} exponents={},{},{};{},{},{};{},{},{};{},{},{} coefficients={},{},{},{} coefficient_product={coeff_product} phase_condition=alpha_pow_delta_ne_1_and_beta_pow_delta_ne_1",
                rect.e[0][0],
                rect.e[0][1],
                rect.e[0][2],
                rect.e[1][0],
                rect.e[1][1],
                rect.e[1][2],
                rect.e[2][0],
                rect.e[2][1],
                rect.e[2][2],
                rect.e[3][0],
                rect.e[3][1],
                rect.e[3][2],
                rect.c[0],
                rect.c[1],
                rect.c[2],
                rect.c[3]
            );
        }
    }
    let verdict = if all_rank_four {
        "GLOBAL_LINEAR_ORBIT_BASE4_STOP"
    } else {
        "INDETERMINATE"
    };
    println!(
        "VERDICT label={verdict} algorithm_pass=0 m7_admitted=0 symbolic_generic_scope=1 actual_panel_complete=1 zero_witness_miss_recurrence=0"
    );
}
