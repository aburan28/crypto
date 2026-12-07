//! Fixed supplied-section control for E40 over p=2^61-1, B=4096.
//!
//! This constructs a Dickson base from a fixed torus seed and checks one
//! preselected relation. It never searches section parameters from a target
//! and never calls F4. Compile with `rustc -O -D warnings control.rs -o control`.

use std::cell::Cell;

const P: u64 = (1u64 << 61) - 1;
const B: usize = 4096;
const N: u64 = 2_305_843_009_662_956_113;
const R_PRIME: u64 = 329_406_144_237_565_159;
const Z: C = C(1_956_871_666_301_528_361, 1_817_534_817_091_370_585);
const R: Point = Point(1_828_457_499_931_826_038, 1_239_401_429_278_660_386);
const LEAVES: [Point; 4] = [
    Point(842_095_219_061_443, 487_383_198_153_964_255),
    Point(951_067_144_996_755, 690_846_449_868_707_306),
    Point(2_895_607_918_236_197, 146_346_831_070_724_671),
    Point(4_356_267_752_523_923, 1_015_528_253_174_638_712),
];
const SECTION: (u64, u64, u64, u64) = (
    1_902_134_277_519_223_836,
    1_615_373_725_029_876_117,
    1_649_224_170_353_772_160,
    1_058_914_580_577_802_415,
);
const H_EXPECTED: [u64; 5] = [
    2_031_157_834_278_842_530,
    589_479_623_367_389_202,
    1_387_864_677_060_207_328,
    2_271_581_286_159_352_958,
    1,
];
const T_EXPECTED: u64 = 250_399_504_100_672_884;
const G_EXPECTED: u64 = 190_041_972_999_836_783;
const DISC_EXPECTED: u64 = 427_141_883_309_276_191;

#[derive(Clone, Copy, Default)]
struct Ops {
    adds: u128,
    muls: u128,
    inversions: u128,
    group_add_calls: u128,
}

impl Ops {
    fn since(self, before: Self) -> Self {
        Self {
            adds: self.adds - before.adds,
            muls: self.muls - before.muls,
            inversions: self.inversions - before.inversions,
            group_add_calls: self.group_add_calls - before.group_add_calls,
        }
    }
}

struct Field {
    p: u64,
    ops: Cell<Ops>,
}

impl Field {
    fn new(p: u64) -> Self {
        Self { p, ops: Cell::new(Ops::default()) }
    }
    fn snapshot(&self) -> Ops {
        self.ops.get()
    }
    fn add(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.adds += 1;
        self.ops.set(o);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.adds += 1;
        self.ops.set(o);
        if a >= b { a - b } else { self.p - (b - a) }
    }
    fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        let mut o = self.ops.get();
        o.muls += 1;
        self.ops.set(o);
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut out = 1;
        while e > 0 {
            if e & 1 != 0 { out = self.mul(out, a); }
            a = self.mul(a, a);
            e >>= 1;
        }
        out
    }
    fn inv(&self, a: u64) -> u64 {
        assert_ne!(a, 0);
        let mut o = self.ops.get();
        o.inversions += 1;
        self.ops.set(o);
        self.pow(a, self.p - 2)
    }
    fn rhs(&self, x: u64) -> u64 {
        self.add(self.sub(self.mul(self.mul(x, x), x), self.mul(3, x)), 40 % self.p)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct C(u64, u64); // a + b*i with i^2=-1

fn c_mul(f: &Field, a: C, b: C) -> C {
    C(f.sub(f.mul(a.0, b.0), f.mul(a.1, b.1)),
      f.add(f.mul(a.0, b.1), f.mul(a.1, b.0)))
}

fn c_pow(f: &Field, mut a: C, mut e: u64) -> C {
    let mut out = C(1, 0);
    while e > 0 {
        if e & 1 != 0 { out = c_mul(f, out, a); }
        a = c_mul(f, a, a);
        e >>= 1;
    }
    out
}

fn dickson_b(f: &Field, mut x: u64) -> u64 {
    for _ in 0..12 { x = f.sub(f.mul(x, x), 2); }
    x
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point(u64, u64);

fn on_curve(f: &Field, p: Point) -> bool {
    f.mul(p.1, p.1) == f.rhs(p.0)
}

fn ec_add(f: &Field, a: Option<Point>, b: Option<Point>) -> Option<Point> {
    let mut o = f.ops.get();
    o.group_add_calls += 1;
    f.ops.set(o);
    let (Some(Point(x1, y1)), Some(Point(x2, y2))) = (a, b) else {
        return a.or(b);
    };
    if x1 == x2 && f.add(y1, y2) == 0 { return None; }
    let slope = if x1 == x2 {
        let num = f.sub(f.mul(3, f.mul(x1, x1)), 3);
        f.mul(num, f.inv(f.add(y1, y1)))
    } else {
        f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)))
    };
    let x3 = f.sub(f.sub(f.mul(slope, slope), x1), x2);
    let y3 = f.sub(f.mul(slope, f.sub(x1, x3)), y1);
    Some(Point(x3, y3))
}

fn ec_mul(f: &Field, mut k: u64, mut q: Option<Point>) -> Option<Point> {
    let mut out = None;
    while k > 0 {
        if k & 1 != 0 { out = ec_add(f, out, q); }
        q = ec_add(f, q, q);
        k >>= 1;
    }
    out
}

type Poly = Vec<u64>;

fn trim(mut a: Poly) -> Poly {
    while a.len() > 1 && a.last() == Some(&0) { a.pop(); }
    a
}

fn p_add(f: &Field, a: &[u64], b: &[u64]) -> Poly {
    trim((0..a.len().max(b.len())).map(|i| {
        f.add(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0))
    }).collect())
}

fn p_sub(f: &Field, a: &[u64], b: &[u64]) -> Poly {
    trim((0..a.len().max(b.len())).map(|i| {
        f.sub(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0))
    }).collect())
}

fn p_mul(f: &Field, a: &[u64], b: &[u64]) -> Poly {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &u) in a.iter().enumerate() {
        for (j, &v) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(u, v));
        }
    }
    trim(out)
}

fn det3(f: &Field, m: &[[Poly; 3]; 3]) -> Poly {
    let u = p_sub(f, &p_mul(f, &m[1][1], &m[2][2]),
                  &p_mul(f, &m[1][2], &m[2][1]));
    let v = p_sub(f, &p_mul(f, &m[1][0], &m[2][2]),
                  &p_mul(f, &m[1][2], &m[2][0]));
    let w = p_sub(f, &p_mul(f, &m[1][0], &m[2][1]),
                  &p_mul(f, &m[1][1], &m[2][0]));
    p_add(f, &p_sub(f, &p_mul(f, &m[0][0], &u),
                    &p_mul(f, &m[0][1], &v)),
          &p_mul(f, &m[0][2], &w))
}

fn resultant_h(f: &Field, r: Point, a: u64, b: u64, c: u64, v: u64) -> [u64; 5] {
    let e = vec![c, v];
    let d = vec![b, 1];
    let t = vec![f.neg(40 % f.p), 0, 1];
    let at = p_mul(f, &[a], &t);
    let dt = p_mul(f, &d, &t);
    let e3a = p_add(f, &e, &[f.mul(3, a)]);
    let matrix = [
        [e.clone(), at.clone(), dt],
        [d.clone(), e3a.clone(), p_add(f, &p_mul(f, &[3], &d), &at)],
        [vec![a], d, e3a],
    ];
    let j = det3(f, &matrix);
    assert_eq!(j.len(), 6);
    assert_eq!(j[5], 1);
    let mut h = [0; 5];
    h[4] = 1;
    for i in (1..=4).rev() {
        h[i - 1] = f.sub(j[i], f.mul(r.1, h[i]));
    }
    assert_eq!(j[0], f.mul(r.1, h[0]));
    h
}

type Q = [u64; 4];

fn q_sub(f: &Field, a: Q, b: Q) -> Q {
    std::array::from_fn(|i| f.sub(a[i], b[i]))
}

fn q_mul(f: &Field, h: &[u64; 5], a: Q, b: Q) -> Q {
    let mut raw = [0; 7];
    for i in 0..4 {
        for j in 0..4 {
            raw[i + j] = f.add(raw[i + j], f.mul(a[i], b[j]));
        }
    }
    for degree in (4..=6).rev() {
        let coeff = raw[degree];
        for j in 0..4 {
            raw[degree - 4 + j] =
                f.sub(raw[degree - 4 + j], f.mul(coeff, h[j]));
        }
    }
    [raw[0], raw[1], raw[2], raw[3]]
}

fn q_pow(f: &Field, h: &[u64; 5], mut base: Q, mut e: u64) -> Q {
    let mut out = [1, 0, 0, 0];
    while e > 0 {
        if e & 1 != 0 { out = q_mul(f, h, out, base); }
        base = q_mul(f, h, base, base);
        e >>= 1;
    }
    out
}

fn q_dickson_pair(f: &Field, h: &[u64; 5], x: Q, n: u64) -> (Q, Q) {
    if n == 0 { return ([2, 0, 0, 0], x); }
    let (d, d1) = q_dickson_pair(f, h, x, n / 2);
    let twice = q_sub(f, q_mul(f, h, d, d), [2, 0, 0, 0]);
    let twice_plus_one = q_sub(f, q_mul(f, h, d, d1), x);
    if n & 1 == 0 {
        (twice, twice_plus_one)
    } else {
        let twice_plus_two = q_sub(f, q_mul(f, h, d1, d1), [2, 0, 0, 0]);
        (twice_plus_one, twice_plus_two)
    }
}

fn q_eval(f: &Field, q: Q, y: u64) -> u64 {
    let mut out = 0;
    for &c in q.iter().rev() {
        out = f.add(f.mul(out, y), c);
    }
    out
}

fn det4_polynomial(f: &Field, matrix: &[[Poly; 4]; 4]) -> Poly {
    let mut out = vec![0];
    for i in 0..4 {
        for j in 0..4 {
            if j == i { continue; }
            for k in 0..4 {
                if k == i || k == j { continue; }
                for l in 0..4 {
                    if l == i || l == j || l == k { continue; }
                    let permutation = [i, j, k, l];
                    let inversions = (0..4).flat_map(|u| (u + 1..4).map(move |v| (u, v)))
                        .filter(|&(u, v)| permutation[u] > permutation[v]).count();
                    let product = p_mul(f,
                        &p_mul(f, &matrix[0][i], &matrix[1][j]),
                        &p_mul(f, &matrix[2][k], &matrix[3][l]));
                    out = if inversions % 2 == 0 {
                        p_add(f, &out, &product)
                    } else {
                        p_sub(f, &out, &product)
                    };
                }
            }
        }
    }
    out
}

fn main() {
    let f = Field::new(P);
    assert_eq!(N, 7 * R_PRIME);
    assert_eq!(P % 12, 7);
    assert_ne!(P, 7);
    assert_ne!(P, 19);
    let zero = f.snapshot();
    // The seed 4 defines g=(4+i)/(4-i)=(15+8i)/17.
    let den = f.inv(17);
    let g = C(f.mul(15, den), f.mul(8, den));
    assert_eq!(f.add(f.mul(g.0, g.0), f.mul(g.1, g.1)), 1);
    assert_eq!(c_pow(&f, g, 1u64 << 60), C(P - 1, 0));
    let z = c_pow(&f, g, 1u64 << 47);
    assert_eq!(z, Z);
    assert_eq!(c_pow(&f, z, 1u64 << 14), C(1, 0));
    assert_eq!(c_pow(&f, z, 1u64 << 13), C(P - 1, 0));
    let z2 = c_mul(&f, z, z);
    let mut cur = z;
    let mut roots = Vec::with_capacity(B);
    for _ in 0..B {
        let x = f.add(cur.0, cur.0); // trace on norm-one torus
        assert_eq!(dickson_b(&f, x), 0);
        roots.push(x);
        cur = c_mul(&f, cur, z2);
    }
    roots.sort_unstable();
    roots.dedup();
    assert_eq!(roots.len(), B);
    let mut columns = Vec::new();
    let mut zero_y_columns = 0usize;
    for &x in &roots {
        let n = f.rhs(x);
        if n == 0 {
            columns.push(Point(x, 0));
            zero_y_columns += 1;
        } else if f.pow(n, (P - 1) / 2) == 1 {
            let y = f.pow(n, (P + 1) / 4);
            assert_eq!(f.mul(y, y), n);
            columns.push(Point(x, y.min(f.neg(y))));
        }
    }
    assert_eq!(columns.len(), 2031);
    assert_eq!(zero_y_columns, 0);
    assert_eq!(&columns[..4], &LEAVES);
    let setup = f.snapshot().since(zero);

    let before = f.snapshot();
    for &leaf in &LEAVES { assert!(on_curve(&f, leaf)); }
    assert!(on_curve(&f, R));
    assert!(roots.binary_search(&R.0).is_err());
    assert_ne!(dickson_b(&f, R.0), 0);
    let target = LEAVES.iter().copied().fold(None, |s, q| ec_add(&f, s, Some(q)));
    assert_eq!(target, Some(R));
    let (a, b, c, v) = SECTION;
    let expected_c = f.sub(f.sub(f.mul(R.1, f.add(R.0, v)),
                                 f.mul(a, f.mul(R.0, R.0))), f.mul(b, R.0));
    assert_eq!(c, expected_c);
    let section = |q: Point| -> u64 {
        f.add(f.add(f.mul(a, f.mul(q.0, q.0)),
                    f.mul(f.add(b, q.1), q.0)),
              f.add(c, f.mul(v, q.1)))
    };
    for &q in &LEAVES { assert_eq!(section(q), 0); }
    assert_eq!(section(Point(R.0, f.neg(R.1))), 0);
    let replay = f.snapshot().since(before);

    let before = f.snapshot();
    // Sample annihilation checks are validation, not algorithmic setup.
    assert_eq!(ec_mul(&f, N, Some(LEAVES[0])), None);
    assert_eq!(ec_mul(&f, N, Some(R)), None);
    let order_validation = f.snapshot().since(before);

    let before = f.snapshot();
    let h = resultant_h(&f, R, a, b, c, v);
    assert_eq!(h, H_EXPECTED);
    let mut product = vec![1];
    for &Point(_, y) in &LEAVES {
        product = p_mul(&f, &product, &[f.neg(y), 1]);
    }
    assert_eq!(product, h);
    let y: Q = [0, 1, 0, 0];
    let w = q_sub(&f, q_mul(&f, &h, y, y), [40, 0, 0, 0]);
    let mut u = w;
    for _ in 0..12 { u = q_sub(&f, q_mul(&f, &h, u, u), [2, 0, 0, 0]); }
    assert_eq!(u, [0; 4]);
    let v_frob = q_sub(&f, q_pow(&f, &h, y, P), y);
    assert_eq!(v_frob, [0; 4]);
    let k = 10923u64;
    assert_eq!((3 * k) % (4 * B as u64), 1);
    let x_map = q_dickson_pair(&f, &h, w, k).0;
    for &Point(x, yi) in &LEAVES {
        assert_eq!(q_eval(&f, x_map, yi), x);
        let d = f.add(b, yi);
        let e = f.add(c, f.mul(v, yi));
        let l = f.sub(f.sub(f.mul(d, d), f.mul(a, e)), f.mul(3, f.mul(a, a)));
        let kk = f.add(f.mul(f.mul(a, a), f.sub(40, f.mul(yi, yi))),
                       f.mul(d, e));
        assert_ne!(l, 0);
        assert_eq!(x, f.mul(f.neg(kk), f.inv(l)));
    }
    let t_guard = f.add(f.sub(R.1, b), f.mul(a, f.sub(v, R.0)));
    assert_eq!(t_guard, T_EXPECTED);
    let g_guard = f.add(
        f.sub(f.mul(h[1], h[1]), f.mul(f.mul(h[1], h[2]), h[3])),
        f.mul(h[0], f.mul(h[3], h[3])));
    assert_eq!(g_guard, G_EXPECTED);
    assert_ne!(t_guard, 0);
    assert_ne!(g_guard, 0);
    let a_minus_v = f.add(f.sub(f.mul(a, f.mul(v, v)), f.mul(b, v)), c);
    assert_eq!(a_minus_v, f.mul(f.add(R.0, v), t_guard));
    assert_ne!(a_minus_v, 0);
    // Multiplication-by-X matrix in the y-power basis.
    let mut mx = [[0u64; 4]; 4];
    for col in 0..4 {
        let mut basis = [0; 4];
        basis[col] = 1;
        let image = q_mul(&f, &h, x_map, basis);
        for row in 0..4 { mx[row][col] = image[row]; }
    }
    let matrix: [[Poly; 4]; 4] = std::array::from_fn(|row| std::array::from_fn(|col| {
        if row == col { vec![f.neg(mx[row][col]), 1] }
        else { vec![f.neg(mx[row][col])] }
    }));
    let charpoly = det4_polynomial(&f, &matrix);
    let mut expected_charpoly = vec![1];
    for &Point(x, _) in &LEAVES {
        expected_charpoly = p_mul(&f, &expected_charpoly, &[f.neg(x), 1]);
    }
    assert_eq!(charpoly, expected_charpoly);
    let mut disc = 1;
    for i in 0..4 {
        for j in i + 1..4 {
            let gap = f.sub(LEAVES[i].0, LEAVES[j].0);
            disc = f.mul(disc, f.mul(gap, gap));
        }
    }
    assert_eq!(disc, DISC_EXPECTED);
    let matrix_cost = f.snapshot().since(before);
    let total = f.snapshot().since(zero);

    println!("M61_CONTROL_OK p={P} B={B} roots={} columns={} zero_y={} N={N}",
             roots.len(), columns.len(), zero_y_columns);
    println!("R=({}, {}) section=({a},{b},{c},{v}) H={h:?}",
             R.0, R.1);
    println!("T={t_guard} G={g_guard} x_discriminant={disc} k={k}");
    println!("ops_setup adds={} muls={} inversions={} group_add_calls={}",
             setup.adds, setup.muls, setup.inversions, setup.group_add_calls);
    println!("ops_replay adds={} muls={} inversions={} group_add_calls={}",
             replay.adds, replay.muls, replay.inversions, replay.group_add_calls);
    println!("ops_order_validation adds={} muls={} inversions={} group_add_calls={}",
             order_validation.adds, order_validation.muls,
             order_validation.inversions, order_validation.group_add_calls);
    println!("ops_matrix adds={} muls={} inversions={} group_add_calls={}",
             matrix_cost.adds, matrix_cost.muls, matrix_cost.inversions,
             matrix_cost.group_add_calls);
    println!("ops_total adds={} muls={} inversions={} group_add_calls={}",
             total.adds, total.muls, total.inversions, total.group_add_calls);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_y_zero_resultant_and_quotient() {
        let f = Field::new(31);
        let r = Point(14, 13);
        let h = resultant_h(&f, r, 12, 2, 29, 2);
        assert_eq!(h, [0, 23, 12, 6, 1]);
        let y = [0, 1, 0, 0];
        let w = q_sub(&f, q_mul(&f, &h, y, y), [9, 0, 0, 0]); // 40 mod 31
        let mut u = w;
        for _ in 0..3 { u = q_sub(&f, q_mul(&f, &h, u, u), [2, 0, 0, 0]); }
        assert_eq!(u, [0; 4]);
        assert_eq!(q_sub(&f, q_pow(&f, &h, y, 31), y), [0; 4]);
    }

    #[test]
    fn torus_trace_dickson_small() {
        let f = Field::new(31);
        // 2+11i has norm one and order 32 in F_31[i].
        let z = C(2, 11);
        assert_eq!(f.add(f.mul(z.0, z.0), f.mul(z.1, z.1)), 1);
        assert_eq!(c_pow(&f, z, 32), C(1, 0));
        assert_eq!(c_pow(&f, z, 16), C(30, 0));
        let x = f.add(z.0, z.0);
        let d8 = (0..3).fold(x, |a, _| f.sub(f.mul(a, a), 2));
        assert_eq!(d8, 0);
    }
}
