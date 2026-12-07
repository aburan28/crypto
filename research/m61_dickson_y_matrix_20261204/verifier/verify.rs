//! Independent replay for the frozen E40 Dickson y-chart experiment.
//!
//! Compile: rustc -O -D warnings verify.rs -o verify
//! Run:     verify --controls
//!          verify --partial CASE.tsv [CASE.tsv ...]
//!          verify CASE.tsv [CASE.tsv ...]
//!
//! This standalone program does not import the producer or its crate. It
//! computes the y-resultant as the determinant of multiplication by F in
//! Fp[y][x]/(x^3-3x+40-y^2), reconstructs the two quotient conditions,
//! and scans the small toy field for exact signed four-column truth.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug)]
struct Fp {
    p: u64,
}

impl Fp {
    fn add(self, a: u64, b: u64) -> u64 {
        ((a as u128 + b as u128) % self.p as u128) as u64
    }
    fn neg(self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    fn sub(self, a: u64, b: u64) -> u64 {
        self.add(a, self.neg(b))
    }
    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut out = 1;
        while e > 0 {
            if e & 1 != 0 {
                out = self.mul(out, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        out
    }
    fn inv(self, a: u64) -> Result<u64, String> {
        if a == 0 {
            Err("zero inverse".into())
        } else {
            Ok(self.pow(a, self.p - 2))
        }
    }
    fn rhs(self, x: u64) -> u64 {
        self.add(
            self.sub(self.mul(self.mul(x, x), x), self.mul(3 % self.p, x)),
            40 % self.p,
        )
    }
    fn on_curve(self, q: Point) -> bool {
        q.x < self.p && q.y < self.p && self.mul(q.y, q.y) == self.rhs(q.x)
    }
    fn point_add(self, aa: Option<Point>, bb: Option<Point>) -> Option<Point> {
        let (Some(a), Some(b)) = (aa, bb) else {
            return aa.or(bb);
        };
        if a.x == b.x && self.add(a.y, b.y) == 0 {
            return None;
        }
        let slope = if a.x == b.x {
            let num = self.sub(self.mul(3 % self.p, self.mul(a.x, a.x)), 3 % self.p);
            self.mul(
                num,
                self.inv(self.mul(2, a.y))
                    .expect("nonzero doubling denominator"),
            )
        } else {
            self.mul(
                self.sub(b.y, a.y),
                self.inv(self.sub(b.x, a.x))
                    .expect("nonzero chord denominator"),
            )
        };
        let x = self.sub(self.sub(self.mul(slope, slope), a.x), b.x);
        let y = self.sub(self.mul(slope, self.sub(a.x, x)), a.y);
        let q = Point { x, y };
        assert!(self.on_curve(q), "group law left E40");
        Some(q)
    }
    fn sum4(self, qs: &[Point; 4]) -> Option<Point> {
        qs.iter()
            .copied()
            .fold(None, |acc, q| self.point_add(acc, Some(q)))
    }
    fn dickson_dyadic(self, x: u64, b: u64) -> u64 {
        let mut d = x;
        for _ in 0..b.trailing_zeros() {
            d = self.sub(self.mul(d, d), 2 % self.p);
        }
        d
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Poly(Vec<u64>);

impl Poly {
    fn zero() -> Self {
        Self(vec![])
    }
    fn constant(c: u64) -> Self {
        if c == 0 {
            Self::zero()
        } else {
            Self(vec![c])
        }
    }
    fn coeff(&self, i: usize) -> u64 {
        *self.0.get(i).unwrap_or(&0)
    }
    fn clean(mut self) -> Self {
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
        self
    }
    fn add(&self, f: Fp, other: &Self) -> Self {
        let mut c = vec![0; self.0.len().max(other.0.len())];
        for (i, v) in c.iter_mut().enumerate() {
            *v = f.add(self.coeff(i), other.coeff(i));
        }
        Self(c).clean()
    }
    fn sub(&self, f: Fp, other: &Self) -> Self {
        let mut c = vec![0; self.0.len().max(other.0.len())];
        for (i, v) in c.iter_mut().enumerate() {
            *v = f.sub(self.coeff(i), other.coeff(i));
        }
        Self(c).clean()
    }
    fn mul(&self, f: Fp, other: &Self) -> Self {
        if self.0.is_empty() || other.0.is_empty() {
            return Self::zero();
        }
        let mut c = vec![0; self.0.len() + other.0.len() - 1];
        for (i, &a) in self.0.iter().enumerate() {
            for (j, &b) in other.0.iter().enumerate() {
                c[i + j] = f.add(c[i + j], f.mul(a, b));
            }
        }
        Self(c).clean()
    }
    fn eval(&self, f: Fp, x: u64) -> u64 {
        self.0
            .iter()
            .rev()
            .fold(0, |acc, &c| f.add(f.mul(acc, x), c))
    }
}

// Columns are F*1, F*x, F*x^2 in basis 1,x,x^2, with x^3=3x+y^2-40.
// The determinant is the norm of F, hence the resultant because the cubic
// is monic. This does not use the producer's explicit resultant formula.
fn norm_resultant(f: Fp, a: u64, b: u64, v: u64, c: u64) -> Poly {
    let e = Poly(vec![c, v]).clean();
    let d = Poly(vec![b, 1]);
    let q = Poly(vec![f.neg(40 % f.p), 0, 1]);
    let aq = q.mul(f, &Poly::constant(a));
    let dq = q.mul(f, &d);
    let e3a = e.add(f, &Poly::constant(f.mul(3, a)));
    let three_d_aq = d.mul(f, &Poly::constant(3 % f.p)).add(f, &aq);
    let m = [
        [e, aq, dq],
        [d.clone(), e3a.clone(), three_d_aq],
        [Poly::constant(a), d, e3a],
    ];
    let pos = m[0][0]
        .mul(f, &m[1][1])
        .mul(f, &m[2][2])
        .add(f, &m[0][1].mul(f, &m[1][2]).mul(f, &m[2][0]))
        .add(f, &m[0][2].mul(f, &m[1][0]).mul(f, &m[2][1]));
    let neg = m[0][2]
        .mul(f, &m[1][1])
        .mul(f, &m[2][0])
        .add(f, &m[0][1].mul(f, &m[1][0]).mul(f, &m[2][2]))
        .add(f, &m[0][0].mul(f, &m[1][2]).mul(f, &m[2][1]));
    pos.sub(f, &neg)
}

fn section_c(f: Fp, r: Point, a: u64, b: u64, v: u64) -> u64 {
    f.sub(
        f.mul(r.y, f.add(r.x, v)),
        f.add(f.mul(a, f.mul(r.x, r.x)), f.mul(b, r.x)),
    )
}

fn quotient_h(f: Fp, j: &Poly, s: u64) -> Result<[u64; 4], String> {
    if j.0.len() != 6 || j.coeff(5) != 1 {
        return Err(format!("non-monic quintic resultant {j:?}"));
    }
    let mut h = [0; 4];
    let mut next = 1;
    for i in (0..4).rev() {
        h[i] = f.sub(j.coeff(i + 1), f.mul(s, next));
        next = h[i];
    }
    if j.coeff(0) != f.mul(s, h[0]) {
        return Err("resultant lacks known y+s factor".into());
    }
    Ok(h)
}

#[derive(Clone, Copy, Debug)]
struct QRing {
    f: Fp,
    h: [u64; 4],
}
type Q = [u64; 4];

impl QRing {
    fn z(self) -> Q {
        [0; 4]
    }
    fn one(self) -> Q {
        [1, 0, 0, 0]
    }
    fn y(self) -> Q {
        [0, 1, 0, 0]
    }
    fn c(self, x: u64) -> Q {
        [x, 0, 0, 0]
    }
    fn sub(self, a: Q, b: Q) -> Q {
        std::array::from_fn(|i| self.f.sub(a[i], b[i]))
    }
    fn mul(self, a: Q, b: Q) -> Q {
        let mut z = [0; 7];
        for i in 0..4 {
            for j in 0..4 {
                z[i + j] = self.f.add(z[i + j], self.f.mul(a[i], b[j]));
            }
        }
        for k in (4..=6).rev() {
            let t = z[k];
            for j in 0..4 {
                z[k - 4 + j] = self.f.sub(z[k - 4 + j], self.f.mul(t, self.h[j]));
            }
        }
        [z[0], z[1], z[2], z[3]]
    }
    fn pow(self, mut a: Q, mut n: u64) -> Q {
        let mut out = self.one();
        while n > 0 {
            if n & 1 != 0 {
                out = self.mul(out, a);
            }
            a = self.mul(a, a);
            n >>= 1;
        }
        out
    }
    // Fast-doubling pair (D_n, D_{n+1}), with D_0=2 and D_1=u.
    fn dickson_pair(self, u: Q, n: u64) -> (Q, Q) {
        if n == 0 {
            return (self.c(2 % self.f.p), u);
        }
        let (dn, dn1) = self.dickson_pair(u, n / 2);
        let even = self.sub(self.mul(dn, dn), self.c(2 % self.f.p));
        let odd = self.sub(self.mul(dn, dn1), u);
        if n & 1 == 0 {
            (even, odd)
        } else {
            (odd, self.sub(self.mul(dn1, dn1), self.c(2 % self.f.p)))
        }
    }
    fn dickson(self, u: Q, n: u64) -> Q {
        self.dickson_pair(u, n).0
    }
    fn eval(self, a: Q, y: u64) -> u64 {
        a.iter()
            .rev()
            .fold(0, |acc, &c| self.f.add(self.f.mul(acc, y), c))
    }
    fn h_roots(self) -> Vec<u64> {
        let h = Poly(vec![self.h[0], self.h[1], self.h[2], self.h[3], 1]);
        (0..self.f.p).filter(|&y| h.eval(self.f, y) == 0).collect()
    }
}

#[derive(Debug)]
struct Geometry {
    h: [u64; 4],
    u_zero: bool,
    v_zero: bool,
    x_disc: Option<u64>,
    roots_y: Vec<u64>,
    points: Option<[Point; 4]>,
    invertible_l: Option<bool>,
    x_maps_equal: Option<bool>,
    g_guard: u64,
    a_guard: u64,
    linear_guard: u64,
}

fn geometry(
    f: Fp,
    bdeg: u64,
    target: Point,
    a: u64,
    b: u64,
    v: u64,
    c: u64,
) -> Result<Geometry, String> {
    let j = norm_resultant(f, a, b, v, c);
    let h = quotient_h(f, &j, target.y)?;
    let ring = QRing { f, h };
    let y = ring.y();
    let u = ring.sub(ring.mul(y, y), ring.c(40 % f.p));
    let u_zero = ring.dickson(u, bdeg) == ring.z();
    let v_zero = ring.pow(y, f.p) == y;
    let roots_y = ring.h_roots();
    if v_zero != (roots_y.len() == 4) {
        return Err("Frobenius/root-count disagreement".into());
    }
    let g_guard = f.add(
        f.sub(f.mul(h[1], h[1]), f.mul(f.mul(h[1], h[2]), h[3])),
        f.mul(h[0], f.mul(h[3], h[3])),
    );
    let a_guard = f.add(f.sub(f.mul(a, f.mul(v, v)), f.mul(b, v)), c);
    let linear_guard = f.add(f.sub(target.y, b), f.mul(a, f.sub(v, target.x)));
    if a_guard != f.mul(f.add(target.x, v), linear_guard) {
        return Err("factored A(-v) identity failed".into());
    }
    let mut x_disc = None;
    let mut points = None;
    let mut invertible_l = None;
    let mut x_maps_equal = None;
    if v_zero {
        let k = (1..4 * bdeg)
            .find(|k| (3 * k) % (4 * bdeg) == 1)
            .ok_or_else(|| "no inverse 3 modulo 4B".to_string())?;
        let xm = ring.dickson(u, k);
        let xs: Vec<u64> = roots_y.iter().map(|&yy| ring.eval(xm, yy)).collect();
        let mut disc = 1;
        for i in 0..4 {
            for j in i + 1..4 {
                let diff = f.sub(xs[i], xs[j]);
                disc = f.mul(disc, f.mul(diff, diff));
            }
        }
        x_disc = Some(disc);
        let four = std::array::from_fn(|i| Point {
            x: xs[i],
            y: roots_y[i],
        });
        points = Some(four);
        let mut all_invertible = true;
        let mut maps_equal = true;
        for (i, &yy) in roots_y.iter().enumerate() {
            let d = f.add(b, yy);
            let e = f.add(c, f.mul(v, yy));
            let l = f.sub(f.sub(f.mul(d, d), f.mul(a, e)), f.mul(3, f.mul(a, a)));
            let kk = f.add(
                f.mul(f.mul(a, a), f.sub(40 % f.p, f.mul(yy, yy))),
                f.mul(d, e),
            );
            if l == 0 {
                all_invertible = false;
            } else if f.mul(f.neg(kk), f.inv(l)?) != xs[i] {
                maps_equal = false;
            }
        }
        invertible_l = Some(all_invertible);
        x_maps_equal = if all_invertible {
            Some(maps_equal)
        } else {
            None
        };
    }
    if u_zero
        && v_zero
        && f.dickson_dyadic(target.x, bdeg) != 0
        && (invertible_l != Some(true)
            || x_maps_equal != Some(true)
            || (g_guard == 0) != (x_disc == Some(0))
            || (a_guard == 0) != (x_disc == Some(0))
            || (linear_guard == 0) != (x_disc == Some(0)))
    {
        return Err("invertibility, x maps or cheap guards disagree".into());
    }
    Ok(Geometry {
        h,
        u_zero,
        v_zero,
        x_disc,
        roots_y,
        points,
        invertible_l,
        x_maps_equal,
        g_guard,
        a_guard,
        linear_guard,
    })
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d <= n / d {
        if n % d == 0 {
            return false;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    true
}

#[derive(Clone, Debug)]
struct Column {
    x: u64,
    ys: Vec<u64>,
}

#[derive(Debug)]
struct Truth {
    f: Fp,
    roots: BTreeSet<u64>,
    columns: Vec<Column>,
    curve_order: u64,
    tuples: u64,
    by_sum: BTreeMap<Option<Point>, BTreeSet<[Point; 4]>>,
}

fn build_truth(p: u64, b: u64) -> Result<Truth, String> {
    if p > 1_000_000 || !is_prime(p) || p % 12 != 7 || p == 7 || p == 19 {
        return Err(format!("unsupported or singular toy prime {p}"));
    }
    if !(4..=16).contains(&b) || !b.is_power_of_two() || (p + 1) % (4 * b) != 0 {
        return Err(format!("unsupported Dickson degree p={p} B={b}"));
    }
    let f = Fp { p };
    let mut roots = BTreeSet::new();
    let mut columns = Vec::new();
    let mut curve_order = 1;
    for x in 0..p {
        let z = f.rhs(x);
        let legendre = if z == 0 { 0 } else { f.pow(z, (p - 1) / 2) };
        curve_order += if z == 0 {
            1
        } else if legendre == 1 {
            2
        } else {
            0
        };
        if f.dickson_dyadic(x, b) != 0 {
            continue;
        }
        roots.insert(x);
        if z == 0 {
            columns.push(Column { x, ys: vec![0] });
        } else if legendre == 1 {
            let y = f.pow(z, (p + 1) / 4);
            if f.mul(y, y) != z {
                return Err(format!("square root failed p={p} x={x}"));
            }
            let mut ys = vec![y, f.neg(y)];
            ys.sort_unstable();
            columns.push(Column { x, ys });
        }
    }
    if roots.len() != b as usize {
        return Err(format!("expected {b} roots, found {}", roots.len()));
    }
    let mut by_sum: BTreeMap<Option<Point>, BTreeSet<[Point; 4]>> = BTreeMap::new();
    let mut tuples = 0;
    for i in 0..columns.len() {
        for j in i + 1..columns.len() {
            for k in j + 1..columns.len() {
                for l in k + 1..columns.len() {
                    let cs = [&columns[i], &columns[j], &columns[k], &columns[l]];
                    for &y0 in &cs[0].ys {
                        for &y1 in &cs[1].ys {
                            for &y2 in &cs[2].ys {
                                for &y3 in &cs[3].ys {
                                    let qs = [
                                        Point { x: cs[0].x, y: y0 },
                                        Point { x: cs[1].x, y: y1 },
                                        Point { x: cs[2].x, y: y2 },
                                        Point { x: cs[3].x, y: y3 },
                                    ];
                                    by_sum.entry(f.sum4(&qs)).or_default().insert(qs);
                                    tuples += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(Truth {
        f,
        roots,
        columns,
        curve_order,
        tuples,
        by_sum,
    })
}

fn canonical(mut points: [Point; 4]) -> [Point; 4] {
    points.sort_unstable_by_key(|q| (q.x, q.y));
    points
}

fn point_valid(
    f: Fp,
    bdeg: u64,
    target: Point,
    a: u64,
    b: u64,
    v: u64,
    c: u64,
    qs: [Point; 4],
) -> bool {
    let mut xs = BTreeSet::new();
    for q in qs {
        if !f.on_curve(q) || f.dickson_dyadic(q.x, bdeg) != 0 || !xs.insert(q.x) {
            return false;
        }
        let section = f.add(
            f.add(f.mul(a, f.mul(q.x, q.x)), f.mul(f.add(b, q.y), q.x)),
            f.add(c, f.mul(v, q.y)),
        );
        if section != 0 {
            return false;
        }
    }
    f.sum4(&qs) == Some(target)
}

#[derive(Clone, Copy)]
struct Spec {
    id: &'static str,
    p: u64,
    b: u64,
    target: Point,
    columns: usize,
    order: u64,
    sums: usize,
    has_witness: bool,
}

const MANIFEST: [Spec; 13] = [
    Spec {
        id: "p367_b4_pos",
        p: 367,
        b: 4,
        target: Point { x: 26, y: 350 },
        columns: 4,
        order: 399,
        sums: 16,
        has_witness: true,
    },
    Spec {
        id: "p367_b4_miss",
        p: 367,
        b: 4,
        target: Point { x: 4, y: 183 },
        columns: 4,
        order: 399,
        sums: 16,
        has_witness: false,
    },
    Spec {
        id: "p8191_b4_miss",
        p: 8191,
        b: 4,
        target: Point { x: 0, y: 2791 },
        columns: 2,
        order: 8024,
        sums: 0,
        has_witness: false,
    },
    Spec {
        id: "p8191_b8_pos",
        p: 8191,
        b: 8,
        target: Point { x: 6414, y: 4782 },
        columns: 5,
        order: 8024,
        sums: 80,
        has_witness: true,
    },
    Spec {
        id: "p8191_b8_miss",
        p: 8191,
        b: 8,
        target: Point { x: 0, y: 2791 },
        columns: 5,
        order: 8024,
        sums: 80,
        has_witness: false,
    },
    Spec {
        id: "p8191_b8_legacy",
        p: 8191,
        b: 8,
        target: Point { x: 5653, y: 7768 },
        columns: 5,
        order: 8024,
        sums: 80,
        has_witness: true,
    },
    Spec {
        id: "p8191_b16_pos",
        p: 8191,
        b: 16,
        target: Point { x: 8109, y: 7732 },
        columns: 9,
        order: 8024,
        sums: 1894,
        has_witness: true,
    },
    Spec {
        id: "p8191_b16_miss",
        p: 8191,
        b: 16,
        target: Point { x: 1, y: 1857 },
        columns: 9,
        order: 8024,
        sums: 1894,
        has_witness: false,
    },
    Spec {
        id: "p131071_b4_miss",
        p: 131071,
        b: 4,
        target: Point { x: 0, y: 49533 },
        columns: 3,
        order: 131017,
        sums: 0,
        has_witness: false,
    },
    Spec {
        id: "p131071_b8_pos",
        p: 131071,
        b: 8,
        target: Point {
            x: 108224,
            y: 47405,
        },
        columns: 4,
        order: 131017,
        sums: 16,
        has_witness: true,
    },
    Spec {
        id: "p131071_b8_miss",
        p: 131071,
        b: 8,
        target: Point { x: 0, y: 49533 },
        columns: 4,
        order: 131017,
        sums: 16,
        has_witness: false,
    },
    Spec {
        id: "p131071_b16_pos",
        p: 131071,
        b: 16,
        target: Point {
            x: 127649,
            y: 31352,
        },
        columns: 8,
        order: 131017,
        sums: 1120,
        has_witness: true,
    },
    Spec {
        id: "p131071_b16_miss",
        p: 131071,
        b: 16,
        target: Point { x: 0, y: 49533 },
        columns: 8,
        order: 131017,
        sums: 1120,
        has_witness: false,
    },
];

#[derive(Clone, Copy)]
struct Control {
    id: &'static str,
    p: u64,
    bdeg: u64,
    target: Point,
    a: u64,
    b: u64,
    v: u64,
    c: u64,
    h: [u64; 4],
    kind: &'static str,
}

const CONTROLS: [Control; 6] = [
    Control {
        id: "control_planted",
        p: 8191,
        bdeg: 8,
        target: Point { x: 5653, y: 7768 },
        a: 1557,
        b: 1926,
        v: 7501,
        c: 6294,
        h: [3182, 7824, 2931, 5583],
        kind: "valid",
    },
    Control {
        id: "control_duplicate_column",
        p: 8191,
        bdeg: 8,
        target: Point { x: 7334, y: 6051 },
        a: 4646,
        b: 3550,
        v: 6154,
        c: 1934,
        h: [2371, 7459, 1234, 6293],
        kind: "duplicate",
    },
    Control {
        id: "control_nonrational_fibre",
        p: 8191,
        bdeg: 8,
        target: Point { x: 5653, y: 7768 },
        a: 1,
        b: 7871,
        v: 976,
        c: 877,
        h: [0; 4],
        kind: "nonrational",
    },
    Control {
        id: "control_noninvertible",
        p: 8191,
        bdeg: 8,
        target: Point { x: 5653, y: 7768 },
        a: 1,
        b: 945,
        v: 16,
        c: 5296,
        h: [3170, 2126, 7450, 3211],
        kind: "noninvertible",
    },
    Control {
        id: "control_zero_y_valid",
        p: 31,
        bdeg: 8,
        target: Point { x: 14, y: 13 },
        a: 12,
        b: 2,
        v: 2,
        c: 29,
        h: [0, 23, 12, 6],
        kind: "valid_zero_y",
    },
    Control {
        id: "control_zero_y_duplicate",
        p: 31,
        bdeg: 8,
        target: Point { x: 25, y: 11 },
        a: 26,
        b: 5,
        v: 20,
        c: 23,
        h: [0, 4, 26, 24],
        kind: "duplicate_zero_y",
    },
];

fn control_spec(id: &str) -> Option<Control> {
    CONTROLS.iter().copied().find(|s| s.id == id)
}

fn trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn x_gcd_degree(f: Fp, aa: Vec<u64>, bb: Vec<u64>) -> Result<usize, String> {
    let mut a = trim(aa);
    let mut b = trim(bb);
    while !b.is_empty() {
        let inv = f.inv(*b.last().expect("nonempty divisor"))?;
        while a.len() >= b.len() && !a.is_empty() {
            let shift = a.len() - b.len();
            let lead = f.mul(*a.last().expect("nonempty dividend"), inv);
            for (i, &coeff) in b.iter().enumerate() {
                a[i + shift] = f.sub(a[i + shift], f.mul(lead, coeff));
            }
            a = trim(a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    if a.is_empty() {
        return Err("zero x-gcd".into());
    }
    Ok(a.len() - 1)
}

fn check_control(c: Control) -> Result<(), String> {
    let f = Fp { p: c.p };
    if !f.on_curve(c.target) || section_c(f, c.target, c.a, c.b, c.v) != c.c {
        return Err(format!("{}: target/section invalid", c.id));
    }
    let g =
        geometry(f, c.bdeg, c.target, c.a, c.b, c.v, c.c).map_err(|e| format!("{}: {e}", c.id))?;
    if c.kind != "nonrational" && g.h != c.h {
        return Err(format!("{}: H mismatch {:?} != {:?}", c.id, g.h, c.h));
    }
    let truth = build_truth(c.p, c.bdeg)?;
    match c.kind {
        "valid" | "valid_zero_y" => {
            if !g.u_zero
                || !g.v_zero
                || g.x_disc == Some(0)
                || g.invertible_l != Some(true)
                || g.x_maps_equal != Some(true)
                || g.g_guard == 0
                || g.a_guard == 0
                || g.linear_guard == 0
            {
                return Err(format!("{}: valid control guard mismatch {g:?}", c.id));
            }
            if c.kind == "valid" && g.x_disc != Some(388) {
                return Err("planted discriminant is not 388".into());
            }
            if c.kind == "valid_zero_y" && (g.g_guard != 20 || !g.roots_y.contains(&0)) {
                return Err("zero-y valid guard/root mismatch".into());
            }
            let qs = g.points.ok_or_else(|| format!("{}: no points", c.id))?;
            if !point_valid(f, c.bdeg, c.target, c.a, c.b, c.v, c.c, qs)
                || !truth
                    .by_sum
                    .get(&Some(c.target))
                    .is_some_and(|set| set.contains(&canonical(qs)))
            {
                return Err(format!(
                    "{}: independently recovered relation invalid",
                    c.id
                ));
            }
        }
        "duplicate" | "duplicate_zero_y" => {
            if !g.u_zero
                || !g.v_zero
                || g.x_disc != Some(0)
                || g.g_guard != 0
                || g.a_guard != 0
                || g.linear_guard != 0
            {
                return Err(format!("{}: duplicate guard mismatch {g:?}", c.id));
            }
            if c.kind == "duplicate" && truth.by_sum.contains_key(&Some(c.target)) {
                return Err("duplicate target unexpectedly has distinct-column truth".into());
            }
            if c.kind == "duplicate_zero_y" && !g.roots_y.contains(&0) {
                return Err("zero-y duplicate lacks root 0".into());
            }
        }
        "nonrational" => {
            let j = norm_resultant(f, c.a, c.b, c.v, c.c);
            let y = 1614;
            let deriv = (1..j.0.len()).fold(0, |acc, i| {
                f.add(
                    acc,
                    f.mul(
                        (i as u64) % f.p,
                        f.mul(j.coeff(i), f.pow(y, (i - 1) as u64)),
                    ),
                )
            });
            let qx = vec![f.sub(40 % f.p, f.mul(y, y)), f.neg(3), 0, 1];
            let sx = vec![f.add(c.c, f.mul(c.v, y)), f.add(c.b, y), c.a];
            let gcd_degree = x_gcd_degree(f, qx, sx)?;
            let common_rational = (0..f.p).any(|x| {
                f.rhs(x) == f.mul(y, y)
                    && f.add(
                        f.add(f.mul(c.a, f.mul(x, x)), f.mul(f.add(c.b, y), x)),
                        f.add(c.c, f.mul(c.v, y)),
                    ) == 0
            });
            if j.eval(f, y) != 0 || deriv != 0 || g.v_zero || gcd_degree != 2 || common_rational {
                return Err("nonrational fibre not repeated / V did not reject".into());
            }
        }
        "noninvertible" => {
            let l_zeros: Vec<u64> = g
                .roots_y
                .iter()
                .copied()
                .filter(|&y| {
                    let d = f.add(c.b, y);
                    let e = f.add(c.c, f.mul(c.v, y));
                    f.sub(f.sub(f.mul(d, d), f.mul(c.a, e)), f.mul(3, f.mul(c.a, c.a))) == 0
                })
                .collect();
            if !g.v_zero || g.invertible_l != Some(false) || l_zeros != [423] || g.u_zero {
                return Err(format!("noninvertible control guard mismatch {g:?}"));
            }
        }
        _ => return Err(format!("unknown control kind {}", c.kind)),
    }
    println!(
        "CONTROL_OK {} U={} V={} disc={} G={} A={} linear={} roots={:?}",
        c.id,
        g.u_zero as u8,
        g.v_zero as u8,
        g.x_disc.map_or("-".to_string(), |v| v.to_string()),
        g.g_guard,
        g.a_guard,
        g.linear_guard,
        g.roots_y
    );
    Ok(())
}

fn check_prime_class() -> Result<(), String> {
    let f = Fp { p: 47 };
    if 47 % 12 == 7 || f.dickson_dyadic(44, 4) != 0 {
        return Err("prime-class premise unexpectedly holds".into());
    }
    for y in [15, 32] {
        if f.sub(f.mul(y, y), 40) != 44 {
            return Err("prime-class y premise failed".into());
        }
    }
    for (x, d) in [(9, 35), (18, 0), (20, 12)] {
        if f.rhs(x) != f.mul(15, 15) || f.dickson_dyadic(x, 4) != d {
            return Err(format!("prime-class x={x} mismatch"));
        }
    }
    println!("CONTROL_OK control_prime_class y_only_overaccepts=2");
    Ok(())
}

fn guard_miss_survivors() -> Result<BTreeSet<(u64, u64, u64)>, String> {
    let f = Fp { p: 31 };
    let target = Point { x: 13, y: 11 };
    if !f.on_curve(target) || f.dickson_dyadic(target.x, 8) == 0 {
        return Err("guard-miss target fails curve/outside-base premise".into());
    }
    let truth = build_truth(31, 8)?;
    if truth.by_sum.contains_key(&Some(target)) {
        return Err("guard-miss has exact distinct-column truth".into());
    }
    let mut survivors = BTreeSet::new();
    for a in 0..31 {
        for b in 0..31 {
            for v in 0..31 {
                let c = section_c(f, target, a, b, v);
                let g = geometry(f, 8, target, a, b, v, c)?;
                if g.u_zero && g.v_zero {
                    if g.x_disc != Some(0)
                        || g.g_guard != 0
                        || g.a_guard != 0
                        || g.linear_guard != 0
                    {
                        return Err(format!(
                            "guard-miss survivor ({a},{b},{v}) evades duplicate guard"
                        ));
                    }
                    survivors.insert((a, b, v));
                }
            }
        }
    }
    if survivors.len() != 5 {
        return Err(format!(
            "guard-miss survivor count {} != 5",
            survivors.len()
        ));
    }
    println!("CONTROL_OK control_guard_miss triples=29791 survivors={survivors:?} exact_witness=0");
    Ok(survivors)
}

fn check_controls() -> Result<usize, String> {
    for c in CONTROLS {
        check_control(c)?;
    }
    check_prime_class()?;
    guard_miss_survivors()?;
    Ok(8)
}

#[derive(Debug)]
struct Candidate {
    a: u64,
    b: u64,
    v: u64,
    c: u64,
    h: [u64; 4],
    u_zero: bool,
    v_zero: bool,
    x_disc: Option<u64>,
    accepted: bool,
    points: Option<[Point; 4]>,
}

#[derive(Debug)]
struct Case {
    id: String,
    p: u64,
    bdeg: u64,
    target: Point,
    verdict: String,
    candidate_count: usize,
    complete: bool,
    candidates: Vec<Candidate>,
}

fn num(s: &str, name: &str) -> Result<u64, String> {
    s.parse::<u64>().map_err(|_| format!("bad {name}: {s}"))
}
fn bit(s: &str, name: &str) -> Result<bool, String> {
    match s {
        "0" => Ok(false),
        "1" => Ok(true),
        _ => Err(format!("bad {name}: {s}")),
    }
}
fn maybe_num(s: &str, name: &str) -> Result<Option<u64>, String> {
    if s == "-" {
        Ok(None)
    } else {
        num(s, name).map(Some)
    }
}

fn parse_file(path: &str) -> Result<Vec<Case>, String> {
    let input = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let mut cases: Vec<Case> = vec![];
    for (line_i, line) in input.lines().enumerate() {
        let t: Vec<_> = line.split('\t').collect();
        let loc = format!("{path}:{}", line_i + 1);
        match t.first().copied() {
            Some("case") if t.len() == 9 => {
                if !matches!(
                    t[6],
                    "solutions"
                        | "miss"
                        | "geometric_refusal"
                        | "undetermined"
                        | "construction_only"
                        | "control"
                ) {
                    return Err(format!("{loc}: unknown verdict {}", t[6]));
                }
                cases.push(Case {
                    id: t[1].to_string(),
                    p: num(t[2], "p")?,
                    bdeg: num(t[3], "B")?,
                    target: Point {
                        x: num(t[4], "target x")?,
                        y: num(t[5], "target y")?,
                    },
                    verdict: t[6].to_string(),
                    candidate_count: num(t[7], "candidate_count")? as usize,
                    complete: bit(t[8], "complete_flag")?,
                    candidates: vec![],
                });
            }
            Some("candidate") if t.len() == 22 => {
                let Some(case) = cases.last_mut() else {
                    return Err(format!("{loc}: candidate before case"));
                };
                if t[1] != case.id {
                    return Err(format!("{loc}: candidate ID mismatch"));
                }
                let h = [
                    num(t[6], "h0")?,
                    num(t[7], "h1")?,
                    num(t[8], "h2")?,
                    num(t[9], "h3")?,
                ];
                let mut fields = [None; 8];
                for i in 0..8 {
                    fields[i] = maybe_num(t[14 + i], "point field")?;
                }
                let points = if fields.iter().all(Option::is_none) {
                    None
                } else if fields.iter().all(Option::is_some) {
                    Some(std::array::from_fn(|i| Point {
                        x: fields[2 * i].unwrap(),
                        y: fields[2 * i + 1].unwrap(),
                    }))
                } else {
                    return Err(format!("{loc}: partial point tuple"));
                };
                case.candidates.push(Candidate {
                    a: num(t[2], "a")?,
                    b: num(t[3], "b")?,
                    v: num(t[4], "v")?,
                    c: num(t[5], "c")?,
                    h,
                    u_zero: bit(t[10], "u_zero")?,
                    v_zero: bit(t[11], "v_zero")?,
                    x_disc: maybe_num(t[12], "x_discriminant")?,
                    accepted: bit(t[13], "accepted")?,
                    points,
                });
            }
            _ => return Err(format!("{loc}: malformed row with {} fields", t.len())),
        }
    }
    if cases.is_empty() {
        return Err(format!("{path}: no cases"));
    }
    for case in &cases {
        if case.id.is_empty() || case.candidates.len() != case.candidate_count {
            return Err(format!(
                "{}: bad ID or candidate count {} != {}",
                case.id,
                case.candidates.len(),
                case.candidate_count
            ));
        }
    }
    Ok(cases)
}

fn verify_candidate(case: &Case, cand: &Candidate, truth: &Truth) -> Result<bool, String> {
    let f = truth.f;
    for (name, v) in [
        ("a", cand.a),
        ("b", cand.b),
        ("v", cand.v),
        ("c", cand.c),
        ("h0", cand.h[0]),
        ("h1", cand.h[1]),
        ("h2", cand.h[2]),
        ("h3", cand.h[3]),
    ] {
        if v >= f.p {
            return Err(format!("{}: {name} out of field", case.id));
        }
    }
    if section_c(f, case.target, cand.a, cand.b, cand.v) != cand.c {
        return Err(format!("{}: c disagrees with target section", case.id));
    }
    let g = geometry(f, case.bdeg, case.target, cand.a, cand.b, cand.v, cand.c)
        .map_err(|e| format!("{}: {e}", case.id))?;
    if g.h != cand.h
        || g.u_zero != cand.u_zero
        || g.v_zero != cand.v_zero
        || g.x_disc != cand.x_disc
    {
        return Err(format!(
            "{}: determinant/matrix/guard mismatch: {g:?}, candidate={cand:?}",
            case.id
        ));
    }
    if let Some(qs) = cand.points {
        let Some(recovered) = g.points else {
            return Err(format!("{}: points supplied for nonsplit H", case.id));
        };
        if canonical(qs) != canonical(recovered) {
            return Err(format!(
                "{}: point fields differ from recovered x/y",
                case.id
            ));
        }
    }
    let admissible = g.u_zero
        && g.v_zero
        && g.x_disc.is_some_and(|d| d != 0)
        && g.invertible_l == Some(true)
        && g.x_maps_equal == Some(true)
        && g.points.is_some_and(|qs| {
            point_valid(
                f,
                case.bdeg,
                case.target,
                cand.a,
                cand.b,
                cand.v,
                cand.c,
                qs,
            )
        });
    if admissible != cand.accepted {
        return Err(format!(
            "{}: accepted bit disagrees with independent point/section replay",
            case.id
        ));
    }
    if cand.accepted {
        let qs = cand
            .points
            .ok_or_else(|| format!("{}: accepted witness missing point fields", case.id))?;
        if !truth
            .by_sum
            .get(&Some(case.target))
            .is_some_and(|set| set.contains(&canonical(qs)))
        {
            return Err(format!(
                "{}: accepted witness absent from exact signed truth",
                case.id
            ));
        }
    }
    Ok(admissible)
}

fn verify_case(case: &Case, cache: &mut BTreeMap<(u64, u64), Truth>) -> Result<bool, String> {
    if case.id == "control_prime_class" {
        if case.p != 47
            || case.bdeg != 4
            || case.target != (Point { x: 0, y: 0 })
            || case.verdict != "control"
            || case.complete
            || case.candidate_count != 0
        {
            return Err("prime-class control receipt mismatch".into());
        }
        return Ok(false);
    }
    if case.id == "control_guard_miss" {
        if case.p != 31
            || case.bdeg != 8
            || case.target != (Point { x: 13, y: 11 })
            || case.verdict != "control"
            || case.complete
            || case.candidate_count != 5
        {
            return Err("guard-miss control receipt header mismatch".into());
        }
        let truth = if let Some(t) = cache.get(&(31, 8)) {
            t
        } else {
            cache.insert((31, 8), build_truth(31, 8)?);
            cache.get(&(31, 8)).expect("inserted guard-miss truth")
        };
        let survivors = guard_miss_survivors()?;
        let mut emitted = BTreeSet::new();
        for cand in &case.candidates {
            if verify_candidate(case, cand, truth)? {
                return Err("guard-miss emitted accepted witness".into());
            }
            emitted.insert((cand.a, cand.b, cand.v));
        }
        if emitted != survivors {
            return Err(format!("guard-miss survivor set mismatch: {emitted:?}"));
        }
        return Ok(false);
    }
    let control = control_spec(&case.id);
    let spec = MANIFEST.iter().find(|s| s.id == case.id);
    if let Some(c) = control {
        if case.p != c.p
            || case.bdeg != c.bdeg
            || case.target != c.target
            || case.verdict != "control"
            || case.complete
            || case.candidates.len() != 1
        {
            return Err(format!("{}: fixed control header mismatch", case.id));
        }
        let cand = &case.candidates[0];
        if (cand.a, cand.b, cand.v, cand.c) != (c.a, c.b, c.v, c.c) {
            return Err(format!("{}: fixed control parameter mismatch", case.id));
        }
    } else if let Some(s) = spec {
        if case.p != s.p || case.bdeg != s.b || case.target != s.target {
            return Err(format!("{}: fixed panel coordinate mismatch", case.id));
        }
    } else {
        return Err(format!("{}: unknown fixture", case.id));
    }
    let truth = if let Some(t) = cache.get(&(case.p, case.bdeg)) {
        t
    } else {
        let t = build_truth(case.p, case.bdeg)?;
        cache.insert((case.p, case.bdeg), t);
        cache.get(&(case.p, case.bdeg)).expect("inserted truth")
    };
    if !truth.f.on_curve(case.target) || truth.f.dickson_dyadic(case.target.x, case.bdeg) == 0 {
        return Err(format!("{}: target invalid or in base", case.id));
    }
    if let Some(s) = spec {
        if truth.roots.len() != s.b as usize
            || truth.columns.len() != s.columns
            || truth.curve_order != s.order
            || truth.by_sum.len() != s.sums
            || truth.by_sum.contains_key(&Some(case.target)) != s.has_witness
        {
            return Err(format!(
                "{}: independent toy census/truth mismatch: columns={} order={} sums={} tuples={}",
                case.id,
                truth.columns.len(),
                truth.curve_order,
                truth.by_sum.len(),
                truth.tuples
            ));
        }
    }
    let mut accepted = 0;
    let mut accepted_tuples = BTreeSet::new();
    for cand in &case.candidates {
        if verify_candidate(case, cand, truth)? {
            accepted += 1;
            accepted_tuples.insert(canonical(
                cand.points.expect("validated accepted point tuple"),
            ));
        }
    }
    if case.verdict == "control" {
        return Ok(false);
    }
    match case.verdict.as_str() {
        "solutions" => {
            if !case.complete || accepted == 0 || !truth.by_sum.contains_key(&Some(case.target)) {
                return Err(format!(
                    "{}: uncertified or false solution verdict",
                    case.id
                ));
            }
            if truth.by_sum.get(&Some(case.target)) != Some(&accepted_tuples)
                || accepted_tuples.len() != accepted
            {
                return Err(format!(
                    "{}: complete verdict omitted or duplicated exact toy witnesses",
                    case.id
                ));
            }
        }
        "miss" => {
            if !case.complete || accepted != 0 || truth.by_sum.contains_key(&Some(case.target)) {
                return Err(format!("{}: uncertified or false miss verdict", case.id));
            }
        }
        "geometric_refusal" => {
            if !case.complete || accepted != 0 || truth.columns.len() >= 4 {
                return Err(format!("{}: false geometric refusal", case.id));
            }
        }
        "undetermined" | "construction_only" => {
            if case.complete {
                return Err(format!("{}: censored verdict marked complete", case.id));
            }
        }
        _ => return Err(format!("{}: invalid verdict", case.id)),
    }
    println!(
        "CASE_OK {} verdict={} complete={} accepted={} columns={} tuples={} exact_witness={}",
        case.id,
        case.verdict,
        case.complete as u8,
        accepted,
        truth.columns.len(),
        truth.tuples,
        truth.by_sum.contains_key(&Some(case.target)) as u8
    );
    Ok(!case.complete)
}

fn main_inner() -> Result<(), String> {
    let mut args: Vec<String> = env::args().skip(1).collect();
    let mut partial = false;
    let mut controls_only = false;
    if args.first().is_some_and(|s| s == "--partial") {
        partial = true;
        args.remove(0);
    } else if args.first().is_some_and(|s| s == "--controls") {
        controls_only = true;
        args.remove(0);
    } else if args.first().is_some_and(|s| s == "--control-file") {
        partial = true;
        args.remove(0);
    }
    if controls_only && !args.is_empty() {
        return Err("--controls takes no files".into());
    }
    if !controls_only && args.is_empty() {
        return Err("usage: verify [--controls|--partial|--control-file] FILE.tsv ...".into());
    }
    let controls = check_controls()?;
    let mut cases = vec![];
    for path in &args {
        cases.extend(parse_file(path)?);
    }
    let mut ids = BTreeSet::new();
    let mut cache = BTreeMap::new();
    let mut censored = 0;
    let mut panel_cases = 0;
    for case in &cases {
        if !ids.insert(case.id.clone()) {
            return Err(format!("duplicate fixture {}", case.id));
        }
        if MANIFEST.iter().any(|s| s.id == case.id) {
            panel_cases += 1;
        }
        if verify_case(case, &mut cache)? {
            censored += 1;
        }
    }
    if !partial && !controls_only && panel_cases != MANIFEST.len() {
        return Err(format!(
            "full panel requires {} cases, found {panel_cases}",
            MANIFEST.len()
        ));
    }
    println!(
        "VERIFIER_OK cases={panel_cases} controls={controls} censored={censored} partial={}",
        partial as u8
    );
    Ok(())
}

fn main() {
    if let Err(e) = main_inner() {
        eprintln!("VERIFIER_REJECT {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn determinant_matches_point_evaluation_on_small_field() {
        let f = Fp { p: 367 };
        let target = Point { x: 26, y: 350 };
        let (a, b, v) = (3, 12, 42);
        let c = section_c(f, target, a, b, v);
        let j = norm_resultant(f, a, b, v, c);
        assert_eq!(j.coeff(5), 1);
        assert_eq!(j.eval(f, f.neg(target.y)), 0);
        for y in 0..37 {
            let mut z = 1;
            for x in 0..f.p {
                if f.rhs(x) == f.mul(y, y) {
                    let sec = f.add(
                        f.add(f.mul(a, f.mul(x, x)), f.mul(f.add(b, y), x)),
                        f.add(c, f.mul(v, y)),
                    );
                    z = f.mul(z, sec);
                }
            }
            if z == 0 {
                assert_eq!(j.eval(f, y), 0);
            }
        }
    }
    #[test]
    fn quartic_quotient_is_reduction_ring() {
        let f = Fp { p: 367 };
        let q = QRing { f, h: [7, 5, 3, 2] };
        let y = q.y();
        let y4 = q.pow(y, 4);
        assert_eq!(y4, [f.neg(7), f.neg(5), f.neg(3), f.neg(2)]);
        assert_eq!(q.dickson(y, 1), y);
        assert_eq!(
            q.dickson(y, 4),
            q.sub(
                q.mul(q.sub(q.mul(y, y), q.c(2)), q.sub(q.mul(y, y), q.c(2))),
                q.c(2)
            )
        );
    }
}
