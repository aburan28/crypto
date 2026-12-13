//! surface-sections: native toy check of the section criterion (lemma B) for
//! smoothness on prime-field elliptic curves.
//!
//! Setup. E: y^2 = x^3 + a x + b over F_p with #E(F_p) = N prime. Eight affine
//! points P_1..P_8 with P_1 + ... + P_8 = O, plus P_9 = O = [0:1:0]. The cubics
//! through these nine points form a pencil; its total space, blown up at the
//! nine points, is a rational elliptic surface S -> P^1 whose fibre at t = 0 is E.
//! Sections of S are the (-1)-classes C = d H - sum m_i E_i with
//! sum m_i = 3d - 1 and sum m_i^2 = d^2 + 1 (and the nine exceptional curves).
//! Each class contains exactly one plane curve of degree d with multiplicity
//! m_i at P_i, and its moving intersection point with the fibre at t = 0 is
//! X = -(m_1 P_1 + ... + m_8 P_8) in the group law with origin O.
//!
//! What is checked exactly, per class: the linear system L(d; m) has
//! dimension 1 (uniqueness), and the predicted point X lies on that curve.
//! On a second fibre t != 0 the moving point is computed with the general
//! chord-tangent law (origin O, not a flex there) and checked on the curve.
//!
//! What is measured: coverage of E(F_p) by the specialized sections of height
//! <= h, against (i) the same multiplicity vectors applied to eight random
//! points (null control, two seeds) and (ii) eight points in arithmetic
//! progression in the logarithm (positive control); and the collision pairs
//! of the specialization map on fibre 0 versus fibre t, against chance.
//!
//! No dependencies. Deterministic (SplitMix64). Output: JSON on stdout.

use std::collections::HashMap;
use std::fmt::Write as _;

mod intrinsic;
mod k3;

// ---------------------------------------------------------------- PRNG

struct SplitMix64(u64);
impl SplitMix64 {
    fn new(seed: u64) -> Self {
        SplitMix64(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        // rejection sampling, unbiased
        let zone = u64::MAX - (u64::MAX % n);
        loop {
            let r = self.next_u64();
            if r < zone {
                return r % n;
            }
        }
    }
}

// ---------------------------------------------------------------- F_p

#[derive(Clone, Copy)]
struct Fp {
    p: u64,
}
impl Fp {
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }
    fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }
    fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }
    fn mul(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1u64;
        a %= self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "inverse of zero");
        self.pow(a, self.p - 2)
    }
    fn legendre(&self, a: u64) -> i32 {
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) / 2);
        if r == 1 { 1 } else { -1 }
    }
    /// Tonelli-Shanks square root; None if a is a non-residue.
    fn sqrt(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        let p = self.p;
        if p % 4 == 3 {
            return Some(self.pow(a, (p + 1) / 4));
        }
        let mut q = p - 1;
        let mut s = 0;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q + 1) / 2);
        loop {
            if t == 1 {
                return Some(r);
            }
            let mut i = 0;
            let mut tt = t;
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

// ---------------------------------------------------------------- Weierstrass curve

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct Pt {
    inf: bool,
    x: u64,
    y: u64,
}
const INF: Pt = Pt { inf: true, x: 0, y: 0 };

#[derive(Clone, Copy)]
struct Curve {
    f: Fp,
    a: u64,
    b: u64,
}
impl Curve {
    fn rhs(&self, x: u64) -> u64 {
        let f = &self.f;
        f.add(f.add(f.mul(f.mul(x, x), x), f.mul(self.a, x)), self.b)
    }
    fn neg(&self, q: Pt) -> Pt {
        if q.inf { q } else { Pt { inf: false, x: q.x, y: self.f.neg(q.y) } }
    }
    fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let f = &self.f;
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if f.add(p1.y, p2.y) == 0 {
                return INF;
            }
            // doubling
            let num = f.add(f.mul(3, f.mul(p1.x, p1.x)), self.a);
            let den = f.mul(2, p1.y);
            let l = f.mul(num, f.inv(den));
            let x3 = f.sub(f.sub(f.mul(l, l), p1.x), p2.x);
            let y3 = f.sub(f.mul(l, f.sub(p1.x, x3)), p1.y);
            return Pt { inf: false, x: x3, y: y3 };
        }
        let l = f.mul(f.sub(p2.y, p1.y), f.inv(f.sub(p2.x, p1.x)));
        let x3 = f.sub(f.sub(f.mul(l, l), p1.x), p2.x);
        let y3 = f.sub(f.mul(l, f.sub(p1.x, x3)), p1.y);
        Pt { inf: false, x: x3, y: y3 }
    }
    fn mul(&self, mut k: i64, q: Pt) -> Pt {
        let mut base = if k < 0 { self.neg(q) } else { q };
        if k < 0 {
            k = -k;
        }
        let mut r = INF;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(r, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        r
    }
    fn count_points(&self) -> u64 {
        let mut n = 1u64; // point at infinity
        for x in 0..self.f.p {
            n += (1 + self.f.legendre(self.rhs(x))) as u64;
        }
        n
    }
    fn is_singular(&self) -> bool {
        let f = &self.f;
        // 4a^3 + 27b^2 == 0
        let a3 = f.mul(f.mul(self.a, self.a), self.a);
        f.add(f.mul(4, a3), f.mul(27, f.mul(self.b, self.b))) == 0
    }
    fn random_point(&self, rng: &mut SplitMix64) -> Pt {
        loop {
            let x = rng.below(self.f.p);
            if let Some(y) = self.f.sqrt(self.rhs(x)) {
                let y = if rng.next_u64() & 1 == 1 { self.f.neg(y) } else { y };
                return Pt { inf: false, x, y };
            }
        }
    }
}

fn find_prime_order_curve(p: u64, rng: &mut SplitMix64) -> (Curve, u64, u32) {
    let f = Fp { p };
    let mut tries = 0u32;
    loop {
        tries += 1;
        let a = rng.below(p);
        let b = rng.below(p);
        let c = Curve { f, a, b };
        if c.is_singular() {
            continue;
        }
        let n = c.count_points();
        if is_prime(n) {
            return (c, n, tries);
        }
    }
}

// ---------------------------------------------------------------- Linear algebra over F_p

/// Nullspace of an r x c matrix (row-major). Returns a basis of the kernel
/// (each vector of length c) and the rank.
fn nullspace(f: &Fp, rows: &[Vec<u64>], c: usize) -> (Vec<Vec<u64>>, usize) {
    let mut m: Vec<Vec<u64>> = rows.iter().cloned().collect();
    let r = m.len();
    let mut pivot_cols: Vec<usize> = Vec::new();
    let mut row = 0usize;
    for col in 0..c {
        if row >= r {
            break;
        }
        let mut piv = None;
        for i in row..r {
            if m[i][col] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(pi) = piv else { continue };
        m.swap(row, pi);
        let inv = f.inv(m[row][col]);
        for j in 0..c {
            m[row][j] = f.mul(m[row][j], inv);
        }
        for i in 0..r {
            if i != row && m[i][col] != 0 {
                let fac = m[i][col];
                for j in 0..c {
                    let t = f.mul(fac, m[row][j]);
                    m[i][j] = f.sub(m[i][j], t);
                }
            }
        }
        pivot_cols.push(col);
        row += 1;
    }
    let rank = pivot_cols.len();
    let mut free: Vec<usize> = Vec::new();
    for col in 0..c {
        if !pivot_cols.contains(&col) {
            free.push(col);
        }
    }
    let mut basis = Vec::new();
    for &fc in &free {
        let mut v = vec![0u64; c];
        v[fc] = 1;
        for (i, &pc) in pivot_cols.iter().enumerate() {
            // row i: x_pc + sum_{free} m[i][fc] x_fc = 0  =>  x_pc = -m[i][fc]
            v[pc] = f.neg(m[i][fc]);
        }
        basis.push(v);
    }
    (basis, rank)
}

// ---------------------------------------------------------------- Plane curves

/// Monomials X^i Y^j Z^k of degree d in a fixed order.
fn monomials(d: usize) -> Vec<(usize, usize, usize)> {
    let mut v = Vec::new();
    for i in (0..=d).rev() {
        for j in (0..=(d - i)).rev() {
            v.push((i, j, d - i - j));
        }
    }
    v
}

#[derive(Clone)]
struct PlaneCurve {
    #[allow(dead_code)]
    d: usize,
    mons: Vec<(usize, usize, usize)>,
    coef: Vec<u64>,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct Proj {
    x: u64,
    y: u64,
    z: u64,
}

fn normalize(f: &Fp, q: Proj) -> Proj {
    if q.z != 0 {
        let i = f.inv(q.z);
        Proj { x: f.mul(q.x, i), y: f.mul(q.y, i), z: 1 }
    } else if q.y != 0 {
        let i = f.inv(q.y);
        Proj { x: f.mul(q.x, i), y: 1, z: 0 }
    } else {
        assert!(q.x != 0, "zero vector is not a projective point");
        Proj { x: 1, y: 0, z: 0 }
    }
}

fn pt_to_proj(q: Pt) -> Proj {
    if q.inf { Proj { x: 0, y: 1, z: 0 } } else { Proj { x: q.x, y: q.y, z: 1 } }
}

impl PlaneCurve {
    fn eval(&self, f: &Fp, q: Proj) -> u64 {
        let mut s = 0u64;
        for (c, &(i, j, k)) in self.coef.iter().zip(self.mons.iter()) {
            if *c == 0 {
                continue;
            }
            let t = f.mul(f.mul(f.pow(q.x, i as u64), f.pow(q.y, j as u64)), f.pow(q.z, k as u64));
            s = f.add(s, f.mul(*c, t));
        }
        s
    }
    /// For a cubic: coefficients [c0, c1, c2, c3] of F(x, Y, 1) as a polynomial in Y.
    fn cubic_in_y(&self, f: &Fp, x: u64) -> [u64; 4] {
        let mut c = [0u64; 4];
        for (co, &(i, j, _k)) in self.coef.iter().zip(self.mons.iter()) {
            if *co == 0 {
                continue;
            }
            let t = f.mul(*co, f.pow(x, i as u64));
            c[j] = f.add(c[j], t);
        }
        c
    }
    /// Gradient (F_X, F_Y, F_Z) at q.
    fn grad(&self, f: &Fp, q: Proj) -> (u64, u64, u64) {
        let mut g = (0u64, 0u64, 0u64);
        for (c, &(i, j, k)) in self.coef.iter().zip(self.mons.iter()) {
            if *c == 0 {
                continue;
            }
            if i > 0 {
                let t = f.mul(f.mul(f.pow(q.x, (i - 1) as u64), f.pow(q.y, j as u64)), f.pow(q.z, k as u64));
                g.0 = f.add(g.0, f.mul(f.mul(*c, i as u64 % f.p), t));
            }
            if j > 0 {
                let t = f.mul(f.mul(f.pow(q.x, i as u64), f.pow(q.y, (j - 1) as u64)), f.pow(q.z, k as u64));
                g.1 = f.add(g.1, f.mul(f.mul(*c, j as u64 % f.p), t));
            }
            if k > 0 {
                let t = f.mul(f.mul(f.pow(q.x, i as u64), f.pow(q.y, j as u64)), f.pow(q.z, (k - 1) as u64));
                g.2 = f.add(g.2, f.mul(f.mul(*c, k as u64 % f.p), t));
            }
        }
        g
    }
}

/// Falling factorial i (i-1) ... (i-a+1) mod p (as u64), 1 if a == 0.
fn falling(f: &Fp, i: usize, a: usize) -> u64 {
    if a > i {
        return 0;
    }
    let mut r = 1u64;
    for t in 0..a {
        r = f.mul(r, ((i - t) as u64) % f.p);
    }
    r
}

/// Row of the linear condition "the partial derivative d^a_X d^b_Y d^c_Z of a
/// degree-d form vanishes at q", as a vector over the monomial basis.
fn derivative_row(f: &Fp, mons: &[(usize, usize, usize)], q: Proj, a: usize, b: usize, c: usize) -> Vec<u64> {
    let mut row = Vec::with_capacity(mons.len());
    for &(i, j, k) in mons {
        if a > i || b > j || c > k {
            row.push(0);
            continue;
        }
        let coef = f.mul(f.mul(falling(f, i, a), falling(f, j, b)), falling(f, k, c));
        let val = f.mul(f.mul(f.pow(q.x, (i - a) as u64), f.pow(q.y, (j - b) as u64)), f.pow(q.z, (k - c) as u64));
        row.push(f.mul(coef, val));
    }
    row
}

/// Linear system of degree-d plane curves with multiplicity >= m_i at q_i.
/// Returns (kernel basis, rank, number of unknowns).
fn linear_system(f: &Fp, d: usize, pts: &[Proj], mult: &[usize]) -> (Vec<Vec<u64>>, usize, usize) {
    let mons = monomials(d);
    let mut rows: Vec<Vec<u64>> = Vec::new();
    for (q, &m) in pts.iter().zip(mult.iter()) {
        if m == 0 {
            continue;
        }
        for s in 0..m {
            for a in 0..=s {
                for b in 0..=(s - a) {
                    let c = s - a - b;
                    rows.push(derivative_row(f, &mons, *q, a, b, c));
                }
            }
        }
    }
    let n = mons.len();
    let (basis, rank) = nullspace(f, &rows, n);
    (basis, rank, n)
}

// ---------------------------------------------------------------- General cubic group law (origin O = [0:1:0])

struct CubicGroup<'a> {
    f: Fp,
    cubic: &'a PlaneCurve,
    origin: Proj,
    oo: Proj, // O * O (third point of the tangent at O)
}

impl<'a> CubicGroup<'a> {
    fn new(f: Fp, cubic: &'a PlaneCurve, origin: Proj) -> Self {
        let mut g = CubicGroup { f, cubic, origin, oo: origin };
        g.oo = g.third(origin, origin);
        g
    }
    fn lin(&self, s: u64, p: Proj, t: u64, q: Proj) -> Proj {
        let f = &self.f;
        Proj {
            x: f.add(f.mul(s, p.x), f.mul(t, q.x)),
            y: f.add(f.mul(s, p.y), f.mul(t, q.y)),
            z: f.add(f.mul(s, p.z), f.mul(t, q.z)),
        }
    }
    /// A point on the tangent line at p, different from p.
    fn tangent_direction(&self, p: Proj) -> Proj {
        let f = &self.f;
        let (gx, gy, gz) = self.cubic.grad(f, p);
        assert!(!(gx == 0 && gy == 0 && gz == 0), "singular point on cubic");
        // Solve gx X + gy Y + gz Z = 0 for a point not proportional to p.
        let cands = [
            Proj { x: f.neg(gy), y: gx, z: 0 },
            Proj { x: f.neg(gz), y: 0, z: gx },
            Proj { x: 0, y: f.neg(gz), z: gy },
        ];
        for c in cands.iter() {
            if c.x == 0 && c.y == 0 && c.z == 0 {
                continue;
            }
            // not proportional to p: cross product nonzero
            let cx = f.sub(f.mul(p.y, c.z), f.mul(p.z, c.y));
            let cy = f.sub(f.mul(p.z, c.x), f.mul(p.x, c.z));
            let cz = f.sub(f.mul(p.x, c.y), f.mul(p.y, c.x));
            if !(cx == 0 && cy == 0 && cz == 0) {
                return *c;
            }
        }
        panic!("no tangent direction found");
    }
    /// Third intersection point of the line through p and q (tangent if p == q).
    fn third(&self, p: Proj, q: Proj) -> Proj {
        let f = &self.f;
        let p = normalize(f, p);
        let q = normalize(f, q);
        if p == q {
            let dir = self.tangent_direction(p);
            // F(mu p + la dir) = la^2 (c12 mu + c03 la) (double root at la = 0)
            // coefficients via evaluation at a few (mu, la):
            let c = self.binary_cubic_coeffs(p, dir);
            // c = [c30, c21, c12, c03]; expect c30 = c21 = 0
            assert!(c[0] == 0, "p not on cubic");
            assert!(c[1] == 0, "direction not tangent");
            if c[2] == 0 {
                // flex: third point is p itself (triple root)
                return p;
            }
            // root of c12 mu + c03 la = 0: (mu, la) = (c03, -c12)
            return normalize(f, self.lin(c[3], p, f.neg(c[2]), dir));
        }
        let c = self.binary_cubic_coeffs(p, q);
        assert!(c[0] == 0 && c[3] == 0, "endpoint not on cubic");
        // F = mu la (c21 mu + c12 la): third root (mu, la) = (c12, -c21)
        if c[1] == 0 && c[2] == 0 {
            panic!("line contained in the cubic (reducible fibre)");
        }
        normalize(f, self.lin(c[2], p, f.neg(c[1]), q))
    }
    /// Coefficients [c30, c21, c12, c03] of F(mu p + la q) as a binary cubic.
    fn binary_cubic_coeffs(&self, p: Proj, q: Proj) -> [u64; 4] {
        let f = &self.f;
        // evaluate at (1,0), (0,1), (1,1), (1,-1) and solve
        let v10 = self.cubic.eval(f, p);
        let v01 = self.cubic.eval(f, q);
        let v11 = self.cubic.eval(f, self.lin(1, p, 1, q));
        let v1m = self.cubic.eval(f, self.lin(1, p, f.neg(1), q));
        // v11 = c30 + c21 + c12 + c03 ; v1m = c30 - c21 + c12 - c03
        // => c21 + c03 = (v11 - v1m)/2 ; c30 + c12 = (v11 + v1m)/2
        let inv2 = f.inv(2);
        let s_odd = f.mul(f.sub(v11, v1m), inv2);
        let s_even = f.mul(f.add(v11, v1m), inv2);
        let c30 = v10;
        let c03 = v01;
        let c21 = f.sub(s_odd, c03);
        let c12 = f.sub(s_even, c30);
        [c30, c21, c12, c03]
    }
    fn add(&self, p: Proj, q: Proj) -> Proj {
        let r = self.third(p, q);
        self.third(self.origin, r)
    }
    fn neg(&self, p: Proj) -> Proj {
        // -P = (O*O) * P
        self.third(self.oo, p)
    }
    fn mul(&self, k: i64, p: Proj) -> Proj {
        let mut base = if k < 0 { self.neg(p) } else { normalize(&self.f, p) };
        let mut k = k.unsigned_abs();
        let mut acc: Option<Proj> = None;
        while k > 0 {
            if k & 1 == 1 {
                acc = Some(match acc {
                    None => base,
                    Some(a) => self.add(a, base),
                });
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc.unwrap_or(self.origin)
    }
}

// ---------------------------------------------------------------- Classes (sections) of the rational elliptic surface

#[derive(Clone, Debug)]
struct Class {
    d: usize,
    m: [i64; 9], // multiplicities at P_1..P_8, P_9 = O; exceptional classes use -1
    height: u64, // <sigma, sigma> = 2 + 2 m_9 (irreducible fibres), exceptional: 2
}

/// Enumerate (-1)-classes d H - sum m_i E_i with sum m = 3d-1, sum m^2 = d^2+1,
/// m_i >= 0, for 1 <= d <= dmax and height <= hmax; plus the nine exceptional classes.
fn enumerate_classes(dmax: usize, hmax: u64) -> Vec<Class> {
    let mut out = Vec::new();
    for i in 0..9 {
        let mut m = [0i64; 9];
        m[i] = -1;
        // E_9 is the zero section (height 0); E_1..E_8 are height-2 sections.
        out.push(Class { d: 0, m, height: if i == 8 { 0 } else { 2 } });
    }
    for d in 1..=dmax {
        let target_sum = (3 * d - 1) as i64;
        let target_sq = (d * d + 1) as i64;
        let mut m = [0i64; 9];
        rec(0, target_sum, target_sq, &mut m, d, hmax, &mut out);
    }
    out.sort_by_key(|c| (c.height, c.d, c.m));
    out
}

fn rec(idx: usize, rem_sum: i64, rem_sq: i64, m: &mut [i64; 9], d: usize, hmax: u64, out: &mut Vec<Class>) {
    if idx == 9 {
        if rem_sum == 0 && rem_sq == 0 {
            let h = 2 + 2 * m[8] as u64;
            if h <= hmax {
                out.push(Class { d, m: *m, height: h });
            }
        }
        return;
    }
    if rem_sum < 0 || rem_sq < 0 {
        return;
    }
    let slots = (9 - idx) as i64;
    // Cauchy-Schwarz pruning: rem_sq >= rem_sum^2 / slots
    if rem_sq * slots < rem_sum * rem_sum {
        return;
    }
    let maxv = ((rem_sq as f64).sqrt().floor() as i64).min(rem_sum);
    for v in 0..=maxv {
        if idx == 8 {
            // height bound on m_9
            if 2 + 2 * v as u64 > hmax {
                break;
            }
        }
        m[idx] = v;
        rec(idx + 1, rem_sum - v, rem_sq - v * v, m, d, hmax, out);
    }
    m[idx] = 0;
}

/// Intersection number sigma . sigma' = d d' - sum_i m_i m'_i on the blown-up surface
/// (exceptional classes carry m = -e_i, d = 0).
fn intersection_number(a: &Class, b: &Class) -> i64 {
    let mut s = (a.d as i64) * (b.d as i64);
    for i in 0..9 {
        s -= a.m[i] * b.m[i];
    }
    s
}

/// Pencil parameter t in F_p (Some) or infinity (None) of the member of the
/// pencil F_E + t F_C0 tangent at O to the direction (vx : vz) in chart Y = 1.
fn fibre_tangent_at_origin(f: &Fp, fe: &PlaneCurve, fc0: &PlaneCurve, v: (u64, u64)) -> Option<u64> {
    let o = Proj { x: 0, y: 1, z: 0 };
    let (ex, _ey, ez) = fe.grad(f, o);
    let (cx, _cy, cz) = fc0.grad(f, o);
    let ge = f.add(f.mul(ex, v.0), f.mul(ez, v.1));
    let gc = f.add(f.mul(cx, v.0), f.mul(cz, v.1));
    if gc == 0 {
        None
    } else {
        Some(f.neg(f.mul(ge, f.inv(gc))))
    }
}

/// Pencil parameter of the member through a point q not a base point: F_E(q) + t F_C0(q) = 0.
fn fibre_through(f: &Fp, fe: &PlaneCurve, fc0: &PlaneCurve, q: Proj) -> Option<u64> {
    let e = fe.eval(f, q);
    let c = fc0.eval(f, q);
    if c == 0 { None } else { Some(f.neg(f.mul(e, f.inv(c)))) }
}

/// Intersection point of two distinct projective lines given by coefficient vectors.
fn line_meet(f: &Fp, l1: &[u64], l2: &[u64]) -> Proj {
    // cross product
    let x = f.sub(f.mul(l1[1], l2[2]), f.mul(l1[2], l2[1]));
    let y = f.sub(f.mul(l1[2], l2[0]), f.mul(l1[0], l2[2]));
    let z = f.sub(f.mul(l1[0], l2[1]), f.mul(l1[1], l2[0]));
    normalize(f, Proj { x, y, z })
}

// ---------------------------------------------------------------- Mordell-Weil arithmetic on classes (Shioda)

/// Divisor class c_H H + sum_i c_i E_i on the blow-up of P^2 at the nine base points.
type Div = [i64; 10];

const DIV_F: Div = [3, -1, -1, -1, -1, -1, -1, -1, -1, -1]; // fibre class 3H - sum E_i
const DIV_O: Div = [0, 0, 0, 0, 0, 0, 0, 0, 0, 1]; // zero section E_9

fn div_of(c: &Class) -> Div {
    let mut v = [0i64; 10];
    v[0] = c.d as i64;
    for i in 0..9 {
        v[i + 1] = -c.m[i];
    }
    v
}

fn div_dot(a: &Div, b: &Div) -> i64 {
    let mut s = a[0] * b[0];
    for i in 1..10 {
        s -= a[i] * b[i];
    }
    s
}

fn div_axpy(a: &Div, k: i64, b: &Div) -> Div {
    let mut v = *a;
    for i in 0..10 {
        v[i] += k * b[i];
    }
    v
}

/// Shioda's map phi(sigma) = sigma - O - (sigma.O + chi) F, chi = 1, into the
/// orthogonal complement of <O, F> (the E_8 lattice up to sign).
fn shioda_phi(c: &Class) -> Div {
    let s = div_of(c);
    let so = div_dot(&s, &DIV_O);
    let v = div_axpy(&s, -1, &DIV_O);
    div_axpy(&v, -(so + 1), &DIV_F)
}

/// The unique section with phi(tau) = v: tau = O + v + (tau.O + 1) F, tau.O = (h - 2)/2, h = -v.v.
fn section_from_phi(v: &Div) -> Class {
    let h = -div_dot(v, v);
    assert!(h >= 0 && h % 2 == 0, "phi image with odd or negative height: {v:?}");
    let to = (h - 2) / 2; // -1 for the zero section
    let t = div_axpy(&div_axpy(&DIV_O, 1, v), to + 1, &DIV_F);
    assert!(t[0] >= 0, "negative degree section {t:?}");
    let d = t[0] as usize;
    let mut m = [0i64; 9];
    for i in 0..9 {
        m[i] = -t[i + 1];
    }
    let sm: i64 = m.iter().sum();
    let sq: i64 = m.iter().map(|x| x * x).sum();
    assert_eq!(sm, 3 * d as i64 - 1, "section sum identity failed for {t:?}");
    assert_eq!(sq, (d * d) as i64 + 1, "section square identity failed for {t:?}");
    Class { d, m, height: h as u64 }
}

/// Mordell-Weil difference a (-) b as a divisor class (fibrewise difference of the sections).
fn mw_sub(a: &Class, b: &Class) -> Class {
    let v = div_axpy(&shioda_phi(a), -1, &shioda_phi(b));
    section_from_phi(&v)
}

/// Height pairing <a, b> = -phi(a).phi(b).
fn height_pairing(a: &Class, b: &Class) -> i64 {
    -div_dot(&shioda_phi(a), &shioda_phi(b))
}

/// Roots in P^1(F_p) of the tangent cone of C at O = [0:1:0] (multiplicity m9), with multiplicities.
/// Directions are (x : z) in the chart Y = 1. The sum of the multiplicities of the rational
/// roots is at most m9; the difference counts non-rational (conjugate) directions.
fn tangent_cone_roots(f: &Fp, c: &PlaneCurve, m9: usize) -> Vec<((u64, u64), usize)> {
    // form(X, Z) = sum_{i+k=m9} coef(X^i Y^{d-m9} Z^k) X^i Z^k ; poly[i] = coefficient of X^i Z^{m9-i}
    let mut poly: Vec<u64> = vec![0; m9 + 1];
    for (co, &(i, _j, k)) in c.coef.iter().zip(c.mons.iter()) {
        if i + k == m9 {
            poly[i] = f.add(poly[i], *co);
        }
    }
    let mut roots = Vec::new();
    // root at infinity (1 : 0): X^m9 coefficient zero; multiplicity = m9 - deg_X(poly)
    let deg = poly.iter().rposition(|&v| v != 0);
    let deg = match deg {
        Some(dg) => dg,
        None => return roots, // zero form: should not happen for a curve of multiplicity exactly m9
    };
    if deg < m9 {
        roots.push(((1u64, 0u64), m9 - deg));
    }
    // affine roots x of poly(X, 1), with multiplicity by repeated synthetic division
    let mut q: Vec<u64> = poly[..=deg].to_vec();
    for x in 0..f.p {
        let mut mult = 0usize;
        loop {
            if q.len() <= 1 {
                break;
            }
            // evaluate q at x
            let mut v = 0u64;
            for &co in q.iter().rev() {
                v = f.add(f.mul(v, x), co);
            }
            if v != 0 {
                break;
            }
            // divide q by (X - x)
            let n = q.len();
            let mut r = vec![0u64; n - 1];
            let mut carry = q[n - 1];
            for i in (0..n - 1).rev() {
                r[i] = carry;
                carry = f.add(q[i], f.mul(x, carry));
            }
            q = r;
            mult += 1;
        }
        if mult > 0 {
            roots.push(((x, 1), mult));
        }
    }
    roots
}

/// Member of the pencil F_E + t F_C0 (t = None is the member F_C0 itself, "t = infinity").
fn pencil_member(f: &Fp, fe: &PlaneCurve, fc0: &PlaneCurve, t: Option<u64>) -> PlaneCurve {
    match t {
        Some(t) => PlaneCurve {
            d: 3,
            mons: fe.mons.clone(),
            coef: fe.coef.iter().zip(fc0.coef.iter()).map(|(&a, &b)| f.add(a, f.mul(t % f.p, b))).collect(),
        },
        None => fc0.clone(),
    }
}

/// Scan a plane cubic over F_p: rational points and rational singular points.
/// Returns (singular, number of rational points, Hasse bound satisfied).
fn scan_cubic(f: &Fp, ft: &PlaneCurve) -> (bool, u64, bool) {
    let p = f.p;
    let mut singular = false;
    let mut npts: u64 = 0;
    'scan: for x in 0..p {
        let c = ft.cubic_in_y(f, x);
        for y in 0..p {
            let v = f.add(f.mul(f.add(f.mul(f.add(f.mul(c[3], y), c[2]), y), c[1]), y), c[0]);
            if v == 0 {
                npts += 1;
                let q = Proj { x, y, z: 1 };
                let (gx, gy, gz) = ft.grad(f, q);
                if gx == 0 && gy == 0 && gz == 0 {
                    singular = true;
                    break 'scan;
                }
            }
        }
    }
    if !singular {
        for x in 0..p {
            let q = Proj { x, y: 1, z: 0 };
            if ft.eval(f, q) == 0 {
                npts += 1;
                let (gx, gy, gz) = ft.grad(f, q);
                if gx == 0 && gy == 0 && gz == 0 {
                    singular = true;
                }
            }
        }
        let q = Proj { x: 1, y: 0, z: 0 };
        if ft.eval(f, q) == 0 {
            npts += 1;
            let (gx, gy, gz) = ft.grad(f, q);
            if gx == 0 && gy == 0 && gz == 0 {
                singular = true;
            }
        }
    }
    let hasse_ok = !singular && ((npts as i64 - p as i64 - 1).abs() as f64) <= 2.0 * (p as f64).sqrt();
    (singular, npts, hasse_ok)
}

/// X_t(sigma) = d h - sum_{i<=8} m_i P_i on the fibre with group law grp (origin O); h = A (+) B (+) C of a line.
fn specialize(grp: &CubicGroup, hcls: Proj, c: &Class, projs: &[Proj]) -> Proj {
    if c.d == 0 {
        let i = c.m.iter().position(|&v| v == -1).unwrap();
        return projs[i];
    }
    let mut acc = grp.mul(c.d as i64, hcls);
    for i in 0..8 {
        if c.m[i] != 0 {
            acc = grp.add(acc, grp.mul(-c.m[i], projs[i]));
        }
    }
    normalize(&grp.f, acc)
}

/// Hashable encoding of a projective point of a fibre: O -> INF; points at infinity other than O get x + p.
fn encode_pt(f: &Fp, xt: Proj, origin: Proj) -> Pt {
    if xt == origin {
        INF
    } else if xt.z == 0 {
        Pt { inf: false, x: xt.x + f.p, y: xt.y }
    } else {
        Pt { inf: false, x: xt.x, y: xt.y }
    }
}

fn fmt_t(t: Option<u64>) -> String {
    match t {
        Some(t) => t.to_string(),
        None => "\"inf\"".to_string(),
    }
}

// ---------------------------------------------------------------- Experiment

struct Arm {
    name: String,
    images: Vec<Pt>, // image of each class, in class order
}

fn distinct_by_height(classes: &[Class], images: &[Pt], hmax: u64) -> Vec<(u64, usize, usize)> {
    // (height, #classes with height <= h, #distinct images among them)
    let mut out = Vec::new();
    let mut seen: std::collections::HashSet<Pt> = std::collections::HashSet::new();
    let mut n = 0usize;
    let mut h = 2u64;
    let mut idx = 0usize;
    while h <= hmax {
        while idx < classes.len() && classes[idx].height <= h {
            seen.insert(images[idx]);
            n += 1;
            idx += 1;
        }
        out.push((h, n, seen.len()));
        h += 2;
    }
    out
}

fn collision_pairs(images: &[Pt]) -> u64 {
    let mut cnt: HashMap<Pt, u64> = HashMap::new();
    for q in images {
        *cnt.entry(*q).or_insert(0) += 1;
    }
    cnt.values().map(|&c| c * (c - 1) / 2).sum()
}

fn joint_collision_pairs(a: &[Pt], b: &[Pt]) -> u64 {
    let mut cnt: HashMap<(Pt, Pt), u64> = HashMap::new();
    for (x, y) in a.iter().zip(b.iter()) {
        *cnt.entry((*x, *y)).or_insert(0) += 1;
    }
    cnt.values().map(|&c| c * (c - 1) / 2).sum()
}

/// Number of non-zero sections specializing to O (the zero section E_9, height 0, is excluded).
fn kernel_size(classes: &[Class], images: &[Pt]) -> usize {
    classes.iter().zip(images.iter()).filter(|(c, q)| c.height > 0 && q.inf).count()
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("--k3-panel") {
        k3::panel::run();
        return;
    }
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).is_some_and(|arg| arg == "--k3-higher") {
        assert_eq!(args.len(), 3, "usage: surface-sections --k3-higher FIXTURES.tsv");
        intrinsic::run_higher(&args[2]);
        return;
    }
    if args.get(1).is_some_and(|arg| arg == "--k3-intrinsic") {
        assert_eq!(args.len(), 2, "usage: surface-sections --k3-intrinsic");
        intrinsic::run();
        return;
    }
    if args.get(1).is_some_and(|arg| arg == "--k3") {
        assert_eq!(args.len(), 3, "usage: surface-sections --k3 FIXTURES.tsv");
        k3::run(&args[2]);
        return;
    }
    let mut primes: Vec<u64> = vec![1021, 2039, 4093, 8191];
    let mut dmax = 12usize;
    let mut hmax = 8u64;
    let mut seed = 20261205u64;
    let mut fibres: Vec<u64> = vec![1, 2, 3];
    let mut tau_dmax = 24usize;
    let mut random_arms = 2usize;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--primes" => {
                primes = args[i + 1].split(',').map(|s| s.parse().unwrap()).collect();
                i += 1;
            }
            "--dmax" => {
                dmax = args[i + 1].parse().unwrap();
                i += 1;
            }
            "--hmax" => {
                hmax = args[i + 1].parse().unwrap();
                i += 1;
            }
            "--seed" => {
                seed = args[i + 1].parse().unwrap();
                i += 1;
            }
            "--enumerate-only" => {}
            "--random-arms" => {
                random_arms = args[i + 1].parse().unwrap();
                i += 1;
            }
            "--tau-dmax" => {
                tau_dmax = args[i + 1].parse().unwrap();
                i += 1;
            }
            "--fibres" => {
                fibres = args[i + 1].split(',').map(|s| s.parse().unwrap()).collect();
                i += 1;
            }
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }

    if args.iter().any(|a| a == "--enumerate-only") {
        for dm in 8..=40usize {
            let cl = enumerate_classes(dm, hmax);
            let mut bh: std::collections::BTreeMap<u64, usize> = std::collections::BTreeMap::new();
            for c in &cl {
                *bh.entry(c.height).or_insert(0) += 1;
            }
            let maxd = cl.iter().map(|c| c.d).max().unwrap_or(0);
            println!("dmax {dm}: total {} by_height {:?} max_degree_used {maxd}", cl.len(), bh);
        }
        return;
    }
    let classes = enumerate_classes(dmax, hmax);
    let mut by_height: HashMap<u64, usize> = HashMap::new();
    for c in &classes {
        *by_height.entry(c.height).or_insert(0) += 1;
    }
    let mut heights: Vec<u64> = by_height.keys().cloned().collect();
    heights.sort();

    let mut out = String::new();
    writeln!(out, "{{").unwrap();
    writeln!(out, "  \"schema\": \"smoothness-fp.surface-sections/v1\",").unwrap();
    writeln!(out, "  \"seed\": {seed}, \"dmax\": {dmax}, \"hmax\": {hmax}, \"tau_dmax\": {tau_dmax}, \"random_arms\": {random_arms},").unwrap();
    writeln!(out, "  \"classes_total\": {},", classes.len()).unwrap();
    write!(out, "  \"classes_by_height\": {{").unwrap();
    for (k, h) in heights.iter().enumerate() {
        write!(out, "{}\"{}\": {}", if k > 0 { ", " } else { "" }, h, by_height[h]).unwrap();
    }
    writeln!(out, "}},").unwrap();
    // E_8 theta series check: number of classes of height 2k should be 240 * sigma_3(k)
    write!(out, "  \"e8_theta_expected\": {{").unwrap();
    for (k, h) in heights.iter().enumerate() {
        let kk = h / 2;
        let sigma3: u64 = (1..=kk).filter(|d| kk % d == 0).map(|d| d * d * d).sum();
        let expected = if *h == 0 { 1 } else { 240 * sigma3 };
        write!(out, "{}\"{}\": {}", if k > 0 { ", " } else { "" }, h, expected).unwrap();
    }
    writeln!(out, "}},").unwrap();
    writeln!(out, "  \"instances\": [").unwrap();

    let mut rng = SplitMix64::new(seed);
    for (pi, &p) in primes.iter().enumerate() {
        let t0 = std::time::Instant::now();
        let f = Fp { p };
        let (curve, n, tries) = find_prime_order_curve(p, &mut rng);
        // base points: P_1..P_8 with sum O; general position (no three collinear, no six on a conic)
        let (pts, gp_tries) = {
            let mut tries_gp = 0u32;
            'outer: loop {
                tries_gp += 1;
                let mut pts: Vec<Pt> = (0..7).map(|_| curve.random_point(&mut rng)).collect();
                let mut s = INF;
                for q in &pts {
                    s = curve.add(s, *q);
                }
                let p8 = curve.neg(s);
                if p8.inf || pts.contains(&p8) {
                    continue;
                }
                pts.push(p8);
                // distinctness of the eight affine base points
                for a in 0..8 {
                    for b in (a + 1)..8 {
                        if pts[a] == pts[b] {
                            continue 'outer;
                        }
                    }
                }
                let projs: Vec<Proj> = pts.iter().map(|q| pt_to_proj(*q)).chain(std::iter::once(Proj { x: 0, y: 1, z: 0 })).collect();
                // no three collinear (including O)
                for a in 0..9 {
                    for b in (a + 1)..9 {
                        for c in (b + 1)..9 {
                            let (ker, _, _) = linear_system(&f, 1, &[projs[a], projs[b], projs[c]], &[1, 1, 1]);
                            if !ker.is_empty() {
                                continue 'outer;
                            }
                        }
                    }
                }
                // no six on a conic
                let idx: Vec<usize> = (0..9).collect();
                let mut ok = true;
                'sext: for a in 0..9 {
                    for b in (a + 1)..9 {
                        for c in (b + 1)..9 {
                            for d in (c + 1)..9 {
                                for e in (d + 1)..9 {
                                    for g in (e + 1)..9 {
                                        let sel = [idx[a], idx[b], idx[c], idx[d], idx[e], idx[g]];
                                        let ps: Vec<Proj> = sel.iter().map(|&k| projs[k]).collect();
                                        let (ker, _, _) = linear_system(&f, 2, &ps, &[1; 6]);
                                        if !ker.is_empty() {
                                            ok = false;
                                            break 'sext;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if !ok {
                    continue 'outer;
                }
                break (pts, tries_gp);
            }
        };
        let projs: Vec<Proj> = pts.iter().map(|q| pt_to_proj(*q)).chain(std::iter::once(Proj { x: 0, y: 1, z: 0 })).collect();

        // Weierstrass fibre as a plane cubic: Y^2 Z - X^3 - a X Z^2 - b Z^3
        let mons3 = monomials(3);
        let mut fe = PlaneCurve { d: 3, mons: mons3.clone(), coef: vec![0; mons3.len()] };
        for (k, &(i, j, l)) in mons3.iter().enumerate() {
            fe.coef[k] = match (i, j, l) {
                (0, 2, 1) => 1,
                (3, 0, 0) => f.neg(1),
                (1, 0, 2) => f.neg(curve.a),
                (0, 0, 3) => f.neg(curve.b),
                _ => 0,
            };
        }
        // pencil: cubics through the nine base points
        let (ker3, rank3, n3) = linear_system(&f, 3, &projs, &[1; 9]);
        assert_eq!(n3, 10);
        assert_eq!(ker3.len(), 2, "pencil dimension is not 2 (rank {rank3})");
        // choose a second generator not proportional to fe
        let fc0 = {
            let mut pick: Option<Vec<u64>> = None;
            for v in &ker3 {
                // proportional to fe?  compare ratio on a nonzero coordinate of fe
                let k0 = fe.coef.iter().position(|&c| c != 0).unwrap();
                let prop = if v[k0] == 0 {
                    false
                } else {
                    let r = f.mul(v[k0], f.inv(fe.coef[k0]));
                    fe.coef.iter().zip(v.iter()).all(|(&a, &b)| f.mul(a, r) == b)
                };
                if !prop {
                    pick = Some(v.clone());
                    break;
                }
            }
            PlaneCurve { d: 3, mons: mons3.clone(), coef: pick.expect("second pencil generator") }
        };
        // sanity: fe is in the kernel span (passes through all nine points)
        for q in &projs {
            assert_eq!(fe.eval(&f, *q), 0, "base point not on E");
            assert_eq!(fc0.eval(&f, *q), 0, "base point not on C0");
        }

        // ---- per-class verification on fibre 0 and images
        let mut uniq_ok = 0usize;
        let mut uniq_fail: Vec<String> = Vec::new();
        let mut onc_ok = 0usize;
        let mut onc_fail = 0usize;
        let mut x_at_inf = 0usize;
        let mut images0: Vec<Pt> = Vec::with_capacity(classes.len());
        let mut curves: Vec<Option<PlaneCurve>> = Vec::with_capacity(classes.len());
        for c in &classes {
            if c.d == 0 {
                // exceptional class E_i: specializes to P_i (P_9 = O)
                let i = c.m.iter().position(|&v| v == -1).unwrap();
                let img = if i == 8 { INF } else { pts[i] };
                images0.push(img);
                curves.push(None);
                uniq_ok += 1;
                onc_ok += 1;
                continue;
            }
            let mult: Vec<usize> = c.m.iter().map(|&v| v as usize).collect();
            let (ker, rank, nunk) = linear_system(&f, c.d, &projs, &mult);
            if ker.len() != 1 {
                uniq_fail.push(format!("d={} m={:?} kernel_dim={} rank={} unknowns={}", c.d, c.m, ker.len(), rank, nunk));
                // still compute the predicted image for bookkeeping
            } else {
                uniq_ok += 1;
            }
            // predicted moving point X = -(sum_{i<=8} m_i P_i)
            let mut s = INF;
            for i in 0..8 {
                s = curve.add(s, curve.mul(c.m[i], pts[i]));
            }
            let x = curve.neg(s);
            images0.push(x);
            if ker.len() == 1 {
                let pc = PlaneCurve { d: c.d, mons: monomials(c.d), coef: ker[0].clone() };
                if x.inf {
                    x_at_inf += 1;
                    // weak check: curve passes through O (true whenever m_9 >= 1)
                    if pc.eval(&f, Proj { x: 0, y: 1, z: 0 }) == 0 { onc_ok += 1 } else { onc_fail += 1 }
                } else if pc.eval(&f, pt_to_proj(x)) == 0 {
                    onc_ok += 1;
                } else {
                    onc_fail += 1;
                }
                curves.push(Some(pc));
            } else {
                curves.push(None);
            }
        }

        // ---- controls: random points (two seeds) and arithmetic progression
        let mut arms: Vec<Arm> = Vec::new();
        arms.push(Arm { name: "sections_fibre0".into(), images: images0.clone() });
        for ci in 0..random_arms {
            let cname = format!("random_{ci:02}");
            let mut r2 = SplitMix64::new(seed ^ (0x5151 + ci as u64 * 7919 + p));
            let rpts: Vec<Pt> = (0..8).map(|_| curve.random_point(&mut r2)).collect();
            let imgs: Vec<Pt> = classes
                .iter()
                .map(|c| {
                    if c.d == 0 {
                        let i = c.m.iter().position(|&v| v == -1).unwrap();
                        return if i == 8 { INF } else { rpts[i] };
                    }
                    let mut s = INF;
                    for i in 0..8 {
                        s = curve.add(s, curve.mul(c.m[i], rpts[i]));
                    }
                    curve.neg(s)
                })
                .collect();
            arms.push(Arm { name: cname, images: imgs });
        }
        {
            let mut r3 = SplitMix64::new(seed ^ (0xA9A9 + p));
            let g = curve.random_point(&mut r3);
            let apts: Vec<Pt> = (1..=8).map(|k| curve.mul(k, g)).collect();
            let imgs: Vec<Pt> = classes
                .iter()
                .map(|c| {
                    if c.d == 0 {
                        let i = c.m.iter().position(|&v| v == -1).unwrap();
                        return if i == 8 { INF } else { apts[i] };
                    }
                    let mut s = INF;
                    for i in 0..8 {
                        s = curve.add(s, curve.mul(c.m[i], apts[i]));
                    }
                    curve.neg(s)
                })
                .collect();
            arms.push(Arm { name: "arith_progression_positive_control".into(), images: imgs });
        }

        // ---- second fibres: general cubic law with origin O
        let mut fibre_records: Vec<String> = Vec::new();
        let n_classes = classes.len() as u64;
        let pairs0 = collision_pairs(&images0);
        let mut images_by_fibre: Vec<(u64, Vec<Pt>)> = Vec::new();
        for &t in &fibres {
            let ft = pencil_member(&f, &fe, &fc0, Some(t));
            let (singular, npts, hasse_ok) = scan_cubic(&f, &ft);
            if singular || !hasse_ok {
                fibre_records.push(format!(
                    "{{\"t\": {t}, \"skipped\": true, \"singular\": {singular}, \"points\": {npts}}}"
                ));
                continue;
            }
            let origin = Proj { x: 0, y: 1, z: 0 };
            let grp = CubicGroup::new(f, &ft, origin);
            // class of a line section: h = A (+) B (+) C for the line through P_1, P_2
            let a = projs[0];
            let b = projs[1];
            let cpt = grp.third(a, b);
            let hcls = grp.add(grp.add(a, b), cpt);
            // self-check of the general law on this fibre: associativity on random triples
            let mut assoc_ok = 0;
            let mut r4 = SplitMix64::new(seed ^ (0x77 + t));
            let sample: Vec<Proj> = {
                let mut v = Vec::new();
                while v.len() < 6 {
                    let x = r4.below(p);
                    let c = ft.cubic_in_y(&f, x);
                    for y in 0..p {
                        let val = f.add(f.mul(f.add(f.mul(f.add(f.mul(c[3], y), c[2]), y), c[1]), y), c[0]);
                        if val == 0 {
                            v.push(Proj { x, y, z: 1 });
                            break;
                        }
                    }
                }
                v
            };
            for w in 0..4 {
                let (x, y, z) = (sample[w], sample[w + 1], sample[w + 2]);
                let l = grp.add(grp.add(x, y), z);
                let r = grp.add(x, grp.add(y, z));
                if l == r {
                    assoc_ok += 1;
                }
            }
            // specialization on fibre t and check on the section curve
            let mut images_t: Vec<Pt> = Vec::with_capacity(classes.len());
            let mut on_ok = 0usize;
            let mut on_fail = 0usize;
            let mut nocurve = 0usize;
            for (ci, c) in classes.iter().enumerate() {
                let xt = specialize(&grp, hcls, c, &projs);
                images_t.push(encode_pt(&f, xt, origin));
                match &curves[ci] {
                    Some(pc) => {
                        if pc.eval(&f, xt) == 0 { on_ok += 1 } else { on_fail += 1 }
                    }
                    None => nocurve += 1,
                }
            }
            let pairs_t = collision_pairs(&images_t);
            let joint = joint_collision_pairs(&images0, &images_t);
            let total_pairs = n_classes * (n_classes - 1) / 2;
            let expect_joint = (pairs0 as f64) * (pairs_t as f64) / (total_pairs as f64);
            let kt = kernel_size(&classes, &images_t);
            fibre_records.push(format!(
                "{{\"t\": {t}, \"skipped\": false, \"points\": {npts}, \"assoc_checks_ok\": {assoc_ok}, \"assoc_checks\": 4, \"on_curve_ok\": {on_ok}, \"on_curve_fail\": {on_fail}, \"no_curve\": {nocurve}, \"kernel_size\": {kt}, \"collision_pairs\": {pairs_t}, \"joint_collision_pairs_with_fibre0\": {joint}, \"chance_expected_joint\": {expect_joint:.3}}}"
            ));
            images_by_fibre.push((t, images_t));
        }

        // ---- collision locus: every collision is a kernel element tau = sigma (-) sigma'
        // index of classes by (d, m)
        let mut class_index: HashMap<(usize, [i64; 9]), usize> = HashMap::new();
        for (ci, c) in classes.iter().enumerate() {
            class_index.insert((c.d, c.m), ci);
        }
        // (a) direct enumeration of the colliding pairs on fibre 0
        let mut groups0: HashMap<Pt, Vec<usize>> = HashMap::new();
        for (ci, q) in images0.iter().enumerate() {
            groups0.entry(*q).or_default().push(ci);
        }
        let mut pairs_by_tau_height: std::collections::BTreeMap<u64, u64> = std::collections::BTreeMap::new();
        let mut identity_ok = 0u64; // sigma.sigma' == 1 + m9 + m9' - <sigma,sigma'> == m9(tau)
        let mut identity_fail = 0u64;
        let mut tau_in_kernel_ok = 0u64; // h(tau) <= hmax: tau is enumerated and specializes to O
        let mut tau_in_kernel_fail = 0u64;
        let mut tau_unresolved = 0u64; // h(tau) > hmax: not enumerated
        let mut tau_missing_degree_cut = 0u64; // h(tau) <= hmax but tau's degree exceeds dmax (truncated enumeration)
        let mut tau_pairs: HashMap<(usize, [i64; 9]), u64> = HashMap::new(); // distinct tau -> number of colliding pairs
        let mut cannot_jointly_collide = 0u64; // sigma.sigma' <= 1: a second common fibre is impossible
        for (_q, idxs) in groups0.iter() {
            for a in 0..idxs.len() {
                for b in (a + 1)..idxs.len() {
                    let (ca, cb) = (&classes[idxs[a]], &classes[idxs[b]]);
                    let tau = mw_sub(ca, cb);
                    let k = intersection_number(ca, cb);
                    // sigma.O (= m_9 for d >= 1, 0 for E_1..E_8, -1 for the zero section E_9)
                    let soa = div_dot(&div_of(ca), &DIV_O);
                    let sob = div_dot(&div_of(cb), &DIV_O);
                    let k_formula = 1 + soa + sob - height_pairing(ca, cb);
                    let m9tau = (tau.height as i64 - 2) / 2;
                    if k == k_formula && k == m9tau && k >= 1 { identity_ok += 1 } else { identity_fail += 1 }
                    if k <= 1 {
                        cannot_jointly_collide += 1;
                    }
                    *pairs_by_tau_height.entry(tau.height).or_insert(0) += 1;
                    if tau.height <= hmax {
                        match class_index.get(&(tau.d, tau.m)) {
                            Some(&ti) if images0[ti].inf && classes[ti].height > 0 => tau_in_kernel_ok += 1,
                            Some(_) => tau_in_kernel_fail += 1,
                            None => tau_missing_degree_cut += 1,
                        }
                    } else {
                        tau_unresolved += 1;
                    }
                    *tau_pairs.entry((tau.d, tau.m)).or_insert(0) += 1;
                }
            }
        }
        // (b) the kernel elements themselves: tangent cone at O -> the fibres where tau meets O
        let origin = Proj { x: 0, y: 1, z: 0 };
        let mut kernel_records: Vec<String> = Vec::new();
        let mut pairs_from_kernel_sum = 0u64; // sum over tau in K_0 \ 0 of #{sigma : sigma (-) tau enumerated}, = 2 x unordered pairs
        let mut predicted_fibre0_ok = 0usize;
        let mut predicted_fibre0_fail = 0usize;
        let mut predicted_other_verified = 0usize;
        let mut predicted_other_failed = 0usize;
        let mut predicted_other_skipped = 0usize;
        let mut structural_joint: HashMap<u64, u64> = HashMap::new(); // fibre t -> sum pairs(tau) over tau in K_0 cap K_t
        let mut fibre_cache: HashMap<Option<u64>, Option<(PlaneCurve, Proj)>> = HashMap::new();
        for (ti, tau) in classes.iter().enumerate() {
            if !(images0[ti].inf && tau.height > 0) {
                continue;
            }
            // pairs with difference tau
            let mut pairs_tau = 0u64;
            for s in &classes {
                let diff = mw_sub(s, tau);
                if class_index.contains_key(&(diff.d, diff.m)) {
                    pairs_tau += 1;
                }
            }
            pairs_from_kernel_sum += pairs_tau;
            let m9 = tau.m[8] as usize;
            let (roots, rational_mult): (Vec<((u64, u64), usize)>, usize) = match &curves[ti] {
                Some(pc) => {
                    let r = tangent_cone_roots(&f, pc, m9);
                    let rm = r.iter().map(|x| x.1).sum();
                    (r, rm)
                }
                None => (Vec::new(), 0),
            };
            let mut fibre_list: Vec<(Option<u64>, usize)> = Vec::new();
            for &(v, mult) in &roots {
                fibre_list.push((fibre_tangent_at_origin(&f, &fe, &fc0, v), mult));
            }
            let has0 = fibre_list.iter().any(|(t, _)| *t == Some(0));
            if has0 { predicted_fibre0_ok += 1 } else { predicted_fibre0_fail += 1 }
            // verify the other predicted fibres by the group law on that fibre
            let mut verified: Vec<String> = Vec::new();
            for &(t, mult) in &fibre_list {
                if t == Some(0) {
                    continue;
                }
                let entry = fibre_cache.entry(t).or_insert_with(|| {
                    let ft = pencil_member(&f, &fe, &fc0, t);
                    let (singular, _npts, hasse_ok) = scan_cubic(&f, &ft);
                    if singular || !hasse_ok {
                        None
                    } else {
                        let grp = CubicGroup::new(f, &ft, origin);
                        let (a, b) = (projs[0], projs[1]);
                        let cpt = grp.third(a, b);
                        let hcls = grp.add(grp.add(a, b), cpt);
                        Some((ft, hcls))
                    }
                });
                match entry {
                    None => {
                        predicted_other_skipped += 1;
                        verified.push(format!("{{\"t\": {}, \"mult\": {mult}, \"status\": \"singular_fibre\"}}", fmt_t(t)));
                    }
                    Some((ft, hcls)) => {
                        let grp = CubicGroup::new(f, ft, origin);
                        let xt = specialize(&grp, *hcls, tau, &projs);
                        let ok = xt == origin;
                        if ok { predicted_other_verified += 1 } else { predicted_other_failed += 1 }
                        verified.push(format!("{{\"t\": {}, \"mult\": {mult}, \"status\": \"{}\"}}", fmt_t(t), if ok { "tau_specializes_to_O" } else { "MISMATCH" }));
                        if let Some(tt) = t {
                            if fibres.contains(&tt) {
                                *structural_joint.entry(tt).or_insert(0) += pairs_tau;
                            }
                        }
                    }
                }
            }
            kernel_records.push(format!(
                "{{\"d\": {}, \"m\": {:?}, \"height\": {}, \"m9\": {m9}, \"pairs_with_this_difference\": {pairs_tau}, \"rational_tangent_directions\": {}, \"rational_direction_multiplicity\": {rational_mult}, \"nonrational_directions\": {}, \"predicted_fibres\": [{}], \"fibre0_predicted\": {has0}, \"other_fibres_checked\": [{}]}}",
                tau.d, tau.m, tau.height, roots.len(), m9 - rational_mult,
                fibre_list.iter().map(|(t, m)| format!("[{}, {m}]", fmt_t(*t))).collect::<Vec<_>>().join(", "),
                verified.join(", ")
            ));
        }
        // (b') every distinct tau among the colliding pairs: its curve, tangent cone at O, predicted O-fibres.
        // A pair collides on fibre t iff the tangent cone of C_tau at O contains the tangent direction of F_t.
        struct TauInfo {
            #[allow(dead_code)]
            pairs: u64,
            resolved: bool,
            predicted: Vec<(Option<u64>, usize)>,
            has0: bool,
        }
        let mut tau_infos: Vec<((usize, [i64; 9]), TauInfo)> = Vec::new();
        let mut tau_degree_hist: std::collections::BTreeMap<usize, u64> = std::collections::BTreeMap::new();
        let mut tau_resolved = 0u64;
        let mut tau_unresolved_degree = 0u64;
        let mut tau_curve_not_unique = 0u64;
        let mut tau_fibre0_ok = 0u64;
        let mut tau_fibre0_fail = 0u64;
        let mut pairs_resolved = 0u64;
        let mut pairs_unresolved = 0u64;
        let mut other_fibre_hits: HashMap<Option<u64>, (u64, u64)> = HashMap::new(); // fibre -> (distinct tau, pairs)
        let mut other_directions_rational = 0u64;
        let mut other_directions_nonrational = 0u64;
        let mut other_directions_multiplicity_at_fibre0 = 0u64;
        let mut tau_keys: Vec<(usize, [i64; 9])> = tau_pairs.keys().cloned().collect();
        tau_keys.sort();
        for key in tau_keys {
            let pairs = tau_pairs[&key];
            let (d, m) = key;
            *tau_degree_hist.entry(d).or_insert(0) += 1;
            let mut info = TauInfo { pairs, resolved: false, predicted: Vec::new(), has0: false };
            if d >= 1 && d <= tau_dmax {
                let mult: Vec<usize> = m.iter().map(|&v| v as usize).collect();
                let (ker, _rank, _n) = linear_system(&f, d, &projs, &mult);
                if ker.len() == 1 {
                    let pc = PlaneCurve { d, mons: monomials(d), coef: ker[0].clone() };
                    let m9 = m[8] as usize;
                    let roots = tangent_cone_roots(&f, &pc, m9);
                    let rm: usize = roots.iter().map(|x| x.1).sum();
                    for &(v, mu) in &roots {
                        let t = fibre_tangent_at_origin(&f, &fe, &fc0, v);
                        info.predicted.push((t, mu));
                        if t == Some(0) {
                            info.has0 = true;
                            other_directions_multiplicity_at_fibre0 += (mu as u64) - 1;
                        } else {
                            other_directions_rational += mu as u64;
                            let e = other_fibre_hits.entry(t).or_insert((0, 0));
                            e.0 += 1;
                            e.1 += pairs;
                        }
                    }
                    other_directions_nonrational += (m9 - rm) as u64;
                    info.resolved = true;
                    tau_resolved += 1;
                    pairs_resolved += pairs;
                    if info.has0 { tau_fibre0_ok += 1 } else { tau_fibre0_fail += 1 }
                } else {
                    tau_curve_not_unique += 1;
                    pairs_unresolved += pairs;
                }
            } else {
                tau_unresolved_degree += 1;
                pairs_unresolved += pairs;
            }
            tau_infos.push((key, info));
        }
        let tau_lookup: HashMap<(usize, [i64; 9]), usize> = tau_infos.iter().enumerate().map(|(i, (k, _))| (*k, i)).collect();
        // the fibre with the most predicted joint collisions (a positive control for the joint machinery)
        let mut best: Option<(u64, u64, u64)> = None; // (t, pairs, distinct tau)
        // deterministic choice: the largest predicted block, ties broken by the smallest t
        for (t, (nt, np)) in &other_fibre_hits {
            if let Some(tt) = t {
                if best.map_or(true, |b| *np > b.1 || (*np == b.1 && *tt < b.0)) {
                    best = Some((*tt, *np, *nt));
                }
            }
        }
        let inf_hits = other_fibre_hits.get(&None).cloned().unwrap_or((0, 0));
        let fibres_hit = other_fibre_hits.iter().filter(|(t, _)| t.is_some()).count();
        // distribution over the p rational fibres t != 0 of the predicted joint pairs (resolved tau only)
        let mut per_fibre: Vec<u64> = other_fibre_hits.iter().filter(|(t, _)| t.is_some()).map(|(_, v)| v.1).collect();
        per_fibre.sort_unstable();
        let fibres_total = p as usize; // t in F_p minus t = 0, plus t = infinity
        let zero_fibres = fibres_total.saturating_sub(per_fibre.len());
        let pf_sum: u64 = per_fibre.iter().sum();
        let pf_mean = pf_sum as f64 / fibres_total as f64;
        let pf_max = per_fibre.last().cloned().unwrap_or(0);
        let quantile = |q: f64| -> u64 {
            // quantile over all fibres_total values (zeros first)
            let idx = ((fibres_total as f64) * q).floor() as usize;
            if idx < zero_fibres { 0 } else { per_fibre[(idx - zero_fibres).min(per_fibre.len().saturating_sub(1))] }
        };
        let pf_median = quantile(0.5);
        let pf_q90 = quantile(0.9);
        let pf_q99 = quantile(0.99);
        // verify the positive control fibre exactly
        let control_record = match best {
            None => "null".to_string(),
            Some((tstar, pred_pairs, ntau)) => {
                let ft = pencil_member(&f, &fe, &fc0, Some(tstar));
                let (singular, npts, hasse_ok) = scan_cubic(&f, &ft);
                if singular || !hasse_ok {
                    format!("{{\"t\": {tstar}, \"predicted_joint_pairs\": {pred_pairs}, \"distinct_tau\": {ntau}, \"skipped\": true, \"points\": {npts}}}")
                } else {
                    let grp = CubicGroup::new(f, &ft, origin);
                    let (a, b) = (projs[0], projs[1]);
                    let cpt = grp.third(a, b);
                    let hcls = grp.add(grp.add(a, b), cpt);
                    let imgs: Vec<Pt> = classes.iter().map(|c| encode_pt(&f, specialize(&grp, hcls, c, &projs), origin)).collect();
                    let observed = joint_collision_pairs(&images0, &imgs);
                    let pairs_t = collision_pairs(&imgs);
                    let total_pairs = n_classes * (n_classes - 1) / 2;
                    let chance = (pairs0 as f64) * (pairs_t as f64) / (total_pairs as f64);
                    // split the observed joint pairs: tau resolved and predicted / resolved but not predicted / unresolved
                    let mut groups: HashMap<(Pt, Pt), Vec<usize>> = HashMap::new();
                    for (ci, (x, y)) in images0.iter().zip(imgs.iter()).enumerate() {
                        groups.entry((*x, *y)).or_default().push(ci);
                    }
                    let (mut ok, mut notp, mut unres) = (0u64, 0u64, 0u64);
                    for (_k, idxs) in groups.iter() {
                        for a in 0..idxs.len() {
                            for b in (a + 1)..idxs.len() {
                                let tau = mw_sub(&classes[idxs[a]], &classes[idxs[b]]);
                                match tau_lookup.get(&(tau.d, tau.m)) {
                                    Some(&ix) if tau_infos[ix].1.resolved => {
                                        if tau_infos[ix].1.predicted.iter().any(|(tt, _)| *tt == Some(tstar)) { ok += 1 } else { notp += 1 }
                                    }
                                    _ => unres += 1,
                                }
                            }
                        }
                    }
                    format!("{{\"t\": {tstar}, \"predicted_joint_pairs\": {pred_pairs}, \"distinct_tau\": {ntau}, \"skipped\": false, \"points\": {npts}, \"observed_joint_pairs\": {observed}, \"observed_pairs_predicted_by_their_tau\": {ok}, \"observed_pairs_resolved_not_predicted\": {notp}, \"observed_pairs_tau_unresolved\": {unres}, \"collision_pairs\": {pairs_t}, \"chance_expected_joint\": {chance:.3}, \"exact_match_on_resolved\": {}}}", ok == pred_pairs && notp == 0)
                }
            }
        };
        let mut fibre_hit_sorted: Vec<(Option<u64>, (u64, u64))> = other_fibre_hits.iter().map(|(t, v)| (*t, *v)).collect();
        fibre_hit_sorted.sort_by(|a, b| b.1 .1.cmp(&a.1 .1).then(a.0.cmp(&b.0)));
        let top_fibres: Vec<String> = fibre_hit_sorted.iter().take(8).map(|(t, (nt, np))| format!("[{}, {nt}, {np}]", fmt_t(*t))).collect();
        let tau_resolution = format!(
            "\"tau_resolution\": {{\"tau_dmax\": {tau_dmax}, \"distinct_tau\": {}, \"resolved\": {tau_resolved}, \"unresolved_degree\": {tau_unresolved_degree}, \"curve_not_unique\": {tau_curve_not_unique}, \"fibre0_in_tangent_cone_ok\": {tau_fibre0_ok}, \"fibre0_in_tangent_cone_fail\": {tau_fibre0_fail}, \"pairs_resolved\": {pairs_resolved}, \"pairs_unresolved\": {pairs_unresolved}, \"tau_degree_histogram\": {{{}}}, \"other_directions_rational\": {other_directions_rational}, \"other_directions_nonrational\": {other_directions_nonrational}, \"extra_multiplicity_at_fibre0\": {other_directions_multiplicity_at_fibre0}, \"other_fibres_hit_distinct\": {fibres_hit}, \"predicted_joint_over_fibres\": {{\"fibres\": {fibres_total}, \"zero\": {zero_fibres}, \"mean\": {pf_mean:.2}, \"median\": {pf_median}, \"q90\": {pf_q90}, \"q99\": {pf_q99}, \"max\": {pf_max}}}, \"fibre_at_infinity_hits\": [{}, {}], \"top_fibres_t_distinct_tau_pairs\": [{}], \"positive_control_fibre\": {control_record}}}",
            tau_infos.len(),
            tau_degree_hist.iter().map(|(d, c)| format!("\"{d}\": {c}")).collect::<Vec<_>>().join(", "),
            inf_hits.0, inf_hits.1,
            top_fibres.join(", ")
        );

        // (c) joint collisions per listed fibre, split by whether tau is enumerated
        let mut joint_records: Vec<String> = Vec::new();
        for (t, images_t) in &images_by_fibre {
            let mut groups: HashMap<(Pt, Pt), Vec<usize>> = HashMap::new();
            for (ci, (x, y)) in images0.iter().zip(images_t.iter()).enumerate() {
                groups.entry((*x, *y)).or_default().push(ci);
            }
            let mut resolved = 0u64;
            let mut unresolved = 0u64;
            let mut min_k = i64::MAX;
            let mut predicted_by_tau_ok = 0u64; // observed joint pair whose resolved tau predicts fibre t
            let mut predicted_by_tau_fail = 0u64;
            for (_k, idxs) in groups.iter() {
                for a in 0..idxs.len() {
                    for b in (a + 1)..idxs.len() {
                        let tau = mw_sub(&classes[idxs[a]], &classes[idxs[b]]);
                        min_k = min_k.min(intersection_number(&classes[idxs[a]], &classes[idxs[b]]));
                        if tau.height <= hmax { resolved += 1 } else { unresolved += 1 }
                        if let Some(&ix) = tau_lookup.get(&(tau.d, tau.m)) {
                            let info = &tau_infos[ix].1;
                            if info.resolved {
                                if info.predicted.iter().any(|(tt, _)| *tt == Some(*t)) { predicted_by_tau_ok += 1 } else { predicted_by_tau_fail += 1 }
                            }
                        }
                    }
                }
            }
            let structural = structural_joint.get(t).cloned().unwrap_or(0);
            let predicted_from_resolution = other_fibre_hits.get(&Some(*t)).map(|v| v.1).unwrap_or(0);
            joint_records.push(format!(
                "{{\"t\": {t}, \"joint_pairs_observed\": {}, \"joint_pairs_tau_enumerated\": {resolved}, \"joint_pairs_tau_not_enumerated\": {unresolved}, \"structural_from_enumerated_kernel\": {}, \"predicted_from_tau_resolution\": {predicted_from_resolution}, \"observed_pairs_predicted_by_their_tau\": {predicted_by_tau_ok}, \"observed_pairs_not_predicted\": {predicted_by_tau_fail}, \"min_intersection_number_among_joint_pairs\": {}}}",
                resolved + unresolved, structural / 2, if min_k == i64::MAX { "null".to_string() } else { min_k.to_string() }
            ));
        }
        // (d) lines: an independent check of the collision criterion without any group law
        let line_idx: Vec<usize> = classes.iter().enumerate().filter(|(_, c)| c.d == 1).map(|(i, _)| i).collect();
        let mut lines_pairs_disjoint = 0u64;
        let mut lines_meet_at_base_point = 0u64;
        let mut lines_fibre0_consistent = 0u64;
        let mut lines_fibre0_inconsistent = 0u64;
        let mut lines_fibre_t_consistent = 0u64;
        let mut lines_fibre_t_inconsistent = 0u64;
        let mut lines_intersection_one = 0u64;
        for a in 0..line_idx.len() {
            for b in (a + 1)..line_idx.len() {
                let (ia, ib) = (line_idx[a], line_idx[b]);
                let (ca, cb) = (&classes[ia], &classes[ib]);
                if (0..9).any(|i| ca.m[i] != 0 && cb.m[i] != 0) {
                    continue; // share a base point: never collide elsewhere
                }
                lines_pairs_disjoint += 1;
                if intersection_number(ca, cb) == 1 {
                    lines_intersection_one += 1;
                }
                let (la, lb) = match (&curves[ia], &curves[ib]) {
                    (Some(x), Some(y)) => (x, y),
                    _ => continue,
                };
                let q = line_meet(&f, &la.coef, &lb.coef);
                if projs.contains(&q) {
                    lines_meet_at_base_point += 1;
                    continue;
                }
                let tq = fibre_through(&f, &fe, &fc0, q);
                let coll0 = images0[ia] == images0[ib];
                if coll0 == (tq == Some(0)) { lines_fibre0_consistent += 1 } else { lines_fibre0_inconsistent += 1 }
                for (t, images_t) in &images_by_fibre {
                    let collt = images_t[ia] == images_t[ib];
                    if collt == (tq == Some(*t)) { lines_fibre_t_consistent += 1 } else { lines_fibre_t_inconsistent += 1 }
                }
            }
        }
        let collision_locus = format!(
            "\"collision_locus\": {{\"colliding_pairs_fibre0\": {pairs0}, \"pairs_by_tau_height\": {{{}}}, \"intersection_identity_ok\": {identity_ok}, \"intersection_identity_fail\": {identity_fail}, \"tau_enumerated_and_in_kernel\": {tau_in_kernel_ok}, \"tau_enumerated_not_in_kernel\": {tau_in_kernel_fail}, \"tau_not_enumerated\": {tau_unresolved}, \"tau_below_hmax_but_cut_by_dmax\": {tau_missing_degree_cut}, {tau_resolution}, \"pairs_that_cannot_collide_on_a_second_fibre\": {cannot_jointly_collide}, \"pairs_from_kernel_sum_halved\": {}, \"kernel_fibre0\": [{}], \"kernel_tangent_cone\": {{\"fibre0_predicted_ok\": {predicted_fibre0_ok}, \"fibre0_predicted_fail\": {predicted_fibre0_fail}, \"other_fibres_verified\": {predicted_other_verified}, \"other_fibres_failed\": {predicted_other_failed}, \"other_fibres_singular\": {predicted_other_skipped}}}, \"joint\": [{}], \"lines\": {{\"disjoint_pairs\": {lines_pairs_disjoint}, \"intersection_number_one\": {lines_intersection_one}, \"meet_at_base_point\": {lines_meet_at_base_point}, \"fibre0_consistent\": {lines_fibre0_consistent}, \"fibre0_inconsistent\": {lines_fibre0_inconsistent}, \"fibre_t_consistent\": {lines_fibre_t_consistent}, \"fibre_t_inconsistent\": {lines_fibre_t_inconsistent}}}}}",
            pairs_by_tau_height.iter().map(|(h, c)| format!("\"{h}\": {c}")).collect::<Vec<_>>().join(", "),
            pairs_from_kernel_sum / 2,
            kernel_records.join(", "),
            joint_records.join(", ")
        );

        // ---- coverage tables
        let elapsed = t0.elapsed().as_secs_f64();
        writeln!(out, "    {{").unwrap();
        writeln!(out, "      \"p\": {p}, \"a\": {}, \"b\": {}, \"N\": {n}, \"curve_search_tries\": {tries}, \"base_point_tries\": {gp_tries},", curve.a, curve.b).unwrap();
        write!(out, "      \"base_points\": [").unwrap();
        for (k, q) in pts.iter().enumerate() {
            write!(out, "{}[{}, {}]", if k > 0 { ", " } else { "" }, q.x, q.y).unwrap();
        }
        writeln!(out, "],").unwrap();
        writeln!(out, "      \"pencil_second_generator\": {:?},", fc0.coef).unwrap();
        writeln!(out, "      \"uniqueness_ok\": {uniq_ok}, \"uniqueness_fail\": {},", uniq_fail.len()).unwrap();
        write!(out, "      \"uniqueness_failures\": [").unwrap();
        for (k, s) in uniq_fail.iter().take(20).enumerate() {
            write!(out, "{}\"{}\"", if k > 0 { ", " } else { "" }, json_escape(s)).unwrap();
        }
        writeln!(out, "],").unwrap();
        writeln!(out, "      \"on_curve_ok_fibre0\": {onc_ok}, \"on_curve_fail_fibre0\": {onc_fail}, \"predicted_point_at_infinity\": {x_at_inf},").unwrap();
        writeln!(out, "      \"kernel_size_fibre0\": {},", kernel_size(&classes, &images0)).unwrap();
        writeln!(out, "      \"collision_pairs_fibre0\": {pairs0},").unwrap();
        writeln!(out, "      \"arms\": [").unwrap();
        for (ai, arm) in arms.iter().enumerate() {
            let tab = distinct_by_height(&classes, &arm.images, hmax);
            write!(out, "        {{\"name\": \"{}\", \"kernel_size\": {}, \"collision_pairs\": {}, \"coverage\": [", arm.name, kernel_size(&classes, &arm.images), collision_pairs(&arm.images)).unwrap();
            for (k, (h, nc, nd)) in tab.iter().enumerate() {
                let expect = (n as f64) * (1.0 - (1.0 - 1.0 / n as f64).powi(*nc as i32));
                write!(out, "{}{{\"height\": {h}, \"classes\": {nc}, \"distinct\": {nd}, \"random_expected_distinct\": {expect:.2}}}", if k > 0 { ", " } else { "" }).unwrap();
            }
            writeln!(out, "]}}{}", if ai + 1 < arms.len() { "," } else { "" }).unwrap();
        }
        writeln!(out, "      ],").unwrap();
        // coverage summary at the full height: the section arm against the empirical null of the random arms
        {
            let final_distinct = |arm: &Arm| distinct_by_height(&classes, &arm.images, hmax).last().map(|x| x.2).unwrap_or(0);
            let sec = final_distinct(&arms[0]);
            let sec_pairs = collision_pairs(&arms[0].images);
            let rnd: Vec<usize> = arms.iter().filter(|a| a.name.starts_with("random_")).map(|a| final_distinct(a)).collect();
            let rnd_pairs: Vec<u64> = arms.iter().filter(|a| a.name.starts_with("random_")).map(|a| collision_pairs(&a.images)).collect();
            let k = rnd.len().max(1) as f64;
            let mean = rnd.iter().sum::<usize>() as f64 / k;
            let var = rnd.iter().map(|&v| (v as f64 - mean).powi(2)).sum::<f64>() / (k - 1.0).max(1.0);
            let ge = rnd.iter().filter(|&&v| v >= sec).count();
            let le = rnd.iter().filter(|&&v| v <= sec).count();
            let pmean = rnd_pairs.iter().sum::<u64>() as f64 / k;
            writeln!(out, "      \"coverage_summary\": {{\"height\": {hmax}, \"sections_distinct\": {sec}, \"sections_collision_pairs\": {sec_pairs}, \"random_arms\": {}, \"random_distinct\": {:?}, \"random_mean\": {mean:.2}, \"random_sd\": {:.2}, \"random_min\": {}, \"random_max\": {}, \"random_arms_at_or_above_sections\": {ge}, \"random_arms_at_or_below_sections\": {le}, \"random_collision_pairs_mean\": {pmean:.1}, \"uniform_expected_distinct\": {:.2}}},",
                rnd.len(), rnd, var.sqrt(), rnd.iter().min().cloned().unwrap_or(0), rnd.iter().max().cloned().unwrap_or(0),
                (n as f64) * (1.0 - (1.0 - 1.0 / n as f64).powi(classes.len() as i32))).unwrap();
        }
        writeln!(out, "      \"fibres\": [{}],", fibre_records.join(", ")).unwrap();
        writeln!(out, "      {collision_locus},").unwrap();
        writeln!(out, "      \"wall_seconds_not_a_benchmark\": {elapsed:.3}").unwrap();
        writeln!(out, "    }}{}", if pi + 1 < primes.len() { "," } else { "" }).unwrap();
    }
    writeln!(out, "  ]").unwrap();
    writeln!(out, "}}").unwrap();
    print!("{out}");
}
