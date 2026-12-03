//! Reference arithmetic and normalized full-point Velu maps over Fp[Z]/(Z^5-Z-c).
//! Variable-time research implementation; not a production cryptographic API.
use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};
use serde_json::{json, Value};
use std::cell::Cell;

pub mod base_polynomial;

pub type F = [BigUint; 5];
pub type Point = Option<(F, F)>;

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Counts {
    pub add: u64,
    pub mul: u64,
    pub inv: u64,
    pub frob: u64,
    pub base_mul: u64,
    pub base_inv: u64,
}
impl Counts {
    pub fn since(self, before: Self) -> Self {
        Self {
            add: self.add - before.add,
            mul: self.mul - before.mul,
            inv: self.inv - before.inv,
            frob: self.frob - before.frob,
            base_mul: self.base_mul - before.base_mul,
            base_inv: self.base_inv - before.base_inv,
        }
    }
    pub fn json(self) -> Value {
        json!({"extension_add":self.add,"extension_mul":self.mul,
            "extension_inv":self.inv,"frobenius":self.frob,
            "base_mul":self.base_mul,"base_inv":self.base_inv})
    }
}

pub struct Field {
    pub p: BigUint,
    pub q: BigUint,
    pub c: u32,
    matrix: [F; 5],
    counts: Cell<Counts>,
}
impl Field {
    /// The caller supplies a known prime. This is not a primality test.
    pub fn new(p: BigUint, c: u32) -> Result<Self, String> {
        Self::new_counted(p, c).map_err(|(error, _)| error)
    }
    /// Retains the abstract field-operation ledger even for rejected candidates.
    pub fn new_counted(p: BigUint, c: u32) -> Result<Self, (String, Counts)> {
        if p <= BigUint::from(3u32) || p.bits() > 192 || c == 0 || c > 32 {
            return Err(("unsupported field parameters".into(), Counts::default()));
        }
        let mut f = Self {
            q: p.pow(5),
            p,
            c,
            matrix: std::array::from_fn(|_| Self::zero()),
            counts: Cell::default(),
        };
        let z = f.z();
        let zp = f.pow(&z, &f.p);
        // Degree-five Rabin certificate: no linear factors and Z^(p^5)=Z.
        let mut modulus = vec![
            (&f.p - BigUint::from(c) % &f.p) % &f.p,
            &f.p - BigUint::one(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::zero(),
            BigUint::one(),
        ];
        let mut g = f.sub(&zp, &z).to_vec();
        trim(&mut g);
        while !g.is_empty() {
            let mut rem = modulus;
            let mut counts = f.counts();
            counts.base_inv += 1;
            f.counts.set(counts);
            let lead_inv = g.last().unwrap().modpow(&(&f.p - 2u32), &f.p);
            while rem.len() >= g.len() {
                let j = rem.len() - g.len();
                let mut counts = f.counts();
                counts.base_mul += 1 + g.len() as u64;
                f.counts.set(counts);
                let scale = rem.last().unwrap() * &lead_inv % &f.p;
                for i in 0..g.len() {
                    rem[i + j] = (&rem[i + j] + &f.p - (&scale * &g[i] % &f.p)) % &f.p;
                }
                trim(&mut rem);
            }
            modulus = g;
            g = rem;
        }
        if modulus.len() != 1 {
            return Err(("reducible: linear factor".into(), f.counts()));
        }
        let mut orbit = zp.clone();
        for _ in 1..5 {
            orbit = f.pow(&orbit, &f.p);
        }
        if orbit != z {
            return Err((
                "reducible: failed fifth Frobenius identity".into(),
                f.counts(),
            ));
        }
        f.matrix[0] = f.one();
        for i in 1..5 {
            f.matrix[i] = f.mul(&f.matrix[i - 1], &zp);
        }
        Ok(f)
    }
    pub fn zero() -> F {
        std::array::from_fn(|_| BigUint::zero())
    }
    pub fn one(&self) -> F {
        self.constant(1)
    }
    pub fn constant(&self, n: u32) -> F {
        let mut a = Self::zero();
        a[0] = BigUint::from(n) % &self.p;
        a
    }
    pub fn base(&self, n: BigUint) -> F {
        let mut a = Self::zero();
        a[0] = n % &self.p;
        a
    }
    pub fn z(&self) -> F {
        let mut a = Self::zero();
        a[1] = BigUint::one();
        a
    }
    pub fn is_base(a: &F) -> bool {
        a[1..].iter().all(Zero::is_zero)
    }
    pub fn counts(&self) -> Counts {
        self.counts.get()
    }
    pub fn reset_counts(&self) {
        self.counts.set(Counts::default());
    }
    pub fn add(&self, a: &F, b: &F) -> F {
        let mut c = self.counts.get();
        c.add += 1;
        self.counts.set(c);
        std::array::from_fn(|i| (&a[i] + &b[i]) % &self.p)
    }
    pub fn neg(&self, a: &F) -> F {
        std::array::from_fn(|i| (&self.p - &a[i]) % &self.p)
    }
    pub fn sub(&self, a: &F, b: &F) -> F {
        self.add(a, &self.neg(b))
    }
    pub fn scale(&self, a: &F, n: u32) -> F {
        self.scale_base(a, &BigUint::from(n))
    }
    fn scale_base(&self, a: &F, n: &BigUint) -> F {
        let mut c = self.counts.get();
        c.base_mul += 5;
        self.counts.set(c);
        std::array::from_fn(|i| (&a[i] * n) % &self.p)
    }
    pub fn mul(&self, a: &F, b: &F) -> F {
        let mut c = self.counts.get();
        c.mul += 1;
        c.base_mul += 29;
        self.counts.set(c);
        let mut t: [BigUint; 9] = std::array::from_fn(|_| BigUint::zero());
        for i in 0..5 {
            for j in 0..5 {
                t[i + j] += &a[i] * &b[j];
            }
        }
        // Z^5=Z+c; degree <=8 needs exactly four reductions.
        for k in (5..9).rev() {
            let v = t[k].clone();
            t[k - 4] += &v;
            t[k - 5] += v * self.c;
        }
        std::array::from_fn(|i| &t[i] % &self.p)
    }
    pub fn sq(&self, a: &F) -> F {
        self.mul(a, a)
    }
    pub fn pow(&self, a: &F, n: &BigUint) -> F {
        let mut v = self.one();
        for i in (0..n.bits()).rev() {
            v = self.sq(&v);
            if n.bit(i) {
                v = self.mul(&v, a);
            }
        }
        v
    }
    pub fn frob(&self, a: &F) -> F {
        let mut c = self.counts.get();
        c.frob += 1;
        self.counts.set(c);
        let mut v = Self::zero();
        for i in 0..5 {
            v = self.add(&v, &self.scale_base(&self.matrix[i], &a[i]));
        }
        v
    }
    pub fn trace(&self, a: &F) -> F {
        let mut v = a.clone();
        let mut out = a.clone();
        for _ in 1..5 {
            v = self.frob(&v);
            out = self.add(&out, &v);
        }
        assert!(Self::is_base(&out));
        out
    }
    pub fn inv(&self, a: &F) -> F {
        assert_ne!(*a, Self::zero(), "division by zero");
        let mut c = self.counts.get();
        c.inv += 1;
        c.base_inv += 1;
        self.counts.set(c);
        // a^-1 = product of other four conjugates / Norm(a).
        let mut v = a.clone();
        let mut other = self.one();
        for _ in 1..5 {
            v = self.frob(&v);
            other = self.mul(&other, &v);
        }
        let norm = self.mul(a, &other);
        assert!(Self::is_base(&norm));
        assert!(!norm[0].is_zero());
        self.scale_base(&other, &norm[0].modpow(&(&self.p - 2u32), &self.p))
    }
}
fn trim(p: &mut Vec<BigUint>) {
    while p.last().is_some_and(Zero::is_zero) {
        p.pop();
    }
}
pub fn code(a: &F) -> Value {
    json!(a.iter().map(ToString::to_string).collect::<Vec<_>>())
}
pub fn point_code(p: &Point) -> Value {
    p.as_ref()
        .map(|(x, y)| json!([code(x), code(y)]))
        .unwrap_or(Value::Null)
}

pub struct Curve<'a> {
    pub f: &'a Field,
    pub a: F,
    pub b: F,
}
impl Curve<'_> {
    pub fn nonsingular(&self) -> bool {
        let f = self.f;
        f.add(
            &f.scale(&f.mul(&f.sq(&self.a), &self.a), 4),
            &f.scale(&f.sq(&self.b), 27),
        ) != Field::zero()
    }
    pub fn rhs(&self, x: &F) -> F {
        let f = self.f;
        f.add(&f.add(&f.mul(&f.sq(x), x), &f.mul(&self.a, x)), &self.b)
    }
    pub fn on(&self, p: &Point) -> bool {
        p.as_ref().is_none_or(|(x, y)| self.f.sq(y) == self.rhs(x))
    }
    pub fn neg(&self, p: &Point) -> Point {
        p.as_ref().map(|(x, y)| (x.clone(), self.f.neg(y)))
    }
    pub fn add(&self, p: &Point, q: &Point) -> Point {
        let f = self.f;
        let ((x, y), (u, v)) = match (p, q) {
            (None, _) => return q.clone(),
            (_, None) => return p.clone(),
            (Some(p), Some(q)) => (p, q),
        };
        if x == u && f.add(y, v) == Field::zero() {
            return None;
        }
        let slope = if p == q {
            f.mul(
                &f.add(&f.scale(&f.sq(x), 3), &self.a),
                &f.inv(&f.scale(y, 2)),
            )
        } else {
            f.mul(&f.sub(v, y), &f.inv(&f.sub(u, x)))
        };
        let xx = f.sub(&f.sub(&f.sq(&slope), x), u);
        Some((xx.clone(), f.sub(&f.mul(&slope, &f.sub(x, &xx)), y)))
    }
    pub fn mul(&self, p: &Point, n: &BigUint) -> Point {
        let Some((x, y)) = p else {
            return None;
        };
        let f = self.f;
        let mut r = Jac {
            x: f.one(),
            y: f.one(),
            z: Field::zero(),
        };
        for i in (0..n.bits()).rev() {
            r = self.double(&r);
            if n.bit(i) {
                r = self.mixed(&r, x, y);
            }
        }
        if r.z == Field::zero() {
            return None;
        }
        let zi = f.inv(&r.z);
        let z2 = f.sq(&zi);
        Some((f.mul(&r.x, &z2), f.mul(&r.y, &f.mul(&z2, &zi))))
    }
    fn double(&self, p: &Jac) -> Jac {
        let f = self.f;
        if p.z == Field::zero() || p.y == Field::zero() {
            return Jac {
                x: f.one(),
                y: f.one(),
                z: Field::zero(),
            };
        }
        let aa = f.sq(&p.x);
        let bb = f.sq(&p.y);
        let cc = f.sq(&bb);
        let dd = f.scale(&f.sub(&f.sub(&f.sq(&f.add(&p.x, &bb)), &aa), &cc), 2);
        let ee = f.add(&f.scale(&aa, 3), &f.mul(&self.a, &f.sq(&f.sq(&p.z))));
        let xx = f.sub(&f.sq(&ee), &f.scale(&dd, 2));
        Jac {
            x: xx.clone(),
            y: f.sub(&f.mul(&ee, &f.sub(&dd, &xx)), &f.scale(&cc, 8)),
            z: f.scale(&f.mul(&p.y, &p.z), 2),
        }
    }
    fn mixed(&self, p: &Jac, x: &F, y: &F) -> Jac {
        let f = self.f;
        if p.z == Field::zero() {
            return Jac {
                x: x.clone(),
                y: y.clone(),
                z: f.one(),
            };
        }
        let zz = f.sq(&p.z);
        let u = f.mul(x, &zz);
        let s = f.mul(y, &f.mul(&p.z, &zz));
        if u == p.x {
            return if s == p.y {
                self.double(p)
            } else {
                Jac {
                    x: f.one(),
                    y: f.one(),
                    z: Field::zero(),
                }
            };
        }
        let h = f.sub(&u, &p.x);
        let hh = f.sq(&h);
        let ii = f.scale(&hh, 4);
        let j = f.mul(&h, &ii);
        let rr = f.scale(&f.sub(&s, &p.y), 2);
        let v = f.mul(&p.x, &ii);
        let xx = f.sub(&f.sub(&f.sq(&rr), &j), &f.scale(&v, 2));
        Jac {
            x: xx.clone(),
            y: f.sub(&f.mul(&rr, &f.sub(&v, &xx)), &f.scale(&f.mul(&p.y, &j), 2)),
            z: f.sub(&f.sub(&f.sq(&f.add(&p.z, &h)), &zz), &hh),
        }
    }
    pub fn frob(&self, p: &Point) -> Point {
        p.as_ref().map(|(x, y)| (self.f.frob(x), self.f.frob(y)))
    }
}
struct Jac {
    x: F,
    y: F,
    z: F,
}

#[derive(Clone)]
pub struct Term {
    pub u: F,
    pub t: F,
    pub v: F,
}
pub struct Velu<'a> {
    pub curve: Curve<'a>,
    pub target_a: F,
    pub target_b: F,
    pub kernel: Vec<Point>,
    pub terms: Vec<Term>,
    pub reps: Vec<Term>,
    pub setup_counts: [Counts; 3],
}
impl<'a> Velu<'a> {
    pub fn new(curve: Curve<'a>, k: Point, ell: u64, lambda: u64) -> Result<Self, String> {
        let f = curve.f;
        let start = f.counts();
        if ell < 3
            || ell > 4093
            || ell % 2 == 0
            || lambda == 0
            || lambda >= ell
            || k.is_none()
            || !curve.on(&k)
        {
            return Err("invalid kernel input".into());
        }
        if !Field::is_base(&curve.a) || !Field::is_base(&curve.b) || !curve.nonsingular() {
            return Err("source must be a nonsingular base-field curve".into());
        }
        if curve.mul(&k, &BigUint::from(ell)).is_some() {
            return Err("kernel order mismatch".into());
        }
        if curve.frob(&k) != curve.mul(&k, &BigUint::from(lambda)) {
            return Err("Frobenius eigenvalue mismatch".into());
        }
        let guards = f.counts();
        let mut kernel = Vec::new();
        let mut t = k.clone();
        for _ in 1..ell {
            if t.is_none() {
                return Err("kernel order is not exact".into());
            }
            kernel.push(t.clone());
            t = curve.add(&t, &k);
        }
        if t.is_some() {
            return Err("kernel failed to close".into());
        }
        let enumeration = f.counts();
        let terms: Vec<_> = kernel
            .iter()
            .take(((ell - 1) / 2) as usize)
            .map(|q| {
                let u = q.as_ref().unwrap().0.clone();
                Term {
                    t: f.add(&f.scale(&f.sq(&u), 6), &f.scale(&curve.a, 2)),
                    v: f.scale(&curve.rhs(&u), 4),
                    u,
                }
            })
            .collect();
        // Distinct double poles with nonzero leading terms certify x-map degree ell:
        // D=product(X-u), deg(D)=(ell-1)/2; numerator degree ell, with no cancellation.
        for (i, term) in terms.iter().enumerate() {
            if term.v == Field::zero() || terms[..i].iter().any(|other| other.u == term.u) {
                return Err("x-map pole certificate failed".into());
            }
            let j = ((i as u64 + 1) * lambda) % ell;
            if j == 0 {
                return Err("noninvertible Frobenius eigenvalue".into());
            }
            let conjugate = &terms[(j.min(ell - j) - 1) as usize];
            if f.frob(&term.u) != conjugate.u
                || f.frob(&term.t) != conjugate.t
                || f.frob(&term.v) != conjugate.v
            {
                return Err("Frobenius term correspondence failed".into());
            }
        }
        let mut seen = vec![false; ((ell + 1) / 2) as usize];
        let mut reps = Vec::new();
        for i in 1..=(ell - 1) / 2 {
            if seen[i as usize] {
                continue;
            }
            reps.push(terms[(i - 1) as usize].clone());
            let mut j = i;
            for _ in 0..5 {
                if j == 0 {
                    return Err("noninvertible Frobenius eigenvalue".into());
                }
                let canonical = j.min(ell - j) as usize;
                if seen[canonical] {
                    return Err("kernel Frobenius orbit is not size five".into());
                }
                seen[canonical] = true;
                j = j * lambda % ell;
            }
            if j.min(ell - j) != i {
                return Err("kernel Frobenius orbit does not close".into());
            }
        }
        if !seen[1..].iter().all(|covered| *covered) {
            return Err("incomplete Frobenius orbit coverage".into());
        }
        let mut st = Field::zero();
        let mut sw = Field::zero();
        for term in &terms {
            st = f.add(&st, &term.t);
            sw = f.add(&sw, &f.add(&term.v, &f.mul(&term.u, &term.t)));
        }
        let target_a = f.sub(&curve.a, &f.scale(&st, 5));
        let target_b = f.sub(&curve.b, &f.scale(&sw, 7));
        if !Field::is_base(&target_a) || !Field::is_base(&target_b) {
            return Err("codomain does not descend".into());
        }
        if !(Curve {
            f,
            a: target_a.clone(),
            b: target_b.clone(),
        })
        .nonsingular()
        {
            return Err("singular codomain".into());
        }
        let setup_counts = [
            guards.since(start),
            enumeration.since(guards),
            f.counts().since(enumeration),
        ];
        Ok(Self {
            curve,
            target_a,
            target_b,
            kernel,
            terms,
            reps,
            setup_counts,
        })
    }
    pub fn target(&self) -> Curve<'a> {
        Curve {
            f: self.curve.f,
            a: self.target_a.clone(),
            b: self.target_b.clone(),
        }
    }
    pub fn direct(&self, p: &Point) -> Point {
        assert!(self.curve.on(p), "point off source curve");
        if p.is_none() || self.kernel.contains(p) {
            return None;
        }
        let f = self.curve.f;
        let (mut xx, mut yy) = p.clone().unwrap();
        for q in &self.kernel {
            let (xq, yq) = q.as_ref().unwrap();
            let (x, y) = self.curve.add(p, q).unwrap();
            xx = f.add(&xx, &f.sub(&x, xq));
            yy = f.add(&yy, &f.sub(&y, yq));
        }
        Some((xx, yy))
    }
    fn sum(&self, x: &F, terms: &[Term]) -> (F, F) {
        let f = self.curve.f;
        let (mut sx, mut sy) = (Field::zero(), Field::zero());
        for term in terms {
            let d = f.inv(&f.sub(x, &term.u));
            let d2 = f.sq(&d);
            let d3 = f.mul(&d2, &d);
            sx = f.add(&sx, &f.add(&f.mul(&term.t, &d), &f.mul(&term.v, &d2)));
            sy = f.add(
                &sy,
                &f.add(&f.mul(&term.t, &d2), &f.scale(&f.mul(&term.v, &d3), 2)),
            );
        }
        (sx, sy)
    }
    pub fn paired(&self, p: &Point) -> Point {
        assert!(self.curve.on(p), "point off source curve");
        let Some((x, y)) = p else {
            return None;
        };
        if self.terms.iter().any(|t| &t.u == x) {
            return None;
        }
        let f = self.curve.f;
        let (sx, sy) = self.sum(x, &self.terms);
        Some((f.add(x, &sx), f.mul(y, &f.sub(&f.one(), &sy))))
    }
    pub fn traced(&self, p: &Point) -> Result<Point, String> {
        let Some((x, y)) = p else {
            return Ok(None);
        };
        if !Field::is_base(x) || !Field::is_base(y) {
            return Err("trace evaluator requires a base-field point".into());
        }
        if !self.curve.on(p) {
            return Err("point off source curve".into());
        }
        let f = self.curve.f;
        let (sx, sy) = self.sum(x, &self.reps);
        Ok(Some((
            f.add(x, &f.trace(&sx)),
            f.mul(y, &f.sub(&f.one(), &f.trace(&sy))),
        )))
    }
    /// Checks a candidate full-point image against original Velu and the codomain.
    pub fn verify_image(&self, input: &Point, output: &Point) -> bool {
        self.curve.on(input) && self.target().on(output) && self.direct(input) == *output
    }
}

pub fn extension_order(p: &BigUint, r: &BigUint) -> BigUint {
    let pp = BigInt::from(p.clone());
    let tt = BigInt::from(p.clone()) + BigInt::one() - BigInt::from(r.clone());
    let (mut s0, mut s1) = (BigInt::from(2), tt.clone());
    for _ in 2..=5 {
        let s = &tt * &s1 - &pp * &s0;
        s0 = s1;
        s1 = s;
    }
    (BigInt::from(p.pow(5)) + BigInt::one() - s1)
        .to_biguint()
        .unwrap()
}

pub fn kernel_generator(
    curve: &Curve<'_>,
    order: &BigUint,
    ell: u64,
    lambda: u64,
) -> Result<(Point, Vec<Value>), String> {
    if order % ell != BigUint::zero() {
        return Err("ell does not divide group order".into());
    }
    let cofactor = order / ell;
    if &cofactor % ell == BigUint::zero() {
        return Err("higher ell valuation requires separate projection".into());
    }
    let f = curve.f;
    if &f.q % 4u32 != BigUint::from(3u32) {
        return Err("square-root shortcut unavailable".into());
    }
    let exponent = (&f.q + 1u32) / 4u32;
    let mut attempts = Vec::new();
    for i in 0..32u32 {
        let x = f.add(&f.z(), &f.constant(i));
        let rhs = curve.rhs(&x);
        let y = f.pow(&rhs, &exponent);
        if f.sq(&y) != rhs {
            attempts.push(json!({"i":i,"outcome":"nonsquare"}));
            continue;
        }
        let k = curve.mul(&Some((x, y)), &cofactor);
        if k.is_none() {
            attempts.push(json!({"i":i,"outcome":"identity_projection"}));
            continue;
        }
        if !curve.on(&k) || curve.mul(&k, &BigUint::from(ell)).is_some() {
            return Err("projected kernel order check failed".into());
        }
        if curve.frob(&k) != curve.mul(&k, &BigUint::from(lambda)) {
            return Err("projected kernel eigenvalue check failed".into());
        }
        attempts.push(json!({"i":i,"outcome":"accepted"}));
        return Ok((k, attempts));
    }
    Err(format!(
        "kernel candidate budget exhausted; attempts={attempts:?}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn field() -> Field {
        (1..=32)
            .find_map(|c| Field::new(7u32.into(), c).ok())
            .unwrap()
    }

    #[test]
    fn trace_full_point_map_matches_direct_on_degree_five_kernel() {
        let f = field();
        // Find a nonsingular E/F7 with trace -2, so the 11-torsion
        // eigenvalue 3 has order five and N5 = 17050 = 11*1550.
        let mut selected = None;
        'curves: for a in 0..7u32 {
            for b in 0..7u32 {
                if (4 * a * a * a + 27 * b * b) % 7 == 0 {
                    continue;
                }
                let curve = Curve {
                    f: &f,
                    a: f.constant(a),
                    b: f.constant(b),
                };
                let mut points = vec![None];
                for x in 0..7 {
                    for y in 0..7 {
                        let p = Some((f.constant(x), f.constant(y)));
                        if curve.on(&p) {
                            points.push(p);
                        }
                    }
                }
                if points.len() == 10 {
                    selected = Some((curve, points));
                    break 'curves;
                }
            }
        }
        let (curve, points) = selected.unwrap();
        let order = extension_order(&f.p, &10u32.into());
        assert_eq!(order, BigUint::from(17050u32));
        let (kernel, _) = kernel_generator(&curve, &order, 11, 3).unwrap();
        let wrong = Velu::new(
            Curve {
                f: &f,
                a: curve.a.clone(),
                b: curve.b.clone(),
            },
            kernel.clone(),
            11,
            6,
        );
        assert!(wrong.is_err());
        let map = Velu::new(curve, kernel.clone(), 11, 3).unwrap();
        let polynomial = base_polynomial::BasePolynomial::from_velu(&map).unwrap();
        let certificate = polynomial.rational_certificate();
        assert_eq!(certificate["identity_zero"], true);
        assert_eq!(certificate["mutated_y_numerator_rejected"], true);
        assert_eq!(map.reps.len(), 1);
        assert!(map.traced(&kernel).is_err());
        assert!(polynomial.evaluate(&kernel).is_err());
        for p in &points {
            let direct = map.direct(p);
            assert_eq!(direct, map.paired(p));
            assert_eq!(direct, map.traced(p).unwrap());
            let before = f.counts();
            assert_eq!(direct, polynomial.evaluate(p).unwrap());
            assert_eq!(
                before,
                f.counts(),
                "base evaluation used extension arithmetic"
            );
            assert!(map.target().on(&direct));
            assert!(map.verify_image(p, &direct));
            if let Some((x, y)) = &direct {
                let bad = Some((f.add(x, &f.one()), y.clone()));
                assert!(!map.verify_image(p, &bad));
            }
            for q in &points {
                assert_eq!(
                    map.traced(&map.curve.add(p, q)).unwrap(),
                    map.target()
                        .add(&map.traced(p).unwrap(), &map.traced(q).unwrap())
                );
            }
        }
        assert_eq!(map.direct(&kernel), None);
        assert_eq!(map.paired(&kernel), None);
        let invalid = (0..7)
            .flat_map(|x| (0..7).map(move |y| (x, y)))
            .map(|(x, y)| Some((f.constant(x), f.constant(y))))
            .find(|p| !map.curve.on(p))
            .unwrap();
        assert!(map.traced(&invalid).is_err());
        assert!(polynomial.evaluate(&invalid).is_err());
        let mut noncanonical = points.iter().find(|p| p.is_some()).unwrap().clone();
        noncanonical.as_mut().unwrap().0[0] += &f.p;
        assert!(polynomial.evaluate(&noncanonical).is_err());
        assert!(!map.verify_image(&invalid, &None));
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| map.direct(&invalid)))
                .is_err()
        );
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| map.paired(&invalid)))
                .is_err()
        );
    }
    #[test]
    fn field_frobenius_inverse_and_jacobian_agree() {
        let f = field();
        let curve = Curve {
            f: &f,
            a: f.constant(2),
            b: f.constant(3),
        };
        for i in 0..7 {
            let x = f.add(&f.z(), &f.constant(i));
            assert_eq!(f.frob(&x), f.pow(&x, &f.p));
            let mut orbit = x.clone();
            for _ in 0..5 {
                orbit = f.frob(&orbit);
            }
            assert_eq!(orbit, x);
            assert_eq!(f.mul(&x, &f.inv(&x)), f.one());
        }
        for x in 0..7 {
            for y in 0..7 {
                let p = Some((f.constant(x), f.constant(y)));
                if !curve.on(&p) {
                    continue;
                }
                let mut repeated = None;
                for n in 0..16u32 {
                    assert_eq!(curve.mul(&p, &n.into()), repeated);
                    repeated = curve.add(&repeated, &p);
                }
            }
        }
    }
    #[test]
    fn paired_formula_matches_original_velu_on_toy_kernel() {
        let f = field();
        // E/F7: y²=x³+3 has order 13. Use its whole rational group as
        // kernel to test normalized formulas, independently of trace orbits.
        let curve = Curve {
            f: &f,
            a: f.constant(0),
            b: f.constant(3),
        };
        let k = Some((f.constant(1), f.constant(2)));
        assert!(curve.on(&k));
        assert!(curve.mul(&k, &13u32.into()).is_none());
        let mut kernel = Vec::new();
        let mut q = k.clone();
        for _ in 1..13 {
            kernel.push(q.clone());
            q = curve.add(&q, &k);
        }
        let terms = kernel
            .iter()
            .take(6)
            .map(|q| {
                let u = q.as_ref().unwrap().0.clone();
                Term {
                    t: f.scale(&f.sq(&u), 6),
                    v: f.scale(&curve.rhs(&u), 4),
                    u,
                }
            })
            .collect::<Vec<_>>();
        let mut st = Field::zero();
        let mut sw = Field::zero();
        for t in &terms {
            st = f.add(&st, &t.t);
            sw = f.add(&sw, &f.add(&t.v, &f.mul(&t.u, &t.t)));
        }
        let map = Velu {
            target_a: f.sub(&curve.a, &f.scale(&st, 5)),
            target_b: f.sub(&curve.b, &f.scale(&sw, 7)),
            curve,
            kernel,
            terms,
            reps: vec![],
            setup_counts: [Counts::default(); 3],
        };
        let polynomial = base_polynomial::BasePolynomial::from_velu(&map).unwrap();
        let certificate = polynomial.rational_certificate();
        assert_eq!(certificate["identity_zero"], true);
        assert_eq!(certificate["mutated_y_numerator_rejected"], true);
        let mut tested = 0;
        for i in 0..7 {
            let x = f.add(&f.z(), &f.constant(i));
            let rhs = map.curve.rhs(&x);
            let y = f.pow(&rhs, &((&f.q + 1u32) / 4u32));
            if f.sq(&y) != rhs {
                continue;
            }
            let p = Some((x, y));
            let reference = map.direct(&p);
            assert_eq!(reference, map.paired(&p));
            assert!(map.target().on(&reference));
            tested += 1;
            assert!(map.traced(&p).is_err());
        }
        assert!(tested > 0);
        for p in &map.kernel {
            assert_eq!(map.direct(p), None);
            assert_eq!(map.paired(p), None);
            assert_eq!(polynomial.evaluate(p).unwrap(), None);
        }
    }
}
