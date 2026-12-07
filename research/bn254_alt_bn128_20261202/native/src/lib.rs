//! Exact arithmetic for checking the BN254 (alt_bn128) parameters stated in
//! "BN254 For The Rest Of Us" (https://hackmd.io/@jpw/bn254).
//!
//! Plain `BigUint` arithmetic, written for clarity: no constant-time or speed
//! goals. Fields: F_p; F_p^2 = F_p[u]/(u^2 + 1); F_p^12 = F_p[w]/(w^12 - 18 w^6
//! + 82) with u = w^6 - 9 and v = w^2, which is the tower F_p^2[v]/(v^3 - (9+u)),
//! F_p^6[w]/(w^2 - v) flattened.

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};
use sha2::{Digest, Sha256};

pub fn dec(s: &str) -> BigUint {
    s.parse().expect("decimal literal")
}

pub fn hex(s: &str) -> BigUint {
    BigUint::parse_bytes(s.trim_start_matches("0x").as_bytes(), 16).expect("hex literal")
}

pub fn u(n: u64) -> BigUint {
    BigUint::from(n)
}

/// BN polynomials at x: p(x), r(x), t(x).
pub struct Bn {
    pub x: BigUint,
    pub p: BigUint,
    pub r: BigUint,
    pub t: BigUint,
}

impl Bn {
    pub fn from_x(x: &BigUint) -> Bn {
        let x2 = x * x;
        let x3 = &x2 * x;
        let x4 = &x3 * x;
        let p = &x4 * 36u32 + &x3 * 36u32 + &x2 * 24u32 + x * 6u32 + 1u32;
        let r = &x4 * 36u32 + &x3 * 36u32 + &x2 * 18u32 + x * 6u32 + 1u32;
        let t = &x2 * 6u32 + 1u32;
        Bn { x: x.clone(), p, r, t }
    }
}

/// Scalar in [1, n-1] derived from SHA-256 of a seed and a label.
pub fn derive_scalar(seed: u64, label: &str, n: &BigUint) -> BigUint {
    let digest = Sha256::digest(format!("bn254-alt-bn128-check/v1|{seed}|{label}").as_bytes());
    BigUint::from_bytes_be(&digest) % (n - 1u32) + 1u32
}

// ------------------------------------------------------------------ F_p, F_p^2

pub type E2 = (BigUint, BigUint);

#[derive(Clone)]
pub struct Fp {
    pub p: BigUint,
}

impl Fp {
    pub fn new(p: &BigUint) -> Fp {
        Fp { p: p.clone() }
    }
    pub fn red(&self, a: &BigUint) -> BigUint {
        a % &self.p
    }
    pub fn add(&self, a: &BigUint, b: &BigUint) -> BigUint {
        (a + b) % &self.p
    }
    pub fn sub(&self, a: &BigUint, b: &BigUint) -> BigUint {
        (a % &self.p + &self.p - b % &self.p) % &self.p
    }
    pub fn neg(&self, a: &BigUint) -> BigUint {
        (&self.p - a % &self.p) % &self.p
    }
    pub fn mul(&self, a: &BigUint, b: &BigUint) -> BigUint {
        (a * b) % &self.p
    }
    pub fn inv(&self, a: &BigUint) -> BigUint {
        a.modinv(&self.p).expect("inverse of a nonzero element")
    }
    pub fn pow(&self, a: &BigUint, e: &BigUint) -> BigUint {
        a.modpow(e, &self.p)
    }
    pub fn is_square(&self, a: &BigUint) -> bool {
        let a = self.red(a);
        a.is_zero() || self.pow(&a, &((&self.p - 1u32) >> 1)).is_one()
    }
    /// Square root for p = 3 mod 4.
    pub fn sqrt(&self, a: &BigUint) -> Option<BigUint> {
        assert_eq!((&self.p % 4u32).to_u32(), Some(3));
        let s = self.pow(a, &((&self.p + 1u32) >> 2));
        (self.mul(&s, &s) == self.red(a)).then_some(s)
    }

    pub fn e2(&self, a: u64, b: u64) -> E2 {
        (self.red(&u(a)), self.red(&u(b)))
    }
    pub fn add2(&self, a: &E2, b: &E2) -> E2 {
        (self.add(&a.0, &b.0), self.add(&a.1, &b.1))
    }
    pub fn sub2(&self, a: &E2, b: &E2) -> E2 {
        (self.sub(&a.0, &b.0), self.sub(&a.1, &b.1))
    }
    pub fn neg2(&self, a: &E2) -> E2 {
        (self.neg(&a.0), self.neg(&a.1))
    }
    /// (a0 + a1 u)(b0 + b1 u) with u^2 = -1.
    pub fn mul2(&self, a: &E2, b: &E2) -> E2 {
        let re = self.sub(&self.mul(&a.0, &b.0), &self.mul(&a.1, &b.1));
        let im = self.add(&self.mul(&a.0, &b.1), &self.mul(&a.1, &b.0));
        (re, im)
    }
    pub fn scal2(&self, a: &E2, k: &BigUint) -> E2 {
        (self.mul(&a.0, k), self.mul(&a.1, k))
    }
    /// a^p, since u^p = -u for p = 3 mod 4.
    pub fn conj2(&self, a: &E2) -> E2 {
        (a.0.clone(), self.neg(&a.1))
    }
    pub fn inv2(&self, a: &E2) -> E2 {
        let n = self.inv(&self.add(&self.mul(&a.0, &a.0), &self.mul(&a.1, &a.1)));
        (self.mul(&a.0, &n), self.neg(&self.mul(&a.1, &n)))
    }
    pub fn pow2(&self, a: &E2, e: &BigUint) -> E2 {
        let mut acc = self.e2(1, 0);
        for i in (0..e.bits()).rev() {
            acc = self.mul2(&acc, &acc);
            if e.bit(i) {
                acc = self.mul2(&acc, a);
            }
        }
        acc
    }
    /// Square root in F_p^2 through the norm (complex method), or None.
    pub fn sqrt2(&self, a: &E2) -> Option<E2> {
        let p2 = &self.p * &self.p;
        if self.pow2(a, &((&p2 - 1u32) >> 1)) != self.e2(1, 0) {
            return None;
        }
        let nrm = self.add(&self.mul(&a.0, &a.0), &self.mul(&a.1, &a.1));
        let s = self.sqrt(&nrm)?;
        let half = self.inv(&u(2));
        for sg in [s.clone(), self.neg(&s)] {
            let tt = self.mul(&self.add(&a.0, &sg), &half);
            let Some(x) = self.sqrt(&tt) else { continue };
            let cand = if x.is_zero() {
                (BigUint::zero(), self.sqrt(&self.neg(&a.0))?)
            } else {
                (x.clone(), self.mul(&a.1, &self.inv(&self.mul(&u(2), &x))))
            };
            if self.mul2(&cand, &cand) == (self.red(&a.0), self.red(&a.1)) {
                return Some(cand);
            }
        }
        None
    }
}

// ------------------------------------------------------------------ curves

pub trait Field {
    type El: Clone + PartialEq + std::fmt::Debug;
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn inv(&self, a: &Self::El) -> Self::El;
    fn small(&self, k: u64) -> Self::El;
}

pub struct F1<'a>(pub &'a Fp);
pub struct F2<'a>(pub &'a Fp);

impl Field for F1<'_> {
    type El = BigUint;
    fn add(&self, a: &BigUint, b: &BigUint) -> BigUint {
        self.0.add(a, b)
    }
    fn sub(&self, a: &BigUint, b: &BigUint) -> BigUint {
        self.0.sub(a, b)
    }
    fn mul(&self, a: &BigUint, b: &BigUint) -> BigUint {
        self.0.mul(a, b)
    }
    fn inv(&self, a: &BigUint) -> BigUint {
        self.0.inv(a)
    }
    fn small(&self, k: u64) -> BigUint {
        self.0.red(&u(k))
    }
}

impl Field for F2<'_> {
    type El = E2;
    fn add(&self, a: &E2, b: &E2) -> E2 {
        self.0.add2(a, b)
    }
    fn sub(&self, a: &E2, b: &E2) -> E2 {
        self.0.sub2(a, b)
    }
    fn mul(&self, a: &E2, b: &E2) -> E2 {
        self.0.mul2(a, b)
    }
    fn inv(&self, a: &E2) -> E2 {
        self.0.inv2(a)
    }
    fn small(&self, k: u64) -> E2 {
        self.0.e2(k, 0)
    }
}

pub type Pt<T> = Option<(T, T)>;

/// Affine y^2 = x^3 + b.
pub struct Curve<F: Field> {
    pub f: F,
    pub b: F::El,
}

impl<F: Field> Curve<F> {
    pub fn on_curve(&self, pt: &Pt<F::El>) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let f = &self.f;
                f.mul(y, y) == f.add(&f.mul(&f.mul(x, x), x), &self.b)
            }
        }
    }
    pub fn neg(&self, pt: &Pt<F::El>) -> Pt<F::El> {
        pt.as_ref()
            .map(|(x, y)| (x.clone(), self.f.sub(&self.f.small(0), y)))
    }
    pub fn add(&self, p1: &Pt<F::El>, p2: &Pt<F::El>) -> Pt<F::El> {
        let f = &self.f;
        let (Some((x1, y1)), Some((x2, y2))) = (p1, p2) else {
            return if p1.is_none() { p2.clone() } else { p1.clone() };
        };
        let lam = if x1 == x2 {
            if f.add(y1, y2) == f.small(0) {
                return None;
            }
            f.mul(
                &f.mul(&f.small(3), &f.mul(x1, x1)),
                &f.inv(&f.mul(&f.small(2), y1)),
            )
        } else {
            f.mul(&f.sub(y2, y1), &f.inv(&f.sub(x2, x1)))
        };
        let x3 = f.sub(&f.sub(&f.mul(&lam, &lam), x1), x2);
        let y3 = f.sub(&f.mul(&lam, &f.sub(x1, &x3)), y1);
        Some((x3, y3))
    }
    pub fn mul(&self, k: &BigUint, pt: &Pt<F::El>) -> Pt<F::El> {
        let mut acc: Pt<F::El> = None;
        for i in (0..k.bits()).rev() {
            acc = self.add(&acc, &acc);
            if k.bit(i) {
                acc = self.add(&acc, pt);
            }
        }
        acc
    }
}

// ------------------------------------------------------------------ F_p^12

pub type E12 = Vec<BigUint>;

impl Fp {
    pub fn f12_one(&self) -> E12 {
        let mut v = vec![BigUint::zero(); 12];
        v[0] = BigUint::one();
        v
    }
    pub fn f12_mul(&self, a: &[BigUint], b: &[BigUint]) -> E12 {
        let mut t = vec![BigUint::zero(); 23];
        for (i, ai) in a.iter().enumerate() {
            if ai.is_zero() {
                continue;
            }
            for (j, bj) in b.iter().enumerate() {
                if !bj.is_zero() {
                    t[i + j] += ai * bj;
                }
            }
        }
        let m82 = &self.p - 82u32; // w^12 = 18 w^6 - 82
        for k in (12..23).rev() {
            let c = &t[k] % &self.p;
            if c.is_zero() {
                continue;
            }
            t[k - 6] += &c * 18u32;
            t[k - 12] += &c * &m82;
        }
        t.truncate(12);
        t.into_iter().map(|c| c % &self.p).collect()
    }
    pub fn f12_pow(&self, a: &[BigUint], e: &BigUint) -> E12 {
        let mut acc = self.f12_one();
        for i in (0..e.bits()).rev() {
            acc = self.f12_mul(&acc, &acc);
            if e.bit(i) {
                acc = self.f12_mul(&acc, a);
            }
        }
        acc
    }
    pub fn f12_w(&self, k: u64) -> E12 {
        let mut w = vec![BigUint::zero(); 12];
        w[1] = BigUint::one();
        self.f12_pow(&w, &u(k))
    }
    /// a + b u with u = w^6 - 9.
    pub fn f12_from_fp2(&self, a: &E2) -> E12 {
        let mut v = vec![BigUint::zero(); 12];
        v[0] = self.sub(&a.0, &self.mul(&u(9), &a.1));
        v[6] = self.red(&a.1);
        v
    }

    /// Rabin's test for f = w^12 - 18 w^6 + 82: returns (w^(p^12) == w,
    /// deg gcd(f, w^(p^6) - w), deg gcd(f, w^(p^4) - w)); irreducible iff
    /// (true, 0, 0).
    pub fn rabin_f12(&self) -> (bool, usize, usize) {
        let mut w = vec![BigUint::zero(); 12];
        w[1] = BigUint::one();
        let mut frob = vec![w.clone()];
        for _ in 0..12 {
            let next = self.f12_pow(frob.last().unwrap(), &self.p);
            frob.push(next);
        }
        let gcd_deg = |g: &E12| -> usize {
            let trim = |mut x: Vec<BigUint>| {
                while x.last().is_some_and(|c| c.is_zero()) {
                    x.pop();
                }
                x
            };
            let mut f = vec![BigUint::zero(); 13];
            f[0] = u(82);
            f[6] = &self.p - 18u32;
            f[12] = BigUint::one();
            let mut a = trim(f);
            let mut b = trim(g.iter().map(|c| self.red(c)).collect());
            while !b.is_empty() {
                let inv = self.inv(b.last().unwrap());
                while a.len() >= b.len() && !a.is_empty() {
                    let c = self.mul(a.last().unwrap(), &inv);
                    let shift = a.len() - b.len();
                    for (i, bi) in b.iter().enumerate() {
                        a[shift + i] = self.sub(&a[shift + i], &self.mul(&c, bi));
                    }
                    a = trim(a);
                }
                std::mem::swap(&mut a, &mut b);
            }
            a.len() - 1
        };
        let diff = |k: usize| -> E12 {
            frob[k].iter().zip(&w).map(|(x, y)| self.sub(x, y)).collect()
        };
        (frob[12] == w, gcd_deg(&diff(6)), gcd_deg(&diff(4)))
    }
}

// ------------------------------------------------------------------ G2, pairing

/// Everything for E': y^2 = x^3 + 3/xi over F_p^2, xi = 9 + u, and the
/// optimal ate pairing of the page.
pub struct Pairing<'a> {
    pub fp: &'a Fp,
    pub bn: &'a Bn,
    pub xi: E2,
    pub b2: E2,
    pub gx: E2,
    pub gy: E2,
    w1: E12,
    w3: E12,
}

impl<'a> Pairing<'a> {
    pub fn new(fp: &'a Fp, bn: &'a Bn) -> Pairing<'a> {
        let xi = fp.e2(9, 1);
        let b2 = fp.mul2(&fp.e2(3, 0), &fp.inv2(&xi));
        let gx = fp.pow2(&xi, &((&fp.p - 1u32) / 3u32));
        let gy = fp.pow2(&xi, &((&fp.p - 1u32) / 2u32));
        let (w1, w3) = (fp.f12_w(1), fp.f12_w(3));
        Pairing { fp, bn, xi, b2, gx, gy, w1, w3 }
    }
    pub fn e2(&self) -> Curve<F2<'a>> {
        Curve { f: F2(self.fp), b: self.b2.clone() }
    }
    /// psi = Psi^-1 o phi_p o Psi (D-type): (xi^((p-1)/3) x^p, xi^((p-1)/2) y^p).
    pub fn psi(&self, pt: &Pt<E2>) -> Pt<E2> {
        pt.as_ref().map(|(x, y)| {
            (
                self.fp.mul2(&self.gx, &self.fp.conj2(x)),
                self.fp.mul2(&self.gy, &self.fp.conj2(y)),
            )
        })
    }
    /// Line through Psi(T) and Psi(S) (tangent if T == S) at P in E(F_p):
    /// slope on E is w * lam' (lam' the slope on E'), so the value is
    /// y_P - w lam' x_P + w^3 (lam' x_T - y_T).
    fn line(&self, tq: &(E2, E2), sq: &(E2, E2), pp: &(BigUint, BigUint)) -> E12 {
        let fp = self.fp;
        let ((x1, y1), (x2, y2)) = (tq, sq);
        let lam = if x1 == x2 && y1 == y2 {
            fp.mul2(
                &fp.scal2(&fp.mul2(x1, x1), &u(3)),
                &fp.inv2(&fp.scal2(y1, &u(2))),
            )
        } else {
            fp.mul2(&fp.sub2(y2, y1), &fp.inv2(&fp.sub2(x2, x1)))
        };
        let (xp, yp) = pp;
        let b = fp.f12_mul(&self.w1, &fp.f12_from_fp2(&fp.scal2(&lam, xp)));
        let c = fp.f12_mul(&self.w3, &fp.f12_from_fp2(&fp.sub2(&fp.mul2(&lam, x1), y1)));
        (0..12)
            .map(|i| {
                let a = if i == 0 { fp.red(yp) } else { BigUint::zero() };
                fp.add(&fp.sub(&a, &b[i]), &c[i])
            })
            .collect()
    }
    /// Miller value f_{6x+2,Q}(P) l_{[6x+2]Q, pi(Q)}(P) l_{[6x+2]Q+pi(Q), -pi^2(Q)}(P);
    /// vertical lines omitted (they lie in F_p^6 and die in the final power).
    pub fn miller(&self, pp: &(BigUint, BigUint), qq: &(E2, E2)) -> E12 {
        let fp = self.fp;
        let e2 = self.e2();
        let loop_count = &self.bn.x * 6u32 + 2u32;
        let mut f = fp.f12_one();
        let mut t = qq.clone();
        for i in (0..loop_count.bits() - 1).rev() {
            f = fp.f12_mul(&fp.f12_mul(&f, &f), &self.line(&t, &t, pp));
            t = e2.add(&Some(t.clone()), &Some(t.clone())).unwrap();
            if loop_count.bit(i) {
                f = fp.f12_mul(&f, &self.line(&t, qq, pp));
                t = e2.add(&Some(t), &Some(qq.clone())).unwrap();
            }
        }
        let q1 = self.psi(&Some(qq.clone())).unwrap();
        let q2n = e2.neg(&self.psi(&self.psi(&Some(qq.clone())))).unwrap();
        f = fp.f12_mul(&f, &self.line(&t, &q1, pp));
        t = e2.add(&Some(t), &Some(q1)).unwrap();
        fp.f12_mul(&f, &self.line(&t, &q2n, pp))
    }
    /// The page's optimal ate pairing, final exponent (p^12 - 1)/r.
    pub fn ate(&self, pp: &(BigUint, BigUint), qq: &(E2, E2)) -> E12 {
        let p12 = self.fp.p.pow(12);
        let fe = (p12 - 1u32) / &self.bn.r;
        self.fp.f12_pow(&self.miller(pp, qq), &fe)
    }
}

// ------------------------------------------------------------------ primality

/// Deterministic Miller-Rabin bound: bases 2..41 decide n < 3.317e24
/// (Sorenson and Webster, Math. Comp. 2017).
pub const DET_MR_BOUND: &str = "3317044064679887385961981";
const SMALL: [u64; 13] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41];

pub fn mr_strong(n: &BigUint, a: &BigUint) -> bool {
    let n1 = n - 1u32;
    let s = n1.trailing_zeros().unwrap_or(0);
    let d = &n1 >> s;
    let mut x = a.modpow(&d, n);
    if x.is_one() || x == n1 {
        return true;
    }
    for _ in 1..s {
        x = &x * &x % n;
        if x == n1 {
            return true;
        }
    }
    false
}

/// Proved primality for n below DET_MR_BOUND.
pub fn is_prime_det(n: &BigUint) -> bool {
    assert!(*n < dec(DET_MR_BOUND), "outside the deterministic range");
    if *n < u(2) {
        return false;
    }
    for q in SMALL {
        if (n % q).is_zero() {
            return *n == u(q);
        }
    }
    SMALL.iter().all(|&a| mr_strong(n, &u(a)))
}

fn jacobi(a: &BigUint, n: &BigUint) -> i32 {
    let (mut a, mut n) = (a % n, n.clone());
    let mut res = 1;
    while !a.is_zero() {
        while a.is_even() {
            a >>= 1;
            let m = (&n % 8u32).to_u32().unwrap();
            if m == 3 || m == 5 {
                res = -res;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (&a % 4u32).to_u32() == Some(3) && (&n % 4u32).to_u32() == Some(3) {
            res = -res;
        }
        a %= &n;
    }
    if n.is_one() {
        res
    } else {
        0
    }
}

fn signed_mod(v: i64, n: &BigUint) -> BigUint {
    if v >= 0 {
        u(v as u64) % n
    } else {
        (n - (u(v.unsigned_abs()) % n)) % n
    }
}

/// Strong Lucas probable-prime test, Selfridge parameters (P = 1).
pub fn strong_lucas(n: &BigUint) -> bool {
    let mut d: i64 = 5;
    loop {
        let j = jacobi(&signed_mod(d, n), n);
        if j == -1 {
            break;
        }
        if j == 0 && u(d.unsigned_abs()) != *n {
            return false;
        }
        d = if d > 0 { -d - 2 } else { -d + 2 };
    }
    let q = signed_mod((1 - d) / 4, n);
    let dm = signed_mod(d, n);
    let k = n + 1u32;
    let s = k.trailing_zeros().unwrap_or(0);
    let k = &k >> s;
    let inv2 = u(2).modinv(n).unwrap();
    let (mut uu, mut vv, mut qk) = (BigUint::one(), BigUint::one(), q.clone());
    for i in (0..k.bits() - 1).rev() {
        uu = &uu * &vv % n;
        vv = (&vv * &vv + n * 2u32 - &qk * 2u32 % n) % n;
        qk = &qk * &qk % n;
        if k.bit(i) {
            let nu = (&uu + &vv) * &inv2 % n;
            let nv = (&dm * &uu + &vv) * &inv2 % n;
            uu = nu;
            vv = nv;
            qk = &qk * &q % n;
        }
    }
    if uu.is_zero() || vv.is_zero() {
        return true;
    }
    for _ in 1..s {
        vv = (&vv * &vv + n * 2u32 - &qk * 2u32 % n) % n;
        qk = &qk * &qk % n;
        if vv.is_zero() {
            return true;
        }
    }
    false
}

/// Baillie-PSW probable-prime test.
pub fn bpsw(n: &BigUint) -> bool {
    if *n < u(2) {
        return false;
    }
    for q in SMALL {
        if (n % q).is_zero() {
            return *n == u(q);
        }
    }
    let s = n.sqrt();
    if &s * &s == *n {
        return false;
    }
    mr_strong(n, &u(2)) && strong_lucas(n)
}

/// Pollard rho, Brent's variant, deterministic start (y0 = 2, constant c).
pub fn pollard_brent(n: &BigUint, c: u64, max_iter: u64) -> Option<BigUint> {
    if n.is_even() {
        return Some(u(2));
    }
    let c = u(c);
    let f = |v: &BigUint| (v * v + &c) % n;
    let absdiff = |a: &BigUint, b: &BigUint| if a > b { a - b } else { b - a };
    let (mut y, mut r, mut q, mut g) = (u(2), 1u64, BigUint::one(), BigUint::one());
    let (mut x, mut ys) = (y.clone(), y.clone());
    let m = 128u64;
    let mut it = 0u64;
    while g.is_one() && it < max_iter {
        x = y.clone();
        for _ in 0..r {
            y = f(&y);
        }
        let mut k = 0;
        while k < r && g.is_one() {
            ys = y.clone();
            for _ in 0..m.min(r - k) {
                y = f(&y);
                q = q * absdiff(&x, &y) % n;
            }
            g = q.gcd(n);
            k += m;
        }
        it += r;
        r *= 2;
    }
    if g == *n {
        g = BigUint::one();
        while g.is_one() {
            ys = f(&ys);
            g = absdiff(&x, &ys).gcd(n);
        }
    }
    (g > BigUint::one() && g < *n).then_some(g)
}

/// Proved prime factors (below DET_MR_BOUND) of m by trial division and
/// rho, with exponents; returns them and the unfactored cofactor.
pub fn partial_factor(m: &BigUint) -> (Vec<(BigUint, u32)>, BigUint) {
    let mut m = m.clone();
    let mut found: Vec<(BigUint, u32)> = vec![];
    for q in 2u64..(1 << 16) {
        if (&m % q).is_zero() && is_prime_det(&u(q)) {
            let mut e = 0;
            while (&m % q).is_zero() {
                m /= q;
                e += 1;
            }
            found.push((u(q), e));
        }
    }
    let bound = dec(DET_MR_BOUND);
    let (mut stack, mut rest) = (vec![m], BigUint::one());
    while let Some(n) = stack.pop() {
        if n.is_one() {
            continue;
        }
        if n < bound && is_prime_det(&n) {
            match found.iter_mut().find(|(q, _)| *q == n) {
                Some(entry) => entry.1 += 1,
                None => found.push((n, 1)),
            }
            continue;
        }
        if bpsw(&n) {
            rest *= n;
            continue;
        }
        let split = (1..=6).find_map(|c| pollard_brent(&n, c, 1 << 21));
        match split {
            Some(g) => {
                let other = &n / &g;
                stack.push(g);
                stack.push(other);
            }
            None => rest *= n,
        }
    }
    found.sort();
    (found, rest)
}

/// Primality proof of n from a partial factorisation of n - 1:
/// Pocklington if F^2 > n, Brillhart-Lehmer-Selfridge (1975, Thm 5) if F^3 >= n.
pub fn primality_certificate(n: &BigUint) -> serde_json::Value {
    use serde_json::json;
    let n1 = n - 1u32;
    let (found, rest) = partial_factor(&n1);
    if !u(2).modpow(&n1, n).is_one() {
        return json!({"method": "none", "reason": "Fermat base 2 fails: composite", "proved_prime": false});
    }
    let mut f = BigUint::one();
    let mut witnesses = serde_json::Map::new();
    let mut factors = serde_json::Map::new();
    for (q, e) in &found {
        f *= q.pow(*e);
        factors.insert(q.to_string(), json!(e));
        let w = (2u64..200).find(|&a| {
            let a = u(a);
            a.modpow(&n1, n).is_one() && (a.modpow(&(&n1 / q), n) + n - 1u32).gcd(n).is_one()
        });
        match w {
            Some(a) => {
                witnesses.insert(q.to_string(), json!(a));
            }
            None => {
                return json!({"method": "none", "reason": format!("no witness for q = {q}"), "proved_prime": false})
            }
        }
    }
    let mut cert = json!({
        "N_minus_1_factors": factors, "unfactored_cofactor": rest.to_string(),
        "F_bits": f.bits(), "N_bits": n.bits(), "witnesses": witnesses,
        "factor_primality": "each listed factor proved by deterministic Miller-Rabin (bases 2..41, n < 3.317e24)",
    });
    if &f * &f > *n {
        cert["method"] = json!("Pocklington (F > sqrt(N))");
        cert["proved_prime"] = json!(true);
    } else if f.pow(3) >= *n {
        let f2 = &f * &f;
        let (c2, rem) = n1.div_rem(&f2);
        let c1 = &rem / &f;
        assert!(*n == &c2 * &f2 + &c1 * &f + 1u32 && c1 < f && c2 < f);
        let disc_sq = {
            let lhs = &c1 * &c1;
            let rhs = &c2 * 4u32;
            lhs >= rhs && {
                let d = lhs - rhs;
                let s = d.sqrt();
                &s * &s == d
            }
        };
        cert["method"] = json!("Brillhart-Lehmer-Selfridge 1975 Thm 5 (F >= N^(1/3))");
        cert["bls_c1"] = json!(c1.to_string());
        cert["bls_c2"] = json!(c2.to_string());
        cert["bls_discriminant_is_square"] = json!(disc_sq);
        cert["proved_prime"] = json!(!disc_sq);
    } else {
        cert["method"] = json!("none (F < N^(1/3))");
        cert["proved_prime"] = json!(false);
    }
    cert
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primality_helpers_on_known_values() {
        assert!(is_prime_det(&u(1_000_000_007)));
        assert!(!is_prime_det(&u(1_000_000_007 * 3)));
        // 2^127 - 1 is prime; a Carmichael number is not.
        let m127 = (BigUint::one() << 127) - 1u32;
        assert!(bpsw(&m127));
        assert!(!bpsw(&u(561)));
        assert!(!bpsw(&(&m127 * &m127)));
        let c = primality_certificate(&m127);
        assert_eq!(c["proved_prime"], serde_json::json!(true), "{c}");
    }

    #[test]
    fn fp2_sqrt_roundtrip() {
        let fp = Fp::new(&u(10007)); // 10007 = 3 mod 4
        for a in 1..40u64 {
            let v = fp.e2(a, a * 7 + 1);
            let sq = fp.mul2(&v, &v);
            let r = fp.sqrt2(&sq).expect("square has a root");
            assert_eq!(fp.mul2(&r, &r), sq);
        }
    }
}
