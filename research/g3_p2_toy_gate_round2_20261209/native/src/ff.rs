//! Finite fields for the genus-3 P2 round-2 toy gate: `F_p` (p < 2^32) and the
//! extensions `F_{p^k}`, k <= 3. Extension elements are fixed-capacity
//! little-endian coefficient vectors ([`El3`], no heap per operation — the
//! counting chain does ~10^8 field multiplications at k = 3). Deterministic
//! modulus search (first root-free monic polynomial in lexicographic order),
//! so replays are byte-stable.
//!
//! Native port of the counting chain in
//! `research/g3_affine_isogeny_points_20261202/src/verify_p47.py` (Python
//! stays only as frozen P1 evidence; the round-2 execution path is this Rust
//! module, per AGENTS.md "no Python").

/// Fixed-capacity extension-field element: little-endian coefficients
/// `[c0, c1, c2]`; entries beyond the field degree are zero.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default, Hash)]
pub struct El3(pub [u64; 3]);

impl El3 {
    pub const fn c0(&self) -> u64 {
        self.0[0]
    }
}

pub trait Field: Clone + PartialEq + std::fmt::Debug {
    type El: Clone + Copy + PartialEq + std::fmt::Debug;
    fn zero(&self) -> Self::El;
    fn one(&self) -> Self::El;
    /// Image of an integer (reduced mod p).
    fn from_u64(&self, n: u64) -> Self::El;
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El;
    fn neg(&self, a: &Self::El) -> Self::El;
    fn pow(&self, a: &Self::El, e: u64) -> Self::El;
    /// Multiplicative inverse (panics on zero).
    fn inv(&self, a: &Self::El) -> Self::El;
    fn is_zero(&self, a: &Self::El) -> bool;
    /// Field cardinality q = p^k.
    fn order(&self) -> u64;
    /// Every field element, in a fixed deterministic order (q small in this
    /// study: at most p^3 <= 97^3 < 10^6).
    fn elements(&self) -> Vec<Self::El>;
}

/// Legendre symbol helper for prime fields: 1 = nonzero square, -1 = nonsquare,
/// 0 = zero. Uses Euler's criterion.
#[allow(dead_code)] // used by later increments (census labels, theta signs)
pub fn legendre(pf: &PrimeField, a: &u64) -> i64 {
    if pf.is_zero(a) {
        return 0;
    }
    let v = pf.pow(a, (pf.p() - 1) / 2);
    if v == 1 {
        1
    } else {
        -1
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimeField {
    p: u64,
}

impl PrimeField {
    pub fn new(p: u64) -> Self {
        assert!(p >= 2 && p < 1u64 << 32, "p out of range");
        Self { p }
    }
    pub fn p(&self) -> u64 {
        self.p
    }
    fn red(&self, x: u128) -> u64 {
        (x % self.p as u128) as u64
    }
}

impl Field for PrimeField {
    type El = u64;
    fn zero(&self) -> Self::El {
        0
    }
    fn one(&self) -> Self::El {
        1
    }
    fn from_u64(&self, n: u64) -> Self::El {
        n % self.p
    }
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El {
        self.red(*a as u128 + *b as u128)
    }
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El {
        self.red(*a as u128 + self.p as u128 - *b as u128)
    }
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El {
        self.red(*a as u128 * *b as u128)
    }
    fn neg(&self, a: &Self::El) -> Self::El {
        self.sub(&0, a)
    }
    fn pow(&self, a: &Self::El, mut e: u64) -> Self::El {
        let mut r = 1u64;
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
    fn inv(&self, a: &Self::El) -> Self::El {
        assert!(!self.is_zero(a), "inverse of zero");
        self.pow(a, self.p - 2)
    }
    fn is_zero(&self, a: &Self::El) -> bool {
        *a == 0
    }
    fn order(&self) -> u64 {
        self.p
    }
    fn elements(&self) -> Vec<Self::El> {
        (0..self.p).collect()
    }
}

/// `F_{p^k}` (k <= 3): elements are [`El3`] coefficient vectors modulo the
/// stored monic irreducible polynomial (little-endian, length k+1, last 1).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExtField {
    base: PrimeField,
    deg: usize,
    modulus: [u64; 4], // little-endian; modulus[deg] = 1
}

impl ExtField {
    pub fn new(base: &PrimeField, deg: usize) -> Self {
        assert!(deg >= 1 && deg <= 3, "ext degree out of range");
        let modulus = if deg == 1 {
            [0, 1, 0, 0]
        } else {
            let m = find_irreducible(base, deg);
            [m[0], m[1], m[2], 1]
        };
        Self {
            base: base.clone(),
            deg,
            modulus,
        }
    }
    pub fn base(&self) -> &PrimeField {
        &self.base
    }
    pub fn deg(&self) -> usize {
        self.deg
    }
    pub fn modulus(&self) -> &[u64; 4] {
        &self.modulus
    }

    /// Schoolbook product of two extension elements, reduced mod the modulus.
    /// x^d for d >= deg reduces via x^deg = -(mod_0 + mod_1 x + ... ), so the
    /// contribution of t[d] lands at t[i + (d - deg)].
    fn mul_reduce(&self, a: &El3, b: &El3) -> El3 {
        let mut t = [0u64; 6];
        for i in 0..self.deg {
            if a.0[i] == 0 {
                continue;
            }
            for j in 0..self.deg {
                if b.0[j] == 0 {
                    continue;
                }
                t[i + j] = self.base.add(&t[i + j], &self.base.mul(&a.0[i], &b.0[j]));
            }
        }
        for d in (self.deg..2 * self.deg).rev() {
            let c = t[d];
            if c == 0 {
                continue;
            }
            t[d] = 0;
            let off = d - self.deg;
            for i in 0..self.deg {
                let m = self.modulus[i];
                if m != 0 {
                    t[i + off] = self.base.sub(&t[i + off], &self.base.mul(&c, &m));
                }
            }
        }
        El3([t[0], t[1], t[2]])
    }
}

impl Field for ExtField {
    type El = El3;
    fn zero(&self) -> Self::El {
        El3::default()
    }
    fn one(&self) -> Self::El {
        El3([1, 0, 0])
    }
    fn from_u64(&self, n: u64) -> Self::El {
        El3([n % self.base.p(), 0, 0])
    }
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El {
        let mut r = *a;
        for i in 0..self.deg {
            r.0[i] = self.base.add(&a.0[i], &b.0[i]);
        }
        r
    }
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El {
        let mut r = *a;
        for i in 0..self.deg {
            r.0[i] = self.base.sub(&a.0[i], &b.0[i]);
        }
        r
    }
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El {
        self.mul_reduce(a, b)
    }
    fn neg(&self, a: &Self::El) -> Self::El {
        let mut r = *a;
        for i in 0..self.deg {
            r.0[i] = self.base.neg(&a.0[i]);
        }
        r
    }
    fn pow(&self, a: &Self::El, mut e: u64) -> Self::El {
        let mut r = self.one();
        let mut b = *a;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(&r, &b);
            }
            b = self.mul(&b, &b);
            e >>= 1;
        }
        r
    }
    fn inv(&self, a: &Self::El) -> Self::El {
        assert!(!self.is_zero(a), "inverse of zero");
        // a^(q-2), q = p^deg (Fermat).
        self.pow(a, self.base.p().pow(self.deg as u32) - 2)
    }
    fn is_zero(&self, a: &Self::El) -> bool {
        (0..self.deg).all(|i| a.0[i] == 0)
    }
    fn order(&self) -> u64 {
        self.base.p().pow(self.deg as u32)
    }
    fn elements(&self) -> Vec<Self::El> {
        // Mixed-radix enumeration: idx[0] is the least significant digit and
        // carries propagate upward.
        let mut out = Vec::with_capacity(self.order() as usize);
        let mut idx = [0u64; 3];
        loop {
            out.push(El3(idx));
            let mut i = 0;
            loop {
                if i == self.deg {
                    return out;
                }
                idx[i] += 1;
                if idx[i] < self.base.p() {
                    break;
                }
                idx[i] = 0;
                i += 1;
            }
        }
    }
}

/// Uniform handle over `F_p`, `F_{p^2}`, `F_{p^3}` with one element
/// representation ([`El3`]), for the counting chain that must run generically
/// over k = 1..3.
#[derive(Clone, PartialEq, Debug)]
pub enum SmallExt {
    K1(PrimeField),
    K2(ExtField),
    K3(ExtField),
}

impl SmallExt {
    pub fn new(base: &PrimeField, k: usize) -> Self {
        match k {
            1 => SmallExt::K1(base.clone()),
            2 => SmallExt::K2(ExtField::new(base, 2)),
            3 => SmallExt::K3(ExtField::new(base, 3)),
            _ => panic!("k out of range 1..=3"),
        }
    }
    fn ext(&self) -> &ExtField {
        match self {
            SmallExt::K2(f) | SmallExt::K3(f) => f,
            _ => unreachable!(),
        }
    }
}

impl Field for SmallExt {
    type El = El3;
    fn zero(&self) -> Self::El {
        match self {
            SmallExt::K1(_) => El3::default(),
            SmallExt::K2(_) | SmallExt::K3(_) => self.ext().zero(),
        }
    }
    fn one(&self) -> Self::El {
        match self {
            SmallExt::K1(_) => El3([1, 0, 0]),
            SmallExt::K2(_) | SmallExt::K3(_) => self.ext().one(),
        }
    }
    fn from_u64(&self, n: u64) -> Self::El {
        El3([n % match self {
            SmallExt::K1(f) => f.p(),
            _ => self.ext().base().p(),
        }, 0, 0])
    }
    fn add(&self, a: &Self::El, b: &Self::El) -> Self::El {
        match self {
            SmallExt::K1(f) => El3([f.add(&a.0[0], &b.0[0]), 0, 0]),
            _ => self.ext().add(a, b),
        }
    }
    fn sub(&self, a: &Self::El, b: &Self::El) -> Self::El {
        match self {
            SmallExt::K1(f) => El3([f.sub(&a.0[0], &b.0[0]), 0, 0]),
            _ => self.ext().sub(a, b),
        }
    }
    fn mul(&self, a: &Self::El, b: &Self::El) -> Self::El {
        match self {
            SmallExt::K1(f) => El3([f.mul(&a.0[0], &b.0[0]), 0, 0]),
            _ => self.ext().mul(a, b),
        }
    }
    fn neg(&self, a: &Self::El) -> Self::El {
        match self {
            SmallExt::K1(f) => El3([f.neg(&a.0[0]), 0, 0]),
            _ => self.ext().neg(a),
        }
    }
    fn pow(&self, a: &Self::El, e: u64) -> Self::El {
        match self {
            SmallExt::K1(f) => El3([f.pow(&a.0[0], e), 0, 0]),
            _ => self.ext().pow(a, e),
        }
    }
    fn inv(&self, a: &Self::El) -> Self::El {
        match self {
            SmallExt::K1(f) => El3([f.inv(&a.0[0]), 0, 0]),
            _ => self.ext().inv(a),
        }
    }
    fn is_zero(&self, a: &Self::El) -> bool {
        match self {
            SmallExt::K1(f) => f.is_zero(&a.0[0]),
            _ => self.ext().is_zero(a),
        }
    }
    fn order(&self) -> u64 {
        match self {
            SmallExt::K1(f) => f.order(),
            _ => self.ext().order(),
        }
    }
    fn elements(&self) -> Vec<Self::El> {
        match self {
            SmallExt::K1(f) => f.elements().into_iter().map(|x| El3([x, 0, 0])).collect(),
            _ => self.ext().elements(),
        }
    }
}

/// First monic degree-`deg` polynomial over `F_p` with no root in `F_p`
/// (for deg 2, 3 that is exactly irreducibility). Deterministic search order:
/// constant coefficient 0, 1, 2, ... lexicographic. Returns little-endian
/// coefficients `[c_0, ..., c_{deg-1}, 1]`.
fn find_irreducible(base: &PrimeField, deg: usize) -> Vec<u64> {
    assert!(deg == 2 || deg == 3);
    let p = base.p();
    let total = p.pow((deg - 1) as u32);
    for n in 0..total {
        // Decode n into low coefficients (little-endian base p).
        let mut coeffs = vec![0u64; deg];
        let mut m = n;
        for c in coeffs.iter_mut() {
            *c = m % p;
            m /= p;
        }
        coeffs.push(1); // monic
        let has_root = base.elements().iter().any(|x| {
            let mut acc = 0u64;
            for &c in coeffs.iter().rev() {
                acc = base.add(&base.mul(&acc, x), &c);
            }
            base.is_zero(&acc)
        });
        if !has_root {
            return coeffs;
        }
    }
    unreachable!("irreducible polynomial of degree {deg} not found")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_field_axioms_p47() {
        let f = PrimeField::new(47);
        let els = f.elements();
        assert_eq!(els.len(), 47);
        for &a in &els {
            assert!(f.is_zero(&f.add(&a, &f.neg(&a))));
            assert_eq!(f.add(&a, &f.zero()), a);
            assert_eq!(f.mul(&a, &f.one()), a);
        }
        // Every nonzero element has an inverse and p-1-th power 1.
        for &a in &els {
            if f.is_zero(&a) {
                continue;
            }
            assert_eq!(f.mul(&a, &f.inv(&a)), 1);
            assert_eq!(f.pow(&a, 46), 1);
        }
    }

    #[test]
    fn ext_field_axioms_p47_k2_k3() {
        let pf = PrimeField::new(47);
        for deg in [2usize, 3usize] {
            let f = ExtField::new(&pf, deg);
            assert_eq!(f.order(), 47u64.pow(deg as u32));
            let els = f.elements();
            assert_eq!(els.len(), f.order() as usize);
            // Spot-check axioms on a sample (full sweep too slow for k=3).
            let step = if deg == 2 { 1 } else { 997 };
            for (i, a) in els.iter().enumerate().step_by(step) {
                assert!(f.is_zero(&f.sub(a, a)));
                assert_eq!(f.mul(a, &f.one()), *a);
                if !f.is_zero(a) {
                    assert_eq!(f.mul(a, &f.inv(a)), f.one(), "deg {deg}, i {i}");
                    assert_eq!(f.pow(a, f.order() - 1), f.one());
                }
                if i % 7 == 0 {
                    let b = els[(i * 13 + 5) % els.len()];
                    assert_eq!(f.mul(a, &b), f.mul(&b, a));
                }
            }
        }
    }

    #[test]
    fn ext_mul_is_reducible_consistent() {
        // z^3 (z the class of the variable) must equal the modulus's low
        // coefficients: z^deg = -(mod_0 + mod_1 z + ...) with the monic
        // convention z^deg = mod_low (sign folded into `sub`).
        let pf = PrimeField::new(47);
        let f = ExtField::new(&pf, 3);
        let mut z = El3::default();
        z.0[1] = 1;
        let mut z2 = f.mul(&z, &z);
        let z3 = f.mul(&z2, &z);
        // z^3 = modulus low part by definition of the quotient.
        let m = f.modulus();
        let expect = El3([m[0], m[1], m[2]]);
        // The convention: x^deg - modulus = 0 in the quotient, i.e.
        // z^3 = m[0] + m[1] z + m[2] z^2 ... but z^2 itself is the basis;
        // the modulus is z^3 - (m0 + m1 z + m2 z^2)? No: modulus is stored
        // little-endian as z^3 + m2 z^2 + m1 z + m0 (monic), so z^3 =
        // -(m0 + m1 z + m2 z^2).
        let neg_m = El3([
            pf.neg(&m[0]),
            pf.neg(&m[1]),
            pf.neg(&m[2]),
        ]);
        assert_eq!(z3, neg_m, "z^3 = {z3:?}, expected {neg_m:?}");
        let _ = z2;
    }

    #[test]
    fn ext_field_frobenius_fixed_points() {
        // In F_{p^k}, a in F_p iff a^p = a. Check the embedding: constants
        // are fixed by x -> x^p, and the modulus root is not.
        let pf = PrimeField::new(47);
        let f = ExtField::new(&pf, 2);
        for &a in &[0u64, 1, 5, 46] {
            let e = f.from_u64(a);
            assert_eq!(f.pow(&e, 47), e, "constant {a}");
        }
        // z^47 != z for the generator (z is not in F_47 since the modulus is
        // irreducible): find any non-constant element and check.
        let mut z = El3::default();
        z.0[1] = 1;
        assert_ne!(f.pow(&z, 47), z);
    }

    #[test]
    fn legendre_p47() {
        let f = PrimeField::new(47);
        assert_eq!(legendre(&f, &0), 0);
        // Squares exactly: b^2 for b = 1..23.
        let mut squares = std::collections::BTreeSet::new();
        for b in 1..47u64 {
            squares.insert(f.mul(&b, &b));
        }
        assert_eq!(squares.len(), 23);
        for a in 1..47u64 {
            let expect = if squares.contains(&a) { 1 } else { -1 };
            assert_eq!(legendre(&f, &a), expect, "a = {a}");
        }
    }
}
