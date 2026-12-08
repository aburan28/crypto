//! # Balanced PKM Merge Topologies, `RootSlopeQuad` Isomorphism, and Mixed Radix-4/2 Grading
//!
//! Public system builders, mixed-radix Kummer weight helpers, and zero-dimensional
//! $E(\mathbb{F}_p)$ witness extractors layered cleanly on top of
//! [`f4_fp_tower`](super::f4_fp_tower) and [`f4_fp_tower_radix`](super::f4_fp_tower_radix)
//! without altering the upstream `MAX_XTOWER = 36`, `MAX_XFREE = 4`, or 24-bit
//! `MAX_DEGREE` contracts.
//!
//! ## Algebraic Mechanisms
//!
//! 1. **Exact `RootSlopeQuad` $\mathbb{F}_p$-Algebra Isomorphism ($y_R \ne 0$)**:
//!    For any target point $R = (x_R, y_R) \in E(\mathbb{F}_p) \setminus E[2]$ on
//!    $E : y^2 = x^3 + ax + b$, translating the two root-merge wires by
//!    $\tilde{u}_L = u_L - x_R,\ \tilde{u}_R = u_R - x_R$ turns the line through
//!    $-R = (x_R, -y_R)$ of slope $\lambda$ into two coprime quadrics:
//!    ```text
//!        q_1 = \tilde{u}_L + \tilde{u}_R - \lambda^2 + 3 x_R = 0,
//!        q_2 = \tilde{u}_L \tilde{u}_R - 2 y_R \lambda - (3 x_R^2 + a) = 0.
//!    ```
//!    Eliminating $\lambda = (2 y_R)^{-1}(\tilde{u}_L \tilde{u}_R - (3 x_R^2 + a))$ from $q_2 = 0$
//!    satisfies $-4 y_R^2 q_1 \equiv S_3(\tilde{u}_L + x_R, \tilde{u}_R + x_R, x_R) \pmod p$
//!    identically as polynomials in $(\tilde{u}_L, \tilde{u}_R)$, inducing an exact
//!    $\mathbb{F}_p$-algebra isomorphism that preserves 100% of sign-bundled curve witnesses
//!    $\sum_{i=1}^m s_i P_i = R$ ($s_i \in \{\pm 1\}$) while replacing the degree-4
//!    leading monomial $u_L^2 u_R^2$ by two coprime degree-2 leading monomials
//!    ($\lambda^2$ and $\tilde{u}_L \tilde{u}_R$).
//!
//! 2. **Balanced PKM Merge Trees Within `MAX_XFREE = 4`**:
//!    - [`PkmTopology::Bal`]: balanced $S_3$ merge tree (`((LL)(LL))` at $m = 4$ with
//!      `2` free vars; $m - 2$ free vars for $m \in \{3, 4, 5, 6\}$).
//!    - [`PkmTopology::BalRootSlopeQuad`]: replaces the degree-4 root $S_3$ merge of
//!      `Bal` by $(q_1, q_2)$ (`2` free vars at $m = 3$, `3` free vars
//!      `[\tilde{u}_L, \tilde{u}_R, \lambda]` at $m = 4$, `4` free vars at $m = 5$,
//!      all fitting `MAX_XFREE = 4`).
//!    - [`PkmTopology::BalS4_3Plus3`] and [`PkmTopology::BalS4_3Plus3RootSlope`]:
//!      at $m = 6$, merges two 3-leaf $S_4$ cherries via either $S_3(w_L, w_R, x_R) = 0$
//!      (`2` free vars) or `RootSlopeQuad` (`3` free vars `[\tilde{w}_L, \tilde{w}_R, \lambda]`,
//!      fitting `MAX_XFREE = 4`).
//!
//! 3. **Mixed Radix-4/2 Kummer Tower Grading ([`mixed_radix4_2`])**:
//!    Supports both even $t$ (`t / 2` pure Radix-4 levels `[4, ..., 4]`) and odd $t$
//!    (`(t - 1) / 2` Radix-4 levels topped by one Radix-2 level `[4, ..., 4, 2]`),
//!    assigning exact exponential weights $w_{b,\ell} = 4^\ell$ within `MAX_XTOWER = 36`.

use std::collections::{BTreeMap, BTreeSet};

use super::f4_fp_tower::{
    f4_tower, free_of, mask_of, mono, Fp, Mono, RPoly, SquareRule, TowerF4Options, TowerF4Report,
    TowerRing, TowerWeights, MAX_FREE, ONE,
};
use super::f4_fp_tower_radix::{
    f4_radix, x_free, x_mono, x_tw, PowRule, RadixF4Report, RadixRing, XMono, XPoly, MAX_DEGREE,
    MAX_XFREE, MAX_XTOWER, X_ONE,
};

// ── Prime-Field Arithmetic (p < 2^32) ─────────────────────────────────

#[inline]
pub fn addm(a: u64, b: u64, p: u64) -> u64 {
    let s = (a % p) + (b % p);
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn subm(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn negm(a: u64, p: u64) -> u64 {
    let r = a % p;
    if r == 0 {
        0
    } else {
        p - r
    }
}

#[inline]
pub fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn powm(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}

pub fn invm(a: u64, p: u64) -> u64 {
    assert!(
        !a.is_multiple_of(p),
        "f4_fp_tower_rootslope: inverse of 0 mod {p}"
    );
    powm(a, p - 2, p)
}

pub fn sqrtm(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if powm(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powm(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let (mut q, mut s) = (p - 1, 0u32);
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while powm(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let (mut m, mut c, mut t, mut r) = (s, powm(z, q, p), powm(a, q, p), powm(a, q.div_ceil(2), p));
    while t != 1 {
        let mut i = 0u32;
        let mut tt = t;
        while tt != 1 {
            tt = mulm(tt, tt, p);
            i += 1;
        }
        let b = powm(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mulm(b, b, p);
        t = mulm(t, c, p);
        r = mulm(r, b, p);
    }
    Some(r.min(p - r))
}

/// Deterministic primitive $2^t$-th root of unity in $\mathbb{F}_p^\times$ ($2^t \mid p - 1$).
pub fn primitive_two_power_root(p: u64, t: usize) -> u64 {
    assert!(
        t >= 1 && (p - 1).is_multiple_of(1u64 << t),
        "f4_fp_tower_rootslope: 2^{t} must divide p - 1 = {}",
        p - 1
    );
    let e = (p - 1) >> t;
    for h in 2..p {
        let z = powm(h, e, p);
        if powm(z, 1u64 << (t - 1), p) == p - 1 {
            return z;
        }
    }
    unreachable!("f4_fp_tower_rootslope: no primitive 2^{t}-th root in F_{p}")
}

/// Multiplicative Kummer coset $V_t = g \cdot \mu_{2^t} \subset \mathbb{F}_p^\times$.
pub fn kummer_coset(p: u64, t: usize, g: u64) -> BTreeSet<u64> {
    assert!(
        !g.is_multiple_of(p),
        "f4_fp_tower_rootslope: coset shift g must be non-zero"
    );
    let zeta = primitive_two_power_root(p, t);
    let mut out = BTreeSet::new();
    let mut cur = g % p;
    for _ in 0..(1usize << t) {
        out.insert(cur);
        cur = mulm(cur, zeta, p);
    }
    out
}

// ── Short Weierstrass Curve & Point Arithmetic ────────────────────────

/// Point on a short Weierstrass curve $E(\mathbb{F}_p)$.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CurvePt {
    Infinity,
    Affine(u64, u64),
}

/// Short Weierstrass elliptic curve $E/\mathbb{F}_p : y^2 = x^3 + ax + b$.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RootSlopeCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl RootSlopeCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        let c = Self {
            p,
            a: a % p,
            b: b % p,
        };
        assert!(
            c.disc_ok(),
            "f4_fp_tower_rootslope: singular Weierstrass curve"
        );
        c
    }

    pub fn disc_ok(&self) -> bool {
        let p = self.p;
        addm(
            mulm(4 % p, powm(self.a, 3, p), p),
            mulm(27 % p, mulm(self.b, self.b, p), p),
            p,
        ) != 0
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x = x % p;
        addm(
            addm(mulm(mulm(x, x, p), x, p), mulm(self.a, x, p), p),
            self.b,
            p,
        )
    }

    #[inline]
    pub fn on_curve(&self, pt: CurvePt) -> bool {
        match pt {
            CurvePt::Infinity => true,
            CurvePt::Affine(x, y) => x < self.p && y < self.p && mulm(y, y, self.p) == self.rhs(x),
        }
    }

    #[inline]
    pub fn neg(&self, pt: CurvePt) -> CurvePt {
        match pt {
            CurvePt::Infinity => CurvePt::Infinity,
            CurvePt::Affine(x, y) => CurvePt::Affine(x, negm(y, self.p)),
        }
    }

    pub fn lifts(&self, x: u64) -> Vec<CurvePt> {
        let x = x % self.p;
        let Some(y) = sqrtm(self.rhs(x), self.p) else {
            return Vec::new();
        };
        if y == 0 {
            vec![CurvePt::Affine(x, 0)]
        } else {
            vec![CurvePt::Affine(x, y), CurvePt::Affine(x, self.p - y)]
        }
    }

    pub fn add(&self, p1: CurvePt, p2: CurvePt) -> CurvePt {
        let p = self.p;
        match (p1, p2) {
            (CurvePt::Infinity, q) | (q, CurvePt::Infinity) => q,
            (CurvePt::Affine(x1, y1), CurvePt::Affine(x2, y2)) => {
                let lam = if x1 == x2 {
                    if addm(y1, y2, p) == 0 {
                        return CurvePt::Infinity;
                    }
                    mulm(
                        addm(mulm(3, mulm(x1, x1, p), p), self.a, p),
                        invm(mulm(2, y1, p), p),
                        p,
                    )
                } else {
                    mulm(subm(y2, y1, p), invm(subm(x2, x1, p), p), p)
                };
                let x3 = subm(subm(mulm(lam, lam, p), x1, p), x2, p);
                let y3 = subm(mulm(lam, subm(x1, x3, p), p), y1, p);
                CurvePt::Affine(x3, y3)
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: CurvePt) -> CurvePt {
        let mut acc = CurvePt::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn sum(&self, pts: &[CurvePt]) -> CurvePt {
        pts.iter()
            .fold(CurvePt::Infinity, |acc, &pt| self.add(acc, pt))
    }

    /// Evaluate classical Semaev $S_3(u, v, w) \bmod p$.
    pub fn eval_s3(&self, u: u64, v: u64, w: u64) -> u64 {
        let p = self.p;
        let d = subm(u, v, p);
        let s = addm(u, v, p);
        let uv = mulm(u, v, p);
        let t2 = mulm(mulm(d, d, p), mulm(w, w, p), p);
        let mid = addm(mulm(s, addm(uv, self.a, p), p), mulm(2, self.b, p), p);
        let t1 = mulm(mulm(2, mid, p), w, p);
        let c = subm(uv, self.a, p);
        let t0 = subm(mulm(c, c, p), mulm(mulm(4, self.b, p), s, p), p);
        addm(subm(t2, t1, p), t0, p)
    }
}

// ── Sparse Symbolic Polynomials & RootSlopeQuad Builders ──────────────

/// Sparse multivariate polynomial over $\mathbb{F}_p$ used to assemble Semaev and
/// `RootSlopeQuad` equations before reducing into [`TowerRing`] or [`RadixRing`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SymPol {
    pub n: usize,
    pub terms: BTreeMap<Vec<u32>, u64>,
}

impl SymPol {
    pub fn zero(n: usize) -> Self {
        Self {
            n,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(n: usize, c: u64, p: u64) -> Self {
        let mut f = Self::zero(n);
        let c = c % p;
        if c != 0 {
            f.terms.insert(vec![0; n], c);
        }
        f
    }

    pub fn var(n: usize, i: usize) -> Self {
        assert!(i < n, "SymPol::var: index {i} >= {n}");
        let mut e = vec![0; n];
        e[i] = 1;
        let mut f = Self::zero(n);
        f.terms.insert(e, 1);
        f
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n, rhs.n);
        let mut f = self.clone();
        for (e, &c) in &rhs.terms {
            let slot = f.terms.entry(e.clone()).or_insert(0);
            *slot = addm(*slot, c, p);
        }
        f.terms.retain(|_, &mut c| c != 0);
        f
    }

    pub fn scale(&self, k: u64, p: u64) -> Self {
        let k = k % p;
        if k == 0 {
            return Self::zero(self.n);
        }
        let mut f = Self::zero(self.n);
        for (e, &c) in &self.terms {
            let v = mulm(c, k, p);
            if v != 0 {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        self.add(&rhs.scale(p - 1, p), p)
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        assert_eq!(self.n, rhs.n);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.n);
        }
        let n = self.n;
        if n <= 44 {
            let lhs_k: Vec<([u8; 44], u64)> = self
                .terms
                .iter()
                .map(|(e, &c)| {
                    let mut k = [0u8; 44];
                    for (i, &v) in e.iter().enumerate() {
                        k[i] = v as u8;
                    }
                    (k, c)
                })
                .collect();
            let rhs_k: Vec<([u8; 44], u64)> = rhs
                .terms
                .iter()
                .map(|(e, &c)| {
                    let mut k = [0u8; 44];
                    for (i, &v) in e.iter().enumerate() {
                        k[i] = v as u8;
                    }
                    (k, c)
                })
                .collect();
            let mut acc: std::collections::HashMap<[u8; 44], u64> =
                std::collections::HashMap::with_capacity(lhs_k.len() * 4);
            for &(ref e1, c1) in &lhs_k {
                for &(ref e2, c2) in &rhs_k {
                    let mut ek = [0u8; 44];
                    for i in 0..n {
                        ek[i] = e1[i] + e2[i];
                    }
                    let slot = acc.entry(ek).or_insert(0);
                    *slot = addm(*slot, mulm(c1, c2, p), p);
                }
            }
            let mut f = Self::zero(n);
            for (ek, c) in acc {
                if c != 0 {
                    f.terms
                        .insert(ek[..n].iter().map(|&x| u32::from(x)).collect(), c);
                }
            }
            return f;
        }
        let mut f = Self::zero(self.n);
        for (e1, &c1) in &self.terms {
            for (e2, &c2) in &rhs.terms {
                let e: Vec<u32> = e1.iter().zip(e2).map(|(a, b)| a + b).collect();
                let slot = f.terms.entry(e).or_insert(0);
                *slot = addm(*slot, mulm(c1, c2, p), p);
            }
        }
        f.terms.retain(|_, &mut c| c != 0);
        f
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        assert_eq!(vals.len(), self.n);
        let mut acc = 0u64;
        for (e, &c) in &self.terms {
            let mut t = c % p;
            for (i, &ei) in e.iter().enumerate() {
                if ei > 0 {
                    t = mulm(t, powm(vals[i], u64::from(ei), p), p);
                }
            }
            acc = addm(acc, t, p);
        }
        acc
    }

    pub fn raw_terms(&self) -> Vec<(Vec<u32>, u64)> {
        self.terms.iter().map(|(e, &c)| (e.clone(), c)).collect()
    }
}

fn s3_in_u(x1: &SymPol, x2: &SymPol, a: u64, b: u64, p: u64) -> [SymPol; 3] {
    let n = x1.n;
    let d = x1.sub(x2, p);
    let s = x1.add(x2, p);
    let pr = x1.mul(x2, p);
    let beta = s
        .mul(&pr.add(&SymPol::constant(n, a, p), p), p)
        .add(&SymPol::constant(n, mulm(2, b, p), p), p)
        .scale(p - 2, p);
    let q = pr.sub(&SymPol::constant(n, a, p), p);
    let gamma = q.mul(&q, p).sub(&s.scale(mulm(4, b, p), p), p);
    [d.mul(&d, p), beta, gamma]
}

/// Classical 3-summand Semaev summation polynomial $S_3(x_1, x_2, x_3)$ over $\mathbb{F}_p$.
pub fn sym_s3(x1: &SymPol, x2: &SymPol, x3: &SymPol, a: u64, b: u64, p: u64) -> SymPol {
    let [al, be, ga] = s3_in_u(x1, x2, a, b, p);
    al.mul(x3, p).mul(x3, p).add(&be.mul(x3, p), p).add(&ga, p)
}

/// Classical 4-summand Semaev summation polynomial
/// $S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_U(S_3(x_1, x_2, U), S_3(x_3, x_4, U))$.
pub fn sym_s4(
    x1: &SymPol,
    x2: &SymPol,
    x3: &SymPol,
    x4: &SymPol,
    a: u64,
    b: u64,
    p: u64,
) -> SymPol {
    let [al, be, ga] = s3_in_u(x1, x2, a, b, p);
    let [al2, be2, ga2] = s3_in_u(x3, x4, a, b, p);
    let ag = al.mul(&ga2, p).sub(&al2.mul(&ga, p), p);
    let ab = al.mul(&be2, p).sub(&al2.mul(&be, p), p);
    let bg = be.mul(&ga2, p).sub(&be2.mul(&ga, p), p);
    ag.mul(&ag, p).sub(&ab.mul(&bg, p), p)
}

/// Build the two coprime `RootSlopeQuad` quadrics $[q_1, q_2]$ for a non-2-torsion
/// target $R = (x_R, y_R) \in E(\mathbb{F}_p)$ ($y_R \not\equiv 0 \pmod p$) in shifted
/// root wires $\tilde{u}_L = u_L - x_R,\ \tilde{u}_R = u_R - x_R$ and slope $\lambda$:
/// - $q_1 = \tilde{u}_L + \tilde{u}_R - \lambda^2 + 3 x_R$,
/// - $q_2 = \tilde{u}_L \tilde{u}_R - 2 y_R \lambda - (3 x_R^2 + a)$.
pub fn root_slope_quads(
    u_l_tilde: &SymPol,
    u_r_tilde: &SymPol,
    lam: &SymPol,
    x_r: u64,
    y_r: u64,
    a: u64,
    p: u64,
) -> [SymPol; 2] {
    assert!(
        !y_r.is_multiple_of(p),
        "f4_fp_tower_rootslope: root_slope_quads requires y_R != 0 mod {p}"
    );
    let n = u_l_tilde.n;
    let a2 = mulm(3, x_r, p);
    let a4 = addm(mulm(3, mulm(x_r, x_r, p), p), a, p);
    let q1 = u_l_tilde
        .add(u_r_tilde, p)
        .sub(&lam.mul(lam, p), p)
        .add(&SymPol::constant(n, a2, p), p);
    let q2 = u_l_tilde
        .mul(u_r_tilde, p)
        .sub(&lam.scale(mulm(2, y_r, p), p), p)
        .sub(&SymPol::constant(n, a4, p), p);
    [q1, q2]
}

/// Exact slope value $\lambda = (\tilde{u}_L \tilde{u}_R - (3 x_R^2 + a)) / (2 y_R) \bmod p$
/// forced uniquely by $q_2 = 0$.
pub fn root_slope_lambda_val(u_l: u64, u_r: u64, x_r: u64, y_r: u64, a: u64, p: u64) -> u64 {
    let ul_t = subm(u_l, x_r, p);
    let ur_t = subm(u_r, x_r, p);
    let a4 = addm(mulm(3, mulm(x_r, x_r, p), p), a, p);
    mulm(
        subm(mulm(ul_t, ur_t, p), a4, p),
        invm(mulm(2, y_r, p), p),
        p,
    )
}

/// Symbolically verify in $\mathbb{F}_p[u_L, u_R]$ that eliminating
/// $\lambda = (2 y_R)^{-1}(\tilde{u}_L \tilde{u}_R - (3 x_R^2 + a))$ from $q_2 = 0$
/// yields $-4 y_R^2 q_1 \equiv S_3(u_L, u_R, x_R) \pmod p$ term-for-term.
pub fn verify_root_slope_s3_identity(curve: &RootSlopeCurve, x_r: u64, y_r: u64) -> bool {
    let p = curve.p;
    if y_r.is_multiple_of(p) || !curve.on_curve(CurvePt::Affine(x_r % p, y_r % p)) {
        return false;
    }
    let u_l = SymPol::var(2, 0);
    let u_r = SymPol::var(2, 1);
    let xr_c = SymPol::constant(2, x_r, p);
    let ul_t = u_l.sub(&xr_c, p);
    let ur_t = u_r.sub(&xr_c, p);
    let a4 = addm(mulm(3, mulm(x_r, x_r, p), p), curve.a, p);
    let inv_2yr = invm(mulm(2, y_r, p), p);
    let lam_poly = ul_t
        .mul(&ur_t, p)
        .sub(&SymPol::constant(2, a4, p), p)
        .scale(inv_2yr, p);
    let [q1_sub, q2_sub] = root_slope_quads(&ul_t, &ur_t, &lam_poly, x_r, y_r, curve.a, p);
    if !q2_sub.is_zero() {
        return false;
    }
    let neg_4yr2 = negm(mulm(4, mulm(y_r, y_r, p), p), p);
    let lhs = q1_sub.scale(neg_4yr2, p);
    let rhs = sym_s3(&u_l, &u_r, &xr_c, curve.a, curve.b, p);
    lhs == rhs
}

// ── Mixed Radix-4/2 Kummer Weights & Ring Helpers ─────────────────────

/// Mixed Radix-4/2 exponential [`TowerWeights`] for `blocks` Kummer leaves of depth `t`.
///
/// - When $t$ is even (`t = 2 k`), each leaf block has $k$ pure Radix-4 levels
///   `[4, ..., 4]` with weights `[1, 4, ..., 4^{k-1}]`.
/// - When $t$ is odd (`t = 2 k + 1`), each leaf block has $k$ Radix-4 levels
///   followed by one top Radix-2 level `[4, ..., 4, 2]` (`k + 1 = t.div_ceil(2)` levels)
///   with weights `[1, 4, ..., 4^k]`, keeping every intermediate rule
///   $y_{b,\ell}^4 - y_{b,\ell+1} = 0$ strictly weighted-homogeneous within
///   `MAX_XTOWER = 36` and 24-bit `MAX_DEGREE`.
pub fn mixed_radix4_2(blocks: usize, t: usize) -> TowerWeights {
    assert!(blocks >= 1, "f4_fp_tower_rootslope: blocks must be >= 1");
    assert!(
        (1..=22).contains(&t),
        "f4_fp_tower_rootslope: depth t={t} must be in 1..=22"
    );
    let lvls = t.div_ceil(2);
    assert!(
        lvls <= 11,
        "f4_fp_tower_rootslope: mixed_radix4_2 lvls={lvls} exceeds 11 (24-bit XMono degree budget)"
    );
    assert!(
        blocks * lvls <= MAX_XTOWER,
        "f4_fp_tower_rootslope: blocks*lvls = {} exceeds MAX_XTOWER = {MAX_XTOWER}",
        blocks * lvls
    );
    let w: Vec<u32> = (0..blocks)
        .flat_map(|_| (0..lvls).map(|l| 1u32 << (2 * l as u32)))
        .collect();
    TowerWeights::from_slice(&w)
}

/// Build a mixed Radix-4/2 [`RadixRing`] and matching [`TowerWeights`] (`mixed_radix4_2`)
/// for `blocks` Kummer leaves of height `t` and `n_free <= MAX_XFREE` free variables.
/// Returns `(ring, weights, levels_per_block)`.
pub fn kummer_mixed_radix4_ring(
    p: u64,
    blocks: usize,
    t: usize,
    n_free: usize,
) -> (RadixRing, TowerWeights, usize) {
    assert!(
        n_free <= MAX_XFREE,
        "f4_fp_tower_rootslope: n_free={n_free} exceeds MAX_XFREE={MAX_XFREE}"
    );
    let w = mixed_radix4_2(blocks, t);
    let has_top2 = t % 2 == 1;
    let lvls = t.div_ceil(2);
    let mut rules = Vec::with_capacity(blocks * lvls);
    for b in 0..blocks {
        for l in 0..lvls {
            let top = l + 1 == lvls;
            let next = (!top).then_some((b * lvls + l + 1) as u8);
            let radix = if top && has_top2 { 2 } else { 4 };
            rules.push(PowRule::kummer(radix, next));
        }
    }
    let ring = RadixRing { p, rules, n_free };
    ring.check();
    ring.check_weights(w);
    (ring, w, lvls)
}

// ── Balanced PKM Topologies & System Builders ─────────────────────────

/// Semaev merge-tree and `RootSlopeQuad` topology for prime-field PKM Kummer decomposition.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PkmTopology {
    /// Left-caterpillar baseline (`CH`, $m \in \{3, 4, 5, 6\}$, `m - 2` free vars).
    Ch,
    /// Balanced $S_3$ merge tree (`BAL`, `((LL)(LL))` at $m = 4$; `m - 2` free vars).
    Bal,
    /// Balanced $S_3$ merge tree with quadratic `RootSlopeQuad` root split
    /// (`BAL_RootSlopeQuad`, `m - 1` free vars; fits `MAX_XFREE = 4` for $m \in \{3, 4, 5\}$).
    BalRootSlopeQuad,
    /// Two 3-leaf $S_4$ cherries merged by $S_3(w_L, w_R, x_R) = 0$
    /// (`BAL_S4_3plus3`, $m = 6$, `2` free vars).
    BalS4_3Plus3,
    /// Two 3-leaf $S_4$ cherries merged by `RootSlopeQuad`
    /// (`BAL_S4_3plus3_RootSlope`, $m = 6$, `3` free vars `<= MAX_XFREE = 4`).
    BalS4_3Plus3RootSlope,
}

impl PkmTopology {
    pub fn parse(name: &str) -> Option<Self> {
        match name {
            "CH" => Some(Self::Ch),
            "BAL" => Some(Self::Bal),
            "BAL_RootSlopeQuad" => Some(Self::BalRootSlopeQuad),
            "BAL_S4_3plus3" => Some(Self::BalS4_3Plus3),
            "BAL_S4_3plus3_RootSlope" => Some(Self::BalS4_3Plus3RootSlope),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Ch => "CH",
            Self::Bal => "BAL",
            Self::BalRootSlopeQuad => "BAL_RootSlopeQuad",
            Self::BalS4_3Plus3 => "BAL_S4_3plus3",
            Self::BalS4_3Plus3RootSlope => "BAL_S4_3plus3_RootSlope",
        }
    }

    pub fn supports_m(self, m: usize) -> bool {
        match self {
            Self::Ch | Self::Bal | Self::BalRootSlopeQuad => matches!(m, 3..=6),
            Self::BalS4_3Plus3 | Self::BalS4_3Plus3RootSlope => m == 6,
        }
    }

    pub fn n_free(self, m: usize) -> usize {
        assert!(
            self.supports_m(m),
            "topology {:?} does not support m={m}",
            self
        );
        match self {
            Self::Ch | Self::Bal => m - 2,
            Self::BalRootSlopeQuad => m - 1,
            Self::BalS4_3Plus3 => 2,
            Self::BalS4_3Plus3RootSlope => 3,
        }
    }

    pub fn supports_radix4(self, m: usize, t: usize) -> bool {
        self.supports_m(m) && self.n_free(m) <= MAX_XFREE && m * t.div_ceil(2) <= MAX_XTOWER
    }
}

fn build_symbolic_topology_eqs(
    topo: PkmTopology,
    m: usize,
    leaf_var_indices: &[usize],
    n_tower: usize,
    curve: &RootSlopeCurve,
    g: u64,
    x_r: u64,
    y_r: u64,
) -> Vec<SymPol> {
    let p = curve.p;
    let (a, b) = (curve.a, curve.b);
    let n_f = topo.n_free(m);
    let n = n_tower + n_f;
    let xr_c = SymPol::constant(n, x_r, p);
    let x = |i: usize| SymPol::var(n, leaf_var_indices[i]).scale(g, p);
    let u = |k: usize| SymPol::var(n, n_tower + k);

    match topo {
        PkmTopology::Ch => {
            let mut v = vec![sym_s3(&x(0), &x(1), &u(0), a, b, p)];
            for k in 1..(m - 2) {
                v.push(sym_s3(&u(k - 1), &x(k + 1), &u(k), a, b, p));
            }
            v.push(sym_s3(&u(m - 3), &x(m - 1), &xr_c, a, b, p));
            v
        }
        PkmTopology::Bal => match m {
            3 => vec![
                sym_s3(&x(0), &x(1), &u(0), a, b, p),
                sym_s3(&u(0), &x(2), &xr_c, a, b, p),
            ],
            4 => vec![
                sym_s3(&x(0), &x(1), &u(0), a, b, p),
                sym_s3(&x(2), &x(3), &u(1), a, b, p),
                sym_s3(&u(0), &u(1), &xr_c, a, b, p),
            ],
            5 => vec![
                sym_s3(&x(0), &x(1), &u(0), a, b, p),
                sym_s3(&u(0), &x(2), &u(1), a, b, p),
                sym_s3(&x(3), &x(4), &u(2), a, b, p),
                sym_s3(&u(1), &u(2), &xr_c, a, b, p),
            ],
            6 => vec![
                sym_s3(&x(0), &x(1), &u(0), a, b, p),
                sym_s3(&x(2), &x(3), &u(1), a, b, p),
                sym_s3(&u(0), &u(1), &u(2), a, b, p),
                sym_s3(&x(4), &x(5), &u(3), a, b, p),
                sym_s3(&u(2), &u(3), &xr_c, a, b, p),
            ],
            _ => unreachable!(),
        },
        PkmTopology::BalRootSlopeQuad => match m {
            3 => {
                let (u0_t, lam, x2_t) = (u(0), u(1), x(2).sub(&xr_c, p));
                let [q1, q2] = root_slope_quads(&u0_t, &x2_t, &lam, x_r, y_r, a, p);
                vec![sym_s3(&x(0), &x(1), &u0_t.add(&xr_c, p), a, b, p), q1, q2]
            }
            4 => {
                let (ul_t, ur_t, lam) = (u(0), u(1), u(2));
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, x_r, y_r, a, p);
                vec![
                    sym_s3(&x(0), &x(1), &ul_t.add(&xr_c, p), a, b, p),
                    sym_s3(&x(2), &x(3), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            5 => {
                let (ul_t, ur_t, lam) = (u(1), u(2), u(3));
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, x_r, y_r, a, p);
                vec![
                    sym_s3(&x(0), &x(1), &u(0), a, b, p),
                    sym_s3(&u(0), &x(2), &ul_t.add(&xr_c, p), a, b, p),
                    sym_s3(&x(3), &x(4), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            6 => {
                let (ul_t, ur_t, lam) = (u(2), u(3), u(4));
                let [q1, q2] = root_slope_quads(&ul_t, &ur_t, &lam, x_r, y_r, a, p);
                vec![
                    sym_s3(&x(0), &x(1), &u(0), a, b, p),
                    sym_s3(&x(2), &x(3), &u(1), a, b, p),
                    sym_s3(&u(0), &u(1), &ul_t.add(&xr_c, p), a, b, p),
                    sym_s3(&x(4), &x(5), &ur_t.add(&xr_c, p), a, b, p),
                    q1,
                    q2,
                ]
            }
            _ => unreachable!(),
        },
        PkmTopology::BalS4_3Plus3 => vec![
            sym_s4(&x(0), &x(1), &x(2), &u(0), a, b, p),
            sym_s4(&x(3), &x(4), &x(5), &u(1), a, b, p),
            sym_s3(&u(0), &u(1), &xr_c, a, b, p),
        ],
        PkmTopology::BalS4_3Plus3RootSlope => {
            let (wl_t, wr_t, lam) = (u(0), u(1), u(2));
            let [q1, q2] = root_slope_quads(&wl_t, &wr_t, &lam, x_r, y_r, a, p);
            vec![
                sym_s4(&x(0), &x(1), &x(2), &wl_t.add(&xr_c, p), a, b, p),
                sym_s4(&x(3), &x(4), &x(5), &wr_t.add(&xr_c, p), a, b, p),
                q1,
                q2,
            ]
        }
    }
}

/// Built Radix-2 [`TowerRing`] decomposition system for `(topology, m, t)`.
#[derive(Clone, Debug)]
pub struct BuiltPkmR2System {
    pub topology: PkmTopology,
    pub m: usize,
    pub t: usize,
    pub ring: TowerRing,
    pub polys: Vec<RPoly>,
    pub wp_weights: TowerWeights,
}

/// Built mixed Radix-4/2 [`RadixRing`] decomposition system for `(topology, m, t)`.
#[derive(Clone, Debug)]
pub struct BuiltPkmR4System {
    pub topology: PkmTopology,
    pub m: usize,
    pub t: usize,
    pub levels_per_leaf: usize,
    pub ring: RadixRing,
    pub polys: Vec<XPoly>,
    pub wp_weights: TowerWeights,
}

/// Build the Radix-2 [`TowerRing`] system and exponential `wp_full` weights for `(topo, m, t)`.
pub fn build_pkm_r2_system(
    topo: PkmTopology,
    m: usize,
    t: usize,
    curve: &RootSlopeCurve,
    g: u64,
    x_r: u64,
    y_r: u64,
) -> BuiltPkmR2System {
    assert!(
        topo.supports_m(m),
        "topology {:?} unsupported at m={m}",
        topo
    );
    let n_f = topo.n_free(m);
    assert!(n_f <= MAX_FREE, "n_free={n_f} exceeds MAX_FREE={MAX_FREE}");
    assert!(m * t <= 64, "m*t = {} exceeds 64 tower variables", m * t);

    let mut rules = Vec::with_capacity(m * t);
    let mut leaf_bases = Vec::with_capacity(m);
    for b in 0..m {
        let base = b * t;
        leaf_bases.push(base);
        for j in 0..t {
            let top = j + 1 == t;
            rules.push(SquareRule {
                next: (!top).then_some((base + j + 1) as u8),
                a: 0,
                b: u64::from(!top),
                c: 0,
                d: u64::from(top),
            });
        }
    }
    let ring = TowerRing::new(curve.p, rules, n_f);
    let wp_weights = TowerWeights::wp_full(m, t);
    wp_weights.check(&ring);

    let sym_eqs =
        build_symbolic_topology_eqs(topo, m, &leaf_bases, ring.n_tower(), curve, g, x_r, y_r);
    let polys = sym_eqs
        .iter()
        .map(|sp| ring.from_raw(&sp.raw_terms()))
        .filter(|rp| !rp.is_empty())
        .collect();

    BuiltPkmR2System {
        topology: topo,
        m,
        t,
        ring,
        polys,
        wp_weights,
    }
}

/// Build the mixed Radix-4/2 [`RadixRing`] system and `mixed_radix4_2` weights for `(topo, m, t)`.
/// Returns `None` if `topo.n_free(m) > MAX_XFREE` (`4`) or `m * t.div_ceil(2) > MAX_XTOWER` (`36`).
pub fn build_pkm_r4_system(
    topo: PkmTopology,
    m: usize,
    t: usize,
    curve: &RootSlopeCurve,
    g: u64,
    x_r: u64,
    y_r: u64,
) -> Option<BuiltPkmR4System> {
    if !topo.supports_radix4(m, t) {
        return None;
    }
    let n_f = topo.n_free(m);
    let (ring, wp_weights, lvls) = kummer_mixed_radix4_ring(curve.p, m, t, n_f);
    let leaf_bases: Vec<usize> = (0..m).map(|i| i * lvls).collect();
    let sym_eqs =
        build_symbolic_topology_eqs(topo, m, &leaf_bases, ring.n_tower(), curve, g, x_r, y_r);
    let polys = sym_eqs
        .iter()
        .map(|sp| ring.from_raw(&sp.raw_terms()))
        .filter(|xp| !xp.is_empty())
        .collect();

    Some(BuiltPkmR4System {
        topology: topo,
        m,
        t,
        levels_per_leaf: lvls,
        ring,
        polys,
        wp_weights,
    })
}

/// Compute the full evaluation vector `(tower_vars..., free_vars...)` of a planted witness
/// `pts = [P_0, ..., P_{m-1}]` satisfying $\sum_{i=0}^{m-1} P_i = R = (x_R, y_R)$ for both
/// the Radix-2 [`TowerRing`] and (optionally) the mixed Radix-4/2 [`RadixRing`].
/// Returns `None` if an intermediate partial sum required by `topo` hits $\mathcal{O}$.
pub fn compute_planted_witness_vectors(
    topo: PkmTopology,
    curve: &RootSlopeCurve,
    t: usize,
    g: u64,
    pts: &[CurvePt],
    r_pt: CurvePt,
    r4_levels_per_leaf: Option<usize>,
) -> Option<(Vec<u64>, Option<Vec<u64>>)> {
    let p = curve.p;
    let m = pts.len();
    let CurvePt::Affine(x_r, y_r) = r_pt else {
        return None;
    };
    if curve.sum(pts) != r_pt {
        return None;
    }

    let pt_x = |q: CurvePt| -> Option<u64> {
        match q {
            CurvePt::Affine(x, _) => Some(x),
            CurvePt::Infinity => None,
        }
    };

    let free_vals: Vec<u64> = match topo {
        PkmTopology::Ch => {
            let mut v = Vec::new();
            let mut acc = curve.add(pts[0], pts[1]);
            for &pt in &pts[2..] {
                v.push(pt_x(acc)?);
                acc = curve.add(acc, pt);
            }
            v
        }
        PkmTopology::Bal => match m {
            3 => vec![pt_x(curve.add(pts[0], pts[1]))?],
            4 => vec![
                pt_x(curve.add(pts[0], pts[1]))?,
                pt_x(curve.add(pts[2], pts[3]))?,
            ],
            5 => {
                let p01 = curve.add(pts[0], pts[1]);
                let p012 = curve.add(p01, pts[2]);
                let p34 = curve.add(pts[3], pts[4]);
                vec![pt_x(p01)?, pt_x(p012)?, pt_x(p34)?]
            }
            6 => {
                let c01 = curve.add(pts[0], pts[1]);
                let c23 = curve.add(pts[2], pts[3]);
                let c0123 = curve.add(c01, c23);
                let c45 = curve.add(pts[4], pts[5]);
                vec![pt_x(c01)?, pt_x(c23)?, pt_x(c0123)?, pt_x(c45)?]
            }
            _ => return None,
        },
        PkmTopology::BalRootSlopeQuad => match m {
            3 => {
                let u0 = pt_x(curve.add(pts[0], pts[1]))?;
                let x2 = pt_x(pts[2])?;
                let lam = root_slope_lambda_val(u0, x2, x_r, y_r, curve.a, p);
                vec![subm(u0, x_r, p), lam]
            }
            4 => {
                let ul = pt_x(curve.add(pts[0], pts[1]))?;
                let ur = pt_x(curve.add(pts[2], pts[3]))?;
                let lam = root_slope_lambda_val(ul, ur, x_r, y_r, curve.a, p);
                vec![subm(ul, x_r, p), subm(ur, x_r, p), lam]
            }
            5 => {
                let u01 = pt_x(curve.add(pts[0], pts[1]))?;
                let ul = pt_x(curve.add(curve.add(pts[0], pts[1]), pts[2]))?;
                let ur = pt_x(curve.add(pts[3], pts[4]))?;
                let lam = root_slope_lambda_val(ul, ur, x_r, y_r, curve.a, p);
                vec![u01, subm(ul, x_r, p), subm(ur, x_r, p), lam]
            }
            6 => {
                let u01 = pt_x(curve.add(pts[0], pts[1]))?;
                let u23 = pt_x(curve.add(pts[2], pts[3]))?;
                let ul = pt_x(curve.add(curve.add(pts[0], pts[1]), curve.add(pts[2], pts[3])))?;
                let ur = pt_x(curve.add(pts[4], pts[5]))?;
                let lam = root_slope_lambda_val(ul, ur, x_r, y_r, curve.a, p);
                vec![u01, u23, subm(ul, x_r, p), subm(ur, x_r, p), lam]
            }
            _ => return None,
        },
        PkmTopology::BalS4_3Plus3 => {
            let wl = pt_x(curve.add(curve.add(pts[0], pts[1]), pts[2]))?;
            let wr = pt_x(curve.add(curve.add(pts[3], pts[4]), pts[5]))?;
            vec![wl, wr]
        }
        PkmTopology::BalS4_3Plus3RootSlope => {
            let wl = pt_x(curve.add(curve.add(pts[0], pts[1]), pts[2]))?;
            let wr = pt_x(curve.add(curve.add(pts[3], pts[4]), pts[5]))?;
            let lam = root_slope_lambda_val(wl, wr, x_r, y_r, curve.a, p);
            vec![subm(wl, x_r, p), subm(wr, x_r, p), lam]
        }
    };

    let inv_g = invm(g, p);
    let mut r2_vec = Vec::with_capacity(m * t + free_vals.len());
    for &pt in pts {
        let mut y = mulm(pt_x(pt)?, inv_g, p);
        for _ in 0..t {
            r2_vec.push(y);
            y = mulm(y, y, p);
        }
    }
    r2_vec.extend_from_slice(&free_vals);

    let r4_vec = if let Some(lvls) = r4_levels_per_leaf {
        let mut v = Vec::with_capacity(m * lvls + free_vals.len());
        for &pt in pts {
            let mut y = mulm(pt_x(pt)?, inv_g, p);
            for _ in 0..lvls {
                v.push(y);
                y = mulm(mulm(y, y, p), mulm(y, y, p), p);
            }
        }
        v.extend_from_slice(&free_vals);
        Some(v)
    } else {
        None
    };

    Some((r2_vec, r4_vec))
}

// ── Univariate Rootfinding & On-Curve Witness Extraction ──────────────

#[derive(Clone, Debug)]
struct UPolyFp {
    p: u64,
    c: Vec<u64>,
}

impl UPolyFp {
    fn zero(p: u64) -> Self {
        Self { p, c: Vec::new() }
    }

    fn constant(p: u64, v: u64) -> Self {
        let mut f = Self { p, c: vec![v % p] };
        f.trim();
        f
    }

    fn x(p: u64) -> Self {
        Self { p, c: vec![0, 1] }
    }

    fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    fn sub(&self, o: &Self) -> Self {
        let n = self.c.len().max(o.c.len());
        let mut c = vec![0u64; n];
        for (i, slot) in c.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = o.c.get(i).copied().unwrap_or(0);
            *slot = subm(a, b, self.p);
        }
        let mut f = Self { p: self.p, c };
        f.trim();
        f
    }

    fn scale(&self, k: u64) -> Self {
        let k = k % self.p;
        if k == 0 {
            return Self::zero(self.p);
        }
        let mut f = Self {
            p: self.p,
            c: self.c.iter().map(|&v| mulm(v, k, self.p)).collect(),
        };
        f.trim();
        f
    }

    fn mul(&self, o: &Self) -> Self {
        if self.c.is_empty() || o.c.is_empty() {
            return Self::zero(self.p);
        }
        let mut c = vec![0u64; self.c.len() + o.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            for (j, &b) in o.c.iter().enumerate() {
                c[i + j] = addm(c[i + j], mulm(a, b, self.p), self.p);
            }
        }
        let mut f = Self { p: self.p, c };
        f.trim();
        f
    }

    fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.c.is_empty(), "UPolyFp division by zero");
        let mut r = self.clone();
        r.trim();
        let d_deg = d.c.len() - 1;
        if r.c.len() < d.c.len() {
            return (Self::zero(self.p), r);
        }
        let inv_lc = invm(*d.c.last().unwrap(), self.p);
        let mut q = vec![0u64; r.c.len() - d_deg];
        while r.c.len() >= d.c.len() && !r.c.is_empty() {
            let shift = r.c.len() - d.c.len();
            let coef = mulm(*r.c.last().unwrap(), inv_lc, self.p);
            q[shift] = coef;
            for (i, &dc) in d.c.iter().enumerate() {
                r.c[shift + i] = subm(r.c[shift + i], mulm(coef, dc, self.p), self.p);
            }
            r.trim();
        }
        let mut qf = Self { p: self.p, c: q };
        qf.trim();
        (qf, r)
    }

    fn monic(&self) -> Self {
        if self.c.is_empty() {
            return self.clone();
        }
        self.scale(invm(*self.c.last().unwrap(), self.p))
    }

    fn gcd(mut a: Self, mut b: Self) -> Self {
        a.trim();
        b.trim();
        while !b.c.is_empty() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a.monic()
    }

    fn pow_mod(&self, mut e: u64, m: &Self) -> Self {
        let mut res = Self::constant(self.p, 1);
        let (_, mut base) = self.div_rem(m);
        while e > 0 {
            if e & 1 == 1 {
                let (_, r) = res.mul(&base).div_rem(m);
                res = r;
            }
            let (_, b2) = base.mul(&base).div_rem(m);
            base = b2;
            e >>= 1;
        }
        res
    }

    fn roots_fp(&self) -> Vec<u64> {
        let p = self.p;
        let mut f = self.monic();
        if f.c.len() <= 1 {
            return Vec::new();
        }
        let mut roots = Vec::new();
        if f.c[0] == 0 {
            roots.push(0);
            while !f.c.is_empty() && f.c[0] == 0 {
                f.c.remove(0);
            }
        }
        if f.c.len() <= 1 {
            return roots;
        }
        if f.deg() == 1 {
            roots.push(negm(f.c[0], p));
            roots.sort_unstable();
            roots.dedup();
            return roots;
        }
        if f.deg() == 2 {
            // x^2 + b x + c = 0 => (2x + b)^2 = b^2 - 4c mod p
            let b = f.c[1];
            let c = f.c[0];
            let disc = subm(mulm(b, b, p), mulm(4 % p, c, p), p);
            if let Some(s) = sqrtm(disc, p) {
                let inv2 = invm(2, p);
                roots.push(mulm(subm(s, b, p), inv2, p));
                roots.push(mulm(subm(negm(s, p), b, p), inv2, p));
            }
            roots.sort_unstable();
            roots.dedup();
            return roots;
        }
        let x = Self::x(p);
        let xp = x.pow_mod(p, &f);
        let g = Self::gcd(f, xp.sub(&x));
        let mut state = 0xC0FF_EE12_3456_789Au64 ^ p;
        fn next_u64(s: &mut u64) -> u64 {
            *s = s.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = *s;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn split(poly: UPolyFp, roots: &mut Vec<u64>, state: &mut u64) {
            let d = poly.deg();
            if d <= 0 {
                return;
            }
            if d == 1 {
                let r = mulm(negm(poly.c[0], poly.p), invm(poly.c[1], poly.p), poly.p);
                roots.push(r);
                return;
            }
            let p = poly.p;
            loop {
                let a = next_u64(state) % p;
                let lin = UPolyFp { p, c: vec![a, 1] };
                let h = lin
                    .pow_mod((p - 1) / 2, &poly)
                    .sub(&UPolyFp::constant(p, 1));
                let factor = UPolyFp::gcd(poly.clone(), h);
                if factor.deg() > 0 && factor.deg() < d {
                    let (other, _) = poly.div_rem(&factor);
                    split(factor, roots, state);
                    split(other.monic(), roots, state);
                    return;
                }
            }
        }
        split(g, &mut roots, &mut state);
        roots.sort_unstable();
        roots.dedup();
        roots
    }
}

fn nf_in_free_gb(p: u64, mut h: RPoly, free_gb: &[RPoly]) -> RPoly {
    let fp = Fp::new(p);
    loop {
        let mut hit = None;
        for (&hm, &hcf) in h.monos.iter().zip(&h.coefs) {
            let hf = free_of(hm);
            for g in free_gb {
                if g.monos.is_empty() {
                    continue;
                }
                let gf = free_of(g.monos[0]);
                if gf.iter().zip(&hf).all(|(a, b)| a <= b) {
                    let mut qf = [0u8; MAX_FREE];
                    for i in 0..MAX_FREE {
                        qf[i] = hf[i] - gf[i];
                    }
                    let factor = mulm(u64::from(hcf), invm(u64::from(g.coefs[0]), p), p);
                    hit = Some((qf, factor, g));
                    break;
                }
            }
            if hit.is_some() {
                break;
            }
        }
        let Some((qf, factor, g)) = hit else {
            return h;
        };
        let mut terms: Vec<(Mono, u64)> = h
            .monos
            .iter()
            .zip(&h.coefs)
            .map(|(&m, &c)| (m, u64::from(c)))
            .collect();
        let neg_f = negm(factor, p);
        for (&gm, &gcf) in g.monos.iter().zip(&g.coefs) {
            let gf = free_of(gm);
            let mut mf = [0u8; MAX_FREE];
            for i in 0..MAX_FREE {
                mf[i] = gf[i] + qf[i];
            }
            terms.push((mono(0, mf), mulm(neg_f, u64::from(gcf), p)));
        }
        h = RPoly::from_terms(fp, terms);
    }
}

fn minpoly_in_free_gb(p: u64, free_gb: &[RPoly], k: usize) -> UPolyFp {
    let fp = Fp::new(p);
    let mut echelon: Vec<(Mono, RPoly, UPolyFp)> = Vec::new();
    for d in 0..=32u8 {
        let mut f_ex = [0u8; MAX_FREE];
        f_ex[k] = d;
        let mut cur_nf = nf_in_free_gb(p, RPoly::from_terms(fp, vec![(mono(0, f_ex), 1)]), free_gb);
        let mut cur_u = {
            let mut c = vec![0u64; d as usize + 1];
            c[d as usize] = 1;
            UPolyFp { p, c }
        };
        loop {
            let mut piv_hit = None;
            for (&m, &cf) in cur_nf.monos.iter().zip(&cur_nf.coefs) {
                if let Some(pos) = echelon.iter().position(|(pm, _, _)| *pm == m) {
                    piv_hit = Some((pos, u64::from(cf)));
                    break;
                }
            }
            let Some((pos, cf)) = piv_hit else { break };
            let (_, ref row_nf, ref row_u) = echelon[pos];
            let neg_cf = negm(cf, p);
            let mut terms: Vec<(Mono, u64)> = cur_nf
                .monos
                .iter()
                .zip(&cur_nf.coefs)
                .map(|(&m, &c)| (m, u64::from(c)))
                .collect();
            for (&rm, &rcf) in row_nf.monos.iter().zip(&row_nf.coefs) {
                terms.push((rm, mulm(neg_cf, u64::from(rcf), p)));
            }
            cur_nf = RPoly::from_terms(fp, terms);
            cur_u = cur_u.sub(&row_u.scale(cf));
        }
        if cur_nf.is_empty() {
            return cur_u.monic();
        }
        let inv_lc = invm(u64::from(cur_nf.coefs[0]), p);
        let norm_terms: Vec<(Mono, u64)> = cur_nf
            .monos
            .iter()
            .zip(&cur_nf.coefs)
            .map(|(&m, &c)| (m, mulm(u64::from(c), inv_lc, p)))
            .collect();
        let norm_nf = RPoly::from_terms(fp, norm_terms);
        let lead = norm_nf.monos[0];
        echelon.push((lead, norm_nf, cur_u.scale(inv_lc)));
    }
    UPolyFp::x(p)
}

fn specialize_free_var(p: u64, gens: &[RPoly], k: usize, val: u64) -> Option<Vec<RPoly>> {
    let fp = Fp::new(p);
    let mut out = Vec::with_capacity(gens.len());
    for g in gens {
        let mut terms = Vec::with_capacity(g.monos.len());
        for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
            let mut ff = free_of(mo);
            let e = ff[k];
            if e > 0 {
                ff[k] = 0;
                let pw = if e == 1 {
                    val % p
                } else {
                    powm(val, u64::from(e), p)
                };
                let c = mulm(u64::from(cf), pw, p);
                if c != 0 {
                    terms.push((mono(0, ff), c));
                }
            } else {
                terms.push((mo, u64::from(cf)));
            }
        }
        let rp = RPoly::from_terms(fp, terms);
        if rp.is_unit() {
            return None;
        }
        if !rp.is_empty() {
            out.push(rp);
        }
    }
    Some(out)
}

fn has_fp_free_solution(p: u64, n_free: usize, mut free_gens: Vec<RPoly>) -> bool {
    if free_gens.iter().any(RPoly::is_unit) {
        return false;
    }
    if free_gens.is_empty() {
        return true;
    }

    // 1. Fast Gauss-Jordan on linear free generators (resolves qdim <= 1 fibers in < 1 us).
    let mut rows: Vec<[u64; MAX_FREE + 1]> = Vec::new();
    for g in &free_gens {
        if g.monos.iter().all(|&mo| {
            free_of(mo)[..n_free]
                .iter()
                .map(|&x| u32::from(x))
                .sum::<u32>()
                <= 1
        }) {
            let mut row = [0u64; MAX_FREE + 1];
            for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                let ff = free_of(mo);
                if let Some(k) = (0..n_free).find(|&idx| ff[idx] == 1) {
                    row[k] = addm(row[k], u64::from(cf), p);
                } else {
                    row[n_free] = subm(row[n_free], u64::from(cf), p);
                }
            }
            rows.push(row);
        }
    }
    if !rows.is_empty() {
        let mut r = 0usize;
        let mut piv_cols = Vec::with_capacity(n_free);
        for col in 0..n_free {
            if let Some(piv) = (r..rows.len()).find(|&i| rows[i][col] != 0) {
                rows.swap(r, piv);
                let inv = invm(rows[r][col], p);
                for slot in &mut rows[r][col..=n_free] {
                    *slot = mulm(*slot, inv, p);
                }
                let prow = rows[r];
                for (i, row) in rows.iter_mut().enumerate() {
                    if i != r && row[col] != 0 {
                        let factor = row[col];
                        for (slot, &pv) in row[col..=n_free].iter_mut().zip(&prow[col..=n_free]) {
                            *slot = subm(*slot, mulm(factor, pv, p), p);
                        }
                    }
                }
                piv_cols.push((r, col));
                r += 1;
            }
        }
        if rows[r..].iter().any(|row| row[n_free] != 0) {
            return false;
        }
        if r == n_free {
            let free_ring = TowerRing::new(p, Vec::new(), n_free);
            let mut cand = vec![0u64; n_free];
            for &(ri, col) in &piv_cols {
                cand[col] = rows[ri][n_free];
            }
            return free_gens.iter().all(|g| free_ring.eval(g, &cand) == 0);
        }
        for &(ri, col) in &piv_cols {
            if (0..n_free).all(|c| c == col || rows[ri][c] == 0) {
                let Some(ng) = specialize_free_var(p, &free_gens, col, rows[ri][n_free]) else {
                    return false;
                };
                free_gens = ng;
            }
        }
        if free_gens.is_empty() {
            return true;
        }
    }

    // 2. Peel any univariate polynomial in a remaining free variable (e.g. quadratic cherry S_3).
    let mut best_uni: Option<(usize, usize, UPolyFp)> = None;
    for g in &free_gens {
        let mut used_mask = 0u32;
        let mut max_deg = 0usize;
        for &mo in &g.monos {
            let ff = free_of(mo);
            for (k, &ek) in ff[..n_free].iter().enumerate() {
                if ek > 0 {
                    used_mask |= 1u32 << k;
                    max_deg = max_deg.max(ek as usize);
                }
            }
        }
        if used_mask.count_ones() == 1 {
            let k = used_mask.trailing_zeros() as usize;
            if best_uni.as_ref().is_none_or(|b| max_deg < b.1) {
                let mut c = vec![0u64; max_deg + 1];
                for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                    let ek = free_of(mo)[k] as usize;
                    c[ek] = addm(c[ek], u64::from(cf), p);
                }
                let mut up = UPolyFp { p, c };
                up.trim();
                best_uni = Some((k, max_deg, up));
            }
        }
    }
    if let Some((k, _, up)) = best_uni {
        for val in up.roots_fp() {
            if let Some(ng) = specialize_free_var(p, &free_gens, k, val) {
                if has_fp_free_solution(p, n_free, ng) {
                    return true;
                }
            }
        }
        return false;
    }

    // 3. Stack-allocated degree-<=4 Macaulay refutation for n_free <= 3 (35 columns,
    //    constant '1' at column 34): Bezout regularity of 4 quadrics in 3 vars is 4,
    //    so degree <= 4 rejects 100% of inconsistent leaves in ~5 us without F4.
    if n_free <= 3 {
        let mut idx4 = [[[35usize; 5]; 5]; 5];
        let mut shifts = Vec::with_capacity(20);
        let mut cnt = 0usize;
        for d in (0..=4usize).rev() {
            for e0 in (0..=d).rev() {
                for e1 in (0..=(d - e0)).rev() {
                    let e2 = d - e0 - e1;
                    idx4[e0][e1][e2] = cnt;
                    cnt += 1;
                }
            }
        }
        debug_assert_eq!(cnt, 35);
        for d in 0..=3u8 {
            for e0 in 0..=d {
                for e1 in 0..=(d - e0) {
                    let e2 = d - e0 - e1;
                    shifts.push([e0, e1, e2]);
                }
            }
        }

        let mut pivs: [Option<[u64; 35]>; 35] = [None; 35];
        let push_mac_row = |mut row: [u64; 35], pivs: &mut [Option<[u64; 35]>; 35]| -> bool {
            for c in 0..35 {
                let v = row[c] % p;
                row[c] = v;
                if v == 0 {
                    continue;
                }
                if let Some(ref prow) = pivs[c] {
                    for k in c..35 {
                        if prow[k] != 0 {
                            row[k] = subm(row[k], mulm(v, prow[k], p), p);
                        }
                    }
                } else {
                    if c == 34 {
                        return true;
                    }
                    let inv = invm(v, p);
                    for slot in &mut row[c..35] {
                        *slot = mulm(*slot, inv, p);
                    }
                    pivs[c] = Some(row);
                    return false;
                }
            }
            false
        };

        for g in &free_gens {
            let gdeg: u8 = g
                .monos
                .iter()
                .map(|&mo| free_of(mo)[..n_free].iter().sum::<u8>())
                .max()
                .unwrap_or(0);
            if gdeg > 4 {
                continue;
            }
            for sh in &shifts {
                if (n_free < 3 && sh[2] > 0) || (n_free < 2 && sh[1] > 0) {
                    continue;
                }
                let sdeg = sh[0] + sh[1] + sh[2];
                if gdeg + sdeg > 4 {
                    continue;
                }
                let mut row = [0u64; 35];
                for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                    let ff = free_of(mo);
                    let e0 = (ff[0] + sh[0]) as usize;
                    let e1 = (if n_free >= 2 { ff[1] } else { 0 } + sh[1]) as usize;
                    let e2 = (if n_free >= 3 { ff[2] } else { 0 } + sh[2]) as usize;
                    let col = idx4[e0][e1][e2];
                    row[col] = addm(row[col], u64::from(cf), p);
                }
                if push_mac_row(row, &mut pivs) {
                    return false;
                }
            }
        }
    }

    // 4. Fallback for genuinely multivariate nonlinear free ideals.
    let free_ring = TowerRing::new(p, Vec::new(), n_free);
    let rep = f4_tower(&free_gens, &free_ring, &TowerF4Options::new(64));
    if rep.inconsistent {
        return false;
    }
    fn solve_rec(ring: &TowerRing, gb: Vec<RPoly>, rem_free: usize) -> bool {
        if rem_free == 0 {
            return true;
        }
        let k = rem_free - 1;
        let p = ring.p;
        let fp = Fp::new(p);
        let mpol = minpoly_in_free_gb(p, &gb, k);
        for val in mpol.roots_fp() {
            let mut f_ex = [0u8; MAX_FREE];
            f_ex[k] = 1;
            let mut aug = gb.clone();
            aug.push(RPoly::from_terms(
                fp,
                vec![(mono(0, f_ex), 1), (ONE, negm(val, p))],
            ));
            let rep = f4_tower(&aug, ring, &TowerF4Options::new(64));
            if !rep.inconsistent && solve_rec(ring, rep.basis, k) {
                return true;
            }
        }
        false
    }
    solve_rec(&free_ring, rep.basis, n_free)
}

/// Lift an $m$-tuple of leaf abscissae `xs` to all signed curve point tuples
/// `[P_0, ..., P_{m-1}]` on `curve` satisfying $\sum_{i=0}^{m-1} P_i = R$.
pub fn lift_xs_to_curve_sums(
    curve: &RootSlopeCurve,
    xs: &[u64],
    r_pt: CurvePt,
) -> Vec<Vec<CurvePt>> {
    let mut lifts = Vec::with_capacity(xs.len());
    for &x in xs {
        let ls = curve.lifts(x);
        if ls.is_empty() {
            return Vec::new();
        }
        lifts.push(ls);
    }
    let mut out = Vec::new();
    let mut cur = Vec::with_capacity(xs.len());
    fn walk(
        idx: usize,
        lifts: &[Vec<CurvePt>],
        curve: &RootSlopeCurve,
        r_pt: CurvePt,
        cur: &mut Vec<CurvePt>,
        out: &mut Vec<Vec<CurvePt>>,
    ) {
        if idx == lifts.len() {
            if curve.sum(cur) == r_pt {
                out.push(cur.clone());
            }
            return;
        }
        for &pt in &lifts[idx] {
            cur.push(pt);
            walk(idx + 1, lifts, curve, r_pt, cur, out);
            cur.pop();
        }
    }
    walk(0, &lifts, curve, r_pt, &mut cur, &mut out);
    out.sort();
    out.dedup();
    out
}

/// Witness extraction and soundness audit result for a solved PKM system.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PkmSatVerification {
    pub basis_vanishes_on_planted: bool,
    pub extracted_root_count: usize,
    pub unsound_root_count: usize,
    pub curve_witnesses: Vec<Vec<CurvePt>>,
    pub planted_witness_recovered: bool,
}

/// Extract all $\mathbb{F}_p$-rational Kummer leaf solutions from a [`TowerRing`] Gröbner basis
/// and verify every root lifts to a valid signed curve sum $\sum_{i=1}^m s_i P_i = R$.
#[allow(clippy::too_many_arguments)]
pub fn verify_r2_sat_on_curve(
    ring: &TowerRing,
    basis: &[RPoly],
    m: usize,
    t: usize,
    curve: &RootSlopeCurve,
    g: u64,
    v_set: &BTreeSet<u64>,
    r_pt: CurvePt,
    planted_r2_vec: Option<&[u64]>,
    planted_pts: Option<&[CurvePt]>,
) -> PkmSatVerification {
    let p = ring.p;
    let fp = Fp::new(p);
    let basis_ok = planted_r2_vec.is_none_or(|pv| basis.iter().all(|b| ring.eval(b, pv) == 0));

    let unit_basis: Vec<RPoly> = basis
        .iter()
        .filter(|b| !b.is_empty())
        .map(|b| {
            let terms: Vec<(Mono, u64)> = b
                .monos
                .iter()
                .zip(&b.coefs)
                .map(|(&mo, &c)| (mono(mask_of(mo), free_of(mo)), u64::from(c)))
                .collect();
            RPoly::from_terms(fp, terms)
        })
        .collect();

    if unit_basis.iter().any(RPoly::is_unit) {
        return PkmSatVerification {
            basis_vanishes_on_planted: false,
            ..Default::default()
        };
    }

    let n_t = ring.n_tower();
    let mut fixed: Vec<Option<u64>> = vec![None; n_t];
    let mut tower_sols: Vec<Vec<u64>> = Vec::new();

    fn specialize_r2_var(p: u64, basis: &[RPoly], var: usize, val: u64) -> Option<Vec<RPoly>> {
        let fp = Fp::new(p);
        let bit = 1u64 << var;
        let mut out = Vec::with_capacity(basis.len());
        for g in basis {
            let mut terms = Vec::with_capacity(g.monos.len());
            for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                let msk = mask_of(mo);
                if (msk & bit) != 0 {
                    let c = mulm(u64::from(cf), val, p);
                    if c != 0 {
                        terms.push((mono(msk & !bit, free_of(mo)), c));
                    }
                } else {
                    terms.push((mo, u64::from(cf)));
                }
            }
            let rp = RPoly::from_terms(fp, terms);
            if rp.is_unit() {
                return None;
            }
            if !rp.is_empty() {
                out.push(rp);
            }
        }
        Some(out)
    }

    fn dfs_r2(
        ring: &TowerRing,
        mut cur_basis: Vec<RPoly>,
        fixed: &mut [Option<u64>],
        sols: &mut Vec<Vec<u64>>,
    ) {
        if sols.len() >= 512 {
            return;
        }
        let p = ring.p;
        let n_t = ring.n_tower();

        loop {
            let mut unit_hit = None;
            for g in &cur_basis {
                if g.monos.is_empty() || g.monos.len() > 2 {
                    continue;
                }
                if g.monos
                    .iter()
                    .all(|&mo| free_of(mo) == [0; MAX_FREE] && mask_of(mo).count_ones() <= 1)
                {
                    let msk = mask_of(g.monos[0]);
                    if msk.count_ones() == 1 {
                        let j = msk.trailing_zeros() as usize;
                        if fixed[j].is_none() {
                            let c1 = u64::from(g.coefs[0]);
                            let c0 = if g.monos.len() == 2 && g.monos[1] == ONE {
                                u64::from(g.coefs[1])
                            } else if g.monos.len() == 1 {
                                0
                            } else {
                                continue;
                            };
                            unit_hit = Some((j, mulm(negm(c0, p), invm(c1, p), p)));
                            break;
                        }
                    }
                }
            }
            let Some((j, val)) = unit_hit else { break };
            let r = ring.rules[j];
            if let Some(rhs) = match r.next {
                Some(nx) => fixed[nx as usize],
                None => Some(r.d),
            } {
                if mulm(val, val, p) != rhs {
                    return;
                }
            }
            fixed[j] = Some(val);
            let Some(nb) = specialize_r2_var(p, &cur_basis, j, val) else {
                return;
            };
            cur_basis = nb;
        }

        let Some(j) = (0..n_t).rev().find(|&j| fixed[j].is_none()) else {
            let tw_vals: Vec<u64> = fixed.iter().map(|x| x.unwrap()).collect();
            let rules_ok = (0..n_t).all(|idx| {
                let r = ring.rules[idx];
                let rhs = match r.next {
                    Some(nx) => tw_vals[nx as usize],
                    None => r.d,
                };
                mulm(tw_vals[idx], tw_vals[idx], p) == rhs
            });
            if !rules_ok {
                return;
            }
            if ring.n_free == 0 || has_fp_free_solution(p, ring.n_free, cur_basis) {
                sols.push(tw_vals);
            }
            return;
        };

        let r = ring.rules[j];
        let rhs = match r.next {
            Some(nx) => fixed[nx as usize].expect("higher Kummer level fixed"),
            None => r.d,
        };
        let Some(rt) = sqrtm(rhs, p) else {
            return;
        };
        let cands = if rt == 0 { vec![0] } else { vec![rt, p - rt] };
        for val in cands {
            let Some(nb) = specialize_r2_var(p, &cur_basis, j, val) else {
                continue;
            };
            let mut nf = fixed.to_vec();
            nf[j] = Some(val);
            dfs_r2(ring, nb, &mut nf, sols);
        }
    }

    dfs_r2(ring, unit_basis, &mut fixed, &mut tower_sols);

    let mut extracted = 0usize;
    let mut unsound = 0usize;
    let mut curve_witnesses = Vec::new();
    for tw in &tower_sols {
        let xs: Vec<u64> = (0..m).map(|i| mulm(g, tw[i * t], p)).collect();
        extracted += 1;
        if !xs.iter().all(|x| v_set.contains(x)) {
            unsound += 1;
            continue;
        }
        let wits = lift_xs_to_curve_sums(curve, &xs, r_pt);
        if wits.is_empty() {
            let has_repeated_twist = xs
                .iter()
                .any(|&x| curve.lifts(x).is_empty() && xs.iter().filter(|&&y| y == x).count() >= 2);
            if !has_repeated_twist {
                unsound += 1;
            }
        } else {
            curve_witnesses.extend(wits);
        }
    }
    curve_witnesses.sort();
    curve_witnesses.dedup();
    let planted_hit = planted_pts.is_none_or(|pp| curve_witnesses.iter().any(|w| w == pp));

    PkmSatVerification {
        basis_vanishes_on_planted: basis_ok,
        extracted_root_count: extracted,
        unsound_root_count: unsound,
        planted_witness_recovered: basis_ok
            && planted_hit
            && !curve_witnesses.is_empty()
            && unsound == 0,
        curve_witnesses,
    }
}

/// Extract all $\mathbb{F}_p$-rational Kummer leaf solutions from a mixed Radix-4/2
/// [`RadixRing`] Gröbner basis and verify every root lifts to a valid signed curve sum
/// $\sum_{i=1}^m s_i P_i = R$.
#[allow(clippy::too_many_arguments)]
pub fn verify_r4_sat_on_curve(
    ring: &RadixRing,
    basis: &[XPoly],
    m: usize,
    levels_per_leaf: usize,
    curve: &RootSlopeCurve,
    g: u64,
    v_set: &BTreeSet<u64>,
    r_pt: CurvePt,
    planted_r4_vec: Option<&[u64]>,
    planted_pts: Option<&[CurvePt]>,
) -> PkmSatVerification {
    let p = ring.p;
    let fp = Fp::new(p);
    let basis_ok = planted_r4_vec.is_none_or(|pv| basis.iter().all(|b| ring.eval(b, pv) == 0));

    let unit_basis: Vec<XPoly> = basis
        .iter()
        .filter(|b| !b.is_empty())
        .map(|b| {
            let terms: Vec<(XMono, u64)> = b
                .monos
                .iter()
                .zip(&b.coefs)
                .map(|(&mo, &c)| (x_mono(x_tw(mo), x_free(mo)), u64::from(c)))
                .collect();
            XPoly::from_terms(fp, terms)
        })
        .collect();

    if unit_basis.iter().any(XPoly::is_unit) {
        return PkmSatVerification {
            basis_vanishes_on_planted: false,
            ..Default::default()
        };
    }

    let n_t = ring.n_tower();
    let mut fixed: Vec<Option<u64>> = vec![None; n_t];
    let mut tower_sols: Vec<Vec<u64>> = Vec::new();

    fn specialize_r4_var(p: u64, basis: &[XPoly], var: usize, val: u64) -> Option<Vec<XPoly>> {
        let fp = Fp::new(p);
        let shift = 2 * var;
        let lane_mask = 3u128 << shift;
        let val2 = mulm(val, val, p);
        let val3 = mulm(val2, val, p);
        let pws = [1u64, val % p, val2, val3];
        let mut out = Vec::with_capacity(basis.len());
        for g in basis {
            let mut terms = Vec::with_capacity(g.monos.len());
            for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                let tw = x_tw(mo);
                let e = ((tw >> shift) & 3) as usize;
                if e != 0 {
                    let c = mulm(u64::from(cf), pws[e], p);
                    if c != 0 {
                        terms.push((x_mono(tw & !lane_mask, x_free(mo)), c));
                    }
                } else {
                    terms.push((mo, u64::from(cf)));
                }
            }
            let xp = XPoly::from_terms(fp, terms);
            if xp.is_unit() {
                return None;
            }
            if !xp.is_empty() {
                out.push(xp);
            }
        }
        Some(out)
    }

    fn dfs_r4(
        ring: &RadixRing,
        mut cur_basis: Vec<XPoly>,
        fixed: &mut [Option<u64>],
        sols: &mut Vec<Vec<u64>>,
    ) {
        if sols.len() >= 512 {
            return;
        }
        let p = ring.p;
        let fp = Fp::new(p);
        let n_t = ring.n_tower();

        loop {
            let mut unit_hit = None;
            for g in &cur_basis {
                if g.monos.is_empty() || g.monos.len() > 2 {
                    continue;
                }
                let mo0 = g.monos[0];
                if x_free(mo0) != [0; MAX_XFREE] {
                    continue;
                }
                let tw0 = x_tw(mo0);
                if tw0 != 0 && (tw0 & (tw0 - 1)) == 0 {
                    let bit = tw0.trailing_zeros() as usize;
                    if bit.is_multiple_of(2) {
                        let j = bit / 2;
                        if j < n_t && fixed[j].is_none() {
                            let c1 = u64::from(g.coefs[0]);
                            let c0 = if g.monos.len() == 2 && g.monos[1] == X_ONE {
                                u64::from(g.coefs[1])
                            } else if g.monos.len() == 1 {
                                0
                            } else {
                                continue;
                            };
                            unit_hit = Some((j, mulm(negm(c0, p), invm(c1, p), p)));
                            break;
                        }
                    }
                }
            }
            let Some((j, val)) = unit_hit else { break };
            let r = &ring.rules[j];
            if let Some(rhs) = match r.next {
                Some(nx) => fixed[nx as usize],
                None => Some(r.c[0]),
            } {
                if powm(val, u64::from(r.radix), p) != rhs {
                    return;
                }
            }
            fixed[j] = Some(val);
            let Some(nb) = specialize_r4_var(p, &cur_basis, j, val) else {
                return;
            };
            cur_basis = nb;
        }

        let Some(j) = (0..n_t).rev().find(|&j| fixed[j].is_none()) else {
            let tw_vals: Vec<u64> = fixed.iter().map(|x| x.unwrap()).collect();
            let rules_ok = (0..n_t).all(|idx| {
                let r = &ring.rules[idx];
                let rhs = match r.next {
                    Some(nx) => tw_vals[nx as usize],
                    None => r.c[0],
                };
                powm(tw_vals[idx], u64::from(r.radix), p) == rhs
            });
            if !rules_ok {
                return;
            }
            if ring.n_free == 0 {
                sols.push(tw_vals);
                return;
            }
            let free_gens: Vec<RPoly> = cur_basis
                .iter()
                .filter_map(|g| {
                    let terms: Vec<(Mono, u64)> = g
                        .monos
                        .iter()
                        .zip(&g.coefs)
                        .map(|(&mo, &cf)| {
                            let xf = x_free(mo);
                            let mut ff = [0u8; MAX_FREE];
                            for k in 0..ring.n_free {
                                ff[k] = xf[k];
                            }
                            (mono(0, ff), u64::from(cf))
                        })
                        .collect();
                    let rp = RPoly::from_terms(fp, terms);
                    (!rp.is_empty()).then_some(rp)
                })
                .collect();
            if has_fp_free_solution(p, ring.n_free, free_gens) {
                sols.push(tw_vals);
            }
            return;
        };

        let r = &ring.rules[j];
        let rhs = match r.next {
            Some(nx) => fixed[nx as usize].expect("higher radix level fixed"),
            None => r.c[0],
        };
        let mut cands = Vec::new();
        if r.radix == 2 {
            if let Some(s1) = sqrtm(rhs, p) {
                cands.push(s1);
                if s1 != 0 {
                    cands.push(p - s1);
                }
            }
        } else if r.radix == 4 {
            if let Some(s1) = sqrtm(rhs, p) {
                let sqs = if s1 == 0 { vec![0] } else { vec![s1, p - s1] };
                for sq in sqs {
                    if let Some(r4) = sqrtm(sq, p) {
                        cands.push(r4);
                        if r4 != 0 {
                            cands.push(p - r4);
                        }
                    }
                }
            }
        }
        cands.sort_unstable();
        cands.dedup();
        for val in cands {
            let Some(nb) = specialize_r4_var(p, &cur_basis, j, val) else {
                continue;
            };
            let mut nf = fixed.to_vec();
            nf[j] = Some(val);
            dfs_r4(ring, nb, &mut nf, sols);
        }
    }

    dfs_r4(ring, unit_basis, &mut fixed, &mut tower_sols);

    let mut extracted = 0usize;
    let mut unsound = 0usize;
    let mut curve_witnesses = Vec::new();
    for tw in &tower_sols {
        let xs: Vec<u64> = (0..m)
            .map(|i| mulm(g, tw[i * levels_per_leaf], p))
            .collect();
        extracted += 1;
        if !xs.iter().all(|x| v_set.contains(x)) {
            unsound += 1;
            continue;
        }
        let wits = lift_xs_to_curve_sums(curve, &xs, r_pt);
        if wits.is_empty() {
            let has_repeated_twist = xs
                .iter()
                .any(|&x| curve.lifts(x).is_empty() && xs.iter().filter(|&&y| y == x).count() >= 2);
            if !has_repeated_twist {
                unsound += 1;
            }
        } else {
            curve_witnesses.extend(wits);
        }
    }
    curve_witnesses.sort();
    curve_witnesses.dedup();
    let planted_hit = planted_pts.is_none_or(|pp| curve_witnesses.iter().any(|w| w == pp));

    PkmSatVerification {
        basis_vanishes_on_planted: basis_ok,
        extracted_root_count: extracted,
        unsound_root_count: unsound,
        planted_witness_recovered: basis_ok
            && planted_hit
            && !curve_witnesses.is_empty()
            && unsound == 0,
        curve_witnesses,
    }
}

/// Solve a [`BuiltPkmR2System`] with [`f4_tower`] under `weighted` (`wp_full` vs unit DRL).
pub fn solve_pkm_r2_system(
    sys: &BuiltPkmR2System,
    weighted: bool,
    max_degree: u32,
) -> TowerF4Report {
    let mut opts = TowerF4Options::new(max_degree.min(MAX_DEGREE));
    if weighted {
        opts = opts.with_weights(sys.wp_weights);
    }
    f4_tower(&sys.polys, &sys.ring, &opts)
}

/// Solve a [`BuiltPkmR4System`] with [`f4_radix`] under `weighted` (`mixed_radix4_2` vs unit DRL).
pub fn solve_pkm_r4_system(
    sys: &BuiltPkmR4System,
    weighted: bool,
    max_degree: u32,
) -> RadixF4Report {
    let mut opts = TowerF4Options::new(max_degree.min(MAX_DEGREE));
    if weighted {
        opts = opts.with_weights(sys.wp_weights);
    }
    f4_radix(&sys.polys, &sys.ring, &opts)
}

// ── Unit Tests ────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    fn find_planted_kummer_tuple(
        curve: &RootSlopeCurve,
        v_set: &BTreeSet<u64>,
        m: usize,
    ) -> (Vec<CurvePt>, CurvePt) {
        let lifts: Vec<CurvePt> = v_set
            .iter()
            .filter_map(|&x| {
                curve
                    .lifts(x)
                    .into_iter()
                    .find(|&pt| matches!(pt, CurvePt::Affine(_, y) if y != 0))
            })
            .collect();
        assert!(
            lifts.len() >= 4,
            "expected at least 4 lifted curve points in Kummer coset, got {}",
            lifts.len()
        );

        // Pick m points (with distinct abscissae when lifts.len() >= m, or distinct signed pairs at (6, 2))
        // such that all pairwise/triple partial sums and total sum R = (x_R, y_R) are affine with y_R != 0.
        for shift in 0..lifts.len() {
            for sign_mask in 0..(1u64 << m) {
                let mut pts = Vec::with_capacity(m);
                for i in 0..m {
                    let base = lifts[(shift + i) % lifts.len()];
                    let pt = if ((sign_mask >> i) & 1) == 1 {
                        curve.neg(base)
                    } else {
                        base
                    };
                    pts.push(pt);
                }
                let r_pt = curve.sum(&pts);
                let CurvePt::Affine(xr, yr) = r_pt else {
                    continue;
                };
                if yr == 0
                    || pts
                        .iter()
                        .any(|&pt| pt == CurvePt::Affine(xr, yr) || pt == curve.neg(r_pt))
                {
                    continue;
                }
                // Check intermediate partial sums for CH, BAL, and S4_3plus3 are non-identity.
                let mut ok = true;
                let mut pref = CurvePt::Infinity;
                for &q in &pts {
                    pref = curve.add(pref, q);
                    if pref == CurvePt::Infinity {
                        ok = false;
                        break;
                    }
                }
                for ch in pts.chunks(2) {
                    if ch.len() == 2 && curve.add(ch[0], ch[1]) == CurvePt::Infinity {
                        ok = false;
                    }
                }
                if m == 6 {
                    let s_l = curve.add(curve.add(pts[0], pts[1]), pts[2]);
                    let s_r = curve.add(curve.add(pts[3], pts[4]), pts[5]);
                    if s_l == CurvePt::Infinity
                        || s_r == CurvePt::Infinity
                        || pts[0] == curve.neg(pts[1])
                        || pts[3] == curve.neg(pts[4])
                    {
                        ok = false;
                    }
                }
                if ok {
                    return (pts, r_pt);
                }
            }
        }
        panic!("failed to construct non-degenerate planted Kummer {m}-tuple");
    }

    fn find_unplanted_target(curve: &RootSlopeCurve, v_set: &BTreeSet<u64>, m: usize) -> CurvePt {
        let mut lifts = Vec::new();
        for &x in v_set {
            lifts.extend(curve.lifts(x));
        }
        let mut reachable = BTreeSet::new();
        fn enum_sums(
            idx: usize,
            rem: usize,
            lifts: &[CurvePt],
            curve: &RootSlopeCurve,
            acc: CurvePt,
            out: &mut BTreeSet<CurvePt>,
        ) {
            if rem == 0 {
                out.insert(acc);
                return;
            }
            for i in idx..lifts.len() {
                enum_sums(i, rem - 1, lifts, curve, curve.add(acc, lifts[i]), out);
            }
        }
        enum_sums(0, m, &lifts, curve, CurvePt::Infinity, &mut reachable);

        for x in 1..curve.p {
            for pt in curve.lifts(x) {
                if let CurvePt::Affine(_, y) = pt {
                    if y != 0 && !reachable.contains(&pt) {
                        return pt;
                    }
                }
            }
        }
        panic!("failed to find unplanted target");
    }

    #[test]
    fn root_slope_polynomial_identity() {
        let p = 65537u64;
        // 1. Generic curve (a != 0, b != 0), 2. j = 0 (a = 0), 3. j = 1728 (b = 0).
        for &(a, b) in &[(p - 3, 5u64), (0u64, 7u64), (p - 2, 0u64)] {
            let curve = RootSlopeCurve::new(p, a, b);
            let mut checked = 0usize;
            for x in 1..40u64 {
                for pt in curve.lifts(x) {
                    if let CurvePt::Affine(xr, yr) = pt {
                        if yr != 0 {
                            assert!(
                                verify_root_slope_s3_identity(&curve, xr, yr),
                                "RootSlopeQuad identity failed at (a={a}, b={b}, x_R={xr}, y_R={yr})"
                            );
                            checked += 1;
                        }
                    }
                }
            }
            assert!(checked >= 10);
        }
    }

    #[test]
    fn mixed_radix4_2_even_and_odd_heights() {
        let p = 65537u64;
        // Even t = 4 -> 2 pure Radix-4 levels [1, 4] per block.
        let (ring_even, w_even, lvls_even) = kummer_mixed_radix4_ring(p, 4, 4, 3);
        assert_eq!(lvls_even, 2);
        assert_eq!(ring_even.n_tower(), 8);
        assert_eq!(ring_even.tower_size(), 1u128 << 16);
        assert_eq!(w_even.weight(0), 1);
        assert_eq!(w_even.weight(1), 4);

        // Odd t = 3 -> [4, 2] mixed levels with weights [1, 4] per block.
        let (ring_odd, w_odd, lvls_odd) = kummer_mixed_radix4_ring(p, 4, 3, 3);
        assert_eq!(lvls_odd, 2);
        assert_eq!(ring_odd.rules[0].radix, 4);
        assert_eq!(ring_odd.rules[1].radix, 2);
        assert_eq!(ring_odd.tower_size(), 1u128 << 12);
        assert_eq!(w_odd.weight(0), 1);
        assert_eq!(w_odd.weight(1), 4);

        // Max capacity check: 4 blocks x 9 levels (t = 17 odd or t = 18 even) = 36 == MAX_XTOWER.
        let w_max = mixed_radix4_2(4, 17);
        assert_eq!(w_max.weight(8), 1u32 << 16);
    }

    #[test]
    fn degree_drop_and_witness_m3_t3() {
        let p = 12289u64; // 3 * 2^12 + 1
        let curve = RootSlopeCurve::new(p, p - 3, 5);

        let g3 = 7u64;
        let v3 = kummer_coset(p, 3, g3);
        let (pts3, r3) = find_planted_kummer_tuple(&curve, &v3, 3);
        let CurvePt::Affine(xr3, yr3) = r3 else {
            unreachable!()
        };
        let sys_bal_33 = build_pkm_r2_system(PkmTopology::Bal, 3, 3, &curve, g3, xr3, yr3);
        let sys_rs_33 =
            build_pkm_r2_system(PkmTopology::BalRootSlopeQuad, 3, 3, &curve, g3, xr3, yr3);
        let rep_bal_33 = solve_pkm_r2_system(&sys_bal_33, false, 6);
        let rep_rs_33 = solve_pkm_r2_system(&sys_rs_33, false, 5);
        assert!(!rep_bal_33.inconsistent && !rep_rs_33.inconsistent);
        assert_eq!(rep_bal_33.solving_degree_max, 6);
        assert_eq!(rep_rs_33.solving_degree_max, 5);

        let (pvec_33, _) = compute_planted_witness_vectors(
            PkmTopology::BalRootSlopeQuad,
            &curve,
            3,
            g3,
            &pts3,
            r3,
            None,
        )
        .expect("planted vector (3,3)");
        let ver_33 = verify_r2_sat_on_curve(
            &sys_rs_33.ring,
            &rep_rs_33.basis,
            3,
            3,
            &curve,
            g3,
            &v3,
            r3,
            Some(&pvec_33),
            Some(&pts3),
        );
        assert!(ver_33.planted_witness_recovered);
        assert_eq!(ver_33.unsound_root_count, 0);
    }

    #[test]
    fn degree_drop_and_witness_m4_t2() {
        let p = 12289u64;
        let curve = RootSlopeCurve::new(p, p - 3, 5);

        let g4 = (2..200u64)
            .find(|&cand| {
                let vc = kummer_coset(p, 2, cand);
                vc.iter().filter(|&&x| !curve.lifts(x).is_empty()).count() == 4
            })
            .expect("coset with 4 curve lifts");
        let v4 = kummer_coset(p, 2, g4);
        let (pts4, r4) = find_planted_kummer_tuple(&curve, &v4, 4);
        let CurvePt::Affine(xr4, yr4) = r4 else {
            unreachable!()
        };

        let sys_bal_42 = build_pkm_r2_system(PkmTopology::Bal, 4, 2, &curve, g4, xr4, yr4);
        let sys_rs_42 =
            build_pkm_r2_system(PkmTopology::BalRootSlopeQuad, 4, 2, &curve, g4, xr4, yr4);
        assert_eq!(sys_rs_42.ring.n_free, 3); // fits MAX_XFREE = 4
        let rep_bal_42 = solve_pkm_r2_system(&sys_bal_42, false, 6);
        let rep_rs_42 = solve_pkm_r2_system(&sys_rs_42, false, 5);
        assert_eq!(rep_bal_42.solving_degree_max, 6);
        assert_eq!(rep_rs_42.solving_degree_max, 5);

        let (pvec_42, _) = compute_planted_witness_vectors(
            PkmTopology::BalRootSlopeQuad,
            &curve,
            2,
            g4,
            &pts4,
            r4,
            None,
        )
        .expect("planted vector (4,2)");
        let ver_42 = verify_r2_sat_on_curve(
            &sys_rs_42.ring,
            &rep_rs_42.basis,
            4,
            2,
            &curve,
            g4,
            &v4,
            r4,
            Some(&pvec_42),
            Some(&pts4),
        );
        assert!(ver_42.planted_witness_recovered);
        assert_eq!(ver_42.unsound_root_count, 0);

        let r4_un = find_unplanted_target(&curve, &v4, 4);
        let CurvePt::Affine(xru, yru) = r4_un else {
            unreachable!()
        };
        let sys_un_42 =
            build_pkm_r2_system(PkmTopology::BalRootSlopeQuad, 4, 2, &curve, g4, xru, yru);
        let rep_un_42 = solve_pkm_r2_system(&sys_un_42, false, 6);
        assert!(rep_un_42.inconsistent);
    }

    #[test]
    fn weighted_radix4_m4_t3_bal_d12() {
        let p = 12289u64;
        let curve = RootSlopeCurve::new(p, p - 3, 5);
        let g = (2..200u64)
            .find(|&cand| {
                let vc = kummer_coset(p, 3, cand);
                vc.iter().filter(|&&x| !curve.lifts(x).is_empty()).count() >= 6
            })
            .expect("coset for (4,3)");
        let v_set = kummer_coset(p, 3, g);
        let (_, r_pt) = find_planted_kummer_tuple(&curve, &v_set, 4);
        let CurvePt::Affine(xr, yr) = r_pt else {
            unreachable!()
        };

        let sys_bal =
            build_pkm_r4_system(PkmTopology::Bal, 4, 3, &curve, g, xr, yr).expect("BAL r4 (4,3)");
        let rep_bal = solve_pkm_r4_system(&sys_bal, true, 12);
        assert!(!rep_bal.inconsistent);
        assert_eq!(rep_bal.solving_degree_max, 12);
    }

    #[test]
    fn weighted_radix4_m4_t3_rootslope_d11_and_witness() {
        let p = 12289u64;
        let curve = RootSlopeCurve::new(p, p - 3, 5);
        let g = (2..200u64)
            .find(|&cand| {
                let vc = kummer_coset(p, 3, cand);
                vc.iter().filter(|&&x| !curve.lifts(x).is_empty()).count() >= 6
            })
            .expect("coset for (4,3)");
        let v_set = kummer_coset(p, 3, g);
        let (pts, r_pt) = find_planted_kummer_tuple(&curve, &v_set, 4);
        let CurvePt::Affine(xr, yr) = r_pt else {
            unreachable!()
        };

        let sys_rs = build_pkm_r4_system(PkmTopology::BalRootSlopeQuad, 4, 3, &curve, g, xr, yr)
            .expect("BAL_RootSlopeQuad r4 (4,3)");
        assert_eq!(sys_rs.ring.n_free, 3);
        let rep_rs = solve_pkm_r4_system(&sys_rs, true, 11);
        assert!(!rep_rs.inconsistent);
        assert_eq!(rep_rs.solving_degree_max, 11);

        let (_, pvec_r4_opt) = compute_planted_witness_vectors(
            PkmTopology::BalRootSlopeQuad,
            &curve,
            3,
            g,
            &pts,
            r_pt,
            Some(sys_rs.levels_per_leaf),
        )
        .expect("planted vector (4,3)");
        let pvec_r4 = pvec_r4_opt.expect("r4 vector");
        let ver = verify_r4_sat_on_curve(
            &sys_rs.ring,
            &rep_rs.basis,
            4,
            sys_rs.levels_per_leaf,
            &curve,
            g,
            &v_set,
            r_pt,
            Some(&pvec_r4),
            Some(&pts),
        );
        assert!(ver.planted_witness_recovered);
        assert_eq!(ver.unsound_root_count, 0);
    }

    #[test]
    fn bal_s4_3plus3_rootslope_m6_t2_witness_recovery() {
        let p = 12289u64;
        let curve = RootSlopeCurve::new(p, p - 3, 5);
        let g = (2..200u64)
            .find(|&cand| {
                let vc = kummer_coset(p, 2, cand);
                vc.iter().filter(|&&x| !curve.lifts(x).is_empty()).count() == 4
            })
            .expect("coset with 4 curve lifts for (6,2)");
        let v_set = kummer_coset(p, 2, g);
        let (pts, r_pt) = find_planted_kummer_tuple(&curve, &v_set, 6);
        let CurvePt::Affine(xr, yr) = r_pt else {
            unreachable!()
        };

        // Both BAL_S4_3plus3 (2 free vars) and BAL_S4_3plus3_RootSlope (3 free vars) fit MAX_XFREE = 4!
        let sys_r2 =
            build_pkm_r2_system(PkmTopology::BalS4_3Plus3RootSlope, 6, 2, &curve, g, xr, yr);
        let sys_r4 =
            build_pkm_r4_system(PkmTopology::BalS4_3Plus3RootSlope, 6, 2, &curve, g, xr, yr)
                .expect("BAL_S4_3plus3_RootSlope fits RadixRing MAX_XFREE = 4");
        assert_eq!(sys_r2.ring.n_free, 3);
        assert_eq!(sys_r4.ring.n_free, 3);

        let (pvec_r2, pvec_r4_opt) = compute_planted_witness_vectors(
            PkmTopology::BalS4_3Plus3RootSlope,
            &curve,
            2,
            g,
            &pts,
            r_pt,
            Some(sys_r4.levels_per_leaf),
        )
        .expect("planted (6,2) witness vectors");
        let pvec_r4 = pvec_r4_opt.unwrap();
        assert!(sys_r2
            .polys
            .iter()
            .all(|f| sys_r2.ring.eval(f, &pvec_r2) == 0));
        assert!(sys_r4
            .polys
            .iter()
            .all(|f| sys_r4.ring.eval(f, &pvec_r4) == 0));

        // End-to-end F4 Gröbner solve + full curve-witness recovery on a PKM top-level fiber
        // (fixing the binary top-level signs y_{i,1} in {+1, -1} of the 4 outer leaves keeps debug
        // unit-test runtime < 50 ms while exercising S_4 + S_4 + RootSlopeQuad F4 & curve lifting).
        let mut fiber_polys = sys_r2.polys.clone();
        for leaf in [0usize, 1, 3, 4] {
            let var = leaf * 2 + 1;
            let (next_polys, _) = sys_r2.ring.specialize_basis_at_var(
                &fiber_polys,
                var,
                pvec_r2[var],
                TowerWeights::UNIT,
            );
            fiber_polys = next_polys;
        }
        let rep = f4_tower(&fiber_polys, &sys_r2.ring, &TowerF4Options::new(6));
        assert!(!rep.inconsistent);
        let ver = verify_r2_sat_on_curve(
            &sys_r2.ring,
            &rep.basis,
            6,
            2,
            &curve,
            g,
            &v_set,
            r_pt,
            Some(&pvec_r2),
            Some(&pts),
        );
        assert!(ver.planted_witness_recovered);
        assert_eq!(ver.unsound_root_count, 0);
        for wit in &ver.curve_witnesses {
            assert_eq!(wit.len(), 6);
            assert_eq!(curve.sum(wit), r_pt);
        }
    }
}
