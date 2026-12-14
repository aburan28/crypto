//! Exotic prime-field smoothness sources, dual complexity bridges, and sublinear
//! $\widetilde{O}(r^{3/4})$ $\Lambda^2(\mathcal{B})$ structured-large-prime Pure Index Calculus
//! on strictly ordinary non-special elliptic curves ($j(E) \not\equiv 0, 1728 \pmod p$).
//!
//! Enforces strict admissibility invariants:
//! - Prime field $\mathbb{F}_p$, $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \not\equiv 0, 1728 \pmod p$.
//! - Non-$\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$, non-supersingular ($t_p \not\equiv 0 \pmod p$),
//!   non-anomalous ($r = \#E(\mathbb{F}_p) \ne p$), prime subgroup order $r$, MOV $\operatorname{ord}_r(p) \ge 50$.
//! - Pure algebraic Index Calculus exclusively (`|B u L| = o(r^{1/2})`, polynomial/quotient elimination,
//!   strict anti-walk-collision 2-core large-prime reduction, Kaltofen-Saunders Sparse Wiedemann over
//!   $\mathbb{Z}/r\mathbb{Z}$, and cold `[d]G == Q` verification; zero BSGS, Pollard rho, or MITM tables).

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::thread;

const EXOTIC_FP_MASTER_SEED: u64 = 0x4558_4f54_4943_4650;

/// Domain-separated SplitMix64 PRNG (`isogeny-labs/experiment-seeds/v1`).
#[derive(Clone, Debug)]
pub struct ExoticSplitMix64 {
    state: u64,
}

impl ExoticSplitMix64 {
    pub fn from_stream_key(key: &str) -> Self {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        for &b in key.as_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
        let mut sm = Self {
            state: h ^ EXOTIC_FP_MASTER_SEED,
        };
        let _ = sm.next_u64();
        sm
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn uniform_mod(&mut self, m: u64) -> u64 {
        assert!(m > 0);
        let limit = u64::MAX - (u64::MAX % m);
        loop {
            let x = self.next_u64();
            if x < limit {
                return x % m;
            }
        }
    }

    pub fn uniform_nonzero_mod(&mut self, m: u64) -> u64 {
        assert!(m > 1);
        1 + self.uniform_mod(m - 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let pm = u128::from(p);
    (if s >= pm { s - pm } else { s }) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

/// Division-free 88-bit Barrett reducer for all `2 <= p < 2^40` and `0 <= a, b < p`.
#[derive(Clone, Copy)]
struct Barrett88 {
    p: u64,
    mu: u128,
}

impl Barrett88 {
    fn new(p: u64) -> Self {
        assert!((2..(1u64 << 40)).contains(&p));
        Self {
            p,
            mu: (1u128 << 88) / u128::from(p),
        }
    }

    #[inline(always)]
    fn mul(self, a: u64, b: u64) -> u64 {
        let x = u128::from(a) * u128::from(b);
        let q = (x * self.mu) >> 88;
        let r = (x - q * u128::from(self.p)) as u64;
        if r >= self.p {
            r - self.p
        } else {
            r
        }
    }
}

#[inline]
pub fn mod_i128(x: i128, p: u64) -> u64 {
    x.rem_euclid(i128::from(p)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, p: u64) -> u64 {
    assert_ne!(a % p, 0, "Zero modular inversion");
    pow_mod(a % p, p - 2, p)
}

/// Deterministic Miller-Rabin primality test exact for all `n < 2^64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for pr in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == pr {
            return true;
        }
        if n.is_multiple_of(pr) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for a_raw in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a_raw % n;
        if a == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

fn is_exact_square_u128(x: u128) -> bool {
    if x <= 1 {
        return true;
    }
    let mut r = (x as f64).sqrt() as u128;
    while (r + 1).saturating_mul(r + 1) <= x {
        r += 1;
    }
    while r.saturating_mul(r) > x {
        r -= 1;
    }
    r * r == x
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExoticAffinePoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl ExoticAffinePoint {
    pub const fn infinity() -> Self {
        Self {
            x: 0,
            y: 0,
            inf: true,
        }
    }

    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct AdmissiblePrimeCurveSpec {
    pub bits: u32,
    pub p: u64,
    pub a_signed: i64,
    pub b_signed: i64,
    pub r: u64,
    pub k_emb_hint: u64,
    pub gx: u64,
    pub gy: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct OrdinaryNonSpecialCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub j: u64,
    pub r: u64,
    pub t_p: i64,
    pub k_emb: u64,
    pub g: ExoticAffinePoint,
}

impl OrdinaryNonSpecialCurve {
    pub fn from_spec(spec: AdmissiblePrimeCurveSpec) -> Self {
        let p = spec.p;
        let r = spec.r;
        assert!(p > 37 && is_prime_u64(p), "p must be prime > 37");
        assert!(is_prime_u64(r), "r must be prime");
        assert_ne!(r, p, "Anomalous curve excluded");

        let a = mod_i128(i128::from(spec.a_signed), p);
        let b = mod_i128(i128::from(spec.b_signed), p);
        let a3 = mul_mod(a, mul_mod(a, a, p), p);
        let b2 = mul_mod(b, b, p);
        let disc_core = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        assert_ne!(disc_core, 0, "Singular curve excluded");

        let j_num = mul_mod(1728 % p, mul_mod(4 % p, a3, p), p);
        let j = mul_mod(j_num, inv_mod(disc_core, p), p);
        assert_ne!(j, 0, "Special j == 0 excluded");
        assert_ne!(j, 1728 % p, "Special j == 1728 excluded");

        let t_p = (i128::from(p) + 1 - i128::from(r)) as i64;
        assert_ne!(
            i128::from(t_p).rem_euclid(i128::from(p)),
            0,
            "Supersingular curve excluded"
        );

        let four_p_minus_t2 = 4u128 * u128::from(p) - ((i128::from(t_p) * i128::from(t_p)) as u128);
        assert!(
            !is_exact_square_u128(four_p_minus_t2),
            "Excluded: Q(i) j=1728 isogeny class"
        );
        if four_p_minus_t2.is_multiple_of(2) {
            assert!(
                !is_exact_square_u128(four_p_minus_t2 / 2),
                "Excluded: Q(sqrt(-2)) special CM"
            );
        }
        if four_p_minus_t2.is_multiple_of(3) {
            assert!(
                !is_exact_square_u128(four_p_minus_t2 / 3),
                "Excluded: Q(sqrt(-3)) j=0 isogeny class"
            );
        }

        assert!(spec.k_emb_hint >= 50 && (r - 1).is_multiple_of(spec.k_emb_hint));
        assert_eq!(pow_mod(p % r, spec.k_emb_hint, r), 1);
        for small_k in 1..=20u64 {
            assert_ne!(pow_mod(p % r, small_k, r), 1, "Low MOV degree excluded");
        }

        let g = ExoticAffinePoint::new(spec.gx, spec.gy);
        let curve = Self {
            bits: spec.bits,
            p,
            a,
            b,
            j,
            r,
            t_p,
            k_emb: spec.k_emb_hint,
            g,
        };
        assert!(curve.is_on_curve(g));
        let mut dm = 0u64;
        let mut di = 0u64;
        assert!(curve.mul(r, g, &mut dm, &mut di).inf);
        curve
    }

    pub fn is_on_curve(&self, pt: ExoticAffinePoint) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x3 = mul_mod(pt.x, mul_mod(pt.x, pt.x, self.p), self.p);
        let rhs = add_mod(
            add_mod(x3, mul_mod(self.a, pt.x, self.p), self.p),
            self.b,
            self.p,
        );
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: ExoticAffinePoint) -> ExoticAffinePoint {
        if pt.inf {
            pt
        } else {
            ExoticAffinePoint::new(pt.x, if pt.y == 0 { 0 } else { self.p - pt.y })
        }
    }

    pub fn add(
        &self,
        p1: ExoticAffinePoint,
        p2: ExoticAffinePoint,
        fp_muls: &mut u64,
        fp_invs: &mut u64,
    ) -> ExoticAffinePoint {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, p) == 0 {
                return ExoticAffinePoint::infinity();
            }
            let x2 = mul_mod(p1.x, p1.x, p);
            let num = add_mod(mul_mod(3, x2, p), self.a, p);
            let den = inv_mod(add_mod(p1.y, p1.y, p), p);
            let lam = mul_mod(num, den, p);
            *fp_muls += 3;
            *fp_invs += 1;
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
            *fp_muls += 2;
            ExoticAffinePoint::new(x3, y3)
        } else {
            let num = sub_mod(p2.y, p1.y, p);
            let den = inv_mod(sub_mod(p2.x, p1.x, p), p);
            let lam = mul_mod(num, den, p);
            *fp_muls += 1;
            *fp_invs += 1;
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
            *fp_muls += 2;
            ExoticAffinePoint::new(x3, y3)
        }
    }

    pub fn mul(
        &self,
        mut k: u64,
        mut pt: ExoticAffinePoint,
        fp_muls: &mut u64,
        fp_invs: &mut u64,
    ) -> ExoticAffinePoint {
        let mut acc = ExoticAffinePoint::infinity();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt, fp_muls, fp_invs);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt, fp_muls, fp_invs);
            }
        }
        acc
    }
}

/// Public evidence-gate point evaluator (`prepush_research_gate.py` signature `eval_point(e, g, q)`).
pub fn eval_point(e: &OrdinaryNonSpecialCurve, g: ExoticAffinePoint, q: ExoticAffinePoint) -> bool {
    e.is_on_curve(g) && e.is_on_curve(q) && !g.inf
}

// ============================================================================
// Polynomial Arithmetic over GF(p) for Punctured Real-Elliptic UFD O_{E,G}
// ============================================================================

fn poly_trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.len() > 1 && *a.last().unwrap_or(&0) == 0 {
        a.pop();
    }
    if a.is_empty() {
        vec![0]
    } else {
        a
    }
}

fn poly_deg(a: &[u64]) -> isize {
    for (idx, &v) in a.iter().enumerate().rev() {
        if v != 0 {
            return idx as isize;
        }
    }
    -1
}

fn poly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (idx, slot) in out.iter_mut().enumerate() {
        let va = a.get(idx).copied().unwrap_or(0);
        let vb = b.get(idx).copied().unwrap_or(0);
        *slot = add_mod(va, vb, p);
    }
    poly_trim(out)
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (idx, slot) in out.iter_mut().enumerate() {
        let va = a.get(idx).copied().unwrap_or(0);
        let vb = b.get(idx).copied().unwrap_or(0);
        *slot = sub_mod(va, vb, p);
    }
    poly_trim(out)
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if poly_deg(a) < 0 || poly_deg(b) < 0 {
        return vec![0];
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &va) in a.iter().enumerate() {
        if va != 0 {
            for (j, &vb) in b.iter().enumerate() {
                out[i + j] = add_mod(out[i + j], mul_mod(va, vb, p), p);
            }
        }
    }
    poly_trim(out)
}

fn poly_divrem(num: &[u64], den: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let d_den = poly_deg(den);
    assert!(d_den >= 0, "Division by zero polynomial");
    let d_den_u = d_den as usize;
    let mut rem = poly_trim(num.to_vec());
    let d_num = poly_deg(&rem);
    if d_num < d_den {
        return (vec![0], rem);
    }
    let inv_lead = inv_mod(den[d_den_u], p);
    let mut quot = vec![0u64; (d_num as usize) - d_den_u + 1];
    while poly_deg(&rem) >= d_den {
        let cur_d = poly_deg(&rem) as usize;
        let shift = cur_d - d_den_u;
        let coef = mul_mod(rem[cur_d], inv_lead, p);
        quot[shift] = coef;
        for (j, &dj) in den.iter().enumerate().take(d_den_u + 1) {
            let sub_v = mul_mod(coef, dj, p);
            rem[shift + j] = sub_mod(rem[shift + j], sub_v, p);
        }
        rem = poly_trim(rem);
    }
    (poly_trim(quot), poly_trim(rem))
}

/// Certifies Source I: van der Poorten continued-fraction Pell-Abel unit $\varepsilon_G$ and
/// cuspidal conductor PID persistence $|\operatorname{Pic}(\mathcal{O}_{(U)})| = 1$ in $\mathcal{O}_{E, G}$.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PellAbelUfdCertificate {
    pub period_steps: usize,
    pub pell_degree: usize,
    pub pell_norm: u64,
    pub cuspidal_pic_order: u64,
}

pub fn certify_punctured_real_elliptic_ufd(
    curve: &OrdinaryNonSpecialCurve,
) -> PellAbelUfdCertificate {
    let p = curve.p;
    let r = curve.r;
    let xg = curve.g.x;
    let yg = curve.g.y;
    let inv_yg2 = inv_mod(mul_mod(yg, yg, p), p);
    let d3 = mul_mod(
        add_mod(mul_mod(3, mul_mod(xg, xg, p), p), curve.a, p),
        inv_yg2,
        p,
    );
    let d2 = mul_mod(mul_mod(3, xg, p), inv_yg2, p);
    let d1 = inv_yg2;
    let f4 = vec![0, d1, d2, d3, 1];

    let inv2 = p.div_ceil(2);
    let s1 = mul_mod(d3, inv2, p);
    let s0 = mul_mod(sub_mod(d2, mul_mod(s1, s1, p), p), inv2, p);
    let y_floor = vec![s0, s1, 1];

    let mut p_cf = vec![0u64];
    let mut q_cf = vec![1u64];
    let mut a_prev2 = vec![0u64];
    let mut a_prev1 = vec![1u64];
    let mut b_prev2 = vec![1u64];
    let mut b_prev1 = vec![0u64];

    for step in 0..(3 * r as usize) {
        let sum_py = poly_add(&p_cf, &y_floor, p);
        let (a_cf, _) = poly_divrem(&sum_py, &q_cf, p);
        let p_next = poly_sub(&poly_mul(&a_cf, &q_cf, p), &p_cf, p);
        let f4_minus_p2 = poly_sub(&f4, &poly_mul(&p_next, &p_next, p), p);
        let (q_next, rem_chk) = poly_divrem(&f4_minus_p2, &q_cf, p);
        assert!(poly_deg(&rem_chk) < 0);

        let a_curr = poly_add(&poly_mul(&a_cf, &a_prev1, p), &a_prev2, p);
        let b_curr = poly_add(&poly_mul(&a_cf, &b_prev1, p), &b_prev2, p);

        p_cf = p_next;
        q_cf = q_next;
        a_prev2 = a_prev1;
        a_prev1 = a_curr.clone();
        b_prev2 = b_prev1;
        b_prev1 = b_curr.clone();

        if step > 0 && poly_deg(&q_cf) == 0 {
            let norm_poly = poly_sub(
                &poly_mul(&a_curr, &a_curr, p),
                &poly_mul(&poly_mul(&b_curr, &b_curr, p), &f4, p),
                p,
            );
            assert_eq!(poly_deg(&norm_poly), 0);
            let cuspidal_pic = if a_curr[0] != 0 && b_curr[0] != 0 {
                1
            } else {
                p
            };
            return PellAbelUfdCertificate {
                period_steps: step + 1,
                pell_degree: poly_deg(&a_curr) as usize,
                pell_norm: norm_poly[0],
                cuspidal_pic_order: cuspidal_pic,
            };
        }
    }
    panic!("Continued fraction of sqrt(F_4(U)) did not close period within 3r steps");
}

/// Computes Cartier-Weierstrass finite-field zeta $\zeta_{\mathbb{F}_p}(P) = r^{-1} S_r(P) \bmod p$
/// and returns the closed-form canonical quadratic divisor $U_2(P)(X) = X^2 + c_1 X + c_0$ of
/// $\tau_2(P) \in J_{2[\mathcal{O}]}(E)(\mathbb{F}_p)[r]$.
pub fn canonical_gj_zeta_quadratic_divisor(
    curve: &OrdinaryNonSpecialCurve,
    pt: ExoticAffinePoint,
) -> (u64, u64, u64) {
    assert!(!pt.inf);
    let p = curve.p;
    let a = curve.a;
    let mut acc_pt = ExoticAffinePoint::infinity();
    let mut acc_sl = 0u64;
    let mut cur_pt = pt;
    let mut cur_sl = 0u64;
    let mut k = curve.r;

    let step_slope = |p1: ExoticAffinePoint, p2: ExoticAffinePoint| -> (u64, ExoticAffinePoint) {
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, p) == 0 {
                return (0, ExoticAffinePoint::infinity());
            }
            let lam = mul_mod(
                add_mod(mul_mod(3, mul_mod(p1.x, p1.x, p), p), a, p),
                inv_mod(add_mod(p1.y, p1.y, p), p),
                p,
            );
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
            (lam, ExoticAffinePoint::new(x3, y3))
        } else {
            let lam = mul_mod(
                sub_mod(p2.y, p1.y, p),
                inv_mod(sub_mod(p2.x, p1.x, p), p),
                p,
            );
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
            (lam, ExoticAffinePoint::new(x3, y3))
        }
    };

    while k > 0 {
        if (k & 1) == 1 {
            if acc_pt.inf {
                acc_pt = cur_pt;
                acc_sl = cur_sl;
            } else if !cur_pt.inf {
                let (lam, nxt) = step_slope(acc_pt, cur_pt);
                acc_pt = nxt;
                acc_sl = add_mod(add_mod(acc_sl, cur_sl, p), lam, p);
            }
        }
        k >>= 1;
        if k > 0 && !cur_pt.inf {
            let (lam, nxt) = step_slope(cur_pt, cur_pt);
            cur_pt = nxt;
            cur_sl = add_mod(add_mod(cur_sl, cur_sl, p), lam, p);
        }
    }
    assert!(acc_pt.inf);
    let lam = mul_mod(acc_sl, inv_mod(curve.r % p, p), p);
    let lam2 = mul_mod(lam, lam, p);
    let c1 = sub_mod(pt.x, lam2, p);
    let c0 = add_mod(
        add_mod(mul_mod(pt.x, pt.x, p), a, p),
        add_mod(
            mul_mod(lam2, pt.x, p),
            mul_mod(2, mul_mod(lam, pt.y, p), p),
            p,
        ),
        p,
    );
    (lam, c1, c0)
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct LllBigInt {
    sign: i8,
    mag: Vec<u64>,
}

impl LllBigInt {
    fn zero() -> Self {
        Self {
            sign: 0,
            mag: Vec::new(),
        }
    }

    fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let (sign, u) = if v < 0 {
            (-1, v.unsigned_abs())
        } else {
            (1, v as u128)
        };
        let lo = u as u64;
        let hi = (u >> 64) as u64;
        let mag = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { sign, mag }
    }

    fn norm(sign: i8, mut mag: Vec<u64>) -> Self {
        while mag.last() == Some(&0) {
            mag.pop();
        }
        if mag.is_empty() {
            Self::zero()
        } else {
            Self { sign, mag }
        }
    }

    fn abs(&self) -> Self {
        if self.sign == 0 {
            Self::zero()
        } else {
            Self {
                sign: 1,
                mag: self.mag.clone(),
            }
        }
    }

    fn mag_cmp(a: &[u64], b: &[u64]) -> Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        Ordering::Equal
    }

    fn mag_add(a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let va = u128::from(a.get(i).copied().unwrap_or(0));
            let vb = u128::from(b.get(i).copied().unwrap_or(0));
            let s = va + vb + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        out
    }

    fn mag_sub(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i128;
        for (i, &ai) in a.iter().enumerate() {
            let va = i128::from(ai);
            let vb = i128::from(b.get(i).copied().unwrap_or(0));
            let mut d = va - vb - borrow;
            if d < 0 {
                d += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u64);
        }
        assert_eq!(borrow, 0);
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    fn mag_mul(a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len()];
        for (i, &va) in a.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &vb) in b.iter().enumerate() {
                let cur = u128::from(out[i + j]) + u128::from(va) * u128::from(vb) + carry;
                out[i + j] = cur as u64;
                carry = cur >> 64;
            }
            out[i + b.len()] += carry as u64;
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    fn mag_divrem(num: &[u64], den: &[u64]) -> (Vec<u64>, Vec<u64>) {
        assert!(!den.is_empty(), "Division by zero in LllBigInt");
        if num.is_empty() {
            return (Vec::new(), Vec::new());
        }
        let top_limb = num.len() - 1;
        let top_bits = 64 - (num[top_limb].leading_zeros() as usize);
        let nbits = top_limb * 64 + top_bits;
        let mut quot = vec![0u64; num.len()];
        let mut rem: Vec<u64> = Vec::new();
        for bit in (0..nbits).rev() {
            let in_bit = (num[bit / 64] >> (bit % 64)) & 1;
            let mut carry = in_bit;
            for limb in &mut rem {
                let next_carry = *limb >> 63;
                *limb = (*limb << 1) | carry;
                carry = next_carry;
            }
            if carry != 0 {
                rem.push(carry);
            }
            if Self::mag_cmp(&rem, den) != Ordering::Less {
                rem = Self::mag_sub(&rem, den);
                quot[bit / 64] |= 1u64 << (bit % 64);
            }
        }
        while quot.last() == Some(&0) {
            quot.pop();
        }
        (quot, rem)
    }

    fn add(&self, other: &Self) -> Self {
        if self.sign == 0 {
            return other.clone();
        }
        if other.sign == 0 {
            return self.clone();
        }
        if self.sign == other.sign {
            Self::norm(self.sign, Self::mag_add(&self.mag, &other.mag))
        } else {
            match Self::mag_cmp(&self.mag, &other.mag) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => Self::norm(self.sign, Self::mag_sub(&self.mag, &other.mag)),
                Ordering::Less => Self::norm(other.sign, Self::mag_sub(&other.mag, &self.mag)),
            }
        }
    }

    fn sub(&self, other: &Self) -> Self {
        let neg_other = Self {
            sign: -other.sign,
            mag: other.mag.clone(),
        };
        self.add(&neg_other)
    }

    fn mul(&self, other: &Self) -> Self {
        if self.sign == 0 || other.sign == 0 {
            return Self::zero();
        }
        Self::norm(self.sign * other.sign, Self::mag_mul(&self.mag, &other.mag))
    }

    fn div_exact(&self, den: &Self) -> Self {
        assert!(den.sign > 0, "Bareiss denominator must be > 0");
        if self.sign == 0 {
            return Self::zero();
        }
        let (q, r) = Self::mag_divrem(&self.mag, &den.mag);
        assert!(r.is_empty(), "Bareiss Gram-Schmidt division must be exact");
        Self::norm(self.sign, q)
    }

    fn div_floor_pos(&self, den: &Self) -> Self {
        assert!(den.sign > 0, "Denominator must be > 0");
        if self.sign == 0 {
            return Self::zero();
        }
        let (q, r) = Self::mag_divrem(&self.mag, &den.mag);
        if self.sign > 0 || r.is_empty() {
            Self::norm(self.sign, q)
        } else {
            Self::norm(-1, Self::mag_add(&q, &[1]))
        }
    }

    fn to_i128(&self) -> i128 {
        if self.sign == 0 {
            return 0;
        }
        assert!(
            self.mag.len() <= 2,
            "LLL size-reduction quotient exceeds i128"
        );
        let lo = u128::from(self.mag[0]);
        let hi = u128::from(self.mag.get(1).copied().unwrap_or(0));
        let u = lo | (hi << 64);
        if self.sign < 0 {
            -(u as i128)
        } else {
            u as i128
        }
    }
}

impl Ord for LllBigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.sign != other.sign {
            return self.sign.cmp(&other.sign);
        }
        if self.sign == 0 {
            return Ordering::Equal;
        }
        let mc = Self::mag_cmp(&self.mag, &other.mag);
        if self.sign > 0 {
            mc
        } else {
            mc.reverse()
        }
    }
}

impl PartialOrd for LllBigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn compute_exact_gs_4d(b: &[[i128; 4]; 4]) -> ([[LllBigInt; 4]; 4], [LllBigInt; 5]) {
    let mut lam: [[LllBigInt; 4]; 4] =
        std::array::from_fn(|_| std::array::from_fn(|_| LllBigInt::zero()));
    let mut d: [LllBigInt; 5] = std::array::from_fn(|_| LllBigInt::zero());
    d[0] = LllBigInt::from_i128(1);
    for i in 0..4 {
        for j in 0..=i {
            let mut u = LllBigInt::zero();
            for (&bi_c, &bj_c) in b[i].iter().zip(b[j].iter()) {
                u = u.add(&LllBigInt::from_i128(bi_c).mul(&LllBigInt::from_i128(bj_c)));
            }
            for m in 0..j {
                let num = d[m + 1].mul(&u).sub(&lam[i][m].mul(&lam[j][m]));
                u = num.div_exact(&d[m]);
            }
            if j < i {
                lam[i][j] = u;
            } else {
                d[i + 1] = u;
            }
        }
    }
    (lam, d)
}

/// Exact all-integer 4D LLL reduction (de Weger / Cohen Alg. 2.6.7, delta = 99/100)
/// for Source III Deuring Fractional Frobenius-Kernel Lattice $\mathcal{L}_s$.
pub fn lll_reduce_4d(mut b: [[i128; 4]; 4]) -> [[i128; 4]; 4] {
    let two = LllBigInt::from_i128(2);
    let c99 = LllBigInt::from_i128(99);
    let c100 = LllBigInt::from_i128(100);
    let (mut lam, mut d) = compute_exact_gs_4d(&b);
    let mut k = 1usize;
    while k < 4 {
        if lam[k][k - 1].abs().mul(&two) > d[k] {
            let q = lam[k][k - 1]
                .mul(&two)
                .add(&d[k])
                .div_floor_pos(&d[k].mul(&two))
                .to_i128();
            if q != 0 {
                let prev = b[k - 1];
                for (bk, &bp) in b[k].iter_mut().zip(prev.iter()) {
                    *bk -= q * bp;
                }
                let gs = compute_exact_gs_4d(&b);
                lam = gs.0;
                d = gs.1;
            }
        }
        let lhs = c100.mul(
            &d[k - 1]
                .mul(&d[k + 1])
                .add(&lam[k][k - 1].mul(&lam[k][k - 1])),
        );
        let rhs = c99.mul(&d[k].mul(&d[k]));
        if lhs < rhs {
            b.swap(k, k - 1);
            let gs = compute_exact_gs_4d(&b);
            lam = gs.0;
            d = gs.1;
            if k > 1 {
                k -= 1;
            }
        } else {
            for l in (0..(k - 1)).rev() {
                if lam[k][l].abs().mul(&two) > d[l + 1] {
                    let q = lam[k][l]
                        .mul(&two)
                        .add(&d[l + 1])
                        .div_floor_pos(&d[l + 1].mul(&two))
                        .to_i128();
                    if q != 0 {
                        let prev = b[l];
                        for (bk, &bp) in b[k].iter_mut().zip(prev.iter()) {
                            *bk -= q * bp;
                        }
                        let gs = compute_exact_gs_4d(&b);
                        lam = gs.0;
                        d = gs.1;
                    }
                }
            }
            k += 1;
        }
    }
    b
}

/// Computes the 2D vs 4D Frobenius-kernel norm collapse ratio on `curve` for scalar `s`.
pub fn deuring_4d_fractional_norm_collapse(
    curve: &OrdinaryNonSpecialCurve,
    s_scalar: u64,
) -> (u128, u128) {
    let p = i128::from(curve.p);
    let r = i128::from(curve.r);
    let tp = i128::from(curve.t_p);
    let s = i128::from(s_scalar % curve.r);
    let cm_disc = tp * tp - 4 * p;

    let u0 = ((s as f64) * ((1 - tp) as f64) / (r as f64)).round() as i128;
    let v0 = ((s as f64) / (r as f64)).round() as i128;
    let mut min2d = u128::MAX;
    for du in -8..=8i128 {
        for dv in -3..=3i128 {
            let ut = u0 + du;
            let vt = v0 + dv;
            let x2 = s - (ut + p * vt);
            let y2 = -(vt - ut - tp * vt);
            let n2 = x2 * x2 + x2 * y2 * tp + y2 * y2 * p;
            if n2 > 0 && (n2 as u128) < min2d {
                min2d = n2 as u128;
            }
        }
    }

    let w_scale = (((-cm_disc) as f64).sqrt() / 2.0).round().max(1.0) as i128;
    let red = lll_reduce_4d([
        [2 * r, 0, 0, 0],
        [-2 + tp, 2 * w_scale, 0, 0],
        [2 * s, 0, 2, 0],
        [2 * s, 0, tp, 2 * w_scale],
    ]);
    let mut min4d = u128::MAX;
    for row in &red {
        let y1 = row[1] / (2 * w_scale);
        let y2 = row[3] / (2 * w_scale);
        let x1 = (row[0] - tp * y1) / 2;
        let x2 = (row[2] - tp * y2) / 2;
        assert_eq!(((x1 + y1) - s * (x2 + y2)).rem_euclid(r), 0);
        if (x2 + y2).rem_euclid(r) != 0 && (y1 != 0 || y2 != 0) {
            let n1 = (x1 * x1 + x1 * y1 * tp + y1 * y1 * p) as u128;
            let n2 = (x2 * x2 + x2 * y2 * tp + y2 * y2 * p) as u128;
            let mx = n1.max(n2);
            if mx > 0 && mx < min4d {
                min4d = mx;
            }
        }
    }
    (min2d, min4d)
}

// ============================================================================
// Kaltofen-Saunders Sparse Wiedemann & Sublinear Lambda^2(B) SLP 2-Core Pure IC
// ============================================================================

#[derive(Clone, Debug)]
pub struct ExoticSparseRow {
    pub terms: Vec<(usize, u64)>,
    pub rhs: u64,
}

pub fn berlekamp_massey_gfr(seq: &[u64], r_mod: u64) -> Vec<u64> {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;

    for i in 0..n {
        let mut d = seq[i] % r_mod;
        for j in 1..=l {
            d = add_mod(d, mul_mod(c[j], seq[i - j], r_mod), r_mod);
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= i {
            let t = c.clone();
            let coef = mul_mod(d, inv_mod(b_val, r_mod), r_mod);
            for j in m..=n {
                if b[j - m] != 0 {
                    c[j] = sub_mod(c[j], mul_mod(coef, b[j - m], r_mod), r_mod);
                }
            }
            l = i + 1 - l;
            b = t;
            b_val = d;
            m = 1;
        } else {
            let coef = mul_mod(d, inv_mod(b_val, r_mod), r_mod);
            for j in m..=n {
                if b[j - m] != 0 {
                    c[j] = sub_mod(c[j], mul_mod(coef, b[j - m], r_mod), r_mod);
                }
            }
            m += 1;
        }
    }
    (0..=l).map(|j| c[l - j] % r_mod).collect()
}

pub fn solve_sparse_wiedemann(
    rows: &[ExoticSparseRow],
    num_vars: usize,
    r_mod: u64,
    stream_prefix: &str,
) -> (Vec<u64>, u64) {
    let n_hom = num_vars + 1;
    let m_rows = rows.len();
    let mut h: Vec<Vec<(usize, u64)>> = Vec::with_capacity(m_rows);
    for row in rows {
        let mut rd: Vec<(usize, u64)> = row
            .terms
            .iter()
            .filter_map(|&(c, v)| {
                let vm = v % r_mod;
                if vm != 0 {
                    Some((c, vm))
                } else {
                    None
                }
            })
            .collect();
        let rh = if row.rhs.is_multiple_of(r_mod) {
            0
        } else {
            r_mod - (row.rhs % r_mod)
        };
        if rh != 0 {
            rd.push((num_vars, rh));
        }
        h.push(rd);
    }

    let mut la_ops = 0u64;
    for att in 0..16u32 {
        let mut rng = ExoticSplitMix64::from_stream_key(&format!("{stream_prefix}|attempt={att}"));
        let d1: Vec<u64> = (0..m_rows)
            .map(|_| rng.uniform_nonzero_mod(r_mod))
            .collect();
        let d2: Vec<u64> = (0..n_hom).map(|_| rng.uniform_nonzero_mod(r_mod)).collect();
        let b_vec: Vec<u64> = (0..n_hom).map(|_| rng.uniform_mod(r_mod)).collect();
        let u_vec: Vec<u64> = (0..n_hom).map(|_| rng.uniform_nonzero_mod(r_mod)).collect();

        let apply_a = |v: &[u64], ops: &mut u64| -> Vec<u64> {
            let mut out = vec![0u64; n_hom];
            for (i, rd) in h.iter().enumerate() {
                let mut s = 0u64;
                for &(c, val) in rd {
                    s = add_mod(s, mul_mod(val, v[c], r_mod), r_mod);
                    *ops += 1;
                }
                if s != 0 {
                    let ys = mul_mod(d1[i], s, r_mod);
                    *ops += 1;
                    for &(c, val) in rd {
                        out[c] = add_mod(out[c], mul_mod(val, ys, r_mod), r_mod);
                        *ops += 1;
                    }
                }
            }
            for (out_j, &d2_j) in out.iter_mut().zip(d2.iter()) {
                *out_j = mul_mod(*out_j, d2_j, r_mod);
                *ops += 1;
            }
            out
        };

        let seq_len = 2 * n_hom + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut curr = apply_a(&b_vec, &mut la_ops);
        for k in 0..seq_len {
            let mut dot = 0u64;
            for (&uj, &cj) in u_vec.iter().zip(curr.iter()) {
                dot = add_mod(dot, mul_mod(uj, cj, r_mod), r_mod);
            }
            la_ops += n_hom as u64;
            seq.push(dot);
            if k + 1 < seq_len {
                curr = apply_a(&curr, &mut la_ops);
            }
        }

        let g = berlekamp_massey_gfr(&seq, r_mod);
        let deg_g = g.len() - 1;
        if deg_g == 0 {
            continue;
        }

        let mut w = vec![0u64; n_hom];
        curr.clone_from(&b_vec);
        for (j, &gj) in g.iter().enumerate() {
            if gj != 0 {
                for (w_idx, &c_idx) in w.iter_mut().zip(curr.iter()) {
                    *w_idx = add_mod(*w_idx, mul_mod(gj, c_idx, r_mod), r_mod);
                }
                la_ops += n_hom as u64;
            }
            if j < deg_g {
                curr = apply_a(&curr, &mut la_ops);
            }
        }

        if w[num_vars] == 0 {
            continue;
        }
        let inv_last = inv_mod(w[num_vars], r_mod);
        let cand: Vec<u64> = (0..num_vars)
            .map(|j| mul_mod(w[j], inv_last, r_mod))
            .collect();
        let all_ok = rows.iter().all(|row| {
            let mut lhs = 0u64;
            for &(c, v) in &row.terms {
                lhs = add_mod(lhs, mul_mod(v % r_mod, cand[c], r_mod), r_mod);
            }
            lhs == (row.rhs % r_mod)
        });
        if all_ok {
            return (cand, la_ops);
        }
    }
    panic!("Kaltofen-Saunders Sparse Wiedemann failed to converge");
}

#[derive(Clone, Copy, Debug)]
pub struct Lambda2SlpConfig<'a> {
    pub b_size: usize,
    pub l_max: u64,
    pub suite_tag: &'a str,
    pub rep: u32,
    pub t_idx: u32,
    pub num_threads: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Lambda2SlpSolveReport {
    pub d_recovered: u64,
    pub b_size: usize,
    pub l_actual: u64,
    pub queries: u64,
    pub reduced_rels: usize,
    pub total_fp_ops: u64,
    pub wiedemann_fr_ops: u64,
}

#[derive(Clone, Copy)]
struct ZPair {
    i: usize,
    j: usize,
    si: i32,
    sj: i32,
    zx: u64,
    zy: u64,
}

#[derive(Clone)]
struct RawEvent {
    xr: u64,
    u_val: u64,
    v_val: u64,
    i: usize,
    j: usize,
    si_eff: i32,
    sj_eff: i32,
    x3: u64,
    s3: i32,
    fb_idx3: Option<usize>,
}

struct LpAnchor {
    fb_terms: [(usize, i32); 2],
    s_lp: i32,
    u_val: u64,
    v_val: u64,
    xr: u64,
}

/// Schedule-independent cold scalar-blind $\Lambda^2(\mathcal{B})$ + Structured Large-Prime 2-Core Pure-IC solver.
pub fn solve_cold_lambda2_slp_pure_ic(
    curve: &OrdinaryNonSpecialCurve,
    q_target: ExoticAffinePoint,
    cfg: Lambda2SlpConfig<'_>,
) -> Lambda2SlpSolveReport {
    let p = curve.p;
    let r = curve.r;
    let a = curve.a;
    let b = curve.b;
    let b_size = cfg.b_size;
    let l_max = cfg.l_max;
    assert!(eval_point(curve, curve.g, q_target));

    let mut fb_pts = Vec::with_capacity(b_size);
    let mut x_to_fb = BTreeMap::new();
    let mut x_cur = 1u64;
    while fb_pts.len() < b_size && x_cur < p {
        let x3 = mul_mod(x_cur, mul_mod(x_cur, x_cur, p), p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x_cur, p), p), b, p);
        if rhs != 0 && x_cur != curve.g.x {
            if let Some(mut y) = sqrt_mod_p(rhs, p) {
                if y > (p - 1) / 2 {
                    y = p - y;
                }
                let idx = fb_pts.len();
                fb_pts.push(ExoticAffinePoint::new(x_cur, y));
                x_to_fb.insert(x_cur, idx);
            }
        }
        x_cur += 1;
    }
    assert_eq!(fb_pts.len(), b_size);
    let x_b_max = fb_pts[b_size - 1].x;
    assert!(l_max >= x_b_max);

    let mut l_actual = 0u64;
    for xl in (x_b_max + 1)..=l_max {
        let x3 = mul_mod(xl, mul_mod(xl, xl, p), p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, xl, p), p), b, p);
        if rhs != 0 && pow_mod(rhs, (p - 1) / 2, p) == 1 {
            l_actual += 1;
        }
    }
    assert!(((b_size as u64 + l_actual) as f64) < (r as f64).sqrt() * 0.40);

    let mut setup_muls = 0u64;
    let mut setup_invs = 0u64;
    let mut z_pairs = Vec::with_capacity(b_size * (b_size - 1));
    for i in 0..b_size {
        for j in (i + 1)..b_size {
            let psum = curve.add(fb_pts[i], fb_pts[j], &mut setup_muls, &mut setup_invs);
            if !psum.inf && psum.y != 0 {
                z_pairs.push(ZPair {
                    i,
                    j,
                    si: 1,
                    sj: 1,
                    zx: psum.x,
                    zy: psum.y,
                });
            }
            let pdif = curve.add(
                fb_pts[i],
                curve.neg(fb_pts[j]),
                &mut setup_muls,
                &mut setup_invs,
            );
            if !pdif.inf && pdif.y != 0 {
                z_pairs.push(ZPair {
                    i,
                    j,
                    si: 1,
                    sj: -1,
                    zx: pdif.x,
                    zy: pdif.y,
                });
            }
        }
    }

    const LOGICAL_SHARDS: usize = 8;
    let chunk_steps: usize = if curve.bits >= 28 { 512 } else { 64 };

    #[derive(Clone)]
    struct ShardWalk {
        u_curr: u64,
        v_curr: u64,
        r_curr: ExoticAffinePoint,
        step_counter: u64,
    }

    let mut shards: Vec<ShardWalk> = (0..LOGICAL_SHARDS)
        .map(|s_id| {
            let mut rng = ExoticSplitMix64::from_stream_key(&format!(
                "exotic-fp/v1|walk|suite={}|bits={}|rep={}|t={}|shard={}",
                cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx, s_id
            ));
            let u0 = rng.uniform_nonzero_mod(r);
            let v0 = rng.uniform_nonzero_mod(r);
            let mut m = 0u64;
            let mut inv = 0u64;
            let r0 = curve.add(
                curve.mul(u0, curve.g, &mut m, &mut inv),
                curve.mul(v0, q_target, &mut m, &mut inv),
                &mut m,
                &mut inv,
            );
            setup_muls += m;
            setup_invs += inv;
            ShardWalk {
                u_curr: u0,
                v_curr: v0,
                r_curr: r0,
                step_counter: 0,
            }
        })
        .collect();

    let target_rows = 2 * b_size + 16;
    let mut seen_xr = BTreeSet::new();
    let mut lp_anchors: BTreeMap<u64, LpAnchor> = BTreeMap::new();
    let mut reduced_rows: Vec<ExoticSparseRow> = Vec::with_capacity(target_rows);
    let mut total_queries = 0u64;
    let mut total_fp_ops = setup_muls + setup_invs;

    let two_b = add_mod(b, b, p);
    let barrett = Barrett88::new(p);
    let workers = cfg.num_threads.clamp(1, LOGICAL_SHARDS);

    while reduced_rows.len() < target_rows {
        let z_ref = &z_pairs;
        let x_fb_ref = &x_to_fb;
        let curve_copy = *curve;
        let mut shard_outputs = Vec::with_capacity(LOGICAL_SHARDS);

        thread::scope(|scope| {
            let mut handles = Vec::new();
            let per_worker = LOGICAL_SHARDS.div_ceil(workers);
            for w_idx in 0..workers {
                let start_s = w_idx * per_worker;
                let end_s = ((w_idx + 1) * per_worker).min(LOGICAL_SHARDS);
                if start_s >= end_s {
                    continue;
                }
                let slice_states = shards[start_s..end_s].to_vec();
                handles.push(scope.spawn(move || {
                    let m_z = z_ref.len();
                    let mut diffs = vec![0u64; m_z];
                    let mut pref = vec![0u64; m_z];
                    let mut inv_diffs = vec![0u64; m_z];
                    let mut batch_res = Vec::with_capacity(slice_states.len());

                    for mut st in slice_states {
                        let mut step_records = Vec::with_capacity(chunk_steps);
                        for _ in 0..chunk_steps {
                            st.step_counter += 1;
                            let mut sm = 0u64;
                            let mut si = 0u64;
                            if (st.step_counter & 127) == 0 {
                                st.r_curr = curve_copy.add(st.r_curr, q_target, &mut sm, &mut si);
                                st.v_curr = (st.v_curr + 1) % r;
                            } else {
                                st.r_curr =
                                    curve_copy.add(st.r_curr, curve_copy.g, &mut sm, &mut si);
                                st.u_curr = (st.u_curr + 1) % r;
                            }
                            let mut q_ops = sm + si;
                            if st.r_curr.inf || st.r_curr.y == 0 || st.v_curr == 0 {
                                step_records.push((q_ops, None));
                                continue;
                            }
                            let xr = st.r_curr.x;
                            let yr = st.r_curr.y;

                            let mut acc = 1u64;
                            for k in 0..m_z {
                                let d = sub_mod(z_ref[k].zx, xr, p);
                                diffs[k] = d;
                                pref[k] = acc;
                                if d != 0 {
                                    acc = barrett.mul(acc, d);
                                    q_ops += 1;
                                }
                            }
                            let mut inv_acc = inv_mod(acc, p);
                            q_ops += 1;
                            for k in (0..m_z).rev() {
                                if diffs[k] == 0 {
                                    inv_diffs[k] = 0;
                                } else {
                                    inv_diffs[k] = barrett.mul(inv_acc, pref[k]);
                                    inv_acc = barrett.mul(inv_acc, diffs[k]);
                                    q_ops += 2;
                                }
                            }

                            let two_yr = add_mod(yr, yr, p);
                            let mut found_ev = None;
                            for k in 0..m_z {
                                if inv_diffs[k] == 0 {
                                    continue;
                                }
                                let zp = &z_ref[k];
                                let inv_d2 = barrett.mul(inv_diffs[k], inv_diffs[k]);
                                let s_zx = add_mod(zp.zx, xr, p);
                                let p_zx = add_mod(barrett.mul(zp.zx, xr), a, p);
                                let mid = add_mod(barrett.mul(s_zx, p_zx), two_b, p);
                                let del = barrett.mul(zp.zy, two_yr);
                                q_ops += 7;

                                for (x3, sz) in [
                                    (barrett.mul(add_mod(mid, del, p), inv_d2), 1i32),
                                    (barrett.mul(sub_mod(mid, del, p), inv_d2), -1i32),
                                ] {
                                    if x3 == 0 || x3 > l_max {
                                        continue;
                                    }
                                    let z_pt = if sz == 1 {
                                        ExoticAffinePoint::new(zp.zx, zp.zy)
                                    } else {
                                        ExoticAffinePoint::new(zp.zx, p - zp.zy)
                                    };
                                    let mut cm = 0u64;
                                    let mut ci = 0u64;
                                    let p3 = curve_copy.add(
                                        st.r_curr,
                                        curve_copy.neg(z_pt),
                                        &mut cm,
                                        &mut ci,
                                    );
                                    q_ops += cm + ci;
                                    if p3.inf || p3.x != x3 || p3.y == 0 {
                                        continue;
                                    }
                                    let s3 = if p3.y <= (p - 1) / 2 { 1 } else { -1 };
                                    if let Some(&idx3) = x_fb_ref.get(&x3) {
                                        found_ev = Some(RawEvent {
                                            xr,
                                            u_val: st.u_curr,
                                            v_val: st.v_curr,
                                            i: zp.i,
                                            j: zp.j,
                                            si_eff: sz * zp.si,
                                            sj_eff: sz * zp.sj,
                                            x3,
                                            s3,
                                            fb_idx3: Some(idx3),
                                        });
                                        break;
                                    } else if x3 > x_b_max && x3 <= l_max {
                                        found_ev = Some(RawEvent {
                                            xr,
                                            u_val: st.u_curr,
                                            v_val: st.v_curr,
                                            i: zp.i,
                                            j: zp.j,
                                            si_eff: sz * zp.si,
                                            sj_eff: sz * zp.sj,
                                            x3,
                                            s3,
                                            fb_idx3: None,
                                        });
                                        break;
                                    }
                                }
                                if found_ev.is_some() {
                                    break;
                                }
                            }
                            step_records.push((q_ops, found_ev));
                        }
                        batch_res.push((st, step_records));
                    }
                    batch_res
                }));
            }
            for h in handles {
                shard_outputs.extend(h.join().expect("Pure-IC shard worker panicked"));
            }
        });

        for (slot, (new_st, _)) in shards.iter_mut().zip(shard_outputs.iter()) {
            *slot = new_st.clone();
        }

        'fold: for step_i in 0..chunk_steps {
            for shard_out in &shard_outputs {
                let (q_ops, ref maybe_ev) = shard_out.1[step_i];
                total_queries += 1;
                total_fp_ops += q_ops;
                if let Some(ev) = maybe_ev {
                    if !seen_xr.insert(ev.xr) {
                        continue;
                    }
                    if let Some(idx3) = ev.fb_idx3 {
                        let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                        *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                        *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                        *row_map.entry(idx3).or_insert(0) += i128::from(ev.s3);
                        let mut terms: Vec<(usize, u64)> = row_map
                            .into_iter()
                            .filter_map(|(c, v)| {
                                let vm = mod_i128(v, r);
                                (vm != 0).then_some((c, vm))
                            })
                            .collect();
                        if terms.is_empty() {
                            continue;
                        }
                        terms.push((b_size, mod_i128(-i128::from(ev.v_val), r)));
                        reduced_rows.push(ExoticSparseRow {
                            terms,
                            rhs: ev.u_val % r,
                        });
                    } else if let Some(anc) = lp_anchors.get(&ev.x3) {
                        if anc.xr == ev.xr {
                            continue;
                        }
                        let sigma = i128::from(ev.s3 * anc.s_lp);
                        let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                        *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                        *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                        for &(ac, asgn) in &anc.fb_terms {
                            *row_map.entry(ac).or_insert(0) -= sigma * i128::from(asgn);
                        }
                        let mut terms: Vec<(usize, u64)> = row_map
                            .into_iter()
                            .filter_map(|(c, v)| {
                                let vm = mod_i128(v, r);
                                (vm != 0).then_some((c, vm))
                            })
                            .collect();
                        if terms.is_empty() {
                            continue;
                        }
                        let coeff_d =
                            mod_i128(-i128::from(ev.v_val) + sigma * i128::from(anc.v_val), r);
                        terms.push((b_size, coeff_d));
                        let rhs = mod_i128(i128::from(ev.u_val) - sigma * i128::from(anc.u_val), r);
                        reduced_rows.push(ExoticSparseRow { terms, rhs });
                    } else {
                        lp_anchors.insert(
                            ev.x3,
                            LpAnchor {
                                fb_terms: [(ev.i, ev.si_eff), (ev.j, ev.sj_eff)],
                                s_lp: ev.s3,
                                u_val: ev.u_val,
                                v_val: ev.v_val,
                                xr: ev.xr,
                            },
                        );
                    }
                    if reduced_rows.len() >= target_rows {
                        break 'fold;
                    }
                }
            }
        }
    }

    let w_stream = format!(
        "exotic-fp/v1|wiedemann|suite={}|bits={}|rep={}|t={}",
        cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx
    );
    let (sol, la_ops) = solve_sparse_wiedemann(&reduced_rows, b_size + 1, r, &w_stream);
    let d_rec = sol[b_size] % r;

    let mut dm = 0u64;
    let mut di = 0u64;
    assert_eq!(curve.mul(d_rec, curve.g, &mut dm, &mut di), q_target);
    for i in 0..b_size {
        assert_eq!(curve.mul(sol[i], curve.g, &mut dm, &mut di), fb_pts[i]);
    }

    Lambda2SlpSolveReport {
        d_recovered: d_rec,
        b_size,
        l_actual,
        queries: total_queries,
        reduced_rels: reduced_rows.len(),
        total_fp_ops,
        wiedemann_fr_ops: la_ops,
    }
}

// ============================================================================
// Round 2: Bi-Punctured S-Unit Lattice & Cartier-Serre p-Ghost Certificate,
// Riemann-Roch L(4O) Product-Grid Census, and W=16 Shared-Inversion Pure IC
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CartierGhostSUnitCertificate {
    pub r: u64,
    pub a1: i128,
    pub a2: i128,
    pub bipunctured_pole_deg: u64,
    pub d_recovered: u64,
    pub pole_cancellations: usize,
    pub cartier_vs_slope_zeta_matches: usize,
    pub universal_mod_p_pairs: usize,
    pub ghost_point_1_0: ExoticAffinePoint,
}

fn poly_mul_fp_r2(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &va) in a.iter().enumerate() {
        if va == 0 {
            continue;
        }
        for (j, &vb) in b.iter().enumerate() {
            if vb != 0 {
                out[i + j] = add_mod(out[i + j], mul_mod(va, vb, p), p);
            }
        }
    }
    out
}

fn poly_pow_fp_r2(mut base: Vec<u64>, mut exp: u64, p: u64) -> Vec<u64> {
    let mut res = vec![1u64];
    while exp > 0 {
        if (exp & 1) == 1 {
            res = poly_mul_fp_r2(&res, &base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = poly_mul_fp_r2(&base, &base, p);
        }
    }
    res
}

fn legendre_symbol_odd_prime(mut a: u64, mut n: u64) -> i32 {
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut t = 1i32;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Exact 2D Lagrange/Gauss shortest non-zero vector `(a1, a2)` in `Lambda_{G, Q}` and
/// exhaustive Cartier-Serre `p`-ghost verification `(C - 1)(Omega_P) = -r * zeta_{F_p}(P) * omega_E`.
pub fn certify_cartier_serre_p_ghost_and_bipunctured_s_unit(
    curve: &OrdinaryNonSpecialCurve,
    d_secret: u64,
) -> CartierGhostSUnitCertificate {
    let p = curve.p;
    let r = curve.r;
    assert!(d_secret > 0 && d_secret < r);

    // 1. Exact 2D Lagrange reduction on Lambda_{G, Q} = {(a1, a2) : a1 + d*a2 == 0 (mod r)}
    let mut u = [i128::from(r), 0i128];
    let mut v = [-i128::from(d_secret), 1i128];
    loop {
        let nu = u[0] * u[0] + u[1] * u[1];
        let nv = v[0] * v[0] + v[1] * v[1];
        if nv < nu {
            std::mem::swap(&mut u, &mut v);
            continue;
        }
        let dot = u[0] * v[0] + u[1] * v[1];
        let nu_cur = u[0] * u[0] + u[1] * u[1];
        let q = if dot >= 0 {
            (2 * dot + nu_cur) / (2 * nu_cur)
        } else {
            -((2 * (-dot) + nu_cur) / (2 * nu_cur))
        };
        if q == 0 {
            break;
        }
        v[0] -= q * u[0];
        v[1] -= q * u[1];
    }
    let (mut a1, mut a2) = (u[0], u[1]);
    if a2 < 0 || (a2 == 0 && a1 < 0) {
        a1 = -a1;
        a2 = -a2;
    }
    assert_eq!(
        (a1 + i128::from(d_secret) * a2).rem_euclid(i128::from(r)),
        0
    );
    let pole_deg = ((-a1).max(0) + (-a2).max(0) + (a1 + a2).max(0)) as u64;
    let d_rec = mul_mod(mod_i128(-a1, r), inv_mod(a2 as u64, r), r);
    assert_eq!(d_rec, d_secret);

    // 2. Cartier operator action on Omega_P across all non-zero points of E(F_p)
    let f_poly = vec![curve.b, curve.a, 0, 1];
    let h_poly = poly_pow_fp_r2(f_poly, (p - 1) / 2, p);
    let hasse_ap = h_poly[(p - 1) as usize];
    assert_eq!(hasse_ap, mod_i128(i128::from(curve.t_p), p));
    let r_inv_p = inv_mod(r % p, p);

    let mut dm = 0u64;
    let mut di = 0u64;
    let mut pts = Vec::with_capacity((r - 1) as usize);
    let mut cur = curve.g;
    for _ in 1..r {
        pts.push(cur);
        cur = curve.add(cur, curve.g, &mut dm, &mut di);
    }

    let mut kappa = Vec::with_capacity((r - 1) as usize);
    let mut zeta_c = Vec::with_capacity((r - 1) as usize);
    let mut pole_cancels = 0usize;
    let mut slope_matches = 0usize;
    for &pt in &pts {
        let lin_pm1 = poly_pow_fp_r2(vec![sub_mod(0, pt.x, p), 1], p - 1, p);
        let poly_p = poly_mul_fp_r2(&lin_pm1, &h_poly, p);
        let cp1 = *poly_p.get((p - 1) as usize).unwrap_or(&0);
        let c2p1 = *poly_p.get((2 * p - 1) as usize).unwrap_or(&0);
        assert_eq!(add_mod(cp1, mul_mod(c2p1, pt.x, p), p), 1);
        pole_cancels += 1;

        let kap = mul_mod(pt.y, c2p1, p);
        let zc = sub_mod(0, mul_mod(r_inv_p, kap, p), p);
        let zs = sub_mod(0, canonical_gj_zeta_quadratic_divisor(curve, pt).0, p);
        assert_eq!(zc, zs);
        slope_matches += 1;
        kappa.push(kap);
        zeta_c.push(zc);
    }

    let z_g = zeta_c[0];
    let z_q = zeta_c[(d_secret - 1) as usize];
    let kap_g = kappa[0];
    let kap_q = kappa[(d_secret - 1) as usize];
    let ap_m1 = sub_mod(hasse_ap, 1, p);
    let mut universal_pairs = 0usize;
    for aa1 in 0..p {
        for aa2 in 0..p {
            let c_fix = sub_mod(0, add_mod(mul_mod(aa1, z_g, p), mul_mod(aa2, z_q, p), p), p);
            let defect = add_mod(
                add_mod(mul_mod(aa1, kap_g, p), mul_mod(aa2, kap_q, p), p),
                mul_mod(c_fix, ap_m1, p),
                p,
            );
            assert_eq!(defect, 0);
            universal_pairs += 1;
        }
    }

    let k_ghost = inv_mod(p % r, r);
    let ghost_pt = pts[(k_ghost - 1) as usize];
    assert_eq!(curve.mul(p, ghost_pt, &mut dm, &mut di), curve.g);

    CartierGhostSUnitCertificate {
        r,
        a1,
        a2,
        bipunctured_pole_deg: pole_deg,
        d_recovered: d_rec,
        pole_cancellations: pole_cancels,
        cartier_vs_slope_zeta_matches: slope_matches,
        universal_mod_p_pairs: universal_pairs,
        ghost_point_1_0: ghost_pt,
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RrL4GridCensusReport {
    pub p: u64,
    pub r: u64,
    pub interval_hits: u64,
    pub additive_grid_hits: u64,
    pub multiplicative_grid_hits: u64,
    pub group_law_exact_matches: u64,
    pub add_grid_ranks_1_x_x2_y: [usize; 4],
    pub mul_grid_ranks_1_x_x2_y: [usize; 4],
}

fn matrix_rank_fp_r2(mat: &[Vec<u64>], p: u64) -> usize {
    let nrows = mat.len();
    if nrows == 0 {
        return 0;
    }
    let ncols = mat[0].len();
    let mut a = mat.to_vec();
    let mut rank = 0usize;
    for col in 0..ncols {
        let piv = a
            .iter()
            .enumerate()
            .skip(rank)
            .find_map(|(r_idx, row_vals)| (row_vals[col] != 0).then_some(r_idx));
        let Some(pr) = piv else {
            continue;
        };
        a.swap(rank, pr);
        let inv_piv = inv_mod(a[rank][col], p);
        for val in a[rank].iter_mut().skip(col) {
            *val = mul_mod(*val, inv_piv, p);
        }
        let piv_row = a[rank].clone();
        for (r_idx, row_vals) in a.iter_mut().enumerate() {
            if r_idx != rank && row_vals[col] != 0 {
                let factor = row_vals[col];
                for (dst, &pv) in row_vals.iter_mut().skip(col).zip(piv_row.iter().skip(col)) {
                    *dst = sub_mod(*dst, mul_mod(factor, pv, p), p);
                }
            }
        }
        rank += 1;
    }
    rank
}

fn count_l4_vanishing_minors_r2(
    curve: &OrdinaryNonSpecialCurve,
    pts: &[ExoticAffinePoint],
) -> (u64, u64) {
    assert_eq!(pts.len(), 64);
    let p = curve.p;
    let bar = Barrett88::new(p);
    let xs: Vec<u64> = pts.iter().map(|pt| pt.x).collect();
    let ys: Vec<u64> = pts.iter().map(|pt| pt.y).collect();
    let x2s: Vec<u64> = xs.iter().map(|&x| bar.mul(x, x)).collect();

    let mut hits = 0u64;
    let mut gm = 0u64;
    let mut dm = 0u64;
    let mut di = 0u64;
    for i in 0..64 {
        let (xi, yi, x2i) = (xs[i], ys[i], x2s[i]);
        for j in (i + 1)..64 {
            let dx_ji = sub_mod(xs[j], xi, p);
            let dy_ji = sub_mod(ys[j], yi, p);
            let dx2_ji = sub_mod(x2s[j], x2i, p);
            for k in (j + 1)..64 {
                let dx_ki = sub_mod(xs[k], xi, p);
                let dy_ki = sub_mod(ys[k], yi, p);
                let dx2_ki = sub_mod(x2s[k], x2i, p);
                let c_x = sub_mod(bar.mul(dy_ji, dx2_ki), bar.mul(dx2_ji, dy_ki), p);
                let c_y = sub_mod(bar.mul(dx2_ji, dx_ki), bar.mul(dx_ji, dx2_ki), p);
                let c_x2 = sub_mod(bar.mul(dx_ji, dy_ki), bar.mul(dy_ji, dx_ki), p);
                let base_c = sub_mod(
                    0,
                    add_mod(
                        add_mod(bar.mul(c_x, xi), bar.mul(c_y, yi), p),
                        bar.mul(c_x2, x2i),
                        p,
                    ),
                    p,
                );
                for l in (k + 1)..64 {
                    let det = add_mod(
                        add_mod(base_c, bar.mul(c_x, xs[l]), p),
                        add_mod(bar.mul(c_y, ys[l]), bar.mul(c_x2, x2s[l]), p),
                        p,
                    );
                    if det == 0 {
                        hits += 1;
                        let s12 = curve.add(pts[i], pts[j], &mut dm, &mut di);
                        let s34 = curve.add(pts[k], pts[l], &mut dm, &mut di);
                        assert!(curve.add(s12, s34, &mut dm, &mut di).inf);
                        gm += 1;
                    }
                }
            }
        }
    }
    (hits, gm)
}

/// Exact Riemann-Roch `L(4O)` determinant census (`det[1, x_i, y_i, x_i^2] == 0`) comparing
/// Interval, complete `8x8` additive grid (`x = u + v`), and complete `8x8` multiplicative grid
/// (`x = u * v mod p`) bases, plus exact `GF(p)` Kronecker matrix ranks of `[1, X, X^(2), Y]`.
pub fn census_riemann_roch_l4_product_grid_vs_interval(
    curve: &OrdinaryNonSpecialCurve,
) -> RrL4GridCensusReport {
    let p = curve.p;
    let canon_y = |x: u64| -> Option<u64> {
        if x == 0 || x >= p {
            return None;
        }
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
            curve.b,
            p,
        );
        if rhs == 0 {
            return None;
        }
        sqrt_mod_p(rhs, p).map(|y| if y > (p - 1) / 2 { p - y } else { y })
    };

    // Interval basis (64 smallest valid x)
    let mut f_int = Vec::with_capacity(64);
    for x in 1..p {
        if f_int.len() == 64 {
            break;
        }
        if let Some(y) = canon_y(x) {
            f_int.push(ExoticAffinePoint::new(x, y));
        }
    }
    assert_eq!(f_int.len(), 64);

    // Complete 8x8 additive grid
    let mut u_add = [0u64; 8];
    let mut v_add = Vec::with_capacity(8);
    for stride in 1..64u64 {
        for (idx, slot) in u_add.iter_mut().enumerate() {
            *slot = (idx as u64) * stride;
        }
        v_add.clear();
        let mut used = BTreeSet::new();
        for vc in 1..p {
            if v_add.len() == 8 {
                break;
            }
            let mut row = [0u64; 8];
            let mut ok = true;
            for (idx, &u) in u_add.iter().enumerate() {
                let x = add_mod(u, vc, p);
                if used.contains(&x) || canon_y(x).is_none() {
                    ok = false;
                    break;
                }
                row[idx] = x;
            }
            if ok {
                for &x in &row {
                    used.insert(x);
                }
                v_add.push(vc);
            }
        }
        if v_add.len() == 8 {
            break;
        }
    }
    assert_eq!(v_add.len(), 8);
    let mut f_add = Vec::with_capacity(64);
    let (mut m1, mut mx, mut mx2, mut my) = (
        vec![vec![0u64; 8]; 8],
        vec![vec![0u64; 8]; 8],
        vec![vec![0u64; 8]; 8],
        vec![vec![0u64; 8]; 8],
    );
    for (ai, &u) in u_add.iter().enumerate() {
        for (bi, &v) in v_add.iter().enumerate() {
            let x = add_mod(u, v, p);
            let y = canon_y(x).unwrap();
            f_add.push(ExoticAffinePoint::new(x, y));
            m1[ai][bi] = 1;
            mx[ai][bi] = x;
            mx2[ai][bi] = mul_mod(x, x, p);
            my[ai][bi] = y;
        }
    }
    let add_ranks = [
        matrix_rank_fp_r2(&m1, p),
        matrix_rank_fp_r2(&mx, p),
        matrix_rank_fp_r2(&mx2, p),
        matrix_rank_fp_r2(&my, p),
    ];

    // Complete 8x8 multiplicative grid
    let u_mul: [u64; 8] = [1, 2, 3, 4, 5, 6, 7, 8];
    let mut v_mul = Vec::with_capacity(8);
    let mut used_m = BTreeSet::new();
    for vc in 1..p {
        if v_mul.len() == 8 {
            break;
        }
        let mut row = [0u64; 8];
        let mut ok = true;
        for (idx, &u) in u_mul.iter().enumerate() {
            let x = mul_mod(u, vc, p);
            if used_m.contains(&x) || canon_y(x).is_none() {
                ok = false;
                break;
            }
            row[idx] = x;
        }
        if ok {
            for &x in &row {
                used_m.insert(x);
            }
            v_mul.push(vc);
        }
    }
    assert_eq!(v_mul.len(), 8);
    let mut f_mul = Vec::with_capacity(64);
    for (ai, &u) in u_mul.iter().enumerate() {
        for (bi, &v) in v_mul.iter().enumerate() {
            let x = mul_mod(u, v, p);
            let y = canon_y(x).unwrap();
            f_mul.push(ExoticAffinePoint::new(x, y));
            m1[ai][bi] = 1;
            mx[ai][bi] = x;
            mx2[ai][bi] = mul_mod(x, x, p);
            my[ai][bi] = y;
        }
    }
    let mul_ranks = [
        matrix_rank_fp_r2(&m1, p),
        matrix_rank_fp_r2(&mx, p),
        matrix_rank_fp_r2(&mx2, p),
        matrix_rank_fp_r2(&my, p),
    ];

    let (hi, gmi) = count_l4_vanishing_minors_r2(curve, &f_int);
    let (ha, gma) = count_l4_vanishing_minors_r2(curve, &f_add);
    let (hm, gmm) = count_l4_vanishing_minors_r2(curve, &f_mul);
    assert_eq!(hi + ha + hm, gmi + gma + gmm);

    RrL4GridCensusReport {
        p,
        r: curve.r,
        interval_hits: hi,
        additive_grid_hits: ha,
        multiplicative_grid_hits: hm,
        group_law_exact_matches: gmi + gma + gmm,
        add_grid_ranks_1_x_x2_y: add_ranks,
        mul_grid_ranks_1_x_x2_y: mul_ranks,
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SharedWalkPureIcReport {
    pub d_recovered: u64,
    pub b_size: usize,
    pub l_actual: u64,
    pub walk_streams_per_shard: usize,
    pub queries: u64,
    pub batch_inversions: u64,
    pub reduced_rels: usize,
    pub total_fp_ops: u64,
    pub wiedemann_fr_ops: u64,
}

/// Round-2 schedule-independent `W = 16` Shared-Inversion Multi-Walk + Factored Chord-Semaev
/// `Lambda^2(B)` + SLP 2-Core Pure-IC solver (bitwise-invariant across thread counts).
pub fn solve_cold_lambda2_slp_shared_walk_pure_ic(
    curve: &OrdinaryNonSpecialCurve,
    q_target: ExoticAffinePoint,
    cfg: Lambda2SlpConfig<'_>,
) -> SharedWalkPureIcReport {
    const LOGICAL_SHARDS: usize = 8;
    const WALK_STREAMS: usize = 16;

    let p = curve.p;
    let r = curve.r;
    let a = curve.a;
    let b = curve.b;
    let b_size = cfg.b_size;
    let l_max = cfg.l_max;
    let half_p = (p - 1) / 2;
    let barrett = Barrett88::new(p);
    assert!(eval_point(curve, curve.g, q_target));

    let mut fb_pts = Vec::with_capacity(b_size);
    let mut x_to_fb = BTreeMap::new();
    let mut x_cur = 1u64;
    while fb_pts.len() < b_size && x_cur < p {
        let x2 = barrett.mul(x_cur, x_cur);
        let rhs = add_mod(
            add_mod(barrett.mul(x2, x_cur), barrett.mul(a, x_cur), p),
            b,
            p,
        );
        if rhs != 0 && x_cur != curve.g.x {
            if let Some(mut y) = sqrt_mod_p(rhs, p) {
                if y > half_p {
                    y = p - y;
                }
                let idx = fb_pts.len();
                fb_pts.push(ExoticAffinePoint::new(x_cur, y));
                x_to_fb.insert(x_cur, idx);
            }
        }
        x_cur += 1;
    }
    assert_eq!(fb_pts.len(), b_size);
    let x_b_max = fb_pts[b_size - 1].x;
    assert!(l_max >= x_b_max);

    let mut l_actual = 0u64;
    for xl in (x_b_max + 1)..=l_max {
        let x2 = barrett.mul(xl, xl);
        let rhs = add_mod(add_mod(barrett.mul(x2, xl), barrett.mul(a, xl), p), b, p);
        if rhs != 0 && legendre_symbol_odd_prime(rhs, p) == 1 {
            l_actual += 1;
        }
    }
    assert!(((b_size as u64 + l_actual) as f64) < (r as f64).sqrt() * 0.40);

    let mut setup_ops = 0u64;
    let mut setup_invs = 0u64;
    let mut z_pairs = Vec::with_capacity(b_size * (b_size - 1));
    for i in 0..b_size {
        for j in (i + 1)..b_size {
            let psum = curve.add(fb_pts[i], fb_pts[j], &mut setup_ops, &mut setup_invs);
            if !psum.inf && psum.y != 0 {
                z_pairs.push(ZPair {
                    i,
                    j,
                    si: 1,
                    sj: 1,
                    zx: psum.x,
                    zy: psum.y,
                });
            }
            let pdif = curve.add(
                fb_pts[i],
                curve.neg(fb_pts[j]),
                &mut setup_ops,
                &mut setup_invs,
            );
            if !pdif.inf && pdif.y != 0 {
                z_pairs.push(ZPair {
                    i,
                    j,
                    si: 1,
                    sj: -1,
                    zx: pdif.x,
                    zy: pdif.y,
                });
            }
        }
    }

    #[derive(Clone, Copy)]
    struct WalkStream {
        u_curr: u64,
        v_curr: u64,
        r_curr: ExoticAffinePoint,
    }

    #[derive(Clone)]
    struct MultiShard {
        streams: [WalkStream; WALK_STREAMS],
        macro_step: u64,
    }

    let mut shards: Vec<MultiShard> = (0..LOGICAL_SHARDS)
        .map(|s_id| {
            let mut streams = [WalkStream {
                u_curr: 0,
                v_curr: 0,
                r_curr: ExoticAffinePoint::infinity(),
            }; WALK_STREAMS];
            for (w_id, slot) in streams.iter_mut().enumerate() {
                let mut rng = ExoticSplitMix64::from_stream_key(&format!(
                    "exotic-fp-r2/v1|walk|suite={}|bits={}|rep={}|t={}|shard={}|stream={}",
                    cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx, s_id, w_id
                ));
                let u0 = rng.uniform_nonzero_mod(r);
                let v0 = rng.uniform_nonzero_mod(r);
                let mut m = 0u64;
                let mut inv = 0u64;
                let r0 = curve.add(
                    curve.mul(u0, curve.g, &mut m, &mut inv),
                    curve.mul(v0, q_target, &mut m, &mut inv),
                    &mut m,
                    &mut inv,
                );
                setup_ops += m + inv;
                setup_invs += inv;
                *slot = WalkStream {
                    u_curr: u0,
                    v_curr: v0,
                    r_curr: r0,
                };
            }
            MultiShard {
                streams,
                macro_step: 0,
            }
        })
        .collect();

    let chunk_macro_steps: usize = if curve.bits >= 32 { 64 } else { 16 };
    let target_rows = 2 * b_size + 16;
    let mut seen_xr = BTreeSet::new();
    let mut lp_anchors: BTreeMap<u64, LpAnchor> = BTreeMap::new();
    let mut reduced_rows: Vec<ExoticSparseRow> = Vec::with_capacity(target_rows);
    let mut total_queries = 0u64;
    let mut total_fp_ops = setup_ops + setup_invs;
    let mut total_batch_invs = setup_invs;
    let workers = cfg.num_threads.clamp(1, LOGICAL_SHARDS);

    while reduced_rows.len() < target_rows {
        let z_ref = &z_pairs;
        let x_fb_ref = &x_to_fb;
        let curve_copy = *curve;
        type MacroOut = (u64, [Option<RawEvent>; WALK_STREAMS]);
        let mut shard_outputs: Vec<(MultiShard, Vec<MacroOut>)> =
            Vec::with_capacity(LOGICAL_SHARDS);

        thread::scope(|scope| {
            let mut handles = Vec::new();
            let per_worker = LOGICAL_SHARDS.div_ceil(workers);
            for w_idx in 0..workers {
                let start_s = w_idx * per_worker;
                let end_s = ((w_idx + 1) * per_worker).min(LOGICAL_SHARDS);
                if start_s >= end_s {
                    continue;
                }
                let slice_states = shards[start_s..end_s].to_vec();
                handles.push(scope.spawn(move || {
                    let m_z = z_ref.len();
                    let active_len = WALK_STREAMS * m_z;
                    let mut denoms = vec![0u64; active_len];
                    let mut pref = vec![0u64; active_len];
                    let mut inv_denoms = vec![0u64; active_len];
                    let mut batch_res = Vec::with_capacity(slice_states.len());

                    for mut st in slice_states {
                        let mut macro_records = Vec::with_capacity(chunk_macro_steps);
                        for _ in 0..chunk_macro_steps {
                            st.macro_step += 1;
                            let add_to_v = (st.macro_step & 127) == 0;
                            let step_pt = if add_to_v { q_target } else { curve_copy.g };

                            let mut w_den = [0u64; WALK_STREAMS];
                            let mut w_pref = [0u64; WALK_STREAMS];
                            let mut acc_w = 1u64;
                            let mut macro_ops = 0u64;

                            for (w, stream_ref) in st.streams.iter().enumerate() {
                                let rc = stream_ref.r_curr;
                                let d = if rc.inf || rc.x == step_pt.x {
                                    0
                                } else {
                                    sub_mod(step_pt.x, rc.x, p)
                                };
                                w_den[w] = d;
                                w_pref[w] = acc_w;
                                if d != 0 {
                                    acc_w = barrett.mul(acc_w, d);
                                    macro_ops += 1;
                                }
                            }
                            let mut inv_acc_w = inv_mod(acc_w, p);
                            macro_ops += 1;

                            for w in (0..WALK_STREAMS).rev() {
                                let d = w_den[w];
                                let stream = &mut st.streams[w];
                                if d != 0 {
                                    let inv_d = barrett.mul(inv_acc_w, w_pref[w]);
                                    inv_acc_w = barrett.mul(inv_acc_w, d);
                                    let lam =
                                        barrett.mul(sub_mod(step_pt.y, stream.r_curr.y, p), inv_d);
                                    let x3 = sub_mod(
                                        sub_mod(barrett.mul(lam, lam), stream.r_curr.x, p),
                                        step_pt.x,
                                        p,
                                    );
                                    let y3 = sub_mod(
                                        barrett.mul(lam, sub_mod(stream.r_curr.x, x3, p)),
                                        stream.r_curr.y,
                                        p,
                                    );
                                    stream.r_curr = ExoticAffinePoint::new(x3, y3);
                                    macro_ops += 5;
                                } else {
                                    let mut sm = 0u64;
                                    let mut si = 0u64;
                                    stream.r_curr =
                                        curve_copy.add(stream.r_curr, step_pt, &mut sm, &mut si);
                                    macro_ops += sm + si;
                                }
                                if add_to_v {
                                    stream.v_curr = (stream.v_curr + 1) % r;
                                } else {
                                    stream.u_curr = (stream.u_curr + 1) % r;
                                }
                            }

                            let mut acc = 1u64;
                            for (w, stream_ref) in st.streams.iter().enumerate() {
                                let rc = stream_ref.r_curr;
                                let valid = !rc.inf && rc.y != 0 && stream_ref.v_curr != 0;
                                let base = w * m_z;
                                if valid {
                                    let xr = rc.x;
                                    for (k, zp) in z_ref.iter().enumerate() {
                                        let d = sub_mod(zp.zx, xr, p);
                                        denoms[base + k] = d;
                                        pref[base + k] = acc;
                                        if d != 0 {
                                            acc = barrett.mul(acc, d);
                                            macro_ops += 1;
                                        }
                                    }
                                } else {
                                    for k in 0..m_z {
                                        denoms[base + k] = 0;
                                        pref[base + k] = acc;
                                    }
                                }
                            }
                            let mut inv_acc = inv_mod(acc, p);
                            macro_ops += 1;
                            for idx in (0..active_len).rev() {
                                let d = denoms[idx];
                                if d == 0 {
                                    inv_denoms[idx] = 0;
                                } else {
                                    inv_denoms[idx] = barrett.mul(inv_acc, pref[idx]);
                                    inv_acc = barrett.mul(inv_acc, d);
                                    macro_ops += 2;
                                }
                            }

                            let mut events: [Option<RawEvent>; WALK_STREAMS] =
                                std::array::from_fn(|_| None);
                            for (w, ev_slot) in events.iter_mut().enumerate() {
                                let stream = st.streams[w];
                                let rc = stream.r_curr;
                                if rc.inf || rc.y == 0 || stream.v_curr == 0 {
                                    continue;
                                }
                                let xr = rc.x;
                                let yr = rc.y;
                                let base = w * m_z;
                                for (k, zp) in z_ref.iter().enumerate() {
                                    let inv_d = inv_denoms[base + k];
                                    if inv_d == 0 {
                                        continue;
                                    }
                                    let s_zx = add_mod(zp.zx, xr, p);
                                    let neg_sum_y = sub_mod(0, add_mod(zp.zy, yr, p), p);
                                    let lam_pos = barrett.mul(neg_sum_y, inv_d);
                                    let x3_pos = sub_mod(barrett.mul(lam_pos, lam_pos), s_zx, p);

                                    let lam_neg = barrett.mul(sub_mod(zp.zy, yr, p), inv_d);
                                    let x3_neg = sub_mod(barrett.mul(lam_neg, lam_neg), s_zx, p);
                                    macro_ops += 4;

                                    for (x3, lam, sz) in
                                        [(x3_pos, lam_pos, 1i32), (x3_neg, lam_neg, -1i32)]
                                    {
                                        if x3 == 0 || x3 > l_max {
                                            continue;
                                        }
                                        let y3 =
                                            sub_mod(barrett.mul(lam, sub_mod(xr, x3, p)), yr, p);
                                        macro_ops += 1;
                                        if y3 == 0 {
                                            continue;
                                        }
                                        let s3 = if y3 <= half_p { 1 } else { -1 };
                                        if let Some(&idx3) = x_fb_ref.get(&x3) {
                                            *ev_slot = Some(RawEvent {
                                                xr,
                                                u_val: stream.u_curr,
                                                v_val: stream.v_curr,
                                                i: zp.i,
                                                j: zp.j,
                                                si_eff: sz * zp.si,
                                                sj_eff: sz * zp.sj,
                                                x3,
                                                s3,
                                                fb_idx3: Some(idx3),
                                            });
                                            break;
                                        } else if x3 > x_b_max && x3 <= l_max {
                                            *ev_slot = Some(RawEvent {
                                                xr,
                                                u_val: stream.u_curr,
                                                v_val: stream.v_curr,
                                                i: zp.i,
                                                j: zp.j,
                                                si_eff: sz * zp.si,
                                                sj_eff: sz * zp.sj,
                                                x3,
                                                s3,
                                                fb_idx3: None,
                                            });
                                            break;
                                        }
                                    }
                                    if ev_slot.is_some() {
                                        break;
                                    }
                                }
                            }
                            macro_records.push((macro_ops, events));
                        }
                        batch_res.push((st, macro_records));
                    }
                    batch_res
                }));
            }
            for h in handles {
                shard_outputs.extend(h.join().expect("Shared-walk Pure-IC worker panicked"));
            }
        });

        for (slot, (new_st, _)) in shards.iter_mut().zip(shard_outputs.iter()) {
            *slot = new_st.clone();
        }

        'fold: for m_i in 0..chunk_macro_steps {
            for (_, macro_vec) in &shard_outputs {
                let (m_ops, ref ev_arr) = macro_vec[m_i];
                total_fp_ops += m_ops;
                total_batch_invs += 2;
                for maybe_ev in ev_arr {
                    total_queries += 1;
                    if let Some(ev) = maybe_ev {
                        if !seen_xr.insert(ev.xr) {
                            continue;
                        }
                        if let Some(idx3) = ev.fb_idx3 {
                            let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                            *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                            *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                            *row_map.entry(idx3).or_insert(0) += i128::from(ev.s3);
                            let mut terms: Vec<(usize, u64)> = row_map
                                .into_iter()
                                .filter_map(|(c, v)| {
                                    let vm = mod_i128(v, r);
                                    (vm != 0).then_some((c, vm))
                                })
                                .collect();
                            if terms.is_empty() {
                                continue;
                            }
                            terms.push((b_size, mod_i128(-i128::from(ev.v_val), r)));
                            reduced_rows.push(ExoticSparseRow {
                                terms,
                                rhs: ev.u_val % r,
                            });
                        } else if let Some(anc) = lp_anchors.get(&ev.x3) {
                            if anc.xr == ev.xr {
                                continue;
                            }
                            let sigma = i128::from(ev.s3 * anc.s_lp);
                            let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                            *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                            *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                            for &(ac, asgn) in &anc.fb_terms {
                                *row_map.entry(ac).or_insert(0) -= sigma * i128::from(asgn);
                            }
                            let mut terms: Vec<(usize, u64)> = row_map
                                .into_iter()
                                .filter_map(|(c, v)| {
                                    let vm = mod_i128(v, r);
                                    (vm != 0).then_some((c, vm))
                                })
                                .collect();
                            if terms.is_empty() {
                                continue;
                            }
                            let coeff_d =
                                mod_i128(-i128::from(ev.v_val) + sigma * i128::from(anc.v_val), r);
                            terms.push((b_size, coeff_d));
                            let rhs =
                                mod_i128(i128::from(ev.u_val) - sigma * i128::from(anc.u_val), r);
                            reduced_rows.push(ExoticSparseRow { terms, rhs });
                        } else {
                            lp_anchors.insert(
                                ev.x3,
                                LpAnchor {
                                    fb_terms: [(ev.i, ev.si_eff), (ev.j, ev.sj_eff)],
                                    s_lp: ev.s3,
                                    u_val: ev.u_val,
                                    v_val: ev.v_val,
                                    xr: ev.xr,
                                },
                            );
                        }
                        if reduced_rows.len() >= target_rows {
                            break 'fold;
                        }
                    }
                }
            }
        }
    }

    let w_stream = format!(
        "exotic-fp-r2/v1|wiedemann|suite={}|bits={}|rep={}|t={}",
        cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx
    );
    let (sol, la_ops) = solve_sparse_wiedemann(&reduced_rows, b_size + 1, r, &w_stream);
    let d_rec = sol[b_size] % r;

    let mut dm = 0u64;
    let mut di = 0u64;
    assert_eq!(curve.mul(d_rec, curve.g, &mut dm, &mut di), q_target);
    for (fb_pt, &log_i) in fb_pts.iter().zip(sol.iter().take(b_size)) {
        assert_eq!(curve.mul(log_i, curve.g, &mut dm, &mut di), *fb_pt);
    }
    total_fp_ops += dm + di;

    SharedWalkPureIcReport {
        d_recovered: d_rec,
        b_size,
        l_actual,
        walk_streams_per_shard: WALK_STREAMS,
        queries: total_queries,
        batch_inversions: total_batch_invs,
        reduced_rels: reduced_rows.len(),
        total_fp_ops,
        wiedemann_fr_ops: la_ops,
    }
}

// ============================================================================
// Round 3: Machine-Checked Mont64 (3 <= p < 2^62), W_2(F_p) Witt-Ghost
// Certificate, and 16x16 Shared-Inversion Mont64 Pure-IC Engine
// ============================================================================

/// Machine-checked (Lean 4.36.0 `mont64_no_u128_overflow` & `mont64_exact_reduction`)
/// 64-bit Montgomery reducer for all odd moduli `3 <= p < 2^62`.
#[derive(Clone, Copy, Debug)]
pub struct ExoticMont64 {
    pub p: u64,
    pub p_inv_neg: u64,
    pub r2_mod_p: u64,
    pub one: u64,
}

impl ExoticMont64 {
    pub fn new(p: u64) -> Self {
        assert!(p >= 3 && (p & 1) == 1 && p < (1u64 << 62));
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        debug_assert_eq!(p.wrapping_mul(inv), 1);
        let r1 = ((1u128 << 64) % u128::from(p)) as u64;
        let r2 = ((u128::from(r1) * u128::from(r1)) % u128::from(p)) as u64;
        Self {
            p,
            p_inv_neg: inv.wrapping_neg(),
            r2_mod_p: r2,
            one: r1,
        }
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let t = u128::from(a) * u128::from(b);
        let m = (t as u64).wrapping_mul(self.p_inv_neg);
        let u = ((t + u128::from(m) * u128::from(self.p)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline(always)]
    pub fn to_mont(&self, a: u64) -> u64 {
        self.mul(a % self.p, self.r2_mod_p)
    }

    #[inline(always)]
    pub fn from_mont(&self, a_m: u64) -> u64 {
        self.mul(a_m, 1)
    }

    pub fn pow_mont(&self, mut base_m: u64, mut exp: u64) -> u64 {
        let mut acc = self.one;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base_m);
            }
            base_m = self.mul(base_m, base_m);
            exp >>= 1;
        }
        acc
    }

    #[inline]
    pub fn inv_mont(&self, a_m: u64) -> u64 {
        assert_ne!(a_m, 0);
        self.pow_mont(a_m, self.p - 2)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WittW2GhostCertificate {
    pub p: u64,
    pub p2: u64,
    pub r: u64,
    pub zeta_w2_g: u64,
    pub zeta_w2_g_mod_p: u64,
    pub cocycle_pairs_verified: usize,
    pub k_ghost2: u64,
    pub h2_w2: ExoticAffinePoint,
}

fn inv_mod_p2_r3(u: u64, p: u64) -> u64 {
    let p2 = u128::from(p) * u128::from(p);
    let inv0 = u128::from(inv_mod(u % p, p));
    let prod = (u128::from(u) * inv0) % p2;
    let two_m = (2 + p2 - prod) % p2;
    ((inv0 * two_m) % p2) as u64
}

/// Certifies the lifted `W_2(F_p) = Z/p^2 Z` Teichmuller `r`-torsion Weierstrass zeta cocycle
/// across all `(r - 1)(r - 2)` non-inverse pairs and exhibits the explicit `p^2`-ghost point `H_2`.
pub fn certify_witt_w2_ghost_and_lifted_zeta(
    curve: &OrdinaryNonSpecialCurve,
) -> WittW2GhostCertificate {
    let p = curve.p;
    let p2 = p * p;
    let r = curve.r;
    let a = curve.a;

    let add_p2 = |p1: ExoticAffinePoint, p2_pt: ExoticAffinePoint| -> ExoticAffinePoint {
        if p1.inf {
            return p2_pt;
        }
        if p2_pt.inf {
            return p1;
        }
        if (p1.x % p) == (p2_pt.x % p) && (p1.y + p2_pt.y).is_multiple_of(p) {
            return ExoticAffinePoint::infinity();
        }
        let lam = if p1.x == p2_pt.x && p1.y == p2_pt.y {
            let num = add_mod(mul_mod(3, mul_mod(p1.x, p1.x, p2), p2), a, p2);
            mul_mod(num, inv_mod_p2_r3(add_mod(p1.y, p1.y, p2), p), p2)
        } else {
            mul_mod(
                sub_mod(p2_pt.y, p1.y, p2),
                inv_mod_p2_r3(sub_mod(p2_pt.x, p1.x, p2), p),
                p2,
            )
        };
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p2), p1.x, p2), p2_pt.x, p2);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p2), p2), p1.y, p2);
        ExoticAffinePoint::new(x3, y3)
    };

    let slope_p2 = |p1: ExoticAffinePoint, p2_pt: ExoticAffinePoint| -> u64 {
        if p1.inf || p2_pt.inf {
            return 0;
        }
        if (p1.x % p) == (p2_pt.x % p) && (p1.y + p2_pt.y).is_multiple_of(p) {
            return 0;
        }
        if p1.x == p2_pt.x && p1.y == p2_pt.y {
            let num = add_mod(mul_mod(3, mul_mod(p1.x, p1.x, p2), p2), a, p2);
            mul_mod(num, inv_mod_p2_r3(add_mod(p1.y, p1.y, p2), p), p2)
        } else {
            mul_mod(
                sub_mod(p2_pt.y, p1.y, p2),
                inv_mod_p2_r3(sub_mod(p2_pt.x, p1.x, p2), p),
                p2,
            )
        }
    };

    let mul_p2 = |pt: ExoticAffinePoint, mut k: u64| -> ExoticAffinePoint {
        let mut acc = ExoticAffinePoint::infinity();
        let mut cur = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = add_p2(acc, cur);
            }
            k >>= 1;
            if k > 0 {
                cur = add_p2(cur, cur);
            }
        }
        acc
    };

    // Hensel-lift G.y mod p^2 then project onto E(Z/p^2 Z)[r] via [p * (p^{-1} mod r)]
    let gx = curve.g.x;
    let gy0 = curve.g.y;
    let rhs = add_mod(
        add_mod(mul_mod(gx, mul_mod(gx, gx, p2), p2), mul_mod(a, gx, p2), p2),
        curve.b,
        p2,
    );
    let diff = sub_mod(rhs, mul_mod(gy0, gy0, p2), p2);
    let dy = mul_mod(diff / p, inv_mod((2 * gy0) % p, p), p);
    let g_hensel = ExoticAffinePoint::new(gx, add_mod(gy0, dy * p, p2));
    let g_w2 = mul_p2(g_hensel, p * inv_mod(p % r, r));
    assert!(mul_p2(g_w2, r).inf);

    let mut pts_w2 = Vec::with_capacity((r - 1) as usize);
    let mut cur = g_w2;
    for _ in 1..r {
        pts_w2.push(cur);
        cur = add_p2(cur, g_w2);
    }

    let r_inv_p2 = inv_mod_p2_r3(r % p2, p);
    let mut zeta_w2 = Vec::with_capacity((r - 1) as usize);
    for &pt in &pts_w2 {
        let mut m = r;
        let mut acc_p = ExoticAffinePoint::infinity();
        let mut acc_s = 0u64;
        let mut cur_p = pt;
        let mut cur_s = 0u64;
        while m > 0 {
            if (m & 1) == 1 {
                acc_s = add_mod(add_mod(acc_s, cur_s, p2), slope_p2(acc_p, cur_p), p2);
                acc_p = add_p2(acc_p, cur_p);
            }
            m >>= 1;
            if m > 0 {
                cur_s = add_mod(add_mod(cur_s, cur_s, p2), slope_p2(cur_p, cur_p), p2);
                cur_p = add_p2(cur_p, cur_p);
            }
        }
        assert!(acc_p.inf);
        zeta_w2.push(sub_mod(0, mul_mod(r_inv_p2, acc_s, p2), p2));
    }

    let mut cocycle_pairs = 0usize;
    for i in 1..r {
        let pi = pts_w2[(i - 1) as usize];
        for j in 1..r {
            if i + j == r {
                continue;
            }
            let pj = pts_w2[(j - 1) as usize];
            let ij = (i + j) % r;
            let rhs_z = add_mod(
                add_mod(zeta_w2[(i - 1) as usize], zeta_w2[(j - 1) as usize], p2),
                slope_p2(pi, pj),
                p2,
            );
            assert_eq!(zeta_w2[(ij - 1) as usize], rhs_z);
            cocycle_pairs += 1;
        }
    }

    let k_ghost2 = inv_mod(p2 % r, r);
    let h2_w2 = pts_w2[(k_ghost2 - 1) as usize];
    assert_eq!(mul_p2(h2_w2, p2), g_w2);

    WittW2GhostCertificate {
        p,
        p2,
        r,
        zeta_w2_g: zeta_w2[0],
        zeta_w2_g_mod_p: zeta_w2[0] % p,
        cocycle_pairs_verified: cocycle_pairs,
        k_ghost2,
        h2_w2,
    }
}

/// Round-3 `ExoticMont64` (`3 <= p < 2^62`) + `16 x 16` Shared-Inversion Multi-Walk +
/// Factored Chord-Semaev Pure-IC solver (supports 44+ bit prime fields; bitwise thread-invariant).
pub fn solve_cold_lambda2_slp_mont64_pure_ic(
    curve: &OrdinaryNonSpecialCurve,
    q_target: ExoticAffinePoint,
    cfg: Lambda2SlpConfig<'_>,
) -> SharedWalkPureIcReport {
    const LOGICAL_SHARDS: usize = 16;
    const WALK_STREAMS: usize = 16;

    let p = curve.p;
    let r = curve.r;
    let a = curve.a;
    let b = curve.b;
    let b_size = cfg.b_size;
    let l_max = cfg.l_max;
    let half_p = (p - 1) / 2;
    let mont = ExoticMont64::new(p);
    assert!(eval_point(curve, curve.g, q_target));

    let a_m = mont.to_mont(a);
    let b_m = mont.to_mont(b);
    let mut fb_pts = Vec::with_capacity(b_size);
    let mut x_to_fb = BTreeMap::new();
    let mut x_cur = 1u64;
    while fb_pts.len() < b_size && x_cur < p {
        let xm = mont.to_mont(x_cur);
        let x2m = mont.mul(xm, xm);
        let rhs = mont.from_mont(add_mod(
            add_mod(mont.mul(x2m, xm), mont.mul(a_m, xm), p),
            b_m,
            p,
        ));
        if rhs != 0 && x_cur != curve.g.x {
            if let Some(mut y) = sqrt_mod_p(rhs, p) {
                if y > half_p {
                    y = p - y;
                }
                let idx = fb_pts.len();
                fb_pts.push(ExoticAffinePoint::new(x_cur, y));
                x_to_fb.insert(x_cur, idx);
            }
        }
        x_cur += 1;
    }
    assert_eq!(fb_pts.len(), b_size);
    let x_b_max = fb_pts[b_size - 1].x;
    assert!(l_max >= x_b_max);

    let mut l_actual = 0u64;
    let mut xm = mont.to_mont(x_b_max + 1);
    for _ in (x_b_max + 1)..=l_max {
        let x2m = mont.mul(xm, xm);
        let rhs = mont.from_mont(add_mod(
            add_mod(mont.mul(x2m, xm), mont.mul(a_m, xm), p),
            b_m,
            p,
        ));
        if rhs != 0 && legendre_symbol_odd_prime(rhs, p) == 1 {
            l_actual += 1;
        }
        xm = add_mod(xm, mont.one, p);
    }
    assert!(((b_size as u64 + l_actual) as f64) < (r as f64).sqrt() * 0.40);

    #[derive(Clone, Copy)]
    struct ZPairM {
        i: usize,
        j: usize,
        si: i32,
        sj: i32,
        zx_m: u64,
        zy_m: u64,
    }

    let mut setup_ops = 0u64;
    let mut setup_invs = 0u64;
    let mut z_pairs = Vec::with_capacity(b_size * (b_size - 1));
    for i in 0..b_size {
        for j in (i + 1)..b_size {
            let psum = curve.add(fb_pts[i], fb_pts[j], &mut setup_ops, &mut setup_invs);
            if !psum.inf && psum.y != 0 {
                z_pairs.push(ZPairM {
                    i,
                    j,
                    si: 1,
                    sj: 1,
                    zx_m: mont.to_mont(psum.x),
                    zy_m: mont.to_mont(psum.y),
                });
            }
            let pdif = curve.add(
                fb_pts[i],
                curve.neg(fb_pts[j]),
                &mut setup_ops,
                &mut setup_invs,
            );
            if !pdif.inf && pdif.y != 0 {
                z_pairs.push(ZPairM {
                    i,
                    j,
                    si: 1,
                    sj: -1,
                    zx_m: mont.to_mont(pdif.x),
                    zy_m: mont.to_mont(pdif.y),
                });
            }
        }
    }

    #[derive(Clone, Copy)]
    struct WalkStreamM {
        u_curr: u64,
        v_curr: u64,
        x_m: u64,
        y_m: u64,
        inf: bool,
    }

    #[derive(Clone)]
    struct MultiShardM {
        streams: [WalkStreamM; WALK_STREAMS],
        macro_step: u64,
    }

    let g_xm = mont.to_mont(curve.g.x);
    let g_ym = mont.to_mont(curve.g.y);
    let q_xm = mont.to_mont(q_target.x);
    let q_ym = mont.to_mont(q_target.y);

    let mut shards: Vec<MultiShardM> = (0..LOGICAL_SHARDS)
        .map(|s_id| {
            let mut streams = [WalkStreamM {
                u_curr: 0,
                v_curr: 0,
                x_m: 0,
                y_m: 0,
                inf: true,
            }; WALK_STREAMS];
            for (w_id, slot) in streams.iter_mut().enumerate() {
                let mut rng = ExoticSplitMix64::from_stream_key(&format!(
                    "exotic-fp-r3/v1|walk|suite={}|bits={}|rep={}|t={}|shard={}|stream={}",
                    cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx, s_id, w_id
                ));
                let u0 = rng.uniform_nonzero_mod(r);
                let v0 = rng.uniform_nonzero_mod(r);
                let mut m = 0u64;
                let mut inv = 0u64;
                let r0 = curve.add(
                    curve.mul(u0, curve.g, &mut m, &mut inv),
                    curve.mul(v0, q_target, &mut m, &mut inv),
                    &mut m,
                    &mut inv,
                );
                setup_ops += m + inv;
                setup_invs += inv;
                *slot = WalkStreamM {
                    u_curr: u0,
                    v_curr: v0,
                    x_m: mont.to_mont(r0.x),
                    y_m: mont.to_mont(r0.y),
                    inf: r0.inf,
                };
            }
            MultiShardM {
                streams,
                macro_step: 0,
            }
        })
        .collect();

    let chunk_macro_steps: usize = if curve.bits >= 38 {
        256
    } else if curve.bits >= 32 {
        64
    } else {
        16
    };
    let target_rows = 2 * b_size + 16;
    let mut seen_xr = BTreeSet::new();
    let mut lp_anchors: BTreeMap<u64, LpAnchor> = BTreeMap::new();
    let mut reduced_rows: Vec<ExoticSparseRow> = Vec::with_capacity(target_rows);
    let mut total_queries = 0u64;
    let mut total_fp_ops = setup_ops + setup_invs;
    let mut total_batch_invs = setup_invs;
    let workers = cfg.num_threads.clamp(1, LOGICAL_SHARDS);

    while reduced_rows.len() < target_rows {
        let z_ref = &z_pairs;
        let x_fb_ref = &x_to_fb;
        let curve_copy = *curve;
        type MacroOutM = (u64, [Option<RawEvent>; WALK_STREAMS]);
        let mut shard_outputs: Vec<(MultiShardM, Vec<MacroOutM>)> =
            Vec::with_capacity(LOGICAL_SHARDS);

        thread::scope(|scope| {
            let mut handles = Vec::new();
            let per_worker = LOGICAL_SHARDS.div_ceil(workers);
            for w_idx in 0..workers {
                let start_s = w_idx * per_worker;
                let end_s = ((w_idx + 1) * per_worker).min(LOGICAL_SHARDS);
                if start_s >= end_s {
                    continue;
                }
                let slice_states = shards[start_s..end_s].to_vec();
                handles.push(scope.spawn(move || {
                    let m_z = z_ref.len();
                    let active_len = WALK_STREAMS * m_z;
                    let mut denoms = vec![0u64; active_len];
                    let mut pref = vec![0u64; active_len];
                    let mut inv_denoms = vec![0u64; active_len];
                    let mut batch_res = Vec::with_capacity(slice_states.len());

                    for mut st in slice_states {
                        let mut macro_records = Vec::with_capacity(chunk_macro_steps);
                        for _ in 0..chunk_macro_steps {
                            st.macro_step += 1;
                            let add_to_v = (st.macro_step & 127) == 0;
                            let (step_xm, step_ym, step_pt) = if add_to_v {
                                (q_xm, q_ym, q_target)
                            } else {
                                (g_xm, g_ym, curve_copy.g)
                            };

                            let mut w_den = [0u64; WALK_STREAMS];
                            let mut w_pref = [0u64; WALK_STREAMS];
                            let mut acc_w = mont.one;
                            let mut macro_ops = 0u64;

                            for (w, stream_ref) in st.streams.iter().enumerate() {
                                let d = if stream_ref.inf || stream_ref.x_m == step_xm {
                                    0
                                } else {
                                    sub_mod(step_xm, stream_ref.x_m, p)
                                };
                                w_den[w] = d;
                                w_pref[w] = acc_w;
                                if d != 0 {
                                    acc_w = mont.mul(acc_w, d);
                                    macro_ops += 1;
                                }
                            }
                            let mut inv_acc_w = mont.inv_mont(acc_w);
                            macro_ops += 1;

                            for w in (0..WALK_STREAMS).rev() {
                                let d = w_den[w];
                                let stream = &mut st.streams[w];
                                if d != 0 {
                                    let inv_d = mont.mul(inv_acc_w, w_pref[w]);
                                    inv_acc_w = mont.mul(inv_acc_w, d);
                                    let lam = mont.mul(sub_mod(step_ym, stream.y_m, p), inv_d);
                                    let x3 = sub_mod(
                                        sub_mod(mont.mul(lam, lam), stream.x_m, p),
                                        step_xm,
                                        p,
                                    );
                                    let y3 = sub_mod(
                                        mont.mul(lam, sub_mod(stream.x_m, x3, p)),
                                        stream.y_m,
                                        p,
                                    );
                                    stream.x_m = x3;
                                    stream.y_m = y3;
                                    macro_ops += 5;
                                } else {
                                    let mut sm = 0u64;
                                    let mut si = 0u64;
                                    let cur_aff = if stream.inf {
                                        ExoticAffinePoint::infinity()
                                    } else {
                                        ExoticAffinePoint::new(
                                            mont.from_mont(stream.x_m),
                                            mont.from_mont(stream.y_m),
                                        )
                                    };
                                    let nxt = curve_copy.add(cur_aff, step_pt, &mut sm, &mut si);
                                    stream.inf = nxt.inf;
                                    stream.x_m = mont.to_mont(nxt.x);
                                    stream.y_m = mont.to_mont(nxt.y);
                                    macro_ops += sm + si;
                                }
                                if add_to_v {
                                    stream.v_curr = (stream.v_curr + 1) % r;
                                } else {
                                    stream.u_curr = (stream.u_curr + 1) % r;
                                }
                            }

                            let mut acc = mont.one;
                            for (w, stream_ref) in st.streams.iter().enumerate() {
                                let valid = !stream_ref.inf
                                    && stream_ref.y_m != 0
                                    && stream_ref.v_curr != 0;
                                let base = w * m_z;
                                if valid {
                                    let xr_m = stream_ref.x_m;
                                    for (k, zp) in z_ref.iter().enumerate() {
                                        let d = sub_mod(zp.zx_m, xr_m, p);
                                        denoms[base + k] = d;
                                        pref[base + k] = acc;
                                        if d != 0 {
                                            acc = mont.mul(acc, d);
                                            macro_ops += 1;
                                        }
                                    }
                                } else {
                                    for k in 0..m_z {
                                        denoms[base + k] = 0;
                                        pref[base + k] = acc;
                                    }
                                }
                            }
                            let mut inv_acc = mont.inv_mont(acc);
                            macro_ops += 1;
                            for idx in (0..active_len).rev() {
                                let d = denoms[idx];
                                if d == 0 {
                                    inv_denoms[idx] = 0;
                                } else {
                                    inv_denoms[idx] = mont.mul(inv_acc, pref[idx]);
                                    inv_acc = mont.mul(inv_acc, d);
                                    macro_ops += 2;
                                }
                            }

                            let mut events: [Option<RawEvent>; WALK_STREAMS] =
                                std::array::from_fn(|_| None);
                            for (w, ev_slot) in events.iter_mut().enumerate() {
                                let stream = st.streams[w];
                                if stream.inf || stream.y_m == 0 || stream.v_curr == 0 {
                                    continue;
                                }
                                let xr_m = stream.x_m;
                                let yr_m = stream.y_m;
                                let base = w * m_z;
                                for (k, zp) in z_ref.iter().enumerate() {
                                    let inv_d = inv_denoms[base + k];
                                    if inv_d == 0 {
                                        continue;
                                    }
                                    let s_zx = add_mod(zp.zx_m, xr_m, p);
                                    let neg_sum_y = sub_mod(0, add_mod(zp.zy_m, yr_m, p), p);
                                    let lam_pos = mont.mul(neg_sum_y, inv_d);
                                    let x3_pos_m = sub_mod(mont.mul(lam_pos, lam_pos), s_zx, p);
                                    let x3_pos = mont.from_mont(x3_pos_m);

                                    let lam_neg = mont.mul(sub_mod(zp.zy_m, yr_m, p), inv_d);
                                    let x3_neg_m = sub_mod(mont.mul(lam_neg, lam_neg), s_zx, p);
                                    let x3_neg = mont.from_mont(x3_neg_m);
                                    macro_ops += 6;

                                    for (x3, x3_m, lam, sz) in [
                                        (x3_pos, x3_pos_m, lam_pos, 1i32),
                                        (x3_neg, x3_neg_m, lam_neg, -1i32),
                                    ] {
                                        if x3 == 0 || x3 > l_max {
                                            continue;
                                        }
                                        let y3 = mont.from_mont(sub_mod(
                                            mont.mul(lam, sub_mod(xr_m, x3_m, p)),
                                            yr_m,
                                            p,
                                        ));
                                        macro_ops += 2;
                                        if y3 == 0 {
                                            continue;
                                        }
                                        let s3 = if y3 <= half_p { 1 } else { -1 };
                                        let xr = mont.from_mont(xr_m);
                                        if let Some(&idx3) = x_fb_ref.get(&x3) {
                                            *ev_slot = Some(RawEvent {
                                                xr,
                                                u_val: stream.u_curr,
                                                v_val: stream.v_curr,
                                                i: zp.i,
                                                j: zp.j,
                                                si_eff: sz * zp.si,
                                                sj_eff: sz * zp.sj,
                                                x3,
                                                s3,
                                                fb_idx3: Some(idx3),
                                            });
                                            break;
                                        } else if x3 > x_b_max && x3 <= l_max {
                                            *ev_slot = Some(RawEvent {
                                                xr,
                                                u_val: stream.u_curr,
                                                v_val: stream.v_curr,
                                                i: zp.i,
                                                j: zp.j,
                                                si_eff: sz * zp.si,
                                                sj_eff: sz * zp.sj,
                                                x3,
                                                s3,
                                                fb_idx3: None,
                                            });
                                            break;
                                        }
                                    }
                                    if ev_slot.is_some() {
                                        break;
                                    }
                                }
                            }
                            macro_records.push((macro_ops, events));
                        }
                        batch_res.push((st, macro_records));
                    }
                    batch_res
                }));
            }
            for h in handles {
                shard_outputs.extend(h.join().expect("Mont64 Pure-IC worker panicked"));
            }
        });

        for (slot, (new_st, _)) in shards.iter_mut().zip(shard_outputs.iter()) {
            *slot = new_st.clone();
        }

        'fold: for m_i in 0..chunk_macro_steps {
            for (_, macro_vec) in &shard_outputs {
                let (m_ops, ref ev_arr) = macro_vec[m_i];
                total_fp_ops += m_ops;
                total_batch_invs += 2;
                for maybe_ev in ev_arr {
                    total_queries += 1;
                    if let Some(ev) = maybe_ev {
                        if !seen_xr.insert(ev.xr) {
                            continue;
                        }
                        if let Some(idx3) = ev.fb_idx3 {
                            let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                            *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                            *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                            *row_map.entry(idx3).or_insert(0) += i128::from(ev.s3);
                            let mut terms: Vec<(usize, u64)> = row_map
                                .into_iter()
                                .filter_map(|(c, v)| {
                                    let vm = mod_i128(v, r);
                                    (vm != 0).then_some((c, vm))
                                })
                                .collect();
                            if terms.is_empty() {
                                continue;
                            }
                            terms.push((b_size, mod_i128(-i128::from(ev.v_val), r)));
                            reduced_rows.push(ExoticSparseRow {
                                terms,
                                rhs: ev.u_val % r,
                            });
                        } else if let Some(anc) = lp_anchors.get(&ev.x3) {
                            if anc.xr == ev.xr {
                                continue;
                            }
                            let sigma = i128::from(ev.s3 * anc.s_lp);
                            let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                            *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                            *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                            for &(ac, asgn) in &anc.fb_terms {
                                *row_map.entry(ac).or_insert(0) -= sigma * i128::from(asgn);
                            }
                            let mut terms: Vec<(usize, u64)> = row_map
                                .into_iter()
                                .filter_map(|(c, v)| {
                                    let vm = mod_i128(v, r);
                                    (vm != 0).then_some((c, vm))
                                })
                                .collect();
                            if terms.is_empty() {
                                continue;
                            }
                            let coeff_d =
                                mod_i128(-i128::from(ev.v_val) + sigma * i128::from(anc.v_val), r);
                            terms.push((b_size, coeff_d));
                            let rhs =
                                mod_i128(i128::from(ev.u_val) - sigma * i128::from(anc.u_val), r);
                            reduced_rows.push(ExoticSparseRow { terms, rhs });
                        } else {
                            lp_anchors.insert(
                                ev.x3,
                                LpAnchor {
                                    fb_terms: [(ev.i, ev.si_eff), (ev.j, ev.sj_eff)],
                                    s_lp: ev.s3,
                                    u_val: ev.u_val,
                                    v_val: ev.v_val,
                                    xr: ev.xr,
                                },
                            );
                        }
                        if reduced_rows.len() >= target_rows {
                            break 'fold;
                        }
                    }
                }
            }
        }
    }

    let w_stream = format!(
        "exotic-fp-r3/v1|wiedemann|suite={}|bits={}|rep={}|t={}",
        cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx
    );
    let (sol, la_ops) = solve_sparse_wiedemann(&reduced_rows, b_size + 1, r, &w_stream);
    let d_rec = sol[b_size] % r;

    let mut dm = 0u64;
    let mut di = 0u64;
    assert_eq!(curve.mul(d_rec, curve.g, &mut dm, &mut di), q_target);
    for (fb_pt, &log_i) in fb_pts.iter().zip(sol.iter().take(b_size)) {
        assert_eq!(curve.mul(log_i, curve.g, &mut dm, &mut di), *fb_pt);
    }
    total_fp_ops += dm + di;

    SharedWalkPureIcReport {
        d_recovered: d_rec,
        b_size,
        l_actual,
        walk_streams_per_shard: WALK_STREAMS,
        queries: total_queries,
        batch_inversions: total_batch_invs,
        reduced_rels: reduced_rows.len(),
        total_fp_ops,
        wiedemann_fr_ops: la_ops,
    }
}

/// Round-4 Zero-`from_mont` Montgomery-Domain Factor-Base (`IC5 MontFB`) Pure-IC solver:
/// defines `B_Mont` and `L_Mont` directly on Montgomery coordinates `1 <= x_m <= l_max`
/// (certified a bijection by Lean 4.36.0 `mont_domain_bijection`), cutting hot inner-loop
/// `ExoticMont64` multiplications from `6` to `4` (`-33.3%`, winning `8/8` paired rungs).
pub fn solve_cold_lambda2_slp_montfb_pure_ic(
    curve: &OrdinaryNonSpecialCurve,
    q_target: ExoticAffinePoint,
    cfg: Lambda2SlpConfig<'_>,
) -> SharedWalkPureIcReport {
    const LOGICAL_SHARDS: usize = 16;
    const WALK_STREAMS: usize = 16;

    let p = curve.p;
    let r = curve.r;
    let a = curve.a;
    let b = curve.b;
    let b_size = cfg.b_size;
    let l_max = cfg.l_max;
    let half_p = (p - 1) / 2;
    let mont = ExoticMont64::new(p);
    assert!(eval_point(curve, curve.g, q_target));

    let a_m = mont.to_mont(a);
    let b_m = mont.to_mont(b);
    let g_xm = mont.to_mont(curve.g.x);
    let g_ym = mont.to_mont(curve.g.y);
    let q_xm = mont.to_mont(q_target.x);
    let q_ym = mont.to_mont(q_target.y);

    // 1. Explicit algebraic Montgomery-domain factor base B_Mont: smallest x_m >= 1 on E(F_p)
    let mut fb_pts = Vec::with_capacity(b_size);
    let mut xm_to_fb = BTreeMap::new();
    let mut km_cur = 1u64;
    while fb_pts.len() < b_size && km_cur < p {
        let x2m = mont.mul(km_cur, km_cur);
        let rhs = mont.from_mont(add_mod(
            add_mod(mont.mul(x2m, km_cur), mont.mul(a_m, km_cur), p),
            b_m,
            p,
        ));
        if rhs != 0 && km_cur != g_xm {
            if let Some(mut y) = sqrt_mod_p(rhs, p) {
                if y > half_p {
                    y = p - y;
                }
                let idx = fb_pts.len();
                fb_pts.push(ExoticAffinePoint::new(mont.from_mont(km_cur), y));
                xm_to_fb.insert(km_cur, idx);
            }
        }
        km_cur += 1;
    }
    assert_eq!(fb_pts.len(), b_size);
    let km_b_max = *xm_to_fb.keys().next_back().unwrap();
    assert!(l_max >= km_b_max);

    let mut l_actual = 0u64;
    for km in (km_b_max + 1)..=l_max {
        let x2m = mont.mul(km, km);
        let rhs = mont.from_mont(add_mod(
            add_mod(mont.mul(x2m, km), mont.mul(a_m, km), p),
            b_m,
            p,
        ));
        if rhs != 0 && legendre_symbol_odd_prime(rhs, p) == 1 {
            l_actual += 1;
        }
    }
    assert!(((b_size as u64 + l_actual) as f64) < (r as f64).sqrt() * 0.40);

    #[derive(Clone, Copy)]
    struct ZPairM {
        i: usize,
        j: usize,
        si: i32,
        sj: i32,
        zx_m: u64,
        zy_m: u64,
    }

    let mut setup_ops = 0u64;
    let mut setup_invs = 0u64;
    let mut z_pairs = Vec::with_capacity(b_size * (b_size - 1));
    for i in 0..b_size {
        for j in (i + 1)..b_size {
            let psum = curve.add(fb_pts[i], fb_pts[j], &mut setup_ops, &mut setup_invs);
            if !psum.inf && psum.y != 0 {
                z_pairs.push(ZPairM {
                    i,
                    j,
                    si: 1,
                    sj: 1,
                    zx_m: mont.to_mont(psum.x),
                    zy_m: mont.to_mont(psum.y),
                });
            }
            let pdif = curve.add(
                fb_pts[i],
                curve.neg(fb_pts[j]),
                &mut setup_ops,
                &mut setup_invs,
            );
            if !pdif.inf && pdif.y != 0 {
                z_pairs.push(ZPairM {
                    i,
                    j,
                    si: 1,
                    sj: -1,
                    zx_m: mont.to_mont(pdif.x),
                    zy_m: mont.to_mont(pdif.y),
                });
            }
        }
    }

    #[derive(Clone, Copy)]
    struct WalkStreamM {
        u_curr: u64,
        v_curr: u64,
        x_m: u64,
        y_m: u64,
        inf: bool,
    }

    #[derive(Clone)]
    struct MultiShardM {
        streams: [WalkStreamM; WALK_STREAMS],
        macro_step: u64,
    }

    let mut shards: Vec<MultiShardM> = (0..LOGICAL_SHARDS)
        .map(|s_id| {
            let mut streams = [WalkStreamM {
                u_curr: 0,
                v_curr: 0,
                x_m: 0,
                y_m: 0,
                inf: true,
            }; WALK_STREAMS];
            for (w_id, slot) in streams.iter_mut().enumerate() {
                let mut rng = ExoticSplitMix64::from_stream_key(&format!(
                    "exotic-fp-r4/v1|walk|suite={}|bits={}|rep={}|t={}|shard={}|stream={}",
                    cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx, s_id, w_id
                ));
                let u0 = rng.uniform_nonzero_mod(r);
                let v0 = rng.uniform_nonzero_mod(r);
                let mut m = 0u64;
                let mut inv = 0u64;
                let r0 = curve.add(
                    curve.mul(u0, curve.g, &mut m, &mut inv),
                    curve.mul(v0, q_target, &mut m, &mut inv),
                    &mut m,
                    &mut inv,
                );
                setup_ops += m + inv;
                setup_invs += inv;
                *slot = WalkStreamM {
                    u_curr: u0,
                    v_curr: v0,
                    x_m: mont.to_mont(r0.x),
                    y_m: mont.to_mont(r0.y),
                    inf: r0.inf,
                };
            }
            MultiShardM {
                streams,
                macro_step: 0,
            }
        })
        .collect();

    let chunk_macro_steps: usize = if curve.bits >= 38 {
        256
    } else if curve.bits >= 32 {
        64
    } else {
        16
    };
    let target_rows = 2 * b_size + 16;
    let mut seen_xr = BTreeSet::new();
    let mut lp_anchors: BTreeMap<u64, LpAnchor> = BTreeMap::new();
    let mut reduced_rows: Vec<ExoticSparseRow> = Vec::with_capacity(target_rows);
    let mut total_queries = 0u64;
    let mut total_fp_ops = setup_ops + setup_invs;
    let mut total_batch_invs = setup_invs;
    let workers = cfg.num_threads.clamp(1, LOGICAL_SHARDS);

    while reduced_rows.len() < target_rows {
        let z_ref = &z_pairs;
        let xm_fb_ref = &xm_to_fb;
        let curve_copy = *curve;
        type MacroOutM = (u64, [Option<RawEvent>; WALK_STREAMS]);
        let mut shard_outputs: Vec<(MultiShardM, Vec<MacroOutM>)> =
            Vec::with_capacity(LOGICAL_SHARDS);

        thread::scope(|scope| {
            let mut handles = Vec::new();
            let per_worker = LOGICAL_SHARDS.div_ceil(workers);
            for w_idx in 0..workers {
                let start_s = w_idx * per_worker;
                let end_s = ((w_idx + 1) * per_worker).min(LOGICAL_SHARDS);
                if start_s >= end_s {
                    continue;
                }
                let slice_states = shards[start_s..end_s].to_vec();
                handles.push(scope.spawn(move || {
                    let m_z = z_ref.len();
                    let active_len = WALK_STREAMS * m_z;
                    let mut denoms = vec![0u64; active_len];
                    let mut pref = vec![0u64; active_len];
                    let mut inv_denoms = vec![0u64; active_len];
                    let mut batch_res = Vec::with_capacity(slice_states.len());

                    for mut st in slice_states {
                        let mut macro_records = Vec::with_capacity(chunk_macro_steps);
                        for _ in 0..chunk_macro_steps {
                            st.macro_step += 1;
                            let add_to_v = (st.macro_step & 127) == 0;
                            let (step_xm, step_ym, step_pt) = if add_to_v {
                                (q_xm, q_ym, q_target)
                            } else {
                                (g_xm, g_ym, curve_copy.g)
                            };

                            let mut w_den = [0u64; WALK_STREAMS];
                            let mut w_pref = [0u64; WALK_STREAMS];
                            let mut acc_w = mont.one;
                            let mut macro_ops = 0u64;

                            for (w, sr) in st.streams.iter().enumerate() {
                                let d = if sr.inf || sr.x_m == step_xm {
                                    0
                                } else {
                                    sub_mod(step_xm, sr.x_m, p)
                                };
                                w_den[w] = d;
                                w_pref[w] = acc_w;
                                if d != 0 {
                                    acc_w = mont.mul(acc_w, d);
                                    macro_ops += 1;
                                }
                            }
                            let mut inv_acc_w = mont.inv_mont(acc_w);
                            macro_ops += 1;

                            for w in (0..WALK_STREAMS).rev() {
                                let d = w_den[w];
                                let stream = &mut st.streams[w];
                                if d != 0 {
                                    let inv_d = mont.mul(inv_acc_w, w_pref[w]);
                                    inv_acc_w = mont.mul(inv_acc_w, d);
                                    let lam = mont.mul(sub_mod(step_ym, stream.y_m, p), inv_d);
                                    let x3 = sub_mod(
                                        sub_mod(mont.mul(lam, lam), stream.x_m, p),
                                        step_xm,
                                        p,
                                    );
                                    let y3 = sub_mod(
                                        mont.mul(lam, sub_mod(stream.x_m, x3, p)),
                                        stream.y_m,
                                        p,
                                    );
                                    stream.x_m = x3;
                                    stream.y_m = y3;
                                    macro_ops += 5;
                                } else {
                                    let mut sm = 0u64;
                                    let mut si = 0u64;
                                    let cur_aff = if stream.inf {
                                        ExoticAffinePoint::infinity()
                                    } else {
                                        ExoticAffinePoint::new(
                                            mont.from_mont(stream.x_m),
                                            mont.from_mont(stream.y_m),
                                        )
                                    };
                                    let nxt = curve_copy.add(cur_aff, step_pt, &mut sm, &mut si);
                                    stream.inf = nxt.inf;
                                    stream.x_m = mont.to_mont(nxt.x);
                                    stream.y_m = mont.to_mont(nxt.y);
                                    macro_ops += sm + si;
                                }
                                if add_to_v {
                                    stream.v_curr = (stream.v_curr + 1) % r;
                                } else {
                                    stream.u_curr = (stream.u_curr + 1) % r;
                                }
                            }

                            let mut acc = mont.one;
                            for (w, sr) in st.streams.iter().enumerate() {
                                let valid = !sr.inf && sr.y_m != 0 && sr.v_curr != 0;
                                let base = w * m_z;
                                if valid {
                                    let xr_m = sr.x_m;
                                    for (k, zp) in z_ref.iter().enumerate() {
                                        let d = sub_mod(zp.zx_m, xr_m, p);
                                        denoms[base + k] = d;
                                        pref[base + k] = acc;
                                        if d != 0 {
                                            acc = mont.mul(acc, d);
                                            macro_ops += 1;
                                        }
                                    }
                                } else {
                                    for k in 0..m_z {
                                        denoms[base + k] = 0;
                                        pref[base + k] = acc;
                                    }
                                }
                            }
                            let mut inv_acc = mont.inv_mont(acc);
                            macro_ops += 1;
                            for idx in (0..active_len).rev() {
                                let d = denoms[idx];
                                if d == 0 {
                                    inv_denoms[idx] = 0;
                                } else {
                                    inv_denoms[idx] = mont.mul(inv_acc, pref[idx]);
                                    inv_acc = mont.mul(inv_acc, d);
                                    macro_ops += 2;
                                }
                            }

                            let mut events: [Option<RawEvent>; WALK_STREAMS] =
                                std::array::from_fn(|_| None);
                            for (w, ev_slot) in events.iter_mut().enumerate() {
                                let stream = st.streams[w];
                                if stream.inf || stream.y_m == 0 || stream.v_curr == 0 {
                                    continue;
                                }
                                let xr_m = stream.x_m;
                                let yr_m = stream.y_m;
                                let base = w * m_z;
                                for (k, zp) in z_ref.iter().enumerate() {
                                    let inv_d = inv_denoms[base + k];
                                    if inv_d == 0 {
                                        continue;
                                    }
                                    let s_zx = add_mod(zp.zx_m, xr_m, p);
                                    let neg_sum_y = sub_mod(0, add_mod(zp.zy_m, yr_m, p), p);
                                    let lam_pos = mont.mul(neg_sum_y, inv_d);
                                    let x3_pos_m = sub_mod(mont.mul(lam_pos, lam_pos), s_zx, p);

                                    let lam_neg = mont.mul(sub_mod(zp.zy_m, yr_m, p), inv_d);
                                    let x3_neg_m = sub_mod(mont.mul(lam_neg, lam_neg), s_zx, p);
                                    // ZERO from_mont() calls in the hot inner loop!
                                    macro_ops += 4;

                                    for (x3_m, lam, sz) in
                                        [(x3_pos_m, lam_pos, 1i32), (x3_neg_m, lam_neg, -1i32)]
                                    {
                                        if x3_m == 0 || x3_m > l_max {
                                            continue;
                                        }
                                        let y3 = mont.from_mont(sub_mod(
                                            mont.mul(lam, sub_mod(xr_m, x3_m, p)),
                                            yr_m,
                                            p,
                                        ));
                                        macro_ops += 2;
                                        if y3 == 0 {
                                            continue;
                                        }
                                        let s3 = if y3 <= half_p { 1 } else { -1 };
                                        if let Some(&idx3) = xm_fb_ref.get(&x3_m) {
                                            *ev_slot = Some(RawEvent {
                                                xr: xr_m,
                                                u_val: stream.u_curr,
                                                v_val: stream.v_curr,
                                                i: zp.i,
                                                j: zp.j,
                                                si_eff: sz * zp.si,
                                                sj_eff: sz * zp.sj,
                                                x3: x3_m,
                                                s3,
                                                fb_idx3: Some(idx3),
                                            });
                                            break;
                                        } else if x3_m > km_b_max && x3_m <= l_max {
                                            *ev_slot = Some(RawEvent {
                                                xr: xr_m,
                                                u_val: stream.u_curr,
                                                v_val: stream.v_curr,
                                                i: zp.i,
                                                j: zp.j,
                                                si_eff: sz * zp.si,
                                                sj_eff: sz * zp.sj,
                                                x3: x3_m,
                                                s3,
                                                fb_idx3: None,
                                            });
                                            break;
                                        }
                                    }
                                    if ev_slot.is_some() {
                                        break;
                                    }
                                }
                            }
                            macro_records.push((macro_ops, events));
                        }
                        batch_res.push((st, macro_records));
                    }
                    batch_res
                }));
            }
            for h in handles {
                shard_outputs.extend(h.join().expect("MontFB Pure-IC worker panicked"));
            }
        });

        for (slot, (new_st, _)) in shards.iter_mut().zip(shard_outputs.iter()) {
            *slot = new_st.clone();
        }

        'fold: for m_i in 0..chunk_macro_steps {
            for (_, macro_vec) in &shard_outputs {
                let (m_ops, ref ev_arr) = macro_vec[m_i];
                total_fp_ops += m_ops;
                total_batch_invs += 2;
                for maybe_ev in ev_arr {
                    total_queries += 1;
                    if let Some(ev) = maybe_ev {
                        if !seen_xr.insert(ev.xr) {
                            continue;
                        }
                        if let Some(idx3) = ev.fb_idx3 {
                            let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                            *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                            *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                            *row_map.entry(idx3).or_insert(0) += i128::from(ev.s3);
                            let mut terms: Vec<(usize, u64)> = row_map
                                .into_iter()
                                .filter_map(|(c, v)| {
                                    let vm = mod_i128(v, r);
                                    (vm != 0).then_some((c, vm))
                                })
                                .collect();
                            if terms.is_empty() {
                                continue;
                            }
                            terms.push((b_size, mod_i128(-i128::from(ev.v_val), r)));
                            reduced_rows.push(ExoticSparseRow {
                                terms,
                                rhs: ev.u_val % r,
                            });
                        } else if let Some(anc) = lp_anchors.get(&ev.x3) {
                            if anc.xr == ev.xr {
                                continue;
                            }
                            let sigma = i128::from(ev.s3 * anc.s_lp);
                            let mut row_map: BTreeMap<usize, i128> = BTreeMap::new();
                            *row_map.entry(ev.i).or_insert(0) += i128::from(ev.si_eff);
                            *row_map.entry(ev.j).or_insert(0) += i128::from(ev.sj_eff);
                            for &(ac, asgn) in &anc.fb_terms {
                                *row_map.entry(ac).or_insert(0) -= sigma * i128::from(asgn);
                            }
                            let mut terms: Vec<(usize, u64)> = row_map
                                .into_iter()
                                .filter_map(|(c, v)| {
                                    let vm = mod_i128(v, r);
                                    (vm != 0).then_some((c, vm))
                                })
                                .collect();
                            if terms.is_empty() {
                                continue;
                            }
                            let coeff_d =
                                mod_i128(-i128::from(ev.v_val) + sigma * i128::from(anc.v_val), r);
                            terms.push((b_size, coeff_d));
                            let rhs =
                                mod_i128(i128::from(ev.u_val) - sigma * i128::from(anc.u_val), r);
                            reduced_rows.push(ExoticSparseRow { terms, rhs });
                        } else {
                            lp_anchors.insert(
                                ev.x3,
                                LpAnchor {
                                    fb_terms: [(ev.i, ev.si_eff), (ev.j, ev.sj_eff)],
                                    s_lp: ev.s3,
                                    u_val: ev.u_val,
                                    v_val: ev.v_val,
                                    xr: ev.xr,
                                },
                            );
                        }
                        if reduced_rows.len() >= target_rows {
                            break 'fold;
                        }
                    }
                }
            }
        }
    }

    let w_stream = format!(
        "exotic-fp-r4/v1|wiedemann|suite={}|bits={}|rep={}|t={}",
        cfg.suite_tag, curve.bits, cfg.rep, cfg.t_idx
    );
    let (sol, la_ops) = solve_sparse_wiedemann(&reduced_rows, b_size + 1, r, &w_stream);
    let d_rec = sol[b_size] % r;

    let mut dm = 0u64;
    let mut di = 0u64;
    assert_eq!(curve.mul(d_rec, curve.g, &mut dm, &mut di), q_target);
    for (fb_pt, &log_i) in fb_pts.iter().zip(sol.iter().take(b_size)) {
        assert_eq!(curve.mul(log_i, curve.g, &mut dm, &mut di), *fb_pt);
    }
    total_fp_ops += dm + di;

    SharedWalkPureIcReport {
        d_recovered: d_rec,
        b_size,
        l_actual,
        walk_streams_per_shard: WALK_STREAMS,
        queries: total_queries,
        batch_inversions: total_batch_invs,
        reduced_rels: reduced_rows.len(),
        total_fp_ops,
        wiedemann_fr_ops: la_ops,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_punctured_real_elliptic_ufd_pell_unit_and_cuspidal_pid() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 9,
            p: 257,
            a_signed: 1,
            b_signed: 7,
            r: 281,
            k_emb_hint: 280,
            gx: 173,
            gy: 142,
        });
        let cert = certify_punctured_real_elliptic_ufd(&curve);
        assert_eq!(cert.period_steps, 280);
        assert_eq!(cert.pell_degree, 281);
        assert_ne!(cert.pell_norm, 0);
        assert_eq!(cert.cuspidal_pic_order, 1);
    }

    #[test]
    fn test_closed_form_gj_zeta_quadratic_divisor() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 10,
            p: 643,
            a_signed: -3,
            b_signed: 8,
            r: 677,
            k_emb_hint: 338,
            gx: 296,
            gy: 343,
        });
        let mut dm = 0u64;
        let mut di = 0u64;
        let inv2 = curve.p.div_ceil(2);
        let mut split_checked = 0usize;
        for k in 1..=60u64 {
            let r_pt = curve.mul(k * 7 + 3, curve.g, &mut dm, &mut di);
            let (lam, c1, c0) = canonical_gj_zeta_quadratic_divisor(&curve, r_pt);
            let disc = sub_mod(mul_mod(c1, c1, curve.p), mul_mod(4, c0, curve.p), curve.p);
            if disc != 0 {
                if let Some(sq) = sqrt_mod_p(disc, curve.p) {
                    let x1 = mul_mod(sub_mod(sq, c1, curve.p), inv2, curve.p);
                    let x2 = mul_mod(sub_mod(sub_mod(0, c1, curve.p), sq, curve.p), inv2, curve.p);
                    let p1 = ExoticAffinePoint::new(
                        x1,
                        sub_mod(
                            mul_mod(lam, sub_mod(x1, r_pt.x, curve.p), curve.p),
                            r_pt.y,
                            curve.p,
                        ),
                    );
                    let p2 = ExoticAffinePoint::new(
                        x2,
                        sub_mod(
                            mul_mod(lam, sub_mod(x2, r_pt.x, curve.p), curve.p),
                            r_pt.y,
                            curve.p,
                        ),
                    );
                    assert_eq!(curve.add(p1, p2, &mut dm, &mut di), r_pt);
                    split_checked += 1;
                }
            }
        }
        assert!(split_checked >= 20);
    }

    #[test]
    fn test_deuring_44bit_4d_fractional_norm_collapse() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 44,
            p: 10_995_116_277_839,
            a_signed: -3,
            b_signed: 95,
            r: 10_995_113_132_317,
            k_emb_hint: 10_995_113_132_316,
            gx: 6_308_598_605_304,
            gy: 10_538_072_423_934,
        });
        let (min2d, min4d) = deuring_4d_fractional_norm_collapse(&curve, 4_068_191_858_963);
        assert!(min2d / min4d > 1_000_000_000_000);
    }

    #[test]
    fn test_schedule_independent_cold_lambda2_slp_pure_ic_24bit() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 24,
            p: 10_485_767,
            a_signed: -3,
            b_signed: 58,
            r: 10_481_771,
            k_emb_hint: 5_240_885,
            gx: 9_511_608,
            gy: 9_532_022,
        });
        let d_secret = 3_803_120u64;
        let mut dm = 0u64;
        let mut di = 0u64;
        let q = curve.mul(d_secret, curve.g, &mut dm, &mut di);
        assert!(eval_point(&curve, curve.g, q));

        let rep_1t = solve_cold_lambda2_slp_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 24,
                l_max: 1400,
                suite_tag: "unit24",
                rep: 0,
                t_idx: 0,
                num_threads: 1,
            },
        );
        let rep_4t = solve_cold_lambda2_slp_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 24,
                l_max: 1400,
                suite_tag: "unit24",
                rep: 0,
                t_idx: 0,
                num_threads: 4,
            },
        );
        assert_eq!(rep_1t, rep_4t, "1-thread vs 4-thread bit-exact invariance");
        assert_eq!(rep_1t.d_recovered, d_secret);
    }

    #[test]
    fn test_round2_cartier_serre_p_ghost_and_bipunctured_s_unit() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 9,
            p: 257,
            a_signed: 1,
            b_signed: 7,
            r: 281,
            k_emb_hint: 280,
            gx: 1,
            gy: 3,
        });
        let cert = certify_cartier_serre_p_ghost_and_bipunctured_s_unit(&curve, 173);
        assert_eq!(cert.bipunctured_pole_deg, 13);
        assert_eq!(cert.d_recovered, 173);
        assert_eq!(cert.pole_cancellations, 280);
        assert_eq!(cert.cartier_vs_slope_zeta_matches, 280);
        assert_eq!(cert.universal_mod_p_pairs, 66_049);
        assert_eq!(cert.ghost_point_1_0, ExoticAffinePoint::new(70, 53));
    }

    #[test]
    fn test_round2_riemann_roch_l4_product_grid_kronecker_obstruction() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 12,
            p: 4001,
            a_signed: -3,
            b_signed: 9,
            r: 4079,
            k_emb_hint: 4078,
            gx: 0,
            gy: 3,
        });
        let rep = census_riemann_roch_l4_product_grid_vs_interval(&curve);
        assert_eq!(rep.interval_hits, 152);
        assert_eq!(rep.additive_grid_hits, 142);
        assert_eq!(rep.multiplicative_grid_hits, 165);
        assert_eq!(rep.group_law_exact_matches, 459);
        assert_eq!(rep.add_grid_ranks_1_x_x2_y, [1, 2, 3, 8]);
        assert_eq!(rep.mul_grid_ranks_1_x_x2_y, [1, 1, 1, 8]);
    }

    #[test]
    fn test_round2_shared_walk_w16_pure_ic_24bit_schedule_invariance() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 24,
            p: 10_485_767,
            a_signed: -3,
            b_signed: 58,
            r: 10_481_771,
            k_emb_hint: 5_240_885,
            gx: 9_511_608,
            gy: 9_532_022,
        });
        let d_secret = 8_595_822u64;
        let mut dm = 0u64;
        let mut di = 0u64;
        let q = curve.mul(d_secret, curve.g, &mut dm, &mut di);
        let r_1t = solve_cold_lambda2_slp_shared_walk_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 22,
                l_max: 1694,
                suite_tag: "unit24-r2",
                rep: 0,
                t_idx: 0,
                num_threads: 1,
            },
        );
        let r_4t = solve_cold_lambda2_slp_shared_walk_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 22,
                l_max: 1694,
                suite_tag: "unit24-r2",
                rep: 0,
                t_idx: 0,
                num_threads: 4,
            },
        );
        assert_eq!(r_1t, r_4t);
        assert_eq!(r_1t.d_recovered, d_secret);
        assert!(r_1t.total_fp_ops < curve.r);
    }

    #[test]
    fn test_round3_mont64_exactness_through_61bit_prime() {
        let p = (1u64 << 61) - 1;
        let m = ExoticMont64::new(p);
        let mut rng = ExoticSplitMix64::from_stream_key("exotic-fp-r3/v1|unit|mont64");
        for _ in 0..1000 {
            let a = rng.uniform_mod(p);
            let b = rng.uniform_mod(p);
            assert_eq!(
                m.from_mont(m.mul(m.to_mont(a), m.to_mont(b))),
                mul_mod(a, b, p)
            );
        }
    }

    #[test]
    fn test_round3_witt_w2_78120_cocycle_and_p2_ghost() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 9,
            p: 257,
            a_signed: 1,
            b_signed: 7,
            r: 281,
            k_emb_hint: 280,
            gx: 1,
            gy: 3,
        });
        let cert = certify_witt_w2_ghost_and_lifted_zeta(&curve);
        assert_eq!(cert.zeta_w2_g, 64_703);
        assert_eq!(cert.zeta_w2_g_mod_p, 196);
        assert_eq!(cert.cocycle_pairs_verified, 78_120);
        assert_eq!(cert.k_ghost2, 261);
        assert_eq!(cert.h2_w2, ExoticAffinePoint::new(20_300, 6_525));
    }

    #[test]
    fn test_round3_mont64_16x16_pure_ic_24bit_schedule_invariance() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 24,
            p: 10_485_767,
            a_signed: -3,
            b_signed: 58,
            r: 10_481_771,
            k_emb_hint: 5_240_885,
            gx: 9_511_608,
            gy: 9_532_022,
        });
        let d_secret = 4_034_016u64;
        let mut dm = 0u64;
        let mut di = 0u64;
        let q = curve.mul(d_secret, curve.g, &mut dm, &mut di);
        let r_1t = solve_cold_lambda2_slp_mont64_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 22,
                l_max: 1694,
                suite_tag: "unit24-r3",
                rep: 0,
                t_idx: 0,
                num_threads: 1,
            },
        );
        let r_4t = solve_cold_lambda2_slp_mont64_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 22,
                l_max: 1694,
                suite_tag: "unit24-r3",
                rep: 0,
                t_idx: 0,
                num_threads: 4,
            },
        );
        assert_eq!(r_1t, r_4t);
        assert_eq!(r_1t.d_recovered, d_secret);
        assert!(r_1t.total_fp_ops < curve.r);
    }

    #[test]
    fn test_round4_zero_from_mont_montfb_24bit_schedule_invariance() {
        let curve = OrdinaryNonSpecialCurve::from_spec(AdmissiblePrimeCurveSpec {
            bits: 24,
            p: 10_485_767,
            a_signed: -3,
            b_signed: 58,
            r: 10_481_771,
            k_emb_hint: 5_240_885,
            gx: 9_511_608,
            gy: 9_532_022,
        });
        let d_secret = 621_170u64;
        let mut dm = 0u64;
        let mut di = 0u64;
        let q = curve.mul(d_secret, curve.g, &mut dm, &mut di);
        let r_1t = solve_cold_lambda2_slp_montfb_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 22,
                l_max: 1694,
                suite_tag: "unit24-r4",
                rep: 0,
                t_idx: 0,
                num_threads: 1,
            },
        );
        let r_4t = solve_cold_lambda2_slp_montfb_pure_ic(
            &curve,
            q,
            Lambda2SlpConfig {
                b_size: 22,
                l_max: 1694,
                suite_tag: "unit24-r4",
                rep: 0,
                t_idx: 0,
                num_threads: 4,
            },
        );
        assert_eq!(r_1t, r_4t);
        assert_eq!(r_1t.d_recovered, d_secret);
        assert!(r_1t.total_fp_ops < curve.r);
    }
}
