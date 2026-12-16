//! Genus-9 ordinary asymmetric hyperelliptic curves `C_9 : y^2 = f_{19}(x)` over `F_p`,
//! Mumford/Cantor Jacobian arithmetic, Cartier-Manin / Hasse-Witt rank certification (`rank == 9`),
//! and mandatory programmatic rejection of singular, supersingular, anomalous, low-embedding-degree,
//! isotrivial (`y^2 = x^{19} + a`, `y^2 = x^{19} + a x`), and `j in {0, 1728}` elliptic/cubic covers.

use crate::field::{Fp, OpCounter};
use crate::poly::Poly;
use crate::u256::{ModR, Rng64, U256};

pub const GENUS: usize = 9;
pub const DEG_F: usize = 2 * GENUS + 1; // 19

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CurvePolicyError {
    InvalidDegreeOrNotMonic,
    SingularDiscriminant,
    IsotrivialOrSpecialAutomorphism,
    NotOrdinaryCartierManin { rank: usize },
    SpecialEllipticJInvariant { j_mod_p: u64 },
    AnomalousOrder,
    LowEmbeddingDegree { k: usize },
    FactorBaseTooLarge,
}

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_9)(F_p)`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Div9 {
    pub u: Poly,
    pub v: Poly,
}

#[derive(Clone, Debug)]
pub struct HypCurve9 {
    pub fp: Fp,
    pub f: Poly,
    pub cartier_manin_rank: usize,
}

/// Compute `j`-invariant of a short Weierstrass cubic `y^2 = x^3 + a x + b` mod `p` (`p > 3`)
/// and reject singular (`4 a^3 + 27 b^2 == 0`) or special `j in {0, 1728}` parameters!
pub fn validate_non_special_cubic_cover(p: u64, a: u64, b: u64) -> Result<u64, CurvePolicyError> {
    let fp = Fp::new(p);
    let mut ops = OpCounter::default();
    let a = a % p;
    let b = b % p;
    let a3 = fp.mul(a, fp.sqr(a, &mut ops), &mut ops);
    let four_a3 = fp.mul(4 % p, a3, &mut ops);
    let b2 = fp.sqr(b, &mut ops);
    let twenty_seven_b2 = fp.mul(27 % p, b2, &mut ops);
    let disc_part = fp.add(four_a3, twenty_seven_b2, &mut ops);
    if disc_part == 0 {
        return Err(CurvePolicyError::SingularDiscriminant);
    }
    let inv_disc = fp.inv(disc_part, &mut ops);
    let j = fp.mul(fp.mul(1728 % p, four_a3, &mut ops), inv_disc, &mut ops);
    if j == 0 || j == (1728 % p) {
        return Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: j });
    }
    Ok(j)
}

/// Compute the exact `g x g` (`9 x 9`) Cartier-Manin / Hasse-Witt matrix rank over `F_p`:
/// `H_{i, j} = [x^{p*i - j}] (f(x)^{(p-1)/2}) mod p` for `1 <= i, j <= 9`.
/// A curve `C_9 / F_p` is ordinary (`p`-rank = 9, non-supersingular) iff `rank == 9`.
pub fn cartier_manin_rank_g9(f: &Poly, fp: &Fp) -> usize {
    let mut ops = OpCounter::default();
    let p = fp.p;
    let half = (p - 1) / 2;
    let f_pow = f.pow_plain(half, fp, &mut ops);
    let mut mat = vec![vec![0u64; GENUS]; GENUS];
    for (i0, row) in mat.iter_mut().enumerate() {
        let i = (i0 + 1) as u64;
        for (j0, slot) in row.iter_mut().enumerate() {
            let j = (j0 + 1) as u64;
            let idx = (p * i).checked_sub(j);
            *slot = idx.map_or(0, |k| f_pow.coeff(k as usize));
        }
    }
    rank_fp(mat, GENUS, fp)
}

fn rank_fp(mut mat: Vec<Vec<u64>>, cols: usize, fp: &Fp) -> usize {
    let mut ops = OpCounter::default();
    let rows = mat.len();
    let mut rank = 0usize;
    for c in 0..cols {
        let Some(pr) = (rank..rows).find(|&rr| mat[rr][c] != 0) else {
            continue;
        };
        mat.swap(rank, pr);
        let inv = fp.inv(mat[rank][c], &mut ops);
        for entry in mat[rank].iter_mut().take(cols).skip(c) {
            if *entry != 0 {
                *entry = fp.mul(*entry, inv, &mut ops);
            }
        }
        for rr in (rank + 1)..rows {
            if mat[rr][c] != 0 {
                let fac = mat[rr][c];
                for cc in c..cols {
                    if mat[rank][cc] != 0 {
                        let sub = fp.mul(fac, mat[rank][cc], &mut ops);
                        mat[rr][cc] = fp.sub(mat[rr][cc], sub, &mut ops);
                    }
                }
            }
        }
        rank += 1;
        if rank == rows {
            break;
        }
    }
    rank
}

impl HypCurve9 {
    /// Construct and validate a strictly general ordinary asymmetric genus-9 curve `y^2 = f_{19}(x)`.
    /// Rejects:
    /// - non-degree-19 / non-monic polynomials,
    /// - singular polynomials (`gcd(f, f') != 1`),
    /// - isotrivial / cyclic / extra-automorphism polynomials (`y^2 = x^{19} + a`, `y^2 = x^{19} + a x`,
    ///   even-only or odd-only coefficient support, or fewer than 4 non-zero interior coefficients),
    /// - non-ordinary / supersingular curves (`cartier_manin_rank != 9`).
    pub fn try_new_ordinary_asymmetric(p: u64, f: Poly) -> Result<Self, CurvePolicyError> {
        let fp = Fp::new(p);
        if f.p != p || f.deg() != DEG_F as isize || f.lead() != 1 {
            return Err(CurvePolicyError::InvalidDegreeOrNotMonic);
        }
        let mut init_ops = OpCounter::default();
        let df = f.deriv(&fp, &mut init_ops);
        if df.is_zero() || f.gcd(&df, &fp, &mut init_ops).deg() != 0 {
            return Err(CurvePolicyError::SingularDiscriminant);
        }

        // Reject isotrivial / special-automorphism curves:
        // Require >= 4 non-zero interior coefficients (1..=18), including both odd and even powers,
        // so neither `x -> zeta x` nor `x -> -x` preserves `f(x)`!
        let mut nz_interior = 0usize;
        let mut has_even_interior = false;
        let mut has_odd_interior = false;
        for deg in 1..DEG_F {
            if f.coeff(deg) != 0 {
                nz_interior += 1;
                if (deg & 1) == 0 {
                    has_even_interior = true;
                } else {
                    has_odd_interior = true;
                }
            }
        }
        if nz_interior < 4 || !has_even_interior || !has_odd_interior {
            return Err(CurvePolicyError::IsotrivialOrSpecialAutomorphism);
        }

        let cm_rank = cartier_manin_rank_g9(&f, &fp);
        if cm_rank != GENUS {
            return Err(CurvePolicyError::NotOrdinaryCartierManin { rank: cm_rank });
        }

        Ok(Self {
            fp,
            f,
            cartier_manin_rank: cm_rank,
        })
    }

    /// Programmatically assert non-anomalous order (`#J != p^9`, `r != p`) and high embedding
    /// degree (`p^k != 1 mod r` for `1 <= k <= 12`).
    pub fn validate_order_and_subgroup(
        &self,
        jac_order: U256,
        r: U256,
    ) -> Result<(), CurvePolicyError> {
        let p = self.fp.p;
        let mut p9 = U256::ONE;
        for _ in 0..GENUS {
            p9 = p9.mul_u64(p);
        }
        if jac_order == p9 || r == U256::from_u64(p) {
            return Err(CurvePolicyError::AnomalousOrder);
        }
        let mr = ModR::new(r);
        let p_mod = mr.from_u64(p);
        let mut cur = U256::ONE;
        for k in 1..=12usize {
            cur = mr.mul(cur, p_mod);
            if cur == U256::ONE {
                return Err(CurvePolicyError::LowEmbeddingDegree { k });
            }
        }
        Ok(())
    }

    /// Assert sub-square-root factor-base admissibility: `|B| < 0.5 * sqrt(r)`, i.e. `4 * |B|^2 < r`.
    pub fn validate_factor_base_size(fb_len: usize, r: U256) -> Result<(), CurvePolicyError> {
        let lhs = U256::from_u128(4u128 * (fb_len as u128) * (fb_len as u128));
        if lhs >= r {
            return Err(CurvePolicyError::FactorBaseTooLarge);
        }
        Ok(())
    }

    /// Deterministically generate a certified ordinary asymmetric genus-9 curve over `F_p`.
    pub fn deterministic_ordinary_asymmetric(p: u64, seed: u64) -> Self {
        let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        loop {
            let mut c = vec![0u64; DEG_F + 1];
            for item in c.iter_mut().take(DEG_F) {
                *item = rng.next_bounded(p);
            }
            c[DEG_F] = 1;
            let f = Poly::from_vec(c, p);
            if let Ok(curve) = Self::try_new_ordinary_asymmetric(p, f) {
                return curve;
            }
        }
    }

    #[inline]
    pub fn zero(&self) -> Div9 {
        Div9 {
            u: Poly::one(self.fp.p),
            v: Poly::zero(self.fp.p),
        }
    }

    #[inline]
    pub fn is_zero(&self, d: &Div9) -> bool {
        d.u.deg() == 0 && d.u.coeff(0) == 1 && d.v.is_zero()
    }

    pub fn is_valid_divisor(&self, d: &Div9, ops: &mut OpCounter) -> bool {
        if d.u.p != self.fp.p || d.v.p != self.fp.p {
            return false;
        }
        let du = d.u.deg();
        if du < 0 || (du as usize) > GENUS || d.u.lead() != 1 {
            return false;
        }
        if d.v.deg() >= du && !(du == 0 && d.v.is_zero()) {
            return false;
        }
        let v2 = d.v.sqr(&self.fp, ops);
        let diff = self.f.sub(&v2, &self.fp, ops);
        diff.rem(&d.u, &self.fp, ops).is_zero()
    }

    #[inline]
    pub fn neg(&self, d: &Div9, ops: &mut OpCounter) -> Div9 {
        Div9 {
            u: d.u.clone(),
            v: d.v.neg(&self.fp, ops),
        }
    }

    pub fn add(&self, d1: &Div9, d2: &Div9, ops: &mut OpCounter) -> Div9 {
        if self.is_zero(d1) {
            return d2.clone();
        }
        if self.is_zero(d2) {
            return d1.clone();
        }
        ops.jacobian_ops += 1;
        let fp = &self.fp;
        let (e1, s1_raw, s2_raw) = d1.u.xgcd(&d2.u, fp, ops);
        let disjoint = e1.deg() == 0;
        let v_sum = d1.v.add(&d2.v, fp, ops);
        let (e, s1, s2, s3) = if disjoint {
            (e1, s1_raw, s2_raw, Poly::zero(fp.p))
        } else {
            let (e_full, c1, c2) = e1.xgcd(&v_sum, fp, ops);
            (
                e_full,
                c1.mul(&s1_raw, fp, ops),
                c1.mul(&s2_raw, fp, ops),
                c2,
            )
        };

        let u1_e = if e.deg() == 0 {
            d1.u.clone()
        } else {
            d1.u.div_rem(&e, fp, ops).0
        };
        let u2_e = if e.deg() == 0 {
            d2.u.clone()
        } else {
            d2.u.div_rem(&e, fp, ops).0
        };
        let mut u = u1_e.mul(&u2_e, fp, ops).monic(fp, ops);

        let v_new = if disjoint {
            let v_diff = d2.v.sub(&d1.v, fp, ops);
            let k = s1.mul(&v_diff, fp, ops).rem(&d2.u, fp, ops);
            d1.v.add(&d1.u.mul(&k, fp, ops), fp, ops)
        } else {
            let t1 = s1.mul(&d1.u, fp, ops).mul(&d2.v, fp, ops);
            let t2 = s2.mul(&d2.u, fp, ops).mul(&d1.v, fp, ops);
            let t3 = s3.mul(&d1.v.mul(&d2.v, fp, ops).add(&self.f, fp, ops), fp, ops);
            let sum_t = t1.add(&t2, fp, ops).add(&t3, fp, ops);
            sum_t.div_rem(&e, fp, ops).0
        };
        let mut v = v_new.rem(&u, fp, ops);

        while (u.deg() as usize) > GENUS {
            let v2 = v.sqr(fp, ops);
            let num = self.f.sub(&v2, fp, ops);
            let (u_next, rem) = num.div_rem(&u, fp, ops);
            debug_assert!(rem.is_zero());
            u = u_next.monic(fp, ops);
            v = v.neg(fp, ops).rem(&u, fp, ops);
        }
        Div9 { u, v }
    }

    pub fn double(&self, d: &Div9, ops: &mut OpCounter) -> Div9 {
        if self.is_zero(d) {
            return d.clone();
        }
        ops.jacobian_ops += 1;
        let fp = &self.fp;
        let two_v = d.v.add(&d.v, fp, ops);
        let (e, _s1, s3) = d.u.xgcd(&two_v, fp, ops);
        if e.deg() == 0 {
            let u_sq = d.u.sqr(fp, ops);
            let num = self.f.sub(&d.v.sqr(fp, ops), fp, ops);
            let q = num.div_rem(&d.u, fp, ops).0;
            let k = s3.mul(&q, fp, ops).rem(&d.u, fp, ops);
            let mut u = u_sq;
            let mut v = d.v.add(&d.u.mul(&k, fp, ops), fp, ops).rem(&u, fp, ops);
            while (u.deg() as usize) > GENUS {
                let v2 = v.sqr(fp, ops);
                let u_next = self.f.sub(&v2, fp, ops).div_rem(&u, fp, ops).0;
                u = u_next.monic(fp, ops);
                v = v.neg(fp, ops).rem(&u, fp, ops);
            }
            Div9 { u, v }
        } else {
            ops.jacobian_ops -= 1;
            self.add(d, d, ops)
        }
    }

    pub fn scalar_mul(&self, k: &U256, d: &Div9, ops: &mut OpCounter) -> Div9 {
        if k.is_zero() || self.is_zero(d) {
            return self.zero();
        }
        let mut acc = self.zero();
        for bit_idx in (0..k.bits()).rev() {
            if !self.is_zero(&acc) {
                acc = self.double(&acc, ops);
            }
            if k.bit(bit_idx) {
                acc = self.add(&acc, d, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_big(&self, k: &crate::u256::BigUint, d: &Div9, ops: &mut OpCounter) -> Div9 {
        if k.is_zero() || self.is_zero(d) {
            return self.zero();
        }
        let mut acc = self.zero();
        for bit_idx in (0..k.bits()).rev() {
            if !self.is_zero(&acc) {
                acc = self.double(&acc, ops);
            }
            if k.bit(bit_idx) {
                acc = self.add(&acc, d, ops);
            }
        }
        acc
    }

    pub fn deg1_divisor(&self, x0: u64, y0: u64, ops: &mut OpCounter) -> Div9 {
        Div9 {
            u: Poly::from_vec(vec![self.fp.neg(x0 % self.fp.p, ops), 1], self.fp.p),
            v: Poly::constant(y0 % self.fp.p, self.fp.p),
        }
    }

    pub fn factor_base_deg1(&self, ops: &mut OpCounter) -> Vec<(u64, u64)> {
        let mut fb = Vec::new();
        for x in 0..self.fp.p {
            let fx = self.f.eval(x, &self.fp, ops);
            if fx == 0 {
                continue;
            }
            if let Some(y) = self.fp.sqrt(fx, ops) {
                let y_canon = y.min(self.fp.p - y);
                fb.push((x, y_canon));
            }
        }
        fb
    }

    pub fn random_divisor(&self, rng: &mut Rng64, ops: &mut OpCounter) -> Div9 {
        let mut acc = self.zero();
        let mut added = 0usize;
        while added < GENUS + 2 {
            let x = rng.next_bounded(self.fp.p);
            let fx = self.f.eval(x, &self.fp, ops);
            if let Some(mut y) = self.fp.sqrt(fx, ops) {
                if (rng.next_u64() & 1) == 1 && y != 0 {
                    y = self.fp.neg(y, ops);
                }
                let pt = self.deg1_divisor(x, y, ops);
                acc = self.add(&acc, &pt, ops);
                added += 1;
            } else {
                let b1 = rng.next_bounded(self.fp.p);
                let b0 = rng.next_bounded(self.fp.p);
                let disc = self.fp.sub(
                    self.fp.sqr(b1, ops),
                    self.fp.mul(4 % self.fp.p, b0, ops),
                    ops,
                );
                if self.fp.legendre(disc, ops) == -1 {
                    let q2 = Poly::from_vec(vec![b0, b1, 1], self.fp.p);
                    if let Some(vq) = self.sqrt_mod_quad(&q2, ops) {
                        acc = self.add(&acc, &Div9 { u: q2, v: vq }, ops);
                        added += 2;
                    }
                }
            }
        }
        acc
    }

    pub fn sqrt_mod_quad(&self, q2: &Poly, ops: &mut OpCounter) -> Option<Poly> {
        debug_assert_eq!(q2.deg(), 2);
        let r = self.f.rem(q2, &self.fp, ops);
        if r.is_zero() {
            return Some(Poly::zero(self.fp.p));
        }
        let p2_minus_1_half = ((self.fp.p as u128 * self.fp.p as u128) - 1) / 2;
        if poly_pow_u128(&r, p2_minus_1_half, q2, &self.fp, ops) != Poly::one(self.fp.p) {
            return None;
        }
        let mut q = (self.fp.p as u128 * self.fp.p as u128) - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        if s == 1 {
            return Some(poly_pow_u128(&r, q.div_ceil(2), q2, &self.fp, ops));
        }
        let mut z_cand = Poly::x(self.fp.p);
        let mut step = 1u64;
        while poly_pow_u128(&z_cand, p2_minus_1_half, q2, &self.fp, ops) == Poly::one(self.fp.p) {
            z_cand = Poly::from_vec(vec![step % self.fp.p, 1], self.fp.p);
            step += 1;
        }
        let mut m = s;
        let mut c = poly_pow_u128(&z_cand, q, q2, &self.fp, ops);
        let mut t = poly_pow_u128(&r, q, q2, &self.fp, ops);
        let mut root = poly_pow_u128(&r, q.div_ceil(2), q2, &self.fp, ops);
        while t != Poly::one(self.fp.p) {
            let mut i = 1u32;
            let mut tmp = t.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
            while tmp != Poly::one(self.fp.p) {
                tmp = tmp.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c.clone();
            for _ in 0..(m - i - 1) {
                b = b.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
            }
            m = i;
            c = b.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
            t = t.mul(&c, &self.fp, ops).rem(q2, &self.fp, ops);
            root = root.mul(&b, &self.fp, ops).rem(q2, &self.fp, ops);
        }
        Some(root)
    }
}

fn poly_pow_u128(base: &Poly, mut exp: u128, modulus: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let mut b = base.rem(modulus, fp, ops);
    let mut acc = Poly::one(fp.p);
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = acc.mul(&b, fp, ops).rem(modulus, fp, ops);
        }
        exp >>= 1;
        if exp > 0 {
            b = b.sqr(fp, ops).rem(modulus, fp, ops);
        }
    }
    acc
}
