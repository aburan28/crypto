//! Genus-3 divisor-splitting oracles over `F_p`:
//! - Frozen Round-1 Pure-IC splitters: `split_divisor_baseline_cz` (Pellet + Frobenius + CZ)
//!   and `ZeroCzCubicCtx` (depressed-cubic Lucas/AMM 3-Sylow deterministic root extraction + Vieta).
//! - Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness Oracle
//!   (`RemainderTreeOracle`), evaluating `P_B(x) mod T_U` over `M`-candidate batches and classifying
//!   `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` without per-candidate `x^p mod u` or CZ.

use crate::field::{vpoly_mul, vpoly_rem_monic, vpoly_trim, Fp, OpCount, QuadTable, Rng64};

/// Result of splitting a monic Mumford polynomial `u(x)` (`1 <= deg u <= 3`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SplitOutcome {
    Reject,
    LinearRoots { count: usize, roots: [u64; 3] },
    Quad1Lp { r1: u64, q0: u64, q1: u64 },
}

/// Classification produced by Lead R2-L2 Bernstein Remainder-Tree batch smoothness oracle.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BatchSmoothClass {
    Reject,
    /// `0LP`: all roots lie inside the dense factor base `B`.
    Smooth0Lp {
        fb_roots: Vec<u64>,
    },
    /// `Deg1-1LP`: `deg u - 1` roots in `B` + 1 degree-1 large prime `lp1`.
    Deg1OneLp {
        fb_roots: Vec<u64>,
        lp1: u64,
    },
    /// `Deg1-2LP`: 1 root in `B` + 2 distinct degree-1 large primes `(lp1, lp2)`.
    Deg1TwoLp {
        fb_root: u64,
        lp1: u64,
        lp2: u64,
    },
    /// `Quad-1LP`: 1 root in `B` + 1 irreducible quadratic cofactor `x^2 + q1 x + q0`.
    QuadOneLp {
        fb_root: u64,
        q0: u64,
        q1: u64,
    },
}

/// Canonicalized irreducible-quadratic prime divisor `[Q_2(x), +-V_0(x)]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct CanonQuadDiv {
    pub q0: u32,
    pub q1: u32,
    pub v0: u32,
    pub v1: u32,
}

pub fn canonicalize_quad_divisor(
    p: u64,
    q0: u64,
    q1: u64,
    v: &[u64; 3],
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<(CanonQuadDiv, i8)> {
    let fp = Fp::new(p);
    let disc_q = fp.sub(fp.sqr(q1, ops), fp.dbl(fp.dbl(q0, ops), ops), ops);
    if qt.legendre(disc_q, ops) != -1 {
        return None;
    }
    let c1 = fp.sub(v[1], fp.mul(v[2], q1, ops), ops);
    let c0 = fp.sub(v[0], fp.mul(v[2], q0, ops), ops);
    if c0 == 0 && c1 == 0 {
        return Some((
            CanonQuadDiv {
                q0: q0 as u32,
                q1: q1 as u32,
                v0: 0,
                v1: 0,
            },
            0,
        ));
    }
    let half = (p - 1) / 2;
    let lead = if c1 != 0 { c1 } else { c0 };
    if lead <= half {
        Some((
            CanonQuadDiv {
                q0: q0 as u32,
                q1: q1 as u32,
                v0: c0 as u32,
                v1: c1 as u32,
            },
            1,
        ))
    } else {
        Some((
            CanonQuadDiv {
                q0: q0 as u32,
                q1: q1 as u32,
                v0: fp.neg(c0, ops) as u32,
                v1: fp.neg(c1, ops) as u32,
            },
            -1,
        ))
    }
}

/// Solve monic quadratic `x^2 + b x + c = 0` over `F_p`.
#[inline]
pub fn solve_quadratic(
    fp: Fp,
    b: u64,
    c: u64,
    inv2: u64,
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<(u64, u64)> {
    let disc = fp.sub(fp.sqr(b, ops), fp.dbl(fp.dbl(c, ops), ops), ops);
    if disc == 0 {
        return None;
    }
    let sd = qt.sqrt_opt(disc, ops)?;
    let neg_b = fp.neg(b, ops);
    let r1 = fp.mul(fp.add(neg_b, sd, ops), inv2, ops);
    let r2 = fp.mul(fp.sub(neg_b, sd, ops), inv2, ops);
    Some(if r1 <= r2 { (r1, r2) } else { (r2, r1) })
}

// ── Deterministic Zero-CZ Depressed-Cubic Splitter (Frozen R1-G3-L1a) ──────

#[derive(Clone, Debug)]
pub struct ZeroCzCubicCtx {
    pub p: u64,
    pub inv2: u64,
    pub inv3: u64,
    pub s3: u32,
    pub q_odd: u64,
    pub fp_sylow_gen: u64,
    pub nr: u64,
    pub t1_sylow_gen: (u64, u64),
}

impl ZeroCzCubicCtx {
    pub fn new_counted(p: u64, qt: &QuadTable, ops: &mut OpCount) -> Self {
        let fp = Fp::new(p);
        let inv2 = p.div_ceil(2);
        let inv3 = fp.inv(3, ops);
        let group_ord = if p % 3 == 1 { p - 1 } else { p + 1 };
        let mut q_odd = group_ord;
        let mut s3 = 0u32;
        while q_odd.is_multiple_of(3) {
            q_odd /= 3;
            s3 += 1;
        }
        if p % 3 == 1 {
            let third = (p - 1) / 3;
            let mut z = 2u64;
            let sylow_gen = loop {
                if fp.pow(z, third, ops) != 1 {
                    break fp.pow(z, q_odd, ops);
                }
                z += 1;
            };
            Self {
                p,
                inv2,
                inv3,
                s3,
                q_odd,
                fp_sylow_gen: sylow_gen,
                nr: 0,
                t1_sylow_gen: (1, 0),
            }
        } else {
            let mut nr = 2u64;
            while qt.legendre(nr, ops) != -1 {
                nr += 1;
            }
            let third = (p + 1) / 3;
            let mut a = 1u64;
            let sylow_gen = loop {
                let a2 = fp.sqr(a, ops);
                let den_inv = fp.inv(fp.sub(a2, nr, ops), ops);
                let u = (
                    fp.mul(fp.add(a2, nr, ops), den_inv, ops),
                    fp.mul(fp.dbl(a, ops), den_inv, ops),
                );
                if fp2_t1_pow(fp, nr, u, third, ops) != (1, 0) {
                    break fp2_t1_pow(fp, nr, u, q_odd, ops);
                }
                a += 1;
            };
            Self {
                p,
                inv2,
                inv3,
                s3,
                q_odd,
                fp_sylow_gen: 1,
                nr,
                t1_sylow_gen: sylow_gen,
            }
        }
    }

    fn cbrt_fp(&self, y: u64, ops: &mut OpCount) -> Option<u64> {
        let fp = Fp::new(self.p);
        if y == 0 {
            return Some(0);
        }
        let e = if self.q_odd % 3 == 2 {
            (self.q_odd + 1) / 3
        } else {
            (2 * self.q_odd + 1) / 3
        };
        let mut r = fp.pow(y, e, ops);
        let r3 = fp.mul(fp.sqr(r, ops), r, ops);
        let mut t = fp.mul(r3, fp.inv(y, ops), ops);

        let mut check = t;
        for _ in 0..(self.s3 - 1) {
            check = fp.mul(fp.sqr(check, ops), check, ops);
        }
        if check != 1 {
            return None;
        }
        let mut m = self.s3 - 1;
        let mut c = self.fp_sylow_gen;
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            let mut prev = t;
            while tt != 1 {
                prev = tt;
                tt = fp.mul(fp.sqr(tt, ops), tt, ops);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i) {
                b = fp.mul(fp.sqr(b, ops), b, ops);
            }
            let b3 = fp.mul(fp.sqr(b, ops), b, ops);
            let mut b3_top = b3;
            for _ in 0..(i - 1) {
                b3_top = fp.mul(fp.sqr(b3_top, ops), b3_top, ops);
            }
            if fp.mul(prev, b3_top, ops) == 1 {
                r = fp.mul(r, b, ops);
                t = fp.mul(t, b3, ops);
            } else {
                r = fp.mul(r, fp.sqr(b, ops), ops);
                t = fp.mul(t, fp.sqr(b3, ops), ops);
            }
            c = b3;
            m = i - 1;
        }
        Some(r)
    }

    fn cbrt_fp_known_cube(&self, y: u64, ops: &mut OpCount) -> u64 {
        let fp = Fp::new(self.p);
        if self.s3 == 1 {
            let e = if self.q_odd % 3 == 2 {
                (self.q_odd + 1) / 3
            } else {
                (2 * self.q_odd + 1) / 3
            };
            return fp.pow(y, e, ops);
        }
        self.cbrt_fp(y, ops).expect("verified cube")
    }

    fn cbrt_t1_known_cube(&self, u: (u64, u64), ops: &mut OpCount) -> (u64, u64) {
        let fp = Fp::new(self.p);
        let nr = self.nr;
        if u == (1, 0) {
            return (1, 0);
        }
        let e = if self.q_odd % 3 == 2 {
            (self.q_odd + 1) / 3
        } else {
            (2 * self.q_odd + 1) / 3
        };
        if self.s3 == 1 {
            return fp2_t1_pow(fp, nr, u, e, ops);
        }
        let u_inv = (u.0, fp.neg(u.1, ops));
        let mut r = fp2_t1_pow(fp, nr, u, e, ops);
        let r3 = fp2_t1_cube(fp, nr, r, ops);
        let mut t = fp2_mul(fp, nr, r3, u_inv, ops);
        let mut m = self.s3 - 1;
        let mut c = self.t1_sylow_gen;
        while t != (1, 0) {
            let mut i = 0u32;
            let mut tt = t;
            let mut prev = t;
            while tt != (1, 0) {
                prev = tt;
                tt = fp2_t1_cube(fp, nr, tt, ops);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i) {
                b = fp2_t1_cube(fp, nr, b, ops);
            }
            let b3 = fp2_t1_cube(fp, nr, b, ops);
            let mut b3_top = b3;
            for _ in 0..(i - 1) {
                b3_top = fp2_t1_cube(fp, nr, b3_top, ops);
            }
            if fp2_mul(fp, nr, prev, b3_top, ops) == (1, 0) {
                r = fp2_mul(fp, nr, r, b, ops);
                t = fp2_mul(fp, nr, t, b3, ops);
            } else {
                r = fp2_mul(fp, nr, r, fp2_t1_sqr(fp, nr, b, ops), ops);
                t = fp2_mul(fp, nr, t, fp2_t1_sqr(fp, nr, b3, ops), ops);
            }
            c = b3;
            m = i - 1;
        }
        r
    }

    pub fn split_cubic_zero_cz(
        &self,
        u: &[u64; 3],
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> SplitOutcome {
        let p = self.p;
        let fp = Fp::new(p);
        let (u0, u1, u2) = (u[0], u[1], u[2]);

        let u2_sq = fp.sqr(u2, ops);
        let three_u1 = fp.add(fp.dbl(u1, ops), u1, ops);
        let p3 = fp.sub(three_u1, u2_sq, ops);

        let u2_cu = fp.mul(u2, u2_sq, ops);
        let q27 = fp.add(
            fp.sub(
                fp.mul(27 % p, u0, ops),
                fp.mul(9 % p, fp.mul(u2, u1, ops), ops),
                ops,
            ),
            fp.dbl(u2_cu, ops),
            ops,
        );

        let p3_sq = fp.sqr(p3, ops);
        let p3_cu = fp.mul(p3, p3_sq, ops);
        let q27_sq = fp.sqr(q27, ops);
        let d_y = fp.add(q27_sq, fp.dbl(fp.dbl(p3_cu, ops), ops), ops);
        if d_y == 0 {
            return SplitOutcome::Reject;
        }
        let d81 = fp.mul(p - 3, d_y, ops);
        if qt.legendre(d81, ops) != 1 {
            return SplitOutcome::Reject;
        }
        self.finish_cubic_after_pellet(u, p3, q27, p3_sq, p3_cu, q27_sq, d_y, qt, ops)
    }

    /// Complete Zero-CZ depressed-cubic root extraction after Pellet-Stickelberger discriminant check.
    #[allow(clippy::too_many_arguments)]
    pub fn finish_cubic_after_pellet(
        &self,
        u: &[u64; 3],
        p3: u64,
        q27: u64,
        p3_sq: u64,
        p3_cu: u64,
        q27_sq: u64,
        d_y: u64,
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> SplitOutcome {
        let p = self.p;
        let fp = Fp::new(p);
        let (_, u1, u2) = (u[0], u[1], u[2]);

        let r1 = if p3 == 0 {
            let Some(z1) = self.cbrt_fp(fp.neg(q27, ops), ops) else {
                return SplitOutcome::Reject;
            };
            fp.mul(fp.sub(z1, u2, ops), self.inv3, ops)
        } else if p % 3 == 1 {
            let sd = qt.sqrt_opt(d_y, ops).expect("square d_y");
            let y1 = fp.mul(fp.add(fp.neg(q27, ops), sd, ops), self.inv2, ops);
            if fp.pow(y1, (p - 1) / 3, ops) != 1 {
                return SplitOutcome::Reject;
            }
            let w = self.cbrt_fp_known_cube(y1, ops);
            let z1 = fp.sub(w, fp.mul(p3, fp.inv(w, ops), ops), ops);
            fp.mul(fp.sub(z1, u2, ops), self.inv3, ops)
        } else {
            let p3_cu_inv = fp.inv(p3_cu, ops);
            let trace_u = fp.neg(fp.add(2, fp.mul(q27_sq, p3_cu_inv, ops), ops), ops);
            if lucas_v(fp, trace_u, (p + 1) / 3, ops) != 2 {
                return SplitOutcome::Reject;
            }
            let nr_inv = fp.inv(self.nr, ops);
            let alpha = qt
                .sqrt_opt(fp.mul(d_y, nr_inv, ops), ops)
                .expect("square quotient");
            let u_re = fp.mul(trace_u, self.inv2, ops);
            let u_im = fp.mul(
                fp.mul(q27, fp.mul(p3_cu_inv, self.inv2, ops), ops),
                alpha,
                ops,
            );
            let eta = self.cbrt_t1_known_cube((u_re, u_im), ops);
            let neg_p3_inv = fp.neg(fp.mul(p3_sq, p3_cu_inv, ops), ops);
            let y1_re = fp.mul(fp.neg(q27, ops), self.inv2, ops);
            let y1_im = fp.mul(alpha, self.inv2, ops);
            let prod = fp2_mul(
                fp,
                self.nr,
                (y1_re, y1_im),
                (eta.0, fp.neg(eta.1, ops)),
                ops,
            );
            let z1 = fp.dbl(fp.mul(prod.0, neg_p3_inv, ops), ops);
            fp.mul(fp.sub(z1, u2, ops), self.inv3, ops)
        };

        let b_quad = fp.add(u2, r1, ops);
        let c_quad = fp.add(u1, fp.mul(r1, b_quad, ops), ops);
        let Some((r2, r3)) = solve_quadratic(fp, b_quad, c_quad, self.inv2, qt, ops) else {
            return SplitOutcome::Reject;
        };
        let mut roots = [r1, r2, r3];
        roots.sort_unstable();
        if roots[0] == roots[1] || roots[1] == roots[2] {
            return SplitOutcome::Reject;
        }
        SplitOutcome::LinearRoots { count: 3, roots }
    }
}

pub fn split_divisor_zero_cz(
    p: u64,
    deg: u8,
    u: &[u64; 3],
    qt: &QuadTable,
    zctx: &ZeroCzCubicCtx,
    ops: &mut OpCount,
) -> SplitOutcome {
    let fp = Fp::new(p);
    match deg {
        0 => SplitOutcome::Reject,
        1 => SplitOutcome::LinearRoots {
            count: 1,
            roots: [fp.neg(u[0], ops), 0, 0],
        },
        2 => {
            let Some((r1, r2)) = solve_quadratic(fp, u[1], u[0], zctx.inv2, qt, ops) else {
                return SplitOutcome::Reject;
            };
            SplitOutcome::LinearRoots {
                count: 2,
                roots: [r1, r2, 0],
            }
        }
        3 => zctx.split_cubic_zero_cz(u, qt, ops),
        _ => SplitOutcome::Reject,
    }
}

#[inline]
fn lucas_v(fp: Fp, t: u64, k: u64, ops: &mut OpCount) -> u64 {
    if k == 0 {
        return 2;
    }
    let mut v0 = t;
    let mut v1 = fp.sub(fp.sqr(t, ops), 2, ops);
    let bits = 64 - k.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        let prod = fp.mul(v0, v1, ops);
        if (k >> i) & 1 == 0 {
            v1 = fp.sub(prod, t, ops);
            v0 = fp.sub(fp.sqr(v0, ops), 2, ops);
        } else {
            v0 = fp.sub(prod, t, ops);
            v1 = fp.sub(fp.sqr(v1, ops), 2, ops);
        }
    }
    v0
}

#[inline]
fn fp2_mul(fp: Fp, nr: u64, a: (u64, u64), b: (u64, u64), ops: &mut OpCount) -> (u64, u64) {
    let a0b0 = fp.mul(a.0, b.0, ops);
    let a1b1 = fp.mul(a.1, b.1, ops);
    let re = fp.add(a0b0, fp.mul(nr, a1b1, ops), ops);
    let prod_s = fp.mul(fp.add(a.0, a.1, ops), fp.add(b.0, b.1, ops), ops);
    let im = fp.sub(fp.sub(prod_s, a0b0, ops), a1b1, ops);
    (re, im)
}

#[inline]
fn fp2_t1_sqr(fp: Fp, _nr: u64, a: (u64, u64), ops: &mut OpCount) -> (u64, u64) {
    let re = fp.sub(fp.dbl(fp.sqr(a.0, ops), ops), 1, ops);
    let im = fp.dbl(fp.mul(a.0, a.1, ops), ops);
    (re, im)
}

#[inline]
fn fp2_t1_cube(fp: Fp, nr: u64, a: (u64, u64), ops: &mut OpCount) -> (u64, u64) {
    let sq = fp2_t1_sqr(fp, nr, a, ops);
    fp2_mul(fp, nr, sq, a, ops)
}

fn fp2_t1_pow(
    fp: Fp,
    nr: u64,
    mut base: (u64, u64),
    mut exp: u64,
    ops: &mut OpCount,
) -> (u64, u64) {
    let mut acc = (1u64, 0u64);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp2_mul(fp, nr, acc, base, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp2_t1_sqr(fp, nr, base, ops);
        }
    }
    acc
}

// ── Frozen Round-1 Baseline Splitter (Pellet + x^p mod u + CZ) ──────────────

fn small_poly_rem(fp: Fp, a: &[u64], b: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let mut r = a.to_vec();
    vpoly_trim(&mut r);
    let db = b.len() - 1;
    let lead = b[db];
    let inv_lead = if lead == 1 { 1 } else { fp.inv(lead, ops) };
    while r.len() > db {
        let dr = r.len() - 1;
        let c = if inv_lead == 1 {
            r[dr]
        } else {
            fp.mul(r[dr], inv_lead, ops)
        };
        for j in 0..db {
            let prod = fp.mul(c, b[j], ops);
            r[dr - db + j] = fp.sub(r[dr - db + j], prod, ops);
        }
        r.pop();
        vpoly_trim(&mut r);
    }
    r
}

fn small_poly_gcd_monic(fp: Fp, a_in: &[u64], b_in: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let mut a = a_in.to_vec();
    let mut b = b_in.to_vec();
    vpoly_trim(&mut a);
    vpoly_trim(&mut b);
    while !b.is_empty() {
        let r = small_poly_rem(fp, &a, &b, ops);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        if lead != 1 {
            let li = fp.inv(lead, ops);
            for c in &mut a {
                *c = fp.mul(*c, li, ops);
            }
        }
    }
    a
}

fn small_poly_div_monic(fp: Fp, a: &[u64], m: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let dm = m.len() - 1;
    if a.len() <= dm {
        return Vec::new();
    }
    let mut rem = a.to_vec();
    let mut q = vec![0u64; a.len() - dm];
    while rem.len() > dm {
        let dr = rem.len() - 1;
        let c = rem[dr];
        q[dr - dm] = c;
        for j in 0..dm {
            let prod = fp.mul(c, m[j], ops);
            rem[dr - dm + j] = fp.sub(rem[dr - dm + j], prod, ops);
        }
        rem.pop();
    }
    vpoly_trim(&mut q);
    q
}

pub fn pellet_cubic_parity(fp: Fp, u: &[u64; 3], qt: &QuadTable, ops: &mut OpCount) -> i8 {
    let (u0, u1, u2) = (u[0], u[1], u[2]);
    let u2_sq = fp.sqr(u2, ops);
    let p3 = fp.sub(fp.add(fp.dbl(u1, ops), u1, ops), u2_sq, ops);
    let u2_cu = fp.mul(u2, u2_sq, ops);
    let q27 = fp.add(
        fp.sub(
            fp.mul(27 % fp.p, u0, ops),
            fp.mul(9 % fp.p, fp.mul(u2, u1, ops), ops),
            ops,
        ),
        fp.dbl(u2_cu, ops),
        ops,
    );
    let p3_cu = fp.mul(p3, fp.sqr(p3, ops), ops);
    let d_y = fp.add(fp.sqr(q27, ops), fp.dbl(fp.dbl(p3_cu, ops), ops), ops);
    if d_y == 0 {
        return 0;
    }
    qt.legendre(fp.mul(fp.p - 3, d_y, ops), ops)
}

fn schoolbook_poly_mul_mod(fp: Fp, a: &[u64], b: &[u64], m: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let d = m.len() - 1;
    let mut t = vec![0u64; 2 * d];
    for i in 0..a.len() {
        for j in 0..b.len() {
            let prod = fp.mul(a[i], b[j], ops);
            t[i + j] = fp.add(t[i + j], prod, ops);
        }
    }
    small_poly_rem(fp, &t, m, ops)
}

fn schoolbook_pow_xpa(fp: Fp, aa: u64, exp: u64, m: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let mut res = if m.len() == 2 {
        vec![fp.sub(aa, m[0], ops)]
    } else {
        vec![aa, 1]
    };
    let bits = 64 - exp.leading_zeros();
    let base = res.clone();
    for i in (0..(bits - 1)).rev() {
        res = schoolbook_poly_mul_mod(fp, &res, &res, m, ops);
        if (exp >> i) & 1 == 1 {
            res = schoolbook_poly_mul_mod(fp, &res, &base, m, ops);
        }
    }
    res
}

fn cz_roots_recursive(
    fp: Fp,
    u: &[u64],
    rng: &mut Rng64,
    out: &mut Vec<u64>,
    ops: &mut OpCount,
) -> bool {
    let d = u.len() - 1;
    if d == 0 {
        return true;
    }
    if d == 1 {
        out.push(fp.neg(u[0], ops));
        return true;
    }
    let half = (fp.p - 1) / 2;
    for _ in 0..64 {
        let aa = rng.gen_range_u64(fp.p);
        let mut h = schoolbook_pow_xpa(fp, aa, half, u, ops);
        if h.is_empty() {
            h.push(fp.p - 1);
        } else {
            h[0] = fp.sub(h[0], 1, ops);
            vpoly_trim(&mut h);
        }
        if h.is_empty() {
            continue;
        }
        let g = small_poly_gcd_monic(fp, u, &h, ops);
        let dg = g.len() - 1;
        if dg == 0 || dg == d {
            continue;
        }
        let q = small_poly_div_monic(fp, u, &g, ops);
        return cz_roots_recursive(fp, &g, rng, out, ops)
            && cz_roots_recursive(fp, &q, rng, out, ops);
    }
    false
}

pub fn split_divisor_baseline_cz(
    p: u64,
    deg: u8,
    u: &[u64; 3],
    qt: &QuadTable,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> SplitOutcome {
    let fp = Fp::new(p);
    match deg {
        0 => SplitOutcome::Reject,
        1 => SplitOutcome::LinearRoots {
            count: 1,
            roots: [fp.neg(u[0], ops), 0, 0],
        },
        2 => {
            let u_vec = [u[0], u[1], 1];
            let xp = schoolbook_pow_xpa(fp, 0, p, &u_vec, ops);
            if !(xp.len() == 2 && xp[0] == 0 && xp[1] == 1) {
                return SplitOutcome::Reject;
            }
            let mut out = Vec::with_capacity(2);
            if !cz_roots_recursive(fp, &u_vec, rng, &mut out, ops) || out.len() != 2 {
                return SplitOutcome::Reject;
            }
            out.sort_unstable();
            if out[0] == out[1] {
                return SplitOutcome::Reject;
            }
            SplitOutcome::LinearRoots {
                count: 2,
                roots: [out[0], out[1], 0],
            }
        }
        3 => {
            if pellet_cubic_parity(fp, u, qt, ops) != 1 {
                return SplitOutcome::Reject;
            }
            let u_vec = [u[0], u[1], u[2], 1];
            let xp = schoolbook_pow_xpa(fp, 0, p, &u_vec, ops);
            if !(xp.len() == 2 && xp[0] == 0 && xp[1] == 1) {
                return SplitOutcome::Reject;
            }
            let mut out = Vec::with_capacity(3);
            if !cz_roots_recursive(fp, &u_vec, rng, &mut out, ops) || out.len() != 3 {
                return SplitOutcome::Reject;
            }
            out.sort_unstable();
            if out[0] == out[1] || out[1] == out[2] {
                return SplitOutcome::Reject;
            }
            SplitOutcome::LinearRoots {
                count: 3,
                roots: [out[0], out[1], out[2]],
            }
        }
        _ => SplitOutcome::Reject,
    }
}

// ── Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Smoothness Oracle ─

/// Precomputed factor-base vanishing polynomial `P_B(x) = prod_{x_i in B} (x - x_i)`
/// and balanced binary subproduct/remainder-tree batch classifier over `M` candidate divisors.
#[derive(Clone, Debug)]
pub struct RemainderTreeOracle {
    pub p: u64,
    pub p_b: Vec<u64>,
}

impl RemainderTreeOracle {
    /// Build `P_B(x) = prod_{x_i in B} (x - x_i)` via balanced binary product tree (cold setup charged!).
    pub fn build_counted(p: u64, fb_xs: &[u32], ops: &mut OpCount) -> Self {
        let fp = Fp::new(p);
        if fb_xs.is_empty() {
            return Self { p, p_b: vec![1] };
        }
        let mut level: Vec<Vec<u64>> = fb_xs
            .iter()
            .map(|&x| vec![fp.neg(x as u64, ops), 1])
            .collect();
        while level.len() > 1 {
            let mut next = Vec::with_capacity(level.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < level.len() {
                next.push(vpoly_mul(fp, &level[i], &level[i + 1], ops));
                i += 2;
            }
            if i < level.len() {
                next.push(level[i].clone());
            }
            level = next;
        }
        Self {
            p,
            p_b: level.into_iter().next().unwrap(),
        }
    }

    /// Evaluate `P_B(x) mod u_j(x)` simultaneously across a batch of `M` monic candidate
    /// polynomials `u_1, ..., u_M` (`1 <= deg u_j <= 3`) using a binary subproduct tree `T_U`
    /// and top-down remainder propagation, classifying `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP`.
    pub fn classify_batch(
        &self,
        candidates: &[(u8, [u64; 3])],
        qt: &QuadTable,
        zctx: &ZeroCzCubicCtx,
        allow_quad_1lp: bool,
        ops: &mut OpCount,
    ) -> Vec<BatchSmoothClass> {
        let m = candidates.len();
        if m == 0 {
            return Vec::new();
        }
        let fp = Fp::new(self.p);
        let inv2 = self.p.div_ceil(2);

        // Convert candidates to monic Vec<u64> leaves:
        let leaves: Vec<Vec<u64>> = candidates
            .iter()
            .map(|&(deg, u)| {
                let d = deg as usize;
                let mut v = Vec::with_capacity(d + 1);
                for &c in u.iter().take(d) {
                    v.push(c);
                }
                v.push(1);
                v
            })
            .collect();

        // Build balanced binary subproduct tree `T_U` recursively and propagate remainders top-down:
        let tree = build_subproduct_tree(fp, &leaves, ops);
        let mut leaf_rems = vec![Vec::new(); m];
        propagate_remainders(fp, &self.p_b, &tree, 0, &mut leaf_rems, ops);

        // Classify each leaf from `g_j = gcd(P_B mod u_j, u_j)` and cofactor `c_j = u_j / g_j`:
        let mut out = Vec::with_capacity(m);
        for j in 0..m {
            let deg_u = candidates[j].0 as usize;
            if deg_u == 0 {
                out.push(BatchSmoothClass::Reject);
                continue;
            }
            let u_poly = &leaves[j];
            let g_poly = small_poly_gcd_monic(fp, u_poly, &leaf_rems[j], ops);
            let deg_g = g_poly.len().saturating_sub(1);
            if deg_g == 0 {
                out.push(BatchSmoothClass::Reject);
                continue;
            }
            let deg_c = deg_u - deg_g;
            let c_poly = if deg_c == 0 {
                vec![1]
            } else {
                small_poly_div_monic(fp, u_poly, &g_poly, ops)
            };

            // Extract FB roots of `g_poly` (`deg_g in {1, 2, 3}`, guaranteed distinct roots in B):
            let fb_roots = match deg_g {
                1 => vec![fp.neg(g_poly[0], ops)],
                2 => {
                    let Some((r1, r2)) = solve_quadratic(fp, g_poly[1], g_poly[0], inv2, qt, ops)
                    else {
                        out.push(BatchSmoothClass::Reject);
                        continue;
                    };
                    vec![r1, r2]
                }
                3 => {
                    let g_arr = [g_poly[0], g_poly[1], g_poly[2]];
                    match zctx.split_cubic_zero_cz(&g_arr, qt, ops) {
                        SplitOutcome::LinearRoots { count: 3, roots } => roots.to_vec(),
                        _ => {
                            out.push(BatchSmoothClass::Reject);
                            continue;
                        }
                    }
                }
                _ => {
                    out.push(BatchSmoothClass::Reject);
                    continue;
                }
            };

            // Classify cofactor `c_poly` (`deg_c in {0, 1, 2}`):
            match deg_c {
                0 => out.push(BatchSmoothClass::Smooth0Lp { fb_roots }),
                1 => {
                    let lp1 = fp.neg(c_poly[0], ops);
                    out.push(BatchSmoothClass::Deg1OneLp { fb_roots, lp1 });
                }
                2 => {
                    let fb_root = fb_roots[0];
                    let q1 = c_poly[1];
                    let q0 = c_poly[0];
                    let disc = fp.sub(fp.sqr(q1, ops), fp.dbl(fp.dbl(q0, ops), ops), ops);
                    let leg = qt.legendre(disc, ops);
                    if leg == 1 {
                        let sd = qt.sqrt_opt(disc, ops).expect("square disc");
                        let neg_q1 = fp.neg(q1, ops);
                        let lp1 = fp.mul(fp.add(neg_q1, sd, ops), inv2, ops);
                        let lp2 = fp.mul(fp.sub(neg_q1, sd, ops), inv2, ops);
                        out.push(BatchSmoothClass::Deg1TwoLp { fb_root, lp1, lp2 });
                    } else if leg == -1 && allow_quad_1lp {
                        out.push(BatchSmoothClass::QuadOneLp { fb_root, q0, q1 });
                    } else {
                        out.push(BatchSmoothClass::Reject);
                    }
                }
                _ => out.push(BatchSmoothClass::Reject),
            }
        }
        out
    }
}

enum SubTree {
    Leaf {
        poly: Vec<u64>,
    },
    Node {
        poly: Vec<u64>,
        left: Box<SubTree>,
        right: Box<SubTree>,
        left_count: usize,
    },
}

impl SubTree {
    fn poly(&self) -> &[u64] {
        match self {
            Self::Leaf { poly } | Self::Node { poly, .. } => poly,
        }
    }
}

fn build_subproduct_tree(fp: Fp, leaves: &[Vec<u64>], ops: &mut OpCount) -> SubTree {
    if leaves.len() == 1 {
        return SubTree::Leaf {
            poly: leaves[0].clone(),
        };
    }
    let mid = leaves.len() / 2;
    let left = build_subproduct_tree(fp, &leaves[..mid], ops);
    let right = build_subproduct_tree(fp, &leaves[mid..], ops);
    let poly = vpoly_mul(fp, left.poly(), right.poly(), ops);
    SubTree::Node {
        poly,
        left: Box::new(left),
        right: Box::new(right),
        left_count: mid,
    }
}

fn propagate_remainders(
    fp: Fp,
    parent_rem: &[u64],
    node: &SubTree,
    offset: usize,
    out: &mut [Vec<u64>],
    ops: &mut OpCount,
) {
    let rem = vpoly_rem_monic(fp, parent_rem, node.poly(), ops);
    match node {
        SubTree::Leaf { .. } => {
            out[offset] = rem;
        }
        SubTree::Node {
            left,
            right,
            left_count,
            ..
        } => {
            propagate_remainders(fp, &rem, left, offset, out, ops);
            propagate_remainders(fp, &rem, right, offset + left_count, out, ops);
        }
    }
}
