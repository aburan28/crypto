//! Genus-3 Mumford degree-<=3 point-splitting oracles over `F_p`:
//! - `BaselineCz`: Pellet-Stickelberger parity prefilter + schoolbook `x^p mod u` + randomized CZ.
//! - `UnrolledFrobVieta`: Pellet + unrolled register `x^p mod u` + deterministic linear split + Vieta quadratic completion.
//! - `ZeroCzDepressedCubic` (Lead G3-L1a): Depressed-cubic Lucas/Cardano `(3)`-cycle false-positive elimination
//!   + deterministic AMM 3-Sylow cube-root extraction (zero CZ loops for all `p > 3`) + Vieta quadratic completion.
//! - `Quad1Lp` (Lead G3-L1b): Harvests both `(1,1,1)` splits AND `(1,2)` (`chi(disc u) = -1`, `3x` more frequent
//!   than `(1,1,1)`), canonicalizing irreducible quadratic divisors `[Q_2(x), +-V_0(x)]` as signed 1LP vertices.

use crate::field::{Fp, OpCount, QuadTable, Rng64};

/// Result of attempting to split a reduced divisor `[u, v]` (`1 <= deg u <= 3`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SplitOutcome {
    /// Did not split under the active smoothness criterion.
    Reject,
    /// Completely split into `k = deg u` affine `F_p` roots `(x_i)` (distinct).
    LinearRoots { count: usize, roots: [u64; 3] },
    /// Degree-3 `(1, 2)` factorization `u(x) = (x - r1) * Q_2(x)` with `Q_2(x) = x^2 + q1 x + q0`
    /// irreducible over `F_p` (`chi(q1^2 - 4 q0) = -1`).
    Quad1Lp { r1: u64, q0: u64, q1: u64 },
}

/// Canonicalized irreducible-quadratic prime divisor `[Q_2(x), +-V_0(x)]` on `Jac(C_3)(F_p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct CanonQuadDiv {
    pub q0: u32,
    pub q1: u32,
    pub v0: u32,
    pub v1: u32,
}

/// Given `v(x) = v2 x^2 + v1 x + v0` and irreducible `Q_2(x) = x^2 + q1 x + q0`,
/// compute `V_0(x) = v(x) mod Q_2(x) = c1 x + c0` and return `(CanonQuadDiv, sign)`
/// where `sign == 0` iff `V_0 == 0` (2-torsion).
pub fn canonicalize_quad_divisor(
    p: u64,
    q0: u64,
    q1: u64,
    v: &[u64; 3],
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<(CanonQuadDiv, i8)> {
    let fp = Fp::new(p);
    // Verify irreducibility: disc(Q_2) = q1^2 - 4*q0 must be a non-square in F_p.
    let q1_sq = fp.sqr(q1, ops);
    let two_q0 = fp.dbl(q0, ops);
    let four_q0 = fp.dbl(two_q0, ops);
    let disc_q = fp.sub(q1_sq, four_q0, ops);
    if qt.legendre(disc_q, ops) != -1 {
        return None;
    }

    // V_0(x) = v(x) mod (x^2 + q1 x + q0) = (v1 - v2*q1) x + (v0 - v2*q0)
    let v2_q1 = fp.mul(v[2], q1, ops);
    let c1 = fp.sub(v[1], v2_q1, ops);
    let v2_q0 = fp.mul(v[2], q0, ops);
    let c0 = fp.sub(v[0], v2_q0, ops);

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
        let nc0 = fp.neg(c0, ops);
        let nc1 = fp.neg(c1, ops);
        Some((
            CanonQuadDiv {
                q0: q0 as u32,
                q1: q1 as u32,
                v0: nc0 as u32,
                v1: nc1 as u32,
            },
            -1,
        ))
    }
}

// ── Precomputed deterministic 3-Sylow AMM Cube-Root Context (Zero-CZ) ───────

/// Per-prime precomputed constants for Lead G3-L1 deterministic depressed-cubic splitting
/// and Adleman-Manders-Miller 3-Sylow cube-root extraction over `F_p*` (`p = 1 mod 3`)
/// or the norm-1 torus `T_1 subset F_{p^2}*` (`p = 2 mod 3`).
#[derive(Clone, Debug)]
pub struct ZeroCzCubicCtx {
    pub p: u64,
    pub inv2: u64,
    pub inv3: u64,
    /// `s >= 1` and `q_odd` (`3 ∤ q_odd`) with `p - (-3|p) = 3^s * q_odd`.
    pub s3: u32,
    pub q_odd: u64,
    /// When `p = 1 mod 3`: generator `g3` of the 3-Sylow subgroup of `F_p*` (`ord(g3) = 3^s`),
    /// and primitive cube root of unity `omega = g3^{3^{s-1}}`.
    pub fp_sylow_gen: u64,
    pub fp_omega: u64,
    /// When `p = 2 mod 3`: fixed quadratic non-residue `nr` (`F_{p^2} = F_p[sqrt(nr)]`),
    /// generator `(g_re, g_im)` of the 3-Sylow subgroup of `T_1` (`ord = 3^s`),
    /// and primitive cube root of unity `(om_re, om_im)` in `T_1`.
    pub nr: u64,
    pub t1_sylow_gen: (u64, u64),
    pub t1_omega: (u64, u64),
}

impl ZeroCzCubicCtx {
    pub fn new_counted(p: u64, qt: &QuadTable, ops: &mut OpCount) -> Self {
        assert!(p >= 5, "ZeroCzCubicCtx requires prime p >= 5");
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
            let mut omega = sylow_gen;
            for _ in 0..(s3 - 1) {
                let sq = fp.sqr(omega, ops);
                omega = fp.mul(sq, omega, ops);
            }
            Self {
                p,
                inv2,
                inv3,
                s3,
                q_odd,
                fp_sylow_gen: sylow_gen,
                fp_omega: omega,
                nr: 0,
                t1_sylow_gen: (1, 0),
                t1_omega: (1, 0),
            }
        } else {
            // p = 2 mod 3: find smallest quadratic non-residue `nr` in F_p
            let mut nr = 2u64;
            while qt.legendre(nr, ops) != -1 {
                nr += 1;
            }
            let third = (p + 1) / 3;
            // Search elements (a + sqrt(nr)) -> norm-1 element (a + sqrt(nr))^{1 - p}
            // Note (a + sqrt(nr))^p = a - sqrt(nr), so (a + sqrt(nr)) / (a - sqrt(nr))
            // = ((a^2 + nr) + 2 a sqrt(nr)) / (a^2 - nr) lies in T_1.
            let mut a = 1u64;
            let sylow_gen = loop {
                let a2 = fp.sqr(a, ops);
                let den = fp.sub(a2, nr, ops);
                let den_inv = fp.inv(den, ops);
                let num_re = fp.add(a2, nr, ops);
                let two_a = fp.dbl(a, ops);
                let u = (fp.mul(num_re, den_inv, ops), fp.mul(two_a, den_inv, ops));
                let chk = fp2_t1_pow(fp, nr, u, third, ops);
                if chk != (1, 0) {
                    break fp2_t1_pow(fp, nr, u, q_odd, ops);
                }
                a += 1;
            };
            let mut omega = sylow_gen;
            for _ in 0..(s3 - 1) {
                omega = fp2_t1_cube(fp, nr, omega, ops);
            }
            Self {
                p,
                inv2,
                inv3,
                s3,
                q_odd,
                fp_sylow_gen: 1,
                fp_omega: 1,
                nr,
                t1_sylow_gen: sylow_gen,
                t1_omega: omega,
            }
        }
    }

    /// Deterministic cube root in `F_p*` (`p = 1 mod 3`): returns `Some(w)` with `w^3 == y mod p`,
    /// or `None` if `y` is not a cubic residue. Zero randomness, works for arbitrary `3^s || p - 1`.
    fn cbrt_fp(&self, y: u64, ops: &mut OpCount) -> Option<u64> {
        let fp = Fp::new(self.p);
        if y == 0 {
            return Some(0);
        }
        // Let q_odd === 1 or 2 (mod 3).
        // If q_odd === 2 (mod 3): e = (q_odd + 1)/3 -> 3e = q_odd + 1 -> (y^e)^3 = y * y^{q_odd}.
        // If q_odd === 1 (mod 3): e = (2*q_odd + 1)/3 -> 3e = 2*q_odd + 1 -> (y^e)^3 = y * (y^{q_odd})^2.
        let (mut r, mut t) = if self.q_odd % 3 == 2 {
            let k = (self.q_odd - 2) / 3;
            // y^k, y^{3k+1} = y^{q_odd-1}, y^e = y^{k+1}, y^{q_odd} = y^e * y^{2k+1}
            let yk = fp.pow(y, k, ops);
            let r0 = fp.mul(yk, y, ops); // y^{(q_odd+1)/3}
            let r0_sq = fp.sqr(r0, ops);
            let r0_cu = fp.mul(r0_sq, r0, ops);
            let y_inv = fp.inv(y, ops);
            let t0 = fp.mul(r0_cu, y_inv, ops); // t0 = y^{q_odd}, r0^3 = y * t0
            (r0, t0)
        } else {
            let e = (2 * self.q_odd + 1) / 3;
            let r0 = fp.pow(y, e, ops);
            let r0_sq = fp.sqr(r0, ops);
            let r0_cu = fp.mul(r0_sq, r0, ops);
            let y_inv = fp.inv(y, ops);
            let t0 = fp.mul(r0_cu, y_inv, ops); // t0 = y^{2*q_odd}, r0^3 = y * t0
            (r0, t0)
        };

        // Check cubicity: t must have order dividing 3^{s3 - 1}, i.e. t^{3^{s3 - 1}} == 1!
        let mut check = t;
        for _ in 0..(self.s3 - 1) {
            let sq = fp.sqr(check, ops);
            check = fp.mul(sq, check, ops);
        }
        if check != 1 {
            return None;
        }

        // AMM 3-Sylow discrete-log elimination: maintain r^3 = y * t with ord(t) | 3^{m}
        let mut m = self.s3 - 1;
        let mut c = self.fp_sylow_gen; // ord(c) = 3^{s3}
        while t != 1 {
            // Find smallest i >= 1 such that t^{3^i} == 1 (1 <= i <= m)
            let mut i = 0u32;
            let mut tt = t;
            let mut prev = t;
            while tt != 1 {
                prev = tt;
                let sq = fp.sqr(tt, ops);
                tt = fp.mul(sq, tt, ops);
                i += 1;
            }
            // Now `prev` has exact order 3 (`prev in {omega, omega^2}`).
            // Advance generator `b = c^{3^{m - i}}` so `ord(b) = 3^{i + 1}` and `ord(b^3) = 3^i`.
            let mut b = c;
            for _ in 0..(m - i) {
                let sq = fp.sqr(b, ops);
                b = fp.mul(sq, b, ops);
            }
            let b_sq = fp.sqr(b, ops);
            let b3 = fp.mul(b_sq, b, ops); // ord(b3) = 3^i
                                           // Top power of b3 has order 3:
            let mut b3_top = b3;
            for _ in 0..(i - 1) {
                let sq = fp.sqr(b3_top, ops);
                b3_top = fp.mul(sq, b3_top, ops);
            }
            // Choose exponent d in {1, 2} so prev * (b3_top)^d == 1:
            let prod1 = fp.mul(prev, b3_top, ops);
            if prod1 == 1 {
                // Multiply r by b^{-1}? Wait: r^3 = y * t -> (r * b^{-1})^3 = y * (t * b3^{-1})!
                // Even simpler without inversion: b^{-1} in 3-Sylow? Better: choose d in {1, 2}
                // so t * (b3)^d has smaller order, which multiplies r by b^d?
                // Check: (r * b^d)^3 = r^3 * b3^d = y * (t * b3^d)! YES!! ZERO INVERSIONS!!
                r = fp.mul(r, b, ops);
                t = fp.mul(t, b3, ops);
            } else {
                let b2 = fp.sqr(b, ops);
                let b3_2 = fp.sqr(b3, ops);
                r = fp.mul(r, b2, ops);
                t = fp.mul(t, b3_2, ops);
            }
            c = b3;
            m = i - 1;
        }
        // Now r^3 == y * 1 == y! Wait: check wait — if (r * b^d)^3 = y * (t * b3^d),
        // when t == 1 we have r^3 == y! Let's assert in debug builds!
        debug_assert_eq!(((r * r) % self.p * r) % self.p, y % self.p);
        Some(r)
    }

    /// Lead G3-L1a: Deterministic Zero-CZ cubic `(1,1,1)` splitter and root extractor.
    /// Rejects `(1,2)` in `3 fsqr + 4 fmul` via Stickelberger, eliminates the `2:1` `(3)`-cycle
    /// false positives via scalar/Lucas cubicity (`1.5-2 FPM/bit`), and extracts all 3 roots
    /// deterministically via AMM cube root + Vieta quadratic completion.
    pub fn split_cubic_zero_cz(
        &self,
        u: &[u64; 3],
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> SplitOutcome {
        let p = self.p;
        let fp = Fp::new(p);
        let (u0, u1, u2) = (u[0], u[1], u[2]);

        // P3 = 3*u1 - u2^2, Q27 = 27*u0 - 9*u2*u1 + 2*u2^3
        let u2_sq = fp.sqr(u2, ops);
        let two_u1 = fp.dbl(u1, ops);
        let three_u1 = fp.add(two_u1, u1, ops);
        let p3 = fp.sub(three_u1, u2_sq, ops);

        let u2_cu = fp.mul(u2, u2_sq, ops);
        let two_u2_cu = fp.dbl(u2_cu, ops);
        let u2_u1 = fp.mul(u2, u1, ops);
        let nine_u2_u1 = fp.mul(9 % p, u2_u1, ops);
        let c27_u0 = fp.mul(27 % p, u0, ops);
        let q27_1 = fp.sub(c27_u0, nine_u2_u1, ops);
        let q27 = fp.add(q27_1, two_u2_cu, ops);

        // D_Y = Q27^2 + 4 * P3^3; note 81 * disc(u) = -3 * D_Y!
        let p3_sq = fp.sqr(p3, ops);
        let p3_cu = fp.mul(p3, p3_sq, ops);
        let two_p3_cu = fp.dbl(p3_cu, ops);
        let four_p3_cu = fp.dbl(two_p3_cu, ops);
        let q27_sq = fp.sqr(q27, ops);
        let d_y = fp.add(q27_sq, four_p3_cu, ops);
        if d_y == 0 {
            // disc(u) == 0 -> repeated root, not a squarefree (1,1,1) split
            return SplitOutcome::Reject;
        }

        // Stickelberger parity prefilter: chi(disc u) = chi(-3 * d_y) must be +1!
        let neg3 = p - 3;
        let d81 = fp.mul(neg3, d_y, ops);
        if qt.legendre(d81, ops) != 1 {
            return SplitOutcome::Reject;
        }

        // Extract one root r1 of u(x) = x^3 + u2 x^2 + u1 x + u0 deterministically:
        let r1 = if p3 == 0 {
            // Only possible when p = 1 mod 3 (since d_y = q27^2 != 0 -> chi(-3) == +1).
            let neg_q27 = fp.neg(q27, ops);
            let Some(z1) = self.cbrt_fp(neg_q27, ops) else {
                return SplitOutcome::Reject;
            };
            let diff = fp.sub(z1, u2, ops);
            fp.mul(diff, self.inv3, ops)
        } else if p % 3 == 1 {
            // chi(-3) == +1 and chi(-3 * d_y) == +1 => d_y is a nonzero square in F_p!
            let sd = qt.sqrt_opt(d_y, ops).expect("d_y is a square");
            let neg_q27 = fp.neg(q27, ops);
            let num = fp.add(neg_q27, sd, ops);
            let y1 = fp.mul(num, self.inv2, ops);
            // Quick cubicity gate (p-1)/3 before AMM extraction:
            // Note cbrt_fp checks cubicity directly in one exponentiation when s3 == 1;
            // for s3 >= 2, cbrt_fp's check loop also rejects non-cubes with 1 exp + (s3-1) cubes,
            // and we avoid `inv(y)` on rejects by testing y1^{(p-1)/3} == 1 first!
            if fp.pow(y1, (p - 1) / 3, ops) != 1 {
                return SplitOutcome::Reject;
            }
            let w = self.cbrt_fp_known_cube(y1, ops);
            let w_inv = fp.inv(w, ops);
            let p3_winv = fp.mul(p3, w_inv, ops);
            let z1 = fp.sub(w, p3_winv, ops);
            let diff = fp.sub(z1, u2, ops);
            fp.mul(diff, self.inv3, ops)
        } else {
            // p = 2 mod 3: d_y is a non-square in F_p!
            // Map F_p[sqrt(d_y)] isomorphically to F_p[sqrt(nr)] via sqrt(d_y) = alpha * sqrt(nr),
            // where alpha = sqrt(d_y / nr) in F_p!
            // Even faster: screen cubicity FIRST via Lucas V_{(p+1)/3}(T) == 2 in F_p,
            // where T = -2 - Q27^2 / P3^3!
            let p3_cu_inv = fp.inv(p3_cu, ops);
            let ratio = fp.mul(q27_sq, p3_cu_inv, ops);
            let two_plus_ratio = fp.add(2, ratio, ops);
            let trace_u = fp.neg(two_plus_ratio, ops);
            if lucas_v(fp, trace_u, (p + 1) / 3, ops) != 2 {
                return SplitOutcome::Reject;
            }
            // Survived! u(x) is 100% guaranteed to split completely!
            // Form U = Y1^2 / (-P3)^3 in F_p[sqrt(nr)]:
            // Y1 = (-Q27 + sqrt(d_y))/2, Y1^2 = ((Q27^2 + 2 P3^3) - Q27 sqrt(d_y)) / 2,
            // (-P3)^3 = -P3^3, so U = (-(Q27^2 + 2 P3^3) + Q27 sqrt(d_y)) / (2 P3^3)
            // = (trace_u / 2) + (Q27 / (2 P3^3)) * alpha * sqrt(nr) where alpha^2 = d_y / nr!
            let nr_inv = fp.inv(self.nr, ops);
            let dy_over_nr = fp.mul(d_y, nr_inv, ops);
            let alpha = qt
                .sqrt_opt(dy_over_nr, ops)
                .expect("two non-squares have square quotient");
            let u_re = fp.mul(trace_u, self.inv2, ops);
            let half_p3cu_inv = fp.mul(p3_cu_inv, self.inv2, ops);
            let q27_scaled = fp.mul(q27, half_p3cu_inv, ops);
            let u_im = fp.mul(q27_scaled, alpha, ops);
            let eta = self
                .cbrt_t1_known_cube((u_re, u_im), ops)
                .expect("verified Lucas cube");

            // W = (-P3)^{-1} * Y1 * conj(eta), and Z1 = 2 * Re(W)!
            // Note (-P3)^{-1} = -P3^2 * P3^{-3} = -p3_sq * p3_cu_inv (ZERO extra inversions!).
            let neg_p3_inv = fp.neg(fp.mul(p3_sq, p3_cu_inv, ops), ops);
            let y1_re = fp.mul(fp.neg(q27, ops), self.inv2, ops);
            let y1_im = fp.mul(alpha, self.inv2, ops);
            let eta_conj = (eta.0, fp.neg(eta.1, ops));
            let prod = fp2_mul(fp, self.nr, (y1_re, y1_im), eta_conj, ops);
            let w_re = fp.mul(prod.0, neg_p3_inv, ops);
            let z1 = fp.dbl(w_re, ops);
            let diff = fp.sub(z1, u2, ops);
            fp.mul(diff, self.inv3, ops)
        };

        // Vieta quadratic cofactor completion: u(x) = (x - r1)(x^2 + B x + C)
        let b_quad = fp.add(u2, r1, ops);
        let r1_b = fp.mul(r1, b_quad, ops);
        let c_quad = fp.add(u1, r1_b, ops);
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
        self.cbrt_fp(y, ops)
            .expect("y already passed cubicity check")
    }

    fn cbrt_t1_known_cube(&self, u: (u64, u64), ops: &mut OpCount) -> Option<(u64, u64)> {
        let fp = Fp::new(self.p);
        let nr = self.nr;
        if u == (1, 0) {
            return Some((1, 0));
        }
        if self.s3 == 1 {
            let e = if self.q_odd % 3 == 2 {
                (self.q_odd + 1) / 3
            } else {
                (2 * self.q_odd + 1) / 3
            };
            return Some(fp2_t1_pow(fp, nr, u, e, ops));
        }
        let u_inv = (u.0, fp.neg(u.1, ops));
        let e = if self.q_odd % 3 == 2 {
            (self.q_odd + 1) / 3
        } else {
            (2 * self.q_odd + 1) / 3
        };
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
            let prod1 = fp2_mul(fp, nr, prev, b3_top, ops);
            if prod1 == (1, 0) {
                r = fp2_mul(fp, nr, r, b, ops);
                t = fp2_mul(fp, nr, t, b3, ops);
            } else {
                let b2 = fp2_t1_sqr(fp, nr, b, ops);
                let b3_2 = fp2_t1_sqr(fp, nr, b3, ops);
                r = fp2_mul(fp, nr, r, b2, ops);
                t = fp2_mul(fp, nr, t, b3_2, ops);
            }
            c = b3;
            m = i - 1;
        }
        Some(r)
    }
}

#[inline]
fn lucas_v(fp: Fp, t: u64, k: u64, ops: &mut OpCount) -> u64 {
    if k == 0 {
        return 2;
    }
    let mut v0 = t;
    let t_sq = fp.sqr(t, ops);
    let mut v1 = fp.sub(t_sq, 2, ops);
    let bits = 64 - k.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        let prod = fp.mul(v0, v1, ops);
        if (k >> i) & 1 == 0 {
            v1 = fp.sub(prod, t, ops);
            let v0_sq = fp.sqr(v0, ops);
            v0 = fp.sub(v0_sq, 2, ops);
        } else {
            v0 = fp.sub(prod, t, ops);
            let v1_sq = fp.sqr(v1, ops);
            v1 = fp.sub(v1_sq, 2, ops);
        }
    }
    v0
}

#[inline]
fn fp2_mul(fp: Fp, nr: u64, a: (u64, u64), b: (u64, u64), ops: &mut OpCount) -> (u64, u64) {
    let a0b0 = fp.mul(a.0, b.0, ops);
    let a1b1 = fp.mul(a.1, b.1, ops);
    let nr_a1b1 = fp.mul(nr, a1b1, ops);
    let re = fp.add(a0b0, nr_a1b1, ops);
    let s_a = fp.add(a.0, a.1, ops);
    let s_b = fp.add(b.0, b.1, ops);
    let prod_s = fp.mul(s_a, s_b, ops);
    let im_1 = fp.sub(prod_s, a0b0, ops);
    let im = fp.sub(im_1, a1b1, ops);
    (re, im)
}

#[inline]
fn fp2_t1_sqr(fp: Fp, _nr: u64, a: (u64, u64), ops: &mut OpCount) -> (u64, u64) {
    // On the norm-1 torus T_1 (a0^2 - nr*a1^2 = 1): a0^2 + nr*a1^2 = 2*a0^2 - 1!
    let a0_sq = fp.sqr(a.0, ops);
    let two_a0_sq = fp.dbl(a0_sq, ops);
    let re = fp.sub(two_a0_sq, 1, ops);
    let a0_a1 = fp.mul(a.0, a.1, ops);
    let im = fp.dbl(a0_a1, ops);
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

/// Solve monic quadratic `x^2 + b x + c = 0` over `F_p` in `1 fsqr + 1 fmul + sqrt_lookup`.
#[inline]
pub fn solve_quadratic(
    fp: Fp,
    b: u64,
    c: u64,
    inv2: u64,
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<(u64, u64)> {
    let b2 = fp.sqr(b, ops);
    let two_c = fp.dbl(c, ops);
    let four_c = fp.dbl(two_c, ops);
    let disc = fp.sub(b2, four_c, ops);
    if disc == 0 {
        return None;
    }
    let sd = qt.sqrt_opt(disc, ops)?;
    let neg_b = fp.neg(b, ops);
    let sum1 = fp.add(neg_b, sd, ops);
    let sum2 = fp.sub(neg_b, sd, ops);
    let r1 = fp.mul(sum1, inv2, ops);
    let r2 = fp.mul(sum2, inv2, ops);
    Some(if r1 <= r2 { (r1, r2) } else { (r2, r1) })
}

// ── Unrolled Register Degree-3 Frobenius & Baseline CZ Oracles ───────────────

/// Unrolled arithmetic in `F_p[x] / (x^3 + u2 x^2 + u1 x + u0)`.
#[inline]
fn cubic_mod_sqr(fp: Fp, a: [u64; 3], u: &[u64; 3], ops: &mut OpCount) -> [u64; 3] {
    let t0 = fp.sqr(a[0], ops);
    let a0a1 = fp.mul(a[0], a[1], ops);
    let t1 = fp.dbl(a0a1, ops);
    let a0a2 = fp.mul(a[0], a[2], ops);
    let two_a0a2 = fp.dbl(a0a2, ops);
    let a1_sq = fp.sqr(a[1], ops);
    let t2 = fp.add(two_a0a2, a1_sq, ops);
    let a1a2 = fp.mul(a[1], a[2], ops);
    let t3 = fp.dbl(a1a2, ops);
    let t4 = fp.sqr(a[2], ops);

    // Reduce t4 * x^4
    let c4_u2 = fp.mul(t4, u[2], ops);
    let c3 = fp.sub(t3, c4_u2, ops);
    let c4_u1 = fp.mul(t4, u[1], ops);
    let r2_mid = fp.sub(t2, c4_u1, ops);
    let c4_u0 = fp.mul(t4, u[0], ops);
    let r1_mid = fp.sub(t1, c4_u0, ops);

    // Reduce c3 * x^3
    let c3_u2 = fp.mul(c3, u[2], ops);
    let out2 = fp.sub(r2_mid, c3_u2, ops);
    let c3_u1 = fp.mul(c3, u[1], ops);
    let out1 = fp.sub(r1_mid, c3_u1, ops);
    let c3_u0 = fp.mul(c3, u[0], ops);
    let out0 = fp.sub(t0, c3_u0, ops);
    [out0, out1, out2]
}

#[inline]
fn cubic_mod_mul_x_plus_b(
    fp: Fp,
    a: [u64; 3],
    b: u64,
    u: &[u64; 3],
    ops: &mut OpCount,
) -> [u64; 3] {
    let top = a[2];
    let top_u0 = fp.mul(top, u[0], ops);
    let top_u1 = fp.mul(top, u[1], ops);
    let top_u2 = fp.mul(top, u[2], ops);
    let x0 = fp.neg(top_u0, ops);
    let x1 = fp.sub(a[0], top_u1, ops);
    let x2 = fp.sub(a[1], top_u2, ops);
    if b == 0 {
        [x0, x1, x2]
    } else {
        let b0 = fp.mul(b, a[0], ops);
        let b1 = fp.mul(b, a[1], ops);
        let b2 = fp.mul(b, a[2], ops);
        [
            fp.add(x0, b0, ops),
            fp.add(x1, b1, ops),
            fp.add(x2, b2, ops),
        ]
    }
}

/// Unrolled `(x + shift)^exp mod (x^3 + u2 x^2 + u1 x + u0)`.
pub fn cubic_pow_x_plus_shift(
    fp: Fp,
    shift: u64,
    exp: u64,
    u: &[u64; 3],
    ops: &mut OpCount,
) -> [u64; 3] {
    let mut res = [shift, 1, 0];
    let bits = 64 - exp.leading_zeros();
    for i in (0..(bits - 1)).rev() {
        res = cubic_mod_sqr(fp, res, u, ops);
        if (exp >> i) & 1 == 1 {
            res = cubic_mod_mul_x_plus_b(fp, res, shift, u, ops);
        }
    }
    res
}

/// Compute monic `gcd(u(x), g(x))` where `u(x) = x^3 + u2 x^2 + u1 x + u0` and `deg g <= 2`.
fn gcd_cubic_with_deg2(fp: Fp, u: &[u64; 3], g_in: [u64; 3], ops: &mut OpCount) -> Vec<u64> {
    let mut a = vec![u[0], u[1], u[2], 1];
    let mut b = g_in.to_vec();
    while b.last() == Some(&0) {
        b.pop();
    }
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

fn small_poly_rem(fp: Fp, a: &[u64], b: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let mut r = a.to_vec();
    while r.last() == Some(&0) {
        r.pop();
    }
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
        while r.last() == Some(&0) {
            r.pop();
        }
    }
    r
}

/// Pellet-Stickelberger cubic discriminant parity: returns `chi(disc(u))` in `{-1, 0, +1}`.
#[inline]
pub fn pellet_cubic_parity(fp: Fp, u: &[u64; 3], qt: &QuadTable, ops: &mut OpCount) -> i8 {
    let (u0, u1, u2) = (u[0], u[1], u[2]);
    let u2_sq = fp.sqr(u2, ops);
    let two_u1 = fp.dbl(u1, ops);
    let three_u1 = fp.add(two_u1, u1, ops);
    let p3 = fp.sub(three_u1, u2_sq, ops);

    let u2_cu = fp.mul(u2, u2_sq, ops);
    let two_u2_cu = fp.dbl(u2_cu, ops);
    let u2_u1 = fp.mul(u2, u1, ops);
    let nine_u2_u1 = fp.mul(9 % fp.p, u2_u1, ops);
    let c27_u0 = fp.mul(27 % fp.p, u0, ops);
    let q27 = fp.add(fp.sub(c27_u0, nine_u2_u1, ops), two_u2_cu, ops);

    let p3_cu = fp.mul(p3, fp.sqr(p3, ops), ops);
    let four_p3_cu = fp.dbl(fp.dbl(p3_cu, ops), ops);
    let d_y = fp.add(fp.sqr(q27, ops), four_p3_cu, ops);
    if d_y == 0 {
        return 0;
    }
    let d81 = fp.mul(fp.p - 3, d_y, ops);
    qt.legendre(d81, ops)
}

/// Baseline-IC splitter: Pellet `chi(disc u) == +1` + generic schoolbook `x^p mod u` +
/// randomized recursive Cantor-Zassenhaus root finding.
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
        1 => {
            let r1 = fp.neg(u[0], ops);
            SplitOutcome::LinearRoots {
                count: 1,
                roots: [r1, 0, 0],
            }
        }
        2 => {
            let mut u_vec = vec![u[0], u[1], 1];
            if !schoolbook_splits_completely(fp, &u_vec, ops) {
                return SplitOutcome::Reject;
            }
            let mut out = Vec::with_capacity(2);
            if !cz_roots_recursive(fp, &mut u_vec, rng, &mut out, ops) || out.len() != 2 {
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
            let mut u_vec = vec![u[0], u[1], u[2], 1];
            if !schoolbook_splits_completely(fp, &u_vec, ops) {
                return SplitOutcome::Reject;
            }
            let mut out = Vec::with_capacity(3);
            if !cz_roots_recursive(fp, &mut u_vec, rng, &mut out, ops) || out.len() != 3 {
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

fn schoolbook_splits_completely(fp: Fp, m: &[u64], ops: &mut OpCount) -> bool {
    let xp = schoolbook_pow_xpa(fp, 0, fp.p, m, ops);
    xp.len() == 2 && xp[0] == 0 && xp[1] == 1
}

fn cz_roots_recursive(
    fp: Fp,
    u: &mut [u64],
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
            while h.last() == Some(&0) {
                h.pop();
            }
        }
        if h.is_empty() {
            continue;
        }
        // Monic gcd(u, h)
        let mut ga = u.to_owned();
        let mut gb = h;
        while !gb.is_empty() {
            let r = small_poly_rem(fp, &ga, &gb, ops);
            ga = gb;
            gb = r;
        }
        if let Some(&lead) = ga.last() {
            if lead != 1 {
                let li = fp.inv(lead, ops);
                for c in &mut ga {
                    *c = fp.mul(*c, li, ops);
                }
            }
        }
        let dg = ga.len() - 1;
        if dg == 0 || dg == d {
            continue;
        }
        // Quotient q = u / ga (ga is monic)
        let mut rem = u.to_owned();
        let mut q = vec![0u64; d - dg + 1];
        while rem.len() > dg {
            let dr = rem.len() - 1;
            let coef = rem[dr];
            q[dr - dg] = coef;
            for j in 0..dg {
                let prod = fp.mul(coef, ga[j], ops);
                rem[dr - dg + j] = fp.sub(rem[dr - dg + j], prod, ops);
            }
            rem.pop();
        }
        return cz_roots_recursive(fp, &mut ga, rng, out, ops)
            && cz_roots_recursive(fp, &mut q, rng, out, ops);
    }
    false
}

/// Lead G3-L1 (Unrolled Frobenius + Deterministic Linear-Factor + Vieta Quadratic Completion):
/// Optional `allow_quad_1lp` harvests `(1, 2)` divisors (`chi(disc u) == -1`) in a single
/// `gcd(x^p - x, u)` with zero false positives!
pub fn split_divisor_unrolled_frob_vieta(
    p: u64,
    deg: u8,
    u: &[u64; 3],
    qt: &QuadTable,
    allow_quad_1lp: bool,
    ops: &mut OpCount,
) -> SplitOutcome {
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    match deg {
        0 => SplitOutcome::Reject,
        1 => SplitOutcome::LinearRoots {
            count: 1,
            roots: [fp.neg(u[0], ops), 0, 0],
        },
        2 => {
            let Some((r1, r2)) = solve_quadratic(fp, u[1], u[0], inv2, qt, ops) else {
                return SplitOutcome::Reject;
            };
            SplitOutcome::LinearRoots {
                count: 2,
                roots: [r1, r2, 0],
            }
        }
        3 => {
            let par = pellet_cubic_parity(fp, u, qt, ops);
            if par == 0 {
                return SplitOutcome::Reject;
            }
            if par == -1 {
                if !allow_quad_1lp {
                    return SplitOutcome::Reject;
                }
                // Stickelberger guarantees cycle type (1, 2) with 100% yield!
                // One unrolled x^p mod u + gcd(h - x, u) isolates the unique linear factor x - r1.
                let mut h = cubic_pow_x_plus_shift(fp, 0, p, u, ops);
                h[1] = fp.sub(h[1], 1, ops);
                let g = gcd_cubic_with_deg2(fp, u, h, ops);
                if g.len() != 2 {
                    return SplitOutcome::Reject;
                }
                let r1 = fp.neg(g[0], ops);
                let q1 = fp.add(u[2], r1, ops);
                let r1_q1 = fp.mul(r1, q1, ops);
                let q0 = fp.add(u[1], r1_q1, ops);
                return SplitOutcome::Quad1Lp { r1, q0, q1 };
            }

            // par == +1: either (1,1,1) (1/3) or (3) (2/3).
            // Unrolled degree-3 Frobenius x^p mod u == x kills all (3)-cycles:
            let h = cubic_pow_x_plus_shift(fp, 0, p, u, ops);
            if h != [0, 1, 0] {
                return SplitOutcome::Reject;
            }
            // Extract 1 root deterministically via shift b = 0, 1, ... (75% hit on b = 0),
            // then extract r2, r3 directly via Vieta quadratic cofactor completion (no recursive CZ!).
            let half = (p - 1) / 2;
            for b_shift in 0..p {
                let mut hb = cubic_pow_x_plus_shift(fp, b_shift, half, u, ops);
                hb[0] = fp.sub(hb[0], 1, ops);
                if hb == [0, 0, 0] {
                    continue;
                }
                let g = gcd_cubic_with_deg2(fp, u, hb, ops);
                let r1 = match g.len() - 1 {
                    1 => fp.neg(g[0], ops),
                    2 => {
                        // Quotient x - r1 = u / g => u2 = g1 - r1 => r1 = g1 - u2
                        fp.sub(g[1], u[2], ops)
                    }
                    _ => continue,
                };
                let b_quad = fp.add(u[2], r1, ops);
                let c_quad = fp.add(u[1], fp.mul(r1, b_quad, ops), ops);
                if let Some((r2, r3)) = solve_quadratic(fp, b_quad, c_quad, inv2, qt, ops) {
                    let mut roots = [r1, r2, r3];
                    roots.sort_unstable();
                    return SplitOutcome::LinearRoots { count: 3, roots };
                }
            }
            SplitOutcome::Reject
        }
        _ => SplitOutcome::Reject,
    }
}

/// Lead G3-L1a full divisor dispatcher (deg 1, 2 via Vieta discriminant; deg 3 via Zero-CZ depressed cubic).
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
