//! R2-L3b measures line sections on plane quartics over a finite field.
//! The linear-algebra benchmark tests a planted assignment on the collected
//! sparsity pattern. Its counters cover setup, relation collection and linear algebra.

use std::collections::HashMap;

use crate::field::{
    inv_mod_u64_raw, is_prime_u128, vpoly_mul, vpoly_rem_monic, vpoly_trim, Fp, OpCount, QuadTable,
    Rng64,
};
use crate::linalg::{solve_relation_system, LaStats, LaVariant, RawRel};

/// Normalized projective point `[X : Y : Z]` in `P^2(F_p)` (first nonzero coordinate is `1`).
pub type ProjPt = [u64; 3];

/// The 15 degree-4 monomials `(i, j, k)` (`i + j + k = 4`) of a plane quartic `Q(X, Y, Z)`.
pub const QUARTIC_MONS: [(u8, u8, u8); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (3, 0, 1),
    (2, 2, 0),
    (2, 1, 1),
    (2, 0, 2),
    (1, 3, 0),
    (1, 2, 1),
    (1, 1, 2),
    (1, 0, 3),
    (0, 4, 0),
    (0, 3, 1),
    (0, 2, 2),
    (0, 1, 3),
    (0, 0, 4),
];

/// A homogeneous plane quartic `Q(X, Y, Z) = 0`.
#[derive(Clone, Debug)]
pub struct PlaneQuartic {
    pub p: u64,
    pub coeffs: [u64; 15],
}

impl PlaneQuartic {
    /// Screen coefficient patterns, check rational points for singularities,
    /// and compare the rational point count with the constructor's genus-three bound.
    pub fn new_general_smooth(p: u64, coeffs: [u64; 15]) -> Result<Self, String> {
        if !(11..(1u64 << 31)).contains(&p) || !is_prime_u128(p as u128) {
            return Err(format!("invalid prime p={p}"));
        }
        if coeffs.iter().any(|&c| c >= p) {
            return Err("quartic coefficient not reduced mod p".into());
        }
        let nz = coeffs.iter().filter(|&&c| c != 0).count();
        if nz < 11 {
            return Err("excluded sparse / special-symmetry plane quartic".into());
        }
        // Require odd-Y terms (ruling out Y -> -Y bielliptic involution) and odd-X/Z terms:
        let has_odd_y = coeffs[1] != 0 || coeffs[4] != 0 || coeffs[6] != 0 || coeffs[11] != 0;
        let has_odd_x = coeffs[1] != 0 || coeffs[2] != 0 || coeffs[6] != 0 || coeffs[9] != 0;
        if !has_odd_y || !has_odd_x {
            return Err("excluded symmetric plane quartic".into());
        }
        let q = Self { p, coeffs };
        // Check smoothness at every F_p-rational point (nabla Q != (0, 0, 0)):
        let mut pts_found = 0usize;
        // Chart Z = 1 (precompute y-polynomial per x for fast smoothness check up to p=2053+):
        let a4 = coeffs[10];
        for x in 0..p {
            let x2 = (x * x) % p;
            let x3 = (x2 * x) % p;
            let x4 = (x2 * x2) % p;
            let a3 = (coeffs[6] * x + coeffs[11]) % p;
            let a2 = (coeffs[3] * x2 + coeffs[7] * x + coeffs[12]) % p;
            let a1 = (coeffs[1] * x3 + coeffs[4] * x2 + coeffs[8] * x + coeffs[13]) % p;
            let a0 =
                (coeffs[0] * x4 + coeffs[2] * x3 + coeffs[5] * x2 + coeffs[9] * x + coeffs[14]) % p;
            for y in 0..p {
                let v = ((((a4 * y + a3) % p * y + a2) % p * y + a1) % p * y + a0) % p;
                if v == 0 {
                    if q.grad_is_zero_raw([x, y, 1]) {
                        return Err("singular point on Z=1 chart".into());
                    }
                    pts_found += 1;
                }
            }
        }
        // Line at infinity Z = 0:
        for x in 0..p {
            let pt = [x, 1, 0];
            if q.eval_raw(pt) == 0 {
                if q.grad_is_zero_raw(pt) {
                    return Err("singular point on Z=0 line".into());
                }
                pts_found += 1;
            }
        }
        if q.eval_raw([1, 0, 0]) == 0 {
            if q.grad_is_zero_raw([1, 0, 0]) {
                return Err("singular point at [1:0:0]".into());
            }
            pts_found += 1;
        }
        // Basic Hasse-Weil sanity for smooth genus-3 curve: |N_1 - (p + 1)| <= 6 sqrt(p)
        let bound = (6.0 * (p as f64).sqrt()).ceil() as i64 + 1;
        let diff = (pts_found as i64 - (p as i64 + 1)).abs();
        if diff > bound {
            return Err("point count outside genus-3 Hasse-Weil bound (reducible/singular)".into());
        }
        Ok(q)
    }

    pub fn generate_general(p: u64, seed: u64) -> Result<Self, String> {
        let mut rng = Rng64::new(seed ^ (p << 19) ^ 0x4444_3333);
        for _ in 0..128 {
            let mut c = [0u64; 15];
            for ci in &mut c {
                *ci = 1 + rng.gen_range_u64(p - 1);
            }
            if let Ok(q) = Self::new_general_smooth(p, c) {
                return Ok(q);
            }
        }
        Err(format!("failed to sample smooth plane quartic at p={p}"))
    }

    #[inline]
    pub fn eval_raw(&self, pt: ProjPt) -> u64 {
        let p = self.p;
        let (x, y, z) = (pt[0], pt[1], pt[2]);
        let x2 = (x * x) % p;
        let x3 = (x2 * x) % p;
        let x4 = (x2 * x2) % p;
        let y2 = (y * y) % p;
        let y3 = (y2 * y) % p;
        let y4 = (y2 * y2) % p;
        let z2 = (z * z) % p;
        let z3 = (z2 * z) % p;
        let z4 = (z2 * z2) % p;
        let xp = [1, x, x2, x3, x4];
        let yp = [1, y, y2, y3, y4];
        let zp = [1, z, z2, z3, z4];
        let mut acc = 0u128;
        for (idx, &(i, j, k)) in QUARTIC_MONS.iter().enumerate() {
            let m = ((xp[i as usize] * yp[j as usize]) % p * zp[k as usize]) % p;
            acc += (self.coeffs[idx] as u128) * (m as u128);
        }
        (acc % (p as u128)) as u64
    }

    /// Counted evaluation `Q(pt) mod p` (using pre-powers of `x, y, z`: `3 fsqr + 21 fmul` max).
    #[inline]
    pub fn eval_counted(&self, pt: ProjPt, ops: &mut OpCount) -> u64 {
        let fp = Fp::new(self.p);
        let (x, y, z) = (pt[0], pt[1], pt[2]);
        let x2 = fp.sqr(x, ops);
        let x3 = fp.mul(x2, x, ops);
        let x4 = fp.sqr(x2, ops);
        let y2 = fp.sqr(y, ops);
        let y3 = fp.mul(y2, y, ops);
        let y4 = fp.sqr(y2, ops);
        let z2 = fp.sqr(z, ops);
        let z3 = fp.mul(z2, z, ops);
        let z4 = fp.sqr(z2, ops);

        let xp = [1, x, x2, x3, x4];
        let yp = [1, y, y2, y3, y4];
        let zp = [1, z, z2, z3, z4];
        let mut acc = 0u64;
        for (idx, &(i, j, k)) in QUARTIC_MONS.iter().enumerate() {
            let c = self.coeffs[idx];
            if c == 0 {
                continue;
            }
            let mut term = c;
            if i > 0 {
                term = fp.mul(term, xp[i as usize], ops);
            }
            if j > 0 {
                term = fp.mul(term, yp[j as usize], ops);
            }
            if k > 0 {
                term = fp.mul(term, zp[k as usize], ops);
            }
            acc = fp.add(acc, term, ops);
        }
        acc
    }

    /// Exact projective point count `|Q_4(F_p)|` over `P^2(F_p)`.
    pub fn count_projective_points_fp(&self) -> u64 {
        let p = self.p;
        let mut count = 0u64;
        // Affine chart Z = 1:
        for x in 0..p {
            for y in 0..p {
                if self.eval_raw([x, y, 1]) == 0 {
                    count += 1;
                }
            }
        }
        // Line at infinity Z = 0, Y = 1:
        for x in 0..p {
            if self.eval_raw([x, 1, 0]) == 0 {
                count += 1;
            }
        }
        // Point [1 : 0 : 0]:
        if self.eval_raw([1, 0, 0]) == 0 {
            count += 1;
        }
        count
    }

    /// Counted projective gradient `[dQ/dX, dQ/dY, dQ/dZ]` at `pt`.
    pub fn gradient(&self, pt: ProjPt, ops: &mut OpCount) -> [u64; 3] {
        let fp = Fp::new(self.p);
        let (x, y, z) = (pt[0], pt[1], pt[2]);
        let x2 = fp.sqr(x, ops);
        let x3 = fp.mul(x2, x, ops);
        let x4 = fp.sqr(x2, ops);
        let y2 = fp.sqr(y, ops);
        let y3 = fp.mul(y2, y, ops);
        let y4 = fp.sqr(y2, ops);
        let z2 = fp.sqr(z, ops);
        let z3 = fp.mul(z2, z, ops);
        let z4 = fp.sqr(z2, ops);
        let xp = [1, x, x2, x3, x4];
        let yp = [1, y, y2, y3, y4];
        let zp = [1, z, z2, z3, z4];
        let (mut gx, mut gy, mut gz) = (0u64, 0u64, 0u64);
        for (idx, &(i, j, k)) in QUARTIC_MONS.iter().enumerate() {
            let c = self.coeffs[idx];
            if c == 0 {
                continue;
            }
            if i > 0 {
                let ci = fp.mul(c, i as u64, ops);
                let m = fp.mul(
                    fp.mul(xp[(i - 1) as usize], yp[j as usize], ops),
                    zp[k as usize],
                    ops,
                );
                gx = fp.add(gx, fp.mul(ci, m, ops), ops);
            }
            if j > 0 {
                let cj = fp.mul(c, j as u64, ops);
                let m = fp.mul(
                    fp.mul(xp[i as usize], yp[(j - 1) as usize], ops),
                    zp[k as usize],
                    ops,
                );
                gy = fp.add(gy, fp.mul(cj, m, ops), ops);
            }
            if k > 0 {
                let ck = fp.mul(c, k as u64, ops);
                let m = fp.mul(
                    fp.mul(xp[i as usize], yp[j as usize], ops),
                    zp[(k - 1) as usize],
                    ops,
                );
                gz = fp.add(gz, fp.mul(ck, m, ops), ops);
            }
        }
        [gx, gy, gz]
    }

    /// Intersect the secant line through two distinct points `pa, pb in Q_4(F_p)` with `Q_4`.
    /// Returns `Some((r1, r2))` when the quadratic residual splits into two distinct rational points.
    pub fn intersect_line_2pts(
        &self,
        pa: ProjPt,
        pb: ProjPt,
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> Option<(ProjPt, ProjPt)> {
        let fp = Fp::new(self.p);
        let inv2 = self.p.div_ceil(2);
        let inv3 = inv_mod_u64_raw(3 % self.p, self.p);
        let delta = [
            fp.sub(pb[0], pa[0], ops),
            fp.sub(pb[1], pa[1], ops),
            fp.sub(pb[2], pa[2], ops),
        ];
        let alpha = self.eval_counted(delta, ops);
        if alpha == 0 {
            return None;
        }
        let p_neg1 = [
            fp.sub(pa[0], delta[0], ops),
            fp.sub(pa[1], delta[1], ops),
            fp.sub(pa[2], delta[2], ops),
        ];
        let p_2 = [
            fp.add(pa[0], fp.dbl(delta[0], ops), ops),
            fp.add(pa[1], fp.dbl(delta[1], ops), ops),
            fp.add(pa[2], fp.dbl(delta[2], ops), ops),
        ];
        let g_neg1 = self.eval_counted(p_neg1, ops);
        let g_2 = self.eval_counted(p_2, ops);
        let s1 = fp.mul(g_neg1, inv2, ops);
        let s2 = fp.mul(g_2, inv2, ops);
        let beta = fp.sub(fp.mul(fp.sub(s2, s1, ops), inv3, ops), alpha, ops);
        let gamma = fp.add(fp.sub(s1, alpha, ops), beta, ops);
        let disc = fp.sub(
            fp.sqr(beta, ops),
            fp.dbl(fp.dbl(fp.mul(alpha, gamma, ops), ops), ops),
            ops,
        );
        if disc == 0 || crate::field::jacobi_symbol_u64(disc, self.p) != 1 {
            return None;
        }
        let sd = qt.sqrt_opt(disc, ops)?;
        let inv_2a = fp.inv(fp.dbl(alpha, ops), ops);
        let neg_b = fp.neg(beta, ops);
        let t1 = fp.mul(fp.add(neg_b, sd, ops), inv_2a, ops);
        let t2 = fp.mul(fp.sub(neg_b, sd, ops), inv_2a, ops);
        if t1 == 0 || t1 == 1 || t2 == 0 || t2 == 1 || t1 == t2 {
            return None;
        }
        let r1 = self.normalize(
            [
                fp.add(pa[0], fp.mul(t1, delta[0], ops), ops),
                fp.add(pa[1], fp.mul(t1, delta[1], ops), ops),
                fp.add(pa[2], fp.mul(t1, delta[2], ops), ops),
            ],
            ops,
        )?;
        let r2 = self.normalize(
            [
                fp.add(pa[0], fp.mul(t2, delta[0], ops), ops),
                fp.add(pa[1], fp.mul(t2, delta[1], ops), ops),
                fp.add(pa[2], fp.mul(t2, delta[2], ops), ops),
            ],
            ops,
        )?;
        Some((r1, r2))
    }

    fn grad_is_zero_raw(&self, pt: ProjPt) -> bool {
        let p = self.p;
        let (x, y, z) = (pt[0], pt[1], pt[2]);
        let xp = [
            1,
            x,
            (x * x) % p,
            ((x * x) % p * x) % p,
            ((x * x) % p * ((x * x) % p)) % p,
        ];
        let yp = [
            1,
            y,
            (y * y) % p,
            ((y * y) % p * y) % p,
            ((y * y) % p * ((y * y) % p)) % p,
        ];
        let zp = [
            1,
            z,
            (z * z) % p,
            ((z * z) % p * z) % p,
            ((z * z) % p * ((z * z) % p)) % p,
        ];
        let (mut gx, mut gy, mut gz) = (0u128, 0u128, 0u128);
        for (idx, &(i, j, k)) in QUARTIC_MONS.iter().enumerate() {
            let c = self.coeffs[idx] as u128;
            if i > 0 {
                let m = ((xp[(i - 1) as usize] * yp[j as usize]) % p * zp[k as usize]) % p;
                gx += c * (i as u128) * (m as u128);
            }
            if j > 0 {
                let m = ((xp[i as usize] * yp[(j - 1) as usize]) % p * zp[k as usize]) % p;
                gy += c * (j as u128) * (m as u128);
            }
            if k > 0 {
                let m = ((xp[i as usize] * yp[j as usize]) % p * zp[(k - 1) as usize]) % p;
                gz += c * (k as u128) * (m as u128);
            }
        }
        let p128 = p as u128;
        (gx % p128) == 0 && (gy % p128) == 0 && (gz % p128) == 0
    }

    /// Normalize projective point so first nonzero coordinate is 1 (counted).
    #[inline]
    pub fn normalize(&self, pt: ProjPt, ops: &mut OpCount) -> Option<ProjPt> {
        let fp = Fp::new(self.p);
        if pt[0] != 0 {
            if pt[0] == 1 {
                Some(pt)
            } else {
                let inv = fp.inv(pt[0], ops);
                Some([1, fp.mul(pt[1], inv, ops), fp.mul(pt[2], inv, ops)])
            }
        } else if pt[1] != 0 {
            if pt[1] == 1 {
                Some(pt)
            } else {
                let inv = fp.inv(pt[1], ops);
                Some([0, 1, fp.mul(pt[2], inv, ops)])
            }
        } else if pt[2] != 0 {
            Some([0, 0, 1])
        } else {
            None
        }
    }

    /// Check collinearity `det(a, b, c) == 0 mod p` (exact algebraic verification for line sections).
    pub fn are_collinear_raw(&self, a: ProjPt, b: ProjPt, c: ProjPt) -> bool {
        let p = self.p as i128;
        let det = (a[0] as i128)
            * ((b[1] as i128) * (c[2] as i128) - (b[2] as i128) * (c[1] as i128))
            - (a[1] as i128) * ((b[0] as i128) * (c[2] as i128) - (b[2] as i128) * (c[0] as i128))
            + (a[2] as i128) * ((b[0] as i128) * (c[1] as i128) - (b[1] as i128) * (c[0] as i128));
        det.rem_euclid(p) == 0
    }

    /// Discover `target_count` rational points on `Q(F_p)` by solving univariate quartic slices
    /// `Q(x, y, 1) = 0` via `gcd(y^p - y, f(y))` + Cantor-Zassenhaus (`O(|FB| log p)` ops!).
    pub fn find_factor_base_points(&self, target_count: usize, ops: &mut OpCount) -> Vec<ProjPt> {
        let p = self.p;
        let fp = Fp::new(p);
        let mut rng = Rng64::new(p ^ 0xFACE_B004);
        let mut pts = Vec::with_capacity(target_count);
        let c = &self.coeffs;
        let a4 = c[10];
        for x in 0..p {
            let x2 = fp.sqr(x, ops);
            let x3 = fp.mul(x2, x, ops);
            let x4 = fp.sqr(x2, ops);
            let a3 = fp.add(fp.mul(c[6], x, ops), c[11], ops);
            let a2 = fp.add(
                fp.add(fp.mul(c[3], x2, ops), fp.mul(c[7], x, ops), ops),
                c[12],
                ops,
            );
            let a1 = fp.add(
                fp.add(
                    fp.add(fp.mul(c[1], x3, ops), fp.mul(c[4], x2, ops), ops),
                    fp.mul(c[8], x, ops),
                    ops,
                ),
                c[13],
                ops,
            );
            let a0 = fp.add(
                fp.add(
                    fp.add(
                        fp.add(fp.mul(c[0], x4, ops), fp.mul(c[2], x3, ops), ops),
                        fp.mul(c[5], x2, ops),
                        ops,
                    ),
                    fp.mul(c[9], x, ops),
                    ops,
                ),
                c[14],
                ops,
            );
            let mut f = vec![a0, a1, a2, a3, a4];
            vpoly_trim(&mut f);
            if f.len() <= 1 {
                continue;
            }
            // Make monic:
            let lead = *f.last().unwrap();
            if lead != 1 {
                let li = fp.inv(lead, ops);
                for ci in &mut f {
                    *ci = fp.mul(*ci, li, ops);
                }
            }
            let roots = find_fp_roots_poly(fp, &f, &mut rng, ops);
            for y in roots {
                if let Some(npt) = self.normalize([x, y, 1], ops) {
                    pts.push(npt);
                    if pts.len() >= target_count {
                        return pts;
                    }
                }
            }
        }
        pts
    }
}

fn poly_gcd_monic(fp: Fp, mut a: Vec<u64>, mut b: Vec<u64>, ops: &mut OpCount) -> Vec<u64> {
    vpoly_trim(&mut a);
    vpoly_trim(&mut b);
    while !b.is_empty() {
        let lb = *b.last().unwrap();
        if lb != 1 {
            let li = fp.inv(lb, ops);
            for ci in &mut b {
                *ci = fp.mul(*ci, li, ops);
            }
        }
        let r = vpoly_rem_monic(fp, &a, &b, ops);
        a = b;
        b = r;
    }
    if let Some(&la) = a.last() {
        if la != 1 {
            let li = fp.inv(la, ops);
            for ci in &mut a {
                *ci = fp.mul(*ci, li, ops);
            }
        }
    }
    a
}

fn poly_pow_mod_monic(
    fp: Fp,
    base: &[u64],
    mut exp: u64,
    modulus: &[u64],
    ops: &mut OpCount,
) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = vpoly_rem_monic(fp, base, modulus, ops);
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = vpoly_mul(fp, &res, &b, ops);
            res = vpoly_rem_monic(fp, &prod, modulus, ops);
        }
        exp >>= 1;
        if exp > 0 {
            let sq = vpoly_mul(fp, &b, &b, ops);
            b = vpoly_rem_monic(fp, &sq, modulus, ops);
        }
    }
    res
}

fn poly_div_exact_monic(fp: Fp, num: &[u64], den: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let mut r = num.to_vec();
    let d = den.len() - 1;
    if r.len() < den.len() {
        return Vec::new();
    }
    let mut q = vec![0u64; r.len() - d];
    for i in (0..q.len()).rev() {
        let c = r[i + d];
        q[i] = c;
        if c != 0 {
            for j in 0..=d {
                let prod = fp.mul(c, den[j], ops);
                r[i + j] = fp.sub(r[i + j], prod, ops);
            }
        }
    }
    vpoly_trim(&mut q);
    q
}

fn find_fp_roots_poly(fp: Fp, f_monic: &[u64], rng: &mut Rng64, ops: &mut OpCount) -> Vec<u64> {
    let p = fp.p;
    // g = gcd(y^p - y mod f, f)
    let mut yp = poly_pow_mod_monic(fp, &[0, 1], p, f_monic, ops);
    if yp.len() < 2 {
        yp.resize(2, 0);
    }
    yp[1] = fp.sub(yp[1], 1, ops);
    vpoly_trim(&mut yp);
    let g = poly_gcd_monic(fp, f_monic.to_vec(), yp, ops);
    let mut out = Vec::new();
    let mut stack = Vec::new();
    if g.len() >= 2 {
        stack.push(g);
    }
    let half = (p - 1) / 2;
    while let Some(cur) = stack.pop() {
        let deg = cur.len() - 1;
        if deg == 1 {
            out.push(fp.neg(cur[0], ops));
            continue;
        }
        // Equal-degree split via gcd((y + a)^{(p-1)/2} - 1, cur):
        for _ in 0..32 {
            let a = rng.gen_range_u64(p);
            let mut h = poly_pow_mod_monic(fp, &[a, 1], half, &cur, ops);
            if h.is_empty() {
                h.push(0);
            }
            h[0] = fp.sub(h[0], 1, ops);
            vpoly_trim(&mut h);
            let d = poly_gcd_monic(fp, cur.clone(), h, ops);
            if d.len() >= 2 && d.len() < cur.len() {
                let q = poly_div_exact_monic(fp, &cur, &d, ops);
                stack.push(d);
                stack.push(q);
                break;
            }
        }
    }
    out
}

/// Telemetry receipt from Lead R2-L3b Diem plane-quartic `2LP` line-section index calculus.
#[derive(Clone, Debug, Default)]
pub struct DiemQuarticReceipt {
    pub p: u64,
    pub fb_size: usize,
    pub lines_tested: u64,
    pub lines_split: u64,
    pub relations_collected: usize,
    pub all_sections_verified_collinear: bool,
    pub la_solved: bool,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub total_ops: OpCount,
    pub la_stats: LaStats,
}

impl DiemQuarticReceipt {
    pub fn total_fpm(&self) -> u64 {
        self.total_ops.fpm()
    }
}

/// Check collinearity and curve membership of the harvested quartic line sections.
/// Measure the selected linear-algebra variant on their sparsity pattern with
/// right-hand sides generated from a planted assignment modulo `r_la`.
pub fn run_diem_plane_quartic_2lp(
    quartic: &PlaneQuartic,
    c_diem: f64,
    la_variant: LaVariant,
    r_la: u128,
    seed: u64,
) -> DiemQuarticReceipt {
    let p = quartic.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let mut setup_tmp = OpCount::ZERO;
    let inv3 = fp.inv(3, &mut setup_tmp);
    let mut rng = Rng64::new(seed ^ (p << 13) ^ 0xD1E4_0004);

    let mut rec = DiemQuarticReceipt {
        p,
        all_sections_verified_collinear: true,
        setup_ops: setup_tmp,
        ..Default::default()
    };

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let target_fb = ((c_diem * (p as f64).sqrt()).ceil() as usize).clamp(10, (p as usize) / 2);
    let fb_pts = quartic.find_factor_base_points(target_fb, &mut rec.setup_ops);
    let fb_n = fb_pts.len();
    rec.fb_size = fb_n;
    // Column `fb_n` represents the shared canonical hyperplane class `K_Q`:
    let k_col = fb_n as u32;
    let total_fb_cols = fb_n + 1;

    let mut fb_map: HashMap<ProjPt, u32> = HashMap::with_capacity(fb_n * 2);
    for (idx, &pt) in fb_pts.iter().enumerate() {
        fb_map.insert(pt, idx as u32);
    }

    let mut lp_map: HashMap<ProjPt, u32> = HashMap::new();
    let mut parent: Vec<u32> = vec![0];
    let mut edges_c: Vec<u32> = vec![0];
    let mut verts_c: Vec<u32> = vec![1];
    let mut zero_lp = 0usize;

    let find = |parent: &mut [u32], mut x: u32| -> u32 {
        while parent[x as usize] != x {
            let gp = parent[parent[x as usize] as usize];
            parent[x as usize] = gp;
            x = gp;
        }
        x
    };

    let mut rels: Vec<RawRel> = Vec::new();
    let target_cycles = total_fb_cols + 32 + total_fb_cols / 2;

    // Collect secant-line quadratic splits in batches of 32 for Montgomery batch inversion of `2*alpha`:
    struct PendingSplit {
        a_idx: u32,
        b_idx: u32,
        pa: ProjPt,
        delta: ProjPt,
        neg_beta: u64,
        sd: u64,
        two_alpha: u64,
    }

    let mut pending: Vec<PendingSplit> = Vec::with_capacity(32);

    let flush_pending = |pending: &mut Vec<PendingSplit>,
                         rec: &mut DiemQuarticReceipt,
                         rels: &mut Vec<RawRel>,
                         lp_map: &mut HashMap<ProjPt, u32>,
                         parent: &mut Vec<u32>,
                         edges_c: &mut Vec<u32>,
                         verts_c: &mut Vec<u32>,
                         zero_lp: &mut usize| {
        if pending.is_empty() {
            return;
        }
        let dens: Vec<u64> = pending.iter().map(|it| it.two_alpha).collect();
        let mut invs = vec![0u64; dens.len()];
        fp.batch_inv(&dens, &mut invs, &mut rec.rel_ops);

        for (it, &inv_2a) in pending.iter().zip(invs.iter()) {
            let t1 = fp.mul(
                fp.add(it.neg_beta, it.sd, &mut rec.rel_ops),
                inv_2a,
                &mut rec.rel_ops,
            );
            let t2 = fp.mul(
                fp.sub(it.neg_beta, it.sd, &mut rec.rel_ops),
                inv_2a,
                &mut rec.rel_ops,
            );
            if t1 == 0 || t1 == 1 || t2 == 0 || t2 == 1 || t1 == t2 {
                continue;
            }
            let r1_raw = [
                fp.add(
                    it.pa[0],
                    fp.mul(t1, it.delta[0], &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
                fp.add(
                    it.pa[1],
                    fp.mul(t1, it.delta[1], &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
                fp.add(
                    it.pa[2],
                    fp.mul(t1, it.delta[2], &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
            ];
            let r2_raw = [
                fp.add(
                    it.pa[0],
                    fp.mul(t2, it.delta[0], &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
                fp.add(
                    it.pa[1],
                    fp.mul(t2, it.delta[1], &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
                fp.add(
                    it.pa[2],
                    fp.mul(t2, it.delta[2], &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
            ];
            let (Some(r1), Some(r2)) = (
                quartic.normalize(r1_raw, &mut rec.rel_ops),
                quartic.normalize(r2_raw, &mut rec.rel_ops),
            ) else {
                continue;
            };
            let pb = fb_pts[it.b_idx as usize];
            if r1 == it.pa || r1 == pb || r2 == it.pa || r2 == pb || r1 == r2 {
                continue;
            }
            // Algebraic integrity verification (uncounted assert): R1, R2 lie on Q and on line L(Pa, Pb)
            if quartic.eval_raw(r1) != 0
                || quartic.eval_raw(r2) != 0
                || !quartic.are_collinear_raw(it.pa, pb, r1)
                || !quartic.are_collinear_raw(it.pa, pb, r2)
            {
                rec.all_sections_verified_collinear = false;
                continue;
            }
            rec.lines_split += 1;

            // Relation: [Pa] + [Pb] + [R1] + [R2] - [K_Q] == 0
            let mut fb_terms = vec![(it.a_idx, 1i8), (it.b_idx, 1i8), (k_col, -1i8)];
            let mut lp_arr = [(0u32, 0i8); 2];
            let mut nlp = 0u8;
            for rpt in [r1, r2] {
                if let Some(&col) = fb_map.get(&rpt) {
                    fb_terms.push((col, 1i8));
                } else {
                    let vid = if let Some(&v) = lp_map.get(&rpt) {
                        v
                    } else {
                        let v = parent.len() as u32;
                        lp_map.insert(rpt, v);
                        parent.push(v);
                        edges_c.push(0);
                        verts_c.push(1);
                        v
                    };
                    lp_arr[nlp as usize] = (vid, 1i8);
                    nlp += 1;
                }
            }
            let mut rel = RawRel {
                fb: fb_terms,
                lp: lp_arr,
                nlp,
                tcoef: 0,
                rhs: 0,
            };
            rel.canonicalize(Some(r_la));
            if rel.nlp == 0 {
                *zero_lp += 1;
            } else {
                let (u, _, v, _) = rel.lp_endpoints();
                let ru = find(parent, u);
                let rv = find(parent, v);
                if ru == rv {
                    edges_c[ru as usize] += 1;
                } else if rv == 0 {
                    parent[ru as usize] = 0;
                    edges_c[0] += edges_c[ru as usize] + 1;
                    verts_c[0] += verts_c[ru as usize];
                } else {
                    parent[rv as usize] = ru;
                    edges_c[ru as usize] += edges_c[rv as usize] + 1;
                    verts_c[ru as usize] += verts_c[rv as usize];
                }
            }
            rels.push(rel);
        }
        pending.clear();
    };

    // Scan pairs by chord stride `gap = 1..fb_n` so EVERY FB point gets balanced degree before stop:
    'pair_scan: for gap in 1..fb_n {
        for i in 0..(fb_n - gap) {
            let j = i + gap;
            let pa = fb_pts[i];
            let pb = fb_pts[j];
            let delta = [
                fp.sub(pb[0], pa[0], &mut rec.rel_ops),
                fp.sub(pb[1], pa[1], &mut rec.rel_ops),
                fp.sub(pb[2], pa[2], &mut rec.rel_ops),
            ];
            rec.lines_tested += 1;

            // Evaluate Q(Pa + t*delta) at t = infty, t = -1, t = 2 -> exact quadratic cofactor alpha t^2 + beta t + gamma:
            let alpha = quartic.eval_counted(delta, &mut rec.rel_ops);
            if alpha == 0 {
                continue;
            }
            let p_neg1 = [
                fp.sub(pa[0], delta[0], &mut rec.rel_ops),
                fp.sub(pa[1], delta[1], &mut rec.rel_ops),
                fp.sub(pa[2], delta[2], &mut rec.rel_ops),
            ];
            let p_2 = [
                fp.add(pa[0], fp.dbl(delta[0], &mut rec.rel_ops), &mut rec.rel_ops),
                fp.add(pa[1], fp.dbl(delta[1], &mut rec.rel_ops), &mut rec.rel_ops),
                fp.add(pa[2], fp.dbl(delta[2], &mut rec.rel_ops), &mut rec.rel_ops),
            ];
            let g_neg1 = quartic.eval_counted(p_neg1, &mut rec.rel_ops);
            let g_2 = quartic.eval_counted(p_2, &mut rec.rel_ops);

            let s1 = fp.mul(g_neg1, inv2, &mut rec.rel_ops);
            let s2 = fp.mul(g_2, inv2, &mut rec.rel_ops);
            let beta = fp.sub(
                fp.mul(fp.sub(s2, s1, &mut rec.rel_ops), inv3, &mut rec.rel_ops),
                alpha,
                &mut rec.rel_ops,
            );
            let gamma = fp.add(fp.sub(s1, alpha, &mut rec.rel_ops), beta, &mut rec.rel_ops);

            let disc = fp.sub(
                fp.sqr(beta, &mut rec.rel_ops),
                fp.dbl(
                    fp.dbl(fp.mul(alpha, gamma, &mut rec.rel_ops), &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
                &mut rec.rel_ops,
            );
            if disc == 0 || qt.legendre(disc, &mut rec.rel_ops) != 1 {
                continue;
            }
            let sd = qt.sqrt_opt(disc, &mut rec.rel_ops).expect("square disc");
            let neg_beta = fp.neg(beta, &mut rec.rel_ops);
            let two_alpha = fp.dbl(alpha, &mut rec.rel_ops);

            pending.push(PendingSplit {
                a_idx: i as u32,
                b_idx: j as u32,
                pa,
                delta,
                neg_beta,
                sd,
                two_alpha,
            });
            if pending.len() >= 32 {
                flush_pending(
                    &mut pending,
                    &mut rec,
                    &mut rels,
                    &mut lp_map,
                    &mut parent,
                    &mut edges_c,
                    &mut verts_c,
                    &mut zero_lp,
                );
                let c0 = (edges_c[0] as isize) - (verts_c[0] as isize) + 1;
                let cyc = zero_lp + (c0.max(0) as usize);
                if cyc >= target_cycles {
                    break 'pair_scan;
                }
            }
        }
    }
    flush_pending(
        &mut pending,
        &mut rec,
        &mut rels,
        &mut lp_map,
        &mut parent,
        &mut edges_c,
        &mut verts_c,
        &mut zero_lp,
    );
    rec.relations_collected = rels.len();

    // Benchmark full sparse linear-algebra cost (2-core contraction + coordinate Wiedemann mod r_la)
    // on the genuine collected Diem 2LP relation matrix by attaching a synthetic gauge + target row
    // consistent with a random ground-truth assignment on the surviving FB columns:
    let mut truth_x: Vec<u128> = (0..total_fb_cols)
        .map(|_| rng.gen_nonzero_u128(r_la))
        .collect();
    let truth_lp: Vec<u128> = (0..parent.len())
        .map(|i| {
            if i == 0 {
                0
            } else {
                rng.gen_nonzero_u128(r_la)
            }
        })
        .collect();
    let truth_d = rng.gen_nonzero_u128(r_la);
    // Keep only component-0 relations (0LP / 1LP / 2LP anchored to FB) so no isolated
    // bipartite LP island creates a nullspace vector:
    let mut solved_rels: Vec<RawRel> = rels
        .into_iter()
        .filter(|rel| {
            if rel.nlp == 0 {
                true
            } else {
                let (u, _, v, _) = rel.lp_endpoints();
                find(&mut parent, u) == 0 && find(&mut parent, v) == 0
            }
        })
        .collect();
    for rel in &mut solved_rels {
        // Assign exact consistent RHS under `truth` so Wiedemann solves the real Diem sparsity pattern
        let mut lhs = 0u128;
        for &(c, s) in &rel.fb {
            let v = truth_x[c as usize];
            if s > 0 {
                for _ in 0..s {
                    lhs = (lhs + v) % r_la;
                }
            } else {
                for _ in 0..(-s) {
                    lhs = (lhs + r_la - v) % r_la;
                }
            }
        }
        for &(vid, s) in rel.lp.iter().take(rel.nlp as usize) {
            let v = truth_lp[vid as usize];
            lhs = if s > 0 {
                (lhs + v) % r_la
            } else {
                (lhs + r_la - v) % r_la
            };
        }
        rel.rhs = lhs;
    }
    // Pick the 2 highest-degree FB columns for the gauge + target rows (so neither is peeled):
    let mut fb_deg = vec![0usize; fb_n];
    for rel in &solved_rels {
        for &(c, _) in &rel.fb {
            if (c as usize) < fb_n {
                fb_deg[c as usize] += 1;
            }
        }
    }
    let mut order_fb: Vec<usize> = (0..fb_n).collect();
    order_fb.sort_by(|&a, &b| fb_deg[b].cmp(&fb_deg[a]));
    let c_a = order_fb[0] as u32;
    let c_b = order_fb[1.min(fb_n - 1)] as u32;
    truth_x[c_a as usize] %= r_la;
    // Gauge-fixing row breaking `[P_i] -> [P_i] + c, [K_Q] -> [K_Q] + 4c`:
    solved_rels.push(RawRel {
        fb: vec![(c_a, 1)],
        lp: [(0, 0); 2],
        nlp: 0,
        tcoef: 0,
        rhs: truth_x[c_a as usize],
    });
    // Target rows coupling `truth_d` into the FB:
    solved_rels.push(RawRel {
        fb: vec![(c_a, 1)],
        lp: [(0, 0); 2],
        nlp: 0,
        tcoef: 1,
        rhs: (truth_x[c_a as usize] + truth_d) % r_la,
    });
    solved_rels.push(RawRel {
        fb: vec![(c_b, 1), (k_col, -1)],
        lp: [(0, 0); 2],
        nlp: 0,
        tcoef: 2,
        rhs: (truth_x[c_b as usize] + r_la - truth_x[k_col as usize] + 2 * truth_d) % r_la,
    });

    let mut d_opt = None;
    let mut stats = LaStats::default();
    for _ in 0..3 {
        let (cand, st_la) = solve_relation_system(
            la_variant,
            &solved_rels,
            total_fb_cols,
            parent.len(),
            r_la,
            &mut rng,
            &mut rec.la_ops,
        );
        stats = st_la;
        if cand == Some(truth_d) {
            d_opt = cand;
            break;
        }
    }
    rec.la_stats = stats;
    rec.la_solved = d_opt == Some(truth_d);
    rec.total_ops = rec.setup_ops + rec.rel_ops + rec.la_ops;
    rec
}
