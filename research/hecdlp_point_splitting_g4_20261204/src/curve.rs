//! Genus-4 imaginary hyperelliptic curve `C_4: y^2 = f_9(x)` (`deg f_9 = 9`, monic, squarefree)
//! and Mumford Jacobian `Jac(C_4)(F_p)` arithmetic:
//! - Standard Cantor composition + reduction
//! - Lead G4-L3 `W`-lane simultaneous batched-inversion Cantor addition
//! - Cyclic automorphism action `phi_zeta: (x, y) -> (zeta * x, y)` on `y^2 = x^9 + a`.

use crate::field::{Fp, OpCounter, Rng64};
use crate::poly::Poly;

pub const GENUS: usize = 4;

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_4)(F_p)`:
/// `u(x) = u[0] + ... + u[deg-1] x^{deg-1} + x^{deg}` (`0 <= deg <= 4`),
/// `v(x) = v[0] + ... + v[deg-1] x^{deg-1}`, with `u | (f_9 - v^2)`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Div4 {
    pub deg: u8,
    pub u: [u64; GENUS],
    pub v: [u64; GENUS],
}

impl Div4 {
    pub const IDENTITY: Div4 = Div4 {
        deg: 0,
        u: [0; GENUS],
        v: [0; GENUS],
    };

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.deg == 0
    }
}

/// Genus-4 hyperelliptic curve `y^2 = f_9(x)` over `F_p` (`f_9` monic of degree 9, squarefree).
/// Stores ONLY public curve parameters (never any DLP secret).
#[derive(Clone, Debug)]
pub struct Curve4 {
    pub fp: Fp,
    pub f: Poly,
    /// `Some(a)` when `f(x) == x^9 + a` and `p == 1 mod 18`.
    pub cyclic_a: Option<u64>,
}

impl Curve4 {
    /// Construct a general monic squarefree genus-4 hyperelliptic curve `y^2 = f_9(x)`
    /// (`coeffs` has length 10, `coeffs[9] == 1`).
    pub fn new(p: u64, coeffs: &[u64; 10]) -> Result<Self, String> {
        let fp = Fp::new(p);
        if coeffs[9] != 1 {
            return Err("f_9 must be monic (coeffs[9] == 1)".into());
        }
        if coeffs.iter().any(|&c| c >= p) {
            return Err("coefficient >= p".into());
        }
        let f = Poly::from_slice(coeffs);
        let mut init_ops = OpCounter::default();
        let df = f.deriv(&fp, &mut init_ops);
        if df.is_zero() || f.gcd_monic(&df, &fp, &mut init_ops).deg() != 0 {
            return Err("f_9 is not squarefree".into());
        }
        let is_x9_plus_a = coeffs[1..9].iter().all(|&c| c == 0) && coeffs[0] != 0;
        let cyclic_a = if is_x9_plus_a && p % 18 == 1 {
            Some(coeffs[0])
        } else {
            None
        };
        Ok(Self { fp, f, cyclic_a })
    }

    /// Construct the cyclic genus-4 curve `y^2 = x^9 + a` over `p == 1 mod 18` (`0 < a < p`).
    pub fn new_cyclic_x9(p: u64, a: u64) -> Result<Self, String> {
        if p % 18 != 1 {
            return Err(format!(
                "cyclic x^9 + a requires p == 1 mod 18, got p = {p}"
            ));
        }
        if a == 0 || a >= p {
            return Err(format!("invalid constant a = {a} for p = {p}"));
        }
        let mut coeffs = [0u64; 10];
        coeffs[0] = a;
        coeffs[9] = 1;
        Self::new(p, &coeffs)
    }

    #[inline]
    pub fn p(&self) -> u64 {
        self.fp.p
    }

    pub fn unpack(&self, d: &Div4) -> (Poly, Poly) {
        let deg = d.deg as usize;
        let mut u = Poly::ZERO;
        let mut v = Poly::ZERO;
        for i in 0..deg {
            u.c[i] = d.u[i];
            v.c[i] = d.v[i];
        }
        u.c[deg] = 1;
        u.n = deg + 1;
        v.n = deg;
        v.trim();
        (u, v)
    }

    pub fn pack(&self, u: &Poly, v: &Poly) -> Div4 {
        debug_assert!(u.lead() == 1 && u.deg() <= GENUS);
        debug_assert!(v.is_zero() || v.deg() < u.deg());
        let deg = u.deg();
        let mut d = Div4 {
            deg: deg as u8,
            u: [0; GENUS],
            v: [0; GENUS],
        };
        d.u[..deg].copy_from_slice(&u.c[..deg]);
        let vn = v.n.min(deg);
        d.v[..vn].copy_from_slice(&v.c[..vn]);
        d
    }

    /// Check whether `d` is a valid reduced Mumford divisor on `Jac(C_4)(F_p)`.
    pub fn is_valid_divisor(&self, d: &Div4, ops: &mut OpCounter) -> bool {
        let deg = d.deg as usize;
        if deg > GENUS {
            return false;
        }
        let p = self.fp.p;
        if d.u.iter().chain(d.v.iter()).any(|&c| c >= p) {
            return false;
        }
        if d.u[deg..].iter().chain(d.v[deg..].iter()).any(|&c| c != 0) {
            return false;
        }
        if deg == 0 {
            return true;
        }
        let (u, v) = self.unpack(d);
        let v2 = v.sqr(&self.fp, ops);
        let diff = self.f.sub(&v2, &self.fp, ops);
        diff.rem(&u, &self.fp, ops).is_zero()
    }

    /// Degree-1 prime divisor `[(x, y) - inf]`.
    pub fn point_divisor(&self, x: u64, y: u64, ops: &mut OpCounter) -> Option<Div4> {
        let p = self.fp.p;
        if x >= p || y >= p {
            return None;
        }
        let rhs = self.f.eval(x, &self.fp, ops);
        let lhs = self.fp.sqr(y, ops);
        if lhs != rhs {
            return None;
        }
        let mut d = Div4::IDENTITY;
        d.deg = 1;
        d.u[0] = self.fp.neg(x, ops);
        d.v[0] = y;
        Some(d)
    }

    /// Negate a reduced divisor `[u, v] -> [u, -v]`.
    #[inline]
    pub fn neg(&self, d: &Div4, ops: &mut OpCounter) -> Div4 {
        let mut out = *d;
        for i in 0..(d.deg as usize) {
            out.v[i] = self.fp.neg(d.v[i], ops);
        }
        out
    }

    /// Apply curve automorphism `phi_zeta: (x, y) -> (zeta * x, y)` on `y^2 = x^9 + a`:
    /// `u'(x) = zeta^d u(zeta^{-1} x)`, `v'(x) = v(zeta^{-1} x)`.
    pub fn apply_zeta(&self, d: &Div4, zeta: u64, zeta_inv: u64, ops: &mut OpCounter) -> Div4 {
        let deg = d.deg as usize;
        if deg == 0 {
            return Div4::IDENTITY;
        }
        let fp = &self.fp;
        let mut out = *d;
        // u'_j = u_j * zeta^{deg - j}
        let mut z_pow = zeta; // zeta^1
        for j in (0..deg).rev() {
            out.u[j] = fp.mul(d.u[j], z_pow, ops);
            if j > 0 {
                z_pow = fp.mul(z_pow, zeta, ops);
            }
        }
        // v'_j = v_j * zeta_inv^j
        let mut zi_pow = 1u64;
        for j in 0..deg {
            if j > 0 {
                zi_pow = fp.mul(zi_pow, zeta_inv, ops);
                out.v[j] = fp.mul(d.v[j], zi_pow, ops);
            } else {
                out.v[0] = d.v[0];
            }
        }
        out
    }

    /// Cantor composition + reduction on `Jac(C_4)(F_p)`.
    pub fn add(&self, a: &Div4, b: &Div4, ops: &mut OpCounter) -> Div4 {
        if a.is_identity() {
            return *b;
        }
        if b.is_identity() {
            return *a;
        }
        if a == b {
            return self.double(a, ops);
        }
        let fp = &self.fp;
        let (u1, v1) = self.unpack(a);
        let (u2, v2) = self.unpack(b);
        let (d1, e1, e2) = u1.xgcd(&u2, fp, ops);
        let (u, v) = if d1.deg() == 0 {
            let u = u1.mul(&u2, fp, ops);
            let dv = v2.sub(&v1, fp, ops);
            let h = e1.mul(&dv, fp, ops).rem(&u2, fp, ops);
            let t = u1.mul(&h, fp, ops);
            (u, v1.add(&t, fp, ops))
        } else {
            let vsum = v1.add(&v2, fp, ops);
            let (d, c1, c2) = d1.xgcd(&vsum, fp, ops);
            let s1 = c1.mul(&e1, fp, ops);
            let s2 = c1.mul(&e2, fp, ops);
            let d_sq = d.sqr(fp, ops);
            let u = u1.mul(&u2, fp, ops).div_exact(&d_sq, fp, ops);
            let t1 = s1.mul(&u1, fp, ops).mul(&v2, fp, ops);
            let t2 = s2.mul(&u2, fp, ops).mul(&v1, fp, ops);
            let v1v2_f = v1.mul(&v2, fp, ops).add(&self.f, fp, ops);
            let t3 = c2.mul(&v1v2_f, fp, ops);
            let num = t1.add(&t2, fp, ops).add(&t3, fp, ops);
            let vq = num.div_exact(&d, fp, ops);
            (u, vq.rem(&u, fp, ops))
        };
        self.reduce(u, v, ops)
    }

    /// Specialized Cantor doubling `[2]a`.
    pub fn double(&self, a: &Div4, ops: &mut OpCounter) -> Div4 {
        if a.is_identity() {
            return Div4::IDENTITY;
        }
        let fp = &self.fp;
        let (u1, v1) = self.unpack(a);
        let two_v1 = v1.add(&v1, fp, ops);
        let (d, h1, h3) = u1.xgcd(&two_v1, fp, ops);
        let (u, v) = if d.deg() == 0 {
            let u = u1.sqr(fp, ops);
            let v1_sq = v1.sqr(fp, ops);
            let f_minus_v2 = self.f.sub(&v1_sq, fp, ops);
            let q = f_minus_v2.div_exact(&u1, fp, ops);
            let k = h3.mul(&q, fp, ops).rem(&u1, fp, ops);
            let v = v1.add(&u1.mul(&k, fp, ops), fp, ops);
            (u, v)
        } else {
            let u1_div_d = u1.div_exact(&d, fp, ops);
            let u = u1_div_d.sqr(fp, ops);
            let s1 = h1.mul(&u1, fp, ops).mul(&v1, fp, ops);
            let v1_sq_f = v1.sqr(fp, ops).add(&self.f, fp, ops);
            let num = s1.add(&h3.mul(&v1_sq_f, fp, ops), fp, ops);
            let vq = num.div_exact(&d, fp, ops);
            (u, vq.rem(&u, fp, ops))
        };
        self.reduce(u, v, ops)
    }

    fn reduce(&self, mut u: Poly, mut v: Poly, ops: &mut OpCounter) -> Div4 {
        let fp = &self.fp;
        while u.deg() > GENUS {
            let v2 = v.sqr(fp, ops);
            let num = self.f.sub(&v2, fp, ops);
            let q = num.div_exact(&u, fp, ops);
            let un = q.make_monic(fp, ops);
            v = v.neg(fp, ops).rem(&un, fp, ops);
            u = un;
        }
        let u = u.make_monic(fp, ops);
        self.pack(&u, &v)
    }

    /// Lead G4-L3: `W`-lane simultaneous batched-inversion Cantor addition `lanes[i] + steps[i]`.
    /// Shares `1 finv` across all generic degree-(4+4) coprime lanes at each of the 6 inversions
    /// (4 Euclidean Bezout steps + 2 Cantor reductions), cutting `finv` by up to `W`x while
    /// producing **bitwise identical** outputs to `self.add(&lanes[i], &steps[i], ops)`!
    pub fn add_batch_lanes(
        &self,
        lanes: &[Div4],
        steps: &[Div4],
        out: &mut [Div4],
        ops: &mut OpCounter,
    ) {
        let w = lanes.len();
        assert_eq!(steps.len(), w);
        assert_eq!(out.len(), w);
        if w == 0 {
            return;
        }
        let fp = &self.fp;

        // Track generic lanes (`deg u1 == 4 && deg u2 == 4 && u1 != u2`).
        let mut active = vec![true; w];
        let mut u1s = vec![Poly::ZERO; w];
        let mut v1s = vec![Poly::ZERO; w];
        let mut u2s = vec![Poly::ZERO; w];
        let mut v2s = vec![Poly::ZERO; w];
        let mut r2s = vec![Poly::ZERO; w];

        for i in 0..w {
            if lanes[i].deg != 4 || steps[i].deg != 4 || lanes[i].u == steps[i].u {
                active[i] = false;
                continue;
            }
            let (u1, v1) = self.unpack(&lanes[i]);
            let (u2, v2) = self.unpack(&steps[i]);
            // Step 0: r2 = u1 - u2 (both monic deg 4 => deg r2 <= 3, zero inversions!)
            let r2 = u1.sub(&u2, fp, ops);
            if r2.n != 4 {
                active[i] = false;
                continue;
            }
            u1s[i] = u1;
            v1s[i] = v1;
            u2s[i] = u2;
            v2s[i] = v2;
            r2s[i] = r2;
        }

        // Helper for batch-inverting non-zero scalars on active lanes.
        let batch_inv_active =
            |active: &[bool], leads: &[u64], invs: &mut [u64], ops: &mut OpCounter| {
                let mut idx = Vec::with_capacity(w);
                let mut vals = Vec::with_capacity(w);
                for i in 0..w {
                    if active[i] {
                        idx.push(i);
                        vals.push(leads[i]);
                    }
                }
                if !vals.is_empty() {
                    let mut tmp = vec![0u64; vals.len()];
                    fp.batch_inv(&vals, &mut tmp, ops);
                    for (k, &lane_idx) in idx.iter().enumerate() {
                        invs[lane_idx] = tmp[k];
                    }
                }
            };

        // Stage 1: normalize r2 (deg 3) -> tilde_r2, and divide u2 by tilde_r2 -> q2, r3 (deg <= 2)
        // Maintain Bezout coefficients for u1: s_u1 = 1, s_u2 = 0, s_r2 = 1 -> tilde_s2 = inv_l2
        let mut leads = vec![0u64; w];
        let mut invs = vec![0u64; w];
        for i in 0..w {
            if active[i] {
                leads[i] = r2s[i].lead();
            }
        }
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut tr2s = vec![Poly::ZERO; w];
        let mut ts2s = vec![Poly::ZERO; w];
        let mut r3s = vec![Poly::ZERO; w];
        let mut s3s = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let inv_l2 = invs[i];
            let mut tr2 = r2s[i];
            for cj in tr2.c.iter_mut().take(3) {
                *cj = fp.mul(*cj, inv_l2, ops);
            }
            tr2.c[3] = 1;
            let ts2 = Poly::constant(inv_l2); // tilde_r2 = inv_l2 * (u1 - u2) == ts2 * u1 mod u2
            let (q2, r3) = u2s[i].divrem(&tr2, fp, ops);
            if r3.n != 3 {
                active[i] = false;
                continue;
            }
            // u2 = q2 * tr2 + r3 => r3 == -q2 * ts2 * u1 (mod u2)
            let s3 = q2.mul(&ts2, fp, ops).neg(fp, ops);
            tr2s[i] = tr2;
            ts2s[i] = ts2;
            r3s[i] = r3;
            s3s[i] = s3;
        }

        // Stage 2: normalize r3 (deg 2) -> tr3, divide tr2 by tr3 -> q3, r4 (deg <= 1)
        for i in 0..w {
            if active[i] {
                leads[i] = r3s[i].lead();
            }
        }
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut tr3s = vec![Poly::ZERO; w];
        let mut ts3s = vec![Poly::ZERO; w];
        let mut r4s = vec![Poly::ZERO; w];
        let mut s4s = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let inv_l3 = invs[i];
            let mut tr3 = r3s[i];
            for cj in tr3.c.iter_mut().take(2) {
                *cj = fp.mul(*cj, inv_l3, ops);
            }
            tr3.c[2] = 1;
            let ts3 = s3s[i].scale(inv_l3, fp, ops);
            let (q3, r4) = tr2s[i].divrem(&tr3, fp, ops);
            if r4.n != 2 {
                active[i] = false;
                continue;
            }
            let q3_ts3 = q3.mul(&ts3, fp, ops);
            let s4 = ts2s[i].sub(&q3_ts3, fp, ops);
            tr3s[i] = tr3;
            ts3s[i] = ts3;
            r4s[i] = r4;
            s4s[i] = s4;
        }

        // Stage 3: normalize r4 (deg 1) -> tr4 = x + c0, divide tr3 by tr4 -> q4, r5 (constant != 0)
        for i in 0..w {
            if active[i] {
                leads[i] = r4s[i].lead();
            }
        }
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut s5s = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let inv_l4 = invs[i];
            let mut tr4 = r4s[i];
            tr4.c[0] = fp.mul(tr4.c[0], inv_l4, ops);
            tr4.c[1] = 1;
            let ts4 = s4s[i].scale(inv_l4, fp, ops);
            let (q4, r5) = tr3s[i].divrem(&tr4, fp, ops);
            if r5.n != 1 {
                active[i] = false;
                continue;
            }
            leads[i] = r5.c[0];
            let q4_ts4 = q4.mul(&ts4, fp, ops);
            s5s[i] = ts3s[i].sub(&q4_ts4, fp, ops);
        }

        // Stage 4: batch-invert constant gcd remainder r5.c[0] to obtain e1 = u1^{-1} mod u2,
        // compose (U_comp, V_comp), and form first reduction quotient U_red1 = (f - V_comp^2) / U_comp!
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut u_red1 = vec![Poly::ZERO; w];
        let mut v_comp_vec = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let e1 = s5s[i].scale(invs[i], fp, ops);
            let u_comp = u1s[i].mul(&u2s[i], fp, ops); // monic deg 8
            let dv = v2s[i].sub(&v1s[i], fp, ops);
            let h = e1.mul(&dv, fp, ops).rem(&u2s[i], fp, ops);
            let v_comp = v1s[i].add(&u1s[i].mul(&h, fp, ops), fp, ops);
            let v2_sq = v_comp.sqr(fp, ops);
            let num = self.f.sub(&v2_sq, fp, ops);
            let q1 = num.div_exact(&u_comp, fp, ops);
            // Generic case: deg q1 == 6 (q1.n == 7); if smaller, q1 may already be <= 4 or deg 5!
            if q1.is_zero() || q1.deg() <= GENUS {
                // Already reduced! Make monic in fallback/direct path:
                active[i] = false;
                continue;
            }
            leads[i] = q1.lead();
            u_red1[i] = q1;
            v_comp_vec[i] = v_comp;
        }

        // Stage 5: batch-invert lead(u_red1), compute v_red1 = (-v_comp) mod u_red1_monic,
        // and form second reduction quotient u_red2 = (f - v_red1^2) / u_red1_monic!
        let mut done_fast = vec![false; w];
        batch_inv_active(&active, &leads, &mut invs, ops);

        let mut u_red2 = vec![Poly::ZERO; w];
        let mut v_red1_vec = vec![Poly::ZERO; w];
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let mut un1 = u_red1[i];
            let d1 = un1.deg();
            for cj in un1.c.iter_mut().take(d1) {
                *cj = fp.mul(*cj, invs[i], ops);
            }
            un1.c[d1] = 1;
            let vn1 = v_comp_vec[i].neg(fp, ops).rem(&un1, fp, ops);
            if d1 <= GENUS {
                out[i] = self.pack(&un1, &vn1);
                done_fast[i] = true;
                active[i] = false;
                continue;
            }
            let vn1_sq = vn1.sqr(fp, ops);
            let num2 = self.f.sub(&vn1_sq, fp, ops);
            let q2 = num2.div_exact(&un1, fp, ops);
            if q2.is_zero() || q2.deg() > GENUS {
                active[i] = false;
                continue;
            }
            leads[i] = q2.lead();
            u_red2[i] = q2;
            v_red1_vec[i] = vn1;
        }

        // Stage 6: batch-invert lead(u_red2) to finalize reduced degree-<=4 divisor!
        batch_inv_active(&active, &leads, &mut invs, ops);
        for i in 0..w {
            if !active[i] {
                continue;
            }
            let mut un2 = u_red2[i];
            let d2 = un2.deg();
            for cj in un2.c.iter_mut().take(d2) {
                *cj = fp.mul(*cj, invs[i], ops);
            }
            un2.c[d2] = 1;
            let vn2 = v_red1_vec[i].neg(fp, ops).rem(&un2, fp, ops);
            out[i] = self.pack(&un2, &vn2);
            done_fast[i] = true;
        }

        // Clean exact fallback for any rare non-generic lane (prob O(1/p)):
        for i in 0..w {
            if !done_fast[i] {
                out[i] = self.add(&lanes[i], &steps[i], ops);
            }
        }
    }

    /// Left-to-right binary scalar multiplication `[k]d` (`k` in `u128`).
    pub fn scalar_mul(&self, d: &Div4, k: u128, ops: &mut OpCounter) -> Div4 {
        if k == 0 || d.is_identity() {
            return Div4::IDENTITY;
        }
        let mut acc = Div4::IDENTITY;
        let bits = 128 - k.leading_zeros();
        for bit in (0..bits).rev() {
            if !acc.is_identity() {
                acc = self.double(&acc, ops);
            }
            if (k >> bit) & 1 == 1 {
                acc = self.add(&acc, d, ops);
            }
        }
        acc
    }

    /// Independent right-to-left scalar multiplication `[k]d` used for certificate verification `[d_hat]d1 == d2`.
    pub fn scalar_mul_rtl(&self, d: &Div4, mut k: u128, ops: &mut OpCounter) -> Div4 {
        if k == 0 || d.is_identity() {
            return Div4::IDENTITY;
        }
        let mut acc = Div4::IDENTITY;
        let mut base = *d;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(&base, ops);
            }
        }
        acc
    }

    /// Sample a deterministic reduced divisor on `Jac(C_4)(F_p)` by summing `GENUS + 2 = 6`
    /// random affine curve points (triggering Cantor reduction so all `S_4` cycle types occur).
    pub fn random_divisor(&self, sqrt_tab: &[u32], rng: &mut Rng64, ops: &mut OpCounter) -> Div4 {
        let p = self.fp.p;
        let mut acc = Div4::IDENTITY;
        let mut count = 0;
        while count < GENUS + 2 {
            let x = rng.gen_range_u64(p);
            let y2 = self.f.eval(x, &self.fp, ops);
            let sq = sqrt_tab[y2 as usize];
            if sq == u32::MAX {
                continue;
            }
            let s = u64::from(sq);
            let y = if rng.next_u64() & 1 == 1 {
                self.fp.neg(s, ops)
            } else {
                s
            };
            let pt = self
                .point_divisor(x, y, ops)
                .expect("point on curve must be valid");
            acc = self.add(&acc, &pt, ops);
            count += 1;
        }
        acc
    }
}
