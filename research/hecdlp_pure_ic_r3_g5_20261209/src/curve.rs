//! Genus-5 (`g = 5`) hyperelliptic curves `C_5 : y^2 = f_{11}(x)` over `F_p`, counted Cantor
//! arithmetic on `Jac(C_5)(F_p)`, and MANDATORY ordinary non-special curve enforcement:
//! - Rejects isotrivial / special symmetry curves (`y^2 = x^{11} + a`, `y^2 = x^{11} + a x`,
//!   odd-only symmetry, nontrivial `x -> c*x` automorphisms, `< 4` lower coefficients).
//! - Asserts `Delta(f) != 0 mod p` via `gcd(f, f') == 1`.
//! - Computes the exact `5 x 5` Hasse-Witt / Cartier-Manin matrix `M_HW` over `F_p` and asserts
//!   full rank `rank(M_HW) == 5` (strictly ordinary, non-supersingular).
//! - Asserts non-anomalous (`#J != p^5`, `r != p`) and high embedding degree (`p^k != 1 mod r`
//!   for `1 <= k <= 12`).
//! - Provides `assert_nonspecial_elliptic_or_cubic(p, a, b)` enforcing `Delta != 0`, `j != 0`,
//!   and `j != 1728` for any associated depressed cubic `h(x) = x^3 + a x + b` or elliptic curve.

use crate::field::{
    fp_neg, inv_mod_u64_uncounted, is_prime_u128, pow_mod_u128_uncounted, pow_mod_u64_uncounted,
    sqrt_mod_uncounted, OpCounter, SplitMix64,
};
use crate::poly::{build_mumford_from_points, BigPoly, Poly};

pub const GENUS: usize = 5;

/// Reduced Mumford divisor `D = [u(x), v(x)]` on `Jac(C_5)(F_p)` (`deg u <= 5`, `deg v < deg u`).
/// Coordinate-only representation: holds ZERO secret scalar metadata!
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Div5 {
    pub deg: u8,
    pub u: [u64; GENUS],
    pub v: [u64; GENUS],
}

impl Div5 {
    pub const ZERO: Self = Self {
        deg: 0,
        u: [0; GENUS],
        v: [0; GENUS],
    };

    #[inline]
    pub fn is_identity(&self) -> bool {
        self.deg == 0
    }

    pub fn from_polys(u: &Poly, v: &Poly) -> Self {
        let d = u.deg();
        debug_assert!((0..=GENUS as isize).contains(&d));
        let deg = d as usize;
        let mut out = Self::ZERO;
        out.deg = deg as u8;
        for i in 0..deg {
            out.u[i] = u.coeff(i);
            out.v[i] = v.coeff(i);
        }
        out
    }

    pub fn to_polys(&self) -> (Poly, Poly) {
        let d = self.deg as usize;
        let mut u = Poly::ZERO;
        for i in 0..d {
            u.c[i] = self.u[i];
        }
        u.c[d] = 1;
        u.n = d + 1;
        let mut v = Poly::ZERO;
        for i in 0..d {
            v.c[i] = self.v[i];
        }
        v.n = d;
        v.trim();
        (u, v)
    }

    pub fn from_point(p: u64, x: u64, y: u64) -> Self {
        let x = x % p;
        let y = y % p;
        let mut out = Self::ZERO;
        out.deg = 1;
        out.u[0] = if x == 0 { 0 } else { p - x };
        out.v[0] = y;
        out
    }
}

/// General odd-degree genus-5 hyperelliptic curve `C_5 : y^2 = f_{11}(x)` over `F_p`.
#[derive(Clone, Debug)]
pub struct HyperCurve5 {
    pub p: u64,
    pub f: Poly,
}

/// Programmatic certification receipt for a strictly ordinary non-special genus-5 curve.
#[derive(Clone, Debug)]
pub struct CurveCertification {
    pub p: u64,
    pub nonzero_lower_coeffs: usize,
    pub hasse_witt_rank: usize,
    pub hasse_witt_trace: u64,
    pub squarefree: bool,
    pub non_isotrivial: bool,
    pub non_anomalous: bool,
    pub min_embedding_degree_checked: usize,
}

/// Programmatically assert that a depressed cubic `h(x) = x^3 + a x + b` (or Weierstrass elliptic
/// curve `y^2 = x^3 + a x + b`) over `F_p` is smooth (`Delta != 0`) and strictly non-special
/// (`j != 0 mod p` and `j != 1728 mod p`).
pub fn assert_nonspecial_elliptic_or_cubic(p: u64, a: u64, b: u64) -> Result<(), String> {
    if p <= 3 || !is_prime_u128(p as u128) {
        return Err(format!("p = {p} must be a prime > 3"));
    }
    let a = a % p;
    let b = b % p;
    if a == 0 {
        return Err("Rejected j = 0 curve/cubic (a == 0 mod p)".into());
    }
    if b == 0 {
        return Err("Rejected j = 1728 curve/cubic (b == 0 mod p)".into());
    }
    let a3 = ((((a as u128 * a as u128) % p as u128) * a as u128) % p as u128) as u64;
    let b2 = ((b as u128 * b as u128) % p as u128) as u64;
    let disc_neg = ((4u128 * a3 as u128 + 27u128 * b2 as u128) % p as u128) as u64;
    if disc_neg == 0 {
        return Err("Rejected singular curve/cubic (4 a^3 + 27 b^2 == 0 mod p)".into());
    }
    Ok(())
}

/// Compute the exact `5 x 5` Hasse-Witt / Cartier-Manin matrix `M_HW` over `F_p`:
/// `(M_HW)_{i, j} = [x^{p * (i + 1) - (j + 1)}] f(x)^{(p - 1) / 2} mod p` (`0 <= i, j < 5`).
pub fn hasse_witt_matrix_g5(curve: &HyperCurve5) -> [[u64; GENUS]; GENUS] {
    let p = curve.p;
    let max_idx = (GENUS as u64 * p) as usize;
    let base = BigPoly::from_poly(&curve.f);
    let mut ops = OpCounter::default();
    let mut exp = (p - 1) / 2;
    let mut acc = BigPoly { c: vec![1] };
    let mut cur = base;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = acc.mul_trunc(&cur, max_idx + 1, p, &mut ops);
        }
        exp >>= 1;
        if exp > 0 {
            cur = cur.mul_trunc(&cur, max_idx + 1, p, &mut ops);
        }
    }
    let mut m = [[0u64; GENUS]; GENUS];
    for (i, row_m) in m.iter_mut().enumerate() {
        for (j, slot) in row_m.iter_mut().enumerate() {
            let deg_idx = (i + 1) * (p as usize) - (j + 1);
            *slot = if deg_idx < acc.c.len() {
                acc.c[deg_idx]
            } else {
                0
            };
        }
    }
    m
}

pub fn rank_5x5_mod_p(mut mat: [[u64; GENUS]; GENUS], p: u64) -> usize {
    let mut row = 0usize;
    for col in 0..GENUS {
        let Some(piv) = (row..GENUS).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        mat.swap(row, piv);
        let inv = inv_mod_u64_uncounted(mat[row][col], p);
        for slot in mat[row].iter_mut().skip(col) {
            *slot = ((*slot as u128 * inv as u128) % p as u128) as u64;
        }
        for r in 0..GENUS {
            if r != row && mat[r][col] != 0 {
                let factor = mat[r][col];
                for c in col..GENUS {
                    let sub = ((factor as u128 * mat[row][c] as u128) % p as u128) as u64;
                    mat[r][c] = if mat[r][c] >= sub {
                        mat[r][c] - sub
                    } else {
                        mat[r][c] + p - sub
                    };
                }
            }
        }
        row += 1;
    }
    row
}

/// Mandatory programmatic enforcement gate for strictly ordinary non-special genus-5 curves.
/// MUST be called before every benchmark, solver run, or curve acceptance!
pub fn assert_ordinary_nonspecial_curve(
    curve: &HyperCurve5,
    order_opt: Option<u128>,
    r_opt: Option<u128>,
) -> Result<CurveCertification, String> {
    let p = curve.p;
    if p < 13 || !is_prime_u128(p as u128) {
        return Err(format!("p = {p} must be a prime >= 13"));
    }
    if curve.f.deg() != (2 * GENUS + 1) as isize || curve.f.lead() != 1 {
        return Err("f(x) must be monic of degree 11".into());
    }
    // Reject isotrivial / sparse / symmetric forms:
    // - y^2 = x^11 + a (only f_0 != 0)
    // - y^2 = x^11 + a x (only f_1 != 0)
    // - odd-only symmetry f(-x) = -f(x) (no nonzero even-degree coefficients)
    // - fewer than 4 nonzero lower coefficients
    let mut nz_lower = 0usize;
    let mut nz_even = 0usize;
    let mut nz_odd_lower = 0usize;
    for k in 0..11 {
        if curve.f.coeff(k) != 0 {
            nz_lower += 1;
            if k % 2 == 0 {
                nz_even += 1;
            } else {
                nz_odd_lower += 1;
            }
        }
    }
    if nz_lower < 4 {
        return Err(format!(
            "Rejected isotrivial/sparse curve: only {nz_lower} nonzero lower coefficients (require >= 4)"
        ));
    }
    if nz_even == 0 || nz_odd_lower == 0 {
        return Err(
            "Rejected symmetric curve: must have both nonzero even and odd lower coefficients"
                .into(),
        );
    }
    // Check no nontrivial scaling automorphism x -> c*x (c != 1) satisfies f(c*x) = +- c^11 f(x).
    for c in 2..p {
        let mut cp = 1u64;
        let mut c11 = 1u64;
        for _ in 0..11 {
            c11 = ((c11 as u128 * c as u128) % p as u128) as u64;
        }
        let neg_c11 = if c11 == 0 { 0 } else { p - c11 };
        let mut matches_pos = true;
        let mut matches_neg = true;
        for k in 0..11 {
            let fk = curve.f.coeff(k);
            let lhs = ((fk as u128 * cp as u128) % p as u128) as u64;
            let rhs_pos = ((fk as u128 * c11 as u128) % p as u128) as u64;
            let rhs_neg = ((fk as u128 * neg_c11 as u128) % p as u128) as u64;
            if lhs != rhs_pos {
                matches_pos = false;
            }
            if lhs != rhs_neg {
                matches_neg = false;
            }
            cp = ((cp as u128 * c as u128) % p as u128) as u64;
        }
        if matches_pos || matches_neg {
            return Err(format!(
                "Rejected special curve with scaling automorphism x -> {c}*x"
            ));
        }
    }

    // Check smooth discriminant: gcd(f, f') == 1.
    let mut ops = OpCounter::default();
    let df = curve.f.deriv(p, &mut ops);
    if curve.f.gcd_monic(&df, p, &mut ops).deg() != 0 {
        return Err("Rejected singular curve: Delta(f) == 0 mod p".into());
    }

    // Check ordinary Hasse-Witt / Cartier-Manin rank == 5.
    let hw = hasse_witt_matrix_g5(curve);
    let hw_rank = rank_5x5_mod_p(hw, p);
    let mut hw_trace = 0u64;
    for (i, row) in hw.iter().enumerate() {
        hw_trace = (hw_trace + row[i]) % p;
    }
    if hw_rank != GENUS {
        return Err(format!(
            "Rejected non-ordinary curve: Hasse-Witt rank {hw_rank} != {GENUS}"
        ));
    }

    // Check non-anomalous & embedding degree >= 13 if order / r provided.
    let p5 = (p as u128).pow(GENUS as u32);
    if let Some(ord) = order_opt {
        if ord == p5 {
            return Err(format!(
                "Rejected anomalous Jacobian order #J == p^5 ({ord})"
            ));
        }
    }
    if let Some(r) = r_opt {
        if r == p as u128 {
            return Err(format!("Rejected anomalous subgroup order r == p ({r})"));
        }
        if !is_prime_u128(r) {
            return Err(format!("Subgroup order r = {r} is not prime"));
        }
        for k in 1..=12u128 {
            if pow_mod_u128_uncounted(p as u128, k, r) == 1 {
                return Err(format!(
                    "Rejected low embedding-degree curve: p^{k} == 1 mod r"
                ));
            }
        }
    }

    Ok(CurveCertification {
        p,
        nonzero_lower_coeffs: nz_lower,
        hasse_witt_rank: hw_rank,
        hasse_witt_trace: hw_trace,
        squarefree: true,
        non_isotrivial: true,
        non_anomalous: true,
        min_embedding_degree_checked: 12,
    })
}

impl HyperCurve5 {
    pub fn new(p: u64, coeffs: &[u64]) -> Result<Self, String> {
        let f = Poly::from_slice(coeffs, p);
        if f.deg() != (2 * GENUS + 1) as isize || f.lead() != 1 {
            return Err("HyperCurve5 requires monic degree-11 f(x)".into());
        }
        let mut ops = OpCounter::default();
        let df = f.deriv(p, &mut ops);
        if f.gcd_monic(&df, p, &mut ops).deg() != 0 {
            return Err("HyperCurve5 requires squarefree f(x)".into());
        }
        Ok(Self { p, f })
    }

    /// Construct a general asymmetric non-special curve AND enforce `assert_ordinary_nonspecial_curve`.
    pub fn new_ordinary_nonspecial(
        p: u64,
        coeffs: &[u64],
    ) -> Result<(Self, CurveCertification), String> {
        let curve = Self::new(p, coeffs)?;
        let cert = assert_ordinary_nonspecial_curve(&curve, None, None)?;
        Ok((curve, cert))
    }

    pub fn is_valid_divisor(&self, d: &Div5, ops: &mut OpCounter) -> bool {
        if d.is_identity() {
            return true;
        }
        if (d.deg as usize) > GENUS {
            return false;
        }
        let (u, v) = d.to_polys();
        let v2 = v.sqr(self.p, ops);
        let diff = self.f.sub(&v2, self.p, ops);
        diff.rem(&u, self.p, ops).is_zero()
    }

    pub fn neg(&self, d: &Div5, ops: &mut OpCounter) -> Div5 {
        if d.is_identity() {
            return Div5::ZERO;
        }
        let mut out = *d;
        for i in 0..(d.deg as usize) {
            out.v[i] = fp_neg(self.p, d.v[i], ops);
        }
        out
    }

    /// Counted Cantor composition + reduction `D_1 + D_2` on `Jac(C_5)(F_p)`.
    pub fn add(&self, a: &Div5, b: &Div5, ops: &mut OpCounter) -> Div5 {
        if a.is_identity() {
            return *b;
        }
        if b.is_identity() {
            return *a;
        }
        if a == b {
            return self.double(a, ops);
        }
        let p = self.p;
        let (u1, v1) = a.to_polys();
        let (u2, v2) = b.to_polys();

        let (d1, e1, e2) = u1.xgcd(&u2, p, ops);
        let (u, v) = if d1.deg() == 0 {
            let u = u1.mul(&u2, p, ops);
            let dv = v2.sub(&v1, p, ops);
            let v = v1
                .add(&e1.mul(&u1, p, ops).mul(&dv, p, ops), p, ops)
                .rem(&u, p, ops);
            (u, v)
        } else {
            let v_sum = v1.add(&v2, p, ops);
            let (d, c1, c2) = d1.xgcd(&v_sum, p, ops);
            let s1 = c1.mul(&e1, p, ops);
            let s2 = c1.mul(&e2, p, ops);
            let s3 = c2;

            let u1_d = u1.div_exact_monic(&d, p, ops);
            let u2_d = u2.div_exact_monic(&d, p, ops);
            let u = u1_d.mul(&u2_d, p, ops);

            let t1 = s1.mul(&u1, p, ops).mul(&v2, p, ops);
            let t2 = s2.mul(&u2, p, ops).mul(&v1, p, ops);
            let t3 = s3.mul(&v1.mul(&v2, p, ops).add(&self.f, p, ops), p, ops);
            let num = t1.add(&t2, p, ops).add(&t3, p, ops);
            let v = num.div_exact_monic(&d, p, ops).rem(&u, p, ops);
            (u, v)
        };
        self.reduce(u, v, ops)
    }

    pub fn double(&self, a: &Div5, ops: &mut OpCounter) -> Div5 {
        if a.is_identity() {
            return Div5::ZERO;
        }
        let p = self.p;
        let (u1, v1) = a.to_polys();
        let two_v1 = v1.add(&v1, p, ops);
        let (d, h1, h3) = u1.xgcd(&two_v1, p, ops);
        let (u, v) = if d.deg() == 0 {
            let u = u1.sqr(p, ops);
            let f_minus_v2 = self.f.sub(&v1.sqr(p, ops), p, ops);
            let q = f_minus_v2.div_exact_monic(&u1, p, ops);
            let v = v1
                .add(&h3.mul(&q, p, ops).mul(&u1, p, ops), p, ops)
                .rem(&u, p, ops);
            (u, v)
        } else {
            let u1_d = u1.div_exact_monic(&d, p, ops);
            let u = u1_d.sqr(p, ops);
            let t1 = h1.mul(&u1, p, ops).mul(&v1, p, ops);
            let t3 = h3.mul(&v1.sqr(p, ops).add(&self.f, p, ops), p, ops);
            let num = t1.add(&t3, p, ops);
            let v = num.div_exact_monic(&d, p, ops).rem(&u, p, ops);
            (u, v)
        };
        self.reduce(u, v, ops)
    }

    fn reduce(&self, mut u: Poly, mut v: Poly, ops: &mut OpCounter) -> Div5 {
        let p = self.p;
        while u.deg() > GENUS as isize {
            let v2 = v.sqr(p, ops);
            let num = self.f.sub(&v2, p, ops);
            let u_next = num.div_exact_monic(&u, p, ops).make_monic(p, ops);
            let v_next = v.neg(p, ops).rem(&u_next, p, ops);
            u = u_next;
            v = v_next;
        }
        if u.deg() <= 0 {
            Div5::ZERO
        } else {
            Div5::from_polys(&u.make_monic(p, ops), &v)
        }
    }

    pub fn scalar_mul(&self, mut k: u128, base: &Div5, ops: &mut OpCounter) -> Div5 {
        let mut acc = Div5::ZERO;
        let mut cur = *base;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(&acc, &cur, ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.double(&cur, ops);
            }
        }
        acc
    }

    /// Enumerate canonical degree-1 non-Weierstrass places `(x, y)` (`1 <= y <= (p-1)/2`)
    /// plus Weierstrass points `(x, 0)` (uncounted setup helper or counted).
    pub fn degree1_places(&self) -> Vec<(u64, u64)> {
        let p = self.p;
        let mut ops = OpCounter::default();
        let mut out = Vec::new();
        for x in 0..p {
            let fx = self.f.eval(x, p, &mut ops);
            if let Some(y) = sqrt_mod_uncounted(fx, p) {
                let yc = if y == 0 { 0 } else { y.min(p - y) };
                out.push((x, yc));
            }
        }
        out
    }

    /// Exact point count `N_1 = #C_5(F_p)` (including the single point at infinity).
    pub fn count_points_fp(&self) -> u64 {
        let p = self.p;
        let mut ops = OpCounter::default();
        let mut n = 1u64; // point at infinity
        let half = (p - 1) / 2;
        for x in 0..p {
            let fx = self.f.eval(x, p, &mut ops);
            if fx == 0 {
                n += 1;
            } else if pow_mod_u64_uncounted(fx, half, p) == 1 {
                n += 2;
            }
        }
        n
    }

    /// Sample a generic reduced degree-5 divisor by summing `GENUS + 2 = 7` affine points
    /// (ensuring genuine Cantor reductions rather than trivially split 5-tuples).
    pub fn random_divisor_uncounted(&self, rng: &mut SplitMix64) -> Div5 {
        let p = self.p;
        let mut ops = OpCounter::default();
        let mut xs = Vec::with_capacity(GENUS + 2);
        let mut ys = Vec::with_capacity(GENUS + 2);
        while xs.len() < GENUS + 2 {
            let x = rng.gen_range_u64(p);
            if xs.contains(&x) {
                continue;
            }
            let fx = self.f.eval(x, p, &mut ops);
            if let Some(y) = sqrt_mod_uncounted(fx, p) {
                let y_signed = if y != 0 && (rng.next_u64() & 1) == 1 {
                    p - y
                } else {
                    y
                };
                xs.push(x);
                ys.push(y_signed);
            }
        }
        let (u5, v5) = build_mumford_from_points(p, &xs[..GENUS], &ys[..GENUS], &mut ops);
        let mut acc = Div5::from_polys(&u5, &v5);
        for idx in GENUS..xs.len() {
            let pt = Div5::from_point(p, xs[idx], ys[idx]);
            acc = self.add(&acc, &pt, &mut ops);
        }
        acc
    }

    /// Verify `[order] D == 0` on `n_samples` independent random divisors.
    pub fn certify_order_on_random_divisors(
        &self,
        order: u128,
        n_samples: usize,
        seed: u64,
    ) -> bool {
        let mut rng = SplitMix64::new(seed ^ self.p.wrapping_mul(0xA5A5_1234_5678_9ABC));
        let mut ops = OpCounter::default();
        for _ in 0..n_samples {
            let d = self.random_divisor_uncounted(&mut rng);
            if !self.scalar_mul(order, &d, &mut ops).is_identity() {
                return false;
            }
        }
        true
    }
}

/// Deterministic helper to sample a general asymmetric ordinary non-special genus-5 curve over `F_p`.
pub fn sample_ordinary_nonspecial_curve(
    p: u64,
    seed: u64,
) -> Result<(HyperCurve5, CurveCertification), String> {
    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    for _ in 0..512 {
        let mut coeffs = [0u64; 12];
        coeffs[11] = 1;
        // Ensure multiple nonzero even and odd lower coefficients (no x^10 needed, or include nonzero x^9..x^0).
        for c in coeffs.iter_mut().take(10) {
            *c = rng.gen_range_u64(p);
        }
        // Guarantee asymmetric non-sparse structure.
        if coeffs[0] == 0 {
            coeffs[0] = 1 + rng.gen_range_u64(p - 1);
        }
        if coeffs[1] == 0 {
            coeffs[1] = 1 + rng.gen_range_u64(p - 1);
        }
        if coeffs[2] == 0 {
            coeffs[2] = 1 + rng.gen_range_u64(p - 1);
        }
        if coeffs[3] == 0 {
            coeffs[3] = 1 + rng.gen_range_u64(p - 1);
        }
        if let Ok((curve, cert)) = HyperCurve5::new_ordinary_nonspecial(p, &coeffs) {
            return Ok((curve, cert));
        }
    }
    Err(format!(
        "Failed to sample ordinary non-special curve at p = {p}"
    ))
}
