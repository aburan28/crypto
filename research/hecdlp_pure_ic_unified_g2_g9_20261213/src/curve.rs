//! Generic Multi-Genus (`g in 2..=9`) Strictly General Ordinary Non-Special Hyperelliptic
//! Curves `C_g: y^2 = f_{2g+1}(x)` over `F_p` and Counted Mumford-Cantor Jacobian Arithmetic
//! `DivG` on `Jac(C_g)(F_p)`.
//!
//! Enforces mandatory non-special curve & subgroup guards before every run:
//! - Genus range `2 <= g <= 9`.
//! - Squarefree `Delta(f) != 0 (mod p)`.
//! - General asymmetric non-special structure: `>= 4` nonzero interior coefficients spanning
//!   both even and odd interior degrees (`Aut(C) = {+-1}`, zero extra scaling/reflection
//!   automorphisms).
//! - Explicit `j != 0, 1728 (mod p)` and `Delta != 0 (mod p)` guard for elliptic/cubic
//!   Weierstrass parameters and curve projections.
//! - Ordinary `g x g` Cartier-Manin / Hasse-Witt matrix: `rank == g` AND `det != 0 (mod p)`.
//! - Non-anomalous (`#J != p^g`, `r != p`), high MOV embedding degree (`p^k != 1 mod r` for
//!   `1 <= k <= 12`), and explicit factor-base bound `4 * |B|^2 < r` (`|B| / sqrt(r) < 0.50`).

use core::cell::Cell;

use crate::bigint::{is_prime_u256, is_prime_u64, Prng, U256};
use crate::field::{
    inv_mod_u64_uncounted, pow_mod_u64_uncounted, sqrt_mod_u64_uncounted, Fp, OpCounter, Poly,
};

pub const MIN_GENUS: usize = 2;
pub const MAX_GENUS: usize = 9;

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_g)(F_p)` for any `g in 2..=9`:
/// `u(x) = x^{deg} + sum_{i=0}^{deg-1} u[i] x^i` monic of degree `deg <= g`,
/// `v(x) = sum_{i=0}^{deg-1} v[i] x^i` of degree `< deg`, with `u | (f - v^2)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct DivG {
    pub deg: u8,
    pub u: [u32; MAX_GENUS],
    pub v: [u32; MAX_GENUS],
}

impl Default for DivG {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl DivG {
    pub const IDENTITY: Self = Self {
        deg: 0,
        u: [0; MAX_GENUS],
        v: [0; MAX_GENUS],
    };

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.deg == 0
    }
}

/// Strictly general ordinary non-special Genus-`g` (`2 <= g <= 9`) hyperelliptic curve
/// `C_g: y^2 = f_{2g+1}(x)` over `F_p`, with counted field operations (`k`) and Jacobian
/// group-law operations (`jops`).
#[derive(Clone, Debug)]
pub struct CurveG {
    pub genus: usize,
    pub k: Fp,
    pub f: Poly,
    pub cartier_manin_rank: usize,
    pub cartier_manin_det: u64,
    jops: Cell<u64>,
}

/// Validate an elliptic / Weierstrass cubic parameter `y^2 = x^3 + a x + b` over `F_p`,
/// rejecting singular (`Delta == 0`), `j == 0`, and `j == 1728`.
/// Returns the certified `j`-invariant in `F_p \ {0, 1728}`.
pub fn validate_non_special_elliptic_j(p: u64, a: u64, b: u64) -> Result<u64, String> {
    if p <= 3 || !is_prime_u64(p) {
        return Err(format!("p={p} must be a prime > 3"));
    }
    let a = a % p;
    let b = b % p;
    let a3 = pow_mod_u64_uncounted(a, 3, p);
    let b2 = ((u128::from(b) * u128::from(b)) % u128::from(p)) as u64;
    let four_a3 = (4u128 * u128::from(a3) % u128::from(p)) as u64;
    let term_b = (27u128 * u128::from(b2) % u128::from(p)) as u64;
    let denom = (four_a3 + term_b) % p;
    if denom == 0 {
        return Err("Rejected singular cubic/elliptic parameter: Delta == 0 (mod p)".into());
    }
    if a == 0 {
        return Err("Rejected special j == 0 curve (a == 0 mod p)".into());
    }
    if b == 0 {
        return Err("Rejected special j == 1728 curve (b == 0 mod p)".into());
    }
    let inv_denom = inv_mod_u64_uncounted(denom, p);
    let j = (1728u128 * u128::from(four_a3) % u128::from(p) * u128::from(inv_denom) % u128::from(p))
        as u64;
    let j1728 = 1728 % p;
    if j == 0 {
        return Err("Rejected special j == 0 curve".into());
    }
    if j == j1728 {
        return Err("Rejected special j == 1728 curve".into());
    }
    Ok(j)
}

/// Compute the `g x g` Cartier-Manin (Hasse-Witt) matrix
/// `M[i][j] = [x^{p*(i+1) - (j+1)}] f(x)^{(p-1)/2} (mod p)` for `0 <= i, j < g`,
/// returning `(matrix, rank, det mod p)`. An ordinary genus-`g` curve satisfies
/// `rank == g` and `det != 0 (mod p)`.
pub fn cartier_manin_matrix_rank_det(
    p: u64,
    genus: usize,
    f_coeffs: &[u64],
) -> (Vec<Vec<u64>>, usize, u64) {
    assert!((MIN_GENUS..=MAX_GENUS).contains(&genus));
    let max_deg = (p as usize) * genus;
    let exp = (p - 1) >> 1;

    let poly_mul_trunc = |a: &[u64], b: &[u64]| -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let len = (a.len() + b.len() - 1).min(max_deg + 1);
        let mut out = vec![0u64; len];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            let j_max = (len - 1).saturating_sub(i).min(b.len() - 1);
            for j in 0..=j_max {
                let bj = b[j];
                if bj != 0 {
                    let prod = (u128::from(ai) * u128::from(bj)) % u128::from(p);
                    let sum = u128::from(out[i + j]) + prod;
                    out[i + j] = (sum % u128::from(p)) as u64;
                }
            }
        }
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    };

    let mut base = f_coeffs.to_vec();
    while matches!(base.last(), Some(&0)) {
        base.pop();
    }
    let mut acc = vec![1u64];
    let mut e = exp;
    while e > 0 {
        if (e & 1) == 1 {
            acc = poly_mul_trunc(&acc, &base);
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul_trunc(&base, &base);
        }
    }

    let mut mat = vec![vec![0u64; genus]; genus];
    for (i, row) in mat.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            let idx = (p as usize) * (i + 1) - (j + 1);
            *cell = *acc.get(idx).unwrap_or(&0);
        }
    }

    let mut work = mat.clone();
    let mut rank = 0usize;
    let mut det = 1u64;
    for col in 0..genus {
        let mut piv = None;
        for (r, row) in work.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            det = 0;
            continue;
        };
        if pr != rank {
            work.swap(rank, pr);
            if det != 0 {
                det = p - det;
            }
        }
        let piv_val = work[rank][col];
        det = ((u128::from(det) * u128::from(piv_val)) % u128::from(p)) as u64;
        let inv_p = inv_mod_u64_uncounted(piv_val, p);
        for cell in work[rank].iter_mut().take(genus).skip(col) {
            *cell = ((u128::from(*cell) * u128::from(inv_p)) % u128::from(p)) as u64;
        }
        for r in (rank + 1)..genus {
            let factor = work[r][col];
            if factor == 0 {
                continue;
            }
            for c in col..genus {
                let sub = ((u128::from(factor) * u128::from(work[rank][c])) % u128::from(p)) as u64;
                work[r][c] = if work[r][c] >= sub {
                    work[r][c] - sub
                } else {
                    p + work[r][c] - sub
                };
            }
        }
        rank += 1;
    }

    (mat, rank, if rank == genus { det } else { 0 })
}

fn has_extra_scaling_symmetry(p: u64, f_coeffs: &[u64]) -> bool {
    let deg_f = f_coeffs.len() - 1;
    let k = Fp::new(p);
    let f = Poly::from_slice(f_coeffs);
    let depressed = if !(deg_f as u64).is_multiple_of(p) && f_coeffs[deg_f - 1] != 0 {
        let inv_d = inv_mod_u64_uncounted((deg_f as u64) % p, p);
        let shift = (p
            - ((u128::from(f_coeffs[deg_f - 1]) * u128::from(inv_d)) % u128::from(p)) as u64)
            % p;
        k.poly_shift_x(&f, shift)
    } else {
        f
    };

    let mut g = 0usize;
    let mut nz_interior = 0usize;
    for i in 0..deg_f {
        if depressed.coeff(i) != 0 {
            let diff = deg_f - i;
            g = if g == 0 { diff } else { gcd_usize(g, diff) };
            if (1..=deg_f - 2).contains(&i) {
                nz_interior += 1;
            }
        }
    }
    if nz_interior < 3 {
        return true;
    }
    g > 1
}

fn gcd_usize(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Assert the mandatory Pure-IC factor-base bound `4 * |B|^2 < r` (`|B| / sqrt(r) < 0.50`).
pub fn assert_fb_bound(fb_size: usize, r: U256) -> Result<(), String> {
    let fb_u = U256::from_u64(fb_size as u64);
    let four_fb_sq = fb_u.mul_u64(fb_size as u64).mul_u64(4);
    if four_fb_sq >= r {
        return Err(format!(
            "Factor base |B|={fb_size} violates 4*|B|^2 < r ({four_fb_sq} >= {r})"
        ));
    }
    Ok(())
}

/// Programmatically validate subgroup security / non-degeneracy for genus `g in 2..=9`.
pub fn validate_subgroup(
    p: u64,
    genus: usize,
    order: U256,
    r: U256,
    fb_size_opt: Option<usize>,
) -> Result<(), String> {
    if !(MIN_GENUS..=MAX_GENUS).contains(&genus) {
        return Err(format!("Genus {genus} out of supported range 2..=9"));
    }
    if !is_prime_u256(r) {
        return Err(format!("Subgroup order r={r} is not prime"));
    }
    let pu = U256::from_u64(p);
    if r == pu {
        return Err(format!("Rejected anomalous prime subgroup r == p == {p}"));
    }
    let mut pg = U256::ONE;
    for _ in 0..genus {
        pg = pg.mul_u64(p);
    }
    if order == pg {
        return Err(format!(
            "Rejected anomalous Jacobian order #J == p^{genus} at p={p}"
        ));
    }
    let p_mod_r = pu.div_rem(r).1;
    let mut pk = p_mod_r;
    for k_emb in 1..=12 {
        if pk.is_one() {
            return Err(format!(
                "Rejected low MOV embedding degree k={k_emb} (p^k == 1 mod r) at p={p}, r={r}"
            ));
        }
        pk = pk.mul_mod(p_mod_r, r);
    }
    if let Some(fb) = fb_size_opt {
        assert_fb_bound(fb, r)?;
    }
    Ok(())
}

impl CurveG {
    /// Construct and validate a strictly general ordinary non-special genus-`g` (`2 <= g <= 9`)
    /// hyperelliptic curve `y^2 = f_{2g+1}(x)` over `F_p`.
    pub fn new_general_ordinary(p: u64, genus: usize, f_coeffs: &[u64]) -> Result<Self, String> {
        if !(MIN_GENUS..=MAX_GENUS).contains(&genus) {
            return Err(format!(
                "Genus {genus} outside supported range {MIN_GENUS}..={MAX_GENUS}"
            ));
        }
        let deg_f = 2 * genus + 1;
        if !(5..(1 << 31)).contains(&p) || !is_prime_u64(p) {
            return Err(format!("p={p} must be an odd prime in [5, 2^31)"));
        }
        if p <= deg_f as u64 {
            return Err(format!(
                "p={p} must satisfy tame Kedlaya bound p > 2g + 1 = {deg_f}"
            ));
        }
        if f_coeffs.len() != deg_f + 1 || f_coeffs[deg_f] != 1 {
            return Err(format!("f(x) must be monic of exact degree {deg_f}"));
        }
        if f_coeffs.iter().any(|&c| c >= p) {
            return Err("f(x) has unreduced coefficients >= p".into());
        }
        let mut nz_interior = 0usize;
        let mut nz_even = 0usize;
        let mut nz_odd = 0usize;
        for (idx, &c) in f_coeffs.iter().enumerate().take(deg_f).skip(1) {
            if c != 0 {
                nz_interior += 1;
                if (idx & 1) == 0 {
                    nz_even += 1;
                } else {
                    nz_odd += 1;
                }
            }
        }
        if nz_interior < 4 || nz_even == 0 || nz_odd == 0 {
            return Err(format!(
                "Rejected special/isotrivial curve: interior nonzero={nz_interior} (even={nz_even}, odd={nz_odd}); require >=4 spanning even & odd degrees"
            ));
        }
        if has_extra_scaling_symmetry(p, f_coeffs) {
            return Err(
                "Rejected curve with extra scaling/reflection automorphism symmetry (Aut != {+-1})"
                    .into(),
            );
        }
        let c_hi = f_coeffs[deg_f - 1];
        let c_mid = f_coeffs[deg_f - 2];
        let c_lo = f_coeffs[deg_f - 3];
        let inv3 = inv_mod_u64_uncounted(3 % p, p);
        let c_hi2 = ((u128::from(c_hi) * u128::from(c_hi)) % u128::from(p)) as u64;
        let c_hi3 = ((u128::from(c_hi2) * u128::from(c_hi)) % u128::from(p)) as u64;
        let a_proj =
            (c_mid + p - ((u128::from(c_hi2) * u128::from(inv3)) % u128::from(p)) as u64) % p;
        let inv27 = inv_mod_u64_uncounted(27 % p, p);
        let t1 =
            (2u128 * u128::from(c_hi3) % u128::from(p) * u128::from(inv27) % u128::from(p)) as u64;
        let t2 = ((u128::from(c_hi) * u128::from(c_mid)) % u128::from(p) * u128::from(inv3)
            % u128::from(p)) as u64;
        let b_proj = (c_lo + t1 + p - t2) % p;
        validate_non_special_elliptic_j(p, a_proj, b_proj)?;

        let k = Fp::new(p);
        let f = Poly::from_slice(f_coeffs);
        let df = k.poly_deriv(&f);
        if df.is_zero() || k.poly_gcd(&f, &df).n != 1 {
            return Err("Rejected singular curve: Delta(f) == 0 (mod p)".into());
        }

        let (_cm, rank, det) = cartier_manin_matrix_rank_det(p, genus, f_coeffs);
        if rank != genus || det == 0 {
            return Err(format!(
                "Rejected non-ordinary/supersingular curve: Cartier-Manin rank={rank} (expected {genus}), det={det}"
            ));
        }

        k.reset_ops();
        Ok(Self {
            genus,
            k,
            f,
            cartier_manin_rank: rank,
            cartier_manin_det: det,
            jops: Cell::new(0),
        })
    }

    pub fn sample_general_ordinary(p: u64, genus: usize, seed: u64) -> Self {
        let deg_f = 2 * genus + 1;
        let mut rng = Prng::new(
            seed ^ (p.wrapping_mul(0x517C_C1B7_2722_0A95))
                ^ ((genus as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
        );
        loop {
            let mut coeffs = vec![0u64; deg_f + 1];
            for c in coeffs.iter_mut().take(deg_f) {
                *c = rng.next_u64() % p;
            }
            coeffs[deg_f] = 1;
            if let Ok(curve) = Self::new_general_ordinary(p, genus, &coeffs) {
                return curve;
            }
        }
    }

    #[inline]
    pub fn deg_f(&self) -> usize {
        2 * self.genus + 1
    }

    #[inline]
    pub fn p(&self) -> u64 {
        self.k.p
    }

    #[inline]
    pub fn ops(&self) -> OpCounter {
        self.k.ops()
    }

    #[inline]
    pub fn jops(&self) -> u64 {
        self.jops.get()
    }

    #[inline]
    pub fn reset_ops(&self) {
        self.k.reset_ops();
        self.jops.set(0);
    }

    #[inline]
    pub fn restore_counters(&self, ops: OpCounter, jops: u64) {
        self.k.reset_ops();
        self.k.charge(ops);
        self.jops.set(jops);
    }

    #[inline]
    fn bump_jops(&self) {
        self.jops.set(self.jops.get() + 1);
    }

    pub fn f_coeffs_vec(&self) -> Vec<u64> {
        (0..=self.deg_f()).map(|i| self.f.coeff(i)).collect()
    }

    pub fn unpack(&self, d: &DivG) -> (Poly, Poly) {
        let deg = d.deg as usize;
        let mut u = Poly::ZERO;
        let mut v = Poly::ZERO;
        for i in 0..deg {
            u.c[i] = u64::from(d.u[i]);
            v.c[i] = u64::from(d.v[i]);
        }
        u.c[deg] = 1;
        u.n = deg + 1;
        v.n = deg;
        v.trim();
        (u, v)
    }

    pub fn pack(&self, u: &Poly, v: &Poly) -> DivG {
        if u.n <= 1 {
            return DivG::IDENTITY;
        }
        let deg = u.deg();
        debug_assert!(u.c[deg] == 1 && deg <= self.genus);
        debug_assert!(v.is_zero() || v.deg() < deg);
        let mut out = DivG {
            deg: deg as u8,
            u: [0; MAX_GENUS],
            v: [0; MAX_GENUS],
        };
        for i in 0..deg {
            out.u[i] = u.c[i] as u32;
        }
        for i in 0..v.n {
            out.v[i] = v.c[i] as u32;
        }
        out
    }

    pub fn is_valid(&self, d: &DivG) -> bool {
        let deg = d.deg as usize;
        if deg > self.genus {
            return false;
        }
        let p = self.k.p;
        if d.u.iter().chain(d.v.iter()).any(|&c| u64::from(c) >= p) {
            return false;
        }
        if d.u[deg..].iter().chain(d.v[deg..].iter()).any(|&c| c != 0) {
            return false;
        }
        if deg == 0 {
            return true;
        }
        let (u, v) = self.unpack(d);
        let v2 = self.k.poly_sqr(&v);
        let diff = self.k.poly_sub(&self.f, &v2);
        self.k.poly_rem(&diff, &u).is_zero()
    }

    pub fn is_valid_uncounted(&self, d: &DivG) -> bool {
        let saved_ops = self.ops();
        let saved_jops = self.jops();
        let ok = self.is_valid(d);
        self.restore_counters(saved_ops, saved_jops);
        ok
    }

    pub fn point(&self, x: u64, y: u64) -> Option<DivG> {
        let p = self.k.p;
        if x >= p || y >= p {
            return None;
        }
        let rhs = self.k.poly_eval(&self.f, x);
        if self.k.sqr(y) != rhs {
            return None;
        }
        let mut d = DivG::IDENTITY;
        d.deg = 1;
        d.u[0] = self.k.neg(x) as u32;
        d.v[0] = y as u32;
        Some(d)
    }

    pub fn quad_divisor(&self, q0: u64, q1: u64, v0: u64, v1: u64) -> Option<DivG> {
        let p = self.k.p;
        if q0 >= p || q1 >= p || v0 >= p || v1 >= p {
            return None;
        }
        let mut d = DivG::IDENTITY;
        d.deg = 2;
        d.u[0] = q0 as u32;
        d.u[1] = q1 as u32;
        d.v[0] = v0 as u32;
        d.v[1] = v1 as u32;
        if self.is_valid(&d) {
            Some(d)
        } else {
            None
        }
    }

    #[inline]
    pub fn neg(&self, mut d: DivG) -> DivG {
        for i in 0..(d.deg as usize) {
            d.v[i] = self.k.neg(u64::from(d.v[i])) as u32;
        }
        d
    }

    pub fn add(&self, a: DivG, b: DivG) -> DivG {
        if a.is_identity() {
            return b;
        }
        if b.is_identity() {
            return a;
        }
        self.bump_jops();
        let k = &self.k;
        let (u1, v1) = self.unpack(&a);
        if a == b {
            let two_v1 = k.poly_add(&v1, &v1);
            let (d, c1, c2) = k.poly_xgcd(&u1, &two_v1);
            if d.n == 1 {
                let u = k.poly_sqr(&u1);
                let v1_sq = k.poly_sqr(&v1);
                let f_sub_v1sq = k.poly_sub(&self.f, &v1_sq);
                let (h_quo, rem_zero) = k.poly_div_rem(&f_sub_v1sq, &u1);
                debug_assert!(rem_zero.is_zero(), "(f - v1^2)/u1 exact in Cantor double");
                let c2_h = k.poly_rem(&k.poly_mul(&c2, &h_quo), &u1);
                let v = k.poly_add(&v1, &k.poly_mul(&u1, &c2_h));
                return self.reduce(u, k.poly_rem(&v, &u));
            }
            let (u1_div_d, r_chk) = k.poly_div_rem(&u1, &d);
            debug_assert!(r_chk.is_zero());
            let u = k.poly_sqr(&u1_div_d);
            let v1_sq = k.poly_sqr(&v1);
            let (v_num, vr) = k.poly_div_rem(
                &k.poly_add(
                    &k.poly_mul(&c2, &k.poly_add(&v1_sq, &self.f)),
                    &k.poly_mul(&c1, &k.poly_mul(&u1, &v1)),
                ),
                &d,
            );
            debug_assert!(vr.is_zero());
            return self.reduce(u, k.poly_rem(&v_num, &u));
        }

        let (u2, v2) = self.unpack(&b);
        let (d1, e1, e2) = k.poly_xgcd(&u1, &u2);
        let (u, v) = if d1.n == 1 {
            let u = k.poly_mul(&u1, &u2);
            let v_diff = k.poly_sub(&v2, &v1);
            let h = k.poly_rem(&k.poly_mul(&e1, &v_diff), &u2);
            let v = k.poly_add(&v1, &k.poly_mul(&u1, &h));
            (u, k.poly_rem(&v, &u))
        } else {
            let v_sum = k.poly_add(&v1, &v2);
            let (d, c1, c2) = k.poly_xgcd(&d1, &v_sum);
            let (u1_d, r1) = k.poly_div_rem(&u1, &d);
            let (u2_d, r2) = k.poly_div_rem(&u2, &d);
            debug_assert!(r1.is_zero() && r2.is_zero());
            let u = k.poly_mul(&u1_d, &u2_d);
            let s1 = k.poly_rem(&k.poly_mul(&c1, &e1), &u2_d);
            let s2 = k.poly_rem(&k.poly_mul(&c1, &e2), &u1_d);
            let t1 = k.poly_mul(&k.poly_mul(&s1, &u1), &v2);
            let t2 = k.poly_mul(&k.poly_mul(&s2, &u2), &v1);
            let t3 = k.poly_mul(&c2, &k.poly_add(&k.poly_mul(&v1, &v2), &self.f));
            let sum_num = k.poly_add(&k.poly_add(&t1, &t2), &t3);
            let (vq, vr) = k.poly_div_rem(&sum_num, &d);
            debug_assert!(vr.is_zero(), "Cantor numerator divisible by d");
            (u, k.poly_rem(&vq, &u))
        };
        self.reduce(u, v)
    }

    #[inline]
    pub fn sub(&self, a: DivG, b: DivG) -> DivG {
        let nb = self.neg(b);
        self.add(a, nb)
    }

    pub fn reduce(&self, mut u: Poly, mut v: Poly) -> DivG {
        let k = &self.k;
        while u.deg() > self.genus {
            let v2 = k.poly_sqr(&v);
            let num = k.poly_sub(&self.f, &v2);
            let (q, r) = k.poly_div_rem(&num, &u);
            debug_assert!(r.is_zero(), "(f - v^2)/u exact in Cantor reduction");
            let u_next = k.poly_make_monic(&q);
            let neg_v = k.poly_neg(&v);
            v = k.poly_rem(&neg_v, &u_next);
            u = u_next;
        }
        let u_mon = k.poly_make_monic(&u);
        let v_red = k.poly_rem(&v, &u_mon);
        self.pack(&u_mon, &v_red)
    }

    pub fn mul_u256(&self, d: DivG, scalar: U256) -> DivG {
        if scalar.is_zero() || d.is_identity() {
            return DivG::IDENTITY;
        }
        let bits = scalar.bits();
        let mut acc = DivG::IDENTITY;
        for i in (0..bits).rev() {
            acc = self.add(acc, acc);
            if scalar.bit(i) {
                acc = self.add(acc, d);
            }
        }
        acc
    }

    pub fn mul_u256_rtl(&self, d: DivG, mut scalar: U256) -> DivG {
        if scalar.is_zero() || d.is_identity() {
            return DivG::IDENTITY;
        }
        let mut acc = DivG::IDENTITY;
        let mut base = d;
        while !scalar.is_zero() {
            if !scalar.is_even() {
                acc = self.add(acc, base);
            }
            scalar = scalar.shr1();
            if !scalar.is_zero() {
                base = self.add(base, base);
            }
        }
        acc
    }

    #[inline]
    pub fn mul_u64(&self, d: DivG, scalar: u64) -> DivG {
        self.mul_u256(d, U256::from_u64(scalar))
    }

    pub fn random_divisor_counted(&self, rng: &mut Prng) -> DivG {
        let p = self.k.p;
        let mut acc = DivG::IDENTITY;
        let mut placed = 0usize;
        while placed < self.genus + 4 {
            let x = rng.next_u64() % p;
            let rhs = self.k.poly_eval(&self.f, x);
            if let Some(y0) = self.k.sqrt(rhs) {
                let y = if y0 != 0 && (rng.next_u64() & 1) == 1 {
                    self.k.neg(y0)
                } else {
                    y0
                };
                if let Some(pt) = self.point(x, y) {
                    acc = self.add(acc, pt);
                    placed += 1;
                }
            }
        }
        acc
    }

    pub fn random_divisor_uncounted(&self, rng: &mut Prng) -> DivG {
        let saved_ops = self.ops();
        let saved_jops = self.jops();
        let d = self.random_divisor_counted(rng);
        self.restore_counters(saved_ops, saved_jops);
        d
    }

    pub fn sample_subgroup_generator(&self, cofactor_h: U256, r: U256, rng: &mut Prng) -> DivG {
        let saved_ops = self.ops();
        let saved_jops = self.jops();
        loop {
            let raw = self.random_divisor_counted(rng);
            let d1 = self.mul_u256(raw, cofactor_h);
            if !d1.is_identity() && self.mul_u256(d1, r).is_identity() {
                self.restore_counters(saved_ops, saved_jops);
                return d1;
            }
        }
    }

    pub fn find_non_weierstrass_point_counted(&self) -> Option<(u64, u64)> {
        let p = self.k.p;
        for x in 0..p {
            let rhs = self.k.poly_eval(&self.f, x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = self.k.sqrt(rhs) {
                if y != 0 {
                    return Some((x, y));
                }
            }
        }
        None
    }

    pub fn affine_points_uncounted(&self) -> Vec<(u64, u64)> {
        let p = self.k.p;
        let mut pts = Vec::new();
        for x in 0..p {
            let mut val = 0u64;
            for i in (0..self.f.n).rev() {
                val = ((u128::from(val) * u128::from(x) + u128::from(self.f.c[i])) % u128::from(p))
                    as u64;
            }
            if let Some(y) = sqrt_mod_u64_uncounted(val, p) {
                pts.push((x, y));
                if y != 0 {
                    pts.push((x, p - y));
                }
            }
        }
        pts
    }
}
