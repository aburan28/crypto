//! Exact `u128` Jacobian order `#J(C_4)(F_p)` and certified prime subgroup discovery:
//! 1. Exact Jacobi-sum / `Z[zeta_9]` `L`-polynomial formula for `y^2 = x^9 + a` (`p == 1 mod 18`).
//! 2. Exact `N_1, N_2` + `4x4` Hasse-Witt / Cartier-Manin matrix `det(I_4 - T M) == L(T) mod p`
//!    + linear step verification (zero BSGS!) for general monic nonics `y^2 = f_9(x)`.

use crate::curve::{Curve4, Div4};
use crate::field::{is_prime_u128, pow_mod_uncounted_u64, FieldTables, OpCounter, Rng64};

/// Certified curve order & prime-order subgroup metadata.
#[derive(Clone, Debug)]
pub struct CertifiedOrder {
    pub p: u64,
    pub order: u128,
    pub cofactor: u128,
    pub r: u128,
    /// `Some((n_prim, n_sub))` for `y^2 = x^9 + a` (`order == n_prim * n_sub`).
    pub cyclic_split: Option<(u128, u128)>,
    /// Exact integer coefficients `[c1, c2, c3, c4]` of `L(T)` when computed in full,
    /// or `[c1, c2, c3_mod_p, c4_mod_p]`.
    pub l_coeffs_low: [i128; 4],
}

/// Element of `Z[zeta_9] = Z[X] / (X^6 + X^3 + 1)` in basis `[1, z, z^2, z^3, z^4, z^5]`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Z9([i128; 6]);

impl Z9 {
    const ZERO: Z9 = Z9([0; 6]);
    const ONE: Z9 = Z9([1, 0, 0, 0, 0, 0]);

    fn from_zeta_pow(exp: usize, sign: i128) -> Self {
        let mut c = [0i128; 6];
        match exp % 9 {
            0 => c[0] = sign,
            1 => c[1] = sign,
            2 => c[2] = sign,
            3 => c[3] = sign,
            4 => c[4] = sign,
            5 => c[5] = sign,
            // z^6 = -z^3 - 1
            6 => {
                c[0] = -sign;
                c[3] = -sign;
            }
            // z^7 = -z^4 - z
            7 => {
                c[1] = -sign;
                c[4] = -sign;
            }
            // z^8 = -z^5 - z^2
            8 => {
                c[2] = -sign;
                c[5] = -sign;
            }
            _ => unreachable!(),
        }
        Z9(c)
    }

    fn add(self, rhs: Z9) -> Z9 {
        let mut out = [0i128; 6];
        for i in 0..6 {
            out[i] = self.0[i] + rhs.0[i];
        }
        Z9(out)
    }

    fn sub(self, rhs: Z9) -> Z9 {
        let mut out = [0i128; 6];
        for i in 0..6 {
            out[i] = self.0[i] - rhs.0[i];
        }
        Z9(out)
    }

    fn mul(self, rhs: Z9) -> Z9 {
        let mut prod = [0i128; 11];
        for i in 0..6 {
            for j in 0..6 {
                prod[i + j] += self.0[i] * rhs.0[j];
            }
        }
        // Reduce X^k (k = 10 down to 6) modulo X^6 + X^3 + 1 = 0 (X^6 = -X^3 - 1)
        for k in (6..=10).rev() {
            let v = prod[k];
            if v != 0 {
                prod[k - 3] -= v;
                prod[k - 6] -= v;
            }
        }
        let mut out = [0i128; 6];
        out.copy_from_slice(&prod[..6]);
        Z9(out)
    }

    /// Galois endomorphism `zeta_9 -> zeta_9^k` (`0 <= k < 9`).
    fn galois(self, k: usize) -> Z9 {
        let mut acc = Z9::ZERO;
        for (i, &coef) in self.0.iter().enumerate() {
            if coef != 0 {
                acc = acc.add(Z9::from_zeta_pow(i * k, coef));
            }
        }
        acc
    }

    fn as_integer(self) -> Option<i128> {
        if self.0[1..6].iter().all(|&x| x == 0) {
            Some(self.0[0])
        } else {
            None
        }
    }
}

/// Find the smallest primitive root modulo prime `p`.
pub fn primitive_root_prime(p: u64) -> u64 {
    let mut m = p - 1;
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= m {
        if m.is_multiple_of(d) {
            primes.push(d);
            while m.is_multiple_of(d) {
                m /= d;
            }
        }
        d += 1;
    }
    if m > 1 {
        primes.push(m);
    }
    for g in 2..p {
        if primes
            .iter()
            .all(|&q| pow_mod_uncounted_u64(g, (p - 1) / q, p) != 1)
        {
            return g;
        }
    }
    unreachable!("every prime p > 2 has a primitive root")
}

/// Exact `#C_4(F_p)` (including `1` point at infinity) in `O(p)`.
pub fn count_points_fp(curve: &Curve4, tables: &FieldTables) -> u64 {
    let p = curve.p();
    let mut ops = OpCounter::default();
    let mut n = 1u64;
    for x in 0..p {
        let y2 = curve.f.eval(x, &curve.fp, &mut ops);
        match tables.chi[y2 as usize] {
            0 => n += 1,
            1 => n += 2,
            _ => {}
        }
    }
    n
}

/// Exact `#C_4(F_{p^2})` (including `1` point at infinity) in `O(p^2)`.
pub fn count_points_fp2(curve: &Curve4, tables: &FieldTables) -> u64 {
    let p = curve.p();
    let nu = (2..p)
        .find(|&a| tables.chi[a as usize] == -1)
        .expect("non-residue exists");
    let f = &curve.f;
    let mut n = 1u64;
    let half = (p - 1) / 2;
    let nub: Vec<u64> = (0..=half).map(|b| (nu * b) % p).collect();
    for a in 0..p {
        for b in 0..=half {
            let nb_ = nub[b as usize];
            let (mut ra, mut rb) = (0u64, 0u64);
            for i in (0..f.n).rev() {
                let na = (ra * a + rb * nb_ + f.c[i]) % p;
                let nb = (ra * b + rb * a) % p;
                ra = na;
                rb = nb;
            }
            let weight = if b == 0 { 1u64 } else { 2u64 };
            if ra == 0 && rb == 0 {
                n += weight;
            } else {
                let norm = (ra * ra + p - ((nu * ((rb * rb) % p)) % p)) % p;
                if tables.chi[norm as usize] == 1 {
                    n += 2 * weight;
                }
            }
        }
    }
    n
}

/// Exact Jacobi-sum `L`-polynomial and `#J(C_4)(F_p)` for `C_4: y^2 = x^9 + a` over `p == 1 mod 18`.
/// Also verifies `1 + p + c_1 == #C_4(F_p)`, functional equation, and `[#J]D == 0` on 16 random divisors!
pub fn jacobi_sum_order_cyclic_x9(
    curve: &Curve4,
    tables: &FieldTables,
) -> Result<(u128, u128, u128, [i128; 4]), String> {
    let p = curve.p();
    let a = curve
        .cyclic_a
        .ok_or_else(|| "curve is not y^2 = x^9 + a over p == 1 mod 18".to_string())?;
    let g = primitive_root_prime(p);

    // Tabulate discrete log mod 9 and Legendre symbol on 1..p:
    let mut e9 = vec![0u8; p as usize];
    let mut chi2 = vec![0i8; p as usize];
    let mut cur = 1u64;
    for m in 0..(p - 1) {
        e9[cur as usize] = (m % 9) as u8;
        chi2[cur as usize] = if m % 2 == 0 { 1 } else { -1 };
        cur = (cur * g) % p;
    }

    // Jacobi sums J_1 = sum_{w=2}^{p-1} chi_9(w) chi_2(1 - w) and J_3 = sum_{w=2}^{p-1} chi_9^3(w) chi_2(1 - w).
    let mut j1 = Z9::ZERO;
    let mut j3 = Z9::ZERO;
    for w in 2..p {
        let one_minus_w = p + 1 - w; // since w >= 2, (1 - w) mod p = p + 1 - w in 2..=p-1
        let c2 = i128::from(chi2[one_minus_w as usize]);
        let deg9 = e9[w as usize] as usize;
        j1 = j1.add(Z9::from_zeta_pow(deg9, c2));
        j3 = j3.add(Z9::from_zeta_pow((3 * deg9) % 9, c2));
    }

    // Frobenius reciprocal roots alpha_j = -chi_2(a) * chi_9^j(a) * J(chi_9^j, chi_2), j = 1..=8.
    let neg_chi2_a = -i128::from(chi2[a as usize]);
    let ea = e9[a as usize] as usize;
    let mut alphas = [Z9::ZERO; 8];
    for j in 1..=8usize {
        let factor_a = Z9::from_zeta_pow((j * ea) % 9, neg_chi2_a);
        let jac = if j == 3 {
            j3
        } else if j == 6 {
            j3.galois(2) // zeta_3 -> zeta_3^2 (same as galois(2) on zeta_9^3: z^{6}!)
        } else {
            j1.galois(j)
        };
        alphas[j - 1] = factor_a.mul(jac);
    }

    // Expand full L-polynomial L(T) = prod_{j=1}^8 (1 - alpha_j T) in Z9[T]:
    let mut l_poly = [Z9::ZERO; 9];
    l_poly[0] = Z9::ONE;
    for (step, &alpha) in alphas.iter().enumerate() {
        for k in (1..=(step + 1)).rev() {
            let term = l_poly[k - 1].mul(alpha);
            l_poly[k] = l_poly[k].sub(term);
        }
    }

    let mut int_coeffs = [0i128; 9];
    for k in 0..=8 {
        int_coeffs[k] = l_poly[k]
            .as_integer()
            .ok_or_else(|| format!("L-poly coeff {k} not rational integer: {:?}", l_poly[k]))?;
    }

    // Check N_1 consistency and Riemann-Roch functional equation c_{8-k} == p^{4-k} c_k:
    let n1_direct = i128::from(count_points_fp(curve, tables));
    let n1_from_l = 1 + i128::from(p) + int_coeffs[1];
    if n1_direct != n1_from_l {
        return Err(format!(
            "Jacobi-sum N_1 mismatch: direct {n1_direct} vs L-poly {n1_from_l}"
        ));
    }
    let pi = i128::from(p);
    if int_coeffs[8] != pi.pow(4)
        || int_coeffs[7] != pi.pow(3) * int_coeffs[1]
        || int_coeffs[6] != pi.pow(2) * int_coeffs[2]
        || int_coeffs[5] != pi * int_coeffs[3]
    {
        return Err("L-polynomial functional equation failed".into());
    }

    // Compute exact factor decomposition N_prim * N_sub:
    let mut prod_prim = Z9::ONE;
    for &j in &[1usize, 2, 4, 5, 7, 8] {
        prod_prim = prod_prim.mul(Z9::ONE.sub(alphas[j - 1]));
    }
    let prod_sub = Z9::ONE.sub(alphas[2]).mul(Z9::ONE.sub(alphas[5]));
    let n_prim_i = prod_prim
        .as_integer()
        .ok_or_else(|| "N_prim not integer".to_string())?;
    let n_sub_i = prod_sub
        .as_integer()
        .ok_or_else(|| "N_sub not integer".to_string())?;
    assert!(n_prim_i > 0 && n_sub_i > 0);
    let n_prim = n_prim_i as u128;
    let n_sub = n_sub_i as u128;
    let order = n_prim * n_sub;
    let l_at_1: i128 = int_coeffs.iter().sum();
    assert_eq!(order, l_at_1 as u128);

    // Certify on 16 independent random divisors on Jac(C_4)(F_p):
    let mut rng = Rng64::new(0xC4_0918_u64 ^ p ^ a);
    let mut ops = OpCounter::default();
    for _ in 0..16 {
        let d = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
        if !curve.scalar_mul(&d, order, &mut ops).is_identity() {
            return Err("Jacobi-sum #J failed divisor annihilation check".into());
        }
    }

    Ok((
        order,
        n_prim,
        n_sub,
        [int_coeffs[1], int_coeffs[2], int_coeffs[3], int_coeffs[4]],
    ))
}

/// Compute `L(T) mod p = det(I_4 - T * M) mod p` via the `4x4` Hasse-Witt / Cartier-Manin matrix
/// `M_{i,j} = [x^{i*p - j}] f_9(x)^{(p-1)/2} mod p` (`1 <= i, j <= 4`).
pub fn cartier_manin_lpoly_mod_p(curve: &Curve4) -> [u64; 5] {
    let p = curve.p();
    let exp = (p - 1) / 2;
    let f_vec: Vec<u64> = curve.f.c[..10].to_vec();

    // Binary polynomial exponentiation f(x)^{(p-1)/2} mod p (degree <= 9 * (p-1)/2):
    let poly_mul = |a: &[u64], b: &[u64]| -> Vec<u64> {
        let mut out = vec![0u128; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            let ai128 = u128::from(ai);
            for (j, &bj) in b.iter().enumerate() {
                out[i + j] += ai128 * u128::from(bj);
            }
        }
        let p128 = u128::from(p);
        out.into_iter().map(|v| (v % p128) as u64).collect()
    };

    let mut res = vec![1u64];
    let mut base = f_vec;
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            res = poly_mul(&res, &base);
        }
        e >>= 1;
        if e > 0 {
            base = poly_mul(&base, &base);
        }
    }

    let mut m = [[0u64; 4]; 4];
    for i in 1..=4usize {
        for j in 1..=4usize {
            let idx = i * (p as usize) - j;
            m[i - 1][j - 1] = res.get(idx).copied().unwrap_or(0);
        }
    }

    // Expand det(I_4 - T * M) mod p over all 24 permutations of S_4:
    const PERMS: [([usize; 4], i8); 24] = [
        ([0, 1, 2, 3], 1),
        ([0, 1, 3, 2], -1),
        ([0, 2, 1, 3], -1),
        ([0, 2, 3, 1], 1),
        ([0, 3, 1, 2], 1),
        ([0, 3, 2, 1], -1),
        ([1, 0, 2, 3], -1),
        ([1, 0, 3, 2], 1),
        ([1, 2, 0, 3], 1),
        ([1, 2, 3, 0], -1),
        ([1, 3, 0, 2], -1),
        ([1, 3, 2, 0], 1),
        ([2, 0, 1, 3], 1),
        ([2, 0, 3, 1], -1),
        ([2, 1, 0, 3], -1),
        ([2, 1, 3, 0], 1),
        ([2, 3, 0, 1], 1),
        ([2, 3, 1, 0], -1),
        ([3, 0, 1, 2], -1),
        ([3, 0, 2, 1], 1),
        ([3, 1, 0, 2], 1),
        ([3, 1, 2, 0], -1),
        ([3, 2, 0, 1], -1),
        ([3, 2, 1, 0], 1),
    ];

    let mut det = [0u64; 5];
    for &(perm, sgn) in &PERMS {
        // Multiply the 4 linear polynomials (delta_{r, perm[r]} - m[r][perm[r]] * T):
        let mut term = [0u64; 5];
        term[0] = 1;
        for (deg, &col) in perm.iter().enumerate() {
            let c0 = if deg == col { 1u64 } else { 0u64 };
            let c1 = (p - m[deg][col]) % p;
            let mut next = [0u64; 5];
            for k in 0..=deg {
                next[k] = (next[k] + term[k] * c0) % p;
                next[k + 1] = (next[k + 1] + term[k] * c1) % p;
            }
            term = next;
        }
        for k in 0..=4 {
            if sgn > 0 {
                det[k] = (det[k] + term[k]) % p;
            } else {
                det[k] = (det[k] + p - term[k]) % p;
            }
        }
    }
    det
}

/// Check if monic degree-9 `f(x)` is irreducible over `F_p` (Rabin test: `x^{p^9} == x mod f`
/// and `gcd(x^{p^3} - x, f) == 1`). When `f` is irreducible, `#J(C_4)(F_p)[2] = {0}`, so `#J` is ODD!
pub fn is_monic_nonic_irreducible(curve: &Curve4) -> bool {
    let p = curve.p();
    let fp = &curve.fp;
    let f = &curve.f;
    let mut ops = OpCounter::default();

    let pow_p = |poly: &crate::poly::Poly, ops: &mut OpCounter| -> crate::poly::Poly {
        let mut res = crate::poly::Poly::constant(1);
        let mut base = *poly;
        let mut e = p;
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base, fp, ops).rem(f, fp, ops);
            }
            e >>= 1;
            if e > 0 {
                base = base.sqr(fp, ops).rem(f, fp, ops);
            }
        }
        res
    };

    let x_poly = crate::poly::Poly::from_slice(&[0, 1]);
    let mut frob = x_poly;
    let mut frob3 = crate::poly::Poly::ZERO;
    for k in 1..=9 {
        frob = pow_p(&frob, &mut ops);
        if k == 3 {
            frob3 = frob;
        }
    }
    if frob != x_poly {
        return false;
    }
    let diff3 = frob3.sub(&x_poly, fp, &mut ops);
    if diff3.is_zero() {
        return false;
    }
    f.gcd_monic(&diff3, fp, &mut ops).deg() == 0
}

/// Exact `#J(C_4)(F_p)` for a general monic nonic `y^2 = f_9(x)` using:
/// 1. `N_1, N_2` -> exact `c_1, c_2`
/// 2. `4x4` Cartier-Manin matrix -> `c_3 mod p`, `c_4 mod p` (hence `#J mod p`, or `#J mod 2p` when `f_9` irreducible)
/// 3. Direct linear progression `[n_low + k * step] D_0 == 0` over the residue-narrowed Hasse-Weil interval
///    (ZERO BSGS, ZERO collision tables!), certified on 24 independent random divisors!
pub fn exact_order_general_nonic(
    curve: &Curve4,
    tables: &FieldTables,
    seed: u64,
) -> Result<(u128, [i128; 4]), String> {
    if curve.cyclic_a.is_some() {
        let (ord, _, _, lc) = jacobi_sum_order_cyclic_x9(curve, tables)?;
        return Ok((ord, lc));
    }

    let p = curve.p();
    let pi = i128::from(p);
    let n1 = i128::from(count_points_fp(curve, tables));
    let n2 = i128::from(count_points_fp2(curve, tables));

    let s1 = n1 - pi - 1;
    let s2 = n2 - pi * pi - 1;
    let c1 = s1;
    let num2 = s1 * c1 + s2;
    assert_eq!(num2 % 2, 0);
    let c2 = num2 / 2;

    let cm = cartier_manin_lpoly_mod_p(curve);
    let c1_mod = c1.rem_euclid(pi) as u64;
    let c2_mod = c2.rem_euclid(pi) as u64;
    if cm[1] != c1_mod || cm[2] != c2_mod {
        return Err(format!(
            "Cartier-Manin mismatch: cm=({}, {}) vs (c1, c2) mod p = ({}, {})",
            cm[1], cm[2], c1_mod, c2_mod
        ));
    }

    // #J = (1 + p^4) + c1*(1 + p^3) + c2*(1 + p^2) + c3*(1 + p) + c4
    // Modulo p: #J == 1 + c1 + c2 + cm[3] + cm[4] (mod p)!
    let center = (1 + pi.pow(4)) + c1 * (1 + pi.pow(3)) + c2 * (1 + pi.pow(2));
    let bound = ((56.0 * (p as f64).powf(1.5)) * ((p + 1) as f64) + 70.0 * ((p * p) as f64)).ceil()
        as i128
        + 2 * pi;

    let sp = (p as f64).sqrt();
    let weil_lo = ((sp - 1.0).powi(8) * (1.0 - 1e-9)).floor().max(1.0) as i128;
    let weil_hi = ((sp + 1.0).powi(8) * (1.0 + 1e-9)).ceil() as i128;
    let lo = (center - bound).max(weil_lo);
    let hi = (center + bound).min(weil_hi);

    let j_mod_p = (1 + c1 + c2 + i128::from(cm[3]) + i128::from(cm[4])).rem_euclid(pi);
    let irred = is_monic_nonic_irreducible(curve);
    let (modulus, residue) = if irred {
        // Chinese Remainder Theorem for x == j_mod_p (mod p) and x == 1 (mod 2):
        let res = if j_mod_p % 2 == 1 {
            j_mod_p
        } else {
            j_mod_p + pi
        };
        (2 * pi, res)
    } else {
        (pi, j_mod_p)
    };

    // Smallest n >= lo with n == residue (mod modulus):
    let rem_lo = lo.rem_euclid(modulus);
    let delta = (residue - rem_lo).rem_euclid(modulus);
    let first_n = lo + delta;
    if first_n > hi {
        return Err("empty Cartier-Manin Hasse-Weil window".into());
    }
    let steps_count = ((hi - first_n) / modulus) as u64;

    let mut rng = Rng64::new(seed ^ 0x000A_11CE_5EED);
    let mut ops = OpCounter::default();
    let probes: Vec<Div4> = (0..24)
        .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, &mut ops))
        .collect();

    // Linear scan usingprobe 0, filtering immediate matches on all 24 probes:
    let d0 = probes[0];
    let step_div = curve.scalar_mul(&d0, modulus as u128, &mut ops);
    let mut cur = curve.scalar_mul(&d0, first_n as u128, &mut ops);
    let mut survivors = Vec::new();
    let mut n_cur = first_n as u128;
    let mod_u128 = modulus as u128;

    for k in 0..=steps_count {
        if cur.is_identity()
            && probes[1..]
                .iter()
                .all(|pr| curve.scalar_mul(pr, n_cur, &mut ops).is_identity())
        {
            survivors.push(n_cur);
        }
        if k < steps_count {
            cur = curve.add(&cur, &step_div, &mut ops);
            n_cur += mod_u128;
        }
    }

    match survivors.as_slice() {
        [ord] => Ok((*ord, [c1, c2, i128::from(cm[3]), i128::from(cm[4])])),
        [] => Err("no Jacobian order matched in window".into()),
        many => Err(format!(
            "ambiguous Jacobian order ({} survivors)",
            many.len()
        )),
    }
}

/// Deterministic integer prime factorization (`n <= 10^14`) via pure trial division (zero randomized methods).
pub fn prime_factors_u128(mut n: u128) -> Vec<(u128, u32)> {
    let mut out = Vec::new();
    for small in [2u128, 3, 5] {
        if n.is_multiple_of(small) {
            let mut c = 0u32;
            while n.is_multiple_of(small) {
                n /= small;
                c += 1;
            }
            out.push((small, c));
        }
    }
    let mut d = 7u128;
    let incs = [4u128, 2, 4, 2, 4, 6, 2, 6];
    let mut idx = 0usize;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut c = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                c += 1;
            }
            out.push((d, c));
            if is_prime_u128(n) {
                out.push((n, 1));
                return out;
            }
        }
        d += incs[idx];
        idx = (idx + 1) & 7;
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Certify a cyclic curve `y^2 = x^9 + a` over `p == 1 mod 18`, returning the largest prime `r | N_prim`
/// with `r^2 !| #J` (`gcd(#J / r, r) == 1`, `r == 1 mod 9`).
pub fn certify_cyclic_curve(
    p: u64,
    a: u64,
) -> Result<(Curve4, FieldTables, CertifiedOrder), String> {
    let mut setup = OpCounter::default();
    let tables = FieldTables::build(p, &mut setup);
    let curve = Curve4::new_cyclic_x9(p, a)?;
    let (order, n_prim, n_sub, l_coeffs_low) = jacobi_sum_order_cyclic_x9(&curve, &tables)?;
    let factors = prime_factors_u128(n_prim);
    // Pick largest prime factor r of n_prim with exponent 1, r > 19, and r !| n_sub:
    let &(r, _) = factors
        .iter()
        .rev()
        .find(|&&(q, mult)| mult == 1 && q > 19 && !n_sub.is_multiple_of(q))
        .ok_or_else(|| format!("no simple primitive prime subgroup on x^9 + {a} mod {p}"))?;
    let cofactor = order / r;
    assert_eq!(cofactor * r, order);
    assert!(!cofactor.is_multiple_of(r));
    Ok((
        curve,
        tables,
        CertifiedOrder {
            p,
            order,
            cofactor,
            r,
            cyclic_split: Some((n_prim, n_sub)),
            l_coeffs_low,
        },
    ))
}

/// Deterministically select a cyclic curve `y^2 = x^9 + a` at `p == 1 mod 18` whose largest
/// primitive prime subgroup `r | N_prim` satisfies `min_r <= r <= max_r`.
pub fn select_cyclic_rung(
    p: u64,
    min_r: u128,
    max_r: u128,
) -> Result<(Curve4, FieldTables, CertifiedOrder), String> {
    let mut setup = OpCounter::default();
    let tables = FieldTables::build(p, &mut setup);
    let mut best: Option<(Curve4, CertifiedOrder)> = None;
    for a in 1..p {
        let curve = Curve4::new_cyclic_x9(p, a)?;
        let (order, n_prim, n_sub, l_coeffs_low) = jacobi_sum_order_cyclic_x9(&curve, &tables)?;
        let factors = prime_factors_u128(n_prim);
        if let Some(&(r, _)) = factors
            .iter()
            .rev()
            .find(|&&(q, mult)| mult == 1 && q >= min_r && q <= max_r && !n_sub.is_multiple_of(q))
        {
            let cert = CertifiedOrder {
                p,
                order,
                cofactor: order / r,
                r,
                cyclic_split: Some((n_prim, n_sub)),
                l_coeffs_low,
            };
            if r >= (n_prim / 12) {
                return Ok((curve, tables, cert));
            }
            if best.as_ref().is_none_or(|(_, b)| r > b.r) {
                best = Some((curve, cert));
            }
        }
    }
    if let Some((curve, cert)) = best {
        Ok((curve, tables, cert))
    } else {
        Err(format!(
            "no cyclic curve found at p={p} in [{min_r}, {max_r}]"
        ))
    }
}

/// Deterministically select an irreducible general monic nonic `y^2 = f_9(x)` over `F_p`
/// with certified exact `#J(C_4)(F_p)` and prime subgroup `r | #J` (`gcd(h, r) == 1`, `min_r <= r <= max_r`).
pub fn select_general_nonic_rung(
    p: u64,
    seed_base: u64,
    min_r: u128,
    max_r: u128,
) -> Result<(Curve4, FieldTables, CertifiedOrder), String> {
    let mut setup = OpCounter::default();
    let tables = FieldTables::build(p, &mut setup);
    for attempt in 0..512u64 {
        let mut rng =
            Rng64::new(seed_base.wrapping_add(attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15)) ^ p);
        let mut coeffs = [0u64; 10];
        for c in coeffs.iter_mut().take(9) {
            *c = rng.gen_range_u64(p);
        }
        coeffs[9] = 1;
        // Ensure dense non-cyclic structure (at least 4 non-zero middle coefficients):
        if coeffs[1..9].iter().filter(|&&c| c != 0).count() < 4 {
            continue;
        }
        let Ok(curve) = Curve4::new(p, &coeffs) else {
            continue;
        };
        if !is_monic_nonic_irreducible(&curve) {
            continue;
        }
        let Ok((order, l_coeffs_low)) =
            exact_order_general_nonic(&curve, &tables, seed_base ^ attempt)
        else {
            continue;
        };
        let factors = prime_factors_u128(order);
        if let Some(&(r, _)) = factors
            .iter()
            .rev()
            .find(|&&(q, mult)| mult == 1 && q >= min_r && q <= max_r)
        {
            return Ok((
                curve,
                tables,
                CertifiedOrder {
                    p,
                    order,
                    cofactor: order / r,
                    r,
                    cyclic_split: None,
                    l_coeffs_low,
                },
            ));
        }
    }
    Err(format!(
        "no general nonic curve found at p={p} in [{min_r}, {max_r}]"
    ))
}
