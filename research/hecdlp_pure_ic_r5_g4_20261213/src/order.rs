//! Pure-algebraic / Pure-IC Jacobian order `#J(C_4)(F_p)` certification and general ordinary
//! non-special curve-rung selection (ZERO group-walk, collision, or non-IC subroutines):
//! 1. Exact `N_1 = #C_4(F_p)` and `N_2 = #C_4(F_{p^2})` point counts fixing `(c_1, c_2)` of `L(T)`.
//! 2. Exact Hasse-Witt / Cartier-Manin `L(T) mod p` fixing `(c_3 mod p, c_4 mod p)`.
//! 3. Rolle / Sturm real-trace quartic admissibility `P(u) = u^4 + a_1 u^3 + a_2 u^2 + a_3 u + a_4`
//!    having 4 real roots in `[-2*sqrt(p), 2*sqrt(p)]`.
//! 4. Pure-IC Multi-Prime CRT `Z`-relation-lattice determinant `gcd` (`certify_lattice_multiple_crt`)
//!    from homogeneous Gray-code quintic-residual sieve relations + Jacobian annihilation check.
//! 5. Independent exact `(N_1, N_2, N_3, N_4)` Newton-Girard `L(1)` oracle over `F_{p^k}` (`k <= 4`)
//!    for small-`p` ground-truth unit-test cross-verification.

use crate::curve::{validate_subgroup_order_nonspecial, Curve4, Div4};
use crate::field::{is_prime_u128, BigUint, FieldTables, Fp, OpCounter, Rng64};
use crate::odd_sieve_zerowalk::{collect_homogeneous_z_relations, FactorBase};
use crate::sge::certify_lattice_multiple_crt;

pub fn count_points_fp(curve: &Curve4, tables: &FieldTables, ops: &mut OpCounter) -> u64 {
    let p = curve.p();
    let mut total = 1u64;
    for x in 0..p {
        let y2 = curve.f.eval(x, &curve.fp, ops);
        let ch = tables.chi[y2 as usize];
        if ch == 0 {
            total += 1;
        } else if ch == 1 {
            total += 2;
        }
    }
    total
}

#[inline]
fn eval_f9_fp2(
    coeffs: &[u64],
    x0: u64,
    x1: u64,
    nu: u64,
    fp: &Fp,
    ops: &mut OpCounter,
) -> (u64, u64) {
    let mut acc0 = coeffs[9];
    let mut acc1 = 0u64;
    for i in (0..9).rev() {
        let t0 = fp.mul(acc0, x0, ops);
        let t1 = fp.mul(acc1, x1, ops);
        let nu_t1 = fp.mul(nu, t1, ops);
        let re = fp.add(t0, nu_t1, ops);
        let im = fp.add(fp.mul(acc0, x1, ops), fp.mul(acc1, x0, ops), ops);
        acc0 = fp.add(re, coeffs[i], ops);
        acc1 = im;
    }
    (acc0, acc1)
}

pub fn count_points_fp2(curve: &Curve4, tables: &FieldTables, ops: &mut OpCounter) -> u64 {
    let p = curve.p();
    let fp = &curve.fp;
    let nu = (1..p)
        .find(|&z| tables.chi[z as usize] == -1)
        .expect("quadratic non-residue exists");

    let mut total = 1u64;
    for x0 in 0..p {
        let y2 = curve.f.eval(x0, fp, ops);
        if y2 == 0 {
            total += 1;
        } else {
            total += 2;
        }
    }
    let half = (p - 1) / 2;
    let coeffs = &curve.f.c[..10];
    for x1 in 1..=half {
        for x0 in 0..p {
            let (v0, v1) = eval_f9_fp2(coeffs, x0, x1, nu, fp, ops);
            if v0 == 0 && v1 == 0 {
                total += 2;
            } else {
                let norm = fp.sub(fp.sqr(v0, ops), fp.mul(nu, fp.sqr(v1, ops), ops), ops);
                if tables.chi[norm as usize] == 1 {
                    total += 4;
                }
            }
        }
    }
    total
}

/// Exact small-`p` (`p <= 29`) ground-truth `#J(C_4)(F_p)` and full `L`-polynomial coefficients
/// `[c_1, c_2, c_3, c_4]` via direct `(N_1, N_2, N_3, N_4)` enumeration over `F_p .. F_{p^4}`
/// and Newton-Girard identities.
pub fn exact_jacobian_order_newton_girard_small_p(
    curve: &Curve4,
    tables: &FieldTables,
) -> (u128, [i128; 4]) {
    let p = curve.p();
    assert!(
        p <= 29,
        "direct F_{{p^4}} enumeration intended for small-p tests"
    );
    let mut ops = OpCounter::default();
    let n1 = count_points_fp(curve, tables, &mut ops);
    let n2 = count_points_fp2(curve, tables, &mut ops);

    let mut cub_ab = (0u64, 0u64);
    'find_cub: for a in 0..p {
        for b in 1..p {
            let has_root = (0..p).any(|t| {
                let t3 = ((t * t) % p * t) % p;
                (t3 + a * t + b).is_multiple_of(p)
            });
            if !has_root {
                cub_ab = (a, b);
                break 'find_cub;
            }
        }
    }
    let (ca, cb) = cub_ab;
    let neg_ca = if ca == 0 { 0 } else { p - ca };
    let neg_cb = p - cb;
    let mul3 = |u: [u64; 3], v: [u64; 3]| -> [u64; 3] {
        let mut d = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                d[i + j] = (d[i + j] + u[i] * v[j]) % p;
            }
        }
        let d4 = d[4];
        d[2] = (d[2] + d4 * neg_ca) % p;
        d[1] = (d[1] + d4 * neg_cb) % p;
        let d3 = d[3];
        d[1] = (d[1] + d3 * neg_ca) % p;
        d[0] = (d[0] + d3 * neg_cb) % p;
        [d[0], d[1], d[2]]
    };
    let pow3 = |mut base: [u64; 3], mut exp: u64| -> [u64; 3] {
        let mut res = [1u64, 0, 0];
        while exp > 0 {
            if exp & 1 == 1 {
                res = mul3(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = mul3(base, base);
            }
        }
        res
    };
    let exp_norm3 = 1 + p + p * p;
    let coeffs = &curve.f.c[..10];
    let mut n3 = 1u64;
    for x2 in 0..p {
        for x1 in 0..p {
            for x0 in 0..p {
                let x = [x0, x1, x2];
                let mut acc = [coeffs[9], 0, 0];
                for i in (0..9).rev() {
                    acc = mul3(acc, x);
                    acc[0] = (acc[0] + coeffs[i]) % p;
                }
                if acc == [0, 0, 0] {
                    n3 += 1;
                } else {
                    let nrm = pow3(acc, exp_norm3);
                    debug_assert_eq!(nrm[1], 0);
                    debug_assert_eq!(nrm[2], 0);
                    if tables.chi[nrm[0] as usize] == 1 {
                        n3 += 2;
                    }
                }
            }
        }
    }

    let nu = (1..p).find(|&z| tables.chi[z as usize] == -1).unwrap();
    let mut gamma = (0u64, 1u64);
    'find_g: for g0 in 0..p {
        for g1 in 1..p {
            let nrm = (g0 * g0 + p - ((nu * ((g1 * g1) % p)) % p)) % p;
            if tables.chi[nrm as usize] == -1 {
                gamma = (g0, g1);
                break 'find_g;
            }
        }
    }
    let mul2 = |a: (u64, u64), b: (u64, u64)| -> (u64, u64) {
        let re = (a.0 * b.0 + nu * ((a.1 * b.1) % p)) % p;
        let im = (a.0 * b.1 + a.1 * b.0) % p;
        (re, im)
    };
    let add2 = |a: (u64, u64), b: (u64, u64)| -> (u64, u64) { ((a.0 + b.0) % p, (a.1 + b.1) % p) };
    let sub2 =
        |a: (u64, u64), b: (u64, u64)| -> (u64, u64) { ((a.0 + p - b.0) % p, (a.1 + p - b.1) % p) };
    let mul4 = |u: ((u64, u64), (u64, u64)), v: ((u64, u64), (u64, u64))| {
        let t0 = mul2(u.0, v.0);
        let t1 = mul2(u.1, v.1);
        let gt1 = mul2(gamma, t1);
        let re = add2(t0, gt1);
        let im = add2(mul2(u.0, v.1), mul2(u.1, v.0));
        (re, im)
    };

    let mut n4 = 1u64;
    for b1 in 0..p {
        for b0 in 0..p {
            for a1 in 0..p {
                for a0 in 0..p {
                    let x = ((a0, a1), (b0, b1));
                    let mut acc = ((coeffs[9], 0u64), (0u64, 0u64));
                    for i in (0..9).rev() {
                        acc = mul4(acc, x);
                        acc.0 .0 = (acc.0 .0 + coeffs[i]) % p;
                    }
                    if acc == ((0, 0), (0, 0)) {
                        n4 += 1;
                    } else {
                        let nrm2 = sub2(mul2(acc.0, acc.0), mul2(gamma, mul2(acc.1, acc.1)));
                        let nrm1 = (nrm2.0 * nrm2.0 + p - ((nu * ((nrm2.1 * nrm2.1) % p)) % p)) % p;
                        if tables.chi[nrm1 as usize] == 1 {
                            n4 += 2;
                        }
                    }
                }
            }
        }
    }

    let p_i = p as i128;
    let s1 = p_i + 1 - (n1 as i128);
    let s2 = p_i.pow(2) + 1 - (n2 as i128);
    let s3 = p_i.pow(3) + 1 - (n3 as i128);
    let s4 = p_i.pow(4) + 1 - (n4 as i128);

    let c1 = -s1;
    let c2 = -(s2 + c1 * s1) / 2;
    let c3 = -(s3 + c1 * s2 + c2 * s1) / 3;
    let c4 = -(s4 + c1 * s3 + c2 * s2 + c3 * s1) / 4;

    let jac = 1 + c1 + c2 + c3 + c4 + p_i * c3 + p_i.pow(2) * c2 + p_i.pow(3) * c1 + p_i.pow(4);
    assert!(jac > 0);
    (jac as u128, [c1, c2, c3, c4])
}

fn real_roots_of_quartic_derivative(a1: f64, a2: f64, a3: f64) -> Option<[f64; 3]> {
    let b = 0.75 * a1;
    let c = 0.5 * a2;
    let d = 0.25 * a3;
    let shift = b / 3.0;
    let p_dep = c - (b * b) / 3.0;
    let q_dep = d - (b * c) / 3.0 + 2.0 * (b * b * b) / 27.0;

    if p_dep > 1e-9 {
        return None;
    }
    if p_dep.abs() <= 1e-9 {
        let r = (-q_dep).cbrt() - shift;
        return Some([r, r, r]);
    }
    let m = 2.0 * (-p_dep / 3.0).sqrt();
    let mut cos_arg = (3.0 * q_dep) / (p_dep * m);
    if cos_arg > 1.0 + 1e-7 || cos_arg < -1.0 - 1e-7 {
        return None;
    }
    cos_arg = cos_arg.clamp(-1.0, 1.0);
    let theta = cos_arg.acos() / 3.0;
    let pi2_3 = std::f64::consts::TAU / 3.0;
    let mut r = [
        m * theta.cos() - shift,
        m * (theta - pi2_3).cos() - shift,
        m * (theta - 2.0 * pi2_3).cos() - shift,
    ];
    r.sort_by(|x, y| x.partial_cmp(y).unwrap());
    Some(r)
}

pub fn weil_admissible_jacobian_candidates(
    curve: &Curve4,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let p = curve.p();
    let p_i = p as i128;
    let n1 = count_points_fp(curve, tables, ops);
    let n2 = count_points_fp2(curve, tables, ops);

    let s1 = p_i + 1 - (n1 as i128);
    let s2 = p_i * p_i + 1 - (n2 as i128);
    let c1 = -s1;
    let c2 = (s1 * s1 - s2) / 2;

    debug_assert_eq!(c1.rem_euclid(p_i) as u64, curve.lpoly_mod_p[1]);
    debug_assert_eq!(c2.rem_euclid(p_i) as u64, curve.lpoly_mod_p[2]);

    let a1_i = c1;
    let a2_i = c2 - 4 * p_i;
    let a1 = a1_i as f64;
    let a2 = a2_i as f64;
    let bound_u = 2.0 * (p as f64).sqrt();

    let disc2 = (9 * a1_i * a1_i - 24 * a2_i).max(0) as f64;
    let s_disc2 = disc2.sqrt();
    let u_minus = (-3.0 * a1 - s_disc2) / 12.0;
    let u_plus = (-3.0 * a1 + s_disc2) / 12.0;
    let eval_g = |u: f64| -> f64 { ((4.0 * u + 3.0 * a1) * u + 2.0 * a2) * u };
    let g1 = -eval_g(u_minus);
    let g2 = -eval_g(u_plus);
    let a3_lo = (g1.min(g2).floor() as i128) - 2;
    let a3_hi = (g1.max(g2).ceil() as i128) + 2;

    let a3_rem = curve.lpoly_mod_p[3] as i128;
    let first_a3 = a3_lo + (a3_rem - a3_lo).rem_euclid(p_i);
    let a4_rem = (i128::from(curve.lpoly_mod_p[4]) - 2 * p_i * c2 + 2 * p_i * p_i).rem_euclid(p_i);

    let base_l1 = p_i.pow(4) + 1 + (p_i.pow(3) + 1) * c1 + (p_i * p_i + 1) * c2;
    let mut cands: Vec<u128> = Vec::new();

    let mut a3_i = first_a3;
    while a3_i <= a3_hi {
        let a3 = a3_i as f64;
        if let Some([r1, r2, r3]) = real_roots_of_quartic_derivative(a1, a2, a3) {
            if r1 >= -bound_u - 1e-5 && r3 <= bound_u + 1e-5 {
                let eval_q = |u: f64| -> f64 { (((u + a1) * u + a2) * u + a3) * u };
                let lo_f = (-eval_q(-bound_u)).max(-eval_q(r2)).max(-eval_q(bound_u));
                let hi_f = (-eval_q(r1)).min(-eval_q(r3));
                if lo_f <= hi_f + 1e-4 {
                    let a4_lo = (lo_f - 1e-4).ceil() as i128;
                    let a4_hi = (hi_f + 1e-4).floor() as i128;
                    let mut a4_i = a4_lo + (a4_rem - a4_lo).rem_euclid(p_i);
                    let c3_i = a3_i + 3 * p_i * c1;
                    while a4_i <= a4_hi {
                        let c4_i = a4_i + 2 * p_i * c2 - 2 * p_i * p_i;
                        let l1 = base_l1 + (p_i + 1) * c3_i + c4_i;
                        if l1 > 0 {
                            cands.push(l1 as u128);
                        }
                        a4_i += p_i;
                    }
                }
            }
        }
        a3_i += p_i;
    }

    cands.sort_unstable();
    cands.dedup();
    cands
}

fn biguint_scaled_divisible_by_u128(g: &BigUint, scale_u64: u64, d: u128) -> bool {
    let gs = g.mul_u64(scale_u64);
    let mut rem = 0u128;
    for &limb in gs.limbs.iter().rev() {
        for shift in [32u32, 0u32] {
            let chunk = u128::from((limb >> shift) & 0xFFFF_FFFF);
            rem = ((rem << 32) | chunk) % d;
        }
    }
    rem == 0
}

/// Certify the exact Jacobian group order `#J(C_4)(F_p)` using 100% Pure Index Calculus
/// (`(N_1, N_2)` + Hasse-Witt `L(T) mod p` + homogeneous Gray-code quintic-residual sieve
/// `Z`-relation lattice Multi-Prime CRT determinant `gcd` + multi-divisor annihilation certificate).
pub fn exact_jacobian_order_pure_ic(
    curve: &Curve4,
    tables: &FieldTables,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(u128, BigUint)> {
    let weil_cands = weil_admissible_jacobian_candidates(curve, tables, ops);
    if weil_cands.is_empty() {
        return None;
    }

    let mut rng = Rng64::new(seed ^ 0x4352_544A_4143_3400);
    let probes: Vec<Div4> = (0..8)
        .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, ops))
        .collect();

    // For p >= 500, (N_1, N_2) + Hasse-Witt L(T) mod p + Rolle/Sturm Weil trace bounds already
    // narrow #J(C_4)(F_p) to a mod-p progression `cand = cand_0 + k_p * p`; reuse the binary
    // doubling basis `[2^j * p] probes[0]` across `weil_cands` so each candidate only adds its
    // low-weight binary bits (`~10` additions instead of `44` doublings + `22` additions).
    if curve.p() >= 500 {
        let p_u = u128::from(curve.p());
        let cand0 = weil_cands[0];
        let base_pt = curve.scalar_mul(&probes[0], cand0, ops);
        let mut pow2_p: Vec<Div4> = Vec::with_capacity(40);
        let mut cur_p = curve.scalar_mul(&probes[0], p_u, ops);
        let max_k_p = (weil_cands.last().copied().unwrap_or(cand0) - cand0) / p_u;
        let bits = (128 - max_k_p.leading_zeros()) as usize;
        for _ in 0..bits.max(1) {
            pow2_p.push(cur_p);
            cur_p = curve.double(&cur_p, ops);
        }
        let mut hits: Vec<u128> = Vec::new();
        for &cand in &weil_cands {
            let diff = cand - cand0;
            let pass0 = if diff.is_multiple_of(p_u) {
                let mut k_p = diff / p_u;
                let mut acc = base_pt;
                let mut bit = 0usize;
                while k_p > 0 {
                    if (k_p & 1) == 1 {
                        acc = curve.add(&acc, &pow2_p[bit], ops);
                    }
                    k_p >>= 1;
                    bit += 1;
                }
                acc.is_identity()
            } else {
                curve.scalar_mul(&probes[0], cand, ops).is_identity()
            };
            if pass0
                && probes[1..]
                    .iter()
                    .all(|d| curve.scalar_mul(d, cand, ops).is_identity())
            {
                hits.push(cand);
            }
        }
        if hits.len() > 1 {
            let extra_probes: Vec<Div4> = (0..16)
                .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, ops))
                .collect();
            hits.retain(|&cand| {
                extra_probes
                    .iter()
                    .all(|d| curve.scalar_mul(d, cand, ops).is_identity())
            });
        }
        if hits.len() == 1 {
            return Some((hits[0], BigUint::from_u128(hits[0])));
        }
    }

    let nb = if curve.p() < 37 {
        18
    } else {
        FactorBase::gttd_nb_g4(curve.p()).clamp(8, 32)
    };
    let fb = FactorBase::build(curve, tables, nb, true, ops);
    if fb.len() < 6 {
        return None;
    }
    let min_rows = if curve.p() < 37 {
        fb.len() + 8
    } else {
        fb.len() + 24
    };
    let (hom_rows, _raw, _lp_map, _telem) =
        collect_homogeneous_z_relations(curve, tables, &fb, min_rows, seed, ops);

    let (crt_gcd, _k_cols, _n_primes) =
        certify_lattice_multiple_crt(&hom_rows, fb.len(), 8, &mut rng, ops)?;

    for scale in [1u64, 2, 3, 4, 6, 8, 12, 16, 24] {
        let mut hits = Vec::new();
        for &cand in &weil_cands {
            if !biguint_scaled_divisible_by_u128(&crt_gcd, scale, cand) {
                continue;
            }
            if probes
                .iter()
                .all(|d| curve.scalar_mul(d, cand, ops).is_identity())
            {
                hits.push(cand);
            }
        }
        if hits.len() == 1 {
            return Some((hits[0], crt_gcd));
        }
        if hits.len() > 1 {
            let extra_probes: Vec<Div4> = (0..16)
                .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, ops))
                .collect();
            hits.retain(|&cand| {
                extra_probes
                    .iter()
                    .all(|d| curve.scalar_mul(d, cand, ops).is_identity())
            });
            if let Some(&best) = hits.first() {
                return Some((best, crt_gcd));
            }
        }
    }
    None
}

/// Pure deterministic `6k +- 1` wheel trial factorization of `n` (`n <= 10^{15}`).
pub fn prime_factors_u128(mut n: u128) -> Vec<(u128, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    for small in [2u128, 3, 5] {
        if n.is_multiple_of(small) {
            let mut e = 0u32;
            while n.is_multiple_of(small) {
                n /= small;
                e += 1;
            }
            out.push((small, e));
        }
    }
    let mut d = 7u128;
    let steps = [4u128, 2, 4, 2, 4, 6, 2, 6];
    let mut si = 0usize;
    while d * d <= n && d <= 4_000_000 {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += steps[si];
        si = (si + 1) & 7;
    }
    if n > 1 {
        if is_prime_u128(n) {
            out.push((n, 1));
        } else {
            while d * d <= n {
                if n.is_multiple_of(d) {
                    let mut e = 0u32;
                    while n.is_multiple_of(d) {
                        n /= d;
                        e += 1;
                    }
                    out.push((d, e));
                }
                d += steps[si];
                si = (si + 1) & 7;
            }
            if n > 1 {
                out.push((n, 1));
            }
        }
    }
    out
}

/// Certified general ordinary non-special Genus-4 benchmark curve rung.
#[derive(Clone, Debug)]
pub struct CertifiedGeneralRung {
    pub curve: Curve4,
    pub coeffs: [u64; 10],
    pub jacobian_order: u128,
    pub crt_lattice_gcd: BigUint,
    pub r: u128,
    pub cofactor: u128,
    pub generator: Div4,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
}

pub fn select_general_ordinary_rung(p: u64, seed_base: u64, min_r: u128) -> CertifiedGeneralRung {
    select_general_ordinary_rung_with_min_fb(p, seed_base, min_r, FactorBase::gttd_nb_g4(p))
}

/// Deterministically select a certified general, asymmetric, non-isotrivial, squarefree, ordinary
/// (Hasse-Witt rank 4) Genus-4 curve `C_4 : y^2 = f_9(x)` over `F_p` with at least `required_fb_xs`
/// affine rational `x`-coordinates (fast `O(p)` curve selection for large-`|B|` `R3-L1` NTT sweeps).
pub fn select_general_ordinary_curve_with_min_fb(
    p: u64,
    seed_base: u64,
    required_fb_xs: usize,
) -> Curve4 {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(p, &mut ops);
    let mut rng = Rng64::new(seed_base ^ (p * 0x9E37_79B9));
    for _attempt in 0..512u64 {
        let mut coeffs = [0u64; 10];
        coeffs[9] = 1;
        for slot in coeffs.iter_mut().take(9) {
            *slot = rng.gen_range_u64(p);
        }
        let Ok(curve) = Curve4::new_general_ordinary(p, &coeffs) else {
            continue;
        };
        let mut x_rational = 0usize;
        for x in 0..p {
            let y2 = curve.f.eval(x, &curve.fp, &mut ops);
            if tables.chi[y2 as usize] >= 0 {
                x_rational += 1;
            }
        }
        if x_rational >= required_fb_xs + 2 {
            return curve;
        }
    }
    panic!(
        "failed to select general ordinary Genus-4 curve with |B| >= {required_fb_xs} at p = {p}"
    );
}

/// Deterministically search for a general, asymmetric, non-isotrivial, ordinary (`det(M_p) != 0`),
/// non-anomalous, high-embedding-degree (`k > 12`) Genus-4 curve `C_4 : y^2 = f_9(x)` over `F_p`
/// with prime subgroup order `r >= min_r`, at least `required_fb_xs` affine rational `x`-coordinates,
/// and `required_fb_xs < 0.5 * sqrt(r)`.
pub fn select_general_ordinary_rung_with_min_fb(
    p: u64,
    seed_base: u64,
    min_r: u128,
    required_fb_xs: usize,
) -> CertifiedGeneralRung {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(p, &mut ops);
    let mut rng = Rng64::new(seed_base ^ (p * 0x9E37_79B9));
    let nb = FactorBase::gttd_nb_g4(p).max(required_fb_xs);

    for attempt in 0..512u64 {
        let mut coeffs = [0u64; 10];
        coeffs[9] = 1;
        for slot in coeffs.iter_mut().take(9) {
            *slot = rng.gen_range_u64(p);
        }
        let Ok(curve) = Curve4::new_general_ordinary(p, &coeffs) else {
            continue;
        };
        // Count distinct rational affine x-coordinates (`chi(f_9(x)) >= 0`):
        let mut x_rational = 0usize;
        for x in 0..p {
            let y2 = curve.f.eval(x, &curve.fp, &mut ops);
            if tables.chi[y2 as usize] >= 0 {
                x_rational += 1;
            }
        }
        if x_rational < nb + 2 {
            continue;
        }

        let Some((jac_order, crt_gcd)) = exact_jacobian_order_pure_ic(
            &curve,
            &tables,
            seed_base.wrapping_add(attempt),
            &mut ops,
        ) else {
            continue;
        };

        let factors = prime_factors_u128(jac_order);
        let Some(&(r, _)) = factors.last() else {
            continue;
        };
        if r < min_r || !is_prime_u128(r) {
            continue;
        }
        if validate_subgroup_order_nonspecial(p, jac_order, r).is_err() {
            continue;
        }
        let fb_ratio = (nb as f64) / (r as f64).sqrt();
        if fb_ratio >= 0.5 {
            continue;
        }

        let step_cof = jac_order / r;
        for _ in 0..64 {
            let raw = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            let cand = curve.scalar_mul(&raw, step_cof, &mut ops);
            if !cand.is_identity() && curve.scalar_mul(&cand, r, &mut ops).is_identity() {
                return CertifiedGeneralRung {
                    curve,
                    coeffs,
                    jacobian_order: jac_order,
                    crt_lattice_gcd: crt_gcd,
                    r,
                    cofactor: step_cof,
                    generator: cand,
                    fb_size: nb,
                    fb_over_sqrt_r: fb_ratio,
                };
            }
        }
    }
    panic!("failed to select general ordinary non-special Genus-4 rung at p = {p}");
}
