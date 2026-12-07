//! Exact certified Jacobian group-order (`u128`) calculators for Genus 5 (`g = 5`):
//! 1. Exact Jacobi-sum cyclotomic norm in `Z[zeta_{11}]` (`i128`, zero floating point) for
//!    `C_5 : y^2 = x^{11} + a` over `p == 1 (mod 22)`.
//! 2. Exact `L`-polynomial (`N_1, N_2`) + Hasse-Weil window certification for general monic
//!    degree-11 hyperelliptic curves `C_5 : y^2 = f_{11}(x)`.
//!
//! Note: Group-order calculation runs strictly in benchmark/test instance generation;
//! coordinate-only HECDLP `solve(curve, d1, d2, r, seed)` receives `(curve, d1, d2, r, seed)`
//! and NEVER sees the planted scalar `d`.

use std::collections::HashMap;

use crate::curve::{Div5, HyperCurve5};
use crate::field::{
    is_prime_u128, largest_prime_subgroup, pow_mod_u64_uncounted, FieldTables, OpCounter,
    SplitMix64,
};
use crate::poly::Poly;

/// Certified HECDLP challenge instance on `Jac(C_5)(F_p)`.
/// `secret_d` is private to the harness/verifier check and is NEVER passed to any `solve(...)`.
#[derive(Clone, Debug)]
pub struct CertifiedInstance {
    pub curve: HyperCurve5,
    pub family: &'static str,
    pub order: u128,
    pub cofactor: u128,
    pub r: u128,
    pub d1: Div5,
    pub d2: Div5,
    pub secret_d: u128,
}

// ── 1. Exact Jacobi-Sum Order in Z[zeta_{11}] for y^2 = x^{11} + a (p = 1 mod 22) ──

/// Multiply two elements of `Z[zeta_{11}]` represented in the power basis `[1, zeta, ..., zeta^9]`
/// modulo `Phi_{11}(zeta) = 1 + zeta + ... + zeta^{10} = 0`.
fn cyc11_mul(a: &[i128; 10], b: &[i128; 10]) -> [i128; 10] {
    let mut raw = [0i128; 19];
    for i in 0..10 {
        if a[i] == 0 {
            continue;
        }
        for j in 0..10 {
            raw[i + j] += a[i] * b[j];
        }
    }
    // Fold powers >= 11 using zeta^{11} = 1, then reduce zeta^{10} = -(1 + zeta + ... + zeta^9).
    let mut mod11 = [0i128; 11];
    for (k, &v) in raw.iter().enumerate() {
        mod11[k % 11] += v;
    }
    let c10 = mod11[10];
    let mut out = [0i128; 10];
    for i in 0..10 {
        out[i] = mod11[i] - c10;
    }
    out
}

fn primitive_root_mod_p(p: u64) -> u64 {
    let mut m = p - 1;
    let mut pf = Vec::new();
    let mut d = 2u64;
    while d * d <= m {
        if m.is_multiple_of(d) {
            pf.push(d);
            while m.is_multiple_of(d) {
                m /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if m > 1 {
        pf.push(m);
    }
    'cand: for g in 2..p {
        for &q in &pf {
            if pow_mod_u64_uncounted(g, (p - 1) / q, p) == 1 {
                continue 'cand;
            }
        }
        return g;
    }
    unreachable!("every prime p >= 3 has a primitive root")
}

/// Compute `#J(C_5)(F_p)` for `C_5 : y^2 = x^{11} + a` over `p == 1 (mod 22)` via the exact
/// cyclotomic norm `N_{Q(zeta_{11})/Q}(1 - alpha_1)` of the Jacobi sum `alpha_1 = -phi(a) chi(a) J(phi, chi)`,
/// and certify `[order] D == 0` on 32 random divisors on `Jac(C_5)(F_p)`.
pub fn jacobi_sum_order_g5(curve: &HyperCurve5) -> Result<u128, String> {
    let p = curve.p;
    if !(p - 1).is_multiple_of(22) {
        return Err(format!(
            "Jacobi-sum x^11 + a requires p == 1 (mod 22), got p = {p}"
        ));
    }
    if curve.f.c[1..11].iter().any(|&c| c != 0) || curve.f.c[11] != 1 || curve.f.c[0] == 0 {
        return Err("Curve is not of the form y^2 = x^{11} + a".into());
    }
    let a_param = curve.f.c[0];
    let g = primitive_root_mod_p(p);

    // Build discrete log mod 11 and quadratic character from generator powers.
    let mut dlog11 = vec![0u8; p as usize];
    let mut phi = vec![0i8; p as usize];
    let mut cur = 1u64;
    for k in 0..(p - 1) {
        dlog11[cur as usize] = (k % 11) as u8;
        phi[cur as usize] = if k % 2 == 0 { 1 } else { -1 };
        cur = (cur * g) % p;
    }

    // J(phi, chi) = sum_{z = 1}^{p - 1} phi(1 - z) chi(z) in Z[zeta_{11}]
    let mut j_hist = [0i128; 11];
    for z in 1..p {
        let one_minus_z = if z <= 1 { 1 - z } else { p + 1 - z };
        let ch2 = i128::from(phi[one_minus_z as usize]);
        if ch2 != 0 {
            j_hist[dlog11[z as usize] as usize] += ch2;
        }
    }

    // alpha_1 = -phi(a) * chi(a) * J(phi, chi)
    let sign_a = -i128::from(phi[a_param as usize]);
    let exp_a = dlog11[a_param as usize] as usize;
    let mut alpha11 = [0i128; 11];
    for m in 0..11 {
        alpha11[(m + exp_a) % 11] += sign_a * j_hist[m];
    }

    // Verify Weil absolute value |alpha_1|^2 = alpha_1 * sigma_{10}(alpha_1) == p in Z[zeta_{11}].
    let reduce11 = |v: &[i128; 11]| -> [i128; 10] {
        let mut r = [0i128; 10];
        for i in 0..10 {
            r[i] = v[i] - v[10];
        }
        r
    };
    let mut alpha_bar11 = [0i128; 11];
    for m in 0..11 {
        alpha_bar11[(11 - m) % 11] += alpha11[m];
    }
    let norm_sq = cyc11_mul(&reduce11(&alpha11), &reduce11(&alpha_bar11));
    if norm_sq[0] != i128::from(p) || norm_sq[1..10].iter().any(|&x| x != 0) {
        return Err("Weil |alpha_1|^2 == p check failed".into());
    }

    // beta = 1 - alpha_1
    let mut beta11 = [0i128; 11];
    beta11[0] = 1 - alpha11[0];
    for m in 1..11 {
        beta11[m] = -alpha11[m];
    }

    // #J(C_5)(F_p) = prod_{k = 1}^{10} sigma_k(1 - alpha_1)
    let mut acc = [0i128; 10];
    acc[0] = 1;
    for k in 1..=10usize {
        let mut conj11 = [0i128; 11];
        for m in 0..11 {
            conj11[(m * k) % 11] += beta11[m];
        }
        acc = cyc11_mul(&acc, &reduce11(&conj11));
    }
    if acc[1..10].iter().any(|&x| x != 0) || acc[0] <= 0 {
        return Err("Cyclotomic norm did not land in Z_{>0}".into());
    }
    let order = acc[0] as u128;
    certify_order_on_random_divisors(curve, order, 0x51A7_C0DE ^ u64::from(p as u32))?;
    Ok(order)
}

// ── 2. Exact Point Counting (N_1, N_2) + Hasse-Weil Window Order for General C_5 ──

/// Count `#C_5(F_p)` including the single point at infinity (`deg f_{11} = 11` odd).
pub fn count_curve_points_fp(curve: &HyperCurve5) -> u64 {
    let p = curve.p;
    let tab = FieldTables::new(p);
    let mut ops = OpCounter::default();
    let mut n = 1u64;
    for x in 0..p {
        let y2 = curve.f.eval(x, p, &mut ops);
        if y2 == 0 {
            n += 1;
        } else if tab.chi[y2 as usize] == 1 {
            n += 2;
        }
    }
    n
}

/// Count `#C_5(F_{p^2})` via quadratic extension `F_p[sqrt(nu)]` norm evaluation, using
/// conjugate symmetry `b <-> p - b` (`O(p^2 / 2)` Horner evaluations).
pub fn count_curve_points_fp2(curve: &HyperCurve5) -> u64 {
    let p = curve.p;
    let tab = FieldTables::new(p);
    let nu = (2..p)
        .find(|&z| tab.chi[z as usize] == -1)
        .expect("non-residue exists");
    let f = &curve.f;
    let mut n = 1u64;
    for a in 0..p {
        for b in 0..=((p - 1) / 2) {
            let nu_b = (nu * b) % p;
            let (mut ra, mut rb) = (0u64, 0u64);
            for i in (0..f.n).rev() {
                let na = (ra * a + rb * nu_b + f.c[i]) % p;
                let nb = (ra * b + rb * a) % p;
                ra = na;
                rb = nb;
            }
            let mult = if b == 0 { 1 } else { 2 };
            if ra == 0 && rb == 0 {
                n += mult;
            } else {
                // y^2 in F_{p^2}^* iff N_{F_{p^2}/F_p}(ra + rb sqrt(nu)) = ra^2 - nu*rb^2 is a square in F_p^*
                let ra2 = (ra * ra) % p;
                let nrb2 = (nu * ((rb * rb) % p)) % p;
                let norm = if ra2 >= nrb2 {
                    ra2 - nrb2
                } else {
                    ra2 + p - nrb2
                };
                if tab.chi[norm as usize] == 1 {
                    n += 2 * mult;
                }
            }
        }
    }
    n
}

/// Rabin irreducibility test for monic `f_{11}(x)` of prime degree `11`:
/// `f_{11}` is irreducible over `F_p` iff `gcd(x^p - x, f_{11}) == 1` and `x^{p^{11}} == x (mod f_{11})`.
/// When `f_{11}` is irreducible, `#J(C_5)(F_p)[2] = {0}`, so `#J(C_5)(F_p)` is strictly odd!
pub fn is_f11_irreducible(curve: &HyperCurve5) -> bool {
    let p = curve.p;
    let f = &curve.f;
    let mut ops = OpCounter::default();
    let pow_p_mod_f = |base_in: &Poly, ops: &mut OpCounter| -> Poly {
        let mut acc = Poly::constant(1, p);
        let mut b = *base_in;
        let mut e = p;
        while e > 0 {
            if (e & 1) == 1 {
                acc = acc.mul(&b, p, ops).rem(f, p, ops);
            }
            e >>= 1;
            if e > 0 {
                b = b.sqr(p, ops).rem(f, p, ops);
            }
        }
        acc
    };
    let x = Poly::x_minus(0, p);
    let xp = pow_p_mod_f(&x, &mut ops);
    let diff1 = xp.sub(&x, p, &mut ops);
    if diff1.is_zero() || f.gcd_monic(&diff1, p, &mut ops).deg() != 0 {
        return false;
    }
    let mut cur = xp;
    for _ in 2..=11 {
        cur = pow_p_mod_f(&cur, &mut ops);
    }
    cur == x
}

/// Count `#C_5(F_{p^3})` for small primes (`p <= 97`) using an irreducible cubic `T^3 + a1*T + a0`
/// over `F_p` and the odd-degree norm identity `chi_{F_{p^3}}(beta) == chi_p(N_{F_{p^3}/F_p}(beta))`.
pub fn count_curve_points_fp3(curve: &HyperCurve5) -> u64 {
    let p = curve.p;
    let tab = FieldTables::new(p);
    // Find first monic cubic T^3 + a1*T + a0 with no root in F_p (hence irreducible over F_p).
    let (mut a1, mut a0) = (1u64, 1u64);
    'search: for c1 in 1..p {
        for c0 in 1..p {
            if (0..p).all(|t| !((t * t % p + c1) * t + c0).is_multiple_of(p)) {
                a1 = c1;
                a0 = c0;
                break 'search;
            }
        }
    }
    let neg_a1 = p - a1;
    let neg_a0 = p - a0;

    // Multiply two elements in F_p[T]/(T^3 - neg_a1*T - neg_a0).
    let mul3 = |x: [u64; 3], y: [u64; 3]| -> [u64; 3] {
        let d0 = x[0] * y[0];
        let d1 = x[0] * y[1] + x[1] * y[0];
        let d2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0];
        let d3 = (x[1] * y[2] + x[2] * y[1]) % p;
        let d4 = (x[2] * y[2]) % p;
        // T^4 = neg_a1 * T^2 + neg_a0 * T; T^3 = neg_a1 * T + neg_a0
        let r0 = (d0 + d3 * neg_a0) % p;
        let r1 = (d1 + d3 * neg_a1 + d4 * neg_a0) % p;
        let r2 = (d2 + d4 * neg_a1) % p;
        [r0, r1, r2]
    };

    // Norm N(b0 + b1*T + b2*T^2) = det([b, b*T, b*T^2]) mod p
    let norm3 = |b: [u64; 3]| -> u64 {
        let col0 = b;
        let col1 = [(b[2] * neg_a0) % p, (b[0] + b[2] * neg_a1) % p, b[1]];
        let col2 = [
            (col1[2] * neg_a0) % p,
            (col1[0] + col1[2] * neg_a1) % p,
            col1[1],
        ];
        let m00 = col0[0];
        let m10 = col0[1];
        let m20 = col0[2];
        let det1 = (col1[1] * col2[2] + p * p - col1[2] * col2[1]) % p;
        let det2 = (col1[0] * col2[2] + p * p - col1[2] * col2[0]) % p;
        let det3 = (col1[0] * col2[1] + p * p - col1[1] * col2[0]) % p;
        (m00 * det1 + p * p - (m10 * det2) % p + m20 * det3) % p
    };

    let f = &curve.f;
    let mut n = 1u64;
    for u0 in 0..p {
        for u1 in 0..p {
            for u2 in 0..p {
                let x = [u0, u1, u2];
                let mut acc = [0u64, 0, 0];
                for i in (0..f.n).rev() {
                    acc = mul3(acc, x);
                    acc[0] = (acc[0] + f.c[i]) % p;
                }
                if acc == [0, 0, 0] {
                    n += 1;
                } else {
                    let nm = norm3(acc);
                    if tab.chi[nm as usize] == 1 {
                        n += 2;
                    }
                }
            }
        }
    }
    n
}

/// Exact `#J(C_5)(F_p)` for a general genus-5 hyperelliptic curve `C_5 : y^2 = f_{11}(x)`
/// (instance setup only), certified against 32 independent random divisors.
pub fn general_order_g5(curve: &HyperCurve5, seed: u64) -> Result<u128, String> {
    let p = i128::from(curve.p);
    let n1 = i128::from(count_curve_points_fp(curve));
    let n2 = i128::from(count_curve_points_fp2(curve));
    let s1 = n1 - p - 1;
    let s2 = n2 - p * p - 1;
    let c1 = s1;
    let num2 = s1 * c1 + s2;
    if num2 % 2 != 0 {
        return Err("Newton identity integrality failed at k = 2".into());
    }
    let c2 = num2 / 2;

    let pf = curve.p as f64;
    let sp = pf.sqrt();
    let w3 = (120.0 * pf * sp).ceil() as i128 + 1;
    let w4 = (210.0 * pf * pf).ceil() as i128 + 1;
    let w5 = (252.0 * pf * pf * sp).ceil() as i128 + 1;

    // For small primes (p <= 97), also include exact N_3 so even high-rank non-cyclic CM curves
    // have a tiny Hasse-Weil interval containing a unique group-exponent multiple!
    let (center, bound) = if curve.p <= 97 {
        let n3 = i128::from(count_curve_points_fp3(curve));
        let s3 = n3 - p.pow(3) - 1;
        let num3 = s1 * c2 + s2 * c1 + s3;
        if num3 % 3 != 0 {
            return Err("Newton identity integrality failed at k = 3".into());
        }
        let c3 = num3 / 3;
        let ctr = (1 + p.pow(5)) + c1 * (1 + p.pow(4)) + c2 * (1 + p.pow(3)) + c3 * (1 + p * p);
        let bnd = w4 * (1 + p) + w5 + 4;
        (ctr, bnd)
    } else {
        let ctr = (1 + p.pow(5)) + c1 * (1 + p.pow(4)) + c2 * (1 + p.pow(3));
        let bnd = w3 * (1 + p * p) + w4 * (1 + p) + w5 + 4;
        (ctr, bnd)
    };
    let weil_lo = (((sp - 1.0).powi(10)) * (1.0 - 1e-9)).floor().max(1.0) as i128;
    let weil_hi = (((sp + 1.0).powi(10)) * (1.0 + 1e-9)).ceil() as i128;

    let mut lo = (center - bound).max(weil_lo).max(1) as u128;
    let hi = (center + bound).min(weil_hi) as u128;
    if hi < lo {
        return Err("Empty Hasse-Weil order interval".into());
    }

    let odd_only = is_f11_irreducible(curve);
    let stride: u128 = if odd_only {
        if lo.is_multiple_of(2) {
            lo += 1;
        }
        2
    } else {
        1
    };
    let n_steps = (hi - lo) / stride + 1;
    let m = ((n_steps as f64).sqrt().ceil() as u64).max(1);

    let mut rng = SplitMix64::new(seed ^ 0xA5A5_5A5A_1234_5678);
    let mut cands: Vec<u128> = Vec::new();
    let mut found_probe = false;

    for _ in 0..12 {
        let d0 = curve.random_divisor_uncounted(&mut rng);
        if d0.is_identity() {
            continue;
        }
        let step_div = if stride == 2 {
            curve.scalar_mul_uncounted(&d0, 2)
        } else {
            d0
        };
        let mut baby: HashMap<Div5, u64> = HashMap::with_capacity(m as usize + 2);
        let mut cur = Div5::IDENTITY;
        let mut small_order = false;
        let mut ops = OpCounter::default();
        for j in 0..=m {
            if j > 0 && cur.is_identity() {
                small_order = true;
                break;
            }
            baby.insert(cur, j);
            cur = curve.add(&cur, &step_div, &mut ops);
        }
        if small_order {
            continue;
        }
        // Check lo + (i*m + j)*stride: we want [lo]d0 + [i*m + j]step_div == 0
        // <=> [j]step_div == -([lo]d0 + [i*m]step_div)
        let giant_step = curve.scalar_mul_uncounted(&step_div, u128::from(m));
        let mut acc = curve.scalar_mul_uncounted(&d0, lo);
        let max_i = (n_steps / u128::from(m)) + 1;
        for i in 0..=max_i {
            let target = curve.neg_uncounted(&acc);
            if let Some(&j) = baby.get(&target) {
                let idx = i * u128::from(m) + u128::from(j);
                if idx < n_steps {
                    let cand = lo + idx * stride;
                    if curve.scalar_mul_uncounted(&d0, cand).is_identity() {
                        cands.push(cand);
                    }
                }
            }
            acc = curve.add(&acc, &giant_step, &mut ops);
        }
        found_probe = true;
        break;
    }

    if !found_probe {
        return Err("Failed to find non-small-order probe divisor".into());
    }
    cands.sort_unstable();
    cands.dedup();
    let probes: Vec<Div5> = (0..32)
        .map(|_| curve.random_divisor_uncounted(&mut rng))
        .collect();
    cands.retain(|&n| {
        probes
            .iter()
            .all(|d| curve.scalar_mul_uncounted(d, n).is_identity())
    });
    match cands.as_slice() {
        [unique] => Ok(*unique),
        [] => Err("No candidate survived 32-divisor order certification".into()),
        many => Err(format!(
            "Ambiguous order candidates survived ({} candidates)",
            many.len()
        )),
    }
}

pub fn certify_order_on_random_divisors(
    curve: &HyperCurve5,
    order: u128,
    seed: u64,
) -> Result<(), String> {
    let mut rng = SplitMix64::new(seed);
    for _ in 0..32 {
        let d = curve.random_divisor_uncounted(&mut rng);
        if !curve.scalar_mul_uncounted(&d, order).is_identity() {
            return Err(format!("[{order}] D != 0 on Jac(C_5)(F_{})", curve.p));
        }
    }
    Ok(())
}

/// Build a certified HECDLP challenge `(d1, d2 = [secret_d] d1)` in a prime-order-`r` subgroup
/// of `Jac(C_5)(F_p)` given the certified Jacobian order `#J(C_5)(F_p)`.
pub fn make_challenge_from_order(
    curve: HyperCurve5,
    family: &'static str,
    order: u128,
    min_r: u128,
    target_seed: u64,
) -> Result<CertifiedInstance, String> {
    let (cofactor, r) = largest_prime_subgroup(order);
    if r < min_r || !is_prime_u128(r) {
        return Err(format!(
            "Largest prime subgroup r = {r} below min_r = {min_r}"
        ));
    }
    // Require gcd(cofactor, r) == 1 so projection onto the order-r prime subgroup is canonical.
    if cofactor.is_multiple_of(r) {
        return Err(format!("Repeated prime factor r^2 | #J (r = {r})"));
    }
    let mut rng = SplitMix64::new(target_seed ^ 0xCAFE_BABE_9876_5432);
    let mut d1 = Div5::IDENTITY;
    for _ in 0..64 {
        let raw = curve.random_divisor_uncounted(&mut rng);
        let cand = curve.scalar_mul_uncounted(&raw, cofactor);
        if !cand.is_identity() && curve.scalar_mul_uncounted(&cand, r).is_identity() {
            d1 = cand;
            break;
        }
    }
    if d1.is_identity() {
        return Err("Could not sample generator d1 of prime order r".into());
    }
    let secret_d = rng.gen_nonzero_mod_r(r);
    let d2 = curve.scalar_mul_uncounted(&d1, secret_d);
    Ok(CertifiedInstance {
        curve,
        family,
        order,
        cofactor,
        r,
        d1,
        d2,
        secret_d,
    })
}

/// Deterministically select the smooth curve `y^2 = x^{11} + a` across the `<= 22` twist classes
/// (`a = 1..=min(p - 1, 44)`) over `p == 1 (mod 22)` maximizing the certified prime subgroup
/// order `r | #J(C_5)(F_p)` (`r >= min_r`, `r^2 !| #J`, `#FB >= 0.4 * p`).
pub fn find_jacobi_curve_with_order(p: u64, min_r: u128) -> Result<(HyperCurve5, u128), String> {
    let min_places = ((p as usize) * 2) / 5;
    let max_a = (p - 1).min(44);
    let mut best: Option<(HyperCurve5, u128, u128)> = None;
    for a in 1..=max_a {
        let Ok(curve) = HyperCurve5::new_x11_plus_a(p, a) else {
            continue;
        };
        if curve.degree1_places().len() < min_places {
            continue;
        }
        let order = jacobi_sum_order_g5(&curve)?;
        let (h, r) = largest_prime_subgroup(order);
        if r >= min_r && !h.is_multiple_of(r) && best.as_ref().is_none_or(|b| r > b.2) {
            best = Some((curve, order, r));
        }
    }
    best.map(|(c, ord, _)| (c, ord))
        .ok_or_else(|| format!("No suitable x^11 + a curve found at p = {p}"))
}

/// Deterministically select a general monic irreducible curve `y^2 = f_{11}(x)` over `F_p`
/// with certified `#J(C_5)(F_p)`, `#FB >= 0.4 * p`, and large prime subgroup `r >= max(min_r, #J / 8192)`.
pub fn find_general_curve_with_order(
    p: u64,
    curve_seed: u64,
    min_r: u128,
) -> Result<(HyperCurve5, u128), String> {
    let min_places = ((p as usize) * 2) / 5;
    let mut rng = SplitMix64::new(curve_seed ^ (p.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    for attempt in 0..256u64 {
        let mut coeffs = [0u64; 12];
        for c in coeffs.iter_mut().take(11) {
            *c = rng.gen_range_u64(p);
        }
        coeffs[11] = 1;
        if coeffs[1] == 0 {
            coeffs[1] = 1;
        }
        if coeffs[2] == 0 {
            coeffs[2] = 2 % p;
        }
        let Ok(curve) = HyperCurve5::new(p, &coeffs) else {
            continue;
        };
        if curve.degree1_places().len() < min_places || !is_f11_irreducible(&curve) {
            continue;
        }
        let Ok(order) = general_order_g5(&curve, curve_seed.wrapping_add(attempt)) else {
            continue;
        };
        let (h, r) = largest_prime_subgroup(order);
        let floor_r = min_r.max(order / 8_192);
        if r >= floor_r && !h.is_multiple_of(r) {
            return Ok((curve, order));
        }
    }
    Err(format!("No suitable general f_11 curve found at p = {p}"))
}
