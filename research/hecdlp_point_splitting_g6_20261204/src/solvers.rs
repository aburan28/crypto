//! Coordinate-only genus-6 Jacobian discrete-logarithm solvers:
//! - `Baseline-IC`: Cantor random walk + Pellet discriminant filter + `x^p mod u` + CZ (`0LP`).
//! - `Baseline-Rho`: Distinguished-point / cycle walk with negation and `zeta_13` orbit folding.
//! - `Lead G6-L1`: Frobenius `6x6` Berlekamp kernel + signed `Quad-1LP` / `Quad-2LP` gain graph.
//! - `Lead G6-L2`: Nagao Padé / Half-GCD approximants `A == B*v (mod u)` principal-divisor pencil.
//! - `Lead G6-L3`: Zero-group-op degree-7 function-pencil sieve + batch inversion + Vieta `2LP`.

use crate::curve::{Div6, HypCurve6};
use crate::field::{
    build_legendre_table, fp_add, fp_batch_invert, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub,
    r_add, r_inv, r_mul, r_neg, r_sub, OpCounter, Rng64,
};
use crate::linalg::{nullspace_sparse_mod_r, GainGraph2Lp};
use crate::poly::{
    berlekamp_quad_lp_split, lagrange_interp, pade_approximants_g6, split_completely_berlekamp_det,
    split_completely_pellet_cz, Poly, QuadSplit,
};
use std::collections::BTreeMap;
use std::time::Instant;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SolveOutcome {
    pub arm: &'static str,
    pub d_hat: u128,
    pub verified: bool,
    pub ops: OpCounter,
    pub trials: u64,
    pub prefilter_passes: u64,
    pub rel_0lp: u64,
    pub rel_1lp: u64,
    pub rel_2lp: u64,
    pub wall_us: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SplittingMicrobench {
    pub p: u64,
    pub n_candidates: u64,
    pub split_count: u64,
    pub pellet_passes: u64,
    pub pellet_false_positive_bps: u64, // basis points (e.g. 9972 = 99.72%)
    pub cz_fpm: u64,
    pub berlekamp_det_fpm: u64,
}

/// Validate coordinate-only inputs `(d1, d2)` on `Jac(C_6)` and handle trivial `0` / `1` cases.
/// Returns `Err(())` if either divisor is malformed, `d1 == 0`, `[r] d1 != 0`, or `[r] d2 != 0`.
#[allow(clippy::result_unit_err)]
pub fn validate_instance_inputs(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    ops: &mut OpCounter,
) -> Result<Option<u128>, ()> {
    if r <= 2 || !curve.is_valid_divisor(d1, ops) || !curve.is_valid_divisor(d2, ops) {
        return Err(());
    }
    if curve.is_zero(d1) {
        return Err(());
    }
    if !curve.is_zero(&curve.scalar_mul(r, d1, ops)) {
        return Err(());
    }
    if !curve.is_zero(&curve.scalar_mul(r, d2, ops)) {
        return Err(());
    }
    if curve.is_zero(d2) {
        return Ok(Some(0));
    }
    if d1 == d2 {
        return Ok(Some(1));
    }
    Ok(None)
}

struct JumpWalk {
    cur: Div6,
    alpha: u128,
    beta: u128,
    jumps: Vec<(Div6, u128, u128)>,
}

impl JumpWalk {
    fn new(
        curve: &HypCurve6,
        d1: &Div6,
        d2: &Div6,
        r: u128,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Self {
        let mut jumps = Vec::with_capacity(16);
        for _ in 0..16 {
            let ja = rng.nonzero_mod_r(r);
            let jb = rng.nonzero_mod_r(r);
            let ga = curve.scalar_mul(ja, d1, ops);
            let gb = curve.scalar_mul(jb, d2, ops);
            let j_div = curve.add(&ga, &gb, ops);
            jumps.push((j_div, ja, jb));
        }
        let a0 = rng.nonzero_mod_r(r);
        let b0 = rng.nonzero_mod_r(r);
        let c_a = curve.scalar_mul(a0, d1, ops);
        let c_b = curve.scalar_mul(b0, d2, ops);
        let cur = curve.add(&c_a, &c_b, ops);
        Self {
            cur,
            alpha: a0,
            beta: b0,
            jumps,
        }
    }

    #[inline]
    fn step(&mut self, curve: &HypCurve6, r: u128, rng: &mut Rng64, ops: &mut OpCounter) {
        let idx = (rng.next_u64() as usize) & 15;
        let (ref jd, ja, jb) = self.jumps[idx];
        self.cur = curve.add(&self.cur, jd, ops);
        self.alpha = r_add(self.alpha, ja, r, ops);
        self.beta = r_add(self.beta, jb, r, ops);
        if curve.is_zero(&self.cur) {
            let a_new = rng.nonzero_mod_r(r);
            let b_new = rng.nonzero_mod_r(r);
            self.cur = jd.clone();
            self.alpha = ja;
            self.beta = jb;
            let _ = (a_new, b_new);
        }
    }
}

/// Build lookup table mapping `x in 0..p` to `(fb_idx, y_canon)` (`None` if non-rational or Weierstrass).
fn build_fb_lookup(p: u64, fb: &[(u64, u64)]) -> Vec<Option<(usize, u64)>> {
    let mut lut = vec![None; p as usize];
    for (idx, &(x, y_can)) in fb.iter().enumerate() {
        lut[x as usize] = Some((idx, y_can));
    }
    lut
}

// ── Baseline-IC: Cantor + Pellet + x^p mod u + Cantor-Zassenhaus (0LP) ──

pub fn solve_baseline_ic(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, r, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Baseline-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                prefilter_passes: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Baseline-IC", p, seed);
    let mut rng_cz = Rng64::from_tagged("Baseline-IC-CZ", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let fb = curve.enumerate_factor_base(&mut ops);
    let n_fb = fb.len();
    if n_fb < 6 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let n_cols = n_fb + 2;
    let target_rows = n_cols + 16;

    let mut walk = JumpWalk::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut rows: Vec<Vec<(usize, u128)>> = Vec::with_capacity(target_rows + 8);
    let mut trials = 0u64;
    let mut prefilter_passes = 0u64;
    let max_trials = (720u64 * (target_rows as u64) * 6).max(200_000);

    while rows.len() < target_rows && trials < max_trials {
        trials += 1;
        walk.step(curve, r, &mut rng, &mut ops);
        if walk.cur.u.deg() != 6 {
            continue;
        }
        // Pellet prefilter + x^p mod u + CZ
        if crate::poly::pellet_disc_symbol(&walk.cur.u, &legendre, &mut ops) != 1 {
            continue;
        }
        prefilter_passes += 1;
        let xp = crate::poly::poly_pow_x_mod(p, &walk.cur.u, &mut ops);
        if xp != Poly::x_var(p) {
            continue;
        }
        if walk.cur.u.gcd(&walk.cur.u.deriv(&mut ops), &mut ops).deg() > 0 {
            continue;
        }
        let Some(roots) = split_completely_pellet_cz(&walk.cur.u, &legendre, &mut rng_cz, &mut ops)
        else {
            continue;
        };
        if roots.len() != 6 {
            continue;
        }
        let mut row_map: BTreeMap<usize, u128> = BTreeMap::new();
        let mut ok = true;
        for &rx in &roots {
            let y_val = walk.cur.v.eval(rx, &mut ops);
            if y_val == 0 {
                continue; // 2-torsion Weierstrass point has log 0 mod odd prime r
            }
            let Some((fb_idx, y_can)) = fb_lut[rx as usize] else {
                ok = false;
                break;
            };
            let coeff = if y_val == y_can { 1u128 } else { r - 1 };
            let entry = row_map.entry(fb_idx).or_insert(0);
            *entry = r_add(*entry, coeff, r, &mut ops);
        }
        if !ok {
            continue;
        }
        row_map.insert(n_fb, r_neg(walk.alpha, r, &mut ops));
        row_map.insert(n_fb + 1, r_neg(walk.beta, r, &mut ops));
        let clean: Vec<(usize, u128)> = row_map.into_iter().filter(|&(_, v)| v % r != 0).collect();
        if !clean.is_empty() {
            rows.push(clean);
        }
    }

    let ns = nullspace_sparse_mod_r(&rows, n_cols, r, &mut ops);
    for ker in &ns {
        let lam = ker[n_fb];
        let mu = ker[n_fb + 1];
        if lam != 0 {
            let d_hat = r_mul(mu, r_inv(lam, r, &mut ops), r, &mut ops);
            if curve.scalar_mul(d_hat, d1, &mut ops) == *d2 {
                return Some(SolveOutcome {
                    arm: "Baseline-IC",
                    d_hat,
                    verified: true,
                    ops,
                    trials,
                    prefilter_passes,
                    rel_0lp: rows.len() as u64,
                    rel_1lp: 0,
                    rel_2lp: 0,
                    wall_us: t0.elapsed().as_micros() as u64,
                });
            }
        }
    }
    None
}

// ── Baseline-Rho: Negation + Zeta_13 Automorphism Orbit Walk ────────────

pub fn solve_baseline_rho(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, r, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Baseline-Rho",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                prefilter_passes: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Baseline-Rho", p, seed);

    // Check if curve supports zeta_13 automorphism preserving <d1>.
    let mut auto_ctx: Option<([u64; 13], [u64; 13], [u128; 13])> = None;
    if curve.a_cyclic.is_some() && (p - 1).is_multiple_of(26) && (r - 1).is_multiple_of(13) {
        if let Some(zeta) = curve.primitive_zeta13(&mut ops) {
            let img_d1 = curve.apply_zeta13(zeta, d1, &mut ops);
            // Find 13th root of unity lambda mod r such that [lambda] d1 == phi_zeta(d1).
            let exp13 = (r - 1) / 13;
            let mut lam_root = 1u128;
            for g_cand in 2..r.min(500) {
                let z = pow_u128_local(g_cand, exp13, r, &mut ops);
                if z != 1 {
                    lam_root = z;
                    break;
                }
            }
            if lam_root != 1 {
                let mut lk = 1u128;
                let mut matched_lam = None;
                for _ in 0..12 {
                    lk = r_mul(lk, lam_root, r, &mut ops);
                    if curve.scalar_mul(lk, d1, &mut ops) == img_d1 {
                        matched_lam = Some(lk);
                        break;
                    }
                }
                if let Some(lam) = matched_lam {
                    let (zp, zip) = curve.zeta13_tables(zeta, &mut ops);
                    let mut lpows = [1u128; 13];
                    for i in 1..13 {
                        lpows[i] = r_mul(lpows[i - 1], lam, r, &mut ops);
                    }
                    auto_ctx = Some((zp, zip, lpows));
                }
            }
        }
    }

    let canonicalize = |pt: &Div6, al: u128, be: u128, ops: &mut OpCounter| -> (Div6, u128, u128) {
        if curve.is_zero(pt) {
            return (pt.clone(), al, be);
        }
        let mut best_pt: Option<Div6> = None;
        let mut best_mult = 1u128;
        let n_rot = if auto_ctx.is_some() { 13usize } else { 1usize };
        for k in 0..n_rot {
            let (rot_pt, lk) = if let Some((ref zp, ref zip, ref lpows)) = auto_ctx {
                (curve.apply_zeta13_power(k, zp, zip, pt, ops), lpows[k])
            } else {
                (pt.clone(), 1u128)
            };
            let neg_pt = curve.neg(&rot_pt, ops);
            let (cand_pt, cand_m) = if rot_pt <= neg_pt {
                (rot_pt, lk)
            } else {
                (neg_pt, r_neg(lk, r, ops))
            };
            if best_pt.as_ref().is_none_or(|b| cand_pt < *b) {
                best_pt = Some(cand_pt);
                best_mult = cand_m;
            }
        }
        (
            best_pt.unwrap(),
            r_mul(al, best_mult, r, ops),
            r_mul(be, best_mult, r, ops),
        )
    };

    // Precompute 32 partition step divisors on Jac(C_6).
    let mut steps = Vec::with_capacity(32);
    for _ in 0..32 {
        let sa = rng.nonzero_mod_r(r);
        let sb = rng.nonzero_mod_r(r);
        let ga = curve.scalar_mul(sa, d1, &mut ops);
        let gb = curve.scalar_mul(sb, d2, &mut ops);
        steps.push((curve.add(&ga, &gb, &mut ops), sa, sb));
    }

    let expected_steps = ((r as f64).sqrt()) as u64;
    let dp_mask: u64 = if expected_steps < 512 {
        0 // store every canonical state when r is tiny
    } else if expected_steps < 8192 {
        0x7 // 1 in 8 distinguished
    } else {
        0x1F // 1 in 32 distinguished
    };
    let max_trials = (expected_steps.saturating_mul(16)).clamp(2048, 800_000);
    let max_no_dp = (dp_mask + 1).saturating_mul(20).max(64);

    let mut table: BTreeMap<Div6, (u128, u128)> = BTreeMap::new();
    let mut trials = 0u64;

    for _restart in 0..256 {
        let mut al = rng.nonzero_mod_r(r);
        let mut be = rng.nonzero_mod_r(r);
        let ga = curve.scalar_mul(al, d1, &mut ops);
        let gb = curve.scalar_mul(be, d2, &mut ops);
        let mut cur = curve.add(&ga, &gb, &mut ops);
        let (c0, a0, b0) = canonicalize(&cur, al, be, &mut ops);
        cur = c0;
        al = a0;
        be = b0;
        let mut since_dp = 0u64;

        for _ in 0..(max_trials / 4).max(512) {
            if trials >= max_trials {
                break;
            }
            trials += 1;
            since_dp += 1;
            let h = hash_divisor(&cur);
            if (h & dp_mask) == 0 {
                since_dp = 0;
                if let Some(&(old_a, old_b)) = table.get(&cur) {
                    let db = r_sub(old_b, be, r, &mut ops);
                    if db != 0 {
                        let da = r_sub(al, old_a, r, &mut ops);
                        let d_hat = r_mul(da, r_inv(db, r, &mut ops), r, &mut ops);
                        if curve.scalar_mul(d_hat, d1, &mut ops) == *d2 {
                            return Some(SolveOutcome {
                                arm: "Baseline-Rho",
                                d_hat,
                                verified: true,
                                ops,
                                trials,
                                prefilter_passes: table.len() as u64,
                                rel_0lp: 1,
                                rel_1lp: 0,
                                rel_2lp: 0,
                                wall_us: t0.elapsed().as_micros() as u64,
                            });
                        }
                    } else {
                        // Degenerate self-collision (same beta); restart walk on fresh seed point.
                        break;
                    }
                } else {
                    table.insert(cur.clone(), (al, be));
                }
            } else if since_dp > max_no_dp {
                // Fruitless negation/automorphism cycle escape (no DP hit in 20/p_dp steps).
                break;
            }
            let branch = ((h >> 8) as usize) & 31;
            let (ref sd, sa, sb) = steps[branch];
            let next_pt = curve.add(&cur, sd, &mut ops);
            let na = r_add(al, sa, r, &mut ops);
            let nb = r_add(be, sb, r, &mut ops);
            let (cn, ca, cb) = canonicalize(&next_pt, na, nb, &mut ops);
            cur = cn;
            al = ca;
            be = cb;
        }
        if trials >= max_trials {
            break;
        }
    }
    None
}

fn pow_u128_local(mut b: u128, mut e: u128, m: u128, ops: &mut OpCounter) -> u128 {
    b %= m;
    let mut acc = 1u128;
    while e > 0 {
        if e & 1 == 1 {
            acc = r_mul(acc, b, m, ops);
        }
        e >>= 1;
        if e > 0 {
            b = r_mul(b, b, m, ops);
        }
    }
    acc
}

fn hash_divisor(d: &Div6) -> u64 {
    let mut h = 0x9E37_79B9_7F4A_7C15u64;
    for &c in &d.u.c {
        h ^= c.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        h = h.rotate_left(13);
    }
    for &c in &d.v.c {
        h ^= c.wrapping_mul(0x94D0_49BB_1331_11EB);
        h = h.rotate_left(17);
    }
    h ^ (h >> 29)
}

// ── Helper: Canonicalize Irreducible Quadratic Prime Divisor `[Q_2, +-V_0]` ──

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct QuadKey {
    q0: u64,
    q1: u64,
    v0_can: u64,
    v1_can: u64,
}

fn canonicalize_quad_place(
    q: [u64; 2],
    v_mod_q: &Poly,
    p: u64,
    r: u128,
    legendre: &[i8],
    ops: &mut OpCounter,
) -> Option<(QuadKey, u128)> {
    let q0 = q[0] % p;
    let q1 = q[1] % p;
    // Mandatory irreducibility check: deg == 2 and disc = q1^2 - 4*q0 is a quadratic non-residue.
    let disc = fp_sub(fp_sqr(q1, p, ops), fp_mul(4 % p, q0, p, ops), p, ops);
    if legendre[disc as usize] != -1 {
        return None;
    }
    let v0 = v_mod_q.coeff(0);
    let v1 = v_mod_q.coeff(1);
    if v0 == 0 && v1 == 0 {
        // Order-2 Weierstrass quadratic divisor has log 0 mod odd prime r
        return Some((
            QuadKey {
                q0,
                q1,
                v0_can: 0,
                v1_can: 0,
            },
            0,
        ));
    }
    let nv0 = fp_neg(v0, p, ops);
    let nv1 = fp_neg(v1, p, ops);
    if (v1, v0) <= (nv1, nv0) {
        Some((
            QuadKey {
                q0,
                q1,
                v0_can: v0,
                v1_can: v1,
            },
            1,
        ))
    } else {
        Some((
            QuadKey {
                q0,
                q1,
                v0_can: nv0,
                v1_can: nv1,
            },
            r - 1,
        ))
    }
}

// ── Lead G6-L1: Frobenius Berlekamp 6x6 Kernel + Quad-1LP / Quad-2LP Graph ──

pub fn solve_lead_g6_l1(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, r, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Lead-G6-L1",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                prefilter_passes: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Lead-G6-L1", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let fb = curve.enumerate_factor_base(&mut ops);
    let n_fb = fb.len();
    if n_fb < 6 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let n_cols = n_fb + 2;
    let target_rows = n_cols + 16;

    let mut graph = GainGraph2Lp::new(n_cols, r);
    let mut quad_ids: BTreeMap<QuadKey, usize> = BTreeMap::new();
    let mut walk = JumpWalk::new(curve, d1, d2, r, &mut rng, &mut ops);

    let mut trials = 0u64;
    let mut accepted = 0u64;
    let max_trials = (720u64 * (target_rows as u64) * 6).max(200_000);

    while graph.full_rows.len() < target_rows && trials < max_trials {
        trials += 1;
        walk.step(curve, r, &mut rng, &mut ops);
        if walk.cur.u.deg() != 6 {
            continue;
        }

        let split = berlekamp_quad_lp_split(&walk.cur.u, &legendre, &mut ops);
        let (roots, quads_slice): (Vec<u64>, Vec<[u64; 2]>) = match split {
            QuadSplit::Smooth0Lp { roots } => (roots, Vec::new()),
            QuadSplit::Quad1Lp { roots, quad } => (roots, vec![quad]),
            QuadSplit::Quad2Lp { roots, quads } => (roots, vec![quads[0], quads[1]]),
            QuadSplit::Reject => continue,
        };
        accepted += 1;

        let mut fb_terms = Vec::with_capacity(roots.len() + 2);
        let mut ok = true;
        for &rx in &roots {
            let y_val = walk.cur.v.eval(rx, &mut ops);
            if y_val == 0 {
                continue;
            }
            let Some((fb_idx, y_can)) = fb_lut[rx as usize] else {
                ok = false;
                break;
            };
            let coeff = if y_val == y_can { 1u128 } else { r - 1 };
            fb_terms.push((fb_idx, coeff));
        }
        if !ok {
            continue;
        }
        fb_terms.push((n_fb, r_neg(walk.alpha, r, &mut ops)));
        fb_terms.push((n_fb + 1, r_neg(walk.beta, r, &mut ops)));

        let mut lp_terms = Vec::with_capacity(quads_slice.len());
        for q in quads_slice {
            let q_poly = Poly::from_vec(vec![q[0], q[1], 1], p);
            let v_mod = walk.cur.v.rem(&q_poly, &mut ops);
            let Some((key, sign)) = canonicalize_quad_place(q, &v_mod, p, r, &legendre, &mut ops)
            else {
                ok = false;
                break;
            };
            if sign == 0 {
                continue;
            }
            let lp_id = if let Some(&id) = quad_ids.get(&key) {
                id
            } else {
                let id = graph.alloc_lp_vertex();
                quad_ids.insert(key, id);
                id
            };
            lp_terms.push((lp_id, sign));
        }
        if !ok {
            continue;
        }
        graph.insert_relation(&fb_terms, &lp_terms, &mut ops);
    }

    let ns = nullspace_sparse_mod_r(&graph.full_rows, n_cols, r, &mut ops);
    for ker in &ns {
        let lam = ker[n_fb];
        let mu = ker[n_fb + 1];
        if lam != 0 {
            let d_hat = r_mul(mu, r_inv(lam, r, &mut ops), r, &mut ops);
            if curve.scalar_mul(d_hat, d1, &mut ops) == *d2 {
                return Some(SolveOutcome {
                    arm: "Lead-G6-L1",
                    d_hat,
                    verified: true,
                    ops,
                    trials,
                    prefilter_passes: accepted,
                    rel_0lp: graph.count_0lp,
                    rel_1lp: graph.count_1lp,
                    rel_2lp: graph.count_2lp,
                    wall_us: t0.elapsed().as_micros() as u64,
                });
            }
        }
    }
    None
}

/// Head-to-head microbenchmark comparing `Pellet + x^p mod u + CZ` vs deterministic
/// `6x6` Berlekamp `ker(F - I_6)` linear-factor splitting on random monic degree-6 polynomials.
pub fn benchmark_berlekamp_vs_cz(p: u64, n_candidates: u64, seed: u64) -> SplittingMicrobench {
    let mut rng = Rng64::from_tagged("microbench_poly", p, seed);
    let mut rng_cz = Rng64::from_tagged("microbench_cz", p, seed);
    let mut ops_setup = OpCounter::new();
    let legendre = build_legendre_table(p, &mut ops_setup);

    let mut polys = Vec::with_capacity(n_candidates as usize);
    for _ in 0..n_candidates {
        let mut c = vec![0u64; 7];
        for slot in c.iter_mut().take(6) {
            *slot = rng.range_u64(p);
        }
        c[6] = 1;
        polys.push(Poly::from_vec(c, p));
    }

    let mut ops_cz = OpCounter::new();
    let mut ops_bk = OpCounter::new();
    let mut split_count = 0u64;
    let mut pellet_passes = 0u64;

    for u in &polys {
        let mut dummy = OpCounter::new();
        if crate::poly::pellet_disc_symbol(u, &legendre, &mut dummy) == 1 {
            pellet_passes += 1;
        }
        let r_cz = split_completely_pellet_cz(u, &legendre, &mut rng_cz, &mut ops_cz)
            .filter(|rts| rts.len() == 6 && (1..6).all(|i| rts[i] != rts[i - 1]));
        let r_bk = split_completely_berlekamp_det(u, &mut ops_bk);
        assert_eq!(r_cz, r_bk, "Berlekamp deterministic split must match CZ");
        if r_bk.is_some() {
            split_count += 1;
        }
    }

    let false_pos_bps = ((pellet_passes.saturating_sub(split_count)) * 10_000)
        .checked_div(pellet_passes)
        .unwrap_or(0);

    SplittingMicrobench {
        p,
        n_candidates,
        split_count,
        pellet_passes,
        pellet_false_positive_bps: false_pos_bps,
        cz_fpm: ops_cz.fpm(),
        berlekamp_det_fpm: ops_bk.fpm(),
    }
}

// ── Lead G6-L2: Nagao Padé / Half-GCD Rational-Approximation Splitting ──

pub fn solve_lead_g6_l2(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, r, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Lead-G6-L2",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                prefilter_passes: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Lead-G6-L2", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let fb = curve.enumerate_factor_base(&mut ops);
    let n_fb = fb.len();
    if n_fb < 6 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let n_cols = n_fb + 2;
    let target_rows = n_cols + 16;

    let mut graph = GainGraph2Lp::new(n_cols, r);
    let mut quad_ids: BTreeMap<QuadKey, usize> = BTreeMap::new();
    let mut walk = JumpWalk::new(curve, d1, d2, r, &mut rng, &mut ops);

    let mut trials = 0u64;
    let mut pade_hits = 0u64;
    let max_trials = (720u64 * (target_rows as u64) * 6).max(200_000);

    // Helper closure inserting a Padé principal-divisor decomposition:
    // div(A(x) - B(x)*y) = D + sum[(x - rk, A(rk)/B(rk))] + sum[Q_2, A*B^{-1} mod Q_2] == 0 in Jac(C_6),
    // where D = [alpha]*d1 + [beta]*d2 => sum[(x - rk, yk)] + sum[Q_2, V_0] + alpha*d1 + beta*d2 == 0!
    let try_pade_pair = |a_poly: &Poly,
                         b_poly: &Poly,
                         u_base: &Poly,
                         alpha: u128,
                         beta: u128,
                         graph: &mut GainGraph2Lp,
                         quad_ids: &mut BTreeMap<QuadKey, usize>,
                         ops: &mut OpCounter|
     -> bool {
        let b2_f = b_poly.sqr(ops).mul(&curve.f, ops);
        let a2 = a_poly.sqr(ops);
        let num = b2_f.sub(&a2, ops);
        let (r_res, rem) = num.div_rem(u_base, ops);
        if !rem.is_zero() || r_res.is_zero() {
            return false;
        }
        // Require disjointness from u_base and b_poly so multiplicities and B(rk)^{-1} are exact.
        if r_res.gcd(u_base, ops).deg() > 0 || r_res.gcd(b_poly, ops).deg() > 0 {
            return false;
        }
        let split = berlekamp_quad_lp_split(&r_res, &legendre, ops);
        let (roots, quads_slice): (Vec<u64>, Vec<[u64; 2]>) = match split {
            QuadSplit::Smooth0Lp { roots } => (roots, Vec::new()),
            QuadSplit::Quad1Lp { roots, quad } => (roots, vec![quad]),
            QuadSplit::Quad2Lp { roots, quads } => (roots, vec![quads[0], quads[1]]),
            QuadSplit::Reject => return false,
        };
        let mut fb_terms = Vec::with_capacity(roots.len() + 2);
        for &rk in &roots {
            let b_val = b_poly.eval(rk, ops);
            if b_val == 0 {
                return false;
            }
            let a_val = a_poly.eval(rk, ops);
            let yk = fp_mul(a_val, fp_inv(b_val, p, ops), p, ops);
            if yk == 0 {
                continue;
            }
            let Some((fb_idx, y_can)) = fb_lut[rk as usize] else {
                return false;
            };
            let coeff = if yk == y_can { 1u128 } else { r - 1 };
            fb_terms.push((fb_idx, coeff));
        }
        fb_terms.push((n_fb, alpha % r));
        fb_terms.push((n_fb + 1, beta % r));

        let mut lp_terms = Vec::with_capacity(quads_slice.len());
        for q in quads_slice {
            let q_poly = Poly::from_vec(vec![q[0], q[1], 1], p);
            let (g_qb, inv_b_q, _) = b_poly.rem(&q_poly, ops).xgcd(&q_poly, ops);
            if g_qb.deg() != 0 {
                return false;
            }
            let v_mod = a_poly
                .rem(&q_poly, ops)
                .mul(&inv_b_q, ops)
                .rem(&q_poly, ops);
            let Some((key, sign)) = canonicalize_quad_place(q, &v_mod, p, r, &legendre, ops) else {
                return false;
            };
            if sign == 0 {
                continue;
            }
            let lp_id = if let Some(&id) = quad_ids.get(&key) {
                id
            } else {
                let id = graph.alloc_lp_vertex();
                quad_ids.insert(key, id);
                id
            };
            lp_terms.push((lp_id, sign));
        }
        graph.insert_relation(&fb_terms, &lp_terms, ops);
        true
    };

    while graph.full_rows.len() < target_rows && trials < max_trials {
        walk.step(curve, r, &mut rng, &mut ops);
        if walk.cur.u.deg() != 6 {
            continue;
        }
        // 1. Direct degree-6 check on walk.cur.u
        trials += 1;
        let split0 = berlekamp_quad_lp_split(&walk.cur.u, &legendre, &mut ops);
        match split0 {
            QuadSplit::Smooth0Lp { roots } => {
                insert_direct_div_split(
                    &walk.cur,
                    &roots,
                    &[],
                    walk.alpha,
                    walk.beta,
                    n_fb,
                    p,
                    r,
                    &fb_lut,
                    &legendre,
                    &mut graph,
                    &mut quad_ids,
                    &mut ops,
                );
            }
            QuadSplit::Quad1Lp { roots, quad } => {
                insert_direct_div_split(
                    &walk.cur,
                    &roots,
                    &[quad],
                    walk.alpha,
                    walk.beta,
                    n_fb,
                    p,
                    r,
                    &fb_lut,
                    &legendre,
                    &mut graph,
                    &mut quad_ids,
                    &mut ops,
                );
            }
            QuadSplit::Quad2Lp { roots, quads } => {
                insert_direct_div_split(
                    &walk.cur,
                    &roots,
                    &quads,
                    walk.alpha,
                    walk.beta,
                    n_fb,
                    p,
                    r,
                    &fb_lut,
                    &legendre,
                    &mut graph,
                    &mut quad_ids,
                    &mut ops,
                );
            }
            QuadSplit::Reject => {}
        }
        if graph.full_rows.len() >= target_rows {
            break;
        }

        // 2. Partial Euclidean Half-GCD Padé approximants (A_1, B_1) [deg B_1 = 1, deg A_1 <= 4]
        // and (A_2, B_2) [deg B_2 <= 2, deg A_2 <= 3] + zero-group-op principal-divisor pencil!
        let pades = pade_approximants_g6(&walk.cur.u, &walk.cur.v, &mut ops);
        for (a_k, b_k) in &pades {
            trials += 1;
            if try_pade_pair(
                a_k,
                b_k,
                &walk.cur.u,
                walk.alpha,
                walk.beta,
                &mut graph,
                &mut quad_ids,
                &mut ops,
            ) {
                pade_hits += 1;
            }
            // For deg B == 1, A_1(x) + c0 * u(x) keeps deg(A^2) <= 12 < 15 = deg(B_1^2 * f_{13}),
            // evaluating a shifted Padé member at zero extra group cost!
            if b_k.deg() == 1 && graph.full_rows.len() < target_rows {
                let c0 = (rng.range_u64(p - 1)) + 1;
                let a_shift = a_k.add(&walk.cur.u.scale(c0, &mut ops), &mut ops);
                if a_shift.gcd(b_k, &mut ops).deg() == 0 {
                    trials += 1;
                    if try_pade_pair(
                        &a_shift,
                        b_k,
                        &walk.cur.u,
                        walk.alpha,
                        walk.beta,
                        &mut graph,
                        &mut quad_ids,
                        &mut ops,
                    ) {
                        pade_hits += 1;
                    }
                }
            }
        }
    }

    let ns = nullspace_sparse_mod_r(&graph.full_rows, n_cols, r, &mut ops);
    for ker in &ns {
        let lam = ker[n_fb];
        let mu = ker[n_fb + 1];
        if lam != 0 {
            let d_hat = r_mul(mu, r_inv(lam, r, &mut ops), r, &mut ops);
            if curve.scalar_mul(d_hat, d1, &mut ops) == *d2 {
                return Some(SolveOutcome {
                    arm: "Lead-G6-L2",
                    d_hat,
                    verified: true,
                    ops,
                    trials,
                    prefilter_passes: pade_hits,
                    rel_0lp: graph.count_0lp,
                    rel_1lp: graph.count_1lp,
                    rel_2lp: graph.count_2lp,
                    wall_us: t0.elapsed().as_micros() as u64,
                });
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn insert_direct_div_split(
    div: &Div6,
    roots: &[u64],
    quads: &[[u64; 2]],
    alpha: u128,
    beta: u128,
    n_fb: usize,
    p: u64,
    r: u128,
    fb_lut: &[Option<(usize, u64)>],
    legendre: &[i8],
    graph: &mut GainGraph2Lp,
    quad_ids: &mut BTreeMap<QuadKey, usize>,
    ops: &mut OpCounter,
) {
    let mut fb_terms = Vec::with_capacity(roots.len() + 2);
    for &rx in roots {
        let y_val = div.v.eval(rx, ops);
        if y_val == 0 {
            continue;
        }
        let Some((fb_idx, y_can)) = fb_lut[rx as usize] else {
            return;
        };
        let coeff = if y_val == y_can { 1u128 } else { r - 1 };
        fb_terms.push((fb_idx, coeff));
    }
    fb_terms.push((n_fb, r_neg(alpha, r, ops)));
    fb_terms.push((n_fb + 1, r_neg(beta, r, ops)));

    let mut lp_terms = Vec::with_capacity(quads.len());
    for &q in quads {
        let q_poly = Poly::from_vec(vec![q[0], q[1], 1], p);
        let v_mod = div.v.rem(&q_poly, ops);
        let Some((key, sign)) = canonicalize_quad_place(q, &v_mod, p, r, legendre, ops) else {
            return;
        };
        if sign == 0 {
            continue;
        }
        let lp_id = if let Some(&id) = quad_ids.get(&key) {
            id
        } else {
            let id = graph.alloc_lp_vertex();
            quad_ids.insert(key, id);
            id
        };
        lp_terms.push((lp_id, sign));
    }
    graph.insert_relation(&fb_terms, &lp_terms, ops);
}

// ── Lead G6-L3: Degree-7 Function-Pencil Sieve + Batch Inv + Vieta 2LP ──

pub fn solve_lead_g6_l3(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, r, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Lead-G6-L3",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                prefilter_passes: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let p_usize = p as usize;
    let mut rng = Rng64::from_tagged("Lead-G6-L3", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let all_pts = curve.enumerate_factor_base(&mut ops);
    let n_tot = all_pts.len();
    if n_tot < 12 {
        return None;
    }

    // Partition affine F_p points into sieved small FB [0..b_s) and Vieta large-prime pool [b_s..n_tot).
    // Also collect F_p-rational Weierstrass x-coordinates (f(x) == 0, order-2 points with log 0 mod r)
    // so the sieve captures them for free without adding matrix columns!
    let mut weierstrass_xs: Vec<u64> = Vec::new();
    for x in 0..p {
        if curve.f.eval(x, &mut ops) == 0 {
            weierstrass_xs.push(x);
        }
    }
    let b_s = if n_tot <= 32 {
        n_tot
    } else {
        ((n_tot * 4) / 5).max(20).min(n_tot)
    };
    let pt_lut = build_fb_lookup(p, &all_pts);

    let mut graph = GainGraph2Lp::new(b_s, r);
    // Pre-allocate LP vertices 1 ..= (n_tot - b_s) for unsieved degree-1 large primes.
    for _ in b_s..n_tot {
        graph.alloc_lp_vertex();
    }
    let mut quad_lp_ids: BTreeMap<QuadKey, usize> = BTreeMap::new();
    let mut col_hits = vec![0u32; b_s];

    let target_rows = b_s + 24;
    let mut trials = 0u64;
    let mut vieta_candidates = 0u64;
    let max_pencils = ((target_rows as u64) * 5040 / p.max(1) * 8).max(40_000);

    let inv2 = p.div_ceil(2);

    for _pencil_idx in 0..max_pencils {
        if graph.full_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        // Choose 6 distinct sieved FB indices to form a zero-group-op base divisor D_0 = [u, v].
        let mut chosen = [0usize; 6];
        let mut k_sel = 0usize;
        while k_sel < 6 {
            let cand = (rng.next_u64() as usize) % b_s;
            if !chosen[..k_sel].contains(&cand) {
                chosen[k_sel] = cand;
                k_sel += 1;
            }
        }
        let mut xs_base = [0u64; 6];
        let mut ys_base = [0u64; 6];
        let mut signs_base = [1u128; 6];
        for m in 0..6 {
            let (xb, yb_can) = all_pts[chosen[m]];
            xs_base[m] = xb;
            if rng.next_u64() & 1 == 0 {
                ys_base[m] = yb_can;
                signs_base[m] = 1;
            } else {
                ys_base[m] = fp_neg(yb_can, p, &mut ops);
                signs_base[m] = r - 1;
            }
        }

        let mut u = Poly::one(p);
        for &xb in &xs_base {
            u = u.mul(
                &Poly::from_vec(vec![fp_neg(xb, p, &mut ops), 1], p),
                &mut ops,
            );
        }
        let v = lagrange_interp(&xs_base, &ys_base, p, &mut ops);
        let (r0, rem0) = curve
            .f
            .sub(&v.sqr(&mut ops), &mut ops)
            .div_rem(&u, &mut ops);
        debug_assert!(rem0.is_zero() && r0.deg() == 7);

        let r0_6 = r0.coeff(6);
        let r0_5 = r0.coeff(5);
        let v_5 = v.coeff(5);
        let u_5 = u.coeff(5);

        // Evaluate u(x_b) and v(x_b) across sieved FB [0..b_s) + Weierstrass points, batch-inverting in 1 finv!
        let n_w = weierstrass_xs.len();
        let mut u_vals = vec![0u64; b_s + n_w];
        let mut v_vals = vec![0u64; b_s + n_w];
        for b in 0..b_s {
            if chosen.contains(&b) {
                continue;
            }
            let xb = all_pts[b].0;
            u_vals[b] = u.eval(xb, &mut ops);
            v_vals[b] = v.eval(xb, &mut ops);
        }
        for (wi, &xw) in weierstrass_xs.iter().enumerate() {
            u_vals[b_s + wi] = u.eval(xw, &mut ops);
            v_vals[b_s + wi] = v.eval(xw, &mut ops);
        }
        let u_invs = fp_batch_invert(&u_vals, p, &mut ops);

        // Sieve across all t in [0, p): R_t(x_b) == 0 iff t == (+-y_b - v(x_b)) / u(x_b) mod p.
        // sign_b == 0 marks a 2-torsion Weierstrass point (log 0 mod r).
        let mut hits: Vec<Vec<(usize, u128, u64)>> = vec![Vec::new(); p_usize];
        let mut sum_x = vec![0u64; p_usize];
        let mut sum_x2 = vec![0u64; p_usize];

        for b in 0..b_s {
            let u_inv = u_invs[b];
            if u_inv == 0 {
                continue;
            }
            let (xb, yb) = all_pts[b];
            let xb2 = fp_sqr(xb, p, &mut ops);
            let vb = v_vals[b];

            let tp = fp_mul(fp_sub(yb, vb, p, &mut ops), u_inv, p, &mut ops) as usize;
            let tm = fp_mul(
                fp_neg(fp_add(yb, vb, p, &mut ops), p, &mut ops),
                u_inv,
                p,
                &mut ops,
            ) as usize;

            hits[tp].push((b, 1, xb));
            sum_x[tp] = fp_add(sum_x[tp], xb, p, &mut ops);
            sum_x2[tp] = fp_add(sum_x2[tp], xb2, p, &mut ops);

            hits[tm].push((b, r - 1, xb));
            sum_x[tm] = fp_add(sum_x[tm], xb, p, &mut ops);
            sum_x2[tm] = fp_add(sum_x2[tm], xb2, p, &mut ops);
        }
        for (wi, &xw) in weierstrass_xs.iter().enumerate() {
            let u_inv = u_invs[b_s + wi];
            if u_inv == 0 {
                continue;
            }
            let xw2 = fp_sqr(xw, p, &mut ops);
            let tw = fp_mul(fp_neg(v_vals[b_s + wi], p, &mut ops), u_inv, p, &mut ops) as usize;
            hits[tw].push((0, 0, xw));
            sum_x[tw] = fp_add(sum_x[tw], xw, p, &mut ops);
            sum_x2[tw] = fp_add(sum_x2[tw], xw2, p, &mut ops);
        }

        trials += p;

        // Harvest 0LP (k == 7), Vieta 1LP (k == 6), and Vieta 2LP (k == 5)!
        for t in 0..p {
            let t_idx = t as usize;
            let k = hits[t_idx].len();
            if k < 5 {
                continue;
            }
            vieta_candidates += 1;

            // R_t(x) = R_0(x) - 2*t*v(x) - t^2*u(x) = x^7 + c6*x^6 + c5*x^5 + ...
            let t2 = fp_sqr(t, p, &mut ops);
            let c6 = fp_sub(r0_6, t2, p, &mut ops);
            let p1_total = fp_neg(c6, p, &mut ops);

            // Helper to evaluate R_t(x) at a single point x in O(1) without building R_t!
            let eval_rt = |x_pt: u64, ops: &mut OpCounter| -> u64 {
                let r0_x = r0.eval(x_pt, ops);
                let v_x = v.eval(x_pt, ops);
                let u_x = u.eval(x_pt, ops);
                let lin = fp_mul(fp_add(t, t, p, ops), v_x, p, ops);
                let quad = fp_mul(t2, u_x, p, ops);
                fp_sub(fp_sub(r0_x, lin, p, ops), quad, p, ops)
            };

            let mut extra_roots: Vec<u64> = Vec::new();
            let mut extra_quad: Option<([u64; 2], Poly)> = None;
            if k == 7 {
                // 7 distinct roots found on degree-7 monic R_t => automatically simple and complete!
            } else if k == 6 {
                let r7 = fp_sub(p1_total, sum_x[t_idx], p, &mut ops);
                if xs_base.contains(&r7) || hits[t_idx].iter().any(|h| h.2 == r7) {
                    continue;
                }
                if eval_rt(r7, &mut ops) != 0 {
                    continue;
                }
                extra_roots.push(r7);
            } else if k == 5 {
                // Vieta 2LP extraction from power sums P1, P2!
                let two_t_v5 = fp_mul(fp_add(t, t, p, &mut ops), v_5, p, &mut ops);
                let t2_u5 = fp_mul(t2, u_5, p, &mut ops);
                let c5 = fp_sub(fp_sub(r0_5, two_t_v5, p, &mut ops), t2_u5, p, &mut ops);
                let p2_total = fp_sub(
                    fp_sqr(c6, p, &mut ops),
                    fp_add(c5, c5, p, &mut ops),
                    p,
                    &mut ops,
                );

                let sig1 = fp_sub(p1_total, sum_x[t_idx], p, &mut ops);
                let sig2 = fp_sub(p2_total, sum_x2[t_idx], p, &mut ops);
                let disc = fp_sub(
                    fp_add(sig2, sig2, p, &mut ops),
                    fp_sqr(sig1, p, &mut ops),
                    p,
                    &mut ops,
                );
                if disc == 0 {
                    continue;
                }
                if legendre[disc as usize] == 1 {
                    let Some(sd) = fp_sqrt(disc, p, &mut ops) else {
                        continue;
                    };
                    let x_a = fp_mul(fp_add(sig1, sd, p, &mut ops), inv2, p, &mut ops);
                    let x_b = fp_mul(fp_sub(sig1, sd, p, &mut ops), inv2, p, &mut ops);
                    if x_a == x_b
                        || xs_base.contains(&x_a)
                        || xs_base.contains(&x_b)
                        || hits[t_idx].iter().any(|h| h.2 == x_a || h.2 == x_b)
                    {
                        continue;
                    }
                    if eval_rt(x_a, &mut ops) != 0 || eval_rt(x_b, &mut ops) != 0 {
                        continue;
                    }
                    extra_roots.push(x_a);
                    extra_roots.push(x_b);
                } else {
                    // Irreducible quadratic Vieta cofactor Q_2(x) = x^2 - sig1*x + (sig1^2 - sig2)/2!
                    let q1 = fp_neg(sig1, p, &mut ops);
                    let q0 = fp_mul(
                        fp_sub(fp_sqr(sig1, p, &mut ops), sig2, p, &mut ops),
                        inv2,
                        p,
                        &mut ops,
                    );
                    let q_poly = Poly::from_vec(vec![q0, q1, 1], p);
                    // Verify Q_2(x) divides R_t(x) = R_0 - 2*t*v - t^2*u exactly!
                    let r0_mod = r0.rem(&q_poly, &mut ops);
                    let v_mod = v.rem(&q_poly, &mut ops);
                    let u_mod = u.rem(&q_poly, &mut ops);
                    let rt_mod = r0_mod
                        .sub(&v_mod.scale(fp_add(t, t, p, &mut ops), &mut ops), &mut ops)
                        .sub(&u_mod.scale(t2, &mut ops), &mut ops);
                    if !rt_mod.is_zero() {
                        continue;
                    }
                    let v_lin = v_mod.add(&u_mod.scale(t, &mut ops), &mut ops);
                    extra_quad = Some(([q0, q1], v_lin));
                }
            } else {
                continue;
            }

            // Assemble relation: D_0 + sum_{j=1}^7 [x - r_j, v(r_j) + t*u(r_j)] == 0 in Jac(C_6)
            let mut fb_terms = Vec::with_capacity(13);
            let mut lp_terms = Vec::with_capacity(2);
            for m in 0..6 {
                fb_terms.push((chosen[m], signs_base[m]));
            }
            for &(b_idx, sign_b, _) in &hits[t_idx] {
                if sign_b != 0 {
                    fb_terms.push((b_idx, sign_b));
                }
            }
            let mut extra_ok = true;
            for &rx in &extra_roots {
                let y_r = fp_add(
                    v.eval(rx, &mut ops),
                    fp_mul(t, u.eval(rx, &mut ops), p, &mut ops),
                    p,
                    &mut ops,
                );
                if y_r == 0 {
                    continue;
                }
                let Some((pt_idx, y_can)) = pt_lut[rx as usize] else {
                    extra_ok = false;
                    break;
                };
                let sign_r = if y_r == y_can { 1u128 } else { r - 1 };
                if pt_idx < b_s {
                    fb_terms.push((pt_idx, sign_r));
                } else {
                    lp_terms.push((1 + (pt_idx - b_s), sign_r));
                }
            }
            if let Some((q_arr, ref v_lin)) = extra_quad {
                if let Some((key, sign)) =
                    canonicalize_quad_place(q_arr, v_lin, p, r, &legendre, &mut ops)
                {
                    if sign != 0 {
                        let lp_id = if let Some(&id) = quad_lp_ids.get(&key) {
                            id
                        } else {
                            let id = graph.alloc_lp_vertex();
                            quad_lp_ids.insert(key, id);
                            id
                        };
                        lp_terms.push((lp_id, sign));
                    }
                } else {
                    extra_ok = false;
                }
            }
            if extra_ok && graph.insert_relation(&fb_terms, &lp_terms, &mut ops) {
                if let Some(last_row) = graph.full_rows.last() {
                    for &(c, _) in last_row {
                        if c < b_s {
                            col_hits[c] = col_hits[c].saturating_add(1);
                        }
                    }
                }
            }
            if graph.full_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
                break;
            }
        }
    }

    let ns_fb = nullspace_sparse_mod_r(&graph.full_rows, b_s, r, &mut ops);
    if ns_fb.is_empty() {
        return None;
    }

    // Try nullspace basis vector (unique when v_r(#J) == 1).
    for fb_logs in &ns_fb {
        if fb_logs.iter().all(|&x| x == 0) {
            continue;
        }
        let lp_logs = graph.propagate_lp_logs(fb_logs, &mut ops);
        let mut full_pt_logs: Vec<Option<u128>> = vec![None; n_tot];
        for i in 0..b_s {
            full_pt_logs[i] = Some(fb_logs[i]);
        }
        for i in b_s..n_tot {
            full_pt_logs[i] = lp_logs[1 + (i - b_s)];
        }

        // Two-row target individual-log bridging via degree-7 pencil on R^{(m)} = [alpha_m]*d1 + [beta_m]*d2!
        let mut samples: Vec<(u128, u128, u128)> = Vec::with_capacity(2);
        let mut walk = JumpWalk::new(curve, d1, d2, r, &mut rng, &mut ops);

        for _step_try in 0..20_000 {
            if samples.len() >= 2 {
                break;
            }
            walk.step(curve, r, &mut rng, &mut ops);
            if walk.cur.u.deg() != 6
                || walk.cur.u.gcd(&walk.cur.u.deriv(&mut ops), &mut ops).deg() > 0
            {
                continue;
            }
            if let Some(log_r) = bridge_target_div_pencil(
                curve,
                &walk.cur,
                &all_pts,
                &weierstrass_xs,
                &pt_lut,
                &full_pt_logs,
                r,
                &mut ops,
                &mut trials,
            ) {
                samples.push((walk.alpha, walk.beta, log_r));
            }
        }

        if samples.len() >= 2 {
            let (a1, b1, l1) = samples[0];
            let (a2, b2, l2) = samples[1];
            // l1 = gamma * (a1 + b1 * d), l2 = gamma * (a2 + b2 * d)
            // => d = (l1 * a2 - l2 * a1) / (l2 * b1 - l1 * b2) mod r
            let num = r_sub(
                r_mul(l1, a2, r, &mut ops),
                r_mul(l2, a1, r, &mut ops),
                r,
                &mut ops,
            );
            let den = r_sub(
                r_mul(l2, b1, r, &mut ops),
                r_mul(l1, b2, r, &mut ops),
                r,
                &mut ops,
            );
            if den != 0 {
                let d_hat = r_mul(num, r_inv(den, r, &mut ops), r, &mut ops);
                if curve.scalar_mul(d_hat, d1, &mut ops) == *d2 {
                    return Some(SolveOutcome {
                        arm: "Lead-G6-L3",
                        d_hat,
                        verified: true,
                        ops,
                        trials,
                        prefilter_passes: vieta_candidates,
                        rel_0lp: graph.count_0lp,
                        rel_1lp: graph.count_1lp,
                        rel_2lp: graph.count_2lp,
                        wall_us: t0.elapsed().as_micros() as u64,
                    });
                }
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn bridge_target_div_pencil(
    curve: &HypCurve6,
    target_div: &Div6,
    all_pts: &[(u64, u64)],
    weierstrass_xs: &[u64],
    pt_lut: &[Option<(usize, u64)>],
    full_pt_logs: &[Option<u128>],
    r: u128,
    ops: &mut OpCounter,
    trials: &mut u64,
) -> Option<u128> {
    let p = curve.p;
    let p_usize = p as usize;
    let u = &target_div.u;
    let v = &target_div.v;

    // 1. Direct degree-6 split check
    *trials += 1;
    if let Some(roots) = split_completely_berlekamp_det(u, ops) {
        let mut sum_log = 0u128;
        let mut all_known = true;
        for &rx in &roots {
            let y_val = v.eval(rx, ops);
            if y_val == 0 {
                continue;
            }
            if let Some((pt_idx, y_can)) = pt_lut[rx as usize] {
                if let Some(l_pt) = full_pt_logs[pt_idx] {
                    let term = if y_val == y_can {
                        l_pt
                    } else {
                        r_neg(l_pt, r, ops)
                    };
                    sum_log = r_add(sum_log, term, r, ops);
                } else {
                    all_known = false;
                    break;
                }
            } else {
                all_known = false;
                break;
            }
        }
        if all_known {
            return Some(sum_log);
        }
    }

    // 2. Degree-7 batch-inverted pencil sieve over all known-log degree-1 points
    let (r0, rem0) = curve.f.sub(&v.sqr(ops), ops).div_rem(u, ops);
    if !rem0.is_zero() || r0.deg() != 7 {
        return None;
    }
    let r0_6 = r0.coeff(6);

    let n_pts = all_pts.len();
    let n_w = weierstrass_xs.len();
    let mut u_vals = vec![0u64; n_pts + n_w];
    let mut v_vals = vec![0u64; n_pts + n_w];
    for (idx, &(xb, _)) in all_pts.iter().enumerate() {
        if full_pt_logs[idx].is_some() {
            u_vals[idx] = u.eval(xb, ops);
            v_vals[idx] = v.eval(xb, ops);
        }
    }
    for (wi, &xw) in weierstrass_xs.iter().enumerate() {
        u_vals[n_pts + wi] = u.eval(xw, ops);
        v_vals[n_pts + wi] = v.eval(xw, ops);
    }
    let u_invs = fp_batch_invert(&u_vals, p, ops);

    let mut count_t = vec![0u8; p_usize];
    let mut sum_x = vec![0u64; p_usize];
    let mut sum_logs_t = vec![0u128; p_usize];
    let mut seen_x_t: Vec<Vec<u64>> = vec![Vec::new(); p_usize];

    for (idx, &(xb, yb)) in all_pts.iter().enumerate() {
        let u_inv = u_invs[idx];
        if u_inv == 0 {
            continue;
        }
        let l_pt = full_pt_logs[idx].unwrap();
        let vb = v_vals[idx];

        let tp = fp_mul(fp_sub(yb, vb, p, ops), u_inv, p, ops) as usize;
        let tm = fp_mul(fp_neg(fp_add(yb, vb, p, ops), p, ops), u_inv, p, ops) as usize;

        count_t[tp] += 1;
        sum_x[tp] = fp_add(sum_x[tp], xb, p, ops);
        sum_logs_t[tp] = r_add(sum_logs_t[tp], l_pt, r, ops);
        seen_x_t[tp].push(xb);

        count_t[tm] += 1;
        sum_x[tm] = fp_add(sum_x[tm], xb, p, ops);
        sum_logs_t[tm] = r_sub(sum_logs_t[tm], l_pt, r, ops);
        seen_x_t[tm].push(xb);
    }
    for (wi, &xw) in weierstrass_xs.iter().enumerate() {
        let u_inv = u_invs[n_pts + wi];
        if u_inv == 0 {
            continue;
        }
        let tw = fp_mul(fp_neg(v_vals[n_pts + wi], p, ops), u_inv, p, ops) as usize;
        count_t[tw] += 1;
        sum_x[tw] = fp_add(sum_x[tw], xw, p, ops);
        seen_x_t[tw].push(xw);
    }
    *trials += p;

    for t in 0..p {
        let ti = t as usize;
        let c = count_t[ti];
        if c == 7 {
            // target_div + sum_{k=1}^7 P_k == 0  =>  log(target_div) = -sum_logs_t[ti] mod r
            return Some(r_neg(sum_logs_t[ti], r, ops));
        } else if c == 6 {
            let t2 = fp_sqr(t, p, ops);
            let c6 = fp_sub(r0_6, t2, p, ops);
            let p1 = fp_neg(c6, p, ops);
            let r7 = fp_sub(p1, sum_x[ti], p, ops);
            if seen_x_t[ti].contains(&r7) || u.eval(r7, ops) == 0 {
                continue;
            }
            let r0_x = r0.eval(r7, ops);
            let v_x = v.eval(r7, ops);
            let u_x = u.eval(r7, ops);
            let lin = fp_mul(fp_add(t, t, p, ops), v_x, p, ops);
            let quad = fp_mul(t2, u_x, p, ops);
            if fp_sub(fp_sub(r0_x, lin, p, ops), quad, p, ops) != 0 {
                continue;
            }
            let y7 = fp_add(v_x, fp_mul(t, u_x, p, ops), p, ops);
            if y7 == 0 {
                return Some(r_neg(sum_logs_t[ti], r, ops));
            }
            if let Some((pt_idx, y_can)) = pt_lut[r7 as usize] {
                if let Some(l7) = full_pt_logs[pt_idx] {
                    let add7 = if y7 == y_can { l7 } else { r_neg(l7, r, ops) };
                    let tot = r_add(sum_logs_t[ti], add7, r, ops);
                    return Some(r_neg(tot, r, ops));
                }
            }
        }
    }
    None
}
