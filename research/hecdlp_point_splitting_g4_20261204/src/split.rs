//! Genus-4 Mumford polynomial splitting oracles:
//! - `Baseline`: Pellet-Stickelberger `disc_character` + Frobenius `x^p mod u` + Cantor-Zassenhaus
//! - `G4-L1a`: Depressed Euler-Ferrari cubic resolvent + Cardano/Lucas + Zero-CZ radical root finder
//! - `G4-L1b`: `Quad-1LP` (`(1,1,2)` cycle type) single-GCD Frobenius + canonical `[q_rem, +-v_q]`
//!   irreducible-quadratic prime-divisor extractor combined with `G4-L1a` on `chi(disc u) = +1`.

use crate::field::{torus_mul, FieldTables, Fp, OpCounter, Rng64};
use crate::poly::{cz_roots_of, disc_character, splits_completely_frobenius, ModU4, Poly};

/// Result of testing a Mumford `u(x)` (with companion `v(x)`) for smoothness.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SplitOutcome {
    /// Rejected (irreducible factor of degree >= 3, `(2,2)`, `(4)`, or repeated root).
    Rejected { prefilter_rejected: bool },
    /// Completely split over `F_p` into distinct linear factors `(x - r_i)`.
    LinearRoots(Vec<u64>),
    /// Cycle type `(1, 1, 2)` (`Quad-1LP`): 2 distinct `F_p` roots + 1 irreducible monic quadratic
    /// `q_rem(x) = x^2 + quad_u[1] x + quad_u[0]` with canonical `v_can(x) = quad_v_can[0] + quad_v_can[1] x`
    /// and orientation sign `quad_sign in {-1, 0, +1}` (`0` iff 2-torsion `v mod q_rem == 0`).
    Quad1Lp {
        linear_roots: [u64; 2],
        quad_u: [u64; 2],
        quad_v_can: [u64; 2],
        quad_sign: i8,
    },
}

/// Baseline point splitter: Pellet-Stickelberger `chi(disc u) = +1` prefilter + `x^p mod u` + CZ.
pub fn split_baseline_pellet_cz(
    tables: &FieldTables,
    u: &Poly,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> SplitOutcome {
    let fp = &tables.fp;
    let d = u.deg();
    if d == 0 {
        return SplitOutcome::LinearRoots(Vec::new());
    }
    if d == 1 {
        return SplitOutcome::LinearRoots(vec![fp.neg(u.c[0], ops)]);
    }
    if d == 2 {
        return match split_monic_quadratic(tables, u.c[1], u.c[0], ops) {
            Some([r1, r2]) => {
                let mut v = vec![r1, r2];
                v.sort_unstable();
                SplitOutcome::LinearRoots(v)
            }
            None => SplitOutcome::Rejected {
                prefilter_rejected: true,
            },
        };
    }
    let ch = disc_character(fp, u, &tables.chi, ops);
    if ch != 1 {
        return SplitOutcome::Rejected {
            prefilter_rejected: true,
        };
    }
    if !splits_completely_frobenius(fp, u, ops) {
        return SplitOutcome::Rejected {
            prefilter_rejected: false,
        };
    }
    match cz_roots_of(fp, u, &tables.sqrt, rng, ops) {
        Some(mut roots) => {
            roots.sort_unstable();
            SplitOutcome::LinearRoots(roots)
        }
        None => SplitOutcome::Rejected {
            prefilter_rejected: false,
        },
    }
}

/// Split monic quadratic `x^2 + b x + c` into two distinct `F_p` roots, or `None`.
#[inline]
pub fn split_monic_quadratic(
    tables: &FieldTables,
    b: u64,
    c: u64,
    ops: &mut OpCounter,
) -> Option<[u64; 2]> {
    let fp = &tables.fp;
    let four_c = fp.dbl(fp.dbl(c, ops), ops);
    let disc = fp.sub(fp.sqr(b, ops), four_c, ops);
    if tables.chi[disc as usize] != 1 {
        return None;
    }
    let s = u64::from(tables.sqrt[disc as usize]);
    let nb = fp.neg(b, ops);
    let r1 = fp.mul(fp.add(nb, s, ops), fp.inv2, ops);
    let r2 = fp.mul(fp.sub(nb, s, ops), fp.inv2, ops);
    Some([r1, r2])
}

/// Deterministic Zero-CZ solver for a monic squarefree cubic `W^3 + e2 W^2 + e1 W + e0`
/// whose discriminant `disc_e` (`== e2^2 e1^2 - 4 e1^3 - 4 e2^3 e0 - 27 e0^2 + 18 e2 e1 e0`)
/// is ALREADY verified to satisfy `chi[disc_e] == +1`.
/// Returns `Some([w1, w2, w3])` iff the cubic splits completely over `F_p` (`(1,1,1)`),
/// or `None` if it is an irreducible `(3)`-cycle!
pub fn solve_square_disc_cubic_zero_cz(
    tables: &FieldTables,
    e2: u64,
    e1: u64,
    e0: u64,
    disc_e: u64,
    ops: &mut OpCounter,
) -> Option<[u64; 3]> {
    let fp = &tables.fp;
    // Depress W = Z - shift3, shift3 = e2 / 3: Z^3 + p_e Z + q_e = 0
    let shift3 = fp.mul(e2, fp.inv3, ops);
    let e2_sq = fp.sqr(e2, ops);
    let e2_sq_3 = fp.mul(e2_sq, fp.inv3, ops);
    let p_e = fp.sub(e1, e2_sq_3, ops);
    // q_e = e0 - e1 * shift3 + 2 * shift3^3
    let s3_sq = fp.sqr(shift3, ops);
    let s3_cu = fp.mul(s3_sq, shift3, ops);
    let two_s3_cu = fp.dbl(s3_cu, ops);
    let e1_s3 = fp.mul(e1, shift3, ops);
    let q_e = fp.add(fp.sub(e0, e1_s3, ops), two_s3_cu, ops);

    if let Some(cdata) = tables.cbrt_fp {
        // Case p == 1 mod 3: -3 is a square in F_p, so Cardano's alpha^3 lies in F_p!
        if p_e == 0 {
            let nq = fp.neg(q_e, ops);
            let z0 = tables.cbrt_in_fp(nq, ops)?;
            let z1 = fp.mul(z0, cdata.omega, ops);
            let z2 = fp.mul(z0, cdata.omega2, ops);
            return Some([
                fp.sub(z0, shift3, ops),
                fp.sub(z1, shift3, ops),
                fp.sub(z2, shift3, ops),
            ]);
        }
        let sd = u64::from(tables.sqrt[disc_e as usize]);
        // alpha^3 = (-q_e + sd / (3 sqrt(-3))) / 2
        let rad = fp.mul(sd, cdata.inv_3_sqrt_neg3, ops);
        let nq = fp.neg(q_e, ops);
        let mut alpha3 = fp.mul(fp.add(nq, rad, ops), fp.inv2, ops);
        if alpha3 == 0 {
            alpha3 = fp.mul(fp.sub(nq, rad, ops), fp.inv2, ops);
        }
        let alpha = tables.cbrt_in_fp(alpha3, ops)?;
        // beta = -p_e / (3 * alpha)
        let three_alpha = fp.add(fp.dbl(alpha, ops), alpha, ops);
        let inv_3a = fp.inv(three_alpha, ops);
        let beta = fp.mul(fp.neg(p_e, ops), inv_3a, ops);

        let z0 = fp.add(alpha, beta, ops);
        let z1 = fp.add(
            fp.mul(cdata.omega, alpha, ops),
            fp.mul(cdata.omega2, beta, ops),
            ops,
        );
        let z2 = fp.add(
            fp.mul(cdata.omega2, alpha, ops),
            fp.mul(cdata.omega, beta, ops),
            ops,
        );
        Some([
            fp.sub(z0, shift3, ops),
            fp.sub(z1, shift3, ops),
            fp.sub(z2, shift3, ops),
        ])
    } else {
        // Case p == 2 mod 3: fast Lucas V_m screen (2 FPM/bit!) + norm-1 torus radical extraction!
        let tdata = tables.cbrt_torus.expect("p == 2 mod 3 has torus data");
        // Note: when p == 2 mod 3 and chi[disc_e] == +1 (disc_e != 0), p_e != 0 always
        // because p_e == 0 => disc_e = -27 q_e^2 => chi[disc_e] = chi[-3] = -1!
        debug_assert_ne!(p_e, 0);
        // P' = +3 * p_e = 3*e1 - e2^2 != 0
        let pp = fp.add(fp.dbl(p_e, ops), p_e, ops);
        let pp_sq = fp.sqr(pp, ops);
        let pp_cu = fp.mul(pp_sq, pp, ops);
        let inv_pp_cu = fp.inv(pp_cu, ops);
        // 27 * disc_e
        let d3 = fp.add(fp.dbl(disc_e, ops), disc_e, ops);
        let d9 = fp.add(fp.dbl(d3, ops), d3, ops);
        let d27 = fp.add(fp.dbl(d9, ops), d9, ops);
        let t_luc = fp.add(2, fp.mul(d27, inv_pp_cu, ops), ops);
        if tables.lucas_v(t_luc, tdata.m, ops) != 2 {
            return None; // (3)-cycle rejected in ~2 * log2(p) FPM!
        }

        if let Some(e_inv3) = tdata.lucas_inv3 {
            // Fast Lucas root when 9 !| (p + 1): V_e(t_luc) gives Z_0 directly in F_p!
            let ve = tables.lucas_v(t_luc, e_inv3, ops);
            let s2 = fp.mul(fp.neg(pp, ops), fp.add(ve, 2, ops), ops);
            let r = u64::from(tables.sqrt[s2 as usize]);
            let cand = fp.mul(r, fp.inv3, ops);
            // Check sign of cand in Z^3 + p_e Z + q_e == 0:
            let eval_z = |z: u64, ops: &mut OpCounter| -> u64 {
                let z2 = fp.sqr(z, ops);
                let z3 = fp.mul(z2, z, ops);
                fp.add(fp.add(z3, fp.mul(p_e, z, ops), ops), q_e, ops)
            };
            let z0 = if eval_z(cand, ops) == 0 {
                cand
            } else {
                fp.neg(cand, ops)
            };
            let w1 = fp.sub(z0, shift3, ops);
            // Quotient E(W) / (W - w1) = W^2 + bq W + cq:
            let bq = fp.add(e2, w1, ops);
            let cq = fp.add(e1, fp.mul(w1, bq, ops), ops);
            let [w2, w3] = split_monic_quadratic(tables, bq, cq, ops)?;
            Some([w1, w2, w3])
        } else {
            // General AMM torus radical when 9 | (p + 1) (e.g. p = 251):
            // z0_tor = -q_e/2 + (sd / 18) * sqrt(-3), with N(z0_tor) = g0^3 where g0 = -p_e / 3!
            let sd = u64::from(tables.sqrt[disc_e as usize]);
            let inv9 = fp.sqr(fp.inv3, ops);
            let inv18 = fp.mul(inv9, fp.inv2, ops);
            let re_z = fp.mul(fp.neg(q_e, ops), fp.inv2, ops);
            let im_z = fp.mul(sd, inv18, ops);
            let z0_tor = (re_z, im_z);
            let g0 = fp.mul(fp.neg(p_e, ops), fp.inv3, ops); // g0 = -p_e / 3 = -pp / 9
                                                             // Note g0^3 = -pp^3 / 729 => g0^{-3} = -729 * inv_pp_cu (ZERO extra finv!!):
            let c9 = 9 % fp.p;
            let c81 = fp.sqr(c9, ops);
            let c729 = fp.mul(c81, c9, ops);
            let inv_g0_cu = fp.neg(fp.mul(c729, inv_pp_cu, ops), ops);
            // u = conj(z0_tor) / z0_tor = conj(z0_tor)^2 * g0^{-3} in T_1(F_p):
            let conj_z = (re_z, fp.neg(im_z, ops));
            let conj_sq = crate::field::torus_sqr(fp, conj_z, ops);
            let u_norm1 = (
                fp.mul(conj_sq.0, inv_g0_cu, ops),
                fp.mul(conj_sq.1, inv_g0_cu, ops),
            );
            let xi = tables.cbrt_in_torus(u_norm1, ops)?;
            // tilde_alpha = (z0_tor * xi) / g0; note 1/g0 = g0^2 * g0^{-3} (still ZERO extra finv!):
            let inv_g0 = fp.mul(fp.sqr(g0, ops), inv_g0_cu, ops);
            let prod = torus_mul(fp, z0_tor, xi, ops);
            let alpha_tor = (fp.mul(prod.0, inv_g0, ops), fp.mul(prod.1, inv_g0, ops));
            let alpha_w1 = torus_mul(fp, alpha_tor, tdata.omega, ops);
            let omega2 = crate::field::torus_sqr(fp, tdata.omega, ops);
            let alpha_w2 = torus_mul(fp, alpha_tor, omega2, ops);
            let z0 = fp.dbl(alpha_tor.0, ops);
            let z1 = fp.dbl(alpha_w1.0, ops);
            let z2 = fp.dbl(alpha_w2.0, ops);
            Some([
                fp.sub(z0, shift3, ops),
                fp.sub(z1, shift3, ops),
                fp.sub(z2, shift3, ops),
            ])
        }
    }
}

/// Exact cubic discriminant `e2^2 e1^2 - 4 e1^3 - 4 e2^3 e0 - 27 e0^2 + 18 e2 e1 e0 mod p`.
#[inline]
pub fn cubic_discriminant(fp: &Fp, e2: u64, e1: u64, e0: u64, ops: &mut OpCounter) -> u64 {
    let e2_sq = fp.sqr(e2, ops);
    let e1_sq = fp.sqr(e1, ops);
    let e0_sq = fp.sqr(e0, ops);

    let t1 = fp.mul(e2_sq, e1_sq, ops);
    let e1_cu = fp.mul(e1_sq, e1, ops);
    let four_e1_cu = fp.dbl(fp.dbl(e1_cu, ops), ops);

    let e2_cu = fp.mul(e2_sq, e2, ops);
    let e2_cu_e0 = fp.mul(e2_cu, e0, ops);
    let four_e2_cu_e0 = fp.dbl(fp.dbl(e2_cu_e0, ops), ops);

    let s3 = fp.add(fp.dbl(e0_sq, ops), e0_sq, ops);
    let s9 = fp.add(fp.dbl(s3, ops), s3, ops);
    let s27 = fp.add(fp.dbl(s9, ops), s9, ops);

    let p120 = fp.mul(fp.mul(e2, e1, ops), e0, ops);
    let p3 = fp.add(fp.dbl(p120, ops), p120, ops);
    let p9 = fp.add(fp.dbl(p3, ops), p3, ops);
    let p18 = fp.dbl(p9, ops);

    let mut d = fp.sub(t1, four_e1_cu, ops);
    d = fp.sub(d, four_e2_cu_e0, ops);
    d = fp.sub(d, s27, ops);
    fp.add(d, p18, ops)
}

/// Lead G4-L1a: Deterministic Zero-CZ Euler-Ferrari quartic (and degree `<= 3`) complete-splitting oracle.
/// Zero randomized Cantor-Zassenhaus loops; rejects `(1,1,2)` and `(4)` in ~14 FPM,
/// rejects `(1,3)` in ~30 FPM via Cardano/Lucas, rejects `(2,2)` via 3 table lookups,
/// and extracts all 4 distinct `F_p` roots via Euler's symmetric sum formula.
pub fn split_ferrari_zero_cz(tables: &FieldTables, u: &Poly, ops: &mut OpCounter) -> SplitOutcome {
    let fp = &tables.fp;
    let d = u.deg();
    match d {
        0 => SplitOutcome::LinearRoots(Vec::new()),
        1 => SplitOutcome::LinearRoots(vec![fp.neg(u.c[0], ops)]),
        2 => match split_monic_quadratic(tables, u.c[1], u.c[0], ops) {
            Some([r1, r2]) => {
                let mut v = vec![r1, r2];
                v.sort_unstable();
                SplitOutcome::LinearRoots(v)
            }
            None => SplitOutcome::Rejected {
                prefilter_rejected: true,
            },
        },
        3 => {
            let (e0, e1, e2) = (u.c[0], u.c[1], u.c[2]);
            let disc = cubic_discriminant(fp, e2, e1, e0, ops);
            if tables.chi[disc as usize] != 1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }
            match solve_square_disc_cubic_zero_cz(tables, e2, e1, e0, disc, ops) {
                Some([r1, r2, r3]) => {
                    let mut v = vec![r1, r2, r3];
                    v.sort_unstable();
                    SplitOutcome::LinearRoots(v)
                }
                None => SplitOutcome::Rejected {
                    prefilter_rejected: false,
                },
            }
        }
        4 => {
            let (c0, c1, c2, c3) = (u.c[0], u.c[1], u.c[2], u.c[3]);
            // Depress x = y - alpha, alpha = c3 / 4: y^4 + P y^2 + Q y + R
            let alpha = fp.mul(c3, fp.inv4, ops);
            let a2 = fp.sqr(alpha, ops);
            let a3 = fp.mul(a2, alpha, ops);
            let a4 = fp.sqr(a2, ops);

            // P = c2 - 6 * a2
            let two_a2 = fp.dbl(a2, ops);
            let six_a2 = fp.add(fp.dbl(two_a2, ops), two_a2, ops);
            let cap_p = fp.sub(c2, six_a2, ops);

            // Q = 8 * a3 - 2 * c2 * alpha + c1
            let eight_a3 = fp.dbl(fp.dbl(fp.dbl(a3, ops), ops), ops);
            let two_c2_a = fp.dbl(fp.mul(c2, alpha, ops), ops);
            let cap_q = fp.add(fp.sub(eight_a3, two_c2_a, ops), c1, ops);

            // R = -3 * a4 + c2 * a2 - c1 * alpha + c0
            let three_a4 = fp.add(fp.dbl(a4, ops), a4, ops);
            let c2_a2 = fp.mul(c2, a2, ops);
            let c1_a = fp.mul(c1, alpha, ops);
            let cap_r = fp.add(fp.sub(fp.sub(c2_a2, three_a4, ops), c1_a, ops), c0, ops);

            if cap_q == 0 {
                // Biquadratic y^4 + P y^2 + R = 0:
                if cap_r == 0 {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: true,
                    };
                }
                let Some([z1, z2]) = split_monic_quadratic(tables, cap_p, cap_r, ops) else {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: true,
                    };
                };
                if tables.chi[z1 as usize] != 1 || tables.chi[z2 as usize] != 1 {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                }
                let s1 = u64::from(tables.sqrt[z1 as usize]);
                let s2 = u64::from(tables.sqrt[z2 as usize]);
                let mut roots = vec![
                    fp.sub(s1, alpha, ops),
                    fp.sub(fp.neg(s1, ops), alpha, ops),
                    fp.sub(s2, alpha, ops),
                    fp.sub(fp.neg(s2, ops), alpha, ops),
                ];
                roots.sort_unstable();
                return SplitOutcome::LinearRoots(roots);
            }

            // Euler cubic E(W) = W^3 + 2P W^2 + (P^2 - 4R) W - Q^2:
            let e2 = fp.dbl(cap_p, ops);
            let four_r = fp.dbl(fp.dbl(cap_r, ops), ops);
            let e1 = fp.sub(fp.sqr(cap_p, ops), four_r, ops);
            let e0 = fp.neg(fp.sqr(cap_q, ops), ops);

            let disc_e = cubic_discriminant(fp, e2, e1, e0, ops);
            if tables.chi[disc_e as usize] != 1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: true,
                };
            }

            let Some([w1, w2, w3]) =
                solve_square_disc_cubic_zero_cz(tables, e2, e1, e0, disc_e, ops)
            else {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            };

            // Reject (2,2): all three W_i must be non-zero squares in F_p!
            if tables.chi[w1 as usize] != 1
                || tables.chi[w2 as usize] != 1
                || tables.chi[w3 as usize] != 1
            {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }

            let s1 = u64::from(tables.sqrt[w1 as usize]);
            let s2 = u64::from(tables.sqrt[w2 as usize]);
            let mut s3 = u64::from(tables.sqrt[w3 as usize]);
            let prod_s = fp.mul(fp.mul(s1, s2, ops), s3, ops);
            let neg_q = fp.neg(cap_q, ops);
            if prod_s != neg_q {
                s3 = fp.neg(s3, ops);
            }

            // y1 = (s1 + s2 + s3)/2, y2 = (s1 - s2 - s3)/2,
            // y3 = (-s1 + s2 - s3)/2, y4 = (-s1 - s2 + s3)/2
            let s2_plus_s3 = fp.add(s2, s3, ops);
            let s2_minus_s3 = fp.sub(s2, s3, ops);
            let y1 = fp.mul(fp.add(s1, s2_plus_s3, ops), fp.inv2, ops);
            let y2 = fp.mul(fp.sub(s1, s2_plus_s3, ops), fp.inv2, ops);
            let y3 = fp.mul(fp.sub(s2_minus_s3, s1, ops), fp.inv2, ops);
            let y4 = fp.neg(fp.add(y1, fp.add(y2, y3, ops), ops), ops);

            let mut roots = vec![
                fp.sub(y1, alpha, ops),
                fp.sub(y2, alpha, ops),
                fp.sub(y3, alpha, ops),
                fp.sub(y4, alpha, ops),
            ];
            roots.sort_unstable();
            SplitOutcome::LinearRoots(roots)
        }
        _ => unreachable!("Mumford u has degree <= 4"),
    }
}

/// Lead G4-L1b: Combined Euler-Ferrari (`chi(disc u) = +1` -> `(1,1,1,1)`) + Single-GCD Frobenius
/// `Quad-1LP` (`chi(disc u) = -1` -> `(1,1,2)`, `6x` higher frequency than `(1,1,1,1)`!).
/// Verifies irreducibility of `q_rem = u / gcd(x^p - x, u)` and canonicalizes `[q_rem, +-v_q]`.
pub fn split_ferrari_and_quad1lp(
    tables: &FieldTables,
    u: &Poly,
    v: &Poly,
    ops: &mut OpCounter,
) -> SplitOutcome {
    if u.deg() < 4 {
        return split_ferrari_zero_cz(tables, u, ops);
    }
    let fp = &tables.fp;
    let (c0, c1, c2, c3) = (u.c[0], u.c[1], u.c[2], u.c[3]);

    // Depress once to get exact discriminant sign:
    let alpha = fp.mul(c3, fp.inv4, ops);
    let a2 = fp.sqr(alpha, ops);
    let a3 = fp.mul(a2, alpha, ops);
    let a4 = fp.sqr(a2, ops);
    let two_a2 = fp.dbl(a2, ops);
    let six_a2 = fp.add(fp.dbl(two_a2, ops), two_a2, ops);
    let cap_p = fp.sub(c2, six_a2, ops);
    let eight_a3 = fp.dbl(fp.dbl(fp.dbl(a3, ops), ops), ops);
    let two_c2_a = fp.dbl(fp.mul(c2, alpha, ops), ops);
    let cap_q = fp.add(fp.sub(eight_a3, two_c2_a, ops), c1, ops);
    let three_a4 = fp.add(fp.dbl(a4, ops), a4, ops);
    let c2_a2 = fp.mul(c2, a2, ops);
    let c1_a = fp.mul(c1, alpha, ops);
    let cap_r = fp.add(fp.sub(fp.sub(c2_a2, three_a4, ops), c1_a, ops), c0, ops);

    let e2 = fp.dbl(cap_p, ops);
    let four_r = fp.dbl(fp.dbl(cap_r, ops), ops);
    let e1 = fp.sub(fp.sqr(cap_p, ops), four_r, ops);
    let e0 = fp.neg(fp.sqr(cap_q, ops), ops);
    let disc_e = cubic_discriminant(fp, e2, e1, e0, ops);

    match tables.chi[disc_e as usize] {
        0 => SplitOutcome::Rejected {
            prefilter_rejected: true,
        },
        1 => {
            // chi(disc u) == +1: only (1,1,1,1), (1,3), (2,2) possible — finish Euler-Ferrari!
            if cap_q == 0 {
                let Some([z1, z2]) = split_monic_quadratic(tables, cap_p, cap_r, ops) else {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                };
                if tables.chi[z1 as usize] != 1 || tables.chi[z2 as usize] != 1 {
                    return SplitOutcome::Rejected {
                        prefilter_rejected: false,
                    };
                }
                let s1 = u64::from(tables.sqrt[z1 as usize]);
                let s2 = u64::from(tables.sqrt[z2 as usize]);
                let mut roots = vec![
                    fp.sub(s1, alpha, ops),
                    fp.sub(fp.neg(s1, ops), alpha, ops),
                    fp.sub(s2, alpha, ops),
                    fp.sub(fp.neg(s2, ops), alpha, ops),
                ];
                roots.sort_unstable();
                return SplitOutcome::LinearRoots(roots);
            }
            let Some([w1, w2, w3]) =
                solve_square_disc_cubic_zero_cz(tables, e2, e1, e0, disc_e, ops)
            else {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            };
            if tables.chi[w1 as usize] != 1
                || tables.chi[w2 as usize] != 1
                || tables.chi[w3 as usize] != 1
            {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            let s1 = u64::from(tables.sqrt[w1 as usize]);
            let s2 = u64::from(tables.sqrt[w2 as usize]);
            let mut s3 = u64::from(tables.sqrt[w3 as usize]);
            if fp.mul(fp.mul(s1, s2, ops), s3, ops) != fp.neg(cap_q, ops) {
                s3 = fp.neg(s3, ops);
            }
            let s2_plus_s3 = fp.add(s2, s3, ops);
            let s2_minus_s3 = fp.sub(s2, s3, ops);
            let y1 = fp.mul(fp.add(s1, s2_plus_s3, ops), fp.inv2, ops);
            let y2 = fp.mul(fp.sub(s1, s2_plus_s3, ops), fp.inv2, ops);
            let y3 = fp.mul(fp.sub(s2_minus_s3, s1, ops), fp.inv2, ops);
            let y4 = fp.neg(fp.add(y1, fp.add(y2, y3, ops), ops), ops);
            let mut roots = vec![
                fp.sub(y1, alpha, ops),
                fp.sub(y2, alpha, ops),
                fp.sub(y3, alpha, ops),
                fp.sub(y4, alpha, ops),
            ];
            roots.sort_unstable();
            SplitOutcome::LinearRoots(roots)
        }
        _ => {
            // chi(disc u) == -1: u is EITHER (1,1,2) (50%!) OR irreducible (4) (50%!).
            // One Frobenius x^p mod u + single gcd(h1 - x, u) separates them cleanly!
            let ctx = ModU4::new(*fp, u);
            let xp = ctx.pow_x_plus(0, fp.p, ops);
            let mut h_minus_x = ctx.res_to_poly(&xp);
            if h_minus_x.n < 2 {
                h_minus_x.n = 2;
            }
            h_minus_x.c[1] = fp.sub(h_minus_x.c[1], 1, ops);
            h_minus_x.trim();
            if h_minus_x.is_zero() {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            let g1 = u.gcd_monic(&h_minus_x, fp, ops);
            if g1.deg() != 2 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }
            let Some(mut lin_roots) = split_monic_quadratic(tables, g1.c[1], g1.c[0], ops) else {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            };
            lin_roots.sort_unstable();

            // Exact quotient q_rem(x) = u(x) / g1(x) = x^2 + q1 x + q0:
            let q1 = fp.sub(c3, g1.c[1], ops);
            let q0 = fp.sub(fp.sub(c2, g1.c[0], ops), fp.mul(g1.c[1], q1, ops), ops);

            // Explicit irreducibility certification: disc(q_rem) = q1^2 - 4*q0 must be QNR!
            let four_q0 = fp.dbl(fp.dbl(q0, ops), ops);
            let disc_q = fp.sub(fp.sqr(q1, ops), four_q0, ops);
            if tables.chi[disc_q as usize] != -1 {
                return SplitOutcome::Rejected {
                    prefilter_rejected: false,
                };
            }

            // Reduce v(x) mod q_rem(x):
            let q_poly = Poly::from_slice(&[q0, q1, 1]);
            let v_rem = v.rem(&q_poly, fp, ops);
            let v0 = v_rem.c[0];
            let v1 = v_rem.c[1];
            let half = (fp.p - 1) / 2;
            let (quad_v_can, quad_sign) = if v0 == 0 && v1 == 0 {
                ([0, 0], 0i8)
            } else if v1 != 0 {
                if v1 <= half {
                    ([v0, v1], 1i8)
                } else {
                    ([fp.neg(v0, ops), fp.neg(v1, ops)], -1i8)
                }
            } else if v0 <= half {
                ([v0, 0], 1i8)
            } else {
                ([fp.neg(v0, ops), 0], -1i8)
            };

            SplitOutcome::Quad1Lp {
                linear_roots: lin_roots,
                quad_u: [q0, q1],
                quad_v_can,
                quad_sign,
            }
        }
    }
}
