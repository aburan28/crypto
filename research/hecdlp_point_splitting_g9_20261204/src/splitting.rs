//! Lead G9-L1 & Baseline-IC point-splitting oracles on `Jac(C_9)(F_p)`:
//! - `BaselineB1PelletCz`: Pellet discriminant-squareness prefilter + `x^p mod u` + CZ (`1 / 362,880`).
//! - `FrobeniusCompositionChain`: `h_1 = x^p mod w`, `g_1 = gcd(h_1 - x, w)`,
//!   `h_2 = h_1(h_1) mod (w/g_1)`, `g_2 = gcd(h_2 - x, w/g_1)`, and optional `h_3 = h_1(h_2) mod w_rem`,
//!   supporting `B1Only`, `Quad1Lp` (`37x`), `Quad2Lp` (`415x`), `EngeGaudryB2` (`2,620x`), and
//!   `EngeGaudryB3` with verified quadratic irreducibility and canonical `+-V_0` orientation.

use crate::field::{Fp, OpCounter};
use crate::jacobian::{Div9, HypCurve9};
use crate::poly::Poly;
use crate::u256::Rng64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    BaselineB1PelletCz,
    FrobeniusB1Only,
    Quad1Lp,
    Quad2Lp,
    EngeGaudryB2,
    EngeGaudryB3,
}

/// Canonical prime divisor representative on `C_9 / F_p` (modulo hyperelliptic involution `+-1`).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PrimePlace {
    /// Degree-1 non-Weierstrass place `[x - x0, +y_canon]` with `1 <= y_canon <= (p-1)/2`.
    Deg1 { x: u64, y_canon: u64 },
    /// Degree-2 irreducible place `[x^2 + q1*x + q0, v1_canon*x + v0_canon]` with `disc < 0` in Legendre.
    Deg2 {
        q1: u64,
        q0: u64,
        v1_canon: u64,
        v0_canon: u64,
    },
    /// Degree-3 irreducible place `[x^3 + c2*x^2 + c1*x + c0, v2*x^2 + v1*x + v0]` (`B=3` census/mode).
    Deg3 {
        c2: u64,
        c1: u64,
        c0: u64,
        v2_canon: u64,
        v1_canon: u64,
        v0_canon: u64,
    },
}

/// Exact signed prime-divisor decomposition of an effective or reduced divisor `[u(x), v(x)]`.
#[derive(Clone, Debug)]
pub struct SplitDecomposition {
    pub terms: Vec<(PrimePlace, i64)>,
    pub two_torsion_deg: usize,
    pub num_quadratics: usize,
    pub num_cubics: usize,
}

/// Canonicalize `(v_coeffs)` vs `(-v_coeffs mod p)` lexicographically from highest coefficient down.
/// Returns `(canonical_coeffs, sign)` with `sign in {+1, -1}`, or `sign = 0` if identically zero (`2`-torsion).
pub fn canonicalize_v_mod_place(v_rem: &Poly, deg_place: usize, p: u64) -> (Vec<u64>, i64) {
    let mut pos = vec![0u64; deg_place];
    let mut all_zero = true;
    for (i, slot) in pos.iter_mut().enumerate() {
        let c = v_rem.coeff(i) % p;
        *slot = c;
        if c != 0 {
            all_zero = false;
        }
    }
    if all_zero {
        return (pos, 0);
    }
    let neg: Vec<u64> = pos
        .iter()
        .map(|&c| if c == 0 { 0 } else { p - c })
        .collect();
    // Compare from highest degree down for canonical uniqueness.
    for i in (0..deg_place).rev() {
        if pos[i] < neg[i] {
            return (pos, 1);
        }
        if pos[i] > neg[i] {
            return (neg, -1);
        }
    }
    unreachable!("odd prime p cannot have v == -v for non-zero v");
}

/// Explicitly verify that `q2(x) = x^2 + q1*x + q0` is monic of degree 2 with NO `F_p` roots.
pub fn is_irreducible_quadratic(q2: &Poly, fp: &Fp, ops: &mut OpCounter) -> bool {
    if q2.deg() != 2 || q2.lead() != 1 {
        return false;
    }
    let q1 = q2.coeff(1);
    let q0 = q2.coeff(0);
    let q1_sq = fp.sqr(q1, ops);
    let four_q0 = fp.mul(4 % fp.p, q0, ops);
    let disc = fp.sub(q1_sq, four_q0, ops);
    if disc == 0 {
        return false;
    }
    fp.legendre(disc, ops) == -1
}

/// Split an arbitrary monic polynomial `u(x)` + curve polynomial `v_eval(x)` satisfying
/// `u(x) | (f_{19}(x) - v_eval(x)^2)` according to `mode`.
pub fn split_polynomial_divisor(
    curve: &HypCurve9,
    u: &Poly,
    v_eval: &Poly,
    mode: SplitMode,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    let fp = &curve.fp;
    if u.deg() <= 0 {
        return Some(SplitDecomposition {
            terms: Vec::new(),
            two_torsion_deg: 0,
            num_quadratics: 0,
            num_cubics: 0,
        });
    }

    if mode == SplitMode::BaselineB1PelletCz {
        return split_baseline_b1_pellet_cz(curve, u, v_eval, rng, ops);
    }

    let sqf_parts = u.squarefree_decomp(fp, ops);
    let max_quads = match mode {
        SplitMode::BaselineB1PelletCz | SplitMode::FrobeniusB1Only => 0usize,
        SplitMode::Quad1Lp => 1usize,
        SplitMode::Quad2Lp => 2usize,
        SplitMode::EngeGaudryB2 | SplitMode::EngeGaudryB3 => usize::MAX,
    };
    let allow_cubics = mode == SplitMode::EngeGaudryB3;

    let mut raw_lin: Vec<(u64, usize)> = Vec::new();
    let mut raw_quad_polys: Vec<(Poly, Poly, usize)> = Vec::new();
    let mut raw_cubic_polys: Vec<(Poly, Poly, usize)> = Vec::new();
    let mut total_quads = 0usize;
    let mut total_cubics = 0usize;

    let x_poly = Poly::x(fp.p);

    for (w, mult) in sqf_parts {
        if w.deg() <= 0 {
            continue;
        }
        // Step 1: h_1(x) = x^p mod w(x), g_1(x) = gcd(h_1(x) - x, w(x)).
        let h1 = Poly::pow_x_mod(fp.p, &w, fp, ops);
        let g1 = h1.sub(&x_poly, fp, ops).gcd(&w, fp, ops);
        let rem1 = if g1.deg() == 0 {
            w.clone()
        } else if g1.deg() == w.deg() {
            Poly::one(fp.p)
        } else {
            w.div_rem(&g1, fp, ops).0
        };

        if rem1.deg() > 0 {
            if max_quads == 0 {
                return None;
            }
            if !allow_cubics && (rem1.deg() & 1) != 0 {
                // Odd remaining degree cannot be a product of quadratics!
                return None;
            }
            if !allow_cubics {
                let n_q = (rem1.deg() as usize) / 2;
                if total_quads + n_q * mult > max_quads {
                    return None;
                }
            }
            // Step 2: h_2(x) = h_1(h_1(x)) mod rem1(x) via Horner modular composition!
            let h1_mod = h1.rem(&rem1, fp, ops);
            let h2 = h1_mod.compose_mod(&h1_mod, &rem1, fp, ops);
            let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem1, fp, ops);

            if !allow_cubics {
                if g2.deg() != rem1.deg() {
                    return None;
                }
                let n_q = (g2.deg() as usize) / 2;
                total_quads += n_q * mult;
                raw_quad_polys.push((g2, h1_mod, mult));
            } else {
                let rem2 = if g2.deg() == 0 {
                    rem1.clone()
                } else if g2.deg() == rem1.deg() {
                    Poly::one(fp.p)
                } else {
                    rem1.div_rem(&g2, fp, ops).0
                };
                if g2.deg() > 0 {
                    total_quads += ((g2.deg() as usize) / 2) * mult;
                    let h1_g2 = h1_mod.rem(&g2, fp, ops);
                    raw_quad_polys.push((g2, h1_g2, mult));
                }
                if rem2.deg() > 0 {
                    if (rem2.deg() % 3) != 0 {
                        return None;
                    }
                    let h1_r2 = h1_mod.rem(&rem2, fp, ops);
                    let h2_r2 = h2.rem(&rem2, fp, ops);
                    let h3 = h1_r2.compose_mod(&h2_r2, &rem2, fp, ops);
                    let g3 = h3.sub(&x_poly, fp, ops).gcd(&rem2, fp, ops);
                    if g3.deg() != rem2.deg() {
                        return None;
                    }
                    total_cubics += ((g3.deg() as usize) / 3) * mult;
                    raw_cubic_polys.push((g3, h1_r2, mult));
                }
            }
        }

        if g1.deg() > 0 {
            let mut roots = Vec::with_capacity(g1.deg() as usize);
            cz_split_deg1(&g1, &mut roots, rng, fp, ops);
            for r_x in roots {
                raw_lin.push((r_x, mult));
            }
        }
    }

    // Extract and orient all prime places only AFTER smoothness passes!
    let mut term_map: std::collections::BTreeMap<PrimePlace, i64> =
        std::collections::BTreeMap::new();
    let mut two_torsion_deg = 0usize;

    for (x0, mult) in raw_lin {
        let y_val = v_eval.eval(x0, fp, ops);
        if y_val == 0 {
            two_torsion_deg += mult;
            continue;
        }
        let neg_y = fp.neg(y_val, ops);
        let (y_canon, sign) = if y_val <= neg_y {
            (y_val, 1i64)
        } else {
            (neg_y, -1i64)
        };
        // Sanity check y_canon^2 == f(x0) mod p.
        debug_assert_eq!(fp.sqr(y_canon, ops), curve.f.eval(x0, fp, ops));
        let place = PrimePlace::Deg1 { x: x0, y_canon };
        *term_map.entry(place).or_insert(0) += sign * (mult as i64);
    }

    for (g2, h1_g2, mult) in raw_quad_polys {
        let mut quads = Vec::with_capacity((g2.deg() as usize) / 2);
        cz_split_deg2(&g2, &h1_g2, &mut quads, rng, fp, ops);
        for q2 in quads {
            // Mandatory verifier gate: explicitly verify irreducibility (`deg == 2`, no F_p roots)!
            assert!(
                is_irreducible_quadratic(&q2, fp, ops),
                "Extracted quadratic {:?} failed irreducibility check",
                q2
            );
            let v_rem = v_eval.rem(&q2, fp, ops);
            let (canon_c, sign) = canonicalize_v_mod_place(&v_rem, 2, fp.p);
            if sign == 0 {
                two_torsion_deg += 2 * mult;
                continue;
            }
            // Verify (+V_0)^2 == f(x) mod Q_2(x)!
            let v_canon_poly = Poly::from_vec(canon_c.clone(), fp.p);
            let v2_mod = v_canon_poly.sqr(fp, ops).rem(&q2, fp, ops);
            let f_mod = curve.f.rem(&q2, fp, ops);
            assert_eq!(
                v2_mod, f_mod,
                "Canonical quadratic V_0^2 != f mod Q_2 on Jac(C_9)"
            );
            let place = PrimePlace::Deg2 {
                q1: q2.coeff(1),
                q0: q2.coeff(0),
                v1_canon: canon_c[1],
                v0_canon: canon_c[0],
            };
            *term_map.entry(place).or_insert(0) += sign * (mult as i64);
        }
    }

    for (g3, h1_g3, mult) in raw_cubic_polys {
        let mut cubics = Vec::with_capacity((g3.deg() as usize) / 3);
        cz_split_deg3(&g3, &h1_g3, &mut cubics, rng, fp, ops);
        for c3 in cubics {
            assert_eq!(c3.deg(), 3);
            let v_rem = v_eval.rem(&c3, fp, ops);
            let (canon_c, sign) = canonicalize_v_mod_place(&v_rem, 3, fp.p);
            if sign == 0 {
                two_torsion_deg += 3 * mult;
                continue;
            }
            let place = PrimePlace::Deg3 {
                c2: c3.coeff(2),
                c1: c3.coeff(1),
                c0: c3.coeff(0),
                v2_canon: canon_c[2],
                v1_canon: canon_c[1],
                v0_canon: canon_c[0],
            };
            *term_map.entry(place).or_insert(0) += sign * (mult as i64);
        }
    }

    let terms: Vec<(PrimePlace, i64)> = term_map.into_iter().filter(|&(_, c)| c != 0).collect();
    Some(SplitDecomposition {
        terms,
        two_torsion_deg,
        num_quadratics: total_quads,
        num_cubics: total_cubics,
    })
}

/// Convenience wrapper for splitting a reduced Mumford divisor `d = [u, v]` on `Jac(C_9)(F_p)`.
pub fn split_divisor(
    curve: &HypCurve9,
    d: &Div9,
    mode: SplitMode,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    split_polynomial_divisor(curve, &d.u, &d.v, mode, rng, ops)
}

fn split_baseline_b1_pellet_cz(
    curve: &HypCurve9,
    u: &Poly,
    v_eval: &Poly,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    let fp = &curve.fp;
    let um = u.monic(fp, ops);
    if um.deg() <= 0 {
        return Some(SplitDecomposition {
            terms: Vec::new(),
            two_torsion_deg: 0,
            num_quadratics: 0,
            num_cubics: 0,
        });
    }
    // Pellet-Stickelberger prefilter: squarefree totally-split u requires chi(disc(u)) == +1!
    let chi = um.discriminant_legendre(fp, ops);
    if chi != 1 {
        return None;
    }
    let xp = Poly::pow_x_mod(fp.p, &um, fp, ops);
    if xp != Poly::x(fp.p) {
        return None;
    }
    let mut roots = Vec::with_capacity(um.deg() as usize);
    cz_split_deg1(&um, &mut roots, rng, fp, ops);
    roots.sort_unstable();
    let mut terms = Vec::with_capacity(roots.len());
    let mut two_torsion_deg = 0usize;
    for x0 in roots {
        let y_val = v_eval.eval(x0, fp, ops);
        if y_val == 0 {
            two_torsion_deg += 1;
            continue;
        }
        let neg_y = fp.neg(y_val, ops);
        let (y_canon, sign) = if y_val <= neg_y {
            (y_val, 1i64)
        } else {
            (neg_y, -1i64)
        };
        terms.push((PrimePlace::Deg1 { x: x0, y_canon }, sign));
    }
    Some(SplitDecomposition {
        terms,
        two_torsion_deg,
        num_quadratics: 0,
        num_cubics: 0,
    })
}

/// Equal-degree degree-1 Cantor-Zassenhaus root extraction for a monic product of distinct linear factors.
pub fn cz_split_deg1(u: &Poly, out: &mut Vec<u64>, rng: &mut Rng64, fp: &Fp, ops: &mut OpCounter) {
    let d = u.deg();
    if d <= 0 {
        return;
    }
    if d == 1 {
        out.push(fp.neg(u.coeff(0), ops));
        return;
    }
    if d == 2 {
        let b = u.coeff(1);
        let c = u.coeff(0);
        let disc = fp.sub(fp.sqr(b, ops), fp.mul(4 % fp.p, c, ops), ops);
        let s = fp
            .sqrt(disc, ops)
            .expect("split quadratic must have square disc");
        let inv2 = fp.p.div_ceil(2);
        let r1 = fp.mul(fp.sub(s, b, ops), inv2, ops);
        let r2 = fp.mul(fp.neg(fp.add(b, s, ops), ops), inv2, ops);
        out.push(r1);
        out.push(r2);
        return;
    }
    let half = (fp.p - 1) / 2;
    loop {
        let a = rng.next_bounded(fp.p);
        let lin = Poly::from_vec(vec![a, 1], fp.p);
        let h = lin.pow_mod(half, u, fp, ops);
        let g = h.sub(&Poly::one(fp.p), fp, ops).gcd(u, fp, ops);
        if g.deg() > 0 && g.deg() < d {
            let q = u.div_rem(&g, fp, ops).0;
            cz_split_deg1(&g, out, rng, fp, ops);
            cz_split_deg1(&q, out, rng, fp, ops);
            return;
        }
    }
}

/// Equal-degree degree-2 Cantor-Zassenhaus splitter for a monic squarefree product of irreducible quadratics.
pub fn cz_split_deg2(
    g2: &Poly,
    h1_mod: &Poly,
    out: &mut Vec<Poly>,
    rng: &mut Rng64,
    fp: &Fp,
    ops: &mut OpCounter,
) {
    let d = g2.deg();
    if d <= 0 {
        return;
    }
    if d == 2 {
        out.push(g2.monic(fp, ops));
        return;
    }
    let half = (fp.p - 1) / 2;
    let d_u = d as usize;
    loop {
        let mut tc = vec![0u64; d_u];
        for slot in &mut tc {
            *slot = rng.next_bounded(fp.p);
        }
        let t = Poly::from_vec(tc, fp.p);
        if t.deg() <= 0 {
            continue;
        }
        // t^{(p^2 - 1)/2} = (t * t^p)^{(p - 1)/2} mod g2, where t^p = t(h1_mod) mod g2!
        let tp = t.compose_mod(h1_mod, g2, fp, ops);
        let norm_t = t.mul(&tp, fp, ops).rem(g2, fp, ops);
        let pow_norm = norm_t.pow_mod(half, g2, fp, ops);
        let factor = pow_norm.sub(&Poly::one(fp.p), fp, ops).gcd(g2, fp, ops);
        if factor.deg() > 0 && factor.deg() < d {
            let quot = g2.div_rem(&factor, fp, ops).0;
            let h1_f = h1_mod.rem(&factor, fp, ops);
            let h1_q = h1_mod.rem(&quot, fp, ops);
            cz_split_deg2(&factor, &h1_f, out, rng, fp, ops);
            cz_split_deg2(&quot, &h1_q, out, rng, fp, ops);
            return;
        }
    }
}

/// Equal-degree degree-3 Cantor-Zassenhaus splitter for a monic squarefree product of irreducible cubics.
pub fn cz_split_deg3(
    g3: &Poly,
    h1_mod: &Poly,
    out: &mut Vec<Poly>,
    rng: &mut Rng64,
    fp: &Fp,
    ops: &mut OpCounter,
) {
    let d = g3.deg();
    if d <= 0 {
        return;
    }
    if d == 3 {
        out.push(g3.monic(fp, ops));
        return;
    }
    let half = (fp.p - 1) / 2;
    let d_u = d as usize;
    loop {
        let mut tc = vec![0u64; d_u];
        for slot in &mut tc {
            *slot = rng.next_bounded(fp.p);
        }
        let t = Poly::from_vec(tc, fp.p);
        if t.deg() <= 0 {
            continue;
        }
        let tp = t.compose_mod(h1_mod, g3, fp, ops);
        let tp2 = tp.compose_mod(h1_mod, g3, fp, ops);
        let norm_t = t
            .mul(&tp, fp, ops)
            .rem(g3, fp, ops)
            .mul(&tp2, fp, ops)
            .rem(g3, fp, ops);
        let pow_norm = norm_t.pow_mod(half, g3, fp, ops);
        let factor = pow_norm.sub(&Poly::one(fp.p), fp, ops).gcd(g3, fp, ops);
        if factor.deg() > 0 && factor.deg() < d {
            let quot = g3.div_rem(&factor, fp, ops).0;
            let h1_f = h1_mod.rem(&factor, fp, ops);
            let h1_q = h1_mod.rem(&quot, fp, ops);
            cz_split_deg3(&factor, &h1_f, out, rng, fp, ops);
            cz_split_deg3(&quot, &h1_q, out, rng, fp, ops);
            return;
        }
    }
}

/// Exact combinatorics in `S_9` (`9! = 362,880`) and empirical splitting census on `Jac(C_9)(F_p)`.
#[derive(Clone, Debug)]
pub struct SplittingCensusReport {
    pub p: u64,
    pub trials: usize,
    pub b1_hits: usize,
    pub pellet_survivors: usize,
    pub quad_1lp_hits: usize,
    pub quad_2lp_hits: usize,
    pub b2_hits: usize,
    pub b3_hits: usize,
    pub b1_pellet_fpm_per_trial: u64,
    pub quad_2lp_fpm_per_trial: u64,
    pub b2_fpm_per_trial: u64,
}

pub const S9_ORDER: usize = 362_880;
pub const S9_B1_COUNT: usize = 1;
pub const S9_QUAD_1LP_CUM: usize = 1 + 36; // 37
pub const S9_QUAD_2LP_CUM: usize = 1 + 36 + 378; // 415
pub const S9_B2_TELEPHONE_I9: usize = 1 + 36 + 378 + 1260 + 945; // 2,620
pub const S9_B3_CUM: usize = 2_620 + 12_768 + 13_440 + 2_240; // 31,068 (all cycle lengths <= 3 in S_9)

/// Run an empirical splitting & op-cost census over `trials` random degree-9 polynomials over `F_p`.
pub fn run_degree9_splitting_census(p: u64, trials: usize, seed: u64) -> SplittingCensusReport {
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ p);
    let x_poly = Poly::x(p);

    let mut b1_hits = 0usize;
    let mut pellet_survivors = 0usize;
    let mut quad_1lp_hits = 0usize;
    let mut quad_2lp_hits = 0usize;
    let mut b2_hits = 0usize;
    let mut b3_hits = 0usize;

    let mut ops_pellet = OpCounter::default();
    let mut ops_q2 = OpCounter::default();
    let mut ops_b2 = OpCounter::default();

    for _ in 0..trials {
        // Sample random monic squarefree degree-9 polynomial over F_p.
        let u = loop {
            let mut c = vec![0u64; 10];
            for item in c.iter_mut().take(9) {
                *item = rng.next_bounded(p);
            }
            c[9] = 1;
            let cand = Poly::from_vec(c, p);
            let mut tmp = OpCounter::default();
            if cand.gcd(&cand.deriv(&fp, &mut tmp), &fp, &mut tmp).deg() == 0 {
                break cand;
            }
        };

        // 1. Pellet + B=1 check cost.
        let chi = u.discriminant_legendre(&fp, &mut ops_pellet);
        if chi == 1 {
            pellet_survivors += 1;
            let xp = Poly::pow_x_mod(p, &u, &fp, &mut ops_pellet);
            if xp == x_poly {
                let mut rts = Vec::new();
                cz_split_deg1(&u, &mut rts, &mut rng, &fp, &mut ops_pellet);
            }
        }

        // 2. Quad-2LP Frobenius composition chain cost.
        {
            let h1 = Poly::pow_x_mod(p, &u, &fp, &mut ops_q2);
            let g1 = h1.sub(&x_poly, &fp, &mut ops_q2).gcd(&u, &fp, &mut ops_q2);
            let d1 = g1.deg() as usize;
            if d1 == 9 {
                b1_hits += 1;
                quad_1lp_hits += 1;
                quad_2lp_hits += 1;
                b2_hits += 1;
                b3_hits += 1;
                let mut rts = Vec::new();
                cz_split_deg1(&g1, &mut rts, &mut rng, &fp, &mut ops_q2);
            } else if d1 == 7 {
                // Remaining degree 2 with no F_p roots is GUARANTEED to be 1 irreducible quadratic!
                quad_1lp_hits += 1;
                quad_2lp_hits += 1;
                b2_hits += 1;
                b3_hits += 1;
                let _q2 = u.div_rem(&g1, &fp, &mut ops_q2).0;
                let mut rts = Vec::new();
                cz_split_deg1(&g1, &mut rts, &mut rng, &fp, &mut ops_q2);
            } else if d1 == 5 {
                let rem4 = u.div_rem(&g1, &fp, &mut ops_q2).0;
                let h1_m = h1.rem(&rem4, &fp, &mut ops_q2);
                let h2 = h1_m.compose_mod(&h1_m, &rem4, &fp, &mut ops_q2);
                let g2 = h2
                    .sub(&x_poly, &fp, &mut ops_q2)
                    .gcd(&rem4, &fp, &mut ops_q2);
                if g2.deg() == 4 {
                    quad_2lp_hits += 1;
                    b2_hits += 1;
                    b3_hits += 1;
                    let mut qs = Vec::new();
                    cz_split_deg2(&g2, &h1_m, &mut qs, &mut rng, &fp, &mut ops_q2);
                    let mut rts = Vec::new();
                    cz_split_deg1(&g1, &mut rts, &mut rng, &fp, &mut ops_q2);
                } else {
                    // Check if rem4 / g2 is cubic for B=3 census (uncounted in q2).
                    let mut dummy = OpCounter::default();
                    check_b3_tail(&u, &g1, &h1, &fp, &mut dummy, &mut b2_hits, &mut b3_hits);
                }
            } else {
                let mut dummy = OpCounter::default();
                check_b3_tail(&u, &g1, &h1, &fp, &mut dummy, &mut b2_hits, &mut b3_hits);
            }
        }

        // 3. Full B=2 Frobenius composition chain cost.
        {
            let h1 = Poly::pow_x_mod(p, &u, &fp, &mut ops_b2);
            let g1 = h1.sub(&x_poly, &fp, &mut ops_b2).gcd(&u, &fp, &mut ops_b2);
            let d1 = g1.deg() as usize;
            if ((9 - d1) & 1) == 0 {
                if d1 == 9 {
                    let mut rts = Vec::new();
                    cz_split_deg1(&g1, &mut rts, &mut rng, &fp, &mut ops_b2);
                } else {
                    let rem = u.div_rem(&g1, &fp, &mut ops_b2).0;
                    let h1_m = h1.rem(&rem, &fp, &mut ops_b2);
                    let h2 = h1_m.compose_mod(&h1_m, &rem, &fp, &mut ops_b2);
                    let g2 = h2
                        .sub(&x_poly, &fp, &mut ops_b2)
                        .gcd(&rem, &fp, &mut ops_b2);
                    if g2.deg() == rem.deg() {
                        let mut qs = Vec::new();
                        cz_split_deg2(&g2, &h1_m, &mut qs, &mut rng, &fp, &mut ops_b2);
                        if d1 > 0 {
                            let mut rts = Vec::new();
                            cz_split_deg1(&g1, &mut rts, &mut rng, &fp, &mut ops_b2);
                        }
                    }
                }
            }
        }
    }

    SplittingCensusReport {
        p,
        trials,
        b1_hits,
        pellet_survivors,
        quad_1lp_hits,
        quad_2lp_hits,
        b2_hits,
        b3_hits,
        b1_pellet_fpm_per_trial: ops_pellet.fpm() / (trials.max(1) as u64),
        quad_2lp_fpm_per_trial: ops_q2.fpm() / (trials.max(1) as u64),
        b2_fpm_per_trial: ops_b2.fpm() / (trials.max(1) as u64),
    }
}

fn check_b3_tail(
    u: &Poly,
    g1: &Poly,
    h1: &Poly,
    fp: &Fp,
    ops: &mut OpCounter,
    b2_hits: &mut usize,
    b3_hits: &mut usize,
) {
    let x_poly = Poly::x(fp.p);
    let rem1 = if g1.deg() == 0 {
        u.clone()
    } else {
        u.div_rem(g1, fp, ops).0
    };
    let h1_m = h1.rem(&rem1, fp, ops);
    let h2 = h1_m.compose_mod(&h1_m, &rem1, fp, ops);
    let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem1, fp, ops);
    if g2.deg() == rem1.deg() {
        *b2_hits += 1;
        *b3_hits += 1;
        return;
    }
    let rem2 = if g2.deg() == 0 {
        rem1
    } else {
        rem1.div_rem(&g2, fp, ops).0
    };
    if (rem2.deg() % 3) != 0 {
        return;
    }
    let h1_r2 = h1_m.rem(&rem2, fp, ops);
    let h2_r2 = h2.rem(&rem2, fp, ops);
    let h3 = h1_r2.compose_mod(&h2_r2, &rem2, fp, ops);
    let g3 = h3.sub(&x_poly, fp, ops).gcd(&rem2, fp, ops);
    if g3.deg() == rem2.deg() {
        *b3_hits += 1;
    }
}
