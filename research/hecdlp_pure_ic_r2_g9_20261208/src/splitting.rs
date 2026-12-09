//! Frozen Round-1 Pure-IC divisor splitting oracles AND Round-2 Lead R2-L2:
//! Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness Oracle (`P_B(x) mod T_U`).

use std::collections::BTreeMap;

use crate::field::{Fp, OpCounter};
use crate::jacobian::{Div9, HypCurve9};
use crate::poly::{build_factor_base_product, Poly, SubproductTree};
use crate::u256::Rng64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    BaselineB1PelletCz,
    FrobeniusB1Only,
    Quad1Lp,
    Quad2Lp,
    EngeGaudryB2,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PrimePlace {
    Deg1 {
        x: u64,
        y_canon: u64,
    },
    Deg2 {
        q1: u64,
        q0: u64,
        v1_canon: u64,
        v0_canon: u64,
    },
}

#[derive(Clone, Debug)]
pub struct SplitDecomposition {
    pub terms: Vec<(PrimePlace, i64)>,
    pub two_torsion_deg: usize,
    pub num_quadratics: usize,
}

/// Classification produced by `R2-L2` Bernstein Remainder-Tree Batch Oracle without per-candidate `x^p mod u_j`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BatchClass {
    ZeroLp,
    Deg1OneLp,
    Deg1TwoLp,
    Quad1Lp,
    Quad2Lp,
    EngeGaudryB2,
    Unsmooth,
}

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
    for i in (0..deg_place).rev() {
        if pos[i] < neg[i] {
            return (pos, 1);
        }
        if pos[i] > neg[i] {
            return (neg, -1);
        }
    }
    unreachable!("odd prime cannot have v == -v for nonzero v");
}

pub fn is_irreducible_quadratic(q2: &Poly, fp: &Fp, ops: &mut OpCounter) -> bool {
    if q2.deg() != 2 || q2.lead() != 1 {
        return false;
    }
    let q1 = q2.coeff(1);
    let q0 = q2.coeff(0);
    let disc = fp.sub(fp.sqr(q1, ops), fp.mul(4 % fp.p, q0, ops), ops);
    disc != 0 && fp.legendre(disc, ops) == -1
}

/// Frozen Round-1 Pure-IC splitting oracle for arbitrary `(u(x), v_eval(x))` with `u | (f - v^2)`.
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
        SplitMode::EngeGaudryB2 => usize::MAX,
    };

    let mut raw_lin: Vec<(u64, usize)> = Vec::new();
    let mut raw_quad_polys: Vec<(Poly, Poly, usize)> = Vec::new();
    let mut total_quads = 0usize;
    let x_poly = Poly::x(fp.p);

    for (w, mult) in sqf_parts {
        if w.deg() <= 0 {
            continue;
        }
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
            if max_quads == 0 || (rem1.deg() & 1) != 0 {
                return None;
            }
            let n_q = (rem1.deg() as usize) / 2;
            if total_quads + n_q * mult > max_quads {
                return None;
            }
            if n_q == 1 {
                // Degree-2 cofactor with zero linear roots is automatically an irreducible quadratic!
                total_quads += mult;
                raw_quad_polys.push((rem1, h1, mult));
            } else {
                let h1_mod = h1.rem(&rem1, fp, ops);
                let h2 = h1_mod.compose_mod(&h1_mod, &rem1, fp, ops);
                let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem1, fp, ops);
                if g2.deg() != rem1.deg() {
                    return None;
                }
                total_quads += n_q * mult;
                raw_quad_polys.push((g2, h1_mod, mult));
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

    orient_extracted_places(
        curve,
        v_eval,
        &raw_lin,
        &raw_quad_polys,
        total_quads,
        rng,
        ops,
    )
}

fn orient_extracted_places(
    curve: &HypCurve9,
    v_eval: &Poly,
    raw_lin: &[(u64, usize)],
    raw_quad_polys: &[(Poly, Poly, usize)],
    total_quads: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    let fp = &curve.fp;
    let mut term_map: BTreeMap<PrimePlace, i64> = BTreeMap::new();
    let mut two_torsion_deg = 0usize;

    for &(x0, mult) in raw_lin {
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
        let place = PrimePlace::Deg1 { x: x0, y_canon };
        *term_map.entry(place).or_insert(0) += sign * (mult as i64);
    }

    for (g2, h1_g2, mult) in raw_quad_polys {
        let mut quads = Vec::with_capacity((g2.deg() as usize) / 2);
        cz_split_deg2(g2, h1_g2, &mut quads, rng, fp, ops);
        for q2 in quads {
            assert!(
                is_irreducible_quadratic(&q2, fp, ops),
                "Extracted quadratic failed irreducibility check"
            );
            let v_rem = v_eval.rem(&q2, fp, ops);
            let (canon_c, sign) = canonicalize_v_mod_place(&v_rem, 2, fp.p);
            if sign == 0 {
                two_torsion_deg += 2 * mult;
                continue;
            }
            let v_canon_poly = Poly::from_vec(canon_c.clone(), fp.p);
            assert_eq!(
                v_canon_poly.sqr(fp, ops).rem(&q2, fp, ops),
                curve.f.rem(&q2, fp, ops),
                "Canonical quadratic V_0^2 != f mod Q_2"
            );
            let place = PrimePlace::Deg2 {
                q1: q2.coeff(1),
                q0: q2.coeff(0),
                v1_canon: canon_c[1],
                v0_canon: canon_c[0],
            };
            *term_map.entry(place).or_insert(0) += sign * (*mult as i64);
        }
    }

    let terms: Vec<(PrimePlace, i64)> = term_map.into_iter().filter(|&(_, c)| c != 0).collect();
    Some(SplitDecomposition {
        terms,
        two_torsion_deg,
        num_quadratics: total_quads,
    })
}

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
        });
    }
    if um.discriminant_legendre(fp, ops) != 1 {
        return None;
    }
    if Poly::pow_x_mod(fp.p, &um, fp, ops) != Poly::x(fp.p) {
        return None;
    }
    let mut roots = Vec::with_capacity(um.deg() as usize);
    cz_split_deg1(&um, &mut roots, rng, fp, ops);
    let raw_lin: Vec<(u64, usize)> = roots.into_iter().map(|r| (r, 1)).collect();
    orient_extracted_places(curve, v_eval, &raw_lin, &[], 0, rng, ops)
}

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
        let s = fp.sqrt(disc, ops).expect("split quadratic has square disc");
        let inv2 = fp.p.div_ceil(2);
        out.push(fp.mul(fp.sub(s, b, ops), inv2, ops));
        out.push(fp.mul(fp.neg(fp.add(b, s, ops), ops), inv2, ops));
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

// -----------------------------------------------------------------------------
// R2-L2: Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness Oracle
// -----------------------------------------------------------------------------

pub struct RemainderTreeOracle {
    pub p_fb: Poly,
    pub fb_xs: Vec<u64>,
    pub setup_fpm: u64,
}

impl RemainderTreeOracle {
    /// Cold setup: precompute `P_B(x) = prod_{x_i in B} (x - x_i)` once (charged to `ops`).
    pub fn build(fb: &[(u64, u64)], fp: &Fp, ops: &mut OpCounter) -> Self {
        let before = *ops;
        let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
        let p_fb = build_factor_base_product(&fb_xs, fp, ops);
        let setup_fpm = ops.delta_since(&before).fpm();
        Self {
            p_fb,
            fb_xs,
            setup_fpm,
        }
    }

    /// Propagate `P_B(x)` down a binary subproduct tree `T_U` over `M` candidate `(u_j, v_j)` pairs
    /// and batch-classify `0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, `Quad-2LP`, and `EngeGaudryB2`
    /// WITHOUT computing per-candidate `x^p mod u_j` on the full degree-9 polynomial!
    pub fn batch_split_candidates(
        &self,
        curve: &HypCurve9,
        candidates: &[(Poly, Poly)],
        allow_full_b2: bool,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
        if candidates.is_empty() {
            return Vec::new();
        }
        let fp = &curve.fp;
        let x_poly = Poly::x(fp.p);
        let us: Vec<Poly> = candidates.iter().map(|(u, _)| u.clone()).collect();
        let tree = SubproductTree::build(&us, fp, ops);
        let rems = tree.remainders(&self.p_fb, fp, ops);

        let mut results = Vec::with_capacity(candidates.len());
        for ((u, v), rem_j) in candidates.iter().zip(rems.iter()) {
            if u.deg() <= 0 {
                results.push((BatchClass::Unsmooth, None));
                continue;
            }
            // Extract all distinct FB linear factors in ONE gcd(P_B mod u_j, u_j)!
            let g_fb = rem_j.gcd(u, fp, ops);
            let mut lin_part = g_fb.clone();
            let mut cof = if g_fb.deg() == 0 {
                u.clone()
            } else if g_fb.deg() == u.deg() {
                Poly::one(fp.p)
            } else {
                u.div_rem(&g_fb, fp, ops).0
            };

            // Strip any repeated FB linear roots (`(x - x_i)^2 | u_j`) by gcd(cof, g_fb).
            let mut mult_lin: Vec<(u64, usize)> = Vec::new();
            if g_fb.deg() > 0 && cof.deg() > 0 {
                let mut g_rep = cof.gcd(&g_fb, fp, ops);
                while g_rep.deg() > 0 {
                    cof = cof.div_rem(&g_rep, fp, ops).0;
                    let mut rep_roots = Vec::new();
                    cz_split_deg1(&g_rep, &mut rep_roots, rng, fp, ops);
                    for rx in rep_roots {
                        mult_lin.push((rx, 1));
                    }
                    g_rep = cof.gcd(&g_fb, fp, ops);
                }
            }

            let d_c = cof.deg().max(0) as usize;
            let mut extra_quads: Vec<(Poly, Poly, usize)> = Vec::new();
            let class = match d_c {
                0 => BatchClass::ZeroLp,
                1 => {
                    // Single linear cofactor (deg 1): root is `-cof[0]`, zero Frobenius!
                    mult_lin.push((fp.neg(cof.coeff(0), ops), 1));
                    BatchClass::Deg1OneLp
                }
                2 => {
                    let b = cof.coeff(1);
                    let c = cof.coeff(0);
                    let disc = fp.sub(fp.sqr(b, ops), fp.mul(4 % fp.p, c, ops), ops);
                    if disc == 0 {
                        let root = fp.mul(fp.neg(b, ops), fp.p.div_ceil(2), ops);
                        mult_lin.push((root, 2));
                        BatchClass::Deg1TwoLp
                    } else if fp.legendre(disc, ops) == 1 {
                        let s = fp.sqrt(disc, ops).unwrap();
                        let inv2 = fp.p.div_ceil(2);
                        mult_lin.push((fp.mul(fp.sub(s, b, ops), inv2, ops), 1));
                        mult_lin.push((fp.mul(fp.neg(fp.add(b, s, ops), ops), inv2, ops), 1));
                        BatchClass::Deg1TwoLp
                    } else {
                        // Guaranteed irreducible quadratic (`Quad-1LP`) with ZERO Frobenius!
                        extra_quads.push((cof.monic(fp, ops), Poly::zero(fp.p), 1));
                        BatchClass::Quad1Lp
                    }
                }
                4 => {
                    // Pellet prefilter on TINY degree-4 cofactor: (2, 2) and (1^4) have chi(disc) == +1!
                    // (Squarefree check first; repeated quadratic q^2 has gcd(c, c') of deg 2.)
                    let dc = cof.deriv(fp, ops);
                    let g_sq = cof.gcd(&dc, fp, ops);
                    if g_sq.deg() == 2 {
                        let q2 = g_sq.monic(fp, ops);
                        if is_irreducible_quadratic(&q2, fp, ops) {
                            extra_quads.push((q2, Poly::zero(fp.p), 2));
                            BatchClass::Quad2Lp
                        } else {
                            BatchClass::Unsmooth
                        }
                    } else if g_sq.deg() == 0 && cof.discriminant_legendre(fp, ops) == 1 {
                        // Tiny degree-4 Frobenius x^p mod cof (much cheaper than deg-9!).
                        let h1_c = Poly::pow_x_mod(fp.p, &cof, fp, ops);
                        let g1_c = h1_c.sub(&x_poly, fp, ops).gcd(&cof, fp, ops);
                        if g1_c.deg() == 0 {
                            let h2_c = h1_c.compose_mod(&h1_c, &cof, fp, ops);
                            if h2_c == x_poly {
                                extra_quads.push((cof.monic(fp, ops), h1_c, 1));
                                BatchClass::Quad2Lp
                            } else {
                                BatchClass::Unsmooth
                            }
                        } else if g1_c.deg() == 4 {
                            let mut rts = Vec::new();
                            cz_split_deg1(&g1_c, &mut rts, rng, fp, ops);
                            for rx in rts {
                                mult_lin.push((rx, 1));
                            }
                            BatchClass::Deg1TwoLp
                        } else {
                            BatchClass::Unsmooth
                        }
                    } else {
                        BatchClass::Unsmooth
                    }
                }
                6 | 8 if allow_full_b2 => {
                    // Full B=2 fallback ONLY on the reduced cofactor `cof` (already stripped of FB roots!).
                    let sqf = cof.squarefree_decomp(fp, ops);
                    let mut ok_b2 = true;
                    for (w, mult) in sqf {
                        if w.deg() <= 0 {
                            continue;
                        }
                        if (w.deg() & 1) != 0 {
                            let h1_w = Poly::pow_x_mod(fp.p, &w, fp, ops);
                            let g1_w = h1_w.sub(&x_poly, fp, ops).gcd(&w, fp, ops);
                            let rem_w = if g1_w.deg() == 0 {
                                w.clone()
                            } else {
                                w.div_rem(&g1_w, fp, ops).0
                            };
                            if (rem_w.deg() & 1) != 0 {
                                ok_b2 = false;
                                break;
                            }
                            if g1_w.deg() > 0 {
                                let mut rts = Vec::new();
                                cz_split_deg1(&g1_w, &mut rts, rng, fp, ops);
                                for rx in rts {
                                    mult_lin.push((rx, mult));
                                }
                            }
                            if rem_w.deg() == 2 {
                                extra_quads.push((rem_w.monic(fp, ops), h1_w, mult));
                            } else if rem_w.deg() > 2 {
                                let h1_m = h1_w.rem(&rem_w, fp, ops);
                                let h2_m = h1_m.compose_mod(&h1_m, &rem_w, fp, ops);
                                let g2_m = h2_m.sub(&x_poly, fp, ops).gcd(&rem_w, fp, ops);
                                if g2_m.deg() != rem_w.deg() {
                                    ok_b2 = false;
                                    break;
                                }
                                extra_quads.push((g2_m, h1_m, mult));
                            }
                        } else {
                            let h1_w = Poly::pow_x_mod(fp.p, &w, fp, ops);
                            let g1_w = h1_w.sub(&x_poly, fp, ops).gcd(&w, fp, ops);
                            if g1_w.deg() > 0 {
                                let mut rts = Vec::new();
                                cz_split_deg1(&g1_w, &mut rts, rng, fp, ops);
                                for rx in rts {
                                    mult_lin.push((rx, mult));
                                }
                            }
                            let rem_w = if g1_w.deg() == 0 {
                                w.clone()
                            } else if g1_w.deg() == w.deg() {
                                Poly::one(fp.p)
                            } else {
                                w.div_rem(&g1_w, fp, ops).0
                            };
                            if rem_w.deg() > 0 {
                                if (rem_w.deg() & 1) != 0 {
                                    ok_b2 = false;
                                    break;
                                }
                                if rem_w.deg() == 2 {
                                    extra_quads.push((rem_w.monic(fp, ops), h1_w, mult));
                                } else {
                                    let h1_m = h1_w.rem(&rem_w, fp, ops);
                                    let h2_m = h1_m.compose_mod(&h1_m, &rem_w, fp, ops);
                                    let g2_m = h2_m.sub(&x_poly, fp, ops).gcd(&rem_w, fp, ops);
                                    if g2_m.deg() != rem_w.deg() {
                                        ok_b2 = false;
                                        break;
                                    }
                                    extra_quads.push((g2_m, h1_m, mult));
                                }
                            }
                        }
                    }
                    if ok_b2 {
                        BatchClass::EngeGaudryB2
                    } else {
                        BatchClass::Unsmooth
                    }
                }
                _ => BatchClass::Unsmooth,
            };

            if class == BatchClass::Unsmooth {
                results.push((BatchClass::Unsmooth, None));
                continue;
            }

            if lin_part.deg() > 0 {
                let mut fb_roots = Vec::with_capacity(lin_part.deg() as usize);
                cz_split_deg1(&lin_part, &mut fb_roots, rng, fp, ops);
                for rx in fb_roots {
                    mult_lin.push((rx, 1));
                }
            }
            lin_part.c.clear();
            let total_q: usize = extra_quads
                .iter()
                .map(|(q, _, m)| ((q.deg() as usize) / 2) * (*m))
                .sum();
            let decomp =
                orient_extracted_places(curve, v, &mult_lin, &extra_quads, total_q, rng, ops);
            results.push((class, decomp));
        }
        results
    }
}

#[derive(Clone, Debug)]
pub struct BatchCrossoverPoint {
    pub batch_m: usize,
    pub total_candidates: usize,
    pub smooth_hits: usize,
    pub cold_setup_fpm: u64,
    pub total_fpm: u64,
    pub fpm_per_candidate: f64,
    pub fpm_per_rel: f64,
    pub frozen_r1_quad2lp_fpm_per_cand: f64,
    pub frozen_r1_b2_fpm_per_cand: f64,
}

/// Measure honest cold-charged `FPM/cand` and `FPM/rel` crossover across `M in {1, 4, 16, 64, 256}`
/// vs `Frozen-R1-Quad2LP-IC` and `Frozen-R1-EngeGaudry-B2-IC` on identical candidate divisors!
pub fn benchmark_remainder_tree_crossover(
    curve: &HypCurve9,
    n_candidates: usize,
    seed: u64,
) -> Vec<BatchCrossoverPoint> {
    let mut rng = Rng64::new(seed ^ 0xB2B2_0009 ^ curve.fp.p);
    let mut setup_ops = OpCounter::default();
    let fb = curve.factor_base_deg1(&mut setup_ops);

    let mut cands = Vec::with_capacity(n_candidates);
    for _ in 0..n_candidates {
        let d = curve.random_divisor(&mut rng, &mut setup_ops);
        cands.push((d.u, d.v));
    }

    // Frozen Round-1 Quad-2LP baseline on the exact same candidates.
    let mut ops_r1_q2 = OpCounter::default();
    let mut rng_q2 = Rng64::new(seed ^ 0x1111);
    for (u, v) in &cands {
        let _ =
            split_polynomial_divisor(curve, u, v, SplitMode::Quad2Lp, &mut rng_q2, &mut ops_r1_q2);
    }
    let r1_q2_per_cand = (ops_r1_q2.fpm() as f64) / (n_candidates as f64);

    // Frozen Round-1 Enge-Gaudry B=2 baseline on the exact same candidates.
    let mut ops_r1_b2 = OpCounter::default();
    let mut rng_b2 = Rng64::new(seed ^ 0x2222);
    for (u, v) in &cands {
        let _ = split_polynomial_divisor(
            curve,
            u,
            v,
            SplitMode::EngeGaudryB2,
            &mut rng_b2,
            &mut ops_r1_b2,
        );
    }
    let r1_b2_per_cand = (ops_r1_b2.fpm() as f64) / (n_candidates as f64);

    let mut out = Vec::new();
    for &batch_m in &[1usize, 4, 16, 64, 256] {
        let mut ops = OpCounter::default();
        let oracle = RemainderTreeOracle::build(&fb, &curve.fp, &mut ops);
        let mut rng_batch = Rng64::new(seed ^ (batch_m as u64));
        let mut hits = 0usize;
        for chunk in cands.chunks(batch_m) {
            let res = oracle.batch_split_candidates(curve, chunk, true, &mut rng_batch, &mut ops);
            hits += res.iter().filter(|(_, d)| d.is_some()).count();
        }
        let tot_fpm = ops.fpm();
        out.push(BatchCrossoverPoint {
            batch_m,
            total_candidates: n_candidates,
            smooth_hits: hits,
            cold_setup_fpm: oracle.setup_fpm,
            total_fpm: tot_fpm,
            fpm_per_candidate: (tot_fpm as f64) / (n_candidates as f64),
            fpm_per_rel: if hits > 0 {
                (tot_fpm as f64) / (hits as f64)
            } else {
                0.0
            },
            frozen_r1_quad2lp_fpm_per_cand: r1_q2_per_cand,
            frozen_r1_b2_fpm_per_cand: r1_b2_per_cand,
        });
    }
    out
}
