//! Genus-5 (`g = 5`) point-splitting oracles:
//! 1. `Baseline-IC` Pellet-Stickelberger (`chi(disc u) = +1`, passing 98.33% false positives!) +
//!    `x^p mod u == x` + Cantor-Zassenhaus (`0LP` and `Deg1-2LP`).
//! 2. **Lead G5-L1**: Frobenius Single-GCD Degree Gate `g_1(x) = gcd(x^p - x mod u, u)` +
//!    Irreducible-Quadratic Large-Prime Splitting (`0LP` + `Quad-1LP` `(1^3, 2)` + `Quad-2LP` `(1, 2, 2)`),
//!    achieving `11x` (`Quad-1LP`) and `26x` (`Quad-2LP`, `21.67%` vs `0.833%`!) relation yield
//!    over a pure degree-1 factor base!

use crate::curve::{Div5, HyperCurve5};
use crate::field::{fp_neg, FieldTables, OpCounter, SplitMix64};
use crate::poly::{
    compose_self_mod_deg4, cubic_roots_det, cz_roots, disc_character, is_irreducible_quadratic,
    split_two_irred_quadratics_det, ModU, Poly,
};

/// Canonicalized irreducible-quadratic prime divisor `[Q_2(x), +-V_0(x)]` on `Jac(C_5)(F_p)`:
/// - `Q_2(x) = x^2 + q1*x + q0` monic irreducible over `F_p` (`chi(q1^2 - 4*q0) == -1`)
/// - Keyed uniquely by `key = (q1 << 32) | q0` because `F_p[x]/(Q_2) ~= F_{p^2}` is a field, so
///   `f_{11}(x) mod Q_2(x)` has at most two square roots `+V_0(x)` and `-V_0(x)`.
/// - `sign` is `+1` if `v_rem = v(x) mod Q_2(x)` matches the canonical lexicographic representative
///   `(v_1, v_0) < (-v_1 mod p, -v_0 mod p)`, `-1` for its hyperelliptic opposite, or `0` for 2-torsion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuadLpTerm {
    pub key: u64,
    pub q1: u64,
    pub q0: u64,
    pub sign: i8,
}

/// Output of splitting a reduced divisor `D = [u, v]` (`1 <= deg u <= 5`).
#[derive(Clone, Debug)]
pub struct SplitDecomposition {
    /// Non-2-torsion degree-1 places `(x, y_actual)`.
    pub deg1_pts: Vec<(u64, u64)>,
    /// Up to 2 irreducible-quadratic prime-divisor large primes (`Quad-1LP` / `Quad-2LP`).
    pub quad_lps: Vec<QuadLpTerm>,
    /// Classification tag (`0LP`, `Quad-1LP`, `Quad-2LP`).
    pub kind: SplitKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitKind {
    ZeroLp,
    Quad1Lp,
    Quad2Lp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum G5L1Mode {
    /// Pure degree-1 `(1^5)` via Frobenius single-GCD gate (`deg g_1 == deg u`).
    ZeroLpOnly,
    /// `(1^5)` + `(1^3, 2)` (`11/120 = 9.17%` at `g=5`, `11x` yield).
    Quad1Lp,
    /// `(1^5)` + `(1^3, 2)` + `(1, 2, 2)` (`26/120 = 21.67%` at `g=5`, `26x` yield).
    Quad2Lp,
}

/// Telemetry counters for point-splitting experiments.
#[derive(Clone, Copy, Debug, Default)]
pub struct SplitStats {
    pub trials: u64,
    pub pellet_survivors: u64,
    pub pellet_false_positives: u64,
    pub split_0lp: u64,
    pub split_quad1lp: u64,
    pub split_quad2lp: u64,
}

/// Orient `[Q_2(x), v(x) mod Q_2(x)]` canonically (`sign in {-1, 0, +1}`).
pub fn canonicalize_quad_lp(q2: &Poly, v_poly: &Poly, p: u64, ops: &mut OpCounter) -> QuadLpTerm {
    debug_assert_eq!(q2.deg(), 2);
    let v_rem = v_poly.rem(q2, p, ops);
    let v0 = if v_rem.n >= 1 { v_rem.c[0] } else { 0 };
    let v1 = if v_rem.n >= 2 { v_rem.c[1] } else { 0 };
    let sign = if v0 == 0 && v1 == 0 {
        0i8
    } else if v1 != 0 {
        if v1 <= (p - 1) / 2 {
            1
        } else {
            -1
        }
    } else if v0 <= (p - 1) / 2 {
        1
    } else {
        -1
    };
    let q1 = q2.c[1];
    let q0 = q2.c[0];
    QuadLpTerm {
        key: (q1 << 32) | q0,
        q1,
        q0,
        sign,
    }
}

/// Baseline-IC point splitter (`genus_ladder.rs` parity):
/// 1. Pellet-Stickelberger discriminant parity prefilter `chi(disc u) == +1`
/// 2. Frobenius complete-splitting test `x^p == x (mod u)`
/// 3. Probabilistic Cantor-Zassenhaus root extraction.
pub fn split_baseline_pellet_cz(
    d: &Div5,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    stats: &mut SplitStats,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    if d.is_identity() {
        return None;
    }
    stats.trials += 1;
    let p = tab.p;
    let (u, v) = d.to_polys();
    let deg = u.deg();
    if deg >= 2 {
        let ch = disc_character(&u, tab, ops);
        if ch != 1 {
            return None;
        }
        stats.pellet_survivors += 1;
    }
    let ctx = ModU::from_poly(p, &u);
    let xp = ctx.pow_xpa(0, p, ops);
    let x_base = ctx.base_xpa(0);
    if xp[..deg] != x_base[..deg] {
        if deg >= 2 {
            stats.pellet_false_positives += 1;
        }
        return None;
    }
    let roots = cz_roots(&u, tab, rng, false, ops)?;
    if roots.len() != deg {
        return None;
    }
    let mut deg1_pts = Vec::with_capacity(deg);
    for r0 in roots {
        let y0 = v.eval(r0, p, ops);
        if y0 != 0 {
            deg1_pts.push((r0, y0));
        }
    }
    stats.split_0lp += 1;
    Some(SplitDecomposition {
        deg1_pts,
        quad_lps: Vec::new(),
        kind: SplitKind::ZeroLp,
    })
}

/// Lead G5-L1: Frobenius Single-GCD Degree Gate + `Quad-1LP` / `Quad-2LP` Point Splitter.
///
/// Computes `h_1(x) = x^p mod u(x)` and ONE `g_1(x) = gcd(h_1(x) - x, u(x))`:
/// - `deg g_1 == deg u` (`5` generically): squarefree `0LP` complete degree-1 split!
/// - `deg u - deg g_1 == 2` (`deg g_1 == 3` at `deg u = 5`): checks `chi(disc(u / g_1)) == -1`
///   (2 muls!), certifying `q_rem = u / g_1` is an irreducible quadratic (`Quad-1LP`) and extracts
///   the 3 linear roots of `g_1` deterministically!
/// - `deg u == 5` and `deg g_1 == 1`: checks `h_1(h_1(x)) == x (mod q_rem)` via 2 degree-4 polynomial
///   multiplications (`compose_self_mod_deg4`, zero `O(log p)` exponentiations!), certifying `q_rem`
///   is a product of two distinct irreducible quadratics (`Quad-2LP`), and splits `q_rem = Q_{2,a} * Q_{2,b}`
///   deterministically via the trace subalgebra `S(x) = h_1(x) + x mod q_rem`!
pub fn split_lead_g5_l1(
    d: &Div5,
    mode: G5L1Mode,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    stats: &mut SplitStats,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    if d.is_identity() {
        return None;
    }
    stats.trials += 1;
    let p = tab.p;
    let (u, v) = d.to_polys();
    let deg = u.deg();
    if deg == 1 {
        let r0 = fp_neg(p, u.c[0], ops);
        let y0 = v.eval(r0, p, ops);
        let mut deg1_pts = Vec::new();
        if y0 != 0 {
            deg1_pts.push((r0, y0));
        }
        stats.split_0lp += 1;
        return Some(SplitDecomposition {
            deg1_pts,
            quad_lps: Vec::new(),
            kind: SplitKind::ZeroLp,
        });
    }

    let ctx = ModU::from_poly(p, &u);
    let h1_res = ctx.pow_xpa(0, p, ops);
    let h1_poly = ctx.to_poly(&h1_res);
    let x_poly = Poly::x_minus(0, p);
    let h1_minus_x = h1_poly.sub(&x_poly, p, ops);

    // Fast shortcut when h1(x) == x: u divides x^p - x directly (deg g_1 == deg u)!
    if h1_minus_x.is_zero() {
        let roots = cz_roots(&u, tab, rng, true, ops)?;
        let mut deg1_pts = Vec::with_capacity(deg);
        for r0 in roots {
            let y0 = v.eval(r0, p, ops);
            if y0 != 0 {
                deg1_pts.push((r0, y0));
            }
        }
        stats.split_0lp += 1;
        return Some(SplitDecomposition {
            deg1_pts,
            quad_lps: Vec::new(),
            kind: SplitKind::ZeroLp,
        });
    }

    if mode == G5L1Mode::ZeroLpOnly {
        return None;
    }

    // Single GCD gate: g_1(x) = gcd(h_1(x) - x, u(x))
    let g1 = u.gcd_monic(&h1_minus_x, p, ops);
    let dg1 = g1.deg();

    // Case 1: Quad-1LP (deg u - deg g_1 == 2, i.e., deg g_1 == 3 when deg u == 5)
    if deg >= 2 && deg - dg1 == 2 {
        let q_rem = u.div_exact_monic(&g1, p, ops);
        // Reject rare repeated-root degeneracies u = (x - r1)^3(x - r2)(x - r3) where q_rem = (x - r1)^2!
        if !is_irreducible_quadratic(&q_rem, tab, ops) {
            return None;
        }
        let roots: Vec<u64> = match dg1 {
            0 => Vec::new(),
            1 => vec![fp_neg(p, g1.c[0], ops)],
            2 => {
                let [r0, r1] = crate::poly::quad_roots_det(g1.c[1], g1.c[0], tab, ops)?;
                vec![r0, r1]
            }
            3 => {
                let [r0, r1, r2] = cubic_roots_det(&g1, tab, ops)?;
                vec![r0, r1, r2]
            }
            _ => cz_roots(&g1, tab, rng, true, ops)?,
        };
        let mut deg1_pts = Vec::with_capacity(dg1);
        for r0 in roots {
            let y0 = v.eval(r0, p, ops);
            if y0 != 0 {
                deg1_pts.push((r0, y0));
            }
        }
        let qlp = canonicalize_quad_lp(&q_rem, &v, p, ops);
        let mut quad_lps = Vec::new();
        if qlp.sign != 0 {
            quad_lps.push(qlp);
        }
        stats.split_quad1lp += 1;
        return Some(SplitDecomposition {
            deg1_pts,
            quad_lps,
            kind: SplitKind::Quad1Lp,
        });
    }

    // Case 2: Quad-2LP (deg u - deg g_1 == 4, i.e., deg g_1 == 1 when deg u == 5, or deg g_1 == 0 when deg u == 4)
    if mode == G5L1Mode::Quad2Lp && deg >= 4 && deg - dg1 == 4 {
        let q_rem = if dg1 == 0 {
            u
        } else {
            u.div_exact_monic(&g1, p, ops)
        };
        let h1_mod_q = h1_poly.rem(&q_rem, p, ops);
        let h2_mod_q = compose_self_mod_deg4(&h1_mod_q, &q_rem, p, ops);
        if h2_mod_q != x_poly {
            return None;
        }
        let [qa, qb] = split_two_irred_quadratics_det(&q_rem, &h1_mod_q, tab, ops)?;
        let mut deg1_pts = Vec::with_capacity(dg1);
        if dg1 == 1 {
            let r0 = fp_neg(p, g1.c[0], ops);
            let y0 = v.eval(r0, p, ops);
            if y0 != 0 {
                deg1_pts.push((r0, y0));
            }
        }
        let mut quad_lps = Vec::with_capacity(2);
        for q2 in [&qa, &qb] {
            let qlp = canonicalize_quad_lp(q2, &v, p, ops);
            if qlp.sign != 0 {
                quad_lps.push(qlp);
            }
        }
        stats.split_quad2lp += 1;
        return Some(SplitDecomposition {
            deg1_pts,
            quad_lps,
            kind: SplitKind::Quad2Lp,
        });
    }

    None
}

/// Standalone point-splitting yield & FPM census across `num_samples` random reduced divisors on `C_5`.
#[derive(Clone, Debug)]
pub struct SplittingCensusReport {
    pub p: u64,
    pub num_samples: u64,
    pub pellet_survivors: u64,
    pub pellet_false_positive_rate: f64,
    pub baseline_0lp_splits: u64,
    pub baseline_fpm_per_trial: f64,
    pub baseline_fpm_per_split: f64,
    pub l1_0lp_splits: u64,
    pub l1_quad1lp_splits: u64,
    pub l1_quad2lp_splits: u64,
    pub l1_total_splits: u64,
    pub l1_yield_multiplier: f64,
    pub l1_fpm_per_trial: f64,
    pub l1_fpm_per_split: f64,
}

pub fn run_splitting_census(
    curve: &HyperCurve5,
    num_samples: u64,
    seed: u64,
) -> SplittingCensusReport {
    let tab = FieldTables::new(curve.p);
    let mut rng_gen = SplitMix64::new(seed ^ 0x1111_2222_3333_4444);
    let mut walk = curve.random_divisor_uncounted(&mut rng_gen);
    let step = curve.random_divisor_uncounted(&mut rng_gen);
    let mut samples = Vec::with_capacity(num_samples as usize);
    let mut dummy_ops = OpCounter::default();
    for _ in 0..num_samples {
        walk = curve.add(&walk, &step, &mut dummy_ops);
        if walk.deg == 5 {
            samples.push(walk);
        }
    }
    let n = samples.len() as u64;

    let mut base_stats = SplitStats::default();
    let mut base_ops = OpCounter::default();
    let mut base_rng = SplitMix64::new(seed ^ 0xAAAA_BBBB);
    for d in &samples {
        let _ = split_baseline_pellet_cz(d, &tab, &mut base_rng, &mut base_stats, &mut base_ops);
    }

    let mut l1_stats = SplitStats::default();
    let mut l1_ops = OpCounter::default();
    let mut l1_rng = SplitMix64::new(seed ^ 0xCCCC_DDDD);
    for d in &samples {
        let _ = split_lead_g5_l1(
            d,
            G5L1Mode::Quad2Lp,
            &tab,
            &mut l1_rng,
            &mut l1_stats,
            &mut l1_ops,
        );
    }

    let l1_total = l1_stats.split_0lp + l1_stats.split_quad1lp + l1_stats.split_quad2lp;
    let fp_rate = if base_stats.pellet_survivors > 0 {
        base_stats.pellet_false_positives as f64 / base_stats.pellet_survivors as f64
    } else {
        0.0
    };
    SplittingCensusReport {
        p: curve.p,
        num_samples: n,
        pellet_survivors: base_stats.pellet_survivors,
        pellet_false_positive_rate: fp_rate,
        baseline_0lp_splits: base_stats.split_0lp,
        baseline_fpm_per_trial: base_ops.fpm() as f64 / (n.max(1) as f64),
        baseline_fpm_per_split: base_ops.fpm() as f64 / (base_stats.split_0lp.max(1) as f64),
        l1_0lp_splits: l1_stats.split_0lp,
        l1_quad1lp_splits: l1_stats.split_quad1lp,
        l1_quad2lp_splits: l1_stats.split_quad2lp,
        l1_total_splits: l1_total,
        l1_yield_multiplier: l1_total as f64 / (base_stats.split_0lp.max(1) as f64),
        l1_fpm_per_trial: l1_ops.fpm() as f64 / (n.max(1) as f64),
        l1_fpm_per_split: l1_ops.fpm() as f64 / (l1_total.max(1) as f64),
    }
}
