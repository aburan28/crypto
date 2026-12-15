//! EXP-AMO-L2 — Riemann–Roch `L(mO)` norm-divisor APS, `m=4` parabola chart.
//!
//! Frozen protocol:
//! `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L2-PROTOCOL.md`
//! (crypto PR #8298). Seed contract:
//! `research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json`. The
//! base draw is shared with EXP-AMO-L4: the same
//! `(fixture_id, replicate, attempt)` streams feed both.
//!
//! Mechanism. A signed zero-sum of four distinct points with distinct
//! abscissae is the zero divisor of a function `f = y - q(x)` in `L(4O)`
//! with `q(x) = αx² + σx + τ`, `α ≠ 0` (the chart normalisation `c₃ ≠ 0`
//! forces `α ≠ 0`; `α = 0` would make the norm cubic, the `m=3` line chart).
//! The norm
//!
//! ```text
//! N_f(X) = q(X)² - (X³ + aX + b) = α²X⁴ + (2ασ-1)X³ + (σ²+2ατ)X² + (2στ-a)X + (τ²-b)
//! ```
//!
//! has the four abscissae as roots, and the membership condition is
//! `N_f | F_V`. Matching the normalised coefficients with the elementary
//! symmetric functions `e₁..e₄` of the roots `(x₀,x₁,x₂,x₃)` gives the
//! relation system
//!
//! ```text
//! e₁α² + 2ασ - 1 = 0
//! e₂α² - σ² - 2ατ = 0
//! e₃α² + 2στ - a = 0
//! e₄α² - τ² + b = 0
//! ```
//!
//! together with the domain constraints `x_i ∈ V` (the full base for the
//! whole-`V` comparison; one part each for the per-part comparison against
//! Split4/Expanded4). The system is solved with the native F4
//! (`f4_fp::solve`); every root is decoded, classified against the boundary
//! charts (`α = 0` degree drop, repeated roots, ordinate zero, `B=0`
//! vertical pairs), and verified by affine group addition and `[d]G = Q`.
//!
//! Why the chart is complete. Four points with distinct abscissae sum to
//! zero iff some `f ∈ L(4O)\{0}` vanishes on all four; such an `f` has pole
//! order exactly 4 at `O`, hence `c₃ ≠ 0`, and then `c₂ ≠ 0` automatically
//! (a `c₂ = 0` representative would be a quadratic in `x` with four roots).
//! Normalising `c₃ = 1` gives `f = x² + c₂y + c₁x + c₀`, i.e. the parabola
//! `y = -(x² + c₁x + c₀)/c₂` with `α = -1/c₂ ≠ 0`. Through four points with
//! distinct abscissae a parabola is unique when it exists (the difference of
//! two would be a quadratic with four roots). So each accepted signed
//! quadruple corresponds to exactly one chart solution.
//!
//! Claim limits. Only the membership/solver presentation changes; mean
//! decomposition supply and yield conservation still apply. No asymptotic,
//! sub-rho or security claim. Every number is `[pcc:unverified]`.

use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};

use crate::cryptanalysis::aps_pair_root_join::{
    BasePoint, Fixture, GroupCtx, Ledger, draw_base, label_sum, validate_fixture,
};
use crate::cryptanalysis::f4_fp::{self, F4Options, Ordering, Poly, Verdict};
use crate::cryptanalysis::prime_fast::{FastCurve, Pt, inv_mod_u64};

// ─────────────────────────────────────────────────────────────────────────
// System construction
// ─────────────────────────────────────────────────────────────────────────

/// Variable indices: `x₀..x₃` = 0..3, `α` = 4, `σ` = 5, `τ` = 6.
const NVARS: usize = 7;
const IALPHA: usize = 4;
const ISIGMA: usize = 5;
const ITAU: usize = 6;

fn exps(spec: &[(usize, u32)]) -> Vec<u32> {
    let mut e = vec![0u32; NVARS];
    for &(v, d) in spec {
        e[v] = d;
    }
    e
}

fn neg_mod(a: u64, p: u64) -> u64 {
    (p - a % p) % p
}

/// Vanishing polynomial `∏(X - v)` over `F_p`, coefficients ascending.
pub fn vanishing_poly(values: &[u64], p: u64) -> Vec<u64> {
    let mut c = vec![0u64; values.len() + 1];
    c[0] = 1;
    let mut deg = 0usize;
    for &v in values {
        deg += 1;
        // multiply by (X - v): new[k] = old[k-1] - v*old[k], descending so
        // old[k-1] is still available.
        for k in (1..=deg).rev() {
            let shifted = c[k - 1];
            let vck = (v * c[k]) % p;
            c[k] = (shifted + p - vck) % p;
        }
        c[0] = (p - (v * c[0]) % p) % p;
    }
    c
}

/// Domain equation `f_domain(x_i) = 0` as an F4 polynomial.
fn domain_equation(values: &[u64], p: u64, var: usize) -> Poly {
    let c = vanishing_poly(values, p);
    c.iter()
        .enumerate()
        .filter(|(_, &coeff)| coeff != 0)
        .map(|(k, &coeff)| (exps(&[(var, k as u32)]), coeff))
        .collect()
}

/// The four link equations in `(x₀..x₃, α, σ, τ)`.
fn link_equations(p: u64, a: u64, b: u64) -> [Poly; 4] {
    // e₁·α² + 2ασ − 1
    let mut eq1: Poly = Vec::new();
    for i in 0..4 {
        eq1.push((exps(&[(i, 1), (IALPHA, 2)]), 1));
    }
    eq1.push((exps(&[(IALPHA, 1), (ISIGMA, 1)]), 2 % p));
    eq1.push((exps(&[]), neg_mod(1, p)));
    // e₂·α² − σ² − 2ατ
    let mut eq2: Poly = Vec::new();
    for i in 0..4 {
        for j in i + 1..4 {
            eq2.push((exps(&[(i, 1), (j, 1), (IALPHA, 2)]), 1));
        }
    }
    eq2.push((exps(&[(ISIGMA, 2)]), neg_mod(1, p)));
    eq2.push((exps(&[(IALPHA, 1), (ITAU, 1)]), neg_mod(2, p)));
    // e₃·α² + 2στ − a
    let mut eq3: Poly = Vec::new();
    for i in 0..4 {
        for j in i + 1..4 {
            for k in j + 1..4 {
                eq3.push((exps(&[(i, 1), (j, 1), (k, 1), (IALPHA, 2)]), 1));
            }
        }
    }
    eq3.push((exps(&[(ISIGMA, 1), (ITAU, 1)]), 2 % p));
    eq3.push((exps(&[]), neg_mod(a, p)));
    // e₄·α² − τ² + b
    let eq4: Poly = vec![
        (exps(&[(0, 1), (1, 1), (2, 1), (3, 1), (IALPHA, 2)]), 1),
        (exps(&[(ITAU, 2)]), neg_mod(1, p)),
        (exps(&[]), b % p),
    ];
    [eq1, eq2, eq3, eq4]
}

/// Build the full L2 system: domain constraints on `x₀..x₃` plus the four
/// link equations.
pub fn build_rr_system(p: u64, a: u64, b: u64, domains: &[Vec<u64>; 4]) -> Vec<Poly> {
    let mut eqs: Vec<Poly> = Vec::with_capacity(8);
    for i in 0..4 {
        eqs.push(domain_equation(&domains[i], p, i));
    }
    eqs.extend(link_equations(p, a, b));
    eqs
}

// ─────────────────────────────────────────────────────────────────────────
// Decoding and classification
// ─────────────────────────────────────────────────────────────────────────

/// Classification of one F4 root.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum RootClass {
    /// Distinct abscissae, verified zero-sum; `informative` when `B ≠ 0`
    /// and `[d]G = Q` verified.
    Verified { informative: bool },
    /// `α = 0`: degree drop to the `m=3` line chart (absent by construction;
    /// the link system forces `e₁α² + 2ασ = 1`).
    DegreeDrop,
    /// Repeated abscissae: not a distinct-x four-point solution.
    RepeatedRoot,
    /// Ordinate zero (two-torsion): sign ambiguous.
    OrdinateZero,
    /// A root that failed numerical verification against the equations.
    Invalid(String),
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DecodedRoot {
    pub class: RootClass,
    pub x: [u64; 4],
    pub alpha: u64,
    pub signs: [i32; 4],
    pub a_label: u64,
    pub b_label: u64,
    pub d: u64,
}

/// Decode and verify one F4 root against the base.
pub fn decode_root(
    curve: &FastCurve,
    g: Pt,
    q: Pt,
    base: &[BasePoint],
    r: u64,
    root: &[u64],
    led: &mut Ledger,
) -> Result<DecodedRoot, String> {
    if root.len() != NVARS {
        return Err("root length".into());
    }
    let x = [root[0], root[1], root[2], root[3]];
    let alpha = root[IALPHA];
    let sigma = root[ISIGMA];
    let tau = root[ITAU];
    let f = &curve.f;
    let p = f.p;

    // numerical verification of the link equations
    let eqs = link_equations(p, f.from_mont(curve.a), f.from_mont(curve.b));
    for eq in &eqs {
        if f4_fp::eval(eq, root, p) != 0 {
            return Ok(DecodedRoot {
                class: RootClass::Invalid("link equation failure".into()),
                x,
                alpha,
                signs: [0; 4],
                a_label: 0,
                b_label: 0,
                d: 0,
            });
        }
    }

    if alpha == 0 {
        return Ok(DecodedRoot {
            class: RootClass::DegreeDrop,
            x,
            alpha,
            signs: [0; 4],
            a_label: 0,
            b_label: 0,
            d: 0,
        });
    }

    // distinct abscissae?
    let mut sorted = x;
    sorted.sort();
    for w in sorted.windows(2) {
        if w[0] == w[1] {
            return Ok(DecodedRoot {
                class: RootClass::RepeatedRoot,
                x,
                alpha,
                signs: [0; 4],
                a_label: 0,
                b_label: 0,
                d: 0,
            });
        }
    }

    // map abscissae to base points; ordinate-zero boundary case
    let mut idx = [usize::MAX; 4];
    for (j, &xj) in x.iter().enumerate() {
        match base.iter().position(|bp| bp.x == xj) {
            Some(i) => idx[j] = i,
            None => {
                return Ok(DecodedRoot {
                    class: RootClass::Invalid("abscissa outside base".into()),
                    x,
                    alpha,
                    signs: [0; 4],
                    a_label: 0,
                    b_label: 0,
                    d: 0,
                });
            }
        }
        if base[idx[j]].y == 0 {
            return Ok(DecodedRoot {
                class: RootClass::OrdinateZero,
                x,
                alpha,
                signs: [0; 4],
                a_label: 0,
                b_label: 0,
                d: 0,
            });
        }
    }

    // signs from the parabola ordinates: q(x_j)² = x_j³+a x_j+b = y_j², so
    // q(x_j) = ±y_j and the sign is determined.
    let mut signs = [0i32; 4];
    for j in 0..4 {
        let xj = x[j] as u128;
        let pm = p as u128;
        let q = ((alpha as u128 * xj % pm * xj % pm
            + sigma as u128 * xj % pm
            + tau as u128)
            % pm) as u64;
        let yj = base[idx[j]].y;
        signs[j] = if q == yj {
            1
        } else if q == (p - yj) % p {
            -1
        } else {
            return Ok(DecodedRoot {
                class: RootClass::Invalid("ordinate mismatch".into()),
                x,
                alpha,
                signs: [0; 4],
                a_label: 0,
                b_label: 0,
                d: 0,
            });
        };
    }

    // affine verification of the signed zero sum
    let mut ctx = GroupCtx { f, a: curve.a, led };
    let pts_m: [Pt; 4] = [
        Pt { x: f.to_mont(base[idx[0]].x), y: f.to_mont(base[idx[0]].y) },
        Pt { x: f.to_mont(base[idx[1]].x), y: f.to_mont(base[idx[1]].y) },
        Pt { x: f.to_mont(base[idx[2]].x), y: f.to_mont(base[idx[2]].y) },
        Pt { x: f.to_mont(base[idx[3]].x), y: f.to_mont(base[idx[3]].y) },
    ];
    ctx.led.sign_pattern_checks += 1;
    if ctx.signed_sum(&pts_m, &signs).is_some() {
        return Ok(DecodedRoot {
            class: RootClass::Invalid("signed sum not zero".into()),
            x,
            alpha,
            signs,
            a_label: 0,
            b_label: 0,
            d: 0,
        });
    }

    let a_lab = label_sum(base, &idx, &signs, 0, r);
    let b_lab = label_sum(base, &idx, &signs, 1, r);
    let mut informative = false;
    let mut d = 0u64;
    if b_lab != 0 {
        // d = -A/B in plain residues (same convention as the rho collision
        // recovery): one inversion, one mulmod.
        let nb = (r - b_lab) % r;
        let dinv = inv_mod_u64(nb, r);
        ctx.led.field_inv += 1;
        d = ((a_lab as u128 * dinv as u128) % r as u128) as u64;
        ctx.led.field_mul += 1;
        let chk = ctx.mul(g, d);
        ctx.led.final_checks += 1;
        informative = chk == Some(q);
    }
    Ok(DecodedRoot {
        class: RootClass::Verified { informative },
        x,
        alpha,
        signs,
        a_label: a_lab,
        b_label: b_lab,
        d,
    })
}

// ─────────────────────────────────────────────────────────────────────────
// The L2 parity case
// ─────────────────────────────────────────────────────────────────────────

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct L2Costs {
    pub l2_full: Ledger,
    pub l2_per_part: Ledger,
    pub f4_full: F4Stats,
    pub f4_per_part: F4Stats,
    pub base_setup: Ledger,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct F4Stats {
    pub verdict: String,
    pub solving_degree: u32,
    pub f4_runs: usize,
    pub field_multiplications: u64,
    pub timed_out: bool,
    pub ms: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct L2ParityReport {
    pub fixture_id: String,
    pub replicate: u8,
    pub derived_seed: u64,
    pub base_points: usize,
    pub oracle_zero_sum_patterns: usize,
    pub l2_full_verified_tuples: usize,
    pub l2_full_matches_oracle: bool,
    pub l2_per_part_verified_tuples: usize,
    pub boundary_classes: std::collections::BTreeMap<String, usize>,
    pub costs: L2Costs,
    pub verdict: String,
}

/// Run the L2 toy parity case: whole-`V` domain against the affine oracle.
/// The per-part domain run is provided separately for the Split4/Expanded4
/// comparison.
pub fn l2_parity_case(
    fx: &Fixture,
    replicate: u8,
    degree: u32,
    budget: Duration,
    led: &mut Ledger,
) -> Result<L2ParityReport, String> {
    let curve = validate_fixture(fx, true, led)?;
    let f = &curve.f;
    let p = f.p;
    let g = curve.point(fx.g.0, fx.g.1);
    let q = curve.point(fx.q.0, fx.q.1);
    let r = fx.r;
    let derived_seed = crate::cryptanalysis::aps_pair_root_join::child_stream_seed(
        fx.id, replicate, "base-selection", 0,
    );

    // shared base (same streams as L4/Split4/Expanded4)
    let base = draw_base(&curve, g, q, 16, fx.id, replicate, 0, led)?;
    let all_x: Vec<u64> = base.iter().map(|bp| bp.x).collect();

    // affine oracle over ALL four-element subsets of V (whole-V scope)
    let mut oracle_led = Ledger::default();
    let oracle = crate::cryptanalysis::aps_pair_root_join::affine_oracle_all(
        &curve, &base, r, &mut oracle_led,
    )?;
    let oracle_tuples: std::collections::HashSet<[usize; 4]> =
        oracle.iter().map(|o| o.idx).collect();

    // L2 solve over the full V
    let a_can = f.from_mont(curve.a);
    let b_can = f.from_mont(curve.b);
    let domains = [all_x.clone(), all_x.clone(), all_x.clone(), all_x.clone()];
    let eqs = build_rr_system(p, a_can, b_can, &domains);
    let mut l2_led = Ledger::default();
    let t0 = Instant::now();
    let report = f4_fp::solve(
        &eqs,
        NVARS,
        p,
        &F4Options::new(Ordering::Grevlex, degree).with_budget(budget),
    );
    let ms = t0.elapsed().as_secs_f64() * 1000.0;
    let f4_stats = F4Stats {
        verdict: format!("{:?}", report.verdict),
        solving_degree: report.solving_degree,
        f4_runs: report.f4_runs,
        field_multiplications: report.field_ops,
        timed_out: report.timed_out,
        ms,
    };

    let mut verified_tuples: std::collections::HashSet<[usize; 4]> =
        std::collections::HashSet::new();
    let mut classes: std::collections::BTreeMap<String, usize> =
        std::collections::BTreeMap::new();
    let roots = match &report.verdict {
        Verdict::Solutions(roots) => roots.clone(),
        Verdict::Inconsistent => vec![],
        Verdict::Undetermined => vec![],
    };
    for root in &roots {
        let decoded = decode_root(&curve, g, q, &base, r, root, &mut l2_led)?;
        let class_name = match &decoded.class {
            RootClass::Verified { informative } => {
                if *informative {
                    "verified_informative"
                } else {
                    "verified_uninformative_b0"
                }
            }
            RootClass::DegreeDrop => "degree_drop_alpha_zero",
            RootClass::RepeatedRoot => "repeated_root",
            RootClass::OrdinateZero => "ordinate_zero",
            RootClass::Invalid(s) => &format!("invalid:{s}"),
        };
        *classes.entry(class_name.to_string()).or_default() += 1;
        if let RootClass::Verified { .. } = decoded.class {
            // map abscissae back to base indices for the set comparison
            let mut idx = [usize::MAX; 4];
            for (j, &xj) in decoded.x.iter().enumerate() {
                idx[j] = base.iter().position(|bp| bp.x == xj).unwrap_or(usize::MAX);
            }
            if idx.iter().all(|&i| i != usize::MAX) {
                verified_tuples.insert(idx);
            }
        }
    }

    let l2_matches_oracle = verified_tuples == oracle_tuples;
    let verdict = if l2_matches_oracle && !report.timed_out {
        "PARITY".to_string()
    } else {
        "MISMATCH".to_string()
    };

    Ok(L2ParityReport {
        fixture_id: fx.id.to_string(),
        replicate,
        derived_seed,
        base_points: base.len(),
        oracle_zero_sum_patterns: oracle.len(),
        l2_full_verified_tuples: verified_tuples.len(),
        l2_full_matches_oracle: l2_matches_oracle,
        l2_per_part_verified_tuples: 0,
        boundary_classes: classes,
        costs: L2Costs {
            l2_full: l2_led,
            l2_per_part: Ledger::default(),
            f4_full: f4_stats,
            f4_per_part: F4Stats::default(),
            base_setup: led.clone(),
        },
        verdict,
    })
}

/// Run the per-part domain variant: one root per part, for the
/// Split4/Expanded4 comparison. Returns the decoded roots and the verified
/// per-part tuple set.
pub fn l2_per_part_solve(
    fx: &Fixture,
    replicate: u8,
    degree: u32,
    budget: Duration,
    led: &mut Ledger,
) -> Result<(Vec<DecodedRoot>, std::collections::HashSet<[usize; 4]>, F4Stats, Ledger), String> {
    let curve = validate_fixture(fx, true, led)?;
    let f = &curve.f;
    let p = f.p;
    let g = curve.point(fx.g.0, fx.g.1);
    let q = curve.point(fx.q.0, fx.q.1);
    let r = fx.r;
    let base = draw_base(&curve, g, q, 16, fx.id, replicate, 0, led)?;
    let parts_idx: Vec<Vec<usize>> = (0..4).map(|pp| (pp * 4..pp * 4 + 4).collect()).collect();
    let domains: [Vec<u64>; 4] = std::array::from_fn(|pp| {
        parts_idx[pp].iter().map(|&i| base[i].x).collect()
    });
    let a_can = f.from_mont(curve.a);
    let b_can = f.from_mont(curve.b);
    let eqs = build_rr_system(p, a_can, b_can, &domains);
    let mut solve_led = Ledger::default();
    let t0 = Instant::now();
    let report = f4_fp::solve(
        &eqs,
        NVARS,
        p,
        &F4Options::new(Ordering::Grevlex, degree).with_budget(budget),
    );
    let ms = t0.elapsed().as_secs_f64() * 1000.0;
    let stats = F4Stats {
        verdict: format!("{:?}", report.verdict),
        solving_degree: report.solving_degree,
        f4_runs: report.f4_runs,
        field_multiplications: report.field_ops,
        timed_out: report.timed_out,
        ms,
    };
    let roots = match &report.verdict {
        Verdict::Solutions(roots) => roots.clone(),
        _ => vec![],
    };
    let mut decoded = Vec::new();
    let mut verified: std::collections::HashSet<[usize; 4]> =
        std::collections::HashSet::new();
    for root in &roots {
        let d = decode_root(&curve, g, q, &base, r, root, &mut solve_led)?;
        if let RootClass::Verified { .. } = d.class {
            let mut idx = [usize::MAX; 4];
            for (j, &xj) in d.x.iter().enumerate() {
                idx[j] = base.iter().position(|bp| bp.x == xj).unwrap_or(usize::MAX);
            }
            if idx.iter().all(|&i| i != usize::MAX) {
                verified.insert(idx);
            }
        }
        decoded.push(d);
    }
    Ok((decoded, verified, stats, solve_led))
}

// re-export for the example
pub use crate::cryptanalysis::aps_pair_root_join::affine_oracle;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::aps_pair_root_join::toy_fixtures;

    #[test]
    fn vanishing_poly_roots() {
        let p = 101u64;
        let vals = vec![3u64, 7, 42, 99];
        let c = vanishing_poly(&vals, p);
        assert_eq!(c.len(), 5);
        // evaluate at each root and at a non-root
        let eval = |x: u64| -> u64 {
            c.iter().rev().fold(0u64, |acc, &coeff| (acc * x + coeff) % p)
        };
        for &v in &vals {
            assert_eq!(eval(v), 0, "root {v}");
        }
        assert_ne!(eval(0), 0);
        assert_ne!(eval(1), 0);
    }

    #[test]
    fn link_equations_hold_on_a_known_zero_sum_quadruple() {
        // On T101, find a zero-sum quadruple by direct affine search, then
        // check the four link equations at its (e₁..e₄, α, σ, τ).
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let curve = validate_fixture(&fx, true, &mut led).unwrap();
        let f = &curve.f;
        let p = f.p;
        let g = curve.point(fx.g.0, fx.g.1);
        let q = curve.point(fx.q.0, fx.q.1);
        let base = draw_base(&curve, g, q, 16, fx.id, 0, 0, &mut led).unwrap();
        let parts_idx: Vec<Vec<usize>> = (0..4).map(|pp| (pp * 4..pp * 4 + 4).collect()).collect();
        let oracle = crate::cryptanalysis::aps_pair_root_join::affine_oracle(
            &curve, &base, &parts_idx, fx.r, &mut led,
        ).unwrap();
        assert!(!oracle.is_empty(), "T101 seed 0 should have zero-sum quadruples");
        let o = &oracle[0];
        let pts: Vec<Pt> = o
            .idx
            .iter()
            .map(|&i| Pt { x: f.to_mont(base[i].x), y: f.to_mont(base[i].y) })
            .collect();
        // signed sum zero with o.signs
        let mut ctx = GroupCtx { f, a: curve.a, led: &mut led };
        assert!(ctx.signed_sum(&pts, &o.signs).is_none());
        // the parabola through the signed points
        let xs: Vec<u64> = o.idx.iter().map(|&i| base[i].x).collect();
        let ys: Vec<u64> = (0..4)
            .map(|j| {
                let yj = base[o.idx[j]].y;
                if o.signs[j] > 0 { yj } else { (p - yj) % p }
            })
            .collect();
        // solve the 4x3 linear system y_j = α x_j² + σ x_j + τ by elimination
        // (rows (x_j², x_j, 1)); consistent by the zero-sum property.
        let mut alpha = 0u64;
        let mut sigma = 0u64;
        let mut tau = 0u64;
        let mut found = false;
        'outer: for a in 0..p {
            for s in 0..p {
                // τ from row 0
                let t = (ys[0] + p - (a * xs[0] % p * xs[0] % p + s * xs[0]) % p) % p;
                // check rows 1..3
                let ok = (1..4).all(|j| {
                    let pred = (a * xs[j] % p * xs[j] % p + s * xs[j] % p + t) % p;
                    pred == ys[j]
                });
                if ok {
                    alpha = a;
                    sigma = s;
                    tau = t;
                    found = true;
                    break 'outer;
                }
            }
        }
        assert!(found, "no parabola through the zero-sum quadruple");
        let root = [xs[0], xs[1], xs[2], xs[3], alpha, sigma, tau];
        let eqs = link_equations(p, f.from_mont(curve.a), f.from_mont(curve.b));
        for eq in &eqs {
            assert_eq!(f4_fp::eval(eq, &root, p), 0, "link equation failure");
        }
    }

    #[test]
    fn l2_full_parity_on_t101() {
        let fx = toy_fixtures()[0];
        let mut led = Ledger::default();
        let report =
            l2_parity_case(&fx, 0, 24, Duration::from_secs(120), &mut led).unwrap();
        assert_eq!(report.verdict, "PARITY", "T101 rep0: {:?}", report.boundary_classes);
    }
}
