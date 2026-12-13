//! `pkm-semaev`: a prime-field summation-polynomial decomposition oracle
//! that uses the factor base's algebraic description.
//!
//! The base is `prime-kummer:t=T[,g=G]`: every point whose abscissa lies in
//! `V = g·μ_{2^t}`, the zero set of `L(x) = (x/g)^{2^t} − 1`
//! (Petit–Kosters–Messeng, PKC 2016, §3).  For a target `R` the oracle
//! writes `S_{m+1}(x_1, …, x_m, x_R) = 0` with `x_i = g·y_{i,0}` and one
//! tower per summand, `y_{i,j}² = y_{i,j+1}`, `y_{i,t−1}² = 1`
//! (`research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` §2.2), and
//! hands the system to F4 over the tower quotient ring
//! ([`f4_tower`](crate::cryptanalysis::f4_fp_tower::f4_tower)).
//!
//! - `mode=chain` (default, `3 ≤ m ≤ 7`): `S₃(x_1, x_2, u_1)`, …,
//!   `S₃(u_{m−2}, x_m, x_R)` with free unknowns `u_k`.
//! - `mode=projective` (`3 ≤ m ≤ 7`): the same split with homogeneous
//!   intermediates `(X:Z)`, Boolean chart selectors, and `(1:0)` for the
//!   identity branch. Every `S₃` link is bihomogenised; no division by `Z`
//!   is performed.
//! - `mode=full` (`m = 2`, or `m = 3` on request): `S_{m+1}` itself; `S₄` is the resultant
//!   `Res_U(S₃(x_1, x_2, U), S₃(x_3, x_R, U))` by the two-quadratic formula.
//! - `mode=sym` (`m ≤ 4`): `S_{m+1}` through elementary symmetric
//!   auxiliaries and a target-specialised symmetric Semaev polynomial.
//! - `engine=exhaustive` replaces F4 by the grid reference of the note's
//!   §4.4: every unordered `(x_1, …, x_m) ∈ V^m` is tested against
//!   `S_{m+1} = 0`, `F_p` multiplications counted.  It is the cross-check
//!   and the cost an algebraic engine has to beat on the same system.
//!
//! **What F4 decides, and what happens after.**  A refutation (`1` in the
//! basis) is the common case and ends the target.  A system F4 does not
//! refute is consistent over `F̄_p`: the solutions are then read off the
//! grid (the same counted search as the reference, run only on these
//! systems), every solution whose abscissae are all on the curve is lifted
//! by [`lift_abscissae`], which re-adds the summands on the counted ledger,
//! and the first sum equal to `R` is the relation.  A system F4 could not
//! decide within its bounds (`max_degree`, `max_nnz`, a budget) is counted
//! as `budget_exceeded` and decided on the grid, so the verdict stays exact
//! and the count says how often F4 did not carry it.
//!
//! **Accounting.**  Nothing here is a group operation except the lift, so
//! nearly all of the oracle's work is native and unpriced, and AGENTS.md
//! §5a prices it in the band:
//! - the solver block: F4's `F_p` multiply-adds (elimination only), the
//!   engine's own count ([`TowerF4Report::muladds`]);
//! - `pkm_system_fp_mults_uncharged`: specialising the prepared system at
//!   `x_R`, one multiplication a coefficient;
//! - `pkm_grid_fp_mults_uncharged`: the grid search (the whole decision for
//!   `engine=exhaustive`, the recovery after a consistent F4 verdict).
//!
//! The target-independent work (the symbolic system and its tower normal
//! forms) is done once in `prepare` and reported as setup native work.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

use super::fiber::{cofactor_fiber, CofactorFiber};
use super::prime_tower::primitive_two_power_root;
use super::stages::{
    DecompositionOracle, InstanceCtx, Params, SolverCost, SolverTotals, SystemShape,
};
use crate::cryptanalysis::f4_fp_tower::{
    degree_of, f4_tower, free_of, mask_of, mono, F4Trace, Fp, Mono, RPoly, SquareRule,
    TowerF4Options, TowerF4Progress, TowerF4Report, TowerRing, TowerWeights, MAX_FREE,
    MAX_KEY_DEGREE, ONE,
};
use crate::cryptanalysis::f4_fp_tower_radix::{
    f4_radix, x_free, x_mono, x_tw, PowRule, RadixRing, XMono, XPoly,
    MAX_DEGREE as MAX_RADIX_DEGREE, MAX_XFREE, MAX_XTOWER,
};
use crate::cryptanalysis::ic_boundary::{
    lift_abscissae, CountedGroup, FactorBase, GroupOps, OracleCounters, PrimeCurve, PrimePoint,
};
use crate::cryptanalysis::jv_trace_replay::{
    solve_macaulay_border_wiedemann, JvReplayOutcome, JvStaircaseTrace, MacaulayBorderOutcome,
    SparseMacaulayMatrix,
};
use crate::cryptanalysis::symmetrized_semaev::{
    eval_s3_u64, eval_s4_counted, eval_s5_counted, ParamSymmetricSemaev,
};

fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn addm(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn subm(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

fn report_f4_progress(event: &TowerF4Progress) {
    let unix_ns = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    eprintln!(
        "pdp_f4_progress/v1 unix_ns={unix_ns} step={} phase={} done={} total={} cols={} nnz={} dense_entries={} muladds={}",
        event.step, event.phase, event.done, event.total, event.cols,
        event.nnz, event.dense_entries, event.muladds,
    );
}

fn report_f4_stop(
    step: usize,
    oversize: bool,
    trace: &crate::cryptanalysis::f4_fp_tower::StepTrace,
) {
    report_f4_progress(&TowerF4Progress {
        step,
        phase: if oversize {
            "stop_oversize"
        } else {
            "stop_deadline"
        },
        done: 0,
        total: 0,
        cols: trace.cols,
        nnz: trace.nnz,
        dense_entries: trace.dense_entries,
        muladds: trace.muladds,
    });
}

fn report_oracle_phase(phase: &'static str, rep: &TowerF4Report) {
    report_f4_progress(&TowerF4Progress {
        step: rep.steps,
        phase,
        done: 0,
        total: 0,
        cols: rep.max_cols,
        nnz: rep.max_nnz,
        dense_entries: rep.max_dense_entries,
        muladds: rep.muladds,
    });
}

// ── A small symbolic polynomial over F_p ─────────────────────────────

/// Sparse multivariate polynomial, for building the system once.
#[derive(Clone, Debug)]
struct Pol {
    n: usize,
    terms: BTreeMap<Vec<u32>, u64>,
}

impl Pol {
    fn zero(n: usize) -> Self {
        Pol {
            n,
            terms: BTreeMap::new(),
        }
    }
    fn constant(n: usize, c: u64, p: u64) -> Self {
        let mut f = Pol::zero(n);
        if !c.is_multiple_of(p) {
            f.terms.insert(vec![0; n], c % p);
        }
        f
    }
    fn var(n: usize, i: usize) -> Self {
        let mut e = vec![0; n];
        e[i] = 1;
        let mut f = Pol::zero(n);
        f.terms.insert(e, 1);
        f
    }
    fn add(&self, o: &Pol, p: u64) -> Pol {
        let mut f = self.clone();
        for (e, c) in &o.terms {
            let v = f.terms.entry(e.clone()).or_insert(0);
            *v = addm(*v, *c, p);
        }
        f.terms.retain(|_, c| *c != 0);
        f
    }
    fn scale(&self, k: u64, p: u64) -> Pol {
        let mut f = Pol::zero(self.n);
        for (e, c) in &self.terms {
            let v = mulm(*c, k % p, p);
            if v != 0 {
                f.terms.insert(e.clone(), v);
            }
        }
        f
    }
    fn sub(&self, o: &Pol, p: u64) -> Pol {
        self.add(&o.scale(p - 1, p), p)
    }
    fn mul(&self, o: &Pol, p: u64) -> Pol {
        let mut f = Pol::zero(self.n);
        for (e1, c1) in &self.terms {
            for (e2, c2) in &o.terms {
                let e: Vec<u32> = e1.iter().zip(e2).map(|(a, b)| a + b).collect();
                let v = f.terms.entry(e).or_insert(0);
                *v = addm(*v, mulm(*c1, *c2, p), p);
            }
        }
        f.terms.retain(|_, c| *c != 0);
        f
    }
}

/// The three coefficients of `S₃(A, B, U)` as a quadratic in `U`:
/// `(A − B)²`, `−2((A + B)(AB + a) + 2b)`, `(AB − a)² − 4b(A + B)`.
fn s3_in_u(x1: &Pol, x2: &Pol, a: u64, b: u64, p: u64) -> [Pol; 3] {
    let n = x1.n;
    let d = x1.sub(x2, p);
    let s = x1.add(x2, p);
    let pr = x1.mul(x2, p);
    let beta = s
        .mul(&pr.add(&Pol::constant(n, a, p), p), p)
        .add(&Pol::constant(n, mulm(2, b, p), p), p)
        .scale(p - 2, p);
    let q = pr.sub(&Pol::constant(n, a, p), p);
    let gamma = q.mul(&q, p).sub(&s.scale(mulm(4, b, p), p), p);
    [d.mul(&d, p), beta, gamma]
}

/// `S₃(x1, x2, x3)` for `y² = x³ + ax + b`.
fn s3(x1: &Pol, x2: &Pol, x3: &Pol, a: u64, b: u64, p: u64) -> Pol {
    let [al, be, ga] = s3_in_u(x1, x2, a, b, p);
    al.mul(x3, p).mul(x3, p).add(&be.mul(x3, p), p).add(&ga, p)
}

/// `S₃(N₁/D₁, N₂/D₂, N₃/D₃)` with all three squared denominators
/// cleared. This is the bihomogeneous projective closure of `S₃`; in
/// particular `(N₃:D₃) = (1:0)` is the identity chart used by the
/// split-chain oracle.
fn s3_frac(
    x1: (&Pol, &Pol),
    x2: (&Pol, &Pol),
    (n3, d3): (&Pol, &Pol),
    a: u64,
    b: u64,
    p: u64,
) -> Pol {
    let [al, be, ga] = s3_in_u_frac(x1, x2, a, b, p);
    al.mul(n3, p)
        .mul(n3, p)
        .add(&be.mul(n3, p).mul(d3, p), p)
        .add(&ga.mul(d3, p).mul(d3, p), p)
}

/// Retain every intermediate abscissa as (u:z), with z=1 on the finite
/// chart and (u:z)=(1:0) on the identity chart. The selector square rules
/// z²=z are added to the tower ring by build_system_fixed.
fn projective_s3_chain(
    leaves: &[(Pol, Pol)],
    target: (&Pol, &Pol),
    n_membership: usize,
    n_t: usize,
    a: u64,
    b: u64,
    p: u64,
) -> Vec<Pol> {
    let m = leaves.len();
    assert!(m >= 3);
    let n = leaves[0].0.n;
    let one = Pol::constant(n, 1, p);
    let us: Vec<_> = (0..m - 2).map(|k| Pol::var(n, n_t + k)).collect();
    let zs: Vec<_> = (0..m - 2).map(|k| Pol::var(n, n_membership + k)).collect();
    let mut equations = Vec::with_capacity(2 * m - 3);
    equations.push(s3_frac(
        (&leaves[0].0, &leaves[0].1),
        (&leaves[1].0, &leaves[1].1),
        (&us[0], &zs[0]),
        a,
        b,
        p,
    ));
    for k in 1..m - 2 {
        equations.push(s3_frac(
            (&us[k - 1], &zs[k - 1]),
            (&leaves[k + 1].0, &leaves[k + 1].1),
            (&us[k], &zs[k]),
            a,
            b,
            p,
        ));
    }
    equations.push(s3_frac(
        (&us[m - 3], &zs[m - 3]),
        (&leaves[m - 1].0, &leaves[m - 1].1),
        target,
        a,
        b,
        p,
    ));
    for k in 0..m - 2 {
        equations.push(one.sub(&zs[k], p).mul(&us[k].sub(&one, p), p));
    }
    equations
}

/// Four summands with a balanced split: each pair reaches a normalized
/// projective auxiliary, then the two auxiliaries meet the target. The ring
/// uses the same two selector and free-variable slots as the left chain.
fn projective_s3_balanced_m4(
    leaves: &[(Pol, Pol)],
    target: (&Pol, &Pol),
    n_membership: usize,
    n_t: usize,
    a: u64,
    b: u64,
    p: u64,
) -> Vec<Pol> {
    assert_eq!(leaves.len(), 4);
    let n = leaves[0].0.n;
    let one = Pol::constant(n, 1, p);
    let u = [Pol::var(n, n_t), Pol::var(n, n_t + 1)];
    let z = [Pol::var(n, n_membership), Pol::var(n, n_membership + 1)];
    let mut equations = vec![
        s3_frac(
            (&leaves[0].0, &leaves[0].1),
            (&leaves[1].0, &leaves[1].1),
            (&u[0], &z[0]),
            a,
            b,
            p,
        ),
        s3_frac(
            (&leaves[2].0, &leaves[2].1),
            (&leaves[3].0, &leaves[3].1),
            (&u[1], &z[1]),
            a,
            b,
            p,
        ),
        s3_frac((&u[0], &z[0]), (&u[1], &z[1]), target, a, b, p),
    ];
    for k in 0..2 {
        equations.push(one.sub(&z[k], p).mul(&u[k].sub(&one, p), p));
    }
    equations
}

/// Four summands with an **affine** balanced split: two independent pair
/// sums followed by their join.  This drops the projective selectors and is
/// cheaper on finite joins, but an identity pair sum has no affine abscissa.
fn affine_s3_balanced_m4(
    leaves: &[Pol],
    target: &Pol,
    aux_start: usize,
    a: u64,
    b: u64,
    p: u64,
) -> Vec<Pol> {
    assert_eq!(leaves.len(), 4);
    let u0 = Pol::var(leaves[0].n, aux_start);
    let u1 = Pol::var(leaves[0].n, aux_start + 1);
    vec![
        s3(&leaves[0], &leaves[1], &u0, a, b, p),
        s3(&leaves[2], &leaves[3], &u1, a, b, p),
        s3(&u0, &u1, target, a, b, p),
    ]
}

/// Balanced four-leaf split with one product variable per finite leaf pair.
/// `s=x1+x2` remains a linear expression; `q=x1*x2` is an extra free
/// variable, lowering each pair-link input degree from six to four.
fn projective_s3_balanced_pairlift_m4(
    leaves: &[Pol],
    target: (&Pol, &Pol),
    n_membership: usize,
    n_t: usize,
    order: PairOrder,
    a: u64,
    b: u64,
    p: u64,
) -> Vec<Pol> {
    assert_eq!(leaves.len(), 4);
    let n = leaves[0].n;
    let one = Pol::constant(n, 1, p);
    let constant = |v| Pol::constant(n, v, p);
    let (u_slots, q_slots) = match order {
        PairOrder::UuQq => ([0, 1], [2, 3]),
        PairOrder::QqUu => ([2, 3], [0, 1]),
        PairOrder::UqUq => ([0, 2], [1, 3]),
    };
    let us: Vec<_> = u_slots.into_iter().map(|k| Pol::var(n, n_t + k)).collect();
    let qs: Vec<_> = q_slots.into_iter().map(|k| Pol::var(n, n_t + k)).collect();
    let zs: Vec<_> = (0..2).map(|k| Pol::var(n, n_membership + k)).collect();
    let mut equations = Vec::with_capacity(7);
    for k in 0..2 {
        let x1 = &leaves[2 * k];
        let x2 = &leaves[2 * k + 1];
        let s = x1.add(x2, p);
        let q = &qs[k];
        let alpha = s.mul(&s, p).sub(&q.scale(4, p), p);
        let beta = s
            .mul(&q.add(&constant(a), p), p)
            .add(&constant(mulm(2, b, p)), p)
            .scale(p - 2, p);
        let gamma = q
            .sub(&constant(a), p)
            .mul(&q.sub(&constant(a), p), p)
            .sub(&s.scale(mulm(4, b, p), p), p);
        let u = &us[k];
        let z = &zs[k];
        equations.push(
            alpha
                .mul(u, p)
                .mul(u, p)
                .add(&beta.mul(u, p).mul(z, p), p)
                .add(&gamma.mul(z, p).mul(z, p), p),
        );
    }
    equations.push(s3_frac((&us[0], &zs[0]), (&us[1], &zs[1]), target, a, b, p));
    for k in 0..2 {
        equations.push(one.sub(&zs[k], p).mul(&us[k].sub(&one, p), p));
    }
    for k in 0..2 {
        equations.push(qs[k].sub(&leaves[2 * k].mul(&leaves[2 * k + 1], p), p));
    }
    equations
}

/// `S₄(x1, x2, x3, x4) = Res_U(S₃(x1, x2, U), S₃(x3, x4, U))`, by
/// `(αγ′ − α′γ)² − (αβ′ − α′β)(βγ′ − β′γ)`.
fn s4(x1: &Pol, x2: &Pol, x3: &Pol, x4: &Pol, a: u64, b: u64, p: u64) -> Pol {
    let [al, be, ga] = s3_in_u(x1, x2, a, b, p);
    let [al2, be2, ga2] = s3_in_u(x3, x4, a, b, p);
    let ag = al.mul(&ga2, p).sub(&al2.mul(&ga, p), p);
    let ab = al.mul(&be2, p).sub(&al2.mul(&be, p), p);
    let bg = be.mul(&ga2, p).sub(&be2.mul(&ga, p), p);
    ag.mul(&ag, p).sub(&ab.mul(&bg, p), p)
}

/// The three coefficients of `S₃(x₁, x₂, U)` in `U` with `x_i = N_i/D_i`,
/// multiplied by `D₁²D₂²` so that they are polynomials:
/// `(N₁D₂ − N₂D₁)²`, `−2((N₁D₂ + N₂D₁)(N₁N₂ + aD₁D₂) + 2b(D₁D₂)²)` and
/// `(N₁N₂ − aD₁D₂)² − 4b(N₁D₂ + N₂D₁)D₁D₂`.  With `D = 1` these are the
/// coefficients of [`s3_in_u`].
fn s3_in_u_frac(
    (n1, d1): (&Pol, &Pol),
    (n2, d2): (&Pol, &Pol),
    a: u64,
    b: u64,
    p: u64,
) -> [Pol; 3] {
    let dd = d1.mul(d2, p);
    let (n1d2, n2d1) = (n1.mul(d2, p), n2.mul(d1, p));
    let cd = n1d2.sub(&n2d1, p);
    let cs = n1d2.add(&n2d1, p);
    let nn = n1.mul(n2, p);
    let al = cd.mul(&cd, p);
    let inner = cs
        .mul(&nn.add(&dd.scale(a, p), p), p)
        .add(&dd.mul(&dd, p).scale(mulm(2, b, p), p), p);
    let be = inner.scale(p - 2, p);
    let q = nn.sub(&dd.scale(a, p), p);
    let ga = q.mul(&q, p).sub(&cs.mul(&dd, p).scale(mulm(4, b, p), p), p);
    [al, be, ga]
}

/// `Res_U` of two quadratics given by their coefficient triples (the
/// combination used by [`s4`]).
fn resultant_of_triples(t1: &[Pol; 3], t2: &[Pol; 3], p: u64) -> Pol {
    let [al, be, ga] = t1;
    let [al2, be2, ga2] = t2;
    let ag = al.mul(ga2, p).sub(&al2.mul(ga, p), p);
    let ab = al.mul(be2, p).sub(&al2.mul(be, p), p);
    let bg = be.mul(ga2, p).sub(&be2.mul(ga, p), p);
    ag.mul(&ag, p).sub(&ab.mul(&bg, p), p)
}

fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

/// `a mod b` over `F_p` (`b` non-zero, trimmed).
fn poly_rem(mut a: Vec<u64>, b: &[u64], p: u64) -> Vec<u64> {
    poly_trim(&mut a);
    let lead_inv = crate::cryptanalysis::residual_walk::pow_mod(*b.last().unwrap(), p - 2, p);
    while a.len() >= b.len() {
        let q = mulm(*a.last().unwrap(), lead_inv, p);
        let shift = a.len() - b.len();
        for (i, &c) in b.iter().enumerate() {
            a[shift + i] = subm(a[shift + i], mulm(q, c, p), p);
        }
        poly_trim(&mut a);
    }
    a
}

/// The Montgomery shift `A/3` of a curve `y² = x³ + ax + b` that came from
/// `y² = x³ + A x² + x`: the abscissa of the 2-torsion point `T₀ = (0, 0)`,
/// which is the unique root of `x³ + ax + b` in `F_p` when the 2-part of the
/// group is cyclic.  Exact: `gcd(x³ + ax + b, x^p − x)` by repeated squaring
/// modulo the cubic; an error unless it has degree one (no root, or three).
pub fn edwards_shift(curve: &PrimeCurve) -> Result<u64, String> {
    let p = curve.p;
    let f = vec![curve.b % p, curve.a % p, 0, 1];
    let mulmod = |u: &[u64], v: &[u64]| -> Vec<u64> {
        let mut r = vec![0u64; u.len() + v.len()];
        for (i, &x) in u.iter().enumerate() {
            for (j, &y) in v.iter().enumerate() {
                r[i + j] = addm(r[i + j], mulm(x, y, p), p);
            }
        }
        poly_rem(r, &f, p)
    };
    let (mut base, mut acc, mut e) = (vec![0u64, 1], vec![1u64], p);
    while e > 0 {
        if e & 1 == 1 {
            acc = mulmod(&acc, &base);
        }
        base = mulmod(&base, &base);
        e >>= 1;
    }
    // h = x^p − x
    acc.resize(acc.len().max(2), 0);
    acc[1] = subm(acc[1], 1, p);
    poly_trim(&mut acc);
    let (mut g, mut h) = (f, acc);
    while !h.is_empty() {
        let r = poly_rem(g, &h, p);
        g = h;
        h = r;
    }
    if g.len() != 2 {
        return Err(format!(
            "pkm-semaev: x³ + ax + b has {} rational roots, not one; pass edwards_shift=A/3",
            if g.len() == 4 { "three" } else { "no" }
        ));
    }
    let inv = crate::cryptanalysis::residual_walk::pow_mod(g[1], p - 2, p);
    Ok(mulm(subm(0, g[0], p), inv, p))
}

/// Weierstrass abscissae `x_W = (1 + y)/(1 − y) + shift` of `y ∈ [0, 2^t) ∖ {1}`
/// (`y = 1` is `u = ∞`), in the order of `y`.
pub fn edwards_abscissae(p: u64, t: u32, shift: u64) -> Vec<u64> {
    (0..(1u64 << t))
        .filter(|&y| y != 1)
        .map(|y| {
            let inv = crate::cryptanalysis::residual_walk::pow_mod(subm(1, y % p, p), p - 2, p);
            addm(mulm(addm(1, y, p), inv, p), shift, p)
        })
        .collect()
}

/// The harness-side base of an Edwards interval: every point of the curve
/// whose Edwards `y` lies in `[0, 2^t) ∖ {1}`, laid out like
/// `prime_factor_base` (one column per abscissa, `P` and `−P` adjacent).
pub fn edwards_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    t: u32,
    shift: u64,
) -> FactorBase<PrimePoint> {
    let curve = &inst.curve;
    let mut xs = edwards_abscissae(curve.p, t, shift);
    xs.sort_unstable();
    xs.dedup();
    let mut fb = FactorBase::empty(format!("Edwards y in [0, 2^{t}), shift {shift}"));
    for x in xs {
        let rhs = curve.rhs(x);
        let Some(y) = curve.sqrt(rhs) else { continue };
        let y = if y == 0 { 0 } else { y.min(curve.p - y) };
        let pt = PrimePoint::affine(x, y);
        let q = curve.neg(pt);
        let col = fb.abscissae;
        let i = fb.points.len();
        fb.points.push(pt);
        fb.col_of.push(col);
        fb.coef_of.push(1);
        if q != pt {
            fb.points.push(q);
            fb.col_of.push(col);
            fb.coef_of.push(inst.r - 1);
            fb.neg_index.push(i + 1);
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i, i + 1]);
        } else {
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i]);
        }
        fb.abscissae += 1;
    }
    fb.columns = fb.abscissae;
    for (i, pt) in fb.points.iter().enumerate() {
        fb.point_index.insert(curve.key(pt), i);
    }
    fb.abscissa_list = fb.x_index.keys().copied().collect();
    fb.abscissa_list.sort_unstable();
    fb
}

// ── The T₀-invariant form (`t0-bits`) ────────────────────────────────

/// The quotient of a curve with a rational 2-torsion point `T₀ = (s, 0)` by
/// `⟨T₀⟩`, seen from the T₀-invariant coordinate.
///
/// With `z = x − s` the curve is `y² = z(z² + 3s·z + d)`, `d = 3s² + a`, and
/// translation by `T₀` is `z ↦ d/z`.  The invariant is `w = z + d/z`.  The
/// 2-isogeny `φ : E → E/⟨T₀⟩` has x-map `y²/z² = w + 3s` on
/// `Y² = X(X² − 6s·X + 9s² − 4d)`, i.e. in short Weierstrass form
/// `y² = x³ + a₂x + b₂` with `x = w + s`, `a₂ = −3s² − 4d`,
/// `b₂ = 2s³ − 8sd`.  Hence `S₃^{E'}(w₁ + s, w₂ + s, w₃ + s)` — the
/// ordinary Semaev polynomial of the quotient — is the T₀-symmetrisation of
/// `S₃`: it equals `S₃(z₁, z₂, z₃)·S₃(d/z₁, z₂, z₃)` up to the monomial
/// factor derived in `STRUCTURE.md` (unit-tested), and it vanishes on
/// `(w₁, w₂, w₃)` exactly when `±P₁ ± P₂ ± P₃ ∈ {O, T₀}` for points over
/// those `w`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct T0Quotient {
    pub p: u64,
    /// `x_W(T₀)`.
    pub s: u64,
    /// `d = 3s² + a`: translation by `T₀` is `z ↦ d/z`.
    pub d: u64,
    /// The quotient curve's short Weierstrass coefficients.
    pub a2: u64,
    pub b2: u64,
}

impl T0Quotient {
    /// The quotient for `T₀ = (s, 0)` on `y² = x³ + ax + b` (`s` a root of
    /// the cubic; not checked here, `prepare` and the tests check it).
    pub fn new(curve: &PrimeCurve, s: u64) -> Self {
        let p = curve.p;
        let s = s % p;
        let s2 = mulm(s, s, p);
        let d = addm(mulm(3, s2, p), curve.a % p, p);
        let a2 = subm(0, addm(mulm(3, s2, p), mulm(4, d, p), p), p);
        let b2 = subm(mulm(2, mulm(s2, s, p), p), mulm(8, mulm(s, d, p), p), p);
        T0Quotient { p, s, d, a2, b2 }
    }

    /// `w = z + d/z` of the point with Weierstrass abscissa `x`; `None` for
    /// `x = s` (`T₀` itself).
    pub fn w_of(&self, x: u64) -> Option<u64> {
        let p = self.p;
        let z = subm(x % p, self.s, p);
        if z == 0 {
            return None;
        }
        let inv = crate::cryptanalysis::residual_walk::pow_mod(z, p - 2, p);
        Some(addm(z, mulm(self.d, inv, p), p))
    }

    /// The Weierstrass abscissae `x = z + s` over `w`: the roots `z` of
    /// `z² − w z + d` (none, one or two).
    pub fn abscissae_of(&self, curve: &PrimeCurve, w: u64) -> Vec<u64> {
        let p = self.p;
        let disc = subm(mulm(w, w, p), mulm(4, self.d, p), p);
        let Some(sq) = curve.sqrt(disc) else {
            return Vec::new();
        };
        let i2 = crate::cryptanalysis::residual_walk::pow_mod(2, p - 2, p);
        let mut out = vec![addm(mulm(addm(w, sq, p), i2, p), self.s, p)];
        if sq != 0 {
            out.push(addm(mulm(subm(w, sq, p), i2, p), self.s, p));
        }
        out
    }

    /// `S₃` of the quotient at `(w₁, w₂, w₃)`: the symmetrised polynomial.
    pub fn sym_s3(&self, w1: u64, w2: u64, w3: u64) -> u64 {
        let p = self.p;
        let c = |w: u64| Pol::constant(1, addm(w, self.s, p), p);
        let v = s3(&c(w1), &c(w2), &c(w3), self.a2, self.b2, p);
        v.terms.values().next().copied().unwrap_or(0)
    }
}

/// `F_p` multiplications of one inversion by Fermat's exponent `p − 2`
/// (squarings plus multiplications), the count the native ledger uses.
pub fn t0_inversion_mults(p: u64) -> u64 {
    let e = p - 2;
    u64::from(63 - e.leading_zeros()) + u64::from(e.count_ones()) - 1
}

/// The abscissae of the T₀-closed base over the `w`-interval
/// `[lo, lo + 2^t)`: both roots `z` of `z² − wz + d`, sorted, deduplicated.
pub fn t0_abscissae(curve: &PrimeCurve, q: &T0Quotient, t: u32, lo: u64) -> Vec<u64> {
    let p = curve.p;
    let mut xs: Vec<u64> = (0..(1u64 << t))
        .flat_map(|k| q.abscissae_of(curve, (lo + k) % p))
        .collect();
    xs.sort_unstable();
    xs.dedup();
    xs
}

/// The harness-side base of a `w`-interval: every point of the curve whose
/// invariant `w = z + d/z` lies in `[lo, lo + 2^t)`.  It is closed under
/// `T₀` and `−`: up to four points per `w` (`±P`, `±(P + T₀)`).  Laid out
/// like `edwards_factor_base`.
/// The `bits:lo=LO` base: every point whose short-Weierstrass abscissa is in
/// the frame `[lo, lo + 2^t)` (mod p), one column per abscissa, both signs.
/// `lo` is a translation frame on the x-line; every degree-2 coordinate is a
/// Möbius frame of x (`coordinate_search.rs`), and the Semaev system has the
/// same degree and size in every translation frame, so the frame only
/// changes which points (and which cofactor cosets) the base holds.
pub fn bits_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    t: u32,
    lo: u64,
) -> FactorBase<PrimePoint> {
    let p = inst.curve.p;
    let xs: Vec<u64> = (0..(1u64 << t)).map(|k| (lo % p + k) % p).collect();
    abscissa_factor_base(inst, xs, format!("x in [{lo}, {lo} + 2^{t})"))
}

/// The `digits@LO:c_1;…;c_t` base: every point whose abscissa is one of
/// the `2^t` subset sums `lo + Σ_(j∈S) c_j` (mod p), one column per
/// distinct abscissa, both signs.  `digits = [1, 2, …, 2^(t−1)]` is
/// [`bits_factor_base`] (research/curve25519_leads_wave4_20261104, L14).
pub fn digits_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    lo: u64,
    digits: &[u64],
) -> FactorBase<PrimePoint> {
    let xs = digit_sums(inst.curve.p, lo, digits);
    abscissa_factor_base(inst, xs, format!("x = {lo} + subset sums of {digits:?}"))
}

/// The `2^t` subset sums `lo + Σ_(j∈S) c_j` (mod p) of `digits`, indexed
/// by the mask of `S`: entry `k` adds the digits at the set bits of `k`,
/// so for `c_j = 2^j` entry `k` is `lo + k`, the order of the bits form.
pub fn digit_sums(p: u64, lo: u64, digits: &[u64]) -> Vec<u64> {
    (0..(1u64 << digits.len()))
        .map(|k| {
            digits
                .iter()
                .enumerate()
                .filter(|(j, _)| (k >> j) & 1 == 1)
                .fold(lo % p, |acc, (_, &c)| addm(acc, c % p, p))
        })
        .collect()
}

/// A semicolon-separated digit list `c_1;…;c_t` (the `digits=` oracle
/// parameter and the `digits@LO:…` form of `curve25519_family f4cost`).
pub fn parse_digits(list: &str) -> Result<Vec<u64>, String> {
    let digits = list
        .split(';')
        .map(|s| {
            s.trim()
                .parse::<u64>()
                .map_err(|e| format!("digits: `{s}` is not an integer ({e})"))
        })
        .collect::<Result<Vec<u64>, String>>()?;
    if digits.len() > 64 {
        return Err(format!(
            "digits: {} digits; the engine takes at most 64",
            digits.len()
        ));
    }
    Ok(digits)
}

/// The harness base `prime-interval:t=T[,lo=L]`: every point with
/// `x ∈ [L, L + 2^T)` (mod p), one column an abscissa, both signs, in
/// ascending x.  The point set is [`bits_factor_base`]'s, so the base and
/// `pkm-semaev`'s bits membership cannot drift apart.  The whole interval
/// scan is charged like `prime_factor_base`: `2^T` abscissae scanned, one
/// Legendre symbol each, a square root per carrier, and the index build.
pub struct PrimeIntervalBase<'i> {
    pub instance: &'i crate::cryptanalysis::ic_boundary::PrimeInstance,
}

impl PrimeIntervalBase<'_> {
    /// The `(t, lo)` of a `prime-interval` spec, checked against `p`.
    pub fn interval(params: &Params, p: u64) -> Result<(u32, u64), String> {
        if let Some(k) = params.0.keys().find(|k| !matches!(k.as_str(), "t" | "lo")) {
            return Err(format!(
                "prime-interval: unknown parameter `{k}` (takes t, lo)"
            ));
        }
        let t = params.u64("t")?;
        if t == 0 || t >= 64 || (1u64 << t) >= p {
            return Err(format!(
                "prime-interval: t must satisfy 1 <= t and 2^t < p = {p}"
            ));
        }
        let lo = params.u64_or("lo", 0)?;
        if lo >= p {
            return Err(format!("prime-interval: lo must satisfy 0 <= lo < p = {p}"));
        }
        Ok((t as u32, lo))
    }
}

impl super::stages::FactorBaseBuilder<PrimeCurve> for PrimeIntervalBase<'_> {
    fn name(&self) -> &str {
        "prime-interval"
    }

    fn describe(&self, params: &Params) -> String {
        format!(
            "every point with x in [lo, lo + 2^t) mod p, t = {}, lo = {}, one column an abscissa",
            params.get("t").unwrap_or("?"),
            params.get("lo").unwrap_or("0")
        )
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[
            (
                "t",
                "interval width 2^t (2^t < p); pkm-semaev reads it as bits=t",
            ),
            ("lo", "left end of the interval, 0 <= lo < p, default 0"),
        ]
    }

    fn build(
        &self,
        _ctx: &InstanceCtx<PrimeCurve>,
        params: &Params,
        _ops: &mut GroupOps,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let start = Instant::now();
        let curve = &self.instance.curve;
        let p = curve.p;
        let (t, lo) = Self::interval(params, p)?;
        let scanned = 1u64 << t;
        let sqrts = (0..scanned)
            .filter(|&k| curve.legendre(curve.rhs((lo + k) % p)) >= 0)
            .count() as u64;
        if sqrts == 0 {
            return Err(format!(
                "prime-interval: no abscissa in [{lo}, {lo} + 2^{t}) carries a point"
            ));
        }
        let mut fb = bits_factor_base(self.instance, t, lo);
        let (a, n) = (fb.abscissae as u64, fb.points.len() as u64);
        crate::cryptanalysis::ic_boundary::count_index_build(&mut fb, a + n, a);
        fb.cost.wall_ns = start.elapsed().as_nanos() as u64;
        fb.cost.count("abscissae_scanned", scanned);
        fb.cost.count("legendre_symbols", scanned);
        fb.cost.count("sqrt_solves", sqrts);
        Ok(fb)
    }
}

/// `x = w² + s` for `w ∈ [lo, lo + 2^t)` (the `square-bits` grid).
pub fn square_abscissae(p: u64, t: u32, lo: u64, s: u64) -> Vec<u64> {
    (0..(1u64 << t))
        .map(|k| {
            let w = (lo % p + k) % p;
            addm(mulm(w, w, p), s % p, p)
        })
        .collect()
}

/// The 2-descent base: every point with `x = w² + A/3`, `w ∈ [lo, lo + 2^t)`.
pub fn square_bits_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    t: u32,
    lo: u64,
    shift: u64,
) -> FactorBase<PrimePoint> {
    let xs = square_abscissae(inst.curve.p, t, lo, shift);
    abscissa_factor_base(inst, xs, format!("x = w² + A/3, w in [{lo}, {lo} + 2^{t})"))
}

/// One column per abscissa in `xs` that carries a point, both signs.
fn abscissa_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    mut xs: Vec<u64>,
    label: String,
) -> FactorBase<PrimePoint> {
    let curve = &inst.curve;
    let p = curve.p;
    xs.sort_unstable();
    xs.dedup();
    let mut fb = FactorBase::empty(label);
    for x in xs {
        let rhs = curve.rhs(x);
        let Some(y) = curve.sqrt(rhs) else { continue };
        let y = if y == 0 { 0 } else { y.min(p - y) };
        let pt = PrimePoint::affine(x, y);
        let qn = curve.neg(pt);
        let col = fb.abscissae;
        let i = fb.points.len();
        fb.points.push(pt);
        fb.col_of.push(col);
        fb.coef_of.push(1);
        if qn != pt {
            fb.points.push(qn);
            fb.col_of.push(col);
            fb.coef_of.push(inst.r - 1);
            fb.neg_index.push(i + 1);
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i, i + 1]);
        } else {
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i]);
        }
        fb.abscissae += 1;
    }
    fb.columns = fb.abscissae;
    for (i, pt) in fb.points.iter().enumerate() {
        fb.point_index.insert(curve.key(pt), i);
    }
    fb.abscissa_list = fb.x_index.keys().copied().collect();
    fb.abscissa_list.sort_unstable();
    fb
}

pub fn t0_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    q: &T0Quotient,
    t: u32,
    lo: u64,
) -> FactorBase<PrimePoint> {
    let curve = &inst.curve;
    let xs = t0_abscissae(curve, q, t, lo);
    let mut fb = FactorBase::empty(format!("T0-invariant w in [{lo}, {lo} + 2^{t})"));
    for x in xs {
        let rhs = curve.rhs(x);
        let Some(y) = curve.sqrt(rhs) else { continue };
        let y = if y == 0 { 0 } else { y.min(curve.p - y) };
        let pt = PrimePoint::affine(x, y);
        let qn = curve.neg(pt);
        let col = fb.abscissae;
        let i = fb.points.len();
        fb.points.push(pt);
        fb.col_of.push(col);
        fb.coef_of.push(1);
        if qn != pt {
            fb.points.push(qn);
            fb.col_of.push(col);
            fb.coef_of.push(inst.r - 1);
            fb.neg_index.push(i + 1);
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i, i + 1]);
        } else {
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i]);
        }
        fb.abscissae += 1;
    }
    fb.columns = fb.abscissae;
    for (i, pt) in fb.points.iter().enumerate() {
        fb.point_index.insert(curve.key(pt), i);
    }
    fb.abscissa_list = fb.x_index.keys().copied().collect();
    fb.abscissa_list.sort_unstable();
    fb
}

/// Abscissae of a Dickson / `T_2`-torus 2-power tower over `F_p`:
/// `y_{t-1}² = c_top + 2`, `y_j² = y_{j+1} + 2`, `x = (y_0 + lo) mod p`.
/// Requires `2^t` distinct `F_p` roots (e.g. `p ≡ 3 (mod 4)` with `2^{t+2} | p + 1`
/// and `c_top = 0`, such as `M31 = 2^31 − 1` for `1 ≤ t ≤ 29`).
pub fn dickson_abscissae(p: u64, t: u32, lo: u64, c_top: u64) -> Result<Vec<u64>, String> {
    if t == 0 || t >= 30 {
        return Err(format!(
            "pkm-semaev: dickson tower height t = {t} must be in 1..30"
        ));
    }
    let dummy_curve = PrimeCurve { p, a: 0, b: 1 };
    let mut layer = vec![c_top % p];
    for step in (0..t).rev() {
        let mut next = Vec::with_capacity(layer.len() * 2);
        for &u in &layer {
            let rhs = addm(u, 2 % p, p);
            if rhs == 0 {
                return Err(format!(
                    "pkm-semaev: dickson tower ramifies (rhs = 0) at level {step} mod {p}"
                ));
            }
            let Some(r) = dummy_curve.sqrt(rhs) else {
                return Err(format!(
                    "pkm-semaev: dickson tower fails to split in F_{p} at level {step}"
                ));
            };
            let r0 = r.min(p - r);
            let r1 = p - r0;
            next.push(r0);
            if r1 != r0 {
                next.push(r1);
            }
        }
        layer = next;
    }
    let xs: Vec<u64> = layer.into_iter().map(|y0| addm(y0, lo % p, p)).collect();
    let uniq: HashSet<u64> = xs.iter().copied().collect();
    if uniq.len() != (1usize << t) {
        return Err(format!(
            "pkm-semaev: dickson tower produced {} distinct roots instead of 2^{t}",
            uniq.len()
        ));
    }
    Ok(xs)
}

/// Factor base carried by a Dickson / `T_2`-torus tower of height `t`.
pub fn dickson_factor_base(
    inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    t: u32,
    lo: u64,
    c_top: u64,
) -> Result<FactorBase<PrimePoint>, String> {
    let curve = &inst.curve;
    let xs = dickson_abscissae(curve.p, t, lo, c_top)?;
    let mut fb = FactorBase::empty(format!("Dickson/T2 tower t={t}, lo={lo}, c_top={c_top}"));
    for x in xs {
        let rhs = curve.rhs(x);
        let Some(y) = curve.sqrt(rhs) else { continue };
        let y = if y == 0 { 0 } else { y.min(curve.p - y) };
        let pt = PrimePoint::affine(x, y);
        let qn = curve.neg(pt);
        let col = fb.abscissae;
        let i = fb.points.len();
        fb.points.push(pt);
        fb.col_of.push(col);
        fb.coef_of.push(1);
        if qn != pt {
            fb.points.push(qn);
            fb.col_of.push(col);
            fb.coef_of.push(inst.r - 1);
            fb.neg_index.push(i + 1);
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i, i + 1]);
        } else {
            fb.neg_index.push(i);
            fb.x_index.insert(x, vec![i]);
        }
        fb.abscissae += 1;
    }
    fb.columns = fb.abscissae;
    for (i, pt) in fb.points.iter().enumerate() {
        fb.point_index.insert(curve.key(pt), i);
    }
    fb.abscissa_list = fb.x_index.keys().copied().collect();
    fb.abscissa_list.sort_unstable();
    Ok(fb)
}

// ── The oracle ───────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PkmMode {
    Chain,
    /// Bihomogeneous split chain with a normalized identity chart (`m = 3`).
    Projective,
    Full,
    /// Symmetrised `S_{m+1}` via `e_1 … e_m` and curve-once `ParamSymmetricSemaev` (`m ≤ 4`).
    Sym,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PairOrder {
    UuQq,
    QqUu,
    UqUq,
}

impl PairOrder {
    fn name(self) -> &'static str {
        match self {
            Self::UuQq => "uuqq",
            Self::QqUu => "qquu",
            Self::UqUq => "uquq",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PkmEngine {
    F4,
    /// 2-bit packed Radix-4 tower quotient (`Y_{i,l} = y_{i,2l}`) with
    /// un-truncated full-tower exponential weights `w_{i,l} = 4^l`.
    Radix4WpFull,
    /// 2-bit packed Radix-4 tower quotient (`Y_{i,l} = y_{i,2l}`) in unit grading.
    Radix4Dp,
    /// Calibrated Staircase-Adaptive Joux–Vitse Macaulay trace replay over the
    /// tower quotient ring, with exact root verification and cold `f4_tower`
    /// fallback on multi-root (`qdim >= 2`) consistent targets.
    JvReplay,
    /// Public-only matrix-free Sparse Wiedemann XL (`SAC 2026` inverse-free BM
    /// and verified left-kernel unit certificate `u^T M = e_0^T`), with cold
    /// `f4_tower` fallback on multi-root consistent targets.
    WiedemannXl,
    Exhaustive,
    /// `m = 2` univariate elimination: `R(X) = Res_Y(F_V(Y), S₃(Y, x_R, X))
    /// = ∏_{v ∈ V} S₃(v, x_R, X)` by a Karatsuba product tree, then
    /// `gcd(R, F_V)` by Euclid, `F_V = ∏_{v ∈ V}(X − v)` built once.
    ResGcd,
    /// `m = 2` per-element scan: for each `v ∈ V` solve the quadratic
    /// `S₃(v, X, x_R) = 0` and test `X ∈ V` by hash lookup — `O(|V|)`
    /// quadratic solves, the algebraic engines' `O~(|V|)` comparator.
    Scan,
}

/// Tower monomial weight grading for `PkmEngine::F4`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PkmWeights {
    Unit,
    WpFull,
    WpTrunc,
}

/// The Kummer coset `V = g·μ_n`, `n = 2^t`, used implicitly
/// (`base=implicit`): membership and the exponent label `j` of `x = g·ζ^j`
/// by repeated squaring, every field product counted.  `ζ` is the same
/// deterministic root as `primitive_two_power_root`, so `rank(g·ζ^j) = j` is
/// the index of `x` in the explicit `V` list and the descent's canonical
/// order is unchanged.  No list of `V` is formed.  Counters are shared by
/// clones (branch preparations) through `Arc`.
#[derive(Clone, Debug)]
struct ImplicitKummer {
    p: u64,
    t: u32,
    ginv: u64,
    /// `ζ^(-2^k)` for `k = 0..t`.
    inv_pows: Vec<u64>,
    queries: Arc<AtomicU64>,
    query_mults: Arc<AtomicU64>,
    legendre: Arc<AtomicU64>,
    sqrts: Arc<AtomicU64>,
    grid_refusals: Arc<AtomicU64>,
}

fn pow_counted(mut b: u64, mut e: u64, p: u64, mults: &mut u64) -> u64 {
    let mut acc = 1 % p;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            acc = mulm(acc, b, p);
            *mults += 1;
        }
        e >>= 1;
        if e > 0 {
            b = mulm(b, b, p);
            *mults += 1;
        }
    }
    acc
}

impl ImplicitKummer {
    /// Cold set-up: the root search (trials counted), `g⁻¹`, `ζ⁻¹` and its
    /// `t` repeated squares.  O(trials·log p + t) products, no `2^t` term.
    fn new(p: u64, t: u32, g: u64, setup: &mut BTreeMap<String, u64>) -> Result<Self, String> {
        if t == 0 || t >= 63 || !(p - 1).is_multiple_of(1u64 << t) {
            return Err(format!("pkm-semaev: 2^{t} does not divide p − 1"));
        }
        let g = g % p;
        if g == 0 {
            return Err("pkm-semaev: g must be non-zero".into());
        }
        let e = (p - 1) >> t;
        let (mut mults, mut trials) = (0u64, 0u64);
        let mut zeta = None;
        for h in 2..p.min(1 << 20) {
            trials += 1;
            let z = pow_counted(h, e, p, &mut mults);
            let mut w = z;
            for _ in 0..t - 1 {
                w = mulm(w, w, p);
                mults += 1;
            }
            if w != 1 {
                zeta = Some(z);
                break;
            }
        }
        let zeta = zeta.ok_or("pkm-semaev: no primitive 2^t-th root found")?;
        if Some(zeta) != primitive_two_power_root(p, t) {
            return Err("pkm-semaev: implicit root differs from the explicit V root".into());
        }
        let ginv = pow_counted(g, p - 2, p, &mut mults);
        let mut c = pow_counted(zeta, p - 2, p, &mut mults);
        let mut inv_pows = Vec::with_capacity(t as usize);
        for k in 0..t {
            inv_pows.push(c);
            if k + 1 < t {
                c = mulm(c, c, p);
                mults += 1;
            }
        }
        setup.insert("pkm_implicit_root_trials".into(), trials);
        setup.insert("pkm_implicit_setup_fp_mults".into(), mults);
        setup.insert("pkm_implicit_table_entries".into(), u64::from(t));
        setup.insert("pkm_implicit_list_entries".into(), 0);
        Ok(ImplicitKummer {
            p,
            t,
            ginv,
            inv_pows,
            queries: Arc::default(),
            query_mults: Arc::default(),
            legendre: Arc::default(),
            sqrts: Arc::default(),
            grid_refusals: Arc::default(),
        })
    }

    /// `Some(j)` when `x = g·ζ^j ∈ V`, else `None`; O(t²) products.
    fn rank(&self, x: u64) -> Option<u32> {
        let p = self.p;
        let mut m = 0u64;
        let out = (|| {
            let x = x % p;
            if x == 0 {
                return None;
            }
            let mut r = mulm(x, self.ginv, p);
            m += 1;
            let mut s = r;
            for _ in 0..self.t {
                s = mulm(s, s, p);
                m += 1;
            }
            if s != 1 {
                return None;
            }
            let mut j = 0u32;
            for k in 0..self.t {
                let mut s = r;
                for _ in 0..self.t - 1 - k {
                    s = mulm(s, s, p);
                    m += 1;
                }
                if s != 1 {
                    j |= 1 << k;
                    r = mulm(r, self.inv_pows[k as usize], p);
                    m += 1;
                }
            }
            (r == 1).then_some(j)
        })();
        self.queries.fetch_add(1, Ordering::Relaxed);
        self.query_mults.fetch_add(m, Ordering::Relaxed);
        out
    }

    /// `x ∈ V` and `x` carries a curve point (one Legendre symbol).
    fn carries(&self, curve: &PrimeCurve, x: u64) -> bool {
        if self.rank(x).is_none() {
            return false;
        }
        self.legendre.fetch_add(1, Ordering::Relaxed);
        curve.legendre(curve.rhs(x)) >= 0
    }

    fn counters(&self) -> [(&'static str, u64); 5] {
        let g = |a: &AtomicU64| a.load(Ordering::Relaxed);
        [
            ("pkm_implicit_rank_queries", g(&self.queries)),
            ("pkm_implicit_rank_fp_mults", g(&self.query_mults)),
            ("pkm_implicit_legendre_symbols", g(&self.legendre)),
            ("pkm_implicit_sqrt_solves", g(&self.sqrts)),
            ("pkm_implicit_grid_refusals", g(&self.grid_refusals)),
        ]
    }
}

/// `V`'s rank map as the solver reads it: the explicit table, or the
/// implicit Kummer decoder.
#[derive(Clone, Debug)]
enum VIndex {
    Table(HashMap<u64, u32>),
    Implicit(ImplicitKummer),
}

impl VIndex {
    fn get(&self, x: &u64) -> Option<u32> {
        match self {
            VIndex::Table(m) => m.get(x).copied(),
            VIndex::Implicit(k) => k.rank(*x),
        }
    }

    fn contains_key(&self, x: &u64) -> bool {
        self.get(x).is_some()
    }
}

/// What a prepared run holds: the ring, the system split by powers of
/// `x_R`, and the carrier table.
struct Prepared {
    ring: TowerRing,
    /// `eqs[e][k]`: the part of equation `e` with `x_R^k`, in tower normal
    /// form.
    eqs: Vec<Vec<RPoly>>,
    tower_eqs: usize,
    degrees: Vec<u32>,
    /// `V`, in canonical tower order.
    v: Vec<u64>,
    /// Map from `x ∈ V` to its first index in `v` (canonical solution
    /// ordering); the implicit decoder under `base=implicit`, with `v` empty.
    v_rank: VIndex,
    /// For branches with dropped top tower variables on summand 0, the fixed values
    /// of `(0, j)` for `t - g_dropped .. t`.
    fixed_s0_top: Vec<(usize, u64)>,
    /// Curve-once `X_R`-power-split symmetric polynomial (`PkmMode::Sym`).
    param_sym: Option<Arc<ParamSymmetricSemaev>>,
    /// Static roots of each distinct tower square-rule `(a,b,c,d)` over `F_p`.
    /// Filled once in `prepare` so descent DFS does not re-run Tonelli–Shanks
    /// on every branch (the tiny-`t` Dickson `grid()` crossover).
    rule_roots: HashMap<(u64, u64, u64, u64), Vec<u64>>,
}

/// How each summand's abscissa is tied to its `t` tower variables
/// `y_(i,0) … y_(i,t−1)`, i.e. how factor-base membership is imposed.
#[derive(Clone, Debug)]
pub enum Membership {
    /// `x = g·y_0`, `y_j² = y_(j+1)`, `y_(t−1)² = 1`: `V = g·μ_(2^t)`, which
    /// needs `2^t | p − 1` (PKM's Kummer form).
    Kummer,
    /// PKM's isogeny form: `x = y_0`, `y_(j+1) = y_j + τ_j/(y_j − ξ_j)` (a
    /// Vélu 2-isogeny x-map), `y_t = c`, cleared of denominators:
    /// `y_j² = y_j·y_(j+1) − ξ_j·y_(j+1) + ξ_j·y_j − τ_j` and, at the top,
    /// `y_(t−1)² = (c + ξ)·y_(t−1) − cξ − τ`.  No condition on `p`.
    /// `v` is the zero set `x(R' + ⟨Q⟩)` of `prime-isogeny`.
    Isogeny {
        v: Vec<u64>,
        steps: Vec<(u64, u64)>,
        c: u64,
    },
    /// Interval by bits: `x = lo + Σ_j 2^j·b_j`, `b_j² = b_j` (each bit a
    /// top-level tower variable): `V = [lo, lo + 2^t)`.  No condition on `p`.
    Bits { lo: u64 },
    /// Digit set: `x = lo + Σ_j c_j·b_j`, `b_j² = b_j`, with arbitrary digits
    /// `c_j ∈ F_p` in place of `2^j` ([`Membership::Bits`] is
    /// `digits = [1, 2, …, 2^(t−1)]`): the same variables and `b² = b`
    /// rules, only the linear coefficients change.  `V` is the `2^t` subset
    /// sums `lo + Σ_(j∈S) c_j` ([`digit_sums`]), which must be distinct.
    /// Hybrid guessing fixes the top `guess` digits `c_(t−G) … c_(t−1)` of
    /// the first summand, as the bits form fixes its top bits.
    Digits { lo: u64, digits: Vec<u64> },
    /// Interval in Ed25519's Edwards coordinate: `y = Σ_j 2^j b_j`,
    /// `b_j² = b_j`, `y ∈ [0, 2^t) ∖ {1}`, and `x_W = (1 + y)/(1 − y) + s`
    /// (`s = A/3`, the abscissa of `T₀`; `None` until `prepare` derives it
    /// with [`edwards_shift`] or reads `edwards_shift=`).  The summands'
    /// denominators `(1 − y_i)²` are cleared from each `S₃`; `x_R` stays a
    /// variable.  `y = 1` is not in `V`, but the cleared system admits it
    /// when `x_R` is itself in `V` (then `S₃ = N²(x₂ − x_R)²` vanishes at
    /// `D₁ = 0, x₂ = x_R`).
    EdwardsBits { shift: Option<u64> },
    /// The T₀-invariant coordinate `w = z + d/z` (`z = x_W − s`, `s = x_W(T₀)`)
    /// written in bits over `[lo, lo + 2^t)`: `w = lo + Σ 2^j b_j`,
    /// `b_j² = b_j`.  The equation is the Semaev polynomial of the quotient
    /// `E/⟨T₀⟩` at `(w_i + s)` ([`T0Quotient`]), i.e. the T₀-symmetrisation
    /// of `S₃`; `x_R` is replaced by the target's `w_R`.  `q` is derived in
    /// `prepare`.  A solution `(w_1, …, w_m)` is lifted back to points over
    /// each `w_i` (the two roots `z`, `d/z`) and re-added.
    T0Bits { lo: u64, q: Option<T0Quotient> },
    /// 2-descent-filtered interval: `u = w²`, `w = lo + Σ_j 2^j b_j`,
    /// `b_j² = b_j`, `x_W = u + s` (`s = x_W(T₀) = A/3`, `None` until
    /// `prepare`).  On a Montgomery curve whose only rational 2-torsion
    /// point is `T₀ = (0,0)`, `u(P)` is a square exactly when
    /// `P ∈ 2E(F_p)`, so every base point lies in an even cofactor coset
    /// (research/curve25519_torsion_leads_20261103).  Each `x_i` has degree
    /// 2 in its `w_i`, so `S₃` has degree 4 per summand in the bits.
    SquareBits { lo: u64, shift: Option<u64> },
    /// Dickson / `T_2`-torus 2-power tower: `x = y_0 + lo`,
    /// `y_j² = y_{j+1} + 2`, `y_{t-1}² = c_top + 2`.
    Dickson { lo: u64, c_top: u64 },
}

struct Radix4Prepared {
    ring: RadixRing,
    /// `eqs[e][k]`: part of equation `e` multiplying `x_R^k`, in `RadixRing` unit grading.
    eqs: Vec<Vec<XPoly>>,
}

struct MacaulayRowTemplate {
    /// Sorted `(jv_col_idx, vec_of_(xr_power, coeff))` entries for one shifted row.
    entries: Vec<(usize, Vec<(usize, u64)>)>,
}

struct MacaulayPrepared {
    degree: u32,
    nrows: usize,
    ncols: usize,
    n_vars: usize,
    rows: Vec<MacaulayRowTemplate>,
    jv_trace: Option<JvStaircaseTrace>,
}

/// The oracle.  Built by the harness with the base's `t` and `g`, which it
/// reads from the `prime-kummer` spec; `prepare` checks that every
/// abscissa of the base is in `V` and refuses any other base.  The
/// `prime-isogeny` base and an interval base (`bits=T`) select the other
/// [`Membership`] forms.
pub struct PkmSemaevOracle {
    m: u32,
    t: u32,
    g: u64,
    membership: Membership,
    mode: PkmMode,
    /// Explicit balanced m=4 auxiliary topology (`tree=balanced`, affine or
    /// projective according to `mode`).
    balanced_tree: bool,
    pair_lift: bool,
    pair_order: PairOrder,
    engine: PkmEngine,
    weights: PkmWeights,
    jv_degree: Option<u32>,
    jv_max_cols: usize,
    /// Exact `m=2` negative-target filter: run the quadratic scan first and
    /// invoke F4 only when the scan finds at least one abscissa pair.
    scan_prescreen: bool,
    /// Whole prescreen wall, including targets rejected before an F4 call.
    scan_prescreen_wall_ns: u64,
    /// `F_V = ∏_{v ∈ V}(X − v)` for `engine=resgcd`, built on first use.
    resgcd_fv: Option<Vec<u64>>,
    /// `base=implicit`: the Kummer base is used only through its tower
    /// equations and the exponent decoder; the oracle reads no base list.
    implicit: bool,
    implicit_kummer: Option<ImplicitKummer>,
    implicit_setup: BTreeMap<String, u64>,
    /// `gcd=half`: `engine=resgcd` takes gcds by half-GCD (Newton division,
    /// Thull–Yap recursion) instead of classical Euclid.
    resgcd_half: bool,
    /// `mul=ntt`: `engine=resgcd` multiplies by multi-prime NTT (with
    /// transform reuse in the half-GCD's matrix steps) wherever the size-aware
    /// cost model (`UG_NTT_CONSIDER_MIN`) prices it below Karatsuba.
    resgcd_ntt: bool,
    max_degree: u32,
    max_nnz: Option<u64>,
    stop_staircase: Option<usize>,
    budget: Option<Duration>,
    crosscheck: bool,
    /// Hybrid guessing: the top `guess` tower levels / bits of the first
    /// summand are split.
    guess: u32,
    /// Explicit `trace=0|1` override (`None` = auto-enable on `p >= 2^16`).
    trace_explicit: Option<bool>,
    progress: bool,
    /// F4 trace (`trace=1` or default on `p >= 2^16`): learn one minimal-1-witness
    /// refutation trace per branch system at `prepare`, replay per target, and
    /// fall back cleanly to plain F4 on pivot vanish or non-refutation.
    trace: bool,
    /// Parent-to-child `F_p` basis inheritance when `guess > 0` runs plain F4.
    inherit: bool,
    /// Algebraic tower/quotient root descent instead of `O(|V|^m)` `grid()` fallback.
    descent: bool,
    /// `|V|^m` at or below which `grid()` replaces descent (`grid_crossover=`; 0 forces
    /// descent on every domain, which the descent-versus-grid gate uses).
    grid_crossover: u64,
    /// One learned trace per branch system (one entry without guessing).
    traces: Vec<Option<Arc<F4Trace>>>,
    /// Learning cost and shape counters, reported as setup native work.
    trace_setup: BTreeMap<String, u64>,
    /// Cofactor-fiber lifts (`lifts=1`): the rational `h`-torsion `E(F_q)[h]`,
    /// computed once in `prepare`; `decompose` tries the targets `R + K`.
    lifts: bool,
    /// `lifts=2`: ONE F4 system per target (per guess branch) for all the
    /// lifts. The third abscissa is a free ring variable `X`, constrained by
    /// `P_R(X) = Π (X − x(R+K))` over the distinct lift abscissae, built
    /// numerically per target. Set in `prepare` once the fiber is known
    /// (false when the fiber is trivial: then the oracle is the blind one).
    shared_req: bool,
    shared: bool,
    /// The lift targets `R + K` of the call in progress (shared system only),
    /// in the order `lifts=1` tries them.
    shared_pts: Vec<PrimePoint>,
    fiber: Option<CofactorFiber<PrimePoint>>,
    in_lift: bool,
    /// `t0-bits`: `w ↦` the base abscissae over it (target-independent,
    /// built in `prepare`), and the native work of the form.
    t0_map: std::collections::HashMap<u64, Vec<u64>>,
    t0_setup: BTreeMap<String, u64>,
    branches: Vec<Prepared>,
    prepared: Option<Prepared>,
    radix4_prepared: Option<Radix4Prepared>,
    macaulay_prepared: Option<MacaulayPrepared>,
    totals: SolverTotals,
    shape: Option<SystemShape>,
    setup_mults: u64,
    /// `from_spec` constructs an isogeny tower before the pipeline builds
    /// the factor base. Charge that separate work once during `prepare`.
    constructor_ops: Option<GroupOps>,
    constructor_native: BTreeMap<String, u64>,
    native: BTreeMap<String, u64>,
    // Opt-in dataset snapshots. Ordinary callers pay no JSON/trace cost.
    dataset_trace: bool,
    dataset_artifact: Option<serde_json::Value>,
}

#[derive(Default)]
struct BasisDfsStats {
    visited_nodes: u64,
    root_split_branches: u64,
    terminal_leaves: u64,
    algebraic_tuples: u64,
    peak_live_basis_cache_terms: u64,
    branch_copy_basis_terms: u64,
    branch_copy_state_slots: u64,
}

impl PkmSemaevOracle {
    fn record_basis_dfs(&mut self, stats: BasisDfsStats) {
        self.bump("pkm_basis_dfs_visited_nodes", stats.visited_nodes);
        self.bump(
            "pkm_basis_dfs_root_split_branches",
            stats.root_split_branches,
        );
        self.bump("pkm_basis_dfs_terminal_leaves", stats.terminal_leaves);
        self.bump("pkm_basis_dfs_algebraic_tuples", stats.algebraic_tuples);
        let peak = self
            .native
            .entry("pkm_basis_dfs_peak_live_basis_cache_terms_lower_bound_max".into())
            .or_default();
        *peak = (*peak).max(stats.peak_live_basis_cache_terms);
        self.bump(
            "pkm_basis_dfs_branch_copy_basis_terms",
            stats.branch_copy_basis_terms,
        );
        self.bump(
            "pkm_basis_dfs_branch_copy_state_slots",
            stats.branch_copy_state_slots,
        );
    }
    /// Record which normalized projective chart supplied an exact, signed
    /// relation at m=3. Classification is made from the lifted points, not
    /// from an algebraic root alone: the first two summands reach `(1:0)`
    /// exactly when they are inverses. The zero-valued invalid-row counter
    /// is materialized as well.
    fn record_projective_chart(
        &mut self,
        curve: &PrimeCurve,
        fb: &FactorBase<PrimePoint>,
        idx: &[usize],
    ) {
        if self.mode != PkmMode::Projective || idx.len() != 3 {
            return;
        }
        self.native.entry("pkm_invalid_rows".into()).or_insert(0);
        let p = curve.p;
        let a = fb.points[idx[0]];
        let b = fb.points[idx[1]];
        let identity = !a.infinity && !b.infinity && a.x == b.x && addm(a.y, b.y, p) == 0;
        self.bump(
            if identity {
                "pkm_projective_identity_chart_hits"
            } else {
                "pkm_projective_affine_chart_hits"
            },
            1,
        );
    }

    /// `record_projective_chart` on the witness's signed points
    /// (`base=implicit`, where there is no base to index).
    fn record_projective_chart_points(&mut self, curve: &PrimeCurve, pts: &[PrimePoint]) {
        if self.mode != PkmMode::Projective || pts.len() != 3 {
            return;
        }
        self.native.entry("pkm_invalid_rows".into()).or_insert(0);
        let (a, b) = (pts[0], pts[1]);
        let identity = !a.infinity && !b.infinity && a.x == b.x && addm(a.y, b.y, curve.p) == 0;
        self.bump(
            if identity {
                "pkm_projective_identity_chart_hits"
            } else {
                "pkm_projective_affine_chart_hits"
            },
            1,
        );
    }

    /// `base=implicit` sign lift: each leaf must be in `V` and carry a
    /// point; its two points are `(x, ±y)` with `y = curve.sqrt(f(x))` first,
    /// the order the explicit base stores them in; the sign search is the
    /// odometer of [`lift_abscissae`], re-added on the counted ledger.
    /// Returns the signed points and their implicit labels `2j + s`, `s = 0`
    /// for the canonical (smaller) ordinate and `1` for the other.
    pub fn implicit_lift(
        &mut self,
        curve: &PrimeCurve,
        ops: &mut GroupOps,
        xs: &[u64],
        target: PrimePoint,
    ) -> Option<(Vec<PrimePoint>, Vec<usize>)> {
        let k = self.implicit_kummer.clone()?;
        let p = curve.p;
        let mut choices: Vec<Vec<(PrimePoint, usize)>> = Vec::with_capacity(xs.len());
        for &x in xs {
            let j = k.rank(x)? as usize;
            let rhs = curve.rhs(x);
            k.legendre.fetch_add(1, Ordering::Relaxed);
            if curve.legendre(rhs) < 0 {
                return None;
            }
            k.sqrts.fetch_add(1, Ordering::Relaxed);
            let y = curve.sqrt(rhs)?;
            // The canonical (smaller) ordinate first, as the explicit base
            // stores `P` before `−P`.
            let y0 = if y == 0 { 0 } else { y.min(p - y) };
            if y0 == 0 {
                choices.push(vec![(PrimePoint::affine(x, 0), 2 * j)]);
            } else {
                choices.push(vec![
                    (PrimePoint::affine(x, y0), 2 * j),
                    (PrimePoint::affine(x, p - y0), 2 * j + 1),
                ]);
            }
        }
        let mut current = vec![0usize; xs.len()];
        loop {
            let mut acc = curve.identity();
            for (i, &c) in current.iter().enumerate() {
                acc = curve.add(ops, acc, choices[i][c].0);
            }
            if acc == target {
                let pts = current
                    .iter()
                    .enumerate()
                    .map(|(i, &c)| choices[i][c].0)
                    .collect();
                let labels = current
                    .iter()
                    .enumerate()
                    .map(|(i, &c)| choices[i][c].1)
                    .collect();
                return Some((pts, labels));
            }
            let mut i = 0;
            loop {
                if i == current.len() {
                    return None;
                }
                current[i] += 1;
                if current[i] < choices[i].len() {
                    break;
                }
                current[i] = 0;
                i += 1;
            }
        }
    }

    /// `base=implicit` decoder for a harness: the implicit label `j` of an
    /// abscissa, or `None` outside `V` (or before `prepare`).
    pub fn implicit_rank(&self, x: u64) -> Option<u32> {
        self.implicit_kummer.as_ref()?.rank(x)
    }

    /// `m` summands over the Kummer tower `g·μ_{2^t}`.
    pub fn new(m: u32, t: u32, g: u64) -> Self {
        PkmSemaevOracle {
            m,
            t,
            g,
            membership: Membership::Kummer,
            mode: PkmMode::Chain,
            balanced_tree: false,
            pair_lift: false,
            pair_order: PairOrder::UuQq,
            engine: PkmEngine::F4,
            weights: PkmWeights::Unit,
            jv_degree: None,
            jv_max_cols: 2048,
            scan_prescreen: false,
            scan_prescreen_wall_ns: 0,
            resgcd_fv: None,
            implicit: false,
            implicit_kummer: None,
            implicit_setup: BTreeMap::new(),
            resgcd_half: false,
            resgcd_ntt: false,
            max_degree: 12,
            max_nnz: None,
            stop_staircase: None,
            budget: None,
            crosscheck: false,
            guess: 0,
            trace_explicit: None,
            progress: false,
            trace: false,
            inherit: true,
            descent: true,
            grid_crossover: Self::DESCENT_GRID_CROSSOVER,
            traces: Vec::new(),
            trace_setup: BTreeMap::new(),
            lifts: false,
            shared_req: false,
            shared: false,
            shared_pts: Vec::new(),
            fiber: None,
            in_lift: false,
            t0_map: std::collections::HashMap::new(),
            t0_setup: BTreeMap::new(),
            branches: Vec::new(),
            prepared: None,
            radix4_prepared: None,
            macaulay_prepared: None,
            totals: SolverTotals {
                solver: "f4-fp-tower".into(),
                op_unit: "F_p multiply-adds (elimination only)".into(),
                ..Default::default()
            },
            shape: None,
            setup_mults: 0,
            constructor_ops: None,
            constructor_native: BTreeMap::new(),
            native: BTreeMap::new(),
            dataset_trace: false,
            dataset_artifact: None,
        }
    }

    /// `m` summands on PKM's isogeny tower (`prime-isogeny:t=T`): `v` its
    /// zero set, `steps` the `(ξ_j, τ_j)` of the chain, `c = x(Φ(R'))`.
    pub fn new_isogeny(m: u32, t: u32, v: Vec<u64>, steps: Vec<(u64, u64)>, c: u64) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::Isogeny { v, steps, c };
        o
    }

    /// `m` summands with abscissae in `[lo, lo + 2^t)`, written in bits.
    pub fn new_bits(m: u32, t: u32, lo: u64) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::Bits { lo };
        o
    }

    /// `m` summands with `x = lo + Σ_j c_j b_j` over the digit set `digits`
    /// (`t = digits.len()`, checked in `prepare`).
    pub fn new_digits(m: u32, t: u32, lo: u64, digits: Vec<u64>) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::Digits { lo, digits };
        o
    }

    /// `m` summands with `x = (lo + Σ 2^j b_j)² + A/3` (the 2-descent base).
    pub fn new_square_bits(m: u32, t: u32, lo: u64) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::SquareBits { lo, shift: None };
        o
    }

    /// `m` summands with the T₀-invariant `w ∈ [lo, lo + 2^t)` written in bits.
    pub fn new_t0_bits(m: u32, t: u32, lo: u64) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::T0Bits { lo, q: None };
        o
    }

    /// `m` summands over a Dickson / `T_2`-torus tower (`y_j² = y_{j+1} + 2`,
    /// `y_{t-1}² = c_top + 2`, `x = y_0 + lo`).
    pub fn new_dickson(m: u32, t: u32, lo: u64, c_top: u64) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::Dickson { lo, c_top };
        o
    }

    /// The oracle a pipeline spec names, on the tower its factor base was
    /// built from: `prime-kummer:t,g` (the `μ_{2^t}` coset), PKM's isogeny
    /// form `prime-isogeny:t,seed,aux,family,selection` (the tower is rebuilt
    /// deterministically from the same public factor-base parameters and
    /// target curve; that separate rebuild is charged to oracle setup),
    /// or any base with `bits=T[,lo=L]` on the oracle (an
    /// interval written in bits) or `digits=c1;…;ct[,lo=L]` (a digit set,
    /// `t` its length). ecbench and `ic bench` both build the oracle here,
    /// so the two harnesses solve the same system.
    pub fn from_spec(
        m: u32,
        spec: &super::PipelineSpec,
        inst: &crate::cryptanalysis::ic_boundary::PrimeInstance,
    ) -> Result<Self, String> {
        use super::prime_tower::{
            isogeny_tower, supersingular_tower, z2xz8_equal_size_tower, AuxFamily, AuxKind,
        };
        let fb = &spec.factor_base_params;
        let oracle = match spec.factor_base.as_str() {
            "prime-kummer" => Self::new(m, fb.u64("t")? as u32, fb.u64_or("g", 1)?),
            "prime-dickson" => Self::new_dickson(
                m,
                fb.u64("t")? as u32,
                fb.u64_or("lo", 0)?,
                fb.u64_or("c_top", 0)?,
            ),
            "prime-isogeny" => {
                let p = inst.curve.p;
                let t = u32::try_from(fb.u64("t")?)
                    .map_err(|_| "t must be at most 2^32 − 1".to_string())?;
                let seed = fb.u64_or("seed", 0)?;
                let kind = AuxKind::parse(fb.get("aux").unwrap_or("ordinary"), p)?;
                let family = AuxFamily::parse(fb.get("family").unwrap_or("any"))?;
                let selection = fb.get("selection").unwrap_or("seeded");
                let mut scratch = GroupOps::default();
                let tower = if selection == "equal-size" {
                    if kind != AuxKind::Ordinary
                        || family != AuxFamily::Z2xZ8
                        || t != 5
                        || seed != 0
                    {
                        return Err(
                            "equal-size selection requires ordinary aux, family=z2xz8, t=5, seed=0"
                                .into(),
                        );
                    }
                    z2xz8_equal_size_tower(&inst.curve, &mut scratch)
                        .map_err(|failure| failure.reason)?
                } else if selection != "seeded" {
                    return Err(format!("unknown isogeny selection {selection:?}"));
                } else if kind == AuxKind::Ordinary {
                    isogeny_tower(p, t, seed, family, &mut scratch)?
                } else {
                    supersingular_tower(p, t, seed, kind, &mut scratch)?
                };
                let steps = tower.steps.iter().map(|s| (s.xi, s.tau)).collect();
                let mut oracle = Self::new_isogeny(m, t, tower.v.clone(), steps, tower.c);
                oracle.constructor_ops = Some(scratch);
                let cost = &tower.cost;
                for (name, value) in [
                    ("pkm_oracle_aux_curves_tried", cost.curves_tried),
                    ("pkm_oracle_aux_search_gae", cost.search_gae),
                    ("pkm_oracle_aux_tower_build_gae", cost.build_gae),
                    (
                        "pkm_oracle_aux_selection_cosets_tested",
                        cost.selection_cosets_tested,
                    ),
                    (
                        "pkm_oracle_aux_selection_sqrt_calls",
                        cost.selection_sqrt_calls,
                    ),
                    (
                        "pkm_oracle_aux_selection_sqrt_muls_uncharged",
                        cost.selection_sqrt_muls,
                    ),
                    (
                        "pkm_oracle_aux_selection_target_legendre_uncharged",
                        cost.selection_target_legendre,
                    ),
                    (
                        "pkm_oracle_aux_selection_direct_fp_muls_uncharged",
                        cost.selection_direct_fp_muls,
                    ),
                    (
                        "pkm_oracle_aux_selection_pow_fp_muls_uncharged",
                        cost.selection_pow_fp_muls,
                    ),
                    (
                        "pkm_oracle_aux_selection_rhs_fp_muls_uncharged",
                        cost.selection_rhs_fp_muls,
                    ),
                    (
                        "pkm_oracle_aux_selection_curve_check_fp_muls_uncharged",
                        cost.selection_curve_check_fp_muls,
                    ),
                    (
                        "pkm_oracle_aux_velu_direct_fp_muls_uncharged",
                        cost.velu_direct_fp_muls,
                    ),
                    (
                        "pkm_oracle_aux_velu_pow_fp_muls_uncharged",
                        cost.velu_pow_fp_muls,
                    ),
                    (
                        "pkm_oracle_aux_legendre_symbols_uncharged",
                        cost.legendre_symbols,
                    ),
                    ("pkm_oracle_aux_sqrt_solves_uncharged", cost.sqrt_solves),
                    (
                        "pkm_oracle_aux_velu_evaluations_uncharged",
                        cost.velu_evaluations,
                    ),
                ] {
                    if value > 0 {
                        oracle.constructor_native.insert(name.into(), value);
                    }
                }
                // The selector also performs coefficient/Jacobi arithmetic
                // outside the group law. Its complete field price is not yet
                // available; keep the positive omission explicit.
                oracle
                    .constructor_native
                    .insert("pkm_oracle_aux_other_field_work_uncharged".into(), 1);
                oracle
            }
            "prime-interval" => {
                let (t, lo) = PrimeIntervalBase::interval(fb, inst.curve.p)?;
                let op = &spec.oracle_params;
                if op.get("bits").is_some() && op.u64("bits")? != u64::from(t) {
                    return Err(format!(
                        "pkm-semaev: bits={} disagrees with the base's prime-interval t={t}",
                        op.u64("bits")?
                    ));
                }
                if op.get("lo").is_some() && op.u64("lo")? != lo {
                    return Err(format!(
                        "pkm-semaev: lo={} disagrees with the base's prime-interval lo={lo}",
                        op.u64("lo")?
                    ));
                }
                Self::new_bits(m, t, lo)
            }
            _ if spec.oracle_params.get("bits").is_some() => Self::new_bits(
                m,
                spec.oracle_params.u64("bits")? as u32,
                spec.oracle_params.u64_or("lo", 0)?,
            ),
            _ if spec.oracle_params.get("digits").is_some() => {
                let digits = parse_digits(spec.oracle_params.get("digits").unwrap_or(""))?;
                let t = digits.len() as u32;
                Self::new_digits(m, t, spec.oracle_params.u64_or("lo", 0)?, digits)
            }
            _ if spec.oracle_params.get("t0_bits").is_some() => Self::new_t0_bits(
                m,
                spec.oracle_params.u64("t0_bits")? as u32,
                spec.oracle_params.u64_or("lo", 0)?,
            ),
            _ if spec.oracle_params.get("square_bits").is_some() => Self::new_square_bits(
                m,
                spec.oracle_params.u64("square_bits")? as u32,
                spec.oracle_params.u64_or("lo", 0)?,
            ),
            _ if spec.oracle_params.get("edwards_bits").is_some() => {
                Self::new_edwards_bits(m, spec.oracle_params.u64("edwards_bits")? as u32)
            }
            _ if spec.oracle_params.get("dickson").is_some() => Self::new_dickson(
                m,
                spec.oracle_params.u64("dickson")? as u32,
                spec.oracle_params.u64_or("lo", 0)?,
                spec.oracle_params.u64_or("c_top", 0)?,
            ),
            other => {
                return Err(format!(
                    "oracle `pkm-semaev` solves on prime-kummer or prime-isogeny, or on any base \
                     with `bits=T` (an interval [lo, lo + 2^T) written in bits), \
                     `digits=c1;…;ct` (a digit set) or `edwards_bits=T` (Edwards y in \
                     [0, 2^T)), not `{other}`"
                ))
            }
        };
        let budget = (spec.solver_budget_seconds > 0)
            .then(|| Duration::from_secs(spec.solver_budget_seconds));
        Ok(oracle.with_budget(budget))
    }

    /// `m` summands with Edwards `y ∈ [0, 2^t)` written in bits; the shift
    /// `A/3` is derived from the curve in `prepare` unless `edwards_shift=`.
    pub fn new_edwards_bits(m: u32, t: u32) -> Self {
        let mut o = Self::new(m, t, 1);
        o.membership = Membership::EdwardsBits { shift: None };
        o
    }

    /// A wall-clock budget per F4 call (the harness's
    /// `solver_budget_seconds`); `None` is unbounded.
    pub fn with_budget(mut self, budget: Option<Duration>) -> Self {
        self.budget = budget;
        self
    }

    /// Retain the exact prepared quotient system, native F4 report, and
    /// extracted roots for a dataset caller. Private elimination states are
    /// not exposed by the underlying engine and are explicitly identified.
    pub fn enable_dataset_trace(&mut self) {
        self.dataset_trace = true;
        self.dataset_artifact = None;
    }

    pub fn dataset_artifact(&self) -> Option<&serde_json::Value> {
        self.dataset_artifact.as_ref()
    }

    fn polynomial_artifact(poly: &RPoly) -> serde_json::Value {
        use crate::cryptanalysis::f4_fp_tower::{free_of, mask_of};
        serde_json::json!(poly
            .monos
            .iter()
            .zip(&poly.coefs)
            .map(|(&mono, &coefficient)| {
                serde_json::json!({"tower_mask_hex":format!("{:x}",mask_of(mono)),
                "free_exponents":free_of(mono),"coefficient":coefficient.to_string()})
            })
            .collect::<Vec<_>>())
    }

    /// Exact normal-form coefficients of each power of x_R. Together with
    /// the square rules this defines every target-specialized input exactly.
    pub fn prepared_system_artifact(&self) -> Option<serde_json::Value> {
        let prep = self.prepared.as_ref()?;
        Some(serde_json::json!({"schema":"pkm-prepared-system/v1",
            "modulus":prep.ring.p.to_string(),"m":self.m,"t":self.t,"g":self.g.to_string(),
            "mode":format!("{:?}",self.mode),"pair_lift":self.pair_lift,
            "pair_order":self.pair_order.name(),"tower_variables":prep.ring.n_tower(),
            "free_variables":prep.ring.n_free,"variable_order":match self.mode {
                PkmMode::Chain => "tower blocks by summand, then chain auxiliaries",
                PkmMode::Projective => "tower blocks by summand, then projective Z selectors, then projective X auxiliaries",
                PkmMode::Full => "tower blocks by summand",
                PkmMode::Sym => "tower blocks by summand, then elementary symmetric auxiliaries",
            },
            "summand_map":"x_i = g * y_(i,0)",
            "square_rule_convention":"y_j^2 = a*y_j*y_next + b*y_next + c*y_j + d",
            "square_rules":prep.ring.rules.iter().map(|r|serde_json::json!({"next":r.next,
                "a":r.a.to_string(),"b":r.b.to_string(),"c":r.c.to_string(),"d":r.d.to_string()})).collect::<Vec<_>>(),
            "equations_by_target_x_power":prep.eqs.iter().map(|parts|parts.iter().map(Self::polynomial_artifact).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "grid_x":prep.v.iter().map(ToString::to_string).collect::<Vec<_>>(),"original_equation_degrees":prep.degrees,
            "original_equation_recipe":match self.mode {
                PkmMode::Chain if self.balanced_tree => {
                    "balanced m=4 S3 pair sums with affine intermediate x coordinates; identity joins are not represented"
                }
                PkmMode::Chain => "chained S3 with affine intermediate x coordinates",
                PkmMode::Projective if self.pair_lift => "balanced m=4 S3 pair links with symmetric product auxiliaries and normalized projective identity charts",
                PkmMode::Projective if self.balanced_tree => "bihomogeneous balanced m=4 S3 with two normalized projective pair sums and explicit identity charts",
                PkmMode::Projective => "bihomogeneous chained S3 with normalized projective intermediates and explicit identity charts",
                PkmMode::Full => "S_(m+1), m=2 S3 or m=3 S4 resultant",
                PkmMode::Sym => "S_(m+1) through elementary symmetric auxiliaries",
            },
            "trace_gaps":["private internal row/pivot operations and pair rejection witnesses"]}))
    }

    fn bump(&mut self, key: &str, by: u64) {
        *self.native.entry(key.to_string()).or_insert(0) += by;
    }

    fn read_params(&mut self, params: &Params) -> Result<(), String> {
        // Reject unsupported chart and variable-layout requests before a run
        // can silently measure the default left chain.
        for key in ["charts", "layout"] {
            if params.get(key).is_some() {
                return Err(format!(
                    "pkm-semaev: {key} is not implemented by this oracle"
                ));
            }
        }
        self.mode = match params.get("mode") {
            None if self.m >= 3 => PkmMode::Chain,
            None => PkmMode::Full,
            Some("chain") => PkmMode::Chain,
            Some("projective") => PkmMode::Projective,
            Some("full") => PkmMode::Full,
            Some("sym") => PkmMode::Sym,
            Some(o) => {
                return Err(format!(
                    "pkm-semaev: mode is chain, projective, full or sym, not {o}"
                ))
            }
        };
        self.balanced_tree = match params.get("tree") {
            None => false,
            Some("balanced")
                if self.m == 4 && matches!(self.mode, PkmMode::Projective | PkmMode::Chain) =>
            {
                true
            }
            Some("balanced") => {
                return Err("pkm-semaev: tree=balanced needs m=4,mode=chain or projective".into())
            }
            Some(other) => return Err(format!("pkm-semaev: unsupported tree {other}")),
        };
        self.pair_lift = match params.get("pair_lift") {
            None | Some("0") => false,
            Some("1")
                if self.balanced_tree
                    && self.mode == PkmMode::Projective
                    && matches!(self.membership, Membership::Kummer) =>
            {
                true
            }
            Some(_) => {
                return Err(
                    "pkm-semaev: pair_lift=1 needs balanced projective m=4 Kummer mode".into(),
                );
            }
        };
        self.pair_order = match params.get("pair_order") {
            None => PairOrder::UuQq,
            Some("uuqq") if self.pair_lift => PairOrder::UuQq,
            Some("qquu") if self.pair_lift => PairOrder::QqUu,
            Some("uquq") if self.pair_lift => PairOrder::UqUq,
            Some(_) => {
                return Err(
                    "pkm-semaev: pair_order needs pair_lift=1 and uuqq, qquu or uquq".into(),
                )
            }
        };
        let engine_raw = params.get("engine");
        self.engine = match engine_raw {
            None | Some("f4") | Some("f4-wp-full") => PkmEngine::F4,
            Some("radix4-wp-full") => PkmEngine::Radix4WpFull,
            Some("radix4-dp") => PkmEngine::Radix4Dp,
            Some("jv-replay") => PkmEngine::JvReplay,
            Some("wiedemann-xl") => PkmEngine::WiedemannXl,
            Some("exhaustive") => PkmEngine::Exhaustive,
            Some("resgcd") => PkmEngine::ResGcd,
            Some("scan") => PkmEngine::Scan,
            Some(o) => {
                return Err(format!(
                    "pkm-semaev: engine is f4, f4-wp-full, radix4-wp-full, radix4-dp, jv-replay, \
                     wiedemann-xl, exhaustive, resgcd or scan, not {o}"
                ))
            }
        };
        self.weights = match params.get("weights") {
            None if engine_raw == Some("f4-wp-full") => PkmWeights::WpFull,
            None => PkmWeights::Unit,
            Some("unit" | "dp") if engine_raw != Some("f4-wp-full") => PkmWeights::Unit,
            Some("wp_full") => PkmWeights::WpFull,
            Some("wp_trunc") if engine_raw != Some("f4-wp-full") => PkmWeights::WpTrunc,
            Some(o) => {
                return Err(format!(
                    "pkm-semaev: weights is unit, wp_full or wp_trunc (consistent with engine), not {o}"
                ))
            }
        };
        if self.weights != PkmWeights::Unit {
            if self.engine != PkmEngine::F4 {
                return Err(
                    "pkm-semaev: weights=wp_full|wp_trunc applies to engine=f4 (use engine=radix4-wp-full for Radix-4)"
                        .into(),
                );
            }
            if !matches!(
                self.membership,
                Membership::Kummer | Membership::Dickson { .. }
            ) {
                return Err(
                    "pkm-semaev: weights=wp_full|wp_trunc requires a Kummer or Dickson 2-power tower"
                        .into(),
                );
            }
            if self.t > 21 {
                return Err(format!(
                    "pkm-semaev: weights=wp_full|wp_trunc needs t <= 21, got t = {}",
                    self.t
                ));
            }
        }
        self.jv_degree = params
            .get("jv_degree")
            .map(|_| params.u64("jv_degree").map(|v| v as u32))
            .transpose()?;
        self.jv_max_cols = params.u64_or("jv_max_cols", 2048)? as usize;
        self.scan_prescreen = match params.get("prescreen") {
            None | Some("none") => false,
            Some("scan") if self.engine == PkmEngine::F4 && self.m == 2 => true,
            Some("scan") => return Err("pkm-semaev: prescreen=scan needs engine=f4 and m=2".into()),
            Some(o) => return Err(format!("pkm-semaev: prescreen is none or scan, not {o}")),
        };
        self.scan_prescreen_wall_ns = 0;
        self.resgcd_half = match params.get("gcd") {
            None | Some("classical") => false,
            Some("half") => true,
            Some(o) => return Err(format!("pkm-semaev: gcd is classical or half, not {o}")),
        };
        self.resgcd_ntt = match params.get("mul") {
            None | Some("karatsuba") => false,
            Some("ntt") => true,
            Some(o) => return Err(format!("pkm-semaev: mul is karatsuba or ntt, not {o}")),
        };
        if (self.resgcd_half || self.resgcd_ntt) && self.engine != PkmEngine::ResGcd {
            return Err("pkm-semaev: gcd=half and mul=ntt need engine=resgcd".into());
        }
        match self.engine {
            PkmEngine::Exhaustive => self.totals.solver = "tower-exhaustive".into(),
            PkmEngine::ResGcd => {
                let gcd = if params.get("gcd") == Some("half") {
                    "half-gcd"
                } else {
                    "gcd"
                };
                let mul = if params.get("mul") == Some("ntt") {
                    "-ntt"
                } else {
                    ""
                };
                self.totals.solver = format!("univariate-resultant-{gcd}{mul}");
            }
            PkmEngine::Scan => self.totals.solver = "quadratic-scan".into(),
            PkmEngine::Radix4WpFull => {
                self.totals.solver = "f4-fp-tower-radix4-wp-full".into();
                self.totals.op_unit = "F_p multiply-adds (elimination only)".into();
            }
            PkmEngine::Radix4Dp => {
                self.totals.solver = "f4-fp-tower-radix4-dp".into();
                self.totals.op_unit = "F_p multiply-adds (elimination only)".into();
            }
            PkmEngine::JvReplay => {
                self.totals.solver = "jv-staircase-adaptive-replay".into();
                self.totals.op_unit = "F_p arithmetic ops (JV replay + consistent fallback)".into();
            }
            PkmEngine::WiedemannXl => {
                self.totals.solver = "sparse-wiedemann-xl".into();
                self.totals.op_unit =
                    "F_p arithmetic ops (Wiedemann XL + consistent fallback)".into();
            }
            PkmEngine::F4 if self.scan_prescreen => {
                self.totals.solver = "f4-fp-tower-exact-scan-prescreen".into();
                self.totals.op_unit =
                    "F4 multiply-adds (elimination only; exact scan prescreen included in whole-call wall)"
                        .into();
            }
            PkmEngine::F4 => {
                self.totals.solver = match self.weights {
                    PkmWeights::Unit => "f4-fp-tower".into(),
                    PkmWeights::WpFull => "f4-fp-tower-wp-full".into(),
                    PkmWeights::WpTrunc => "f4-fp-tower-wp-trunc".into(),
                };
                self.totals.op_unit = "F_p multiply-adds (elimination only)".into();
            }
        }
        let default_degree = if (self.engine == PkmEngine::F4 && self.weights != PkmWeights::Unit)
            || self.engine == PkmEngine::Radix4WpFull
        {
            let cap = if self.engine == PkmEngine::Radix4WpFull {
                u64::from(MAX_RADIX_DEGREE)
            } else {
                u64::from(MAX_KEY_DEGREE)
            };
            ((4u64 << self.t.min(20)).min(cap) as u32).max(256)
        } else {
            12
        };
        self.max_degree = params
            .get("degree")
            .map(|_| params.u64("degree").map(|v| v as u32))
            .transpose()?
            .unwrap_or(default_degree);
        self.max_nnz = params
            .get("max_nnz")
            .map(|_| params.u64("max_nnz"))
            .transpose()?;
        self.stop_staircase = params
            .get("staircase")
            .map(|_| params.u64("staircase").map(|v| v as usize))
            .transpose()?;
        self.crosscheck = params.flag("crosscheck");
        self.guess = params.u64_or("guess", 0)? as u32;
        self.trace_explicit = match params.get("trace") {
            None => None,
            Some(_) => match params.u64("trace")? {
                0 => Some(false),
                1 => Some(true),
                o => return Err(format!("pkm-semaev: trace is 0 or 1, not {o}")),
            },
        };
        self.progress = match params.u64_or("progress", 0)? {
            0 => false,
            1 if self.engine == PkmEngine::F4 => true,
            _ => return Err("pkm-semaev: progress is 0 or 1 and needs engine=f4".into()),
        };
        if self.trace_explicit == Some(true)
            && (self.engine != PkmEngine::F4 || self.stop_staircase.is_some())
        {
            return Err("pkm-semaev: trace=1 needs engine=f4 and no staircase stop".into());
        }
        self.inherit = match params.u64_or("inherit", 1)? {
            0 => false,
            1 => true,
            o => return Err(format!("pkm-semaev: inherit is 0 or 1, not {o}")),
        };
        self.descent = match params.u64_or("descent", 1)? {
            0 => false,
            1 => true,
            o => return Err(format!("pkm-semaev: descent is 0 or 1, not {o}")),
        };
        self.grid_crossover = params.u64_or("grid_crossover", Self::DESCENT_GRID_CROSSOVER)?;
        let lifts = params.u64_or("lifts", 0)?;
        if lifts > 2 {
            return Err(format!("pkm-semaev: lifts is 0, 1 or 2, not {lifts}"));
        }
        self.lifts = lifts >= 1;
        self.shared_req = lifts == 2;
        if self.scan_prescreen
            && (lifts != 0 || matches!(self.membership, Membership::T0Bits { .. }))
        {
            return Err(
                "pkm-semaev: prescreen=scan needs lifts=0 and a direct base-abscissa membership form"
                    .into(),
            );
        }
        if self.shared_req
            && (self.engine != PkmEngine::F4
                || self.stop_staircase.is_some()
                || self.m != 2
                || matches!(self.mode, PkmMode::Projective | PkmMode::Sym))
        {
            return Err(
                "pkm-semaev: lifts=2 (shared system) needs engine=f4, m=2, mode=chain|full and no staircase stop"
                    .into(),
            );
        }
        if self.guess > 0 && (self.guess >= self.t || self.guess > 12) {
            return Err(format!(
                "pkm-semaev: guess = {} must be below the tower height {} and at most 12",
                self.guess, self.t
            ));
        }
        if self.mode == PkmMode::Chain && self.m < 3 {
            self.mode = PkmMode::Full; // m = 2: S₃ alone, no free unknown
        }
        if self.mode == PkmMode::Projective && self.m < 3 {
            return Err("pkm-semaev: projective mode needs m >= 3".into());
        }
        if self.engine == PkmEngine::Scan && self.m != 2 {
            return Err(format!(
                "pkm-semaev: engine=scan takes m = 2, not {}",
                self.m
            ));
        }
        if self.engine == PkmEngine::ResGcd && !(2..=3).contains(&self.m) {
            return Err(format!(
                "pkm-semaev: engine=resgcd takes m = 2 or 3, not {}",
                self.m
            ));
        }
        let algebraic_descent_engine = matches!(
            self.engine,
            PkmEngine::F4
                | PkmEngine::Radix4WpFull
                | PkmEngine::Radix4Dp
                | PkmEngine::JvReplay
                | PkmEngine::WiedemannXl
        );
        if !algebraic_descent_engine || !self.descent || self.crosscheck {
            if !(2..=5).contains(&self.m) {
                return Err(format!(
                    "pkm-semaev: grid/crosscheck modes take m in 2..=5, not {}",
                    self.m
                ));
            }
        } else {
            let max_free = if matches!(self.engine, PkmEngine::Radix4WpFull | PkmEngine::Radix4Dp) {
                MAX_XFREE as u32
            } else {
                MAX_FREE as u32
            };
            let max_m = match self.mode {
                PkmMode::Full => 3,
                PkmMode::Projective => max_free + 2,
                PkmMode::Sym => 4,
                PkmMode::Chain => max_free + 2,
            };
            if !(2..=max_m).contains(&self.m) {
                return Err(format!(
                    "pkm-semaev: mode {:?} takes m in 2..={max_m}, not {}",
                    self.mode, self.m
                ));
            }
        }
        if matches!(self.engine, PkmEngine::Radix4WpFull | PkmEngine::Radix4Dp) {
            if !matches!(
                self.membership,
                Membership::Kummer | Membership::Dickson { .. }
            ) {
                return Err(
                    "pkm-semaev: engine=radix4-wp-full|radix4-dp requires a Kummer or Dickson tower"
                        .into(),
                );
            }
            if self.t < 2 || !self.t.is_multiple_of(2) {
                return Err(format!(
                    "pkm-semaev: engine=radix4-* requires even tower height t >= 2, got t = {}",
                    self.t
                ));
            }
            let t_half = (self.t / 2) as usize;
            if self.engine == PkmEngine::Radix4WpFull && t_half > 11 {
                return Err(format!(
                    "pkm-semaev: engine=radix4-wp-full requires t/2 <= 11, got t/2 = {t_half}"
                ));
            }
            if self.guess > 0 || self.shared_req {
                return Err(
                    "pkm-semaev: engine=radix4-* does not take guess > 0 or lifts = 2".into(),
                );
            }
            let selectors = if self.mode == PkmMode::Projective {
                (self.m - 2) as usize
            } else {
                0
            };
            let r4_tower_vars = (self.m as usize) * t_half + selectors;
            if r4_tower_vars > MAX_XTOWER {
                return Err(format!(
                    "pkm-semaev: engine=radix4-* takes at most {MAX_XTOWER} packed lanes, got {r4_tower_vars}"
                ));
            }
        }
        if matches!(self.engine, PkmEngine::JvReplay | PkmEngine::WiedemannXl) {
            if self.guess > 0 || self.shared_req {
                return Err(
                    "pkm-semaev: engine=jv-replay|wiedemann-xl does not take guess > 0 or lifts = 2"
                        .into(),
                );
            }
            if self.mode == PkmMode::Sym {
                return Err(
                    "pkm-semaev: engine=jv-replay|wiedemann-xl uses mode=full|chain|projective"
                        .into(),
                );
            }
        }
        if self.mode == PkmMode::Sym && matches!(self.membership, Membership::EdwardsBits { .. }) {
            return Err("pkm-semaev: mode=sym is not supported with edwards_bits".into());
        }
        let selectors = if self.mode == PkmMode::Projective {
            (self.m - 2) as usize
        } else {
            0
        };
        let tower_variables = (self.m * self.t) as usize + selectors;
        if self.t == 0 || tower_variables > 64 {
            return Err(format!(
                "pkm-semaev: {tower_variables} tower variables including projective selectors; the engine takes 1 to 64"
            ));
        }
        self.implicit = match params.get("base") {
            None | Some("explicit") => false,
            Some("implicit") => true,
            Some(o) => {
                return Err(format!("pkm-semaev: base is explicit or implicit, not {o}"));
            }
        };
        if self.implicit
            && !(matches!(self.membership, Membership::Kummer)
                && self.engine == PkmEngine::F4
                && self.descent
                && self.grid_crossover == 0
                && !self.crosscheck
                && !self.lifts
                && self.guess == 0)
        {
            return Err(
                "pkm-semaev: base=implicit needs the Kummer tower, engine=f4, descent=1, \
                 grid_crossover=0, no crosscheck, lifts=0 and guess=0"
                    .into(),
            );
        }
        Ok(())
    }

    /// Build the ring and the system with `x_R` as a variable, then split
    /// by powers of `x_R`.
    fn finish_prepare(&mut self, curve: &PrimeCurve, check_mults: u64) -> Result<(), String> {
        self.trace = match self.trace_explicit {
            Some(on) => on,
            None => {
                curve.p >= (1 << 16)
                    && self.engine == PkmEngine::F4
                    && self.weights == PkmWeights::Unit
                    && self.stop_staircase.is_none()
                    && !self.dataset_trace
            }
        };
        let (a, b) = self.s3_coefficients(curve);
        let param_sym = if self.mode == PkmMode::Sym {
            Some(Arc::new(ParamSymmetricSemaev::build(
                self.m as usize,
                a,
                b,
                curve.p,
            )?))
        } else {
            None
        };
        let prep = self.build_system_with_sym(curve, param_sym.clone());
        if matches!(self.membership, Membership::Kummer) {
            // The explicit arm lists `V` (one product an entry) and maps it;
            // the implicit arm lists nothing.
            let n = prep.v.len() as u64;
            self.implicit_setup.insert("pkm_v_list_entries".into(), n);
            self.implicit_setup
                .insert("pkm_v_list_fp_mults_uncharged".into(), n);
            let ranked = match &prep.v_rank {
                VIndex::Table(m) => m.len() as u64,
                VIndex::Implicit(_) => 0,
            };
            self.implicit_setup
                .insert("pkm_v_rank_entries".into(), ranked);
        }
        let n_vars = prep.ring.n_vars();
        let mut degrees = prep.degrees.clone();
        if let Some(sym) = &param_sym {
            degrees.push((1u32 << (sym.m - 1)) * 2);
        }
        degrees.extend(std::iter::repeat_n(2, prep.tower_eqs));
        if self.shared {
            degrees.push(self.fiber.as_ref().map_or(1, |f| f.size() as u32));
        }
        self.shape = Some(SystemShape {
            n_vars,
            n_equations: prep.eqs.len()
                + usize::from(param_sym.is_some())
                + prep.tower_eqs
                + usize::from(self.shared),
            degrees,
            semi_regular_degree: None,
        });
        self.setup_mults = check_mults;
        self.branches = if self.guess == 0 {
            Vec::new()
        } else if matches!(
            self.membership,
            Membership::Kummer | Membership::Dickson { .. }
        ) {
            Self::build_dropped_tower_branches(&prep, curve, self.t as usize, self.guess as usize)?
        } else {
            (0..(1u64 << self.guess))
                .map(|idx| self.build_system_fixed(curve, Some(idx), param_sym.clone()))
                .collect()
        };
        self.radix4_prepared =
            if matches!(self.engine, PkmEngine::Radix4WpFull | PkmEngine::Radix4Dp) {
                Some(self.build_radix4_prepared(&prep))
            } else {
                None
            };
        self.traces.clear();
        self.trace_setup.clear();
        if let Some(sym) = &param_sym {
            self.trace_setup
                .insert("pkm_param_sym_setup_mults".into(), sym.setup_fp_mults);
        }
        self.macaulay_prepared =
            if matches!(self.engine, PkmEngine::JvReplay | PkmEngine::WiedemannXl) {
                Some(self.build_macaulay_prepared(&prep))
            } else {
                None
            };
        self.prepared = Some(prep);
        if self.trace {
            self.learn_traces();
        }
        Ok(())
    }

    fn tower_weights_for(&self, dropped_s0: usize) -> Option<TowerWeights> {
        match self.weights {
            PkmWeights::Unit => None,
            PkmWeights::WpFull | PkmWeights::WpTrunc => {
                let t = self.t as usize;
                let m = self.m as usize;
                let k = match self.weights {
                    PkmWeights::WpFull => t as u32,
                    PkmWeights::WpTrunc => 4,
                    PkmWeights::Unit => unreachable!(),
                };
                let mut w = Vec::with_capacity(m * t);
                for j in 0..t.saturating_sub(dropped_s0) {
                    w.push(1u32 << ((j as u32) % k));
                }
                for _ in 1..m {
                    for j in 0..t {
                        w.push(1u32 << ((j as u32) % k));
                    }
                }
                Some(TowerWeights::from_slice(&w))
            }
        }
    }

    fn rekey_basis_to_unit(p: u64, basis: &[RPoly]) -> Vec<RPoly> {
        let fp = Fp::new(p);
        basis
            .iter()
            .map(|g| {
                let terms: Vec<_> = g
                    .monos
                    .iter()
                    .zip(&g.coefs)
                    .map(|(&mo, &cf)| (mono(mask_of(mo), free_of(mo)), u64::from(cf)))
                    .collect();
                RPoly::from_terms(fp, terms)
            })
            .collect()
    }

    /// The F4 options of a run (the budget clock starts here).
    fn f4_options(&self) -> TowerF4Options {
        self.f4_options_for_dropped(0)
    }

    fn f4_options_for_dropped(&self, dropped_s0: usize) -> TowerF4Options {
        let mut opts = TowerF4Options::new(self.max_degree);
        if let Some(w) = self.tower_weights_for(dropped_s0) {
            opts = opts.with_weights(w);
        }
        if self.progress {
            opts = opts.on_progress(report_f4_progress);
            opts.on_stop = Some(report_f4_stop);
        }
        if let Some(b) = self.budget {
            opts = opts.with_budget(b);
        }
        if let Some(n) = self.max_nnz {
            opts = opts.with_max_nnz(n);
        }
        if let Some(s) = self.stop_staircase {
            opts = opts.stopping_below(s);
        }
        opts
    }

    /// Build the 2-bit packed Radix-4 presentation (`Y_{i,l} = y_{i,2l}`) via
    /// the exact isomorphism `y_{i,2l} -> Y_{i,l}`, `y_{i,2l+1} -> Y_{i,l}^2 - c_dickson`.
    fn build_radix4_prepared(&self, prep: &Prepared) -> Radix4Prepared {
        let p = prep.ring.p;
        let m = self.m as usize;
        let t = self.t as usize;
        let t_half = t / 2;
        let n_selectors = if self.mode == PkmMode::Projective {
            m - 2
        } else {
            0
        };
        let mut rules = Vec::with_capacity(m * t_half + n_selectors);
        let dickson_c = match &self.membership {
            Membership::Kummer => None,
            Membership::Dickson { c_top, .. } => Some(*c_top % p),
            _ => unreachable!("checked in read_params"),
        };
        for i in 0..m {
            for l in 0..t_half {
                let top = l + 1 == t_half;
                let next = (!top).then_some((i * t_half + l + 1) as u8);
                match dickson_c {
                    None => rules.push(PowRule::kummer(4, next)),
                    Some(c_top) => {
                        let c0 = if top {
                            subm(c_top, 2 % p, p)
                        } else {
                            subm(0, 2 % p, p)
                        };
                        let b0 = u64::from(!top);
                        rules.push(PowRule {
                            radix: 4,
                            next,
                            c: [c0, 0, 4 % p, 0],
                            b: [b0, 0, 0, 0],
                        });
                    }
                }
            }
        }
        for _ in 0..n_selectors {
            rules.push(PowRule {
                radix: 2,
                next: None,
                c: [0, 1, 0, 0],
                b: [0; 4],
            });
        }
        let ring = RadixRing {
            p,
            rules,
            n_free: prep.ring.n_free,
        };
        ring.check();
        let n_r4_vars = ring.n_vars();
        let r4_n_t = ring.n_tower();
        let convert_rpoly = |g: &RPoly| -> XPoly {
            let mut raw_terms: Vec<(Vec<u32>, u64)> = Vec::new();
            for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                let msk = mask_of(mo);
                let fr = free_of(mo);
                let mut cur_branches: Vec<(Vec<u32>, u64)> =
                    vec![(vec![0u32; n_r4_vars], u64::from(cf))];
                for k in 0..ring.n_free {
                    cur_branches[0].0[r4_n_t + k] = u32::from(fr[k]);
                }
                for sel in 0..n_selectors {
                    if ((msk >> (m * t + sel)) & 1) != 0 {
                        cur_branches[0].0[m * t_half + sel] = 1;
                    }
                }
                for i in 0..m {
                    for l in 0..t_half {
                        let b_even = ((msk >> (i * t + 2 * l)) & 1) as u32;
                        let b_odd = ((msk >> (i * t + 2 * l + 1)) & 1) as u32;
                        let lane = i * t_half + l;
                        if b_odd == 0 {
                            if b_even == 1 {
                                for (exps, _) in &mut cur_branches {
                                    exps[lane] += 1;
                                }
                            }
                        } else if dickson_c.is_none() {
                            for (exps, _) in &mut cur_branches {
                                exps[lane] += 2 + b_even;
                            }
                        } else {
                            // Dickson: y_{i,2l+1} = Y_{i,l}^2 - 2.
                            let neg2 = subm(0, 2 % p, p);
                            let mut next_branches = Vec::with_capacity(cur_branches.len() * 2);
                            for (exps, c_val) in cur_branches {
                                let mut e_hi = exps.clone();
                                e_hi[lane] += 2 + b_even;
                                next_branches.push((e_hi, c_val));
                                let mut e_lo = exps;
                                e_lo[lane] += b_even;
                                next_branches.push((e_lo, mulm(c_val, neg2, p)));
                            }
                            cur_branches = next_branches;
                        }
                    }
                }
                raw_terms.extend(cur_branches);
            }
            ring.from_raw(&raw_terms)
        };
        let eqs = prep
            .eqs
            .iter()
            .map(|parts| parts.iter().map(convert_rpoly).collect())
            .collect();
        Radix4Prepared { ring, eqs }
    }

    fn specialise_radix4(&mut self, x_r: u64) -> Vec<XPoly> {
        let r4 = self.radix4_prepared.as_ref().expect("radix4 prepared");
        let prep = self.prepared.as_ref().expect("prepared");
        let p = r4.ring.p;
        let fp = Fp::new(p);
        let mut mults = 0u64;
        let mut out = Vec::with_capacity(r4.eqs.len() + usize::from(prep.param_sym.is_some()));
        for parts in &r4.eqs {
            let mut terms: Vec<(XMono, u64)> = Vec::new();
            let mut pw = 1u64;
            for (k, part) in parts.iter().enumerate() {
                if k > 0 {
                    pw = mulm(pw, x_r, p);
                    mults += 1;
                }
                for (&mo, &c) in part.monos.iter().zip(&part.coefs) {
                    let v = if k == 0 {
                        u64::from(c)
                    } else {
                        mults += 1;
                        mulm(u64::from(c), pw, p)
                    };
                    terms.push((mo, v));
                }
            }
            out.push(XPoly::from_terms(fp, terms));
        }
        if let Some(sym) = &prep.param_sym {
            let (sym_terms, sym_mults) = sym.specialize(x_r);
            mults += sym_mults;
            let terms: Vec<(XMono, u64)> = sym_terms
                .into_iter()
                .map(|(exp4, coef)| {
                    let mut free = [0u8; MAX_XFREE];
                    free[..exp4.len()].copy_from_slice(&exp4);
                    (x_mono(0, free), coef)
                })
                .collect();
            out.push(XPoly::from_terms(fp, terms));
        }
        self.bump("pkm_system_fp_mults_uncharged", mults);
        let terms = out.iter().map(|q| q.len() as u64).sum::<u64>();
        self.bump("pkm_system_terms", terms);
        self.bump("pkm_system_specialisations", 1);
        out
    }

    /// Lift a Radix-4 basis (`Y_{i,l}`) into the Radix-2 `TowerRing` (`y_{i,2l}`)
    /// in unit grading so `extract_solutions_from_basis` resolves every root algebraically.
    fn lift_radix4_basis_to_tower(&self, ring2: &TowerRing, basis: &[XPoly]) -> Vec<RPoly> {
        let m = self.m as usize;
        let t = self.t as usize;
        let t_half = t / 2;
        let n_selectors = if self.mode == PkmMode::Projective {
            m - 2
        } else {
            0
        };
        let n_t2 = ring2.n_tower();
        let n_vars2 = ring2.n_vars();
        basis
            .iter()
            .filter(|g| !g.is_empty())
            .map(|g| {
                let mut raw: Vec<(Vec<u32>, u64)> = Vec::with_capacity(g.len());
                for (&xm, &cf) in g.monos.iter().zip(&g.coefs) {
                    let tw = x_tw(xm);
                    let fr = x_free(xm);
                    let mut exps = vec![0u32; n_vars2];
                    for i in 0..m {
                        for l in 0..t_half {
                            let lane = i * t_half + l;
                            let ej = ((tw >> (2 * lane)) & 3) as u32;
                            if ej > 0 {
                                exps[i * t + 2 * l] = ej;
                            }
                        }
                    }
                    for sel in 0..n_selectors {
                        let lane = m * t_half + sel;
                        let ej = ((tw >> (2 * lane)) & 3) as u32;
                        if ej > 0 {
                            exps[m * t + sel] = ej;
                        }
                    }
                    for k in 0..ring2.n_free {
                        exps[n_t2 + k] = u32::from(fr[k]);
                    }
                    raw.push((exps, u64::from(cf)));
                }
                ring2.from_raw(&raw)
            })
            .collect()
    }

    /// Precompute the fixed-column-order `TowerRing` Macaulay template and
    /// calibrate `JvStaircaseTrace` on a deterministic public UNSAT target `x_R`.
    fn build_macaulay_prepared(&mut self, prep: &Prepared) -> MacaulayPrepared {
        let p = prep.ring.p;
        let n_t = prep.ring.n_tower();
        let n_f = prep.ring.n_free;
        let n_vars = n_t + n_f;
        let max_eq_deg = prep
            .eqs
            .iter()
            .flat_map(|parts| parts.iter())
            .filter_map(|g| g.monos.first().map(|&mo| degree_of(mo)))
            .max()
            .unwrap_or(2);

        let mut var_monos = Vec::with_capacity(n_vars);
        for j in 0..n_t {
            var_monos.push(mono(1u64 << j, [0; MAX_FREE]));
        }
        for k in 0..n_f {
            let mut fr = [0u8; MAX_FREE];
            fr[k] = 1;
            var_monos.push(mono(0, fr));
        }
        let var_set: HashSet<Mono> = var_monos.iter().copied().collect();

        // Enumerate standard `TowerRing` monomials by unweighted degree up to `max_shift_deg`.
        let (deg_lo, deg_hi) = match self.jv_degree {
            Some(d) => (d, d),
            None => {
                let lo = max_eq_deg.max(3);
                let hi = ((n_vars as u32) + max_eq_deg).clamp(lo, 14);
                (lo, hi)
            }
        };
        let max_shift_deg = if n_f == 0 {
            (deg_hi as usize).min(n_t)
        } else {
            deg_hi.saturating_sub(1) as usize
        };
        let mut monos_by_deg: Vec<Vec<Mono>> = vec![vec![ONE]];
        let mut seen_shifts: HashSet<Mono> = HashSet::from([ONE]);
        for d in 1..=max_shift_deg {
            let mut next_d = Vec::new();
            for &prev in &monos_by_deg[d - 1] {
                let msk = mask_of(prev);
                let fr = free_of(prev);
                for j in 0..n_t {
                    if ((msk >> j) & 1) == 0 {
                        let cand = mono(msk | (1u64 << j), fr);
                        if seen_shifts.insert(cand) {
                            next_d.push(cand);
                        }
                    }
                }
                for k in 0..n_f {
                    if fr[k] < 255 {
                        let mut fr2 = fr;
                        fr2[k] += 1;
                        let cand = mono(msk, fr2);
                        if seen_shifts.insert(cand) {
                            next_d.push(cand);
                        }
                    }
                }
            }
            next_d.sort_unstable_by(|a, b| b.cmp(a));
            monos_by_deg.push(next_d);
        }

        let mut chosen: Option<MacaulayPrepared> = None;
        for cand_deg in deg_lo..=deg_hi {
            let mut shifted_rows: Vec<Vec<RPoly>> = Vec::new();
            let mut higher_monos: HashSet<Mono> = HashSet::new();
            for parts in &prep.eqs {
                let eq_deg = parts
                    .iter()
                    .filter_map(|g| g.monos.first().map(|&mo| degree_of(mo)))
                    .max()
                    .unwrap_or(0);
                let max_s = cand_deg.saturating_sub(eq_deg) as usize;
                for s_deg in 0..=max_s.min(monos_by_deg.len() - 1) {
                    for &sm in &monos_by_deg[s_deg] {
                        let sparts: Vec<RPoly> =
                            parts.iter().map(|pt| prep.ring.mul_mono(pt, sm)).collect();
                        if sparts.iter().all(RPoly::is_empty) {
                            continue;
                        }
                        for sp in &sparts {
                            for &mo in &sp.monos {
                                if mo != ONE && !var_set.contains(&mo) {
                                    higher_monos.insert(mo);
                                }
                            }
                        }
                        shifted_rows.push(sparts);
                    }
                }
            }
            let mut hi_vec: Vec<Mono> = higher_monos.into_iter().collect();
            hi_vec.sort_unstable_by(|a, b| b.cmp(a));
            let ncols = hi_vec.len() + n_vars + 1;
            if ncols > self.jv_max_cols && chosen.is_some() {
                break;
            }
            let mut col_of: HashMap<Mono, usize> = HashMap::with_capacity(ncols);
            for (idx, &mo) in hi_vec.iter().enumerate() {
                col_of.insert(mo, idx);
            }
            for (i, &vmo) in var_monos.iter().enumerate() {
                col_of.insert(vmo, hi_vec.len() + i);
            }
            col_of.insert(ONE, ncols - 1);

            let rows: Vec<MacaulayRowTemplate> = shifted_rows
                .into_iter()
                .map(|sparts| {
                    let mut by_col: BTreeMap<usize, Vec<(usize, u64)>> = BTreeMap::new();
                    for (k, sp) in sparts.into_iter().enumerate() {
                        for (&mo, &cf) in sp.monos.iter().zip(&sp.coefs) {
                            by_col
                                .entry(col_of[&mo])
                                .or_default()
                                .push((k, u64::from(cf)));
                        }
                    }
                    MacaulayRowTemplate {
                        entries: by_col.into_iter().collect(),
                    }
                })
                .collect();
            let nrows = rows.len();

            // Attempt public deterministic calibration on up to 8 candidate `x_R` values.
            let mut x_r = 0x9e37_79b9_7f4a_7c15u64 % p;
            let mut learned_trace = None;
            if nrows > 0 {
                for _ in 0..8 {
                    x_r = (x_r
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1_442_695_040_888_963_407))
                        % p;
                    let (spec_rows, _) = Self::eval_macaulay_rows(&rows, x_r, p);
                    if let Ok(tr) = JvStaircaseTrace::learn_from_miss(&spec_rows, ncols, n_vars, p)
                    {
                        learned_trace = Some(tr);
                        break;
                    }
                }
            }
            let calibrated = learned_trace.is_some();
            chosen = Some(MacaulayPrepared {
                degree: cand_deg,
                nrows,
                ncols,
                n_vars,
                rows,
                jv_trace: learned_trace,
            });
            if calibrated || ncols >= self.jv_max_cols {
                break;
            }
        }
        let mp = chosen.expect("at least one Macaulay degree candidate");
        self.trace_setup
            .insert("pkm_macaulay_degree".into(), u64::from(mp.degree));
        self.trace_setup
            .insert("pkm_macaulay_nrows".into(), mp.nrows as u64);
        self.trace_setup
            .insert("pkm_macaulay_ncols".into(), mp.ncols as u64);
        self.trace_setup
            .insert("pkm_jv_calibrated".into(), u64::from(mp.jv_trace.is_some()));
        mp
    }

    fn eval_macaulay_rows(
        rows: &[MacaulayRowTemplate],
        x_r: u64,
        p: u64,
    ) -> (Vec<Vec<(usize, u64)>>, u64) {
        let mut mults = 0u64;
        let mut pws = vec![1u64, x_r % p];
        let mut out = Vec::with_capacity(rows.len());
        for row in rows {
            let mut rvec = Vec::with_capacity(row.entries.len());
            for &(col, ref parts) in &row.entries {
                let mut acc = 0u64;
                for &(k, cf) in parts {
                    while pws.len() <= k {
                        let last = *pws.last().unwrap();
                        pws.push(mulm(last, x_r % p, p));
                        mults += 1;
                    }
                    let term = if k == 0 {
                        cf
                    } else {
                        mults += 1;
                        mulm(cf, pws[k], p)
                    };
                    acc = addm(acc, term, p);
                }
                if acc != 0 {
                    rvec.push((col, acc));
                }
            }
            out.push(rvec);
        }
        (out, mults)
    }

    /// Verify a candidate `(y_0..y_{n_t-1}, u_0..u_{n_f-1})` witness against every
    /// tower square rule, every specialized equation in `sys`, and `S_{m+1} == 0`
    /// over `V^m`, returning the canonical `(x_0, …, x_{m-1})` tuple if valid.
    fn verify_macaulay_witness(
        &self,
        curve: &PrimeCurve,
        prep: &Prepared,
        sys: &[RPoly],
        witness: &[u64],
        x_r: u64,
    ) -> Option<Vec<u64>> {
        let p = prep.ring.p;
        if witness.len() != prep.ring.n_vars() {
            return None;
        }
        for (j, rl) in prep.ring.rules.iter().enumerate() {
            let yv = witness[j] % p;
            let lhs = mulm(yv, yv, p);
            let yn = rl.next.map_or(0, |nx| witness[usize::from(nx)] % p);
            let rhs = addm(
                addm(mulm(rl.a % p, mulm(yv, yn, p), p), mulm(rl.b % p, yn, p), p),
                addm(mulm(rl.c % p, yv, p), rl.d % p, p),
                p,
            );
            if lhs != rhs {
                return None;
            }
        }
        if sys.iter().any(|g| prep.ring.eval(g, witness) != 0) {
            return None;
        }
        let m = self.m as usize;
        let t = self.t as usize;
        let mut dummy_mults = 0u64;
        let mut xs = Vec::with_capacity(m);
        for s in 0..m {
            let fixed_s: Vec<Option<u64>> = (0..t).map(|j| Some(witness[s * t + j] % p)).collect();
            let x_s = self.abscissa_of_summand(p, &fixed_s, &mut dummy_mults)?;
            if !prep.v_rank.contains_key(&x_s) {
                return None;
            }
            xs.push(x_s);
        }
        let (a, b) = self.s3_coefficients(curve);
        if !Self::semaev_zero_m(curve, a, b, &xs, x_r, &mut dummy_mults) {
            return None;
        }
        xs.sort_by_key(|x| prep.v_rank.get(x).unwrap_or(u32::MAX));
        Some(xs)
    }

    /// Learn one refutation trace per branch system (one system without
    /// guessing): plain F4 with recording on `x_R` values drawn from a fixed
    /// stream, until one refutes (at most 8 tries). Every try's
    /// multiply-adds are charged to the learning ledger, once per system
    /// shape; a branch with no refuting try gets no trace and runs plain.
    fn learn_traces(&mut self) {
        let n = self.branches.len().max(1);
        let p = self.prepared.as_ref().expect("prepared").ring.p;
        let (mut learn, mut runs, mut learned, mut kept, mut spec, mut selfok) =
            (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
        for br in 0..n {
            let branch = (!self.branches.is_empty()).then_some(br);
            let mut found = None;
            for attempt in 0..8u64 {
                // splitmix64 of a fixed counter: the learning x_R do not
                // depend on the targets.
                let mut z = (br as u64 * 16 + attempt + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
                let x_r = (z ^ (z >> 31)) % p;
                let before = self.native.get("pkm_system_fp_mults_uncharged").copied();
                let shared_before = self
                    .native
                    .get("pkm_shared_poly_fp_mults_uncharged")
                    .copied();
                // Shared system: learn on a made-up P_R (fiber-size random
                // roots from the same fixed stream).
                let d = self.fiber.as_ref().map_or(1, |f| f.size() as u64);
                let learn_roots: Vec<u64> = (0..d)
                    .map(|j| {
                        let mut z = ((br as u64 * 16 + attempt + 1) * 64 + j + 1)
                            .wrapping_mul(0x9E37_79B9_7F4A_7C15);
                        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
                        (z ^ (z >> 31)) % p
                    })
                    .collect();
                let roots = self.shared.then_some(&learn_roots[..]);
                let sys = self.specialise_branch(branch, x_r, roots);
                match shared_before {
                    Some(b) => {
                        self.native
                            .insert("pkm_shared_poly_fp_mults_uncharged".into(), b);
                    }
                    None => {
                        self.native.remove("pkm_shared_poly_fp_mults_uncharged");
                    }
                }
                let after = self.native.get("pkm_system_fp_mults_uncharged").copied();
                spec += after.unwrap_or(0) - before.unwrap_or(0);
                // Not a per-target cost: take it back off the target ledger.
                match before {
                    Some(b) => {
                        self.native
                            .insert("pkm_system_fp_mults_uncharged".into(), b);
                    }
                    None => {
                        self.native.remove("pkm_system_fp_mults_uncharged");
                    }
                }
                let ring = match branch {
                    Some(b) => self.branches[b].ring.clone(),
                    None => self.prepared.as_ref().expect("prepared").ring.clone(),
                };
                let mut opts = self.f4_options();
                opts.record_trace = true;
                let rep = f4_tower(&sys, &ring, &opts);
                learn += rep.muladds;
                runs += 1;
                if let (true, Some(tr)) = (rep.inconsistent, rep.learned) {
                    kept += tr.kept_rows() as u64;
                    // Diagnostic, not charged: the trace replayed on its own x_R.
                    let mut ropts = self.f4_options();
                    ropts.replay = Some(Arc::new(tr.clone()));
                    let again = f4_tower(&sys, &ring, &ropts);
                    selfok += u64::from(again.inconsistent);
                    if let Some(m) = again.replay_mismatch {
                        self.trace_setup.insert(
                            format!("pkm_trace_self_mismatch_step{}_got{}_want{}", m.0, m.1, m.2),
                            1,
                        );
                    }
                    found = Some(Arc::new(tr));
                    learned += 1;
                    break;
                }
            }
            self.traces.push(found);
        }
        for (k, v) in [
            ("pkm_trace_branches", n as u64),
            ("pkm_trace_branches_learned", learned),
            ("pkm_trace_learn_runs", runs),
            ("pkm_trace_learn_muladds", learn),
            ("pkm_trace_kept_rows", kept),
            ("pkm_trace_selfcheck_refuted", selfok),
            ("pkm_trace_learn_spec_fp_mults_uncharged", spec),
        ] {
            self.trace_setup.insert(k.into(), v);
        }
    }

    /// Isogeny-form guessing: apply the first `t − G` Vélu maps to every
    /// element of `V` and group `V` by the value reached at level `t − G`.
    /// Returns the sorted `(c', members)` pairs, `2^G` of them; each group is
    /// the zero set of a sub-tower of height `t − G` whose top value is `c'`.
    fn isogeny_groups(&self, p: u64) -> Vec<(u64, Vec<u64>)> {
        let Membership::Isogeny { v, steps, .. } = &self.membership else {
            return Vec::new();
        };
        let lev = self.t as usize - self.guess as usize;
        let mut groups: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for &x in v {
            let mut y = x % p;
            for &(xi, tau) in &steps[..lev] {
                let d = subm(y, xi % p, p);
                assert!(
                    d != 0,
                    "pkm-semaev: a zero of the tower hits a kernel point"
                );
                let inv = crate::cryptanalysis::residual_walk::pow_mod(d, p - 2, p);
                y = addm(y, mulm(tau % p, inv, p), p);
            }
            groups.entry(y).or_default().push(x);
        }
        groups.into_iter().collect()
    }

    /// The `(a, b)` of the Weierstrass curve whose `S₃` the system uses: the
    /// curve's own, or the quotient `E/⟨T₀⟩` for the `t0-bits` form.
    fn s3_coefficients(&self, curve: &PrimeCurve) -> (u64, u64) {
        match &self.membership {
            Membership::T0Bits { q: Some(q), .. } => (q.a2, q.b2),
            _ => (curve.a % curve.p, curve.b % curve.p),
        }
    }

    fn build_system_with_sym(
        &self,
        curve: &PrimeCurve,
        param_sym: Option<Arc<ParamSymmetricSemaev>>,
    ) -> Prepared {
        self.build_system_fixed(curve, None, param_sym)
    }

    fn tower_rule_roots(curve: &PrimeCurve, r: &SquareRule) -> Vec<u64> {
        let p = curve.p;
        let inv2 = p.div_ceil(2);
        let half_c = mulm(r.c % p, inv2, p);
        let disc = addm(mulm(half_c, half_c, p), r.d % p, p);
        if disc == 0 {
            vec![half_c]
        } else if let Some(s) = curve.sqrt(disc) {
            let s0 = s.min(p - s);
            let mut out = vec![addm(half_c, s0, p), subm(half_c, s0, p)];
            out.sort_unstable();
            out.dedup();
            out
        } else {
            Vec::new()
        }
    }

    #[inline]
    fn rule_abcd(r: &SquareRule) -> (u64, u64, u64, u64) {
        (r.a, r.b, r.c, r.d)
    }

    /// Exhaustive `grid()` beats algebraic descent when `|V|^m` is tiny
    /// (measured Dickson `m=3,t=3` crossover: `|V|=8` → 512 triples still
    /// cheaper than descent DFS even after prepare()-time root caching).
    const DESCENT_GRID_CROSSOVER: u64 = 512;

    /// Prefer legacy `grid()` extraction over basis-root descent.
    /// `grid()` only implements `m ≤ 3`, so larger `m` always stays on descent.
    fn prefer_grid_extraction(&self) -> bool {
        if self.m > 3 {
            return false;
        }
        let Some(prep) = self.prepared.as_ref() else {
            return false;
        };
        if self.implicit {
            return false;
        }
        let v = prep.v.len() as u64;
        v.saturating_pow(self.m) <= self.grid_crossover
    }

    /// `descent=1` and the domain is large enough that descent wins.
    fn use_descent_extraction(&self) -> bool {
        self.descent && !self.prefer_grid_extraction()
    }

    /// Precompute Tonelli–Shanks roots for every distinct square-rule shape
    /// in `ring` (and any extra rules passed in).
    fn build_rule_root_cache(
        curve: &PrimeCurve,
        ring: &TowerRing,
        extra: &[SquareRule],
    ) -> HashMap<(u64, u64, u64, u64), Vec<u64>> {
        let mut map = HashMap::new();
        for r in ring.rules.iter().chain(extra.iter()) {
            let k = Self::rule_abcd(r);
            map.entry(k)
                .or_insert_with(|| Self::tower_rule_roots(curve, r));
        }
        map
    }

    /// Look up cached roots; fall back to a one-shot Tonelli–Shanks if missing.
    fn lookup_rule_roots(
        cache: &HashMap<(u64, u64, u64, u64), Vec<u64>>,
        curve: &PrimeCurve,
        r: &SquareRule,
    ) -> Vec<u64> {
        cache
            .get(&Self::rule_abcd(r))
            .cloned()
            .unwrap_or_else(|| Self::tower_rule_roots(curve, r))
    }

    /// Build `2^g` leaf `Prepared` branches for `Kummer` / `Dickson` by dropping
    /// the top `g` tower variables of summand 0 (`t - 1` down to `t - g`).
    fn build_dropped_tower_branches(
        root: &Prepared,
        curve: &PrimeCurve,
        t: usize,
        g: usize,
    ) -> Result<Vec<Prepared>, String> {
        let mut states: Vec<(TowerRing, Vec<Vec<RPoly>>, Vec<(usize, u64)>)> =
            vec![(root.ring.clone(), root.eqs.clone(), Vec::new())];
        for depth in 0..g {
            let var = t - 1 - depth;
            let mut next_states = Vec::with_capacity(states.len() * 2);
            for (ring, eqs, fixed_so_far) in states {
                let roots = Self::lookup_rule_roots(&root.rule_roots, curve, &ring.rules[var]);
                if roots.len() != 2 {
                    return Err(format!(
                        "pkm-semaev: summand-0 tower level {var} has {} roots in F_{} instead of 2",
                        roots.len(),
                        curve.p
                    ));
                }
                for rt in roots {
                    let (mut child_ring, _, _, _) =
                        ring.specialize_drop_top_var(&[], var, rt, TowerWeights::UNIT);
                    let mut child_eqs = Vec::with_capacity(eqs.len());
                    for parts in &eqs {
                        let mut c_parts = Vec::with_capacity(parts.len());
                        for part in parts {
                            let (r2, mut spec_vec, _, _) = ring.specialize_drop_top_var(
                                std::slice::from_ref(part),
                                var,
                                rt,
                                TowerWeights::UNIT,
                            );
                            child_ring = r2;
                            let p_poly = spec_vec.pop().unwrap_or_else(|| RPoly {
                                monos: Vec::new(),
                                coefs: Vec::new(),
                            });
                            c_parts.push(p_poly);
                        }
                        child_eqs.push(c_parts);
                    }
                    let mut f2 = fixed_so_far.clone();
                    f2.push((var, rt));
                    next_states.push((child_ring, child_eqs, f2));
                }
            }
            states = next_states;
        }
        Ok(states
            .into_iter()
            .map(|(ring, eqs, fixed_s0_top)| Prepared {
                tower_eqs: ring.n_tower(),
                ring,
                eqs,
                degrees: root.degrees.clone(),
                v: root.v.clone(),
                v_rank: root.v_rank.clone(),
                fixed_s0_top,
                param_sym: root.param_sym.clone(),
                rule_roots: root.rule_roots.clone(),
            })
            .collect())
    }

    /// The system, with the top `guess` bits of the first summand fixed to
    /// `fixed` when it is given (bits/isogeny form; hybrid guessing).
    fn build_system_fixed(
        &self,
        curve: &PrimeCurve,
        fixed: Option<u64>,
        param_sym: Option<Arc<ParamSymmetricSemaev>>,
    ) -> Prepared {
        let p = curve.p;
        let (a, b) = self.s3_coefficients(curve);
        let (m, t) = (self.m as usize, self.t as usize);
        let n_membership = m * t;
        let n_selectors = if self.mode == PkmMode::Projective {
            m - 2
        } else {
            0
        };
        let n_t = n_membership + n_selectors;
        // Isogeny guessing: the group (sub-tower) summand 1 is restricted to.
        let iso_group: Option<(u64, Vec<u64>)> = match (&self.membership, fixed) {
            (Membership::Isogeny { .. }, Some(a)) => {
                Some(self.isogeny_groups(p)[a as usize].clone())
            }
            _ => None,
        };
        let n_free_base = match self.mode {
            PkmMode::Chain | PkmMode::Projective => m - 2,
            PkmMode::Full => 0,
            PkmMode::Sym => m,
        } + 2 * usize::from(self.pair_lift);
        // Shared system (`lifts=2`): the third abscissa is one more free
        // ring variable X (after the chain unknowns), not a parameter.
        let n_free = n_free_base + usize::from(self.shared);
        let n = n_t + n_free + 1; // last variable: x_R (unused when shared)
        let xr_var = n - 1;
        let x = |i: usize| match &self.membership {
            Membership::Kummer => Pol::var(n, i * t).scale(self.g, p),
            Membership::Dickson { lo, .. } => {
                Pol::var(n, i * t).add(&Pol::constant(n, lo % p, p), p)
            }
            Membership::Isogeny { .. } => Pol::var(n, i * t),
            Membership::Bits { .. }
            | Membership::Digits { .. }
            | Membership::EdwardsBits { .. }
            | Membership::T0Bits { .. }
            | Membership::SquareBits { .. } => {
                let lo = &match &self.membership {
                    Membership::Bits { lo }
                    | Membership::Digits { lo, .. }
                    | Membership::SquareBits { lo, .. } => *lo,
                    // w = lo + Σ 2^j b_j, entered at x = w + s of the quotient
                    Membership::T0Bits { lo, q } => {
                        (lo + q.expect("t0 quotient resolved in prepare").s) % p
                    }
                    _ => 0,
                };
                // The coefficient of b_j: 2^j, or the digit c_j.
                let coef = |j: usize| match &self.membership {
                    Membership::Digits { digits, .. } => digits[j] % p,
                    _ => (1u64 << j) % p,
                };
                let g = self.guess as usize;
                // Guessing fixes the top g coefficients (j = t − g … t − 1)
                // of summand 0 to the bits of `a`: bit k of `a` is b_(t−g+k).
                let (base, free_bits) = match fixed {
                    Some(a) if i == 0 => {
                        let off = (0..g)
                            .filter(|k| (a >> k) & 1 == 1)
                            .fold(0, |acc, k| addm(acc, coef(t - g + k), p));
                        (addm(lo % p, off, p), t - g)
                    }
                    _ => (lo % p, t),
                };
                let mut acc = Pol::constant(n, base, p);
                for j in 0..free_bits {
                    acc = acc.add(&Pol::var(n, i * t + j).scale(coef(j), p), p);
                }
                if let Membership::SquareBits { shift, .. } = &self.membership {
                    // x = w² + s, s = x_W(T₀)
                    let s = shift.expect("square-bits shift resolved in prepare") % p;
                    acc = acc.mul(&acc, p).add(&Pol::constant(n, s, p), p);
                }
                acc
            }
        };
        let xr = if self.shared {
            Pol::var(n, n_t + n_free_base)
        } else {
            Pol::var(n, xr_var)
        };
        let raw: Vec<Pol> = if let Membership::EdwardsBits { shift } = &self.membership {
            // x_i = N_i/D_i with N_i = (1 + s) + (1 − s)·y_i, D_i = 1 − y_i.
            let s = shift.expect("edwards shift resolved in prepare") % p;
            let (c1, c2) = (addm(1, s, p), subm(1, s, p));
            let one = Pol::constant(n, 1, p);
            let fr: Vec<(Pol, Pol)> = (0..m)
                .map(|i| {
                    let y = x(i);
                    (
                        Pol::constant(n, c1, p).add(&y.scale(c2, p), p),
                        one.sub(&y, p),
                    )
                })
                .collect();
            let tri =
                |u: &(Pol, Pol), v: &(Pol, Pol)| s3_in_u_frac((&u.0, &u.1), (&v.0, &v.1), a, b, p);
            let quad = |tr: [Pol; 3], x3: &Pol| {
                tr[0]
                    .mul(x3, p)
                    .mul(x3, p)
                    .add(&tr[1].mul(x3, p), p)
                    .add(&tr[2], p)
            };
            let plain = |v: Pol| (v, one.clone());
            let xr_f = plain(xr.clone());
            match (self.mode, m) {
                (PkmMode::Full, 2) => vec![quad(tri(&fr[0], &fr[1]), &xr)],
                (PkmMode::Full, 3) => vec![resultant_of_triples(
                    &tri(&fr[0], &fr[1]),
                    &tri(&fr[2], &xr_f),
                    p,
                )],
                (PkmMode::Full, _) => unreachable!("checked in read_params"),
                (PkmMode::Projective, _) => {
                    if self.balanced_tree {
                        projective_s3_balanced_m4(
                            &fr,
                            (&xr_f.0, &xr_f.1),
                            n_membership,
                            n_t,
                            a,
                            b,
                            p,
                        )
                    } else {
                        projective_s3_chain(&fr, (&xr_f.0, &xr_f.1), n_membership, n_t, a, b, p)
                    }
                }
                (PkmMode::Chain, _) if self.balanced_tree => {
                    let u = |k: usize| Pol::var(n, n_t + k);
                    vec![
                        quad(tri(&fr[0], &fr[1]), &u(0)),
                        quad(tri(&fr[2], &fr[3]), &u(1)),
                        quad(tri(&plain(u(0)), &plain(u(1))), &xr),
                    ]
                }
                (PkmMode::Chain, _) => {
                    let u = |k: usize| Pol::var(n, n_t + k);
                    let mut eqs = vec![quad(tri(&fr[0], &fr[1]), &u(0))];
                    for k in 1..m - 2 {
                        eqs.push(quad(tri(&plain(u(k - 1)), &fr[k + 1]), &u(k)));
                    }
                    eqs.push(quad(tri(&plain(u(m - 3)), &fr[m - 1]), &xr));
                    eqs
                }
                (PkmMode::Sym, _) => unreachable!("checked in read_params"),
            }
        } else {
            match (self.mode, m) {
                (PkmMode::Full, 2) => vec![s3(&x(0), &x(1), &xr, a, b, p)],
                (PkmMode::Full, 3) => vec![s4(&x(0), &x(1), &x(2), &xr, a, b, p)],
                (PkmMode::Full, _) => unreachable!("checked in read_params"),
                (PkmMode::Projective, _) if self.pair_lift => {
                    let one = Pol::constant(n, 1, p);
                    let leaves: Vec<_> = (0..m).map(&x).collect();
                    projective_s3_balanced_pairlift_m4(
                        &leaves,
                        (&xr, &one),
                        n_membership,
                        n_t,
                        self.pair_order,
                        a,
                        b,
                        p,
                    )
                }
                (PkmMode::Projective, _) => {
                    let one = Pol::constant(n, 1, p);
                    let leaves: Vec<_> = (0..m).map(|i| (x(i), one.clone())).collect();
                    if self.balanced_tree {
                        projective_s3_balanced_m4(&leaves, (&xr, &one), n_membership, n_t, a, b, p)
                    } else {
                        projective_s3_chain(&leaves, (&xr, &one), n_membership, n_t, a, b, p)
                    }
                }
                (PkmMode::Chain, _) if self.balanced_tree => {
                    let leaves: Vec<_> = (0..m).map(&x).collect();
                    affine_s3_balanced_m4(&leaves, &xr, n_t, a, b, p)
                }
                (PkmMode::Chain, _) => {
                    let u = |k: usize| Pol::var(n, n_t + k);
                    let mut eqs = vec![s3(&x(0), &x(1), &u(0), a, b, p)];
                    for k in 1..m - 2 {
                        eqs.push(s3(&u(k - 1), &x(k + 1), &u(k), a, b, p));
                    }
                    eqs.push(s3(&u(m - 3), &x(m - 1), &xr, a, b, p));
                    eqs
                }
                (PkmMode::Sym, _) => {
                    // Elementary symmetric definitions `e_k − σ_k(x_0, …, x_{m−1}) = 0`
                    // built ONCE per curve; `S̃_{m+1}(e_1..e_m; x_R)` is specialised in O(1)
                    // scalar operations per target via `ParamSymmetricSemaev::specialize`.
                    let mut sigma = vec![Pol::zero(n); m + 1];
                    sigma[0] = Pol::constant(n, 1, p);
                    for i in 0..m {
                        let xi = x(i);
                        for k in (1..=i + 1).rev() {
                            let prod = sigma[k - 1].mul(&xi, p);
                            sigma[k] = sigma[k].add(&prod, p);
                        }
                    }
                    (1..=m)
                        .map(|k| Pol::var(n, n_t + k - 1).sub(&sigma[k], p))
                        .collect()
                }
            }
        };
        let mut rules = Vec::with_capacity(n_t);
        for i in 0..m {
            for j in 0..t {
                let top = j + 1 == t;
                if let Membership::Dickson { c_top, .. } = &self.membership {
                    rules.push(if top {
                        SquareRule {
                            next: None,
                            a: 0,
                            b: 0,
                            c: 0,
                            d: addm(*c_top % p, 2 % p, p),
                        }
                    } else {
                        SquareRule {
                            next: Some((i * t + j + 1) as u8),
                            a: 0,
                            b: 1,
                            c: 0,
                            d: 2 % p,
                        }
                    });
                    continue;
                }
                if let Membership::Isogeny { steps, c, .. } = &self.membership {
                    let (xi, tau) = (steps[j].0 % p, steps[j].1 % p);
                    // Guessed summand: the sub-tower tops out at level t − G
                    // with that group's value; the levels above are unused.
                    let (top, c) = match &iso_group {
                        Some((cg, _)) if i == 0 => (j + 1 >= t - self.guess as usize, cg),
                        _ => (top, c),
                    };
                    rules.push(if top {
                        SquareRule {
                            next: None,
                            a: 0,
                            b: 0,
                            c: addm(*c % p, xi, p),
                            d: subm(0, addm(mulm(*c % p, xi, p), tau, p), p),
                        }
                    } else {
                        SquareRule {
                            next: Some((i * t + j + 1) as u8),
                            a: 1,
                            b: subm(0, xi, p),
                            c: xi,
                            d: subm(0, tau, p),
                        }
                    });
                    continue;
                }
                if let Membership::Bits { .. }
                | Membership::Digits { .. }
                | Membership::EdwardsBits { .. }
                | Membership::T0Bits { .. }
                | Membership::SquareBits { .. } = &self.membership
                {
                    rules.push(SquareRule {
                        next: None,
                        a: 0,
                        b: 0,
                        c: 1,
                        d: 0,
                    });
                    continue;
                }
                rules.push(if top {
                    SquareRule {
                        next: None,
                        a: 0,
                        b: 0,
                        c: 0,
                        d: 1,
                    }
                } else {
                    SquareRule {
                        next: Some((i * t + j + 1) as u8),
                        a: 0,
                        b: 1,
                        c: 0,
                        d: 0,
                    }
                });
            }
        }
        if self.mode == PkmMode::Projective {
            // Each z² = z selects the affine chart z=1 or the normalized
            // identity chart (x:z)=(1:0). Normalization is in `raw`.
            for _ in 0..n_selectors {
                rules.push(SquareRule {
                    next: None,
                    a: 0,
                    b: 0,
                    c: 1,
                    d: 0,
                });
            }
        }
        let ring = TowerRing { p, rules, n_free };
        ring.check();
        let degrees = raw
            .iter()
            .map(|f| {
                f.terms
                    .keys()
                    .map(|e| e[..n - 1].iter().sum::<u32>())
                    .max()
                    .unwrap_or(0)
            })
            .collect();
        let eqs = raw
            .iter()
            .map(|f| {
                let kmax = f.terms.keys().map(|e| e[xr_var]).max().unwrap_or(0) as usize;
                (0..=kmax)
                    .map(|k| {
                        let part: Vec<(Vec<u32>, u64)> = f
                            .terms
                            .iter()
                            .filter(|(e, _)| e[xr_var] as usize == k)
                            .map(|(e, c)| (e[..n - 1].to_vec(), *c))
                            .collect();
                        ring.from_raw(&part)
                    })
                    .collect()
            })
            .collect();
        let v = match &self.membership {
            Membership::Kummer if self.implicit => Vec::new(),
            Membership::Kummer => {
                let zeta = primitive_two_power_root(p, self.t).expect("checked in prepare");
                let mut v = Vec::with_capacity(1 << t);
                let mut z = self.g % p;
                for _ in 0..(1u64 << t) {
                    v.push(z);
                    z = mulm(z, zeta, p);
                }
                v
            }
            Membership::Isogeny { v, .. } => match &iso_group {
                Some((_, members)) => members.clone(),
                None => v.clone(),
            },
            Membership::Bits { lo } => (0..(1u64 << t)).map(|k| (lo + k) % p).collect(),
            Membership::Digits { lo, digits } => digit_sums(p, *lo, digits),
            Membership::SquareBits { lo, shift } => {
                square_abscissae(p, self.t, *lo, shift.expect("resolved in prepare"))
            }
            Membership::EdwardsBits { shift } => {
                edwards_abscissae(p, self.t, shift.expect("resolved in prepare") % p)
            }
            Membership::T0Bits { lo, q } => {
                let s = q.expect("t0 quotient resolved in prepare").s;
                (0..(1u64 << t)).map(|k| (lo + k + s) % p).collect()
            }
            Membership::Dickson { lo, c_top } => {
                dickson_abscissae(p, self.t, *lo, *c_top).expect("checked in prepare")
            }
        };
        let v_rank = match (&self.implicit_kummer, self.implicit) {
            (Some(k), true) => VIndex::Implicit(k.clone()),
            _ => {
                let mut v_rank = HashMap::with_capacity(v.len());
                for (idx, &vx) in v.iter().enumerate() {
                    v_rank.entry(vx).or_insert(idx as u32);
                }
                VIndex::Table(v_rank)
            }
        };
        let rule_roots = Self::build_rule_root_cache(curve, &ring, &[]);
        Prepared {
            ring,
            eqs,
            tower_eqs: n_t,
            degrees,
            v,
            v_rank,
            fixed_s0_top: Vec::new(),
            param_sym,
            rule_roots,
        }
    }

    /// The system at `x_R`: `Σ_k x_R^k E_k`, one multiplication per
    /// coefficient of every `k ≥ 1` part (and one per power of `x_R`).
    /// The system at `x_R` on guessing branch `b` (or the full system):
    /// `Σ_k x_R^k E_k`, one multiplication per coefficient of every `k ≥ 1`
    /// part (and one per power of `x_R`).
    fn specialise_branch(
        &mut self,
        branch: Option<usize>,
        x_r: u64,
        roots: Option<&[u64]>,
    ) -> Vec<RPoly> {
        let prep = match branch {
            Some(b) => &self.branches[b],
            None => self.prepared.as_ref().expect("prepared"),
        };
        let p = prep.ring.p;
        let fp = Fp::new(p);
        let mut mults = 0u64;
        let mut out = Vec::with_capacity(prep.eqs.len() + usize::from(prep.param_sym.is_some()));
        for parts in &prep.eqs {
            let mut terms = Vec::new();
            let mut pw = 1u64;
            for (k, part) in parts.iter().enumerate() {
                if k > 0 {
                    pw = mulm(pw, x_r, p);
                    mults += 1;
                }
                for (&mo, &c) in part.monos.iter().zip(&part.coefs) {
                    let v = if k == 0 {
                        u64::from(c)
                    } else {
                        mults += 1;
                        mulm(u64::from(c), pw, p)
                    };
                    terms.push((mo, v));
                }
            }
            out.push(RPoly::from_terms(fp, terms));
        }
        if let Some(sym) = &prep.param_sym {
            let (sym_terms, sym_mults) = sym.specialize(x_r);
            mults += sym_mults;
            let terms: Vec<_> = sym_terms
                .into_iter()
                .map(|(exp4, coef)| {
                    let mut free = [0u8; MAX_FREE];
                    free[..exp4.len()].copy_from_slice(&exp4);
                    (mono(0, free), coef)
                })
                .collect();
            out.push(RPoly::from_terms(fp, terms));
        }
        // Shared system: P_R(X) = Π (X − root) over the lift abscissae,
        // built numerically per target (one multiplication per coefficient
        // step; native, listed apart, unpriced like the specialisation).
        let mut shared_mults = 0u64;
        if let (true, Some(roots)) = (self.shared, roots) {
            let mut c = vec![1u64];
            for &r in roots {
                let mut nx = vec![0u64; c.len() + 1];
                for (k, &ck) in c.iter().enumerate() {
                    nx[k + 1] = addm(nx[k + 1], ck, p);
                    nx[k] = subm(nx[k], mulm(ck, r, p), p);
                    shared_mults += 1;
                }
                c = nx;
            }
            let mut free = [0u8; MAX_FREE];
            let terms: Vec<_> = c
                .iter()
                .enumerate()
                .map(|(k, &ck)| {
                    free[0] = k as u8;
                    (mono(0, free), ck)
                })
                .collect();
            out.push(RPoly::from_terms(fp, terms));
            self.bump("pkm_shared_poly_fp_mults_uncharged", shared_mults);
        }
        self.bump("pkm_system_fp_mults_uncharged", mults);
        let terms = out.iter().map(|q| q.len() as u64).sum::<u64>();
        self.bump("pkm_system_terms", terms);
        self.bump("pkm_system_specialisations", 1);
        out
    }

    /// Lift a solution of the symmetrised system back to base points.  Each
    /// `w_i` (given as `w_i + s`) has up to two base abscissae over it,
    /// `x(P)` and `x(P + T₀)`.  Only the parity of the number of `T₀` shifts
    /// changes the sum, so two choices of abscissae are tried: all first
    /// roots, then the last summand switched to its other root.  Each choice
    /// is signed and re-added by [`lift_abscissae`] on the counted ledger; a
    /// `w` with no base point over it fails the lift.
    fn t0_lift(
        &mut self,
        curve: &PrimeCurve,
        fb: &FactorBase<PrimePoint>,
        ops: &mut GroupOps,
        q: &T0Quotient,
        ws: &[u64],
        target: PrimePoint,
    ) -> Option<Vec<usize>> {
        let p = curve.p;
        let mut firsts = Vec::with_capacity(ws.len());
        let mut last_other = None;
        for (i, &xw) in ws.iter().enumerate() {
            let w = subm(xw, q.s, p);
            let Some(over) = self.t0_map.get(&w) else {
                self.bump("pkm_t0_lift_unrealised_w", 1);
                return None;
            };
            firsts.push(over[0]);
            if i + 1 == ws.len() {
                last_other = over.get(1).copied();
            }
        }
        self.bump("pkm_t0_lift_choices_tried", 1);
        if let Some(idx) = lift_abscissae(curve, fb, ops, &firsts, target) {
            return Some(idx);
        }
        let other = last_other?;
        let n = firsts.len();
        firsts[n - 1] = other;
        self.bump("pkm_t0_lift_choices_tried", 1);
        let got = lift_abscissae(curve, fb, ops, &firsts, target);
        if got.is_some() {
            self.bump("pkm_t0_lift_hits_with_t0_shift", 1);
        }
        got
    }

    /// Every unordered `(x_1, …, x_m) ∈ V^m` with `S_{m+1}(x, x_R) = 0`,
    /// `F_p` multiplications counted.  `first_only` stops at the first.
    fn grid(&self, curve: &PrimeCurve, x_r: u64, first_only: bool) -> (Vec<Vec<u64>>, u64) {
        if let (true, Some(k)) = (self.implicit, &self.implicit_kummer) {
            // `base=implicit` has no `V` list to enumerate: the fallback is
            // refused and counted; the attempt stays censored.
            k.grid_refusals.fetch_add(1, Ordering::Relaxed);
            return (Vec::new(), 0);
        }
        let p = curve.p;
        let (a, b) = self.s3_coefficients(curve);
        let v = &self.prepared.as_ref().expect("prepared").v;
        let mut mults = 0u64;
        let mut out = Vec::new();
        // S₃(A, B, U) coefficients, numeric.
        let s3c = |x1: u64, x2: u64, mults: &mut u64| -> (u64, u64, u64) {
            *mults += 6;
            let d = subm(x1, x2, p);
            let s = addm(x1, x2, p);
            let pr = mulm(x1, x2, p);
            let al = mulm(d, d, p);
            let be = mulm(p - 2, addm(mulm(s, addm(pr, a, p), p), mulm(2, b, p), p), p);
            let q = subm(pr, a, p);
            let ga = subm(mulm(q, q, p), mulm(mulm(4, b, p), s, p), p);
            (al, be, ga)
        };
        match self.m {
            2 => {
                for i in 0..v.len() {
                    let (al, be, ga) = s3c(v[i], x_r, &mut mults);
                    for &x2 in &v[i..] {
                        mults += 2;
                        let val = addm(
                            addm(mulm(mulm(al, x2, p), x2, p), mulm(be, x2, p), p),
                            ga,
                            p,
                        );
                        if val == 0 {
                            out.push(vec![v[i], x2]);
                            if first_only {
                                return (out, mults);
                            }
                        }
                    }
                }
            }
            3 => {
                // S₃(x_3, x_R, U) for every x_3 ∈ V, once per target.
                let right: Vec<(u64, u64, u64)> =
                    v.iter().map(|&x3| s3c(x3, x_r, &mut mults)).collect();
                for i in 0..v.len() {
                    for j in i..v.len() {
                        let (al, be, ga) = s3c(v[i], v[j], &mut mults);
                        for (k, &(al2, be2, ga2)) in right.iter().enumerate().skip(j) {
                            mults += 8;
                            let ag = subm(mulm(al, ga2, p), mulm(al2, ga, p), p);
                            let ab = subm(mulm(al, be2, p), mulm(al2, be, p), p);
                            let bg = subm(mulm(be, ga2, p), mulm(be2, ga, p), p);
                            if subm(mulm(ag, ag, p), mulm(ab, bg, p), p) == 0 {
                                out.push(vec![v[i], v[j], v[k]]);
                                if first_only {
                                    return (out, mults);
                                }
                            }
                        }
                    }
                }
            }
            m => {
                let m = m as usize;
                let mut idx = vec![0usize; m];
                loop {
                    let xs: Vec<u64> = idx.iter().map(|&i| v[i]).collect();
                    if Self::semaev_zero_m(curve, a, b, &xs, x_r, &mut mults) {
                        out.push(xs);
                        if first_only {
                            return (out, mults);
                        }
                    }
                    let mut k = m;
                    loop {
                        if k == 0 {
                            return (out, mults);
                        }
                        k -= 1;
                        idx[k] += 1;
                        if idx[k] < v.len() {
                            break;
                        }
                        idx[k] = 0;
                    }
                }
            }
        }
        (out, mults)
    }
}

/// Counted univariate polynomial arithmetic over `F_p` (`p < 2^31`) for
/// `engine=resgcd`. Coefficients low to high; every `F_p` multiplication is
/// added to `*mults`; an inversion retains the historical `UG_INV_MULTS`
/// estimate. The quadratic extraction path counts its actual powering work.
const UG_INV_MULTS: u64 = 32;
const UG_KARATSUBA_MIN: usize = 24;

fn ug_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn ug_school(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = addm(out[i + j], mulm(x, y, p), p);
        }
        *mults += b.len() as u64;
    }
    out
}

fn ug_karatsuba(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len().min(b.len()) < UG_KARATSUBA_MIN {
        return ug_school(a, b, p, mults);
    }
    let h = n / 2;
    let split = |x: &[u64]| -> (Vec<u64>, Vec<u64>) {
        if x.len() <= h {
            (x.to_vec(), Vec::new())
        } else {
            (x[..h].to_vec(), x[h..].to_vec())
        }
    };
    let (a0, a1) = split(a);
    let (b0, b1) = split(b);
    let add = |x: &[u64], y: &[u64]| -> Vec<u64> {
        let mut o = vec![0u64; x.len().max(y.len())];
        for (i, v) in o.iter_mut().enumerate() {
            *v = addm(*x.get(i).unwrap_or(&0), *y.get(i).unwrap_or(&0), p);
        }
        o
    };
    let z0 = ug_karatsuba(&a0, &b0, p, mults);
    let z2 = ug_karatsuba(&a1, &b1, p, mults);
    let z1 = ug_karatsuba(&add(&a0, &a1), &add(&b0, &b1), p, mults);
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &c) in z0.iter().enumerate() {
        out[i] = addm(out[i], c, p);
    }
    for (i, &c) in z2.iter().enumerate() {
        out[i + 2 * h] = addm(out[i + 2 * h], c, p);
    }
    // z1 − z0 − z2 over the longest of the three: any of them may have been
    // trimmed shorter by a cancellation mod p, and a z0/z2 coefficient past
    // z1's length must still be subtracted.
    for i in 0..z0.len().max(z1.len()).max(z2.len()) {
        let mid = subm(
            subm(*z1.get(i).unwrap_or(&0), *z0.get(i).unwrap_or(&0), p),
            *z2.get(i).unwrap_or(&0),
            p,
        );
        if mid != 0 {
            out[i + h] = addm(out[i + h], mid, p);
        }
    }
    ug_trim(&mut out);
    out
}

/// Product of all `leaves` by a balanced tree of Karatsuba products.
fn ug_product_tree(mut level: Vec<Vec<u64>>, p: u64, mults: &mut u64) -> Vec<u64> {
    if level.is_empty() {
        return vec![1];
    }
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len().div_ceil(2));
        let mut it = level.into_iter();
        while let Some(x) = it.next() {
            match it.next() {
                Some(y) => next.push(ug_mul(&x, &y, p, mults)),
                None => next.push(x),
            }
        }
        level = next;
    }
    level.pop().expect("non-empty")
}

/// `a` scaled to leading coefficient 1 (one inversion, `deg a` products).
fn ug_monic(a: &mut [u64], p: u64, mults: &mut u64) {
    let Some(&lead) = a.last() else { return };
    if lead == 1 {
        return;
    }
    let inv = crate::cryptanalysis::residual_walk::pow_mod(lead, p - 2, p);
    *mults += UG_INV_MULTS + (a.len() as u64 - 1);
    let n = a.len();
    for c in a[..n - 1].iter_mut() {
        *c = mulm(*c, inv, p);
    }
    a[n - 1] = 1;
}

/// `a mod b` for monic non-constant `b`: classical division.
fn ug_rem_monic(mut a: Vec<u64>, b: &[u64], p: u64, mults: &mut u64) -> Vec<u64> {
    let db = b.len() - 1;
    ug_trim(&mut a);
    while a.len() > db {
        let top = a.len() - 1;
        let q = a[top];
        if q != 0 {
            let shift = top - db;
            for j in 0..db {
                a[shift + j] = subm(a[shift + j], mulm(q, b[j], p), p);
            }
            *mults += db as u64;
        }
        a.pop();
        ug_trim(&mut a);
    }
    a
}

/// Monic `gcd(a, b)` for monic `a` with `deg a ≥ 1`, by Euclid.
fn ug_gcd_monic(a: Vec<u64>, b: Vec<u64>, p: u64, mults: &mut u64) -> Vec<u64> {
    let mut r0 = a;
    let mut r1 = ug_rem_monic(b, &r0, p, mults);
    while !r1.is_empty() {
        ug_monic(&mut r1, p, mults);
        if r1.len() == 1 {
            return vec![1];
        }
        let r2 = ug_rem_monic(r0, &r1, p, mults);
        r0 = r1;
        r1 = r2;
    }
    r0
}

// ---------------------------------------------------------------------------
// Subquadratic gcd for `engine=resgcd,gcd=half`: Newton-iteration division
// and the recursive half-GCD (Thull–Yap), over `ug_karatsuba`. Polynomials
// are trimmed `Vec<u64>` (low to high, empty = 0); every `F_p`
// multiplication is counted in `*mults`, an inversion as `UG_INV_MULTS`.
// ---------------------------------------------------------------------------

/// Below this many quotient coefficients division is classical.
const UG_FAST_DIV_MIN: usize = 64;
/// Newton division also needs a divisor at least this long: counted, against
/// monic remaindering at quotient/divisor shapes 2m/m and 4m/m (p = 65521),
/// it costs 1.07x / 1.15x at m = 1024 and 0.80x / 0.86x at m = 2048 on
/// Karatsuba, and 1.50x / 1.17x at m = 512 and 0.82x / 0.63x at m = 1024 on NTT.
const UG_FAST_DIV_MIN_DIVISOR_KARATSUBA: usize = 2048;
const UG_FAST_DIV_MIN_DIVISOR_NTT: usize = 1024;
/// Below this degree the half-GCD runs classical Euclid steps. Measured
/// with the counted multiplications (random monic pairs, p = 65521):
/// half / classical = 2.1, 1.7, 1.3, 1.02, 0.78 at degree 512, 1024, 2048,
/// 4096, 8192 with a threshold of 48, and 1.5, 1.3, 1.17, 0.95, 0.75 with
/// 512, so 512 it is. Over Karatsuba (M(n) ~ n^1.58) the crossover against
/// classical Euclid is near degree 4096.
const UG_HGCD_MIN: usize = 512;

type UgMat = [[Vec<u64>; 2]; 2];

fn ug_deg(a: &[u64]) -> isize {
    a.len() as isize - 1
}

fn ug_mul(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> Vec<u64> {
    if ug_ntt_enabled(a.len().min(b.len()))
        && ug_ntt_sums_cost(&[vec![(0, 1)]], &[a.len(), b.len()], p) < ug_kar_cost(a.len(), b.len())
    {
        return ug_mul_ntt(a, b, p, mults);
    }
    let mut r = ug_karatsuba(a, b, p, mults);
    ug_trim(&mut r);
    r
}

fn ug_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r: Vec<u64> = (0..a.len().max(b.len()))
        .map(|i| addm(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0), p))
        .collect();
    ug_trim(&mut r);
    r
}

fn ug_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r: Vec<u64> = (0..a.len().max(b.len()))
        .map(|i| subm(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0), p))
        .collect();
    ug_trim(&mut r);
    r
}

fn ug_neg(a: &[u64], p: u64) -> Vec<u64> {
    a.iter().map(|&c| subm(0, c, p)).collect()
}

/// `a` truncated mod `x^n`, trimmed.
fn ug_trunc(a: &[u64], n: usize) -> Vec<u64> {
    let mut r = a[..a.len().min(n)].to_vec();
    ug_trim(&mut r);
    r
}

/// `⌊a / x^k⌋`.
fn ug_shr(a: &[u64], k: usize) -> Vec<u64> {
    if a.len() <= k {
        Vec::new()
    } else {
        a[k..].to_vec()
    }
}

/// `g` with `f·g ≡ 1 (mod x^n)`, `f[0] ≠ 0`, by Newton iteration
/// `g ← g·(2 − f·g)`.
fn ug_inv_series(f: &[u64], n: usize, p: u64, mults: &mut u64) -> Vec<u64> {
    let f0 = *f.first().expect("f(0) != 0");
    debug_assert!(f0 != 0);
    *mults += UG_INV_MULTS;
    let mut g = vec![crate::cryptanalysis::residual_walk::pow_mod(f0, p - 2, p)];
    let mut len = 1usize;
    while len < n {
        let len2 = (2 * len).min(n);
        let fg = ug_trunc(&ug_mul(&ug_trunc(f, len2), &g, p, mults), len2);
        let mut h = ug_neg(&fg, p);
        if h.is_empty() {
            h.push(0);
        }
        h[0] = addm(h[0], 2, p);
        ug_trim(&mut h);
        g = ug_trunc(&ug_mul(&g, &h, p, mults), len2);
        len = len2;
    }
    g
}

/// `(q, r)` with `a = q·b + r`, `deg r < deg b`, classical (one inversion).
fn ug_divmod_classical(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> (Vec<u64>, Vec<u64>) {
    let db = b.len() - 1;
    let mut r = a.to_vec();
    ug_trim(&mut r);
    if r.len() <= db {
        return (Vec::new(), r);
    }
    let inv = crate::cryptanalysis::residual_walk::pow_mod(b[db], p - 2, p);
    *mults += UG_INV_MULTS;
    let mut q = vec![0u64; r.len() - db];
    while r.len() > db {
        let top = r.len() - 1;
        let c = mulm(r[top], inv, p);
        *mults += 1;
        let shift = top - db;
        q[shift] = c;
        if c != 0 {
            for j in 0..db {
                r[shift + j] = subm(r[shift + j], mulm(c, b[j], p), p);
            }
            *mults += db as u64;
        }
        r.pop();
        ug_trim(&mut r);
    }
    ug_trim(&mut q);
    (q, r)
}

/// `(q, r)` with `a = q·b + r`, `deg r < deg b`; Newton division of the
/// reversed polynomials when both quotient and divisor are long.
fn ug_divmod(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty(), "division by zero polynomial");
    if a.len() < b.len() {
        return (Vec::new(), a.to_vec());
    }
    let n = a.len() - b.len() + 1; // quotient length
    let min_divisor = if UG_USE_NTT.with(|c| c.get()) {
        UG_FAST_DIV_MIN_DIVISOR_NTT
    } else {
        UG_FAST_DIV_MIN_DIVISOR_KARATSUBA
    };
    if n < UG_FAST_DIV_MIN || b.len() < min_divisor {
        return ug_divmod_classical(a, b, p, mults);
    }
    let ra: Vec<u64> = a.iter().rev().copied().collect();
    let rb: Vec<u64> = b.iter().rev().copied().collect();
    let g = ug_inv_series(&ug_trunc(&rb, n), n, p, mults);
    let mut qr = ug_trunc(&ug_mul(&ug_trunc(&ra, n), &g, p, mults), n);
    qr.resize(n, 0);
    let mut q: Vec<u64> = qr.into_iter().rev().collect();
    ug_trim(&mut q);
    let r = ug_trunc(&ug_sub(a, &ug_mul(b, &q, p, mults), p), b.len() - 1);
    (q, r)
}

fn ug_mat_identity() -> UgMat {
    [[vec![1], Vec::new()], [Vec::new(), vec![1]]]
}

/// `[[0, 1], [1, −q]] · m`.
fn ug_mat_step(q: &[u64], m: &UgMat, p: u64, mults: &mut u64) -> UgMat {
    let r0 = [m[1][0].clone(), m[1][1].clone()];
    let r1 = [
        ug_sub(&m[0][0], &ug_mul(q, &m[1][0], p, mults), p),
        ug_sub(&m[0][1], &ug_mul(q, &m[1][1], p, mults), p),
    ];
    [r0, r1]
}

fn ug_mat_mul(a: &UgMat, b: &UgMat, p: u64, mults: &mut u64) -> UgMat {
    let la = a.iter().flatten().map(Vec::len).max().unwrap_or(0);
    let lb = b.iter().flatten().map(Vec::len).max().unwrap_or(0);
    let polys: [&[u64]; 8] = [
        &a[0][0], &a[0][1], &a[1][0], &a[1][1], &b[0][0], &b[0][1], &b[1][0], &b[1][1],
    ];
    let terms = [
        vec![(0, 4), (1, 6)],
        vec![(0, 5), (1, 7)],
        vec![(2, 4), (3, 6)],
        vec![(2, 5), (3, 7)],
    ];
    if ug_ntt_enabled(la.min(lb)) && {
        // Shared transforms against the best separate products.
        let lens: Vec<usize> = polys.iter().map(|x| x.len()).collect();
        let separate: u64 = terms
            .iter()
            .flatten()
            .map(|&(i, j)| ug_mul_cost(lens[i], lens[j], p))
            .sum();
        ug_ntt_sums_cost(&terms, &lens, p) < separate
    } {
        // One forward transform per entry, products summed before the inverse.
        let mut o = ug_ntt_sums(&terms, &polys, p, mults).into_iter();
        let mut nx = || o.next().expect("four outputs");
        return [[nx(), nx()], [nx(), nx()]];
    }
    let e = |i: usize, j: usize, mults: &mut u64| {
        ug_add(
            &ug_mul(&a[i][0], &b[0][j], p, mults),
            &ug_mul(&a[i][1], &b[1][j], p, mults),
            p,
        )
    };
    [
        [e(0, 0, mults), e(0, 1, mults)],
        [e(1, 0, mults), e(1, 1, mults)],
    ]
}

fn ug_mat_apply(m: &UgMat, a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> (Vec<u64>, Vec<u64>) {
    let lm = m.iter().flatten().map(Vec::len).max().unwrap_or(0);
    let polys: [&[u64]; 6] = [&m[0][0], &m[0][1], &m[1][0], &m[1][1], a, b];
    let terms = [vec![(0, 4), (1, 5)], vec![(2, 4), (3, 5)]];
    if ug_ntt_enabled(lm.min(a.len().max(b.len()))) && {
        let lens: Vec<usize> = polys.iter().map(|x| x.len()).collect();
        let separate: u64 = terms
            .iter()
            .flatten()
            .map(|&(i, j)| ug_mul_cost(lens[i], lens[j], p))
            .sum();
        ug_ntt_sums_cost(&terms, &lens, p) < separate
    } {
        let mut o = ug_ntt_sums(&terms, &polys, p, mults).into_iter();
        let c = o.next().expect("two outputs");
        return (c, o.next().expect("two outputs"));
    }
    (
        ug_add(
            &ug_mul(&m[0][0], a, p, mults),
            &ug_mul(&m[0][1], b, p, mults),
            p,
        ),
        ug_add(
            &ug_mul(&m[1][0], a, p, mults),
            &ug_mul(&m[1][1], b, p, mults),
            p,
        ),
    )
}

/// Half-GCD: for `deg a > deg b`, a matrix `M` (a product of Euclid
/// quotient steps) with `M·(a, b) = (c, d)`, `deg c ≥ ⌈deg a / 2⌉ > deg d`.
fn ug_hgcd(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> UgMat {
    let da = ug_deg(a);
    debug_assert!(da > ug_deg(b));
    let m = ((da + 1) / 2) as usize;
    if ug_deg(b) < m as isize {
        return ug_mat_identity();
    }
    if (da as usize) < UG_HGCD_MIN {
        // Classical Euclid steps until the remainder drops below degree m.
        let mut mat = ug_mat_identity();
        let (mut x, mut y) = (a.to_vec(), b.to_vec());
        while ug_deg(&y) >= m as isize {
            let (q, r) = ug_divmod_classical(&x, &y, p, mults);
            mat = ug_mat_step(&q, &mat, p, mults);
            x = y;
            y = r;
        }
        return mat;
    }
    let r = ug_hgcd(&ug_shr(a, m), &ug_shr(b, m), p, mults);
    let (d, e) = ug_mat_apply(&r, a, b, p, mults);
    if ug_deg(&e) < m as isize {
        return r;
    }
    let (q, f) = ug_divmod(&d, &e, p, mults);
    let qr = ug_mat_step(&q, &r, p, mults);
    if ug_deg(&f) < m as isize {
        return qr;
    }
    let k = 2 * m - ug_deg(&e) as usize;
    let s = ug_hgcd(&ug_shr(&e, k), &ug_shr(&f, k), p, mults);
    ug_mat_mul(&s, &qr, p, mults)
}

/// Monic `gcd(a, b)` for monic `a` with `deg a ≥ 1`, by half-GCD steps
/// (classical Euclid once the degree drops below `UG_HGCD_MIN`).
fn ug_gcd_half(a: Vec<u64>, b: Vec<u64>, p: u64, mults: &mut u64) -> Vec<u64> {
    let mut x = a;
    let mut y = ug_divmod(&b, &x, p, mults).1;
    loop {
        if y.is_empty() {
            ug_monic(&mut x, p, mults);
            return x;
        }
        if x.len() <= UG_HGCD_MIN {
            ug_monic(&mut x, p, mults);
            return ug_gcd_monic(x, y, p, mults);
        }
        let mat = ug_hgcd(&x, &y, p, mults);
        let (c, d) = ug_mat_apply(&mat, &x, &y, p, mults);
        if d.is_empty() {
            // The remainder sequence ended inside the half-GCD: c is the gcd.
            x = c;
            y = Vec::new();
            continue;
        }
        let r = ug_divmod(&c, &d, p, mults).1;
        x = d;
        y = r;
    }
}

// ---------------------------------------------------------------------------
// Multi-prime NTT multiplication for `mul=ntt`. A sum of `c` products of
// polynomials over F_p (p < 2^31) with transform length n has integer
// coefficients below c·n·(p − 1)²; the fewest NTT primes whose product
// exceeds that bound are used (two for a 16-bit p, three for a 31-bit p),
// the exact integers are recovered by Garner CRT and reduced mod p.
// `ug_ntt_sums` transforms each input once and accumulates the products of
// each output pointwise before one inverse transform, which is how the
// half-GCD's 2×2 matrix products are formed. Every modular multiplication
// (twiddles, butterflies, pointwise products, scaling, CRT) counts as one.
// ---------------------------------------------------------------------------

/// `(prime, primitive root)`: 119·2^23 + 1, 5·2^25 + 1, 7·2^26 + 1.
const UG_NTT_PRIMES: [(u64, u64); 3] = [(998_244_353, 3), (167_772_161, 3), (469_762_049, 3)];
/// With `mul=ntt`, a product or matrix step whose operands are at least this
/// long is costed both ways and takes the cheaper path: `ug_kar_cost`
/// against `ug_ntt_sums_cost`, which sees the padded transform length (a
/// product of two length-(2^k + 1) factors pads to nearly 2× and loses to
/// Karatsuba where a power-of-two-friendly one wins), the prime count and
/// the transform reuse of the half-GCD's matrix steps. Replaces the fixed
/// thresholds 512 (products) and 256 (matrix steps).
const UG_NTT_CONSIDER_MIN: usize = 64;

thread_local! {
    static UG_KAR_COST_MEMO: std::cell::RefCell<HashMap<(usize, usize), u64>> =
        std::cell::RefCell::new(HashMap::new());
}

/// Multiplications `ug_karatsuba` counts on factors of lengths `la`, `lb`
/// when the first factor has no zero coefficient (the schoolbook base skips
/// zero coefficients, so the real count can only be lower).
fn ug_kar_cost(la: usize, lb: usize) -> u64 {
    if la == 0 || lb == 0 {
        return 0;
    }
    if la.min(lb) < UG_KARATSUBA_MIN {
        return (la * lb) as u64;
    }
    if let Some(c) = UG_KAR_COST_MEMO.with(|m| m.borrow().get(&(la, lb)).copied()) {
        return c;
    }
    let h = la.max(lb) / 2;
    let split = |l: usize| if l <= h { (l, 0) } else { (h, l - h) };
    let (a0, a1) = split(la);
    let (b0, b1) = split(lb);
    let c = ug_kar_cost(a0, b0) + ug_kar_cost(a1, b1) + ug_kar_cost(a0.max(a1), b0.max(b1));
    UG_KAR_COST_MEMO.with(|m| m.borrow_mut().insert((la, lb), c));
    c
}

/// Estimated cost of `ug_mul` on lengths `la × lb` under the current mode.
fn ug_mul_cost(la: usize, lb: usize, p: u64) -> u64 {
    let kar = ug_kar_cost(la, lb);
    if la.min(lb) >= UG_NTT_CONSIDER_MIN && UG_USE_NTT.with(|c| c.get()) {
        kar.min(ug_ntt_sums_cost(&[vec![(0, 1)]], &[la, lb], p))
    } else {
        kar
    }
}

thread_local! {
    /// `mul=ntt` for the resgcd engine: products and the half-GCD's matrix
    /// steps use the NTT where the cost model prices it lower.
    /// Set and restored around one
    /// solver call.
    static UG_USE_NTT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn ug_ntt_enabled(len: usize) -> bool {
    len >= UG_NTT_CONSIDER_MIN && UG_USE_NTT.with(|c| c.get())
}

fn ug_ntt_pow(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

/// Twiddle table for length-`n` transforms modulo `m`: stage `s` (half-size
/// `h = 2^s`) occupies `[h, 2h)` with `w_{2h}^k`, `k < h`. `n − 1` products.
fn ug_ntt_twiddles(n: usize, m: u64, g: u64, invert: bool, mults: &mut u64) -> Vec<u64> {
    let mut tw = vec![0u64; n.max(2)];
    let mut h = 1usize;
    while h < n {
        let mut w = ug_ntt_pow(g, (m - 1) / (2 * h) as u64, m);
        if invert {
            w = ug_ntt_pow(w, m - 2, m);
        }
        let mut x = 1u64;
        for k in 0..h {
            tw[h + k] = x;
            x = x * w % m;
        }
        *mults += h as u64 + 2 * UG_INV_MULTS;
        h <<= 1;
    }
    tw
}

/// In-place iterative radix-2 transform with a precomputed twiddle table;
/// `(n/2)·log2 n` multiplications (the inverse's 1/n scaling is applied by
/// the caller, folded into the CRT input).
fn ug_ntt(a: &mut [u64], tw: &[u64], m: u64, mults: &mut u64) {
    let n = a.len();
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            a.swap(i, j);
        }
    }
    let mut h = 1usize;
    while h < n {
        for start in (0..n).step_by(2 * h) {
            for k in 0..h {
                let u = a[start + k];
                let v = a[start + k + h] * tw[h + k] % m;
                a[start + k] = if u + v >= m { u + v - m } else { u + v };
                a[start + k + h] = if u >= v { u - v } else { u + m - v };
            }
        }
        *mults += (n / 2) as u64;
        h <<= 1;
    }
}

/// For each output `o`, `Σ_{(i, j) ∈ terms[o]} polys[i] · polys[j]` over F_p.
/// Transform length `n`, prime count `k`, per-output lengths and the used
/// inputs of `ug_ntt_sums` on inputs of lengths `lens`; `None` when every
/// output is zero. Shared with `ug_ntt_sums_cost`, so the cost model and the
/// computation cannot drift apart.
fn ug_ntt_plan(
    terms: &[Vec<(usize, usize)>],
    lens: &[usize],
    p: u64,
) -> Option<(usize, usize, Vec<usize>, Vec<bool>)> {
    let out_len: Vec<usize> = terms
        .iter()
        .map(|t| {
            t.iter()
                .filter(|&&(i, j)| lens[i] > 0 && lens[j] > 0)
                .map(|&(i, j)| lens[i] + lens[j] - 1)
                .max()
                .unwrap_or(0)
        })
        .collect();
    let max_len = out_len.iter().copied().max().unwrap_or(0);
    if max_len == 0 {
        return None;
    }
    let n = max_len.next_power_of_two();
    let c = terms.iter().map(|t| t.len()).max().unwrap_or(1) as f64;
    let bound = c * n as f64 * ((p - 1) as f64).powi(2);
    let mut k = 1usize;
    let mut prod = UG_NTT_PRIMES[0].0 as f64;
    while prod <= bound * 1.000_001 {
        assert!(k < UG_NTT_PRIMES.len(), "NTT CRT range exceeded");
        prod *= UG_NTT_PRIMES[k].0 as f64;
        k += 1;
    }
    let used: Vec<bool> = (0..lens.len())
        .map(|i| {
            lens[i] > 0
                && terms
                    .iter()
                    .any(|t| t.iter().any(|&(a, b)| a == i || b == i))
        })
        .collect();
    Some((n, k, out_len, used))
}

/// The multiplications `ug_ntt_sums` counts on inputs of lengths `lens`,
/// computed from the plan alone (an exact replica of its accounting).
fn ug_ntt_sums_cost(terms: &[Vec<(usize, usize)>], lens: &[usize], p: u64) -> u64 {
    let Some((n, k, out_len, used)) = ug_ntt_plan(terms, lens, p) else {
        return 0;
    };
    let logn = n.trailing_zeros() as u64;
    let n64 = n as u64;
    let twiddles = 2 * ((n64 - 1) + 2 * UG_INV_MULTS * logn);
    let forward = used.iter().filter(|&&u| u).count() as u64 * (n64 / 2) * logn;
    let mut per_output = 0u64;
    for t in terms {
        let pairs = t.iter().filter(|&&(i, j)| used[i] && used[j]).count() as u64;
        per_output += pairs * n64;
        if pairs > 0 {
            per_output += (n64 / 2) * logn + n64;
        }
    }
    let per_prime = twiddles + UG_INV_MULTS + forward + per_output;
    let crt = 2 * UG_INV_MULTS + 2 + [0u64, 0, 2, 5][k] * out_len.iter().sum::<usize>() as u64;
    k as u64 * per_prime + crt
}

fn ug_ntt_sums(
    terms: &[Vec<(usize, usize)>],
    polys: &[&[u64]],
    p: u64,
    mults: &mut u64,
) -> Vec<Vec<u64>> {
    let lens: Vec<usize> = polys.iter().map(|x| x.len()).collect();
    let Some((n, k, out_len, used)) = ug_ntt_plan(terms, &lens, p) else {
        return vec![Vec::new(); terms.len()];
    };
    let mut res: Vec<Vec<Vec<u64>>> = Vec::with_capacity(k);
    for &(m, g) in &UG_NTT_PRIMES[..k] {
        let tw = ug_ntt_twiddles(n, m, g, false, mults);
        let itw = ug_ntt_twiddles(n, m, g, true, mults);
        let inv_n = ug_ntt_pow(n as u64, m - 2, m);
        *mults += UG_INV_MULTS;
        let fwd: Vec<Option<Vec<u64>>> = (0..polys.len())
            .map(|i| {
                used[i].then(|| {
                    let mut f: Vec<u64> = polys[i].iter().map(|&x| x % m).collect();
                    f.resize(n, 0);
                    ug_ntt(&mut f, &tw, m, mults);
                    f
                })
            })
            .collect();
        let mut outs = Vec::with_capacity(terms.len());
        for t in terms {
            let mut acc = vec![0u64; n];
            let mut any = false;
            for &(i, j) in t {
                if let (Some(fi), Some(fj)) = (&fwd[i], &fwd[j]) {
                    for (s, (x, y)) in acc.iter_mut().zip(fi.iter().zip(fj)) {
                        *s = (*s + x * y) % m;
                    }
                    *mults += n as u64;
                    any = true;
                }
            }
            if any {
                ug_ntt(&mut acc, &itw, m, mults);
                for x in acc.iter_mut() {
                    *x = *x * inv_n % m;
                }
                *mults += n as u64;
            }
            outs.push(acc);
        }
        res.push(outs);
    }
    // Garner: x = x1 + x2·m1 (+ x3·m1·m2), reduced mod p.
    let (m1, m2, m3) = (UG_NTT_PRIMES[0].0, UG_NTT_PRIMES[1].0, UG_NTT_PRIMES[2].0);
    let inv_m1_m2 = ug_ntt_pow(m1 % m2, m2 - 2, m2);
    let inv_m1m2_m3 = ug_ntt_pow((m1 % m3) * (m2 % m3) % m3, m3 - 2, m3);
    let (m1_p, m1m2_p) = (m1 % p, mulm(m1 % p, m2 % p, p));
    *mults += 2 * UG_INV_MULTS + 2;
    let mut out = Vec::with_capacity(terms.len());
    for (o, &len) in out_len.iter().enumerate() {
        let mut v = Vec::with_capacity(len);
        for i in 0..len {
            let x1 = res[0][o][i];
            let val = match k {
                1 => x1 % p,
                2 => {
                    let x2 = ((res[1][o][i] + m2 - x1 % m2) % m2) * inv_m1_m2 % m2;
                    (x1 % p + mulm(x2 % p, m1_p, p)) % p
                }
                _ => {
                    let x2 = ((res[1][o][i] + m2 - x1 % m2) % m2) * inv_m1_m2 % m2;
                    let t = (res[2][o][i] + m3 - x1 % m3) % m3;
                    let t = (t + m3 - x2 % m3 * (m1 % m3) % m3) % m3;
                    let x3 = t * inv_m1m2_m3 % m3;
                    (x1 % p + mulm(x2 % p, m1_p, p) + mulm(x3 % p, m1m2_p, p)) % p
                }
            };
            v.push(val);
        }
        *mults += [0u64, 0, 2, 5][k] * len as u64;
        ug_trim(&mut v);
        out.push(v);
    }
    out
}

fn ug_mul_ntt(a: &[u64], b: &[u64], p: u64, mults: &mut u64) -> Vec<u64> {
    ug_ntt_sums(&[vec![(0, 1)]], &[a, b], p, mults)
        .pop()
        .expect("one output")
}

impl PkmSemaevOracle {
    /// `engine=resgcd` (`m = 2`): every unordered `(x_1, x_2) ∈ V²` with
    /// `S₃(x_1, x_2, x_R) = 0`, in `grid()` order, and the `F_p`
    /// multiplications spent on this target.
    ///
    /// `R(X) = Res_Y(F_V(Y), S₃(Y, x_R, X)) = ∏_{v ∈ V} S₃(v, x_R, X)`
    /// (`F_V` monic), so the `x_2 ∈ V` that pair with some `x_1 ∈ V` are
    /// exactly the roots of `G = gcd(R, F_V)`; by the symmetry of `S₃`
    /// every solution has both coordinates among them. `deg G = 0` is a
    /// refutation; otherwise the roots are read off `V` (`|V| · deg G`
    /// products) and the pairs among them tested.
    fn resgcd(&mut self, curve: &PrimeCurve, x_r: u64) -> (Vec<Vec<u64>>, u64) {
        if self.m == 3 {
            return self.resgcd_m3(curve, x_r);
        }
        let p = curve.p;
        let (a, b) = self.s3_coefficients(curve);
        let v = self.prepared.as_ref().expect("prepared").v.clone();
        if self.resgcd_fv.is_none() {
            let mut setup = 0u64;
            let leaves: Vec<Vec<u64>> = v.iter().map(|&x| vec![subm(0, x, p), 1]).collect();
            let fv = ug_product_tree(leaves, p, &mut setup);
            self.bump("pkm_resgcd_setup_fp_mults", setup);
            self.resgcd_fv = Some(fv);
        }
        let fv = self.resgcd_fv.clone().expect("built");
        let mut mults = 0u64;
        let s3c = |x1: u64, x2: u64, mults: &mut u64| -> (u64, u64, u64) {
            *mults += 6;
            let d = subm(x1, x2, p);
            let s = addm(x1, x2, p);
            let pr = mulm(x1, x2, p);
            let al = mulm(d, d, p);
            let be = mulm(p - 2, addm(mulm(s, addm(pr, a, p), p), mulm(2, b, p), p), p);
            let q = subm(pr, a, p);
            let ga = subm(mulm(q, q, p), mulm(mulm(4, b, p), s, p), p);
            (al, be, ga)
        };
        let leaves: Vec<Vec<u64>> = v
            .iter()
            .map(|&x| {
                let (al, be, ga) = s3c(x, x_r, &mut mults);
                let mut l = vec![ga, be, al];
                ug_trim(&mut l);
                l
            })
            .collect();
        let tree0 = mults;
        let r = ug_product_tree(leaves, p, &mut mults);
        let tree = mults - tree0;
        let g = if self.resgcd_half {
            ug_gcd_half(fv, r, p, &mut mults)
        } else {
            ug_gcd_monic(fv, r, p, &mut mults)
        };
        let gcd_mults = mults - tree0 - tree;
        self.bump("pkm_resgcd_tree_fp_mults", tree);
        self.bump("pkm_resgcd_gcd_fp_mults", gcd_mults);
        let mut out = Vec::new();
        if g.len() <= 1 {
            return (out, mults);
        }
        self.bump("pkm_resgcd_nontrivial_gcd", 1);
        let horner = |x: u64, mults: &mut u64| -> u64 {
            *mults += g.len() as u64 - 1;
            g.iter()
                .rev()
                .fold(0u64, |acc, &c| addm(mulm(acc, x, p), c, p))
        };
        let idx: Vec<usize> = (0..v.len())
            .filter(|&i| horner(v[i], &mut mults) == 0)
            .collect();
        for (k, &i) in idx.iter().enumerate() {
            let (al, be, ga) = s3c(v[i], x_r, &mut mults);
            for &j in &idx[k..] {
                mults += 2;
                let x2 = v[j];
                let val = addm(
                    addm(mulm(mulm(al, x2, p), x2, p), mulm(be, x2, p), p),
                    ga,
                    p,
                );
                if val == 0 {
                    out.push(vec![v[i], x2]);
                }
            }
        }
        (out, mults)
    }

    /// `F_V = ∏_{v ∈ V}(X − v)`, built once and charged as setup.
    fn resgcd_fv(&mut self, p: u64) -> Vec<u64> {
        if self.resgcd_fv.is_none() {
            let v = self.prepared.as_ref().expect("prepared").v.clone();
            let mut setup = 0u64;
            let leaves: Vec<Vec<u64>> = v.iter().map(|&x| vec![subm(0, x, p), 1]).collect();
            let fv = ug_product_tree(leaves, p, &mut setup);
            self.bump("pkm_resgcd_setup_fp_mults", setup);
            self.resgcd_fv = Some(fv);
        }
        self.resgcd_fv.clone().expect("built")
    }

    /// `engine=resgcd` at `m = 3`: every unordered `(x_1, x_2, x_3) ∈ V³`
    /// with `S₄(x_1, x_2, x_3, x_R) = 0`, as `grid()` returns them (sorted
    /// by index, `x_3` the largest), and the multiplications spent.
    ///
    /// For each `w ∈ V` (the largest-index summand), `S₄(Y, X, w, x_R) =
    /// Res_U(S₃(Y, X, U), S₃(w, x_R, U))` has degree ≤ 4 in `X` for fixed
    /// `Y`, so `R_w(X) = ∏_{v ∈ V} S₄(v, X, w, x_R)` (degree ≤ 4|V|) is
    /// built by the product tree and `gcd(R_w, F_V)` gives every `x ∈ V`
    /// that pairs with some `y ∈ V` against `w`. By the symmetry of `S₄`
    /// both members of a pair are among its roots, which are read off `V`
    /// and tested pairwise. `|V|` such eliminations per target.
    fn resgcd_m3(&mut self, curve: &PrimeCurve, x_r: u64) -> (Vec<Vec<u64>>, u64) {
        let p = curve.p;
        let (a, b) = self.s3_coefficients(curve);
        let fv = self.resgcd_fv(p);
        let v = self.prepared.as_ref().expect("prepared").v.clone();
        let mut mults = 0u64;
        let (mut tree, mut gcdm, mut nontrivial) = (0u64, 0u64, 0u64);
        // Numeric S₃(x1, x2, U) coefficients (α, β, γ) of U², U, 1.
        let s3c = |x1: u64, x2: u64, mults: &mut u64| -> (u64, u64, u64) {
            *mults += 6;
            let d = subm(x1, x2, p);
            let s = addm(x1, x2, p);
            let pr = mulm(x1, x2, p);
            let al = mulm(d, d, p);
            let be = mulm(p - 2, addm(mulm(s, addm(pr, a, p), p), mulm(2, b, p), p), p);
            let q = subm(pr, a, p);
            let ga = subm(mulm(q, q, p), mulm(mulm(4, b, p), s, p), p);
            (al, be, ga)
        };
        // S₃(v, X, U) as polynomials in X (degree ≤ 2) for each U-power,
        // target-independent given v: α(X) = (v − X)², β(X) = −2((v + X)(vX + a) + 2b),
        // γ(X) = (vX − a)² − 4b(v + X).
        let two_b = mulm(2, b, p);
        let four_b = mulm(4, b, p);
        let sym: Vec<[Vec<u64>; 3]> = v
            .iter()
            .map(|&y| {
                let al = vec![mulm(y, y, p), subm(0, mulm(2, y, p), p), 1];
                // (v + X)(vX + a) = a v + (v² + a) X + v X²
                let inner = [addm(mulm(a, y, p), two_b, p), addm(mulm(y, y, p), a, p), y];
                let be: Vec<u64> = inner.iter().map(|&c| mulm(p - 2, c, p)).collect();
                // (vX − a)² − 4b(v + X) = a² − 4bv + (−2av − 4b) X + v² X²
                let ga = vec![
                    subm(mulm(a, a, p), mulm(four_b, y, p), p),
                    subm(0, addm(mulm(mulm(2, a, p), y, p), four_b, p), p),
                    mulm(y, y, p),
                ];
                [al, be, ga]
            })
            .collect();
        mults += 12 * v.len() as u64; // target-independent; charged per call for simplicity
        let lin = |x: &[u64], c: u64, y: &[u64], d: u64, mults: &mut u64| -> Vec<u64> {
            // c·x − d·y, coefficientwise
            *mults += (x.len() + y.len()) as u64;
            (0..x.len().max(y.len()))
                .map(|i| {
                    subm(
                        mulm(c, *x.get(i).unwrap_or(&0), p),
                        mulm(d, *y.get(i).unwrap_or(&0), p),
                        p,
                    )
                })
                .collect()
        };
        let mut found: Vec<(usize, usize, usize)> = Vec::new();
        for k in 0..v.len() {
            let (al2, be2, ga2) = s3c(v[k], x_r, &mut mults);
            // Res_U(αU²+βU+γ, α₂U²+β₂U+γ₂) = (αγ₂−α₂γ)² − (αβ₂−α₂β)(βγ₂−β₂γ)
            let t0 = mults;
            let leaves: Vec<Vec<u64>> = sym
                .iter()
                .map(|[al, be, ga]| {
                    let ag = lin(al, ga2, ga, al2, &mut mults);
                    let ab = lin(al, be2, be, al2, &mut mults);
                    let bg = lin(be, ga2, ga, be2, &mut mults);
                    let sq = ug_school(&ag, &ag, p, &mut mults);
                    let pr = ug_school(&ab, &bg, p, &mut mults);
                    let mut l: Vec<u64> = (0..sq.len().max(pr.len()))
                        .map(|i| subm(*sq.get(i).unwrap_or(&0), *pr.get(i).unwrap_or(&0), p))
                        .collect();
                    ug_trim(&mut l);
                    l
                })
                .collect();
            let r = if leaves.iter().any(|l| l.is_empty()) {
                Vec::new() // a leaf vanishes identically: R ≡ 0, every v is a root
            } else {
                ug_product_tree(leaves, p, &mut mults)
            };
            let t1 = mults;
            tree += t1 - t0;
            let g = if self.resgcd_half {
                ug_gcd_half(fv.clone(), r, p, &mut mults)
            } else {
                ug_gcd_monic(fv.clone(), r, p, &mut mults)
            };
            gcdm += mults - t1;
            if g.len() <= 1 {
                continue;
            }
            nontrivial += 1;
            let idx: Vec<usize> = (0..=k)
                .filter(|&i| {
                    mults += g.len() as u64 - 1;
                    g.iter()
                        .rev()
                        .fold(0u64, |acc, &c| addm(mulm(acc, v[i], p), c, p))
                        == 0
                })
                .collect();
            for (s, &i) in idx.iter().enumerate() {
                for &j in &idx[s..] {
                    let (al, be, ga) = s3c(v[i], v[j], &mut mults);
                    mults += 8;
                    let ag = subm(mulm(al, ga2, p), mulm(al2, ga, p), p);
                    let ab = subm(mulm(al, be2, p), mulm(al2, be, p), p);
                    let bg = subm(mulm(be, ga2, p), mulm(be2, ga, p), p);
                    if subm(mulm(ag, ag, p), mulm(ab, bg, p), p) == 0 {
                        found.push((i, j, k));
                    }
                }
            }
        }
        self.bump("pkm_resgcd_tree_fp_mults", tree);
        self.bump("pkm_resgcd_gcd_fp_mults", gcdm);
        self.bump("pkm_resgcd_nontrivial_gcd", nontrivial);
        // grid() order: i, then j, then k ascending.
        found.sort_unstable();
        let out = found
            .into_iter()
            .map(|(i, j, k)| vec![v[i], v[j], v[k]])
            .collect();
        (out, mults)
    }

    /// Exact `m = 2` scan shared by `engine=scan` and the F4 negative-target
    /// prescreen. For each `x_1 ∈ V`, solve the quadratic
    /// `S₃(x_1, X, x_R)` and retain roots `X ∈ V` in `grid()` order.
    fn scan_solutions(&self, curve: &PrimeCurve, x_r: u64) -> (Vec<Vec<u64>>, u64, u64) {
        let (a, b) = self.s3_coefficients(curve);
        let prep = self.prepared.as_ref().expect("prepared");
        let v = &prep.v;
        let rank = &prep.v_rank;
        let mut mults = 0u64;
        let mut lookups = 0u64;
        let mut out = Vec::new();
        for i in 0..v.len() {
            let roots = Self::solve_s3_for_middle(curve, a, b, v[i], x_r, &mut mults);
            let mut js: Vec<usize> = Vec::new();
            for x in roots {
                lookups += 1;
                if let Some(j) = rank.get(&x) {
                    let j = j as usize;
                    if j >= i && !js.contains(&j) {
                        js.push(j);
                    }
                }
            }
            js.sort_unstable();
            for j in js {
                out.push(vec![v[i], v[j]]);
            }
        }
        (out, mults, lookups)
    }

    /// `engine=scan` (`m = 2`), with membership lookups counted apart from
    /// field multiplications.
    fn scan(&mut self, curve: &PrimeCurve, x_r: u64) -> (Vec<Vec<u64>>, u64) {
        let (out, mults, lookups) = self.scan_solutions(curve, x_r);
        self.bump("pkm_scan_lookups", lookups);
        (out, mults)
    }
}

impl PkmSemaevOracle {
    /// Solve `S_3(x1, X, x3) ≡ 0 (mod p)` for `X ∈ F_p`. On any smooth Weierstrass
    /// curve `E`, `X ↦ S_3(x1, X, x3)` is never identically zero (`deg_X ∈ {0, 1, 2}`),
    /// returning at most 2 roots in `F_p`.
    fn solve_s3_for_middle(
        curve: &PrimeCurve,
        a: u64,
        b: u64,
        x1: u64,
        x3: u64,
        mults: &mut u64,
    ) -> Vec<u64> {
        let p = curve.p;
        // Five coefficient products. Multiplication by two or four is
        // implemented by addition, rather than counted as a product.
        *mults += 5;
        let d = subm(x1 % p, x3 % p, p);
        let s = addm(x1 % p, x3 % p, p);
        let pr = mulm(x1 % p, x3 % p, p);
        let al = mulm(d, d, p);
        let twice_b = addm(b, b, p);
        let half_be = addm(mulm(s, addm(pr, a, p), p), twice_b, p);
        let be = subm(0, addm(half_be, half_be, p), p);
        let q = subm(pr, a, p);
        let ga = subm(mulm(q, q, p), mulm(addm(twice_b, twice_b, p), s, p), p);
        // residual_walk::pow_mod performs one square per exponent bit
        // and one product per set bit. Charge the actual prime's cost.
        let inverse_muls =
            u64::from(64 - (p - 2).leading_zeros()) + u64::from((p - 2).count_ones());
        if al == 0 {
            if be == 0 {
                return Vec::new();
            }
            *mults += inverse_muls + 1;
            let inv = crate::cryptanalysis::residual_walk::pow_mod(be, p - 2, p);
            return vec![subm(0, mulm(ga, inv, p), p)];
        }
        // Reject nonsquares before the inversion. sqrt_counted charges
        // failed square-root attempts too, unlike the former fixed estimate.
        *mults += 2;
        let al_ga = mulm(al, ga, p);
        let twice_al_ga = addm(al_ga, al_ga, p);
        let disc = subm(mulm(be, be, p), addm(twice_al_ga, twice_al_ga, p), p);
        let Some(rt) = curve.sqrt_counted(disc, mults) else {
            return Vec::new();
        };
        *mults += inverse_muls + 1;
        let inv_2al = crate::cryptanalysis::residual_walk::pow_mod(addm(al, al, p), p - 2, p);
        let neg_be = subm(0, be, p);
        let r0 = mulm(addm(neg_be, rt, p), inv_2al, p);
        if rt == 0 {
            vec![r0]
        } else {
            *mults += 1;
            let r1 = mulm(subm(neg_be, rt, p), inv_2al, p);
            vec![r0.min(r1), r0.max(r1)]
        }
    }

    fn semaev_zero_m(
        curve: &PrimeCurve,
        a: u64,
        b: u64,
        xs: &[u64],
        x_r: u64,
        mults: &mut u64,
    ) -> bool {
        let p = curve.p;
        match xs.len() {
            2 => {
                *mults += 8;
                eval_s3_u64(xs[0], xs[1], x_r, a, b, p) == 0
            }
            3 => eval_s4_counted(xs[0], xs[1], xs[2], x_r, a, b, p, mults) == 0,
            4 => eval_s5_counted(xs[0], xs[1], xs[2], xs[3], x_r, a, b, p, mults) == 0,
            m if m >= 5 => {
                let mut states: Vec<Option<u64>> = vec![Some(xs[0] % p)];
                for &xk_raw in &xs[1..m - 1] {
                    let xk = xk_raw % p;
                    let mut next = Vec::new();
                    for st in states {
                        match st {
                            None => next.push(Some(xk)),
                            Some(u) => {
                                if u == xk {
                                    next.push(None);
                                }
                                for w in Self::solve_s3_for_middle(curve, a, b, u, xk, mults) {
                                    next.push(Some(w));
                                }
                            }
                        }
                    }
                    next.sort_unstable();
                    next.dedup();
                    states = next;
                    if states.is_empty() {
                        return false;
                    }
                }
                let x_last = xs[m - 1] % p;
                states.into_iter().any(|st| match st {
                    None => x_last == x_r % p,
                    Some(u) => {
                        *mults += 8;
                        eval_s3_u64(u, x_last, x_r, a, b, p) == 0
                    }
                })
            }
            _ => false,
        }
    }

    fn specialize_basis_at_free_var(
        p: u64,
        basis: &[RPoly],
        fk: usize,
        val: u64,
    ) -> (Vec<RPoly>, u64) {
        let fp = Fp::new(p);
        let val = val % p;
        let mut mults = 0u64;
        let mut out = Vec::with_capacity(basis.len());
        for g in basis {
            if !g.monos.iter().any(|&m| free_of(m)[fk] > 0) {
                if !g.is_empty() {
                    out.push(g.clone());
                }
                continue;
            }
            let mut terms = Vec::with_capacity(g.len());
            for (&m, &c) in g.monos.iter().zip(&g.coefs) {
                let mut f = free_of(m);
                let deg = f[fk] as usize;
                f[fk] = 0;
                let mut coef = u64::from(c);
                if deg > 0 {
                    if val == 0 {
                        continue;
                    }
                    for _ in 0..deg {
                        mults += 1;
                        coef = mulm(coef, val, p);
                    }
                }
                terms.push((mono(mask_of(m), f), coef));
            }
            let poly = RPoly::from_terms(fp, terms);
            if !poly.is_empty() {
                out.push(poly);
            }
        }
        (out, mults)
    }

    fn eval_free_only_poly_at_u0(p: u64, g: &RPoly, u0: u64, mults: &mut u64) -> u64 {
        let mut acc = 0u64;
        for (&m, &c) in g.monos.iter().zip(&g.coefs) {
            let deg = free_of(m)[0] as usize;
            let mut term = u64::from(c);
            for _ in 0..deg {
                *mults += 1;
                term = mulm(term, u0, p);
            }
            acc = addm(acc, term, p);
        }
        acc
    }

    fn abscissa_of_summand(&self, p: u64, vals: &[Option<u64>], mults: &mut u64) -> Option<u64> {
        match &self.membership {
            Membership::Kummer => {
                *mults += 1;
                Some(mulm(self.g % p, vals[0]? % p, p))
            }
            Membership::Dickson { lo, .. } => Some(addm(vals[0]? % p, lo % p, p)),
            Membership::Isogeny { .. } => Some(vals[0]? % p),
            Membership::Bits { lo }
            | Membership::Digits { lo, .. }
            | Membership::SquareBits { lo, .. }
            | Membership::T0Bits { lo, .. } => {
                let mut acc = *lo % p;
                for (j, slot) in vals.iter().enumerate() {
                    let b = slot.as_ref().copied()? % p;
                    if b > 1 {
                        return None;
                    }
                    if b == 1 {
                        let c = match &self.membership {
                            Membership::Digits { digits, .. } => digits[j] % p,
                            _ => (1u64 << j) % p,
                        };
                        acc = addm(acc, c, p);
                    }
                }
                match &self.membership {
                    Membership::SquareBits { shift, .. } => {
                        *mults += 1;
                        Some(addm(mulm(acc, acc, p), shift.unwrap_or(0) % p, p))
                    }
                    Membership::T0Bits { q, .. } => Some(addm(acc, q.unwrap().s, p)),
                    _ => Some(acc),
                }
            }
            Membership::EdwardsBits { shift } => {
                let mut y = 0u64;
                for (j, slot) in vals.iter().enumerate() {
                    let b = slot.as_ref().copied()? % p;
                    if b > 1 {
                        return None;
                    }
                    if b == 1 {
                        y = addm(y, (1u64 << j) % p, p);
                    }
                }
                if y == 1 % p {
                    return None;
                }
                *mults += 32;
                let inv = crate::cryptanalysis::residual_walk::pow_mod(subm(1, y, p), p - 2, p);
                Some(addm(mulm(addm(1, y, p), inv, p), shift.unwrap_or(0) % p, p))
            }
        }
    }

    /// Extract all canonical `(x_0, …, x_{m-1}) ∈ V^m` solutions directly from
    /// an F4 tower basis via linear-RREF cascade + upward tower rule propagation
    /// + quadratic tower root splitting (zero `O(|V|^m)` grid scan).
    #[allow(clippy::too_many_arguments)]
    fn extract_solutions_from_basis(
        &self,
        curve: &PrimeCurve,
        branch_idx: Option<usize>,
        init_ring: &TowerRing,
        init_basis: &[RPoly],
        init_fixed_s0: &[(usize, u64)],
        x_r: u64,
        shared_lift_xs: Option<&[u64]>,
    ) -> (Vec<Vec<u64>>, Vec<Vec<Vec<u64>>>, u64, BasisDfsStats) {
        let (a, b) = self.s3_coefficients(curve);
        let m = self.m as usize;
        let t = self.t as usize;
        let root_prep = self.prepared.as_ref().expect("prepared");
        let root_v_rank = &root_prep.v_rank;
        let rule_roots = &root_prep.rule_roots;
        let branch_v_set: Option<HashSet<u64>> = branch_idx.map(|br| {
            self.branches
                .get(br)
                .map(|bp| bp.v.iter().copied().collect())
                .unwrap_or_default()
        });

        let mut mults = 0u64;
        let mut cur_ring = init_ring.clone();
        let mut cur_basis: Vec<RPoly> = init_basis
            .iter()
            .filter(|g| !g.is_empty())
            .cloned()
            .collect();
        let mut fixed_tower: Vec<Vec<Option<u64>>> = vec![vec![None; t]; m];

        for &(lvl, val) in init_fixed_s0 {
            fixed_tower[0][lvl] = Some(val);
        }

        // Membership variables map back to `(summand, level)`. Projective
        // selectors are quotient-ring variables too, but do not belong to a
        // summand and therefore carry `None`.
        let mut orig_of_cur: Vec<Option<(usize, usize)>> = Vec::with_capacity(cur_ring.n_tower());
        if !init_fixed_s0.is_empty() {
            let g_dropped = init_fixed_s0.len();
            for j in 0..(t - g_dropped) {
                orig_of_cur.push(Some((0, j)));
            }
            for s in 1..m {
                for j in 0..t {
                    orig_of_cur.push(Some((s, j)));
                }
            }
        } else {
            for s in 0..m {
                for j in 0..t {
                    orig_of_cur.push(Some((s, j)));
                }
            }
            // If `branch_idx` came from `build_system_fixed` (`Bits`/`Digits`/…/`Isogeny`),
            // drop the unused top `guess` dummy variables of summand 0 right away.
            if let Some(br) = branch_idx {
                let g = self.guess as usize;
                for depth in 0..g {
                    let lvl = t - 1 - depth;
                    let k = lvl - (t - g);
                    let bit_val = ((br as u64) >> k) & 1;
                    let dummy_val = if matches!(self.membership, Membership::Isogeny { .. }) {
                        let r = &cur_ring.rules[lvl];
                        Self::lookup_rule_roots(rule_roots, curve, r)
                            .into_iter()
                            .next()
                            .unwrap_or(0)
                    } else {
                        bit_val
                    };
                    let (r2, b2, _, sm) = cur_ring.specialize_drop_top_var(
                        &cur_basis,
                        lvl,
                        dummy_val,
                        TowerWeights::UNIT,
                    );
                    mults += sm;
                    cur_ring = r2;
                    cur_basis = b2;
                    let (s_idx, l_idx) = orig_of_cur
                        .remove(lvl)
                        .expect("guessed tower variable belongs to summand 0");
                    fixed_tower[s_idx][l_idx] = Some(dummy_val);
                }
            }
        }
        while orig_of_cur.len() < cur_ring.n_tower() {
            orig_of_cur.push(None);
        }

        let n_shared = shared_lift_xs.map_or(0, <[u64]>::len);
        let mut found_standard: Vec<Vec<u64>> = Vec::new();
        let mut found_shared: Vec<Vec<Vec<u64>>> = vec![Vec::new(); n_shared];
        let free_done_init = vec![false; cur_ring.n_free];
        let cache_root_terms = rule_roots.values().map(|roots| roots.len() as u64).sum();
        let mut stats = BasisDfsStats::default();

        #[allow(clippy::too_many_arguments)]
        fn dfs(
            oracle: &PkmSemaevOracle,
            curve: &PrimeCurve,
            a: u64,
            b: u64,
            x_r: u64,
            shared_lift_xs: Option<&[u64]>,
            root_v_rank: &VIndex,
            rule_roots: &HashMap<(u64, u64, u64, u64), Vec<u64>>,
            branch_v_set: &Option<HashSet<u64>>,
            mut cur_ring: TowerRing,
            mut cur_basis: Vec<RPoly>,
            mut orig_of_cur: Vec<Option<(usize, usize)>>,
            mut fixed_tower: Vec<Vec<Option<u64>>>,
            mut free_done: Vec<bool>,
            mults: &mut u64,
            stats: &mut BasisDfsStats,
            stack_basis_terms: u64,
            cache_root_terms: u64,
            found_standard: &mut Vec<Vec<u64>>,
            found_shared: &mut [Vec<Vec<u64>>],
        ) {
            let p = curve.p;
            let m = oracle.m as usize;
            stats.visited_nodes += 1;
            let basis_terms = cur_basis.iter().map(|g| g.len() as u64).sum::<u64>();
            stats.peak_live_basis_cache_terms = stats
                .peak_live_basis_cache_terms
                .max(stack_basis_terms + basis_terms + cache_root_terms);

            // Step 1: Linear RREF + upward tower propagation + free-var cascade.
            loop {
                if cur_basis.iter().any(|g| g.len() == 1 && g.monos[0] == ONE) {
                    return;
                }
                let n_t = cur_ring.n_tower();
                let n_f = cur_ring.n_free;
                let n_vars = n_t + n_f;
                if n_vars == 0 {
                    break;
                }

                // Collect degree-<=1 equations: row length `n_vars + 1` (`v_0..v_{n_vars-1} | rhs`).
                let mut rows: Vec<Vec<u64>> = Vec::new();
                for g in &cur_basis {
                    if g.is_empty() || degree_of(g.monos[0]) > 1 {
                        continue;
                    }
                    let mut row = vec![0u64; n_vars + 1];
                    for (&mo, &cf) in g.monos.iter().zip(&g.coefs) {
                        let c = u64::from(cf);
                        if mo == ONE {
                            row[n_vars] = subm(row[n_vars], c, p);
                        } else {
                            let msk = mask_of(mo);
                            if msk != 0 {
                                let j = msk.trailing_zeros() as usize;
                                row[j] = addm(row[j], c, p);
                            } else {
                                let fr = free_of(mo);
                                if let Some(fk) = fr.iter().position(|&e| e == 1) {
                                    row[n_t + fk] = addm(row[n_t + fk], c, p);
                                }
                            }
                        }
                    }
                    rows.push(row);
                }

                let mut progressed = false;
                if !rows.is_empty() {
                    let mut piv_row = 0usize;
                    let mut piv_cols: Vec<(usize, usize)> = Vec::new();
                    for col in 0..n_vars {
                        if piv_row >= rows.len() {
                            break;
                        }
                        let Some(sel) = (piv_row..rows.len()).find(|&r| rows[r][col] != 0) else {
                            continue;
                        };
                        rows.swap(piv_row, sel);
                        let pv = rows[piv_row][col];
                        if pv != 1 {
                            *mults += 32;
                            let inv = crate::cryptanalysis::residual_walk::pow_mod(pv, p - 2, p);
                            for v in &mut rows[piv_row][col..=n_vars] {
                                if *v != 0 {
                                    *mults += 1;
                                    *v = mulm(*v, inv, p);
                                }
                            }
                        }
                        for r in 0..rows.len() {
                            if r == piv_row || rows[r][col] == 0 {
                                continue;
                            }
                            let factor = rows[r][col];
                            rows[r][col] = 0;
                            for c_idx in (col + 1)..=n_vars {
                                let pv_c = rows[piv_row][c_idx];
                                if pv_c != 0 {
                                    *mults += 1;
                                    rows[r][c_idx] = subm(rows[r][c_idx], mulm(factor, pv_c, p), p);
                                }
                            }
                        }
                        piv_cols.push((piv_row, col));
                        piv_row += 1;
                    }
                    for r in piv_row..rows.len() {
                        if rows[r][n_vars] != 0 {
                            return;
                        }
                    }

                    // Try uniquely determined tower variables first.
                    for &(pr, col) in &piv_cols {
                        if col >= n_t {
                            continue;
                        }
                        if rows[pr][(col + 1)..n_vars].iter().any(|&x| x != 0) {
                            continue;
                        }
                        let val0 = rows[pr][n_vars];
                        // Propagate upward along `next` to top of summand tower.
                        let mut chain = vec![(col, val0)];
                        let mut cur_j = col;
                        let mut cur_v = val0;
                        let mut reached_top = false;
                        loop {
                            let rl = cur_ring.rules[cur_j];
                            match rl.next {
                                None => {
                                    *mults += 2;
                                    let lhs = mulm(cur_v, cur_v, p);
                                    let rhs = addm(mulm(rl.c % p, cur_v, p), rl.d % p, p);
                                    if lhs != rhs {
                                        return;
                                    }
                                    reached_top = true;
                                    break;
                                }
                                Some(nxt_u8) => {
                                    let nxt = usize::from(nxt_u8);
                                    *mults += 3;
                                    let lhs = subm(
                                        mulm(cur_v, cur_v, p),
                                        addm(mulm(rl.c % p, cur_v, p), rl.d % p, p),
                                        p,
                                    );
                                    let den = addm(mulm(rl.a % p, cur_v, p), rl.b % p, p);
                                    if den == 0 {
                                        if lhs != 0 {
                                            return;
                                        }
                                        break;
                                    }
                                    *mults += 32;
                                    let inv_den =
                                        crate::cryptanalysis::residual_walk::pow_mod(den, p - 2, p);
                                    let nxt_v = mulm(lhs, inv_den, p);
                                    chain.push((nxt, nxt_v));
                                    cur_j = nxt;
                                    cur_v = nxt_v;
                                }
                            }
                        }
                        if reached_top {
                            for &(drop_j, drop_v) in chain.iter().rev() {
                                let (r2, b2, _, sm) = cur_ring.specialize_drop_top_var(
                                    &cur_basis,
                                    drop_j,
                                    drop_v,
                                    TowerWeights::UNIT,
                                );
                                *mults += sm;
                                cur_ring = r2;
                                cur_basis = b2;
                                if let Some((s_idx, l_idx)) = orig_of_cur.remove(drop_j) {
                                    fixed_tower[s_idx][l_idx] = Some(drop_v);
                                }
                            }
                            progressed = true;
                            break;
                        }
                    }

                    // Otherwise try uniquely determined free variables.
                    if !progressed {
                        for &(pr, col) in &piv_cols {
                            if col < n_t {
                                continue;
                            }
                            let fk = col - n_t;
                            if free_done[fk] || rows[pr][(col + 1)..n_vars].iter().any(|&x| x != 0)
                            {
                                continue;
                            }
                            let val = rows[pr][n_vars];
                            free_done[fk] = true;
                            let (b2, sm) = PkmSemaevOracle::specialize_basis_at_free_var(
                                p, &cur_basis, fk, val,
                            );
                            *mults += sm;
                            cur_basis = b2;
                            progressed = true;
                            break;
                        }
                    }
                }
                if !progressed {
                    break;
                }
            }

            // Validate every summand whose tower variables are all fixed.
            let mut known_x: Vec<Option<u64>> = vec![None; m];
            for s in 0..m {
                if fixed_tower[s].iter().all(Option::is_some) {
                    let Some(xs) = oracle.abscissa_of_summand(p, &fixed_tower[s], mults) else {
                        return;
                    };
                    if !root_v_rank.contains_key(&xs) {
                        return;
                    }
                    if s == 0 {
                        if let Some(bset) = branch_v_set {
                            if !bset.contains(&xs) {
                                return;
                            }
                        }
                    }
                    known_x[s] = Some(xs);
                } else if matches!(
                    oracle.membership,
                    Membership::Kummer | Membership::Dickson { .. } | Membership::Isogeny { .. }
                ) && fixed_tower[s][0].is_some()
                {
                    let Some(xs) = oracle.abscissa_of_summand(p, &fixed_tower[s], mults) else {
                        return;
                    };
                    if !root_v_rank.contains_key(&xs) {
                        return;
                    }
                }
            }

            // Fast algebraic exit for `m == 2` (`!shared`): once one summand is known
            // and the remaining summand spans full `V`, solve `S_3(x_known, X, x_R) = 0` directly!
            if m == 2 && shared_lift_xs.is_none() {
                if let (Some(x0), None) = (known_x[0], known_x[1]) {
                    for x1 in PkmSemaevOracle::solve_s3_for_middle(curve, a, b, x0, x_r, mults) {
                        if root_v_rank.contains_key(&x1) {
                            stats.algebraic_tuples += 1;
                            found_standard.push(vec![x0, x1]);
                        }
                    }
                    return;
                }
                if let (None, Some(x1)) = (known_x[0], known_x[1]) {
                    if branch_v_set.is_none() {
                        for x0 in PkmSemaevOracle::solve_s3_for_middle(curve, a, b, x1, x_r, mults)
                        {
                            if root_v_rank.contains_key(&x0) {
                                stats.algebraic_tuples += 1;
                                found_standard.push(vec![x0, x1]);
                            }
                        }
                        return;
                    }
                }
            }

            // Leaf: all tower variables fixed!
            if cur_ring.n_tower() == 0 {
                stats.terminal_leaves += 1;
                let xs: Vec<u64> = known_x.into_iter().map(|o| o.unwrap()).collect();
                if let Some(lift_xs) = shared_lift_xs {
                    for (li, &lx) in lift_xs.iter().enumerate() {
                        *mults += 8;
                        if eval_s3_u64(xs[0], xs[1], lx, a, b, p) != 0 {
                            continue;
                        }
                        let ok = cur_basis.iter().all(|g| {
                            PkmSemaevOracle::eval_free_only_poly_at_u0(p, g, lx % p, mults) == 0
                        });
                        if ok {
                            stats.algebraic_tuples += 1;
                            found_shared[li].push(xs.clone());
                        }
                    }
                } else if PkmSemaevOracle::semaev_zero_m(curve, a, b, &xs, x_r, mults) {
                    stats.algebraic_tuples += 1;
                    found_standard.push(xs);
                }
                return;
            }

            // Branching: choose a top-level tower variable (`next.is_none()`), preferring
            // the summand with the fewest remaining unfixed tower variables so summands
            // complete one at a time and cascade linearly.
            let mut rem_per_summand = vec![0usize; m];
            for &mapping in &orig_of_cur {
                if let Some((s, _)) = mapping {
                    rem_per_summand[s] += 1;
                }
            }
            let mut var_freq = vec![0usize; cur_ring.n_tower()];
            for g in &cur_basis {
                if g.len() <= 8 {
                    for &mo in &g.monos {
                        let mut msk = mask_of(mo);
                        while msk != 0 {
                            let j = msk.trailing_zeros() as usize;
                            if j < var_freq.len() {
                                var_freq[j] += 1;
                            }
                            msk &= msk - 1;
                        }
                    }
                }
            }
            let chosen_var = (0..cur_ring.n_tower())
                .filter(|&v| cur_ring.rules[v].next.is_none())
                .min_by_key(|&v| {
                    if let Some((s, _)) = orig_of_cur[v] {
                        (1, rem_per_summand[s], usize::MAX - var_freq[v], v)
                    } else {
                        // Resolve chart selectors before walking membership
                        // towers; they do not contribute a factor-base x.
                        (0, 0, usize::MAX - var_freq[v], v)
                    }
                })
                .expect("at least one top tower variable exists");

            let rule = &cur_ring.rules[chosen_var];
            let cached = rule_roots.contains_key(&PkmSemaevOracle::rule_abcd(rule));
            let roots = PkmSemaevOracle::lookup_rule_roots(rule_roots, curve, rule);
            stats.root_split_branches += roots.len() as u64;
            let parent_terms = cur_basis.iter().map(|g| g.len() as u64).sum::<u64>();
            stats.peak_live_basis_cache_terms = stats
                .peak_live_basis_cache_terms
                .max(stack_basis_terms + parent_terms + cache_root_terms);
            // Cached prepare()-time roots cost nothing at runtime; a miss still
            // pays a one-shot Tonelli–Shanks (~34 Fp mults on a 31-bit prime).
            if !cached {
                *mults += 34;
            }
            for rt in roots {
                let (c_ring, c_basis, _, sm) = cur_ring.specialize_drop_top_var(
                    &cur_basis,
                    chosen_var,
                    rt,
                    TowerWeights::UNIT,
                );
                *mults += sm;
                let mut c_orig = orig_of_cur.clone();
                let mut c_fixed = fixed_tower.clone();
                if let Some((s_idx, l_idx)) = c_orig.remove(chosen_var) {
                    c_fixed[s_idx][l_idx] = Some(rt);
                }
                stats.branch_copy_basis_terms +=
                    c_basis.iter().map(|g| g.len() as u64).sum::<u64>();
                stats.branch_copy_state_slots += (c_orig.len()
                    + c_fixed.iter().map(Vec::len).sum::<usize>()
                    + free_done.len()) as u64;
                dfs(
                    oracle,
                    curve,
                    a,
                    b,
                    x_r,
                    shared_lift_xs,
                    root_v_rank,
                    rule_roots,
                    branch_v_set,
                    c_ring,
                    c_basis,
                    c_orig,
                    c_fixed,
                    free_done.clone(),
                    mults,
                    stats,
                    stack_basis_terms + parent_terms,
                    cache_root_terms,
                    found_standard,
                    found_shared,
                );
            }
        }

        dfs(
            self,
            curve,
            a,
            b,
            x_r,
            shared_lift_xs,
            root_v_rank,
            rule_roots,
            &branch_v_set,
            cur_ring,
            cur_basis,
            orig_of_cur,
            fixed_tower,
            free_done_init,
            &mut mults,
            &mut stats,
            0,
            cache_root_terms,
            &mut found_standard,
            &mut found_shared,
        );

        let canonicalize = |list: &mut Vec<Vec<u64>>| {
            for xs in list.iter_mut() {
                xs.sort_by_key(|x| root_v_rank.get(x).unwrap_or(u32::MAX));
            }
            list.sort_by(|u, w| {
                let ku: Vec<u32> = u
                    .iter()
                    .map(|x| root_v_rank.get(x).unwrap_or(u32::MAX))
                    .collect();
                let kw: Vec<u32> = w
                    .iter()
                    .map(|x| root_v_rank.get(x).unwrap_or(u32::MAX))
                    .collect();
                ku.cmp(&kw)
            });
            list.dedup();
        };
        canonicalize(&mut found_standard);
        for fl in &mut found_shared {
            canonicalize(fl);
        }
        (found_standard, found_shared, mults, stats)
    }

    /// Parent-to-child `F_p` basis inheritance across the `G`-level summand-0
    /// guess tree when running plain F4 (`!self.trace && self.inherit && self.guess > 0`).
    /// Returns all consistent leaf `(TowerRing, TowerF4Report, Vec<(usize, u64)>, bool)`
    /// lazily in branch order, or an empty `Vec` paired with the last refutation report.
    #[allow(clippy::result_large_err)]
    fn run_inherited_guess_leaf(
        &mut self,
        curve: &PrimeCurve,
        fb: &FactorBase<PrimePoint>,
        ops: &mut GroupOps,
        counters: &mut OracleCounters,
        point: PrimePoint,
        x_r: u64,
        roots: Option<&[u64]>,
    ) -> Result<Option<Vec<usize>>, (TowerF4Report, bool)> {
        let sys_root = self.specialise_branch(None, x_r, roots);
        let root_ring = self.prepared.as_ref().expect("prepared").ring.clone();
        let g_total = self.guess as usize;
        let t = self.t as usize;
        let shape = self.shape.clone().unwrap_or_default();

        // Low-degree parent pass once at the unsplit root.
        let mut parent_opts = self.f4_options();
        parent_opts.max_degree = self.max_degree.min(3);
        let mut parent_rep = f4_tower(&sys_root, &root_ring, &parent_opts);
        if parent_rep.inconsistent {
            let mut extra = BTreeMap::new();
            extra.insert("max_cols_max".to_string(), parent_rep.max_cols as u64);
            extra.insert("max_rows_max".to_string(), parent_rep.max_rows as u64);
            extra.insert("max_nnz_max".to_string(), parent_rep.max_nnz);
            extra.insert("steps".to_string(), parent_rep.steps as u64);
            extra.insert("refutations".to_string(), 1);
            extra.insert("staircase_stops".to_string(), 0);
            let cost = SolverCost {
                ops: parent_rep.muladds,
                op_unit: "F_p multiply-adds (elimination only)".into(),
                wall_ns: (parent_rep.ms * 1e6) as u64,
                degree_reached: Some(parent_rep.degree_reached),
                solving_degree: Some(parent_rep.solving_degree_max),
                timed_out: parent_rep.timed_out,
                extra,
                ..Default::default()
            };
            self.totals.absorb(&shape, Some(&cost), false);
            self.bump("pkm_guess_branches_solved", 1);
            return Err((parent_rep, false));
        }

        let mut pending_ops = parent_rep.muladds;
        let mut pending_ms = parent_rep.ms;
        let mut last_rep: Option<(TowerF4Report, bool)> = None;
        let mut any_extracted = false;
        let mut any_undecided = false;

        // Iterative DFS stack over `(depth, ring, basis, fixed_s0_top)`.
        let init_basis = std::mem::take(&mut parent_rep.basis);
        let mut stack: Vec<(usize, TowerRing, Vec<RPoly>, Vec<(usize, u64)>)> =
            vec![(0, root_ring, init_basis, Vec::new())];
        while let Some((depth, cur_ring, cur_basis, fixed_s0)) = stack.pop() {
            if depth == g_total {
                let opts = self.f4_options();
                let rep = f4_tower(&cur_basis, &cur_ring, &opts);
                let undecided = !rep.inconsistent
                    && rep.staircase_at_stop.is_none()
                    && (rep.timed_out || rep.oversize || rep.pairs_above_bound > 0);
                let mut extra = BTreeMap::new();
                extra.insert("max_cols_max".to_string(), rep.max_cols as u64);
                extra.insert("max_rows_max".to_string(), rep.max_rows as u64);
                extra.insert("max_nnz_max".to_string(), rep.max_nnz);
                extra.insert("steps".to_string(), rep.steps as u64);
                extra.insert("timed_out".to_string(), u64::from(rep.timed_out));
                extra.insert("oversize".to_string(), u64::from(rep.oversize));
                extra.insert(
                    "pairs_above_bound".to_string(),
                    rep.pairs_above_bound as u64,
                );
                extra.insert("refutations".to_string(), u64::from(rep.inconsistent));
                extra.insert(
                    "staircase_stops".to_string(),
                    u64::from(rep.staircase_at_stop.is_some()),
                );
                let cost = SolverCost {
                    ops: rep.muladds + std::mem::take(&mut pending_ops),
                    op_unit: "F_p multiply-adds (elimination only)".into(),
                    wall_ns: ((rep.ms + std::mem::take(&mut pending_ms)) * 1e6) as u64,
                    degree_reached: Some(rep.degree_reached),
                    solving_degree: (!undecided).then_some(rep.solving_degree_max),
                    timed_out: rep.timed_out,
                    extra,
                    ..Default::default()
                };
                self.totals.absorb(&shape, Some(&cost), undecided);
                self.bump("pkm_guess_branches_solved", 1);

                if rep.inconsistent {
                    last_rep = Some((rep, false));
                    continue;
                }
                any_undecided |= undecided;
                if !self.use_descent_extraction() {
                    // Legacy grid: `descent=0`, or tiny `|V|^m` where grid wins.
                    if self.descent && self.prefer_grid_extraction() {
                        self.bump("pkm_descent_deferred_to_grid", 1);
                    }
                    last_rep = Some((rep, undecided));
                    break;
                }
                if !self.shared_pts.is_empty() {
                    let lift_xs: Vec<u64> = self.shared_pts.iter().map(|pt| pt.x).collect();
                    let (_, per_lift, m_ext, dfs) = self.extract_solutions_from_basis(
                        curve,
                        None,
                        &cur_ring,
                        &rep.basis,
                        &fixed_s0,
                        x_r,
                        Some(&lift_xs),
                    );
                    self.bump("pkm_grid_fp_mults_uncharged", m_ext);
                    self.record_basis_dfs(dfs);
                    let pts = self.shared_pts.clone();
                    for (li, t_pt) in pts.iter().enumerate() {
                        for xs in &per_lift[li] {
                            any_extracted = true;
                            if xs.iter().all(|x| fb.x_index.contains_key(x)) {
                                if let Some(idx) = lift_abscissae(curve, fb, ops, xs, *t_pt) {
                                    if li != 0 {
                                        self.bump("pkm_lift_hits_nonidentity", 1);
                                    }
                                    self.bump("pkm_consistent_systems", 1);
                                    self.bump("pkm_basis_dfs_verified_tuples", 1);
                                    return Ok(Some(idx));
                                }
                            }
                            counters.lift_failures += 1;
                        }
                    }
                    last_rep = Some((rep, undecided));
                    continue;
                }

                let (sols, _, m_ext, dfs) = self.extract_solutions_from_basis(
                    curve, None, &cur_ring, &rep.basis, &fixed_s0, x_r, None,
                );
                self.bump("pkm_grid_fp_mults_uncharged", m_ext);
                self.record_basis_dfs(dfs);
                for xs in &sols {
                    any_extracted = true;
                    if let Membership::T0Bits { q: Some(q), .. } = self.membership {
                        if let Some(idx) = self.t0_lift(curve, fb, ops, &q, xs, point) {
                            self.bump("pkm_consistent_systems", 1);
                            self.bump("pkm_basis_dfs_verified_tuples", 1);
                            return Ok(Some(idx));
                        }
                        counters.lift_failures += 1;
                        continue;
                    }
                    if xs.iter().all(|x| fb.x_index.contains_key(x)) {
                        if let Some(idx) = lift_abscissae(curve, fb, ops, xs, point) {
                            self.bump("pkm_consistent_systems", 1);
                            self.bump("pkm_basis_dfs_verified_tuples", 1);
                            return Ok(Some(idx));
                        }
                    }
                    counters.lift_failures += 1;
                }
                last_rep = Some((rep, undecided));
                continue;
            }

            let var = t - 1 - depth;
            let prep_roots = self
                .prepared
                .as_ref()
                .map(|p| &p.rule_roots)
                .expect("prepared");
            let mut rts = Self::lookup_rule_roots(prep_roots, curve, &cur_ring.rules[var]);
            rts.reverse(); // push in reverse so smaller root is popped first
            for rt in rts {
                let (c_ring, mut c_basis, _, sm) =
                    cur_ring.specialize_drop_top_var(&cur_basis, var, rt, TowerWeights::UNIT);
                self.bump("pkm_system_fp_mults_uncharged", sm);
                if c_basis.iter().any(|g| g.len() == 1 && g.monos[0] == ONE) {
                    continue;
                }
                if g_total - 1 - depth >= 1 {
                    let mut mid_opts = self.f4_options();
                    mid_opts.max_degree = self.max_degree.min(3);
                    let mid_rep = f4_tower(&c_basis, &c_ring, &mid_opts);
                    pending_ops += mid_rep.muladds;
                    pending_ms += mid_rep.ms;
                    if mid_rep.inconsistent {
                        continue;
                    }
                    c_basis = mid_rep.basis;
                }
                let mut f2 = fixed_s0.clone();
                f2.push((var, rt));
                stack.push((depth + 1, c_ring, c_basis, f2));
            }
        }

        if pending_ops > 0 && last_rep.is_none() {
            let cost = SolverCost {
                ops: pending_ops,
                op_unit: "F_p multiply-adds (elimination only)".into(),
                wall_ns: (pending_ms * 1e6) as u64,
                degree_reached: Some(parent_rep.degree_reached),
                solving_degree: Some(parent_rep.solving_degree_max),
                ..Default::default()
            };
            self.totals.absorb(&shape, Some(&cost), false);
            self.bump("pkm_guess_branches_solved", 1);
            return Err((
                TowerF4Report {
                    inconsistent: true,
                    ..parent_rep
                },
                false,
            ));
        }

        let (rep, undec) = last_rep.unwrap_or((
            TowerF4Report {
                inconsistent: true,
                ..parent_rep
            },
            false,
        ));
        if rep.inconsistent {
            return Err((rep, false));
        }
        if !self.use_descent_extraction() {
            return Err((rep, undec));
        }
        if any_undecided {
            self.bump("pkm_undecided_systems", 1);
        } else if !any_extracted {
            self.bump("pkm_consistent_without_grid_solution", 1);
        } else {
            self.bump("pkm_consistent_systems", 1);
            counters.unliftable_systems += 1;
        }
        Ok(None)
    }

    /// The shared system was not refuted (consistent, or undecided): read
    /// the solutions of each lift, in the order `lifts=1` tries the
    /// lifts, and return the first relation that lifts to that lift target.
    #[allow(clippy::too_many_arguments)]
    fn read_shared(
        &mut self,
        ctx: &InstanceCtx<PrimeCurve>,
        fb: &FactorBase<PrimePoint>,
        ops: &mut GroupOps,
        counters: &mut OracleCounters,
        undecided: bool,
        basis_info: Option<(Option<usize>, &TowerRing, &[RPoly], &[(usize, u64)])>,
    ) -> Option<Vec<usize>> {
        let curve = ctx.group;
        let pts = self.shared_pts.clone();
        let mut any = false;
        if let (true, Some((br_idx, ring, basis, fixed_s0))) =
            (self.use_descent_extraction(), basis_info)
        {
            let lift_xs: Vec<u64> = pts.iter().map(|t| t.x).collect();
            let (_, per_lift, mults, dfs) = self.extract_solutions_from_basis(
                curve,
                br_idx,
                ring,
                basis,
                fixed_s0,
                0,
                Some(&lift_xs),
            );
            self.bump("pkm_grid_fp_mults_uncharged", mults);
            self.record_basis_dfs(dfs);
            for (i, t) in pts.iter().enumerate() {
                for xs in &per_lift[i] {
                    any = true;
                    if xs.iter().all(|x| fb.x_index.contains_key(x)) {
                        if let Some(idx) = lift_abscissae(curve, fb, ops, xs, *t) {
                            self.record_projective_chart(curve, fb, &idx);
                            if i != 0 {
                                self.bump("pkm_lift_hits_nonidentity", 1);
                            }
                            self.bump("pkm_consistent_systems", 1);
                            self.bump("pkm_basis_dfs_verified_tuples", 1);
                            return Some(idx);
                        }
                    }
                    counters.lift_failures += 1;
                }
            }
        } else {
            for (i, t) in pts.iter().enumerate() {
                let (sols, mults) = self.grid(curve, t.x, false);
                self.bump("pkm_grid_fp_mults_uncharged", mults);
                for xs in &sols {
                    any = true;
                    if xs.iter().all(|x| fb.x_index.contains_key(x)) {
                        if let Some(idx) = lift_abscissae(curve, fb, ops, xs, *t) {
                            self.record_projective_chart(curve, fb, &idx);
                            if i != 0 {
                                self.bump("pkm_lift_hits_nonidentity", 1);
                            }
                            self.bump("pkm_consistent_systems", 1);
                            return Some(idx);
                        }
                    }
                    counters.lift_failures += 1;
                }
            }
        }
        if undecided {
            self.bump("pkm_undecided_systems", 1);
        } else if !any {
            self.bump("pkm_consistent_without_grid_solution", 1);
        } else {
            self.bump("pkm_consistent_systems", 1);
        }
        if any {
            counters.unliftable_systems += 1;
        }
        None
    }
}

impl DecompositionOracle<PrimeCurve> for PkmSemaevOracle {
    fn name(&self) -> &str {
        "pkm-semaev"
    }

    fn summands(&self) -> u32 {
        self.m
    }

    fn describe(&self, params: &Params) -> String {
        let tower = match &self.membership {
            Membership::Kummer => {
                format!("the base's Kummer tower (x/g)^(2^t) = 1, g = {}", self.g)
            }
            Membership::Isogeny { .. } => {
                "the base's Vélu 2-isogeny tower (PKM isogeny form)".into()
            }
            Membership::Bits { lo } => format!("bits: x = {lo} + Σ 2^j b_j, b_j² = b_j"),
            Membership::Digits { lo, digits } => {
                format!("digits: x = {lo} + Σ c_j b_j, b_j² = b_j, c = {digits:?}")
            }
            Membership::SquareBits { lo, .. } => format!(
                "2-descent bits: x = ({lo} + Σ 2^j b_j)² + A/3, b_j² = b_j (base in 2E(F_p))"
            ),
            Membership::EdwardsBits { .. } => {
                "Edwards bits: x = (1 + y)/(1 − y) + A/3, y = Σ 2^j b_j, b_j² = b_j".into()
            }
            Membership::T0Bits { lo, .. } => format!(
                "T0-invariant bits: w = z + d/z = {lo} + Σ 2^j b_j, b_j² = b_j (S₃ of E/⟨T₀⟩)"
            ),
            Membership::Dickson { lo, c_top } => format!(
                "Dickson/T2 tower: x = y_0 + {lo}, y_j² = y_(j+1) + 2, y_(t-1)² = {c_top} + 2"
            ),
        };
        format!(
            "Semaev S_(m+1) over F_p with each x_i on {} (PKM), m = {}, t = {}, mode {}, engine {}",
            tower,
            self.m,
            self.t,
            params
                .get("mode")
                .unwrap_or(if self.m >= 3 { "chain" } else { "full" }),
            params.get("engine").unwrap_or("f4"),
        )
    }

    fn parameters(&self) -> &[(&str, &str)] {
        &[
            ("m", "summands, 2 to the selected mode's maximum"),
            (
                "mode",
                "chain (default for m ≥ 3: affine S₃ links), projective (3≤m≤7: homogeneous links with identity charts), full (S_(m+1)), or sym (m≤4: elementary-symmetric form)",
            ),
            (
                "tree",
                "balanced for m=4,mode=chain or projective; omitted selects the left chain",
            ),
            ("pair_lift", "1: use two q=x1*x2 auxiliaries with the balanced projective m=4 Kummer pair links"),
            ("pair_order", "uuqq (default), qquu or uquq: F4 free-variable order for the q-only pair lift"),
            ("progress", "1: emit opt-in F4 stage progress to stderr; diagnostic only"),
            (
                "engine",
                "f4 (f4_fp_tower, default), f4-wp-full (f4 with weights=wp_full), \
                 radix4-wp-full (2-bit Radix-4 tower + full 4^l weights), radix4-dp \
                 (2-bit Radix-4 tower, unit grading), jv-replay (calibrated Staircase-Adaptive \
                 Joux–Vitse Macaulay replay), wiedemann-xl (matrix-free Sparse Wiedemann XL + \
                 unit certificate), exhaustive (V^m grid reference), resgcd (univariate \
                 resultant + gcd with F_V; m = 2, 3) or scan (per-v quadratic; m = 2)",
            ),
            (
                "weights",
                "engine=f4 on Kummer/Dickson: unit (default), wp_full (un-truncated 2^j), or wp_trunc (4-level block)",
            ),
            (
                "jv_degree",
                "engine=jv-replay|wiedemann-xl: explicit Macaulay degree bound (default: auto-calibrated minimal refuting degree)",
            ),
            (
                "jv_max_cols",
                "engine=jv-replay|wiedemann-xl: maximum Macaulay columns during auto-calibration (default 2048)",
            ),
            (
                "prescreen",
                "engine=f4,m=2 only: scan runs the exact per-v quadratic decision first; an empty target skips F4, while a positive target runs unchanged F4",
            ),
            ("gcd", "engine=resgcd only: classical (Euclid, default) or half (half-GCD)"),
            ("mul", "engine=resgcd only: karatsuba (default) or ntt (multi-prime NTT)"),
            ("degree", "F4 degree bound, default 12"),
            (
                "max_nnz",
                "F4 matrix size cap; a system past it is decided on the grid and counted",
            ),
            (
                "staircase",
                "stop F4 once at most this many standard monomials remain",
            ),
            (
                "grid_crossover",
                "|V|^m at or below which grid() replaces root descent (default 512; 0 forces descent)",
            ),
            (
                "crosscheck",
                "1 to grid-check every F4 refutation (diagnostic, not charged)",
            ),
            (
                "bits",
                "on a base other than prime-kummer/prime-isogeny: write membership in [lo, lo + 2^bits) as bits b_j² = b_j",
            ),
            ("lo", "left end of the bit interval, default 0"),
            (
                "edwards_bits",
                "Edwards y in [0, 2^T) written in bits (x_W = (1+y)/(1-y) + A/3)",
            ),
            (
                "t0_bits",
                "T0-invariant w = z + d/z (z = x_W − x_W(T₀)) in [lo, lo + 2^T) written in bits; the equation is S₃ of E/⟨T₀⟩, solutions are lifted back to points",
            ),
            (
                "edwards_shift",
                "A/3 (x_W of T₀); default: the unique rational root of x³ + ax + b",
            ),
            (
                "guess",
                "bits or isogeny form: enumerate the top G bits (tower levels) of the first summand, one F4 system per assignment (hybrid guessing)",
            ),
            (
                "trace",
                "1: F4 trace; learn one refutation trace per branch system at prepare (charged once, as setup native work), replay it per target with x_R specialised (only a refutation is accepted), and fall back to plain F4 when the replay does not refute",
            ),
            (
                "lifts",
                "1: cofactor-fiber lifts; try R + K for each x-distinct K in E(F_q)[h], first liftable relation wins; relations are over the projection [h]P (see fiber.rs). 2: the same verdicts from ONE F4 system per target: the third abscissa is a free variable X with P_R(X) = prod (X - x(R+K)) (m = 2, engine f4)",
            ),
        ]
    }

    fn prepare(
        &mut self,
        ctx: &InstanceCtx<PrimeCurve>,
        fb: &FactorBase<PrimePoint>,
        params: &Params,
        ops: &mut GroupOps,
    ) -> Result<(), String> {
        self.read_params(params)?;
        if let Some(constructor_ops) = self.constructor_ops.take() {
            ops.merge(constructor_ops);
        } else {
            self.constructor_native.clear();
        }
        self.fiber = None;
        if self.lifts {
            // E(F_q)[h] once, from [r]P over the base points; its group
            // operations are charged to the set-up ledger.
            self.fiber = Some(cofactor_fiber(ctx.group, fb, ctx.r, ctx.cofactor, ops));
        }
        self.shared = self.shared_req && self.fiber.as_ref().is_some_and(|f| f.size() > 1);
        self.shared_pts.clear();
        let curve = ctx.group;
        let p = curve.p;
        if p >= 1 << 31 {
            return Err("pkm-semaev: the tower engine needs p < 2^31".into());
        }
        let mut check_mults = 0u64;
        if let Membership::EdwardsBits { shift } = self.membership {
            let s = match (params.get("edwards_shift"), shift) {
                (Some(_), _) => params.u64("edwards_shift")? % p,
                (None, Some(s)) => s,
                (None, None) => edwards_shift(curve)?,
            };
            self.membership = Membership::EdwardsBits { shift: Some(s) };
            let set: HashSet<u64> = edwards_abscissae(p, self.t, s).into_iter().collect();
            if let Some(x) = fb.abscissa_list.iter().find(|x| !set.contains(x)) {
                return Err(format!(
                    "pkm-semaev: abscissa {x} of the base has no Edwards y in [0, 2^{})",
                    self.t
                ));
            }
            return self.finish_prepare(curve, 0);
        }
        if let Membership::SquareBits { lo, shift } = self.membership {
            let s = match shift {
                Some(s) => s,
                None => edwards_shift(curve)?,
            };
            self.membership = Membership::SquareBits { lo, shift: Some(s) };
            let set: HashSet<u64> = square_abscissae(p, self.t, lo, s).into_iter().collect();
            if let Some(x) = fb.abscissa_list.iter().find(|x| !set.contains(x)) {
                return Err(format!(
                    "pkm-semaev: abscissa {x} of the base is not (w² + A/3) for w in [{lo}, {lo} + 2^{})",
                    self.t
                ));
            }
            return self.finish_prepare(curve, 0);
        }
        if let Membership::T0Bits { lo, .. } = self.membership {
            // s = x_W(T₀): the unique rational root of the cubic.  Every base
            // abscissa must lie over a w in the interval; the map w → the
            // base abscissae over it is built once (one inversion each,
            // charged to the set-up native ledger).
            let s = edwards_shift(curve)?;
            let q = T0Quotient::new(curve, s);
            if q.d == 0 {
                return Err("pkm-semaev: singular curve (d = 0)".into());
            }
            self.membership = Membership::T0Bits { lo, q: Some(q) };
            let span = 1u64 << self.t;
            self.t0_map.clear();
            for &x in &fb.abscissa_list {
                let Some(w) = q.w_of(x) else {
                    return Err("pkm-semaev: the base contains T₀ (w = ∞)".into());
                };
                if (w + p - lo % p) % p >= span {
                    return Err(format!(
                        "pkm-semaev: abscissa {x} of the base lies over w = {w}, outside \
                         [{lo}, {lo} + 2^{})",
                        self.t
                    ));
                }
                self.t0_map.entry(w).or_default().push(x);
            }
            let n = fb.abscissa_list.len() as u64;
            self.t0_setup.clear();
            self.t0_setup.insert("pkm_t0_base_inversions".into(), n);
            self.t0_setup.insert(
                "pkm_t0_base_map_fp_mults_uncharged".into(),
                n * (t0_inversion_mults(p) + 1),
            );
            self.t0_setup
                .insert("pkm_t0_base_w_classes".into(), self.t0_map.len() as u64);
            self.t0_setup.insert("pkm_t0_shift".into(), s);
            return self.finish_prepare(curve, 0);
        }
        match &self.membership {
            Membership::Kummer => {}
            Membership::T0Bits { .. } => unreachable!("handled above"),
            Membership::EdwardsBits { .. } => unreachable!("handled above"),
            Membership::SquareBits { .. } => unreachable!("handled above"),
            Membership::Isogeny { v, steps, .. } => {
                if steps.len() != self.t as usize || v.len() != 1usize << self.t {
                    return Err(
                        "pkm-semaev: the isogeny tower does not have t steps and 2^t zeros".into(),
                    );
                }
                let set: HashSet<u64> = v.iter().copied().collect();
                if let Some(x) = fb.abscissa_list.iter().find(|x| !set.contains(x)) {
                    return Err(format!(
                        "pkm-semaev: abscissa {x} of the base is not a zero of the isogeny tower"
                    ));
                }
                return self.finish_prepare(curve, 0);
            }
            Membership::Bits { lo } => {
                let span = 1u64 << self.t;
                if let Some(x) = fb
                    .abscissa_list
                    .iter()
                    .find(|&&x| (x + p - lo % p) % p >= span)
                {
                    return Err(format!(
                        "pkm-semaev: abscissa {x} of the base is outside [{lo}, {lo} + 2^{})",
                        self.t
                    ));
                }
                return self.finish_prepare(curve, 0);
            }
            Membership::Digits { lo, digits } => {
                if digits.len() != self.t as usize {
                    return Err(format!(
                        "pkm-semaev: {} digits for a tower of height t = {}",
                        digits.len(),
                        self.t
                    ));
                }
                let sums = digit_sums(p, *lo, digits);
                let set: HashSet<u64> = sums.iter().copied().collect();
                if set.len() != sums.len() {
                    return Err(format!(
                        "pkm-semaev: the digits {digits:?} have a repeated subset sum mod {p}"
                    ));
                }
                if let Some(x) = fb.abscissa_list.iter().find(|x| !set.contains(x)) {
                    return Err(format!(
                        "pkm-semaev: abscissa {x} of the base is not {lo} + a subset sum of {digits:?}"
                    ));
                }
                return self.finish_prepare(curve, 0);
            }
            Membership::Dickson { lo, c_top } => {
                let xs = dickson_abscissae(p, self.t, *lo, *c_top)?;
                let set: HashSet<u64> = xs.into_iter().collect();
                if let Some(x) = fb.abscissa_list.iter().find(|x| !set.contains(x)) {
                    return Err(format!(
                        "pkm-semaev: abscissa {x} of the base is not in the Dickson/T2 tower"
                    ));
                }
                return self.finish_prepare(curve, 0);
            }
        }
        if self.implicit {
            // No base list: the tower is defined by `(t, g)`.  The stub base
            // must be empty, so no later step can read a list unnoticed.
            if !fb.points.is_empty() || !fb.abscissa_list.is_empty() {
                return Err("pkm-semaev: base=implicit takes the empty stub base".into());
            }
            let mut setup = BTreeMap::new();
            self.implicit_kummer = Some(ImplicitKummer::new(p, self.t, self.g, &mut setup)?);
            self.implicit_setup = setup;
            return self.finish_prepare(curve, 0);
        }
        self.implicit_kummer = None;
        self.implicit_setup.clear();
        primitive_two_power_root(p, self.t)
            .ok_or_else(|| format!("pkm-semaev: 2^{} does not divide p − 1", self.t))?;
        // The base must be this tower: every abscissa x has (x/g)^(2^t) = 1.
        let g = self.g % p;
        if g == 0 {
            return Err("pkm-semaev: g must be non-zero".into());
        }
        let ginv = crate::cryptanalysis::residual_walk::pow_mod(g, p - 2, p);
        for &x in &fb.abscissa_list {
            let mut y = mulm(x, ginv, p);
            for _ in 0..self.t {
                y = mulm(y, y, p);
            }
            check_mults += 1 + u64::from(self.t);
            if y != 1 {
                return Err(format!(
                    "pkm-semaev: abscissa {x} of the base is not in g·μ_(2^{}); the oracle runs on \
                     prime-kummer:t={},g={} only",
                    self.t, self.t, self.g
                ));
            }
        }
        self.finish_prepare(curve, check_mults)
    }

    fn setup_native(&self) -> BTreeMap<String, u64> {
        let mut m = BTreeMap::new();
        if self.setup_mults > 0 {
            m.insert("pkm_base_check_fp_mults_uncharged".into(), self.setup_mults);
        }
        m.extend(self.constructor_native.clone());
        m.extend(self.trace_setup.clone());
        m.extend(self.t0_setup.clone());
        m.extend(self.implicit_setup.clone());
        if let Some(f) = &self.fiber {
            m.insert("pkm_fiber_size".into(), f.size() as u64);
            m.insert("pkm_fiber_cofactor".into(), f.h);
            m.insert("pkm_fiber_complete".into(), u64::from(f.complete));
            m.insert("pkm_fiber_samples".into(), f.samples);
        }
        m
    }

    fn decompose(
        &mut self,
        ctx: &InstanceCtx<PrimeCurve>,
        fb: &FactorBase<PrimePoint>,
        ops: &mut GroupOps,
        counters: &mut OracleCounters,
        point: PrimePoint,
    ) -> Option<Vec<usize>> {
        self.native.entry("pkm_invalid_rows".into()).or_insert(0);
        if self.mode == PkmMode::Projective && self.m == 3 {
            self.native
                .entry("pkm_projective_affine_chart_hits".into())
                .or_insert(0);
            self.native
                .entry("pkm_projective_identity_chart_hits".into())
                .or_insert(0);
        }
        if !self.in_lift {
            self.shared_pts.clear();
            if let Some(ks) = self
                .fiber
                .as_ref()
                .filter(|f| f.size() > 1)
                .map(|f| f.points.clone())
            {
                if point.infinity {
                    return None;
                }
                if self.shared {
                    // One system for all the lifts: same lift list and
                    // charged additions as lifts=1, one F4 call per branch.
                    let mut tried_x: Vec<u64> = Vec::with_capacity(ks.len());
                    let mut pts = Vec::with_capacity(ks.len());
                    for (i, &k) in ks.iter().enumerate() {
                        let t = if i == 0 {
                            point
                        } else {
                            ctx.group.add(ops, point, k)
                        };
                        if t.infinity || tried_x.contains(&t.x) {
                            continue;
                        }
                        tried_x.push(t.x);
                        pts.push(t);
                    }
                    self.bump("pkm_shared_lifts", pts.len() as u64);
                    self.bump("pkm_shared_systems", 1);
                    self.shared_pts = pts;
                } else {
                    // The cofactor fiber of the target: every row is written over
                    // the projection [h]P and [h]K = O, so a decomposition of
                    // R + K is as good a relation as one of R (fiber.rs, `lifts`).
                    // A lift whose abscissa was already tried is skipped
                    // (x(R+K) = x(-R-K)); each addition is charged.
                    let mut tried_x: Vec<u64> = Vec::with_capacity(ks.len());
                    self.in_lift = true;
                    let mut found = None;
                    for (i, &k) in ks.iter().enumerate() {
                        let t = if i == 0 {
                            point
                        } else {
                            ctx.group.add(ops, point, k)
                        };
                        if t.infinity || tried_x.contains(&t.x) {
                            continue;
                        }
                        tried_x.push(t.x);
                        self.bump("pkm_lift_targets_tried", 1);
                        if let Some(idx) = self.decompose(ctx, fb, ops, counters, t) {
                            if i != 0 {
                                self.bump("pkm_lift_hits_nonidentity", 1);
                            }
                            found = Some(idx);
                            break;
                        }
                    }
                    self.in_lift = false;
                    return found;
                }
            }
        }
        if self.dataset_trace {
            self.dataset_artifact = None;
        }
        if point.infinity || self.prepared.is_none() {
            return None;
        }
        let curve = ctx.group;
        let mut x_r = point.x;
        if let Membership::T0Bits { q: Some(q), .. } = self.membership {
            // The target enters as its invariant: w_R = z_R + d/z_R, at the
            // quotient's abscissa w_R + s.  One inversion, counted.
            let Some(w_r) = q.w_of(point.x) else {
                return None; // R = T₀: no invariant
            };
            x_r = addm(w_r, q.s, curve.p);
            self.bump("pkm_t0_target_inversions", 1);
            self.bump(
                "pkm_t0_target_fp_mults_uncharged",
                t0_inversion_mults(curve.p) + 1,
            );
        }
        if self.dataset_trace {
            self.dataset_artifact = self.prepared_system_artifact();
            if let Some(snapshot) = &mut self.dataset_artifact {
                snapshot["target_x"] = serde_json::json!(x_r.to_string());
                snapshot["grid_extraction_attempted"] = serde_json::json!(false);
            }
        }
        if self.scan_prescreen {
            let started = Instant::now();
            let (scan_solutions, mults, lookups) = self.scan_solutions(curve, x_r);
            let wall_ns = started.elapsed().as_nanos() as u64;
            self.scan_prescreen_wall_ns = self.scan_prescreen_wall_ns.saturating_add(wall_ns);
            self.bump("pkm_scan_prescreen_calls", 1);
            self.bump("pkm_scan_prescreen_fp_mults", mults);
            self.bump("pkm_scan_prescreen_lookups", lookups);
            self.bump("pkm_scan_prescreen_wall_ns", wall_ns);
            if scan_solutions.is_empty() {
                self.bump("pkm_scan_prescreen_rejected", 1);
                return None;
            }
            self.bump("pkm_scan_prescreen_positive", 1);
        }
        let solutions = match self.engine {
            PkmEngine::ResGcd | PkmEngine::Scan => {
                let started = Instant::now();
                let (sols, mults) = if self.engine == PkmEngine::ResGcd {
                    UG_USE_NTT.with(|c| c.set(self.resgcd_ntt));
                    let out = self.resgcd(curve, x_r);
                    UG_USE_NTT.with(|c| c.set(false));
                    out
                } else {
                    self.scan(curve, x_r)
                };
                let wall_ns = started.elapsed().as_nanos() as u64;
                if self.crosscheck {
                    let (mut want, gm) = self.grid(curve, x_r, false);
                    self.bump("pkm_crosscheck_fp_mults", gm);
                    let mut got = sols.clone();
                    for s in want.iter_mut().chain(got.iter_mut()) {
                        s.sort_unstable();
                    }
                    want.sort();
                    got.sort();
                    if want != got {
                        self.bump("pkm_crosscheck_disagreements", 1);
                    }
                    self.bump("pkm_crosscheck_systems", 1);
                }
                let unit = if self.engine == PkmEngine::ResGcd {
                    "F_p multiplications (resultant-gcd)"
                } else {
                    "F_p multiplications (quadratic scan)"
                };
                let shape = self.shape.clone().unwrap_or_default();
                // Unlike the grid, these multiplications are the solver's
                // own count and are priced in the solver block, as F4's
                // multiply-adds are.
                let cost = SolverCost {
                    ops: mults,
                    op_unit: unit.into(),
                    wall_ns,
                    ..Default::default()
                };
                self.totals.op_unit = unit.into();
                self.totals.absorb(&shape, Some(&cost), false);
                if sols.is_empty() {
                    return None;
                }
                self.bump("pkm_consistent_systems", 1);
                sols
            }
            PkmEngine::Exhaustive => {
                let started = Instant::now();
                let (sols, mults) = self.grid(curve, x_r, false);
                if let Some(snapshot) = &mut self.dataset_artifact {
                    snapshot["grid_extraction_attempted"] = serde_json::json!(true);
                    snapshot["grid_root_x"] = serde_json::json!(sols
                        .iter()
                        .map(|xs| xs.iter().map(ToString::to_string).collect::<Vec<_>>())
                        .collect::<Vec<_>>());
                    snapshot["grid_fp_multiplies"] = serde_json::json!(mults);
                }
                self.bump("pkm_grid_fp_mults_uncharged", mults);
                let shape = self.shape.clone().unwrap_or_default();
                let cost = SolverCost {
                    ops: mults,
                    op_unit: "F_p multiplications (grid)".into(),
                    wall_ns: started.elapsed().as_nanos() as u64,
                    ..Default::default()
                };
                self.totals.op_unit = "F_p multiplications (grid)".into();
                // The grid's multiplications are already on the native
                // counter; the solver block carries calls and shape only.
                let cost = SolverCost { ops: 0, ..cost };
                self.totals.absorb(&shape, Some(&cost), false);
                if sols.is_empty() {
                    return None;
                }
                self.bump("pkm_consistent_systems", 1);
                sols
            }
            PkmEngine::Radix4WpFull | PkmEngine::Radix4Dp => {
                let x_sys = self.specialise_radix4(x_r);
                let r4_ring = self
                    .radix4_prepared
                    .as_ref()
                    .expect("radix4 prepared")
                    .ring
                    .clone();
                let mut opts = TowerF4Options::new(self.max_degree);
                if self.engine == PkmEngine::Radix4WpFull {
                    opts = opts.with_weights(TowerWeights::full_radix4(
                        self.m as usize,
                        (self.t / 2) as usize,
                    ));
                }
                if let Some(b) = self.budget {
                    opts = opts.with_budget(b);
                }
                if let Some(n) = self.max_nnz {
                    opts = opts.with_max_nnz(n);
                }
                if let Some(s) = self.stop_staircase {
                    opts = opts.stopping_below(s);
                }
                let rep = f4_radix(&x_sys, &r4_ring, &opts);
                let undecided = !rep.inconsistent
                    && rep.staircase_at_stop.is_none()
                    && (rep.timed_out || rep.oversize || rep.pairs_above_bound > 0);
                let mut extra = BTreeMap::new();
                extra.insert("max_cols_max".to_string(), rep.max_cols as u64);
                extra.insert("max_rows_max".to_string(), rep.max_rows as u64);
                extra.insert("max_nnz_max".to_string(), rep.max_nnz);
                extra.insert("steps".to_string(), rep.steps as u64);
                extra.insert("timed_out".to_string(), u64::from(rep.timed_out));
                extra.insert("oversize".to_string(), u64::from(rep.oversize));
                extra.insert(
                    "pairs_above_bound".to_string(),
                    rep.pairs_above_bound as u64,
                );
                extra.insert("refutations".to_string(), u64::from(rep.inconsistent));
                extra.insert(
                    "staircase_stops".to_string(),
                    u64::from(rep.staircase_at_stop.is_some()),
                );
                let cost = SolverCost {
                    ops: rep.muladds,
                    op_unit: "F_p multiply-adds (elimination only)".into(),
                    wall_ns: (rep.ms * 1e6) as u64,
                    degree_reached: Some(rep.degree_reached),
                    solving_degree: (!undecided).then_some(rep.solving_degree_max),
                    timed_out: rep.timed_out,
                    extra,
                    ..Default::default()
                };
                let shape = self.shape.clone().unwrap_or_default();
                self.totals.absorb(&shape, Some(&cost), undecided);
                if rep.inconsistent {
                    self.bump("pkm_radix4_refuted", 1);
                    if self.crosscheck {
                        let (sols, mults) = self.grid(curve, x_r, true);
                        self.bump("pkm_crosscheck_fp_mults", mults);
                        if !sols.is_empty() {
                            self.bump("pkm_crosscheck_disagreements", 1);
                        }
                    }
                    return None;
                }
                let sols = if self.use_descent_extraction() {
                    let ring2 = self.prepared.as_ref().expect("prepared").ring.clone();
                    let lifted_basis = self.lift_radix4_basis_to_tower(&ring2, &rep.basis);
                    let (sols, _, m_ext, dfs) = self.extract_solutions_from_basis(
                        curve,
                        None,
                        &ring2,
                        &lifted_basis,
                        &[],
                        x_r,
                        None,
                    );
                    self.bump("pkm_grid_fp_mults_uncharged", m_ext);
                    self.record_basis_dfs(dfs);
                    sols
                } else {
                    let (sols, mults) = self.grid(curve, x_r, false);
                    self.bump("pkm_grid_fp_mults_uncharged", mults);
                    sols
                };
                if undecided {
                    self.bump("pkm_undecided_systems", 1);
                } else if sols.is_empty() {
                    self.bump("pkm_consistent_without_grid_solution", 1);
                } else {
                    self.bump("pkm_consistent_systems", 1);
                }
                if sols.is_empty() {
                    return None;
                }
                sols
            }
            PkmEngine::JvReplay | PkmEngine::WiedemannXl => {
                let started = Instant::now();
                let sys = self.specialise_branch(None, x_r, None);
                let (nrows, ncols, n_vars, spec_rows, spec_mults) = {
                    let mp = self.macaulay_prepared.as_ref().expect("macaulay prepared");
                    let p = self.prepared.as_ref().expect("prepared").ring.p;
                    let (r, sm) = Self::eval_macaulay_rows(&mp.rows, x_r, p);
                    (mp.nrows, mp.ncols, mp.n_vars, r, sm)
                };
                self.bump("pkm_system_fp_mults_uncharged", spec_mults);
                let mut primary_ops = 0u64;
                let mut direct_sol: Option<Vec<Vec<u64>>> = None;
                let mut refuted = false;
                if self.engine == PkmEngine::JvReplay {
                    let jv_trace = self
                        .macaulay_prepared
                        .as_ref()
                        .and_then(|mp| mp.jv_trace.clone());
                    if let Some(tr) = jv_trace {
                        let prep_ref = self.prepared.as_ref().expect("prepared");
                        let rep = tr.replay_staircase_adaptive(&spec_rows, |w| {
                            self.verify_macaulay_witness(curve, prep_ref, &sys, w, x_r)
                                .is_some()
                        });
                        primary_ops = rep.counters.muls
                            + rep.counters.adds
                            + rep.counters.subs
                            + 32 * rep.counters.invs;
                        match rep.outcome {
                            JvReplayOutcome::Unsat => {
                                self.bump("pkm_jv_replay_refuted", 1);
                                refuted = true;
                            }
                            JvReplayOutcome::Sat { witness } => {
                                let prep_ref = self.prepared.as_ref().expect("prepared");
                                let xs = self
                                    .verify_macaulay_witness(curve, prep_ref, &sys, &witness, x_r)
                                    .expect("verified witness");
                                self.bump("pkm_jv_replay_sat_direct", 1);
                                direct_sol = Some(vec![xs]);
                            }
                            JvReplayOutcome::Indeterminate => {
                                self.bump("pkm_jv_replay_consistent_fallbacks", 1);
                            }
                        }
                    } else {
                        self.bump("pkm_jv_uncalibrated_fallbacks", 1);
                    }
                } else {
                    // Map JV column ordering `[hi..., vars..., ONE]` to Macaulay border
                    // ordering `[ONE, vars..., hi...]` in O(nnz).
                    let var_base = ncols - 1 - n_vars;
                    let border_rows: Vec<Vec<(usize, u64)>> = spec_rows
                        .iter()
                        .map(|r| {
                            r.iter()
                                .map(|&(c, v)| {
                                    let bc = if c == ncols - 1 {
                                        0
                                    } else if c >= var_base {
                                        1 + (c - var_base)
                                    } else {
                                        1 + n_vars + c
                                    };
                                    (bc, v)
                                })
                                .collect()
                        })
                        .collect();
                    let p = self.prepared.as_ref().expect("prepared").ring.p;
                    let mat = SparseMacaulayMatrix::from_rows(nrows, ncols, p, &border_rows);
                    let seed = 0x5749_4544_584C_0001u64 ^ x_r.wrapping_mul(0x9E37_79B9_7F4A_7C15);
                    let prep_ref = self.prepared.as_ref().expect("prepared");
                    let rep = solve_macaulay_border_wiedemann(&mat, n_vars, seed, 2, |w| {
                        self.verify_macaulay_witness(curve, prep_ref, &sys, w, x_r)
                            .is_some()
                    });
                    primary_ops = rep.counters.muls
                        + rep.counters.adds
                        + rep.counters.subs
                        + 32 * rep.counters.invs;
                    self.bump("pkm_wiedemann_xl_spmvs", rep.counters.spmvs);
                    match rep.outcome {
                        MacaulayBorderOutcome::Unsat {
                            certificate_verified: true,
                            ..
                        } => {
                            self.bump("pkm_wiedemann_xl_refuted", 1);
                            self.bump("pkm_wiedemann_xl_unit_certs_verified", 1);
                            refuted = true;
                        }
                        MacaulayBorderOutcome::Sat { witness, .. } => {
                            let prep_ref = self.prepared.as_ref().expect("prepared");
                            let xs = self
                                .verify_macaulay_witness(curve, prep_ref, &sys, &witness, x_r)
                                .expect("verified witness");
                            self.bump("pkm_wiedemann_xl_sat_direct", 1);
                            direct_sol = Some(vec![xs]);
                        }
                        _ => {
                            self.bump("pkm_wiedemann_xl_consistent_fallbacks", 1);
                        }
                    }
                }
                let unit = self.totals.op_unit.clone();
                let shape = self.shape.clone().unwrap_or_default();
                if refuted {
                    let mut extra = BTreeMap::new();
                    extra.insert("max_cols_max".to_string(), ncols as u64);
                    extra.insert("max_rows_max".to_string(), nrows as u64);
                    extra.insert("refutations".to_string(), 1);
                    let cost = SolverCost {
                        ops: primary_ops,
                        op_unit: unit,
                        wall_ns: started.elapsed().as_nanos() as u64,
                        extra,
                        ..Default::default()
                    };
                    self.totals.absorb(&shape, Some(&cost), false);
                    return None;
                }
                if let Some(sols) = direct_sol {
                    let mut extra = BTreeMap::new();
                    extra.insert("max_cols_max".to_string(), ncols as u64);
                    extra.insert("max_rows_max".to_string(), nrows as u64);
                    extra.insert("refutations".to_string(), 0);
                    let cost = SolverCost {
                        ops: primary_ops,
                        op_unit: unit,
                        wall_ns: started.elapsed().as_nanos() as u64,
                        extra,
                        ..Default::default()
                    };
                    self.totals.absorb(&shape, Some(&cost), false);
                    self.bump("pkm_consistent_systems", 1);
                    sols
                } else {
                    // Multi-root (`qdim >= 2`) consistent target or uncalibrated system:
                    // run exact `f4_tower` + algebraic descent and charge both stages.
                    let ring = self.prepared.as_ref().expect("prepared").ring.clone();
                    let opts = self.f4_options();
                    let rep = f4_tower(&sys, &ring, &opts);
                    let undecided = !rep.inconsistent
                        && rep.staircase_at_stop.is_none()
                        && (rep.timed_out || rep.oversize || rep.pairs_above_bound > 0);
                    let mut extra = BTreeMap::new();
                    extra.insert("max_cols_max".to_string(), ncols.max(rep.max_cols) as u64);
                    extra.insert("max_rows_max".to_string(), nrows.max(rep.max_rows) as u64);
                    extra.insert("refutations".to_string(), u64::from(rep.inconsistent));
                    let cost = SolverCost {
                        ops: primary_ops + rep.muladds,
                        op_unit: unit,
                        wall_ns: started.elapsed().as_nanos() as u64,
                        degree_reached: Some(rep.degree_reached),
                        solving_degree: (!undecided).then_some(rep.solving_degree_max),
                        timed_out: rep.timed_out,
                        extra,
                        ..Default::default()
                    };
                    self.totals.absorb(&shape, Some(&cost), undecided);
                    if rep.inconsistent {
                        return None;
                    }
                    let sols = if self.use_descent_extraction() {
                        let (sols, _, m_ext, dfs) = self.extract_solutions_from_basis(
                            curve,
                            None,
                            &ring,
                            &rep.basis,
                            &[],
                            x_r,
                            None,
                        );
                        self.bump("pkm_grid_fp_mults_uncharged", m_ext);
                        self.record_basis_dfs(dfs);
                        sols
                    } else {
                        let (sols, mults) = self.grid(curve, x_r, false);
                        self.bump("pkm_grid_fp_mults_uncharged", mults);
                        sols
                    };
                    if undecided {
                        self.bump("pkm_undecided_systems", 1);
                    } else if sols.is_empty() {
                        self.bump("pkm_consistent_without_grid_solution", 1);
                    } else {
                        self.bump("pkm_consistent_systems", 1);
                    }
                    if sols.is_empty() {
                        return None;
                    }
                    sols
                }
            }
            PkmEngine::F4 => {
                // The T0 quotient admits raw interval roots without base-curve
                // preimages. Parent-basis inheritance can falsely refute one
                // of those roots; the independent guess branches do not.
                if !self.trace
                    && self.inherit
                    && self.guess > 0
                    && self.weights == PkmWeights::Unit
                    && !self.dataset_trace
                    && !matches!(&self.membership, Membership::T0Bits { .. })
                {
                    let shared_roots: Vec<u64> = self.shared_pts.iter().map(|t| t.x).collect();
                    let roots = self.shared.then_some(&shared_roots[..]);
                    match self.run_inherited_guess_leaf(curve, fb, ops, counters, point, x_r, roots)
                    {
                        Ok(res) => return res,
                        Err((rep, undecided)) => {
                            if rep.inconsistent {
                                if self.crosscheck {
                                    let xs: Vec<u64> = if self.shared_pts.is_empty() {
                                        vec![x_r]
                                    } else {
                                        self.shared_pts.iter().map(|t| t.x).collect()
                                    };
                                    for x in xs {
                                        let (sols, mults) = self.grid(curve, x, true);
                                        self.bump("pkm_crosscheck_fp_mults", mults);
                                        if !sols.is_empty() {
                                            self.bump("pkm_crosscheck_disagreements", 1);
                                        }
                                    }
                                }
                                return None;
                            }
                            // Only reached when `self.descent == false`: fall back to legacy grid.
                            if !self.shared_pts.is_empty() {
                                return self.read_shared(ctx, fb, ops, counters, undecided, None);
                            }
                            let (sols, mults) = self.grid(curve, x_r, false);
                            self.bump("pkm_grid_fp_mults_uncharged", mults);
                            if undecided {
                                self.bump("pkm_undecided_systems", 1);
                            } else if sols.is_empty() {
                                self.bump("pkm_consistent_without_grid_solution", 1);
                            } else {
                                self.bump("pkm_consistent_systems", 1);
                            }
                            if sols.is_empty() {
                                return None;
                            }
                            sols
                        }
                    }
                } else {
                    let n_branches = self.branches.len().max(1);
                    let mut last = None;
                    let mut gathered_sols: Vec<Vec<u64>> = Vec::new();
                    let mut any_undecided = false;
                    for br in 0..n_branches {
                        let branch = (!self.branches.is_empty()).then_some(br);
                        let shared_roots: Vec<u64> = self.shared_pts.iter().map(|t| t.x).collect();
                        let roots = self.shared.then_some(&shared_roots[..]);
                        let sys = self.specialise_branch(branch, x_r, roots);
                        if let Some(snapshot) = &mut self.dataset_artifact {
                            snapshot["specialized_equations"] = serde_json::json!(sys
                                .iter()
                                .map(Self::polynomial_artifact)
                                .collect::<Vec<_>>());
                        }
                        let (ring, fixed_s0) = match branch {
                            Some(b) => (
                                self.branches[b].ring.clone(),
                                self.branches[b].fixed_s0_top.clone(),
                            ),
                            None => (
                                self.prepared.as_ref().expect("prepared").ring.clone(),
                                Vec::new(),
                            ),
                        };
                        let opts = self.f4_options_for_dropped(fixed_s0.len());
                        let mut extra_ops = 0u64;
                        let mut extra_ms = 0.0f64;
                        let mut rep = if self.trace {
                            let tr = self.traces.get(br).cloned().flatten();
                            match tr {
                                None => {
                                    self.bump("pkm_trace_untraced_branch_runs", 1);
                                    f4_tower(&sys, &ring, &opts)
                                }
                                Some(tr) => {
                                    let mut ropts = opts.clone();
                                    ropts.replay = Some(tr);
                                    let r = f4_tower(&sys, &ring, &ropts);
                                    self.bump("pkm_trace_replays", 1);
                                    self.bump("pkm_trace_replay_muladds", r.muladds);
                                    if r.inconsistent {
                                        self.bump("pkm_trace_refuted", 1);
                                        r
                                    } else {
                                        let why = r
                                            .replay_failure
                                            .unwrap_or("no refutation")
                                            .replace(' ', "_");
                                        self.bump(&format!("pkm_trace_failure_{why}"), 1);
                                        if let Some((s, g, w)) = r.replay_mismatch {
                                            self.bump(
                                                &format!(
                                                    "pkm_trace_mismatch_step{s}_got{g}_want{w}"
                                                ),
                                                1,
                                            );
                                        }
                                        let plain = f4_tower(&sys, &ring, &opts);
                                        self.bump("pkm_trace_fallbacks", 1);
                                        self.bump(
                                            "pkm_trace_fallback_plain_muladds",
                                            plain.muladds,
                                        );
                                        extra_ops = r.muladds;
                                        extra_ms = r.ms;
                                        plain
                                    }
                                }
                            }
                        } else {
                            f4_tower(&sys, &ring, &opts)
                        };
                        let undecided = !rep.inconsistent
                            && rep.staircase_at_stop.is_none()
                            && (rep.timed_out || rep.oversize || rep.pairs_above_bound > 0);
                        if self.progress {
                            report_oracle_phase("f4_returned", &rep);
                        }
                        if let Some(snapshot) = &mut self.dataset_artifact {
                            if undecided {
                                snapshot["f4_basis"] = serde_json::json!([]);
                                snapshot["f4_basis_omitted"] = serde_json::json!(true);
                            } else {
                                snapshot["f4_basis"] = serde_json::json!(rep
                                    .basis
                                    .iter()
                                    .map(Self::polynomial_artifact)
                                    .collect::<Vec<_>>());
                            }
                            let full_debug = (!undecided).then(|| format!("{rep:#?}"));
                            snapshot["f4_report"] = serde_json::json!({"inconsistent":rep.inconsistent,
                                "timed_out":rep.timed_out,"oversize":rep.oversize,"degree_reached":rep.degree_reached,
                                "observed_productive_degree_max":rep.solving_degree_max,"pairs_above_bound":rep.pairs_above_bound,
                                "elimination_fp_muladds":rep.muladds,"max_rows":rep.max_rows,"max_cols":rep.max_cols,
                                "max_nnz":rep.max_nnz,"critical_pairs_reduced":rep.critical_pairs_reduced,
                                "tower_pairs_reduced":rep.tower_pairs_reduced,"pairs_product_skipped":rep.pairs_product_skipped,
                                "pairs_chain_skipped":rep.pairs_chain_skipped,"reducer_rows":rep.reducer_rows,
                                "stopped_step":&rep.stopped_step,
                                "full_exposed_native_report_debug":full_debug});
                        }
                        if self.progress {
                            report_oracle_phase("snapshot_done", &rep);
                        }
                        let mut extra = BTreeMap::new();
                        extra.insert("max_cols_max".to_string(), rep.max_cols as u64);
                        extra.insert("max_rows_max".to_string(), rep.max_rows as u64);
                        extra.insert("max_nnz_max".to_string(), rep.max_nnz);
                        extra.insert("steps".to_string(), rep.steps as u64);
                        extra.insert("timed_out".to_string(), u64::from(rep.timed_out));
                        extra.insert("oversize".to_string(), u64::from(rep.oversize));
                        extra.insert(
                            "pairs_above_bound".to_string(),
                            rep.pairs_above_bound as u64,
                        );
                        extra.insert("refutations".to_string(), u64::from(rep.inconsistent));
                        extra.insert(
                            "staircase_stops".to_string(),
                            u64::from(rep.staircase_at_stop.is_some()),
                        );
                        let cost = SolverCost {
                            ops: rep.muladds + extra_ops,
                            op_unit: "F_p multiply-adds (elimination only)".into(),
                            wall_ns: ((rep.ms + extra_ms) * 1e6) as u64,
                            peak_bytes: 0,
                            degree_reached: Some(rep.degree_reached),
                            solving_degree: (!undecided).then_some(rep.solving_degree_max),
                            timed_out: rep.timed_out,
                            extra,
                            ..Default::default()
                        };
                        let shape = self.shape.clone().unwrap_or_default();
                        self.totals.absorb(&shape, Some(&cost), undecided);
                        if branch.is_some() {
                            self.bump("pkm_guess_branches_solved", 1);
                        }
                        if rep.inconsistent {
                            last = Some((rep, ring, fixed_s0, branch, undecided));
                            continue;
                        }
                        if self.weights != PkmWeights::Unit {
                            rep.basis = Self::rekey_basis_to_unit(ring.p, &rep.basis);
                        }
                        any_undecided |= undecided;
                        if !self.use_descent_extraction() || !self.shared_pts.is_empty() {
                            if self.descent && self.prefer_grid_extraction() {
                                self.bump("pkm_descent_deferred_to_grid", 1);
                            }
                            last = Some((rep, ring, fixed_s0, branch, undecided));
                            break;
                        }
                        let (br_sols, _, m_ext, dfs) = self.extract_solutions_from_basis(
                            curve, branch, &ring, &rep.basis, &fixed_s0, x_r, None,
                        );
                        self.bump("pkm_grid_fp_mults_uncharged", m_ext);
                        self.record_basis_dfs(dfs);
                        // Check if any extracted tuple on this branch lifts to `fb` before stopping
                        // multi-branch search (so an accidental twist root on branch 0 never masks
                        // a curve solution on a later branch!).
                        let branch_has_carrier = br_sols.iter().any(|xs| match &self.membership {
                            Membership::T0Bits { q: Some(q), .. } => xs
                                .iter()
                                .all(|&xw| self.t0_map.contains_key(&subm(xw, q.s, curve.p))),
                            _ if self.implicit => self
                                .implicit_kummer
                                .as_ref()
                                .is_some_and(|k| xs.iter().all(|&x| k.carries(curve, x))),
                            _ => xs.iter().all(|x| fb.x_index.contains_key(x)),
                        });
                        gathered_sols.extend(br_sols);
                        last = Some((rep, ring, fixed_s0, branch, undecided));
                        if branch.is_none() || branch_has_carrier {
                            break;
                        }
                    }
                    let (rep, ring, fixed_s0, branch, undecided) =
                        last.expect("at least one branch");
                    if rep.inconsistent && gathered_sols.is_empty() {
                        if self.crosscheck {
                            let xs: Vec<u64> = if self.shared_pts.is_empty() {
                                vec![x_r]
                            } else {
                                self.shared_pts.iter().map(|t| t.x).collect()
                            };
                            for x in xs {
                                let (sols, mults) = self.grid(curve, x, true);
                                self.bump("pkm_crosscheck_fp_mults", mults);
                                if !sols.is_empty() {
                                    self.bump("pkm_crosscheck_disagreements", 1);
                                }
                            }
                        }
                        return None;
                    }
                    if !self.shared_pts.is_empty() {
                        return self.read_shared(
                            ctx,
                            fb,
                            ops,
                            counters,
                            undecided,
                            Some((branch, &ring, &rep.basis, &fixed_s0)),
                        );
                    }
                    let sols = if self.use_descent_extraction() {
                        let root_v_rank = &self.prepared.as_ref().expect("prepared").v_rank;
                        gathered_sols.sort_by(|u, w| {
                            let ku: Vec<u32> = u
                                .iter()
                                .map(|x| root_v_rank.get(x).unwrap_or(u32::MAX))
                                .collect();
                            let kw: Vec<u32> = w
                                .iter()
                                .map(|x| root_v_rank.get(x).unwrap_or(u32::MAX))
                                .collect();
                            ku.cmp(&kw)
                        });
                        gathered_sols.dedup();
                        if let Some(snapshot) = &mut self.dataset_artifact {
                            snapshot["grid_extraction_attempted"] = serde_json::json!(true);
                            snapshot["grid_root_x"] = serde_json::json!(gathered_sols
                                .iter()
                                .map(|xs| xs.iter().map(ToString::to_string).collect::<Vec<_>>())
                                .collect::<Vec<_>>());
                            snapshot["grid_fp_multiplies"] = serde_json::json!(self
                                .native
                                .get("pkm_grid_fp_mults_uncharged")
                                .copied()
                                .unwrap_or(0));
                        }
                        gathered_sols
                    } else {
                        // `descent=0`, or adaptive tiny-`|V|^m` deferral to grid.
                        let (sols, mults) = self.grid(curve, x_r, false);
                        if let Some(snapshot) = &mut self.dataset_artifact {
                            snapshot["grid_extraction_attempted"] = serde_json::json!(true);
                            snapshot["grid_root_x"] = serde_json::json!(sols
                                .iter()
                                .map(|xs| xs.iter().map(ToString::to_string).collect::<Vec<_>>())
                                .collect::<Vec<_>>());
                            snapshot["grid_fp_multiplies"] = serde_json::json!(mults);
                        }
                        self.bump("pkm_grid_fp_mults_uncharged", mults);
                        sols
                    };
                    if any_undecided {
                        self.bump("pkm_undecided_systems", 1);
                    } else if sols.is_empty() {
                        self.bump("pkm_consistent_without_grid_solution", 1);
                    } else {
                        self.bump("pkm_consistent_systems", 1);
                    }
                    if sols.is_empty() {
                        return None;
                    }
                    sols
                }
            }
        };
        if let Some(snapshot) = &mut self.dataset_artifact {
            snapshot["grid_root_x"] = serde_json::json!(solutions
                .iter()
                .map(|xs| xs.iter().map(ToString::to_string).collect::<Vec<_>>())
                .collect::<Vec<_>>());
        }
        // Lift: every abscissa on the curve, then the signs that sum to R,
        // each try re-added on the counted ledger.
        for xs in &solutions {
            if let Membership::T0Bits { q: Some(q), .. } = self.membership {
                if let Some(idx) = self.t0_lift(curve, fb, ops, &q, xs, point) {
                    if self.engine == PkmEngine::F4 && self.use_descent_extraction() {
                        self.bump("pkm_basis_dfs_verified_tuples", 1);
                    }
                    return Some(idx);
                }
                counters.lift_failures += 1;
                continue;
            }
            if self.implicit {
                if let Some((pts, labels)) = self.implicit_lift(curve, ops, xs, point) {
                    self.bump("pkm_basis_dfs_verified_tuples", 1);
                    self.record_projective_chart_points(curve, &pts);
                    return Some(labels);
                }
                counters.lift_failures += 1;
                continue;
            }
            if xs.iter().all(|x| fb.x_index.contains_key(x)) {
                if let Some(idx) = lift_abscissae(curve, fb, ops, xs, point) {
                    if self.engine == PkmEngine::F4 && self.use_descent_extraction() {
                        self.bump("pkm_basis_dfs_verified_tuples", 1);
                    }
                    self.record_projective_chart(curve, fb, &idx);
                    return Some(idx);
                }
            }
            counters.lift_failures += 1;
        }
        counters.unliftable_systems += 1;
        None
    }

    fn relation_counters(&self) -> BTreeMap<String, u64> {
        let mut m = self.native.clone();
        if let Some(k) = &self.implicit_kummer {
            for (key, v) in k.counters() {
                m.insert(key.into(), v);
            }
        }
        m
    }

    fn last_system(&self) -> Option<SystemShape> {
        self.shape.clone()
    }

    fn solver_totals(&self) -> Option<SolverTotals> {
        let mut totals = self.totals.clone();
        if self.scan_prescreen {
            // Rejected targets never enter F4, so their scan time is not part
            // of any per-call F4 report. Add every prescreen here; the custom
            // unit deliberately has no pinned count conversion and is priced
            // from this whole solver wall.
            totals.wall_ns = totals.wall_ns.saturating_add(self.scan_prescreen_wall_ns);
        }
        Some(totals)
    }
}

/// Every point of the curve that is a sum of `m` base points (with
/// repetition, either sign), by enumeration: the exact count behind the
/// hit rate `N_m / r` the experiment checks.  Group operations are
/// charged to `ops`.
pub fn decomposable_points(
    curve: &PrimeCurve,
    fb: &FactorBase<PrimePoint>,
    m: u32,
    ops: &mut GroupOps,
) -> HashSet<u64> {
    let mut level: HashSet<u64> = HashSet::new();
    let mut pts: Vec<PrimePoint> = vec![curve.identity()];
    for _ in 0..m {
        let mut next = Vec::new();
        let mut seen = HashSet::new();
        for &acc in &pts {
            for &q in &fb.points {
                let s = curve.add(ops, acc, q);
                if seen.insert(curve.key(&s)) {
                    next.push(s);
                }
            }
        }
        pts = next;
        level = seen;
    }
    level
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_boundary::PrimeInstance;
    use crate::cryptanalysis::ic_framework::prime_tower::PrimeKummerBase;
    use crate::cryptanalysis::ic_framework::stages::FactorBaseBuilder;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn quadratic_extraction_matches_every_small_smooth_curve() {
        for p in [5u64, 7, 11] {
            for a in 0..p {
                for b in 0..p {
                    if (4 * a * a * a + 27 * b * b).is_multiple_of(p) {
                        continue;
                    }
                    let curve = PrimeCurve { p, a, b };
                    for x1 in 0..p {
                        for x3 in 0..p {
                            let want: Vec<_> = (0..p)
                                .filter(|&x2| eval_s3_u64(x1, x2, x3, a, b, p) == 0)
                                .collect();
                            let got =
                                PkmSemaevOracle::solve_s3_for_middle(&curve, a, b, x1, x3, &mut 0);
                            assert_eq!(got, want, "p={p} a={a} b={b} x1={x1} x3={x3}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn quadratic_extraction_charges_failed_roots_without_inversion() {
        let curve = PrimeCurve { p: 11, a: 1, b: 1 };
        let mut checked = 0;
        for x1 in 0..curve.p {
            for x3 in 0..curve.p {
                if x1 == x3 {
                    continue;
                }
                let want: Vec<_> = (0..curve.p)
                    .filter(|&x2| eval_s3_u64(x1, x2, x3, curve.a, curve.b, curve.p) == 0)
                    .collect();
                if !want.is_empty() {
                    continue;
                }
                let mut muls = 0;
                assert!(PkmSemaevOracle::solve_s3_for_middle(
                    &curve, curve.a, curve.b, x1, x3, &mut muls
                )
                .is_empty());
                // Five coefficient products, two discriminant products,
                // four products for n^3 and one verification square.
                assert_eq!(muls, 12);
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    /// Karatsuba equals schoolbook, over a tiny prime where the top
    /// coefficients of `(a0 + a1)(b0 + b1)` cancel often (the t = 11
    /// resgcd disagreements came from a cancelled `z1` leaving `z0`/`z2`
    /// overhang unsubtracted), on balanced and unbalanced lengths.
    /// Newton division equals classical division, and the half-GCD
    /// satisfies its degree postcondition and returns classical Euclid's
    /// monic gcd, on random and planted-common-factor inputs over tiny and
    /// 16-bit primes (degenerate remainder sequences are common for p = 3).
    /// The multi-prime NTT product equals schoolbook (two primes for a
    /// 16-bit p, three for a 31-bit p), the transform-sharing matrix steps
    /// equal their Karatsuba forms, and the half-GCD on NTT returns
    /// classical Euclid's gcd.
    /// The dispatch cost models match the counted multiplications: the NTT
    /// model exactly (any lengths, single products and the matrix shapes),
    /// the Karatsuba model as an upper bound within 1 %.
    #[test]
    fn ntt_and_karatsuba_cost_models_match_counts() {
        let mut rng = StdRng::seed_from_u64(4242);
        for p in [65_521u64, 2_147_483_647] {
            for _ in 0..40 {
                let (la, lb) = (rng.gen_range(1..3000usize), rng.gen_range(1..3000usize));
                let a: Vec<u64> = (0..la).map(|_| rng.gen_range(1..p)).collect();
                let b: Vec<u64> = (0..lb).map(|_| rng.gen_range(1..p)).collect();
                let mut kar = 0u64;
                ug_karatsuba(&a, &b, p, &mut kar);
                // a0 + a1 sums can vanish mod p and the schoolbook base skips
                // zero coefficients, so the count may fall slightly short.
                let model = ug_kar_cost(la, lb);
                assert!(
                    kar <= model && model - kar <= model / 100,
                    "karatsuba model {la} x {lb}: {model} vs {kar}"
                );
                let mut ntt = 0u64;
                ug_mul_ntt(&a, &b, p, &mut ntt);
                assert_eq!(
                    ug_ntt_sums_cost(&[vec![(0, 1)]], &[la, lb], p),
                    ntt,
                    "ntt model {la} x {lb}"
                );
            }
            // 2x2 matrix product shape, with one zero entry.
            let lens = [700usize, 0, 300, 650, 512, 513, 1, 1000];
            let polys: Vec<Vec<u64>> = lens
                .iter()
                .map(|&l| (0..l).map(|_| rng.gen_range(1..p)).collect())
                .collect();
            let refs: Vec<&[u64]> = polys.iter().map(|v| v.as_slice()).collect();
            let terms = [
                vec![(0, 4), (1, 6)],
                vec![(0, 5), (1, 7)],
                vec![(2, 4), (3, 6)],
                vec![(2, 5), (3, 7)],
            ];
            let mut got = 0u64;
            ug_ntt_sums(&terms, &refs, p, &mut got);
            assert_eq!(
                ug_ntt_sums_cost(&terms, &lens, p),
                got,
                "ntt matrix model p = {p}"
            );
        }
    }

    #[test]
    fn ntt_products_and_ntt_half_gcd_match_classical() {
        let mut rng = StdRng::seed_from_u64(1201);
        let rand_poly = |rng: &mut StdRng, len: usize, p: u64| -> Vec<u64> {
            let mut v: Vec<u64> = (0..len).map(|_| rng.gen_range(0..p)).collect();
            *v.last_mut().unwrap() = 1 + rng.gen_range(0..p - 1);
            v
        };
        for p in [3u64, 65_521, 1_000_003, 2_147_483_647] {
            for _ in 0..12 {
                let (la, lb) = (rng.gen_range(1..2500usize), rng.gen_range(1..2500usize));
                let a = rand_poly(&mut rng, la, p);
                let b = rand_poly(&mut rng, lb, p);
                let mut want = ug_school(&a, &b, p, &mut 0);
                ug_trim(&mut want);
                assert_eq!(
                    ug_mul_ntt(&a, &b, p, &mut 0),
                    want,
                    "ntt p = {p}, {la} x {lb}"
                );
            }
        }
        UG_USE_NTT.with(|c| c.set(true));
        for p in [5u64, 65_521] {
            for round in 0..24 {
                let lg = rng.gen_range(1..400usize);
                let mut g = rand_poly(&mut rng, lg, p);
                *g.last_mut().unwrap() = 1;
                let (lu, lv) = (rng.gen_range(300..2500usize), rng.gen_range(1..3000usize));
                let mut u = rand_poly(&mut rng, lu, p);
                *u.last_mut().unwrap() = 1;
                let v = rand_poly(&mut rng, lv, p);
                let fa = ug_mul(&g, &u, p, &mut 0);
                let fb = ug_mul(&g, &v, p, &mut 0);
                UG_USE_NTT.with(|c| c.set(false));
                let want = ug_gcd_monic(fa.clone(), fb.clone(), p, &mut 0);
                UG_USE_NTT.with(|c| c.set(true));
                assert_eq!(
                    ug_gcd_half(fa, fb, p, &mut 0),
                    want,
                    "ntt half-gcd p = {p}, round {round}"
                );
            }
        }
        UG_USE_NTT.with(|c| c.set(false));
    }

    #[test]
    fn half_gcd_and_fast_division_match_classical() {
        let mut rng = StdRng::seed_from_u64(97);
        let rand_poly = |rng: &mut StdRng, len: usize, p: u64, monic: bool| -> Vec<u64> {
            let mut v: Vec<u64> = (0..len).map(|_| rng.gen_range(0..p)).collect();
            if monic || v.last() == Some(&0) {
                *v.last_mut().unwrap() = if monic {
                    1
                } else {
                    1 + rng.gen_range(0..p - 1)
                };
            }
            v
        };
        for p in [3u64, 5, 7, 65_521] {
            for round in 0..160 {
                // Division.
                let lb = rng.gen_range(1..300usize);
                let la = lb + rng.gen_range(0..400usize);
                let a = rand_poly(&mut rng, la, p, false);
                let b = rand_poly(&mut rng, lb, p, false);
                let (q1, r1) = ug_divmod_classical(&a, &b, p, &mut 0);
                let (q2, r2) = ug_divmod(&a, &b, p, &mut 0);
                assert_eq!((&q1, &r1), (&q2, &r2), "divmod p = {p}, {la}/{lb}");
                // Half-GCD postcondition on a pair of decreasing degrees.
                let (x, y) = if ug_deg(&a) > ug_deg(&r1) {
                    (a.clone(), r1.clone())
                } else {
                    continue;
                };
                let mat = ug_hgcd(&x, &y, p, &mut 0);
                let (c, d) = ug_mat_apply(&mat, &x, &y, p, &mut 0);
                let m = (ug_deg(&x) + 1) / 2;
                assert!(
                    ug_deg(&c) >= m && ug_deg(&d) < m,
                    "hgcd postcondition p = {p}, deg {}",
                    ug_deg(&x)
                );
                // gcd with a planted common factor.
                let lg = if round % 3 == 0 {
                    1
                } else {
                    rng.gen_range(1..120usize)
                };
                let g = rand_poly(&mut rng, lg, p, true);
                let (lu, lv) = (rng.gen_range(2..500usize), rng.gen_range(1..700usize));
                let u = rand_poly(&mut rng, lu, p, true);
                let v = rand_poly(&mut rng, lv, p, false);
                let fa = ug_mul(&g, &u, p, &mut 0);
                let fb = ug_mul(&g, &v, p, &mut 0);
                let want = ug_gcd_monic(fa.clone(), fb.clone(), p, &mut 0);
                let got = ug_gcd_half(fa, fb, p, &mut 0);
                assert_eq!(got, want, "gcd p = {p}, round {round}");
            }
        }
    }

    #[test]
    fn karatsuba_matches_schoolbook_under_cancellation() {
        let mut rng = StdRng::seed_from_u64(11);
        for p in [3u64, 5, 7, 65_521] {
            for _ in 0..400 {
                let la = rng.gen_range(1..200usize);
                let lb = rng.gen_range(1..200usize);
                let mut a: Vec<u64> = (0..la).map(|_| rng.gen_range(0..p)).collect();
                let mut b: Vec<u64> = (0..lb).map(|_| rng.gen_range(0..p)).collect();
                *a.last_mut().unwrap() = 1;
                *b.last_mut().unwrap() = 1;
                let mut want = ug_school(&a, &b, p, &mut 0);
                ug_trim(&mut want);
                let got = ug_karatsuba(&a, &b, p, &mut 0);
                assert_eq!(got, want, "p = {p}, lengths {la} × {lb}");
            }
        }
    }

    /// A 24-bit prime-order curve `y² = x³ − 3x + b` with `2^7 | p − 1`
    /// (curve e3-c2 of experiment E3, from
    /// `a_minus_3_prime_order_curves 24 4 20261019 6`).  Its `t = 3` tower
    /// carries 5 abscissae, so F4 runs on 10 variables in tens of
    /// milliseconds.
    fn instance() -> PrimeInstance {
        let p = 13_040_257u64;
        PrimeInstance {
            name: "e3-c2".into(),
            curve: PrimeCurve {
                p,
                a: p - 3,
                b: 1_901_252,
            },
            group_order: 13_043_059,
            r: 13_043_059,
            cofactor: 1,
            generator: (0, 6_024_490),

            representation: None,
        }
    }

    fn ctx(inst: &PrimeInstance) -> InstanceCtx<'_, PrimeCurve> {
        InstanceCtx {
            group: &inst.curve,
            generator: inst.generator_point(),
            target: inst.generator_point(),
            r: inst.r,
            cofactor: 1,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        }
    }

    fn base(inst: &PrimeInstance, t: u32) -> FactorBase<PrimePoint> {
        let b = PrimeKummerBase { instance: inst };
        let mut params = Params::default();
        params.set("t", t.to_string());
        b.build(&ctx(inst), &params, &mut GroupOps::default())
            .expect("kummer base")
    }

    fn oracle(
        inst: &PrimeInstance,
        fb: &FactorBase<PrimePoint>,
        m: u32,
        t: u32,
        spec: &str,
    ) -> PkmSemaevOracle {
        let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
        let mut o = PkmSemaevOracle::new(m, t, 1);
        o.prepare(&ctx(inst), fb, &params, &mut GroupOps::default())
            .expect("prepare");
        o
    }

    #[test]
    fn unsupported_retained_options_fail_closed() {
        for option in ["charts=all", "layout=levels"] {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:m=4,{option}")).unwrap();
            let mut oracle = PkmSemaevOracle::new(4, 2, 1);
            assert!(oracle
                .read_params(&params)
                .unwrap_err()
                .contains("not implemented"));
        }
        let (_, params) = Params::parse_spec("pkm-semaev:m=3,mode=projective").unwrap();
        let mut oracle = PkmSemaevOracle::new(3, 2, 1);
        assert!(oracle.read_params(&params).is_ok());
        for spec in [
            "m=3,mode=projective,tree=balanced",
            "m=5,mode=projective,tree=balanced",
            "m=4,mode=projective,tree=left",
            "m=4,mode=projective,pair_lift=1",
            "m=4,mode=projective,tree=balanced,pair_lift=2",
        ] {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut oracle = PkmSemaevOracle::new(
                if spec.starts_with("m=3") {
                    3
                } else if spec.starts_with("m=5") {
                    5
                } else {
                    4
                },
                2,
                1,
            );
            assert!(oracle.read_params(&params).is_err(), "{spec}");
        }
        for spec in [
            "m=2,engine=scan,prescreen=scan",
            "m=3,prescreen=scan",
            "m=2,prescreen=other",
            "m=2,prescreen=scan,lifts=1",
        ] {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut oracle =
                PkmSemaevOracle::new(if spec.starts_with("m=3") { 3 } else { 2 }, 2, 1);
            assert!(oracle.read_params(&params).is_err(), "{spec}");
        }
    }

    #[test]
    fn affine_balanced_m4_finite_witness_and_pairlift_rejected() {
        let inst = instance();
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        let g = fb.points[0];
        let q = fb
            .points
            .iter()
            .copied()
            .find(|pt| pt.x != g.x)
            .expect("two distinct base abscissae");
        let sum = curve.add(&mut GroupOps::default(), g, q);
        let target = curve.add(&mut GroupOps::default(), sum, sum);
        assert!(!sum.infinity && !target.infinity);

        let (_, params) = Params::parse_spec("pkm-semaev:m=4,mode=chain,tree=balanced").unwrap();
        let mut oracle = PkmSemaevOracle::new(4, 3, 1);
        oracle.read_params(&params).unwrap();
        let prepared = oracle.build_system_fixed(curve, None, None);
        assert_eq!(prepared.ring.n_free, 2);
        assert_eq!(prepared.eqs.len(), 3);

        let n = 6;
        let leaves = [g.x, q.x, g.x, q.x].map(|x| Pol::constant(n, x, curve.p));
        let target_x = Pol::constant(n, target.x, curve.p);
        let equations = affine_s3_balanced_m4(&leaves, &target_x, 4, curve.a, curve.b, curve.p);
        let evaluate = |f: &Pol, values: &[u64; 6]| {
            f.terms.iter().fold(0, |acc, (exponents, coefficient)| {
                let term = exponents
                    .iter()
                    .zip(values)
                    .fold(*coefficient, |v, (e, x)| {
                        mulm(
                            v,
                            crate::cryptanalysis::residual_walk::pow_mod(*x, *e as u64, curve.p),
                            curve.p,
                        )
                    });
                addm(acc, term, curve.p)
            })
        };
        assert!(equations
            .iter()
            .all(|f| evaluate(f, &[g.x, q.x, g.x, q.x, sum.x, sum.x]) == 0));

        let (_, invalid) =
            Params::parse_spec("pkm-semaev:m=4,mode=chain,tree=balanced,pair_lift=1").unwrap();
        let mut oracle = PkmSemaevOracle::new(4, 3, 1);
        assert!(oracle.read_params(&invalid).is_err());
    }

    #[test]
    fn balanced_projective_m4_identity_charts_are_normalized() {
        let inst = instance();
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        let g = fb.points[0];
        let q = fb
            .points
            .iter()
            .copied()
            .find(|pt| pt.x != g.x)
            .expect("two distinct base abscissae");
        let target = curve.add(&mut GroupOps::default(), q, q);
        assert!(!target.infinity);

        let (_, params) =
            Params::parse_spec("pkm-semaev:m=4,mode=projective,tree=balanced").unwrap();
        let mut oracle = PkmSemaevOracle::new(4, 3, 1);
        oracle.read_params(&params).unwrap();
        let prepared = oracle.build_system_fixed(curve, None, None);
        assert_eq!(prepared.ring.n_tower(), 4 * 3 + 2);
        assert_eq!(prepared.ring.n_free, 2);
        assert_eq!(prepared.eqs.len(), 5);

        let n = 4;
        let one = Pol::constant(n, 1, curve.p);
        let leaves = [g.x, g.x, q.x, q.x].map(|x| (Pol::constant(n, x, curve.p), one.clone()));
        let target_x = Pol::constant(n, target.x, curve.p);
        let equations =
            projective_s3_balanced_m4(&leaves, (&target_x, &one), 0, 2, curve.a, curve.b, curve.p);
        let evaluate = |f: &Pol, values: &[u64; 4]| {
            f.terms.iter().fold(0, |acc, (exponents, coefficient)| {
                let term = exponents
                    .iter()
                    .zip(values)
                    .fold(*coefficient, |v, (e, x)| {
                        mulm(
                            v,
                            crate::cryptanalysis::residual_walk::pow_mod(*x, *e as u64, curve.p),
                            curve.p,
                        )
                    });
                addm(acc, term, curve.p)
            })
        };
        // g + (-g) + q + q = 2q. The first pair uses the identity chart;
        // the second pair is finite at x(2q).
        let witness = [0, 1, 1, target.x]; // [z0,z1,u0,u1]
        assert!(equations.iter().all(|f| evaluate(f, &witness) == 0));
        let invalid_first = [0, 1, 0, target.x];
        assert_ne!(evaluate(&equations[3], &invalid_first), 0);
        let invalid_second = [0, 0, 1, 0];
        assert_ne!(evaluate(&equations[4], &invalid_second), 0);
        // If both pairs cancel, their sum is identity, not a finite target.
        let both_identity = [0, 0, 1, 1];
        assert_eq!(evaluate(&equations[0], &both_identity), 0);
        assert_eq!(evaluate(&equations[1], &both_identity), 0);
        assert_ne!(evaluate(&equations[2], &both_identity), 0);
    }

    #[test]
    fn projective_pairlift_m4_quartic_links_preserve_identity_chart() {
        let inst = instance();
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        let g = fb.points[0];
        let q = fb
            .points
            .iter()
            .copied()
            .find(|pt| pt.x != g.x)
            .expect("two distinct base abscissae");
        let target = curve.add(&mut GroupOps::default(), q, q);
        assert!(!target.infinity);

        let (_, params) =
            Params::parse_spec("pkm-semaev:m=4,mode=projective,tree=balanced,pair_lift=1").unwrap();
        let mut oracle = PkmSemaevOracle::new(4, 3, 1);
        oracle.read_params(&params).unwrap();
        let prepared = oracle.build_system_fixed(curve, None, None);
        assert_eq!(prepared.ring.n_tower(), 14);
        assert_eq!(prepared.ring.n_free, 4);
        assert_eq!(prepared.eqs.len(), 7);
        assert!(prepared.degrees.iter().all(|&d| d <= 4));

        let n = 6;
        let one = Pol::constant(n, 1, curve.p);
        let leaves = [g.x, g.x, q.x, q.x].map(|x| Pol::constant(n, x, curve.p));
        let target_x = Pol::constant(n, target.x, curve.p);
        let equations = projective_s3_balanced_pairlift_m4(
            &leaves,
            (&target_x, &one),
            0,
            2,
            PairOrder::UuQq,
            curve.a,
            curve.b,
            curve.p,
        );
        let evaluate = |f: &Pol, values: &[u64; 6]| {
            f.terms.iter().fold(0, |acc, (exponents, coefficient)| {
                let term = exponents
                    .iter()
                    .zip(values)
                    .fold(*coefficient, |v, (e, x)| {
                        let power =
                            crate::cryptanalysis::residual_walk::pow_mod(*x, *e as u64, curve.p);
                        mulm(v, power, curve.p)
                    });
                addm(acc, term, curve.p)
            })
        };
        // Variable order: z0,z1,u0,u1,q0,q1.
        let witness = [
            0,
            1,
            1,
            target.x,
            mulm(g.x, g.x, curve.p),
            mulm(q.x, q.x, curve.p),
        ];
        assert!(equations.iter().all(|f| evaluate(f, &witness) == 0));
        let mut invalid = witness;
        invalid[2] = 0;
        assert_ne!(evaluate(&equations[3], &invalid), 0);
        let mut both_identity = witness;
        both_identity[1] = 0;
        both_identity[3] = 1;
        assert_ne!(evaluate(&equations[2], &both_identity), 0);

        let sum = curve.add(&mut GroupOps::default(), g, q);
        let twice_sum = curve.add(&mut GroupOps::default(), sum, sum);
        assert!(!sum.infinity && !twice_sum.infinity);
        let finite_leaves = [g.x, q.x, g.x, q.x].map(|x| Pol::constant(n, x, curve.p));
        let finite_target = Pol::constant(n, twice_sum.x, curve.p);
        let values = |order: PairOrder, z0: u64, z1: u64, u0: u64, u1: u64, q0: u64, q1: u64| {
            let (u_slots, q_slots) = match order {
                PairOrder::UuQq => ([0, 1], [2, 3]),
                PairOrder::QqUu => ([2, 3], [0, 1]),
                PairOrder::UqUq => ([0, 2], [1, 3]),
            };
            let mut out = [z0, z1, 0, 0, 0, 0];
            out[2 + u_slots[0]] = u0;
            out[2 + u_slots[1]] = u1;
            out[2 + q_slots[0]] = q0;
            out[2 + q_slots[1]] = q1;
            out
        };
        for order in [PairOrder::QqUu, PairOrder::UqUq] {
            let eqs = projective_s3_balanced_pairlift_m4(
                &leaves,
                (&target_x, &one),
                0,
                2,
                order,
                curve.a,
                curve.b,
                curve.p,
            );
            let identity = values(
                order,
                0,
                1,
                1,
                target.x,
                mulm(g.x, g.x, curve.p),
                mulm(q.x, q.x, curve.p),
            );
            assert!(eqs.iter().all(|f| evaluate(f, &identity) == 0));
        }
        for order in [PairOrder::UuQq, PairOrder::QqUu, PairOrder::UqUq] {
            let eqs = projective_s3_balanced_pairlift_m4(
                &finite_leaves,
                (&finite_target, &one),
                0,
                2,
                order,
                curve.a,
                curve.b,
                curve.p,
            );
            let finite = values(
                order,
                1,
                1,
                sum.x,
                sum.x,
                mulm(g.x, q.x, curve.p),
                mulm(g.x, q.x, curve.p),
            );
            assert!(eqs.iter().all(|f| evaluate(f, &finite) == 0));
        }
    }

    #[test]
    fn projective_m4_has_two_normalized_intermediates() {
        let inst = instance();
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        let g = fb.points[0];
        let q = fb
            .points
            .iter()
            .copied()
            .find(|pt| pt.x != g.x)
            .expect("two distinct base abscissae");
        let target = curve.add(&mut GroupOps::default(), q, q);
        assert!(!target.infinity);

        let (_, params) = Params::parse_spec("pkm-semaev:m=4,mode=projective").unwrap();
        let mut oracle = PkmSemaevOracle::new(4, 3, 1);
        oracle.read_params(&params).unwrap();
        let prepared = oracle.build_system_fixed(curve, None, None);
        assert_eq!(prepared.ring.n_tower(), 4 * 3 + 2);
        assert_eq!(prepared.ring.n_free, 2);
        assert_eq!(prepared.eqs.len(), 5);

        // g + (-g) reaches (1:0), then adding q returns to the affine chart.
        let n = 4;
        let one = Pol::constant(n, 1, curve.p);
        let leaves = [g.x, g.x, q.x, q.x].map(|x| (Pol::constant(n, x, curve.p), one.clone()));
        let target_x = Pol::constant(n, target.x, curve.p);
        let equations =
            projective_s3_chain(&leaves, (&target_x, &one), 0, 2, curve.a, curve.b, curve.p);
        let evaluate = |f: &Pol, values: &[u64; 4]| {
            f.terms.iter().fold(0, |acc, (exponents, coefficient)| {
                let term = exponents
                    .iter()
                    .zip(values)
                    .fold(*coefficient, |v, (e, x)| {
                        let power =
                            crate::cryptanalysis::residual_walk::pow_mod(*x, *e as u64, curve.p);
                        mulm(v, power, curve.p)
                    });
                addm(acc, term, curve.p)
            })
        };
        let witness = [0, 1, 1, q.x]; // (u_0:z_0)=(1:0), (u_1:z_1)=(q.x:1)
        assert!(equations.iter().all(|f| evaluate(f, &witness) == 0));
        let invalid = [0, 1, 0, q.x]; // (0:0) is excluded by normalization
        assert_ne!(evaluate(&equations[3], &invalid), 0);

        let (_, bad) = Params::parse_spec("pkm-semaev:m=2,mode=projective").unwrap();
        let mut oracle = PkmSemaevOracle::new(2, 3, 1);
        assert!(oracle.read_params(&bad).is_err());
    }

    fn sum(curve: &PrimeCurve, fb: &FactorBase<PrimePoint>, idx: &[usize]) -> PrimePoint {
        let mut ops = GroupOps::default();
        idx.iter().fold(curve.identity(), |acc, &i| {
            curve.add(&mut ops, acc, fb.points[i])
        })
    }

    /// Planted sums of three base points decompose, under F4 in both
    /// presentations and under the grid, and every returned relation sums
    /// to the target.
    #[test]
    fn affine_balanced_m4_kummer_planted_decompositions() {
        let inst = instance();
        let fb = base(&inst, 3);
        assert!(fb.columns >= 3, "the t = 3 tower carries points");
        let mut rng = StdRng::seed_from_u64(9);
        for spec in [
            "m=4,mode=chain,tree=balanced",
            "m=4,mode=chain",
            "m=4,mode=projective,tree=balanced",
        ] {
            let mut o = oracle(&inst, &fb, 4, 3, spec);
            for _ in 0..3 {
                let idx: Vec<usize> = (0..4).map(|_| rng.gen_range(0..fb.points.len())).collect();
                let target = sum(&inst.curve, &fb, &idx);
                if target.infinity {
                    continue;
                }
                let mut ops = GroupOps::default();
                let mut ctr = OracleCounters::default();
                let got = o
                    .decompose(&ctx(&inst), &fb, &mut ops, &mut ctr, target)
                    .unwrap_or_else(|| panic!("{spec}: planted target not decomposed"));
                assert_eq!(got.len(), 4);
                assert_eq!(sum(&inst.curve, &fb, &got), target, "{spec}");
                assert!(ops.adds > 0, "{spec}: the lift re-adds on the ledger");
            }
        }
    }

    #[test]
    fn planted_m3_decompositions_are_found() {
        let inst = instance();
        let fb = base(&inst, 3);
        assert!(fb.columns >= 3, "the t = 3 tower carries points");
        let mut rng = StdRng::seed_from_u64(7);
        for spec in [
            "m=3",
            "m=3,mode=projective",
            "m=3,mode=full",
            "m=3,engine=exhaustive",
        ] {
            let mut o = oracle(&inst, &fb, 3, 3, spec);
            for _ in 0..6 {
                let idx: Vec<usize> = (0..3).map(|_| rng.gen_range(0..fb.points.len())).collect();
                let target = sum(&inst.curve, &fb, &idx);
                if target.infinity {
                    continue;
                }
                let mut ops = GroupOps::default();
                let mut ctr = OracleCounters::default();
                let got = o
                    .decompose(&ctx(&inst), &fb, &mut ops, &mut ctr, target)
                    .unwrap_or_else(|| panic!("{spec}: planted target not decomposed"));
                assert_eq!(got.len(), 3);
                assert_eq!(sum(&inst.curve, &fb, &got), target, "{spec}");
                assert!(ops.adds > 0, "{spec}: the lift re-adds on the ledger");
            }
            if spec != "m=3,engine=exhaustive" {
                let t = o.solver_totals().unwrap();
                assert!(t.calls > 0 && t.ops > 0, "{spec}: F4 work is counted");
            }
        }
    }

    /// On random targets F4's verdict equals the grid's on every one, in
    /// both presentations, and decompositions agree with the exact set of
    /// decomposable points.
    #[test]
    fn f4_agrees_with_grid_on_random_targets() {
        let inst = instance();
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        let decomposable = decomposable_points(curve, &fb, 3, &mut GroupOps::default());
        let mut rng = StdRng::seed_from_u64(11);
        let mut f4 = oracle(&inst, &fb, 3, 3, "m=3,crosscheck=1");
        let mut projective = oracle(&inst, &fb, 3, 3, "m=3,mode=projective,crosscheck=1");
        let mut full = oracle(&inst, &fb, 3, 3, "m=3,mode=full");
        let mut grid = oracle(&inst, &fb, 3, 3, "m=3,engine=exhaustive");
        let g = inst.generator_point();
        let mut hits = 0;
        // Random targets, plus planted ones so both verdicts occur.
        for k in 0..40u64 {
            let target = if k.is_multiple_of(4) {
                let idx: Vec<usize> = (0..3).map(|_| rng.gen_range(0..fb.points.len())).collect();
                sum(curve, &fb, &idx)
            } else {
                let s = rng.gen_range(1..inst.r);
                curve.mul(&mut GroupOps::default(), g, s)
            };
            if target.infinity {
                continue;
            }
            let run = |o: &mut PkmSemaevOracle| {
                o.decompose(
                    &ctx(&inst),
                    &fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                )
                .is_some()
            };
            let (a, p, b, c) = (
                run(&mut f4),
                run(&mut projective),
                run(&mut full),
                run(&mut grid),
            );
            assert_eq!(a, c, "chain F4 against the grid, target {k}");
            assert_eq!(p, c, "projective F4 against the grid, target {k}");
            assert_eq!(b, c, "full F4 against the grid, target {k}");
            assert_eq!(c, decomposable.contains(&curve.key(&target)), "target {k}");
            hits += usize::from(c);
        }
        assert!(hits >= 10, "the planted targets decompose");
        let n = f4.relation_counters();
        assert_eq!(
            n.get("pkm_crosscheck_disagreements").copied().unwrap_or(0),
            0
        );
        assert!(n["pkm_system_fp_mults_uncharged"] > 0);
    }

    /// The exact `m=2` scan prescreen changes only whether an empty target
    /// enters F4.  Across the complete nonidentity subgroup of a small curve,
    /// it returns the same first relation as plain F4, agrees with the exact
    /// decomposable-point set, and charges every scan while reducing actual
    /// F4 calls and multiply-adds.
    #[test]
    fn exact_scan_prescreen_preserves_m2_relations_and_reduces_f4_calls() {
        let inst = PrimeInstance {
            name: "pkm-prescreen-census-f97".into(),
            curve: PrimeCurve { p: 97, a: 3, b: 15 },
            group_order: 101,
            r: 101,
            cofactor: 1,
            generator: (4, 24),
            representation: None,
        };
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        let exact = decomposable_points(curve, &fb, 2, &mut GroupOps::default());
        let mut plain = oracle(&inst, &fb, 2, 3, "m=2,trace=0,grid_crossover=0");
        let mut scan = oracle(&inst, &fb, 2, 3, "m=2,engine=scan,trace=0");
        let mut screened = oracle(
            &inst,
            &fb,
            2,
            3,
            "m=2,trace=0,grid_crossover=0,prescreen=scan",
        );
        let generator = inst.generator_point();
        for scalar in 1..inst.r {
            let target = curve.mul(&mut GroupOps::default(), generator, scalar);
            let run = |oracle: &mut PkmSemaevOracle| {
                oracle.decompose(
                    &ctx(&inst),
                    &fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                )
            };
            let want = exact.contains(&curve.key(&target));
            let plain_relation = run(&mut plain);
            let scan_relation = run(&mut scan);
            let screened_relation = run(&mut screened);
            assert_eq!(plain_relation.is_some(), want, "plain scalar {scalar}");
            assert_eq!(scan_relation.is_some(), want, "scan scalar {scalar}");
            assert_eq!(
                screened_relation, plain_relation,
                "screened scalar {scalar}"
            );
            if let Some(indices) = scan_relation {
                assert_eq!(sum(curve, &fb, &indices), target, "scan scalar {scalar}");
            }
            if let Some(indices) = screened_relation {
                assert_eq!(sum(curve, &fb, &indices), target, "scalar {scalar}");
            }
        }

        let counters = screened.relation_counters();
        let calls = counters["pkm_scan_prescreen_calls"];
        let rejected = counters["pkm_scan_prescreen_rejected"];
        let positive = counters["pkm_scan_prescreen_positive"];
        assert_eq!(calls, inst.r - 1);
        assert_eq!(rejected + positive, calls);
        assert!(rejected > 0 && positive > 0);
        assert!(counters["pkm_scan_prescreen_fp_mults"] > 0);
        assert!(counters["pkm_scan_prescreen_lookups"] > 0);

        let plain_totals = plain.solver_totals().unwrap();
        let screened_totals = screened.solver_totals().unwrap();
        assert_eq!(screened_totals.calls, positive);
        assert!(screened_totals.calls < plain_totals.calls);
        assert!(screened_totals.ops < plain_totals.ops);
        assert_eq!(
            screened_totals.solving_degree_max,
            plain_totals.solving_degree_max
        );
        assert_eq!(
            screened_totals.op_unit,
            "F4 multiply-adds (elimination only; exact scan prescreen included in whole-call wall)"
        );
        assert!(screened_totals.wall_ns >= counters["pkm_scan_prescreen_wall_ns"]);
    }

    /// Exercise the algebraic basis extractor at t=3 directly. The public
    /// oracle intentionally uses its grid crossover at this size, so a normal
    /// decompose() differential test would not exercise basis root descent.
    /// `base=implicit`: the decoder's label of `g·ζ^j` is `j`, the index
    /// of the explicit `V` list built from the same root, and no other
    /// field element is a member; the set-up has no `2^t` term.
    #[test]
    fn implicit_kummer_rank_matches_explicit_v_list() {
        for (p, g) in [(769u64, 1u64), (12_289, 1), (12_289, 5)] {
            for t in 1..=((p - 1).trailing_zeros()).min(8) {
                let mut setup = BTreeMap::new();
                let k = ImplicitKummer::new(p, t, g, &mut setup).unwrap();
                let zeta = primitive_two_power_root(p, t).unwrap();
                let mut member = HashMap::new();
                let mut x = g % p;
                for j in 0..(1u32 << t) {
                    member.insert(x, j);
                    x = mulm(x, zeta, p);
                }
                for x in 0..p {
                    assert_eq!(
                        k.rank(x),
                        member.get(&x).copied(),
                        "p={p} t={t} g={g} x={x}"
                    );
                }
                assert_eq!(setup["pkm_implicit_list_entries"], 0);
                assert_eq!(setup["pkm_implicit_table_entries"], u64::from(t));
            }
        }
    }

    /// The complete 100-point affine census includes all six base targets,
    /// which also have witnesses of the form (P, -P, R).
    #[test]
    fn kummer_m3_basis_descent_complete_small_curve_census() {
        let inst = PrimeInstance {
            name: "pkm-kummer-census-f97".into(),
            curve: PrimeCurve { p: 97, a: 3, b: 15 },
            group_order: 101,
            r: 101,
            cofactor: 1,
            generator: (4, 24),
            representation: None,
        };
        let curve = &inst.curve;
        let fb = base(&inst, 3);
        assert_eq!(fb.columns, 3);
        let mut o = oracle(
            &inst,
            &fb,
            3,
            3,
            "m=3,mode=chain,engine=f4,descent=1,trace=0,degree=12",
        );
        assert!(
            o.prefer_grid_extraction(),
            "this test must bypass the public crossover"
        );
        let independent: serde_json::Value = serde_json::from_str(include_str!(
            "../../../research/pkm_nonenum_decomp_20261125/f97_independent_census.json"
        ))
        .expect("independent F97 point and scalar census");
        let verdicts = independent["verdicts"]
            .as_array()
            .expect("100 census verdicts");
        assert_eq!(verdicts.len(), 100);

        let mut exact = HashSet::new();
        for &p in &fb.points {
            for &q in &fb.points {
                for &r in &fb.points {
                    let target = curve.add(
                        &mut GroupOps::default(),
                        curve.add(&mut GroupOps::default(), p, q),
                        r,
                    );
                    if !target.infinity {
                        exact.insert(curve.key(&target));
                    }
                }
            }
        }
        assert_eq!(
            exact.len(),
            28,
            "independently enumerated F97 three-sum count"
        );

        let ring = o
            .prepared
            .as_ref()
            .expect("prepared Kummer tower")
            .ring
            .clone();
        let mut targets = 0usize;
        let mut descents = 0usize;
        let mut cancellation_targets = 0usize;
        for x in 0..curve.p {
            let Some(y) = curve.sqrt(curve.rhs(x)) else {
                continue;
            };
            let sys = o.specialise_branch(None, x, None);
            let rep = f4_tower(
                &sys,
                &ring,
                &TowerF4Options::new(12)
                    .with_budget(Duration::from_secs(2))
                    .with_max_nnz(1_000_000),
            );
            assert!(
                !rep.timed_out && !rep.oversize && rep.pairs_above_bound == 0,
                "F4 censored at target x={x}: {rep:?}"
            );
            let basis_xs = if rep.inconsistent {
                Vec::new()
            } else {
                descents += 1;
                o.extract_solutions_from_basis(curve, None, &ring, &rep.basis, &[], x, None)
                    .0
            };
            let grid_xs = o.grid(curve, x, false).0;
            for target in [
                PrimePoint::affine(x, y),
                PrimePoint::affine(x, (curve.p - y) % curve.p),
            ] {
                if y == 0 && target.y != y {
                    continue;
                }
                targets += 1;
                if fb.x_index.contains_key(&x) {
                    cancellation_targets += 1;
                    let p = fb.points[0];
                    let cancelled = curve.add(&mut GroupOps::default(), p, curve.neg(p));
                    assert!(cancelled.infinity);
                    assert_eq!(
                        curve.add(&mut GroupOps::default(), cancelled, target),
                        target
                    );
                }
                let basis_hit = basis_xs.iter().any(|xs| {
                    lift_abscissae(curve, &fb, &mut GroupOps::default(), xs, target).is_some()
                });
                let grid_hit = grid_xs.iter().any(|xs| {
                    lift_abscissae(curve, &fb, &mut GroupOps::default(), xs, target).is_some()
                });
                let expected = exact.contains(&curve.key(&target));
                let independent_expected = verdicts
                    .iter()
                    .find(|row| {
                        row["point"][0].as_u64() == Some(target.x)
                            && row["point"][1].as_u64() == Some(target.y)
                    })
                    .expect("target in independent F97 census")["direct_three_sum"]
                    .as_bool()
                    .expect("census verdict");
                assert_eq!(
                    expected, independent_expected,
                    "Rust and independent F97 census at {target:?}"
                );
                assert_eq!(
                    grid_hit, expected,
                    "independent point census vs grid at {target:?}"
                );
                assert_eq!(
                    basis_hit, expected,
                    "F4 basis descent vs point census at {target:?}"
                );
            }
        }
        assert_eq!(targets, 100);
        assert_eq!(cancellation_targets, fb.points.len());
        assert!(
            descents > 0,
            "basis extraction must run on a consistent system"
        );
    }

    #[test]
    fn zero_grid_crossover_uses_public_basis_descent_path() {
        let inst = PrimeInstance {
            name: "pkm-kummer-forced-f97".into(),
            curve: PrimeCurve { p: 97, a: 3, b: 15 },
            group_order: 101,
            r: 101,
            cofactor: 1,
            generator: (4, 24),
            representation: None,
        };
        let fb = base(&inst, 3);
        let target = sum(&inst.curve, &fb, &[0, 0, 0]);
        let mut o = oracle(
            &inst,
            &fb,
            3,
            3,
            "m=3,mode=chain,engine=f4,descent=1,grid_crossover=0,trace=0,degree=12",
        );
        assert!(!o.prefer_grid_extraction());
        assert!(o.use_descent_extraction());
        let indices = o
            .decompose(
                &ctx(&inst),
                &fb,
                &mut GroupOps::default(),
                &mut OracleCounters::default(),
                target,
            )
            .expect("forced basis descent must recover a planted relation");
        assert_eq!(sum(&inst.curve, &fb, &indices), target);
        let dfs = o.relation_counters();
        assert!(dfs["pkm_basis_dfs_visited_nodes"] > 0);
        assert!(dfs["pkm_basis_dfs_terminal_leaves"] > 0);
        // The basis can force every tower variable before a root split is needed.
        assert_eq!(dfs["pkm_basis_dfs_verified_tuples"], 1);
        assert!(
            dfs["pkm_basis_dfs_terminal_leaves"] <= (1u64 << (3 * 3)),
            "the basis extractor may not enumerate more leaves than the full grid"
        );
        assert_eq!(
            dfs.get("pkm_descent_deferred_to_grid")
                .copied()
                .unwrap_or(0),
            0
        );
    }

    /// The normalized projective closure retains the intermediate identity:
    /// `S₃(x(P),x(-P),(1:0)) = 0` and
    /// `S₃((1:0),x(Q),x(Q)) = 0`. Its normalization rejects `(0:0)`.
    #[test]
    fn projective_chain_keeps_identity_and_rejects_zero_coordinates() {
        let inst = instance();
        let curve = &inst.curve;
        let p = curve.p;
        let fb = base(&inst, 3);
        assert!(fb.points.len() >= 4);
        let g = fb.points[0];
        let q = fb
            .points
            .iter()
            .copied()
            .find(|pt| pt.x != g.x)
            .expect("two factor-base abscissae");
        assert!(!q.infinity);

        let n = 1;
        let one = Pol::constant(n, 1, p);
        let zero = Pol::constant(n, 0, p);
        let xp = Pol::constant(n, g.x, p);
        let xq = Pol::constant(n, q.x, p);
        let first = s3_frac((&xp, &one), (&xp, &one), (&one, &zero), curve.a, curve.b, p);
        let second = s3_frac((&one, &zero), (&xq, &one), (&xq, &one), curve.a, curve.b, p);
        assert!(
            first.terms.is_empty(),
            "inverse pair reaches the identity chart"
        );
        assert!(second.terms.is_empty(), "identity plus Q reaches Q");

        let invalid = one.sub(&zero, p).mul(&zero.sub(&one, p), p);
        assert!(!invalid.terms.is_empty(), "normalization excludes (0:0)");

        let mut projective = oracle(&inst, &fb, 3, 3, "m=3,mode=projective");
        let mut ops = GroupOps::default();
        let got = projective
            .decompose(
                &ctx(&inst),
                &fb,
                &mut ops,
                &mut OracleCounters::default(),
                q,
            )
            .expect("the projective oracle returns an exact decomposition when one exists");
        assert_eq!(sum(curve, &fb, &got), q);
    }

    /// F4 on a membership form against the grid and the exact set of
    /// decomposable points, on random and planted targets, `m = 2`.
    fn agrees_with_grid(
        inst: &PrimeInstance,
        fb: &FactorBase<PrimePoint>,
        make: &dyn Fn() -> PkmSemaevOracle,
        label: &str,
        extra: &str,
    ) {
        agrees_with_grid_skipping(inst, fb, make, label, extra, None);
    }

    /// `agrees_with_grid`, leaving out the targets with abscissa `skip_x`
    /// (the `t0-bits` form has no invariant for `T₀` itself, which is not in
    /// the order-`r` subgroup a pipeline targets).
    fn agrees_with_grid_skipping(
        inst: &PrimeInstance,
        fb: &FactorBase<PrimePoint>,
        make: &dyn Fn() -> PkmSemaevOracle,
        label: &str,
        extra: &str,
        skip_x: Option<u64>,
    ) {
        let curve = &inst.curve;
        let decomposable = decomposable_points(curve, fb, 2, &mut GroupOps::default());
        let prep = |spec: &str| {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut o = make();
            o.prepare(&ctx(inst), fb, &params, &mut GroupOps::default())
                .unwrap_or_else(|e| panic!("{label}: prepare: {e}"));
            o
        };
        let mut f4 = prep(&format!("m=2,crosscheck=1{extra}"));
        let mut grid = prep("m=2,engine=exhaustive");
        let mut resgcd = prep("m=2,engine=resgcd,crosscheck=1");
        let mut half = prep("m=2,engine=resgcd,gcd=half,crosscheck=1");
        let mut half_ntt = prep("m=2,engine=resgcd,gcd=half,mul=ntt,crosscheck=1");
        let mut scan = prep("m=2,engine=scan,crosscheck=1");
        let mut rng = StdRng::seed_from_u64(29);
        let g = inst.generator_point();
        let mut hits = 0;
        for k in 0..32u64 {
            let target = if k.is_multiple_of(3) {
                let idx: Vec<usize> = (0..2).map(|_| rng.gen_range(0..fb.points.len())).collect();
                sum(curve, fb, &idx)
            } else {
                curve.mul(&mut GroupOps::default(), g, rng.gen_range(1..inst.r))
            };
            if target.infinity || skip_x == Some(target.x) {
                continue;
            }
            let run = |o: &mut PkmSemaevOracle| {
                let got = o.decompose(
                    &ctx(inst),
                    fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                );
                if let Some(idx) = &got {
                    assert_eq!(
                        sum(curve, fb, idx),
                        target,
                        "{label}: relation sums to the target"
                    );
                }
                got.is_some()
            };
            let (a, c) = (run(&mut f4), run(&mut grid));
            assert_eq!(a, c, "{label}: F4 against the grid, target {k}");
            assert_eq!(
                run(&mut resgcd),
                c,
                "{label}: resgcd against the grid, target {k}"
            );
            assert_eq!(
                run(&mut half),
                c,
                "{label}: half-GCD resgcd against the grid, target {k}"
            );
            assert_eq!(
                run(&mut half_ntt),
                c,
                "{label}: half-GCD NTT resgcd against the grid, target {k}"
            );
            assert_eq!(
                run(&mut scan),
                c,
                "{label}: scan against the grid, target {k}"
            );
            assert_eq!(
                c,
                decomposable.contains(&curve.key(&target)),
                "{label}: target {k}"
            );
            hits += usize::from(c);
        }
        assert!(hits >= 5, "{label}: planted targets decompose ({hits})");
        for (name, o) in [
            ("resgcd", &resgcd),
            ("half", &half),
            ("half_ntt", &half_ntt),
            ("scan", &scan),
        ] {
            let n = o.relation_counters();
            assert!(
                n["pkm_crosscheck_systems"] > 0,
                "{label}: {name} crosschecked"
            );
            assert_eq!(
                n.get("pkm_crosscheck_disagreements").copied().unwrap_or(0),
                0,
                "{label}: {name} solution sets equal the grid's"
            );
        }
        let n = f4.relation_counters();
        assert_eq!(
            n.get("pkm_crosscheck_disagreements").copied().unwrap_or(0),
            0,
            "{label}"
        );
        assert!(
            f4.solver_totals().unwrap().ops > 0,
            "{label}: F4 work is counted"
        );
    }

    /// PKM's isogeny form (no condition on p): the oracle's tower rules are
    /// the base's Vélu chain, and F4 matches the grid.
    #[test]
    fn isogeny_tower_form_agrees_with_grid() {
        use crate::cryptanalysis::ic_framework::prime_tower::{
            isogeny_tower, AuxFamily, PrimeIsogenyBase,
        };
        let inst = instance();
        let t = 4;
        let b = PrimeIsogenyBase { instance: &inst };
        let mut params = Params::default();
        params.set("t", t.to_string());
        let fb = b
            .build(&ctx(&inst), &params, &mut GroupOps::default())
            .expect("isogeny base");
        let tower =
            isogeny_tower(inst.curve.p, t, 0, AuxFamily::Any, &mut GroupOps::default()).unwrap();
        // Every zero of the rules is a zero of the chain: L(x) = c on V.
        for &x in &tower.v {
            assert_eq!(tower.eval(x), Some(tower.c));
        }
        let steps: Vec<(u64, u64)> = tower.steps.iter().map(|s| (s.xi, s.tau)).collect();
        let (v, c) = (tower.v.clone(), tower.c);
        agrees_with_grid(
            &inst,
            &fb,
            &|| PkmSemaevOracle::new_isogeny(2, t, v.clone(), steps.clone(), c),
            "isogeny",
            "",
        );
    }

    #[test]
    fn equal_size_isogeny_oracle_uses_the_factor_base_tower() {
        use crate::cryptanalysis::ic_framework::prime_tower::PrimeIsogenyBase;
        use crate::cryptanalysis::ic_framework::PipelineSpec;

        // Development curve t5_c0: the old from_spec rebuilt the generic
        // seeded tower and rejected selected-base abscissa 392.
        let inst = PrimeInstance {
            name: "pkm-equal-size-p5569".into(),
            curve: PrimeCurve {
                p: 5_569,
                a: 1,
                b: 3,
            },
            group_order: 5_669,
            r: 5_669,
            cofactor: 1,
            generator: (0, 2_191),
            representation: None,
        };
        let (_, fb_params) = Params::parse_spec(
            "prime-isogeny:t=5,seed=0,aux=ordinary,family=z2xz8,selection=equal-size",
        )
        .unwrap();
        let (_, oracle_params) =
            Params::parse_spec("pkm-semaev:m=2,engine=f4,degree=8,mode=chain").unwrap();
        let spec = PipelineSpec {
            factor_base: "prime-isogeny".into(),
            factor_base_params: fb_params.clone(),
            oracle: "pkm-semaev".into(),
            oracle_params: oracle_params.clone(),
            ..Default::default()
        };
        let mut fb_ops = GroupOps::default();
        let fb = PrimeIsogenyBase { instance: &inst }
            .build(&ctx(&inst), &fb_params, &mut fb_ops)
            .unwrap();
        assert!(fb.abscissa_list.contains(&392));
        let mut oracle = PkmSemaevOracle::from_spec(2, &spec, &inst).unwrap();
        let Membership::Isogeny { v, .. } = &oracle.membership else {
            panic!("expected the selected isogeny tower")
        };
        assert!(fb.abscissa_list.iter().all(|x| v.contains(x)));
        let mut prep_ops = GroupOps::default();
        oracle
            .prepare(&ctx(&inst), &fb, &oracle_params, &mut prep_ops)
            .unwrap();
        assert_eq!(prep_ops, fb_ops);
        let native = oracle.setup_native();
        assert_eq!(native["pkm_oracle_aux_search_gae"], 879);
        assert_eq!(native["pkm_oracle_aux_tower_build_gae"], 74);
        assert!(native["pkm_oracle_aux_selection_sqrt_muls_uncharged"] > 0);
        for (base_key, oracle_key) in [
            (
                "aux_selection_direct_fp_muls_uncharged",
                "pkm_oracle_aux_selection_direct_fp_muls_uncharged",
            ),
            (
                "aux_selection_pow_fp_muls_uncharged",
                "pkm_oracle_aux_selection_pow_fp_muls_uncharged",
            ),
            (
                "aux_selection_rhs_fp_muls_uncharged",
                "pkm_oracle_aux_selection_rhs_fp_muls_uncharged",
            ),
            (
                "aux_selection_curve_check_fp_muls_uncharged",
                "pkm_oracle_aux_selection_curve_check_fp_muls_uncharged",
            ),
            (
                "aux_velu_direct_fp_muls_uncharged",
                "pkm_oracle_aux_velu_direct_fp_muls_uncharged",
            ),
            (
                "aux_velu_pow_fp_muls_uncharged",
                "pkm_oracle_aux_velu_pow_fp_muls_uncharged",
            ),
        ] {
            assert!(native[oracle_key] > 0, "{oracle_key}");
            assert_eq!(native[oracle_key], fb.cost.get(base_key), "{base_key}");
        }
        let mut repeat_ops = GroupOps::default();
        oracle
            .prepare(&ctx(&inst), &fb, &oracle_params, &mut repeat_ops)
            .unwrap();
        assert_eq!(repeat_ops.gae(), 0.0);
        assert!(!oracle
            .setup_native()
            .contains_key("pkm_oracle_aux_search_gae"));
    }

    /// F4 trace (`trace=1`): the verdicts equal plain F4's and the grid's
    /// (and the exact decomposable set) on random and planted targets, in
    /// the isogeny form at `G in {0, 1, 2}` and the bit form at `G = 1`; the
    /// fallback is exercised on the planted (consistent) targets and is
    /// charged; the ledger is exactly replay plus fallback work.
    #[test]
    fn trace_agrees_with_plain_f4_and_grid() {
        use crate::cryptanalysis::ic_boundary::prime_factor_base;
        use crate::cryptanalysis::ic_framework::prime_tower::{
            isogeny_tower, AuxFamily, PrimeIsogenyBase,
        };
        let inst = instance();
        let curve = &inst.curve;
        let t = 4;
        let b = PrimeIsogenyBase { instance: &inst };
        let mut params = Params::default();
        params.set("t", t.to_string());
        let fb = b
            .build(&ctx(&inst), &params, &mut GroupOps::default())
            .expect("isogeny base");
        let tower = isogeny_tower(curve.p, t, 0, AuxFamily::Any, &mut GroupOps::default()).unwrap();
        let steps: Vec<(u64, u64)> = tower.steps.iter().map(|s| (s.xi, s.tau)).collect();
        let (v, c) = (tower.v.clone(), tower.c);
        let bits_fb = prime_factor_base(&inst, 6);
        let bits_t = 64 - bits_fb.abscissa_list.iter().max().unwrap().leading_zeros();
        let decomposable = |fb: &FactorBase<PrimePoint>| {
            decomposable_points(curve, fb, 2, &mut GroupOps::default())
        };
        for (label, g, use_bits) in [
            ("isogeny G=0", 0u32, false),
            ("isogeny G=1", 1, false),
            ("isogeny G=2", 2, false),
            ("bits G=1", 1, true),
        ] {
            let fb = if use_bits { &bits_fb } else { &fb };
            let exact = decomposable(fb);
            let make = || {
                if use_bits {
                    PkmSemaevOracle::new_bits(2, bits_t, 0)
                } else {
                    PkmSemaevOracle::new_isogeny(2, t, v.clone(), steps.clone(), c)
                }
            };
            let prep = |spec: &str| {
                let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
                let mut o = make();
                o.prepare(&ctx(&inst), fb, &params, &mut GroupOps::default())
                    .unwrap_or_else(|e| panic!("{label}: prepare: {e}"));
                o
            };
            let gs = if g > 0 {
                format!(",guess={g}")
            } else {
                String::new()
            };
            let mut traced = prep(&format!("m=2,crosscheck=1,trace=1{gs}"));
            let mut plain = prep(&format!("m=2{gs}"));
            let mut grid = prep("m=2,engine=exhaustive");
            let setup = traced.setup_native();
            assert_eq!(setup["pkm_trace_branches"], 1 << g, "{label}");
            assert!(
                setup["pkm_trace_learn_muladds"] > 0,
                "{label}: learning is charged"
            );
            assert_eq!(
                setup["pkm_trace_branches_learned"],
                1 << g,
                "{label}: all learned"
            );
            let mut rng = StdRng::seed_from_u64(77);
            let gen = inst.generator_point();
            let mut hits = 0;
            for k in 0..32u64 {
                let target = if k.is_multiple_of(3) {
                    let idx: Vec<usize> =
                        (0..2).map(|_| rng.gen_range(0..fb.points.len())).collect();
                    sum(curve, fb, &idx)
                } else {
                    curve.mul(&mut GroupOps::default(), gen, rng.gen_range(1..inst.r))
                };
                if target.infinity {
                    continue;
                }
                let run = |o: &mut PkmSemaevOracle| {
                    let got = o.decompose(
                        &ctx(&inst),
                        fb,
                        &mut GroupOps::default(),
                        &mut OracleCounters::default(),
                        target,
                    );
                    if let Some(idx) = &got {
                        assert_eq!(sum(curve, fb, idx), target, "{label}: relation sums to R");
                    }
                    got.is_some()
                };
                let (a, b, c2) = (run(&mut traced), run(&mut plain), run(&mut grid));
                assert_eq!(a, b, "{label}: trace against plain F4, target {k}");
                assert_eq!(a, c2, "{label}: trace against the grid, target {k}");
                assert_eq!(
                    c2,
                    exact.contains(&curve.key(&target)),
                    "{label}: target {k}"
                );
                hits += usize::from(c2);
            }
            assert!(hits >= 5, "{label}: planted targets decompose ({hits})");
            let n = traced.relation_counters();
            let get = |k: &str| n.get(k).copied().unwrap_or(0);
            assert_eq!(get("pkm_crosscheck_disagreements"), 0, "{label}");
            assert!(
                get("pkm_trace_refuted") > 0,
                "{label}: replays refute {n:?} {setup:?}"
            );
            assert!(
                get("pkm_trace_fallbacks") > 0,
                "{label}: fallback exercised"
            );
            assert!(
                get("pkm_trace_fallback_plain_muladds") > 0,
                "{label}: fallback charged"
            );
            assert_eq!(get("pkm_trace_untraced_branch_runs"), 0, "{label}");
            assert_eq!(
                get("pkm_trace_replays"),
                get("pkm_trace_refuted") + get("pkm_trace_fallbacks"),
                "{label}"
            );
            // The solver ledger is replay work plus fallback work: nothing
            // else is charged per target, and the learning is not.
            assert_eq!(
                traced.solver_totals().unwrap().ops,
                get("pkm_trace_replay_muladds") + get("pkm_trace_fallback_plain_muladds"),
                "{label}: ledger"
            );
        }
    }

    /// Isogeny-form hybrid guessing: same verdicts as the grid and the exact
    /// decomposable set with 1 and 2 guessed levels; `G ≥ t` is refused.
    #[test]
    fn isogeny_guessing_agrees_with_grid() {
        use crate::cryptanalysis::ic_framework::prime_tower::{
            isogeny_tower, AuxFamily, PrimeIsogenyBase,
        };
        let inst = instance();
        let t = 4;
        let b = PrimeIsogenyBase { instance: &inst };
        let mut params = Params::default();
        params.set("t", t.to_string());
        let fb = b
            .build(&ctx(&inst), &params, &mut GroupOps::default())
            .expect("isogeny base");
        let tower =
            isogeny_tower(inst.curve.p, t, 0, AuxFamily::Any, &mut GroupOps::default()).unwrap();
        let steps: Vec<(u64, u64)> = tower.steps.iter().map(|s| (s.xi, s.tau)).collect();
        let (v, c) = (tower.v.clone(), tower.c);
        for g in [1, 2] {
            agrees_with_grid(
                &inst,
                &fb,
                &|| PkmSemaevOracle::new_isogeny(2, t, v.clone(), steps.clone(), c),
                &format!("isogeny guess={g}"),
                &format!(",guess={g}"),
            );
        }
        // The groups partition V into 2^G sets of 2^(t-G).
        let mut o = PkmSemaevOracle::new_isogeny(2, t, v.clone(), steps.clone(), c);
        o.guess = 2;
        let groups = o.isogeny_groups(inst.curve.p);
        assert_eq!(groups.len(), 4);
        assert!(groups.iter().all(|(_, m)| m.len() == 4));
        let (_, params) = Params::parse_spec(&format!("pkm-semaev:m=2,guess={t}")).unwrap();
        assert!(
            PkmSemaevOracle::new_isogeny(2, t, v, steps, c)
                .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
                .is_err(),
            "guess must be below the tower height"
        );
    }

    /// The bit form: an interval base `[0, 2^t)` written as `Σ 2^j b_j`,
    /// `b_j² = b_j`; F4 matches the grid, and a base outside the interval is
    /// refused.
    #[test]
    fn bit_interval_form_agrees_with_grid() {
        use crate::cryptanalysis::ic_boundary::prime_factor_base;
        let inst = instance();
        let fb = prime_factor_base(&inst, 6);
        let max = *fb.abscissa_list.iter().max().unwrap();
        let t = 64 - max.leading_zeros();
        agrees_with_grid(
            &inst,
            &fb,
            &|| PkmSemaevOracle::new_bits(2, t, 0),
            "bits",
            "",
        );
        // Hybrid guessing: the same verdicts with 1 and 2 guessed bits, and
        // every branch's F4 work charged.
        for g in [1, 2] {
            agrees_with_grid(
                &inst,
                &fb,
                &|| PkmSemaevOracle::new_bits(2, t, 0),
                &format!("bits guess={g}"),
                &format!(",guess={g}"),
            );
        }
        let (_, params) = Params::parse_spec(&format!("pkm-semaev:m=2,guess={t}")).unwrap();
        assert!(
            PkmSemaevOracle::new_bits(2, t, 0)
                .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
                .is_err(),
            "guess must be below the bit count"
        );
        let (_, params) = Params::parse_spec("pkm-semaev:m=2").unwrap();
        let mut narrow = PkmSemaevOracle::new_bits(2, t - 1, 0);
        assert!(narrow
            .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
            .is_err());
    }

    /// The digit form with `digits = [1, 2, …, 2^(t−1)]` is the bits form:
    /// the same prepared system (rules, equations, grid) with and without
    /// guessing, and the same decomposition verdict on every target, on the
    /// Montgomery miniature for two frames.
    #[test]
    fn digits_two_powers_reproduce_bits() {
        let (inst, _) = montgomery_instance_from(211);
        let curve = &inst.curve;
        let t = 5u32;
        let two_powers: Vec<u64> = (0..t).map(|j| 1u64 << j).collect();
        for lo in [0u64, 37] {
            let fb = bits_factor_base(&inst, t, lo);
            assert_eq!(
                digits_factor_base(&inst, lo, &two_powers).abscissa_list,
                fb.abscissa_list
            );
            for extra in ["", ",guess=1", ",guess=2"] {
                let prep = |mut o: PkmSemaevOracle| {
                    let (_, params) =
                        Params::parse_spec(&format!("pkm-semaev:m=2,mode=full{extra}")).unwrap();
                    o.prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
                        .unwrap_or_else(|e| panic!("lo = {lo}{extra}: prepare: {e}"));
                    o
                };
                let mut bits = prep(PkmSemaevOracle::new_bits(2, t, lo));
                let mut digits = prep(PkmSemaevOracle::new_digits(2, t, lo, two_powers.clone()));
                assert_eq!(
                    bits.prepared_system_artifact(),
                    digits.prepared_system_artifact(),
                    "lo = {lo}{extra}: prepared system"
                );
                assert_eq!(bits.branches.len(), digits.branches.len());
                for (b, d) in bits.branches.iter().zip(&digits.branches) {
                    assert_eq!(b.ring.rules, d.ring.rules, "lo = {lo}{extra}: rules");
                    assert_eq!(b.eqs, d.eqs, "lo = {lo}{extra}: branch equations");
                    assert_eq!(b.v, d.v, "lo = {lo}{extra}: branch grid");
                }
                let mut rng = StdRng::seed_from_u64(41);
                let g = inst.generator_point();
                let mut hits = 0;
                for k in 0..24u64 {
                    let target = if k.is_multiple_of(3) {
                        let idx: Vec<usize> =
                            (0..2).map(|_| rng.gen_range(0..fb.points.len())).collect();
                        sum(curve, &fb, &idx)
                    } else {
                        curve.mul(&mut GroupOps::default(), g, rng.gen_range(1..inst.r))
                    };
                    if target.infinity {
                        continue;
                    }
                    let run = |o: &mut PkmSemaevOracle| {
                        o.decompose(
                            &ctx(&inst),
                            &fb,
                            &mut GroupOps::default(),
                            &mut OracleCounters::default(),
                            target,
                        )
                    };
                    let (a, b) = (run(&mut bits), run(&mut digits));
                    assert_eq!(a, b, "lo = {lo}{extra}: target {k}");
                    hits += usize::from(a.is_some());
                }
                assert!(hits >= 4, "lo = {lo}{extra}: planted targets decompose");
            }
        }
    }

    /// An arbitrary digit set: the base is exactly the points over the
    /// `2^t` subset sums, F4 agrees with the grid and the exact decomposable
    /// set (planted relations included) with and without guessing, a base
    /// outside the sums and a repeated subset sum are refused, and
    /// `digits=` parses the oracle from a spec.
    #[test]
    fn digit_set_form_agrees_with_grid() {
        let (inst, _) = montgomery_instance_from(211);
        let curve = &inst.curve;
        let p = curve.p;
        let (lo, digits) = (37u64, vec![2u64, 11, 37, 83, 141]);
        let t = digits.len() as u32;
        let sums = digit_sums(p, lo, &digits);
        let distinct: HashSet<u64> = sums.iter().copied().collect();
        assert_eq!(distinct.len(), 1 << t, "the subset sums are distinct");
        let fb = digits_factor_base(&inst, lo, &digits);
        let mut expect: Vec<u64> = distinct
            .iter()
            .copied()
            .filter(|&x| curve.sqrt(curve.rhs(x)).is_some())
            .collect();
        expect.sort_unstable();
        assert_eq!(
            fb.abscissa_list, expect,
            "base = points over the subset sums"
        );
        assert!(fb.columns >= 8, "columns = {}", fb.columns);
        for extra in ["", ",guess=1", ",guess=2"] {
            agrees_with_grid(
                &inst,
                &fb,
                &|| PkmSemaevOracle::new_digits(2, t, lo, digits.clone()),
                &format!("digits{extra}"),
                extra,
            );
        }
        let (_, params) = Params::parse_spec("pkm-semaev:m=2").unwrap();
        let other = bits_factor_base(&inst, t, lo);
        assert!(
            PkmSemaevOracle::new_digits(2, t, lo, digits.clone())
                .prepare(&ctx(&inst), &other, &params, &mut GroupOps::default())
                .is_err(),
            "a base outside the subset sums is refused"
        );
        assert!(
            PkmSemaevOracle::new_digits(2, t, lo, vec![2, 11, 37, 83, 13])
                .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
                .is_err(),
            "a repeated subset sum (2 + 11 = 13) is refused"
        );
        assert_eq!(parse_digits("2;11; 37;83;141").unwrap(), digits);
        assert!(parse_digits("2,11").is_err());
        let (_, oracle_params) =
            Params::parse_spec("pkm-semaev:m=2,digits=2;11;37;83;141,lo=37").unwrap();
        let spec = super::super::PipelineSpec {
            factor_base: "explicit-x".into(),
            oracle: "pkm-semaev".into(),
            oracle_params,
            ..Default::default()
        };
        let o = PkmSemaevOracle::from_spec(2, &spec, &inst).unwrap();
        assert_eq!(o.t, t);
        match &o.membership {
            Membership::Digits { lo: l, digits: d } => assert_eq!((*l, d), (lo, &digits)),
            other => panic!("{other:?}"),
        }
    }

    /// `m = 3` on a membership form: the chained and the full presentation
    /// and the grid all give the exact decomposability verdict of
    /// `decomposable_points(.., 3, ..)`, and every relation sums to the target.
    fn agrees_with_grid_m3(
        inst: &PrimeInstance,
        fb: &FactorBase<PrimePoint>,
        make: &dyn Fn() -> PkmSemaevOracle,
        label: &str,
        extra: &str,
    ) {
        let curve = &inst.curve;
        let decomposable = decomposable_points(curve, fb, 3, &mut GroupOps::default());
        let prep = |spec: &str| {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut o = make();
            o.prepare(&ctx(inst), fb, &params, &mut GroupOps::default())
                .unwrap_or_else(|e| panic!("{label}: prepare: {e}"));
            o
        };
        let mut chain = prep(&format!("m=3,mode=chain,crosscheck=1{extra}"));
        let mut full = prep(&format!("m=3,mode=full,crosscheck=1{extra}"));
        let mut grid = prep("m=3,engine=exhaustive");
        let mut resgcd = prep("m=3,engine=resgcd,crosscheck=1");
        let mut half = prep("m=3,engine=resgcd,gcd=half,crosscheck=1");
        let mut half_ntt = prep("m=3,engine=resgcd,gcd=half,mul=ntt,crosscheck=1");
        let mut rng = StdRng::seed_from_u64(31);
        let g = inst.generator_point();
        let mut hits = 0;
        for k in 0..32u64 {
            let target = if k.is_multiple_of(3) {
                let idx: Vec<usize> = (0..3).map(|_| rng.gen_range(0..fb.points.len())).collect();
                sum(curve, fb, &idx)
            } else {
                curve.mul(&mut GroupOps::default(), g, rng.gen_range(1..inst.r))
            };
            if target.infinity {
                continue;
            }
            let run = |o: &mut PkmSemaevOracle| {
                let got = o.decompose(
                    &ctx(inst),
                    fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                );
                if let Some(idx) = &got {
                    assert_eq!(idx.len(), 3, "{label}");
                    assert_eq!(
                        sum(curve, fb, idx),
                        target,
                        "{label}: relation sums to the target"
                    );
                }
                got.is_some()
            };
            let (a, b, c) = (run(&mut chain), run(&mut full), run(&mut grid));
            assert_eq!(a, c, "{label}: chain F4 against the grid, target {k}");
            assert_eq!(b, c, "{label}: full F4 against the grid, target {k}");
            assert_eq!(
                run(&mut resgcd),
                c,
                "{label}: resgcd against the grid, target {k}"
            );
            assert_eq!(
                run(&mut half),
                c,
                "{label}: half-GCD resgcd against the grid, target {k}"
            );
            assert_eq!(
                run(&mut half_ntt),
                c,
                "{label}: half-GCD NTT resgcd against the grid, target {k}"
            );
            assert_eq!(
                c,
                decomposable.contains(&curve.key(&target)),
                "{label}: target {k}"
            );
            hits += usize::from(c);
        }
        assert!(hits >= 5, "{label}: planted targets decompose ({hits})");
        for (name, o) in [
            ("resgcd", &resgcd),
            ("half", &half),
            ("half_ntt", &half_ntt),
        ] {
            let n = o.relation_counters();
            assert!(
                n["pkm_crosscheck_systems"] > 0,
                "{label}: {name} m=3 crosschecked"
            );
            assert_eq!(
                n.get("pkm_crosscheck_disagreements").copied().unwrap_or(0),
                0,
                "{label}: {name} m=3 solution sets equal the grid's"
            );
        }
        for o in [&chain, &full] {
            let n = o.relation_counters();
            assert_eq!(
                n.get("pkm_crosscheck_disagreements").copied().unwrap_or(0),
                0,
                "{label}"
            );
            let tot = o.solver_totals().unwrap();
            // A tiny Boolean system can be decided by the preprocessing alone
            // (zero elimination multiply-adds), so only the calls are required.
            assert!(
                tot.calls > 0,
                "{label}: F4 calls (calls {}, ops {})",
                tot.calls,
                tot.ops
            );
        }
    }

    /// `m = 3` on PKM's isogeny tower, both presentations.
    #[test]
    fn isogeny_tower_m3_agrees_with_grid() {
        use crate::cryptanalysis::ic_framework::prime_tower::{
            isogeny_tower, AuxFamily, PrimeIsogenyBase,
        };
        let inst = instance();
        let t = 3;
        let b = PrimeIsogenyBase { instance: &inst };
        let mut params = Params::default();
        params.set("t", t.to_string());
        let fb = b
            .build(&ctx(&inst), &params, &mut GroupOps::default())
            .expect("isogeny base");
        let tower =
            isogeny_tower(inst.curve.p, t, 0, AuxFamily::Any, &mut GroupOps::default()).unwrap();
        let steps: Vec<(u64, u64)> = tower.steps.iter().map(|s| (s.xi, s.tau)).collect();
        let (v, c) = (tower.v.clone(), tower.c);
        agrees_with_grid_m3(
            &inst,
            &fb,
            &|| PkmSemaevOracle::new_isogeny(3, t, v.clone(), steps.clone(), c),
            "isogeny m=3",
            "",
        );
    }

    /// `m = 3` on the bit form, with and without hybrid guessing.
    #[test]
    fn bit_interval_m3_agrees_with_grid() {
        use crate::cryptanalysis::ic_boundary::prime_factor_base;
        let inst = instance();
        let fb = prime_factor_base(&inst, 4);
        let max = *fb.abscissa_list.iter().max().unwrap();
        let t = 64 - max.leading_zeros();
        for extra in ["", ",guess=1", ",guess=2"] {
            agrees_with_grid_m3(
                &inst,
                &fb,
                &|| PkmSemaevOracle::new_bits(3, t, 0),
                &format!("bits m=3{extra}"),
                extra,
            );
        }
    }

    /// A prime-order curve `y² = x³ + x + b` over a prime near 1000, found
    /// by counting points: small enough that a whole pipeline needs a few
    /// dozen F4 calls.
    fn small_prime_order_instance() -> PrimeInstance {
        let is_prime = |n: u64| {
            n > 1
                && (2..)
                    .take_while(|d| d * d <= n)
                    .all(|d| !n.is_multiple_of(d))
        };
        for p in (1009u64..1200).filter(|&p| is_prime(p)) {
            for b in 1..p {
                let curve = PrimeCurve { p, a: 1, b };
                if (4 + 27 * b % p * b) % p == 0 {
                    continue;
                }
                let n = (p + 1) as i64
                    + (0..p)
                        .map(|x| i64::from(curve.legendre(curve.rhs(x))))
                        .sum::<i64>();
                let n = n as u64;
                if !is_prime(n) {
                    continue;
                }
                let (x, y) = (1..p)
                    .find_map(|x| curve.sqrt(curve.rhs(x)).filter(|&y| y != 0).map(|y| (x, y)))
                    .expect("a point of order n");
                return PrimeInstance {
                    name: format!("small-p{p}-b{b}"),
                    curve,
                    group_order: n,
                    r: n,
                    cofactor: 1,
                    generator: (x, y),

                    representation: None,
                };
            }
        }
        panic!("no prime-order curve in range")
    }

    /// The two arms of the sweeper's `prime-algebraic` space, end to end
    /// through `from_spec` (the constructor ecbench and `ic bench` share):
    /// Semaev's naive interval `prime-abscissa:below=2^T` with `bits=T`, and
    /// PKM's auxiliary-curve tower `prime-isogeny`.  Both recover the
    /// planted logarithm, and the naive base is exactly the carriers below
    /// `2^T`.
    #[test]
    fn both_prime_algebraic_arms_solve_through_from_spec() {
        use crate::cryptanalysis::ic_boundary::Calibration;
        use crate::cryptanalysis::ic_framework::plugins::PrimeAbscissaBase;
        use crate::cryptanalysis::ic_framework::prime_tower::PrimeIsogenyBase;
        use crate::cryptanalysis::ic_framework::stages::Targets;
        use crate::cryptanalysis::ic_framework::{run_pipeline, PipelineSpec};
        let inst = small_prime_order_instance();
        let curve = &inst.curve;
        let mut ops = GroupOps::default();
        let planted = 1 + 7919 % (inst.r - 1);
        let target = curve.mul(&mut ops, inst.generator_point(), planted);
        let ictx = InstanceCtx {
            group: curve,
            generator: inst.generator_point(),
            target,
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        };

        let naive = PrimeAbscissaBase { instance: &inst };
        let (_, below) = Params::parse_spec("prime-abscissa:below=32").unwrap();
        let fb = naive.build(&ictx, &below, &mut ops).unwrap();
        let carriers: Vec<u64> = (1..32)
            .filter(|&x| curve.legendre(curve.rhs(x)) >= 0)
            .collect();
        let mut got = fb.abscissa_list.clone();
        got.sort_unstable();
        assert_eq!(got, carriers);
        let (_, both) = Params::parse_spec("prime-abscissa:below=32,size=4").unwrap();
        assert!(naive.build(&ictx, &both, &mut ops).is_err());

        let arms: [(&str, &str, &dyn FactorBaseBuilder<PrimeCurve>); 2] = [
            (
                "prime-abscissa:below=32",
                "pkm-semaev:m=2,bits=5,lo=0",
                &naive,
            ),
            (
                "prime-isogeny:t=4,seed=0,aux=ordinary",
                "pkm-semaev:m=2",
                &PrimeIsogenyBase { instance: &inst },
            ),
        ];
        for (fb_spec, or_spec, builder) in arms {
            for engine in ["f4", "scan"] {
                let (fb_name, factor_base_params) = Params::parse_spec(fb_spec).unwrap();
                let (oracle, oracle_params) =
                    Params::parse_spec(&format!("{or_spec},engine={engine}")).unwrap();
                let spec = PipelineSpec {
                    factor_base: fb_name,
                    factor_base_params,
                    oracle,
                    oracle_params,
                    targets: Targets::Random,
                    linalg: "incremental-gauss".into(),
                    max_trials: 20_000,
                    seed: 11,
                    ..Default::default()
                };
                let mut o = PkmSemaevOracle::from_spec(2, &spec, &inst).unwrap();
                let report = run_pipeline(
                    &ictx,
                    &spec,
                    builder,
                    &mut o,
                    planted,
                    &Calibration::default(),
                    Some(1.0),
                )
                .unwrap_or_else(|e| panic!("{fb_spec}: {e}"));
                assert!(report.verified, "{fb_spec} engine={engine}: {report:?}");
                assert_eq!(report.recovered, Some(planted));
            }
        }

        // A base the oracle cannot solve on is refused, not silently run.
        let spec = PipelineSpec {
            factor_base: "glv-orbit".into(),
            oracle: "pkm-semaev".into(),
            ..Default::default()
        };
        assert!(PkmSemaevOracle::from_spec(2, &spec, &inst).is_err());
    }

    /// The k = 20 Curve25519-family miniature of the T11 protocol
    /// (research/curve25519_leads_wave3_20261103/t11_ecbench_interval_base).
    fn prime_interval_k20() -> PrimeInstance {
        PrimeInstance {
            name: "c25519-k20".into(),
            curve: PrimeCurve {
                p: 1_048_573,
                a: 63_700,
                b: 872_826,
            },
            group_order: 1_049_624,
            r: 131_203,
            cofactor: 8,
            generator: (349_837, 122),

            representation: None,
        }
    }

    fn prime_interval_ctx(inst: &PrimeInstance) -> InstanceCtx<'_, PrimeCurve> {
        InstanceCtx {
            group: &inst.curve,
            generator: inst.generator_point(),
            target: inst.generator_point(),
            r: inst.r,
            cofactor: inst.cofactor,
            group_order: inst.group_order,
            name: inst.name.clone(),
            field_degree: None,
        }
    }

    fn prime_interval_build(
        inst: &PrimeInstance,
        spec: &str,
    ) -> Result<FactorBase<PrimePoint>, String> {
        let (_, params) = Params::parse_spec(spec).unwrap();
        PrimeIntervalBase { instance: inst }.build(
            &prime_interval_ctx(inst),
            &params,
            &mut GroupOps::default(),
        )
    }

    /// The frozen abscissa lists of `selection/frames.json` (t = 5).
    const PRIME_INTERVAL_FRAMES: [(u64, &[u64]); 3] = [
        (0, &[1, 2, 3, 8, 10, 11, 15, 18, 21, 22, 27]),
        (
            976_503,
            &[
                976503, 976504, 976505, 976507, 976508, 976509, 976512, 976513, 976515, 976516,
                976517, 976518, 976519, 976520, 976521, 976523, 976524, 976525, 976526, 976528,
                976529, 976531, 976532, 976534,
            ],
        ),
        (
            541_434,
            &[
                541434, 541436, 541437, 541439, 541442, 541444, 541445, 541446, 541450, 541454,
                541456, 541459, 541461, 541463, 541464, 541465,
            ],
        ),
    ];

    /// U1: the three frozen frames, column for column `bits_factor_base`.
    #[test]
    fn prime_interval_u1_frames_equal_bits_factor_base() {
        let inst = prime_interval_k20();
        for (lo, xs) in PRIME_INTERVAL_FRAMES {
            let fb = prime_interval_build(&inst, &format!("prime-interval:t=5,lo={lo}")).unwrap();
            assert_eq!(fb.columns, xs.len(), "lo = {lo}");
            assert_eq!(fb.abscissa_list, xs.to_vec(), "lo = {lo}");
            let bits = bits_factor_base(&inst, 5, lo);
            assert_eq!(fb.points, bits.points, "lo = {lo}");
            assert_eq!(fb.col_of, bits.col_of, "lo = {lo}");
            assert_eq!(fb.coef_of, bits.coef_of, "lo = {lo}");
        }
        assert_eq!(PRIME_INTERVAL_FRAMES.map(|(_, xs)| xs.len()), [11, 24, 16]);
    }

    /// U2: lo = 0 is `prime-abscissa:below=32` (x = 0 carries no point).
    #[test]
    fn prime_interval_u2_lo0_equals_prime_abscissa_below() {
        use crate::cryptanalysis::ic_framework::plugins::PrimeAbscissaBase;
        let inst = prime_interval_k20();
        let c = &inst.curve;
        assert_eq!(c.legendre(c.rhs(0)), -1, "x = 0 carries no point");
        let fb = prime_interval_build(&inst, "prime-interval:t=5,lo=0").unwrap();
        let (_, below) = Params::parse_spec("prime-abscissa:below=32").unwrap();
        let naive = PrimeAbscissaBase { instance: &inst }
            .build(&prime_interval_ctx(&inst), &below, &mut GroupOps::default())
            .unwrap();
        let keys = |f: &FactorBase<PrimePoint>| {
            let mut k: Vec<u64> = f.points.iter().map(|q| c.key(q)).collect();
            k.sort_unstable();
            k
        };
        assert_eq!(keys(&fb), keys(&naive));
        assert_eq!(fb.columns, naive.columns);
        assert_eq!(fb.abscissa_list, naive.abscissa_list);
    }

    /// U3 and U4: lo = 976503 is `explicit-x` on its 24 carriers, and the
    /// whole interval scan is charged.
    #[test]
    fn prime_interval_u3_u4_explicit_x_and_charging() {
        use crate::cryptanalysis::ic_framework::explicit_base::PrimeExplicitXBase;
        let inst = prime_interval_k20();
        let (lo, xs) = PRIME_INTERVAL_FRAMES[1];
        let fb = prime_interval_build(&inst, &format!("prime-interval:t=5,lo={lo}")).unwrap();
        let list: Vec<String> = xs.iter().map(|x| x.to_string()).collect();
        let (_, ex) = Params::parse_spec(&format!("explicit-x:xs={}", list.join(";"))).unwrap();
        let explicit = PrimeExplicitXBase
            .build(&prime_interval_ctx(&inst), &ex, &mut GroupOps::default())
            .unwrap();
        assert_eq!(fb.points, explicit.points);
        assert_eq!(fb.col_of, explicit.col_of);
        assert_eq!(fb.coef_of, explicit.coef_of);
        assert_eq!(fb.columns, explicit.columns);
        assert_eq!(fb.cost.get("abscissae_scanned"), 32);
        assert_eq!(fb.cost.get("legendre_symbols"), 32);
        assert_eq!(fb.cost.get("sqrt_solves"), 24);
        assert_eq!(
            fb.cost.work_native.get("counted:base_index_builds"),
            Some(&1)
        );
    }

    /// U5: malformed specs and an oracle that disagrees with the base are
    /// refused; the same parameters given twice are accepted.
    #[test]
    fn prime_interval_u5_rejections() {
        use crate::cryptanalysis::ic_framework::stages::Targets;
        use crate::cryptanalysis::ic_framework::PipelineSpec;
        let inst = prime_interval_k20();
        for bad in [
            "prime-interval",
            "prime-interval:lo=5",
            "prime-interval:t=0",
            "prime-interval:t=20",
            "prime-interval:t=64",
            "prime-interval:t=5,lo=1048573",
            "prime-interval:t=5,size=3",
        ] {
            assert!(prime_interval_build(&inst, bad).is_err(), "{bad}");
        }
        // A width-2 interval of the small fixture with no carrier.
        let small = small_prime_order_instance();
        let c = &small.curve;
        let lo = (0..c.p - 1)
            .find(|&x| c.legendre(c.rhs(x)) < 0 && c.legendre(c.rhs(x + 1)) < 0)
            .expect("two consecutive non-carriers");
        let err = prime_interval_build(&small, &format!("prime-interval:t=1,lo={lo}"));
        assert!(err.is_err());

        let spec = |fb: &str, or: &str| {
            let (factor_base, factor_base_params) = Params::parse_spec(fb).unwrap();
            let (oracle, oracle_params) = Params::parse_spec(or).unwrap();
            PipelineSpec {
                factor_base,
                factor_base_params,
                oracle,
                oracle_params,
                targets: Targets::Random,
                ..Default::default()
            }
        };
        for (fb, or, ok) in [
            ("prime-interval:t=5", "pkm-semaev:m=2,bits=4", false),
            ("prime-interval:t=5,lo=0", "pkm-semaev:m=2,lo=1", false),
            (
                "prime-interval:t=5,lo=976503",
                "pkm-semaev:m=2,bits=5,lo=976503",
                true,
            ),
            (
                "prime-interval:t=5,lo=976503",
                "pkm-semaev:m=2,mode=full,guess=3",
                true,
            ),
            ("prime-interval:t=5,lo=7,x=1", "pkm-semaev:m=2", false),
        ] {
            let got = PkmSemaevOracle::from_spec(2, &spec(fb, or), &inst);
            assert_eq!(got.is_ok(), ok, "{fb} with {or}");
        }
    }

    /// U6: an end-to-end pipeline solve on the small prime fixture through
    /// `from_spec`, with the interval read from the base.
    #[test]
    fn prime_interval_u6_pipeline_solves() {
        use crate::cryptanalysis::ic_boundary::Calibration;
        use crate::cryptanalysis::ic_framework::stages::Targets;
        use crate::cryptanalysis::ic_framework::{run_pipeline, PipelineSpec};
        let inst = small_prime_order_instance();
        let curve = &inst.curve;
        let mut ops = GroupOps::default();
        let planted = 1 + 7919 % (inst.r - 1);
        let target = curve.mul(&mut ops, inst.generator_point(), planted);
        let mut ictx = prime_interval_ctx(&inst);
        ictx.target = target;
        let fb_spec = "prime-interval:t=5,lo=500";
        let (factor_base, factor_base_params) = Params::parse_spec(fb_spec).unwrap();
        let (oracle, oracle_params) =
            Params::parse_spec("pkm-semaev:m=2,mode=full,guess=1").unwrap();
        let spec = PipelineSpec {
            factor_base,
            factor_base_params,
            oracle,
            oracle_params,
            targets: Targets::Random,
            linalg: "incremental-gauss".into(),
            max_trials: 20_000,
            seed: 11,
            ..Default::default()
        };
        let mut o = PkmSemaevOracle::from_spec(2, &spec, &inst).unwrap();
        let report = run_pipeline(
            &ictx,
            &spec,
            &PrimeIntervalBase { instance: &inst },
            &mut o,
            planted,
            &Calibration::default(),
            Some(1.0),
        )
        .unwrap_or_else(|e| panic!("{fb_spec}: {e}"));
        assert!(report.verified, "{report:?}");
        assert_eq!(report.recovered, Some(planted));
    }

    /// A small Montgomery miniature `y² = x³ + A x² + x` over `p ≡ 5 (8)`
    /// with `A² − 4` a non-residue (so `T₀ = (0, 0)` is the only rational
    /// 2-torsion point), in short Weierstrass form `x_W = u + A/3`.
    /// Returns the instance and `A/3`.
    fn montgomery_instance() -> (PrimeInstance, u64) {
        montgomery_instance_from(10_007)
    }

    /// `montgomery_instance` over the first admissible prime at or above
    /// `p_min`.
    fn montgomery_instance_from(p_min: u64) -> (PrimeInstance, u64) {
        let is_prime = |n: u64| {
            n > 1
                && (2..)
                    .take_while(|d| d * d <= n)
                    .all(|d| !n.is_multiple_of(d))
        };
        let p = (p_min..).find(|&n| n % 8 == 5 && is_prime(n)).unwrap();
        let leg = |v: u64| crate::cryptanalysis::residual_walk::pow_mod(v % p, (p - 1) / 2, p);
        let inv = |v: u64| crate::cryptanalysis::residual_walk::pow_mod(v % p, p - 2, p);
        let am = (3u64..).find(|&am| leg(am * am + p - 4) == p - 1).unwrap();
        let third = inv(3);
        let a = subm(1, mulm(mulm(am, am, p), third, p), p);
        let b = subm(
            mulm(mulm(2, mulm(am, mulm(am, am, p), p), p), inv(27), p),
            mulm(am, third, p),
            p,
        );
        let curve = PrimeCurve { p, a, b };
        let mut n = 1i64; // infinity
        let mut gen = None;
        for x in 0..p {
            let rhs = curve.rhs(x);
            match curve.legendre(rhs) {
                0 => n += 1,
                1 => {
                    n += 2;
                    if gen.is_none() && x > 2 {
                        gen = Some((x, curve.sqrt(rhs).unwrap()));
                    }
                }
                _ => {}
            }
        }
        let inst = PrimeInstance {
            name: "c25519-toy".into(),
            curve,
            group_order: n as u64,
            r: n as u64,
            cofactor: 1,
            generator: gen.unwrap(),

            representation: None,
        };
        (inst, mulm(am, third, p))
    }

    fn edwards_oracle(m: u32, t: u32, shift: Option<u64>) -> PkmSemaevOracle {
        let mut o = PkmSemaevOracle::new_edwards_bits(m, t);
        o.membership = Membership::EdwardsBits { shift };
        o
    }

    /// The shift is the unique rational root of `x³ + ax + b`, i.e. `A/3`.
    #[test]
    fn edwards_shift_is_the_two_torsion_abscissa() {
        let (inst, third) = montgomery_instance();
        assert_eq!(edwards_shift(&inst.curve).unwrap(), third);
        let c = &inst.curve;
        assert_eq!(c.rhs(third), 0, "T₀ is 2-torsion");
        // A curve with no rational root is refused.
        let bad = PrimeCurve {
            p: c.p,
            a: c.a,
            b: addm(c.b, 1, c.p),
        };
        if (0..c.p).all(|x| bad.rhs(x) != 0) {
            assert!(edwards_shift(&bad).is_err());
        }
    }

    /// Edwards bits, `m = 2`, on the Montgomery miniature with the derived
    /// shift: F4 against the grid and the exact decomposable set, with and
    /// without hybrid guessing.
    #[test]
    fn edwards_bits_form_agrees_with_grid() {
        let (inst, third) = montgomery_instance();
        for t in [4u32, 5] {
            let fb = edwards_factor_base(&inst, t, third);
            assert!(fb.columns >= 3, "t = {t} columns = {}", fb.columns);
            agrees_with_grid(
                &inst,
                &fb,
                &|| edwards_oracle(2, t, None),
                &format!("edwards t={t}"),
                "",
            );
            for g in 1..t.min(3) {
                agrees_with_grid(
                    &inst,
                    &fb,
                    &|| edwards_oracle(2, t, None),
                    &format!("edwards t={t} guess={g}"),
                    &format!(",guess={g}"),
                );
            }
        }
        // An explicit shift on a curve that is not Montgomery: the form is
        // a Möbius change of variable for any shift.
        let inst = instance();
        let fb = edwards_factor_base(&inst, 5, 5);
        agrees_with_grid(
            &inst,
            &fb,
            &|| edwards_oracle(2, 5, Some(5)),
            "edwards shift=5",
            "",
        );
        // A base outside the interval is refused.
        let (inst, third) = montgomery_instance();
        let fb = edwards_factor_base(&inst, 5, third);
        let (_, params) = Params::parse_spec("pkm-semaev:m=2").unwrap();
        assert!(edwards_oracle(2, 3, None)
            .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
            .is_err());
    }

    /// Edwards bits, `m = 3`: planted sums of three base points decompose
    /// under the chain, the full S₄ and the grid, and relations sum to the
    /// target.
    #[test]
    fn edwards_bits_m3_planted_decompositions() {
        let (inst, third) = montgomery_instance();
        let t = 3;
        let fb = edwards_factor_base(&inst, t, third);
        let (curve, mut rng) = (&inst.curve, StdRng::seed_from_u64(11));
        for spec in [
            "m=3",
            "m=3,mode=full",
            "m=3,engine=exhaustive",
            "m=3,guess=1",
        ] {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut o = edwards_oracle(3, t, None);
            o.prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
                .unwrap();
            let mut found = 0;
            for _ in 0..6 {
                let idx: Vec<usize> = (0..3).map(|_| rng.gen_range(0..fb.points.len())).collect();
                let target = sum(curve, &fb, &idx);
                if target.infinity {
                    continue;
                }
                let got = o
                    .decompose(
                        &ctx(&inst),
                        &fb,
                        &mut GroupOps::default(),
                        &mut OracleCounters::default(),
                        target,
                    )
                    .unwrap_or_else(|| panic!("{spec}: planted target not decomposed"));
                assert_eq!(sum(curve, &fb, &got), target, "{spec}");
                found += 1;
            }
            assert!(found > 0, "{spec}");
        }
    }

    // ── The T₀-invariant form (`t0-bits`) ────────────────────────────

    fn t0_oracle(m: u32, t: u32, lo: u64) -> PkmSemaevOracle {
        PkmSemaevOracle::new_t0_bits(m, t, lo)
    }

    /// Every rational point of the curve, `T₀` and `O` excluded.
    fn finite_points(curve: &PrimeCurve, skip_x: u64) -> Vec<PrimePoint> {
        let mut pts = Vec::new();
        for x in 0..curve.p {
            if x == skip_x {
                continue;
            }
            if let Some(y) = curve.sqrt(curve.rhs(x)) {
                pts.push(PrimePoint::affine(x, y));
                if y != 0 {
                    pts.push(PrimePoint::affine(x, curve.p - y));
                }
            }
        }
        pts
    }

    /// The quotient coefficients are those of the 2-isogenous curve: the
    /// x-map `x ↦ w + s` sends every rational point of `E` to an abscissa
    /// of a rational point of `y² = x³ + a₂x + b₂`, `T₀` is the only point
    /// without an invariant, and translation by `T₀` fixes `w`.
    #[test]
    fn t0_quotient_is_the_two_isogenous_curve() {
        let (inst, third) = montgomery_instance_from(211);
        let curve = &inst.curve;
        let q = T0Quotient::new(curve, third);
        assert_eq!(curve.rhs(third), 0, "T₀ is 2-torsion");
        assert_eq!(q.d, 1, "Montgomery B = 1: translation by T₀ is z ↦ 1/z");
        let quot = PrimeCurve {
            p: curve.p,
            a: q.a2,
            b: q.b2,
        };
        let t0 = PrimePoint::affine(third, 0);
        let mut seen = 0;
        for pt in finite_points(curve, third) {
            let w = q.w_of(pt.x).expect("finite point other than T₀");
            assert!(
                quot.sqrt(quot.rhs(addm(w, q.s, curve.p))).is_some(),
                "w + s is the abscissa of a rational point of E/<T₀>"
            );
            let shifted = curve.add(&mut GroupOps::default(), pt, t0);
            if !shifted.infinity {
                assert_eq!(q.w_of(shifted.x), Some(w), "w is T₀-invariant");
            }
            assert!(q.abscissae_of(curve, w).contains(&pt.x), "w lifts back");
            seen += 1;
        }
        assert!(seen > 100);
        assert_eq!(q.w_of(third), None);
    }

    /// The symmetrisation: with `d = 1`, `N(w₁, w₂, w₃) · z₂²z₃² =
    /// S₃(z₁, z₂, z₃) · S₃(1/z₁, z₂, z₃)` for every `z` (here every triple
    /// of a sample, including values with no point above them), so `N` is
    /// `S₃` times its `T₀`-image, a polynomial in the invariants only.
    /// Together with the baseline's `S₃(1/z₁, 1/z₂, z₃) = S₃/(z₁z₂)²` this
    /// is the T₀ identity in the invariant variables.
    #[test]
    fn t0_symmetrised_polynomial_is_s3_times_its_t0_image() {
        let (inst, third) = montgomery_instance_from(211);
        let curve = &inst.curve;
        let p = curve.p;
        let q = T0Quotient::new(curve, third);
        let s3x = |z1: u64, z2: u64, z3: u64| {
            let c = |z: u64| Pol::constant(1, addm(z, third, p), p);
            let v = s3(&c(z1), &c(z2), &c(z3), curve.a, curve.b, p);
            v.terms.values().next().copied().unwrap_or(0)
        };
        let inv = |v: u64| crate::cryptanalysis::residual_walk::pow_mod(v, p - 2, p);
        let mut rng = StdRng::seed_from_u64(5);
        let mut nonzero = 0;
        for _ in 0..4000 {
            let z: Vec<u64> = (0..3).map(|_| rng.gen_range(1..p)).collect();
            let w: Vec<u64> = z.iter().map(|&z| addm(z, inv(z), p)).collect();
            let lhs = mulm(
                q.sym_s3(w[0], w[1], w[2]),
                mulm(mulm(z[1], z[1], p), mulm(z[2], z[2], p), p),
                p,
            );
            let rhs = mulm(s3x(z[0], z[1], z[2]), s3x(inv(z[0]), z[1], z[2]), p);
            assert_eq!(lhs, rhs, "z = {z:?}");
            nonzero += u64::from(rhs != 0);
            // The baseline's identity, here as a regression of the helper.
            assert_eq!(
                mulm(
                    s3x(inv(z[0]), inv(z[1]), z[2]),
                    mulm(mulm(z[0], z[0], p), mulm(z[1], z[1], p), p),
                    p
                ),
                s3x(z[0], z[1], z[2])
            );
        }
        assert!(nonzero > 3000);
    }

    /// The symmetrised polynomial vanishes exactly on the valid `w`-triples:
    /// `N(w₁, w₂, w₃) = 0` iff there are points `P_i` over the `w_i` (of the
    /// whole curve, `T₀`-shifts included) with `P₃ = ±P₁ ± P₂`.  Exhaustive
    /// over all triples of invariants of a 229-element field.
    #[test]
    fn t0_symmetrised_polynomial_vanishes_exactly_on_valid_w_triples() {
        use std::collections::{BTreeMap, BTreeSet};
        let (inst, third) = montgomery_instance_from(229);
        let curve = &inst.curve;
        let q = T0Quotient::new(curve, third);
        let pts = finite_points(curve, third);
        let w_of = |pt: &PrimePoint| q.w_of(pt.x).unwrap();
        let mut ops = GroupOps::default();
        // valid[(w1, w2)] = the w of every finite P1 ± P2 (not O, not T₀).
        let mut valid: BTreeMap<(u64, u64), BTreeSet<u64>> = BTreeMap::new();
        for p1 in &pts {
            for p2 in &pts {
                for s in [
                    curve.add(&mut ops, *p1, *p2),
                    curve.add(&mut ops, *p1, curve.neg(*p2)),
                ] {
                    if s.infinity || s.x == third {
                        continue;
                    }
                    valid
                        .entry((w_of(p1), w_of(p2)))
                        .or_default()
                        .insert(w_of(&s));
                }
            }
        }
        let ws: BTreeSet<u64> = pts.iter().map(w_of).collect();
        assert!(ws.len() > 30, "{} invariants", ws.len());
        let (mut zeros, mut triples) = (0usize, 0usize);
        for &w1 in &ws {
            for &w2 in &ws {
                let ok = valid.get(&(w1, w2));
                for &w3 in &ws {
                    let is_valid = ok.is_some_and(|s| s.contains(&w3));
                    let vanishes = q.sym_s3(w1, w2, w3) == 0;
                    assert_eq!(vanishes, is_valid, "w = ({w1}, {w2}, {w3})");
                    zeros += usize::from(vanishes);
                    triples += 1;
                }
            }
        }
        assert!(zeros > 100 && zeros < triples / 2, "{zeros} of {triples}");
    }

    /// The degree claim of the note, as measured on the polynomials the
    /// oracle builds: the symmetrised `S₃` has degree 2 in each summand and
    /// total degree 4, exactly like `S₃` itself.
    #[test]
    fn t0_symmetrised_degree_equals_plain_degree() {
        let (inst, third) = montgomery_instance_from(211);
        let p = inst.curve.p;
        let q = T0Quotient::new(&inst.curve, third);
        let n = 3;
        let v = |i| Pol::var(n, i);
        let plain = s3(&v(0), &v(1), &v(2), inst.curve.a, inst.curve.b, p);
        let sym = s3(&v(0), &v(1), &v(2), q.a2, q.b2, p);
        let deg = |f: &Pol, i: usize| f.terms.keys().map(|e| e[i]).max().unwrap();
        let tot = |f: &Pol| f.terms.keys().map(|e| e.iter().sum::<u32>()).max().unwrap();
        for i in 0..3 {
            assert_eq!(deg(&plain, i), 2);
            assert_eq!(deg(&sym, i), 2);
        }
        assert_eq!((tot(&plain), tot(&sym)), (4, 4));
    }

    /// `t0-bits`, `m = 2`, on the Montgomery miniature: F4 against the grid
    /// and the exact decomposable set of the T₀-closed base, with and without
    /// hybrid guessing, for two intervals, one not starting at 0.  Every
    /// returned relation is re-summed to the target by `agrees_with_grid`.
    #[test]
    fn t0_bits_form_agrees_with_grid() {
        let (inst, third) = montgomery_instance();
        let q = T0Quotient::new(&inst.curve, third);
        for (t, lo) in [(5u32, 0u64), (6, 0), (5, 37)] {
            let fb = t0_factor_base(&inst, &q, t, lo);
            assert!(
                fb.columns >= 8,
                "t = {t} lo = {lo} columns = {}",
                fb.columns
            );
            agrees_with_grid_skipping(
                &inst,
                &fb,
                &|| t0_oracle(2, t, lo),
                &format!("t0 t={t} lo={lo}"),
                "",
                Some(third),
            );
            for g in 1..t.min(3) {
                agrees_with_grid_skipping(
                    &inst,
                    &fb,
                    &|| t0_oracle(2, t, lo),
                    &format!("t0 t={t} lo={lo} guess={g}"),
                    &format!(",guess={g}"),
                    Some(third),
                );
            }
        }
        // A base outside the interval is refused.
        let fb = t0_factor_base(&inst, &q, 5, 0);
        let (_, params) = Params::parse_spec("pkm-semaev:m=2").unwrap();
        assert!(t0_oracle(2, 3, 0)
            .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
            .is_err());
    }

    /// The lift-back and the native work are on the counters: one target
    /// inversion per target, the base map in the set-up ledger, and every
    /// lift re-adds points on the group counter.
    #[test]
    fn t0_bits_counts_its_lift_and_native_work() {
        let (inst, third) = montgomery_instance();
        let q = T0Quotient::new(&inst.curve, third);
        let fb = t0_factor_base(&inst, &q, 6, 0);
        let (_, params) = Params::parse_spec("pkm-semaev:m=2").unwrap();
        let mut o = t0_oracle(2, 6, 0);
        o.prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
            .unwrap();
        let setup = o.setup_native();
        assert_eq!(setup["pkm_t0_base_inversions"], fb.columns as u64);
        assert_eq!(setup["pkm_t0_shift"], third);
        let mut rng = StdRng::seed_from_u64(3);
        let (mut ops, mut targets, mut found) = (GroupOps::default(), 0u64, 0u64);
        for _ in 0..20 {
            let idx: Vec<usize> = (0..2).map(|_| rng.gen_range(0..fb.points.len())).collect();
            let target = sum(&inst.curve, &fb, &idx);
            if target.infinity || target.x == third {
                continue;
            }
            targets += 1;
            let got = o.decompose(
                &ctx(&inst),
                &fb,
                &mut ops,
                &mut OracleCounters::default(),
                target,
            );
            let idx = got.expect("planted sum decomposes");
            assert_eq!(sum(&inst.curve, &fb, &idx), target);
            found += 1;
        }
        let n = o.relation_counters();
        assert_eq!(n["pkm_t0_target_inversions"], targets);
        assert_eq!(found, targets);
        assert!(n["pkm_t0_lift_choices_tried"] >= found);
        assert!(ops.adds + ops.doubles > 0, "the lift is charged");
    }

    /// `t0-bits`, `m = 3`: planted sums of three base points decompose
    /// under the chain, the full S₄ and the grid, and relations sum to the
    /// target (the parity of `T₀` shifts is covered by the two lift choices).
    #[test]
    fn t0_bits_m3_planted_decompositions() {
        let (inst, third) = montgomery_instance();
        let q = T0Quotient::new(&inst.curve, third);
        let t = 4;
        let fb = t0_factor_base(&inst, &q, t, 0);
        assert!(fb.points.len() >= 8, "{} points", fb.points.len());
        let (curve, mut rng) = (&inst.curve, StdRng::seed_from_u64(11));
        for spec in [
            "m=3",
            "m=3,mode=full",
            "m=3,engine=exhaustive",
            "m=3,guess=1",
        ] {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut o = t0_oracle(3, t, 0);
            o.prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
                .unwrap();
            let mut found = 0;
            for _ in 0..6 {
                let idx: Vec<usize> = (0..3).map(|_| rng.gen_range(0..fb.points.len())).collect();
                let target = sum(curve, &fb, &idx);
                if target.infinity || target.x == third {
                    continue;
                }
                let got = o
                    .decompose(
                        &ctx(&inst),
                        &fb,
                        &mut GroupOps::default(),
                        &mut OracleCounters::default(),
                        target,
                    )
                    .unwrap_or_else(|| panic!("{spec}: planted target not decomposed"));
                assert_eq!(sum(curve, &fb, &got), target, "{spec}");
                found += 1;
            }
            assert!(found > 0, "{spec}");
        }
    }

    /// The oracle refuses a base that is not its tower.
    #[test]
    fn refuses_a_foreign_base() {
        let inst = instance();
        let fb = base(&inst, 3);
        let (_, params) = Params::parse_spec("pkm-semaev:m=3").unwrap();
        let mut o = PkmSemaevOracle::new(3, 2, 1);
        let err = o
            .prepare(&ctx(&inst), &fb, &params, &mut GroupOps::default())
            .unwrap_err();
        assert!(err.contains("not in g·μ"), "{err}");
    }

    /// A small curve `y² = x³ − 3x + b` over `F_10007` with `#E = h·r`,
    /// `r` prime, `h ∈ {8, 4}` and the whole `E[h]` rational, found by a
    /// fixed search so the test is deterministic.  Returns the instance and
    /// the brute-force `E[h]` (every point killed by `h`).
    fn cofactor_instance() -> (PrimeInstance, Vec<PrimePoint>) {
        let p = 10_007u64;
        let is_prime = |n: u64| {
            n > 1
                && (2..)
                    .take_while(|d| d * d <= n)
                    .all(|d| !n.is_multiple_of(d))
        };
        for b in 1..p {
            let curve = PrimeCurve { p, a: p - 3, b };
            let mut pts = vec![];
            for x in 0..p {
                let rhs = curve.rhs(x);
                if curve.legendre(rhs) >= 0 {
                    if let Some(y) = curve.sqrt(rhs) {
                        pts.push(PrimePoint::affine(x, y));
                        if y != 0 {
                            pts.push(PrimePoint::affine(x, p - y));
                        }
                    }
                }
            }
            let n = pts.len() as u64 + 1;
            for h in [8u64, 4] {
                if !n.is_multiple_of(h) || !is_prime(n / h) || n / h < 500 {
                    continue;
                }
                let r = n / h;
                let mut ops = GroupOps::default();
                let torsion: Vec<PrimePoint> = std::iter::once(curve.identity())
                    .chain(
                        pts.iter()
                            .copied()
                            .filter(|&q| curve.mul(&mut ops, q, h).infinity),
                    )
                    .collect();
                if torsion.len() as u64 != h {
                    continue;
                }
                let gen = pts
                    .iter()
                    .map(|&q| curve.mul(&mut ops, q, h))
                    .find(|q| !q.infinity)
                    .unwrap();
                let inst = PrimeInstance {
                    name: format!("cof{h}-b{b}"),
                    curve,
                    group_order: n,
                    r,
                    cofactor: h,
                    generator: (gen.x, gen.y),

                    representation: None,
                };
                return (inst, torsion);
            }
        }
        panic!("no cofactor curve found");
    }

    /// `lifts=1`: the verdict is "R + K decomposes for some K in E[h]"
    /// (brute force over the whole torsion), every relation is accepted
    /// by the pipeline's rule, the fiber is charged to set-up, and `h = 1`
    /// is unchanged.
    #[test]
    fn cofactor_lifts_match_the_brute_force_fiber() {
        use crate::cryptanalysis::ic_boundary::prime_factor_base;
        let (inst, torsion) = cofactor_instance();
        let curve = &inst.curve;
        let h = inst.cofactor;
        let fb = prime_factor_base(&inst, 20);
        let max = *fb.abscissa_list.iter().max().unwrap();
        let t = 64 - max.leading_zeros();
        let decomposable = decomposable_points(curve, &fb, 2, &mut GroupOps::default());
        let c = InstanceCtx {
            cofactor: inst.cofactor,
            ..ctx(&inst)
        };
        let prep = |spec: &str| {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut o = PkmSemaevOracle::new_bits(2, t, 0);
            let mut setup = GroupOps::default();
            o.prepare(&c, &fb, &params, &mut setup).expect("prepare");
            (o, setup)
        };
        let (mut blind, setup0) = prep("m=2,mode=full");
        let (mut lifted, setup1) = prep("m=2,mode=full,lifts=1");
        let (mut lifted_g, _) = prep("m=2,mode=full,lifts=1,guess=1");
        assert_eq!(setup0.adds + setup0.doubles, 0, "lifts=0 has no set-up");
        assert!(setup1.adds + setup1.doubles > 0, "the fiber is charged");
        let native = lifted.setup_native();
        assert_eq!(native["pkm_fiber_size"], h);
        assert_eq!(native["pkm_fiber_complete"], 1);
        // The pipeline's row: Σ coef·x_col = h·a (mod r), x_col the
        // logarithm to base G of the projected column point [h]P_col.
        let mut ops = GroupOps::default();
        let mut dlog = std::collections::HashMap::new();
        let mut acc = curve.identity();
        let g = inst.generator_point();
        for j in 0..inst.r {
            dlog.insert(curve.key(&acc), j);
            acc = curve.add(&mut ops, acc, g);
        }
        // One unknown per column: the logarithm of the coef-1 member [h]P_c
        // (its negation carries coef r - 1 on the same unknown).
        let mut col_log = vec![0u64; fb.columns];
        for i in 0..fb.points.len() {
            if fb.coef_of[i] == 1 {
                col_log[fb.col_of[i]] = dlog[&curve.key(&curve.mul(&mut ops, fb.points[i], h))];
            }
        }
        let mut rng = StdRng::seed_from_u64(77);
        let (mut blind_hits, mut lift_hits, mut by_lift) = (0, 0, 0);
        for _ in 0..80u64 {
            let a = rng.gen_range(1..inst.r);
            let target = curve.mul(&mut ops, g, a);
            let truth_blind = decomposable.contains(&curve.key(&target));
            let truth_lift = torsion.iter().any(|&kk| {
                let s = curve.add(&mut ops, target, kk);
                decomposable.contains(&curve.key(&s))
            });
            let run = |o: &mut PkmSemaevOracle| {
                o.decompose(
                    &c,
                    &fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                )
            };
            assert_eq!(run(&mut blind).is_some(), truth_blind, "blind, a = {a}");
            for o in [&mut lifted, &mut lifted_g] {
                let got = run(o);
                assert_eq!(got.is_some(), truth_lift, "lifts verdict, a = {a}");
                if let Some(idx) = got {
                    // Sum = R + K for some K in E[h]: equal after projection.
                    let s = sum(curve, &fb, &idx);
                    let d = curve.add(&mut ops, s, curve.neg(target));
                    assert!(torsion.contains(&d), "sum - R is in E[h]");
                    assert_eq!(
                        curve.mul(&mut ops, s, h),
                        curve.mul(&mut ops, target, h),
                        "projected sum equals projected target"
                    );
                    let lhs = idx.iter().fold(0u128, |acc, &i| {
                        (acc + fb.coef_of[i] as u128 * col_log[fb.col_of[i]] as u128)
                            % inst.r as u128
                    });
                    assert_eq!(
                        lhs,
                        (h as u128 * a as u128) % inst.r as u128,
                        "row: Σ coef·x = h·a (mod r)"
                    );
                    if !truth_blind {
                        by_lift += 1;
                    }
                }
            }
            blind_hits += usize::from(truth_blind);
            lift_hits += usize::from(truth_lift);
        }
        eprintln!(
            "cofactor_lifts: h = {h}, 80 targets, blind decomposable {blind_hits}, lift-decomposable {lift_hits}, relations from a non-identity lift (both lift oracles) {by_lift}"
        );
        assert!(lift_hits > blind_hits, "lifts raise the yield");
        assert!(by_lift > 0, "some relations come only from a lift");
        assert!(lifted.relation_counters()["pkm_lift_hits_nonidentity"] > 0);
        assert!(
            lifted.solver_totals().unwrap().calls > blind.solver_totals().unwrap().calls,
            "every extra F4 call is charged"
        );

        // h = 1: the fiber is trivial and lifts=1 is the blind oracle.
        let inst1 = instance();
        let fb1 = base(&inst1, 3);
        let (_, p1) = Params::parse_spec("pkm-semaev:m=2,lifts=1").unwrap();
        let mut o1 = PkmSemaevOracle::new(2, 3, 1);
        o1.prepare(&ctx(&inst1), &fb1, &p1, &mut GroupOps::default())
            .unwrap();
        assert_eq!(o1.setup_native()["pkm_fiber_size"], 1);
        let mut o0 = oracle(&inst1, &fb1, 2, 3, "m=2");
        let mut rng = StdRng::seed_from_u64(5);
        for _ in 0..20 {
            let tg = inst1
                .curve
                .mul(&mut ops, inst1.generator_point(), rng.gen_range(1..inst1.r));
            let run = |o: &mut PkmSemaevOracle| {
                o.decompose(
                    &ctx(&inst1),
                    &fb1,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    tg,
                )
            };
            assert_eq!(run(&mut o1), run(&mut o0));
        }
        assert_eq!(
            o1.solver_totals().unwrap().calls,
            o0.solver_totals().unwrap().calls
        );
    }

    /// `lifts=2` (one shared F4 system per target): the verdicts and the
    /// relations equal `lifts=1`'s and the brute-force fiber's, on random
    /// and planted targets, with and without guessing and the F4 trace.
    #[test]
    fn shared_lift_system_matches_lifts_one_and_the_brute_force_fiber() {
        use crate::cryptanalysis::ic_boundary::prime_factor_base;
        let (inst, torsion) = cofactor_instance();
        let curve = &inst.curve;
        let h = inst.cofactor;
        let fb = prime_factor_base(&inst, 20);
        let max = *fb.abscissa_list.iter().max().unwrap();
        let t = 64 - max.leading_zeros();
        let decomposable = decomposable_points(curve, &fb, 2, &mut GroupOps::default());
        let c = InstanceCtx {
            cofactor: inst.cofactor,
            ..ctx(&inst)
        };
        let prep = |spec: &str| {
            let (_, params) = Params::parse_spec(&format!("pkm-semaev:{spec}")).unwrap();
            let mut o = PkmSemaevOracle::new_bits(2, t, 0);
            o.prepare(&c, &fb, &params, &mut GroupOps::default())
                .expect("prepare");
            o
        };
        let mut one = prep("m=2,mode=full,lifts=1");
        let mut shared = [
            prep("m=2,mode=full,lifts=2"),
            prep("m=2,mode=full,lifts=2,guess=1"),
            prep("m=2,mode=full,lifts=2,trace=1"),
        ];
        assert!(shared[0].shared, "the fiber is nontrivial: shared system");
        // h^{-1} mod r (r prime), to plant R with S = R + K.
        let mut hinv = 1u128;
        let (mut bsq, mut e) = (h as u128 % inst.r as u128, inst.r as u128 - 2);
        while e > 0 {
            if e & 1 == 1 {
                hinv = hinv * bsq % inst.r as u128;
            }
            bsq = bsq * bsq % inst.r as u128;
            e >>= 1;
        }
        let mut ops = GroupOps::default();
        let g = inst.generator_point();
        let mut rng = StdRng::seed_from_u64(99);
        // 3 random + 3 planted: the shared system solves at degree 8 to 10 on
        // this base (about 30 s per system); 52 targets took over 30 minutes.
        const RANDOM: usize = 3;
        const PLANTED: usize = 3;
        let mut targets = Vec::new();
        for _ in 0..RANDOM {
            targets.push(curve.mul(&mut ops, g, rng.gen_range(1..inst.r)));
        }
        let mut planted = 0;
        while planted < PLANTED {
            let (i, j) = (
                rng.gen_range(0..fb.points.len()),
                rng.gen_range(0..fb.points.len()),
            );
            let s = curve.add(&mut ops, fb.points[i], fb.points[j]);
            let ph = curve.mul(&mut ops, s, h);
            if ph.infinity {
                continue;
            }
            targets.push(curve.mul(&mut ops, ph, hinv as u64));
            planted += 1;
        }
        let (mut hits, mut calls_before) = (0, 0u64);
        for (n, &target) in targets.iter().enumerate() {
            let truth = torsion.iter().any(|&kk| {
                let s = curve.add(&mut ops, target, kk);
                decomposable.contains(&curve.key(&s))
            });
            if n >= RANDOM {
                assert!(truth, "planted target {n} is lift-decomposable");
            }
            let run = |o: &mut PkmSemaevOracle| {
                o.decompose(
                    &c,
                    &fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                )
            };
            let want = run(&mut one);
            assert_eq!(want.is_some(), truth, "lifts=1 verdict, target {n}");
            for o in shared.iter_mut() {
                let got = run(o);
                assert_eq!(got.is_some(), truth, "lifts=2 verdict, target {n}");
                if let Some(idx) = &got {
                    let s = sum(curve, &fb, idx);
                    let d = curve.add(&mut ops, s, curve.neg(target));
                    assert!(torsion.contains(&d), "sum - R is in E[h]");
                    assert_eq!(
                        curve.mul(&mut ops, s, h),
                        curve.mul(&mut ops, target, h),
                        "[h]sum = [h]R"
                    );
                    assert_eq!(&got, &want, "same relation as lifts=1");
                }
            }
            hits += usize::from(truth);
        }
        let calls = |o: &PkmSemaevOracle| o.solver_totals().unwrap().calls;
        calls_before += calls(&one);
        assert_eq!(
            calls(&shared[0]),
            targets.len() as u64,
            "one call per target"
        );
        assert_eq!(
            calls(&shared[2]),
            targets.len() as u64,
            "one call per target (trace)"
        );
        // Guessing: one call per branch reached (a non-refuted branch ends the
        // target), so between one and two calls per target with 2 branches.
        let g_calls = calls(&shared[1]);
        assert!(
            g_calls > targets.len() as u64 && g_calls <= 2 * targets.len() as u64,
            "guess=1: {g_calls} calls for {} targets",
            targets.len()
        );
        let nat = shared[0].relation_counters();
        assert!(
            nat["pkm_shared_poly_fp_mults_uncharged"] > 0,
            "P_R construction is listed"
        );
        assert_eq!(nat["pkm_shared_systems"], targets.len() as u64);
        eprintln!(
            "shared_lifts: {} targets, lift-decomposable {hits}, F4 calls lifts=1 {calls_before}, lifts=2 {}",
            targets.len(),
            calls(&shared[0])
        );
        assert!(hits > 0);

        // h = 1: lifts=2 is the blind oracle (no shared system).
        let inst1 = instance();
        let fb1 = base(&inst1, 3);
        let (_, p1) = Params::parse_spec("pkm-semaev:m=2,lifts=2").unwrap();
        let mut o1 = PkmSemaevOracle::new(2, 3, 1);
        o1.prepare(&ctx(&inst1), &fb1, &p1, &mut GroupOps::default())
            .unwrap();
        assert!(!o1.shared);
        let mut o0 = oracle(&inst1, &fb1, 2, 3, "m=2");
        for _ in 0..10 {
            let tg = inst1
                .curve
                .mul(&mut ops, inst1.generator_point(), rng.gen_range(1..inst1.r));
            let run = |o: &mut PkmSemaevOracle| {
                o.decompose(
                    &ctx(&inst1),
                    &fb1,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    tg,
                )
            };
            assert_eq!(run(&mut o1), run(&mut o0));
        }
    }

    /// Lead 1A-3 gate: with descent forced on every domain
    /// (`grid_crossover=0`, so `grid()` never decides a consistent system),
    /// the tower-basis root extraction misses no decomposition: its verdict
    /// equals the exact decomposable set on planted and random targets at
    /// `m = 3` (also against the grid engine) and at `m = 4`, where `grid()`
    /// does not exist and the exact set is the ground truth.
    #[test]
    fn descent_roots_match_ground_truth_at_m3() {
        descent_gate(3, 3, 12, 12);
    }

    /// `m = 4` half of the gate, on the `t = 2` tower (8 ring variables plus
    /// the chain unknowns) so the debug-profile F4 stays tractable.
    #[test]
    fn descent_roots_match_ground_truth_at_m4() {
        descent_gate(4, 2, 6, 4);
    }

    fn descent_gate(m: u32, t: u32, planted: u64, random: u64) {
        let inst = instance();
        let curve = &inst.curve;
        let fb = base(&inst, t);
        let g = inst.generator_point();
        {
            let exact = decomposable_points(curve, &fb, m, &mut GroupOps::default());
            let mut descent = oracle(&inst, &fb, m, t, &format!("m={m},grid_crossover=0"));
            let mut grid = (m == 3).then(|| oracle(&inst, &fb, 3, t, "m=3,engine=exhaustive"));
            let mut rng = StdRng::seed_from_u64(0x1a3 + u64::from(m));
            let mut hits = 0;
            for k in 0..planted + random {
                let target = if k < planted {
                    let idx: Vec<usize> =
                        (0..m).map(|_| rng.gen_range(0..fb.points.len())).collect();
                    sum(curve, &fb, &idx)
                } else {
                    let s = rng.gen_range(1..inst.r);
                    curve.mul(&mut GroupOps::default(), g, s)
                };
                if target.infinity {
                    continue;
                }
                let want = exact.contains(&curve.key(&target));
                eprintln!("descent gate m={m} t={t} target {k} want={want}");
                let got = descent.decompose(
                    &ctx(&inst),
                    &fb,
                    &mut GroupOps::default(),
                    &mut OracleCounters::default(),
                    target,
                );
                if let Some(idx) = &got {
                    assert_eq!(idx.len(), m as usize);
                    assert_eq!(sum(curve, &fb, idx), target, "m={m} target {k}");
                }
                assert_eq!(got.is_some(), want, "m={m}: descent verdict, target {k}");
                if let Some(gr) = grid.as_mut() {
                    let gv = gr
                        .decompose(
                            &ctx(&inst),
                            &fb,
                            &mut GroupOps::default(),
                            &mut OracleCounters::default(),
                            target,
                        )
                        .is_some();
                    assert_eq!(gv, got.is_some(), "m=3: grid against descent, target {k}");
                }
                hits += usize::from(want);
            }
            assert!(hits >= 3, "m={m}: planted targets must decompose ({hits})");
            let n = descent.relation_counters();
            assert_eq!(
                n.get("pkm_descent_deferred_to_grid").copied().unwrap_or(0),
                0
            );
            assert!(
                n.get("pkm_consistent_systems").copied().unwrap_or(0) >= hits as u64,
                "m={m}: descent decided the consistent systems"
            );
        }
    }
}
