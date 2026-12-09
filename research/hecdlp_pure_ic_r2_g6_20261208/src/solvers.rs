//! Pure Index-Calculus Solvers for Genus-6 General Ordinary Curves (`C_6 : y^2 = f_{13}(x)`):
//! - Frozen Round-1 Pure-IC Baselines:
//!   1. `Frozen-R1-Cantor-IC` (Cantor + Pellet + `x^p mod u` + CZ `0LP`)
//!   2. `Frozen-R1-Quad2LP-IC` (Berlekamp `6x6` + signed `Quad-1LP/2LP` gain graph)
//!   3. `Frozen-R1-OddPencilSieve-IC` (Odd-model degree-7 function-pencil sieve + Vieta `2LP`)
//! - Round-2 Pure-IC Leads:
//!   1. `R2-L1` (`solve_r2_l1_split_even_pade`): Balanced Split Even-Model `Y^2 = F_{14}(X)`
//!      Padé / Half-GCD degree-6 residual norm splitting + regulator column + `D_cap` 2-core.
//!   2. `R2-L2` (`solve_r2_l2_remainder_tree_ic` + batch crossover microbench): Bernstein
//!      Subproduct / Remainder-Tree `P_FB(x) mod T_U` batch smoothness oracle.
//!   3. `R2-L3` (`solve_r2_l3_gray_sieve`): Rank-1 Gray-Code Sliding-Window `U_3 -> U_4`
//!      split even-model sieve (`<= 2..3 fmul`/FB point) + Vieta `2LP` + `D_cap` 2-core + Wiedemann.
//!   4. `R2-L4` (`solve_r2_l4_order_free` + `D_cap` contraction bench): Order-Free Multi-Prime
//!      CRT Sparse Wiedemann recovering `ord(D_1)` directly from the sparse integer lattice.

use crate::curve::{assert_ordinary_general_g6, Div6, HypCurve6, SplitEvenModel6};
use crate::field::{
    build_inv_table, build_legendre_table, fp_add, fp_batch_invert, fp_mul, fp_neg, fp_sqr,
    fp_sqrt, fp_sub, r_add, r_inv, r_mul, r_neg, OpCounter, Rng64,
};
use crate::linalg::{
    backsubstitute_contracted_logs, contract_2core_dcap, nullspace_sparse_mod_r,
    recover_order_free_crt_wiedemann, sparse_wiedemann_nullvector, GainGraph2Lp,
};
use crate::poly::{
    berlekamp_quad_lp_split, build_factor_base_product, classify_remainder_leaf,
    is_irreducible_monic_quad, pellet_disc_symbol, poly_pow_x_mod, split_completely_pellet_cz,
    BatchSplitClass, Poly, QuadLpSplit, SubproductTree,
};
use std::collections::BTreeMap;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub arm: &'static str,
    pub d_hat: u128,
    pub verified: bool,
    pub ops: OpCounter,
    pub trials: u64,
    pub rel_0lp: u64,
    pub rel_1lp: u64,
    pub rel_2lp: u64,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub recovered_order: u128,
    pub fmul_per_fb_step: f64,
    pub wall_us: u64,
}

#[derive(Clone, Debug)]
pub struct RemainderTreeBatchBench {
    pub p: u64,
    pub batch_size: usize,
    pub n_candidates: usize,
    pub fb_size: usize,
    pub setup_fpm: u64,
    pub total_fpm: u64,
    pub fpm_per_candidate: f64,
    pub fpm_per_relation: f64,
    pub rel_0lp: u64,
    pub rel_deg1_1lp: u64,
    pub rel_deg1_2lp: u64,
    pub rel_quad_1lp: u64,
    pub rel_quad_2lp: u64,
    pub frozen_r1_quad2lp_fpm: u64,
    pub frozen_r1_rels: u64,
}

#[derive(Clone, Debug)]
pub struct DcapBenchRow {
    pub d_cap: usize,
    pub initial_lp_cols: usize,
    pub remaining_lp_cols: usize,
    pub active_cols: usize,
    pub active_rows: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub contraction_fpm: u64,
    pub wiedemann_fpm: u64,
    pub total_la_fpm: u64,
}

/// Programmatic coordinate-only input validation for every solver.
/// Rejects special/non-ordinary curves, off-curve divisors, out-of-subgroup divisors,
/// and enforces `|FB| < 0.5 * sqrt(r)` whenever `r_opt` is given.
#[allow(clippy::result_unit_err)]
pub fn validate_instance_inputs(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r_opt: Option<u128>,
    ops: &mut OpCounter,
) -> Result<Option<u128>, ()> {
    if assert_ordinary_general_g6(curve, None, r_opt).is_err() {
        return Err(());
    }
    if !curve.is_valid_divisor(d1, ops) || !curve.is_valid_divisor(d2, ops) {
        return Err(());
    }
    if curve.is_zero(d1) {
        return Err(());
    }
    if let Some(r) = r_opt {
        if r <= 2 {
            return Err(());
        }
        if !curve.is_zero(&curve.scalar_mul(r, d1, ops)) {
            return Err(());
        }
        if !curve.is_zero(&curve.scalar_mul(r, d2, ops)) {
            return Err(());
        }
    }
    if curve.is_zero(d2) {
        return Ok(Some(0));
    }
    if d1 == d2 {
        return Ok(Some(1));
    }
    Ok(None)
}

fn build_fb_lookup(p: u64, fb: &[(u64, u64)]) -> Vec<Option<(usize, u64)>> {
    let mut lut = vec![None; p as usize];
    for (i, &(x, y)) in fb.iter().enumerate() {
        lut[x as usize] = Some((i, y));
    }
    lut
}

/// Canonicalize an irreducible quadratic prime divisor `[Q_2(x), +-v(x) mod Q_2(x)]`
/// with explicit irreducibility check and 2-torsion handling (`sign = 0`).
pub fn canonicalize_quad_place(
    q: &Poly,
    v: &Poly,
    legendre: &[i8],
    ops: &mut OpCounter,
) -> Option<([u64; 4], i8)> {
    let p = q.p;
    if !is_irreducible_monic_quad(q, legendre, ops) {
        return None;
    }
    let vr = v.rem(q, ops);
    let v0 = vr.coeff(0);
    let v1 = vr.coeff(1);
    let q0 = q.coeff(0);
    let q1 = q.coeff(1);
    if v0 == 0 && v1 == 0 {
        return Some(([q0, q1, 0, 0], 0));
    }
    let nv0 = fp_neg(v0, p, ops);
    let nv1 = fp_neg(v1, p, ops);
    if (v1, v0) <= (nv1, nv0) {
        Some(([q0, q1, v0, v1], 1))
    } else {
        Some(([q0, q1, nv0, nv1], -1))
    }
}

/// Standard 16-step pseudo-random Cantor combination generator `[alpha] D_1 + [beta] D_2`
/// (purely for generating random Mumford divisors in IC relation collection).
struct CantorSampler {
    cur: Div6,
    alpha: u128,
    beta: u128,
    steps: Vec<(Div6, u128, u128)>,
}

impl CantorSampler {
    fn new(
        curve: &HypCurve6,
        d1: &Div6,
        d2: &Div6,
        r: u128,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Self {
        let mut steps = Vec::with_capacity(16);
        for _ in 0..16 {
            let sa = rng.nonzero_mod_r(r);
            let sb = rng.nonzero_mod_r(r);
            let ga = curve.scalar_mul(sa, d1, ops);
            let gb = curve.scalar_mul(sb, d2, ops);
            steps.push((curve.add(&ga, &gb, ops), sa, sb));
        }
        let alpha = rng.nonzero_mod_r(r);
        let beta = rng.nonzero_mod_r(r);
        let ga = curve.scalar_mul(alpha, d1, ops);
        let gb = curve.scalar_mul(beta, d2, ops);
        let cur = curve.add(&ga, &gb, ops);
        Self {
            cur,
            alpha,
            beta,
            steps,
        }
    }

    fn next(&mut self, curve: &HypCurve6, r: u128, rng: &mut Rng64, ops: &mut OpCounter) {
        let idx = (rng.next_u64() as usize) & 15;
        let (ref sd, sa, sb) = self.steps[idx];
        self.cur = curve.add(&self.cur, sd, ops);
        self.alpha = r_add(self.alpha, sa, r, ops);
        self.beta = r_add(self.beta, sb, r, ops);
    }
}

/// Solve sparse homogeneous linear system `M * ker == 0 (mod r)` with `D_cap` 2-core + Sparse
/// Wiedemann (falling back to exact sparse nullspace if Wiedemann misses due to rank > 1),
/// and extract `d_hat = mu / lam (mod r)` verified directly by `[d_hat] d1 == d2` on `Jac(C_6)`.
#[allow(clippy::too_many_arguments)]
fn extract_d_from_target_cols(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    rows: &[Vec<(usize, u128)>],
    n_cols: usize,
    col_d1: usize,
    col_d2: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<u128> {
    // Try Sparse Wiedemann first (O(nnz * n_cols))
    if let Some(ker) = sparse_wiedemann_nullvector(rows, n_cols, r, seed, ops) {
        let lam = ker[col_d1];
        let mu = ker[col_d2];
        if lam != 0 {
            let d_hat = r_mul(mu, r_inv(lam, r, ops), r, ops);
            if curve.scalar_mul(d_hat, d1, ops) == *d2 {
                return Some(d_hat);
            }
        }
    }
    // Exact sparse elimination fallback when nullspace dimension >= 2
    let ns = nullspace_sparse_mod_r(rows, n_cols, r, ops);
    for ker in &ns {
        let lam = ker[col_d1];
        let mu = ker[col_d2];
        if lam != 0 {
            let d_hat = r_mul(mu, r_inv(lam, r, ops), r, ops);
            if curve.scalar_mul(d_hat, d1, ops) == *d2 {
                return Some(d_hat);
            }
        }
    }
    None
}

// ── Frozen Baseline 1: Frozen-R1-Cantor-IC (Pellet + x^p mod u + CZ) ───

pub fn solve_frozen_r1_cantor_ic(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Frozen-R1-Cantor-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Frozen-R1-Cantor-IC", p, seed);
    let mut rng_cz = Rng64::from_tagged("Frozen-R1-Cantor-CZ", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let (fb, _weier) = curve.enumerate_points(&mut ops);
    let n_fb = fb.len();
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();
    if n_fb < 6 || fb_ratio >= 0.5 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let n_cols = n_fb + 2;
    let target_rows = n_cols + 14;

    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut rows: Vec<Vec<(usize, u128)>> = Vec::with_capacity(target_rows + 4);
    let mut trials = 0u64;
    let max_trials = (720u64 * (target_rows as u64) * 6).max(200_000);

    while rows.len() < target_rows && trials < max_trials {
        trials += 1;
        sampler.next(curve, r, &mut rng, &mut ops);
        if sampler.cur.u.deg() != 6 {
            continue;
        }
        if pellet_disc_symbol(&sampler.cur.u, &legendre, &mut ops) != 1 {
            continue;
        }
        if poly_pow_x_mod(p, &sampler.cur.u, &mut ops) != Poly::x_var(p) {
            continue;
        }
        let Some(roots) =
            split_completely_pellet_cz(&sampler.cur.u, &legendre, &mut rng_cz, &mut ops)
        else {
            continue;
        };
        if roots.len() != 6 {
            continue;
        }
        let mut row_map: BTreeMap<usize, u128> = BTreeMap::new();
        let mut ok = true;
        for &rx in &roots {
            let y_val = sampler.cur.v.eval(rx, &mut ops);
            if y_val == 0 {
                continue;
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
        row_map.insert(n_fb, r_neg(sampler.alpha, r, &mut ops));
        row_map.insert(n_fb + 1, r_neg(sampler.beta, r, &mut ops));
        let clean: Vec<(usize, u128)> = row_map.into_iter().filter(|&(_, v)| v != 0).collect();
        if !clean.is_empty() {
            rows.push(clean);
        }
    }

    let nnz: usize = rows.iter().map(|rw| rw.len()).sum();
    let max_w = rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let d_hat = extract_d_from_target_cols(
        curve,
        d1,
        d2,
        &rows,
        n_cols,
        n_fb,
        n_fb + 1,
        r,
        seed,
        &mut ops,
    )?;

    Some(SolveOutcome {
        arm: "Frozen-R1-Cantor-IC",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp: rows.len() as u64,
        rel_1lp: 0,
        rel_2lp: 0,
        active_cols: n_cols,
        active_nnz: nnz,
        max_row_weight: max_w,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        wall_us: t0.elapsed().as_micros() as u64,
    })
}

// ── Frozen Baseline 2: Frozen-R1-Quad2LP-IC (Berlekamp 6x6 + Quad2LP) ──

pub fn solve_frozen_r1_quad2lp_ic(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Frozen-R1-Quad2LP-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Frozen-R1-Quad2LP-IC", p, seed);
    let mut rng_split = Rng64::from_tagged("Frozen-R1-Quad2LP-Split", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let (fb, _weier) = curve.enumerate_points(&mut ops);
    let n_fb = fb.len();
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();
    if n_fb < 6 || fb_ratio >= 0.5 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let n_cols = n_fb + 2;
    let target_rows = n_cols + 14;

    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut graph = GainGraph2Lp::new(n_cols, r);
    let mut quad_ids: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    let mut trials = 0u64;
    let max_trials = (720u64 * (target_rows as u64) * 3).max(150_000);

    let encode_linear = |roots: &[u64],
                         v: &Poly,
                         alpha: u128,
                         beta: u128,
                         ops: &mut OpCounter|
     -> Option<Vec<(usize, u128)>> {
        let mut map: BTreeMap<usize, u128> = BTreeMap::new();
        for &rx in roots {
            let yv = v.eval(rx, ops);
            if yv == 0 {
                continue;
            }
            let (idx, y_can) = fb_lut[rx as usize]?;
            let c = if yv == y_can { 1u128 } else { r - 1 };
            let e = map.entry(idx).or_insert(0);
            *e = r_add(*e, c, r, ops);
        }
        map.insert(n_fb, r_neg(alpha, r, ops));
        map.insert(n_fb + 1, r_neg(beta, r, ops));
        Some(map.into_iter().filter(|&(_, v)| v != 0).collect())
    };

    while graph.full_rows.len() < target_rows && trials < max_trials {
        trials += 1;
        sampler.next(curve, r, &mut rng, &mut ops);
        if sampler.cur.u.deg() != 6 {
            continue;
        }
        match berlekamp_quad_lp_split(&sampler.cur.u, &legendre, &mut rng_split, &mut ops) {
            QuadLpSplit::FullLinear(roots) => {
                if let Some(row) = encode_linear(
                    &roots,
                    &sampler.cur.v,
                    sampler.alpha,
                    sampler.beta,
                    &mut ops,
                ) {
                    graph.add_0lp(row);
                }
            }
            QuadLpSplit::Quad1Lp { linear_roots, quad } => {
                if let (Some(row), Some((key, sgn))) = (
                    encode_linear(
                        &linear_roots,
                        &sampler.cur.v,
                        sampler.alpha,
                        sampler.beta,
                        &mut ops,
                    ),
                    canonicalize_quad_place(&quad, &sampler.cur.v, &legendre, &mut ops),
                ) {
                    if sgn == 0 {
                        graph.add_0lp(row);
                    } else {
                        let vid = *quad_ids
                            .entry(key)
                            .or_insert_with(|| graph.alloc_lp_vertex());
                        let c = if sgn > 0 { 1u128 } else { r - 1 };
                        graph.add_1lp(vid, c, row, &mut ops);
                    }
                }
            }
            QuadLpSplit::Quad2Lp {
                linear_roots,
                quad1,
                quad2,
            } => {
                if let (Some(row), Some((k1, s1)), Some((k2, s2))) = (
                    encode_linear(
                        &linear_roots,
                        &sampler.cur.v,
                        sampler.alpha,
                        sampler.beta,
                        &mut ops,
                    ),
                    canonicalize_quad_place(&quad1, &sampler.cur.v, &legendre, &mut ops),
                    canonicalize_quad_place(&quad2, &sampler.cur.v, &legendre, &mut ops),
                ) {
                    match (s1 == 0, s2 == 0) {
                        (true, true) => graph.add_0lp(row),
                        (true, false) => {
                            let v2 = *quad_ids
                                .entry(k2)
                                .or_insert_with(|| graph.alloc_lp_vertex());
                            graph.add_1lp(v2, if s2 > 0 { 1 } else { r - 1 }, row, &mut ops);
                        }
                        (false, true) => {
                            let v1 = *quad_ids
                                .entry(k1)
                                .or_insert_with(|| graph.alloc_lp_vertex());
                            graph.add_1lp(v1, if s1 > 0 { 1 } else { r - 1 }, row, &mut ops);
                        }
                        (false, false) => {
                            let v1 = *quad_ids
                                .entry(k1)
                                .or_insert_with(|| graph.alloc_lp_vertex());
                            let v2 = *quad_ids
                                .entry(k2)
                                .or_insert_with(|| graph.alloc_lp_vertex());
                            graph.add_2lp(
                                v1,
                                if s1 > 0 { 1 } else { r - 1 },
                                v2,
                                if s2 > 0 { 1 } else { r - 1 },
                                row,
                                &mut ops,
                            );
                        }
                    }
                }
            }
            QuadLpSplit::Reject => {}
        }
    }

    let nnz: usize = graph.full_rows.iter().map(|rw| rw.len()).sum();
    let max_w = graph.full_rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let d_hat = extract_d_from_target_cols(
        curve,
        d1,
        d2,
        &graph.full_rows,
        n_cols,
        n_fb,
        n_fb + 1,
        r,
        seed,
        &mut ops,
    )?;

    Some(SolveOutcome {
        arm: "Frozen-R1-Quad2LP-IC",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp: graph.raw_0lp,
        rel_1lp: graph.raw_1lp,
        rel_2lp: graph.raw_2lp,
        active_cols: n_cols,
        active_nnz: nnz,
        max_row_weight: max_w,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        wall_us: t0.elapsed().as_micros() as u64,
    })
}

// ── Shared Helper: Algebraic Target Descent on Odd-Model Degree-7 Pencil ─

/// Express two target combinations `[alpha_k] D_1 + [beta_k] D_2` as linear combinations over
/// the full factor base `fb` (using zero-group-op batched degree-7 pencil sieving over `t in F_p`).
/// Returns `((alpha1, beta1, row1), (alpha2, beta2, row2))` where `row_k` has signed integer
/// coefficients so `sum c_j P_j + alpha_k D_1 + beta_k D_2 == O` on `Jac(C_6)`.
#[allow(clippy::type_complexity, clippy::too_many_arguments)]
pub fn algebraic_target_bridge_two_rows(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r_opt: Option<u128>,
    fb: &[(u64, u64)],
    weier: &[u64],
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(
    (u128, u128, Vec<(usize, i64)>),
    (u128, u128, Vec<(usize, i64)>),
)> {
    let p = curve.p;
    let p_us = p as usize;
    let mut rng = Rng64::from_tagged("TargetBridge", p, seed);
    let fb_lut = build_fb_lookup(p, fb);
    let mut is_weier = vec![false; p_us];
    for &wx in weier {
        is_weier[wx as usize] = true;
    }

    let mut found: Vec<(u128, u128, Vec<(usize, i64)>)> = Vec::with_capacity(2);
    let mut hits = vec![0u8; p_us];
    let mut hit_x_sum = vec![0u64; p_us];
    let mut hit_pts: Vec<[(u64, i8); 7]> = vec![[(0, 0); 7]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(p_us);
    let mut sampler = r_opt.map(|r| CantorSampler::new(curve, d1, d2, r, &mut rng, ops));
    let max_steps = if r_opt.is_some() { 20_000u64 } else { 4_000u64 };

    for step in 0..max_steps {
        let mut extra_fb: Vec<(usize, i64)> = Vec::new();
        let (al, be, cur_div) = if let (Some(r), Some(ref mut smp)) = (r_opt, sampler.as_mut()) {
            smp.next(curve, r, &mut rng, ops);
            (smp.alpha, smp.beta, smp.cur.clone())
        } else {
            let (al, be, base_div) = if found.is_empty() {
                (1u128, 0u128, d1.clone())
            } else {
                (0u128, 1u128, d2.clone())
            };
            let mut acc = base_div;
            let n_extra = if step == 0 { 1 } else { 2 };
            for _ in 0..n_extra {
                let idx = (rng.next_u64() as usize) % fb.len();
                let (px, py) = fb[idx];
                let pt = Div6::from_point(px, py, p, ops);
                acc = curve.add(&acc, &pt, ops);
                extra_fb.push((idx, 1));
            }
            (al, be, acc)
        };

        if cur_div.u.deg() != 6 {
            continue;
        }
        let u = &cur_div.u;
        let v = &cur_div.v;

        // Evaluate u(x), v(x) on FB + Weierstrass points and batch-invert u(x)
        let mut xs_all = Vec::with_capacity(fb.len() + weier.len());
        let mut u_vals = Vec::with_capacity(fb.len() + weier.len());
        let mut v_vals = Vec::with_capacity(fb.len() + weier.len());
        let mut y_vals = Vec::with_capacity(fb.len() + weier.len());
        for &(x, y) in fb {
            let ux = u.eval(x, ops);
            if ux != 0 {
                xs_all.push(x);
                u_vals.push(ux);
                v_vals.push(v.eval(x, ops));
                y_vals.push(y);
            }
        }
        for &wx in weier {
            let ux = u.eval(wx, ops);
            if ux != 0 {
                xs_all.push(wx);
                u_vals.push(ux);
                v_vals.push(v.eval(wx, ops));
                y_vals.push(0);
            }
        }
        let inv_u = fp_batch_invert(&u_vals, p, ops);

        for &t in &touched {
            hits[t] = 0;
            hit_x_sum[t] = 0;
        }
        touched.clear();

        for i in 0..xs_all.len() {
            let x = xs_all[i];
            let vx = v_vals[i];
            let y = y_vals[i];
            let iu = inv_u[i];
            if y == 0 {
                let t = fp_mul(fp_neg(vx, p, ops), iu, p, ops) as usize;
                let slot = hits[t] as usize;
                if slot == 0 {
                    touched.push(t);
                }
                if slot < 7 {
                    hit_pts[t][slot] = (x, 0);
                }
                hits[t] = hits[t].saturating_add(1);
                hit_x_sum[t] = fp_add(hit_x_sum[t], x, p, ops);
            } else {
                let t_pos = fp_mul(fp_sub(y, vx, p, ops), iu, p, ops) as usize;
                let slot_p = hits[t_pos] as usize;
                if slot_p == 0 {
                    touched.push(t_pos);
                }
                if slot_p < 7 {
                    hit_pts[t_pos][slot_p] = (x, 1);
                }
                hits[t_pos] = hits[t_pos].saturating_add(1);
                hit_x_sum[t_pos] = fp_add(hit_x_sum[t_pos], x, p, ops);

                let neg_y = fp_neg(y, p, ops);
                let t_neg = fp_mul(fp_sub(neg_y, vx, p, ops), iu, p, ops) as usize;
                let slot_n = hits[t_neg] as usize;
                if slot_n == 0 {
                    touched.push(t_neg);
                }
                if slot_n < 7 {
                    hit_pts[t_neg][slot_n] = (x, -1);
                }
                hits[t_neg] = hits[t_neg].saturating_add(1);
                hit_x_sum[t_neg] = fp_add(hit_x_sum[t_neg], x, p, ops);
            }
        }

        // Exact Vieta root-sum of monic degree-7 R_t(x) = (f_{13} - (v + t u)^2) / u:
        // R_t(x) = x^7 + (f_12 - u_5 - t^2) x^6 + ... so sum of 7 roots P1(t) = -(f_12 - u_5 - t^2)
        let f12_minus_u5 = fp_sub(curve.f.coeff(12), u.coeff(5), p, ops);

        for &t_us in &touched {
            if hits[t_us] == 7 {
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(ec, ev) in &extra_fb {
                    *map.entry(ec).or_insert(0) += ev;
                }
                for &(rx, sgn) in hit_pts[t_us].iter().take(7) {
                    if sgn == 0 {
                        continue;
                    }
                    if let Some((idx, _)) = fb_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if found.len() == 1 {
                    if let Some(r) = r_opt {
                        let det = r_mul(found[0].0, be, r, ops);
                        let det2 = r_mul(found[0].1, al, r, ops);
                        if det == det2 {
                            continue;
                        }
                    }
                }
                found.push((al, be, row));
                if found.len() == 2 {
                    return Some((found[0].clone(), found[1].clone()));
                }
                break;
            } else if hits[t_us] == 6 {
                // Exact 7th root x7 of monic degree-7 R_t(x) via Vieta (catches double roots,
                // roots shared with u(x), and Weierstrass points!)
                let t = t_us as u64;
                let t2 = fp_sqr(t, p, ops);
                let c6 = fp_sub(f12_minus_u5, t2, p, ops);
                let p1 = fp_neg(c6, p, ops);
                let x7 = fp_sub(p1, hit_x_sum[t_us], p, ops);
                if !is_weier[x7 as usize] && fb_lut[x7 as usize].is_none() {
                    continue;
                }
                let y_lin = fp_add(v.eval(x7, ops), fp_mul(t, u.eval(x7, ops), p, ops), p, ops);
                if fp_sqr(y_lin, p, ops) != curve.f.eval(x7, ops) {
                    continue;
                }
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(ec, ev) in &extra_fb {
                    *map.entry(ec).or_insert(0) += ev;
                }
                for &(rx, sgn) in hit_pts[t_us].iter().take(6) {
                    if sgn == 0 {
                        continue;
                    }
                    if let Some((idx, _)) = fb_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }
                if !is_weier[x7 as usize] {
                    if let Some((idx, y_can)) = fb_lut[x7 as usize] {
                        let sgn = if y_lin == y_can { 1 } else { -1 };
                        *map.entry(idx).or_insert(0) += sgn;
                    }
                }
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if found.len() == 1 {
                    if let Some(r) = r_opt {
                        if r_mul(found[0].0, be, r, ops) == r_mul(found[0].1, al, r, ops) {
                            continue;
                        }
                    }
                }
                found.push((al, be, row));
                if found.len() == 2 {
                    return Some((found[0].clone(), found[1].clone()));
                }
                break;
            }
        }
    }
    None
}

// ── Frozen Baseline 3: Frozen-R1-OddPencilSieve-IC (Deg-7 Odd Sieve) ───

pub fn solve_frozen_r1_odd_pencil_sieve_ic(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Frozen-R1-OddPencilSieve-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let p_us = p as usize;
    let mut rng = Rng64::from_tagged("Frozen-R1-OddSieve", p, seed);
    let (fb, weier) = curve.enumerate_points(&mut ops);
    let n_fb = fb.len();
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();
    if n_fb < 10 || fb_ratio >= 0.5 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let mut is_weier = vec![false; p_us];
    for &wx in &weier {
        is_weier[wx as usize] = true;
    }

    // Use ~78% of FB as dense factor base and remaining ~22% as 1LP/2LP degree-1 large primes
    // (or full FB at very small p <= 43 so 0LP closes immediately without LP sparsity).
    let n_dense = if n_fb <= 30 { n_fb } else { (n_fb * 4) / 5 };
    let mut graph = GainGraph2Lp::new(n_dense, r);
    let mut lp_vids = vec![0usize; n_fb];
    for slot in lp_vids.iter_mut().take(n_fb).skip(n_dense) {
        *slot = graph.alloc_lp_vertex();
    }

    let mut seen_odd: std::collections::BTreeSet<Vec<(usize, u128)>> =
        std::collections::BTreeSet::new();
    let mut col_hits = vec![0u32; n_dense];
    let target_rows = n_dense + 28;
    let mut trials = 0u64;
    let mut hits = vec![0u8; p_us];
    let mut hit_x_sum = vec![0u64; p_us];
    let mut hit_x2_sum = vec![0u64; p_us];
    let mut hit_pts: Vec<[(u64, i8); 7]> = vec![[(0, 0); 7]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(p_us);
    let inv2 = p.div_ceil(2);
    let max_slices: u64 = if p < 200 { 24_000 } else { 700_000 };

    for _slice in 0..max_slices {
        if graph.full_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        // Build random degree-6 divisor U_6 = prod_{j=0..6} (x - x_j) from dense FB (zero group ops!)
        let mut chosen = Vec::with_capacity(6);
        let mut chosen_xs = [0u64; 6];
        let mut chosen_ys = [0u64; 6];
        if let Some((min_c, &mh)) = col_hits.iter().enumerate().min_by_key(|&(_, h)| *h) {
            if mh < 2 {
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                chosen_xs[0] = fb[min_c].0;
                chosen_ys[0] = if sgn > 0 {
                    fb[min_c].1
                } else {
                    fp_neg(fb[min_c].1, p, &mut ops)
                };
                chosen.push((min_c, sgn));
            }
        }
        while chosen.len() < 6 {
            let idx = (rng.next_u64() as usize) % n_dense;
            if !chosen.iter().any(|&(c, _)| c == idx) {
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let pos = chosen.len();
                chosen_xs[pos] = fb[idx].0;
                chosen_ys[pos] = if sgn > 0 {
                    fb[idx].1
                } else {
                    fp_neg(fb[idx].1, p, &mut ops)
                };
                chosen.push((idx, sgn));
            }
        }
        let mut u = Poly::one(p);
        for &cx in &chosen_xs {
            u = u.mul(
                &Poly::from_vec(vec![fp_neg(cx, p, &mut ops), 1], p),
                &mut ops,
            );
        }
        let v = crate::poly::lagrange_interp(&chosen_xs, &chosen_ys, p, &mut ops);

        // Sieve R_t(x) = (f_{13}(x) - (v(x) + t u(x))^2) / u(x) over dense FB + Weierstrass points
        let mut xs_eval = Vec::with_capacity(n_dense + weier.len());
        let mut u_vals = Vec::with_capacity(n_dense + weier.len());
        let mut v_vals = Vec::with_capacity(n_dense + weier.len());
        let mut y_vals = Vec::with_capacity(n_dense + weier.len());
        for &(x, y) in fb.iter().take(n_dense) {
            let ux = u.eval(x, &mut ops);
            if ux != 0 {
                xs_eval.push(x);
                u_vals.push(ux);
                v_vals.push(v.eval(x, &mut ops));
                y_vals.push(y);
            }
        }
        for &wx in &weier {
            let ux = u.eval(wx, &mut ops);
            if ux != 0 {
                xs_eval.push(wx);
                u_vals.push(ux);
                v_vals.push(v.eval(wx, &mut ops));
                y_vals.push(0);
            }
        }
        let inv_u = fp_batch_invert(&u_vals, p, &mut ops);

        for &t in &touched {
            hits[t] = 0;
            hit_x_sum[t] = 0;
            hit_x2_sum[t] = 0;
        }
        touched.clear();
        trials += p;

        for i in 0..xs_eval.len() {
            let x = xs_eval[i];
            let x2 = fp_sqr(x, p, &mut ops);
            let vx = v_vals[i];
            let y = y_vals[i];
            let iu = inv_u[i];
            if y == 0 {
                let t = fp_mul(fp_neg(vx, p, &mut ops), iu, p, &mut ops) as usize;
                let slot = hits[t] as usize;
                if slot == 0 {
                    touched.push(t);
                }
                if slot < 7 {
                    hit_pts[t][slot] = (x, 0);
                }
                hits[t] = hits[t].saturating_add(1);
                hit_x_sum[t] = fp_add(hit_x_sum[t], x, p, &mut ops);
                hit_x2_sum[t] = fp_add(hit_x2_sum[t], x2, p, &mut ops);
            } else {
                let t_pos = fp_mul(fp_sub(y, vx, p, &mut ops), iu, p, &mut ops) as usize;
                let slot_p = hits[t_pos] as usize;
                if slot_p == 0 {
                    touched.push(t_pos);
                }
                if slot_p < 7 {
                    hit_pts[t_pos][slot_p] = (x, 1);
                }
                hits[t_pos] = hits[t_pos].saturating_add(1);
                hit_x_sum[t_pos] = fp_add(hit_x_sum[t_pos], x, p, &mut ops);
                hit_x2_sum[t_pos] = fp_add(hit_x2_sum[t_pos], x2, p, &mut ops);

                let neg_y = fp_neg(y, p, &mut ops);
                let t_neg = fp_mul(fp_sub(neg_y, vx, p, &mut ops), iu, p, &mut ops) as usize;
                let slot_n = hits[t_neg] as usize;
                if slot_n == 0 {
                    touched.push(t_neg);
                }
                if slot_n < 7 {
                    hit_pts[t_neg][slot_n] = (x, -1);
                }
                hits[t_neg] = hits[t_neg].saturating_add(1);
                hit_x_sum[t_neg] = fp_add(hit_x_sum[t_neg], x, p, &mut ops);
                hit_x2_sum[t_neg] = fp_add(hit_x2_sum[t_neg], x2, p, &mut ops);
            }
        }

        let f12 = curve.f.coeff(12);
        let f11 = curve.f.coeff(11);
        let u5 = u.coeff(5);
        let u4 = u.coeff(4);
        let v5 = v.coeff(5);
        let f12_m_u5 = fp_sub(f12, u5, p, &mut ops);

        for &t_us in &touched {
            let h = hits[t_us];
            if !(5..=7).contains(&h) {
                continue;
            }
            let t = t_us as u64;
            let t2 = fp_sqr(t, p, &mut ops);
            let c6 = fp_sub(f12_m_u5, t2, p, &mut ops);
            let p1 = fp_neg(c6, p, &mut ops);

            let mut fb_map: BTreeMap<usize, u128> = BTreeMap::new();
            for &(idx, sgn) in &chosen {
                let c = if sgn > 0 { 1u128 } else { r - 1 };
                let e = fb_map.entry(idx).or_insert(0);
                *e = r_add(*e, c, r, &mut ops);
            }
            for &(rx, sgn) in hit_pts[t_us].iter().take(h as usize) {
                if sgn == 0 {
                    continue;
                }
                if let Some((idx, _)) = fb_lut[rx as usize] {
                    let c = if sgn > 0 { 1u128 } else { r - 1 };
                    let e = fb_map.entry(idx).or_insert(0);
                    *e = r_add(*e, c, r, &mut ops);
                }
            }

            if h == 7 {
                let row: Vec<(usize, u128)> = fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !row.is_empty() && seen_odd.insert(row.clone()) {
                    for &(c, _) in &row {
                        col_hits[c] += 1;
                    }
                    graph.add_0lp(row);
                }
            } else if h == 6 {
                let x7 = fp_sub(p1, hit_x_sum[t_us], p, &mut ops);
                let y_lin = fp_add(
                    v.eval(x7, &mut ops),
                    fp_mul(t, u.eval(x7, &mut ops), p, &mut ops),
                    p,
                    &mut ops,
                );
                if fp_sqr(y_lin, p, &mut ops) != curve.f.eval(x7, &mut ops) {
                    continue;
                }
                if is_weier[x7 as usize] {
                    let row: Vec<(usize, u128)> =
                        fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                    if !row.is_empty() && seen_odd.insert(row.clone()) {
                        for &(c, _) in &row {
                            col_hits[c] += 1;
                        }
                        graph.add_0lp(row);
                    }
                } else if let Some((idx, y_can)) = fb_lut[x7 as usize] {
                    let c = if y_lin == y_can { 1u128 } else { r - 1 };
                    if idx < n_dense {
                        let e = fb_map.entry(idx).or_insert(0);
                        *e = r_add(*e, c, r, &mut ops);
                        let row: Vec<(usize, u128)> =
                            fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                        if !row.is_empty() && seen_odd.insert(row.clone()) {
                            for &(cc, _) in &row {
                                col_hits[cc] += 1;
                            }
                            graph.add_0lp(row);
                        }
                    } else {
                        let row: Vec<(usize, u128)> =
                            fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                        if !row.is_empty() {
                            let prev_len = graph.full_rows.len();
                            graph.add_1lp(lp_vids[idx], c, row, &mut ops);
                            if graph.full_rows.len() > prev_len {
                                let new_r = graph.full_rows.last().unwrap().clone();
                                if seen_odd.insert(new_r) {
                                    for &(cc, _) in graph.full_rows.last().unwrap() {
                                        col_hits[cc] += 1;
                                    }
                                } else {
                                    graph.full_rows.pop();
                                }
                            }
                        }
                    }
                }
            } else if h == 5 {
                let two_t = fp_add(t, t, p, &mut ops);
                let sub1 = fp_mul(two_t, v5, p, &mut ops);
                let sub2 = fp_mul(fp_add(t2, t2, p, &mut ops), u5, p, &mut ops);
                let num11 = fp_sub(fp_sub(f11, sub1, p, &mut ops), sub2, p, &mut ops);
                let c5 = fp_sub(
                    fp_sub(num11, fp_mul(c6, u5, p, &mut ops), p, &mut ops),
                    u4,
                    p,
                    &mut ops,
                );
                let p2 = fp_sub(
                    fp_sqr(c6, p, &mut ops),
                    fp_add(c5, c5, p, &mut ops),
                    p,
                    &mut ops,
                );
                let s1 = fp_sub(p1, hit_x_sum[t_us], p, &mut ops);
                let s2 = fp_sub(p2, hit_x2_sum[t_us], p, &mut ops);
                let disc = fp_sub(
                    fp_add(s2, s2, p, &mut ops),
                    fp_sqr(s1, p, &mut ops),
                    p,
                    &mut ops,
                );
                let Some(sd) = fp_sqrt(disc, p, &mut ops) else {
                    continue;
                };
                let x6 = fp_mul(fp_add(s1, sd, p, &mut ops), inv2, p, &mut ops);
                let x7 = fp_mul(fp_sub(s1, sd, p, &mut ops), inv2, p, &mut ops);
                let y6 = fp_add(
                    v.eval(x6, &mut ops),
                    fp_mul(t, u.eval(x6, &mut ops), p, &mut ops),
                    p,
                    &mut ops,
                );
                let y7 = fp_add(
                    v.eval(x7, &mut ops),
                    fp_mul(t, u.eval(x7, &mut ops), p, &mut ops),
                    p,
                    &mut ops,
                );
                if fp_sqr(y6, p, &mut ops) != curve.f.eval(x6, &mut ops)
                    || fp_sqr(y7, p, &mut ops) != curve.f.eval(x7, &mut ops)
                {
                    continue;
                }
                let mut lps: Vec<(usize, u128)> = Vec::new();
                let mut ok = true;
                for (xk, yk) in [(x6, y6), (x7, y7)] {
                    if is_weier[xk as usize] {
                        continue;
                    }
                    let Some((idx, y_can)) = fb_lut[xk as usize] else {
                        ok = false;
                        break;
                    };
                    let c = if yk == y_can { 1u128 } else { r - 1 };
                    if idx < n_dense {
                        let e = fb_map.entry(idx).or_insert(0);
                        *e = r_add(*e, c, r, &mut ops);
                    } else {
                        lps.push((lp_vids[idx], c));
                    }
                }
                if !ok {
                    continue;
                }
                let row: Vec<(usize, u128)> = fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                match lps.len() {
                    0 => {
                        if !row.is_empty() && seen_odd.insert(row.clone()) {
                            for &(cc, _) in &row {
                                col_hits[cc] += 1;
                            }
                            graph.add_0lp(row);
                        }
                    }
                    1 => {
                        if !row.is_empty() {
                            let prev_len = graph.full_rows.len();
                            graph.add_1lp(lps[0].0, lps[0].1, row, &mut ops);
                            if graph.full_rows.len() > prev_len {
                                let new_r = graph.full_rows.last().unwrap().clone();
                                if seen_odd.insert(new_r) {
                                    for &(cc, _) in graph.full_rows.last().unwrap() {
                                        col_hits[cc] += 1;
                                    }
                                } else {
                                    graph.full_rows.pop();
                                }
                            }
                        }
                    }
                    2 if !row.is_empty() => {
                        let prev_len = graph.full_rows.len();
                        graph.add_2lp(lps[0].0, lps[0].1, lps[1].0, lps[1].1, row, &mut ops);
                        if graph.full_rows.len() > prev_len {
                            let new_r = graph.full_rows.last().unwrap().clone();
                            if seen_odd.insert(new_r) {
                                for &(cc, _) in graph.full_rows.last().unwrap() {
                                    col_hits[cc] += 1;
                                }
                            } else {
                                graph.full_rows.pop();
                            }
                        }
                    }
                    _ => {}
                }
            }
            if graph.full_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
                break;
            }
        }
    }

    // Solve FB logs via Sparse Wiedemann (or exact sparse nullspace), propagate LP logs,
    // and bridge targets (D_1, D_2) algebraically!
    let nnz: usize = graph.full_rows.iter().map(|rw| rw.len()).sum();
    let max_w = graph.full_rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let fb_ker = sparse_wiedemann_nullvector(&graph.full_rows, n_dense, r, seed, &mut ops)
        .or_else(|| {
            nullspace_sparse_mod_r(&graph.full_rows, n_dense, r, &mut ops)
                .into_iter()
                .next()
        })?;
    let lp_logs = graph.propagate_lp_logs(&fb_ker, &mut ops);
    let mut full_logs = vec![None; n_fb];
    for (i, &lv) in fb_ker.iter().enumerate() {
        full_logs[i] = Some(lv);
    }
    for i in n_dense..n_fb {
        full_logs[i] = lp_logs[lp_vids[i]];
    }

    // Bridge targets using the known log table
    let known_fb: Vec<(u64, u64)> = fb
        .iter()
        .enumerate()
        .filter(|(i, _)| full_logs[*i].is_some())
        .map(|(_, &pt)| pt)
        .collect();
    let known_orig: Vec<usize> = (0..n_fb).filter(|&i| full_logs[i].is_some()).collect();
    let ((a1, b1, r1), (a2, b2, r2)) = algebraic_target_bridge_two_rows(
        curve,
        d1,
        d2,
        Some(r),
        &known_fb,
        &weier,
        seed + 77,
        &mut ops,
    )?;

    let eval_row = |rw: &[(usize, i64)], ops: &mut OpCounter| -> u128 {
        let mut s = 0u128;
        for &(loc_i, coeff) in rw {
            let orig_i = known_orig[loc_i];
            let lg = full_logs[orig_i].unwrap();
            let c_mod = if coeff >= 0 {
                (coeff as u128) % r
            } else {
                r_neg((coeff.unsigned_abs() as u128) % r, r, ops)
            };
            s = r_add(s, r_mul(c_mod, lg, r, ops), r, ops);
        }
        r_neg(s, r, ops)
    };
    let rhs1 = eval_row(&r1, &mut ops);
    let rhs2 = eval_row(&r2, &mut ops);
    // a1*L1 + b1*L2 = rhs1, a2*L1 + b2*L2 = rhs2 -> d_hat = L2/L1 = (a1*rhs2 - a2*rhs1)/(rhs1*b2 - rhs2*b1)
    let num = crate::field::r_sub(
        r_mul(a1, rhs2, r, &mut ops),
        r_mul(a2, rhs1, r, &mut ops),
        r,
        &mut ops,
    );
    let den = crate::field::r_sub(
        r_mul(rhs1, b2, r, &mut ops),
        r_mul(rhs2, b1, r, &mut ops),
        r,
        &mut ops,
    );
    if den == 0 {
        return None;
    }
    let d_hat = r_mul(num, r_inv(den, r, &mut ops), r, &mut ops);
    if curve.scalar_mul(d_hat, d1, &mut ops) != *d2 {
        return None;
    }

    Some(SolveOutcome {
        arm: "Frozen-R1-OddPencilSieve-IC",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp: graph.raw_0lp,
        rel_1lp: graph.raw_1lp,
        rel_2lp: graph.raw_2lp,
        active_cols: n_dense,
        active_nnz: nnz,
        max_row_weight: max_w,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        wall_us: t0.elapsed().as_micros() as u64,
    })
}

// ── R2-L1: Balanced Split Even-Model (Y^2 = F_{14}(X)) Degree-6 Padé ───

/// R2-L1 Solver: maps general `y^2 = f_{13}(x)` to split even-degree `Y^2 = F_{14}(X)`
/// (`infty_+, infty_- in C(F_p)`), harvests degree-<=6 Half-GCD / Padé residual norms
/// (`k = 0..=3`, reversing Round 1's degree-9/11 odd-model pole inflation!) with dedicated
/// regulator column `COL_REG` (`D_infty = 2 * COL_REG`), compresses via R2-L4 `D_cap` 2-core
/// contraction, and solves via `u128` Sparse Wiedemann.
pub fn solve_r2_l1_split_even_pade(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "R2-L1-SplitEvenPade",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("R2-L1-SplitEvenPade", p, seed);
    let mut rng_sp = Rng64::from_tagged("R2-L1-SplitEvenPade-Sp", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;
    let (fb_all, _weier) = curve.enumerate_points(&mut ops);

    // Map every non-P_0 FB point (x, y) to its even-model abscissa X = 1/(x - x0)
    // Reserve dedicated column `col_reg = n_fb` for regulator half-divisor `[P_0] - [infty_{C_6}]`!
    let mut even_fb: Vec<(u64, u64, usize)> = Vec::with_capacity(fb_all.len());
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p as usize];
    for &(x, y) in &fb_all {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, &mut ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy, idx));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let n_fb = even_fb.len();
    let fb_ratio = ((n_fb + 1) as f64) / (r as f64).sqrt();
    if n_fb < 6 || fb_ratio >= 0.5 {
        return None;
    }
    // Column layout: 0..n_fb = even FB points, n_fb = COL_REG ([P_0]-infty), n_fb+1 = D_1, n_fb+2 = D_2
    let col_reg = n_fb;
    let col_d1 = n_fb + 1;
    let col_d2 = n_fb + 2;
    let n_dense_base = n_fb + 3;

    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut quad_ids: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut trials = 0u64;

    // Track 2-core graph excess dynamically via a lightweight online union-find / row count estimate:
    // Collect raw 0LP + Quad-1LP + Quad-2LP relations from ALL Padé degree-<=6 norms per Cantor step!
    let mut graph_monitor = GainGraph2Lp::new(n_dense_base, r);
    let mut quad_mon_ids: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    let target_full_rows = n_dense_base + 14;
    let max_steps = (720u64 * (target_full_rows as u64)).max(60_000);

    for _step in 0..max_steps {
        if graph_monitor.full_rows.len() >= target_full_rows {
            break;
        }
        sampler.next(curve, r, &mut rng, &mut ops);
        let Some((cap_u, cap_v)) = model.push_divisor_to_even(&sampler.cur, &mut ops) else {
            continue;
        };
        let pades = model.pade_degree6_norms(&cap_u, &cap_v, &mut ops);
        for cand in pades {
            trials += 1;
            let dr = cand.r_poly.deg();
            if !(1..=6).contains(&dr) {
                continue;
            }
            if cand.k_deg_b > 0 && cand.b_poly.gcd(&cand.r_poly, &mut ops).deg() > 0 {
                continue;
            }
            // Compute V_R(X) == A(X) / B(X) mod R(X) so zeros of B*Y - A at R's roots satisfy Y == V_R(X)
            let v_res = if cand.k_deg_b == 0 {
                cand.a_poly.rem(&cand.r_poly, &mut ops)
            } else {
                let (g_inv, s_inv, _) = cand.b_poly.xgcd(&cand.r_poly, &mut ops);
                if g_inv.deg() != 0 {
                    continue;
                }
                cand.a_poly
                    .mul(&s_inv, &mut ops)
                    .rem(&cand.r_poly, &mut ops)
            };

            let reg_mult = (2 * cand.k_deg_b + 8 - (dr as usize)) as u128;

            let build_base_row =
                |roots: &[u64], ops: &mut OpCounter| -> Option<Vec<(usize, u128)>> {
                    let mut map: BTreeMap<usize, u128> = BTreeMap::new();
                    for &rx in roots {
                        if rx == 0 {
                            continue; // (0, 0) maps to infty_{C_6}
                        }
                        let yv = v_res.eval(rx, ops);
                        if yv == 0 {
                            continue; // 2-torsion Weierstrass point
                        }
                        let (idx, y_can) = even_lut[rx as usize]?;
                        let c = if yv == y_can { 1u128 } else { r - 1 };
                        let e = map.entry(idx).or_insert(0);
                        *e = r_add(*e, c, r, ops);
                    }
                    if reg_mult != 0 {
                        let e = map.entry(col_reg).or_insert(0);
                        *e = r_add(*e, reg_mult % r, r, ops);
                    }
                    // Principal divisor identity: D + sum Q_j + (2k+8-d)*COL_REG == 0, where D = alpha D_1 + beta D_2
                    map.insert(col_d1, sampler.alpha % r);
                    map.insert(col_d2, sampler.beta % r);
                    Some(map.into_iter().filter(|&(_, v)| v != 0).collect())
                };

            if dr == 6 {
                match berlekamp_quad_lp_split(&cand.r_poly, &legendre, &mut rng_sp, &mut ops) {
                    QuadLpSplit::FullLinear(roots) => {
                        if let Some(row) = build_base_row(&roots, &mut ops) {
                            rel_0lp += 1;
                            raw_rows.push(row.clone());
                            graph_monitor.add_0lp(row);
                        }
                    }
                    QuadLpSplit::Quad1Lp { linear_roots, quad } => {
                        if let (Some(mut row), Some((key, sgn))) = (
                            build_base_row(&linear_roots, &mut ops),
                            canonicalize_quad_place(&quad, &v_res, &legendre, &mut ops),
                        ) {
                            if sgn == 0 {
                                rel_0lp += 1;
                                raw_rows.push(row.clone());
                                graph_monitor.add_0lp(row);
                            } else {
                                let next_q = n_dense_base + quad_ids.len();
                                let lp_col = *quad_ids.entry(key).or_insert(next_q);
                                let mon_v = *quad_mon_ids
                                    .entry(key)
                                    .or_insert_with(|| graph_monitor.alloc_lp_vertex());
                                let c = if sgn > 0 { 1u128 } else { r - 1 };
                                graph_monitor.add_1lp(mon_v, c, row.clone(), &mut ops);
                                row.push((lp_col, c));
                                rel_1lp += 1;
                                raw_rows.push(row);
                            }
                        }
                    }
                    QuadLpSplit::Quad2Lp {
                        linear_roots,
                        quad1,
                        quad2,
                    } => {
                        if let (Some(mut row), Some((k1, s1)), Some((k2, s2))) = (
                            build_base_row(&linear_roots, &mut ops),
                            canonicalize_quad_place(&quad1, &v_res, &legendre, &mut ops),
                            canonicalize_quad_place(&quad2, &v_res, &legendre, &mut ops),
                        ) {
                            if s1 != 0 && s2 != 0 {
                                let c1 = if s1 > 0 { 1u128 } else { r - 1 };
                                let c2 = if s2 > 0 { 1u128 } else { r - 1 };
                                let next_q1 = n_dense_base + quad_ids.len();
                                let l1 = *quad_ids.entry(k1).or_insert(next_q1);
                                let next_q2 = n_dense_base + quad_ids.len();
                                let l2 = *quad_ids.entry(k2).or_insert(next_q2);
                                let m1 = *quad_mon_ids
                                    .entry(k1)
                                    .or_insert_with(|| graph_monitor.alloc_lp_vertex());
                                let m2 = *quad_mon_ids
                                    .entry(k2)
                                    .or_insert_with(|| graph_monitor.alloc_lp_vertex());
                                graph_monitor.add_2lp(m1, c1, m2, c2, row.clone(), &mut ops);
                                if l1 == l2 {
                                    let sc = r_add(c1, c2, r, &mut ops);
                                    if sc != 0 {
                                        row.push((l1, sc));
                                    }
                                } else {
                                    row.push((l1, c1));
                                    row.push((l2, c2));
                                }
                                rel_2lp += 1;
                                raw_rows.push(row);
                            }
                        }
                    }
                    QuadLpSplit::Reject => {}
                }
            } else if dr <= 5 {
                // Degree <= 5 Padé norm (rare bonus drop!): check complete linear splitting!
                if let Some(roots) =
                    split_completely_pellet_cz(&cand.r_poly, &legendre, &mut rng_sp, &mut ops)
                {
                    if let Some(row) = build_base_row(&roots, &mut ops) {
                        rel_0lp += 1;
                        raw_rows.push(row.clone());
                        graph_monitor.add_0lp(row);
                    }
                }
            }
            if graph_monitor.full_rows.len() >= target_full_rows {
                break;
            }
        }
    }

    // Compress raw_rows via R2-L4 bounded-degree D_cap = 3 2-core contraction, then Sparse Wiedemann!
    let total_orig_cols = n_dense_base + quad_ids.len();
    let contracted =
        contract_2core_dcap(&raw_rows, n_dense_base, total_orig_cols, 3, 24, r, &mut ops);
    let d_hat = extract_d_from_target_cols(
        curve,
        d1,
        d2,
        &contracted.active_rows,
        contracted.active_cols.len(),
        col_d1,
        col_d2,
        r,
        seed,
        &mut ops,
    )
    .or_else(|| {
        extract_d_from_target_cols(
            curve,
            d1,
            d2,
            &graph_monitor.full_rows,
            n_dense_base,
            col_d1,
            col_d2,
            r,
            seed + 1,
            &mut ops,
        )
    })?;

    Some(SolveOutcome {
        arm: "R2-L1-SplitEvenPade",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        active_cols: contracted.active_cols.len(),
        active_nnz: contracted.active_nnz,
        max_row_weight: contracted.max_row_weight,
        fb_size: n_fb + 1,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        wall_us: t0.elapsed().as_micros() as u64,
    })
}

// ── R2-L2: Bernstein Subproduct / Remainder-Tree Batch Smoothness IC ───

pub fn solve_r2_l2_remainder_tree_ic(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    batch_size: usize,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "R2-L2-RemainderTree-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("R2-L2-RemainderTree", p, seed);
    let mut rng_leaf = Rng64::from_tagged("R2-L2-Leaf", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let (fb_all, _weier) = curve.enumerate_points(&mut ops);
    let n_all = fb_all.len();
    let fb_ratio = (n_all as f64) / (r as f64).sqrt();
    if n_all < 8 || fb_ratio >= 0.5 {
        return None;
    }

    // Use ~80% of curve points as the dense FB encoded in P_FB(x) (leaving ~20% as Deg1-1LP/2LP
    // large primes alongside Quad-1LP/2LP!)
    let n_fb = if n_all <= 24 { n_all } else { (n_all * 4) / 5 };
    let fb_xs: Vec<u64> = fb_all.iter().take(n_fb).map(|&(x, _)| x).collect();
    // Cold setup: precompute P_FB(x) = prod_{x_i in FB} (x - x_i) ONCE (charged to ops!)
    let p_fb = build_factor_base_product(&fb_xs, p, &mut ops);
    let full_lut = build_fb_lookup(p, &fb_all);

    let col_d1 = n_fb;
    let col_d2 = n_fb + 1;
    let n_dense_base = n_fb + 2;

    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut graph_mon = GainGraph2Lp::new(n_dense_base, r);
    // Unified LP key: (0, x, 0, 0) for Deg1 LP, (1, q0, q1, v0_v1_packed) for Quad LP
    let mut lp_cols: BTreeMap<[u64; 5], usize> = BTreeMap::new();
    let mut lp_mon_ids: BTreeMap<[u64; 5], usize> = BTreeMap::new();

    let target_full_rows = n_dense_base + 14;
    let mut trials = 0u64;
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let max_batches = ((720 * target_full_rows) / batch_size.max(1)).max(3000);

    for _b in 0..max_batches {
        if graph_mon.full_rows.len() >= target_full_rows {
            break;
        }
        let mut batch_divs: Vec<(Div6, u128, u128)> = Vec::with_capacity(batch_size);
        let mut batch_us: Vec<Poly> = Vec::with_capacity(batch_size);
        while batch_us.len() < batch_size {
            trials += 1;
            sampler.next(curve, r, &mut rng, &mut ops);
            if sampler.cur.u.deg() == 6 {
                batch_us.push(sampler.cur.u.clone());
                batch_divs.push((sampler.cur.clone(), sampler.alpha, sampler.beta));
            }
        }

        // Build Bernstein subproduct tree T_U and propagate P_FB(x) mod T_U in one pass!
        let tree = SubproductTree::build(&batch_us, &mut ops);
        let rems = tree.remainders(&p_fb, &mut ops);

        for (j, rem_j) in rems.iter().enumerate() {
            let (ref div, al, be) = batch_divs[j];
            let class = classify_remainder_leaf(&div.u, rem_j, &legendre, &mut rng_leaf, &mut ops);
            if matches!(class, BatchSplitClass::Reject) {
                continue;
            }
            let encode_fb = |roots: &[u64], ops: &mut OpCounter| -> Option<Vec<(usize, u128)>> {
                let mut map: BTreeMap<usize, u128> = BTreeMap::new();
                for &rx in roots {
                    let yv = div.v.eval(rx, ops);
                    if yv == 0 {
                        continue;
                    }
                    let (idx, y_can) = full_lut[rx as usize]?;
                    if idx >= n_fb {
                        return None;
                    }
                    let c = if yv == y_can { 1u128 } else { r - 1 };
                    let e = map.entry(idx).or_insert(0);
                    *e = r_add(*e, c, r, ops);
                }
                map.insert(col_d1, r_neg(al, r, ops));
                map.insert(col_d2, r_neg(be, r, ops));
                Some(map.into_iter().filter(|&(_, v)| v != 0).collect())
            };

            match class {
                BatchSplitClass::ZeroLp(fb_roots) => {
                    if let Some(row) = encode_fb(&fb_roots, &mut ops) {
                        rel_0lp += 1;
                        raw_rows.push(row.clone());
                        graph_mon.add_0lp(row);
                    }
                }
                BatchSplitClass::Deg1OneLp { fb_roots, lp_x } => {
                    if let Some(mut row) = encode_fb(&fb_roots, &mut ops) {
                        let yv = div.v.eval(lp_x, &mut ops);
                        if yv == 0 {
                            rel_0lp += 1;
                            raw_rows.push(row.clone());
                            graph_mon.add_0lp(row);
                        } else if let Some((_, y_can)) = full_lut[lp_x as usize] {
                            let c = if yv == y_can { 1u128 } else { r - 1 };
                            let key = [0u64, lp_x, 0, 0, 0];
                            let next_c = n_dense_base + lp_cols.len();
                            let col = *lp_cols.entry(key).or_insert(next_c);
                            let mv = *lp_mon_ids
                                .entry(key)
                                .or_insert_with(|| graph_mon.alloc_lp_vertex());
                            graph_mon.add_1lp(mv, c, row.clone(), &mut ops);
                            row.push((col, c));
                            rel_1lp += 1;
                            raw_rows.push(row);
                        }
                    }
                }
                BatchSplitClass::Deg1TwoLp {
                    fb_roots,
                    lp_x1,
                    lp_x2,
                } => {
                    if let Some(mut row) = encode_fb(&fb_roots, &mut ops) {
                        let mut lps: Vec<([u64; 5], u128)> = Vec::new();
                        let mut ok = true;
                        for lx in [lp_x1, lp_x2] {
                            let yv = div.v.eval(lx, &mut ops);
                            if yv == 0 {
                                continue;
                            }
                            let Some((_, y_can)) = full_lut[lx as usize] else {
                                ok = false;
                                break;
                            };
                            let c = if yv == y_can { 1u128 } else { r - 1 };
                            lps.push(([0u64, lx, 0, 0, 0], c));
                        }
                        if ok {
                            match lps.len() {
                                0 => {
                                    rel_0lp += 1;
                                    raw_rows.push(row.clone());
                                    graph_mon.add_0lp(row);
                                }
                                1 => {
                                    let (k, c) = lps[0];
                                    let next_c = n_dense_base + lp_cols.len();
                                    let col = *lp_cols.entry(k).or_insert(next_c);
                                    let mv = *lp_mon_ids
                                        .entry(k)
                                        .or_insert_with(|| graph_mon.alloc_lp_vertex());
                                    graph_mon.add_1lp(mv, c, row.clone(), &mut ops);
                                    row.push((col, c));
                                    rel_1lp += 1;
                                    raw_rows.push(row);
                                }
                                2 => {
                                    let (k1, c1) = lps[0];
                                    let (k2, c2) = lps[1];
                                    let next_c1 = n_dense_base + lp_cols.len();
                                    let l1 = *lp_cols.entry(k1).or_insert(next_c1);
                                    let next_c2 = n_dense_base + lp_cols.len();
                                    let l2 = *lp_cols.entry(k2).or_insert(next_c2);
                                    let m1 = *lp_mon_ids
                                        .entry(k1)
                                        .or_insert_with(|| graph_mon.alloc_lp_vertex());
                                    let m2 = *lp_mon_ids
                                        .entry(k2)
                                        .or_insert_with(|| graph_mon.alloc_lp_vertex());
                                    graph_mon.add_2lp(m1, c1, m2, c2, row.clone(), &mut ops);
                                    if l1 == l2 {
                                        let sc = r_add(c1, c2, r, &mut ops);
                                        if sc != 0 {
                                            row.push((l1, sc));
                                        }
                                    } else {
                                        row.push((l1, c1));
                                        row.push((l2, c2));
                                    }
                                    rel_2lp += 1;
                                    raw_rows.push(row);
                                }
                                _ => {}
                            }
                        }
                    }
                }
                BatchSplitClass::QuadOneLp { fb_roots, q } => {
                    if let (Some(mut row), Some((qk, sgn))) = (
                        encode_fb(&fb_roots, &mut ops),
                        canonicalize_quad_place(&q, &div.v, &legendre, &mut ops),
                    ) {
                        if sgn == 0 {
                            rel_0lp += 1;
                            raw_rows.push(row.clone());
                            graph_mon.add_0lp(row);
                        } else {
                            let key = [1u64, qk[0], qk[1], qk[2], qk[3]];
                            let c = if sgn > 0 { 1u128 } else { r - 1 };
                            let next_c = n_dense_base + lp_cols.len();
                            let col = *lp_cols.entry(key).or_insert(next_c);
                            let mv = *lp_mon_ids
                                .entry(key)
                                .or_insert_with(|| graph_mon.alloc_lp_vertex());
                            graph_mon.add_1lp(mv, c, row.clone(), &mut ops);
                            row.push((col, c));
                            rel_1lp += 1;
                            raw_rows.push(row);
                        }
                    }
                }
                BatchSplitClass::QuadTwoLp { fb_roots, q1, q2 } => {
                    if let (Some(mut row), Some((k1, s1)), Some((k2, s2))) = (
                        encode_fb(&fb_roots, &mut ops),
                        canonicalize_quad_place(&q1, &div.v, &legendre, &mut ops),
                        canonicalize_quad_place(&q2, &div.v, &legendre, &mut ops),
                    ) {
                        if s1 != 0 && s2 != 0 {
                            let c1 = if s1 > 0 { 1u128 } else { r - 1 };
                            let c2 = if s2 > 0 { 1u128 } else { r - 1 };
                            let pk1 = [1u64, k1[0], k1[1], k1[2], k1[3]];
                            let pk2 = [1u64, k2[0], k2[1], k2[2], k2[3]];
                            let next_c1 = n_dense_base + lp_cols.len();
                            let l1 = *lp_cols.entry(pk1).or_insert(next_c1);
                            let next_c2 = n_dense_base + lp_cols.len();
                            let l2 = *lp_cols.entry(pk2).or_insert(next_c2);
                            let m1 = *lp_mon_ids
                                .entry(pk1)
                                .or_insert_with(|| graph_mon.alloc_lp_vertex());
                            let m2 = *lp_mon_ids
                                .entry(pk2)
                                .or_insert_with(|| graph_mon.alloc_lp_vertex());
                            graph_mon.add_2lp(m1, c1, m2, c2, row.clone(), &mut ops);
                            if l1 == l2 {
                                let sc = r_add(c1, c2, r, &mut ops);
                                if sc != 0 {
                                    row.push((l1, sc));
                                }
                            } else {
                                row.push((l1, c1));
                                row.push((l2, c2));
                            }
                            rel_2lp += 1;
                            raw_rows.push(row);
                        }
                    }
                }
                BatchSplitClass::Reject => {}
            }
        }
    }

    let total_orig_cols = n_dense_base + lp_cols.len();
    let contracted =
        contract_2core_dcap(&raw_rows, n_dense_base, total_orig_cols, 3, 24, r, &mut ops);
    let d_hat = extract_d_from_target_cols(
        curve,
        d1,
        d2,
        &contracted.active_rows,
        contracted.active_cols.len(),
        col_d1,
        col_d2,
        r,
        seed,
        &mut ops,
    )
    .or_else(|| {
        extract_d_from_target_cols(
            curve,
            d1,
            d2,
            &graph_mon.full_rows,
            n_dense_base,
            col_d1,
            col_d2,
            r,
            seed + 1,
            &mut ops,
        )
    })?;

    Some(SolveOutcome {
        arm: "R2-L2-RemainderTree-IC",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        active_cols: contracted.active_cols.len(),
        active_nnz: contracted.active_nnz,
        max_row_weight: contracted.max_row_weight,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        wall_us: t0.elapsed().as_micros() as u64,
    })
}

/// Honest batch-size crossover microbenchmark for R2-L2 (`M in batch_sizes`) vs `Frozen-R1-Quad2LP-IC`
/// on the exact same `n_candidates` random degree-6 Mumford polynomials.
pub fn benchmark_r2_l2_batch_crossover(
    curve: &HypCurve6,
    batch_sizes: &[usize],
    n_candidates: usize,
    seed: u64,
) -> Vec<RemainderTreeBatchBench> {
    let p = curve.p;
    let mut ops_gen = OpCounter::new();
    let mut rng_gen = Rng64::from_tagged("R2-L2-CrossoverGen", p, seed);
    let (fb_all, _) = curve.enumerate_points(&mut ops_gen);
    let n_fb = ((fb_all.len() * 4) / 5).max(8).min(fb_all.len());
    let fb_xs: Vec<u64> = fb_all.iter().take(n_fb).map(|&(x, _)| x).collect();

    let mut cands: Vec<Poly> = Vec::with_capacity(n_candidates);
    while cands.len() < n_candidates {
        let d = curve.random_divisor(&mut rng_gen, &mut ops_gen);
        if d.u.deg() == 6 {
            cands.push(d.u);
        }
    }

    // Measure Frozen-R1 Quad2LP splitting on the exact same `cands`
    let mut ops_r1 = OpCounter::new();
    let mut rng_r1 = Rng64::from_tagged("R2-L2-FrozenR1", p, seed);
    let leg_r1 = build_legendre_table(p, &mut ops_r1);
    let mut r1_rels = 0u64;
    for u in &cands {
        if !matches!(
            berlekamp_quad_lp_split(u, &leg_r1, &mut rng_r1, &mut ops_r1),
            QuadLpSplit::Reject
        ) {
            r1_rels += 1;
        }
    }
    let frozen_r1_fpm = ops_r1.fpm();

    let mut out = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut ops = OpCounter::new();
        let mut rng_l = Rng64::from_tagged("R2-L2-BenchLeaf", p, seed);
        let leg = build_legendre_table(p, &mut ops);
        let p_fb = build_factor_base_product(&fb_xs, p, &mut ops);
        let setup_fpm = ops.fpm();

        let mut rel_0lp = 0u64;
        let mut rel_deg1_1lp = 0u64;
        let mut rel_deg1_2lp = 0u64;
        let mut rel_quad_1lp = 0u64;
        let mut rel_quad_2lp = 0u64;

        for chunk in cands.chunks(m) {
            let tree = SubproductTree::build(chunk, &mut ops);
            let rems = tree.remainders(&p_fb, &mut ops);
            for (u, rem) in chunk.iter().zip(rems.iter()) {
                match classify_remainder_leaf(u, rem, &leg, &mut rng_l, &mut ops) {
                    BatchSplitClass::ZeroLp(_) => rel_0lp += 1,
                    BatchSplitClass::Deg1OneLp { .. } => rel_deg1_1lp += 1,
                    BatchSplitClass::Deg1TwoLp { .. } => rel_deg1_2lp += 1,
                    BatchSplitClass::QuadOneLp { .. } => rel_quad_1lp += 1,
                    BatchSplitClass::QuadTwoLp { .. } => rel_quad_2lp += 1,
                    BatchSplitClass::Reject => {}
                }
            }
        }
        let total_fpm = ops.fpm();
        let total_rels = rel_0lp + rel_deg1_1lp + rel_deg1_2lp + rel_quad_1lp + rel_quad_2lp;
        out.push(RemainderTreeBatchBench {
            p,
            batch_size: m,
            n_candidates,
            fb_size: n_fb,
            setup_fpm,
            total_fpm,
            fpm_per_candidate: (total_fpm as f64) / (n_candidates as f64),
            fpm_per_relation: if total_rels > 0 {
                (total_fpm as f64) / (total_rels as f64)
            } else {
                0.0
            },
            rel_0lp,
            rel_deg1_1lp,
            rel_deg1_2lp,
            rel_quad_1lp,
            rel_quad_2lp,
            frozen_r1_quad2lp_fpm: frozen_r1_fpm,
            frozen_r1_rels: r1_rels,
        });
    }
    out
}

// ── R2-L3 Part 1: Rank-1 Gray-Code Sliding-Window Split Even-Model Sieve ─

/// Core reusable integer relation harvester for the R2-L3 Rank-1 Gray-Code Sliding-Window
/// split even-model `U_3 -> U_4` sieve (`2.00 fmul` per FB point per slice via cold-charged
/// inversion table / Montgomery batch inversion).
/// Returns `(raw_int_rows, even_fb_xs_ys, model, trials, rel_0lp, rel_1lp, rel_2lp, fmul_per_fb_step)`.
#[allow(clippy::type_complexity)]
pub fn harvest_r2_l3_gray_sieve_relations(
    curve: &HypCurve6,
    target_0lp_plus_excess: usize,
    use_lps: bool,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(
    SplitEvenModel6,
    Vec<(u64, u64)>,
    usize,
    Vec<Vec<(usize, i64)>>,
    u64,
    u64,
    u64,
    u64,
    f64,
)> {
    let p = curve.p;
    let p_us = p as usize;
    let mut rng = Rng64::from_tagged("R2-L3-GraySieve", p, seed);
    let model = SplitEvenModel6::from_curve(curve, ops)?;
    let (fb_odd, weier_odd) = curve.enumerate_points(ops);

    // Map all non-P_0 odd-model points to even-model points (X_i, Y_i)
    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(fb_odd.len());
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p_us];
    for &(x, y) in &fb_odd {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let mut even_weier: Vec<u64> = vec![0]; // (0, 0) corresponds to infty_{C_6}
    let mut is_weier_even = vec![false; p_us];
    is_weier_even[0] = true;
    for &wx in &weier_odd {
        if let Some((cx, _)) = model.map_point_to_even(wx, 0, ops) {
            even_weier.push(cx);
            is_weier_even[cx as usize] = true;
        }
    }
    let n_all = even_fb.len();
    if n_all < 8 {
        return None;
    }
    let n_dense = if !use_lps || n_all <= 28 {
        n_all
    } else {
        (n_all * 4) / 5
    };
    let col_reg = n_dense; // regulator half-divisor [P_0] - [infty_{C_6}]

    // Cold-charged inversion table for `1..p` (1 finv + 3*(p-2) fmul) when p <= 4096
    let inv_tbl = if p <= 4096 {
        Some(build_inv_table(p, ops))
    } else {
        None
    };

    // Precompute Y_infty(X_m) and X_m^2 once for all dense FB + Weierstrass points (cold-charged)
    let mut yinf_dense = Vec::with_capacity(n_dense);
    let mut x2_dense = Vec::with_capacity(n_dense);
    for &(cx, _) in even_fb.iter().take(n_dense) {
        yinf_dense.push(model.y_inf.eval(cx, ops));
        x2_dense.push(fp_sqr(cx, p, ops));
    }
    let mut yinf_weier = Vec::with_capacity(even_weier.len());
    let mut x2_weier = Vec::with_capacity(even_weier.len());
    for &wx in &even_weier {
        yinf_weier.push(model.y_inf.eval(wx, ops));
        x2_weier.push(fp_sqr(wx, p, ops));
    }

    let mut raw_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut seen_rows: std::collections::BTreeSet<Vec<(usize, i64)>> =
        std::collections::BTreeSet::new();
    let mut col_hits = vec![0u32; n_dense + 1];
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut trials = 0u64;
    let mut total_sieve_fmuls = 0u64;
    let mut total_sieve_fb_steps = 0u64;

    let mut hits = vec![0u8; p_us];
    let mut hit_x_sum = vec![0u64; p_us];
    let mut hit_x2_sum = vec![0u64; p_us];
    let mut hit_pts: Vec<[(u64, i8); 7]> = vec![[(0, 0); 7]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(p_us);
    let inv2 = p.div_ceil(2);
    let two_yinf_c6 = fp_add(model.y_inf.coeff(6), model.y_inf.coeff(6), p, ops);

    // Adaptive base size: use U_4 -> U_5 (reg_mult = 2, p^6 / 12! relations) when p < 95,
    // and U_3 -> U_4 (reg_mult = 3, p^5 / 11! relations) when p >= 95!
    // Both execute the EXACT same 2.00 fmul/FB rank-1 Gray-code sliding-window inner loop!
    let k_base: usize = if p < 95 { 4 } else { 3 };
    let reg_mult_sieve: i64 = if k_base == 4 { 2 } else { 3 };
    let max_outer: usize = if p >= 200 { 40_000 } else { 8_000 };
    for _outer in 0..max_outer {
        if raw_rows.len() >= target_0lp_plus_excess && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        let mut base_pts: Vec<(usize, i8)> = Vec::with_capacity(k_base);
        let mut pts_xy: Vec<(u64, u64)> = Vec::with_capacity(k_base);
        // Bias one base point toward the least-hit column so every FB column gets full rank!
        if let Some((min_col, &min_h)) = col_hits
            .iter()
            .take(n_dense)
            .enumerate()
            .min_by_key(|&(_, h)| *h)
        {
            if min_h < 2 {
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let (cx, cy) = even_fb[min_col];
                pts_xy.push((cx, if sgn > 0 { cy } else { fp_neg(cy, p, ops) }));
                base_pts.push((min_col, sgn));
            }
        }
        while base_pts.len() < k_base {
            let idx = (rng.next_u64() as usize) % n_dense;
            if !base_pts.iter().any(|&(c, _)| c == idx) {
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let (cx, cy) = even_fb[idx];
                let y_signed = if sgn > 0 { cy } else { fp_neg(cy, p, ops) };
                pts_xy.push((cx, y_signed));
                base_pts.push((idx, sgn));
            }
        }
        let (u3, r3) = if k_base == 4 {
            let arr = [pts_xy[0], pts_xy[1], pts_xy[2], pts_xy[3]];
            model.build_u4_pencil_base(&arr, ops)
        } else {
            let arr = [pts_xy[0], pts_xy[1], pts_xy[2]];
            model.build_u3_sliding_base(&arr, ops)
        };
        // Evaluate U_3(X_m) and W_3(X_m) = Y_infty(X_m) + r3(X_m) once for all dense FB points
        let mut u3_vals = Vec::with_capacity(n_dense);
        let mut w3_vals = Vec::with_capacity(n_dense);
        for m in 0..n_dense {
            let xm = even_fb[m].0;
            u3_vals.push(u3.eval(xm, ops));
            w3_vals.push(fp_add(yinf_dense[m], r3.eval(xm, ops), p, ops));
        }
        let inv_u3 = fp_batch_invert(&u3_vals, p, ops);
        // Precompute a_m = -W_3(X_m) / U_3(X_m), b_m = Y_m / U_3(X_m), so:
        // a_plus[m] = a_m + b_m, a_minus[m] = a_m - b_m
        let mut a_plus = vec![0u64; n_dense];
        let mut a_minus = vec![0u64; n_dense];
        for m in 0..n_dense {
            if inv_u3[m] != 0 {
                let am = fp_mul(fp_neg(w3_vals[m], p, ops), inv_u3[m], p, ops);
                let bm = fp_mul(even_fb[m].1, inv_u3[m], p, ops);
                a_plus[m] = fp_add(am, bm, p, ops);
                a_minus[m] = fp_sub(am, bm, p, ops);
            }
        }
        // Also precompute a_w = -W_3(X_w) / U_3(X_w) for Weierstrass points (Y_w == 0)
        let mut u3_w = Vec::with_capacity(even_weier.len());
        let mut w3_w = Vec::with_capacity(even_weier.len());
        for (wi, &wx) in even_weier.iter().enumerate() {
            u3_w.push(u3.eval(wx, ops));
            w3_w.push(fp_add(yinf_weier[wi], r3.eval(wx, ops), p, ops));
        }
        let inv_u3_w = fp_batch_invert(&u3_w, p, ops);
        let mut a_weier = vec![0u64; even_weier.len()];
        for wi in 0..even_weier.len() {
            if inv_u3_w[wi] != 0 {
                a_weier[wi] = fp_mul(fp_neg(w3_w[wi], p, ops), inv_u3_w[wi], p, ops);
            }
        }

        // Slide X_b through a window of dense FB points (rank-1 Gray-code parameter step!)
        let window_len = if p >= 200 {
            n_dense.min(32)
        } else {
            n_dense.min(4)
        };
        let start_b = (rng.next_u64() as usize) % n_dense;
        for step_b in 0..window_len {
            if raw_rows.len() >= target_0lp_plus_excess && col_hits.iter().all(|&h| h >= 2) {
                break;
            }
            let b_idx = (start_b + step_b) % n_dense;
            if inv_u3[b_idx] == 0 {
                continue;
            }
            let b_sgn: i8 = if (step_b & 1) == 0 { 1 } else { -1 };
            let (xb, yb_can) = even_fb[b_idx];
            // c_b = (b_sgn * Y_b - W_3(X_b)) / U_3(X_b) = (b_sgn > 0 ? a_plus[b] : a_minus[b])!
            let cb = if b_sgn > 0 {
                a_plus[b_idx]
            } else {
                a_minus[b_idx]
            };

            for &t in &touched {
                hits[t] = 0;
                hit_x_sum[t] = 0;
                hit_x2_sum[t] = 0;
            }
            touched.clear();
            trials += p;

            // Rank-1 sliding-window inner loop: EXACTLY 2 fmul per FB point (with cold inv_tbl)
            let fmul_before = ops.fmul;
            if let Some(ref itbl) = inv_tbl {
                for m in 0..n_dense {
                    if m == b_idx || inv_u3[m] == 0 {
                        continue;
                    }
                    let xm = even_fb[m].0;
                    let x2 = x2_dense[m];
                    let diff = if xm >= xb { xm - xb } else { xm + p - xb };
                    let inv_d = itbl[diff as usize];
                    let num_p = fp_sub(a_plus[m], cb, p, ops);
                    let num_m = fp_sub(a_minus[m], cb, p, ops);
                    let tp = fp_mul(num_p, inv_d, p, ops) as usize;
                    let tm = fp_mul(num_m, inv_d, p, ops) as usize;
                    let sp = hits[tp] as usize;
                    if sp == 0 {
                        touched.push(tp);
                    }
                    if sp < 7 {
                        hit_pts[tp][sp] = (xm, 1);
                    }
                    hits[tp] = hits[tp].saturating_add(1);
                    let sxp = hit_x_sum[tp] + xm;
                    hit_x_sum[tp] = if sxp >= p { sxp - p } else { sxp };
                    let sx2p = hit_x2_sum[tp] + x2;
                    hit_x2_sum[tp] = if sx2p >= p { sx2p - p } else { sx2p };

                    let sm = hits[tm] as usize;
                    if sm == 0 {
                        touched.push(tm);
                    }
                    if sm < 7 {
                        hit_pts[tm][sm] = (xm, -1);
                    }
                    hits[tm] = hits[tm].saturating_add(1);
                    let sxm = hit_x_sum[tm] + xm;
                    hit_x_sum[tm] = if sxm >= p { sxm - p } else { sxm };
                    let sx2m = hit_x2_sum[tm] + x2;
                    hit_x2_sum[tm] = if sx2m >= p { sx2m - p } else { sx2m };
                    total_sieve_fb_steps += 1;
                }
                for (wi, &wx) in even_weier.iter().enumerate() {
                    if inv_u3_w[wi] == 0 || wx == xb {
                        continue;
                    }
                    let x2 = x2_weier[wi];
                    let diff = if wx >= xb { wx - xb } else { wx + p - xb };
                    let inv_d = itbl[diff as usize];
                    let tw = fp_mul(fp_sub(a_weier[wi], cb, p, ops), inv_d, p, ops) as usize;
                    let sw = hits[tw] as usize;
                    if sw == 0 {
                        touched.push(tw);
                    }
                    if sw < 7 {
                        hit_pts[tw][sw] = (wx, 0);
                    }
                    hits[tw] = hits[tw].saturating_add(1);
                    let sxw = hit_x_sum[tw] + wx;
                    hit_x_sum[tw] = if sxw >= p { sxw - p } else { sxw };
                    let sx2w = hit_x2_sum[tw] + x2;
                    hit_x2_sum[tw] = if sx2w >= p { sx2w - p } else { sx2w };
                }
            } else {
                // Fallback for large p > 4096: per-slice Montgomery batch inversion
                let mut diffs = Vec::with_capacity(n_dense);
                let mut m_list = Vec::with_capacity(n_dense);
                for m in 0..n_dense {
                    if m != b_idx && inv_u3[m] != 0 {
                        m_list.push(m);
                        diffs.push(fp_sub(even_fb[m].0, xb, p, ops));
                    }
                }
                let inv_diffs = fp_batch_invert(&diffs, p, ops);
                for (k_i, &m) in m_list.iter().enumerate() {
                    let xm = even_fb[m].0;
                    let x2 = x2_dense[m];
                    let inv_d = inv_diffs[k_i];
                    let tp = fp_mul(fp_sub(a_plus[m], cb, p, ops), inv_d, p, ops) as usize;
                    let tm = fp_mul(fp_sub(a_minus[m], cb, p, ops), inv_d, p, ops) as usize;
                    let sp = hits[tp] as usize;
                    if sp == 0 {
                        touched.push(tp);
                    }
                    if sp < 7 {
                        hit_pts[tp][sp] = (xm, 1);
                    }
                    hits[tp] = hits[tp].saturating_add(1);
                    hit_x_sum[tp] = fp_add(hit_x_sum[tp], xm, p, ops);
                    hit_x2_sum[tp] = fp_add(hit_x2_sum[tp], x2, p, ops);
                    let sm = hits[tm] as usize;
                    if sm == 0 {
                        touched.push(tm);
                    }
                    if sm < 7 {
                        hit_pts[tm][sm] = (xm, -1);
                    }
                    hits[tm] = hits[tm].saturating_add(1);
                    hit_x_sum[tm] = fp_add(hit_x_sum[tm], xm, p, ops);
                    hit_x2_sum[tm] = fp_add(hit_x2_sum[tm], x2, p, ops);
                    total_sieve_fb_steps += 1;
                }
            }
            total_sieve_fmuls += ops.fmul - fmul_before;

            // Process sieve hits (`hits[t] >= 5`):
            // Recall A_t(X) = Y_infty(X) + r_0(X) + t U_4(X) where U_4 = U_3*(X - X_b), r_0 = r_3 + c_b U_3.
            // Q_t(X) = (F_{14} - A_t^2) / U_4 has degree 7 when t != 0 (leading coeff -2t!).
            // Principal divisor identity: sum_{j=1}^4 P_j + sum_{l=1}^d Q_l + (10 - d) * COL_REG == 0!
            let any_cand = touched
                .iter()
                .any(|&t| t != 0 && hits[t] >= 5 && hits[t] <= 7);
            if !any_cand {
                continue;
            }
            let u4 = u3.mul(&Poly::from_vec(vec![fp_neg(xb, p, ops), 1], p), ops);
            let r0 = r3.add(&u3.scale(cb, ops), ops);
            let _ = yb_can;

            for &t_us in &touched {
                if t_us == 0 {
                    continue;
                }
                let h = hits[t_us];
                if !(5..=7).contains(&h) {
                    continue;
                }
                let t = t_us as u64;
                let a_t = model.y_inf.add(&r0, ops).add(&u4.scale(t, ops), ops);
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(idx, sgn) in &base_pts {
                    *map.entry(idx).or_insert(0) += sgn as i64;
                }
                *map.entry(b_idx).or_insert(0) += b_sgn as i64;
                for &(rx, sgn) in hit_pts[t_us].iter().take(h as usize) {
                    if sgn == 0 {
                        continue;
                    }
                    if let Some((idx, _)) = even_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }

                if h == 7 {
                    // Exact 0LP relation! Regulator multiplicity = reg_mult_sieve (3 for U_4, 2 for U_5)!
                    *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                    let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                    if !row.is_empty() && seen_rows.insert(row.clone()) {
                        for &(c, _) in &row {
                            if c <= n_dense {
                                col_hits[c] += 1;
                            }
                        }
                        rel_0lp += 1;
                        raw_rows.push(row);
                    }
                } else {
                    // Extract exact monic Q_t(X) (degree 7) to read Vieta coefficients (c6, c5) cleanly
                    let num_t = model.f14.sub(&a_t.sqr(ops), ops);
                    let (q_t, rem_t) = num_t.div_rem(&u4, ops);
                    if !rem_t.is_zero() || q_t.deg() != 7 {
                        continue;
                    }
                    let q_m = q_t.monic(ops);
                    let c6 = q_m.coeff(6);
                    let c5 = q_m.coeff(5);
                    let p1 = fp_neg(c6, p, ops);
                    let _ = two_yinf_c6;

                    if h == 6 {
                        let x7 = fp_sub(p1, hit_x_sum[t_us], p, ops);
                        let y7 = a_t.eval(x7, ops);
                        if fp_sqr(y7, p, ops) != model.f14.eval(x7, ops) {
                            continue;
                        }
                        if is_weier_even[x7 as usize] {
                            *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                            let row: Vec<(usize, i64)> =
                                map.into_iter().filter(|&(_, v)| v != 0).collect();
                            if !row.is_empty() && seen_rows.insert(row.clone()) {
                                for &(c, _) in &row {
                                    if c <= n_dense {
                                        col_hits[c] += 1;
                                    }
                                }
                                rel_0lp += 1;
                                raw_rows.push(row);
                            }
                        } else if let Some((idx, y_can)) = even_lut[x7 as usize] {
                            let sgn = if y7 == y_can { 1i64 } else { -1i64 };
                            let col = if idx < n_dense { idx } else { idx + 1 }; // shift past col_reg
                            *map.entry(col).or_insert(0) += sgn;
                            *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                            let row: Vec<(usize, i64)> =
                                map.into_iter().filter(|&(_, v)| v != 0).collect();
                            if !row.is_empty() && seen_rows.insert(row.clone()) {
                                for &(c, _) in &row {
                                    if c <= n_dense {
                                        col_hits[c] += 1;
                                    }
                                }
                                if idx < n_dense {
                                    rel_0lp += 1;
                                } else {
                                    rel_1lp += 1;
                                }
                                raw_rows.push(row);
                            }
                        }
                    } else if h == 5 {
                        let p2 = fp_sub(fp_sqr(c6, p, ops), fp_add(c5, c5, p, ops), p, ops);
                        let s1 = fp_sub(p1, hit_x_sum[t_us], p, ops);
                        let s2 = fp_sub(p2, hit_x2_sum[t_us], p, ops);
                        let disc = fp_sub(fp_add(s2, s2, p, ops), fp_sqr(s1, p, ops), p, ops);
                        let Some(sd) = fp_sqrt(disc, p, ops) else {
                            continue;
                        };
                        let x6 = fp_mul(fp_add(s1, sd, p, ops), inv2, p, ops);
                        let x7 = fp_mul(fp_sub(s1, sd, p, ops), inv2, p, ops);
                        let y6 = a_t.eval(x6, ops);
                        let y7 = a_t.eval(x7, ops);
                        if fp_sqr(y6, p, ops) != model.f14.eval(x6, ops)
                            || fp_sqr(y7, p, ops) != model.f14.eval(x7, ops)
                        {
                            continue;
                        }
                        let mut lp_cnt = 0usize;
                        let mut ok = true;
                        for (xk, yk) in [(x6, y6), (x7, y7)] {
                            if is_weier_even[xk as usize] {
                                continue;
                            }
                            let Some((idx, y_can)) = even_lut[xk as usize] else {
                                ok = false;
                                break;
                            };
                            let sgn = if yk == y_can { 1i64 } else { -1i64 };
                            let col = if idx < n_dense {
                                idx
                            } else {
                                lp_cnt += 1;
                                idx + 1
                            };
                            *map.entry(col).or_insert(0) += sgn;
                        }
                        if !ok {
                            continue;
                        }
                        *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                        let row: Vec<(usize, i64)> =
                            map.into_iter().filter(|&(_, v)| v != 0).collect();
                        if !row.is_empty() && seen_rows.insert(row.clone()) {
                            for &(c, _) in &row {
                                if c <= n_dense {
                                    col_hits[c] += 1;
                                }
                            }
                            match lp_cnt {
                                0 => rel_0lp += 1,
                                1 => rel_1lp += 1,
                                _ => rel_2lp += 1,
                            }
                            raw_rows.push(row);
                        }
                    }
                }
            }
        }
    }

    let fmul_per_fb = if total_sieve_fb_steps > 0 {
        (total_sieve_fmuls as f64) / (total_sieve_fb_steps as f64)
    } else {
        0.0
    };
    Some((
        model,
        even_fb,
        n_dense,
        raw_rows,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        fmul_per_fb,
    ))
}

fn int_rows_to_mod_r(
    rows: &[Vec<(usize, i64)>],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<Vec<(usize, u128)>> {
    rows.iter()
        .map(|rw| {
            rw.iter()
                .filter_map(|&(c, v)| {
                    let vm = if v >= 0 {
                        (v as u128) % r
                    } else {
                        r_neg((v.unsigned_abs() as u128) % r, r, ops)
                    };
                    if vm != 0 {
                        Some((c, vm))
                    } else {
                        None
                    }
                })
                .collect()
        })
        .collect()
}

/// R2-L3 Part 1 Solver: Rank-1 Gray-Code Sliding-Window Split Even-Model Sieve +
/// R2-L4 Bounded-Degree `D_cap = 3` 2-Core Contraction + Native `u128` Sparse Wiedemann +
/// Two-Row Algebraic Target Descent!
pub fn solve_r2_l3_gray_sieve(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "R2-L3-GraySieve",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let (fb_odd, weier_odd) = curve.enumerate_points(&mut ops);
    let n_odd = fb_odd.len();
    let fb_ratio = (n_odd as f64) / (r as f64).sqrt();
    if n_odd < 8 || fb_ratio >= 0.5 {
        return None;
    }

    let target_raw = if n_odd <= 30 {
        n_odd + 14
    } else {
        (n_odd * 2 + 24).max(80)
    };
    let (model, even_fb, n_dense, raw_int_rows, trials, rel_0lp, rel_1lp, rel_2lp, fmul_per_fb) =
        harvest_r2_l3_gray_sieve_relations(curve, target_raw, true, seed, &mut ops)?;
    let n_fb_with_reg = n_dense + 1;
    let total_cols = even_fb.len() + 1; // 0..n_dense = dense FB, n_dense = COL_REG, n_dense+1.. = LPs
    let raw_mod_r = int_rows_to_mod_r(&raw_int_rows, r, &mut ops);

    // R2-L4 Bounded-degree D_cap = 3 2-core contraction
    let contracted = contract_2core_dcap(&raw_mod_r, n_fb_with_reg, total_cols, 3, 24, r, &mut ops);
    let core_sol = sparse_wiedemann_nullvector(
        &contracted.active_rows,
        contracted.active_cols.len(),
        r,
        seed,
        &mut ops,
    )
    .or_else(|| {
        nullspace_sparse_mod_r(
            &contracted.active_rows,
            contracted.active_cols.len(),
            r,
            &mut ops,
        )
        .into_iter()
        .next()
    })?;
    let full_even_logs = backsubstitute_contracted_logs(&contracted, &core_sol, r, &mut ops);

    // Map recovered even-model logs (plus COL_REG -> P_0!) back to odd-model FB points!
    let mut known_odd_pts: Vec<(u64, u64)> = Vec::with_capacity(n_odd);
    let mut known_odd_logs: Vec<u128> = Vec::with_capacity(n_odd);
    // P_0 has log = full_even_logs[n_dense] (COL_REG)
    if let Some(l_reg) = full_even_logs[n_dense] {
        known_odd_pts.push((model.x0, model.y0));
        known_odd_logs.push(l_reg);
    }
    for (ei, &(cx, cy)) in even_fb.iter().enumerate() {
        let col = if ei < n_dense { ei } else { ei + 1 };
        if let Some(lg) = full_even_logs[col] {
            if let Some((ox, oy)) = model.map_point_to_odd(cx, cy, &mut ops) {
                // Match canonical odd-model sign
                if let Some(&(_, oy_can)) = fb_odd.iter().find(|&&(x, _)| x == ox) {
                    let lg_can = if oy == oy_can {
                        lg
                    } else {
                        r_neg(lg, r, &mut ops)
                    };
                    known_odd_pts.push((ox, oy_can));
                    known_odd_logs.push(lg_can);
                }
            }
        }
    }

    let ((a1, b1, r1), (a2, b2, r2)) = algebraic_target_bridge_two_rows(
        curve,
        d1,
        d2,
        Some(r),
        &known_odd_pts,
        &weier_odd,
        seed + 91,
        &mut ops,
    )?;

    let eval_row = |rw: &[(usize, i64)], ops: &mut OpCounter| -> u128 {
        let mut s = 0u128;
        for &(loc_i, coeff) in rw {
            let lg = known_odd_logs[loc_i];
            let c_mod = if coeff >= 0 {
                (coeff as u128) % r
            } else {
                r_neg((coeff.unsigned_abs() as u128) % r, r, ops)
            };
            s = r_add(s, r_mul(c_mod, lg, r, ops), r, ops);
        }
        r_neg(s, r, ops)
    };
    let rhs1 = eval_row(&r1, &mut ops);
    let rhs2 = eval_row(&r2, &mut ops);
    let num = crate::field::r_sub(
        r_mul(a1, rhs2, r, &mut ops),
        r_mul(a2, rhs1, r, &mut ops),
        r,
        &mut ops,
    );
    let den = crate::field::r_sub(
        r_mul(rhs1, b2, r, &mut ops),
        r_mul(rhs2, b1, r, &mut ops),
        r,
        &mut ops,
    );
    if den == 0 {
        return None;
    }
    let d_hat = r_mul(num, r_inv(den, r, &mut ops), r, &mut ops);
    if curve.scalar_mul(d_hat, d1, &mut ops) != *d2 {
        return None;
    }

    Some(SolveOutcome {
        arm: "R2-L3-GraySieve",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        active_cols: contracted.active_cols.len(),
        active_nnz: contracted.active_nnz,
        max_row_weight: contracted.max_row_weight,
        fb_size: n_fb_with_reg,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: fmul_per_fb,
        wall_us: t0.elapsed().as_micros() as u64,
    })
}

// ── R2-L4: Bounded-Degree D_cap Benchmark & Order-Free CRT Wiedemann ───

/// Benchmark `D_cap in {2, 3, 4}` bounded-degree 2-core contraction + Sparse Wiedemann
/// vs Round-1 spanning-forest `GainGraph2Lp` on an identical `2LP` relation pool!
pub fn benchmark_r2_l4_dcap_contraction(
    curve: &HypCurve6,
    r: u128,
    seed: u64,
) -> Option<(Vec<DcapBenchRow>, usize, usize, u64)> {
    let mut ops_harv = OpCounter::new();
    let (fb_odd, _) = curve.enumerate_points(&mut ops_harv);
    let target_raw = (fb_odd.len() * 3 + 40).max(120);
    let (_model, even_fb, n_dense, raw_int_rows, _, _, _, _, _) =
        harvest_r2_l3_gray_sieve_relations(curve, target_raw, true, seed, &mut ops_harv)?;
    let n_fb_reg = n_dense + 1;
    let total_cols = even_fb.len() + 1;
    let raw_mod_r = int_rows_to_mod_r(&raw_int_rows, r, &mut ops_harv);

    // Measure Round-1 spanning-forest GainGraph2Lp fill-in on the exact same `raw_mod_r`
    let mut ops_tree = OpCounter::new();
    let mut graph = GainGraph2Lp::new(n_fb_reg, r);
    let mut lp_vids = vec![0usize; total_cols];
    for slot in lp_vids.iter_mut().take(total_cols).skip(n_fb_reg) {
        *slot = graph.alloc_lp_vertex();
    }
    for rw in &raw_mod_r {
        let mut fb_part = Vec::new();
        let mut lp_part = Vec::new();
        for &(c, v) in rw {
            if c < n_fb_reg {
                fb_part.push((c, v));
            } else {
                lp_part.push((lp_vids[c], v));
            }
        }
        match lp_part.len() {
            0 => graph.add_0lp(fb_part),
            1 => graph.add_1lp(lp_part[0].0, lp_part[0].1, fb_part, &mut ops_tree),
            2 => graph.add_2lp(
                lp_part[0].0,
                lp_part[0].1,
                lp_part[1].0,
                lp_part[1].1,
                fb_part,
                &mut ops_tree,
            ),
            _ => {}
        }
    }
    let tree_nnz: usize = graph.full_rows.iter().map(|rw| rw.len()).sum();
    let tree_max_w = graph.full_rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let _ = sparse_wiedemann_nullvector(&graph.full_rows, n_fb_reg, r, seed, &mut ops_tree);
    let tree_la_fpm = ops_tree.fpm();

    let mut rows_out = Vec::new();
    for &d_cap in &[2usize, 3, 4] {
        let mut ops_c = OpCounter::new();
        let res = contract_2core_dcap(&raw_mod_r, n_fb_reg, total_cols, d_cap, 24, r, &mut ops_c);
        let contraction_fpm = ops_c.fpm();
        let mut ops_w = OpCounter::new();
        let _ = sparse_wiedemann_nullvector(
            &res.active_rows,
            res.active_cols.len(),
            r,
            seed,
            &mut ops_w,
        );
        let wiedemann_fpm = ops_w.fpm();
        rows_out.push(DcapBenchRow {
            d_cap,
            initial_lp_cols: res.initial_lp_cols,
            remaining_lp_cols: res.remaining_lp_cols,
            active_cols: res.active_cols.len(),
            active_rows: res.active_rows.len(),
            active_nnz: res.active_nnz,
            max_row_weight: res.max_row_weight,
            contraction_fpm,
            wiedemann_fpm,
            total_la_fpm: contraction_fpm + wiedemann_fpm,
        });
    }
    Some((rows_out, tree_nnz, tree_max_w, tree_la_fpm))
}

/// R2-L4 Order-Free HECDLP Solver: takes ZERO subgroup order `r` (`r = None`) and ZERO `#J(C_6)`.
/// 1. Harvests pure integer 0LP relations over the full split-even FB via R2-L3 Gray-code sieve.
/// 2. Expresses `D_1` and `D_2` as exact integer combinations over the same FB via target bridging.
/// 3. Recovers the exact subgroup order `r = ord(D_1)` directly from the sparse integer relation
///    lattice via Multi-Prime CRT Sparse Wiedemann + Wang rational reconstruction!
/// 4. Solves the ALREADY-COLLECTED sparse matrix modulo `r` via Sparse Wiedemann and checks
///    `[d_hat] D_1 == D_2` directly on `Jac(C_6)`!
pub fn solve_r2_l4_order_free(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    seed: u64,
) -> Option<(SolveOutcome, usize)> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, None, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some((
                SolveOutcome {
                    arm: "R2-L4-OrderFree-CRT",
                    d_hat: triv,
                    verified: true,
                    ops,
                    trials: 0,
                    rel_0lp: 0,
                    rel_1lp: 0,
                    rel_2lp: 0,
                    active_cols: 0,
                    active_nnz: 0,
                    max_row_weight: 0,
                    fb_size: 0,
                    fb_over_sqrt_r: 0.0,
                    recovered_order: 0,
                    fmul_per_fb_step: 0.0,
                    wall_us: t0.elapsed().as_micros() as u64,
                },
                0,
            ));
        }
        Ok(None) => {}
    }

    let (fb_odd, _weier_odd) = curve.enumerate_points(&mut ops);
    let n_odd = fb_odd.len();
    if n_odd < 8 {
        return None;
    }

    // Harvest pure integer 0LP relations over the full split-even FB (0..n_even + COL_REG = n_cols)
    // using our verified R2-L1 Split Even-Model Padé Degree-<=6 Norm (works down to p = 19!).
    let p = curve.p;
    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;
    let leg = build_legendre_table(p, &mut ops);
    let mut rng = Rng64::from_tagged("R2-L4-OrderFree-Pade", p, seed);
    let mut rng_cz = Rng64::from_tagged("R2-L4-OrderFree-CZ", p, seed);

    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(n_odd);
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p as usize];
    for &(x, y) in &fb_odd {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, &mut ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let n_even = even_fb.len();
    let col_reg = n_even;
    let n_cols = n_even + 1;

    // Precompute odd-model point divisors for fast signed 6-tuple divisor formation
    let mut even_point_divs = Vec::with_capacity(n_even);
    for &(cx, cy) in &even_fb {
        let (ox, oy) = model.map_point_to_odd(cx, cy, &mut ops)?;
        even_point_divs.push(Div6::from_point(ox, oy, p, &mut ops));
    }

    let mut raw_int_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut seen_int: std::collections::BTreeSet<Vec<(usize, i64)>> =
        std::collections::BTreeSet::new();
    let mut col_hits = vec![0u32; n_cols];
    let target_rows = n_cols + 18;
    let mut trials = 0u64;

    // 1-step Factor-Base walk (resets every 32 steps so integer weights stay tiny `|c_j| <= 5`)
    // visiting arbitrary divisors on Jac(C_6) and testing both direct `(1^6)` splits and all 4
    // Split Even-Model Padé `deg <= 6` norms!
    let mut d_sum = curve.zero();
    let mut cur_vec = vec![0i64; n_even];
    for step in 0..300_000u64 {
        if raw_int_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        if step % 32 == 0 {
            d_sum = curve.zero();
            cur_vec.fill(0);
            // Start with 7 signed FB points so we immediately land on a genuinely reduced divisor
            if let Some((min_c, &mh)) = col_hits
                .iter()
                .take(n_even)
                .enumerate()
                .min_by_key(|&(_, h)| *h)
            {
                if mh < 2 {
                    let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                    let pt = if sgn > 0 {
                        even_point_divs[min_c].clone()
                    } else {
                        curve.neg(&even_point_divs[min_c], &mut ops)
                    };
                    d_sum = curve.add(&d_sum, &pt, &mut ops);
                    cur_vec[min_c] += sgn as i64;
                }
            }
            for _ in 0..7 {
                let idx = (rng.next_u64() as usize) % n_even;
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let pt = if sgn > 0 {
                    even_point_divs[idx].clone()
                } else {
                    curve.neg(&even_point_divs[idx], &mut ops)
                };
                d_sum = curve.add(&d_sum, &pt, &mut ops);
                cur_vec[idx] += sgn as i64;
            }
        } else {
            let idx = (rng.next_u64() as usize) % n_even;
            let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
            let pt = if sgn > 0 {
                even_point_divs[idx].clone()
            } else {
                curve.neg(&even_point_divs[idx], &mut ops)
            };
            d_sum = curve.add(&d_sum, &pt, &mut ops);
            cur_vec[idx] += sgn as i64;
        }

        let Some((cu, cv)) = model.push_divisor_to_even(&d_sum, &mut ops) else {
            continue;
        };
        for cand in model.pade_degree6_norms(&cu, &cv, &mut ops) {
            trials += 1;
            let dr = cand.r_poly.deg();
            if !(1..=6).contains(&dr) {
                continue;
            }
            if cand.k_deg_b > 0 && cand.b_poly.gcd(&cand.r_poly, &mut ops).deg() > 0 {
                continue;
            }
            let Some(roots) = split_completely_pellet_cz(&cand.r_poly, &leg, &mut rng_cz, &mut ops)
            else {
                continue;
            };
            let v_res = if cand.k_deg_b == 0 {
                cand.a_poly.rem(&cand.r_poly, &mut ops)
            } else {
                let (g_inv, s_inv, _) = cand.b_poly.xgcd(&cand.r_poly, &mut ops);
                if g_inv.deg() != 0 {
                    continue;
                }
                cand.a_poly
                    .mul(&s_inv, &mut ops)
                    .rem(&cand.r_poly, &mut ops)
            };
            let mut map: BTreeMap<usize, i64> = BTreeMap::new();
            for (idx, &cv_i) in cur_vec.iter().enumerate() {
                if cv_i != 0 {
                    *map.entry(idx).or_insert(0) += cv_i;
                }
            }
            let mut ok = true;
            for &rx in &roots {
                if rx == 0 {
                    continue;
                }
                let ry = v_res.eval(rx, &mut ops);
                if ry == 0 {
                    ok = false;
                    break;
                }
                let Some((idx, y_can)) = even_lut[rx as usize] else {
                    ok = false;
                    break;
                };
                let sgn = if ry == y_can { 1i64 } else { -1i64 };
                *map.entry(idx).or_insert(0) += sgn;
            }
            if !ok {
                continue;
            }
            let reg_m = (2 * cand.k_deg_b + 8 - (dr as usize)) as i64;
            *map.entry(col_reg).or_insert(0) += reg_m;
            let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() && seen_int.insert(row.clone()) {
                for &(c, _) in &row {
                    col_hits[c] += 1;
                }
                raw_int_rows.push(row);
            }
        }
    }
    let rel_0lp = raw_int_rows.len() as u64;
    let rel_1lp = 0u64;
    let rel_2lp = 0u64;
    let fmul_per_fb = 0.0;

    // Express D_1 and D_2 as exact integer combinations over even-model FB via Split Even-Model Padé!
    let mut express_target_pade = |target_div: &Div6, ops: &mut OpCounter| -> Option<Vec<i64>> {
        for _attempt in 0..25_000u64 {
            let mut extra = Vec::with_capacity(4);
            let mut acc = target_div.clone();
            for _ in 0..4 {
                let idx = (rng.next_u64() as usize) % n_even;
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let pt = if sgn > 0 {
                    even_point_divs[idx].clone()
                } else {
                    curve.neg(&even_point_divs[idx], ops)
                };
                acc = curve.add(&acc, &pt, ops);
                extra.push((idx, sgn));
            }
            let Some((cu, cv)) = model.push_divisor_to_even(&acc, ops) else {
                continue;
            };
            for cand in model.pade_degree6_norms(&cu, &cv, ops) {
                let dr = cand.r_poly.deg();
                if !(1..=6).contains(&dr) {
                    continue;
                }
                if cand.k_deg_b > 0 && cand.b_poly.gcd(&cand.r_poly, ops).deg() > 0 {
                    continue;
                }
                let Some(roots) = split_completely_pellet_cz(&cand.r_poly, &leg, &mut rng_cz, ops)
                else {
                    continue;
                };
                let v_res = if cand.k_deg_b == 0 {
                    cand.a_poly.rem(&cand.r_poly, ops)
                } else {
                    let (g_inv, s_inv, _) = cand.b_poly.xgcd(&cand.r_poly, ops);
                    if g_inv.deg() != 0 {
                        continue;
                    }
                    cand.a_poly.mul(&s_inv, ops).rem(&cand.r_poly, ops)
                };
                // acc + sum Q_j + reg_m * COL_REG == O  =>  target_div == -(extra + sum Q_j + reg_m * COL_REG)
                let mut vec_t = vec![0i64; n_cols];
                for &(idx, sgn) in &extra {
                    vec_t[idx] -= sgn as i64;
                }
                let mut ok = true;
                for &rx in &roots {
                    if rx == 0 {
                        continue;
                    }
                    let ry = v_res.eval(rx, ops);
                    if ry == 0 {
                        ok = false;
                        break;
                    }
                    let Some((idx, y_can)) = even_lut[rx as usize] else {
                        ok = false;
                        break;
                    };
                    vec_t[idx] -= if ry == y_can { 1 } else { -1 };
                }
                if ok {
                    let reg_m = (2 * cand.k_deg_b + 8 - (dr as usize)) as i64;
                    vec_t[col_reg] -= reg_m;
                    return Some(vec_t);
                }
            }
        }
        None
    };

    let vec_d1 = express_target_pade(d1, &mut ops)?;
    let vec_d2 = express_target_pade(d2, &mut ops)?;

    // Recover EXACT order `r_rec = ord(D_1)` via Multi-Prime CRT Sparse Wiedemann!
    let (r_rec, crt_primes_used) =
        recover_order_free_crt_wiedemann(curve, d1, &raw_int_rows, &vec_d1, seed + 17, &mut ops)?;

    // Verify `r_rec` satisfies non-anomalous & high embedding degree checks
    if assert_ordinary_general_g6(curve, None, Some(r_rec)).is_err() {
        return None;
    }

    // Solve the ALREADY-COLLECTED relation matrix mod `r_rec` via Sparse Wiedemann!
    let mod_rows = int_rows_to_mod_r(&raw_int_rows, r_rec, &mut ops);
    let nnz: usize = mod_rows.iter().map(|rw| rw.len()).sum();
    let max_w = mod_rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let fb_logs = sparse_wiedemann_nullvector(&mod_rows, n_cols, r_rec, seed + 23, &mut ops)
        .or_else(|| {
            nullspace_sparse_mod_r(&mod_rows, n_cols, r_rec, &mut ops)
                .into_iter()
                .next()
        })?;

    let dot_target = |v: &[i64], ops: &mut OpCounter| -> u128 {
        let mut s = 0u128;
        for (j, &cj) in v.iter().enumerate() {
            if cj != 0 {
                let cm = if cj >= 0 {
                    (cj as u128) % r_rec
                } else {
                    r_neg((cj.unsigned_abs() as u128) % r_rec, r_rec, ops)
                };
                s = r_add(s, r_mul(cm, fb_logs[j], r_rec, ops), r_rec, ops);
            }
        }
        s
    };
    let l1 = dot_target(&vec_d1, &mut ops);
    let l2 = dot_target(&vec_d2, &mut ops);
    if l1 == 0 {
        return None;
    }
    let d_hat = r_mul(l2, r_inv(l1, r_rec, &mut ops), r_rec, &mut ops);
    if curve.scalar_mul(d_hat, d1, &mut ops) != *d2 {
        return None;
    }

    let fb_ratio = (n_cols as f64) / (r_rec as f64).sqrt();
    Some((
        SolveOutcome {
            arm: "R2-L4-OrderFree-CRT",
            d_hat,
            verified: true,
            ops,
            trials,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols: n_cols,
            active_nnz: nnz,
            max_row_weight: max_w,
            fb_size: n_cols,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r_rec,
            fmul_per_fb_step: fmul_per_fb,
            wall_us: t0.elapsed().as_micros() as u64,
        },
        crt_primes_used,
    ))
}
