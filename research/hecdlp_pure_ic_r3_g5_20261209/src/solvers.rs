//! Pure Index Calculus Genus-5 (`g = 5`) Round-3 Coordinate-Only Solvers & Frozen Round-2 Champions.
//!
//! ZERO non-index-calculus algorithms anywhere in this crate. Every solver accepts ONLY
//! public coordinates `(curve, d1, targets, r_or_none, seed)`, enforces `assert_ordinary_nonspecial_curve`,
//! charges every cold stage honestly to `OpCounter`, and verifies `[d_hat] d1 == d2` on `Jac(C_5)`.

use std::collections::{BTreeMap, BTreeSet};

use crate::block_wiedemann::{
    block_wiedemann_nullspace_b4, contract_2core_dcap_multi, i64_to_mod_r,
    recover_order_via_crt_wiedemann, scalar_wiedemann_nullspace, solve_dlog_two_target_cols,
    solve_full_fb_logs_block4, IntRelRow, LpUnionFind, OrderRecoveryOutcome, RelRow,
};
use crate::curve::{assert_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS};
use crate::even_pade::{EvenModel5, FusedEvenGray4, GrayCodeStepTable};
use crate::field::{
    fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, is_prime_u128, mod_r_add, mod_r_inv,
    mod_r_mul, mod_r_neg, mod_r_sub, FieldTables, OpCounter, SplitMix64,
};
use crate::ntt_remtree::{batch_classify_remtree, FactorBaseProduct, RemTreeBackend, RemTreeHit};
use crate::poly::{
    build_mumford_from_points, cz_roots, is_irreducible_quadratic, quad_roots_det, ModU, Poly,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverArm {
    FrozenR2SplitEvenPadeIc,
    FrozenR2GrayCodeSieveIc,
    R3L1NttRemTreeIc,
    R3L2FusedEvenGrayIc,
    R3L4BlockWiedemann4Ic,
}

impl SolverArm {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR2SplitEvenPadeIc => "Frozen-R2-SplitEvenPade-IC",
            Self::FrozenR2GrayCodeSieveIc => "Frozen-R2-GrayCodeSieve-IC",
            Self::R3L1NttRemTreeIc => "R3-L1-NTT-RemTree-IC",
            Self::R3L2FusedEvenGrayIc => "R3-L2-FusedEvenGray-IC",
            Self::R3L4BlockWiedemann4Ic => "R3-L4-BlockWiedemann4-IC",
        }
    }
}

/// Complete phase-broken telemetry & cost ledger for one coordinate-only HECDLP solve.
#[derive(Clone, Debug, Default)]
pub struct SolveOutcome {
    pub arm: &'static str,
    pub p: u64,
    pub r: u128,
    pub seed: u64,
    pub recovered: Option<u128>,
    pub verified: bool,
    pub capped_or_exhausted: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub group_ops: u64,
    pub trials: u64,
    pub relations: u64,
    pub rels_by_lp: [u64; 3],
    pub t0_pade_deg5_rels: u64,
    pub t_nz_deg6_rels: u64,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub la_attempts: u32,
    pub seq_spmv_passes: u64,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub ind_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

impl SolveOutcome {
    pub fn finalize(&mut self) {
        let mut tot = OpCounter::default();
        tot.add_assign(self.setup_ops);
        tot.add_assign(self.rel_ops);
        tot.add_assign(self.ind_ops);
        tot.add_assign(self.la_ops);
        tot.add_assign(self.verify_ops);
        self.total_ops = tot;
        if self.r > 0 {
            self.fb_over_sqrt_r = (self.fb_size as f64) / (self.r as f64).sqrt();
        }
    }
}

/// Result of direct head-to-head Scalar (`b = 1`) vs Block (`b = 4`) Wiedemann on ONE identical
/// `D_cap`-contracted `Jac(C_5)` sparse relation matrix.
#[derive(Clone, Debug, Default)]
pub struct WiedemannHeadToHead {
    pub p: u64,
    pub r: u128,
    pub seed: u64,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub scalar_verified: bool,
    pub scalar_attempts: u32,
    pub scalar_seq_spmv_passes: u64,
    pub scalar_la_fpm: u64,
    pub block4_verified: bool,
    pub block4_attempts: u32,
    pub block4_seq_spmv_passes: u64,
    pub block4_la_fpm: u64,
    pub spmv_pass_speedup: f64,
    pub la_fpm_speedup: f64,
}

/// Result of Lead R3-L4 (Part B): Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`)
/// HECDLP recovering `r` and all `K` targets from ONE cold relation + CRT + Block Wiedemann (`b = 4`) build.
#[derive(Clone, Debug, Default)]
pub struct MultiTargetOrderFreeOutcome {
    pub p: u64,
    pub seed: u64,
    pub k_targets: usize,
    pub recovered_order_r: Option<u128>,
    pub order_info: OrderRecoveryOutcome,
    pub fb_size: usize,
    pub active_fb_cols: usize,
    pub zero_lp_relations: usize,
    pub verified_targets: usize,
    pub recovered_dlogs: Vec<Option<u128>>,
    pub block4_seq_spmv_passes: u64,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub crt_order_ops: OpCounter,
    pub anchor_ops: OpCounter,
    pub la_block4_ops: OpCounter,
    pub target_descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub cold_fpm: u64,
    pub per_target_descent_fpm_mean: f64,
    pub total_fpm: u64,
    pub amortized_fpm_per_target: f64,
    pub group_ops: u64,
}

pub fn scalar_mul_counted(
    curve: &HyperCurve5,
    base: &Div5,
    k: u128,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Div5 {
    if k == 0 {
        return Div5::ZERO;
    }
    let bits = 128 - k.leading_zeros() as u64;
    let ones = k.count_ones() as u64;
    *group_ops += bits.saturating_sub(1) + ones.saturating_sub(1);
    curve.scalar_mul(k, base, ops)
}

pub fn validate_subgroup_inputs(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> bool {
    if r <= 2 || !is_prime_u128(r) {
        return false;
    }
    if d1.is_identity() || !curve.is_valid_divisor(d1, ops) || !curve.is_valid_divisor(d2, ops) {
        return false;
    }
    if !scalar_mul_counted(curve, d1, r, ops, group_ops).is_identity() {
        return false;
    }
    if !d2.is_identity() && !scalar_mul_counted(curve, d2, r, ops, group_ops).is_identity() {
        return false;
    }
    true
}

pub fn verify_candidate_scalar(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_hat: u128,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> bool {
    let k = d_hat % r;
    scalar_mul_counted(curve, d1, k, ops, group_ops) == *d2
}

type Degree1Fb = (Vec<(u64, u64)>, BTreeMap<u64, (u32, u64)>);

pub fn build_degree1_fb(curve: &HyperCurve5, tab: &FieldTables, ops: &mut OpCounter) -> Degree1Fb {
    let p = curve.p;
    let mut fb = Vec::with_capacity((p as usize / 2) + 16);
    let mut map = BTreeMap::new();
    for x in 0..p {
        let fx = curve.f.eval(x, p, ops);
        if let Some(y) = tab.sqrt_charged(fx, ops) {
            let yc = if y == 0 { 0 } else { y.min(p - y) };
            let idx = fb.len() as u32;
            fb.push((x, yc));
            map.insert(x, (idx, yc));
        }
    }
    (fb, map)
}

#[inline]
fn sign_for_y(y: u64, y_canon: u64, p: u64) -> i64 {
    if y_canon == 0 || y == y_canon {
        1
    } else {
        debug_assert_eq!((y + y_canon) % p, 0);
        -1
    }
}

/// Canonical `(q0, q1, v0_c, v1_c)` key + exact sign (`+1` or `-1`) for an irreducible quadratic
/// prime divisor `[x^2 + q1 x + q0, v1 x + v0]`.
pub fn canonicalize_quad_lp(q_quad: &Poly, v_mod_q: &Poly, p: u64) -> ([u64; 4], i64) {
    let q0 = q_quad.coeff(0);
    let q1 = q_quad.coeff(1);
    let v0 = v_mod_q.coeff(0);
    let v1 = v_mod_q.coeff(1);
    let nv0 = if v0 == 0 { 0 } else { p - v0 };
    let nv1 = if v1 == 0 { 0 } else { p - v1 };
    if (v1, v0) <= (nv1, nv0) {
        ([q0, q1, v0, v1], 1)
    } else {
        ([q0, q1, nv0, nv1], -1)
    }
}

fn filter_active_fb_map(
    fb_map: &BTreeMap<u64, (u32, u64)>,
    rel_rows: &[RelRow],
    n_fb: usize,
) -> BTreeMap<u64, (u32, u64)> {
    let mut deg = vec![0usize; n_fb];
    for row in rel_rows {
        for &(c, _) in &row.entries {
            if (c as usize) < n_fb {
                deg[c as usize] += 1;
            }
        }
    }
    fb_map
        .iter()
        .filter(|&(_, &(c, _))| deg[c as usize] >= 2)
        .map(|(&x, &v)| (x, v))
        .collect()
}

/// Algebraic target descent expressing `n_need` random combinations `[alpha] D_1 + [beta] D_2`
/// over the active factor base (using balanced split even-model Padé degree-<=5 residuals!).
#[allow(clippy::too_many_arguments)]
fn collect_target_rows(
    curve: &HyperCurve5,
    even_model: Option<&EvenModel5>,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    fb_map: &BTreeMap<u64, (u32, u64)>,
    col_d1: u32,
    col_d2: u32,
    n_need: usize,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Vec<RelRow> {
    let p = curve.p;
    const STEP_LEN: usize = 12;
    let mut step_table = Vec::with_capacity(STEP_LEN);
    for _ in 0..STEP_LEN {
        let a = 1 + (rng.next_u64() as u128 % (r - 1));
        let b = 1 + (rng.next_u64() as u128 % (r - 1));
        let p1 = scalar_mul_counted(curve, d1, a, ops, group_ops);
        let p2 = scalar_mul_counted(curve, d2, b, ops, group_ops);
        *group_ops += 1;
        let s = curve.add(&p1, &p2, ops);
        step_table.push((s, a, b));
    }
    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;
    let mut out = Vec::with_capacity(n_need);

    for step in 1..=60_000u64 {
        if out.len() >= n_need {
            break;
        }
        if step % 512 == 0 || w.is_identity() {
            let a = 1 + (rng.next_u64() as u128 % (r - 1));
            let b = 1 + (rng.next_u64() as u128 % (r - 1));
            let p1 = scalar_mul_counted(curve, d1, a, ops, group_ops);
            let p2 = scalar_mul_counted(curve, d2, b, ops, group_ops);
            *group_ops += 1;
            w = curve.add(&p1, &p2, ops);
            alpha = a;
            beta = b;
        } else {
            let idx = rng.gen_range_usize(STEP_LEN);
            let (ref s_div, sa, sb) = step_table[idx];
            *group_ops += 1;
            w = curve.add(&w, s_div, ops);
            alpha = mod_r_add(r, alpha, sa);
            beta = mod_r_add(r, beta, sb);
        }
        if w.deg as usize != GENUS {
            continue;
        }
        let (u, v) = w.to_polys();
        let ctx = ModU::from_poly(p, &u);
        let xp = ctx.pow_xpa(0, p, ops);
        if xp[..GENUS] == ctx.base_xpa(0)[..GENUS] {
            if let Some(roots) = cz_roots(&u, tab, rng, true, ops) {
                if roots.len() == GENUS && roots.iter().all(|rx| fb_map.contains_key(rx)) {
                    let mut entries = Vec::with_capacity(7);
                    for &rx in &roots {
                        let yv = v.eval(rx, p, ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    entries.push((col_d1, mod_r_neg(r, alpha)));
                    entries.push((col_d2, mod_r_neg(r, beta)));
                    out.push(RelRow::from_mod_entries(entries, r));
                    continue;
                }
            }
        }
        if let Some(em) = even_model {
            if let Some(&(col_p0, y_p0_canon)) = fb_map.get(&em.x0) {
                let p0_sgn = sign_for_y(em.y0, y_p0_canon, p);
                if let Some((ue, ve)) = em.map_odd_divisor_to_even(&w, ops) {
                    let pades = em.pade_degree5_residuals(&ue, &ve, ops);
                    for pr in &pades {
                        if out.len() >= n_need {
                            break;
                        }
                        let deg_r = pr.d_res;
                        let split_ok = if deg_r == 1 {
                            true
                        } else {
                            let r_ctx = ModU::from_poly(p, &pr.residual);
                            let r_xp = r_ctx.pow_xpa(0, p, ops);
                            r_xp[..deg_r] == r_ctx.base_xpa(0)[..deg_r]
                        };
                        if !split_ok {
                            continue;
                        }
                        let Some(e_roots) = cz_roots(&pr.residual, tab, rng, true, ops) else {
                            continue;
                        };
                        if e_roots.len() != deg_r {
                            continue;
                        }
                        let mut entries = Vec::with_capacity(deg_r + 3);
                        let mut ok = true;
                        for &bx in &e_roots {
                            if bx == 0 {
                                continue;
                            }
                            let Some((ex, ey)) = em.eval_pade_root_point(pr, bx, ops) else {
                                ok = false;
                                break;
                            };
                            let Some((ox, oy)) = em.map_even_point_to_odd(ex, ey, ops) else {
                                continue;
                            };
                            let Some(&(col, yc)) = fb_map.get(&ox) else {
                                ok = false;
                                break;
                            };
                            let sgn = sign_for_y(oy, yc, p);
                            entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                        }
                        if !ok {
                            continue;
                        }
                        let p0_c = i64_to_mod_r(pr.p0_mult * p0_sgn, r);
                        if p0_c != 0 {
                            entries.push((col_p0, p0_c));
                        }
                        entries.push((col_d1, alpha % r));
                        entries.push((col_d2, beta % r));
                        out.push(RelRow::from_mod_entries(entries, r));
                    }
                }
            }
        }
    }
    out
}

type SingleDescentHit = (Vec<(u32, i64)>, u128, u128, bool);

/// Single-divisor algebraic descent returning `(fb_pairs, alpha, beta, is_pade_plus)` such that:
/// - if `is_pade_plus == false` (odd split): `sum c_j P_j == alpha D_1 + beta Q`
/// - if `is_pade_plus == true`  (even Padé): `sum c_j P_j + alpha D_1 + beta Q == 0`
///
/// Used for BOTH `D_1` anchoring (`q_opt = None`) AND per-target multi-target descent (`q_opt = Some(Q_k)`)!
#[allow(clippy::too_many_arguments)]
fn descend_single_target_over_fb(
    curve: &HyperCurve5,
    em: &EvenModel5,
    d1: &Div5,
    q_opt: Option<&Div5>,
    r: u128,
    fb_map: &BTreeMap<u64, (u32, u64)>,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Option<SingleDescentHit> {
    let p = curve.p;
    // Precompute small random step table over `D_1` (or `D_1, Q`).
    const STEP_LEN: usize = 8;
    let mut step_table = Vec::with_capacity(STEP_LEN);
    for _ in 0..STEP_LEN {
        let a = 1 + (rng.next_u64() as u128 % (r - 1));
        if let Some(q) = q_opt {
            let b = 1 + (rng.next_u64() as u128 % (r - 1));
            let p1 = scalar_mul_counted(curve, d1, a, ops, group_ops);
            let p2 = scalar_mul_counted(curve, q, b, ops, group_ops);
            *group_ops += 1;
            let s = curve.add(&p1, &p2, ops);
            step_table.push((s, a, b));
        } else {
            let p1 = scalar_mul_counted(curve, d1, a, ops, group_ops);
            step_table.push((p1, a, 0u128));
        }
    }
    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;
    let p0_entry = fb_map.get(&em.x0).copied();

    for step in 1..=60_000u64 {
        if step % 512 == 0 || w.is_identity() {
            let a = 1 + (rng.next_u64() as u128 % (r - 1));
            if let Some(q) = q_opt {
                let b = 1 + (rng.next_u64() as u128 % (r - 1));
                let p1 = scalar_mul_counted(curve, d1, a, ops, group_ops);
                let p2 = scalar_mul_counted(curve, q, b, ops, group_ops);
                *group_ops += 1;
                w = curve.add(&p1, &p2, ops);
                alpha = a;
                beta = b;
            } else {
                w = scalar_mul_counted(curve, d1, a, ops, group_ops);
                alpha = a;
                beta = 0;
            }
        } else {
            let idx = rng.gen_range_usize(STEP_LEN);
            let (ref s_div, sa, sb) = step_table[idx];
            *group_ops += 1;
            w = curve.add(&w, s_div, ops);
            alpha = mod_r_add(r, alpha, sa);
            beta = mod_r_add(r, beta, sb);
        }
        if q_opt.is_some() && beta == 0 {
            continue;
        }
        if q_opt.is_none() && alpha == 0 {
            continue;
        }
        if w.deg as usize != GENUS {
            continue;
        }

        let (u, v) = w.to_polys();
        let ctx = ModU::from_poly(p, &u);
        let xp = ctx.pow_xpa(0, p, ops);
        if xp[..GENUS] == ctx.base_xpa(0)[..GENUS] {
            if let Some(roots) = cz_roots(&u, tab, rng, true, ops) {
                if roots.len() == GENUS && roots.iter().all(|rx| fb_map.contains_key(rx)) {
                    let mut pairs = Vec::with_capacity(6);
                    for &rx in &roots {
                        let yv = v.eval(rx, p, ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        pairs.push((col, sign_for_y(yv, yc, p)));
                    }
                    return Some((pairs, alpha, beta, false));
                }
            }
        }

        if let Some((col_p0, y_p0_canon)) = p0_entry {
            let p0_sgn = sign_for_y(em.y0, y_p0_canon, p);
            if let Some((ue, ve)) = em.map_odd_divisor_to_even(&w, ops) {
                let pades = em.pade_degree5_residuals(&ue, &ve, ops);
                for pr in &pades {
                    let deg_r = pr.d_res;
                    let split_ok = if deg_r == 1 {
                        true
                    } else {
                        let r_ctx = ModU::from_poly(p, &pr.residual);
                        let r_xp = r_ctx.pow_xpa(0, p, ops);
                        r_xp[..deg_r] == r_ctx.base_xpa(0)[..deg_r]
                    };
                    if !split_ok {
                        continue;
                    }
                    let Some(e_roots) = cz_roots(&pr.residual, tab, rng, true, ops) else {
                        continue;
                    };
                    if e_roots.len() != deg_r {
                        continue;
                    }
                    let mut pairs = Vec::with_capacity(deg_r + 1);
                    let mut ok = true;
                    for &bx in &e_roots {
                        if bx == 0 {
                            continue;
                        }
                        let Some((ex, ey)) = em.eval_pade_root_point(pr, bx, ops) else {
                            ok = false;
                            break;
                        };
                        let Some((ox, oy)) = em.map_even_point_to_odd(ex, ey, ops) else {
                            continue;
                        };
                        let Some(&(col, yc)) = fb_map.get(&ox) else {
                            ok = false;
                            break;
                        };
                        pairs.push((col, sign_for_y(oy, yc, p)));
                    }
                    if !ok {
                        continue;
                    }
                    let p0_c = pr.p0_mult * p0_sgn;
                    if p0_c != 0 {
                        pairs.push((col_p0, p0_c));
                    }
                    return Some((pairs, alpha, beta, true));
                }
            }
        }
    }
    None
}

// ============================================================================
// Lead R3-L2: Fused Split-Even (`Y^2 = F_{12}(X)`) 4-Point Gray-Code Padé Norm Sieve
// ============================================================================

/// Collect integer FB (+ optional LP) relations using Lead R3-L2:
/// Fixes 4 non-Weierstrass even-model points `(X_0..X_3, Y_0..Y_3)`, shares ONE `4*m_fb` batch
/// inversion across BOTH `+Y_i` and `-Y_i`, and sweeps ALL `2^4 = 16` binary-reflected Gray-code
/// sign states in `1 fadd`, `0 fmul`, `0 finv` per signed FB point — harvesting BOTH:
/// - `t == 0`: exact Padé degree-`<= 5` cancellation (`p0_mult = 12 - (4 + d_R) = 3`, `6x` smoother!)
/// - `t != 0`: bucketed degree-`6` split-even residuals (`p0_mult = 2`, `7x` smoother than deg-7!)
#[allow(clippy::too_many_arguments)]
pub fn collect_fused_even_gray_int_rows(
    curve: &HyperCurve5,
    em: &EvenModel5,
    all_places: &[(u64, u64)],
    n_fb: usize,
    n_base_cols: usize,
    allow_lp: bool,
    target_excess: usize,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> (Vec<IntRelRow>, u64, [u64; 3], u64, u64) {
    let p = curve.p;
    let n_all = all_places.len();
    let mut all_map: BTreeMap<u64, (usize, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places.iter().enumerate() {
        all_map.insert(x, (i, yc));
    }
    let &(p0_idx, p0_yc) = all_map.get(&em.x0).unwrap();
    let p0_sgn = sign_for_y(em.y0, p0_yc, p);

    // Map all FB points (`x != x0`) to even model `(fb_idx, X_i, Y_i, Y_inf(X_i))` in 1 batch inv.
    let even_fb = em.batch_map_fb_to_even(&all_places[..n_fb], ops);
    let non_weier: Vec<usize> = (0..even_fb.len()).filter(|&i| even_fb[i].2 != 0).collect();
    if non_weier.len() < 8 {
        return (Vec::new(), 0, [0; 3], 0, 0);
    }

    let mut rows: Vec<IntRelRow> = Vec::new();
    let mut seen: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let mut trials = 0u64;
    let mut rels_by_lp = [0u64; 3];
    let mut t0_deg5_rels = 0u64;
    let mut tnz_deg6_rels = 0u64;

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_ts: Vec<u64> = Vec::new();

    let max_outer = if allow_lp { 400 } else { 900 };
    for _outer in 0..max_outer {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        // Sample 4 distinct non-Weierstrass even-model FB points `(P_0..P_3)`.
        let mut base_pos = [0usize; 4];
        let mut fb4 = [0usize; 4];
        let mut xs4 = [0u64; 4];
        let mut ys4 = [0u64; 4];
        let mut ys4_adj = [0u64; 4];
        let mut k = 0;
        while k < 4 {
            let pick = non_weier[rng.gen_range_usize(non_weier.len())];
            if base_pos[..k].contains(&pick) {
                continue;
            }
            let (fbi, bx, by, yinf) = even_fb[pick];
            base_pos[k] = pick;
            fb4[k] = fbi;
            xs4[k] = bx;
            ys4[k] = by;
            ys4_adj[k] = fp_sub(p, by, yinf, ops);
            k += 1;
        }

        // Initial interpolation `r_4(X)` at all-positive sign state `eps = (+1, +1, +1, +1)` (gray = 0).
        let (_u4_chk, mut r4) = build_mumford_from_points(p, &xs4, &ys4_adj, ops);

        // Collect unique active FB points excluding the 4 base points.
        let mut act_fbi: Vec<u32> = Vec::with_capacity(even_fb.len());
        let mut act_x: Vec<u64> = Vec::with_capacity(even_fb.len());
        let mut act_y: Vec<u64> = Vec::with_capacity(even_fb.len());
        let mut act_yinf: Vec<u64> = Vec::with_capacity(even_fb.len());
        let mut has_neg: Vec<bool> = Vec::with_capacity(even_fb.len());
        for (pos, &(fbi, bx, by, yinf)) in even_fb.iter().enumerate() {
            if base_pos.contains(&pos) {
                continue;
            }
            act_fbi.push(fbi as u32);
            act_x.push(bx);
            act_y.push(by);
            act_yinf.push(yinf);
            has_neg.push(by != 0);
        }

        // Build `FusedEvenGray4` in ONE fused `4 * m` batch inversion + shared `inv_u4`!
        let gray4 = FusedEvenGray4::build(p, xs4, ys4, &act_x, ops);
        let m = act_x.len();

        // Initialize `t_pos[i]` and `t_neg[i]` ONCE for sign state 0!
        let mut t_pos = vec![0u64; m];
        let mut t_neg = vec![0u64; m];
        for i in 0..m {
            let r4x = r4.eval(act_x[i], p, ops);
            let num_pos = fp_sub(p, fp_sub(p, act_y[i], act_yinf[i], ops), r4x, ops);
            let inv_u = gray4.inv_u4[i];
            let tp = fp_mul(p, num_pos, inv_u, ops);
            t_pos[i] = tp;
            if has_neg[i] {
                let two_y = fp_add(p, act_y[i], act_y[i], ops);
                let shift = fp_mul(p, two_y, inv_u, ops);
                t_neg[i] = fp_sub(p, tp, shift, ops);
            }
        }

        // Sweep ALL 16 binary-reflected Gray-code sign states `g(step) = step ^ (step >> 1)`!
        let mut prev_gray = 0usize;
        let mut sgn4 = [1i64; 4];

        for step in 0..16usize {
            if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
                break;
            }
            if step > 0 {
                let cur_gray = step ^ (step >> 1);
                let diff_bit = (cur_gray ^ prev_gray).trailing_zeros() as usize;
                let went_0_to_1 = ((cur_gray >> diff_bit) & 1) == 1;
                gray4.apply_sign_flip_pair(
                    &mut r4,
                    &mut t_pos,
                    &mut t_neg,
                    &has_neg,
                    diff_bit,
                    went_0_to_1,
                    ops,
                );
                sgn4[diff_bit] = if went_0_to_1 { -1 } else { 1 };
                prev_gray = cur_gray;
            }

            // Bucket all signed FB points by `t_pos[i]` and `t_neg[i]`.
            for t in active_ts.drain(..) {
                buckets[t as usize].clear();
            }
            for i in 0..m {
                let tp = t_pos[i];
                let b_pos = &mut buckets[tp as usize];
                if b_pos.is_empty() {
                    active_ts.push(tp);
                }
                b_pos.push((act_fbi[i], act_x[i], 1));
                if has_neg[i] {
                    let tn = t_neg[i];
                    let b_neg = &mut buckets[tn as usize];
                    if b_neg.is_empty() {
                        active_ts.push(tn);
                    }
                    b_neg.push((act_fbi[i], act_x[i], -1));
                }
            }

            // Extract BOTH `t == 0` (exact Padé degree <= 5!) AND `t != 0` (degree 6)!
            for &t in &active_ts {
                let hits = &buckets[t as usize];
                let is_t0 = t == 0;
                if is_t0 {
                    let min_h0 = if allow_lp { 3 } else { 4 };
                    if hits.len() < min_h0 || hits.len() > 5 {
                        continue;
                    }
                } else {
                    let min_h = if allow_lp { 4 } else { 5 };
                    if hits.len() < min_h || hits.len() > 6 {
                        continue;
                    }
                }

                trials += 1;
                let r_t = if is_t0 {
                    r4
                } else {
                    r4.add(&gray4.u4.scale(t, p, ops), p, ops)
                };
                let Some((e1_all, e2_all, d_res, p0_mult)) =
                    em.fast_vieta_top2_general(&gray4.u4, &r_t, ops)
                else {
                    continue;
                };
                if hits.len() > d_res || d_res - hits.len() > 2 {
                    continue;
                }
                let missing = d_res - hits.len();
                if !allow_lp && missing > 1 {
                    continue;
                }

                let mut sum_hits = 0u64;
                let mut sum_pairs = 0u64;
                for a_i in 0..hits.len() {
                    let xa = hits[a_i].1;
                    sum_hits = fp_add(p, sum_hits, xa, ops);
                    for b_item in hits.iter().skip(a_i + 1) {
                        sum_pairs = fp_add(p, sum_pairs, fp_mul(p, xa, b_item.1, ops), ops);
                    }
                }

                let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(12);
                for j in 0..4 {
                    pairs.push((fb4[j] as u32, sgn4[j]));
                }
                for &(col, _, sgn) in hits {
                    pairs.push((col, sgn));
                }
                pairs.push((p0_idx as u32, p0_mult * p0_sgn));

                let mut lp_ids = [0u32; 2];
                let n_lp: usize;

                if missing == 0 {
                    if sum_hits != e1_all || sum_pairs != e2_all {
                        continue;
                    }
                    n_lp = 0;
                } else if missing == 1 {
                    let bx_lp = fp_sub(p, e1_all, sum_hits, ops);
                    let chk = fp_add(p, sum_pairs, fp_mul(p, sum_hits, bx_lp, ops), ops);
                    if chk != e2_all {
                        continue;
                    }
                    if bx_lp == 0 {
                        if em.y_inf.eval(0, p, ops) != fp_neg(p, r_t.eval(0, p, ops), ops) {
                            continue;
                        }
                        n_lp = 0;
                    } else {
                        let Some((ox, oy)) = em.recover_odd_point_from_even_root(bx_lp, &r_t, ops)
                        else {
                            continue;
                        };
                        if fp_sqr(p, oy, ops) != curve.f.eval(ox, p, ops) {
                            continue;
                        }
                        let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                            continue;
                        };
                        let sgn = sign_for_y(oy, yc, p);
                        if idx_pt < n_fb {
                            pairs.push((idx_pt as u32, sgn));
                            n_lp = 0;
                        } else if allow_lp {
                            let lid = (idx_pt - n_fb + 1) as u32;
                            pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                            lp_ids[0] = lid;
                            n_lp = 1;
                        } else {
                            continue;
                        }
                    }
                } else {
                    let c_s1 = fp_sub(p, e1_all, sum_hits, ops);
                    let c_s2 = fp_sub(
                        p,
                        fp_sub(p, e2_all, sum_pairs, ops),
                        fp_mul(p, sum_hits, c_s1, ops),
                        ops,
                    );
                    let q_cof = Poly::from_slice(&[c_s2, fp_neg(p, c_s1, ops), 1], p);
                    let Some([bx1, bx2]) = quad_roots_det(&q_cof, tab, ops) else {
                        continue;
                    };
                    let mut ok_both = true;
                    let mut lp_cnt = 0usize;
                    for bx_lp in [bx1, bx2] {
                        if bx_lp == 0 {
                            if em.y_inf.eval(0, p, ops) != fp_neg(p, r_t.eval(0, p, ops), ops) {
                                ok_both = false;
                                break;
                            }
                            continue;
                        }
                        let Some((ox, oy)) = em.recover_odd_point_from_even_root(bx_lp, &r_t, ops)
                        else {
                            ok_both = false;
                            break;
                        };
                        if fp_sqr(p, oy, ops) != curve.f.eval(ox, p, ops) {
                            ok_both = false;
                            break;
                        }
                        let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                            ok_both = false;
                            break;
                        };
                        let sgn = sign_for_y(oy, yc, p);
                        if idx_pt < n_fb {
                            pairs.push((idx_pt as u32, sgn));
                        } else if allow_lp {
                            let lid = (idx_pt - n_fb + 1) as u32;
                            pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                            lp_ids[lp_cnt] = lid;
                            lp_cnt += 1;
                        } else {
                            ok_both = false;
                            break;
                        }
                    }
                    if !ok_both {
                        continue;
                    }
                    n_lp = lp_cnt;
                }

                let int_row = IntRelRow::from_signed(&pairs);
                if int_row.entries.is_empty() || !seen.insert(int_row.entries.clone()) {
                    continue;
                }
                rows.push(int_row);
                rels_by_lp[n_lp] += 1;
                if is_t0 {
                    t0_deg5_rels += 1;
                } else {
                    tnz_deg6_rels += 1;
                }
                if n_lp == 0 {
                    count_0lp += 1;
                } else if n_lp == 1 {
                    dsu.add_edge(0, lp_ids[0]);
                } else {
                    dsu.add_edge(lp_ids[0], lp_ids[1]);
                }
            }
        }
    }

    (rows, trials, rels_by_lp, t0_deg5_rels, tnz_deg6_rels)
}

/// Unified coordinate-only solver dispatch across Frozen Round-2 Champions and Round-3 Leads!
pub fn solve(
    arm: SolverArm,
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    match arm {
        SolverArm::FrozenR2SplitEvenPadeIc => {
            solve_frozen_r2_split_even_pade(curve, d1, d2, r, d_cap, seed)
        }
        SolverArm::FrozenR2GrayCodeSieveIc => {
            solve_frozen_r2_gray_code_sieve(curve, d1, d2, r, d_cap, seed)
        }
        SolverArm::R3L1NttRemTreeIc => solve_r3_l1_ntt_remtree_ic(curve, d1, d2, r, d_cap, seed),
        SolverArm::R3L2FusedEvenGrayIc => {
            solve_r3_l2_fused_even_gray(curve, d1, d2, r, d_cap, false, seed)
        }
        SolverArm::R3L4BlockWiedemann4Ic => {
            solve_r3_l2_fused_even_gray(curve, d1, d2, r, d_cap, true, seed)
        }
    }
}

/// Lead R3-L2 (with `use_block4 = false` isolating the Fused Split-Even Gray-Code Sieve vs
/// Frozen Round-2 champions, and `use_block4 = true` combining Lead R3-L2 + Lead R3-L4 Block
/// Wiedemann `b = 4`!).
pub fn solve_r3_l2_fused_even_gray(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    use_block4: bool,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: if use_block4 {
            SolverArm::R3L4BlockWiedemann4Ic.name()
        } else {
            SolverArm::R3L2FusedEvenGrayIc.name()
        },
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.finalize();
        return out;
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.finalize();
        return out;
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return out;
    }

    let tab = FieldTables::new(p);
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    let Some(&(x0, y0)) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut out.setup_ops) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };

    let mut fb_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0xF05E_D4E8_1111_2222);
    let (int_rows, trials, rels_by_lp, t0_rels, tnz_rels) = collect_fused_even_gray_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_base_cols,
        true,
        n_fb + 32,
        &tab,
        &mut rng,
        &mut out.rel_ops,
    );
    out.trials = trials;
    out.relations = int_rows.len() as u64;
    out.rels_by_lp = rels_by_lp;
    out.t0_pade_deg5_rels = t0_rels;
    out.t_nz_deg6_rels = tnz_rels;

    let mut rel_rows: Vec<RelRow> = int_rows
        .iter()
        .map(|ir| RelRow::from_int_row(ir, r))
        .collect();

    let active_fb_map = filter_active_fb_map(&fb_map, &rel_rows, n_fb);
    let targets = collect_target_rows(
        curve,
        Some(&em),
        d1,
        d2,
        r,
        &active_fb_map,
        col_d1,
        col_d2,
        2,
        &tab,
        &mut rng,
        &mut out.ind_ops,
        &mut out.group_ops,
    );
    if targets.len() < 2 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }
    rel_rows.extend(targets);

    let c_res = contract_2core_dcap_multi(
        &rel_rows,
        n_base_cols,
        &[col_d1 as usize, col_d2 as usize],
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;

    let cd1 = c_res.col_map_old_to_new.get(col_d1 as usize).copied();
    let cd2 = c_res.col_map_old_to_new.get(col_d2 as usize).copied();
    if let (Some(c1), Some(c2)) = (cd1, cd2) {
        if c1 != u32::MAX && c2 != u32::MAX {
            if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
                &c_res.rows,
                c_res.n_cols,
                c1 as usize,
                c2 as usize,
                r,
                seed,
                use_block4,
                &mut out.la_ops,
            ) {
                out.la_attempts = sol.attempts;
                out.seq_spmv_passes = sol.seq_spmv_passes;
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.recovered = Some(d_hat % r);
                    out.verified = true;
                }
            }
        }
    }
    out.finalize();
    out
}

/// Frozen Round-2 Champion 1 (`R2-L1`): Split Even-Model Degree-10 Norm Sieve + `D_cap` 2-Core
/// + Scalar Wiedemann (`b = 1`).
pub fn solve_frozen_r2_split_even_pade(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::FrozenR2SplitEvenPadeIc.name(),
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.finalize();
        return out;
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.finalize();
        return out;
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return out;
    }

    let tab = FieldTables::new(p);
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    let Some(&(x0, y0)) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut out.setup_ops) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };

    let mut all_map: BTreeMap<u64, (usize, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places.iter().enumerate() {
        all_map.insert(x, (i, yc));
    }
    let mut fb_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let &(p0_idx, p0_yc) = all_map.get(&em.x0).unwrap();
    let p0_sgn = sign_for_y(em.y0, p0_yc, p);

    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let even_fb = em.batch_map_fb_to_even(&all_places[..n_fb], &mut out.rel_ops);
    let mut signed_pts: Vec<(usize, u64, u64, u64, i64)> = Vec::with_capacity(2 * even_fb.len());
    for &(fb_idx, bx, by, yinf) in &even_fb {
        signed_pts.push((fb_idx, bx, by, yinf, 1));
        if by != 0 {
            signed_pts.push((fb_idx, bx, p - by, yinf, -1));
        }
    }

    let mut rng = SplitMix64::new(seed ^ 0xCAFE_BABE_1111_2222);
    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut seen: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 28;

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_ts: Vec<u64> = Vec::new();

    let max_outer_r2 = 480;
    for _outer in 0..max_outer_r2 {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        let mut xs3 = [0u64; 3];
        let mut ys3_adj = [0u64; 3];
        let mut fb3 = [0usize; 3];
        let mut sgn3 = [1i64; 3];
        let mut k = 0;
        while k < 3 {
            let pos = rng.gen_range_usize(signed_pts.len());
            let (fbi, bx, by, yinf, sgn) = signed_pts[pos];
            if fb3[..k].contains(&fbi) {
                continue;
            }
            fb3[k] = fbi;
            xs3[k] = bx;
            ys3_adj[k] = fp_sub(p, by, yinf, &mut out.rel_ops);
            sgn3[k] = sgn;
            k += 1;
        }
        let (u3, r3) = build_mumford_from_points(p, &xs3, &ys3_adj, &mut out.rel_ops);

        let mut active_pts: Vec<(usize, u64, u64, i64)> = Vec::with_capacity(signed_pts.len());
        let mut u3_vals = Vec::with_capacity(signed_pts.len());
        let mut num_vals = Vec::with_capacity(signed_pts.len());
        for &(fbi, bx, by, yinf, sgn) in &signed_pts {
            if fb3.contains(&fbi) {
                continue;
            }
            let u3x = u3.eval(bx, p, &mut out.rel_ops);
            if u3x == 0 {
                continue;
            }
            let r3x = r3.eval(bx, p, &mut out.rel_ops);
            let num = fp_sub(
                p,
                fp_sub(p, by, yinf, &mut out.rel_ops),
                r3x,
                &mut out.rel_ops,
            );
            active_pts.push((fbi, bx, 0, sgn));
            u3_vals.push(u3x);
            num_vals.push(num);
        }
        let inv_u3 = fp_batch_inv(p, &u3_vals, &mut out.rel_ops);
        for pos in 0..active_pts.len() {
            active_pts[pos].2 = fp_mul(p, num_vals[pos], inv_u3[pos], &mut out.rel_ops);
        }

        let n_q4 = 14usize.min(active_pts.len());
        for q4_step in 0..n_q4 {
            if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
                break;
            }
            let q4_idx = (q4_step * 7 + (rng.next_u64() as usize)) % active_pts.len();
            let (fb4, x4, s4, sgn4) = active_pts[q4_idx];

            let mut dxs = Vec::with_capacity(active_pts.len());
            let mut keep = Vec::with_capacity(active_pts.len());
            for (pos, &(fbi, bx, _si, _sgn)) in active_pts.iter().enumerate() {
                if fbi == fb4 || bx == x4 {
                    continue;
                }
                keep.push(pos);
                dxs.push(fp_sub(p, bx, x4, &mut out.rel_ops));
            }
            let inv_dxs = fp_batch_inv(p, &dxs, &mut out.rel_ops);
            for t in active_ts.drain(..) {
                buckets[t as usize].clear();
            }
            for k_i in 0..keep.len() {
                let (fbi, bx, si, sgn) = active_pts[keep[k_i]];
                let ds = fp_sub(p, si, s4, &mut out.rel_ops);
                let t = fp_mul(p, ds, inv_dxs[k_i], &mut out.rel_ops);
                if buckets[t as usize].is_empty() {
                    active_ts.push(t);
                }
                buckets[t as usize].push((fbi as u32, bx, sgn));
            }

            let u4 = u3.mul(&Poly::x_minus(x4, p), p, &mut out.rel_ops);
            let r4 = r3.add(&u3.scale(s4, p, &mut out.rel_ops), p, &mut out.rel_ops);

            for &t in &active_ts {
                if t == 0 {
                    continue;
                }
                let hits = &buckets[t as usize];
                if hits.len() < 4 || hits.len() > 6 {
                    continue;
                }
                out.trials += 1;
                let r_t = r4.add(&u4.scale(t, p, &mut out.rel_ops), p, &mut out.rel_ops);
                let Some((e1_all, e2_all, _d_res, p0_mult)) =
                    em.fast_vieta_top2_general(&u4, &r_t, &mut out.rel_ops)
                else {
                    continue;
                };

                let mut sum_hits = 0u64;
                let mut sum_pairs = 0u64;
                for a_i in 0..hits.len() {
                    let xa = hits[a_i].1;
                    sum_hits = fp_add(p, sum_hits, xa, &mut out.rel_ops);
                    for b_item in hits.iter().skip(a_i + 1) {
                        sum_pairs = fp_add(
                            p,
                            sum_pairs,
                            fp_mul(p, xa, b_item.1, &mut out.rel_ops),
                            &mut out.rel_ops,
                        );
                    }
                }

                let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(12);
                for j in 0..3 {
                    pairs.push((fb3[j] as u32, sgn3[j]));
                }
                pairs.push((fb4 as u32, sgn4));
                for &(col, _, sgn) in hits {
                    pairs.push((col, sgn));
                }
                pairs.push((p0_idx as u32, p0_mult * p0_sgn));

                let mut lp_ids = [0u32; 2];
                let n_lp: usize;

                if hits.len() == 6 {
                    if sum_hits != e1_all || sum_pairs != e2_all {
                        continue;
                    }
                    n_lp = 0;
                } else if hits.len() == 5 {
                    let bx_lp = fp_sub(p, e1_all, sum_hits, &mut out.rel_ops);
                    let chk = fp_add(
                        p,
                        sum_pairs,
                        fp_mul(p, sum_hits, bx_lp, &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    if chk != e2_all {
                        continue;
                    }
                    if bx_lp == 0 {
                        if em.y_inf.eval(0, p, &mut out.rel_ops)
                            != fp_neg(p, r_t.eval(0, p, &mut out.rel_ops), &mut out.rel_ops)
                        {
                            continue;
                        }
                        n_lp = 0;
                    } else {
                        let Some((ox, oy)) =
                            em.recover_odd_point_from_even_root(bx_lp, &r_t, &mut out.rel_ops)
                        else {
                            continue;
                        };
                        if fp_sqr(p, oy, &mut out.rel_ops) != curve.f.eval(ox, p, &mut out.rel_ops)
                        {
                            continue;
                        }
                        let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                            continue;
                        };
                        let sgn = sign_for_y(oy, yc, p);
                        if idx_pt < n_fb {
                            pairs.push((idx_pt as u32, sgn));
                            n_lp = 0;
                        } else {
                            let lid = (idx_pt - n_fb + 1) as u32;
                            pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                            lp_ids[0] = lid;
                            n_lp = 1;
                        }
                    }
                } else {
                    let c_s1 = fp_sub(p, e1_all, sum_hits, &mut out.rel_ops);
                    let c_s2 = fp_sub(
                        p,
                        fp_sub(p, e2_all, sum_pairs, &mut out.rel_ops),
                        fp_mul(p, sum_hits, c_s1, &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    let q_cof = Poly::from_slice(&[c_s2, fp_neg(p, c_s1, &mut out.rel_ops), 1], p);
                    let Some([bx1, bx2]) = quad_roots_det(&q_cof, &tab, &mut out.rel_ops) else {
                        continue;
                    };
                    let mut ok_both = true;
                    let mut lp_cnt = 0usize;
                    for bx_lp in [bx1, bx2] {
                        if bx_lp == 0 {
                            if em.y_inf.eval(0, p, &mut out.rel_ops)
                                != fp_neg(p, r_t.eval(0, p, &mut out.rel_ops), &mut out.rel_ops)
                            {
                                ok_both = false;
                                break;
                            }
                            continue;
                        }
                        let Some((ox, oy)) =
                            em.recover_odd_point_from_even_root(bx_lp, &r_t, &mut out.rel_ops)
                        else {
                            ok_both = false;
                            break;
                        };
                        if fp_sqr(p, oy, &mut out.rel_ops) != curve.f.eval(ox, p, &mut out.rel_ops)
                        {
                            ok_both = false;
                            break;
                        }
                        let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                            ok_both = false;
                            break;
                        };
                        let sgn = sign_for_y(oy, yc, p);
                        if idx_pt < n_fb {
                            pairs.push((idx_pt as u32, sgn));
                        } else {
                            let lid = (idx_pt - n_fb + 1) as u32;
                            pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                            lp_ids[lp_cnt] = lid;
                            lp_cnt += 1;
                        }
                    }
                    if !ok_both {
                        continue;
                    }
                    n_lp = lp_cnt;
                }

                let int_row = IntRelRow::from_signed(&pairs);
                if int_row.entries.is_empty() || !seen.insert(int_row.entries.clone()) {
                    continue;
                }
                rel_rows.push(RelRow::from_int_row(&int_row, r));
                out.relations += 1;
                out.rels_by_lp[n_lp] += 1;
                out.t_nz_deg6_rels += 1;
                if n_lp == 0 {
                    count_0lp += 1;
                } else if n_lp == 1 {
                    dsu.add_edge(0, lp_ids[0]);
                } else {
                    dsu.add_edge(lp_ids[0], lp_ids[1]);
                }
            }
        }
    }

    let active_fb_map = filter_active_fb_map(&fb_map, &rel_rows, n_fb);
    let targets = collect_target_rows(
        curve,
        Some(&em),
        d1,
        d2,
        r,
        &active_fb_map,
        col_d1,
        col_d2,
        2,
        &tab,
        &mut rng,
        &mut out.ind_ops,
        &mut out.group_ops,
    );
    if targets.len() < 2 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }
    rel_rows.extend(targets);

    let c_res = contract_2core_dcap_multi(
        &rel_rows,
        n_base_cols,
        &[col_d1 as usize, col_d2 as usize],
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;

    let cd1 = c_res.col_map_old_to_new.get(col_d1 as usize).copied();
    let cd2 = c_res.col_map_old_to_new.get(col_d2 as usize).copied();
    if let (Some(c1), Some(c2)) = (cd1, cd2) {
        if c1 != u32::MAX && c2 != u32::MAX {
            if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
                &c_res.rows,
                c_res.n_cols,
                c1 as usize,
                c2 as usize,
                r,
                seed,
                false,
                &mut out.la_ops,
            ) {
                out.la_attempts = sol.attempts;
                out.seq_spmv_passes = sol.seq_spmv_passes;
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.recovered = Some(d_hat % r);
                    out.verified = true;
                }
            }
        }
    }
    out.finalize();
    out
}

/// Frozen Round-2 Champion 2 (`R2-L3`): 2-Parameter Binary-Reflected Gray-Code Degree-7 Even-Model
/// Sieve + `D_cap` 2-Core + Scalar Wiedemann (`b = 1`).
pub fn solve_frozen_r2_gray_code_sieve(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::FrozenR2GrayCodeSieveIc.name(),
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.finalize();
        return out;
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.finalize();
        return out;
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return out;
    }

    let tab = FieldTables::new(p);
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    let Some(&(x0, y0)) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut out.setup_ops) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };

    let mut all_map: BTreeMap<u64, (usize, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places.iter().enumerate() {
        all_map.insert(x, (i, yc));
    }
    let mut fb_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let &(p0_idx, p0_yc) = all_map.get(&em.x0).unwrap();
    let p0_sgn = sign_for_y(em.y0, p0_yc, p);

    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let even_fb = em.batch_map_fb_to_even(&all_places[..n_fb], &mut out.setup_ops);
    let mut signed_pts: Vec<(usize, u64, u64, u64, i64)> = Vec::with_capacity(2 * even_fb.len());
    for &(fb_idx, bx, by, yinf) in &even_fb {
        signed_pts.push((fb_idx, bx, by, yinf, 1));
        if by != 0 {
            signed_pts.push((fb_idx, bx, p - by, yinf, -1));
        }
    }

    let mut rng = SplitMix64::new(seed ^ 0x9876_5432_10FE_DCBA);
    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut seen: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 28;

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_bs: Vec<u64> = Vec::new();
    let mut gray_bits = 1usize;
    while (1u64 << (gray_bits + 1)) < p && gray_bits < 9 {
        gray_bits += 1;
    }
    let n_gray_steps = (1usize << gray_bits).min((p - 1) as usize);

    let max_outer_r2 = if p <= 100 { 480 } else { 180 };
    for _outer in 0..max_outer_r2 {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        let mut xs3 = [0u64; 3];
        let mut ys3_adj = [0u64; 3];
        let mut fb3 = [0usize; 3];
        let mut sgn3 = [1i64; 3];
        let mut k = 0;
        while k < 3 {
            let pos = rng.gen_range_usize(signed_pts.len());
            let (fbi, bx, by, yinf, sgn) = signed_pts[pos];
            if fb3[..k].contains(&fbi) {
                continue;
            }
            fb3[k] = fbi;
            xs3[k] = bx;
            ys3_adj[k] = fp_sub(p, by, yinf, &mut out.rel_ops);
            sgn3[k] = sgn;
            k += 1;
        }
        let (u3, r3) = build_mumford_from_points(p, &xs3, &ys3_adj, &mut out.rel_ops);

        let mut meta: Vec<(u32, u64, i64)> = Vec::with_capacity(signed_pts.len());
        let mut xs_act: Vec<u64> = Vec::with_capacity(signed_pts.len());
        let mut u3_vals = Vec::with_capacity(signed_pts.len());
        let mut num_vals = Vec::with_capacity(signed_pts.len());
        for &(fbi, bx, by, yinf, sgn) in &signed_pts {
            if fb3.contains(&fbi) {
                continue;
            }
            let u3x = u3.eval(bx, p, &mut out.rel_ops);
            if u3x == 0 {
                continue;
            }
            let r3x = r3.eval(bx, p, &mut out.rel_ops);
            meta.push((fbi as u32, bx, sgn));
            xs_act.push(bx);
            u3_vals.push(u3x);
            num_vals.push(fp_sub(
                p,
                fp_sub(p, by, yinf, &mut out.rel_ops),
                r3x,
                &mut out.rel_ops,
            ));
        }
        let inv_u3 = fp_batch_inv(p, &u3_vals, &mut out.rel_ops);
        let mut b_cur: Vec<u64> = (0..meta.len())
            .map(|i| fp_mul(p, num_vals[i], inv_u3[i], &mut out.rel_ops))
            .collect();
        let gray_tab = GrayCodeStepTable::build(p, &xs_act, gray_bits, &mut out.rel_ops);

        let mut prev_a = 0usize;
        for step in 1..n_gray_steps {
            if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
                break;
            }
            let cur_a = step ^ (step >> 1);
            let diff_bit = (cur_a ^ prev_a).trailing_zeros() as usize;
            let went_0_to_1 = ((cur_a >> diff_bit) & 1) == 1;
            gray_tab.apply_step(&mut b_cur, diff_bit, went_0_to_1, &mut out.rel_ops);
            prev_a = cur_a;
            if cur_a == 0 {
                continue;
            }
            let a_fp = (cur_a as u64) % p;

            for b in active_bs.drain(..) {
                buckets[b as usize].clear();
            }
            for (pos, &b_val) in b_cur.iter().enumerate() {
                let bucket = &mut buckets[b_val as usize];
                if bucket.is_empty() {
                    active_bs.push(b_val);
                }
                bucket.push(meta[pos]);
            }

            for &b_fp in &active_bs {
                let hits = &buckets[b_fp as usize];
                if hits.len() < 5 || hits.len() > 7 {
                    continue;
                }
                out.trials += 1;
                let lin = Poly::from_slice(&[b_fp, a_fp], p);
                let r_ab = r3.add(&lin.mul(&u3, p, &mut out.rel_ops), p, &mut out.rel_ops);
                let Some((e1_all, e2_all, _d_res, p0_mult)) =
                    em.fast_vieta_top2_general(&u3, &r_ab, &mut out.rel_ops)
                else {
                    continue;
                };

                let mut sum_hits = 0u64;
                let mut sum_pairs = 0u64;
                for a_i in 0..hits.len() {
                    let xa = hits[a_i].1;
                    sum_hits = fp_add(p, sum_hits, xa, &mut out.rel_ops);
                    for b_item in hits.iter().skip(a_i + 1) {
                        sum_pairs = fp_add(
                            p,
                            sum_pairs,
                            fp_mul(p, xa, b_item.1, &mut out.rel_ops),
                            &mut out.rel_ops,
                        );
                    }
                }

                let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(12);
                for j in 0..3 {
                    pairs.push((fb3[j] as u32, sgn3[j]));
                }
                for &(col, _, sgn) in hits {
                    pairs.push((col, sgn));
                }
                pairs.push((p0_idx as u32, p0_mult * p0_sgn));

                let mut lp_ids = [0u32; 2];
                let n_lp: usize;

                if hits.len() == 7 {
                    if sum_hits != e1_all || sum_pairs != e2_all {
                        continue;
                    }
                    n_lp = 0;
                } else if hits.len() == 6 {
                    let bx_lp = fp_sub(p, e1_all, sum_hits, &mut out.rel_ops);
                    let chk = fp_add(
                        p,
                        sum_pairs,
                        fp_mul(p, sum_hits, bx_lp, &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    if chk != e2_all {
                        continue;
                    }
                    if bx_lp == 0 {
                        if em.y_inf.eval(0, p, &mut out.rel_ops)
                            != fp_neg(p, r_ab.eval(0, p, &mut out.rel_ops), &mut out.rel_ops)
                        {
                            continue;
                        }
                        n_lp = 0;
                    } else {
                        let Some((ox, oy)) =
                            em.recover_odd_point_from_even_root(bx_lp, &r_ab, &mut out.rel_ops)
                        else {
                            continue;
                        };
                        if fp_sqr(p, oy, &mut out.rel_ops) != curve.f.eval(ox, p, &mut out.rel_ops)
                        {
                            continue;
                        }
                        let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                            continue;
                        };
                        let sgn = sign_for_y(oy, yc, p);
                        if idx_pt < n_fb {
                            pairs.push((idx_pt as u32, sgn));
                            n_lp = 0;
                        } else {
                            let lid = (idx_pt - n_fb + 1) as u32;
                            pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                            lp_ids[0] = lid;
                            n_lp = 1;
                        }
                    }
                } else {
                    let c_s1 = fp_sub(p, e1_all, sum_hits, &mut out.rel_ops);
                    let c_s2 = fp_sub(
                        p,
                        fp_sub(p, e2_all, sum_pairs, &mut out.rel_ops),
                        fp_mul(p, sum_hits, c_s1, &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    let q_cof = Poly::from_slice(&[c_s2, fp_neg(p, c_s1, &mut out.rel_ops), 1], p);
                    let Some([bx1, bx2]) = quad_roots_det(&q_cof, &tab, &mut out.rel_ops) else {
                        continue;
                    };
                    let mut ok_both = true;
                    let mut lp_cnt = 0usize;
                    for bx_lp in [bx1, bx2] {
                        if bx_lp == 0 {
                            if em.y_inf.eval(0, p, &mut out.rel_ops)
                                != fp_neg(p, r_ab.eval(0, p, &mut out.rel_ops), &mut out.rel_ops)
                            {
                                ok_both = false;
                                break;
                            }
                            continue;
                        }
                        let Some((ox, oy)) =
                            em.recover_odd_point_from_even_root(bx_lp, &r_ab, &mut out.rel_ops)
                        else {
                            ok_both = false;
                            break;
                        };
                        if fp_sqr(p, oy, &mut out.rel_ops) != curve.f.eval(ox, p, &mut out.rel_ops)
                        {
                            ok_both = false;
                            break;
                        }
                        let Some(&(idx_pt, yc)) = all_map.get(&ox) else {
                            ok_both = false;
                            break;
                        };
                        let sgn = sign_for_y(oy, yc, p);
                        if idx_pt < n_fb {
                            pairs.push((idx_pt as u32, sgn));
                        } else {
                            let lid = (idx_pt - n_fb + 1) as u32;
                            pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                            lp_ids[lp_cnt] = lid;
                            lp_cnt += 1;
                        }
                    }
                    if !ok_both {
                        continue;
                    }
                    n_lp = lp_cnt;
                }

                let int_row = IntRelRow::from_signed(&pairs);
                if int_row.entries.is_empty() || !seen.insert(int_row.entries.clone()) {
                    continue;
                }
                rel_rows.push(RelRow::from_int_row(&int_row, r));
                out.relations += 1;
                out.rels_by_lp[n_lp] += 1;
                if n_lp == 0 {
                    count_0lp += 1;
                } else if n_lp == 1 {
                    dsu.add_edge(0, lp_ids[0]);
                } else {
                    dsu.add_edge(lp_ids[0], lp_ids[1]);
                }
            }
        }
    }

    let active_fb_map = filter_active_fb_map(&fb_map, &rel_rows, n_fb);
    let targets = collect_target_rows(
        curve,
        Some(&em),
        d1,
        d2,
        r,
        &active_fb_map,
        col_d1,
        col_d2,
        2,
        &tab,
        &mut rng,
        &mut out.ind_ops,
        &mut out.group_ops,
    );
    if targets.len() < 2 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }
    rel_rows.extend(targets);

    let c_res = contract_2core_dcap_multi(
        &rel_rows,
        n_base_cols,
        &[col_d1 as usize, col_d2 as usize],
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;

    let cd1 = c_res.col_map_old_to_new.get(col_d1 as usize).copied();
    let cd2 = c_res.col_map_old_to_new.get(col_d2 as usize).copied();
    if let (Some(c1), Some(c2)) = (cd1, cd2) {
        if c1 != u32::MAX && c2 != u32::MAX {
            if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
                &c_res.rows,
                c_res.n_cols,
                c1 as usize,
                c2 as usize,
                r,
                seed,
                false,
                &mut out.la_ops,
            ) {
                out.la_attempts = sol.attempts;
                out.seq_spmv_passes = sol.seq_spmv_passes;
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.recovered = Some(d_hat % r);
                    out.verified = true;
                }
            }
        }
    }
    out.finalize();
    out
}

/// Lead R3-L1: E2E Coordinate-Only HECDLP using Multi-Prime NTT + Newton-Reciprocal Subproduct &
/// Remainder-Tree Batch Smoothness Oracle (`P_B(x) mod T_U`) + `D_cap` 2-Core + Block Wiedemann (`b = 4`)!
pub fn solve_r3_l1_ntt_remtree_ic(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::R3L1NttRemTreeIc.name(),
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.finalize();
        return out;
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.finalize();
        return out;
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return out;
    }

    let tab = FieldTables::new(p);
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 80) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    let mut fb_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    let mut fb_xs = Vec::with_capacity(n_fb);
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
        fb_xs.push(x);
    }
    let mut lp_deg1_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places[n_fb..].iter().enumerate() {
        lp_deg1_map.insert(x, ((i + 1) as u32, yc));
    }

    // Cold setup: build `P_B(x) = prod_{x in B} (x - x_i)` with NTT-2Prime backend!
    let fb_prod =
        FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Ntt2Prime, &mut out.setup_ops);
    let em_opt = all_places[..n_fb]
        .iter()
        .find(|&&(_, y)| y != 0)
        .and_then(|&(x0, y0)| {
            EvenModel5::from_odd_curve_at(curve, x0, y0, &mut out.setup_ops).ok()
        });

    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0x1111_2222_3333_4444);
    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut quad_lp_ids: BTreeMap<[u64; 4], u32> = BTreeMap::new();
    let mut next_lp_id = (n_all - n_fb) as u32 + 1;
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex(next_lp_id);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 24;

    let batch_m = if n_fb >= 220 { 64usize } else { 32usize };
    let mut batch_u = Vec::with_capacity(batch_m);
    let mut batch_v = Vec::with_capacity(batch_m);
    let mut batch_lhs: Vec<Vec<(u32, i64)>> = Vec::with_capacity(batch_m);

    for _round in 0..8000 {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        batch_u.clear();
        batch_v.clear();
        batch_lhs.clear();

        for _ in 0..batch_m {
            let mut xs = [0u64; 6];
            let mut ys = [0u64; 6];
            let mut lhs = Vec::with_capacity(6);
            let mut k = 0;
            while k < 6 {
                let idx = rng.gen_range_usize(n_fb);
                let (x, yc) = all_places[idx];
                if xs[..k].contains(&x) {
                    continue;
                }
                let neg = yc != 0 && (rng.next_u64() & 1) == 1;
                xs[k] = x;
                ys[k] = if neg { p - yc } else { yc };
                lhs.push((idx as u32, if neg { -1 } else { 1 }));
                k += 1;
            }
            let (u6, v6) = build_mumford_from_points(p, &xs, &ys, &mut out.rel_ops);
            let num = curve
                .f
                .sub(&v6.sqr(p, &mut out.rel_ops), p, &mut out.rel_ops);
            let (q, rem) = num.divrem(&u6, p, &mut out.rel_ops);
            if !rem.is_zero() || q.deg() != GENUS as isize {
                continue;
            }
            let u_red = q.make_monic(p, &mut out.rel_ops);
            let v_red = v6.neg(p, &mut out.rel_ops).rem(&u_red, p, &mut out.rel_ops);
            batch_u.push(u_red);
            batch_v.push(v_red);
            batch_lhs.push(lhs);
        }
        if batch_u.is_empty() {
            continue;
        }
        out.trials += batch_u.len() as u64;
        let hits = batch_classify_remtree(
            &fb_prod,
            &batch_u,
            &tab,
            &mut rng,
            RemTreeBackend::Ntt2Prime,
            true,
            true,
            &mut out.rel_ops,
        );

        for (bi, hit) in hits.into_iter().enumerate() {
            if matches!(hit, RemTreeHit::Rejected) {
                continue;
            }
            let v = &batch_v[bi];
            let mut pairs = batch_lhs[bi].clone();
            let mut lp_verts = [0u32; 2];
            let mut n_lp = 0usize;

            match hit {
                RemTreeHit::ZeroLp { fb_roots } => {
                    if fb_roots.len() != GENUS {
                        continue;
                    }
                    let mut ok = true;
                    for &rx in &fb_roots {
                        let Some(&(col, yc)) = fb_map.get(&rx) else {
                            ok = false;
                            break;
                        };
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        pairs.push((col, -sign_for_y(yv, yc, p)));
                    }
                    if !ok {
                        continue;
                    }
                }
                RemTreeHit::Deg1OneLp { fb_roots, lp_x } => {
                    if fb_roots.len() != 4 {
                        continue;
                    }
                    let Some(&(lid, yc_lp)) = lp_deg1_map.get(&lp_x) else {
                        continue;
                    };
                    let mut ok = true;
                    for &rx in &fb_roots {
                        let Some(&(col, yc)) = fb_map.get(&rx) else {
                            ok = false;
                            break;
                        };
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        pairs.push((col, -sign_for_y(yv, yc, p)));
                    }
                    if !ok {
                        continue;
                    }
                    let ylp = v.eval(lp_x, p, &mut out.rel_ops);
                    pairs.push(((n_base_cols as u32) + (lid - 1), -sign_for_y(ylp, yc_lp, p)));
                    lp_verts[0] = lid;
                    n_lp = 1;
                }
                RemTreeHit::Deg1TwoLp {
                    fb_roots,
                    lp1_x,
                    lp2_x,
                } => {
                    if fb_roots.len() != 3 {
                        continue;
                    }
                    let (Some(&(lid1, yc1)), Some(&(lid2, yc2))) =
                        (lp_deg1_map.get(&lp1_x), lp_deg1_map.get(&lp2_x))
                    else {
                        continue;
                    };
                    let mut ok = true;
                    for &rx in &fb_roots {
                        let Some(&(col, yc)) = fb_map.get(&rx) else {
                            ok = false;
                            break;
                        };
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        pairs.push((col, -sign_for_y(yv, yc, p)));
                    }
                    if !ok {
                        continue;
                    }
                    let y1 = v.eval(lp1_x, p, &mut out.rel_ops);
                    let y2 = v.eval(lp2_x, p, &mut out.rel_ops);
                    pairs.push(((n_base_cols as u32) + (lid1 - 1), -sign_for_y(y1, yc1, p)));
                    pairs.push(((n_base_cols as u32) + (lid2 - 1), -sign_for_y(y2, yc2, p)));
                    lp_verts[0] = lid1;
                    lp_verts[1] = lid2;
                    n_lp = 2;
                }
                RemTreeHit::QuadOneLp { fb_roots, q_lp } => {
                    if fb_roots.len() != 3
                        || !is_irreducible_quadratic(&q_lp, &tab, &mut out.rel_ops)
                    {
                        continue;
                    }
                    let mut ok = true;
                    for &rx in &fb_roots {
                        let Some(&(col, yc)) = fb_map.get(&rx) else {
                            ok = false;
                            break;
                        };
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        pairs.push((col, -sign_for_y(yv, yc, p)));
                    }
                    if !ok {
                        continue;
                    }
                    let vq = v.rem(&q_lp, p, &mut out.rel_ops);
                    let (key, sgn_q) = canonicalize_quad_lp(&q_lp, &vq, p);
                    let lid = *quad_lp_ids.entry(key).or_insert_with(|| {
                        let id = next_lp_id;
                        next_lp_id += 1;
                        id
                    });
                    dsu.ensure_vertex(lid);
                    pairs.push(((n_base_cols as u32) + (lid - 1), -sgn_q));
                    lp_verts[0] = lid;
                    n_lp = 1;
                }
                RemTreeHit::Rejected => continue,
            }

            let row = RelRow::from_signed(&pairs, r);
            if row.entries.is_empty() {
                continue;
            }
            rel_rows.push(row);
            out.relations += 1;
            out.rels_by_lp[n_lp] += 1;
            if n_lp == 0 {
                count_0lp += 1;
            } else if n_lp == 1 {
                dsu.add_edge(0, lp_verts[0]);
            } else {
                dsu.add_edge(lp_verts[0], lp_verts[1]);
            }
        }
    }

    let active_fb_map = filter_active_fb_map(&fb_map, &rel_rows, n_fb);
    let targets = collect_target_rows(
        curve,
        em_opt.as_ref(),
        d1,
        d2,
        r,
        &active_fb_map,
        col_d1,
        col_d2,
        2,
        &tab,
        &mut rng,
        &mut out.ind_ops,
        &mut out.group_ops,
    );
    if targets.len() < 2 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }
    rel_rows.extend(targets);

    let c_res = contract_2core_dcap_multi(
        &rel_rows,
        n_base_cols,
        &[col_d1 as usize, col_d2 as usize],
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;

    let cd1 = c_res.col_map_old_to_new.get(col_d1 as usize).copied();
    let cd2 = c_res.col_map_old_to_new.get(col_d2 as usize).copied();
    if let (Some(c1), Some(c2)) = (cd1, cd2) {
        if c1 != u32::MAX && c2 != u32::MAX {
            if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
                &c_res.rows,
                c_res.n_cols,
                c1 as usize,
                c2 as usize,
                r,
                seed,
                true,
                &mut out.la_ops,
            ) {
                out.la_attempts = sol.attempts;
                out.seq_spmv_passes = sol.seq_spmv_passes;
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.recovered = Some(d_hat % r);
                    out.verified = true;
                }
            }
        }
    }
    out.finalize();
    out
}

// ============================================================================
// Lead R3-L4 (Part A): Head-to-Head Scalar (`b = 1`) vs Block (`b = 4`) Wiedemann
// ============================================================================

/// Build ONE real `D_cap`-contracted `Jac(C_5)` relation matrix (from `FusedEvenGray4`) and run
/// BOTH Frozen-R2 Scalar Wiedemann (`b = 1`) AND Lead R3-L4 Block Wiedemann (`b = 4`) on the
/// EXACT SAME matrix!
pub fn compare_scalar_vs_block4_on_same_matrix(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> WiedemannHeadToHead {
    let p = curve.p;
    let mut out = WiedemannHeadToHead {
        p,
        r,
        seed,
        ..WiedemannHeadToHead::default()
    };
    let tab = FieldTables::new(p);
    let mut setup_ops = OpCounter::default();
    let mut group_ops = 0u64;
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    let Some(&(x0, y0)) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0) else {
        return out;
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut setup_ops) else {
        return out;
    };
    let mut fb_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0xB4B4_AAAA_1234_5678);
    let (int_rows, _, _, _, _) = collect_fused_even_gray_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_base_cols,
        true,
        n_fb + 32,
        &tab,
        &mut rng,
        &mut setup_ops,
    );
    let mut rel_rows: Vec<RelRow> = int_rows
        .iter()
        .map(|ir| RelRow::from_int_row(ir, r))
        .collect();
    let active_fb_map = filter_active_fb_map(&fb_map, &rel_rows, n_fb);
    let targets = collect_target_rows(
        curve,
        Some(&em),
        d1,
        d2,
        r,
        &active_fb_map,
        col_d1,
        col_d2,
        2,
        &tab,
        &mut rng,
        &mut setup_ops,
        &mut group_ops,
    );
    if targets.len() < 2 {
        return out;
    }
    rel_rows.extend(targets);

    let c_res = contract_2core_dcap_multi(
        &rel_rows,
        n_base_cols,
        &[col_d1 as usize, col_d2 as usize],
        d_cap,
        24,
        r,
        &mut setup_ops,
    );
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;

    let (Some(c1), Some(c2)) = (
        c_res.col_map_old_to_new.get(col_d1 as usize).copied(),
        c_res.col_map_old_to_new.get(col_d2 as usize).copied(),
    ) else {
        return out;
    };
    if c1 == u32::MAX || c2 == u32::MAX {
        return out;
    }

    // Arm A: Frozen-R2 Scalar Wiedemann (`b = 1`)
    let mut ops_s = OpCounter::default();
    if let Some(sol_s) =
        scalar_wiedemann_nullspace(&c_res.rows, c_res.n_cols, seed, r, 4, &mut ops_s)
    {
        out.scalar_attempts = sol_s.attempts;
        out.scalar_seq_spmv_passes = sol_s.seq_spmv_passes;
        if let Some(inv1) = mod_r_inv(r, sol_s.nullspace_vec[c1 as usize]) {
            let d_hat = mod_r_mul(r, sol_s.nullspace_vec[c2 as usize], inv1);
            out.scalar_verified = curve.scalar_mul(d_hat, d1, &mut OpCounter::default()) == *d2;
        }
    }
    out.scalar_la_fpm = ops_s.fpm();

    // Arm B: Lead R3-L4 Block Wiedemann (`b = 4`)
    let mut ops_b = OpCounter::default();
    if let Some(sol_b) =
        block_wiedemann_nullspace_b4(&c_res.rows, c_res.n_cols, seed, r, 4, &mut ops_b)
    {
        out.block4_attempts = sol_b.attempts;
        out.block4_seq_spmv_passes = sol_b.seq_spmv_passes;
        if let Some(inv1) = mod_r_inv(r, sol_b.nullspace_vec[c1 as usize]) {
            let d_hat = mod_r_mul(r, sol_b.nullspace_vec[c2 as usize], inv1);
            out.block4_verified = curve.scalar_mul(d_hat, d1, &mut OpCounter::default()) == *d2;
        }
    }
    out.block4_la_fpm = ops_b.fpm();

    if out.block4_seq_spmv_passes > 0 {
        out.spmv_pass_speedup =
            (out.scalar_seq_spmv_passes as f64) / (out.block4_seq_spmv_passes as f64);
    }
    if out.block4_la_fpm > 0 {
        out.la_fpm_speedup = (out.scalar_la_fpm as f64) / (out.block4_la_fpm as f64);
    }
    out
}

// ============================================================================
// Lead R3-L4 (Part B): Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`)
// ============================================================================

/// Compact integer `0LP` rows via 2-core peeling of degree-1 columns so every surviving column
/// has degree `>= 2` and forms a clean compact `[0..n_active)` integer matrix for CRT order recovery!
fn compact_zero_lp_int_rows(
    raw_rows: &[IntRelRow],
    n_fb: usize,
) -> (Vec<IntRelRow>, Vec<u32>, usize) {
    let mut alive = vec![true; raw_rows.len()];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_fb];
    for (ri, row) in raw_rows.iter().enumerate() {
        for &(c, _) in &row.entries {
            if (c as usize) < n_fb {
                col_rows[c as usize].push(ri);
            }
        }
    }
    let mut deg: Vec<usize> = col_rows.iter().map(|v| v.len()).collect();
    let mut queue: Vec<usize> = (0..n_fb).filter(|&c| deg[c] == 1).collect();
    while let Some(c) = queue.pop() {
        if deg[c] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c].iter().find(|&&r_idx| alive[r_idx]) else {
            deg[c] = 0;
            continue;
        };
        alive[ri] = false;
        for &(ck, _) in &raw_rows[ri].entries {
            let cu = ck as usize;
            if cu < n_fb {
                deg[cu] = deg[cu].saturating_sub(1);
                if deg[cu] == 1 {
                    queue.push(cu);
                }
            }
        }
    }
    let mut old_to_new = vec![u32::MAX; n_fb];
    let mut next_id = 0u32;
    for (c, &d) in deg.iter().enumerate() {
        if d >= 2 {
            old_to_new[c] = next_id;
            next_id += 1;
        }
    }
    let mut compact_rows = Vec::new();
    for (ri, row) in raw_rows.iter().enumerate() {
        if !alive[ri] {
            continue;
        }
        let mut pairs = Vec::with_capacity(row.entries.len());
        let mut ok = true;
        for &(c, v) in &row.entries {
            let cu = c as usize;
            if cu >= n_fb || old_to_new[cu] == u32::MAX {
                ok = false;
                break;
            }
            pairs.push((old_to_new[cu], v));
        }
        if ok && !pairs.is_empty() {
            compact_rows.push(IntRelRow::from_signed(&pairs));
        }
    }
    (compact_rows, old_to_new, next_id as usize)
}

/// Lead R3-L4 (Part B): Coordinate-Only Order-Free (`r = None`) Full-Kernel Multi-Target HECDLP!
/// Recovers the exact prime order `r = ord(D_1)` AND solves ALL `K` targets `[d_k] D_1 == Q_k`
/// from ONE cold `0LP` FusedEvenGray4 relation harvest + ONE Multi-Prime CRT order recovery +
/// ONE Block Wiedemann (`b = 4`) full FB log vector `ell` + `K` fast Padé descents + `O(g)` dot products!
pub fn solve_order_free_multi_target_r3(
    curve: &HyperCurve5,
    d1: &Div5,
    targets: &[Div5],
    seed: u64,
) -> MultiTargetOrderFreeOutcome {
    let p = curve.p;
    let k_targets = targets.len();
    let mut out = MultiTargetOrderFreeOutcome {
        p,
        seed,
        k_targets,
        recovered_dlogs: vec![None; k_targets],
        ..MultiTargetOrderFreeOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, None).is_err() {
        return out;
    }
    if d1.is_identity() || !curve.is_valid_divisor(d1, &mut out.setup_ops) {
        return out;
    }
    for q in targets {
        if !curve.is_valid_divisor(q, &mut out.setup_ops) {
            return out;
        }
    }

    let tab = FieldTables::new(p);
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    // Use all degree-1 curve places at small primes (up to 96) so every split residual is pure 0LP!
    let n_fb = if n_all <= 96 {
        n_all
    } else {
        ((n_all * 82) / 100).clamp(16.min(n_all), n_all)
    };
    out.fb_size = n_fb;

    let Some(&(x0, y0)) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0) else {
        return out;
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut out.setup_ops) else {
        return out;
    };

    let mut rng = SplitMix64::new(seed ^ 0x4F52_4445_5246_5245);
    // Step 1: Collect pure `0LP` integer relations using Lead R3-L2 (`FusedEvenGray4`)!
    let (raw_int_rows, _, _, _, _) = collect_fused_even_gray_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_fb,
        false,
        n_fb + 18,
        &tab,
        &mut rng,
        &mut out.rel_ops,
    );
    let (compact_int_rows, old_to_new, n_active_cols) =
        compact_zero_lp_int_rows(&raw_int_rows, n_fb);
    out.active_fb_cols = n_active_cols;
    out.zero_lp_relations = compact_int_rows.len();
    if n_active_cols < 8 || compact_int_rows.len() < n_active_cols + 4 {
        return out;
    }

    // Step 2: Order-Free Multi-Prime CRT Wiedemann recovering exact prime `r = ord(D_1)`!
    let ord_info = recover_order_via_crt_wiedemann(
        &compact_int_rows,
        n_active_cols,
        curve,
        d1,
        seed,
        &mut out.crt_order_ops,
        &mut out.group_ops,
    );
    let Some(r) = ord_info.recovered_order_r else {
        out.order_info = ord_info;
        return out;
    };
    out.recovered_order_r = Some(r);
    out.order_info = ord_info;

    // Build `active_fb_map` mapping odd-model `x -> (compact_col, y_canon)`.
    let mut active_fb_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        let mc = old_to_new[i];
        if mc != u32::MAX {
            active_fb_map.insert(x, (mc, yc));
        }
    }

    // Step 3: Anchor `D_1` via 2 Padé degree-<=5 descents onto `active_fb_map` and run ONE
    // Block Wiedemann (`b = 4`) solve to recover the FULL FB discrete-log vector `ell`!
    let col_d1 = n_active_cols as u32;
    let mut mod_rows: Vec<RelRow> = compact_int_rows
        .iter()
        .map(|ir| RelRow::from_int_row(ir, r))
        .collect();

    let mut anchors_found = 0usize;
    for _ in 0..4 {
        if anchors_found >= 2 {
            break;
        }
        if let Some((pairs, alpha, _beta, is_pade_plus)) = descend_single_target_over_fb(
            curve,
            &em,
            d1,
            None,
            r,
            &active_fb_map,
            &tab,
            &mut rng,
            &mut out.anchor_ops,
            &mut out.group_ops,
        ) {
            let mut entries: Vec<(u32, u128)> = pairs
                .iter()
                .map(|&(c, v)| (c, i64_to_mod_r(v, r)))
                .collect();
            let d1_coeff = if is_pade_plus {
                alpha % r
            } else {
                mod_r_neg(r, alpha)
            };
            entries.push((col_d1, d1_coeff));
            mod_rows.push(RelRow::from_mod_entries(entries, r));
            anchors_found += 1;
        }
    }
    if anchors_found == 0 {
        return out;
    }

    let Some((fb_logs, sol_b4)) = solve_full_fb_logs_block4(
        &mod_rows,
        n_active_cols + 1,
        col_d1 as usize,
        r,
        seed,
        &mut out.la_block4_ops,
    ) else {
        return out;
    };
    out.block4_seq_spmv_passes = sol_b4.seq_spmv_passes;

    // Step 4: Solve EVERY target `Q_k` via ONE Padé degree-<=5 descent + O(g) dot product over `fb_logs`!
    for (k_idx, q_k) in targets.iter().enumerate() {
        if q_k.is_identity() {
            out.recovered_dlogs[k_idx] = Some(0);
            out.verified_targets += 1;
            continue;
        }
        for _retry in 0..2 {
            let Some((pairs, alpha, beta, is_pade_plus)) = descend_single_target_over_fb(
                curve,
                &em,
                d1,
                Some(q_k),
                r,
                &active_fb_map,
                &tab,
                &mut rng,
                &mut out.target_descent_ops,
                &mut out.group_ops,
            ) else {
                continue;
            };
            // Evaluate `sum c_j * fb_logs[j] mod r` (O(g) dot product!).
            let mut sum_fb = 0u128;
            for &(col, coeff) in &pairs {
                let c_mod = i64_to_mod_r(coeff, r);
                out.target_descent_ops.fmul += 1;
                out.target_descent_ops.fadd += 1;
                sum_fb = mod_r_add(r, sum_fb, mod_r_mul(r, c_mod, fb_logs[col as usize]));
            }
            // If `is_pade_plus`: `sum_fb + alpha + beta * d_k == 0 mod r` => `beta * d_k = -(sum_fb + alpha)`.
            // Else (odd split):  `sum_fb == alpha + beta * d_k mod r`     => `beta * d_k = sum_fb - alpha`.
            let rhs = if is_pade_plus {
                mod_r_neg(r, mod_r_add(r, sum_fb, alpha % r))
            } else {
                mod_r_sub(r, sum_fb, alpha % r)
            };
            let Some(inv_beta) = mod_r_inv(r, beta % r) else {
                continue;
            };
            out.target_descent_ops.finv += 1;
            out.target_descent_ops.fmul += 1;
            let d_hat = mod_r_mul(r, rhs, inv_beta);
            if verify_candidate_scalar(
                curve,
                d1,
                q_k,
                r,
                d_hat,
                &mut out.verify_ops,
                &mut out.group_ops,
            ) {
                out.recovered_dlogs[k_idx] = Some(d_hat);
                out.verified_targets += 1;
                break;
            }
        }
    }

    out.cold_fpm = out.setup_ops.fpm()
        + out.rel_ops.fpm()
        + out.crt_order_ops.fpm()
        + out.anchor_ops.fpm()
        + out.la_block4_ops.fpm();
    out.total_fpm = out.cold_fpm + out.target_descent_ops.fpm() + out.verify_ops.fpm();
    if k_targets > 0 {
        out.per_target_descent_fpm_mean =
            (out.target_descent_ops.fpm() as f64) / (k_targets as f64);
        out.amortized_fpm_per_target = (out.total_fpm as f64) / (k_targets as f64);
    }
    out
}

/// Deterministic coordinate-only subgroup instance generator `(d1, d2, secret_d)` of prime order `r`.
pub fn generate_subgroup_instance(
    curve: &HyperCurve5,
    jac_order: u128,
    r: u128,
    seed: u64,
) -> (Div5, Div5, u128) {
    let cofactor = jac_order / r;
    let mut rng = SplitMix64::new(seed ^ (r as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut ops = OpCounter::default();
    let d1 = loop {
        let cand = curve.random_divisor_uncounted(&mut rng);
        let g = curve.scalar_mul(cofactor, &cand, &mut ops);
        if !g.is_identity() && curve.scalar_mul(r, &g, &mut ops).is_identity() {
            break g;
        }
    };
    let secret_d = 2 + (rng.next_u64() as u128 % (r - 3).max(1));
    let d2 = curve.scalar_mul(secret_d, &d1, &mut ops);
    (d1, d2, secret_d)
}

/// Deterministic multi-target generator `(d1, Vec<Q_k>, Vec<secret_d_k>)` of prime order `r`.
pub fn generate_multi_target_instances(
    curve: &HyperCurve5,
    jac_order: u128,
    r: u128,
    k_targets: usize,
    seed: u64,
) -> (Div5, Vec<Div5>, Vec<u128>) {
    let (d1, first_q, first_d) = generate_subgroup_instance(curve, jac_order, r, seed);
    let mut rng = SplitMix64::new(seed ^ 0xDEAD_BEEF_CAFE_0001);
    let mut ops = OpCounter::default();
    let mut targets = Vec::with_capacity(k_targets);
    let mut secrets = Vec::with_capacity(k_targets);
    if k_targets > 0 {
        targets.push(first_q);
        secrets.push(first_d);
    }
    for _ in 1..k_targets {
        let dk = 2 + (rng.next_u64() as u128 % (r - 3).max(1));
        let qk = curve.scalar_mul(dk, &d1, &mut ops);
        targets.push(qk);
        secrets.push(dk);
    }
    (d1, targets, secrets)
}
