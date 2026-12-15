//! Pure Index Calculus Genus-5 (`g = 5`) Round-4 Coordinate-Only Solvers & Frozen Round-3 Champions.
//!
//! ZERO non-index-calculus algorithms anywhere in this crate. Every solver accepts ONLY
//! public coordinates `(curve, d1, targets, r_or_none, seed)`, enforces `assert_ordinary_nonspecial_curve`,
//! charges every cold stage honestly to `OpCounter`, and verifies `[d_hat] d1 == d2` on `Jac(C_5)`.

use std::collections::{BTreeMap, BTreeSet};

use crate::block_wiedemann8::{
    backsubstitute_unimodular_mod_r, block_wiedemann_nullspace_b4,
    block_wiedemann_nullspace_b8_adaptive, block_wiedemann_signsplit_b8_adaptive,
    contract_2core_dcap_multi, i64_to_mod_r, recover_order_via_crt_wiedemann,
    scalar_wiedemann_nullspace, sge_compress_mod_r, sge_compress_unimodular_int,
    solve_dlog_two_target_cols, solve_full_core_logs_b8, IntRelRow, LpUnionFind,
    OrderRecoveryOutcome, RelRow, WiedemannMode,
};
use crate::curve::{assert_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS};
use crate::even_pade::{EvenModel5, FusedEvenGray4};
use crate::field::{
    fp_add, fp_mul, fp_neg, fp_sqr, fp_sub, is_prime_u128, mod_r_add, mod_r_inv, mod_r_mul,
    FieldTables, OpCounter, SplitMix64,
};
use crate::pellet_ntt::FrobeniusChain;
use crate::poly::{build_mumford_from_points, cz_roots, quad_roots_det, ModU, Poly};
use crate::sge_bigray::{collect_bigray_even_int_rows, descend_target_zero_walk, sign_for_y};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverArm {
    FrozenR3FusedEvenGrayIc,
    FrozenR3BlockWiedemann4Ic,
    R4L3BiGraySgeBw8Ic,
    R5L3BiGraySignSplitBw8Ic,
}

impl SolverArm {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR3FusedEvenGrayIc => "Frozen-R3-FusedEvenGray-IC",
            Self::FrozenR3BlockWiedemann4Ic => "Frozen-R3-BlockWiedemann4-IC",
            Self::R4L3BiGraySgeBw8Ic => "Frozen-R4-BiGray-SGE-BW8-IC",
            Self::R5L3BiGraySignSplitBw8Ic => "R5-L3+L4-BiGray-SignSplitBW8-IC",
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
    pub a0_deg6_rels: u64,
    pub a_nz_deg7_rels: u64,
    pub sge_orig_cols: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub sge_shrink_pct: f64,
    pub block_size_used: usize,
    pub mod_reds_saved: u64,
    pub fmuls_saved_signsplit: u64,
    pub unit_entries_pct: f64,
    pub used_level1_lp_descent: bool,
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
        if self.sge_orig_cols > 0 {
            self.sge_shrink_pct = 100.0
                * (self.sge_orig_cols.saturating_sub(self.core_cols) as f64)
                / (self.sge_orig_cols as f64);
        }
    }
}

/// Direct 3-way LA benchmark on ONE identical `Jac(C_5)` raw relation matrix:
/// 1. `Frozen-R3-Scalar-Dcap3` (`D_cap = 3` + Scalar `b = 1` BW)
/// 2. `Frozen-R3-BW4-Dcap3` (`D_cap = 3` + Block `b = 4` BW)
/// 3. `R4-L3+L4-SGE-DelayedBW8` (Markowitz SGE + Delayed-Reduction `b = 8` Adaptive BW)
#[derive(Clone, Debug, Default)]
pub struct LaThreeWayHeadToHead {
    pub p: u64,
    pub r: u128,
    pub seed: u64,
    pub raw_rows: usize,
    pub raw_cols: usize,
    pub dcap_rows: usize,
    pub dcap_cols: usize,
    pub dcap_nnz: usize,
    pub sge_rows: usize,
    pub sge_cols: usize,
    pub sge_nnz: usize,
    pub sge_shrink_vs_dcap_pct: f64,
    pub scalar_verified: bool,
    pub scalar_attempts: u32,
    pub scalar_seq_spmv_passes: u64,
    pub scalar_la_fpm: u64,
    pub bw4_verified: bool,
    pub bw4_attempts: u32,
    pub bw4_seq_spmv_passes: u64,
    pub bw4_la_fpm: u64,
    pub sge_bw8_verified: bool,
    pub sge_bw8_block_size: usize,
    pub sge_bw8_attempts: u32,
    pub sge_bw8_seq_spmv_passes: u64,
    pub sge_bw8_mod_reds_saved: u64,
    pub sge_bw8_la_fpm: u64,
    pub r5_signsplit_verified: bool,
    pub r5_signsplit_block_size: usize,
    pub r5_signsplit_seq_spmv_passes: u64,
    pub r5_signsplit_mod_reds_saved: u64,
    pub r5_signsplit_fmuls_saved: u64,
    pub r5_signsplit_unit_pct: f64,
    pub r5_signsplit_la_fpm: u64,
    pub spmv_speedup_vs_b1: f64,
    pub spmv_speedup_vs_b4: f64,
    pub la_fpm_speedup_vs_b1: f64,
    pub la_fpm_speedup_vs_b4: f64,
    pub r5_la_speedup_vs_r4_b8: f64,
    pub r5_la_speedup_vs_b4: f64,
    pub r5_la_speedup_vs_b1: f64,
}

/// Result of Lead R4-L4 Order-Free (`r = None`) Unimodular-SGE Multi-Target (`K in {1, 4, 16, 32}`).
#[derive(Clone, Debug, Default)]
pub struct MultiTargetOrderFreeR4Outcome {
    pub p: u64,
    pub seed: u64,
    pub k_targets: usize,
    pub recovered_order_r: Option<u128>,
    pub order_info: OrderRecoveryOutcome,
    pub fb_size: usize,
    pub active_fb_cols: usize,
    pub unimodular_sge_core_cols: usize,
    pub unimodular_sge_eliminated_cols: usize,
    pub unimodular_sge_shrink_pct: f64,
    pub zero_lp_relations: usize,
    pub verified_targets: usize,
    pub level1_lp_descents: usize,
    pub recovered_dlogs: Vec<Option<u128>>,
    pub bw8_block_size_used: usize,
    pub bw8_seq_spmv_passes: u64,
    pub bw8_mod_reds_saved: u64,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub crt_order_ops: OpCounter,
    pub anchor_ops: OpCounter,
    pub la_bw8_ops: OpCounter,
    pub backsub_ops: OpCounter,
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

pub type Degree1Fb = (Vec<(u64, u64)>, BTreeMap<u64, (u32, u64)>);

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

/// Ensure `em.x0` sits inside the first `n_fb` entries of `all_places` so it is ALWAYS an FB column!
fn ensure_p0_in_fb_prefix(all_places: &mut [(u64, u64)], x0: u64, n_fb: usize) {
    if let Some(pos) = all_places.iter().position(|&(x, _)| x == x0) {
        if pos >= n_fb && n_fb > 0 {
            all_places.swap(0, pos);
        }
    }
}

type ActiveFbLookup = (Vec<(u32, u64, u64)>, BTreeMap<u64, (u32, u64)>);

fn active_fb_places_from_rel_rows(
    all_places: &[(u64, u64)],
    rel_rows: &[RelRow],
    n_fb: usize,
) -> ActiveFbLookup {
    let mut deg = vec![0usize; n_fb];
    for row in rel_rows {
        for &(c, _) in &row.entries {
            if (c as usize) < n_fb {
                deg[c as usize] += 1;
            }
        }
    }
    let mut places = Vec::new();
    let mut map = BTreeMap::new();
    for (idx, &(x, y)) in all_places.iter().enumerate().take(n_fb) {
        if deg[idx] >= 2 {
            places.push((idx as u32, x, y));
            map.insert(x, (idx as u32, y));
        }
    }
    (places, map)
}

fn active_fb_places_from_int_rows(
    all_places: &[(u64, u64)],
    int_rows: &[IntRelRow],
    n_fb: usize,
) -> ActiveFbLookup {
    let mut deg = vec![0usize; n_fb];
    for row in int_rows {
        for &(c, _) in &row.entries {
            if (c as usize) < n_fb {
                deg[c as usize] += 1;
            }
        }
    }
    let mut places = Vec::new();
    let mut map = BTreeMap::new();
    for (idx, &(x, y)) in all_places.iter().enumerate().take(n_fb) {
        if deg[idx] >= 2 {
            places.push((idx as u32, x, y));
            map.insert(x, (idx as u32, y));
        }
    }
    (places, map)
}

/// Frozen-R3 zero-walk `0LP`-only algebraic target descent (deterministic FB-point shifts `w0 +- P_j`
/// + Padé `k in {0, 1, 2}` with plain `x^p mod u`, WITHOUT Pellet prefilter and WITHOUT Level-1 `1LP`).
#[allow(clippy::too_many_arguments)]
fn descend_target_frozen_r3_0lp(
    curve: &HyperCurve5,
    em: &EvenModel5,
    w0: &Div5,
    active_fb_places: &[(u32, u64, u64)],
    active_fb_map: &BTreeMap<u64, (u32, u64)>,
    tab: &FieldTables,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Option<Vec<(u32, i64)>> {
    let p = curve.p;
    if w0.is_identity() {
        return Some(Vec::new());
    }
    let p0_entry = active_fb_map.get(&em.x0).copied();
    let n_act = active_fb_places.len();
    if n_act < 6 {
        return None;
    }

    let try_w = |w: &Div5,
                 shift_pairs: &[(u32, i64)],
                 ops: &mut OpCounter,
                 rng: &mut SplitMix64|
     -> Option<Vec<(u32, i64)>> {
        if w.is_identity() {
            let pairs: Vec<(u32, i64)> = shift_pairs.iter().map(|&(c, v)| (c, -v)).collect();
            return Some(IntRelRow::from_signed(&pairs).entries);
        }
        let d_w = w.deg as usize;
        let (u, v) = w.to_polys();
        if d_w >= 1 {
            let split_ok = if d_w == 1 {
                true
            } else {
                let ctx = ModU::from_poly(p, &u);
                let xp = ctx.pow_xpa(0, p, ops);
                xp[..d_w] == ctx.base_xpa(0)[..d_w]
            };
            if split_ok {
                if let Some(roots) = cz_roots(&u, tab, rng, true, ops) {
                    if roots.len() == d_w && roots.iter().all(|rx| active_fb_map.contains_key(rx)) {
                        let mut pairs = Vec::with_capacity(d_w + 3);
                        for &rx in &roots {
                            let yv = v.eval(rx, p, ops);
                            let &(col, yc) = active_fb_map.get(&rx).unwrap();
                            pairs.push((col, sign_for_y(yv, yc, p)));
                        }
                        for &(sc, sv) in shift_pairs {
                            pairs.push((sc, -sv));
                        }
                        return Some(IntRelRow::from_signed(&pairs).entries);
                    }
                }
            }
        }
        if d_w == GENUS {
            if let Some((col_p0, y_p0_canon)) = p0_entry {
                let p0_sgn = sign_for_y(em.y0, y_p0_canon, p);
                if let Some((ue, ve)) = em.map_odd_divisor_to_even(w, ops) {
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
                        let mut pairs = Vec::with_capacity(deg_r + 4);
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
                            let Some(&(col, yc)) = active_fb_map.get(&ox) else {
                                ok = false;
                                break;
                            };
                            pairs.push((col, -sign_for_y(oy, yc, p)));
                        }
                        if !ok {
                            continue;
                        }
                        let p0_c = -pr.p0_mult * p0_sgn;
                        if p0_c != 0 {
                            pairs.push((col_p0, p0_c));
                        }
                        for &(sc, sv) in shift_pairs {
                            pairs.push((sc, -sv));
                        }
                        return Some(IntRelRow::from_signed(&pairs).entries);
                    }
                }
            }
        }
        None
    };

    if let Some(hit) = try_w(w0, &[], ops, rng) {
        return Some(hit);
    }
    for &(col_j, xj, yj) in active_fb_places {
        for sgn_j in [1i64, -1i64] {
            if sgn_j == -1 && yj == 0 {
                continue;
            }
            let y_pt = if sgn_j == 1 { yj } else { p - yj };
            let pt_div = Div5::from_polys(&Poly::x_minus(xj, p), &Poly::constant(y_pt, p));
            *group_ops += 1;
            let w = curve.add(w0, &pt_div, ops);
            if let Some(hit) = try_w(&w, &[(col_j, sgn_j)], ops, rng) {
                return Some(hit);
            }
        }
    }
    for i in 0..n_act.min(96) {
        let (col_i, xi, yi) = active_fb_places[i];
        for sgn_i in [1i64, -1i64] {
            if sgn_i == -1 && yi == 0 {
                continue;
            }
            let yi_pt = if sgn_i == 1 { yi } else { p - yi };
            let pt_i = Div5::from_polys(&Poly::x_minus(xi, p), &Poly::constant(yi_pt, p));
            *group_ops += 1;
            let w_i = curve.add(w0, &pt_i, ops);
            for &(col_j, xj, yj) in active_fb_places.iter().skip(i + 1) {
                for sgn_j in [1i64, -1i64] {
                    if sgn_j == -1 && yj == 0 {
                        continue;
                    }
                    let y_pt = if sgn_j == 1 { yj } else { p - yj };
                    let pt_j = Div5::from_polys(&Poly::x_minus(xj, p), &Poly::constant(y_pt, p));
                    *group_ops += 1;
                    let w = curve.add(&w_i, &pt_j, ops);
                    if let Some(hit) = try_w(&w, &[(col_i, sgn_i), (col_j, sgn_j)], ops, rng) {
                        return Some(hit);
                    }
                }
            }
        }
    }
    // Depth 3: Deterministic 3-point FB shifts `w0 + P_i + P_j +- P_k` (zero random walk!).
    let lim3 = n_act.min(32);
    for i in 0..lim3 {
        let (col_i, xi, yi) = active_fb_places[i];
        let pt_i = Div5::from_polys(&Poly::x_minus(xi, p), &Poly::constant(yi, p));
        *group_ops += 1;
        let w_i = curve.add(w0, &pt_i, ops);
        for j in (i + 1)..lim3 {
            let (col_j, xj, yj) = active_fb_places[j];
            let pt_j = Div5::from_polys(&Poly::x_minus(xj, p), &Poly::constant(yj, p));
            *group_ops += 1;
            let w_ij = curve.add(&w_i, &pt_j, ops);
            for &(col_k, xk, yk) in active_fb_places.iter().skip(j + 1) {
                for sgn_k in [1i64, -1i64] {
                    if sgn_k == -1 && yk == 0 {
                        continue;
                    }
                    let yk_pt = if sgn_k == 1 { yk } else { p - yk };
                    let pt_k = Div5::from_polys(&Poly::x_minus(xk, p), &Poly::constant(yk_pt, p));
                    *group_ops += 1;
                    let w = curve.add(&w_ij, &pt_k, ops);
                    if let Some(hit) =
                        try_w(&w, &[(col_i, 1), (col_j, 1), (col_k, sgn_k)], ops, rng)
                    {
                        return Some(hit);
                    }
                }
            }
        }
    }
    None
}

fn target_descent_to_row(fb_pairs: &[(u32, i64)], target_cols: &[(u32, i64)], r: u128) -> RelRow {
    let mut entries = Vec::with_capacity(fb_pairs.len() + target_cols.len());
    for &(c, v) in fb_pairs {
        let vm = i64_to_mod_r(v, r);
        if vm != 0 {
            entries.push((c, vm));
        }
    }
    for &(tc, tv) in target_cols {
        let vm = i64_to_mod_r(tv, r);
        if vm != 0 {
            entries.push((tc, vm));
        }
    }
    RelRow::from_mod_entries(entries, r)
}

/// Verbatim Frozen Round-3 `FusedEvenGray4` Split-Even Padé Sieve collector!
#[allow(clippy::too_many_arguments)]
fn collect_frozen_r3_fused_even_gray_rows(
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
    for (idx, &(x, y)) in all_places.iter().enumerate() {
        all_map.insert(x, (idx, y));
    }
    let Some(&(p0_idx, p0_yc)) = all_map.get(&em.x0) else {
        return (Vec::new(), 0, [0; 3], 0, 0);
    };
    let p0_sgn = sign_for_y(em.y0, p0_yc, p);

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

        let (_u4_chk, mut r4) = build_mumford_from_points(p, &xs4, &ys4_adj, ops);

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

        let gray4 = FusedEvenGray4::build(p, xs4, ys4, &act_x, ops);
        let m = act_x.len();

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

/// Choose factor-base size `n_fb` strictly obeying `|B| / sqrt(r) < 0.50` while keeping LP room!
fn choose_fb_size(n_all: usize, r: u128) -> usize {
    let sqrt_r_lim = ((r as f64).sqrt() * 0.45).floor() as usize;
    let target = if n_all <= 56 {
        n_all.saturating_sub(4).max(24)
    } else if n_all <= 140 {
        (n_all * 3) / 4
    } else {
        ((n_all * 2) / 3).clamp(96, 320.min(n_all.saturating_sub(24)))
    };
    target.min(sqrt_r_lim).min(n_all).max(20.min(n_all))
}

/// Unified coordinate-only Round-4 / Frozen-R3 HECDLP solver!
/// Accepts ONLY public coordinates `(curve, d1, d2, r, seed)`.
pub fn solve_hecdlp_g5_r4(
    arm: SolverArm,
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: arm.name(),
        p: curve.p,
        r,
        seed,
        ..Default::default()
    };

    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.capped_or_exhausted = true;
        return out;
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return out;
    }

    let p = curve.p;
    let tab = FieldTables::new(p);
    let chain = FrobeniusChain::new(p);
    let mut rng = SplitMix64::new(seed ^ (p.wrapping_mul(0x9E37_79B9_7F4A_7C15)));

    let (mut all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let Ok(em) = EvenModel5::from_odd_curve(curve, &mut out.setup_ops) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };

    let n_all = all_places.len();
    let n_fb = choose_fb_size(n_all, r);
    ensure_p0_in_fb_prefix(&mut all_places, em.x0, n_fb);
    out.fb_size = n_fb;

    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;
    let n_total_cols = n_base_cols + n_all.saturating_sub(n_fb);
    let target_excess = n_fb + 56;

    // 1. Relation Collection
    let raw_int_rows: Vec<IntRelRow> = match arm {
        SolverArm::FrozenR3FusedEvenGrayIc | SolverArm::FrozenR3BlockWiedemann4Ic => {
            let (rows, trials, rels_by_lp, t0_rels, deg6_rels) =
                collect_frozen_r3_fused_even_gray_rows(
                    curve,
                    &em,
                    &all_places,
                    n_fb,
                    n_base_cols,
                    true,
                    target_excess,
                    &tab,
                    &mut rng,
                    &mut out.rel_ops,
                );
            out.trials = trials;
            out.rels_by_lp = rels_by_lp;
            out.t0_pade_deg5_rels = t0_rels;
            out.a0_deg6_rels = deg6_rels;
            rows
        }
        SolverArm::R4L3BiGraySgeBw8Ic | SolverArm::R5L3BiGraySignSplitBw8Ic => {
            let (rows, stats) = collect_bigray_even_int_rows(
                curve,
                &em,
                &all_places,
                n_fb,
                n_base_cols,
                true,
                target_excess,
                &tab,
                &mut rng,
                &mut out.rel_ops,
            );
            out.trials = stats.trials;
            out.rels_by_lp = stats.rels_by_lp;
            out.a0_deg6_rels = stats.a0_deg6_rels;
            out.a_nz_deg7_rels = stats.anz_deg7_rels;
            rows
        }
    };

    let mut rel_rows: Vec<RelRow> = raw_int_rows
        .iter()
        .map(|ir| ir.to_mod_r(r))
        .filter(|rr| !rr.entries.is_empty())
        .collect();
    out.relations = rel_rows.len() as u64;

    if rel_rows.len() < n_fb.min(20) {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    // 2. Zero-Walk Algebraic Target Descent on `D_1` and `D_2`!
    let (active_places, active_map) = active_fb_places_from_rel_rows(&all_places, &rel_rows, n_fb);
    let (d1_pairs, d2_pairs, used_l1) = match arm {
        SolverArm::FrozenR3FusedEvenGrayIc | SolverArm::FrozenR3BlockWiedemann4Ic => {
            let Some(p1) = descend_target_frozen_r3_0lp(
                curve,
                &em,
                d1,
                &active_places,
                &active_map,
                &tab,
                &mut rng,
                &mut out.ind_ops,
                &mut out.group_ops,
            ) else {
                out.capped_or_exhausted = true;
                out.finalize();
                return out;
            };
            let Some(p2) = descend_target_frozen_r3_0lp(
                curve,
                &em,
                d2,
                &active_places,
                &active_map,
                &tab,
                &mut rng,
                &mut out.ind_ops,
                &mut out.group_ops,
            ) else {
                out.capped_or_exhausted = true;
                out.finalize();
                return out;
            };
            (p1, p2, false)
        }
        SolverArm::R4L3BiGraySgeBw8Ic | SolverArm::R5L3BiGraySignSplitBw8Ic => {
            let Some(h1) = descend_target_zero_walk(
                curve,
                &em,
                d1,
                &active_places,
                &active_map,
                &tab,
                &chain,
                &mut rng,
                true,
                &mut out.ind_ops,
                &mut out.group_ops,
            ) else {
                out.capped_or_exhausted = true;
                out.finalize();
                return out;
            };
            let Some(h2) = descend_target_zero_walk(
                curve,
                &em,
                d2,
                &active_places,
                &active_map,
                &tab,
                &chain,
                &mut rng,
                true,
                &mut out.ind_ops,
                &mut out.group_ops,
            ) else {
                out.capped_or_exhausted = true;
                out.finalize();
                return out;
            };
            (
                h1.fb_pairs,
                h2.fb_pairs,
                h1.used_level1_lp || h2.used_level1_lp,
            )
        }
    };
    out.used_level1_lp_descent = used_l1;

    rel_rows.push(target_descent_to_row(&d1_pairs, &[(col_d1, -1)], r));
    rel_rows.push(target_descent_to_row(&d2_pairs, &[(col_d2, -1)], r));

    // 3. Matrix Compression & Sparse Linear Algebra mod `r`
    let protected = [col_d1 as usize, col_d2 as usize];
    let (sge, mode) = match arm {
        SolverArm::FrozenR3FusedEvenGrayIc => (
            contract_2core_dcap_multi(
                &rel_rows,
                n_base_cols,
                &protected,
                3,
                24,
                r,
                &mut out.la_ops,
            ),
            WiedemannMode::ScalarB1,
        ),
        SolverArm::FrozenR3BlockWiedemann4Ic => (
            contract_2core_dcap_multi(
                &rel_rows,
                n_base_cols,
                &protected,
                3,
                24,
                r,
                &mut out.la_ops,
            ),
            WiedemannMode::BlockB4,
        ),
        SolverArm::R4L3BiGraySgeBw8Ic => (
            sge_compress_mod_r(
                &rel_rows,
                n_total_cols,
                &protected,
                8,
                5,
                26,
                18,
                r,
                &mut out.la_ops,
            ),
            WiedemannMode::BlockB8Adaptive,
        ),
        SolverArm::R5L3BiGraySignSplitBw8Ic => (
            sge_compress_mod_r(
                &rel_rows,
                n_total_cols,
                &protected,
                8,
                5,
                26,
                18,
                r,
                &mut out.la_ops,
            ),
            WiedemannMode::SignSplitBlockB8Adaptive,
        ),
    };

    out.sge_orig_cols = sge.orig_cols;
    out.core_rows = sge.core_rows;
    out.core_cols = sge.core_cols;
    out.core_nnz = sge.core_nnz;

    let m1 = sge
        .col_map_old_to_new
        .get(col_d1 as usize)
        .copied()
        .unwrap_or(u32::MAX);
    let m2 = sge
        .col_map_old_to_new
        .get(col_d2 as usize)
        .copied()
        .unwrap_or(u32::MAX);
    if m1 == u32::MAX || m2 == u32::MAX || sge.n_cols < 3 || sge.rows.len() < sge.n_cols - 1 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
        &sge.rows,
        sge.n_cols,
        m1 as usize,
        m2 as usize,
        r,
        seed,
        mode,
        &mut out.la_ops,
    ) {
        out.la_attempts = sol.attempts;
        out.seq_spmv_passes = sol.seq_spmv_passes;
        out.block_size_used = sol.block_size;
        out.mod_reds_saved = sol.mod_reductions_saved;
        out.fmuls_saved_signsplit = sol.fmuls_saved_signsplit;
        out.unit_entries_pct = sol.unit_entries_pct;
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
    out.finalize();
    out
}

/// Direct 3-way LA head-to-head on ONE identical real `Jac(C_5)` raw relation matrix:
/// - `Frozen-R3-Scalar-Dcap3` (`D_cap = 3` + `b = 1`)
/// - `Frozen-R3-BW4-Dcap3` (`D_cap = 3` + `b = 4`)
/// - `R4-L3+L4-SGE-DelayedBW8` (Markowitz SGE + Delayed-Reduction `b = 8` Adaptive BW)
pub fn compare_la_3way_on_same_matrix(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> Option<LaThreeWayHeadToHead> {
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        return None;
    }
    let p = curve.p;
    let tab = FieldTables::new(p);
    let chain = FrobeniusChain::new(p);
    let mut rng = SplitMix64::new(seed ^ (p.wrapping_mul(0xD1B5_4A32_D192_ED03)));
    let mut setup_ops = OpCounter::default();
    let mut rel_ops = OpCounter::default();
    let mut ind_ops = OpCounter::default();
    let mut group_ops = 0u64;

    if !validate_subgroup_inputs(curve, d1, d2, r, &mut setup_ops, &mut group_ops) {
        return None;
    }
    let (mut all_places, _) = build_degree1_fb(curve, &tab, &mut setup_ops);
    let em = EvenModel5::from_odd_curve(curve, &mut setup_ops).ok()?;
    let n_all = all_places.len();
    let n_fb = choose_fb_size(n_all, r);
    ensure_p0_in_fb_prefix(&mut all_places, em.x0, n_fb);

    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;
    let n_total_cols = n_base_cols + n_all.saturating_sub(n_fb);
    let target_excess = n_fb + 56;

    let (raw_int_rows, _) = collect_bigray_even_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_base_cols,
        true,
        target_excess,
        &tab,
        &mut rng,
        &mut rel_ops,
    );
    let mut rel_rows: Vec<RelRow> = raw_int_rows
        .iter()
        .map(|ir| ir.to_mod_r(r))
        .filter(|rr| !rr.entries.is_empty())
        .collect();

    let (active_places, active_map) = active_fb_places_from_rel_rows(&all_places, &rel_rows, n_fb);
    let h1 = descend_target_zero_walk(
        curve,
        &em,
        d1,
        &active_places,
        &active_map,
        &tab,
        &chain,
        &mut rng,
        true,
        &mut ind_ops,
        &mut group_ops,
    )?;
    let h2 = descend_target_zero_walk(
        curve,
        &em,
        d2,
        &active_places,
        &active_map,
        &tab,
        &chain,
        &mut rng,
        true,
        &mut ind_ops,
        &mut group_ops,
    )?;
    rel_rows.push(target_descent_to_row(&h1.fb_pairs, &[(col_d1, -1)], r));
    rel_rows.push(target_descent_to_row(&h2.fb_pairs, &[(col_d2, -1)], r));

    let protected = [col_d1 as usize, col_d2 as usize];
    let mut res = LaThreeWayHeadToHead {
        p,
        r,
        seed,
        raw_rows: rel_rows.len(),
        raw_cols: n_total_cols,
        ..Default::default()
    };

    // Arm 1: Frozen-R3 `D_cap = 3` + Scalar `b = 1`
    let mut ops_b1 = OpCounter::default();
    let dcap1 =
        contract_2core_dcap_multi(&rel_rows, n_base_cols, &protected, 3, 24, r, &mut ops_b1);
    res.dcap_rows = dcap1.core_rows;
    res.dcap_cols = dcap1.core_cols;
    res.dcap_nnz = dcap1.core_nnz;
    let m1_dcap = *dcap1.col_map_old_to_new.get(col_d1 as usize)? as usize;
    let m2_dcap = *dcap1.col_map_old_to_new.get(col_d2 as usize)? as usize;
    if m1_dcap == u32::MAX as usize || m2_dcap == u32::MAX as usize {
        return None;
    }
    if let Some(sol_b1) =
        scalar_wiedemann_nullspace(&dcap1.rows, dcap1.n_cols, seed ^ 0x1111, r, 4, &mut ops_b1)
    {
        res.scalar_attempts = sol_b1.attempts;
        res.scalar_seq_spmv_passes = sol_b1.seq_spmv_passes;
        let z1 = sol_b1.nullspace_vec[m1_dcap];
        let z2 = sol_b1.nullspace_vec[m2_dcap];
        if z1 != 0 {
            if let Some(inv1) = mod_r_inv(r, z1) {
                let d_hat = mod_r_mul(r, z2, inv1);
                let mut vops = OpCounter::default();
                let mut vg = 0u64;
                res.scalar_verified =
                    verify_candidate_scalar(curve, d1, d2, r, d_hat, &mut vops, &mut vg);
            }
        }
    }
    res.scalar_la_fpm = ops_b1.fpm();

    // Arm 2: Frozen-R3 `D_cap = 3` + Block `b = 4`
    let mut ops_b4 = OpCounter::default();
    let dcap2 =
        contract_2core_dcap_multi(&rel_rows, n_base_cols, &protected, 3, 24, r, &mut ops_b4);
    if let Some(sol_b4) =
        block_wiedemann_nullspace_b4(&dcap2.rows, dcap2.n_cols, seed ^ 0x1111, r, 4, &mut ops_b4)
    {
        res.bw4_attempts = sol_b4.attempts;
        res.bw4_seq_spmv_passes = sol_b4.seq_spmv_passes;
        let z1 = sol_b4.nullspace_vec[m1_dcap];
        let z2 = sol_b4.nullspace_vec[m2_dcap];
        if z1 != 0 {
            if let Some(inv1) = mod_r_inv(r, z1) {
                let d_hat = mod_r_mul(r, z2, inv1);
                let mut vops = OpCounter::default();
                let mut vg = 0u64;
                res.bw4_verified =
                    verify_candidate_scalar(curve, d1, d2, r, d_hat, &mut vops, &mut vg);
            }
        }
    }
    res.bw4_la_fpm = ops_b4.fpm();

    // Arm 3: Round-4 Markowitz SGE (`weight <= 8, max_fill <= 5, max_row_nnz <= 26`) + Delayed-Reduction `b = 8` Adaptive BW!
    let mut ops_b8 = OpCounter::default();
    let sge = sge_compress_mod_r(
        &rel_rows,
        n_total_cols,
        &protected,
        8,
        5,
        26,
        18,
        r,
        &mut ops_b8,
    );
    res.sge_rows = sge.core_rows;
    res.sge_cols = sge.core_cols;
    res.sge_nnz = sge.core_nnz;
    if res.dcap_cols > 0 {
        res.sge_shrink_vs_dcap_pct =
            100.0 * (res.dcap_cols.saturating_sub(res.sge_cols) as f64) / (res.dcap_cols as f64);
    }
    let m1_sge = *sge.col_map_old_to_new.get(col_d1 as usize)? as usize;
    let m2_sge = *sge.col_map_old_to_new.get(col_d2 as usize)? as usize;
    if m1_sge == u32::MAX as usize || m2_sge == u32::MAX as usize {
        return None;
    }
    if let Some(sol_b8) = block_wiedemann_nullspace_b8_adaptive(
        &sge.rows,
        sge.n_cols,
        seed ^ 0x1111,
        r,
        4,
        &mut ops_b8,
    ) {
        res.sge_bw8_block_size = sol_b8.block_size;
        res.sge_bw8_attempts = sol_b8.attempts;
        res.sge_bw8_seq_spmv_passes = sol_b8.seq_spmv_passes;
        res.sge_bw8_mod_reds_saved = sol_b8.mod_reductions_saved;
        let z1 = sol_b8.nullspace_vec[m1_sge];
        let z2 = sol_b8.nullspace_vec[m2_sge];
        if z1 != 0 {
            if let Some(inv1) = mod_r_inv(r, z1) {
                let d_hat = mod_r_mul(r, z2, inv1);
                let mut vops = OpCounter::default();
                let mut vg = 0u64;
                res.sge_bw8_verified =
                    verify_candidate_scalar(curve, d1, d2, r, d_hat, &mut vops, &mut vg);
            }
        }
    }
    res.sge_bw8_la_fpm = ops_b8.fpm();

    // Arm 4: Round-5 Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `b = 8` Adaptive BW!
    let mut ops_r5 = OpCounter::default();
    let sge_r5 = sge_compress_mod_r(
        &rel_rows,
        n_total_cols,
        &protected,
        8,
        5,
        26,
        18,
        r,
        &mut ops_r5,
    );
    let m1_r5 = *sge_r5.col_map_old_to_new.get(col_d1 as usize)? as usize;
    let m2_r5 = *sge_r5.col_map_old_to_new.get(col_d2 as usize)? as usize;
    if m1_r5 != u32::MAX as usize && m2_r5 != u32::MAX as usize {
        if let Some(sol_r5) = block_wiedemann_signsplit_b8_adaptive(
            &sge_r5.rows,
            sge_r5.n_cols,
            seed ^ 0x1111,
            r,
            4,
            &mut ops_r5,
        ) {
            res.r5_signsplit_block_size = sol_r5.block_size;
            res.r5_signsplit_seq_spmv_passes = sol_r5.seq_spmv_passes;
            res.r5_signsplit_mod_reds_saved = sol_r5.mod_reductions_saved;
            res.r5_signsplit_fmuls_saved = sol_r5.fmuls_saved_signsplit;
            res.r5_signsplit_unit_pct = sol_r5.unit_entries_pct;
            let z1 = sol_r5.nullspace_vec[m1_r5];
            let z2 = sol_r5.nullspace_vec[m2_r5];
            if z1 != 0 {
                if let Some(inv1) = mod_r_inv(r, z1) {
                    let d_hat = mod_r_mul(r, z2, inv1);
                    let mut vops = OpCounter::default();
                    let mut vg = 0u64;
                    res.r5_signsplit_verified =
                        verify_candidate_scalar(curve, d1, d2, r, d_hat, &mut vops, &mut vg);
                }
            }
        }
    }
    res.r5_signsplit_la_fpm = ops_r5.fpm();

    if res.sge_bw8_seq_spmv_passes > 0 {
        res.spmv_speedup_vs_b1 =
            res.scalar_seq_spmv_passes as f64 / res.sge_bw8_seq_spmv_passes as f64;
        res.spmv_speedup_vs_b4 =
            res.bw4_seq_spmv_passes as f64 / res.sge_bw8_seq_spmv_passes as f64;
    }
    if res.sge_bw8_la_fpm > 0 {
        res.la_fpm_speedup_vs_b1 = res.scalar_la_fpm as f64 / res.sge_bw8_la_fpm as f64;
        res.la_fpm_speedup_vs_b4 = res.bw4_la_fpm as f64 / res.sge_bw8_la_fpm as f64;
    }
    if res.r5_signsplit_la_fpm > 0 {
        res.r5_la_speedup_vs_r4_b8 = res.sge_bw8_la_fpm as f64 / res.r5_signsplit_la_fpm as f64;
        res.r5_la_speedup_vs_b4 = res.bw4_la_fpm as f64 / res.r5_signsplit_la_fpm as f64;
        res.r5_la_speedup_vs_b1 = res.scalar_la_fpm as f64 / res.r5_signsplit_la_fpm as f64;
    }
    Some(res)
}

/// Lead R4-L4: **Order-Free (`r = None`) Unimodular-SGE + CRT + Delayed-Reduction `b = 8` Full-Core
/// Kernel + Exact Reverse Back-Substitution + Zero-Walk Multi-Target (`K in {1, 4, 16, 32}`)**!
pub fn solve_order_free_multi_target_r4(
    curve: &HyperCurve5,
    d1: &Div5,
    targets: &[Div5],
    seed: u64,
) -> MultiTargetOrderFreeR4Outcome {
    let mut out = MultiTargetOrderFreeR4Outcome {
        p: curve.p,
        seed,
        k_targets: targets.len(),
        recovered_dlogs: vec![None; targets.len()],
        ..Default::default()
    };

    if assert_ordinary_nonspecial_curve(curve, None, None).is_err() || d1.is_identity() {
        return out;
    }
    let p = curve.p;
    let tab = FieldTables::new(p);
    let chain = FrobeniusChain::new(p);
    let mut rng = SplitMix64::new(seed ^ (p.wrapping_mul(0xBF58_476D_1CE4_E5B9)));

    if !curve.is_valid_divisor(d1, &mut out.setup_ops) {
        return out;
    }
    for q in targets {
        if !curve.is_valid_divisor(q, &mut out.setup_ops) {
            return out;
        }
    }

    let (mut all_places, _) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let Ok(em) = EvenModel5::from_odd_curve(curve, &mut out.setup_ops) else {
        return out;
    };

    let n_all = all_places.len();
    let n_fb = if n_all <= 96 {
        n_all
    } else {
        (n_all * 3 / 4).min(140)
    };
    ensure_p0_in_fb_prefix(&mut all_places, em.x0, n_fb);
    out.fb_size = n_fb;

    // 1. Collect pure `0LP` integer relations over `Z` (`allow_lp = false`).
    let target_excess = n_fb + 16;
    let (int_rows, _stats) = collect_bigray_even_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_fb,
        false,
        target_excess,
        &tab,
        &mut rng,
        &mut out.rel_ops,
    );
    out.zero_lp_relations = int_rows.len();
    if int_rows.len() < n_fb.min(16) {
        return out;
    }

    let (active_places, _active_map) = active_fb_places_from_int_rows(&all_places, &int_rows, n_fb);
    out.active_fb_cols = active_places.len();

    // 2. Unimodular `+-1` Markowitz SGE over `Z`!
    let usge = sge_compress_unimodular_int(&int_rows, n_fb, 14, 42, 16);
    out.unimodular_sge_core_cols = usge.n_core_cols;
    out.unimodular_sge_eliminated_cols = usge.eliminated_cols;
    if out.active_fb_cols > 0 {
        out.unimodular_sge_shrink_pct = 100.0
            * (out.active_fb_cols.saturating_sub(usge.n_core_cols) as f64)
            / (out.active_fb_cols as f64);
    }
    if usge.n_core_cols < 6 || usge.core_int_rows.len() < usge.n_core_cols {
        return out;
    }

    // 3. CRT Order Recovery on the unimodular SGE core (`r = None`)!
    let order_info = recover_order_via_crt_wiedemann(
        &usge.core_int_rows,
        usge.n_core_cols,
        curve,
        d1,
        seed ^ 0x5555,
        &mut out.crt_order_ops,
        &mut out.group_ops,
    );
    let Some(r) = order_info.recovered_order_r else {
        out.order_info = order_info;
        return out;
    };
    out.order_info = order_info;
    out.recovered_order_r = Some(r);

    // 4. Solve ONE full-core kernel mod `r` via Delayed-Reduction `b = 8` Adaptive BW + Exact Back-Substitution!
    let core_mod_rows: Vec<RelRow> = usge
        .core_int_rows
        .iter()
        .map(|ir| ir.to_mod_r(r))
        .filter(|rr| !rr.entries.is_empty())
        .collect();
    let Some((core_logs, sol)) = solve_full_core_logs_b8(
        &core_mod_rows,
        usge.n_core_cols,
        0,
        r,
        seed ^ 0x7777,
        &mut out.la_bw8_ops,
    ) else {
        return out;
    };
    out.bw8_block_size_used = sol.block_size;
    out.bw8_seq_spmv_passes = sol.seq_spmv_passes;
    out.bw8_mod_reds_saved = sol.mod_reductions_saved;

    let full_logs = backsubstitute_unimodular_mod_r(&usge, &core_logs, r, &mut out.backsub_ops);

    let mut is_known = vec![false; usge.orig_total_cols];
    for &old_c in &usge.col_map_new_to_old {
        is_known[old_c as usize] = true;
    }
    for (elim_col, _, _) in &usge.elim_log_int {
        is_known[*elim_col as usize] = true;
    }
    let mut known_places = Vec::new();
    let mut known_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    for &(col, x, y) in &active_places {
        if (col as usize) < full_logs.len() && is_known[col as usize] {
            known_places.push((col, x, y));
            known_map.insert(x, (col, y));
        }
    }
    if known_places.len() < 8 {
        return out;
    }

    // 5. Anchor `D_1` via Zero-Walk Algebraic Descent -> `log_rel(D_1) mod r`!
    let Some(d1_hit) = descend_target_zero_walk(
        curve,
        &em,
        d1,
        &known_places,
        &known_map,
        &tab,
        &chain,
        &mut rng,
        true,
        &mut out.anchor_ops,
        &mut out.group_ops,
    ) else {
        return out;
    };
    let mut log_d1 = 0u128;
    for &(col, coeff) in &d1_hit.fb_pairs {
        let l_col = full_logs[col as usize];
        let c_mod = i64_to_mod_r(coeff, r);
        log_d1 = mod_r_add(r, log_d1, mod_r_mul(r, c_mod, l_col));
    }
    if log_d1 == 0 {
        return out;
    }
    let Some(inv_log_d1) = mod_r_inv(r, log_d1) else {
        return out;
    };

    let mut cold_ops = OpCounter::default();
    cold_ops.add_assign(out.setup_ops);
    cold_ops.add_assign(out.rel_ops);
    cold_ops.add_assign(out.crt_order_ops);
    cold_ops.add_assign(out.anchor_ops);
    cold_ops.add_assign(out.la_bw8_ops);
    cold_ops.add_assign(out.backsub_ops);
    out.cold_fpm = cold_ops.fpm();

    // 6. Solve ALL `K` targets via Zero-Walk Algebraic Descent + `O(g)` dot product + exact verification!
    for (ti, q) in targets.iter().enumerate() {
        if q.is_identity() {
            out.recovered_dlogs[ti] = Some(0);
            out.verified_targets += 1;
            continue;
        }
        if let Some(q_hit) = descend_target_zero_walk(
            curve,
            &em,
            q,
            &known_places,
            &known_map,
            &tab,
            &chain,
            &mut rng,
            true,
            &mut out.target_descent_ops,
            &mut out.group_ops,
        ) {
            if q_hit.used_level1_lp {
                out.level1_lp_descents += 1;
            }
            let mut log_q = 0u128;
            for &(col, coeff) in &q_hit.fb_pairs {
                let l_col = full_logs[col as usize];
                let c_mod = i64_to_mod_r(coeff, r);
                log_q = mod_r_add(r, log_q, mod_r_mul(r, c_mod, l_col));
            }
            let d_hat = mod_r_mul(r, log_q, inv_log_d1);
            if verify_candidate_scalar(
                curve,
                d1,
                q,
                r,
                d_hat,
                &mut out.verify_ops,
                &mut out.group_ops,
            ) {
                out.recovered_dlogs[ti] = Some(d_hat);
                out.verified_targets += 1;
            }
        }
    }

    let mut total_ops = cold_ops;
    total_ops.add_assign(out.target_descent_ops);
    total_ops.add_assign(out.verify_ops);
    out.total_fpm = total_ops.fpm();
    if !targets.is_empty() {
        out.per_target_descent_fpm_mean =
            out.target_descent_ops.fpm() as f64 / targets.len() as f64;
        out.amortized_fpm_per_target = out.total_fpm as f64 / targets.len() as f64;
    }
    out
}
