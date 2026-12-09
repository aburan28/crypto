//! Pure Index Calculus Genus-5 (`g = 5`) coordinate-only solvers & frozen Round-1 IC baselines!
//!
//! ZERO non-index-calculus algorithms anywhere in this crate. Every solver accepts ONLY
//! public coordinates `(curve, d1, d2, r_or_none, seed)`, enforces `assert_ordinary_nonspecial_curve`,
//! charges every cold stage honestly to `OpCounter`, and verifies `[d_hat] d1 == d2` on `Jac(C_5)`.

use std::collections::{HashMap, HashSet};

use crate::curve::{assert_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS};
use crate::even_pade::{EvenModel5, GrayCodeStepTable};
use crate::field::{
    fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, is_prime_u128, mod_r_add, mod_r_neg,
    FieldTables, OpCounter, SplitMix64,
};
use crate::linalg::{
    contract_2core_dcap, solve_dlog_from_two_target_cols, solve_order_free_crt_wiedemann,
    IntRelRow, LpUnionFind, OrderFreeOutcome, RelRow,
};
use crate::poly::{
    build_mumford_from_points, compose_self_mod_deg4, cz_roots, disc_character,
    is_irreducible_quadratic, quad_roots_det, split_two_irred_quadratics_det, ModU, Poly,
};
use crate::remtree::{batch_classify_remtree, FactorBaseProduct, RemTreeHit};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverArm {
    FrozenR1CantorIc,
    FrozenR1Quad2LpIc,
    FrozenR1OddPencilSieveIc,
    R2L1EvenPadeSplit,
    R2L1EvenPadeSieve,
    R2L2RemTreeIc,
    R2L3GrayCodeSieve,
    R2L4OrderFreeCrt,
}

impl SolverArm {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR1CantorIc => "Frozen-R1-Cantor-IC",
            Self::FrozenR1Quad2LpIc => "Frozen-R1-Quad2LP-IC",
            Self::FrozenR1OddPencilSieveIc => "Frozen-R1-OddPencilSieve-IC",
            Self::R2L1EvenPadeSplit => "R2-L1-EvenPade-Split",
            Self::R2L1EvenPadeSieve => "R2-L1-EvenPade-Sieve",
            Self::R2L2RemTreeIc => "R2-L2-RemTree-IC",
            Self::R2L3GrayCodeSieve => "R2-L3-GrayCode-Sieve",
            Self::R2L4OrderFreeCrt => "R2-L4-OrderFree-CRT",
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
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub la_attempts: u32,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub ind_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub order_free_info: Option<OrderFreeOutcome>,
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

/// Helper: contract 2-core with `D_cap` while returning the exact mapped column indices of BOTH
/// `col_d1` and `col_d2` (both protected inside `< n_base_cols`).
#[allow(clippy::too_many_arguments)]
pub fn contract_two_targets(
    raw_rows: &[RelRow],
    n_base_cols: usize,
    col_d1: u32,
    col_d2: u32,
    d_cap: usize,
    max_row_nnz: usize,
    r: u128,
    ops: &mut OpCounter,
) -> (Vec<RelRow>, usize, usize, Option<usize>, Option<usize>) {
    // Run contraction protecting col_d2; to guarantee we know mapped IDs of BOTH col_d1 & col_d2,
    // place a 1-row sentinel? Even simpler: inspect `contract_2core_dcap`? No, let's just tag
    // col_d1 & col_d2 by passing `col_d2` as target and remapping cleanly using a 2-step map:
    // Actually, we can put a dummy zero-effect check: we know every row in `raw_rows` with col_d1 or
    // col_d2 has BOTH col_d1 and col_d2 in `< n_base_cols` and degree >= 2!
    // Even cleaner: write a 20-line column-tracking wrapper right here on top of `contract_2core_dcap`!
    // Wait: why not just run `contract_2core_dcap` after swapping `col_d1 -> 0` and `col_d2 -> 1`,
    // and ensure a dummy first row? No, we must NEVER add a false row!
    // Look at `contract_2core_dcap`: it assigns new column IDs sequentially in row-major order of
    // first appearance. If we want exact mapped IDs of `col_d1` and `col_d2`, let's just move all
    // target rows to the VERY FRONT of `ordered_rows`! Then in the very first row containing both
    // `col_d1` and `col_d2`, `col_d1` and `col_d2` are deterministic — wait: better yet, just call
    // `contract_2core_dcap_tracked` with explicit `col_d1` and `col_d2`!
    let mut rows_reordered = Vec::with_capacity(raw_rows.len());
    // Put non-target rows first, target rows last — wait: we want to know mapped(col_d1) and mapped(col_d2).
    // Swap original column IDs so `col_d1 <-> 0` and `col_d2 <-> 1`, AND put a target row containing
    // both `0` and `1` FIRST in `rows_reordered`! Since each row's entries are sorted ascending by
    // column index, if the first surviving row contains BOTH `0` and `1`, then `0` is ALWAYS mapped
    // to `0` and `1` is ALWAYS mapped to `1`!!
    let swap_col = |c: u32| -> u32 {
        if c == col_d1 {
            0
        } else if c == 0 {
            col_d1
        } else {
            c
        }
    };
    let c2_after_s1 = swap_col(col_d2);
    let map_col = |c: u32| -> u32 {
        let x = swap_col(c);
        if x == c2_after_s1 {
            1
        } else if x == 1 {
            c2_after_s1
        } else {
            x
        }
    };

    let mut first_target: Option<RelRow> = None;
    let mut others = Vec::with_capacity(raw_rows.len());
    for row in raw_rows {
        let mut entries: Vec<(u32, u128)> =
            row.entries.iter().map(|&(c, v)| (map_col(c), v)).collect();
        entries.sort_unstable_by_key(|&(c, _)| c);
        let has0 = entries.iter().any(|&(c, _)| c == 0);
        let has1 = entries.iter().any(|&(c, _)| c == 1);
        if first_target.is_none() && has0 && has1 {
            first_target = Some(RelRow { entries });
        } else {
            others.push(RelRow { entries });
        }
    }
    if let Some(ft) = first_target {
        rows_reordered.push(ft);
        rows_reordered.extend(others);
    } else {
        return (Vec::new(), 0, 0, None, None);
    }
    let res = contract_2core_dcap(&rows_reordered, n_base_cols, 1, d_cap, max_row_nnz, r, ops);
    if res.rows.is_empty() || res.target_col_mapped == usize::MAX {
        return (res.rows, res.core_cols, res.core_nnz, None, None);
    }
    // Because row 0 had both 0 and 1 (sorted ascending!) and row 0 is a target row (`has1`),
    // `contract_2core_dcap` NEVER drops row 0 and assigns `0 -> 0` and `1 -> 1`!
    debug_assert_eq!(res.target_col_mapped, 1);
    (res.rows, res.core_cols, res.core_nnz, Some(0), Some(1))
}

type Degree1Fb = (Vec<(u64, u64)>, HashMap<u64, (u32, u64)>);

/// Build the full canonical degree-1 factor base `FB` of `curve` (charging `setup_ops`).
fn build_degree1_fb(curve: &HyperCurve5, tab: &FieldTables, ops: &mut OpCounter) -> Degree1Fb {
    let p = curve.p;
    let mut fb = Vec::with_capacity((p as usize / 2) + 16);
    let mut map = HashMap::with_capacity((p as usize / 2) + 16);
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
fn sign_for_y(y_val: u64, y_canon: u64, p: u64) -> i64 {
    if y_canon == 0 || y_val == y_canon {
        1
    } else {
        debug_assert_eq!((y_val + y_canon) % p, 0);
        -1
    }
}

/// Canonicalize an irreducible quadratic Mumford prime divisor `[q(x), v(x) mod q(x)]`
/// with exact `+-1` sign (0 for 2-torsion `v == 0 mod q`).
pub fn canonicalize_quad_lp(
    q: &Poly,
    v: &Poly,
    p: u64,
    ops: &mut OpCounter,
) -> ((u64, u64, u64, u64), i64) {
    let v_rem = v.rem(q, p, ops);
    let v0 = v_rem.coeff(0);
    let v1 = v_rem.coeff(1);
    if v0 == 0 && v1 == 0 {
        return ((q.c[0], q.c[1], 0, 0), 0);
    }
    let nv0 = if v0 == 0 { 0 } else { p - v0 };
    let nv1 = if v1 == 0 { 0 } else { p - v1 };
    if (v1, v0) <= (nv1, nv0) {
        ((q.c[0], q.c[1], v0, v1), 1)
    } else {
        ((q.c[0], q.c[1], nv0, nv1), -1)
    }
}

/// Unified coordinate-only entry point: `solve(arm, curve, d1, d2, r_opt, seed)`.
pub fn solve(
    arm: SolverArm,
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r_opt: Option<u128>,
    seed: u64,
) -> SolveOutcome {
    match arm {
        SolverArm::R2L4OrderFreeCrt => solve_r2_l4_order_free_crt(curve, d1, d2, seed),
        _ => {
            let Some(r) = r_opt else {
                let mut out = SolveOutcome {
                    arm: arm.name(),
                    p: curve.p,
                    seed,
                    ..SolveOutcome::default()
                };
                out.finalize();
                return out;
            };
            match arm {
                SolverArm::FrozenR1CantorIc => solve_walk_ic(curve, d1, d2, r, seed, arm, 0),
                SolverArm::FrozenR1Quad2LpIc => solve_walk_ic(curve, d1, d2, r, seed, arm, 0),
                SolverArm::R2L1EvenPadeSplit => solve_walk_ic(curve, d1, d2, r, seed, arm, 0),
                SolverArm::FrozenR1OddPencilSieveIc => {
                    solve_frozen_r1_odd_pencil_sieve(curve, d1, d2, r, seed)
                }
                SolverArm::R2L1EvenPadeSieve => {
                    solve_r2_l1_even_pade_sieve(curve, d1, d2, r, 2, seed)
                }
                SolverArm::R2L2RemTreeIc => solve_r2_l2_remtree_ic(curve, d1, d2, r, 64, 2, seed),
                SolverArm::R2L3GrayCodeSieve => {
                    solve_r2_l3_gray_code_sieve(curve, d1, d2, r, 2, seed)
                }
                SolverArm::R2L4OrderFreeCrt => unreachable!(),
            }
        }
    }
}

/// Walk-based Pure-IC arms (`Frozen-R1-Cantor-IC`, `Frozen-R1-Quad2LP-IC`, `R2-L1-EvenPade-Split`).
fn solve_walk_ic(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
    arm: SolverArm,
    d_cap: usize,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: arm.name(),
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
    let (fb, fb_map) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_fb = fb.len();
    out.fb_size = n_fb;

    let even_model = if arm == SolverArm::R2L1EvenPadeSplit {
        EvenModel5::from_odd_curve(curve, &mut out.setup_ops).ok()
    } else {
        None
    };

    // Column layout: 0..n_fb = FB points, n_fb = col_d1, n_fb + 1 = col_d2,
    // (for R2-L1-EvenPade-Split, P_0 is already in `fb_map` at `even_model.x0` so zero extra col needed,
    //  or track its exact FB index!).
    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0x1234_5678_9ABC_DEF0);
    const WALK_STEPS: usize = 16;
    let mut step_table = Vec::with_capacity(WALK_STEPS);
    for _ in 0..WALK_STEPS {
        let a = 1 + (rng.next_u64() as u128 % (r - 1));
        let b = 1 + (rng.next_u64() as u128 % (r - 1));
        let p1 = scalar_mul_counted(curve, d1, a, &mut out.setup_ops, &mut out.group_ops);
        let p2 = scalar_mul_counted(curve, d2, b, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(&p1, &p2, &mut out.setup_ops);
        step_table.push((s, a, b));
    }

    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;

    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut quad_lp_map: HashMap<(u64, u64, u64, u64), u32> = HashMap::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex(0);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 16;
    let max_steps: u64 = 250_000;
    let x_poly = Poly::from_slice(&[0, 1], p);

    for step in 1..=max_steps {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        if step % 1024 == 0 || w.is_identity() {
            let a = 1 + (rng.next_u64() as u128 % (r - 1));
            let b = 1 + (rng.next_u64() as u128 % (r - 1));
            let p1 = scalar_mul_counted(curve, d1, a, &mut out.rel_ops, &mut out.group_ops);
            let p2 = scalar_mul_counted(curve, d2, b, &mut out.rel_ops, &mut out.group_ops);
            out.group_ops += 1;
            w = curve.add(&p1, &p2, &mut out.rel_ops);
            alpha = a;
            beta = b;
        } else {
            let idx = rng.gen_range_usize(WALK_STEPS);
            let (ref s_div, sa, sb) = step_table[idx];
            out.group_ops += 1;
            w = curve.add(&w, s_div, &mut out.rel_ops);
            alpha = mod_r_add(r, alpha, sa);
            beta = mod_r_add(r, beta, sb);
        }
        if w.deg as usize != GENUS {
            continue;
        }
        out.trials += 1;
        let (u, v) = w.to_polys();

        match arm {
            SolverArm::FrozenR1CantorIc => {
                if disc_character(&u, &tab, &mut out.rel_ops) != 1 {
                    continue;
                }
                let ctx = ModU::from_poly(p, &u);
                let xp = ctx.pow_xpa(0, p, &mut out.rel_ops);
                if xp[..GENUS] != ctx.base_xpa(0)[..GENUS] {
                    continue;
                }
                let Some(roots) = cz_roots(&u, &tab, &mut rng, true, &mut out.rel_ops) else {
                    continue;
                };
                if roots.len() != GENUS {
                    continue;
                }
                let mut row_entries: Vec<(u32, u128)> = Vec::with_capacity(GENUS + 2);
                for &rx in &roots {
                    let yv = v.eval(rx, p, &mut out.rel_ops);
                    let &(col, yc) = fb_map.get(&rx).unwrap();
                    let sgn = sign_for_y(yv, yc, p);
                    row_entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                }
                row_entries.push((col_d1, mod_r_neg(r, alpha)));
                row_entries.push((col_d2, mod_r_neg(r, beta)));
                rel_rows.push(normalize_u128_entries(row_entries, r));
                out.relations += 1;
                out.rels_by_lp[0] += 1;
                count_0lp += 1;
            }
            SolverArm::FrozenR1Quad2LpIc => {
                let ctx = ModU::from_poly(p, &u);
                let h1 = ctx.to_poly(&ctx.pow_xpa(0, p, &mut out.rel_ops));
                let g1 = u.gcd_monic(&h1.sub(&x_poly, p, &mut out.rel_ops), p, &mut out.rel_ops);
                let dg = g1.deg();
                if dg == 5 {
                    let Some(roots) = cz_roots(&g1, &tab, &mut rng, true, &mut out.rel_ops) else {
                        continue;
                    };
                    let mut row_entries: Vec<(u32, u128)> = Vec::with_capacity(7);
                    for &rx in &roots {
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        row_entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    row_entries.push((col_d1, mod_r_neg(r, alpha)));
                    row_entries.push((col_d2, mod_r_neg(r, beta)));
                    rel_rows.push(normalize_u128_entries(row_entries, r));
                    out.relations += 1;
                    out.rels_by_lp[0] += 1;
                    count_0lp += 1;
                } else if dg == 3 {
                    let q_rem = u.div_exact_monic(&g1, p, &mut out.rel_ops);
                    if !is_irreducible_quadratic(&q_rem, &tab, &mut out.rel_ops) {
                        continue;
                    }
                    let Some(roots) = cz_roots(&g1, &tab, &mut rng, true, &mut out.rel_ops) else {
                        continue;
                    };
                    let (key, q_sgn) = canonicalize_quad_lp(&q_rem, &v, p, &mut out.rel_ops);
                    let next_lp = (quad_lp_map.len() + 1) as u32;
                    let lp_id = *quad_lp_map.entry(key).or_insert(next_lp);
                    let mut row_entries: Vec<(u32, u128)> = Vec::with_capacity(6);
                    for &rx in &roots {
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        row_entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    if q_sgn != 0 {
                        let lp_col = (n_base_cols as u32) + (lp_id - 1);
                        row_entries.push((lp_col, if q_sgn == 1 { 1 } else { r - 1 }));
                        dsu.add_edge(0, lp_id);
                        out.rels_by_lp[1] += 1;
                    } else {
                        count_0lp += 1;
                        out.rels_by_lp[0] += 1;
                    }
                    row_entries.push((col_d1, mod_r_neg(r, alpha)));
                    row_entries.push((col_d2, mod_r_neg(r, beta)));
                    rel_rows.push(normalize_u128_entries(row_entries, r));
                    out.relations += 1;
                } else if dg == 1 {
                    let q_rem = u.div_exact_monic(&g1, p, &mut out.rel_ops);
                    let h1_mod = h1.rem(&q_rem, p, &mut out.rel_ops);
                    let h2 = compose_self_mod_deg4(&h1_mod, &q_rem, p, &mut out.rel_ops);
                    if h2 != x_poly {
                        continue;
                    }
                    let Some((qa, qb)) =
                        split_two_irred_quadratics_det(&q_rem, &h1_mod, &tab, &mut out.rel_ops)
                    else {
                        continue;
                    };
                    let rx = fp_neg(p, g1.c[0], &mut out.rel_ops);
                    let yv = v.eval(rx, p, &mut out.rel_ops);
                    let &(col, yc) = fb_map.get(&rx).unwrap();
                    let sgn = sign_for_y(yv, yc, p);
                    let (ka, sa) = canonicalize_quad_lp(&qa, &v, p, &mut out.rel_ops);
                    let (kb, sb) = canonicalize_quad_lp(&qb, &v, p, &mut out.rel_ops);
                    let la = {
                        let n_next = (quad_lp_map.len() + 1) as u32;
                        *quad_lp_map.entry(ka).or_insert(n_next)
                    };
                    let lb = {
                        let n_next = (quad_lp_map.len() + 1) as u32;
                        *quad_lp_map.entry(kb).or_insert(n_next)
                    };
                    let mut row_entries: Vec<(u32, u128)> = Vec::with_capacity(5);
                    row_entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    if sa != 0 {
                        row_entries.push((
                            (n_base_cols as u32) + (la - 1),
                            if sa == 1 { 1 } else { r - 1 },
                        ));
                    }
                    if sb != 0 {
                        row_entries.push((
                            (n_base_cols as u32) + (lb - 1),
                            if sb == 1 { 1 } else { r - 1 },
                        ));
                    }
                    row_entries.push((col_d1, mod_r_neg(r, alpha)));
                    row_entries.push((col_d2, mod_r_neg(r, beta)));
                    rel_rows.push(normalize_u128_entries(row_entries, r));
                    out.relations += 1;
                    if sa != 0 && sb != 0 {
                        dsu.add_edge(la, lb);
                        out.rels_by_lp[2] += 1;
                    } else if sa != 0 {
                        dsu.add_edge(0, la);
                        out.rels_by_lp[1] += 1;
                    } else if sb != 0 {
                        dsu.add_edge(0, lb);
                        out.rels_by_lp[1] += 1;
                    } else {
                        count_0lp += 1;
                        out.rels_by_lp[0] += 1;
                    }
                }
            }
            SolverArm::R2L1EvenPadeSplit => {
                // First test odd-model u(x) (1/120), then test ALL 3 even-model Padé degree-<=5
                // residuals R_0, R_1, R_2 (up to 4 independent degree-5 splitting shots per Cantor step!).
                let ctx = ModU::from_poly(p, &u);
                let xp = ctx.pow_xpa(0, p, &mut out.rel_ops);
                if xp[..GENUS] == ctx.base_xpa(0)[..GENUS] {
                    if let Some(roots) = cz_roots(&u, &tab, &mut rng, true, &mut out.rel_ops) {
                        if roots.len() == GENUS {
                            let mut row_entries: Vec<(u32, u128)> = Vec::with_capacity(7);
                            for &rx in &roots {
                                let yv = v.eval(rx, p, &mut out.rel_ops);
                                let &(col, yc) = fb_map.get(&rx).unwrap();
                                let sgn = sign_for_y(yv, yc, p);
                                row_entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                            }
                            row_entries.push((col_d1, mod_r_neg(r, alpha)));
                            row_entries.push((col_d2, mod_r_neg(r, beta)));
                            rel_rows.push(normalize_u128_entries(row_entries, r));
                            out.relations += 1;
                            out.rels_by_lp[0] += 1;
                            count_0lp += 1;
                        }
                    }
                }

                if let Some(ref em) = even_model {
                    let &(col_p0, y_p0_canon) = fb_map.get(&em.x0).unwrap();
                    let p0_sgn = sign_for_y(em.y0, y_p0_canon, p);
                    if let Some((ue, ve)) = em.map_odd_divisor_to_even(&w, &mut out.rel_ops) {
                        let pades = em.pade_degree5_residuals(&ue, &ve, &mut out.rel_ops);
                        for pr in &pades {
                            if count_0lp >= target_excess {
                                break;
                            }
                            let deg_r = pr.d_res;
                            let split_ok = if deg_r == 1 {
                                true
                            } else {
                                let r_ctx = ModU::from_poly(p, &pr.residual);
                                let r_xp = r_ctx.pow_xpa(0, p, &mut out.rel_ops);
                                r_xp[..deg_r] == r_ctx.base_xpa(0)[..deg_r]
                            };
                            if !split_ok {
                                continue;
                            }
                            let Some(e_roots) =
                                cz_roots(&pr.residual, &tab, &mut rng, true, &mut out.rel_ops)
                            else {
                                continue;
                            };
                            if e_roots.len() != deg_r {
                                continue;
                            }
                            // Exact identity on Jac(C_5):
                            // D_odd + sum_{X_m != 0} [phi^{-1}(X_m, A(X_m)/B(X_m))] + p0_mult * P_0 == 0!
                            // Since D_odd = alpha D_1 + beta D_2:
                            // alpha D_1 + beta D_2 + sum [P'_m] + p0_mult * P_0 == 0!
                            let mut row_entries: Vec<(u32, u128)> = Vec::with_capacity(deg_r + 3);
                            let mut all_ok = true;
                            for &bx in &e_roots {
                                if bx == 0 {
                                    continue; // W_0 = infinity_odd contributes 0 on Jac(C_5)!
                                }
                                let Some((ex, ey)) =
                                    em.eval_pade_root_point(pr, bx, &mut out.rel_ops)
                                else {
                                    all_ok = false;
                                    break;
                                };
                                let Some((ox, oy)) =
                                    em.map_even_point_to_odd(ex, ey, &mut out.rel_ops)
                                else {
                                    continue;
                                };
                                let Some(&(col, yc)) = fb_map.get(&ox) else {
                                    all_ok = false;
                                    break;
                                };
                                let sgn = sign_for_y(oy, yc, p);
                                row_entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                            }
                            if !all_ok {
                                continue;
                            }
                            let p0_coeff = crate::linalg::i64_to_mod_r(pr.p0_mult * p0_sgn, r);
                            if p0_coeff != 0 {
                                row_entries.push((col_p0, p0_coeff));
                            }
                            row_entries.push((col_d1, alpha % r));
                            row_entries.push((col_d2, beta % r));
                            rel_rows.push(normalize_u128_entries(row_entries, r));
                            out.relations += 1;
                            out.rels_by_lp[0] += 1;
                            count_0lp += 1;
                        }
                    }
                }
            }
            _ => unreachable!(),
        }
    }

    if count_0lp + dsu.total_cycle_rank_upper_bound() < n_fb + 4 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    let (c_rows, c_cols, c_nnz, m_d1, m_d2) = contract_two_targets(
        &rel_rows,
        n_base_cols,
        col_d1,
        col_d2,
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_rows.len();
    out.core_cols = c_cols;
    out.core_nnz = c_nnz;

    if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
        if let Some((d_hat, att)) =
            solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut out.la_ops)
        {
            out.la_attempts = att;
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
    out.finalize();
    out
}

fn normalize_u128_entries(mut entries: Vec<(u32, u128)>, r: u128) -> RelRow {
    entries.sort_unstable_by_key(|&(c, _)| c);
    let mut out = Vec::with_capacity(entries.len());
    let mut i = 0;
    while i < entries.len() {
        let col = entries[i].0;
        let mut sum = 0u128;
        while i < entries.len() && entries[i].0 == col {
            sum = mod_r_add(r, sum, entries[i].1);
            i += 1;
        }
        if sum != 0 {
            out.push((col, sum));
        }
    }
    RelRow { entries: out }
}

/// Restrict `fb_map` to FB columns that appear in at least 2 collected relation rows so target
/// descent never introduces an unconstrained degree-1 FB unknown!
fn filter_active_fb_map(
    fb_map: &HashMap<u64, (u32, u64)>,
    rel_rows: &[RelRow],
    n_fb: usize,
) -> HashMap<u64, (u32, u64)> {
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

/// Helper: algebraic target descent finding `n_need` target relations `alpha_k D_1 + beta_k D_2`
/// over the factor base (using even-model Padé degree-5 residuals when `even_model` is provided,
/// giving up to 4x faster target descent!).
#[allow(clippy::too_many_arguments)]
fn collect_target_rows(
    curve: &HyperCurve5,
    even_model: Option<&EvenModel5>,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    fb_map: &HashMap<u64, (u32, u64)>,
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
                    out.push(normalize_u128_entries(entries, r));
                    continue;
                }
            }
        }
        // If balanced split even model is available, also check its 3 Padé degree-<=5 residuals!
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
                        let p0_c = crate::linalg::i64_to_mod_r(pr.p0_mult * p0_sgn, r);
                        if p0_c != 0 {
                            entries.push((col_p0, p0_c));
                        }
                        entries.push((col_d1, alpha % r));
                        entries.push((col_d2, beta % r));
                        out.push(normalize_u128_entries(entries, r));
                    }
                }
            }
        }
    }
    out
}

/// Frozen Round-1 Pure-IC Baseline: Odd-Model Sextic-Residual Function-Pencil Sieve (`G5-L2`):
/// `R_t(x) = (f_{11}(x) - (v_5(x) + t u_5(x))^2) / u_5(x)` (`deg R_t = 6`, total norm deg 11,
/// zero relation-phase group ops, Vieta `0LP/1LP/2LP` cofactor extraction, Implicit 2-Core `D_cap=0`).
pub fn solve_frozen_r1_odd_pencil_sieve(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::FrozenR1OddPencilSieveIc.name(),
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
    let (all_places, all_map) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    let mut fb_map: HashMap<u64, (u32, u64)> = HashMap::with_capacity(n_fb);
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut lp_x_to_id: HashMap<u64, u32> = HashMap::new();
    for (i, &(x, _)) in all_places[n_fb..].iter().enumerate() {
        lp_x_to_id.insert(x, (i + 1) as u32);
    }

    let mut rng = SplitMix64::new(seed ^ 0xF00D_CAFE_BEEF_1234);
    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut seen_rel: HashSet<Vec<(u32, i64)>> = HashSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 28;

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_ts: Vec<u64> = Vec::new();

    for _base_iter in 0..2400 {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        // Sample 5 distinct FB points.
        let mut chosen = [0usize; GENUS];
        let mut xs5 = [0u64; GENUS];
        let mut ys5 = [0u64; GENUS];
        let mut signs5 = [1i64; GENUS];
        let mut k = 0;
        while k < GENUS {
            let idx = rng.gen_range_usize(n_fb);
            if chosen[..k].contains(&idx) {
                continue;
            }
            chosen[k] = idx;
            let (x, yc) = all_places[idx];
            xs5[k] = x;
            let flip = yc != 0 && (rng.next_u64() & 1) == 1;
            ys5[k] = if flip { p - yc } else { yc };
            signs5[k] = if flip { -1 } else { 1 };
            k += 1;
        }
        let (u5, v5) = build_mumford_from_points(p, &xs5, &ys5, &mut out.rel_ops);
        let u5_4 = u5.coeff(4);
        let u5_3 = u5.coeff(3);
        let f10 = curve.f.coeff(10);
        let f9 = curve.f.coeff(9);

        // Evaluate u5(x_i) & v5(x_i) across FB with 1 Montgomery batch inversion.
        let mut eval_indices = Vec::with_capacity(n_fb);
        let mut u_vals = Vec::with_capacity(n_fb);
        let mut v_vals = Vec::with_capacity(n_fb);
        for (i, &(x, _)) in all_places[..n_fb].iter().enumerate() {
            if chosen.contains(&i) {
                continue;
            }
            let ux = u5.eval(x, p, &mut out.rel_ops);
            if ux == 0 {
                continue;
            }
            let vx = v5.eval(x, p, &mut out.rel_ops);
            eval_indices.push(i);
            u_vals.push(ux);
            v_vals.push(vx);
        }
        let inv_us = fp_batch_inv(p, &u_vals, &mut out.rel_ops);
        for t in active_ts.drain(..) {
            buckets[t as usize].clear();
        }
        for pos in 0..eval_indices.len() {
            let i = eval_indices[pos];
            let (x, yc) = all_places[i];
            let inv_u = inv_us[pos];
            let vx = v_vals[pos];
            // +yc hit: v5 + t u5 = +yc => t = (yc - vx) / ux.
            let t_pos = fp_mul(
                p,
                fp_sub(p, yc, vx, &mut out.rel_ops),
                inv_u,
                &mut out.rel_ops,
            );
            if buckets[t_pos as usize].is_empty() {
                active_ts.push(t_pos);
            }
            buckets[t_pos as usize].push((i as u32, x, 1));
            if yc != 0 {
                let neg_y = p - yc;
                let t_neg = fp_mul(
                    p,
                    fp_sub(p, neg_y, vx, &mut out.rel_ops),
                    inv_u,
                    &mut out.rel_ops,
                );
                if buckets[t_neg as usize].is_empty() {
                    active_ts.push(t_neg);
                }
                buckets[t_neg as usize].push((i as u32, x, -1));
            }
        }

        // Check slots with 4, 5, or 6 hits via algebraic Vieta extraction of degree-6 R_t(x)!
        for &t in &active_ts {
            let hits = &buckets[t as usize];
            if hits.len() < 4 || hits.len() > 6 {
                continue;
            }
            out.trials += 1;
            // R_t(x) = (f_{11}(x) - (v5 + t u5)^2) / u5(x) is monic of degree 6!
            // Top coeffs of f_{11} - (v5 + t u5)^2:
            //   [x^11] = 1
            //   [x^10] = f10 - t^2
            //   [x^9]  = f9 - 2 t (v4 + t u4)
            let v4 = v5.coeff(4);
            let m10 = fp_sub(p, f10, fp_sqr(p, t, &mut out.rel_ops), &mut out.rel_ops);
            let two_t = fp_add(p, t, t, &mut out.rel_ops);
            let coeff9_sub = fp_mul(
                p,
                two_t,
                fp_add(
                    p,
                    v4,
                    fp_mul(p, t, u5_4, &mut out.rel_ops),
                    &mut out.rel_ops,
                ),
                &mut out.rel_ops,
            );
            let m9 = fp_sub(p, f9, coeff9_sub, &mut out.rel_ops);
            let q1 = fp_sub(p, m10, u5_4, &mut out.rel_ops);
            let q2 = fp_sub(
                p,
                fp_sub(
                    p,
                    m9,
                    fp_mul(p, q1, u5_4, &mut out.rel_ops),
                    &mut out.rel_ops,
                ),
                u5_3,
                &mut out.rel_ops,
            );
            let e1_all = fp_neg(p, q1, &mut out.rel_ops);
            let e2_all = q2;

            let mut sum_hits = 0u64;
            let mut sum_pairs = 0u64;
            for a_i in 0..hits.len() {
                let xa = hits[a_i].1;
                sum_hits = fp_add(p, sum_hits, xa, &mut out.rel_ops);
                for b_item in hits.iter().skip(a_i + 1) {
                    let prod = fp_mul(p, xa, b_item.1, &mut out.rel_ops);
                    sum_pairs = fp_add(p, sum_pairs, prod, &mut out.rel_ops);
                }
            }

            let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(12);
            for j in 0..GENUS {
                pairs.push((chosen[j] as u32, signs5[j]));
            }
            for &(col, _, sgn) in hits {
                pairs.push((col, sgn));
            }
            let n_lp: usize;
            let mut lp_ids = [0u32; 2];

            if hits.len() == 6 {
                if sum_hits != e1_all || sum_pairs != e2_all {
                    continue;
                }
                n_lp = 0;
            } else if hits.len() == 5 {
                let x_lp = fp_sub(p, e1_all, sum_hits, &mut out.rel_ops);
                let check_e2 = fp_add(
                    p,
                    sum_pairs,
                    fp_mul(p, sum_hits, x_lp, &mut out.rel_ops),
                    &mut out.rel_ops,
                );
                if check_e2 != e2_all {
                    continue;
                }
                let Some(&(_, yc)) = all_map.get(&x_lp) else {
                    continue;
                };
                let yv = fp_add(
                    p,
                    v5.eval(x_lp, p, &mut out.rel_ops),
                    fp_mul(p, t, u5.eval(x_lp, p, &mut out.rel_ops), &mut out.rel_ops),
                    &mut out.rel_ops,
                );
                if fp_sqr(p, yv, &mut out.rel_ops) != curve.f.eval(x_lp, p, &mut out.rel_ops) {
                    continue;
                }
                let sgn = sign_for_y(yv, yc, p);
                if let Some(&(c_fb, _)) = fb_map.get(&x_lp) {
                    pairs.push((c_fb, sgn));
                    n_lp = 0;
                } else if let Some(&lid) = lp_x_to_id.get(&x_lp) {
                    pairs.push(((n_base_cols as u32) + (lid - 1), sgn));
                    lp_ids[0] = lid;
                    n_lp = 1;
                } else {
                    continue;
                }
            } else {
                // 4 hits -> quadratic cofactor x^2 - c_s1 x + c_s2 = 0.
                let c_s1 = fp_sub(p, e1_all, sum_hits, &mut out.rel_ops);
                let c_s2 = fp_sub(
                    p,
                    fp_sub(p, e2_all, sum_pairs, &mut out.rel_ops),
                    fp_mul(p, sum_hits, c_s1, &mut out.rel_ops),
                    &mut out.rel_ops,
                );
                let q_cof = Poly::from_slice(&[c_s2, fp_neg(p, c_s1, &mut out.rel_ops), 1], p);
                let Some([x1, x2]) = quad_roots_det(&q_cof, &tab, &mut out.rel_ops) else {
                    continue;
                };
                let mut ok_both = true;
                let mut lp_cnt = 0usize;
                for x_lp in [x1, x2] {
                    let Some(&(_, yc)) = all_map.get(&x_lp) else {
                        ok_both = false;
                        break;
                    };
                    let yv = fp_add(
                        p,
                        v5.eval(x_lp, p, &mut out.rel_ops),
                        fp_mul(p, t, u5.eval(x_lp, p, &mut out.rel_ops), &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    if fp_sqr(p, yv, &mut out.rel_ops) != curve.f.eval(x_lp, p, &mut out.rel_ops) {
                        ok_both = false;
                        break;
                    }
                    let sgn = sign_for_y(yv, yc, p);
                    if let Some(&(c_fb, _)) = fb_map.get(&x_lp) {
                        pairs.push((c_fb, sgn));
                    } else if let Some(&lid) = lp_x_to_id.get(&x_lp) {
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
            if int_row.entries.is_empty() || !seen_rel.insert(int_row.entries.clone()) {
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

    let active_fb_map = filter_active_fb_map(&fb_map, &rel_rows, n_fb);
    let targets = collect_target_rows(
        curve,
        None,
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

    let (c_rows, c_cols, c_nnz, m_d1, m_d2) = contract_two_targets(
        &rel_rows,
        n_base_cols,
        col_d1,
        col_d2,
        0,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_rows.len();
    out.core_cols = c_cols;
    out.core_nnz = c_nnz;

    if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
        if let Some((d_hat, att)) =
            solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut out.la_ops)
        {
            out.la_attempts = att;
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
    out.finalize();
    out
}

/// Shared collector for Lead R2-L1 Even-Model 4-Point Rank-1 Amortized Sieve:
/// Fixes 3 even-model points `(Q_1, Q_2, Q_3)`, precomputes `s_i = (Y_i - Y_inf(X_i) - r_3(X_i))/u_3(X_i)`,
/// and steps 4th point `Q_4` across FB computing `t_i = (s_i - s_4)/(X_i - X_4)` in ONLY `4 fmul`/point!
/// Returns exact signed integer FB+LP rows (`IntRelRow`) so BOTH `R2-L1-EvenPade-Sieve` and
/// `R2-L4-OrderFree-CRT` and `D_cap` sweeps can reuse the exact same algebraic relation engine!
#[allow(clippy::too_many_arguments)]
pub fn collect_even_pade_sieve_int_rows(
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
) -> (Vec<IntRelRow>, u64, [u64; 3]) {
    let p = curve.p;
    let n_all = all_places.len();
    let mut all_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(n_all);
    for (i, &(x, yc)) in all_places.iter().enumerate() {
        all_map.insert(x, (i, yc));
    }
    let &(p0_idx, p0_yc) = all_map.get(&em.x0).unwrap();
    let p0_sgn = sign_for_y(em.y0, p0_yc, p);

    // Map all FB points (`x != x0`) to even model `(fb_idx, X_i, Y_i, Y_inf(X_i))` in 1 batch inv!
    let even_fb = em.batch_map_fb_to_even(&all_places[..n_fb], ops);
    let m_fb = even_fb.len();
    if m_fb < 10 {
        return (Vec::new(), 0, [0; 3]);
    }
    // Expand signed even FB points: each non-Weierstrass point gives both `(X_i, +Y_i, +1)` and `(X_i, -Y_i, -1)`.
    let mut signed_pts: Vec<(usize, u64, u64, u64, i64)> = Vec::with_capacity(2 * m_fb);
    for &(fb_idx, bx, by, yinf) in &even_fb {
        signed_pts.push((fb_idx, bx, by, yinf, 1));
        if by != 0 {
            signed_pts.push((fb_idx, bx, p - by, yinf, -1));
        }
    }

    let mut rows: Vec<IntRelRow> = Vec::new();
    let mut seen: HashSet<Vec<(u32, i64)>> = HashSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let mut trials = 0u64;
    let mut rels_by_lp = [0u64; 3];

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_ts: Vec<u64> = Vec::new();

    let max_outer = if allow_lp { 160 } else { 600 };
    for _outer in 0..max_outer {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        // Sample 3 distinct even-model FB points `(Q_1, Q_2, Q_3)`.
        let mut base3_pos = [0usize; 3];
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
            base3_pos[k] = pos;
            fb3[k] = fbi;
            xs3[k] = bx;
            ys3_adj[k] = fp_sub(p, by, yinf, ops);
            sgn3[k] = sgn;
            k += 1;
        }
        let (u3, r3) = build_mumford_from_points(p, &xs3, &ys3_adj, ops);

        // Precompute `s_i = (Y_i - Y_inf(X_i) - r_3(X_i)) / u_3(X_i)` ONCE for this 3-point base!
        let mut active_pts: Vec<(usize, u64, u64, i64)> = Vec::with_capacity(signed_pts.len());
        let mut u3_vals = Vec::with_capacity(signed_pts.len());
        let mut num_vals = Vec::with_capacity(signed_pts.len());
        for &(fbi, bx, by, yinf, sgn) in &signed_pts {
            if fb3.contains(&fbi) {
                continue;
            }
            let u3x = u3.eval(bx, p, ops);
            if u3x == 0 {
                continue;
            }
            let r3x = r3.eval(bx, p, ops);
            let num = fp_sub(p, fp_sub(p, by, yinf, ops), r3x, ops);
            active_pts.push((fbi, bx, 0, sgn));
            u3_vals.push(u3x);
            num_vals.push(num);
        }
        let inv_u3 = fp_batch_inv(p, &u3_vals, ops);
        for pos in 0..active_pts.len() {
            active_pts[pos].2 = fp_mul(p, num_vals[pos], inv_u3[pos], ops); // s_i!
        }

        // Step 4th point `Q_4` across a sliding window of up to 14 distinct points!
        // Each new `Q_4` computes `t_i = (s_i - s_4) / (X_i - X_4)` in ONLY `4 fmul`/pt!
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
                dxs.push(fp_sub(p, bx, x4, ops));
            }
            let inv_dxs = fp_batch_inv(p, &dxs, ops);
            for t in active_ts.drain(..) {
                buckets[t as usize].clear();
            }
            for k_i in 0..keep.len() {
                let (fbi, bx, si, sgn) = active_pts[keep[k_i]];
                let ds = fp_sub(p, si, s4, ops);
                let t = fp_mul(p, ds, inv_dxs[k_i], ops);
                if buckets[t as usize].is_empty() {
                    active_ts.push(t);
                }
                buckets[t as usize].push((fbi as u32, bx, sgn));
            }

            // Build `u_4 = (X - X_4) u_3` and `r_4 = r_3 + s_4 u_3` ONCE for this Q_4!
            let u4 = u3.mul(&Poly::x_minus(x4, p), p, ops);
            let r4 = r3.add(&u3.scale(s4, p, ops), p, ops);

            let min_hits = if allow_lp { 4 } else { 6 };
            for &t in &active_ts {
                if t == 0 {
                    continue; // t != 0 guarantees exact degree-10 norm (`deg R_t = 6`)!
                }
                let hits = &buckets[t as usize];
                if hits.len() < min_hits || hits.len() > 6 {
                    continue;
                }
                trials += 1;
                let r_t = r4.add(&u4.scale(t, p, ops), p, ops);
                let Some((e1_all, e2_all, _d_res, p0_mult)) = em.fast_vieta_top2(&u4, &r_t, ops)
                else {
                    continue;
                };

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
                    let bx_lp = fp_sub(p, e1_all, sum_hits, ops);
                    let chk = fp_add(p, sum_pairs, fp_mul(p, sum_hits, bx_lp, ops), ops);
                    if chk != e2_all {
                        continue;
                    }
                    if bx_lp == 0 {
                        // Root at X = 0 is W_0 = infinity_odd -> contributes 0 on Jac(C_5)!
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
                    // 4 hits -> quadratic cofactor X^2 - c_s1 X + c_s2 = 0.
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

    (rows, trials, rels_by_lp)
}

/// Lead R2-L1: Balanced Split Even-Model Degree-10 Norm Sieve + Rank-1 `t_i = (s_i - s_4)/(X_i - X_4)`
/// + Padé Degree-5 Target Descent + Bounded-Degree `D_cap` 2-Core Sparse Wiedemann!
pub fn solve_r2_l1_even_pade_sieve(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::R2L1EvenPadeSieve.name(),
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

    // Pick `(x0, y0)` inside the FB (`all_places[0]` if non-Weierstrass) so `P_0` is in `FB`!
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

    let mut fb_map: HashMap<u64, (u32, u64)> = HashMap::with_capacity(n_fb);
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0xCAFE_BABE_1111_2222);
    let (int_rows, trials, rels_by_lp) = collect_even_pade_sieve_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_base_cols,
        true,
        n_fb + 20,
        &tab,
        &mut rng,
        &mut out.rel_ops,
    );
    out.trials = trials;
    out.relations = int_rows.len() as u64;
    out.rels_by_lp = rels_by_lp;

    let mut rel_rows: Vec<RelRow> = int_rows
        .iter()
        .map(|ir| RelRow::from_int_row(ir, r))
        .collect();

    // Target descent using BOTH odd-model splits AND balanced split even-model Padé degree-<=5 residuals!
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

    let (c_rows, c_cols, c_nnz, m_d1, m_d2) = contract_two_targets(
        &rel_rows,
        n_base_cols,
        col_d1,
        col_d2,
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_rows.len();
    out.core_cols = c_cols;
    out.core_nnz = c_nnz;

    if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
        if let Some((d_hat, att)) =
            solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut out.la_ops)
        {
            out.la_attempts = att;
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
    out.finalize();
    out
}

/// Lead R2-L3 (Part A): Rank-1 Binary-Reflected Gray-Code 2-Parameter Even-Model Sieve!
/// Fixes 3 even-model points `(Q_1, Q_2, Q_3)`, precomputes `s_i`, and steps `a` along the
/// binary-reflected Gray code updating `b_i(a) = s_i - a * X_i mod p` in ONLY `1 fadd`
/// (`0 fmul`, `0 finv`) per FB point per sieve line, extracting degree-7 `0LP/1LP/2LP` hits via
/// O(1) Vieta coefficients + Padé degree-5 target descent + `D_cap` 2-Core Wiedemann!
pub fn solve_r2_l3_gray_code_sieve(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::R2L3GrayCodeSieve.name(),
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

    let mut all_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(n_all);
    for (i, &(x, yc)) in all_places.iter().enumerate() {
        all_map.insert(x, (i, yc));
    }
    let mut fb_map: HashMap<u64, (u32, u64)> = HashMap::with_capacity(n_fb);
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
    let mut seen: HashSet<Vec<(u32, i64)>> = HashSet::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 28;

    let mut buckets: Vec<Vec<(u32, u64, i64)>> = vec![Vec::new(); p as usize];
    let mut active_bs: Vec<u64> = Vec::new();
    // Gray-code window width: `2^gray_bits` values of `a` per 3-point base (`<= p - 1`).
    let mut gray_bits = 1usize;
    while (1u64 << (gray_bits + 1)) < p && gray_bits < 9 {
        gray_bits += 1;
    }
    let n_gray_steps = (1usize << gray_bits).min((p - 1) as usize);

    for _outer in 0..160 {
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

        // Precompute `s_i` and `xs_active` ONCE per 3-point base!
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

        // Sweep `a` along the binary-reflected Gray code `g(step) = step ^ (step >> 1)`!
        // Each step flips 1 bit -> `b_cur[i] = s_i - a * X_i` updated in strictly `1 fadd`, `0 fmul`, `0 finv`!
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

            // Degree-7 residual `R_{a,b}(X) = (F_{12} - (Y_inf + r_3 + (a X + b) u_3)^2) / u_3`:
            // 7 hits -> 0LP, 6 hits -> 1LP, 5 hits -> 2LP!
            for &b_fp in &active_bs {
                let hits = &buckets[b_fp as usize];
                if hits.len() < 5 || hits.len() > 7 {
                    continue;
                }
                out.trials += 1;
                let lin = Poly::from_slice(&[b_fp, a_fp], p);
                let r_ab = r3.add(&lin.mul(&u3, p, &mut out.rel_ops), p, &mut out.rel_ops);
                let Some((e1_all, e2_all, _d_res, p0_mult)) =
                    em.fast_vieta_top2(&u3, &r_ab, &mut out.rel_ops)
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
                    // 5 hits -> quadratic cofactor X^2 - c_s1 X + c_s2 = 0.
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

    let (c_rows, c_cols, c_nnz, m_d1, m_d2) = contract_two_targets(
        &rel_rows,
        n_base_cols,
        col_d1,
        col_d2,
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_rows.len();
    out.core_cols = c_cols;
    out.core_nnz = c_nnz;

    if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
        if let Some((d_hat, att)) =
            solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut out.la_ops)
        {
            out.la_attempts = att;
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
    out.finalize();
    out
}

/// Lead R2-L2: E2E Coordinate-Only HECDLP using Bernstein Subproduct / Remainder-Tree Batch
/// Factor-Base Smoothness Oracle (`P_B(x) mod T_U`)!
/// Cold setup builds `P_B(x)` once; relation phase generates batches of `M` candidate degree-5
/// divisors and classifies `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` in batch without per-
/// candidate `x^p mod u` or Cantor-Zassenhaus on rejects!
pub fn solve_r2_l2_remtree_ic(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    batch_size: usize,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::R2L2RemTreeIc.name(),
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
    let (all_places, all_map) = build_degree1_fb(curve, &tab, &mut out.setup_ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    let mut fb_map: HashMap<u64, (u32, u64)> = HashMap::with_capacity(n_fb);
    let mut fb_xs = Vec::with_capacity(n_fb);
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
        fb_xs.push(x);
    }
    // Cold setup: precompute `P_B(x) = prod_{x_i in B} (x - x_i)` once (fully charged to `setup_ops`!).
    let pb = FactorBaseProduct::build(p, &fb_xs, &mut out.setup_ops);

    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0xBEEF_DEAD_2222_3333);
    const WALK_STEPS: usize = 16;
    let mut step_table = Vec::with_capacity(WALK_STEPS);
    for _ in 0..WALK_STEPS {
        let a = 1 + (rng.next_u64() as u128 % (r - 1));
        let b = 1 + (rng.next_u64() as u128 % (r - 1));
        let p1 = scalar_mul_counted(curve, d1, a, &mut out.setup_ops, &mut out.group_ops);
        let p2 = scalar_mul_counted(curve, d2, b, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(&p1, &p2, &mut out.setup_ops);
        step_table.push((s, a, b));
    }

    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;

    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut lp_deg1_map: HashMap<u64, u32> = HashMap::new();
    let mut lp_quad_map: HashMap<(u64, u64, u64, u64), u32> = HashMap::new();
    let mut next_lp_id = 1u32;
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex(0);
    let mut count_0lp = 0usize;
    let target_excess = n_fb + 20;

    let mut batch_us: Vec<Poly> = Vec::with_capacity(batch_size);
    let mut batch_vs: Vec<Poly> = Vec::with_capacity(batch_size);
    let mut batch_ab: Vec<(u128, u128)> = Vec::with_capacity(batch_size);

    for batch_iter in 0..3_000u64 {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_excess {
            break;
        }
        batch_us.clear();
        batch_vs.clear();
        batch_ab.clear();

        while batch_us.len() < batch_size {
            if w.is_identity() || (batch_iter > 0 && batch_us.is_empty() && batch_iter % 16 == 0) {
                let a = 1 + (rng.next_u64() as u128 % (r - 1));
                let b = 1 + (rng.next_u64() as u128 % (r - 1));
                let p1 = scalar_mul_counted(curve, d1, a, &mut out.rel_ops, &mut out.group_ops);
                let p2 = scalar_mul_counted(curve, d2, b, &mut out.rel_ops, &mut out.group_ops);
                out.group_ops += 1;
                w = curve.add(&p1, &p2, &mut out.rel_ops);
                alpha = a;
                beta = b;
            } else {
                let idx = rng.gen_range_usize(WALK_STEPS);
                let (ref s_div, sa, sb) = step_table[idx];
                out.group_ops += 1;
                w = curve.add(&w, s_div, &mut out.rel_ops);
                alpha = mod_r_add(r, alpha, sa);
                beta = mod_r_add(r, beta, sb);
            }
            if w.deg as usize == GENUS {
                let (u, v) = w.to_polys();
                batch_us.push(u);
                batch_vs.push(v);
                batch_ab.push((alpha, beta));
            }
        }
        out.trials += batch_us.len() as u64;

        let hits =
            batch_classify_remtree(&pb, &batch_us, &tab, &mut rng, true, true, &mut out.rel_ops);

        for (j, hit) in hits.into_iter().enumerate() {
            let v = &batch_vs[j];
            let (a, b) = batch_ab[j];
            match hit {
                RemTreeHit::ZeroLp { fb_roots } => {
                    let mut entries = Vec::with_capacity(7);
                    for rx in fb_roots {
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    entries.push((col_d1, mod_r_neg(r, a)));
                    entries.push((col_d2, mod_r_neg(r, b)));
                    rel_rows.push(normalize_u128_entries(entries, r));
                    out.relations += 1;
                    out.rels_by_lp[0] += 1;
                    count_0lp += 1;
                }
                RemTreeHit::Deg1OneLp { fb_roots, lp_x } => {
                    let Some(&(_, yc_lp)) = all_map.get(&lp_x) else {
                        continue;
                    };
                    let yv_lp = v.eval(lp_x, p, &mut out.rel_ops);
                    let sgn_lp = sign_for_y(yv_lp, yc_lp, p);
                    let lid = *lp_deg1_map.entry(lp_x).or_insert_with(|| {
                        let id = next_lp_id;
                        next_lp_id += 1;
                        id
                    });
                    let mut entries = Vec::with_capacity(7);
                    for rx in fb_roots {
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    entries.push((
                        (n_base_cols as u32) + (lid - 1),
                        if sgn_lp == 1 { 1 } else { r - 1 },
                    ));
                    entries.push((col_d1, mod_r_neg(r, a)));
                    entries.push((col_d2, mod_r_neg(r, b)));
                    rel_rows.push(normalize_u128_entries(entries, r));
                    dsu.add_edge(0, lid);
                    out.relations += 1;
                    out.rels_by_lp[1] += 1;
                }
                RemTreeHit::Deg1TwoLp {
                    fb_roots,
                    lp1_x,
                    lp2_x,
                } => {
                    let (Some(&(_, yc1)), Some(&(_, yc2))) =
                        (all_map.get(&lp1_x), all_map.get(&lp2_x))
                    else {
                        continue;
                    };
                    let s1 = sign_for_y(v.eval(lp1_x, p, &mut out.rel_ops), yc1, p);
                    let s2 = sign_for_y(v.eval(lp2_x, p, &mut out.rel_ops), yc2, p);
                    let l1 = *lp_deg1_map.entry(lp1_x).or_insert_with(|| {
                        let id = next_lp_id;
                        next_lp_id += 1;
                        id
                    });
                    let l2 = *lp_deg1_map.entry(lp2_x).or_insert_with(|| {
                        let id = next_lp_id;
                        next_lp_id += 1;
                        id
                    });
                    let mut entries = Vec::with_capacity(7);
                    for rx in fb_roots {
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    entries.push((
                        (n_base_cols as u32) + (l1 - 1),
                        if s1 == 1 { 1 } else { r - 1 },
                    ));
                    entries.push((
                        (n_base_cols as u32) + (l2 - 1),
                        if s2 == 1 { 1 } else { r - 1 },
                    ));
                    entries.push((col_d1, mod_r_neg(r, a)));
                    entries.push((col_d2, mod_r_neg(r, b)));
                    rel_rows.push(normalize_u128_entries(entries, r));
                    dsu.add_edge(l1, l2);
                    out.relations += 1;
                    out.rels_by_lp[2] += 1;
                }
                RemTreeHit::QuadOneLp { fb_roots, q_lp } => {
                    let (key, q_sgn) = canonicalize_quad_lp(&q_lp, v, p, &mut out.rel_ops);
                    let mut entries = Vec::with_capacity(7);
                    for rx in fb_roots {
                        let yv = v.eval(rx, p, &mut out.rel_ops);
                        let &(col, yc) = fb_map.get(&rx).unwrap();
                        let sgn = sign_for_y(yv, yc, p);
                        entries.push((col, if sgn == 1 { 1 } else { r - 1 }));
                    }
                    if q_sgn != 0 {
                        let lid = *lp_quad_map.entry(key).or_insert_with(|| {
                            let id = next_lp_id;
                            next_lp_id += 1;
                            id
                        });
                        entries.push((
                            (n_base_cols as u32) + (lid - 1),
                            if q_sgn == 1 { 1 } else { r - 1 },
                        ));
                        dsu.add_edge(0, lid);
                        out.rels_by_lp[1] += 1;
                    } else {
                        count_0lp += 1;
                        out.rels_by_lp[0] += 1;
                    }
                    entries.push((col_d1, mod_r_neg(r, a)));
                    entries.push((col_d2, mod_r_neg(r, b)));
                    rel_rows.push(normalize_u128_entries(entries, r));
                    out.relations += 1;
                }
                RemTreeHit::Rejected => {}
            }
        }
    }

    if count_0lp + dsu.total_cycle_rank_upper_bound() < n_fb + 4 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    let (c_rows, c_cols, c_nnz, m_d1, m_d2) = contract_two_targets(
        &rel_rows,
        n_base_cols,
        col_d1,
        col_d2,
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_rows.len();
    out.core_cols = c_cols;
    out.core_nnz = c_nnz;

    if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
        if let Some((d_hat, att)) =
            solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut out.la_ops)
        {
            out.la_attempts = att;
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
    out.finalize();
    out
}

/// Lead R2-L4 (Part B): Order-Free HECDLP (`r_opt = None`!) via Multi-Prime CRT Sparse Wiedemann!
/// Takes ONLY `(curve, d1, d2, seed)` with ZERO knowledge of `#J(C_5)(F_p)` or `r`, collects exact
/// integer `0LP` relations over the full degree-1 FB via our balanced split even-model sieve +
/// small-coefficient target rows `a D_1 + b D_2` (`a, b in 1..1000`), reconstructs exact matrix
/// denominators via Multi-Prime CRT Sparse Wiedemann + Wang Rational Reconstruction, isolates
/// `r = ord(D_1)` via GCD, and solves `d_hat` with `[d_hat] d1 == d2` verified on `Jac(C_5)`!
pub fn solve_r2_l4_order_free_crt(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    seed: u64,
) -> SolveOutcome {
    let p = curve.p;
    let mut out = SolveOutcome {
        arm: SolverArm::R2L4OrderFreeCrt.name(),
        p,
        r: 0,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, None).is_err() {
        out.finalize();
        return out;
    }
    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || !curve.is_valid_divisor(d2, &mut out.setup_ops)
    {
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
    let n_fb = all_places.len();
    out.fb_size = n_fb;

    let Some(&(x0, y0)) = all_places.iter().find(|&&(_, y)| y != 0) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut out.setup_ops) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };

    let mut rng = SplitMix64::new(seed ^ 0x0F0F_E0E0_1357_2468);
    // Collect pure `0LP` exact integer relations (`allow_lp = false`) over the FB!
    let (fb_int_rows_raw, trials, rels_by_lp) = collect_even_pade_sieve_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_fb + 2,
        false,
        n_fb + 16,
        &tab,
        &mut rng,
        &mut out.rel_ops,
    );
    out.trials = trials;
    out.relations = fb_int_rows_raw.len() as u64;
    out.rels_by_lp = rels_by_lp;

    // Compact to active FB columns (appearing in >= 2 FB rows) so zero/singleton columns never
    // block full-rank square submatrix extraction!
    let mut fb_deg = vec![0usize; n_fb];
    for row in &fb_int_rows_raw {
        for &(c, _) in &row.entries {
            if (c as usize) < n_fb {
                fb_deg[c as usize] += 1;
            }
        }
    }
    let mut old_to_new: Vec<Option<u32>> = vec![None; n_fb];
    let mut n_active_fb = 0u32;
    for (c, &deg) in fb_deg.iter().enumerate() {
        if deg >= 2 {
            old_to_new[c] = Some(n_active_fb);
            n_active_fb += 1;
        }
    }
    let fb_int_rows: Vec<IntRelRow> = fb_int_rows_raw
        .iter()
        .filter(|row| {
            row.entries
                .iter()
                .all(|&(c, _)| (c as usize) < n_fb && old_to_new[c as usize].is_some())
        })
        .map(|row| IntRelRow {
            entries: row
                .entries
                .iter()
                .map(|&(c, v)| (old_to_new[c as usize].unwrap(), v))
                .collect(),
        })
        .collect();
    let n_act = n_active_fb as usize;
    let col_d1 = n_act as u32;
    let col_d2 = (n_act + 1) as u32;
    let mut active_fb_map: HashMap<u64, (u32, u64)> = HashMap::with_capacity(n_act);
    for (old_c, &(x, yc)) in all_places.iter().enumerate() {
        if let Some(new_c) = old_to_new[old_c] {
            active_fb_map.insert(x, (new_c, yc));
        }
    }
    let Some(&(col_p0, y_p0_canon)) = active_fb_map.get(&em.x0) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    };
    let p0_sgn = sign_for_y(em.y0, y_p0_canon, p);

    // Collect 2 integer target relations with small positive integer multipliers `(a, b)` (NO `r` needed!).
    let mut all_int_rows = fb_int_rows.clone();
    const STEP_LEN: usize = 10;
    let mut step_table = Vec::with_capacity(STEP_LEN);
    for _ in 0..STEP_LEN {
        let a = 1 + rng.gen_range_u64(500);
        let b = 1 + rng.gen_range_u64(500);
        let p1 = scalar_mul_counted(curve, d1, a as u128, &mut out.setup_ops, &mut out.group_ops);
        let p2 = scalar_mul_counted(curve, d2, b as u128, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(&p1, &p2, &mut out.setup_ops);
        step_table.push((s, a as i64, b as i64));
    }
    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;
    let mut n_targets = 0usize;

    for step in 1..=40_000u64 {
        if n_targets >= 2 {
            break;
        }
        if step % 256 == 0 || w.is_identity() {
            let a = 1 + rng.gen_range_u64(500);
            let b = 1 + rng.gen_range_u64(500);
            let p1 = scalar_mul_counted(curve, d1, a as u128, &mut out.ind_ops, &mut out.group_ops);
            let p2 = scalar_mul_counted(curve, d2, b as u128, &mut out.ind_ops, &mut out.group_ops);
            out.group_ops += 1;
            w = curve.add(&p1, &p2, &mut out.ind_ops);
            alpha = a as i64;
            beta = b as i64;
        } else {
            let idx = rng.gen_range_usize(STEP_LEN);
            let (ref s_div, sa, sb) = step_table[idx];
            out.group_ops += 1;
            w = curve.add(&w, s_div, &mut out.ind_ops);
            alpha += sa;
            beta += sb;
        }
        if w.deg as usize != GENUS {
            continue;
        }
        let (u, v) = w.to_polys();
        let ctx = ModU::from_poly(p, &u);
        let xp = ctx.pow_xpa(0, p, &mut out.ind_ops);
        if xp[..GENUS] == ctx.base_xpa(0)[..GENUS] {
            if let Some(roots) = cz_roots(&u, &tab, &mut rng, true, &mut out.ind_ops) {
                if roots.len() == GENUS && roots.iter().all(|rx| active_fb_map.contains_key(rx)) {
                    let mut pairs = Vec::with_capacity(7);
                    for &rx in &roots {
                        let yv = v.eval(rx, p, &mut out.ind_ops);
                        let &(col, yc) = active_fb_map.get(&rx).unwrap();
                        pairs.push((col, sign_for_y(yv, yc, p)));
                    }
                    pairs.push((col_d1, -alpha));
                    pairs.push((col_d2, -beta));
                    all_int_rows.push(IntRelRow::from_signed(&pairs));
                    n_targets += 1;
                    continue;
                }
            }
        }
        // Also use Padé degree-<=5 residuals for 4x faster integer target descent!
        if let Some((ue, ve)) = em.map_odd_divisor_to_even(&w, &mut out.ind_ops) {
            let pades = em.pade_degree5_residuals(&ue, &ve, &mut out.ind_ops);
            for pr in &pades {
                if n_targets >= 2 {
                    break;
                }
                let deg_r = pr.d_res;
                let split_ok = if deg_r == 1 {
                    true
                } else {
                    let r_ctx = ModU::from_poly(p, &pr.residual);
                    let r_xp = r_ctx.pow_xpa(0, p, &mut out.ind_ops);
                    r_xp[..deg_r] == r_ctx.base_xpa(0)[..deg_r]
                };
                if !split_ok {
                    continue;
                }
                let Some(e_roots) = cz_roots(&pr.residual, &tab, &mut rng, true, &mut out.ind_ops)
                else {
                    continue;
                };
                if e_roots.len() != deg_r {
                    continue;
                }
                let mut pairs = Vec::with_capacity(deg_r + 3);
                let mut ok = true;
                for &bx in &e_roots {
                    if bx == 0 {
                        continue;
                    }
                    let Some((ex, ey)) = em.eval_pade_root_point(pr, bx, &mut out.ind_ops) else {
                        ok = false;
                        break;
                    };
                    let Some((ox, oy)) = em.map_even_point_to_odd(ex, ey, &mut out.ind_ops) else {
                        continue;
                    };
                    let Some(&(col, yc)) = active_fb_map.get(&ox) else {
                        ok = false;
                        break;
                    };
                    pairs.push((col, sign_for_y(oy, yc, p)));
                }
                if !ok {
                    continue;
                }
                pairs.push((col_p0, pr.p0_mult * p0_sgn));
                pairs.push((col_d1, alpha));
                pairs.push((col_d2, beta));
                all_int_rows.push(IntRelRow::from_signed(&pairs));
                n_targets += 1;
            }
        }
    }

    if n_targets < 2 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    let of_res = solve_order_free_crt_wiedemann(
        &fb_int_rows,
        &all_int_rows,
        n_act,
        col_d1 as usize,
        col_d2 as usize,
        curve,
        d1,
        d2,
        seed,
        &mut out.la_ops,
        &mut out.group_ops,
    );
    out.core_rows = all_int_rows.len();
    out.core_cols = n_act + 2;
    out.core_nnz = all_int_rows.iter().map(|r| r.entries.len()).sum();
    if let Some(ord) = of_res.recovered_order_r {
        out.r = ord;
    }
    if of_res.verified_on_jac {
        out.recovered = of_res.recovered_dlog;
        out.verified = true;
    }
    out.order_free_info = Some(of_res);
    out.finalize();
    out
}

/// Helper: run a controlled `D_cap` 2-core contraction & Wiedemann sweep (`d_cap in {0, 2, 3, 4}`)
/// on an IDENTICAL pre-collected `2LP` relation stream for honest apples-to-apples R2-L4 measurement!
#[derive(Clone, Debug)]
pub struct DcapSweepRow {
    pub p: u64,
    pub fb_size: usize,
    pub d_cap: usize,
    pub orig_rows: usize,
    pub orig_cols: usize,
    pub orig_nnz: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub contracted_lp_cols: usize,
    pub krylov_work: u64,
    pub la_fpm: u64,
    pub verified: bool,
}

pub fn run_dcap_contraction_sweep(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> Vec<DcapSweepRow> {
    let p = curve.p;
    let tab = FieldTables::new(p);
    let mut ops = OpCounter::default();
    let mut gops = 0u64;
    let (all_places, _) = build_degree1_fb(curve, &tab, &mut ops);
    let n_all = all_places.len();
    let n_fb = ((n_all * 70) / 100).clamp(16.min(n_all), n_all);
    let &(x0, y0) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0).unwrap();
    let em = EvenModel5::from_odd_curve_at(curve, x0, y0, &mut ops).unwrap();
    let mut fb_map = HashMap::with_capacity(n_fb);
    for (i, &(x, yc)) in all_places[..n_fb].iter().enumerate() {
        fb_map.insert(x, (i as u32, yc));
    }
    let col_d1 = n_fb as u32;
    let col_d2 = (n_fb + 1) as u32;
    let n_base_cols = n_fb + 2;

    let mut rng = SplitMix64::new(seed ^ 0xDCAD_1234_5678_9ABC);
    let (int_rows, _, _) = collect_even_pade_sieve_int_rows(
        curve,
        &em,
        &all_places,
        n_fb,
        n_base_cols,
        true,
        n_fb + 24,
        &tab,
        &mut rng,
        &mut ops,
    );
    let mut base_rel_rows: Vec<RelRow> = int_rows
        .iter()
        .map(|ir| RelRow::from_int_row(ir, r))
        .collect();
    let targets = collect_target_rows(
        curve,
        Some(&em),
        d1,
        d2,
        r,
        &fb_map,
        col_d1,
        col_d2,
        2,
        &tab,
        &mut rng,
        &mut ops,
        &mut gops,
    );
    base_rel_rows.extend(targets);

    let mut out = Vec::new();
    for d_cap in [0usize, 2, 3, 4] {
        let mut la_ops = OpCounter::default();
        let raw_stat = contract_2core_dcap(
            &base_rel_rows,
            n_base_cols,
            col_d2 as usize,
            d_cap,
            24,
            r,
            &mut OpCounter::default(),
        );
        let (c_rows, c_cols, c_nnz, m_d1, m_d2) = contract_two_targets(
            &base_rel_rows,
            n_base_cols,
            col_d1,
            col_d2,
            d_cap,
            24,
            r,
            &mut la_ops,
        );
        let mut verified = false;
        if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
            if let Some((d_hat, _)) =
                solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut la_ops)
            {
                verified = verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut OpCounter::default(),
                    &mut gops,
                );
            }
        }
        out.push(DcapSweepRow {
            p,
            fb_size: n_fb,
            d_cap,
            orig_rows: raw_stat.orig_rows,
            orig_cols: raw_stat.orig_cols,
            orig_nnz: raw_stat.orig_nnz,
            core_rows: c_rows.len(),
            core_cols: c_cols,
            core_nnz: c_nnz,
            contracted_lp_cols: raw_stat.contracted_lp_cols,
            krylov_work: (c_cols as u64) * (c_nnz as u64),
            la_fpm: la_ops.fpm(),
            verified,
        });
    }
    out
}

/// Generate a deterministic coordinate-only HECDLP instance `(d1, d2)` in the order-`r` subgroup
/// of `curve` (the secret `d_secret` is returned ONLY to the test harness for cross-check; solvers
/// NEVER receive `d_secret`!).
pub fn generate_subgroup_instance(
    curve: &HyperCurve5,
    order: u128,
    r: u128,
    seed: u64,
) -> (Div5, Div5, u128) {
    let cofactor = order / r;
    let mut rng = SplitMix64::new(seed ^ (curve.p.wrapping_mul(0x27D4_EB2F_1656_67C5)));
    let mut ops = OpCounter::default();
    let mut d1 = Div5::ZERO;
    for _ in 0..128 {
        let raw = curve.random_divisor_uncounted(&mut rng);
        let cand = curve.scalar_mul(cofactor, &raw, &mut ops);
        if !cand.is_identity() && curve.scalar_mul(r, &cand, &mut ops).is_identity() {
            d1 = cand;
            break;
        }
    }
    assert!(!d1.is_identity(), "Failed to find order-r generator D_1");
    let d_secret = 2 + (rng.next_u64() as u128 % (r - 3).max(1));
    let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);
    (d1, d2, d_secret)
}
