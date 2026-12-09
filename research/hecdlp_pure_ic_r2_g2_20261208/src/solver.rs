//! Pure Index Calculus HECDLP solver suite on general ordinary non-special genus-2
//! Jacobians `Jac(C_2)(F_p)` (`|B| < 0.5 * sqrt(r)` enforced, zero non-IC methods):
//! - Frozen Round-1 Pure-IC Baselines:
//!   1. `Frozen-R1-Cantor-2LP-IC` (Cantor + Pellet + `x^p mod u` + CZ + Spanning-Tree 2LP)
//!   2. `Frozen-R1-HarleyVieta-2LP-IC` (Harley `W=32` Batch + Vieta + Spanning-Tree 2LP)
//!   3. `Frozen-R1-OddPencilSieve-2LP-IC` (Odd-model cubic Nagao pencil sieve + Spanning-Tree 2LP)
//! - Round-2 Pure-IC Candidate Leads:
//!   4. `Lead-R2-L1-SplitEvenPade-IC` (Split sextic `Y^2 = F_6(X)` degree-2 Padé norm + regulator `D_inf`)
//!   5. `Lead-R2-L2-RemainderTree-Quad1LP-IC` (Bernstein `P_B mod T_U` batch tree + `Quad-1LP`)
//!   6. `Lead-R2-L3-GraySieve-ExteriorVieta-IC` (Gray-window `2 fmul`/pt sieve + zero-walk Exterior-Vieta cubic descent)
//!   7. `Lead-R2-L4-BoundedContract-IC` (R2-L3 + Bounded-Degree `D_cap = 3` 2-Core Contraction)
//!   8. `Lead-R2-L4-OrderFree-CRT-IC` (Order-Free `Z`-lattice unimodular contraction + Multi-Prime CRT Wiedemann)

use std::collections::HashSet;

use crate::curve::{CurveG2, DivisorG2};
use crate::even_pade::SplitEvenModelG2;
use crate::exterior_vieta::{
    collect_gray_window_sieve_relations, decompose_divisor_exterior_vieta_cubic, BucketSieveTable,
    PairwiseInvTable,
};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, mix64, FieldTables, OpCount, Rng64,
};
use crate::invariants::validate_subgroup_security_invariants;
use crate::linalg::{
    reduce_and_solve_mod_r, solve_order_free_z_lattice_crt, FactorBase, LinalgTelemetry,
    LpReduceMode, SignedPlace, ZRelation,
};
use crate::rem_tree::{RemainderClassG2, RemainderTreeOracle};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcArm {
    FrozenR1Cantor2LpIc,
    FrozenR1HarleyVieta2LpIc,
    FrozenR1OddPencilSieve2LpIc,
    LeadR2L1SplitEvenPadeIc,
    LeadR2L2RemainderTreeQuadIc,
    LeadR2L3GrayExteriorVietaIc,
    LeadR2L4BoundedContractIc,
    LeadR2L4OrderFreeCrtIc,
}

impl PureIcArm {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR1Cantor2LpIc => "Frozen-R1-Cantor-2LP-IC",
            Self::FrozenR1HarleyVieta2LpIc => "Frozen-R1-HarleyVieta-2LP-IC",
            Self::FrozenR1OddPencilSieve2LpIc => "Frozen-R1-OddPencilSieve-2LP-IC",
            Self::LeadR2L1SplitEvenPadeIc => "Lead-R2-L1-SplitEvenPade-IC",
            Self::LeadR2L2RemainderTreeQuadIc => "Lead-R2-L2-RemainderTree-Quad1LP-IC",
            Self::LeadR2L3GrayExteriorVietaIc => "Lead-R2-L3-GraySieve-ExteriorVieta-IC",
            Self::LeadR2L4BoundedContractIc => "Lead-R2-L4-BoundedContract-IC",
            Self::LeadR2L4OrderFreeCrtIc => "Lead-R2-L4-OrderFree-CRT-IC",
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct PureIcOutcome {
    pub arm: &'static str,
    pub p: u64,
    pub supplied_r: Option<u64>,
    pub certified_r: Option<u64>,
    pub recovered_d: Option<u64>,
    pub verified: bool,
    pub fb_cols: usize,
    pub fb_over_sqrt_r_x1000: u64,
    pub lp_vertices: usize,
    pub group_steps: u64,
    pub relations: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub matrix_nnz: usize,
    pub max_row_weight: usize,
    pub avg_row_weight_x100: u64,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
}

#[inline]
fn sub_sqrt_fb_budget(p: u64, r_opt: Option<u64>, c_scale: f64, has_reg: bool) -> usize {
    let base = ((p as f64).sqrt() * c_scale).ceil() as usize;
    if let Some(r) = r_opt {
        let cap =
            (((r as f64).sqrt() * 0.45).floor() as usize).saturating_sub(usize::from(has_reg));
        base.min(cap).max(8)
    } else {
        base.max(10)
    }
}

fn record_tel(out: &mut PureIcOutcome, fb: &FactorBase, rels_len: usize, tel: &LinalgTelemetry) {
    out.lp_vertices = fb.total_lp_vertices();
    out.relations = rels_len;
    out.reduced_rows = tel.reduced_rows;
    out.reduced_cols = tel.reduced_cols;
    out.matrix_nnz = tel.nnz;
    out.max_row_weight = tel.max_row_weight;
    out.avg_row_weight_x100 = tel.avg_row_weight_x100;
}

/// Compute cascading 2-core active masks `(fb_mask, lp_mask)` by iteratively peeling
/// all weight-1 columns from `rels` (handling regulator column if present).
fn active_masks_from_rels(
    rels: &[ZRelation],
    num_fb: usize,
    num_lp: usize,
) -> (Vec<bool>, Vec<bool>) {
    let base_cap = num_fb + 1; // +1 for optional regulator column
    let total_v = base_cap + num_lp + 1;
    let mut col_rows: Vec<Vec<u32>> = vec![Vec::new(); total_v];
    let mut wt = vec![0u32; total_v];
    for (ri, rel) in rels.iter().enumerate() {
        for &(c, m) in &rel.base_terms {
            if m != 0 && (c as usize) < base_cap {
                col_rows[c as usize].push(ri as u32);
                wt[c as usize] += 1;
            }
        }
        for &(id, m) in &rel.lp_terms {
            if m != 0 && (id as usize) <= num_lp {
                let idx = base_cap + (id as usize);
                col_rows[idx].push(ri as u32);
                wt[idx] += 1;
            }
        }
    }

    let mut alive = vec![true; rels.len()];
    let mut stack: Vec<usize> = (0..total_v).filter(|&v| wt[v] == 1).collect();
    while let Some(v) = stack.pop() {
        if wt[v] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[v].iter().find(|&&r| alive[r as usize]) else {
            continue;
        };
        alive[ri as usize] = false;
        let rel = &rels[ri as usize];
        for &(c, m) in &rel.base_terms {
            if m != 0 && (c as usize) < base_cap {
                let u = c as usize;
                wt[u] = wt[u].saturating_sub(1);
                if wt[u] == 1 {
                    stack.push(u);
                }
            }
        }
        for &(id, m) in &rel.lp_terms {
            if m != 0 && (id as usize) <= num_lp {
                let u = base_cap + (id as usize);
                wt[u] = wt[u].saturating_sub(1);
                if wt[u] == 1 {
                    stack.push(u);
                }
            }
        }
    }

    let fb_mask: Vec<bool> = (0..num_fb).map(|c| wt[c] >= 2).collect();
    let lp_mask: Vec<bool> = (0..=num_lp).map(|id| wt[base_cap + id] >= 2).collect();
    (fb_mask, lp_mask)
}

/// Coordinate-only Pure-IC HECDLP entrypoint.
pub fn solve_pure_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r_or_none: Option<u64>,
    seed: u64,
    arm: PureIcArm,
) -> PureIcOutcome {
    if arm == PureIcArm::LeadR2L4OrderFreeCrtIc {
        return solve_order_free_arm(curve, d1, d2, seed);
    }
    let Some(r) = r_or_none else {
        return solve_order_free_arm(curve, d1, d2, seed);
    };

    let mut out = PureIcOutcome {
        arm: arm.name(),
        p: curve.p,
        supplied_r: Some(r),
        ..PureIcOutcome::default()
    };

    if validate_subgroup_security_invariants(curve.p, curve.invariants.jacobian_order, r).is_err() {
        return out;
    }

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || !curve.is_valid_divisor(d2, &mut out.setup_ops)
    {
        out.total_ops = out.setup_ops;
        return out;
    }
    if !curve
        .harley_scalar_mul(d1, r, &mut out.setup_ops)
        .is_identity()
        || !curve
            .harley_scalar_mul(d2, r, &mut out.setup_ops)
            .is_identity()
    {
        out.total_ops = out.setup_ops;
        return out;
    }
    out.certified_r = Some(r);
    if d2.is_identity() {
        out.recovered_d = Some(0);
        out.verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }
    if d1 == d2 {
        out.recovered_d = Some(1);
        out.verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }

    match arm {
        PureIcArm::FrozenR1Cantor2LpIc | PureIcArm::FrozenR1HarleyVieta2LpIc => {
            run_divisor_stream_ic(curve, d1, d2, r, seed, arm, &mut out)
        }
        PureIcArm::LeadR2L2RemainderTreeQuadIc => {
            run_remainder_tree_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArm::FrozenR1OddPencilSieve2LpIc => {
            run_frozen_r1_odd_sieve_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArm::LeadR2L1SplitEvenPadeIc => {
            run_r2_l1_split_even_pade_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArm::LeadR2L3GrayExteriorVietaIc | PureIcArm::LeadR2L4BoundedContractIc => {
            let lp_mode = if arm == PureIcArm::LeadR2L4BoundedContractIc {
                LpReduceMode::BoundedContract { d_cap: 3 }
            } else {
                LpReduceMode::SpanningTree
            };
            run_r2_l3_l4_gray_exterior_ic(curve, d1, d2, r, seed, lp_mode, &mut out)
        }
        PureIcArm::LeadR2L4OrderFreeCrtIc => unreachable!(),
    }

    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}

fn r1_pellet_frob_cz_split(
    p: u64,
    d: &DivisorG2,
    tables: &FieldTables,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<(u8, [(u64, u64); 2])> {
    match d.deg {
        0 => None,
        1 => Some((1, [(fneg(p, d.u[0], ops), d.v[0]), (0, 0)])),
        2 => {
            let (u0, u1) = (d.u[0], d.u[1]);
            let b1 = fdbl(p, 1, ops);
            let mut r0 = fmul(p, u0, b1, ops);
            let r1 = fsub(p, fmul(p, u1, b1, ops), u1, ops);
            r0 = fsub(p, fmul(p, r0, b1, ops), fmul(p, r1, u1, ops), ops);
            if r0 == 0 || tables.chi[(p - 1) as usize] * tables.chi[r0 as usize] != 1 {
                return None;
            }
            let pow_mod_u = |shift: u64, exp: u64, ops: &mut OpCount| -> [u64; 2] {
                let mut res = [shift, 1u64];
                let bits = 64 - exp.leading_zeros();
                for i in (0..(bits - 1)).rev() {
                    let a0_sq = fsqr(p, res[0], ops);
                    let a1_sq = fsqr(p, res[1], ops);
                    let cross = fdbl(p, fmul(p, res[0], res[1], ops), ops);
                    res = [
                        fsub(p, a0_sq, fmul(p, a1_sq, u0, ops), ops),
                        fsub(p, cross, fmul(p, a1_sq, u1, ops), ops),
                    ];
                    if ((exp >> i) & 1) == 1 {
                        let tu1 = fmul(p, res[1], u1, ops);
                        let tu0 = fmul(p, res[1], u0, ops);
                        res = if shift == 0 {
                            [fneg(p, tu0, ops), fsub(p, res[0], tu1, ops)]
                        } else {
                            [
                                fsub(p, fmul(p, res[0], shift, ops), tu0, ops),
                                fsub(
                                    p,
                                    fadd(p, res[0], fmul(p, res[1], shift, ops), ops),
                                    tu1,
                                    ops,
                                ),
                            ]
                        };
                    }
                }
                res
            };
            if pow_mod_u(0, p, ops) != [0, 1] {
                return None;
            }
            let half = (p - 1) / 2;
            for _ in 0..64 {
                let shift = rng.gen_range(p);
                let h = pow_mod_u(shift, half, ops);
                if h[1] == 0 {
                    continue;
                }
                let root1 = fneg(
                    p,
                    fmul(p, fsub(p, h[0], 1, ops), finv(p, h[1], ops), ops),
                    ops,
                );
                let rem = fadd(
                    p,
                    fadd(p, fsqr(p, root1, ops), fmul(p, u1, root1, ops), ops),
                    u0,
                    ops,
                );
                if rem == 0 {
                    let root2 = fsub(p, fneg(p, u1, ops), root1, ops);
                    let y1 = fadd(p, fmul(p, d.v[1], root1, ops), d.v[0], ops);
                    let y2 = fadd(p, fmul(p, d.v[1], root2, ops), d.v[0], ops);
                    return Some((2, [(root1, y1), (root2, y2)]));
                }
            }
            None
        }
        _ => None,
    }
}

fn vieta_deg2_split(
    p: u64,
    d: &DivisorG2,
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<(u8, [(u64, u64); 2])> {
    match d.deg {
        0 => None,
        1 => Some((1, [(fneg(p, d.u[0], ops), d.v[0]), (0, 0)])),
        2 => {
            let (u0, u1) = (d.u[0], d.u[1]);
            let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
            let chi = tables.chi[disc as usize];
            if chi < 0 {
                return None;
            }
            let neg_u1 = fneg(p, u1, ops);
            let (r1, r2) = if chi == 0 {
                let r = fmul(p, neg_u1, tables.inv2, ops);
                (r, r)
            } else {
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let r1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                (r1, fsub(p, neg_u1, r1, ops))
            };
            let y1 = fadd(p, fmul(p, d.v[1], r1, ops), d.v[0], ops);
            let y2 = fadd(p, fmul(p, d.v[1], r2, ops), d.v[0], ops);
            Some((2, [(r1, y1), (r2, y2)]))
        }
        _ => None,
    }
}

fn run_divisor_stream_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    arm: PureIcArm,
    out: &mut PureIcOutcome,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 1.8, false);
    let fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let use_harley = arm == PureIcArm::FrozenR1HarleyVieta2LpIc;
    let mut rng = Rng64::new(seed ^ 0x4F2A_91B3_7C55_11E9);

    const DELTAS: usize = 16;
    let mut delta_divs = Vec::with_capacity(DELTAS);
    let mut delta_a = [0i64; DELTAS];
    let mut delta_b = [0i64; DELTAS];
    for j in 0..DELTAS {
        let aj = 1 + rng.gen_range(r - 1);
        let bj = 1 + rng.gen_range(r - 1);
        let dj = if use_harley {
            let da = curve.harley_scalar_mul(d1, aj, &mut out.setup_ops);
            let db = curve.harley_scalar_mul(d2, bj, &mut out.setup_ops);
            curve.harley_add(&da, &db, &mut out.setup_ops)
        } else {
            let da = curve.cantor_scalar_mul(d1, aj, &mut out.setup_ops);
            let db = curve.cantor_scalar_mul(d2, bj, &mut out.setup_ops);
            curve.cantor_add(&da, &db, &mut out.setup_ops)
        };
        if dj.is_identity() {
            delta_divs.push(*d1);
            delta_a[j] = 1;
            delta_b[j] = 0;
        } else {
            delta_divs.push(dj);
            delta_a[j] = aj as i64;
            delta_b[j] = bj as i64;
        }
    }

    let v_tot = fb.num_fb + fb.total_lp_vertices();
    let mut target_rels = ((v_tot * 114) / 100) + 16;
    let max_steps = ((v_tot as u64) * 32).max(4096);
    let mut rels = Vec::with_capacity(target_rels + 64);
    let mut seen = HashSet::with_capacity(target_rels * 2);
    let mut rounds = 0u32;

    if use_harley {
        const W: usize = 32;
        let a0 = (1 + rng.gen_range(r - 1)) as i64;
        let b0 = (1 + rng.gen_range(r - 1)) as i64;
        let s0_a = curve.harley_scalar_mul(d1, a0 as u64, &mut out.setup_ops);
        let s0_b = curve.harley_scalar_mul(d2, b0 as u64, &mut out.setup_ops);
        let s0 = curve.harley_add(&s0_a, &s0_b, &mut out.setup_ops);

        let mut states = vec![s0; W];
        let mut la = vec![a0; W];
        let mut lb = vec![b0; W];
        for k in 1..W {
            states[k] = curve.harley_add(&states[k - 1], &s0, &mut out.setup_ops);
            la[k] = (la[k - 1] + a0) % (r as i64);
            lb[k] = (lb[k - 1] + b0) % (r as i64);
        }

        let mut step_d = vec![DivisorG2::IDENTITY; W];
        while out.group_steps < max_steps && rounds < 6 {
            for k in 0..W {
                let idx = (mix64(states[k].u[0] ^ states[k].v[0] ^ (k as u64)) as usize) & 15;
                step_d[k] = delta_divs[idx];
                la[k] = (la[k] + delta_a[idx]) % (r as i64);
                lb[k] = (lb[k] + delta_b[idx]) % (r as i64);
            }
            curve.harley_batch_add_inplace(&mut states, &step_d, &mut out.rel_ops);
            out.group_steps += W as u64;

            for k in 0..W {
                let st = states[k];
                if st.is_identity() || !seen.insert(st) {
                    let j = (rng.next_u64() as usize) & 15;
                    states[k] = curve.harley_add(&st, &delta_divs[j], &mut out.rel_ops);
                    la[k] = (la[k] + delta_a[j]) % (r as i64);
                    lb[k] = (lb[k] + delta_b[j]) % (r as i64);
                    continue;
                }
                if let Some((cnt, pts)) = vieta_deg2_split(curve.p, &st, &tables, &mut out.rel_ops)
                {
                    let mut pl = [SignedPlace::ZeroTorsion; 2];
                    for i in 0..(cnt as usize) {
                        pl[i] = fb.classify_affine_point(pts[i].0, pts[i].1);
                    }
                    if let Some(rel) = ZRelation::from_signed_places(
                        &fb,
                        &pl[..(cnt as usize)],
                        -lb[k],
                        la[k],
                        2,
                        &mut out.rel_ops,
                    ) {
                        rels.push(rel);
                    }
                }
            }

            if rels.len() >= target_rels {
                let (d_opt, tel) = reduce_and_solve_mod_r(
                    curve,
                    d1,
                    d2,
                    r,
                    &rels,
                    fb.dense_base_cols(),
                    fb.total_lp_vertices(),
                    LpReduceMode::SpanningTree,
                    &mut rng,
                    &mut out.verify_ops,
                );
                out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
                record_tel(out, &fb, rels.len(), &tel);
                if let Some(d_hat) = d_opt {
                    out.recovered_d = Some(d_hat);
                    out.verified = true;
                    return;
                }
                rounds += 1;
                target_rels += (v_tot / 5).max(16);
            }
        }
    } else {
        let mut cur = DivisorG2::IDENTITY;
        let mut ca = 0i64;
        let mut cb = 0i64;
        let seg_cap = ((r as f64).sqrt() as u64 / 2).max(64);
        let mut seg = seg_cap;

        while out.group_steps < max_steps && rounds < 6 {
            if seg >= seg_cap || cur.is_identity() {
                let a0 = 1 + rng.gen_range(r - 1);
                let b0 = 1 + rng.gen_range(r - 1);
                let da = curve.cantor_scalar_mul(d1, a0, &mut out.rel_ops);
                let db = curve.cantor_scalar_mul(d2, b0, &mut out.rel_ops);
                cur = curve.cantor_add(&da, &db, &mut out.rel_ops);
                ca = a0 as i64;
                cb = b0 as i64;
                seg = 0;
            } else {
                let idx = (mix64(cur.u[0] ^ cur.v[0]) as usize) & 15;
                cur = curve.cantor_add(&cur, &delta_divs[idx], &mut out.rel_ops);
                ca = (ca + delta_a[idx]) % (r as i64);
                cb = (cb + delta_b[idx]) % (r as i64);
                seg += 1;
                out.group_steps += 1;
            }
            if cur.is_identity() || !seen.insert(cur) {
                seg = seg_cap;
                continue;
            }
            if let Some((cnt, pts)) =
                r1_pellet_frob_cz_split(curve.p, &cur, &tables, &mut rng, &mut out.rel_ops)
            {
                let mut pl = [SignedPlace::ZeroTorsion; 2];
                for i in 0..(cnt as usize) {
                    pl[i] = fb.classify_affine_point(pts[i].0, pts[i].1);
                }
                if let Some(rel) = ZRelation::from_signed_places(
                    &fb,
                    &pl[..(cnt as usize)],
                    -cb,
                    ca,
                    2,
                    &mut out.rel_ops,
                ) {
                    rels.push(rel);
                }
            }
            if rels.len() >= target_rels {
                let (d_opt, tel) = reduce_and_solve_mod_r(
                    curve,
                    d1,
                    d2,
                    r,
                    &rels,
                    fb.dense_base_cols(),
                    fb.total_lp_vertices(),
                    LpReduceMode::SpanningTree,
                    &mut rng,
                    &mut out.verify_ops,
                );
                out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
                record_tel(out, &fb, rels.len(), &tel);
                if let Some(d_hat) = d_opt {
                    out.recovered_d = Some(d_hat);
                    out.verified = true;
                    return;
                }
                rounds += 1;
                target_rels += (v_tot / 5).max(16);
            }
        }
    }
}

/// Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Smoothness + `Quad-1LP`!
fn run_remainder_tree_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcome,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 1.8, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let oracle = RemainderTreeOracle::new_cold(&fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0x62B2_7202_88AA_CC11);

    const W: usize = 32;
    const DELTAS: usize = 16;
    let mut delta_divs = Vec::with_capacity(DELTAS);
    let mut delta_a = [0i64; DELTAS];
    let mut delta_b = [0i64; DELTAS];
    for j in 0..DELTAS {
        let aj = 1 + rng.gen_range(r - 1);
        let bj = 1 + rng.gen_range(r - 1);
        let da = curve.harley_scalar_mul(d1, aj, &mut out.setup_ops);
        let db = curve.harley_scalar_mul(d2, bj, &mut out.setup_ops);
        let dj = curve.harley_add(&da, &db, &mut out.setup_ops);
        if dj.is_identity() {
            delta_divs.push(*d1);
            delta_a[j] = 1;
            delta_b[j] = 0;
        } else {
            delta_divs.push(dj);
            delta_a[j] = aj as i64;
            delta_b[j] = bj as i64;
        }
    }

    let a0 = (1 + rng.gen_range(r - 1)) as i64;
    let b0 = (1 + rng.gen_range(r - 1)) as i64;
    let s0_a = curve.harley_scalar_mul(d1, a0 as u64, &mut out.setup_ops);
    let s0_b = curve.harley_scalar_mul(d2, b0 as u64, &mut out.setup_ops);
    let s0 = curve.harley_add(&s0_a, &s0_b, &mut out.setup_ops);

    let mut states = vec![s0; W];
    let mut la = vec![a0; W];
    let mut lb = vec![b0; W];
    for k in 1..W {
        states[k] = curve.harley_add(&states[k - 1], &s0, &mut out.setup_ops);
        la[k] = (la[k - 1] + a0) % (r as i64);
        lb[k] = (lb[k - 1] + b0) % (r as i64);
    }

    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let mut target_rels = ((deg1_tot * 116) / 100) + 18;
    let max_steps = ((deg1_tot as u64) * 48).max(4096);
    let mut rels = Vec::with_capacity(target_rels * 2 + 64);
    let mut deg1_rels = 0usize;
    let mut seen = HashSet::with_capacity(target_rels * 3);
    let mut step_d = vec![DivisorG2::IDENTITY; W];
    let mut rounds = 0u32;

    while out.group_steps < max_steps && rounds < 8 {
        for k in 0..W {
            let idx = (mix64(states[k].u[0] ^ states[k].v[0] ^ (k as u64)) as usize) & 15;
            step_d[k] = delta_divs[idx];
            la[k] = (la[k] + delta_a[idx]) % (r as i64);
            lb[k] = (lb[k] + delta_b[idx]) % (r as i64);
        }
        curve.harley_batch_add_inplace(&mut states, &step_d, &mut out.rel_ops);
        out.group_steps += W as u64;

        let classes = oracle.classify_batch(&states, &fb, &tables, &mut out.rel_ops);
        for k in 0..W {
            let st = states[k];
            if st.is_identity() || !seen.insert(st) {
                let j = (rng.next_u64() as usize) & 15;
                states[k] = curve.harley_add(&st, &delta_divs[j], &mut out.rel_ops);
                la[k] = (la[k] + delta_a[j]) % (r as i64);
                lb[k] = (lb[k] + delta_b[j]) % (r as i64);
                continue;
            }
            if let Some(ref cls) = classes[k] {
                let is_quad = matches!(cls, RemainderClassG2::QuadOneLp { .. });
                if let Some(rel) = RemainderTreeOracle::class_to_relation(
                    cls,
                    &mut fb,
                    &tables,
                    la[k],
                    lb[k],
                    true,
                    2,
                    &mut out.rel_ops,
                ) {
                    if !is_quad {
                        deg1_rels += 1;
                    }
                    rels.push(rel);
                }
            }
        }

        if deg1_rels >= target_rels {
            let (d_opt, tel) = reduce_and_solve_mod_r(
                curve,
                d1,
                d2,
                r,
                &rels,
                fb.dense_base_cols(),
                fb.total_lp_vertices(),
                LpReduceMode::BoundedContract { d_cap: 3 },
                &mut rng,
                &mut out.verify_ops,
            );
            out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
            record_tel(out, &fb, rels.len(), &tel);
            if let Some(d_hat) = d_opt {
                out.recovered_d = Some(d_hat);
                out.verified = true;
                return;
            }
            rounds += 1;
            target_rels += (deg1_tot / 3).max(32);
        }
    }
}

/// Frozen Round-1 Odd-Model Nagao Cubic-Residual Pencil Sieve (`R_t = (f_5 - (v + t u)^2)/u`).
fn run_frozen_r1_odd_sieve_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcome,
) {
    let p = curve.p;
    let tables = FieldTables::new_counted(p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(p, Some(r), 2.4, false);
    let fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let mut rng = Rng64::new(seed ^ 0x3141_5926_5358_9793);
    let v_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((v_tot * 108) / 100) + 18;
    let mut bucket = BucketSieveTable::new(p);

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 20);
        let mut rels: Vec<ZRelation> = Vec::with_capacity(target_rels + 16);
        let nb = fb.fb_points.len();

        let mut fams = 0u64;
        while rels.len() < target_rels && fams < 20_000 {
            let i = rng.gen_range(nb as u64) as usize;
            let mut j = rng.gen_range((nb - 1) as u64) as usize;
            if j >= i {
                j += 1;
            }
            let (xa, ya_c) = fb.fb_points[i];
            let (xb, yb_c) = fb.fb_points[j];
            let sa = if (rng.next_u64() & 1) == 0 { 1i32 } else { -1 };
            let sb = if (rng.next_u64() & 1) == 0 { 1i32 } else { -1 };
            let ya = if sa > 0 {
                ya_c
            } else {
                fneg(p, ya_c, &mut out.rel_ops)
            };
            let yb = if sb > 0 {
                yb_c
            } else {
                fneg(p, yb_c, &mut out.rel_ops)
            };

            let u1 = fneg(p, fadd(p, xa, xb, &mut out.rel_ops), &mut out.rel_ops);
            let u0 = fmul(p, xa, xb, &mut out.rel_ops);
            let inv_dx = finv(p, fsub(p, xa, xb, &mut out.rel_ops), &mut out.rel_ops);
            let v1 = fmul(
                p,
                fsub(p, ya, yb, &mut out.rel_ops),
                inv_dx,
                &mut out.rel_ops,
            );
            let v0 = fsub(p, ya, fmul(p, v1, xa, &mut out.rel_ops), &mut out.rel_ops);
            let q2 = fsub(p, curve.f[4], u1, &mut out.rel_ops);
            let q1 = fsub(
                p,
                fsub(p, curve.f[3], u0, &mut out.rel_ops),
                fmul(p, u1, q2, &mut out.rel_ops),
                &mut out.rel_ops,
            );

            fams += 1;
            let gen_pl = [
                SignedPlace::Base {
                    col: i as u32,
                    mult: sa,
                },
                SignedPlace::Base {
                    col: j as u32,
                    mult: sb,
                },
            ];
            sieve_odd_cubic_once(
                p,
                u0,
                u1,
                v0,
                v1,
                q2,
                q1,
                &gen_pl,
                &fb.fb_points,
                0,
                0,
                &fb,
                &tables,
                2,
                &mut bucket,
                &mut rels,
                target_rels + 8,
                &mut out.rel_ops,
            );
        }

        let (active_fb, _) = active_masks_from_rels(&rels, fb.num_fb, fb.total_lp_vertices());
        let bridge_pts: Vec<(u64, u64)> = fb
            .fb_points
            .iter()
            .enumerate()
            .filter_map(|(c, &pt)| active_fb[c].then_some(pt))
            .collect();
        let b_pts = if bridge_pts.len() >= 4 {
            &bridge_pts
        } else {
            &fb.fb_points
        };

        let mut gen_ok = 0usize;
        let mut cur_g = *d1;
        for alpha in 1..=4096i64 {
            if gen_ok >= 2 {
                break;
            }
            let before = rels.len();
            sieve_divisor_1d_bridge(
                curve,
                &cur_g,
                b_pts,
                &fb,
                &tables,
                0,
                -alpha,
                &mut bucket,
                &mut rels,
                &mut out.rel_ops,
            );
            if rels.len() > before {
                gen_ok += 1;
            }
            cur_g = curve.harley_add(&cur_g, d1, &mut out.rel_ops);
            out.group_steps += 1;
        }

        let mut tgt_ok = 0usize;
        let mut cur_t = *d2;
        for beta in 0..=4096i64 {
            if tgt_ok >= 2 {
                break;
            }
            let before = rels.len();
            sieve_divisor_1d_bridge(
                curve,
                &cur_t,
                b_pts,
                &fb,
                &tables,
                1,
                -beta,
                &mut bucket,
                &mut rels,
                &mut out.rel_ops,
            );
            if rels.len() > before {
                tgt_ok += 1;
            }
            cur_t = curve.harley_add(&cur_t, d1, &mut out.rel_ops);
            out.group_steps += 1;
        }

        let (d_opt, tel) = reduce_and_solve_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            LpReduceMode::SpanningTree,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn sieve_divisor_1d_bridge(
    curve: &CurveG2,
    div: &DivisorG2,
    sieve_pts: &[(u64, u64)],
    fb: &FactorBase,
    tables: &FieldTables,
    t_mult: i64,
    rhs_mult: i64,
    bucket: &mut BucketSieveTable,
    out_rels: &mut Vec<ZRelation>,
    ops: &mut OpCount,
) {
    let p = curve.p;
    if div.deg == 1 {
        let x = fneg(p, div.u[0], ops);
        let pl = fb.classify_affine_point(x, div.v[0]);
        if matches!(pl, SignedPlace::Base { .. }) {
            // div == P => P - div == 0 => X_col - t_mult*d == -rhs_mult!
            if let Some(rel) = ZRelation::from_signed_places(fb, &[pl], -t_mult, -rhs_mult, 0, ops)
            {
                out_rels.push(rel);
            }
        }
        return;
    }
    if div.deg != 2 {
        return;
    }
    let (u0, u1) = (div.u[0], div.u[1]);
    let (v0, v1) = (div.v[0], div.v[1]);
    let q2 = fsub(p, curve.f[4], u1, ops);
    let q1 = fsub(p, fsub(p, curve.f[3], u0, ops), fmul(p, u1, q2, ops), ops);
    let cap = out_rels.len() + 1;
    sieve_odd_cubic_once(
        p,
        u0,
        u1,
        v0,
        v1,
        q2,
        q1,
        &[],
        sieve_pts,
        t_mult,
        rhs_mult,
        fb,
        tables,
        0,
        bucket,
        out_rels,
        cap,
        ops,
    );
}

#[allow(clippy::too_many_arguments)]
fn sieve_odd_cubic_once(
    p: u64,
    u0: u64,
    u1: u64,
    v0: u64,
    v1: u64,
    q2: u64,
    q1: u64,
    gen_places: &[SignedPlace],
    sieve_pts: &[(u64, u64)],
    t_mult: i64,
    rhs_mult: i64,
    fb: &FactorBase,
    tables: &FieldTables,
    max_lp: usize,
    bucket: &mut BucketSieveTable,
    out_rels: &mut Vec<ZRelation>,
    cap_len: usize,
    ops: &mut OpCount,
) {
    let thr = (3 - max_lp) as u8;
    bucket.clear();
    let nb = sieve_pts.len();
    let mut act_pts = Vec::with_capacity(nb);
    let mut u_vals = Vec::with_capacity(nb);
    let mut v_vals = Vec::with_capacity(nb);
    for &(x, y) in sieve_pts {
        let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
        if ux == 0 {
            continue;
        }
        let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
        act_pts.push((x, y));
        u_vals.push(ux);
        v_vals.push(vx);
    }
    let mut u_invs = vec![0u64; u_vals.len()];
    batch_inv(p, &u_vals, &mut u_invs, ops);

    let mut cands = Vec::new();
    for i in 0..act_pts.len() {
        let (x, y) = act_pts[i];
        let ui = u_invs[i];
        let vx = v_vals[i];
        let tp = fmul(p, fsub(p, y, vx, ops), ui, ops);
        let tm = fneg(p, fmul(p, fadd(p, y, vx, ops), ui, ops), ops);
        bucket.push_hit(tp, x, y, thr, &mut cands, ops);
        if tm != tp {
            bucket.push_hit(tm, x, p - y, thr, &mut cands, ops);
        }
    }

    let mut hit_buf = Vec::with_capacity(4);
    for &t_u32 in &cands {
        if out_rels.len() >= cap_len {
            break;
        }
        let t = t_u32 as u64;
        let nh = bucket.count_at(t);
        if nh > 3 {
            continue;
        }
        let nl = 3 - nh;
        bucket.collect_hits_at(t, &mut hit_buf);

        let mut places = Vec::with_capacity(gen_places.len() + 3);
        places.extend_from_slice(gen_places);
        for &(hx, hy) in &hit_buf {
            places.push(fb.classify_affine_point(hx, hy));
        }

        let eval_vt = |x: u64, ops: &mut OpCount| -> u64 {
            let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
            let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
            fadd(p, vx, fmul(p, t, ux, ops), ops)
        };

        if nl == 1 {
            let t_sq = fsqr(p, t, ops);
            let e1 = fsub(p, t_sq, q2, ops);
            let r3 = fsub(p, e1, fadd(p, hit_buf[0].0, hit_buf[1].0, ops), ops);
            let y3 = eval_vt(r3, ops);
            places.push(fb.classify_affine_point(r3, y3));
        } else if nl == 2 {
            let t_sq = fsqr(p, t, ops);
            let e1 = fsub(p, t_sq, q2, ops);
            let s = fsub(p, e1, hit_buf[0].0, ops);
            let two_t_v1 = fdbl(p, fmul(p, t, v1, ops), ops);
            let t2_u1 = fmul(p, t_sq, u1, ops);
            let e2 = fsub(p, fsub(p, q1, two_t_v1, ops), t2_u1, ops);
            let p23 = fsub(p, e2, fmul(p, hit_buf[0].0, s, ops), ops);
            let disc = fsub(p, fsqr(p, s, ops), fdbl(p, fdbl(p, p23, ops), ops), ops);
            let chi = tables.chi[disc as usize];
            if chi < 0 {
                continue;
            }
            let (r2, r3) = if chi == 0 {
                let root = fmul(p, s, tables.inv2, ops);
                (root, root)
            } else {
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let r2 = fmul(p, fadd(p, s, sd, ops), tables.inv2, ops);
                (r2, fsub(p, s, r2, ops))
            };
            let y2 = eval_vt(r2, ops);
            let y3 = eval_vt(r3, ops);
            places.push(fb.classify_affine_point(r2, y2));
            places.push(fb.classify_affine_point(r3, y3));
        }

        if let Some(rel) = ZRelation::from_signed_places(fb, &places, t_mult, rhs_mult, max_lp, ops)
        {
            out_rels.push(rel);
        }
    }
}

/// Lead R2-L1: Balanced Split Even-Model (`Y^2 = F_6(X)`) Degree-2 Padé Residual Norm Solver!
fn run_r2_l1_split_even_pade_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcome,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let Ok(even_model) = SplitEvenModelG2::from_odd_curve(curve, &tables, &mut out.setup_ops)
    else {
        return;
    };
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, true);
    let fb = FactorBase::new(
        curve,
        max_fb,
        Some((even_model.x0, even_model.y0)),
        &tables,
        &mut out.setup_ops,
    );
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.dense_base_cols();
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0xE7E2_9AD1_0001_2026);
    let v_tot = fb.dense_base_cols() + fb.total_lp_vertices();
    let base_target = ((v_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 24);
        let mut rels = even_model.collect_even_pade_relations(
            &fb,
            &tables,
            2,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            active_masks_from_rels(&rels, fb.num_fb, fb.total_lp_vertices());

        // Try R2-L1 Half-GCD / Padé degree-2 splitting on [alpha] d1 (`alpha in 1..=8`) and
        // `d2 + [beta] d1` (`beta in 0..=8`), checking 2-core admissibility of FB + regulator + LP columns:
        let reg_col_opt = fb.regulator_col();
        let rel_admissible = |rel: &ZRelation| -> bool {
            let base_ok = rel.base_terms.iter().all(|&(c, _)| {
                Some(c) == reg_col_opt || active_fb.get(c as usize).copied().unwrap_or(false)
            });
            let lp_ok = rel
                .lp_terms
                .iter()
                .all(|&(id, _)| active_lp.get(id as usize).copied().unwrap_or(false));
            base_ok && lp_ok
        };

        let mut gen_rows = Vec::new();
        let mut cur_g = *d1;
        for alpha in 1..=8i64 {
            if let Some(rel_g) = even_model.pade_split_divisor_deg2(
                &cur_g,
                &fb,
                &tables,
                0,
                -alpha,
                2,
                &mut out.rel_ops,
            ) {
                if rel_admissible(&rel_g) {
                    gen_rows.push(rel_g);
                    if gen_rows.len() >= 2 {
                        break;
                    }
                }
            }
            if alpha < 8 {
                cur_g = curve.harley_add(&cur_g, d1, &mut out.rel_ops);
                out.group_steps += 1;
            }
        }
        if gen_rows.len() < 2 {
            let need = 2 - gen_rows.len();
            gen_rows.extend(decompose_divisor_exterior_vieta_cubic(
                curve,
                d1,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                0,
                -1,
                need,
                &mut out.rel_ops,
            ));
        }

        let mut tgt_rows = Vec::new();
        let mut cur_t = *d2;
        for beta in 0..=8i64 {
            if let Some(rel_t) = even_model.pade_split_divisor_deg2(
                &cur_t,
                &fb,
                &tables,
                1,
                -beta,
                2,
                &mut out.rel_ops,
            ) {
                if rel_admissible(&rel_t) {
                    tgt_rows.push(rel_t);
                    if tgt_rows.len() >= 2 {
                        break;
                    }
                }
            }
            if beta < 8 {
                cur_t = curve.harley_add(&cur_t, d1, &mut out.rel_ops);
                out.group_steps += 1;
            }
        }
        if tgt_rows.len() < 2 {
            let need = 2 - tgt_rows.len();
            tgt_rows.extend(decompose_divisor_exterior_vieta_cubic(
                curve,
                d2,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                1,
                0,
                need,
                &mut out.rel_ops,
            ));
        }

        rels.extend(gen_rows);
        rels.extend(tgt_rows);

        let (d_opt, tel) = reduce_and_solve_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            LpReduceMode::BoundedContract { d_cap: 3 },
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

/// Lead R2-L3 & R2-L4a: Gray-Window `2 fmul`/pt Sieve + Zero-Walk Exterior-Vieta Cubic Descent!
fn run_r2_l3_l4_gray_exterior_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    lp_mode: LpReduceMode,
    out: &mut PureIcOutcome,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0xC3A9_F00D_7711_5533);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 24);
        let (mut rels, _fams) = collect_gray_window_sieve_relations(
            curve,
            &mut fb,
            &pair_inv,
            &tables,
            2,
            false,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            active_masks_from_rels(&rels, fb.num_fb, fb.total_lp_vertices());

        // Zero-walk Exterior-Vieta cubic decomposition of `d1` and `d2`:
        let mut gen_rows = decompose_divisor_exterior_vieta_cubic(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            0,
            -1,
            2,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() {
            let d1_2 = curve.harley_double(d1, &mut out.rel_ops);
            out.group_steps += 1;
            gen_rows = decompose_divisor_exterior_vieta_cubic(
                curve,
                &d1_2,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                0,
                -2,
                2,
                &mut out.rel_ops,
            );
        }

        let mut tgt_rows = decompose_divisor_exterior_vieta_cubic(
            curve,
            d2,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            1,
            0,
            2,
            &mut out.rel_ops,
        );
        if tgt_rows.is_empty() {
            let d2_p = curve.harley_add(d2, d1, &mut out.rel_ops);
            out.group_steps += 1;
            tgt_rows = decompose_divisor_exterior_vieta_cubic(
                curve,
                &d2_p,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                1,
                -1,
                2,
                &mut out.rel_ops,
            );
        }

        rels.extend(gen_rows);
        rels.extend(tgt_rows);

        let (d_opt, tel) = reduce_and_solve_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            lp_mode,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

/// Lead R2-L4b: Order-Free HECDLP (`r_or_none == None`), recovering `ord(d1)` and `log_{d1}(d2)`
/// purely via unimodular `Z`-contraction + Multi-Prime CRT Sparse Wiedemann!
pub fn solve_order_free_arm(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    seed: u64,
) -> PureIcOutcome {
    let mut out = PureIcOutcome {
        arm: PureIcArm::LeadR2L4OrderFreeCrtIc.name(),
        p: curve.p,
        supplied_r: None,
        ..PureIcOutcome::default()
    };

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || !curve.is_valid_divisor(d2, &mut out.setup_ops)
    {
        out.total_ops = out.setup_ops;
        return out;
    }
    if d2.is_identity() {
        out.recovered_d = Some(0);
        out.verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }
    if d1 == d2 {
        out.recovered_d = Some(1);
        out.verified = true;
        out.total_ops = out.setup_ops;
        return out;
    }

    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, None, 1.85, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    out.fb_cols = fb.num_fb;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut rng = Rng64::new(seed ^ 0x0ADE_AFEE_2026_1208);

    // Collect `0LP..2LP` Gray-Window homogeneous Z-relations so the 2-core is dense and
    // Markowitz unimodular contraction over Z contracts cleanly down to a tiny core:
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    for attempt in 0..4usize {
        let target_rels = ((deg1_tot * 116) / 100) + 22 + attempt * (fb.num_fb / 2 + 28);
        let (mut rels, _) = collect_gray_window_sieve_relations(
            curve,
            &mut fb,
            &pair_inv,
            &tables,
            2,
            false,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            active_masks_from_rels(&rels, fb.num_fb, fb.total_lp_vertices());

        let mut gen_rows = decompose_divisor_exterior_vieta_cubic(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            0,
            -1,
            2,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() {
            let d1_2 = curve.harley_double(d1, &mut out.rel_ops);
            out.group_steps += 1;
            gen_rows = decompose_divisor_exterior_vieta_cubic(
                curve,
                &d1_2,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                0,
                -2,
                2,
                &mut out.rel_ops,
            );
        }

        let mut tgt_rows = decompose_divisor_exterior_vieta_cubic(
            curve,
            d2,
            &fb,
            &active_fb,
            &active_lp,
            &pair_inv,
            &tables,
            1,
            0,
            2,
            &mut out.rel_ops,
        );
        if tgt_rows.is_empty() {
            let d2_p = curve.harley_add(d2, d1, &mut out.rel_ops);
            out.group_steps += 1;
            tgt_rows = decompose_divisor_exterior_vieta_cubic(
                curve,
                &d2_p,
                &fb,
                &active_fb,
                &active_lp,
                &pair_inv,
                &tables,
                1,
                -1,
                2,
                &mut out.rel_ops,
            );
        }
        if gen_rows.is_empty() || tgt_rows.is_empty() {
            continue;
        }

        rels.extend(gen_rows);
        rels.extend(tgt_rows);

        if let Some((d_hat, r_hat, tel)) = solve_order_free_z_lattice_crt(
            curve,
            d1,
            d2,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            &mut rng,
            &mut out.la_ops,
            &mut out.verify_ops,
        ) {
            let ratio = fb.assert_sub_sqrt_bound(r_hat);
            out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;
            out.certified_r = Some(r_hat);
            out.recovered_d = Some(d_hat);
            out.verified = true;
            record_tel(&mut out, &fb, rels.len(), &tel);
            break;
        }
    }

    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}
