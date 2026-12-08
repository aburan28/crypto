//! Unified coordinate-only HECDLP solver suite on `Jac(C_2)(F_p)` covering:
//! - `Baseline-Rho` (Negation-2 & Automorphism-10 Distinguished-Point Pollard rho)
//! - `Baseline-IC-Full` (Cantor + Pellet + `x^p mod u` + CZ + Full FB + Wiedemann)
//! - `Baseline-IC-2LP-Tree` (Cantor + Pellet + `x^p mod u` + CZ + Spanning-Tree 2LP)
//! - `Lead G2-L1` (Zero-Frobenius Quadratic Vieta Discriminant Point Splitting)
//! - `Lead G2-L2` (Explicit Affine Harley Addition + `W=32` Montgomery Batch Walk)
//! - `Lead G2-L3` (Nagao Cubic-Residual Function Pencil Sieve + 2-Row Bridge)
//! - `Lead G2-L4` (Implicit 2-Core `[A_FB | B_LP]` Wiedemann & `zeta_5` 5x Folded FB)

use std::collections::HashSet;

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{fadd, fneg, mix64, FieldTables, OpCount, Rng64};
use crate::linalg::{
    peel_columns, reduce_and_solve_verified, reduce_implicit_2core, reduce_spanning_tree,
    FactorBase, LinalgTelemetry, LpElimMode, PlaceClass, RawRelation,
};
use crate::rho::solve_pollard_rho;
use crate::sieve::collect_nagao_sieve_relations;
use crate::split::{split_divisor_baseline, split_divisor_vieta_table, SplitPoints};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverArm {
    BaselineRhoNeg2,
    BaselineRhoAuto10,
    BaselineIcFull,
    BaselineIc2LpTree,
    LeadG2L1VietaFull,
    LeadG2L2HarleyBatchFull,
    LeadG2L3NagaoSieve0Lp,
    LeadG2L3NagaoSieve2LpTree,
    LeadG2L4NagaoSieve2Lp2Core,
    LeadG2L4Walk2Lp2Core,
    LeadG2L4Zeta5HarleyVieta,
    LeadG2L4Zeta5NagaoSieve,
}

impl SolverArm {
    pub const fn name(self) -> &'static str {
        match self {
            Self::BaselineRhoNeg2 => "Baseline-Rho-Neg2",
            Self::BaselineRhoAuto10 => "Baseline-Rho-Auto10",
            Self::BaselineIcFull => "Baseline-IC-Full",
            Self::BaselineIc2LpTree => "Baseline-IC-2LP-Tree",
            Self::LeadG2L1VietaFull => "Lead-G2-L1-Vieta-Full",
            Self::LeadG2L2HarleyBatchFull => "Lead-G2-L2-HarleyBatch32-Full",
            Self::LeadG2L3NagaoSieve0Lp => "Lead-G2-L3-NagaoSieve-0LP",
            Self::LeadG2L3NagaoSieve2LpTree => "Lead-G2-L3-NagaoSieve-2LP-Tree",
            Self::LeadG2L4NagaoSieve2Lp2Core => "Lead-G2-L4-NagaoSieve-2LP-Implicit2Core",
            Self::LeadG2L4Walk2Lp2Core => "Lead-G2-L4-Walk-2LP-Implicit2Core",
            Self::LeadG2L4Zeta5HarleyVieta => "Lead-G2-L4-Zeta5-HarleyBatch-Vieta",
            Self::LeadG2L4Zeta5NagaoSieve => "Lead-G2-L4-Zeta5-NagaoSieve",
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct SolveOutcome {
    pub arm: &'static str,
    pub p: u64,
    pub r: u64,
    pub recovered: Option<u64>,
    pub verified: bool,
    pub fb_cols: usize,
    pub lp_cols: usize,
    pub walk_steps: u64,
    pub splits_or_families: u64,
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
fn div_hash_index(d: &DivisorG2) -> usize {
    let mut h = d.deg as u64;
    h = mix64(h ^ d.u[0]);
    h = mix64(h ^ d.u[1]);
    h = mix64(h ^ d.v[0]);
    (mix64(h ^ d.v[1]) as usize) & 15
}

fn split_to_relation(
    fb: &FactorBase,
    sp: &SplitPoints,
    a_scalar: u64,
    b_scalar: u64,
    max_lp: usize,
    ops: &mut OpCount,
) -> Option<RawRelation> {
    let mut places = [PlaceClass::ZeroLog; 2];
    let n = sp.count as usize;
    for i in 0..n {
        let (x, y) = sp.pts[i];
        places[i] = fb.classify_point(x, y, ops);
    }
    // sum P_i == [a] d1 + [b] d2 => sum X_i + (-b)*d == a (mod r)
    let t_coeff = fneg(fb.r, b_scalar, ops);
    RawRelation::from_classified(fb.r, &places[..n], t_coeff, a_scalar, max_lp, ops)
}

/// Top-level coordinate-only HECDLP entrypoint.
///
/// Takes ONLY `(curve, d1, d2, r, seed, arm)` — ZERO access to any planted scalar `d` —
/// and verifies `[d_hat] d1 == d2` on `Jac(C_2)(F_p)` before returning `Some(d_hat)`.
pub fn solve_hecdlp(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    arm: SolverArm,
) -> SolveOutcome {
    match arm {
        SolverArm::BaselineRhoNeg2 | SolverArm::BaselineRhoAuto10 => {
            let use_z5 = arm == SolverArm::BaselineRhoAuto10;
            let rho = solve_pollard_rho(curve, d1, d2, r, seed, use_z5);
            let total = rho.total_ops();
            SolveOutcome {
                arm: arm.name(),
                p: curve.p,
                r,
                recovered: rho.recovered,
                verified: rho.recovered.is_some(),
                fb_cols: 0,
                lp_cols: 0,
                walk_steps: rho.steps,
                splits_or_families: rho.dp_stored as u64,
                relations: 0,
                reduced_rows: 0,
                reduced_cols: 0,
                matrix_nnz: 0,
                max_row_weight: 0,
                avg_row_weight_x100: 0,
                setup_ops: rho.setup_ops,
                rel_ops: rho.walk_ops,
                la_ops: OpCount::ZERO,
                verify_ops: rho.verify_ops,
                total_ops: total,
            }
        }
        SolverArm::LeadG2L3NagaoSieve0Lp
        | SolverArm::LeadG2L3NagaoSieve2LpTree
        | SolverArm::LeadG2L4NagaoSieve2Lp2Core
        | SolverArm::LeadG2L4Zeta5NagaoSieve => solve_ic_sieve(curve, d1, d2, r, seed, arm),
        _ => solve_ic_walk(curve, d1, d2, r, seed, arm),
    }
}

fn validate_subgroup_inputs(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    use_harley: bool,
    setup_ops: &mut OpCount,
    verify_ops: &mut OpCount,
) -> Result<Option<u64>, ()> {
    if r < 2 || d1.is_identity() {
        return Err(());
    }
    if !curve.is_valid_divisor(d1, setup_ops) || !curve.is_valid_divisor(d2, setup_ops) {
        return Err(());
    }
    let check_r1 = if use_harley {
        curve.harley_scalar_mul(d1, r, setup_ops)
    } else {
        curve.cantor_scalar_mul(d1, r, setup_ops)
    };
    let check_r2 = if use_harley {
        curve.harley_scalar_mul(d2, r, setup_ops)
    } else {
        curve.cantor_scalar_mul(d2, r, setup_ops)
    };
    if !check_r1.is_identity() || !check_r2.is_identity() {
        return Err(());
    }
    if d2.is_identity() {
        return Ok(Some(0));
    }
    if d1 == d2 {
        let chk = if use_harley {
            curve.harley_scalar_mul(d1, 1, verify_ops)
        } else {
            curve.cantor_scalar_mul(d1, 1, verify_ops)
        };
        if &chk == d2 {
            return Ok(Some(1));
        }
        return Err(());
    }
    Ok(None)
}

fn solve_ic_walk(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    arm: SolverArm,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: arm.name(),
        p: curve.p,
        r,
        ..SolveOutcome::default()
    };

    let use_harley = matches!(
        arm,
        SolverArm::LeadG2L2HarleyBatchFull
            | SolverArm::LeadG2L4Walk2Lp2Core
            | SolverArm::LeadG2L4Zeta5HarleyVieta
    );
    let use_vieta = !matches!(
        arm,
        SolverArm::BaselineIcFull | SolverArm::BaselineIc2LpTree
    );
    let use_zeta5 = arm == SolverArm::LeadG2L4Zeta5HarleyVieta;
    let is_2lp = matches!(
        arm,
        SolverArm::BaselineIc2LpTree | SolverArm::LeadG2L4Walk2Lp2Core
    );
    let lp_mode = if arm == SolverArm::BaselineIc2LpTree {
        LpElimMode::SpanningTree
    } else {
        LpElimMode::Implicit2Core
    };

    match validate_subgroup_inputs(
        curve,
        d1,
        d2,
        r,
        use_harley,
        &mut out.setup_ops,
        &mut out.verify_ops,
    ) {
        Err(()) => {
            out.total_ops = out.setup_ops + out.verify_ops;
            return out;
        }
        Ok(Some(triv)) => {
            out.recovered = Some(triv);
            out.verified = true;
            out.total_ops = out.setup_ops + out.verify_ops;
            return out;
        }
        Ok(None) => {}
    }

    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = if is_2lp {
        (((curve.p as f64).sqrt() * 1.8).ceil() as usize).max(10)
    } else {
        usize::MAX
    };

    let fb = if use_zeta5 {
        match FactorBase::new_zeta5_folded(curve, d1, r, max_fb, &tables, &mut out.setup_ops) {
            Ok(fb) => fb,
            Err(_) => {
                out.total_ops = out.setup_ops;
                return out;
            }
        }
    } else {
        FactorBase::new_standard(curve, r, max_fb, &tables, &mut out.setup_ops)
    };
    out.fb_cols = fb.num_fb;
    out.lp_cols = fb.num_lp;
    let max_lp = if is_2lp { 2 } else { 0 };

    let mut rng = Rng64::new(seed ^ 0xA5A5_5A5A_C3C3_3C3C);
    const JUMPS: usize = 16;
    let mut jump_divs = Vec::with_capacity(JUMPS);
    let mut jump_a = [0u64; JUMPS];
    let mut jump_b = [0u64; JUMPS];
    for j in 0..JUMPS {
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
            jump_divs.push(*d1);
            jump_a[j] = 1;
            jump_b[j] = 0;
        } else {
            jump_divs.push(dj);
            jump_a[j] = aj;
            jump_b[j] = bj;
        }
    }

    let v_total = fb.num_fb + fb.num_lp;
    let mut next_solve_target = ((v_total * 112) / 100) + 14;
    let max_trials = ((v_total as u64) * 36).max(4096);

    let mut rels: Vec<RawRelation> = Vec::with_capacity(next_solve_target + 64);
    let mut seen_divs: HashSet<DivisorG2> = HashSet::with_capacity(next_solve_target * 2);
    let mut last_tel = LinalgTelemetry::default();
    let mut solve_rounds = 0u32;

    if use_harley {
        // Lead G2-L2: W = 32 parallel walk lanes with Montgomery batch inversion!
        const W: usize = 32;
        let a0 = 1 + rng.gen_range(r - 1);
        let b0 = 1 + rng.gen_range(r - 1);
        let s0_a = curve.harley_scalar_mul(d1, a0, &mut out.setup_ops);
        let s0_b = curve.harley_scalar_mul(d2, b0, &mut out.setup_ops);
        let s0 = curve.harley_add(&s0_a, &s0_b, &mut out.setup_ops);

        let mut states = vec![s0; W];
        let mut lane_a = vec![a0; W];
        let mut lane_b = vec![b0; W];
        for lane in 1..W {
            states[lane] = curve.harley_add(&states[lane - 1], &s0, &mut out.setup_ops);
            lane_a[lane] = fadd(r, lane_a[lane - 1], a0, &mut out.setup_ops);
            lane_b[lane] = fadd(r, lane_b[lane - 1], b0, &mut out.setup_ops);
        }

        let mut step_jumps = vec![DivisorG2::IDENTITY; W];
        while out.walk_steps < max_trials && solve_rounds < 8 {
            for lane in 0..W {
                let idx = div_hash_index(&states[lane]);
                step_jumps[lane] = jump_divs[idx];
                lane_a[lane] = fadd(r, lane_a[lane], jump_a[idx], &mut out.rel_ops);
                lane_b[lane] = fadd(r, lane_b[lane], jump_b[idx], &mut out.rel_ops);
            }
            curve.harley_batch_add_inplace(&mut states, &step_jumps, &mut out.rel_ops);
            out.walk_steps += W as u64;

            for lane in 0..W {
                let st = states[lane];
                if st.is_identity() || !seen_divs.insert(st) {
                    // Refresh collided lane cheaply using jump offset.
                    let j = (rng.next_u64() as usize) & 15;
                    states[lane] = curve.harley_add(&st, &jump_divs[j], &mut out.rel_ops);
                    lane_a[lane] = fadd(r, lane_a[lane], jump_a[j], &mut out.rel_ops);
                    lane_b[lane] = fadd(r, lane_b[lane], jump_b[j], &mut out.rel_ops);
                    continue;
                }
                if let Some(sp) =
                    split_divisor_vieta_table(curve.p, &st, &tables, true, &mut out.rel_ops)
                {
                    out.splits_or_families += 1;
                    if let Some(rel) = split_to_relation(
                        &fb,
                        &sp,
                        lane_a[lane],
                        lane_b[lane],
                        max_lp,
                        &mut out.rel_ops,
                    ) {
                        rels.push(rel);
                    }
                }
            }

            if rels.len() >= next_solve_target {
                let (d_opt, tel) = try_solve_if_ready(
                    curve,
                    d1,
                    d2,
                    r,
                    &rels,
                    fb.num_fb,
                    fb.num_lp,
                    lp_mode,
                    &mut rng,
                    &mut out.la_ops,
                    &mut out.verify_ops,
                );
                last_tel = tel;
                if let Some(d_hat) = d_opt {
                    out.recovered = Some(d_hat);
                    out.verified = true;
                    break;
                }
                solve_rounds += 1;
                next_solve_target += (v_total / 6).max(16);
            }
        }
    } else {
        // Single-lane Cantor walk (Baseline-IC-Full, Baseline-IC-2LP-Tree, Lead-G2-L1-Vieta-Full)
        let restart_every = ((r as f64).sqrt() as u64 / 2).max(64);
        let mut seg_len = restart_every;
        let mut cur = DivisorG2::IDENTITY;
        let mut cur_a = 0u64;
        let mut cur_b = 0u64;

        while out.walk_steps < max_trials && solve_rounds < 8 {
            if seg_len >= restart_every || cur.is_identity() {
                cur_a = 1 + rng.gen_range(r - 1);
                cur_b = 1 + rng.gen_range(r - 1);
                let da = curve.cantor_scalar_mul(d1, cur_a, &mut out.rel_ops);
                let db = curve.cantor_scalar_mul(d2, cur_b, &mut out.rel_ops);
                cur = curve.cantor_add(&da, &db, &mut out.rel_ops);
                seg_len = 0;
            } else {
                let idx = div_hash_index(&cur);
                cur = curve.cantor_add(&cur, &jump_divs[idx], &mut out.rel_ops);
                cur_a = fadd(r, cur_a, jump_a[idx], &mut out.rel_ops);
                cur_b = fadd(r, cur_b, jump_b[idx], &mut out.rel_ops);
                seg_len += 1;
                out.walk_steps += 1;
            }

            if cur.is_identity() || !seen_divs.insert(cur) {
                seg_len = restart_every;
                continue;
            }

            let split_opt = if use_vieta {
                split_divisor_vieta_table(curve.p, &cur, &tables, true, &mut out.rel_ops)
            } else {
                split_divisor_baseline(curve.p, &cur, &tables, &mut rng, &mut out.rel_ops)
            };

            if let Some(sp) = split_opt {
                out.splits_or_families += 1;
                if let Some(rel) =
                    split_to_relation(&fb, &sp, cur_a, cur_b, max_lp, &mut out.rel_ops)
                {
                    rels.push(rel);
                }
            }

            if rels.len() >= next_solve_target {
                let (d_opt, tel) = try_solve_if_ready(
                    curve,
                    d1,
                    d2,
                    r,
                    &rels,
                    fb.num_fb,
                    fb.num_lp,
                    lp_mode,
                    &mut rng,
                    &mut out.la_ops,
                    &mut out.verify_ops,
                );
                last_tel = tel;
                if let Some(d_hat) = d_opt {
                    out.recovered = Some(d_hat);
                    out.verified = true;
                    break;
                }
                solve_rounds += 1;
                next_solve_target += (v_total / 6).max(16);
            }
        }
    }

    out.relations = rels.len();
    out.reduced_rows = last_tel.reduced_rows;
    out.reduced_cols = last_tel.reduced_cols;
    out.matrix_nnz = last_tel.nnz;
    out.max_row_weight = last_tel.max_row_weight;
    out.avg_row_weight_x100 = last_tel.avg_row_weight_x100;
    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}

#[allow(clippy::too_many_arguments)]
fn try_solve_if_ready(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    rels: &[RawRelation],
    num_fb: usize,
    num_lp: usize,
    lp_mode: LpElimMode,
    rng: &mut Rng64,
    la_ops: &mut OpCount,
    verify_ops: &mut OpCount,
) -> (Option<u64>, LinalgTelemetry) {
    // Cheap precheck on 2-core row excess so we do not run Wiedemann on underdetermined cores.
    let mut pre_ops = OpCount::ZERO;
    let (rows_chk, ncols_chk, _) = match lp_mode {
        LpElimMode::SpanningTree => reduce_spanning_tree(rels, num_fb, num_lp, r, &mut pre_ops),
        LpElimMode::Implicit2Core => reduce_implicit_2core(rels, num_fb, num_lp, &mut pre_ops),
    };
    *la_ops += pre_ops;
    if rows_chk.len() < ncols_chk + 4 || ncols_chk <= 1 {
        let nnz: usize = rows_chk.iter().map(|(t, _)| t.len()).sum();
        let max_w = rows_chk.iter().map(|(t, _)| t.len()).max().unwrap_or(0);
        let avg_w = if rows_chk.is_empty() {
            0
        } else {
            ((nnz as u64) * 100) / (rows_chk.len() as u64)
        };
        return (
            None,
            LinalgTelemetry {
                raw_relations: rels.len(),
                reduced_rows: rows_chk.len(),
                reduced_cols: ncols_chk,
                nnz,
                max_row_weight: max_w,
                avg_row_weight_x100: avg_w,
                wiedemann_attempts: 0,
                reduce_ops: pre_ops,
                wiedemann_ops: OpCount::ZERO,
            },
        );
    }

    let (d_opt, tel) = reduce_and_solve_verified(
        curve, d1, d2, r, rels, num_fb, num_lp, lp_mode, rng, verify_ops,
    );
    *la_ops += tel.reduce_ops + tel.wiedemann_ops;
    (d_opt, tel)
}

fn solve_ic_sieve(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    arm: SolverArm,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: arm.name(),
        p: curve.p,
        r,
        ..SolveOutcome::default()
    };

    match validate_subgroup_inputs(
        curve,
        d1,
        d2,
        r,
        true,
        &mut out.setup_ops,
        &mut out.verify_ops,
    ) {
        Err(()) => {
            out.total_ops = out.setup_ops + out.verify_ops;
            return out;
        }
        Ok(Some(triv)) => {
            out.recovered = Some(triv);
            out.verified = true;
            out.total_ops = out.setup_ops + out.verify_ops;
            return out;
        }
        Ok(None) => {}
    }

    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let use_zeta5 = arm == SolverArm::LeadG2L4Zeta5NagaoSieve;
    let is_2lp = matches!(
        arm,
        SolverArm::LeadG2L3NagaoSieve2LpTree | SolverArm::LeadG2L4NagaoSieve2Lp2Core
    );
    let lp_mode = if arm == SolverArm::LeadG2L3NagaoSieve2LpTree {
        LpElimMode::SpanningTree
    } else {
        LpElimMode::Implicit2Core
    };

    let max_fb = if is_2lp {
        (((curve.p as f64).sqrt() * 2.4).ceil() as usize).max(16)
    } else {
        usize::MAX
    };

    let fb = if use_zeta5 {
        match FactorBase::new_zeta5_folded(curve, d1, r, max_fb, &tables, &mut out.setup_ops) {
            Ok(fb) => fb,
            Err(_) => {
                out.total_ops = out.setup_ops;
                return out;
            }
        }
    } else {
        FactorBase::new_standard(curve, r, max_fb, &tables, &mut out.setup_ops)
    };
    out.fb_cols = fb.num_fb;
    out.lp_cols = fb.num_lp;
    let max_lp = if is_2lp { 2 } else { 0 };

    let mut rng = Rng64::new(seed ^ 0x3141_5926_5358_9793);
    let base_target = if is_2lp {
        let v_tot = fb.num_fb + fb.num_lp;
        ((v_tot * 105) / 100) + 18
    } else {
        ((fb.num_fb * 115) / 100) + 14
    };

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 3 + 16);
        let mut bridge_steps = 0u64;
        let Ok((rels, families)) = collect_nagao_sieve_relations(
            curve,
            d1,
            d2,
            &fb,
            &tables,
            max_lp,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
            &mut bridge_steps,
        ) else {
            continue;
        };
        out.walk_steps += bridge_steps;
        out.splits_or_families += families;
        out.relations = rels.len();

        let _ = peel_columns;
        let (d_opt, tel) = reduce_and_solve_verified(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.num_fb,
            fb.num_lp,
            lp_mode,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        out.reduced_rows = tel.reduced_rows;
        out.reduced_cols = tel.reduced_cols;
        out.matrix_nnz = tel.nnz;
        out.max_row_weight = tel.max_row_weight;
        out.avg_row_weight_x100 = tel.avg_row_weight_x100;

        if let Some(d_hat) = d_opt {
            out.recovered = Some(d_hat);
            out.verified = true;
            break;
        }
    }

    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}
