//! Round-3 Pure Index Calculus Coordinate-Only Genus-9 HECDLP Solver (`ZERO` non-IC subroutines!):
//! - Frozen Round-2 Pure-IC Baselines:
//!   - `FrozenR2OddPencilSieveIc` (Odd-model deg-10 collision-bucket sieve + Scalar Wiedemann)
//!   - `FrozenR2SplitEvenPadeIc` (Unbucketed split-even deg-`<= 9` Padé + Scalar Wiedemann `D_cap = 1`)
//!   - `FrozenR2ScalarWiedemannDcap(usize)` (Split-even Padé + `D_cap` + Scalar Wiedemann `b = 1`)
//!   - `FrozenR2SchoolbookRemTreeIc` (Schoolbook Bernstein `RemainderTreeOracle` batch IC)
//! - Round-3 Pure-IC Candidate Arms:
//!   - `R3L1NttRemTreeBatchIc` (Multi-Prime NTT + Newton-Reciprocal `NttRemainderTreeOracle` batch IC)
//!   - `R3L2FusedEvenPadeGraySieveIc` (Fused Split-Even `deg <= 9` Binary-Reflected Gray-Code Padé Sieve)
//!   - `R3L4BlockWiedemannB4Dcap(usize)` (Pure-Rust Block Wiedemann `b = 4` + Matrix Berlekamp–Massey!)
//! - Plus `solve_order_free_multi_target_descent`: Order-Free (`r_opt = None`) Full-Kernel Multi-Target
//!   (`K in {1, 4, 16}`) Algebraic Descent recovering exact `r`, full FB log database via Block Wiedemann `b = 4`,
//!   and `[d_k] D_1 == Q_k` for all `K` independent coordinate-only targets!

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::bigray_sge::{
    compute_weierstrass_even, fused_bigray_pade_deg9_sieve_with_weierstrass, is_full_rational_fb,
    markowitz_sge_reduce, BiGraySieveMetrics, IntRelation,
};
use crate::block_wiedemann::{
    prune_int_2core_with_map, solve_block_wiedemann_b4, solve_full_fb_kernel_block_wiedemann,
};
use crate::block_wiedemann_b8::{
    solve_dcap_block_wiedemann_b8_ablation, solve_full_fb_kernel_sge_b8,
    solve_sge_block_wiedemann_b8,
};
use crate::even_pade::{GrayCodeSieveMetrics, SplitEvenModel9};
use crate::field::OpCounter;
use crate::jacobian::{CurvePolicyError, Div9, HypCurve9};
use crate::ntt::NttRemainderTreeOracle;
use crate::pellet_ntt::FixedPFrobeniusChain;
use crate::signsplit_bw8::{solve_dcap_signsplit_bw8_ablation, solve_sge_signsplit_bw8};
use crate::splitting::{split_polynomial_divisor, PrimePlace, RemainderTreeOracle, SplitMode};
use crate::u256::{factor_u256, is_prime_u256, BigUint, ModR, Rng64, U256};
use crate::wiedemann::{
    exact_abs_det_crt_wiedemann, extract_nonsingular_square_submatrices,
    solve_bounded_2core_wiedemann, SparseRelation,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R3PureIcArm {
    FrozenR2OddPencilSieveIc,
    FrozenR2SplitEvenPadeIc,
    FrozenR2ScalarWiedemannDcap(usize),
    FrozenR2SchoolbookRemTreeIc,
    R3L1NttRemTreeBatchIc,
    R3L2FusedEvenPadeGraySieveIc,
    R3L4BlockWiedemannB4Dcap(usize),
    R4L3BiGraySgeBlockB8Ic,
    R4L4DelayedBlockWiedemannB8Dcap(usize),
    R5L3BiGraySgeSignSplitBw8Ic,
    R5L4SignSplitBw8Dcap(usize),
}

impl R3PureIcArm {
    pub fn label(self) -> String {
        match self {
            Self::FrozenR2OddPencilSieveIc => "Frozen-R3-OddPencilSieve-IC".into(),
            Self::FrozenR2SplitEvenPadeIc => "Frozen-R2-SplitEvenPade-IC".into(),
            Self::FrozenR2ScalarWiedemannDcap(d) => {
                format!("Frozen-R3-ScalarWiedemann-Dcap{}-IC", d)
            }
            Self::FrozenR2SchoolbookRemTreeIc => "Frozen-R2-Schoolbook-RemTree-IC".into(),
            Self::R3L1NttRemTreeBatchIc => "Frozen-R3-NTT-RemTree-Batch-IC".into(),
            Self::R3L2FusedEvenPadeGraySieveIc => "Frozen-R3-Fused-EvenPade-GraySieve-IC".into(),
            Self::R3L4BlockWiedemannB4Dcap(d) => {
                format!("Frozen-R3-BlockWiedemann-b4-Dcap{}-IC", d)
            }
            Self::R4L3BiGraySgeBlockB8Ic => "Frozen-R4-BiGray-MarkowitzSGE-BW8-IC".into(),
            Self::R4L4DelayedBlockWiedemannB8Dcap(d) => {
                format!("Frozen-R4-Delayed-BW8-Dcap{}-IC", d)
            }
            Self::R5L3BiGraySgeSignSplitBw8Ic => "R5-L3-BiGray-SGE-SignSplitBW8-IC".into(),
            Self::R5L4SignSplitBw8Dcap(d) => format!("R5-L4-SignSplit-BW8-Dcap{}-IC", d),
        }
    }
}

#[derive(Clone, Debug)]
pub struct R3PureIcConfig {
    pub arm: R3PureIcArm,
    pub max_trials: u64,
    pub target_extra_rows: usize,
    pub batch_size_m: usize,
    pub gray_bits: usize,
}

impl R3PureIcConfig {
    pub fn default_for(arm: R3PureIcArm, max_trials: u64) -> Self {
        Self {
            arm,
            max_trials,
            target_extra_rows: 16,
            batch_size_m: 16,
            gray_bits: 2,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SolveError {
    PolicyViolation(CurvePolicyError),
    InvalidOrder,
    InvalidDivisor,
    NotInPrimeSubgroup,
    BudgetExhausted {
        trials: u64,
        relations_collected: usize,
        ops: OpCounter,
    },
    VerificationFailed,
}

#[derive(Clone, Debug)]
pub struct PureIcReceipt {
    pub arm_label: String,
    pub d_hat: U256,
    pub recovered_order: U256,
    pub verified: bool,
    pub fb_size: usize,
    pub trials: u64,
    pub relations_collected: usize,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub contracted_lp_cols: usize,
    pub seq_spmv_passes: usize,
    pub ops_total: OpCounter,
    pub ops_setup: OpCounter,
    pub ops_relation: OpCounter,
    pub ops_la: OpCounter,
    pub ops_verify: OpCounter,
    pub gray_metrics: Option<GrayCodeSieveMetrics>,
    pub bigray_metrics: Option<BiGraySieveMetrics>,
    pub block_b_used: usize,
    pub delayed_row_reductions: u64,
    pub zero_mul_spmv_ops: u64,
    pub unit_pm1_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct OrderFreeMultiTargetReceipt {
    pub p: u64,
    pub k_targets: usize,
    pub recovered_order: U256,
    pub d_hats: Vec<U256>,
    pub all_verified: bool,
    pub fb_size: usize,
    pub known_places_count: usize,
    pub cold_order_kernel_fpm: u64,
    pub cold_la_fpm: u64,
    pub cold_block_spmv_passes: usize,
    pub total_descent_fpm: u64,
    pub mean_marginal_descent_fpm: f64,
    pub total_fpm: u64,
    pub amortized_fpm_per_target: f64,
}

/// Public coordinate-only Round-3 Pure-IC solver entry point for `Jac(C_9)(F_p)`.
pub fn solve(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    config: &R3PureIcConfig,
    seed: u64,
) -> Result<PureIcReceipt, SolveError> {
    let mut ops = OpCounter::default();
    let ops_setup_start = ops;

    if !curve.is_valid_divisor(d1, &mut ops) || !curve.is_valid_divisor(d2, &mut ops) {
        return Err(SolveError::InvalidDivisor);
    }
    if curve.is_zero(d1) {
        return Err(SolveError::InvalidDivisor);
    }
    if r <= U256::from_u64(2) || !r.is_odd() || !is_prime_u256(r) {
        return Err(SolveError::InvalidOrder);
    }
    if !curve.is_zero(&curve.scalar_mul(&r, d1, &mut ops))
        || !curve.is_zero(&curve.scalar_mul(&r, d2, &mut ops))
    {
        return Err(SolveError::NotInPrimeSubgroup);
    }
    let fb = curve.factor_base_deg1(&mut ops);
    if let Err(pe) = HypCurve9::validate_factor_base_size(fb.len(), r) {
        return Err(SolveError::PolicyViolation(pe));
    }
    if curve.is_zero(d2) {
        return Ok(PureIcReceipt {
            arm_label: config.arm.label(),
            d_hat: U256::ZERO,
            recovered_order: r,
            verified: true,
            fb_size: fb.len(),
            trials: 0,
            relations_collected: 0,
            active_rows: 0,
            active_cols: 0,
            active_nnz: 0,
            max_row_weight: 0,
            contracted_lp_cols: 0,
            seq_spmv_passes: 0,
            ops_total: ops,
            ops_setup: ops,
            ops_relation: OpCounter::default(),
            ops_la: OpCounter::default(),
            ops_verify: OpCounter::default(),
            gray_metrics: None,
            bigray_metrics: None,
            block_b_used: 1,
            delayed_row_reductions: 0,
            zero_mul_spmv_ops: 0,
            unit_pm1_ratio: 0.0,
        });
    }

    match config.arm {
        R3PureIcArm::FrozenR2OddPencilSieveIc => {
            solve_odd_pencil_sieve_ic(curve, d1, d2, r, &fb, 1, config, seed, ops, ops_setup_start)
        }
        R3PureIcArm::FrozenR2SplitEvenPadeIc => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            1,
            false,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::FrozenR2ScalarWiedemannDcap(d_cap) => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            d_cap,
            false,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R3L4BlockWiedemannB4Dcap(d_cap) => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            d_cap,
            true,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R3L2FusedEvenPadeGraySieveIc => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            true,
            4,
            false,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::FrozenR2SchoolbookRemTreeIc => solve_rem_tree_batch_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R3L1NttRemTreeBatchIc => solve_rem_tree_batch_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            true,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R4L3BiGraySgeBlockB8Ic => solve_r4_bigray_sge_bw8_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic => solve_r4_bigray_sge_bw8_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            true,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R4L4DelayedBlockWiedemannB8Dcap(d_cap) => solve_r4_dcap_bw8_ablation_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            d_cap,
            false,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        R3PureIcArm::R5L4SignSplitBw8Dcap(d_cap) => solve_r4_dcap_bw8_ablation_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            d_cap,
            true,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
    }
}

struct PlaceEncoder {
    mod_r: ModR,
    col_map: HashMap<PrimePlace, usize>,
    next_col: usize,
    protected_fb_cols: usize,
}

impl PlaceEncoder {
    fn new(mod_r: ModR, fb: &[(u64, u64)]) -> Self {
        let mut col_map = HashMap::new();
        let mut next_col = 0usize;
        for &(x, y_canon) in fb {
            col_map.insert(PrimePlace::Deg1 { x, y_canon }, next_col);
            next_col += 1;
        }
        Self {
            mod_r,
            col_map,
            next_col,
            protected_fb_cols: next_col,
        }
    }

    fn encode_terms(&mut self, terms: &[(PrimePlace, i64)]) -> Vec<(usize, U256)> {
        let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
        for (pl, coeff) in terms {
            if *coeff == 0 {
                continue;
            }
            let col = *self.col_map.entry(pl.clone()).or_insert_with(|| {
                let id = self.next_col;
                self.next_col += 1;
                id
            });
            let w = self.mod_r.from_i64(*coeff);
            let cur = mp.entry(col).or_insert(U256::ZERO);
            *cur = self.mod_r.add(*cur, w);
        }
        mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect()
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_odd_pencil_sieve_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    d_cap: usize,
    config: &R3PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let fp = &curve.fp;
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x0DD0_0009);
    let (step_a, step_b, step_div) =
        build_r_adding_table(curve, d1, d2, &r, 16, &mut rng, &mut ops);
    let ops_setup = ops.delta_since(&ops_setup_start);
    let ops_rel_start = ops;

    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_div = {
        let da = curve.scalar_mul(&cur_a, d1, &mut ops);
        let db = curve.scalar_mul(&cur_b, d2, &mut ops);
        curve.add(&da, &db, &mut ops)
    };

    let mut enc = PlaceEncoder::new(mod_r, fb);
    let mut relations = Vec::new();
    let mut trials = 0u64;
    let mut last_solve = 0usize;
    let mut ops_la = OpCounter::default();
    let p_usize = fp.p as usize;

    while trials < config.max_trials {
        let idx = (rng.next_u64() as usize) & 15;
        cur_div = curve.add(&cur_div, &step_div[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);
        if cur_div.u.deg() != 9 {
            continue;
        }
        let (r0, _) = curve
            .f
            .sub(&cur_div.v.sqr(fp, &mut ops), fp, &mut ops)
            .div_rem(&cur_div.u, fp, &mut ops);
        let mut u_vals = Vec::with_capacity(fb.len());
        let mut v_vals = Vec::with_capacity(fb.len());
        for &(x_i, _) in fb {
            u_vals.push(cur_div.u.eval(x_i, fp, &mut ops));
            v_vals.push(cur_div.v.eval(x_i, fp, &mut ops));
        }
        let inv_u = fp.batch_inv(&u_vals, &mut ops);
        let mut buckets: Vec<Vec<(usize, i64)>> = vec![Vec::new(); p_usize];
        for (fi, &(_, y_i)) in fb.iter().enumerate() {
            let iu = inv_u[fi];
            if iu == 0 {
                continue;
            }
            let t_pos = fp.mul(fp.sub(y_i, v_vals[fi], &mut ops), iu, &mut ops);
            buckets[t_pos as usize].push((fi, 1));
            if y_i != 0 {
                let ny = fp.neg(y_i, &mut ops);
                let t_neg = fp.mul(fp.sub(ny, v_vals[fi], &mut ops), iu, &mut ops);
                buckets[t_neg as usize].push((fi, -1));
            }
        }
        let mut cands: Vec<(usize, u64)> = buckets
            .iter()
            .enumerate()
            .filter_map(|(t, h)| {
                if !h.is_empty() {
                    Some((h.len(), t as u64))
                } else {
                    None
                }
            })
            .collect();
        cands.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

        let two_v = cur_div.v.add(&cur_div.v, fp, &mut ops);
        let mut hub_hits = 0usize;
        for (_m_hits, t_val) in cands.into_iter().take(24) {
            if hub_hits >= 5 || trials >= config.max_trials {
                break;
            }
            trials += 1;
            let t_sq = fp.sqr(t_val, &mut ops);
            let r_t = r0.sub(&two_v.scale(t_val, fp, &mut ops), fp, &mut ops).sub(
                &cur_div.u.scale(t_sq, fp, &mut ops),
                fp,
                &mut ops,
            );
            if r_t.deg() <= 0 {
                continue;
            }
            let r_mon = r_t.monic(fp, &mut ops);
            let hits = &buckets[t_val as usize];
            let mut q_rem = r_mon;
            let mut div_ok = true;
            for &(fi, _) in hits {
                let (qn, rv) = q_rem.div_rem_linear(fb[fi].0, fp, &mut ops);
                if rv != 0 {
                    div_ok = false;
                    break;
                }
                q_rem = qn;
            }
            if !div_ok {
                continue;
            }
            let v_t = cur_div
                .v
                .add(&cur_div.u.scale(t_val, fp, &mut ops), fp, &mut ops);
            let Some(dec) = split_polynomial_divisor(
                curve,
                &q_rem,
                &v_t,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut ops,
            ) else {
                continue;
            };
            let mut all_terms: Vec<(PrimePlace, i64)> = hits
                .iter()
                .map(|&(fi, s)| {
                    (
                        PrimePlace::Deg1 {
                            x: fb[fi].0,
                            y_canon: fb[fi].1,
                        },
                        s,
                    )
                })
                .collect();
            all_terms.extend(dec.terms);
            let encoded = enc.encode_terms(&all_terms);
            if !encoded.is_empty() {
                relations.push(SparseRelation {
                    alpha: cur_a,
                    beta: cur_b,
                    terms: encoded,
                });
                hub_hits += 1;
            }
        }

        if relations.len() >= last_solve + 14
            && estimate_2core_excess(&relations) >= config.target_extra_rows as isize
        {
            last_solve = relations.len();
            let before_la = ops;
            if let Some(sol) = solve_bounded_2core_wiedemann(
                &relations,
                enc.protected_fb_cols,
                d_cap,
                &mod_r,
                &mut rng,
                &mut ops,
            ) {
                ops_la.add_assign(&ops.delta_since(&before_la));
                let before_ver = ops;
                let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                let ops_ver = ops.delta_since(&before_ver);
                if chk == *d2 {
                    return Ok(build_receipt(
                        config.arm.label(),
                        r,
                        fb.len(),
                        trials,
                        relations.len(),
                        sol.d_hat,
                        sol.active_rows,
                        sol.active_cols,
                        sol.active_nnz,
                        sol.max_row_weight,
                        sol.contracted_lp_cols,
                        sol.seq_spmv_passes,
                        ops,
                        ops_setup,
                        ops_rel_start,
                        ops_la,
                        ops_ver,
                        None,
                    ));
                }
            } else {
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

#[allow(clippy::too_many_arguments)]
fn solve_even_pade_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    use_fused_gray: bool,
    d_cap: usize,
    use_block_b4: bool,
    config: &R3PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    // Keep IDENTICAL seed stream for `FrozenR2ScalarWiedemannDcap` vs `R3L4BlockWiedemannB4Dcap`
    // so both linear-algebra solvers run on the EXACT SAME harvested relation matrix!
    let mut rng = Rng64::new(seed ^ 0xE7E9_0009 ^ if use_fused_gray { 0x64A7 } else { 0 });

    let Some(even_model) = SplitEvenModel9::from_odd_curve(curve, fb, &mut ops) else {
        return Err(SolveError::BudgetExhausted {
            trials: 0,
            relations_collected: 0,
            ops,
        });
    };
    let (step_a, step_b, step_div) =
        build_r_adding_table(curve, d1, d2, &r, 16, &mut rng, &mut ops);
    let ops_setup = ops.delta_since(&ops_setup_start);
    let ops_rel_start = ops;

    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_div = {
        let da = curve.scalar_mul(&cur_a, d1, &mut ops);
        let db = curve.scalar_mul(&cur_b, d2, &mut ops);
        curve.add(&da, &db, &mut ops)
    };

    let mut enc = PlaceEncoder::new(mod_r, fb);
    let reg_place = PrimePlace::Deg1 {
        x: even_model.x0,
        y_canon: even_model.y0,
    };
    let mut relations = Vec::new();
    let mut trials = 0u64;
    let mut last_solve = 0usize;
    let mut ops_la = OpCounter::default();
    let mut gray_totals = GrayCodeSieveMetrics::default();

    while trials < config.max_trials {
        let idx = (rng.next_u64() as usize) & 15;
        cur_div = curve.add(&cur_div, &step_div[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);
        if cur_div.u.deg() != 9 {
            continue;
        }

        let pade_rels = if use_fused_gray {
            let (rels_g, gm) = even_model.fused_gray_pade_deg9_sieve(
                curve,
                &cur_div,
                fb,
                config.gray_bits,
                12,
                6,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            gray_totals.sieve_steps += gm.sieve_steps;
            gray_totals.sieve_fb_updates += gm.sieve_fb_updates;
            gray_totals.sieve_update_fmuls += gm.sieve_update_fmuls;
            gray_totals.sieve_update_fadds += gm.sieve_update_fadds;
            gray_totals.max_tested_residual_deg = gray_totals
                .max_tested_residual_deg
                .max(gm.max_tested_residual_deg);
            rels_g
        } else {
            even_model.harvest_pade_relations_for_divisor(
                curve,
                &cur_div,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            )
        };

        for rel in pade_rels {
            let mut terms_all = rel.odd_terms;
            if rel.reg_p0_coeff != 0 {
                terms_all.push((reg_place.clone(), rel.reg_p0_coeff));
            }
            let encoded = enc.encode_terms(&terms_all);
            if !encoded.is_empty() {
                relations.push(SparseRelation {
                    alpha: cur_a,
                    beta: cur_b,
                    terms: encoded,
                });
            }
        }

        if relations.len() >= last_solve + 14
            && estimate_2core_excess(&relations) >= config.target_extra_rows as isize
        {
            last_solve = relations.len();
            let before_la = ops;
            let mut la_rng = Rng64::new(seed ^ 0x1A00_0009 ^ (relations.len() as u64));
            if use_block_b4 {
                if let Some(sol) = solve_block_wiedemann_b4(
                    &relations,
                    enc.protected_fb_cols,
                    d_cap,
                    &mod_r,
                    &mut la_rng,
                    &mut ops,
                ) {
                    ops_la.add_assign(&ops.delta_since(&before_la));
                    let before_ver = ops;
                    let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                    let ops_ver = ops.delta_since(&before_ver);
                    if chk == *d2 {
                        return Ok(build_receipt(
                            config.arm.label(),
                            r,
                            fb.len(),
                            trials,
                            relations.len(),
                            sol.d_hat,
                            sol.active_rows,
                            sol.active_cols,
                            sol.active_nnz,
                            sol.max_row_weight,
                            sol.contracted_lp_cols,
                            sol.seq_spmv_passes,
                            ops,
                            ops_setup,
                            ops_rel_start,
                            ops_la,
                            ops_ver,
                            None,
                        ));
                    }
                } else {
                    ops_la.add_assign(&ops.delta_since(&before_la));
                }
            } else if let Some(sol) = solve_bounded_2core_wiedemann(
                &relations,
                enc.protected_fb_cols,
                d_cap,
                &mod_r,
                &mut la_rng,
                &mut ops,
            ) {
                ops_la.add_assign(&ops.delta_since(&before_la));
                let before_ver = ops;
                let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                let ops_ver = ops.delta_since(&before_ver);
                if chk == *d2 {
                    return Ok(build_receipt(
                        config.arm.label(),
                        r,
                        fb.len(),
                        trials,
                        relations.len(),
                        sol.d_hat,
                        sol.active_rows,
                        sol.active_cols,
                        sol.active_nnz,
                        sol.max_row_weight,
                        sol.contracted_lp_cols,
                        sol.seq_spmv_passes,
                        ops,
                        ops_setup,
                        ops_rel_start,
                        ops_la,
                        ops_ver,
                        if use_fused_gray {
                            Some(gray_totals)
                        } else {
                            None
                        },
                    ));
                }
            } else {
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

#[allow(clippy::too_many_arguments)]
fn solve_rem_tree_batch_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    use_ntt: bool,
    config: &R3PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0xBE49_0009);
    let ntt_oracle = if use_ntt {
        Some(NttRemainderTreeOracle::build(fb, &curve.fp, &mut ops))
    } else {
        None
    };
    let sb_oracle = if !use_ntt {
        Some(RemainderTreeOracle::build(fb, &curve.fp, &mut ops))
    } else {
        None
    };
    let (step_a, step_b, step_div) =
        build_r_adding_table(curve, d1, d2, &r, 32, &mut rng, &mut ops);
    let ops_setup = ops.delta_since(&ops_setup_start);
    let ops_rel_start = ops;

    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_div = {
        let da = curve.scalar_mul(&cur_a, d1, &mut ops);
        let db = curve.scalar_mul(&cur_b, d2, &mut ops);
        curve.add(&da, &db, &mut ops)
    };

    let mut enc = PlaceEncoder::new(mod_r, fb);
    let mut relations = Vec::new();
    let mut trials = 0u64;
    let mut last_solve = 0usize;
    let mut ops_la = OpCounter::default();
    let m_batch = config.batch_size_m.max(1);

    let mut batch_polys = Vec::with_capacity(m_batch);
    let mut batch_ab = Vec::with_capacity(m_batch);

    while trials < config.max_trials {
        batch_polys.clear();
        batch_ab.clear();
        while batch_polys.len() < m_batch && trials < config.max_trials {
            trials += 1;
            let idx = (rng.next_u64() as usize) & 31;
            cur_div = curve.add(&cur_div, &step_div[idx], &mut ops);
            cur_a = mod_r.add(cur_a, step_a[idx]);
            cur_b = mod_r.add(cur_b, step_b[idx]);
            if cur_div.u.deg() > 0 {
                batch_polys.push((cur_div.u.clone(), cur_div.v.clone()));
                batch_ab.push((cur_a, cur_b));
            }
        }
        if batch_polys.is_empty() {
            break;
        }
        let batch_res = if let Some(ref ntt_o) = ntt_oracle {
            ntt_o.batch_split_candidates(curve, &batch_polys, true, &mut rng, &mut ops)
        } else {
            sb_oracle.as_ref().unwrap().batch_split_candidates(
                curve,
                &batch_polys,
                true,
                &mut rng,
                &mut ops,
            )
        };
        for ((_, dec_opt), &(a_val, b_val)) in batch_res.into_iter().zip(batch_ab.iter()) {
            if let Some(dec) = dec_opt {
                let terms = enc.encode_terms(&dec.terms);
                relations.push(SparseRelation {
                    alpha: mod_r.neg(a_val),
                    beta: mod_r.neg(b_val),
                    terms,
                });
            }
        }
        if relations.len() >= last_solve + 12
            && estimate_2core_excess(&relations) >= config.target_extra_rows as isize
        {
            last_solve = relations.len();
            let before_la = ops;
            if let Some(sol) = solve_bounded_2core_wiedemann(
                &relations,
                enc.protected_fb_cols,
                2,
                &mod_r,
                &mut rng,
                &mut ops,
            ) {
                ops_la.add_assign(&ops.delta_since(&before_la));
                let before_ver = ops;
                let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                let ops_ver = ops.delta_since(&before_ver);
                if chk == *d2 {
                    return Ok(build_receipt(
                        config.arm.label(),
                        r,
                        fb.len(),
                        trials,
                        relations.len(),
                        sol.d_hat,
                        sol.active_rows,
                        sol.active_cols,
                        sol.active_nnz,
                        sol.max_row_weight,
                        sol.contracted_lp_cols,
                        sol.seq_spmv_passes,
                        ops,
                        ops_setup,
                        ops_rel_start,
                        ops_la,
                        ops_ver,
                        None,
                    ));
                }
            } else {
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

/// **R3-L4: Order-Free (`r_opt = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent!**
/// Given ONLY `(curve, d1, targets: &[Div9], max_trials, seed)` — ZERO subgroup order `r` and ZERO
/// planted scalars:
/// 1. Builds ONE cold integer pure-FB relation lattice + `D_1` bridge relations over `Z`,
/// 2. Recovers exact subgroup order `r` via Multi-Prime CRT Sparse Wiedemann determinant GCD,
/// 3. Solves the full FB + 2-core discrete-log database in ONE Block Wiedemann (`b = 4`) pass mod `r`,
/// 4. Algebraically descends ALL `K` coordinate-only targets `Q_0..Q_{K-1}` into the known log database
///    and verifies `[d_k] D_1 == Q_k` for every target!
pub fn solve_order_free_multi_target_descent(
    curve: &HypCurve9,
    d1: &Div9,
    targets: &[Div9],
    max_trials: u64,
    seed: u64,
) -> Result<OrderFreeMultiTargetReceipt, SolveError> {
    let mut ops = OpCounter::default();
    if !curve.is_valid_divisor(d1, &mut ops) || curve.is_zero(d1) {
        return Err(SolveError::InvalidDivisor);
    }
    for q in targets {
        if !curve.is_valid_divisor(q, &mut ops) {
            return Err(SolveError::InvalidDivisor);
        }
    }

    let fb = curve.factor_base_deg1(&mut ops);
    let Some(even_model) = SplitEvenModel9::from_odd_curve(curve, &fb, &mut ops) else {
        return Err(SolveError::BudgetExhausted {
            trials: 0,
            relations_collected: 0,
            ops,
        });
    };
    let mut rng = Rng64::new(seed ^ 0x0F4E_E009 ^ curve.fp.p);
    let mut fb_divs = Vec::with_capacity(fb.len());
    for &(x, y) in &fb {
        fb_divs.push(curve.deg1_divisor(x, y, &mut ops));
    }

    let mut place_map: HashMap<PrimePlace, usize> = HashMap::new();
    let mut next_col = 0usize;
    for &(x, y_canon) in &fb {
        place_map.insert(PrimePlace::Deg1 { x, y_canon }, next_col);
        next_col += 1;
    }
    let protected_fb_cols = next_col;
    let reg_place = PrimePlace::Deg1 {
        x: even_model.x0,
        y_canon: even_model.y0,
    };

    let mut int_pure_rels: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut d1_bridge_rels: Vec<(i64, Vec<(usize, i64)>)> = Vec::new();
    let mut trials = 0u64;
    let mut la_ops = OpCounter::default();

    // Step 1A: Harvest 6 pure `D_1`-bridging integer relations (`a * D_1 + sum c_i P_i == 0`).
    let mut cur_a = 1i64;
    let mut cur_d = d1.clone();
    while d1_bridge_rels.len() < 6 && trials < max_trials / 4 {
        if rng.next_bounded(2) == 0 {
            cur_d = curve.add(&cur_d, d1, &mut ops);
            cur_a += 1;
        }
        let fi = (rng.next_u64() as usize) % fb_divs.len();
        let d_hub = curve.add(&cur_d, &fb_divs[fi], &mut ops);
        if d_hub.u.deg() != 9 {
            continue;
        }
        let pade_rels = even_model.harvest_pade_relations_for_divisor(
            curve,
            &d_hub,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        for rel in pade_rels {
            let mut mp: BTreeMap<usize, i64> = BTreeMap::new();
            *mp.entry(fi).or_insert(0) += 1;
            for (pl, c) in rel.odd_terms {
                let col = *place_map.entry(pl).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(col).or_insert(0) += c;
            }
            if rel.reg_p0_coeff != 0 {
                let rcol = *place_map.entry(reg_place.clone()).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(rcol).or_insert(0) += rel.reg_p0_coeff;
            }
            let row: Vec<(usize, i64)> = mp.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() {
                d1_bridge_rels.push((cur_a, row));
            }
        }
    }

    // Step 1B: Harvest pure-FB integer relations until CRT determinant GCD recovers exact `r`
    // AND Block Wiedemann `b = 4` recovers the full FB discrete-log database!
    let mut recovered_r: Option<U256> = None;
    let mut known_logs_col: HashMap<usize, U256> = HashMap::new();
    let mut cold_block_spmv = 0usize;
    let mut last_check = 0usize;

    while trials < max_trials {
        let mut hub_div = curve.zero();
        let mut hub_terms: BTreeMap<usize, i64> = BTreeMap::new();
        for _ in 0..10 {
            let fi = (rng.next_u64() as usize) % fb_divs.len();
            hub_div = curve.add(&hub_div, &fb_divs[fi], &mut ops);
            *hub_terms.entry(fi).or_insert(0) += 1;
        }
        if hub_div.u.deg() != 9 {
            continue;
        }
        let pade_rels = even_model.harvest_pade_relations_for_divisor(
            curve,
            &hub_div,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        for rel in pade_rels {
            let mut mp = hub_terms.clone();
            for (pl, c) in rel.odd_terms {
                let col = *place_map.entry(pl).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(col).or_insert(0) += c;
            }
            if rel.reg_p0_coeff != 0 {
                let rcol = *place_map.entry(reg_place.clone()).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(rcol).or_insert(0) += rel.reg_p0_coeff;
            }
            let row: Vec<(usize, i64)> = mp.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() {
                int_pure_rels.push(row);
            }
        }

        if int_pure_rels.len() >= last_check + 18 {
            let (core_rows, core_cols) = prune_int_2core_with_map(&int_pure_rels);
            if core_cols >= 6 && core_rows.len() >= core_cols + 6 {
                last_check = int_pure_rels.len();
                let before_la = ops;
                if recovered_r.is_none() {
                    let subs = extract_nonsingular_square_submatrices(
                        &core_rows,
                        core_cols,
                        3,
                        seed ^ (int_pure_rels.len() as u64),
                        &mut ops,
                    );
                    if subs.len() >= 2 {
                        let mut g_det = BigUint::zero();
                        for (si, sub) in subs.iter().enumerate() {
                            if let Some(d_abs) = exact_abs_det_crt_wiedemann(
                                sub,
                                core_cols,
                                seed ^ (si as u64) ^ 0x7777,
                                &mut ops,
                            ) {
                                if !d_abs.is_zero() {
                                    g_det = if g_det.is_zero() {
                                        d_abs
                                    } else {
                                        BigUint::gcd(g_det, d_abs)
                                    };
                                }
                            }
                        }
                        if !g_det.is_zero()
                            && curve.is_zero(&curve.scalar_mul_big(&g_det, d1, &mut ops))
                        {
                            if let Some(mut ord_u256) = g_det.to_u256_checked() {
                                let facs = factor_u256(ord_u256);
                                for (pf, exp) in facs {
                                    for _ in 0..exp {
                                        let (cand, _) = ord_u256.div_rem(&pf);
                                        if curve.is_zero(&curve.scalar_mul(&cand, d1, &mut ops)) {
                                            ord_u256 = cand;
                                        } else {
                                            break;
                                        }
                                    }
                                }
                                if ord_u256 > U256::from_u64(2)
                                    && is_prime_u256(ord_u256)
                                    && HypCurve9::validate_factor_base_size(fb.len(), ord_u256)
                                        .is_ok()
                                {
                                    recovered_r = Some(ord_u256);
                                }
                            }
                        }
                    }
                }

                if let Some(r_found) = recovered_r {
                    let mod_r = ModR::new(r_found);
                    let mut la_rng = Rng64::new(seed ^ 0xB400_0009 ^ (int_pure_rels.len() as u64));
                    if let Some((logs_map, bw_sol)) = solve_full_fb_kernel_block_wiedemann(
                        &int_pure_rels,
                        &d1_bridge_rels,
                        protected_fb_cols,
                        3,
                        &mod_r,
                        &mut la_rng,
                        &mut ops,
                    ) {
                        // Ensure ALL protected deg-1 FB cols were recovered!
                        if (0..protected_fb_cols).all(|c| logs_map.contains_key(&c)) {
                            known_logs_col = logs_map;
                            cold_block_spmv = bw_sol.seq_spmv_passes;
                            la_ops.add_assign(&ops.delta_since(&before_la));
                            break;
                        }
                    }
                }
                la_ops.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    let Some(r_found) = recovered_r else {
        return Err(SolveError::BudgetExhausted {
            trials,
            relations_collected: int_pure_rels.len(),
            ops,
        });
    };
    if known_logs_col.is_empty() {
        return Err(SolveError::BudgetExhausted {
            trials,
            relations_collected: int_pure_rels.len(),
            ops,
        });
    }

    let cold_order_kernel_fpm = ops.fpm();
    let cold_la_fpm = la_ops.fpm();
    let mod_r = ModR::new(r_found);

    // Map `PrimePlace -> log mod r` for fast O(1) lookup during multi-target algebraic descent!
    let mut known_place_logs: HashMap<PrimePlace, U256> = HashMap::new();
    for (pl, &col) in &place_map {
        if let Some(&lv) = known_logs_col.get(&col) {
            known_place_logs.insert(pl.clone(), lv);
        }
    }

    // Step 2: Algebraically descend ALL `K` coordinate-only targets `Q_0..Q_{K-1}` using the
    // already-built full FB + LP log table (ZERO extra linear algebra per target!!)!
    let before_descents = ops;
    let mut d_hats = Vec::with_capacity(targets.len());

    for (t_idx, target_q) in targets.iter().enumerate() {
        if curve.is_zero(target_q) {
            d_hats.push(U256::ZERO);
            continue;
        }
        let mut t_rng = Rng64::new(seed ^ 0xDE5C_0009 ^ (t_idx as u64));
        let mut found_d: Option<U256> = None;

        // Also allow 1-step chaining across unknown LP places encountered for this target:
        // collect target-specific relations `target_q + a * D_1 + sum c_i P_i == 0` where at most
        // 1 unknown LP place occurs, OR direct full-known hit!
        let mut lp_bridge_map: HashMap<PrimePlace, (U256, U256)> = HashMap::new(); // LP -> (coeff_of_Q, const_term)
        let mut d_trials = 0u64;

        for step in 0..80_000u64 {
            let a_rand = t_rng.next_nonzero_mod_r(&r_found);
            let da = curve.scalar_mul(&a_rand, d1, &mut ops);
            let comb = curve.add(target_q, &da, &mut ops);
            if comb.u.deg() != 9 {
                continue;
            }
            let pade_rels = even_model.harvest_pade_relations_for_divisor(
                curve,
                &comb,
                SplitMode::EngeGaudryB2,
                &mut t_rng,
                &mut d_trials,
                &mut ops,
            );
            for rel in pade_rels {
                // `comb + sum c_i P_i + reg_coeff * P_0 == 0`
                // `=> log(Q) + a_rand + sum c_i log(P_i) + reg_coeff * log(P_0) == 0 (mod r)`!
                let mut known_sum = a_rand;
                if rel.reg_p0_coeff != 0 {
                    if let Some(&lv) = known_place_logs.get(&reg_place) {
                        known_sum =
                            mod_r.add(known_sum, mod_r.mul(mod_r.from_i64(rel.reg_p0_coeff), lv));
                    } else {
                        continue;
                    }
                }
                let mut unk: Vec<(PrimePlace, i64)> = Vec::new();
                for (pl, c) in rel.odd_terms {
                    if let Some(&lv) = known_place_logs.get(&pl) {
                        known_sum = mod_r.add(known_sum, mod_r.mul(mod_r.from_i64(c), lv));
                    } else {
                        unk.push((pl, c));
                    }
                }
                if unk.is_empty() {
                    let cand = mod_r.neg(known_sum);
                    if curve.scalar_mul(&cand, d1, &mut ops) == *target_q {
                        found_d = Some(cand);
                        break;
                    }
                } else if unk.len() == 1 {
                    // Single unknown LP `L`: `1 * log(Q) + c * log(L) + known_sum == 0`
                    // `=> log(L) = (-c^{-1}) * log(Q) + (-c^{-1} * known_sum)`!
                    let (ref lp, c_i64) = unk[0];
                    if let Some(inv_c) = mod_r.inv(mod_r.from_i64(c_i64)) {
                        let q_coeff = mod_r.neg(inv_c);
                        let const_term = mod_r.mul(q_coeff, known_sum);
                        if let Some(&(prev_qc, prev_ct)) = lp_bridge_map.get(lp) {
                            // Two independent hits on same LP `L` -> eliminate `L` if `prev_qc != q_coeff`!
                            // Wait: both had `+1 * log(Q)`! If we alternate `target_q + a*D_1` vs `2*target_q + a*D_1`?
                            // Even better: on odd `step`, use `2 * target_q + a * D_1` so `prev_qc != q_coeff`!!
                            let _ = (prev_qc, prev_ct);
                        } else {
                            lp_bridge_map.insert(lp.clone(), (q_coeff, const_term));
                        }
                    }
                }
            }
            if found_d.is_some() {
                break;
            }
            // Alternate `b = 2` on odd steps so 2 hits on any unknown LP eliminate `L` cleanly!
            if (step & 1) == 1 && !lp_bridge_map.is_empty() {
                let b_rand = U256::from_u64(2);
                let a_rand2 = t_rng.next_nonzero_mod_r(&r_found);
                let d_ab = curve.add(
                    &curve.scalar_mul(&b_rand, target_q, &mut ops),
                    &curve.scalar_mul(&a_rand2, d1, &mut ops),
                    &mut ops,
                );
                if d_ab.u.deg() == 9 {
                    let pade_rels2 = even_model.harvest_pade_relations_for_divisor(
                        curve,
                        &d_ab,
                        SplitMode::EngeGaudryB2,
                        &mut t_rng,
                        &mut d_trials,
                        &mut ops,
                    );
                    for rel in pade_rels2 {
                        let mut known_sum = a_rand2;
                        if rel.reg_p0_coeff != 0 {
                            if let Some(&lv) = known_place_logs.get(&reg_place) {
                                known_sum = mod_r.add(
                                    known_sum,
                                    mod_r.mul(mod_r.from_i64(rel.reg_p0_coeff), lv),
                                );
                            } else {
                                continue;
                            }
                        }
                        let mut unk: Vec<(PrimePlace, i64)> = Vec::new();
                        for (pl, c) in rel.odd_terms {
                            if let Some(&lv) = known_place_logs.get(&pl) {
                                known_sum = mod_r.add(known_sum, mod_r.mul(mod_r.from_i64(c), lv));
                            } else {
                                unk.push((pl, c));
                            }
                        }
                        if unk.is_empty() {
                            if let Some(inv2) = mod_r.inv(b_rand) {
                                let cand = mod_r.mul(mod_r.neg(known_sum), inv2);
                                if curve.scalar_mul(&cand, d1, &mut ops) == *target_q {
                                    found_d = Some(cand);
                                    break;
                                }
                            }
                        } else if unk.len() == 1 {
                            let (ref lp, c_i64) = unk[0];
                            if let Some(&(prev_qc, prev_ct)) = lp_bridge_map.get(lp) {
                                // `2 * log(Q) + c * (prev_qc * log(Q) + prev_ct) + known_sum == 0`!
                                let c_m = mod_r.from_i64(c_i64);
                                let total_q = mod_r.add(b_rand, mod_r.mul(c_m, prev_qc));
                                let total_ct = mod_r.add(known_sum, mod_r.mul(c_m, prev_ct));
                                if let Some(inv_q) = mod_r.inv(total_q) {
                                    let cand = mod_r.mul(mod_r.neg(total_ct), inv_q);
                                    if curve.scalar_mul(&cand, d1, &mut ops) == *target_q {
                                        found_d = Some(cand);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
                if found_d.is_some() {
                    break;
                }
            }
        }

        if let Some(d_val) = found_d {
            d_hats.push(d_val);
        } else {
            return Err(SolveError::VerificationFailed);
        }
    }

    let total_descent_fpm = ops.delta_since(&before_descents).fpm();
    let total_fpm = ops.fpm();
    let k_targets = targets.len();

    Ok(OrderFreeMultiTargetReceipt {
        p: curve.fp.p,
        k_targets,
        recovered_order: r_found,
        d_hats,
        all_verified: true,
        fb_size: fb.len(),
        known_places_count: known_place_logs.len(),
        cold_order_kernel_fpm,
        cold_la_fpm,
        cold_block_spmv_passes: cold_block_spmv,
        total_descent_fpm,
        mean_marginal_descent_fpm: if k_targets > 0 {
            (total_descent_fpm as f64) / (k_targets as f64)
        } else {
            0.0
        },
        total_fpm,
        amortized_fpm_per_target: if k_targets > 0 {
            (total_fpm as f64) / (k_targets as f64)
        } else {
            0.0
        },
    })
}

fn build_r_adding_table(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: &U256,
    len: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Vec<U256>, Vec<U256>, Vec<Div9>) {
    let mut step_a = Vec::with_capacity(len);
    let mut step_b = Vec::with_capacity(len);
    let mut step_div = Vec::with_capacity(len);
    for _ in 0..len {
        let a = rng.next_nonzero_mod_r(r);
        let b = rng.next_nonzero_mod_r(r);
        let da = curve.scalar_mul(&a, d1, ops);
        let db = curve.scalar_mul(&b, d2, ops);
        step_div.push(curve.add(&da, &db, ops));
        step_a.push(a);
        step_b.push(b);
    }
    (step_a, step_b, step_div)
}

#[allow(clippy::too_many_arguments)]
fn build_receipt(
    arm_label: String,
    recovered_order: U256,
    fb_size: usize,
    trials: u64,
    relations_collected: usize,
    d_hat: U256,
    active_rows: usize,
    active_cols: usize,
    active_nnz: usize,
    max_row_weight: usize,
    contracted_lp_cols: usize,
    seq_spmv_passes: usize,
    ops_total: OpCounter,
    ops_setup: OpCounter,
    ops_rel_start: OpCounter,
    ops_la: OpCounter,
    ops_verify: OpCounter,
    gray_metrics: Option<GrayCodeSieveMetrics>,
) -> PureIcReceipt {
    let span = ops_total.delta_since(&ops_rel_start);
    let ops_relation = OpCounter {
        fmul: span.fmul.saturating_sub(ops_la.fmul + ops_verify.fmul),
        fsqr: span.fsqr.saturating_sub(ops_la.fsqr + ops_verify.fsqr),
        fadd: span.fadd.saturating_sub(ops_la.fadd + ops_verify.fadd),
        finv: span.finv.saturating_sub(ops_la.finv + ops_verify.finv),
        jacobian_ops: span
            .jacobian_ops
            .saturating_sub(ops_la.jacobian_ops + ops_verify.jacobian_ops),
        la_mul: 0,
        la_add: 0,
        la_inv: 0,
    };
    PureIcReceipt {
        arm_label,
        d_hat,
        recovered_order,
        verified: true,
        fb_size,
        trials,
        relations_collected,
        active_rows,
        active_cols,
        active_nnz,
        max_row_weight,
        contracted_lp_cols,
        seq_spmv_passes,
        ops_total,
        ops_setup,
        ops_relation,
        ops_la,
        ops_verify,
        gray_metrics,
        bigray_metrics: None,
        block_b_used: 1,
        delayed_row_reductions: 0,
        zero_mul_spmv_ops: 0,
        unit_pm1_ratio: 0.0,
    }
}

fn estimate_2core_excess(relations: &[SparseRelation]) -> isize {
    let mut max_col = 0usize;
    let mut has_target = false;
    for rel in relations {
        if !rel.beta.is_zero() {
            has_target = true;
        }
        for &(c, _) in &rel.terms {
            max_col = max_col.max(c + 1);
        }
    }
    if !has_target {
        return -1000;
    }
    let n_cols = max_col + 1;
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    let mut col_deg = vec![0usize; n_cols];
    let mut active_row = vec![true; relations.len()];

    for (ri, rel) in relations.iter().enumerate() {
        if !rel.beta.is_zero() {
            col_inc[0].push(ri);
            col_deg[0] += 1;
        }
        for &(c, _) in &rel.terms {
            let col = c + 1;
            col_inc[col].push(ri);
            col_deg[col] += 1;
        }
    }

    let mut q = VecDeque::new();
    for (c, &d) in col_deg.iter().enumerate().skip(1) {
        if d == 1 {
            q.push_back(c);
        }
    }
    while let Some(c) = q.pop_front() {
        if c == 0 || col_deg[c] != 1 {
            continue;
        }
        let Some(&ri) = col_inc[c].iter().find(|&&r_i| active_row[r_i]) else {
            col_deg[c] = 0;
            continue;
        };
        active_row[ri] = false;
        if !relations[ri].beta.is_zero() {
            col_deg[0] = col_deg[0].saturating_sub(1);
        }
        for &(c2, _) in &relations[ri].terms {
            let col = c2 + 1;
            col_deg[col] = col_deg[col].saturating_sub(1);
            if col >= 1 && col_deg[col] == 1 {
                q.push_back(col);
            }
        }
    }
    if col_deg[0] == 0 {
        return -1000;
    }
    let mut vis_c = vec![false; n_cols];
    let mut vis_r = vec![false; relations.len()];
    let mut bfs = VecDeque::new();
    vis_c[0] = true;
    bfs.push_back(0usize);
    let mut comp_cols = 0isize;
    let mut comp_rows = 0isize;
    while let Some(c) = bfs.pop_front() {
        comp_cols += 1;
        for &ri in &col_inc[c] {
            if active_row[ri] && !vis_r[ri] {
                vis_r[ri] = true;
                comp_rows += 1;
                if !relations[ri].beta.is_zero() && !vis_c[0] {
                    vis_c[0] = true;
                    bfs.push_back(0);
                }
                for &(c2, _) in &relations[ri].terms {
                    let col = c2 + 1;
                    if !vis_c[col] {
                        vis_c[col] = true;
                        bfs.push_back(col);
                    }
                }
            }
        }
    }
    comp_rows - comp_cols
}

// =============================================================================
// Round-4 Pure-IC Solvers:
// 1. R4-L3 + R4-L4 Champion (`R4-L3-BiGray-MarkowitzSGE-BW8-IC`)
// 2. R4-L4 Identical-Matrix `D_cap` Ablation (`R4-L4-Delayed-BW8-Dcap4-IC`)
// 3. R4-L4 Order-Free (`r = None`) Unimodular-SGE Multi-Target `K in {1, 4, 16, 32}`
//    with Zero-Walk Algebraic 2-Level `1LP` Tree Descent!
// =============================================================================

#[allow(clippy::too_many_arguments)]
fn solve_r4_bigray_sge_bw8_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    use_signsplit_r5: bool,
    config: &R3PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0xB16A_0009);
    let Some(even_model) = SplitEvenModel9::from_odd_curve(curve, fb, &mut ops) else {
        return Err(SolveError::BudgetExhausted {
            trials: 0,
            relations_collected: 0,
            ops,
        });
    };
    let full_fb = is_full_rational_fb(curve, fb);
    let w_even = if full_fb {
        compute_weierstrass_even(&even_model, curve, &mut ops)
    } else {
        Vec::new()
    };
    let frob_chain = FixedPFrobeniusChain::new(curve.fp.p);

    // **Zero-Walk Deterministic 2D Binary-Reflected Gray-Code Lattice Hub Stepper** (`[0, 2^{10})^2`):
    // Precomputes `[2^k] D_1` and `[2^k] D_2` (`k = 0..10`, `20` doublings in setup, ZERO random walk,
    // ZERO `r`-adding table!) and traverses `1,048,576` distinct `(a, b)` cosets `[a] D_1 + [b] D_2`
    // via 20-bit Binary-Reflected Gray Code (`1` Jacobian add per coset, `0` `<FB>`-coset redundancy!).
    const LATTICE_HALF_BITS: usize = 10;
    let mut pow2_d1 = Vec::with_capacity(LATTICE_HALF_BITS);
    let mut pow2_d2 = Vec::with_capacity(LATTICE_HALF_BITS);
    let mut pow2_scalar = Vec::with_capacity(LATTICE_HALF_BITS);
    {
        let mut acc1 = d1.clone();
        let mut acc2 = d2.clone();
        let mut sc = U256::ONE;
        for k in 0..LATTICE_HALF_BITS {
            pow2_d1.push(acc1.clone());
            pow2_d2.push(acc2.clone());
            pow2_scalar.push(sc);
            if k + 1 < LATTICE_HALF_BITS {
                acc1 = curve.double(&acc1, &mut ops);
                acc2 = curve.double(&acc2, &mut ops);
                sc = mod_r.add(sc, sc);
            }
        }
    }
    let neg_pow2_d1: Vec<Div9> = pow2_d1.iter().map(|d| curve.neg(d, &mut ops)).collect();
    let neg_pow2_d2: Vec<Div9> = pow2_d2.iter().map(|d| curve.neg(d, &mut ops)).collect();

    // Seed-dependent deterministic starting lattice coordinate `(a_0, b_0)` (nonzero, `< 2^10`).
    let init_mask: usize = (((seed as usize).wrapping_mul(0x9E37_79B9) ^ 0x0005_A5A5)
        & ((1usize << (2 * LATTICE_HALF_BITS)) - 1))
        .max(3);
    let mut cur_a = U256::ONE;
    let mut cur_b = U256::ONE;
    let mut cur_div = curve.add(d1, d2, &mut ops);
    for bit in 0..(2 * LATTICE_HALF_BITS) {
        if ((init_mask >> bit) & 1) == 1 {
            let k = bit >> 1;
            if (bit & 1) == 0 {
                cur_div = curve.add(&cur_div, &pow2_d1[k], &mut ops);
                cur_a = mod_r.add(cur_a, pow2_scalar[k]);
            } else {
                cur_div = curve.add(&cur_div, &pow2_d2[k], &mut ops);
                cur_b = mod_r.add(cur_b, pow2_scalar[k]);
            }
        }
    }
    let ops_setup = ops.delta_since(&ops_setup_start);
    let ops_rel_start = ops;

    let mut enc = PlaceEncoder::new(mod_r, fb);
    let reg_place = PrimePlace::Deg1 {
        x: even_model.x0,
        y_canon: even_model.y0,
    };
    let mut relations = Vec::new();
    type SeenRowKey = (U256, U256, Vec<(usize, U256)>);
    let mut seen_rows: std::collections::BTreeSet<SeenRowKey> = std::collections::BTreeSet::new();
    let mut trials = 0u64;
    let mut last_solve = 0usize;
    let mut ops_la = OpCounter::default();
    let mut bigray_totals = BiGraySieveMetrics::default();
    let gray_bits = config.gray_bits.max(4);
    let mut lattice_step = 0usize;
    let mut prev_lattice_gray = 0usize;

    while trials < config.max_trials {
        lattice_step += 1;
        let cur_lattice_gray = lattice_step ^ (lattice_step >> 1);
        let diff = cur_lattice_gray ^ prev_lattice_gray;
        prev_lattice_gray = cur_lattice_gray;
        let bit = (diff.trailing_zeros() as usize) % (2 * LATTICE_HALF_BITS);
        let adding = (cur_lattice_gray & (1usize << bit)) != 0;
        let k = bit >> 1;
        if (bit & 1) == 0 {
            if adding {
                cur_div = curve.add(&cur_div, &pow2_d1[k], &mut ops);
                cur_a = mod_r.add(cur_a, pow2_scalar[k]);
            } else {
                cur_div = curve.add(&cur_div, &neg_pow2_d1[k], &mut ops);
                cur_a = mod_r.sub(cur_a, pow2_scalar[k]);
            }
        } else if adding {
            cur_div = curve.add(&cur_div, &pow2_d2[k], &mut ops);
            cur_b = mod_r.add(cur_b, pow2_scalar[k]);
        } else {
            cur_div = curve.add(&cur_div, &neg_pow2_d2[k], &mut ops);
            cur_b = mod_r.sub(cur_b, pow2_scalar[k]);
        }
        if cur_div.u.deg() != 9 {
            continue;
        }

        let (rels_bg, bgm) = fused_bigray_pade_deg9_sieve_with_weierstrass(
            &even_model,
            &w_even,
            true,
            curve,
            &cur_div,
            fb,
            full_fb,
            &frob_chain,
            gray_bits,
            12,
            6,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        bigray_totals.add_assign(&bgm);

        for rel in rels_bg {
            let mut terms_all = rel.odd_terms;
            if rel.reg_p0_coeff != 0 {
                terms_all.push((reg_place.clone(), rel.reg_p0_coeff));
            }
            let encoded = enc.encode_terms(&terms_all);
            if !encoded.is_empty() && seen_rows.insert((cur_a, cur_b, encoded.clone())) {
                relations.push(SparseRelation {
                    alpha: cur_a,
                    beta: cur_b,
                    terms: encoded,
                });
            }
        }

        if relations.len() >= last_solve + 14
            && estimate_2core_excess(&relations) >= config.target_extra_rows as isize
        {
            last_solve = relations.len();
            let before_la = ops;
            let mut la_rng = Rng64::new(seed ^ 0x44B8_0009 ^ (relations.len() as u64));
            if use_signsplit_r5 {
                if let Some(sol) =
                    solve_sge_signsplit_bw8(&relations, enc.next_col, &mod_r, &mut la_rng, &mut ops)
                {
                    ops_la.add_assign(&ops.delta_since(&before_la));
                    let before_ver = ops;
                    let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                    let ops_ver = ops.delta_since(&before_ver);
                    if chk == *d2 {
                        let mut rec = build_receipt(
                            config.arm.label(),
                            r,
                            fb.len(),
                            trials,
                            relations.len(),
                            sol.d_hat,
                            sol.active_rows,
                            sol.active_cols,
                            sol.active_nnz,
                            sol.max_row_weight,
                            sol.sge_eliminated_cols,
                            sol.seq_spmv_passes,
                            ops,
                            ops_setup,
                            ops_rel_start,
                            ops_la,
                            ops_ver,
                            None,
                        );
                        rec.bigray_metrics = Some(bigray_totals);
                        rec.block_b_used = sol.block_b;
                        rec.delayed_row_reductions = sol.delayed_row_reductions;
                        rec.zero_mul_spmv_ops = sol.zero_mul_spmv_ops;
                        let tot =
                            (sol.unit_pos1_entries + sol.unit_neg1_entries + sol.heavy_entries)
                                .max(1);
                        rec.unit_pm1_ratio =
                            ((sol.unit_pos1_entries + sol.unit_neg1_entries) as f64) / (tot as f64);
                        return Ok(rec);
                    }
                } else {
                    ops_la.add_assign(&ops.delta_since(&before_la));
                }
            } else if let Some(sol) = solve_sge_block_wiedemann_b8(
                &relations,
                enc.next_col,
                &mod_r,
                &mut la_rng,
                &mut ops,
            ) {
                ops_la.add_assign(&ops.delta_since(&before_la));
                let before_ver = ops;
                let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                let ops_ver = ops.delta_since(&before_ver);
                if chk == *d2 {
                    let mut rec = build_receipt(
                        config.arm.label(),
                        r,
                        fb.len(),
                        trials,
                        relations.len(),
                        sol.d_hat,
                        sol.active_rows,
                        sol.active_cols,
                        sol.active_nnz,
                        sol.max_row_weight,
                        sol.sge_eliminated_cols,
                        sol.seq_spmv_passes,
                        ops,
                        ops_setup,
                        ops_rel_start,
                        ops_la,
                        ops_ver,
                        None,
                    );
                    rec.bigray_metrics = Some(bigray_totals);
                    rec.block_b_used = sol.block_b;
                    rec.delayed_row_reductions = sol.delayed_row_reductions;
                    return Ok(rec);
                }
            } else {
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

/// Exact identical-matrix `D_cap` ablation comparing CSR Delayed-Reduction `b = 8` Block Wiedemann
/// against Frozen Round-3 `b = 4` Block Wiedemann and Frozen Round-3 Scalar (`b = 1`) on the EXACT
/// SAME harvested relation matrix (identical seed stream `seed ^ 0xE7E9_0009`!).
#[allow(clippy::too_many_arguments)]
fn solve_r4_dcap_bw8_ablation_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    d_cap: usize,
    use_signsplit_r5: bool,
    config: &R3PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    // Identical RNG stream as `FrozenR2ScalarWiedemannDcap` & `R3L4BlockWiedemannB4Dcap`!
    let mut rng = Rng64::new(seed ^ 0xE7E9_0009);
    let Some(even_model) = SplitEvenModel9::from_odd_curve(curve, fb, &mut ops) else {
        return Err(SolveError::BudgetExhausted {
            trials: 0,
            relations_collected: 0,
            ops,
        });
    };
    let (step_a, step_b, step_div) =
        build_r_adding_table(curve, d1, d2, &r, 16, &mut rng, &mut ops);
    let ops_setup = ops.delta_since(&ops_setup_start);
    let ops_rel_start = ops;

    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_div = {
        let da = curve.scalar_mul(&cur_a, d1, &mut ops);
        let db = curve.scalar_mul(&cur_b, d2, &mut ops);
        curve.add(&da, &db, &mut ops)
    };

    let mut enc = PlaceEncoder::new(mod_r, fb);
    let reg_place = PrimePlace::Deg1 {
        x: even_model.x0,
        y_canon: even_model.y0,
    };
    let mut relations = Vec::new();
    let mut trials = 0u64;
    let mut last_solve = 0usize;
    let mut ops_la = OpCounter::default();

    while trials < config.max_trials {
        let idx = (rng.next_u64() as usize) & 15;
        cur_div = curve.add(&cur_div, &step_div[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);
        if cur_div.u.deg() != 9 {
            continue;
        }
        let pade_rels = even_model.harvest_pade_relations_for_divisor(
            curve,
            &cur_div,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        for rel in pade_rels {
            let mut terms_all = rel.odd_terms;
            if rel.reg_p0_coeff != 0 {
                terms_all.push((reg_place.clone(), rel.reg_p0_coeff));
            }
            let encoded = enc.encode_terms(&terms_all);
            if !encoded.is_empty() {
                relations.push(SparseRelation {
                    alpha: cur_a,
                    beta: cur_b,
                    terms: encoded,
                });
            }
        }
        if relations.len() >= last_solve + 14
            && estimate_2core_excess(&relations) >= config.target_extra_rows as isize
        {
            last_solve = relations.len();
            let before_la = ops;
            let mut la_rng = Rng64::new(seed ^ 0x1A00_0009 ^ (relations.len() as u64));
            if use_signsplit_r5 {
                if let Some(sol) = solve_dcap_signsplit_bw8_ablation(
                    &relations,
                    enc.protected_fb_cols,
                    d_cap,
                    &mod_r,
                    &mut la_rng,
                    &mut ops,
                ) {
                    ops_la.add_assign(&ops.delta_since(&before_la));
                    let before_ver = ops;
                    let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                    let ops_ver = ops.delta_since(&before_ver);
                    if chk == *d2 {
                        let mut rec = build_receipt(
                            config.arm.label(),
                            r,
                            fb.len(),
                            trials,
                            relations.len(),
                            sol.d_hat,
                            sol.active_rows,
                            sol.active_cols,
                            sol.active_nnz,
                            sol.max_row_weight,
                            sol.sge_eliminated_cols,
                            sol.seq_spmv_passes,
                            ops,
                            ops_setup,
                            ops_rel_start,
                            ops_la,
                            ops_ver,
                            None,
                        );
                        rec.block_b_used = sol.block_b;
                        rec.delayed_row_reductions = sol.delayed_row_reductions;
                        rec.zero_mul_spmv_ops = sol.zero_mul_spmv_ops;
                        let tot =
                            (sol.unit_pos1_entries + sol.unit_neg1_entries + sol.heavy_entries)
                                .max(1);
                        rec.unit_pm1_ratio =
                            ((sol.unit_pos1_entries + sol.unit_neg1_entries) as f64) / (tot as f64);
                        return Ok(rec);
                    }
                } else {
                    ops_la.add_assign(&ops.delta_since(&before_la));
                }
            } else if let Some(sol) = solve_dcap_block_wiedemann_b8_ablation(
                &relations,
                enc.protected_fb_cols,
                d_cap,
                &mod_r,
                &mut la_rng,
                &mut ops,
            ) {
                ops_la.add_assign(&ops.delta_since(&before_la));
                let before_ver = ops;
                let chk = curve.scalar_mul(&sol.d_hat, d1, &mut ops);
                let ops_ver = ops.delta_since(&before_ver);
                if chk == *d2 {
                    let mut rec = build_receipt(
                        config.arm.label(),
                        r,
                        fb.len(),
                        trials,
                        relations.len(),
                        sol.d_hat,
                        sol.active_rows,
                        sol.active_cols,
                        sol.active_nnz,
                        sol.max_row_weight,
                        sol.sge_eliminated_cols,
                        sol.seq_spmv_passes,
                        ops,
                        ops_setup,
                        ops_rel_start,
                        ops_la,
                        ops_ver,
                        None,
                    );
                    rec.block_b_used = sol.block_b;
                    rec.delayed_row_reductions = sol.delayed_row_reductions;
                    return Ok(rec);
                }
            } else {
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }
    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

/// Receipt for Round-4 Order-Free (`r_opt = None`) Unimodular-SGE Multi-Target Descent (`K in {1, 4, 16, 32}`).
#[derive(Clone, Debug)]
pub struct R4OrderFreeMultiTargetReceipt {
    pub p: u64,
    pub k_targets: usize,
    pub recovered_order: U256,
    pub d_hats: Vec<U256>,
    pub all_verified: bool,
    pub fb_size: usize,
    pub known_places_count: usize,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub cold_order_kernel_fpm: u64,
    pub cold_la_fpm: u64,
    pub cold_block_b: usize,
    pub cold_block_spmv_passes: usize,
    pub tree_1lp_bridges_resolved: usize,
    pub total_descent_fpm: u64,
    pub mean_marginal_descent_fpm: f64,
    pub total_fpm: u64,
    pub amortized_fpm_per_target: f64,
}

/// **Round-4 Order-Free (`r_opt = None`) Unimodular-SGE Multi-Target Algebraic Descent (`K in {1, 4, 16, 32}`)**:
/// 1. Harvests pure-FB integer relations via 2D Bi-Gray Split-Even Padé (`fused_bigray_pade_deg9_sieve`)
///    on 10-point FB sums (zero `D_1` walk!).
/// 2. Compresses the integer lattice over `Z` using **Unimodular `+-1` Markowitz SGE** (`SL(Z)` exact
///    determinant preservation!) BEFORE running Multi-Prime CRT Sparse Wiedemann determinant GCD!
/// 3. Extracts the full FB + LP discrete-log table via **Unimodular SGE + Delayed-Reduction `b = 8`
///    Block Wiedemann + Reverse Back-Substitution** (`solve_full_fb_kernel_sge_b8`)!
/// 4. Descends all `K` independent coordinate-only targets `Q_0..Q_{K-1}` via **Zero-Walk Algebraic
///    2-Level `1LP` Tree Descent** (alternating `Q + a * D_1` and `2*Q + a * D_1` under 2D Bi-Gray
///    Padé, resolving 2-level `1LP` collisions immediately with zero extra linear algebra!).
pub fn solve_r4_order_free_multi_target_descent(
    curve: &HypCurve9,
    d1: &Div9,
    targets: &[Div9],
    max_trials: u64,
    seed: u64,
) -> Result<R4OrderFreeMultiTargetReceipt, SolveError> {
    let mut ops = OpCounter::default();
    if !curve.is_valid_divisor(d1, &mut ops) || curve.is_zero(d1) {
        return Err(SolveError::InvalidDivisor);
    }
    for q in targets {
        if !curve.is_valid_divisor(q, &mut ops) {
            return Err(SolveError::InvalidDivisor);
        }
    }
    let fb = curve.factor_base_deg1(&mut ops);
    let Some(even_model) = SplitEvenModel9::from_odd_curve(curve, &fb, &mut ops) else {
        return Err(SolveError::BudgetExhausted {
            trials: 0,
            relations_collected: 0,
            ops,
        });
    };
    let full_fb = is_full_rational_fb(curve, &fb);
    let w_even = if full_fb {
        compute_weierstrass_even(&even_model, curve, &mut ops)
    } else {
        Vec::new()
    };
    let frob_chain = FixedPFrobeniusChain::new(curve.fp.p);
    let mut rng = Rng64::new(seed ^ 0x04F4_0009);

    let fb_divs: Vec<Div9> = fb
        .iter()
        .map(|&(x, y)| curve.deg1_divisor(x, y, &mut ops))
        .collect();
    let reg_place = PrimePlace::Deg1 {
        x: even_model.x0,
        y_canon: even_model.y0,
    };

    let mut place_map: HashMap<PrimePlace, usize> = HashMap::new();
    let mut next_col = 0usize;
    for &(x, y) in &fb {
        place_map.insert(PrimePlace::Deg1 { x, y_canon: y }, next_col);
        next_col += 1;
    }
    let protected_fb_cols = fb.len();

    let mut int_pure_rels: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut d1_bridge_rels: Vec<(i64, Vec<(usize, i64)>)> = Vec::new();
    let mut trials = 0u64;
    let mut la_ops = OpCounter::default();

    // Step 1A: Harvest `>= 12` zero-walk algebraic `D_1`-bridging relations via 2D Bi-Gray Padé
    // on `{D_1, 2*D_1, 4*D_1, 8*D_1} + P_i (+ P_j)` (dyadic doubling basis + FB tree, ZERO sequential walk!).
    let d1_2 = curve.double(d1, &mut ops);
    let d1_4 = curve.double(&d1_2, &mut ops);
    let d1_8 = curve.double(&d1_4, &mut ops);
    let dyadic_d1: [(i64, Div9); 4] = [(1, d1.clone()), (2, d1_2), (4, d1_4), (8, d1_8)];
    let mut bridge_step = 0usize;
    while d1_bridge_rels.len() < 12 && trials < max_trials / 4 {
        let s = bridge_step;
        bridge_step += 1;
        let (cur_a, ref base_d) = dyadic_d1[s & 3];
        let k_shift = s >> 2;
        let fi = k_shift % fb_divs.len();
        let fj_opt = if k_shift >= fb_divs.len() {
            Some((k_shift / fb_divs.len() - 1) % fb_divs.len())
        } else {
            None
        };
        let mut d_hub = curve.add(base_d, &fb_divs[fi], &mut ops);
        if let Some(fj) = fj_opt {
            d_hub = curve.add(&d_hub, &fb_divs[fj], &mut ops);
        }
        if d_hub.u.deg() != 9 {
            continue;
        }
        let (pade_rels, _) = fused_bigray_pade_deg9_sieve_with_weierstrass(
            &even_model,
            &[],
            false,
            curve,
            &d_hub,
            &fb,
            false,
            &frob_chain,
            4,
            24,
            10,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        for rel in pade_rels {
            let mut mp: BTreeMap<usize, i64> = BTreeMap::new();
            *mp.entry(fi).or_insert(0) += 1;
            if let Some(fj) = fj_opt {
                *mp.entry(fj).or_insert(0) += 1;
            }
            for (pl, c) in rel.odd_terms {
                let col = *place_map.entry(pl).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(col).or_insert(0) += c;
            }
            if rel.reg_p0_coeff != 0 {
                let rcol = *place_map.entry(reg_place.clone()).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(rcol).or_insert(0) += rel.reg_p0_coeff;
            }
            let row: Vec<(usize, i64)> = mp.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() {
                d1_bridge_rels.push((cur_a, row));
            }
        }
    }

    // Step 1B: Harvest pure-FB integer relations via 2D Bi-Gray Padé on 10-point FB sums,
    // compress via Unimodular `+-1` Markowitz SGE over `Z`, recover exact `r` via CRT Wiedemann
    // determinant GCD, and extract full FB+LP log database via SGE + Delayed `b = 8` Block Wiedemann!
    let mut recovered_r: Option<U256> = None;
    let mut known_logs_col: HashMap<usize, U256> = HashMap::new();
    let mut cold_block_b = 4usize;
    let mut cold_block_spmv = 0usize;
    let mut sge_orig_cols = 0usize;
    let mut sge_core_cols = 0usize;
    let mut last_check = 0usize;

    while trials < max_trials {
        let mut hub_div = curve.zero();
        let mut hub_terms: BTreeMap<usize, i64> = BTreeMap::new();
        for _ in 0..10 {
            let fi = (rng.next_u64() as usize) % fb_divs.len();
            hub_div = curve.add(&hub_div, &fb_divs[fi], &mut ops);
            *hub_terms.entry(fi).or_insert(0) += 1;
        }
        if hub_div.u.deg() != 9 {
            continue;
        }
        let (pade_rels, _) = fused_bigray_pade_deg9_sieve_with_weierstrass(
            &even_model,
            &[],
            false,
            curve,
            &hub_div,
            &fb,
            false,
            &frob_chain,
            4,
            24,
            12,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        for rel in pade_rels {
            let mut mp = hub_terms.clone();
            for (pl, c) in rel.odd_terms {
                let col = *place_map.entry(pl).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(col).or_insert(0) += c;
            }
            if rel.reg_p0_coeff != 0 {
                let rcol = *place_map.entry(reg_place.clone()).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(rcol).or_insert(0) += rel.reg_p0_coeff;
            }
            let row: Vec<(usize, i64)> = mp.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() {
                int_pure_rels.push(row);
            }
        }

        if int_pure_rels.len() >= last_check + 18 {
            // **Unimodular `+-1` Markowitz SGE over `Z`**: exact determinant-preserving compression!
            let int_sparse: Vec<IntRelation> = int_pure_rels
                .iter()
                .map(|t| IntRelation {
                    alpha: U256::ZERO,
                    beta: U256::ZERO,
                    terms: t.clone(),
                })
                .collect();
            let prot = vec![false; next_col];
            let sge_z = markowitz_sge_reduce(&int_sparse, next_col, None, &prot, 4, 4, 24);
            let core_cols = sge_z.core_cols;
            let core_rows: Vec<Vec<(usize, i64)>> =
                sge_z.core_rows.into_iter().map(|r| r.terms).collect();

            if core_cols >= 5 && core_rows.len() >= core_cols + 6 {
                last_check = int_pure_rels.len();
                let before_la = ops;
                if recovered_r.is_none() {
                    let subs = extract_nonsingular_square_submatrices(
                        &core_rows,
                        core_cols,
                        3,
                        seed ^ (int_pure_rels.len() as u64),
                        &mut ops,
                    );
                    if subs.len() >= 2 {
                        let mut g_det = BigUint::zero();
                        for (si, sub) in subs.iter().enumerate() {
                            if let Some(d_abs) = exact_abs_det_crt_wiedemann(
                                sub,
                                core_cols,
                                seed ^ (si as u64) ^ 0x7777,
                                &mut ops,
                            ) {
                                if !d_abs.is_zero() {
                                    g_det = if g_det.is_zero() {
                                        d_abs
                                    } else {
                                        BigUint::gcd(g_det, d_abs)
                                    };
                                }
                            }
                        }
                        if !g_det.is_zero()
                            && curve.is_zero(&curve.scalar_mul_big(&g_det, d1, &mut ops))
                        {
                            if let Some(mut ord_u256) = g_det.to_u256_checked() {
                                let facs = factor_u256(ord_u256);
                                for (pf, exp) in facs {
                                    for _ in 0..exp {
                                        let (cand, _) = ord_u256.div_rem(&pf);
                                        if curve.is_zero(&curve.scalar_mul(&cand, d1, &mut ops)) {
                                            ord_u256 = cand;
                                        } else {
                                            break;
                                        }
                                    }
                                }
                                if ord_u256 > U256::from_u64(2)
                                    && is_prime_u256(ord_u256)
                                    && HypCurve9::validate_factor_base_size(fb.len(), ord_u256)
                                        .is_ok()
                                {
                                    recovered_r = Some(ord_u256);
                                    sge_orig_cols = next_col;
                                    sge_core_cols = core_cols;
                                }
                            }
                        }
                    }
                }

                if let Some(r_found) = recovered_r {
                    let mod_r = ModR::new(r_found);
                    let mut la_rng = Rng64::new(seed ^ 0xB800_0009 ^ (int_pure_rels.len() as u64));
                    if let Some((logs_map, bw_sol)) = solve_full_fb_kernel_sge_b8(
                        &int_pure_rels,
                        &d1_bridge_rels,
                        next_col,
                        &mod_r,
                        &mut la_rng,
                        &mut ops,
                    ) {
                        if (0..protected_fb_cols).all(|c| logs_map.contains_key(&c)) {
                            known_logs_col = logs_map;
                            cold_block_b = bw_sol.block_b;
                            cold_block_spmv = bw_sol.seq_spmv_passes;
                            sge_orig_cols = bw_sol.orig_cols;
                            sge_core_cols = bw_sol.active_cols;
                            la_ops.add_assign(&ops.delta_since(&before_la));
                            break;
                        }
                    }
                }
                la_ops.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    let Some(r_found) = recovered_r else {
        return Err(SolveError::BudgetExhausted {
            trials,
            relations_collected: int_pure_rels.len(),
            ops,
        });
    };
    if known_logs_col.is_empty() {
        return Err(SolveError::BudgetExhausted {
            trials,
            relations_collected: int_pure_rels.len(),
            ops,
        });
    }

    let cold_order_kernel_fpm = ops.fpm();
    let cold_la_fpm = la_ops.fpm();
    let mod_r = ModR::new(r_found);

    let mut known_place_logs: HashMap<PrimePlace, U256> = HashMap::new();
    for (pl, &col) in &place_map {
        if let Some(&lv) = known_logs_col.get(&col) {
            known_place_logs.insert(pl.clone(), lv);
        }
    }

    // Step 2: **Zero-Walk Algebraic 2-Level `1LP` Tree Target Descent** across all `K` targets!
    // Alternates `b_q = 1` (`Q + a * D_1`) and `b_q = 2` (`2*Q + a * D_1`) under 2D Bi-Gray Padé:
    // - Direct `0`-unknown split immediately yields `log(Q)`!
    // - `1`-unknown split on LP `L` records `log(L) = q_coeff * log(Q) + const_term`; a second hit on
    //   `L` with a distinct `q_coeff` eliminates `L` algebraically in 2 levels and recovers `log(Q)`!
    let before_descents = ops;
    let mut d_hats = Vec::with_capacity(targets.len());
    let mut tree_1lp_bridges_resolved = 0usize;

    for (t_idx, target_q) in targets.iter().enumerate() {
        if curve.is_zero(target_q) {
            d_hats.push(U256::ZERO);
            continue;
        }
        let target_2q = curve.double(target_q, &mut ops);
        let mut t_rng = Rng64::new(seed ^ 0xDE5C_4409 ^ (t_idx as u64));
        let mut found_d: Option<U256> = None;
        let mut lp_bridge_map: HashMap<PrimePlace, (U256, U256)> = HashMap::new();
        let mut d_trials = 0u64;

        let n_fb_d = fb_divs.len();
        let fb_logs_vec: Vec<U256> = (0..n_fb_d)
            .map(|fi| known_logs_col.get(&fi).copied().unwrap_or(U256::ZERO))
            .collect();

        // **Zero-Walk Level-0/1/2 Algebraic FB-Tree Descent** (ZERO `scalar_mul(&a_rand, d1)` & ZERO walk!):
        // Level-0: `Q` and `2*Q` directly (`0` group ops!)
        // Level-1: `Q + P_i` and `2*Q + P_i` (`1` deg-1 Cantor add!)
        // Level-2: `Q + P_i + P_j` and `2*Q + P_i + P_j` (`1` deg-1 Cantor add from cached prefix!)
        let mut d_pref_key = usize::MAX;
        let mut d_pref_div = curve.zero();
        let mut d_pref_log = U256::ZERO;

        for step in 0..80_000u64 {
            let s_idx = step as usize;
            let (b_q_u64, comb, shift_log) = if s_idx == 0 {
                (1u64, target_q.clone(), U256::ZERO)
            } else if s_idx == 1 {
                (2u64, target_2q.clone(), U256::ZERO)
            } else {
                let k_idx = s_idx - 2;
                let j_fb = k_idx % n_fb_d;
                let p_key = k_idx / n_fb_d;
                let b_q_u = if (p_key & 1) == 0 { 1u64 } else { 2u64 };
                let layer = p_key >> 1;
                if p_key != d_pref_key {
                    d_pref_key = p_key;
                    let mut acc = if b_q_u == 1 {
                        target_q.clone()
                    } else {
                        target_2q.clone()
                    };
                    let mut acc_log = U256::ZERO;
                    let mut rem_l = layer;
                    while rem_l > 0 {
                        let fi = (rem_l - 1) % n_fb_d;
                        acc = curve.add(&acc, &fb_divs[fi], &mut ops);
                        acc_log = mod_r.add(acc_log, fb_logs_vec[fi]);
                        rem_l = (rem_l - 1) / n_fb_d;
                    }
                    d_pref_div = acc;
                    d_pref_log = acc_log;
                }
                let comb_d = curve.add(&d_pref_div, &fb_divs[j_fb], &mut ops);
                let s_log = mod_r.add(d_pref_log, fb_logs_vec[j_fb]);
                (b_q_u, comb_d, s_log)
            };
            let b_q = mod_r.from_u64(b_q_u64);
            if comb.u.deg() != 9 {
                continue;
            }

            let (pade_rels, _) = fused_bigray_pade_deg9_sieve_with_weierstrass(
                &even_model,
                &w_even,
                true,
                curve,
                &comb,
                &fb,
                full_fb,
                &frob_chain,
                3,
                20,
                8,
                SplitMode::EngeGaudryB2,
                &mut t_rng,
                &mut d_trials,
                &mut ops,
            );
            for rel in pade_rels {
                // `b_q * log(Q) + shift_log + sum c_i log(P_i) + reg * log(P_0) == 0 (mod r)`.
                let mut known_sum = shift_log;
                if rel.reg_p0_coeff != 0 {
                    if let Some(&lv) = known_place_logs.get(&reg_place) {
                        known_sum =
                            mod_r.add(known_sum, mod_r.mul(mod_r.from_i64(rel.reg_p0_coeff), lv));
                    } else {
                        continue;
                    }
                }
                let mut unk: Vec<(PrimePlace, i64)> = Vec::new();
                for (pl, c) in rel.odd_terms {
                    if let Some(&lv) = known_place_logs.get(&pl) {
                        known_sum = mod_r.add(known_sum, mod_r.mul(mod_r.from_i64(c), lv));
                    } else {
                        unk.push((pl, c));
                    }
                }
                if unk.is_empty() {
                    if let Some(inv_b) = mod_r.inv(b_q) {
                        let cand = mod_r.mul(mod_r.neg(known_sum), inv_b);
                        if curve.scalar_mul(&cand, d1, &mut ops) == *target_q {
                            found_d = Some(cand);
                            break;
                        }
                    }
                } else if unk.len() == 1 {
                    let (ref lp, c_i64) = unk[0];
                    if let Some(inv_c) = mod_r.inv(mod_r.from_i64(c_i64)) {
                        let neg_inv_c = mod_r.neg(inv_c);
                        let q_coeff = mod_r.mul(neg_inv_c, b_q);
                        let const_term = mod_r.mul(neg_inv_c, known_sum);
                        if let Some(&(prev_qc, prev_ct)) = lp_bridge_map.get(lp) {
                            let dq = mod_r.sub(prev_qc, q_coeff);
                            if let Some(inv_dq) = mod_r.inv(dq) {
                                let cand = mod_r.mul(mod_r.sub(const_term, prev_ct), inv_dq);
                                if curve.scalar_mul(&cand, d1, &mut ops) == *target_q {
                                    tree_1lp_bridges_resolved += 1;
                                    found_d = Some(cand);
                                    break;
                                }
                            }
                        } else {
                            lp_bridge_map.insert(lp.clone(), (q_coeff, const_term));
                        }
                    }
                }
            }
            if found_d.is_some() {
                break;
            }
        }
        let Some(d_k) = found_d else {
            return Err(SolveError::BudgetExhausted {
                trials: trials + d_trials,
                relations_collected: int_pure_rels.len(),
                ops,
            });
        };
        // Enrich `known_place_logs` with any 1LP bridges resolved for this target (zero extra cost)!
        for (lp, (qc, ct)) in lp_bridge_map {
            let lp_log = mod_r.add(mod_r.mul(qc, d_k), ct);
            known_place_logs.entry(lp).or_insert(lp_log);
        }
        d_hats.push(d_k);
    }

    let total_descent_fpm = ops.delta_since(&before_descents).fpm();
    let total_fpm = ops.fpm();
    let k_len = targets.len().max(1) as f64;
    let all_verified = d_hats.len() == targets.len()
        && targets
            .iter()
            .zip(d_hats.iter())
            .all(|(q, d_k)| curve.scalar_mul(d_k, d1, &mut ops) == *q);

    Ok(R4OrderFreeMultiTargetReceipt {
        p: curve.fp.p,
        k_targets: targets.len(),
        recovered_order: r_found,
        d_hats,
        all_verified,
        fb_size: fb.len(),
        known_places_count: known_place_logs.len(),
        sge_orig_cols,
        sge_core_cols,
        cold_order_kernel_fpm,
        cold_la_fpm,
        cold_block_b,
        cold_block_spmv_passes: cold_block_spmv,
        tree_1lp_bridges_resolved,
        total_descent_fpm,
        mean_marginal_descent_fpm: (total_descent_fpm as f64) / k_len,
        total_fpm,
        amortized_fpm_per_target: (total_fpm as f64) / k_len,
    })
}
