//! Pure Index Calculus Coordinate-Only Genus-9 HECDLP Solver (`ZERO` non-IC subroutines!):
//! - Frozen Round-1 Pure-IC Baselines:
//!   - `FrozenR1B1Ic` (Pellet + `x^p mod u` + CZ over deg-1 FB)
//!   - `FrozenR1Quad2LpIc` (Frobenius composition chain `Quad-2LP` + Implicit 2-Core Wiedemann)
//!   - `FrozenR1EngeGaudryB2Ic` (Frobenius composition chain `B=2` + Implicit 2-Core Wiedemann)
//!   - `FrozenR1OddPencilSieveIc` (Odd-model degree-10 function pencil + Implicit 2-Core Wiedemann)
//! - Round-2 Pure-IC Leads:
//!   - `R2L1EvenPadeSieve` (Split even-model `Y^2 = F_{20}(X)` Half-GCD degree-`<= 9` Padé norms)
//!   - `R2L2RemainderTreeBatch` (Bernstein `P_B(x) mod T_U` batch smoothness oracle)
//!   - `R2L3GrayCodePadeSieve` (Rank-1 Gray-code sliding-window Padé sieve)
//!   - `R2L4BoundedContractDcap(usize)` (`D_cap in {2, 3, 4}` 2-core graph contraction + Sparse Wiedemann)
//!   - `R2L4OrderFreeCrtWiedemann` (`r = None`: recovers exact subgroup order from integer relation
//!     lattice via Multi-Prime CRT Sparse Wiedemann determinants, then solves `[d_hat] D_1 == D_2`!)

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::even_pade::{GrayCodeSieveMetrics, SplitEvenModel9};
use crate::field::OpCounter;
use crate::jacobian::{CurvePolicyError, Div9, HypCurve9};
use crate::splitting::{
    split_divisor, split_polynomial_divisor, PrimePlace, RemainderTreeOracle, SplitMode,
};
use crate::u256::{factor_u256, is_prime_u256, BigUint, ModR, Rng64, U256};
use crate::wiedemann::{
    exact_abs_det_crt_wiedemann, extract_nonsingular_square_submatrices,
    solve_bounded_2core_wiedemann, SparseRelation,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcArm {
    FrozenR1B1Ic,
    FrozenR1Quad2LpIc,
    FrozenR1EngeGaudryB2Ic,
    FrozenR1OddPencilSieveIc,
    R2L1EvenPadeSieve,
    R2L2RemainderTreeBatch,
    R2L3GrayCodePadeSieve,
    R2L4BoundedContractDcap(usize),
    R2L4OrderFreeCrtWiedemann,
}

impl PureIcArm {
    pub fn label(self) -> String {
        match self {
            Self::FrozenR1B1Ic => "Frozen-R1-B1-IC".into(),
            Self::FrozenR1Quad2LpIc => "Frozen-R1-Quad2LP-IC".into(),
            Self::FrozenR1EngeGaudryB2Ic => "Frozen-R1-EngeGaudry-B2-IC".into(),
            Self::FrozenR1OddPencilSieveIc => "Frozen-R1-OddPencilSieve-IC".into(),
            Self::R2L1EvenPadeSieve => "R2-L1-EvenPade-Deg9-IC".into(),
            Self::R2L2RemainderTreeBatch => "R2-L2-RemainderTree-Batch-IC".into(),
            Self::R2L3GrayCodePadeSieve => "R2-L3-GrayCode-PadeSieve-IC".into(),
            Self::R2L4BoundedContractDcap(d) => format!("R2-L4-BoundedContract-Dcap{}-IC", d),
            Self::R2L4OrderFreeCrtWiedemann => "R2-L4-OrderFree-CRT-Wiedemann-IC".into(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct PureIcConfig {
    pub arm: PureIcArm,
    pub max_trials: u64,
    pub target_extra_rows: usize,
    pub batch_size_m: usize,
}

impl PureIcConfig {
    pub fn default_for(arm: PureIcArm, max_trials: u64) -> Self {
        Self {
            arm,
            max_trials,
            target_extra_rows: 16,
            batch_size_m: 16,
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
    pub ops_total: OpCounter,
    pub ops_setup: OpCounter,
    pub ops_relation: OpCounter,
    pub ops_la: OpCounter,
    pub ops_verify: OpCounter,
    pub gray_metrics: Option<GrayCodeSieveMetrics>,
}

/// Public coordinate-only Pure-IC solver entry point for `Jac(C_9)(F_p)`.
/// Receives ONLY `(curve, d1, d2, r_opt, config, seed)` — ZERO secret scalar input.
/// When `config.arm == R2L4OrderFreeCrtWiedemann`, `r_opt` may be `None` (true Order-Free HECDLP!).
pub fn solve(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r_opt: Option<U256>,
    config: &PureIcConfig,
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

    if config.arm == PureIcArm::R2L4OrderFreeCrtWiedemann {
        return solve_order_free_crt_wiedemann(curve, d1, d2, config, seed, ops, ops_setup_start);
    }

    let Some(r) = r_opt else {
        return Err(SolveError::InvalidOrder);
    };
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
            ops_total: ops,
            ops_setup: ops,
            ops_relation: OpCounter::default(),
            ops_la: OpCounter::default(),
            ops_verify: OpCounter::default(),
            gray_metrics: None,
        });
    }

    match config.arm {
        PureIcArm::FrozenR1B1Ic => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            SplitMode::BaselineB1PelletCz,
            1,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        PureIcArm::FrozenR1Quad2LpIc => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            SplitMode::Quad2Lp,
            1,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        PureIcArm::FrozenR1EngeGaudryB2Ic => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            SplitMode::EngeGaudryB2,
            1,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        PureIcArm::FrozenR1OddPencilSieveIc => {
            solve_odd_pencil_sieve_ic(curve, d1, d2, r, &fb, 1, config, seed, ops, ops_setup_start)
        }
        PureIcArm::R2L1EvenPadeSieve => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            1,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        PureIcArm::R2L2RemainderTreeBatch => {
            solve_remainder_tree_batch_ic(curve, d1, d2, r, &fb, config, seed, ops, ops_setup_start)
        }
        PureIcArm::R2L3GrayCodePadeSieve => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            true,
            2,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        PureIcArm::R2L4BoundedContractDcap(d_cap) => solve_even_pade_ic(
            curve,
            d1,
            d2,
            r,
            &fb,
            false,
            d_cap,
            config,
            seed,
            ops,
            ops_setup_start,
        ),
        PureIcArm::R2L4OrderFreeCrtWiedemann => unreachable!(),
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
fn solve_walk_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    mode: SplitMode,
    d_cap: usize,
    config: &PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x1C09_2026_1208);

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
    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut trials = 0u64;
    let mut last_solve = 0usize;
    let mut ops_la = OpCounter::default();

    while trials < config.max_trials {
        trials += 1;
        let idx = (rng.next_u64() as usize) & 31;
        cur_div = curve.add(&cur_div, &step_div[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);
        if cur_div.u.deg() <= 0 {
            continue;
        }
        if let Some(dec) = split_divisor(curve, &cur_div, mode, &mut rng, &mut ops) {
            let terms = enc.encode_terms(&dec.terms);
            relations.push(SparseRelation {
                alpha: mod_r.neg(cur_a),
                beta: mod_r.neg(cur_b),
                terms,
            });
            if relations.len() >= last_solve + 12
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
                            sol,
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
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: relations.len(),
        ops,
    })
}

/// Frozen Round-1 Odd-Model Degree-10 Function-Pencil Sieve baseline (`R_t = (f_{19} - (v + t u)^2)/u`).
#[allow(clippy::too_many_arguments)]
fn solve_odd_pencil_sieve_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    d_cap: usize,
    config: &PureIcConfig,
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
        // Odd-model degree-10 pencil R_t(x) = (f_{19} - (v + t u)^2) / u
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
        for (i, &(_x_i, y_i)) in fb.iter().enumerate() {
            if inv_u[i] == 0 {
                continue;
            }
            let tp = fp.mul(fp.sub(y_i, v_vals[i], &mut ops), inv_u[i], &mut ops) as usize;
            buckets[tp].push((i, 1));
            let tn = fp.mul(
                fp.sub(fp.neg(y_i, &mut ops), v_vals[i], &mut ops),
                inv_u[i],
                &mut ops,
            ) as usize;
            buckets[tn].push((i, -1));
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

        for (tested, (_m, t)) in cands.into_iter().enumerate() {
            if tested >= 16 || hub_hits >= 4 || trials >= config.max_trials {
                break;
            }
            trials += 1;
            let v_t = cur_div
                .v
                .add(&cur_div.u.scale(t, fp, &mut ops), fp, &mut ops);
            let mut q_res = r0.sub(&two_v.scale(t, fp, &mut ops), fp, &mut ops).sub(
                &cur_div.u.scale(fp.sqr(t, &mut ops), fp, &mut ops),
                fp,
                &mut ops,
            );
            let hits = &buckets[t as usize];
            let mut ok = true;
            for &(fi, _) in hits {
                let (qn, rv) = q_res.div_rem_linear(fb[fi].0, fp, &mut ops);
                if rv != 0 {
                    ok = false;
                    break;
                }
                q_res = qn;
            }
            if !ok {
                continue;
            }
            let qm = q_res.monic(fp, &mut ops);
            let Some(dec) = split_polynomial_divisor(
                curve,
                &qm,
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
                        sol,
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

/// **R2-L1 / R2-L3 / R2-L4**: Balanced Split Even-Model (`Y^2 = F_{20}(X)`) Padé Degree-`<= 9`
/// Residual Norm Splitting & Optional Rank-1 Gray-Code Sieve + Bounded-Degree `D_cap` 2-Core Wiedemann!
#[allow(clippy::too_many_arguments)]
fn solve_even_pade_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    use_gray_sieve: bool,
    d_cap: usize,
    config: &PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0xE7E9_0009 ^ if use_gray_sieve { 0x64A7 } else { 0 });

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

        // First test the divisor itself (zero extra cost if we only do Padé, or harvest all 5 Half-GCD deg<=9 norms!).
        let pade_rels = if use_gray_sieve {
            let (mut rels_g, gm) = even_model.gray_code_pade_sieve(
                curve,
                &cur_div,
                fb,
                4,
                8,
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
            // Also harvest the 5 exact Half-GCD degree <= 9 convergents!
            let direct = even_model.harvest_pade_relations_for_divisor(
                curve,
                &cur_div,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            rels_g.extend(direct);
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
            let mut terms_raw = rel.odd_terms;
            if rel.reg_p0_coeff != 0 {
                terms_raw.push((reg_place.clone(), rel.reg_p0_coeff));
            }
            let encoded = enc.encode_terms(&terms_raw);
            if !encoded.is_empty() {
                // Exact principal-divisor identity: D_odd + sum(odd_terms) + reg_p0_coeff * [P_0 - inf] == 0!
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
                        sol,
                        ops,
                        ops_setup,
                        ops_rel_start,
                        ops_la,
                        ops_ver,
                        if use_gray_sieve {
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

/// **R2-L2**: End-to-End HECDLP using Bernstein Subproduct / Remainder-Tree Batch Smoothness Oracle
/// (`P_B(x) mod T_U` over batches of `M` Padé degree-`<= 9` residuals)!
#[allow(clippy::too_many_arguments)]
fn solve_remainder_tree_batch_ic(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    fb: &[(u64, u64)],
    config: &PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0xBE49_0009);
    let oracle = RemainderTreeOracle::build(fb, &curve.fp, &mut ops);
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
        let batch_res =
            oracle.batch_split_candidates(curve, &batch_polys, true, &mut rng, &mut ops);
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
                        sol,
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

/// **R2-L4 Part 2: Order-Free HECDLP via Multi-Prime CRT Sparse-Wiedemann Exact Determinants!**
/// Receives ONLY `(curve, d1, d2, config, seed)` — **ZERO knowledge of `#Jac(C_9)(F_p)` or `r`!!**
/// 1. Collects pure integer relations over `Z` (using small integer combinations of `FB`, `D_1`, `D_2`
///    and split even-model Padé degree-`<= 9` norms),
/// 2. Extracts nonsingular square submatrices `A_1, A_2, A_3` of the 2-core integer relation lattice,
/// 3. Computes exact `|det(A_j)|` via Multi-Prime CRT Sparse Wiedemann (`61`-bit primes),
/// 4. Takes `N = gcd(|det(A_1)|, |det(A_2)|, |det(A_3)|)`, verifies `[N] D_1 == 0`, and strips
///    cofactor prime divisors while `[N/q] D_1 == 0` to discover the EXACT subgroup order `r = ord(D_1)`,
/// 5. Immediately solves the already-collected relations modulo `r` via Bounded-Degree `D_cap` 2-Core
///    Sparse Wiedemann and verifies `[d_hat] D_1 == D_2` directly on `Jac(C_9)(F_p)`!
fn solve_order_free_crt_wiedemann(
    curve: &HypCurve9,
    d1: &Div9,
    d2: &Div9,
    config: &PureIcConfig,
    seed: u64,
    mut ops: OpCounter,
    ops_setup_start: OpCounter,
) -> Result<PureIcReceipt, SolveError> {
    let mut rng = Rng64::new(seed ^ 0x0F4E_2026);
    let fb = curve.factor_base_deg1(&mut ops);
    let Some(even_model) = SplitEvenModel9::from_odd_curve(curve, &fb, &mut ops) else {
        return Err(SolveError::BudgetExhausted {
            trials: 0,
            relations_collected: 0,
            ops,
        });
    };

    // Build 16 small-integer random combinations of FB points + (d1, d2) so integer entries stay small!
    let mut fb_divs = Vec::with_capacity(fb.len());
    for &(x, y) in &fb {
        fb_divs.push(curve.deg1_divisor(x, y, &mut ops));
    }
    let ops_setup = ops.delta_since(&ops_setup_start);
    let ops_rel_start = ops;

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

    type FullIntRel = (i64, i64, Vec<(usize, i64)>);
    // Store ALL integer relations as `(alpha_i64, beta_i64, terms: Vec<(usize, i64)>)`.
    let mut int_pure_rels: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut int_all_rels: Vec<FullIntRel> = Vec::new();
    let mut trials = 0u64;
    let mut ops_la = OpCounter::default();

    // First harvest 6 target-bridging integer relations with small integer `(alpha, beta) in [1..=8]`.
    let mut target_rels = 0usize;
    let mut cur_a = 1i64;
    let mut cur_b = 0i64;
    let mut cur_d = d1.clone();
    while target_rels < 6 && trials < config.max_trials / 4 {
        let step_choice = rng.next_bounded(3);
        if step_choice == 0 {
            cur_d = curve.add(&cur_d, d1, &mut ops);
            cur_a += 1;
        } else if step_choice == 1 {
            cur_d = curve.add(&cur_d, d2, &mut ops);
            cur_b += 1;
        } else {
            let fi = (rng.next_u64() as usize) % fb_divs.len();
            let d_hub = curve.add(&cur_d, &fb_divs[fi], &mut ops);
            if d_hub.u.deg() == 9 {
                let pade = even_model.harvest_pade_relations_for_divisor(
                    curve,
                    &d_hub,
                    SplitMode::EngeGaudryB2,
                    &mut rng,
                    &mut trials,
                    &mut ops,
                );
                for rel in pade {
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
                        let col = place_map[&reg_place];
                        *mp.entry(col).or_insert(0) += rel.reg_p0_coeff;
                    }
                    let terms: Vec<(usize, i64)> =
                        mp.into_iter().filter(|&(_, v)| v != 0).collect();
                    int_all_rels.push((cur_a, cur_b, terms));
                    target_rels += 1;
                }
            }
            continue;
        }
        if cur_d.u.deg() == 9 {
            let pade = even_model.harvest_pade_relations_for_divisor(
                curve,
                &cur_d,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            for rel in pade {
                let mut mp: BTreeMap<usize, i64> = BTreeMap::new();
                for (pl, c) in rel.odd_terms {
                    let col = *place_map.entry(pl).or_insert_with(|| {
                        let id = next_col;
                        next_col += 1;
                        id
                    });
                    *mp.entry(col).or_insert(0) += c;
                }
                if rel.reg_p0_coeff != 0 {
                    let col = place_map[&reg_place];
                    *mp.entry(col).or_insert(0) += rel.reg_p0_coeff;
                }
                let terms: Vec<(usize, i64)> = mp.into_iter().filter(|&(_, v)| v != 0).collect();
                int_all_rels.push((cur_a, cur_b, terms));
                target_rels += 1;
            }
        }
    }

    // Now harvest pure FB+LP integer relations (`alpha = 0, beta = 0`) using random small sums of FB points!
    let mut last_check = 0usize;
    while trials < config.max_trials {
        // Build a degree-9 sum of 10 random signed FB points (tracking exact small integer coefficients!).
        let mut hub_div = curve.zero();
        let mut hub_fb_counts: BTreeMap<usize, i64> = BTreeMap::new();
        for _ in 0..10 {
            let fi = (rng.next_u64() as usize) % fb_divs.len();
            if (rng.next_u64() & 1) == 0 {
                hub_div = curve.add(&hub_div, &fb_divs[fi], &mut ops);
                *hub_fb_counts.entry(fi).or_insert(0) += 1;
            } else {
                let neg_p = curve.neg(&fb_divs[fi], &mut ops);
                hub_div = curve.add(&hub_div, &neg_p, &mut ops);
                *hub_fb_counts.entry(fi).or_insert(0) -= 1;
            }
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
            let mut mp = hub_fb_counts.clone();
            for (pl, c) in rel.odd_terms {
                let col = *place_map.entry(pl).or_insert_with(|| {
                    let id = next_col;
                    next_col += 1;
                    id
                });
                *mp.entry(col).or_insert(0) += c;
            }
            if rel.reg_p0_coeff != 0 {
                let col = place_map[&reg_place];
                *mp.entry(col).or_insert(0) += rel.reg_p0_coeff;
            }
            let terms: Vec<(usize, i64)> = mp.into_iter().filter(|&(_, v)| v != 0).collect();
            if !terms.is_empty() {
                int_pure_rels.push(terms.clone());
                int_all_rels.push((0, 0, terms));
            }
        }

        // Once the pure integer 2-core has >= 18 excess rows, extract exact order via Multi-Prime CRT Wiedemann!
        if int_pure_rels.len() >= last_check + 20 {
            let (core_rows, core_cols) = prune_int_2core(&int_pure_rels);
            if core_cols > 0 && core_rows.len() >= core_cols + 18 {
                last_check = int_pure_rels.len();
                let before_la = ops;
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
                    // Check if `[g_det] D_1 == 0` on Jac(C_9)(F_p)!
                    if !g_det.is_zero()
                        && curve.is_zero(&curve.scalar_mul_big(&g_det, d1, &mut ops))
                    {
                        if let Some(mut ord_u256) = g_det.to_u256_checked() {
                            // Strip cofactor prime factors until exact order `r_found = ord(D_1)`!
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
                                && HypCurve9::validate_factor_base_size(fb.len(), ord_u256).is_ok()
                            {
                                // Now solve the ALREADY-COLLECTED integer relations mod `ord_u256`!
                                let mod_r = ModR::new(ord_u256);
                                let sparse_rels: Vec<SparseRelation> = int_all_rels
                                    .iter()
                                    .map(|(al, be, terms)| SparseRelation {
                                        alpha: mod_r.from_i64(*al),
                                        beta: mod_r.from_i64(*be),
                                        terms: terms
                                            .iter()
                                            .map(|&(c, v)| (c, mod_r.from_i64(v)))
                                            .filter(|&(_, v)| !v.is_zero())
                                            .collect(),
                                    })
                                    .collect();
                                if let Some(sol) = solve_bounded_2core_wiedemann(
                                    &sparse_rels,
                                    protected_fb_cols,
                                    3,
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
                                            ord_u256,
                                            fb.len(),
                                            trials,
                                            int_all_rels.len(),
                                            sol,
                                            ops,
                                            ops_setup,
                                            ops_rel_start,
                                            ops_la,
                                            ops_ver,
                                            None,
                                        ));
                                    }
                                }
                            }
                        }
                    }
                }
                ops_la.add_assign(&ops.delta_since(&before_la));
            }
        }
    }

    Err(SolveError::BudgetExhausted {
        trials,
        relations_collected: int_all_rels.len(),
        ops,
    })
}

fn prune_int_2core(rows: &[Vec<(usize, i64)>]) -> (Vec<Vec<(usize, i64)>>, usize) {
    if rows.is_empty() {
        return (Vec::new(), 0);
    }
    let max_c = rows
        .iter()
        .flat_map(|r| r.iter().map(|&(c, _)| c))
        .max()
        .unwrap_or(0);
    let n_raw = max_c + 1;
    let mut active = vec![true; rows.len()];
    let mut inc: Vec<Vec<usize>> = vec![Vec::new(); n_raw];
    let mut deg = vec![0usize; n_raw];
    for (ri, r) in rows.iter().enumerate() {
        for &(c, _) in r {
            inc[c].push(ri);
            deg[c] += 1;
        }
    }
    let mut q = VecDeque::new();
    for (c, &d) in deg.iter().enumerate() {
        if d == 1 {
            q.push_back(c);
        }
    }
    while let Some(c) = q.pop_front() {
        if deg[c] != 1 {
            continue;
        }
        let Some(&ri) = inc[c].iter().find(|&&r_i| active[r_i]) else {
            deg[c] = 0;
            continue;
        };
        active[ri] = false;
        for &(c2, _) in &rows[ri] {
            deg[c2] = deg[c2].saturating_sub(1);
            if deg[c2] == 1 {
                q.push_back(c2);
            }
        }
    }
    let mut remap: HashMap<usize, usize> = HashMap::new();
    let mut next_c = 0usize;
    for (c, &d) in deg.iter().enumerate() {
        if d >= 2 {
            remap.insert(c, next_c);
            next_c += 1;
        }
    }
    let mut out = Vec::new();
    for (ri, r) in rows.iter().enumerate() {
        if active[ri] {
            let mapped: Vec<(usize, i64)> = r.iter().map(|&(c, v)| (remap[&c], v)).collect();
            if !mapped.is_empty() {
                out.push(mapped);
            }
        }
    }
    (out, next_c)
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
    sol: crate::wiedemann::WiedemannSolution,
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
        d_hat: sol.d_hat,
        recovered_order,
        verified: true,
        fb_size,
        trials,
        relations_collected,
        active_rows: sol.active_rows,
        active_cols: sol.active_cols,
        active_nnz: sol.active_nnz,
        max_row_weight: sol.max_row_weight,
        contracted_lp_cols: sol.contracted_lp_cols,
        ops_total,
        ops_setup,
        ops_relation,
        ops_la,
        ops_verify,
        gray_metrics,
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
