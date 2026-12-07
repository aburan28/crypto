//! Unified coordinate-only Genus-4 Jacobian discrete-logarithm solvers (`solve(curve, d1, d2, r, seed, method)`):
//! - `BaselineIcFull`: Cantor walk + Pellet + `x^p mod u` + CZ, full FB (`0LP`), Spanning-Tree + Wiedemann
//! - `BaselineIc2LpTree`: Cantor walk + Pellet + `x^p mod u` + CZ, GTTD `2LP`, Spanning-Tree + Wiedemann
//! - `LeadG4L1aFerrari`: Cantor walk + Euler-Ferrari Cubic-Resolvent + Zero-CZ Quartic Splitting (`0LP` & `2LP`)
//! - `LeadG4L1bQuad1Lp`: Cantor walk + Euler-Ferrari + Single-GCD `Quad-1LP` (`(1,1,2)` cycle type) + Implicit 2-Core
//! - `LeadG4L2Sieve2Lp`: Unrestricted Genus-4 Quintic-Residual Pencil Sieve `R_t(x)` (`0LP + 1LP + 2LP`)
//! - `LeadG4L3BatchWied2Core`: `W=32`-Lane Batched-Inversion Cantor Walk + Ferrari Zero-CZ + Implicit 2-Core Wiedemann
//! - `LeadG4L4ZetaFold`: `Zeta_9`/`Zeta_3` Automorphism-Folded FB + `W=32`-Lane Batched Cantor + Ferrari + Coord Wiedemann
//! - `LeadG4L4ZetaSieve`: `Zeta_9`/`Zeta_3` Automorphism-Folded Quintic-Residual Pencil Sieve
//! - `BaselineRhoNeg`: Coordinate-only canonical `+-1` negation Pollard rho comparator
//! - `BaselineRhoAuto`: Coordinate-only `2 * ord` (`18x`) automorphism-folded Pollard rho comparator.

use crate::curve::{Curve4, Div4};
use crate::fb::{discover_zeta_automorphism, FactorBase, PointClass};
use crate::field::{mix64, FieldTables, ModR, OpCounter, Rng64};
use crate::linalg::{solve_target_dlog_la, LaMode, LaStats, LpGraphDsu, LpKey, Relation};
use crate::sieve::{solve_quintic_pencil_sieve, SieveConfig};
use crate::split::{
    split_baseline_pellet_cz, split_ferrari_and_quad1lp, split_ferrari_zero_cz, SplitOutcome,
};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverMethod {
    BaselineIcFull,
    BaselineIc2LpTree,
    LeadG4L1aFerrariFull,
    LeadG4L1aFerrari2Lp,
    LeadG4L1bQuad1Lp,
    LeadG4L2Sieve2Lp,
    LeadG4L3BatchWied2Core,
    LeadG4L4ZetaFold,
    LeadG4L4ZetaSieve,
    BaselineRhoNeg,
    BaselineRhoAuto,
}

impl SolverMethod {
    pub const fn name(self) -> &'static str {
        match self {
            Self::BaselineIcFull => "Baseline-IC-Full",
            Self::BaselineIc2LpTree => "Baseline-IC-2LP-Tree",
            Self::LeadG4L1aFerrariFull => "G4-L1a-Ferrari-Full",
            Self::LeadG4L1aFerrari2Lp => "G4-L1a-Ferrari-2LP",
            Self::LeadG4L1bQuad1Lp => "G4-L1b-Quad1LP",
            Self::LeadG4L2Sieve2Lp => "G4-L2-Sieve-2LP",
            Self::LeadG4L3BatchWied2Core => "G4-L3-BatchWied-2Core",
            Self::LeadG4L4ZetaFold => "G4-L4-Zeta9-Fold",
            Self::LeadG4L4ZetaSieve => "G4-L4-Zeta9-Sieve",
            Self::BaselineRhoNeg => "Baseline-Rho-Neg",
            Self::BaselineRhoAuto => "Baseline-Rho-Auto18",
        }
    }
}

/// Complete phase-separated cost and diagnostic receipt for a single coordinate-only solve.
#[derive(Clone, Debug, Default)]
pub struct SolveReceipt {
    pub method: &'static str,
    pub recovered: Option<u128>,
    pub certified: bool,
    pub setup_ops: OpCounter,
    pub rel_ops: OpCounter,
    pub ind_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub group_adds: u64,
    pub group_doubles: u64,
    pub fb_cols: usize,
    pub candidates_tested: u64,
    pub prefilter_rejects: u64,
    pub splits_found: u64,
    pub quad_1lp_found: u64,
    pub relations_collected: usize,
    pub rels_by_lp: [usize; 3],
    pub la_stats: LaStats,
}

impl SolveReceipt {
    pub fn finalize_totals(&mut self) {
        self.total_ops =
            self.setup_ops + self.rel_ops + self.ind_ops + self.la_ops + self.verify_ops;
    }

    #[inline]
    pub fn total_fpm(&self) -> u64 {
        self.total_ops.fpm()
    }
}

/// Primary coordinate-only solver entrypoint:
/// Takes ONLY `(curve, d1, d2, r, seed, method)` — ZERO access to any secret scalar `d` —
/// and certifies `[d_hat] d1 == d2` via independent right-to-left scalar multiplication before returning.
pub fn solve(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    method: SolverMethod,
) -> SolveReceipt {
    let mut rec = match method {
        SolverMethod::BaselineIcFull => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::BaselinePelletCz,
                lp_max: 0,
                c_base: 1.0,
                lanes: 1,
                fold_zeta: false,
                la_mode: LaMode::SpanningTreeGttd,
                max_trials: 400_000,
            },
        ),
        SolverMethod::BaselineIc2LpTree => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::BaselinePelletCz,
                lp_max: 2,
                c_base: 1.15,
                lanes: 1,
                fold_zeta: false,
                la_mode: LaMode::SpanningTreeGttd,
                max_trials: 400_000,
            },
        ),
        SolverMethod::LeadG4L1aFerrariFull => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::FerrariZeroCz,
                lp_max: 0,
                c_base: 1.0,
                lanes: 1,
                fold_zeta: false,
                la_mode: LaMode::SpanningTreeGttd,
                max_trials: 400_000,
            },
        ),
        SolverMethod::LeadG4L1aFerrari2Lp => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::FerrariZeroCz,
                lp_max: 2,
                c_base: 1.15,
                lanes: 1,
                fold_zeta: false,
                la_mode: LaMode::SpanningTreeGttd,
                max_trials: 400_000,
            },
        ),
        SolverMethod::LeadG4L1bQuad1Lp => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::FerrariAndQuad1Lp,
                lp_max: 1,
                c_base: 1.0,
                lanes: 1,
                fold_zeta: false,
                la_mode: LaMode::Implicit2Core,
                max_trials: 400_000,
            },
        ),
        SolverMethod::LeadG4L2Sieve2Lp => {
            let sm = solve_quintic_pencil_sieve(
                curve,
                d1,
                d2,
                r,
                seed,
                SieveConfig {
                    lp_max: 2,
                    c_base: 1.15,
                    fold_zeta: false,
                    la_mode: LaMode::Implicit2Core,
                    max_families: 60_000,
                },
            );
            sieve_to_receipt(method.name(), sm)
        }
        SolverMethod::LeadG4L3BatchWied2Core => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::FerrariZeroCz,
                lp_max: 2,
                c_base: 1.15,
                lanes: 32,
                fold_zeta: false,
                la_mode: LaMode::Implicit2Core,
                max_trials: 400_000,
            },
        ),
        SolverMethod::LeadG4L4ZetaFold => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcConfig {
                method_name: method.name(),
                oracle: WalkOracle::FerrariZeroCz,
                lp_max: 0,
                c_base: 1.0,
                lanes: 32,
                fold_zeta: true,
                la_mode: LaMode::Implicit2Core,
                max_trials: 400_000,
            },
        ),
        SolverMethod::LeadG4L4ZetaSieve => {
            let sm = solve_quintic_pencil_sieve(
                curve,
                d1,
                d2,
                r,
                seed,
                SieveConfig {
                    lp_max: 2,
                    c_base: 1.25,
                    fold_zeta: true,
                    la_mode: LaMode::Implicit2Core,
                    max_families: 60_000,
                },
            );
            sieve_to_receipt(method.name(), sm)
        }
        SolverMethod::BaselineRhoNeg => solve_pollard_rho(curve, d1, d2, r, seed, false, 2_500_000),
        SolverMethod::BaselineRhoAuto => solve_pollard_rho(curve, d1, d2, r, seed, true, 2_500_000),
    };
    rec.finalize_totals();
    rec
}

fn sieve_to_receipt(name: &'static str, sm: crate::sieve::SieveRunMetrics) -> SolveReceipt {
    SolveReceipt {
        method: name,
        recovered: sm.recovered,
        certified: sm.certified,
        setup_ops: sm.setup_ops,
        rel_ops: sm.rel_ops,
        ind_ops: sm.ind_ops,
        la_ops: sm.la_ops,
        verify_ops: sm.verify_ops,
        total_ops: OpCounter::default(),
        group_adds: sm.group_adds,
        group_doubles: sm.group_doubles,
        fb_cols: sm.fb_cols,
        candidates_tested: sm.families_sieved * 16,
        prefilter_rejects: 0,
        splits_found: sm.relations_total as u64,
        quad_1lp_found: 0,
        relations_collected: sm.relations_total,
        rels_by_lp: sm.rels_by_lp,
        la_stats: sm.la_stats,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum WalkOracle {
    BaselinePelletCz,
    FerrariZeroCz,
    FerrariAndQuad1Lp,
}

#[derive(Clone, Copy, Debug)]
struct WalkIcConfig {
    method_name: &'static str,
    oracle: WalkOracle,
    lp_max: usize,
    c_base: f64,
    lanes: usize,
    fold_zeta: bool,
    la_mode: LaMode,
    max_trials: u64,
}

fn validate_subgroup_inputs(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    verify_ops: &mut OpCounter,
) -> Result<Option<u128>, ()> {
    if !curve.is_valid_divisor(d1, verify_ops)
        || !curve.is_valid_divisor(d2, verify_ops)
        || d1.is_identity()
    {
        return Err(());
    }
    if !curve.scalar_mul(d1, r, verify_ops).is_identity()
        || !curve.scalar_mul(d2, r, verify_ops).is_identity()
    {
        return Err(());
    }
    if d2.is_identity() {
        return Ok(Some(0));
    }
    if d1 == d2 {
        return Ok(Some(1));
    }
    Ok(None)
}

fn solve_walk_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    cfg: WalkIcConfig,
) -> SolveReceipt {
    let mut rec = SolveReceipt {
        method: cfg.method_name,
        ..SolveReceipt::default()
    };
    match validate_subgroup_inputs(curve, d1, d2, r, &mut rec.verify_ops) {
        Err(()) => return rec,
        Ok(Some(trivial)) => {
            rec.recovered = Some(trivial);
            rec.certified = true;
            return rec;
        }
        Ok(None) => {}
    }

    let p = curve.p();
    let mr = ModR::new(r);
    let tables = FieldTables::build(p, &mut rec.setup_ops);
    let auto = if cfg.fold_zeta {
        discover_zeta_automorphism(curve, d1, r, &mut rec.setup_ops)
    } else {
        None
    };

    let max_cols = if cfg.lp_max == 0 || cfg.oracle == WalkOracle::FerrariAndQuad1Lp {
        None // Full degree-1 base (`Quad-1LP` uses irreducible quadratics as its large primes!)
    } else {
        let base_nb = FactorBase::gttd_nb_g4(p, cfg.c_base);
        Some(if let Some(za) = auto {
            (base_nb / za.ord).max(6)
        } else {
            base_nb
        })
    };
    let fb = FactorBase::build(curve, &tables, r, max_cols, auto, &mut rec.setup_ops);
    rec.fb_cols = fb.n_cols;
    if fb.n_cols == 0 {
        return rec;
    }

    let mut rng = Rng64::new(seed ^ 0x4734_4943_2026_1204);

    // Precompute 16 pseudo-random walk jump divisors S_j = [alpha_j] D_1 + [beta_j] D_2:
    const JUMPS: usize = 16;
    let mut jump_divs = [Div4::IDENTITY; JUMPS];
    let mut jump_a = [0u128; JUMPS];
    let mut jump_b = [0u128; JUMPS];
    for j in 0..JUMPS {
        let a = 1 + rng.gen_range_u128(r - 1);
        let b = if j % 3 == 0 {
            1 + rng.gen_range_u128(r - 1)
        } else {
            0
        };
        let da = curve.scalar_mul(d1, a, &mut rec.setup_ops);
        let div = if b == 0 {
            da
        } else {
            let db = curve.scalar_mul(d2, b, &mut rec.setup_ops);
            curve.add(&da, &db, &mut rec.setup_ops)
        };
        jump_divs[j] = div;
        jump_a[j] = a;
        jump_b[j] = b;
    }

    let w_lanes = cfg.lanes.max(1);
    let mut lane_divs = vec![Div4::IDENTITY; w_lanes];
    let mut lane_a = vec![0u128; w_lanes];
    let mut lane_b = vec![0u128; w_lanes];
    for i in 0..w_lanes {
        let a = 1 + rng.gen_range_u128(r - 1);
        let b = 1 + rng.gen_range_u128(r - 1);
        let da = curve.scalar_mul(d1, a, &mut rec.setup_ops);
        let db = curve.scalar_mul(d2, b, &mut rec.setup_ops);
        lane_divs[i] = curve.add(&da, &db, &mut rec.setup_ops);
        lane_a[i] = a;
        lane_b[i] = b;
    }

    let mut lp_map: HashMap<LpKey, u32> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut rels: Vec<Relation> = Vec::new();
    let mut target_rel_hits = 0usize;
    let mut target_cycles = (fb.n_cols + 14) as i64;

    let restart_period = ((r as f64).sqrt() as u64 / 2).clamp(32, 2048);
    let mut trials = 0u64;
    let mut step_divs = vec![Div4::IDENTITY; w_lanes];
    let mut next_divs = vec![Div4::IDENTITY; w_lanes];

    while trials < cfg.max_trials {
        // Advance all W lanes by one step:
        for i in 0..w_lanes {
            let h = hash_div(&lane_divs[i]) ^ trials.wrapping_add(i as u64);
            let j = (h as usize) & (JUMPS - 1);
            step_divs[i] = jump_divs[j];
            lane_a[i] = mr.add(lane_a[i], jump_a[j], &mut rec.rel_ops);
            lane_b[i] = mr.add(lane_b[i], jump_b[j], &mut rec.rel_ops);
        }

        if w_lanes == 1 {
            if lane_divs[0] == step_divs[0] {
                rec.group_doubles += 1;
                next_divs[0] = curve.double(&lane_divs[0], &mut rec.rel_ops);
            } else {
                rec.group_adds += 1;
                next_divs[0] = curve.add(&lane_divs[0], &step_divs[0], &mut rec.rel_ops);
            }
        } else {
            rec.group_adds += w_lanes as u64;
            curve.add_batch_lanes(&lane_divs, &step_divs, &mut next_divs, &mut rec.rel_ops);
        }
        lane_divs.copy_from_slice(&next_divs);

        // Test each lane divisor for smoothness:
        for i in 0..w_lanes {
            trials += 1;
            let cur = &lane_divs[i];
            if cur.is_identity() {
                // Direct relation [a] D_1 + [b] D_2 == 0!
                if lane_b[i] != 0 {
                    let t_coef = mr.neg(lane_b[i], &mut rec.rel_ops);
                    let rel = Relation {
                        fb: Vec::new(),
                        lp: Vec::new(),
                        t_coef,
                        rhs: lane_a[i],
                    };
                    rec.rels_by_lp[0] += 1;
                    dsu.add_relation_lp(&rel.lp);
                    target_rel_hits += 1;
                    rels.push(rel);
                }
                continue;
            }

            rec.candidates_tested += 1;
            let (u_poly, v_poly) = curve.unpack(cur);
            let outcome = match cfg.oracle {
                WalkOracle::BaselinePelletCz => {
                    split_baseline_pellet_cz(&tables, &u_poly, &mut rng, &mut rec.rel_ops)
                }
                WalkOracle::FerrariZeroCz => {
                    split_ferrari_zero_cz(&tables, &u_poly, &mut rec.rel_ops)
                }
                WalkOracle::FerrariAndQuad1Lp => {
                    split_ferrari_and_quad1lp(&tables, &u_poly, &v_poly, &mut rec.rel_ops)
                }
            };

            match outcome {
                SplitOutcome::Rejected { prefilter_rejected } => {
                    if prefilter_rejected {
                        rec.prefilter_rejects += 1;
                    }
                }
                SplitOutcome::LinearRoots(roots) => {
                    if roots.len() != (cur.deg as usize) {
                        continue;
                    }
                    rec.splits_found += 1;
                    let mut fb_terms = Vec::with_capacity(4);
                    let mut lp_raw = Vec::with_capacity(2);
                    let mut too_many_lp = false;

                    for rx in roots {
                        let ry = v_poly.eval(rx, &curve.fp, &mut rec.rel_ops);
                        match fb.classify_point(rx, ry, &mr, &mut rec.rel_ops) {
                            PointClass::ZeroLog => {}
                            PointClass::Fb(c, w) => fb_terms.push((c, w)),
                            PointClass::Lp(rep_x, w) => {
                                if lp_raw.len() >= cfg.lp_max {
                                    too_many_lp = true;
                                    break;
                                }
                                lp_raw.push((LpKey::Deg1(rep_x), w));
                            }
                        }
                    }
                    if too_many_lp {
                        continue;
                    }

                    let mut lp_ids = Vec::with_capacity(lp_raw.len());
                    for (key, w) in lp_raw {
                        let id = *lp_map.entry(key).or_insert_with(|| dsu.add_vertex() - 1);
                        lp_ids.push((id, w));
                    }
                    let t_coef = mr.neg(lane_b[i], &mut rec.rel_ops);
                    let rel = Relation::canonicalize(
                        fb_terms,
                        lp_ids,
                        t_coef,
                        lane_a[i],
                        &mr,
                        &mut rec.rel_ops,
                    );
                    if rel.fb.is_empty() && rel.lp.is_empty() && rel.t_coef == 0 {
                        continue;
                    }
                    let nlp = rel.lp.len().min(2);
                    rec.rels_by_lp[nlp] += 1;
                    if rel.t_coef != 0 {
                        target_rel_hits += 1;
                    }
                    dsu.add_relation_lp(&rel.lp);
                    rels.push(rel);
                }
                SplitOutcome::Quad1Lp {
                    linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                } => {
                    rec.quad_1lp_found += 1;
                    let mut fb_terms = Vec::with_capacity(2);
                    let mut ok_lin = true;
                    for rx in linear_roots {
                        let ry = v_poly.eval(rx, &curve.fp, &mut rec.rel_ops);
                        match fb.classify_point(rx, ry, &mr, &mut rec.rel_ops) {
                            PointClass::ZeroLog => {}
                            PointClass::Fb(c, w) => fb_terms.push((c, w)),
                            PointClass::Lp(_, _) => {
                                ok_lin = false;
                                break;
                            }
                        }
                    }
                    if !ok_lin {
                        continue;
                    }
                    let mut lp_ids = Vec::with_capacity(1);
                    if quad_sign != 0 {
                        let key = LpKey::Quad2 {
                            q0: quad_u[0] as u32,
                            q1: quad_u[1] as u32,
                            vc0: quad_v_can[0] as u32,
                            vc1: quad_v_can[1] as u32,
                        };
                        let id = *lp_map.entry(key).or_insert_with(|| dsu.add_vertex() - 1);
                        let w = if quad_sign > 0 { 1u128 } else { mr.r - 1 };
                        lp_ids.push((id, w));
                    }
                    let t_coef = mr.neg(lane_b[i], &mut rec.rel_ops);
                    let rel = Relation::canonicalize(
                        fb_terms,
                        lp_ids,
                        t_coef,
                        lane_a[i],
                        &mr,
                        &mut rec.rel_ops,
                    );
                    if rel.fb.is_empty() && rel.lp.is_empty() && rel.t_coef == 0 {
                        continue;
                    }
                    let nlp = rel.lp.len().min(2);
                    rec.rels_by_lp[nlp] += 1;
                    if rel.t_coef != 0 {
                        target_rel_hits += 1;
                    }
                    dsu.add_relation_lp(&rel.lp);
                    rels.push(rel);
                }
            }
        }

        // Periodic lane perturbation to prevent short walk loops on small subgroups:
        if (trials / (w_lanes as u64)).is_multiple_of(restart_period) {
            let idx = (rng.next_u64() as usize) % w_lanes;
            let j_pert = (rng.next_u64() as usize) & (JUMPS - 1);
            rec.group_adds += 1;
            lane_divs[idx] = curve.add(&lane_divs[idx], &jump_divs[j_pert], &mut rec.rel_ops);
            lane_a[idx] = mr.add(lane_a[idx], jump_a[j_pert], &mut rec.rel_ops);
            lane_b[idx] = mr.add(lane_b[idx], jump_b[j_pert], &mut rec.rel_ops);
        }

        // Check linear-algebra readiness:
        if dsu.cycles_in_root_component() >= target_cycles && target_rel_hits >= 4 {
            let (d_opt, la_stats) = solve_target_dlog_la(
                &rels,
                fb.n_cols,
                dsu.num_lp_vertices(),
                r,
                cfg.la_mode,
                &mut rng,
                &mut rec.la_ops,
            );
            rec.la_stats = la_stats;
            if let Some(d_hat) = d_opt {
                let check = curve.scalar_mul_rtl(d1, d_hat, &mut rec.verify_ops);
                if check == *d2 {
                    rec.relations_collected = rels.len();
                    rec.recovered = Some(d_hat);
                    rec.certified = true;
                    return rec;
                }
            }
            target_cycles += ((fb.n_cols / 4).max(12)) as i64;
        }
    }

    rec.relations_collected = rels.len();
    rec
}

#[inline]
fn hash_div(d: &Div4) -> u64 {
    let mut h = 0x243F_6A88_85A3_08D3u64 ^ u64::from(d.deg);
    for i in 0..(d.deg as usize) {
        h = mix64(h ^ ((d.u[i] << 32) | d.v[i]));
    }
    h
}

/// Coordinate-only Distinguished-Point + Short-Cycle-Safe Canonical Pollard Rho on `Jac(C_4)(F_p)`:
/// - `use_auto == false`: canonicalizes across `{+X, -X}` (`2x` equivalence classes, `O(sqrt(pi r / 4))`)
/// - `use_auto == true`: canonicalizes across `{+- phi_zeta^k(X) : 0 <= k < ord}` (`18x` classes on `y^2 = x^9 + a`,
///   `O(sqrt(pi r / 36))`!), charging all orbit evaluations and Cantor steps honestly to `rel_ops`!
pub fn solve_pollard_rho(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    use_auto: bool,
    max_steps: u64,
) -> SolveReceipt {
    let mut rec = SolveReceipt {
        method: if use_auto {
            SolverMethod::BaselineRhoAuto.name()
        } else {
            SolverMethod::BaselineRhoNeg.name()
        },
        ..SolveReceipt::default()
    };
    match validate_subgroup_inputs(curve, d1, d2, r, &mut rec.verify_ops) {
        Err(()) => return rec,
        Ok(Some(trivial)) => {
            rec.recovered = Some(trivial);
            rec.certified = true;
            return rec;
        }
        Ok(None) => {}
    }

    let mr = ModR::new(r);
    let auto = if use_auto {
        discover_zeta_automorphism(curve, d1, r, &mut rec.setup_ops)
    } else {
        None
    };

    // Precompute powers of lambda mod r if auto is active:
    let mut lam_pows = [1u128; 9];
    if let Some(za) = auto {
        for k in 1..za.ord {
            lam_pows[k] = mr.mul(lam_pows[k - 1], za.lambda, &mut rec.setup_ops);
        }
    }

    // 64-branch r-adding jump table:
    const BRANCHES: usize = 64;
    let mut rng = Rng64::new(seed ^ 0x5248_4F34_2026_1204);
    let mut step_divs = [Div4::IDENTITY; BRANCHES];
    let mut step_a = [0u128; BRANCHES];
    let mut step_b = [0u128; BRANCHES];
    for j in 0..BRANCHES {
        let a = 1 + rng.gen_range_u128(r - 1);
        let b = 1 + rng.gen_range_u128(r - 1);
        let da = curve.scalar_mul(d1, a, &mut rec.setup_ops);
        let db = curve.scalar_mul(d2, b, &mut rec.setup_ops);
        step_divs[j] = curve.add(&da, &db, &mut rec.setup_ops);
        step_a[j] = a;
        step_b[j] = b;
    }

    // Distinguished-point density: ~sqrt(r) / 64 clamped to [1, 256]
    let target_dp_stride = (((r as f64).sqrt() / 64.0) as u64).clamp(1, 256);
    let dp_mask = target_dp_stride.next_power_of_two() - 1;

    let canonicalize = |x: &Div4, a: u128, b: u128, ops: &mut OpCounter| -> (Div4, u128, u128) {
        let mut best_d = *x;
        let mut best_mult = 1u128;

        let neg_x = curve.neg(x, ops);
        if neg_x < best_d {
            best_d = neg_x;
            best_mult = mr.r - 1;
        }

        if let Some(za) = auto {
            let mut cur_pos = *x;
            for &lk in lam_pows.iter().take(za.ord).skip(1) {
                cur_pos = curve.apply_zeta(&cur_pos, za.zeta, za.zeta_inv, ops);
                if cur_pos < best_d {
                    best_d = cur_pos;
                    best_mult = lk;
                }
                let cur_neg = curve.neg(&cur_pos, ops);
                if cur_neg < best_d {
                    best_d = cur_neg;
                    best_mult = mr.neg(lk, ops);
                }
            }
        }

        let na = if best_mult == 1 {
            a
        } else if best_mult == mr.r - 1 {
            mr.neg(a, ops)
        } else {
            mr.mul(a, best_mult, ops)
        };
        let nb = if best_mult == 1 {
            b
        } else if best_mult == mr.r - 1 {
            mr.neg(b, ops)
        } else {
            mr.mul(b, best_mult, ops)
        };
        (best_d, na, nb)
    };

    let mut dp_table: HashMap<Div4, (u128, u128)> = HashMap::new();
    let mut steps = 0u64;

    while steps < max_steps {
        // Start a fresh trail:
        let a0 = 1 + rng.gen_range_u128(r - 1);
        let b0 = 1 + rng.gen_range_u128(r - 1);
        let da = curve.scalar_mul(d1, a0, &mut rec.rel_ops);
        let db = curve.scalar_mul(d2, b0, &mut rec.rel_ops);
        let raw0 = curve.add(&da, &db, &mut rec.rel_ops);
        rec.group_adds += 1;
        let (mut cur, mut ca, mut cb) = canonicalize(&raw0, a0, b0, &mut rec.rel_ops);

        // Brent cycle anchor within this trail to catch short quotient loops immediately:
        let mut brent_anchor = cur;
        let mut brent_power = 1u64;
        let mut brent_len = 0u64;
        let trail_cap = (target_dp_stride * 32).max(128);

        for _ in 0..trail_cap {
            if steps >= max_steps {
                break;
            }
            if cur.is_identity() && cb != 0 {
                // [ca] D_1 + [cb] D_2 == 0 => d == -ca * cb^{-1} mod r
                let inv_b = mr.inv(cb, &mut rec.la_ops);
                let d_hat = mr.mul(mr.neg(ca, &mut rec.la_ops), inv_b, &mut rec.la_ops);
                if curve.scalar_mul_rtl(d1, d_hat, &mut rec.verify_ops) == *d2 {
                    rec.candidates_tested = steps;
                    rec.recovered = Some(d_hat);
                    rec.certified = true;
                    return rec;
                }
            }

            let h = hash_div(&cur);
            let is_dp = (h & dp_mask) == 0;
            let is_loop = brent_len > 0 && cur == brent_anchor;

            if is_dp || is_loop {
                if let Some(&(pa, pb)) = dp_table.get(&cur) {
                    if cb != pb {
                        // [ca] D_1 + [cb] D_2 == [pa] D_1 + [pb] D_2 => (cb - pb) d == (pa - ca) mod r
                        let num = mr.sub(pa, ca, &mut rec.la_ops);
                        let den = mr.sub(cb, pb, &mut rec.la_ops);
                        let inv_den = mr.inv(den, &mut rec.la_ops);
                        let d_hat = mr.mul(num, inv_den, &mut rec.la_ops);
                        if curve.scalar_mul_rtl(d1, d_hat, &mut rec.verify_ops) == *d2 {
                            rec.candidates_tested = steps;
                            rec.recovered = Some(d_hat);
                            rec.certified = true;
                            return rec;
                        }
                    }
                    // Fruitless collision (`cb == pb`) or short cycle trap: break to start fresh trail!
                    break;
                } else {
                    dp_table.insert(cur, (ca, cb));
                    if is_loop {
                        break;
                    }
                }
            }

            let branch = (h as usize) & (BRANCHES - 1);
            let next_raw = if cur == step_divs[branch] {
                rec.group_doubles += 1;
                curve.double(&cur, &mut rec.rel_ops)
            } else {
                rec.group_adds += 1;
                curve.add(&cur, &step_divs[branch], &mut rec.rel_ops)
            };
            let na = mr.add(ca, step_a[branch], &mut rec.rel_ops);
            let nb = mr.add(cb, step_b[branch], &mut rec.rel_ops);
            let (nc, nca, ncb) = canonicalize(&next_raw, na, nb, &mut rec.rel_ops);
            cur = nc;
            ca = nca;
            cb = ncb;
            steps += 1;

            brent_len += 1;
            if brent_len == brent_power {
                brent_anchor = cur;
                brent_power <<= 1;
                brent_len = 0;
            }
        }
    }

    rec.candidates_tested = steps;
    rec
}
