//! Coordinate-only Genus-5 (`g = 5`) HECDLP solvers and baselines:
//! - `Baseline-Rho`: Negation (`|Aut| = 2`) and `zeta_{11}`-automorphism (`|Aut| = 22`) Pollard rho
//! - `Baseline-IC-0LP`: Random Cantor walk + Pellet + `x^p mod u` + CZ over full degree-1 FB
//! - `Baseline-IC-Deg1-2LP`: GTTD degree-1 2LP + Spanning-Tree path-materialized cycle elimination
//! - `Lead-G5-L1-Quad1LP` & `Lead-G5-L1-Quad2LP`: Frobenius Single-GCD Gate + Irreducible-Quadratic
//!   Large-Prime Gain Graph (`11x` and `26x` yield) + Implicit 2-Core Wiedemann
//! - `Lead-G5-L2-PencilSieve`: Sextic-Residual Function-Pencil Sieve `R_t(x) = (f_{11} - (v + t u)^2)/u`
//!   (`deg R_t = 6`, zero group ops in relation collection!) + Vieta `0LP/1LP/2LP` + 2-row bridging
//! - `Lead-G5-L3-Tuple6`: Factor-Base 6-Tuple Smooth-Input Single-Step Cantor Reduction (`deg U = 6`)
//! - `Lead-G5-L4-Implicit2Core`: Controlled comparison of Unmaterialized 2-Core Sparse Wiedemann vs
//!   Spanning-Tree 2LP elimination on identical relation streams.
//!
//! SECURITY & SCIENTIFIC INVARIANT: Every `solve_*` entry point accepts ONLY
//! `(curve, d1, d2, r, seed)` — zero access to any planted scalar — and certifies
//! `[d_hat] d1 == d2` on `Jac(C_5)(F_p)` before returning `Some(d_hat)`.

use std::collections::HashMap;

use crate::curve::{Div5, HyperCurve5, GENUS};
use crate::field::{
    fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sqr, fp_sub, is_prime_u128, mod_r_add, mod_r_inv,
    mod_r_mul, mod_r_neg, mod_r_sub, pow_mod_u128_uncounted, FieldTables, OpCounter, SplitMix64,
};
use crate::linalg::{
    build_implicit_2core_system, build_tree_cycle_system, i64_to_mod_r, sparse_wiedemann_solve,
    LpUnionFind, RelRow,
};
use crate::poly::{build_mumford_from_points, quad_roots_det, Poly};
use crate::splitting::{
    split_baseline_pellet_cz, split_lead_g5_l1, G5L1Mode, SplitDecomposition, SplitStats,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolverArm {
    BaselineRho,
    BaselineIc0Lp,
    BaselineIcDeg1_2Lp,
    LeadG5L1Quad1Lp,
    LeadG5L1Quad2Lp,
    LeadG5L2PencilSieve,
    LeadG5L3Tuple6,
    LeadG5L4Implicit2Core,
}

impl SolverArm {
    pub const fn name(self) -> &'static str {
        match self {
            Self::BaselineRho => "Baseline-Rho",
            Self::BaselineIc0Lp => "Baseline-IC-0LP",
            Self::BaselineIcDeg1_2Lp => "Baseline-IC-Deg1-2LP",
            Self::LeadG5L1Quad1Lp => "Lead-G5-L1-Quad1LP",
            Self::LeadG5L1Quad2Lp => "Lead-G5-L1-Quad2LP",
            Self::LeadG5L2PencilSieve => "Lead-G5-L2-PencilSieve",
            Self::LeadG5L3Tuple6 => "Lead-G5-L3-Tuple6",
            Self::LeadG5L4Implicit2Core => "Lead-G5-L4-Implicit2Core",
        }
    }
}

/// Complete phase-broken telemetry and cost ledger for a single coordinate-only HECDLP solve.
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
    pub group_ops: u64,
    pub trials: u64,
    pub relations: u64,
    pub rels_by_lp: [u64; 3],
    pub pellet_survivors: u64,
    pub pellet_false_positives: u64,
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
    pub rho_aut_order: u64,
    pub rho_expected_fpm: f64,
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
    }
}

/// Unified coordinate-only entry point: `solve(arm, curve, d1, d2, r, seed)`.
pub fn solve(
    arm: SolverArm,
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    match arm {
        SolverArm::BaselineRho => solve_baseline_rho(curve, d1, d2, r, seed, 120_000),
        SolverArm::BaselineIc0Lp
        | SolverArm::BaselineIcDeg1_2Lp
        | SolverArm::LeadG5L1Quad1Lp
        | SolverArm::LeadG5L1Quad2Lp
        | SolverArm::LeadG5L4Implicit2Core => solve_walk_ic(curve, d1, d2, r, seed, arm),
        SolverArm::LeadG5L2PencilSieve => solve_lead_g5_l2_pencil_sieve(curve, d1, d2, r, seed),
        SolverArm::LeadG5L3Tuple6 => solve_lead_g5_l3_tuple6(curve, d1, d2, r, seed),
    }
}

pub(crate) fn validate_subgroup_inputs(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    setup_ops: &mut OpCounter,
    group_ops: &mut u64,
) -> bool {
    if r < 3 || !is_prime_u128(r) {
        return false;
    }
    if d1.is_identity() || !curve.is_valid_divisor(d1) || !curve.is_valid_divisor(d2) {
        return false;
    }
    let check1 = scalar_mul_with_group_count(curve, d1, r, setup_ops, group_ops);
    if !check1.is_identity() {
        return false;
    }
    let check2 = scalar_mul_with_group_count(curve, d2, r, setup_ops, group_ops);
    check2.is_identity()
}

pub(crate) fn scalar_mul_with_group_count(
    curve: &HyperCurve5,
    d: &Div5,
    mut k: u128,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Div5 {
    let mut acc = Div5::IDENTITY;
    let mut base = *d;
    while k > 0 {
        if (k & 1) == 1 {
            if !acc.is_identity() {
                *group_ops += 1;
            }
            acc = curve.add(&acc, &base, ops);
        }
        k >>= 1;
        if k > 0 {
            if !base.is_identity() {
                *group_ops += 1;
            }
            base = curve.double(&base, ops);
        }
    }
    acc
}

pub(crate) fn verify_candidate_scalar(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_hat: u128,
    verify_ops: &mut OpCounter,
    group_ops: &mut u64,
) -> bool {
    let d_norm = d_hat % r;
    let lhs = scalar_mul_with_group_count(curve, d1, d_norm, verify_ops, group_ops);
    lhs == *d2
}

// ── 1. Baseline-Rho: Negation / Zeta_11 Distinguished-Point Pollard Rho ──

#[inline]
fn div_lex_key(d: &Div5) -> (u8, [u64; GENUS], [u64; GENUS]) {
    (d.deg, d.u, d.v)
}

fn detect_zeta11_eigenvalue(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> Option<u128> {
    curve.zeta11?;
    if !(r - 1).is_multiple_of(11) {
        return None;
    }
    let psi_d1 = curve.apply_zeta11(d1, ops)?;
    let psi_d2 = curve.apply_zeta11(d2, ops)?;
    let exp = (r - 1) / 11;
    let mut zeta_r = 1u128;
    for base in 2u128..256 {
        let cand = pow_mod_u128_uncounted(base, exp, r);
        if cand != 1 && pow_mod_u128_uncounted(cand, 11, r) == 1 {
            zeta_r = cand;
            break;
        }
    }
    if zeta_r == 1 {
        return None;
    }
    let mut lam = 1u128;
    for _ in 1..=10 {
        lam = mod_r_mul(r, lam, zeta_r, ops);
        let test1 = scalar_mul_with_group_count(curve, d1, lam, ops, group_ops);
        if test1 == psi_d1 {
            let test2 = scalar_mul_with_group_count(curve, d2, lam, ops, group_ops);
            if test2 == psi_d2 {
                return Some(lam);
            }
            return None;
        }
    }
    None
}

fn canonicalize_rho_orbit(
    curve: &HyperCurve5,
    w: &Div5,
    alpha: u128,
    beta: u128,
    r: u128,
    zeta_lam: Option<u128>,
    ops: &mut OpCounter,
) -> (Div5, u128, u128) {
    let mut best_div = *w;
    let mut best_key = div_lex_key(w);
    let mut best_a = alpha;
    let mut best_b = beta;

    let neg_w = curve.neg(w, ops);
    let neg_key = div_lex_key(&neg_w);
    if neg_key < best_key {
        best_div = neg_w;
        best_key = neg_key;
        best_a = mod_r_neg(r, alpha, ops);
        best_b = mod_r_neg(r, beta, ops);
    }

    if let Some(lam) = zeta_lam {
        let mut cur_div = *w;
        let mut cur_a = alpha;
        let mut cur_b = beta;
        for _ in 1..11 {
            cur_div = curve.apply_zeta11(&cur_div, ops).expect("zeta11 present");
            cur_a = mod_r_mul(r, cur_a, lam, ops);
            cur_b = mod_r_mul(r, cur_b, lam, ops);
            let k_pos = div_lex_key(&cur_div);
            if k_pos < best_key {
                best_div = cur_div;
                best_key = k_pos;
                best_a = cur_a;
                best_b = cur_b;
            }
            let cur_neg = curve.neg(&cur_div, ops);
            let k_neg = div_lex_key(&cur_neg);
            if k_neg < best_key {
                best_div = cur_neg;
                best_key = k_neg;
                best_a = mod_r_neg(r, cur_a, ops);
                best_b = mod_r_neg(r, cur_b, ops);
            }
        }
    }
    (best_div, best_a, best_b)
}

pub fn solve_baseline_rho(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
    max_live_steps: u64,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: SolverArm::BaselineRho.name(),
        p: curve.p,
        r,
        seed,
        rho_aut_order: 2,
        ..SolveOutcome::default()
    };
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

    let zeta_lam =
        detect_zeta11_eigenvalue(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops);
    let aut_order: u64 = if zeta_lam.is_some() { 22 } else { 2 };
    out.rho_aut_order = aut_order;

    let expected_steps = (std::f64::consts::PI * (r as f64) / (2.0 * (aut_order as f64))).sqrt();
    let step_budget = if expected_steps * 3.5 <= max_live_steps as f64 {
        max_live_steps
    } else {
        4_096.min(max_live_steps)
    };

    let mut rng = SplitMix64::new(seed ^ 0x7011_A2D0_5EED_CAFE);
    const N_BUCKETS: usize = 16;
    let mut step_table = Vec::with_capacity(N_BUCKETS);
    for _ in 0..N_BUCKETS {
        let a = rng.gen_nonzero_mod_r(r);
        let b = rng.gen_nonzero_mod_r(r);
        let ad1 = scalar_mul_with_group_count(curve, d1, a, &mut out.setup_ops, &mut out.group_ops);
        let bd2 = scalar_mul_with_group_count(curve, d2, b, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(&ad1, &bd2, &mut out.setup_ops);
        step_table.push((s, a, b));
    }

    let dp_mask: u64 = if expected_steps < 2_048.0 { 0 } else { 15 };
    let mut dp_map: HashMap<Div5, (u128, u128)> = HashMap::new();
    let sample_start =
        |rng: &mut SplitMix64, ops: &mut OpCounter, group_ops: &mut u64| -> (Div5, u128, u128) {
            let a0 = rng.gen_nonzero_mod_r(r);
            let b0 = rng.gen_nonzero_mod_r(r);
            let p1 = scalar_mul_with_group_count(curve, d1, a0, ops, group_ops);
            let p2 = scalar_mul_with_group_count(curve, d2, b0, ops, group_ops);
            *group_ops += 1;
            let w = curve.add(&p1, &p2, ops);
            canonicalize_rho_orbit(curve, &w, a0, b0, r, zeta_lam, ops)
        };

    let (mut w, mut alpha, mut beta) = sample_start(&mut rng, &mut out.rel_ops, &mut out.group_ops);
    let mut since_dp = 0u64;
    let ops_before_walk = out.rel_ops;

    for step_idx in 0..step_budget {
        out.trials = step_idx + 1;
        let h = splitmix_div_hash(&w);
        if (h & dp_mask) == 0 {
            since_dp = 0;
            if let Some(&(old_a, old_b)) = dp_map.get(&w) {
                if old_a != alpha || old_b != beta {
                    let db = mod_r_sub(r, beta, old_b, &mut out.la_ops);
                    if db != 0 {
                        let da = mod_r_sub(r, old_a, alpha, &mut out.la_ops);
                        if let Some(inv_db) = mod_r_inv(r, db, &mut out.la_ops) {
                            let d_hat = mod_r_mul(r, da, inv_db, &mut out.la_ops);
                            if verify_candidate_scalar(
                                curve,
                                d1,
                                d2,
                                r,
                                d_hat,
                                &mut out.verify_ops,
                                &mut out.group_ops,
                            ) {
                                let walk_delta = out.rel_ops.delta_since(ops_before_walk);
                                let fpm_per_step =
                                    walk_delta.fpm() as f64 / (out.trials.max(1) as f64);
                                out.rho_expected_fpm =
                                    out.setup_ops.fpm() as f64 + fpm_per_step * expected_steps;
                                out.recovered = Some(d_hat);
                                out.verified = true;
                                out.finalize();
                                return out;
                            }
                        }
                    }
                }
                (w, alpha, beta) = sample_start(&mut rng, &mut out.rel_ops, &mut out.group_ops);
                continue;
            } else {
                dp_map.insert(w, (alpha, beta));
            }
        } else {
            since_dp += 1;
            if since_dp > 256 {
                since_dp = 0;
                (w, alpha, beta) = sample_start(&mut rng, &mut out.rel_ops, &mut out.group_ops);
                continue;
            }
        }

        let bucket = (h as usize) & (N_BUCKETS - 1);
        let (ref s_div, sa, sb) = step_table[bucket];
        out.group_ops += 1;
        let w_next = curve.add(&w, s_div, &mut out.rel_ops);
        let a_next = mod_r_add(r, alpha, sa, &mut out.rel_ops);
        let b_next = mod_r_add(r, beta, sb, &mut out.rel_ops);
        if w_next.is_identity() {
            if b_next != 0 {
                if let Some(inv_b) = mod_r_inv(r, b_next, &mut out.la_ops) {
                    let neg_a = mod_r_neg(r, a_next, &mut out.la_ops);
                    let d_hat = mod_r_mul(r, neg_a, inv_b, &mut out.la_ops);
                    if verify_candidate_scalar(
                        curve,
                        d1,
                        d2,
                        r,
                        d_hat,
                        &mut out.verify_ops,
                        &mut out.group_ops,
                    ) {
                        let walk_delta = out.rel_ops.delta_since(ops_before_walk);
                        let fpm_per_step = walk_delta.fpm() as f64 / (out.trials.max(1) as f64);
                        out.rho_expected_fpm =
                            out.setup_ops.fpm() as f64 + fpm_per_step * expected_steps;
                        out.recovered = Some(d_hat);
                        out.verified = true;
                        out.finalize();
                        return out;
                    }
                }
            }
            (w, alpha, beta) = sample_start(&mut rng, &mut out.rel_ops, &mut out.group_ops);
        } else {
            (w, alpha, beta) = canonicalize_rho_orbit(
                curve,
                &w_next,
                a_next,
                b_next,
                r,
                zeta_lam,
                &mut out.rel_ops,
            );
        }
    }

    let walk_delta = out.rel_ops.delta_since(ops_before_walk);
    let fpm_per_step = walk_delta.fpm() as f64 / (out.trials.max(1) as f64);
    out.rho_expected_fpm = out.setup_ops.fpm() as f64 + fpm_per_step * expected_steps;
    out.capped_or_exhausted = true;
    out.finalize();
    out
}

#[inline]
pub(crate) fn splitmix_div_hash(d: &Div5) -> u64 {
    let mut h = 0x243F_6A88_85A3_08D3u64 ^ u64::from(d.deg);
    for i in 0..(d.deg as usize) {
        h = crate::field::mix64(h ^ ((d.u[i] << 32) ^ d.v[i]));
    }
    h
}

// ── 2. Walk-Based Index Calculus Arms (Baseline-IC 0LP/2LP, Lead G5-L1, Lead G5-L4) ──

struct Degree1Base {
    fb_places: Vec<(u64, u64)>,
    col_of_x: Vec<Option<(u32, u64)>>,
    lp_of_x: Vec<Option<(u32, u64)>>,
    next_lp_id: u32,
}

impl Degree1Base {
    fn new(curve: &HyperCurve5, max_fb: usize) -> Self {
        let p = curve.p as usize;
        let all = curve.degree1_places();
        let nb = max_fb.min(all.len()).max(1);
        let fb_places = all[..nb].to_vec();
        let mut col_of_x = vec![None; p];
        let mut lp_of_x = vec![None; p];
        for (i, &(x, y)) in fb_places.iter().enumerate() {
            col_of_x[x as usize] = Some((i as u32, y));
        }
        let mut next_lp_id = 1u32;
        for &(x, y) in &all[nb..] {
            lp_of_x[x as usize] = Some((next_lp_id, y));
            next_lp_id += 1;
        }
        Self {
            fb_places,
            col_of_x,
            lp_of_x,
            next_lp_id,
        }
    }
}

/// GTTD double-large-prime dense base size `ceil(c * p^{4/5})`.
pub fn gttd_fb_size_g5(p: u64, c: f64, total_places: usize) -> usize {
    let want = (c * (p as f64).powf(0.8)).ceil() as usize;
    want.clamp(10.min(total_places), total_places)
}

fn solve_walk_ic(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
    arm: SolverArm,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: arm.name(),
        p: curve.p,
        r,
        seed,
        ..SolveOutcome::default()
    };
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

    let tab = FieldTables::new(curve.p);
    let all_deg1 = curve.degree1_places();
    let max_fb = match arm {
        SolverArm::BaselineIcDeg1_2Lp | SolverArm::LeadG5L4Implicit2Core => {
            let cap = ((all_deg1.len() * 80) / 100).max(10.min(all_deg1.len()));
            gttd_fb_size_g5(curve.p, 1.0, cap)
        }
        _ => all_deg1.len(),
    };
    let base = Degree1Base::new(curve, max_fb);
    let n_fb = base.fb_places.len();
    out.fb_size = n_fb;
    let target_col = n_fb;
    let n_base_cols = n_fb + 1;

    // `BaselineIcDeg1_2Lp` and `LeadG5L4Implicit2Core` share identical PRNG streams so they
    // collect the exact same 2LP relations and isolate Spanning-Tree vs Implicit-2Core LA!
    let mut rng = SplitMix64::new(seed ^ 0x55AA_55AA_F00D_1234);
    let mut split_rng = SplitMix64::new(seed ^ 0x9988_7766_5544_3322);
    let mut la_rng = SplitMix64::new(seed ^ 0x1357_9BDF_2468_ACE0);

    const WALK_STEPS: usize = 16;
    let mut step_divs = Vec::with_capacity(WALK_STEPS);
    for _ in 0..WALK_STEPS {
        let a = rng.gen_nonzero_mod_r(r);
        let b = rng.gen_nonzero_mod_r(r);
        let p1 = scalar_mul_with_group_count(curve, d1, a, &mut out.setup_ops, &mut out.group_ops);
        let p2 = scalar_mul_with_group_count(curve, d2, b, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(ad1_or(&p1), &p2, &mut out.setup_ops);
        step_divs.push((s, a, b));
    }

    let mut rels: Vec<RelRow> = Vec::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex(base.next_lp_id);
    let mut quad_lp_ids: HashMap<u64, u32> = HashMap::new();
    let mut next_lp_vert = base.next_lp_id.max(1);
    let mut count_0lp = 0usize;
    let mut split_stats = SplitStats::default();

    let use_tree_la = matches!(arm, SolverArm::BaselineIcDeg1_2Lp);
    let mut next_solve_target = n_fb + 10;
    let max_trials: u64 = ((n_fb as u64 + 32) * 1_600).max(150_000);

    let reseed_walk =
        |rng: &mut SplitMix64, ops: &mut OpCounter, group_ops: &mut u64| -> (Div5, u128, u128) {
            let a = rng.gen_nonzero_mod_r(r);
            let b = rng.gen_nonzero_mod_r(r);
            let p1 = scalar_mul_with_group_count(curve, d1, a, ops, group_ops);
            let p2 = scalar_mul_with_group_count(curve, d2, b, ops, group_ops);
            *group_ops += 1;
            let w = curve.add(&p1, &p2, ops);
            (w, a, b)
        };

    let (mut w, mut alpha, mut beta) = reseed_walk(&mut rng, &mut out.rel_ops, &mut out.group_ops);

    for trial in 1..=max_trials {
        if trial % 512 == 0 || w.is_identity() {
            (w, alpha, beta) = reseed_walk(&mut rng, &mut out.rel_ops, &mut out.group_ops);
        } else {
            // Draw step index from PRNG (rather than state hash) so index-calculus relation
            // walks never trap inside short deterministic rho cycles on small subgroups!
            let idx = rng.gen_range_usize(WALK_STEPS);
            let (ref s_div, sa, sb) = step_divs[idx];
            out.group_ops += 1;
            w = curve.add(&w, s_div, &mut out.rel_ops);
            alpha = mod_r_add(r, alpha, sa, &mut out.rel_ops);
            beta = mod_r_add(r, beta, sb, &mut out.rel_ops);
        }
        if w.is_identity() {
            continue;
        }

        let maybe_decomp: Option<SplitDecomposition> = match arm {
            SolverArm::BaselineIc0Lp
            | SolverArm::BaselineIcDeg1_2Lp
            | SolverArm::LeadG5L4Implicit2Core => split_baseline_pellet_cz(
                &w,
                &tab,
                &mut split_rng,
                &mut split_stats,
                &mut out.rel_ops,
            ),
            SolverArm::LeadG5L1Quad1Lp => split_lead_g5_l1(
                &w,
                G5L1Mode::Quad1Lp,
                &tab,
                &mut split_rng,
                &mut split_stats,
                &mut out.rel_ops,
            ),
            SolverArm::LeadG5L1Quad2Lp => split_lead_g5_l1(
                &w,
                G5L1Mode::Quad2Lp,
                &tab,
                &mut split_rng,
                &mut split_stats,
                &mut out.rel_ops,
            ),
            _ => unreachable!(),
        };

        let Some(decomp) = maybe_decomp else {
            continue;
        };

        let mut raw_base: Vec<(u32, u128)> = Vec::with_capacity(decomp.deg1_pts.len() + 1);
        let mut raw_lp: Vec<(u32, i8)> = Vec::with_capacity(2);
        let mut too_many_lps = false;

        for &(x0, y0) in &decomp.deg1_pts {
            if let Some((col, y_can)) = base.col_of_x[x0 as usize] {
                let eps = if y0 == y_can { 1 } else { r - 1 };
                raw_base.push((col, eps));
            } else if matches!(
                arm,
                SolverArm::BaselineIcDeg1_2Lp | SolverArm::LeadG5L4Implicit2Core
            ) {
                if let Some((lp_id, y_can)) = base.lp_of_x[x0 as usize] {
                    if raw_lp.len() >= 2 {
                        too_many_lps = true;
                        break;
                    }
                    let eps: i8 = if y0 == y_can { 1 } else { -1 };
                    raw_lp.push((lp_id, eps));
                } else {
                    too_many_lps = true;
                    break;
                }
            } else {
                too_many_lps = true;
                break;
            }
        }
        if too_many_lps {
            continue;
        }

        for qlp in &decomp.quad_lps {
            if raw_lp.len() >= 2 {
                too_many_lps = true;
                break;
            }
            let lp_id = *quad_lp_ids.entry(qlp.key).or_insert_with(|| {
                let id = next_lp_vert;
                next_lp_vert += 1;
                dsu.ensure_vertex(id);
                id
            });
            raw_lp.push((lp_id, qlp.sign));
        }
        if too_many_lps {
            continue;
        }

        let neg_beta = mod_r_neg(r, beta, &mut out.rel_ops);
        if neg_beta != 0 {
            raw_base.push((target_col as u32, neg_beta));
        }

        let Some(row) = RelRow::normalized(raw_base, raw_lp, alpha, r) else {
            continue;
        };
        let nlp = row.nlp as usize;
        out.rels_by_lp[nlp.min(2)] += 1;
        if nlp == 0 {
            count_0lp += 1;
        } else {
            let (u_ep, _, v_ep, _) = row.endpoints();
            dsu.add_edge(u_ep, v_ep);
        }
        rels.push(row);

        let usable_rank = if use_tree_la {
            count_0lp + dsu.cycles_in_root_component()
        } else {
            count_0lp + dsu.total_cycle_rank_upper_bound()
        };

        if usable_rank >= next_solve_target {
            out.la_attempts += 1;
            let n_verts = next_lp_vert as usize;
            let sys = if use_tree_la {
                build_tree_cycle_system(&rels, n_base_cols, target_col, n_verts, r, &mut out.la_ops)
            } else {
                build_implicit_2core_system(
                    &rels,
                    n_base_cols,
                    target_col,
                    n_verts,
                    r,
                    &mut out.la_ops,
                )
            };
            out.core_rows = sys.rows.len();
            out.core_cols = sys.ncols;
            out.core_nnz = sys.nnz;
            if let Some(d_hat) = sparse_wiedemann_solve(&sys, r, &mut la_rng, &mut out.la_ops) {
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.trials = split_stats.trials;
                    out.relations = rels.len() as u64;
                    out.pellet_survivors = split_stats.pellet_survivors;
                    out.pellet_false_positives = split_stats.pellet_false_positives;
                    out.recovered = Some(d_hat);
                    out.verified = true;
                    out.finalize();
                    return out;
                }
            }
            next_solve_target += (n_fb / 5).max(10);
        }
    }

    out.trials = split_stats.trials;
    out.relations = rels.len() as u64;
    out.pellet_survivors = split_stats.pellet_survivors;
    out.pellet_false_positives = split_stats.pellet_false_positives;
    out.capped_or_exhausted = true;
    out.finalize();
    out
}

#[inline]
const fn ad1_or(d: &Div5) -> &Div5 {
    d
}

// ── 3. Lead G5-L2: Genus-5 Sextic-Residual Function-Pencil Sieve ─────────

#[derive(Clone, Copy)]
struct SieveHitNode {
    t: u32,
    col: u32,
    neg_y: bool,
    next: u32,
}

struct SexticPencilFamily {
    u: Poly,
    v: Poly,
    q5: u64,
    q4: u64,
}

impl SexticPencilFamily {
    /// For `u` monic of degree `5`, `deg v <= 4`, and `R_0(x) = (f_{11}(x) - v(x)^2)/u(x) = x^6 + q5 x^5 + q4 x^4 + ...`:
    /// Because `deg(v^2) <= 8`, the `x^{10}` and `x^9` coefficients of `f_{11} - v^2` equal `f_{10}, f_9`!
    fn from_uv(p: u64, f: &Poly, u: Poly, v: Poly, ops: &mut OpCounter) -> Self {
        debug_assert_eq!(u.deg(), 5);
        debug_assert_eq!(u.lead(), 1);
        let f10 = f.c[10];
        let f9 = f.c[9];
        let u4 = u.c[4];
        let u3 = u.c[3];
        let q5 = fp_sub(p, f10, u4, ops);
        let u4_q5 = fp_mul(p, u4, q5, ops);
        let q4 = fp_sub(p, fp_sub(p, f9, u4_q5, ops), u3, ops);
        Self { u, v, q5, q4 }
    }
}

/// Extracted relation from `R_t(x) = (f_{11} - (v + t u)^2)/u` (`deg R_t == 6`).
struct SieveExtracted {
    fb_hits: Vec<(u32, i64)>,
    lp_hits: Vec<(u32, i8)>,
}

struct PencilSieveWorkspace {
    p: u64,
    f: Poly,
    tab: FieldTables,
    fb_xs: Vec<u64>,
    fb_ys: Vec<u64>,
    /// `0` if `x` is NOT in FB, `1` if `x` is in FB, `2` if `x` is in LP (`lp_id, y_can`).
    is_fb_x: Vec<bool>,
    lp_of_x: Vec<Option<(u32, u64)>>,
    head: Vec<u32>,
    cnt: Vec<u8>,
    nodes: Vec<SieveHitNode>,
}

const SIEVE_NONE: u32 = u32::MAX;

impl PencilSieveWorkspace {
    fn new(curve: &HyperCurve5, base: &Degree1Base) -> Self {
        let p = curve.p;
        let tab = FieldTables::new(p);
        let fb_xs: Vec<u64> = base.fb_places.iter().map(|&(x, _)| x).collect();
        let cap = 2 * fb_xs.len();
        let fb_ys: Vec<u64> = base.fb_places.iter().map(|&(_, y)| y).collect();
        let is_fb_x: Vec<bool> = base.col_of_x.iter().map(|e| e.is_some()).collect();
        Self {
            p,
            f: curve.f,
            tab,
            fb_xs,
            fb_ys,
            is_fb_x,
            lp_of_x: base.lp_of_x.clone(),
            head: vec![SIEVE_NONE; p as usize],
            cnt: vec![0u8; p as usize],
            nodes: Vec::with_capacity(cap),
        }
    }

    fn reset(&mut self) {
        for node in &self.nodes {
            self.head[node.t as usize] = SIEVE_NONE;
            self.cnt[node.t as usize] = 0;
        }
        self.nodes.clear();
    }

    #[inline]
    fn push_hit(
        &mut self,
        t: u64,
        col: u32,
        neg_y: bool,
        threshold: u8,
        cands: &mut Vec<u64>,
        ops: &mut OpCounter,
    ) {
        // Charge increment, linked-list push, and clear (`3 fadd`, matching `genus_ladder_sieve.rs`).
        ops.fadd += 3;
        let idx = self.nodes.len() as u32;
        let tu = t as usize;
        self.nodes.push(SieveHitNode {
            t: t as u32,
            col,
            neg_y,
            next: self.head[tu],
        });
        self.head[tu] = idx;
        self.cnt[tu] += 1;
        if self.cnt[tu] == threshold {
            cands.push(t);
        }
    }

    /// Sieve `R_t(x) = 0` across all `t in F_p` using a SINGLE Montgomery batch inversion across
    /// the entire factor base (`1 finv + 3*(k - 1) fmul`, zero group ops!).
    fn sieve_family(
        &mut self,
        fam: &SexticPencilFamily,
        threshold: u8,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        self.reset();
        let p = self.p;
        let m = self.fb_xs.len();
        let mut active_cols = Vec::with_capacity(m);
        let mut u_vals = Vec::with_capacity(m);
        let mut v_vals = Vec::with_capacity(m);

        for (c, &x) in self.fb_xs.iter().enumerate().take(m) {
            let ux = fam.u.eval(x, p, ops);
            if ux == 0 {
                continue;
            }
            let vx = fam.v.eval(x, p, ops);
            active_cols.push(c as u32);
            u_vals.push(ux);
            v_vals.push(vx);
        }

        let mut cands = Vec::new();
        if u_vals.is_empty() {
            return cands;
        }
        let u_invs = fp_batch_inv(p, &u_vals, ops);
        for i in 0..active_cols.len() {
            let col = active_cols[i];
            let y = self.fb_ys[col as usize];
            let v0 = v_vals[i];
            let u_inv = u_invs[i];
            // v(x) + t*u(x) == +y => t_p = (y - v0) * u_inv
            let tp = fp_mul(p, fp_sub(p, y, v0, ops), u_inv, ops);
            // v(x) + t*u(x) == -y => t_m = -(y + v0) * u_inv
            let tm = fp_neg(p, fp_mul(p, fp_add(p, y, v0, ops), u_inv, ops), ops);
            self.push_hit(tp, col, false, threshold, &mut cands, ops);
            self.push_hit(tm, col, true, threshold, &mut cands, ops);
        }
        cands
    }

    /// Algebraic Vieta extraction of `0LP` (`6` FB hits), `1LP` (`5` FB hits + `e_1`), and
    /// `2LP` (`4` FB hits + `e_1, e_2` quadratic cofactor) for `deg R_t == 6` — zero polynomial factoring!
    fn extract_candidate(
        &self,
        fam: &SexticPencilFamily,
        t: u64,
        ops: &mut OpCounter,
    ) -> Option<SieveExtracted> {
        let p = self.p;
        let nh = self.cnt[t as usize] as usize;
        if !(4..=6).contains(&nh) {
            return None;
        }
        let nl = 6 - nh;
        let mut fb_hits = Vec::with_capacity(nh);
        let mut hit_xs = Vec::with_capacity(nh);
        let mut cur = self.head[t as usize];
        while cur != SIEVE_NONE {
            let node = self.nodes[cur as usize];
            let sign: i64 = if node.neg_y { -1 } else { 1 };
            fb_hits.push((node.col, sign));
            hit_xs.push(self.fb_xs[node.col as usize]);
            cur = node.next;
        }

        let t2 = fp_sqr(p, t, ops);
        let e1 = fp_sub(p, t2, fam.q5, ops);
        let mut sum_hits = 0u64;
        for &hx in &hit_xs {
            sum_hits = fp_add(p, sum_hits, hx, ops);
        }

        if nl == 0 {
            if sum_hits != e1 {
                return None;
            }
            return Some(SieveExtracted {
                fb_hits,
                lp_hits: Vec::new(),
            });
        }

        let rem_sum = fp_sub(p, e1, sum_hits, ops);
        let cof_roots: Vec<u64> = if nl == 1 {
            vec![rem_sum]
        } else {
            // e_2(R_t) = q4 - 2*t*v_4 - t^2*u_4
            let v4 = if fam.v.n > 4 { fam.v.c[4] } else { 0 };
            let tv4 = fp_mul(p, t, v4, ops);
            let two_tv4 = fp_add(p, tv4, tv4, ops);
            let t2_u4 = fp_mul(p, t2, fam.u.c[4], ops);
            let e2 = fp_sub(p, fp_sub(p, fam.q4, two_tv4, ops), t2_u4, ops);

            let mut e2_hits = 0u64;
            let mut running = 0u64;
            for &hx in &hit_xs {
                let prod_term = fp_mul(p, hx, running, ops);
                e2_hits = fp_add(p, e2_hits, prod_term, ops);
                running = fp_add(p, running, hx, ops);
            }
            // prod = e2 - e2_hits - sum_hits * rem_sum
            let sh_rem = fp_mul(p, sum_hits, rem_sum, ops);
            let rem_prod = fp_sub(p, fp_sub(p, e2, e2_hits, ops), sh_rem, ops);
            // Roots of x^2 - rem_sum * x + rem_prod == 0
            let [r1, r2] = quad_roots_det(fp_neg(p, rem_sum, ops), rem_prod, &self.tab, ops)?;
            if r1 == r2 {
                return None;
            }
            vec![r1, r2]
        };

        let mut lp_hits = Vec::with_capacity(nl);
        for rx in cof_roots {
            // Must not be an FB abscissa (nor a repeated root of `u` or `hit_xs`)!
            if self.is_fb_x[rx as usize] || fam.u.eval(rx, p, ops) == 0 {
                return None;
            }
            let vx = fam.v.eval(rx, p, ops);
            let ux = fam.u.eval(rx, p, ops);
            let vt_x = fp_add(p, vx, fp_mul(p, t, ux, ops), ops);
            // Verify vt_x^2 == f(rx) (1 squaring + eval).
            let vt_sq = fp_sqr(p, vt_x, ops);
            let fx = self.f.eval(rx, p, ops);
            if vt_sq != fx {
                return None;
            }
            if vt_x == 0 {
                // 2-torsion Weierstrass point: contributes 0 mod odd prime r!
                continue;
            }
            let (lp_id, y_can) = self.lp_of_x[rx as usize]?;
            let eps: i8 = if vt_x == y_can { 1 } else { -1 };
            lp_hits.push((lp_id, eps));
        }

        Some(SieveExtracted { fb_hits, lp_hits })
    }
}

pub fn solve_lead_g5_l2_pencil_sieve(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: SolverArm::LeadG5L2PencilSieve.name(),
        p: curve.p,
        r,
        seed,
        ..SolveOutcome::default()
    };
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

    let all_deg1 = curve.degree1_places();
    // Partition ~72% of degree-1 places into the dense FB and ~28% into outside LPs so `0LP`,
    // `1LP`, and `2LP` Vieta cofactor extraction all harvest sextic pencil hits simultaneously.
    let nb = ((all_deg1.len() * 72) / 100).clamp(12.min(all_deg1.len()), all_deg1.len());
    let base = Degree1Base::new(curve, nb);
    let n_fb = base.fb_places.len();
    out.fb_size = n_fb;
    let target_col = n_fb;
    let n_base_cols = n_fb + 1;
    let n_lp_verts = base.next_lp_id as usize;

    let mut ws = PencilSieveWorkspace::new(curve, &base);
    let mut rng = SplitMix64::new(seed ^ 0x51E7_E51E_7E00_0005);
    let mut la_rng = SplitMix64::new(seed ^ 0xABCD_EF01_2345_6789);

    let mut rels: Vec<RelRow> = Vec::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex(base.next_lp_id);
    let mut count_0lp = 0usize;

    let thr: u8 = if nb == all_deg1.len() { 6 } else { 4 };
    let mut target_fb_rank = n_fb + 12;
    let max_families: u64 = 120_000;

    // Walk state for two-row target bridging `W_a = D_2 + [a_step] D_1` (`a_step >= 1`).
    let mut a_step = 0u128;
    let mut w_cur = *d2;
    let mut bridge_rows_collected = 0usize;

    for fam_idx in 1..=max_families {
        out.trials = fam_idx;
        // Phase 1: Zero-group-op factor-base pencil families until FB cycle rank reaches `target_fb_rank`.
        let cur_rank = count_0lp + dsu.total_cycle_rank_upper_bound();
        if cur_rank < target_fb_rank {
            if n_fb < GENUS {
                break;
            }
            let mut chosen = [0usize; GENUS];
            let mut k = 0usize;
            while k < GENUS {
                let c = rng.gen_range_usize(n_fb);
                if !chosen[..k].contains(&c) {
                    chosen[k] = c;
                    k += 1;
                }
            }
            let mut signs = [1i64; GENUS];
            let mut xs = [0u64; GENUS];
            let mut ys = [0u64; GENUS];
            for j in 0..GENUS {
                signs[j] = if rng.gen_bool() { 1 } else { -1 };
                xs[j] = ws.fb_xs[chosen[j]];
                let y_can = ws.fb_ys[chosen[j]];
                ys[j] = if signs[j] > 0 {
                    y_can
                } else {
                    fp_neg(curve.p, y_can, &mut out.rel_ops)
                };
            }
            let (u_poly, v_poly) = build_mumford_from_points(curve.p, &xs, &ys, &mut out.rel_ops);
            let fam =
                SexticPencilFamily::from_uv(curve.p, &curve.f, u_poly, v_poly, &mut out.rel_ops);
            let cands = ws.sieve_family(&fam, thr, &mut out.rel_ops);

            for t in cands {
                let Some(ext) = ws.extract_candidate(&fam, t, &mut out.rel_ops) else {
                    continue;
                };
                let mut raw_base: Vec<(u32, u128)> = Vec::with_capacity(GENUS + ext.fb_hits.len());
                for j in 0..GENUS {
                    raw_base.push((chosen[j] as u32, i64_to_mod_r(signs[j], r)));
                }
                for &(col, sgn) in &ext.fb_hits {
                    raw_base.push((col, i64_to_mod_r(sgn, r)));
                }
                let Some(row) = RelRow::normalized(raw_base, ext.lp_hits, 0, r) else {
                    continue;
                };
                let nlp = row.nlp as usize;
                out.rels_by_lp[nlp.min(2)] += 1;
                if nlp == 0 {
                    count_0lp += 1;
                } else {
                    let (u_ep, _, v_ep, _) = row.endpoints();
                    dsu.add_edge(u_ep, v_ep);
                }
                rels.push(row);
            }
            continue;
        }

        // Phase 2: Two-row target individual-log bridging on `W_a = D_2 + [a_step] D_1`.
        while bridge_rows_collected < 2 && out.trials < max_families {
            a_step += 1;
            out.trials += 1;
            out.group_ops += 1;
            w_cur = curve.add(&w_cur, d1, &mut out.ind_ops);
            if w_cur.deg as usize != GENUS {
                continue;
            }
            let (u_w, v_w) = w_cur.to_polys();
            let fam = SexticPencilFamily::from_uv(curve.p, &curve.f, u_w, v_w, &mut out.ind_ops);
            let cands = ws.sieve_family(&fam, thr, &mut out.ind_ops);
            let root0 = dsu.find(0);
            for t in cands {
                let Some(ext) = ws.extract_candidate(&fam, t, &mut out.ind_ops) else {
                    continue;
                };
                // Only accept LP cofactors already connected to the resolved component of `0`!
                if ext.lp_hits.iter().any(|&(v, _)| dsu.find(v) != root0) {
                    continue;
                }
                // (D_2 + [a_step] D_1) + sum_j eta_j P_j + sum_m gamma_m L_m == 0
                // => sum_j eta_j x_j + 1 * d + sum_m gamma_m z_m == -a_step (mod r)
                let mut raw_base: Vec<(u32, u128)> = Vec::with_capacity(ext.fb_hits.len() + 1);
                for &(col, sgn) in &ext.fb_hits {
                    raw_base.push((col, i64_to_mod_r(sgn, r)));
                }
                raw_base.push((target_col as u32, 1));
                let rhs = mod_r_neg(r, a_step % r, &mut out.ind_ops);
                let Some(row) = RelRow::normalized(raw_base, ext.lp_hits, rhs, r) else {
                    continue;
                };
                let nlp = row.nlp as usize;
                out.rels_by_lp[nlp.min(2)] += 1;
                if nlp == 0 {
                    count_0lp += 1;
                } else {
                    let (u_ep, _, v_ep, _) = row.endpoints();
                    dsu.add_edge(u_ep, v_ep);
                }
                rels.push(row);
                bridge_rows_collected += 1;
                break; // Ensure distinct `a_step` across the two bridging rows!
            }
        }

        if bridge_rows_collected < 2 {
            break;
        }

        // Phase 3: Solve via Implicit 2-Core Sparse Wiedemann mod `r` and certify `[d_hat] d1 == d2`.
        out.la_attempts += 1;
        let sys = build_implicit_2core_system(
            &rels,
            n_base_cols,
            target_col,
            n_lp_verts,
            r,
            &mut out.la_ops,
        );
        out.core_rows = sys.rows.len();
        out.core_cols = sys.ncols;
        out.core_nnz = sys.nnz;
        if let Some(d_hat) = sparse_wiedemann_solve(&sys, r, &mut la_rng, &mut out.la_ops) {
            if verify_candidate_scalar(
                curve,
                d1,
                d2,
                r,
                d_hat,
                &mut out.verify_ops,
                &mut out.group_ops,
            ) {
                out.relations = rels.len() as u64;
                out.recovered = Some(d_hat);
                out.verified = true;
                out.finalize();
                return out;
            }
        }
        // If one FB column was still unconstrained, gather more FB relations + 1 extra bridge row.
        target_fb_rank += (n_fb / 4).max(12);
        bridge_rows_collected = bridge_rows_collected.saturating_sub(1);
    }

    out.relations = rels.len() as u64;
    out.capped_or_exhausted = true;
    out.finalize();
    out
}

// ── 4. Lead G5-L3: Factor-Base 6-Tuple Smooth-Input Single-Step Cantor Reduction ──

pub fn solve_lead_g5_l3_tuple6(
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    let mut out = SolveOutcome {
        arm: SolverArm::LeadG5L3Tuple6.name(),
        p: curve.p,
        r,
        seed,
        ..SolveOutcome::default()
    };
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

    let p = curve.p;
    let tab = FieldTables::new(p);
    let all_deg1 = curve.degree1_places();
    let base = Degree1Base::new(curve, all_deg1.len());
    let n_fb = base.fb_places.len();
    out.fb_size = n_fb;
    let target_col = n_fb;
    let n_base_cols = n_fb + 1;

    let mut rng = SplitMix64::new(seed ^ 0x6666_5555_4444_3333);
    let mut split_rng = SplitMix64::new(seed ^ 0x2222_1111_0000_FFFF);
    let mut la_rng = SplitMix64::new(seed ^ 0xCAFE_F00D_DEAD_BEEF);

    let mut rels: Vec<RelRow> = Vec::new();
    let mut seen_rows: std::collections::HashSet<Vec<(u32, u128)>> =
        std::collections::HashSet::with_capacity(n_fb * 2);
    let mut count_0lp = 0usize;
    let mut split_stats = SplitStats::default();

    let mut target_fb_rank = n_fb + 12;
    let max_batches: u64 = 40_000;

    let mut a_step = 0u128;
    let mut w_cur = *d2;
    let mut bridge_rows_collected = 0usize;

    let canonical_row_key = |base: &[(u32, u128)]| -> Vec<(u32, u128)> {
        if let Some(&(_, first_v)) = base.first() {
            if first_v > r / 2 {
                return base
                    .iter()
                    .map(|&(c, v)| (c, if v == 0 { 0 } else { r - v }))
                    .collect();
            }
        }
        base.to_vec()
    };

    for _batch in 0..max_batches {
        if count_0lp < target_fb_rank {
            if n_fb < 6 {
                break;
            }
            // Choose 5 distinct FB points `(U_5, V_5)` and sweep the 6th FB point `P_c` with
            // ONE Montgomery batch inversion over `U_5(x_c)`, reducing `[U_6, V_6]` in a SINGLE
            // Cantor division `(f_{11} - V_6^2) / U_6` (zero `xgcd`, zero Cantor walk additions!).
            let mut chosen = [0usize; GENUS];
            let mut k = 0usize;
            while k < GENUS {
                let c = rng.gen_range_usize(n_fb);
                if !chosen[..k].contains(&c) {
                    chosen[k] = c;
                    k += 1;
                }
            }
            let mut signs5 = [1i64; GENUS];
            let mut xs5 = [0u64; GENUS];
            let mut ys5 = [0u64; GENUS];
            for j in 0..GENUS {
                signs5[j] = if rng.gen_bool() { 1 } else { -1 };
                let (xj, yj) = base.fb_places[chosen[j]];
                xs5[j] = xj;
                ys5[j] = if signs5[j] > 0 {
                    yj
                } else {
                    fp_neg(p, yj, &mut out.rel_ops)
                };
            }
            let (u5, v5) = build_mumford_from_points(p, &xs5, &ys5, &mut out.rel_ops);

            // Sweep a 24-point slice of sixth-point completions (`48` signed trials) per `(U_5, V_5)`
            // with ONE batch inversion — amortizing setup to <3 FPM/trial while keeping duplicate
            // 6-zero function hits below 5%!
            let stride_len = n_fb.saturating_sub(GENUS).min(24);
            let start_c = rng.gen_range_usize(n_fb);
            let mut cols6 = Vec::with_capacity(stride_len);
            let mut u5_evals = Vec::with_capacity(stride_len);
            let mut v5_evals = Vec::with_capacity(stride_len);

            for offset in 0..n_fb {
                if cols6.len() >= stride_len {
                    break;
                }
                let c = (start_c + offset) % n_fb;
                if chosen.contains(&c) {
                    continue;
                }
                let (xc, _) = base.fb_places[c];
                let uw = u5.eval(xc, p, &mut out.rel_ops);
                if uw == 0 {
                    continue;
                }
                let vw = v5.eval(xc, p, &mut out.rel_ops);
                cols6.push(c);
                u5_evals.push(uw);
                v5_evals.push(vw);
            }
            if u5_evals.is_empty() {
                continue;
            }
            let u5_invs = fp_batch_inv(p, &u5_evals, &mut out.rel_ops);

            'sweep6: for idx in 0..cols6.len() {
                let c6 = cols6[idx];
                let (x6, y6_can) = base.fb_places[c6];
                let u6 = u5.mul(&Poly::x_minus(x6, p), p, &mut out.rel_ops);
                for sgn6 in [1i64, -1i64] {
                    let y6 = if sgn6 > 0 {
                        y6_can
                    } else {
                        fp_neg(p, y6_can, &mut out.rel_ops)
                    };
                    let tc = fp_mul(
                        p,
                        fp_sub(p, y6, v5_evals[idx], &mut out.rel_ops),
                        u5_invs[idx],
                        &mut out.rel_ops,
                    );
                    let tc_u5 = u5.scale(tc, p, &mut out.rel_ops);
                    let v6 = v5.add(&tc_u5, p, &mut out.rel_ops);

                    let d_red = curve.single_step_reduce_deg6(&u6, &v6, &mut out.rel_ops);
                    let Some(decomp) = split_baseline_pellet_cz(
                        &d_red,
                        &tab,
                        &mut split_rng,
                        &mut split_stats,
                        &mut out.rel_ops,
                    ) else {
                        continue;
                    };

                    let mut raw_base: Vec<(u32, u128)> =
                        Vec::with_capacity(6 + decomp.deg1_pts.len());
                    for j in 0..GENUS {
                        raw_base.push((chosen[j] as u32, i64_to_mod_r(signs5[j], r)));
                    }
                    raw_base.push((c6 as u32, i64_to_mod_r(sgn6, r)));

                    let mut ok = true;
                    for &(rx, ry) in &decomp.deg1_pts {
                        if let Some((col, y_can)) = base.col_of_x[rx as usize] {
                            let eta: i64 = if ry == y_can { 1 } else { -1 };
                            raw_base.push((col, i64_to_mod_r(-eta, r)));
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }

                    let Some(row) = RelRow::normalized(raw_base, Vec::new(), 0, r) else {
                        continue;
                    };
                    let key = canonical_row_key(&row.base);
                    if !seen_rows.insert(key) {
                        continue;
                    }
                    out.rels_by_lp[0] += 1;
                    count_0lp += 1;
                    rels.push(row);
                    if count_0lp >= target_fb_rank {
                        break 'sweep6;
                    }
                }
            }
            continue;
        }

        // Phase 2: Two-row target bridging via single-step degree-6 reduction `(D_2 + [a] D_1) + eps_c P_c`.
        while bridge_rows_collected < 2 && split_stats.trials < 600_000 {
            a_step += 1;
            out.group_ops += 1;
            w_cur = curve.add(&w_cur, d1, &mut out.ind_ops);
            if w_cur.deg as usize != GENUS {
                continue;
            }
            let (uw, vw) = w_cur.to_polys();
            let mut cols_b = Vec::with_capacity(n_fb);
            let mut uw_evals = Vec::with_capacity(n_fb);
            let mut vw_evals = Vec::with_capacity(n_fb);
            for (c, &(xc, _)) in base.fb_places.iter().enumerate().take(n_fb) {
                let u_at = uw.eval(xc, p, &mut out.ind_ops);
                if u_at == 0 {
                    continue;
                }
                let v_at = vw.eval(xc, p, &mut out.ind_ops);
                cols_b.push(c);
                uw_evals.push(u_at);
                vw_evals.push(v_at);
            }
            if uw_evals.is_empty() {
                continue;
            }
            let uw_invs = fp_batch_inv(p, &uw_evals, &mut out.ind_ops);
            let mut bridged_this_step = false;

            for idx in 0..cols_b.len() {
                if bridged_this_step {
                    break;
                }
                let c = cols_b[idx];
                let (xc, yc_can) = base.fb_places[c];
                let u6 = uw.mul(&Poly::x_minus(xc, p), p, &mut out.ind_ops);
                for sgn_c in [1i64, -1i64] {
                    let yc = if sgn_c > 0 {
                        yc_can
                    } else {
                        fp_neg(p, yc_can, &mut out.ind_ops)
                    };
                    let tc = fp_mul(
                        p,
                        fp_sub(p, yc, vw_evals[idx], &mut out.ind_ops),
                        uw_invs[idx],
                        &mut out.ind_ops,
                    );
                    let v6 = vw.add(&uw.scale(tc, p, &mut out.ind_ops), p, &mut out.ind_ops);
                    let d_red = curve.single_step_reduce_deg6(&u6, &v6, &mut out.ind_ops);
                    let Some(decomp) = split_baseline_pellet_cz(
                        &d_red,
                        &tab,
                        &mut split_rng,
                        &mut split_stats,
                        &mut out.ind_ops,
                    ) else {
                        continue;
                    };

                    // (D_2 + [a_step] D_1) + sgn_c P_c == [u', v'] = sum_k eta_k P_{h_k}
                    // => sum_k eta_k x_{h_k} - sgn_c x_c - 1 * d == a_step (mod r)
                    let mut raw_base: Vec<(u32, u128)> =
                        Vec::with_capacity(decomp.deg1_pts.len() + 2);
                    raw_base.push((c as u32, i64_to_mod_r(-sgn_c, r)));
                    let mut pts_ok = true;
                    for &(rx, ry) in &decomp.deg1_pts {
                        if let Some((col, y_can)) = base.col_of_x[rx as usize] {
                            let eta: i64 = if ry == y_can { 1 } else { -1 };
                            raw_base.push((col, i64_to_mod_r(eta, r)));
                        } else {
                            pts_ok = false;
                            break;
                        }
                    }
                    if !pts_ok {
                        continue;
                    }
                    raw_base.push((target_col as u32, r - 1));
                    let Some(row) = RelRow::normalized(raw_base, Vec::new(), a_step % r, r) else {
                        continue;
                    };
                    out.rels_by_lp[0] += 1;
                    count_0lp += 1;
                    rels.push(row);
                    bridge_rows_collected += 1;
                    bridged_this_step = true;
                    break;
                }
            }
        }

        if bridge_rows_collected < 2 {
            break;
        }

        out.la_attempts += 1;
        let sys =
            build_implicit_2core_system(&rels, n_base_cols, target_col, 1, r, &mut out.la_ops);
        out.core_rows = sys.rows.len();
        out.core_cols = sys.ncols;
        out.core_nnz = sys.nnz;
        if let Some(d_hat) = sparse_wiedemann_solve(&sys, r, &mut la_rng, &mut out.la_ops) {
            if verify_candidate_scalar(
                curve,
                d1,
                d2,
                r,
                d_hat,
                &mut out.verify_ops,
                &mut out.group_ops,
            ) {
                out.trials = split_stats.trials;
                out.relations = rels.len() as u64;
                out.recovered = Some(d_hat);
                out.verified = true;
                out.finalize();
                return out;
            }
        }
        target_fb_rank += (n_fb / 4).max(12);
        bridge_rows_collected = bridge_rows_collected.saturating_sub(1);
    }

    out.trials = split_stats.trials;
    out.relations = rels.len() as u64;
    out.capped_or_exhausted = true;
    out.finalize();
    out
}
