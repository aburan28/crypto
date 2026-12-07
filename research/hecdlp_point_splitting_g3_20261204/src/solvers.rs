//! Coordinate-only Genus-3 HECDLP solvers (`solve(curve, d1, d2, r, seed, method)`),
//! implementing `Baseline-IC` (`Full` & `2LP-Tree`), Leads `G3-L1`, `G3-L2`, `G3-L3`, `G3-L4`,
//! and `Baseline-Rho` (distinguished-point negation-class walk on `Jac(C_3)(F_p)`).

use std::collections::HashMap;

use crate::curve::{Genus3Curve, MumfordDiv3};
use crate::field::{
    add_mod_u128, inv_mod_u128, mix64, mul_mod_u128, neg_mod_u128, sub_mod_u128, Fp, OpCount,
    QuadTable, Rng64,
};
use crate::linalg::{solve_relation_system, LaStats, LaVariant, RawRel};
use crate::splitting::{
    canonicalize_quad_divisor, solve_quadratic, split_divisor_baseline_cz,
    split_divisor_unrolled_frob_vieta, split_divisor_zero_cz, CanonQuadDiv, SplitOutcome,
    ZeroCzCubicCtx,
};

/// Solver configuration for Genus-3 Jacobian discrete logarithm benchmarking.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SolverMethod {
    /// Baseline-IC (Full degree-1 factor base, standard Cantor + Pellet + `x^p mod u` + CZ).
    BaselineIcFull,
    /// Baseline-IC (`2LP-Tree` GTTD spanning tree, standard Cantor + Pellet + `x^p mod u` + CZ).
    BaselineIc2LpTree { c_base: f64 },
    /// Lead G3-L1 (Unrolled register degree-3 Frobenius + deterministic shift + Vieta quadratic cofactor).
    LeadG3L1UnrolledFrob { c_base: f64 },
    /// Lead G3-L1a (Zero-CZ depressed-cubic Lucas/AMM `(3)`-cycle screen + Vieta completion).
    LeadG3L1ZeroCz { c_base: f64 },
    /// Lead G3-L1b (`Quad-1LP` `(1,2)` irreducible-quadratic LP + `(1,1,1)` 2LP graph).
    LeadG3L1Quad1Lp { c_base: f64 },
    /// Lead G3-L2 (`W`-lane batched Montgomery unrolled degree-3 addition walk + Zero-CZ + `2LP-Tree`).
    LeadG3L2BatchedWalk { c_base: f64, lanes: usize },
    /// Lead G3-L3 (Nagao quartic-residual pencil sieve `R_t(x) = (f_7 - (v + t u)^2)/u` + two-row descent).
    LeadG3L3PencilSieve { c_base: f64, la: LaVariant },
    /// Lead G3-L4a (`G3-L1 Zero-CZ` + `G3-L2 W=32` + Gain-Graph Shortest-Cycle BFS Basis).
    LeadG3L4ShortCycle { c_base: f64 },
    /// Lead G3-L4b (`G3-L1 Zero-CZ` + `G3-L2 W=32` + Implicit 2-Core Unmaterialized Wiedemann).
    LeadG3L4Implicit2Core { c_base: f64 },
    /// Reference negation-class distinguished-point Pollard rho on `Jac(C_3)(F_p)`.
    BaselineRho,
}

impl SolverMethod {
    pub fn label(&self) -> String {
        match *self {
            Self::BaselineIcFull => "Baseline-IC-Full".into(),
            Self::BaselineIc2LpTree { c_base } => format!("Baseline-IC-2LP-Tree(c={c_base:.1})"),
            Self::LeadG3L1UnrolledFrob { c_base } => format!("G3-L1-UnrolledFrob(c={c_base:.1})"),
            Self::LeadG3L1ZeroCz { c_base } => format!("G3-L1-ZeroCZ(c={c_base:.1})"),
            Self::LeadG3L1Quad1Lp { c_base } => format!("G3-L1-Quad1LP(c={c_base:.1})"),
            Self::LeadG3L2BatchedWalk { c_base, lanes } => {
                format!("G3-L2-BatchWalk-W{lanes}(c={c_base:.1})")
            }
            Self::LeadG3L3PencilSieve { c_base, la } => {
                format!("G3-L3-PencilSieve-{}(c={c_base:.1})", la.name())
            }
            Self::LeadG3L4ShortCycle { c_base } => {
                format!("G3-L4-ShortCycleBFS(c={c_base:.1})")
            }
            Self::LeadG3L4Implicit2Core { c_base } => {
                format!("G3-L4-Implicit2Core(c={c_base:.1})")
            }
            Self::BaselineRho => "Baseline-Rho".into(),
        }
    }
}

/// Complete op-counted receipt returned by coordinate-only `solve(...)`.
#[derive(Clone, Debug, Default)]
pub struct SolveReceipt {
    pub method: String,
    pub p: u64,
    pub r: u128,
    pub seed: u64,
    pub recovered_d: Option<u128>,
    pub verified: bool,
    pub rejected_reason: Option<&'static str>,
    pub setup_ops: OpCount,
    pub walk_ops: OpCount,
    pub split_ops: OpCount,
    pub ind_ops: OpCount,
    pub la_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
    pub group_steps: u64,
    pub fb_size: usize,
    pub candidate_trials: u64,
    pub raw_splits: u64,
    pub quad_1lp_splits: u64,
    pub relations_collected: usize,
    pub rels_by_lp: [usize; 3],
    pub la_attempts: u32,
    pub la_stats: LaStats,
}

impl SolveReceipt {
    pub fn finalize_totals(&mut self) {
        self.total_ops = self.setup_ops
            + self.walk_ops
            + self.split_ops
            + self.ind_ops
            + self.la_ops
            + self.verify_ops;
    }

    #[inline]
    pub fn total_fpm(&self) -> u64 {
        self.total_ops.fpm()
    }

    #[inline]
    pub fn rel_fpm(&self) -> u64 {
        (self.setup_ops + self.walk_ops + self.split_ops + self.ind_ops).fpm()
    }

    #[inline]
    pub fn la_fpm(&self) -> u64 {
        self.la_ops.fpm()
    }
}

/// GTTD double-large-prime factor-base size `ceil(c_base * p^{2/3})` for genus `g = 3`.
#[inline]
pub fn fb_size_g3(p: u64, c_base: f64) -> usize {
    let raw = (c_base * (p as f64).powf(2.0 / 3.0)).ceil() as usize;
    raw.clamp(8, p as usize)
}

/// Coordinate-only Genus-3 HECDLP entrypoint:
/// Given `(curve, d1, d2, r, seed, method)`, recovers `d in [0, r)` satisfying `[d] d1 == d2`
/// on `Jac(C_3)(F_p)` without access to any secret scalar, verifying `[d_hat] d1 == d2` before
/// returning `Some(d_hat)`.
pub fn solve(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    method: SolverMethod,
) -> SolveReceipt {
    let mut rec = SolveReceipt {
        method: method.label(),
        p: curve.p,
        r,
        seed,
        ..Default::default()
    };

    // Coordinate & subgroup membership validation (charged to `verify_ops`):
    if r < 3 {
        rec.rejected_reason = Some("invalid_prime_order");
        rec.finalize_totals();
        return rec;
    }
    if !curve.is_valid_divisor(d1, &mut rec.verify_ops)
        || !curve.is_valid_divisor(d2, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid_mumford_divisor");
        rec.finalize_totals();
        return rec;
    }
    if d1.is_identity() {
        rec.rejected_reason = Some("identity_generator");
        rec.finalize_totals();
        return rec;
    }
    if !curve.scalar_mul(d1, r, &mut rec.verify_ops).is_identity() {
        rec.rejected_reason = Some("generator_not_in_r_subgroup");
        rec.finalize_totals();
        return rec;
    }
    if !curve.scalar_mul(d2, r, &mut rec.verify_ops).is_identity() {
        rec.rejected_reason = Some("target_not_in_r_subgroup");
        rec.finalize_totals();
        return rec;
    }
    if d2.is_identity() {
        rec.recovered_d = Some(0);
        rec.verified = true;
        rec.finalize_totals();
        return rec;
    }
    if d1 == d2 {
        rec.recovered_d = Some(1);
        rec.verified = true;
        rec.finalize_totals();
        return rec;
    }

    match method {
        SolverMethod::BaselineRho => solve_pollard_rho(curve, d1, d2, r, seed, &mut rec),
        SolverMethod::LeadG3L3PencilSieve { c_base, la } => {
            solve_pencil_sieve_g3(curve, d1, d2, r, seed, c_base, la, &mut rec)
        }
        SolverMethod::BaselineIcFull => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: true,
                c_base: 1.0,
                max_lp: 0,
                split_mode: WalkSplitMode::BaselineCz,
                batch_lanes: 0,
                la_variant: LaVariant::SpanningTreeGttd,
            },
            &mut rec,
        ),
        SolverMethod::BaselineIc2LpTree { c_base } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::BaselineCz,
                batch_lanes: 0,
                la_variant: LaVariant::SpanningTreeGttd,
            },
            &mut rec,
        ),
        SolverMethod::LeadG3L1UnrolledFrob { c_base } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::UnrolledFrobVieta,
                batch_lanes: 0,
                la_variant: LaVariant::SpanningTreeGttd,
            },
            &mut rec,
        ),
        SolverMethod::LeadG3L1ZeroCz { c_base } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::ZeroCzCubic,
                batch_lanes: 0,
                la_variant: LaVariant::SpanningTreeGttd,
            },
            &mut rec,
        ),
        SolverMethod::LeadG3L1Quad1Lp { c_base } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::Quad1LpAugmented,
                batch_lanes: 32,
                la_variant: LaVariant::ShortestCycleBfs,
            },
            &mut rec,
        ),
        SolverMethod::LeadG3L2BatchedWalk { c_base, lanes } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::ZeroCzCubic,
                batch_lanes: lanes.max(2),
                la_variant: LaVariant::SpanningTreeGttd,
            },
            &mut rec,
        ),
        SolverMethod::LeadG3L4ShortCycle { c_base } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::ZeroCzCubic,
                batch_lanes: 32,
                la_variant: LaVariant::ShortestCycleBfs,
            },
            &mut rec,
        ),
        SolverMethod::LeadG3L4Implicit2Core { c_base } => solve_walk_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WalkIcCfg {
                full_fb: false,
                c_base,
                max_lp: 2,
                split_mode: WalkSplitMode::ZeroCzCubic,
                batch_lanes: 32,
                la_variant: LaVariant::Implicit2Core,
            },
            &mut rec,
        ),
    }

    rec.finalize_totals();
    rec
}

// ── Shared Factor Base & LP Graph Tracker ────────────────────────────────────

const NONE_COL: u32 = u32::MAX;

struct FactorBase {
    xs: Vec<u32>,
    ys: Vec<u32>,
    col_of_x: Vec<u32>,
}

impl FactorBase {
    fn build(curve: &Genus3Curve, target_cols: usize, qt: &QuadTable, ops: &mut OpCount) -> Self {
        let p = curve.p;
        let mut col_of_x = vec![NONE_COL; p as usize];
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for x in 0..p {
            if xs.len() >= target_cols {
                break;
            }
            let fx = curve.eval_f(x, ops);
            if qt.legendre(fx, ops) == 1 {
                let y = qt.sqrt_opt(fx, ops).expect("square");
                col_of_x[x as usize] = xs.len() as u32;
                xs.push(x as u32);
                ys.push(y as u32);
            }
        }
        Self { xs, ys, col_of_x }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum LpKey {
    Deg1(u32),
    Quad(CanonQuadDiv),
}

struct LpGraphTracker {
    map: HashMap<LpKey, u32>,
    parent: Vec<u32>,
    edges_in_comp: Vec<u32>,
    verts_in_comp: Vec<u32>,
    zero_lp_count: usize,
}

impl LpGraphTracker {
    fn new() -> Self {
        Self {
            map: HashMap::new(),
            parent: vec![0],
            edges_in_comp: vec![0],
            verts_in_comp: vec![1],
            zero_lp_count: 0,
        }
    }

    fn n_verts(&self) -> usize {
        self.parent.len()
    }

    fn get_or_insert(&mut self, key: LpKey) -> u32 {
        if let Some(&id) = self.map.get(&key) {
            return id;
        }
        let id = self.parent.len() as u32;
        self.map.insert(key, id);
        self.parent.push(id);
        self.edges_in_comp.push(0);
        self.verts_in_comp.push(1);
        id
    }

    fn existing_id(&self, key: &LpKey) -> Option<u32> {
        self.map.get(key).copied()
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let gp = self.parent[self.parent[x as usize] as usize];
            self.parent[x as usize] = gp;
            x = gp;
        }
        x
    }

    fn record_rel(&mut self, rel: &RawRel) {
        if rel.nlp == 0 {
            self.zero_lp_count += 1;
            return;
        }
        let (a, _, b, _) = rel.lp_endpoints();
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            self.edges_in_comp[ra as usize] += 1;
        } else {
            self.parent[rb as usize] = ra;
            self.edges_in_comp[ra as usize] += self.edges_in_comp[rb as usize] + 1;
            self.verts_in_comp[ra as usize] += self.verts_in_comp[rb as usize];
        }
    }

    /// Independent cycles reachable from vertex `0`.
    fn cycles_comp0(&mut self) -> usize {
        let r0 = self.find(0) as usize;
        let cyc = (self.edges_in_comp[r0] as isize) - (self.verts_in_comp[r0] as isize) + 1;
        self.zero_lp_count + (cyc.max(0) as usize)
    }

    /// Total cycles across all LP components (relevant for Gain-Graph ShortestCycle & Implicit2Core).
    fn total_cycles_all_comps(&mut self) -> usize {
        let mut total = self.zero_lp_count;
        for v in 0..(self.parent.len() as u32) {
            if self.parent[v as usize] == v {
                let c = (self.edges_in_comp[v as usize] as isize)
                    - (self.verts_in_comp[v as usize] as isize)
                    + 1;
                if c > 0 {
                    // Unrooted component uses 1 frustrated cycle to pin to 0, rest yield rows:
                    let eff = if v == 0 {
                        c as usize
                    } else {
                        (c as usize).saturating_sub(1)
                    };
                    total += eff;
                }
            }
        }
        total
    }
}

// ── Walk-Based Index Calculus Engine (Baseline-IC, G3-L1, G3-L2, G3-L4) ─────

#[derive(Clone, Copy, PartialEq, Eq)]
enum WalkSplitMode {
    BaselineCz,
    UnrolledFrobVieta,
    ZeroCzCubic,
    Quad1LpAugmented,
}

#[derive(Clone, Copy)]
struct WalkIcCfg {
    full_fb: bool,
    c_base: f64,
    max_lp: usize,
    split_mode: WalkSplitMode,
    batch_lanes: usize,
    la_variant: LaVariant,
}

#[derive(Clone, Copy)]
struct WalkLane {
    div: MumfordDiv3,
    alpha: u128,
    beta: u128,
    steps_since_seed: u64,
}

fn solve_walk_ic(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    cfg: WalkIcCfg,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ 0xA1B2_C3D4_E5F6_0718);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let want_fb = if cfg.full_fb {
        usize::MAX
    } else {
        fb_size_g3(p, cfg.c_base)
    };
    let fb = FactorBase::build(curve, want_fb, &qt, &mut rec.setup_ops);
    rec.fb_size = fb.xs.len();

    let zctx = matches!(
        cfg.split_mode,
        WalkSplitMode::ZeroCzCubic
            | WalkSplitMode::UnrolledFrobVieta
            | WalkSplitMode::Quad1LpAugmented
    )
    .then(|| ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops));

    // Precompute 24 jump divisors J_k = [a_k] d1 + [b_k] d2
    const NJUMPS: usize = 24;
    let short_bound = r.min(1 << 14);
    let mut jumps: Vec<(MumfordDiv3, u128, u128)> = Vec::with_capacity(NJUMPS);
    for _ in 0..NJUMPS {
        let a = 1 + rng.gen_range_u128(short_bound - 1);
        let b = 1 + rng.gen_range_u128(short_bound - 1);
        let ad1 = curve.scalar_mul(d1, a, &mut rec.setup_ops);
        let bd2 = curve.scalar_mul(d2, b, &mut rec.setup_ops);
        let jdiv = curve.cantor_add(&ad1, &bd2, &mut rec.setup_ops);
        jumps.push((jdiv, a, b));
    }

    let restart_cap = (((r as f64).sqrt() / 2.0) as u64).clamp(32, 4096);
    let n_lanes = if cfg.batch_lanes >= 2 {
        cfg.batch_lanes
    } else {
        1
    };

    let init_lane = |rng: &mut Rng64, walk_ops: &mut OpCount, group_steps: &mut u64| -> WalkLane {
        let a = rng.gen_nonzero_u128(r);
        let b = rng.gen_nonzero_u128(r);
        let ad1 = curve.scalar_mul(d1, a, walk_ops);
        let bd2 = curve.scalar_mul(d2, b, walk_ops);
        *group_steps += 2;
        let div = curve.cantor_add(&ad1, &bd2, walk_ops);
        *group_steps += 1;
        WalkLane {
            div,
            alpha: a,
            beta: b,
            steps_since_seed: 0,
        }
    };

    let mut lanes: Vec<WalkLane> = (0..n_lanes)
        .map(|_| init_lane(&mut rng, &mut rec.walk_ops, &mut rec.group_steps))
        .collect();

    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpGraphTracker::new();
    let margin = 18 + fb.xs.len() / 6;
    let mut target_cycles = fb.xs.len() + margin;
    let max_trials: u64 = p.saturating_mul(900).max(250_000);

    let mut lhs_buf = vec![MumfordDiv3::IDENTITY; n_lanes];
    let mut rhs_buf = vec![MumfordDiv3::IDENTITY; n_lanes];
    let mut out_buf = vec![MumfordDiv3::IDENTITY; n_lanes];

    while rec.candidate_trials < max_trials {
        // Step all lanes once (either 1-lane Cantor or W-lane batched Montgomery fast addition):
        if n_lanes == 1 {
            if lanes[0].steps_since_seed >= restart_cap || lanes[0].div.is_identity() {
                lanes[0] = init_lane(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
            } else {
                let j_idx = (lanes[0].div.key() as usize) % NJUMPS;
                let (jdiv, ja, jb) = jumps[j_idx];
                lanes[0].div = curve.cantor_add(&lanes[0].div, &jdiv, &mut rec.walk_ops);
                lanes[0].alpha = add_mod_u128(lanes[0].alpha, ja, r);
                lanes[0].beta = add_mod_u128(lanes[0].beta, jb, r);
                lanes[0].steps_since_seed += 1;
                rec.group_steps += 1;
            }
        } else {
            for i in 0..n_lanes {
                if lanes[i].steps_since_seed >= restart_cap || lanes[i].div.is_identity() {
                    lanes[i] = init_lane(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
                }
                let j_idx =
                    ((lanes[i].div.key() ^ (i as u64 * 0x517C_C1B7_2722_0A95)) as usize) % NJUMPS;
                let (jdiv, ja, jb) = jumps[j_idx];
                lhs_buf[i] = lanes[i].div;
                rhs_buf[i] = jdiv;
                lanes[i].alpha = add_mod_u128(lanes[i].alpha, ja, r);
                lanes[i].beta = add_mod_u128(lanes[i].beta, jb, r);
                lanes[i].steps_since_seed += 1;
            }
            curve.fast_add_batch(&lhs_buf, &rhs_buf, &mut out_buf, &mut rec.walk_ops);
            rec.group_steps += n_lanes as u64;
            for i in 0..n_lanes {
                lanes[i].div = out_buf[i];
            }
        }

        // Test divisor splitting on each stepped lane:
        for lane in &lanes {
            let cur = &lane.div;
            if cur.is_identity() {
                continue;
            }
            rec.candidate_trials += 1;
            let outcome = match cfg.split_mode {
                WalkSplitMode::BaselineCz => {
                    split_divisor_baseline_cz(p, cur.deg, &cur.u, &qt, &mut rng, &mut rec.split_ops)
                }
                WalkSplitMode::UnrolledFrobVieta => split_divisor_unrolled_frob_vieta(
                    p,
                    cur.deg,
                    &cur.u,
                    &qt,
                    false,
                    &mut rec.split_ops,
                ),
                WalkSplitMode::ZeroCzCubic => split_divisor_zero_cz(
                    p,
                    cur.deg,
                    &cur.u,
                    &qt,
                    zctx.as_ref().unwrap(),
                    &mut rec.split_ops,
                ),
                WalkSplitMode::Quad1LpAugmented => split_divisor_unrolled_frob_vieta(
                    p,
                    cur.deg,
                    &cur.u,
                    &qt,
                    true,
                    &mut rec.split_ops,
                ),
            };

            match outcome {
                SplitOutcome::Reject => continue,
                SplitOutcome::LinearRoots { count, roots } => {
                    rec.raw_splits += 1;
                    let mut fb_terms = Vec::with_capacity(count);
                    let mut lps: Vec<(u32, i8)> = Vec::new();
                    let half = (p - 1) / 2;
                    for &x in &roots[..count] {
                        // Evaluate y = v(x) mod p:
                        let y = eval_v_deg3(fp, &cur.v, cur.deg, x, &mut rec.split_ops);
                        if y == 0 {
                            continue; // 2-torsion place -> log 0 mod odd r
                        }
                        let eps: i8 = if y <= half { 1 } else { -1 };
                        let col = fb.col_of_x[x as usize];
                        if col != NONE_COL {
                            fb_terms.push((col, eps));
                        } else {
                            let vid = tracker.get_or_insert(LpKey::Deg1(x as u32));
                            lps.push((vid, eps));
                        }
                    }
                    if lps.len() > cfg.max_lp {
                        continue;
                    }
                    if fb_terms.is_empty() && lps.is_empty() {
                        continue;
                    }
                    let mut lp_arr = [(0u32, 0i8); 2];
                    for (k, &it) in lps.iter().enumerate() {
                        lp_arr[k] = it;
                    }
                    // R = [alpha] d1 + [beta] d2 = sum eps_j P_j
                    // => sum eps_j ell(P_j) + (-beta) * d == alpha (mod r)
                    let mut rel = RawRel {
                        fb: fb_terms,
                        lp: lp_arr,
                        nlp: lps.len() as u8,
                        tcoef: neg_mod_u128(lane.beta, r),
                        rhs: lane.alpha % r,
                    };
                    rel.canonicalize(r);
                    rec.rels_by_lp[rel.nlp as usize] += 1;
                    tracker.record_rel(&rel);
                    rels.push(rel);
                }
                SplitOutcome::Quad1Lp { r1, q0, q1 } => {
                    // Only profitable when the linear root r1 is ALREADY in the dense factor base,
                    // so `[Q_2(x), +-V_0(x)]` acts as a single large prime (`Quad-1LP`)!
                    let col = fb.col_of_x[r1 as usize];
                    if col == NONE_COL {
                        continue;
                    }
                    let Some((cquad, q_sign)) =
                        canonicalize_quad_divisor(p, q0, q1, &cur.v, &qt, &mut rec.split_ops)
                    else {
                        continue;
                    };
                    rec.raw_splits += 1;
                    rec.quad_1lp_splits += 1;
                    let half = (p - 1) / 2;
                    let y1 = eval_v_deg3(fp, &cur.v, cur.deg, r1, &mut rec.split_ops);
                    let mut fb_terms = Vec::new();
                    if y1 != 0 {
                        let eps1: i8 = if y1 <= half { 1 } else { -1 };
                        fb_terms.push((col, eps1));
                    }
                    let mut lp_arr = [(0u32, 0i8); 2];
                    let mut nlp = 0u8;
                    if q_sign != 0 {
                        let vid = tracker.get_or_insert(LpKey::Quad(cquad));
                        lp_arr[0] = (vid, q_sign);
                        nlp = 1;
                    }
                    if fb_terms.is_empty() && nlp == 0 {
                        continue;
                    }
                    let mut rel = RawRel {
                        fb: fb_terms,
                        lp: lp_arr,
                        nlp,
                        tcoef: neg_mod_u128(lane.beta, r),
                        rhs: lane.alpha % r,
                    };
                    rel.canonicalize(r);
                    rec.rels_by_lp[rel.nlp as usize] += 1;
                    tracker.record_rel(&rel);
                    rels.push(rel);
                }
            }
        }

        let avail_cycles = match cfg.la_variant {
            LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
            LaVariant::ShortestCycleBfs | LaVariant::Implicit2Core => {
                tracker.total_cycles_all_comps()
            }
        };

        if avail_cycles >= target_cycles {
            rec.la_attempts += 1;
            let (cand_opt, stats) = solve_relation_system(
                cfg.la_variant,
                &rels,
                fb.xs.len(),
                tracker.n_verts(),
                r,
                &mut rng,
                &mut rec.la_ops,
            );
            rec.la_stats = stats;
            if let Some(d_hat) = cand_opt {
                let check = curve.scalar_mul(d1, d_hat, &mut rec.verify_ops);
                if check == *d2 {
                    rec.recovered_d = Some(d_hat);
                    rec.verified = true;
                    rec.relations_collected = rels.len();
                    return;
                }
            }
            target_cycles += (fb.xs.len() / 4).max(16);
        }
    }

    rec.relations_collected = rels.len();
    rec.rejected_reason = Some("trial_budget_exhausted");
}

#[inline]
fn eval_v_deg3(fp: Fp, v: &[u64; 3], deg: u8, x: u64, ops: &mut OpCount) -> u64 {
    match deg {
        0 => 0,
        1 => v[0],
        2 => {
            let t = fp.mul(v[1], x, ops);
            fp.add(t, v[0], ops)
        }
        _ => {
            let t1 = fp.mul(v[2], x, ops);
            let s1 = fp.add(t1, v[1], ops);
            let t2 = fp.mul(s1, x, ops);
            fp.add(t2, v[0], ops)
        }
    }
}

// ── Lead G3-L3: Nagao Quartic-Residual Pencil Sieve + Two-Row Descent ───────

#[derive(Clone, Copy)]
struct SieveHitNode {
    t: u32,
    col: u32,
    neg: bool,
    next: u32,
}

struct PencilFamily {
    u: [u64; 4], // monic deg 3: u[3] == 1
    v: [u64; 3], // deg <= 2
    q3: u64,     // f6 - u2
    q2: u64,     // f5 - u2*q3 - u1
}

impl PencilFamily {
    #[inline]
    fn from_mumford(curve: &Genus3Curve, div: &MumfordDiv3, ops: &mut OpCount) -> Option<Self> {
        if div.deg != 3 {
            return None;
        }
        let fp = Fp::new(curve.p);
        let u = [div.u[0], div.u[1], div.u[2], 1];
        let v = div.v;
        let q3 = fp.sub(curve.f[6], u[2], ops);
        let u2_q3 = fp.mul(u[2], q3, ops);
        let q2_1 = fp.sub(curve.f[5], u2_q3, ops);
        let q2 = fp.sub(q2_1, u[1], ops);
        Some(Self { u, v, q3, q2 })
    }

    /// Construct `u(x) = (x - x0)(x - x1)(x - x2)` and Lagrange `v(x)` in ONE `finv`!
    fn from_three_fb_points(
        curve: &Genus3Curve,
        xs: [u64; 3],
        ys: [u64; 3],
        ops: &mut OpCount,
    ) -> Self {
        let fp = Fp::new(curve.p);
        let (x0, x1, x2) = (xs[0], xs[1], xs[2]);

        // u(x) = (x - x0)(x - x1)(x - x2)
        let s01 = fp.add(x0, x1, ops);
        let p01 = fp.mul(x0, x1, ops);
        let s012 = fp.add(s01, x2, ops);
        let u2 = fp.neg(s012, ops);
        let s01_x2 = fp.mul(s01, x2, ops);
        let u1 = fp.add(p01, s01_x2, ops);
        let p012 = fp.mul(p01, x2, ops);
        let u0 = fp.neg(p012, ops);
        let u = [u0, u1, u2, 1];

        // 3-point Lagrange interpolation sharing ONE field inversion:
        let d01 = fp.sub(x0, x1, ops);
        let d02 = fp.sub(x0, x2, ops);
        let d12 = fp.sub(x1, x2, ops);
        let prod01_02 = fp.mul(d01, d02, ops);
        let prod_all = fp.mul(prod01_02, d12, ops);
        let inv_all = fp.inv(prod_all, ops);

        // w0 = 1 / ((x0 - x1)(x0 - x2)) = d12 * inv_all
        // w1 = 1 / ((x1 - x0)(x1 - x2)) = -d02 * inv_all
        // w2 = 1 / ((x2 - x0)(x2 - x1)) = d01 * inv_all
        let c0 = fp.mul(ys[0], fp.mul(d12, inv_all, ops), ops);
        let c1 = fp.mul(ys[1], fp.neg(fp.mul(d02, inv_all, ops), ops), ops);
        let c2 = fp.mul(ys[2], fp.mul(d01, inv_all, ops), ops);

        // Basis quadratics:
        // L0(x) = (x - x1)(x - x2) = x^2 - (x1 + x2)x + x1*x2
        // L1(x) = (x - x0)(x - x2) = x^2 - (x0 + x2)x + x0*x2
        // L2(x) = (x - x0)(x - x1) = x^2 - s01*x + p01
        let s12 = fp.add(x1, x2, ops);
        let p12 = fp.mul(x1, x2, ops);
        let s02 = fp.add(x0, x2, ops);
        let p02 = fp.mul(x0, x2, ops);

        let v2 = fp.add(fp.add(c0, c1, ops), c2, ops);
        let v1_pos = fp.add(
            fp.add(fp.mul(c0, s12, ops), fp.mul(c1, s02, ops), ops),
            fp.mul(c2, s01, ops),
            ops,
        );
        let v1 = fp.neg(v1_pos, ops);
        let v0 = fp.add(
            fp.add(fp.mul(c0, p12, ops), fp.mul(c1, p02, ops), ops),
            fp.mul(c2, p01, ops),
            ops,
        );

        let q3 = fp.sub(curve.f[6], u2, ops);
        let u2_q3 = fp.mul(u2, q3, ops);
        let q2 = fp.sub(fp.sub(curve.f[5], u2_q3, ops), u1, ops);
        Self {
            u,
            v: [v0, v1, v2],
            q3,
            q2,
        }
    }
}

struct ExtractedSieveRel {
    fb_hits: Vec<(u32, i8)>,
    lp_abscissae: Vec<(u32, i8)>,
}

struct SieveWorkspace {
    head: Vec<u32>,
    cnt: Vec<u8>,
    nodes: Vec<SieveHitNode>,
    eval_cols: Vec<u32>,
    u_vals: Vec<u64>,
    v_vals: Vec<u64>,
    u_invs: Vec<u64>,
    cands: Vec<u32>,
}

impl SieveWorkspace {
    fn new(p: u64, fb_len: usize) -> Self {
        Self {
            head: vec![NONE_COL; p as usize],
            cnt: vec![0u8; p as usize],
            nodes: Vec::with_capacity(fb_len * 2),
            eval_cols: Vec::with_capacity(fb_len),
            u_vals: Vec::with_capacity(fb_len),
            v_vals: Vec::with_capacity(fb_len),
            u_invs: Vec::with_capacity(fb_len),
            cands: Vec::new(),
        }
    }

    fn sieve_family(
        &mut self,
        fp: Fp,
        fb: &FactorBase,
        fam: &PencilFamily,
        min_hits: u8,
        ops: &mut OpCount,
    ) -> Vec<u32> {
        self.eval_cols.clear();
        self.u_vals.clear();
        self.v_vals.clear();
        self.cands.clear();

        for (ci, &x_u32) in fb.xs.iter().enumerate() {
            let x = x_u32 as u64;
            let u_hi = fp.add(x, fam.u[2], ops);
            let u_mid = fp.add(fp.mul(u_hi, x, ops), fam.u[1], ops);
            let ux = fp.add(fp.mul(u_mid, x, ops), fam.u[0], ops);
            if ux == 0 {
                continue;
            }
            let v_hi = fp.add(fp.mul(fam.v[2], x, ops), fam.v[1], ops);
            let vx = fp.add(fp.mul(v_hi, x, ops), fam.v[0], ops);
            self.eval_cols.push(ci as u32);
            self.u_vals.push(ux);
            self.v_vals.push(vx);
        }

        let k = self.u_vals.len();
        if k == 0 {
            return Vec::new();
        }
        self.u_invs.resize(k, 0);
        fp.batch_inv(&self.u_vals, &mut self.u_invs, ops);

        for i in 0..k {
            let col = self.eval_cols[i];
            let y = fb.ys[col as usize] as u64;
            let vx = self.v_vals[i];
            let u_inv = self.u_invs[i];

            let t_pos = fp.mul(fp.sub(y, vx, ops), u_inv, ops);
            let t_neg = fp.neg(fp.mul(fp.add(y, vx, ops), u_inv, ops), ops);

            for (t_val, is_neg) in [(t_pos, false), (t_neg, true)] {
                ops.fadd += 3;
                let idx = self.nodes.len() as u32;
                self.nodes.push(SieveHitNode {
                    t: t_val as u32,
                    col,
                    neg: is_neg,
                    next: self.head[t_val as usize],
                });
                self.head[t_val as usize] = idx;
                let c_ref = &mut self.cnt[t_val as usize];
                *c_ref += 1;
                if *c_ref == min_hits {
                    self.cands.push(t_val as u32);
                }
            }
        }
        self.cands.clone()
    }

    fn clear(&mut self) {
        for nd in &self.nodes {
            self.head[nd.t as usize] = NONE_COL;
            self.cnt[nd.t as usize] = 0;
        }
        self.nodes.clear();
    }

    #[allow(clippy::too_many_arguments)]
    fn extract_cofactor(
        &self,
        fp: Fp,
        inv2: u64,
        fb: &FactorBase,
        qt: &QuadTable,
        fam: &PencilFamily,
        t: u64,
        ops: &mut OpCount,
    ) -> Option<ExtractedSieveRel> {
        let p = fp.p;
        let nh = self.cnt[t as usize] as usize;
        if !(2..=4).contains(&nh) {
            return None;
        }
        let nl = 4 - nh;
        let mut fb_hits = Vec::with_capacity(nh);
        let mut hit_xs = Vec::with_capacity(nh);
        let mut cur = self.head[t as usize];
        while cur != NONE_COL {
            let nd = self.nodes[cur as usize];
            let x = fb.xs[nd.col as usize] as u64;
            if hit_xs.contains(&x) {
                return None;
            }
            hit_xs.push(x);
            fb_hits.push((nd.col, if nd.neg { -1i8 } else { 1i8 }));
            cur = nd.next;
        }

        if nl == 0 {
            return Some(ExtractedSieveRel {
                fb_hits,
                lp_abscissae: Vec::new(),
            });
        }

        let t_sq = fp.sqr(t, ops);
        let e1 = fp.sub(t_sq, fam.q3, ops);
        let mut sum_h = 0u64;
        for &hx in &hit_xs {
            sum_h = fp.add(sum_h, hx, ops);
        }
        let s_rem = fp.sub(e1, sum_h, ops);

        let lp_roots: Vec<u64> = if nl == 1 {
            vec![s_rem]
        } else {
            let tv2 = fp.mul(t, fam.v[2], ops);
            let two_tv2 = fp.dbl(tv2, ops);
            let t2_u2 = fp.mul(t_sq, fam.u[2], ops);
            let e2 = fp.sub(fp.sub(fam.q2, two_tv2, ops), t2_u2, ops);
            let prod_h = fp.mul(hit_xs[0], hit_xs[1], ops);
            let p_rem = fp.sub(fp.sub(e2, prod_h, ops), fp.mul(sum_h, s_rem, ops), ops);
            let neg_s = fp.neg(s_rem, ops);
            let (r1, r2) = solve_quadratic(fp, neg_s, p_rem, inv2, qt, ops)?;
            vec![r1, r2]
        };

        let half = (p - 1) / 2;
        let mut lp_abscissae = Vec::with_capacity(lp_roots.len());
        for rx in lp_roots {
            if fb.col_of_x[rx as usize] != NONE_COL || hit_xs.contains(&rx) {
                return None;
            }
            let u_hi = fp.add(rx, fam.u[2], ops);
            let u_mid = fp.add(fp.mul(u_hi, rx, ops), fam.u[1], ops);
            let ux = fp.add(fp.mul(u_mid, rx, ops), fam.u[0], ops);
            if ux == 0 {
                return None;
            }
            let v_hi = fp.add(fp.mul(fam.v[2], rx, ops), fam.v[1], ops);
            let vx = fp.add(fp.mul(v_hi, rx, ops), fam.v[0], ops);
            let vt_x = fp.add(vx, fp.mul(t, ux, ops), ops);
            if vt_x == 0 {
                continue;
            }
            let eps: i8 = if vt_x <= half { 1 } else { -1 };
            lp_abscissae.push((rx as u32, eps));
        }
        Some(ExtractedSieveRel {
            fb_hits,
            lp_abscissae,
        })
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_pencil_sieve_g3(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    la_variant: LaVariant,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let mut rng = Rng64::new(seed ^ 0x51E7_E333_2026_1204);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let want_fb = fb_size_g3(p, c_base).max(12);
    let fb = FactorBase::build(curve, want_fb, &qt, &mut rec.setup_ops);
    rec.fb_size = fb.xs.len();
    if fb.xs.len() < 4 {
        rec.rejected_reason = Some("factor_base_too_small");
        return;
    }

    let mut ws = SieveWorkspace::new(p, fb.xs.len());
    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpGraphTracker::new();

    let margin = 22 + fb.xs.len() / 4;
    let mut target_cycles = fb.xs.len() + margin;
    let max_families = (p * 12).max(1500);
    let mut families_used = 0u64;

    let mut ind_rows_added = 0usize;
    let mut gen_walk_a = 0u128;
    let mut gen_walk_div = MumfordDiv3::IDENTITY;
    let mut tgt_walk_b = 0u128;
    let mut tgt_walk_div = *d2;

    while families_used < max_families {
        // Phase 1: Zero-group-op homogeneous pencil sieving until cycle target is reached:
        while families_used < max_families {
            let avail = match la_variant {
                LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                LaVariant::ShortestCycleBfs | LaVariant::Implicit2Core => {
                    tracker.total_cycles_all_comps()
                }
            };
            if avail >= target_cycles {
                break;
            }

            let m = fb.xs.len() as u64;
            let c0 = rng.gen_range_u64(m) as usize;
            let mut c1 = rng.gen_range_u64(m) as usize;
            while c1 == c0 {
                c1 = rng.gen_range_u64(m) as usize;
            }
            let mut c2 = rng.gen_range_u64(m) as usize;
            while c2 == c0 || c2 == c1 {
                c2 = rng.gen_range_u64(m) as usize;
            }
            let cols = [c0 as u32, c1 as u32, c2 as u32];
            let mut signs = [1i8; 3];
            let mut ys = [0u64; 3];
            for k in 0..3 {
                let y_pos = fb.ys[cols[k] as usize] as u64;
                if (rng.next_u64() & 1) == 1 {
                    signs[k] = -1;
                    ys[k] = p - y_pos;
                } else {
                    signs[k] = 1;
                    ys[k] = y_pos;
                }
            }
            let xs = [fb.xs[c0] as u64, fb.xs[c1] as u64, fb.xs[c2] as u64];

            let fam = PencilFamily::from_three_fb_points(curve, xs, ys, &mut rec.split_ops);
            families_used += 1;
            rec.candidate_trials += p;

            let cand_ts = ws.sieve_family(fp, &fb, &fam, 2, &mut rec.split_ops);
            for t_u32 in cand_ts {
                if let Some(ext) =
                    ws.extract_cofactor(fp, inv2, &fb, &qt, &fam, t_u32 as u64, &mut rec.split_ops)
                {
                    rec.raw_splits += 1;
                    let mut fb_terms = Vec::with_capacity(3 + ext.fb_hits.len());
                    for k in 0..3 {
                        fb_terms.push((cols[k], signs[k]));
                    }
                    fb_terms.extend_from_slice(&ext.fb_hits);

                    let mut lp_arr = [(0u32, 0i8); 2];
                    for (k, &(lx, leps)) in ext.lp_abscissae.iter().enumerate() {
                        let vid = tracker.get_or_insert(LpKey::Deg1(lx));
                        lp_arr[k] = (vid, leps);
                    }
                    let mut rel = RawRel {
                        fb: fb_terms,
                        lp: lp_arr,
                        nlp: ext.lp_abscissae.len() as u8,
                        tcoef: 0,
                        rhs: 0,
                    };
                    rel.canonicalize(r);
                    if rel.fb.is_empty() && rel.nlp == 0 {
                        continue;
                    }
                    rec.rels_by_lp[rel.nlp as usize] += 1;
                    tracker.record_rel(&rel);
                    rels.push(rel);
                }
            }
            ws.clear();
        }

        // Phase 2: Two-row individual-log target descent (`[a] d1` calibration + `d2 + [b] d1` descent):
        while ind_rows_added < 4 {
            let is_target_row = ind_rows_added % 2 == 1;
            let mut found_this_row = false;
            for _step in 0..256 {
                let (cur_div, alpha_c, beta_c) = if !is_target_row {
                    if gen_walk_a == 0 {
                        gen_walk_a = rng.gen_nonzero_u128(r);
                        gen_walk_div = curve.scalar_mul(d1, gen_walk_a, &mut rec.ind_ops);
                        rec.group_steps += 1;
                    } else {
                        gen_walk_a = add_mod_u128(gen_walk_a, 1, r);
                        if gen_walk_a == 0 {
                            gen_walk_a = 1;
                            gen_walk_div = *d1;
                        } else {
                            gen_walk_div = curve.cantor_add(&gen_walk_div, d1, &mut rec.ind_ops);
                            rec.group_steps += 1;
                        }
                    }
                    (gen_walk_div, gen_walk_a, 0u128)
                } else {
                    tgt_walk_b = add_mod_u128(tgt_walk_b, 1, r);
                    tgt_walk_div = curve.cantor_add(&tgt_walk_div, d1, &mut rec.ind_ops);
                    rec.group_steps += 1;
                    (tgt_walk_div, tgt_walk_b, 1u128)
                };

                let Some(fam) = PencilFamily::from_mumford(curve, &cur_div, &mut rec.ind_ops)
                else {
                    continue;
                };
                let cand_ts = ws.sieve_family(fp, &fb, &fam, 3, &mut rec.ind_ops);
                for t_u32 in cand_ts {
                    if let Some(ext) = ws.extract_cofactor(
                        fp,
                        inv2,
                        &fb,
                        &qt,
                        &fam,
                        t_u32 as u64,
                        &mut rec.ind_ops,
                    ) {
                        let mut lp_arr = [(0u32, 0i8); 2];
                        let mut ok_lp = true;
                        for (k, &(lx, leps)) in ext.lp_abscissae.iter().enumerate() {
                            if let Some(vid) = tracker.existing_id(&LpKey::Deg1(lx)) {
                                if la_variant != LaVariant::SpanningTreeGttd
                                    || tracker.find(vid) == tracker.find(0)
                                {
                                    lp_arr[k] = (vid, leps);
                                } else {
                                    ok_lp = false;
                                    break;
                                }
                            } else {
                                ok_lp = false;
                                break;
                            }
                        }
                        if !ok_lp {
                            continue;
                        }
                        let mut rel = RawRel {
                            fb: ext.fb_hits,
                            lp: lp_arr,
                            nlp: ext.lp_abscissae.len() as u8,
                            tcoef: beta_c % r,
                            rhs: neg_mod_u128(alpha_c % r, r),
                        };
                        rel.canonicalize(r);
                        rec.rels_by_lp[rel.nlp as usize] += 1;
                        tracker.record_rel(&rel);
                        rels.push(rel);
                        ind_rows_added += 1;
                        found_this_row = true;
                        break;
                    }
                }
                ws.clear();
                if found_this_row {
                    break;
                }
            }
            if !found_this_row {
                break;
            }
        }

        // Phase 3: Sparse Linear Algebra mod r + exact Jacobian verification `[d_hat] d1 == d2`
        rec.la_attempts += 1;
        let (cand_opt, stats) = solve_relation_system(
            la_variant,
            &rels,
            fb.xs.len(),
            tracker.n_verts(),
            r,
            &mut rng,
            &mut rec.la_ops,
        );
        rec.la_stats = stats;
        if let Some(d_hat) = cand_opt {
            let check = curve.scalar_mul(d1, d_hat, &mut rec.verify_ops);
            if check == *d2 {
                rec.recovered_d = Some(d_hat);
                rec.verified = true;
                rec.relations_collected = rels.len();
                return;
            }
        }

        target_cycles += (fb.xs.len() / 3).max(16);
        ind_rows_added = ind_rows_added.saturating_sub(2);
    }

    rec.relations_collected = rels.len();
    rec.rejected_reason = Some("sieve_family_budget_exhausted");
}

// ── Baseline-Rho: Distinguished-Point Negation-Class Walk on Jac(C_3)(F_p) ──

fn solve_pollard_rho(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let mut rng = Rng64::new(seed ^ 0x9090_1234_5678_ABCD);

    // Precompute 64 pseudo-random walk steps S_j = [alpha_j] d1 + [beta_j] d2:
    const NPART: usize = 64;
    let mut steps: Vec<(MumfordDiv3, u128, u128)> = Vec::with_capacity(NPART);
    for _ in 0..NPART {
        let a = rng.gen_nonzero_u128(r);
        let b = rng.gen_nonzero_u128(r);
        let ad1 = curve.scalar_mul(d1, a, &mut rec.setup_ops);
        let bd2 = curve.scalar_mul(d2, b, &mut rec.setup_ops);
        let sdiv = curve.cantor_add(&ad1, &bd2, &mut rec.setup_ops);
        steps.push((sdiv, a, b));
    }

    // Choose distinguished-point mask (~1 in 4..32 steps is distinguished, well below 2*NPART):
    let r_bits = 128 - r.leading_zeros();
    let dp_bits = (r_bits / 6).clamp(2, 5);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail_len = 8 * (dp_mask + 1);
    let max_total_steps = (((r as f64).sqrt() * 40.0) as u64).max(8192);

    // DP table: maps canonical divisor -> (alpha, beta) where canon_div == +-(alpha*d1 + beta*d2)
    let mut dp_table: HashMap<MumfordDiv3, (u128, u128)> = HashMap::new();

    let fresh_state = |rng: &mut Rng64, walk_ops: &mut OpCount, gsteps: &mut u64| {
        let a = rng.gen_nonzero_u128(r);
        let b = rng.gen_nonzero_u128(r);
        let ad1 = curve.scalar_mul(d1, a, walk_ops);
        let bd2 = curve.scalar_mul(d2, b, walk_ops);
        let raw = curve.cantor_add(&ad1, &bd2, walk_ops);
        *gsteps += 3;
        let (canon, flipped) = raw.canon_neg(p);
        if flipped {
            (canon, neg_mod_u128(a, r), neg_mod_u128(b, r))
        } else {
            (canon, a, b)
        }
    };

    let (mut cur, mut a, mut b) = fresh_state(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
    let mut trail_len = 0u64;

    while rec.candidate_trials < max_total_steps {
        if cur.is_identity() {
            // [a] d1 + [b] d2 == 0 => b * d == -a (mod r)
            if b != 0 {
                rec.la_ops.finv += 1;
                rec.la_ops.fmul += 1;
                let d_cand = mul_mod_u128(neg_mod_u128(a, r), inv_mod_u128(b, r), r);
                if curve.scalar_mul(d1, d_cand, &mut rec.verify_ops) == *d2 {
                    rec.recovered_d = Some(d_cand);
                    rec.verified = true;
                    return;
                }
            }
            (cur, a, b) = fresh_state(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
            trail_len = 0;
            continue;
        }

        let h = cur.key();
        if (h & dp_mask) == 0 {
            if let Some(&(a_prev, b_prev)) = dp_table.get(&cur) {
                // Either [a]d1 + [b]d2 == [a_prev]d1 + [b_prev]d2  OR  == -([a_prev]d1 + [b_prev]d2)
                for (da, db) in [
                    (sub_mod_u128(a_prev, a, r), sub_mod_u128(b, b_prev, r)),
                    (
                        neg_mod_u128(add_mod_u128(a, a_prev, r), r),
                        add_mod_u128(b, b_prev, r),
                    ),
                ] {
                    if db != 0 {
                        rec.la_ops.finv += 1;
                        rec.la_ops.fmul += 1;
                        let d_cand = mul_mod_u128(da, inv_mod_u128(db, r), r);
                        if curve.scalar_mul(d1, d_cand, &mut rec.verify_ops) == *d2 {
                            rec.recovered_d = Some(d_cand);
                            rec.verified = true;
                            rec.relations_collected = dp_table.len();
                            return;
                        }
                    }
                }
                // Same-trail or degenerate collision -> restart fresh trail
                (cur, a, b) = fresh_state(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
                trail_len = 0;
                continue;
            } else {
                dp_table.insert(cur, (a, b));
                trail_len = 0;
            }
        }

        if trail_len >= max_trail_len {
            // Escapes any short negation-map 2-cycle
            (cur, a, b) = fresh_state(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
            trail_len = 0;
            continue;
        }

        let idx = (mix64(h) as usize) % NPART;
        let (sdiv, sa, sb) = steps[idx];
        let next_raw = curve.cantor_add(&cur, &sdiv, &mut rec.walk_ops);
        rec.group_steps += 1;
        rec.candidate_trials += 1;
        let next_a = add_mod_u128(a, sa, r);
        let next_b = add_mod_u128(b, sb, r);
        let (canon, flipped) = next_raw.canon_neg(p);
        cur = canon;
        if flipped {
            a = neg_mod_u128(next_a, r);
            b = neg_mod_u128(next_b, r);
        } else {
            a = next_a;
            b = next_b;
        }
        trail_len += 1;
    }

    rec.relations_collected = dp_table.len();
    rec.rejected_reason = Some("rho_step_budget_exhausted");
}
