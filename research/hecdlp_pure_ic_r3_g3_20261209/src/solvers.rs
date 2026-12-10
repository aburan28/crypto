//! Coordinate-only Genus-3 Pure Index Calculus solvers (`solve(curve, d1, d2, r_or_none, seed, method)`):
//! - Frozen Round-1 Pure-IC baselines: `FrozenR1Cantor2Lp`, `FrozenR1ZeroCzBatchWalk`, `FrozenR1OddPencilSieve`.
//! - Lead R2-L1: Balanced Split Even-Model (`Y^2 = F_8(X)`) Linear Sieve + Half-GCD Pade Deg-3 Norm & Descent.
//! - Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness Oracle (`P_B mod T_U`).
//! - Lead R2-L3a: Rank-1 Gray-Code Sliding-Window Partial-Fraction Sieve Amortization.
//! - Lead R2-L4: Bounded-Degree `D_cap` 2-Core Graph Contraction (`D_cap in {2, 3, 4}`) &
//!   Order-Free Multi-Prime CRT Sparse Wiedemann (`r_or_none = None`).

use std::collections::HashMap;

use crate::block_wiedemann::solve_relation_system_block_wiedemann;
use crate::curve::{Genus3Curve, MumfordDiv3, SplitEvenModel};
use crate::field::{add_mod_u128, neg_mod_u128, Fp, OpCount, QuadTable, Rng64};
use crate::linalg::{
    recover_order_from_integer_lattice, solve_relation_system, LaStats, LaVariant, RawRel,
};
use crate::ntt::NttRemainderTreeOracle;
use crate::split_even_gray::{solve_split_even_gray_pade_deg3, solve_split_even_gray_sieve};
use crate::splitting::{
    solve_quadratic, split_divisor_baseline_cz, split_divisor_zero_cz, BatchSmoothClass,
    RemainderTreeOracle, SplitOutcome, ZeroCzCubicCtx,
};

/// Pure Index Calculus solver arms (strictly IC-vs-IC, zero non-IC comparators).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SolverMethod {
    /// Frozen Round-1 baseline: standard Cantor + Pellet + `x^p mod u` + CZ + `2LP-Tree`.
    FrozenR1Cantor2Lp { c_base: f64 },
    /// Frozen Round-1 walk lead: `W=32` batched unrolled walk + Zero-CZ Vieta + `2LP-Tree`.
    FrozenR1ZeroCzBatchWalk { c_base: f64 },
    /// Frozen Round-1 sieve champion: odd-model Nagao quartic pencil sieve + `2LP-Tree`.
    FrozenR1OddPencilSieve { c_base: f64 },
    /// Lead R2-L1a: Split even-model `Y^2 = F_8(X)` precomputed-`Y_inf` linear sieve + Pade deg-3 descent.
    R2L1SplitEvenPadeSieve { c_base: f64, la: LaVariant },
    /// Lead R2-L1b: Direct Half-GCD / Pade degree-3 residual norm splitting on `Y^2 = F_8(X)`.
    R2L1PadeDeg3Norm { c_base: f64, la: LaVariant },
    /// Lead R2-L2: Bernstein remainder-tree batch smoothness (`P_B mod T_U`) over `batch_m` candidates.
    R2L2RemainderTreeBatch {
        c_base: f64,
        batch_m: usize,
        la: LaVariant,
    },
    /// Lead R2-L3a: Rank-1 Gray-code sliding-window partial-fraction sieve (`<= 2 fmul/pt`).
    R2L3GrayCodeSieve { c_base: f64, la: LaVariant },
    /// Lead R2-L4b: Order-free HECDLP (`r_or_none = None`) via Z-relation-lattice CRT Wiedemann.
    R2L4OrderFreeCrt { c_base: f64 },
    /// Lead R3-L1: Multi-Prime NTT + Newton-Reciprocal fast subproduct/remainder-tree oracle.
    R3L1NttRemainderTree {
        c_base: f64,
        batch_m: usize,
        la: LaVariant,
    },
    /// Lead R3-L2a: Fused Split-Even (`Y^2 = F_8(X)`) 2-anchor Padé Gray-Code Sieve.
    R3L2aSplitEvenGraySieve { c_base: f64, la: LaVariant },
    /// Lead R3-L2b: Fused Split-Even (`Y^2 = F_8(X)`) 3-anchor Deg-<=3 Gray-Code Padé Norm.
    R3L2bSplitEvenGrayPadeDeg3 { c_base: f64, la: LaVariant },
    /// Lead R3-L4a: Gray-code sieve + `b = 4` Block Wiedemann (`F_r^{4x4}[x]` Matrix BM).
    R3L4BlockWiedemann { c_base: f64, la: LaVariant },
}

impl SolverMethod {
    pub fn label(&self) -> String {
        match *self {
            Self::FrozenR1Cantor2Lp { c_base } => format!("Frozen-R1-Cantor-2LP(c={c_base:.1})"),
            Self::FrozenR1ZeroCzBatchWalk { c_base } => {
                format!("Frozen-R1-ZeroCZ-BatchWalk(c={c_base:.1})")
            }
            Self::FrozenR1OddPencilSieve { c_base } => {
                format!("Frozen-R1-OddPencilSieve(c={c_base:.1})")
            }
            Self::R2L1SplitEvenPadeSieve { c_base, la } => {
                format!("R2-L1-SplitEvenPadeSieve-{}(c={c_base:.1})", la.name())
            }
            Self::R2L1PadeDeg3Norm { c_base, la } => {
                format!("R2-L1-PadeDeg3Norm-{}(c={c_base:.1})", la.name())
            }
            Self::R2L2RemainderTreeBatch {
                c_base,
                batch_m,
                la,
            } => format!("R2-L2-RemTree-M{batch_m}-{}(c={c_base:.1})", la.name()),
            Self::R2L3GrayCodeSieve { c_base, la } => {
                format!("R2-L3-GrayCodeSieve-{}(c={c_base:.1})", la.name())
            }
            Self::R2L4OrderFreeCrt { c_base } => {
                format!("R2-L4-OrderFree-CRT(c={c_base:.1})")
            }
            Self::R3L1NttRemainderTree {
                c_base,
                batch_m,
                la,
            } => format!("R3-L1-NTT-RemTree-M{batch_m}-{}(c={c_base:.1})", la.name()),
            Self::R3L2aSplitEvenGraySieve { c_base, la } => {
                format!("R3-L2a-SplitEvenGraySieve-{}(c={c_base:.1})", la.name())
            }
            Self::R3L2bSplitEvenGrayPadeDeg3 { c_base, la } => {
                format!("R3-L2b-SplitEvenGrayPadeDeg3-{}(c={c_base:.1})", la.name())
            }
            Self::R3L4BlockWiedemann { c_base, la } => {
                format!("R3-L4-BlockWiedemann-b4-{}(c={c_base:.1})", la.name())
            }
        }
    }
}

/// Complete cold-stage op-counted receipt returned by coordinate-only `solve(...)`.
#[derive(Clone, Debug, Default)]
pub struct SolveReceipt {
    pub method: String,
    pub p: u64,
    pub r_supplied: Option<u128>,
    pub r_recovered_order_free: Option<u128>,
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
    pub fb_over_sqrt_r: f64,
    pub candidate_trials: u64,
    pub raw_splits: u64,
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
        let r_eff = self.r_supplied.or(self.r_recovered_order_free);
        if let Some(rv) = r_eff {
            if rv > 0 {
                self.fb_over_sqrt_r = (self.fb_size as f64) / (rv as f64).sqrt();
            }
        }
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

#[inline]
pub fn fb_size_g3(p: u64, c_base: f64) -> usize {
    let raw = (c_base * (p as f64).powf(2.0 / 3.0)).ceil() as usize;
    raw.clamp(10, p as usize)
}

/// Coordinate-only Genus-3 Pure Index Calculus entrypoint.
/// Takes ONLY `(curve, d1, d2, r_or_none, seed, method)` and checks `[d_hat] d1 == d2` on `Jac(C_3)`.
pub fn solve(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r_or_none: Option<u128>,
    seed: u64,
    method: SolverMethod,
) -> SolveReceipt {
    let mut rec = SolveReceipt {
        method: method.label(),
        p: curve.p,
        r_supplied: r_or_none,
        seed,
        ..Default::default()
    };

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
    if let Some(r) = r_or_none {
        if r < 5 {
            rec.rejected_reason = Some("invalid_prime_order");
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
        SolverMethod::R2L4OrderFreeCrt { c_base } => {
            solve_order_free_crt(curve, d1, d2, seed, c_base, &mut rec);
        }
        _ => {
            let Some(r) = r_or_none else {
                rec.rejected_reason = Some("order_required_for_non_order_free_arm");
                rec.finalize_totals();
                return rec;
            };
            match method {
                SolverMethod::FrozenR1Cantor2Lp { c_base } => {
                    solve_walk_ic(
                        curve,
                        d1,
                        d2,
                        r,
                        seed,
                        c_base,
                        WalkEngine::BaselineCantorCz,
                        1,
                        LaVariant::SpanningTreeGttd,
                        &mut rec,
                    );
                }
                SolverMethod::FrozenR1ZeroCzBatchWalk { c_base } => {
                    solve_walk_ic(
                        curve,
                        d1,
                        d2,
                        r,
                        seed,
                        c_base,
                        WalkEngine::ZeroCz,
                        32,
                        LaVariant::SpanningTreeGttd,
                        &mut rec,
                    );
                }
                SolverMethod::FrozenR1OddPencilSieve { c_base } => {
                    solve_odd_pencil_sieve(
                        curve,
                        d1,
                        d2,
                        r,
                        seed,
                        c_base,
                        LaVariant::SpanningTreeGttd,
                        false,
                        false,
                        &mut rec,
                    );
                }
                SolverMethod::R2L1SplitEvenPadeSieve { c_base, la } => {
                    solve_split_even_pade_sieve(curve, d1, d2, r, seed, c_base, la, &mut rec);
                }
                SolverMethod::R2L1PadeDeg3Norm { c_base, la } => {
                    solve_pade_deg3_norm(curve, d1, d2, r, seed, c_base, la, &mut rec);
                }
                SolverMethod::R2L2RemainderTreeBatch {
                    c_base,
                    batch_m,
                    la,
                } => {
                    solve_walk_ic(
                        curve,
                        d1,
                        d2,
                        r,
                        seed,
                        c_base,
                        WalkEngine::RemainderTree,
                        batch_m.max(4),
                        la,
                        &mut rec,
                    );
                }
                SolverMethod::R2L3GrayCodeSieve { c_base, la } => {
                    solve_odd_pencil_sieve(
                        curve, d1, d2, r, seed, c_base, la, true, false, &mut rec,
                    );
                }
                SolverMethod::R2L4OrderFreeCrt { .. } => unreachable!(),
                SolverMethod::R3L1NttRemainderTree {
                    c_base,
                    batch_m,
                    la,
                } => {
                    solve_walk_ic(
                        curve,
                        d1,
                        d2,
                        r,
                        seed,
                        c_base,
                        WalkEngine::NttRemainderTree,
                        batch_m.max(4),
                        la,
                        &mut rec,
                    );
                }
                SolverMethod::R3L2aSplitEvenGraySieve { c_base, la } => {
                    let mut sub = solve_split_even_gray_sieve(curve, d1, d2, r, seed, c_base, la);
                    sub.verify_ops += rec.verify_ops;
                    sub.finalize_totals();
                    return sub;
                }
                SolverMethod::R3L2bSplitEvenGrayPadeDeg3 { c_base, la } => {
                    let mut sub =
                        solve_split_even_gray_pade_deg3(curve, d1, d2, r, seed, c_base, la);
                    sub.verify_ops += rec.verify_ops;
                    sub.finalize_totals();
                    return sub;
                }
                SolverMethod::R3L4BlockWiedemann { c_base, la } => {
                    solve_odd_pencil_sieve(
                        curve, d1, d2, r, seed, c_base, la, true, true, &mut rec,
                    );
                }
            }
        }
    }

    rec.finalize_totals();
    rec
}

// ── Shared Factor Base & LP Graph Tracker ───────────────────────────────────

const NONE_COL: u32 = u32::MAX;

struct FactorBase {
    xs: Vec<u32>,
    ys: Vec<u32>,
    col_of_x: Vec<u32>,
}

impl FactorBase {
    fn build(
        curve: &Genus3Curve,
        target_cols: usize,
        exclude_x: Option<u64>,
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> Self {
        let p = curve.p;
        let mut col_of_x = vec![NONE_COL; p as usize];
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for x in 0..p {
            if Some(x) == exclude_x {
                continue;
            }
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

struct LpTracker {
    map: HashMap<u32, u32>,
    parent: Vec<u32>,
    edges: Vec<u32>,
    verts: Vec<u32>,
    zero_lp: usize,
}

impl LpTracker {
    fn new() -> Self {
        Self {
            map: HashMap::new(),
            parent: vec![0],
            edges: vec![0],
            verts: vec![1],
            zero_lp: 0,
        }
    }

    fn n_verts(&self) -> usize {
        self.parent.len()
    }

    fn get_or_insert(&mut self, x: u32) -> u32 {
        if let Some(&id) = self.map.get(&x) {
            return id;
        }
        let id = self.parent.len() as u32;
        self.map.insert(x, id);
        self.parent.push(id);
        self.edges.push(0);
        self.verts.push(1);
        id
    }

    fn existing(&self, x: u32) -> Option<u32> {
        self.map.get(&x).copied()
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let gp = self.parent[self.parent[x as usize] as usize];
            self.parent[x as usize] = gp;
            x = gp;
        }
        x
    }

    fn record(&mut self, rel: &RawRel) {
        if rel.nlp == 0 {
            self.zero_lp += 1;
            return;
        }
        let (a, _, b, _) = rel.lp_endpoints();
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            self.edges[ra as usize] += 1;
        } else {
            self.parent[rb as usize] = ra;
            self.edges[ra as usize] += self.edges[rb as usize] + 1;
            self.verts[ra as usize] += self.verts[rb as usize];
        }
    }

    fn cycles_comp0(&mut self) -> usize {
        let r0 = self.find(0) as usize;
        let c = (self.edges[r0] as isize) - (self.verts[r0] as isize) + 1;
        self.zero_lp + (c.max(0) as usize)
    }

    fn total_cycles(&mut self) -> usize {
        let mut total = self.zero_lp;
        for v in 0..(self.parent.len() as u32) {
            if self.parent[v as usize] == v {
                let c = (self.edges[v as usize] as isize) - (self.verts[v as usize] as isize) + 1;
                if c > 0 {
                    total += if v == 0 {
                        c as usize
                    } else {
                        (c as usize).saturating_sub(1)
                    };
                }
            }
        }
        total
    }
}

#[inline]
fn eval_v_deg3(fp: Fp, v: &[u64; 3], deg: u8, x: u64, ops: &mut OpCount) -> u64 {
    match deg {
        0 => 0,
        1 => v[0],
        2 => fp.add(fp.mul(v[1], x, ops), v[0], ops),
        _ => fp.add(
            fp.mul(fp.add(fp.mul(v[2], x, ops), v[1], ops), x, ops),
            v[0],
            ops,
        ),
    }
}

// ── Walk-Based Pure-IC Engine (Frozen R1 Baselines + Lead R2-L2 Remainder Tree) ─

#[derive(Clone, Copy, PartialEq, Eq)]
enum WalkEngine {
    BaselineCantorCz,
    ZeroCz,
    RemainderTree,
    NttRemainderTree,
}

#[derive(Clone, Copy)]
struct WalkLane {
    div: MumfordDiv3,
    alpha: u128,
    beta: u128,
    steps: u64,
}

#[allow(clippy::too_many_arguments)]
fn solve_walk_ic(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    engine: WalkEngine,
    n_lanes: usize,
    la_variant: LaVariant,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let fp = Fp::new(p);
    let half = (p - 1) / 2;
    let mut rng = Rng64::new(seed ^ 0xA1B2_C3D4_E5F6_0718);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let fb = FactorBase::build(curve, fb_size_g3(p, c_base), None, &qt, &mut rec.setup_ops);
    rec.fb_size = fb.xs.len();

    let zctx = (engine != WalkEngine::BaselineCantorCz)
        .then(|| ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops));
    // Lead R2-L2 / R3-L1 cold setup: build P_B(x) = prod (x - x_i) once and charge fully to `setup_ops`!
    let rem_tree = (engine == WalkEngine::RemainderTree)
        .then(|| RemainderTreeOracle::build_counted(p, &fb.xs, &mut rec.setup_ops));
    let ntt_rem_tree = (engine == WalkEngine::NttRemainderTree)
        .then(|| NttRemainderTreeOracle::build_counted(p, &fb.xs, &mut rec.setup_ops));

    const NJUMPS: usize = 24;
    let short_bound = r.min(1 << 14);
    let mut jumps = Vec::with_capacity(NJUMPS);
    for _ in 0..NJUMPS {
        let a = 1 + rng.gen_range_u128(short_bound - 1);
        let b = 1 + rng.gen_range_u128(short_bound - 1);
        let ad1 = curve.scalar_mul(d1, a, &mut rec.setup_ops);
        let bd2 = curve.scalar_mul(d2, b, &mut rec.setup_ops);
        let jdiv = curve.cantor_add(&ad1, &bd2, &mut rec.setup_ops);
        jumps.push((jdiv, a, b));
    }

    let restart_cap = (((r as f64).sqrt() / 2.0) as u64).clamp(32, 4096);
    let init_lane = |rng: &mut Rng64, walk_ops: &mut OpCount, gsteps: &mut u64| -> WalkLane {
        let a = rng.gen_nonzero_u128(r);
        let b = rng.gen_nonzero_u128(r);
        let ad1 = curve.scalar_mul(d1, a, walk_ops);
        let bd2 = curve.scalar_mul(d2, b, walk_ops);
        let div = curve.cantor_add(&ad1, &bd2, walk_ops);
        *gsteps += 3;
        WalkLane {
            div,
            alpha: a,
            beta: b,
            steps: 0,
        }
    };
    let mut lanes: Vec<WalkLane> = (0..n_lanes)
        .map(|_| init_lane(&mut rng, &mut rec.walk_ops, &mut rec.group_steps))
        .collect();

    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();
    let mut target_cycles = fb.xs.len() + 18 + fb.xs.len() / 6;
    let max_trials = p.saturating_mul(900).max(250_000);

    let mut lhs_buf = vec![MumfordDiv3::IDENTITY; n_lanes];
    let mut rhs_buf = vec![MumfordDiv3::IDENTITY; n_lanes];
    let mut out_buf = vec![MumfordDiv3::IDENTITY; n_lanes];

    while rec.candidate_trials < max_trials {
        if n_lanes == 1 {
            if lanes[0].steps >= restart_cap || lanes[0].div.is_identity() {
                lanes[0] = init_lane(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
            } else {
                let (jdiv, ja, jb) = jumps[(lanes[0].div.key() as usize) % NJUMPS];
                lanes[0].div = curve.cantor_add(&lanes[0].div, &jdiv, &mut rec.walk_ops);
                lanes[0].alpha = add_mod_u128(lanes[0].alpha, ja, r);
                lanes[0].beta = add_mod_u128(lanes[0].beta, jb, r);
                lanes[0].steps += 1;
                rec.group_steps += 1;
            }
        } else {
            for i in 0..n_lanes {
                if lanes[i].steps >= restart_cap || lanes[i].div.is_identity() {
                    lanes[i] = init_lane(&mut rng, &mut rec.walk_ops, &mut rec.group_steps);
                }
                let idx =
                    ((lanes[i].div.key() ^ (i as u64 * 0x517C_C1B7_2722_0A95)) as usize) % NJUMPS;
                let (jdiv, ja, jb) = jumps[idx];
                lhs_buf[i] = lanes[i].div;
                rhs_buf[i] = jdiv;
                lanes[i].alpha = add_mod_u128(lanes[i].alpha, ja, r);
                lanes[i].beta = add_mod_u128(lanes[i].beta, jb, r);
                lanes[i].steps += 1;
            }
            curve.fast_add_batch(&lhs_buf, &rhs_buf, &mut out_buf, &mut rec.walk_ops);
            rec.group_steps += n_lanes as u64;
            for i in 0..n_lanes {
                lanes[i].div = out_buf[i];
            }
        }

        if engine == WalkEngine::RemainderTree || engine == WalkEngine::NttRemainderTree {
            let cands: Vec<(u8, [u64; 3])> = lanes.iter().map(|l| (l.div.deg, l.div.u)).collect();
            rec.candidate_trials += cands.len() as u64;
            let classes = if engine == WalkEngine::NttRemainderTree {
                ntt_rem_tree.as_ref().unwrap().classify_batch(
                    &cands,
                    &qt,
                    zctx.as_ref().unwrap(),
                    false,
                    &mut rec.split_ops,
                )
            } else {
                rem_tree.as_ref().unwrap().classify_batch(
                    &cands,
                    &qt,
                    zctx.as_ref().unwrap(),
                    false,
                    &mut rec.split_ops,
                )
            };
            for (lane, cls) in lanes.iter().zip(classes) {
                let mut fb_xs_hit: Vec<u64> = Vec::new();
                let mut lp_xs_hit: Vec<u64> = Vec::new();
                match cls {
                    BatchSmoothClass::Reject | BatchSmoothClass::QuadOneLp { .. } => continue,
                    BatchSmoothClass::Smooth0Lp { fb_roots } => fb_xs_hit = fb_roots,
                    BatchSmoothClass::Deg1OneLp { fb_roots, lp1 } => {
                        fb_xs_hit = fb_roots;
                        lp_xs_hit.push(lp1);
                    }
                    BatchSmoothClass::Deg1TwoLp { fb_root, lp1, lp2 } => {
                        fb_xs_hit.push(fb_root);
                        lp_xs_hit.push(lp1);
                        lp_xs_hit.push(lp2);
                    }
                }
                rec.raw_splits += 1;
                let cur = &lane.div;
                let mut fb_terms = Vec::with_capacity(fb_xs_hit.len());
                for x in fb_xs_hit {
                    let y = eval_v_deg3(fp, &cur.v, cur.deg, x, &mut rec.split_ops);
                    if y == 0 {
                        continue;
                    }
                    let eps: i8 = if y <= half { 1 } else { -1 };
                    let col = fb.col_of_x[x as usize];
                    if col != NONE_COL {
                        fb_terms.push((col, eps));
                    }
                }
                let mut lp_arr = [(0u32, 0i8); 2];
                let mut nlp = 0usize;
                for x in lp_xs_hit {
                    let y = eval_v_deg3(fp, &cur.v, cur.deg, x, &mut rec.split_ops);
                    if y == 0 {
                        continue;
                    }
                    let eps: i8 = if y <= half { 1 } else { -1 };
                    let vid = tracker.get_or_insert(x as u32);
                    lp_arr[nlp] = (vid, eps);
                    nlp += 1;
                }
                if fb_terms.is_empty() && nlp == 0 {
                    continue;
                }
                let mut rel = RawRel {
                    fb: fb_terms,
                    lp: lp_arr,
                    nlp: nlp as u8,
                    tcoef: neg_mod_u128(lane.beta, r),
                    rhs: lane.alpha % r,
                };
                rel.canonicalize(Some(r));
                rec.rels_by_lp[rel.nlp as usize] += 1;
                tracker.record(&rel);
                rels.push(rel);
            }
        } else {
            for lane in &lanes {
                let cur = &lane.div;
                if cur.is_identity() {
                    continue;
                }
                rec.candidate_trials += 1;
                let out = match engine {
                    WalkEngine::BaselineCantorCz => split_divisor_baseline_cz(
                        p,
                        cur.deg,
                        &cur.u,
                        &qt,
                        &mut rng,
                        &mut rec.split_ops,
                    ),
                    WalkEngine::ZeroCz => split_divisor_zero_cz(
                        p,
                        cur.deg,
                        &cur.u,
                        &qt,
                        zctx.as_ref().unwrap(),
                        &mut rec.split_ops,
                    ),
                    WalkEngine::RemainderTree | WalkEngine::NttRemainderTree => unreachable!(),
                };
                if let SplitOutcome::LinearRoots { count, roots } = out {
                    rec.raw_splits += 1;
                    let mut fb_terms = Vec::with_capacity(count);
                    let mut lps: Vec<(u32, i8)> = Vec::new();
                    for &x in &roots[..count] {
                        let y = eval_v_deg3(fp, &cur.v, cur.deg, x, &mut rec.split_ops);
                        if y == 0 {
                            continue;
                        }
                        let eps: i8 = if y <= half { 1 } else { -1 };
                        let col = fb.col_of_x[x as usize];
                        if col != NONE_COL {
                            fb_terms.push((col, eps));
                        } else {
                            let vid = tracker.get_or_insert(x as u32);
                            lps.push((vid, eps));
                        }
                    }
                    if lps.len() > 2 || (fb_terms.is_empty() && lps.is_empty()) {
                        continue;
                    }
                    let mut lp_arr = [(0u32, 0i8); 2];
                    for (k, &it) in lps.iter().enumerate() {
                        lp_arr[k] = it;
                    }
                    let mut rel = RawRel {
                        fb: fb_terms,
                        lp: lp_arr,
                        nlp: lps.len() as u8,
                        tcoef: neg_mod_u128(lane.beta, r),
                        rhs: lane.alpha % r,
                    };
                    rel.canonicalize(Some(r));
                    rec.rels_by_lp[rel.nlp as usize] += 1;
                    tracker.record(&rel);
                    rels.push(rel);
                }
            }
        }

        let avail = match la_variant {
            LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
            LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => tracker.total_cycles(),
        };
        if avail >= target_cycles {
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
                if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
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

// ── Shared Sieve Workspace for Odd-Model, Gray-Code (R2-L3a), & Split-Even (R2-L1) ─

#[derive(Clone, Copy)]
struct SieveNode {
    t: u32,
    col: u32,
    neg: bool,
    next: u32,
}

struct SieveTable {
    head: Vec<u32>,
    cnt: Vec<u8>,
    nodes: Vec<SieveNode>,
    cands: Vec<u32>,
}

impl SieveTable {
    fn new(p: u64, cap: usize) -> Self {
        Self {
            head: vec![NONE_COL; p as usize],
            cnt: vec![0u8; p as usize],
            nodes: Vec::with_capacity(cap),
            cands: Vec::new(),
        }
    }

    #[inline]
    fn push_hit(&mut self, t: u64, col: u32, neg: bool, min_hits: u8, ops: &mut OpCount) {
        ops.fadd += 3;
        let idx = self.nodes.len() as u32;
        self.nodes.push(SieveNode {
            t: t as u32,
            col,
            neg,
            next: self.head[t as usize],
        });
        self.head[t as usize] = idx;
        let c_ref = &mut self.cnt[t as usize];
        *c_ref += 1;
        if *c_ref == min_hits {
            self.cands.push(t as u32);
        }
    }

    fn clear(&mut self) {
        for nd in &self.nodes {
            self.head[nd.t as usize] = NONE_COL;
            self.cnt[nd.t as usize] = 0;
        }
        self.nodes.clear();
        self.cands.clear();
    }
}

// ── Frozen R1 Odd-Model Pencil Sieve & Lead R2-L3a Rank-1 Gray-Code Sliding-Window Sieve ─

struct OddFamily {
    u: [u64; 4],
    v: [u64; 3],
    q3: u64,
    q2: u64,
}

impl OddFamily {
    fn from_mumford(curve: &Genus3Curve, div: &MumfordDiv3, ops: &mut OpCount) -> Option<Self> {
        if div.deg != 3 {
            return None;
        }
        let fp = Fp::new(curve.p);
        let u = [div.u[0], div.u[1], div.u[2], 1];
        let q3 = fp.sub(curve.f[6], u[2], ops);
        let q2 = fp.sub(fp.sub(curve.f[5], fp.mul(u[2], q3, ops), ops), u[1], ops);
        Some(Self {
            u,
            v: div.v,
            q3,
            q2,
        })
    }

    fn from_three_points(
        curve: &Genus3Curve,
        xs: [u64; 3],
        ys: [u64; 3],
        ops: &mut OpCount,
    ) -> Self {
        let fp = Fp::new(curve.p);
        let (x0, x1, x2) = (xs[0], xs[1], xs[2]);
        let s01 = fp.add(x0, x1, ops);
        let p01 = fp.mul(x0, x1, ops);
        let u2 = fp.neg(fp.add(s01, x2, ops), ops);
        let u1 = fp.add(p01, fp.mul(s01, x2, ops), ops);
        let u0 = fp.neg(fp.mul(p01, x2, ops), ops);
        let u = [u0, u1, u2, 1];

        let d01 = fp.sub(x0, x1, ops);
        let d02 = fp.sub(x0, x2, ops);
        let d12 = fp.sub(x1, x2, ops);
        let inv_all = fp.inv(fp.mul(fp.mul(d01, d02, ops), d12, ops), ops);

        let c0 = fp.mul(ys[0], fp.mul(d12, inv_all, ops), ops);
        let c1 = fp.mul(ys[1], fp.neg(fp.mul(d02, inv_all, ops), ops), ops);
        let c2 = fp.mul(ys[2], fp.mul(d01, inv_all, ops), ops);

        let s12 = fp.add(x1, x2, ops);
        let p12 = fp.mul(x1, x2, ops);
        let s02 = fp.add(x0, x2, ops);
        let p02 = fp.mul(x0, x2, ops);

        let v2 = fp.add(fp.add(c0, c1, ops), c2, ops);
        let v1 = fp.neg(
            fp.add(
                fp.add(fp.mul(c0, s12, ops), fp.mul(c1, s02, ops), ops),
                fp.mul(c2, s01, ops),
                ops,
            ),
            ops,
        );
        let v0 = fp.add(
            fp.add(fp.mul(c0, p12, ops), fp.mul(c1, p02, ops), ops),
            fp.mul(c2, p01, ops),
            ops,
        );

        let q3 = fp.sub(curve.f[6], u2, ops);
        let q2 = fp.sub(fp.sub(curve.f[5], fp.mul(u2, q3, ops), ops), u1, ops);
        Self {
            u,
            v: [v0, v1, v2],
            q3,
            q2,
        }
    }
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn extract_odd_cofactor(
    st: &SieveTable,
    fp: Fp,
    inv2: u64,
    fb: &FactorBase,
    qt: &QuadTable,
    fam: &OddFamily,
    t: u64,
    ops: &mut OpCount,
) -> Option<(Vec<(u32, i8)>, Vec<(u32, i8)>)> {
    let p = fp.p;
    let nh = st.cnt[t as usize] as usize;
    if !(2..=4).contains(&nh) {
        return None;
    }
    let nl = 4 - nh;
    let mut fb_hits = Vec::with_capacity(nh);
    let mut hit_xs = Vec::with_capacity(nh);
    let mut cur = st.head[t as usize];
    while cur != NONE_COL {
        let nd = st.nodes[cur as usize];
        let x = fb.xs[nd.col as usize] as u64;
        if hit_xs.contains(&x) {
            return None;
        }
        hit_xs.push(x);
        fb_hits.push((nd.col, if nd.neg { -1i8 } else { 1i8 }));
        cur = nd.next;
    }
    if nl == 0 {
        return Some((fb_hits, Vec::new()));
    }
    let t_sq = fp.sqr(t, ops);
    let e1 = fp.sub(t_sq, fam.q3, ops);
    let mut sum_h = 0u64;
    for &hx in &hit_xs {
        sum_h = fp.add(sum_h, hx, ops);
    }
    let s_rem = fp.sub(e1, sum_h, ops);
    let lp_roots = if nl == 1 {
        vec![s_rem]
    } else {
        let e2 = fp.sub(
            fp.sub(fam.q2, fp.dbl(fp.mul(t, fam.v[2], ops), ops), ops),
            fp.mul(t_sq, fam.u[2], ops),
            ops,
        );
        let prod_h = fp.mul(hit_xs[0], hit_xs[1], ops);
        let p_rem = fp.sub(fp.sub(e2, prod_h, ops), fp.mul(sum_h, s_rem, ops), ops);
        let (r1, r2) = solve_quadratic(fp, fp.neg(s_rem, ops), p_rem, inv2, qt, ops)?;
        vec![r1, r2]
    };

    let half = (p - 1) / 2;
    let mut lps = Vec::with_capacity(lp_roots.len());
    for rx in lp_roots {
        if fb.col_of_x[rx as usize] != NONE_COL || hit_xs.contains(&rx) {
            return None;
        }
        let ux = fp.add(
            fp.mul(
                fp.add(fp.mul(fp.add(rx, fam.u[2], ops), rx, ops), fam.u[1], ops),
                rx,
                ops,
            ),
            fam.u[0],
            ops,
        );
        if ux == 0 {
            return None;
        }
        let vx = fp.add(
            fp.mul(fp.add(fp.mul(fam.v[2], rx, ops), fam.v[1], ops), rx, ops),
            fam.v[0],
            ops,
        );
        let vt_x = fp.add(vx, fp.mul(t, ux, ops), ops);
        if vt_x == 0 {
            // Skip 2-torsion Weierstrass points so every harvested relation holds strictly over Z.
            return None;
        }
        let eps: i8 = if vt_x <= half { 1 } else { -1 };
        lps.push((rx as u32, eps));
    }
    Some((fb_hits, lps))
}

fn sieve_odd_standard(
    st: &mut SieveTable,
    fp: Fp,
    fb: &FactorBase,
    fam: &OddFamily,
    min_hits: u8,
    ops: &mut OpCount,
) {
    let m = fb.xs.len();
    let mut cols = Vec::with_capacity(m);
    let mut u_vals = Vec::with_capacity(m);
    let mut v_vals = Vec::with_capacity(m);
    for (ci, &x_u32) in fb.xs.iter().enumerate() {
        let x = x_u32 as u64;
        let ux = fp.add(
            fp.mul(
                fp.add(fp.mul(fp.add(x, fam.u[2], ops), x, ops), fam.u[1], ops),
                x,
                ops,
            ),
            fam.u[0],
            ops,
        );
        if ux == 0 {
            continue;
        }
        let vx = fp.add(
            fp.mul(fp.add(fp.mul(fam.v[2], x, ops), fam.v[1], ops), x, ops),
            fam.v[0],
            ops,
        );
        cols.push(ci as u32);
        u_vals.push(ux);
        v_vals.push(vx);
    }
    let k = u_vals.len();
    if k == 0 {
        return;
    }
    let mut u_invs = vec![0u64; k];
    fp.batch_inv(&u_vals, &mut u_invs, ops);
    for i in 0..k {
        let col = cols[i];
        let y = fb.ys[col as usize] as u64;
        let vx = v_vals[i];
        let u_inv = u_invs[i];
        let t_pos = fp.mul(fp.sub(y, vx, ops), u_inv, ops);
        let t_neg = fp.neg(fp.mul(fp.add(y, vx, ops), u_inv, ops), ops);
        st.push_hit(t_pos, col, false, min_hits, ops);
        st.push_hit(t_neg, col, true, min_hits, ops);
    }
}

/// Lead R2-L3a: Rank-1 Gray-code sliding-window sieve + Frozen R1 odd-model sieve.
#[allow(clippy::too_many_arguments)]
fn solve_odd_pencil_sieve(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    la_variant: LaVariant,
    use_gray_sliding: bool,
    use_block_wiedemann: bool,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let mut rng = Rng64::new(seed ^ 0x51E7_E333_2026_1208);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let fb = FactorBase::build(
        curve,
        fb_size_g3(p, c_base).max(12),
        None,
        &qt,
        &mut rec.setup_ops,
    );
    rec.fb_size = fb.xs.len();
    if fb.xs.len() < 4 {
        rec.rejected_reason = Some("factor_base_too_small");
        return;
    }

    let mut st = SieveTable::new(p, fb.xs.len() * 2);
    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();

    let mut target_cycles = fb.xs.len() + 22 + fb.xs.len() / 4;
    let max_families = (p * 12).max(1500);
    let mut families_used = 0u64;

    let mut ind_rows_added = 0usize;
    let mut gen_walk_a = 0u128;
    let mut gen_walk_div = MumfordDiv3::IDENTITY;
    let mut tgt_walk_b = 0u128;
    let mut tgt_walk_div = *d2;

    while families_used < max_families {
        // Phase 1: Zero-group-op homogeneous sieving
        if !use_gray_sliding {
            while families_used < max_families {
                let avail = match la_variant {
                    LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                    LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => {
                        tracker.total_cycles()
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
                    let yp = fb.ys[cols[k] as usize] as u64;
                    if (rng.next_u64() & 1) == 1 {
                        signs[k] = -1;
                        ys[k] = p - yp;
                    } else {
                        signs[k] = 1;
                        ys[k] = yp;
                    }
                }
                let xs = [fb.xs[c0] as u64, fb.xs[c1] as u64, fb.xs[c2] as u64];
                let fam = OddFamily::from_three_points(curve, xs, ys, &mut rec.split_ops);
                families_used += 1;
                rec.candidate_trials += p;

                sieve_odd_standard(&mut st, fp, &fb, &fam, 2, &mut rec.split_ops);
                let cand_ts = st.cands.clone();
                for t_u32 in cand_ts {
                    if let Some((fb_hits, lps)) = extract_odd_cofactor(
                        &st,
                        fp,
                        inv2,
                        &fb,
                        &qt,
                        &fam,
                        t_u32 as u64,
                        &mut rec.split_ops,
                    ) {
                        rec.raw_splits += 1;
                        let mut fb_terms = Vec::with_capacity(3 + fb_hits.len());
                        for k in 0..3 {
                            fb_terms.push((cols[k], signs[k]));
                        }
                        fb_terms.extend_from_slice(&fb_hits);
                        let mut lp_arr = [(0u32, 0i8); 2];
                        for (k, &(lx, leps)) in lps.iter().enumerate() {
                            lp_arr[k] = (tracker.get_or_insert(lx), leps);
                        }
                        let mut rel = RawRel {
                            fb: fb_terms,
                            lp: lp_arr,
                            nlp: lps.len() as u8,
                            tcoef: 0,
                            rhs: 0,
                        };
                        rel.canonicalize(Some(r));
                        if !rel.fb.is_empty() || rel.nlp > 0 {
                            rec.rels_by_lp[rel.nlp as usize] += 1;
                            tracker.record(&rel);
                            rels.push(rel);
                        }
                    }
                }
                st.clear();
            }
        } else {
            // Lead R2-L3a: Rank-1 Gray-Code Sign-Flip + Sliding-Window Partial-Fraction Sieve!
            // Fix outer pair (c0, c1), precompute (x_c - x0)^{-1}, (x_c - x1)^{-1}, u2(x_c)^{-1} ONCE
            // across a sliding window of up to 8 choices of c2, and for each (c0, c1, c2) sweep
            // ALL 4 Gray-code sign states `(+,+,+) -> (+,+,-) -> (+,-,-) -> (+,-,+)` using
            // rank-1 additions (`0 fmul, 0 finv` per FB point on each Gray-code sign step!!).
            let m = fb.xs.len();
            while families_used < max_families {
                let avail = match la_variant {
                    LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                    LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => {
                        tracker.total_cycles()
                    }
                };
                if avail >= target_cycles {
                    break;
                }
                let c0 = rng.gen_range_u64(m as u64) as usize;
                let mut c1 = rng.gen_range_u64(m as u64) as usize;
                while c1 == c0 {
                    c1 = rng.gen_range_u64(m as u64) as usize;
                }
                let (x0, y0) = (fb.xs[c0] as u64, fb.ys[c0] as u64);
                let (x1, y1) = (fb.xs[c1] as u64, fb.ys[c1] as u64);
                let s01 = fp.add(x0, x1, &mut rec.split_ops);
                let p01 = fp.mul(x0, x1, &mut rec.split_ops);
                let d01 = fp.sub(x0, x1, &mut rec.split_ops);

                // Batch-invert (x_c - x0) and (x_c - x1) ONCE for the entire outer sliding window!
                let mut diff01 = Vec::with_capacity(2 * m);
                let mut map_idx = vec![usize::MAX; m];
                for ci in 0..m {
                    if ci == c0 || ci == c1 {
                        continue;
                    }
                    let xc = fb.xs[ci] as u64;
                    map_idx[ci] = diff01.len() / 2;
                    diff01.push(fp.sub(xc, x0, &mut rec.split_ops));
                    diff01.push(fp.sub(xc, x1, &mut rec.split_ops));
                }
                let mut inv01 = vec![0u64; diff01.len()];
                fp.batch_inv(&diff01, &mut inv01, &mut rec.split_ops);
                let n_active = diff01.len() / 2;
                let mut inv_u2 = vec![0u64; n_active];
                for k in 0..n_active {
                    inv_u2[k] = fp.mul(inv01[2 * k], inv01[2 * k + 1], &mut rec.split_ops);
                }

                // Slide c2 over a window of up to 8 distinct FB points:
                let start_c2 = rng.gen_range_u64(m as u64) as usize;
                let mut window_used = 0usize;
                for off in 0..m {
                    if window_used >= 8 || families_used >= max_families {
                        break;
                    }
                    let avail_now = match la_variant {
                        LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                        LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => {
                            tracker.total_cycles()
                        }
                    };
                    if avail_now >= target_cycles {
                        break;
                    }
                    let c2 = (start_c2 + off) % m;
                    if c2 == c0 || c2 == c1 {
                        continue;
                    }
                    window_used += 1;
                    let (x2, y2) = (fb.xs[c2] as u64, fb.ys[c2] as u64);

                    // u(x) = (x - x0)(x - x1)(x - x2), invariant across all 4 Gray-code sign states!
                    let u2 = fp.neg(fp.add(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
                    let u1 = fp.add(p01, fp.mul(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
                    let u0 = fp.neg(fp.mul(p01, x2, &mut rec.split_ops), &mut rec.split_ops);
                    let q3 = fp.sub(curve.f[6], u2, &mut rec.split_ops);
                    let q2 = fp.sub(
                        fp.sub(
                            curve.f[5],
                            fp.mul(u2, q3, &mut rec.split_ops),
                            &mut rec.split_ops,
                        ),
                        u1,
                        &mut rec.split_ops,
                    );

                    // 1 inversion for Lagrange weights (w0, w1, w2) + 1 batch_inv for (x_c - x2):
                    let d02 = fp.sub(x0, x2, &mut rec.split_ops);
                    let d12 = fp.sub(x1, x2, &mut rec.split_ops);
                    let denom_w = fp.mul(
                        fp.mul(d01, d02, &mut rec.split_ops),
                        d12,
                        &mut rec.split_ops,
                    );

                    let mut cols_act = Vec::with_capacity(m);
                    let mut diff2 = Vec::with_capacity(m);
                    diff2.push(denom_w);
                    for (ci, &fx_u32) in fb.xs.iter().enumerate().take(m) {
                        if ci == c0 || ci == c1 || ci == c2 {
                            continue;
                        }
                        cols_act.push(ci);
                        diff2.push(fp.sub(fx_u32 as u64, x2, &mut rec.split_ops));
                    }
                    let mut inv2_all = vec![0u64; diff2.len()];
                    fp.batch_inv(&diff2, &mut inv2_all, &mut rec.split_ops);
                    let inv_w = inv2_all[0];

                    // Partial-fraction weights c_k = y_k * w_k:
                    let kw0 = fp.mul(
                        y0,
                        fp.mul(d12, inv_w, &mut rec.split_ops),
                        &mut rec.split_ops,
                    );
                    let kw1 = fp.mul(
                        y1,
                        fp.neg(fp.mul(d02, inv_w, &mut rec.split_ops), &mut rec.split_ops),
                        &mut rec.split_ops,
                    );
                    let kw2 = fp.mul(
                        y2,
                        fp.mul(d01, inv_w, &mut rec.split_ops),
                        &mut rec.split_ops,
                    );

                    let s12 = fp.add(x1, x2, &mut rec.split_ops);
                    let p12 = fp.mul(x1, x2, &mut rec.split_ops);
                    let s02 = fp.add(x0, x2, &mut rec.split_ops);
                    let p02 = fp.mul(x0, x2, &mut rec.split_ops);

                    // Precompute the 3 Lagrange quadratic basis contributions to v(x) = sum s_k V_k(x):
                    let vk = [
                        [
                            fp.mul(kw0, p12, &mut rec.split_ops),
                            fp.neg(fp.mul(kw0, s12, &mut rec.split_ops), &mut rec.split_ops),
                            kw0,
                        ],
                        [
                            fp.mul(kw1, p02, &mut rec.split_ops),
                            fp.neg(fp.mul(kw1, s02, &mut rec.split_ops), &mut rec.split_ops),
                            kw1,
                        ],
                        [
                            fp.mul(kw2, p01, &mut rec.split_ops),
                            fp.neg(fp.mul(kw2, s01, &mut rec.split_ops), &mut rec.split_ops),
                            kw2,
                        ],
                    ];

                    // Precompute per-FB-point terms:
                    // `yu[j] = y_c * u(x_c)^{-1}` (FIXED across all 4 sign states!)
                    // `pf0[j], pf1[j], pf2[j] = kw_k * (x_c - x_k)^{-1}`
                    // Initial state `(+, +, +)`: `tp[j] = yu[j] - (pf0 + pf1 + pf2)`, `tm[j] = -yu[j] - (pf0 + pf1 + pf2)`
                    // Gray-code rank-1 flip of bit `k` adds `2 * s_k_old * pf_k[j]` to BOTH `tp[j]` and `tm[j]` -> 0 fmul!!
                    let na = cols_act.len();
                    let mut pf_dbl1 = Vec::with_capacity(na);
                    let mut pf_dbl2 = Vec::with_capacity(na);
                    let mut tp = Vec::with_capacity(na);
                    let mut tm = Vec::with_capacity(na);

                    for (j, &ci) in cols_act.iter().enumerate() {
                        let k01 = map_idx[ci];
                        let inv_x0 = inv01[2 * k01];
                        let inv_x1 = inv01[2 * k01 + 1];
                        let inv_x2 = inv2_all[j + 1];
                        let u_inv = fp.mul(inv_u2[k01], inv_x2, &mut rec.split_ops);
                        let yu = fp.mul(fb.ys[ci] as u64, u_inv, &mut rec.split_ops);
                        let p0 = fp.mul(kw0, inv_x0, &mut rec.split_ops);
                        let p1 = fp.mul(kw1, inv_x1, &mut rec.split_ops);
                        let p2 = fp.mul(kw2, inv_x2, &mut rec.split_ops);
                        let vu = fp.add(fp.add(p0, p1, &mut rec.split_ops), p2, &mut rec.split_ops);
                        tp.push(fp.sub(yu, vu, &mut rec.split_ops));
                        tm.push(fp.neg(fp.add(yu, vu, &mut rec.split_ops), &mut rec.split_ops));
                        pf_dbl1.push(fp.dbl(p1, &mut rec.split_ops));
                        pf_dbl2.push(fp.dbl(p2, &mut rec.split_ops));
                    }

                    // 4 Gray-code states flipping one sign at a time:
                    // state 0: (+, +, +)
                    // state 1: (+, +, -)  [flip k=2 from + to -: tp,tm += +2*p2]
                    // state 2: (+, -, -)  [flip k=1 from + to -: tp,tm += +2*p1]
                    // state 3: (+, -, +)  [flip k=2 from - to +: tp,tm -= +2*p2]
                    let gray_signs: [[i8; 3]; 4] = [[1, 1, 1], [1, 1, -1], [1, -1, -1], [1, -1, 1]];
                    let cols_f = [c0 as u32, c1 as u32, c2 as u32];

                    for (g_step, signs) in gray_signs.iter().enumerate() {
                        if g_step == 1 {
                            for j in 0..na {
                                tp[j] = fp.add(tp[j], pf_dbl2[j], &mut rec.split_ops);
                                tm[j] = fp.add(tm[j], pf_dbl2[j], &mut rec.split_ops);
                            }
                        } else if g_step == 2 {
                            for j in 0..na {
                                tp[j] = fp.add(tp[j], pf_dbl1[j], &mut rec.split_ops);
                                tm[j] = fp.add(tm[j], pf_dbl1[j], &mut rec.split_ops);
                            }
                        } else if g_step == 3 {
                            for j in 0..na {
                                tp[j] = fp.sub(tp[j], pf_dbl2[j], &mut rec.split_ops);
                                tm[j] = fp.sub(tm[j], pf_dbl2[j], &mut rec.split_ops);
                            }
                        }

                        // Build v(x) for this Gray state (3 additions!):
                        let mut v_cur = [0u64; 3];
                        for d in 0..3 {
                            let mut acc = vk[0][d];
                            acc = if signs[1] > 0 {
                                fp.add(acc, vk[1][d], &mut rec.split_ops)
                            } else {
                                fp.sub(acc, vk[1][d], &mut rec.split_ops)
                            };
                            acc = if signs[2] > 0 {
                                fp.add(acc, vk[2][d], &mut rec.split_ops)
                            } else {
                                fp.sub(acc, vk[2][d], &mut rec.split_ops)
                            };
                            v_cur[d] = acc;
                        }
                        let fam = OddFamily {
                            u: [u0, u1, u2, 1],
                            v: v_cur,
                            q3,
                            q2,
                        };
                        families_used += 1;
                        rec.candidate_trials += p;

                        for j in 0..na {
                            let col = cols_act[j] as u32;
                            st.push_hit(tp[j], col, false, 2, &mut rec.split_ops);
                            st.push_hit(tm[j], col, true, 2, &mut rec.split_ops);
                        }
                        let cand_ts = st.cands.clone();
                        for t_u32 in cand_ts {
                            if let Some((fb_hits, lps)) = extract_odd_cofactor(
                                &st,
                                fp,
                                inv2,
                                &fb,
                                &qt,
                                &fam,
                                t_u32 as u64,
                                &mut rec.split_ops,
                            ) {
                                rec.raw_splits += 1;
                                let mut fb_terms = Vec::with_capacity(3 + fb_hits.len());
                                for k in 0..3 {
                                    fb_terms.push((cols_f[k], signs[k]));
                                }
                                fb_terms.extend_from_slice(&fb_hits);
                                let mut lp_arr = [(0u32, 0i8); 2];
                                for (k, &(lx, leps)) in lps.iter().enumerate() {
                                    lp_arr[k] = (tracker.get_or_insert(lx), leps);
                                }
                                let mut rel = RawRel {
                                    fb: fb_terms,
                                    lp: lp_arr,
                                    nlp: lps.len() as u8,
                                    tcoef: 0,
                                    rhs: 0,
                                };
                                rel.canonicalize(Some(r));
                                if !rel.fb.is_empty() || rel.nlp > 0 {
                                    rec.rels_by_lp[rel.nlp as usize] += 1;
                                    tracker.record(&rel);
                                    rels.push(rel);
                                }
                            }
                        }
                        st.clear();
                    }
                }
            }
        }

        // Phase 2: Two-row individual-log descent (`[a] d1` calibration + `d2 + [b] d1` target)
        while ind_rows_added < 4 {
            let is_target_row = ind_rows_added % 2 == 1;
            let mut found = false;
            for _ in 0..256 {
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
                let Some(fam) = OddFamily::from_mumford(curve, &cur_div, &mut rec.ind_ops) else {
                    continue;
                };
                sieve_odd_standard(&mut st, fp, &fb, &fam, 3, &mut rec.ind_ops);
                let cand_ts = st.cands.clone();
                for t_u32 in cand_ts {
                    if let Some((fb_hits, lps)) = extract_odd_cofactor(
                        &st,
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
                        for (k, &(lx, leps)) in lps.iter().enumerate() {
                            if let Some(vid) = tracker.existing(lx) {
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
                            fb: fb_hits,
                            lp: lp_arr,
                            nlp: lps.len() as u8,
                            tcoef: beta_c % r,
                            rhs: neg_mod_u128(alpha_c % r, r),
                        };
                        rel.canonicalize(Some(r));
                        rec.rels_by_lp[rel.nlp as usize] += 1;
                        tracker.record(&rel);
                        rels.push(rel);
                        ind_rows_added += 1;
                        found = true;
                        break;
                    }
                }
                st.clear();
                if found {
                    break;
                }
            }
            if !found {
                break;
            }
        }

        // Phase 3: Sparse Linear Algebra mod r + Jacobian witness verification `[d_hat] d1 == d2`
        rec.la_attempts += 1;
        let (cand_opt, stats) = if use_block_wiedemann {
            let (cand, bw_st) = solve_relation_system_block_wiedemann(
                la_variant,
                &rels,
                fb.xs.len(),
                tracker.n_verts(),
                r,
                &mut rng,
                &mut rec.la_ops,
            );
            let st = LaStats {
                active_rows: bw_st.active_rows,
                active_cols: bw_st.active_cols,
                matrix_nnz: bw_st.matrix_nnz,
                mean_row_weight: if bw_st.active_rows > 0 {
                    (bw_st.matrix_nnz as f64) / (bw_st.active_rows as f64)
                } else {
                    0.0
                },
                contracted_lp_cols: bw_st.contracted_lp_cols,
                crt_primes_used: 0,
            };
            (cand, st)
        } else {
            solve_relation_system(
                la_variant,
                &rels,
                fb.xs.len(),
                tracker.n_verts(),
                r,
                &mut rng,
                &mut rec.la_ops,
            )
        };
        rec.la_stats = stats;
        if let Some(d_hat) = cand_opt {
            if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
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

// ── Lead R2-L1a: Balanced Split Even-Model (Y^2 = F_8(X)) Sieve + Pade Deg-3 Descent ─

#[allow(clippy::too_many_arguments)]
fn solve_split_even_pade_sieve(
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
    let half = (p - 1) / 2;
    let mut rng = Rng64::new(seed ^ 0xE7E8_0001_2026_1208);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let Ok(even) = SplitEvenModel::from_odd_curve(curve, &mut rec.setup_ops) else {
        rec.rejected_reason = Some("split_even_model_failed");
        return;
    };
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops);

    // Build odd-model FB excluding x0 (since (x0, +-y0) are infty_+- tracked by dedicated regulator col):
    let fb = FactorBase::build(
        curve,
        fb_size_g3(p, c_base).max(12),
        Some(even.x0),
        &qt,
        &mut rec.setup_ops,
    );
    let n_fb = fb.xs.len();
    let reg_col = n_fb as u32; // dedicated regulator column for [P_0 - infty_odd] (D_inf = 2*col)
    let total_fb_cols = n_fb + 1;
    rec.fb_size = total_fb_cols;

    // Precompute Split-Even coordinates `(X_c, Y_c, Y_inf(X_c))` ONCE for every FB point!
    let mut big_xs = Vec::with_capacity(n_fb);
    let mut big_ys = Vec::with_capacity(n_fb);
    let mut big_yinf = Vec::with_capacity(n_fb);
    let mut even_x_to_col = vec![NONE_COL; p as usize];

    let dxs: Vec<u64> = fb
        .xs
        .iter()
        .map(|&x| fp.sub(x as u64, even.x0, &mut rec.setup_ops))
        .collect();
    let mut big_x_vec = vec![0u64; n_fb];
    fp.batch_inv(&dxs, &mut big_x_vec, &mut rec.setup_ops);
    for ci in 0..n_fb {
        let bx = big_x_vec[ci];
        let bx2 = fp.sqr(bx, &mut rec.setup_ops);
        let bx4 = fp.sqr(bx2, &mut rec.setup_ops);
        let by = fp.mul(
            fp.mul(fb.ys[ci] as u64, even.y0_inv, &mut rec.setup_ops),
            bx4,
            &mut rec.setup_ops,
        );
        let yi = even.eval_y_inf(bx, &mut rec.setup_ops);
        even_x_to_col[bx as usize] = ci as u32;
        big_xs.push(bx);
        big_ys.push(by);
        big_yinf.push(yi);
    }

    let mut st = SieveTable::new(p, n_fb * 2);
    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();
    let mut target_cycles = total_fb_cols + 24 + total_fb_cols / 4;

    let half_df3 = fp.mul(even.delta_f[3], inv2, &mut rec.setup_ops);
    let mut fam_cursor = 0usize;
    let max_linear_fams = 2 * n_fb;
    let mut pade_fallback_trials = 0usize;
    let max_pade_fallback = (p as usize) * 8 + 400;

    let mut ind_rows_added = 0usize;
    let mut gen_a = 0u128;
    let mut gen_div = MumfordDiv3::IDENTITY;
    let mut tgt_b = 0u128;
    let mut tgt_div = *d2;

    while fam_cursor < max_linear_fams || pade_fallback_trials < max_pade_fallback {
        // Phase 1: Split-Even linear-denominator sieve `H_t(X) = Y_inf(X) + d1 + t*(X - X_1)`
        // ZERO Horner evaluations per family! Canonical `ci > c1` symmetry breaking halves sieve
        // ops and guarantees zero duplicate 5-place + regulator relations.
        while fam_cursor < max_linear_fams {
            let avail = match la_variant {
                LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => tracker.total_cycles(),
            };
            if avail >= target_cycles {
                break;
            }
            let c1 = fam_cursor % n_fb;
            let neg_p1 = (fam_cursor / n_fb) % 2 == 1;
            fam_cursor += 1;

            let x1 = big_xs[c1];
            let y1_signed = if neg_p1 {
                fp.neg(big_ys[c1], &mut rec.split_ops)
            } else {
                big_ys[c1]
            };
            let s1: i8 = if neg_p1 { -1 } else { 1 };
            let d1_val = fp.sub(y1_signed, big_yinf[c1], &mut rec.split_ops);

            let mut act_cols = Vec::with_capacity(n_fb);
            let mut diffs = Vec::with_capacity(n_fb);
            // Canonical symmetry breaking: anchor every relation at its smallest FB column `c1`
            // (`ci > c1`), cutting inner-loop sieve ops in half AND guaranteeing zero duplicate rows!
            for (ci, &bx_ci) in big_xs.iter().enumerate().take(n_fb).skip(c1 + 1) {
                act_cols.push(ci as u32);
                diffs.push(fp.sub(bx_ci, x1, &mut rec.split_ops));
            }
            if diffs.is_empty() {
                continue;
            }
            let mut inv_diffs = vec![0u64; diffs.len()];
            fp.batch_inv(&diffs, &mut inv_diffs, &mut rec.split_ops);

            for (j, &col) in act_cols.iter().enumerate() {
                let ci = col as usize;
                let base_y = fp.add(big_yinf[ci], d1_val, &mut rec.split_ops);
                let by = big_ys[ci];
                let inv_dx = inv_diffs[j];
                let tp = fp.mul(
                    fp.sub(by, base_y, &mut rec.split_ops),
                    inv_dx,
                    &mut rec.split_ops,
                );
                let tm = fp.neg(
                    fp.mul(
                        fp.add(by, base_y, &mut rec.split_ops),
                        inv_dx,
                        &mut rec.split_ops,
                    ),
                    &mut rec.split_ops,
                );
                if tp != 0 {
                    st.push_hit(tp, col, false, 2, &mut rec.split_ops);
                }
                if tm != 0 {
                    st.push_hit(tm, col, true, 2, &mut rec.split_ops);
                }
            }
            rec.candidate_trials += p - 1;

            // Batch-invert all candidate `t != 0` values ONCE for Vieta `e_1, e_2` extraction!
            let cand_ts = st.cands.clone();
            if !cand_ts.is_empty() {
                let t_u64s: Vec<u64> = cand_ts.iter().map(|&t| t as u64).collect();
                let mut t_invs = vec![0u64; t_u64s.len()];
                fp.batch_inv(&t_u64s, &mut t_invs, &mut rec.split_ops);

                let e2_slope = fp.sub(
                    fp.mul(
                        fp.add(even.y_inf[3], x1, &mut rec.split_ops),
                        d1_val,
                        &mut rec.split_ops,
                    ),
                    half_df3,
                    &mut rec.split_ops,
                );

                for (&t, &t_inv) in t_u64s.iter().zip(t_invs.iter()) {
                    let nh = st.cnt[t as usize] as usize;
                    if !(2..=4).contains(&nh) {
                        continue;
                    }
                    let nl = 4 - nh;
                    let mut fb_terms = Vec::with_capacity(2 + nh);
                    fb_terms.push((c1 as u32, s1));
                    fb_terms.push((reg_col, 3)); // exact regulator coeff +3 * [P_0 - infty_odd]

                    let mut hit_bxs = Vec::with_capacity(nh);
                    let mut cur = st.head[t as usize];
                    let mut dup = false;
                    while cur != NONE_COL {
                        let nd = st.nodes[cur as usize];
                        let bx = big_xs[nd.col as usize];
                        if hit_bxs.contains(&bx) {
                            dup = true;
                            break;
                        }
                        hit_bxs.push(bx);
                        fb_terms.push((nd.col, if nd.neg { -1i8 } else { 1i8 }));
                        cur = nd.next;
                    }
                    if dup {
                        continue;
                    }

                    let mut lp_arr = [(0u32, 0i8); 2];
                    let mut nlp = 0usize;
                    let mut valid = true;

                    if nl > 0 {
                        // e1 = -(c3 + d1 * t^{-1}), e2 = c2 + ((c3 + X_1)*d1 - df3/2) * t^{-1}
                        let e1 = fp.neg(
                            fp.add(
                                even.y_inf[3],
                                fp.mul(d1_val, t_inv, &mut rec.split_ops),
                                &mut rec.split_ops,
                            ),
                            &mut rec.split_ops,
                        );
                        let mut sum_h = 0u64;
                        for &hbx in &hit_bxs {
                            sum_h = fp.add(sum_h, hbx, &mut rec.split_ops);
                        }
                        let s_rem = fp.sub(e1, sum_h, &mut rec.split_ops);
                        let rem_bxs = if nl == 1 {
                            vec![s_rem]
                        } else {
                            let e2 = fp.add(
                                even.y_inf[2],
                                fp.mul(e2_slope, t_inv, &mut rec.split_ops),
                                &mut rec.split_ops,
                            );
                            let prod_h = fp.mul(hit_bxs[0], hit_bxs[1], &mut rec.split_ops);
                            let p_rem = fp.sub(
                                fp.sub(e2, prod_h, &mut rec.split_ops),
                                fp.mul(sum_h, s_rem, &mut rec.split_ops),
                                &mut rec.split_ops,
                            );
                            let Some((r1, r2)) = solve_quadratic(
                                fp,
                                fp.neg(s_rem, &mut rec.split_ops),
                                p_rem,
                                inv2,
                                &qt,
                                &mut rec.split_ops,
                            ) else {
                                continue;
                            };
                            vec![r1, r2]
                        };

                        for rbx in rem_bxs {
                            if rbx == x1 || hit_bxs.contains(&rbx) {
                                valid = false;
                                break;
                            }
                            if rbx == 0 {
                                // Maps to odd-model point at infinity (zero contribution to [P - infty])!
                                continue;
                            }
                            if even_x_to_col[rbx as usize] != NONE_COL {
                                // Residual root landed on an FB point with col < c1 (already owned by
                                // that smaller anchor) or missed hit -> skip to avoid duplicates!
                                valid = false;
                                break;
                            }
                            let by = fp.add(
                                fp.add(
                                    even.eval_y_inf(rbx, &mut rec.split_ops),
                                    d1_val,
                                    &mut rec.split_ops,
                                ),
                                fp.mul(t, fp.sub(rbx, x1, &mut rec.split_ops), &mut rec.split_ops),
                                &mut rec.split_ops,
                            );
                            if let Some((ox, oy)) =
                                even.even_to_odd_point(rbx, by, &mut rec.split_ops)
                            {
                                if oy == 0 {
                                    continue;
                                }
                                let eps: i8 = if oy <= half { 1 } else { -1 };
                                let vid = tracker.get_or_insert(ox as u32);
                                lp_arr[nlp] = (vid, eps);
                                nlp += 1;
                            }
                        }
                    }

                    if !valid {
                        continue;
                    }
                    rec.raw_splits += 1;
                    let mut rel = RawRel {
                        fb: fb_terms,
                        lp: lp_arr,
                        nlp: nlp as u8,
                        tcoef: 0,
                        rhs: 0,
                    };
                    rel.canonicalize(Some(r));
                    if !rel.fb.is_empty() || rel.nlp > 0 {
                        rec.rels_by_lp[rel.nlp as usize] += 1;
                        tracker.record(&rel);
                        rels.push(rel);
                    }
                }
            }
            st.clear();
        }

        // Phase 1b (small-p top-up): if all `2 * n_fb` canonical linear families are exhausted
        // before reaching `target_cycles`, harvest remaining relations via Pade deg-3 norm splitting:
        while pade_fallback_trials < max_pade_fallback {
            let avail = match la_variant {
                LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => tracker.total_cycles(),
            };
            if avail >= target_cycles {
                break;
            }
            pade_fallback_trials += 1;
            let c0 = rng.gen_range_u64(n_fb as u64) as usize;
            let mut c1 = rng.gen_range_u64(n_fb as u64) as usize;
            while c1 == c0 {
                c1 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let mut c2 = rng.gen_range_u64(n_fb as u64) as usize;
            while c2 == c0 || c2 == c1 {
                c2 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let cols3 = [c0 as u32, c1 as u32, c2 as u32];
            let mut signs3 = [1i8; 3];
            let mut bxs3 = [0u64; 3];
            let mut bys3 = [0u64; 3];
            for k in 0..3 {
                bxs3[k] = big_xs[cols3[k] as usize];
                let by = big_ys[cols3[k] as usize];
                if (rng.next_u64() & 1) == 1 {
                    signs3[k] = -1;
                    bys3[k] = fp.neg(by, &mut rec.split_ops);
                } else {
                    signs3[k] = 1;
                    bys3[k] = by;
                }
            }
            // Interpolate monic degree-3 (big_u, big_v) directly in split-even coordinates:
            let (x0, x1, x2) = (bxs3[0], bxs3[1], bxs3[2]);
            let s01 = fp.add(x0, x1, &mut rec.split_ops);
            let p01 = fp.mul(x0, x1, &mut rec.split_ops);
            let u2 = fp.neg(fp.add(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let u1 = fp.add(p01, fp.mul(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let u0 = fp.neg(fp.mul(p01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let d01 = fp.sub(x0, x1, &mut rec.split_ops);
            let d02 = fp.sub(x0, x2, &mut rec.split_ops);
            let d12 = fp.sub(x1, x2, &mut rec.split_ops);
            let inv_all = fp.inv(
                fp.mul(
                    fp.mul(d01, d02, &mut rec.split_ops),
                    d12,
                    &mut rec.split_ops,
                ),
                &mut rec.split_ops,
            );
            let l0 = fp.mul(
                bys3[0],
                fp.mul(d12, inv_all, &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let l1 = fp.mul(
                bys3[1],
                fp.neg(fp.mul(d02, inv_all, &mut rec.split_ops), &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let l2 = fp.mul(
                bys3[2],
                fp.mul(d01, inv_all, &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let s12 = fp.add(x1, x2, &mut rec.split_ops);
            let p12 = fp.mul(x1, x2, &mut rec.split_ops);
            let s02 = fp.add(x0, x2, &mut rec.split_ops);
            let p02 = fp.mul(x0, x2, &mut rec.split_ops);
            let v2 = fp.add(fp.add(l0, l1, &mut rec.split_ops), l2, &mut rec.split_ops);
            let v1 = fp.neg(
                fp.add(
                    fp.add(
                        fp.mul(l0, s12, &mut rec.split_ops),
                        fp.mul(l1, s02, &mut rec.split_ops),
                        &mut rec.split_ops,
                    ),
                    fp.mul(l2, s01, &mut rec.split_ops),
                    &mut rec.split_ops,
                ),
                &mut rec.split_ops,
            );
            let v0 = fp.add(
                fp.add(
                    fp.mul(l0, p12, &mut rec.split_ops),
                    fp.mul(l1, p02, &mut rec.split_ops),
                    &mut rec.split_ops,
                ),
                fp.mul(l2, p01, &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let Some(pade) =
                even.pade_deg3_residual(&[u0, u1, u2], &[v0, v1, v2], &mut rec.split_ops)
            else {
                continue;
            };
            rec.candidate_trials += 1;
            let SplitOutcome::LinearRoots { count, roots } =
                split_divisor_zero_cz(p, pade.res_deg, &pade.res_u, &qt, &zctx, &mut rec.split_ops)
            else {
                continue;
            };
            let mut fb_terms = vec![
                (cols3[0], signs3[0]),
                (cols3[1], signs3[1]),
                (cols3[2], signs3[2]),
                (reg_col, pade.p0_mult),
            ];
            let mut lp_arr = [(0u32, 0i8); 2];
            let mut nlp = 0usize;
            let mut ok = true;
            for &rbx in &roots[..count] {
                let Ok(opt_pt) = even.pade_root_to_odd_point(&pade, rbx, &mut rec.split_ops) else {
                    ok = false;
                    break;
                };
                let Some((ox, oy)) = opt_pt else {
                    continue;
                };
                if oy == 0 {
                    continue;
                }
                let eps: i8 = if oy <= half { 1 } else { -1 };
                let col = fb.col_of_x[ox as usize];
                if col != NONE_COL {
                    fb_terms.push((col, eps));
                } else if nlp < 2 {
                    lp_arr[nlp] = (tracker.get_or_insert(ox as u32), eps);
                    nlp += 1;
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            rec.raw_splits += 1;
            let mut rel = RawRel {
                fb: fb_terms,
                lp: lp_arr,
                nlp: nlp as u8,
                tcoef: 0,
                rhs: 0,
            };
            rel.canonicalize(Some(r));
            if !rel.fb.is_empty() || rel.nlp > 0 {
                rec.rels_by_lp[rel.nlp as usize] += 1;
                tracker.record(&rel);
                rels.push(rel);
            }
        }

        // Phase 2: Lead R2-L1 Half-GCD / Pade Degree-3 Target Descent (`deg R_pade <= 3`,
        // one full degree lower than odd-model deg-4 pencil descent!)
        while ind_rows_added < 4 {
            let is_target_row = ind_rows_added % 2 == 1;
            let mut found = false;
            for _ in 0..512 {
                let (cur_div, alpha_c, beta_c) = if !is_target_row {
                    if gen_a == 0 {
                        gen_a = rng.gen_nonzero_u128(r);
                        gen_div = curve.scalar_mul(d1, gen_a, &mut rec.ind_ops);
                        rec.group_steps += 1;
                    } else {
                        gen_a = add_mod_u128(gen_a, 1, r);
                        if gen_a == 0 {
                            gen_a = 1;
                            gen_div = *d1;
                        } else {
                            gen_div = curve.cantor_add(&gen_div, d1, &mut rec.ind_ops);
                            rec.group_steps += 1;
                        }
                    }
                    (gen_div, gen_a, 0u128)
                } else {
                    tgt_b = add_mod_u128(tgt_b, 1, r);
                    tgt_div = curve.cantor_add(&tgt_div, d1, &mut rec.ind_ops);
                    rec.group_steps += 1;
                    (tgt_div, tgt_b, 1u128)
                };

                let Some((big_u, big_v)) = even.map_odd_div_to_even(&cur_div, &mut rec.ind_ops)
                else {
                    continue;
                };
                let Some(pade) = even.pade_deg3_residual(&big_u, &big_v, &mut rec.ind_ops) else {
                    continue;
                };
                let split = split_divisor_zero_cz(
                    p,
                    pade.res_deg,
                    &pade.res_u,
                    &qt,
                    &zctx,
                    &mut rec.ind_ops,
                );
                let SplitOutcome::LinearRoots { count, roots } = split else {
                    continue;
                };

                let mut fb_terms = vec![(reg_col, pade.p0_mult)];
                let mut lp_arr = [(0u32, 0i8); 2];
                let mut nlp = 0usize;
                let mut ok = true;
                for &rbx in &roots[..count] {
                    let Ok(opt_pt) = even.pade_root_to_odd_point(&pade, rbx, &mut rec.ind_ops)
                    else {
                        ok = false;
                        break;
                    };
                    let Some((ox, oy)) = opt_pt else {
                        continue; // X = 0 -> infty_odd
                    };
                    if oy == 0 {
                        continue;
                    }
                    let eps: i8 = if oy <= half { 1 } else { -1 };
                    let col = fb.col_of_x[ox as usize];
                    if col != NONE_COL {
                        fb_terms.push((col, eps));
                    } else if nlp < 2 {
                        if let Some(vid) = tracker.existing(ox as u32) {
                            if la_variant != LaVariant::SpanningTreeGttd
                                || tracker.find(vid) == tracker.find(0)
                            {
                                lp_arr[nlp] = (vid, eps);
                                nlp += 1;
                            } else {
                                ok = false;
                                break;
                            }
                        } else {
                            ok = false;
                            break;
                        }
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                let mut rel = RawRel {
                    fb: fb_terms,
                    lp: lp_arr,
                    nlp: nlp as u8,
                    tcoef: beta_c % r,
                    rhs: neg_mod_u128(alpha_c % r, r),
                };
                rel.canonicalize(Some(r));
                rec.rels_by_lp[rel.nlp as usize] += 1;
                tracker.record(&rel);
                rels.push(rel);
                ind_rows_added += 1;
                found = true;
                break;
            }
            if !found {
                break;
            }
        }

        // Phase 3: Sparse Linear Algebra mod r + Jacobian witness verification `[d_hat] d1 == d2`
        rec.la_attempts += 1;
        let (cand_opt, stats) = solve_relation_system(
            la_variant,
            &rels,
            total_fb_cols,
            tracker.n_verts(),
            r,
            &mut rng,
            &mut rec.la_ops,
        );
        rec.la_stats = stats;
        if let Some(d_hat) = cand_opt {
            if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
                rec.recovered_d = Some(d_hat);
                rec.verified = true;
                rec.relations_collected = rels.len();
                return;
            }
        }
        target_cycles += (total_fb_cols / 3).max(16);
        ind_rows_added = ind_rows_added.saturating_sub(2);
    }

    rec.relations_collected = rels.len();
    rec.rejected_reason = Some("split_even_sieve_budget_exhausted");
}

// ── Lead R2-L1b: Direct Half-GCD / Pade Degree-3 Norm Relation Harvester ────

#[allow(clippy::too_many_arguments)]
fn solve_pade_deg3_norm(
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
    let half = (p - 1) / 2;
    let mut rng = Rng64::new(seed ^ 0x9ADE_0003_2026_1208);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let Ok(even) = SplitEvenModel::from_odd_curve(curve, &mut rec.setup_ops) else {
        rec.rejected_reason = Some("split_even_model_failed");
        return;
    };
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops);
    let fb = FactorBase::build(
        curve,
        fb_size_g3(p, c_base).max(12),
        Some(even.x0),
        &qt,
        &mut rec.setup_ops,
    );
    let n_fb = fb.xs.len();
    let reg_col = n_fb as u32;
    let total_fb_cols = n_fb + 1;
    rec.fb_size = total_fb_cols;

    // Precompute even-model coordinates for FB points:
    let dxs: Vec<u64> = fb
        .xs
        .iter()
        .map(|&x| fp.sub(x as u64, even.x0, &mut rec.setup_ops))
        .collect();
    let mut big_xs = vec![0u64; n_fb];
    fp.batch_inv(&dxs, &mut big_xs, &mut rec.setup_ops);
    let mut big_ys = Vec::with_capacity(n_fb);
    for ci in 0..n_fb {
        let bx2 = fp.sqr(big_xs[ci], &mut rec.setup_ops);
        let bx4 = fp.sqr(bx2, &mut rec.setup_ops);
        big_ys.push(fp.mul(
            fp.mul(fb.ys[ci] as u64, even.y0_inv, &mut rec.setup_ops),
            bx4,
            &mut rec.setup_ops,
        ));
    }

    let mut rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();
    let mut target_cycles = total_fb_cols + 20 + total_fb_cols / 4;
    let max_trials = p.saturating_mul(500).max(120_000);

    let mut ind_rows_added = 0usize;
    let mut gen_a = 0u128;
    let mut gen_div = MumfordDiv3::IDENTITY;
    let mut tgt_b = 0u128;
    let mut tgt_div = *d2;

    while rec.candidate_trials < max_trials {
        while rec.candidate_trials < max_trials {
            let avail = match la_variant {
                LaVariant::SpanningTreeGttd => tracker.cycles_comp0(),
                LaVariant::Implicit2Core | LaVariant::Bounded2Core { .. } => tracker.total_cycles(),
            };
            if avail >= target_cycles {
                break;
            }
            // Pick 3 distinct FB points on Y^2 = F_8(X), interpolate (U, V), apply Pade deg-3 norm!
            let c0 = rng.gen_range_u64(n_fb as u64) as usize;
            let mut c1 = rng.gen_range_u64(n_fb as u64) as usize;
            while c1 == c0 {
                c1 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let mut c2 = rng.gen_range_u64(n_fb as u64) as usize;
            while c2 == c0 || c2 == c1 {
                c2 = rng.gen_range_u64(n_fb as u64) as usize;
            }
            let cols = [c0 as u32, c1 as u32, c2 as u32];
            let mut signs = [1i8; 3];
            let mut ys = [0u64; 3];
            for k in 0..3 {
                let by = big_ys[cols[k] as usize];
                if (rng.next_u64() & 1) == 1 {
                    signs[k] = -1;
                    ys[k] = fp.neg(by, &mut rec.split_ops);
                } else {
                    signs[k] = 1;
                    ys[k] = by;
                }
            }
            let (x0, x1, x2) = (big_xs[c0], big_xs[c1], big_xs[c2]);
            let s01 = fp.add(x0, x1, &mut rec.split_ops);
            let p01 = fp.mul(x0, x1, &mut rec.split_ops);
            let u2 = fp.neg(fp.add(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let u1 = fp.add(p01, fp.mul(s01, x2, &mut rec.split_ops), &mut rec.split_ops);
            let u0 = fp.neg(fp.mul(p01, x2, &mut rec.split_ops), &mut rec.split_ops);

            let d01 = fp.sub(x0, x1, &mut rec.split_ops);
            let d02 = fp.sub(x0, x2, &mut rec.split_ops);
            let d12 = fp.sub(x1, x2, &mut rec.split_ops);
            let inv_all = fp.inv(
                fp.mul(
                    fp.mul(d01, d02, &mut rec.split_ops),
                    d12,
                    &mut rec.split_ops,
                ),
                &mut rec.split_ops,
            );
            let w0 = fp.mul(
                ys[0],
                fp.mul(d12, inv_all, &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let w1 = fp.mul(
                ys[1],
                fp.neg(fp.mul(d02, inv_all, &mut rec.split_ops), &mut rec.split_ops),
                &mut rec.split_ops,
            );
            let w2 = fp.mul(
                ys[2],
                fp.mul(d01, inv_all, &mut rec.split_ops),
                &mut rec.split_ops,
            );

            let s12 = fp.add(x1, x2, &mut rec.split_ops);
            let p12 = fp.mul(x1, x2, &mut rec.split_ops);
            let s02 = fp.add(x0, x2, &mut rec.split_ops);
            let p02 = fp.mul(x0, x2, &mut rec.split_ops);
            let v2 = fp.add(fp.add(w0, w1, &mut rec.split_ops), w2, &mut rec.split_ops);
            let v1 = fp.neg(
                fp.add(
                    fp.add(
                        fp.mul(w0, s12, &mut rec.split_ops),
                        fp.mul(w1, s02, &mut rec.split_ops),
                        &mut rec.split_ops,
                    ),
                    fp.mul(w2, s01, &mut rec.split_ops),
                    &mut rec.split_ops,
                ),
                &mut rec.split_ops,
            );
            let v0 = fp.add(
                fp.add(
                    fp.mul(w0, p12, &mut rec.split_ops),
                    fp.mul(w1, p02, &mut rec.split_ops),
                    &mut rec.split_ops,
                ),
                fp.mul(w2, p01, &mut rec.split_ops),
                &mut rec.split_ops,
            );

            rec.candidate_trials += 1;
            let Some(pade) =
                even.pade_deg3_residual(&[u0, u1, u2], &[v0, v1, v2], &mut rec.split_ops)
            else {
                continue;
            };
            let split =
                split_divisor_zero_cz(p, pade.res_deg, &pade.res_u, &qt, &zctx, &mut rec.split_ops);
            let SplitOutcome::LinearRoots { count, roots } = split else {
                continue;
            };
            rec.raw_splits += 1;

            let mut fb_terms = vec![
                (cols[0], signs[0]),
                (cols[1], signs[1]),
                (cols[2], signs[2]),
                (reg_col, pade.p0_mult),
            ];
            let mut lps: Vec<(u32, i8)> = Vec::new();
            let mut ok = true;
            for &rbx in &roots[..count] {
                let Ok(opt_pt) = even.pade_root_to_odd_point(&pade, rbx, &mut rec.split_ops) else {
                    ok = false;
                    break;
                };
                let Some((ox, oy)) = opt_pt else {
                    continue;
                };
                if oy == 0 {
                    continue;
                }
                let eps: i8 = if oy <= half { 1 } else { -1 };
                let col = fb.col_of_x[ox as usize];
                if col != NONE_COL {
                    fb_terms.push((col, eps));
                } else {
                    lps.push((tracker.get_or_insert(ox as u32), eps));
                }
            }
            if !ok || lps.len() > 2 {
                continue;
            }
            let mut lp_arr = [(0u32, 0i8); 2];
            for (k, &it) in lps.iter().enumerate() {
                lp_arr[k] = it;
            }
            let mut rel = RawRel {
                fb: fb_terms,
                lp: lp_arr,
                nlp: lps.len() as u8,
                tcoef: 0,
                rhs: 0,
            };
            rel.canonicalize(Some(r));
            if !rel.fb.is_empty() || rel.nlp > 0 {
                rec.rels_by_lp[rel.nlp as usize] += 1;
                tracker.record(&rel);
                rels.push(rel);
            }
        }

        // Target descent via degree-3 Pade norm:
        while ind_rows_added < 4 {
            let is_target_row = ind_rows_added % 2 == 1;
            let mut found = false;
            for _ in 0..512 {
                let (cur_div, alpha_c, beta_c) = if !is_target_row {
                    if gen_a == 0 {
                        gen_a = rng.gen_nonzero_u128(r);
                        gen_div = curve.scalar_mul(d1, gen_a, &mut rec.ind_ops);
                        rec.group_steps += 1;
                    } else {
                        gen_a = add_mod_u128(gen_a, 1, r);
                        if gen_a == 0 {
                            gen_a = 1;
                            gen_div = *d1;
                        } else {
                            gen_div = curve.cantor_add(&gen_div, d1, &mut rec.ind_ops);
                            rec.group_steps += 1;
                        }
                    }
                    (gen_div, gen_a, 0u128)
                } else {
                    tgt_b = add_mod_u128(tgt_b, 1, r);
                    tgt_div = curve.cantor_add(&tgt_div, d1, &mut rec.ind_ops);
                    rec.group_steps += 1;
                    (tgt_div, tgt_b, 1u128)
                };
                let Some((big_u, big_v)) = even.map_odd_div_to_even(&cur_div, &mut rec.ind_ops)
                else {
                    continue;
                };
                let Some(pade) = even.pade_deg3_residual(&big_u, &big_v, &mut rec.ind_ops) else {
                    continue;
                };
                let SplitOutcome::LinearRoots { count, roots } = split_divisor_zero_cz(
                    p,
                    pade.res_deg,
                    &pade.res_u,
                    &qt,
                    &zctx,
                    &mut rec.ind_ops,
                ) else {
                    continue;
                };
                let mut fb_terms = vec![(reg_col, pade.p0_mult)];
                let mut lp_arr = [(0u32, 0i8); 2];
                let mut nlp = 0usize;
                let mut ok = true;
                for &rbx in &roots[..count] {
                    let Ok(opt_pt) = even.pade_root_to_odd_point(&pade, rbx, &mut rec.ind_ops)
                    else {
                        ok = false;
                        break;
                    };
                    let Some((ox, oy)) = opt_pt else {
                        continue;
                    };
                    if oy == 0 {
                        continue;
                    }
                    let eps: i8 = if oy <= half { 1 } else { -1 };
                    let col = fb.col_of_x[ox as usize];
                    if col != NONE_COL {
                        fb_terms.push((col, eps));
                    } else if nlp < 2 {
                        if let Some(vid) = tracker.existing(ox as u32) {
                            if la_variant != LaVariant::SpanningTreeGttd
                                || tracker.find(vid) == tracker.find(0)
                            {
                                lp_arr[nlp] = (vid, eps);
                                nlp += 1;
                            } else {
                                ok = false;
                                break;
                            }
                        } else {
                            ok = false;
                            break;
                        }
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                let mut rel = RawRel {
                    fb: fb_terms,
                    lp: lp_arr,
                    nlp: nlp as u8,
                    tcoef: beta_c % r,
                    rhs: neg_mod_u128(alpha_c % r, r),
                };
                rel.canonicalize(Some(r));
                rec.rels_by_lp[rel.nlp as usize] += 1;
                tracker.record(&rel);
                rels.push(rel);
                ind_rows_added += 1;
                found = true;
                break;
            }
            if !found {
                break;
            }
        }

        rec.la_attempts += 1;
        let (cand_opt, stats) = solve_relation_system(
            la_variant,
            &rels,
            total_fb_cols,
            tracker.n_verts(),
            r,
            &mut rng,
            &mut rec.la_ops,
        );
        rec.la_stats = stats;
        if let Some(d_hat) = cand_opt {
            if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
                rec.recovered_d = Some(d_hat);
                rec.verified = true;
                rec.relations_collected = rels.len();
                return;
            }
        }
        target_cycles += (total_fb_cols / 3).max(16);
        ind_rows_added = ind_rows_added.saturating_sub(2);
    }

    rec.relations_collected = rels.len();
    rec.rejected_reason = Some("pade_norm_budget_exhausted");
}

// ── Lead R2-L4b: Order-Free HECDLP via Z-Relation-Lattice CRT Sparse Wiedemann ─

fn solve_order_free_crt(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    seed: u64,
    c_base: f64,
    rec: &mut SolveReceipt,
) {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let mut rng = Rng64::new(seed ^ 0x0F00_C470_2026_1208);

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let fb = FactorBase::build(
        curve,
        fb_size_g3(p, c_base).max(10),
        None,
        &qt,
        &mut rec.setup_ops,
    );
    rec.fb_size = fb.xs.len();
    if fb.xs.len() < 4 {
        rec.rejected_reason = Some("factor_base_too_small");
        return;
    }

    // Step 1: Collect exact integer homogeneous relations (NO `r` used anywhere!):
    let mut st = SieveTable::new(p, fb.xs.len() * 2);
    let mut hom_rels: Vec<RawRel> = Vec::new();
    let mut tracker = LpTracker::new();
    let target_cycles = fb.xs.len() + 26 + fb.xs.len() / 3;
    let max_fams = (p * 10).max(1000);
    let mut fams = 0u64;

    while fams < max_fams && tracker.cycles_comp0() < target_cycles {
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
            let yp = fb.ys[cols[k] as usize] as u64;
            if (rng.next_u64() & 1) == 1 {
                signs[k] = -1;
                ys[k] = p - yp;
            } else {
                signs[k] = 1;
                ys[k] = yp;
            }
        }
        let xs = [fb.xs[c0] as u64, fb.xs[c1] as u64, fb.xs[c2] as u64];
        let fam = OddFamily::from_three_points(curve, xs, ys, &mut rec.split_ops);
        fams += 1;
        rec.candidate_trials += p;

        sieve_odd_standard(&mut st, fp, &fb, &fam, 2, &mut rec.split_ops);
        let cand_ts = st.cands.clone();
        for t_u32 in cand_ts {
            if let Some((fb_hits, lps)) = extract_odd_cofactor(
                &st,
                fp,
                inv2,
                &fb,
                &qt,
                &fam,
                t_u32 as u64,
                &mut rec.split_ops,
            ) {
                rec.raw_splits += 1;
                let mut fb_terms = Vec::with_capacity(3 + fb_hits.len());
                for k in 0..3 {
                    fb_terms.push((cols[k], signs[k]));
                }
                fb_terms.extend_from_slice(&fb_hits);
                let mut lp_arr = [(0u32, 0i8); 2];
                for (k, &(lx, leps)) in lps.iter().enumerate() {
                    lp_arr[k] = (tracker.get_or_insert(lx), leps);
                }
                let mut rel = RawRel {
                    fb: fb_terms,
                    lp: lp_arr,
                    nlp: lps.len() as u8,
                    tcoef: 0,
                    rhs: 0,
                };
                rel.canonicalize(None);
                if !rel.fb.is_empty() || rel.nlp > 0 {
                    rec.rels_by_lp[rel.nlp as usize] += 1;
                    tracker.record(&rel);
                    hom_rels.push(rel);
                }
            }
        }
        st.clear();
    }

    // Step 2: Recover exact `ord(d1)` purely from the Z-relation lattice via Multi-Prime CRT Wiedemann!
    let Some((r_exact, crt_primes)) = recover_order_from_integer_lattice(
        curve,
        d1,
        &hom_rels,
        fb.xs.len(),
        tracker.n_verts(),
        &mut rng,
        &mut rec.la_ops,
        &mut rec.verify_ops,
    ) else {
        rec.relations_collected = hom_rels.len();
        rec.rejected_reason = Some("order_free_crt_lattice_recovery_failed");
        return;
    };
    rec.r_recovered_order_free = Some(r_exact);

    // Validate target membership in <d1> now that exact ord(d1) is known:
    if !curve
        .scalar_mul(d2, r_exact, &mut rec.verify_ops)
        .is_identity()
    {
        rec.relations_collected = hom_rels.len();
        rec.rejected_reason = Some("target_not_in_r_subgroup");
        return;
    }

    // Step 3: Collect 4 individual-log descent rows (`[a] d1` & `d2 + [b] d1`) using small integer steps:
    let mut all_rels = hom_rels;
    let mut gen_a = 0u128;
    let mut gen_div = MumfordDiv3::IDENTITY;
    let mut tgt_b = 0u128;
    let mut tgt_div = *d2;
    for row_idx in 0..4usize {
        let is_tgt = row_idx % 2 == 1;
        for _ in 0..256 {
            let (cur_div, alpha_c, beta_c) = if !is_tgt {
                gen_a += 1;
                gen_div = if gen_a == 1 {
                    *d1
                } else {
                    curve.cantor_add(&gen_div, d1, &mut rec.ind_ops)
                };
                rec.group_steps += 1;
                (gen_div, gen_a, 0u128)
            } else {
                tgt_b += 1;
                tgt_div = curve.cantor_add(&tgt_div, d1, &mut rec.ind_ops);
                rec.group_steps += 1;
                (tgt_div, tgt_b, 1u128)
            };
            let Some(fam) = OddFamily::from_mumford(curve, &cur_div, &mut rec.ind_ops) else {
                continue;
            };
            sieve_odd_standard(&mut st, fp, &fb, &fam, 3, &mut rec.ind_ops);
            let cand_ts = st.cands.clone();
            let mut hit = false;
            for t_u32 in cand_ts {
                if let Some((fb_hits, lps)) = extract_odd_cofactor(
                    &st,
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
                    for (k, &(lx, leps)) in lps.iter().enumerate() {
                        if let Some(vid) = tracker.existing(lx) {
                            lp_arr[k] = (vid, leps);
                        } else {
                            ok_lp = false;
                            break;
                        }
                    }
                    if !ok_lp {
                        continue;
                    }
                    let mut rel = RawRel {
                        fb: fb_hits,
                        lp: lp_arr,
                        nlp: lps.len() as u8,
                        tcoef: beta_c % r_exact,
                        rhs: neg_mod_u128(alpha_c % r_exact, r_exact),
                    };
                    rel.canonicalize(Some(r_exact));
                    tracker.record(&rel);
                    all_rels.push(rel);
                    hit = true;
                    break;
                }
            }
            st.clear();
            if hit {
                break;
            }
        }
    }

    // Step 4: Solve mod `r_exact` using Bounded-Degree D_cap=3 2-Core Wiedemann + verify `[d_hat] d1 == d2`!
    rec.la_attempts += 1;
    let (cand_opt, mut stats) = solve_relation_system(
        LaVariant::Bounded2Core { d_cap: 3 },
        &all_rels,
        fb.xs.len(),
        tracker.n_verts(),
        r_exact,
        &mut rng,
        &mut rec.la_ops,
    );
    stats.crt_primes_used = crt_primes;
    rec.la_stats = stats;
    rec.relations_collected = all_rels.len();

    if let Some(d_hat) = cand_opt {
        if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2 {
            rec.recovered_d = Some(d_hat);
            rec.verified = true;
            return;
        }
    }
    rec.rejected_reason = Some("order_free_solve_unverified");
}
