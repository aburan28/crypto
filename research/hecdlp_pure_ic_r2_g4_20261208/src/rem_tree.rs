//! **Lead R2-L2**: Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness Oracle
//! + `Deg1-2LP` / `Quad-1LP` Cofactor Classification + End-to-End Pure-IC HECDLP Solver.
//!
//! Precomputes the factor-base subproduct tree `T_B` with root `P_B(x) = prod_{x_c in B} (x - x_c)`
//! (charged to cold `setup_ops`). For each batch of `M` degree-4 candidate divisors `u_0, ..., u_{M-1}`,
//! builds the binary candidate subproduct tree `T_U` up to `deg <= deg(P_B)` and propagates
//! `P_B(x) mod T_U` top-down to obtain `r_j(x) = P_B(x) mod u_j(x)` for all `j = 0..M-1`.
//! Then `g_j(x) = gcd(u_j(x), r_j(x))` immediately filters `< 2`-hit candidates (`deg g_j <= 1`)
//! and classifies `0LP`, `Deg1-1LP`, `Deg1-2LP` (`chi(Delta_c) = +1`), and `Quad-1LP` (`chi(Delta_c) = -1`)
//! from `c_j(x) = u_j(x) / g_j(x)` with **zero per-candidate `x^p mod u_j`, zero cube roots, and zero CZ**.

use std::collections::HashMap;

use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::gray_sieve::{intern_lp, FactorBase};
use crate::linalg::{
    build_bounded_2core, wiedemann_target_ratio, Bounded2CoreSystem, LpGraphDsu, LpKey, Relation,
};
use crate::poly::{
    canonicalize_irreducible_quad_divisor, disc_character, split_ferrari_and_quad1lp,
    split_monic_quadratic, Poly, PolyVec, SplitOutcome,
};

/// Binary subproduct tree `T_B` over factor-base `x`-coordinates `B = {x_0, ..., x_{N-1}}`.
#[derive(Clone, Debug)]
pub struct BernsteinFbTree {
    pub leaf_count: usize,
    pub tree_cap: usize,
    pub nodes: Vec<PolyVec>,
}

impl BernsteinFbTree {
    pub fn build(fb: &FactorBase, fp: &Fp, setup_ops: &mut OpCounter) -> Self {
        let n = fb.len();
        assert!(n >= 2);
        let tree_cap = n.next_power_of_two();
        let mut nodes = vec![PolyVec { c: vec![1] }; 2 * tree_cap];
        for i in 0..n {
            let neg_x = fp.neg(fb.xs[i], setup_ops);
            nodes[tree_cap + i] = PolyVec { c: vec![neg_x, 1] };
        }
        for idx in (1..tree_cap).rev() {
            let left = &nodes[2 * idx];
            let right = &nodes[2 * idx + 1];
            nodes[idx] = if right.deg() == 0 {
                left.clone()
            } else {
                left.mul(right, fp, setup_ops)
            };
        }
        Self {
            leaf_count: n,
            tree_cap,
            nodes,
        }
    }

    #[inline]
    pub fn root_poly(&self) -> &PolyVec {
        &self.nodes[1]
    }

    /// Deterministically factor a monic squarefree divisor `g(x)` (`deg g <= 4`, `g | P_B`) into its
    /// `F_p`-roots by descending `T_B` until factors have degree `<= 2` (zero Frobenius, zero CZ!).
    pub fn extract_fb_roots(
        &self,
        tables: &FieldTables,
        g: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<u64> {
        let mut out = Vec::with_capacity(g.deg());
        self.descend_roots(1, tables, g, &mut out, ops);
        out.sort_unstable();
        out
    }

    fn descend_roots(
        &self,
        node_idx: usize,
        tables: &FieldTables,
        g: &Poly,
        out: &mut Vec<u64>,
        ops: &mut OpCounter,
    ) {
        let fp = &tables.fp;
        match g.deg() {
            0 => {}
            1 => out.push(fp.neg(g.c[0], ops)),
            2 => {
                let [r1, r2] = split_monic_quadratic(tables, g.c[1], g.c[0], ops)
                    .expect("divisor of P_B splits completely over F_p");
                out.push(r1);
                out.push(r2);
            }
            _ => {
                debug_assert!(node_idx < self.tree_cap);
                let left_pv = &self.nodes[2 * node_idx];
                let g_pv = PolyVec::from_poly(g);
                let rem_left = left_pv.rem_monic(&g_pv, fp, ops).to_poly_small();
                let g_left = if rem_left.is_zero() {
                    *g
                } else {
                    g.gcd_monic(&rem_left, fp, ops)
                };
                let dl = g_left.deg();
                if dl == 0 {
                    self.descend_roots(2 * node_idx + 1, tables, g, out, ops);
                } else if dl == g.deg() {
                    self.descend_roots(2 * node_idx, tables, g, out, ops);
                } else {
                    let g_right = g.div_exact(&g_left, fp, ops);
                    self.descend_roots(2 * node_idx, tables, &g_left, out, ops);
                    self.descend_roots(2 * node_idx + 1, tables, &g_right, out, ops);
                }
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RemTreeDecision {
    Rejected,
    /// `0LP`, `Deg1-1LP`, or `Deg1-2LP` (`<= 2` degree-1 large primes; roots sorted).
    SmoothLinear {
        all_roots: Vec<u64>,
        lp_count: usize,
    },
    /// `(1, 1, 2)` with both linear roots in `B` and irreducible quadratic large prime.
    Quad1Lp {
        fb_roots: [u64; 2],
        quad_u: [u64; 2],
        quad_v_can: [u64; 2],
        quad_sign: i8,
    },
}

/// Classify a batch of `M` degree-`<= 4` monic divisors `(u_j, v_j)` using Bernstein's subproduct
/// and remainder tree against `fb_tree`. When `require_squarefree` is true, rejects `disc(u_j) == 0`
/// on the `<= 10%` of candidates passing `deg(gcd(P_B, u_j)) >= 2` for exact parity with `Quad-1LP`.
pub fn classify_batch_rem_tree(
    tables: &FieldTables,
    fb: &FactorBase,
    fb_tree: &BernsteinFbTree,
    batch_uv: &[(Poly, Poly)],
    require_squarefree: bool,
    ops: &mut OpCounter,
) -> Vec<RemTreeDecision> {
    let m = batch_uv.len();
    if m == 0 {
        return Vec::new();
    }
    let fp = &tables.fp;
    let p_b = fb_tree.root_poly();
    let deg_pb = p_b.deg();

    let cap = m.next_power_of_two();
    let mut sub_tree: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    for j in 0..m {
        let (ref uj, _) = batch_uv[j];
        if uj.deg() >= 1 && uj.lead() == 1 {
            sub_tree[cap + j] = Some(PolyVec::from_poly(uj));
        } else {
            sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
        }
    }
    for j in m..cap {
        sub_tree[cap + j] = Some(PolyVec { c: vec![1] });
    }

    // Bottom-up subproducts ONLY while combined degree <= deg(P_B) + 4 (higher products would have
    // deg > deg(P_B) where P_B mod U == P_B trivially!):
    for idx in (1..cap).rev() {
        if let (Some(l), Some(r)) = (&sub_tree[2 * idx], &sub_tree[2 * idx + 1]) {
            if r.deg() == 0 {
                sub_tree[idx] = Some(l.clone());
            } else if l.deg() <= deg_pb && r.deg() <= deg_pb && (l.deg() + r.deg()) <= deg_pb + 4 {
                sub_tree[idx] = Some(l.mul(r, fp, ops));
            }
        }
    }

    // Top-down remainder propagation:
    let mut rems: Vec<Option<PolyVec>> = vec![None; 2 * cap];
    if let Some(root_u) = &sub_tree[1] {
        rems[1] = Some(p_b.rem_monic(root_u, fp, ops));
    }
    for idx in 1..cap {
        let parent_rem = rems[idx].take();
        for child in [2 * idx, 2 * idx + 1] {
            let Some(child_u) = &sub_tree[child] else {
                continue;
            };
            if child_u.deg() == 0 {
                continue;
            }
            if let Some(ref pr) = parent_rem {
                rems[child] = Some(pr.rem_monic(child_u, fp, ops));
            } else if child >= cap || sub_tree[child].is_some() {
                // Top of a maximal <= deg(P_B) subtree: reduce P_B directly modulo child_u!
                if child_u.deg() <= deg_pb + 4 {
                    rems[child] = Some(p_b.rem_monic(child_u, fp, ops));
                }
            }
        }
    }

    let mut decisions = Vec::with_capacity(m);
    for j in 0..m {
        let (ref uj, ref vj) = batch_uv[j];
        let du = uj.deg();
        if du == 0 {
            decisions.push(RemTreeDecision::SmoothLinear {
                all_roots: Vec::new(),
                lp_count: 0,
            });
            continue;
        }
        let rj = rems[cap + j]
            .as_ref()
            .expect("leaf remainder computed")
            .to_poly_small();
        let gj = if rj.is_zero() {
            *uj
        } else {
            uj.gcd_monic(&rj, fp, ops)
        };
        let dg = gj.deg();

        // To have <= 2 LPs (either <= 2 Deg1 LPs or 1 Quad-1LP of degree 2), we need du - dg <= 2!
        if dg + 2 < du {
            decisions.push(RemTreeDecision::Rejected);
            continue;
        }
        if require_squarefree && du >= 2 && disc_character(fp, uj, &tables.chi, ops) == 0 {
            decisions.push(RemTreeDecision::Rejected);
            continue;
        }

        let mut roots = fb_tree.extract_fb_roots(tables, &gj, ops);
        let cj = uj.div_exact(&gj, fp, ops);
        match cj.deg() {
            0 => {
                decisions.push(RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: 0,
                });
            }
            1 => {
                let r_rem = fp.neg(cj.c[0], ops);
                let is_fb = fb.x_to_col[r_rem as usize] != u16::MAX;
                if require_squarefree && roots.contains(&r_rem) {
                    decisions.push(RemTreeDecision::Rejected);
                    continue;
                }
                roots.push(r_rem);
                roots.sort_unstable();
                decisions.push(RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: usize::from(!is_fb),
                });
            }
            2 => {
                // cj(x) = x^2 + b1 x + b0
                let b1 = cj.c[1];
                let b0 = cj.c[0];
                let four_b0 = fp.dbl(fp.dbl(b0, ops), ops);
                let disc_c = fp.sub(fp.sqr(b1, ops), four_b0, ops);
                let ch = tables.chi[disc_c as usize];
                if ch == 1 {
                    let s = u64::from(tables.sqrt[disc_c as usize]);
                    let nb1 = fp.neg(b1, ops);
                    let r1 = fp.mul(fp.add(nb1, s, ops), fp.inv2, ops);
                    let r2 = fp.mul(fp.sub(nb1, s, ops), fp.inv2, ops);
                    if require_squarefree
                        && (r1 == r2 || roots.contains(&r1) || roots.contains(&r2))
                    {
                        decisions.push(RemTreeDecision::Rejected);
                        continue;
                    }
                    let lp_cnt = usize::from(fb.x_to_col[r1 as usize] == u16::MAX)
                        + usize::from(fb.x_to_col[r2 as usize] == u16::MAX);
                    roots.push(r1);
                    roots.push(r2);
                    roots.sort_unstable();
                    decisions.push(RemTreeDecision::SmoothLinear {
                        all_roots: roots,
                        lp_count: lp_cnt,
                    });
                } else if ch == -1 && dg == 2 {
                    let Some((quad_v_can, quad_sign)) =
                        canonicalize_irreducible_quad_divisor(tables, b0, b1, vj, ops)
                    else {
                        decisions.push(RemTreeDecision::Rejected);
                        continue;
                    };
                    decisions.push(RemTreeDecision::Quad1Lp {
                        fb_roots: [roots[0], roots[1]],
                        quad_u: [b0, b1],
                        quad_v_can,
                        quad_sign,
                    });
                } else if !require_squarefree && ch == 0 {
                    // Double rational root r_dbl = -b1 / 2:
                    let r_dbl = fp.mul(fp.neg(b1, ops), fp.inv2, ops);
                    let lp_cnt = if fb.x_to_col[r_dbl as usize] == u16::MAX {
                        2
                    } else {
                        0
                    };
                    roots.push(r_dbl);
                    roots.push(r_dbl);
                    roots.sort_unstable();
                    decisions.push(RemTreeDecision::SmoothLinear {
                        all_roots: roots,
                        lp_count: lp_cnt,
                    });
                } else {
                    decisions.push(RemTreeDecision::Rejected);
                }
            }
            _ => decisions.push(RemTreeDecision::Rejected),
        }
    }
    decisions
}

/// Reference per-divisor decision using `Frozen-R1` (`split_ferrari_and_quad1lp`) to verify 100%
/// decision parity and benchmark `FPM/cand` crossover against `classify_batch_rem_tree`.
pub fn classify_reference_ferrari_quad1lp(
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    ops: &mut OpCounter,
) -> RemTreeDecision {
    let du = u.deg();
    if du >= 2 && disc_character(&tables.fp, u, &tables.chi, ops) == 0 {
        return RemTreeDecision::Rejected;
    }
    match split_ferrari_and_quad1lp(tables, u, v, ops) {
        SplitOutcome::Rejected { .. } => RemTreeDecision::Rejected,
        SplitOutcome::LinearRoots(roots) => {
            if roots.len() != du {
                return RemTreeDecision::Rejected;
            }
            for w in roots.windows(2) {
                if w[0] == w[1] {
                    return RemTreeDecision::Rejected;
                }
            }
            let lp_cnt = roots
                .iter()
                .filter(|&&x| fb.x_to_col[x as usize] == u16::MAX)
                .count();
            if lp_cnt <= 2 {
                RemTreeDecision::SmoothLinear {
                    all_roots: roots,
                    lp_count: lp_cnt,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
        SplitOutcome::Quad1Lp {
            linear_roots,
            quad_u,
            quad_v_can,
            quad_sign,
        } => {
            if linear_roots[0] == linear_roots[1] {
                return RemTreeDecision::Rejected;
            }
            if fb.x_to_col[linear_roots[0] as usize] != u16::MAX
                && fb.x_to_col[linear_roots[1] as usize] != u16::MAX
            {
                RemTreeDecision::Quad1Lp {
                    fb_roots: linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                }
            } else {
                RemTreeDecision::Rejected
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RemTreeBatchProfile {
    pub batch_size_m: usize,
    pub candidates: usize,
    pub accepted_relations: usize,
    pub exact_parity_with_ferrari: bool,
    pub tree_fpm: u64,
    pub tree_fpm_per_cand: f64,
    pub ref_ferrari_fpm: u64,
    pub ref_ferrari_fpm_per_cand: f64,
}

/// Profile batch sizes `M in batch_sizes` on `num_candidates` real `Jac(C_4)` degree-4 walk divisors,
/// asserting 100% decision parity with `Frozen-R1` (`split_ferrari_and_quad1lp`) and measuring
/// exact `FPM/cand` crossover.
pub fn sweep_rem_tree_crossover(
    curve: &Curve4,
    d1: &Div4,
    r: u128,
    seed: u64,
    num_candidates: usize,
    batch_sizes: &[usize],
) -> Vec<RemTreeBatchProfile> {
    let mut setup_ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, false, &mut setup_ops);
    let fb_tree = BernsteinFbTree::build(&fb, &curve.fp, &mut setup_ops);

    let mut rng = Rng64::new(seed ^ 0x5245_4D54_5245_4534);
    let mut cands = Vec::with_capacity(num_candidates);
    let mut cur = curve.scalar_mul(d1, 2 + rng.gen_range_u128(r - 3), &mut setup_ops);
    let step = curve.scalar_mul(d1, 3 + rng.gen_range_u128(r - 4), &mut setup_ops);
    while cands.len() < num_candidates {
        if cur.deg as usize == GENUS {
            cands.push(curve.unpack(&cur));
        }
        cur = curve.add(&cur, &step, &mut setup_ops);
    }

    let mut ref_ops = OpCounter::default();
    let ref_decisions: Vec<RemTreeDecision> = cands
        .iter()
        .map(|(u, v)| classify_reference_ferrari_quad1lp(&tables, &fb, u, v, &mut ref_ops))
        .collect();
    let accepted_relations = ref_decisions
        .iter()
        .filter(|d| !matches!(d, RemTreeDecision::Rejected))
        .count();

    let mut out = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut tree_ops = OpCounter::default();
        let mut all_dec = Vec::with_capacity(cands.len());
        for chunk in cands.chunks(m) {
            let dec = classify_batch_rem_tree(&tables, &fb, &fb_tree, chunk, true, &mut tree_ops);
            all_dec.extend(dec);
        }
        let exact_parity = all_dec == ref_decisions;
        out.push(RemTreeBatchProfile {
            batch_size_m: m,
            candidates: cands.len(),
            accepted_relations,
            exact_parity_with_ferrari: exact_parity,
            tree_fpm: tree_ops.fpm(),
            tree_fpm_per_cand: (tree_ops.fpm() as f64) / (cands.len() as f64),
            ref_ferrari_fpm: ref_ops.fpm(),
            ref_ferrari_fpm_per_cand: (ref_ops.fpm() as f64) / (cands.len() as f64),
        });
    }
    out
}

#[derive(Clone, Debug)]
pub struct RemTreeSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub batch_size_m: usize,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub candidates_tested: u64,
    pub relations_collected: usize,
    pub rels_0lp: usize,
    pub rels_deg1_lp: usize,
    pub rels_quad_1lp: usize,
    pub core_stats: Bounded2CoreSystem,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// **Lead R2-L2** end-to-end coordinate-only Pure-IC HECDLP solver:
/// Combines `W = 32` simultaneous batched-inversion Cantor walk with `M`-candidate Bernstein
/// subproduct/remainder-tree batch smoothness (`0LP + Deg1-1LP + Deg1-2LP + Quad-1LP`) and
/// `D_cap` bounded-degree 2-core Sparse Wiedemann.
pub fn solve_r2_l2_rem_tree_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    batch_size_m: usize,
    d_cap: usize,
) -> Option<RemTreeSolveResult> {
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();

    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    if !curve.is_valid_divisor(d1, &mut setup_ops) || !curve.is_valid_divisor(d2, &mut setup_ops) {
        return None;
    }
    if d1.is_identity() {
        return None;
    }
    if !curve.scalar_mul(d1, r, &mut setup_ops).is_identity()
        || !curve.scalar_mul(d2, r, &mut setup_ops).is_identity()
    {
        return None;
    }

    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, false, &mut setup_ops);
    let n_fb = fb.len();
    let fb_ratio = fb.fb_over_sqrt_r(r);
    let fb_tree = BernsteinFbTree::build(&fb, &curve.fp, &mut setup_ops);

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let empty_core = Bounded2CoreSystem {
            rows: Vec::new(),
            total_cols: n_fb,
            base_cols: n_fb,
            d_cap,
            initial_2core_rows: 0,
            initial_2core_lps: 0,
            final_rows: 0,
            final_active_lps: 0,
            contracted_lps: 0,
            total_nnz: 0,
            max_row_weight: 0,
        };
        return Some(RemTreeSolveResult {
            d_hat: dh,
            verified: true,
            batch_size_m,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            candidates_tested: 0,
            relations_collected: 0,
            rels_0lp: 0,
            rels_deg1_lp: 0,
            rels_quad_1lp: 0,
            core_stats: empty_core,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    let mr = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x4245_524E_5452_4545);
    let m = batch_size_m.max(4);
    let w_lanes = m.next_power_of_two();
    let mut alphas = vec![0u128; w_lanes];
    let mut betas = vec![0u128; w_lanes];
    let mut lanes = vec![Div4::IDENTITY; w_lanes];
    let mut next_lanes = vec![Div4::IDENTITY; w_lanes];

    // Disjoint-stride lane initialization using ONLY 4 scalar_muls + log2(w_lanes) doublings + (w_lanes-1) additions!
    let a0 = 1 + rng.gen_range_u128(r - 1);
    let b0 = 1 + rng.gen_range_u128(r - 1);
    let sa0 = 1 + rng.gen_range_u128(r - 1);
    let sb0 = 1 + rng.gen_range_u128(r - 1);
    let start_div = {
        let da = curve.scalar_mul(d1, a0, &mut relation_ops);
        let db = curve.scalar_mul(d2, b0, &mut relation_ops);
        curve.add(&da, &db, &mut relation_ops)
    };
    let unit_step = {
        let sda = curve.scalar_mul(d1, sa0, &mut relation_ops);
        let sdb = curve.scalar_mul(d2, sb0, &mut relation_ops);
        curve.add(&sda, &sdb, &mut relation_ops)
    };
    lanes[0] = start_div;
    alphas[0] = a0;
    betas[0] = b0;
    for lane in 1..w_lanes {
        lanes[lane] = curve.add(&lanes[lane - 1], &unit_step, &mut relation_ops);
        alphas[lane] = mr.add(alphas[lane - 1], sa0, &mut relation_ops);
        betas[lane] = mr.add(betas[lane - 1], sb0, &mut relation_ops);
    }
    let mut big_step = unit_step;
    let mut big_sa = sa0;
    let mut big_sb = sb0;
    let lg = w_lanes.trailing_zeros();
    for _ in 0..lg {
        big_step = curve.double(&big_step, &mut relation_ops);
        big_sa = mr.add(big_sa, big_sa, &mut relation_ops);
        big_sb = mr.add(big_sb, big_sb, &mut relation_ops);
    }
    let steps = vec![big_step; w_lanes];
    let step_alphas = vec![big_sa; w_lanes];
    let step_betas = vec![big_sb; w_lanes];

    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut rels: Vec<Relation> = Vec::new();
    let mut candidates_tested = 0u64;
    let mut rels_0lp = 0usize;
    let mut rels_deg1_lp = 0usize;
    let mut rels_quad_1lp = 0usize;
    let target_cycles = n_fb + 20;
    let p = curve.p();
    let half = (p - 1) / 2;

    for _round in 0..40_000 {
        if dsu.cycles >= target_cycles {
            break;
        }
        let mut batch_uv = Vec::with_capacity(w_lanes);
        let mut batch_lane_idx = Vec::with_capacity(w_lanes);
        for (lane, dv) in lanes.iter().enumerate() {
            if !dv.is_identity() {
                batch_uv.push(curve.unpack(dv));
                batch_lane_idx.push(lane);
            }
        }
        candidates_tested += batch_uv.len() as u64;
        let decisions =
            classify_batch_rem_tree(&tables, &fb, &fb_tree, &batch_uv, false, &mut relation_ops);

        for (k, dec) in decisions.into_iter().enumerate() {
            let lane = batch_lane_idx[k];
            let (_, ref vj) = batch_uv[k];
            // Wait: lane divisor D = [alpha] D_1 + [beta] D_2 == sum [P_i - inf], so
            // sum [P_i - inf] - alpha * D_1 - beta * D_2 == 0!
            let neg_alpha = mr.neg(alphas[lane], &mut relation_ops);
            let neg_beta = mr.neg(betas[lane], &mut relation_ops);

            match dec {
                RemTreeDecision::Rejected => {}
                RemTreeDecision::SmoothLinear { all_roots, .. } => {
                    let mut fb_map: HashMap<usize, u128> = HashMap::new();
                    let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
                    let mut ok = true;
                    for &xr in &all_roots {
                        let yr = vj.eval(xr, &curve.fp, &mut relation_ops);
                        let sgn: i8 = if yr <= half { 1 } else { -1 };
                        let col = fb.x_to_col[xr as usize];
                        if col != u16::MAX {
                            let w = if sgn > 0 { 1 } else { r - 1 };
                            let entry = fb_map.entry(col as usize).or_insert(0);
                            *entry = mr.add(*entry, w, &mut relation_ops);
                        } else {
                            if lps.len() >= 2 {
                                ok = false;
                                break;
                            }
                            let lp_id = intern_lp(&mut lp_map, LpKey::Deg1(xr as u32));
                            lps.push((lp_id, sgn));
                        }
                    }
                    if !ok {
                        continue;
                    }
                    lps.sort_unstable_by_key(|&(id, _)| id);
                    let mut merged_lps: Vec<(usize, i8)> = Vec::with_capacity(lps.len());
                    for (id, s) in lps {
                        if let Some(last) = merged_lps.last_mut() {
                            if last.0 == id {
                                last.1 += s;
                                if last.1 == 0 {
                                    merged_lps.pop();
                                }
                                continue;
                            }
                        }
                        merged_lps.push((id, s));
                    }
                    let mut fb_vec: Vec<(usize, u128)> =
                        fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                    fb_vec.sort_unstable_by_key(|&(c, _)| c);
                    if merged_lps.is_empty() {
                        rels_0lp += 1;
                    } else {
                        rels_deg1_lp += 1;
                    }
                    dsu.add_relation_lps(&merged_lps);
                    rels.push(Relation {
                        fb: fb_vec,
                        lps: merged_lps,
                        alpha: neg_alpha,
                        beta: neg_beta,
                    });
                }
                RemTreeDecision::Quad1Lp {
                    fb_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                } => {
                    let mut fb_map: HashMap<usize, u128> = HashMap::new();
                    for &xr in &fb_roots {
                        let yr = vj.eval(xr, &curve.fp, &mut relation_ops);
                        let sgn: i8 = if yr <= half { 1 } else { -1 };
                        let col = fb.x_to_col[xr as usize] as usize;
                        let w = if sgn > 0 { 1 } else { r - 1 };
                        let entry = fb_map.entry(col).or_insert(0);
                        *entry = mr.add(*entry, w, &mut relation_ops);
                    }
                    let mut lps = Vec::new();
                    if quad_sign != 0 {
                        let lp_id = intern_lp(
                            &mut lp_map,
                            LpKey::Quad2 {
                                q0: quad_u[0] as u32,
                                q1: quad_u[1] as u32,
                                vc0: quad_v_can[0] as u32,
                                vc1: quad_v_can[1] as u32,
                            },
                        );
                        lps.push((lp_id, quad_sign));
                    }
                    let mut fb_vec: Vec<(usize, u128)> =
                        fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                    fb_vec.sort_unstable_by_key(|&(c, _)| c);
                    rels_quad_1lp += 1;
                    dsu.add_relation_lps(&lps);
                    rels.push(Relation {
                        fb: fb_vec,
                        lps,
                        alpha: neg_alpha,
                        beta: neg_beta,
                    });
                }
            }
        }

        curve.add_batch_lanes(&lanes, &steps, &mut next_lanes, &mut relation_ops);
        lanes.copy_from_slice(&next_lanes);
        for lane in 0..w_lanes {
            alphas[lane] = mr.add(alphas[lane], step_alphas[lane], &mut relation_ops);
            betas[lane] = mr.add(betas[lane], step_betas[lane], &mut relation_ops);
        }
    }

    let n_lp = lp_map.len();
    let core = build_bounded_2core(&rels, n_fb, n_lp, true, true, d_cap, &mr, &mut la_ops);
    let d_hat = wiedemann_target_ratio(
        &core.rows,
        core.total_cols,
        n_fb,
        n_fb + 1,
        &mr,
        &mut rng,
        &mut la_ops,
    )?;

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + la_ops + verify_ops;
    Some(RemTreeSolveResult {
        d_hat,
        verified: true,
        batch_size_m: m,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: n_lp,
        candidates_tested,
        relations_collected: rels.len(),
        rels_0lp,
        rels_deg1_lp,
        rels_quad_1lp,
        core_stats: core,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}
