//! Unified Coordinate-Only Pure Index Calculus HECDLP Solver Dispatch (`Jac(C_4)(F_p)`):
//! - Frozen Round-1 Pure-IC Baselines:
//!   1. `Frozen-R1-Cantor-IC`: Sequential Cantor walk + Pellet + Frobenius `x^p mod u` + CZ + BFS Spanning-Tree GTTD
//!   2. `Frozen-R1-Ferrari-Quad1LP-IC`: `W=32` batched Cantor + Zero-CZ Euler-Ferrari + `(1,1,2)` `Quad-1LP` + raw 2-core Wiedemann
//!   3. `Frozen-R1-OddPencilSieve-IC`: Fresh 4-point Horner quintic-residual `2LP` sieve + BFS Spanning-Tree GTTD
//! - Round-2 Pure-IC Leads:
//!   4. `R2-L1-SplitEvenPade-IC`: Split even `Y^2 = F_{10}(X)` + Half-GCD Pade degree-`<= 4` residual splitting + regulator `D_inf`
//!   5. `R2-L2-BernsteinRemTree-IC`: `W=32` batched Cantor + `M=32` Bernstein subproduct/remainder-tree batch smoothness
//!   6. `R2-L3a-GrayCodeSieve-Dcap3-IC`: Rank-1 Gray-code sliding-window quintic-residual sieve + `D_cap = 3` bounded 2-core Wiedemann
//!   7. `R2-L3b-Phi4-PlaneQuintic-IC`: Recillas-Smith `Phi_4` plane-quintic (`d(4) = 5`) Diem `2LP` line-section IC (via `phi4_quintic.rs`)
//!   8. `R2-L4a` (`profile_d_cap_sweep_on_real_matrix`): Real `Jac(C_4)` 2-core sweep across `SpanningTree` and `D_cap in {0, 2, 3, 4}`
//!   9. `R2-L4b-OrderFree-CRT-IC`: Order-Free HECDLP (`r_opt = None`) discovering `ord(D_1)` purely from Multi-Prime CRT `Z`-relation determinants!

use std::collections::{HashMap, HashSet};

use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{is_prime_u128, BigUint, FieldTables, ModR, OpCounter, Rng64};
use crate::gray_sieve::{
    collect_homogeneous_z_relations, intern_lp, sieve_single_divisor_line,
    solve_odd_pencil_sieve_ic, FactorBase, SieveEvalMode, SlopeSieveScratch,
};
use crate::linalg::{
    build_bounded_2core, build_rows_spanning_tree, certify_lattice_multiple_crt,
    wiedemann_target_ratio, LpGraphDsu, LpKey, Relation,
};
use crate::order::prime_factors_u128;
use crate::pade_even::solve_r2_l1_split_even_pade_ic;
use crate::poly::{split_ferrari_and_quad1lp, split_r1_pellet_cz, SplitOutcome};
use crate::rem_tree::solve_r2_l2_rem_tree_ic;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcSolverArm {
    FrozenR1CantorPelletCzTree,
    FrozenR1FerrariQuad1Lp2Core,
    FrozenR1OddPencilSieveTree,
    R2L1SplitEvenPade,
    R2L2BernsteinRemTree,
    R2L3aGrayCodeSieveDcap3,
    R2L4bOrderFreeCrt,
}

impl PureIcSolverArm {
    pub const fn label(self) -> &'static str {
        match self {
            Self::FrozenR1CantorPelletCzTree => "Frozen-R1-Cantor-IC",
            Self::FrozenR1FerrariQuad1Lp2Core => "Frozen-R1-Ferrari-Quad1LP-IC",
            Self::FrozenR1OddPencilSieveTree => "Frozen-R1-OddPencilSieve-IC",
            Self::R2L1SplitEvenPade => "R2-L1-SplitEvenPade-IC",
            Self::R2L2BernsteinRemTree => "R2-L2-BernsteinRemTree-IC",
            Self::R2L3aGrayCodeSieveDcap3 => "R2-L3a-GrayCodeSieve-Dcap3-IC",
            Self::R2L4bOrderFreeCrt => "R2-L4b-OrderFree-CRT-IC",
        }
    }
}

#[derive(Clone, Debug)]
pub struct UnifiedSolveReport {
    pub arm: &'static str,
    pub p: u64,
    pub r_used: u128,
    pub order_discovered_via_crt: Option<u128>,
    pub d_hat: u128,
    pub verified: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub relations_collected: usize,
    pub active_la_cols: usize,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// Scalar multiplication `[k] d` on `Jac(C_4)(F_p)` for arbitrary-precision `BigUint` `k`.
pub fn scalar_mul_biguint(curve: &Curve4, d: &Div4, k: &BigUint, ops: &mut OpCounter) -> Div4 {
    if k.is_zero() || d.is_identity() {
        return Div4::IDENTITY;
    }
    let mut acc = Div4::IDENTITY;
    let top_idx = k.limbs.len() - 1;
    let top_limb = k.limbs[top_idx];
    let top_bits = 64 - top_limb.leading_zeros();
    for bit in (0..top_bits).rev() {
        if !acc.is_identity() {
            acc = curve.double(&acc, ops);
        }
        if (top_limb >> bit) & 1 == 1 {
            acc = curve.add(&acc, d, ops);
        }
    }
    for limb_idx in (0..top_idx).rev() {
        let limb = k.limbs[limb_idx];
        for bit in (0..64).rev() {
            if !acc.is_identity() {
                acc = curve.double(&acc, ops);
            }
            if (limb >> bit) & 1 == 1 {
                acc = curve.add(&acc, d, ops);
            }
        }
    }
    acc
}

/// Frozen Round-1 random-walk divisor-splitting baselines:
/// - `use_ferrari_quad1lp == false`: `Frozen-R1-Cantor-IC` (sequential Cantor + Pellet + `x^p mod u` + CZ + Spanning-Tree GTTD)
/// - `use_ferrari_quad1lp == true`: `Frozen-R1-Ferrari-Quad1LP-IC` (`W=32` batched Cantor + Zero-CZ Ferrari + `Quad-1LP` + raw 2-core Wiedemann).
pub fn solve_frozen_r1_divisor_splitting_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    use_ferrari_quad1lp: bool,
) -> Option<UnifiedSolveReport> {
    let arm_label = if use_ferrari_quad1lp {
        PureIcSolverArm::FrozenR1FerrariQuad1Lp2Core.label()
    } else {
        PureIcSolverArm::FrozenR1CantorPelletCzTree.label()
    };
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

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        return Some(UnifiedSolveReport {
            arm: arm_label,
            p: curve.p(),
            r_used: r,
            order_discovered_via_crt: None,
            d_hat: dh,
            verified: true,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            relations_collected: 0,
            active_la_cols: n_fb,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    let mr = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x5231_4652_4F5A_454E);
    let mut cz_rng = Rng64::new(seed ^ 0x435A_5350_4C49_5434);
    let w_lanes: usize = if use_ferrari_quad1lp { 32 } else { 1 };

    let mut alphas = vec![0u128; w_lanes];
    let mut betas = vec![0u128; w_lanes];
    let mut lanes = vec![Div4::IDENTITY; w_lanes];
    let mut next_lanes = vec![Div4::IDENTITY; w_lanes];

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
    let step_a = vec![big_sa; w_lanes];
    let step_b = vec![big_sb; w_lanes];

    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut rels: Vec<Relation> = Vec::new();
    let target_cycles = n_fb + 20;
    let p = curve.p();
    let half = (p - 1) / 2;
    let max_rounds = if use_ferrari_quad1lp { 40_000 } else { 900_000 };

    for _round in 0..max_rounds {
        if dsu.cycles >= target_cycles {
            break;
        }
        for lane in 0..w_lanes {
            let dv = &lanes[lane];
            if dv.is_identity() {
                continue;
            }
            let (u, v) = curve.unpack(dv);
            let outcome = if use_ferrari_quad1lp {
                split_ferrari_and_quad1lp(&tables, &u, &v, &mut relation_ops)
            } else {
                split_r1_pellet_cz(&tables, &u, &mut cz_rng, &mut relation_ops)
            };
            let neg_alpha = mr.neg(alphas[lane], &mut relation_ops);
            let neg_beta = mr.neg(betas[lane], &mut relation_ops);

            match outcome {
                SplitOutcome::Rejected { .. } => {}
                SplitOutcome::LinearRoots(roots) => {
                    if roots.len() != u.deg() {
                        continue;
                    }
                    let mut fb_map: HashMap<usize, u128> = HashMap::new();
                    let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
                    let mut ok = true;
                    for &xr in &roots {
                        let yr = v.eval(xr, &curve.fp, &mut relation_ops);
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
                        fb_map.into_iter().filter(|&(_, val)| val != 0).collect();
                    fb_vec.sort_unstable_by_key(|&(c, _)| c);
                    dsu.add_relation_lps(&merged_lps);
                    rels.push(Relation {
                        fb: fb_vec,
                        lps: merged_lps,
                        alpha: neg_alpha,
                        beta: neg_beta,
                    });
                }
                SplitOutcome::Quad1Lp {
                    linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                } => {
                    if linear_roots[0] == linear_roots[1] {
                        continue;
                    }
                    if fb.x_to_col[linear_roots[0] as usize] == u16::MAX
                        || fb.x_to_col[linear_roots[1] as usize] == u16::MAX
                    {
                        continue;
                    }
                    let mut fb_map: HashMap<usize, u128> = HashMap::new();
                    for &xr in &linear_roots {
                        let yr = v.eval(xr, &curve.fp, &mut relation_ops);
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
                        fb_map.into_iter().filter(|&(_, val)| val != 0).collect();
                    fb_vec.sort_unstable_by_key(|&(c, _)| c);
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

        if w_lanes == 1 {
            lanes[0] = curve.add(&lanes[0], &steps[0], &mut relation_ops);
            alphas[0] = mr.add(alphas[0], step_a[0], &mut relation_ops);
            betas[0] = mr.add(betas[0], step_b[0], &mut relation_ops);
        } else {
            curve.add_batch_lanes(&lanes, &steps, &mut next_lanes, &mut relation_ops);
            lanes.copy_from_slice(&next_lanes);
            for lane in 0..w_lanes {
                alphas[lane] = mr.add(alphas[lane], step_a[lane], &mut relation_ops);
                betas[lane] = mr.add(betas[lane], step_b[lane], &mut relation_ops);
            }
        }
    }

    let n_lp = lp_map.len();
    let (d_hat, active_la_cols) = if use_ferrari_quad1lp {
        // Frozen-R1 raw uncontracted 2-core (d_cap = 0):
        let core = build_bounded_2core(&rels, n_fb, n_lp, true, true, 0, &mr, &mut la_ops);
        let dh = wiedemann_target_ratio(
            &core.rows,
            core.total_cols,
            n_fb,
            n_fb + 1,
            &mr,
            &mut rng,
            &mut la_ops,
        )?;
        (dh, core.total_cols)
    } else {
        let rows = build_rows_spanning_tree(&rels, n_fb, n_lp, true, true, &mr, &mut la_ops);
        let dh =
            wiedemann_target_ratio(&rows, n_fb + 2, n_fb, n_fb + 1, &mr, &mut rng, &mut la_ops)?;
        (dh, n_fb + 2)
    };

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + la_ops + verify_ops;
    Some(UnifiedSolveReport {
        arm: arm_label,
        p: curve.p(),
        r_used: r,
        order_discovered_via_crt: None,
        d_hat,
        verified: true,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: n_lp,
        relations_collected: rels.len(),
        active_la_cols,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

/// **Lead R2-L4b**: Order-Free Coordinate-Only Pure-IC HECDLP Solver (`r_opt = None`!).
/// Discovers `r = ord(D_1)` purely from its own homogeneous Gray-code quintic-residual sieve
/// `Z`-relation lattice via Multi-Prime CRT determinant `gcd` (`certify_lattice_multiple_crt`,
/// ZERO knowledge of `r` or `#J(C_4)(F_p)` in advance!), then projects the harvested relations +
/// 2-row target descent modulo `r` and recovers `[d_hat] D_1 == D_2`.
pub fn solve_r2_l4b_order_free_crt_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    seed: u64,
) -> Option<UnifiedSolveReport> {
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

    // Generating factor base (<= 48 cols) for fast exact Z-lattice Multi-Prime CRT determinant GCD
    // AND rapid 2-row target descent even at p = 509!
    let nb = FactorBase::gttd_nb_g4(curve.p()).clamp(8, 48);
    let fb = FactorBase::build(curve, &tables, nb, true, &mut setup_ops);
    let n_fb = fb.len();

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        return Some(UnifiedSolveReport {
            arm: PureIcSolverArm::R2L4bOrderFreeCrt.label(),
            p: curve.p(),
            r_used: 0,
            order_discovered_via_crt: None,
            d_hat: dh,
            verified: true,
            fb_size: n_fb,
            fb_over_sqrt_r: 0.0,
            lp_discovered: 0,
            relations_collected: 0,
            active_la_cols: n_fb,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    // Stage 1: Collect pure-Z homogeneous sieve relations and compute Multi-Prime CRT lattice determinant GCD!
    let min_pure_rows = n_fb + 34;
    let (hom_rows, mut int_rels, mut lp_map, mut telem) = collect_homogeneous_z_relations(
        curve,
        &tables,
        &fb,
        min_pure_rows,
        seed,
        &mut relation_ops,
    );

    let mut rng = Rng64::new(seed ^ 0x4F52_4446_5245_4534);
    let upper_jac_bound = ((curve.p() as u128) + 24).pow(4) * 64;
    let (mut g_cand, _, _) =
        certify_lattice_multiple_crt(&hom_rows, n_fb, 10, &mut rng, &mut la_ops)?;

    // Ensure [g_cand] D_1 == 0 (scaling by 2 up to 16 if B generated an index-2^s sublattice):
    let mut annihilates = scalar_mul_biguint(curve, d1, &g_cand, &mut la_ops).is_identity();
    for _ in 0..4 {
        if annihilates {
            break;
        }
        g_cand = g_cand.mul_u64(2);
        annihilates = scalar_mul_biguint(curve, d1, &g_cand, &mut la_ops).is_identity();
    }
    if !annihilates {
        return None;
    }

    // Strip small prime factors <= 400_000 from `g_cand` while preserving `[g_cand] D_1 == 0`:
    for small in [2u64, 3, 5] {
        loop {
            let (q, rem) = g_cand.div_rem_u64(small);
            if rem != 0 || q.is_zero() {
                break;
            }
            if scalar_mul_biguint(curve, d1, &q, &mut la_ops).is_identity() {
                g_cand = q;
            } else {
                break;
            }
        }
    }
    let mut d = 7u64;
    let steps = [4u64, 2, 4, 2, 4, 6, 2, 6];
    let mut si = 0usize;
    while d <= 400_000 {
        if g_cand.rem_u64(d) == 0 {
            loop {
                let (q, rem) = g_cand.div_rem_u64(d);
                if rem != 0 || q.is_zero() {
                    break;
                }
                if scalar_mul_biguint(curve, d1, &q, &mut la_ops).is_identity() {
                    g_cand = q;
                } else {
                    break;
                }
            }
        }
        d += steps[si];
        si = (si + 1) & 7;
    }

    // If a large spurious determinant prime survived 10 submatrices, refine GCD with 8 more submatrices:
    if g_cand.to_u128().is_none_or(|v| v > upper_jac_bound) {
        if let Some((g_extra, _, _)) =
            certify_lattice_multiple_crt(&hom_rows, n_fb, 8, &mut rng, &mut la_ops)
        {
            g_cand = BigUint::gcd(g_cand, g_extra.mul_u64(16));
        }
    }

    let mut r_disc = g_cand.to_u128()?;
    if r_disc <= 2 {
        return None;
    }
    // Final exact order extraction over u128 prime factors of r_disc:
    let pfacs = prime_factors_u128(r_disc);
    for &(pf, _) in &pfacs {
        while r_disc.is_multiple_of(pf) {
            let q = r_disc / pf;
            if q > 0 && curve.scalar_mul(d1, q, &mut la_ops).is_identity() {
                r_disc = q;
            } else {
                break;
            }
        }
    }
    if !is_prime_u128(r_disc) || !curve.scalar_mul(d2, r_disc, &mut la_ops).is_identity() {
        return None;
    }

    let fb_ratio = fb.fb_over_sqrt_r(r_disc);

    // Stage 2: Reuse the already-collected `int_rels`, rebuild DSU, and harvest 2-row anchor/target descent!
    let mut dsu = LpGraphDsu::new();
    for rel in &int_rels {
        dsu.add_relation_lps(&rel.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_q4: HashSet<[u64; 5]> = HashSet::new();
    let mr = ModR::new(r_disc);

    for is_target in [false, true] {
        let mut alpha = 1 + rng.gen_range_u128(r_disc - 1);
        let mut cur = curve.scalar_mul(d1, alpha, &mut relation_ops);
        if is_target {
            cur = curve.add(&cur, d2, &mut relation_ops);
        }
        let beta: i128 = if is_target { 1 } else { 0 };
        let mut got = 0usize;
        for _step in 0..4096 {
            if cur.deg as usize == GENUS {
                let (u, v) = curve.unpack(&cur);
                let found = sieve_single_divisor_line(
                    curve,
                    &tables,
                    &fb,
                    &u,
                    &v,
                    &[],
                    alpha as i128,
                    beta,
                    &mut scratch,
                    &mut seen_q4,
                    &mut lp_map,
                    &mut telem,
                    &mut relation_ops,
                );
                for rel in found {
                    if !dsu.would_form_cycle(&rel.lps) {
                        continue;
                    }
                    dsu.add_relation_lps(&rel.lps);
                    int_rels.push(rel);
                    got += 1;
                    if got >= 2 {
                        break;
                    }
                }
                if got >= 2 {
                    break;
                }
            }
            cur = curve.add(&cur, d1, &mut relation_ops);
            alpha = mr.add(alpha, 1, &mut relation_ops);
        }
    }

    // Stage 3: Project `IntRelation`s modulo the CRT-discovered prime order `r_disc` and solve via `D_cap = 3` Wiedemann!
    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut la_ops))
        .collect();
    let n_lp = lp_map.len();
    let core = build_bounded_2core(&mod_rels, n_fb, n_lp, true, true, 3, &mr, &mut la_ops);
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
    Some(UnifiedSolveReport {
        arm: PureIcSolverArm::R2L4bOrderFreeCrt.label(),
        p: curve.p(),
        r_used: r_disc,
        order_discovered_via_crt: Some(r_disc),
        d_hat,
        verified: true,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: n_lp,
        relations_collected: mod_rels.len(),
        active_la_cols: core.total_cols,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

/// Top-level coordinate-only Pure-IC HECDLP entry point (`r_opt` may be `None` for `R2L4bOrderFreeCrt`).
pub fn solve_pure_ic(
    arm: PureIcSolverArm,
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r_opt: Option<u128>,
    seed: u64,
) -> Option<UnifiedSolveReport> {
    match arm {
        PureIcSolverArm::FrozenR1CantorPelletCzTree => {
            solve_frozen_r1_divisor_splitting_ic(curve, d1, d2, r_opt?, seed, false)
        }
        PureIcSolverArm::FrozenR1FerrariQuad1Lp2Core => {
            solve_frozen_r1_divisor_splitting_ic(curve, d1, d2, r_opt?, seed, true)
        }
        PureIcSolverArm::FrozenR1OddPencilSieveTree => {
            let r = r_opt?;
            let res = solve_odd_pencil_sieve_ic(
                curve,
                d1,
                d2,
                r,
                seed,
                SieveEvalMode::FrozenR1FreshHorner,
                true,
                0,
            )?;
            Some(UnifiedSolveReport {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols: res.fb_size + 2,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R2L1SplitEvenPade => {
            let r = r_opt?;
            let res = solve_r2_l1_split_even_pade_ic(curve, d1, d2, r, seed, 3)?;
            Some(UnifiedSolveReport {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols: res.core_stats.total_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R2L2BernsteinRemTree => {
            let r = r_opt?;
            let res = solve_r2_l2_rem_tree_ic(curve, d1, d2, r, seed, 32, 3)?;
            Some(UnifiedSolveReport {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols: res.core_stats.total_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R2L3aGrayCodeSieveDcap3 => {
            let r = r_opt?;
            let res = solve_odd_pencil_sieve_ic(
                curve,
                d1,
                d2,
                r,
                seed,
                SieveEvalMode::R2L3aGrayCodeRank1,
                false,
                3,
            )?;
            let active_cols = res
                .core_stats
                .as_ref()
                .map_or(res.fb_size + 2, |c| c.total_cols);
            Some(UnifiedSolveReport {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols: active_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R2L4bOrderFreeCrt => {
            // Deliberately ignores r_opt and discovers ord(D_1) via Multi-Prime CRT Z-lattice determinants!
            let _ = r_opt;
            solve_r2_l4b_order_free_crt_ic(curve, d1, d2, seed)
        }
    }
}

#[derive(Clone, Debug)]
pub struct DcapSweepPoint {
    pub mode_label: &'static str,
    pub d_cap: Option<usize>,
    pub initial_2core_lps: usize,
    pub final_active_lps: usize,
    pub active_cols: usize,
    pub active_rows: usize,
    pub total_nnz: usize,
    pub max_row_weight: usize,
    pub graph_reduction_fpm: u64,
    pub wiedemann_fpm: u64,
    pub total_la_fpm: u64,
    pub d_hat: u128,
    pub verified: bool,
}

/// **Lead R2-L4a**: Harvest a REAL non-trivial `Jac(C_4)(F_p)` `2LP` Gray-code relation matrix
/// (including live anchor & target rows for `D_2 = [d] D_1`, `d >= 2`) and compare `SpanningTree`
/// vs `D_cap in {0, 2, 3, 4}` bounded-degree 2-core contraction + Sparse Wiedemann head-to-head
/// on the **exact same harvested relation set**, verifying `[d_hat] D_1 == D_2` on all 5 variants!
pub fn profile_d_cap_sweep_on_real_matrix(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<Vec<DcapSweepPoint>> {
    let mut setup_ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, true, &mut setup_ops);
    let n_fb = fb.len();
    let mr = ModR::new(r);

    let mut rel_ops = OpCounter::default();
    let (_hom, mut int_rels, mut lp_map, mut telem) =
        collect_homogeneous_z_relations(curve, &tables, &fb, n_fb + 24, seed, &mut rel_ops);
    let mut dsu = LpGraphDsu::new();
    for ir in &int_rels {
        dsu.add_relation_lps(&ir.lps);
    }

    let mut rng = Rng64::new(seed ^ 0x4443_4150_5357_5034);
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_q4: HashSet<[u64; 5]> = HashSet::new();

    for is_target in [false, true] {
        let mut alpha = 1 + rng.gen_range_u128(r - 1);
        let mut cur = curve.scalar_mul(d1, alpha, &mut rel_ops);
        if is_target {
            cur = curve.add(&cur, d2, &mut rel_ops);
        }
        let beta: i128 = if is_target { 1 } else { 0 };
        let mut got = 0usize;
        for _step in 0..4096 {
            if cur.deg as usize == GENUS {
                let (u, v) = curve.unpack(&cur);
                let found = sieve_single_divisor_line(
                    curve,
                    &tables,
                    &fb,
                    &u,
                    &v,
                    &[],
                    alpha as i128,
                    beta,
                    &mut scratch,
                    &mut seen_q4,
                    &mut lp_map,
                    &mut telem,
                    &mut rel_ops,
                );
                for rel in found {
                    if !dsu.would_form_cycle(&rel.lps) {
                        continue;
                    }
                    dsu.add_relation_lps(&rel.lps);
                    int_rels.push(rel);
                    got += 1;
                    if got >= 2 {
                        break;
                    }
                }
                if got >= 2 {
                    break;
                }
            }
            cur = curve.add(&cur, d1, &mut rel_ops);
            alpha = mr.add(alpha, 1, &mut rel_ops);
        }
    }

    let mut conv_ops = OpCounter::default();
    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut conv_ops))
        .collect();
    let n_lp = lp_map.len();

    let mut out = Vec::with_capacity(5);

    // 1. Frozen-R1 BFS Spanning-Tree path materialization:
    {
        let mut red_ops = OpCounter::default();
        let rows = build_rows_spanning_tree(&mod_rels, n_fb, n_lp, true, true, &mr, &mut red_ops);
        let nnz: usize = rows.iter().map(|r| r.len()).sum();
        let max_w = rows.iter().map(|r| r.len()).max().unwrap_or(0);
        let mut w_ops = OpCounter::default();
        let mut w_rng = Rng64::new(seed ^ 0x1111_2222);
        let d_hat =
            wiedemann_target_ratio(&rows, n_fb + 2, n_fb, n_fb + 1, &mr, &mut w_rng, &mut w_ops)?;
        let mut v_ops = OpCounter::default();
        let verified = curve.scalar_mul(d1, d_hat, &mut v_ops) == *d2;
        out.push(DcapSweepPoint {
            mode_label: "Frozen-R1-SpanningTree",
            d_cap: None,
            initial_2core_lps: n_lp,
            final_active_lps: 0,
            active_cols: n_fb + 2,
            active_rows: rows.len(),
            total_nnz: nnz,
            max_row_weight: max_w,
            graph_reduction_fpm: red_ops.fpm(),
            wiedemann_fpm: w_ops.fpm(),
            total_la_fpm: (red_ops + w_ops).fpm(),
            d_hat,
            verified,
        });
    }

    // 2. Bounded-degree 2-core sweep across D_cap in {0, 2, 3, 4}:
    for &(label, d_cap) in &[
        ("Raw-2Core-Dcap0", 0usize),
        ("Bounded-2Core-Dcap2", 2usize),
        ("Bounded-2Core-Dcap3", 3usize),
        ("Bounded-2Core-Dcap4", 4usize),
    ] {
        let mut red_ops = OpCounter::default();
        let core = build_bounded_2core(&mod_rels, n_fb, n_lp, true, true, d_cap, &mr, &mut red_ops);
        let mut w_ops = OpCounter::default();
        let mut w_rng = Rng64::new(seed ^ 0x1111_2222 ^ (d_cap as u64 * 0x9E37));
        let d_hat = wiedemann_target_ratio(
            &core.rows,
            core.total_cols,
            n_fb,
            n_fb + 1,
            &mr,
            &mut w_rng,
            &mut w_ops,
        )?;
        let mut v_ops = OpCounter::default();
        let verified = curve.scalar_mul(d1, d_hat, &mut v_ops) == *d2;
        out.push(DcapSweepPoint {
            mode_label: label,
            d_cap: Some(d_cap),
            initial_2core_lps: core.initial_2core_lps,
            final_active_lps: core.final_active_lps,
            active_cols: core.total_cols,
            active_rows: core.final_rows,
            total_nnz: core.total_nnz,
            max_row_weight: core.max_row_weight,
            graph_reduction_fpm: red_ops.fpm(),
            wiedemann_fpm: w_ops.fpm(),
            total_la_fpm: (red_ops + w_ops).fpm(),
            d_hat,
            verified,
        });
    }

    Some(out)
}
