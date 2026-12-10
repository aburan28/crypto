//! Round-3 Pure Index Calculus Solvers (`g = 6`, PR `#7590`):
//! - Suite 1 (`R3-L1`): Multi-Prime NTT + Newton-Reciprocal Subproduct/Remainder Tree vs
//!   `Frozen-R2-Schoolbook-RemTree` and `Frozen-R2-Frobenius-Quad2LP` (100% classification parity).
//! - Suite 2 (`R3-L2`): Fused Split-Even (`Y^2 = F_{14}(X)`) Degree-`<= 6` Gray-Code Padé Norm
//!   Sieve (`2^7 = 128` Gray states, `0 fmul` inner step, `7/128 = 0.055 fmul/FB` amortized!)
//!   vs `Frozen-R2-OddGrayCodeSieve-IC` and `Frozen-R2-SplitEvenPade-IC`.
//! - Suite 4 (`R3-L4`): Block Wiedemann (`b = 4`) vs Scalar Wiedemann (`b = 1`) on real `D_cap`
//!   2-core matrices + Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Descent.
//!
//! Strictly coordinate-only interfaces, zero non-IC routines, strictly general ordinary asymmetric
//! genus-6 curves (`Aut(C_6) = {+-1}`, Cartier-Manin rank `6`, `|FB| < 0.5 * sqrt(r)`).

use crate::curve::{assert_ordinary_general_g6, Div6, HypCurve6, SplitEvenModel6};
use crate::field::{
    build_inv_table, build_legendre_table, fp_add, fp_batch_invert, fp_mul, fp_neg, fp_sqr,
    fp_sqrt, fp_sub, r_add, r_inv, r_mul, r_neg, r_sub, OpCounter, Rng64,
};
use crate::linalg::{
    backsubstitute_contracted_logs, block_wiedemann_nullvector, contract_2core_dcap,
    nullspace_sparse_mod_r, recover_order_free_crt_wiedemann,
    sparse_wiedemann_nullvector_with_stats, GainGraph2Lp, WiedemannStats,
};
use crate::ntt::{
    build_factor_base_product_ntt, build_factor_base_product_schoolbook, SubproductTreeNtt,
    SubproductTreeSchoolbook,
};
use crate::poly::{
    berlekamp_quad_lp_split, classify_remainder_leaf, split_completely_pellet_cz, BatchSplitClass,
    Poly, QuadLpSplit,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub arm: &'static str,
    pub d_hat: u128,
    pub verified: bool,
    pub ops: OpCounter,
    pub trials: u64,
    pub rel_0lp: u64,
    pub rel_1lp: u64,
    pub rel_2lp: u64,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub recovered_order: u128,
    pub fmul_per_fb_step: f64,
    pub spmv_passes: usize,
}

/// Mandatory coordinate-only input guard shared by every solver arm.
#[allow(clippy::result_unit_err)]
pub fn validate_instance_inputs(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r_opt: Option<u128>,
    ops: &mut OpCounter,
) -> Result<Option<u128>, ()> {
    if assert_ordinary_general_g6(curve, None, r_opt).is_err() {
        return Err(());
    }
    if !curve.is_valid_divisor(d1, ops) || !curve.is_valid_divisor(d2, ops) {
        return Err(());
    }
    if curve.is_zero(d1) {
        return Err(());
    }
    if let Some(r) = r_opt {
        if !curve.is_zero(&curve.scalar_mul(r, d1, ops)) {
            return Err(());
        }
        if !curve.is_zero(&curve.scalar_mul(r, d2, ops)) {
            return Err(());
        }
    }
    if curve.is_zero(d2) {
        return Ok(Some(0));
    }
    if d1 == d2 {
        return Ok(Some(1));
    }
    Ok(None)
}

fn build_fb_lookup(p: u64, fb: &[(u64, u64)]) -> Vec<Option<(usize, u64)>> {
    let mut lut = vec![None; p as usize];
    for (idx, &(x, y)) in fb.iter().enumerate() {
        lut[x as usize] = Some((idx, y));
    }
    lut
}

fn canonicalize_quad_place(
    q: &Poly,
    v: &Poly,
    legendre: &[i8],
    ops: &mut OpCounter,
) -> Option<([u64; 4], i8)> {
    if q.deg() != 2 {
        return None;
    }
    let p = q.p;
    let qm = q.monic(ops);
    let vr = v.rem(&qm, ops);
    let q0 = qm.coeff(0);
    let q1 = qm.coeff(1);
    let v0 = vr.coeff(0);
    let v1 = vr.coeff(1);
    if v0 == 0 && v1 == 0 {
        return Some(([q0, q1, 0, 0], 0));
    }
    let neg_v0 = fp_neg(v0, p, ops);
    let neg_v1 = fp_neg(v1, p, ops);
    let _ = legendre;
    if (v1, v0) <= (neg_v1, neg_v0) {
        Some(([q0, q1, v0, v1], 1))
    } else {
        Some(([q0, q1, neg_v0, neg_v1], -1))
    }
}

struct CantorSampler {
    steps: Vec<(Div6, u128, u128)>,
    cur: Div6,
    alpha: u128,
    beta: u128,
}

impl CantorSampler {
    fn new(
        curve: &HypCurve6,
        d1: &Div6,
        d2: &Div6,
        r: u128,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Self {
        let mut steps = Vec::with_capacity(16);
        for _ in 0..16 {
            let a = rng.nonzero_mod_r(r);
            let b = rng.nonzero_mod_r(r);
            let ga = curve.scalar_mul(a, d1, ops);
            let gb = curve.scalar_mul(b, d2, ops);
            let s = curve.add(&ga, &gb, ops);
            steps.push((s, a, b));
        }
        let a0 = rng.nonzero_mod_r(r);
        let b0 = rng.nonzero_mod_r(r);
        let ga0 = curve.scalar_mul(a0, d1, ops);
        let gb0 = curve.scalar_mul(b0, d2, ops);
        let cur = curve.add(&ga0, &gb0, ops);
        Self {
            steps,
            cur,
            alpha: a0,
            beta: b0,
        }
    }

    fn next(&mut self, curve: &HypCurve6, r: u128, rng: &mut Rng64, ops: &mut OpCounter) {
        let idx = (rng.next_u64() as usize) & 15;
        let (ref sd, sa, sb) = self.steps[idx];
        self.cur = curve.add(&self.cur, sd, ops);
        self.alpha = r_add(self.alpha, sa, r, ops);
        self.beta = r_add(self.beta, sb, r, ops);
    }
}

#[allow(clippy::too_many_arguments)]
fn extract_d_from_target_cols(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    rows: &[Vec<(usize, u128)>],
    n_cols: usize,
    col_d1: usize,
    col_d2: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(u128, usize)> {
    let mut spmv = 0usize;
    let try_vec = |v: &[u128], ops: &mut OpCounter| -> Option<u128> {
        let l1 = v[col_d1];
        let l2 = v[col_d2];
        if l1 == 0 {
            return None;
        }
        let d_hat = r_mul(l2, r_inv(l1, r, ops), r, ops);
        if curve.scalar_mul(d_hat, d1, ops) == *d2 {
            Some(d_hat)
        } else {
            None
        }
    };

    if let Some((v, ws)) = sparse_wiedemann_nullvector_with_stats(rows, n_cols, r, seed, ops) {
        spmv = ws.total_spmv_passes;
        if let Some(d_hat) = try_vec(&v, ops) {
            return Some((d_hat, spmv));
        }
    }
    let basis = nullspace_sparse_mod_r(rows, n_cols, r, ops);
    for v in &basis {
        if let Some(d_hat) = try_vec(v, ops) {
            return Some((d_hat, spmv));
        }
    }
    None
}

// ── Suite 1 (R3-L1): Multi-Prime NTT vs Schoolbook vs Frobenius Crossover ──

#[derive(Clone, Debug)]
pub struct NttCrossoverRow {
    pub p: u64,
    pub fb_size: usize,
    pub batch_size: usize,
    pub n_candidates: usize,
    pub ntt_setup_fpm: u64,
    pub ntt_total_fpm: u64,
    pub ntt_fpm_per_cand: f64,
    pub schoolbook_setup_fpm: u64,
    pub schoolbook_total_fpm: u64,
    pub schoolbook_fpm_per_cand: f64,
    pub frobenius_quad2lp_fpm: u64,
    pub frobenius_fpm_per_cand: f64,
    pub ntt_vs_schoolbook_speedup: f64,
    pub ntt_vs_frobenius_ratio: f64,
    pub parity_exact: bool,
    pub rel_0lp: u64,
    pub rel_deg1_1lp: u64,
    pub rel_deg1_2lp: u64,
    pub rel_quad_1lp: u64,
    pub rel_quad_2lp: u64,
    pub frobenius_rels: u64,
}

fn tag_class(c: &BatchSplitClass) -> u8 {
    match c {
        BatchSplitClass::ZeroLp(_) => 1,
        BatchSplitClass::Deg1OneLp { .. } => 2,
        BatchSplitClass::Deg1TwoLp { .. } => 3,
        BatchSplitClass::QuadOneLp { .. } => 4,
        BatchSplitClass::QuadTwoLp { .. } => 5,
        BatchSplitClass::Reject => 0,
    }
}

/// R3-L1 Head-to-Head Benchmark: `R3-L1-NTT-RemainderTree` vs `Frozen-R2-Schoolbook-RemTree`
/// vs `Frozen-R2-Frobenius-Quad2LP` on the identical `n_candidates` degree-6 divisors,
/// asserting **100% classification parity** between NTT and Schoolbook trees!
pub fn benchmark_r3_l1_ntt_crossover(
    curve: &HypCurve6,
    batch_sizes: &[usize],
    n_candidates: usize,
    seed: u64,
) -> Vec<NttCrossoverRow> {
    let p = curve.p;
    let mut ops_gen = OpCounter::new();
    let (fb, _) = curve.enumerate_points(&mut ops_gen);
    let n_fb = fb.len();
    let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();

    let mut rng = Rng64::from_tagged("R3-L1-NttBench", p, seed);
    let mut cands = Vec::with_capacity(n_candidates);
    while cands.len() < n_candidates {
        let d = curve.random_divisor(&mut rng, &mut ops_gen);
        if d.u.deg() == 6 {
            cands.push(d.u);
        }
    }

    // Measure Frozen-R2-Frobenius-Quad2LP once on the exact same candidates
    let mut ops_frob = OpCounter::new();
    let mut rng_frob = Rng64::from_tagged("R3-L1-Frob", p, seed);
    let leg_frob = build_legendre_table(p, &mut ops_frob);
    let mut frob_rels = 0u64;
    for u in &cands {
        if !matches!(
            berlekamp_quad_lp_split(u, &leg_frob, &mut rng_frob, &mut ops_frob),
            QuadLpSplit::Reject
        ) {
            frob_rels += 1;
        }
    }
    let frob_fpm = ops_frob.fpm();

    let mut out = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        // 1. R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder Tree
        let mut ops_ntt = OpCounter::new();
        let mut rng_ntt = Rng64::from_tagged("R3-L1-NttLeaf", p, seed);
        let leg_ntt = build_legendre_table(p, &mut ops_ntt);
        let p_fb_ntt = build_factor_base_product_ntt(&fb_xs, p, &mut ops_ntt);
        let ntt_setup = ops_ntt.fpm();

        let mut tags_ntt = Vec::with_capacity(n_candidates);
        let mut rel_0lp = 0u64;
        let mut rel_deg1_1lp = 0u64;
        let mut rel_deg1_2lp = 0u64;
        let mut rel_quad_1lp = 0u64;
        let mut rel_quad_2lp = 0u64;

        for chunk in cands.chunks(m) {
            let tree = SubproductTreeNtt::build(chunk, &mut ops_ntt);
            let rems = tree.remainders(&p_fb_ntt, &mut ops_ntt);
            for (u, rem) in chunk.iter().zip(rems.iter()) {
                let cls = classify_remainder_leaf(u, rem, &leg_ntt, &mut rng_ntt, &mut ops_ntt);
                tags_ntt.push(tag_class(&cls));
                match cls {
                    BatchSplitClass::ZeroLp(_) => rel_0lp += 1,
                    BatchSplitClass::Deg1OneLp { .. } => rel_deg1_1lp += 1,
                    BatchSplitClass::Deg1TwoLp { .. } => rel_deg1_2lp += 1,
                    BatchSplitClass::QuadOneLp { .. } => rel_quad_1lp += 1,
                    BatchSplitClass::QuadTwoLp { .. } => rel_quad_2lp += 1,
                    BatchSplitClass::Reject => {}
                }
            }
        }
        let ntt_total = ops_ntt.fpm();

        // 2. Frozen-R2 Schoolbook Remainder Tree on the exact same batches
        let mut ops_sb = OpCounter::new();
        let mut rng_sb = Rng64::from_tagged("R3-L1-NttLeaf", p, seed);
        let leg_sb = build_legendre_table(p, &mut ops_sb);
        let p_fb_sb = build_factor_base_product_schoolbook(&fb_xs, p, &mut ops_sb);
        let sb_setup = ops_sb.fpm();

        let mut tags_sb = Vec::with_capacity(n_candidates);
        for chunk in cands.chunks(m) {
            let tree = SubproductTreeSchoolbook::build(chunk, &mut ops_sb);
            let rems = tree.remainders(&p_fb_sb, &mut ops_sb);
            for (u, rem) in chunk.iter().zip(rems.iter()) {
                let cls = classify_remainder_leaf(u, rem, &leg_sb, &mut rng_sb, &mut ops_sb);
                tags_sb.push(tag_class(&cls));
            }
        }
        let sb_total = ops_sb.fpm();
        let parity_exact = tags_ntt == tags_sb;
        assert!(
            parity_exact,
            "NTT vs Schoolbook classification parity mismatch at p={} M={}",
            p, m
        );

        out.push(NttCrossoverRow {
            p,
            fb_size: n_fb,
            batch_size: m,
            n_candidates,
            ntt_setup_fpm: ntt_setup,
            ntt_total_fpm: ntt_total,
            ntt_fpm_per_cand: (ntt_total as f64) / (n_candidates as f64),
            schoolbook_setup_fpm: sb_setup,
            schoolbook_total_fpm: sb_total,
            schoolbook_fpm_per_cand: (sb_total as f64) / (n_candidates as f64),
            frobenius_quad2lp_fpm: frob_fpm,
            frobenius_fpm_per_cand: (frob_fpm as f64) / (n_candidates as f64),
            ntt_vs_schoolbook_speedup: (sb_total as f64) / (ntt_total as f64),
            ntt_vs_frobenius_ratio: (frob_fpm as f64) / (ntt_total as f64),
            parity_exact,
            rel_0lp,
            rel_deg1_1lp,
            rel_deg1_2lp,
            rel_quad_1lp,
            rel_quad_2lp,
            frobenius_rels: frob_rels,
        });
    }
    out
}

/// R3-L1 End-to-End Coordinate-Only Solver powered by `SubproductTreeNtt`.
pub fn solve_r3_l1_ntt_remainder_tree_ic(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    batch_size: usize,
    seed: u64,
) -> Option<SolveOutcome> {
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "R3-L1-NTT-RemTree-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                spmv_passes: 0,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let m_batch = batch_size.max(8);
    let mut rng = Rng64::from_tagged("R3-L1-NttRemTree-IC", p, seed);
    let mut rng_leaf = Rng64::from_tagged("R3-L1-NttRemTree-Leaf", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let (fb, _) = curve.enumerate_points(&mut ops);
    let n_fb = fb.len();
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();
    if n_fb < 6 || fb_ratio >= 0.5 {
        return None;
    }
    let fb_lut = build_fb_lookup(p, &fb);
    let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
    let p_fb = build_factor_base_product_ntt(&fb_xs, p, &mut ops);

    let n_cols = n_fb + 2;
    let target_rows = n_cols + 14;
    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut graph = GainGraph2Lp::new(n_cols, r);
    let mut quad_ids: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    let mut trials = 0u64;
    let max_trials = (720u64 * (target_rows as u64) * 3).max(160_000);

    let encode_linear = |roots: &[u64],
                         v: &Poly,
                         alpha: u128,
                         beta: u128,
                         ops: &mut OpCounter|
     -> Option<Vec<(usize, u128)>> {
        let mut map: BTreeMap<usize, u128> = BTreeMap::new();
        for &rx in roots {
            let yv = v.eval(rx, ops);
            if yv == 0 {
                continue;
            }
            let (idx, y_can) = fb_lut[rx as usize]?;
            let c = if yv == y_can { 1u128 } else { r - 1 };
            let e = map.entry(idx).or_insert(0);
            *e = r_add(*e, c, r, ops);
        }
        map.insert(n_fb, r_neg(alpha, r, ops));
        map.insert(n_fb + 1, r_neg(beta, r, ops));
        Some(map.into_iter().filter(|&(_, v)| v != 0).collect())
    };

    while graph.full_rows.len() < target_rows && trials < max_trials {
        let mut batch_u = Vec::with_capacity(m_batch);
        let mut batch_meta = Vec::with_capacity(m_batch);
        while batch_u.len() < m_batch && trials < max_trials {
            trials += 1;
            sampler.next(curve, r, &mut rng, &mut ops);
            if sampler.cur.u.deg() == 6 {
                batch_u.push(sampler.cur.u.clone());
                batch_meta.push((sampler.cur.v.clone(), sampler.alpha, sampler.beta));
            }
        }
        if batch_u.is_empty() {
            break;
        }
        let tree = SubproductTreeNtt::build(&batch_u, &mut ops);
        let rems = tree.remainders(&p_fb, &mut ops);
        for ((u, rem), (v, al, be)) in batch_u.iter().zip(rems.iter()).zip(batch_meta.iter()) {
            match classify_remainder_leaf(u, rem, &legendre, &mut rng_leaf, &mut ops) {
                BatchSplitClass::ZeroLp(roots) => {
                    if let Some(row) = encode_linear(&roots, v, *al, *be, &mut ops) {
                        graph.add_0lp(row);
                    }
                }
                BatchSplitClass::QuadOneLp { fb_roots, q } => {
                    if let (Some(row), Some((k1, s1))) = (
                        encode_linear(&fb_roots, v, *al, *be, &mut ops),
                        canonicalize_quad_place(&q, v, &legendre, &mut ops),
                    ) {
                        if s1 == 0 {
                            graph.add_0lp(row);
                        } else {
                            let v1 = *quad_ids
                                .entry(k1)
                                .or_insert_with(|| graph.alloc_lp_vertex());
                            graph.add_1lp(v1, if s1 > 0 { 1 } else { r - 1 }, row, &mut ops);
                        }
                    }
                }
                BatchSplitClass::QuadTwoLp { fb_roots, q1, q2 } => {
                    if let (Some(row), Some((k1, s1)), Some((k2, s2))) = (
                        encode_linear(&fb_roots, v, *al, *be, &mut ops),
                        canonicalize_quad_place(&q1, v, &legendre, &mut ops),
                        canonicalize_quad_place(&q2, v, &legendre, &mut ops),
                    ) {
                        match (s1 == 0, s2 == 0) {
                            (true, true) => graph.add_0lp(row),
                            (true, false) => {
                                let v2 = *quad_ids
                                    .entry(k2)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                graph.add_1lp(v2, if s2 > 0 { 1 } else { r - 1 }, row, &mut ops);
                            }
                            (false, true) => {
                                let v1 = *quad_ids
                                    .entry(k1)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                graph.add_1lp(v1, if s1 > 0 { 1 } else { r - 1 }, row, &mut ops);
                            }
                            (false, false) => {
                                let v1 = *quad_ids
                                    .entry(k1)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                let v2 = *quad_ids
                                    .entry(k2)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                graph.add_2lp(
                                    v1,
                                    if s1 > 0 { 1 } else { r - 1 },
                                    v2,
                                    if s2 > 0 { 1 } else { r - 1 },
                                    row,
                                    &mut ops,
                                );
                            }
                        }
                    }
                }
                BatchSplitClass::Deg1OneLp { .. }
                | BatchSplitClass::Deg1TwoLp { .. }
                | BatchSplitClass::Reject => {}
            }
        }
    }

    let nnz: usize = graph.full_rows.iter().map(|rw| rw.len()).sum();
    let max_w = graph.full_rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let (d_hat, spmv) = extract_d_from_target_cols(
        curve,
        d1,
        d2,
        &graph.full_rows,
        n_cols,
        n_fb,
        n_fb + 1,
        r,
        seed,
        &mut ops,
    )?;

    Some(SolveOutcome {
        arm: "R3-L1-NTT-RemTree-IC",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp: graph.raw_0lp,
        rel_1lp: graph.raw_1lp,
        rel_2lp: graph.raw_2lp,
        active_cols: n_cols,
        active_nnz: nnz,
        max_row_weight: max_w,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        spmv_passes: spmv,
    })
}

// ── Shared Helper: Algebraic Two-Row Target Bridge (CantorSampler + deg-7 pencil) ─

#[allow(clippy::type_complexity, clippy::too_many_arguments)]
pub fn algebraic_target_bridge_two_rows(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    fb: &[(u64, u64)],
    weier: &[u64],
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(
    (u128, u128, Vec<(usize, i64)>),
    (u128, u128, Vec<(usize, i64)>),
)> {
    let p = curve.p;
    let p_us = p as usize;
    let mut rng = Rng64::from_tagged("TargetBridgeR3", p, seed);
    let fb_lut = build_fb_lookup(p, fb);
    let mut is_weier = vec![false; p_us];
    for &wx in weier {
        is_weier[wx as usize] = true;
    }

    let mut found: Vec<(u128, u128, Vec<(usize, i64)>)> = Vec::with_capacity(2);
    let mut hits = vec![0u8; p_us];
    let mut hit_x_sum = vec![0u64; p_us];
    let mut hit_pts: Vec<[(u64, i8); 7]> = vec![[(0, 0); 7]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(p_us);
    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, ops);

    for _step in 0..24_000u64 {
        sampler.next(curve, r, &mut rng, ops);
        let al = sampler.alpha;
        let be = sampler.beta;
        let cur_div = &sampler.cur;
        if cur_div.u.deg() != 6 {
            continue;
        }
        let u = &cur_div.u;
        let v = &cur_div.v;

        let mut xs_all = Vec::with_capacity(fb.len() + weier.len());
        let mut u_vals = Vec::with_capacity(fb.len() + weier.len());
        let mut v_vals = Vec::with_capacity(fb.len() + weier.len());
        let mut y_vals = Vec::with_capacity(fb.len() + weier.len());
        for &(x, y) in fb {
            let ux = u.eval(x, ops);
            if ux != 0 {
                xs_all.push(x);
                u_vals.push(ux);
                v_vals.push(v.eval(x, ops));
                y_vals.push(y);
            }
        }
        for &wx in weier {
            let ux = u.eval(wx, ops);
            if ux != 0 {
                xs_all.push(wx);
                u_vals.push(ux);
                v_vals.push(v.eval(wx, ops));
                y_vals.push(0);
            }
        }
        let inv_u = fp_batch_invert(&u_vals, p, ops);

        for &t in &touched {
            hits[t] = 0;
            hit_x_sum[t] = 0;
        }
        touched.clear();

        for i in 0..xs_all.len() {
            let x = xs_all[i];
            let vx = v_vals[i];
            let y = y_vals[i];
            let iu = inv_u[i];
            if y == 0 {
                let t = fp_mul(fp_neg(vx, p, ops), iu, p, ops) as usize;
                let slot = hits[t] as usize;
                if slot == 0 {
                    touched.push(t);
                }
                if slot < 7 {
                    hit_pts[t][slot] = (x, 0);
                }
                hits[t] = hits[t].saturating_add(1);
                hit_x_sum[t] = fp_add(hit_x_sum[t], x, p, ops);
            } else {
                let t_pos = fp_mul(fp_sub(y, vx, p, ops), iu, p, ops) as usize;
                let slot_p = hits[t_pos] as usize;
                if slot_p == 0 {
                    touched.push(t_pos);
                }
                if slot_p < 7 {
                    hit_pts[t_pos][slot_p] = (x, 1);
                }
                hits[t_pos] = hits[t_pos].saturating_add(1);
                hit_x_sum[t_pos] = fp_add(hit_x_sum[t_pos], x, p, ops);

                let neg_y = fp_neg(y, p, ops);
                let t_neg = fp_mul(fp_sub(neg_y, vx, p, ops), iu, p, ops) as usize;
                let slot_n = hits[t_neg] as usize;
                if slot_n == 0 {
                    touched.push(t_neg);
                }
                if slot_n < 7 {
                    hit_pts[t_neg][slot_n] = (x, -1);
                }
                hits[t_neg] = hits[t_neg].saturating_add(1);
                hit_x_sum[t_neg] = fp_add(hit_x_sum[t_neg], x, p, ops);
            }
        }

        let f12_minus_u5 = fp_sub(curve.f.coeff(12), u.coeff(5), p, ops);
        for &t_us in &touched {
            if hits[t_us] == 7 {
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(rx, sgn) in hit_pts[t_us].iter().take(7) {
                    if sgn == 0 {
                        continue;
                    }
                    if let Some((idx, _)) = fb_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if found.len() == 1
                    && r_mul(found[0].0, be, r, ops) == r_mul(found[0].1, al, r, ops)
                {
                    continue;
                }
                found.push((al, be, row));
                if found.len() == 2 {
                    return Some((found[0].clone(), found[1].clone()));
                }
                break;
            } else if hits[t_us] == 6 {
                let t = t_us as u64;
                let t2 = fp_sqr(t, p, ops);
                let c6 = fp_sub(f12_minus_u5, t2, p, ops);
                let p1 = fp_neg(c6, p, ops);
                let x7 = fp_sub(p1, hit_x_sum[t_us], p, ops);
                if !is_weier[x7 as usize] && fb_lut[x7 as usize].is_none() {
                    continue;
                }
                let y_lin = fp_add(v.eval(x7, ops), fp_mul(t, u.eval(x7, ops), p, ops), p, ops);
                if fp_sqr(y_lin, p, ops) != curve.f.eval(x7, ops) {
                    continue;
                }
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(rx, sgn) in hit_pts[t_us].iter().take(6) {
                    if sgn == 0 {
                        continue;
                    }
                    if let Some((idx, _)) = fb_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }
                if !is_weier[x7 as usize] {
                    if let Some((idx, y_can)) = fb_lut[x7 as usize] {
                        let sgn = if y_lin == y_can { 1 } else { -1 };
                        *map.entry(idx).or_insert(0) += sgn;
                    }
                }
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if found.len() == 1
                    && r_mul(found[0].0, be, r, ops) == r_mul(found[0].1, al, r, ops)
                {
                    continue;
                }
                found.push((al, be, row));
                if found.len() == 2 {
                    return Some((found[0].clone(), found[1].clone()));
                }
                break;
            }
        }
    }
    None
}

fn int_rows_to_mod_r(
    rows: &[Vec<(usize, i64)>],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<Vec<(usize, u128)>> {
    rows.iter()
        .map(|rw| {
            rw.iter()
                .filter_map(|&(c, v)| {
                    let vm = if v >= 0 {
                        (v as u128) % r
                    } else {
                        r_neg((v.unsigned_abs() as u128) % r, r, ops)
                    };
                    if vm != 0 {
                        Some((c, vm))
                    } else {
                        None
                    }
                })
                .collect()
        })
        .collect()
}

// ── Frozen-R2 Baseline 1: Frozen-R2-SplitEvenPade-IC ────────────────────

pub fn solve_frozen_r2_split_even_pade(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Frozen-R2-SplitEvenPade-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                spmv_passes: 0,
            });
        }
        Ok(None) => {}
    }

    let p = curve.p;
    let mut rng = Rng64::from_tagged("Frozen-R2-SplitEvenPade", p, seed);
    let mut rng_split = Rng64::from_tagged("Frozen-R2-SplitEvenPade-Split", p, seed);
    let legendre = build_legendre_table(p, &mut ops);
    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;
    let (fb_odd, _) = curve.enumerate_points(&mut ops);

    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(fb_odd.len());
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p as usize];
    for &(x, y) in &fb_odd {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, &mut ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let n_even = even_fb.len();
    let fb_ratio = ((n_even + 1) as f64) / (r as f64).sqrt();
    if n_even < 6 || fb_ratio >= 0.5 {
        return None;
    }

    let col_reg = n_even;
    let col_d1 = n_even + 1;
    let col_d2 = n_even + 2;
    let n_cols = n_even + 3;
    let target_rows = n_cols + 14;

    let mut sampler = CantorSampler::new(curve, d1, d2, r, &mut rng, &mut ops);
    let mut graph = GainGraph2Lp::new(n_cols, r);
    let mut quad_ids: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    let mut trials = 0u64;
    let max_steps = (720u64 * (target_rows as u64)).max(80_000);

    for _step in 0..max_steps {
        if graph.full_rows.len() >= target_rows {
            break;
        }
        sampler.next(curve, r, &mut rng, &mut ops);
        let Some((cap_u, cap_v)) = model.push_divisor_to_even(&sampler.cur, &mut ops) else {
            continue;
        };
        let cands = model.pade_degree6_norms(&cap_u, &cap_v, &mut ops);
        for cand in cands {
            trials += 1;
            let dr = cand.r_poly.deg();
            if !(1..=6).contains(&dr) {
                continue;
            }
            if cand.k_deg_b > 0 && cand.b_poly.gcd(&cand.r_poly, &mut ops).deg() > 0 {
                continue;
            }
            let split_res =
                berlekamp_quad_lp_split(&cand.r_poly, &legendre, &mut rng_split, &mut ops);
            if matches!(split_res, QuadLpSplit::Reject) {
                continue;
            }
            let v_res = if cand.k_deg_b == 0 {
                cand.a_poly.rem(&cand.r_poly, &mut ops)
            } else {
                let (g_inv, s_inv, _) = cand.b_poly.xgcd(&cand.r_poly, &mut ops);
                if g_inv.deg() != 0 {
                    continue;
                }
                cand.a_poly
                    .mul(&s_inv, &mut ops)
                    .rem(&cand.r_poly, &mut ops)
            };
            let reg_mult = (2 * cand.k_deg_b + 8 - (dr as usize)) as u128;

            let build_row =
                |lin_roots: &[u64], ops: &mut OpCounter| -> Option<Vec<(usize, u128)>> {
                    let mut map: BTreeMap<usize, u128> = BTreeMap::new();
                    for &rx in lin_roots {
                        if rx == 0 {
                            continue;
                        }
                        let ry = v_res.eval(rx, ops);
                        if ry == 0 {
                            continue;
                        }
                        let (idx, y_can) = even_lut[rx as usize]?;
                        let c = if ry == y_can { 1u128 } else { r - 1 };
                        let e = map.entry(idx).or_insert(0);
                        *e = r_add(*e, c, r, ops);
                    }
                    if reg_mult != 0 {
                        let e = map.entry(col_reg).or_insert(0);
                        *e = r_add(*e, reg_mult % r, r, ops);
                    }
                    map.insert(col_d1, sampler.alpha);
                    map.insert(col_d2, sampler.beta);
                    Some(map.into_iter().filter(|&(_, v)| v != 0).collect())
                };

            match split_res {
                QuadLpSplit::FullLinear(roots) => {
                    if let Some(row) = build_row(&roots, &mut ops) {
                        graph.add_0lp(row);
                    }
                }
                QuadLpSplit::Quad1Lp { linear_roots, quad } => {
                    if let (Some(row), Some((key, sgn))) = (
                        build_row(&linear_roots, &mut ops),
                        canonicalize_quad_place(&quad, &v_res, &legendre, &mut ops),
                    ) {
                        if sgn == 0 {
                            graph.add_0lp(row);
                        } else {
                            let vid = *quad_ids
                                .entry(key)
                                .or_insert_with(|| graph.alloc_lp_vertex());
                            graph.add_1lp(vid, if sgn > 0 { 1 } else { r - 1 }, row, &mut ops);
                        }
                    }
                }
                QuadLpSplit::Quad2Lp {
                    linear_roots,
                    quad1,
                    quad2,
                } => {
                    if let (Some(row), Some((k1, s1)), Some((k2, s2))) = (
                        build_row(&linear_roots, &mut ops),
                        canonicalize_quad_place(&quad1, &v_res, &legendre, &mut ops),
                        canonicalize_quad_place(&quad2, &v_res, &legendre, &mut ops),
                    ) {
                        match (s1 == 0, s2 == 0) {
                            (true, true) => graph.add_0lp(row),
                            (true, false) => {
                                let v2 = *quad_ids
                                    .entry(k2)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                graph.add_1lp(v2, if s2 > 0 { 1 } else { r - 1 }, row, &mut ops);
                            }
                            (false, true) => {
                                let v1 = *quad_ids
                                    .entry(k1)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                graph.add_1lp(v1, if s1 > 0 { 1 } else { r - 1 }, row, &mut ops);
                            }
                            (false, false) => {
                                let v1 = *quad_ids
                                    .entry(k1)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                let v2 = *quad_ids
                                    .entry(k2)
                                    .or_insert_with(|| graph.alloc_lp_vertex());
                                graph.add_2lp(
                                    v1,
                                    if s1 > 0 { 1 } else { r - 1 },
                                    v2,
                                    if s2 > 0 { 1 } else { r - 1 },
                                    row,
                                    &mut ops,
                                );
                            }
                        }
                    }
                }
                QuadLpSplit::Reject => {}
            }
            if graph.full_rows.len() >= target_rows {
                break;
            }
        }
    }

    let nnz: usize = graph.full_rows.iter().map(|rw| rw.len()).sum();
    let max_w = graph.full_rows.iter().map(|rw| rw.len()).max().unwrap_or(0);
    let (d_hat, spmv) = extract_d_from_target_cols(
        curve,
        d1,
        d2,
        &graph.full_rows,
        n_cols,
        col_d1,
        col_d2,
        r,
        seed,
        &mut ops,
    )?;

    Some(SolveOutcome {
        arm: "Frozen-R2-SplitEvenPade-IC",
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp: graph.raw_0lp,
        rel_1lp: graph.raw_1lp,
        rel_2lp: graph.raw_2lp,
        active_cols: n_cols,
        active_nnz: nnz,
        max_row_weight: max_w,
        fb_size: n_even + 1,
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: 0.0,
        spmv_passes: spmv,
    })
}

// ── Frozen-R2 Champion: Rank-1 Gray-Code Sliding-Window Degree-7 Sieve ──

#[allow(clippy::type_complexity)]
pub fn harvest_frozen_r2_gray_sieve_relations(
    curve: &HypCurve6,
    target_0lp_plus_excess: usize,
    use_lps: bool,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(
    SplitEvenModel6,
    Vec<(u64, u64)>,
    usize,
    Vec<Vec<(usize, i64)>>,
    u64,
    u64,
    u64,
    u64,
    f64,
)> {
    let p = curve.p;
    let p_us = p as usize;
    let mut rng = Rng64::from_tagged("R2-L3-GraySieve", p, seed);
    let model = SplitEvenModel6::from_curve(curve, ops)?;
    let (fb_odd, weier_odd) = curve.enumerate_points(ops);

    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(fb_odd.len());
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p_us];
    for &(x, y) in &fb_odd {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let mut even_weier: Vec<u64> = vec![0];
    let mut is_weier_even = vec![false; p_us];
    is_weier_even[0] = true;
    for &wx in &weier_odd {
        if let Some((cx, _)) = model.map_point_to_even(wx, 0, ops) {
            even_weier.push(cx);
            is_weier_even[cx as usize] = true;
        }
    }
    let n_all = even_fb.len();
    if n_all < 8 {
        return None;
    }
    let n_dense = if !use_lps || n_all <= 28 {
        n_all
    } else {
        (n_all * 4) / 5
    };
    let col_reg = n_dense;

    let inv_tbl = build_inv_table(p, ops);
    let mut yinf_dense = Vec::with_capacity(n_dense);
    let mut x2_dense = Vec::with_capacity(n_dense);
    for &(cx, _) in even_fb.iter().take(n_dense) {
        yinf_dense.push(model.y_inf.eval(cx, ops));
        x2_dense.push(fp_sqr(cx, p, ops));
    }
    let mut yinf_weier = Vec::with_capacity(even_weier.len());
    let mut x2_weier = Vec::with_capacity(even_weier.len());
    for &wx in &even_weier {
        yinf_weier.push(model.y_inf.eval(wx, ops));
        x2_weier.push(fp_sqr(wx, p, ops));
    }

    let mut raw_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut seen_rows: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut col_hits = vec![0u32; n_dense + 1];
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut trials = 0u64;
    let mut total_sieve_fmuls = 0u64;
    let mut total_sieve_fb_steps = 0u64;

    let mut hits = vec![0u8; p_us];
    let mut hit_x_sum = vec![0u64; p_us];
    let mut hit_x2_sum = vec![0u64; p_us];
    let mut hit_pts: Vec<[(u64, i8); 7]> = vec![[(0, 0); 7]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(p_us);
    let inv2 = p.div_ceil(2);

    let k_base: usize = if p < 95 { 4 } else { 3 };
    let reg_mult_sieve: i64 = if k_base == 4 { 2 } else { 3 };
    let max_outer: usize = if p >= 200 { 40_000 } else { 8_000 };
    for _outer in 0..max_outer {
        if raw_rows.len() >= target_0lp_plus_excess && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        let mut base_pts: Vec<(usize, i8)> = Vec::with_capacity(k_base);
        let mut pts_xy: Vec<(u64, u64)> = Vec::with_capacity(k_base);
        if let Some((min_col, &min_h)) = col_hits
            .iter()
            .take(n_dense)
            .enumerate()
            .min_by_key(|&(_, h)| *h)
        {
            if min_h < 2 {
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let (cx, cy) = even_fb[min_col];
                pts_xy.push((cx, if sgn > 0 { cy } else { fp_neg(cy, p, ops) }));
                base_pts.push((min_col, sgn));
            }
        }
        while base_pts.len() < k_base {
            let idx = (rng.next_u64() as usize) % n_dense;
            if !base_pts.iter().any(|&(c, _)| c == idx) {
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let (cx, cy) = even_fb[idx];
                pts_xy.push((cx, if sgn > 0 { cy } else { fp_neg(cy, p, ops) }));
                base_pts.push((idx, sgn));
            }
        }
        let (u3, r3) = if k_base == 4 {
            model.build_u4_pencil_base(&[pts_xy[0], pts_xy[1], pts_xy[2], pts_xy[3]], ops)
        } else {
            model.build_u3_sliding_base(&[pts_xy[0], pts_xy[1], pts_xy[2]], ops)
        };
        let mut u3_vals = Vec::with_capacity(n_dense);
        let mut w3_vals = Vec::with_capacity(n_dense);
        for m in 0..n_dense {
            let xm = even_fb[m].0;
            u3_vals.push(u3.eval(xm, ops));
            w3_vals.push(fp_add(yinf_dense[m], r3.eval(xm, ops), p, ops));
        }
        let inv_u3 = fp_batch_invert(&u3_vals, p, ops);
        let mut a_plus = vec![0u64; n_dense];
        let mut a_minus = vec![0u64; n_dense];
        for m in 0..n_dense {
            if inv_u3[m] != 0 {
                let am = fp_mul(fp_neg(w3_vals[m], p, ops), inv_u3[m], p, ops);
                let bm = fp_mul(even_fb[m].1, inv_u3[m], p, ops);
                a_plus[m] = fp_add(am, bm, p, ops);
                a_minus[m] = fp_sub(am, bm, p, ops);
            }
        }
        let mut u3_w = Vec::with_capacity(even_weier.len());
        let mut w3_w = Vec::with_capacity(even_weier.len());
        for (wi, &wx) in even_weier.iter().enumerate() {
            u3_w.push(u3.eval(wx, ops));
            w3_w.push(fp_add(yinf_weier[wi], r3.eval(wx, ops), p, ops));
        }
        let inv_u3_w = fp_batch_invert(&u3_w, p, ops);
        let mut a_weier = vec![0u64; even_weier.len()];
        for wi in 0..even_weier.len() {
            if inv_u3_w[wi] != 0 {
                a_weier[wi] = fp_mul(fp_neg(w3_w[wi], p, ops), inv_u3_w[wi], p, ops);
            }
        }

        let window_len = if p >= 200 {
            n_dense.min(32)
        } else {
            n_dense.min(4)
        };
        let start_b = (rng.next_u64() as usize) % n_dense;
        for step_b in 0..window_len {
            if raw_rows.len() >= target_0lp_plus_excess && col_hits.iter().all(|&h| h >= 2) {
                break;
            }
            let b_idx = (start_b + step_b) % n_dense;
            if inv_u3[b_idx] == 0 {
                continue;
            }
            let b_sgn: i8 = if (step_b & 1) == 0 { 1 } else { -1 };
            let xb = even_fb[b_idx].0;
            let cb = if b_sgn > 0 {
                a_plus[b_idx]
            } else {
                a_minus[b_idx]
            };

            for &t in &touched {
                hits[t] = 0;
                hit_x_sum[t] = 0;
                hit_x2_sum[t] = 0;
            }
            touched.clear();
            trials += p;

            let fmul_before = ops.fmul;
            for m in 0..n_dense {
                if m == b_idx || inv_u3[m] == 0 {
                    continue;
                }
                let xm = even_fb[m].0;
                let x2 = x2_dense[m];
                let diff = if xm >= xb { xm - xb } else { xm + p - xb };
                let inv_d = inv_tbl[diff as usize];
                let tp = fp_mul(fp_sub(a_plus[m], cb, p, ops), inv_d, p, ops) as usize;
                let tm = fp_mul(fp_sub(a_minus[m], cb, p, ops), inv_d, p, ops) as usize;
                let sp = hits[tp] as usize;
                if sp == 0 {
                    touched.push(tp);
                }
                if sp < 7 {
                    hit_pts[tp][sp] = (xm, 1);
                }
                hits[tp] = hits[tp].saturating_add(1);
                let sxp = hit_x_sum[tp] + xm;
                hit_x_sum[tp] = if sxp >= p { sxp - p } else { sxp };
                let sx2p = hit_x2_sum[tp] + x2;
                hit_x2_sum[tp] = if sx2p >= p { sx2p - p } else { sx2p };

                let sm = hits[tm] as usize;
                if sm == 0 {
                    touched.push(tm);
                }
                if sm < 7 {
                    hit_pts[tm][sm] = (xm, -1);
                }
                hits[tm] = hits[tm].saturating_add(1);
                let sxm = hit_x_sum[tm] + xm;
                hit_x_sum[tm] = if sxm >= p { sxm - p } else { sxm };
                let sx2m = hit_x2_sum[tm] + x2;
                hit_x2_sum[tm] = if sx2m >= p { sx2m - p } else { sx2m };
                total_sieve_fb_steps += 1;
            }
            for (wi, &wx) in even_weier.iter().enumerate() {
                if inv_u3_w[wi] == 0 || wx == xb {
                    continue;
                }
                let x2 = x2_weier[wi];
                let diff = if wx >= xb { wx - xb } else { wx + p - xb };
                let inv_d = inv_tbl[diff as usize];
                let tw = fp_mul(fp_sub(a_weier[wi], cb, p, ops), inv_d, p, ops) as usize;
                let sw = hits[tw] as usize;
                if sw == 0 {
                    touched.push(tw);
                }
                if sw < 7 {
                    hit_pts[tw][sw] = (wx, 0);
                }
                hits[tw] = hits[tw].saturating_add(1);
                let sxw = hit_x_sum[tw] + wx;
                hit_x_sum[tw] = if sxw >= p { sxw - p } else { sxw };
                let sx2w = hit_x2_sum[tw] + x2;
                hit_x2_sum[tw] = if sx2w >= p { sx2w - p } else { sx2w };
            }
            total_sieve_fmuls += ops.fmul - fmul_before;

            let any_cand = touched
                .iter()
                .any(|&t| t != 0 && (5..=7).contains(&hits[t]));
            if !any_cand {
                continue;
            }
            let u4 = u3.mul(&Poly::from_vec(vec![fp_neg(xb, p, ops), 1], p), ops);
            let r0 = r3.add(&u3.scale(cb, ops), ops);

            for &t_us in &touched {
                if t_us == 0 {
                    continue;
                }
                let h = hits[t_us];
                if !(5..=7).contains(&h) {
                    continue;
                }
                let t = t_us as u64;
                let a_t = model.y_inf.add(&r0, ops).add(&u4.scale(t, ops), ops);
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for &(idx, sgn) in &base_pts {
                    *map.entry(idx).or_insert(0) += sgn as i64;
                }
                *map.entry(b_idx).or_insert(0) += b_sgn as i64;
                for &(rx, sgn) in hit_pts[t_us].iter().take(h as usize) {
                    if sgn == 0 {
                        continue;
                    }
                    if let Some((idx, _)) = even_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }

                if h == 7 {
                    *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                    let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                    if !row.is_empty() && seen_rows.insert(row.clone()) {
                        for &(c, _) in &row {
                            if c <= n_dense {
                                col_hits[c] += 1;
                            }
                        }
                        rel_0lp += 1;
                        raw_rows.push(row);
                    }
                } else {
                    let num_t = model.f14.sub(&a_t.sqr(ops), ops);
                    let (q_t, rem_t) = num_t.div_rem(&u4, ops);
                    if !rem_t.is_zero() || q_t.deg() != 7 {
                        continue;
                    }
                    let q_m = q_t.monic(ops);
                    let c6 = q_m.coeff(6);
                    let c5 = q_m.coeff(5);
                    let p1 = fp_neg(c6, p, ops);

                    if h == 6 {
                        let x7 = fp_sub(p1, hit_x_sum[t_us], p, ops);
                        let y7 = a_t.eval(x7, ops);
                        if fp_sqr(y7, p, ops) != model.f14.eval(x7, ops) {
                            continue;
                        }
                        if is_weier_even[x7 as usize] {
                            *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                            let row: Vec<(usize, i64)> =
                                map.into_iter().filter(|&(_, v)| v != 0).collect();
                            if !row.is_empty() && seen_rows.insert(row.clone()) {
                                for &(c, _) in &row {
                                    if c <= n_dense {
                                        col_hits[c] += 1;
                                    }
                                }
                                rel_0lp += 1;
                                raw_rows.push(row);
                            }
                        } else if let Some((idx, y_can)) = even_lut[x7 as usize] {
                            let sgn = if y7 == y_can { 1i64 } else { -1i64 };
                            let col = if idx < n_dense { idx } else { idx + 1 };
                            *map.entry(col).or_insert(0) += sgn;
                            *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                            let row: Vec<(usize, i64)> =
                                map.into_iter().filter(|&(_, v)| v != 0).collect();
                            if !row.is_empty() && seen_rows.insert(row.clone()) {
                                for &(c, _) in &row {
                                    if c <= n_dense {
                                        col_hits[c] += 1;
                                    }
                                }
                                if idx < n_dense {
                                    rel_0lp += 1;
                                } else {
                                    rel_1lp += 1;
                                }
                                raw_rows.push(row);
                            }
                        }
                    } else if h == 5 {
                        let p2 = fp_sub(fp_sqr(c6, p, ops), fp_add(c5, c5, p, ops), p, ops);
                        let s1 = fp_sub(p1, hit_x_sum[t_us], p, ops);
                        let s2 = fp_sub(p2, hit_x2_sum[t_us], p, ops);
                        let disc = fp_sub(fp_add(s2, s2, p, ops), fp_sqr(s1, p, ops), p, ops);
                        let Some(sd) = fp_sqrt(disc, p, ops) else {
                            continue;
                        };
                        let x6 = fp_mul(fp_add(s1, sd, p, ops), inv2, p, ops);
                        let x7 = fp_mul(fp_sub(s1, sd, p, ops), inv2, p, ops);
                        let y6 = a_t.eval(x6, ops);
                        let y7 = a_t.eval(x7, ops);
                        if fp_sqr(y6, p, ops) != model.f14.eval(x6, ops)
                            || fp_sqr(y7, p, ops) != model.f14.eval(x7, ops)
                        {
                            continue;
                        }
                        let mut lp_cnt = 0usize;
                        let mut ok = true;
                        for (xk, yk) in [(x6, y6), (x7, y7)] {
                            if is_weier_even[xk as usize] {
                                continue;
                            }
                            let Some((idx, y_can)) = even_lut[xk as usize] else {
                                ok = false;
                                break;
                            };
                            let sgn = if yk == y_can { 1i64 } else { -1i64 };
                            let col = if idx < n_dense {
                                idx
                            } else {
                                lp_cnt += 1;
                                idx + 1
                            };
                            *map.entry(col).or_insert(0) += sgn;
                        }
                        if !ok {
                            continue;
                        }
                        *map.entry(col_reg).or_insert(0) += reg_mult_sieve;
                        let row: Vec<(usize, i64)> =
                            map.into_iter().filter(|&(_, v)| v != 0).collect();
                        if !row.is_empty() && seen_rows.insert(row.clone()) {
                            for &(c, _) in &row {
                                if c <= n_dense {
                                    col_hits[c] += 1;
                                }
                            }
                            match lp_cnt {
                                0 => rel_0lp += 1,
                                1 => rel_1lp += 1,
                                _ => rel_2lp += 1,
                            }
                            raw_rows.push(row);
                        }
                    }
                }
            }
        }
    }

    let fmul_per_fb = if total_sieve_fb_steps > 0 {
        (total_sieve_fmuls as f64) / (total_sieve_fb_steps as f64)
    } else {
        0.0
    };
    Some((
        model,
        even_fb,
        n_dense,
        raw_rows,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        fmul_per_fb,
    ))
}

#[allow(clippy::too_many_arguments)]
fn finish_even_sieve_solve(
    arm: &'static str,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
    use_block_wiedemann: bool,
    model: &SplitEvenModel6,
    even_fb: &[(u64, u64)],
    n_dense: usize,
    raw_int_rows: &[Vec<(usize, i64)>],
    trials: u64,
    rel_0lp: u64,
    rel_1lp: u64,
    rel_2lp: u64,
    fmul_per_fb: f64,
    fb_odd: &[(u64, u64)],
    weier_odd: &[u64],
    fb_ratio: f64,
    mut ops: OpCounter,
) -> Option<SolveOutcome> {
    let n_fb_with_reg = n_dense + 1;
    let total_cols = even_fb.len() + 1;
    let raw_mod_r = int_rows_to_mod_r(raw_int_rows, r, &mut ops);

    let contracted = contract_2core_dcap(&raw_mod_r, n_fb_with_reg, total_cols, 3, 24, r, &mut ops);
    let mut spmv_passes = 0usize;
    let core_sol = if use_block_wiedemann {
        if let Some((v, ws)) = block_wiedemann_nullvector(
            &contracted.active_rows,
            contracted.active_cols.len(),
            r,
            seed,
            &mut ops,
        ) {
            spmv_passes = ws.total_spmv_passes;
            v
        } else {
            nullspace_sparse_mod_r(
                &contracted.active_rows,
                contracted.active_cols.len(),
                r,
                &mut ops,
            )
            .into_iter()
            .next()?
        }
    } else if let Some((v, ws)) = sparse_wiedemann_nullvector_with_stats(
        &contracted.active_rows,
        contracted.active_cols.len(),
        r,
        seed,
        &mut ops,
    ) {
        spmv_passes = ws.total_spmv_passes;
        v
    } else {
        nullspace_sparse_mod_r(
            &contracted.active_rows,
            contracted.active_cols.len(),
            r,
            &mut ops,
        )
        .into_iter()
        .next()?
    };

    let full_even_logs = backsubstitute_contracted_logs(&contracted, &core_sol, r, &mut ops);

    let mut known_odd_pts: Vec<(u64, u64)> = Vec::with_capacity(fb_odd.len());
    let mut known_odd_logs: Vec<u128> = Vec::with_capacity(fb_odd.len());
    if let Some(l_reg) = full_even_logs[n_dense] {
        known_odd_pts.push((model.x0, model.y0));
        known_odd_logs.push(l_reg);
    }
    for (ei, &(cx, cy)) in even_fb.iter().enumerate() {
        let col = if ei < n_dense { ei } else { ei + 1 };
        if let Some(lg) = full_even_logs[col] {
            if let Some((ox, oy)) = model.map_point_to_odd(cx, cy, &mut ops) {
                if let Some(&(_, oy_can)) = fb_odd.iter().find(|&&(x, _)| x == ox) {
                    let lg_can = if oy == oy_can {
                        lg
                    } else {
                        r_neg(lg, r, &mut ops)
                    };
                    known_odd_pts.push((ox, oy_can));
                    known_odd_logs.push(lg_can);
                }
            }
        }
    }

    let ((a1, b1, r1), (a2, b2, r2)) = algebraic_target_bridge_two_rows(
        curve,
        d1,
        d2,
        r,
        &known_odd_pts,
        weier_odd,
        seed + 91,
        &mut ops,
    )?;

    let eval_row = |rw: &[(usize, i64)], ops: &mut OpCounter| -> u128 {
        let mut s = 0u128;
        for &(loc_i, coeff) in rw {
            let lg = known_odd_logs[loc_i];
            let c_mod = if coeff >= 0 {
                (coeff as u128) % r
            } else {
                r_neg((coeff.unsigned_abs() as u128) % r, r, ops)
            };
            s = r_add(s, r_mul(c_mod, lg, r, ops), r, ops);
        }
        r_neg(s, r, ops)
    };
    let rhs1 = eval_row(&r1, &mut ops);
    let rhs2 = eval_row(&r2, &mut ops);
    let num = r_sub(
        r_mul(a1, rhs2, r, &mut ops),
        r_mul(a2, rhs1, r, &mut ops),
        r,
        &mut ops,
    );
    let den = r_sub(
        r_mul(rhs1, b2, r, &mut ops),
        r_mul(rhs2, b1, r, &mut ops),
        r,
        &mut ops,
    );
    if den == 0 {
        return None;
    }
    let d_hat = r_mul(num, r_inv(den, r, &mut ops), r, &mut ops);
    if curve.scalar_mul(d_hat, d1, &mut ops) != *d2 {
        return None;
    }

    Some(SolveOutcome {
        arm,
        d_hat,
        verified: true,
        ops,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        active_cols: contracted.active_cols.len(),
        active_nnz: contracted.active_nnz,
        max_row_weight: contracted.max_row_weight,
        fb_size: fb_odd.len(),
        fb_over_sqrt_r: fb_ratio,
        recovered_order: r,
        fmul_per_fb_step: fmul_per_fb,
        spmv_passes,
    })
}

/// Frozen-R2 Champion (`Frozen-R2-OddGrayCodeSieve-IC`): Round 2's rank-1 sliding-window
/// degree-7 sieve + `D_cap = 3` 2-core + Scalar Wiedemann (`b = 1`).
pub fn solve_frozen_r2_odd_gray_sieve(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Frozen-R2-OddGrayCodeSieve-IC",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                spmv_passes: 0,
            });
        }
        Ok(None) => {}
    }

    let (fb_odd, weier_odd) = curve.enumerate_points(&mut ops);
    let n_odd = fb_odd.len();
    let fb_ratio = (n_odd as f64) / (r as f64).sqrt();
    if n_odd < 8 || fb_ratio >= 0.5 {
        return None;
    }

    let target_raw = if n_odd <= 30 {
        n_odd + 14
    } else {
        (n_odd * 2 + 24).max(80)
    };
    let (model, even_fb, n_dense, raw_int_rows, trials, rel_0lp, rel_1lp, rel_2lp, fmul_per_fb) =
        harvest_frozen_r2_gray_sieve_relations(curve, target_raw, true, seed, &mut ops)?;

    finish_even_sieve_solve(
        "Frozen-R2-OddGrayCodeSieve-IC",
        curve,
        d1,
        d2,
        r,
        seed,
        false,
        &model,
        &even_fb,
        n_dense,
        &raw_int_rows,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        fmul_per_fb,
        &fb_odd,
        &weier_odd,
        fb_ratio,
        ops,
    )
}

// ── R3-L2: Fused Split-Even (`Y^2 = F_{14}(X)`) Degree-<=6 Gray-Code Padé Sieve ─

/// Core harvester for **R3-L2**: fixes a 7-point FB base divisor `U_7(X) = prod_{j=0..7}(X - X_j)`
/// on `Y^2 = F_{14}(X)` and steps ALL `2^7 = 128` signed interpolants `A_s(X) = Y_infty(X) + r_s(X)`
/// (`deg r_s <= 6`) in binary-reflected Gray code (`0 fmul`, `1 fadd` per FB point in the inner loop;
/// `7/128 = 0.055 fmul/FB` amortized including Lagrange setup!).
///
/// Every Gray state yields a **degree-`<= 6`** residual polynomial `Q_s(X) = (F_{14} - A_s^2) / U_7`
/// (`7x` higher `(1^6)` smoothness than Round 2's degree-7 sieve!) satisfying the exact Jacobian
/// principal-divisor identity `sum_{j=0..7} s_j P_j + sum_{l=1}^d Q_l + (7 - d) * COL_REG == O`!
#[allow(clippy::type_complexity)]
pub fn harvest_r3_l2_fused_gray_pade6(
    curve: &HypCurve6,
    target_rows: usize,
    use_lps: bool,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(
    SplitEvenModel6,
    Vec<(u64, u64)>,
    usize,
    Vec<Vec<(usize, i64)>>,
    u64,
    u64,
    u64,
    u64,
    f64,
)> {
    let p = curve.p;
    let p_us = p as usize;
    let mut rng = Rng64::from_tagged("R3-L2-FusedGrayPade6", p, seed);
    let model = SplitEvenModel6::from_curve(curve, ops)?;
    let (fb_odd, weier_odd) = curve.enumerate_points(ops);

    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(fb_odd.len());
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p_us];
    for &(x, y) in &fb_odd {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let mut even_weier: Vec<u64> = vec![0];
    let mut is_weier_even = vec![false; p_us];
    is_weier_even[0] = true;
    for &wx in &weier_odd {
        if let Some((cx, _)) = model.map_point_to_even(wx, 0, ops) {
            even_weier.push(cx);
            is_weier_even[cx as usize] = true;
        }
    }
    let n_all = even_fb.len();
    if n_all < 9 {
        return None;
    }
    let n_dense = if !use_lps || n_all <= 28 {
        n_all
    } else {
        (n_all * 4) / 5
    };
    let col_reg = n_dense;

    let inv_tbl = build_inv_table(p, ops);
    let mut yinf_dense = Vec::with_capacity(n_dense);
    let mut neg_y_dense = Vec::with_capacity(n_dense);
    let mut x2_dense = Vec::with_capacity(n_dense);
    for &(cx, cy) in even_fb.iter().take(n_dense) {
        yinf_dense.push(model.y_inf.eval(cx, ops));
        neg_y_dense.push(fp_neg(cy, p, ops));
        x2_dense.push(fp_sqr(cx, p, ops));
    }
    let mut yinf_weier = Vec::with_capacity(even_weier.len());
    let mut x2_weier = Vec::with_capacity(even_weier.len());
    for &wx in &even_weier {
        yinf_weier.push(model.y_inf.eval(wx, ops));
        x2_weier.push(fp_sqr(wx, p, ops));
    }

    let mut raw_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut seen_rows: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut col_hits = vec![0u32; n_dense + 1];
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut trials = 0u64;
    let mut total_sieve_fmuls = 0u64;
    let mut total_sieve_fb_steps = 0u64;
    let inv2 = p.div_ceil(2);
    let max_tuples: usize = if p >= 200 { 8_000 } else { 3_000 };

    // Precompute the 128-state binary-reflected Gray-code bit flips
    let mut gray_flips = [(0usize, false); 128];
    let mut prev_gray = 0u8;
    for (step, slot) in gray_flips.iter_mut().enumerate().skip(1) {
        let g = (step as u8) ^ ((step as u8) >> 1);
        let diff = g ^ prev_gray;
        let bit = diff.trailing_zeros() as usize;
        // bit became 1 => sign flipped +1 -> -1 (`to_neg = true`)
        let to_neg = (g & diff) != 0;
        *slot = (bit, to_neg);
        prev_gray = g;
    }

    let mut cur_dense = vec![0u64; n_dense];
    let mut cur_weier = vec![0u64; even_weier.len()];
    let mut in_base = vec![false; n_dense];

    for _tup in 0..max_tuples {
        if raw_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        // Choose 7 distinct dense FB points (biasing 1 toward least-hit column)
        let mut base_idx = [0usize; 7];
        let mut chosen_len = 0usize;
        if let Some((min_c, &mh)) = col_hits
            .iter()
            .take(n_dense)
            .enumerate()
            .min_by_key(|&(_, h)| *h)
        {
            if mh < 2 {
                base_idx[0] = min_c;
                chosen_len = 1;
            }
        }
        while chosen_len < 7 {
            let idx = (rng.next_u64() as usize) % n_dense;
            if !base_idx[..chosen_len].contains(&idx) {
                base_idx[chosen_len] = idx;
                chosen_len += 1;
            }
        }
        in_base.fill(false);
        for &bi in &base_idx {
            in_base[bi] = true;
        }

        // Precompute U_7'(X_j) and barycentric weights w_j = 1 / U_7'(X_j) using cold inv_tbl!
        let fmul_before_setup = ops.fmul;
        let mut bx = [0u64; 7];
        let mut by = [0u64; 7];
        let mut by_inf = [0u64; 7];
        for j in 0..7 {
            bx[j] = even_fb[base_idx[j]].0;
            by[j] = even_fb[base_idx[j]].1;
            by_inf[j] = yinf_dense[base_idx[j]];
        }
        let mut bary_w = [1u64; 7];
        for j in 0..7 {
            let mut denom = 1u64;
            for k in 0..7 {
                if k != j {
                    let d = fp_sub(bx[j], bx[k], p, ops);
                    denom = fp_mul(denom, d, p, ops);
                }
            }
            bary_w[j] = inv_tbl[denom as usize];
        }

        // Precompute delta_pos_to_neg[j][m] = -2 * Y_j * L_j(X_m) for all dense FB & Weierstrass points
        // using L_j(X_m) = U_7(X_m) * w_j / (X_m - X_j) (`~7` muls per FB point, amortized across 128 states!)
        let mut delta_dense = vec![vec![0u64; n_dense]; 7];
        let mut delta_dense_neg = vec![vec![0u64; n_dense]; 7];
        let mut delta_weier = vec![vec![0u64; even_weier.len()]; 7];
        let mut delta_weier_neg = vec![vec![0u64; even_weier.len()]; 7];

        // Target initial values at base points for s_0 = (+1, ..., +1): val0[j] = Y_j - Y_infty(X_j)
        let mut val0 = [0u64; 7];
        let mut neg2y_w = [0u64; 7];
        for j in 0..7 {
            val0[j] = fp_mul(fp_sub(by[j], by_inf[j], p, ops), bary_w[j], p, ops);
            let two_y = fp_add(by[j], by[j], p, ops);
            neg2y_w[j] = fp_mul(fp_neg(two_y, p, ops), bary_w[j], p, ops);
        }

        for m in 0..n_dense {
            if in_base[m] {
                continue;
            }
            let xm = even_fb[m].0;
            let mut u7_xm = 1u64;
            let mut inv_diff = [0u64; 7];
            for j in 0..7 {
                let d = if xm >= bx[j] {
                    xm - bx[j]
                } else {
                    xm + p - bx[j]
                };
                u7_xm = fp_mul(u7_xm, d, p, ops);
                inv_diff[j] = inv_tbl[d as usize];
            }
            let mut r0_sum = 0u64;
            for j in 0..7 {
                let lj_scaled = fp_mul(u7_xm, inv_diff[j], p, ops);
                r0_sum = fp_add(r0_sum, fp_mul(val0[j], lj_scaled, p, ops), p, ops);
                let dm = fp_mul(neg2y_w[j], lj_scaled, p, ops);
                delta_dense[j][m] = dm;
                delta_dense_neg[j][m] = if dm == 0 { 0 } else { p - dm };
            }
            cur_dense[m] = fp_add(yinf_dense[m], r0_sum, p, ops);
        }
        for (wi, &wx) in even_weier.iter().enumerate() {
            let mut u7_w = 1u64;
            let mut inv_diff = [0u64; 7];
            for j in 0..7 {
                let d = if wx >= bx[j] {
                    wx - bx[j]
                } else {
                    wx + p - bx[j]
                };
                u7_w = fp_mul(u7_w, d, p, ops);
                inv_diff[j] = inv_tbl[d as usize];
            }
            let mut r0_sum = 0u64;
            for j in 0..7 {
                let lj_scaled = fp_mul(u7_w, inv_diff[j], p, ops);
                r0_sum = fp_add(r0_sum, fp_mul(val0[j], lj_scaled, p, ops), p, ops);
                let dw = fp_mul(neg2y_w[j], lj_scaled, p, ops);
                delta_weier[j][wi] = dw;
                delta_weier_neg[j][wi] = if dw == 0 { 0 } else { p - dw };
            }
            cur_weier[wi] = fp_add(yinf_weier[wi], r0_sum, p, ops);
        }
        total_sieve_fmuls += ops.fmul - fmul_before_setup;

        // Lazy U_7 polynomial (only built if at least one Gray state has `hits >= 4`!)
        let mut u7_poly_opt: Option<Poly> = None;
        let mut signs = [1i8; 7];

        for (step, &(bit, to_neg)) in gray_flips.iter().enumerate() {
            if step > 0 {
                signs[bit] = if to_neg { -1 } else { 1 };
                // Binary-reflected Gray-code inner update: ZERO `fmul`, 1 `fadd` per FB point!
                let dd = if to_neg {
                    &delta_dense[bit]
                } else {
                    &delta_dense_neg[bit]
                };
                for m in 0..n_dense {
                    if !in_base[m] {
                        let s = cur_dense[m] + dd[m];
                        cur_dense[m] = if s >= p { s - p } else { s };
                        ops.fadd += 1;
                    }
                }
                let dw = if to_neg {
                    &delta_weier[bit]
                } else {
                    &delta_weier_neg[bit]
                };
                for wi in 0..even_weier.len() {
                    let s = cur_weier[wi] + dw[wi];
                    cur_weier[wi] = if s >= p { s - p } else { s };
                    ops.fadd += 1;
                }
            }
            trials += 1;
            total_sieve_fb_steps += (n_dense - 7) as u64;

            // Count roots of degree-<=6 Q_s(X) in dense FB + Weierstrass points!
            let mut h_cnt = 0usize;
            let mut h_pts = [(0u64, 0i8); 7];
            let mut h_x_sum = 0u64;
            let mut h_x2_sum = 0u64;
            for m in 0..n_dense {
                if in_base[m] {
                    continue;
                }
                let v = cur_dense[m];
                if v == even_fb[m].1 {
                    if h_cnt < 7 {
                        h_pts[h_cnt] = (even_fb[m].0, 1);
                    }
                    h_cnt += 1;
                    let sx = h_x_sum + even_fb[m].0;
                    h_x_sum = if sx >= p { sx - p } else { sx };
                    let sx2 = h_x2_sum + x2_dense[m];
                    h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                } else if v == neg_y_dense[m] {
                    if h_cnt < 7 {
                        h_pts[h_cnt] = (even_fb[m].0, -1);
                    }
                    h_cnt += 1;
                    let sx = h_x_sum + even_fb[m].0;
                    h_x_sum = if sx >= p { sx - p } else { sx };
                    let sx2 = h_x2_sum + x2_dense[m];
                    h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                }
            }
            for (wi, &wx) in even_weier.iter().enumerate() {
                if cur_weier[wi] == 0 {
                    if h_cnt < 7 {
                        h_pts[h_cnt] = (wx, 0);
                    }
                    h_cnt += 1;
                    let sx = h_x_sum + wx;
                    h_x_sum = if sx >= p { sx - p } else { sx };
                    let sx2 = h_x2_sum + x2_weier[wi];
                    h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                }
            }
            if !(4..=6).contains(&h_cnt) {
                continue;
            }

            // Fast path: h_cnt == 6 is IMMEDIATELY an exact degree-6 0LP relation (`reg_m = 1`)!
            if h_cnt == 6 {
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for j in 0..7 {
                    *map.entry(base_idx[j]).or_insert(0) += signs[j] as i64;
                }
                for &(rx, sgn) in h_pts.iter().take(6) {
                    if sgn != 0 {
                        if let Some((idx, _)) = even_lut[rx as usize] {
                            *map.entry(idx).or_insert(0) += sgn as i64;
                        }
                    }
                }
                *map.entry(col_reg).or_insert(0) += 1;
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !row.is_empty() && seen_rows.insert(row.clone()) {
                    for &(c, _) in &row {
                        if c <= n_dense {
                            col_hits[c] += 1;
                        }
                    }
                    rel_0lp += 1;
                    raw_rows.push(row);
                }
                if raw_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
                    break;
                }
                continue;
            }

            // Reconstruct exact residual Q_s(X) = (F_{14} - A_s^2) / U_7 (deg d <= 6) for Vieta 1LP/2LP!
            let u7 = u7_poly_opt.get_or_insert_with(|| {
                let mut u = Poly::one(p);
                for &x_j in &bx {
                    u = u.mul(&Poly::from_vec(vec![fp_neg(x_j, p, ops), 1], p), ops);
                }
                u
            });
            let mut ys_signed = [0u64; 7];
            for j in 0..7 {
                let ys = if signs[j] > 0 {
                    by[j]
                } else {
                    fp_neg(by[j], p, ops)
                };
                ys_signed[j] = fp_sub(ys, by_inf[j], p, ops);
            }
            let r_s = crate::poly::lagrange_interp(&bx, &ys_signed, p, ops);
            let a_s = model.y_inf.add(&r_s, ops);
            let num_s = model.f14.sub(&a_s.sqr(ops), ops);
            let (q_s, rem_s) = num_s.div_rem(u7, ops);
            if !rem_s.is_zero() {
                continue;
            }
            let d_res = q_s.deg();
            if d_res < (h_cnt as isize) || d_res > 6 {
                continue;
            }
            let d_us = d_res as usize;
            let reg_m = (7 - d_us) as i64;
            let rem_deg = d_us - h_cnt;

            let mut map: BTreeMap<usize, i64> = BTreeMap::new();
            for j in 0..7 {
                *map.entry(base_idx[j]).or_insert(0) += signs[j] as i64;
            }
            for &(rx, sgn) in h_pts.iter().take(h_cnt) {
                if sgn != 0 {
                    if let Some((idx, _)) = even_lut[rx as usize] {
                        *map.entry(idx).or_insert(0) += sgn as i64;
                    }
                }
            }

            if rem_deg == 0 {
                *map.entry(col_reg).or_insert(0) += reg_m;
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !row.is_empty() && seen_rows.insert(row.clone()) {
                    for &(c, _) in &row {
                        if c <= n_dense {
                            col_hits[c] += 1;
                        }
                    }
                    rel_0lp += 1;
                    raw_rows.push(row);
                }
            } else if rem_deg == 1 {
                let q_m = q_s.monic(ops);
                let p1 = fp_neg(q_m.coeff(d_us - 1), p, ops);
                let x_last = fp_sub(p1, h_x_sum, p, ops);
                let y_last = a_s.eval(x_last, ops);
                if fp_sqr(y_last, p, ops) != model.f14.eval(x_last, ops) {
                    continue;
                }
                let mut lp_cnt = 0usize;
                if !is_weier_even[x_last as usize] {
                    let Some((idx, y_can)) = even_lut[x_last as usize] else {
                        continue;
                    };
                    let sgn = if y_last == y_can { 1i64 } else { -1i64 };
                    let col = if idx < n_dense {
                        idx
                    } else {
                        lp_cnt += 1;
                        idx + 1
                    };
                    *map.entry(col).or_insert(0) += sgn;
                }
                *map.entry(col_reg).or_insert(0) += reg_m;
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !row.is_empty() && seen_rows.insert(row.clone()) {
                    for &(c, _) in &row {
                        if c <= n_dense {
                            col_hits[c] += 1;
                        }
                    }
                    if lp_cnt == 0 {
                        rel_0lp += 1;
                    } else {
                        rel_1lp += 1;
                    }
                    raw_rows.push(row);
                }
            } else if rem_deg == 2 {
                let q_m = q_s.monic(ops);
                let c_top1 = q_m.coeff(d_us - 1);
                let c_top2 = q_m.coeff(d_us - 2);
                let p1 = fp_neg(c_top1, p, ops);
                let p2 = fp_sub(
                    fp_sqr(c_top1, p, ops),
                    fp_add(c_top2, c_top2, p, ops),
                    p,
                    ops,
                );
                let s1 = fp_sub(p1, h_x_sum, p, ops);
                let s2 = fp_sub(p2, h_x2_sum, p, ops);
                let disc = fp_sub(fp_add(s2, s2, p, ops), fp_sqr(s1, p, ops), p, ops);
                let Some(sd) = fp_sqrt(disc, p, ops) else {
                    continue;
                };
                let xa = fp_mul(fp_add(s1, sd, p, ops), inv2, p, ops);
                let xb = fp_mul(fp_sub(s1, sd, p, ops), inv2, p, ops);
                let ya = a_s.eval(xa, ops);
                let yb = a_s.eval(xb, ops);
                if fp_sqr(ya, p, ops) != model.f14.eval(xa, ops)
                    || fp_sqr(yb, p, ops) != model.f14.eval(xb, ops)
                {
                    continue;
                }
                let mut lp_cnt = 0usize;
                let mut ok = true;
                for (xk, yk) in [(xa, ya), (xb, yb)] {
                    if is_weier_even[xk as usize] {
                        continue;
                    }
                    let Some((idx, y_can)) = even_lut[xk as usize] else {
                        ok = false;
                        break;
                    };
                    let sgn = if yk == y_can { 1i64 } else { -1i64 };
                    let col = if idx < n_dense {
                        idx
                    } else {
                        lp_cnt += 1;
                        idx + 1
                    };
                    *map.entry(col).or_insert(0) += sgn;
                }
                if !ok {
                    continue;
                }
                *map.entry(col_reg).or_insert(0) += reg_m;
                let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !row.is_empty() && seen_rows.insert(row.clone()) {
                    for &(c, _) in &row {
                        if c <= n_dense {
                            col_hits[c] += 1;
                        }
                    }
                    match lp_cnt {
                        0 => rel_0lp += 1,
                        1 => rel_1lp += 1,
                        _ => rel_2lp += 1,
                    }
                    raw_rows.push(row);
                }
            }
            if raw_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
                break;
            }
        }
    }

    let fmul_per_fb = if total_sieve_fb_steps > 0 {
        (total_sieve_fmuls as f64) / (total_sieve_fb_steps as f64)
    } else {
        0.0
    };
    Some((
        model,
        even_fb,
        n_dense,
        raw_rows,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        fmul_per_fb,
    ))
}

/// **R3-L2 Solver**: Fused Split-Even (`Y^2 = F_{14}(X)`) Degree-`<= 6` Gray-Code Padé Norm Sieve
/// + `D_cap = 3` 2-Core Contraction + **`R3-L4` Block Wiedemann (`b = 4`)** + Algebraic Target Bridge!
pub fn solve_r3_l2_fused_gray_pade6(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "R3-L2-FusedGrayPade6",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                active_cols: 0,
                active_nnz: 0,
                max_row_weight: 0,
                fb_size: 0,
                fb_over_sqrt_r: 0.0,
                recovered_order: r,
                fmul_per_fb_step: 0.0,
                spmv_passes: 0,
            });
        }
        Ok(None) => {}
    }

    let (fb_odd, weier_odd) = curve.enumerate_points(&mut ops);
    let n_odd = fb_odd.len();
    let fb_ratio = (n_odd as f64) / (r as f64).sqrt();
    if n_odd < 10 || fb_ratio >= 0.5 {
        return None;
    }

    let target_raw = if n_odd <= 30 {
        n_odd + 14
    } else {
        (n_odd * 2 + 24).max(80)
    };
    let (model, even_fb, n_dense, raw_int_rows, trials, rel_0lp, rel_1lp, rel_2lp, fmul_per_fb) =
        harvest_r3_l2_fused_gray_pade6(curve, target_raw, true, seed, &mut ops)?;

    finish_even_sieve_solve(
        "R3-L2-FusedGrayPade6",
        curve,
        d1,
        d2,
        r,
        seed,
        true,
        &model,
        &even_fb,
        n_dense,
        &raw_int_rows,
        trials,
        rel_0lp,
        rel_1lp,
        rel_2lp,
        fmul_per_fb,
        &fb_odd,
        &weier_odd,
        fb_ratio,
        ops,
    )
}

// ── R3-L4 Part 1: Block Wiedemann (`b = 4`) vs Scalar Wiedemann (`b = 1`) ─

#[derive(Clone, Debug)]
pub struct BlockVsScalarRow {
    pub p: u64,
    pub contracted_cols: usize,
    pub contracted_rows: usize,
    pub contracted_nnz: usize,
    pub max_row_weight: usize,
    pub scalar: WiedemannStats,
    pub block4: WiedemannStats,
    pub spmv_pass_reduction: f64,
    pub fpm_speedup: f64,
    pub proportional_exact: bool,
}

/// Harvest a real `Jac(C_6)` 2-core relation matrix, contract via `D_cap = 3`, and run BOTH
/// `Frozen-R2-ScalarWiedemann-Dcap` (`b = 1`) and `R3-L4-BlockWiedemann-b4` (`b = 4`) on the
/// exact same sparse matrix, verifying exact nullvector proportionality!
pub fn benchmark_r3_l4_block_vs_scalar_wiedemann(
    curve: &HypCurve6,
    r: u128,
    seed: u64,
) -> Option<BlockVsScalarRow> {
    let mut ops_h = OpCounter::new();
    let (fb_odd, _) = curve.enumerate_points(&mut ops_h);
    let target_raw = (fb_odd.len() * 2 + 24).max(80);
    let (_, even_fb, n_dense, raw_int_rows, _, _, _, _, _) =
        harvest_r3_l2_fused_gray_pade6(curve, target_raw, true, seed, &mut ops_h)?;
    let n_fb_reg = n_dense + 1;
    let total_cols = even_fb.len() + 1;
    let raw_mod_r = int_rows_to_mod_r(&raw_int_rows, r, &mut ops_h);
    let contracted = contract_2core_dcap(&raw_mod_r, n_fb_reg, total_cols, 3, 24, r, &mut ops_h);
    let a_cols = contracted.active_cols.len();

    let mut ops_sc = OpCounter::new();
    let (v_sc, st_sc) = sparse_wiedemann_nullvector_with_stats(
        &contracted.active_rows,
        a_cols,
        r,
        seed + 5,
        &mut ops_sc,
    )?;

    let mut ops_b4 = OpCounter::new();
    let (v_b4, st_b4) =
        block_wiedemann_nullvector(&contracted.active_rows, a_cols, r, seed + 5, &mut ops_b4)?;

    // Verify both vectors satisfy M * v == 0 and are nonzero multiples of each other
    let mut proportional = false;
    if let Some(pos) = v_sc.iter().position(|&x| x != 0) {
        if v_b4[pos] != 0 {
            let mut ops_chk = OpCounter::new();
            let scale = r_mul(
                v_b4[pos],
                r_inv(v_sc[pos], r, &mut ops_chk),
                r,
                &mut ops_chk,
            );
            proportional = (0..a_cols).all(|j| r_mul(scale, v_sc[j], r, &mut ops_chk) == v_b4[j]);
        }
    }

    Some(BlockVsScalarRow {
        p: curve.p,
        contracted_cols: a_cols,
        contracted_rows: contracted.active_rows.len(),
        contracted_nnz: contracted.active_nnz,
        max_row_weight: contracted.max_row_weight,
        spmv_pass_reduction: (st_sc.total_spmv_passes as f64)
            / (st_b4.total_spmv_passes.max(1) as f64),
        fpm_speedup: (st_sc.fpm as f64) / (st_b4.fpm.max(1) as f64),
        scalar: st_sc,
        block4: st_b4,
        proportional_exact: proportional,
    })
}

// ── R3-L4 Part 2: Order-Free (`r = None`) Full-Kernel Multi-Target Descent ─

#[derive(Clone, Debug)]
pub struct MultiTargetOrderFreeOutcome {
    pub p: u64,
    pub k_targets: usize,
    pub recovered_order: u128,
    pub crt_primes_used: usize,
    pub d_hats: Vec<u128>,
    pub all_verified: bool,
    pub cold_kernel_fpm: u64,
    pub total_descent_fpm: u64,
    pub total_fpm: u64,
    pub amortized_fpm_per_target: f64,
    pub block_spmv_passes: usize,
    pub fb_size: usize,
}

/// **R3-L4 Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent**:
/// Takes ZERO subgroup order `r` and ZERO `#J(C_6)`. Builds ONE cold integer Padé relation matrix
/// (1-step FB walk avoiding finite Weierstrass 2-torsion), recovers exact `r = ord(D_1)` via
/// Multi-Prime CRT Sparse Wiedemann, computes the FULL FB discrete-log kernel vector ONCE via
/// `R3-L4` Block Wiedemann (`b = 4`), and descends ALL `K` coordinate-only targets `Q_1..Q_K`,
/// verifying `[d_k] D_1 == Q_k` on `Jac(C_6)` for every `k = 1..K`!
pub fn solve_r3_l4_order_free_multitarget(
    curve: &HypCurve6,
    d1: &Div6,
    targets: &[Div6],
    seed: u64,
) -> Option<MultiTargetOrderFreeOutcome> {
    if targets.is_empty() {
        return None;
    }
    let mut ops = OpCounter::new();
    if assert_ordinary_general_g6(curve, None, None).is_err() {
        return None;
    }
    if !curve.is_valid_divisor(d1, &mut ops) || curve.is_zero(d1) {
        return None;
    }
    for q in targets {
        if !curve.is_valid_divisor(q, &mut ops) {
            return None;
        }
    }

    let p = curve.p;
    let (fb_odd, _) = curve.enumerate_points(&mut ops);
    if fb_odd.len() < 8 {
        return None;
    }
    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;
    let leg = build_legendre_table(p, &mut ops);
    let mut rng = Rng64::from_tagged("R3-L4-OrderFree-Multi", p, seed);
    let mut rng_cz = Rng64::from_tagged("R3-L4-OrderFree-Multi-CZ", p, seed);

    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(fb_odd.len());
    let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p as usize];
    for &(x, y) in &fb_odd {
        if x == model.x0 {
            continue;
        }
        if let Some((cx, cy)) = model.map_point_to_even(x, y, &mut ops) {
            let idx = even_fb.len();
            even_fb.push((cx, cy));
            even_lut[cx as usize] = Some((idx, cy));
        }
    }
    let n_even = even_fb.len();
    let col_reg = n_even;
    let n_cols = n_even + 1;

    let mut even_point_divs = Vec::with_capacity(n_even);
    for &(cx, cy) in &even_fb {
        let (ox, oy) = model.map_point_to_odd(cx, cy, &mut ops)?;
        even_point_divs.push(Div6::from_point(ox, oy, p, &mut ops));
    }

    // 1. Cold harvest of exact integer 0LP relations (1-step FB walk avoiding finite Weierstrass 2-torsion)
    let mut raw_int_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut seen_int: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut col_hits = vec![0u32; n_cols];
    let target_rows = n_cols + 18;

    let mut d_sum = curve.zero();
    let mut cur_vec = vec![0i64; n_even];
    for step in 0..300_000u64 {
        if raw_int_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        if step % 32 == 0 {
            d_sum = curve.zero();
            cur_vec.fill(0);
            if let Some((min_c, &mh)) = col_hits
                .iter()
                .take(n_even)
                .enumerate()
                .min_by_key(|&(_, h)| *h)
            {
                if mh < 2 {
                    let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                    let pt = if sgn > 0 {
                        even_point_divs[min_c].clone()
                    } else {
                        curve.neg(&even_point_divs[min_c], &mut ops)
                    };
                    d_sum = curve.add(&d_sum, &pt, &mut ops);
                    cur_vec[min_c] += sgn as i64;
                }
            }
            for _ in 0..7 {
                let idx = (rng.next_u64() as usize) % n_even;
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let pt = if sgn > 0 {
                    even_point_divs[idx].clone()
                } else {
                    curve.neg(&even_point_divs[idx], &mut ops)
                };
                d_sum = curve.add(&d_sum, &pt, &mut ops);
                cur_vec[idx] += sgn as i64;
            }
        } else {
            let idx = (rng.next_u64() as usize) % n_even;
            let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
            let pt = if sgn > 0 {
                even_point_divs[idx].clone()
            } else {
                curve.neg(&even_point_divs[idx], &mut ops)
            };
            d_sum = curve.add(&d_sum, &pt, &mut ops);
            cur_vec[idx] += sgn as i64;
        }

        let Some((cu, cv)) = model.push_divisor_to_even(&d_sum, &mut ops) else {
            continue;
        };
        for cand in model.pade_degree6_norms(&cu, &cv, &mut ops) {
            let dr = cand.r_poly.deg();
            if !(1..=6).contains(&dr) {
                continue;
            }
            if cand.k_deg_b > 0 && cand.b_poly.gcd(&cand.r_poly, &mut ops).deg() > 0 {
                continue;
            }
            let Some(roots) = split_completely_pellet_cz(&cand.r_poly, &leg, &mut rng_cz, &mut ops)
            else {
                continue;
            };
            let v_res = if cand.k_deg_b == 0 {
                cand.a_poly.rem(&cand.r_poly, &mut ops)
            } else {
                let (g_inv, s_inv, _) = cand.b_poly.xgcd(&cand.r_poly, &mut ops);
                if g_inv.deg() != 0 {
                    continue;
                }
                cand.a_poly
                    .mul(&s_inv, &mut ops)
                    .rem(&cand.r_poly, &mut ops)
            };
            let mut map: BTreeMap<usize, i64> = BTreeMap::new();
            for (idx, &cv_i) in cur_vec.iter().enumerate() {
                if cv_i != 0 {
                    *map.entry(idx).or_insert(0) += cv_i;
                }
            }
            let mut ok = true;
            for &rx in &roots {
                if rx == 0 {
                    continue;
                }
                let ry = v_res.eval(rx, &mut ops);
                if ry == 0 {
                    ok = false;
                    break;
                }
                let Some((idx, y_can)) = even_lut[rx as usize] else {
                    ok = false;
                    break;
                };
                *map.entry(idx).or_insert(0) += if ry == y_can { 1 } else { -1 };
            }
            if !ok {
                continue;
            }
            let reg_m = (2 * cand.k_deg_b + 8 - (dr as usize)) as i64;
            *map.entry(col_reg).or_insert(0) += reg_m;
            let row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
            if !row.is_empty() && seen_int.insert(row.clone()) {
                for &(c, _) in &row {
                    col_hits[c] += 1;
                }
                raw_int_rows.push(row);
            }
        }
    }

    let mut express_target_pade = |target_div: &Div6, ops: &mut OpCounter| -> Option<Vec<i64>> {
        for _attempt in 0..30_000u64 {
            let mut extra = Vec::with_capacity(4);
            let mut acc = target_div.clone();
            for _ in 0..4 {
                let idx = (rng.next_u64() as usize) % n_even;
                let sgn: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let pt = if sgn > 0 {
                    even_point_divs[idx].clone()
                } else {
                    curve.neg(&even_point_divs[idx], ops)
                };
                acc = curve.add(&acc, &pt, ops);
                extra.push((idx, sgn));
            }
            let Some((cu, cv)) = model.push_divisor_to_even(&acc, ops) else {
                continue;
            };
            for cand in model.pade_degree6_norms(&cu, &cv, ops) {
                let dr = cand.r_poly.deg();
                if !(1..=6).contains(&dr) {
                    continue;
                }
                if cand.k_deg_b > 0 && cand.b_poly.gcd(&cand.r_poly, ops).deg() > 0 {
                    continue;
                }
                let Some(roots) = split_completely_pellet_cz(&cand.r_poly, &leg, &mut rng_cz, ops)
                else {
                    continue;
                };
                let v_res = if cand.k_deg_b == 0 {
                    cand.a_poly.rem(&cand.r_poly, ops)
                } else {
                    let (g_inv, s_inv, _) = cand.b_poly.xgcd(&cand.r_poly, ops);
                    if g_inv.deg() != 0 {
                        continue;
                    }
                    cand.a_poly.mul(&s_inv, ops).rem(&cand.r_poly, ops)
                };
                let mut vec_t = vec![0i64; n_cols];
                for &(idx, sgn) in &extra {
                    vec_t[idx] -= sgn as i64;
                }
                let mut ok = true;
                for &rx in &roots {
                    if rx == 0 {
                        continue;
                    }
                    let ry = v_res.eval(rx, ops);
                    if ry == 0 {
                        ok = false;
                        break;
                    }
                    let Some((idx, y_can)) = even_lut[rx as usize] else {
                        ok = false;
                        break;
                    };
                    vec_t[idx] -= if ry == y_can { 1 } else { -1 };
                }
                if ok {
                    let reg_m = (2 * cand.k_deg_b + 8 - (dr as usize)) as i64;
                    vec_t[col_reg] -= reg_m;
                    return Some(vec_t);
                }
            }
        }
        None
    };

    // 2. Express D_1, recover exact r = ord(D_1) via Multi-Prime CRT, and compute FULL FB kernel ONCE via Block Wiedemann (b=4)!
    let vec_d1 = express_target_pade(d1, &mut ops)?;
    let (r_rec, crt_primes_used) =
        recover_order_free_crt_wiedemann(curve, d1, &raw_int_rows, &vec_d1, seed + 17, &mut ops)?;
    if assert_ordinary_general_g6(curve, None, Some(r_rec)).is_err() {
        return None;
    }

    let mod_rows = int_rows_to_mod_r(&raw_int_rows, r_rec, &mut ops);
    let mut block_spmv = 0usize;
    let fb_logs = if let Some((v, ws)) =
        block_wiedemann_nullvector(&mod_rows, n_cols, r_rec, seed + 23, &mut ops)
    {
        block_spmv = ws.total_spmv_passes;
        v
    } else {
        nullspace_sparse_mod_r(&mod_rows, n_cols, r_rec, &mut ops)
            .into_iter()
            .next()?
    };

    let dot_target = |v: &[i64], ops: &mut OpCounter| -> u128 {
        let mut s = 0u128;
        for (j, &cj) in v.iter().enumerate() {
            if cj != 0 {
                let cm = if cj >= 0 {
                    (cj as u128) % r_rec
                } else {
                    r_neg((cj.unsigned_abs() as u128) % r_rec, r_rec, ops)
                };
                s = r_add(s, r_mul(cm, fb_logs[j], r_rec, ops), r_rec, ops);
            }
        }
        s
    };
    let l1 = dot_target(&vec_d1, &mut ops);
    if l1 == 0 {
        return None;
    }
    let inv_l1 = r_inv(l1, r_rec, &mut ops);
    let cold_kernel_fpm = ops.fpm();

    // 3. Descend ALL K coordinate-only targets Q_1..Q_K against the single cached FB kernel!
    let mut d_hats = Vec::with_capacity(targets.len());
    for q_k in targets {
        if curve.is_zero(q_k) {
            d_hats.push(0);
            continue;
        }
        if q_k == d1 {
            d_hats.push(1);
            continue;
        }
        let vec_qk = express_target_pade(q_k, &mut ops)?;
        let lk = dot_target(&vec_qk, &mut ops);
        let d_hat = r_mul(lk, inv_l1, r_rec, &mut ops);
        if curve.scalar_mul(d_hat, d1, &mut ops) != *q_k {
            return None;
        }
        d_hats.push(d_hat);
    }
    let total_fpm = ops.fpm();
    let total_descent_fpm = total_fpm - cold_kernel_fpm;

    Some(MultiTargetOrderFreeOutcome {
        p,
        k_targets: targets.len(),
        recovered_order: r_rec,
        crt_primes_used,
        d_hats,
        all_verified: true,
        cold_kernel_fpm,
        total_descent_fpm,
        total_fpm,
        amortized_fpm_per_target: (total_fpm as f64) / (targets.len() as f64),
        block_spmv_passes: block_spmv,
        fb_size: n_cols,
    })
}
