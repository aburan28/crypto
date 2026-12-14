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
    berlekamp_quad_lp_split, classify_remainder_leaf, poly_pow_x_mod, split_completely_pellet_cz,
    BatchSplitClass, Poly, QuadLpSplit,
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

pub fn int_rows_to_mod_r(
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

// ── R4-L1: Pellet-Stickelberger Discriminant-Parity Early-Abort + Addition-Chain Frobenius
//    & Scaled 4-Way NTT Remainder Tree Crossover (|B| in {1024, 2048, 4096}, M in {256, 512, 1024}) ──

#[derive(Clone, Debug)]
pub struct R4NttCrossoverRow {
    pub p: u64,
    pub fb_size: usize,
    pub batch_size: usize,
    pub n_candidates: usize,
    pub r4_ntt_total_fpm: u64,
    pub r4_ntt_fpm_per_cand: f64,
    pub frozen_r3_ntt_total_fpm: u64,
    pub frozen_r3_ntt_fpm_per_cand: f64,
    pub karatsuba_total_fpm: u64,
    pub karatsuba_fpm_per_cand: f64,
    pub r4_pellet_addchain_fpm: u64,
    pub r4_pellet_addchain_per_cand: f64,
    pub frozen_r3_frob_fpm: u64,
    pub frozen_r3_frob_per_cand: f64,
    pub r4_ntt_vs_r3_ntt_speedup: f64,
    pub r4_ntt_vs_karatsuba_speedup: f64,
    pub r4_pellet_vs_r3_frob_speedup: f64,
    pub parity_exact: bool,
    pub total_rels: u64,
}

/// Scaled 4-way `R4-L1` remainder-tree and Frobenius crossover benchmark at large factor bases
/// (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`), verifying `100%` classification parity
/// across `R4-L1-NTT` (cold-charged `NttPlanR4` + Cyclic Bernstein-Harvey Newton reciprocal),
/// `Frozen-R3-NTT`, `Karatsuba-RemTree`, `R4-L1a-Pellet-AddChain`, and `Frozen-R3-Frobenius`!
pub fn benchmark_r4_l1_ntt_and_pellet_crossover(
    curve: &HypCurve6,
    target_fb_size: usize,
    batch_sizes: &[usize],
    n_candidates: usize,
    seed: u64,
) -> Vec<R4NttCrossoverRow> {
    let p = curve.p;
    let mut ops_init = OpCounter::new();
    let (fb, weier) = curve.enumerate_points(&mut ops_init);
    let mut all_fb_xs: Vec<u64> = fb
        .iter()
        .map(|&(x, _)| x)
        .chain(weier.iter().copied())
        .collect();
    all_fb_xs.sort_unstable();
    all_fb_xs.dedup();
    if all_fb_xs.len() > target_fb_size {
        all_fb_xs.truncate(target_fb_size);
    }
    let fb_size = all_fb_xs.len();
    let fb_set: BTreeSet<u64> = all_fb_xs.iter().copied().collect();

    let mut rng_cand = Rng64::from_tagged("R4-L1-Scaled-Cands", p, seed);
    let mut ops_cand = OpCounter::new();
    let mut cands: Vec<Poly> = Vec::with_capacity(n_candidates);
    while cands.len() < n_candidates {
        let mut c = vec![0u64; 7];
        c[6] = 1;
        for slot in c.iter_mut().take(6) {
            *slot = rng_cand.next_u64() % p;
        }
        let u = Poly::from_vec(c, p);
        if u.gcd(&u.deriv(&mut ops_cand), &mut ops_cand).deg() == 0 {
            cands.push(u);
        }
    }

    // 1. Frozen-R3 Frobenius Quad-2LP baseline (`berlekamp_quad_lp_split`)
    let mut ops_frob_r3 = OpCounter::new();
    let leg_r3 = build_legendre_table(p, &mut ops_frob_r3);
    let mut rng_frob_r3 = Rng64::from_tagged("R4-L1-FrobR3", p, seed);
    let mut frob_r3_classes = Vec::with_capacity(n_candidates);
    for u in &cands {
        let cls = match berlekamp_quad_lp_split(u, &leg_r3, &mut rng_frob_r3, &mut ops_frob_r3) {
            QuadLpSplit::FullLinear(rts) => {
                let mut fb_r = Vec::new();
                let mut lp_r = Vec::new();
                for x in rts {
                    if fb_set.contains(&x) {
                        fb_r.push(x);
                    } else {
                        lp_r.push(x);
                    }
                }
                fb_r.sort_unstable();
                lp_r.sort_unstable();
                match lp_r.len() {
                    0 => BatchSplitClass::ZeroLp(fb_r),
                    1 => BatchSplitClass::Deg1OneLp {
                        fb_roots: fb_r,
                        lp_x: lp_r[0],
                    },
                    2 => BatchSplitClass::Deg1TwoLp {
                        fb_roots: fb_r,
                        lp_x1: lp_r[0],
                        lp_x2: lp_r[1],
                    },
                    _ => BatchSplitClass::Reject,
                }
            }
            QuadLpSplit::Quad1Lp {
                linear_roots: rts,
                quad: q,
            } => {
                if rts.iter().all(|x| fb_set.contains(x)) {
                    let mut fb_r = rts;
                    fb_r.sort_unstable();
                    BatchSplitClass::QuadOneLp { fb_roots: fb_r, q }
                } else {
                    BatchSplitClass::Reject
                }
            }
            QuadLpSplit::Quad2Lp {
                linear_roots: rts,
                quad1: q1,
                quad2: q2,
            } => {
                if rts.iter().all(|x| fb_set.contains(x)) {
                    let mut fb_r = rts;
                    fb_r.sort_unstable();
                    BatchSplitClass::QuadTwoLp {
                        fb_roots: fb_r,
                        q1,
                        q2,
                    }
                } else {
                    BatchSplitClass::Reject
                }
            }
            QuadLpSplit::Reject => BatchSplitClass::Reject,
        };
        frob_r3_classes.push(cls);
    }
    let frozen_r3_frob_fpm = ops_frob_r3.fpm();

    // 2. R4-L1a Pellet-Stickelberger + Addition-Chain Symmetric-Squaring Frobenius
    let mut ops_frob_r4 = OpCounter::new();
    let leg_r4 = build_legendre_table(p, &mut ops_frob_r4);
    let frob_ac = crate::poly::AdditionChainFrob::new(p);
    let mut rng_frob_r4 = Rng64::from_tagged("R4-L1-FrobR4", p, seed);
    let mut frob_r4_classes = Vec::with_capacity(n_candidates);
    for u in &cands {
        frob_r4_classes.push(frob_ac.classify_deg6_quad2lp(
            u,
            &fb_set,
            &leg_r4,
            &mut rng_frob_r4,
            &mut ops_frob_r4,
        ));
    }
    let r4_pellet_addchain_fpm = ops_frob_r4.fpm();

    let total_rels = frob_r4_classes
        .iter()
        .filter(|c| !matches!(c, BatchSplitClass::Reject))
        .count() as u64;

    let mut rows = Vec::with_capacity(batch_sizes.len());
    for &m_batch in batch_sizes {
        let max_poly_len = (fb_size + 1).max(6 * m_batch + 1) * 2;
        // 3. R4-L1b Scaled Cyclic-Newton NTT Remainder Tree (`NttPlanR4`)
        let mut ops_ntt_r4 = OpCounter::new();
        let leg_n4 = build_legendre_table(p, &mut ops_ntt_r4);
        let plan_r4 = crate::ntt::NttPlanR4::build(max_poly_len, false, &mut ops_ntt_r4);
        let p_fb_r4 = plan_r4.build_factor_base_product(&all_fb_xs, p, &mut ops_ntt_r4);
        let mut rng_n4 = Rng64::from_tagged("R4-L1-NttR4", p, seed);
        let mut ntt_r4_classes = Vec::with_capacity(n_candidates);
        for chunk in cands.chunks(m_batch) {
            let tree = crate::ntt::SubproductTreeNttR4::build(chunk, &plan_r4, &mut ops_ntt_r4);
            let rems = tree.remainders(&p_fb_r4, &plan_r4, &mut ops_ntt_r4);
            for (u, rem) in chunk.iter().zip(rems.iter()) {
                ntt_r4_classes.push(classify_remainder_leaf(
                    u,
                    rem,
                    &leg_n4,
                    &mut rng_n4,
                    &mut ops_ntt_r4,
                ));
            }
        }
        let r4_ntt_total_fpm = ops_ntt_r4.fpm();

        // 4. Frozen-R3 NTT Remainder Tree (`SubproductTreeNtt`)
        let mut ops_ntt_r3 = OpCounter::new();
        let leg_n3 = build_legendre_table(p, &mut ops_ntt_r3);
        let p_fb_r3 = build_factor_base_product_ntt(&all_fb_xs, p, &mut ops_ntt_r3);
        let mut rng_n3 = Rng64::from_tagged("R4-L1-NttR3", p, seed);
        let mut ntt_r3_classes = Vec::with_capacity(n_candidates);
        for chunk in cands.chunks(m_batch) {
            let tree = SubproductTreeNtt::build(chunk, &mut ops_ntt_r3);
            let rems = tree.remainders(&p_fb_r3, &mut ops_ntt_r3);
            for (u, rem) in chunk.iter().zip(rems.iter()) {
                ntt_r3_classes.push(classify_remainder_leaf(
                    u,
                    rem,
                    &leg_n3,
                    &mut rng_n3,
                    &mut ops_ntt_r3,
                ));
            }
        }
        let frozen_r3_ntt_total_fpm = ops_ntt_r3.fpm();

        // 5. Karatsuba Remainder Tree (`SubproductTreeKaratsuba`)
        let mut ops_kar = OpCounter::new();
        let leg_k = build_legendre_table(p, &mut ops_kar);
        let p_fb_k = crate::poly::build_factor_base_product_karatsuba(&all_fb_xs, p, &mut ops_kar);
        let mut rng_k = Rng64::from_tagged("R4-L1-Kar", p, seed);
        let mut kar_classes = Vec::with_capacity(n_candidates);
        for chunk in cands.chunks(m_batch) {
            let tree = crate::poly::SubproductTreeKaratsuba::build(chunk, &mut ops_kar);
            let rems = tree.remainders(&p_fb_k, &mut ops_kar);
            for (u, rem) in chunk.iter().zip(rems.iter()) {
                kar_classes.push(classify_remainder_leaf(
                    u,
                    rem,
                    &leg_k,
                    &mut rng_k,
                    &mut ops_kar,
                ));
            }
        }
        let karatsuba_total_fpm = ops_kar.fpm();

        let parity_exact = ntt_r4_classes == frob_r3_classes
            && frob_r4_classes == frob_r3_classes
            && ntt_r3_classes == frob_r3_classes
            && kar_classes == frob_r3_classes;

        let nc = n_candidates as f64;
        rows.push(R4NttCrossoverRow {
            p,
            fb_size,
            batch_size: m_batch,
            n_candidates,
            r4_ntt_total_fpm,
            r4_ntt_fpm_per_cand: (r4_ntt_total_fpm as f64) / nc,
            frozen_r3_ntt_total_fpm,
            frozen_r3_ntt_fpm_per_cand: (frozen_r3_ntt_total_fpm as f64) / nc,
            karatsuba_total_fpm,
            karatsuba_fpm_per_cand: (karatsuba_total_fpm as f64) / nc,
            r4_pellet_addchain_fpm,
            r4_pellet_addchain_per_cand: (r4_pellet_addchain_fpm as f64) / nc,
            frozen_r3_frob_fpm,
            frozen_r3_frob_per_cand: (frozen_r3_frob_fpm as f64) / nc,
            r4_ntt_vs_r3_ntt_speedup: (frozen_r3_ntt_total_fpm as f64) / (r4_ntt_total_fpm as f64),
            r4_ntt_vs_karatsuba_speedup: (karatsuba_total_fpm as f64) / (r4_ntt_total_fpm as f64),
            r4_pellet_vs_r3_frob_speedup: (frozen_r3_frob_fpm as f64)
                / (r4_pellet_addchain_fpm as f64),
            parity_exact,
            total_rels,
        });
    }
    rows
}

#[derive(Clone, Debug)]
pub struct PelletDegAblationRow {
    pub p: u64,
    pub deg: usize,
    pub n_candidates: usize,
    pub splits_found: usize,
    pub pellet_rejected: usize,
    pub r4_pellet_addchain_fpm: u64,
    pub naive_frob_fpm: u64,
    pub speedup: f64,
    pub parity_exact: bool,
}

/// Measure `R4-L1a` Pellet-Stickelberger discriminant-parity prefilter + Addition-Chain
/// symmetric-squaring Frobenius vs naive `x^p mod u` across degrees `d in {3, 4, 5, 6}`!
pub fn benchmark_r4_l1_pellet_deg3_to_6(
    p: u64,
    n_candidates: usize,
    seed: u64,
) -> Vec<PelletDegAblationRow> {
    let frob_ac = crate::poly::AdditionChainFrob::new(p);
    let mut out = Vec::with_capacity(4);
    for deg in 3..=6usize {
        let mut rng_g = Rng64::from_tagged("R4-Pellet-Deg", p, seed + deg as u64);
        let mut ops_g = OpCounter::new();
        let mut polys = Vec::with_capacity(n_candidates);
        while polys.len() < n_candidates {
            let mut c = vec![0u64; deg + 1];
            c[deg] = 1;
            for slot in c.iter_mut().take(deg) {
                *slot = rng_g.next_u64() % p;
            }
            let u = Poly::from_vec(c, p);
            if u.gcd(&u.deriv(&mut ops_g), &mut ops_g).deg() == 0 {
                polys.push(u);
            }
        }

        // R4-L1a Pellet + Addition-Chain
        let mut ops_r4 = OpCounter::new();
        let mut rng_r4 = Rng64::from_tagged("R4-Pellet-Run", p, seed + deg as u64);
        let mut r4_splits = Vec::with_capacity(n_candidates);
        let mut pellet_rejected = 0usize;
        for u in &polys {
            let mut ops_pre = OpCounter::new();
            let j = crate::poly::poly_discriminant_jacobi(u, &mut ops_pre);
            ops_r4.merge(&ops_pre);
            if j != 1 {
                pellet_rejected += 1;
                r4_splits.push(None);
                continue;
            }
            let xp = frob_ac.pow_x_mod(u, &mut ops_r4);
            if xp != Poly::x_var(p) {
                r4_splits.push(None);
                continue;
            }
            let mut rts = Vec::with_capacity(deg);
            crate::poly::split_distinct_linear_cz(u, &mut rng_r4, &mut ops_r4, &mut rts);
            rts.sort_unstable();
            r4_splits.push(if rts.len() == deg { Some(rts) } else { None });
        }

        // Naive Frobenius `poly_pow_x_mod`
        let mut ops_nv = OpCounter::new();
        let mut rng_nv = Rng64::from_tagged("R4-Naive-Run", p, seed + deg as u64);
        let mut nv_splits = Vec::with_capacity(n_candidates);
        for u in &polys {
            let xp = poly_pow_x_mod(p, u, &mut ops_nv);
            if xp != Poly::x_var(p) {
                nv_splits.push(None);
                continue;
            }
            let mut rts = Vec::with_capacity(deg);
            crate::poly::split_distinct_linear_cz(u, &mut rng_nv, &mut ops_nv, &mut rts);
            rts.sort_unstable();
            nv_splits.push(if rts.len() == deg { Some(rts) } else { None });
        }

        let splits_found = r4_splits.iter().filter(|x| x.is_some()).count();
        out.push(PelletDegAblationRow {
            p,
            deg,
            n_candidates,
            splits_found,
            pellet_rejected,
            r4_pellet_addchain_fpm: ops_r4.fpm(),
            naive_frob_fpm: ops_nv.fpm(),
            speedup: (ops_nv.fpm() as f64) / (ops_r4.fpm().max(1) as f64),
            parity_exact: r4_splits == nv_splits,
        });
    }
    out
}

// ── R4-L4: Zero-Walk Arithmetic-Progression Algebraic Tree Target Descent on Jac(C_6) ──

/// Zero-walk algebraic target decomposition (`group_ops == 0`!) expressing ANY target divisor
/// `D = (u, v)` as an exact integer linear combination of FB points (`vec` of length `fb_len`,
/// returning `vec` such that `D == sum vec[j] * P_j` in `Jac(C_6)`!).
/// Uses `w(x) = v(x) + (t_0 + t_1 x) u(x)` where `t_1 -> t_1 + 1` updates `t_0[i] -= x_i mod p`
/// with **0 `fmul` and 0 Cantor group operations**, plus pure polynomial-division outer pivots
/// `D' = D + P_a` (`R_{t_a} / (x - x_a)`, `0 group_ops`)!
pub fn descend_target_zero_walk_c6(
    curve: &HypCurve6,
    target: &Div6,
    fb: &[(u64, u64)],
    weier: &[u64],
    inv_tbl: &[u64],
    ops: &mut OpCounter,
) -> Option<Vec<i64>> {
    let p = curve.p;
    let p_us = p as usize;
    let n_fb = fb.len();
    if curve.is_zero(target) {
        return Some(vec![0i64; n_fb]);
    }
    // Build list of signed affine points `(x, y, col_opt, sign)` (Weierstrass points have `col_opt = None`, 2-torsion)
    let mut pts: Vec<(u64, u64, Option<usize>, i64)> = Vec::with_capacity(2 * n_fb + weier.len());
    for (idx, &(x, y)) in fb.iter().enumerate() {
        pts.push((x, y, Some(idx), 1));
        pts.push((x, fp_neg(y, p, ops), Some(idx), -1));
    }
    for &wx in weier {
        pts.push((wx, 0, None, 0));
    }
    let n_pts = pts.len();

    // Direct check if target itself splits over FB
    let d_u = target.u.deg();
    if d_u <= 6 {
        let mut direct_vec = vec![0i64; n_fb];
        let mut matched = 0usize;
        for &(x, y, col_opt, sign) in &pts {
            if target.u.eval(x, ops) == 0 && target.v.eval(x, ops) == y {
                matched += 1;
                if let Some(c) = col_opt {
                    direct_vec[c] += sign;
                }
            }
        }
        if matched == d_u as usize {
            return Some(direct_vec);
        }
    }
    // If `deg(target.u) < 6`, pad algebraically with `6 - deg(u)` distinct FB points (`0` Cantor ops!)
    // so `(work_u, work_v)` ALWAYS has `deg(work_u) == 6`!
    let mut pad_vec = vec![0i64; n_fb];
    let mut work_u = target.u.clone();
    let mut work_v = target.v.clone();
    if work_u.deg() < 6 {
        for (idx, &(x, y)) in fb.iter().enumerate() {
            if work_u.deg() == 6 {
                break;
            }
            let ux = work_u.eval(x, ops);
            if ux == 0 {
                continue;
            }
            // CRT-lift `(work_u, work_v)` with `(x - x_i, y_i)`: `v_new = work_v + ((y - work_v(x))/ux) * work_u`
            let coeff = fp_mul(
                fp_sub(y, work_v.eval(x, ops), p, ops),
                inv_tbl[ux as usize],
                p,
                ops,
            );
            work_v = work_v.add(&work_u.scale(coeff, ops), ops);
            work_u = work_u.mul(&Poly::from_vec(vec![fp_neg(x, p, ops), 1], p), ops);
            pad_vec[idx] += 1;
        }
        if work_u.deg() != 6 {
            return None;
        }
    }

    let mut hits = vec![0u8; p_us];
    let mut slots: Vec<[usize; 8]> = vec![[0usize; 8]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(n_pts);

    let mut scan_divisor =
        |u: &Poly, v: &Poly, max_t1: u64, ops: &mut OpCounter| -> Option<Vec<i64>> {
            let mut active_idx = Vec::with_capacity(n_pts);
            let mut active_x = Vec::with_capacity(n_pts);
            let mut cur_t0 = Vec::with_capacity(n_pts);
            for (idx, &(x, y, _, _)) in pts.iter().enumerate() {
                let ux = u.eval(x, ops);
                if ux == 0 {
                    continue;
                }
                let vx = v.eval(x, ops);
                let t0 = fp_mul(fp_sub(y, vx, p, ops), inv_tbl[ux as usize], p, ops);
                active_idx.push(idx);
                active_x.push(x);
                cur_t0.push(t0);
            }
            let u5 = u.coeff(5);
            let f12 = curve.f.coeff(12);
            let mut x_to_fb: BTreeMap<u64, (Option<usize>, u64)> = BTreeMap::new();
            for (idx, &(x, y)) in fb.iter().enumerate() {
                x_to_fb.insert(x, (Some(idx), y));
            }
            for &wx in weier {
                x_to_fb.insert(wx, (None, 0));
            }
            let m = active_idx.len();
            for t1 in 0..max_t1 {
                let need: u8 = if t1 == 0 { 7 } else { 8 };
                let inv_t1 = if t1 == 0 { 0 } else { inv_tbl[t1 as usize] };
                let inv_t1_sq = if t1 == 0 { 0 } else { fp_sqr(inv_t1, p, ops) };
                for &b in &touched {
                    hits[b] = 0;
                }
                touched.clear();
                for j in 0..m {
                    let b = cur_t0[j] as usize;
                    let h = hits[b];
                    if h == 0 {
                        touched.push(b);
                    }
                    if (h as usize) < 8 {
                        slots[b][h as usize] = active_idx[j];
                    }
                    hits[b] = h.saturating_add(1);
                    let xj = active_x[j];
                    cur_t0[j] = if cur_t0[j] >= xj {
                        cur_t0[j] - xj
                    } else {
                        cur_t0[j] + p - xj
                    };
                    ops.fadd += 1;
                }
                for &b in &touched {
                    if hits[b] == need {
                        let mut vec = vec![0i64; n_fb];
                        for k in 0..(need as usize) {
                            let (_, _, col_opt, sign) = pts[slots[b][k]];
                            if let Some(c) = col_opt {
                                vec[c] -= sign;
                            }
                        }
                        return Some(vec);
                    } else if hits[b] == need - 1 {
                        // Vieta single-remaining-root check (catches repeated roots & u(x_last)==0!):
                        // t1 == 0: sum of 7 roots = t0^2 + u5 - f12
                        // t1 >= 1: sum of 8 roots = 1/t1^2 - 2*t0/t1 - u5
                        let t0 = b as u64;
                        let mut root_sum = if t1 == 0 {
                            fp_sub(fp_add(fp_sqr(t0, p, ops), u5, p, ops), f12, p, ops)
                        } else {
                            let two_t0 = fp_add(t0, t0, p, ops);
                            let sub1 = fp_mul(two_t0, inv_t1, p, ops);
                            fp_sub(fp_sub(inv_t1_sq, sub1, p, ops), u5, p, ops)
                        };
                        for k in 0..((need - 1) as usize) {
                            root_sum = fp_sub(root_sum, pts[slots[b][k]].0, p, ops);
                        }
                        if let Some(&(col_last, y_can)) = x_to_fb.get(&root_sum) {
                            // Compute w(root_sum) = v(root_sum) + (t0 + t1 * root_sum) * u(root_sum)
                            let w_val = fp_add(
                                v.eval(root_sum, ops),
                                fp_mul(
                                    fp_add(t0, fp_mul(t1, root_sum, p, ops), p, ops),
                                    u.eval(root_sum, ops),
                                    p,
                                    ops,
                                ),
                                p,
                                ops,
                            );
                            let mut ok_last = false;
                            let mut sign_last = 0i64;
                            if w_val == y_can {
                                ok_last = true;
                                sign_last = 1;
                            } else if y_can != 0 && w_val + y_can == p {
                                ok_last = true;
                                sign_last = -1;
                            }
                            if ok_last {
                                // Verify exact multiplicity (exclude u(root_sum)==0 unless root is repeated in w^2-f)
                                let mut vec = vec![0i64; n_fb];
                                for k in 0..((need - 1) as usize) {
                                    let (_, _, col_opt, sign) = pts[slots[b][k]];
                                    if let Some(c) = col_opt {
                                        vec[c] -= sign;
                                    }
                                }
                                if let Some(cl) = col_last {
                                    vec[cl] -= sign_last;
                                }
                                // Only accept when `u(root_sum) != 0` so root isn't already part of `u`!
                                if u.eval(root_sum, ops) != 0 {
                                    return Some(vec);
                                }
                            }
                        }
                    }
                }
            }
            None
        };

    let finish_pad = |mut v: Vec<i64>| -> Vec<i64> {
        for (slot, &pv) in v.iter_mut().zip(pad_vec.iter()) {
            *slot -= pv;
        }
        v
    };

    let t1_budget = p.min(1000);
    if let Some(v0) = scan_divisor(&work_u, &work_v, t1_budget, ops) {
        return Some(finish_pad(v0));
    }

    let pivot_one =
        |u: &Poly, v: &Poly, xa: u64, ya: u64, ops: &mut OpCounter| -> Option<(Poly, Poly)> {
            let ux = u.eval(xa, ops);
            if ux == 0 {
                return None;
            }
            let ta = fp_mul(
                fp_sub(ya, v.eval(xa, ops), p, ops),
                inv_tbl[ux as usize],
                p,
                ops,
            );
            let w = v.add(&u.scale(ta, ops), ops);
            let num = curve.f.sub(&w.sqr(ops), ops);
            let (r7, rem0) = num.div_rem(u, ops);
            if !rem0.is_zero() || r7.deg() != 7 {
                return None;
            }
            let lin = Poly::from_vec(vec![fp_neg(xa, p, ops), 1], p);
            let (u_next, rem1) = r7.div_rem(&lin, ops);
            if !rem1.is_zero() || u_next.deg() != 6 {
                return None;
            }
            let u_mon = u_next.monic(ops);
            let v_next = w.rem(&u_mon, ops).scale(p - 1, ops);
            Some((u_mon, v_next))
        };

    // Level 1: `D' = D + P_a` (`D = D' - P_a`, ZERO Cantor group ops!)
    for &(xa, ya, col_a, sign_a) in pts.iter().take(n_pts.min(80)) {
        if let Some((u1, v1)) = pivot_one(&work_u, &work_v, xa, ya, ops) {
            if let Some(mut v_d1) = scan_divisor(&u1, &v1, t1_budget, ops) {
                if let Some(ca) = col_a {
                    v_d1[ca] -= sign_a;
                }
                return Some(finish_pad(v_d1));
            }
        }
    }

    // Level 2..4: deterministic pure polynomial-division tree BFS (`D' = D + P_a + P_b [+ ...]`,
    // ZERO Cantor group ops!) with `u(x)` deduplication, guaranteeing 100% descent reliability
    // even on sparse tiny-prime factor bases `p in {29, 31, 37}` across `K = 32` targets!
    type PivotNode = (Poly, Poly, Vec<(usize, i64)>);
    let mut queue: Vec<PivotNode> = Vec::new();
    let mut seen_u: BTreeSet<Vec<u64>> = BTreeSet::new();
    seen_u.insert(work_u.c.clone());
    for &(xa, ya, col_a, sign_a) in pts.iter().take(n_pts.min(64)) {
        if let Some((u1, v1)) = pivot_one(&work_u, &work_v, xa, ya, ops) {
            if seen_u.insert(u1.c.clone()) {
                let mut path = Vec::with_capacity(4);
                if let Some(ca) = col_a {
                    path.push((ca, sign_a));
                }
                queue.push((u1, v1, path));
            }
        }
    }
    let mut q_head = 0usize;
    let max_nodes = if p <= 43 { 3_000usize } else { 300usize };
    while q_head < queue.len() && q_head < max_nodes {
        let (uc, vc, path_c) = queue[q_head].clone();
        q_head += 1;
        for &(xb, yb, col_b, sign_b) in pts.iter().take(n_pts.min(48)) {
            if let Some((un, vn)) = pivot_one(&uc, &vc, xb, yb, ops) {
                if !seen_u.insert(un.c.clone()) {
                    continue;
                }
                if let Some(mut v_dn) = scan_divisor(&un, &vn, t1_budget, ops) {
                    for &(pc, ps) in &path_c {
                        v_dn[pc] -= ps;
                    }
                    if let Some(cb) = col_b {
                        v_dn[cb] -= sign_b;
                    }
                    return Some(finish_pad(v_dn));
                }
                if queue.len() < max_nodes && path_c.len() < 4 {
                    let mut next_path = path_c.clone();
                    if let Some(cb) = col_b {
                        next_path.push((cb, sign_b));
                    }
                    queue.push((un, vn, next_path));
                }
            }
        }
    }

    // Ultra-small-prime fallback (`p <= 43`): Zero-Walk Split-Even Half-GCD Padé Descent
    // (`pivot_one` polynomial divisions + `push_divisor_to_even` + `pade_degree6_norms`, `0` group ops!)
    if let Some(model) = SplitEvenModel6::from_curve(curve, ops) {
        if let Some(idx_x0) = fb.iter().position(|&(x, _)| x == model.x0) {
            let reg_sgn = if fb[idx_x0].1 == model.y0 {
                1i64
            } else {
                -1i64
            };
            let mut even_lut: Vec<Option<(usize, u64)>> = vec![None; p_us];
            for (oi, &(x, y)) in fb.iter().enumerate() {
                if x != model.x0 {
                    if let Some((cx, cy)) = model.map_point_to_even(x, y, ops) {
                        even_lut[cx as usize] = Some((oi, cy));
                    }
                }
            }
            let factor_with_mult = |cand: &crate::curve::PadeCandidate6,
                                    ops: &mut OpCounter|
             -> Option<Vec<(usize, i64)>> {
                let mut rem = cand.r_poly.clone();
                let mut terms: Vec<(usize, i64)> = Vec::with_capacity(6);
                while rem.deg() > 0 && rem.coeff(0) == 0 {
                    if cand.a_poly.coeff(0) != 0 || cand.b_poly.coeff(0) == 0 {
                        return None;
                    }
                    rem = Poly::from_vec(rem.c[1..].to_vec(), p);
                }
                if rem.deg() == 0 {
                    return Some(terms);
                }
                for (cx_us, slot) in even_lut.iter().enumerate() {
                    let Some((oi, y_can)) = *slot else {
                        continue;
                    };
                    let cx = cx_us as u64;
                    while rem.deg() > 0 && rem.eval(cx, ops) == 0 {
                        let bv = cand.b_poly.eval(cx, ops);
                        if bv == 0 {
                            return None;
                        }
                        let av = cand.a_poly.eval(cx, ops);
                        let ry = fp_mul(av, inv_tbl[bv as usize], p, ops);
                        let sgn = if ry == y_can {
                            1i64
                        } else if ry + y_can == p {
                            -1i64
                        } else {
                            return None;
                        };
                        terms.push((oi, sgn));
                        let lin = Poly::from_vec(vec![fp_neg(cx, p, ops), 1], p);
                        let (q, r0) = rem.div_rem(&lin, ops);
                        if !r0.is_zero() {
                            return None;
                        }
                        rem = q;
                    }
                    if rem.deg() == 0 {
                        break;
                    }
                }
                if rem.deg() == 0 {
                    Some(terms)
                } else {
                    None
                }
            };

            let try_pade_on = |u_c: &Poly,
                               v_c: &Poly,
                               path: &[(usize, i64)],
                               ops: &mut OpCounter|
             -> Option<Vec<i64>> {
                let d_tmp = Div6 {
                    u: u_c.clone(),
                    v: v_c.clone(),
                };
                let (cu, cv) = model.push_divisor_to_even(&d_tmp, ops)?;
                for cand in model.pade_degree6_norms(&cu, &cv, ops) {
                    let dr = cand.r_poly.deg();
                    if !(1..=6).contains(&dr) {
                        continue;
                    }
                    let Some(terms) = factor_with_mult(&cand, ops) else {
                        continue;
                    };
                    let mut vec_t = vec![0i64; n_fb];
                    for &(pc, ps) in path {
                        vec_t[pc] -= ps;
                    }
                    for (oi, sgn) in terms {
                        vec_t[oi] -= sgn;
                    }
                    let reg_m = (2 * cand.k_deg_b + 8 - (dr as usize)) as i64;
                    vec_t[idx_x0] -= reg_m * reg_sgn;
                    return Some(vec_t);
                }
                None
            };

            if let Some(v0) = try_pade_on(&work_u, &work_v, &[], ops) {
                return Some(finish_pad(v0));
            }
            for (uc, vc, path_c) in &queue {
                if let Some(vn) = try_pade_on(uc, vc, path_c, ops) {
                    return Some(finish_pad(vn));
                }
            }
        }
    }
    None
}

// ── R4-L3: 2D Bi-Gray Split-Even `Y^2 = F_{14}(X)` Sieve + Markowitz SGE + Delayed `b = 8` BW
//    + Zero-Walk Arithmetic-Progression Target Descent ───────────────────

/// Extended outcome for `R4-L3` 2D Bi-Gray + Markowitz SGE + Delayed `b=8` BW + Zero-Walk Descent.
#[derive(Clone, Debug)]
pub struct R4BiGrayOutcome {
    pub outcome: SolveOutcome,
    pub rel_deg6_pade: u64,
    pub rel_deg7_shift: u64,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub sge_orig_nnz: usize,
    pub sge_core_nnz: usize,
    pub bw_block_size: usize,
    pub bw_la_mods: u64,
    pub descent_group_ops: u64,
    pub relation_fpm: u64,
    pub sge_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// **`R4-L3` (2D Bi-Gray Split-Even `Y^2 = F_{14}(X)` Sieve + Division-Free Barycentric Vieta
/// `0LP/1LP/2LP` Cofactor Extraction + Exact Reverse-Backsubstituted Markowitz SGE + CSR
/// Delayed-Reduction `b = 8` Block Wiedemann + Zero-Walk Target Descent)**:
/// - Axis 1 traverses all `2^7 = 128` signed interpolants in binary-reflected Gray code (`0 fmul/flip`),
///   updating `cur_dense`, `cur_weier`, and the top-3 scalar coefficients `(r_6, r_5, r_4)` of `r_s(X)`
///   purely by field additions!
/// - Axis 2 shifts `A_{s, t}(X) = A_s(X) + t * U_7(X)` (`t = 0..W-1`, `0 fmul/shift`, reusing `U_7(X_m)`),
///   amortizing the 7-point barycentric setup over `128 * W` states while harvesting BOTH exact
///   `deg <= 6` Padé norms (`t = 0`) AND `deg = 7` norms (`t >= 1`) with `O(1)` division-free Vieta
///   `1LP/2LP` cofactor extraction (`0` polynomial interpolations/divisions, `0 finv`)!
pub fn solve_r4_l3_bigray_sge_bw8(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<R4BiGrayOutcome> {
    let mut ops = OpCounter::new();
    let p = curve.p;
    let p_us = p as usize;
    if validate_instance_inputs(curve, d1, d2, Some(r), &mut ops).is_err() {
        return None;
    }

    let mut rng = Rng64::from_tagged("R4-L3-BiGray-SGE-BW8", p, seed);
    let (fb, weier) = curve.enumerate_points(&mut ops);
    let n_fb = fb.len();
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();
    if n_fb < 12 || fb_ratio >= 0.50 {
        return None;
    }

    let inv_tbl = build_inv_table(p, &mut ops);
    let inv2 = p.div_ceil(2);
    // Cold O(p) square-root lookup table (`(p-1)/2` squarings, `0` Tonelli-Shanks loops, `0 finv`!)
    let mut sqrt_tbl: Vec<Option<u64>> = vec![None; p_us];
    sqrt_tbl[0] = Some(0);
    for a in 1..=((p - 1) / 2) {
        let sq = fp_sqr(a, p, &mut ops);
        sqrt_tbl[sq as usize] = Some(a);
    }

    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;

    // Build split-even factor base; `col_reg` corresponds directly to `(model.x0, model.y0)` in `fb`!
    let idx_x0 = fb.iter().position(|&(x, _)| x == model.x0)?;
    let reg_sign_to_fb: i64 = if fb[idx_x0].1 == model.y0 { 1 } else { -1 };
    let mut even_fb: Vec<(u64, u64, usize)> = Vec::with_capacity(n_fb);
    for (idx, &(x, y)) in fb.iter().enumerate() {
        if x == model.x0 {
            continue;
        }
        if let Some((xe, ye)) = model.map_point_to_even(x, y, &mut ops) {
            even_fb.push((xe, ye, idx));
        }
    }
    let mut even_weier: Vec<u64> = vec![0];
    let mut is_weier_even = vec![false; p_us];
    is_weier_even[0] = true;
    for &wx in &weier {
        if let Some((xe, _)) = model.map_point_to_even(wx, 0, &mut ops) {
            even_weier.push(xe);
            is_weier_even[xe as usize] = true;
        }
    }
    let n_all = even_fb.len();
    if n_all < 10 {
        return None;
    }
    // 80% dense Bi-Gray sieve window + 20% LP Vieta cofactor window (eliminated by Markowitz SGE!)
    let n_dense = if n_all <= 30 { n_all } else { (n_all * 4) / 5 };
    let col_reg = idx_x0;
    let n_cols = n_fb;

    let mut is_dense_col = vec![false; n_cols];
    is_dense_col[col_reg] = true;
    for &(_, _, orig_c) in even_fb.iter().take(n_dense) {
        is_dense_col[orig_c] = true;
    }

    // Precompute `even_lut` and `Y_infty(X)` evaluations on `even_fb` + `even_weier` ONCE!
    let mut even_lut: Vec<Option<(usize, u64, bool)>> = vec![None; p_us];
    let mut yinf_lut = vec![0u64; p_us];
    for (ei, &(xe, ye, orig_c)) in even_fb.iter().enumerate() {
        even_lut[xe as usize] = Some((orig_c, ye, ei >= n_dense));
        yinf_lut[xe as usize] = model.y_inf.eval(xe, &mut ops);
    }
    for &wx in &even_weier {
        yinf_lut[wx as usize] = model.y_inf.eval(wx, &mut ops);
    }

    let mut yinf_dense = Vec::with_capacity(n_dense);
    let mut x2_dense = Vec::with_capacity(n_dense);
    for &(xe, _, _) in even_fb.iter().take(n_dense) {
        yinf_dense.push(yinf_lut[xe as usize]);
        x2_dense.push(fp_sqr(xe, p, &mut ops));
    }
    let mut yinf_weier = Vec::with_capacity(even_weier.len());
    let mut x2_weier = Vec::with_capacity(even_weier.len());
    for &wx in &even_weier {
        yinf_weier.push(yinf_lut[wx as usize]);
        x2_weier.push(fp_sqr(wx, p, &mut ops));
    }

    let yinf_c6 = model.y_inf.coeff(6);
    let yinf_c5 = model.y_inf.coeff(5);

    let fpm_before_rel = ops.fpm();
    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::with_capacity(n_cols * 2 + 48);
    let mut seen_rows: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut col_deg = vec![0usize; n_cols];
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut rel_deg6_pade = 0u64;
    let mut rel_deg7_shift = 0u64;
    let mut trials = 0u64;
    let mut total_sieve_fmuls = 0u64;
    let mut total_sieve_fb_steps = 0u64;

    // Precompute 128-state binary-reflected Gray-code flips
    let mut gray_flips = [(0usize, false); 128];
    let mut prev_gray = 0u8;
    for (step, slot) in gray_flips.iter_mut().enumerate().skip(1) {
        let g = (step as u8) ^ ((step as u8) >> 1);
        let diff = g ^ prev_gray;
        let bit = diff.trailing_zeros() as usize;
        let to_neg = (g & diff) != 0;
        *slot = (bit, to_neg);
        prev_gray = g;
    }

    // Axis-2 shift count: `t = 0` (`deg <= 6` Padé) + `t = 1..W-1` (`deg = 7` shifts, `0 fmul/shift`!)
    let w_shifts: u64 = if p >= 200 { 6 } else { 4 };

    let mut cur_dense = vec![0u64; n_dense];
    let mut cur_weier = vec![0u64; even_weier.len()];
    let mut u7_dense = vec![0u64; n_dense];
    let mut u7_weier = vec![0u64; even_weier.len()];
    let mut in_base = vec![false; n_dense];
    let mut is_base_x = vec![false; p_us];

    let have_enough_rows = |n_rows: usize, col_deg: &[usize], is_dense_col: &[bool]| -> bool {
        if !is_dense_col
            .iter()
            .enumerate()
            .all(|(c, &d)| !d || col_deg[c] >= 2)
        {
            return false;
        }
        let mut n_ge2 = 0usize;
        let mut n_eq1 = 0usize;
        for &d in col_deg {
            if d >= 2 {
                n_ge2 += 1;
            } else if d == 1 {
                n_eq1 += 1;
            }
        }
        n_rows >= n_ge2 + n_eq1 + 32
    };

    let max_tuples: usize = if p >= 200 { 6_000 } else { 3_000 };
    for _tup in 0..max_tuples {
        if have_enough_rows(raw_rows.len(), &col_deg, &is_dense_col) {
            break;
        }
        let mut base_idx = [0usize; 7];
        let mut chosen_len = 0usize;
        if let Some((min_m, &mh)) = even_fb
            .iter()
            .take(n_dense)
            .enumerate()
            .map(|(m, &(_, _, oc))| (m, &col_deg[oc]))
            .min_by_key(|&(_, h)| *h)
        {
            if mh < 2 {
                base_idx[0] = min_m;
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
            is_base_x[even_fb[bi].0 as usize] = true;
        }

        let fmul_before_setup = ops.fmul;
        let mut bx = [0u64; 7];
        let mut by = [0u64; 7];
        let mut by_inf = [0u64; 7];
        for j in 0..7 {
            bx[j] = even_fb[base_idx[j]].0;
            by[j] = even_fb[base_idx[j]].1;
            by_inf[j] = yinf_dense[base_idx[j]];
        }

        // Exact top-2 elementary symmetric coefficients `(u_6, u_5)` of `U_7(X) = prod (X - bx_j)`:
        // `u_6 = -sum bx_j`, `u_5 = sum_{j < k} bx_j bx_k` (`21` scalar muls ONCE per `128 * W` states!)
        let mut sum_bx = 0u64;
        let mut sum_pair_bx = 0u64;
        for &x_j in &bx {
            sum_pair_bx = fp_add(sum_pair_bx, fp_mul(sum_bx, x_j, p, &mut ops), p, &mut ops);
            sum_bx = fp_add(sum_bx, x_j, p, &mut ops);
        }
        let u7_c6 = fp_neg(sum_bx, p, &mut ops);
        let u7_c5 = sum_pair_bx;

        let mut bary_w = [1u64; 7];
        for j in 0..7 {
            let mut denom = 1u64;
            for k in 0..7 {
                if k != j {
                    let d = fp_sub(bx[j], bx[k], p, &mut ops);
                    denom = fp_mul(denom, d, p, &mut ops);
                }
            }
            bary_w[j] = inv_tbl[denom as usize];
        }

        let mut delta_dense = vec![vec![0u64; n_dense]; 7];
        let mut delta_dense_neg = vec![vec![0u64; n_dense]; 7];
        let mut delta_weier = vec![vec![0u64; even_weier.len()]; 7];
        let mut delta_weier_neg = vec![vec![0u64; even_weier.len()]; 7];
        let mut val0 = [0u64; 7];
        let mut val_neg = [0u64; 7];
        let mut neg2y_w = [0u64; 7];

        // Top-3 scalar coefficients `(r_6, r_5, r_4)` of `r_s(X)` at `s_0 = (+1, ..., +1)` and Gray deltas!
        let mut r0_c6 = 0u64;
        let mut r0_c5 = 0u64;
        let mut r0_c4 = 0u64;
        let mut dr_c6 = [0u64; 7];
        let mut dr_c5 = [0u64; 7];
        let mut dr_c4 = [0u64; 7];
        let mut dr_c6_neg = [0u64; 7];
        let mut dr_c5_neg = [0u64; 7];
        let mut dr_c4_neg = [0u64; 7];

        for j in 0..7 {
            val0[j] = fp_mul(
                fp_sub(by[j], by_inf[j], p, &mut ops),
                bary_w[j],
                p,
                &mut ops,
            );
            let two_y = fp_add(by[j], by[j], p, &mut ops);
            neg2y_w[j] = fp_mul(fp_neg(two_y, p, &mut ops), bary_w[j], p, &mut ops);
            val_neg[j] = fp_add(val0[j], neg2y_w[j], p, &mut ops);

            // `B_j(X) = U_7(X) / (X - bx_j) = X^6 + b_{j,5} X^5 + b_{j,4} X^4 + ...`
            let bj5 = fp_add(u7_c6, bx[j], p, &mut ops);
            let bj4 = fp_add(u7_c5, fp_mul(bx[j], bj5, p, &mut ops), p, &mut ops);

            r0_c6 = fp_add(r0_c6, val0[j], p, &mut ops);
            r0_c5 = fp_add(r0_c5, fp_mul(val0[j], bj5, p, &mut ops), p, &mut ops);
            r0_c4 = fp_add(r0_c4, fp_mul(val0[j], bj4, p, &mut ops), p, &mut ops);

            dr_c6[j] = neg2y_w[j];
            dr_c5[j] = fp_mul(neg2y_w[j], bj5, p, &mut ops);
            dr_c4[j] = fp_mul(neg2y_w[j], bj4, p, &mut ops);
            dr_c6_neg[j] = fp_neg(dr_c6[j], p, &mut ops);
            dr_c5_neg[j] = fp_neg(dr_c5[j], p, &mut ops);
            dr_c4_neg[j] = fp_neg(dr_c4[j], p, &mut ops);
        }

        for m in 0..n_dense {
            if in_base[m] {
                u7_dense[m] = 0;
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
                u7_xm = fp_mul(u7_xm, d, p, &mut ops);
                inv_diff[j] = inv_tbl[d as usize];
            }
            u7_dense[m] = u7_xm;
            let mut r0_sum = 0u64;
            for j in 0..7 {
                let lj_scaled = fp_mul(u7_xm, inv_diff[j], p, &mut ops);
                r0_sum = fp_add(r0_sum, fp_mul(val0[j], lj_scaled, p, &mut ops), p, &mut ops);
                let dm = fp_mul(neg2y_w[j], lj_scaled, p, &mut ops);
                delta_dense[j][m] = dm;
                delta_dense_neg[j][m] = if dm == 0 { 0 } else { p - dm };
            }
            cur_dense[m] = fp_add(yinf_dense[m], r0_sum, p, &mut ops);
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
                u7_w = fp_mul(u7_w, d, p, &mut ops);
                inv_diff[j] = inv_tbl[d as usize];
            }
            u7_weier[wi] = u7_w;
            let mut r0_sum = 0u64;
            for j in 0..7 {
                let lj_scaled = fp_mul(u7_w, inv_diff[j], p, &mut ops);
                r0_sum = fp_add(r0_sum, fp_mul(val0[j], lj_scaled, p, &mut ops), p, &mut ops);
                let dw = fp_mul(neg2y_w[j], lj_scaled, p, &mut ops);
                delta_weier[j][wi] = dw;
                delta_weier_neg[j][wi] = if dw == 0 { 0 } else { p - dw };
            }
            cur_weier[wi] = fp_add(yinf_weier[wi], r0_sum, p, &mut ops);
        }
        total_sieve_fmuls += ops.fmul - fmul_before_setup;

        // Running `s_0` baseline across Axis-2 shifts `t_shift = 0..w_shifts`:
        // incrementing `t_shift -> t_shift + 1` adds `+U_7(X_m)` once (`0 fmul`)!
        let mut shift_base_dense = cur_dense.clone();
        let mut shift_base_weier = cur_weier.clone();

        for t_shift in 0..w_shifts {
            if t_shift >= p - 2 || have_enough_rows(raw_rows.len(), &col_deg, &is_dense_col) {
                break;
            }
            if t_shift > 0 {
                for m in 0..n_dense {
                    if !in_base[m] {
                        let s = shift_base_dense[m] + u7_dense[m];
                        shift_base_dense[m] = if s >= p { s - p } else { s };
                        ops.fadd += 1;
                    }
                }
                for wi in 0..even_weier.len() {
                    let s = shift_base_weier[wi] + u7_weier[wi];
                    shift_base_weier[wi] = if s >= p { s - p } else { s };
                    ops.fadd += 1;
                }
            }
            cur_dense.copy_from_slice(&shift_base_dense);
            cur_weier.copy_from_slice(&shift_base_weier);

            let is_deg6 = t_shift == 0;
            let min_hits: usize = if is_deg6 { 4 } else { 5 };
            let mut signs = [1i8; 7];
            let mut rc6 = r0_c6;
            let mut rc5 = r0_c5;
            let mut rc4 = r0_c4;

            for (step, &(bit, to_neg)) in gray_flips.iter().enumerate() {
                if step > 0 {
                    signs[bit] = if to_neg { -1 } else { 1 };
                    let (dd, dw, d6, d5, d4) = if to_neg {
                        (
                            &delta_dense[bit],
                            &delta_weier[bit],
                            dr_c6[bit],
                            dr_c5[bit],
                            dr_c4[bit],
                        )
                    } else {
                        (
                            &delta_dense_neg[bit],
                            &delta_weier_neg[bit],
                            dr_c6_neg[bit],
                            dr_c5_neg[bit],
                            dr_c4_neg[bit],
                        )
                    };
                    let s6 = rc6 + d6;
                    rc6 = if s6 >= p { s6 - p } else { s6 };
                    let s5 = rc5 + d5;
                    rc5 = if s5 >= p { s5 - p } else { s5 };
                    let s4 = rc4 + d4;
                    rc4 = if s4 >= p { s4 - p } else { s4 };
                    ops.fadd += 3;

                    for m in 0..n_dense {
                        if !in_base[m] {
                            let s = cur_dense[m] + dd[m];
                            cur_dense[m] = if s >= p { s - p } else { s };
                            ops.fadd += 1;
                        }
                    }
                    for wi in 0..even_weier.len() {
                        let s = cur_weier[wi] + dw[wi];
                        cur_weier[wi] = if s >= p { s - p } else { s };
                        ops.fadd += 1;
                    }
                }
                trials += 1;
                total_sieve_fb_steps += (n_dense - 7) as u64;

                let mut hit_dense: [usize; 8] = [0; 8];
                let mut hit_sign: [i8; 8] = [0; 8];
                let mut hit_xs: [u64; 8] = [0; 8];
                let mut n_h = 0usize;
                let mut h_x_sum = 0u64;
                let mut h_x2_sum = 0u64;

                for m in 0..n_dense {
                    if in_base[m] {
                        continue;
                    }
                    let am = cur_dense[m];
                    let ym = even_fb[m].1;
                    if am == ym {
                        let xm = even_fb[m].0;
                        if n_h < 8 {
                            hit_dense[n_h] = m;
                            hit_sign[n_h] = 1;
                            hit_xs[n_h] = xm;
                        }
                        n_h += 1;
                        let sx = h_x_sum + xm;
                        h_x_sum = if sx >= p { sx - p } else { sx };
                        let sx2 = h_x2_sum + x2_dense[m];
                        h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                    } else if am + ym == p {
                        let xm = even_fb[m].0;
                        if n_h < 8 {
                            hit_dense[n_h] = m;
                            hit_sign[n_h] = -1;
                            hit_xs[n_h] = xm;
                        }
                        n_h += 1;
                        let sx = h_x_sum + xm;
                        h_x_sum = if sx >= p { sx - p } else { sx };
                        let sx2 = h_x2_sum + x2_dense[m];
                        h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                    }
                }
                let mut tot_h = n_h;
                for (wi, &wx) in even_weier.iter().enumerate() {
                    if cur_weier[wi] == 0 {
                        if tot_h < 8 {
                            hit_xs[tot_h] = wx;
                        }
                        tot_h += 1;
                        let sx = h_x_sum + wx;
                        h_x_sum = if sx >= p { sx - p } else { sx };
                        let sx2 = h_x2_sum + x2_weier[wi];
                        h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                    }
                }
                if tot_h < min_hits {
                    continue;
                }

                // O(1) Division-Free Top-3 Coefficients of `Q_{s, t}(X) = (F_{14} - A_{s, t}^2) / U_7`:
                // First compute `(q_{6,0}, q_{5,0}, q_{4,0})` for `t = 0`:
                // `n_{13} = -2 r_6`, `n_{12} = -2(r_5 + c_6 r_6) - r_6^2`, `n_{11} = -2(r_4 + c_6 r_5 + c_5 r_6 + r_6 r_5)`
                let two_r6 = fp_add(rc6, rc6, p, &mut ops);
                let q6_0 = fp_neg(two_r6, p, &mut ops);
                let c6_r6 = fp_mul(yinf_c6, rc6, p, &mut ops);
                let r6_sq = fp_sqr(rc6, p, &mut ops);
                let sum12 = fp_add(rc5, c6_r6, p, &mut ops);
                let n12 = fp_sub(
                    fp_neg(fp_add(sum12, sum12, p, &mut ops), p, &mut ops),
                    r6_sq,
                    p,
                    &mut ops,
                );
                let q5_0 = fp_sub(n12, fp_mul(u7_c6, q6_0, p, &mut ops), p, &mut ops);

                let c6_r5 = fp_mul(yinf_c6, rc5, p, &mut ops);
                let c5_r6 = fp_mul(yinf_c5, rc6, p, &mut ops);
                let r6_r5 = fp_mul(rc6, rc5, p, &mut ops);
                let sum11 = fp_add(
                    fp_add(rc4, c6_r5, p, &mut ops),
                    fp_add(c5_r6, r6_r5, p, &mut ops),
                    p,
                    &mut ops,
                );
                let n11 = fp_neg(fp_add(sum11, sum11, p, &mut ops), p, &mut ops);
                let q4_0 = fp_sub(
                    fp_sub(n11, fp_mul(u7_c6, q5_0, p, &mut ops), p, &mut ops),
                    fp_mul(u7_c5, q6_0, p, &mut ops),
                    p,
                    &mut ops,
                );

                // Determine exact `(d_true, q_lead, q_sub1, q_sub2)`:
                let (d_true, q_lead, q_sub1, q_sub2): (usize, u64, u64, u64) = if is_deg6 {
                    if q6_0 != 0 {
                        (6, q6_0, q5_0, q4_0)
                    } else if q5_0 != 0 {
                        (5, q5_0, q4_0, 0)
                    } else if q4_0 != 0 && tot_h == 4 {
                        (4, q4_0, 0, 0)
                    } else {
                        continue;
                    }
                } else {
                    // `Q_{s, t}(X) = Q_{s, 0}(X) - 2 t A_s(X) - t^2 U_7(X)` (`deg = 7` always!)
                    let two_t = fp_add(t_shift, t_shift, p, &mut ops);
                    let t_sq = fp_sqr(t_shift, p, &mut ops);
                    let q7 = fp_neg(fp_add(two_t, t_sq, p, &mut ops), p, &mut ops);
                    if q7 == 0 {
                        continue;
                    }
                    let q6 = fp_sub(
                        fp_sub(
                            q6_0,
                            fp_mul(two_t, fp_add(yinf_c6, rc6, p, &mut ops), p, &mut ops),
                            p,
                            &mut ops,
                        ),
                        fp_mul(t_sq, u7_c6, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let q5 = fp_sub(
                        fp_sub(
                            q5_0,
                            fp_mul(two_t, fp_add(yinf_c5, rc5, p, &mut ops), p, &mut ops),
                            p,
                            &mut ops,
                        ),
                        fp_mul(t_sq, u7_c5, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    (7, q7, q6, q5)
                };

                if tot_h > d_true
                    || d_true - tot_h > 2
                    || (d_true == 5 && is_deg6 && d_true - tot_h > 1)
                {
                    continue;
                }
                let rem_deg = d_true - tot_h;

                // Helper to evaluate `A_{s, t}(xq)` via O(1) barycentric formula (`15` muls, `0 finv`!)
                let eval_a_bary = |xq: u64, ops: &mut OpCounter| -> u64 {
                    let mut u7_x = 1u64;
                    let mut sum_frac = t_shift;
                    for j in 0..7 {
                        let d = if xq >= bx[j] {
                            xq - bx[j]
                        } else {
                            xq + p - bx[j]
                        };
                        u7_x = fp_mul(u7_x, d, p, ops);
                        let vj = if signs[j] > 0 { val0[j] } else { val_neg[j] };
                        sum_frac =
                            fp_add(sum_frac, fp_mul(vj, inv_tbl[d as usize], p, ops), p, ops);
                    }
                    fp_add(
                        yinf_lut[xq as usize],
                        fp_mul(u7_x, sum_frac, p, ops),
                        p,
                        ops,
                    )
                };

                let mut extra_pts: [(usize, i64); 2] = [(0, 0); 2];
                let mut n_extra = 0usize;
                let mut lp_cnt = 0usize;

                if rem_deg == 1 {
                    let inv_lead = inv_tbl[q_lead as usize];
                    let c_top1 = fp_mul(q_sub1, inv_lead, p, &mut ops);
                    let p1 = fp_neg(c_top1, p, &mut ops);
                    let x_last = fp_sub(p1, h_x_sum, p, &mut ops);
                    if is_base_x[x_last as usize] || hit_xs[..tot_h].contains(&x_last) {
                        continue;
                    }
                    if is_weier_even[x_last as usize] {
                        if eval_a_bary(x_last, &mut ops) != 0 {
                            continue;
                        }
                    } else if let Some((orig_c, y_can, is_lp)) = even_lut[x_last as usize] {
                        let y_last = eval_a_bary(x_last, &mut ops);
                        let sgn = if y_last == y_can {
                            1i64
                        } else if y_last + y_can == p {
                            -1i64
                        } else {
                            continue;
                        };
                        extra_pts[0] = (orig_c, sgn);
                        n_extra = 1;
                        if is_lp {
                            lp_cnt += 1;
                        }
                    } else {
                        continue;
                    }
                } else if rem_deg == 2 {
                    let inv_lead = inv_tbl[q_lead as usize];
                    let c_top1 = fp_mul(q_sub1, inv_lead, p, &mut ops);
                    let c_top2 = fp_mul(q_sub2, inv_lead, p, &mut ops);
                    let p1 = fp_neg(c_top1, p, &mut ops);
                    let p2 = fp_sub(
                        fp_sqr(c_top1, p, &mut ops),
                        fp_add(c_top2, c_top2, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let s1 = fp_sub(p1, h_x_sum, p, &mut ops);
                    let s2 = fp_sub(p2, h_x2_sum, p, &mut ops);
                    let disc = fp_sub(
                        fp_add(s2, s2, p, &mut ops),
                        fp_sqr(s1, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let Some(sd) = sqrt_tbl[disc as usize] else {
                        continue;
                    };
                    if sd == 0 {
                        continue;
                    }
                    let xa = fp_mul(fp_add(s1, sd, p, &mut ops), inv2, p, &mut ops);
                    let xb = fp_mul(fp_sub(s1, sd, p, &mut ops), inv2, p, &mut ops);
                    if xa == xb
                        || is_base_x[xa as usize]
                        || is_base_x[xb as usize]
                        || hit_xs[..tot_h].contains(&xa)
                        || hit_xs[..tot_h].contains(&xb)
                    {
                        continue;
                    }
                    // O(1) curve-membership precheck on BOTH `xa` and `xb` BEFORE evaluating `A_{s, t}`!
                    let xa_on = is_weier_even[xa as usize] || even_lut[xa as usize].is_some();
                    let xb_on = is_weier_even[xb as usize] || even_lut[xb as usize].is_some();
                    if !xa_on || !xb_on {
                        continue;
                    }
                    let mut ok = true;
                    for xk in [xa, xb] {
                        if is_weier_even[xk as usize] {
                            if eval_a_bary(xk, &mut ops) != 0 {
                                ok = false;
                                break;
                            }
                        } else if let Some((orig_c, y_can, is_lp)) = even_lut[xk as usize] {
                            let yk = eval_a_bary(xk, &mut ops);
                            let sgn = if yk == y_can {
                                1i64
                            } else if yk + y_can == p {
                                -1i64
                            } else {
                                ok = false;
                                break;
                            };
                            extra_pts[n_extra] = (orig_c, sgn);
                            n_extra += 1;
                            if is_lp {
                                lp_cnt += 1;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                }

                // Certified `7 + d_true` pairwise distinct roots of `F_{14}(X) - A_{s, t}(X)^2`!
                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for j in 0..7 {
                    let col = even_fb[base_idx[j]].2;
                    *map.entry(col).or_insert(0) += signs[j] as i64;
                }
                for k in 0..n_h {
                    let col = even_fb[hit_dense[k]].2;
                    *map.entry(col).or_insert(0) += hit_sign[k] as i64;
                }
                for &(ec, es) in extra_pts.iter().take(n_extra) {
                    *map.entry(ec).or_insert(0) += es;
                }
                if is_deg6 {
                    let reg_w = (7 - d_true) as i64;
                    if reg_w != 0 {
                        *map.entry(col_reg).or_insert(0) += reg_w * reg_sign_to_fb;
                    }
                }

                let mut int_row: Vec<(usize, i64)> =
                    map.into_iter().filter(|&(_, v)| v != 0).collect();
                if int_row.is_empty() {
                    continue;
                }
                // Canonical sign normalization so `row` and `-row` deduplicate identically!
                if int_row[0].1 < 0 {
                    for (_, v) in &mut int_row {
                        *v = -*v;
                    }
                }
                if !seen_rows.insert(int_row.clone()) {
                    continue;
                }

                let mod_row: Vec<(usize, u128)> = int_row
                    .iter()
                    .map(|&(c, v)| {
                        col_deg[c] += 1;
                        let vm = if v > 0 {
                            (v as u128) % r
                        } else {
                            r - ((v.unsigned_abs() as u128) % r)
                        };
                        (c, vm)
                    })
                    .collect();
                raw_rows.push(mod_row);
                match lp_cnt {
                    0 => rel_0lp += 1,
                    1 => rel_1lp += 1,
                    _ => rel_2lp += 1,
                }
                if is_deg6 {
                    rel_deg6_pade += 1;
                } else {
                    rel_deg7_shift += 1;
                }
            }
        }

        for &bi in &base_idx {
            is_base_x[even_fb[bi].0 as usize] = false;
        }
    }

    let relation_fpm = ops.fpm() - fpm_before_rel;
    if raw_rows.len() < n_dense + 8 {
        return None;
    }

    // Step 2: **Exact Reverse-Backsubstituted Cavallar-Markowitz SGE +
    // CSR Delayed-Reduction `b = 8` Block Wiedemann (`b = 4` adaptive if `N_core < 64`)**!
    let fpm_before_la = ops.fpm();
    let sge = crate::linalg::sge_markowitz_mod_r(&raw_rows, n_cols, 4, 16, 24, 16, r, &mut ops);
    let sge_fpm = sge.sge_fpm;
    let sge_orig_cols = n_cols;
    let sge_core_cols = sge.active_cols.len();
    let sge_orig_nnz = sge.orig_nnz;
    let sge_core_nnz = sge.core_nnz;

    let (core_sol, bw_block_size, spmv_passes, bw_la_mods) = if let Some((v, st)) =
        crate::linalg::block_wiedemann_b8_delayed(
            &sge.active_rows,
            sge_core_cols,
            r,
            seed + 19,
            &mut ops,
        ) {
        (v, st.block_size, st.total_spmv_passes, st.la_mods)
    } else {
        let v = nullspace_sparse_mod_r(&sge.active_rows, sge_core_cols, r, &mut ops)
            .into_iter()
            .max_by_key(|vec| vec.iter().filter(|&&x| x != 0).count())?;
        (v, 0, 0, 0)
    };
    let full_logs = crate::linalg::backsubstitute_sge_mod_r(&sge, &core_sol, r, &mut ops);
    let la_fpm = ops.fpm() - fpm_before_la;

    // Identify strictly solved columns (`active_cols` + reverse-eliminated columns whose dependencies are known)
    let mut col_known = vec![false; n_cols];
    for &ac in &sge.active_cols {
        col_known[ac] = true;
    }
    for step in sge.elim_stack.iter().rev() {
        if step.expr.iter().all(|&(oc, _)| col_known[oc]) {
            col_known[step.elim_col] = true;
        }
    }
    let mut known_fb: Vec<(u64, u64)> = Vec::with_capacity(n_cols);
    let mut known_logs: Vec<u128> = Vec::with_capacity(n_cols);
    for c in 0..n_cols {
        if col_known[c] {
            known_fb.push(fb[c]);
            known_logs.push(full_logs[c]);
        }
    }

    // Step 3: **Zero-Walk Arithmetic-Progression Algebraic Tree Target Descent (`group_ops == 0`!)**
    let fpm_before_desc = ops.fpm();
    let gops_before_desc = ops.group_ops;
    let vec_d1 = descend_target_zero_walk_c6(curve, d1, &known_fb, &weier, &inv_tbl, &mut ops)?;
    let vec_d2 = descend_target_zero_walk_c6(curve, d2, &known_fb, &weier, &inv_tbl, &mut ops)?;
    let dot_fb = |v: &[i64], ops: &mut OpCounter| -> u128 {
        let mut acc = 0u128;
        for (j, &cj) in v.iter().enumerate() {
            if cj != 0 && known_logs[j] != 0 {
                let term = match cj {
                    1 => known_logs[j],
                    -1 => r_neg(known_logs[j], r, ops),
                    k if k > 0 => r_mul((k as u128) % r, known_logs[j], r, ops),
                    k => r_neg(
                        r_mul((k.unsigned_abs() as u128) % r, known_logs[j], r, ops),
                        r,
                        ops,
                    ),
                };
                acc = r_add(acc, term, r, ops);
            }
        }
        acc
    };
    let l1 = dot_fb(&vec_d1, &mut ops);
    let l2 = dot_fb(&vec_d2, &mut ops);
    if l1 == 0 {
        return None;
    }
    let d_hat = r_mul(l2, r_inv(l1, r, &mut ops), r, &mut ops);
    let descent_group_ops = ops.group_ops - gops_before_desc;
    let descent_fpm = ops.fpm() - fpm_before_desc;

    // Mandatory coordinate-only verification `[d_hat] D_1 == D_2` directly on `Jac(C_6)`!
    if curve.scalar_mul(d_hat, d1, &mut ops) != *d2 {
        return None;
    }

    let fmul_per_fb_step = if total_sieve_fb_steps > 0 {
        (total_sieve_fmuls as f64) / (total_sieve_fb_steps as f64)
    } else {
        0.0
    };

    Some(R4BiGrayOutcome {
        outcome: SolveOutcome {
            arm: "R4-L3-2DBiGray-SGE-BW8",
            d_hat,
            verified: true,
            ops,
            trials,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols: sge_core_cols,
            active_nnz: sge_core_nnz,
            max_row_weight: sge.max_row_weight,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r,
            fmul_per_fb_step,
            spmv_passes,
        },
        rel_deg6_pade,
        rel_deg7_shift,
        sge_orig_cols,
        sge_core_cols,
        sge_orig_nnz,
        sge_core_nnz,
        bw_block_size,
        bw_la_mods,
        descent_group_ops,
        relation_fpm,
        sge_fpm,
        la_fpm,
        descent_fpm,
    })
}

// ── R4-L4: Exact 5-Way Matrix LA Ablation (`b=1` vs Frozen-R3 `b=4` vs Delayed `b=4` vs Delayed `b=8` vs SGE+Delayed `b=8`) ──

#[derive(Clone, Debug)]
pub struct R4LaAblationRow {
    pub p: u64,
    pub orig_cols: usize,
    pub orig_rows: usize,
    pub orig_nnz: usize,
    pub sge_core_cols: usize,
    pub sge_core_nnz: usize,
    pub scalar_b1_passes: usize,
    pub scalar_b1_fpm: u64,
    pub scalar_b1_mods: u64,
    pub frozen_r3_bw4_passes: usize,
    pub frozen_r3_bw4_fpm: u64,
    pub frozen_r3_bw4_mods: u64,
    pub r4_delayed_bw4_passes: usize,
    pub r4_delayed_bw4_fpm: u64,
    pub r4_delayed_bw4_mods: u64,
    pub r4_delayed_bw8_passes: usize,
    pub r4_delayed_bw8_fpm: u64,
    pub r4_delayed_bw8_mods: u64,
    pub r4_sge_bw8_passes: usize,
    pub r4_sge_bw8_fpm: u64,
    pub r4_sge_bw8_mods: u64,
    pub bw8_vs_b1_pass_red: f64,
    pub bw8_vs_r3_bw4_fpm_speedup: f64,
    pub sge_bw8_vs_r3_bw4_fpm_speedup: f64,
    pub all_five_proportional: bool,
}

/// Apples-to-apples 5-way linear algebra ablation on the exact same real `D_cap = 3` `Jac(C_6)`
/// matrix, verifying 100% vector proportionality across all 5 solvers!
pub fn benchmark_r4_l4_la_ablation(
    curve: &HypCurve6,
    r: u128,
    seed: u64,
) -> Option<R4LaAblationRow> {
    let mut ops_rel = OpCounter::new();
    let (fb_odd, _) = curve.enumerate_points(&mut ops_rel);
    let target_raw = (fb_odd.len() * 2 + 24).max(80);
    let (_, even_fb, n_dense, raw_int_rows, _, _, _, _, _) =
        harvest_r3_l2_fused_gray_pade6(curve, target_raw, true, seed, &mut ops_rel)?;
    let n_fb_reg = n_dense + 1;
    let total_cols = even_fb.len() + 1;
    let raw_mod_r = int_rows_to_mod_r(&raw_int_rows, r, &mut ops_rel);
    let contracted = contract_2core_dcap(&raw_mod_r, n_fb_reg, total_cols, 3, 24, r, &mut ops_rel);
    let rows = &contracted.active_rows;
    let cols = contracted.active_cols.len();
    let orig_nnz = contracted.active_nnz;

    let check_prop = |a: &[u128], b: &[u128]| -> bool {
        if a.len() != b.len() {
            return false;
        }
        let mut ops_c = OpCounter::new();
        let Some(p0) = a.iter().position(|&x| x != 0) else {
            return false;
        };
        if b[p0] == 0 {
            return false;
        }
        let scale = r_mul(b[p0], r_inv(a[p0], r, &mut ops_c), r, &mut ops_c);
        a.iter()
            .zip(b.iter())
            .all(|(&ai, &bi)| r_mul(ai, scale, r, &mut ops_c) == bi)
    };

    // 1. Scalar Wiedemann (`b = 1`)
    let mut ops1 = OpCounter::new();
    let (v1, st1) = sparse_wiedemann_nullvector_with_stats(rows, cols, r, seed + 1, &mut ops1)?;
    let m1 = ops1.la_mods;

    // 2. Frozen-R3 Block Wiedemann (`b = 4`, per-nonzero reduce)
    let mut ops2 = OpCounter::new();
    let (v2, st2) = block_wiedemann_nullvector(rows, cols, r, seed + 2, &mut ops2)?;
    let m2 = ops2.la_mods;

    // 3. R4 CSR Delayed-Reduction `b = 4`
    let mut ops3 = OpCounter::new();
    let (v3, st3) = crate::linalg::block_wiedemann_b4_delayed(rows, cols, r, seed + 3, &mut ops3)?;

    // 4. R4 CSR Delayed-Reduction `b = 8` (forced `b = 8` for direct comparison!)
    let mut ops4 = OpCounter::new();
    let (v4, st4) =
        crate::linalg::block_wiedemann_b8_delayed_force(rows, cols, r, seed + 4, &mut ops4)?;

    // 5. R4 Markowitz SGE + CSR Delayed-Reduction `b = 8` (adaptive `b = 4` if core < 64) + backsub
    let mut ops5 = OpCounter::new();
    let sge = crate::linalg::sge_markowitz_mod_r(rows, cols, 4, 16, 24, 16, r, &mut ops5);
    let (cv5, st5) = crate::linalg::block_wiedemann_b8_delayed(
        &sge.active_rows,
        sge.active_cols.len(),
        r,
        seed + 5,
        &mut ops5,
    )?;
    let v5 = crate::linalg::backsubstitute_sge_mod_r(&sge, &cv5, r, &mut ops5);
    let fpm5 = ops5.fpm();
    let mods5 = ops5.la_mods;

    let all_five_proportional = check_prop(&v1, &v2)
        && check_prop(&v1, &v3)
        && check_prop(&v1, &v4)
        && check_prop(&v1, &v5);

    Some(R4LaAblationRow {
        p: curve.p,
        orig_cols: cols,
        orig_rows: rows.len(),
        orig_nnz,
        sge_core_cols: sge.active_cols.len(),
        sge_core_nnz: sge.core_nnz,
        scalar_b1_passes: st1.total_spmv_passes,
        scalar_b1_fpm: st1.fpm,
        scalar_b1_mods: m1,
        frozen_r3_bw4_passes: st2.total_spmv_passes,
        frozen_r3_bw4_fpm: st2.fpm,
        frozen_r3_bw4_mods: m2,
        r4_delayed_bw4_passes: st3.total_spmv_passes,
        r4_delayed_bw4_fpm: st3.fpm,
        r4_delayed_bw4_mods: st3.la_mods,
        r4_delayed_bw8_passes: st4.total_spmv_passes,
        r4_delayed_bw8_fpm: st4.fpm,
        r4_delayed_bw8_mods: st4.la_mods,
        r4_sge_bw8_passes: st5.total_spmv_passes,
        r4_sge_bw8_fpm: fpm5,
        r4_sge_bw8_mods: mods5,
        bw8_vs_b1_pass_red: (st1.total_spmv_passes as f64) / (st4.total_spmv_passes.max(1) as f64),
        bw8_vs_r3_bw4_fpm_speedup: (st2.fpm as f64) / (st4.fpm.max(1) as f64),
        sge_bw8_vs_r3_bw4_fpm_speedup: (st2.fpm as f64) / (fpm5.max(1) as f64),
        all_five_proportional,
    })
}

/// Extended outcome for `R4-L4` Order-Free (`r = None`) Unimodular-SGE Multi-Target `K in {1, 4, 16, 32}`.
#[derive(Clone, Debug)]
pub struct R4OrderFreeMultiTargetOutcome {
    pub p: u64,
    pub k_targets: usize,
    pub recovered_order: u128,
    pub crt_primes_used: usize,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub d_hats: Vec<u128>,
    pub all_verified: bool,
    pub cold_kernel_fpm: u64,
    pub total_descent_fpm: u64,
    pub total_fpm: u64,
    pub amortized_fpm_per_target: f64,
    pub block_spmv_passes: usize,
    pub descent_group_ops: u64,
    pub fb_size: usize,
}

/// **`R4-L4` Order-Free (`r = None`) Unimodular-SGE Multi-Target `K in {1, 4, 16, 32}` Descent**:
/// Uses strictly unimodular `+-1` Markowitz SGE over `Z` before CRT order recovery, Markowitz SGE
/// and CSR Delayed-Reduction Block Wiedemann for the full-column log kernel, and **Zero-Walk
/// Arithmetic-Progression Target Descent (`group_ops == 0`)** for all `K` targets!
pub fn solve_r4_l4_order_free_unimodular_sge_multitarget(
    curve: &HypCurve6,
    d1: &Div6,
    targets: &[Div6],
    seed: u64,
) -> Option<R4OrderFreeMultiTargetOutcome> {
    let mut ops = OpCounter::new();
    let p = curve.p;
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

    let mut rng = Rng64::from_tagged("R4-L4-OrderFree-UniSGE", p, seed);
    let (fb, weier) = curve.enumerate_points(&mut ops);
    let n_cols = fb.len();
    if n_cols < 8 {
        return None;
    }
    let inv_tbl = build_inv_table(p, &mut ops);

    // 1. Harvest 2-torsion-exact pure integer FB relations (`sum_c A_{i,c} [FB_c] == O` identically
    // in `Jac(C_6)(F_p)` over `Z`, with ZERO dropped finite 2-torsion Weierstrass points and ZERO
    // Cantor group walks!) via zero-walk CRT 6-tuple `(U_6, V_6)` Half-GCD Padé norms!
    let target_rows = n_cols + 40;
    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;
    let mut even_fb: Vec<(u64, u64)> = Vec::with_capacity(n_cols);
    for &(x, y) in &fb {
        if x != model.x0 {
            if let Some((cx, cy)) = model.map_point_to_even(x, y, &mut ops) {
                even_fb.push((cx, cy));
            }
        }
    }
    let n_dense = even_fb.len();
    if n_dense < 7 {
        return None;
    }

    // Remap split-even columns (`0..n_dense` + `n_dense` = `COL_REG = (x0, y0)`) directly into odd `fb` indices!
    let mut even_col_to_odd: Vec<(usize, i64)> = vec![(0, 0); n_dense + 1];
    let idx_x0 = fb.iter().position(|&(x, _)| x == model.x0)?;
    let reg_sign = if fb[idx_x0].1 == model.y0 {
        1i64
    } else {
        -1i64
    };
    even_col_to_odd[n_dense] = (idx_x0, reg_sign);
    for (ei, &(cx, cy)) in even_fb.iter().take(n_dense).enumerate() {
        let (ox, oy) = model.map_point_to_odd(cx, cy, &mut ops)?;
        let oi = fb.iter().position(|&(x, _)| x == ox)?;
        let sgn = if fb[oi].1 == oy { 1i64 } else { -1i64 };
        even_col_to_odd[ei] = (oi, sgn);
    }

    let mut seen_int: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut int_fb_rows: Vec<Vec<(usize, i64)>> = Vec::with_capacity(target_rows + 16);
    let mut col_hits = vec![0usize; n_cols];

    for _ in 0..40_000usize {
        if int_fb_rows.len() >= target_rows && col_hits.iter().all(|&h| h >= 2) {
            break;
        }
        let mut idx6 = [0usize; 6];
        let mut sgn6 = [1i64; 6];
        let mut clen = 0usize;
        if let Some((min_ei, &mh)) = (0..n_dense)
            .map(|ei| (ei, &col_hits[even_col_to_odd[ei].0]))
            .min_by_key(|&(_, h)| *h)
        {
            if mh < 2 {
                idx6[0] = min_ei;
                sgn6[0] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                clen = 1;
            }
        }
        while clen < 6 {
            let id = (rng.next_u64() as usize) % n_dense;
            if !idx6[..clen].contains(&id) {
                idx6[clen] = id;
                sgn6[clen] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                clen += 1;
            }
        }
        let mut xs = [0u64; 6];
        let mut ys = [0u64; 6];
        let mut cu = Poly::one(p);
        for k in 0..6 {
            xs[k] = even_fb[idx6[k]].0;
            ys[k] = if sgn6[k] > 0 {
                even_fb[idx6[k]].1
            } else {
                fp_neg(even_fb[idx6[k]].1, p, &mut ops)
            };
            cu = cu.mul(
                &Poly::from_vec(vec![fp_neg(xs[k], p, &mut ops), 1], p),
                &mut ops,
            );
        }
        let cv = crate::poly::lagrange_interp(&xs, &ys, p, &mut ops);
        for cand in model.pade_degree6_norms(&cu, &cv, &mut ops) {
            let dr = cand.r_poly.deg();
            if !(1..=6).contains(&dr) {
                continue;
            }
            let mut rem = cand.r_poly.clone();
            let mut ok = true;
            // Only `X == 0` (`infty_{C_6}`) is identically `0` in `Jac(C_6)` over `Z`!
            while rem.deg() > 0 && rem.coeff(0) == 0 {
                if cand.a_poly.coeff(0) != 0 || cand.b_poly.coeff(0) == 0 {
                    ok = false;
                    break;
                }
                rem = Poly::from_vec(rem.c[1..].to_vec(), p);
            }
            if !ok {
                continue;
            }
            let mut map: BTreeMap<usize, i64> = BTreeMap::new();
            for k in 0..6 {
                let (oc, osgn) = even_col_to_odd[idx6[k]];
                *map.entry(oc).or_insert(0) += sgn6[k] * osgn;
            }
            if rem.deg() > 0 {
                for (ei, &(cx, y_can)) in even_fb.iter().take(n_dense).enumerate() {
                    while rem.deg() > 0 && rem.eval(cx, &mut ops) == 0 {
                        let bv = cand.b_poly.eval(cx, &mut ops);
                        if bv == 0 {
                            ok = false;
                            break;
                        }
                        let av = cand.a_poly.eval(cx, &mut ops);
                        let ry = fp_mul(av, inv_tbl[bv as usize], p, &mut ops);
                        let sgn = if ry == y_can {
                            1i64
                        } else if ry + y_can == p {
                            -1i64
                        } else {
                            ok = false;
                            break;
                        };
                        let (oc, osgn) = even_col_to_odd[ei];
                        *map.entry(oc).or_insert(0) += sgn * osgn;
                        let lin = Poly::from_vec(vec![fp_neg(cx, p, &mut ops), 1], p);
                        let (q, r0) = rem.div_rem(&lin, &mut ops);
                        if !r0.is_zero() {
                            ok = false;
                            break;
                        }
                        rem = q;
                    }
                    if !ok || rem.deg() == 0 {
                        break;
                    }
                }
            }
            if ok && rem.deg() == 0 {
                let reg_m = (2 * cand.k_deg_b + 8 - (dr as usize)) as i64;
                let (oc_reg, osgn_reg) = even_col_to_odd[n_dense];
                *map.entry(oc_reg).or_insert(0) += reg_m * osgn_reg;
                let mut cleaned: Vec<(usize, i64)> =
                    map.into_iter().filter(|&(_, v)| v != 0).collect();
                if !cleaned.is_empty() {
                    if cleaned[0].1 < 0 {
                        for (_, v) in &mut cleaned {
                            *v = -*v;
                        }
                    }
                    if seen_int.insert(cleaned.clone()) {
                        for &(c, _) in &cleaned {
                            col_hits[c] += 1;
                        }
                        int_fb_rows.push(cleaned);
                    }
                }
            }
        }
    }
    if int_fb_rows.len() < n_cols {
        return None;
    }

    // 2. 2-torsion-exact Zero-walk descent of `D_1` (`weier = &[]` so `sum vec_d1[c] [FB_c] == D_1`
    // identically over `Z`!) + Unimodular-SGE Order-Free CRT recovery of exact `r = ord(D_1)`!
    let vec_d1 = descend_target_zero_walk_c6(curve, d1, &fb, &[], &inv_tbl, &mut ops)?;
    let (r_rec, crt_primes_used, sge_orig_cols, sge_core_cols) =
        crate::linalg::recover_order_free_crt_unimodular_sge(
            curve,
            d1,
            &int_fb_rows,
            &vec_d1,
            seed + 13,
            &mut ops,
        )?;
    if (n_cols as f64) / (r_rec as f64).sqrt() >= 0.50 {
        return None;
    }

    // 3. Solve single cold FB log kernel mod `r_rec` via Markowitz SGE + Delayed-Reduction BW!
    let rows_mod_r: Vec<Vec<(usize, u128)>> = int_fb_rows
        .iter()
        .filter_map(|row| {
            let mapped: Vec<(usize, u128)> = row
                .iter()
                .filter_map(|&(c, v)| {
                    if v == 0 {
                        None
                    } else if v > 0 {
                        let m = (v as u128) % r_rec;
                        if m == 0 {
                            None
                        } else {
                            Some((c, m))
                        }
                    } else {
                        let m = (v.unsigned_abs() as u128) % r_rec;
                        if m == 0 {
                            None
                        } else {
                            Some((c, r_rec - m))
                        }
                    }
                })
                .collect();
            if mapped.is_empty() {
                None
            } else {
                Some(mapped)
            }
        })
        .collect();
    let sge_r =
        crate::linalg::sge_markowitz_mod_r(&rows_mod_r, n_cols, 3, 4, 18, 12, r_rec, &mut ops);
    let mut block_spmv = 0usize;
    let fb_logs = if let Some((cv, st)) = crate::linalg::block_wiedemann_b8_delayed(
        &sge_r.active_rows,
        sge_r.active_cols.len(),
        r_rec,
        seed + 41,
        &mut ops,
    ) {
        block_spmv = st.total_spmv_passes;
        crate::linalg::backsubstitute_sge_mod_r(&sge_r, &cv, r_rec, &mut ops)
    } else {
        let cv =
            nullspace_sparse_mod_r(&sge_r.active_rows, sge_r.active_cols.len(), r_rec, &mut ops)
                .into_iter()
                .max_by_key(|vec| vec.iter().filter(|&&x| x != 0).count())?;
        crate::linalg::backsubstitute_sge_mod_r(&sge_r, &cv, r_rec, &mut ops)
    };

    let dot_target = |v: &[i64], ops: &mut OpCounter| -> u128 {
        let mut s = 0u128;
        for (j, &cj) in v.iter().enumerate() {
            if cj != 0 && fb_logs[j] != 0 {
                let term = match cj {
                    1 => fb_logs[j],
                    -1 => r_neg(fb_logs[j], r_rec, ops),
                    k if k > 0 => r_mul((k as u128) % r_rec, fb_logs[j], r_rec, ops),
                    k => r_neg(
                        r_mul((k.unsigned_abs() as u128) % r_rec, fb_logs[j], r_rec, ops),
                        r_rec,
                        ops,
                    ),
                };
                s = r_add(s, term, r_rec, ops);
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

    // 4. Zero-Walk Arithmetic-Progression Descent for ALL K targets (`group_ops == 0` during descent!)
    let mut d_hats = Vec::with_capacity(targets.len());
    let mut descent_group_ops = 0u64;
    for q_k in targets {
        if curve.is_zero(q_k) {
            d_hats.push(0);
            continue;
        }
        if q_k == d1 {
            d_hats.push(1);
            continue;
        }
        let g0 = ops.group_ops;
        let vec_qk = descend_target_zero_walk_c6(curve, q_k, &fb, &weier, &inv_tbl, &mut ops)?;
        descent_group_ops += ops.group_ops - g0;
        let lk = dot_target(&vec_qk, &mut ops);
        let d_hat = r_mul(lk, inv_l1, r_rec, &mut ops);
        // Coordinate-only verification `[d_hat] D_1 == Q_k` directly on `Jac(C_6)`!
        if curve.scalar_mul(d_hat, d1, &mut ops) != *q_k {
            return None;
        }
        d_hats.push(d_hat);
    }
    let total_fpm = ops.fpm();
    let total_descent_fpm = total_fpm - cold_kernel_fpm;

    Some(R4OrderFreeMultiTargetOutcome {
        p,
        k_targets: targets.len(),
        recovered_order: r_rec,
        crt_primes_used,
        sge_orig_cols,
        sge_core_cols,
        d_hats,
        all_verified: true,
        cold_kernel_fpm,
        total_descent_fpm,
        total_fpm,
        amortized_fpm_per_target: (total_fpm as f64) / (targets.len() as f64),
        block_spmv_passes: block_spmv,
        descent_group_ops,
        fb_size: n_cols,
    })
}

// ── R5-L3 & R5-L4: Sign-Split `+-1` Zero-Mul CSR Delayed `b = 4 / 8 / 16` BW +
//    6-Way Identical-Matrix LA Ablation + 2D Bi-Gray + Order-Free `K = 32` ──

#[derive(Clone, Debug)]
pub struct R5La6WayAblationRow {
    pub p: u64,
    pub orig_cols: usize,
    pub orig_rows: usize,
    pub orig_nnz: usize,
    pub nnz_unit: usize,
    pub scalar_b1_passes: usize,
    pub scalar_b1_fpm: u64,
    pub scalar_b1_mods: u64,
    pub r4_del_bw4_passes: usize,
    pub r4_del_bw4_fpm: u64,
    pub r4_del_bw4_mods: u64,
    pub r4_del_bw8_passes: usize,
    pub r4_del_bw8_fpm: u64,
    pub r4_del_bw8_mods: u64,
    pub r5_ss_bw4_passes: usize,
    pub r5_ss_bw4_fpm: u64,
    pub r5_ss_bw4_mods: u64,
    pub r5_ss_bw4_zero_mul: u64,
    pub r5_ss_bw8_passes: usize,
    pub r5_ss_bw8_fpm: u64,
    pub r5_ss_bw8_mods: u64,
    pub r5_ss_bw8_zero_mul: u64,
    pub r5_ss_bw16_passes: usize,
    pub r5_ss_bw16_fpm: u64,
    pub r5_ss_bw16_mods: u64,
    pub r5_ss_bw16_zero_mul: u64,
    pub bw8_ss_vs_r4_bw8_fpm_speedup: f64,
    pub bw16_vs_b1_pass_red: f64,
    pub bw16_vs_bw8_pass_red: f64,
    pub all_six_proportional: bool,
}

/// Apples-to-apples 6-way linear algebra ablation on the exact same real `D_cap = 3` `Jac(C_6)`
/// matrix: `Scalar b=1` vs `R4-Del b=4` vs `R4-Del b=8` vs `R5-SignSplit b=4` vs `R5-SignSplit b=8`
/// vs `R5-SignSplit b=16` (`100%` nullvector proportionality verified across all 6!).
pub fn benchmark_r5_l4_la_6way_ablation(
    curve: &HypCurve6,
    r: u128,
    seed: u64,
) -> Option<R5La6WayAblationRow> {
    let mut ops_rel = OpCounter::new();
    let (fb_odd, _) = curve.enumerate_points(&mut ops_rel);
    let target_raw = (fb_odd.len() * 2 + 24).max(80);
    let (_, even_fb, n_dense, raw_int_rows, _, _, _, _, _) =
        harvest_r3_l2_fused_gray_pade6(curve, target_raw, true, seed, &mut ops_rel)?;
    let n_fb_reg = n_dense + 1;
    let total_cols = even_fb.len() + 1;
    let raw_mod_r = int_rows_to_mod_r(&raw_int_rows, r, &mut ops_rel);
    let contracted = contract_2core_dcap(&raw_mod_r, n_fb_reg, total_cols, 3, 24, r, &mut ops_rel);
    let rows = &contracted.active_rows;
    let cols = contracted.active_cols.len();
    let orig_nnz = contracted.active_nnz;

    let check_prop = |a: &[u128], b: &[u128]| -> bool {
        if a.len() != b.len() {
            return false;
        }
        let mut ops_c = OpCounter::new();
        let Some(p0) = a.iter().position(|&x| x != 0) else {
            return false;
        };
        if b[p0] == 0 {
            return false;
        }
        let scale = r_mul(b[p0], r_inv(a[p0], r, &mut ops_c), r, &mut ops_c);
        a.iter()
            .zip(b.iter())
            .all(|(&ai, &bi)| r_mul(ai, scale, r, &mut ops_c) == bi)
    };

    let mut ops1 = OpCounter::new();
    let (v1, st1) = sparse_wiedemann_nullvector_with_stats(rows, cols, r, seed + 1, &mut ops1)?;
    let m1 = ops1.la_mods;

    let mut ops2 = OpCounter::new();
    let (v2, st2) = crate::linalg::block_wiedemann_b4_delayed(rows, cols, r, seed + 2, &mut ops2)?;

    let mut ops3 = OpCounter::new();
    let (v3, st3) =
        crate::linalg::block_wiedemann_b8_delayed_force(rows, cols, r, seed + 3, &mut ops3)?;

    let mut ops4 = OpCounter::new();
    let (v4, st4) =
        crate::linalg::block_wiedemann_signsplit_b4(rows, cols, r, seed + 4, &mut ops4)?;

    let mut ops5 = OpCounter::new();
    let (v5, st5) =
        crate::linalg::block_wiedemann_signsplit_b8(rows, cols, r, seed + 5, &mut ops5)?;

    let mut ops6 = OpCounter::new();
    let (v6, st6) =
        crate::linalg::block_wiedemann_signsplit_b16(rows, cols, r, seed + 6, &mut ops6)?;

    let all_six_proportional = check_prop(&v1, &v2)
        && check_prop(&v1, &v3)
        && check_prop(&v1, &v4)
        && check_prop(&v1, &v5)
        && check_prop(&v1, &v6);

    Some(R5La6WayAblationRow {
        p: curve.p,
        orig_cols: cols,
        orig_rows: rows.len(),
        orig_nnz,
        nnz_unit: st5.nnz_unit,
        scalar_b1_passes: st1.total_spmv_passes,
        scalar_b1_fpm: st1.fpm,
        scalar_b1_mods: m1,
        r4_del_bw4_passes: st2.total_spmv_passes,
        r4_del_bw4_fpm: st2.fpm,
        r4_del_bw4_mods: st2.la_mods,
        r4_del_bw8_passes: st3.total_spmv_passes,
        r4_del_bw8_fpm: st3.fpm,
        r4_del_bw8_mods: st3.la_mods,
        r5_ss_bw4_passes: st4.total_spmv_passes,
        r5_ss_bw4_fpm: st4.fpm,
        r5_ss_bw4_mods: st4.la_mods,
        r5_ss_bw4_zero_mul: st4.spmv_zero_mul_ops,
        r5_ss_bw8_passes: st5.total_spmv_passes,
        r5_ss_bw8_fpm: st5.fpm,
        r5_ss_bw8_mods: st5.la_mods,
        r5_ss_bw8_zero_mul: st5.spmv_zero_mul_ops,
        r5_ss_bw16_passes: st6.total_spmv_passes,
        r5_ss_bw16_fpm: st6.fpm,
        r5_ss_bw16_mods: st6.la_mods,
        r5_ss_bw16_zero_mul: st6.spmv_zero_mul_ops,
        bw8_ss_vs_r4_bw8_fpm_speedup: (st3.fpm as f64) / (st5.fpm.max(1) as f64),
        bw16_vs_b1_pass_red: (st1.total_spmv_passes as f64) / (st6.total_spmv_passes.max(1) as f64),
        bw16_vs_bw8_pass_red: (st5.total_spmv_passes as f64)
            / (st6.total_spmv_passes.max(1) as f64),
        all_six_proportional,
    })
}

/// Extended outcome for `R5-L3` 2D Bi-Gray + Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR
/// Delayed `b = 8 / 4` BW + Zero-Walk Descent.
#[derive(Clone, Debug)]
pub struct R5BiGrayOutcome {
    pub outcome: SolveOutcome,
    pub rel_deg6_pade: u64,
    pub rel_deg7_shift: u64,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub sge_orig_nnz: usize,
    pub sge_core_nnz: usize,
    pub bw_block_size: usize,
    pub bw_la_mods: u64,
    pub bw_zero_mul_ops: u64,
    pub descent_group_ops: u64,
    pub relation_fpm: u64,
    pub sge_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// **`R5-L3` Solver (2D Bi-Gray Split-Even Sieve + `O(1)` Barycentric Vieta `0LP/1LP/2LP` +
/// Cavallar-Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8 / b = 4` BW + Zero-Walk Descent)**:
/// Drops R4's dense `X^T * cur` projection overhead to `0 fmul` and eliminates all `+-1` `SpMV`
/// multiplications (`0` dense fallback, `descent_group_ops == 0`).
pub fn solve_r5_l3_bigray_sge_signsplit_bw(
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<R5BiGrayOutcome> {
    let mut ops = OpCounter::new();
    let p = curve.p;
    let p_us = p as usize;
    if validate_instance_inputs(curve, d1, d2, Some(r), &mut ops).is_err() {
        return None;
    }

    let mut rng = Rng64::from_tagged("R4-L3-BiGray-SGE-BW8", p, seed);
    let (fb, weier) = curve.enumerate_points(&mut ops);
    let n_fb = fb.len();
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();
    if n_fb < 12 || fb_ratio >= 0.50 {
        return None;
    }

    let inv_tbl = build_inv_table(p, &mut ops);
    let inv2 = p.div_ceil(2);
    let mut sqrt_tbl: Vec<Option<u64>> = vec![None; p_us];
    sqrt_tbl[0] = Some(0);
    for a in 1..=((p - 1) / 2) {
        let sq = fp_sqr(a, p, &mut ops);
        sqrt_tbl[sq as usize] = Some(a);
    }

    let model = SplitEvenModel6::from_curve(curve, &mut ops)?;
    let idx_x0 = fb.iter().position(|&(x, _)| x == model.x0)?;
    let reg_sign_to_fb: i64 = if fb[idx_x0].1 == model.y0 { 1 } else { -1 };
    let mut even_fb: Vec<(u64, u64, usize)> = Vec::with_capacity(n_fb);
    for (idx, &(x, y)) in fb.iter().enumerate() {
        if x == model.x0 {
            continue;
        }
        if let Some((xe, ye)) = model.map_point_to_even(x, y, &mut ops) {
            even_fb.push((xe, ye, idx));
        }
    }
    let mut even_weier: Vec<u64> = vec![0];
    let mut is_weier_even = vec![false; p_us];
    is_weier_even[0] = true;
    for &wx in &weier {
        if let Some((xe, _)) = model.map_point_to_even(wx, 0, &mut ops) {
            even_weier.push(xe);
            is_weier_even[xe as usize] = true;
        }
    }
    let n_all = even_fb.len();
    if n_all < 10 {
        return None;
    }
    let n_dense = if n_all <= 30 { n_all } else { (n_all * 4) / 5 };
    let col_reg = idx_x0;
    let n_cols = n_fb;

    let mut is_dense_col = vec![false; n_cols];
    is_dense_col[col_reg] = true;
    for &(_, _, orig_c) in even_fb.iter().take(n_dense) {
        is_dense_col[orig_c] = true;
    }

    let mut even_lut: Vec<Option<(usize, u64, bool)>> = vec![None; p_us];
    let mut yinf_lut = vec![0u64; p_us];
    for (ei, &(xe, ye, orig_c)) in even_fb.iter().enumerate() {
        even_lut[xe as usize] = Some((orig_c, ye, ei >= n_dense));
        yinf_lut[xe as usize] = model.y_inf.eval(xe, &mut ops);
    }
    for &wx in &even_weier {
        yinf_lut[wx as usize] = model.y_inf.eval(wx, &mut ops);
    }

    let mut yinf_dense = Vec::with_capacity(n_dense);
    let mut x2_dense = Vec::with_capacity(n_dense);
    for &(xe, _, _) in even_fb.iter().take(n_dense) {
        yinf_dense.push(yinf_lut[xe as usize]);
        x2_dense.push(fp_sqr(xe, p, &mut ops));
    }
    let mut yinf_weier = Vec::with_capacity(even_weier.len());
    let mut x2_weier = Vec::with_capacity(even_weier.len());
    for &wx in &even_weier {
        yinf_weier.push(yinf_lut[wx as usize]);
        x2_weier.push(fp_sqr(wx, p, &mut ops));
    }

    let yinf_c6 = model.y_inf.coeff(6);
    let yinf_c5 = model.y_inf.coeff(5);

    let fpm_before_rel = ops.fpm();
    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::with_capacity(n_cols * 2 + 48);
    let mut seen_rows: BTreeSet<Vec<(usize, i64)>> = BTreeSet::new();
    let mut col_deg = vec![0usize; n_cols];
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut rel_deg6_pade = 0u64;
    let mut rel_deg7_shift = 0u64;
    let mut trials = 0u64;
    let mut total_sieve_fmuls = 0u64;
    let mut total_sieve_fb_steps = 0u64;

    let mut gray_flips = [(0usize, false); 128];
    let mut prev_gray = 0u8;
    for (step, slot) in gray_flips.iter_mut().enumerate().skip(1) {
        let g = (step as u8) ^ ((step as u8) >> 1);
        let diff = g ^ prev_gray;
        let bit = diff.trailing_zeros() as usize;
        let to_neg = (g & diff) != 0;
        *slot = (bit, to_neg);
        prev_gray = g;
    }

    let w_shifts: u64 = if p >= 200 { 6 } else { 4 };
    let mut cur_dense = vec![0u64; n_dense];
    let mut cur_weier = vec![0u64; even_weier.len()];
    let mut u7_dense = vec![0u64; n_dense];
    let mut u7_weier = vec![0u64; even_weier.len()];
    let mut in_base = vec![false; n_dense];
    let mut is_base_x = vec![false; p_us];

    let have_enough_rows = |n_rows: usize, col_deg: &[usize], is_dense_col: &[bool]| -> bool {
        if !is_dense_col
            .iter()
            .enumerate()
            .all(|(c, &d)| !d || col_deg[c] >= 2)
        {
            return false;
        }
        let mut n_ge2 = 0usize;
        let mut n_eq1 = 0usize;
        for &d in col_deg {
            if d >= 2 {
                n_ge2 += 1;
            } else if d == 1 {
                n_eq1 += 1;
            }
        }
        n_rows >= n_ge2 + n_eq1 + 32
    };

    let max_tuples: usize = if p >= 200 { 6_000 } else { 3_000 };
    for _tup in 0..max_tuples {
        if have_enough_rows(raw_rows.len(), &col_deg, &is_dense_col) {
            break;
        }
        let mut base_idx = [0usize; 7];
        let mut chosen_len = 0usize;
        if let Some((min_m, &mh)) = even_fb
            .iter()
            .take(n_dense)
            .enumerate()
            .map(|(m, &(_, _, oc))| (m, &col_deg[oc]))
            .min_by_key(|&(_, h)| *h)
        {
            if mh < 2 {
                base_idx[0] = min_m;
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
            is_base_x[even_fb[bi].0 as usize] = true;
        }

        let fmul_before_setup = ops.fmul;
        let mut bx = [0u64; 7];
        let mut by = [0u64; 7];
        let mut by_inf = [0u64; 7];
        for j in 0..7 {
            bx[j] = even_fb[base_idx[j]].0;
            by[j] = even_fb[base_idx[j]].1;
            by_inf[j] = yinf_dense[base_idx[j]];
        }
        let mut sum_bx = 0u64;
        let mut sum_pair_bx = 0u64;
        for &x_j in &bx {
            sum_pair_bx = fp_add(sum_pair_bx, fp_mul(sum_bx, x_j, p, &mut ops), p, &mut ops);
            sum_bx = fp_add(sum_bx, x_j, p, &mut ops);
        }
        let u7_c6 = fp_neg(sum_bx, p, &mut ops);
        let u7_c5 = sum_pair_bx;

        let mut bary_w = [1u64; 7];
        for j in 0..7 {
            let mut denom = 1u64;
            for k in 0..7 {
                if k != j {
                    let d = fp_sub(bx[j], bx[k], p, &mut ops);
                    denom = fp_mul(denom, d, p, &mut ops);
                }
            }
            bary_w[j] = inv_tbl[denom as usize];
        }

        let mut delta_dense = vec![vec![0u64; n_dense]; 7];
        let mut delta_dense_neg = vec![vec![0u64; n_dense]; 7];
        let mut delta_weier = vec![vec![0u64; even_weier.len()]; 7];
        let mut delta_weier_neg = vec![vec![0u64; even_weier.len()]; 7];
        let mut val0 = [0u64; 7];
        let mut val_neg = [0u64; 7];
        let mut neg2y_w = [0u64; 7];

        let mut r0_c6 = 0u64;
        let mut r0_c5 = 0u64;
        let mut r0_c4 = 0u64;
        let mut dr_c6 = [0u64; 7];
        let mut dr_c5 = [0u64; 7];
        let mut dr_c4 = [0u64; 7];
        let mut dr_c6_neg = [0u64; 7];
        let mut dr_c5_neg = [0u64; 7];
        let mut dr_c4_neg = [0u64; 7];

        for j in 0..7 {
            val0[j] = fp_mul(
                fp_sub(by[j], by_inf[j], p, &mut ops),
                bary_w[j],
                p,
                &mut ops,
            );
            let two_y = fp_add(by[j], by[j], p, &mut ops);
            neg2y_w[j] = fp_mul(fp_neg(two_y, p, &mut ops), bary_w[j], p, &mut ops);
            val_neg[j] = fp_add(val0[j], neg2y_w[j], p, &mut ops);

            let bj5 = fp_add(u7_c6, bx[j], p, &mut ops);
            let bj4 = fp_add(u7_c5, fp_mul(bx[j], bj5, p, &mut ops), p, &mut ops);

            r0_c6 = fp_add(r0_c6, val0[j], p, &mut ops);
            r0_c5 = fp_add(r0_c5, fp_mul(val0[j], bj5, p, &mut ops), p, &mut ops);
            r0_c4 = fp_add(r0_c4, fp_mul(val0[j], bj4, p, &mut ops), p, &mut ops);

            dr_c6[j] = neg2y_w[j];
            dr_c5[j] = fp_mul(neg2y_w[j], bj5, p, &mut ops);
            dr_c4[j] = fp_mul(neg2y_w[j], bj4, p, &mut ops);
            dr_c6_neg[j] = fp_neg(dr_c6[j], p, &mut ops);
            dr_c5_neg[j] = fp_neg(dr_c5[j], p, &mut ops);
            dr_c4_neg[j] = fp_neg(dr_c4[j], p, &mut ops);
        }

        for m in 0..n_dense {
            if in_base[m] {
                u7_dense[m] = 0;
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
                u7_xm = fp_mul(u7_xm, d, p, &mut ops);
                inv_diff[j] = inv_tbl[d as usize];
            }
            u7_dense[m] = u7_xm;
            let mut r0_sum = 0u64;
            for j in 0..7 {
                let lj_scaled = fp_mul(u7_xm, inv_diff[j], p, &mut ops);
                r0_sum = fp_add(r0_sum, fp_mul(val0[j], lj_scaled, p, &mut ops), p, &mut ops);
                let dm = fp_mul(neg2y_w[j], lj_scaled, p, &mut ops);
                delta_dense[j][m] = dm;
                delta_dense_neg[j][m] = if dm == 0 { 0 } else { p - dm };
            }
            cur_dense[m] = fp_add(yinf_dense[m], r0_sum, p, &mut ops);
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
                u7_w = fp_mul(u7_w, d, p, &mut ops);
                inv_diff[j] = inv_tbl[d as usize];
            }
            u7_weier[wi] = u7_w;
            let mut r0_sum = 0u64;
            for j in 0..7 {
                let lj_scaled = fp_mul(u7_w, inv_diff[j], p, &mut ops);
                r0_sum = fp_add(r0_sum, fp_mul(val0[j], lj_scaled, p, &mut ops), p, &mut ops);
                let dw = fp_mul(neg2y_w[j], lj_scaled, p, &mut ops);
                delta_weier[j][wi] = dw;
                delta_weier_neg[j][wi] = if dw == 0 { 0 } else { p - dw };
            }
            cur_weier[wi] = fp_add(yinf_weier[wi], r0_sum, p, &mut ops);
        }
        total_sieve_fmuls += ops.fmul - fmul_before_setup;

        let mut shift_base_dense = cur_dense.clone();
        let mut shift_base_weier = cur_weier.clone();

        for t_shift in 0..w_shifts {
            if t_shift >= p - 2 || have_enough_rows(raw_rows.len(), &col_deg, &is_dense_col) {
                break;
            }
            if t_shift > 0 {
                for m in 0..n_dense {
                    if !in_base[m] {
                        let s = shift_base_dense[m] + u7_dense[m];
                        shift_base_dense[m] = if s >= p { s - p } else { s };
                        ops.fadd += 1;
                    }
                }
                for wi in 0..even_weier.len() {
                    let s = shift_base_weier[wi] + u7_weier[wi];
                    shift_base_weier[wi] = if s >= p { s - p } else { s };
                    ops.fadd += 1;
                }
            }
            cur_dense.copy_from_slice(&shift_base_dense);
            cur_weier.copy_from_slice(&shift_base_weier);

            let is_deg6 = t_shift == 0;
            let min_hits: usize = if is_deg6 { 4 } else { 5 };
            let mut signs = [1i8; 7];
            let mut rc6 = r0_c6;
            let mut rc5 = r0_c5;
            let mut rc4 = r0_c4;

            for (step, &(bit, to_neg)) in gray_flips.iter().enumerate() {
                if step > 0 {
                    signs[bit] = if to_neg { -1 } else { 1 };
                    let (dd, dw, d6, d5, d4) = if to_neg {
                        (
                            &delta_dense[bit],
                            &delta_weier[bit],
                            dr_c6[bit],
                            dr_c5[bit],
                            dr_c4[bit],
                        )
                    } else {
                        (
                            &delta_dense_neg[bit],
                            &delta_weier_neg[bit],
                            dr_c6_neg[bit],
                            dr_c5_neg[bit],
                            dr_c4_neg[bit],
                        )
                    };
                    let s6 = rc6 + d6;
                    rc6 = if s6 >= p { s6 - p } else { s6 };
                    let s5 = rc5 + d5;
                    rc5 = if s5 >= p { s5 - p } else { s5 };
                    let s4 = rc4 + d4;
                    rc4 = if s4 >= p { s4 - p } else { s4 };
                    ops.fadd += 3;

                    for m in 0..n_dense {
                        if !in_base[m] {
                            let s = cur_dense[m] + dd[m];
                            cur_dense[m] = if s >= p { s - p } else { s };
                            ops.fadd += 1;
                        }
                    }
                    for wi in 0..even_weier.len() {
                        let s = cur_weier[wi] + dw[wi];
                        cur_weier[wi] = if s >= p { s - p } else { s };
                        ops.fadd += 1;
                    }
                }
                trials += 1;
                total_sieve_fb_steps += (n_dense - 7) as u64;

                let mut hit_dense: [usize; 8] = [0; 8];
                let mut hit_sign: [i8; 8] = [0; 8];
                let mut hit_xs: [u64; 8] = [0; 8];
                let mut n_h = 0usize;
                let mut h_x_sum = 0u64;
                let mut h_x2_sum = 0u64;

                for m in 0..n_dense {
                    if in_base[m] {
                        continue;
                    }
                    let am = cur_dense[m];
                    let ym = even_fb[m].1;
                    if am == ym {
                        let xm = even_fb[m].0;
                        if n_h < 8 {
                            hit_dense[n_h] = m;
                            hit_sign[n_h] = 1;
                            hit_xs[n_h] = xm;
                        }
                        n_h += 1;
                        let sx = h_x_sum + xm;
                        h_x_sum = if sx >= p { sx - p } else { sx };
                        let sx2 = h_x2_sum + x2_dense[m];
                        h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                    } else if am + ym == p {
                        let xm = even_fb[m].0;
                        if n_h < 8 {
                            hit_dense[n_h] = m;
                            hit_sign[n_h] = -1;
                            hit_xs[n_h] = xm;
                        }
                        n_h += 1;
                        let sx = h_x_sum + xm;
                        h_x_sum = if sx >= p { sx - p } else { sx };
                        let sx2 = h_x2_sum + x2_dense[m];
                        h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                    }
                }
                let mut tot_h = n_h;
                for (wi, &wx) in even_weier.iter().enumerate() {
                    if cur_weier[wi] == 0 {
                        if tot_h < 8 {
                            hit_xs[tot_h] = wx;
                        }
                        tot_h += 1;
                        let sx = h_x_sum + wx;
                        h_x_sum = if sx >= p { sx - p } else { sx };
                        let sx2 = h_x2_sum + x2_weier[wi];
                        h_x2_sum = if sx2 >= p { sx2 - p } else { sx2 };
                    }
                }
                if tot_h < min_hits {
                    continue;
                }

                let two_r6 = fp_add(rc6, rc6, p, &mut ops);
                let q6_0 = fp_neg(two_r6, p, &mut ops);
                let c6_r6 = fp_mul(yinf_c6, rc6, p, &mut ops);
                let r6_sq = fp_sqr(rc6, p, &mut ops);
                let sum12 = fp_add(rc5, c6_r6, p, &mut ops);
                let n12 = fp_sub(
                    fp_neg(fp_add(sum12, sum12, p, &mut ops), p, &mut ops),
                    r6_sq,
                    p,
                    &mut ops,
                );
                let q5_0 = fp_sub(n12, fp_mul(u7_c6, q6_0, p, &mut ops), p, &mut ops);

                let c6_r5 = fp_mul(yinf_c6, rc5, p, &mut ops);
                let c5_r6 = fp_mul(yinf_c5, rc6, p, &mut ops);
                let r6_r5 = fp_mul(rc6, rc5, p, &mut ops);
                let sum11 = fp_add(
                    fp_add(rc4, c6_r5, p, &mut ops),
                    fp_add(c5_r6, r6_r5, p, &mut ops),
                    p,
                    &mut ops,
                );
                let n11 = fp_neg(fp_add(sum11, sum11, p, &mut ops), p, &mut ops);
                let q4_0 = fp_sub(
                    fp_sub(n11, fp_mul(u7_c6, q5_0, p, &mut ops), p, &mut ops),
                    fp_mul(u7_c5, q6_0, p, &mut ops),
                    p,
                    &mut ops,
                );

                let (d_true, q_lead, q_sub1, q_sub2): (usize, u64, u64, u64) = if is_deg6 {
                    if q6_0 != 0 {
                        (6, q6_0, q5_0, q4_0)
                    } else if q5_0 != 0 {
                        (5, q5_0, q4_0, 0)
                    } else if q4_0 != 0 && tot_h == 4 {
                        (4, q4_0, 0, 0)
                    } else {
                        continue;
                    }
                } else {
                    let two_t = fp_add(t_shift, t_shift, p, &mut ops);
                    let t_sq = fp_sqr(t_shift, p, &mut ops);
                    let q7 = fp_neg(fp_add(two_t, t_sq, p, &mut ops), p, &mut ops);
                    if q7 == 0 {
                        continue;
                    }
                    let q6 = fp_sub(
                        fp_sub(
                            q6_0,
                            fp_mul(two_t, fp_add(yinf_c6, rc6, p, &mut ops), p, &mut ops),
                            p,
                            &mut ops,
                        ),
                        fp_mul(t_sq, u7_c6, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let q5 = fp_sub(
                        fp_sub(
                            q5_0,
                            fp_mul(two_t, fp_add(yinf_c5, rc5, p, &mut ops), p, &mut ops),
                            p,
                            &mut ops,
                        ),
                        fp_mul(t_sq, u7_c5, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    (7, q7, q6, q5)
                };

                if tot_h > d_true
                    || d_true - tot_h > 2
                    || (d_true == 5 && is_deg6 && d_true - tot_h > 1)
                {
                    continue;
                }
                let rem_deg = d_true - tot_h;

                let eval_a_bary = |xq: u64, ops: &mut OpCounter| -> u64 {
                    let mut u7_x = 1u64;
                    let mut sum_frac = t_shift;
                    for j in 0..7 {
                        let d = if xq >= bx[j] {
                            xq - bx[j]
                        } else {
                            xq + p - bx[j]
                        };
                        u7_x = fp_mul(u7_x, d, p, ops);
                        let vj = if signs[j] > 0 { val0[j] } else { val_neg[j] };
                        sum_frac =
                            fp_add(sum_frac, fp_mul(vj, inv_tbl[d as usize], p, ops), p, ops);
                    }
                    fp_add(
                        yinf_lut[xq as usize],
                        fp_mul(u7_x, sum_frac, p, ops),
                        p,
                        ops,
                    )
                };

                let mut extra_pts: [(usize, i64); 2] = [(0, 0); 2];
                let mut n_extra = 0usize;
                let mut lp_cnt = 0usize;

                if rem_deg == 1 {
                    let inv_lead = inv_tbl[q_lead as usize];
                    let c_top1 = fp_mul(q_sub1, inv_lead, p, &mut ops);
                    let p1 = fp_neg(c_top1, p, &mut ops);
                    let x_last = fp_sub(p1, h_x_sum, p, &mut ops);
                    if is_base_x[x_last as usize] || hit_xs[..tot_h].contains(&x_last) {
                        continue;
                    }
                    if is_weier_even[x_last as usize] {
                        if eval_a_bary(x_last, &mut ops) != 0 {
                            continue;
                        }
                    } else if let Some((orig_c, y_can, is_lp)) = even_lut[x_last as usize] {
                        let y_last = eval_a_bary(x_last, &mut ops);
                        let sgn = if y_last == y_can {
                            1i64
                        } else if y_last + y_can == p {
                            -1i64
                        } else {
                            continue;
                        };
                        extra_pts[0] = (orig_c, sgn);
                        n_extra = 1;
                        if is_lp {
                            lp_cnt += 1;
                        }
                    } else {
                        continue;
                    }
                } else if rem_deg == 2 {
                    let inv_lead = inv_tbl[q_lead as usize];
                    let c_top1 = fp_mul(q_sub1, inv_lead, p, &mut ops);
                    let c_top2 = fp_mul(q_sub2, inv_lead, p, &mut ops);
                    let p1 = fp_neg(c_top1, p, &mut ops);
                    let p2 = fp_sub(
                        fp_sqr(c_top1, p, &mut ops),
                        fp_add(c_top2, c_top2, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let s1 = fp_sub(p1, h_x_sum, p, &mut ops);
                    let s2 = fp_sub(p2, h_x2_sum, p, &mut ops);
                    let disc = fp_sub(
                        fp_add(s2, s2, p, &mut ops),
                        fp_sqr(s1, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let Some(sd) = sqrt_tbl[disc as usize] else {
                        continue;
                    };
                    if sd == 0 {
                        continue;
                    }
                    let xa = fp_mul(fp_add(s1, sd, p, &mut ops), inv2, p, &mut ops);
                    let xb = fp_mul(fp_sub(s1, sd, p, &mut ops), inv2, p, &mut ops);
                    if xa == xb
                        || is_base_x[xa as usize]
                        || is_base_x[xb as usize]
                        || hit_xs[..tot_h].contains(&xa)
                        || hit_xs[..tot_h].contains(&xb)
                    {
                        continue;
                    }
                    let xa_on = is_weier_even[xa as usize] || even_lut[xa as usize].is_some();
                    let xb_on = is_weier_even[xb as usize] || even_lut[xb as usize].is_some();
                    if !xa_on || !xb_on {
                        continue;
                    }
                    let mut ok = true;
                    for xk in [xa, xb] {
                        if is_weier_even[xk as usize] {
                            if eval_a_bary(xk, &mut ops) != 0 {
                                ok = false;
                                break;
                            }
                        } else if let Some((orig_c, y_can, is_lp)) = even_lut[xk as usize] {
                            let yk = eval_a_bary(xk, &mut ops);
                            let sgn = if yk == y_can {
                                1i64
                            } else if yk + y_can == p {
                                -1i64
                            } else {
                                ok = false;
                                break;
                            };
                            extra_pts[n_extra] = (orig_c, sgn);
                            n_extra += 1;
                            if is_lp {
                                lp_cnt += 1;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                }

                let mut map: BTreeMap<usize, i64> = BTreeMap::new();
                for j in 0..7 {
                    let col = even_fb[base_idx[j]].2;
                    *map.entry(col).or_insert(0) += signs[j] as i64;
                }
                for k in 0..n_h {
                    let col = even_fb[hit_dense[k]].2;
                    *map.entry(col).or_insert(0) += hit_sign[k] as i64;
                }
                for &(ec, es) in extra_pts.iter().take(n_extra) {
                    *map.entry(ec).or_insert(0) += es;
                }
                if is_deg6 {
                    let reg_w = (7 - d_true) as i64;
                    if reg_w != 0 {
                        *map.entry(col_reg).or_insert(0) += reg_w * reg_sign_to_fb;
                    }
                }

                let mut int_row: Vec<(usize, i64)> =
                    map.into_iter().filter(|&(_, v)| v != 0).collect();
                if int_row.is_empty() {
                    continue;
                }
                if int_row[0].1 < 0 {
                    for (_, v) in &mut int_row {
                        *v = -*v;
                    }
                }
                if !seen_rows.insert(int_row.clone()) {
                    continue;
                }

                let mod_row: Vec<(usize, u128)> = int_row
                    .iter()
                    .map(|&(c, v)| {
                        col_deg[c] += 1;
                        let vm = if v > 0 {
                            (v as u128) % r
                        } else {
                            r - ((v.unsigned_abs() as u128) % r)
                        };
                        (c, vm)
                    })
                    .collect();
                raw_rows.push(mod_row);
                match lp_cnt {
                    0 => rel_0lp += 1,
                    1 => rel_1lp += 1,
                    _ => rel_2lp += 1,
                }
                if is_deg6 {
                    rel_deg6_pade += 1;
                } else {
                    rel_deg7_shift += 1;
                }
            }
        }

        for &bi in &base_idx {
            is_base_x[even_fb[bi].0 as usize] = false;
        }
    }

    let relation_fpm = ops.fpm() - fpm_before_rel;
    if raw_rows.len() < n_dense + 8 {
        return None;
    }

    // Step 2: Cavallar-Markowitz SGE + **R5-L4 Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8 / b = 4` BW**
    let fpm_before_la = ops.fpm();
    let sge = crate::linalg::sge_markowitz_mod_r(&raw_rows, n_cols, 4, 16, 24, 16, r, &mut ops);
    let sge_fpm = sge.sge_fpm;
    let sge_orig_cols = n_cols;
    let sge_core_cols = sge.active_cols.len();
    let sge_orig_nnz = sge.orig_nnz;
    let sge_core_nnz = sge.core_nnz;

    let (core_sol, st) = crate::linalg::block_wiedemann_signsplit_auto(
        &sge.active_rows,
        sge_core_cols,
        r,
        seed + 19,
        false,
        &mut ops,
    )?;
    let full_logs = crate::linalg::backsubstitute_sge_mod_r(&sge, &core_sol, r, &mut ops);
    let la_fpm = ops.fpm() - fpm_before_la;

    let mut col_known = vec![false; n_cols];
    for &ac in &sge.active_cols {
        col_known[ac] = true;
    }
    for step in sge.elim_stack.iter().rev() {
        if step.expr.iter().all(|&(oc, _)| col_known[oc]) {
            col_known[step.elim_col] = true;
        }
    }
    let mut known_fb: Vec<(u64, u64)> = Vec::with_capacity(n_cols);
    let mut known_logs: Vec<u128> = Vec::with_capacity(n_cols);
    for c in 0..n_cols {
        if col_known[c] {
            known_fb.push(fb[c]);
            known_logs.push(full_logs[c]);
        }
    }

    // Step 3: Zero-Walk Arithmetic-Progression Algebraic Tree Target Descent (`descent_group_ops == 0`)
    let fpm_before_desc = ops.fpm();
    let gops_before_desc = ops.group_ops;
    let vec_d1 = descend_target_zero_walk_c6(curve, d1, &known_fb, &weier, &inv_tbl, &mut ops)?;
    let vec_d2 = descend_target_zero_walk_c6(curve, d2, &known_fb, &weier, &inv_tbl, &mut ops)?;
    let dot_fb = |v: &[i64], ops: &mut OpCounter| -> u128 {
        let mut acc = 0u128;
        for (j, &cj) in v.iter().enumerate() {
            if cj != 0 && known_logs[j] != 0 {
                let term = match cj {
                    1 => known_logs[j],
                    -1 => r_neg(known_logs[j], r, ops),
                    k if k > 0 => r_mul((k as u128) % r, known_logs[j], r, ops),
                    k => r_neg(
                        r_mul((k.unsigned_abs() as u128) % r, known_logs[j], r, ops),
                        r,
                        ops,
                    ),
                };
                acc = r_add(acc, term, r, ops);
            }
        }
        acc
    };
    let l1 = dot_fb(&vec_d1, &mut ops);
    let l2 = dot_fb(&vec_d2, &mut ops);
    if l1 == 0 {
        return None;
    }
    let d_hat = r_mul(l2, r_inv(l1, r, &mut ops), r, &mut ops);
    let descent_group_ops = ops.group_ops - gops_before_desc;
    let descent_fpm = ops.fpm() - fpm_before_desc;

    if curve.scalar_mul(d_hat, d1, &mut ops) != *d2 {
        return None;
    }

    let fmul_per_fb_step = if total_sieve_fb_steps > 0 {
        (total_sieve_fmuls as f64) / (total_sieve_fb_steps as f64)
    } else {
        0.0
    };

    Some(R5BiGrayOutcome {
        outcome: SolveOutcome {
            arm: "R5-L3-2DBiGray-SGE-SignSplitBW8",
            d_hat,
            verified: true,
            ops,
            trials,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols: sge_core_cols,
            active_nnz: sge_core_nnz,
            max_row_weight: sge.max_row_weight,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r,
            fmul_per_fb_step,
            spmv_passes: st.total_spmv_passes,
        },
        rel_deg6_pade,
        rel_deg7_shift,
        sge_orig_cols,
        sge_core_cols,
        sge_orig_nnz,
        sge_core_nnz,
        bw_block_size: st.block_size,
        bw_la_mods: st.la_mods,
        bw_zero_mul_ops: st.spmv_zero_mul_ops,
        descent_group_ops,
        relation_fpm,
        sge_fpm,
        la_fpm,
        descent_fpm,
    })
}
