//! Unified Multi-Genus (`g = 2..=9`) Zero-Walk Coordinate-Only Pure-IC HECDLP Solver:
//! - Coordinate-only API (`secret d` NEVER passed to solver; only `D_1` and target(s) `D_{2,j}`).
//! - Enforces `4 * |B|^2 < r` (`|B| / sqrt(r) < 0.50`), `j != 0, 1728`, `Cartier-Manin rank == g`,
//!   and `0` random/sequential group-walk steps on every solve.
//! - Stage 1: Pure algebraic relation harvesting via 2D Bi-Gray Split-Even `Y^2 = F_{2g+2}(X)`
//!   Padé Sieve (`BiGrayEvenSieveG`) + Pellet-Stickelberger prefilter.
//! - Stage 2: Unimodular `+-1` Markowitz `Z`-SGE (and optional Modular Markowitz SGE) +
//!   Sign-Split `+-1` Zero-Mul CSR `U256` Delayed-Reduction `b = 8` / adaptive `b = 4`
//!   Block Wiedemann (`0` dense fallback!) + exact reverse back-substitution recovering 100%
//!   of FB & LP logs.
//! - Stage 3: Zero-Walk Algebraic Tree Target Descent (`0` group-walk steps, 1-param + anchored
//!   2-param odd pencils + 2-level algebraic `1LP` tree descent) across Known-Order AND
//!   Order-Free (`r = None`) Multi-Target CRT (`K in {1, 4, 16, 32}`), with cold `FPM` and `JOPS`
//!   stage accounting and coordinate-only `[d_hat_j] D_1 == D_{2,j}` certification.

use std::collections::{HashMap, HashSet};

use crate::bigint::{Prng, U256};
use crate::curve::{assert_fb_bound, CurveG, DivG};
use crate::even_bigray::{BiGrayEvenSieveG, BiGrayStats, EvenModelG};
use crate::field::{OpCounter, Poly};
use crate::linalg::{
    backsubstitute_mod_sge_logs, backsubstitute_sge_logs, modular_markowitz_sge,
    project_target_to_sge_core, recover_order_via_crt, solve_bw_mod_const,
    solve_right_nullvector_bw, unimodular_markowitz_sge, DelayedBwReceipt, IntRow,
    MarkowitzSgeStats,
};
use crate::pellet_ntt::{pellet_disc_legendre, poly_pow_x_p_fast_monic};
use crate::splitting::{
    canonicalize_quad_place, extract_irreducible_quads, extract_linear_roots, FactorBase1,
    QuadPlace, SplitDecomposition, SplitMode,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SgeMode {
    UnimodularZ,
    ModularZr,
}

#[derive(Clone, Debug)]
pub struct UnifiedSolverConfig {
    pub seed: u64,
    pub max_fb_cap: Option<usize>,
    pub split_mode: SplitMode,
    pub sge_mode: SgeMode,
    pub force_b8: bool,
    pub max_harvest_tuples: usize,
}

impl UnifiedSolverConfig {
    pub fn default_for_genus(genus: usize, seed: u64) -> Self {
        let (max_fb_cap, split_mode) = match genus {
            2 => (Some(36), SplitMode::PelletB1),
            3 => (Some(40), SplitMode::PelletB1),
            4 => (None, SplitMode::PelletB1),
            5 => (None, SplitMode::Quad1Lp),
            _ => (None, SplitMode::FullB2),
        };
        Self {
            seed,
            max_fb_cap,
            split_mode,
            sge_mode: SgeMode::UnimodularZ,
            force_b8: false,
            max_harvest_tuples: 400,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct StageAccounting {
    pub setup_ops: OpCounter,
    pub setup_jops: u64,
    pub harvest_ops: OpCounter,
    pub harvest_jops: u64,
    pub sge_ops: OpCounter,
    pub la_ops: OpCounter,
    pub order_discovery_ops: OpCounter,
    pub order_discovery_jops: u64,
    pub descent_ops: OpCounter,
    pub descent_jops: u64,
    pub verify_ops: OpCounter,
    pub verify_jops: u64,
}

impl StageAccounting {
    pub fn total_ops(&self) -> OpCounter {
        let mut t = OpCounter::default();
        t.add_assign(self.setup_ops);
        t.add_assign(self.harvest_ops);
        t.add_assign(self.sge_ops);
        t.add_assign(self.la_ops);
        t.add_assign(self.order_discovery_ops);
        t.add_assign(self.descent_ops);
        t.add_assign(self.verify_ops);
        t
    }

    pub fn total_jops(&self) -> u64 {
        self.setup_jops
            + self.harvest_jops
            + self.order_discovery_jops
            + self.descent_jops
            + self.verify_jops
    }
}

#[derive(Clone, Debug)]
pub struct UnifiedSolveReceipt {
    pub genus: usize,
    pub p: u64,
    pub order_free: bool,
    pub recovered_order_r: U256,
    pub crt_primes_used: usize,
    pub crt_submatrices: usize,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub fb_bound_satisfied: bool,
    pub relations_harvested: usize,
    pub bigray_stats: BiGrayStats,
    pub sge_stats: MarkowitzSgeStats,
    pub fb_logs_recovered: usize,
    pub fb_recovery_pct: f64,
    pub bw_block_size: usize,
    pub bw_spmv_passes: u64,
    pub bw_delayed_row_reductions: u64,
    pub bw_zero_mul_unit_nonzeros: u64,
    pub bw_total_nonzeros_touched: u64,
    pub bw_dense_fallback_used: bool,
    pub targets_count: usize,
    pub targets_verified: usize,
    pub recovered_dlogs: Vec<U256>,
    pub group_walk_steps: u64,
    pub tree_1lp_descents: u64,
    pub accounting: StageAccounting,
}

#[derive(Clone, Debug)]
struct LpIndex {
    fb_cols: usize,
    to_col: HashMap<QuadPlace, usize>,
    places: Vec<QuadPlace>,
}

impl LpIndex {
    fn new(fb_cols: usize) -> Self {
        Self {
            fb_cols,
            to_col: HashMap::new(),
            places: Vec::new(),
        }
    }

    fn get_or_insert(&mut self, qp: QuadPlace) -> usize {
        if let Some(&col) = self.to_col.get(&qp) {
            return col;
        }
        let col = self.fb_cols + self.places.len();
        self.places.push(qp);
        self.to_col.insert(qp, col);
        col
    }

    fn get(&self, qp: &QuadPlace) -> Option<usize> {
        self.to_col.get(qp).copied()
    }

    fn total_cols(&self) -> usize {
        self.fb_cols + self.places.len()
    }
}

fn decomp_to_int_row(dec: &SplitDecomposition, lp_idx: &mut LpIndex) -> IntRow {
    let mut row = IntRow::with_capacity(dec.deg1_terms.len() + dec.quad_terms.len());
    for &(i, c) in &dec.deg1_terms {
        if c != 0 {
            row.push((i, i64::from(c)));
        }
    }
    for &(qp, c) in &dec.quad_terms {
        if c != 0 {
            let col = lp_idx.get_or_insert(qp);
            row.push((col, i64::from(c)));
        }
    }
    row
}

fn harvest_relations_bigray(
    curve: &CurveG,
    fb: &FactorBase1,
    even: &EvenModelG,
    cfg: &UnifiedSolverConfig,
    rng: &mut Prng,
) -> Result<(Vec<IntRow>, LpIndex, BiGrayStats), String> {
    let g = curve.genus;
    let p = curve.p();
    let affine_idxs: Vec<usize> = (0..fb.len())
        .filter(|&i| even.fb_even_xy[i].is_some())
        .collect();
    if affine_idxs.len() < g + 1 {
        return Err(format!(
            "Insufficient affine even FB points ({}) for genus {g}",
            affine_idxs.len()
        ));
    }

    let mut sieve = BiGrayEvenSieveG::new(g, p, fb.len());
    let mut lp_idx = LpIndex::new(fb.len());
    let mut raw_rows: Vec<IntRow> = Vec::new();
    let mut seen_rows: HashSet<IntRow> = HashSet::new();
    let mut seen_tuples: HashSet<Vec<usize>> = HashSet::new();

    let active_non_base = affine_idxs.len().saturating_sub(g) as u16;
    let min_hits_deg_g: u16 = match cfg.split_mode {
        SplitMode::PelletB1 => {
            if g <= 3 {
                0
            } else {
                1.min(active_non_base)
            }
        }
        SplitMode::Quad1Lp | SplitMode::Quad2Lp | SplitMode::FullB2 => 0,
    };
    let min_hits_deg_gp1: u16 = match cfg.split_mode {
        SplitMode::PelletB1 => {
            if active_non_base <= 3 {
                0u16
            } else {
                2u16.min(active_non_base)
            }
        }
        SplitMode::Quad1Lp => {
            if active_non_base <= 4 {
                0u16
            } else {
                2u16.min(active_non_base)
            }
        }
        SplitMode::Quad2Lp | SplitMode::FullB2 => {
            if active_non_base <= 3 {
                0u16
            } else {
                1u16
            }
        }
    };

    let target_surplus = 16usize;
    let mut batch_decs = Vec::new();
    let mut chosen = vec![0usize; g];

    for tuple_iter in 0..cfg.max_harvest_tuples {
        let mut ok_tuple = false;
        for _ in 0..64 {
            let mut picked = Vec::with_capacity(g);
            while picked.len() < g {
                let idx = affine_idxs[(rng.next_u64() as usize) % affine_idxs.len()];
                if !picked.contains(&idx) {
                    picked.push(idx);
                }
            }
            picked.sort_unstable();
            if seen_tuples.insert(picked.clone()) {
                chosen.copy_from_slice(&picked);
                ok_tuple = true;
                break;
            }
        }
        if !ok_tuple {
            break;
        }

        batch_decs.clear();
        sieve.sweep_2d_tuple(
            curve,
            fb,
            even,
            &chosen,
            cfg.split_mode,
            min_hits_deg_g,
            min_hits_deg_gp1,
            96,
            rng,
            &mut batch_decs,
        );
        for dec in &batch_decs {
            let row = crate::linalg::normalize_int_row(&decomp_to_int_row(dec, &mut lp_idx));
            if !row.is_empty() && seen_rows.insert(row.clone()) {
                raw_rows.push(row);
            }
        }

        if tuple_iter >= 1 && (tuple_iter % 2 == 0 || raw_rows.len() >= fb.len() + 24) {
            let (rows_2c, cols_2c, fb_cov) =
                quick_2core_metrics(&raw_rows, fb.len(), lp_idx.total_cols());
            if rows_2c >= cols_2c + target_surplus && fb_cov == fb.len() {
                break;
            }
        }
    }

    let (r2c, c2c, fb_cov) = quick_2core_metrics(&raw_rows, fb.len(), lp_idx.total_cols());
    if r2c < c2c + 10 || fb_cov < fb.len() {
        for _ in 0..240 {
            let mut picked = Vec::with_capacity(g);
            while picked.len() < g {
                let idx = affine_idxs[(rng.next_u64() as usize) % affine_idxs.len()];
                if !picked.contains(&idx) {
                    picked.push(idx);
                }
            }
            picked.sort_unstable();
            if !seen_tuples.insert(picked.clone()) {
                continue;
            }
            batch_decs.clear();
            sieve.sweep_2d_tuple(
                curve,
                fb,
                even,
                &picked,
                cfg.split_mode,
                0,
                0,
                160,
                rng,
                &mut batch_decs,
            );
            for dec in &batch_decs {
                let row = crate::linalg::normalize_int_row(&decomp_to_int_row(dec, &mut lp_idx));
                if !row.is_empty() && seen_rows.insert(row.clone()) {
                    raw_rows.push(row);
                }
            }
            let (r_now, c_now, fc_now) =
                quick_2core_metrics(&raw_rows, fb.len(), lp_idx.total_cols());
            if r_now >= c_now + 14 && fc_now == fb.len() {
                break;
            }
        }
    }

    Ok((raw_rows, lp_idx, sieve.stats))
}

fn quick_2core_metrics(
    raw_rows: &[IntRow],
    fb_cols: usize,
    total_cols: usize,
) -> (usize, usize, usize) {
    let mut alive = vec![true; raw_rows.len()];
    loop {
        let mut deg = vec![0usize; total_cols];
        for (ri, row) in raw_rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            for &(c, v) in row {
                if v != 0 {
                    deg[c] += 1;
                }
            }
        }
        let mut changed = false;
        for (ri, row) in raw_rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            if row
                .iter()
                .any(|&(c, v)| v != 0 && c >= fb_cols && deg[c] <= 1)
            {
                alive[ri] = false;
                changed = true;
            }
        }
        if !changed {
            let mut active_rows = 0usize;
            let mut active_cols = 0usize;
            let mut fb_cov = 0usize;
            for (ri, &ok) in alive.iter().enumerate() {
                if ok && !raw_rows[ri].is_empty() {
                    active_rows += 1;
                }
            }
            for (c, &d) in deg.iter().enumerate() {
                if d > 0 {
                    active_cols += 1;
                    if c < fb_cols {
                        fb_cov += 1;
                    }
                }
            }
            return (active_rows, active_cols, fb_cov);
        }
    }
}

fn try_split_residual_odd(
    curve: &CurveG,
    fb: &FactorBase1,
    r_raw: &Poly,
    a_poly: &Poly,
    mode: SplitMode,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    try_split_residual_odd_rational(curve, fb, r_raw, a_poly, None, mode, rng)
}

/// Split odd-model residual `r_raw(x)` where `y = a_poly(x)` (`b0_opt = None`) or
/// `y = a_poly(x) / (x + b0)` (`b0_opt = Some(b0)` with `gcd(x + b0, r_raw) == 1`).
fn try_split_residual_odd_rational(
    curve: &CurveG,
    fb: &FactorBase1,
    r_raw: &Poly,
    a_poly: &Poly,
    b0_opt: Option<u64>,
    mode: SplitMode,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    let k = &curve.k;
    let r_mon = k.poly_make_monic(r_raw);
    let dr = r_mon.deg();
    if dr == 0 {
        return Some(SplitDecomposition::default());
    }
    let chi = pellet_disc_legendre(k, &r_mon);
    if mode == SplitMode::PelletB1 && dr >= 2 && chi == -1 {
        return None;
    }
    let x_poly = Poly::from_slice(&[0, 1]);
    let h1 = poly_pow_x_p_fast_monic(k, &r_mon);
    let g1 = k.poly_gcd(&k.poly_sub(&h1, &x_poly), &r_mon);

    let eval_y_linear = |x: u64| -> Option<u64> {
        let ax = k.poly_eval(a_poly, x);
        if let Some(b0) = b0_opt {
            let bx = k.add(x, b0);
            if bx == 0 {
                return None;
            }
            Some(k.mul(ax, k.inv(bx)))
        } else {
            Some(ax)
        }
    };
    let eval_v_quad = |qm: &Poly| -> Option<Poly> {
        let a_rem = k.poly_rem(a_poly, qm);
        if let Some(b0) = b0_opt {
            let q1 = qm.coeff(1);
            let neg_b0 = k.neg(b0);
            let val = k.poly_eval(qm, neg_b0);
            if val == 0 {
                return None;
            }
            let neg_inv_val = k.neg(k.inv(val));
            let inv_b = Poly::from_slice(&[k.mul(neg_inv_val, k.sub(q1, b0)), neg_inv_val]);
            Some(k.poly_mul_mod(&a_rem, &inv_b, qm))
        } else {
            Some(a_rem)
        }
    };

    let mut cof = r_mon;
    let mut dec = SplitDecomposition::default();
    if g1.deg() > 0 {
        let mut cur_g = g1;
        while cur_g.deg() > 0 {
            let mut roots = Vec::new();
            extract_linear_roots(k, &cur_g, rng, &mut roots);
            for r_root in roots {
                while k.poly_eval(&cof, r_root) == 0 {
                    let lin = Poly::from_slice(&[k.neg(r_root), 1]);
                    let (q, _) = k.poly_div_rem(&cof, &lin);
                    cof = q;
                    let yr = eval_y_linear(r_root)?;
                    match fb.resolve_point(r_root, yr) {
                        Ok(Some((ui, sgn))) => dec.accumulate_deg1(ui, i32::from(sgn)),
                        Ok(None) => {}
                        Err(_) => return None,
                    }
                }
            }
            cur_g = k.poly_gcd(&g1, &cof);
        }
    }

    let dc = cof.deg();
    if dc == 0 {
        dec.canonicalize();
        return Some(dec);
    }
    if mode == SplitMode::PelletB1 {
        return None;
    }
    if dc == 2 {
        let cof_m = k.poly_make_monic(&cof);
        let v_q = eval_v_quad(&cof_m)?;
        match canonicalize_quad_place(
            k,
            cof_m.coeff(0),
            cof_m.coeff(1),
            v_q.coeff(0),
            v_q.coeff(1),
        ) {
            Ok(Some((qp, sgn))) => {
                dec.accumulate_quad(qp, i32::from(sgn));
                dec.canonicalize();
                return Some(dec);
            }
            Ok(None) => {
                dec.canonicalize();
                return Some(dec);
            }
            Err(_) => return None,
        }
    }
    if (dc == 4 && mode == SplitMode::Quad2Lp)
        || (dc >= 4 && dc.is_multiple_of(2) && mode == SplitMode::FullB2)
    {
        if dc == 4 && chi == -1 {
            return None;
        }
        let cof_m = k.poly_make_monic(&cof);
        let h1_q = k.poly_rem(&h1, &cof_m);
        let h2 = k.poly_compose_mod(&h1_q, &h1_q, &cof_m);
        let g2 = k.poly_gcd(&k.poly_sub(&h2, &x_poly), &cof_m);
        if g2.deg() == dc {
            let mut quads = Vec::new();
            extract_irreducible_quads(k, &cof_m, rng, &mut quads);
            if quads.len() == dc / 2 {
                for qm in quads {
                    let v_q = eval_v_quad(&qm)?;
                    match canonicalize_quad_place(
                        k,
                        qm.coeff(0),
                        qm.coeff(1),
                        v_q.coeff(0),
                        v_q.coeff(1),
                    ) {
                        Ok(Some((qp, sgn))) => dec.accumulate_quad(qp, i32::from(sgn)),
                        Ok(None) => {}
                        Err(_) => return None,
                    }
                }
                dec.canonicalize();
                return Some(dec);
            }
        }
    }
    None
}

fn resolve_decomp_over_known(
    dec: &SplitDecomposition,
    lp_idx: &LpIndex,
    recoverable_cols: &HashSet<usize>,
    max_unseen_quads: usize,
) -> Result<Vec<(usize, i64)>, Option<Vec<QuadPlace>>> {
    let mut terms = Vec::with_capacity(dec.deg1_terms.len() + dec.quad_terms.len());
    for &(i, c) in &dec.deg1_terms {
        if c != 0 {
            if !recoverable_cols.contains(&i) {
                return Err(None);
            }
            terms.push((i, i64::from(c)));
        }
    }
    let mut unseen: Vec<QuadPlace> = Vec::new();
    for &(qp, c) in &dec.quad_terms {
        if c == 0 {
            continue;
        }
        if let Some(col) = lp_idx.get(&qp) {
            if recoverable_cols.contains(&col) {
                terms.push((col, i64::from(c)));
                continue;
            }
        }
        if !unseen.contains(&qp) {
            if unseen.len() >= max_unseen_quads {
                return Err(None);
            }
            unseen.push(qp);
        }
    }
    if !unseen.is_empty() {
        Err(Some(unseen))
    } else {
        Ok(terms)
    }
}

#[allow(clippy::too_many_arguments)]
fn substitute_unseen_quads_zero_walk(
    curve: &CurveG,
    fb: &FactorBase1,
    dec: &SplitDecomposition,
    unseen_quads: &[QuadPlace],
    mode: SplitMode,
    lp_idx: &LpIndex,
    recoverable_cols: &HashSet<usize>,
    rng: &mut Prng,
    tree_1lp_hits: &mut u64,
) -> Option<Vec<(usize, i64)>> {
    let mut descended: HashMap<QuadPlace, Vec<(usize, i64)>> =
        HashMap::with_capacity(unseen_quads.len());
    for &q_out in unseen_quads {
        let q_terms = descend_unseen_quad_1lp_zero_walk(
            curve,
            fb,
            &q_out,
            mode,
            lp_idx,
            recoverable_cols,
            rng,
        )?;
        *tree_1lp_hits += 1;
        descended.insert(q_out, q_terms);
    }
    let mut total: Vec<(usize, i64)> = Vec::new();
    for &(i, c) in &dec.deg1_terms {
        if c != 0 {
            total.push((i, -i64::from(c)));
        }
    }
    for &(qp, c) in &dec.quad_terms {
        if c == 0 {
            continue;
        }
        if let Some(q_terms) = descended.get(&qp) {
            let scale = -i64::from(c);
            for &(col, qv) in q_terms {
                total.push((col, scale * qv));
            }
        } else if let Some(col) = lp_idx.get(&qp) {
            total.push((col, -i64::from(c)));
        }
    }
    Some(total)
}

#[allow(clippy::too_many_arguments)]
fn algebraic_pencil_decompose_uv(
    curve: &CurveG,
    fb: &FactorBase1,
    u_t: &Poly,
    v_t: &Poly,
    mode: SplitMode,
    lp_idx: &LpIndex,
    recoverable_cols: &HashSet<usize>,
    allow_tree_1lp: bool,
    rng: &mut Prng,
    tree_1lp_hits: &mut u64,
) -> Option<Vec<(usize, i64)>> {
    let k = &curve.k;
    let p = k.p;
    let max_unseen = if allow_tree_1lp && curve.genus >= 3 {
        4
    } else {
        0
    };

    if let Some(dec0) = try_split_residual_odd(curve, fb, u_t, v_t, mode, rng) {
        if let Ok(terms) = resolve_decomp_over_known(&dec0, lp_idx, recoverable_cols, 0) {
            return Some(terms);
        }
    }

    let try_finish = |extra_fb: Option<(usize, i64)>,
                      dec: &SplitDecomposition,
                      rng: &mut Prng,
                      tree_hits: &mut u64|
     -> Option<Vec<(usize, i64)>> {
        match resolve_decomp_over_known(dec, lp_idx, recoverable_cols, max_unseen) {
            Ok(mut terms) => {
                for (_, c) in &mut terms {
                    *c = -*c;
                }
                if let Some((ei, ec)) = extra_fb {
                    terms.push((ei, -ec));
                }
                Some(terms)
            }
            Err(Some(unseen_quads)) if allow_tree_1lp && curve.genus >= 3 => {
                let mut total = substitute_unseen_quads_zero_walk(
                    curve,
                    fb,
                    dec,
                    &unseen_quads,
                    mode,
                    lp_idx,
                    recoverable_cols,
                    rng,
                    tree_hits,
                )?;
                if let Some((ei, ec)) = extra_fb {
                    total.push((ei, -ec));
                }
                Some(total)
            }
            _ => None,
        }
    };

    let mut eval_u = Vec::with_capacity(fb.len());
    let mut valid_fb = Vec::with_capacity(fb.len());
    for (i, pl) in fb.places.iter().enumerate() {
        if !recoverable_cols.contains(&i) {
            continue;
        }
        let ux = k.poly_eval(u_t, pl.x);
        if ux != 0 {
            eval_u.push(ux);
            valid_fb.push(i);
        }
    }
    let inv_u = k.batch_inv(&eval_u);
    let mut hit_counts = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(2 * valid_fb.len());
    for (pos, &i) in valid_fb.iter().enumerate() {
        let pl = fb.places[i];
        let vx = k.poly_eval(v_t, pl.x);
        let iu = inv_u[pos];
        let tp = k.mul(k.sub(pl.y_canon, vx), iu) as usize;
        if hit_counts[tp] == 0 {
            touched.push(tp);
        }
        hit_counts[tp] += 1;
        let tn = k.mul(k.sub(k.neg(pl.y_canon), vx), iu) as usize;
        if hit_counts[tn] == 0 {
            touched.push(tn);
        }
        hit_counts[tn] += 1;
    }
    touched.sort_unstable_by(|&a, &b| hit_counts[b].cmp(&hit_counts[a]).then(a.cmp(&b)));
    for &t_idx in touched.iter().take(48) {
        let t = t_idx as u64;
        let a_poly = k.poly_add(v_t, &k.poly_scale(u_t, t));
        let diff = k.poly_sub(&curve.f, &k.poly_sqr(&a_poly));
        let (r_raw, rem_z) = k.poly_div_rem(&diff, u_t);
        debug_assert!(rem_z.is_zero());
        if let Some(dec) = try_split_residual_odd(curve, fb, &r_raw, &a_poly, mode, rng) {
            if let Some(ans) = try_finish(None, &dec, rng, tree_1lp_hits) {
                return Some(ans);
            }
        }
    }
    if p <= 256 {
        for t in 0..p {
            if hit_counts[t as usize] != 0 {
                continue;
            }
            let a_poly = k.poly_add(v_t, &k.poly_scale(u_t, t));
            let diff = k.poly_sub(&curve.f, &k.poly_sqr(&a_poly));
            let (r_raw, rem_z) = k.poly_div_rem(&diff, u_t);
            debug_assert!(rem_z.is_zero());
            if let Some(dec) = try_split_residual_odd(curve, fb, &r_raw, &a_poly, mode, rng) {
                if let Some(ans) = try_finish(None, &dec, rng, tree_1lp_hits) {
                    return Some(ans);
                }
            }
        }
    }
    for &t_idx in &touched {
        hit_counts[t_idx] = 0;
    }

    let max_anchors = valid_fb.len().min(24);
    for (a_pos, &a_idx) in valid_fb.iter().take(max_anchors).enumerate() {
        let pa = fb.places[a_idx];
        let v_xa = k.poly_eval(v_t, pa.x);
        let inv_ua = inv_u[a_pos];
        let lin_a = Poly::from_slice(&[k.neg(pa.x), 1]);
        let lin_u = k.poly_mul(&lin_a, u_t);

        let mut denoms = Vec::with_capacity(valid_fb.len());
        let mut other_pos = Vec::with_capacity(valid_fb.len());
        for (j_pos, &j_idx) in valid_fb.iter().enumerate() {
            if j_idx == a_idx {
                continue;
            }
            let dx = k.sub(fb.places[j_idx].x, pa.x);
            denoms.push(k.mul(dx, eval_u[j_pos]));
            other_pos.push(j_pos);
        }
        let inv_denoms = k.batch_inv(&denoms);

        for &sgn_a in &[1i8, -1i8] {
            let ya = if sgn_a > 0 {
                pa.y_canon
            } else {
                k.neg(pa.y_canon)
            };
            let c_a = k.mul(k.sub(ya, v_xa), inv_ua);
            let a_base = k.poly_add(v_t, &k.poly_scale(u_t, c_a));

            touched.clear();
            for (k_i, &j_pos) in other_pos.iter().enumerate() {
                let pj = fb.places[valid_fb[j_pos]];
                let abx = k.poly_eval(&a_base, pj.x);
                let iden = inv_denoms[k_i];
                let s1 = k.mul(k.sub(pj.y_canon, abx), iden) as usize;
                if hit_counts[s1] == 0 {
                    touched.push(s1);
                }
                hit_counts[s1] += 1;
                let s2 = k.mul(k.sub(k.neg(pj.y_canon), abx), iden) as usize;
                if hit_counts[s2] == 0 {
                    touched.push(s2);
                }
                hit_counts[s2] += 1;
            }
            touched.sort_unstable_by(|&a, &b| hit_counts[b].cmp(&hit_counts[a]).then(a.cmp(&b)));

            for &a1_idx in touched.iter().take(24) {
                let a1 = a1_idx as u64;
                if a1 == 0 {
                    continue;
                }
                let a_poly = k.poly_add(&a_base, &k.poly_scale(&lin_u, a1));
                let diff = k.poly_sub(&k.poly_sqr(&a_poly), &curve.f);
                let (r_red, rem_z) = k.poly_div_rem(&diff, &lin_u);
                debug_assert!(rem_z.is_zero());
                if let Some(dec) = try_split_residual_odd(curve, fb, &r_red, &a_poly, mode, rng) {
                    if let Some(ans) =
                        try_finish(Some((a_idx, i64::from(sgn_a))), &dec, rng, tree_1lp_hits)
                    {
                        return Some(ans);
                    }
                }
            }
            if p <= 64 {
                for a1 in 1..p {
                    if hit_counts[a1 as usize] != 0 {
                        continue;
                    }
                    let a_poly = k.poly_add(&a_base, &k.poly_scale(&lin_u, a1));
                    let diff = k.poly_sub(&k.poly_sqr(&a_poly), &curve.f);
                    let (r_red, rem_z) = k.poly_div_rem(&diff, &lin_u);
                    debug_assert!(rem_z.is_zero());
                    if let Some(dec) = try_split_residual_odd(curve, fb, &r_red, &a_poly, mode, rng)
                    {
                        if let Some(ans) =
                            try_finish(Some((a_idx, i64::from(sgn_a))), &dec, rng, tree_1lp_hits)
                        {
                            return Some(ans);
                        }
                    }
                }
            }
            for &s in &touched {
                hit_counts[s] = 0;
            }
        }
    }

    None
}

/// Pure-algebraic `(1, g + 1)` Padé linear-denominator sieve over `(u_t, v_t)` (`deg(u_t) == g`,
/// `0` JOPS):
/// Scans duplicate-free affine functions `y * (x + b0) - (v_b(x) + (c0 + c1 * x) * u_t(x))` with
/// `v_b = (x + b0) * v_t mod u_t`, yielding exact residual `r(x) = ((x + b0)^2 * f(x) - a(x)^2) / u_t(x)`
/// of degree `g + 3` (`div(y*(x+b0) - a(x)) = D_t + D(r, a/(x+b0) mod r) = 0`).
/// Bucketing over `c0` as `c1` steps `0, 1, ...` costs `0 fmul` per FB point (pure additive stride `-x_j`).
#[allow(clippy::too_many_arguments)]
fn algebraic_pade1_sieve_decompose_uv(
    curve: &CurveG,
    fb: &FactorBase1,
    u_t: &Poly,
    v_t: &Poly,
    mode: SplitMode,
    lp_idx: &LpIndex,
    recoverable_cols: &HashSet<usize>,
    allow_tree_1lp: bool,
    rng: &mut Prng,
    tree_1lp_hits: &mut u64,
) -> Option<Vec<(usize, i64)>> {
    let k = &curve.k;
    let p = k.p;
    let g = curve.genus;
    let max_unseen = if allow_tree_1lp && g >= 3 { 4 } else { 0 };

    let mut valid_fb = Vec::with_capacity(fb.len());
    let mut eval_u = Vec::with_capacity(fb.len());
    for (i, pl) in fb.places.iter().enumerate() {
        if !recoverable_cols.contains(&i) {
            continue;
        }
        let ux = k.poly_eval(u_t, pl.x);
        if ux != 0 {
            valid_fb.push(i);
            eval_u.push(ux);
        }
    }
    if valid_fb.is_empty() {
        return None;
    }
    let inv_u = k.batch_inv(&eval_u);

    let x_u = k.poly_mul(&Poly::from_slice(&[0, 1]), u_t);
    let mut hit_counts = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(2 * valid_fb.len());
    let mut c0_plus = vec![0u64; valid_fb.len()];
    let mut c0_minus = vec![0u64; valid_fb.len()];
    let mut x_vals = vec![0u64; valid_fb.len()];
    for (pos, &idx) in valid_fb.iter().enumerate() {
        x_vals[pos] = fb.places[idx].x;
    }

    let b0_limit = p.min(32);
    let c1_limit = p.min(48);
    let min_hits_pass: &[u16] = if g >= 7 { &[4, 3] } else { &[3, 2] };

    for &min_hits in min_hits_pass {
        for b0 in 0..b0_limit {
            let neg_b0 = k.neg(b0);
            if k.poly_eval(u_t, neg_b0) == 0 {
                continue;
            }
            let b_poly = Poly::from_slice(&[b0, 1]);
            let b2_f = k.poly_mul(&k.poly_sqr(&b_poly), &curve.f);
            let v_b = k.poly_rem(&k.poly_mul(&b_poly, v_t), u_t);

            for (pos, &idx) in valid_fb.iter().enumerate() {
                let pl = fb.places[idx];
                let bx = k.add(pl.x, b0);
                let vbx = k.poly_eval(&v_b, pl.x);
                let by = k.mul(bx, pl.y_canon);
                let iu = inv_u[pos];
                c0_plus[pos] = k.mul(k.sub(by, vbx), iu);
                c0_minus[pos] = k.mul(k.sub(k.neg(by), vbx), iu);
            }

            let mut a_base = v_b;
            for c1 in 0..c1_limit {
                if c1 > 0 {
                    a_base = k.poly_add(&a_base, &x_u);
                    for pos in 0..valid_fb.len() {
                        let xj = x_vals[pos];
                        c0_plus[pos] = k.sub(c0_plus[pos], xj);
                        c0_minus[pos] = k.sub(c0_minus[pos], xj);
                    }
                }

                touched.clear();
                for pos in 0..valid_fb.len() {
                    if k.add(x_vals[pos], b0) == 0 {
                        continue;
                    }
                    let cp = c0_plus[pos] as usize;
                    if hit_counts[cp] == 0 {
                        touched.push(cp);
                    }
                    hit_counts[cp] += 1;
                    let cm = c0_minus[pos] as usize;
                    if hit_counts[cm] == 0 {
                        touched.push(cm);
                    }
                    hit_counts[cm] += 1;
                }

                let mut found: Option<Vec<(usize, i64)>> = None;
                for &c0_idx in &touched {
                    if hit_counts[c0_idx] < min_hits {
                        continue;
                    }
                    let c0 = c0_idx as u64;
                    let a_poly = k.poly_add(&a_base, &k.poly_scale(u_t, c0));
                    if k.poly_eval(&a_poly, neg_b0) == 0 {
                        continue;
                    }
                    let diff = k.poly_sub(&b2_f, &k.poly_sqr(&a_poly));
                    let (r_raw, rem_z) = k.poly_div_rem(&diff, u_t);
                    debug_assert!(rem_z.is_zero());
                    if let Some(dec) = try_split_residual_odd_rational(
                        curve,
                        fb,
                        &r_raw,
                        &a_poly,
                        Some(b0),
                        mode,
                        rng,
                    ) {
                        match resolve_decomp_over_known(&dec, lp_idx, recoverable_cols, max_unseen)
                        {
                            Ok(mut terms) => {
                                for (_, c) in &mut terms {
                                    *c = -*c;
                                }
                                found = Some(terms);
                                break;
                            }
                            Err(Some(unseen_quads)) if allow_tree_1lp && g >= 3 => {
                                if let Some(total) = substitute_unseen_quads_zero_walk(
                                    curve,
                                    fb,
                                    &dec,
                                    &unseen_quads,
                                    mode,
                                    lp_idx,
                                    recoverable_cols,
                                    rng,
                                    tree_1lp_hits,
                                ) {
                                    found = Some(total);
                                    break;
                                }
                            }
                            _ => {}
                        }
                    }
                }

                for &c0_idx in &touched {
                    hit_counts[c0_idx] = 0;
                }
                if found.is_some() {
                    return found;
                }
            }
        }
    }

    None
}

fn descend_unseen_quad_1lp_zero_walk(
    curve: &CurveG,
    fb: &FactorBase1,
    q_out: &QuadPlace,
    mode: SplitMode,
    lp_idx: &LpIndex,
    recoverable_cols: &HashSet<usize>,
    rng: &mut Prng,
) -> Option<Vec<(usize, i64)>> {
    let g = curve.genus;
    let k = &curve.k;
    let pad_cnt = g.saturating_sub(2);
    let q_u = Poly::from_slice(&[q_out.q0, q_out.q1, 1]);
    let q_v = Poly::from_slice(&[q_out.v0_canon, q_out.v1_canon]);

    for _trial in 0..16 {
        let mut pad_idxs = Vec::with_capacity(pad_cnt);
        let mut pad_sgns = Vec::with_capacity(pad_cnt);
        while pad_idxs.len() < pad_cnt {
            let idx = (rng.next_u64() as usize) % fb.len();
            if recoverable_cols.contains(&idx) && !pad_idxs.contains(&idx) {
                pad_idxs.push(idx);
                pad_sgns.push(if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 });
            }
        }

        let mut u_cur = q_u;
        let mut v_cur = q_v;
        for (&idx, &sgn) in pad_idxs.iter().zip(pad_sgns.iter()) {
            let pl = fb.places[idx];
            let yr = if sgn > 0 {
                pl.y_canon
            } else {
                k.neg(pl.y_canon)
            };
            let ux = k.poly_eval(&u_cur, pl.x);
            let vx = k.poly_eval(&v_cur, pl.x);
            let coef = k.mul(k.sub(yr, vx), k.inv(ux));
            v_cur = k.poly_add(&v_cur, &k.poly_scale(&u_cur, coef));
            let lin = Poly::from_slice(&[k.neg(pl.x), 1]);
            u_cur = k.poly_mul(&u_cur, &lin);
        }

        let mut dummy_hits = 0u64;
        if let Some(mut terms) = algebraic_pencil_decompose_uv(
            curve,
            fb,
            &u_cur,
            &v_cur,
            mode,
            lp_idx,
            recoverable_cols,
            false,
            rng,
            &mut dummy_hits,
        )
        .or_else(|| {
            algebraic_pade1_sieve_decompose_uv(
                curve,
                fb,
                &u_cur,
                &v_cur,
                mode,
                lp_idx,
                recoverable_cols,
                false,
                rng,
                &mut dummy_hits,
            )
        }) {
            for (&idx, &sgn) in pad_idxs.iter().zip(pad_sgns.iter()) {
                terms.push((idx, -i64::from(sgn)));
            }
            return Some(terms);
        }
    }
    None
}

fn interpolate_pad_fb_points(
    curve: &CurveG,
    fb: &FactorBase1,
    u_t: &Poly,
    v_t: &Poly,
    pad_idxs: &[usize],
    pad_sgns: &[i8],
) -> (Poly, Poly) {
    let k = &curve.k;
    let mut u_cur = *u_t;
    let mut v_cur = *v_t;
    for (&idx, &sgn) in pad_idxs.iter().zip(pad_sgns.iter()) {
        let pl = fb.places[idx];
        let yr = if sgn > 0 {
            pl.y_canon
        } else {
            k.neg(pl.y_canon)
        };
        let ux = k.poly_eval(&u_cur, pl.x);
        debug_assert!(ux != 0);
        let vx = k.poly_eval(&v_cur, pl.x);
        let coef = k.mul(k.sub(yr, vx), k.inv(ux));
        v_cur = k.poly_add(&v_cur, &k.poly_scale(&u_cur, coef));
        let lin = Poly::from_slice(&[k.neg(pl.x), 1]);
        u_cur = k.poly_mul(&u_cur, &lin);
    }
    (u_cur, v_cur)
}

#[allow(clippy::too_many_arguments)]
fn zero_walk_decompose_divisor(
    curve: &CurveG,
    fb: &FactorBase1,
    target: DivG,
    mode: SplitMode,
    lp_idx: &LpIndex,
    recoverable_cols: &HashSet<usize>,
    rng: &mut Prng,
    tree_1lp_hits: &mut u64,
) -> Option<Vec<(usize, i64)>> {
    if target.is_identity() {
        return Some(Vec::new());
    }
    let k = &curve.k;
    let g = curve.genus;
    let (u_t, v_t) = curve.unpack(&target);

    if let Some(dec0) = try_split_residual_odd(curve, fb, &u_t, &v_t, mode, rng) {
        match resolve_decomp_over_known(&dec0, lp_idx, recoverable_cols, if g >= 3 { 4 } else { 0 })
        {
            Ok(terms) => return Some(terms),
            Err(Some(unseen_quads)) if g >= 3 => {
                if let Some(mut neg_terms) = substitute_unseen_quads_zero_walk(
                    curve,
                    fb,
                    &dec0,
                    &unseen_quads,
                    mode,
                    lp_idx,
                    recoverable_cols,
                    rng,
                    tree_1lp_hits,
                ) {
                    for (_, c) in &mut neg_terms {
                        *c = -*c;
                    }
                    return Some(neg_terms);
                }
            }
            _ => {}
        }
    }

    if u_t.deg() == g {
        if let Some(terms) = algebraic_pencil_decompose_uv(
            curve,
            fb,
            &u_t,
            &v_t,
            mode,
            lp_idx,
            recoverable_cols,
            true,
            rng,
            tree_1lp_hits,
        )
        .or_else(|| {
            algebraic_pade1_sieve_decompose_uv(
                curve,
                fb,
                &u_t,
                &v_t,
                mode,
                lp_idx,
                recoverable_cols,
                true,
                rng,
                tree_1lp_hits,
            )
        }) {
            return Some(terms);
        }
    }

    let valid_known_fb: Vec<usize> = (0..fb.len())
        .filter(|&i| recoverable_cols.contains(&i) && k.poly_eval(&u_t, fb.places[i].x) != 0)
        .collect();
    if valid_known_fb.is_empty() {
        return None;
    }

    if u_t.deg() < g {
        let pad_cnt = g - u_t.deg();
        if valid_known_fb.len() >= pad_cnt {
            for _trial in 0..12 {
                let mut pad_idxs = Vec::with_capacity(pad_cnt);
                let mut pad_sgns = Vec::with_capacity(pad_cnt);
                while pad_idxs.len() < pad_cnt {
                    let pick = valid_known_fb[(rng.next_u64() as usize) % valid_known_fb.len()];
                    if !pad_idxs.contains(&pick) {
                        pad_idxs.push(pick);
                        pad_sgns.push(if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 });
                    }
                }
                let (u_pad, v_pad) =
                    interpolate_pad_fb_points(curve, fb, &u_t, &v_t, &pad_idxs, &pad_sgns);
                if let Some(mut terms) = algebraic_pencil_decompose_uv(
                    curve,
                    fb,
                    &u_pad,
                    &v_pad,
                    mode,
                    lp_idx,
                    recoverable_cols,
                    true,
                    rng,
                    tree_1lp_hits,
                )
                .or_else(|| {
                    algebraic_pade1_sieve_decompose_uv(
                        curve,
                        fb,
                        &u_pad,
                        &v_pad,
                        mode,
                        lp_idx,
                        recoverable_cols,
                        true,
                        rng,
                        tree_1lp_hits,
                    )
                }) {
                    for (&idx, &sgn) in pad_idxs.iter().zip(pad_sgns.iter()) {
                        terms.push((idx, -i64::from(sgn)));
                    }
                    return Some(terms);
                }
            }
        }
    }

    None
}

fn eval_int_terms_mod_r(
    terms: &[(usize, i64)],
    logs: &HashMap<usize, U256>,
    r: U256,
) -> Option<U256> {
    let mut acc = U256::ZERO;
    for &(col, c) in terms {
        if c == 0 {
            continue;
        }
        let &lv = logs.get(&col)?;
        acc = acc.add_mod(U256::from_i64_mod(c, r).mul_mod(lv, r), r);
    }
    Some(acc)
}

pub fn solve_unified_pure_ic_multi_target(
    curve: &CurveG,
    r_known: Option<U256>,
    d1: DivG,
    targets: &[DivG],
    cfg: &UnifiedSolverConfig,
) -> Result<UnifiedSolveReceipt, String> {
    if targets.is_empty() {
        return Err("At least 1 target divisor is required".into());
    }
    if curve.cartier_manin_rank != curve.genus || curve.cartier_manin_det == 0 {
        return Err("Curve failed ordinary Cartier-Manin rank/determinant guard".into());
    }
    let order_free = r_known.is_none();
    if order_free && cfg.sge_mode != SgeMode::UnimodularZ {
        return Err("Order-Free CRT mode requires SgeMode::UnimodularZ".into());
    }

    curve.reset_ops();
    let mut acc = StageAccounting::default();
    let mut rng = Prng::new(cfg.seed ^ ((curve.genus as u64) << 40) ^ curve.p());

    let ops0 = curve.ops();
    let jops0 = curve.jops();
    let fb = FactorBase1::build_capped(curve, cfg.max_fb_cap);
    if let Some(r) = r_known {
        assert_fb_bound(fb.len(), r)?;
    }
    let even = EvenModelG::build(curve, &fb)?;
    acc.setup_ops = curve.ops().delta_since(ops0);
    acc.setup_jops = curve.jops() - jops0;

    let ops1 = curve.ops();
    let jops1 = curve.jops();
    let (raw_rows, lp_idx, bigray_stats) =
        harvest_relations_bigray(curve, &fb, &even, cfg, &mut rng)?;
    acc.harvest_ops = curve.ops().delta_since(ops1);
    acc.harvest_jops = curve.jops() - jops1;
    let relations_harvested = raw_rows.len();

    let mut tree_1lp_hits = 0u64;
    #[allow(clippy::type_complexity)]
    let (
        r_exact,
        crt_primes_used,
        crt_submatrices,
        sge_stats,
        bw_receipt,
        logs,
        recoverable_cols,
        pre_d1_terms,
    ): (
        U256,
        usize,
        usize,
        MarkowitzSgeStats,
        DelayedBwReceipt,
        HashMap<usize, U256>,
        HashSet<usize>,
        Option<Vec<(usize, i64)>>,
    ) = match (r_known, cfg.sge_mode) {
        (Some(r), SgeMode::ModularZr) => {
            let ops_sge0 = curve.ops();
            let msge = modular_markowitz_sge(
                &raw_rows,
                fb.len(),
                lp_idx.total_cols(),
                4,
                4,
                10,
                r,
                &curve.k,
            );
            acc.sge_ops = curve.ops().delta_since(ops_sge0);
            if msge.rows_mod.len() < msge.active_cols.len() {
                return Err(format!(
                    "Insufficient independent relations after Modular SGE: {} rows < {} cols",
                    msge.rows_mod.len(),
                    msge.active_cols.len()
                ));
            }

            let ops_la0 = curve.ops();
            let bw = if cfg.force_b8 || msge.active_cols.len() >= 64 {
                solve_bw_mod_const::<8>(
                    &msge.rows_mod,
                    msge.active_cols.len(),
                    r,
                    cfg.seed,
                    &curve.k,
                )
                .or_else(|| {
                    solve_bw_mod_const::<4>(
                        &msge.rows_mod,
                        msge.active_cols.len(),
                        r,
                        cfg.seed ^ 0x4444,
                        &curve.k,
                    )
                })
            } else {
                solve_bw_mod_const::<4>(
                    &msge.rows_mod,
                    msge.active_cols.len(),
                    r,
                    cfg.seed ^ 0x4444,
                    &curve.k,
                )
            }
            .ok_or_else(|| {
                "Modular SGE Block Wiedemann failed to find right nullvector".to_string()
            })?;
            let logs = backsubstitute_mod_sge_logs(&msge, &bw.nullvec, r, &curve.k);
            acc.la_ops = curve.ops().delta_since(ops_la0);
            (r, 0, 0, msge.stats, bw, logs, msge.recoverable_cols, None)
        }
        (None, SgeMode::ModularZr) => {
            return Err("Order-Free CRT mode requires SgeMode::UnimodularZ".into());
        }
        (r_opt, SgeMode::UnimodularZ) => {
            let ops_sge0 = curve.ops();
            let sge = unimodular_markowitz_sge(
                &raw_rows,
                fb.len(),
                lp_idx.total_cols(),
                4,
                4,
                10,
                r_opt,
                &curve.k,
            );
            acc.sge_ops = curve.ops().delta_since(ops_sge0);
            if sge.active_cols.is_empty() || sge.rows_int.len() < sge.active_cols.len() {
                return Err(format!(
                    "Insufficient independent relations after SGE: raw={}, 2core=({}r,{}c), sge=({}r,{}c), fb={}",
                    raw_rows.len(),
                    sge.stats.rows_after_2core,
                    sge.stats.cols_after_2core,
                    sge.rows_int.len(),
                    sge.active_cols.len(),
                    fb.len()
                ));
            }

            let (r_use, crt_p, crt_s, d1_terms_opt) = if let Some(r) = r_opt {
                (r, 0usize, 0usize, None)
            } else {
                let ops_d0 = curve.ops();
                let jops_d0 = curve.jops();
                let d1_terms = zero_walk_decompose_divisor(
                    curve,
                    &fb,
                    d1,
                    cfg.split_mode,
                    &lp_idx,
                    &sge.recoverable_cols,
                    &mut rng,
                    &mut tree_1lp_hits,
                )
                .ok_or_else(|| "Order-Free zero-walk decomposition of D_1 failed".to_string())?;
                acc.descent_ops.add_assign(curve.ops().delta_since(ops_d0));
                acc.descent_jops += curve.jops() - jops_d0;

                let v1_core = project_target_to_sge_core(&sge, &d1_terms).ok_or_else(|| {
                    "Failed to project D_1 decomposition onto SGE core".to_string()
                })?;

                let ops_ord0 = curve.ops();
                let jops_ord0 = curve.jops();
                let (r_rec, primes_used, subs_used) = recover_order_via_crt(
                    &sge,
                    &v1_core,
                    cfg.seed ^ 0x04DE_4F4E,
                    &curve.k,
                    &mut |cand| curve.mul_u256(d1, cand).is_identity(),
                )
                .ok_or_else(|| "Order-Free CRT failed to recover subgroup order r".to_string())?;
                acc.order_discovery_ops = curve.ops().delta_since(ops_ord0);
                acc.order_discovery_jops = curve.jops() - jops_ord0;

                assert_fb_bound(fb.len(), r_rec)?;
                (r_rec, primes_used, subs_used, Some(d1_terms))
            };

            let ops_la0 = curve.ops();
            let bw = solve_right_nullvector_bw(
                &sge.rows_int,
                sge.active_cols.len(),
                r_use,
                cfg.seed,
                cfg.force_b8,
                &curve.k,
            )
            .ok_or_else(|| {
                "Sign-Split CSR Block Wiedemann failed to find right nullvector".to_string()
            })?;
            let logs = backsubstitute_sge_logs(&sge, &bw.nullvec, r_use, &curve.k);
            acc.la_ops = curve.ops().delta_since(ops_la0);
            (
                r_use,
                crt_p,
                crt_s,
                sge.stats,
                bw,
                logs,
                sge.recoverable_cols,
                d1_terms_opt,
            )
        }
    };

    assert!(
        !bw_receipt.dense_fallback_used,
        "0 dense fallback invariant violated"
    );
    let fb_logs_recovered = (0..fb.len()).filter(|i| logs.contains_key(i)).count();
    let fb_recovery_pct = 100.0 * (fb_logs_recovered as f64) / (fb.len().max(1) as f64);

    let ops_desc0 = curve.ops();
    let jops_desc0 = curve.jops();

    let d1_terms = if let Some(t) = pre_d1_terms {
        t
    } else {
        zero_walk_decompose_divisor(
            curve,
            &fb,
            d1,
            cfg.split_mode,
            &lp_idx,
            &recoverable_cols,
            &mut rng,
            &mut tree_1lp_hits,
        )
        .ok_or_else(|| {
            let (ud, _) = curve.unpack(&d1);
            format!(
                "Zero-walk algebraic decomposition of generator D_1 failed (g={}, p={}, deg_u={}, fb={}, rec={})",
                curve.genus,
                curve.p(),
                ud.deg(),
                fb.len(),
                recoverable_cols.len()
            )
        })?
    };
    let log_d1 = eval_int_terms_mod_r(&d1_terms, &logs, r_exact)
        .ok_or_else(|| "Missing log entry while evaluating D_1".to_string())?;
    let inv_log_d1 = log_d1
        .inv_mod(r_exact)
        .ok_or_else(|| "Degenerate log(D_1) == 0 mod r".to_string())?;

    let mut recovered_dlogs = Vec::with_capacity(targets.len());
    for (ti, &target_div) in targets.iter().enumerate() {
        let t_terms = zero_walk_decompose_divisor(
            curve,
            &fb,
            target_div,
            cfg.split_mode,
            &lp_idx,
            &recoverable_cols,
            &mut rng,
            &mut tree_1lp_hits,
        )
        .ok_or_else(|| {
            let (ut, _) = curve.unpack(&target_div);
            format!(
                "Zero-walk algebraic decomposition failed for target #{ti} (g={}, p={}, deg_u={}, fb={}, rec={})",
                curve.genus,
                curve.p(),
                ut.deg(),
                fb.len(),
                recoverable_cols.len()
            )
        })?;
        let log_t = eval_int_terms_mod_r(&t_terms, &logs, r_exact)
            .ok_or_else(|| format!("Missing log entry while evaluating target #{ti}"))?;
        let d_hat = log_t.mul_mod(inv_log_d1, r_exact);
        recovered_dlogs.push(d_hat);
    }
    acc.descent_ops
        .add_assign(curve.ops().delta_since(ops_desc0));
    acc.descent_jops += curve.jops() - jops_desc0;
    assert_eq!(
        acc.setup_jops, 0,
        "Zero-walk invariant violated: setup_jops must be 0"
    );
    assert_eq!(
        acc.harvest_jops, 0,
        "Zero-walk invariant violated: harvest_jops must be 0"
    );
    assert_eq!(
        acc.descent_jops, 0,
        "Zero-walk invariant violated: descent_jops must be 0"
    );

    let ops_v0 = curve.ops();
    let jops_v0 = curve.jops();
    let mut verified = 0usize;
    for (&target_div, &d_hat) in targets.iter().zip(recovered_dlogs.iter()) {
        let check = curve.mul_u256_rtl(d1, d_hat);
        if check == target_div {
            verified += 1;
        }
    }
    acc.verify_ops = curve.ops().delta_since(ops_v0);
    acc.verify_jops = curve.jops() - jops_v0;

    if verified != targets.len() {
        return Err(format!(
            "Coordinate-only verification mismatch: {verified}/{} targets verified",
            targets.len()
        ));
    }

    let sqrt_r_f = (r_exact.isqrt().as_u128_checked().unwrap_or(u128::MAX) as f64).max(1.0);
    let fb_over_sqrt_r = (fb.len() as f64) / sqrt_r_f;
    let fb_bound_satisfied = assert_fb_bound(fb.len(), r_exact).is_ok();

    Ok(UnifiedSolveReceipt {
        genus: curve.genus,
        p: curve.p(),
        order_free,
        recovered_order_r: r_exact,
        crt_primes_used,
        crt_submatrices,
        fb_size: fb.len(),
        fb_over_sqrt_r,
        fb_bound_satisfied,
        relations_harvested,
        bigray_stats,
        sge_stats,
        fb_logs_recovered,
        fb_recovery_pct,
        bw_block_size: bw_receipt.block_size,
        bw_spmv_passes: bw_receipt.sequential_spmv_passes,
        bw_delayed_row_reductions: bw_receipt.delayed_row_reductions,
        bw_zero_mul_unit_nonzeros: bw_receipt.zero_mul_unit_nonzeros,
        bw_total_nonzeros_touched: bw_receipt.total_nonzeros_touched,
        bw_dense_fallback_used: bw_receipt.dense_fallback_used,
        targets_count: targets.len(),
        targets_verified: verified,
        recovered_dlogs,
        group_walk_steps: acc.descent_jops,
        tree_1lp_descents: tree_1lp_hits,
        accounting: acc,
    })
}
