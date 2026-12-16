//! **Lead R4-L4**: Odd-Model Gray-Code Quintic-Residual Sieve + **Zero-Walk (`0 JOPS`) Algebraic
//! 2-Level Riemann-Roch / Gray Tree Target Descent** + Markowitz SGE (`R4-L3`) + CSR Delayed-Reduction
//! `b = 8` Block Wiedemann + **Unimodular-SGE Order-Free (`r = None`) Multi-Target `K in {1, 4, 16, 32}`**
//! up to `p = 1031` (`> 38`-bit prime `r`).
//!
//! ### Zero-Walk Algebraic Target Descent (`0 JOPS`!)
//! Given any coordinate-only divisor `D = (u_D, v_D)` (`1 <= d = deg u_D <= 4`):
//! - **Level 0**: Direct `R4-L1a` Pellet-Stickelberger + Addition-Chain Frobenius splitting of `u_D`.
//! - **Level 1a (`d = 4`)**: Direct degree-4 pointed pencil `q_t(x) = v_D(x) + t u_D(x)` (`t in F_p`),
//!   giving degree-5 residuals `R_t = (f_9 - q_t^2)/u_D` (`D + div_0(R_t) = 0`).
//! - **Level 1b (`1 <= d <= 4`)**: Degree-5 Riemann-Roch anchor pencils `W_{a, t}(x) = V_a(x) + t U_a(x)`
//!   (`t in F_p \ {0}`), where `U_a(x) = u_D(x) * prod_{j=1}^{5-d} (x - x_{a_j})` (`deg U_a = 5`) and
//!   `V_a(x)` (`deg V_a <= 4`) matches `v_D mod u_D` and `V_a(x_{a_j}) = s_{a_j} y_{a_j}` via pure
//!   polynomial CRT interpolation (`0 JOPS`!). Every `t != 0` gives exact degree-5 quotient
//!   `R_{a, t}(x) = monic((f_9 - W_{a, t}^2) / U_a)` satisfying:
//!   `D + sum_{j=1}^{5-d} s_{a_j} [P_{a_j}] + sum_{m=1}^5 [(z_m, W_{a, t}(z_m))] = 0` in `Jac(C_4)(F_p)`!
//! - **Level 2**: Any `1LP` hit (`<= 1` unsolved degree-1 affine point `Q_LP = (x_LP, y_LP)`) is
//!   decomposed into `B union L_solved` in `0 JOPS` via anchored Gray-code lines through `Q_LP`.

use std::collections::{HashMap, HashSet};

use crate::block_wiedemann_b8::{
    block_wiedemann_full_logs_frozen_r3_b4, solve_r5_sge_sign_split_bw_full_logs,
    solve_sge_delayed_bw_full_logs, R4SgeBwStats,
};
use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{
    is_prime_u128, jacobi_symbol_u64, BigUint, FieldTables, ModR, OpCounter, Rng64,
};
use crate::order::prime_factors_u128;
use crate::pellet_ntt_tree::split_pellet_addition_chain_monic;
use crate::poly::{interpolate_lagrange, split_monic_quadratic, Poly, SplitOutcome};
use crate::sge::{
    build_bounded_2core, certify_lattice_multiple_crt_sge, Bounded2CoreSystem, IntCycleExtractor,
    IntRelation, LpGraphDsu, LpKey, Relation, UnimodularIntSgeStats,
};

/// Canonical affine factor base `B = {(x_i, y_i) : 0 <= y_i <= (p-1)/2}` on `C_4 : y^2 = f_9(x)`,
/// with `|B| / sqrt(r) < 0.50` asserted programmatically before every DLP solve.
#[derive(Clone, Debug)]
pub struct FactorBase {
    pub xs: Vec<u64>,
    pub ys: Vec<u64>,
    pub divs: Vec<Div4>,
    pub x_to_col: Vec<u16>,
    /// Flat `n * n` table where `inv_dx[d * n + c] = (xs[c] - xs[d])^{-1} mod p` for `c != d`.
    pub inv_dx: Vec<u64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointClass {
    Fb { col: usize, sign: i8 },
    Deg1Lp { key: LpKey, sign: i8 },
}

impl FactorBase {
    /// GTTD-calibrated factor-base cardinality `|B|` for general ordinary Genus-4 curves over `F_p`.
    pub fn gttd_nb_g4(p: u64) -> usize {
        let raw = ((p as f64).powf(0.64) * 1.15).round() as usize;
        let max_cap = ((p as usize) / 3).max(9);
        raw.clamp(8, max_cap.min(112))
    }

    pub fn build(
        curve: &Curve4,
        tables: &FieldTables,
        target_size: usize,
        include_dx_table: bool,
        ops: &mut OpCounter,
    ) -> Self {
        let p = curve.p();
        let mut xs = Vec::with_capacity(target_size);
        let mut ys = Vec::with_capacity(target_size);
        let mut divs = Vec::with_capacity(target_size);
        let mut x_to_col = vec![u16::MAX; p as usize];

        for x in 0..p {
            if xs.len() >= target_size {
                break;
            }
            let y2 = curve.f.eval(x, &curve.fp, ops);
            let sq = tables.sqrt[y2 as usize];
            if sq == u32::MAX {
                continue;
            }
            let y_can = u64::from(sq);
            let div = curve
                .point_divisor(x, y_can, ops)
                .expect("certified affine FB point");
            let col = xs.len();
            x_to_col[x as usize] = col as u16;
            xs.push(x);
            ys.push(y_can);
            divs.push(div);
        }

        let n = xs.len();
        let mut inv_dx = Vec::new();
        if include_dx_table && n > 1 {
            inv_dx = vec![0u64; n * n];
            let pairs = n * (n - 1) / 2;
            let mut diffs = Vec::with_capacity(pairs);
            for d in 0..n {
                for c in (d + 1)..n {
                    diffs.push(curve.fp.sub(xs[c], xs[d], ops));
                }
            }
            let mut invs = vec![0u64; pairs];
            curve.fp.batch_inv(&diffs, &mut invs, ops);
            let mut idx = 0usize;
            for d in 0..n {
                for c in (d + 1)..n {
                    let inv_cd = invs[idx];
                    idx += 1;
                    inv_dx[d * n + c] = inv_cd;
                    inv_dx[c * n + d] = curve.fp.neg(inv_cd, ops);
                }
            }
        }

        Self {
            xs,
            ys,
            divs,
            x_to_col,
            inv_dx,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.xs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.xs.is_empty()
    }

    #[inline]
    pub fn fb_over_sqrt_r(&self, r: u128) -> f64 {
        (self.xs.len() as f64) / (r as f64).sqrt()
    }

    /// Programmatically enforce `|B| / sqrt(r) < 0.50` before every Pure-IC DLP solve (`#84` §1.a).
    #[inline]
    pub fn assert_sub_sqrt_bound(&self, r: u128) -> f64 {
        let ratio = self.fb_over_sqrt_r(r);
        assert!(
            ratio < 0.50,
            "Pure-IC factor-base bound violated: |B|/sqrt(r) = {ratio:.4} >= 0.50 (|B|={}, r={r})",
            self.xs.len()
        );
        ratio
    }

    #[inline]
    pub fn classify_point(&self, p: u64, x: u64, y: u64) -> PointClass {
        let half = (p - 1) / 2;
        let sign = if y <= half { 1i8 } else { -1i8 };
        let col = self.x_to_col[x as usize];
        if col != u16::MAX {
            PointClass::Fb {
                col: col as usize,
                sign,
            }
        } else {
            PointClass::Deg1Lp {
                key: LpKey::Deg1(x as u32),
                sign,
            }
        }
    }
}

pub fn intern_lp(lp_map: &mut HashMap<LpKey, usize>, key: LpKey) -> usize {
    let next = lp_map.len();
    *lp_map.entry(key).or_insert(next)
}

#[derive(Clone, Debug, Default)]
pub struct SieveTelemetry {
    pub lines_sieved: u64,
    pub candidate_bins_inspected: u64,
    pub rels_0lp: usize,
    pub rels_1lp: usize,
    pub rels_2lp: usize,
}

/// Generational `O(1)`-cleared slope-binning buffer over `t in F_p`.
pub struct SlopeSieveScratch {
    pub p: usize,
    pub stamp: Vec<u32>,
    pub counts: Vec<u8>,
    pub hits: Vec<[u16; 6]>,
    pub cur_gen: u32,
    pub hot_bins: Vec<u64>,
}

impl SlopeSieveScratch {
    pub fn new(p: u64) -> Self {
        let n = p as usize;
        Self {
            p: n,
            stamp: vec![0u32; n],
            counts: vec![0u8; n],
            hits: vec![[0u16; 6]; n],
            cur_gen: 1,
            hot_bins: Vec::with_capacity(32),
        }
    }

    #[inline]
    pub fn next_line(&mut self) {
        self.cur_gen = self.cur_gen.wrapping_add(1);
        if self.cur_gen == 0 {
            self.stamp.fill(0);
            self.cur_gen = 1;
        }
        self.hot_bins.clear();
    }

    #[inline]
    pub fn record_hit(&mut self, t: u64, col: usize) {
        self.record_hit_threshold(t, col, 3);
    }

    #[inline]
    pub fn record_hit_threshold(&mut self, t: u64, col: usize, min_hot_hits: u8) {
        let ti = t as usize;
        if self.stamp[ti] != self.cur_gen {
            self.stamp[ti] = self.cur_gen;
            self.counts[ti] = 1;
            self.hits[ti][0] = col as u16;
            if min_hot_hits <= 1 {
                self.hot_bins.push(t);
            }
        } else {
            let cnt = self.counts[ti] as usize;
            if cnt < 6 {
                self.hits[ti][cnt] = col as u16;
            }
            let new_cnt = (cnt + 1) as u8;
            self.counts[ti] = new_cnt;
            if new_cnt == min_hot_hits {
                self.hot_bins.push(t);
            }
        }
    }
}

/// Extract a `0LP / 1LP / 2LP` relation from a hot slope bin `t` on either:
/// - a degree-4 pointed pencil `w_t(x) = v_4(x) + t u_4(x)` (`deg u = 4`), OR
/// - a degree-5 Riemann-Roch anchor pencil `w_t(x) = V_5(x) + t U_5(x)` (`deg u = 5, t != 0`),
///   using **Lead R4-L1a** zero-`fmul` Pellet-Stickelberger quadratic cofactor check.
#[allow(clippy::too_many_arguments)]
pub fn extract_quintic_residual_relation(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    t: u64,
    hit_cols: &[u16],
    base_fb: &[(usize, i64)],
    alpha: i128,
    beta: i128,
    seen_wt: &mut HashSet<[u64; 6]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> Option<IntRelation> {
    telem.candidate_bins_inspected += 1;
    let fp = &curve.fp;
    let du = u.deg();
    if (du != 4 && du != 5) || (du == 5 && t == 0) {
        return None;
    }
    let tu = u.scale(t, fp, ops);
    let wt = v.add(&tu, fp, ops);
    let key_wt = [wt.c[0], wt.c[1], wt.c[2], wt.c[3], wt.c[4], wt.c[5]];
    if seen_wt.contains(&key_wt) {
        return None;
    }

    let wt_sq = wt.sqr(fp, ops);
    let num = curve.f.sub(&wt_sq, fp, ops);
    let (raw_quot, div_rem) = num.divrem(u, fp, ops);
    if !div_rem.is_zero() || raw_quot.deg() != GENUS + 1 {
        return None;
    }
    let mut rem_poly = raw_quot.make_monic(fp, ops);

    let mut roots_x: Vec<u64> = Vec::with_capacity(5);
    for &col_u16 in hit_cols {
        let x_c = fb.xs[col_u16 as usize];
        let lin = Poly::x_minus(x_c, fp, ops);
        while rem_poly.deg() >= 1 && rem_poly.eval(x_c, fp, ops) == 0 {
            rem_poly = rem_poly.div_exact(&lin, fp, ops);
            roots_x.push(x_c);
        }
    }

    if rem_poly.deg() > 2 {
        for &(b_col, _) in base_fb {
            let x_b = fb.xs[b_col];
            if rem_poly.deg() >= 1 && rem_poly.eval(x_b, fp, ops) == 0 {
                let lin = Poly::x_minus(x_b, fp, ops);
                while rem_poly.deg() >= 1 && rem_poly.eval(x_b, fp, ops) == 0 {
                    rem_poly = rem_poly.div_exact(&lin, fp, ops);
                    roots_x.push(x_b);
                }
            }
        }
    }

    match rem_poly.deg() {
        0 => {}
        1 => {
            roots_x.push(fp.neg(rem_poly.c[0], ops));
        }
        2 => {
            // Lead R4-L1a Pellet-Stickelberger zero-fmul Jacobi prefilter before sqrt lookup:
            let b1 = rem_poly.c[1];
            let b0 = rem_poly.c[0];
            let disc = fp.sub(fp.sqr(b1, ops), fp.dbl(fp.dbl(b0, ops), ops), ops);
            let jac = jacobi_symbol_u64(disc, fp.p);
            if jac == -1 {
                return None;
            }
            if jac == 0 {
                let r_dbl = fp.mul(fp.neg(b1, ops), fp.inv2, ops);
                roots_x.push(r_dbl);
                roots_x.push(r_dbl);
            } else {
                let [r1, r2] = split_monic_quadratic(tables, b1, b0, ops)?;
                roots_x.push(r1);
                roots_x.push(r2);
            }
        }
        _ => return None,
    }

    if roots_x.len() != GENUS + 1 {
        return None;
    }

    let p = curve.p();
    let mut rel_fb = base_fb.to_vec();
    let mut rel_lps: Vec<(usize, i8)> = Vec::with_capacity(2);
    let mut raw_lp_count = 0usize;

    for &zx in &roots_x {
        let wz = wt.eval(zx, fp, ops);
        match fb.classify_point(p, zx, wz) {
            PointClass::Fb { col, sign } => {
                rel_fb.push((col, i64::from(sign)));
            }
            PointClass::Deg1Lp { key, sign } => {
                raw_lp_count += 1;
                if raw_lp_count > 2 {
                    return None;
                }
                let lp_id = intern_lp(lp_map, key);
                rel_lps.push((lp_id, sign));
            }
        }
    }

    let mut rel = IntRelation {
        fb: rel_fb,
        lps: rel_lps,
        alpha,
        beta,
    };
    rel.canonicalize();
    if rel.fb.is_empty() && rel.lps.is_empty() && rel.alpha == 0 && rel.beta == 0 {
        return None;
    }
    if rel.lps.len() > 2 {
        return None;
    }

    seen_wt.insert(key_wt);
    match rel.lps.len() {
        0 => telem.rels_0lp += 1,
        1 => telem.rels_1lp += 1,
        2 => telem.rels_2lp += 1,
        _ => {}
    }
    Some(rel)
}

/// Sieve a single degree-4 (`u_4, v_4`) OR degree-5 Riemann-Roch (`U_5, V_5`) algebraic pencil
/// across all `t in F_p` (`t != 0` when `deg u == 5`) using ONE Montgomery batch inversion (`0 JOPS`!).
#[allow(clippy::too_many_arguments)]
pub fn sieve_single_algebraic_pencil(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    base_fb: &[(usize, i64)],
    alpha: i128,
    beta: i128,
    scratch: &mut SlopeSieveScratch,
    seen_wt: &mut HashSet<[u64; 6]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> Vec<IntRelation> {
    let mut out = Vec::new();
    let du = u.deg();
    if du != 4 && du != 5 {
        return out;
    }
    let fp = &curve.fp;
    let n_fb = fb.len();
    let mut active_cols = Vec::with_capacity(n_fb);
    let mut u_vals = Vec::with_capacity(n_fb);
    let mut v_vals = Vec::with_capacity(n_fb);

    for (c, &xc) in fb.xs.iter().enumerate() {
        let uv = u.eval(xc, fp, ops);
        if uv == 0 {
            continue;
        }
        active_cols.push(c);
        u_vals.push(uv);
        v_vals.push(v.eval(xc, fp, ops));
    }
    if active_cols.len() < 3 {
        return out;
    }
    let mut inv_u = vec![0u64; u_vals.len()];
    fp.batch_inv(&u_vals, &mut inv_u, ops);

    scratch.next_line();
    telem.lines_sieved += 1;
    for (idx, &c) in active_cols.iter().enumerate() {
        let yc = fb.ys[c];
        let vc = v_vals[idx];
        let iu = inv_u[idx];
        let tp = fp.mul(fp.sub(yc, vc, ops), iu, ops);
        if du == 4 || tp != 0 {
            scratch.record_hit(tp, c);
        }
        if yc != 0 {
            let neg_yc = fp.neg(yc, ops);
            let tm = fp.mul(fp.sub(neg_yc, vc, ops), iu, ops);
            if du == 4 || tm != 0 {
                scratch.record_hit(tm, c);
            }
        }
    }

    let mut hot = scratch.hot_bins.clone();
    // Inspect highest-hit bins (`>= 4` hits => `0LP` or `1LP`!) first:
    hot.sort_unstable_by_key(|&t| std::cmp::Reverse(scratch.counts[t as usize]));
    for t in hot {
        let ti = t as usize;
        let cnt = (scratch.counts[ti] as usize).min(6);
        let hit_slice = scratch.hits[ti];
        if let Some(rel) = extract_quintic_residual_relation(
            curve,
            tables,
            fb,
            u,
            v,
            t,
            &hit_slice[..cnt],
            base_fb,
            alpha,
            beta,
            seen_wt,
            lp_map,
            telem,
            ops,
        ) {
            out.push(rel);
        }
    }
    out
}

/// Build an exact degree-5 Riemann-Roch polynomial pair `(U_5, V_5)` matching `D = (u_d, v_d)`
/// (`1 <= d = deg u_d <= 4`) and `5 - d` distinct FB anchor points `anchors = [(col_j, sign_j)]`
/// via pure polynomial Chinese Remainder interpolation (`0 JOPS`!).
pub fn build_deg5_riemann_roch_anchor(
    curve: &Curve4,
    fb: &FactorBase,
    u_d: &Poly,
    v_d: &Poly,
    anchors: &[(usize, i8)],
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    let d = u_d.deg();
    if d == 0 || d > 4 || d + anchors.len() != 5 {
        return None;
    }
    let fp = &curve.fp;
    let mut u_cur = *u_d;
    let mut v_cur = *v_d;
    for &(col_a, sign_a) in anchors {
        let xa = fb.xs[col_a];
        let u_at_xa = u_cur.eval(xa, fp, ops);
        if u_at_xa == 0 {
            return None;
        }
        let ya = if sign_a >= 0 {
            fb.ys[col_a]
        } else {
            fp.neg(fb.ys[col_a], ops)
        };
        let v_at_xa = v_cur.eval(xa, fp, ops);
        let inv_ua = fp.inv(u_at_xa, ops);
        let lambda = fp.mul(fp.sub(ya, v_at_xa, ops), inv_ua, ops);
        v_cur = v_cur.add(&u_cur.scale(lambda, fp, ops), fp, ops);
        let lin = Poly::x_minus(xa, fp, ops);
        u_cur = u_cur.mul(&lin, fp, ops);
    }
    debug_assert_eq!(u_cur.deg(), 5);
    Some((u_cur, v_cur))
}

/// Harvest `need_count` pure algebraic relations coupling `d_div` (`alpha` or `beta` nonzero) into
/// an existing homogeneous LP graph `dsu` with **ZERO Jacobian group walks (`0 JOPS`!)**.
#[allow(clippy::too_many_arguments)]
pub fn couple_divisor_zero_walk_into_dsu(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    d_div: &Div4,
    alpha: i128,
    beta: i128,
    need_count: usize,
    dsu: &mut LpGraphDsu,
    int_rels: &mut Vec<IntRelation>,
    scratch: &mut SlopeSieveScratch,
    seen_wt: &mut HashSet<[u64; 6]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> usize {
    let jops_before = ops.jops;
    if d_div.is_identity() {
        return 0;
    }
    let (u_d, v_d) = curve.unpack(d_div);
    let d = u_d.deg();
    let mut got = 0usize;

    // 0. Check direct complete splitting of `u_d` into `B union dsu`:
    if let SplitOutcome::LinearRoots(roots) =
        split_pellet_addition_chain_monic(tables, &u_d, None, false, ops)
    {
        if roots.len() == d && roots.windows(2).all(|w| w[0] != w[1]) {
            let mut rel_fb = Vec::with_capacity(d);
            let mut rel_lps = Vec::new();
            for &xr in &roots {
                let yr = v_d.eval(xr, &curve.fp, ops);
                // D = sum [(xr, yr)] => sum [(xr, yr)] - D = 0 => -sum [(xr, yr)] + D = 0!
                match fb.classify_point(curve.p(), xr, yr) {
                    PointClass::Fb { col, sign } => rel_fb.push((col, -i64::from(sign))),
                    PointClass::Deg1Lp { key, sign } => {
                        let id = intern_lp(lp_map, key);
                        rel_lps.push((id, -sign));
                    }
                }
            }
            let mut rel = IntRelation {
                fb: rel_fb,
                lps: rel_lps,
                alpha,
                beta,
            };
            rel.canonicalize();
            if rel.lps.len() <= 2 && dsu.would_form_cycle(&rel.lps) {
                dsu.add_relation_lps(&rel.lps);
                int_rels.push(rel);
                got += 1;
                if got >= need_count {
                    assert_eq!(ops.jops, jops_before);
                    return got;
                }
            }
        }
    }

    // 1. If `d == 4`, run the direct degree-4 pointed pencil `v_d(x) + t u_d(x)` (`t in F_p`):
    if d == 4 {
        let found = sieve_single_algebraic_pencil(
            curve,
            tables,
            fb,
            &u_d,
            &v_d,
            &[],
            alpha,
            beta,
            scratch,
            seen_wt,
            lp_map,
            telem,
            ops,
        );
        for rel in found {
            if dsu.would_form_cycle(&rel.lps) {
                dsu.add_relation_lps(&rel.lps);
                int_rels.push(rel);
                got += 1;
                if got >= need_count {
                    assert_eq!(ops.jops, jops_before);
                    return got;
                }
            }
        }
    }

    // 2. Sweep degree-5 Riemann-Roch anchor pencils `W_{a, t}(x) = V_a(x) + t U_a(x)` (`t != 0`):
    let n_fb = fb.len();
    let pad_k = 5 - d;
    let max_trials = n_fb * 4;
    for trial in 0..max_trials {
        let mut anchors: Vec<(usize, i8)> = Vec::with_capacity(pad_k);
        let mut col_cursor = (trial / 2) % n_fb;
        let first_sign: i8 = if (trial & 1) == 0 || fb.ys[col_cursor] == 0 {
            1
        } else {
            -1
        };
        let mut step_guard = 0usize;
        while anchors.len() < pad_k && step_guard < n_fb {
            let xc = fb.xs[col_cursor];
            if u_d.eval(xc, &curve.fp, ops) != 0 && anchors.iter().all(|&(ac, _)| ac != col_cursor)
            {
                let s = if anchors.is_empty() { first_sign } else { 1 };
                anchors.push((col_cursor, s));
            }
            col_cursor = (col_cursor + 7) % n_fb;
            step_guard += 1;
        }
        if anchors.len() != pad_k {
            continue;
        }
        let Some((u5, v5)) = build_deg5_riemann_roch_anchor(curve, fb, &u_d, &v_d, &anchors, ops)
        else {
            continue;
        };
        let base_fb: Vec<(usize, i64)> = anchors.iter().map(|&(c, s)| (c, i64::from(s))).collect();
        let found = sieve_single_algebraic_pencil(
            curve, tables, fb, &u5, &v5, &base_fb, alpha, beta, scratch, seen_wt, lp_map, telem,
            ops,
        );
        for rel in found {
            if dsu.would_form_cycle(&rel.lps) {
                dsu.add_relation_lps(&rel.lps);
                int_rels.push(rel);
                got += 1;
                if got >= need_count {
                    assert_eq!(ops.jops, jops_before);
                    return got;
                }
            }
        }
    }

    // 3. Degree-6 Riemann-Roch sections `div(y - V_6(x))` (`0 JOPS`!) for ALL `1 <= d <= 4` when `got < need_count`:
    if (1..=4).contains(&d) && got < need_count && n_fb >= (6 - d) {
        let fp = &curve.fp;
        let need_base = 4 - d;
        let base_shifts = if need_base == 0 { 1usize } else { 4usize };
        for b_shift in 0..base_shifts {
            let mut u_base = u_d;
            let mut v_base = v_d;
            let mut base_anchors: Vec<(usize, i8)> = Vec::with_capacity(need_base);
            if need_base > 0 {
                let mut cur = (b_shift * 5) % n_fb;
                let mut guard = 0usize;
                while base_anchors.len() < need_base && guard < n_fb {
                    let xa = fb.xs[cur];
                    let u_at_xa = u_base.eval(xa, fp, ops);
                    if u_at_xa != 0 && base_anchors.iter().all(|&(ac, _)| ac != cur) {
                        let s_a: i8 =
                            if ((b_shift + base_anchors.len()) & 1) == 0 || fb.ys[cur] == 0 {
                                1
                            } else {
                                -1
                            };
                        let ya = if s_a > 0 {
                            fb.ys[cur]
                        } else {
                            fp.neg(fb.ys[cur], ops)
                        };
                        let v_at_xa = v_base.eval(xa, fp, ops);
                        let inv_ua = fp.inv(u_at_xa, ops);
                        let lam = fp.mul(fp.sub(ya, v_at_xa, ops), inv_ua, ops);
                        v_base = v_base.add(&u_base.scale(lam, fp, ops), fp, ops);
                        let lin = Poly::x_minus(xa, fp, ops);
                        u_base = u_base.mul(&lin, fp, ops);
                        base_anchors.push((cur, s_a));
                    }
                    cur = (cur + 3) % n_fb;
                    guard += 1;
                }
                if base_anchors.len() != need_base || u_base.deg() != 4 {
                    continue;
                }
            }

            for c1 in 0..n_fb {
                if base_anchors.iter().any(|&(ac, _)| ac == c1) {
                    continue;
                }
                let x1 = fb.xs[c1];
                let u_at_x1 = u_base.eval(x1, fp, ops);
                if u_at_x1 == 0 {
                    continue;
                }
                let inv_u1 = fp.inv(u_at_x1, ops);
                let v_at_x1 = v_base.eval(x1, fp, ops);
                let lin1 = Poly::x_minus(x1, fp, ops);
                let u5_1 = u_base.mul(&lin1, fp, ops);
                let signs1: &[i8] = if fb.ys[c1] == 0 { &[1] } else { &[1, -1] };
                for &s1 in signs1 {
                    let y1 = if s1 > 0 {
                        fb.ys[c1]
                    } else {
                        fp.neg(fb.ys[c1], ops)
                    };
                    let lam1 = fp.mul(fp.sub(y1, v_at_x1, ops), inv_u1, ops);
                    let v5_1 = v_base.add(&u_base.scale(lam1, fp, ops), fp, ops);
                    for c2 in (c1 + 1)..n_fb {
                        if base_anchors.iter().any(|&(ac, _)| ac == c2) {
                            continue;
                        }
                        let x2 = fb.xs[c2];
                        let u5_at_x2 = u5_1.eval(x2, fp, ops);
                        if u5_at_x2 == 0 {
                            continue;
                        }
                        let inv_u5_2 = fp.inv(u5_at_x2, ops);
                        let v5_at_x2 = v5_1.eval(x2, fp, ops);
                        let lin2 = Poly::x_minus(x2, fp, ops);
                        let u6 = u5_1.mul(&lin2, fp, ops);
                        let signs2: &[i8] = if fb.ys[c2] == 0 { &[1] } else { &[1, -1] };
                        for &s2 in signs2 {
                            let y2 = if s2 > 0 {
                                fb.ys[c2]
                            } else {
                                fp.neg(fb.ys[c2], ops)
                            };
                            let lam2 = fp.mul(fp.sub(y2, v5_at_x2, ops), inv_u5_2, ops);
                            let v6 = v5_1.add(&u5_1.scale(lam2, fp, ops), fp, ops);
                            let (q_raw, rem_chk) =
                                curve.f.sub(&v6.sqr(fp, ops), fp, ops).divrem(&u6, fp, ops);
                            if !rem_chk.is_zero() || q_raw.is_zero() || q_raw.deg() > 4 {
                                continue;
                            }
                            let u_prime = q_raw.make_monic(fp, ops);
                            let d_p = u_prime.deg();
                            let w_prime = if d_p == 0 {
                                Poly::ZERO
                            } else {
                                v6.rem(&u_prime, fp, ops)
                            };
                            if let SplitOutcome::LinearRoots(roots) =
                                split_pellet_addition_chain_monic(
                                    tables, &u_prime, None, false, ops,
                                )
                            {
                                if roots.len() == d_p && roots.windows(2).all(|w| w[0] != w[1]) {
                                    let mut rel_fb: Vec<(usize, i64)> = base_anchors
                                        .iter()
                                        .map(|&(ca, sa)| (ca, i64::from(sa)))
                                        .collect();
                                    rel_fb.push((c1, i64::from(s1)));
                                    rel_fb.push((c2, i64::from(s2)));
                                    let mut rel_lps = Vec::new();
                                    for &zr in &roots {
                                        let yz = w_prime.eval(zr, fp, ops);
                                        match fb.classify_point(curve.p(), zr, yz) {
                                            PointClass::Fb { col, sign } => {
                                                rel_fb.push((col, i64::from(sign)))
                                            }
                                            PointClass::Deg1Lp { key, sign } => {
                                                let id = intern_lp(lp_map, key);
                                                rel_lps.push((id, sign));
                                            }
                                        }
                                    }
                                    let mut rel = IntRelation {
                                        fb: rel_fb,
                                        lps: rel_lps,
                                        alpha,
                                        beta,
                                    };
                                    rel.canonicalize();
                                    if rel.lps.len() <= 2 && dsu.would_form_cycle(&rel.lps) {
                                        dsu.add_relation_lps(&rel.lps);
                                        int_rels.push(rel);
                                        got += 1;
                                        if got >= need_count {
                                            assert_eq!(ops.jops, jops_before);
                                            return got;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    assert_eq!(ops.jops, jops_before);
    got
}

/// **Lead R4-L4 Level-2 `1LP` Tree Resolver (`0 JOPS`!)**:
/// Decompose a single unresolved degree-1 affine point `Q_LP = (x_lp, y_lp_can)` (`0 <= y_lp_can <= (p-1)/2`)
/// into `B union L_solved` using anchored Gray-code quintic-residual lines passing through `Q_LP`
/// and 3 FB anchors (`0` Jacobian group operations!).
#[allow(clippy::too_many_arguments)]
pub fn resolve_deg1_lp_level2_zero_walk(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    x_lp: u64,
    fb_logs: &[u128],
    lp_map: &mut HashMap<LpKey, usize>,
    lp_logs: &mut Vec<Option<u128>>,
    mr: &ModR,
    scratch: &mut SlopeSieveScratch,
    seen_wt: &mut HashSet<[u64; 6]>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> Option<u128> {
    let jops_before = ops.jops;
    let key = LpKey::Deg1(x_lp as u32);
    let lp_id = intern_lp(lp_map, key);
    if lp_logs.len() < lp_map.len() {
        lp_logs.resize(lp_map.len(), None);
    }
    if let Some(known) = lp_logs[lp_id] {
        return Some(known);
    }

    let fp = &curve.fp;
    let y2 = curve.f.eval(x_lp, fp, ops);
    let sq = tables.sqrt[y2 as usize];
    if sq == u32::MAX {
        return None;
    }
    let y_lp_can = u64::from(sq);
    let n_fb = fb.len();
    let mut tau_plus = vec![0u64; n_fb];
    let mut tau_minus = vec![0u64; n_fb];

    for pair_idx in 0..(n_fb * 2).min(96) {
        let i1 = pair_idx % n_fb;
        let i2 = (pair_idx * 5 + 3 + (pair_idx / n_fb)) % n_fb;
        if i1 == i2 || fb.xs[i1] == x_lp || fb.xs[i2] == x_lp {
            continue;
        }
        for s1 in [1i8, -1i8] {
            if s1 == -1 && fb.ys[i1] == 0 {
                continue;
            }
            let y1 = if s1 > 0 {
                fb.ys[i1]
            } else {
                fp.neg(fb.ys[i1], ops)
            };
            for s2 in [1i8, -1i8] {
                if s2 == -1 && fb.ys[i2] == 0 {
                    continue;
                }
                let y2_pt = if s2 > 0 {
                    fb.ys[i2]
                } else {
                    fp.neg(fb.ys[i2], ops)
                };
                let (u3, v3) = interpolate_lagrange(
                    &[x_lp, fb.xs[i1], fb.xs[i2]],
                    &[y_lp_can, y1, y2_pt],
                    fp,
                    ops,
                );

                let mut rem_cols = Vec::with_capacity(n_fb);
                let mut u3_vals = Vec::with_capacity(n_fb);
                let mut v3_vals = Vec::with_capacity(n_fb);
                for (c, &xc) in fb.xs.iter().enumerate() {
                    if c == i1 || c == i2 || xc == x_lp {
                        continue;
                    }
                    rem_cols.push(c);
                    u3_vals.push(u3.eval(xc, fp, ops));
                    v3_vals.push(v3.eval(xc, fp, ops));
                }
                if rem_cols.len() < 4 {
                    continue;
                }
                let mut inv_u3 = vec![0u64; rem_cols.len()];
                fp.batch_inv(&u3_vals, &mut inv_u3, ops);
                for (k, &c) in rem_cols.iter().enumerate() {
                    let yc = fb.ys[c];
                    let vc = v3_vals[k];
                    let iu = inv_u3[k];
                    tau_plus[c] = fp.mul(fp.sub(yc, vc, ops), iu, ops);
                    tau_minus[c] = if yc == 0 {
                        tau_plus[c]
                    } else {
                        let nyc = fp.neg(yc, ops);
                        fp.mul(fp.sub(nyc, vc, ops), iu, ops)
                    };
                }

                // Sweep 4th anchor `(d, s4)` using `1 fmul`/pt Gray rank-1 difference `fb.inv_dx`:
                for &d_col in rem_cols.iter().take(24) {
                    let signs: &[i8] = if fb.ys[d_col] == 0 { &[1] } else { &[1, -1] };
                    for &s4 in signs {
                        let sm = if s4 > 0 {
                            tau_plus[d_col]
                        } else {
                            tau_minus[d_col]
                        };
                        scratch.next_line();
                        telem.lines_sieved += 1;
                        let row_off = d_col * n_fb;
                        for &c in &rem_cols {
                            if c == d_col {
                                continue;
                            }
                            let inv_diff = fb.inv_dx[row_off + c];
                            let tp = fp.mul(fp.sub(tau_plus[c], sm, ops), inv_diff, ops);
                            scratch.record_hit(tp, c);
                            if fb.ys[c] != 0 {
                                let tm = fp.mul(fp.sub(tau_minus[c], sm, ops), inv_diff, ops);
                                scratch.record_hit(tm, c);
                            }
                        }
                        if scratch.hot_bins.is_empty() {
                            continue;
                        }
                        let lin_d = Poly::x_minus(fb.xs[d_col], fp, ops);
                        let u4 = u3.mul(&lin_d, fp, ops);
                        let v4 = v3.add(&u3.scale(sm, fp, ops), fp, ops);
                        let base_fb = [
                            (i1, i64::from(s1)),
                            (i2, i64::from(s2)),
                            (d_col, i64::from(s4)),
                        ];
                        let mut hot = scratch.hot_bins.clone();
                        hot.sort_unstable_by_key(|&t| {
                            std::cmp::Reverse(scratch.counts[t as usize])
                        });
                        for t in hot {
                            let ti = t as usize;
                            let cnt = (scratch.counts[ti] as usize).min(6);
                            let hit_slice = scratch.hits[ti];
                            let Some(mut rel) = extract_quintic_residual_relation(
                                curve,
                                tables,
                                fb,
                                &u4,
                                &v4,
                                t,
                                &hit_slice[..cnt],
                                &base_fb,
                                0,
                                0,
                                seen_wt,
                                lp_map,
                                telem,
                                ops,
                            ) else {
                                continue;
                            };
                            if lp_logs.len() < lp_map.len() {
                                lp_logs.resize(lp_map.len(), None);
                            }
                            rel.lps.push((lp_id, 1));
                            rel.canonicalize();
                            let mut self_sign: i8 = 0;
                            let mut others_ok = true;
                            for &(id, s) in &rel.lps {
                                if id == lp_id {
                                    self_sign = s;
                                } else if id >= lp_logs.len() || lp_logs[id].is_none() {
                                    others_ok = false;
                                    break;
                                }
                            }
                            if !others_ok || self_sign.abs() != 1 {
                                continue;
                            }
                            let mut acc = 0u128;
                            for &(col, w) in &rel.fb {
                                let term = if w >= 0 {
                                    mr.mul((w as u128) % mr.r, fb_logs[col], ops)
                                } else {
                                    let p_val = mr.mul(
                                        (w.unsigned_abs() as u128) % mr.r,
                                        fb_logs[col],
                                        ops,
                                    );
                                    mr.neg(p_val, ops)
                                };
                                acc = mr.add(acc, term, ops);
                            }
                            for &(id, s) in &rel.lps {
                                if id == lp_id {
                                    continue;
                                }
                                let lv = lp_logs[id].expect("known LP");
                                let term = if s > 0 {
                                    mr.mul(s as u128, lv, ops)
                                } else {
                                    mr.neg(mr.mul(s.unsigned_abs() as u128, lv, ops), ops)
                                };
                                acc = mr.add(acc, term, ops);
                            }
                            let resolved = if self_sign == 1 {
                                mr.neg(acc, ops)
                            } else {
                                acc
                            };
                            lp_logs[lp_id] = Some(resolved);
                            assert_eq!(ops.jops, jops_before);
                            return Some(resolved);
                        }
                    }
                }
            }
        }
    }
    assert_eq!(ops.jops, jops_before);
    None
}

/// **Lead R4-L4 Zero-Walk (`0 JOPS`) Algebraic 2-Level Tree Target Descent**:
/// Recover `log_{D_1}(d_target) mod r` directly from `d_target = (u_D, v_D)` using:
/// - Level 0: Direct `R4-L1a` Pellet-AddChain splitting of `u_D` (`0` pencils),
/// - Level 1: Direct degree-4 pencil `v_D + t u_D` + degree-5 Riemann-Roch anchor pencils `V_a + t U_a`,
/// - Level 2: `resolve_deg1_lp_level2_zero_walk` on `<= 1` unresolved degree-1 LP (`0 JOPS`!).
#[allow(clippy::too_many_arguments)]
pub fn zero_walk_algebraic_tree_descent_odd(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    d_target: &Div4,
    fb_logs: &[u128],
    lp_map: &mut HashMap<LpKey, usize>,
    lp_logs: &mut Vec<Option<u128>>,
    mr: &ModR,
    scratch: &mut SlopeSieveScratch,
    seen_wt: &mut HashSet<[u64; 6]>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> Option<u128> {
    let jops_before = ops.jops;
    if d_target.is_identity() {
        return Some(0);
    }
    let (u_d, v_d) = curve.unpack(d_target);
    let d = u_d.deg();

    // Helper: evaluate `log(D) = -sum_j w_j fb_logs[j] - sum_k s_k lp_logs[k]` for an `IntRelation`
    // representing `D + sum_j w_j [P_j] + sum_k s_k [L_k] = 0`, resolving at most 1 unknown deg-1 LP via Level 2!
    let try_eval_rel_with_level2 = |rel: &IntRelation,
                                    lp_map: &mut HashMap<LpKey, usize>,
                                    lp_logs: &mut Vec<Option<u128>>,
                                    scratch: &mut SlopeSieveScratch,
                                    seen_wt: &mut HashSet<[u64; 6]>,
                                    telem: &mut SieveTelemetry,
                                    ops: &mut OpCounter|
     -> Option<u128> {
        if lp_logs.len() < lp_map.len() {
            lp_logs.resize(lp_map.len(), None);
        }
        let mut unknown_lps: Vec<usize> = Vec::with_capacity(2);
        for &(id, _) in &rel.lps {
            if id >= lp_logs.len() || lp_logs[id].is_none() {
                if unknown_lps.len() >= 2 {
                    return None;
                }
                if !unknown_lps.contains(&id) {
                    unknown_lps.push(id);
                }
            }
        }
        for unk_id in unknown_lps {
            let x_lp = lp_map.iter().find_map(|(&k, &id)| {
                if id == unk_id {
                    match k {
                        LpKey::Deg1(x) => Some(u64::from(x)),
                        _ => None,
                    }
                } else {
                    None
                }
            })?;
            resolve_deg1_lp_level2_zero_walk(
                curve, tables, fb, x_lp, fb_logs, lp_map, lp_logs, mr, scratch, seen_wt, telem, ops,
            )?;
        }

        let mut acc = 0u128;
        for &(col, w) in &rel.fb {
            let term = if w >= 0 {
                mr.mul((w as u128) % mr.r, fb_logs[col], ops)
            } else {
                let p_val = mr.mul((w.unsigned_abs() as u128) % mr.r, fb_logs[col], ops);
                mr.neg(p_val, ops)
            };
            acc = mr.add(acc, term, ops);
        }
        for &(id, s) in &rel.lps {
            let lv = lp_logs[id]?;
            let term = if s > 0 {
                mr.mul(s as u128, lv, ops)
            } else {
                mr.neg(mr.mul(s.unsigned_abs() as u128, lv, ops), ops)
            };
            acc = mr.add(acc, term, ops);
        }
        Some(mr.neg(acc, ops))
    };

    // Level 0: Direct Pellet-AddChain complete splitting of `u_d`:
    if let SplitOutcome::LinearRoots(roots) =
        split_pellet_addition_chain_monic(tables, &u_d, None, false, ops)
    {
        if roots.len() == d && roots.windows(2).all(|w| w[0] != w[1]) {
            let mut rel_fb = Vec::with_capacity(d);
            let mut rel_lps = Vec::new();
            for &xr in &roots {
                let yr = v_d.eval(xr, &curve.fp, ops);
                // D = sum [(xr, yr)] => D - sum [(xr, yr)] = 0!
                match fb.classify_point(curve.p(), xr, yr) {
                    PointClass::Fb { col, sign } => rel_fb.push((col, -i64::from(sign))),
                    PointClass::Deg1Lp { key, sign } => {
                        let id = intern_lp(lp_map, key);
                        rel_lps.push((id, -sign));
                    }
                }
            }
            let mut rel = IntRelation {
                fb: rel_fb,
                lps: rel_lps,
                alpha: 0,
                beta: 1,
            };
            rel.canonicalize();
            if let Some(ans) =
                try_eval_rel_with_level2(&rel, lp_map, lp_logs, scratch, seen_wt, telem, ops)
            {
                assert_eq!(ops.jops, jops_before);
                return Some(ans);
            }
        }
    }

    // Level 1a (`d == 4`): Direct degree-4 pointed pencil `q_t = v_d + t u_d`:
    if d == 4 {
        let found = sieve_single_algebraic_pencil(
            curve,
            tables,
            fb,
            &u_d,
            &v_d,
            &[],
            0,
            1,
            scratch,
            seen_wt,
            lp_map,
            telem,
            ops,
        );
        // Try `0`-unsolved-LP relations first before spending a Level-2 call:
        for rel in &found {
            if rel
                .lps
                .iter()
                .all(|&(id, _)| id < lp_logs.len() && lp_logs[id].is_some())
            {
                if let Some(ans) =
                    try_eval_rel_with_level2(rel, lp_map, lp_logs, scratch, seen_wt, telem, ops)
                {
                    assert_eq!(ops.jops, jops_before);
                    return Some(ans);
                }
            }
        }
        for rel in &found {
            if let Some(ans) =
                try_eval_rel_with_level2(rel, lp_map, lp_logs, scratch, seen_wt, telem, ops)
            {
                assert_eq!(ops.jops, jops_before);
                return Some(ans);
            }
        }
    }

    // Level 1b (`1 <= d <= 4`): Degree-5 Riemann-Roch anchor pencils `W_{a, t} = V_a + t U_a` (`t != 0`):
    let n_fb = fb.len();
    let pad_k = 5 - d;
    for trial in 0..(n_fb * 4) {
        let mut anchors: Vec<(usize, i8)> = Vec::with_capacity(pad_k);
        let mut col_cursor = (trial / 2) % n_fb;
        let first_sign: i8 = if (trial & 1) == 0 || fb.ys[col_cursor] == 0 {
            1
        } else {
            -1
        };
        let mut guard = 0usize;
        while anchors.len() < pad_k && guard < n_fb {
            let xc = fb.xs[col_cursor];
            if u_d.eval(xc, &curve.fp, ops) != 0 && anchors.iter().all(|&(ac, _)| ac != col_cursor)
            {
                let s = if anchors.is_empty() { first_sign } else { 1 };
                anchors.push((col_cursor, s));
            }
            col_cursor = (col_cursor + 7) % n_fb;
            guard += 1;
        }
        if anchors.len() != pad_k {
            continue;
        }
        let Some((u5, v5)) = build_deg5_riemann_roch_anchor(curve, fb, &u_d, &v_d, &anchors, ops)
        else {
            continue;
        };
        let base_fb: Vec<(usize, i64)> = anchors.iter().map(|&(c, s)| (c, i64::from(s))).collect();
        let found = sieve_single_algebraic_pencil(
            curve, tables, fb, &u5, &v5, &base_fb, 0, 1, scratch, seen_wt, lp_map, telem, ops,
        );
        for rel in &found {
            if rel
                .lps
                .iter()
                .all(|&(id, _)| id < lp_logs.len() && lp_logs[id].is_some())
            {
                if let Some(ans) =
                    try_eval_rel_with_level2(rel, lp_map, lp_logs, scratch, seen_wt, telem, ops)
                {
                    assert_eq!(ops.jops, jops_before);
                    return Some(ans);
                }
            }
        }
        for rel in &found {
            if let Some(ans) =
                try_eval_rel_with_level2(rel, lp_map, lp_logs, scratch, seen_wt, telem, ops)
            {
                assert_eq!(ops.jops, jops_before);
                return Some(ans);
            }
        }
    }

    // Level 1c (`d == 4`, `0 JOPS`!): 2-anchor degree-6 Riemann-Roch sections `div(y - V_6(x))`:
    // `f_9(x) - V_6(x)^2 = lambda * U_6(x) * U'_d(x)` with `deg U'_d <= 4`, yielding up to `4 * C(n_fb, 2)`
    // distinct degree-`<= 4` algebraic residuals tested via direct `R4-L1a` splitting + degree-5 pencil!
    if d == 4 {
        let fp = &curve.fp;
        for c1 in 0..n_fb {
            let x1 = fb.xs[c1];
            let u_at_x1 = u_d.eval(x1, fp, ops);
            if u_at_x1 == 0 {
                continue;
            }
            let inv_u1 = fp.inv(u_at_x1, ops);
            let v_at_x1 = v_d.eval(x1, fp, ops);
            let lin1 = Poly::x_minus(x1, fp, ops);
            let u5_1 = u_d.mul(&lin1, fp, ops);

            let signs1: &[i8] = if fb.ys[c1] == 0 { &[1] } else { &[1, -1] };
            for &s1 in signs1 {
                let y1 = if s1 > 0 {
                    fb.ys[c1]
                } else {
                    fp.neg(fb.ys[c1], ops)
                };
                let lam1 = fp.mul(fp.sub(y1, v_at_x1, ops), inv_u1, ops);
                let v5_1 = v_d.add(&u_d.scale(lam1, fp, ops), fp, ops);

                for c2 in (c1 + 1)..n_fb {
                    let x2 = fb.xs[c2];
                    let u5_at_x2 = u5_1.eval(x2, fp, ops);
                    if u5_at_x2 == 0 {
                        continue;
                    }
                    let inv_u5_2 = fp.inv(u5_at_x2, ops);
                    let v5_at_x2 = v5_1.eval(x2, fp, ops);
                    let lin2 = Poly::x_minus(x2, fp, ops);
                    let u6 = u5_1.mul(&lin2, fp, ops);

                    let signs2: &[i8] = if fb.ys[c2] == 0 { &[1] } else { &[1, -1] };
                    for &s2 in signs2 {
                        let y2 = if s2 > 0 {
                            fb.ys[c2]
                        } else {
                            fp.neg(fb.ys[c2], ops)
                        };
                        let lam2 = fp.mul(fp.sub(y2, v5_at_x2, ops), inv_u5_2, ops);
                        let v6 = v5_1.add(&u5_1.scale(lam2, fp, ops), fp, ops);

                        let (q_raw, rem_chk) =
                            curve.f.sub(&v6.sqr(fp, ops), fp, ops).divrem(&u6, fp, ops);
                        if !rem_chk.is_zero() || q_raw.is_zero() || q_raw.deg() > 4 {
                            continue;
                        }
                        let u_prime = q_raw.make_monic(fp, ops);
                        let d_p = u_prime.deg();
                        let w_prime = if d_p == 0 {
                            Poly::ZERO
                        } else {
                            v6.rem(&u_prime, fp, ops)
                        };

                        // First test instant `R4-L1a` Pellet-AddChain complete splitting of `u_prime` (`1/24` rate!):
                        if d_p == 0 {
                            let mut rel = IntRelation {
                                fb: vec![(c1, i64::from(s1)), (c2, i64::from(s2))],
                                lps: Vec::new(),
                                alpha: 0,
                                beta: 1,
                            };
                            rel.canonicalize();
                            if let Some(ans) = try_eval_rel_with_level2(
                                &rel, lp_map, lp_logs, scratch, seen_wt, telem, ops,
                            ) {
                                assert_eq!(ops.jops, jops_before);
                                return Some(ans);
                            }
                        } else if let SplitOutcome::LinearRoots(roots) =
                            split_pellet_addition_chain_monic(tables, &u_prime, None, false, ops)
                        {
                            if roots.len() == d_p && roots.windows(2).all(|w| w[0] != w[1]) {
                                let mut rel_fb = vec![(c1, i64::from(s1)), (c2, i64::from(s2))];
                                let mut rel_lps = Vec::new();
                                for &zr in &roots {
                                    let yz = w_prime.eval(zr, fp, ops);
                                    match fb.classify_point(curve.p(), zr, yz) {
                                        PointClass::Fb { col, sign } => {
                                            rel_fb.push((col, i64::from(sign)))
                                        }
                                        PointClass::Deg1Lp { key, sign } => {
                                            let id = intern_lp(lp_map, key);
                                            rel_lps.push((id, sign));
                                        }
                                    }
                                }
                                let mut rel = IntRelation {
                                    fb: rel_fb,
                                    lps: rel_lps,
                                    alpha: 0,
                                    beta: 1,
                                };
                                rel.canonicalize();
                                if let Some(ans) = try_eval_rel_with_level2(
                                    &rel, lp_map, lp_logs, scratch, seen_wt, telem, ops,
                                ) {
                                    assert_eq!(ops.jops, jops_before);
                                    return Some(ans);
                                }
                            }
                        }

                        // If `d_p == 4`, also sieve the degree-4 pencil `(-w_prime) + t u_prime`:
                        if d_p == 4 {
                            let neg_wp = w_prime.neg(fp, ops);
                            let base_fb = [(c1, i64::from(s1)), (c2, i64::from(s2))];
                            let found = sieve_single_algebraic_pencil(
                                curve, tables, fb, &u_prime, &neg_wp, &base_fb, 0, 1, scratch,
                                seen_wt, lp_map, telem, ops,
                            );
                            for rel in &found {
                                if let Some(ans) = try_eval_rel_with_level2(
                                    rel, lp_map, lp_logs, scratch, seen_wt, telem, ops,
                                ) {
                                    assert_eq!(ops.jops, jops_before);
                                    return Some(ans);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    assert_eq!(ops.jops, jops_before);
    None
}

pub type HomZCollectionResult = (
    Vec<Vec<(usize, i64)>>,
    Vec<IntRelation>,
    HashMap<LpKey, usize>,
    SieveTelemetry,
);

/// Homogeneous `Z`-relation collector (`0 JOPS`!) via Rank-1 Gray-code quintic-residual sieving.
pub fn collect_homogeneous_z_relations(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    min_pure_fb_rows: usize,
    seed: u64,
    ops: &mut OpCounter,
) -> HomZCollectionResult {
    let jops_before = ops.jops;
    let fp = &curve.fp;
    let n_fb = fb.len();
    assert!(n_fb >= 6, "FactorBase must contain at least 6 points");

    let mut rng = Rng64::new(seed ^ 0x4752_4159_5A34_0001);
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_wt: HashSet<[u64; 6]> = HashSet::new();
    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut extractor = IntCycleExtractor::new(curve.p() as usize);
    let mut raw_rels: Vec<IntRelation> = Vec::new();
    let mut telem = SieveTelemetry::default();
    let mut col_hits = vec![0usize; n_fb];

    let mut tau_plus = vec![0u64; n_fb];
    let mut tau_minus = vec![0u64; n_fb];

    let mut block_idx = 0usize;
    while (extractor.pure_rows.len() < min_pure_fb_rows
        || col_hits.iter().filter(|&&h| h >= 2).count() < n_fb)
        && block_idx < 4096
    {
        let i1 = block_idx % n_fb;
        let mut i2 = (i1 + 1 + (rng.gen_range_u64((n_fb - 1) as u64) as usize)) % n_fb;
        if i2 == i1 {
            i2 = (i1 + 1) % n_fb;
        }
        let mut i3 = (i2 + 1 + (rng.gen_range_u64((n_fb - 1) as u64) as usize)) % n_fb;
        while i3 == i1 || i3 == i2 {
            i3 = (i3 + 1) % n_fb;
        }
        block_idx += 1;

        let s1: i8 = if fb.ys[i1] == 0 || (rng.next_u64() & 1) == 0 {
            1
        } else {
            -1
        };
        let s2: i8 = if fb.ys[i2] == 0 || (rng.next_u64() & 1) == 0 {
            1
        } else {
            -1
        };
        let s3: i8 = if fb.ys[i3] == 0 || (rng.next_u64() & 1) == 0 {
            1
        } else {
            -1
        };

        let y1 = if s1 > 0 {
            fb.ys[i1]
        } else {
            fp.neg(fb.ys[i1], ops)
        };
        let y2 = if s2 > 0 {
            fb.ys[i2]
        } else {
            fp.neg(fb.ys[i2], ops)
        };
        let y3 = if s3 > 0 {
            fb.ys[i3]
        } else {
            fp.neg(fb.ys[i3], ops)
        };

        let (u3, v3) =
            interpolate_lagrange(&[fb.xs[i1], fb.xs[i2], fb.xs[i3]], &[y1, y2, y3], fp, ops);

        let mut rem_cols = Vec::with_capacity(n_fb - 3);
        let mut u3_vals = Vec::with_capacity(n_fb - 3);
        let mut v3_vals = Vec::with_capacity(n_fb - 3);
        for (c, &xc) in fb.xs.iter().enumerate() {
            if c == i1 || c == i2 || c == i3 {
                continue;
            }
            rem_cols.push(c);
            u3_vals.push(u3.eval(xc, fp, ops));
            v3_vals.push(v3.eval(xc, fp, ops));
        }
        let mut inv_u3 = vec![0u64; rem_cols.len()];
        fp.batch_inv(&u3_vals, &mut inv_u3, ops);
        for (k, &c) in rem_cols.iter().enumerate() {
            let yc = fb.ys[c];
            let vc = v3_vals[k];
            let iu = inv_u3[k];
            tau_plus[c] = fp.mul(fp.sub(yc, vc, ops), iu, ops);
            tau_minus[c] = if yc == 0 {
                tau_plus[c]
            } else {
                let nyc = fp.neg(yc, ops);
                fp.mul(fp.sub(nyc, vc, ops), iu, ops)
            };
        }

        let max_steps = rem_cols.len().min(8);
        let start_off = (rng.next_u64() as usize) % rem_cols.len();
        for step in 0..max_steps {
            let d = rem_cols[(start_off + step) % rem_cols.len()];
            let signs: &[i8] = if fb.ys[d] == 0 { &[1] } else { &[1, -1] };
            for &s4 in signs {
                let sm = if s4 > 0 { tau_plus[d] } else { tau_minus[d] };
                scratch.next_line();
                telem.lines_sieved += 1;
                let row_off = d * n_fb;
                for &c in &rem_cols {
                    if c == d {
                        continue;
                    }
                    let inv_diff = fb.inv_dx[row_off + c];
                    let tp = fp.mul(fp.sub(tau_plus[c], sm, ops), inv_diff, ops);
                    scratch.record_hit(tp, c);
                    if fb.ys[c] != 0 {
                        let tm = fp.mul(fp.sub(tau_minus[c], sm, ops), inv_diff, ops);
                        scratch.record_hit(tm, c);
                    }
                }
                if scratch.hot_bins.is_empty() {
                    continue;
                }
                let lin_d = Poly::x_minus(fb.xs[d], fp, ops);
                let u4 = u3.mul(&lin_d, fp, ops);
                let v4 = v3.add(&u3.scale(sm, fp, ops), fp, ops);
                let base_fb = [
                    (i1, i64::from(s1)),
                    (i2, i64::from(s2)),
                    (i3, i64::from(s3)),
                    (d, i64::from(s4)),
                ];
                let hot = scratch.hot_bins.clone();
                for t in hot {
                    let ti = t as usize;
                    let cnt = (scratch.counts[ti] as usize).min(6);
                    let hit_slice = scratch.hits[ti];
                    if let Some(rel) = extract_quintic_residual_relation(
                        curve,
                        tables,
                        fb,
                        &u4,
                        &v4,
                        t,
                        &hit_slice[..cnt],
                        &base_fb,
                        0,
                        0,
                        &mut seen_wt,
                        &mut lp_map,
                        &mut telem,
                        ops,
                    ) {
                        let prev_pure = extractor.pure_rows.len();
                        raw_rels.push(rel.clone());
                        extractor.ingest(rel);
                        for (fb_row, _, _) in extractor.pure_rows.iter().skip(prev_pure) {
                            for &(c, _) in fb_row {
                                col_hits[c] += 1;
                            }
                        }
                    }
                }
            }
            if extractor.pure_rows.len() >= min_pure_fb_rows
                && col_hits.iter().filter(|&&h| h >= 2).count() == n_fb
            {
                break;
            }
        }
    }

    assert_eq!(ops.jops, jops_before);
    let hom_rows: Vec<Vec<(usize, i64)>> = extractor
        .pure_rows
        .into_iter()
        .map(|(fb_vec, _, _)| fb_vec)
        .collect();
    (hom_rows, raw_rels, lp_map, telem)
}

/// Propagate known FB logs and 2-core LP logs across all `mod_rels` until fixed point.
pub fn propagate_lp_logs_fixed_point(
    mod_rels: &[Relation],
    fb_logs: &[u128],
    lp_logs: &mut [Option<u128>],
    mr: &ModR,
    ops: &mut OpCounter,
) {
    loop {
        let mut newly_resolved = false;
        for rel in mod_rels {
            if rel.beta != 0 || rel.lps.is_empty() || rel.lps.len() > 2 {
                continue;
            }
            let mut missing_idx = None;
            let mut bad = false;
            for (k, &(lp_id, s)) in rel.lps.iter().enumerate() {
                if lp_id >= lp_logs.len() || lp_logs[lp_id].is_none() {
                    if missing_idx.is_some() || s.abs() != 1 {
                        bad = true;
                        break;
                    }
                    missing_idx = Some(k);
                }
            }
            if bad {
                continue;
            }
            let Some(m_k) = missing_idx else {
                continue;
            };
            let mut sum = rel.alpha; // log(D_1) == 1
            for &(col, w) in &rel.fb {
                let prod = mr.mul(w, fb_logs[col], ops);
                sum = mr.add(sum, prod, ops);
            }
            for (k, &(lp_id, s)) in rel.lps.iter().enumerate() {
                if k == m_k {
                    continue;
                }
                let lv = lp_logs[lp_id].expect("known LP");
                if s > 0 {
                    sum = mr.add(sum, mr.mul(s as u128, lv, ops), ops);
                } else if s < 0 {
                    sum = mr.sub(sum, mr.mul(s.unsigned_abs() as u128, lv, ops), ops);
                }
            }
            let (target_lp, target_s) = rel.lps[m_k];
            lp_logs[target_lp] = Some(if target_s == 1 { mr.neg(sum, ops) } else { sum });
            newly_resolved = true;
        }
        if !newly_resolved {
            break;
        }
    }
}

#[derive(Clone, Debug)]
pub struct OddZeroWalkSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub used_r4_sge_bw8: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub relations_collected: usize,
    pub active_la_cols_before_sge: usize,
    pub active_la_cols_after_sge: usize,
    pub block_width_used: usize,
    pub telem: SieveTelemetry,
    pub sge_bw_stats: Option<R4SgeBwStats>,
    pub frozen_core_stats: Option<Bounded2CoreSystem>,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OddSieveLaVariant {
    FrozenR3,
    FrozenR4,
    R5Dcap3SgeSignSplit,
}

/// **Round-5 Fused `OddGray Zero-Walk + D_cap = 3 + Markowitz SGE + Sign-Split +-1 Zero-Mul CSR
/// Adaptive BW`**.
pub fn solve_r5_odd_sieve_dcap3_sge_sign_split_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<OddZeroWalkSolveResult> {
    solve_odd_sieve_variant_ic(
        curve,
        d1,
        d2,
        r,
        seed,
        OddSieveLaVariant::R5Dcap3SgeSignSplit,
    )
}

/// Coordinate-only Pure-IC Odd-Gray Quintic-Residual Sieve + **Zero-Walk (`0 JOPS`) Algebraic Tree
/// Target Descent**, configurable between:
/// - `use_r4_sge_bw8 = true`: **Lead R4-L4** (`Markowitz SGE + CSR Delayed-Reduction b = 8 / b = 4`),
/// - `use_r4_sge_bw8 = false`: **`Frozen-R3-OddGray-BW4-IC`** (`D_cap = 3` 2-core + immediate `b = 4` BW).
pub fn solve_odd_sieve_zerowalk_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    use_r4_sge_bw8: bool,
) -> Option<OddZeroWalkSolveResult> {
    let variant = if use_r4_sge_bw8 {
        OddSieveLaVariant::FrozenR4
    } else {
        OddSieveLaVariant::FrozenR3
    };
    solve_odd_sieve_variant_ic(curve, d1, d2, r, seed, variant)
}

fn solve_odd_sieve_variant_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    variant: OddSieveLaVariant,
) -> Option<OddZeroWalkSolveResult> {
    let use_r4_sge_bw8 = variant != OddSieveLaVariant::FrozenR3;
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut descent_ops = OpCounter::default();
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
    let fb = FactorBase::build(curve, &tables, nb, true, &mut setup_ops);
    let n_fb = fb.len();
    let fb_ratio = fb.assert_sub_sqrt_bound(r);

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let check = curve.scalar_mul(d1, dh, &mut verify_ops);
        if check != *d2 {
            return None;
        }
        let total_ops = setup_ops + verify_ops;
        return Some(OddZeroWalkSolveResult {
            d_hat: dh,
            verified: true,
            used_r4_sge_bw8: use_r4_sge_bw8,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            relations_collected: 0,
            active_la_cols_before_sge: n_fb,
            active_la_cols_after_sge: n_fb,
            block_width_used: 4,
            telem: SieveTelemetry::default(),
            sge_bw_stats: None,
            frozen_core_stats: None,
            setup_ops,
            relation_ops,
            descent_ops,
            la_ops,
            verify_ops,
            total_ops,
        });
    }

    // 1. Homogeneous Z-relation harvesting (`0 JOPS`!):
    let (_hom_rows, mut int_rels, mut lp_map, mut telem) =
        collect_homogeneous_z_relations(curve, &tables, &fb, n_fb + 22, seed, &mut relation_ops);
    assert_eq!(
        relation_ops.jops, 0,
        "homogeneous harvesting must use 0 JOPS"
    );

    let mut dsu = LpGraphDsu::new();
    for rel in &int_rels {
        dsu.add_relation_lps(&rel.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_wt: HashSet<[u64; 6]> = HashSet::new();

    // 2. Couple `D_1` into `[A_FB | B_LP | d1_col]` with ZERO group walks (`0 JOPS`!):
    let coupled_d1 = couple_divisor_zero_walk_into_dsu(
        curve,
        &tables,
        &fb,
        d1,
        1,
        0,
        2,
        &mut dsu,
        &mut int_rels,
        &mut scratch,
        &mut seen_wt,
        &mut lp_map,
        &mut telem,
        &mut relation_ops,
    );
    assert_eq!(
        relation_ops.jops, 0,
        "D_1 algebraic coupling must use 0 JOPS"
    );
    if coupled_d1 == 0 {
        return None;
    }

    // 3. Sparse linear algebra mod `r` (`R4-L3 Markowitz SGE + R4-L4 Delayed BW8` vs `Frozen-R3 BW4`):
    let mr = ModR::new(r);
    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut la_ops))
        .collect();
    let n_lp = lp_map.len();
    let mut la_rng = Rng64::new(seed ^ 0x5234_4F44_444C_4138);

    let (fb_logs, mut lp_logs, cols_before, cols_after, bw_used, sge_bw_stats, frozen_core) =
        match variant {
            OddSieveLaVariant::R5Dcap3SgeSignSplit => {
                let dcap3_core =
                    build_bounded_2core(&mod_rels, n_fb, n_lp, true, false, 3, &mr, &mut la_ops);
                let (v_full, st, _) = solve_r5_sge_sign_split_bw_full_logs(
                    &dcap3_core.rows,
                    dcap3_core.total_cols,
                    n_fb,
                    n_fb,
                    &mr,
                    &mut la_rng,
                    &mut la_ops,
                )?;
                let fb_l = v_full[..n_fb].to_vec();
                let mut lp_l = dcap3_core.reconstruct_lp_logs(&v_full, n_lp, &mr, &mut la_ops);
                propagate_lp_logs_fixed_point(&mod_rels, &fb_l, &mut lp_l, &mr, &mut la_ops);
                (
                    fb_l,
                    lp_l,
                    st.sge.active_cols_before,
                    st.sge.cols_after,
                    st.block_width_used,
                    Some(st),
                    Some(dcap3_core),
                )
            }
            OddSieveLaVariant::FrozenR4 => {
                let raw_core =
                    build_bounded_2core(&mod_rels, n_fb, n_lp, true, false, 0, &mr, &mut la_ops);
                let (v_full, st) = solve_sge_delayed_bw_full_logs(
                    &raw_core.rows,
                    raw_core.total_cols,
                    n_fb,
                    n_fb,
                    &mr,
                    &mut la_rng,
                    &mut la_ops,
                )?;
                let fb_l = v_full[..n_fb].to_vec();
                let mut lp_l = raw_core.reconstruct_lp_logs(&v_full, n_lp, &mr, &mut la_ops);
                propagate_lp_logs_fixed_point(&mod_rels, &fb_l, &mut lp_l, &mr, &mut la_ops);
                (
                    fb_l,
                    lp_l,
                    st.sge.active_cols_before,
                    st.sge.cols_after,
                    st.block_width_used,
                    Some(st),
                    None,
                )
            }
            OddSieveLaVariant::FrozenR3 => {
                let core =
                    build_bounded_2core(&mod_rels, n_fb, n_lp, true, false, 3, &mr, &mut la_ops);
                let (v_full, _) = block_wiedemann_full_logs_frozen_r3_b4(
                    &core.rows,
                    core.total_cols,
                    n_fb,
                    &mr,
                    &mut la_rng,
                    &mut la_ops,
                )?;
                let fb_l = v_full[..n_fb].to_vec();
                let mut lp_l = core.reconstruct_lp_logs(&v_full, n_lp, &mr, &mut la_ops);
                propagate_lp_logs_fixed_point(&mod_rels, &fb_l, &mut lp_l, &mr, &mut la_ops);
                let tc = core.total_cols;
                (fb_l, lp_l, tc, tc, 4, None, Some(core))
            }
        };

    // 4. Zero-Walk (`0 JOPS`) Algebraic 2-Level Tree Target Descent on `D_2`:
    let d_hat = zero_walk_algebraic_tree_descent_odd(
        curve,
        &tables,
        &fb,
        d2,
        &fb_logs,
        &mut lp_map,
        &mut lp_logs,
        &mr,
        &mut scratch,
        &mut seen_wt,
        &mut telem,
        &mut descent_ops,
    )?;
    assert_eq!(descent_ops.jops, 0, "target descent must use 0 JOPS");

    // 5. Coordinate-only end-to-end Jacobian verification `[d_hat] D_1 == D_2`:
    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + descent_ops + la_ops + verify_ops;
    Some(OddZeroWalkSolveResult {
        d_hat,
        verified: true,
        used_r4_sge_bw8: use_r4_sge_bw8,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: lp_map.len(),
        relations_collected: mod_rels.len(),
        active_la_cols_before_sge: cols_before,
        active_la_cols_after_sge: cols_after,
        block_width_used: bw_used,
        telem,
        sge_bw_stats,
        frozen_core_stats: frozen_core,
        setup_ops,
        relation_ops,
        descent_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

/// Arbitrary-precision Jacobian scalar multiplication `[k] d` for Order-Free (`r = None`) CRT order stripping.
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

#[derive(Clone, Debug)]
pub struct R4OrderFreeMultiTargetReport {
    pub p: u64,
    pub num_targets_k: usize,
    pub order_discovered_via_crt: u128,
    pub order_bits: u32,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub unimodular_z_sge: UnimodularIntSgeStats,
    pub crt_primes_used: usize,
    pub mod_r_sge_bw: R4SgeBwStats,
    pub fb_logs: Vec<u128>,
    pub d_hats: Vec<u128>,
    pub all_verified: bool,
    pub zero_walk_descent_jops: u64,
    pub setup_ops: OpCounter,
    pub cold_hom_harvest_ops: OpCounter,
    pub cold_unimodular_crt_and_la_ops: OpCounter,
    pub target_descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub amortized_fpm_per_target: f64,
}

/// **Lead R4-L3 + R4-L4**: Unimodular-SGE Order-Free (`r = None`) Multi-Target (`K in {1, 4, 16, 32}`)
/// Coordinate-Only Pure-IC HECDLP Solver up to `p = 1031` (`> 38`-bit prime `r`)!
///
/// 1. Harvests homogeneous `Z`-relations (`0 JOPS`) and compresses `[A_FB]` over `Z` via exact
///    **Unimodular `pivot in {+-1}` Markowitz SGE** (`unimodular_sge_int`), then certifies `ord(D_1)`
///    cold via `certify_lattice_multiple_crt_sge` (ZERO `r` hint!).
/// 2. Couples `D_1` via **Zero-Walk Algebraic Riemann-Roch Pencils (`0 JOPS`)** and solves ONE
///    `Markowitz SGE + Delayed-Reduction b = 8 / b = 4` system to recover `100%` of FB and coupled LP logs.
/// 3. Decomposes all `K` coordinate-only targets `Q_0 .. Q_{K-1}` via **Zero-Walk Algebraic 2-Level
///    Tree Target Descent (`assert_eq!(descent_ops.jops, 0)`)** and verifies `[d_k] D_1 == Q_k`.
pub fn solve_r4_order_free_unimodular_sge_multi_target_ic(
    curve: &Curve4,
    d1: &Div4,
    targets: &[Div4],
    seed: u64,
) -> Option<R4OrderFreeMultiTargetReport> {
    if targets.is_empty() || d1.is_identity() {
        return None;
    }

    let mut setup_ops = OpCounter::default();
    let mut cold_rel_ops = OpCounter::default();
    let mut cold_la_ops = OpCounter::default();
    let mut descent_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();

    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    if !curve.is_valid_divisor(d1, &mut setup_ops) {
        return None;
    }
    for qk in targets {
        if !curve.is_valid_divisor(qk, &mut setup_ops) {
            return None;
        }
    }

    let nb = FactorBase::gttd_nb_g4(curve.p()).clamp(8, 64);
    let fb = FactorBase::build(curve, &tables, nb, true, &mut setup_ops);
    let n_fb = fb.len();

    // Cold Stage A: Homogeneous Z-relation harvesting (`0 JOPS`):
    let min_pure_rows = n_fb + 28;
    let (_hom_rows, mut int_rels, mut lp_map, mut telem) = collect_homogeneous_z_relations(
        curve,
        &tables,
        &fb,
        min_pure_rows,
        seed,
        &mut cold_rel_ops,
    );
    assert_eq!(cold_rel_ops.jops, 0);

    // Cold Stage B: Unimodular `+-1` Markowitz SGE directly on sparse `[A_FB | B_LP]` over Z + Multi-Prime CRT (`r = None`):
    let (z_rows, z_cols) = crate::sge::build_root_connected_z_rows(&int_rels, n_fb, lp_map.len());
    let mut rng = Rng64::new(seed ^ 0x5234_4F52_4446_5245);
    let upper_jac_bound = ((curve.p() as u128) + 32).pow(4) * 64;
    let (mut g_cand, unimod_sys, crt_primes_used) =
        certify_lattice_multiple_crt_sge(&z_rows, z_cols, 14, &mut rng, &mut cold_la_ops)?;
    let unimod_stats = unimod_sys.stats;

    let mut annihilates = false;
    for scale in [1u64, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64] {
        let cand = if scale == 1 {
            g_cand.clone()
        } else {
            g_cand.mul_u64(scale)
        };
        if scalar_mul_biguint(curve, d1, &cand, &mut cold_la_ops).is_identity() {
            g_cand = cand;
            annihilates = true;
            break;
        }
    }
    if !annihilates {
        return None;
    }

    // Strip small integer cofactor primes over BigUint before `u128` conversion:
    for small in [2u64, 3, 5] {
        loop {
            let (q, rem) = g_cand.div_rem_u64(small);
            if rem != 0 || q.is_zero() {
                break;
            }
            if scalar_mul_biguint(curve, d1, &q, &mut cold_la_ops).is_identity() {
                g_cand = q;
            } else {
                break;
            }
        }
    }
    let mut d = 7u64;
    let steps = [4u64, 2, 4, 2, 4, 6, 2, 6];
    let mut si = 0usize;
    while d <= 1_500_000 {
        if g_cand.rem_u64(d) == 0 {
            loop {
                let (q, rem) = g_cand.div_rem_u64(d);
                if rem != 0 || q.is_zero() {
                    break;
                }
                if scalar_mul_biguint(curve, d1, &q, &mut cold_la_ops).is_identity() {
                    g_cand = q;
                } else {
                    break;
                }
            }
        }
        d += steps[si];
        si = (si + 1) & 7;
    }

    for _ in 0..6 {
        if g_cand.to_u128().is_some_and(|v| v <= upper_jac_bound) {
            break;
        }
        if let Some((g_extra, _, _)) =
            certify_lattice_multiple_crt_sge(&z_rows, z_cols, 12, &mut rng, &mut cold_la_ops)
        {
            g_cand = BigUint::gcd(g_cand, g_extra.mul_u64(48));
        } else {
            break;
        }
    }

    let mut r_disc = g_cand.to_u128()?;
    if r_disc <= 2 {
        return None;
    }
    let pfacs = prime_factors_u128(r_disc);
    for &(pf, _) in &pfacs {
        while r_disc.is_multiple_of(pf) {
            let q = r_disc / pf;
            if q > 0 && curve.scalar_mul(d1, q, &mut cold_la_ops).is_identity() {
                r_disc = q;
            } else {
                break;
            }
        }
    }
    if !is_prime_u128(r_disc) {
        return None;
    }
    for qk in targets {
        if !curve.scalar_mul(qk, r_disc, &mut cold_la_ops).is_identity() {
            return None;
        }
    }

    let fb_ratio = fb.assert_sub_sqrt_bound(r_disc);
    let mr = ModR::new(r_disc);

    // Cold Stage C: Zero-Walk (`0 JOPS`) `D_1` Algebraic Coupling + ONE Markowitz SGE + Delayed BW Solve!
    let mut dsu = LpGraphDsu::new();
    for rel in &int_rels {
        dsu.add_relation_lps(&rel.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_wt: HashSet<[u64; 6]> = HashSet::new();

    let got_anchor = couple_divisor_zero_walk_into_dsu(
        curve,
        &tables,
        &fb,
        d1,
        1,
        0,
        2,
        &mut dsu,
        &mut int_rels,
        &mut scratch,
        &mut seen_wt,
        &mut lp_map,
        &mut telem,
        &mut cold_rel_ops,
    );
    assert_eq!(
        cold_rel_ops.jops, 0,
        "Order-Free cold harvest & anchor must use 0 JOPS"
    );
    if got_anchor == 0 {
        return None;
    }

    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut cold_la_ops))
        .collect();
    let n_lp_cold = lp_map.len();
    let raw_core = build_bounded_2core(
        &mod_rels,
        n_fb,
        n_lp_cold,
        true,
        false,
        0,
        &mr,
        &mut cold_la_ops,
    );
    let (v_full, mod_r_sge_bw, _) = solve_r5_sge_sign_split_bw_full_logs(
        &raw_core.rows,
        raw_core.total_cols,
        n_fb,
        n_fb,
        &mr,
        &mut rng,
        &mut cold_la_ops,
    )?;

    let fb_logs: Vec<u128> = v_full[..n_fb].to_vec();
    let mut lp_logs = raw_core.reconstruct_lp_logs(&v_full, n_lp_cold, &mr, &mut cold_la_ops);
    propagate_lp_logs_fixed_point(&mod_rels, &fb_logs, &mut lp_logs, &mr, &mut cold_la_ops);

    // Stage D: Zero-Walk (`0 JOPS`) Algebraic 2-Level Tree Target Descent across ALL `K` targets!
    let mut d_hats = Vec::with_capacity(targets.len());
    for qk in targets {
        let dk = if qk == d1 {
            1u128
        } else {
            zero_walk_algebraic_tree_descent_odd(
                curve,
                &tables,
                &fb,
                qk,
                &fb_logs,
                &mut lp_map,
                &mut lp_logs,
                &mr,
                &mut scratch,
                &mut seen_wt,
                &mut telem,
                &mut descent_ops,
            )?
        };
        let chk = curve.scalar_mul(d1, dk, &mut verify_ops);
        if chk != *qk {
            return None;
        }
        d_hats.push(dk);
    }
    assert_eq!(descent_ops.jops, 0, "Multi-target descent must use 0 JOPS");

    let total_ops = setup_ops + cold_rel_ops + cold_la_ops + descent_ops + verify_ops;
    let k_len = targets.len();
    let order_bits = 128 - r_disc.leading_zeros();

    Some(R4OrderFreeMultiTargetReport {
        p: curve.p(),
        num_targets_k: k_len,
        order_discovered_via_crt: r_disc,
        order_bits,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        unimodular_z_sge: unimod_stats,
        crt_primes_used,
        mod_r_sge_bw,
        fb_logs,
        d_hats,
        all_verified: true,
        zero_walk_descent_jops: descent_ops.jops,
        setup_ops,
        cold_hom_harvest_ops: cold_rel_ops,
        cold_unimodular_crt_and_la_ops: cold_la_ops,
        target_descent_ops: descent_ops,
        verify_ops,
        total_ops,
        amortized_fpm_per_target: (total_ops.fpm() as f64) / (k_len as f64),
    })
}
