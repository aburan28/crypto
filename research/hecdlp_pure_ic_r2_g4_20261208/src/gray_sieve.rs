//! Genus-4 quintic-residual pencil sieve `R_t(x) = (f_9(x) - (v(x) + t u(x))^2) / u(x)` (`deg R_t = 5`)
//! with unrestricted `0LP + 1LP + 2LP` support:
//! - `FactorBase` with precomputed Montgomery batch-inverted `x`-difference table `inv_dx`
//! - `Frozen-R1-OddPencilSieve-IC` baseline (fresh 4-point Lagrange + degree-4/3 Horner + batch-inv per line)
//! - **Lead R2-L3a**: Rank-1 Gray-code sliding-window sieve amortization (`2 fmul`/point per stepped 4th point
//!   via `t_+- = (tau_{+- , c} - s_m) * (x_c - x_d)^{-1}`, eliminating per-family Horner & batch-inv)
//! - Exact homogeneous `Z`-relation collector for Pure-IC `#J(C_4)(F_p)` certification and **Lead R2-L4b**
//!   Order-Free HECDLP (`r_opt = None`).

use std::collections::{HashMap, HashSet};

use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{FieldTables, ModR, OpCounter, Rng64};
use crate::linalg::{
    build_bounded_2core, build_rows_spanning_tree, wiedemann_target_ratio, Bounded2CoreSystem,
    IntCycleExtractor, IntRelation, LpGraphDsu, LpKey, Relation,
};
use crate::poly::{interpolate_lagrange, split_monic_quadratic, Poly};

/// Canonical affine factor base `B = {(x_i, y_i) : 0 <= y_i <= (p-1)/2}` on `C_4 : y^2 = f_9(x)`,
/// with `|B| = o(r^{1/2})` (`|B| < 0.5 * sqrt(r)` asserted on all benchmark rungs).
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
    /// GTTD-calibrated factor-base cardinality `|B|` for general Genus-4 curves over `F_p`.
    pub fn gttd_nb_g4(p: u64) -> usize {
        let raw = ((p as f64).powf(0.64) * 1.15).round() as usize;
        let max_cap = ((p as usize) / 3).max(9);
        raw.clamp(8, max_cap.min(72))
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SieveEvalMode {
    FrozenR1FreshHorner,
    R2L3aGrayCodeRank1,
}

#[derive(Clone, Debug, Default)]
pub struct SieveTelemetry {
    pub lines_sieved: u64,
    pub candidate_bins_inspected: u64,
    pub rels_0lp: usize,
    pub rels_1lp: usize,
    pub rels_2lp: usize,
}

/// Reusable scratch buffers for `t in F_p` slope-binning (`O(1)` generational clearing, zero per-line memset!).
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
        let ti = t as usize;
        if self.stamp[ti] != self.cur_gen {
            self.stamp[ti] = self.cur_gen;
            self.counts[ti] = 1;
            self.hits[ti][0] = col as u16;
        } else {
            let cnt = self.counts[ti] as usize;
            if cnt < 6 {
                self.hits[ti][cnt] = col as u16;
            }
            let new_cnt = (cnt + 1) as u8;
            self.counts[ti] = new_cnt;
            if new_cnt == 3 {
                self.hot_bins.push(t);
            }
        }
    }
}

/// Inspect a `>= 3`-hit slope bin `t` on `(u, v)`, extracting an exact `0LP / 1LP / 2LP` `IntRelation`
/// if the degree-5 residual `R_t(x) = (f_9(x) - (v(x) + t u(x))^2) / u(x)` splits completely over `F_p`
/// with at most 2 large primes.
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
    seen_q4: &mut HashSet<[u64; 5]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> Option<IntRelation> {
    telem.candidate_bins_inspected += 1;
    let fp = &curve.fp;
    let tu = u.scale(t, fp, ops);
    let q4 = v.add(&tu, fp, ops);
    let key_q4 = [q4.c[0], q4.c[1], q4.c[2], q4.c[3], q4.c[4]];
    if seen_q4.contains(&key_q4) {
        return None;
    }

    let q4_sq = q4.sqr(fp, ops);
    let num = curve.f.sub(&q4_sq, fp, ops);
    let (mut rem_poly, div_rem) = num.divrem(u, fp, ops);
    if !div_rem.is_zero() || rem_poly.deg() != GENUS + 1 {
        return None;
    }

    let mut roots_x: Vec<u64> = Vec::with_capacity(5);
    // Strip all factors `(x - x_c)` for FB columns hit in this bin (handling multiplicity >= 1!):
    for &col_u16 in hit_cols {
        let x_c = fb.xs[col_u16 as usize];
        let lin = Poly::x_minus(x_c, fp, ops);
        while rem_poly.deg() >= 1 && rem_poly.eval(x_c, fp, ops) == 0 {
            rem_poly = rem_poly.div_exact(&lin, fp, ops);
            roots_x.push(x_c);
        }
    }

    // Also check if any root of `u(x)` itself divides `rem_poly` (unsieved tangent points!):
    if rem_poly.deg() > 2 {
        for &col_u16 in hit_cols {
            let _ = col_u16;
        }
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
            let r1 = fp.neg(rem_poly.c[0], ops);
            roots_x.push(r1);
        }
        2 => {
            let [r1, r2] = split_monic_quadratic(tables, rem_poly.c[1], rem_poly.c[0], ops)?;
            roots_x.push(r1);
            roots_x.push(r2);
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
        let wz = q4.eval(zx, fp, ops);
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

    seen_q4.insert(key_q4);
    match rel.lps.len() {
        0 => telem.rels_0lp += 1,
        1 => telem.rels_1lp += 1,
        2 => telem.rels_2lp += 1,
        _ => {}
    }
    Some(rel)
}

/// Sieve a single degree-4 Mumford divisor `(u, v)` (`D_base = [alpha] D_1 + [beta] D_2`) across `t in F_p`
/// using fresh Horner evaluation + 1 Montgomery batch inversion.
#[allow(clippy::too_many_arguments)]
pub fn sieve_single_divisor_line(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    u: &Poly,
    v: &Poly,
    base_fb: &[(usize, i64)],
    alpha: i128,
    beta: i128,
    scratch: &mut SlopeSieveScratch,
    seen_q4: &mut HashSet<[u64; 5]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut SieveTelemetry,
    ops: &mut OpCounter,
) -> Vec<IntRelation> {
    let mut out = Vec::new();
    if u.deg() != GENUS {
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
        scratch.record_hit(tp, c);
        if yc != 0 {
            let neg_yc = fp.neg(yc, ops);
            let tm = fp.mul(fp.sub(neg_yc, vc, ops), iu, ops);
            scratch.record_hit(tm, c);
        }
    }

    let hot = scratch.hot_bins.clone();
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
            seen_q4,
            lp_map,
            telem,
            ops,
        ) {
            out.push(rel);
        }
    }
    out
}

pub type HomZCollectionResult = (
    Vec<Vec<(usize, i64)>>,
    Vec<IntRelation>,
    HashMap<LpKey, usize>,
    SieveTelemetry,
);

/// **Lead R2-L3a** & Pure-IC `#J(C_4)(F_p)` / **Lead R2-L4b** homogeneous `Z`-relation collector:
/// Steps Gray-code 4th points `Q^{(m)} = (x_d, +-y_d)` against fixed 3-point base blocks `(i_1, i_2, i_3)`
/// (`2 fmul`/point per stepped line!) until `IntCycleExtractor` produces `min_pure_fb_rows` pure integer
/// factor-base relations (`sum_j h_j [P_j] = 0`) covering all active FB columns.
pub fn collect_homogeneous_z_relations(
    curve: &Curve4,
    tables: &FieldTables,
    fb: &FactorBase,
    min_pure_fb_rows: usize,
    seed: u64,
    ops: &mut OpCounter,
) -> HomZCollectionResult {
    let fp = &curve.fp;
    let n_fb = fb.len();
    assert!(n_fb >= 6, "FactorBase must contain at least 6 points");

    let mut rng = Rng64::new(seed ^ 0x4752_4159_5A34_0001);
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_q4: HashSet<[u64; 5]> = HashSet::new();
    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut extractor = IntCycleExtractor::new(curve.p() as usize);
    let mut raw_rels: Vec<IntRelation> = Vec::new();
    let mut telem = SieveTelemetry::default();
    let mut col_hits = vec![0usize; n_fb];

    let mut tau_plus = vec![0u64; n_fb];
    let mut tau_minus = vec![0u64; n_fb];

    let mut block_idx = 0usize;
    while (extractor.pure_rows.len() < min_pure_fb_rows
        || col_hits.iter().filter(|&&h| h > 0).count() < n_fb)
        && block_idx < 4096
    {
        // Systematically rotate i1 across 0..n_fb so every FB column is guaranteed base coverage!
        let i1 = block_idx % n_fb;
        let mut i2 = (i1 + 1 + (rng.gen_range_u64((n_fb - 1) as u64) as usize)) % n_fb;
        if i2 == i1 {
            i2 = (i1 + 1) % n_fb;
        }
        let mut i3 = (i2 + 1 + (rng.gen_range_u64((n_fb - 2) as u64) as usize)) % n_fb;
        while i3 == i1 || i3 == i2 {
            i3 = (i3 + 1) % n_fb;
        }
        block_idx += 1;

        let s1: i8 = if fb.ys[i1] == 0 || (rng.next_u64() & 1 == 0) {
            1
        } else {
            -1
        };
        let s2: i8 = if fb.ys[i2] == 0 || (rng.next_u64() & 1 == 0) {
            1
        } else {
            -1
        };
        let s3: i8 = if fb.ys[i3] == 0 || (rng.next_u64() & 1 == 0) {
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

        // Precompute tau_{+- , c} = (+- y_c - v_3(x_c)) * u_3(x_c)^{-1} in 1 batch inversion:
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

        // Gray-code step 4th point `(d, s4)` reusing `tau_plus / tau_minus`, skipping any `(d, s4)`
        // already hit as a root on an extracted curve `y = Q_4(x)` in this `(i1, i2, i3)` block!
        let mut hit_pos_mask = 0u128;
        let mut hit_neg_mask = 0u128;
        let max_steps = rem_cols.len().min(10);
        let start_off = (rng.next_u64() as usize) % rem_cols.len();
        for step in 0..max_steps {
            let d = rem_cols[(start_off + step) % rem_cols.len()];
            let signs: &[i8] = if fb.ys[d] == 0 { &[1] } else { &[1, -1] };
            for &s4 in signs {
                if d < 128 {
                    let bit = 1u128 << d;
                    if s4 > 0 && (hit_pos_mask & bit) != 0 {
                        continue;
                    }
                    if s4 < 0 && (hit_neg_mask & bit) != 0 {
                        continue;
                    }
                }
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
                // Only build `(u4, v4)` when at least one slope bin has `>= 3` FB hits!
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
                        &mut seen_q4,
                        &mut lp_map,
                        &mut telem,
                        ops,
                    ) {
                        for &(rc, rw) in &rel.fb {
                            if rc < 128 {
                                if rw > 0 {
                                    hit_pos_mask |= 1u128 << rc;
                                } else if rw < 0 {
                                    hit_neg_mask |= 1u128 << rc;
                                }
                            }
                        }
                        let prev_pure = extractor.pure_rows.len();
                        raw_rels.push(rel.clone());
                        extractor.ingest(rel);
                        for (r_fb, _, _) in extractor.pure_rows.iter().skip(prev_pure) {
                            for &(col, w) in r_fb {
                                if w != 0 {
                                    col_hits[col] += 1;
                                }
                            }
                        }
                    }
                }
            }
            if extractor.pure_rows.len() >= min_pure_fb_rows && col_hits.iter().all(|&h| h > 0) {
                break;
            }
        }
    }

    let hom_rows: Vec<Vec<(usize, i64)>> = extractor
        .pure_rows
        .into_iter()
        .map(|(r_fb, _, _)| r_fb)
        .collect();
    (hom_rows, raw_rels, lp_map, telem)
}

#[derive(Clone, Debug)]
pub struct SieveSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub relations_collected: usize,
    pub telem: SieveTelemetry,
    pub core_stats: Option<Bounded2CoreSystem>,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// Unified pure-IC coordinate-only HECDLP solver over `Jac(C_4)(F_p)` comparing:
/// - `Frozen-R1-OddPencilSieve-IC` (`SieveEvalMode::FrozenR1FreshHorner`, `use_spanning_tree = true`)
/// - **Lead R2-L3a** (`SieveEvalMode::R2L3aGrayCodeRank1`, `d_cap = 3` bounded 2-core Wiedemann).
#[allow(clippy::too_many_arguments)]
pub fn solve_odd_pencil_sieve_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    eval_mode: SieveEvalMode,
    use_spanning_tree: bool,
    d_cap: usize,
) -> Option<SieveSolveResult> {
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
    let include_dx = eval_mode == SieveEvalMode::R2L3aGrayCodeRank1;
    let fb = FactorBase::build(curve, &tables, nb, include_dx, &mut setup_ops);
    let n_fb = fb.len();
    let fb_ratio = fb.fb_over_sqrt_r(r);

    if d2.is_identity() {
        return Some(SieveSolveResult {
            d_hat: 0,
            verified: true,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            relations_collected: 0,
            telem: SieveTelemetry::default(),
            core_stats: None,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }
    if d1 == d2 {
        return Some(SieveSolveResult {
            d_hat: 1,
            verified: true,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            relations_collected: 0,
            telem: SieveTelemetry::default(),
            core_stats: None,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    let mr = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x51E7_E434_2026_1208);
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_q4: HashSet<[u64; 5]> = HashSet::new();
    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut telem = SieveTelemetry::default();
    let mut int_rels: Vec<IntRelation> = Vec::new();

    let target_cycles = n_fb + 18;

    // Stage 1: Homogeneous factor-base + 2LP relation collection
    match eval_mode {
        SieveEvalMode::FrozenR1FreshHorner => {
            let mut step_idx = 0usize;
            while dsu.cycles < target_cycles && step_idx < 25_000 {
                let i1 = step_idx % n_fb;
                let mut i2 = (rng.next_u64() as usize) % n_fb;
                while i2 == i1 {
                    i2 = (i2 + 1) % n_fb;
                }
                let mut i3 = (rng.next_u64() as usize) % n_fb;
                while i3 == i1 || i3 == i2 {
                    i3 = (i3 + 1) % n_fb;
                }
                let mut i4 = (rng.next_u64() as usize) % n_fb;
                while i4 == i1 || i4 == i2 || i4 == i3 {
                    i4 = (i4 + 1) % n_fb;
                }
                step_idx += 1;

                let idx4 = [i1, i2, i3, i4];
                let mut xs4 = [0u64; 4];
                let mut ys4 = [0u64; 4];
                let mut base_fb = [(0usize, 0i64); 4];
                for k in 0..4 {
                    let c = idx4[k];
                    xs4[k] = fb.xs[c];
                    let s: i8 = if fb.ys[c] == 0 || (rng.next_u64() & 1 == 0) {
                        1
                    } else {
                        -1
                    };
                    ys4[k] = if s > 0 {
                        fb.ys[c]
                    } else {
                        curve.fp.neg(fb.ys[c], &mut relation_ops)
                    };
                    base_fb[k] = (c, i64::from(s));
                }
                let (u4, v4) = interpolate_lagrange(&xs4, &ys4, &curve.fp, &mut relation_ops);
                let found = sieve_single_divisor_line(
                    curve,
                    &tables,
                    &fb,
                    &u4,
                    &v4,
                    &base_fb,
                    0,
                    0,
                    &mut scratch,
                    &mut seen_q4,
                    &mut lp_map,
                    &mut telem,
                    &mut relation_ops,
                );
                for rel in found {
                    dsu.add_relation_lps(&rel.lps);
                    int_rels.push(rel);
                }
            }
        }
        SieveEvalMode::R2L3aGrayCodeRank1 => {
            let fp = &curve.fp;
            let mut tau_plus = vec![0u64; n_fb];
            let mut tau_minus = vec![0u64; n_fb];
            let mut block_idx = 0usize;

            while dsu.cycles < target_cycles && block_idx < 4096 {
                let i1 = block_idx % n_fb;
                let mut i2 = (rng.next_u64() as usize) % n_fb;
                while i2 == i1 {
                    i2 = (i2 + 1) % n_fb;
                }
                let mut i3 = (rng.next_u64() as usize) % n_fb;
                while i3 == i1 || i3 == i2 {
                    i3 = (i3 + 1) % n_fb;
                }
                block_idx += 1;

                let s1: i8 = if fb.ys[i1] == 0 || (rng.next_u64() & 1 == 0) {
                    1
                } else {
                    -1
                };
                let s2: i8 = if fb.ys[i2] == 0 || (rng.next_u64() & 1 == 0) {
                    1
                } else {
                    -1
                };
                let s3: i8 = if fb.ys[i3] == 0 || (rng.next_u64() & 1 == 0) {
                    1
                } else {
                    -1
                };
                let y1 = if s1 > 0 {
                    fb.ys[i1]
                } else {
                    fp.neg(fb.ys[i1], &mut relation_ops)
                };
                let y2 = if s2 > 0 {
                    fb.ys[i2]
                } else {
                    fp.neg(fb.ys[i2], &mut relation_ops)
                };
                let y3 = if s3 > 0 {
                    fb.ys[i3]
                } else {
                    fp.neg(fb.ys[i3], &mut relation_ops)
                };
                let (u3, v3) = interpolate_lagrange(
                    &[fb.xs[i1], fb.xs[i2], fb.xs[i3]],
                    &[y1, y2, y3],
                    fp,
                    &mut relation_ops,
                );

                let mut rem_cols = Vec::with_capacity(n_fb - 3);
                let mut u3_vals = Vec::with_capacity(n_fb - 3);
                let mut v3_vals = Vec::with_capacity(n_fb - 3);
                for (c, &xc) in fb.xs.iter().enumerate() {
                    if c == i1 || c == i2 || c == i3 {
                        continue;
                    }
                    rem_cols.push(c);
                    u3_vals.push(u3.eval(xc, fp, &mut relation_ops));
                    v3_vals.push(v3.eval(xc, fp, &mut relation_ops));
                }
                let mut inv_u3 = vec![0u64; rem_cols.len()];
                fp.batch_inv(&u3_vals, &mut inv_u3, &mut relation_ops);
                for (k, &c) in rem_cols.iter().enumerate() {
                    let yc = fb.ys[c];
                    let vc = v3_vals[k];
                    let iu = inv_u3[k];
                    tau_plus[c] = fp.mul(fp.sub(yc, vc, &mut relation_ops), iu, &mut relation_ops);
                    tau_minus[c] = if yc == 0 {
                        tau_plus[c]
                    } else {
                        let nyc = fp.neg(yc, &mut relation_ops);
                        fp.mul(fp.sub(nyc, vc, &mut relation_ops), iu, &mut relation_ops)
                    };
                }

                let mut hit_pos_mask = 0u128;
                let mut hit_neg_mask = 0u128;
                let max_steps = rem_cols.len().min(10);
                let start_off = (rng.next_u64() as usize) % rem_cols.len();
                for step in 0..max_steps {
                    let d = rem_cols[(start_off + step) % rem_cols.len()];
                    let signs: &[i8] = if fb.ys[d] == 0 { &[1] } else { &[1, -1] };
                    for &s4 in signs {
                        if d < 128 {
                            let bit = 1u128 << d;
                            if s4 > 0 && (hit_pos_mask & bit) != 0 {
                                continue;
                            }
                            if s4 < 0 && (hit_neg_mask & bit) != 0 {
                                continue;
                            }
                        }
                        let sm = if s4 > 0 { tau_plus[d] } else { tau_minus[d] };
                        scratch.next_line();
                        telem.lines_sieved += 1;
                        let row_off = d * n_fb;
                        for &c in &rem_cols {
                            if c == d {
                                continue;
                            }
                            let inv_diff = fb.inv_dx[row_off + c];
                            let tp = fp.mul(
                                fp.sub(tau_plus[c], sm, &mut relation_ops),
                                inv_diff,
                                &mut relation_ops,
                            );
                            scratch.record_hit(tp, c);
                            if fb.ys[c] != 0 {
                                let tm = fp.mul(
                                    fp.sub(tau_minus[c], sm, &mut relation_ops),
                                    inv_diff,
                                    &mut relation_ops,
                                );
                                scratch.record_hit(tm, c);
                            }
                        }
                        if scratch.hot_bins.is_empty() {
                            continue;
                        }
                        let lin_d = Poly::x_minus(fb.xs[d], fp, &mut relation_ops);
                        let u4 = u3.mul(&lin_d, fp, &mut relation_ops);
                        let v4 =
                            v3.add(&u3.scale(sm, fp, &mut relation_ops), fp, &mut relation_ops);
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
                                &tables,
                                &fb,
                                &u4,
                                &v4,
                                t,
                                &hit_slice[..cnt],
                                &base_fb,
                                0,
                                0,
                                &mut seen_q4,
                                &mut lp_map,
                                &mut telem,
                                &mut relation_ops,
                            ) {
                                for &(rc, rw) in &rel.fb {
                                    if rc < 128 {
                                        if rw > 0 {
                                            hit_pos_mask |= 1u128 << rc;
                                        } else if rw < 0 {
                                            hit_neg_mask |= 1u128 << rc;
                                        }
                                    }
                                }
                                dsu.add_relation_lps(&rel.lps);
                                int_rels.push(rel);
                            }
                        }
                    }
                    if dsu.cycles >= target_cycles {
                        break;
                    }
                }
            }
        }
    }

    // Stage 2: Two-row anchor (`D_1`) & target (`D_2`) descent into `(FB union active_LPs)`:
    let harvest_inhom_rows = |is_target: bool,
                              need_count: usize,
                              int_rels: &mut Vec<IntRelation>,
                              dsu: &mut LpGraphDsu,
                              rng: &mut Rng64,
                              scratch: &mut SlopeSieveScratch,
                              seen_q4: &mut HashSet<[u64; 5]>,
                              lp_map: &mut HashMap<LpKey, usize>,
                              telem: &mut SieveTelemetry,
                              ops: &mut OpCounter| {
        let mut alpha = 1 + rng.gen_range_u128(r - 1);
        let mut cur = curve.scalar_mul(d1, alpha, ops);
        if is_target {
            cur = curve.add(&cur, d2, ops);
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
                    scratch,
                    seen_q4,
                    lp_map,
                    telem,
                    ops,
                );
                for rel in found {
                    // Only accept inhom rows whose LPs ALREADY connect into the existing cycle component!
                    if !dsu.would_form_cycle(&rel.lps) {
                        continue;
                    }
                    dsu.add_relation_lps(&rel.lps);
                    int_rels.push(rel);
                    got += 1;
                    if got >= need_count {
                        return;
                    }
                }
            }
            cur = curve.add(&cur, d1, ops);
            alpha = mr.add(alpha, 1, ops);
        }
    };

    let mut descent_rng = Rng64::new(seed ^ 0xDE5C_E470_2026_1208);
    harvest_inhom_rows(
        false,
        2,
        &mut int_rels,
        &mut dsu,
        &mut descent_rng,
        &mut scratch,
        &mut seen_q4,
        &mut lp_map,
        &mut telem,
        &mut relation_ops,
    );
    harvest_inhom_rows(
        true,
        2,
        &mut int_rels,
        &mut dsu,
        &mut descent_rng,
        &mut scratch,
        &mut seen_q4,
        &mut lp_map,
        &mut telem,
        &mut relation_ops,
    );

    // Stage 3: Sparse Linear Algebra over Z/rZ (Spanning-Tree vs Bounded-D_cap 2-Core Wiedemann)
    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut la_ops))
        .collect();
    let n_lp = lp_map.len();

    let (d_hat, core_stats) = if use_spanning_tree {
        let rows = build_rows_spanning_tree(&mod_rels, n_fb, n_lp, true, true, &mr, &mut la_ops);
        let dh =
            wiedemann_target_ratio(&rows, n_fb + 2, n_fb, n_fb + 1, &mr, &mut rng, &mut la_ops)?;
        (dh, None)
    } else {
        let core = build_bounded_2core(&mod_rels, n_fb, n_lp, true, true, d_cap, &mr, &mut la_ops);
        let dh = wiedemann_target_ratio(
            &core.rows,
            core.total_cols,
            n_fb,
            n_fb + 1,
            &mr,
            &mut rng,
            &mut la_ops,
        )?;
        (dh, Some(core))
    };

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + la_ops + verify_ops;
    Some(SieveSolveResult {
        d_hat,
        verified: true,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: n_lp,
        relations_collected: mod_rels.len(),
        telem,
        core_stats,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}
