//! Lead R4-L2: 2-Level Deterministic Algebraic `L(4 D_inf)` / `1LP` Tree Target Descent
//! (`0` random group-walk steps up to `p = 16411`!), plus Odd Gray-Window / Projective `Quad-1LP`
//! Sieve and Frozen Round-3 1-Level `L(3 D_inf)` Target Elimination Baseline.

use std::collections::BTreeMap;

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, jacobi_symbol_u64, FieldTables, OpCount,
    Rng64,
};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

/// Generation-stamped `O(1)`-clear bucket sieve table over `t in F_p`.
pub struct BucketSieveTable {
    gen_id: u32,
    stamp: Vec<u32>,
    count: Vec<u8>,
    pts: Vec<[(u64, u64); 3]>,
}

impl BucketSieveTable {
    pub fn new(p: u64) -> Self {
        let n = p as usize;
        Self {
            gen_id: 1,
            stamp: vec![0; n],
            count: vec![0; n],
            pts: vec![[(0, 0); 3]; n],
        }
    }

    #[inline]
    pub fn clear(&mut self) {
        self.gen_id = self.gen_id.wrapping_add(1);
        if self.gen_id == 0 {
            self.stamp.fill(0);
            self.gen_id = 1;
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn push_hit(
        &mut self,
        t: u64,
        x: u64,
        y: u64,
        threshold: u8,
        cands: &mut Vec<u32>,
        ops: &mut OpCount,
    ) {
        ops.fadd += 1;
        let idx = t as usize;
        if self.stamp[idx] != self.gen_id {
            self.stamp[idx] = self.gen_id;
            self.count[idx] = 1;
            self.pts[idx][0] = (x, y);
            if threshold == 1 {
                cands.push(t as u32);
            }
        } else {
            let c = self.count[idx];
            if (c as usize) < 3 {
                self.pts[idx][c as usize] = (x, y);
            }
            let nc = c.saturating_add(1);
            self.count[idx] = nc;
            if nc == threshold {
                cands.push(t as u32);
            }
        }
    }

    #[inline]
    pub fn count_at(&self, t: u64) -> usize {
        let idx = t as usize;
        if self.stamp[idx] == self.gen_id {
            self.count[idx] as usize
        } else {
            0
        }
    }

    #[inline]
    pub fn collect_hits_at(&self, t: u64, out: &mut Vec<(u64, u64)>) {
        out.clear();
        let idx = t as usize;
        if self.stamp[idx] == self.gen_id {
            let c = (self.count[idx] as usize).min(3);
            out.extend_from_slice(&self.pts[idx][..c]);
        }
    }
}

/// Frozen Round-3 full pairwise `(x_j - x_i)^{-1}` table (`nb * (nb - 1) / 2` pairs upfront).
#[derive(Clone, Debug)]
pub struct PairwiseInvTable {
    nb: usize,
    inv_diff: Vec<u64>,
}

impl PairwiseInvTable {
    pub fn new_cold(p: u64, fb: &FactorBase, ops: &mut OpCount) -> Self {
        let nb = fb.fb_points.len();
        if nb <= 1 {
            return Self {
                nb,
                inv_diff: vec![0; nb * nb],
            };
        }
        let num_pairs = nb * (nb - 1) / 2;
        let mut diffs = Vec::with_capacity(num_pairs);
        for i in 0..nb {
            let xi = fb.fb_points[i].0;
            for &(xj, _) in fb.fb_points.iter().take(nb).skip(i + 1) {
                diffs.push(fsub(p, xj, xi, ops));
            }
        }
        let mut invs = vec![0u64; num_pairs];
        batch_inv(p, &diffs, &mut invs, ops);

        let mut inv_diff = vec![0u64; nb * nb];
        let mut cursor = 0usize;
        for i in 0..nb {
            for j in (i + 1)..nb {
                let v = invs[cursor];
                cursor += 1;
                inv_diff[j * nb + i] = v;
                inv_diff[i * nb + j] = fneg(p, v, ops);
            }
        }
        Self { nb, inv_diff }
    }

    #[inline]
    pub fn get(&self, c: usize, a: usize) -> u64 {
        self.inv_diff[c * self.nb + a]
    }
}

/// Round-4 Lazy Per-Anchor Batch-Inversion Cache: computes `(x_c - x_a)^{-1}` in `1 batch_inv`
/// of length `|B|` ONLY for visited anchors `a`, avoiding `O(|B|^2)` cold setup waste at large `p`!
#[derive(Clone, Debug)]
pub struct LazyAnchorInvCache {
    p: u64,
    xs: Vec<u64>,
    rows: Vec<Option<Vec<u64>>>,
}

impl LazyAnchorInvCache {
    pub fn new(p: u64, fb: &FactorBase) -> Self {
        let xs: Vec<u64> = fb.fb_points.iter().map(|&(x, _)| x).collect();
        let nb = xs.len();
        Self {
            p,
            xs,
            rows: vec![None; nb],
        }
    }

    pub fn row_for_anchor(&mut self, a: usize, ops: &mut OpCount) -> &[u64] {
        if self.rows[a].is_none() {
            let p = self.p;
            let nb = self.xs.len();
            let xa = self.xs[a];
            let mut diffs = vec![0u64; nb];
            for c in 0..nb {
                if c != a {
                    diffs[c] = fsub(p, self.xs[c], xa, ops);
                }
            }
            let mut invs = vec![0u64; nb];
            batch_inv(p, &diffs, &mut invs, ops);
            self.rows[a] = Some(invs);
        }
        self.rows[a].as_ref().unwrap()
    }
}

/// Odd Gray-Window (`2 fmul`/pt) + Pellet-Prefiltered Projective `Quad-1LP` Collision Sieve.
#[allow(clippy::too_many_arguments)]
pub fn collect_odd_gray_pellet_sieve_relations(
    curve: &CurveG2,
    fb: &mut FactorBase,
    inv_cache: &mut LazyAnchorInvCache,
    tables: &FieldTables,
    max_lp: usize,
    collect_quad_collisions: bool,
    target_net_rels: usize,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Vec<ZRelation>, usize) {
    let p = curve.p;
    let nb = fb.fb_points.len();
    let mut rels = Vec::with_capacity(target_net_rels + 32);
    if nb < 4 {
        return (rels, 0);
    }

    let thr: u8 = match max_lp {
        0 => 3,
        1 if !collect_quad_collisions => 2,
        _ => 1,
    };

    let mut bucket = BucketSieveTable::new(p);
    let mut deg1_count = 0usize;
    let mut quad_collisions = 0usize;
    let mut quad_first_seen: BTreeMap<u32, Option<ZRelation>> = BTreeMap::new();

    let mut alpha_plus = vec![0u64; nb];
    let mut alpha_minus = vec![0u64; nb];
    let start_a = (rng.next_u64() as usize) % nb;

    for step_a in 0..(nb * 2) {
        if deg1_count + quad_collisions >= target_net_rels {
            break;
        }
        let a = (start_a + step_a) % nb;
        let sgn_a: i32 = if step_a < nb { 1 } else { -1 };
        let (xa, ya_canon) = fb.fb_points[a];
        let ya = if sgn_a > 0 {
            ya_canon
        } else {
            fneg(p, ya_canon, ops)
        };
        let pa = SignedPlace::Base {
            col: a as u32,
            mult: sgn_a,
        };

        {
            let inv_a_row = inv_cache.row_for_anchor(a, ops);
            for c in 0..nb {
                if c == a {
                    continue;
                }
                let yc = fb.fb_points[c].1;
                let inv_ca = inv_a_row[c];
                alpha_plus[c] = fmul(p, fsub(p, yc, ya, ops), inv_ca, ops);
                alpha_minus[c] = fneg(p, fmul(p, fadd(p, yc, ya, ops), inv_ca, ops), ops);
            }
        }

        let window_limit = (nb * 2).min(64);
        for k in 0..window_limit {
            if deg1_count + quad_collisions >= target_net_rels {
                break;
            }
            let gray = k ^ (k >> 1);
            let b = (a + 1 + (gray >> 1)) % nb;
            if b == a {
                continue;
            }
            let sgn_b: i32 = if (gray & 1) == 0 { 1 } else { -1 };
            if b < a && sgn_a == sgn_b {
                continue;
            }
            let xb = fb.fb_points[b].0;
            let pb = SignedPlace::Base {
                col: b as u32,
                mult: sgn_b,
            };

            let m_ab = if sgn_b > 0 {
                alpha_plus[b]
            } else {
                alpha_minus[b]
            };
            let u1 = fneg(p, fadd(p, xa, xb, ops), ops);
            let u0 = fmul(p, xa, xb, ops);
            let v1 = m_ab;
            let v0 = fsub(p, ya, fmul(p, v1, xa, ops), ops);
            let q2 = fsub(p, curve.f[4], u1, ops);
            let q1 = fsub(p, fsub(p, curve.f[3], u0, ops), fmul(p, u1, q2, ops), ops);

            bucket.clear();
            let mut cands = Vec::new();
            {
                let inv_b_row = inv_cache.row_for_anchor(b, ops);
                for c in 0..nb {
                    if c == a || c == b {
                        continue;
                    }
                    let inv_cb = inv_b_row[c];
                    let tp = fmul(p, fsub(p, alpha_plus[c], m_ab, ops), inv_cb, ops);
                    let tm = fmul(p, fsub(p, alpha_minus[c], m_ab, ops), inv_cb, ops);
                    let (xc, yc) = fb.fb_points[c];
                    bucket.push_hit(tp, xc, yc, thr, &mut cands, ops);
                    if tm != tp {
                        bucket.push_hit(tm, xc, p - yc, thr, &mut cands, ops);
                    }
                }
            }

            let eval_vt = |t: u64, x: u64, ops: &mut OpCount| -> u64 {
                let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
                let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
                fadd(p, vx, fmul(p, t, ux, ops), ops)
            };

            let mut hit_buf = Vec::with_capacity(4);
            for &t_u32 in &cands {
                if deg1_count + quad_collisions >= target_net_rels {
                    break;
                }
                let t = t_u32 as u64;
                let nh = bucket.count_at(t);
                if nh > 3 {
                    continue;
                }
                let nl = 3 - nh;
                bucket.collect_hits_at(t, &mut hit_buf);

                let mut places = Vec::with_capacity(5);
                places.push(pa);
                places.push(pb);
                for &(hx, hy) in &hit_buf {
                    places.push(fb.classify_affine_point(hx, hy));
                }

                let mut is_quad_rel = None;
                if nl == 1 {
                    let t_sq = fsqr(p, t, ops);
                    let e1 = fsub(p, t_sq, q2, ops);
                    let r3 = fsub(p, e1, fadd(p, hit_buf[0].0, hit_buf[1].0, ops), ops);
                    let y3 = eval_vt(t, r3, ops);
                    places.push(fb.classify_affine_point(r3, y3));
                } else if nl == 2 {
                    let t_sq = fsqr(p, t, ops);
                    let e1 = fsub(p, t_sq, q2, ops);
                    let s = fsub(p, e1, hit_buf[0].0, ops);
                    let two_t_v1 = fdbl(p, fmul(p, t, v1, ops), ops);
                    let t2_u1 = fmul(p, t_sq, u1, ops);
                    let e2 = fsub(p, fsub(p, q1, two_t_v1, ops), t2_u1, ops);
                    let p23 = fsub(p, e2, fmul(p, hit_buf[0].0, s, ops), ops);
                    let disc = fsub(p, fsqr(p, s, ops), fdbl(p, fdbl(p, p23, ops), ops), ops);
                    // Zero-`fmul` Pellet-Stickelberger Jacobi prefilter:
                    let jac = jacobi_symbol_u64(disc, p, ops);
                    if jac < 0 {
                        if !collect_quad_collisions || max_lp < 1 {
                            continue;
                        }
                        let q_c1 = fneg(p, s, ops);
                        let q_c0 = p23;
                        let tu_1 = fadd(p, v1, fmul(p, t, fsub(p, u1, q_c1, ops), ops), ops);
                        let tu_0 = fadd(p, v0, fmul(p, t, fsub(p, u0, q_c0, ops), ops), ops);
                        let Some(q_pl) =
                            fb.classify_irreducible_quadratic(q_c0, q_c1, tu_0, tu_1, ops)
                        else {
                            continue;
                        };
                        if let SignedPlace::Quad1Lp { lp_id, .. } = q_pl {
                            is_quad_rel = Some(lp_id);
                        }
                        places.push(q_pl);
                    } else {
                        let (r2, r3) = if jac == 0 {
                            let root = fmul(p, s, tables.inv2, ops);
                            (root, root)
                        } else {
                            let sd = tables.sqrt_tab[disc as usize] as u64;
                            let r2 = fmul(p, fadd(p, s, sd, ops), tables.inv2, ops);
                            (r2, fsub(p, s, r2, ops))
                        };
                        let y2 = eval_vt(t, r2, ops);
                        let y3 = eval_vt(t, r3, ops);
                        places.push(fb.classify_affine_point(r2, y2));
                        places.push(fb.classify_affine_point(r3, y3));
                    }
                }

                if let Some(rel) = ZRelation::from_signed_places(fb, &places, 0, 0, max_lp, ops) {
                    if let Some(qid) = is_quad_rel {
                        use std::collections::btree_map::Entry;
                        match quad_first_seen.entry(qid) {
                            Entry::Vacant(v) => {
                                v.insert(Some(rel));
                            }
                            Entry::Occupied(mut o) => {
                                if let Some(first_rel) = o.get_mut().take() {
                                    rels.push(first_rel);
                                }
                                rels.push(rel);
                                quad_collisions += 1;
                            }
                        }
                    } else {
                        deg1_count += 1;
                        rels.push(rel);
                    }
                }
            }
        }
    }

    (rels, quad_collisions)
}

/// Frozen Round-3 (`R3-L3`) 1-Level `L(3 D_inf)` Zero-Walk Target Elimination Baseline
/// (uses full `PairwiseInvTable` and single-level `L(3 D_inf)` sections).
#[allow(clippy::too_many_arguments)]
pub fn decompose_frozen_r3_l3dinf_one_level(
    curve: &CurveG2,
    div: &DivisorG2,
    fb: &FactorBase,
    active_fb_mask: &[bool],
    active_lp_mask: &[bool],
    pair_inv: &PairwiseInvTable,
    tables: &FieldTables,
    t_mult: i64,
    rhs_mult: i64,
    want_rows: usize,
    ops: &mut OpCount,
) -> Vec<ZRelation> {
    let mut cache = LazyAnchorInvCache::new(curve.p, fb);
    let _ = pair_inv;
    decompose_r4_l2_algebraic_tree_internal(
        curve,
        div,
        fb,
        active_fb_mask,
        active_lp_mask,
        &mut cache,
        Some(pair_inv),
        tables,
        t_mult,
        rhs_mult,
        want_rows,
        false,
        ops,
    )
}

/// Lead R4-L2: 2-Level Deterministic Algebraic `L(4 D_inf)` / `1LP` Tree Target Descent!
///
/// Decomposes any generator or target divisor `div` into `B_known U L_known` with **`0` random
/// group-walk steps** even at `p = 8209, 16411` (`28`-bit `r`) via three pure-algebraic stages:
/// 1. **Level-1 Direct & `1LP`-Intermediate `L(3 D_inf)` Bucket Scan**: sweeps anchor slopes in
///    `2 fmul`/pt, returning immediate 1-level hits into `B_known U L_known` while queuing
///    `1LP` affine intermediates `Q_int = (x_*, y_*)` when 3 places are known and 1 is outside `L_known`.
/// 2. **Level-2 Point-Rooted Nagao Cubic Pencil Resolution (`div(y - v_pair - t u_pair) = 0`)**:
///    resolves queued `1LP` intermediates `Q_int = [(x_*, y_*) - inf]` into `B_known U L_known`
///    in `1` single `O(|B|)` bucket pass (`2 fmul`/pt) and cancels `Q_int` algebraically via
///    `ZRelation::linear_combine` (`0` group-law walks!).
/// 3. **`L(4 D_inf) = H^0(C_2, 8[inf] - D_target - P_a - P_b)` Quartic-Section Bucket Pencil**:
///    bucket-sieves `s_2(c)` across `C_{s_2}(x) = v_target(x) + (L_{ab}(x) + s_2(x - x_a)(x - x_b)) u_target(x)`
///    with zero-`fmul` Pellet Jacobi discriminant prefiltering on the degree-2 residual
///    `x^2 - s_{34} x + p_{34}` (`p_{34} = q_2 - p_{12} - s_{12} s_{34}`), feeding any 1-unknown
///    root directly into Level-2 resolution!
#[allow(clippy::too_many_arguments)]
pub fn decompose_r4_l2_two_level_algebraic_tree(
    curve: &CurveG2,
    div: &DivisorG2,
    fb: &FactorBase,
    active_fb_mask: &[bool],
    active_lp_mask: &[bool],
    inv_cache: &mut LazyAnchorInvCache,
    tables: &FieldTables,
    t_mult: i64,
    rhs_mult: i64,
    want_rows: usize,
    ops: &mut OpCount,
) -> Vec<ZRelation> {
    decompose_r4_l2_algebraic_tree_internal(
        curve,
        div,
        fb,
        active_fb_mask,
        active_lp_mask,
        inv_cache,
        None,
        tables,
        t_mult,
        rhs_mult,
        want_rows,
        true,
        ops,
    )
}

/// Pure-algebraic `L(4 D_inf) = H^0(C_2, 8[inf])` quartic-section target decomposition helper
/// (exposed for dedicated principal-divisor unit verification on `Jac(C_2)`!).
#[allow(clippy::too_many_arguments)]
pub fn decompose_l4dinf_quartic_pencil_only(
    curve: &CurveG2,
    div: &DivisorG2,
    fb: &FactorBase,
    active_fb_mask: &[bool],
    active_lp_mask: &[bool],
    tables: &FieldTables,
    t_mult: i64,
    rhs_mult: i64,
    want_rows: usize,
    ops: &mut OpCount,
) -> Vec<ZRelation> {
    let mut out = Vec::new();
    let mut inter = Vec::new();
    harvest_l4dinf_quartic_sections(
        curve,
        div,
        fb,
        active_fb_mask,
        active_lp_mask,
        tables,
        t_mult,
        rhs_mult,
        want_rows,
        &mut out,
        &mut inter,
        ops,
    );
    out
}

/// Level-2 algebraic point-rooted cubic pencil resolver for an affine `1LP` intermediate `(qx, qy)`:
/// finds a principal divisor `[(qx, qy) - inf] + P_a + P_{c1} + P_{c2} + P_{r3} = 0` with all 4
/// companion places in `B_known U L_known`!
#[allow(clippy::too_many_arguments)]
fn resolve_affine_intermediate_point_level2(
    curve: &CurveG2,
    qx: u64,
    qy: u64,
    fb: &FactorBase,
    active_indices: &[usize],
    active_fb_mask: &[bool],
    active_lp_mask: &[bool],
    inv_cache: &mut LazyAnchorInvCache,
    tables: &FieldTables,
    ops: &mut OpCount,
) -> Option<Vec<SignedPlace>> {
    if qy == 0 {
        return Some(Vec::new());
    }
    let p = curve.p;
    let na = active_indices.len();
    if na < 4 {
        return None;
    }

    let place_ok = |pl: SignedPlace| -> bool {
        match pl {
            SignedPlace::ZeroTorsion => true,
            SignedPlace::Base { col, .. } => {
                active_fb_mask.get(col as usize).copied().unwrap_or(false)
            }
            SignedPlace::Deg1Lp { lp_id, .. } | SignedPlace::Quad1Lp { lp_id, .. } => {
                active_lp_mask.get(lp_id as usize).copied().unwrap_or(false)
            }
            _ => false,
        }
    };

    // Batch-invert `(x_c - qx)` across active FB points ONCE (`1 finv`):
    let mut diffs_q = vec![0u64; na];
    for (idx, &c) in active_indices.iter().enumerate() {
        let xc = fb.fb_points[c].0;
        if xc != qx {
            diffs_q[idx] = fsub(p, xc, qx, ops);
        }
    }
    let mut inv_diffs_q = vec![0u64; na];
    batch_inv(p, &diffs_q, &mut inv_diffs_q, ops);

    // Precompute chord slopes `alpha_{+-}[idx] = (+- y_c - qy) * (x_c - qx)^{-1}`:
    let mut ap = vec![0u64; na];
    let mut am = vec![0u64; na];
    for (idx, &c) in active_indices.iter().enumerate() {
        if diffs_q[idx] == 0 {
            continue;
        }
        let yc = fb.fb_points[c].1;
        let iq = inv_diffs_q[idx];
        ap[idx] = fmul(p, fsub(p, yc, qy, ops), iq, ops);
        am[idx] = fneg(p, fmul(p, fadd(p, yc, qy, ops), iq, ops), ops);
    }

    let mut bucket = BucketSieveTable::new(p);
    let mut hit_buf = Vec::with_capacity(4);

    // Try up to 10 active anchors `b_pos` (`2 fmul`/pt bucket sweep per anchor):
    for (b_pos, &b_col) in active_indices.iter().enumerate().take(10) {
        if diffs_q[b_pos] == 0 {
            continue;
        }
        let xb = fb.fb_points[b_col].0;
        let u1 = fneg(p, fadd(p, qx, xb, ops), ops);
        let u0 = fmul(p, qx, xb, ops);
        let q2 = fsub(p, curve.f[4], u1, ops);
        let q1 = fsub(p, fsub(p, curve.f[3], u0, ops), fmul(p, u1, q2, ops), ops);

        for sgn_b in [1i32, -1i32] {
            let m_qb = if sgn_b > 0 { ap[b_pos] } else { am[b_pos] };
            let v1 = m_qb;
            let v0 = fsub(p, qy, fmul(p, v1, qx, ops), ops);
            let pb = SignedPlace::Base {
                col: b_col as u32,
                mult: sgn_b,
            };

            bucket.clear();
            let mut cands_multi = Vec::new();
            let mut cands_one = Vec::new();
            {
                let inv_b_row = inv_cache.row_for_anchor(b_col, ops);
                for (c_pos, &c_col) in active_indices.iter().enumerate() {
                    if c_pos == b_pos || diffs_q[c_pos] == 0 {
                        continue;
                    }
                    let inv_cb = inv_b_row[c_col];
                    let tp = fmul(p, fsub(p, ap[c_pos], m_qb, ops), inv_cb, ops);
                    let tm = fmul(p, fsub(p, am[c_pos], m_qb, ops), inv_cb, ops);
                    let (xc, yc) = fb.fb_points[c_col];
                    let prev_p = bucket.count_at(tp);
                    bucket.push_hit(tp, xc, yc, 1, &mut cands_one, ops);
                    if prev_p == 1 {
                        cands_multi.push(tp as u32);
                    }
                    if tm != tp {
                        let prev_m = bucket.count_at(tm);
                        bucket.push_hit(tm, xc, p - yc, 1, &mut cands_one, ops);
                        if prev_m == 1 {
                            cands_multi.push(tm as u32);
                        }
                    }
                }
            }

            let eval_vt = |t: u64, x: u64, ops: &mut OpCount| -> u64 {
                let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
                let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
                fadd(p, vx, fmul(p, t, ux, ops), ops)
            };

            // Check multi-hit (`nh >= 2`, zero-sqrt linear Vieta!) first:
            for &t_u32 in &cands_multi {
                let t = t_u32 as u64;
                let nh = bucket.count_at(t);
                if !(2..=3).contains(&nh) {
                    continue;
                }
                bucket.collect_hits_at(t, &mut hit_buf);
                let mut places = Vec::with_capacity(4);
                places.push(pb);
                for &(hx, hy) in &hit_buf {
                    places.push(fb.classify_affine_point(hx, hy));
                }
                if nh == 3 {
                    return Some(places);
                }
                let t_sq = fsqr(p, t, ops);
                let e1 = fsub(p, t_sq, q2, ops);
                let r3 = fsub(p, e1, fadd(p, hit_buf[0].0, hit_buf[1].0, ops), ops);
                let y3 = eval_vt(t, r3, ops);
                let pl3 = fb.classify_affine_point(r3, y3);
                if place_ok(pl3) {
                    places.push(pl3);
                    return Some(places);
                }
            }

            // Fallback within Level 2: `nh == 1` quadratic residual with Pellet Jacobi prefilter:
            for &t_u32 in cands_one.iter().take(48) {
                let t = t_u32 as u64;
                if bucket.count_at(t) != 1 {
                    continue;
                }
                bucket.collect_hits_at(t, &mut hit_buf);
                let t_sq = fsqr(p, t, ops);
                let e1 = fsub(p, t_sq, q2, ops);
                let s = fsub(p, e1, hit_buf[0].0, ops);
                let two_t_v1 = fdbl(p, fmul(p, t, v1, ops), ops);
                let t2_u1 = fmul(p, t_sq, u1, ops);
                let e2 = fsub(p, fsub(p, q1, two_t_v1, ops), t2_u1, ops);
                let p23 = fsub(p, e2, fmul(p, hit_buf[0].0, s, ops), ops);
                let disc = fsub(p, fsqr(p, s, ops), fdbl(p, fdbl(p, p23, ops), ops), ops);
                let jac = jacobi_symbol_u64(disc, p, ops);
                if jac < 0 {
                    continue;
                }
                let (r2, r3) = if jac == 0 {
                    let root = fmul(p, s, tables.inv2, ops);
                    (root, root)
                } else {
                    let sd = tables.sqrt_tab[disc as usize] as u64;
                    let r2 = fmul(p, fadd(p, s, sd, ops), tables.inv2, ops);
                    (r2, fsub(p, s, r2, ops))
                };
                let y2 = eval_vt(t, r2, ops);
                let y3 = eval_vt(t, r3, ops);
                let pl2 = fb.classify_affine_point(r2, y2);
                let pl3 = fb.classify_affine_point(r3, y3);
                if place_ok(pl2) && place_ok(pl3) {
                    return Some(vec![
                        pb,
                        fb.classify_affine_point(hit_buf[0].0, hit_buf[0].1),
                        pl2,
                        pl3,
                    ]);
                }
            }
        }
    }
    None
}

/// `L(4 D_inf) = H^0(C_2, 8[inf] - D_target - P_a - P_b)` 1-Parameter Quartic-Section Harvester!
#[allow(clippy::too_many_arguments)]
fn harvest_l4dinf_quartic_sections(
    curve: &CurveG2,
    div: &DivisorG2,
    fb: &FactorBase,
    active_fb_mask: &[bool],
    active_lp_mask: &[bool],
    tables: &FieldTables,
    t_mult: i64,
    rhs_mult: i64,
    want_rows: usize,
    out: &mut Vec<ZRelation>,
    queued_inter: &mut Vec<(Vec<SignedPlace>, (u64, u64))>,
    ops: &mut OpCount,
) {
    if div.deg != 2 || out.len() >= want_rows {
        return;
    }
    let p = curve.p;
    let (u0, u1) = (div.u[0], div.u[1]);
    let (v0, v1) = (div.v[0], div.v[1]);

    let active_indices: Vec<usize> = (0..fb.fb_points.len())
        .filter(|&c| active_fb_mask.get(c).copied().unwrap_or(true))
        .collect();
    let na = active_indices.len();
    if na < 6 {
        return;
    }

    let place_ok = |pl: SignedPlace| -> bool {
        match pl {
            SignedPlace::ZeroTorsion => true,
            SignedPlace::Base { col, .. } => {
                active_fb_mask.get(col as usize).copied().unwrap_or(false)
            }
            SignedPlace::Deg1Lp { lp_id, .. } | SignedPlace::Quad1Lp { lp_id, .. } => {
                active_lp_mask.get(lp_id as usize).copied().unwrap_or(false)
            }
            _ => false,
        }
    };

    let mut u_at = vec![0u64; na];
    let mut v_at = vec![0u64; na];
    for (idx, &c) in active_indices.iter().enumerate() {
        let xc = fb.fb_points[c].0;
        u_at[idx] = fadd(p, fmul(p, fadd(p, xc, u1, ops), xc, ops), u0, ops);
        v_at[idx] = fadd(p, fmul(p, v1, xc, ops), v0, ops);
    }
    let mut inv_u = vec![0u64; na];
    batch_inv(p, &u_at, &mut inv_u, ops);

    let mut kp = vec![0u64; na];
    let mut km = vec![0u64; na];
    for (idx, &c) in active_indices.iter().enumerate() {
        if u_at[idx] == 0 {
            continue;
        }
        let yc = fb.fb_points[c].1;
        kp[idx] = fmul(p, fsub(p, yc, v_at[idx], ops), inv_u[idx], ops);
        km[idx] = fneg(
            p,
            fmul(p, fadd(p, yc, v_at[idx], ops), inv_u[idx], ops),
            ops,
        );
    }

    let mut bucket = BucketSieveTable::new(p);
    let mut hit_buf = Vec::with_capacity(4);

    // Sweep anchor pairs `(a_pos, b_pos)` in `H^0(C_2, 8[inf] - D_target - P_a - P_b)`:
    for a_pos in 0..na.min(8) {
        if out.len() >= want_rows {
            break;
        }
        if u_at[a_pos] == 0 {
            continue;
        }
        let a_col = active_indices[a_pos];
        let xa = fb.fb_points[a_col].0;

        for b_pos in (a_pos + 1)..(a_pos + 7).min(na) {
            if out.len() >= want_rows {
                break;
            }
            if u_at[b_pos] == 0 {
                continue;
            }
            let b_col = active_indices[b_pos];
            let xb = fb.fb_points[b_col].0;
            let inv_ba = finv(p, fsub(p, xb, xa, ops), ops);

            // Batch-invert `(x_c - x_a)(x_c - x_b)` across `c_pos` once per `(a, b)`:
            let mut prod_ab = vec![0u64; na];
            for (c_pos, &c_col) in active_indices.iter().enumerate() {
                if c_pos == a_pos || c_pos == b_pos || u_at[c_pos] == 0 {
                    continue;
                }
                let xc = fb.fb_points[c_col].0;
                prod_ab[c_pos] = fmul(p, fsub(p, xc, xa, ops), fsub(p, xc, xb, ops), ops);
            }
            let mut inv_prod_ab = vec![0u64; na];
            batch_inv(p, &prod_ab, &mut inv_prod_ab, ops);

            // `A_4(x) = (x^2 + u1 x + u0)(x - xa)(x - xb) = x^4 + a3 x^3 + a2 x^2 + ...`:
            let sum_ab = fadd(p, xa, xb, ops);
            let prod_xab = fmul(p, xa, xb, ops);
            let a3 = fsub(p, u1, sum_ab, ops);
            let a2 = fsub(p, fadd(p, u0, prod_xab, ops), fmul(p, u1, sum_ab, ops), ops);

            for (sgn_a, sgn_b) in [(1i32, 1i32), (1, -1), (-1, 1), (-1, -1)] {
                if out.len() >= want_rows {
                    break;
                }
                let ka = if sgn_a > 0 { kp[a_pos] } else { km[a_pos] };
                let kb = if sgn_b > 0 { kp[b_pos] } else { km[b_pos] };
                let m_ab = fmul(p, fsub(p, kb, ka, ops), inv_ba, ops);
                let b_ab = fsub(p, ka, fmul(p, m_ab, xa, ops), ops);

                let pa = SignedPlace::Base {
                    col: a_col as u32,
                    mult: sgn_a,
                };
                let pb = SignedPlace::Base {
                    col: b_col as u32,
                    mult: sgn_b,
                };

                bucket.clear();
                let mut cands = Vec::new();
                for (c_pos, &c_col) in active_indices.iter().enumerate() {
                    if c_pos <= b_pos || prod_ab[c_pos] == 0 {
                        continue;
                    }
                    let (xc, yc) = fb.fb_points[c_col];
                    let l_at_c = fadd(p, fmul(p, m_ab, xc, ops), b_ab, ops);
                    let inv_pab = inv_prod_ab[c_pos];
                    let s2_p = fmul(p, fsub(p, kp[c_pos], l_at_c, ops), inv_pab, ops);
                    let s2_m = fmul(p, fsub(p, km[c_pos], l_at_c, ops), inv_pab, ops);
                    if s2_p != 0 {
                        bucket.push_hit(s2_p, xc, yc, 2, &mut cands, ops);
                    }
                    if s2_m != 0 && s2_m != s2_p {
                        bucket.push_hit(s2_m, xc, p - yc, 2, &mut cands, ops);
                    }
                }
                if cands.is_empty() {
                    continue;
                }

                let s2_vals: Vec<u64> = cands.iter().map(|&u| u as u64).collect();
                let mut inv_s2s = vec![0u64; s2_vals.len()];
                batch_inv(p, &s2_vals, &mut inv_s2s, ops);

                for (ci, &s2) in s2_vals.iter().enumerate() {
                    if out.len() >= want_rows {
                        break;
                    }
                    let nh = bucket.count_at(s2);
                    if !(2..=3).contains(&nh) {
                        continue;
                    }
                    bucket.collect_hits_at(s2, &mut hit_buf);
                    let inv_s2 = inv_s2s[ci];
                    let inv_s2_sq = fsqr(p, inv_s2, ops);

                    // `C_{s2}(x) = v_target(x) + (m_ab x + b_ab + s2(x - xa)(x - xb)) u_target(x)`
                    // `c3 = m_ab + s2 * (u1 - (xa + xb)) = m_ab + s2 * a3`
                    // `c2 = s2 * u0 + (m_ab - s2*(xa + xb))*u1 + (b_ab + s2*xa*xb)`:
                    let c3 = fadd(p, m_ab, fmul(p, s2, a3, ops), ops);
                    let q1_coeff = fsub(p, m_ab, fmul(p, s2, sum_ab, ops), ops);
                    let q0_coeff = fadd(p, b_ab, fmul(p, s2, prod_xab, ops), ops);
                    let c2 = fadd(
                        p,
                        fadd(p, fmul(p, s2, u0, ops), fmul(p, q1_coeff, u1, ops), ops),
                        q0_coeff,
                        ops,
                    );

                    let q3 = fsub(p, fdbl(p, fmul(p, c3, inv_s2, ops), ops), a3, ops);
                    let top6 = fmul(
                        p,
                        fadd(p, fsqr(p, c3, ops), fdbl(p, fmul(p, s2, c2, ops), ops), ops),
                        inv_s2_sq,
                        ops,
                    );
                    let q2_monic = fsub(p, fsub(p, top6, a2, ops), fmul(p, a3, q3, ops), ops);

                    let eval_c4 = |x: u64, ops: &mut OpCount| -> u64 {
                        let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
                        let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
                        let qx_val = fadd(
                            p,
                            fmul(p, fadd(p, fmul(p, s2, x, ops), q1_coeff, ops), x, ops),
                            q0_coeff,
                            ops,
                        );
                        fadd(p, vx, fmul(p, qx_val, ux, ops), ops)
                    };

                    if nh == 3 {
                        // 3 FB hits `(x_{c0}, x_{c1}, x_{c2})` => 4th root by linear Vieta `r4 = -q3 - x_{c0} - x_{c1} - x_{c2}`!
                        let sum3 = fadd(
                            p,
                            fadd(p, hit_buf[0].0, hit_buf[1].0, ops),
                            hit_buf[2].0,
                            ops,
                        );
                        let r4 = fsub(p, fneg(p, q3, ops), sum3, ops);
                        let y4 = eval_c4(r4, ops);
                        if fsqr(p, y4, ops) != curve.eval_f(r4, ops) {
                            continue;
                        }
                        let pl4 = fb.classify_affine_point(r4, y4);
                        let base_pl = [
                            pa,
                            pb,
                            fb.classify_affine_point(hit_buf[0].0, hit_buf[0].1),
                            fb.classify_affine_point(hit_buf[1].0, hit_buf[1].1),
                            fb.classify_affine_point(hit_buf[2].0, hit_buf[2].1),
                        ];
                        if place_ok(pl4) {
                            let mut all_pl = Vec::with_capacity(6);
                            all_pl.extend_from_slice(&base_pl);
                            all_pl.push(pl4);
                            if let Some(rel) =
                                ZRelation::from_signed_places(fb, &all_pl, t_mult, rhs_mult, 2, ops)
                            {
                                out.push(rel);
                            }
                        } else if queued_inter.len() < 24 && y4 != 0 {
                            queued_inter.push((base_pl.to_vec(), (r4, y4)));
                        }
                    } else {
                        // `nh == 2`: remaining quadratic `x^2 - s34 x + p34`!
                        let s12 = fadd(p, hit_buf[0].0, hit_buf[1].0, ops);
                        let p12 = fmul(p, hit_buf[0].0, hit_buf[1].0, ops);
                        let s34 = fsub(p, fneg(p, q3, ops), s12, ops);
                        let p34 = fsub(p, fsub(p, q2_monic, p12, ops), fmul(p, s12, s34, ops), ops);
                        let disc = fsub(p, fsqr(p, s34, ops), fdbl(p, fdbl(p, p34, ops), ops), ops);
                        let jac = jacobi_symbol_u64(disc, p, ops);
                        if jac < 0 {
                            continue;
                        }
                        let (r3, r4) = if jac == 0 {
                            let r = fmul(p, s34, tables.inv2, ops);
                            (r, r)
                        } else {
                            let sd = tables.sqrt_tab[disc as usize] as u64;
                            let r3 = fmul(p, fadd(p, s34, sd, ops), tables.inv2, ops);
                            (r3, fsub(p, s34, r3, ops))
                        };
                        let y3 = eval_c4(r3, ops);
                        let y4 = eval_c4(r4, ops);
                        if fsqr(p, y3, ops) != curve.eval_f(r3, ops)
                            || fsqr(p, y4, ops) != curve.eval_f(r4, ops)
                        {
                            continue;
                        }
                        let pl3 = fb.classify_affine_point(r3, y3);
                        let pl4 = fb.classify_affine_point(r4, y4);
                        let ok3 = place_ok(pl3);
                        let ok4 = place_ok(pl4);
                        let p_c0 = fb.classify_affine_point(hit_buf[0].0, hit_buf[0].1);
                        let p_c1 = fb.classify_affine_point(hit_buf[1].0, hit_buf[1].1);
                        if ok3 && ok4 {
                            if let Some(rel) = ZRelation::from_signed_places(
                                fb,
                                &[pa, pb, p_c0, p_c1, pl3, pl4],
                                t_mult,
                                rhs_mult,
                                2,
                                ops,
                            ) {
                                out.push(rel);
                            }
                        } else if ok3 && !ok4 && queued_inter.len() < 24 && y4 != 0 {
                            queued_inter.push((vec![pa, pb, p_c0, p_c1, pl3], (r4, y4)));
                        } else if !ok3 && ok4 && queued_inter.len() < 24 && y3 != 0 {
                            queued_inter.push((vec![pa, pb, p_c0, p_c1, pl4], (r3, y3)));
                        }
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn decompose_r4_l2_algebraic_tree_internal(
    curve: &CurveG2,
    div: &DivisorG2,
    fb: &FactorBase,
    active_fb_mask: &[bool],
    active_lp_mask: &[bool],
    inv_cache: &mut LazyAnchorInvCache,
    pair_inv_opt: Option<&PairwiseInvTable>,
    tables: &FieldTables,
    t_mult: i64,
    rhs_mult: i64,
    want_rows: usize,
    enable_two_level_tree: bool,
    ops: &mut OpCount,
) -> Vec<ZRelation> {
    let p = curve.p;
    let mut out = Vec::with_capacity(want_rows);
    if div.is_identity() || want_rows == 0 {
        return out;
    }
    if div.deg == 1 {
        let x1 = fneg(p, div.u[0], ops);
        let neg_y1 = fneg(p, div.v[0], ops);
        if neg_y1 == 0 {
            if let Some(rel) = ZRelation::from_signed_places(
                fb,
                &[SignedPlace::ZeroTorsion],
                t_mult,
                rhs_mult,
                0,
                ops,
            ) {
                out.push(rel);
            }
            return out;
        }
        let neg_pl = fb.classify_affine_point(x1, neg_y1);
        let direct_ok = match neg_pl {
            SignedPlace::Base { col, .. } => {
                active_fb_mask.get(col as usize).copied().unwrap_or(true)
            }
            SignedPlace::Deg1Lp { lp_id, .. } => {
                active_lp_mask.get(lp_id as usize).copied().unwrap_or(false)
            }
            _ => false,
        };
        if direct_ok {
            if let Some(rel) =
                ZRelation::from_signed_places(fb, &[neg_pl], t_mult, rhs_mult, 1, ops)
            {
                out.push(rel);
                return out;
            }
        }
        for (b_col, &(xb, yb)) in fb.fb_points.iter().enumerate() {
            if xb != x1 && active_fb_mask.get(b_col).copied().unwrap_or(true) {
                if let Some(pb_div) = curve.point_divisor(xb, yb, ops) {
                    let aug_div = curve.harley_add(div, &pb_div, ops);
                    if aug_div.deg == 2 {
                        let mut sub = decompose_r4_l2_algebraic_tree_internal(
                            curve,
                            &aug_div,
                            fb,
                            active_fb_mask,
                            active_lp_mask,
                            inv_cache,
                            pair_inv_opt,
                            tables,
                            t_mult,
                            rhs_mult,
                            want_rows,
                            enable_two_level_tree,
                            ops,
                        );
                        for rel in &mut sub {
                            if let Some(ex) =
                                rel.base_terms.iter_mut().find(|x| x.0 == (b_col as u32))
                            {
                                ex.1 += 1;
                            } else {
                                rel.base_terms.push((b_col as u32, 1));
                                rel.base_terms.sort_unstable_by_key(|x| x.0);
                            }
                            rel.base_terms.retain(|x| x.1 != 0);
                        }
                        return sub;
                    }
                }
            }
        }
        return out;
    }

    let (u0, u1) = (div.u[0], div.u[1]);
    let (v0, v1) = (div.v[0], div.v[1]);
    let q2 = fsub(p, curve.f[4], u1, ops);

    let active_indices: Vec<usize> = (0..fb.fb_points.len())
        .filter(|&c| active_fb_mask.get(c).copied().unwrap_or(true))
        .collect();
    if active_indices.len() < 4 {
        return out;
    }

    let mut u_at_fb = vec![0u64; active_indices.len()];
    let mut v_at_fb = vec![0u64; active_indices.len()];
    for (idx, &c) in active_indices.iter().enumerate() {
        let (xc, _) = fb.fb_points[c];
        u_at_fb[idx] = fadd(p, fmul(p, fadd(p, xc, u1, ops), xc, ops), u0, ops);
        v_at_fb[idx] = fadd(p, fmul(p, v1, xc, ops), v0, ops);
    }
    let mut inv_u_fb = vec![0u64; active_indices.len()];
    batch_inv(p, &u_at_fb, &mut inv_u_fb, ops);

    let mut kp = vec![0u64; active_indices.len()];
    let mut km = vec![0u64; active_indices.len()];
    for (idx, &c) in active_indices.iter().enumerate() {
        if u_at_fb[idx] == 0 {
            continue;
        }
        let yc = fb.fb_points[c].1;
        kp[idx] = fmul(p, fsub(p, yc, v_at_fb[idx], ops), inv_u_fb[idx], ops);
        km[idx] = fneg(
            p,
            fmul(p, fadd(p, yc, v_at_fb[idx], ops), inv_u_fb[idx], ops),
            ops,
        );
    }

    let place_admissible = |pl: SignedPlace| -> bool {
        match pl {
            SignedPlace::ZeroTorsion => true,
            SignedPlace::Base { col, .. } => {
                active_fb_mask.get(col as usize).copied().unwrap_or(false)
            }
            SignedPlace::Deg1Lp { lp_id, .. } | SignedPlace::Quad1Lp { lp_id, .. } => {
                active_lp_mask.get(lp_id as usize).copied().unwrap_or(false)
            }
            _ => false,
        }
    };

    let mut bucket = BucketSieveTable::new(p);
    let mut hit_buf = Vec::with_capacity(4);
    // Queued Level-1 `1LP` partial splits `(known_places, (qx, qy))` satisfying:
    // `D_target + sum(known_places) + [(qx, qy) - inf] == 0`:
    let mut queued_inter: Vec<(Vec<SignedPlace>, (u64, u64))> = Vec::new();

    let stage1_anchor_cap = if enable_two_level_tree {
        active_indices.len().min(12)
    } else {
        active_indices.len()
    };

    // Stage 1: Batched multi-hit (`nh >= 2`) `L(3 D_inf)` scan:
    for (a_pos, &a_col) in active_indices.iter().enumerate().take(stage1_anchor_cap) {
        if out.len() >= want_rows {
            break;
        }
        if u_at_fb[a_pos] == 0 {
            continue;
        }
        let xa = fb.fb_points[a_col].0;
        let xa_m_u1 = fsub(p, xa, u1, ops);

        for sgn_a in [1i32, -1i32] {
            if out.len() >= want_rows {
                break;
            }
            let ka = if sgn_a > 0 { kp[a_pos] } else { km[a_pos] };
            let pa = SignedPlace::Base {
                col: a_col as u32,
                mult: sgn_a,
            };

            bucket.clear();
            let mut cands = Vec::new();
            if let Some(pinv) = pair_inv_opt {
                for (c_pos, &c_col) in active_indices.iter().enumerate() {
                    if c_pos <= a_pos || u_at_fb[c_pos] == 0 {
                        continue;
                    }
                    let inv_ca = pinv.get(c_col, a_col);
                    let sp = fmul(p, fsub(p, kp[c_pos], ka, ops), inv_ca, ops);
                    let sm = fmul(p, fsub(p, km[c_pos], ka, ops), inv_ca, ops);
                    let (xc, yc) = fb.fb_points[c_col];
                    if sp != 0 {
                        bucket.push_hit(sp, xc, yc, 2, &mut cands, ops);
                    }
                    if sm != 0 && sm != sp {
                        bucket.push_hit(sm, xc, p - yc, 2, &mut cands, ops);
                    }
                }
            } else {
                let inv_a_row = inv_cache.row_for_anchor(a_col, ops);
                for (c_pos, &c_col) in active_indices.iter().enumerate() {
                    if c_pos <= a_pos || u_at_fb[c_pos] == 0 {
                        continue;
                    }
                    let inv_ca = inv_a_row[c_col];
                    let sp = fmul(p, fsub(p, kp[c_pos], ka, ops), inv_ca, ops);
                    let sm = fmul(p, fsub(p, km[c_pos], ka, ops), inv_ca, ops);
                    let (xc, yc) = fb.fb_points[c_col];
                    if sp != 0 {
                        bucket.push_hit(sp, xc, yc, 2, &mut cands, ops);
                    }
                    if sm != 0 && sm != sp {
                        bucket.push_hit(sm, xc, p - yc, 2, &mut cands, ops);
                    }
                }
            }
            if cands.is_empty() {
                continue;
            }

            let s_sq_vec: Vec<u64> = cands.iter().map(|&su| fsqr(p, su as u64, ops)).collect();
            let mut inv_s_sq = vec![0u64; s_sq_vec.len()];
            batch_inv(p, &s_sq_vec, &mut inv_s_sq, ops);

            for (ci, &s_u32) in cands.iter().enumerate() {
                if out.len() >= want_rows {
                    break;
                }
                let s = s_u32 as u64;
                let nh = bucket.count_at(s);
                if !(2..=3).contains(&nh) {
                    continue;
                }
                bucket.collect_hits_at(s, &mut hit_buf);
                let mut places = Vec::with_capacity(4);
                places.push(pa);
                for &(hx, hy) in &hit_buf {
                    places.push(fb.classify_affine_point(hx, hy));
                }

                if nh == 2 {
                    let num = fsub(p, 1, fdbl(p, fmul(p, s, ka, ops), ops), ops);
                    let e1 = fadd(p, xa_m_u1, fmul(p, num, inv_s_sq[ci], ops), ops);
                    let r3 = fsub(p, e1, fadd(p, hit_buf[0].0, hit_buf[1].0, ops), ops);
                    let sig = fadd(p, ka, fmul(p, s, fsub(p, r3, xa, ops), ops), ops);
                    let ur3 = fadd(p, fmul(p, fadd(p, r3, u1, ops), r3, ops), u0, ops);
                    let vr3 = fadd(p, fmul(p, v1, r3, ops), v0, ops);
                    let y3 = fadd(p, vr3, fmul(p, sig, ur3, ops), ops);
                    if fsqr(p, y3, ops) != curve.eval_f(r3, ops) {
                        continue;
                    }
                    let pl3 = fb.classify_affine_point(r3, y3);
                    if !place_admissible(pl3) {
                        if enable_two_level_tree && queued_inter.len() < 24 && y3 != 0 {
                            queued_inter.push((places, (r3, y3)));
                        }
                        continue;
                    }
                    places.push(pl3);
                }
                if let Some(rel) =
                    ZRelation::from_signed_places(fb, &places, t_mult, rhs_mult, 2, ops)
                {
                    out.push(rel);
                }
            }
        }
    }

    // Stage 2 (Lead R4-L2 ONLY): `L(4 D_inf)` 1-parameter quartic-section bucket harvest +
    // Level-2 algebraic tree resolution of `1LP` intermediates `Q_int`!
    if enable_two_level_tree && out.len() < want_rows {
        if queued_inter.is_empty() {
            harvest_l4dinf_quartic_sections(
                curve,
                div,
                fb,
                active_fb_mask,
                active_lp_mask,
                tables,
                t_mult,
                rhs_mult,
                want_rows,
                &mut out,
                &mut queued_inter,
                ops,
            );
        }

        // Resolve queued `1LP` intermediates `Q_int = (qx, qy)` via Level-2 point-rooted cubic pencil:
        for (known_l1_places, (qx, qy)) in &queued_inter {
            if out.len() >= want_rows {
                break;
            }
            if let Some(l2_places) = resolve_affine_intermediate_point_level2(
                curve,
                *qx,
                *qy,
                fb,
                &active_indices,
                active_fb_mask,
                active_lp_mask,
                inv_cache,
                tables,
                ops,
            ) {
                // Level 1: `D_target + sum(known_l1_places) + Q_int == 0`
                // Level 2: `Q_int + sum(l2_places) == 0`
                // Subtracting Level 2 from Level 1 cancels `Q_int`!
                let Some(rel_l1) =
                    ZRelation::from_signed_places(fb, known_l1_places, t_mult, rhs_mult, 4, ops)
                else {
                    continue;
                };
                let Some(rel_l2) = ZRelation::from_signed_places(fb, &l2_places, 0, 0, 4, ops)
                else {
                    continue;
                };
                let combined = rel_l1.linear_combine(1, &rel_l2, -1, ops);
                if !combined.base_terms.is_empty() || !combined.lp_terms.is_empty() {
                    out.push(combined);
                }
            }
        }
    }

    // Stage 3: Direct 1-dimensional `H^0(C_2, 6[inf] - D_target - P_a - P_b)` quadratic-cofactor
    // scan (with Level-2 `1LP` tree capture when 1 root is known and 1 root is intermediate!):
    for (a_pos, &a_col) in active_indices.iter().enumerate() {
        if out.len() >= want_rows {
            break;
        }
        if u_at_fb[a_pos] == 0 {
            continue;
        }
        let xa = fb.fb_points[a_col].0;
        let xa_m_u1 = fsub(p, xa, u1, ops);

        for sgn_a in [1i32, -1i32] {
            if out.len() >= want_rows {
                break;
            }
            let ka = if sgn_a > 0 { kp[a_pos] } else { km[a_pos] };
            let pa = SignedPlace::Base {
                col: a_col as u32,
                mult: sgn_a,
            };

            let mut pair_list: Vec<(usize, i32, u64, u64)> =
                Vec::with_capacity(active_indices.len() * 2);
            if let Some(pinv) = pair_inv_opt {
                for (b_pos, &b_col) in active_indices.iter().enumerate() {
                    if b_pos <= a_pos || u_at_fb[b_pos] == 0 {
                        continue;
                    }
                    let inv_ba = pinv.get(b_col, a_col);
                    let sp = fmul(p, fsub(p, kp[b_pos], ka, ops), inv_ba, ops);
                    if sp != 0 {
                        pair_list.push((b_col, 1, sp, fsqr(p, sp, ops)));
                    }
                    let sm = fmul(p, fsub(p, km[b_pos], ka, ops), inv_ba, ops);
                    if sm != 0 && sm != sp {
                        pair_list.push((b_col, -1, sm, fsqr(p, sm, ops)));
                    }
                }
            } else {
                let inv_a_row = inv_cache.row_for_anchor(a_col, ops);
                for (b_pos, &b_col) in active_indices.iter().enumerate() {
                    if b_pos <= a_pos || u_at_fb[b_pos] == 0 {
                        continue;
                    }
                    let inv_ba = inv_a_row[b_col];
                    let sp = fmul(p, fsub(p, kp[b_pos], ka, ops), inv_ba, ops);
                    if sp != 0 {
                        pair_list.push((b_col, 1, sp, fsqr(p, sp, ops)));
                    }
                    let sm = fmul(p, fsub(p, km[b_pos], ka, ops), inv_ba, ops);
                    if sm != 0 && sm != sp {
                        pair_list.push((b_col, -1, sm, fsqr(p, sm, ops)));
                    }
                }
            }
            if pair_list.is_empty() {
                continue;
            }

            let s2s: Vec<u64> = pair_list.iter().map(|x| x.3).collect();
            let mut inv_s2s = vec![0u64; s2s.len()];
            batch_inv(p, &s2s, &mut inv_s2s, ops);

            let mut local_inter: Vec<(Vec<SignedPlace>, (u64, u64))> = Vec::new();
            for (idx, &(b_col, sgn_b, s, _)) in pair_list.iter().enumerate() {
                if out.len() >= want_rows {
                    break;
                }
                let xb = fb.fb_points[b_col].0;
                let inv_s2 = inv_s2s[idx];
                let t0 = fsub(p, ka, fmul(p, s, xa, ops), ops);

                let num1 = fsub(p, 1, fdbl(p, fmul(p, s, ka, ops), ops), ops);
                let e1 = fadd(p, xa_m_u1, fmul(p, num1, inv_s2, ops), ops);
                let sig23 = fsub(p, e1, xb, ops);

                let two_s = fdbl(p, s, ops);
                let term_a = fmul(p, fmul(p, two_s, t0, ops), u1, ops);
                let term_b = fsqr(p, t0, ops);
                let term_c = fmul(p, two_s, v1, ops);
                let num2 = fsub(
                    p,
                    fadd(p, fadd(p, term_a, term_b, ops), term_c, ops),
                    q2,
                    ops,
                );
                let e2_4 = fadd(p, u0, fmul(p, num2, inv_s2, ops), ops);
                let pi23 = fsub(
                    p,
                    fsub(p, e2_4, fmul(p, xa, xb, ops), ops),
                    fmul(p, fadd(p, xa, xb, ops), sig23, ops),
                    ops,
                );

                let disc = fsub(
                    p,
                    fsqr(p, sig23, ops),
                    fdbl(p, fdbl(p, pi23, ops), ops),
                    ops,
                );
                let jac = if enable_two_level_tree {
                    jacobi_symbol_u64(disc, p, ops)
                } else {
                    tables.chi[disc as usize]
                };
                if jac < 0 {
                    continue;
                }
                let pb = SignedPlace::Base {
                    col: b_col as u32,
                    mult: sgn_b,
                };
                let (r2, r3) = if jac == 0 {
                    let r = fmul(p, sig23, tables.inv2, ops);
                    (r, r)
                } else {
                    let sd = tables.sqrt_tab[disc as usize] as u64;
                    let r2 = fmul(p, fadd(p, sig23, sd, ops), tables.inv2, ops);
                    (r2, fsub(p, sig23, r2, ops))
                };
                let eval_c = |x: u64, ops: &mut OpCount| -> u64 {
                    let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
                    let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
                    let lin = fadd(p, fmul(p, s, x, ops), t0, ops);
                    fadd(p, vx, fmul(p, lin, ux, ops), ops)
                };
                let y2 = eval_c(r2, ops);
                let y3 = eval_c(r3, ops);
                let pl2 = fb.classify_affine_point(r2, y2);
                let pl3 = fb.classify_affine_point(r3, y3);
                let ok2 = place_admissible(pl2);
                let ok3 = place_admissible(pl3);
                if ok2 && ok3 {
                    if let Some(rel) = ZRelation::from_signed_places(
                        fb,
                        &[pa, pb, pl2, pl3],
                        t_mult,
                        rhs_mult,
                        2,
                        ops,
                    ) {
                        out.push(rel);
                    }
                } else if enable_two_level_tree && local_inter.len() < 12 {
                    if ok2 && !ok3 && y3 != 0 {
                        local_inter.push((vec![pa, pb, pl2], (r3, y3)));
                    } else if !ok2 && ok3 && y2 != 0 {
                        local_inter.push((vec![pa, pb, pl3], (r2, y2)));
                    }
                }
            }

            if enable_two_level_tree && out.len() < want_rows {
                for (known_pl, (qx, qy)) in &local_inter {
                    if out.len() >= want_rows {
                        break;
                    }
                    if let Some(l2_places) = resolve_affine_intermediate_point_level2(
                        curve,
                        *qx,
                        *qy,
                        fb,
                        &active_indices,
                        active_fb_mask,
                        active_lp_mask,
                        inv_cache,
                        tables,
                        ops,
                    ) {
                        let Some(rel_l1) =
                            ZRelation::from_signed_places(fb, known_pl, t_mult, rhs_mult, 4, ops)
                        else {
                            continue;
                        };
                        let Some(rel_l2) =
                            ZRelation::from_signed_places(fb, &l2_places, 0, 0, 4, ops)
                        else {
                            continue;
                        };
                        out.push(rel_l1.linear_combine(1, &rel_l2, -1, ops));
                    }
                }
            }
        }
    }

    out
}
