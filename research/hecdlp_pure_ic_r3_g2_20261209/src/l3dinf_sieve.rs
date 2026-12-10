//! Lead R3-L3 (`g = 2`): Riemann-Roch `L(3 D_inf) = H^0(C_2, 6[inf])` Batched Zero-Walk
//! Algebraic Target Elimination + Projective `Quad-1LP` Collision Sieve
//! (alongside Frozen Round-2 Gray-Window Sieve & Individual-Inversion Exterior-Vieta).

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, FieldTables, OpCount, Rng64,
};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

const NONE_U32: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct BucketNode {
    param: u32,
    x: u32,
    y: u32,
    next: u32,
}

pub struct BucketSieveTable {
    head: Vec<u32>,
    cnt: Vec<u8>,
    nodes: Vec<BucketNode>,
}

impl BucketSieveTable {
    pub fn new(p: u64) -> Self {
        Self {
            head: vec![NONE_U32; p as usize],
            cnt: vec![0u8; p as usize],
            nodes: Vec::with_capacity((p as usize) * 2),
        }
    }

    #[inline]
    pub fn push_hit(
        &mut self,
        param: u64,
        x: u64,
        y: u64,
        thr: u8,
        cands: &mut Vec<u32>,
        ops: &mut OpCount,
    ) {
        ops.fadd += 3;
        let idx = self.nodes.len() as u32;
        let pi = param as usize;
        self.nodes.push(BucketNode {
            param: param as u32,
            x: x as u32,
            y: y as u32,
            next: self.head[pi],
        });
        self.head[pi] = idx;
        let c = &mut self.cnt[pi];
        *c += 1;
        if *c == thr {
            cands.push(param as u32);
        }
    }

    #[inline]
    pub fn count_at(&self, param: u64) -> usize {
        self.cnt[param as usize] as usize
    }

    #[inline]
    pub fn collect_hits_at(&self, param: u64, out: &mut Vec<(u64, u64)>) {
        out.clear();
        let mut cur = self.head[param as usize];
        while cur != NONE_U32 {
            let n = self.nodes[cur as usize];
            out.push((n.x as u64, n.y as u64));
            cur = n.next;
        }
    }

    #[inline]
    pub fn clear(&mut self) {
        for n in &self.nodes {
            let pi = n.param as usize;
            self.head[pi] = NONE_U32;
            self.cnt[pi] = 0;
        }
        self.nodes.clear();
    }
}

pub struct PairwiseInvTable {
    pub nb: usize,
    pub inv_dx: Vec<u64>,
}

impl PairwiseInvTable {
    pub fn new_cold(p: u64, fb: &FactorBase, ops: &mut OpCount) -> Self {
        let nb = fb.fb_points.len();
        let mut pairs = Vec::with_capacity(nb * nb.saturating_sub(1) / 2);
        for i in 0..nb {
            for j in 0..i {
                pairs.push(fsub(p, fb.fb_points[i].0, fb.fb_points[j].0, ops));
            }
        }
        let mut invs = vec![0u64; pairs.len()];
        batch_inv(p, &pairs, &mut invs, ops);

        let mut inv_dx = vec![0u64; nb * nb];
        let mut k = 0usize;
        for i in 0..nb {
            for j in 0..i {
                let v = invs[k];
                k += 1;
                inv_dx[i * nb + j] = v;
                inv_dx[j * nb + i] = fneg(p, v, ops);
            }
        }
        Self { nb, inv_dx }
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> u64 {
        self.inv_dx[i * self.nb + j]
    }
}

/// Frozen Round-2 (`R2-L3`) Gray-window sieve (`deg1_only` when `collect_quad_collisions == false`).
///
/// When `collect_quad_collisions == true` (**Lead R3-L3 Projective `Quad-1LP` Sieve**),
/// `target_deg1_rels` strictly counts degree-1 relations (`0LP + Deg1-1LP + Deg1-2LP`) so the
/// degree-1 2-core is never diluted, WHILE projective `Quad-1LP` irreducible quadratic cofactors
/// are tracked in a two-hit collision filter so colliding `Quad-1LP` prime divisors enter the
/// 2-core without singleton bloat!
#[allow(clippy::too_many_arguments)]
pub fn collect_gray_or_projective_quad_sieve_relations(
    curve: &CurveG2,
    fb: &mut FactorBase,
    pair_inv: &PairwiseInvTable,
    tables: &FieldTables,
    max_lp: usize,
    collect_quad_collisions: bool,
    target_deg1_rels: usize,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Vec<ZRelation>, usize, u64) {
    let p = curve.p;
    let nb = fb.fb_points.len();
    if nb < 4 {
        return (Vec::new(), 0, 0);
    }
    let thr = (3 - max_lp.min(2)) as u8;
    let mut bucket = BucketSieveTable::new(p);
    let mut rels = Vec::with_capacity(target_deg1_rels + 64);
    let mut deg1_count = 0usize;
    let mut quad_collisions = 0usize;
    let mut families_sieved = 0u64;

    // Stash first-seen `Quad-1LP` projective relations keyed by `lp_id`, emitting BOTH
    // the first relation and any subsequent colliding relation as soon as a 2nd hit arrives!
    let mut quad_first_seen: std::collections::BTreeMap<u32, Option<ZRelation>> =
        std::collections::BTreeMap::new();

    let mut alpha_plus = vec![0u64; nb];
    let mut alpha_minus = vec![0u64; nb];
    let start_a = (rng.next_u64() as usize) % nb;

    for step_a in 0..(nb * 2) {
        if deg1_count + quad_collisions >= target_deg1_rels {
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

        for c in 0..nb {
            if c == a {
                continue;
            }
            let yc = fb.fb_points[c].1;
            let inv_ca = pair_inv.get(c, a);
            alpha_plus[c] = fmul(p, fsub(p, yc, ya, ops), inv_ca, ops);
            alpha_minus[c] = fneg(p, fmul(p, fadd(p, yc, ya, ops), inv_ca, ops), ops);
        }

        let window_limit = (nb * 2).min(64);
        for k in 0..window_limit {
            if deg1_count + quad_collisions >= target_deg1_rels {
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
            families_sieved += 1;
            let mut cands = Vec::new();

            for c in 0..nb {
                if c == a || c == b {
                    continue;
                }
                let inv_cb = pair_inv.get(c, b);
                let tp = fmul(p, fsub(p, alpha_plus[c], m_ab, ops), inv_cb, ops);
                let tm = fmul(p, fsub(p, alpha_minus[c], m_ab, ops), inv_cb, ops);
                let (xc, yc) = fb.fb_points[c];
                bucket.push_hit(tp, xc, yc, thr, &mut cands, ops);
                if tm != tp {
                    bucket.push_hit(tm, xc, p - yc, thr, &mut cands, ops);
                }
            }

            let eval_vt = |t: u64, x: u64, ops: &mut OpCount| -> u64 {
                let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
                let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
                fadd(p, vx, fmul(p, t, ux, ops), ops)
            };

            let mut hit_buf = Vec::with_capacity(4);
            for &t_u32 in &cands {
                if deg1_count + quad_collisions >= target_deg1_rels {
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
                    let chi = tables.chi[disc as usize];
                    if chi < 0 {
                        if !collect_quad_collisions || max_lp < 1 {
                            continue;
                        }
                        let q_c1 = fneg(p, s, ops);
                        let q_c0 = p23;
                        let tu_1 = fadd(p, v1, fmul(p, t, fsub(p, u1, q_c1, ops), ops), ops);
                        let tu_0 = fadd(p, v0, fmul(p, t, fsub(p, u0, q_c0, ops), ops), ops);
                        let Some(q_pl) =
                            fb.classify_irreducible_quadratic(q_c0, q_c1, tu_0, tu_1, tables, ops)
                        else {
                            continue;
                        };
                        if let SignedPlace::Quad1Lp { lp_id, .. } = q_pl {
                            is_quad_rel = Some(lp_id);
                        }
                        places.push(q_pl);
                    } else {
                        let (r2, r3) = if chi == 0 {
                            let root = fmul(p, s, tables.inv2, ops);
                            (root, root)
                        } else {
                            let sd = tables.sqrt_tab[disc as usize] as u64;
                            let r2 = fmul(p, fadd(p, s, sd, ops), tables.inv2, ops);
                            let r3 = fsub(p, s, r2, ops);
                            (r2, r3)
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

    (rels, quad_collisions, families_sieved)
}

/// Frozen Round-2 (`R2-L3`) Zero-Walk Exterior-Vieta Cubic Target Decomposition
/// (uses individual `finv(s^2)` per `nh == 2` bucket collision and requires `nh >= 2`).
#[allow(clippy::too_many_arguments)]
pub fn decompose_frozen_r2_exterior_vieta(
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
    let p = curve.p;
    let mut out = Vec::with_capacity(want_rows);
    if div.is_identity() || want_rows == 0 {
        return out;
    }
    if div.deg == 1 {
        return decompose_deg1_divisor_zero_walk(
            curve,
            div,
            fb,
            active_fb_mask,
            active_lp_mask,
            pair_inv,
            tables,
            t_mult,
            rhs_mult,
            want_rows,
            false,
            ops,
        );
    }

    let (u0, u1) = (div.u[0], div.u[1]);
    let (v0, v1) = (div.v[0], div.v[1]);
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

    let mut bucket = BucketSieveTable::new(p);
    let mut hit_buf = Vec::with_capacity(4);

    for (a_pos, &a_col) in active_indices.iter().enumerate() {
        if out.len() >= want_rows {
            break;
        }
        if u_at_fb[a_pos] == 0 {
            continue;
        }
        let xa = fb.fb_points[a_col].0;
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
            for (c_pos, &c_col) in active_indices.iter().enumerate() {
                if c_pos == a_pos || u_at_fb[c_pos] == 0 {
                    continue;
                }
                let inv_ca = pair_inv.get(c_col, a_col);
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

            for &s_u32 in &cands {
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
                    let inv_s2 = finv(p, fsqr(p, s, ops), ops);
                    let num = fsub(p, 1, fdbl(p, fmul(p, s, ka, ops), ops), ops);
                    let e1 = fadd(p, fsub(p, xa, u1, ops), fmul(p, num, inv_s2, ops), ops);
                    let r3 = fsub(p, e1, fadd(p, hit_buf[0].0, hit_buf[1].0, ops), ops);
                    let sig = fadd(p, ka, fmul(p, s, fsub(p, r3, xa, ops), ops), ops);
                    let ur3 = fadd(p, fmul(p, fadd(p, r3, u1, ops), r3, ops), u0, ops);
                    let vr3 = fadd(p, fmul(p, v1, r3, ops), v0, ops);
                    let y3 = fadd(p, vr3, fmul(p, sig, ur3, ops), ops);
                    if fsqr(p, y3, ops) != curve.eval_f(r3, ops) {
                        continue;
                    }
                    let pl3 = fb.classify_affine_point(r3, y3);
                    let ok = match pl3 {
                        SignedPlace::ZeroTorsion => true,
                        SignedPlace::Base { col, .. } => active_fb_mask[col as usize],
                        SignedPlace::Deg1Lp { lp_id, .. } => {
                            active_lp_mask.get(lp_id as usize).copied().unwrap_or(false)
                        }
                        _ => false,
                    };
                    if !ok {
                        continue;
                    }
                    places.push(pl3);
                }
                let _ = tables;
                if let Some(rel) =
                    ZRelation::from_signed_places(fb, &places, t_mult, rhs_mult, 1, ops)
                {
                    out.push(rel);
                }
            }
        }
    }
    out
}

/// Lead R3-L3 Part A: Riemann-Roch `L(3 D_inf) = H^0(C_2, 6[inf] - D_target)` Batched Zero-Walk
/// Algebraic Target Elimination (`0` random-walk Cantor/Harley steps up to `p = 4099`!).
///
/// 1. Batch-inverts `s` across multi-hit (`nh >= 2`) sections (`1 finv` per anchor batch instead
///    of individual `finv(s^2)` per candidate!).
/// 2. When small sub-`sqrt(r)` factor bases at large `p` (e.g. `p = 4099`) have fewer `nh >= 2`
///    triple alignments, directly evaluates 1-dimensional Riemann-Roch sections
///    `H^0(C_2, 6[inf] - D_target - P_a - P_b)` (`dim = 1`!) with batched `s^{-2}` inversion,
///    extracting the exact degree-2 residual `x^2 - sigma_{23} x + pi_{23}` and decomposing
///    into `B_2core U L_2core` (both split `Deg1-2LP` and `Quad-1LP` prime divisors!).
#[allow(clippy::too_many_arguments)]
pub fn decompose_target_riemann_roch_l3dinf_zero_walk(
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
    let p = curve.p;
    let mut out = Vec::with_capacity(want_rows);
    if div.is_identity() || want_rows == 0 {
        return out;
    }
    if div.deg == 1 {
        return decompose_deg1_divisor_zero_walk(
            curve,
            div,
            fb,
            active_fb_mask,
            active_lp_mask,
            pair_inv,
            tables,
            t_mult,
            rhs_mult,
            want_rows,
            true,
            ops,
        );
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

    // Stage 1: Batched multi-hit (`nh >= 2`, `0LP`/`1LP`) `L(3 D_inf)` elimination (`1 finv`/anchor):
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

            bucket.clear();
            let mut cands = Vec::new();
            for (c_pos, &c_col) in active_indices.iter().enumerate() {
                if c_pos <= a_pos || u_at_fb[c_pos] == 0 {
                    continue;
                }
                let inv_ca = pair_inv.get(c_col, a_col);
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
                        continue;
                    }
                    places.push(pl3);
                }
                if let Some(rel) =
                    ZRelation::from_signed_places(fb, &places, t_mult, rhs_mult, 1, ops)
                {
                    out.push(rel);
                }
            }
        }
    }

    // Stage 2: Direct 1-dimensional `H^0(C_2, 3 D_inf - D_target - P_a - P_b)` quadratic-cofactor
    // `2LP` / `Quad-1LP` zero-walk elimination (guarantees `0` walk steps even at `p = 4099`!):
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
            for (b_pos, &b_col) in active_indices.iter().enumerate() {
                if b_pos <= a_pos || u_at_fb[b_pos] == 0 {
                    continue;
                }
                let inv_ba = pair_inv.get(b_col, a_col);
                let sp = fmul(p, fsub(p, kp[b_pos], ka, ops), inv_ba, ops);
                if sp != 0 {
                    pair_list.push((b_col, 1, sp, fsqr(p, sp, ops)));
                }
                let sm = fmul(p, fsub(p, km[b_pos], ka, ops), inv_ba, ops);
                if sm != 0 && sm != sp {
                    pair_list.push((b_col, -1, sm, fsqr(p, sm, ops)));
                }
            }
            if pair_list.is_empty() {
                continue;
            }

            let s2s: Vec<u64> = pair_list.iter().map(|x| x.3).collect();
            let mut inv_s2s = vec![0u64; s2s.len()];
            batch_inv(p, &s2s, &mut inv_s2s, ops);

            for (idx, &(b_col, sgn_b, s, _)) in pair_list.iter().enumerate() {
                if out.len() >= want_rows {
                    break;
                }
                let xb = fb.fb_points[b_col].0;
                let inv_s2 = inv_s2s[idx];
                let t0 = fsub(p, ka, fmul(p, s, xa, ops), ops);

                // `sigma_{23} = (x_a - u_1) + (1 - 2*s*ka)*s^{-2} - x_b`:
                let num1 = fsub(p, 1, fdbl(p, fmul(p, s, ka, ops), ops), ops);
                let e1 = fadd(p, xa_m_u1, fmul(p, num1, inv_s2, ops), ops);
                let sig23 = fsub(p, e1, xb, ops);

                // `e2^{(4)} = u0 + (2*s*t0*u1 + t0^2 + 2*s*v1 - q2) * s^{-2}`:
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
                let chi = tables.chi[disc as usize];
                let pb = SignedPlace::Base {
                    col: b_col as u32,
                    mult: sgn_b,
                };

                if chi < 0 {
                    // Check if irreducible quadratic `Q_2(x) = x^2 - sig23*x + pi23` is ALREADY
                    // an active 2-core `Quad-1LP` vertex in `fb`:
                    let q_c1 = fneg(p, sig23, ops);
                    let q_c0 = pi23;
                    let d1_c = fsub(p, u1, q_c1, ops);
                    let d0_c = fsub(p, u0, q_c0, ops);
                    let sd1 = fmul(p, s, d1_c, ops);
                    let w1 = fadd(
                        p,
                        v1,
                        fsub(
                            p,
                            fadd(p, fmul(p, s, d0_c, ops), fmul(p, t0, d1_c, ops), ops),
                            fmul(p, sd1, q_c1, ops),
                            ops,
                        ),
                        ops,
                    );
                    let w0 = fadd(
                        p,
                        v0,
                        fsub(p, fmul(p, t0, d0_c, ops), fmul(p, sd1, q_c0, ops), ops),
                        ops,
                    );
                    if let Some(q_pl) =
                        fb.lookup_existing_irreducible_quadratic(q_c0, q_c1, w0, w1, ops)
                    {
                        if place_admissible(q_pl) {
                            if let Some(rel) = ZRelation::from_signed_places(
                                fb,
                                &[pa, pb, q_pl],
                                t_mult,
                                rhs_mult,
                                1,
                                ops,
                            ) {
                                out.push(rel);
                            }
                        }
                    }
                } else {
                    let (r2, r3) = if chi == 0 {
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
                    if place_admissible(pl2) && place_admissible(pl3) {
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
                    }
                }
            }
        }
    }

    out
}

#[allow(clippy::too_many_arguments)]
fn decompose_deg1_divisor_zero_walk(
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
    use_r3_l3: bool,
    ops: &mut OpCount,
) -> Vec<ZRelation> {
    let p = curve.p;
    let mut out = Vec::with_capacity(want_rows);
    let x1 = fneg(p, div.u[0], ops);
    let neg_y1 = fneg(p, div.v[0], ops);
    if neg_y1 == 0 {
        if let Some(rel) =
            ZRelation::from_signed_places(fb, &[SignedPlace::ZeroTorsion], t_mult, rhs_mult, 0, ops)
        {
            out.push(rel);
        }
        return out;
    }
    let neg_pl = fb.classify_affine_point(x1, neg_y1);
    match neg_pl {
        SignedPlace::Base { col, .. }
            if active_fb_mask.get(col as usize).copied().unwrap_or(true) =>
        {
            if let Some(rel) =
                ZRelation::from_signed_places(fb, &[neg_pl], t_mult, rhs_mult, 0, ops)
            {
                out.push(rel);
                return out;
            }
        }
        SignedPlace::Deg1Lp { lp_id, .. }
            if active_lp_mask.get(lp_id as usize).copied().unwrap_or(false) =>
        {
            if let Some(rel) =
                ZRelation::from_signed_places(fb, &[neg_pl], t_mult, rhs_mult, 1, ops)
            {
                out.push(rel);
                return out;
            }
        }
        _ => {}
    }

    for (b_col, &(xb, yb)) in fb.fb_points.iter().enumerate() {
        if xb != x1 && active_fb_mask.get(b_col).copied().unwrap_or(true) {
            if let Some(pb_div) = curve.point_divisor(xb, yb, ops) {
                let aug_div = curve.harley_add(div, &pb_div, ops);
                if aug_div.deg == 2 {
                    let mut sub_rels = if use_r3_l3 {
                        decompose_target_riemann_roch_l3dinf_zero_walk(
                            curve,
                            &aug_div,
                            fb,
                            active_fb_mask,
                            active_lp_mask,
                            pair_inv,
                            tables,
                            t_mult,
                            rhs_mult,
                            want_rows,
                            ops,
                        )
                    } else {
                        decompose_frozen_r2_exterior_vieta(
                            curve,
                            &aug_div,
                            fb,
                            active_fb_mask,
                            active_lp_mask,
                            pair_inv,
                            tables,
                            t_mult,
                            rhs_mult,
                            want_rows,
                            ops,
                        )
                    };
                    for rel in &mut sub_rels {
                        if let Some(ex) = rel.base_terms.iter_mut().find(|x| x.0 == (b_col as u32))
                        {
                            ex.1 += 1;
                        } else {
                            rel.base_terms.push((b_col as u32, 1));
                            rel.base_terms.sort_unstable_by_key(|x| x.0);
                        }
                        rel.base_terms.retain(|x| x.1 != 0);
                    }
                    sub_rels.retain(|r| {
                        !r.base_terms.is_empty()
                            || !r.lp_terms.is_empty()
                            || r.t_mult != 0
                            || r.rhs_mult != 0
                    });
                    return sub_rels;
                }
            }
        }
    }
    out
}
