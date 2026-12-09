//! Lead R2-L3: Rank-1 Gray-Code / Shared-Anchor Difference-Stepped Sieve Amortization
//! (`<= 2 fmul` per FB point!) + Genus-2 3-Divisor Resultant / Exterior-Vieta Cubic
//! Relation Generator `C_{s, t}(x) = v_1(x) + (s*x + t)*u_1(x)` (`D_1 + D_2 + D_3 = 0`)
//! eliminating `y` directly across divisor triples with ZERO Jacobian walk steps!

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

/// Precomputed pairwise inverse-difference matrix `inv_dx[i * B + j] = (x_i - x_j)^{-1} mod p`
/// over the factor base `B`, built in ONE single Montgomery batch inversion (`1 finv + 3*C(B,2) fmul`),
/// enabling Gray-code / sliding-window family stepping at `2 fmul + 2 fadd` per FB point!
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

/// Lead R2-L3 Part A: Rank-1 Gray-Code / Shared-Anchor Sliding-Window Sieve (`<= 2 fmul`/FB point!).
///
/// Holds anchor `P_a = (x_a, s_a y_a)` fixed across a Gray-stepped window of second points `P_b`,
/// precomputing `alpha_+[c] = (y_c - y_a)/(x_c - x_a)` and `alpha_-[c] = (-y_c - y_a)/(x_c - x_a)`
/// once per anchor so every window family updates at `2 fmul + 2 fadd` per FB element with ZERO
/// polynomial Horner evaluations and ZERO per-family inversions!
#[allow(clippy::too_many_arguments)]
pub fn collect_gray_window_sieve_relations(
    curve: &CurveG2,
    fb: &mut FactorBase,
    pair_inv: &PairwiseInvTable,
    tables: &FieldTables,
    max_lp: usize,
    allow_quad_lp: bool,
    target_rels: usize,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Vec<ZRelation>, u64) {
    let p = curve.p;
    let nb = fb.fb_points.len();
    if nb < 4 {
        return (Vec::new(), 0);
    }
    let thr = (3 - max_lp.min(2)) as u8;
    let mut bucket = BucketSieveTable::new(p);
    let mut rels = Vec::with_capacity(target_rels + 16);
    let mut families_sieved = 0u64;

    let mut alpha_plus = vec![0u64; nb];
    let mut alpha_minus = vec![0u64; nb];
    let start_a = (rng.next_u64() as usize) % nb;

    for step_a in 0..(nb * 2) {
        if rels.len() >= target_rels {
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

        // Precompute anchor slopes once for the entire sliding window over `b`:
        for c in 0..nb {
            if c == a {
                continue;
            }
            let yc = fb.fb_points[c].1;
            let inv_ca = pair_inv.get(c, a);
            alpha_plus[c] = fmul(p, fsub(p, yc, ya, ops), inv_ca, ops);
            alpha_minus[c] = fneg(p, fmul(p, fadd(p, yc, ya, ops), inv_ca, ops), ops);
        }

        // Gray-code ordered traversal `g = k ^ (k >> 1)` across `b` and sign bits:
        let window_limit = (nb * 2).min(64);
        for k in 0..window_limit {
            if rels.len() >= target_rels {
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

            // Hot inner loop: ONLY `2 fmul + 2 fadd` per factor-base element!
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

            for &t_u32 in &cands {
                if rels.len() >= target_rels {
                    break;
                }
                let t = t_u32 as u64;
                let nh = bucket.cnt[t as usize] as usize;
                if nh > 3 {
                    continue;
                }
                let nl = 3 - nh;
                let mut places = Vec::with_capacity(5);
                places.push(pa);
                places.push(pb);

                let mut base_xs = [0u64; 3];
                let mut cur = bucket.head[t as usize];
                let mut idx = 0usize;
                while cur != NONE_U32 {
                    let node = bucket.nodes[cur as usize];
                    base_xs[idx] = node.x as u64;
                    places.push(fb.classify_affine_point(node.x as u64, node.y as u64));
                    idx += 1;
                    cur = node.next;
                }

                if nl == 1 {
                    let t_sq = fsqr(p, t, ops);
                    let e1 = fsub(p, t_sq, q2, ops);
                    let r3 = fsub(p, e1, fadd(p, base_xs[0], base_xs[1], ops), ops);
                    let y3 = eval_vt(t, r3, ops);
                    places.push(fb.classify_affine_point(r3, y3));
                } else if nl == 2 {
                    let t_sq = fsqr(p, t, ops);
                    let e1 = fsub(p, t_sq, q2, ops);
                    let s = fsub(p, e1, base_xs[0], ops);
                    let two_t_v1 = fdbl(p, fmul(p, t, v1, ops), ops);
                    let t2_u1 = fmul(p, t_sq, u1, ops);
                    let e2 = fsub(p, fsub(p, q1, two_t_v1, ops), t2_u1, ops);
                    let p23 = fsub(p, e2, fmul(p, base_xs[0], s, ops), ops);
                    let disc = fsub(p, fsqr(p, s, ops), fdbl(p, fdbl(p, p23, ops), ops), ops);
                    let chi = tables.chi[disc as usize];
                    if chi < 0 {
                        if !allow_quad_lp || max_lp < 1 {
                            continue;
                        }
                        // Irreducible quadratic cofactor `Q_2(x) = x^2 - s*x + p23` (`Quad-1LP`!):
                        let q_c1 = fneg(p, s, ops);
                        let q_c0 = p23;
                        // w(x) = v_t(x) mod Q_2(x) = (v1 + t*u1 - t*q_c1)*x + (v0 + t*u0 - t*q_c0)
                        let tu_1 = fadd(p, v1, fmul(p, t, fsub(p, u1, q_c1, ops), ops), ops);
                        let tu_0 = fadd(p, v0, fmul(p, t, fsub(p, u0, q_c0, ops), ops), ops);
                        if let Some(q_pl) =
                            fb.classify_irreducible_quadratic(q_c0, q_c1, tu_0, tu_1, tables, ops)
                        {
                            places.push(q_pl);
                        } else {
                            continue;
                        }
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
                    rels.push(rel);
                }
            }
        }
    }

    (rels, families_sieved)
}

/// Lead R2-L3 Part B (Genus-2 Specific Algebraic Module):
/// 3-Divisor Resultant / Exterior-Vieta Cubic Decomposition `C_{s, t}(x) = v_1(x) + (s*x + t)*u_1(x)`!
///
/// Eliminates `y` directly across divisor triples `D_target + D_2 + D_3 = div(C_{s, t}(x) - y) = 0`
/// over the `p^2`-dimensional cubic space `H^0(C_2, 6[inf] - D_1)`, decomposing ANY target or
/// generator divisor `D_1 = [u_1, v_1]` into a `Z`-linear combination over an active subset
/// of the factor base `B` (`|B| = o(sqrt(r))`) with **ZERO Jacobian group-walk steps**!
#[allow(clippy::too_many_arguments)]
pub fn decompose_divisor_exterior_vieta_cubic(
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
        // Otherwise lift `div` to degree 2 via `aug_div = div + P_b` for an active FB point `P_b` (`x_b != x1`),
        // decompose `aug_div` (`-aug_div = Q_1 + Q_2 + Q_3`), and add `+P_b` so `P_b - aug_div == -div`!
        for (b_col, &(xb, yb)) in fb.fb_points.iter().enumerate() {
            if xb != x1 && active_fb_mask.get(b_col).copied().unwrap_or(true) {
                if let Some(pb_div) = curve.point_divisor(xb, yb, ops) {
                    let aug_div = curve.harley_add(div, &pb_div, ops);
                    if aug_div.deg == 2 {
                        let mut sub_rels = decompose_divisor_exterior_vieta_cubic(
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
                        );
                        for rel in &mut sub_rels {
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
        return out;
    }

    let (u0, u1) = (div.u[0], div.u[1]);
    let (v0, v1) = (div.v[0], div.v[1]);
    let q2 = fsub(p, curve.f[4], u1, ops);
    let q1 = fsub(p, fsub(p, curve.f[3], u0, ops), fmul(p, u1, q2, ops), ops);

    // Restrict to active 2-core FB columns so bridge rows never peel away:
    let active_indices: Vec<usize> = (0..fb.fb_points.len())
        .filter(|&c| active_fb_mask.get(c).copied().unwrap_or(true))
        .collect();
    if active_indices.len() < 4 {
        return out;
    }

    // Precompute `kappa_{+-}[c] = (+-y_c - v_1(x_c)) / u_1(x_c)` ONCE across active FB points!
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

    // Sweep anchors `a` over `active_indices` (`2 fmul + 2 fadd` per FB point, ZERO Jacobian group ops!):
    for (a_pos, &a_col) in active_indices.iter().enumerate() {
        if out.len() >= want_rows {
            break;
        }
        if u_at_fb[a_pos] == 0 {
            continue;
        }
        let (xa, ya_canon) = fb.fb_points[a_col];

        for sgn_a in [1i32, -1i32] {
            if out.len() >= want_rows {
                break;
            }
            let ka = if sgn_a > 0 { kp[a_pos] } else { km[a_pos] };
            let ya = if sgn_a > 0 {
                ya_canon
            } else {
                fneg(p, ya_canon, ops)
            };
            let pa = fb.classify_affine_point(xa, ya);

            // First check the `s = 0` degree-2 quadratic boundary `H_a(x) = x^2 + ha1*x + ha0`:
            let ka_sq = fsqr(p, ka, ops);
            let ha1 = fadd(p, fsub(p, q2, ka_sq, ops), xa, ops);
            let r_mid = fsub(
                p,
                fsub(p, q1, fmul(p, ka_sq, u1, ops), ops),
                fdbl(p, fmul(p, ka, v1, ops), ops),
                ops,
            );
            let ha0 = fadd(p, r_mid, fmul(p, xa, ha1, ops), ops);
            let disc0 = fsub(p, fsqr(p, ha1, ops), fdbl(p, fdbl(p, ha0, ops), ops), ops);
            if tables.chi[disc0 as usize] >= 0 {
                let sd = tables.sqrt_tab[disc0 as usize] as u64;
                let neg_ha1 = fneg(p, ha1, ops);
                let r1 = fmul(p, fadd(p, neg_ha1, sd, ops), tables.inv2, ops);
                let r2 = fsub(p, neg_ha1, r1, ops);
                if fb.is_fb_abscissa(r1) && fb.is_fb_abscissa(r2) {
                    let eval_c0 = |x: u64, ops: &mut OpCount| -> u64 {
                        let ux = fadd(p, fmul(p, fadd(p, x, u1, ops), x, ops), u0, ops);
                        let vx = fadd(p, fmul(p, v1, x, ops), v0, ops);
                        fadd(p, vx, fmul(p, ka, ux, ops), ops)
                    };
                    let y1 = eval_c0(r1, ops);
                    let y2 = eval_c0(r2, ops);
                    let pl1 = fb.classify_affine_point(r1, y1);
                    let pl2 = fb.classify_affine_point(r2, y2);
                    let ok = [pl1, pl2].iter().all(|pl| match *pl {
                        SignedPlace::Base { col, .. } => active_fb_mask[col as usize],
                        _ => false,
                    });
                    if ok {
                        // div + P_a + P_1 + P_2 == 0
                        if let Some(rel) = ZRelation::from_signed_places(
                            fb,
                            &[pa, pl1, pl2],
                            t_mult,
                            rhs_mult,
                            0,
                            ops,
                        ) {
                            out.push(rel);
                            if out.len() >= want_rows {
                                break;
                            }
                        }
                    }
                }
            }

            // Now sieve `s in F_p^*` via `s = (kappa_{+-}[c] - ka) * (x_c - x_a)^{-1}` (`thr = 2`, then Vieta 3rd root!):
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
                let nh = bucket.cnt[s as usize] as usize;
                if !(2..=3).contains(&nh) {
                    continue;
                }

                let mut hit_xs = [0u64; 3];
                let mut places = Vec::with_capacity(4);
                places.push(pa);
                let mut cur = bucket.head[s as usize];
                let mut idx = 0usize;
                while cur != NONE_U32 {
                    let node = bucket.nodes[cur as usize];
                    hit_xs[idx] = node.x as u64;
                    places.push(fb.classify_affine_point(node.x as u64, node.y as u64));
                    idx += 1;
                    cur = node.next;
                }

                if nh == 2 {
                    // Exact Exterior-Vieta cubic sum:
                    // e1 = r1 + r2 + r3 = (x_a - u1) + (1 - 2*s*ka) * s^{-2} (mod p)
                    let inv_s2 = finv(p, fsqr(p, s, ops), ops);
                    let num = fsub(p, 1, fdbl(p, fmul(p, s, ka, ops), ops), ops);
                    let e1 = fadd(p, fsub(p, xa, u1, ops), fmul(p, num, inv_s2, ops), ops);
                    let r3 = fsub(p, e1, fadd(p, hit_xs[0], hit_xs[1], ops), ops);
                    // Evaluate y3 = C_{s, t}(r3) = v1(r3) + (ka + s*(r3 - x_a)) * u1(r3):
                    let sig = fadd(p, ka, fmul(p, s, fsub(p, r3, xa, ops), ops), ops);
                    let ur3 = fadd(p, fmul(p, fadd(p, r3, u1, ops), r3, ops), u0, ops);
                    let vr3 = fadd(p, fmul(p, v1, r3, ops), v0, ops);
                    let y3 = fadd(p, vr3, fmul(p, sig, ur3, ops), ops);
                    if fsqr(p, y3, ops) != curve.eval_f(r3, ops) {
                        continue;
                    }
                    let pl3 = fb.classify_affine_point(r3, y3);
                    let r3_admissible = match pl3 {
                        SignedPlace::ZeroTorsion => true,
                        SignedPlace::Base { col, .. } => active_fb_mask[col as usize],
                        SignedPlace::Deg1Lp { lp_id, .. } => {
                            active_lp_mask.get(lp_id as usize).copied().unwrap_or(false)
                        }
                        _ => false,
                    };
                    if !r3_admissible {
                        continue;
                    }
                    places.push(pl3);
                }

                // Principal divisor: div + P_a + P_1 + P_2 + P_3 == 0 (`0LP` or known-2core `1LP`)!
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
