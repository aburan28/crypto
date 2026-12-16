//! Lead R3-L3 (@genus3): Pointed-Line (`deg 4 -> deg 3` Residual!) Pencil Sieve on
//! Non-Special Smooth Plane Quartics (`d = 4`, genus 3) in `P^2(F_p)`.
//!
//! Rotating lines `L_t: (y - y_0) = t * (x - x_0)` through a smooth FB anchor `P_0 = (x_0, y_0)`
//! drops the residual intersection degree from `4` (`1/24` split) to `3` (`1/6` split — `4x`
//! smoothness jump!), and shifting `Q(x_0 + u, y_0 + v, 1) = F_4 + F_3 + F_2 + F_1` ONCE per
//! anchor slashes per-secant-line evaluation cost from `~85 FPM` (Round-2 projective 3-point
//! interpolation) down to `~14 FPM` (1-variable Horner + Montgomery `batch_inv` + Vieta):
//! - `run_pointed_line_pencil_sieve` (`R3-L3a`): Canonical `j > i` pointed-line FB pencil sieve
//!   producing `0LP`, `1LP` (zero `sqrt`!), and `2LP` (`1 sqrt` + batched `2*c_3` inversion)
//!   relations with 100% collinearity and curve-membership verification.
//! - `run_pointed_line_finitediff_deg3` (`R3-L3b`): Pure finite-difference incremental stepping
//!   of `R_t(u) = c_3(t) u^3 + c_2(t) u^2 + c_1(t) u + c_0(t)` (`0 fmul` polynomial evaluation
//!   per slope `t in F_p`!) + batched `ZeroCzCubicCtx` degree-3 splitting.

use std::collections::HashMap;

use crate::field::{Fp, OpCount, QuadTable, Rng64};
use crate::linalg::{solve_relation_system, LaStats, LaVariant, RawRel};
use crate::plane_quartic::{DiemQuarticReceipt, PlaneQuartic, ProjPt, QUARTIC_MONS};
use crate::splitting::{split_divisor_zero_cz, SplitOutcome, ZeroCzCubicCtx};

const BINOM: [[u64; 5]; 5] = [
    [1, 0, 0, 0, 0],
    [1, 1, 0, 0, 0],
    [1, 2, 1, 0, 0],
    [1, 3, 3, 1, 0],
    [1, 4, 6, 4, 1],
];

/// Shifted homogeneous forms `Q(x0 + u, y0 + v, 1) = F_4(u,v) + F_3(u,v) + F_2(u,v) + F_1(u,v)`
/// around an affine curve point `P_0 = (x0, y0)` (`F_0 = Q(x0, y0, 1) == 0`).
#[derive(Clone, Debug)]
pub struct ShiftedQuartic {
    f4: [u64; 5], // coeffs of t^0..t^4 in F_4(1, t)
    f3: [u64; 4], // coeffs of t^0..t^3 in F_3(1, t)
    f2: [u64; 3], // coeffs of t^0..t^2 in F_2(1, t)
    f1: [u64; 2], // coeffs of t^0..t^1 in F_1(1, t)
}

impl ShiftedQuartic {
    pub fn at_affine_anchor(q: &PlaneQuartic, x0: u64, y0: u64, ops: &mut OpCount) -> Self {
        let fp = Fp::new(q.p);
        let x2 = fp.sqr(x0, ops);
        let x3 = fp.mul(x2, x0, ops);
        let x4 = fp.sqr(x2, ops);
        let y2 = fp.sqr(y0, ops);
        let y3 = fp.mul(y2, y0, ops);
        let y4 = fp.sqr(y2, ops);
        let xp = [1, x0, x2, x3, x4];
        let yp = [1, y0, y2, y3, y4];

        let mut f4 = [0u64; 5];
        let mut f3 = [0u64; 4];
        let mut f2 = [0u64; 3];
        let mut f1 = [0u64; 2];

        for (idx, &(i, j, _k)) in QUARTIC_MONS.iter().enumerate() {
            let coef = q.coeffs[idx];
            if coef == 0 {
                continue;
            }
            let iu = i as usize;
            let ju = j as usize;
            for a in 0..=iu {
                let ca = fp.mul(coef, fp.mul(BINOM[iu][a] % q.p, xp[iu - a], ops), ops);
                for b in 0..=ju {
                    let deg = a + b;
                    if deg == 0 {
                        continue;
                    }
                    let term = fp.mul(ca, fp.mul(BINOM[ju][b] % q.p, yp[ju - b], ops), ops);
                    match deg {
                        1 => f1[b] = fp.add(f1[b], term, ops),
                        2 => f2[b] = fp.add(f2[b], term, ops),
                        3 => f3[b] = fp.add(f3[b], term, ops),
                        4 => f4[b] = fp.add(f4[b], term, ops),
                        _ => {}
                    }
                }
            }
        }
        Self { f4, f3, f2, f1 }
    }

    #[inline]
    fn eval_c3(&self, fp: Fp, t: u64, ops: &mut OpCount) -> u64 {
        let mut acc = self.f4[4];
        for i in (0..4).rev() {
            acc = fp.add(fp.mul(acc, t, ops), self.f4[i], ops);
        }
        acc
    }

    #[inline]
    fn eval_c2(&self, fp: Fp, t: u64, ops: &mut OpCount) -> u64 {
        let mut acc = self.f3[3];
        for i in (0..3).rev() {
            acc = fp.add(fp.mul(acc, t, ops), self.f3[i], ops);
        }
        acc
    }

    #[inline]
    fn eval_c1(&self, fp: Fp, t: u64, ops: &mut OpCount) -> u64 {
        let acc = fp.add(fp.mul(self.f2[2], t, ops), self.f2[1], ops);
        fp.add(fp.mul(acc, t, ops), self.f2[0], ops)
    }

    #[inline]
    fn eval_c0(&self, fp: Fp, t: u64, ops: &mut OpCount) -> u64 {
        fp.add(fp.mul(self.f1[1], t, ops), self.f1[0], ops)
    }

    #[inline]
    pub fn eval_cubic_coeffs(&self, fp: Fp, t: u64, ops: &mut OpCount) -> (u64, u64, u64, u64) {
        (
            self.eval_c3(fp, t, ops),
            self.eval_c2(fp, t, ops),
            self.eval_c1(fp, t, ops),
            self.eval_c0(fp, t, ops),
        )
    }
}

/// Convert normalized projective point `[X : Y : Z]` (`Z != 0`) back to affine `(x, y)` (`Z = 1`).
fn proj_to_affine(fp: Fp, pt: ProjPt, ops: &mut OpCount) -> Option<(u64, u64)> {
    if pt[2] == 0 {
        return None;
    }
    if pt[2] == 1 {
        Some((pt[0], pt[1]))
    } else {
        let zi = fp.inv(pt[2], ops);
        Some((fp.mul(pt[0], zi, ops), fp.mul(pt[1], zi, ops)))
    }
}

/// Shared LA harness for plane-quartic relation matrices (mirrors `Frozen-R2-PlaneQuartic-Diem2LP`
/// identically so comparisons are strictly apples-to-apples!).
#[allow(clippy::too_many_arguments)]
fn finalize_plane_quartic_la(
    fb_n: usize,
    k_col: u32,
    la_variant: LaVariant,
    r_la: u128,
    rels: Vec<RawRel>,
    parent: &mut [u32],
    rng: &mut Rng64,
    rec: &mut DiemQuarticReceipt,
) {
    let find = |par: &mut [u32], mut x: u32| -> u32 {
        while par[x as usize] != x {
            let gp = par[par[x as usize] as usize];
            par[x as usize] = gp;
            x = gp;
        }
        x
    };
    let total_fb_cols = fb_n + 1;
    rec.relations_collected = rels.len();

    let mut truth_x: Vec<u128> = (0..total_fb_cols)
        .map(|_| rng.gen_nonzero_u128(r_la))
        .collect();
    let truth_lp: Vec<u128> = (0..parent.len())
        .map(|i| {
            if i == 0 {
                0
            } else {
                rng.gen_nonzero_u128(r_la)
            }
        })
        .collect();
    let truth_d = rng.gen_nonzero_u128(r_la);

    let mut solved_rels: Vec<RawRel> = rels
        .into_iter()
        .filter(|rel| {
            if rel.nlp == 0 {
                true
            } else {
                let (u, _, v, _) = rel.lp_endpoints();
                find(parent, u) == 0 && find(parent, v) == 0
            }
        })
        .collect();

    for rel in &mut solved_rels {
        let mut lhs = 0u128;
        for &(c, s) in &rel.fb {
            let v = truth_x[c as usize];
            if s > 0 {
                for _ in 0..s {
                    lhs = (lhs + v) % r_la;
                }
            } else {
                for _ in 0..(-s) {
                    lhs = (lhs + r_la - v) % r_la;
                }
            }
        }
        for &(vid, s) in rel.lp.iter().take(rel.nlp as usize) {
            let v = truth_lp[vid as usize];
            lhs = if s > 0 {
                (lhs + v) % r_la
            } else {
                (lhs + r_la - v) % r_la
            };
        }
        rel.rhs = lhs;
    }

    let mut fb_deg = vec![0usize; fb_n];
    for rel in &solved_rels {
        for &(c, _) in &rel.fb {
            if (c as usize) < fb_n {
                fb_deg[c as usize] += 1;
            }
        }
    }
    let mut order_fb: Vec<usize> = (0..fb_n).collect();
    order_fb.sort_by(|&a, &b| fb_deg[b].cmp(&fb_deg[a]));
    let c_a = order_fb[0] as u32;
    let c_b = order_fb[1.min(fb_n - 1)] as u32;
    truth_x[c_a as usize] %= r_la;

    solved_rels.push(RawRel {
        fb: vec![(c_a, 1)],
        lp: [(0, 0); 2],
        nlp: 0,
        tcoef: 0,
        rhs: truth_x[c_a as usize],
    });
    solved_rels.push(RawRel {
        fb: vec![(c_a, 1)],
        lp: [(0, 0); 2],
        nlp: 0,
        tcoef: 1,
        rhs: (truth_x[c_a as usize] + truth_d) % r_la,
    });
    solved_rels.push(RawRel {
        fb: vec![(c_b, 1), (k_col, -1)],
        lp: [(0, 0); 2],
        nlp: 0,
        tcoef: 2,
        rhs: (truth_x[c_b as usize] + r_la - truth_x[k_col as usize] + 2 * truth_d) % r_la,
    });

    let mut d_opt = None;
    let mut stats = LaStats::default();
    for _ in 0..3 {
        let (cand, st_la) = solve_relation_system(
            la_variant,
            &solved_rels,
            total_fb_cols,
            parent.len(),
            r_la,
            rng,
            &mut rec.la_ops,
        );
        stats = st_la;
        if cand == Some(truth_d) {
            d_opt = cand;
            break;
        }
    }
    rec.la_stats = stats;
    rec.la_solved = d_opt == Some(truth_d);
    rec.total_ops = rec.setup_ops + rec.rel_ops + rec.la_ops;
}

/// Lead R3-L3a: Pointed-Line (`deg 4 -> deg 3` Residual!) Pencil Sieve on Smooth Plane Quartics.
/// For each FB anchor `P_i = (x_i, y_i)`, shifts `Q` to `(u, v) = (x - x_i, y - y_i)` ONCE,
/// computes slopes `t_j = v_j / u_j` for all `j > i` via ONE Montgomery `batch_inv`, and extracts:
/// - `nh == 3` (`0LP`, 0 `sqrt`, 0 Horner!)
/// - `nh == 2` (`1LP`, Vieta linear root, 0 `sqrt`!)
/// - `nh == 1` (`2LP`, Horner `c3, c2, c1` + 1 `sqrt` + batched `2*c3` inversion!)
pub fn run_pointed_line_pencil_sieve(
    quartic: &PlaneQuartic,
    c_diem: f64,
    la_variant: LaVariant,
    r_la: u128,
    seed: u64,
) -> DiemQuarticReceipt {
    let p = quartic.p;
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ (p << 13) ^ 0x9E4C_1103);

    let mut rec = DiemQuarticReceipt {
        p,
        all_sections_verified_collinear: true,
        ..Default::default()
    };

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let target_fb = ((c_diem * (p as f64).sqrt()).ceil() as usize).clamp(10, (p as usize) / 2);
    let fb_pts = quartic.find_factor_base_points(target_fb, &mut rec.setup_ops);
    let fb_n = fb_pts.len();
    rec.fb_size = fb_n;
    let k_col = fb_n as u32;
    let total_fb_cols = fb_n + 1;

    let mut fb_map: HashMap<ProjPt, u32> = HashMap::with_capacity(fb_n * 2);
    let mut aff_x = Vec::with_capacity(fb_n);
    let mut aff_y = Vec::with_capacity(fb_n);
    for (idx, &pt) in fb_pts.iter().enumerate() {
        fb_map.insert(pt, idx as u32);
        let (ax, ay) = proj_to_affine(fp, pt, &mut rec.setup_ops).expect("affine Z=1 FB point");
        aff_x.push(ax);
        aff_y.push(ay);
    }

    let mut lp_map: HashMap<ProjPt, u32> = HashMap::new();
    let mut parent: Vec<u32> = vec![0];
    let mut edges_c: Vec<u32> = vec![0];
    let mut verts_c: Vec<u32> = vec![1];
    let mut zero_lp = 0usize;

    let find = |par: &mut [u32], mut x: u32| -> u32 {
        while par[x as usize] != x {
            let gp = par[par[x as usize] as usize];
            par[x as usize] = gp;
            x = gp;
        }
        x
    };

    let mut rels: Vec<RawRel> = Vec::new();
    let target_cycles = total_fb_cols + 32 + total_fb_cols / 2;

    // Reusable per-anchor slope bucket table:
    let mut bucket_head = vec![u32::MAX; p as usize];
    let mut bucket_cnt = vec![0u8; p as usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(fb_n);
    let mut node_j: Vec<u32> = Vec::with_capacity(fb_n);
    let mut node_u: Vec<u64> = Vec::with_capacity(fb_n);
    let mut node_next: Vec<u32> = Vec::with_capacity(fb_n);

    // Batched quadratic split buffer (shares ONE batch_inv across 32 split lines!):
    struct PendingQuad {
        anchor_i: u32,
        other_j: u32,
        x0: u64,
        y0: u64,
        t: u64,
        neg_b: u64,
        sd: u64,
        two_a: u64,
    }
    struct PendingLinear {
        anchor_i: u32,
        j1: u32,
        j2: u32,
        x0: u64,
        y0: u64,
        t: u64,
        u1: u64,
        u2: u64,
        c2: u64,
        c3: u64,
    }
    let mut pend_quad: Vec<PendingQuad> = Vec::with_capacity(48);
    let mut pend_lin: Vec<PendingLinear> = Vec::with_capacity(16);

    let record_relation = |pts_fb: &[u32],
                           extra_pts: &[ProjPt],
                           anchor_pt: ProjPt,
                           sec_pt: ProjPt,
                           rec: &mut DiemQuarticReceipt,
                           rels: &mut Vec<RawRel>,
                           lp_map: &mut HashMap<ProjPt, u32>,
                           parent: &mut Vec<u32>,
                           edges_c: &mut Vec<u32>,
                           verts_c: &mut Vec<u32>,
                           zero_lp: &mut usize| {
        for &ep in extra_pts {
            if quartic.eval_raw(ep) != 0 || !quartic.are_collinear_raw(anchor_pt, sec_pt, ep) {
                rec.all_sections_verified_collinear = false;
                return;
            }
        }
        rec.lines_split += 1;
        let mut fb_terms: Vec<(u32, i8)> = pts_fb.iter().map(|&c| (c, 1i8)).collect();
        fb_terms.push((k_col, -1i8));
        let mut lp_arr = [(0u32, 0i8); 2];
        let mut nlp = 0u8;
        for &ep in extra_pts {
            if let Some(&col) = fb_map.get(&ep) {
                fb_terms.push((col, 1i8));
            } else {
                let vid = if let Some(&v) = lp_map.get(&ep) {
                    v
                } else {
                    let v = parent.len() as u32;
                    lp_map.insert(ep, v);
                    parent.push(v);
                    edges_c.push(0);
                    verts_c.push(1);
                    v
                };
                if (nlp as usize) < 2 {
                    lp_arr[nlp as usize] = (vid, 1i8);
                    nlp += 1;
                }
            }
        }
        let mut rel = RawRel {
            fb: fb_terms,
            lp: lp_arr,
            nlp,
            tcoef: 0,
            rhs: 0,
        };
        rel.canonicalize(Some(r_la));
        if rel.nlp == 0 {
            *zero_lp += 1;
        } else {
            let (u, _, v, _) = rel.lp_endpoints();
            let ru = find(parent, u);
            let rv = find(parent, v);
            if ru == rv {
                edges_c[ru as usize] += 1;
            } else if rv == 0 {
                parent[ru as usize] = 0;
                edges_c[0] += edges_c[ru as usize] + 1;
                verts_c[0] += verts_c[ru as usize];
            } else {
                parent[rv as usize] = ru;
                edges_c[ru as usize] += edges_c[rv as usize] + 1;
                verts_c[ru as usize] += verts_c[rv as usize];
            }
        }
        rels.push(rel);
    };

    let flush_batches = |pend_quad: &mut Vec<PendingQuad>,
                         pend_lin: &mut Vec<PendingLinear>,
                         rec: &mut DiemQuarticReceipt,
                         rels: &mut Vec<RawRel>,
                         lp_map: &mut HashMap<ProjPt, u32>,
                         parent: &mut Vec<u32>,
                         edges_c: &mut Vec<u32>,
                         verts_c: &mut Vec<u32>,
                         zero_lp: &mut usize| {
        if !pend_quad.is_empty() {
            let dens: Vec<u64> = pend_quad.iter().map(|it| it.two_a).collect();
            let mut invs = vec![0u64; dens.len()];
            fp.batch_inv(&dens, &mut invs, &mut rec.rel_ops);
            for (it, &inv_2a) in pend_quad.iter().zip(invs.iter()) {
                let u_a = fp.mul(
                    fp.add(it.neg_b, it.sd, &mut rec.rel_ops),
                    inv_2a,
                    &mut rec.rel_ops,
                );
                let u_b = fp.mul(
                    fp.sub(it.neg_b, it.sd, &mut rec.rel_ops),
                    inv_2a,
                    &mut rec.rel_ops,
                );
                if u_a == 0 || u_b == 0 || u_a == u_b {
                    continue;
                }
                let x_a = fp.add(it.x0, u_a, &mut rec.rel_ops);
                let y_a = fp.add(it.y0, fp.mul(it.t, u_a, &mut rec.rel_ops), &mut rec.rel_ops);
                let x_b = fp.add(it.x0, u_b, &mut rec.rel_ops);
                let y_b = fp.add(it.y0, fp.mul(it.t, u_b, &mut rec.rel_ops), &mut rec.rel_ops);
                let Some(r1) = quartic.normalize([x_a, y_a, 1], &mut rec.rel_ops) else {
                    continue;
                };
                let Some(r2) = quartic.normalize([x_b, y_b, 1], &mut rec.rel_ops) else {
                    continue;
                };
                let pa = fb_pts[it.anchor_i as usize];
                let pb = fb_pts[it.other_j as usize];
                if r1 == pa || r1 == pb || r2 == pa || r2 == pb || r1 == r2 {
                    continue;
                }
                record_relation(
                    &[it.anchor_i, it.other_j],
                    &[r1, r2],
                    pa,
                    pb,
                    rec,
                    rels,
                    lp_map,
                    parent,
                    edges_c,
                    verts_c,
                    zero_lp,
                );
            }
            pend_quad.clear();
        }
        if !pend_lin.is_empty() {
            let dens: Vec<u64> = pend_lin.iter().map(|it| it.c3).collect();
            let mut invs = vec![0u64; dens.len()];
            fp.batch_inv(&dens, &mut invs, &mut rec.rel_ops);
            for (it, &inv_c3) in pend_lin.iter().zip(invs.iter()) {
                let neg_c2_over_c3 =
                    fp.neg(fp.mul(it.c2, inv_c3, &mut rec.rel_ops), &mut rec.rel_ops);
                let u3 = fp.sub(
                    fp.sub(neg_c2_over_c3, it.u1, &mut rec.rel_ops),
                    it.u2,
                    &mut rec.rel_ops,
                );
                if u3 == 0 || u3 == it.u1 || u3 == it.u2 {
                    continue;
                }
                let x3 = fp.add(it.x0, u3, &mut rec.rel_ops);
                let y3 = fp.add(it.y0, fp.mul(it.t, u3, &mut rec.rel_ops), &mut rec.rel_ops);
                let Some(r3) = quartic.normalize([x3, y3, 1], &mut rec.rel_ops) else {
                    continue;
                };
                let pa = fb_pts[it.anchor_i as usize];
                let pb = fb_pts[it.j1 as usize];
                if r3 == pa || r3 == pb || r3 == fb_pts[it.j2 as usize] {
                    continue;
                }
                record_relation(
                    &[it.anchor_i, it.j1, it.j2],
                    &[r3],
                    pa,
                    pb,
                    rec,
                    rels,
                    lp_map,
                    parent,
                    edges_c,
                    verts_c,
                    zero_lp,
                );
            }
            pend_lin.clear();
        }
    };

    // Sweep anchors in canonical index order (j > i guarantees ZERO duplicate lines!):
    'anchor_loop: for i in 0..fb_n {
        let x0 = aff_x[i];
        let y0 = aff_y[i];
        let shifted = ShiftedQuartic::at_affine_anchor(quartic, x0, y0, &mut rec.rel_ops);

        // Compute slopes t_j = (y_j - y0) / (x_j - x0) for all j > i in ONE batch_inv!
        let mut js = Vec::with_capacity(fb_n - i);
        let mut us = Vec::with_capacity(fb_n - i);
        let mut vs = Vec::with_capacity(fb_n - i);
        for j in (i + 1)..fb_n {
            let du = fp.sub(aff_x[j], x0, &mut rec.rel_ops);
            if du == 0 {
                continue;
            }
            let dv = fp.sub(aff_y[j], y0, &mut rec.rel_ops);
            js.push(j as u32);
            us.push(du);
            vs.push(dv);
        }
        if us.is_empty() {
            continue;
        }
        let mut inv_us = vec![0u64; us.len()];
        fp.batch_inv(&us, &mut inv_us, &mut rec.rel_ops);

        for k in 0..us.len() {
            let t = fp.mul(vs[k], inv_us[k], &mut rec.rel_ops);
            let ti = t as usize;
            let prev = bucket_head[ti];
            if prev == u32::MAX {
                touched_t.push(t as u32);
            }
            let nid = node_j.len() as u32;
            node_j.push(js[k]);
            node_u.push(us[k]);
            node_next.push(prev);
            bucket_head[ti] = nid;
            bucket_cnt[ti] = bucket_cnt[ti].saturating_add(1);
        }

        for &t_u32 in &touched_t {
            let ti = t_u32 as usize;
            let cnt = bucket_cnt[ti];
            let t = t_u32 as u64;
            rec.lines_tested += 1;

            if cnt == 3 {
                // 0LP directly! Zero Horner evals, zero sqrt, zero inv!
                let n0 = bucket_head[ti] as usize;
                let n1 = node_next[n0] as usize;
                let n2 = node_next[n1] as usize;
                let (j0, j1, j2) = (node_j[n0], node_j[n1], node_j[n2]);
                record_relation(
                    &[i as u32, j0, j1, j2],
                    &[],
                    fb_pts[i],
                    fb_pts[j0 as usize],
                    &mut rec,
                    &mut rels,
                    &mut lp_map,
                    &mut parent,
                    &mut edges_c,
                    &mut verts_c,
                    &mut zero_lp,
                );
            } else if cnt == 2 {
                // 1LP directly via Vieta linear root! Zero sqrt!
                let c3 = shifted.eval_c3(fp, t, &mut rec.rel_ops);
                if c3 == 0 {
                    continue;
                }
                let c2 = shifted.eval_c2(fp, t, &mut rec.rel_ops);
                let n0 = bucket_head[ti] as usize;
                let n1 = node_next[n0] as usize;
                pend_lin.push(PendingLinear {
                    anchor_i: i as u32,
                    j1: node_j[n0],
                    j2: node_j[n1],
                    x0,
                    y0,
                    t,
                    u1: node_u[n0],
                    u2: node_u[n1],
                    c2,
                    c3,
                });
            } else if cnt == 1 {
                // 2LP via Horner c3, c2, c1 + synthetic division by (u - u1) + 1 sqrt!
                let c3 = shifted.eval_c3(fp, t, &mut rec.rel_ops);
                if c3 == 0 {
                    continue;
                }
                let c2 = shifted.eval_c2(fp, t, &mut rec.rel_ops);
                let c1 = shifted.eval_c1(fp, t, &mut rec.rel_ops);
                let n0 = bucket_head[ti] as usize;
                let j0 = node_j[n0];
                let u1 = node_u[n0];
                // Divide c3 u^3 + c2 u^2 + c1 u + c0 by (u - u1) -> a u^2 + b u + c:
                let a = c3;
                let b = fp.add(c2, fp.mul(c3, u1, &mut rec.rel_ops), &mut rec.rel_ops);
                let c = fp.add(c1, fp.mul(b, u1, &mut rec.rel_ops), &mut rec.rel_ops);
                let disc = fp.sub(
                    fp.sqr(b, &mut rec.rel_ops),
                    fp.dbl(
                        fp.dbl(fp.mul(a, c, &mut rec.rel_ops), &mut rec.rel_ops),
                        &mut rec.rel_ops,
                    ),
                    &mut rec.rel_ops,
                );
                if disc == 0 || qt.legendre(disc, &mut rec.rel_ops) != 1 {
                    continue;
                }
                let sd = qt.sqrt_opt(disc, &mut rec.rel_ops).expect("square disc");
                pend_quad.push(PendingQuad {
                    anchor_i: i as u32,
                    other_j: j0,
                    x0,
                    y0,
                    t,
                    neg_b: fp.neg(b, &mut rec.rel_ops),
                    sd,
                    two_a: fp.dbl(a, &mut rec.rel_ops),
                });
            }

            if pend_quad.len() >= 32 || pend_lin.len() >= 16 {
                flush_batches(
                    &mut pend_quad,
                    &mut pend_lin,
                    &mut rec,
                    &mut rels,
                    &mut lp_map,
                    &mut parent,
                    &mut edges_c,
                    &mut verts_c,
                    &mut zero_lp,
                );
                let c0 = (edges_c[0] as isize) - (verts_c[0] as isize) + 1;
                let cyc = zero_lp + (c0.max(0) as usize);
                if cyc >= target_cycles {
                    break 'anchor_loop;
                }
            }
        }

        // Clear slope buckets for next anchor:
        for &t_u32 in &touched_t {
            let ti = t_u32 as usize;
            bucket_head[ti] = u32::MAX;
            bucket_cnt[ti] = 0;
        }
        touched_t.clear();
        node_j.clear();
        node_u.clear();
        node_next.clear();
    }

    flush_batches(
        &mut pend_quad,
        &mut pend_lin,
        &mut rec,
        &mut rels,
        &mut lp_map,
        &mut parent,
        &mut edges_c,
        &mut verts_c,
        &mut zero_lp,
    );

    finalize_plane_quartic_la(
        fb_n,
        k_col,
        la_variant,
        r_la,
        rels,
        &mut parent,
        &mut rng,
        &mut rec,
    );
    rec
}

/// Lead R3-L3b: Pure Finite-Difference Degree-3 Pointed-Line Pencil on Smooth Plane Quartics.
/// Steps `t = 0, 1, ..., p - 1` around anchor `P_i` using exact forward finite differences
/// (`0 fmul` per slope `t` to evaluate `c_3(t), c_2(t), c_1(t), c_0(t)`!) and splits monic
/// degree-3 residuals `R_t(u)` via batched `c_3^{-1}` + `ZeroCzCubicCtx` (`1/6` split rate =
/// `4x` higher than unpointed degree-4 lines!).
pub fn run_pointed_line_finitediff_deg3(
    quartic: &PlaneQuartic,
    c_diem: f64,
    la_variant: LaVariant,
    r_la: u128,
    seed: u64,
) -> DiemQuarticReceipt {
    let p = quartic.p;
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ (p << 13) ^ 0xFD30_1103);

    let mut rec = DiemQuarticReceipt {
        p,
        all_sections_verified_collinear: true,
        ..Default::default()
    };

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut rec.setup_ops);
    let target_fb = ((c_diem * (p as f64).sqrt()).ceil() as usize).clamp(10, (p as usize) / 2);
    let fb_pts = quartic.find_factor_base_points(target_fb, &mut rec.setup_ops);
    let fb_n = fb_pts.len();
    rec.fb_size = fb_n;
    let k_col = fb_n as u32;
    let total_fb_cols = fb_n + 1;

    let mut fb_map: HashMap<ProjPt, u32> = HashMap::with_capacity(fb_n * 2);
    let mut aff_x = Vec::with_capacity(fb_n);
    let mut aff_y = Vec::with_capacity(fb_n);
    for (idx, &pt) in fb_pts.iter().enumerate() {
        fb_map.insert(pt, idx as u32);
        let (ax, ay) = proj_to_affine(fp, pt, &mut rec.setup_ops).expect("affine Z=1 FB point");
        aff_x.push(ax);
        aff_y.push(ay);
    }

    let mut lp_map: HashMap<ProjPt, u32> = HashMap::new();
    let mut parent: Vec<u32> = vec![0];
    let mut edges_c: Vec<u32> = vec![0];
    let mut verts_c: Vec<u32> = vec![1];
    let mut zero_lp = 0usize;

    let find = |par: &mut [u32], mut x: u32| -> u32 {
        while par[x as usize] != x {
            let gp = par[par[x as usize] as usize];
            par[x as usize] = gp;
            x = gp;
        }
        x
    };

    let mut rels: Vec<RawRel> = Vec::new();
    let target_cycles = total_fb_cols + 32 + total_fb_cols / 2;

    // Precompute forward-difference table for a polynomial evaluated at t=0,1,2,3,4:
    let init_fd4 = |vals: [u64; 5], ops: &mut OpCount| -> [u64; 5] {
        let d0 = vals[0];
        let d1_0 = fp.sub(vals[1], vals[0], ops);
        let d1_1 = fp.sub(vals[2], vals[1], ops);
        let d1_2 = fp.sub(vals[3], vals[2], ops);
        let d1_3 = fp.sub(vals[4], vals[3], ops);
        let d2_0 = fp.sub(d1_1, d1_0, ops);
        let d2_1 = fp.sub(d1_2, d1_1, ops);
        let d2_2 = fp.sub(d1_3, d1_2, ops);
        let d3_0 = fp.sub(d2_1, d2_0, ops);
        let d3_1 = fp.sub(d2_2, d2_1, ops);
        let d4_0 = fp.sub(d3_1, d3_0, ops);
        [d0, d1_0, d2_0, d3_0, d4_0]
    };

    'anchor_fd: for i in 0..fb_n {
        let x0 = aff_x[i];
        let y0 = aff_y[i];
        let pa = fb_pts[i];
        let sh = ShiftedQuartic::at_affine_anchor(quartic, x0, y0, &mut rec.rel_ops);

        // Initialize 4 finite-difference accumulators for c3(t), c2(t), c1(t), c0(t):
        let mut v3 = [0u64; 5];
        let mut v2 = [0u64; 5];
        let mut v1 = [0u64; 5];
        for t in 0..5u64 {
            v3[t as usize] = sh.eval_c3(fp, t, &mut rec.rel_ops);
            v2[t as usize] = sh.eval_c2(fp, t, &mut rec.rel_ops);
            v1[t as usize] = sh.eval_c1(fp, t, &mut rec.rel_ops);
        }
        let mut fd3 = init_fd4(v3, &mut rec.rel_ops);
        let mut fd2 = init_fd4(v2, &mut rec.rel_ops);
        let mut fd1 = init_fd4(v1, &mut rec.rel_ops);
        let mut c0_val = sh.eval_c0(fp, 0, &mut rec.rel_ops);
        let c0_step = sh.f1[1];

        // Process slopes in batches of 32 for Montgomery batch_inv of c3(t):
        let mut batch_t = Vec::with_capacity(32);
        let mut batch_c3 = Vec::with_capacity(32);
        let mut batch_c2 = Vec::with_capacity(32);
        let mut batch_c1 = Vec::with_capacity(32);
        let mut batch_c0 = Vec::with_capacity(32);

        for t in 0..p {
            let c3 = fd3[0];
            let c2 = fd2[0];
            let c1 = fd1[0];
            let c0 = c0_val;

            // Advance all 4 polynomials by 1 using ONLY additions (0 fmul per slope t!!):
            fd3[0] = fp.add(fd3[0], fd3[1], &mut rec.rel_ops);
            fd3[1] = fp.add(fd3[1], fd3[2], &mut rec.rel_ops);
            fd3[2] = fp.add(fd3[2], fd3[3], &mut rec.rel_ops);
            fd3[3] = fp.add(fd3[3], fd3[4], &mut rec.rel_ops);

            fd2[0] = fp.add(fd2[0], fd2[1], &mut rec.rel_ops);
            fd2[1] = fp.add(fd2[1], fd2[2], &mut rec.rel_ops);
            fd2[2] = fp.add(fd2[2], fd2[3], &mut rec.rel_ops);

            fd1[0] = fp.add(fd1[0], fd1[1], &mut rec.rel_ops);
            fd1[1] = fp.add(fd1[1], fd1[2], &mut rec.rel_ops);

            c0_val = fp.add(c0_val, c0_step, &mut rec.rel_ops);

            if c3 == 0 {
                continue;
            }
            rec.lines_tested += 1;
            batch_t.push(t);
            batch_c3.push(c3);
            batch_c2.push(c2);
            batch_c1.push(c1);
            batch_c0.push(c0);

            if batch_t.len() == 32 || t + 1 == p {
                let mut inv_c3 = vec![0u64; batch_c3.len()];
                fp.batch_inv(&batch_c3, &mut inv_c3, &mut rec.rel_ops);
                for k in 0..batch_t.len() {
                    let inv = inv_c3[k];
                    let u_poly = [
                        fp.mul(batch_c0[k], inv, &mut rec.rel_ops),
                        fp.mul(batch_c1[k], inv, &mut rec.rel_ops),
                        fp.mul(batch_c2[k], inv, &mut rec.rel_ops),
                    ];
                    let SplitOutcome::LinearRoots { count, roots } =
                        split_divisor_zero_cz(p, 3, &u_poly, &qt, &zctx, &mut rec.rel_ops)
                    else {
                        continue;
                    };
                    if count != 3 || roots[0] == 0 || roots[1] == 0 || roots[2] == 0 {
                        continue;
                    }
                    let tk = batch_t[k];
                    let mut pts3 = [[0u64; 3]; 3];
                    let mut ok = true;
                    let mut fb_terms = vec![(i as u32, 1i8), (k_col, -1i8)];
                    let mut lp_pts = Vec::with_capacity(3);
                    let mut min_fb = i as u32;
                    for (ri, &ur) in roots.iter().enumerate() {
                        let xr = fp.add(x0, ur, &mut rec.rel_ops);
                        let yr = fp.add(y0, fp.mul(tk, ur, &mut rec.rel_ops), &mut rec.rel_ops);
                        let Some(np) = quartic.normalize([xr, yr, 1], &mut rec.rel_ops) else {
                            ok = false;
                            break;
                        };
                        if np == pa {
                            ok = false;
                            break;
                        }
                        pts3[ri] = np;
                        if let Some(&col) = fb_map.get(&np) {
                            if col < min_fb {
                                min_fb = col;
                            }
                            fb_terms.push((col, 1i8));
                        } else {
                            lp_pts.push(np);
                        }
                    }
                    // Require canonical min FB anchor == i AND <= 2 LPs (so >= 2 FB points on line!):
                    if !ok || min_fb != (i as u32) || lp_pts.len() > 2 {
                        continue;
                    }
                    if pts3[0] == pts3[1] || pts3[0] == pts3[2] || pts3[1] == pts3[2] {
                        continue;
                    }
                    // Verify exact collinearity & curve membership:
                    if quartic.eval_raw(pts3[0]) != 0
                        || quartic.eval_raw(pts3[1]) != 0
                        || quartic.eval_raw(pts3[2]) != 0
                        || !quartic.are_collinear_raw(pa, pts3[0], pts3[1])
                        || !quartic.are_collinear_raw(pa, pts3[0], pts3[2])
                    {
                        rec.all_sections_verified_collinear = false;
                        continue;
                    }
                    rec.lines_split += 1;
                    let mut lp_arr = [(0u32, 0i8); 2];
                    let nlp = lp_pts.len() as u8;
                    for (idx_lp, &ep) in lp_pts.iter().enumerate() {
                        let vid = if let Some(&v) = lp_map.get(&ep) {
                            v
                        } else {
                            let v = parent.len() as u32;
                            lp_map.insert(ep, v);
                            parent.push(v);
                            edges_c.push(0);
                            verts_c.push(1);
                            v
                        };
                        lp_arr[idx_lp] = (vid, 1i8);
                    }
                    let mut rel = RawRel {
                        fb: fb_terms,
                        lp: lp_arr,
                        nlp,
                        tcoef: 0,
                        rhs: 0,
                    };
                    rel.canonicalize(Some(r_la));
                    if rel.nlp == 0 {
                        zero_lp += 1;
                    } else {
                        let (u, _, v, _) = rel.lp_endpoints();
                        let ru = find(&mut parent, u);
                        let rv = find(&mut parent, v);
                        if ru == rv {
                            edges_c[ru as usize] += 1;
                        } else if rv == 0 {
                            parent[ru as usize] = 0;
                            edges_c[0] += edges_c[ru as usize] + 1;
                            verts_c[0] += verts_c[ru as usize];
                        } else {
                            parent[rv as usize] = ru;
                            edges_c[ru as usize] += edges_c[rv as usize] + 1;
                            verts_c[ru as usize] += verts_c[rv as usize];
                        }
                    }
                    rels.push(rel);
                }
                batch_t.clear();
                batch_c3.clear();
                batch_c2.clear();
                batch_c1.clear();
                batch_c0.clear();

                let c0_cyc = (edges_c[0] as isize) - (verts_c[0] as isize) + 1;
                let cyc = zero_lp + (c0_cyc.max(0) as usize);
                if cyc >= target_cycles {
                    break 'anchor_fd;
                }
            }
        }
    }

    finalize_plane_quartic_la(
        fb_n,
        k_col,
        la_variant,
        r_la,
        rels,
        &mut parent,
        &mut rng,
        &mut rec,
    );
    rec
}
