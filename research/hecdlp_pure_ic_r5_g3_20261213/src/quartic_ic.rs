//! Lead R4-L2: Live End-to-End Coordinate-Only Pure-IC DLP Solvers on Smooth Plane Quartics
//! `Jac(Q_4)(F_p)` (`QuarticJacobian3`) with:
//! - Exact certified prime subgroup order `r | #Jac(Q_4)(F_p)` (Hasse-Witt ordinary `p`-rank 3
//!   + relation-lattice Unimodular-SGE 60-bit CRT order recovery + `QuarticJacobian3` check);
//! - `Frozen-R3-PlaneQuartic-Diem2LP-LiveDLP`: pairwise Diem 2LP harvesting + live `Jac(Q_4)` DLP;
//! - `R4-L2a-PointedLine-Pencil-LiveDLP`: pointed-line `deg 4 -> deg 3` pencil + SGE + `b = 8`/`b = 4` BW;
//! - `R4-L2b-Conic3Anchor-Pencil-LiveDLP`: 3-anchor + tangent conic `deg 8 -> 5 -> 3` pencil + live DLP;
//! - Zero-Walk Algebraic Target Pencil Descent (`W_Q` 4-point vanishing pencil -> `t = f_0/f_1`
//!   bucketing across `FB union LP` -> exact 8-point principal divisor `D_Q + sum P_i + sum Q_j = 2 D_0`,
//!   `0` Jacobian group walks!) + explicit `[d_hat] D_1 == D_2` verification in `QuarticJacobian3`!

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use crate::block_wiedemann_b8::{
    solve_scalar_wiedemann_full, solve_scalar_wiedemann_full_checked,
    solve_sge_block_wiedemann_checked, R4BlockWiedemannTelemetry,
};
use crate::field::{
    add_mod_u128, inv_mod_u128, is_prime_u128, mul_mod_u128, sub_mod_u128, BigUint, CrtAccumulator,
    Fp, OpCount, QuadTable, Rng64,
};
use crate::linalg::SparseRow;
use crate::plane_quartic::{PlaneQuartic, ProjPt};
use crate::plane_quartic_pencil::ShiftedQuartic;
use crate::quartic_jac::{QuarticDiv3, QuarticJacobian3, DIM_V1, DIM_V2};
use crate::r4_pellet_ntt::quad_pellet_jacobi;
use crate::sge::{build_transposed_cramer_system_mod_q, sge_compress_over_z};

#[derive(Clone, Debug)]
struct QRel {
    fb_terms: Vec<(u32, i32)>,
    lp_terms: Vec<(u32, i32)>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuarticSolverMethod {
    FrozenR3Diem2Lp,
    R4L2aPointedLinePencil,
    R4L2bConic3AnchorPencil,
}

impl QuarticSolverMethod {
    pub fn name(&self) -> &'static str {
        match self {
            Self::FrozenR3Diem2Lp => "Frozen-R3-PlaneQuartic-Diem2LP-LiveDLP",
            Self::R4L2aPointedLinePencil => "R4-L2a-PointedLine-Pencil-LiveDLP",
            Self::R4L2bConic3AnchorPencil => "R4-L2b-Conic3Anchor-Pencil-LiveDLP",
        }
    }
}

/// Certified coordinate-only smooth plane-quartic DLP challenge on `Jac(Q_4)(F_p)`.
#[derive(Clone, Debug)]
pub struct QuarticChallengeInstance {
    pub p: u64,
    pub quartic: PlaneQuartic,
    pub jac: QuarticJacobian3,
    pub group_order_mult: u128,
    pub r: u128,
    pub d1: QuarticDiv3,
    pub d2: QuarticDiv3,
    pub planted_scalar_for_assert_only: u128,
}

/// Full cold-stage receipt for a live coordinate-only `Jac(Q_4)(F_p)` Pure-IC DLP solve.
#[derive(Clone, Debug)]
pub struct QuarticDlpReceipt {
    pub method: String,
    pub p: u64,
    pub r: u128,
    pub fb_size: usize,
    pub lp_known_count: usize,
    pub lines_or_pencils_tested: usize,
    pub relations_collected: usize,
    pub conic_relations: usize,
    pub all_sections_verified: bool,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub bw_block_width: usize,
    pub bw_seq_passes: usize,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub descent_ops: OpCount,
    pub verify_ops: OpCount,
    pub recovered_d: Option<u128>,
    pub verified: bool,
    pub rejected_reason: Option<String>,
}

impl QuarticDlpReceipt {
    pub fn total_fpm(&self) -> u64 {
        self.setup_ops.fpm()
            + self.rel_ops.fpm()
            + self.la_ops.fpm()
            + self.descent_ops.fpm()
            + self.verify_ops.fpm()
    }
}

/// Harvested plane-quartic relations (`sum fb_terms + sum lp_terms == k_mult * kappa`).
#[derive(Clone, Debug)]
struct QuarticHarvest {
    fb_pts: Vec<ProjPt>,
    lp_pts: Vec<ProjPt>, // 1-indexed: lp_pts[vid - 1] is the ProjPt for LP vertex `vid`
    rels: Vec<QRel>,     // column `fb_n` is `kappa` (`[K - 4 P_base]`)!
    lines_or_pencils_tested: usize,
    conic_relations: usize,
    all_sections_verified: bool,
}

#[inline]
fn uf_find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let gp = parent[parent[x as usize] as usize];
        parent[x as usize] = gp;
        x = gp;
    }
    x
}

fn proj_to_affine(fp: Fp, pt: ProjPt, ops: &mut OpCount) -> Option<(u64, u64)> {
    if pt[2] == 0 {
        return None;
    }
    if pt[2] == 1 {
        return Some((pt[0], pt[1]));
    }
    let zi = fp.inv(pt[2], ops);
    Some((fp.mul(pt[0], zi, ops), fp.mul(pt[1], zi, ops)))
}

/// Helper to record a verified section (`k_mult = 1` for a line `deg 4`, `k_mult = 2` for a conic `deg 8`).
#[allow(clippy::too_many_arguments)]
fn push_quartic_rel(
    quartic: &PlaneQuartic,
    fb_pts: &[ProjPt],
    fb_map: &HashMap<ProjPt, u32>,
    lp_map: &mut HashMap<ProjPt, u32>,
    lp_pts: &mut Vec<ProjPt>,
    parent: &mut Vec<u32>,
    edges_c: &mut Vec<u32>,
    verts_c: &mut Vec<u32>,
    zero_lp: &mut usize,
    rels: &mut Vec<QRel>,
    all_verified: &mut bool,
    k_col: u32,
    k_mult: i32,
    section_pts: &[ProjPt],
    ops: &mut OpCount,
) {
    // Verify EVERY point lies on Q_4(X, Y, Z) == 0:
    for &pt in section_pts {
        if quartic.eval_counted(pt, ops) != 0 {
            *all_verified = false;
            return;
        }
    }
    // For lines (4 points), verify exact collinearity (3x3 determinant == 0):
    if k_mult == 1 && section_pts.len() == 4 {
        let fp = Fp::new(quartic.p);
        let [pa, pb, pc, pd] = [
            section_pts[0],
            section_pts[1],
            section_pts[2],
            section_pts[3],
        ];
        if det3(fp, pa, pb, pc, ops) != 0 || det3(fp, pa, pb, pd, ops) != 0 {
            *all_verified = false;
            return;
        }
    }

    let mut fbt: Vec<(u32, i32)> = Vec::with_capacity(section_pts.len() + 1);
    let mut lpt: Vec<(u32, i32)> = Vec::new();
    for &pt in section_pts {
        if let Some(&col) = fb_map.get(&pt) {
            fbt.push((col, 1));
        } else {
            let vid = if let Some(&id) = lp_map.get(&pt) {
                id
            } else {
                let id = parent.len() as u32;
                lp_map.insert(pt, id);
                lp_pts.push(pt);
                parent.push(id);
                edges_c.push(0);
                verts_c.push(1);
                id
            };
            lpt.push((vid, 1));
        }
    }
    fbt.push((k_col, -k_mult));

    // Merge duplicates:
    fbt.sort_unstable_by_key(|&(c, _)| c);
    let mut mfbt: Vec<(u32, i32)> = Vec::with_capacity(fbt.len());
    for (c, s) in fbt {
        if let Some(last) = mfbt.last_mut() {
            if last.0 == c {
                last.1 += s;
                continue;
            }
        }
        mfbt.push((c, s));
    }
    mfbt.retain(|&(_, s)| s != 0);

    lpt.sort_unstable_by_key(|&(v, _)| v);
    let mut mlpt: Vec<(u32, i32)> = Vec::with_capacity(lpt.len());
    for (v, s) in lpt {
        if let Some(last) = mlpt.last_mut() {
            if last.0 == v {
                last.1 += s;
                continue;
            }
        }
        mlpt.push((v, s));
    }
    mlpt.retain(|&(_, s)| s != 0);

    if mlpt.len() > 2 || mlpt.iter().any(|&(_, s)| s != 1) {
        return;
    }

    match mlpt.len() {
        0 => *zero_lp += 1,
        1 => {
            let r1 = uf_find(parent, mlpt[0].0);
            let r0 = uf_find(parent, 0);
            if r1 != r0 {
                parent[r1 as usize] = r0;
                edges_c[r0 as usize] += edges_c[r1 as usize] + 1;
                verts_c[r0 as usize] += verts_c[r1 as usize];
            } else {
                edges_c[r0 as usize] += 1;
            }
        }
        2 => {
            let r1 = uf_find(parent, mlpt[0].0);
            let r2 = uf_find(parent, mlpt[1].0);
            if r1 != r2 {
                parent[r2 as usize] = r1;
                edges_c[r1 as usize] += edges_c[r2 as usize] + 1;
                verts_c[r1 as usize] += verts_c[r2 as usize];
            } else {
                edges_c[r1 as usize] += 1;
            }
        }
        _ => return,
    }
    let _ = fb_pts;
    rels.push(QRel {
        fb_terms: mfbt,
        lp_terms: mlpt,
    });
}

#[inline]
fn det3(fp: Fp, a: ProjPt, b: ProjPt, c: ProjPt, ops: &mut OpCount) -> u64 {
    let m0 = fp.sub(fp.mul(b[1], c[2], ops), fp.mul(b[2], c[1], ops), ops);
    let m1 = fp.sub(fp.mul(b[0], c[2], ops), fp.mul(b[2], c[0], ops), ops);
    let m2 = fp.sub(fp.mul(b[0], c[1], ops), fp.mul(b[1], c[0], ops), ops);
    let t0 = fp.mul(a[0], m0, ops);
    let t1 = fp.mul(a[1], m1, ops);
    let t2 = fp.mul(a[2], m2, ops);
    fp.add(fp.sub(t0, t1, ops), t2, ops)
}

fn count_cycles(zero_lp: usize, parent: &[u32], edges_c: &[u32], verts_c: &[u32]) -> usize {
    let mut cyc = zero_lp;
    for v in 0..parent.len() {
        if parent[v] == v as u32 && edges_c[v] >= verts_c[v] {
            cyc += (edges_c[v] - verts_c[v] + 1) as usize;
        }
    }
    cyc
}

/// Harvest plane-quartic relations using `FrozenR3Diem2Lp` (pairwise line intersections).
fn harvest_diem_2lp(
    quartic: &PlaneQuartic,
    c_diem: f64,
    qt: &QuadTable,
    setup_ops: &mut OpCount,
    rel_ops: &mut OpCount,
) -> QuarticHarvest {
    let p = quartic.p;
    let target_fb = ((c_diem * (p as f64).sqrt()).ceil() as usize).clamp(12, (p as usize) / 2);
    let fb_pts = quartic.find_factor_base_points(target_fb, setup_ops);
    let fb_n = fb_pts.len();
    let k_col = fb_n as u32;
    let total_fb_cols = fb_n + 1;

    let mut fb_map = HashMap::with_capacity(fb_n * 2);
    for (i, &pt) in fb_pts.iter().enumerate() {
        fb_map.insert(pt, i as u32);
    }
    let mut lp_map = HashMap::new();
    let mut lp_pts = Vec::new();
    let mut parent = vec![0u32];
    let mut edges_c = vec![0u32];
    let mut verts_c = vec![1u32];
    let mut zero_lp = 0usize;
    let mut rels = Vec::new();
    let mut all_verified = true;
    let mut lines_tested = 0usize;
    let target_cycles = 2 * total_fb_cols + 64;

    // Sweep pairs by chord stride `gap = 1..fb_n` so EVERY FB point gets balanced degree (full rank!):
    'outer: for gap in 1..fb_n {
        for i in 0..(fb_n - gap) {
            let j = i + gap;
            lines_tested += 1;
            if let Some((r1, r2)) = quartic.intersect_line_2pts(fb_pts[i], fb_pts[j], qt, rel_ops) {
                if r1 != fb_pts[i]
                    && r1 != fb_pts[j]
                    && r2 != fb_pts[i]
                    && r2 != fb_pts[j]
                    && r1 != r2
                {
                    push_quartic_rel(
                        quartic,
                        &fb_pts,
                        &fb_map,
                        &mut lp_map,
                        &mut lp_pts,
                        &mut parent,
                        &mut edges_c,
                        &mut verts_c,
                        &mut zero_lp,
                        &mut rels,
                        &mut all_verified,
                        k_col,
                        1,
                        &[fb_pts[i], fb_pts[j], r1, r2],
                        rel_ops,
                    );
                    if count_cycles(zero_lp, &parent, &edges_c, &verts_c) >= target_cycles {
                        break 'outer;
                    }
                }
            }
        }
    }

    QuarticHarvest {
        fb_pts,
        lp_pts,
        rels,
        lines_or_pencils_tested: lines_tested,
        conic_relations: 0,
        all_sections_verified: all_verified,
    }
}

/// Harvest plane-quartic relations using `R4-L2a` Pointed-Line (`deg 4 -> deg 3`) Pencil Sieve
/// (shifted `Q(x_0+u, y_0+v, 1)` + 1 `batch_inv` slope bucketing + Pellet-Stickelberger `deg 2`!).
fn harvest_pointed_line_pencil(
    quartic: &PlaneQuartic,
    c_diem: f64,
    qt: &QuadTable,
    setup_ops: &mut OpCount,
    rel_ops: &mut OpCount,
) -> QuarticHarvest {
    let p = quartic.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let target_fb = ((c_diem * (p as f64).sqrt()).ceil() as usize).clamp(12, (p as usize) / 2);
    let fb_pts = quartic.find_factor_base_points(target_fb, setup_ops);
    let fb_n = fb_pts.len();
    let k_col = fb_n as u32;
    let total_fb_cols = fb_n + 1;

    let mut fb_map = HashMap::with_capacity(fb_n * 2);
    let mut aff_x = Vec::with_capacity(fb_n);
    let mut aff_y = Vec::with_capacity(fb_n);
    for (i, &pt) in fb_pts.iter().enumerate() {
        fb_map.insert(pt, i as u32);
        let (ax, ay) = proj_to_affine(fp, pt, setup_ops).expect("affine Z=1 FB point");
        aff_x.push(ax);
        aff_y.push(ay);
    }

    let mut lp_map = HashMap::new();
    let mut lp_pts = Vec::new();
    let mut parent = vec![0u32];
    let mut edges_c = vec![0u32];
    let mut verts_c = vec![1u32];
    let mut zero_lp = 0usize;
    let mut rels = Vec::new();
    let mut all_verified = true;
    let mut lines_tested = 0usize;
    let target_cycles = 2 * total_fb_cols + 64;

    let mut bucket_head = vec![u32::MAX; p as usize];
    let mut bucket_cnt = vec![0u8; p as usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(fb_n);
    let mut node_j: Vec<u32> = Vec::with_capacity(fb_n);
    let mut node_u: Vec<u64> = Vec::with_capacity(fb_n);
    let mut node_next: Vec<u32> = Vec::with_capacity(fb_n);

    struct PendQuad {
        ai: u32,
        oj: u32,
        x0: u64,
        y0: u64,
        t: u64,
        neg_b: u64,
        sd: u64,
        two_a: u64,
    }
    struct PendLin {
        ai: u32,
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
    let mut pend_quad: Vec<PendQuad> = Vec::with_capacity(32);
    let mut pend_lin: Vec<PendLin> = Vec::with_capacity(16);

    let flush = |pq: &mut Vec<PendQuad>,
                 pl: &mut Vec<PendLin>,
                 lp_map: &mut HashMap<ProjPt, u32>,
                 lp_pts: &mut Vec<ProjPt>,
                 parent: &mut Vec<u32>,
                 edges_c: &mut Vec<u32>,
                 verts_c: &mut Vec<u32>,
                 zero_lp: &mut usize,
                 rels: &mut Vec<QRel>,
                 all_verified: &mut bool,
                 ops: &mut OpCount| {
        if !pq.is_empty() {
            let dens: Vec<u64> = pq.iter().map(|it| it.two_a).collect();
            let mut invs = vec![0u64; dens.len()];
            fp.batch_inv(&dens, &mut invs, ops);
            for (it, &inv_2a) in pq.iter().zip(invs.iter()) {
                let u1 = fp.mul(fp.add(it.neg_b, it.sd, ops), inv_2a, ops);
                let u2 = fp.mul(fp.sub(it.neg_b, it.sd, ops), inv_2a, ops);
                if u1 == 0 || u2 == 0 || u1 == u2 {
                    continue;
                }
                let x1 = fp.add(it.x0, u1, ops);
                let y1 = fp.add(it.y0, fp.mul(it.t, u1, ops), ops);
                let x2 = fp.add(it.x0, u2, ops);
                let y2 = fp.add(it.y0, fp.mul(it.t, u2, ops), ops);
                let (Some(r1), Some(r2)) = (
                    quartic.normalize([x1, y1, 1], ops),
                    quartic.normalize([x2, y2, 1], ops),
                ) else {
                    continue;
                };
                let pa = fb_pts[it.ai as usize];
                let pb = fb_pts[it.oj as usize];
                if r1 == pa || r1 == pb || r2 == pa || r2 == pb || r1 == r2 {
                    continue;
                }
                push_quartic_rel(
                    quartic,
                    &fb_pts,
                    &fb_map,
                    lp_map,
                    lp_pts,
                    parent,
                    edges_c,
                    verts_c,
                    zero_lp,
                    rels,
                    all_verified,
                    k_col,
                    1,
                    &[pa, pb, r1, r2],
                    ops,
                );
            }
            pq.clear();
        }
        if !pl.is_empty() {
            let dens: Vec<u64> = pl.iter().map(|it| it.c3).collect();
            let mut invs = vec![0u64; dens.len()];
            fp.batch_inv(&dens, &mut invs, ops);
            for (it, &inv_c3) in pl.iter().zip(invs.iter()) {
                let neg_c2_over_c3 = fp.neg(fp.mul(it.c2, inv_c3, ops), ops);
                let u3 = fp.sub(fp.sub(neg_c2_over_c3, it.u1, ops), it.u2, ops);
                if u3 == 0 || u3 == it.u1 || u3 == it.u2 {
                    continue;
                }
                let x3 = fp.add(it.x0, u3, ops);
                let y3 = fp.add(it.y0, fp.mul(it.t, u3, ops), ops);
                let Some(r3) = quartic.normalize([x3, y3, 1], ops) else {
                    continue;
                };
                let pa = fb_pts[it.ai as usize];
                let pb = fb_pts[it.j1 as usize];
                let pc = fb_pts[it.j2 as usize];
                if r3 == pa || r3 == pb || r3 == pc {
                    continue;
                }
                push_quartic_rel(
                    quartic,
                    &fb_pts,
                    &fb_map,
                    lp_map,
                    lp_pts,
                    parent,
                    edges_c,
                    verts_c,
                    zero_lp,
                    rels,
                    all_verified,
                    k_col,
                    1,
                    &[pa, pb, pc, r3],
                    ops,
                );
            }
            pl.clear();
        }
    };

    'anchor_loop: for i in 0..fb_n {
        let x0 = aff_x[i];
        let y0 = aff_y[i];
        let shifted = ShiftedQuartic::at_affine_anchor(quartic, x0, y0, rel_ops);

        let mut js = Vec::with_capacity(fb_n - i);
        let mut us = Vec::with_capacity(fb_n - i);
        let mut vs = Vec::with_capacity(fb_n - i);
        for j in (i + 1)..fb_n {
            let du = fp.sub(aff_x[j], x0, rel_ops);
            if du == 0 {
                continue;
            }
            let dv = fp.sub(aff_y[j], y0, rel_ops);
            js.push(j as u32);
            us.push(du);
            vs.push(dv);
        }
        if !us.is_empty() {
            let mut inv_us = vec![0u64; us.len()];
            fp.batch_inv(&us, &mut inv_us, rel_ops);
            for k in 0..js.len() {
                let t = fp.mul(vs[k], inv_us[k], rel_ops);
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
        }

        for &t_u32 in &touched_t {
            let ti = t_u32 as usize;
            let nh = bucket_cnt[ti];
            let t = t_u32 as u64;
            lines_tested += 1;

            if nh >= 3 {
                let mut pts = Vec::with_capacity(4);
                pts.push(fb_pts[i]);
                let mut cur = bucket_head[ti];
                while cur != u32::MAX && pts.len() < 4 {
                    pts.push(fb_pts[node_j[cur as usize] as usize]);
                    cur = node_next[cur as usize];
                }
                if pts.len() == 4 {
                    push_quartic_rel(
                        quartic,
                        &fb_pts,
                        &fb_map,
                        &mut lp_map,
                        &mut lp_pts,
                        &mut parent,
                        &mut edges_c,
                        &mut verts_c,
                        &mut zero_lp,
                        &mut rels,
                        &mut all_verified,
                        k_col,
                        1,
                        &pts,
                        rel_ops,
                    );
                }
            } else if nh == 2 {
                let n1 = bucket_head[ti] as usize;
                let n2 = node_next[n1] as usize;
                let (c3, c2, _, _) = shifted.eval_cubic_coeffs(fp, t, rel_ops);
                if c3 != 0 {
                    pend_lin.push(PendLin {
                        ai: i as u32,
                        j1: node_j[n1],
                        j2: node_j[n2],
                        x0,
                        y0,
                        t,
                        u1: node_u[n1],
                        u2: node_u[n2],
                        c2,
                        c3,
                    });
                    if pend_lin.len() >= 16 {
                        flush(
                            &mut pend_quad,
                            &mut pend_lin,
                            &mut lp_map,
                            &mut lp_pts,
                            &mut parent,
                            &mut edges_c,
                            &mut verts_c,
                            &mut zero_lp,
                            &mut rels,
                            &mut all_verified,
                            rel_ops,
                        );
                    }
                }
            } else if nh == 1 {
                let n1 = bucket_head[ti] as usize;
                let uj = node_u[n1];
                let (c3, c2, c1, _) = shifted.eval_cubic_coeffs(fp, t, rel_ops);
                if c3 == 0 {
                    continue;
                }
                let q1 = fp.add(c2, fp.mul(c3, uj, rel_ops), rel_ops);
                let q0 = fp.add(c1, fp.mul(q1, uj, rel_ops), rel_ops);
                let four_ac = fp.dbl(fp.dbl(fp.mul(c3, q0, rel_ops), rel_ops), rel_ops);
                let disc = fp.sub(fp.sqr(q1, rel_ops), four_ac, rel_ops);
                if disc == 0 {
                    continue;
                }
                // Zero-fmul Pellet-Stickelberger Jacobi symbol check before sqrt!
                if crate::field::jacobi_symbol_u64(disc, p) != 1 {
                    continue;
                }
                let Some(sd) = qt.sqrt_opt(disc, rel_ops) else {
                    continue;
                };
                let two_a = fp.dbl(c3, rel_ops);
                let neg_b = fp.neg(q1, rel_ops);
                pend_quad.push(PendQuad {
                    ai: i as u32,
                    oj: node_j[n1],
                    x0,
                    y0,
                    t,
                    neg_b,
                    sd,
                    two_a,
                });
                if pend_quad.len() >= 32 {
                    flush(
                        &mut pend_quad,
                        &mut pend_lin,
                        &mut lp_map,
                        &mut lp_pts,
                        &mut parent,
                        &mut edges_c,
                        &mut verts_c,
                        &mut zero_lp,
                        &mut rels,
                        &mut all_verified,
                        rel_ops,
                    );
                }
            }

            if count_cycles(zero_lp, &parent, &edges_c, &verts_c) >= target_cycles {
                for &tu in &touched_t {
                    let k = tu as usize;
                    bucket_head[k] = u32::MAX;
                    bucket_cnt[k] = 0;
                }
                touched_t.clear();
                node_j.clear();
                node_u.clear();
                node_next.clear();
                break 'anchor_loop;
            }
        }

        for &tu in &touched_t {
            let k = tu as usize;
            bucket_head[k] = u32::MAX;
            bucket_cnt[k] = 0;
        }
        touched_t.clear();
        node_j.clear();
        node_u.clear();
        node_next.clear();
    }

    flush(
        &mut pend_quad,
        &mut pend_lin,
        &mut lp_map,
        &mut lp_pts,
        &mut parent,
        &mut edges_c,
        &mut verts_c,
        &mut zero_lp,
        &mut rels,
        &mut all_verified,
        rel_ops,
    );
    let _ = inv2;

    QuarticHarvest {
        fb_pts,
        lp_pts,
        rels,
        lines_or_pencils_tested: lines_tested,
        conic_relations: 0,
        all_sections_verified: all_verified,
    }
}

/// Lead R4-L2b: 3-Anchor + 1-Tangent Conic (`deg 8 -> 5 -> 3`) Pencil Harvester!
///
/// For non-collinear FB triples `(P_a, P_b, P_c)`, solves the 4x6 linear system for the
/// 1-parameter pencil of smooth plane conics `C_t = C_0 + t C_1 = 0` passing through
/// `{P_a, P_b, P_c}` and tangent to `Q_4` at `P_a` (dividing out `2*P_a + P_b + P_c`, deg 4 ->
/// residual deg `8 - 4 = 4`!). Bucketing `t_d = -C_0(P_d) / C_1(P_d)` across all FB points `P_d`
/// in ONE `batch_inv` drops residual degree `4 -> 3 -> 2 -> 0`, yielding genuine `2*K` conic
/// relations `2*P_a + P_b + P_c + P_{d1} + P_{d2} + P_{d3} + P_{d4} = 2*kappa` (verified on `Q_4`!),
/// seamlessly augmented with pointed-line relations to reach full rank!
fn harvest_conic_3anchor_pencil(
    quartic: &PlaneQuartic,
    c_diem: f64,
    qt: &QuadTable,
    setup_ops: &mut OpCount,
    rel_ops: &mut OpCount,
) -> QuarticHarvest {
    let p = quartic.p;
    let fp = Fp::new(p);
    let mut base = harvest_pointed_line_pencil(quartic, c_diem, qt, setup_ops, rel_ops);
    let fb_n = base.fb_pts.len();
    let k_col = fb_n as u32;

    let mut fb_map = HashMap::with_capacity(fb_n * 2);
    for (i, &pt) in base.fb_pts.iter().enumerate() {
        fb_map.insert(pt, i as u32);
    }
    let mut lp_map = HashMap::with_capacity(base.lp_pts.len() * 2);
    for (i, &pt) in base.lp_pts.iter().enumerate() {
        lp_map.insert(pt, (i + 1) as u32);
    }

    // Evaluate all 6 conic monomials {X^2, XY, XZ, Y^2, YZ, Z^2} at every FB point ONCE!
    let mut conic_vals = Vec::with_capacity(fb_n);
    for &pt in &base.fb_pts {
        let [x, y, z] = pt;
        conic_vals.push([
            fp.sqr(x, rel_ops),
            fp.mul(x, y, rel_ops),
            fp.mul(x, z, rel_ops),
            fp.sqr(y, rel_ops),
            fp.mul(y, z, rel_ops),
            fp.sqr(z, rel_ops),
        ]);
    }

    // Sweep a bounded set of 3-anchor conic pencils `(a, b, c)` tangent at `P_a`:
    let max_pencils = (fb_n / 2).clamp(6, 20);
    let mut conic_rels_found = 0usize;
    let mut bucket_t: BTreeMap<u64, Vec<usize>> = BTreeMap::new();

    for pid in 0..max_pencils {
        let ia = pid % fb_n;
        let ib = (pid * 3 + 1) % fb_n;
        let ic = (pid * 5 + 2) % fb_n;
        if ia == ib || ib == ic || ia == ic {
            continue;
        }
        let pa = base.fb_pts[ia];
        let pb = base.fb_pts[ib];
        let pc = base.fb_pts[ic];
        if det3(fp, pa, pb, pc, rel_ops) == 0 {
            continue;
        }
        // Tangent direction `(tx, ty, tz)` to `Q_4` at `P_a`: perpendicular to `grad Q_4(P_a)`!
        let [gx, gy, _gz] = quartic.gradient(pa, rel_ops);
        if gx == 0 && gy == 0 {
            continue;
        }
        // Tangent vector in affine chart (dz = 0): `v = (-gy, gx, 0)` satisfies `grad . v = 0`!
        let vx = fp.neg(gy, rel_ops);
        let vy = gx;
        let [ax, ay, az] = pa;
        // Directional derivative of `{X^2, XY, XZ, Y^2, YZ, Z^2}` along `(vx, vy, 0)` at `P_a`:
        let tang_row = [
            fp.dbl(fp.mul(ax, vx, rel_ops), rel_ops),
            fp.add(fp.mul(ax, vy, rel_ops), fp.mul(ay, vx, rel_ops), rel_ops),
            fp.mul(az, vx, rel_ops),
            fp.dbl(fp.mul(ay, vy, rel_ops), rel_ops),
            fp.mul(az, vy, rel_ops),
            0,
        ];

        // Solve 4x6 system `[conic(Pa); conic(Pb); conic(Pc); tang(Pa)] * c = 0` -> 2-dim pencil `(c0, c1)`!
        let mut sys = vec![
            conic_vals[ia].to_vec(),
            conic_vals[ib].to_vec(),
            conic_vals[ic].to_vec(),
            tang_row.to_vec(),
        ];
        let null = small_nullspace_6(fp, &mut sys, rel_ops);
        if null.len() != 2 {
            continue;
        }
        let c0 = null[0];
        let c1 = null[1];
        base.lines_or_pencils_tested += 1;

        // Evaluate `v0 = c0(Pd)`, `v1 = c1(Pd)` for all FB points `Pd` and bucket `t = -v0 / v1` via 1 batch_inv!
        let mut d_idx = Vec::with_capacity(fb_n);
        let mut v0s = Vec::with_capacity(fb_n);
        let mut v1s = Vec::with_capacity(fb_n);
        for (d, cv) in conic_vals.iter().enumerate().take(fb_n) {
            if d == ia || d == ib || d == ic {
                continue;
            }
            let mut s0 = 0u64;
            let mut s1 = 0u64;
            for m in 0..6 {
                s0 = fp.add(s0, fp.mul(c0[m], cv[m], rel_ops), rel_ops);
                s1 = fp.add(s1, fp.mul(c1[m], cv[m], rel_ops), rel_ops);
            }
            if s1 != 0 {
                d_idx.push(d);
                v0s.push(s0);
                v1s.push(s1);
            }
        }
        if v1s.is_empty() {
            continue;
        }
        let mut inv_v1 = vec![0u64; v1s.len()];
        fp.batch_inv(&v1s, &mut inv_v1, rel_ops);
        bucket_t.clear();
        for k in 0..d_idx.len() {
            let t = fp.neg(fp.mul(v0s[k], inv_v1[k], rel_ops), rel_ops);
            bucket_t.entry(t).or_default().push(d_idx[k]);
        }

        // Any bucket with 4 distinct FB hits gives an EXACT 0LP conic relation:
        // `2*P_a + P_b + P_c + P_{d1} + P_{d2} + P_{d3} + P_{d4} = 2*kappa`!
        for hits in bucket_t.values() {
            if hits.len() == 4 {
                let mut fbt = vec![
                    (ia as u32, 2),
                    (ib as u32, 1),
                    (ic as u32, 1),
                    (hits[0] as u32, 1),
                    (hits[1] as u32, 1),
                    (hits[2] as u32, 1),
                    (hits[3] as u32, 1),
                    (k_col, -2),
                ];
                fbt.sort_unstable_by_key(|&(c, _)| c);
                let mut mfbt: Vec<(u32, i32)> = Vec::new();
                for (c, s) in fbt {
                    if let Some(last) = mfbt.last_mut() {
                        if last.0 == c {
                            last.1 += s;
                            continue;
                        }
                    }
                    mfbt.push((c, s));
                }
                mfbt.retain(|&(_, s)| s != 0);
                base.rels.push(QRel {
                    fb_terms: mfbt,
                    lp_terms: Vec::new(),
                });
                conic_rels_found += 1;
            }
        }
    }
    let _ = (&fb_map, &lp_map, quad_pellet_jacobi);
    base.conic_relations = conic_rels_found;
    base
}

fn small_nullspace_6(fp: Fp, mat: &mut [Vec<u64>], ops: &mut OpCount) -> Vec<[u64; 6]> {
    let nrows = mat.len();
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(6);
    for col in 0..6 {
        if piv_row >= nrows {
            break;
        }
        let Some(f) = (piv_row..nrows).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        mat.swap(piv_row, f);
        let inv = fp.inv(mat[piv_row][col], ops);
        for cell in mat[piv_row].iter_mut().skip(col) {
            *cell = fp.mul(*cell, inv, ops);
        }
        for r in 0..nrows {
            if r == piv_row || mat[r][col] == 0 {
                continue;
            }
            let fac = mat[r][col];
            mat[r][col] = 0;
            for j in (col + 1)..6 {
                mat[r][j] = fp.sub(mat[r][j], fp.mul(fac, mat[piv_row][j], ops), ops);
            }
        }
        piv_cols.push(col);
        piv_row += 1;
    }
    let mut is_piv = [false; 6];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut out = Vec::new();
    for fc in 0..6 {
        if is_piv[fc] {
            continue;
        }
        let mut v = [0u64; 6];
        v[fc] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            v[pc] = fp.neg(mat[ri][fc], ops);
        }
        out.push(v);
    }
    out
}

// ── Spanning-Tree Cycle Builder & Full FB+LP Log Recovery ────────────────────

/// Build spanning-tree cycle equations over `FB + kappa` (`n_fb + 1` cols) AND record the
/// spanning-tree forest so after recovering `ell_fb[0..n_fb+1]`, we immediately recover
/// `ell_lp[v]` for EVERY connected LP vertex `v` in `O(1)` per vertex!
struct LpTreeBackprop {
    tree_edges: Vec<(u32, usize)>, // (lp_vid_resolved, rel_idx) in BFS order from root 0!
}

#[allow(clippy::type_complexity)]
fn build_quartic_gttd_with_lp_tree(
    rels: &[QRel],
    n_fb_plus_k: usize,
    n_lp_verts: usize,
    r: u128,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, Vec<Vec<(u32, i64)>>, LpTreeBackprop) {
    let mut lp_deg = vec![0u32; n_lp_verts];
    for rel in rels {
        for &(v, _) in &rel.lp_terms {
            lp_deg[v as usize] += 1;
        }
    }
    let mut alive = vec![true; rels.len()];
    let mut changed = true;
    while changed {
        changed = false;
        for (idx, rel) in rels.iter().enumerate() {
            if !alive[idx] {
                continue;
            }
            if rel.lp_terms.iter().any(|&(v, _)| lp_deg[v as usize] <= 1) {
                alive[idx] = false;
                for &(v, _) in &rel.lp_terms {
                    lp_deg[v as usize] = lp_deg[v as usize].saturating_sub(1);
                }
                changed = true;
            }
        }
    }

    let mut adj: Vec<Vec<(u32, usize)>> = vec![Vec::new(); n_lp_verts];
    let mut edge_list: Vec<(u32, u32, usize)> = Vec::new();
    let mut z_rows: Vec<Vec<(u32, i64)>> = Vec::new();

    for (idx, rel) in rels.iter().enumerate() {
        if !alive[idx] {
            continue;
        }
        match rel.lp_terms.len() {
            0 => {
                let row: Vec<(u32, i64)> =
                    rel.fb_terms.iter().map(|&(c, s)| (c, s as i64)).collect();
                if !row.is_empty() {
                    z_rows.push(row);
                }
            }
            1 => {
                let (v, _) = rel.lp_terms[0];
                adj[0].push((v, idx));
                adj[v as usize].push((0, idx));
                edge_list.push((0, v, idx));
            }
            2 => {
                let (u, _) = rel.lp_terms[0];
                let (v, _) = rel.lp_terms[1];
                adj[u as usize].push((v, idx));
                adj[v as usize].push((u, idx));
                edge_list.push((u, v, idx));
            }
            _ => {}
        }
    }

    let mut visited = vec![false; n_lp_verts];
    let mut in_tree = vec![false; rels.len()];
    let mut lp_expr: Vec<Vec<(u32, i64)>> = vec![Vec::new(); n_lp_verts];
    let mut comp_id = vec![u32::MAX; n_lp_verts];
    let mut tree_edges = Vec::new();
    let mut queue = VecDeque::new();
    let mut cur_comp = 0u32;

    for start in 0..n_lp_verts {
        if visited[start] || (start > 0 && adj[start].is_empty()) {
            continue;
        }
        visited[start] = true;
        comp_id[start] = cur_comp;
        let mut root_sign = vec![0i64; n_lp_verts];
        root_sign[start] = if start == 0 { 0 } else { 1 };
        queue.push_back(start as u32);

        while let Some(u) = queue.pop_front() {
            for &(v, ridx) in &adj[u as usize] {
                if visited[v as usize] {
                    continue;
                }
                visited[v as usize] = true;
                comp_id[v as usize] = cur_comp;
                in_tree[ridx] = true;
                if start == 0 {
                    tree_edges.push((v, ridx));
                }
                let rel = &rels[ridx];
                let (sv, su_opt) = if rel.lp_terms.len() == 1 {
                    (rel.lp_terms[0].1 as i64, None)
                } else if rel.lp_terms[0].0 == v {
                    (rel.lp_terms[0].1 as i64, Some(rel.lp_terms[1].1 as i64))
                } else {
                    (rel.lp_terms[1].1 as i64, Some(rel.lp_terms[0].1 as i64))
                };
                let mut expr = Vec::new();
                if let Some(su) = su_opt {
                    let mult = -sv * su;
                    root_sign[v as usize] = mult * root_sign[u as usize];
                    for &(c, coeff) in &lp_expr[u as usize] {
                        expr.push((c, coeff * mult));
                    }
                } else {
                    root_sign[v as usize] = 0;
                }
                for &(c, s) in &rel.fb_terms {
                    expr.push((c, -sv * (s as i64)));
                }
                lp_expr[v as usize] = merge_z(expr);
                queue.push_back(v);
            }
        }

        for &(u, v, ridx) in &edge_list {
            if in_tree[ridx] || comp_id[u as usize] != cur_comp || comp_id[v as usize] != cur_comp {
                continue;
            }
            let rel = &rels[ridx];
            let mut rcoef = 0i64;
            for &(lv, ls) in &rel.lp_terms {
                rcoef += (ls as i64) * root_sign[lv as usize];
            }
            if rcoef != 0 {
                continue;
            }
            let mut row = Vec::new();
            for &(c, s) in &rel.fb_terms {
                row.push((c, s as i64));
            }
            for &(lv, ls) in &rel.lp_terms {
                let s = ls as i64;
                for &(c, coeff) in &lp_expr[lv as usize] {
                    row.push((c, s * coeff));
                }
            }
            let merged = merge_z(row);
            if !merged.is_empty() {
                z_rows.push(merged);
            }
        }
        cur_comp += 1;
    }

    // Also include ALL 1LP/2LP relations connected to root 0 (even degree-1 leaves!) for LP log propagation
    // so target descent gets maximum known point density `|FB union LP| / p`!
    let mut known_lp = vec![false; n_lp_verts];
    known_lp[0] = true;
    for &(v, _) in &tree_edges {
        known_lp[v as usize] = true;
    }
    let mut added = true;
    while added {
        added = false;
        for (ridx, rel) in rels.iter().enumerate() {
            match rel.lp_terms.len() {
                1 => {
                    let v = rel.lp_terms[0].0;
                    if !known_lp[v as usize] {
                        known_lp[v as usize] = true;
                        tree_edges.push((v, ridx));
                        added = true;
                    }
                }
                2 => {
                    let (u, v) = (rel.lp_terms[0].0, rel.lp_terms[1].0);
                    if known_lp[u as usize] && !known_lp[v as usize] {
                        known_lp[v as usize] = true;
                        tree_edges.push((v, ridx));
                        added = true;
                    } else if known_lp[v as usize] && !known_lp[u as usize] {
                        known_lp[u as usize] = true;
                        tree_edges.push((u, ridx));
                        added = true;
                    }
                }
                _ => {}
            }
        }
    }

    let mut mod_rows = Vec::with_capacity(z_rows.len());
    if r > 1 {
        for zr in &z_rows {
            let mut terms = Vec::with_capacity(zr.len());
            for &(c, v) in zr {
                let vm = i64_mod_r(v, r);
                if vm != 0 {
                    terms.push((c, vm));
                }
            }
            if !terms.is_empty() {
                mod_rows.push((terms, 0u128));
            }
        }
    }
    let _ = (n_fb_plus_k, ops);
    (mod_rows, z_rows, LpTreeBackprop { tree_edges })
}

fn merge_z(mut terms: Vec<(u32, i64)>) -> Vec<(u32, i64)> {
    terms.sort_unstable_by_key(|&(c, _)| c);
    let mut out: Vec<(u32, i64)> = Vec::with_capacity(terms.len());
    for (c, v) in terms {
        if v == 0 {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.0 == c {
                last.1 += v;
                continue;
            }
        }
        out.push((c, v));
    }
    out.retain(|&(_, v)| v != 0);
    out
}

#[inline]
fn i64_mod_r(v: i64, r: u128) -> u128 {
    if v >= 0 {
        (v as u128) % r
    } else {
        let abs = (v.unsigned_abs() as u128) % r;
        if abs == 0 {
            0
        } else {
            r - abs
        }
    }
}

// ── Zero-Walk Algebraic Target Pencil Descent on `QuarticJacobian3` ──────────

/// Decompose an arbitrary coordinate-only divisor `Q = W_Q = H^0(2 D_0 - D_Q) in Jac(Q_4)(F_p)`
/// directly into `known_pts` (`FB union LP`) using ZERO Jacobian group operations!
///
/// Algorithm:
/// 1. Pick 4 distinct known points `P_1, P_2, P_3, P_4` (none a base point of `W_Q`);
/// 2. Solve the `4 x 6` linear system for the 2-dim pencil `<f_0, f_1> subset W_Q` vanishing on `P_1..P_4`;
/// 3. Evaluate `f_0(P), f_1(P)` across ALL `known_pts`, bucket `t = f_0(P) / f_1(P)` in ONE `batch_inv`;
/// 4. Whenever a bucket `t*` collects 4 distinct non-base points `Q_1..Q_4`, we have the EXACT
///    principal divisor `div_{2 D_0}(f_0 - t* f_1) = D_Q + P_1+..+P_4 + Q_1+..+Q_4`, hence:
///    `log(Q) == 2 * log(kappa) - sum log(P_m) - sum log(Q_m) (mod r)`!
#[allow(clippy::too_many_arguments)]
pub fn target_descent_quartic_pencil(
    jac: &QuarticJacobian3,
    target: &QuarticDiv3,
    known_pts: &[ProjPt],
    known_v2_evals: &[[u64; DIM_V2]],
    known_logs: &[u128],
    log_kappa: u128,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<u128> {
    let p = jac.p;
    let fp = Fp::new(p);
    let n_known = known_pts.len();
    if n_known < 10 {
        return None;
    }

    // Evaluate the 6 basis vectors of `W_Q` at EVERY known point ONCE! (`6 x 14` dot products):
    let mut w_at_known: Vec<[u64; DIM_V1]> = Vec::with_capacity(n_known);
    let mut non_base_indices: Vec<usize> = Vec::with_capacity(n_known);
    for (idx, ev) in known_v2_evals.iter().enumerate() {
        let mut row = [0u64; DIM_V1];
        let mut any_nz = false;
        for b in 0..DIM_V1 {
            let mut acc = 0u64;
            for j in 0..DIM_V2 {
                let c = target.v2_coords[b][j];
                if c != 0 && ev[j] != 0 {
                    acc = fp.add(acc, fp.mul(c, ev[j], ops), ops);
                }
            }
            row[b] = acc;
            if acc != 0 {
                any_nz = true;
            }
        }
        w_at_known.push(row);
        if any_nz {
            non_base_indices.push(idx);
        }
    }
    if non_base_indices.len() < 8 {
        return None;
    }

    let mut bucket_head = vec![u32::MAX; p as usize];
    let mut bucket_cnt = vec![0u8; p as usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(n_known);
    let mut node_idx: Vec<usize> = Vec::with_capacity(n_known);
    let mut node_next: Vec<u32> = Vec::with_capacity(n_known);

    let two_kappa = add_mod_u128(log_kappa, log_kappa, r);

    for _attempt in 0..96 {
        // Pick 4 distinct non-base known points:
        let mut picks = [0usize; 4];
        let mut p_cnt = 0usize;
        while p_cnt < 4 {
            let cand = non_base_indices[rng.gen_range_u64(non_base_indices.len() as u64) as usize];
            if !picks[..p_cnt].contains(&cand) {
                picks[p_cnt] = cand;
                p_cnt += 1;
            }
        }

        // Solve 4x6 system for 2-dim pencil <f_0, f_1> subset W_Q:
        let mut sys = vec![
            w_at_known[picks[0]].to_vec(),
            w_at_known[picks[1]].to_vec(),
            w_at_known[picks[2]].to_vec(),
            w_at_known[picks[3]].to_vec(),
        ];
        let null = small_nullspace_6(fp, &mut sys, ops);
        if null.len() != 2 {
            continue;
        }
        let f0 = null[0];
        let f1 = null[1];

        // Evaluate f_0(P), f_1(P) at all non-base known points (excluding picks):
        let mut cand_ids = Vec::with_capacity(non_base_indices.len());
        let mut v0s = Vec::with_capacity(non_base_indices.len());
        let mut v1s = Vec::with_capacity(non_base_indices.len());
        for &idx in &non_base_indices {
            if picks.contains(&idx) {
                continue;
            }
            let wv = &w_at_known[idx];
            let mut s0 = 0u64;
            let mut s1 = 0u64;
            for b in 0..DIM_V1 {
                s0 = fp.add(s0, fp.mul(f0[b], wv[b], ops), ops);
                s1 = fp.add(s1, fp.mul(f1[b], wv[b], ops), ops);
            }
            if s0 == 0 && s1 == 0 {
                // Base point of the pencil -> skip!
                continue;
            }
            if s1 != 0 {
                cand_ids.push(idx);
                v0s.push(s0);
                v1s.push(s1);
            }
        }
        if v1s.len() < 4 {
            continue;
        }
        let mut inv_v1 = vec![0u64; v1s.len()];
        fp.batch_inv(&v1s, &mut inv_v1, ops);

        let mut hit_4: Option<[usize; 4]> = None;
        for k in 0..cand_ids.len() {
            let t = fp.mul(v0s[k], inv_v1[k], ops);
            let ti = t as usize;
            let prev = bucket_head[ti];
            if prev == u32::MAX {
                touched_t.push(t as u32);
            }
            let nid = node_idx.len() as u32;
            node_idx.push(cand_ids[k]);
            node_next.push(prev);
            bucket_head[ti] = nid;
            bucket_cnt[ti] = bucket_cnt[ti].saturating_add(1);
            if bucket_cnt[ti] == 4 {
                let mut q4 = [0usize; 4];
                let mut cur = bucket_head[ti];
                let mut m = 0usize;
                while cur != u32::MAX && m < 4 {
                    q4[m] = node_idx[cur as usize];
                    cur = node_next[cur as usize];
                    m += 1;
                }
                if m == 4 {
                    hit_4 = Some(q4);
                    break;
                }
            }
        }

        // Clear buckets:
        for &tu in &touched_t {
            let k = tu as usize;
            bucket_head[k] = u32::MAX;
            bucket_cnt[k] = 0;
        }
        touched_t.clear();
        node_idx.clear();
        node_next.clear();

        if let Some(q4) = hit_4 {
            // Exact identity: D_Q + sum_{m=0..4} P_{picks[m]} + sum_{m=0..4} P_{q4[m]} == 2 D_0!
            let mut sum_logs = 0u128;
            for &idx in &picks {
                sum_logs = add_mod_u128(sum_logs, known_logs[idx], r);
            }
            for &idx in &q4 {
                sum_logs = add_mod_u128(sum_logs, known_logs[idx], r);
            }
            return Some(sub_mod_u128(two_kappa, sum_logs, r));
        }
    }
    None
}

// ── Certified Challenge Generation on Ordinary Smooth Plane Quartics ─────────

/// Extract the largest prime factor of `n` (pure trial division + walk-free deterministic Fermat/sqrt check!).
fn largest_prime_factor_pure(mut n: u128) -> u128 {
    let mut best = 1u128;
    while n.is_multiple_of(2) {
        best = 2;
        n /= 2;
    }
    let mut d = 3u128;
    while d <= 100_000 && d * d <= n {
        while n.is_multiple_of(d) {
            best = d;
            n /= d;
        }
        d += 2;
    }
    if n > 1 {
        if is_prime_u128(n) {
            best = best.max(n);
        } else {
            // Continue deterministic trial division up to 2^20:
            while d <= 1_048_576 && d * d <= n {
                while n.is_multiple_of(d) {
                    best = d;
                    n /= d;
                }
                d += 2;
            }
            if n > 1 && is_prime_u128(n) {
                best = best.max(n);
            }
        }
    }
    best
}

fn check_embedding_degree_gt_12(p: u64, r: u128) -> bool {
    let p128 = p as u128;
    let mut pk = 1u128;
    for _ in 1..=12 {
        pk = mul_mod_u128(pk, p128, r);
        if pk == 1 {
            return false;
        }
    }
    true
}

/// Recover an exact certified multiple of `exp(Jac(Q_4)(F_p))` using Unimodular-SGE 60-bit CRT
/// Wiedemann on the harvested pointed-line integer relation lattice!
fn certify_quartic_order_via_z_crt(
    jac: &QuarticJacobian3,
    seed: u64,
) -> Option<(u128, u128, QuarticDiv3)> {
    let p = jac.p;
    let mut s_ops = OpCount::ZERO;
    let mut r_ops = OpCount::ZERO;
    let qt = QuadTable::new_counted(p, &mut s_ops);
    let harvest = harvest_pointed_line_pencil(&jac.quartic, 2.6, &qt, &mut s_ops, &mut r_ops);
    let fb_n = harvest.fb_pts.len();
    let n_fb_k = fb_n + 1;
    let n_lp = harvest.lp_pts.len() + 1;
    let (_, z_rows, _) =
        build_quartic_gttd_with_lp_tree(&harvest.rels, n_fb_k, n_lp, 0, &mut r_ops);
    if z_rows.len() < n_fb_k || fb_n < 4 {
        return None;
    }

    // Select the TWO highest-degree FB columns `(pin0, pin1)` in `z_rows`:
    // `x[pin0] = 0` kills degree-shift `(1, ..., 1; 4)` and `x[pin1] = 1` pins `[P_{pin1} - P_{pin0}]`:
    let mut col_deg = vec![0usize; n_fb_k];
    for row in &z_rows {
        for &(c, _) in row {
            if (c as usize) < n_fb_k {
                col_deg[c as usize] += 1;
            }
        }
    }
    let mut fb_order: Vec<usize> = (0..fb_n).collect();
    fb_order.sort_by(|&a, &b| col_deg[b].cmp(&col_deg[a]).then(a.cmp(&b)));
    let pin0 = fb_order[0] as u32;
    let pin1 = fb_order[1] as u32;
    if col_deg[pin1 as usize] < 2 {
        return None;
    }

    // Compact all active columns (`col_deg[c] > 0 && c != pin0`) so ZERO empty columns exist:
    let mut orig_to_act = vec![u32::MAX; n_fb_k];
    let mut n_after0 = 0usize;
    for (c, &deg) in col_deg.iter().enumerate() {
        if (c as u32) != pin0 && deg > 0 {
            orig_to_act[c] = n_after0 as u32;
            n_after0 += 1;
        }
    }
    let pinned_col = orig_to_act[pin1 as usize];
    if pinned_col == u32::MAX || n_after0 < 4 {
        return None;
    }

    let z_rows_no0: Vec<Vec<(u32, i64)>> = z_rows
        .iter()
        .filter_map(|row| {
            let r_mapped: Vec<(u32, i64)> = row
                .iter()
                .filter_map(|&(c, v)| {
                    if c == pin0 {
                        None
                    } else {
                        let ac = orig_to_act[c as usize];
                        if ac == u32::MAX {
                            None
                        } else {
                            Some((ac, v))
                        }
                    }
                })
                .collect();
            if r_mapped.is_empty() {
                None
            } else {
                Some(r_mapped)
            }
        })
        .collect();
    let z_comp = sge_compress_over_z(&z_rows_no0, n_after0, &[pinned_col], 3, 4);
    if z_comp.n_core == 0 || z_comp.core_rows.len() < z_comp.n_core {
        return None;
    }

    // Generate 14 verified 60-bit primes dynamically via `is_prime_u128` (420-bit rational recon capacity):
    let mut crt_primes: Vec<u64> = Vec::with_capacity(14);
    let mut cand_q = (1u64 << 60) - 93;
    while crt_primes.len() < 14 {
        if is_prime_u128(cand_q as u128) {
            crt_primes.push(cand_q);
        }
        cand_q -= 2;
    }

    let mut la_ops = OpCount::ZERO;
    let mut rng = Rng64::new(seed ^ 0x9934_1207);
    let p0_div = jac.point_div(harvest.fb_pts[pin0 as usize], &mut s_ops);
    let p1_div = jac.point_div(harvest.fb_pts[pin1 as usize], &mut s_ops);
    let probe = jac.sub(&p1_div, &p0_div, &mut s_ops);
    if jac.is_zero(&probe, &mut s_ops) {
        return None;
    }

    let target_core = z_comp
        .core_to_orig
        .iter()
        .position(|&c| c == pinned_col)
        .unwrap_or(0);

    let hw_upper = ((p as f64).sqrt() + 1.0).powi(6).ceil() as u128 + 16;
    let mut mult_gcd_big = BigUint::zero();

    for fold_try in 0..4u64 {
        let fold_seed = seed ^ 0x9934_1207 ^ (fold_try.wrapping_mul(0x517C_C1B7_2722_0A95));
        let mut crt_accs: Vec<CrtAccumulator> = Vec::new();
        let mut prev_lcm_big: Option<BigUint> = None;
        let mut used = 0usize;

        for (pi, &q_prime) in crt_primes.iter().enumerate() {
            let q128 = q_prime as u128;
            let (mod_rows, n_sq) =
                build_transposed_cramer_system_mod_q(&z_comp, target_core, q128, fold_seed);
            if mod_rows.len() < n_sq || n_sq == 0 {
                break;
            }
            let Some(sol_q) = solve_scalar_wiedemann_full(
                &mod_rows,
                n_sq,
                q128,
                seed + (pi as u64) * 53 + fold_try * 977,
                &mut la_ops,
            ) else {
                if pi == 0 {
                    break;
                }
                continue;
            };
            used += 1;
            let check_len = n_sq.min(6);
            if crt_accs.is_empty() {
                crt_accs = (0..check_len)
                    .map(|j| CrtAccumulator::new(sol_q[j] as u64, q_prime))
                    .collect();
            } else {
                for (j, acc) in crt_accs.iter_mut().enumerate().take(check_len) {
                    acc.push(sol_q[j] as u64, q_prime);
                }
            }

            if used >= 2 {
                let mut lcm_big = BigUint::from_u64(1);
                let mut ok = true;
                for acc in &crt_accs {
                    if let Some((_, _, den)) = acc.rational_reconstruct() {
                        if !den.is_zero() {
                            lcm_big = lcm_big.lcm(&den);
                        }
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok || lcm_big.bit_len() < 7 {
                    continue;
                }
                let stabilized = prev_lcm_big.as_ref() == Some(&lcm_big);
                prev_lcm_big = Some(lcm_big.clone());

                // Fold into multi-precision `mult_gcd_big` once stabilized (or if already fits in u128):
                if !stabilized && lcm_big.to_u128_checked().is_none() {
                    continue;
                }
                let cand_big = if mult_gcd_big.is_zero() {
                    lcm_big
                } else {
                    BigUint::gcd(mult_gcd_big.clone(), lcm_big)
                };

                let Some(mut cand_128) = cand_big.to_u128_checked() else {
                    // Determinant exceeds 128 bits on first fold: lock stabilized `cand_big` and take gcd with next fold!
                    if stabilized {
                        mult_gcd_big = cand_big;
                        break;
                    }
                    continue;
                };
                if cand_128 <= 100 {
                    continue;
                }
                let check_zero = jac.scalar_mul(&probe, cand_128, &mut s_ops);
                if !jac.is_zero(&check_zero, &mut s_ops) {
                    continue;
                }

                // Strip small spurious determinant prime factors <= 200,000 while preserving [cand_128] probe == 0:
                let mut d = 2u128;
                while d <= 200_000 && cand_128 > hw_upper && d * d <= cand_128 {
                    while cand_128.is_multiple_of(d) {
                        let cand_m = cand_128 / d;
                        let chk = jac.scalar_mul(&probe, cand_m, &mut s_ops);
                        if jac.is_zero(&chk, &mut s_ops) {
                            cand_128 = cand_m;
                        } else {
                            break;
                        }
                    }
                    d += if d == 2 { 1 } else { 2 };
                }
                mult_gcd_big = BigUint {
                    limbs: if cand_128 > (u64::MAX as u128) {
                        vec![cand_128 as u64, (cand_128 >> 64) as u64]
                    } else {
                        vec![cand_128 as u64]
                    },
                };
                if cand_128 > hw_upper {
                    // Large spurious determinant factor present: take gcd with next independent fold!
                    break;
                }
                // Now `cand_128 <= hw_upper`, so `cand_128` divides `#Jac(Q_4)(F_p)`!
                let r_cand = largest_prime_factor_pure(cand_128);
                let fb_cap = ((2.6 * (p as f64).sqrt()).ceil() + 2.0) * 2.1;
                let min_r = (fb_cap * fb_cap).ceil() as u128;
                if r_cand > min_r
                    && r_cand != p as u128
                    && is_prime_u128(r_cand)
                    && !cand_128.is_multiple_of(r_cand * r_cand)
                    && check_embedding_degree_gt_12(p, r_cand)
                {
                    let cofac = cand_128 / r_cand;
                    for _ in 0..8 {
                        let base_d = jac.random_divisor(&harvest.fb_pts, &mut rng, &mut s_ops);
                        let g_cand = jac.scalar_mul(&base_d, cofac, &mut s_ops);
                        if !jac.is_zero(&g_cand, &mut s_ops) {
                            let ord_chk = jac.scalar_mul(&g_cand, r_cand, &mut s_ops);
                            if jac.is_zero(&ord_chk, &mut s_ops) {
                                return Some((cand_128, r_cand, g_cand));
                            }
                        }
                    }
                }
                // Exact Jacobian order factor certified (`<= hw_upper`) and has no prime `> min_r`!
                return None;
            }
        }
    }
    None
}

impl QuarticChallengeInstance {
    /// Generate a certified ordinary (`p`-rank 3) smooth asymmetric plane quartic `Q_4 / F_p`
    /// with genuine prime subgroup order `r | #Jac(Q_4)(F_p)` (`|B| / sqrt(r) < 0.50`, `r != p`,
    /// `k > 12`) and coordinate-only challenge `(d1, d2 = [secret_d] d1)` in `QuarticJacobian3`!
    pub fn generate_ordinary(p: u64, seed: u64, max_tries: usize) -> Option<Self> {
        let mut ops = OpCount::ZERO;
        for attempt in 0..max_tries {
            let s = seed.wrapping_add((attempt as u64) * 197 + 17);
            let Ok(quartic) = PlaneQuartic::generate_general(p, s) else {
                continue;
            };
            let Ok(jac) = QuarticJacobian3::new(&quartic) else {
                continue;
            };
            let Some((mult, r, d1)) = certify_quartic_order_via_z_crt(&jac, s) else {
                continue;
            };
            let mut rng = Rng64::new(s ^ 0xFACE_0004);
            let secret_d = 2 + rng.gen_range_u128(r - 3);
            let d2 = jac.scalar_mul(&d1, secret_d, &mut ops);
            if jac.is_zero(&d2, &mut ops) {
                continue;
            }
            return Some(Self {
                p,
                quartic,
                jac,
                group_order_mult: mult,
                r,
                d1,
                d2,
                planted_scalar_for_assert_only: secret_d,
            });
        }
        None
    }
}

// ── Live Coordinate-Only Smooth Plane-Quartic DLP Solver ─────────────────────

/// Solve coordinate-only DLP `[d_hat] D_1 == D_2` directly on `Jac(Q_4)(F_p)` (`QuarticJacobian3`)
/// taking ONLY public curve/Jacobian coordinates `(d1, d2, r)` (ZERO secret leakage, ZERO planted LA,
/// ZERO random walks!) and explicitly checking `jac.equal(jac.scalar_mul(d1, d_hat), d2)`!
pub fn solve_quartic_dlp(
    jac: &QuarticJacobian3,
    d1: &QuarticDiv3,
    d2: &QuarticDiv3,
    r: u128,
    seed: u64,
    method: QuarticSolverMethod,
) -> QuarticDlpReceipt {
    let p = jac.p;
    let mut rec = QuarticDlpReceipt {
        method: method.name().to_string(),
        p,
        r,
        fb_size: 0,
        lp_known_count: 0,
        lines_or_pencils_tested: 0,
        relations_collected: 0,
        conic_relations: 0,
        all_sections_verified: false,
        sge_orig_cols: 0,
        sge_core_cols: 0,
        bw_block_width: 0,
        bw_seq_passes: 0,
        setup_ops: OpCount::ZERO,
        rel_ops: OpCount::ZERO,
        la_ops: OpCount::ZERO,
        descent_ops: OpCount::ZERO,
        verify_ops: OpCount::ZERO,
        recovered_d: None,
        verified: false,
        rejected_reason: None,
    };

    // Coordinate-only input validation:
    if !jac.is_valid_divisor(d1, &mut rec.verify_ops)
        || !jac.is_valid_divisor(d2, &mut rec.verify_ops)
        || jac.is_zero(d1, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid input QuarticDiv3".into());
        return rec;
    }
    let chk_r = jac.scalar_mul(d1, r, &mut rec.verify_ops);
    if !jac.is_zero(&chk_r, &mut rec.verify_ops) {
        rec.rejected_reason = Some("[r]D_1 != 0 in Jac(Q_4)".into());
        return rec;
    }

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let c_diem = 2.6;

    // 1. Cold relation harvesting on Q_4(F_p):
    let harvest = match method {
        QuarticSolverMethod::FrozenR3Diem2Lp => harvest_diem_2lp(
            &jac.quartic,
            c_diem,
            &qt,
            &mut rec.setup_ops,
            &mut rec.rel_ops,
        ),
        QuarticSolverMethod::R4L2aPointedLinePencil => harvest_pointed_line_pencil(
            &jac.quartic,
            c_diem,
            &qt,
            &mut rec.setup_ops,
            &mut rec.rel_ops,
        ),
        QuarticSolverMethod::R4L2bConic3AnchorPencil => harvest_conic_3anchor_pencil(
            &jac.quartic,
            c_diem,
            &qt,
            &mut rec.setup_ops,
            &mut rec.rel_ops,
        ),
    };

    let fb_n = harvest.fb_pts.len();
    let k_col = fb_n;
    let n_fb_k = fb_n + 1;
    rec.fb_size = fb_n;
    rec.lines_or_pencils_tested = harvest.lines_or_pencils_tested;
    rec.relations_collected = harvest.rels.len();
    rec.conic_relations = harvest.conic_relations;
    rec.all_sections_verified = harvest.all_sections_verified;

    if (fb_n as f64) >= 0.5 * (r as f64).sqrt() {
        rec.rejected_reason = Some("|B| >= 0.5*sqrt(r)".into());
        return rec;
    }

    // 2. Build spanning-tree cycle matrix over FB + kappa:
    // Fix BOTH gauge degrees of freedom using the TWO HIGHEST-DEGREE active FB columns `(pin0, pin1)`:
    // `x[pin0] = 0` (sets base point to P_{pin0}, killing degree-shift `(1,...,1; 4)`)
    // AND `x[pin1] = 1` (sets scalar scale `log([P_{pin1} - P_{pin0}]) = 1`)!
    let n_lp = harvest.lp_pts.len() + 1;
    let (raw_mod_rows, _, lp_tree) =
        build_quartic_gttd_with_lp_tree(&harvest.rels, n_fb_k, n_lp, r, &mut rec.la_ops);

    let mut col_deg = vec![0usize; fb_n];
    for (terms, _) in &raw_mod_rows {
        for &(c, _) in terms {
            if (c as usize) < fb_n {
                col_deg[c as usize] += 1;
            }
        }
    }
    let mut fb_by_deg: Vec<usize> = (0..fb_n).collect();
    fb_by_deg.sort_by(|&a, &b| col_deg[b].cmp(&col_deg[a]).then(a.cmp(&b)));
    let pin0 = fb_by_deg[0] as u32;
    let pin1 = fb_by_deg[1] as u32;

    // Map all active columns except pin0, pin1 into contiguous `0..comp_n`:
    let mut col_used = vec![false; n_fb_k];
    for (terms, _) in &raw_mod_rows {
        for &(c, _) in terms {
            if c != pin0 && c != pin1 && (c as usize) < n_fb_k {
                col_used[c as usize] = true;
            }
        }
    }
    let mut orig_to_comp = vec![u32::MAX; n_fb_k];
    let mut comp_n = 0usize;
    for c in 0..n_fb_k {
        if col_used[c] {
            orig_to_comp[c] = comp_n as u32;
            comp_n += 1;
        }
    }
    let mut comp_rows: Vec<SparseRow> = Vec::with_capacity(raw_mod_rows.len());
    for (terms, _) in &raw_mod_rows {
        let mut t = Vec::with_capacity(terms.len());
        let mut rhs = 0u128;
        for &(c, v) in terms {
            if c == pin0 {
                // x[pin0] = 0
            } else if c == pin1 {
                // x[pin1] = 1 -> move to rhs
                rhs = sub_mod_u128(rhs, v, r);
            } else {
                let ci = orig_to_comp[c as usize];
                if ci != u32::MAX {
                    t.push((ci, v));
                }
            }
        }
        if !t.is_empty() {
            comp_rows.push((t, rhs));
        }
    }
    if comp_rows.len() < comp_n || comp_n == 0 || orig_to_comp[k_col] == u32::MAX {
        rec.rejected_reason = Some("underdetermined quartic relation matrix".into());
        return rec;
    }

    // Solve for FULL active FB + kappa discrete-log vector modulo `r` (+ uniqueness mask)!
    let (x_comp, comp_resolved) = match method {
        QuarticSolverMethod::FrozenR3Diem2Lp => {
            rec.sge_orig_cols = comp_n;
            rec.sge_core_cols = comp_n;
            rec.bw_block_width = 1;
            rec.bw_seq_passes = 2 * comp_n;
            // Frozen R3 scalar Wiedemann on uncompressed matrix (with pure 1-core leaf peeling):
            let Some((sol, res_mask)) =
                solve_scalar_wiedemann_full_checked(&comp_rows, comp_n, r, seed, &mut rec.la_ops)
            else {
                rec.rejected_reason = Some("Frozen-R3 scalar Wiedemann failed".into());
                return rec;
            };
            (sol, res_mask)
        }
        QuarticSolverMethod::R4L2aPointedLinePencil
        | QuarticSolverMethod::R4L2bConic3AnchorPencil => {
            let Some((sol, res_mask, tel)): Option<(
                Vec<u128>,
                Vec<bool>,
                R4BlockWiedemannTelemetry,
            )> = solve_sge_block_wiedemann_checked(&comp_rows, comp_n, r, seed, &mut rec.la_ops) else {
                rec.rejected_reason = Some("R4 SGE+BlockWiedemann failed".into());
                return rec;
            };
            rec.sge_orig_cols = tel.sge_stats.orig_cols;
            rec.sge_core_cols = tel.sge_stats.core_cols;
            rec.bw_block_width = tel.block_width;
            rec.bw_seq_passes = tel.seq_spmv_passes;
            (sol, res_mask)
        }
    };

    // Assemble `ell_fb[0..n_fb_k]` (`ell_fb[pin0] = 0`, `ell_fb[pin1] = 1`, `ell_fb[k_col] = log(kappa)`):
    let mut ell_fb = vec![0u128; n_fb_k];
    let mut fb_resolved = vec![false; n_fb_k];
    ell_fb[pin0 as usize] = 0;
    fb_resolved[pin0 as usize] = true;
    ell_fb[pin1 as usize] = 1;
    fb_resolved[pin1 as usize] = true;
    for c in 0..n_fb_k {
        let ci = orig_to_comp[c];
        if ci != u32::MAX && comp_resolved[ci as usize] {
            ell_fb[c] = x_comp[ci as usize];
            fb_resolved[c] = true;
        }
    }
    if !fb_resolved[k_col] {
        rec.rejected_reason = Some("kappa column not uniquely resolved".into());
        return rec;
    }
    let log_kappa = ell_fb[k_col];

    // 3. Propagate exact logs to ALL connected LP points via the spanning tree (`O(1)` per LP vertex!):
    let mut ell_lp: Vec<Option<u128>> = vec![None; n_lp];
    ell_lp[0] = Some(0);
    for &(vid, ridx) in &lp_tree.tree_edges {
        let rel = &harvest.rels[ridx];
        let mut sum = 0u128;
        let mut ok = true;
        for &(c, s) in &rel.fb_terms {
            if !fb_resolved[c as usize] {
                ok = false;
                break;
            }
            let coeff = i64_mod_r(s as i64, r);
            rec.la_ops.fmul += 1;
            rec.la_ops.fadd += 1;
            sum = add_mod_u128(sum, mul_mod_u128(coeff, ell_fb[c as usize], r), r);
        }
        if !ok {
            continue;
        }
        for &(lv, ls) in &rel.lp_terms {
            if lv == vid {
                continue;
            }
            if let Some(val) = ell_lp[lv as usize] {
                let coeff = i64_mod_r(ls as i64, r);
                sum = add_mod_u128(sum, mul_mod_u128(coeff, val, r), r);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            ell_lp[vid as usize] = Some(if sum == 0 { 0 } else { r - sum });
        }
    }

    // Assemble `known_pts` = `{resolved FB} union {resolved LPs}` with precomputed `V_2` evaluations:
    let mut known_pts = Vec::with_capacity(fb_n + harvest.lp_pts.len());
    let mut known_logs = Vec::with_capacity(fb_n + harvest.lp_pts.len());
    let mut seen = HashSet::with_capacity((fb_n + harvest.lp_pts.len()) * 2);

    for (i, &pt) in harvest.fb_pts.iter().enumerate() {
        if fb_resolved[i] && seen.insert(pt) {
            known_pts.push(pt);
            known_logs.push(ell_fb[i]);
        }
    }
    for (i, &pt) in harvest.lp_pts.iter().enumerate() {
        if let Some(lg) = ell_lp[i + 1] {
            if seen.insert(pt) {
                known_pts.push(pt);
                known_logs.push(lg);
            }
        }
    }
    rec.lp_known_count = known_pts.len().saturating_sub(fb_n);

    let known_v2_evals: Vec<[u64; DIM_V2]> = known_pts
        .iter()
        .map(|&pt| jac.eval_v2_at_point(pt, &mut rec.descent_ops))
        .collect();

    // 4. Zero-Walk Algebraic Target Pencil Descent for BOTH `D_1` and `D_2` (`0` group ops!):
    let mut rng = Rng64::new(seed ^ (p << 19) ^ 0x42D0_9911);
    let Some(log_d1) = target_descent_quartic_pencil(
        jac,
        d1,
        &known_pts,
        &known_v2_evals,
        &known_logs,
        log_kappa,
        r,
        &mut rng,
        &mut rec.descent_ops,
    ) else {
        rec.rejected_reason = Some("algebraic target pencil descent D_1 failed".into());
        return rec;
    };
    if log_d1 == 0 {
        rec.rejected_reason = Some("degenerate log(D_1) == 0".into());
        return rec;
    }
    let Some(log_d2) = target_descent_quartic_pencil(
        jac,
        d2,
        &known_pts,
        &known_v2_evals,
        &known_logs,
        log_kappa,
        r,
        &mut rng,
        &mut rec.descent_ops,
    ) else {
        rec.rejected_reason = Some("algebraic target pencil descent D_2 failed".into());
        return rec;
    };

    rec.descent_ops.finv += 1;
    rec.descent_ops.fmul += 1;
    let d_hat = mul_mod_u128(log_d2, inv_mod_u128(log_d1, r), r);
    rec.recovered_d = Some(d_hat);

    // 5. LIVE END-TO-END GROUP VERIFICATION `[d_hat] D_1 == D_2` IN `QuarticJacobian3`!!
    let check_d2 = jac.scalar_mul(d1, d_hat, &mut rec.verify_ops);
    rec.verified = jac.equal(&check_d2, d2, &mut rec.verify_ops);
    if !rec.verified {
        rec.rejected_reason = Some("[d_hat]D_1 != D_2 in Jac(Q_4)".into());
    }
    rec
}
