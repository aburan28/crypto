//! Round-5 Advance #2: Live Coordinate-Only Pure-IC Solvers on `CompactQuarticJac3` (`Jac(Q_4)(F_p)`)
//! Across a 6-Rung Asymptotic Scaling Ladder (`p in {73, 127, 257, 521, 1031, 2053}`):
//! - `R5-L2a-PointedLine-CompactJac3-LiveDLP`: pointed-line `deg 4 -> deg 3` + SGE + BW +
//!   zero-walk 2D-pencil target descent on `W_Q = H^0(2D_0 - D_Q)` (`dim 6`) + NAF signed-`addflip` verify!
//! - `R5-L2b-Conic2Hit-SlopeBucket-LiveDLP`: 2-hit 3-anchor+tangent conic slope-bucketing
//!   (`deg 8 -> 4 -> 2` zero-Frobenius Pellet-Stickelberger `quad_pellet_jacobi`!) + live DLP!

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use crate::block_wiedemann_b8::{
    solve_scalar_wiedemann_full, solve_sge_block_wiedemann_checked, R4BlockWiedemannTelemetry,
};
use crate::compact_quartic_jac::{CompactQuarticDiv3, CompactQuarticJac3, CKM_V1, CKM_V2};
use crate::field::{
    add_mod_u128, inv_mod_u128, is_prime_u128, mul_mod_u128, sub_mod_u128, BigUint, CrtAccumulator,
    Fp, OpCount, QuadTable, Rng64,
};
use crate::linalg::SparseRow;
use crate::plane_quartic::{PlaneQuartic, ProjPt, QUARTIC_MONS as MONOMIALS};
use crate::plane_quartic_pencil::ShiftedQuartic;
use crate::r4_pellet_ntt::quad_pellet_jacobi;
use crate::sge::{build_transposed_cramer_system_mod_q, sge_compress_over_z};

#[derive(Clone, Debug)]
struct QRel {
    fb_terms: Vec<(u32, i32)>,
    lp_terms: Vec<(u32, i32)>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R5QuarticMethod {
    R5L2aPointedLineCompact,
    R5L2bConic2HitSlopeBucket,
}

impl R5QuarticMethod {
    pub fn name(&self) -> &'static str {
        match self {
            Self::R5L2aPointedLineCompact => "R5-L2a-PointedLine-CompactJac3-LiveDLP",
            Self::R5L2bConic2HitSlopeBucket => "R5-L2b-Conic2Hit-SlopeBucket-LiveDLP",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CompactQuarticChallenge {
    pub p: u64,
    pub quartic: PlaneQuartic,
    pub jac: CompactQuarticJac3,
    pub group_order_mult: u128,
    pub r: u128,
    pub d1: CompactQuarticDiv3,
    pub d2: CompactQuarticDiv3,
    pub planted_scalar_for_assert_only: u128,
}

#[derive(Clone, Debug)]
pub struct R5QuarticDlpReceipt {
    pub method: String,
    pub p: u64,
    pub r: u128,
    pub fb_size: usize,
    pub lp_known_count: usize,
    pub relations_collected: usize,
    pub conic_2hit_relations: usize,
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

impl R5QuarticDlpReceipt {
    pub fn total_fpm(&self) -> u64 {
        self.setup_ops.fpm()
            + self.rel_ops.fpm()
            + self.la_ops.fpm()
            + self.descent_ops.fpm()
            + self.verify_ops.fpm()
    }
}

#[derive(Clone, Debug)]
struct QHarvest {
    fb_pts: Vec<ProjPt>,
    lp_pts: Vec<ProjPt>,
    rels: Vec<QRel>,
    conic_2hit_relations: usize,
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

fn count_cycles(zero_lp: usize, parent: &[u32], edges_c: &[u32], verts_c: &[u32]) -> usize {
    let mut cyc = zero_lp;
    for v in 0..parent.len() {
        if parent[v] == v as u32 && edges_c[v] >= verts_c[v] {
            cyc += (edges_c[v] - verts_c[v] + 1) as usize;
        }
    }
    cyc
}

#[inline]
fn det3(fp: Fp, a: ProjPt, b: ProjPt, c: ProjPt, ops: &mut OpCount) -> u64 {
    let m0 = fp.sub(fp.mul(b[1], c[2], ops), fp.mul(b[2], c[1], ops), ops);
    let m1 = fp.sub(fp.mul(b[0], c[2], ops), fp.mul(b[2], c[0], ops), ops);
    let m2 = fp.sub(fp.mul(b[0], c[1], ops), fp.mul(b[1], c[0], ops), ops);
    fp.add(
        fp.sub(fp.mul(a[0], m0, ops), fp.mul(a[1], m1, ops), ops),
        fp.mul(a[2], m2, ops),
        ops,
    )
}

#[allow(clippy::too_many_arguments)]
fn push_rel(
    quartic: &PlaneQuartic,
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
) -> bool {
    for &pt in section_pts {
        if quartic.eval_counted(pt, ops) != 0 {
            *all_verified = false;
            return false;
        }
    }
    if k_mult == 1 && section_pts.len() == 4 {
        let fp = Fp::new(quartic.p);
        if det3(fp, section_pts[0], section_pts[1], section_pts[2], ops) != 0
            || det3(fp, section_pts[0], section_pts[1], section_pts[3], ops) != 0
        {
            *all_verified = false;
            return false;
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
        return false;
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
        _ => return false,
    }
    rels.push(QRel {
        fb_terms: mfbt,
        lp_terms: mlpt,
    });
    true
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

#[inline]
fn eval_conic(fp: Fp, c: &[u64; 6], pt: ProjPt, ops: &mut OpCount) -> u64 {
    let [x, y, z] = pt;
    let xx = fp.sqr(x, ops);
    let xy = fp.mul(x, y, ops);
    let yy = fp.sqr(y, ops);
    let xz = fp.mul(x, z, ops);
    let yz = fp.mul(y, z, ops);
    let zz = fp.sqr(z, ops);
    let mut acc = fp.mul(c[0], xx, ops);
    acc = fp.add(acc, fp.mul(c[1], xy, ops), ops);
    acc = fp.add(acc, fp.mul(c[2], yy, ops), ops);
    acc = fp.add(acc, fp.mul(c[3], xz, ops), ops);
    acc = fp.add(acc, fp.mul(c[4], yz, ops), ops);
    fp.add(acc, fp.mul(c[5], zz, ops), ops)
}

fn build_3anchor_tangent_conic_pencil(
    quartic: &PlaneQuartic,
    a0: (u64, u64),
    a1: (u64, u64),
    a2: (u64, u64),
    ops: &mut OpCount,
) -> Option<([u64; 6], [u64; 6])> {
    let fp = Fp::new(quartic.p);
    let row_pt = |(x, y): (u64, u64), o: &mut OpCount| -> [u64; 6] {
        [fp.sqr(x, o), fp.mul(x, y, o), fp.sqr(y, o), x, y, 1]
    };
    let mut xp = [1u64; 5];
    let mut yp = [1u64; 5];
    for k in 1..=4 {
        xp[k] = fp.mul(xp[k - 1], a0.0, ops);
        yp[k] = fp.mul(yp[k - 1], a0.1, ops);
    }
    let (mut gx, mut gy) = (0u64, 0u64);
    for (idx, &(ex, ey, _)) in MONOMIALS.iter().enumerate() {
        let c = quartic.coeffs[idx];
        if c == 0 {
            continue;
        }
        if ex > 0 {
            gx = fp.add(
                gx,
                fp.mul(
                    fp.mul(c, ex as u64, ops),
                    fp.mul(xp[(ex - 1) as usize], yp[ey as usize], ops),
                    ops,
                ),
                ops,
            );
        }
        if ey > 0 {
            gy = fp.add(
                gy,
                fp.mul(
                    fp.mul(c, ey as u64, ops),
                    fp.mul(xp[ex as usize], yp[(ey - 1) as usize], ops),
                    ops,
                ),
                ops,
            );
        }
    }
    if gx == 0 && gy == 0 {
        return None;
    }
    let tx = fp.neg(gy, ops);
    let ty = gx;
    let row_tan = [
        fp.dbl(fp.mul(a0.0, tx, ops), ops),
        fp.add(fp.mul(a0.0, ty, ops), fp.mul(a0.1, tx, ops), ops),
        fp.dbl(fp.mul(a0.1, ty, ops), ops),
        tx,
        ty,
        0,
    ];

    let mut mat = [row_pt(a0, ops), row_tan, row_pt(a1, ops), row_pt(a2, ops)];
    let mut piv_cols = Vec::with_capacity(4);
    let mut piv_row = 0usize;
    for col in 0..6 {
        if piv_row >= 4 {
            break;
        }
        let Some(found) = (piv_row..4).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        mat.swap(piv_row, found);
        let inv = fp.inv(mat[piv_row][col], ops);
        for cell in mat[piv_row].iter_mut().skip(col) {
            if *cell != 0 {
                *cell = fp.mul(*cell, inv, ops);
            }
        }
        for r in 0..4 {
            if r == piv_row || mat[r][col] == 0 {
                continue;
            }
            let f = mat[r][col];
            mat[r][col] = 0;
            for j in (col + 1)..6 {
                if mat[piv_row][j] != 0 {
                    mat[r][j] = fp.sub(mat[r][j], fp.mul(f, mat[piv_row][j], ops), ops);
                }
            }
        }
        piv_cols.push(col);
        piv_row += 1;
    }
    if piv_row != 4 {
        return None;
    }
    let mut is_piv = [false; 6];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let free: Vec<usize> = (0..6).filter(|&c| !is_piv[c]).collect();
    if free.len() != 2 {
        return None;
    }
    let mut c0 = [0u64; 6];
    let mut c1 = [0u64; 6];
    c0[free[0]] = 1;
    c1[free[1]] = 1;
    for (ri, &pc) in piv_cols.iter().enumerate() {
        c0[pc] = fp.neg(mat[ri][free[0]], ops);
        c1[pc] = fp.neg(mat[ri][free[1]], ops);
    }
    Some((c0, c1))
}

fn poly_mul_small(fp: Fp, a: &[u64], b: &[u64], ops: &mut OpCount) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj != 0 {
                out[i + j] = fp.add(out[i + j], fp.mul(ai, bj, ops), ops);
            }
        }
    }
    out
}

fn conic_quartic_x_resultant(
    quartic: &PlaneQuartic,
    c: &[u64; 6],
    ops: &mut OpCount,
) -> Option<Vec<u64>> {
    let fp = Fp::new(quartic.p);
    let a = c[2];
    if a == 0 {
        return None;
    }
    let inv_a = fp.inv(a, ops);
    let p1 = [
        fp.neg(fp.mul(c[4], inv_a, ops), ops),
        fp.neg(fp.mul(c[1], inv_a, ops), ops),
    ];
    let p0 = [
        fp.neg(fp.mul(c[5], inv_a, ops), ops),
        fp.neg(fp.mul(c[3], inv_a, ops), ops),
        fp.neg(fp.mul(c[0], inv_a, ops), ops),
    ];

    let mut u: [Vec<u64>; 5] = [vec![0], vec![1], p1.to_vec(), Vec::new(), Vec::new()];
    let mut v: [Vec<u64>; 5] = [vec![1], vec![0], p0.to_vec(), Vec::new(), Vec::new()];
    for k in 3..=4 {
        let up1 = poly_mul_small(fp, &u[k - 1], &p1, ops);
        let up0 = poly_mul_small(fp, &u[k - 1], &p0, ops);
        let len_u = up1.len().max(v[k - 1].len());
        let mut uk = vec![0u64; len_u];
        for (i, &val) in up1.iter().enumerate() {
            uk[i] = fp.add(uk[i], val, ops);
        }
        for (i, &val) in v[k - 1].iter().enumerate() {
            uk[i] = fp.add(uk[i], val, ops);
        }
        u[k] = uk;
        v[k] = up0;
    }

    let mut q_by_y: [Vec<u64>; 5] = [vec![0; 5], vec![0; 4], vec![0; 3], vec![0; 2], vec![0; 1]];
    for (idx, &(ex, ey, _)) in MONOMIALS.iter().enumerate() {
        q_by_y[ey as usize][ex as usize] = quartic.coeffs[idx];
    }

    let mut l1 = vec![0u64; 9];
    let mut l0 = vec![0u64; 9];
    for k in 0..=4 {
        let m1 = poly_mul_small(fp, &q_by_y[k], &u[k], ops);
        let m0 = poly_mul_small(fp, &q_by_y[k], &v[k], ops);
        for (i, &val) in m1.iter().enumerate() {
            if i < l1.len() {
                l1[i] = fp.add(l1[i], val, ops);
            }
        }
        for (i, &val) in m0.iter().enumerate() {
            if i < l0.len() {
                l0[i] = fp.add(l0[i], val, ops);
            }
        }
    }
    while l1.len() > 1 && *l1.last().unwrap() == 0 {
        l1.pop();
    }
    while l0.len() > 1 && *l0.last().unwrap() == 0 {
        l0.pop();
    }

    let l0_sq = poly_mul_small(fp, &l0, &l0, ops);
    let l1_sq = poly_mul_small(fp, &l1, &l1, ops);
    let l0_l1 = poly_mul_small(fp, &l0, &l1, ops);
    let t_mid = poly_mul_small(fp, &p1, &l0_l1, ops);
    let t_last = poly_mul_small(fp, &p0, &l1_sq, ops);

    let rlen = l0_sq.len().max(t_mid.len()).max(t_last.len());
    let mut res = vec![0u64; rlen];
    for (i, &val) in l0_sq.iter().enumerate() {
        res[i] = fp.add(res[i], val, ops);
    }
    for (i, &val) in t_mid.iter().enumerate() {
        res[i] = fp.add(res[i], val, ops);
    }
    for (i, &val) in t_last.iter().enumerate() {
        res[i] = fp.sub(res[i], val, ops);
    }
    while res.len() > 1 && *res.last().unwrap() == 0 {
        res.pop();
    }
    if res.len() != 9 {
        return None;
    }
    let inv_lead = fp.inv(res[8], ops);
    for cell in &mut res {
        *cell = fp.mul(*cell, inv_lead, ops);
    }
    Some(res)
}

fn synth_div_linear(fp: Fp, poly: &[u64], root: u64, ops: &mut OpCount) -> Option<Vec<u64>> {
    let d = poly.len() - 1;
    let mut q = vec![0u64; d];
    let mut cur = poly[d];
    q[d - 1] = cur;
    for i in (1..d).rev() {
        cur = fp.add(poly[i], fp.mul(cur, root, ops), ops);
        q[i - 1] = cur;
    }
    let rem = fp.add(poly[0], fp.mul(cur, root, ops), ops);
    if rem != 0 {
        return None;
    }
    Some(q)
}

fn harvest_r5_quartic(
    quartic: &PlaneQuartic,
    c_diem: f64,
    method: R5QuarticMethod,
    qt: &QuadTable,
    setup_ops: &mut OpCount,
    rel_ops: &mut OpCount,
) -> QHarvest {
    let p = quartic.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let target_fb = ((c_diem * (p as f64).sqrt()).ceil() as usize).clamp(16, (p as usize) / 2);

    let fb_pts = quartic.find_factor_base_points(target_fb, setup_ops);
    let fb_n = fb_pts.len();
    let k_col = fb_n as u32;
    let total_fb_cols = fb_n + 1;
    let target_cycles = (2 * total_fb_cols + 48).max(total_fb_cols + 64);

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
    let mut rels = Vec::with_capacity(target_cycles * 4);
    let mut all_verified = true;
    let mut conic_2hit_relations = 0usize;

    let aff_fb: Vec<(usize, u64, u64)> = fb_pts
        .iter()
        .enumerate()
        .filter_map(|(i, &pt)| proj_to_affine(fp, pt, setup_ops).map(|(x, y)| (i, x, y)))
        .collect();

    if method == R5QuarticMethod::R5L2bConic2HitSlopeBucket && aff_fb.len() >= 10 {
        let conic_goal = (target_cycles / 2).max(16);
        let max_a0 = aff_fb.len().min(6);
        let max_a1 = aff_fb.len().min(10);
        let max_a2 = aff_fb.len().min(14);
        let mut seen_conics: HashSet<(u64, u64, u64, u64, u64, u64)> = HashSet::new();

        'conic_outer: for i0 in 0..max_a0 {
            let (fb0, x0, y0) = aff_fb[i0];
            for i1 in (i0 + 1)..max_a1 {
                let (fb1, x1, y1) = aff_fb[i1];
                if x1 == x0 {
                    continue;
                }
                for i2 in (i1 + 1)..max_a2 {
                    let (fb2, x2, y2) = aff_fb[i2];
                    if x2 == x0 || x2 == x1 {
                        continue;
                    }
                    let Some((c0, c1)) = build_3anchor_tangent_conic_pencil(
                        quartic,
                        (x0, y0),
                        (x1, y1),
                        (x2, y2),
                        rel_ops,
                    ) else {
                        continue;
                    };

                    let mut cand_idx = Vec::with_capacity(aff_fb.len());
                    let mut v0s = Vec::with_capacity(aff_fb.len());
                    let mut v1s = Vec::with_capacity(aff_fb.len());
                    for &(fbc, xc, yc) in &aff_fb {
                        if fbc == fb0 || fbc == fb1 || fbc == fb2 {
                            continue;
                        }
                        let v0 = eval_conic(fp, &c0, [xc, yc, 1], rel_ops);
                        let v1 = eval_conic(fp, &c1, [xc, yc, 1], rel_ops);
                        if v1 == 0 {
                            continue;
                        }
                        cand_idx.push((fbc, xc, yc));
                        v0s.push(v0);
                        v1s.push(v1);
                    }
                    if v1s.len() < 2 {
                        continue;
                    }
                    let mut inv_v1 = vec![0u64; v1s.len()];
                    fp.batch_inv(&v1s, &mut inv_v1, rel_ops);

                    let mut buckets: BTreeMap<u64, Vec<(usize, u64, u64)>> = BTreeMap::new();
                    for m in 0..cand_idx.len() {
                        let t = fp.neg(fp.mul(v0s[m], inv_v1[m], rel_ops), rel_ops);
                        buckets.entry(t).or_default().push(cand_idx[m]);
                    }

                    for (&t, hits) in &buckets {
                        if hits.len() < 2 {
                            continue;
                        }
                        let (fba, xa, _) = hits[0];
                        let Some(&(fbb, xb, _)) = hits.iter().skip(1).find(|&&(f, x, _)| {
                            f != fba && x != xa && x != x0 && x != x1 && x != x2
                        }) else {
                            continue;
                        };
                        if xa == x0 || xa == x1 || xa == x2 {
                            continue;
                        }
                        let mut ct = [0u64; 6];
                        for j in 0..6 {
                            ct[j] = fp.add(c0[j], fp.mul(t, c1[j], rel_ops), rel_ops);
                        }
                        let Some(lead_nz) = ct.iter().copied().find(|&v| v != 0) else {
                            continue;
                        };
                        let inv_l = fp.inv(lead_nz, rel_ops);
                        for cell in &mut ct {
                            *cell = fp.mul(*cell, inv_l, rel_ops);
                        }
                        let key = (ct[0], ct[1], ct[2], ct[3], ct[4], ct[5]);
                        if !seen_conics.insert(key) {
                            continue;
                        }

                        let Some(res8) = conic_quartic_x_resultant(quartic, &ct, rel_ops) else {
                            continue;
                        };
                        let Some(r7) = synth_div_linear(fp, &res8, x0, rel_ops) else {
                            continue;
                        };
                        let Some(r6) = synth_div_linear(fp, &r7, x0, rel_ops) else {
                            continue;
                        };
                        let Some(r5) = synth_div_linear(fp, &r6, x1, rel_ops) else {
                            continue;
                        };
                        let Some(r4) = synth_div_linear(fp, &r5, x2, rel_ops) else {
                            continue;
                        };
                        let Some(r3) = synth_div_linear(fp, &r4, xa, rel_ops) else {
                            continue;
                        };
                        let Some(r2) = synth_div_linear(fp, &r3, xb, rel_ops) else {
                            continue;
                        };
                        let b2 = r2[1];
                        let c2_q = r2[0];
                        if quad_pellet_jacobi(fp, b2, c2_q, rel_ops) < 0 {
                            continue;
                        }
                        let disc2 = fp.sub(
                            fp.sqr(b2, rel_ops),
                            fp.dbl(fp.dbl(c2_q, rel_ops), rel_ops),
                            rel_ops,
                        );
                        let Some(sd) = qt.sqrt_opt(disc2, rel_ops) else {
                            continue;
                        };
                        let nb2 = fp.neg(b2, rel_ops);
                        let qx1 = fp.mul(fp.add(nb2, sd, rel_ops), inv2, rel_ops);
                        let qx2 = fp.mul(fp.sub(nb2, sd, rel_ops), inv2, rel_ops);
                        if qx1 == qx2
                            || [x0, x1, x2, xa, xb].contains(&qx1)
                            || [x0, x1, x2, xa, xb].contains(&qx2)
                            || ct[2] == 0
                        {
                            continue;
                        }
                        let solve_y_on_q4 = |qx: u64, o: &mut OpCount| -> Option<ProjPt> {
                            let inv_a = fp.inv(ct[2], o);
                            let by = fp.mul(fp.add(fp.mul(ct[1], qx, o), ct[4], o), inv_a, o);
                            let cy = fp.mul(
                                fp.add(
                                    fp.mul(fp.add(fp.mul(ct[0], qx, o), ct[3], o), qx, o),
                                    ct[5],
                                    o,
                                ),
                                inv_a,
                                o,
                            );
                            let dy = fp.sub(fp.sqr(by, o), fp.dbl(fp.dbl(cy, o), o), o);
                            let sdy = qt.sqrt_opt(dy, o)?;
                            let nby = fp.neg(by, o);
                            let y_a = fp.mul(fp.add(nby, sdy, o), inv2, o);
                            let y_b = fp.mul(fp.sub(nby, sdy, o), inv2, o);
                            let pt_a = quartic.normalize([qx, y_a, 1], o)?;
                            let on_a = quartic.eval_counted(pt_a, o) == 0;
                            if y_a == y_b {
                                return if on_a { Some(pt_a) } else { None };
                            }
                            let pt_b = quartic.normalize([qx, y_b, 1], o)?;
                            let on_b = quartic.eval_counted(pt_b, o) == 0;
                            match (on_a, on_b) {
                                (true, false) => Some(pt_a),
                                (false, true) => Some(pt_b),
                                _ => None,
                            }
                        };
                        let (Some(qp1), Some(qp2)) =
                            (solve_y_on_q4(qx1, rel_ops), solve_y_on_q4(qx2, rel_ops))
                        else {
                            continue;
                        };
                        let sec = [
                            fb_pts[fb0],
                            fb_pts[fb0],
                            fb_pts[fb1],
                            fb_pts[fb2],
                            fb_pts[fba],
                            fb_pts[fbb],
                            qp1,
                            qp2,
                        ];
                        if push_rel(
                            quartic,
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
                            2,
                            &sec,
                            rel_ops,
                        ) {
                            conic_2hit_relations += 1;
                            if count_cycles(zero_lp, &parent, &edges_c, &verts_c) >= conic_goal {
                                break 'conic_outer;
                            }
                        }
                    }
                }
            }
        }
    }

    let mut seen_lines: HashSet<(u64, u64, u64)> = HashSet::new();
    let mut bucket_head = vec![u32::MAX; p as usize];
    let mut bucket_cnt = vec![0u8; p as usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(fb_n);
    let mut node_fb: Vec<u32> = Vec::with_capacity(fb_n);
    let mut node_next: Vec<u32> = Vec::with_capacity(fb_n);

    'outer: for i in 0..aff_fb.len() {
        let (fb_a, xa, ya) = aff_fb[i];
        let sq = ShiftedQuartic::at_affine_anchor(quartic, xa, ya, rel_ops);

        let mut cand_fb = Vec::with_capacity(aff_fb.len());
        let mut dxs = Vec::with_capacity(aff_fb.len());
        let mut dys = Vec::with_capacity(aff_fb.len());
        for &(fb_b, xb, yb) in aff_fb.iter().skip(i + 1) {
            let dx = fp.sub(xb, xa, rel_ops);
            if dx == 0 {
                continue;
            }
            cand_fb.push((fb_b, dx));
            dxs.push(dx);
            dys.push(fp.sub(yb, ya, rel_ops));
        }
        if dxs.is_empty() {
            continue;
        }
        let mut inv_dxs = vec![0u64; dxs.len()];
        fp.batch_inv(&dxs, &mut inv_dxs, rel_ops);

        let mut slopes = Vec::with_capacity(dxs.len());
        for m in 0..dxs.len() {
            let t = fp.mul(dys[m], inv_dxs[m], rel_ops);
            slopes.push((cand_fb[m].0, cand_fb[m].1, t));
            let ti = t as usize;
            if bucket_head[ti] == u32::MAX {
                touched_t.push(t as u32);
            }
            let nid = node_fb.len() as u32;
            node_fb.push(m as u32);
            node_next.push(bucket_head[ti]);
            bucket_head[ti] = nid;
            bucket_cnt[ti] = bucket_cnt[ti].saturating_add(1);
        }

        for &t_u32 in &touched_t {
            let ti = t_u32 as usize;
            let t = t_u32 as u64;
            let m0 = node_fb[bucket_head[ti] as usize] as usize;
            let (fb_b, dx_b, _) = slopes[m0];
            let l_a = t;
            let l_b = fp.neg(1, rel_ops);
            let l_c = fp.sub(ya, fp.mul(t, xa, rel_ops), rel_ops);
            let Some(line_key) = quartic.normalize([l_a, l_b, l_c], rel_ops) else {
                continue;
            };
            if !seen_lines.insert((line_key[0], line_key[1], line_key[2])) {
                continue;
            }
            let (a4, a3, a2, _a1) = sq.eval_cubic_coeffs(fp, t, rel_ops);
            if a4 == 0 {
                continue;
            }
            let inv_a4 = fp.inv(a4, rel_ops);
            let c2 = fp.mul(a3, inv_a4, rel_ops);
            let c1 = fp.mul(a2, inv_a4, rel_ops);
            let b_q = fp.add(c2, dx_b, rel_ops);
            let c_q = fp.add(c1, fp.mul(dx_b, b_q, rel_ops), rel_ops);

            if quad_pellet_jacobi(fp, b_q, c_q, rel_ops) < 0 {
                continue;
            }
            let disc = fp.sub(
                fp.sqr(b_q, rel_ops),
                fp.dbl(fp.dbl(c_q, rel_ops), rel_ops),
                rel_ops,
            );
            let Some(sd) = qt.sqrt_opt(disc, rel_ops) else {
                continue;
            };
            let nb = fp.neg(b_q, rel_ops);
            let u1 = fp.mul(fp.add(nb, sd, rel_ops), inv2, rel_ops);
            let u2 = fp.mul(fp.sub(nb, sd, rel_ops), inv2, rel_ops);
            if u1 == 0 || u2 == 0 || u1 == dx_b || u2 == dx_b {
                continue;
            }
            let x1 = fp.add(xa, u1, rel_ops);
            let y1 = fp.add(ya, fp.mul(t, u1, rel_ops), rel_ops);
            let x2 = fp.add(xa, u2, rel_ops);
            let y2 = fp.add(ya, fp.mul(t, u2, rel_ops), rel_ops);
            let (Some(p1), Some(p2)) = (
                quartic.normalize([x1, y1, 1], rel_ops),
                quartic.normalize([x2, y2, 1], rel_ops),
            ) else {
                continue;
            };
            push_rel(
                quartic,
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
                &[fb_pts[fb_a], fb_pts[fb_b], p1, p2],
                rel_ops,
            );
        }

        for &t_u32 in &touched_t {
            let ti = t_u32 as usize;
            bucket_head[ti] = u32::MAX;
            bucket_cnt[ti] = 0;
        }
        touched_t.clear();
        node_fb.clear();
        node_next.clear();

        if count_cycles(zero_lp, &parent, &edges_c, &verts_c) >= target_cycles {
            break 'outer;
        }
    }

    QHarvest {
        fb_pts,
        lp_pts,
        rels,
        conic_2hit_relations,
        all_sections_verified: all_verified,
    }
}

struct QLpTree {
    tree_edges: Vec<(u32, usize)>,
}

fn build_quartic_z_cycles(rels: &[QRel], n_lp_verts: usize) -> (Vec<Vec<(u32, i64)>>, QLpTree) {
    let mut lp_deg = vec![0u32; n_lp_verts];
    for r in rels {
        for &(lv, _) in &r.lp_terms {
            lp_deg[lv as usize] += 1;
        }
    }
    let mut alive = vec![true; rels.len()];
    let mut changed = true;
    while changed {
        changed = false;
        for (idx, r) in rels.iter().enumerate() {
            if !alive[idx] {
                continue;
            }
            if r.lp_terms.iter().any(|&(lv, _)| lp_deg[lv as usize] <= 1) {
                alive[idx] = false;
                for &(lv, _) in &r.lp_terms {
                    lp_deg[lv as usize] = lp_deg[lv as usize].saturating_sub(1);
                }
                changed = true;
            }
        }
    }

    let mut adj: Vec<Vec<(u32, usize)>> = vec![Vec::new(); n_lp_verts];
    let mut edge_list: Vec<(u32, u32, usize)> = Vec::new();
    let mut z_rows: Vec<Vec<(u32, i64)>> = Vec::new();
    for (idx, r) in rels.iter().enumerate() {
        if !alive[idx] {
            continue;
        }
        match r.lp_terms.len() {
            0 => {
                let row: Vec<(u32, i64)> = r.fb_terms.iter().map(|&(c, s)| (c, s as i64)).collect();
                if !row.is_empty() {
                    z_rows.push(row);
                }
            }
            1 => {
                let v = r.lp_terms[0].0;
                adj[0].push((v, idx));
                adj[v as usize].push((0, idx));
                edge_list.push((0, v, idx));
            }
            2 => {
                let (u, v) = (r.lp_terms[0].0, r.lp_terms[1].0);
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
                let mut expr = Vec::new();
                if rel.lp_terms.len() == 2 {
                    root_sign[v as usize] = -root_sign[u as usize];
                    for &(c, coeff) in &lp_expr[u as usize] {
                        expr.push((c, -coeff));
                    }
                } else {
                    root_sign[v as usize] = 0;
                }
                for &(c, s) in &rel.fb_terms {
                    expr.push((c, -(s as i64)));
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
                for &(c, coeff) in &lp_expr[lv as usize] {
                    row.push((c, (ls as i64) * coeff));
                }
            }
            let merged = merge_z(row);
            if !merged.is_empty() {
                z_rows.push(merged);
            }
        }
        cur_comp += 1;
    }

    let mut known_lp = vec![false; n_lp_verts];
    known_lp[0] = true;
    for &(v, _) in &tree_edges {
        known_lp[v as usize] = true;
    }
    let mut added = true;
    while added {
        added = false;
        for (ridx, rel) in rels.iter().enumerate() {
            if rel.lp_terms.len() == 1 {
                let v = rel.lp_terms[0].0;
                if !known_lp[v as usize] {
                    known_lp[v as usize] = true;
                    tree_edges.push((v, ridx));
                    added = true;
                }
            } else if rel.lp_terms.len() == 2 {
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
        }
    }
    (z_rows, QLpTree { tree_edges })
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

fn i64_mod_r(v: i64, r: u128) -> u128 {
    if v >= 0 {
        (v as u128) % r
    } else {
        let a = (v.unsigned_abs() as u128) % r;
        if a == 0 {
            0
        } else {
            r - a
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn target_descent_zero_walk_compact(
    jac: &CompactQuarticJac3,
    target: &CompactQuarticDiv3,
    known_pts: &[(ProjPt, u128)],
    log_kappa: u128,
    r: u128,
    ops: &mut OpCount,
) -> Option<u128> {
    let fp = Fp::new(jac.p);
    let n_k = known_pts.len();
    if n_k < 12 {
        return None;
    }

    let mut w_vals: Vec<[u64; CKM_V1]> = Vec::with_capacity(n_k);
    for &(pt, _) in known_pts {
        let v2_pt = jac.eval_v2_at_point(pt, ops);
        let mut row = [0u64; CKM_V1];
        for i in 0..CKM_V1 {
            let mut acc = 0u64;
            for b in 0..CKM_V2 {
                let c = target.v2_coords[i][b];
                if c != 0 && v2_pt[b] != 0 {
                    acc = fp.add(acc, fp.mul(c, v2_pt[b], ops), ops);
                }
            }
            row[i] = acc;
        }
        w_vals.push(row);
    }

    let two_k = add_mod_u128(log_kappa, log_kappa, r);
    let mut rng = Rng64::new(jac.p.wrapping_mul(0xD1B5_4A32_D192_ED03) ^ (n_k as u64));

    for _attempt in 0..48 {
        let mut idx4 = [0usize; 4];
        let mut ok_idx = true;
        for m in 0..4 {
            let pick = rng.gen_range_u64(n_k as u64) as usize;
            if idx4[..m].contains(&pick) {
                ok_idx = false;
                break;
            }
            idx4[m] = pick;
        }
        if !ok_idx {
            continue;
        }
        let mut mat = [
            w_vals[idx4[0]],
            w_vals[idx4[1]],
            w_vals[idx4[2]],
            w_vals[idx4[3]],
        ];
        let mut piv_cols = Vec::with_capacity(4);
        let mut piv_row = 0usize;
        for col in 0..CKM_V1 {
            if piv_row >= 4 {
                break;
            }
            let Some(found) = (piv_row..4).find(|&rr| mat[rr][col] != 0) else {
                continue;
            };
            mat.swap(piv_row, found);
            let inv = fp.inv(mat[piv_row][col], ops);
            for cell in mat[piv_row].iter_mut().skip(col) {
                if *cell != 0 {
                    *cell = fp.mul(*cell, inv, ops);
                }
            }
            for rr in 0..4 {
                if rr == piv_row || mat[rr][col] == 0 {
                    continue;
                }
                let f = mat[rr][col];
                mat[rr][col] = 0;
                for j in (col + 1)..CKM_V1 {
                    if mat[piv_row][j] != 0 {
                        mat[rr][j] = fp.sub(mat[rr][j], fp.mul(f, mat[piv_row][j], ops), ops);
                    }
                }
            }
            piv_cols.push(col);
            piv_row += 1;
        }
        if piv_row != 4 {
            continue;
        }
        let mut is_piv = [false; CKM_V1];
        for &c in &piv_cols {
            is_piv[c] = true;
        }
        let free: Vec<usize> = (0..CKM_V1).filter(|&c| !is_piv[c]).collect();
        if free.len() != 2 {
            continue;
        }
        let mut f0 = [0u64; CKM_V1];
        let mut f1 = [0u64; CKM_V1];
        f0[free[0]] = 1;
        f1[free[1]] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            f0[pc] = fp.neg(mat[ri][free[0]], ops);
            f1[pc] = fp.neg(mat[ri][free[1]], ops);
        }

        let mut cand_m = Vec::with_capacity(n_k);
        let mut v0s = Vec::with_capacity(n_k);
        let mut v1s = Vec::with_capacity(n_k);
        for (m, wv) in w_vals.iter().enumerate() {
            if idx4.contains(&m) {
                continue;
            }
            let (mut a0, mut a1) = (0u64, 0u64);
            for j in 0..CKM_V1 {
                if f0[j] != 0 && wv[j] != 0 {
                    a0 = fp.add(a0, fp.mul(f0[j], wv[j], ops), ops);
                }
                if f1[j] != 0 && wv[j] != 0 {
                    a1 = fp.add(a1, fp.mul(f1[j], wv[j], ops), ops);
                }
            }
            if a1 == 0 {
                continue;
            }
            cand_m.push(m);
            v0s.push(a0);
            v1s.push(a1);
        }
        if v1s.len() < 4 {
            continue;
        }
        let mut inv_v1 = vec![0u64; v1s.len()];
        fp.batch_inv(&v1s, &mut inv_v1, ops);

        let mut buckets: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        for i in 0..cand_m.len() {
            let t = fp.neg(fp.mul(v0s[i], inv_v1[i], ops), ops);
            buckets.entry(t).or_default().push(cand_m[i]);
        }
        for hits in buckets.values() {
            if hits.len() == 4 {
                let mut sum_r = 0u128;
                for &m in &idx4 {
                    sum_r = add_mod_u128(sum_r, known_pts[m].1, r);
                }
                for &m in hits {
                    sum_r = add_mod_u128(sum_r, known_pts[m].1, r);
                }
                return Some(sub_mod_u128(two_k, sum_r, r));
            }
        }
    }
    None
}

pub fn solve_compact_quartic_dlp(
    jac: &CompactQuarticJac3,
    d1: &CompactQuarticDiv3,
    d2: &CompactQuarticDiv3,
    r: u128,
    seed: u64,
    method: R5QuarticMethod,
) -> R5QuarticDlpReceipt {
    let mut rec = R5QuarticDlpReceipt {
        method: method.name().to_string(),
        p: jac.p,
        r,
        fb_size: 0,
        lp_known_count: 0,
        relations_collected: 0,
        conic_2hit_relations: 0,
        all_sections_verified: true,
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

    if jac.hw_det_mod_p == 0 {
        rec.rejected_reason = Some("non-ordinary quartic".into());
        return rec;
    }
    if !jac.is_valid_divisor(d1, &mut rec.verify_ops)
        || !jac.is_valid_divisor(d2, &mut rec.verify_ops)
        || jac.is_zero(d1, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid input divisor".into());
        return rec;
    }
    let check_ord = jac.scalar_mul(d1, r, &mut rec.verify_ops);
    if !jac.is_zero(&check_ord, &mut rec.verify_ops) {
        rec.rejected_reason = Some("[r]D_1 != 0".into());
        return rec;
    }

    let qt = QuadTable::new_counted(jac.p, &mut rec.setup_ops);
    let c_diem = 2.6;
    let harvest = harvest_r5_quartic(
        &jac.quartic,
        c_diem,
        method,
        &qt,
        &mut rec.setup_ops,
        &mut rec.rel_ops,
    );
    let fb_n = harvest.fb_pts.len();
    let k_col = fb_n;
    let total_cols = fb_n + 1;
    rec.fb_size = fb_n;
    rec.relations_collected = harvest.rels.len();
    rec.conic_2hit_relations = harvest.conic_2hit_relations;
    rec.all_sections_verified = harvest.all_sections_verified;
    if (fb_n as f64) >= 0.5 * (r as f64).sqrt() {
        rec.rejected_reason = Some("|B| >= 0.5*sqrt(r)".into());
        return rec;
    }

    let (z_rows, lp_tree) = build_quartic_z_cycles(&harvest.rels, harvest.lp_pts.len() + 1);
    if z_rows.len() < total_cols {
        rec.rejected_reason = Some("insufficient cycle relations".into());
        return rec;
    }

    let mut col_deg = vec![0usize; total_cols];
    for row in &z_rows {
        for &(c, _) in row {
            col_deg[c as usize] += 1;
        }
    }
    // Fix BOTH gauge degrees of freedom using the two highest-degree active FB columns:
    //   ell[pin0] = 0 (base-point shift gauge, killing constant-shift kernel (1,...,1; 4))
    //   ell[pin1] = 1 (discrete-log scaling gauge, moving pin1 to RHS)
    let mut fb_order: Vec<usize> = (0..fb_n).filter(|&c| col_deg[c] > 0).collect();
    fb_order.sort_by(|&a, &b| col_deg[b].cmp(&col_deg[a]).then(a.cmp(&b)));
    if fb_order.len() < 2 {
        rec.rejected_reason = Some("insufficient active FB columns".into());
        return rec;
    }
    let pin0 = fb_order[0];
    let pin1 = fb_order[1];

    let mut active_cols = Vec::with_capacity(total_cols);
    let mut orig_to_act = vec![u32::MAX; total_cols];
    for (c, &d) in col_deg.iter().enumerate() {
        if d > 0 && c != pin0 && c != pin1 {
            orig_to_act[c] = active_cols.len() as u32;
            active_cols.push(c);
        }
    }
    let n_act = active_cols.len();
    let mut mod_rows: Vec<SparseRow> = Vec::with_capacity(z_rows.len());
    for zr in &z_rows {
        let mut terms = Vec::with_capacity(zr.len());
        let mut rhs = 0u128;
        for &(c, v) in zr {
            let vm = i64_mod_r(v, r);
            if vm == 0 {
                continue;
            }
            if c as usize == pin0 {
                // ell[pin0] = 0
            } else if c as usize == pin1 {
                // ell[pin1] = 1 -> move to rhs
                rhs = sub_mod_u128(rhs, vm, r);
            } else {
                terms.push((orig_to_act[c as usize], vm));
            }
        }
        if !terms.is_empty() {
            mod_rows.push((terms, rhs));
        }
    }

    let Some((x_act, resolved_act, bw_tel)) =
        solve_sge_block_wiedemann_checked(&mod_rows, n_act, r, seed ^ 0x51A0, &mut rec.la_ops)
    else {
        rec.rejected_reason = Some("SGE+BW solve failed on Q_4".into());
        return rec;
    };
    let bw_tel: R4BlockWiedemannTelemetry = bw_tel;
    rec.sge_orig_cols = bw_tel.sge_stats.orig_cols;
    rec.sge_core_cols = bw_tel.sge_stats.core_cols;
    rec.bw_block_width = bw_tel.block_width;
    rec.bw_seq_passes = bw_tel.seq_spmv_passes;

    let mut ell_fb = vec![0u128; total_cols];
    let mut fb_resolved = vec![false; total_cols];
    ell_fb[pin0] = 0;
    fb_resolved[pin0] = true;
    ell_fb[pin1] = 1;
    fb_resolved[pin1] = true;
    for (ac, &orig_c) in active_cols.iter().enumerate() {
        if resolved_act[ac] {
            ell_fb[orig_c] = x_act[ac];
            fb_resolved[orig_c] = true;
        }
    }
    if !fb_resolved[k_col] {
        rec.rejected_reason = Some("kappa unresolved".into());
        return rec;
    }
    let log_kappa = ell_fb[k_col];

    let mut ell_lp: Vec<Option<u128>> = vec![None; harvest.lp_pts.len() + 1];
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
                sum = add_mod_u128(sum, mul_mod_u128(i64_mod_r(ls as i64, r), val, r), r);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            ell_lp[vid as usize] = Some(sub_mod_u128(0, sum, r));
        }
    }

    let mut known_map: HashMap<ProjPt, u128> =
        HashMap::with_capacity((fb_n + harvest.lp_pts.len()) * 2);
    for (i, &pt) in harvest.fb_pts.iter().enumerate() {
        if fb_resolved[i] {
            known_map.insert(pt, ell_fb[i]);
        }
    }
    for (i, &pt) in harvest.lp_pts.iter().enumerate() {
        if let Some(lg) = ell_lp[i + 1] {
            known_map.entry(pt).or_insert(lg);
        }
    }
    let mut known_pts: Vec<(ProjPt, u128)> = known_map.into_iter().collect();
    known_pts.sort_unstable_by_key(|&(pt, _)| pt);
    rec.lp_known_count = known_pts.len().saturating_sub(fb_n);

    let Some(log_d1) =
        target_descent_zero_walk_compact(jac, d1, &known_pts, log_kappa, r, &mut rec.descent_ops)
    else {
        rec.rejected_reason = Some("zero-walk compact descent D_1 failed".into());
        return rec;
    };
    if log_d1 == 0 {
        rec.rejected_reason = Some("degenerate log(D_1) == 0".into());
        return rec;
    }
    let Some(log_d2) =
        target_descent_zero_walk_compact(jac, d2, &known_pts, log_kappa, r, &mut rec.descent_ops)
    else {
        rec.rejected_reason = Some("zero-walk compact descent D_2 failed".into());
        return rec;
    };

    rec.descent_ops.finv += 1;
    let inv_d1 = inv_mod_u128(log_d1, r);
    rec.descent_ops.fmul += 1;
    let d_hat = mul_mod_u128(log_d2, inv_d1, r);
    rec.recovered_d = Some(d_hat);

    let lhs = jac.scalar_mul(d1, d_hat, &mut rec.verify_ops);
    rec.verified = jac.equal(&lhs, d2, &mut rec.verify_ops);
    if !rec.verified {
        rec.rejected_reason = Some("[d_hat]D_1 != D_2 in CompactQuarticJac3".into());
    }
    rec
}

fn factor_prime_order_on_compact_jac(
    jac: &CompactQuarticJac3,
    base: &CompactQuarticDiv3,
    mut cand: u128,
) -> Option<(u128, u128, CompactQuarticDiv3)> {
    let mut ops = OpCount::ZERO;
    if cand < 5 || !jac.is_zero(&jac.scalar_mul(base, cand, &mut ops), &mut ops) {
        return None;
    }
    let orig_mult = cand;
    let mut tmp = cand;
    let mut factors = Vec::new();
    let mut d = 2u128;
    while d <= 2_000_000 && d * d <= tmp {
        if tmp.is_multiple_of(d) {
            factors.push(d);
            while tmp.is_multiple_of(d) {
                tmp /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if tmp > 1 {
        factors.push(tmp);
    }
    for &pf in &factors {
        while cand.is_multiple_of(pf)
            && jac.is_zero(&jac.scalar_mul(base, cand / pf, &mut ops), &mut ops)
        {
            cand /= pf;
        }
    }
    let exact_ord = cand;
    let mut rem = exact_ord;
    let mut best_r = 1u128;
    for &pf in &factors {
        if rem.is_multiple_of(pf) {
            if is_prime_u128(pf) && pf > best_r {
                best_r = pf;
            }
            while rem.is_multiple_of(pf) {
                rem /= pf;
            }
        }
    }
    if rem > best_r && is_prime_u128(rem) {
        best_r = rem;
    }
    if best_r < 257 || best_r == jac.p as u128 || exact_ord.is_multiple_of(best_r * best_r) {
        return None;
    }
    let mut pm = 1u128;
    let p128 = (jac.p as u128) % best_r;
    for _ in 1..=12 {
        pm = mul_mod_u128(pm, p128, best_r);
        if pm == 1 {
            return None;
        }
    }
    let cofactor = exact_ord / best_r;
    let d1 = jac.scalar_mul(base, cofactor, &mut ops);
    if jac.is_zero(&d1, &mut ops) || !jac.is_zero(&jac.scalar_mul(&d1, best_r, &mut ops), &mut ops)
    {
        return None;
    }
    Some((orig_mult, best_r, d1))
}

pub fn generate_compact_quartic_challenge(
    p: u64,
    seed: u64,
) -> Result<CompactQuarticChallenge, String> {
    let mut crt_primes: Vec<u64> = Vec::with_capacity(14);
    let mut cq = (1u64 << 60) - 93;
    while crt_primes.len() < 14 {
        if is_prime_u128(cq as u128) {
            crt_primes.push(cq);
        }
        cq -= 2;
    }
    let hw_upper = ((p as f64).sqrt() + 1.0).powi(6).ceil() as u128 + 32;
    let mut ops = OpCount::ZERO;
    let qt = QuadTable::new_counted(p, &mut ops);

    for attempt in 0..24u64 {
        let qseed = seed.wrapping_add(attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let Ok(quartic) = PlaneQuartic::generate_general(p, qseed) else {
            continue;
        };
        let n1_pts = quartic.count_projective_points_fp();
        let Ok(mut jac) = CompactQuarticJac3::new_with_certified_hw(
            &quartic,
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            1,
            n1_pts,
        ) else {
            continue;
        };
        let mut ops2 = OpCount::ZERO;
        let harvest = harvest_r5_quartic(
            &quartic,
            if p >= 1031 { 2.2 } else { 2.6 },
            R5QuarticMethod::R5L2aPointedLineCompact,
            &qt,
            &mut ops,
            &mut ops2,
        );
        let fb_n = harvest.fb_pts.len();
        let total_cols = fb_n + 1;
        let (z_rows, _) = build_quartic_z_cycles(&harvest.rels, harvest.lp_pts.len() + 1);
        if z_rows.len() < total_cols {
            continue;
        }
        let mut col_deg = vec![0usize; total_cols];
        for row in &z_rows {
            for &(c, _) in row {
                col_deg[c as usize] += 1;
            }
        }
        // Drop pin0 (base-point shift gauge x[pin0] = 0) and pin pin1 for Cramer denominator!
        let mut fb_order: Vec<usize> = (0..fb_n).filter(|&c| col_deg[c] > 0).collect();
        fb_order.sort_by(|&a, &b| col_deg[b].cmp(&col_deg[a]).then(a.cmp(&b)));
        if fb_order.len() < 2 {
            continue;
        }
        let pin0 = fb_order[0];
        let pin1 = fb_order[1];
        let mut zact_to_orig = Vec::new();
        let mut orig_to_zact = vec![u32::MAX; total_cols];
        for (c, &d) in col_deg.iter().enumerate() {
            if d > 0 && c != pin0 {
                orig_to_zact[c] = zact_to_orig.len() as u32;
                zact_to_orig.push(c);
            }
        }
        let n_zact = zact_to_orig.len();
        let pinned = orig_to_zact[pin1];
        if n_zact < 5 || pinned == u32::MAX || z_rows.len() < n_zact {
            continue;
        }
        let z_rows_act: Vec<Vec<(u32, i64)>> = z_rows
            .iter()
            .filter_map(|r| {
                let mapped: Vec<(u32, i64)> = r
                    .iter()
                    .filter_map(|&(c, v)| {
                        if c as usize == pin0 {
                            None
                        } else {
                            let ac = orig_to_zact[c as usize];
                            if ac == u32::MAX {
                                None
                            } else {
                                Some((ac, v))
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
        let z_comp = sge_compress_over_z(&z_rows_act, n_zact, &[pinned], 3, 4);
        if z_comp.n_core == 0 || z_comp.core_rows.len() < z_comp.n_core {
            continue;
        }
        let target_core = z_comp
            .core_to_orig
            .iter()
            .position(|&c| c == pinned)
            .unwrap_or(0);
        let p0_div = jac.point_div(harvest.fb_pts[pin0], &mut ops);
        let p1_div = jac.point_div(harvest.fb_pts[pin1], &mut ops);
        let base_div = jac.sub(&p1_div, &p0_div, &mut ops);
        if jac.is_zero(&base_div, &mut ops) {
            continue;
        }

        let mut mult_gcd = BigUint::zero();
        let mut certified: Option<(u128, u128, CompactQuarticDiv3)> = None;
        'fold: for fold_try in 0..4u64 {
            let fseed = qseed ^ 0xA409_3822 ^ fold_try.wrapping_mul(0xBF58_476D_1CE4_E5B9);
            let mut accs: Vec<CrtAccumulator> = Vec::new();
            let mut prev_lcm: Option<BigUint> = None;
            let mut used = 0usize;
            for (pi, &qp) in crt_primes.iter().enumerate() {
                let q128 = qp as u128;
                let (mrows, nsq) =
                    build_transposed_cramer_system_mod_q(&z_comp, target_core, q128, fseed);
                if mrows.len() < nsq || nsq == 0 {
                    break;
                }
                let Some(sol_q) = solve_scalar_wiedemann_full(
                    &mrows,
                    nsq,
                    q128,
                    fseed.wrapping_add((pi as u64) * 131),
                    &mut ops,
                ) else {
                    if pi == 0 {
                        break;
                    }
                    continue;
                };
                used += 1;
                let clen = nsq.min(6);
                if accs.is_empty() {
                    accs = (0..clen)
                        .map(|j| CrtAccumulator::new(sol_q[j] as u64, qp))
                        .collect();
                } else {
                    for (j, acc) in accs.iter_mut().enumerate().take(clen) {
                        acc.push(sol_q[j] as u64, qp);
                    }
                }
                if used >= 2 {
                    let mut lcm_b = BigUint::from_u64(1);
                    let mut ok = true;
                    for acc in &accs {
                        if let Some((_, _, den)) = acc.rational_reconstruct() {
                            if !den.is_zero() {
                                lcm_b = lcm_b.lcm(&den);
                            }
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok || lcm_b.bit_len() < 4 {
                        continue;
                    }
                    let stab = prev_lcm.as_ref() == Some(&lcm_b);
                    prev_lcm = Some(lcm_b.clone());
                    if !stab && lcm_b.to_u128_checked().is_none() {
                        continue;
                    }
                    let cand_b = if mult_gcd.is_zero() {
                        lcm_b
                    } else {
                        BigUint::gcd(mult_gcd.clone(), lcm_b)
                    };
                    let Some(mut cand_u128) = cand_b.to_u128_checked() else {
                        if stab {
                            mult_gcd = cand_b;
                            break;
                        }
                        continue;
                    };
                    if cand_u128 <= 100
                        || !jac.is_zero(&jac.scalar_mul(&base_div, cand_u128, &mut ops), &mut ops)
                    {
                        continue;
                    }
                    // Strip small spurious determinant prime factors while preserving [cand_u128] base_div == 0:
                    let mut d_strip = 2u128;
                    while d_strip <= 200_000
                        && cand_u128 > hw_upper
                        && d_strip * d_strip <= cand_u128
                    {
                        while cand_u128.is_multiple_of(d_strip) {
                            let cm = cand_u128 / d_strip;
                            if jac.is_zero(&jac.scalar_mul(&base_div, cm, &mut ops), &mut ops) {
                                cand_u128 = cm;
                            } else {
                                break;
                            }
                        }
                        d_strip += if d_strip == 2 { 1 } else { 2 };
                    }
                    mult_gcd = BigUint {
                        limbs: if cand_u128 > (u64::MAX as u128) {
                            vec![cand_u128 as u64, (cand_u128 >> 64) as u64]
                        } else {
                            vec![cand_u128 as u64]
                        },
                    };
                    if cand_u128 > hw_upper {
                        break;
                    }
                    if let Some((om, r_prime, d1)) =
                        factor_prime_order_on_compact_jac(&jac, &base_div, cand_u128)
                    {
                        let fb_est = (2.6 * (p as f64).sqrt()).ceil() + 2.0;
                        if fb_est < 0.45 * (r_prime as f64).sqrt() && r_prime <= hw_upper {
                            certified = Some((om, r_prime, d1));
                            break 'fold;
                        }
                        break 'fold;
                    }
                    break 'fold;
                }
            }
        }
        if let Some((om, r_prime, d1)) = certified {
            // Certify exact 3x3 Hasse-Witt / Cartier-Manin p-rank 3 (ordinary) on the accepted curve:
            let (hw_matrix, hw_det, hw_tr) =
                crate::quartic_jac::compute_quartic_hasse_witt(&quartic);
            let expected_tr = ((p as i64 + 1 - n1_pts as i64).rem_euclid(p as i64)) as u64;
            if hw_tr != expected_tr || hw_det == 0 {
                continue;
            }
            jac.hw_matrix = hw_matrix;
            jac.hw_det_mod_p = hw_det;

            let mut rng = Rng64::new(qseed ^ 0xF00D_CAFE);
            let planted_d = 3 + (rng.next_u64() as u128) % (r_prime - 4);
            let d2 = jac.scalar_mul(&d1, planted_d, &mut ops);
            return Ok(CompactQuarticChallenge {
                p,
                quartic,
                jac,
                group_order_mult: om,
                r: r_prime,
                d1,
                d2,
                planted_scalar_for_assert_only: planted_d,
            });
        }
    }
    Err(format!(
        "failed to generate compact quartic challenge at p={p}"
    ))
}
