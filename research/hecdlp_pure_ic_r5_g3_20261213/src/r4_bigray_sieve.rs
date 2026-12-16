//! Lead R4-L3a: 2D Bi-Gray Split-Even (`Y^2 = F_8(X)`) Padé Sieve + Lead R4-L4 Full Stack
//! (Markowitz SGE + CSR Delayed-Reduction `b = 8` Block Wiedemann + Zero-Walk Algebraic Target
//! Descent + Unimodular-SGE Order-Free `r = None` Multi-Target `K in {1, 4, 16, 32}`).
//!
//! Zero random group-walk steps anywhere in relation harvesting or target descent:
//! - Relation harvesting: 2D Bi-Gray Split-Even Padé Sieve (`Y^2 = F_8(X)`, exact `+2*[P_base]`
//!   regulator, `0 fmul, 0 finv` across Gray sign-cube states `(-+), (--), (+-)`, Vieta 5-mul
//!   quadratic cofactor + zero-`fmul` Pellet-Stickelberger Jacobi symbol) and Odd-Model Gray-Code Sieve.
//! - Target decomposition: pure algebraic degree-4 Nagao pencil `R_t(x) = (f_7 - (v + t u)^2)/u`
//!   evaluated directly on the target Mumford divisor `D = (u, v)` (`0` Cantor group walks!),
//!   bucketing `t_c = (+-y_c - v(x_c)) / u(x_c)` across `FB union {resolved LPs}` in ONE `batch_inv`!
//! - Linear algebra: Markowitz SGE (`weight <= 3`, `max_fill <= 4`, unimodular `+-1` over `Z` & `Z/rZ`)
//!   + CSR row-wise delayed-reduction `b = 8` (adaptive `b = 4`) Block Wiedemann!

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::block_wiedemann::MultiTargetOrderFreeReceipt;
use crate::block_wiedemann_b8::{
    solve_scalar_wiedemann_full, solve_sge_block_wiedemann_full, solve_sge_block_wiedemann_target,
    solve_sge_scalar_wiedemann_target, R4BlockWiedemannTelemetry,
};
use crate::curve::{Genus3Curve, MumfordDiv3, SplitEvenModel};
use crate::field::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, BigUint, CrtAccumulator,
    Fp, OpCount, QuadTable, Rng64,
};
use crate::linalg::{
    peel_1core, solve_relation_system, solve_wiedemann_target, LaVariant, RawRel, SparseRow,
};
use crate::r4_pellet_ntt::{quad_pellet_jacobi, split_cubic_pellet_zero_cz, PelletFilterStats};
use crate::sge::{
    build_transposed_cramer_system_mod_q, sge_compress_over_z, sge_z_backsubstitute_mod_r,
    z_core_to_mod_r, SgeStats,
};
use crate::solvers::{fb_size_g3, SolveReceipt};
use crate::splitting::{SplitOutcome, ZeroCzCubicCtx};

/// Odd-model factor base `B = { (x_i, +y_i) }` with canonical positive `y_i <= (p-1)/2`.
#[derive(Clone, Debug)]
pub struct OddFb {
    pub xs: Vec<u64>,
    pub ys: Vec<u64>,
    pub x_to_col: HashMap<u64, u32>,
}

impl OddFb {
    pub fn build(curve: &Genus3Curve, c_base: f64, qt: &QuadTable, ops: &mut OpCount) -> Self {
        let p = curve.p;
        let half = (p - 1) / 2;
        let target = fb_size_g3(p, c_base).clamp(12, (p as usize) / 2);
        let mut xs = Vec::with_capacity(target);
        let mut ys = Vec::with_capacity(target);
        let mut x_to_col = HashMap::with_capacity(target * 2);
        for x in 0..p {
            if xs.len() >= target {
                break;
            }
            let fx = curve.eval_f(x, ops);
            if fx == 0 {
                continue;
            }
            if let Some(y0) = qt.sqrt_opt(fx, ops) {
                let y = if y0 <= half { y0 } else { p - y0 };
                let col = xs.len() as u32;
                xs.push(x);
                ys.push(y);
                x_to_col.insert(x, col);
            }
        }
        Self { xs, ys, x_to_col }
    }
}

/// Precomputed Split-Even factor base on `Y^2 = F_8(X)` with `w_+ = Y - Y_inf(X)` and `2*Y`.
pub struct BiGrayEvenFb {
    pub odd_fb: OddFb,
    pub even_model: SplitEvenModel,
    pub big_xs: Vec<u64>,
    pub big_ys: Vec<u64>,
    pub wp: Vec<u64>,
    pub two_y: Vec<u64>,
    pub base_col: u32,
}

impl BiGrayEvenFb {
    pub fn build(
        curve: &Genus3Curve,
        c_base: f64,
        qt: &QuadTable,
        ops: &mut OpCount,
    ) -> Result<Self, String> {
        let fp = Fp::new(curve.p);
        let odd_fb = OddFb::build(curve, c_base, qt, ops);
        let b_idx = odd_fb
            .ys
            .iter()
            .position(|&y| y != 0)
            .ok_or_else(|| "no non-Weierstrass FB point".to_string())?;
        let x0 = odd_fb.xs[b_idx];
        let y0 = odd_fb.ys[b_idx];
        let even_model = SplitEvenModel::from_odd_point(curve, x0, y0, ops)?;

        let n = odd_fb.xs.len();
        let mut big_xs = vec![0u64; n];
        let mut big_ys = vec![0u64; n];
        let mut wp = vec![0u64; n];
        let mut two_y = vec![0u64; n];

        let mut filt_cols = Vec::with_capacity(n);
        let mut filt_ys = Vec::with_capacity(n);
        let mut dxs = Vec::with_capacity(n);
        for (i, (&ox, &oy)) in odd_fb.xs.iter().zip(odd_fb.ys.iter()).enumerate() {
            if ox == x0 {
                continue;
            }
            filt_cols.push(i);
            filt_ys.push(oy);
            dxs.push(fp.sub(ox, x0, ops));
        }
        let mut inv_dxs = vec![0u64; dxs.len()];
        fp.batch_inv(&dxs, &mut inv_dxs, ops);

        for (k, &ci) in filt_cols.iter().enumerate() {
            let bx = inv_dxs[k];
            let bx2 = fp.sqr(bx, ops);
            let bx4 = fp.sqr(bx2, ops);
            let by = fp.mul(fp.mul(filt_ys[k], even_model.y0_inv, ops), bx4, ops);
            let yinf = even_model.eval_y_inf(bx, ops);
            big_xs[ci] = bx;
            big_ys[ci] = by;
            wp[ci] = fp.sub(by, yinf, ops);
            two_y[ci] = fp.dbl(by, ops);
        }

        Ok(Self {
            odd_fb,
            even_model,
            big_xs,
            big_ys,
            wp,
            two_y,
            base_col: b_idx as u32,
        })
    }

    pub fn active_indices(&self) -> Vec<usize> {
        (0..self.odd_fb.xs.len())
            .filter(|&i| i != self.base_col as usize)
            .collect()
    }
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

/// Harvested hyperelliptic relation pool with explicit LP point coordinates `(x, canon_y)`
/// so zero-walk algebraic target descent can leverage `FB union {resolved LPs}`!
#[derive(Clone, Debug)]
pub struct HyperellipticHarvest {
    pub rels: Vec<RawRel>,
    pub lp_pts: Vec<(u64, u64)>, // 1-indexed: lp_pts[vid - 1] = (x, canon_y)
    pub n_lp_verts: usize,
}

#[allow(clippy::too_many_arguments)]
fn record_odd_rel(
    p: u64,
    odd_fb: &OddFb,
    fb_in: &[(u32, i8)],
    lp_pts_in: &[(u64, u64)],
    lp_map: &mut HashMap<u64, u32>,
    lp_pts: &mut Vec<(u64, u64)>,
    parent: &mut Vec<u32>,
    edges_c: &mut Vec<u32>,
    verts_c: &mut Vec<u32>,
    zero_lp: &mut usize,
    rels: &mut Vec<RawRel>,
) {
    let half = (p - 1) / 2;
    let mut fb_terms: Vec<(u32, i8)> = fb_in.to_vec();
    let mut lp_terms: Vec<(u32, i8)> = Vec::with_capacity(2);

    for &(lx, ly) in lp_pts_in {
        if let Some(&col) = odd_fb.x_to_col.get(&lx) {
            let fy = odd_fb.ys[col as usize];
            let s = if ly == fy { 1i8 } else { -1i8 };
            fb_terms.push((col, s));
        } else {
            let (cy, s) = if ly <= half {
                (ly, 1i8)
            } else {
                (p - ly, -1i8)
            };
            let vid = if let Some(&id) = lp_map.get(&lx) {
                id
            } else {
                let id = parent.len() as u32;
                lp_map.insert(lx, id);
                lp_pts.push((lx, cy));
                parent.push(id);
                edges_c.push(0);
                verts_c.push(1);
                id
            };
            lp_terms.push((vid, s));
        }
    }

    // Merge LP duplicates:
    lp_terms.sort_unstable_by_key(|&(v, _)| v);
    let mut mlp: Vec<(u32, i8)> = Vec::with_capacity(lp_terms.len());
    for (v, s) in lp_terms {
        if let Some(last) = mlp.last_mut() {
            if last.0 == v {
                last.1 = last.1.saturating_add(s);
                continue;
            }
        }
        mlp.push((v, s));
    }
    mlp.retain(|&(_, s)| s != 0);
    if mlp.len() > 2 || mlp.iter().any(|&(_, s)| s.abs() != 1) {
        return;
    }

    let mut rel = RawRel {
        fb: fb_terms,
        lp: [(0, 0); 2],
        nlp: mlp.len() as u8,
        tcoef: 0,
        rhs: 0,
    };
    for (i, &t) in mlp.iter().enumerate() {
        rel.lp[i] = t;
    }
    rel.canonicalize(None);
    if rel.fb.is_empty() && rel.nlp == 0 {
        return;
    }

    match rel.nlp {
        0 => *zero_lp += 1,
        1 => {
            let r1 = uf_find(parent, rel.lp[0].0);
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
            let r1 = uf_find(parent, rel.lp[0].0);
            let r2 = uf_find(parent, rel.lp[1].0);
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
    rels.push(rel);
}

/// Lead R4-L3a: Collect genus-3 relations on `Y^2 = F_8(X)` via the 2D Bi-Gray Split-Even Padé Sieve:
/// - Axis 1 (Sign-Cube Gray): `0 fmul, 0 finv` per FB point in states `(-+), (--), (+-)`;
/// - Axis 2 (Sliding Window `W = 8`): hoisted `(X_c - X_a)^{-1}` (1 `batch_inv` per window);
/// - Exact Vieta 5-mul quadratic cofactor + zero-`fmul` Pellet-Stickelberger Jacobi prefilter!
pub fn collect_bigray_split_even_relations(
    curve: &Genus3Curve,
    efb: &BiGrayEvenFb,
    qt: &QuadTable,
    target_cycles: usize,
    ops: &mut OpCount,
) -> HyperellipticHarvest {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let active = efb.active_indices();
    let n_act = active.len();

    let mut rels: Vec<RawRel> = Vec::with_capacity(target_cycles * 4);
    let mut lp_map: HashMap<u64, u32> = HashMap::new();
    let mut lp_pts: Vec<(u64, u64)> = Vec::new();
    let mut parent: Vec<u32> = vec![0];
    let mut edges_c: Vec<u32> = vec![0];
    let mut verts_c: Vec<u32> = vec![1];
    let mut zero_lp = 0usize;

    let mut bucket_head = vec![u32::MAX; p as usize];
    let mut bucket_cnt = vec![0u8; p as usize];
    let mut touched_lam: Vec<u32> = Vec::with_capacity(n_act * 2);
    let mut node_col: Vec<u32> = Vec::with_capacity(n_act * 2);
    let mut node_sign: Vec<i8> = Vec::with_capacity(n_act * 2);
    let mut node_next: Vec<u32> = Vec::with_capacity(n_act * 2);

    let mut lam_pos = vec![0u64; n_act];
    let mut lam_neg = vec![0u64; n_act];
    let mut delta0 = vec![0u64; n_act];
    let mut delta1 = vec![0u64; n_act];

    const WIN: usize = 8;
    let c3 = efb.even_model.y_inf[3];
    let c2 = efb.even_model.y_inf[2];

    // Helper closure to sweep all 4 Gray sign states for a pair `(i0, i1)` with precomputed `id0, id1`:
    let mut sweep_pair =
        |i0: usize, i1: usize, id0_row: &[u64], id1_row: &[u64], ops: &mut OpCount| {
            let c0 = active[i0];
            let c1 = active[i1];
            let x0 = efb.big_xs[c0];
            let x1 = efb.big_xs[c1];
            let two_y0 = efb.two_y[c0];
            let two_y1 = efb.two_y[c1];
            let w0_p = efb.wp[c0];
            let w1_p = efb.wp[c1];

            let inv_d01 = fp.neg(id0_row[i1], ops);
            let alpha0 = fp.mul(two_y0, inv_d01, ops);
            let alpha1 = fp.neg(fp.mul(two_y1, inv_d01, ops), ops);

            let a1_pp = fp.mul(fp.sub(w0_p, w1_p, ops), inv_d01, ops);
            let a0_pp = fp.sub(w0_p, fp.mul(a1_pp, x0, ops), ops);
            let da1_0 = fp.neg(alpha0, ops);
            let da0_0 = fp.mul(alpha0, x1, ops);
            let da1_1 = fp.neg(alpha1, ops);
            let da0_1 = fp.mul(alpha1, x0, ops);

            for k in (i1 + 1)..n_act {
                let cc = active[k];
                let id0 = id0_row[k];
                let id1 = id1_row[k];
                let inv_d = fp.mul(id0, id1, ops);
                let xc = efb.big_xs[cc];
                let r_val = fp.add(fp.mul(a1_pp, xc, ops), a0_pp, ops);
                let lp = fp.mul(fp.sub(efb.wp[cc], r_val, ops), inv_d, ops);
                let ln = fp.sub(lp, fp.mul(efb.two_y[cc], inv_d, ops), ops);
                lam_pos[k] = lp;
                lam_neg[k] = ln;
                delta0[k] = fp.mul(alpha0, id0, ops);
                delta1[k] = fp.mul(alpha1, id1, ops);
            }

            let mut cur_a1 = a1_pp;
            let mut cur_a0 = a0_pp;
            let sum01 = fp.add(x0, x1, ops);
            let prod01 = fp.mul(x0, x1, ops);
            let sign_states: [(i8, i8); 4] = [(1, 1), (-1, 1), (-1, -1), (1, -1)];

            for (st_idx, &(s0, s1)) in sign_states.iter().enumerate() {
                if st_idx == 1 {
                    cur_a1 = fp.add(cur_a1, da1_0, ops);
                    cur_a0 = fp.add(cur_a0, da0_0, ops);
                    for k in (i1 + 1)..n_act {
                        lam_pos[k] = fp.add(lam_pos[k], delta0[k], ops);
                        lam_neg[k] = fp.add(lam_neg[k], delta0[k], ops);
                    }
                } else if st_idx == 2 {
                    cur_a1 = fp.add(cur_a1, da1_1, ops);
                    cur_a0 = fp.add(cur_a0, da0_1, ops);
                    for k in (i1 + 1)..n_act {
                        lam_pos[k] = fp.add(lam_pos[k], delta1[k], ops);
                        lam_neg[k] = fp.add(lam_neg[k], delta1[k], ops);
                    }
                } else if st_idx == 3 {
                    cur_a1 = fp.sub(cur_a1, da1_0, ops);
                    cur_a0 = fp.sub(cur_a0, da0_0, ops);
                    for k in (i1 + 1)..n_act {
                        lam_pos[k] = fp.sub(lam_pos[k], delta0[k], ops);
                        lam_neg[k] = fp.sub(lam_neg[k], delta0[k], ops);
                    }
                }

                for k in (i1 + 1)..n_act {
                    let cc = active[k] as u32;
                    for (lam, sgn) in [(lam_pos[k], 1i8), (lam_neg[k], -1i8)] {
                        if lam == 0 {
                            continue;
                        }
                        let li = lam as usize;
                        let prev = bucket_head[li];
                        if prev == u32::MAX {
                            touched_lam.push(lam as u32);
                        }
                        let nid = node_col.len() as u32;
                        node_col.push(cc);
                        node_sign.push(sgn);
                        node_next.push(prev);
                        bucket_head[li] = nid;
                        bucket_cnt[li] = bucket_cnt[li].saturating_add(1);
                    }
                }

                let mut hit_lams = Vec::new();
                for &lam_u32 in &touched_lam {
                    if bucket_cnt[lam_u32 as usize] >= 2 {
                        hit_lams.push(lam_u32 as u64);
                    }
                }
                if !hit_lams.is_empty() {
                    let mut inv_lams = vec![0u64; hit_lams.len()];
                    fp.batch_inv(&hit_lams, &mut inv_lams, ops);
                    for (&lam, &inv_lam) in hit_lams.iter().zip(inv_lams.iter()) {
                        let mut hits: Vec<(u32, i8)> = Vec::new();
                        let mut cur = bucket_head[lam as usize];
                        while cur != u32::MAX {
                            let ci = node_col[cur as usize];
                            let sg = node_sign[cur as usize];
                            if !hits.iter().any(|&(c, _)| c == ci) {
                                hits.push((ci, sg));
                            }
                            cur = node_next[cur as usize];
                        }
                        if hits.len() < 2 {
                            continue;
                        }
                        let (ca, sa) = hits[0];
                        let (cb, sb) = hits[1];
                        let xa = efb.big_xs[ca as usize];
                        let xb = efb.big_xs[cb as usize];

                        // Vieta 5-mul quadratic cofactor:
                        let beta = fp.sub(cur_a1, fp.mul(lam, sum01, ops), ops);
                        let gamma = fp.add(cur_a0, fp.mul(lam, prod01, ops), ops);
                        let e5 = fp.add(fp.mul(beta, inv_lam, ops), c3, ops);
                        let num_e4 = fp.add(gamma, fp.mul(c3, beta, ops), ops);
                        let e4 = fp.add(
                            fp.add(fp.mul(num_e4, inv_lam, ops), c2, ops),
                            fp.mul(lam, inv2, ops),
                            ops,
                        );
                        let sum_ab = fp.add(xa, xb, ops);
                        let prod_ab = fp.mul(xa, xb, ops);
                        let s1_4 = fp.add(sum01, sum_ab, ops);
                        let s2_4 = fp.add(
                            fp.add(prod01, prod_ab, ops),
                            fp.mul(sum01, sum_ab, ops),
                            ops,
                        );
                        let b2 = fp.add(e5, s1_4, ops);
                        let c2_q = fp.sub(fp.add(e4, fp.mul(s1_4, b2, ops), ops), s2_4, ops);

                        // Zero-fmul Pellet-Stickelberger deg-2 splitting check!
                        if quad_pellet_jacobi(fp, b2, c2_q, ops) < 0 {
                            continue;
                        }
                        let disc2 = fp.sub(fp.sqr(b2, ops), fp.dbl(fp.dbl(c2_q, ops), ops), ops);
                        let Some(sd) = qt.sqrt_opt(disc2, ops) else {
                            continue;
                        };
                        let neg_b2 = fp.neg(b2, ops);
                        let qx1 = fp.mul(fp.add(neg_b2, sd, ops), inv2, ops);
                        let qx2 = fp.mul(fp.sub(neg_b2, sd, ops), inv2, ops);

                        let mut lp_out = Vec::with_capacity(2);
                        let mut valid = true;
                        for qx in [qx1, qx2] {
                            if qx == 0 {
                                continue;
                            }
                            let yinf = efb.even_model.eval_y_inf(qx, ops);
                            let r2 = fp.add(
                                fp.mul(fp.add(fp.mul(lam, qx, ops), beta, ops), qx, ops),
                                gamma,
                                ops,
                            );
                            let qy = fp.add(yinf, r2, ops);
                            if let Some((ox, oy)) = efb.even_model.even_to_odd_point(qx, qy, ops) {
                                lp_out.push((ox, oy));
                            } else {
                                valid = false;
                            }
                        }
                        if !valid {
                            continue;
                        }
                        // Exact Jac(C_3) divisor identity: sum_{i=1}^6 [P_i] + 2*[P_base] == 0!
                        let fb_terms = [
                            (c0 as u32, s0),
                            (c1 as u32, s1),
                            (ca, sa),
                            (cb, sb),
                            (efb.base_col, 2i8),
                        ];
                        record_odd_rel(
                            p,
                            &efb.odd_fb,
                            &fb_terms,
                            &lp_out,
                            &mut lp_map,
                            &mut lp_pts,
                            &mut parent,
                            &mut edges_c,
                            &mut verts_c,
                            &mut zero_lp,
                            &mut rels,
                        );
                    }
                }

                for &lam_u32 in &touched_lam {
                    let li = lam_u32 as usize;
                    bucket_head[li] = u32::MAX;
                    bucket_cnt[li] = 0;
                }
                touched_lam.clear();
                node_col.clear();
                node_sign.clear();
                node_next.clear();
            }
            count_cycles(zero_lp, &parent, &edges_c, &verts_c)
        };

    let mut cur_cycles = 0usize;
    'outer_win: for win_start in (0..n_act).step_by(WIN) {
        let win_end = (win_start + WIN).min(n_act);
        let wlen = win_end - win_start;
        if wlen < 2 {
            break;
        }
        let mut diffs = Vec::with_capacity(wlen * n_act);
        let mut dmap = Vec::with_capacity(wlen * n_act);
        for w in 0..wlen {
            let a_col = active[win_start + w];
            let xa = efb.big_xs[a_col];
            for (k, &c_col) in active.iter().enumerate() {
                if c_col == a_col {
                    continue;
                }
                let d = fp.sub(efb.big_xs[c_col], xa, ops);
                if d != 0 {
                    diffs.push(d);
                    dmap.push((w, k));
                }
            }
        }
        let mut invs = vec![0u64; diffs.len()];
        fp.batch_inv(&diffs, &mut invs, ops);
        let mut inv_dx = vec![vec![0u64; n_act]; wlen];
        for (&(w, k), &iv) in dmap.iter().zip(invs.iter()) {
            inv_dx[w][k] = iv;
        }

        for w0 in 0..wlen {
            for w1 in (w0 + 1)..wlen {
                cur_cycles = sweep_pair(
                    win_start + w0,
                    win_start + w1,
                    &inv_dx[w0],
                    &inv_dx[w1],
                    ops,
                );
                if cur_cycles >= target_cycles {
                    break 'outer_win;
                }
            }
        }
    }

    // Cross-window fallback if small p needs additional pairs:
    if cur_cycles < target_cycles {
        'cross: for i0 in 0..n_act.min(24) {
            let c0 = active[i0];
            let x0 = efb.big_xs[c0];
            let mut d0 = Vec::with_capacity(n_act);
            let mut k0 = Vec::with_capacity(n_act);
            for (k, &cc) in active.iter().enumerate() {
                if cc == c0 {
                    continue;
                }
                let d = fp.sub(efb.big_xs[cc], x0, ops);
                if d != 0 {
                    d0.push(d);
                    k0.push(k);
                }
            }
            let mut inv_d0 = vec![0u64; d0.len()];
            fp.batch_inv(&d0, &mut inv_d0, ops);
            let mut id0_row = vec![0u64; n_act];
            for (&k, &iv) in k0.iter().zip(inv_d0.iter()) {
                id0_row[k] = iv;
            }
            for i1 in (i0 + WIN)..n_act {
                if i1 + 4 >= n_act {
                    break;
                }
                let c1 = active[i1];
                let x1 = efb.big_xs[c1];
                let mut d1 = Vec::with_capacity(n_act);
                let mut k1 = Vec::with_capacity(n_act);
                for (k, &cc) in active.iter().enumerate() {
                    if k <= i1 || cc == c1 {
                        continue;
                    }
                    let d = fp.sub(efb.big_xs[cc], x1, ops);
                    if d != 0 {
                        d1.push(d);
                        k1.push(k);
                    }
                }
                let mut inv_d1 = vec![0u64; d1.len()];
                fp.batch_inv(&d1, &mut inv_d1, ops);
                let mut id1_row = vec![0u64; n_act];
                for (&k, &iv) in k1.iter().zip(inv_d1.iter()) {
                    id1_row[k] = iv;
                }
                cur_cycles = sweep_pair(i0, i1, &id0_row, &id1_row, ops);
                if cur_cycles >= target_cycles {
                    break 'cross;
                }
            }
        }
    }

    HyperellipticHarvest {
        n_lp_verts: parent.len(),
        rels,
        lp_pts,
    }
}

/// Odd-model Gray-code sliding-window sieve (`y^2 = f_7(x)`, cubic pencil `y = l_0 + l_1 x + l_2 x^2 + t u(x)`)
/// paired with Pellet-Stickelberger `deg 2` cofactor check — collects exact `RawRel` + `lp_pts`!
pub fn collect_odd_gray_sieve_relations(
    curve: &Genus3Curve,
    fb: &OddFb,
    qt: &QuadTable,
    target_cycles: usize,
    ops: &mut OpCount,
) -> HyperellipticHarvest {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let n_fb = fb.xs.len();

    let mut rels: Vec<RawRel> = Vec::with_capacity(target_cycles * 4);
    let mut lp_map: HashMap<u64, u32> = HashMap::new();
    let mut lp_pts: Vec<(u64, u64)> = Vec::new();
    let mut parent: Vec<u32> = vec![0];
    let mut edges_c: Vec<u32> = vec![0];
    let mut verts_c: Vec<u32> = vec![1];
    let mut zero_lp = 0usize;

    let mut bucket_head = vec![u32::MAX; p as usize];
    let mut bucket_cnt = vec![0u8; p as usize];
    let mut touched_t: Vec<u32> = Vec::with_capacity(n_fb * 2);
    let mut node_col: Vec<u32> = Vec::with_capacity(n_fb * 2);
    let mut node_sign: Vec<i8> = Vec::with_capacity(n_fb * 2);
    let mut node_next: Vec<u32> = Vec::with_capacity(n_fb * 2);

    // Precompute `inv_dx` in sliding windows of 8 anchors for 0-finv outer pairs `(c0, c1)`:
    const WIN: usize = 8;
    let mut t_pos = vec![0u64; n_fb];
    let mut t_neg = vec![0u64; n_fb];
    let mut d_t0 = vec![0u64; n_fb];
    let mut d_t1 = vec![0u64; n_fb];

    // Degree-3 pencil `y = v(x) + t * u(x)` through 3 anchors `(c0, c1, c2)` -> `R_t(x) = (f_7 - (v+t u)^2)/u`
    // has degree 4 (`lead = 1`! `X^4 + (f_6 - t^2 - u_2) X^3 + ...`):
    'win_loop: for win_start in (0..n_fb).step_by(WIN) {
        let win_end = (win_start + WIN).min(n_fb);
        let wlen = win_end - win_start;
        if wlen < 3 {
            break;
        }
        let mut diffs = Vec::with_capacity(wlen * n_fb);
        let mut dmap = Vec::with_capacity(wlen * n_fb);
        for w in 0..wlen {
            let xa = fb.xs[win_start + w];
            for (c, &xc) in fb.xs.iter().enumerate().take(n_fb) {
                if c == win_start + w {
                    continue;
                }
                let d = fp.sub(xc, xa, ops);
                if d != 0 {
                    diffs.push(d);
                    dmap.push((w, c));
                }
            }
        }
        let mut invs = vec![0u64; diffs.len()];
        fp.batch_inv(&diffs, &mut invs, ops);
        let mut inv_dx = vec![vec![0u64; n_fb]; wlen];
        for (&(w, c), &iv) in dmap.iter().zip(invs.iter()) {
            inv_dx[w][c] = iv;
        }

        for w0 in 0..wlen {
            let c0 = win_start + w0;
            let (x0, y0) = (fb.xs[c0], fb.ys[c0]);
            for w1 in (w0 + 1)..wlen {
                let c1 = win_start + w1;
                let (x1, y1) = (fb.xs[c1], fb.ys[c1]);
                let inv_01 = fp.neg(inv_dx[w0][c1], ops); // 1/(x0 - x1)

                for w2 in (w1 + 1)..wlen {
                    let c2 = win_start + w2;
                    let (x2, y2) = (fb.xs[c2], fb.ys[c2]);
                    let inv_02 = fp.neg(inv_dx[w0][c2], ops); // 1/(x0 - x2)
                    let inv_12 = fp.neg(inv_dx[w1][c2], ops); // 1/(x1 - x2)

                    let s01 = fp.add(x0, x1, ops);
                    let p01 = fp.mul(x0, x1, ops);
                    let u2 = fp.neg(fp.add(s01, x2, ops), ops);
                    let u1 = fp.add(p01, fp.mul(s01, x2, ops), ops);
                    let u0 = fp.neg(fp.mul(p01, x2, ops), ops);

                    // Lagrange weights for (s0, s1, s2) = (+, +, +):
                    let k0 = fp.mul(fp.mul(y0, inv_01, ops), inv_02, ops);
                    let k1 = fp.neg(fp.mul(fp.mul(y1, inv_01, ops), inv_12, ops), ops);
                    let k2 = fp.mul(fp.mul(y2, inv_02, ops), inv_12, ops);

                    let two_k0 = fp.dbl(k0, ops);
                    let two_k1 = fp.dbl(k1, ops);

                    // Initial v_{+++}(x) = v2 x^2 + v1 x + v0:
                    let v2_init = fp.add(fp.add(k0, k1, ops), k2, ops);
                    let v1_init = fp.neg(
                        fp.add(
                            fp.add(
                                fp.mul(k0, fp.add(x1, x2, ops), ops),
                                fp.mul(k1, fp.add(x0, x2, ops), ops),
                                ops,
                            ),
                            fp.mul(k2, s01, ops),
                            ops,
                        ),
                        ops,
                    );
                    let v0_init = fp.add(
                        fp.add(
                            fp.mul(k0, fp.mul(x1, x2, ops), ops),
                            fp.mul(k1, fp.mul(x0, x2, ops), ops),
                            ops,
                        ),
                        fp.mul(k2, p01, ops),
                        ops,
                    );

                    // Hoist `1/u(x_c)` and Gray-code deltas `d_t0 = 2 k0 / (x_c - x0)` across 4 sign states!
                    for c in (c2 + 1)..n_fb {
                        let inv_u = fp.mul(
                            fp.mul(inv_dx[w0][c], inv_dx[w1][c], ops),
                            inv_dx[w2][c],
                            ops,
                        );
                        let xc = fb.xs[c];
                        let vc = fp.add(
                            fp.mul(fp.add(fp.mul(v2_init, xc, ops), v1_init, ops), xc, ops),
                            v0_init,
                            ops,
                        );
                        let tp = fp.mul(fp.sub(fb.ys[c], vc, ops), inv_u, ops);
                        let tn = fp.sub(tp, fp.mul(fp.dbl(fb.ys[c], ops), inv_u, ops), ops);
                        t_pos[c] = tp;
                        t_neg[c] = tn;
                        d_t0[c] = fp.mul(two_k0, inv_dx[w0][c], ops);
                        d_t1[c] = fp.mul(two_k1, inv_dx[w1][c], ops);
                    }

                    // 4 Gray states on (s0, s1) with s2 = +1 (up to global negation covers all 8!):
                    let mut cur_v2 = v2_init;
                    let mut cur_v1 = v1_init;
                    let mut cur_v0 = v0_init;
                    let dv1_0 = fp.mul(two_k0, fp.add(x1, x2, ops), ops);
                    let dv0_0 = fp.neg(fp.mul(two_k0, fp.mul(x1, x2, ops), ops), ops);
                    let dv1_1 = fp.mul(two_k1, fp.add(x0, x2, ops), ops);
                    let dv0_1 = fp.neg(fp.mul(two_k1, fp.mul(x0, x2, ops), ops), ops);

                    let states: [(i8, i8); 4] = [(1, 1), (-1, 1), (-1, -1), (1, -1)];
                    for (si, &(s0, s1)) in states.iter().enumerate() {
                        if si == 1 {
                            cur_v2 = fp.sub(cur_v2, two_k0, ops);
                            cur_v1 = fp.add(cur_v1, dv1_0, ops);
                            cur_v0 = fp.add(cur_v0, dv0_0, ops);
                            for c in (c2 + 1)..n_fb {
                                t_pos[c] = fp.add(t_pos[c], d_t0[c], ops);
                                t_neg[c] = fp.add(t_neg[c], d_t0[c], ops);
                            }
                        } else if si == 2 {
                            cur_v2 = fp.sub(cur_v2, two_k1, ops);
                            cur_v1 = fp.add(cur_v1, dv1_1, ops);
                            cur_v0 = fp.add(cur_v0, dv0_1, ops);
                            for c in (c2 + 1)..n_fb {
                                t_pos[c] = fp.add(t_pos[c], d_t1[c], ops);
                                t_neg[c] = fp.add(t_neg[c], d_t1[c], ops);
                            }
                        } else if si == 3 {
                            cur_v2 = fp.add(cur_v2, two_k0, ops);
                            cur_v1 = fp.sub(cur_v1, dv1_0, ops);
                            cur_v0 = fp.sub(cur_v0, dv0_0, ops);
                            for c in (c2 + 1)..n_fb {
                                t_pos[c] = fp.sub(t_pos[c], d_t0[c], ops);
                                t_neg[c] = fp.sub(t_neg[c], d_t0[c], ops);
                            }
                        }

                        for c in (c2 + 1)..n_fb {
                            for (tv, sg) in [(t_pos[c], 1i8), (t_neg[c], -1i8)] {
                                let ti = tv as usize;
                                if bucket_head[ti] == u32::MAX {
                                    touched_t.push(tv as u32);
                                }
                                let nid = node_col.len() as u32;
                                node_col.push(c as u32);
                                node_sign.push(sg);
                                node_next.push(bucket_head[ti]);
                                bucket_head[ti] = nid;
                                bucket_cnt[ti] = bucket_cnt[ti].saturating_add(1);
                            }
                        }

                        // Compute monic deg-4 R_t(x) = (f_7 - (v + t u)^2)/u leading 2 coeffs for hit buckets:
                        for &t_u32 in &touched_t {
                            if bucket_cnt[t_u32 as usize] < 2 {
                                continue;
                            }
                            let mut hits: Vec<(u32, i8)> = Vec::new();
                            let mut cur = bucket_head[t_u32 as usize];
                            while cur != u32::MAX {
                                let ci = node_col[cur as usize];
                                let sg = node_sign[cur as usize];
                                if !hits.iter().any(|&(c, _)| c == ci) {
                                    hits.push((ci, sg));
                                }
                                cur = node_next[cur as usize];
                            }
                            if hits.len() < 2 {
                                continue;
                            }
                            let t = t_u32 as u64;
                            let (ca, sa) = hits[0];
                            let (cb, sb) = hits[1];
                            let xa = fb.xs[ca as usize];
                            let xb = fb.xs[cb as usize];

                            // Leading coeffs of `N(x) = f_7(x) - (t x^3 + (cur_v2 + t u2) x^2 + ...)^2`:
                            // N_7 = 1, N_6 = f[6] - t^2, N_5 = f[5] - 2*t*(cur_v2 + t*u2)
                            // Divide by monic u(x) = x^3 + u2 x^2 + u1 x + u0 -> monic deg-4 R_t(x) = x^4 + r3 x^3 + r2 x^2 + ...:
                            let t2 = fp.sqr(t, ops);
                            let n6 = fp.sub(curve.f[6], t2, ops);
                            let w2 = fp.add(cur_v2, fp.mul(t, u2, ops), ops);
                            let n5 = fp.sub(curve.f[5], fp.dbl(fp.mul(t, w2, ops), ops), ops);
                            let r3 = fp.sub(n6, u2, ops);
                            let r2 = fp.sub(fp.sub(n5, u1, ops), fp.mul(r3, u2, ops), ops);

                            // Divide out (x - xa)(x - xb) = x^2 - (xa+xb) x + xa*xb -> monic quadratic x^2 + b2 x + c2:
                            let sab = fp.add(xa, xb, ops);
                            let pab = fp.mul(xa, xb, ops);
                            let b2 = fp.add(r3, sab, ops);
                            let c2_q = fp.sub(fp.add(r2, fp.mul(sab, b2, ops), ops), pab, ops);

                            // Zero-fmul Pellet-Stickelberger deg-2 splitting check!
                            if quad_pellet_jacobi(fp, b2, c2_q, ops) < 0 {
                                continue;
                            }
                            let disc2 =
                                fp.sub(fp.sqr(b2, ops), fp.dbl(fp.dbl(c2_q, ops), ops), ops);
                            let Some(sd) = qt.sqrt_opt(disc2, ops) else {
                                continue;
                            };
                            let neg_b2 = fp.neg(b2, ops);
                            let qx1 = fp.mul(fp.add(neg_b2, sd, ops), inv2, ops);
                            let qx2 = fp.mul(fp.sub(neg_b2, sd, ops), inv2, ops);

                            let eval_y = |qx: u64, o: &mut OpCount| -> u64 {
                                let ux = fp.add(
                                    fp.mul(fp.add(fp.mul(fp.add(qx, u2, o), qx, o), u1, o), qx, o),
                                    u0,
                                    o,
                                );
                                let vx = fp.add(
                                    fp.mul(fp.add(fp.mul(cur_v2, qx, o), cur_v1, o), qx, o),
                                    cur_v0,
                                    o,
                                );
                                fp.add(vx, fp.mul(t, ux, o), o)
                            };
                            let qy1 = eval_y(qx1, ops);
                            let qy2 = eval_y(qx2, ops);
                            let fb_terms = [
                                (c0 as u32, s0),
                                (c1 as u32, s1),
                                (c2 as u32, 1i8),
                                (ca, sa),
                                (cb, sb),
                            ];
                            record_odd_rel(
                                p,
                                fb,
                                &fb_terms,
                                &[(qx1, qy1), (qx2, qy2)],
                                &mut lp_map,
                                &mut lp_pts,
                                &mut parent,
                                &mut edges_c,
                                &mut verts_c,
                                &mut zero_lp,
                                &mut rels,
                            );
                        }

                        for &t_u32 in &touched_t {
                            let ti = t_u32 as usize;
                            bucket_head[ti] = u32::MAX;
                            bucket_cnt[ti] = 0;
                        }
                        touched_t.clear();
                        node_col.clear();
                        node_sign.clear();
                        node_next.clear();
                    }

                    if count_cycles(zero_lp, &parent, &edges_c, &verts_c) >= target_cycles {
                        break 'win_loop;
                    }
                }
            }
        }
    }

    HyperellipticHarvest {
        n_lp_verts: parent.len(),
        rels,
        lp_pts,
    }
}

// ── Exact Spanning-Tree Cycle Builder + LP Log Propagation ──────────────────

pub struct HyperLpTree {
    pub tree_edges: Vec<(u32, usize)>,
}

pub fn build_z_cycles_and_lp_tree_pub(
    rels: &[RawRel],
    n_lp_verts: usize,
) -> (Vec<Vec<(u32, i64)>>, HyperLpTree) {
    build_z_cycles_and_lp_tree(rels, n_lp_verts)
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn decompose_pair_zero_walk_pub(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    fb: &OddFb,
    harvest: &HyperellipticHarvest,
    lp_tree: &HyperLpTree,
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<(Vec<(u32, i64)>, Vec<(u32, i64)>)> {
    let (pool_map, pool) = build_sparse_point_expr_pool(fb, harvest, lp_tree);
    let e1 = decompose_divisor_zero_walk_to_fb(curve, d1, &pool_map, &pool, qt, ops)?;
    let e2 = decompose_divisor_zero_walk_to_fb(curve, d2, &pool_map, &pool, qt, ops)?;
    Some((e1, e2))
}

fn build_z_cycles_and_lp_tree(
    rels: &[RawRel],
    n_lp_verts: usize,
) -> (Vec<Vec<(u32, i64)>>, HyperLpTree) {
    let mut lp_deg = vec![0u32; n_lp_verts];
    for r in rels {
        for i in 0..(r.nlp as usize) {
            lp_deg[r.lp[i].0 as usize] += 1;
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
            if (0..(r.nlp as usize)).any(|i| lp_deg[r.lp[i].0 as usize] <= 1) {
                alive[idx] = false;
                for &(lv, _) in r.lp.iter().take(r.nlp as usize) {
                    let v = lv as usize;
                    lp_deg[v] = lp_deg[v].saturating_sub(1);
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
        match r.nlp {
            0 => {
                let row: Vec<(u32, i64)> = r.fb.iter().map(|&(c, s)| (c, s as i64)).collect();
                if !row.is_empty() {
                    z_rows.push(row);
                }
            }
            1 => {
                let v = r.lp[0].0;
                adj[0].push((v, idx));
                adj[v as usize].push((0, idx));
                edge_list.push((0, v, idx));
            }
            2 => {
                let (u, v) = (r.lp[0].0, r.lp[1].0);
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
                let (sv, su_opt) = if rel.nlp == 1 {
                    (rel.lp[0].1 as i64, None)
                } else if rel.lp[0].0 == v {
                    (rel.lp[0].1 as i64, Some(rel.lp[1].1 as i64))
                } else {
                    (rel.lp[1].1 as i64, Some(rel.lp[0].1 as i64))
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
                for &(c, s) in &rel.fb {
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
            for i in 0..(rel.nlp as usize) {
                rcoef += (rel.lp[i].1 as i64) * root_sign[rel.lp[i].0 as usize];
            }
            if rcoef != 0 {
                continue;
            }
            let mut row = Vec::new();
            for &(c, s) in &rel.fb {
                row.push((c, s as i64));
            }
            for &(lv, ls_i8) in rel.lp.iter().take(rel.nlp as usize) {
                let ls = ls_i8 as i64;
                for &(c, coeff) in &lp_expr[lv as usize] {
                    row.push((c, ls * coeff));
                }
            }
            let merged = merge_z(row);
            if !merged.is_empty() {
                z_rows.push(merged);
            }
        }
        cur_comp += 1;
    }

    // Expand LP log propagation to ALL 1LP/2LP leaves connected to root 0 for dense zero-walk descent!
    let mut known_lp = vec![false; n_lp_verts];
    known_lp[0] = true;
    for &(v, _) in &tree_edges {
        known_lp[v as usize] = true;
    }
    let mut added = true;
    while added {
        added = false;
        for (ridx, rel) in rels.iter().enumerate() {
            if rel.nlp == 1 {
                let v = rel.lp[0].0;
                if !known_lp[v as usize] {
                    known_lp[v as usize] = true;
                    tree_edges.push((v, ridx));
                    added = true;
                }
            } else if rel.nlp == 2 {
                let (u, v) = (rel.lp[0].0, rel.lp[1].0);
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

    (z_rows, HyperLpTree { tree_edges })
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

// ── 100% Zero-Walk Algebraic Target Descent on Jac(C_3)(F_p) ────────────────

/// Propagate known discrete logs from `ell_fb` to ALL connected LP points via `HyperLpTree`,
/// building a fast `x -> (canon_y, log)` lookup table (`FB union {resolved LPs}`)!
fn build_known_point_log_map(
    fb: &OddFb,
    harvest: &HyperellipticHarvest,
    lp_tree: &HyperLpTree,
    ell_fb: &[u128],
    fb_resolved: &[bool],
    r: u128,
    ops: &mut OpCount,
) -> HashMap<u64, (u64, u128)> {
    let mut ell_lp: Vec<Option<u128>> = vec![None; harvest.n_lp_verts];
    ell_lp[0] = Some(0);
    for &(vid, ridx) in &lp_tree.tree_edges {
        let rel = &harvest.rels[ridx];
        let mut sum = 0u128;
        let mut ok = true;
        for &(c, s) in &rel.fb {
            if !fb_resolved[c as usize] {
                ok = false;
                break;
            }
            let coeff = i64_mod_r(s as i64, r);
            ops.fmul += 1;
            ops.fadd += 1;
            sum = add_mod_u128(sum, mul_mod_u128(coeff, ell_fb[c as usize], r), r);
        }
        if !ok {
            continue;
        }
        let mut sv_sign = 1i8;
        for &(lv, ls) in rel.lp.iter().take(rel.nlp as usize) {
            if lv == vid {
                sv_sign = ls;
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
            // sv_sign * ell_lp[vid] + sum == 0 mod r => ell_lp[vid] = -sv_sign * sum
            ell_lp[vid as usize] = Some(if sv_sign == 1 {
                neg_mod_u128(sum, r)
            } else {
                sum
            });
        }
    }

    let mut map = HashMap::with_capacity((fb.xs.len() + harvest.lp_pts.len()) * 2);
    for (i, (&x, &y)) in fb.xs.iter().zip(fb.ys.iter()).enumerate() {
        if fb_resolved[i] {
            map.insert(x, (y, ell_fb[i]));
        }
    }
    for (i, &(x, y)) in harvest.lp_pts.iter().enumerate() {
        if let Some(lg) = ell_lp[i + 1] {
            map.entry(x).or_insert((y, lg));
        }
    }
    map
}

/// Pure Algebraic 0-Walk Nagao-Pencil Target Descent on `D = (u, v) in Jac(C_3)(F_p)`!
///
/// Evaluates `R_t(x) = (f_7(x) - (v(x) + t * u(x))^2) / u(x)` (monic degree 4) directly on
/// the target divisor `D` with **ZERO random walks** (`0` Cantor group ops on Level-0, plus
/// deterministic algebraic 2-level `1LP` tree descent on a single fresh point `[Q - infty]` if needed!).
///
/// Exact identity: `D + sum_{k=1}^4 [(x_k, +(v(x_k) + t u(x_k))) - infty] == 0 in Jac(C_3)(F_p)`.
pub fn target_descent_zero_walk_odd(
    curve: &Genus3Curve,
    target: &MumfordDiv3,
    known_map: &HashMap<u64, (u64, u128)>,
    known_list: &[(u64, u64, u128)],
    qt: &QuadTable,
    r: u128,
    ops: &mut OpCount,
) -> Option<u128> {
    if target.is_identity() {
        return Some(0);
    }
    if target.deg < 3 {
        // Low-degree divisor: direct algebraic root extraction (deg 1 or deg 2 -> 0 group ops!):
        return descend_low_deg_div(curve, target, known_map, known_list, qt, r, ops);
    }

    // Level-0: Zero-walk degree-4 Nagao pencil directly on `target = (u, v)` (`0` group ops!):
    if let Some(lg) = nagao_pencil_on_deg3(curve, target, known_map, known_list, qt, r, 0, ops) {
        return Some(lg);
    }

    // Level-1: 2-level algebraic `1LP` tree descent (`D = -(P1 + P2 + P3 + Q)` where `Q` is a
    // fresh point whose `[Q - infty]` is algebraically descended via a 3-point Lagrange pencil — 0 group ops!):
    if let Some(lg) = nagao_pencil_on_deg3(curve, target, known_map, known_list, qt, r, 1, ops) {
        return Some(lg);
    }

    // Level-2 & Level-3: 2-branch `2LP` and 1-hit Pellet-ZeroCZ `3LP` algebraic tree descent (0 group ops!):
    if let Some(lg) = nagao_pencil_on_deg3(curve, target, known_map, known_list, qt, r, 2, ops) {
        return Some(lg);
    }
    if let Some(lg) = nagao_pencil_on_deg3(curve, target, known_map, known_list, qt, r, 3, ops) {
        return Some(lg);
    }

    // Level-4 (tiny-p / small-FB zero-hit fallback, 0 Cantor group ops!):
    // Pure algebraic principal-divisor shift `div(y - W_a(x)) = target + [P_a - infty] + D'_a = 0`
    // (`R_{t_a}(x) = (x - x_a) * u'_3(x)`):
    for &(xa, ya, la) in known_list.iter().take(24) {
        for (sy, sl) in [
            (ya, la),
            (Fp::new(curve.p).neg(ya, ops), neg_mod_u128(la, r)),
        ] {
            if let Some(d_prime) = shift_deg3_algebraic_by_point(curve, target, xa, sy, ops) {
                for sub_d in [0u8, 1, 2] {
                    if let Some(lp) = nagao_pencil_on_deg3(
                        curve, &d_prime, known_map, known_list, qt, r, sub_d, ops,
                    ) {
                        return Some(neg_mod_u128(add_mod_u128(sl, lp, r), r));
                    }
                }
            }
        }
    }
    None
}

fn cubics_coprime(fp: Fp, a: &[u64; 3], b: &[u64; 3], ops: &mut OpCount) -> bool {
    let mut p0 = vec![a[0], a[1], a[2], 1u64];
    let mut p1 = vec![
        fp.sub(a[0], b[0], ops),
        fp.sub(a[1], b[1], ops),
        fp.sub(a[2], b[2], ops),
    ];
    while p1.last() == Some(&0) {
        p1.pop();
    }
    while !p1.is_empty() {
        if p1.len() == 1 {
            return true;
        }
        let d1 = p1.len() - 1;
        let inv_lead = fp.inv(p1[d1], ops);
        while p0.len() >= p1.len() {
            let d0 = p0.len() - 1;
            let lead0 = p0[d0];
            p0.pop();
            if lead0 != 0 {
                let fac = fp.mul(lead0, inv_lead, ops);
                let shift = d0 - d1;
                for i in 0..d1 {
                    let sub = fp.mul(fac, p1[i], ops);
                    p0[shift + i] = fp.sub(p0[shift + i], sub, ops);
                }
            }
            while p0.last() == Some(&0) {
                p0.pop();
            }
        }
        std::mem::swap(&mut p0, &mut p1);
    }
    p0.len() == 1
}

/// Pure algebraic principal-divisor shift (`0` Cantor group ops!):
/// Given `D = (u, v)` (`deg = 3`) and point `P_a = (xa, ya)` (`ya != 0, u(xa) != 0`),
/// constructs `W(x) = v(x) + t * u(x)` passing through `P_a` and extracts the exact monic cubic
/// cofactor `D' = (tilde_u, W mod tilde_u)` of `(f_7 - W^2) / (u * (x - xa))`, satisfying
/// `D + [P_a - infty] + D' == 0` in `Jac(C_3)(F_p)`.
fn shift_deg3_algebraic_by_point(
    curve: &Genus3Curve,
    div: &MumfordDiv3,
    xa: u64,
    ya: u64,
    ops: &mut OpCount,
) -> Option<MumfordDiv3> {
    if div.deg != 3 || ya == 0 {
        return None;
    }
    let fp = Fp::new(curve.p);
    let (u0, u1, u2) = (div.u[0], div.u[1], div.u[2]);
    let (v0, v1, v2) = (div.v[0], div.v[1], div.v[2]);
    let ux = fp.add(
        fp.mul(
            fp.add(fp.mul(fp.add(xa, u2, ops), xa, ops), u1, ops),
            xa,
            ops,
        ),
        u0,
        ops,
    );
    if ux == 0 {
        return None;
    }
    let vx = fp.add(
        fp.mul(fp.add(fp.mul(v2, xa, ops), v1, ops), xa, ops),
        v0,
        ops,
    );
    let t = fp.mul(fp.sub(ya, vx, ops), fp.inv(ux, ops), ops);
    let w2 = fp.add(v2, fp.mul(t, u2, ops), ops);
    let w1 = fp.add(v1, fp.mul(t, u1, ops), ops);
    let w0 = fp.add(v0, fp.mul(t, u0, ops), ops);

    let t2 = fp.sqr(t, ops);
    let n6 = fp.sub(curve.f[6], t2, ops);
    let n5 = fp.sub(curve.f[5], fp.dbl(fp.mul(t, w2, ops), ops), ops);
    let n4 = fp.sub(
        curve.f[4],
        fp.add(fp.sqr(w2, ops), fp.dbl(fp.mul(t, w1, ops), ops), ops),
        ops,
    );
    let n3 = fp.sub(
        curve.f[3],
        fp.dbl(fp.add(fp.mul(w2, w1, ops), fp.mul(t, w0, ops), ops), ops),
        ops,
    );

    let r3 = fp.sub(n6, u2, ops);
    let r2 = fp.sub(fp.sub(n5, u1, ops), fp.mul(u2, r3, ops), ops);
    let r1 = fp.sub(
        fp.sub(fp.sub(n4, u0, ops), fp.mul(u1, r3, ops), ops),
        fp.mul(u2, r2, ops),
        ops,
    );
    let r0 = fp.sub(
        fp.sub(
            fp.sub(n3, fp.mul(u0, r3, ops), ops),
            fp.mul(u1, r2, ops),
            ops,
        ),
        fp.mul(u2, r1, ops),
        ops,
    );

    let c2 = fp.add(r3, xa, ops);
    let c1 = fp.add(r2, fp.mul(xa, c2, ops), ops);
    let c0 = fp.add(r1, fp.mul(xa, c1, ops), ops);
    if fp.add(r0, fp.mul(xa, c0, ops), ops) != 0 {
        return None;
    }
    let tux = fp.add(
        fp.mul(
            fp.add(fp.mul(fp.add(xa, c2, ops), xa, ops), c1, ops),
            xa,
            ops,
        ),
        c0,
        ops,
    );
    if tux == 0 || !cubics_coprime(fp, &[u0, u1, u2], &[c0, c1, c2], ops) {
        return None;
    }
    let tv2 = fp.sub(w2, fp.mul(t, c2, ops), ops);
    let tv1 = fp.sub(w1, fp.mul(t, c1, ops), ops);
    let tv0 = fp.sub(w0, fp.mul(t, c0, ops), ops);
    Some(MumfordDiv3 {
        u: [c0, c1, c2],
        v: [tv0, tv1, tv2],
        deg: 3,
    })
}

fn descend_low_deg_div(
    curve: &Genus3Curve,
    div: &MumfordDiv3,
    known_map: &HashMap<u64, (u64, u128)>,
    known_list: &[(u64, u64, u128)],
    qt: &QuadTable,
    r: u128,
    ops: &mut OpCount,
) -> Option<u128> {
    let fp = Fp::new(curve.p);
    if div.deg == 1 {
        let x = fp.neg(div.u[0], ops);
        let y = div.v[0];
        if let Some(&(cy, lg)) = known_map.get(&x) {
            return Some(if y == cy { lg } else { neg_mod_u128(lg, r) });
        }
        return descend_single_point_algebraic(curve, x, y, known_map, known_list, qt, r, ops);
    }
    if div.deg == 2 {
        let inv2 = curve.p.div_ceil(2);
        let b = div.u[1];
        let c = div.u[0];
        let disc = fp.sub(fp.sqr(b, ops), fp.dbl(fp.dbl(c, ops), ops), ops);
        if let Some(sd) = qt.sqrt_opt(disc, ops) {
            let nb = fp.neg(b, ops);
            let x1 = fp.mul(fp.add(nb, sd, ops), inv2, ops);
            let x2 = fp.mul(fp.sub(nb, sd, ops), inv2, ops);
            let y1 = fp.add(fp.mul(div.v[1], x1, ops), div.v[0], ops);
            let y2 = fp.add(fp.mul(div.v[1], x2, ops), div.v[0], ops);
            let l1 = if let Some(&(cy, lg)) = known_map.get(&x1) {
                if y1 == cy {
                    lg
                } else {
                    neg_mod_u128(lg, r)
                }
            } else {
                descend_single_point_algebraic(curve, x1, y1, known_map, known_list, qt, r, ops)?
            };
            let l2 = if let Some(&(cy, lg)) = known_map.get(&x2) {
                if y2 == cy {
                    lg
                } else {
                    neg_mod_u128(lg, r)
                }
            } else {
                descend_single_point_algebraic(curve, x2, y2, known_map, known_list, qt, r, ops)?
            };
            return Some(add_mod_u128(l1, l2, r));
        }
        // Irreducible quadratic `u_2(x) = x^2 + b x + c`: exact 0-walk polynomial CRT lift
        // `D' = D + [P_a - infty] = (u_2(x)*(x - x_a), v_1(x) + alpha*u_2(x))` (deg 3, 0 Cantor ops!):
        for &(xa, ya, la) in known_list.iter().take(16) {
            let u2_xa = fp.add(fp.mul(fp.add(xa, b, ops), xa, ops), c, ops);
            if u2_xa == 0 {
                continue;
            }
            let v1_xa = fp.add(fp.mul(div.v[1], xa, ops), div.v[0], ops);
            let alpha = fp.mul(fp.sub(ya, v1_xa, ops), fp.inv(u2_xa, ops), ops);
            let div3 = MumfordDiv3 {
                u: [
                    fp.neg(fp.mul(c, xa, ops), ops),
                    fp.sub(c, fp.mul(b, xa, ops), ops),
                    fp.sub(b, xa, ops),
                ],
                v: [
                    fp.add(div.v[0], fp.mul(alpha, c, ops), ops),
                    fp.add(div.v[1], fp.mul(alpha, b, ops), ops),
                    alpha,
                ],
                deg: 3,
            };
            for depth in [0u8, 1, 2] {
                if let Some(d3_lg) =
                    nagao_pencil_on_deg3(curve, &div3, known_map, known_list, qt, r, depth, ops)
                {
                    return Some(sub_mod_u128(d3_lg, la, r));
                }
            }
        }
    }
    None
}

/// Descend a single fresh point `Q = (qx, qy)` into `known_map` via a zero-walk cubic interpolation
/// pencil anchored at `(Q, P_a, P_b)` (`P_a, P_b in known_list`)!
#[allow(clippy::too_many_arguments)]
fn descend_single_point_algebraic(
    curve: &Genus3Curve,
    qx: u64,
    qy: u64,
    known_map: &HashMap<u64, (u64, u128)>,
    known_list: &[(u64, u64, u128)],
    qt: &QuadTable,
    r: u128,
    ops: &mut OpCount,
) -> Option<u128> {
    if let Some(&(cy, lg)) = known_map.get(&qx) {
        return Some(if qy == cy { lg } else { neg_mod_u128(lg, r) });
    }
    let fp = Fp::new(curve.p);
    let max_pairs = known_list.len().min(24);
    for i in 0..max_pairs {
        let (x1, y1, l1) = known_list[i];
        if x1 == qx {
            continue;
        }
        for &(x2, y2, l2) in known_list.iter().take(max_pairs).skip(i + 1) {
            if x2 == qx || x2 == x1 {
                continue;
            }
            // Build degree-3 Mumford divisor D = [Q] + [P_1] + [P_2] directly by Lagrange (0 Cantor ops!):
            let s01 = fp.add(qx, x1, ops);
            let p01 = fp.mul(qx, x1, ops);
            let u2 = fp.neg(fp.add(s01, x2, ops), ops);
            let u1 = fp.add(p01, fp.mul(s01, x2, ops), ops);
            let u0 = fp.neg(fp.mul(p01, x2, ops), ops);
            let d01 = fp.sub(qx, x1, ops);
            let d02 = fp.sub(qx, x2, ops);
            let d12 = fp.sub(x1, x2, ops);
            let inv_all = fp.inv(fp.mul(fp.mul(d01, d02, ops), d12, ops), ops);
            let k0 = fp.mul(qy, fp.mul(d12, inv_all, ops), ops);
            let k1 = fp.mul(y1, fp.neg(fp.mul(d02, inv_all, ops), ops), ops);
            let k2 = fp.mul(y2, fp.mul(d01, inv_all, ops), ops);
            let v2 = fp.add(fp.add(k0, k1, ops), k2, ops);
            let v1 = fp.neg(
                fp.add(
                    fp.add(
                        fp.mul(k0, fp.add(x1, x2, ops), ops),
                        fp.mul(k1, fp.add(qx, x2, ops), ops),
                        ops,
                    ),
                    fp.mul(k2, s01, ops),
                    ops,
                ),
                ops,
            );
            let v0 = fp.add(
                fp.add(
                    fp.mul(k0, fp.mul(x1, x2, ops), ops),
                    fp.mul(k1, fp.mul(qx, x2, ops), ops),
                    ops,
                ),
                fp.mul(k2, p01, ops),
                ops,
            );
            let div3 = MumfordDiv3 {
                u: [u0, u1, u2],
                v: [v0, v1, v2],
                deg: 3,
            };
            for sub_d in [0u8, 1] {
                if let Some(d3_log) =
                    nagao_pencil_on_deg3(curve, &div3, known_map, known_list, qt, r, sub_d, ops)
                {
                    let sum12 = add_mod_u128(l1, l2, r);
                    return Some(sub_mod_u128(d3_log, sum12, r));
                }
            }
        }
    }
    None
}

/// Degree-4 Nagao pencil `R_t(x) = (f_7 - (v + t u)^2)/u` directly on a degree-3 Mumford divisor `D = (u, v)`.
/// `allow_depth = 0`: requires all 4 points of `R_t` in `known_map`.
/// `allow_depth = 1`: also admits `3` known points + `1` fresh point `Q` descended algebraically!
#[allow(clippy::too_many_arguments)]
fn nagao_pencil_on_deg3(
    curve: &Genus3Curve,
    div: &MumfordDiv3,
    known_map: &HashMap<u64, (u64, u128)>,
    known_list: &[(u64, u64, u128)],
    qt: &QuadTable,
    r: u128,
    allow_depth: u8,
    ops: &mut OpCount,
) -> Option<u128> {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let (u0, u1, u2) = (div.u[0], div.u[1], div.u[2]);
    let (v0, v1, v2) = (div.v[0], div.v[1], div.v[2]);

    // Evaluate `u(x_k)` and `v(x_k)` at ALL known points in `known_list` and batch invert `u(x_k)`:
    let n_k = known_list.len();
    let mut k_idx = Vec::with_capacity(n_k);
    let mut u_vals = Vec::with_capacity(n_k);
    let mut v_vals = Vec::with_capacity(n_k);

    for (idx, &(xk, _, _)) in known_list.iter().enumerate() {
        let ux = fp.add(
            fp.mul(
                fp.add(fp.mul(fp.add(xk, u2, ops), xk, ops), u1, ops),
                xk,
                ops,
            ),
            u0,
            ops,
        );
        if ux == 0 {
            continue;
        }
        let vx = fp.add(
            fp.mul(fp.add(fp.mul(v2, xk, ops), v1, ops), xk, ops),
            v0,
            ops,
        );
        k_idx.push(idx);
        u_vals.push(ux);
        v_vals.push(vx);
    }
    if u_vals.len() < 2 {
        return None;
    }
    let mut inv_u = vec![0u64; u_vals.len()];
    fp.batch_inv(&u_vals, &mut inv_u, ops);

    // Bucket `t = (+-y_k - v(x_k)) / u(x_k)` in deterministic BTreeMap (bitwise reproducible!):
    let mut buckets: BTreeMap<u64, Vec<(usize, i8)>> = BTreeMap::new();
    for m in 0..k_idx.len() {
        let ki = k_idx[m];
        let yk = known_list[ki].1;
        let iu = inv_u[m];
        let vx = v_vals[m];
        let tp = fp.mul(fp.sub(yk, vx, ops), iu, ops);
        let tn = fp.mul(fp.sub(fp.neg(yk, ops), vx, ops), iu, ops);
        buckets.entry(tp).or_default().push((ki, 1));
        if tn != tp {
            buckets.entry(tn).or_default().push((ki, -1));
        }
    }

    // Pass 1: Look for instant 0-level hits (all 4 points of R_t in known_map):
    let mut pending_1lp: Vec<(u64, u64, u128)> = Vec::new();
    let mut pending_2lp: Vec<(u64, u64, u64, u64, u128)> = Vec::new();
    for (&t, hits) in &buckets {
        if hits.len() < 2 {
            continue;
        }
        // Take 2 distinct x-coordinates from this bucket:
        let (k1, s1) = hits[0];
        let Some(&(k2, s2)) = hits.iter().skip(1).find(|&&(k, _)| k != k1) else {
            continue;
        };
        let (x1, _, l1) = known_list[k1];
        let (x2, _, l2) = known_list[k2];

        // Extract monic quadratic cofactor x^2 + b2 x + c2 of R_t(x) / ((x - x1)(x - x2)):
        let t2 = fp.sqr(t, ops);
        let n6 = fp.sub(curve.f[6], t2, ops);
        let w2 = fp.add(v2, fp.mul(t, u2, ops), ops);
        let n5 = fp.sub(curve.f[5], fp.dbl(fp.mul(t, w2, ops), ops), ops);
        let r3 = fp.sub(n6, u2, ops);
        let r2 = fp.sub(fp.sub(n5, u1, ops), fp.mul(r3, u2, ops), ops);

        let sab = fp.add(x1, x2, ops);
        let pab = fp.mul(x1, x2, ops);
        let b2 = fp.add(r3, sab, ops);
        let c2_q = fp.sub(fp.add(r2, fp.mul(sab, b2, ops), ops), pab, ops);

        if quad_pellet_jacobi(fp, b2, c2_q, ops) < 0 {
            continue;
        }
        let disc2 = fp.sub(fp.sqr(b2, ops), fp.dbl(fp.dbl(c2_q, ops), ops), ops);
        let Some(sd) = qt.sqrt_opt(disc2, ops) else {
            continue;
        };
        let neg_b2 = fp.neg(b2, ops);
        let qx1 = fp.mul(fp.add(neg_b2, sd, ops), inv2, ops);
        let qx2 = fp.mul(fp.sub(neg_b2, sd, ops), inv2, ops);

        let eval_y = |qx: u64, o: &mut OpCount| -> u64 {
            let ux = fp.add(
                fp.mul(fp.add(fp.mul(fp.add(qx, u2, o), qx, o), u1, o), qx, o),
                u0,
                o,
            );
            let vx = fp.add(fp.mul(fp.add(fp.mul(v2, qx, o), v1, o), qx, o), v0, o);
            fp.add(vx, fp.mul(t, ux, o), o)
        };
        let qy1 = eval_y(qx1, ops);
        let qy2 = eval_y(qx2, ops);

        let signed_log = |s: i8, lg: u128| -> u128 {
            if s >= 0 {
                lg
            } else {
                neg_mod_u128(lg, r)
            }
        };
        let mut sum_known = add_mod_u128(signed_log(s1, l1), signed_log(s2, l2), r);

        let m1 = known_map.get(&qx1);
        let m2 = known_map.get(&qx2);
        match (m1, m2) {
            (Some(&(cy1, lg1)), Some(&(cy2, lg2))) => {
                let sl1 = if qy1 == cy1 {
                    lg1
                } else {
                    neg_mod_u128(lg1, r)
                };
                let sl2 = if qy2 == cy2 {
                    lg2
                } else {
                    neg_mod_u128(lg2, r)
                };
                sum_known = add_mod_u128(sum_known, add_mod_u128(sl1, sl2, r), r);
                // D + sum(R_t) == 0 => log(D) = -sum_known mod r!
                return Some(neg_mod_u128(sum_known, r));
            }
            (Some(&(cy1, lg1)), None) if allow_depth > 0 && pending_1lp.len() < 12 => {
                let sl1 = if qy1 == cy1 {
                    lg1
                } else {
                    neg_mod_u128(lg1, r)
                };
                pending_1lp.push((qx2, qy2, add_mod_u128(sum_known, sl1, r)));
            }
            (None, Some(&(cy2, lg2))) if allow_depth > 0 && pending_1lp.len() < 12 => {
                let sl2 = if qy2 == cy2 {
                    lg2
                } else {
                    neg_mod_u128(lg2, r)
                };
                pending_1lp.push((qx1, qy1, add_mod_u128(sum_known, sl2, r)));
            }
            (None, None) if allow_depth >= 2 && pending_2lp.len() < 16 => {
                pending_2lp.push((qx1, qy1, qx2, qy2, sum_known));
            }
            _ => {}
        }
    }

    // Pass 2 (allow_depth >= 1): algebraically descend a single `1LP` intermediate point Q!
    for (qx, qy, partial_sum) in pending_1lp {
        if let Some(q_log) =
            descend_single_point_algebraic(curve, qx, qy, known_map, known_list, qt, r, ops)
        {
            let total = add_mod_u128(partial_sum, q_log, r);
            return Some(neg_mod_u128(total, r));
        }
    }
    // Pass 3 (allow_depth >= 2): algebraically descend two `1LP` intermediate points (Q1, Q2)!
    for (qx1, qy1, qx2, qy2, partial_sum) in pending_2lp {
        if let Some(l1) =
            descend_single_point_algebraic(curve, qx1, qy1, known_map, known_list, qt, r, ops)
        {
            if let Some(l2) =
                descend_single_point_algebraic(curve, qx2, qy2, known_map, known_list, qt, r, ops)
            {
                let total = add_mod_u128(partial_sum, add_mod_u128(l1, l2, r), r);
                return Some(neg_mod_u128(total, r));
            }
        }
    }
    // Pass 4 (allow_depth >= 3): 1-hit buckets -> R4-L1a Pellet-ZeroCZ cubic cofactor split (0 group ops!):
    if allow_depth >= 3 {
        let zctx = ZeroCzCubicCtx::new_counted(p, qt, ops);
        let mut pstats = PelletFilterStats::default();
        for (&t, hits) in &buckets {
            if hits.len() != 1 {
                continue;
            }
            let (k1, s1) = hits[0];
            let (x1, _, l1) = known_list[k1];
            let t2 = fp.sqr(t, ops);
            let w2 = fp.add(v2, fp.mul(t, u2, ops), ops);
            let w1 = fp.add(v1, fp.mul(t, u1, ops), ops);
            let n6 = fp.sub(curve.f[6], t2, ops);
            let n5 = fp.sub(curve.f[5], fp.dbl(fp.mul(t, w2, ops), ops), ops);
            let n4 = fp.sub(
                curve.f[4],
                fp.add(fp.sqr(w2, ops), fp.dbl(fp.mul(t, w1, ops), ops), ops),
                ops,
            );
            let r3 = fp.sub(n6, u2, ops);
            let r2 = fp.sub(fp.sub(n5, u1, ops), fp.mul(u2, r3, ops), ops);
            let r1 = fp.sub(
                fp.sub(fp.sub(n4, u0, ops), fp.mul(u1, r3, ops), ops),
                fp.mul(u2, r2, ops),
                ops,
            );
            let c2 = fp.add(r3, x1, ops);
            let c1 = fp.add(r2, fp.mul(x1, c2, ops), ops);
            let c0 = fp.add(r1, fp.mul(x1, c1, ops), ops);
            let SplitOutcome::LinearRoots { count: 3, roots } =
                split_cubic_pellet_zero_cz(fp, &[c0, c1, c2], qt, &zctx, &mut pstats, ops)
            else {
                continue;
            };
            let eval_y = |qx: u64, o: &mut OpCount| -> u64 {
                let ux = fp.add(
                    fp.mul(fp.add(fp.mul(fp.add(qx, u2, o), qx, o), u1, o), qx, o),
                    u0,
                    o,
                );
                let vx = fp.add(fp.mul(fp.add(fp.mul(v2, qx, o), v1, o), qx, o), v0, o);
                fp.add(vx, fp.mul(t, ux, o), o)
            };
            let mut sum = if s1 >= 0 { l1 } else { neg_mod_u128(l1, r) };
            let mut all_ok = true;
            for qx in roots {
                let qy = eval_y(qx, ops);
                if let Some(ql) =
                    descend_single_point_algebraic(curve, qx, qy, known_map, known_list, qt, r, ops)
                {
                    sum = add_mod_u128(sum, ql, r);
                } else {
                    all_ok = false;
                    break;
                }
            }
            if all_ok {
                return Some(neg_mod_u128(sum, r));
            }
        }
    }
    None
}

// ── Zero-Walk Algebraic Target Decomposition into Sparse FB Linear Combination ──

#[derive(Clone)]
struct PoolPointExpr {
    x: u64,
    y: u64,
    expr: Vec<(u32, i64)>,
}

fn scale_expr(expr: &[(u32, i64)], sign: i64, out: &mut Vec<(u32, i64)>) {
    for &(c, v) in expr {
        out.push((c, sign * v));
    }
}

fn build_sparse_point_expr_pool(
    fb: &OddFb,
    harvest: &HyperellipticHarvest,
    lp_tree: &HyperLpTree,
) -> (HashMap<u64, usize>, Vec<PoolPointExpr>) {
    let mut pool: Vec<PoolPointExpr> = Vec::with_capacity(fb.xs.len() + harvest.lp_pts.len());
    let mut map: HashMap<u64, usize> =
        HashMap::with_capacity((fb.xs.len() + harvest.lp_pts.len()) * 2);

    for (i, (&x, &y)) in fb.xs.iter().zip(fb.ys.iter()).enumerate() {
        let idx = pool.len();
        pool.push(PoolPointExpr {
            x,
            y,
            expr: vec![(i as u32, 1)],
        });
        map.insert(x, idx);
    }

    let mut lp_expr: Vec<Option<Vec<(u32, i64)>>> = vec![None; harvest.n_lp_verts];
    lp_expr[0] = Some(Vec::new());
    for &(vid, ridx) in &lp_tree.tree_edges {
        let rel = &harvest.rels[ridx];
        let mut terms: Vec<(u32, i64)> = Vec::with_capacity(rel.fb.len() + 12);
        for &(c, s) in &rel.fb {
            terms.push((c, s as i64));
        }
        let mut sv_sign = 1i64;
        let mut ok = true;
        for &(lv, ls) in rel.lp.iter().take(rel.nlp as usize) {
            if lv == vid {
                sv_sign = ls as i64;
                continue;
            }
            if let Some(ref e) = lp_expr[lv as usize] {
                scale_expr(e, ls as i64, &mut terms);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            let mut merged = merge_z(terms);
            // sv_sign * [LP_vid] + merged == 0 => [LP_vid] = -sv_sign * merged:
            let neg_sv = -sv_sign;
            for item in &mut merged {
                item.1 *= neg_sv;
            }
            // Keep target rows sparse (`<= 16` FB terms per LP vertex) while covering shallow LPs:
            if merged.len() <= 16 {
                let (lx, ly) = harvest.lp_pts[(vid - 1) as usize];
                map.entry(lx).or_insert_with(|| {
                    let idx = pool.len();
                    pool.push(PoolPointExpr {
                        x: lx,
                        y: ly,
                        expr: merged.clone(),
                    });
                    idx
                });
            }
            lp_expr[vid as usize] = Some(merged);
        }
    }
    pool.sort_by_key(|p| p.x);
    map.clear();
    for (i, pt) in pool.iter().enumerate() {
        map.insert(pt.x, i);
    }
    (map, pool)
}

#[allow(clippy::too_many_arguments)]
fn descend_single_point_to_expr(
    curve: &Genus3Curve,
    qx: u64,
    qy: u64,
    pool_map: &HashMap<u64, usize>,
    pool: &[PoolPointExpr],
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<Vec<(u32, i64)>> {
    if let Some(&idx) = pool_map.get(&qx) {
        let s = if qy == pool[idx].y { 1i64 } else { -1i64 };
        let mut out = Vec::with_capacity(pool[idx].expr.len());
        scale_expr(&pool[idx].expr, s, &mut out);
        return Some(out);
    }
    let fp = Fp::new(curve.p);
    let max_pairs = pool.len().min(24);
    for i in 0..max_pairs {
        let p1 = &pool[i];
        if p1.x == qx {
            continue;
        }
        for p2 in pool.iter().take(max_pairs).skip(i + 1) {
            if p2.x == qx || p2.x == p1.x {
                continue;
            }
            let s01 = fp.add(qx, p1.x, ops);
            let p01 = fp.mul(qx, p1.x, ops);
            let u2 = fp.neg(fp.add(s01, p2.x, ops), ops);
            let u1 = fp.add(p01, fp.mul(s01, p2.x, ops), ops);
            let u0 = fp.neg(fp.mul(p01, p2.x, ops), ops);
            let d01 = fp.sub(qx, p1.x, ops);
            let d02 = fp.sub(qx, p2.x, ops);
            let d12 = fp.sub(p1.x, p2.x, ops);
            let inv_all = fp.inv(fp.mul(fp.mul(d01, d02, ops), d12, ops), ops);
            let k0 = fp.mul(qy, fp.mul(d12, inv_all, ops), ops);
            let k1 = fp.mul(p1.y, fp.neg(fp.mul(d02, inv_all, ops), ops), ops);
            let k2 = fp.mul(p2.y, fp.mul(d01, inv_all, ops), ops);
            let v2 = fp.add(fp.add(k0, k1, ops), k2, ops);
            let v1 = fp.neg(
                fp.add(
                    fp.add(
                        fp.mul(k0, fp.add(p1.x, p2.x, ops), ops),
                        fp.mul(k1, fp.add(qx, p2.x, ops), ops),
                        ops,
                    ),
                    fp.mul(k2, s01, ops),
                    ops,
                ),
                ops,
            );
            let v0 = fp.add(
                fp.add(
                    fp.mul(k0, fp.mul(p1.x, p2.x, ops), ops),
                    fp.mul(k1, fp.mul(qx, p2.x, ops), ops),
                    ops,
                ),
                fp.mul(k2, p01, ops),
                ops,
            );
            let div3 = MumfordDiv3 {
                u: [u0, u1, u2],
                v: [v0, v1, v2],
                deg: 3,
            };
            if let Some(mut d3_expr) =
                nagao_pencil_deg3_to_expr(curve, &div3, pool_map, pool, qt, 0, ops)
            {
                scale_expr(&p1.expr, -1, &mut d3_expr);
                scale_expr(&p2.expr, -1, &mut d3_expr);
                return Some(merge_z(d3_expr));
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn nagao_pencil_deg3_to_expr(
    curve: &Genus3Curve,
    div: &MumfordDiv3,
    pool_map: &HashMap<u64, usize>,
    pool: &[PoolPointExpr],
    qt: &QuadTable,
    allow_depth: u8,
    ops: &mut OpCount,
) -> Option<Vec<(u32, i64)>> {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let (u0, u1, u2) = (div.u[0], div.u[1], div.u[2]);
    let (v0, v1, v2) = (div.v[0], div.v[1], div.v[2]);

    let n_k = pool.len();
    let mut k_idx = Vec::with_capacity(n_k);
    let mut u_vals = Vec::with_capacity(n_k);
    let mut v_vals = Vec::with_capacity(n_k);
    for (idx, pt) in pool.iter().enumerate() {
        let xk = pt.x;
        let ux = fp.add(
            fp.mul(
                fp.add(fp.mul(fp.add(xk, u2, ops), xk, ops), u1, ops),
                xk,
                ops,
            ),
            u0,
            ops,
        );
        if ux == 0 {
            continue;
        }
        let vx = fp.add(
            fp.mul(fp.add(fp.mul(v2, xk, ops), v1, ops), xk, ops),
            v0,
            ops,
        );
        k_idx.push(idx);
        u_vals.push(ux);
        v_vals.push(vx);
    }
    if u_vals.len() < 2 {
        return None;
    }
    let mut inv_u = vec![0u64; u_vals.len()];
    fp.batch_inv(&u_vals, &mut inv_u, ops);

    let mut buckets: BTreeMap<u64, Vec<(usize, i64)>> = BTreeMap::new();
    for m in 0..k_idx.len() {
        let ki = k_idx[m];
        let yk = pool[ki].y;
        let iu = inv_u[m];
        let vx = v_vals[m];
        let tp = fp.mul(fp.sub(yk, vx, ops), iu, ops);
        let tn = fp.mul(fp.sub(fp.neg(yk, ops), vx, ops), iu, ops);
        buckets.entry(tp).or_default().push((ki, 1));
        if tn != tp {
            buckets.entry(tn).or_default().push((ki, -1));
        }
    }

    let mut pending_1lp: Vec<(u64, u64, Vec<(u32, i64)>)> = Vec::new();
    let mut pending_2lp: Vec<(u64, u64, u64, u64, Vec<(u32, i64)>)> = Vec::new();

    for (&t, hits) in &buckets {
        if hits.len() < 2 {
            continue;
        }
        let (k1, s1) = hits[0];
        let Some(&(k2, s2)) = hits.iter().skip(1).find(|&&(k, _)| k != k1) else {
            continue;
        };
        let x1 = pool[k1].x;
        let x2 = pool[k2].x;

        let t2 = fp.sqr(t, ops);
        let n6 = fp.sub(curve.f[6], t2, ops);
        let w2 = fp.add(v2, fp.mul(t, u2, ops), ops);
        let n5 = fp.sub(curve.f[5], fp.dbl(fp.mul(t, w2, ops), ops), ops);
        let r3 = fp.sub(n6, u2, ops);
        let r2 = fp.sub(fp.sub(n5, u1, ops), fp.mul(r3, u2, ops), ops);

        let sab = fp.add(x1, x2, ops);
        let pab = fp.mul(x1, x2, ops);
        let b2 = fp.add(r3, sab, ops);
        let c2_q = fp.sub(fp.add(r2, fp.mul(sab, b2, ops), ops), pab, ops);

        if quad_pellet_jacobi(fp, b2, c2_q, ops) < 0 {
            continue;
        }
        let disc2 = fp.sub(fp.sqr(b2, ops), fp.dbl(fp.dbl(c2_q, ops), ops), ops);
        let Some(sd) = qt.sqrt_opt(disc2, ops) else {
            continue;
        };
        let neg_b2 = fp.neg(b2, ops);
        let qx1 = fp.mul(fp.add(neg_b2, sd, ops), inv2, ops);
        let qx2 = fp.mul(fp.sub(neg_b2, sd, ops), inv2, ops);

        let eval_y = |qx: u64, o: &mut OpCount| -> u64 {
            let ux = fp.add(
                fp.mul(fp.add(fp.mul(fp.add(qx, u2, o), qx, o), u1, o), qx, o),
                u0,
                o,
            );
            let vx = fp.add(fp.mul(fp.add(fp.mul(v2, qx, o), v1, o), qx, o), v0, o);
            fp.add(vx, fp.mul(t, ux, o), o)
        };
        let qy1 = eval_y(qx1, ops);
        let qy2 = eval_y(qx2, ops);

        // D + sum(R_t) == 0 => [D] == -sum(R_t):
        let mut neg_sum: Vec<(u32, i64)> = Vec::new();
        scale_expr(&pool[k1].expr, -s1, &mut neg_sum);
        scale_expr(&pool[k2].expr, -s2, &mut neg_sum);

        let m1 = pool_map.get(&qx1);
        let m2 = pool_map.get(&qx2);
        match (m1, m2) {
            (Some(&i1), Some(&i2)) => {
                let sg1 = if qy1 == pool[i1].y { -1i64 } else { 1i64 };
                let sg2 = if qy2 == pool[i2].y { -1i64 } else { 1i64 };
                scale_expr(&pool[i1].expr, sg1, &mut neg_sum);
                scale_expr(&pool[i2].expr, sg2, &mut neg_sum);
                return Some(merge_z(neg_sum));
            }
            (Some(&i1), None) if allow_depth >= 1 && pending_1lp.len() < 12 => {
                let sg1 = if qy1 == pool[i1].y { -1i64 } else { 1i64 };
                scale_expr(&pool[i1].expr, sg1, &mut neg_sum);
                pending_1lp.push((qx2, qy2, neg_sum));
            }
            (None, Some(&i2)) if allow_depth >= 1 && pending_1lp.len() < 12 => {
                let sg2 = if qy2 == pool[i2].y { -1i64 } else { 1i64 };
                scale_expr(&pool[i2].expr, sg2, &mut neg_sum);
                pending_1lp.push((qx1, qy1, neg_sum));
            }
            (None, None) if allow_depth >= 2 && pending_2lp.len() < 16 => {
                pending_2lp.push((qx1, qy1, qx2, qy2, neg_sum));
            }
            _ => {}
        }
    }

    for (qx, qy, mut neg_sum) in pending_1lp {
        if let Some(q_expr) = descend_single_point_to_expr(curve, qx, qy, pool_map, pool, qt, ops) {
            scale_expr(&q_expr, -1, &mut neg_sum);
            return Some(merge_z(neg_sum));
        }
    }
    for (qx1, qy1, qx2, qy2, mut neg_sum) in pending_2lp {
        if let Some(e1) = descend_single_point_to_expr(curve, qx1, qy1, pool_map, pool, qt, ops) {
            if let Some(e2) = descend_single_point_to_expr(curve, qx2, qy2, pool_map, pool, qt, ops)
            {
                scale_expr(&e1, -1, &mut neg_sum);
                scale_expr(&e2, -1, &mut neg_sum);
                return Some(merge_z(neg_sum));
            }
        }
    }
    None
}

fn decompose_divisor_zero_walk_to_fb(
    curve: &Genus3Curve,
    target: &MumfordDiv3,
    pool_map: &HashMap<u64, usize>,
    pool: &[PoolPointExpr],
    qt: &QuadTable,
    ops: &mut OpCount,
) -> Option<Vec<(u32, i64)>> {
    if target.is_identity() {
        return Some(Vec::new());
    }
    let fp = Fp::new(curve.p);
    if target.deg == 1 {
        let x = fp.neg(target.u[0], ops);
        let y = target.v[0];
        return descend_single_point_to_expr(curve, x, y, pool_map, pool, qt, ops);
    }
    if target.deg == 2 {
        let inv2 = curve.p.div_ceil(2);
        let b = target.u[1];
        let c = target.u[0];
        let disc = fp.sub(fp.sqr(b, ops), fp.dbl(fp.dbl(c, ops), ops), ops);
        if let Some(sd) = qt.sqrt_opt(disc, ops) {
            let nb = fp.neg(b, ops);
            let x1 = fp.mul(fp.add(nb, sd, ops), inv2, ops);
            let x2 = fp.mul(fp.sub(nb, sd, ops), inv2, ops);
            let y1 = fp.add(fp.mul(target.v[1], x1, ops), target.v[0], ops);
            let y2 = fp.add(fp.mul(target.v[1], x2, ops), target.v[0], ops);
            let mut e1 = descend_single_point_to_expr(curve, x1, y1, pool_map, pool, qt, ops)?;
            let e2 = descend_single_point_to_expr(curve, x2, y2, pool_map, pool, qt, ops)?;
            scale_expr(&e2, 1, &mut e1);
            return Some(merge_z(e1));
        }
        // Irreducible quadratic `u_2(x) = x^2 + b x + c`: exact 0-walk polynomial CRT lift
        // `D' = D + [P_a - infty] = (u_2(x)*(x - x_a), v_1(x) + alpha*u_2(x))` (deg 3, 0 Cantor ops!):
        for pa in pool.iter().take(16) {
            let xa = pa.x;
            let u2_xa = fp.add(fp.mul(fp.add(xa, b, ops), xa, ops), c, ops);
            if u2_xa == 0 {
                continue;
            }
            let v1_xa = fp.add(fp.mul(target.v[1], xa, ops), target.v[0], ops);
            let alpha = fp.mul(fp.sub(pa.y, v1_xa, ops), fp.inv(u2_xa, ops), ops);
            let div3 = MumfordDiv3 {
                u: [
                    fp.neg(fp.mul(c, xa, ops), ops),
                    fp.sub(c, fp.mul(b, xa, ops), ops),
                    fp.sub(b, xa, ops),
                ],
                v: [
                    fp.add(target.v[0], fp.mul(alpha, c, ops), ops),
                    fp.add(target.v[1], fp.mul(alpha, b, ops), ops),
                    alpha,
                ],
                deg: 3,
            };
            for depth in [0u8, 1, 2] {
                if let Some(mut d3_expr) =
                    nagao_pencil_deg3_to_expr(curve, &div3, pool_map, pool, qt, depth, ops)
                {
                    scale_expr(&pa.expr, -1, &mut d3_expr);
                    return Some(merge_z(d3_expr));
                }
            }
        }
        return None;
    }
    for depth in [0u8, 1, 2] {
        if let Some(expr) = nagao_pencil_deg3_to_expr(curve, target, pool_map, pool, qt, depth, ops)
        {
            return Some(expr);
        }
    }
    // Pure algebraic principal-divisor shift fallback (`0` Cantor group ops!):
    for pa in pool.iter().take(24) {
        for (sy, s_sign) in [(pa.y, 1i64), (fp.neg(pa.y, ops), -1i64)] {
            if let Some(d_prime) = shift_deg3_algebraic_by_point(curve, target, pa.x, sy, ops) {
                for sub_d in [0u8, 1, 2] {
                    if let Some(mut dp_expr) =
                        nagao_pencil_deg3_to_expr(curve, &d_prime, pool_map, pool, qt, sub_d, ops)
                    {
                        // target + s_sign * [pa] + d_prime == 0 => target = -s_sign * [pa] - d_prime:
                        for item in &mut dp_expr {
                            item.1 = -item.1;
                        }
                        scale_expr(&pa.expr, -s_sign, &mut dp_expr);
                        return Some(merge_z(dp_expr));
                    }
                }
            }
        }
    }
    None
}

// ── Unified Round-4 Hyperelliptic Pure-IC Solver Stack ───────────────────────

#[allow(clippy::too_many_arguments)]
pub fn solve_r4_hyperelliptic_stack(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    use_bigray_split_even: bool,
    use_bw_b8: bool,
    use_sge: bool,
) -> (SolveReceipt, R4BlockWiedemannTelemetry) {
    let label = if use_bigray_split_even {
        if use_bw_b8 {
            "R4-L4b-BiGraySplitEven-SGE-BW-b8"
        } else {
            "R4-L3a-BiGraySplitEven-GTTD"
        }
    } else if use_bw_b8 {
        "R4-L4a-OddGray-SGE-BlockWiedemann-b8"
    } else {
        "R4-L3b-OddGray-MarkowitzSGE-Scalar"
    };
    let mut rec = SolveReceipt {
        method: label.to_string(),
        p: curve.p,
        r_supplied: Some(r),
        seed,
        ..Default::default()
    };
    let mut tel = R4BlockWiedemannTelemetry::default();

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut rec.verify_ops)
        || !curve.is_valid_divisor(d2, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid input divisor");
        rec.finalize_totals();
        return (rec, tel);
    }
    if !curve.scalar_mul(d1, r, &mut rec.verify_ops).is_identity() {
        rec.rejected_reason = Some("[r]D_1 != 0");
        rec.finalize_totals();
        return (rec, tel);
    }

    let qt = QuadTable::new_counted(curve.p, &mut rec.setup_ops);
    let (odd_fb, harvest) = if use_bigray_split_even {
        let Ok(efb) = BiGrayEvenFb::build(curve, c_base, &qt, &mut rec.setup_ops) else {
            rec.rejected_reason = Some("split-even build failed");
            rec.finalize_totals();
            return (rec, tel);
        };
        let n_fb = efb.odd_fb.xs.len();
        rec.fb_size = n_fb;
        if (n_fb as f64) >= 0.5 * (r as f64).sqrt() {
            rec.rejected_reason = Some("|B| >= 0.5*sqrt(r)");
            rec.finalize_totals();
            return (rec, tel);
        }
        let target_cycles = n_fb + 16;
        let h = collect_bigray_split_even_relations(
            curve,
            &efb,
            &qt,
            target_cycles,
            &mut rec.split_ops,
        );
        (efb.odd_fb, h)
    } else {
        let fb = OddFb::build(curve, c_base, &qt, &mut rec.setup_ops);
        let n_fb = fb.xs.len();
        rec.fb_size = n_fb;
        if (n_fb as f64) >= 0.5 * (r as f64).sqrt() {
            rec.rejected_reason = Some("|B| >= 0.5*sqrt(r)");
            rec.finalize_totals();
            return (rec, tel);
        }
        let target_cycles = n_fb + 16;
        let h =
            collect_odd_gray_sieve_relations(curve, &fb, &qt, target_cycles, &mut rec.split_ops);
        (fb, h)
    };
    let n_fb = odd_fb.xs.len();
    rec.relations_collected = harvest.rels.len();

    // 1. Build spanning-tree cycle rows over FB (`0..n_fb`) + sparse FB-expression pool for 0-walk descent:
    let (z_rows, lp_tree) = build_z_cycles_and_lp_tree(&harvest.rels, harvest.n_lp_verts);
    let (pool_map, pool) = build_sparse_point_expr_pool(&odd_fb, &harvest, &lp_tree);

    // 2. 100% Zero-Walk Algebraic Nagao-Pencil Target Decomposition (`0` Cantor group ops!):
    let Some(d1_expr) =
        decompose_divisor_zero_walk_to_fb(curve, d1, &pool_map, &pool, &qt, &mut rec.ind_ops)
    else {
        rec.rejected_reason = Some("zero-walk algebraic descent D_1 failed");
        rec.finalize_totals();
        return (rec, tel);
    };
    let Some(d2_expr) =
        decompose_divisor_zero_walk_to_fb(curve, d2, &pool_map, &pool, &qt, &mut rec.ind_ops)
    else {
        rec.rejected_reason = Some("zero-walk algebraic descent D_2 failed");
        rec.finalize_totals();
        return (rec, tel);
    };

    // 3. Assemble spanning-tree cycle relation system over FB (`n_fb` columns, identical across
    //    `R4-L3a`, `R4-L3b`, `R4-L4a`, and `R4-L4b` for strictly apples-to-apples SGE & BW-b8 ablation!):
    let tcol_raw = n_fb as u32;
    let total_raw_cols = n_fb + 1;
    let mut sys_rows: Vec<SparseRow> = Vec::with_capacity(z_rows.len() + 2);
    for zr in &z_rows {
        let mut terms = Vec::with_capacity(zr.len());
        for &(c, v) in zr {
            let vm = i64_mod_r(v, r);
            if vm != 0 {
                terms.push((c, vm));
            }
        }
        if !terms.is_empty() {
            sys_rows.push((terms, 0u128));
        }
    }
    let mut d1_terms = Vec::with_capacity(d1_expr.len());
    for &(c, v) in &d1_expr {
        let vm = i64_mod_r(v, r);
        if vm != 0 {
            d1_terms.push((c, vm));
        }
    }
    if d1_terms.is_empty() {
        rec.rejected_reason = Some("empty D_1 algebraic decomposition");
        rec.finalize_totals();
        return (rec, tel);
    }
    sys_rows.push((d1_terms, 1u128));

    let mut d2_terms = Vec::with_capacity(d2_expr.len() + 1);
    for &(c, v) in &d2_expr {
        let vm = i64_mod_r(v, r);
        if vm != 0 {
            d2_terms.push((c, vm));
        }
    }
    d2_terms.push((tcol_raw, r - 1));
    sys_rows.push((d2_terms, 0u128));

    let (compact_rows, compact_ncols, raw_to_comp) = compact_active_cols(&sys_rows, total_raw_cols);
    let comp_tcol = raw_to_comp[tcol_raw as usize];
    if compact_rows.len() < compact_ncols || compact_ncols == 0 || comp_tcol == u32::MAX {
        rec.rejected_reason = Some("underdetermined relation matrix");
        rec.finalize_totals();
        return (rec, tel);
    }

    // 4. Solve for `d_hat = x[comp_tcol] mod r`:
    let d_hat = if use_bw_b8 {
        let Some((val, bw_tel)) = solve_sge_block_wiedemann_target(
            &compact_rows,
            compact_ncols,
            comp_tcol as usize,
            r,
            seed,
            &mut rec.la_ops,
        ) else {
            rec.rejected_reason = Some("R4-L4 SGE+BW-b8 failed");
            rec.finalize_totals();
            return (rec, tel);
        };
        tel = bw_tel;
        rec.la_stats.active_cols = tel.sge_stats.core_cols;
        rec.la_stats.active_rows = tel.sge_stats.core_rows;
        rec.la_stats.matrix_nnz = tel.sge_stats.core_nnz;
        rec.la_stats.mean_row_weight =
            (tel.sge_stats.core_nnz as f64) / (tel.sge_stats.core_rows.max(1) as f64);
        val
    } else if use_sge {
        let Some((val, sge_st)) = solve_sge_scalar_wiedemann_target(
            &compact_rows,
            compact_ncols,
            comp_tcol as usize,
            r,
            seed,
            &mut rec.la_ops,
        ) else {
            rec.rejected_reason = Some("R4-L3b SGE+Scalar failed");
            rec.finalize_totals();
            return (rec, tel);
        };
        tel.sge_stats = sge_st;
        tel.block_width = 1;
        tel.seq_spmv_passes = 4 * sge_st.core_cols;
        rec.la_stats.active_cols = sge_st.core_cols;
        rec.la_stats.active_rows = sge_st.core_rows;
        rec.la_stats.matrix_nnz = sge_st.core_nnz;
        rec.la_stats.mean_row_weight = (sge_st.core_nnz as f64) / (sge_st.core_rows.max(1) as f64);
        val
    } else {
        // R4-L3a-BiGraySplitEven-GTTD: pure 1-core leaf peeling + Frozen-R3 `solve_wiedemann_target`!
        let (peeled_rows, peeled_ncols, peeled_tcol) =
            peel_1core(&compact_rows, compact_ncols, comp_tcol, &mut rec.la_ops);
        rec.la_stats.active_cols = peeled_ncols;
        rec.la_stats.active_rows = peeled_rows.len();
        rec.la_stats.matrix_nnz = peeled_rows.iter().map(|(t, _)| t.len()).sum();
        rec.la_stats.mean_row_weight =
            (rec.la_stats.matrix_nnz as f64) / (rec.la_stats.active_rows.max(1) as f64);
        let mut rng = Rng64::new(seed ^ 0x3A11_7709);
        let Some(val) = solve_wiedemann_target(
            &peeled_rows,
            peeled_ncols,
            peeled_tcol,
            r,
            &mut rng,
            &mut rec.la_ops,
        ) else {
            rec.rejected_reason = Some("R4-L3a GTTD scalar Wiedemann failed");
            rec.finalize_totals();
            return (rec, tel);
        };
        val
    };

    rec.recovered_d = Some(d_hat);
    rec.verified = curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2;
    if !rec.verified {
        rec.rejected_reason = Some("[d_hat]D_1 != D_2");
    }
    let _ = (solve_relation_system, LaVariant::SpanningTreeGttd);
    rec.finalize_totals();
    (rec, tel)
}

fn compact_active_cols(rows: &[SparseRow], ncols: usize) -> (Vec<SparseRow>, usize, Vec<u32>) {
    let mut used = vec![false; ncols];
    for (terms, _) in rows {
        for &(c, _) in terms {
            if (c as usize) < ncols {
                used[c as usize] = true;
            }
        }
    }
    let mut orig_to_comp = vec![u32::MAX; ncols];
    let mut comp_n = 0u32;
    for c in 0..ncols {
        if used[c] {
            orig_to_comp[c] = comp_n;
            comp_n += 1;
        }
    }
    let out_rows = rows
        .iter()
        .map(|(terms, rhs)| {
            let mapped = terms
                .iter()
                .map(|&(c, v)| (orig_to_comp[c as usize], v))
                .collect();
            (mapped, *rhs)
        })
        .collect();
    (out_rows, comp_n as usize, orig_to_comp)
}

// ── Lead R4-L4c: Unimodular-SGE Order-Free (`r = None`) Multi-Target K in {1,4,16,32} ──

#[derive(Clone, Debug)]
pub struct R4OrderFreeMultiTargetReceipt {
    pub base: MultiTargetOrderFreeReceipt,
    pub z_sge_stats: SgeStats,
    pub bw_block_width: usize,
    pub mod_reds_delayed: u64,
    pub mod_reds_naive_equiv: u64,
}

fn certify_exact_order_from_multiple(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    mut cand: u128,
    ops: &mut OpCount,
) -> Option<u128> {
    if cand < 5 || !curve.scalar_mul(d1, cand, ops).is_identity() {
        return None;
    }
    // Strip any prime factors up to 2,000,000 from `cand` until exact order of `d1`:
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
    for pf in factors {
        while cand.is_multiple_of(pf) && curve.scalar_mul(d1, cand / pf, ops).is_identity() {
            cand /= pf;
        }
    }
    if cand >= 5 && curve.scalar_mul(d1, cand, ops).is_identity() {
        Some(cand)
    } else {
        None
    }
}

/// Lead R4-L4c: Order-Free (`r = None`) Multi-Target HECDLP (`K in {1, 4, 16, 32}`) with:
/// 1. Pure algebraic Gray-code relation harvest (`0` group walks);
/// 2. **Unimodular `+-1` Markowitz SGE over `Z`** ONCE before the 60-bit CRT prime loop;
/// 3. Multi-prime 60-bit CRT Wiedemann recovering exact `ord(D_1)`;
/// 4. ONE Delayed-Reduction `b = 8` / `b = 4` Block Wiedemann solve + exact reverse backsub;
/// 5. **100% Zero-Walk Algebraic Target Descent** for ALL `K` targets `[d_k] D_1 == Q_k`!
pub fn solve_r4_order_free_multi_target(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    targets: &[MumfordDiv3],
    seed: u64,
    c_base: f64,
) -> R4OrderFreeMultiTargetReceipt {
    let k_targets = targets.len();
    let mut base = MultiTargetOrderFreeReceipt {
        p: curve.p,
        num_targets: k_targets,
        recovered_ds: vec![0u128; k_targets],
        ..Default::default()
    };
    let mut z_sge_stats = SgeStats::default();
    let mut bw_block_width = 4usize;
    let mut mod_reds_delayed = 0u64;
    let mut mod_reds_naive_equiv = 0u64;

    if d1.is_identity() || !curve.is_valid_divisor(d1, &mut base.verify_ops) {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    }

    let qt = QuadTable::new_counted(curve.p, &mut base.setup_ops);
    let fb = OddFb::build(curve, c_base, &qt, &mut base.setup_ops);
    let n_fb = fb.xs.len();
    base.fb_size = n_fb;

    // 1. Collect pure algebraic relations:
    let target_cycles = n_fb + 28 + n_fb / 3;
    let harvest =
        collect_odd_gray_sieve_relations(curve, &fb, &qt, target_cycles, &mut base.rel_ops);
    base.relations_collected = harvest.rels.len();
    let (z_rows_raw, lp_tree) = build_z_cycles_and_lp_tree(&harvest.rels, harvest.n_lp_verts);
    if z_rows_raw.len() < n_fb {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    }

    // 2. Compact active FB columns and run Unimodular (`+-1`) Markowitz SGE over Z ONCE!
    let mut z_col_deg = vec![0usize; n_fb];
    for row in &z_rows_raw {
        for &(c, _) in row {
            if (c as usize) < n_fb {
                z_col_deg[c as usize] += 1;
            }
        }
    }
    let mut orig_to_zact = vec![u32::MAX; n_fb];
    let mut zact_to_orig: Vec<usize> = Vec::with_capacity(n_fb);
    for (c, &d) in z_col_deg.iter().enumerate() {
        if d > 0 {
            orig_to_zact[c] = zact_to_orig.len() as u32;
            zact_to_orig.push(c);
        }
    }
    let n_zact = zact_to_orig.len();
    if n_zact < 4 || z_rows_raw.len() < n_zact {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    }
    let z_rows_act: Vec<Vec<(u32, i64)>> = z_rows_raw
        .iter()
        .map(|row| {
            row.iter()
                .map(|&(c, v)| (orig_to_zact[c as usize], v))
                .collect()
        })
        .collect();
    let pinned_col = (0..n_zact)
        .max_by_key(|&ac| z_col_deg[zact_to_orig[ac]])
        .unwrap_or(0) as u32;
    let z_comp = sge_compress_over_z(&z_rows_act, n_zact, &[pinned_col], 3, 4);
    z_sge_stats = z_comp.stats;

    // 3. Multi-prime 60-bit CRT Wiedemann on the Z-SGE compressed core -> exact ord(D_1)!
    let mut crt_primes: Vec<u64> = Vec::with_capacity(14);
    let mut cand_q = (1u64 << 60) - 93;
    while crt_primes.len() < 14 {
        if crate::field::is_prime_u128(cand_q as u128) {
            crt_primes.push(cand_q);
        }
        cand_q -= 2;
    }

    let hw_upper = ((curve.p as f64).sqrt() + 1.0).powi(6).ceil() as u128 + 16;
    let mut mult_gcd_big = BigUint::zero();
    let mut recovered_r: Option<u128> = None;
    let target_core = z_comp
        .core_to_orig
        .iter()
        .position(|&c| c == pinned_col)
        .unwrap_or(0);

    'fold_loop: for fold_try in 0..4u64 {
        let fold_seed = seed ^ 0x4F0E_3201 ^ fold_try.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mut crt_accs: Vec<CrtAccumulator> = Vec::new();
        let mut prev_lcm_big: Option<BigUint> = None;
        let mut used_this_fold = 0usize;

        for (p_idx, &q_prime) in crt_primes.iter().enumerate() {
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
                seed.wrapping_add((p_idx as u64) * 97 + fold_try * 613),
                &mut base.crt_order_ops,
            ) else {
                if p_idx == 0 {
                    break;
                }
                continue;
            };
            base.crt_primes_used += 1;
            used_this_fold += 1;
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

            if used_this_fold >= 2 {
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
                if !ok || lcm_big.bit_len() < 3 {
                    continue;
                }
                let stabilized = prev_lcm_big.as_ref() == Some(&lcm_big);
                prev_lcm_big = Some(lcm_big.clone());
                if !stabilized && lcm_big.to_u128_checked().is_none() {
                    continue;
                }
                let cand_big = if mult_gcd_big.is_zero() {
                    lcm_big
                } else {
                    BigUint::gcd(mult_gcd_big.clone(), lcm_big)
                };
                let Some(cand_in) = cand_big.to_u128_checked() else {
                    if stabilized {
                        mult_gcd_big = cand_big;
                        break;
                    }
                    continue;
                };
                if cand_in > 1 {
                    if let Some(ord) = certify_exact_order_from_multiple(
                        curve,
                        d1,
                        cand_in,
                        &mut base.crt_order_ops,
                    ) {
                        mult_gcd_big = BigUint {
                            limbs: if ord > (u64::MAX as u128) {
                                vec![ord as u64, (ord >> 64) as u64]
                            } else {
                                vec![ord as u64]
                            },
                        };
                        if ord <= hw_upper {
                            recovered_r = Some(ord);
                            break 'fold_loop;
                        }
                        break;
                    }
                }
            }
        }
    }

    let Some(r) = recovered_r else {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    };
    base.r_recovered = Some(r);

    // 4. ONE Delayed-Reduction `b = 8` / `b = 4` Block Wiedemann solve on the Z-SGE core!
    let (mod_r_rows, n_red, red_to_orig) = z_core_to_mod_r(&z_comp, pinned_col, r);
    let Some((x_red, bw_tel)) = solve_sge_block_wiedemann_full(
        &mod_r_rows,
        n_red,
        r,
        seed ^ 0xBEEF,
        &mut base.kernel_bw_ops,
    ) else {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    };
    bw_block_width = bw_tel.block_width;
    base.bw_stats.total_seq_spmv_passes = bw_tel.seq_spmv_passes;
    base.bw_stats.scalar_equiv_spmv_passes = 2 * n_fb;
    base.bw_stats.block_width = bw_tel.block_width;
    mod_reds_delayed = bw_tel.mod_reds_delayed;
    mod_reds_naive_equiv = bw_tel.mod_reds_naive_equiv;

    let ell_zact = sge_z_backsubstitute_mod_r(
        &z_comp,
        &red_to_orig,
        &x_red,
        pinned_col,
        r,
        &mut base.kernel_bw_ops,
    );
    let mut ell_fb = vec![0u128; n_fb];
    let mut fb_resolved = vec![false; n_fb];
    for (ac, &orig_c) in zact_to_orig.iter().enumerate() {
        ell_fb[orig_c] = ell_zact[ac];
        fb_resolved[orig_c] = true;
    }

    // 5. Build `FB union {resolved LPs}` lookup map and descend `D_1` + ALL `K` targets with ZERO walks!
    let known_map = build_known_point_log_map(
        &fb,
        &harvest,
        &lp_tree,
        &ell_fb,
        &fb_resolved,
        r,
        &mut base.kernel_bw_ops,
    );
    let mut known_list: Vec<(u64, u64, u128)> =
        known_map.iter().map(|(&x, &(y, lg))| (x, y, lg)).collect();
    known_list.sort_unstable_by_key(|&(x, _, _)| x);

    let Some(log_d1) = target_descent_zero_walk_odd(
        curve,
        d1,
        &known_map,
        &known_list,
        &qt,
        r,
        &mut base.descent_ops,
    ) else {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    };
    if log_d1 == 0 {
        return R4OrderFreeMultiTargetReceipt {
            base,
            z_sge_stats,
            bw_block_width,
            mod_reds_delayed,
            mod_reds_naive_equiv,
        };
    }
    base.descent_ops.finv += 1;
    let inv_log_d1 = inv_mod_u128(log_d1, r);

    for (ti, qk) in targets.iter().enumerate() {
        if !curve.is_valid_divisor(qk, &mut base.verify_ops) {
            continue;
        }
        let Some(log_qk) = target_descent_zero_walk_odd(
            curve,
            qk,
            &known_map,
            &known_list,
            &qt,
            r,
            &mut base.descent_ops,
        ) else {
            continue;
        };
        base.descent_ops.fmul += 1;
        let d_hat = mul_mod_u128(log_qk, inv_log_d1, r);
        base.recovered_ds[ti] = d_hat;
        if curve.scalar_mul(d1, d_hat, &mut base.verify_ops) == *qk {
            base.targets_verified += 1;
        }
    }

    base.total_ops = base.setup_ops
        + base.rel_ops
        + base.crt_order_ops
        + base.kernel_bw_ops
        + base.descent_ops
        + base.verify_ops;

    R4OrderFreeMultiTargetReceipt {
        base,
        z_sge_stats,
        bw_block_width,
        mod_reds_delayed,
        mod_reds_naive_equiv,
    }
}
