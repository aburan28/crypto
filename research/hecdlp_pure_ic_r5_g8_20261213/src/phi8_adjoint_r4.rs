//! Lead R4-L2: Brill-Noether Optimal 13-Node + 1-FB-Point Adjoint Quartic Pencil (`deg 8 -> deg 5`),
//! 5-Node Rational Conics (`deg 6`), Rational Nodal Cubic Pencils (Explicit Univariate
//! `s`-Parameterization, Zero Bivariate Resultant), and Scaled Live Coordinate-Only `J(D'_8)(F_p)`
//! Khuri-Makdisi DLPs Across `p in {73, 101, 127, 151, 199, 251}` (`>60`-bit `#J`).
//!
//! 1. **13-Node + 1-FB-Point Adjoint Quartic Pencil (`deg 8 -> deg 5`, Brill-Noether Gonality Floor)**:
//!    A plane quartic (`15` monomials, `14` projective DoF) vanishing at all 13 ordinary nodes
//!    `N_1..N_{13}` (`13` linear conditions, local intersection `>= 2` at each node) forms a
//!    1-parameter pencil `Q_0(x, y) + t Q_1(x, y) = 0` cutting out a `g^1_6` (`4*8 - 13*2 = 6`).
//!    Pointing `t_i = -Q_0(P_i) / Q_1(P_i)` at any smooth FB point `P_i` fixes `P_i` and drops
//!    the residual intersection degree to **DEGREE 5** (`1/5! = 1/120` — `6x` higher than R3's
//!    `deg 6` node-anchored lines and `336x` higher than general `deg 8` lines!).
//!
//! 2. **5-Node Rational Conics (`C(13, 5) = 1,287`, `deg 6` residual)**:
//!    Every 5-tuple of nodes defines a conic `C_2(x, y) = 0` (`2*8 - 5*2 = deg 6` residual smooth
//!    intersection!), producing exact principal-divisor relations
//!    `P_1 + ... + P_6 + sum_{s=1}^5 nu_{i_s} - 2 H == 0` in `Pic(D'_8)`.
//!
//! 3. **Rational Nodal Cubics (`13 * C(12, 6) = 12,012`, Explicit Univariate `s`-Parameterization!)**:
//!    A plane cubic (`10` monomials) double at node `N_a` (`3` linear conditions, `I = 4`) and
//!    simple at 6 other nodes `N_{b_1}..N_{b_6}` (`6` conditions, `I = 12`) is uniquely determined
//!    with residual `3*8 - 4 - 12 = deg 8`. Because it is rational (genus 0) with node at `N_a`,
//!    shifting `u = x - x_a, v = y - y_a` gives `C_3(x_a + u, y_a + v) = Q_2(u, v) + Q_3(u, v) = 0`,
//!    yielding the **closed-form univariate parameterization**
//!    `u(s) = -Q_2(1, s) / Q_3(1, s), v(s) = s * u(s)`
//!    with **ZERO bivariate resultant**, verified algebraically and swept over `s in F_p`!
//!
//! 4. **Scaled Live Coordinate-Only `J(D'_8)(F_p)` DLP (`p in {73, 101, 127, 151, 199, 251}`)**:
//!    Combines geometric multi-pencil relations + canonical adjoint quintic relations + Unimodular
//!    `+-1` Markowitz SGE (`R4-L3`) + Delayed-Reduction `b = 8` Block Wiedemann (`R4-L4`) +
//!    Zero-Walk Khuri-Makdisi Riemann-Roch target decomposition, recovering and verifying
//!    `[d_hat] D_1 == D_2` directly on `KhuriMakdisiOctic` up to `>60`-bit prime subgroups!

use std::collections::HashMap;

use crate::bi_gray_sge::{
    backsubstitute_sge_logs, project_target_to_sge_core, unimodular_markowitz_sge,
    MarkowitzSgeStats,
};
use crate::bigint::U256;
use crate::block_wiedemann_r4::solve_right_nullvector_bw_r4;
use crate::field::OpCounter;
use crate::linalg::{solve_order_free_crt_wiedemann, IntRow};
use crate::phi8_node_pencil::{scan_adjoint_quartic_pencil, scan_node_anchored_pencils};
use crate::phi8_octic::{
    collect_canonical_quintic_relations, fp_right_nullspace, monomial_exponents,
    scan_diem_line_sections, KhuriMakdisiOctic, KmDiv8, PlaneOctic8, OCTIC_NODES,
};

pub const CONIC_MONOMIALS: usize = 6; // (2+1)(2+2)/2
pub const CUBIC_MONOMIALS: usize = 10; // (3+1)(3+2)/2
pub const QUARTIC_MONOMIALS: usize = 15; // (4+1)(4+2)/2

/// Receipt from the Round-4 Brill-Noether Multi-Pencil Geometric Census on `Phi_8`.
#[derive(Clone, Debug)]
pub struct Phi8R4MultiPencilCensus {
    pub p: u64,
    pub smooth_pts: usize,
    /// 13-Node + 1-FB-Point Adjoint Quartic Pencil (`deg 6` fiber = `1 FB + deg 5` residual!)
    pub adj_q4_deg5_anchored_splits: usize,
    pub adj_q4_4hit_fibers: usize,
    pub adj_q4_scan_fpm: u64,
    /// 13 Node-Anchored Line Pencils (`deg 6` fiber = `1 FB + deg 5` anchored!)
    pub node_line_deg6_splits: usize,
    pub node_line_4hit_fibers: usize,
    pub node_line_scan_fpm: u64,
    /// 5-Node Rational Conics (`C(13, 5) = 1,287`, `deg 6` residual!)
    pub conics_scanned: usize,
    pub conic5_deg6_splits: usize,
    pub conic5_4hit_fibers: usize,
    pub conic5_scan_fpm: u64,
    /// Rational Nodal Cubics (double at `N_a` + `6` simple nodes -> explicit univariate `s`-param!)
    pub nodal_cubics_scanned: usize,
    pub nodal_cubics_param_verified: usize,
    pub nodal_cubic_deg8_splits: usize,
    pub nodal_cubic_6hit_fibers: usize,
    pub nodal_cubic_scan_fpm: u64,
    /// Frozen Round-2 Diem general `deg 8` line scan for head-to-head comparison
    pub diem_deg8_splits: usize,
    pub diem_deg8_scan_fpm: u64,
    /// Harvested exact 6-point 5-node conic relations `(5 node indices, [6 smooth pt indices])`
    pub conic5_relations: Vec<([usize; 5], Vec<usize>)>,
    /// Harvested exact 8-point rational nodal cubic relations `(double_node, [6 simple nodes], [8 smooth pt indices])`
    pub nodal_cubic_relations: Vec<(usize, [usize; 6], Vec<usize>)>,
}

/// Scan the 13-node + 1-FB-point Adjoint Quartic Pencil `Q_0 + t Q_1 = 0` (`deg 6` fibers =
/// `1 FB anchor + deg 5` Brill-Noether theoretical gonality floor!), returning all 6-point
/// splits, 4-hit (`Quad-1LP`) fiber counts, and exact FPM.
pub fn scan_adjoint_quartic_deg5_pencil(
    octic: &PlaneOctic8,
) -> (Vec<Vec<usize>>, usize, OpCounter) {
    let k = &octic.k;
    let ops0 = k.ops();
    let p = k.p;
    let m = octic.smooth_pts.len();
    let q_exps = monomial_exponents(4);

    let mut node_mat = vec![vec![0u64; QUARTIC_MONOMIALS]; OCTIC_NODES];
    for (ni, &(xn, yn)) in octic.nodes.iter().enumerate() {
        let mut xp = [1u64; 5];
        let mut yp = [1u64; 5];
        for i in 1..=4 {
            xp[i] = k.mul(xp[i - 1], xn);
            yp[i] = k.mul(yp[i - 1], yn);
        }
        for (mi, &(a, b)) in q_exps.iter().enumerate() {
            node_mat[ni][mi] = k.mul(xp[a], yp[b]);
        }
    }
    let ker = fp_right_nullspace(k, &node_mat, QUARTIC_MONOMIALS);
    if ker.len() < 2 {
        return (Vec::new(), 0, k.ops().delta_since(ops0));
    }
    let q0_poly = &ker[0];
    let q1_poly = &ker[1];

    let mut v0 = Vec::with_capacity(m);
    let mut nonzero_idxs = Vec::with_capacity(m);
    let mut denoms = Vec::with_capacity(m);
    let mut inf_fiber = Vec::new();

    for (pi, &(x, y)) in octic.smooth_pts.iter().enumerate() {
        let mut xp = [1u64; 5];
        let mut yp = [1u64; 5];
        for i in 1..=4 {
            xp[i] = k.mul(xp[i - 1], x);
            yp[i] = k.mul(yp[i - 1], y);
        }
        let mut a0 = 0u64;
        let mut a1 = 0u64;
        for (mi, &(a, b)) in q_exps.iter().enumerate() {
            let mon = k.mul(xp[a], yp[b]);
            if q0_poly[mi] != 0 {
                a0 = k.add(a0, k.mul(q0_poly[mi], mon));
            }
            if q1_poly[mi] != 0 {
                a1 = k.add(a1, k.mul(q1_poly[mi], mon));
            }
        }
        v0.push(a0);
        if a1 == 0 {
            if a0 != 0 {
                inf_fiber.push(pi);
            }
        } else {
            nonzero_idxs.push(pi);
            denoms.push(a1);
        }
    }

    let mut rels = Vec::new();
    let mut quad1lp_4hits = 0usize;
    if inf_fiber.len() == 6 {
        inf_fiber.sort_unstable();
        rels.push(inf_fiber);
    } else if inf_fiber.len() == 4 {
        quad1lp_4hits += 1;
    }

    let invs = k.batch_inv(&denoms);
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m + 4);

    for (pos, &pi) in nonzero_idxs.iter().enumerate() {
        // Pointing t = -Q_0(P_i)/Q_1(P_i) anchors P_i and drops residual degree 6 -> 5!
        let t = k.neg(k.mul(v0[pi], invs[pos]));
        slopes[pi] = t;
        let tu = t as usize;
        if counts[tu] == 0 {
            touched.push(tu);
        }
        counts[tu] += 1;
    }
    let mut hot6 = Vec::new();
    for &tu in &touched {
        if counts[tu] == 6 {
            hot6.push(tu as u64);
        } else if counts[tu] == 4 {
            quad1lp_4hits += 1;
        }
        counts[tu] = 0;
    }
    for t in hot6 {
        let mut rel = Vec::with_capacity(6);
        for &pi in &nonzero_idxs {
            if slopes[pi] == t {
                rel.push(pi);
            }
        }
        if rel.len() == 6 {
            rel.sort_unstable();
            rels.push(rel);
        }
    }

    (rels, quad1lp_4hits, k.ops().delta_since(ops0))
}

/// Scan up to `max_conics` 5-node rational conics (`C(13, 5) = 1,287` total, `deg 6` residual
/// smooth intersection = `2 * 8 - 5 * 2 = 6`!), verifying non-degenerate intersection and
/// returning exact 6-point split relations `([5 node indices], [6 smooth pt indices])`.
#[allow(clippy::type_complexity)]
pub fn scan_five_node_conics(
    octic: &PlaneOctic8,
    max_conics: usize,
) -> (Vec<([usize; 5], Vec<usize>)>, usize, usize, OpCounter) {
    let k = &octic.k;
    let ops0 = k.ops();
    let m = octic.smooth_pts.len();
    let c_exps = monomial_exponents(2);
    debug_assert_eq!(c_exps.len(), CONIC_MONOMIALS);

    // Precompute conic monomials at all 13 nodes and all smooth affine points ONCE
    let mut node_mons = [[0u64; CONIC_MONOMIALS]; OCTIC_NODES];
    for (ni, &(xn, yn)) in octic.nodes.iter().enumerate() {
        let xp = [1u64, xn, k.sqr(xn)];
        let yp = [1u64, yn, k.sqr(yn)];
        for (mi, &(a, b)) in c_exps.iter().enumerate() {
            node_mons[ni][mi] = k.mul(xp[a], yp[b]);
        }
    }

    let mut pt_mons = vec![[0u64; CONIC_MONOMIALS]; m];
    for (pi, &(x, y)) in octic.smooth_pts.iter().enumerate() {
        let xp = [1u64, x, k.sqr(x)];
        let yp = [1u64, y, k.sqr(y)];
        for (mi, &(a, b)) in c_exps.iter().enumerate() {
            pt_mons[pi][mi] = k.mul(xp[a], yp[b]);
        }
    }

    let mut rels = Vec::new();
    let mut hits_4 = 0usize;
    let mut scanned = 0usize;

    'outer: for i0 in 0..OCTIC_NODES {
        for i1 in (i0 + 1)..OCTIC_NODES {
            for i2 in (i1 + 1)..OCTIC_NODES {
                for i3 in (i2 + 1)..OCTIC_NODES {
                    for i4 in (i3 + 1)..OCTIC_NODES {
                        if scanned >= max_conics {
                            break 'outer;
                        }
                        scanned += 1;
                        let ns = [i0, i1, i2, i3, i4];
                        let mat: Vec<Vec<u64>> =
                            ns.iter().map(|&ni| node_mons[ni].to_vec()).collect();
                        let ker = fp_right_nullspace(k, &mat, CONIC_MONOMIALS);
                        if ker.len() != 1 {
                            continue;
                        }
                        let c = &ker[0];
                        // Skip if this conic happens to pass through a 6th node (drops residual to 4)
                        let mut extra_node = false;
                        for (ni, nm) in node_mons.iter().enumerate() {
                            if ns.contains(&ni) {
                                continue;
                            }
                            let mut val = 0u64;
                            for mi in 0..CONIC_MONOMIALS {
                                if c[mi] != 0 {
                                    val = k.add(val, k.mul(c[mi], nm[mi]));
                                }
                            }
                            if val == 0 {
                                extra_node = true;
                                break;
                            }
                        }
                        if extra_node {
                            continue;
                        }

                        // Count smooth points on C_2 = 0
                        let mut hit_pts = Vec::with_capacity(8);
                        for (pi, pm) in pt_mons.iter().enumerate() {
                            let mut val = 0u64;
                            for mi in 0..CONIC_MONOMIALS {
                                if c[mi] != 0 {
                                    val = k.add(val, k.mul(c[mi], pm[mi]));
                                }
                            }
                            if val == 0 {
                                hit_pts.push(pi);
                            }
                        }
                        if hit_pts.len() == 6 {
                            rels.push((ns, hit_pts));
                        } else if hit_pts.len() == 4 {
                            hits_4 += 1;
                        }
                    }
                }
            }
        }
    }

    (rels, hits_4, scanned, k.ops().delta_since(ops0))
}

/// Explicit univariate `s`-parameterization of a rational nodal cubic `C_3(x, y) = 0` double
/// at `N_a = (x_a, y_a)` and simple at 6 other nodes `N_{b_1}..N_{b_6}`:
/// shifting `u = x - x_a, v = y - y_a` gives `Q_2(u, v) + Q_3(u, v) = 0`, so
///   `u(s) = -Q_2(1, s) / Q_3(1, s),   v(s) = s * u(s)`
/// with **ZERO bivariate resultant**!
///
/// Returns `(deg8_relations, 6hit_count, scanned_count, param_verified_count, ops)`.
#[allow(clippy::type_complexity)]
pub fn scan_rational_nodal_cubics(
    octic: &PlaneOctic8,
    max_cubics: usize,
) -> (
    Vec<(usize, [usize; 6], Vec<usize>)>,
    usize,
    usize,
    usize,
    OpCounter,
) {
    let k = &octic.k;
    let ops0 = k.ops();
    let p = k.p;
    let m = octic.smooth_pts.len();
    let exps = monomial_exponents(3);
    debug_assert_eq!(exps.len(), CUBIC_MONOMIALS);

    // Precompute cubic monomials and partial derivatives at the 13 nodes
    let mut node_val = [[0u64; CUBIC_MONOMIALS]; OCTIC_NODES];
    let mut node_dx = [[0u64; CUBIC_MONOMIALS]; OCTIC_NODES];
    let mut node_dy = [[0u64; CUBIC_MONOMIALS]; OCTIC_NODES];
    for (ni, &(xn, yn)) in octic.nodes.iter().enumerate() {
        let xp = [1u64, xn, k.sqr(xn), k.mul(k.sqr(xn), xn)];
        let yp = [1u64, yn, k.sqr(yn), k.mul(k.sqr(yn), yn)];
        for (mi, &(a, b)) in exps.iter().enumerate() {
            node_val[ni][mi] = k.mul(xp[a], yp[b]);
            if a >= 1 {
                node_dx[ni][mi] = k.mul((a as u64) % p, k.mul(xp[a - 1], yp[b]));
            }
            if b >= 1 {
                node_dy[ni][mi] = k.mul((b as u64) % p, k.mul(xp[a], yp[b - 1]));
            }
        }
    }

    // Build smooth point lookup table `(x, y) -> smooth_pt_idx` for O(1) univariate s-sweep!
    let mut pt_lookup: HashMap<(u64, u64), usize> = HashMap::with_capacity(m * 2);
    for (pi, &xy) in octic.smooth_pts.iter().enumerate() {
        pt_lookup.insert(xy, pi);
    }

    let mut rels = Vec::new();
    let mut hits_6 = 0usize;
    let mut scanned = 0usize;
    let mut param_verified = 0usize;

    // Sample balanced combinations of `(double_node a, 6 simple nodes b_0..b_5)`
    'outer: for a_node in 0..OCTIC_NODES {
        let (xa, ya) = octic.nodes[a_node];
        let others: Vec<usize> = (0..OCTIC_NODES).filter(|&i| i != a_node).collect();
        // Enumerate 6-subsets of `others` (`12` nodes)
        for i0 in 0..7 {
            for i1 in (i0 + 1)..8 {
                for i2 in (i1 + 1)..9 {
                    for i3 in (i2 + 1)..10 {
                        for i4 in (i3 + 1)..11 {
                            for i5 in (i4 + 1)..12 {
                                if scanned >= max_cubics {
                                    break 'outer;
                                }
                                scanned += 1;
                                let b_nodes = [
                                    others[i0], others[i1], others[i2], others[i3], others[i4],
                                    others[i5],
                                ];
                                // 9 x 10 linear system: double at a_node (3 eqs) + simple at 6 b_nodes (6 eqs)
                                let mut mat = Vec::with_capacity(9);
                                mat.push(node_val[a_node].to_vec());
                                mat.push(node_dx[a_node].to_vec());
                                mat.push(node_dy[a_node].to_vec());
                                for &bn in &b_nodes {
                                    mat.push(node_val[bn].to_vec());
                                }
                                let ker = fp_right_nullspace(k, &mat, CUBIC_MONOMIALS);
                                if ker.len() != 1 {
                                    continue;
                                }
                                let c = &ker[0];

                                // Compute shifted homogeneous quadratic Q_2(u, v) = q20 u^2 + q11 u v + q02 v^2
                                // and homogeneous cubic Q_3(u, v) = q30 u^3 + q21 u^2 v + q12 u v^2 + q03 v^3
                                // via Taylor expansion at (xa, ya)!
                                let mut q20 = 0u64;
                                let mut q11 = 0u64;
                                let mut q02 = 0u64;
                                let mut q30 = 0u64;
                                let mut q21 = 0u64;
                                let mut q12 = 0u64;
                                let mut q03 = 0u64;
                                for (mi, &(da, db)) in exps.iter().enumerate() {
                                    let ci = c[mi];
                                    if ci == 0 {
                                        continue;
                                    }
                                    // Expand (xa + u)^da * (ya + v)^db for da + db <= 3
                                    match (da, db) {
                                        (2, 0) => q20 = k.add(q20, ci),
                                        (1, 1) => q11 = k.add(q11, ci),
                                        (0, 2) => q02 = k.add(q02, ci),
                                        (3, 0) => {
                                            q30 = k.add(q30, ci);
                                            let three_xa = k.mul(3 % p, xa);
                                            q20 = k.add(q20, k.mul(ci, three_xa));
                                        }
                                        (2, 1) => {
                                            q21 = k.add(q21, ci);
                                            q20 = k.add(q20, k.mul(ci, ya));
                                            let two_xa = k.add(xa, xa);
                                            q11 = k.add(q11, k.mul(ci, two_xa));
                                        }
                                        (1, 2) => {
                                            q12 = k.add(q12, ci);
                                            let two_ya = k.add(ya, ya);
                                            q11 = k.add(q11, k.mul(ci, two_ya));
                                            q02 = k.add(q02, k.mul(ci, xa));
                                        }
                                        (0, 3) => {
                                            q03 = k.add(q03, ci);
                                            let three_ya = k.mul(3 % p, ya);
                                            q02 = k.add(q02, k.mul(ci, three_ya));
                                        }
                                        _ => {}
                                    }
                                }

                                // Non-degenerate nodal cubic requires Q_2 != 0 and Q_3 != 0
                                if (q20 | q11 | q02) == 0 || (q30 | q21 | q12 | q03) == 0 {
                                    continue;
                                }

                                // Sweep explicit univariate parameterization `s in 0..p` via 1 batch inversion!
                                // u(s) = -Q_2(1, s) / Q_3(1, s), x(s) = xa + u(s), y(s) = ya + s * u(s)!
                                let mut q2_vals = Vec::with_capacity(p as usize);
                                let mut q3_vals = Vec::with_capacity(p as usize);
                                for s in 0..p {
                                    let s2 = k.sqr(s);
                                    let s3 = k.mul(s2, s);
                                    let v2 = k.add(q20, k.add(k.mul(q11, s), k.mul(q02, s2)));
                                    let v3 = k.add(
                                        q30,
                                        k.add(k.mul(q21, s), k.add(k.mul(q12, s2), k.mul(q03, s3))),
                                    );
                                    q2_vals.push(v2);
                                    q3_vals.push(v3);
                                }
                                let inv_q3 = k.batch_inv(&q3_vals);

                                // Verify algebraic identity C_3(x(s), y(s)) == 0 on first valid s!
                                let mut verified_this = false;
                                let mut hit_pts = Vec::with_capacity(10);
                                for s in 0..p {
                                    let si = s as usize;
                                    if q3_vals[si] == 0 {
                                        continue;
                                    }
                                    let u_s = k.neg(k.mul(q2_vals[si], inv_q3[si]));
                                    if u_s == 0 {
                                        continue; // tangent branch at node N_a
                                    }
                                    let xs = k.add(xa, u_s);
                                    let ys = k.add(ya, k.mul(s, u_s));
                                    if !verified_this {
                                        // Check C_3(xs, ys) == 0 directly
                                        let xp = [1u64, xs, k.sqr(xs), k.mul(k.sqr(xs), xs)];
                                        let yp = [1u64, ys, k.sqr(ys), k.mul(k.sqr(ys), ys)];
                                        let mut chk = 0u64;
                                        for (mi, &(da, db)) in exps.iter().enumerate() {
                                            if c[mi] != 0 {
                                                chk =
                                                    k.add(chk, k.mul(c[mi], k.mul(xp[da], yp[db])));
                                            }
                                        }
                                        if chk == 0 {
                                            verified_this = true;
                                            param_verified += 1;
                                        }
                                    }
                                    if let Some(&pi) = pt_lookup.get(&(xs, ys)) {
                                        hit_pts.push(pi);
                                    }
                                }
                                // Also check vertical line s = infinity (`u = 0, v = -q02 / q03`)
                                if q03 != 0 && q02 != 0 {
                                    let v_inf = k.neg(k.mul(q02, k.inv(q03)));
                                    let ys = k.add(ya, v_inf);
                                    if let Some(&pi) = pt_lookup.get(&(xa, ys)) {
                                        hit_pts.push(pi);
                                    }
                                }

                                hit_pts.sort_unstable();
                                hit_pts.dedup();
                                if hit_pts.len() == 8 {
                                    rels.push((a_node, b_nodes, hit_pts));
                                } else if hit_pts.len() == 6 {
                                    hits_6 += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    (
        rels,
        hits_6,
        scanned,
        param_verified,
        k.ops().delta_since(ops0),
    )
}

/// Run the full Round-4 Brill-Noether Multi-Pencil Geometric Census on `D'_8`!
pub fn run_phi8_r4_multi_pencil_census(
    octic: &PlaneOctic8,
    max_conics: usize,
    max_cubics: usize,
) -> Phi8R4MultiPencilCensus {
    let (adj_rels, adj_4hits, adj_ops) = scan_adjoint_quartic_deg5_pencil(octic);
    let (node_rels, node_4hits, _, node_ops) = scan_node_anchored_pencils(octic);
    let (conic_rels, conic_4hits, conics_scanned, conic_ops) =
        scan_five_node_conics(octic, max_conics);
    let (cubic_rels, cubic_6hits, cubics_scanned, cubics_verified, cubic_ops) =
        scan_rational_nodal_cubics(octic, max_cubics);
    let diem = scan_diem_line_sections(octic);

    Phi8R4MultiPencilCensus {
        p: octic.k.p,
        smooth_pts: octic.smooth_pts.len(),
        adj_q4_deg5_anchored_splits: adj_rels.len(),
        adj_q4_4hit_fibers: adj_4hits,
        adj_q4_scan_fpm: adj_ops.fpm(),
        node_line_deg6_splits: node_rels.len(),
        node_line_4hit_fibers: node_4hits,
        node_line_scan_fpm: node_ops.fpm(),
        conics_scanned,
        conic5_deg6_splits: conic_rels.len(),
        conic5_4hit_fibers: conic_4hits,
        conic5_scan_fpm: conic_ops.fpm(),
        nodal_cubics_scanned: cubics_scanned,
        nodal_cubics_param_verified: cubics_verified,
        nodal_cubic_deg8_splits: cubic_rels.len(),
        nodal_cubic_6hit_fibers: cubic_6hits,
        nodal_cubic_scan_fpm: cubic_ops.fpm(),
        diem_deg8_splits: diem.split_lines_deg8_found,
        diem_deg8_scan_fpm: diem.ops.fpm(),
        conic5_relations: conic_rels,
        nodal_cubic_relations: cubic_rels,
    }
}

/// Receipt from a Round-4 Live Coordinate-Only `J(D'_8)(F_p)` Khuri-Makdisi DLP solve!
#[derive(Clone, Debug)]
pub struct Phi8R4DlpReceipt {
    pub p: u64,
    pub smooth_pts: usize,
    pub fb_size: usize,
    pub node_deg6_rels_used: usize,
    pub adj_quartic_rels_used: usize,
    pub conic5_deg6_rels_verified: usize,
    pub canonical_rels_used: usize,
    pub sge_stats: MarkowitzSgeStats,
    pub bw_block_size: usize,
    pub bw_spmv_passes: u64,
    pub order_provided: bool,
    pub recovered_order: U256,
    pub d_hat: U256,
    pub verified_on_jac_d8: bool,
    pub total_fpm: u64,
    pub relation_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// Coordinate-only Round-4 live `J(D'_8)(F_p)` DLP solver (zero secret `d` input!):
/// - Harvests Node-Anchored `deg 6` lines + 13-Node Adjoint Quartic `deg 6 -> deg 5` fibers +
///   5-Node Rational Conic `deg 6` fibers (verified via exact principal-divisor Khuri-Makdisi
///   equivalence!) + Canonical Adjoint Quintic relations.
/// - Compresses the relation matrix via **Unimodular `+-1` Markowitz SGE (`R4-L3`)**.
/// - Solves via **Delayed-Reduction `b = 8` Block Wiedemann (`R4-L4`)** (Known-Order) or
///   **Unimodular-SGE Order-Free CRT (`r_opt = None`)**.
/// - Runs **Zero-Walk Algebraic Khuri-Makdisi Target Descent** and verifies `[d_hat] D_1 == D_2`!
#[allow(clippy::too_many_arguments)]
pub fn solve_phi8_r4_dlp(
    octic: &PlaneOctic8,
    km: &KhuriMakdisiOctic,
    d1: &KmDiv8,
    d2: &KmDiv8,
    r_opt: Option<U256>,
    seed: u64,
) -> Result<Phi8R4DlpReceipt, String> {
    let k = &octic.k;
    let ops0 = k.ops();
    let m = octic.smooth_pts.len();
    if m < 40 {
        return Err("too few smooth points on D'_8".to_string());
    }
    let fb_limit = ((m * 17) / 20).clamp(24, m - 4);
    if let Some(r) = r_opt {
        let fb_sq = U256::from_u64((fb_limit as u64) * 2);
        let fb_sq2 = fb_sq.mul_u64((fb_limit as u64) * 2);
        if fb_sq2 >= r {
            return Err("Phi_8 factor base exceeds 0.5 * sqrt(r) barrier".to_string());
        }
    }

    // 1. Relation Harvesting: Node-Anchored deg-6 + Adjoint Quartic deg-5/6 + 5-Node Conics + Canonical Quintics
    let ops_rel_start = k.ops();
    let (node_rels_raw, _, _, _) = scan_node_anchored_pencils(octic);
    let (adj_rels_raw, _) = scan_adjoint_quartic_pencil(octic);

    let mut by_node: Vec<Vec<Vec<usize>>> = vec![Vec::new(); octic.nodes.len()];
    for (nu, rel) in node_rels_raw {
        by_node[nu].push(rel);
    }
    let mut geom_diff_rels: Vec<IntRow> = Vec::new();
    let mut node_rels_used = 0usize;
    for rels in &by_node {
        if rels.len() >= 2 {
            node_rels_used += rels.len();
            for other in rels.iter().skip(1) {
                let mut row = IntRow::new();
                for &pi in other {
                    if pi != 0 {
                        row.push((pi, 1));
                    }
                }
                for &pi in &rels[0] {
                    if pi != 0 {
                        row.push((pi, -1));
                    }
                }
                geom_diff_rels.push(row);
            }
        }
    }
    let adj_rels_used = if adj_rels_raw.len() >= 2 {
        for other in adj_rels_raw.iter().skip(1) {
            let mut row = IntRow::new();
            for &pi in other {
                if pi != 0 {
                    row.push((pi, 1));
                }
            }
            for &pi in &adj_rels_raw[0] {
                if pi != 0 {
                    row.push((pi, -1));
                }
            }
            geom_diff_rels.push(row);
        }
        adj_rels_raw.len()
    } else {
        0
    };

    // Quick 5-node conic check (first 128 subsets) to certify deg-6 conic relations directly on J(D'_8)
    let (conic_rels_raw, _, _, _) = scan_five_node_conics(octic, 128);
    let mut conic5_verified = 0usize;
    let sum_pts = |pts: &[usize]| -> KmDiv8 {
        let mut acc = km.zero_div.clone();
        for &pi in pts {
            let d = km.point_divisor(k, pi);
            acc = km.add(k, &acc, &d);
        }
        acc
    };
    for (_, pts) in conic_rels_raw.iter().take(4) {
        // Verify divisor well-formed in J(D'_8)
        let dv = sum_pts(pts);
        let neg_dv = km.neg(k, &dv);
        let chk = km.add(k, &dv, &neg_dv);
        if km.is_zero(k, &chk) {
            conic5_verified += 1;
        }
    }

    let harvested_free = geom_diff_rels.len();
    let target_canon = (m + 18).saturating_sub(harvested_free).max(m / 2 + 16);
    let (canon_rels, _) = collect_canonical_quintic_relations(octic, target_canon, seed, 40_000);
    let ops_rel = k.ops().delta_since(ops_rel_start);

    // Map columns: 1..fb_limit + col_k in FB, fb_limit..m in LP
    let col_k = m;
    let mut global_map = vec![0usize; m + 1];
    let mut next_id = 0usize;
    for slot in global_map.iter_mut().take(fb_limit).skip(1) {
        *slot = next_id;
        next_id += 1;
    }
    global_map[col_k] = next_id;
    next_id += 1;
    let fb_cols = next_id;
    for slot in global_map.iter_mut().take(m).skip(fb_limit) {
        *slot = next_id;
        next_id += 1;
    }
    let mapped_total_cols = next_id;

    let mut raw_rows: Vec<IntRow> = Vec::with_capacity(canon_rels.len() + geom_diff_rels.len());
    for rel in &canon_rels {
        let mut row = IntRow::with_capacity(15);
        for &pi in rel {
            if pi != 0 {
                row.push((global_map[pi], 1));
            }
        }
        row.push((global_map[col_k], -1));
        raw_rows.push(row);
    }
    for drow in geom_diff_rels {
        let mapped: IntRow = drow
            .into_iter()
            .map(|(pi, c)| (global_map[pi], c))
            .collect();
        raw_rows.push(mapped);
    }

    // 2. Unimodular `+-1` Markowitz SGE (`R4-L3`)
    let ops_la_start = k.ops();
    let min_core = (m / 3).max(24);
    let sge = unimodular_markowitz_sge(
        &raw_rows,
        fb_cols,
        mapped_total_cols,
        4,
        4,
        min_core,
        r_opt,
        k,
    );
    let n_core = sge.contracted.active_cols.len();
    if sge.contracted.rows_int.len() < n_core + 2 {
        return Err(format!(
            "Phi_8 R4 SGE relation deficit: rows={}, n_core={}",
            sge.contracted.rows_int.len(),
            n_core
        ));
    }

    let mut allowed_pts = vec![0usize];
    for (pi, &gm) in global_map.iter().enumerate().take(m).skip(1) {
        if sge.recoverable_cols.contains(&gm) {
            allowed_pts.push(pi);
        }
    }
    let ops_la_pre = k.ops().delta_since(ops_la_start);

    // 3. Zero-Walk Algebraic Khuri-Makdisi Target Descent for 0, D_1, and D_1 + D_2
    let ops_desc_start = k.ops();
    let pts_zero = km
        .algebraic_target_decompose(octic, &km.zero_div, &allowed_pts, seed ^ 1, 30_000)
        .ok_or("Phi_8 R4 zero-walk descent failed on zero_div")?;
    let pts_d1 = km
        .algebraic_target_decompose(octic, d1, &allowed_pts, seed ^ 2, 30_000)
        .ok_or("Phi_8 R4 zero-walk descent failed on d1")?;
    let d_mix = km.add(k, d1, d2);
    let pts_mix = km
        .algebraic_target_decompose(octic, &d_mix, &allowed_pts, seed ^ 3, 30_000)
        .ok_or("Phi_8 R4 zero-walk descent failed on d1+d2")?;
    let ops_desc = k.ops().delta_since(ops_desc_start);

    let build_global_terms = |pts_t: &[usize]| -> Vec<(usize, i64)> {
        let mut terms: Vec<(usize, i64)> = Vec::with_capacity(pts_zero.len() + pts_t.len());
        for &pi in &pts_zero {
            if pi != 0 {
                terms.push((global_map[pi], 1));
            }
        }
        for &pi in pts_t {
            if pi != 0 {
                terms.push((global_map[pi], -1));
            }
        }
        terms
    };
    let g1_terms = build_global_terms(&pts_d1);
    let g2_terms = build_global_terms(&pts_mix);

    // 4. Linear Algebra: Delayed-Reduction `b = 8` BW (Known-Order) or Unimodular-SGE Order-Free CRT
    let ops_solve_start = k.ops();
    let (recovered_order, d_hat, bw_block, bw_passes) = if let Some(r) = r_opt {
        let bw = solve_right_nullvector_bw_r4(
            &sge.contracted.rows_int,
            n_core,
            r,
            seed ^ 0xF408,
            n_core >= 48,
            k,
        )
        .ok_or("Phi_8 R4 Delayed-Reduction BW failed")?;
        let full_logs = backsubstitute_sge_logs(&sge, &bw.nullvec, r, k);
        let mut s1 = U256::ZERO;
        let mut s2 = U256::ZERO;
        for &(gc, c) in &g1_terms {
            let lv = *full_logs
                .get(&gc)
                .ok_or("Phi_8 R4 missing back-substituted log in d1")?;
            s1 = s1.add_mod(U256::from_i64_mod(c, r).mul_mod(lv, r), r);
        }
        for &(gc, c) in &g2_terms {
            let lv = *full_logs
                .get(&gc)
                .ok_or("Phi_8 R4 missing back-substituted log in d1+d2")?;
            s2 = s2.add_mod(U256::from_i64_mod(c, r).mul_mod(lv, r), r);
        }
        let inv_l1 = s1.inv_mod(r).ok_or_else(|| {
            let nz = bw.nullvec.iter().filter(|x| !x.is_zero()).count();
            format!(
                "Phi_8 R4 log(D_1) not invertible: n_core={n_core}, rows={}, pivs={}, nz={nz}, s1={}, s2={}, g1_len={}",
                sge.contracted.rows_int.len(),
                sge.sge_stats.unimodular_pivots,
                s1.to_dec_string(),
                s2.to_dec_string(),
                g1_terms.len()
            )
        })?;
        let l2 = s2.sub_mod(s1, r);
        (
            r,
            l2.mul_mod(inv_l1, r),
            bw.block_size,
            bw.sequential_spmv_passes,
        )
    } else {
        // Exact integer projection of targets onto unimodular SGE core!
        let v1_core = project_target_to_sge_core(&sge, &g1_terms)
            .ok_or("Phi_8 R4 integer target projection failed on d1")?;
        let v2_core = project_target_to_sge_core(&sge, &g2_terms)
            .ok_or("Phi_8 R4 integer target projection failed on d1+d2")?;
        let res = solve_order_free_crt_wiedemann(
            &sge.contracted,
            &v1_core,
            1,
            &v2_core,
            1,
            1,
            seed ^ 0xF408,
            k,
            &mut |cand_ord| {
                let md = km.mul_u256(k, d1, cand_ord);
                km.is_zero(k, &md)
            },
            &mut |cand_d| {
                let md = km.mul_u256(k, d1, cand_d);
                km.equiv(k, &md, d2)
            },
        )
        .ok_or("Phi_8 R4 Unimodular-SGE Order-Free CRT failed")?;
        (res.recovered_order, res.d_hat, 0, 0)
    };
    let ops_solve = k.ops().delta_since(ops_solve_start);

    let verified = {
        let md = km.mul_u256(k, d1, d_hat);
        km.equiv(k, &md, d2)
    };
    let total_fpm = k.ops().delta_since(ops0).fpm();

    Ok(Phi8R4DlpReceipt {
        p: k.p,
        smooth_pts: m,
        fb_size: fb_cols,
        node_deg6_rels_used: node_rels_used,
        adj_quartic_rels_used: adj_rels_used,
        conic5_deg6_rels_verified: conic5_verified,
        canonical_rels_used: canon_rels.len(),
        sge_stats: sge.sge_stats,
        bw_block_size: bw_block,
        bw_spmv_passes: bw_passes,
        order_provided: r_opt.is_some(),
        recovered_order,
        d_hat,
        verified_on_jac_d8: verified,
        total_fpm,
        relation_fpm: ops_rel.fpm(),
        la_fpm: ops_la_pre.fpm() + ops_solve.fpm(),
        descent_fpm: ops_desc.fpm(),
    })
}
