//! Lead R3-L3: Node-Anchored (`deg 8 -> deg 6`, `56x` Smoothness Jump!) Line-Pencil Sieve
//! & 13-Node Adjoint Quartic Pencil on `Phi_8` 13-Nodal Plane Octics (`d(8) = 8`, `delta = 13`,
//! geometric genus `g = 8`, Diem exponent shift `Delta alpha = -1/12`), plus Explicit Algebraic
//! Correspondence Homomorphism Verification & Multi-Rung Khuri-Makdisi DLP (`p in {73, 101, 127, 151}`).
//!
//! **Key Algebraic Geometry Insight**:
//! Rotating a line pencil `L_{nu, t}: y - y_nu = t (x - x_nu)` through an ordinary rational
//! node `N_nu = (x_nu, y_nu)` (multiplicity >= 2) drops the residual smooth intersection
//! degree from `8` to `6`, shattering the `8! = 40,320` random-line barrier down to
//! `6! = 720` (**`56x` jump in split probability**!). By Bezout's theorem (`2 + 6 = 8`),
//! any line `L_{nu, t}` passing through 6 distinct smooth affine points has exact divisor
//! `pi^*(L_{nu, t}) = N_nu^+ + N_nu^- + P_1 + ... + P_6 ~ H`, so `P_1 + ... + P_6 ~ C_nu`
//! with a single constant auxiliary column `C_nu = H - (N_nu^+ + N_nu^-)` per node!
//!
//! Likewise, the 2-dimensional space of plane quartics (`dim = 15`) vanishing at all 13 nodes
//! (`15 - 13 = 2`) forms a global `g^1_6` pencil (`4*8 - 13*2 = 6`) whose 6-point sections
//! satisfy `P_1 + ... + P_6 ~ C_{adj4}` in `J(D'_8)`.

use crate::bigint::U256;
use crate::block_wiedemann::solve_right_nullvector_block_wiedemann;
use crate::field::OpCounter;
use crate::linalg::{
    peel_2core_and_contract, solve_order_free_crt_wiedemann, ContractionStats, IntRow,
};
use crate::phi8_octic::{
    collect_canonical_quintic_relations, fp_right_nullspace, monomial_exponents,
    scan_diem_line_sections, KhuriMakdisiOctic, KmDiv8, PlaneOctic8, OCTIC_NODES,
};

pub const QUARTIC_MONOMIALS: usize = 15; // (4+1)(4+2)/2

/// Harvested degree-6 node-anchored line & adjoint-quartic census receipt on `D'_8`.
#[derive(Clone, Debug)]
pub struct NodePencilCensus {
    pub p: u64,
    pub smooth_pts: usize,
    pub nodes_scanned: usize,
    pub node_lines_swept: u64,
    /// `(node_idx, [6 smooth point indices])` — exact `P_1 + ... + P_6 ~ C_nu` relations!
    pub node_deg6_relations: Vec<(usize, Vec<usize>)>,
    /// Number of 4-hit (`deg 2` cofactor) node-anchored lines (indicator of `Quad-1LP` density).
    pub node_quad1lp_candidates: usize,
    /// Exact `[6 smooth point indices]` from the 13-node adjoint quartic `g^1_6` pencil.
    pub adj_quartic_deg6_relations: Vec<Vec<usize>>,
    /// Random degree-8 Diem split lines for direct head-to-head comparison.
    pub diem_deg8_lines_found: usize,
    pub diem_deg8_scan_fpm: u64,
    /// Theoretical expected node-anchored deg-6 split lines: `13 * p / 720`.
    pub expected_node_deg6: f64,
    /// Theoretical expected random deg-8 split lines: `p^2 / 40,320`.
    pub expected_diem_deg8: f64,
    pub node_scan_ops: OpCounter,
    pub adj_quartic_ops: OpCounter,
}

/// Sweep all 13 node-anchored line pencils `L_{nu, t}` (`deg 8 -> deg 6`, `56x` jump!)
/// using ONE Montgomery batch inversion per node (`O(|FB|)` per node!).
pub fn scan_node_anchored_pencils(
    octic: &PlaneOctic8,
) -> (Vec<(usize, Vec<usize>)>, usize, u64, OpCounter) {
    let k = &octic.k;
    let ops0 = k.ops();
    let p = k.p;
    let m = octic.smooth_pts.len();

    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m + 4);
    let mut relations: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut quad1lp_cands = 0usize;
    let mut lines_swept = 0u64;

    for (nu, &(xn, yn)) in octic.nodes.iter().enumerate() {
        let mut dxs = Vec::with_capacity(m);
        let mut idxs = Vec::with_capacity(m);
        let mut vert_pts = Vec::new();
        for (pi, &(xp, _)) in octic.smooth_pts.iter().enumerate() {
            if xp == xn {
                vert_pts.push(pi);
            } else {
                dxs.push(k.sub(xp, xn));
                idxs.push(pi);
            }
        }
        lines_swept += p + 1;
        // Vertical line x == xn through node N_nu
        if vert_pts.len() == 6 {
            vert_pts.sort_unstable();
            relations.push((nu, vert_pts));
        } else if vert_pts.len() == 4 {
            quad1lp_cands += 1;
        }

        let inv_dx = k.batch_inv(&dxs);
        touched.clear();
        for (pos, &pi) in idxs.iter().enumerate() {
            let (_, yp) = octic.smooth_pts[pi];
            let t = k.mul(k.sub(yp, yn), inv_dx[pos]);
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
                quad1lp_cands += 1;
            }
            counts[tu] = 0;
        }

        for t in hot6 {
            let mut rel = Vec::with_capacity(6);
            for &pi in &idxs {
                if slopes[pi] == t {
                    rel.push(pi);
                }
            }
            if rel.len() == 6 {
                rel.sort_unstable();
                relations.push((nu, rel));
            }
        }
        for &pi in &idxs {
            slopes[pi] = u64::MAX;
        }
    }

    let ops = k.ops().delta_since(ops0);
    (relations, quad1lp_cands, lines_swept, ops)
}

/// Sweep the 2-dimensional 13-node Adjoint Quartic `g^1_6` pencil `Q_0(x, y) + t Q_1(x, y) = 0`
/// (`4 * 8 - 13 * 2 = 6` residual smooth intersections!) in 1 batch inversion!
pub fn scan_adjoint_quartic_pencil(octic: &PlaneOctic8) -> (Vec<Vec<usize>>, OpCounter) {
    let k = &octic.k;
    let ops0 = k.ops();
    let p = k.p;
    let m = octic.smooth_pts.len();

    let q_exps = monomial_exponents(4);
    debug_assert_eq!(q_exps.len(), QUARTIC_MONOMIALS);

    // Build 13 x 15 vanishing matrix at the 13 ordinary nodes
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
        return (Vec::new(), k.ops().delta_since(ops0));
    }
    let q0_poly = &ker[0];
    let q1_poly = &ker[1];

    // Evaluate Q_0 and Q_1 at all smooth affine points
    let mut v0 = Vec::with_capacity(m);
    let mut v1 = Vec::with_capacity(m);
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
        v1.push(a1);
        if a1 == 0 {
            if a0 != 0 {
                // Q_1 vanishes here (t = infinity fiber of Q_0 + t Q_1)
                inf_fiber.push(pi);
            }
        } else {
            nonzero_idxs.push(pi);
            denoms.push(a1);
        }
    }

    let mut rels = Vec::new();
    if inf_fiber.len() == 6 {
        inf_fiber.sort_unstable();
        rels.push(inf_fiber);
    }

    let invs = k.batch_inv(&denoms);
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m + 4);

    for (pos, &pi) in nonzero_idxs.iter().enumerate() {
        let t = k.neg(k.mul(v0[pi], invs[pos]));
        slopes[pi] = t;
        let tu = t as usize;
        if counts[tu] == 0 {
            touched.push(tu);
        }
        counts[tu] += 1;
    }
    let mut hot = Vec::new();
    for &tu in &touched {
        if counts[tu] == 6 {
            hot.push(tu as u64);
        }
        counts[tu] = 0;
    }
    for t in hot {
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

    (rels, k.ops().delta_since(ops0))
}

/// Full side-by-side census comparing Node-Anchored (`deg 6`, `56x` jump) + Adjoint Quartic
/// (`deg 6`) pencils against Frozen Round-2 Random Degree-8 Diem line scanning.
pub fn run_phi8_node_vs_diem_census(octic: &PlaneOctic8) -> NodePencilCensus {
    let p = octic.k.p;
    let (node_rels, quad1lp_cands, lines_swept, node_ops) = scan_node_anchored_pencils(octic);
    let (adj_rels, adj_ops) = scan_adjoint_quartic_pencil(octic);
    let diem = scan_diem_line_sections(octic);
    NodePencilCensus {
        p,
        smooth_pts: octic.smooth_pts.len(),
        nodes_scanned: octic.nodes.len(),
        node_lines_swept: lines_swept,
        node_deg6_relations: node_rels,
        node_quad1lp_candidates: quad1lp_cands,
        adj_quartic_deg6_relations: adj_rels,
        diem_deg8_lines_found: diem.split_lines_deg8_found,
        diem_deg8_scan_fpm: diem.ops.fpm(),
        expected_node_deg6: (OCTIC_NODES as f64) * (p as f64) / 720.0,
        expected_diem_deg8: diem.expected_p2_over_40320,
        node_scan_ops: node_ops,
        adj_quartic_ops: adj_ops,
    }
}

/// Certificate of explicit algebraic correspondence homomorphism on `J(D'_8)(F_p)`:
/// verifies directly via Khuri-Makdisi divisor-class arithmetic that:
/// 1. Every pair of node-anchored degree-6 split lines at the same node sums to the EXACT same
///    class `C_nu = H - N_nu` in `J(D'_8)`.
/// 2. Every pair of 13-node adjoint quartic sections sums to the EXACT same class `C_{adj4}` in `J(D'_8)`.
/// 3. The divisor-sum map `Phi: Div^0(D'_8) -> J(D'_8)` satisfies exact homomorphism
///    `Phi(a*D_1 + b*D_2) == [a] Phi(D_1) + [b] Phi(D_2)` on `J(D'_8)`.
#[derive(Clone, Debug)]
pub struct CorrespondenceCertificate {
    pub p: u64,
    pub node_pencil_pairs_verified: usize,
    pub adj_quartic_pairs_verified: usize,
    pub canonical_quintic_pairs_verified: usize,
    pub homomorphism_checks_passed: usize,
    pub all_verified: bool,
}

pub fn certify_phi8_algebraic_correspondence(
    octic: &PlaneOctic8,
    km: &KhuriMakdisiOctic,
    seed: u64,
) -> CorrespondenceCertificate {
    let k = &octic.k;
    let saved = k.ops();
    let sum_pts = |pts: &[usize]| -> KmDiv8 {
        let mut acc = km.zero_div.clone();
        for &pi in pts {
            let d = km.point_divisor(k, pi);
            acc = km.add(k, &acc, &d);
        }
        acc
    };

    let (node_rels, _, _, _) = scan_node_anchored_pencils(octic);
    let mut by_node: Vec<Vec<Vec<usize>>> = vec![Vec::new(); octic.nodes.len()];
    for (nu, rel) in node_rels {
        by_node[nu].push(rel);
    }

    let mut all_ok = true;
    let mut node_pairs = 0usize;
    for rels in &by_node {
        if rels.len() >= 2 {
            let c0 = sum_pts(&rels[0]);
            for other in rels.iter().skip(1) {
                let c1 = sum_pts(other);
                if km.equiv(k, &c0, &c1) {
                    node_pairs += 1;
                } else {
                    all_ok = false;
                }
            }
        }
    }

    let (adj_rels, _) = scan_adjoint_quartic_pencil(octic);
    let mut adj_pairs = 0usize;
    if adj_rels.len() >= 2 {
        let q0 = sum_pts(&adj_rels[0]);
        for other in adj_rels.iter().skip(1) {
            let q1 = sum_pts(other);
            if km.equiv(k, &q0, &q1) {
                adj_pairs += 1;
            } else {
                all_ok = false;
            }
        }
    }

    let (canon_rels, _) = collect_canonical_quintic_relations(octic, 4, seed, 2000);
    let mut canon_pairs = 0usize;
    if canon_rels.len() >= 2 {
        let k0 = sum_pts(&canon_rels[0]);
        for other in canon_rels.iter().skip(1) {
            let k1 = sum_pts(other);
            if km.equiv(k, &k0, &k1) {
                canon_pairs += 1;
            } else {
                all_ok = false;
            }
        }
    }

    // Verify linear homomorphism Phi(a*P_1 + b*P_2) == [a]Phi(P_1) + [b]Phi(P_2) on J(D'_8)
    let p1 = km.point_divisor(k, 1);
    let p2 = km.point_divisor(k, 2);
    let p3 = km.point_divisor(k, 3);
    let mut hom_ok = 0usize;
    let test_cases = [(2u64, 3u64), (5u64, 7u64), (11u64, 13u64)];
    for &(a, b) in &test_cases {
        let lhs = km.add(
            k,
            &km.mul_u256(k, &p1, U256::from_u64(a)),
            &km.mul_u256(k, &p2, U256::from_u64(b)),
        );
        // Build via repeated additions of P_1 and P_2 + cancel P_3 - P_3
        let mut rhs = km.add(k, &p3, &km.neg(k, &p3));
        for _ in 0..a {
            rhs = km.add(k, &rhs, &p1);
        }
        for _ in 0..b {
            rhs = km.add(k, &rhs, &p2);
        }
        if km.equiv(k, &lhs, &rhs) {
            hom_ok += 1;
        } else {
            all_ok = false;
        }
    }

    k.reset_ops();
    k.charge(saved);

    CorrespondenceCertificate {
        p: k.p,
        node_pencil_pairs_verified: node_pairs,
        adj_quartic_pairs_verified: adj_pairs,
        canonical_quintic_pairs_verified: canon_pairs,
        homomorphism_checks_passed: hom_ok,
        all_verified: all_ok,
    }
}

/// Complete Round-3 coordinate-only DLP receipt on `J(D'_8)(F_p)` fusing Node-Anchored
/// Degree-6 Lines + Adjoint Quartics + Canonical Adjoint Quintics + Block Wiedemann (`b=4`).
#[derive(Clone, Debug)]
pub struct Phi8R3DlpReceipt {
    pub p: u64,
    pub smooth_pts: usize,
    pub fb_size: usize,
    pub node_deg6_rels_used: usize,
    pub adj_quartic_rels_used: usize,
    pub canonical_rels_used: usize,
    pub block_wiedemann_passes: u64,
    pub contraction_stats: ContractionStats,
    pub recovered_order: U256,
    pub d_hat: U256,
    pub verified_on_jac_d8: bool,
    pub total_fpm: u64,
    pub relation_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// Coordinate-only Round-3 Pure-IC DLP solver on `J(D'_8)(F_p)`:
/// fuses Node-Anchored `deg 8 -> deg 6` lines + 13-node adjoint quartics + canonical
/// adjoint quintics, contracts via `D_cap`, solves via Block Wiedemann (`b = 4`) when
/// `r_opt = Some(r)` (or Order-Free Multi-Prime CRT when `r_opt = None`), and verifies
/// `[d_hat] D_1 == D_2` directly on `J(D'_8)` via `KhuriMakdisiOctic::equiv`!
pub fn solve_phi8_node_enhanced_dlp(
    octic: &PlaneOctic8,
    km: &KhuriMakdisiOctic,
    d1: &KmDiv8,
    d2: &KmDiv8,
    r_opt: Option<U256>,
    d_cap: usize,
    seed: u64,
) -> Result<Phi8R3DlpReceipt, String> {
    let k = &octic.k;
    k.reset_ops();
    let ops0 = k.ops();

    let m = octic.smooth_pts.len();
    let fb_limit = (m * 70 / 100).max(20).min(m);

    // 1. Harvest Node-Anchored deg-6 lines + 13-Node Adjoint Quartic deg-6 fibers first (super cheap!)
    let ops_rel_start = k.ops();
    let (node_rels_raw, _, _, _) = scan_node_anchored_pencils(octic);
    let (adj_rels_raw, _) = scan_adjoint_quartic_pencil(octic);

    // Group node relations by node index: keep only nodes with >= 2 relations (so auxiliary col C_nu is eliminated!)
    let mut by_node: Vec<Vec<Vec<usize>>> = vec![Vec::new(); octic.nodes.len()];
    for (nu, rel) in node_rels_raw {
        by_node[nu].push(rel);
    }
    let mut node_diff_rels: Vec<IntRow> = Vec::new();
    let mut node_rels_used = 0usize;
    for rels in &by_node {
        if rels.len() >= 2 {
            // Eliminate C_nu directly by taking differences `rel[j] - rel[0] == 0`!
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
                node_diff_rels.push(row);
            }
        }
    }

    let mut adj_diff_rels: Vec<IntRow> = Vec::new();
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
            adj_diff_rels.push(row);
        }
        adj_rels_raw.len()
    } else {
        0
    };

    let harvested_free = node_diff_rels.len() + adj_diff_rels.len();
    let target_canon = (m + 18).saturating_sub(harvested_free).max(m / 2 + 12);
    let (canon_rels, _) = collect_canonical_quintic_relations(octic, target_canon, seed, 30_000);
    let ops_rel = k.ops().delta_since(ops_rel_start);

    // Map columns: 1..fb_limit + col_k in protected FB, fb_limit..m in LP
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

    let mut raw_rows: Vec<IntRow> =
        Vec::with_capacity(canon_rels.len() + node_diff_rels.len() + adj_diff_rels.len());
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
    for drow in node_diff_rels.into_iter().chain(adj_diff_rels) {
        let mapped: IntRow = drow
            .into_iter()
            .map(|(pi, c)| (global_map[pi], c))
            .collect();
        raw_rows.push(mapped);
    }

    let ops_la_start = k.ops();
    let sys = peel_2core_and_contract(&raw_rows, fb_cols, mapped_total_cols, d_cap, 40, r_opt, k);
    let n_active = sys.active_cols.len();
    let active_rows = if r_opt.is_some() {
        sys.rows_mod.len()
    } else {
        sys.rows_int.len()
    };
    if active_rows < n_active + 2 {
        return Err(format!(
            "Phi_8 R3 relation deficit: node_diff={}, canon={}, rows={}, n_active={}",
            harvested_free,
            canon_rels.len(),
            active_rows,
            n_active
        ));
    }

    let mut allowed_pts = vec![0usize];
    for (pi, &gm) in global_map.iter().enumerate().take(m).skip(1) {
        if sys.global_to_active.contains_key(&gm) {
            allowed_pts.push(pi);
        }
    }
    let ops_la_pre = k.ops().delta_since(ops_la_start);

    // 2. Algebraic Khuri-Makdisi target descent for 0, D_1, and D_1 + D_2
    let ops_desc_start = k.ops();
    let pts_zero = km
        .algebraic_target_decompose(octic, &km.zero_div, &allowed_pts, seed ^ 1, 25_000)
        .ok_or("Phi_8 R3 target descent failed on zero_div")?;
    let pts_d1 = km
        .algebraic_target_decompose(octic, d1, &allowed_pts, seed ^ 2, 25_000)
        .ok_or("Phi_8 R3 target descent failed on d1")?;
    let d_mix = km.add(k, d1, d2);
    let pts_mix = km
        .algebraic_target_decompose(octic, &d_mix, &allowed_pts, seed ^ 3, 25_000)
        .ok_or("Phi_8 R3 target descent failed on d1+d2")?;
    let ops_desc = k.ops().delta_since(ops_desc_start);

    let build_vec = |pts_t: &[usize]| -> Vec<i64> {
        let mut v = vec![0i64; n_active];
        for &pi in &pts_zero {
            if pi != 0 {
                v[sys.global_to_active[&global_map[pi]]] += 1;
            }
        }
        for &pi in pts_t {
            if pi != 0 {
                v[sys.global_to_active[&global_map[pi]]] -= 1;
            }
        }
        v
    };
    let v1_active = build_vec(&pts_d1);
    let v2_active = build_vec(&pts_mix);

    // 3. Linear Algebra: Block Wiedemann (b = 4) for known r, or Order-Free CRT for r_opt = None
    let ops_solve_start = k.ops();
    let (recovered_order, d_hat, bw_passes) = if let Some(r) = r_opt {
        let bw =
            solve_right_nullvector_block_wiedemann(&sys.rows_mod, n_active, r, seed ^ 0xF108, k)
                .ok_or("Phi_8 R3 Block Wiedemann failed")?;
        let mut s1 = U256::ZERO;
        let mut s2 = U256::ZERO;
        for i in 0..n_active {
            if v1_active[i] != 0 {
                s1 = s1.add_mod(
                    U256::from_i64_mod(v1_active[i], r).mul_mod(bw.nullvec[i], r),
                    r,
                );
            }
            if v2_active[i] != 0 {
                s2 = s2.add_mod(
                    U256::from_i64_mod(v2_active[i], r).mul_mod(bw.nullvec[i], r),
                    r,
                );
            }
        }
        let inv_l1 = s1.inv_mod(r).ok_or("Phi_8 R3 log(D_1) not invertible")?;
        let l2 = s2.sub_mod(s1, r);
        (r, l2.mul_mod(inv_l1, r), bw.sequential_spmv_passes)
    } else {
        let res = solve_order_free_crt_wiedemann(
            &sys,
            &v1_active,
            1,
            &v2_active,
            1,
            1,
            seed ^ 0xF108,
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
        .ok_or("Phi_8 R3 Order-Free CRT failed")?;
        (res.recovered_order, res.d_hat, 0)
    };
    let ops_solve = k.ops().delta_since(ops_solve_start);

    let verified = {
        let md = km.mul_u256(k, d1, d_hat);
        km.equiv(k, &md, d2)
    };
    let total_fpm = k.ops().delta_since(ops0).fpm();

    Ok(Phi8R3DlpReceipt {
        p: k.p,
        smooth_pts: m,
        fb_size: fb_cols,
        node_deg6_rels_used: node_rels_used,
        adj_quartic_rels_used: adj_rels_used,
        canonical_rels_used: canon_rels.len(),
        block_wiedemann_passes: bw_passes,
        contraction_stats: sys.stats,
        recovered_order,
        d_hat,
        verified_on_jac_d8: verified,
        total_fpm,
        relation_fpm: ops_rel.fpm(),
        la_fpm: ops_la_pre.fpm() + ops_solve.fpm(),
        descent_fpm: ops_desc.fpm(),
    })
}
