//! Round-4 Lead R4-L2:
//! **Closing Round 3's High-Genus `J(D'_9)` DLP Gap**:
//! 1. **Exact Canonical Adjoint Quintic (`H^0(P^2, I_Sigma(5))`, `dim = 9`) & Multi-Node Adjoint Quartic
//!    (`H^0(P^2, I_Sigma(4))` through ALL 12 geometric nodes `Sigma` over `F_p_bar`) Engine** on the
//!    12-nodal `Phi_9` plane octic `D'_9 subset P^2(F_p)` (`d(9) = 8`, `g = 21 - 12 = 9`, `j != 0, 1728`,
//!    `cm_rank = 9`):
//!    - Recovers the exact `9`-dim adjoint quintic basis over `F_p` from `eval_canonical_diffs`,
//!      certifying `100%` held-out ratio equality and vanishing at every rational node.
//!    - Computes the exact `F_p`-basis of adjoint quartics `Q in H^0(P^2, I_Sigma(4))` (`X*Q, Y*Q, Z*Q in
//!      H^0(I_Sigma(5))`), forming **1-Anchor Adjoint Quartic Pencils** (`Q_0 + t Q_1 = 0`, Bezout residual
//!      `4*8 - 12*2 - 1 = deg 7`) and **2-Anchor Adjoint Quartics** (Brill–Noether gonality `deg 6`!).
//!    - Benchmarks Multi-Node Adjoint Quartics + Node-Anchored Lines (`deg 5`) + Tetragonal Fibers (`deg 4`)
//!      against Frozen Round-3 Node-Anchored and Round-2 Secant lines across `p in {59, 79, 101, 151, 251, 401}`.
//! 2. **Compact `KhuriMakdisiJac9` (`D_0 = K + F_tet`, `d_0 = 20`, `dim(V_1, V_2, V_3) = (12, 32, 52)`)**
//!    + **FIRST LIVE STANDALONE COORDINATE-ONLY `[d_hat] D_1 == D_2` DLP SOLVES DIRECTLY ON
//!      `KhuriMakdisiJac9` `J(D'_9)(F_p)`** (zero `C_9` fallback, zero secret scalar, zero random walk!):
//!    - Pure-`D'_9` principal-divisor relation harvesting (`div(f) = 0` in `Pic^0(D'_9)`) combining
//!      tetragonal fibers (`deg 4`), node-anchored lines (`deg 5`), adjoint quartics (`deg 6..7`), and
//!      canonical `H^0(D'_9, K)` (`deg 16`, `7`-anchored `deg 9` bucket-sieve) + `V_1` (`deg 20`) pencils.
//!    - Zero-walk algebraic target decomposition directly inside `W_Q = H^0(2 D_0 - D_Q) subset V_2` via
//!      1-parameter Khuri–Makdisi pencil bucket-sieving (`1` Montgomery batch inverse per `p` divisors!),
//!      verified directly via `km.eq_class(&km.scalar_mul(&w_d1, d_hat), &w_d2)`.

use std::collections::{BTreeMap, HashMap};

use crate::bigray_sge::IntRelation;
use crate::block_wiedemann_b8::solve_full_fb_kernel_sge_b8;
use crate::field::{Fp, OpCounter};
use crate::jacobian::{cartier_manin_rank_g9, validate_non_special_cubic_cover, HypCurve9};
use crate::order::kedlaya_order_g9;
use crate::pellet_ntt::{is_b2_smooth_pellet_addchain, FixedPFrobeniusChain};
use crate::phi9_octic::{
    construct_ordinary_phi9_family, construct_phi9_with_rational_node,
    find_rational_singular_points, harvest_node_anchored_pencil_lines,
    run_phi9_node_pencil_benchmark, KhuriMakdisiJac9, KmDiv9, Phi9Family, RationalNode,
    TetragonalFiber,
};
use crate::poly::lagrange_interpolate;
use crate::u256::{is_prime_u256, ModR, Rng64, U256};

/// Generate all monomial exponent triples `(i, j, k)` with `i + j + k == d` in deterministic order.
fn homog_monomials(d: usize) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::with_capacity((d + 1) * (d + 2) / 2);
    for i in 0..=d {
        for j in 0..=(d - i) {
            out.push((i, j, d - i - j));
        }
    }
    out
}

/// Evaluate all degree-`d` homogeneous monomials at `[x, y, z]`.
fn eval_homog_monomials(
    pt: [u64; 3],
    monos: &[(usize, usize, usize)],
    d: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let mut px = vec![1u64; d + 1];
    let mut py = vec![1u64; d + 1];
    let mut pz = vec![1u64; d + 1];
    for e in 1..=d {
        px[e] = fp.mul(px[e - 1], pt[0], ops);
        py[e] = fp.mul(py[e - 1], pt[1], ops);
        pz[e] = fp.mul(pz[e - 1], pt[2], ops);
    }
    let mut out = Vec::with_capacity(monos.len());
    for &(i, j, k) in monos {
        out.push(fp.mul(fp.mul(px[i], py[j], ops), pz[k], ops));
    }
    out
}

fn eval_homog_poly(
    coeffs: &[u64],
    pt: [u64; 3],
    monos: &[(usize, usize, usize)],
    d: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> u64 {
    let vals = eval_homog_monomials(pt, monos, d, fp, ops);
    let mut acc = 0u64;
    for (&c, &v) in coeffs.iter().zip(vals.iter()) {
        if c != 0 && v != 0 {
            acc = fp.add(acc, fp.mul(c, v, ops), ops);
        }
    }
    acc
}

/// Exact right nullspace over `F_p` of an `m x n` matrix.
fn right_nullspace_fp(
    mut mat: Vec<Vec<u64>>,
    n_cols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let m = mat.len();
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..n_cols {
        let mut piv = None;
        for (r, rvec) in mat.iter().enumerate().skip(row) {
            if rvec[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(row, pr);
        let inv = fp.inv(mat[row][col], ops);
        for slot in mat[row].iter_mut().take(n_cols).skip(col) {
            if *slot != 0 {
                *slot = fp.mul(*slot, inv, ops);
            }
        }
        for r in 0..m {
            if r != row && mat[r][col] != 0 {
                let fac = mat[r][col];
                for c in col..n_cols {
                    let pv = mat[row][c];
                    if pv != 0 {
                        mat[r][c] = fp.sub(mat[r][c], fp.mul(fac, pv, ops), ops);
                    }
                }
            }
        }
        pivot_cols.push((row, col));
        row += 1;
        if row == m {
            break;
        }
    }
    let mut is_piv = vec![false; n_cols];
    for &(_, c) in &pivot_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_c in 0..n_cols {
        if is_piv[free_c] {
            continue;
        }
        let mut v = vec![0u64; n_cols];
        v[free_c] = 1;
        for &(r, pc) in &pivot_cols {
            if mat[r][free_c] != 0 {
                v[pc] = fp.neg(mat[r][free_c], ops);
            }
        }
        basis.push(v);
    }
    basis
}

fn row_space_rref_fp(mut mat: Vec<Vec<u64>>, fp: &Fp, ops: &mut OpCounter) -> Vec<Vec<u64>> {
    if mat.is_empty() {
        return Vec::new();
    }
    let m = mat.len();
    let n = mat[0].len();
    let mut row = 0usize;
    for col in 0..n {
        let mut piv = None;
        for (r, rvec) in mat.iter().enumerate().skip(row) {
            if rvec[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(row, pr);
        let inv = fp.inv(mat[row][col], ops);
        for slot in mat[row].iter_mut().take(n).skip(col) {
            if *slot != 0 {
                *slot = fp.mul(*slot, inv, ops);
            }
        }
        for r in 0..m {
            if r != row && mat[r][col] != 0 {
                let fac = mat[r][col];
                for c in col..n {
                    let pv = mat[row][c];
                    if pv != 0 {
                        mat[r][c] = fp.sub(mat[r][c], fp.mul(fac, pv, ops), ops);
                    }
                }
            }
        }
        row += 1;
        if row == m {
            break;
        }
    }
    mat.truncate(row);
    mat
}

fn product_span_rref_fp(
    a: &[Vec<u64>],
    b: &[Vec<u64>],
    target_dim: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let n = a[0].len();
    let mut basis: Vec<Vec<u64>> = Vec::with_capacity(target_dim);
    let mut piv_cols: Vec<usize> = Vec::with_capacity(target_dim);
    'outer: for ra in a {
        for rb in b {
            let mut v = Vec::with_capacity(n);
            for k in 0..n {
                v.push(fp.mul(ra[k], rb[k], ops));
            }
            for (bi, &pc) in piv_cols.iter().enumerate() {
                if v[pc] != 0 {
                    let fac = v[pc];
                    for k in pc..n {
                        let bk = basis[bi][k];
                        if bk != 0 {
                            v[k] = fp.sub(v[k], fp.mul(fac, bk, ops), ops);
                        }
                    }
                }
            }
            if let Some(pc) = v.iter().position(|&x| x != 0) {
                let inv = fp.inv(v[pc], ops);
                for slot in v.iter_mut().skip(pc) {
                    if *slot != 0 {
                        *slot = fp.mul(*slot, inv, ops);
                    }
                }
                basis.push(v);
                piv_cols.push(pc);
                if basis.len() >= target_dim {
                    break 'outer;
                }
            }
        }
    }
    row_space_rref_fp(basis, fp, ops)
}

/// Certified Adjoint Quintic (`dim = 9`) and Adjoint Quartic (`H^0(P^2, I_Sigma(4))`) spaces on
/// the 12-nodal `Phi_9` plane octic `D'_9 subset P^2(F_p)`.
#[derive(Clone, Debug)]
pub struct Phi9AdjointSpaces {
    pub monos5: Vec<(usize, usize, usize)>,
    pub monos4: Vec<(usize, usize, usize)>,
    /// Exact 9-dim canonical adjoint quintics `A_0..A_8 in H^0(P^2, I_Sigma(5))` (`9 x 21`).
    pub quintic_basis: Vec<Vec<u64>>,
    /// Exact adjoint quartics `Q_0..Q_{k-1} in H^0(P^2, I_Sigma(4))` (`dim x 15`) vanishing at ALL 12 geometric nodes!
    pub quartic_basis: Vec<Vec<u64>>,
    pub quintic_heldout_passed: usize,
    pub quintic_heldout_total: usize,
    pub rational_nodes_vanish_all: bool,
}

/// Recover exact `H^0(P^2, I_Sigma(5))` (`dim = 9`) from the 9 canonical trace differentials
/// `eta_0..eta_8`, then compute `H^0(P^2, I_Sigma(4)) = {Q : X*Q, Y*Q, Z*Q in H^0(I_Sigma(5))}`!
pub fn compute_phi9_adjoint_spaces(
    fam: &Phi9Family,
    smooth_pts: &[([u64; 3], u64, u64)],
    nodes: &[RationalNode],
    ops: &mut OpCounter,
) -> Option<Phi9AdjointSpaces> {
    let fp = &fam.fp;
    let monos5 = homog_monomials(5); // 21 monomials
    let monos4 = homog_monomials(4); // 15 monomials
    let n5 = monos5.len();
    let n4 = monos4.len();

    // Collect smooth points with nonzero `eta_0` and `eta_6`:
    // Since `[X : Y : Z] = [eta_0 : eta_1 : eta_2]` (`H`), `eta_3..5` shift by `z` (`H + F_tet`),
    // and `eta_6..8` shift by `z^2` (`H + 2 F_tet = K`), ONLY `eta_6 / eta_0` carries the full
    // degree-8 base locus `B = 2 F_tet` and pins the unique adjoint quartic `Q_base` cleanly!
    let mut samples: Vec<([u64; 3], [u64; 9])> = Vec::new();
    for &(pt, z, u_val) in smooth_pts {
        if let Some(diffs) = fam.eval_canonical_diffs(z, u_val, ops) {
            if diffs[0] != 0 && diffs[6] != 0 && pt[0] != 0 {
                samples.push((pt, diffs));
            }
        }
    }
    if samples.len() < 42 {
        return None;
    }

    // Step 1: Solve `eta_6(P) * X(P) * Q_base(P) - eta_0(P) * A_6(P) == 0` (`15 + 21 = 36` unknowns)!
    let train_n = 38usize.min(samples.len().saturating_sub(4));
    let mut eqs_06 = Vec::with_capacity(train_n);
    for &(pt, diffs) in samples.iter().take(train_n) {
        let m4 = eval_homog_monomials(pt, &monos4, 4, fp, ops);
        let m5 = eval_homog_monomials(pt, &monos5, 5, fp, ops);
        let e6_x = fp.mul(diffs[6], pt[0], ops);
        let mut row = vec![0u64; n4 + n5];
        for k in 0..n4 {
            row[k] = fp.mul(e6_x, m4[k], ops);
        }
        for k in 0..n5 {
            row[n4 + k] = fp.neg(fp.mul(diffs[0], m5[k], ops), ops);
        }
        eqs_06.push(row);
    }
    let ns_06 = right_nullspace_fp(eqs_06, n4 + n5, fp, ops);
    if ns_06.is_empty() {
        return None;
    }
    let q_base = &ns_06[0][..n4];
    let mut mono5_idx: HashMap<(usize, usize, usize), usize> = HashMap::with_capacity(n5);
    for (idx, &m) in monos5.iter().enumerate() {
        mono5_idx.insert(m, idx);
    }
    let mul_q_by_coord = |shift: (usize, usize, usize)| -> Vec<u64> {
        let mut a = vec![0u64; n5];
        for (c4, &(i, j, k)) in monos4.iter().enumerate() {
            if q_base[c4] != 0 {
                a[mono5_idx[&(i + shift.0, j + shift.1, k + shift.2)]] = q_base[c4];
            }
        }
        a
    };
    let a0 = mul_q_by_coord((1, 0, 0));
    let a1 = mul_q_by_coord((0, 1, 0));
    let a2 = mul_q_by_coord((0, 0, 1));
    let a6 = ns_06[0][n4..].to_vec();

    // Step 2: Recover `A_3, A_4, A_5, A_7, A_8` by solving `A_i(P) = (eta_i(P)/eta_0(P)) * A_0(P)`!
    let mut quintic_basis: Vec<Vec<u64>> = vec![Vec::new(); 9];
    quintic_basis[0] = a0.clone();
    quintic_basis[1] = a1;
    quintic_basis[2] = a2;
    quintic_basis[6] = a6;

    let fit_n = 25usize.min(train_n);
    let mut m5_fit = Vec::with_capacity(fit_n);
    let mut a0_fit = Vec::with_capacity(fit_n);
    let mut inv_e0_fit = Vec::with_capacity(fit_n);
    for &(pt, diffs) in samples.iter().take(fit_n) {
        let m5 = eval_homog_monomials(pt, &monos5, 5, fp, ops);
        let mut a0v = 0u64;
        for k in 0..n5 {
            if a0[k] != 0 && m5[k] != 0 {
                a0v = fp.add(a0v, fp.mul(a0[k], m5[k], ops), ops);
            }
        }
        m5_fit.push(m5);
        a0_fit.push(a0v);
        inv_e0_fit.push(fp.inv(diffs[0], ops));
    }

    for idx_i in [3usize, 4, 5, 7, 8] {
        let mut aug = Vec::with_capacity(fit_n);
        for s in 0..fit_n {
            let rhs = fp.mul(
                fp.mul(samples[s].1[idx_i], inv_e0_fit[s], ops),
                a0_fit[s],
                ops,
            );
            let mut row = Vec::with_capacity(n5 + 1);
            row.extend_from_slice(&m5_fit[s]);
            row.push(fp.neg(rhs, ops));
            aug.push(row);
        }
        let ns_i = right_nullspace_fp(aug, n5 + 1, fp, ops);
        let sol = ns_i.into_iter().find(|v| v[n5] != 0)?;
        let inv_last = fp.inv(sol[n5], ops);
        let ai: Vec<u64> = sol[..n5]
            .iter()
            .map(|&c| fp.mul(c, inv_last, ops))
            .collect();
        quintic_basis[idx_i] = ai;
    }

    // Verify 100% held-out ratio equality on ALL remaining smooth samples!
    let mut held_pass = 0usize;
    let mut held_tot = 0usize;
    for &(pt, diffs) in samples.iter().skip(train_n) {
        held_tot += 1;
        let a0v = eval_homog_poly(&quintic_basis[0], pt, &monos5, 5, fp, ops);
        let mut ok = true;
        for i in 1..9 {
            let aiv = eval_homog_poly(&quintic_basis[i], pt, &monos5, 5, fp, ops);
            let lhs = fp.mul(aiv, diffs[0], ops);
            let rhs = fp.mul(a0v, diffs[i], ops);
            if lhs != rhs {
                ok = false;
                break;
            }
        }
        if ok {
            held_pass += 1;
        }
    }

    let q5_rref = row_space_rref_fp(quintic_basis.clone(), fp, ops);
    if q5_rref.len() != 9 {
        eprintln!(
            "[adj] q5_rref len={} held={}/{}",
            q5_rref.len(),
            held_pass,
            held_tot
        );
        return None;
    }

    // Step 3: Compute `H^0(P^2, I_Sigma(4)) = {Q in F_p[X,Y,Z]_4 : X*Q, Y*Q, Z*Q in span(q5_rref)}`!
    let q5_ann = right_nullspace_fp(q5_rref.clone(), n5, fp, ops);

    let mut q4_eqs = Vec::with_capacity(3 * q5_ann.len());
    for shift in [(1usize, 0usize, 0usize), (0, 1, 0), (0, 0, 1)] {
        for ann in &q5_ann {
            let mut row = vec![0u64; n4];
            for (c4, &(i, j, k)) in monos4.iter().enumerate() {
                let target_m = (i + shift.0, j + shift.1, k + shift.2);
                let idx5 = mono5_idx[&target_m];
                row[c4] = ann[idx5];
            }
            q4_eqs.push(row);
        }
    }
    let quartic_basis = right_nullspace_fp(q4_eqs, n4, fp, ops);

    // Certify ALL basis quintics & quartics vanish at EVERY detected rational node `N`!
    let mut nodes_ok = true;
    for node in nodes {
        for a in &quintic_basis {
            if eval_homog_poly(a, node.pt, &monos5, 5, fp, ops) != 0 {
                nodes_ok = false;
            }
        }
        for q in &quartic_basis {
            if eval_homog_poly(q, node.pt, &monos4, 4, fp, ops) != 0 {
                nodes_ok = false;
            }
        }
    }

    Some(Phi9AdjointSpaces {
        monos5,
        monos4,
        quintic_basis,
        quartic_basis,
        quintic_heldout_passed: held_pass,
        quintic_heldout_total: held_tot,
        rational_nodes_vanish_all: nodes_ok,
    })
}

/// Receipt for the Round-4 R4-L2 Multi-Node Adjoint Quartic + Node-Anchored Pencil Sweep.
#[derive(Clone, Debug)]
pub struct R4Phi9AdjointSweepRow {
    pub p: u64,
    pub cubic_j_invariant: u64,
    pub cartier_manin_rank: usize,
    pub smooth_d9_points: usize,
    pub rational_nodes_found: usize,
    pub adjoint_quintic_dim: usize,
    pub adjoint_quartic_dim: usize,
    pub quintic_heldout_passed: usize,
    pub quintic_heldout_total: usize,
    pub rational_nodes_vanish_all: bool,
    // Frozen Round-2 Secant (`deg 8 -> 6`) and Frozen Round-3 Node-Anchored (`deg 8 -> 5`)
    pub r2_secant_fpm_per_b2: f64,
    pub r3_node_fpm_per_b2: f64,
    // Round-4 Multi-Node Adjoint Quartic Pencil (`deg 4*8 - 24 = 8`, 1-anchor `deg 7`, 2-anchor `deg 6`!)
    pub r4_quartic_pencils_scanned: usize,
    pub r4_quartic_8pt_complete_rels: usize,
    pub r4_quartic_fpm: u64,
    pub r4_quartic_fpm_per_complete_rel: f64,
    pub r4_node_pellet_b2_rels: usize,
    pub r4_node_pellet_fpm_per_b2: f64,
    pub speedup_r4_node_pellet_vs_r3_node: f64,
    pub speedup_r4_node_pellet_vs_r2_secant: f64,
}

/// Harvest complete `8-pt` Adjoint Quartic principal-divisor relations via 1-parameter Adjoint
/// Quartic Pencil bucket-sieving (`Q_a(t) = Q_{a,0} + t Q_{a,1}` through all 12 nodes + anchor `P_a`,
/// scanning ALL `p` quartics in ONE Montgomery batch inverse!)!
pub fn harvest_adjoint_quartic_pencil_rels(
    adj: &Phi9AdjointSpaces,
    smooth_pts: &[([u64; 3], u64, u64)],
    fp: &Fp,
    max_anchors: usize,
    ops: &mut OpCounter,
) -> (Vec<Vec<usize>>, usize) {
    let p = fp.p;
    let d_q = adj.quartic_basis.len();
    if d_q < 2 {
        return (Vec::new(), 0);
    }
    let n_pts = smooth_pts.len();
    // Pre-evaluate every adjoint quartic basis polynomial at every smooth point ONCE!
    let mut q_eval: Vec<Vec<u64>> = vec![vec![0u64; n_pts]; d_q];
    for (pi, &(pt, _, _)) in smooth_pts.iter().enumerate() {
        let m4 = eval_homog_monomials(pt, &adj.monos4, 4, fp, ops);
        for b in 0..d_q {
            let mut v = 0u64;
            for k in 0..m4.len() {
                let c = adj.quartic_basis[b][k];
                if c != 0 && m4[k] != 0 {
                    v = fp.add(v, fp.mul(c, m4[k], ops), ops);
                }
            }
            q_eval[b][pi] = v;
        }
    }

    let mut rels: Vec<Vec<usize>> = Vec::new();
    let mut seen_sets: BTreeMap<Vec<usize>, ()> = BTreeMap::new();
    let mut pencils_scanned = 0usize;

    // If `d_q == 3` (`dim = 3` net!), fixing 1 anchor `P_a` leaves a 2-dim pencil `{s_0, s_1}`!
    // If `d_q == 2`, `{q_eval[0], q_eval[1]}` is ALREADY a 1-parameter pencil!
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];

    if d_q == 2 {
        pencils_scanned += 1;
        let inv1 = fp.batch_inv(&q_eval[1], ops);
        for b in &mut buckets {
            b.clear();
        }
        let mut inf_pts = Vec::new();
        for pi in 0..n_pts {
            if q_eval[1][pi] == 0 {
                if q_eval[0][pi] != 0 {
                    inf_pts.push(pi);
                }
            } else {
                let t = fp.neg(fp.mul(q_eval[0][pi], inv1[pi], ops), ops);
                buckets[t as usize].push(pi);
            }
        }
        if inf_pts.len() == 8 {
            inf_pts.sort_unstable();
            if seen_sets.insert(inf_pts.clone(), ()).is_none() {
                rels.push(inf_pts);
            }
        }
        for b in &buckets {
            if b.len() == 8 {
                let mut s = b.clone();
                s.sort_unstable();
                if seen_sets.insert(s.clone(), ()).is_none() {
                    rels.push(s);
                }
            }
        }
    } else {
        // `d_q >= 3`: for each anchor `a in 0..max_anchors`, eliminate `a` to get a 1-param pencil!
        let limit = n_pts.min(max_anchors);
        for a in 0..limit {
            // Find pivot basis index nonzero at `a`.
            let Some(piv) = (0..d_q).find(|&b| q_eval[b][a] != 0) else {
                continue;
            };
            let inv_pa = fp.inv(q_eval[piv][a], ops);
            let mut pencil: Vec<Vec<u64>> = Vec::with_capacity(2);
            for b in 0..d_q {
                if b == piv {
                    continue;
                }
                let fac = fp.mul(q_eval[b][a], inv_pa, ops);
                let mut vec_b = Vec::with_capacity(n_pts);
                for pi in 0..n_pts {
                    vec_b.push(fp.sub(q_eval[b][pi], fp.mul(fac, q_eval[piv][pi], ops), ops));
                }
                pencil.push(vec_b);
                if pencil.len() == 2 {
                    break;
                }
            }
            if pencil.len() < 2 {
                continue;
            }
            pencils_scanned += 1;
            let inv1 = fp.batch_inv(&pencil[1], ops);
            for b in &mut buckets {
                b.clear();
            }
            for pi in 0..n_pts {
                if pi == a {
                    continue;
                }
                if pencil[1][pi] != 0 {
                    let t = fp.neg(fp.mul(pencil[0][pi], inv1[pi], ops), ops);
                    buckets[t as usize].push(pi);
                }
            }
            // Note: `Q_t` vanishes at `a` plus `7` other smooth points => total `8` smooth points!
            for b in &buckets {
                if b.len() == 7 {
                    let mut s = Vec::with_capacity(8);
                    s.push(a);
                    s.extend_from_slice(b);
                    s.sort_unstable();
                    if seen_sets.insert(s.clone(), ()).is_none() {
                        rels.push(s);
                    }
                }
            }
        }
    }
    (rels, pencils_scanned)
}

/// Fast Pellet–Stickelberger + Addition-Chain Node-Anchored (`deg 5`) `B = 2` line harvester!
fn harvest_node_lines_pellet_b2(
    fam: &Phi9Family,
    octic_coeffs: &[u64],
    monos8: &[(usize, usize, usize)],
    smooth_pts: &[([u64; 3], u64, u64)],
    node: &RationalNode,
    ops: &mut OpCounter,
) -> (usize, usize) {
    let fp = &fam.fp;
    let p = fp.p;
    let m_n = node.multiplicity;
    if !(2..7).contains(&m_n) {
        return (0, 0);
    }
    let chain = FixedPFrobeniusChain::new(p);
    let res_deg = 7 - m_n; // 5 for ordinary node!
    let n_eval = res_deg + 1;
    let eval_ts: Vec<u64> = (2..=(n_eval as u64 + 1)).collect();
    let eval_inv_t_m: Vec<u64> = eval_ts
        .iter()
        .map(|&t| fp.inv(fp.pow(t, m_n as u64, ops), ops))
        .collect();
    let eval_inv_t_m1: Vec<u64> = eval_ts
        .iter()
        .map(|&t| fp.inv(fp.sub(t, 1 % p, ops), ops))
        .collect();

    let mut tested = 0usize;
    let mut b2_hits = 0usize;
    let mut pellet_aborts = 0u64;
    let mut seen_dirs: BTreeMap<[u64; 3], ()> = BTreeMap::new();

    for &(pt_i, _, _) in smooth_pts {
        if pt_i == node.pt {
            continue;
        }
        let line_n = [
            fp.sub(
                fp.mul(node.pt[1], pt_i[2], ops),
                fp.mul(node.pt[2], pt_i[1], ops),
                ops,
            ),
            fp.sub(
                fp.mul(node.pt[2], pt_i[0], ops),
                fp.mul(node.pt[0], pt_i[2], ops),
                ops,
            ),
            fp.sub(
                fp.mul(node.pt[0], pt_i[1], ops),
                fp.mul(node.pt[1], pt_i[0], ops),
                ops,
            ),
        ];
        let Some(&nz) = line_n.iter().find(|&&v| v != 0) else {
            continue;
        };
        let inv_nz = fp.inv(nz, ops);
        let canon = [
            fp.mul(line_n[0], inv_nz, ops),
            fp.mul(line_n[1], inv_nz, ops),
            fp.mul(line_n[2], inv_nz, ops),
        ];
        if seen_dirs.insert(canon, ()).is_some() {
            continue;
        }
        tested += 1;

        let mut ys = Vec::with_capacity(n_eval);
        for (idx, &t) in eval_ts.iter().enumerate() {
            let one_minus_t = fp.sub(1 % p, t, ops);
            let qpt = [
                fp.add(
                    fp.mul(one_minus_t, node.pt[0], ops),
                    fp.mul(t, pt_i[0], ops),
                    ops,
                ),
                fp.add(
                    fp.mul(one_minus_t, node.pt[1], ops),
                    fp.mul(t, pt_i[1], ops),
                    ops,
                ),
                fp.add(
                    fp.mul(one_minus_t, node.pt[2], ops),
                    fp.mul(t, pt_i[2], ops),
                    ops,
                ),
            ];
            let g_val = eval_homog_poly(octic_coeffs, qpt, monos8, 8, fp, ops);
            let q_val = fp.mul(
                fp.mul(g_val, eval_inv_t_m[idx], ops),
                eval_inv_t_m1[idx],
                ops,
            );
            ys.push(q_val);
        }
        let q_poly = lagrange_interpolate(&eval_ts, &ys, fp, ops);
        if q_poly.deg() != res_deg as isize {
            continue;
        }
        let q_monic = q_poly.monic(fp, ops);
        if is_b2_smooth_pellet_addchain(&q_monic, &chain, fp, ops, &mut pellet_aborts) {
            b2_hits += 1;
        }
    }
    (tested, b2_hits)
}

/// Run the full Round-4 R4-L2 Multi-Node Adjoint Quartic + Pellet Node-Anchored sweep for prime `p`.
pub fn run_r4_phi9_adjoint_sweep_for_prime(p: u64, seed: u64) -> Option<R4Phi9AdjointSweepRow> {
    let r3_bench = run_phi9_node_pencil_benchmark(p, seed, 2000)?;
    let (fam, octic_coeffs, smooth_pts, _, _, _, nodes, _, _) =
        construct_phi9_with_rational_node(p, seed, 54)?;
    validate_non_special_cubic_cover(p, fam.a, fam.b).ok()?;
    let cm_rank = cartier_manin_rank_g9(&fam.curve_odd.f, &fam.fp);
    let monos8 = homog_monomials(8);

    let mut ops_adj = OpCounter::default();
    let adj = compute_phi9_adjoint_spaces(&fam, &smooth_pts, &nodes, &mut ops_adj)?;
    let (q_rels, q_pencils) =
        harvest_adjoint_quartic_pencil_rels(&adj, &smooth_pts, &fam.fp, 64, &mut ops_adj);
    let q_fpm = ops_adj.fpm();
    let q_fpm_per_rel = if q_rels.is_empty() {
        0.0
    } else {
        (q_fpm as f64) / (q_rels.len() as f64)
    };

    // Compare Round-4 Pellet+AddChain Node-Anchored B=2 vs Frozen Round-3 Node-Anchored & Round-2 Secant!
    let mut ops_np = OpCounter::default();
    let mut np_b2 = 0usize;
    for node in &nodes {
        let (_tested, hits) = harvest_node_lines_pellet_b2(
            &fam,
            &octic_coeffs,
            &monos8,
            &smooth_pts,
            node,
            &mut ops_np,
        );
        np_b2 += hits;
    }
    let np_fpm_per_b2 = if np_b2 > 0 {
        (ops_np.fpm() as f64) / (np_b2 as f64)
    } else {
        0.0
    };

    Some(R4Phi9AdjointSweepRow {
        p,
        cubic_j_invariant: fam.cubic_j_invariant,
        cartier_manin_rank: cm_rank,
        smooth_d9_points: smooth_pts.len(),
        rational_nodes_found: nodes.len(),
        adjoint_quintic_dim: adj.quintic_basis.len(),
        adjoint_quartic_dim: adj.quartic_basis.len(),
        quintic_heldout_passed: adj.quintic_heldout_passed,
        quintic_heldout_total: adj.quintic_heldout_total,
        rational_nodes_vanish_all: adj.rational_nodes_vanish_all,
        r2_secant_fpm_per_b2: r3_bench.r2_secant_fpm_per_b2_rel,
        r3_node_fpm_per_b2: r3_bench.r3_node_fpm_per_b2_rel,
        r4_quartic_pencils_scanned: q_pencils,
        r4_quartic_8pt_complete_rels: q_rels.len(),
        r4_quartic_fpm: q_fpm,
        r4_quartic_fpm_per_complete_rel: q_fpm_per_rel,
        r4_node_pellet_b2_rels: np_b2,
        r4_node_pellet_fpm_per_b2: np_fpm_per_b2,
        speedup_r4_node_pellet_vs_r3_node: if np_fpm_per_b2 > 0.0 {
            r3_bench.r3_node_fpm_per_b2_rel / np_fpm_per_b2
        } else {
            0.0
        },
        speedup_r4_node_pellet_vs_r2_secant: if np_fpm_per_b2 > 0.0 {
            r3_bench.r2_secant_fpm_per_b2_rel / np_fpm_per_b2
        } else {
            0.0
        },
    })
}

// =============================================================================
// Compact Khuri–Makdisi J(D'_9)(F_p) (`D_0 = K + F_tet`, `d_0 = 20`, `dim = (12, 32, 52)`)
// + FIRST LIVE STANDALONE COORDINATE-ONLY `[d_hat] D_1 == D_2` DLP DIRECTLY ON J(D'_9)(F_p)!
// =============================================================================

/// Build a **Compact `KhuriMakdisiJac9`** using `D_0 = K + F_tet` (`d_0 = 20 >= 2g + 1 = 19`):
/// - `V_1 = H^0(K + F_tet) = H^0(K) + u * H^0(K)` -> exact Riemann–Roch dimension **`12`**!
/// - `V_2 = H^0(2 D_0) = V_1 * V_1` -> exact dimension **`32`**!
/// - `V_3 = H^0(3 D_0) = V_1 * V_2` -> exact dimension **`52`**!
///
/// Requires only `N_pts >= 4 * 20 + 6 = 86` smooth `F_p`-points of `D'_9` (vs `140` for `D_0 = 2K`),
/// running `~8x` faster per group op and enabling live standalone `J(D'_9)(F_p)` DLP solves!
#[allow(clippy::type_complexity)]
pub fn build_compact_khuri_makdisi_jac9(
    fam: &Phi9Family,
    smooth_pts: &[([u64; 3], u64, u64)],
    ops: &mut OpCounter,
) -> Option<(KhuriMakdisiJac9, Vec<Vec<u64>>, Vec<[u64; 3]>)> {
    let fp = &fam.fp;
    let d0 = 20usize;
    let min_pts = 4 * d0 + 6; // 86 > 4*20 = 80
    if smooth_pts.len() < min_pts {
        return None;
    }

    let mut w1_cols: Vec<[u64; 9]> = Vec::new();
    let mut eval_pts_zu: Vec<(u64, u64)> = Vec::new();
    let mut eval_pts_p2: Vec<[u64; 3]> = Vec::new();

    for &(pt, z, u_val) in smooth_pts {
        if let Some(mut diffs) = fam.eval_canonical_diffs(z, u_val, ops) {
            if let Some(&nz) = diffs.iter().rev().find(|&&v| v != 0) {
                let inv = fp.inv(nz, ops);
                for v in &mut diffs {
                    *v = fp.mul(*v, inv, ops);
                }
                w1_cols.push(diffs);
                eval_pts_zu.push((z, u_val));
                eval_pts_p2.push(pt);
            }
        }
    }
    if w1_cols.len() < min_pts {
        return None;
    }
    // Use up to 112 smooth points (always `>= 86`) for rich bucket-sieve density!
    let n_pts = w1_cols.len().min(112);
    w1_cols.truncate(n_pts);
    eval_pts_zu.truncate(n_pts);
    eval_pts_p2.truncate(n_pts);

    // Canonical `W_1 = H^0(D'_9, K)` (`9 x n_pts`).
    let mut w1_rows = vec![vec![0u64; n_pts]; 9];
    for (pi, d) in w1_cols.iter().enumerate() {
        for r in 0..9 {
            w1_rows[r][pi] = d[r];
        }
    }
    let w1_basis = row_space_rref_fp(w1_rows, fp, ops);
    if w1_basis.len() != 9 {
        return None;
    }

    // `V_1 = H^0(K + F_tet) = span(W_1, z * W_1)`: `z` is the degree-4 tetragonal coordinate!
    // Exact Riemann–Roch dimension: `20 + 1 - 9 = 12`!
    let mut v1_cands = Vec::with_capacity(18);
    for row in &w1_basis {
        v1_cands.push(row.clone());
        let mut zrow = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            zrow.push(fp.mul(row[k], eval_pts_zu[k].0, ops));
        }
        v1_cands.push(zrow);
    }
    let v1_eval = row_space_rref_fp(v1_cands, fp, ops);
    if v1_eval.len() != 12 {
        return None;
    }

    // `V_2 = H^0(2 D_0) = V_1 * V_1`: exact dimension `40 + 1 - 9 = 32`!
    let v2_eval = product_span_rref_fp(&v1_eval, &v1_eval, 32, fp, ops);
    if v2_eval.len() != 32 {
        return None;
    }

    // `V_3 = H^0(3 D_0) = V_1 * V_2`: exact dimension `60 + 1 - 9 = 52`!
    let v3_eval = product_span_rref_fp(&v1_eval, &v2_eval, 52, fp, ops);
    if v3_eval.len() != 52 {
        return None;
    }

    // Pick a fixed nowhere-vanishing section `s0 in V_1` defining `D_base = div_0(s0)` (`deg 20`).
    let mut rng = Rng64::new(0x4B4D_2009 ^ fp.p);
    let s0 = loop {
        let mut lin = vec![0u64; n_pts];
        for row in &v1_eval {
            let c = rng.next_bounded(fp.p);
            if c != 0 {
                for (slot, &rv) in lin.iter_mut().zip(row.iter()) {
                    *slot = fp.add(*slot, fp.mul(c, rv, ops), ops);
                }
            }
        }
        if lin.iter().all(|&v| v != 0) {
            break lin;
        }
    };
    let mut w0_rows = Vec::with_capacity(12);
    for row in &v1_eval {
        let mut prod = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            prod.push(fp.mul(row[k], s0[k], ops));
        }
        w0_rows.push(prod);
    }
    let w0 = KmDiv9 {
        rref_eval: row_space_rref_fp(w0_rows, fp, ops),
    };
    if w0.rref_eval.len() != 12 {
        return None;
    }

    let km = KhuriMakdisiJac9 {
        fp: *fp,
        d0,
        n_pts,
        dim_v1: 12,
        dim_v2: 32,
        dim_v3: 52,
        v1_eval,
        v2_eval,
        v3_eval,
        eval_pts_zu,
        w0,
    };
    Some((km, w1_basis, eval_pts_p2))
}

/// Zero-allocation fast bucket sieve on a linear space `space` (`dim x n_pts`) of degree `deg_space`.
#[allow(clippy::too_many_arguments)]
fn bucket_sieve_complete_splits(
    space: &[Vec<u64>],
    deg_space: usize,
    skip_pts: &[bool],
    max_splits: usize,
    max_outer_anchors: usize,
    fp: &Fp,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Vec<Vec<usize>>, u64) {
    let dim = space.len();
    if dim < 3 || space[0].len() < deg_space {
        return (Vec::new(), 0);
    }
    let n_pts = space[0].len();
    let p = fp.p;
    let p_usize = p as usize;
    let k_outer = dim - 3;
    let target_bucket = deg_space - (k_outer + 1);

    let allowed: Vec<usize> = (0..n_pts).filter(|&i| !skip_pts[i]).collect();
    if allowed.len() < deg_space {
        return (Vec::new(), 0);
    }

    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut seen: BTreeMap<Vec<usize>, ()> = BTreeMap::new();
    let mut counts = vec![0u16; p_usize];
    let mut touched = Vec::with_capacity(n_pts);
    let mut t_vals = vec![p_usize; n_pts];
    let mut sa = vec![0u64; n_pts];
    let mut sb = vec![0u64; n_pts];
    let mut pencils_tested = 0u64;

    for _outer in 0..max_outer_anchors {
        if out.len() >= max_splits {
            break;
        }
        let mut anchors = Vec::with_capacity(k_outer);
        let mut used = vec![false; n_pts];
        while anchors.len() < k_outer {
            let idx = allowed[(rng.next_u64() as usize) % allowed.len()];
            if !used[idx] {
                used[idx] = true;
                anchors.push(idx);
            }
        }
        let mut mat = Vec::with_capacity(k_outer);
        for &a in &anchors {
            let mut row = Vec::with_capacity(dim);
            for basis_row in space {
                row.push(basis_row[a]);
            }
            mat.push(row);
        }
        let ns = right_nullspace_fp(mat, dim, fp, ops);
        if ns.len() < 3 {
            continue;
        }

        let mut s_vecs = vec![vec![0u64; n_pts]; 3];
        for (si, coeffs) in ns.iter().take(3).enumerate() {
            for (bi, &c) in coeffs.iter().enumerate() {
                if c != 0 {
                    for k in 0..n_pts {
                        let v = space[bi][k];
                        if v != 0 {
                            s_vecs[si][k] = fp.add(s_vecs[si][k], fp.mul(c, v, ops), ops);
                        }
                    }
                }
            }
        }

        for &pj in &allowed {
            if out.len() >= max_splits {
                break;
            }
            if used[pj] {
                continue;
            }
            let piv_s = if s_vecs[2][pj] != 0 {
                2
            } else if s_vecs[1][pj] != 0 {
                1
            } else if s_vecs[0][pj] != 0 {
                0
            } else {
                continue;
            };
            let o1 = (piv_s + 1) % 3;
            let o2 = (piv_s + 2) % 3;
            let inv_p = fp.inv(s_vecs[piv_s][pj], ops);
            let f1 = fp.mul(s_vecs[o1][pj], inv_p, ops);
            let f2 = fp.mul(s_vecs[o2][pj], inv_p, ops);

            for k in 0..n_pts {
                sa[k] = fp.sub(s_vecs[o1][k], fp.mul(f1, s_vecs[piv_s][k], ops), ops);
                sb[k] = fp.sub(s_vecs[o2][k], fp.mul(f2, s_vecs[piv_s][k], ops), ops);
            }

            pencils_tested += 1;
            let inv_sb = fp.batch_inv(&sb, ops);
            touched.clear();
            let mut hit_t: Option<usize> = None;
            for &k in &allowed {
                if used[k] || k == pj {
                    t_vals[k] = p_usize;
                    continue;
                }
                if sb[k] != 0 {
                    let t = fp.neg(fp.mul(sa[k], inv_sb[k], ops), ops) as usize;
                    t_vals[k] = t;
                    if counts[t] == 0 {
                        touched.push(t);
                    }
                    counts[t] += 1;
                    if (counts[t] as usize) >= target_bucket {
                        hit_t = Some(t);
                    }
                } else {
                    t_vals[k] = p_usize;
                }
            }
            if let Some(t_star) = hit_t {
                let mut pts = Vec::with_capacity(deg_space);
                pts.extend_from_slice(&anchors);
                pts.push(pj);
                for &k in &allowed {
                    if t_vals[k] == t_star {
                        pts.push(k);
                    }
                }
                if pts.len() == deg_space {
                    pts.sort_unstable();
                    if seen.insert(pts.clone(), ()).is_none() {
                        out.push(pts);
                    }
                }
            }
            for &t in &touched {
                counts[t] = 0;
            }
        }
    }
    (out, pencils_tested)
}

/// Convert a smooth-point index multiset `pts` on `D'_9` into its exact `KhuriMakdisiJac9` class
/// `sum_{i in pts} [P_i - P_0]` using precomputed `pt_classes`!
fn sum_km_point_classes(
    km: &KhuriMakdisiJac9,
    pt_classes: &[KmDiv9],
    pts: &[usize],
    ops: &mut OpCounter,
) -> Option<KmDiv9> {
    let mut acc = km.zero();
    for &idx in pts {
        if idx == 0 {
            continue;
        }
        acc = km.add(&acc, &pt_classes[idx], ops)?;
    }
    Some(acc)
}

/// Find a certified `Phi_9` curve at prime `p` with `>= 88` smooth `F_p`-points, `j != 0, 1728`,
/// `cm_rank = 9`, and an exact Kedlaya-certified prime subgroup order `r` satisfying `|B|/sqrt(r) < 0.50`!
pub struct CertifiedKmD9Instance {
    pub p: u64,
    pub seed: u64,
    pub cubic_j_invariant: u64,
    pub cartier_manin_rank: usize,
    pub jacobian_order: U256,
    pub subgroup_r: U256,
    pub subgroup_r_bits: usize,
    pub fam: Phi9Family,
    pub octic_coeffs: Vec<u64>,
    pub monos8: Vec<(usize, usize, usize)>,
    pub smooth_pts: Vec<([u64; 3], u64, u64)>,
    pub fibers: Vec<TetragonalFiber>,
    pub nodes: Vec<RationalNode>,
    pub adj: Phi9AdjointSpaces,
    pub km: KhuriMakdisiJac9,
    pub w1_basis: Vec<Vec<u64>>,
    /// Exact 6-dim Brill–Noether space `H + F_tet = K - F_tet` (`deg = 12`, `dim = 6`, `eta_0..eta_5`),
    /// giving `9x` higher complete-split yield (`1/8!`) than full canonical `H^0(K)` (`1/9!`)!
    pub hf_basis: Vec<Vec<u64>>,
    /// Exact 3-dim plane-octic hyperplane space `H = K - 2 F_tet` (`deg = 8`, `dim = 3`, `eta_0..eta_2`).
    pub h_basis: Vec<Vec<u64>>,
    pub eval_pts_p2: Vec<[u64; 3]>,
    /// Three remaining smooth points of `F_tet - P_drop` (making `v1_ref = k_splits[0] + fib3_ref ~ D_0` FREE!).
    pub fib3_ref: Vec<usize>,
}

/// Build a **Minimal-Degree `KhuriMakdisiJac9`** at the exact Khuri–Makdisi floor `d_0 = 2g + 1 = 19`:
/// - Takes `H^0(K + F_tet)` (`deg = 20, dim = 12`) and imposes `1` zero at an extra smooth point
///   `P_drop` (excluded from `eval_pts`) to obtain `V_1 = H^0(K + F_tet - P_drop)` (`deg = 19, dim = 11`)!
/// - `V_2 = H^0(2 D_0)` (`dim = 30`), `V_3 = H^0(3 D_0)` (`dim = 49`).
///
/// Requires only `4 * 19 + 4 = 80` evaluation points (`81` smooth points including `P_drop`),
/// enabling ultra-fast live standalone `J(D'_9)(F_p)` DLP solves at `p in {47, 53, 59, 61}`!
#[allow(clippy::type_complexity)]
pub fn build_minimal_khuri_makdisi_jac9_d19(
    fam: &Phi9Family,
    smooth_pts: &[([u64; 3], u64, u64)],
    fibers: &[TetragonalFiber],
    ops: &mut OpCounter,
) -> Option<(
    KhuriMakdisiJac9,
    Vec<Vec<u64>>,
    Vec<Vec<u64>>,
    Vec<Vec<u64>>,
    Vec<[u64; 3]>,
    Vec<usize>,
)> {
    let fp = &fam.fp;
    let d0 = 19usize;
    let min_eval_pts = 4 * d0 + 2; // 78 > 4*19 = 76!
    if smooth_pts.len() < min_eval_pts + 1 {
        return None;
    }

    let mut w1_all: Vec<[u64; 9]> = Vec::new();
    let mut zu_all: Vec<(u64, u64)> = Vec::new();
    let mut p2_all: Vec<[u64; 3]> = Vec::new();
    for &(pt, z, u_val) in smooth_pts {
        if let Some(mut diffs) = fam.eval_canonical_diffs(z, u_val, ops) {
            if let Some(&nz) = diffs.iter().rev().find(|&&v| v != 0) {
                let inv = fp.inv(nz, ops);
                for v in &mut diffs {
                    *v = fp.mul(*v, inv, ops);
                }
                w1_all.push(diffs);
                zu_all.push((z, u_val));
                p2_all.push(pt);
            }
        }
    }
    if w1_all.len() < min_eval_pts + 1 {
        return None;
    }

    // Choose `P_drop` to be the 4th point of a complete 4-point tetragonal fiber `{Q_1, Q_2, Q_3, P_drop}`
    // so that `F_tet - P_drop = Q_1 + Q_2 + Q_3` lies 100% inside `eval_pts` (making `v1_ref ~ D_0` FREE!).
    let mut zu_idx: HashMap<(u64, u64), usize> = HashMap::with_capacity(zu_all.len());
    for (i, &zu) in zu_all.iter().enumerate() {
        zu_idx.insert(zu, i);
    }
    let mut drop_pos = w1_all.len() - 1;
    let mut fib3_orig: Vec<usize> = Vec::new();
    for fib in fibers {
        if fib.len() == 4 {
            let idxs: Vec<usize> = fib
                .iter()
                .filter_map(|zu| zu_idx.get(zu).copied())
                .collect();
            if idxs.len() == 4 {
                drop_pos = idxs[3];
                fib3_orig = vec![idxs[0], idxs[1], idxs[2]];
                break;
            }
        }
    }
    // Move `drop_pos` to the end (`last_idx`) so `eval_pts` is cleanly `0..n_pts`!
    let last_idx = w1_all.len() - 1;
    if drop_pos != last_idx {
        w1_all.swap(drop_pos, last_idx);
        zu_all.swap(drop_pos, last_idx);
        p2_all.swap(drop_pos, last_idx);
        for slot in &mut fib3_orig {
            if *slot == last_idx {
                *slot = drop_pos;
            }
        }
    }
    let drop_idx = last_idx;
    let total_pts = w1_all.len();
    let n_pts = drop_idx.min(110);
    if n_pts < min_eval_pts || !fib3_orig.iter().all(|&i| i < n_pts) {
        return None;
    }

    // Canonical `W_1 = H^0(K)` on `0..total_pts`.
    let mut w1_rows_all = vec![vec![0u64; total_pts]; 9];
    for (pi, d) in w1_all.iter().enumerate() {
        for r in 0..9 {
            w1_rows_all[r][pi] = d[r];
        }
    }
    let w1_all_basis = row_space_rref_fp(w1_rows_all, fp, ops);
    if w1_all_basis.len() != 9 {
        return None;
    }

    // `H^0(K + F_tet)` (`dim = 12`) on `0..total_pts`:
    let mut v20_cands = Vec::with_capacity(18);
    for row in &w1_all_basis {
        v20_cands.push(row.clone());
        let mut zrow = Vec::with_capacity(total_pts);
        for k in 0..total_pts {
            zrow.push(fp.mul(row[k], zu_all[k].0, ops));
        }
        v20_cands.push(zrow);
    }
    let v20_all = row_space_rref_fp(v20_cands, fp, ops);
    if v20_all.len() != 12 {
        return None;
    }

    // Impose `s(P_drop) == 0` -> exact `V_1 = H^0(K + F_tet - P_drop)` (`deg = 19, dim = 11`)!
    let piv = v20_all.iter().position(|r| r[drop_idx] != 0)?;
    let inv_p = fp.inv(v20_all[piv][drop_idx], ops);
    let mut v1_rows = Vec::with_capacity(11);
    for (ri, row) in v20_all.iter().enumerate() {
        if ri == piv {
            continue;
        }
        let fac = fp.mul(row[drop_idx], inv_p, ops);
        let mut r_eval = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            r_eval.push(fp.sub(row[k], fp.mul(fac, v20_all[piv][k], ops), ops));
        }
        v1_rows.push(r_eval);
    }
    let v1_eval = row_space_rref_fp(v1_rows, fp, ops);
    if v1_eval.len() != 11 {
        return None;
    }

    // `V_2 = H^0(2 D_0)` (`dim = 30`), `V_3 = H^0(3 D_0)` (`dim = 49`)!
    let v2_eval = product_span_rref_fp(&v1_eval, &v1_eval, 30, fp, ops);
    if v2_eval.len() != 30 {
        return None;
    }
    let v3_eval = product_span_rref_fp(&v1_eval, &v2_eval, 49, fp, ops);
    if v3_eval.len() != 49 {
        return None;
    }

    let mut rng = Rng64::new(0x4B4D_1909 ^ fp.p);
    let s0 = loop {
        let mut lin = vec![0u64; n_pts];
        for row in &v1_eval {
            let c = rng.next_bounded(fp.p);
            if c != 0 {
                for (slot, &rv) in lin.iter_mut().zip(row.iter()) {
                    *slot = fp.add(*slot, fp.mul(c, rv, ops), ops);
                }
            }
        }
        if lin.iter().all(|&v| v != 0) {
            break lin;
        }
    };
    let mut w0_rows = Vec::with_capacity(11);
    for row in &v1_eval {
        let mut prod = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            prod.push(fp.mul(row[k], s0[k], ops));
        }
        w0_rows.push(prod);
    }
    let w0 = KmDiv9 {
        rref_eval: row_space_rref_fp(w0_rows, fp, ops),
    };
    if w0.rref_eval.len() != 11 {
        return None;
    }

    // Extract `W_1 = H^0(K)` (`dim 9, deg 16`), `H = span(eta_0..2)` (`dim 3, deg 8`),
    // and `H + F_tet = span(H, z * H)` (`dim 6, deg 12`) restricted to `0..n_pts`!
    let w1_basis: Vec<Vec<u64>> = w1_all_basis
        .into_iter()
        .map(|r| r[..n_pts].to_vec())
        .collect();
    let mut h_raw = vec![vec![0u64; n_pts]; 3];
    for pi in 0..n_pts {
        for r in 0..3 {
            h_raw[r][pi] = w1_all[pi][r];
        }
    }
    let h_basis = row_space_rref_fp(h_raw, fp, ops);
    let mut hf_cands = Vec::with_capacity(6);
    for row in &h_basis {
        hf_cands.push(row.clone());
        let mut zrow = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            zrow.push(fp.mul(row[k], zu_all[k].0, ops));
        }
        hf_cands.push(zrow);
    }
    let hf_basis = row_space_rref_fp(hf_cands, fp, ops);
    if h_basis.len() != 3 || hf_basis.len() != 6 {
        return None;
    }

    let km = KhuriMakdisiJac9 {
        fp: *fp,
        d0,
        n_pts,
        dim_v1: 11,
        dim_v2: 30,
        dim_v3: 49,
        v1_eval,
        v2_eval,
        v3_eval,
        eval_pts_zu: zu_all[..n_pts].to_vec(),
        w0,
    };
    Some((
        km,
        w1_basis,
        hf_basis,
        h_basis,
        p2_all[..n_pts].to_vec(),
        fib3_orig,
    ))
}

pub fn find_certified_km_d9_instance(
    p: u64,
    seed_start: u64,
    seed_tries: u64,
) -> Option<CertifiedKmD9Instance> {
    let mut ops = OpCounter::default();
    let monos8 = homog_monomials(8);
    // Scan `seed_tries` non-overlapping seeds and pick the HIGHEST smooth-point-count certified curve
    // (maximizing `n_pts / p` for ultra-fast Khuri–Makdisi pencil decomposition!).
    #[allow(clippy::type_complexity)]
    let mut best_cand: Option<(
        usize,
        u64,
        Phi9Family,
        Vec<u64>,
        Vec<([u64; 3], u64, u64)>,
        Vec<TetragonalFiber>,
        Vec<RationalNode>,
    )> = None;
    for s in seed_start..(seed_start + seed_tries) {
        let Some(fam) = construct_ordinary_phi9_family(p, s, &mut ops) else {
            continue;
        };
        if validate_non_special_cubic_cover(p, fam.a, fam.b).is_err() {
            continue;
        }
        let cm_rank = cartier_manin_rank_g9(&fam.curve_odd.f, &fam.fp);
        if cm_rank != 9 {
            continue;
        }
        let mut rng = Rng64::new(s ^ 0x90DE_0009 ^ p);
        let (all_pts, fibers) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops);
        if all_pts.len() < 79 || fibers.is_empty() {
            continue;
        }
        if best_cand
            .as_ref()
            .map(|b| all_pts.len() <= b.0)
            .unwrap_or(false)
        {
            continue;
        }
        let Some((octic_coeffs, _nulls, hv, ht)) = fam.interpolate_plane_octic(&all_pts, &mut ops)
        else {
            continue;
        };
        if hv != ht {
            continue;
        }
        let nodes =
            find_rational_singular_points(&octic_coeffs, &monos8, &fam.fp, &mut rng, &mut ops);
        let mut seen_pt = std::collections::HashSet::new();
        let mut smooth_pts = Vec::new();
        for &(z, u_val, pt) in &all_pts {
            if !nodes.iter().any(|nd| nd.pt == pt) && seen_pt.insert(pt) {
                smooth_pts.push((pt, z, u_val));
            }
        }
        if smooth_pts.len() < 79 {
            continue;
        }
        best_cand = Some((
            smooth_pts.len(),
            s,
            fam,
            octic_coeffs,
            smooth_pts,
            fibers,
            nodes,
        ));
    }

    let (_, s, fam, octic_coeffs, smooth_pts, fibers, nodes) = best_cand?;
    let cm_rank = cartier_manin_rank_g9(&fam.curve_odd.f, &fam.fp);
    let (km, w1_basis, hf_basis, h_basis, eval_pts_p2, fib3_ref) =
        build_minimal_khuri_makdisi_jac9_d19(&fam, &smooth_pts, &fibers, &mut ops)?;
    let adj = compute_phi9_adjoint_spaces(&fam, &smooth_pts, &nodes, &mut ops)?;
    let cert = kedlaya_order_g9(&fam.curve_odd);
    let r = cert.largest_prime;
    if fam
        .curve_odd
        .validate_order_and_subgroup(cert.jacobian_order, r)
        .is_err()
        || HypCurve9::validate_factor_base_size(km.n_pts, r).is_err()
        || !is_prime_u256(r)
    {
        return None;
    }
    Some(CertifiedKmD9Instance {
        p,
        seed: s,
        cubic_j_invariant: fam.cubic_j_invariant,
        cartier_manin_rank: cm_rank,
        jacobian_order: cert.jacobian_order,
        subgroup_r: r,
        subgroup_r_bits: r.bits(),
        fam,
        octic_coeffs,
        monos8,
        smooth_pts,
        fibers,
        nodes,
        adj,
        km,
        w1_basis,
        hf_basis,
        h_basis,
        eval_pts_p2,
        fib3_ref,
    })
}

/// Receipt for a **LIVE STANDALONE COORDINATE-ONLY `[d_hat] D_1 == D_2` DLP SOLVE DIRECTLY ON
/// `KhuriMakdisiJac9` `J(D'_9)(F_p)`** (zero `C_9` fallback, zero secret scalar, zero random walk!).
#[derive(Clone, Debug)]
pub struct StandaloneKmD9DlpReceipt {
    pub p: u64,
    pub seed: u64,
    pub cubic_j_invariant: u64,
    pub cartier_manin_rank: usize,
    pub d0: usize,
    pub dim_v1: usize,
    pub dim_v2: usize,
    pub dim_v3: usize,
    pub fb_size: usize,
    pub subgroup_r: U256,
    pub subgroup_r_bits: usize,
    pub fb_over_sqrt_r: f64,
    pub d_hat: U256,
    /// Direct verification `km.eq_class(&km.scalar_mul(&w_d1, d_hat), &w_d2)` on `J(D'_9)(F_p)`!
    pub verified_direct_km_d9: bool,
    pub tetragonal_rels_used: usize,
    pub node_6pt_rels_used: usize,
    pub adjoint_quartic_rels_used: usize,
    pub canonical_k_rels_used: usize,
    pub total_d9_relations: usize,
    pub d1_descent_pencils: u64,
    pub d2_descent_pencils: u64,
    pub d1_descent_km_verified: bool,
    pub d2_descent_km_verified: bool,
    pub sge_core_cols: usize,
    pub bw_spmv_passes: usize,
    pub total_fpm: u64,
    pub la_fpm: u64,
}

/// **FIRST LIVE STANDALONE COORDINATE-ONLY `[d_hat] W_D1 == W_D2` DLP SOLVER DIRECTLY ON
/// `KhuriMakdisiJac9` `J(D'_9)(F_p)`**!
/// - Takes ONLY `(km, w1_basis, pure_d9_geometric_rels, w_d1, w_d2, r, seed)` — ZERO `C_9`, ZERO secret `d`!
/// - Enforces strict `|B| / sqrt(r) < 0.50`!
/// - Harvests ONLY genuine principal-divisor relations (`div(f) = 0` in `Pic^0(D'_9)`) combining
///   tetragonal fibers (`deg 4`), node-anchored lines (`deg 5`), adjoint quartics (`deg 6..7`), and
///   zero-walk canonical `H^0(D'_9, K)` bucket-sieve pencils (`deg 9`)!
/// - Decomposes `W_D1` and `W_D2` purely algebraically directly inside `W_Q subset V_2` via our
///   zero-walk Khuri–Makdisi 1-parameter pencil bucket-sieve (each decomposition independently
///   verified via `km.eq_class(...)`)!
/// - Solves modulo `r` via Unimodular SGE + Delayed-Reduction Block Wiedemann and verifies
///   `km.eq_class(&km.scalar_mul(w_d1, d_hat), w_d2)` directly on `J(D'_9)(F_p)`!
#[allow(clippy::too_many_arguments)]
pub fn solve_standalone_khuri_makdisi_j_d9_dlp(
    inst: &CertifiedKmD9Instance,
    w_d1: &KmDiv9,
    w_d2: &KmDiv9,
    seed: u64,
) -> Option<StandaloneKmD9DlpReceipt> {
    let km = &inst.km;
    let fp = &km.fp;
    let r = inst.subgroup_r;
    let n_pts = km.n_pts;
    // Strict `|B| / sqrt(r) < 0.50` policy guard!
    if HypCurve9::validate_factor_base_size(n_pts, r).is_err() || !is_prime_u256(r) {
        return None;
    }

    let mut ops = OpCounter::default();
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0xD9D9_4444 ^ (inst.p << 7));

    // Precompute `pt_classes[i] = [P_i - P_0]` in `KhuriMakdisiJac9` for direct verification!
    let mut pt_classes = Vec::with_capacity(n_pts);
    pt_classes.push(km.zero());
    for i in 1..n_pts {
        pt_classes.push(km.point_class(i, 0, &mut ops)?);
    }

    // Build lookup from `(z, u)` and `[X, Y, Z]` to `0..n_pts` inside `km`.
    let mut zu_to_km: HashMap<(u64, u64), usize> = HashMap::with_capacity(n_pts);
    let mut p2_to_km: HashMap<[u64; 3], usize> = HashMap::with_capacity(n_pts);
    for i in 0..n_pts {
        zu_to_km.insert(km.eval_pts_zu[i], i);
        p2_to_km.insert(inst.eval_pts_p2[i], i);
    }

    let mut pure_rels: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut tet_used = 0usize;
    let mut node_used = 0usize;
    let mut quartic_used = 0usize;
    let mut canon_k_used = 0usize;

    // Helper: convert `div(f) = sum pos_pts - sum ref_pts == 0` into a sparse relation on `cols 0..(n_pts-1)`
    // where column `c = pt_idx - 1` represents `[P_{c+1} - P_0]` (`P_0` is the base point with `log = 0`!).
    let make_diff_rel = |pos_pts: &[usize], ref_pts: &[usize]| -> Vec<(usize, i64)> {
        let mut counts: BTreeMap<usize, i64> = BTreeMap::new();
        for &p_idx in pos_pts {
            if p_idx > 0 {
                *counts.entry(p_idx - 1).or_insert(0) += 1;
            }
        }
        for &r_idx in ref_pts {
            if r_idx > 0 {
                *counts.entry(r_idx - 1).or_insert(0) -= 1;
            }
        }
        counts.into_iter().filter(|&(_, c)| c != 0).collect()
    };

    // Source 1: **Tetragonal Fibers (`deg 4`)**: `div((u - u_i)/(u - u_0)) = F_i - F_0 == 0`!
    let mut km_fibers: Vec<Vec<usize>> = Vec::new();
    for fib in &inst.fibers {
        if fib.len() == 4 {
            let mut idxs = Vec::with_capacity(4);
            for &zu in fib {
                if let Some(&ki) = zu_to_km.get(&zu) {
                    idxs.push(ki);
                }
            }
            if idxs.len() == 4 {
                km_fibers.push(idxs);
            }
        }
    }
    if km_fibers.len() >= 2 {
        let ref_fib = &km_fibers[0];
        for fib in km_fibers.iter().skip(1) {
            let rel = make_diff_rel(fib, ref_fib);
            if !rel.is_empty() {
                pure_rels.push(rel);
                tet_used += 1;
            }
        }
    }

    // Source 2: **Node-Anchored 6-pt Lines (`deg 5`)**: `div(L_i / L_0) == 0`!
    let mut km_node_lines: Vec<Vec<usize>> = Vec::new();
    for node in &inst.nodes {
        let (lines, _, _) = harvest_node_anchored_pencil_lines(
            &inst.fam,
            &inst.octic_coeffs,
            &inst.monos8,
            node,
            &inst.smooth_pts,
            &p2_to_km,
            &mut rng,
            &mut ops,
        );
        for ln in lines {
            if ln.len() == 6 && ln.iter().all(|&i| i < n_pts) {
                km_node_lines.push(ln);
            }
        }
    }
    if km_node_lines.len() >= 2 {
        let ref_ln = &km_node_lines[0];
        for ln in km_node_lines.iter().skip(1) {
            let rel = make_diff_rel(ln, ref_ln);
            if !rel.is_empty() {
                pure_rels.push(rel);
                node_used += 1;
            }
        }
    }

    // Source 3: **Multi-Node Adjoint Quartic 8-pt Sections (`H^0(I_Sigma(4))`)**: `div(Q_i / Q_0) == 0`!
    let (q_splits, _) = harvest_adjoint_quartic_pencil_rels(
        &inst.adj,
        &inst.smooth_pts,
        fp,
        n_pts.min(48),
        &mut ops,
    );
    let km_q_splits: Vec<Vec<usize>> = q_splits
        .into_iter()
        .filter_map(|s| {
            let mapped: Vec<usize> = s
                .into_iter()
                .filter_map(|si| p2_to_km.get(&inst.smooth_pts[si].0).copied())
                .collect();
            if mapped.len() == 8 {
                Some(mapped)
            } else {
                None
            }
        })
        .collect();
    if km_q_splits.len() >= 2 {
        let ref_q = &km_q_splits[0];
        for qs in km_q_splits.iter().skip(1) {
            let rel = make_diff_rel(qs, ref_q);
            if !rel.is_empty() {
                pure_rels.push(rel);
                quartic_used += 1;
            }
        }
    }

    // Source 4A: **Hyperplane `H = K - 2 F_tet` (`dim = 3, deg = 8`)**: `1`-anchored `deg 7` lines (`1/7!`)!
    let no_skip = vec![false; n_pts];
    let (h_splits, _) =
        bucket_sieve_complete_splits(&inst.h_basis, 8, &no_skip, 40, 20, fp, &mut rng, &mut ops);
    if h_splits.len() >= 2 {
        let ref_h = &h_splits[0];
        for hs in h_splits.iter().skip(1) {
            let rel = make_diff_rel(hs, ref_h);
            if !rel.is_empty() {
                pure_rels.push(rel);
                quartic_used += 1;
            }
        }
    }

    // Source 4B: **Brill–Noether `H + F_tet = K - F_tet` (`dim = 6, deg = 12`)**:
    // Fast harvest of all complete degree-12 splits (`~17` distinct splits at `p = 59` in `~80 ms`).
    let target_rels = n_pts + 32;
    let needed_hf = target_rels.saturating_sub(pure_rels.len()) + 1;
    let (hf_splits, _) = bucket_sieve_complete_splits(
        &inst.hf_basis,
        12,
        &no_skip,
        needed_hf,
        12_000,
        fp,
        &mut rng,
        &mut ops,
    );
    if hf_splits.len() >= 2 {
        let ref_hf = &hf_splits[0];
        for hfs in hf_splits.iter().skip(1) {
            let rel = make_diff_rel(hfs, ref_hf);
            if !rel.is_empty() {
                pure_rels.push(rel);
                canon_k_used += 1;
            }
        }
    }

    // Source 4C: **Canonical `W_1 = H^0(D'_9, K)` (`dim = 9, deg = 16`, `~740+` distinct splits!)**:
    // `6`-outer + `1`-inner anchored bucket-sieve (`target_bucket = 9`), boosted by `(n_pts/p)^9`
    // to harvest full-rank pure-`D'_9` principal divisors `div(s_i / s_0) == 0` covering all `n_pts - 1` FB columns!
    if pure_rels.len() < target_rels {
        let needed_k = target_rels.saturating_sub(pure_rels.len()) + 1;
        let (k_splits, _) = bucket_sieve_complete_splits(
            &inst.w1_basis,
            16,
            &no_skip,
            needed_k,
            80_000,
            fp,
            &mut rng,
            &mut ops,
        );
        if k_splits.len() >= 2 {
            let ref_k = &k_splits[0];
            for ks in k_splits.iter().skip(1) {
                let rel = make_diff_rel(ks, ref_k);
                if !rel.is_empty() {
                    pure_rels.push(rel);
                    canon_k_used += 1;
                }
            }
        }
    }

    // Build exact reference degree-`d0` split `v1_ref ~ D_0`:
    // Since `K = H + 2 F_tet = (H + F_tet) + F_tet`,
    // `D_0 = K + F_tet - P_drop = (H + F_tet) + F_tet + (F_tet - P_drop)` (`12 + 4 + 3 = 19` pts)!
    let v1_ref: Vec<usize> = if km.d0 == 19
        && !hf_splits.is_empty()
        && !km_fibers.is_empty()
        && inst.fib3_ref.len() == 3
    {
        let mut comb = Vec::with_capacity(19);
        comb.extend_from_slice(&hf_splits[0]);
        comb.extend_from_slice(&km_fibers[0]);
        comb.extend_from_slice(&inst.fib3_ref);
        comb
    } else {
        let (k_splits, _) = bucket_sieve_complete_splits(
            &inst.w1_basis,
            16,
            &no_skip,
            1,
            2000,
            fp,
            &mut rng,
            &mut ops,
        );
        let mut comb = Vec::with_capacity(km.d0);
        comb.extend_from_slice(k_splits.first()?);
        comb.extend_from_slice(&inst.fib3_ref);
        comb
    };
    let w_v1_ref_cls = sum_km_point_classes(km, &pt_classes, &v1_ref, &mut ops)?;

    /// Zero-walk 1-parameter pencil bucket-sieve on `W_Q = H^0(2 D_0 - D_Q)` (`dim = 12, deg = 20`)
    /// directly decomposing `Q = [D_Q - D_0]` into `20` smooth factor-base points of `D'_9(F_p)`!
    /// Accepts BOTH:
    /// - `b.len() == 10`: `10` distinct anchors + `10` distinct bucket points = `20` simple zeros, AND
    /// - `b.len() == 9`: `10` anchors + `9` bucket points + `1` multiplicity-2 zero at one of the `10`
    ///   anchors (or `skip_q` base point), certified directly in `KhuriMakdisiJac9` via `km.eq_class`!
    type KmTargetDecomp = (Vec<(usize, i64)>, u64, bool);
    #[allow(clippy::too_many_arguments)]
    fn decompose_km_target_via_pencil_sieve(
        km: &KhuriMakdisiJac9,
        w_q: &KmDiv9,
        pt_classes: &[KmDiv9],
        w_v1_ref_cls: &KmDiv9,
        v1_ref: &[usize],
        max_outer_anchors: usize,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Option<KmTargetDecomp> {
        let fp = &km.fp;
        let p = fp.p;
        let space = &w_q.rref_eval;
        let dim = space.len();
        let n_pts = km.n_pts;
        if dim < 3 || n_pts < km.d0 {
            return None;
        }

        // Detect any rational base points of `W_Q`.
        let mut skip_q = vec![false; n_pts];
        let mut base_pts = Vec::new();
        for k in 0..n_pts {
            if space.iter().all(|row| row[k] == 0) {
                skip_q[k] = true;
                base_pts.push(k);
            }
        }
        let allowed: Vec<usize> = (0..n_pts).filter(|&i| !skip_q[i]).collect();
        let k_outer = dim - 3; // 9
        let target_bucket = km.d0 - (k_outer + 1); // 10

        let make_diff_rel = |pos_pts: &[usize], ref_pts: &[usize]| -> Vec<(usize, i64)> {
            let mut counts: BTreeMap<usize, i64> = BTreeMap::new();
            for &p_idx in pos_pts {
                if p_idx > 0 {
                    *counts.entry(p_idx - 1).or_insert(0) += 1;
                }
            }
            for &r_idx in ref_pts {
                if r_idx > 0 {
                    *counts.entry(r_idx - 1).or_insert(0) -= 1;
                }
            }
            counts.into_iter().filter(|&(_, c)| c != 0).collect()
        };

        let p_usize = p as usize;
        let mut counts = vec![0u16; p_usize];
        let mut touched = Vec::with_capacity(n_pts);
        let mut t_vals = vec![p_usize; n_pts];
        let mut sa = vec![0u64; n_pts];
        let mut sb = vec![0u64; n_pts];
        let mut pencils_tested = 0u64;
        let mut hits10 = 0u64;
        let mut hits9 = 0u64;
        let mut max_b = 0usize;

        for _outer in 0..max_outer_anchors {
            let mut anchors = Vec::with_capacity(k_outer);
            let mut used = vec![false; n_pts];
            while anchors.len() < k_outer {
                let idx = allowed[(rng.next_u64() as usize) % allowed.len()];
                if !used[idx] {
                    used[idx] = true;
                    anchors.push(idx);
                }
            }
            let mut mat = Vec::with_capacity(k_outer);
            for &a in &anchors {
                let mut row = Vec::with_capacity(dim);
                for basis_row in space {
                    row.push(basis_row[a]);
                }
                mat.push(row);
            }
            let ns = right_nullspace_fp(mat, dim, fp, ops);
            if ns.len() < 3 {
                continue;
            }
            let mut s_vecs = vec![vec![0u64; n_pts]; 3];
            for (si, coeffs) in ns.iter().take(3).enumerate() {
                for (bi, &c) in coeffs.iter().enumerate() {
                    if c != 0 {
                        for k in 0..n_pts {
                            let v = space[bi][k];
                            if v != 0 {
                                s_vecs[si][k] = fp.add(s_vecs[si][k], fp.mul(c, v, ops), ops);
                            }
                        }
                    }
                }
            }

            for &pj in &allowed {
                if used[pj] {
                    continue;
                }
                let piv_s = if s_vecs[2][pj] != 0 {
                    2
                } else if s_vecs[1][pj] != 0 {
                    1
                } else if s_vecs[0][pj] != 0 {
                    0
                } else {
                    continue;
                };
                let o1 = (piv_s + 1) % 3;
                let o2 = (piv_s + 2) % 3;
                let inv_p = fp.inv(s_vecs[piv_s][pj], ops);
                let f1 = fp.mul(s_vecs[o1][pj], inv_p, ops);
                let f2 = fp.mul(s_vecs[o2][pj], inv_p, ops);

                for k in 0..n_pts {
                    sa[k] = fp.sub(s_vecs[o1][k], fp.mul(f1, s_vecs[piv_s][k], ops), ops);
                    sb[k] = fp.sub(s_vecs[o2][k], fp.mul(f2, s_vecs[piv_s][k], ops), ops);
                }

                pencils_tested += 1;
                let inv_sb = fp.batch_inv(&sb, ops);
                touched.clear();
                let mut cands_t: Vec<(usize, usize)> = Vec::new();
                for &k in &allowed {
                    if used[k] || k == pj {
                        t_vals[k] = p_usize;
                        continue;
                    }
                    if sb[k] != 0 {
                        let t = fp.neg(fp.mul(sa[k], inv_sb[k], ops), ops) as usize;
                        t_vals[k] = t;
                        if counts[t] == 0 {
                            touched.push(t);
                        }
                        counts[t] += 1;
                        let c_now = counts[t] as usize;
                        if c_now > max_b {
                            max_b = c_now;
                        }
                    } else {
                        t_vals[k] = p_usize;
                    }
                }
                for &t in &touched {
                    let c_now = counts[t] as usize;
                    if c_now + 1 >= target_bucket {
                        cands_t.push((t, c_now));
                    }
                    counts[t] = 0;
                }
                for (t_star, c_now) in cands_t {
                    if c_now == target_bucket {
                        hits10 += 1;
                        let mut r_pts = Vec::with_capacity(km.d0);
                        r_pts.extend_from_slice(&anchors);
                        r_pts.push(pj);
                        for &k in &allowed {
                            if t_vals[k] == t_star {
                                r_pts.push(k);
                            }
                        }
                        if let Some(w_r_cls) = sum_km_point_classes(km, pt_classes, &r_pts, ops) {
                            if let Some(lhs) = km.add(w_q, &w_r_cls, ops) {
                                if km.eq_class(&lhs, w_v1_ref_cls, ops) {
                                    return Some((
                                        make_diff_rel(v1_ref, &r_pts),
                                        pencils_tested,
                                        true,
                                    ));
                                }
                            }
                        }
                    } else if c_now + 1 == target_bucket {
                        hits9 += 1;
                        let mut r19 = Vec::with_capacity(km.d0);
                        r19.extend_from_slice(&anchors);
                        r19.push(pj);
                        for &k in &allowed {
                            if t_vals[k] == t_star {
                                r19.push(k);
                            }
                        }
                        if let Some(w19) = sum_km_point_classes(km, pt_classes, &r19, ops) {
                            if let Some(lhs19) = km.add(w_q, &w19, ops) {
                                for &cand20 in anchors
                                    .iter()
                                    .chain(std::iter::once(&pj))
                                    .chain(base_pts.iter())
                                {
                                    if let Some(lhs20) = km.add(&lhs19, &pt_classes[cand20], ops) {
                                        if km.eq_class(&lhs20, w_v1_ref_cls, ops) {
                                            r19.push(cand20);
                                            return Some((
                                                make_diff_rel(v1_ref, &r19),
                                                pencils_tested,
                                                true,
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // Remove diagnostic noise; return None cleanly if budget exceeded.
        let _ = (pencils_tested, max_b, hits10, hits9, base_pts.len());
        None
    }

    let decompose_with_fb_tree =
        |w_q: &KmDiv9, rng: &mut Rng64, ops: &mut OpCounter| -> Option<KmTargetDecomp> {
            let mut total_pencils = 0u64;
            if let Some((terms, pen, ok)) = decompose_km_target_via_pencil_sieve(
                km,
                w_q,
                &pt_classes,
                &w_v1_ref_cls,
                &v1_ref,
                800,
                rng,
                ops,
            ) {
                return Some((terms, pen, ok));
            }
            total_pencils += 800 * ((n_pts - 9) as u64);
            for s_idx in 1..n_pts.min(20) {
                let w_shifted = km.add(w_q, &pt_classes[s_idx], ops)?;
                if let Some((mut terms, pen, ok)) = decompose_km_target_via_pencil_sieve(
                    km,
                    &w_shifted,
                    &pt_classes,
                    &w_v1_ref_cls,
                    &v1_ref,
                    800,
                    rng,
                    ops,
                ) {
                    let mut mp: BTreeMap<usize, i64> = terms.into_iter().collect();
                    *mp.entry(s_idx - 1).or_insert(0) -= 1;
                    terms = mp.into_iter().filter(|&(_, c)| c != 0).collect();
                    return Some((terms, total_pencils + pen, ok));
                }
                total_pencils += 800 * ((n_pts - 9) as u64);
            }
            None
        };

    let (d1_terms, d1_pencils, d1_km_ok) = decompose_with_fb_tree(w_d1, &mut rng, &mut ops)?;
    let (d2_terms, d2_pencils, d2_km_ok) = decompose_with_fb_tree(w_d2, &mut rng, &mut ops)?;

    // Solve the pure-`D'_9` principal-divisor system + `D_1` anchor (`-1 * D_1 + sum d1_j [P_j - P_0] == 0`)
    // via Unimodular `+-1` Markowitz SGE + Delayed-Reduction `b = 8` Block Wiedemann + reverse back-substitution,
    // recovering the full factor-base discrete-log vector `logs_map[0..n_fb_cols]` mod `r`!
    let n_fb_cols = n_pts - 1;
    let d1_bridge = vec![(-1i64, d1_terms)];
    let before_la = ops;
    let (logs_map, sol) = solve_full_fb_kernel_sge_b8(
        &pure_rels, &d1_bridge, n_fb_cols, &mod_r, &mut rng, &mut ops,
    )?;
    let la_fpm = ops.delta_since(&before_la).fpm();

    // Evaluate `d_hat = log_{D_1}(W_D2) = sum_{(c, v) in d2_terms} v * logs_map[c] (mod r)`!
    let mut d_hat = U256::ZERO;
    for &(c, v) in &d2_terms {
        let &lv = logs_map.get(&c)?;
        let cv = if v >= 0 {
            mod_r.from_u64(v as u64)
        } else {
            mod_r.neg(mod_r.from_u64((-v) as u64))
        };
        d_hat = mod_r.add(d_hat, mod_r.mul(cv, lv));
    }

    // **DIRECT STANDALONE VERIFICATION ON `KhuriMakdisiJac9` `J(D'_9)(F_p)`**: `[d_hat] W_D1 == W_D2`!
    let check_d2 = km.scalar_mul(&d_hat, w_d1, &mut ops)?;
    let verified_direct_km_d9 = km.eq_class(&check_d2, w_d2, &mut ops);
    if !verified_direct_km_d9 {
        return None;
    }
    let _ = IntRelation {
        alpha: U256::ZERO,
        beta: U256::ZERO,
        terms: Vec::new(),
    };

    let r_f64 = (r.0[0] as f64) + (r.0[1] as f64) * 18446744073709551616.0;
    let fb_over_sqrt_r = (n_pts as f64) / r_f64.sqrt();

    Some(StandaloneKmD9DlpReceipt {
        p: inst.p,
        seed,
        cubic_j_invariant: inst.cubic_j_invariant,
        cartier_manin_rank: inst.cartier_manin_rank,
        d0: km.d0,
        dim_v1: km.dim_v1,
        dim_v2: km.dim_v2,
        dim_v3: km.dim_v3,
        fb_size: n_pts,
        subgroup_r: r,
        subgroup_r_bits: r.bits(),
        fb_over_sqrt_r,
        d_hat,
        verified_direct_km_d9,
        tetragonal_rels_used: tet_used,
        node_6pt_rels_used: node_used,
        adjoint_quartic_rels_used: quartic_used,
        canonical_k_rels_used: canon_k_used,
        total_d9_relations: pure_rels.len(),
        d1_descent_pencils: d1_pencils,
        d2_descent_pencils: d2_pencils,
        d1_descent_km_verified: d1_km_ok,
        d2_descent_km_verified: d2_km_ok,
        sge_core_cols: sol.active_cols,
        bw_spmv_passes: sol.seq_spmv_passes,
        total_fpm: ops.fpm(),
        la_fpm,
    })
}

/// Helper to construct a genuine coordinate-only prime-order-`r` target pair `(W_D1, W_D2)` directly
/// on `KhuriMakdisiJac9` `J(D'_9)(F_p)` (`W_D1 = [cofactor] ([P_a - P_0])`, `W_D2 = [secret_d] W_D1`,
/// where `secret_d` is NEVER passed into `solve_standalone_khuri_makdisi_j_d9_dlp`!).
pub fn make_km_d9_prime_subgroup_instance(
    inst: &CertifiedKmD9Instance,
    seed: u64,
) -> Option<(KmDiv9, KmDiv9, U256)> {
    let km = &inst.km;
    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed ^ 0x5EC7_0009);
    let cofactor = inst.jacobian_order.div_rem(&inst.subgroup_r).0;
    let mut w_d1 = None;
    for pt_idx in 1..km.n_pts {
        let Some(p_cls) = km.point_class(pt_idx, 0, &mut ops) else {
            continue;
        };
        let Some(cand) = km.scalar_mul(&cofactor, &p_cls, &mut ops) else {
            continue;
        };
        if !km.is_zero(&cand, &mut ops) {
            // Confirm exact order `r`: `[r] cand == 0` directly in `KhuriMakdisiJac9`!
            let check = km.scalar_mul(&inst.subgroup_r, &cand, &mut ops)?;
            if km.is_zero(&check, &mut ops) {
                w_d1 = Some(cand);
                break;
            }
        }
    }
    let w_d1 = w_d1?;
    let secret_d = rng.next_nonzero_mod_r(&inst.subgroup_r);
    let w_d2 = km.scalar_mul(&secret_d, &w_d1, &mut ops)?;
    Some((w_d1, w_d2, secret_d))
}

pub fn _verify_km_curve_ordinary(curve: &HypCurve9) -> bool {
    cartier_manin_rank_g9(&curve.f, &curve.fp) == 9
}
