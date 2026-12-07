//! Factor-base management (standard `+-1` and `zeta_5` automorphism-folded),
//! Spanning-Tree path-materialized 2LP elimination vs Lead G2-L4 Implicit
//! 2-Core unmaterialized `[A_FB | B_LP]` operator, and sparse Wiedemann mod `r`.

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{fadd, finv, fmul, fneg, fsqr, fsub, FieldTables, OpCount, Rng64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlaceClass {
    /// 2-torsion (`y == 0`) or `zeta_5`-fixed point (`x == 0`), discrete log `0 mod r`.
    ZeroLog,
    /// Factor-base column `col` with scalar multiplier `coeff in 1..r`.
    Base { col: u32, coeff: u64 },
    /// Large-prime vertex `lp_id >= 1` with scalar multiplier `coeff in 1..r`.
    LargePrime { lp_id: u32, coeff: u64 },
}

/// Factor base and large-prime partition over `C_2(F_p)`.
#[derive(Clone, Debug)]
pub struct FactorBase {
    pub p: u64,
    pub r: u64,
    pub num_fb: usize,
    pub num_lp: usize,
    pub zeta5_folded: bool,
    /// Eigenvalue `lambda in F_r^*` of `zeta_5` on `<D_1>`, powers `lambda^0..lambda^4 mod r`.
    pub lambda_powers: [u64; 5],
    ///Representative `(x, y)` for each FB column `0..num_fb` (`y <= (p-1)/2`).
    pub fb_reps: Vec<(u64, u64)>,
    /// Lookup by abscissa `x in 0..p`: `(is_fb, id, orbit_power_k, canonical_y)`.
    /// `id == u32::MAX` means `x` has no non-Weierstrass `F_p` point (or is `x = 0` fixed under `zeta_5`).
    x_lookup: Vec<(bool, u32, u8, u64)>,
}

impl FactorBase {
    /// Construct standard `+-1`-folded factor base of size `max_fb` (`usize::MAX` for Full FB).
    pub fn new_standard(
        curve: &CurveG2,
        r: u64,
        max_fb: usize,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Self {
        let p = curve.p;
        let mut x_lookup = vec![(false, u32::MAX, 0u8, 0u64); p as usize];
        let mut fb_reps = Vec::new();
        let mut num_fb = 0usize;
        let mut num_lp = 0usize;

        for x in 0..p {
            let y2 = curve.eval_f(x, ops);
            if tables.chi[y2 as usize] == 1 {
                let y = tables.sqrt_tab[y2 as usize] as u64;
                if num_fb < max_fb {
                    let col = num_fb as u32;
                    num_fb += 1;
                    fb_reps.push((x, y));
                    x_lookup[x as usize] = (true, col, 0, y);
                } else {
                    num_lp += 1;
                    let lp_id = num_lp as u32;
                    x_lookup[x as usize] = (false, lp_id, 0, y);
                }
            }
        }

        Self {
            p,
            r,
            num_fb,
            num_lp,
            zeta5_folded: false,
            lambda_powers: [1, 1, 1, 1, 1],
            fb_reps,
            x_lookup,
        }
    }

    /// Lead G2-L4: Construct `zeta_5` automorphism-equivariant factor base on `y^2 = x^5 + a`
    /// (`p == 1 mod 5`, `r == 1 mod 5`), folding `5` abscissae (`10` points with `+-1`) per column.
    ///
    /// Discovers `lambda mod r` purely from coordinates `d1` (`[lambda] d1 == zeta_5(d1)`).
    pub fn new_zeta5_folded(
        curve: &CurveG2,
        d1: &DivisorG2,
        r: u64,
        max_fb_orbits: usize,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Result<Self, String> {
        let Some(w_pow) = curve.zeta5_powers else {
            return Err("curve does not support F_p-rational zeta_5 automorphism".into());
        };
        if r <= 5 || r % 5 != 1 {
            return Err(format!(
                "subgroup order r={r} must satisfy r == 1 mod 5 for zeta_5 folding"
            ));
        }

        // Find eigenvalue lambda in F_r^* of order 5 such that [lambda] d1 == apply_zeta5(d1, 1).
        let target_z = curve.apply_zeta5(d1, 1, ops);
        let exp = (r - 1) / 5;
        let mut root5 = 1u64;
        for g_cand in 2..r {
            let c = crate::field::fpow(r, g_cand, exp, ops);
            if c != 1 {
                root5 = c;
                break;
            }
        }
        let mut lambda_opt = None;
        let mut cand = root5;
        for _ in 1..=4 {
            let test_div = curve.harley_scalar_mul(d1, cand, ops);
            if test_div == target_z {
                lambda_opt = Some(cand);
                break;
            }
            cand = fmul(r, cand, root5, ops);
        }
        let lambda = lambda_opt.ok_or_else(|| {
            "d1 is not an eigenvector of zeta_5 in Jac(C_2)[r] (invalid subgroup)".to_string()
        })?;

        let l2 = fsqr(r, lambda, ops);
        let l3 = fmul(r, l2, lambda, ops);
        let l4 = fsqr(r, l2, ops);
        let lambda_powers = [1, lambda, l2, l3, l4];

        let p = curve.p;
        let mut visited = vec![false; p as usize];
        visited[0] = true; // x = 0 is fixed by zeta_5 => log == 0 mod r!
        let mut x_lookup = vec![(false, u32::MAX, 0u8, 0u64); p as usize];
        let mut fb_reps = Vec::new();
        let mut num_fb = 0usize;
        let mut num_lp = 0usize;

        for x0 in 1..p {
            if visited[x0 as usize] {
                continue;
            }
            let mut orb = [0u64; 5];
            for k in 0..5 {
                orb[k] = fmul(p, x0, w_pow[k], ops);
                visited[orb[k] as usize] = true;
            }
            // x0 is the smallest element in its orbit since we scan 1..p in ascending order.
            let y2 = curve.eval_f(x0, ops);
            if tables.chi[y2 as usize] == 1 {
                let y = tables.sqrt_tab[y2 as usize] as u64;
                if num_fb < max_fb_orbits {
                    let col = num_fb as u32;
                    num_fb += 1;
                    fb_reps.push((x0, y));
                    for (k, &xk) in orb.iter().enumerate() {
                        x_lookup[xk as usize] = (true, col, k as u8, y);
                    }
                } else {
                    num_lp += 1;
                    let lp_id = num_lp as u32;
                    for (k, &xk) in orb.iter().enumerate() {
                        x_lookup[xk as usize] = (false, lp_id, k as u8, y);
                    }
                }
            }
        }

        Ok(Self {
            p,
            r,
            num_fb,
            num_lp,
            zeta5_folded: true,
            lambda_powers,
            fb_reps,
            x_lookup,
        })
    }

    #[inline]
    pub fn classify_point(&self, x: u64, y: u64, ops: &mut OpCount) -> PlaceClass {
        if y == 0 {
            return PlaceClass::ZeroLog;
        }
        let (is_fb, id, k, canon_y) = self.x_lookup[x as usize];
        if id == u32::MAX {
            return PlaceClass::ZeroLog;
        }
        debug_assert!(y == canon_y || y + canon_y == self.p);
        let base_c = self.lambda_powers[k as usize];
        let coeff = if y == canon_y {
            base_c
        } else {
            fneg(self.r, base_c, ops)
        };
        if is_fb {
            PlaceClass::Base { col: id, coeff }
        } else {
            PlaceClass::LargePrime { lp_id: id, coeff }
        }
    }

    /// Return all abscissae `(x, canon_y, col, coeff_plus)` covered by the factor base
    /// (for `zeta_5`-folded FB, returns all `5 * num_fb` abscissae so sieving covers full orbits).
    pub fn all_fb_abscissae(&self) -> Vec<(u64, u64, u32, u64)> {
        let mut out = Vec::new();
        for x in 0..self.p {
            let (is_fb, id, k, canon_y) = self.x_lookup[x as usize];
            if is_fb && id != u32::MAX {
                out.push((x, canon_y, id, self.lambda_powers[k as usize]));
            }
        }
        out
    }
}

/// A collected relation over `(X_{FB}, Y_{LP}, d)`:
/// `sum (col, c)*X_col + sum (lp_id, g)*Y_lp + t_coeff * d == rhs (mod r)`.
#[derive(Clone, Debug)]
pub struct RawRelation {
    pub fb_terms: Vec<(u32, u64)>,
    pub lp_terms: Vec<(u32, u64)>,
    pub t_coeff: u64,
    pub rhs: u64,
}

impl RawRelation {
    pub fn from_classified(
        r: u64,
        places: &[PlaceClass],
        t_coeff: u64,
        rhs: u64,
        max_lp: usize,
        ops: &mut OpCount,
    ) -> Option<Self> {
        let mut fb_terms: Vec<(u32, u64)> = Vec::with_capacity(places.len());
        let mut lp_terms: Vec<(u32, u64)> = Vec::with_capacity(2);

        for &pl in places {
            match pl {
                PlaceClass::ZeroLog => {}
                PlaceClass::Base { col, coeff } => {
                    if let Some(existing) = fb_terms.iter_mut().find(|x| x.0 == col) {
                        existing.1 = fadd(r, existing.1, coeff, ops);
                    } else {
                        fb_terms.push((col, coeff));
                    }
                }
                PlaceClass::LargePrime { lp_id, coeff } => {
                    if let Some(existing) = lp_terms.iter_mut().find(|x| x.0 == lp_id) {
                        existing.1 = fadd(r, existing.1, coeff, ops);
                    } else {
                        lp_terms.push((lp_id, coeff));
                    }
                }
            }
        }
        fb_terms.retain(|x| x.1 != 0);
        lp_terms.retain(|x| x.1 != 0);
        if lp_terms.len() > max_lp {
            return None;
        }
        fb_terms.sort_unstable_by_key(|x| x.0);
        lp_terms.sort_unstable_by_key(|x| x.0);
        if fb_terms.is_empty() && lp_terms.is_empty() && t_coeff == 0 {
            return None;
        }
        Some(Self {
            fb_terms,
            lp_terms,
            t_coeff,
            rhs,
        })
    }
}

/// Sparse matrix row `(sorted_col_coeff_pairs, rhs)` modulo `r`.
pub type SparseRow = (Vec<(u32, u64)>, u64);
type TreePathExpr = (Vec<(u32, u64)>, u64);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LpElimMode {
    /// Standard BFS spanning-tree path-materialized 2LP elimination (suffers path-length fill).
    SpanningTree,
    /// Lead G2-L4: Unmaterialized 2-core gain-graph operator `[A_FB | B_LP]`.
    Implicit2Core,
}

#[derive(Clone, Debug, Default)]
pub struct LinalgTelemetry {
    pub raw_relations: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub nnz: usize,
    pub max_row_weight: usize,
    pub avg_row_weight_x100: u64,
    pub wiedemann_attempts: u32,
    pub reduce_ops: OpCount,
    pub wiedemann_ops: OpCount,
}

fn combine_linear_terms(
    r: u64,
    a: &[(u32, u64)],
    scale_a: u64,
    b: &[(u32, u64)],
    scale_b: u64,
    ops: &mut OpCount,
) -> Vec<(u32, u64)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            std::cmp::Ordering::Less => {
                let va = if scale_a == 1 {
                    a[i].1
                } else {
                    fmul(r, a[i].1, scale_a, ops)
                };
                if va != 0 {
                    out.push((a[i].0, va));
                }
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                let vb = if scale_b == 1 {
                    b[j].1
                } else {
                    fmul(r, b[j].1, scale_b, ops)
                };
                if vb != 0 {
                    out.push((b[j].0, vb));
                }
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                let va = if scale_a == 1 {
                    a[i].1
                } else {
                    fmul(r, a[i].1, scale_a, ops)
                };
                let vb = if scale_b == 1 {
                    b[j].1
                } else {
                    fmul(r, b[j].1, scale_b, ops)
                };
                let sum = fadd(r, va, vb, ops);
                if sum != 0 {
                    out.push((a[i].0, sum));
                }
                i += 1;
                j += 1;
            }
        }
    }
    while i < a.len() {
        let va = if scale_a == 1 {
            a[i].1
        } else {
            fmul(r, a[i].1, scale_a, ops)
        };
        if va != 0 {
            out.push((a[i].0, va));
        }
        i += 1;
    }
    while j < b.len() {
        let vb = if scale_b == 1 {
            b[j].1
        } else {
            fmul(r, b[j].1, scale_b, ops)
        };
        if vb != 0 {
            out.push((b[j].0, vb));
        }
        j += 1;
    }
    out
}

/// Eliminate large primes via BFS spanning-tree path substitution (`Baseline-IC-2LP-Tree`).
///
/// For each tree vertex `v`, stores `Y_v == rhs_v - sum alpha_c X_c - t_v d (mod r)`.
pub fn reduce_spanning_tree(
    rels: &[RawRelation],
    num_fb: usize,
    num_lp: usize,
    r: u64,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let tcol_orig = num_fb as u32;
    if num_lp == 0 {
        let mut rows = Vec::with_capacity(rels.len());
        for rel in rels {
            let mut terms = rel.fb_terms.clone();
            if rel.t_coeff != 0 {
                terms.push((tcol_orig, rel.t_coeff));
            }
            rows.push((terms, rel.rhs));
        }
        return peel_columns(&rows, num_fb + 1, tcol_orig, ops);
    }

    let nv = num_lp + 1; // vertex 0 is root with Y_0 = 0
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nv];
    for (idx, rel) in rels.iter().enumerate() {
        match rel.lp_terms.len() {
            0 => {}
            1 => {
                let v = rel.lp_terms[0].0 as usize;
                adj[0].push((v, idx));
                adj[v].push((0, idx));
            }
            2 => {
                let a = rel.lp_terms[0].0 as usize;
                let b = rel.lp_terms[1].0 as usize;
                adj[a].push((b, idx));
                adj[b].push((a, idx));
            }
            _ => {}
        }
    }

    // beta[v] = Some((fb_and_t_terms, rhs_v)) such that Y_v == rhs_v - terms (mod r).
    let mut beta: Vec<Option<TreePathExpr>> = vec![None; nv];
    beta[0] = Some((Vec::new(), 0));
    let mut is_tree_edge = vec![false; rels.len()];
    let mut queue = std::collections::VecDeque::new();
    queue.push_back(0usize);

    while let Some(u) = queue.pop_front() {
        let (bu, rhs_u) = beta[u].clone().expect("visited vertex has beta");
        for &(v, edge_idx) in &adj[u] {
            if beta[v].is_some() {
                continue;
            }
            is_tree_edge[edge_idx] = true;
            let rel = &rels[edge_idx];
            // Relation: base_row + g_u * Y_u + g_v * Y_v == rel.rhs
            // Substitute Y_u = rhs_u - bu:
            // base_row + g_u * rhs_u - g_u * bu + g_v * Y_v == rel.rhs
            // => g_v * Y_v == (rel.rhs - g_u * rhs_u) - (base_row - g_u * bu)
            // Multiply by inv_gv = g_v^{-1}:
            // Y_v == inv_gv*(rel.rhs - g_u * rhs_u) - (inv_gv * base_row - inv_gv * g_u * bu)
            let (gu, gv) = if rel.lp_terms.len() == 1 {
                debug_assert_eq!(u, 0);
                (0u64, rel.lp_terms[0].1)
            } else if rel.lp_terms[0].0 as usize == u {
                (rel.lp_terms[0].1, rel.lp_terms[1].1)
            } else {
                (rel.lp_terms[1].1, rel.lp_terms[0].1)
            };

            let inv_gv = if gv == 1 {
                1
            } else if gv == r - 1 {
                r - 1
            } else {
                finv(r, gv, ops)
            };

            let mut base_terms = rel.fb_terms.clone();
            if rel.t_coeff != 0 {
                base_terms.push((tcol_orig, rel.t_coeff));
            }
            let rhs_num = if gu == 0 || rhs_u == 0 {
                rel.rhs
            } else {
                fsub(r, rel.rhs, fmul(r, gu, rhs_u, ops), ops)
            };
            let rhs_v = if inv_gv == 1 {
                rhs_num
            } else {
                fmul(r, inv_gv, rhs_num, ops)
            };
            let neg_inv_gv_gu = if gu == 0 {
                0
            } else {
                fneg(r, fmul(r, inv_gv, gu, ops), ops)
            };
            let terms_v = if bu.is_empty() || neg_inv_gv_gu == 0 {
                combine_linear_terms(r, &base_terms, inv_gv, &[], 1, ops)
            } else {
                combine_linear_terms(r, &base_terms, inv_gv, &bu, neg_inv_gv_gu, ops)
            };
            beta[v] = Some((terms_v, rhs_v));
            queue.push_back(v);
        }
    }

    let mut cycle_rows: Vec<SparseRow> = Vec::new();
    for (idx, rel) in rels.iter().enumerate() {
        if is_tree_edge[idx] {
            continue;
        }
        if rel
            .lp_terms
            .iter()
            .any(|&(v, _)| beta[v as usize].is_none())
        {
            continue;
        }
        let mut terms = rel.fb_terms.clone();
        if rel.t_coeff != 0 {
            terms.push((tcol_orig, rel.t_coeff));
        }
        let mut rhs = rel.rhs;
        // Substitute each g_v * Y_v = g_v * rhs_v - g_v * terms_v:
        // Move g_v * rhs_v to RHS: rhs <- rhs - g_v * rhs_v, terms <- terms - g_v * terms_v
        for &(v_id, gv) in &rel.lp_terms {
            let (bv, rhs_v) = beta[v_id as usize].as_ref().expect("in tree");
            if *rhs_v != 0 {
                let shift = if gv == 1 {
                    *rhs_v
                } else {
                    fmul(r, gv, *rhs_v, ops)
                };
                rhs = fsub(r, rhs, shift, ops);
            }
            if !bv.is_empty() {
                let neg_gv = fneg(r, gv, ops);
                terms = combine_linear_terms(r, &terms, 1, bv, neg_gv, ops);
            }
        }
        if !terms.is_empty() {
            cycle_rows.push((terms, rhs));
        }
    }

    peel_columns(&cycle_rows, num_fb + 1, tcol_orig, ops)
}

/// Lead G2-L4: Build unmaterialized 2-core operator `[A_FB | B_LP | t_col]` with zero path fill-in.
pub fn reduce_implicit_2core(
    rels: &[RawRelation],
    num_fb: usize,
    num_lp: usize,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let tcol_orig = (num_fb + num_lp) as u32;
    let mut rows = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut terms = Vec::with_capacity(
            rel.fb_terms.len() + rel.lp_terms.len() + usize::from(rel.t_coeff != 0),
        );
        terms.extend_from_slice(&rel.fb_terms);
        for &(lp_id, coeff) in &rel.lp_terms {
            terms.push(((num_fb as u32) + lp_id - 1, coeff));
        }
        if rel.t_coeff != 0 {
            terms.push((tcol_orig, rel.t_coeff));
        }
        if !terms.is_empty() {
            rows.push((terms, rel.rhs));
        }
    }
    peel_columns(&rows, num_fb + num_lp + 1, tcol_orig, ops)
}

/// Iteratively peel weight-0 and weight-1 columns (never peeling `tcol`) to extract the exact 2-core.
pub fn peel_columns(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let mut col_rows: Vec<Vec<u32>> = vec![Vec::new(); ncols];
    let mut weight = vec![0u32; ncols];
    for (ri, (terms, _)) in rows.iter().enumerate() {
        for &(c, _) in terms {
            col_rows[c as usize].push(ri as u32);
            weight[c as usize] += 1;
            ops.fadd += 1;
        }
    }

    let mut alive = vec![true; rows.len()];
    let mut stack: Vec<u32> = (0..(ncols as u32))
        .filter(|&c| weight[c as usize] == 1 && c != tcol)
        .collect();

    while let Some(c) = stack.pop() {
        if weight[c as usize] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c as usize].iter().find(|&&i| alive[i as usize]) else {
            continue;
        };
        alive[ri as usize] = false;
        for &(cc, _) in &rows[ri as usize].0 {
            ops.fadd += 1;
            weight[cc as usize] = weight[cc as usize].saturating_sub(1);
            if weight[cc as usize] == 1 && cc != tcol {
                stack.push(cc);
            }
        }
    }

    let mut remap = vec![u32::MAX; ncols];
    let mut next_col = 0u32;
    for c in 0..ncols {
        if (c as u32) != tcol && weight[c] > 0 {
            remap[c] = next_col;
            next_col += 1;
        }
    }
    remap[tcol as usize] = next_col;
    let new_tcol = next_col;
    let new_ncols = (next_col + 1) as usize;

    let mut out = Vec::new();
    for (ri, (terms, rhs)) in rows.iter().enumerate() {
        if alive[ri] {
            let mut mapped: Vec<(u32, u64)> =
                terms.iter().map(|&(c, v)| (remap[c as usize], v)).collect();
            mapped.sort_unstable_by_key(|x| x.0);
            out.push((mapped, *rhs));
        }
    }
    (out, new_ncols, new_tcol)
}

#[inline]
fn sparse_mat_vec(rows: &[SparseRow], x: &[u64], y: &mut [u64], r: u64, ops: &mut OpCount) {
    let neg1 = r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let mut acc = 0u64;
        for &(c, v) in terms {
            let xv = x[c as usize];
            if xv == 0 {
                continue;
            }
            if v == 1 {
                acc = fadd(r, acc, xv, ops);
            } else if v == neg1 {
                acc = fsub(r, acc, xv, ops);
            } else {
                let prod = fmul(r, v, xv, ops);
                acc = fadd(r, acc, prod, ops);
            }
        }
        y[i] = acc;
    }
}

#[inline]
fn sparse_mat_t_vec(rows: &[SparseRow], y: &[u64], z: &mut [u64], r: u64, ops: &mut OpCount) {
    z.fill(0);
    let neg1 = r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let yv = y[i];
        if yv == 0 {
            continue;
        }
        for &(c, v) in terms {
            if v == 1 {
                z[c as usize] = fadd(r, z[c as usize], yv, ops);
            } else if v == neg1 {
                z[c as usize] = fsub(r, z[c as usize], yv, ops);
            } else {
                let prod = fmul(r, v, yv, ops);
                z[c as usize] = fadd(r, z[c as usize], prod, ops);
            }
        }
    }
}

#[inline]
fn normal_op_apply(
    rows: &[SparseRow],
    diag: &[u64],
    v: &[u64],
    tmp: &mut [u64],
    out: &mut [u64],
    r: u64,
    ops: &mut OpCount,
) {
    sparse_mat_vec(rows, v, tmp, r, ops);
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        *t = fmul(r, *t, di, ops);
    }
    sparse_mat_t_vec(rows, tmp, out, r, ops);
}

/// Berlekamp-Massey minimal polynomial synthesis over `F_r`.
/// Returns `c[0..=L]` with `c[0] == 1` and `sum_{i=0}^L c[i] * s[n - i] == 0 (mod r)` for `n >= L`.
pub fn berlekamp_massey(seq: &[u64], r: u64, ops: &mut OpCount) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_inv = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        let lim = l.min(c.len() - 1);
        for i in 1..=lim {
            let prod = fmul(r, c[i], seq[n - i], ops);
            d = fadd(r, d, prod, ops);
        }
        if d == 0 {
            m += 1;
            continue;
        }
        let coef = fmul(r, d, b_inv, ops);
        let prev_c = c.clone();
        if c.len() < b.len() + m {
            c.resize(b.len() + m, 0);
        }
        for (i, &bv) in b.iter().enumerate() {
            let term = fmul(r, coef, bv, ops);
            c[i + m] = fsub(r, c[i + m], term, ops);
        }
        if 2 * l <= n {
            l = n + 1 - l;
            b = prev_c;
            b_inv = finv(r, d, ops);
            m = 1;
        } else {
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

/// Coordinate sparse Wiedemann on `A^T D A x = A^T D b (mod r)`, returning candidate `x[tcol]`.
pub fn sparse_wiedemann_target_coord(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    r: u64,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<u64> {
    let nr = rows.len();
    if nr < ncols || ncols == 0 {
        return None;
    }
    // Check that tcol actually appears in at least one row.
    if !rows
        .iter()
        .any(|(terms, _)| terms.iter().any(|&(c, _)| c == tcol))
    {
        return None;
    }

    let diag: Vec<u64> = (0..nr).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let mut tmp = vec![0u64; nr];
    for i in 0..nr {
        tmp[i] = fmul(r, rows[i].1, diag[i], ops);
    }
    let mut v = vec![0u64; ncols];
    sparse_mat_t_vec(rows, &tmp, &mut v, r, ops);
    if v.iter().all(|&x| x == 0) {
        return None;
    }

    let seq_len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut w = vec![0u64; ncols];
    let tc = tcol as usize;

    for _ in 0..seq_len {
        seq.push(v[tc]);
        normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, ops);
        std::mem::swap(&mut v, &mut w);
    }

    let c = berlekamp_massey(&seq, r, ops);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }

    // x[tcol] = -c[L]^{-1} * sum_{j=0}^{L-1} c[L - 1 - j] * seq[j] (mod r)
    let mut acc = 0u64;
    for j in 0..l {
        let term = fmul(r, c[l - 1 - j], seq[j], ops);
        acc = fadd(r, acc, term, ops);
    }
    let inv_cl = finv(r, c[l], ops);
    let neg_inv_cl = fneg(r, inv_cl, ops);
    Some(fmul(r, acc, neg_inv_cl, ops))
}

/// Full-vector sparse Wiedemann fallback `A^T D A x = A^T D b (mod r)`.
pub fn sparse_wiedemann_full(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    r: u64,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<u64> {
    let nr = rows.len();
    if nr < ncols || ncols == 0 {
        return None;
    }
    let diag: Vec<u64> = (0..nr).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let mut tmp = vec![0u64; nr];
    for i in 0..nr {
        tmp[i] = fmul(r, rows[i].1, diag[i], ops);
    }
    let mut bp = vec![0u64; ncols];
    sparse_mat_t_vec(rows, &tmp, &mut bp, r, ops);

    let proj: Vec<u64> = (0..ncols).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let seq_len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut v = bp.clone();
    let mut w = vec![0u64; ncols];

    for _ in 0..seq_len {
        let mut s = 0u64;
        for i in 0..ncols {
            let term = fmul(r, proj[i], v[i], ops);
            s = fadd(r, s, term, ops);
        }
        seq.push(s);
        normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, ops);
        std::mem::swap(&mut v, &mut w);
    }

    let c = berlekamp_massey(&seq, r, ops);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }

    let mut acc = vec![0u64; ncols];
    let mut v = bp;
    for j in 0..l {
        let coef = c[l - 1 - j];
        if coef != 0 {
            for i in 0..ncols {
                let term = fmul(r, coef, v[i], ops);
                acc[i] = fadd(r, acc[i], term, ops);
            }
        }
        if j + 1 < l {
            normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, ops);
            std::mem::swap(&mut v, &mut w);
        }
    }
    let sc = fneg(r, finv(r, c[l], ops), ops);
    Some(fmul(r, acc[tcol as usize], sc, ops))
}

/// Reduce relations via `mode` and solve for `d mod r`, verifying `[d_hat] d1 == d2` on `Jac(C_2)`.
#[allow(clippy::too_many_arguments)]
pub fn reduce_and_solve_verified(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    rels: &[RawRelation],
    num_fb: usize,
    num_lp: usize,
    mode: LpElimMode,
    rng: &mut Rng64,
    verify_ops: &mut OpCount,
) -> (Option<u64>, LinalgTelemetry) {
    let mut tel = LinalgTelemetry {
        raw_relations: rels.len(),
        ..LinalgTelemetry::default()
    };

    let (rows, ncols, tcol) = match mode {
        LpElimMode::SpanningTree => {
            reduce_spanning_tree(rels, num_fb, num_lp, r, &mut tel.reduce_ops)
        }
        LpElimMode::Implicit2Core => {
            reduce_implicit_2core(rels, num_fb, num_lp, &mut tel.reduce_ops)
        }
    };

    tel.reduced_rows = rows.len();
    tel.reduced_cols = ncols;
    tel.nnz = rows.iter().map(|(t, _)| t.len()).sum();
    tel.max_row_weight = rows.iter().map(|(t, _)| t.len()).max().unwrap_or(0);
    tel.avg_row_weight_x100 = if rows.is_empty() {
        0
    } else {
        ((tel.nnz as u64) * 100) / (rows.len() as u64)
    };

    if rows.len() < ncols || ncols <= 1 {
        return (None, tel);
    }

    for attempt in 0..2 {
        tel.wiedemann_attempts += 1;
        let cand_opt = if attempt == 0 {
            sparse_wiedemann_target_coord(&rows, ncols, tcol, r, rng, &mut tel.wiedemann_ops)
        } else {
            sparse_wiedemann_full(&rows, ncols, tcol, r, rng, &mut tel.wiedemann_ops)
        };
        if let Some(d_hat) = cand_opt {
            let check = curve.harley_scalar_mul(d1, d_hat, verify_ops);
            if &check == d2 {
                return (Some(d_hat), tel);
            }
        }
    }

    (None, tel)
}
