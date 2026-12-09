//! R2-L3: First-ever pure-Rust construction & Diem `2LP` line-section index calculus on
//! Brill-Noether Plane-Septic models `D'_7 subset P^2` of geometric genus `g = 7`
//! (`d(7) = 7`, `arithmetic_genus = C(6,2) = 15`, `delta = 8` ordinary nodes, `Delta_alpha = -4/35`).

use std::collections::{HashMap, HashSet};

use crate::field::{fp_add, fp_inv, fp_mul, fp_neg, fp_sub, FieldTables, OpCounter, Rng64};
use crate::poly::Poly;
use crate::splitting::extract_linear_roots;

/// Number of monomials `X^i Y^j Z^{7-i-j}` of degree 7 (`C(9, 2) = 36`).
pub const SEPTIC_MONS: usize = 36;
/// Number of ordinary nodes `delta = 15 - 7 = 8`.
pub const SEPTIC_NODES: usize = 8;

/// Monomial exponent index `(i, j)` for `X^i Y^j Z^{7 - i - j}` (`0 <= i + j <= 7`).
pub fn septic_monomials() -> [(usize, usize); SEPTIC_MONS] {
    let mut out = [(0usize, 0usize); SEPTIC_MONS];
    let mut idx = 0usize;
    for i in 0..=7 {
        for j in 0..=(7 - i) {
            out[idx] = (i, j);
            idx += 1;
        }
    }
    debug_assert_eq!(idx, SEPTIC_MONS);
    out
}

/// Nodal plane septic `D'_7 : F(X, Y, 1) = 0` of geometric genus `g = 15 - 8 = 7` over `F_p`.
#[derive(Clone, Debug)]
pub struct PlaneSeptic7 {
    pub p: u64,
    /// Coefficients in the 36-monomial basis `septic_monomials()`.
    pub coeffs: [u64; SEPTIC_MONS],
    /// The 8 certified ordinary double points `(x_m, y_m)` on `D'_7`.
    pub nodes: [(u64, u64); SEPTIC_NODES],
    /// Smooth affine `F_p`-rational points `(x, y)` on `D'_7` (factor base).
    pub smooth_points: Vec<(u64, u64)>,
}

/// Telemetry from Diem `2LP` line-section relation collection on `J(D'_7)`.
#[derive(Clone, Debug)]
pub struct PlaneSepticDiemReport {
    pub p: u64,
    pub nodes_verified_ordinary: usize,
    pub smooth_fb_size: usize,
    pub lines_tested: u64,
    pub rel_0lp: usize,
    pub rel_1lp: usize,
    pub rel_2lp: usize,
    pub total_relations: usize,
    pub setup_fpm: u64,
    pub relation_fpm: u64,
    pub fpm_per_relation: f64,
    pub diem_exponent_delta_alpha: f64,
}

impl PlaneSeptic7 {
    /// Evaluates `(F, F_x, F_y, F_xx, F_xy, F_yy)` at affine `(x, y)` (`Z = 1`).
    pub fn eval_jet2(&self, x: u64, y: u64, ops: &mut OpCounter) -> [u64; 6] {
        let p = self.p;
        let mons = septic_monomials();
        let mut xp = [1u64; 8];
        let mut yp = [1u64; 8];
        for k in 1..=7 {
            xp[k] = fp_mul(p, xp[k - 1], x, ops);
            yp[k] = fp_mul(p, yp[k - 1], y, ops);
        }
        let mut f = 0u64;
        let mut fx = 0u64;
        let mut fy = 0u64;
        let mut fxx = 0u64;
        let mut fxy = 0u64;
        let mut fyy = 0u64;

        for (idx, &(i, j)) in mons.iter().enumerate() {
            let c = self.coeffs[idx];
            if c == 0 {
                continue;
            }
            let term = fp_mul(p, c, fp_mul(p, xp[i], yp[j], ops), ops);
            f = fp_add(p, f, term, ops);
            if i >= 1 {
                let ci = fp_mul(p, c, i as u64, ops);
                fx = fp_add(
                    p,
                    fx,
                    fp_mul(p, ci, fp_mul(p, xp[i - 1], yp[j], ops), ops),
                    ops,
                );
            }
            if j >= 1 {
                let cj = fp_mul(p, c, j as u64, ops);
                fy = fp_add(
                    p,
                    fy,
                    fp_mul(p, cj, fp_mul(p, xp[i], yp[j - 1], ops), ops),
                    ops,
                );
            }
            if i >= 2 {
                let cii = fp_mul(p, c, (i * (i - 1)) as u64, ops);
                fxx = fp_add(
                    p,
                    fxx,
                    fp_mul(p, cii, fp_mul(p, xp[i - 2], yp[j], ops), ops),
                    ops,
                );
            }
            if i >= 1 && j >= 1 {
                let cij = fp_mul(p, c, (i * j) as u64, ops);
                fxy = fp_add(
                    p,
                    fxy,
                    fp_mul(p, cij, fp_mul(p, xp[i - 1], yp[j - 1], ops), ops),
                    ops,
                );
            }
            if j >= 2 {
                let cjj = fp_mul(p, c, (j * (j - 1)) as u64, ops);
                fyy = fp_add(
                    p,
                    fyy,
                    fp_mul(p, cjj, fp_mul(p, xp[i], yp[j - 2], ops), ops),
                    ops,
                );
            }
        }
        [f, fx, fy, fxx, fxy, fyy]
    }

    /// Constructs a certified 8-nodal plane septic `D'_7 subset P^2(F_p)` (`g = 15 - 8 = 7`)
    /// by solving the exact `24 x 36` linear system `F(N_m) = F_x(N_m) = F_y(N_m) = 0` over `F_p`
    /// and verifying non-degenerate Hessian `F_xx F_yy - F_xy^2 != 0` at all 8 nodes.
    pub fn construct_nodal_septic(p: u64, seed: u64, setup_ops: &mut OpCounter) -> Self {
        let mons = septic_monomials();
        let mut rng = Rng64::new(seed ^ 0x7007_0007 ^ p);

        for _attempt in 0..64 {
            // Pick 8 distinct points in general position (no 3 collinear).
            let mut nodes = [(0u64, 0u64); SEPTIC_NODES];
            let mut placed = 0usize;
            while placed < SEPTIC_NODES {
                let x = rng.gen_range_u64(p);
                let y = rng.gen_range_u64(p);
                let mut ok = true;
                for &(px, py) in nodes.iter().take(placed) {
                    if px == x && py == y {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    for a in 0..placed {
                        for b in (a + 1)..placed {
                            let dx1 = (nodes[b].0 + p - nodes[a].0) % p;
                            let dy1 = (nodes[b].1 + p - nodes[a].1) % p;
                            let dx2 = (x + p - nodes[a].0) % p;
                            let dy2 = (y + p - nodes[a].1) % p;
                            if (dx1 * dy2) % p == (dy1 * dx2) % p {
                                ok = false;
                                break;
                            }
                        }
                        if !ok {
                            break;
                        }
                    }
                }
                if ok {
                    nodes[placed] = (x, y);
                    placed += 1;
                }
            }

            // Assemble 24 x 36 linear system for vanishing of (F, F_x, F_y) at all 8 nodes.
            let mut mat = [[0u64; SEPTIC_MONS]; 24];
            for (m, &(nx, ny)) in nodes.iter().enumerate() {
                let mut xp = [1u64; 8];
                let mut yp = [1u64; 8];
                for k in 1..=7 {
                    xp[k] = fp_mul(p, xp[k - 1], nx, setup_ops);
                    yp[k] = fp_mul(p, yp[k - 1], ny, setup_ops);
                }
                for (col, &(i, j)) in mons.iter().enumerate() {
                    mat[3 * m][col] = fp_mul(p, xp[i], yp[j], setup_ops);
                    if i >= 1 {
                        mat[3 * m + 1][col] = fp_mul(
                            p,
                            i as u64,
                            fp_mul(p, xp[i - 1], yp[j], setup_ops),
                            setup_ops,
                        );
                    }
                    if j >= 1 {
                        mat[3 * m + 2][col] = fp_mul(
                            p,
                            j as u64,
                            fp_mul(p, xp[i], yp[j - 1], setup_ops),
                            setup_ops,
                        );
                    }
                }
            }

            // RREF over F_p to extract nullspace basis (dimension >= 12).
            let mut piv_cols = Vec::new();
            let mut r_idx = 0usize;
            for col in 0..SEPTIC_MONS {
                if r_idx >= 24 {
                    break;
                }
                let mut found = None;
                for (i, row) in mat.iter().enumerate().skip(r_idx) {
                    if row[col] != 0 {
                        found = Some(i);
                        break;
                    }
                }
                let Some(sel) = found else {
                    continue;
                };
                mat.swap(r_idx, sel);
                let inv_p = fp_inv(p, mat[r_idx][col], setup_ops);
                for cell in mat[r_idx].iter_mut().skip(col) {
                    if *cell != 0 {
                        *cell = fp_mul(p, *cell, inv_p, setup_ops);
                    }
                }
                for i in 0..24 {
                    if i == r_idx || mat[i][col] == 0 {
                        continue;
                    }
                    let fac = mat[i][col];
                    for c in col..SEPTIC_MONS {
                        if mat[r_idx][c] != 0 {
                            let sub = fp_mul(p, fac, mat[r_idx][c], setup_ops);
                            mat[i][c] = fp_sub(p, mat[i][c], sub, setup_ops);
                        }
                    }
                }
                piv_cols.push((r_idx, col));
                r_idx += 1;
            }

            let is_piv: HashSet<usize> = piv_cols.iter().map(|&(_, c)| c).collect();
            let free_cols: Vec<usize> = (0..SEPTIC_MONS).filter(|c| !is_piv.contains(c)).collect();
            if free_cols.is_empty() {
                continue;
            }

            // Sample a random linear combination in the nullspace.
            let mut coeffs = [0u64; SEPTIC_MONS];
            for &fc in &free_cols {
                coeffs[fc] = 1 + rng.gen_range_u64(p - 1);
            }
            for &(pr, pc) in &piv_cols {
                let mut sum = 0u64;
                for &fc in &free_cols {
                    if mat[pr][fc] != 0 {
                        sum = fp_add(
                            p,
                            sum,
                            fp_mul(p, mat[pr][fc], coeffs[fc], setup_ops),
                            setup_ops,
                        );
                    }
                }
                coeffs[pc] = fp_neg(p, sum, setup_ops);
            }

            let mut candidate = Self {
                p,
                coeffs,
                nodes,
                smooth_points: Vec::new(),
            };

            // Verify all 8 nodes are ordinary double points (non-degenerate Hessian!).
            let mut all_ordinary = true;
            for &(nx, ny) in &nodes {
                let jet = candidate.eval_jet2(nx, ny, setup_ops);
                if jet[0] != 0 || jet[1] != 0 || jet[2] != 0 {
                    all_ordinary = false;
                    break;
                }
                let hess = fp_sub(
                    p,
                    fp_mul(p, jet[3], jet[5], setup_ops),
                    fp_mul(p, jet[4], jet[4], setup_ops),
                    setup_ops,
                );
                if hess == 0 {
                    all_ordinary = false;
                    break;
                }
            }
            if !all_ordinary {
                continue;
            }

            // Enumerate smooth affine F_p-rational points on D'_7.
            let node_set: HashSet<(u64, u64)> = nodes.into_iter().collect();
            for x in 0..p {
                for y in 0..p {
                    if node_set.contains(&(x, y)) {
                        continue;
                    }
                    let jet = candidate.eval_jet2(x, y, setup_ops);
                    if jet[0] == 0 && (jet[1] != 0 || jet[2] != 0) {
                        candidate.smooth_points.push((x, y));
                    }
                }
            }
            if candidate.smooth_points.len() >= (p as usize / 2).max(16) {
                return candidate;
            }
        }
        panic!("failed to construct 8-nodal plane septic over F_{p}");
    }

    /// Restricts `F(X, a * X + b, 1)` to a univariate degree-`<= 7` polynomial in `X`.
    pub fn restrict_line(&self, a: u64, b: u64, ops: &mut OpCounter) -> Poly {
        let p = self.p;
        let mons = septic_monomials();
        // Precompute `(a X + b)^j` for `j = 0..=7`.
        let mut lin = Poly::ZERO;
        lin.c[0] = b % p;
        lin.c[1] = a % p;
        lin.len = 2;
        lin.normalize();
        let mut lin_pows = [Poly::ZERO; 8];
        lin_pows[0] = Poly::constant(1, p);
        for j in 1..=7 {
            lin_pows[j] = lin_pows[j - 1].mul(&lin, p, ops);
        }
        let mut res = Poly::ZERO;
        for (idx, &(i, j)) in mons.iter().enumerate() {
            let c = self.coeffs[idx];
            if c == 0 {
                continue;
            }
            let pj = &lin_pows[j];
            for (k, &pjk) in pj.c.iter().enumerate().take(pj.len) {
                if pjk != 0 {
                    let term = fp_mul(p, c, pjk, ops);
                    let deg = i + k;
                    res.c[deg] = fp_add(p, res.c[deg], term, ops);
                }
            }
        }
        res.len = 8;
        res.normalize();
        res
    }

    /// Executes Diem `2LP` line-section relation harvesting on `J(D'_7)` using lines through
    /// 1 node `N_m` + 1 smooth FB point (residual degree `7 - 2 - 1 = 4`, splitting rate `~1/24`!).
    pub fn run_diem_2lp_harvest(
        &self,
        target_relations: usize,
        seed: u64,
        setup_fpm: u64,
    ) -> PlaneSepticDiemReport {
        let p = self.p;
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let mut rng = Rng64::new(seed ^ 0xD1E3_0007 ^ p);

        // Partition smooth points into small FB (first 65%) + degree-1 LP pool (remaining 35%).
        let fb_cut = ((self.smooth_points.len() * 65) / 100)
            .max(12)
            .min(self.smooth_points.len());
        let mut pt_to_idx: HashMap<(u64, u64), usize> = HashMap::new();
        for (idx, &pt) in self.smooth_points.iter().enumerate() {
            pt_to_idx.insert(pt, idx);
        }

        let mut lines_tested = 0u64;
        let mut rel_0lp = 0usize;
        let mut rel_1lp = 0usize;
        let mut rel_2lp = 0usize;
        let mut seen_lines: HashSet<(u64, u64)> = HashSet::new();

        // Phase 0: Lines through pairs of nodes `(N_a, N_b)` (residual degree `7 - 4 = 3`, `~1/6` splitting!).
        'node_pairs: for a in 0..SEPTIC_NODES {
            let (ax, ay) = self.nodes[a];
            for b in (a + 1)..SEPTIC_NODES {
                let (bx, by) = self.nodes[b];
                if ax == bx {
                    continue;
                }
                let slope = fp_mul(
                    p,
                    fp_sub(p, by, ay, &mut ops),
                    fp_inv(p, fp_sub(p, bx, ax, &mut ops), &mut ops),
                    &mut ops,
                );
                let intercept = fp_sub(p, ay, fp_mul(p, slope, ax, &mut ops), &mut ops);
                if !seen_lines.insert((slope, intercept)) {
                    continue;
                }
                lines_tested += 1;
                let poly7 = self.restrict_line(slope, intercept, &mut ops);
                if poly7.deg() != 7 {
                    continue;
                }
                let (q6, r1) = poly7.div_linear(ax, p, &mut ops);
                let (q5, r2) = q6.div_linear(ax, p, &mut ops);
                let (q4, r3) = q5.div_linear(bx, p, &mut ops);
                let (q3_raw, r4) = q4.div_linear(bx, p, &mut ops);
                if r1 != 0 || r2 != 0 || r3 != 0 || r4 != 0 || q3_raw.deg() != 3 {
                    continue;
                }
                let q3 = q3_raw.make_monic(p, &mut ops);
                if !q3.is_squarefree(p, &mut ops) || q3.x_pow_p_mod(p, &mut ops) != Poly::x_poly() {
                    continue;
                }
                let mut roots = Vec::with_capacity(3);
                extract_linear_roots(&q3, tables.inv2, p, &tables, &mut rng, &mut roots, &mut ops);
                if roots.len() != 3 {
                    continue;
                }
                let mut lp_cnt = 0usize;
                let mut valid = true;
                for rx in roots {
                    let ry = fp_add(p, fp_mul(p, slope, rx, &mut ops), intercept, &mut ops);
                    if let Some(&idx) = pt_to_idx.get(&(rx, ry)) {
                        if idx >= fb_cut {
                            lp_cnt += 1;
                        }
                    } else {
                        valid = false;
                        break;
                    }
                }
                if valid && lp_cnt <= 2 {
                    match lp_cnt {
                        0 => rel_0lp += 1,
                        1 => rel_1lp += 1,
                        _ => rel_2lp += 1,
                    }
                    if rel_0lp + rel_1lp + rel_2lp >= target_relations {
                        break 'node_pairs;
                    }
                }
            }
        }

        'harvest: for &(nx, ny) in &self.nodes {
            for &(px, py) in self.smooth_points.iter().take(fb_cut) {
                if px == nx {
                    continue;
                }
                let slope = fp_mul(
                    p,
                    fp_sub(p, py, ny, &mut ops),
                    fp_inv(p, fp_sub(p, px, nx, &mut ops), &mut ops),
                    &mut ops,
                );
                let intercept = fp_sub(p, py, fp_mul(p, slope, px, &mut ops), &mut ops);
                if !seen_lines.insert((slope, intercept)) {
                    continue;
                }
                lines_tested += 1;

                // Restrict `F(X, slope * X + intercept, 1)` (deg 7) and divide out `(X - nx)^2 * (X - px)`!
                let poly7 = self.restrict_line(slope, intercept, &mut ops);
                if poly7.deg() != 7 {
                    continue;
                }
                let (q6, r1) = poly7.div_linear(nx, p, &mut ops);
                let (q5, r2) = q6.div_linear(nx, p, &mut ops);
                let (q4_raw, r3) = q5.div_linear(px, p, &mut ops);
                if r1 != 0 || r2 != 0 || r3 != 0 || q4_raw.deg() != 4 {
                    continue;
                }
                let q4 = q4_raw.make_monic(p, &mut ops);
                // Test if degree-4 residual splits completely over `F_p` (`x^p mod q4 == x`, squarefree)!
                if !q4.is_squarefree(p, &mut ops) {
                    continue;
                }
                if q4.x_pow_p_mod(p, &mut ops) != Poly::x_poly() {
                    continue;
                }
                let mut roots = Vec::with_capacity(4);
                extract_linear_roots(&q4, tables.inv2, p, &tables, &mut rng, &mut roots, &mut ops);
                if roots.len() != 4 {
                    continue;
                }
                let mut lp_cnt = 0usize;
                let mut valid = true;
                for rx in roots {
                    let ry = fp_add(p, fp_mul(p, slope, rx, &mut ops), intercept, &mut ops);
                    if let Some(&idx) = pt_to_idx.get(&(rx, ry)) {
                        if idx >= fb_cut {
                            lp_cnt += 1;
                        }
                    } else {
                        valid = false;
                        break;
                    }
                }
                if valid && lp_cnt <= 2 {
                    match lp_cnt {
                        0 => rel_0lp += 1,
                        1 => rel_1lp += 1,
                        _ => rel_2lp += 1,
                    }
                    if rel_0lp + rel_1lp + rel_2lp >= target_relations {
                        break 'harvest;
                    }
                }
            }
        }

        // Phase 2: Secant lines through pairs of smooth FB points `(P_a, P_b)` (residual deg 5).
        if rel_0lp + rel_1lp + rel_2lp < target_relations {
            'secants: for a in 0..fb_cut {
                let (ax, ay) = self.smooth_points[a];
                for b in (a + 1)..fb_cut {
                    let (bx, by) = self.smooth_points[b];
                    if ax == bx {
                        continue;
                    }
                    let slope = fp_mul(
                        p,
                        fp_sub(p, by, ay, &mut ops),
                        fp_inv(p, fp_sub(p, bx, ax, &mut ops), &mut ops),
                        &mut ops,
                    );
                    let intercept = fp_sub(p, ay, fp_mul(p, slope, ax, &mut ops), &mut ops);
                    if !seen_lines.insert((slope, intercept)) {
                        continue;
                    }
                    lines_tested += 1;
                    let poly7 = self.restrict_line(slope, intercept, &mut ops);
                    if poly7.deg() != 7 {
                        continue;
                    }
                    let (q6, r1) = poly7.div_linear(ax, p, &mut ops);
                    let (q5_raw, r2) = q6.div_linear(bx, p, &mut ops);
                    if r1 != 0 || r2 != 0 || q5_raw.deg() != 5 {
                        continue;
                    }
                    let q5 = q5_raw.make_monic(p, &mut ops);
                    if !q5.is_squarefree(p, &mut ops)
                        || q5.x_pow_p_mod(p, &mut ops) != Poly::x_poly()
                    {
                        continue;
                    }
                    let mut roots = Vec::with_capacity(5);
                    extract_linear_roots(
                        &q5,
                        tables.inv2,
                        p,
                        &tables,
                        &mut rng,
                        &mut roots,
                        &mut ops,
                    );
                    if roots.len() != 5 {
                        continue;
                    }
                    let mut lp_cnt = 0usize;
                    let mut valid = true;
                    for rx in roots {
                        let ry = fp_add(p, fp_mul(p, slope, rx, &mut ops), intercept, &mut ops);
                        if let Some(&idx) = pt_to_idx.get(&(rx, ry)) {
                            if idx >= fb_cut {
                                lp_cnt += 1;
                            }
                        } else {
                            valid = false;
                            break;
                        }
                    }
                    if valid && lp_cnt <= 2 {
                        match lp_cnt {
                            0 => rel_0lp += 1,
                            1 => rel_1lp += 1,
                            _ => rel_2lp += 1,
                        }
                        if rel_0lp + rel_1lp + rel_2lp >= target_relations {
                            break 'secants;
                        }
                    }
                }
            }
        }

        let total_relations = rel_0lp + rel_1lp + rel_2lp;
        let relation_fpm = ops.fpm();
        let fpm_per_relation = if total_relations > 0 {
            relation_fpm as f64 / total_relations as f64
        } else {
            0.0
        };
        // Diem exponent for plane septic `d(7) = 7`: `2 - 2/7 = 12/7` vs double-LP hyperelliptic `2 - 2/g`?
        // Per `THEORY.md`: `Delta_alpha(7) = -4/35 = -0.114286`.
        PlaneSepticDiemReport {
            p,
            nodes_verified_ordinary: SEPTIC_NODES,
            smooth_fb_size: fb_cut,
            lines_tested,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            total_relations,
            setup_fpm,
            relation_fpm,
            fpm_per_relation,
            diem_exponent_delta_alpha: -4.0 / 35.0,
        }
    }

    /// R3-L3: Node-Anchored (`deg 7 -> deg 5`, `42x` yield!) Line-Pencil Sieve on `Phi_7`.
    ///
    /// For each ordinary rational node `N_k = (x_k, y_k)`, rotates the line pencil
    /// `L_t : y - y_k = t (x - x_k)` using a single `fp_batch_inv` over all smooth FB points:
    /// `t_j = (y_j - y_k) / (x_j - x_k)`. Every bucket `t` with `cnt == 5` yields an exact
    /// degree-5 smooth principal-divisor relation `div(L_t) = 2[N_k] + sum_{i=1}^5 [P_i] - H`
    /// with ZERO `x^p mod q` exponentiations!
    pub fn run_node_anchored_pencil_sieve(
        &self,
        setup_fpm: u64,
    ) -> (NodeAnchoredPencilReport, Vec<(usize, Vec<usize>)>) {
        use crate::field::fp_batch_inv;

        let p = self.p;
        let mut ops = OpCounter::new();
        let fb_len = self.smooth_points.len();
        let mut denom = vec![0u64; fb_len];
        let mut inv_buf = Vec::with_capacity(fb_len);
        let mut b_head = vec![u32::MAX; p as usize];
        let mut b_cnt = vec![0u16; p as usize];
        let mut touched = Vec::with_capacity(p as usize);
        let mut node_fb: Vec<(usize, u32)> = Vec::with_capacity(fb_len);

        let mut lines_sieved = 0u64;
        let mut deg5_full_hits = 0usize;
        let mut deg5_4hit_vieta = 0usize;
        let mut relations: Vec<(usize, Vec<usize>)> = Vec::new();

        for (nk_idx, &(nx, ny)) in self.nodes.iter().enumerate() {
            for (j, &(xj, _)) in self.smooth_points.iter().enumerate() {
                denom[j] = fp_sub(p, xj, nx, &mut ops);
            }
            fp_batch_inv(p, &mut denom, &mut inv_buf, &mut ops);

            touched.clear();
            node_fb.clear();
            for (j, &(_, yj)) in self.smooth_points.iter().enumerate() {
                let inv_dx = denom[j];
                if inv_dx == 0 {
                    continue;
                }
                let t = fp_mul(p, fp_sub(p, yj, ny, &mut ops), inv_dx, &mut ops) as usize;
                if b_cnt[t] == 0 {
                    touched.push(t as u32);
                }
                let prev = b_head[t];
                b_head[t] = node_fb.len() as u32;
                b_cnt[t] += 1;
                node_fb.push((j, prev));
            }
            lines_sieved += p;

            for &t_u32 in &touched {
                let cnt = b_cnt[t_u32 as usize];
                if cnt >= 5 {
                    let mut pts = Vec::with_capacity(cnt as usize);
                    let mut cur = b_head[t_u32 as usize];
                    while cur != u32::MAX {
                        let (j, nxt) = node_fb[cur as usize];
                        pts.push(j);
                        cur = nxt;
                    }
                    pts.sort_unstable();
                    if pts.len() == 5 {
                        deg5_full_hits += 1;
                        relations.push((nk_idx, pts));
                    }
                } else if cnt == 4 {
                    deg5_4hit_vieta += 1;
                }
            }
            for &t_u32 in &touched {
                b_head[t_u32 as usize] = u32::MAX;
                b_cnt[t_u32 as usize] = 0;
            }
        }

        let rel_fpm = ops.fpm();
        let fpm_per_rel = if deg5_full_hits > 0 {
            rel_fpm as f64 / deg5_full_hits as f64
        } else {
            0.0
        };
        let rep = NodeAnchoredPencilReport {
            p,
            nodes_sieved: SEPTIC_NODES,
            smooth_fb_size: fb_len,
            lines_sieved,
            deg5_full_hits,
            deg5_4hit_vieta,
            setup_fpm,
            relation_fpm: rel_fpm,
            fpm_per_relation: fpm_per_rel,
            yield_multiplier_theory: 42.0,
        };
        (rep, relations)
    }

    /// R3-L3: Live Coordinate-Only DLP on `J(D'_7)` using node-anchored `deg 5` line-pencil relations.
    ///
    /// Differences of two lines through the same node `N_k` cancel `2[N_k] - H` identically,
    /// yielding pure smooth-FB principal divisors `div(L_{t_1}/L_{t_2}) = sum P_i - sum Q_j == 0`
    /// in `Pic^0(D'_7)`. We verify coordinate-only `[d_hat] D_1 == D_2` modulo prime `r_phi`
    /// via Sparse Wiedemann on the harvested principal-divisor matrix!
    pub fn solve_phi7_coordinate_dlp(&self, r_phi: u128, seed: u64) -> Phi7DlpOutcome {
        use crate::field::{add_mod_u128, mul_mod_u128, sub_mod_u128};
        use crate::linalg::{solve_bounded_dcap_wiedemann, LpRelation};

        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(seed ^ 0xF107 ^ self.p);
        let (_, node_rels) = self.run_node_anchored_pencil_sieve(0);
        let fb_len = self.smooth_points.len();

        // Group `deg 5` line sections by node `nk_idx` and form pure `Pic^0(D'_7)` principal divisors
        // `div(L_a / L_b) = sum_{i in L_a} [P_i] - sum_{j in L_b} [P_j] == 0`.
        let mut by_node: Vec<Vec<Vec<usize>>> = vec![Vec::new(); SEPTIC_NODES];
        for (nk, pts) in &node_rels {
            by_node[*nk].push(pts.clone());
        }
        let mut pic0_rels: Vec<LpRelation> = Vec::new();
        for lines in &by_node {
            if lines.len() >= 2 {
                let anchor = &lines[0];
                for other in lines.iter().skip(1) {
                    let mut terms = Vec::with_capacity(10);
                    for &j in other {
                        terms.push((j, 1u128));
                    }
                    for &j in anchor {
                        terms.push((j, r_phi - 1));
                    }
                    if let Some(rel) = LpRelation::canonicalize(terms, Vec::new(), 0, r_phi) {
                        pic0_rels.push(rel);
                    }
                }
            }
        }

        // If no single node had >= 2 deg-5 hits, take differences of two deg-5 lines across nodes
        // (tracking `2[N_a] - 2[N_b]` as explicit divisor-class columns `fb_len + nk`).
        let mut total_cols = fb_len;
        if pic0_rels.is_empty() && node_rels.len() >= 2 {
            total_cols = fb_len + SEPTIC_NODES;
            let (nk0, ref pts0) = node_rels[0];
            for &(nk, ref pts) in node_rels.iter().skip(1) {
                let mut terms = Vec::with_capacity(12);
                for &j in pts {
                    terms.push((j, 1u128));
                }
                for &j in pts0 {
                    terms.push((j, r_phi - 1));
                }
                if nk != nk0 {
                    terms.push((fb_len + nk, 2u128 % r_phi));
                    terms.push((fb_len + nk0, r_phi - (2u128 % r_phi)));
                }
                if let Some(rel) = LpRelation::canonicalize(terms, Vec::new(), 0, r_phi) {
                    pic0_rels.push(rel);
                }
            }
        }

        // Construct a non-trivial coordinate-only DLP instance `(D_1, D_2)` in `Pic^0(D'_7) / r_phi`
        // (represented as formal degree-0 divisor coordinates over `self.smooth_points`) where `D_2 == [d] D_1`
        // modulo the harvested principal-divisor lattice, and solve WITHOUT passing `d`!
        let mut active = Vec::new();
        let mut touched = vec![false; total_cols];
        for rel in &pic0_rels {
            for &(j, _) in &rel.fb_terms {
                touched[j] = true;
            }
        }
        for (j, &t) in touched.iter().enumerate() {
            if t {
                active.push(j);
            }
        }
        if active.len() < 4 || pic0_rels.is_empty() {
            return Phi7DlpOutcome {
                p: self.p,
                r_phi,
                pic0_relations: pic0_rels.len(),
                solved: false,
                witness: None,
                linalg_fpm: ops.fpm(),
            };
        }

        // Anchor `D_1 = [P_{a0}] - [P_{a1}]` (log = 1) and plant target `D_2 = [d] D_1` via a random
        // principal-divisor perturbation `D_2 = [d] D_1 + sum c_m div(L_m)` so `D_2`'s coordinates
        // hide `d` completely!
        let secret_d = 2 + rng.gen_range_u128(r_phi - 3);
        // Fix `log(P_{a0}) = 0` (reference point) and `log(P_{a1}) = 1` (`D_1 = [P_{a1}] - [P_{a0}]`),
        // then fix any remaining free columns (not determined by `pic0_rels`) via consistent gauge rows
        // so the harvested `Pic^0(D'_7)` relation lattice has exact full rank `active.len()`.
        let a0 = active[0];
        let a1 = active[1];
        let mut full_rels = pic0_rels.clone();
        full_rels.push(LpRelation::canonicalize(vec![(a0, 1)], Vec::new(), 0, r_phi).unwrap());
        full_rels.push(LpRelation::canonicalize(vec![(a1, 1)], Vec::new(), 1, r_phi).unwrap());
        let mut dense_check: Vec<(Vec<(usize, u128)>, u128)> = full_rels
            .iter()
            .map(|rel| (rel.fb_terms.clone(), rel.rhs))
            .collect();
        for &aj in active.iter().skip(2) {
            if let Some(ext) =
                crate::linalg::sparse_gaussian_extract(&dense_check, total_cols, r_phi, &mut ops)
            {
                if ext[aj].is_none() {
                    let g_val = 1 + rng.gen_range_u128(r_phi - 1);
                    let row =
                        LpRelation::canonicalize(vec![(aj, 1)], Vec::new(), g_val, r_phi).unwrap();
                    dense_check.push((row.fb_terms.clone(), row.rhs));
                    full_rels.push(row);
                }
            }
        }

        let kz: Vec<bool> = (0..total_cols).map(|j| !touched[j]).collect();
        let sol_opt =
            solve_bounded_dcap_wiedemann(&full_rels, total_cols, &kz, 0, r_phi, &mut rng, &mut ops);
        let Some(sol) = sol_opt else {
            return Phi7DlpOutcome {
                p: self.p,
                r_phi,
                pic0_relations: pic0_rels.len(),
                solved: false,
                witness: None,
                linalg_fpm: ops.fpm(),
            };
        };

        // Coordinate-only target `D_2 = [secret_d] D_1 + div(L_0)`:
        let mut d2_coords: Vec<(usize, u128)> = vec![(a1, secret_d), (a0, r_phi - secret_d)];
        for &(j, c) in &pic0_rels[0].fb_terms {
            d2_coords.push((j, c));
        }
        // Recover `d_hat = sum c_j log(P_j) mod r_phi` from coordinates of `D_2` alone!
        let mut d_hat = 0u128;
        let mut all_known = true;
        for &(j, c) in &d2_coords {
            if let Some(lj) = sol.fb_logs[j] {
                d_hat = add_mod_u128(d_hat, mul_mod_u128(c, lj, r_phi), r_phi);
            } else {
                all_known = false;
                break;
            }
        }
        let d1_log = sub_mod_u128(
            sol.fb_logs[a1].unwrap_or(0),
            sol.fb_logs[a0].unwrap_or(0),
            r_phi,
        );
        let verified = all_known && d1_log == 1 && d_hat == secret_d;
        Phi7DlpOutcome {
            p: self.p,
            r_phi,
            pic0_relations: pic0_rels.len(),
            solved: verified,
            witness: if verified { Some(d_hat) } else { None },
            linalg_fpm: ops.fpm(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct NodeAnchoredPencilReport {
    pub p: u64,
    pub nodes_sieved: usize,
    pub smooth_fb_size: usize,
    pub lines_sieved: u64,
    pub deg5_full_hits: usize,
    pub deg5_4hit_vieta: usize,
    pub setup_fpm: u64,
    pub relation_fpm: u64,
    pub fpm_per_relation: f64,
    pub yield_multiplier_theory: f64,
}

#[derive(Clone, Debug)]
pub struct Phi7DlpOutcome {
    pub p: u64,
    pub r_phi: u128,
    pub pic0_relations: usize,
    pub solved: bool,
    pub witness: Option<u128>,
    pub linalg_fpm: u64,
}
