//! Lead R2-L3 (Part B): First-Ever Pure-Rust Construction & Execution of
//! `Phi_8` Brill-Noether Nodal Plane-Octic (`d(8) = 8`, `delta = 13` nodes,
//! geometric genus `g = C(7, 2) - 13 = 8`, Diem exponent shift `Delta alpha = -1/12`).
//!
//! Features:
//! 1. Explicit construction of general asymmetric nodal plane octics
//!    `D'_8: F_8(X, Y, Z) = 0` in `P^2(F_p)` vanishing to order >= 2 at 13
//!    general nodes (`45 - 39 = 6`-dim linear system).
//! 2. Unconditional algebraic genus-8 certificate over `F_p_bar`: verifies all
//!    13 nodes have non-zero Hessian (ordinary double points), squarefree top
//!    form at `Z = 0`, and zero extra singularities via interpolated Sylvester
//!    resultants `gcd(Res_y(F, F_x), Res_y(F, F_y))`.
//! 3. Exact Khuri-Makdisi Jacobian arithmetic on `J(D'_8)(F_p)` via the
//!    15-dimensional adjoint sextic space `V_1 = H^0(D'_8, D_0)` (`deg D_0 = 22`).
//! 4. Live Diem `2LP` line-section census (measuring the exact `p^2 / 40,320`
//!    plane-octic line yield) + Canonical Adjoint Quintic (`dim K = 8`, `deg 14`)
//!    pencil bucket sieve + coordinate-only Order-Free CRT Sparse Wiedemann
//!    DLP solving verified directly on `J(D'_8)(F_p)`.

use crate::bigint::{factor_u256, Prng, U256};
use crate::curve::validate_subgroup;
use crate::field::{DPoly, Fp, OpCounter, Poly};
use crate::linalg::{
    peel_2core_and_contract, recover_order_via_crt, solve_order_free_crt_wiedemann,
    solve_right_nullvector_u256, ContractionStats, IntRow, ModRow,
};

pub const OCTIC_DEG: usize = 8;
pub const OCTIC_NODES: usize = 13;
pub const OCTIC_MONOMIALS: usize = 45; // (8+1)(8+2)/2
pub const QUINTIC_MONOMIALS: usize = 21; // (5+1)(5+2)/2
pub const SEXTIC_MONOMIALS: usize = 28; // (6+1)(6+2)/2

/// Enumerate all `(a, b)` with `a + b <= deg` (monomial `x^a y^b z^{deg - a - b}`).
pub fn monomial_exponents(deg: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::with_capacity((deg + 1) * (deg + 2) / 2);
    for total in 0..=deg {
        for a in (0..=total).rev() {
            let b = total - a;
            out.push((a, b));
        }
    }
    out
}

/// Certified genus-8 nodal plane octic `D'_8: F_8(X, Y, Z) = 0` over `F_p`.
#[derive(Clone, Debug)]
pub struct PlaneOctic8 {
    pub k: Fp,
    /// Coefficients in order of `monomial_exponents(8)` (`len == 45`).
    pub coeffs: [u64; OCTIC_MONOMIALS],
    pub exps: Vec<(usize, usize)>,
    /// The 13 certified ordinary double points `(x_i, y_i)` (`Z = 1`).
    pub nodes: Vec<(u64, u64)>,
    /// Smooth affine `F_p`-rational points `(x, y)` on `D'_8` (excluding the 13 nodes).
    pub smooth_pts: Vec<(u64, u64)>,
}

/// Unconditional algebraic genus-8 certificate for `PlaneOctic8`.
#[derive(Clone, Debug)]
pub struct OcticGenusCertificate {
    pub p: u64,
    pub degree: usize,
    pub arithmetic_genus: usize,
    pub certified_ordinary_nodes: usize,
    pub geometric_genus: usize,
    pub infinity_squarefree: bool,
    pub extra_singularities_over_fbar: usize,
    pub smooth_fp_points: usize,
}

impl PlaneOctic8 {
    /// Evaluate `F_8(x, y, 1)`, `F_x`, `F_y`, `F_xx`, `F_xy`, `F_yy` at `(x, y)`.
    pub fn eval_jets(&self, x: u64, y: u64) -> (u64, u64, u64, u64, u64, u64) {
        let k = &self.k;
        let mut xp = [1u64; OCTIC_DEG + 1];
        let mut yp = [1u64; OCTIC_DEG + 1];
        for i in 1..=OCTIC_DEG {
            xp[i] = k.mul(xp[i - 1], x);
            yp[i] = k.mul(yp[i - 1], y);
        }
        let mut f = 0u64;
        let mut fx = 0u64;
        let mut fy = 0u64;
        let mut fxx = 0u64;
        let mut fxy = 0u64;
        let mut fyy = 0u64;
        for (idx, &(a, b)) in self.exps.iter().enumerate() {
            let c = self.coeffs[idx];
            if c == 0 {
                continue;
            }
            let mon = k.mul(xp[a], yp[b]);
            f = k.add(f, k.mul(c, mon));
            if a >= 1 {
                let ca = k.mul(c, (a as u64) % k.p);
                fx = k.add(fx, k.mul(ca, k.mul(xp[a - 1], yp[b])));
                if a >= 2 {
                    let caa = k.mul(ca, ((a - 1) as u64) % k.p);
                    fxx = k.add(fxx, k.mul(caa, k.mul(xp[a - 2], yp[b])));
                }
                if b >= 1 {
                    let cab = k.mul(ca, (b as u64) % k.p);
                    fxy = k.add(fxy, k.mul(cab, k.mul(xp[a - 1], yp[b - 1])));
                }
            }
            if b >= 1 {
                let cb = k.mul(c, (b as u64) % k.p);
                fy = k.add(fy, k.mul(cb, k.mul(xp[a], yp[b - 1])));
                if b >= 2 {
                    let cbb = k.mul(cb, ((b - 1) as u64) % k.p);
                    fyy = k.add(fyy, k.mul(cbb, k.mul(xp[a], yp[b - 2])));
                }
            }
        }
        (f, fx, fy, fxx, fxy, fyy)
    }

    /// Extract univariate polynomials `F(x0, y)`, `F_x(x0, y)`, `F_y(x0, y)` in `y` at fixed `x0`.
    fn slice_in_y(&self, x0: u64) -> (Poly, Poly, Poly) {
        let k = &self.k;
        let mut xp = [1u64; OCTIC_DEG + 1];
        for i in 1..=OCTIC_DEG {
            xp[i] = k.mul(xp[i - 1], x0);
        }
        let mut py = Poly::ZERO;
        let mut pxy = Poly::ZERO;
        let mut pyy = Poly::ZERO;
        py.n = OCTIC_DEG + 1;
        pxy.n = OCTIC_DEG + 1;
        pyy.n = OCTIC_DEG;
        for (idx, &(a, b)) in self.exps.iter().enumerate() {
            let c = self.coeffs[idx];
            if c == 0 {
                continue;
            }
            let cx = k.mul(c, xp[a]);
            py.c[b] = k.add(py.c[b], cx);
            if a >= 1 {
                let ca = k.mul(c, (a as u64) % k.p);
                pxy.c[b] = k.add(pxy.c[b], k.mul(ca, xp[a - 1]));
            }
            if b >= 1 {
                let cb = k.mul(cx, (b as u64) % k.p);
                pyy.c[b - 1] = k.add(pyy.c[b - 1], cb);
            }
        }
        py.trim();
        pxy.trim();
        pyy.trim();
        (py, pxy, pyy)
    }

    /// Algebraically certify over `F_p_bar` that `D'_8` has exact degree 8,
    /// squarefree infinity section, exactly 13 ordinary double points, and ZERO
    /// extra singularities over `F_p_bar` (`g = C(7, 2) - 13 = 8`).
    pub fn certify_genus8(&self) -> Result<OcticGenusCertificate, String> {
        let k = &self.k;
        let p = k.p;
        if p < 67 {
            return Err("Resultant interpolation certificate requires p >= 67".into());
        }
        // 1. Verify all 13 prescribed nodes are ordinary double points (Hessian != 0)
        for &(nx, ny) in &self.nodes {
            let (f, fx, fy, fxx, fxy, fyy) = self.eval_jets(nx, ny);
            if f != 0 || fx != 0 || fy != 0 {
                return Err("Prescribed node does not satisfy F = F_x = F_y = 0".into());
            }
            let hess = k.sub(k.mul(fxx, fyy), k.sqr(fxy));
            if hess == 0 {
                return Err("Prescribed node is non-ordinary (Hessian == 0)".into());
            }
        }

        // 2. Verify top degree-8 form F_8(X, Y, 0) is squarefree of exact degree 8
        let mut top_t = Poly::ZERO;
        top_t.n = OCTIC_DEG + 1;
        for (idx, &(a, b)) in self.exps.iter().enumerate() {
            if a + b == OCTIC_DEG {
                top_t.c[a] = self.coeffs[idx];
            }
        }
        top_t.trim();
        if top_t.deg() != OCTIC_DEG || top_t.c[0] == 0 {
            return Err("Top degree-8 form degenerates at infinity".into());
        }
        let dtop = k.poly_deriv(&top_t);
        if k.poly_gcd(&top_t, &dtop).n != 1 {
            return Err("Curve has a singularity at infinity Z = 0".into());
        }

        // 3. Interpolate Res_y(F, F_x) and Res_y(F, F_y) (degree <= 56) at 57 points x = 0..57
        let n_eval = 57usize;
        let mut rx_vals = Vec::with_capacity(n_eval);
        let mut ry_vals = Vec::with_capacity(n_eval);
        for x in 0..n_eval {
            let (fy_p, fxy_p, fyy_p) = self.slice_in_y(x as u64);
            if fy_p.deg() != OCTIC_DEG {
                return Err("Leading y^8 coefficient vanished".into());
            }
            rx_vals.push(k.poly_resultant(&fy_p, &fxy_p));
            ry_vals.push(k.poly_resultant(&fy_p, &fyy_p));
        }
        let rx_poly = newton_interpolate_0_to_n(k, &rx_vals);
        let ry_poly = newton_interpolate_0_to_n(k, &ry_vals);
        if rx_poly.is_zero() || ry_poly.is_zero() {
            return Err("Degenerate resultant (reducible or vertical component)".into());
        }
        let mut sing_gcd = dpoly_gcd(k, &rx_poly, &ry_poly);

        // Divide out all 13 known node x-coordinates (each node contributes (x - nx)^m)
        for &(nx, ny) in &self.nodes {
            let lin = DPoly::from_vec(vec![k.neg(nx), 1]);
            let mut mult = 0usize;
            while dpoly_eval(k, &sing_gcd, nx) == 0 {
                sing_gcd = dpoly_div_exact_monic(k, &sing_gcd, &lin);
                mult += 1;
                if mult > 6 {
                    return Err("Unexpectedly high node resultant multiplicity".into());
                }
            }
            if mult == 0 {
                return Err("Node x-coordinate missing from resultant gcd".into());
            }
            // Verify no second singular point on vertical line x = nx
            let (fy_p, fxy_p, fyy_p) = self.slice_in_y(nx);
            let g_vert = k.poly_gcd(&k.poly_gcd(&fy_p, &fxy_p), &fyy_p);
            if g_vert.deg() != 1 || k.neg(g_vert.c[0]) != ny {
                return Err("Extra singular point on vertical line through node".into());
            }
        }
        if sing_gcd.deg() != 0 {
            return Err(format!(
                "Curve has extra affine singularities over F_p_bar (residual gcd deg={})",
                sing_gcd.deg()
            ));
        }

        Ok(OcticGenusCertificate {
            p,
            degree: OCTIC_DEG,
            arithmetic_genus: 21,
            certified_ordinary_nodes: self.nodes.len(),
            geometric_genus: 21 - self.nodes.len(),
            infinity_squarefree: true,
            extra_singularities_over_fbar: 0,
            smooth_fp_points: self.smooth_pts.len(),
        })
    }

    /// Deterministically sample and algebraically certify a general asymmetric
    /// genus-8 nodal plane octic `D'_8` over `F_p` (`p >= 101`) having at least
    /// `min_smooth_pts` smooth `F_p`-rational points.
    pub fn sample_certified(
        p: u64,
        seed: u64,
        min_smooth_pts: usize,
    ) -> Result<(Self, OcticGenusCertificate), String> {
        let exps = monomial_exponents(OCTIC_DEG);
        let mut rng = Prng::new(seed ^ (p.wrapping_mul(0xD8_0C71_C008)));

        for _attempt in 0..1200 {
            let k = Fp::new(p);
            // Sample 13 nodes with distinct x-coordinates
            let mut used_x = vec![false; p as usize];
            let mut nodes = Vec::with_capacity(OCTIC_NODES);
            while nodes.len() < OCTIC_NODES {
                let x = rng.next_u64() % p;
                if used_x[x as usize] {
                    continue;
                }
                used_x[x as usize] = true;
                let y = rng.next_u64() % p;
                nodes.push((x, y));
            }

            // Build 39 x 45 linear system enforcing F(Q_i) = F_x(Q_i) = F_y(Q_i) = 0
            let mut mat = vec![vec![0u64; OCTIC_MONOMIALS]; 3 * OCTIC_NODES];
            for (ni, &(nx, ny)) in nodes.iter().enumerate() {
                let mut xp = [1u64; OCTIC_DEG + 1];
                let mut yp = [1u64; OCTIC_DEG + 1];
                for i in 1..=OCTIC_DEG {
                    xp[i] = k.mul(xp[i - 1], nx);
                    yp[i] = k.mul(yp[i - 1], ny);
                }
                for (mi, &(a, b)) in exps.iter().enumerate() {
                    mat[3 * ni][mi] = k.mul(xp[a], yp[b]);
                    if a >= 1 {
                        mat[3 * ni + 1][mi] = k.mul((a as u64) % p, k.mul(xp[a - 1], yp[b]));
                    }
                    if b >= 1 {
                        mat[3 * ni + 2][mi] = k.mul((b as u64) % p, k.mul(xp[a], yp[b - 1]));
                    }
                }
            }
            let ker = fp_right_nullspace(&k, &mat, OCTIC_MONOMIALS);
            if ker.len() != OCTIC_MONOMIALS - 3 * OCTIC_NODES {
                continue;
            }

            // Random non-zero linear combination in the 6D kernel
            let mut coeffs = [0u64; OCTIC_MONOMIALS];
            for basis_vec in &ker {
                let w = 1 + (rng.next_u64() % (p - 1));
                for mi in 0..OCTIC_MONOMIALS {
                    coeffs[mi] = k.add(coeffs[mi], k.mul(w, basis_vec[mi]));
                }
            }

            // Enumerate smooth affine F_p points
            let mut octic = Self {
                k: Fp::new(p),
                coeffs,
                exps: exps.clone(),
                nodes: nodes.clone(),
                smooth_pts: Vec::new(),
            };

            let mut smooth_pts = Vec::new();
            for x in 0..p {
                let (py, _, _) = octic.slice_in_y(x);
                if py.deg() != OCTIC_DEG {
                    continue;
                }
                for y in 0..p {
                    if octic.k.poly_eval(&py, y) == 0 {
                        let (_, fx, fy, _, _, _) = octic.eval_jets(x, y);
                        if fx != 0 || fy != 0 {
                            smooth_pts.push((x, y));
                        }
                    }
                }
            }
            if smooth_pts.len() < min_smooth_pts {
                continue;
            }
            octic.smooth_pts = smooth_pts;
            if let Ok(cert) = octic.certify_genus8() {
                octic.k.reset_ops();
                return Ok((octic, cert));
            }
        }
        Err(format!(
            "Failed to sample certified genus-8 nodal plane octic at p={p}"
        ))
    }
}

// ---------------------------------------------------------------------------
// Exact Khuri-Makdisi Jacobian Arithmetic on J(D'_8)(F_p)
// ---------------------------------------------------------------------------

/// Element `[A - D_0]` of `J(D'_8)(F_p)` represented uniquely by the canonical
/// RREF of the 15-dimensional subspace `W_A = H^0(2 D_0 - A) subset V_2` (`dim V_2 = 37`).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct KmDiv8 {
    /// Canonical `15 x 37` RREF matrix in basis `V_2`.
    pub rref: Vec<Vec<u64>>,
}

/// Khuri-Makdisi Jacobian arithmetic context on `J(D'_8)(F_p)` using the
/// 15-dimensional adjoint sextic space `V_1 = H^0(D_0)` (`deg D_0 = 22`).
#[derive(Clone, Debug)]
pub struct KhuriMakdisiOctic {
    pub p: u64,
    pub n_eval: usize,
    pub dim_v1: usize, // 15
    pub dim_v2: usize, // 37
    pub dim_v3: usize, // 59
    /// Evaluation points `R_0 .. R_{N-1}` (first `n_eval` smooth points of `D'_8`).
    pub eval_pts: Vec<(u64, u64)>,
    /// Basis of `V_1` (`15 x 28` sextic monomial coefficients) and evaluations (`15 x N`).
    pub sextic_exps: Vec<(usize, usize)>,
    pub v1_polys: Vec<Vec<u64>>,
    pub v1_eval: Vec<Vec<u64>>,
    /// Basis of `V_2` (`37 x N`) and pair recipes `(i, j)` such that `V_2[r] = V_1[i] * V_1[j]`.
    pub v2_recipes: Vec<(usize, usize)>,
    pub v2_eval: Vec<Vec<u64>>,
    /// Basis of `V_3` (`59 x N`).
    pub v3_eval: Vec<Vec<u64>>,
    /// Base point index `O = smooth_pts[0]`, identity `W_0`, and 16-dim `W_{E_O}` for point maps.
    pub zero_div: KmDiv8,
    pub w_eo: Vec<Vec<u64>>, // 16 x 37
    /// Evaluations of `V_2` basis at ALL smooth points of `D'_8` (`smooth_pts.len() x 37`).
    pub v2_at_all_smooth: Vec<Vec<u64>>,
}

impl KhuriMakdisiOctic {
    /// Build and verify the exact Khuri-Makdisi Jacobian context for `octic`.
    /// Checks `dim V_1 == 15`, `dim V_2 == 37`, `dim V_3 == 59` (Riemann-Roch
    /// irreducibility & genus-8 certificate!).
    pub fn build(octic: &PlaneOctic8) -> Result<Self, String> {
        let k = &octic.k;
        let p = k.p;
        let n_eval = 95usize;
        if octic.smooth_pts.len() < n_eval {
            return Err(format!(
                "Khuri-Makdisi requires >= {n_eval} smooth points, got {}",
                octic.smooth_pts.len()
            ));
        }
        let eval_pts = octic.smooth_pts[..n_eval].to_vec();
        let sextic_exps = monomial_exponents(6);
        debug_assert_eq!(sextic_exps.len(), SEXTIC_MONOMIALS);

        // 1. Adjoint sextics V_1: 28 monomials vanishing at 13 nodes -> dim 15
        let mut node_mat = vec![vec![0u64; SEXTIC_MONOMIALS]; OCTIC_NODES];
        for (ni, &(nx, ny)) in octic.nodes.iter().enumerate() {
            let mut xp = [1u64; 7];
            let mut yp = [1u64; 7];
            for i in 1..=6 {
                xp[i] = k.mul(xp[i - 1], nx);
                yp[i] = k.mul(yp[i - 1], ny);
            }
            for (mi, &(a, b)) in sextic_exps.iter().enumerate() {
                node_mat[ni][mi] = k.mul(xp[a], yp[b]);
            }
        }
        let v1_polys = fp_right_nullspace(k, &node_mat, SEXTIC_MONOMIALS);
        if v1_polys.len() != 15 {
            return Err(format!("Expected dim V_1 == 15, got {}", v1_polys.len()));
        }

        // Evaluate V_1 at ALL smooth points (and slice first n_eval for KM)
        let eval_sextic = |poly: &[u64], x: u64, y: u64| -> u64 {
            let mut xp = [1u64; 7];
            let mut yp = [1u64; 7];
            for i in 1..=6 {
                xp[i] = k.mul(xp[i - 1], x);
                yp[i] = k.mul(yp[i - 1], y);
            }
            let mut acc = 0u64;
            for (mi, &(a, b)) in sextic_exps.iter().enumerate() {
                if poly[mi] != 0 {
                    acc = k.add(acc, k.mul(poly[mi], k.mul(xp[a], yp[b])));
                }
            }
            acc
        };

        let n_all = octic.smooth_pts.len();
        let mut v1_all = vec![vec![0u64; n_all]; 15];
        for (bi, poly) in v1_polys.iter().enumerate() {
            for (pi, &(x, y)) in octic.smooth_pts.iter().enumerate() {
                v1_all[bi][pi] = eval_sextic(poly, x, y);
            }
        }
        let v1_eval: Vec<Vec<u64>> = v1_all.iter().map(|row| row[..n_eval].to_vec()).collect();
        if fp_rank(k, &v1_eval) != 15 {
            return Err("V_1 evaluation matrix lost rank".into());
        }

        // 2. Build V_2 (dim 37) from pairwise products V_1[i] * V_1[j]
        let mut v2_recipes: Vec<(usize, usize)> = Vec::with_capacity(37);
        let mut v2_eval: Vec<Vec<u64>> = Vec::with_capacity(37);
        let mut echelon_v2: Vec<(usize, Vec<u64>)> = Vec::with_capacity(37);
        for i in 0..15 {
            for j in i..15 {
                let prod: Vec<u64> = (0..n_eval)
                    .map(|c| k.mul(v1_eval[i][c], v1_eval[j][c]))
                    .collect();
                if fp_try_insert_basis(k, &mut echelon_v2, prod.clone()) {
                    v2_recipes.push((i, j));
                    v2_eval.push(prod);
                    if v2_eval.len() == 37 {
                        break;
                    }
                }
            }
            if v2_eval.len() == 37 {
                break;
            }
        }
        if v2_eval.len() != 37 {
            return Err(format!(
                "Riemann-Roch check failed: dim V_2 = {} != 37",
                v2_eval.len()
            ));
        }

        // Evaluate V_2 basis at ALL smooth points (`n_all x 37`)
        let mut v2_at_all_smooth = vec![vec![0u64; 37]; n_all];
        for pi in 0..n_all {
            for (bi, &(i, j)) in v2_recipes.iter().enumerate() {
                v2_at_all_smooth[pi][bi] = k.mul(v1_all[i][pi], v1_all[j][pi]);
            }
        }

        // 3. Build V_3 (dim 59) from V_2[r] * V_1[i]
        let mut v3_eval: Vec<Vec<u64>> = Vec::with_capacity(59);
        let mut echelon_v3: Vec<(usize, Vec<u64>)> = Vec::with_capacity(59);
        'outer_v3: for v2_r in v2_eval.iter().take(37) {
            for v1_i in v1_eval.iter().take(15) {
                let prod: Vec<u64> = (0..n_eval).map(|c| k.mul(v2_r[c], v1_i[c])).collect();
                if fp_try_insert_basis(k, &mut echelon_v3, prod.clone()) {
                    v3_eval.push(prod);
                    if v3_eval.len() == 59 {
                        break 'outer_v3;
                    }
                }
            }
        }
        if v3_eval.len() != 59 {
            return Err(format!(
                "Riemann-Roch check failed: dim V_3 = {} != 59",
                v3_eval.len()
            ));
        }

        // 4. Build base divisor D_0 = div_0(s_O) = O + E_O where O = eval_pts[0]
        // Find 14-dim subspace of V_1 vanishing at O = eval_pts[0]
        let o_row: Vec<u64> = (0..15).map(|bi| v1_eval[bi][0]).collect();
        let h_o = fp_right_nullspace(k, &[o_row], 15);
        if h_o.len() != 14 {
            return Err("Base point O did not impose codimension-1 condition on V_1".into());
        }
        // Pick three generic combinations s_o, s_o2, s_o3 in H_O such that s_o is non-zero
        // on EVERY smooth F_p-point other than O = smooth_pts[0] (guaranteeing E_O is
        // completely disjoint from all smooth F_p-points!).
        let mut rng = Prng::new(0x5EED_0C71_0008 ^ p);
        let make_sec_v1_all = |rng: &mut Prng| -> Vec<u64> {
            let mut eval_s = vec![0u64; n_all];
            for basis in &h_o {
                let w = 1 + (rng.next_u64() % (p - 1));
                for bi in 0..15 {
                    let wb = k.mul(w, basis[bi]);
                    if wb != 0 {
                        for c in 0..n_all {
                            eval_s[c] = k.add(eval_s[c], k.mul(wb, v1_all[bi][c]));
                        }
                    }
                }
            }
            eval_s
        };

        let mut s_o_all = Vec::new();
        for _ in 0..64 {
            let cand = make_sec_v1_all(&mut rng);
            if cand[0] == 0 && cand[1..].iter().all(|&v| v != 0) {
                s_o_all = cand;
                break;
            }
        }
        if s_o_all.is_empty() {
            return Err("Failed to find base section s_o disjoint from smooth_pts[1..]".into());
        }
        let s_o = s_o_all[..n_eval].to_vec();
        let s_o2 = make_sec_v1_all(&mut rng)[..n_eval].to_vec();
        let s_o3 = make_sec_v1_all(&mut rng)[..n_eval].to_vec();

        // Compute W_0 = span(s_o * V_1) in V_2 coordinates (`15 x 37` RREF)
        let mut w0_rows = Vec::with_capacity(15);
        for v1_i in v1_eval.iter().take(15) {
            let prod: Vec<u64> = (0..n_eval).map(|c| k.mul(s_o[c], v1_i[c])).collect();
            let coords =
                fp_express_in_basis(k, &v2_eval, &prod).ok_or("s_o * V_1[i] not in V_2")?;
            w0_rows.push(coords);
        }
        let zero_div = KmDiv8 {
            rref: fp_rref(k, &w0_rows),
        };
        if zero_div.rref.len() != 15 {
            return Err(format!(
                "Expected dim W_0 == 15, got {}",
                zero_div.rref.len()
            ));
        }

        // Compute W_{E_O} = { f in V_2 : f * s_o2 / s_o in V_2 AND f * s_o3 / s_o in V_2 } (dim 16!)
        let active_idx: Vec<usize> = (0..n_eval).filter(|&c| s_o[c] != 0).collect();
        if active_idx.len() < 45 {
            return Err("Too few non-zero evaluation points for s_o".into());
        }
        let v2_sub: Vec<Vec<u64>> = v2_eval
            .iter()
            .map(|row| active_idx.iter().map(|&c| row[c]).collect())
            .collect();
        let h_v2_sub = fp_right_nullspace(k, &v2_sub, active_idx.len()); // (|S| - 37) x |S|
        let s_o_vals: Vec<u64> = active_idx.iter().map(|&c| s_o[c]).collect();
        let s_o_inv = k.batch_inv(&s_o_vals);

        let mut constraints: Vec<Vec<u64>> = Vec::new();
        for s_alt in [&s_o2, &s_o3] {
            let ratios: Vec<u64> = active_idx
                .iter()
                .enumerate()
                .map(|(pos, &c)| k.mul(s_alt[c], s_o_inv[pos]))
                .collect();
            // M = H_v2_sub * diag(ratios) * V_2_sub^T -> each row has length 37
            for h_row in &h_v2_sub {
                let hr: Vec<u64> = (0..active_idx.len())
                    .map(|pos| k.mul(h_row[pos], ratios[pos]))
                    .collect();
                let mut eq = vec![0u64; 37];
                for j in 0..37 {
                    let mut dot = 0u64;
                    for pos in 0..active_idx.len() {
                        if hr[pos] != 0 && v2_sub[j][pos] != 0 {
                            dot = k.add(dot, k.mul(hr[pos], v2_sub[j][pos]));
                        }
                    }
                    eq[j] = dot;
                }
                constraints.push(eq);
            }
        }
        let w_eo = fp_right_nullspace(k, &constraints, 37);
        if w_eo.len() != 16 {
            return Err(format!("Expected dim W_{{E_O}} == 16, got {}", w_eo.len()));
        }

        Ok(Self {
            p,
            n_eval,
            dim_v1: 15,
            dim_v2: 37,
            dim_v3: 59,
            eval_pts,
            sextic_exps,
            v1_polys,
            v1_eval,
            v2_recipes,
            v2_eval,
            v3_eval,
            zero_div,
            w_eo,
            v2_at_all_smooth,
        })
    }

    /// Exact Khuri-Makdisi divisor class `[P] - [O] in J(D'_8)(F_p)` for `P = smooth_pts[pt_idx]`.
    pub fn point_divisor(&self, k: &Fp, pt_idx: usize) -> KmDiv8 {
        let v2_p = &self.v2_at_all_smooth[pt_idx];
        // Evaluate each of the 16 basis vectors of W_{E_O} at P
        let mut eval_row = vec![0u64; 16];
        for (bi, w_vec) in self.w_eo.iter().enumerate() {
            let mut acc = 0u64;
            for j in 0..37 {
                if w_vec[j] != 0 && v2_p[j] != 0 {
                    acc = k.add(acc, k.mul(w_vec[j], v2_p[j]));
                }
            }
            eval_row[bi] = acc;
        }
        let ker = fp_right_nullspace(k, &[eval_row], 16);
        assert_eq!(ker.len(), 15, "point P must impose codim-1 on W_{{E_O}}");
        let mut rows = vec![vec![0u64; 37]; 15];
        for (ri, comb) in ker.iter().enumerate() {
            for bi in 0..16 {
                let c = comb[bi];
                if c != 0 {
                    for j in 0..37 {
                        if self.w_eo[bi][j] != 0 {
                            rows[ri][j] = k.add(rows[ri][j], k.mul(c, self.w_eo[bi][j]));
                        }
                    }
                }
            }
        }
        KmDiv8 {
            rref: fp_rref(k, &rows),
        }
    }

    /// Evaluate a `W_A` basis (`15 x 37`) at all `n_eval` points -> `15 x n_eval`.
    fn eval_subspace_v2(&self, k: &Fp, w: &KmDiv8) -> Vec<Vec<u64>> {
        let mut out = vec![vec![0u64; self.n_eval]; w.rref.len()];
        for (ri, row) in w.rref.iter().enumerate() {
            for j in 0..37 {
                let c = row[j];
                if c != 0 {
                    for col in 0..self.n_eval {
                        if self.v2_eval[j][col] != 0 {
                            out[ri][col] = k.add(out[ri][col], k.mul(c, self.v2_eval[j][col]));
                        }
                    }
                }
            }
        }
        out
    }

    /// Core Khuri-Makdisi `addflip(W_A, W_B)` computing `W_C = -(W_A + W_B)` in `J(D'_8)`.
    /// Uses exact product `W_A * W_B = H^0(4 D_0 - A - B)` (`dim 37` inside `V_4`),
    /// which preserves exact multiplicities even when `gcd(A, B) != 0` (e.g. `A == B` or shared `E_O`).
    pub fn addflip(&self, k: &Fp, a: &KmDiv8, b: &KmDiv8) -> KmDiv8 {
        let a_eval = self.eval_subspace_v2(k, a);
        let b_eval = self.eval_subspace_v2(k, b);

        // 1. Span M_AB = W_A * W_B = H^0(4 D_0 - A - B) (dim 37 in F_p^{n_eval})
        let mut mab: Vec<Vec<u64>> = Vec::with_capacity(37);
        let mut echelon: Vec<(usize, Vec<u64>)> = Vec::with_capacity(37);
        'outer_ab: for a_row in &a_eval {
            for b_row in &b_eval {
                let prod: Vec<u64> = (0..self.n_eval)
                    .map(|c| k.mul(a_row[c], b_row[c]))
                    .collect();
                if fp_try_insert_basis(k, &mut echelon, prod.clone()) {
                    mab.push(prod);
                    if mab.len() == 37 {
                        break 'outer_ab;
                    }
                }
            }
        }
        assert_eq!(
            mab.len(),
            37,
            "W_A * W_B must span H^0(4 D_0 - A - B) of dim 37"
        );

        // 2. Extract I = H^0(3 D_0 - A - B) = { s in V_3 : s * u_r in M_AB } (exact dim 15!)
        let h_mab = fp_right_nullspace(k, &mab, self.n_eval); // (n_eval - 37) x n_eval
        let mut rng = Prng::new(0xADD_F11B_0008 ^ self.p);
        let mut i_constraints: Vec<Vec<u64>> = Vec::new();
        let mut ker_i = Vec::new();
        for trial in 0..4 {
            // Generic section u in V_1
            let mut u_eval = vec![0u64; self.n_eval];
            for bi in 0..15 {
                let w = 1 + (rng.next_u64() % (self.p - 1));
                for c in 0..self.n_eval {
                    u_eval[c] = k.add(u_eval[c], k.mul(w, self.v1_eval[bi][c]));
                }
            }
            for hrow in &h_mab {
                let hu: Vec<u64> = (0..self.n_eval)
                    .map(|c| k.mul(hrow[c], u_eval[c]))
                    .collect();
                let mut eq = vec![0u64; 59];
                for j in 0..59 {
                    let mut dot = 0u64;
                    for c in 0..self.n_eval {
                        if hu[c] != 0 && self.v3_eval[j][c] != 0 {
                            dot = k.add(dot, k.mul(hu[c], self.v3_eval[j][c]));
                        }
                    }
                    eq[j] = dot;
                }
                i_constraints.push(eq);
            }
            if trial >= 1 {
                ker_i = fp_right_nullspace(k, &i_constraints, 59);
                if ker_i.len() == 15 {
                    break;
                }
            }
        }
        assert_eq!(
            ker_i.len(),
            15,
            "I = H^0(3 D_0 - A - B) must have exact dim 15"
        );

        // 3. Pick a generic s in I (div_0(s) = A + B + C, deg C = 22)
        let mut s_eval = vec![0u64; self.n_eval];
        for comb in &ker_i {
            let w = 1 + (rng.next_u64() % (self.p - 1));
            for j in 0..59 {
                let wc = k.mul(w, comb[j]);
                if wc != 0 {
                    for c in 0..self.n_eval {
                        s_eval[c] = k.add(s_eval[c], k.mul(wc, self.v3_eval[j][c]));
                    }
                }
            }
        }

        let active: Vec<usize> = (0..self.n_eval).filter(|&c| s_eval[c] != 0).collect();
        assert!(
            active.len() > 66,
            "Need > 66 non-zero eval points for s, got {}",
            active.len()
        );
        let s_vals: Vec<u64> = active.iter().map(|&c| s_eval[c]).collect();
        let s_inv = k.batch_inv(&s_vals);

        let v3_sub: Vec<Vec<u64>> = self
            .v3_eval
            .iter()
            .map(|row| active.iter().map(|&c| row[c]).collect())
            .collect();
        let h_v3_sub = fp_right_nullspace(k, &v3_sub, active.len()); // (|S| - 59) x |S|

        let v2_sub: Vec<Vec<u64>> = self
            .v2_eval
            .iter()
            .map(|row| active.iter().map(|&c| row[c]).collect())
            .collect();

        // 4. W_C = { f in V_2 : f * (m_r / s) in V_3 } for generic m_r in M_AB = H^0(4 D_0 - A - B)!
        let mut constraints: Vec<Vec<u64>> = Vec::new();
        for trial in 0..4 {
            let mut m_comb = vec![0u64; active.len()];
            for m_row in &mab {
                let wm = 1 + (rng.next_u64() % (self.p - 1));
                for (pos, &c) in active.iter().enumerate() {
                    m_comb[pos] = k.add(m_comb[pos], k.mul(wm, m_row[c]));
                }
            }
            let ratios: Vec<u64> = (0..active.len())
                .map(|pos| k.mul(m_comb[pos], s_inv[pos]))
                .collect();

            for hrow in &h_v3_sub {
                let hr: Vec<u64> = (0..active.len())
                    .map(|pos| k.mul(hrow[pos], ratios[pos]))
                    .collect();
                let mut eq = vec![0u64; 37];
                for j in 0..37 {
                    let mut dot = 0u64;
                    for pos in 0..active.len() {
                        if hr[pos] != 0 && v2_sub[j][pos] != 0 {
                            dot = k.add(dot, k.mul(hr[pos], v2_sub[j][pos]));
                        }
                    }
                    eq[j] = dot;
                }
                constraints.push(eq);
            }

            if trial >= 1 {
                let wc = fp_right_nullspace(k, &constraints, 37);
                if wc.len() == 15 {
                    return KmDiv8 {
                        rref: fp_rref(k, &wc),
                    };
                }
            }
        }
        let wc = fp_right_nullspace(k, &constraints, 37);
        assert_eq!(wc.len(), 15, "W_C must have exact dimension 15");
        KmDiv8 {
            rref: fp_rref(k, &wc),
        }
    }

    #[inline]
    pub fn neg(&self, k: &Fp, a: &KmDiv8) -> KmDiv8 {
        self.addflip(k, a, &self.zero_div)
    }

    #[inline]
    pub fn add(&self, k: &Fp, a: &KmDiv8, b: &KmDiv8) -> KmDiv8 {
        let flipped = self.addflip(k, a, b);
        self.neg(k, &flipped)
    }

    /// Exact canonical zero test on `J(D'_8)`: `A ~ D_0` iff there exists a non-zero
    /// `s in V_1 = H^0(D_0)` such that `s * V_1 subset W_A = H^0(2 D_0 - A)`.
    /// Works across ANY representative `A` in the 14-dimensional linear system `|D_0|`!
    pub fn is_zero(&self, k: &Fp, a: &KmDiv8) -> bool {
        if *a == self.zero_div {
            return true;
        }
        let a_eval = self.eval_subspace_v2(k, a);
        let h_a = fp_right_nullspace(k, &a_eval, self.n_eval); // (n_eval - 15) x n_eval
        let mut rng = Prng::new(0x15_2E40_0008 ^ self.p);
        let mut eqs: Vec<Vec<u64>> = Vec::new();
        for _ in 0..2 {
            // Generic u in V_1
            let mut u_eval = vec![0u64; self.n_eval];
            for bi in 0..15 {
                let w = 1 + (rng.next_u64() % (self.p - 1));
                for c in 0..self.n_eval {
                    u_eval[c] = k.add(u_eval[c], k.mul(w, self.v1_eval[bi][c]));
                }
            }
            for hrow in &h_a {
                let hu: Vec<u64> = (0..self.n_eval)
                    .map(|c| k.mul(hrow[c], u_eval[c]))
                    .collect();
                let mut eq = vec![0u64; 15];
                for bi in 0..15 {
                    let mut dot = 0u64;
                    for c in 0..self.n_eval {
                        if hu[c] != 0 && self.v1_eval[bi][c] != 0 {
                            dot = k.add(dot, k.mul(hu[c], self.v1_eval[bi][c]));
                        }
                    }
                    eq[bi] = dot;
                }
                eqs.push(eq);
            }
        }
        !fp_right_nullspace(k, &eqs, 15).is_empty()
    }

    /// Exact canonical divisor-class equality `[A - D_0] == [B - D_0]` in `J(D'_8)`.
    pub fn equiv(&self, k: &Fp, a: &KmDiv8, b: &KmDiv8) -> bool {
        if *a == *b {
            return true;
        }
        let nb = self.neg(k, b);
        let diff = self.addflip(k, a, &nb); // -(A - B) = B - A
        self.is_zero(k, &diff)
    }

    pub fn mul_u256(&self, k: &Fp, d: &KmDiv8, scalar: U256) -> KmDiv8 {
        if scalar.is_zero() || self.is_zero(k, d) {
            return self.zero_div.clone();
        }
        let bits = scalar.bits();
        let mut acc = self.zero_div.clone();
        for i in (0..bits).rev() {
            acc = self.add(k, &acc, &acc);
            if scalar.bit(i) {
                acc = self.add(k, &acc, d);
            }
        }
        acc
    }

    /// Pure algebraic target descent on `J(D'_8)`:
    /// Given `W_T = H^0(2 D_0 - E_T)` (`dim 15`), fix 12 distinct allowed points ->
    /// 3D subspace `(q_0, q_1, q_2)` in `W_T`, then amortize across 48 choices of 13th
    /// point `B_{13}` -> 2D pencil `(u_0, u_1)` -> 1 batch inversion bucketing
    /// `t_R = -u_0(R)/u_1(R)`. Any bucket with count == 9 yields
    /// `T == [D_0] - sum_{i=1}^{13} [B_i] - sum_{j=1}^9 [Q_j]`.
    pub fn algebraic_target_decompose(
        &self,
        octic: &PlaneOctic8,
        target: &KmDiv8,
        allowed_pts: &[usize],
        seed: u64,
        max_twelve_tuples: usize,
    ) -> Option<Vec<usize>> {
        let k = &octic.k;
        let p = k.p;
        let m_all = octic.smooth_pts.len();
        let mut is_allowed = vec![false; m_all];
        for &idx in allowed_pts {
            is_allowed[idx] = true;
        }

        // Pre-evaluate all 15 basis vectors of W_T at all smooth points (`15 x m_all`)
        let mut wt_all = vec![vec![0u64; m_all]; 15];
        for (ri, row) in target.rref.iter().enumerate() {
            for pi in 0..m_all {
                let mut acc = 0u64;
                for j in 0..37 {
                    if row[j] != 0 && self.v2_at_all_smooth[pi][j] != 0 {
                        acc = k.add(acc, k.mul(row[j], self.v2_at_all_smooth[pi][j]));
                    }
                }
                wt_all[ri][pi] = acc;
            }
        }

        // Exclude any smooth point already in supp(E_T) (where ALL 15 basis vectors vanish)
        let mut in_supp_et = vec![false; m_all];
        for pi in 0..m_all {
            if (0..15).all(|ri| wt_all[ri][pi] == 0) {
                in_supp_et[pi] = true;
            }
        }
        let pool: Vec<usize> = allowed_pts
            .iter()
            .copied()
            .filter(|&pi| !in_supp_et[pi])
            .collect();
        if pool.len() < 22 {
            return None;
        }

        let mut rng = Prng::new(seed ^ 0x7A46_E708);
        let mut counts = vec![0u16; p as usize];
        let mut slopes = vec![u64::MAX; m_all];
        let mut touched = Vec::with_capacity(m_all);

        for _twelve in 0..max_twelve_tuples {
            let mut base12 = Vec::with_capacity(12);
            let mut in12 = vec![false; m_all];
            while base12.len() < 12 {
                let pick = pool[(rng.next_u64() as usize) % pool.len()];
                if !in12[pick] {
                    in12[pick] = true;
                    base12.push(pick);
                }
            }
            let mut mat = vec![vec![0u64; 15]; 12];
            for (ci, &pi) in base12.iter().enumerate() {
                for ri in 0..15 {
                    mat[ci][ri] = wt_all[ri][pi];
                }
            }
            let ker3 = fp_right_nullspace(k, &mat, 15);
            if ker3.len() != 3 {
                continue;
            }
            // Evaluate 3D subspace q0, q1, q2 on pool
            let mut q0 = vec![0u64; m_all];
            let mut q1 = vec![0u64; m_all];
            let mut q2 = vec![0u64; m_all];
            for &pi in &pool {
                if in12[pi] {
                    continue;
                }
                let mut a0 = 0u64;
                let mut a1 = 0u64;
                let mut a2 = 0u64;
                for ri in 0..15 {
                    let wv = wt_all[ri][pi];
                    if wv != 0 {
                        if ker3[0][ri] != 0 {
                            a0 = k.add(a0, k.mul(ker3[0][ri], wv));
                        }
                        if ker3[1][ri] != 0 {
                            a1 = k.add(a1, k.mul(ker3[1][ri], wv));
                        }
                        if ker3[2][ri] != 0 {
                            a2 = k.add(a2, k.mul(ker3[2][ri], wv));
                        }
                    }
                }
                q0[pi] = a0;
                q1[pi] = a1;
                q2[pi] = a2;
            }

            // Amortize across 48 choices of 13th point B_{13}
            for _thirteen in 0..48 {
                let p13 = pool[(rng.next_u64() as usize) % pool.len()];
                if in12[p13] || q2[p13] == 0 {
                    continue;
                }
                let c2 = q2[p13];
                let c0 = q0[p13];
                let c1 = q1[p13];
                let mut u0 = vec![0u64; m_all];
                let mut u1 = vec![0u64; m_all];
                let mut denoms = Vec::with_capacity(pool.len());
                let mut cand_pts = Vec::with_capacity(pool.len());
                for &pi in &pool {
                    if in12[pi] || pi == p13 {
                        continue;
                    }
                    let v0 = k.sub(k.mul(c2, q0[pi]), k.mul(c0, q2[pi]));
                    let v1 = k.sub(k.mul(c2, q1[pi]), k.mul(c1, q2[pi]));
                    u0[pi] = v0;
                    u1[pi] = v1;
                    if v1 != 0 {
                        cand_pts.push(pi);
                        denoms.push(v1);
                    }
                }
                let invs = k.batch_inv(&denoms);
                touched.clear();
                for (pos, &pi) in cand_pts.iter().enumerate() {
                    let t = k.neg(k.mul(u0[pi], invs[pos]));
                    slopes[pi] = t;
                    let tu = t as usize;
                    if counts[tu] == 0 {
                        touched.push(tu);
                    }
                    counts[tu] += 1;
                }
                let mut hit_t = None;
                for &tu in &touched {
                    if counts[tu] == 9 && hit_t.is_none() {
                        hit_t = Some(tu as u64);
                    }
                    counts[tu] = 0;
                }
                if let Some(t_val) = hit_t {
                    let mut pts22 = base12.clone();
                    pts22.push(p13);
                    for &pi in &cand_pts {
                        if slopes[pi] == t_val {
                            pts22.push(pi);
                        }
                    }
                    if pts22.len() == 22 && pts22.iter().all(|&pi| is_allowed[pi]) {
                        return Some(pts22);
                    }
                }
            }
        }
        None
    }
}

// ---------------------------------------------------------------------------
// Diem Line-Section Census & Canonical Adjoint Quintic 2LP Relation Collector
// ---------------------------------------------------------------------------

/// Receipt from exact Diem line-section scan on `D'_8(F_p)`.
#[derive(Clone, Debug)]
pub struct DiemLineScanReceipt {
    pub p: u64,
    pub smooth_pts: usize,
    pub point_pairs_scanned: u64,
    pub split_lines_deg8_found: usize,
    pub expected_p2_over_40320: f64,
    pub ops: OpCounter,
    pub relations: Vec<Vec<usize>>,
}

/// Exhaustively scan all `F_p`-lines through pairs of smooth points of `D'_8(F_p)`
/// using 1 Montgomery batch inversion per anchor point, finding EVERY completely
/// split `(1^8)` Diem line section!
pub fn scan_diem_line_sections(octic: &PlaneOctic8) -> DiemLineScanReceipt {
    let k = &octic.k;
    let p = k.p;
    let start_ops = k.ops();
    let m = octic.smooth_pts.len();
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m);
    let mut relations: Vec<Vec<usize>> = Vec::new();
    let mut pairs_scanned = 0u64;

    for a in 0..m {
        let (xa, ya) = octic.smooth_pts[a];
        let mut dxs = Vec::with_capacity(m - a);
        let mut bs = Vec::with_capacity(m - a);
        let mut vert_pts = Vec::new();
        for (b, &(xb, _)) in octic.smooth_pts.iter().enumerate().skip(a + 1) {
            pairs_scanned += 1;
            if xb == xa {
                vert_pts.push(b);
            } else {
                dxs.push(k.sub(xb, xa));
                bs.push(b);
            }
        }
        // Check vertical line x == xa (only when `a` is the smallest index with x == xa)
        if vert_pts.len() == 7 && !octic.smooth_pts[..a].iter().any(|&(x, _)| x == xa) {
            let mut line = Vec::with_capacity(8);
            line.push(a);
            line.extend_from_slice(&vert_pts);
            relations.push(line);
        }

        let inv_dx = k.batch_inv(&dxs);
        touched.clear();
        for (pos, &b) in bs.iter().enumerate() {
            let (_, yb) = octic.smooth_pts[b];
            let slope = k.mul(k.sub(yb, ya), inv_dx[pos]);
            slopes[b] = slope;
            let su = slope as usize;
            if counts[su] == 0 {
                touched.push(su);
            }
            counts[su] += 1;
        }
        let mut hot = Vec::new();
        for &su in &touched {
            if counts[su] == 7 {
                hot.push(su as u64);
            }
            counts[su] = 0;
        }
        for slope in hot {
            // Only emit when `a` is the first point on this line (dedup by min index!)
            let mut already_seen = false;
            for &(xc, yc) in octic.smooth_pts.iter().take(a) {
                if xc != xa && k.mul(slope, k.sub(xc, xa)) == k.sub(yc, ya) {
                    already_seen = true;
                    break;
                }
            }
            if already_seen {
                continue;
            }
            let mut line = Vec::with_capacity(8);
            line.push(a);
            for &b in &bs {
                if slopes[b] == slope {
                    line.push(b);
                }
            }
            if line.len() == 8 {
                relations.push(line);
            }
        }
    }

    let ops = k.ops().delta_since(start_ops);
    DiemLineScanReceipt {
        p,
        smooth_pts: m,
        point_pairs_scanned: pairs_scanned,
        split_lines_deg8_found: relations.len(),
        expected_p2_over_40320: (p as f64) * (p as f64) / 40_320.0,
        ops,
        relations,
    }
}

/// Collect completely split canonical adjoint quintic (`dim K = 8`, `deg 14`) relations
/// on `D'_8(F_p)` by fixing 5 FB points (3D subspace `(q_0, q_1, q_2)`) and sweeping
/// 6th points `P_6` -> 2D pencil `(u_0, u_1)` -> 1 batch inversion bucket sieve for
/// buckets with 8 smooth rational residual roots (`6 + 8 = 14` distinct smooth points!).
pub fn collect_canonical_quintic_relations(
    octic: &PlaneOctic8,
    target_rels: usize,
    seed: u64,
    max_five_tuples: usize,
) -> (Vec<Vec<usize>>, u64) {
    let k = &octic.k;
    let p = k.p;
    let m = octic.smooth_pts.len();
    let q_exps = monomial_exponents(5);
    debug_assert_eq!(q_exps.len(), QUINTIC_MONOMIALS);

    // Build 8-dim canonical adjoint quintic space K (vanishing at all 13 nodes)
    let mut node_mat = vec![vec![0u64; QUINTIC_MONOMIALS]; OCTIC_NODES];
    for (ni, &(nx, ny)) in octic.nodes.iter().enumerate() {
        let mut xp = [1u64; 6];
        let mut yp = [1u64; 6];
        for i in 1..=5 {
            xp[i] = k.mul(xp[i - 1], nx);
            yp[i] = k.mul(yp[i - 1], ny);
        }
        for (mi, &(a, b)) in q_exps.iter().enumerate() {
            node_mat[ni][mi] = k.mul(xp[a], yp[b]);
        }
    }
    let k_polys = fp_right_nullspace(k, &node_mat, QUINTIC_MONOMIALS);
    if k_polys.len() != 8 {
        return (Vec::new(), 0);
    }

    // Evaluate all 8 canonical basis quintics at all m smooth points (`8 x m`)
    let mut k_eval = vec![vec![0u64; m]; 8];
    for pi in 0..m {
        let (x, y) = octic.smooth_pts[pi];
        let mut xp = [1u64; 6];
        let mut yp = [1u64; 6];
        for i in 1..=5 {
            xp[i] = k.mul(xp[i - 1], x);
            yp[i] = k.mul(yp[i - 1], y);
        }
        for bi in 0..8 {
            let mut acc = 0u64;
            for (mi, &(a, b)) in q_exps.iter().enumerate() {
                if k_polys[bi][mi] != 0 {
                    acc = k.add(acc, k.mul(k_polys[bi][mi], k.mul(xp[a], yp[b])));
                }
            }
            k_eval[bi][pi] = acc;
        }
    }

    let mut rng = Prng::new(seed ^ 0xCA40_1C08);
    let mut rels: Vec<Vec<usize>> = Vec::with_capacity(target_rels);
    let mut seen_rels: std::collections::HashSet<Vec<usize>> =
        std::collections::HashSet::with_capacity(target_rels * 2);
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m);
    let mut pencils_swept = 0u64;

    for _five in 0..max_five_tuples {
        if rels.len() >= target_rels {
            break;
        }
        let mut base5 = Vec::with_capacity(5);
        let mut in5 = vec![false; m];
        while base5.len() < 5 {
            let pick = (rng.next_u64() as usize) % m;
            if !in5[pick] {
                in5[pick] = true;
                base5.push(pick);
            }
        }
        let mut mat = vec![vec![0u64; 8]; 5];
        for (ri, &pi) in base5.iter().enumerate() {
            for bi in 0..8 {
                mat[ri][bi] = k_eval[bi][pi];
            }
        }
        let ker3 = fp_right_nullspace(k, &mat, 8);
        if ker3.len() != 3 {
            continue;
        }
        // Evaluate q0, q1, q2 on all m smooth points
        let mut q0 = vec![0u64; m];
        let mut q1 = vec![0u64; m];
        let mut q2 = vec![0u64; m];
        for pi in 0..m {
            let mut a0 = 0u64;
            let mut a1 = 0u64;
            let mut a2 = 0u64;
            for bi in 0..8 {
                let kv = k_eval[bi][pi];
                if kv != 0 {
                    if ker3[0][bi] != 0 {
                        a0 = k.add(a0, k.mul(ker3[0][bi], kv));
                    }
                    if ker3[1][bi] != 0 {
                        a1 = k.add(a1, k.mul(ker3[1][bi], kv));
                    }
                    if ker3[2][bi] != 0 {
                        a2 = k.add(a2, k.mul(ker3[2][bi], kv));
                    }
                }
            }
            q0[pi] = a0;
            q1[pi] = a1;
            q2[pi] = a2;
        }

        // Sweep up to 32 choices of 6th point P_6 (amortizing the 5x8 solve!)
        for _six in 0..32 {
            if rels.len() >= target_rels {
                break;
            }
            let p6 = (rng.next_u64() as usize) % m;
            if in5[p6] || q2[p6] == 0 {
                continue;
            }
            let c2 = q2[p6];
            let c0 = q0[p6];
            let c1 = q1[p6];
            // u0 = c2 * q0 - c0 * q2, u1 = c2 * q1 - c1 * q2 (both vanish at base5 and p6)
            let mut u0 = vec![0u64; m];
            let mut u1 = vec![0u64; m];
            let mut denoms = Vec::with_capacity(m);
            let mut cands = Vec::with_capacity(m);
            for pi in 0..m {
                if in5[pi] || pi == p6 {
                    continue;
                }
                let v0 = k.sub(k.mul(c2, q0[pi]), k.mul(c0, q2[pi]));
                let v1 = k.sub(k.mul(c2, q1[pi]), k.mul(c1, q2[pi]));
                u0[pi] = v0;
                u1[pi] = v1;
                if v1 != 0 {
                    cands.push(pi);
                    denoms.push(v1);
                }
            }
            let invs = k.batch_inv(&denoms);
            pencils_swept += 1;
            touched.clear();
            for (pos, &pi) in cands.iter().enumerate() {
                let t = k.neg(k.mul(u0[pi], invs[pos]));
                slopes[pi] = t;
                let tu = t as usize;
                if counts[tu] == 0 {
                    touched.push(tu);
                }
                counts[tu] += 1;
            }
            let mut hot = Vec::new();
            for &tu in &touched {
                if counts[tu] == 8 {
                    hot.push(tu as u64);
                }
                counts[tu] = 0;
            }
            for t in hot {
                let mut rel14 = Vec::with_capacity(14);
                rel14.extend_from_slice(&base5);
                rel14.push(p6);
                for &pi in &cands {
                    if slopes[pi] == t {
                        rel14.push(pi);
                    }
                }
                if rel14.len() == 14 {
                    rel14.sort_unstable();
                    if seen_rels.insert(rel14.clone()) {
                        rels.push(rel14);
                        if rels.len() >= target_rels {
                            break;
                        }
                    }
                }
            }
        }
    }
    (rels, pencils_swept)
}

/// Complete coordinate-only DLP receipt on the Brill-Noether plane octic `J(D'_8)(F_p)`.
#[derive(Clone, Debug)]
pub struct Phi8DlpReceipt {
    pub p: u64,
    pub smooth_pts: usize,
    pub fb_size: usize,
    pub diem_lines_found: usize,
    pub canonical_rels_collected: usize,
    pub canonical_pencils_swept: u64,
    pub contraction_stats: ContractionStats,
    pub recovered_order: U256,
    pub d_hat: U256,
    pub verified_on_jac_d8: bool,
    pub total_fpm: u64,
    pub setup_fpm: u64,
    pub relation_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// Pure-IC certification of a prime-order subgroup `(D_1, r, ord_raw)` on `J(D'_8)(F_p)`
/// using canonical-quintic relation-lattice Multi-Prime CRT + SQUFOF.
pub fn certify_octic_prime_subgroup(
    octic: &PlaneOctic8,
    km: &KhuriMakdisiOctic,
    seed: u64,
) -> Result<(KmDiv8, U256, U256), String> {
    let k = &octic.k;
    let saved = k.ops();
    let m = octic.smooth_pts.len();
    let col_k = m;
    let total_cols = m + 1;
    let (canon_rels, _) = collect_canonical_quintic_relations(octic, m + 18, seed, 25_000);
    let mut raw_rows: Vec<IntRow> = Vec::with_capacity(canon_rels.len());
    for rel in &canon_rels {
        let mut row: IntRow = Vec::with_capacity(15);
        for &pi in rel {
            if pi != 0 {
                row.push((pi - 1, 1));
            }
        }
        row.push((col_k - 1, -1));
        raw_rows.push(row);
    }
    let sys = peel_2core_and_contract(&raw_rows, total_cols - 1, total_cols - 1, 0, 40, None, k);
    let n_act = sys.active_cols.len();
    if sys.rows_int.len() < n_act + 2 {
        k.reset_ops();
        k.charge(saved);
        return Err(format!(
            "Insufficient canonical rows for order certification (rows={}, n_act={})",
            sys.rows_int.len(),
            n_act
        ));
    }
    // Use point P_1 = [smooth_pts[1]] - [O], which is literally unit vector e_0!
    let p1 = km.point_divisor(k, 1);
    let col0 = *sys
        .global_to_active
        .get(&0)
        .ok_or("Point P_1 not in active columns")?;
    let mut v1 = vec![0i64; n_act];
    v1[col0] = 1;

    let (ord_raw, _, _, _) = recover_order_via_crt(&sys, &v1, 1, seed ^ 0x0C71, k, &mut |cand| {
        let md = km.mul_u256(k, &p1, cand);
        km.is_zero(k, &md)
    })
    .ok_or_else(|| {
        format!(
            "CRT order recovery on J(D'_8) failed (n_act={n_act}, rows={})",
            sys.rows_int.len()
        )
    })?;

    let factors = factor_u256(ord_raw);
    let best_r = factors
        .iter()
        .rev()
        .find(|&&(q, mult)| mult == 1 && validate_subgroup(k.p, ord_raw, q, Some(m)).is_ok())
        .map(|&(q, _)| q)
        .ok_or_else(|| {
            format!("No large prime factor passing validate_subgroup in ord(P_1)={ord_raw}")
        })?;
    let cofactor = ord_raw.div_rem(best_r).0;
    let d1 = km.mul_u256(k, &p1, cofactor);
    assert!(!km.is_zero(k, &d1));
    assert!(km.is_zero(k, &km.mul_u256(k, &d1, best_r)));

    k.reset_ops();
    k.charge(saved);
    Ok((d1, best_r, ord_raw))
}

/// Coordinate-only Pure-IC DLP solver on `J(D'_8)(F_p)` using:
/// - Diem `2LP` line sections + Canonical Adjoint Quintic `2LP` pencil sieve,
/// - Bounded-degree `D_cap` contraction,
/// - Pure algebraic Khuri-Makdisi target descent,
/// - Either Order-Free Multi-Prime CRT Sparse Wiedemann (`r_opt = None`) or
///   direct `U256` Sparse Wiedemann (`r_opt = Some(r)`),
///   verifying `[d_hat] D_1 == D_2` directly on `J(D'_8)(F_p)`!
pub fn solve_phi8_plane_octic_dlp(
    octic: &PlaneOctic8,
    km: &KhuriMakdisiOctic,
    d1: &KmDiv8,
    d2: &KmDiv8,
    r_opt: Option<U256>,
    d_cap: usize,
    seed: u64,
) -> Result<Phi8DlpReceipt, String> {
    let k = &octic.k;
    k.reset_ops();
    let ops0 = k.ops();

    let m = octic.smooth_pts.len();
    let fb_limit = (m * 70 / 100).max(20).min(m);
    let col_k = m;
    let col_h = m + 1;
    let total_cols = m + 2;
    let ops_setup = k.ops().delta_since(ops0);

    let ops_rel_start = k.ops();
    let line_scan = scan_diem_line_sections(octic);
    let target_rels = m + 18;
    let (canon_rels, pencils_swept) =
        collect_canonical_quintic_relations(octic, target_rels, seed, 25_000);
    let ops_rel = k.ops().delta_since(ops_rel_start);

    let mut global_map = vec![0usize; total_cols];
    let mut next_id = 0usize;
    let use_lines = line_scan.relations.len() >= 2;
    for slot in global_map.iter_mut().take(fb_limit).skip(1) {
        *slot = next_id;
        next_id += 1;
    }
    global_map[col_k] = next_id;
    next_id += 1;
    if use_lines {
        global_map[col_h] = next_id;
        next_id += 1;
    }
    let fb_cols = next_id;
    for slot in global_map.iter_mut().take(m).skip(fb_limit) {
        *slot = next_id;
        next_id += 1;
    }
    let mapped_total_cols = next_id;

    let mut raw_rows: Vec<IntRow> =
        Vec::with_capacity(canon_rels.len() + line_scan.relations.len());
    for rel in &canon_rels {
        let mut row: IntRow = Vec::with_capacity(15);
        for &pi in rel {
            if pi != 0 {
                row.push((global_map[pi], 1));
            }
        }
        row.push((global_map[col_k], -1));
        raw_rows.push(row);
    }
    if use_lines {
        for rel in &line_scan.relations {
            let mut row: IntRow = Vec::with_capacity(9);
            for &pi in rel {
                if pi != 0 {
                    row.push((global_map[pi], 1));
                }
            }
            row.push((global_map[col_h], -1));
            raw_rows.push(row);
        }
    }

    let ops_la_start = k.ops();
    let sys = peel_2core_and_contract(&raw_rows, fb_cols, mapped_total_cols, d_cap, 40, r_opt, k);
    let n_active = sys.active_cols.len();
    let active_rows_count = if r_opt.is_some() {
        sys.rows_mod.len()
    } else {
        sys.rows_int.len()
    };
    if active_rows_count < n_active + 2 {
        return Err(format!(
            "Phi_8 relation deficit: canon_rels={}, lines={}, rows={}, n_active={}",
            canon_rels.len(),
            line_scan.relations.len(),
            active_rows_count,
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

    // 3. Algebraic Khuri-Makdisi Target Descent for 0 (canceling D_0!), D_1, and D_1 + D_2
    let ops_desc_start = k.ops();
    let pts_zero = km
        .algebraic_target_decompose(octic, &km.zero_div, &allowed_pts, seed ^ 1, 25_000)
        .ok_or_else(|| {
            format!(
                "Phi_8 target descent failed on zero_div (allowed={})",
                allowed_pts.len()
            )
        })?;
    let pts_d1 = km
        .algebraic_target_decompose(octic, d1, &allowed_pts, seed ^ 2, 25_000)
        .ok_or_else(|| {
            format!(
                "Phi_8 target descent failed on d1 (allowed={})",
                allowed_pts.len()
            )
        })?;
    let d_mix = km.add(k, d1, d2);
    let pts_mix = km
        .algebraic_target_decompose(octic, &d_mix, &allowed_pts, seed ^ 3, 25_000)
        .ok_or_else(|| {
            format!(
                "Phi_8 target descent failed on d1+d2 (allowed={})",
                allowed_pts.len()
            )
        })?;
    let ops_desc = k.ops().delta_since(ops_desc_start);

    let build_target_vec = |pts_t: &[usize]| -> Vec<i64> {
        let mut v = vec![0i64; n_active];
        for &pi in &pts_zero {
            if pi != 0 {
                let col = sys.global_to_active[&global_map[pi]];
                v[col] += 1;
            }
        }
        for &pi in pts_t {
            if pi != 0 {
                let col = sys.global_to_active[&global_map[pi]];
                v[col] -= 1;
            }
        }
        v
    };
    let v1_active = build_target_vec(&pts_d1);
    let v2_active = build_target_vec(&pts_mix);

    // 4. Solve via U256 Sparse Wiedemann (known r) or Order-Free Multi-Prime CRT Sparse Wiedemann!
    let ops_solve_start = k.ops();
    let (recovered_order, d_hat) = if let Some(r) = r_opt {
        let x_vec = solve_right_nullvector_u256(&sys.rows_mod, n_active, r, seed ^ 0xF108, k)
            .ok_or("Phi_8 U256 Sparse Wiedemann failed")?;
        let mut s1 = U256::ZERO;
        let mut s2 = U256::ZERO;
        for i in 0..n_active {
            if v1_active[i] != 0 {
                s1 = s1.add_mod(U256::from_i64_mod(v1_active[i], r).mul_mod(x_vec[i], r), r);
            }
            if v2_active[i] != 0 {
                s2 = s2.add_mod(U256::from_i64_mod(v2_active[i], r).mul_mod(x_vec[i], r), r);
            }
        }
        let inv_l1 = s1.inv_mod(r).ok_or("Phi_8 log(D_1) not invertible mod r")?;
        let l2 = s2.sub_mod(s1, r);
        let d_hat = l2.mul_mod(inv_l1, r);
        (r, d_hat)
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
                let m_d1 = km.mul_u256(k, d1, cand_ord);
                km.is_zero(k, &m_d1)
            },
            &mut |cand_d| {
                let m_d1 = km.mul_u256(k, d1, cand_d);
                km.equiv(k, &m_d1, d2)
            },
        )
        .ok_or_else(|| {
            format!(
                "Phi_8 Order-Free CRT Wiedemann failed (n_active={n_active}, rows={})",
                sys.rows_int.len()
            )
        })?;
        (res.recovered_order, res.d_hat)
    };
    let ops_solve = k.ops().delta_since(ops_solve_start);

    let verified = {
        let m_d1 = km.mul_u256(k, d1, d_hat);
        km.equiv(k, &m_d1, d2)
    };
    let total_fpm = k.ops().delta_since(ops0).fpm();
    let _ = ModRow::new();

    Ok(Phi8DlpReceipt {
        p: k.p,
        smooth_pts: m,
        fb_size: fb_cols,
        diem_lines_found: line_scan.split_lines_deg8_found,
        canonical_rels_collected: canon_rels.len(),
        canonical_pencils_swept: pencils_swept,
        contraction_stats: sys.stats,
        recovered_order,
        d_hat,
        verified_on_jac_d8: verified,
        total_fpm,
        setup_fpm: ops_setup.fpm(),
        relation_fpm: ops_rel.fpm(),
        la_fpm: ops_la_pre.fpm() + ops_solve.fpm(),
        descent_fpm: ops_desc.fpm(),
    })
}

// ---------------------------------------------------------------------------
// Dense small-matrix F_p linear algebra & DPoly resultant helpers
// ---------------------------------------------------------------------------

pub(crate) fn fp_rref(k: &Fp, rows: &[Vec<u64>]) -> Vec<Vec<u64>> {
    if rows.is_empty() {
        return Vec::new();
    }
    let cols = rows[0].len();
    let mut mat = rows.to_vec();
    let m = mat.len();
    let mut r = 0usize;
    for c in 0..cols {
        if r >= m {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(r, pr);
        let inv = k.inv(mat[r][c]);
        for cell in mat[r].iter_mut().take(cols).skip(c) {
            if *cell != 0 {
                *cell = k.mul(*cell, inv);
            }
        }
        for i in 0..m {
            if i == r || mat[i][c] == 0 {
                continue;
            }
            let f = mat[i][c];
            mat[i][c] = 0;
            for j in (c + 1)..cols {
                if mat[r][j] != 0 {
                    mat[i][j] = k.sub(mat[i][j], k.mul(f, mat[r][j]));
                }
            }
        }
        r += 1;
    }
    mat.truncate(r);
    mat
}

pub(crate) fn fp_rank(k: &Fp, rows: &[Vec<u64>]) -> usize {
    fp_rref(k, rows).len()
}

pub(crate) fn fp_right_nullspace(k: &Fp, rows: &[Vec<u64>], cols: usize) -> Vec<Vec<u64>> {
    let rref = fp_rref(k, rows);
    let mut piv_cols = Vec::with_capacity(rref.len());
    let mut is_piv = vec![false; cols];
    for row in &rref {
        if let Some(pc) = row.iter().position(|&v| v != 0) {
            piv_cols.push(pc);
            is_piv[pc] = true;
        }
    }
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if is_piv[free_c] {
            continue;
        }
        let mut vec_b = vec![0u64; cols];
        vec_b[free_c] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            if rref[ri][free_c] != 0 {
                vec_b[pc] = k.neg(rref[ri][free_c]);
            }
        }
        basis.push(vec_b);
    }
    basis
}

pub(crate) fn fp_try_insert_basis(
    k: &Fp,
    echelon: &mut Vec<(usize, Vec<u64>)>,
    mut v: Vec<u64>,
) -> bool {
    let n = v.len();
    for (pc, brow) in echelon.iter() {
        let val = v[*pc];
        if val != 0 {
            for j in *pc..n {
                if brow[j] != 0 {
                    v[j] = k.sub(v[j], k.mul(val, brow[j]));
                }
            }
        }
    }
    let Some(new_pc) = v.iter().position(|&x| x != 0) else {
        return false;
    };
    let inv = k.inv(v[new_pc]);
    for val in v.iter_mut().skip(new_pc) {
        if *val != 0 {
            *val = k.mul(*val, inv);
        }
    }
    echelon.push((new_pc, v));
    true
}

pub(crate) fn fp_express_in_basis(k: &Fp, basis: &[Vec<u64>], target: &[u64]) -> Option<Vec<u64>> {
    // Solve B^T * x = target where B is (d x n)
    let d = basis.len();
    let n = target.len();
    let mut aug = vec![vec![0u64; d + 1]; n];
    for j in 0..n {
        for i in 0..d {
            aug[j][i] = basis[i][j];
        }
        aug[j][d] = target[j];
    }
    let rref = fp_rref(k, &aug);
    let mut x = vec![0u64; d];
    for row in &rref {
        let Some(pc) = row[..d].iter().position(|&v| v != 0) else {
            if row[d] != 0 {
                return None;
            }
            continue;
        };
        x[pc] = row[d];
    }
    Some(x)
}

/// Newton interpolation of a polynomial of degree `< vals.len()` passing through `(i, vals[i])`.
fn newton_interpolate_0_to_n(k: &Fp, vals: &[u64]) -> DPoly {
    let n = vals.len();
    let mut dd = vals.to_vec();
    let mut inv_ints = vec![0u64; n];
    for (i, slot) in inv_ints.iter_mut().enumerate().skip(1) {
        *slot = k.inv((i as u64) % k.p);
    }
    for (j, &inv_j) in inv_ints.iter().enumerate().skip(1) {
        for i in (j..n).rev() {
            let diff = k.sub(dd[i], dd[i - 1]);
            dd[i] = k.mul(diff, inv_j);
        }
    }
    // Reconstruct in standard monomial basis via Horner
    let mut acc = DPoly::from_vec(vec![dd[n - 1]]);
    for i in (0..(n - 1)).rev() {
        let lin = DPoly::from_vec(vec![k.neg((i as u64) % k.p), 1]);
        acc = k.dpoly_mul(&acc, &lin);
        acc = k.dpoly_add(&acc, &DPoly::from_vec(vec![dd[i]]));
    }
    acc
}

fn dpoly_eval(k: &Fp, a: &DPoly, x: u64) -> u64 {
    if a.is_zero() {
        return 0;
    }
    let mut acc = *a.c.last().unwrap();
    for i in (0..(a.c.len() - 1)).rev() {
        acc = k.add(k.mul(acc, x), a.c[i]);
    }
    acc
}

fn dpoly_make_monic(k: &Fp, a: &DPoly) -> DPoly {
    if a.is_zero() {
        return DPoly::zero();
    }
    let lc = *a.c.last().unwrap();
    if lc == 1 {
        return a.clone();
    }
    let inv = k.inv(lc);
    DPoly::from_vec(a.c.iter().map(|&v| k.mul(v, inv)).collect())
}

fn dpoly_gcd(k: &Fp, a: &DPoly, b: &DPoly) -> DPoly {
    let mut pa = dpoly_make_monic(k, a);
    let mut pb = dpoly_make_monic(k, b);
    while !pb.is_zero() {
        let r = k.dpoly_rem_monic(&pa, &pb);
        pa = pb;
        pb = dpoly_make_monic(k, &r);
    }
    pa
}

fn dpoly_div_exact_monic(k: &Fp, a: &DPoly, lin: &DPoly) -> DPoly {
    debug_assert_eq!(lin.c.len(), 2);
    let r0 = k.neg(lin.c[0]);
    let d = a.deg();
    let mut q = vec![0u64; d];
    let mut cur = a.c[d];
    for i in (0..d).rev() {
        q[i] = cur;
        cur = k.add(a.c[i], k.mul(cur, r0));
    }
    DPoly::from_vec(q)
}
