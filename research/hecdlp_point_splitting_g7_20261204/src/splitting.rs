//! Genus-7 point-splitting oracles, factor bases (`FB_1`, `Zeta_15`-folded, and dense `B=2`),
//! and Frobenius / Brent-Kung `Quad-1LP` & `Quad-2LP` classifiers.

use std::collections::HashMap;

use crate::curve::{Curve7, Divisor7};
use crate::field::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, mul_mod_u128, neg_mod_u128, pow_mod_u128,
    prime_factors_unique_u128, FieldTables, OpCounter, Rng64,
};
use crate::poly::Poly;

/// Point-splitting acceptance regime on `Jac(C_7)(F_p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    /// Strictly degree-1 places (`(1^7)`, `1/5040` yield at `g=7`), with Pellet parity prefilter.
    ZeroLpPellet,
    /// Degree-1 places + at most 1 irreducible quadratic LP (`(1^7) + (1^5, 2)`, `22/5040` yield).
    Quad1Lp,
    /// Degree-1 places + up to 2 irreducible quadratic LPs (`(1^7) + (1^5, 2) + (1^3, 2^2)`, `127/5040` yield).
    Quad2Lp,
    /// Full Enge-Gaudry `B=2` smoothness (`I_7 = 232 / 5040` yield, including `(1, 2^3)`).
    FullB2,
}

/// Canonical irreducible-quadratic prime divisor `[Q_2(x), +-V_canon(x)]` with `Q_2(x) = x^2 + q_1 x + q_0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuadPrimeHit {
    /// Packed `(q_1 << 32) | q_0` of monic irreducible `Q_2(x) = x^2 + q_1 x + q_0`.
    pub q2_key: u64,
    pub q1: u64,
    pub q0: u64,
    /// Orientation sign in `{-1, 0, +1}` relative to canonical `V_canon(x)` (`0` iff 2-torsion `v mod Q_2 == 0`).
    pub sign: i8,
}

/// Successful decomposition of a reduced divisor `D = [u(x), v(x)]` into degree-1 FB points
/// plus `0..=3` canonical irreducible-quadratic places.
#[derive(Clone, Debug)]
pub struct SplitDecomposition {
    /// Pairs `(fb_idx, sign)` with `sign in {-1, 0, +1}` (`0` for 2-torsion Weierstrass points).
    pub linear_hits: Vec<(usize, i8)>,
    /// Canonical irreducible-quadratic hits (`len <= 3`).
    pub quad_hits: Vec<QuadPrimeHit>,
}

/// Degree-1 factor base `FB_1` and optional `zeta_15` orbit folding / dense `B=2` place index.
#[derive(Clone, Debug)]
pub struct FactorBase7 {
    pub p: u64,
    /// Affine `F_p`-rational points `(x, y_canon)` with `y_canon in [0, (p-1)/2]`.
    pub points: Vec<(u64, u64)>,
    /// Direct map `x -> fb_idx` (`u32::MAX` if `f(x)` is a non-residue).
    pub x_to_idx: Vec<u32>,
    /// `2^{-1} mod p`.
    pub inv2: u64,
}

impl FactorBase7 {
    pub fn build(curve: &Curve7, tables: &FieldTables, setup_ops: &mut OpCounter) -> Self {
        let p = curve.p;
        let mut points = Vec::new();
        let mut x_to_idx = vec![u32::MAX; p as usize];
        for x in 0..p {
            let fx = curve.f.eval(x, p, setup_ops);
            if tables.chi2[fx as usize] >= 0 {
                let y = tables.sqrt[fx as usize];
                x_to_idx[x as usize] = points.len() as u32;
                points.push((x, y));
            }
        }
        let inv2 = fp_inv(p, 2, setup_ops);
        Self {
            p,
            points,
            x_to_idx,
            inv2,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.points.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Maps an affine point `(x, y)` on `C_7(F_p)` to `(fb_idx, sign)` where `sign in {-1, 0, +1}`.
    #[inline]
    pub fn orient_affine_point(&self, x: u64, y: u64) -> Option<(usize, i8)> {
        let idx = self.x_to_idx[(x % self.p) as usize];
        if idx == u32::MAX {
            return None;
        }
        let (_, y_canon) = self.points[idx as usize];
        if y_canon == 0 {
            debug_assert_eq!(y % self.p, 0);
            Some((idx as usize, 0))
        } else if y % self.p == y_canon {
            Some((idx as usize, 1))
        } else {
            debug_assert_eq!((y + y_canon) % self.p, 0);
            Some((idx as usize, -1))
        }
    }
}

/// Coordinate-only `zeta_15` automorphism folding table on `y^2 = x^{15} + a` (`p == 1 mod 30`).
#[derive(Clone, Debug)]
pub struct Zeta15FoldTable {
    pub p: u64,
    pub r: u128,
    pub zeta_pows: [u64; 15],
    pub zeta_inv_pows: [u64; 15],
    /// Eigenvalue `lambda in (Z/rZ)^*` satisfying `sigma(D_1) == [lambda] D_1`, `lambda^{15} == 1 (mod r)`.
    pub lambda: u128,
    pub lambda_pows: [u128; 15],
    /// Number of independent folded degree-1 orbit columns (`<= ceil(|FB_1| / 15)`).
    pub num_orbits: usize,
    /// For each `fb_idx` in `0..fb.len()`, `Some((orbit_col, multiplier_mod_r))` or `None` if fixed with `log == 0`.
    pub fb_orbit_map: Vec<Option<(usize, u128)>>,
}

impl Zeta15FoldTable {
    /// Builds the `zeta_15` folding table purely from public coordinates `(curve, d1, r)`.
    pub fn build(
        curve: &Curve7,
        fb: &FactorBase7,
        tables: &FieldTables,
        d1: &Divisor7,
        r: u128,
        setup_ops: &mut OpCounter,
    ) -> Option<Self> {
        curve.kummer_a?;
        let zeta_pows = tables.zeta15_pows?;
        let zeta_inv_pows = tables.zeta15_inv_pows?;
        let p = curve.p;

        // Compute S = sigma(D_1) and identify lambda among the roots of Z^{15} == 1 (mod r).
        let sigma_d1 = d1.apply_zeta15(1, &zeta_pows, &zeta_inv_pows, p, setup_ops);
        let candidates = roots_of_unity_15_mod_r(r);
        let mut found_lambda = None;
        for &cand in &candidates {
            let lhs = d1.scalar_mul_u128(cand, curve, setup_ops);
            if lhs == sigma_d1 {
                found_lambda = Some(cand);
                break;
            }
        }
        let lambda = found_lambda?;
        let mut lambda_pows = [1u128; 15];
        for k in 1..15 {
            lambda_pows[k] = mul_mod_u128(lambda_pows[k - 1], lambda, r);
        }

        // Partition FB_1 into sigma-orbits {zeta^k * x mod p : k = 0..15}.
        let mut fb_orbit_map = vec![None; fb.len()];
        let mut visited = vec![false; fb.len()];
        let mut num_orbits = 0usize;

        for idx in 0..fb.len() {
            if visited[idx] {
                continue;
            }
            let (x, y_canon) = fb.points[idx];
            if y_canon == 0 {
                visited[idx] = true;
                fb_orbit_map[idx] = None;
                continue;
            }
            if x == 0 {
                visited[idx] = true;
                if lambda == 1 {
                    let col = num_orbits;
                    num_orbits += 1;
                    fb_orbit_map[idx] = Some((col, 1));
                } else {
                    // sigma(P_0) = P_0 => (lambda - 1) * log(P_0) ≡ 0 (mod r) => log(P_0) ≡ 0 (mod r)!
                    fb_orbit_map[idx] = None;
                }
                continue;
            }
            let col = num_orbits;
            num_orbits += 1;
            for k in 0..15 {
                let xk = fp_mul(p, x, zeta_pows[k], setup_ops);
                let member_idx = fb.x_to_idx[xk as usize] as usize;
                debug_assert_eq!(fb.points[member_idx].1, y_canon);
                visited[member_idx] = true;
                fb_orbit_map[member_idx] = Some((col, lambda_pows[k]));
            }
        }

        Some(Self {
            p,
            r,
            zeta_pows,
            zeta_inv_pows,
            lambda,
            lambda_pows,
            num_orbits,
            fb_orbit_map,
        })
    }

    /// Folds a canonical irreducible-quadratic hit `hit` into its canonical `zeta_15` orbit representative
    /// `(rep_q2_key, coeff_mod_r)`, where `ell(hit) == coeff_mod_r * ell(L_rep) (mod r)`.
    pub fn fold_quad_hit(
        &self,
        hit: &QuadPrimeHit,
        v_div: &Poly,
        ops: &mut OpCounter,
    ) -> Option<(u64, u128)> {
        if hit.sign == 0 {
            return None;
        }
        let p = self.p;
        // Reconstruct V_canon(x) = v_1 x + v_0 of `[Q_2, +1]`.
        let mut q2 = Poly::ZERO;
        q2.c[0] = hit.q0;
        q2.c[1] = hit.q1;
        q2.c[2] = 1;
        q2.len = 3;
        let v_rem = v_div.rem(&q2, p, ops);
        let raw_v1 = v_rem.coeff(1);
        let raw_v0 = v_rem.coeff(0);
        let (v1_canon, v0_canon) = if hit.sign > 0 {
            (raw_v1, raw_v0)
        } else {
            (fp_neg(p, raw_v1, ops), fp_neg(p, raw_v0, ops))
        };

        // Find k* in 0..15 minimizing `(q_1 * zeta^k mod p, q_0 * zeta^{2k} mod p)`.
        let mut best_k = 0usize;
        let mut best_pair = (hit.q1, hit.q0);
        for k in 1..15 {
            let q1_k = if hit.q1 == 0 {
                0
            } else {
                fp_mul(p, hit.q1, self.zeta_pows[k], ops)
            };
            let q0_k = fp_mul(p, hit.q0, self.zeta_pows[(2 * k) % 15], ops);
            let pair = (q1_k, q0_k);
            if pair < best_pair {
                best_pair = pair;
                best_k = k;
            }
        }
        let v1_at_best = if v1_canon == 0 {
            0
        } else {
            fp_mul(p, v1_canon, self.zeta_inv_pows[best_k], ops)
        };
        let v0_at_best = v0_canon;
        let lead_nz = if v1_at_best != 0 {
            v1_at_best
        } else {
            v0_at_best
        };
        let same_orientation = lead_nz <= (p - 1) / 2;

        let back_exp = (15 - best_k) % 15;
        let mut mult = self.lambda_pows[back_exp];
        // Multiply by hit.sign (`+1` or `-1`) and orientation parity (`+1` or `-1`).
        let flip = (hit.sign < 0) ^ (!same_orientation);
        if flip {
            mult = neg_mod_u128(mult, self.r);
        }
        let rep_key = (best_pair.0 << 32) | best_pair.1;
        Some((rep_key, mult))
    }
}

fn roots_of_unity_15_mod_r(r: u128) -> Vec<u128> {
    let mut out = vec![1u128];
    let d = crate::field::gcd_u128(r - 1, 15);
    if d == 1 {
        return out;
    }
    let factors = prime_factors_unique_u128(r - 1);
    let mut g = 2u128;
    'gen: loop {
        for &q in &factors {
            if pow_mod_u128(g, (r - 1) / q, r) == 1 {
                g += 1;
                continue 'gen;
            }
        }
        break;
    }
    let omega = pow_mod_u128(g, (r - 1) / d, r);
    let mut cur = 1u128;
    out.clear();
    for _ in 0..d {
        out.push(cur);
        cur = mul_mod_u128(cur, omega, r);
    }
    out
}

/// Dense Enge-Gaudry `B=2` place index (`FB_1 union FB_2`) for baseline comparison.
#[derive(Clone, Debug)]
pub struct DenseB2Base {
    pub fb1_len: usize,
    pub quad_keys: Vec<u64>,
    pub quad_to_col: HashMap<u64, usize>,
    pub total_cols: usize,
}

impl DenseB2Base {
    /// Enumerates all non-2-torsion degree-1 places plus all liftable monic irreducible quadratics
    /// `Q_2(x) = x^2 + q_1 x + q_0` over `F_p` (where `Norm_{F_{p^2}/F_p}(f(theta))` is a square in `F_p`).
    pub fn build(
        curve: &Curve7,
        fb: &FactorBase7,
        tables: &FieldTables,
        setup_ops: &mut OpCounter,
    ) -> Self {
        let p = curve.p;
        let fb1_len = fb.len();
        let mut quad_keys = Vec::new();
        let mut quad_to_col = HashMap::new();

        for q1 in 0..p {
            let q1_sq = fp_sqr(p, q1, setup_ops);
            for q0 in 1..p {
                let four_q0 = fp_mul(p, 4 % p, q0, setup_ops);
                let disc = fp_sub(p, q1_sq, four_q0, setup_ops);
                if tables.chi2[disc as usize] != -1 {
                    continue;
                }
                // Q_2(x) = x^2 + q_1 x + q_0 is irreducible over F_p.
                // f(theta) is a square in F_{p^2} iff Norm_{F_{p^2}/F_p}(f(theta)) is a square in F_p
                // (including 0 when Q_2 | f, though we skip 2-torsion).
                let mut q2 = Poly::ZERO;
                q2.c[0] = q0;
                q2.c[1] = q1;
                q2.c[2] = 1;
                q2.len = 3;
                let rem = curve.f.rem(&q2, p, setup_ops);
                if rem.is_zero() {
                    continue;
                }
                // For A*x + B in F_p[x]/(x^2 + q_1 x + q_0):
                // Norm(A*theta + B) = (A*theta + B)(A*theta_bar + B) = B^2 - A*B*q_1 + A^2*q_0!
                let a_c = rem.coeff(1);
                let b_c = rem.coeff(0);
                let b2 = fp_sqr(p, b_c, setup_ops);
                let ab = fp_mul(p, a_c, b_c, setup_ops);
                let ab_q1 = fp_mul(p, ab, q1, setup_ops);
                let a2 = fp_sqr(p, a_c, setup_ops);
                let a2_q0 = fp_mul(p, a2, q0, setup_ops);
                let norm = fp_add(p, fp_sub(p, b2, ab_q1, setup_ops), a2_q0, setup_ops);
                if tables.chi2[norm as usize] == 1 {
                    let key = (q1 << 32) | q0;
                    let col = fb1_len + quad_keys.len();
                    quad_keys.push(key);
                    quad_to_col.insert(key, col);
                }
            }
        }
        let total_cols = fb1_len + quad_keys.len();
        Self {
            fb1_len,
            quad_keys,
            quad_to_col,
            total_cols,
        }
    }

    /// Analytical count of all irreducible quadratics `(p^2 - p)/2` and expected liftable `FB_2` size `(p^2 - p)/4`
    /// without materializing `O(p^2)` entries when `p` is large.
    pub const fn expected_b2_columns(p: u64, fb1_len: usize) -> usize {
        fb1_len + (((p * p - p) / 4) as usize)
    }
}

// ── Point-Splitting Oracles ──────────────────────────────────────────────

/// Canonicalizes a monic irreducible quadratic `Q_2(x) = x^2 + q_1 x + q_0` against `v(x)`.
/// Returns `None` if `Q_2` is NOT irreducible over `F_p` (strict mathematical soundness check!).
pub fn canonicalize_irreducible_quad(
    q2: &Poly,
    v: &Poly,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<QuadPrimeHit> {
    if q2.len != 3 || q2.c[2] != 1 {
        return None;
    }
    let q1 = q2.c[1];
    let q0 = q2.c[0];
    let q1_sq = fp_sqr(p, q1, ops);
    let four_q0 = fp_mul(p, 4 % p, q0, ops);
    let disc = fp_sub(p, q1_sq, four_q0, ops);
    if tables.chi2[disc as usize] != -1 {
        return None;
    }
    let v_rem = v.rem(q2, p, ops);
    let v1 = v_rem.coeff(1);
    let v0 = v_rem.coeff(0);
    let sign = if v1 == 0 && v0 == 0 {
        0
    } else {
        let lead_nz = if v1 != 0 { v1 } else { v0 };
        if lead_nz <= (p - 1) / 2 {
            1
        } else {
            -1
        }
    };
    Some(QuadPrimeHit {
        q2_key: (q1 << 32) | q0,
        q1,
        q0,
        sign,
    })
}

/// Tests whether a reduced Mumford divisor `div = [u(x), v(x)]` splits under `mode`
/// and extracts all degree-1 FB places and canonical irreducible-quadratic places.
pub fn try_split_divisor(
    div: &Divisor7,
    mode: SplitMode,
    fb: &FactorBase7,
    tables: &FieldTables,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    let p = fb.p;
    let d = div.u.deg();
    if d <= 0 {
        return None;
    }

    if mode == SplitMode::ZeroLpPellet {
        // Pellet parity prefilter: if u splits into `d` distinct linear factors (`k = d`),
        // `chi2(disc(u)) = (-1)^{d - d} = +1` (`0` means non-squarefree, `-1` means odd cycle parity).
        let chi = div.u.pellet_disc_chi2(p, &tables.chi2, ops);
        if chi != 1 {
            return None;
        }
        if d == 1 {
            let root = fp_neg(p, div.u.c[0], ops);
            let y = div.v.eval(root, p, ops);
            let hit = fb.orient_affine_point(root, y)?;
            return Some(SplitDecomposition {
                linear_hits: vec![hit],
                quad_hits: Vec::new(),
            });
        }
        if d == 2 {
            let mut roots = Vec::with_capacity(2);
            extract_linear_roots(&div.u, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(2);
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            return Some(SplitDecomposition {
                linear_hits,
                quad_hits: Vec::new(),
            });
        }
        let h1 = div.u.x_pow_p_mod(p, ops);
        if h1 != Poly::x_poly() {
            return None;
        }
        let mut roots = Vec::with_capacity(d as usize);
        extract_linear_roots(&div.u, fb.inv2, p, tables, rng, &mut roots, ops);
        if roots.len() != d as usize {
            return None;
        }
        let mut linear_hits = Vec::with_capacity(roots.len());
        for r_x in roots {
            let y = div.v.eval(r_x, p, ops);
            linear_hits.push(fb.orient_affine_point(r_x, y)?);
        }
        return Some(SplitDecomposition {
            linear_hits,
            quad_hits: Vec::new(),
        });
    }

    // Modes Quad1Lp, Quad2Lp, FullB2:
    // Step 1: Reject non-squarefree `u` so every factor has multiplicity 1.
    if !div.u.is_squarefree(p, ops) {
        return None;
    }

    // Step 2: Compute `h_1(x) = x^p mod u(x)` and `g_1(x) = gcd(h_1(x) - x, u(x))`.
    let h1 = div.u.x_pow_p_mod(p, ops);
    let h1_minus_x = h1.sub(&Poly::x_poly(), p, ops);
    let g1 = div.u.gcd(&h1_minus_x, p, ops);
    let deg_g1 = g1.deg();
    let rem_deg = d - deg_g1;

    match rem_deg {
        0 => {
            // Completely split (`0LP`)!
            let mut roots = Vec::with_capacity(d as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                quad_hits: Vec::new(),
            })
        }
        2 => {
            // `Quad-1LP`: `q2 = u / g_1` has degree 2 and zero F_p roots => automatically irreducible!
            let q2 = div.u.div_exact(&g1, p, ops);
            let q_hit = canonicalize_irreducible_quad(&q2, &div.v, p, tables, ops)?;
            let mut roots = Vec::with_capacity(deg_g1 as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                quad_hits: vec![q_hit],
            })
        }
        4 if mode == SplitMode::Quad2Lp || mode == SplitMode::FullB2 => {
            // Test whether `w4 = u / g_1` is `(2, 2)` vs `(4)` via Brent-Kung modular composition!
            let w4 = div.u.div_exact(&g1, p, ops);
            let h1_bar = h1.rem(&w4, p, ops);
            let h2_bar = Poly::compose_mod(&h1_bar, &h1_bar, &w4, p, ops);
            if h2_bar != Poly::x_poly() {
                return None;
            }
            let (q2a, q2b) = split_two_quadratics_frobenius(&w4, &h1_bar, fb.inv2, p, tables, ops)?;
            let qa_hit = canonicalize_irreducible_quad(&q2a, &div.v, p, tables, ops)?;
            let qb_hit = canonicalize_irreducible_quad(&q2b, &div.v, p, tables, ops)?;

            let mut roots = Vec::with_capacity(deg_g1 as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                quad_hits: vec![qa_hit, qb_hit],
            })
        }
        6 if mode == SplitMode::FullB2 => {
            let w6 = div.u.div_exact(&g1, p, ops);
            let h1_bar = h1.rem(&w6, p, ops);
            let h2_bar = Poly::compose_mod(&h1_bar, &h1_bar, &w6, p, ops);
            if h2_bar != Poly::x_poly() {
                return None;
            }
            let mut quads = Vec::with_capacity(3);
            split_equal_deg2_cz(&w6, fb.inv2, p, tables, rng, &mut quads, ops);
            if quads.len() != 3 {
                return None;
            }
            let mut quad_hits = Vec::with_capacity(3);
            for q2 in &quads {
                quad_hits.push(canonicalize_irreducible_quad(q2, &div.v, p, tables, ops)?);
            }
            let mut roots = Vec::with_capacity(deg_g1 as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                quad_hits,
            })
        }
        _ => None,
    }
}

/// Fast two-stage `Quad-2LP` splitter for `G7-L3-Tuple8`: checks `u(x)` alone first
/// (avoiding `v(x) = (-v_0) mod u` computation on the ~97.5% rejected candidates!),
/// invoking `compute_v()` ONLY when `u(x)` passes the `(1^7) / (1^5, 2) / (1^3, 2^2)` filter.
pub fn try_split_u_lazy_v<F>(
    u: &Poly,
    mut compute_v: F,
    fb: &FactorBase7,
    tables: &FieldTables,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(SplitDecomposition, Poly)>
where
    F: FnMut(&mut OpCounter) -> Poly,
{
    let p = fb.p;
    let d = u.deg();
    if d <= 0 || !u.is_squarefree(p, ops) {
        return None;
    }
    let h1 = u.x_pow_p_mod(p, ops);
    let h1_minus_x = h1.sub(&Poly::x_poly(), p, ops);
    let g1 = u.gcd(&h1_minus_x, p, ops);
    let deg_g1 = g1.deg();
    let rem_deg = d - deg_g1;

    match rem_deg {
        0 => {
            let v = compute_v(ops);
            let mut roots = Vec::with_capacity(d as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some((
                SplitDecomposition {
                    linear_hits,
                    quad_hits: Vec::new(),
                },
                v,
            ))
        }
        2 => {
            let q2 = u.div_exact(&g1, p, ops);
            let v = compute_v(ops);
            let q_hit = canonicalize_irreducible_quad(&q2, &v, p, tables, ops)?;
            let mut roots = Vec::with_capacity(deg_g1 as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some((
                SplitDecomposition {
                    linear_hits,
                    quad_hits: vec![q_hit],
                },
                v,
            ))
        }
        4 => {
            let w4 = u.div_exact(&g1, p, ops);
            let h1_bar = h1.rem(&w4, p, ops);
            let h2_bar = Poly::compose_mod(&h1_bar, &h1_bar, &w4, p, ops);
            if h2_bar != Poly::x_poly() {
                return None;
            }
            let (q2a, q2b) = split_two_quadratics_frobenius(&w4, &h1_bar, fb.inv2, p, tables, ops)?;
            let v = compute_v(ops);
            let qa_hit = canonicalize_irreducible_quad(&q2a, &v, p, tables, ops)?;
            let qb_hit = canonicalize_irreducible_quad(&q2b, &v, p, tables, ops)?;
            let mut roots = Vec::with_capacity(deg_g1 as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some((
                SplitDecomposition {
                    linear_hits,
                    quad_hits: vec![qa_hit, qb_hit],
                },
                v,
            ))
        }
        _ => None,
    }
}

/// Deterministic zero-exponentiation Frobenius trace/norm splitting of `w4 = Q_{2,a} * Q_{2,b}`
/// given `h1_bar(x) = x^p mod w4(x)`.
pub fn split_two_quadratics_frobenius(
    w4: &Poly,
    h1_bar: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    debug_assert_eq!(w4.deg(), 4);
    // Try Frobenius trace `T(x) = x + h1_bar(x) mod w4(x)`:
    // Modulo `x^2 + alpha_1 x + alpha_0`, `x + x^p == -alpha_1 in F_p`.
    let t_poly = h1_bar.add(&Poly::x_poly(), p, ops);
    if t_poly.deg() >= 1 {
        if let Some(pair) = split_by_minimal_quadratic(w4, &t_poly, inv2, p, tables, ops) {
            return Some(pair);
        }
    }
    // Fallback when `alpha_1 == beta_1` (`T(x)` constant): Frobenius norm `N(x) = x * h1_bar(x) mod w4(x)`
    // satisfies `N == alpha_0 (mod Q_{2,a})` and `N == beta_0 (mod Q_{2,b})` with `alpha_0 != beta_0`!
    let n_poly = h1_bar.mul(&Poly::x_poly(), p, ops).rem(w4, p, ops);
    if n_poly.deg() >= 1 {
        return split_by_minimal_quadratic(w4, &n_poly, inv2, p, tables, ops);
    }
    None
}

fn split_by_minimal_quadratic(
    w4: &Poly,
    elem: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    let k = elem.len - 1;
    if k == 0 {
        return None;
    }
    let sq = elem.sqr(p, ops).rem(w4, p, ops);
    let sk = sq.coeff(k);
    let inv_tk = fp_inv(p, elem.c[k], ops);
    // sq(x) + m1 * elem(x) + m0 == 0 (mod w4), and since deg < 4, identically as polynomials!
    let m1 = fp_neg(p, fp_mul(p, sk, inv_tk, ops), ops);
    let m0 = fp_neg(
        p,
        fp_add(p, sq.coeff(0), fp_mul(p, m1, elem.coeff(0), ops), ops),
        ops,
    );
    let disc = fp_sub(p, fp_sqr(p, m1, ops), fp_mul(p, 4 % p, m0, ops), ops);
    if tables.chi2[disc as usize] != 1 {
        return None;
    }
    let s = tables.sqrt[disc as usize];
    let root1 = fp_mul(p, fp_sub(p, s, m1, ops), inv2, ops);
    let shifted = elem.sub(&Poly::constant(root1, p), p, ops);
    let qa = w4.gcd(&shifted, p, ops);
    if qa.deg() != 2 {
        return None;
    }
    let qb = w4.div_exact(&qa, p, ops);
    if qb.deg() != 2 {
        return None;
    }
    Some((qa, qb))
}

/// Cantor-Zassenhaus root extraction for a monic squarefree polynomial `g` known to split into linear factors over `F_p`.
pub fn extract_linear_roots(
    g: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    rng: &mut Rng64,
    out: &mut Vec<u64>,
    ops: &mut OpCounter,
) {
    let d = g.deg();
    if d <= 0 {
        return;
    }
    if d == 1 {
        out.push(fp_neg(p, g.c[0], ops));
        return;
    }
    if d == 2 {
        let b = g.c[1];
        let c = g.c[0];
        let disc = fp_sub(p, fp_sqr(p, b, ops), fp_mul(p, 4 % p, c, ops), ops);
        if tables.chi2[disc as usize] == 1 {
            let s = tables.sqrt[disc as usize];
            let neg_b = fp_neg(p, b, ops);
            let r1 = fp_mul(p, fp_add(p, neg_b, s, ops), inv2, ops);
            let r2 = fp_mul(p, fp_sub(p, neg_b, s, ops), inv2, ops);
            out.push(r1);
            out.push(r2);
        }
        return;
    }
    let exp = ((p - 1) / 2) as u128;
    for _ in 0..64 {
        let shift = rng.gen_range_u64(p);
        let mut lin = Poly::ZERO;
        lin.c[0] = shift;
        lin.c[1] = 1;
        lin.len = 2;
        let pw = lin.pow_mod(exp, g, p, ops);
        let pw_minus_1 = pw.sub(&Poly::constant(1, p), p, ops);
        let factor = g.gcd(&pw_minus_1, p, ops);
        let fd = factor.deg();
        if fd > 0 && fd < d {
            let other = g.div_exact(&factor, p, ops);
            extract_linear_roots(&factor, inv2, p, tables, rng, out, ops);
            extract_linear_roots(&other, inv2, p, tables, rng, out, ops);
            return;
        }
    }
}

fn split_equal_deg2_cz(
    w: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    rng: &mut Rng64,
    out: &mut Vec<Poly>,
    ops: &mut OpCounter,
) {
    let d = w.deg();
    if d <= 0 {
        return;
    }
    if d == 2 {
        out.push(*w);
        return;
    }
    if d == 4 {
        let h1_bar = w.x_pow_p_mod(p, ops);
        if let Some((qa, qb)) = split_two_quadratics_frobenius(w, &h1_bar, inv2, p, tables, ops) {
            out.push(qa);
            out.push(qb);
            return;
        }
    }
    let exp = ((p as u128 * p as u128) - 1) / 2;
    for _ in 0..64 {
        let mut a = Poly::ZERO;
        a.c[0] = rng.gen_range_u64(p);
        a.c[1] = 1;
        a.c[2] = rng.gen_range_u64(p);
        a.len = 3;
        a.normalize();
        let pw = a.pow_mod(exp, w, p, ops);
        let pw_minus_1 = pw.sub(&Poly::constant(1, p), p, ops);
        let factor = w.gcd(&pw_minus_1, p, ops);
        let fd = factor.deg();
        if fd > 0 && fd < d && fd % 2 == 0 {
            let other = w.div_exact(&factor, p, ops);
            split_equal_deg2_cz(&factor, inv2, p, tables, rng, out, ops);
            split_equal_deg2_cz(&other, inv2, p, tables, rng, out, ops);
            return;
        }
    }
}
