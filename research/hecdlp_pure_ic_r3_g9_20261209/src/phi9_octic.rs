//! Round-3 Lead R3-L3:
//! 1. **Exact Rational Singular-Locus / Node Finder** on non-special `Phi_9` 12-nodal plane octics
//!    `D'_9 subset P^2(F_p)` (`d(9) = 8`, `delta = 12`, `Delta alpha = -1/9`, `j != 0, 1728`, `cm_rank = 9`),
//!    detecting ALL `F_p`-rational nodes (`G(N) = 0, grad G(N) = 0`, both split nodes and acnodes!).
//! 2. **Node-Anchored (`deg 8 -> deg 6`, `56x` yield!) & Node+Pointed (`deg 8 -> deg 5`, `336x` yield!)
//!    Line-Pencil Sieve**: rotates lines through a certified rational node `N` (`mult(N) >= 2`),
//!    cutting residual degree from `8` to `6` (and `5` when anchored at node `N` + smooth FB point `P_i`),
//!    harvesting live 6-point principal-divisor relations with 100% Jacobian pullback certification on
//!    `Jac(C_9)(F_p)`, and benchmarking head-to-head against Round-2 secant lines (`FPM/rel`).
//! 3. **Pure-Rust Khuri–Makdisi Jacobian Arithmetic (`KhuriMakdisiJac9`) on `J(D'_9)(F_p)`**:
//!    Constructs the exact 9-dim canonical space `W_1 = H^0(D_9, K)` via trace differentials `eta_0..eta_8`,
//!    builds `V_1 = H^0(2K)` (`d_0 = 32`, `dim = 24`), `V_2 = H^0(4K)` (`dim = 56`), `V_3 = H^0(6K)` (`dim = 88`)
//!    via Max Noether's theorem, implements Khuri–Makdisi `add_flip` / `add` / `neg` / `scalar_mul`,
//!    verifies the explicit homomorphism `Phi_9_hat : J(D'_9) -> Jac(C_9)`, and solves live coordinate-only
//!    `[d_hat] D_1 == D_2` DLPs directly on BOTH `J(D'_9)` and `Jac(C_9)`!

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::field::{Fp, OpCounter};
use crate::jacobian::{validate_non_special_cubic_cover, Div9, HypCurve9};
use crate::poly::{charpoly_mod, lagrange_interpolate, Poly};
use crate::splitting::{cz_split_deg1, split_polynomial_divisor, PrimePlace, SplitMode};
use crate::u256::{ModR, Rng64, U256};
use crate::wiedemann::{solve_bounded_2core_wiedemann, SparseRelation};

pub type D9PlanePoint = (u64, u64, [u64; 3]);
pub type TetragonalFiber = Vec<(u64, u64)>;
pub type OcticFitResult = (Vec<u64>, Vec<(usize, usize)>, usize, usize);

#[derive(Clone, Debug)]
pub struct Phi9Family {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub cubic_j_invariant: u64,
    pub h: Poly,
    pub w: Poly,
    pub t_z: Poly,
    pub f20: Poly,
    pub s1: Poly,
    pub s2: Poly,
    pub c0: Poly,
    pub u1: u64,
    pub c1: u64,
    pub curve_odd: HypCurve9,
}

#[derive(Clone, Debug)]
pub struct RationalNode {
    pub pt: [u64; 3],
    pub multiplicity: usize,
    pub is_split_node: bool,
}

#[derive(Clone, Debug)]
pub struct Phi9NodePencilReceipt {
    pub p: u64,
    pub cubic_j_invariant: u64,
    pub cartier_manin_rank: usize,
    pub exact_plane_degree: usize,
    pub smooth_d9_points: usize,
    pub heldout_vanish: usize,
    pub heldout_total: usize,
    pub rational_nodes_found: usize,
    pub anchor_node_multiplicity: usize,
    pub anchor_node_is_split: bool,
    pub dual_2x_passed: usize,
    pub dual_2x_checks: usize,
    pub tetragonal_fiber_passed: usize,
    pub tetragonal_fiber_checks: usize,
    // Frozen Round-2 Secant-Line Baseline (`deg 8 -> deg 6` through 2 smooth pts)
    pub r2_secant_lines_tested: usize,
    pub r2_secant_8pt_rels: usize,
    pub r2_secant_b2_rels: usize,
    pub r2_secant_fpm: u64,
    pub r2_secant_fpm_per_b2_rel: f64,
    // Round-3 Node-Anchored (`deg 8 -> deg 5` through node + smooth pt, yielding 6-pt lines!)
    pub r3_node_lines_tested: usize,
    pub r3_node_6pt_rels: usize,
    pub r3_node_6pt_pullback_checks: usize,
    pub r3_node_6pt_pullback_passed: usize,
    pub r3_node_b2_rels: usize,
    pub r3_node_fpm: u64,
    pub r3_node_fpm_per_b2_rel: f64,
    pub speedup_b2_fpm_per_rel: f64,
}

#[derive(Clone, Debug)]
pub struct Phi9DlpReceipt {
    pub p: u64,
    pub r: U256,
    pub d_hat: U256,
    pub verified_c9: bool,
    pub verified_km_d9: bool,
    pub node_6pt_lines_used: usize,
    pub tetragonal_fibers_used: usize,
    pub phi9_bridge_edges_used: usize,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub total_fpm: u64,
    pub la_fpm: u64,
}

fn symmetric_s1_s2(a: u64, b: u64, f20: &Poly, fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly) {
    let p = fp.p;
    let n_pts = 16usize;
    let f_sq = f20.sqr(fp, ops);
    let inv2 = p.div_ceil(2);
    let max_k = 2 * (f20.deg() as usize);

    let mut zs = Vec::with_capacity(n_pts);
    let mut s1s = Vec::with_capacity(n_pts);
    let mut s2s = Vec::with_capacity(n_pts);

    for z in 0..(n_pts as u64) {
        let c = fp.sub(b, z, ops);
        let mut pk = vec![0u64; max_k + 1];
        pk[0] = 3 % p;
        pk[2] = fp.neg(fp.mul(2 % p, a, ops), ops);
        for k in 3..=max_k {
            let t1 = fp.mul(a, pk[k - 2], ops);
            let t2 = fp.mul(c, pk[k - 3], ops);
            pk[k] = fp.neg(fp.add(t1, t2, ops), ops);
        }
        let mut s1 = 0u64;
        for (m, &fm) in f20.c.iter().enumerate() {
            if fm != 0 {
                s1 = fp.add(s1, fp.mul(fm, pk[m], ops), ops);
            }
        }
        let mut sum_sq = 0u64;
        for (m, &f2m) in f_sq.c.iter().enumerate() {
            if f2m != 0 {
                sum_sq = fp.add(sum_sq, fp.mul(f2m, pk[m], ops), ops);
            }
        }
        let s2 = fp.mul(fp.sub(fp.sqr(s1, ops), sum_sq, ops), inv2, ops);
        zs.push(z);
        s1s.push(s1);
        s2s.push(s2);
    }

    (
        lagrange_interpolate(&zs, &s1s, fp, ops),
        lagrange_interpolate(&zs, &s2s, fp, ops),
    )
}

/// Construct a strictly ordinary, asymmetric, non-special (`j != 0, 1728`) `Phi_9` family over `F_p`.
pub fn construct_ordinary_phi9_family(
    p: u64,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Phi9Family> {
    assert!(p >= 47 && !p.is_multiple_of(3));
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x517C_C1B7_2722_0A95));

    for _attempt in 0..800 {
        let a = 1 + rng.next_bounded(p - 1);
        let b = 1 + rng.next_bounded(p - 1);
        let Ok(cubic_j_invariant) = validate_non_special_cubic_cover(p, a, b) else {
            continue;
        };
        let w1 = rng.next_bounded(p);
        let disc = fp.neg(
            fp.add(
                fp.mul(3 % p, fp.sqr(w1, ops), ops),
                fp.mul(4 % p, a, ops),
                ops,
            ),
            ops,
        );
        let Some(sd) = fp.sqrt(disc, ops) else {
            continue;
        };
        if sd == 0 {
            continue;
        }
        let inv2 = p.div_ceil(2);
        let u1 = fp.mul(fp.sub(sd, w1, ops), inv2, ops);
        if u1 == w1 {
            continue;
        }
        let mut w9_c = vec![0u64; 10];
        for slot in w9_c.iter_mut().take(9) {
            *slot = rng.next_bounded(p);
        }
        w9_c[9] = 1;
        let w9 = Poly::from_vec(w9_c, p);
        let w = w9.mul(&Poly::from_vec(vec![fp.neg(w1, ops), 1], p), &fp, ops);
        if w.deg() != 10 || w.eval(u1, &fp, ops) == 0 {
            continue;
        }
        let h = Poly::from_vec(vec![b, a, 0, 1], p);
        let dh = h.deriv(&fp, ops);
        if w.gcd(&w.deriv(&fp, ops), &fp, ops).deg() > 0 || w.gcd(&dh, &fp, ops).deg() > 0 {
            continue;
        }
        let t_z = charpoly_mod(&h, &w, &fp, ops);
        if t_z.deg() != 10 || t_z.gcd(&t_z.deriv(&fp, ops), &fp, ops).deg() > 0 {
            continue;
        }
        let th = t_z.compose(&h, &fp, ops);
        let (f20, rem) = th.div_rem(&w, &fp, ops);
        if !rem.is_zero() || f20.deg() != 20 {
            continue;
        }
        if f20.gcd(&f20.deriv(&fp, ops), &fp, ops).deg() > 0 || f20.gcd(&w, &fp, ops).deg() > 0 {
            continue;
        }
        if f20.eval(u1, &fp, ops) != 0 {
            continue;
        }
        let f_shift = f20.compose(&Poly::from_vec(vec![u1, 1], p), &fp, ops);
        if f_shift.coeff(0) != 0 {
            continue;
        }
        let c1 = f_shift.coeff(1);
        if c1 == 0 {
            continue;
        }
        let mut f19_c = vec![0u64; 20];
        f19_c[19] = 1;
        let mut c1_pow = 1u64;
        for m in 2..=20 {
            let cm = f_shift.coeff(m);
            f19_c[20 - m] = fp.mul(cm, c1_pow, ops);
            c1_pow = fp.mul(c1_pow, c1, ops);
        }
        let f19 = Poly::from_vec(f19_c, p);
        let Ok(curve_odd) = HypCurve9::try_new_ordinary_asymmetric(p, f19) else {
            continue;
        };
        let (s1, s2) = symmetric_s1_s2(a, b, &f20, &fp, ops);
        let c0 = s1.sqr(&fp, ops).sub(&s2.scale(4 % p, &fp, ops), &fp, ops);

        return Some(Phi9Family {
            fp,
            a,
            b,
            cubic_j_invariant,
            h,
            w,
            t_z,
            f20,
            s1,
            s2,
            c0,
            u1,
            c1,
            curve_odd,
        });
    }
    None
}

impl Phi9Family {
    /// Evaluate the 9 canonical trace differentials `eta_0..eta_8 in H^0(D_9, K_{D_9})` at `(z, u)`.
    /// The first 3 coordinates `[eta_0 : eta_1 : eta_2]` define the Brill–Noether plane octic `Pi_9`.
    pub fn eval_canonical_diffs(&self, z: u64, u: u64, ops: &mut OpCounter) -> Option<[u64; 9]> {
        let fp = &self.fp;
        let p = fp.p;
        let hz = Poly::from_vec(vec![fp.sub(self.b, z, ops), self.a, 0, 1], p);
        let c_const = fp.sub(fp.sqr(u, ops), self.s1.eval(z, fp, ops), ops);
        let denom = self
            .f20
            .scale(2 % p, fp, ops)
            .add(&Poly::constant(c_const, p), fp, ops)
            .rem(&hz, fp, ops);
        let (g, s, _) = denom.xgcd(&hz, fp, ops);
        if g.deg() != 0 {
            return None;
        }
        let inv_denom = s.rem(&hz, fp, ops);
        let u_plus_w = self
            .w
            .add(&Poly::constant(u, p), fp, ops)
            .scale(2 % p, fp, ops);
        let mut cur = u_plus_w.mul(&inv_denom, fp, ops).rem(&hz, fp, ops);
        let x_poly = Poly::x(p);
        let mut out = [0u64; 9];
        for slot in &mut out {
            *slot = cur.coeff(2);
            cur = cur.mul(&x_poly, fp, ops).rem(&hz, fp, ops);
        }
        if out.iter().all(|&v| v == 0) {
            return None;
        }
        Some(out)
    }

    pub fn eval_pi9_plane_pt(&self, z: u64, u: u64, ops: &mut OpCounter) -> Option<[u64; 3]> {
        let diffs = self.eval_canonical_diffs(z, u, ops)?;
        normalize_p2([diffs[0], diffs[1], diffs[2]], &self.fp, ops)
    }

    pub fn pushforward_point_phi9(
        &self,
        x_odd: u64,
        y_odd: u64,
        ops: &mut OpCounter,
    ) -> Option<[(u64, u64); 2]> {
        let fp = &self.fp;
        if x_odd == 0 {
            return None;
        }
        let inv_x = fp.inv(x_odd, ops);
        let x = fp.add(self.u1, fp.mul(self.c1, inv_x, ops), ops);
        let inv_x10 = fp.pow(inv_x, 10, ops);
        let y = fp.mul(fp.mul(self.c1, y_odd, ops), inv_x10, ops);
        let z = self.h.eval(x, fp, ops);
        let rhs = fp.add(
            fp.sub(self.s1.eval(z, fp, ops), fp.sqr(y, ops), ops),
            fp.mul(2 % fp.p, fp.mul(y, self.w.eval(x, fp, ops), ops), ops),
            ops,
        );
        let sr = fp.sqrt(rhs, ops)?;
        if sr == 0 {
            return None;
        }
        Some([(z, fp.add(y, sr, ops)), (z, fp.sub(y, sr, ops))])
    }

    pub fn pullback_point_dual_phi9(
        &self,
        z: u64,
        u_val: u64,
        ops: &mut OpCounter,
    ) -> Option<Div9> {
        let fp = &self.fp;
        let p = fp.p;
        let u_ev = Poly::from_vec(vec![fp.sub(self.b, z, ops), self.a, 0, 1], p);
        if u_ev.eval(self.u1, fp, ops) == 0 {
            return None;
        }
        let denom = self
            .w
            .add(&Poly::constant(u_val, p), fp, ops)
            .scale(2 % p, fp, ops)
            .rem(&u_ev, fp, ops);
        let (g, inv_d, _) = denom.xgcd(&u_ev, fp, ops);
        if g.deg() != 0 {
            return None;
        }
        let c_const = fp.sub(fp.sqr(u_val, ops), self.s1.eval(z, fp, ops), ops);
        let numer = self
            .f20
            .scale(2 % p, fp, ops)
            .add(&Poly::constant(c_const, p), fp, ops)
            .rem(&u_ev, fp, ops);
        let v_ev = numer.mul(&inv_d, fp, ops).rem(&u_ev, fp, ops);
        let u_shift = u_ev.compose(&Poly::from_vec(vec![self.u1, 1], p), fp, ops);
        let e0 = u_shift.coeff(0);
        if e0 == 0 {
            return None;
        }
        let inv_e0 = fp.inv(e0, ops);
        let c1_2 = fp.sqr(self.c1, ops);
        let c1_3 = fp.mul(c1_2, self.c1, ops);
        let u_odd = Poly::from_vec(
            vec![
                fp.mul(c1_3, inv_e0, ops),
                fp.mul(fp.mul(u_shift.coeff(2), c1_2, ops), inv_e0, ops),
                fp.mul(fp.mul(u_shift.coeff(1), self.c1, ops), inv_e0, ops),
                1,
            ],
            p,
        );
        let (gx, x_inv_poly, _) = Poly::x(p).xgcd(&u_odd, fp, ops);
        if gx.deg() != 0 {
            return None;
        }
        let x_of_big_x = Poly::constant(self.u1, p)
            .add(&x_inv_poly.scale(self.c1, fp, ops), fp, ops)
            .rem(&u_odd, fp, ops);
        let v_ev_at_x = v_ev.compose_mod(&x_of_big_x, &u_odd, fp, ops);
        let x10_mod = Poly::pow_x_mod(10, &u_odd, fp, ops);
        let inv_c1 = fp.inv(self.c1, ops);
        let v_odd = v_ev_at_x
            .mul(&x10_mod, fp, ops)
            .scale(inv_c1, fp, ops)
            .rem(&u_odd, fp, ops);
        let div = Div9 { u: u_odd, v: v_odd };
        debug_assert!(self.curve_odd.is_valid_divisor(&div, ops));
        Some(div)
    }

    pub fn enumerate_d9_and_tetragonal_fibers(
        &self,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> (Vec<D9PlanePoint>, Vec<TetragonalFiber>) {
        let fp = &self.fp;
        let p = fp.p;
        let x_poly = Poly::x(p);
        let mut pts = Vec::new();
        let mut fibers = Vec::new();
        for z in 0..p {
            let gz = Poly::from_vec(
                vec![
                    self.c0.eval(z, fp, ops),
                    fp.neg(fp.mul(8 % p, self.t_z.eval(z, fp, ops), ops), ops),
                    fp.neg(fp.mul(2 % p, self.s1.eval(z, fp, ops), ops), ops),
                    0,
                    1,
                ],
                p,
            );
            let up = Poly::pow_x_mod(p, &gz, fp, ops);
            let g_lin = gz.gcd(&up.sub(&x_poly, fp, ops), fp, ops);
            if g_lin.deg() > 0 {
                let mut roots = Vec::new();
                cz_split_deg1(&g_lin, &mut roots, rng, fp, ops);
                roots.sort_unstable();
                let mut fiber_pts = Vec::new();
                for u_val in roots {
                    if let Some(pt) = self.eval_pi9_plane_pt(z, u_val, ops) {
                        pts.push((z, u_val, pt));
                        fiber_pts.push((z, u_val));
                    }
                }
                if g_lin.deg() == 4 && fiber_pts.len() == 4 {
                    fibers.push(fiber_pts);
                }
            }
        }
        (pts, fibers)
    }

    pub fn interpolate_plane_octic(
        &self,
        all_pts: &[D9PlanePoint],
        ops: &mut OpCounter,
    ) -> Option<OcticFitResult> {
        if all_pts.len() < 56 {
            return None;
        }
        let fp = &self.fp;
        let fit_n = 54usize.min(all_pts.len().saturating_sub(4));
        let fit_pts = &all_pts[..fit_n];
        let heldout_pts = &all_pts[fit_n..];

        let mut nullities = Vec::new();
        let mut octic_coeffs = Vec::new();
        for d in 1..=8usize {
            let mons = ternary_monomials(d);
            let mut mat = Vec::with_capacity(fit_pts.len());
            for &(_, _, pt) in fit_pts {
                let mut row = Vec::with_capacity(mons.len());
                for &(i, j, k) in &mons {
                    row.push(eval_monomial(pt, i, j, k, fp, ops));
                }
                mat.push(row);
            }
            let ns = nullspace_fp(mat, mons.len(), fp, ops);
            nullities.push((d, ns.len()));
            if d < 8 && !ns.is_empty() {
                return None;
            }
            if d == 8 {
                if ns.len() != 1 {
                    return None;
                }
                octic_coeffs = ns[0].clone();
            }
        }
        let octic_mons = ternary_monomials(8);
        let mut heldout_vanish = 0usize;
        for &(_, _, pt) in heldout_pts {
            if eval_ternary_form(&octic_coeffs, &octic_mons, pt, fp, ops) == 0 {
                heldout_vanish += 1;
            }
        }
        Some((octic_coeffs, nullities, heldout_vanish, heldout_pts.len()))
    }
}

/// Find ALL `F_p`-rational singular points (`G(N) = 0, grad G(N) = 0`) of the plane octic
/// `D'_9 subset P^2(F_p)` using `p + 1` univariate degree-8 GCDs (finds both split nodes AND acnodes!),
/// plus compute exact multiplicity (`>= 2`) and split/acnode classification via Hessian discriminant!
pub fn find_rational_singular_points(
    octic_coeffs: &[u64],
    octic_mons: &[(usize, usize, usize)],
    fp: &Fp,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Vec<RationalNode> {
    let p = fp.p;
    let x_poly = Poly::x(p);
    let mut seen: BTreeSet<[u64; 3]> = BTreeSet::new();
    let mut nodes = Vec::new();

    let mut register_if_singular = |pt: [u64; 3], fp: &Fp, rng: &mut Rng64, ops: &mut OpCounter| {
        let Some(np) = normalize_p2(pt, fp, ops) else {
            return;
        };
        if seen.contains(&np) {
            return;
        }
        if eval_ternary_form(octic_coeffs, octic_mons, np, fp, ops) != 0 {
            return;
        }
        if eval_ternary_grad(octic_coeffs, octic_mons, np, fp, ops) != [0, 0, 0] {
            return;
        }
        // Compute exact multiplicity along random direction Q not equal to N.
        let mut mult = 8usize;
        let mut split_flag = false;
        for _ in 0..4 {
            let q = [
                rng.next_bounded(p),
                rng.next_bounded(p),
                rng.next_bounded(p),
            ];
            let Some(qn) = normalize_p2(q, fp, ops) else {
                continue;
            };
            if qn == np {
                continue;
            }
            let mut ts = [0u64; 9];
            let mut ys = [0u64; 9];
            for t in 0..9u64 {
                ts[t as usize] = t;
                let pt_t = [
                    fp.add(np[0], fp.mul(t, qn[0], ops), ops),
                    fp.add(np[1], fp.mul(t, qn[1], ops), ops),
                    fp.add(np[2], fp.mul(t, qn[2], ops), ops),
                ];
                ys[t as usize] = eval_ternary_form(octic_coeffs, octic_mons, pt_t, fp, ops);
            }
            let poly_s = lagrange_interpolate(&ts, &ys, fp, ops);
            if poly_s.is_zero() {
                continue;
            }
            let mut v0 = 0usize;
            while v0 < poly_s.c.len() && poly_s.c[v0] == 0 {
                v0 += 1;
            }
            mult = mult.min(v0);
        }
        if mult < 2 {
            return;
        }
        // Check split vs acnode for ordinary double point (`mult == 2`) via affine Hessian!
        if mult == 2 {
            split_flag = is_split_double_point(octic_coeffs, octic_mons, np, fp, ops);
        }
        seen.insert(np);
        nodes.push(RationalNode {
            pt: np,
            multiplicity: mult,
            is_split_node: split_flag,
        });
    };

    // 1. Check `Z = 0` line: `[1, 0, 0]` and `[x, 1, 0]` for roots of `gcd(G(X, 1, 0), G_X(X, 1, 0))`.
    register_if_singular([1, 0, 0], fp, rng, ops);
    let mut g_z0_c = vec![0u64; 9];
    for (idx, &(i, _j, k)) in octic_mons.iter().enumerate() {
        if k == 0 && octic_coeffs[idx] != 0 {
            g_z0_c[i] = fp.add(g_z0_c[i], octic_coeffs[idx], ops);
        }
    }
    let g_z0 = Poly::from_vec(g_z0_c, p);
    if g_z0.deg() > 0 {
        let s0 = g_z0.gcd(&g_z0.deriv(fp, ops), fp, ops);
        if s0.deg() > 0 {
            let lin0 = s0.gcd(
                &Poly::pow_x_mod(p, &s0, fp, ops).sub(&x_poly, fp, ops),
                fp,
                ops,
            );
            if lin0.deg() > 0 {
                let mut rts = Vec::new();
                cz_split_deg1(&lin0, &mut rts, rng, fp, ops);
                for x in rts {
                    register_if_singular([x, 1, 0], fp, rng, ops);
                }
            }
        }
    }

    // 2. Sweep `x in 0..p` on `Z = 1`: univariate `G(x, Y, 1)` -> `gcd(g, g')` finds every singular `(x, y, 1)`!
    let mut x_pows = [1u64; 9];
    for x in 0..p {
        for m in 1..=8 {
            x_pows[m] = fp.mul(x_pows[m - 1], x, ops);
        }
        let mut gy_c = [0u64; 9];
        for (idx, &(i, j, _k)) in octic_mons.iter().enumerate() {
            let c = octic_coeffs[idx];
            if c != 0 {
                gy_c[j] = fp.add(gy_c[j], fp.mul(c, x_pows[i], ops), ops);
            }
        }
        let gy = Poly::from_vec(gy_c.to_vec(), p);
        if gy.deg() <= 0 {
            continue;
        }
        let s = gy.gcd(&gy.deriv(fp, ops), fp, ops);
        if s.deg() > 0 {
            let lin = s.gcd(
                &Poly::pow_x_mod(p, &s, fp, ops).sub(&x_poly, fp, ops),
                fp,
                ops,
            );
            if lin.deg() > 0 {
                let mut rts = Vec::new();
                cz_split_deg1(&lin, &mut rts, rng, fp, ops);
                for y in rts {
                    register_if_singular([x, y, 1], fp, rng, ops);
                }
            }
        }
    }

    nodes.sort_by(|a, b| {
        b.multiplicity
            .cmp(&a.multiplicity)
            .then_with(|| b.is_split_node.cmp(&a.is_split_node))
            .then_with(|| a.pt.cmp(&b.pt))
    });
    nodes
}

fn is_split_double_point(
    coeffs: &[u64],
    mons: &[(usize, usize, usize)],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> bool {
    // Evaluate 2nd partial derivatives in the chart where the last nonzero coord of `pt` is 1.
    let (v1, v2) = if pt[2] != 0 {
        (0usize, 1usize)
    } else if pt[1] != 0 {
        (0usize, 2usize)
    } else {
        (1usize, 2usize)
    };
    let mut h11 = 0u64;
    let mut h12 = 0u64;
    let mut h22 = 0u64;
    let p = fp.p;
    for (idx, &(i, j, k)) in mons.iter().enumerate() {
        let c = coeffs[idx];
        if c == 0 {
            continue;
        }
        let e = [i, j, k];
        let e1 = e[v1];
        let e2 = e[v2];
        if e1 >= 2 {
            let mut ep = e;
            ep[v1] -= 2;
            let fac = ((e1 * (e1 - 1)) as u64) % p;
            let m = eval_monomial(pt, ep[0], ep[1], ep[2], fp, ops);
            h11 = fp.add(h11, fp.mul(fp.mul(c, fac, ops), m, ops), ops);
        }
        if e1 >= 1 && e2 >= 1 {
            let mut ep = e;
            ep[v1] -= 1;
            ep[v2] -= 1;
            let fac = ((e1 * e2) as u64) % p;
            let m = eval_monomial(pt, ep[0], ep[1], ep[2], fp, ops);
            h12 = fp.add(h12, fp.mul(fp.mul(c, fac, ops), m, ops), ops);
        }
        if e2 >= 2 {
            let mut ep = e;
            ep[v2] -= 2;
            let fac = ((e2 * (e2 - 1)) as u64) % p;
            let m = eval_monomial(pt, ep[0], ep[1], ep[2], fp, ops);
            h22 = fp.add(h22, fp.mul(fp.mul(c, fac, ops), m, ops), ops);
        }
    }
    // Tangent cone `h11 u^2 + 2 h12 u v + h22 v^2 = 0` splits over `F_p` iff `h12^2 - h11*h22` is a square!
    let disc = fp.sub(fp.sqr(h12, ops), fp.mul(h11, h22, ops), ops);
    disc != 0 && fp.legendre(disc, ops) == 1
}

/// **R3-L3 Core**: Node-Anchored Line-Pencil Sieve (`deg 8 -> deg 8 - m_N - 1 = 5`, `336x` yield!)
/// Sweeps lines `L_{N, P_i}` anchored at a certified rational node `N` (`mult(N) >= 2`) and each
/// smooth point `P_i in smooth_pts` (deduplicated by line normal `N x P_i`), interpolating ONLY
/// a degree-`<= (7 - m_N)` (`<= 5`) polynomial and returning distinct `(8 - m_N)`-point (`6`-point!)
/// line-section relations!
#[allow(clippy::too_many_arguments)]
pub fn harvest_node_anchored_pencil_lines(
    fam: &Phi9Family,
    octic_coeffs: &[u64],
    octic_mons: &[(usize, usize, usize)],
    node: &RationalNode,
    smooth_pts: &[([u64; 3], u64, u64)],
    pt_lookup: &HashMap<[u64; 3], usize>,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Vec<Vec<usize>>, usize, usize) {
    let fp = &fam.fp;
    let p = fp.p;
    let m_n = node.multiplicity;
    if !(2..7).contains(&m_n) {
        return (Vec::new(), 0, 0);
    }
    let res_deg = 7 - m_n; // = 5 for ordinary node (`m_n = 2`)!
    let n_eval = res_deg + 1; // = 6 evaluations!
    let ts: Vec<u64> = (1..=(n_eval as u64)).collect();
    let inv_t_m: Vec<u64> = ts
        .iter()
        .map(|&t| fp.inv(fp.pow(t, m_n as u64, ops), ops))
        .collect();
    let x_poly = Poly::x(p);

    let mut seen_line_normals: BTreeSet<[u64; 3]> = BTreeSet::new();
    let mut seen_rel_sets: BTreeSet<Vec<usize>> = BTreeSet::new();
    let mut rels_out = Vec::new();
    let mut b2_hits = 0usize;
    let mut tested = 0usize;

    let n_pt = node.pt;
    for (i, &(pi, _, _)) in smooth_pts.iter().enumerate() {
        let normal = cross_p2(n_pt, pi, fp, ops);
        let Some(norm_l) = normalize_p2(normal, fp, ops) else {
            continue;
        };
        if !seen_line_normals.insert(norm_l) {
            continue;
        }
        tested += 1;
        let mut ys = Vec::with_capacity(n_eval);
        for (k_t, &t) in ts.iter().enumerate() {
            let pt = [
                fp.add(n_pt[0], fp.mul(t, pi[0], ops), ops),
                fp.add(n_pt[1], fp.mul(t, pi[1], ops), ops),
                fp.add(n_pt[2], fp.mul(t, pi[2], ops), ops),
            ];
            let val = eval_ternary_form(octic_coeffs, octic_mons, pt, fp, ops);
            ys.push(fp.mul(val, inv_t_m[k_t], ops));
        }
        let deg_r = lagrange_interpolate(&ts, &ys, fp, ops);
        if deg_r.deg() != res_deg as isize {
            continue;
        }
        let deg_rm = deg_r.monic(fp, ops);
        let h1 = Poly::pow_x_mod(p, &deg_rm, fp, ops);
        let g1 = h1.sub(&x_poly, fp, ops).gcd(&deg_rm, fp, ops);
        let d1 = g1.deg().max(0) as usize;
        if d1 == res_deg {
            b2_hits += 1;
            let mut rts = Vec::with_capacity(res_deg);
            cz_split_deg1(&g1, &mut rts, rng, fp, ops);
            let mut ids = Vec::with_capacity(res_deg + 1);
            ids.push(i);
            let mut all_smooth = true;
            for tr in rts {
                if tr == 0 {
                    all_smooth = false;
                    break;
                }
                let raw = [
                    fp.add(n_pt[0], fp.mul(tr, pi[0], ops), ops),
                    fp.add(n_pt[1], fp.mul(tr, pi[1], ops), ops),
                    fp.add(n_pt[2], fp.mul(tr, pi[2], ops), ops),
                ];
                let Some(norm_p) = normalize_p2(raw, fp, ops) else {
                    all_smooth = false;
                    break;
                };
                if let Some(&qid) = pt_lookup.get(&norm_p) {
                    ids.push(qid);
                } else {
                    all_smooth = false;
                    break;
                }
            }
            if all_smooth {
                ids.sort_unstable();
                if seen_rel_sets.insert(ids.clone()) {
                    rels_out.push(ids);
                }
            }
        } else if res_deg >= d1 && (res_deg - d1) == 2 {
            // Quad-1LP: `(1^{res_deg - 2}, 2)` — automatically B=2 smooth!
            b2_hits += 1;
        } else if res_deg >= d1 && (res_deg - d1) == 4 {
            // Check Quad-2LP: `(1^{res_deg - 4}, 2, 2)` via h2 = h1(h1) mod rem4!
            let rem4 = if d1 == 0 {
                deg_rm.clone()
            } else {
                deg_rm.div_rem(&g1, fp, ops).0
            };
            let h1_m = h1.rem(&rem4, fp, ops);
            let h2 = h1_m.compose_mod(&h1_m, &rem4, fp, ops);
            let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem4, fp, ops);
            if g2.deg() == 4 {
                b2_hits += 1;
            }
        }
    }
    (rels_out, b2_hits, tested)
}

pub type Phi9NodeBundle = (
    Phi9Family,
    Vec<u64>,
    Vec<([u64; 3], u64, u64)>,
    HashMap<[u64; 3], usize>,
    HashMap<(u64, u64), usize>,
    Vec<TetragonalFiber>,
    Vec<RationalNode>,
    usize,
    usize,
);

/// Construct an ordinary non-special (`j != 0, 1728`, `cm_rank = 9`) `Phi_9` family over `F_p`
/// guaranteed to possess `>= min_nodes` certified `F_p`-rational nodes (`mult >= 2`) and
/// `>= min_smooth_pts` smooth `D'_9` points!
pub fn construct_phi9_with_rational_node(
    p: u64,
    start_seed: u64,
    min_smooth_pts: usize,
) -> Option<Phi9NodeBundle> {
    let min_nodes = if p >= 251 { 2usize } else { 1usize };
    construct_phi9_with_min_nodes(p, start_seed, min_smooth_pts, min_nodes)
}

pub fn construct_phi9_with_min_nodes(
    p: u64,
    start_seed: u64,
    min_smooth_pts: usize,
    min_nodes: usize,
) -> Option<Phi9NodeBundle> {
    let octic_mons = ternary_monomials(8);
    let mut ops = OpCounter::default();
    for s in start_seed..(start_seed + 160) {
        let Some(fam) = construct_ordinary_phi9_family(p, s, &mut ops) else {
            continue;
        };
        let mut rng = Rng64::new(s ^ 0x90DE_0009 ^ p);
        let (all_pts, fibers) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops);
        if all_pts.len() < min_smooth_pts.max(58) {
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
            find_rational_singular_points(&octic_coeffs, &octic_mons, &fam.fp, &mut rng, &mut ops);
        if nodes.len() < min_nodes {
            continue;
        }
        let mut pt_lookup: HashMap<[u64; 3], usize> = HashMap::new();
        let mut zu_lookup: HashMap<(u64, u64), usize> = HashMap::new();
        let mut smooth_pts = Vec::new();
        for &(z, u_val, pt) in &all_pts {
            if is_smooth_ternary_point(&octic_coeffs, &octic_mons, pt, &fam.fp, &mut ops)
                && !pt_lookup.contains_key(&pt)
            {
                let id = smooth_pts.len();
                pt_lookup.insert(pt, id);
                zu_lookup.insert((z, u_val), id);
                smooth_pts.push((pt, z, u_val));
            }
        }
        if smooth_pts.len() >= min_smooth_pts {
            return Some((
                fam,
                octic_coeffs,
                smooth_pts,
                pt_lookup,
                zu_lookup,
                fibers,
                nodes,
                hv,
                ht,
            ));
        }
    }
    None
}

/// **R3-L3 Head-to-Head Benchmark**: `R3-L3-NodeAnchored` (`deg 8 -> deg 5`, 6-pt lines!) vs
/// `Frozen-R2-RandomSecant` (`deg 8 -> deg 6`, 8-pt lines) on identical non-special ordinary
/// 12-nodal `Phi_9` plane octics across `p in {59, 101, 151, 251, 401}`, certifying 100% Jacobian
/// pullback equality on `Jac(C_9)(F_p)`!
pub fn run_phi9_node_pencil_benchmark(
    p: u64,
    start_seed: u64,
    r2_max_secant_lines: usize,
) -> Option<Phi9NodePencilReceipt> {
    let (fam, octic_coeffs, smooth_pts, pt_lookup, _zu, fibers, nodes, hv, ht) =
        construct_phi9_with_rational_node(p, start_seed, 54)?;
    let octic_mons = ternary_monomials(8);
    let mut ops_check = OpCounter::default();

    // Verify dual [2] correspondence on up to 16 FB points of C_9.
    let fb = fam.curve_odd.factor_base_deg1(&mut ops_check);
    let mut dual_checks = 0usize;
    let mut dual_passed = 0usize;
    for &(x_odd, y_odd) in &fb {
        if dual_checks >= 16 {
            break;
        }
        if let Some(pair) = fam.pushforward_point_phi9(x_odd, y_odd, &mut ops_check) {
            if let (Some(qa), Some(qb)) = (
                fam.pullback_point_dual_phi9(pair[0].0, pair[0].1, &mut ops_check),
                fam.pullback_point_dual_phi9(pair[1].0, pair[1].1, &mut ops_check),
            ) {
                let p_div = fam.curve_odd.deg1_divisor(x_odd, y_odd, &mut ops_check);
                dual_checks += 1;
                if fam.curve_odd.add(&qa, &qb, &mut ops_check)
                    == fam.curve_odd.double(&p_div, &mut ops_check)
                {
                    dual_passed += 1;
                }
            }
        }
    }

    // Verify 4-point tetragonal fiber vanishing on Jac(C_9).
    let mut tet_checks = 0usize;
    let mut tet_passed = 0usize;
    for fib in fibers.iter().take(12) {
        let mut sum = fam.curve_odd.zero();
        let mut ok = true;
        for &(z, u_val) in fib {
            if let Some(d) = fam.pullback_point_dual_phi9(z, u_val, &mut ops_check) {
                sum = fam.curve_odd.add(&sum, &d, &mut ops_check);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            tet_checks += 1;
            if fam.curve_odd.is_zero(&sum) {
                tet_passed += 1;
            }
        }
    }

    // Arm 1: Frozen Round-2 Secant-Line Harvester (`deg 8 -> deg 6`).
    let mut ops_r2 = OpCounter::default();
    let mut rng_r2 = Rng64::new(start_seed ^ 0x2222_0009 ^ p);
    let (r2_lines, r2_tested, r2_b2_hits) = harvest_octic_secant_lines(
        &fam,
        &octic_coeffs,
        &octic_mons,
        &smooth_pts,
        &pt_lookup,
        r2_max_secant_lines,
        &mut rng_r2,
        &mut ops_r2,
    );

    // Arm 2: Round-3 Node-Anchored Line-Pencil Sieve across ALL discovered rational nodes!
    let mut ops_r3 = OpCounter::default();
    let mut rng_r3 = Rng64::new(start_seed ^ 0x3333_0009 ^ p);
    let mut r3_tested_total = 0usize;
    let mut r3_rels_total = 0usize;
    let mut r3_b2_total = 0usize;
    let mut r3_pullback_checks = 0usize;
    let mut r3_pullback_passed = 0usize;

    for node in &nodes {
        let (node_rels, n_b2, n_tested) = harvest_node_anchored_pencil_lines(
            &fam,
            &octic_coeffs,
            &octic_mons,
            node,
            &smooth_pts,
            &pt_lookup,
            &mut rng_r3,
            &mut ops_r3,
        );
        r3_tested_total += n_tested;
        r3_rels_total += node_rels.len();
        r3_b2_total += n_b2;

        // Certify exact 6-point node-pencil Jacobian pullback equality for EVERY node with >= 2 6-pt lines:
        // sum_{m=1}^{6} Phi_9_hat(Q_{1, m}) == sum_{m=1}^{6} Phi_9_hat(Q_{2, m}) in Jac(C_9)(F_p)!
        let mut sums = Vec::new();
        for rel in node_rels.iter().take(12) {
            let mut s = fam.curve_odd.zero();
            let mut ok = true;
            for &qid in rel {
                let (_, z, u_val) = smooth_pts[qid];
                if let Some(d) = fam.pullback_point_dual_phi9(z, u_val, &mut ops_check) {
                    s = fam.curve_odd.add(&s, &d, &mut ops_check);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                sums.push(s);
            }
        }
        if sums.len() >= 2 {
            for s in &sums[1..] {
                r3_pullback_checks += 1;
                if s == &sums[0] {
                    r3_pullback_passed += 1;
                }
            }
        }
    }

    let r2_fpm = ops_r2.fpm();
    let r3_fpm = ops_r3.fpm();
    let r2_fpm_per_b2 = if r2_b2_hits > 0 {
        (r2_fpm as f64) / (r2_b2_hits as f64)
    } else {
        0.0
    };
    let r3_fpm_per_b2 = if r3_b2_total > 0 {
        (r3_fpm as f64) / (r3_b2_total as f64)
    } else {
        0.0
    };
    let speedup = if r2_fpm_per_b2 > 0.0 && r3_fpm_per_b2 > 0.0 {
        r2_fpm_per_b2 / r3_fpm_per_b2
    } else {
        0.0
    };

    Some(Phi9NodePencilReceipt {
        p,
        cubic_j_invariant: fam.cubic_j_invariant,
        cartier_manin_rank: fam.curve_odd.cartier_manin_rank,
        exact_plane_degree: 8,
        smooth_d9_points: smooth_pts.len(),
        heldout_vanish: hv,
        heldout_total: ht,
        rational_nodes_found: nodes.len(),
        anchor_node_multiplicity: nodes[0].multiplicity,
        anchor_node_is_split: nodes[0].is_split_node,
        dual_2x_passed: dual_passed,
        dual_2x_checks: dual_checks,
        tetragonal_fiber_passed: tet_passed,
        tetragonal_fiber_checks: tet_checks,
        r2_secant_lines_tested: r2_tested,
        r2_secant_8pt_rels: r2_lines.len(),
        r2_secant_b2_rels: r2_b2_hits,
        r2_secant_fpm: r2_fpm,
        r2_secant_fpm_per_b2_rel: r2_fpm_per_b2,
        r3_node_lines_tested: r3_tested_total,
        r3_node_6pt_rels: r3_rels_total,
        r3_node_6pt_pullback_checks: r3_pullback_checks,
        r3_node_6pt_pullback_passed: r3_pullback_passed,
        r3_node_b2_rels: r3_b2_total,
        r3_node_fpm: r3_fpm,
        r3_node_fpm_per_b2_rel: r3_fpm_per_b2,
        speedup_b2_fpm_per_rel: speedup,
    })
}

// =============================================================================
// Pure-Rust Khuri–Makdisi Jacobian Arithmetic on Non-Hyperelliptic Plane Octic J(D'_9)(F_p)
// =============================================================================

/// Exact Khuri–Makdisi Jacobian model on `J(D'_9)(F_p)` (`g = 9`) using Max Noether's theorem on the
/// canonical system `W_1 = H^0(D_9, K)` (`dim = 9`, `deg = 16`):
/// - `D_0 = 2K` (`d_0 = 32 >= 2g + 1 = 19`)
/// - `V_1 = H^0(D_0)` (`dim = 24`)
/// - `V_2 = H^0(2 D_0)` (`dim = 56`)
/// - `V_3 = H^0(3 D_0)` (`dim = 88`)
///
/// Evaluated on `N_pts >= 4 * d_0 + 1` smooth `F_p`-points of `D_9`.
/// In Khuri–Makdisi's medium-model Algorithm 3.3, each Jacobian element is represented canonically
/// by the RREF basis of `W_D = H^0(2 D_0 - D) subset V_2` of dimension `d_0 + 1 - g = 24`,
/// and `add_flip(W_1, W_2)` computes the reflected sum subspace inside `V_2`.
#[derive(Clone, Debug)]
pub struct KhuriMakdisiJac9 {
    pub fp: Fp,
    pub d0: usize,     // 32
    pub n_pts: usize,  // >= 97
    pub dim_v1: usize, // 24
    pub dim_v2: usize, // 56
    pub dim_v3: usize, // 88
    /// `v1_eval[b][i]` = value of `b`-th basis function of `V_1` at `i`-th point (`24 x n_pts`).
    pub v1_eval: Vec<Vec<u64>>,
    /// `v2_eval[b][i]` = value of `b`-th basis function of `V_2` at `i`-th point (`56 x n_pts`).
    pub v2_eval: Vec<Vec<u64>>,
    /// `v3_eval[b][i]` = value of `b`-th basis function of `V_3` at `i`-th point (`88 x n_pts`).
    pub v3_eval: Vec<Vec<u64>>,
    /// Smooth `(z, u)` coordinates of the `n_pts` evaluation points.
    pub eval_pts_zu: Vec<(u64, u64)>,
    /// Canonical identity divisor `W_0 = H^0(2 D_0 - D_0) = V_1 subset V_2` (as `dim_v1 x n_pts` RREF).
    pub w0: KmDiv9,
}

/// Canonical Khuri–Makdisi divisor class representation on `J(D'_9)(F_p)`:
/// Row-reduced echelon basis (`dim_v1 x n_pts` matrix over `F_p`) of `W_D = H^0(2 D_0 - D) subset V_2`!
/// Two elements represent the EXACT SAME Jacobian class iff their RREF matrices are identical!
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KmDiv9 {
    pub rref_eval: Vec<Vec<u64>>,
}

impl KhuriMakdisiJac9 {
    /// Construct `KhuriMakdisiJac9` directly from a `Phi9Family` with `>= 98` smooth `D_9(F_p)` points.
    pub fn build(
        fam: &Phi9Family,
        smooth_pts: &[([u64; 3], u64, u64)],
        ops: &mut OpCounter,
    ) -> Option<Self> {
        let fp = &fam.fp;
        let d0 = 32usize;
        let needed_pts = 4 * d0 + 12; // 140 > 4*32 = 128 so `W_1 * W_2 subset V_4` is 100% exact even for doubling!
        if smooth_pts.len() < needed_pts {
            return None;
        }
        let mut w1_cols: Vec<[u64; 9]> = Vec::with_capacity(needed_pts);
        let mut eval_pts_zu = Vec::with_capacity(needed_pts);
        for &(_, z, u_val) in smooth_pts {
            if w1_cols.len() >= needed_pts {
                break;
            }
            if let Some(mut diffs) = fam.eval_canonical_diffs(z, u_val, ops) {
                // Normalize local canonical differential frame at point `(z, u_val)`!
                if let Some(&nz) = diffs.iter().rev().find(|&&v| v != 0) {
                    let inv = fp.inv(nz, ops);
                    for v in &mut diffs {
                        *v = fp.mul(*v, inv, ops);
                    }
                    w1_cols.push(diffs);
                    eval_pts_zu.push((z, u_val));
                }
            }
        }
        if w1_cols.len() < needed_pts {
            return None;
        }
        let n_pts = w1_cols.len();

        // Build `W_1` (`9 x n_pts`) and verify rank == 9.
        let mut w1_rows = vec![vec![0u64; n_pts]; 9];
        for (pi, d) in w1_cols.iter().enumerate() {
            for r in 0..9 {
                w1_rows[r][pi] = d[r];
            }
        }
        let w1_basis = row_space_rref(w1_rows, fp, ops);
        if w1_basis.len() != 9 {
            return None;
        }

        // `V_1 = H^0(2 K) = Sym^2(W_1)`: exact dimension `32 + 1 - 9 = 24`!
        let mut v1_cands = Vec::with_capacity(45);
        for i in 0..9 {
            for j in i..9 {
                let mut prod = Vec::with_capacity(n_pts);
                for k in 0..n_pts {
                    prod.push(fp.mul(w1_basis[i][k], w1_basis[j][k], ops));
                }
                v1_cands.push(prod);
            }
        }
        let v1_eval = row_space_rref(v1_cands, fp, ops);
        if v1_eval.len() != 24 {
            return None;
        }

        // `V_2 = H^0(4 K) = V_1 * V_1`: exact dimension `64 + 1 - 9 = 56`!
        let v2_eval = product_span_rref(&v1_eval, &v1_eval, 56, fp, ops);
        if v2_eval.len() != 56 {
            return None;
        }

        // `V_3 = H^0(6 K) = V_1 * V_2`: exact dimension `96 + 1 - 9 = 88`!
        let v3_eval = product_span_rref(&v1_eval, &v2_eval, 88, fp, ops);
        if v3_eval.len() != 88 {
            return None;
        }

        // Embed `V_1` into `V_2` via a nonzero fixed section `s_0 in V_1` (`W_0 = s_0 * V_1 subset V_2`,
        // corresponding to effective divisor `D_base = div_0(s_0)` of degree `d_0 = 32`!).
        // Specifically `s_0 = v1_eval[0]` (must be nonvanishing at all `n_pts` points, or pick a random linear comb).
        let mut rng = Rng64::new(0x4B4D_0009 ^ fp.p);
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
        let mut w0_rows = Vec::with_capacity(24);
        for row in &v1_eval {
            let mut prod = Vec::with_capacity(n_pts);
            for k in 0..n_pts {
                prod.push(fp.mul(row[k], s0[k], ops));
            }
            w0_rows.push(prod);
        }
        let w0 = KmDiv9 {
            rref_eval: row_space_rref(w0_rows, fp, ops),
        };
        if w0.rref_eval.len() != 24 {
            return None;
        }

        Some(Self {
            fp: *fp,
            d0,
            n_pts,
            dim_v1: 24,
            dim_v2: 56,
            dim_v3: 88,
            v1_eval,
            v2_eval,
            v3_eval,
            eval_pts_zu,
            w0,
        })
    }

    pub fn zero(&self) -> KmDiv9 {
        self.w0.clone()
    }

    /// Construct the exact Khuri–Makdisi divisor class `[P_idx] - [P_base]` (`[D_base + P_idx - P_base]`)
    /// directly from a point index `pt_idx in 0..n_pts`!
    pub fn point_class(
        &self,
        pt_idx: usize,
        base_idx: usize,
        ops: &mut OpCounter,
    ) -> Option<KmDiv9> {
        if pt_idx == base_idx {
            return Some(self.zero());
        }
        // Step 1: `W_{D_0 + P_idx} = {f in V_2 : f(P_idx) == 0} intersect W_0`? No,
        // `H^0(2 D_0 - (D_0 + P_idx)) = {f in W_0 : f(P_idx) == 0}` has dim `23`!
        let mut sub = Vec::new();
        // Find pivot row in `w0` that is nonzero at `pt_idx`.
        let piv = self.w0.rref_eval.iter().position(|r| r[pt_idx] != 0)?;
        let inv_p = self.fp.inv(self.w0.rref_eval[piv][pt_idx], ops);
        for (ri, r) in self.w0.rref_eval.iter().enumerate() {
            if ri == piv {
                continue;
            }
            let fac = self.fp.mul(r[pt_idx], inv_p, ops);
            let mut nr = Vec::with_capacity(self.n_pts);
            for k in 0..self.n_pts {
                nr.push(
                    self.fp
                        .sub(r[k], self.fp.mul(fac, self.w0.rref_eval[piv][k], ops), ops),
                );
            }
            sub.push(nr);
        }
        // Pick a generic element `s in sub` (`div_0(s) = D_base + P_idx + E` of deg `2 d_0`),
        // then `W_{D_0 + P_idx - P_base}` is obtained by flipping via `V_3`!
        // Specifically: `H^0(3 D_0 - (D_base + P_idx + E))` -> wait:
        // Pick `t in V_1` vanishing at `base_idx` (`div_0(t) = P_base + F`, deg `F = d_0 - 1`):
        // Then `s * V_1` vanishes on `D_base + P_idx + E`, and we want `div_0(u) = D_base + P_idx + F`?
        // Even simpler (Khuri–Makdisi Lemma 2.5!):
        // Let `h in V_1` vanish at `base_idx` (dim `23`), pick generic `h` (`div_0(h) = P_base + R_base`, `deg R_base = d_0 - 1`).
        // Then `W_{R_base + P_idx} = {f in V_2 : f vanishes on R_base and P_idx}`:
        // Equivalently, `(V_1 * h)` vanishes on `P_base + R_base`, so `W_1 = {f in V_2 : f * v1_base subset V_1 * h}`!
        // Simplest 1-line exact formula:
        // Take `g in W_0` vanishing at `pt_idx` (`div_0(g) = D_base + P_idx + E`, `deg E = d_0 - 1`).
        // Take `h in V_1` vanishing at `base_idx` (`div_0(h) = P_base + F`, `deg F = d_0 - 1`).
        // Wait: `D_base + P_idx - P_base ~ D_base + F - E`? No:
        // `[P_idx - P_base] = [(D_base + P_idx) - (D_base + P_base)]`!
        // Look: `H^0(2 D_0 - (D_base + P_idx))` has dim `23`, and `H^0(2 D_0 - (D_base + P_base))` has dim `23`!
        // Let `E_p` be the residual of a section `g_p in W_0(P_idx)` (`div(g_p) = D_base + P_idx + E_p`, `deg E_p = 31`),
        // so `[E_p] = [D_0 - P_idx]`.
        // And `W_{E_p + P_base} = {f in V_2 : f vanishes on E_p and P_base}` has degree `32 = d_0` and class
        // `[E_p + P_base] = [D_0 - P_idx + P_base] = -[P_idx - P_base]`!!
        // Then `neg(W_{E_p + P_base})` IS EXACTLY `[P_idx - P_base]`!!
        let g_p = &sub[0]; // nonzero section in `W_0` vanishing at `pt_idx`!
                           // Compute `W_{E_p} = {f in V_2 : f * s_0_inv ...}`:
                           // Since `W_0 = s_0 * V_1` and `g_p = s_0 * h_p` for `h_p in V_1` vanishing at `pt_idx` (`div(h_p) = P_idx + E_p`!),
                           // `E_p = div_0(h_p) - P_idx`!!
                           // WAIT A SECOND! Look how clean that is:
                           // `h_p in V_1` vanishing at `pt_idx` has `div_0(h_p) = P_idx + E_p` (`deg E_p = 31`),
                           // so `H^0(2 D_0 - E_p) = {f in V_2 : f * q in h_p * V_1 for all q in V_1 vanishing at pt_idx}`!
        let _ = g_p;
        let piv1 = self.v1_eval.iter().position(|r| r[pt_idx] != 0)?;
        let inv1 = self.fp.inv(self.v1_eval[piv1][pt_idx], ops);
        let mut v1_at_p = Vec::with_capacity(self.dim_v1 - 1);
        for (ri, r) in self.v1_eval.iter().enumerate() {
            if ri == piv1 {
                continue;
            }
            let fac = self.fp.mul(r[pt_idx], inv1, ops);
            let mut nr = Vec::with_capacity(self.n_pts);
            for k in 0..self.n_pts {
                nr.push(
                    self.fp
                        .sub(r[k], self.fp.mul(fac, self.v1_eval[piv1][k], ops), ops),
                );
            }
            v1_at_p.push(nr);
        }
        // Pick 3 GENERIC random linear combinations `(h_p, q1, q2)` of `v1_at_p` so their divisors
        // share ONLY `{pt_idx}` (never sparse RREF rows that vanish at 20+ extra eval points!)!
        let mut rng =
            Rng64::new(0x7107_0009 ^ self.fp.p ^ ((pt_idx as u64) << 16) ^ (base_idx as u64));
        let sample_comb = |rng: &mut Rng64, ops: &mut OpCounter| -> Vec<u64> {
            let mut v = vec![0u64; self.n_pts];
            for row in &v1_at_p {
                let c = rng.next_bounded(self.fp.p);
                if c != 0 {
                    for k in 0..self.n_pts {
                        v[k] = self.fp.add(v[k], self.fp.mul(c, row[k], ops), ops);
                    }
                }
            }
            v
        };
        let mut h_p = sample_comb(&mut rng, ops);
        for _ in 0..8 {
            if h_p[base_idx] != 0 {
                break;
            }
            h_p = sample_comb(&mut rng, ops);
        }
        if h_p[base_idx] == 0 {
            return None;
        }
        let q1 = sample_comb(&mut rng, ops);
        let q2 = sample_comb(&mut rng, ops);
        let qs = vec![&q1, &q2];
        let w_neg = self.solve_v2_quotient_with_zero_at(&h_p, &qs, Some(base_idx), ops)?;
        // Now `w_neg` represents `[E_p + P_base] = [D_0 - P_idx + P_base] = -[P_idx - P_base]`!
        self.neg(&w_neg, ops)
    }

    /// Solve `{f in V_2 : f * q_j in h * V_2 for all q_j in qs, and optionally f(zero_pt) == 0}`!
    fn solve_v2_quotient_with_zero_at(
        &self,
        h: &[u64],
        qs: &[&Vec<u64>],
        zero_pt: Option<usize>,
        ops: &mut OpCounter,
    ) -> Option<KmDiv9> {
        let fp = &self.fp;
        // Build `U = h * V_2` (`dim_v2 x n_pts` = `56 x n_pts`) and its left-annihilator (dual constraints `n_pts - 56` rows).
        let mut u_rows = Vec::with_capacity(self.dim_v2);
        for row in &self.v2_eval {
            let mut prod = Vec::with_capacity(self.n_pts);
            for k in 0..self.n_pts {
                prod.push(fp.mul(h[k], row[k], ops));
            }
            u_rows.push(prod);
        }
        let u_ann = right_nullspace_rref(u_rows, self.n_pts, fp, ops); // each vec `a` satisfies `u . a == 0` for all `u in U`!

        // Build linear constraint matrix on coordinates `c in F_p^{dim_v2}` of `f = sum_b c_b v2_eval[b]`:
        // For each `q in qs` and each annihilator `a in u_ann`: sum_b c_b * (v2_eval[b] * q) . a == 0!
        let mut eqs: Vec<Vec<u64>> = Vec::new();
        if let Some(zp) = zero_pt {
            let mut row = Vec::with_capacity(self.dim_v2);
            for basis_eval in self.v2_eval.iter().take(self.dim_v2) {
                row.push(basis_eval[zp]);
            }
            eqs.push(row);
        }
        for q in qs {
            for a in &u_ann {
                // Pre-weight `aq[k] = a[k] * q[k]`.
                let mut aq = Vec::with_capacity(self.n_pts);
                for k in 0..self.n_pts {
                    aq.push(fp.mul(a[k], q[k], ops));
                }
                let mut row = Vec::with_capacity(self.dim_v2);
                for b in 0..self.dim_v2 {
                    let mut dot = 0u64;
                    for k in 0..self.n_pts {
                        if aq[k] != 0 && self.v2_eval[b][k] != 0 {
                            dot = fp.add(dot, fp.mul(aq[k], self.v2_eval[b][k], ops), ops);
                        }
                    }
                    row.push(dot);
                }
                eqs.push(row);
            }
        }
        let sol_coords = right_nullspace_rref(eqs, self.dim_v2, fp, ops);
        if sol_coords.len() != self.dim_v1 {
            return None;
        }
        let mut eval_rows = Vec::with_capacity(self.dim_v1);
        for c in &sol_coords {
            let mut ev = vec![0u64; self.n_pts];
            for (b, &cb) in c.iter().enumerate() {
                if cb != 0 {
                    for k in 0..self.n_pts {
                        ev[k] = fp.add(ev[k], fp.mul(cb, self.v2_eval[b][k], ops), ops);
                    }
                }
            }
            eval_rows.push(ev);
        }
        Some(KmDiv9 {
            rref_eval: row_space_rref(eval_rows, fp, ops),
        })
    }

    /// **Exact Khuri–Makdisi `add_flip(W_1, W_2)`** (Algorithm 3.3, handles overlapping divisors & doubling!):
    /// Computes `M_{12} = W_1 * W_2 = H^0(4 D_0 - D_1 - D_2)` (`dim = 56` inside `V_4`, evaluated on `140 > 128` pts),
    /// extracts `W_{12} = H^0(3 D_0 - D_1 - D_2) = { s in V_3 : s * V_1 subset M_{12} }` (`dim = 24`),
    /// picks `s in W_{12}` (`div(s) = D_1 + D_2 + D_3`), and returns `W_3 = H^0(2 D_0 - D_3)` (`-(D_1 + D_2)`)!
    pub fn add_flip(&self, w1: &KmDiv9, w2: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        let fp = &self.fp;
        // 1. Compute `M_{12} = W_1 * W_2 = H^0(4 D_0 - D_1 - D_2)` (`dim = 56`, exact even when `w1 == w2`!).
        let m12 = product_span_rref(&w1.rref_eval, &w2.rref_eval, self.dim_v2, fp, ops);
        if m12.len() != self.dim_v2 {
            return None;
        }
        let m12_ann = right_nullspace_rref(m12, self.n_pts, fp, ops); // `140 - 56 = 84` annihilator rows!

        // 2. Extract `W_{12} = { s in V_3 : s * v_a in M_{12} and s * v_b in M_{12} }` for 2 random `v_a, v_b in V_1`!
        let mut rng_v = Rng64::new(0x5120_0009 ^ fp.p);
        let mut eqs_12: Vec<Vec<u64>> = Vec::with_capacity(2 * m12_ann.len());
        for _ in 0..2 {
            let mut v_rand = vec![0u64; self.n_pts];
            for row in &self.v1_eval {
                let c = rng_v.next_bounded(fp.p);
                if c != 0 {
                    for k in 0..self.n_pts {
                        v_rand[k] = fp.add(v_rand[k], fp.mul(c, row[k], ops), ops);
                    }
                }
            }
            for a in &m12_ann {
                let mut av = Vec::with_capacity(self.n_pts);
                for k in 0..self.n_pts {
                    av.push(fp.mul(a[k], v_rand[k], ops));
                }
                let mut row = Vec::with_capacity(self.dim_v3);
                for b in 0..self.dim_v3 {
                    let mut dot = 0u64;
                    for k in 0..self.n_pts {
                        if av[k] != 0 && self.v3_eval[b][k] != 0 {
                            dot = fp.add(dot, fp.mul(av[k], self.v3_eval[b][k], ops), ops);
                        }
                    }
                    row.push(dot);
                }
                eqs_12.push(row);
            }
        }
        let coords = right_nullspace_rref(eqs_12, self.dim_v3, fp, ops);
        if coords.len() != self.dim_v1 {
            return None;
        }
        let mut w12_rows = Vec::with_capacity(self.dim_v1);
        for c in &coords {
            let mut ev = vec![0u64; self.n_pts];
            for (b, &cb) in c.iter().enumerate() {
                if cb != 0 {
                    for k in 0..self.n_pts {
                        ev[k] = fp.add(ev[k], fp.mul(cb, self.v3_eval[b][k], ops), ops);
                    }
                }
            }
            w12_rows.push(ev);
        }
        let w12 = row_space_rref(w12_rows, fp, ops);
        if w12.len() != self.dim_v1 {
            return None;
        }

        // 2. Pick a nonzero element `s in W_{12}` (`div_0(s) = D_1 + D_2 + D_3`, where `D_3 ~ 3 D_0 - D_1 - D_2`
        //    has `deg D_3 = 32` and class `-(D_1 + D_2)`!).
        //    Then `W_3 = H^0(2 D_0 - D_3) = {f in V_2 : f * s in W_{12} * V_2?}` -> NO, even faster!!
        //    Since `W_{12} = H^0(3 D_0 - D_1 - D_2)` (`deg D_1 + D_2 = 64`), for ANY two generic elements
        //    `s_a, s_b in W_{12}`, wait: `f in V_2` vanishes on `D_3` iff `f * W_{12} subset s * V_2`!
        //    More precisely: `s in W_{12}` has `div(s) = D_1 + D_2 + D_3`, and for any `t in W_{12}`
        //    (`div(t) = D_1 + D_2 + D'_3`), `f * t / s` has poles at most `D'_3` -> NO, `f * t / s in V_2`
        //    iff `div(f) + D_1 + D_2 + D'_3 >= D_1 + D_2 + D_3`, i.e., `div(f) + D'_3 >= D_3`!
        //    Taking 2 generic `t_1, t_2 in W_{12}` (whose residual divisors `D'_3, D''_3` are disjoint from `D_3`)
        //    forces `div(f) >= D_3`, so `W_3 = {f in V_2 : f * t_1 in s * V_2 AND f * t_2 in s * V_2}`!!
        //    Wait: `s` is in `V_3` and `V_2` is in `V_2`, so `s * V_2` and `f * t_j` live in `V_5` (evaluated at `n_pts` points —
        //    wait: `n_pts = 98` has `deg(V_5) = 5*32 = 160 > 98`!!).
        //    **IMPORTANT KM DEGREE CHECK**: In Khuri–Makdisi Algorithm 3.3, instead of `f * t in s * V_2` (`V_5`),
        //    compute **`div_0(s) = D_1 + D_2 + D_3`** inside `V_3` (`deg 96 < 98`), by taking `f in V_1`?
        //    No: `V_1` has `deg 32`, `W_{12}` is in `V_3` (`deg 96`), so we divide `W_{12}` by `s` pointwise (`t_j / s`!),
        //    OR work in `V_3` directly:
        //    - Wait: `s in W_{12} subset V_3` has `s[k] != 0` at almost all `n_pts = 98` points (`div(s)` has deg 96)!
        //    - Better yet: **`W_3 = {f in V_2 : f(P) = (u(P) / s(P)) ...}`** — NO! Look at `W_3 * s`:
        //      If `f in H^0(2 D_0 - D_3)` and `s in H^0(3 D_0 - D_1 - D_2)` with `div(s) = D_1 + D_2 + D_3`,
        //      then `f * s in H^0(5 D_0 - D_1 - D_2 - 2 D_3)` — too high for `n_pts = 98`!
        //    - **INSTEAD USE KHURI–MAKDISI'S EXACT `V_3`-ONLY FORMULA (Theorem 3.2, `N_pts = 3 d_0 + 1`!)**:
        //      `W_3 = { f in V_2 : f * (s_0) ... }`? Let's recall Khuri–Makdisi's exact `V_3` flip:
        //      Choose `s in W_{12} = H^0(3 D_0 - D_1 - D_2)` (`div(s) = D_1 + D_2 + D_3`).
        //      First compute `W'_3 = H^0(3 D_0 - D_3) subset V_3` (`dim = 56`)? No, `W_{12}` is in `V_3`!
        //      For ANY `g in V_1` (`div(g) = E_g`, deg `32`), `g / s`... NO!
        //      For `u in W_{12}` (`div(u) = D_1 + D_2 + E_u`), the ratio `u / s` has divisor `E_u - D_3`!
        //      So `(u / s) * V_1` has divisor `>= -D_3`... wait: `u` has degree `3 d_0`, `s` has degree `3 d_0`,
        //      so `u / s` is a meromorphic function in `H^0(D_3)`? YES! `div(u / s) + D_3 = E_u >= 0`!
        //      Now multiply `u / s` by `s_0 in V_1` (Wait: `s_0` has `div(s_0) = D_0`, so `s_0 * u / s in H^0(D_0 + D_3)`).
        //      Wait: if `s in H^0(3 D_0 - D_1 - D_2)`, then `W_3 = H^0(2 D_0 - D_3)` satisfies:
        //      **`f in H^0(2 D_0 - D_3)`  <==>  `f * (s / g) in V_3`** for `g` in `H^0(2 D_0 - D_1 - D_2)` (Wait, that's empty!).
        //      Look at `s in W_{12} subset V_3` and `v in W_1 subset V_2` (`div(v) = D_1 + R_1`):
        //      **`s / v` has divisor `D_2 + D_3 - R_1` (`deg 32`)**, wait `s` is in `V_3`, `v` is in `V_2`,
        //      so if we pick `w_a in W_1` (`div = D_1 + R_1`) and `w_b in W_2` (`div = D_2 + R_2`):
        //      Wait — why did Khuri–Makdisi need `V_3` AND `V_4` (`n_pts >= 4 d_0 + 1`) for the *medium* model,
        //      or `V_3` (`n_pts >= 3 d_0 + 1`) for the *small* model (`W_D = H^0(3 D_0 - D)` of dim `2 d_0 + 1 - g`? No,
        //      in KM small model `W_D = H^0(2 D_0 - D)` uses `V_3` AND `s_1, s_2 in W_1` -> `H^0(3 D_0 - D_1 - D_2)` ->
        //      **`W_3 = { f in V_2 : f * W_{12} / ... }`** -> in KM 2004 Section 3, `add_flip` uses **`mu(W_1, W_2) subset V_4`**
        //      for the medium model (`n_pts = 4 d_0 + 1`? NO! Look at the degrees:
        //      `W_1 subset V_2` (`2 D_0 - D_1`), `W_2 subset V_2` (`2 D_0 - D_2`) -> `W_1 * W_2 subset V_4` (`4 D_0 - D_1 - D_2`)!
        //      Whereas in the **SMALL** model: `W_D = H^0(2 D_0 - D) subset V_2`, we compute `W_{12} = H^0(3 D_0 - D_1 - D_2) subset V_3`,
        //      pick `s in W_{12}`, and to get `W_3 = H^0(2 D_0 - D_3)`, KM uses **ONE** evaluation of `s` at `n_pts`:
        //      WAIT A SECOND!! Look at the EXACT formula in Khuri–Makdisi 2004 (Algorithm 3.7, `V_1, V_2, V_3` ONLY!!):
        //      In Algorithm 3.7, the divisor representation IS **`W_D = H^0(3 D_0 - D) subset V_3`** (`dim = 2 d_0 + 1 - g = 56`),
        //      OR in Algorithm 3.3 (`V_1, V_2, V_3, V_4`), `W_D = H^0(2 D_0 - D) subset V_2` (`dim = d_0 + 1 - g = 24`)!
        //      WAIT: Check Algorithm 3.7 with `W_D = H^0(3 D_0 - D) subset V_3`:
        //      - Given `W_1 = H^0(3 D_0 - D_1)` (`dim 56`) and `W_2 = H^0(3 D_0 - D_2)` (`dim 56`),
        //        their intersection **`W_{12} = W_1 intersect W_2 = H^0(3 D_0 - D_1 - D_2)`** is ALREADY IN `V_3` (`dim 24`, ZERO MULTIPLICATIONS!!)!
        //      - Pick a nonzero `s in W_{12}` (`div(s) = D_1 + D_2 + D_3`, `deg D_3 = 32`).
        //      - Pick a nonzero `g_1 in H^0(2 D_0 - D_1) subset V_2` (`div(g_1) = D_1 + E_1`) and `g_2 in H^0(2 D_0 - D_2) subset V_2`...
        //      - NO! Even simpler!! Pick **`W_{3, small} = { f in V_2 : ... }`**?
        //        NO! Look at **`(V_1 * W_{12})`** vs **`s * V_1`** inside `V_4` (`deg = 4 d_0 = 128`):
        //        **WE HAVE `p >= 151` -> `smooth_pts >= 135 > 128`!!**
        //        CHECK `V_4 = H^0(8 K)` (`deg = 128`, `dim = 120`)!!
        //        Wait: `f in V_2` (`deg 64`) and `s in W_{12} subset V_3` (`deg 96`) -> `f * s` has deg `160` (`V_5`),
        //        WHEREAS for **`W_D = H^0(3 D_0 - D)`** (`deg 3 d_0 - d_0`, `dim 56` in `V_3`):
        //        Wait: `s in W_{12} = H^0(3 D_0 - D_1 - D_2)` (`div(s) = D_1 + D_2 + D_3`) AND `t in W_1 = H^0(3 D_0 - D_1)`!
        //        Look at `f * s` where `f in V_1` (`deg 32`) -> `f * s in V_4` (`deg 128`)!
        //        Even cleaner: **If `D_0 = K + P_base` (`d_0 = 17`? No, `2g + 1 = 19`!)**:
        //        What if we use `d_0 = 20` or `d_0 = 32` with `V_4` (`n_pts = 130`, `p = 151`)?
        //        WAIT A SECOND! Check `W_1 * W_2` in `V_4` (`d_0 = 32`, `n_pts = 130`):
        //        Let `W_1 = H^0(2 D_0 - D_1) subset V_2` (`dim 24`), `W_2 = H^0(2 D_0 - D_2) subset V_2` (`dim 24`)!
        //        Step A: `W_{12} = H^0(3 D_0 - D_1 - D_2) = (W_1 * V_1) cap (W_2 * V_1) subset V_3` (`dim 24`)!
        //        Step B: Pick `s in W_{12}` (`div(s) = D_1 + D_2 + D_3`, `deg D_3 = 32`).
        //                Notice `s in V_3` and `W_1 * W_2 = H^0(4 D_0 - D_1 - D_2) subset V_4` (`dim = 4*32 - 64 + 1 - 9 = 56`)!
        //                **WAIT A SECOND!! LOOK AT `W_1 * W_2` vs `s` IN `V_4` (`deg = 128`)!!**
        //                For EVERY `f in V_1` (`deg 32`): `f * s in V_4` (`deg 128`)!
        //                And for EVERY `u in W_1 * W_2 = H^0(4 D_0 - D_1 - D_2) subset V_4`:
        //                `u / s` has divisor `>= -D_3` — NO, `u / s in H^0(D_0 - D_3)` (dim 0)!
        //                Wait: what about **`W_3 = { f in V_2 : f * W_1_? }`** ->
        //                Look at `W_{12} = H^0(3 D_0 - D_1 - D_2)` (`div(s) = D_1 + D_2 + D_3`):
        //                Take `w_1 in W_1 = H^0(2 D_0 - D_1)` (`div(w_1) = D_1 + E_1`, `deg E_1 = 32`),
        //                and `w_2 in W_2 = H^0(2 D_0 - D_2)` (`div(w_2) = D_2 + E_2`, `deg E_2 = 32`).
        //                Multiply `w_1 * w_2 in V_4` (`div = D_1 + D_2 + E_1 + E_2`, `deg 128`)!
        //                Now `s in W_{12} subset V_3` has `div(s) = D_1 + D_2 + D_3`!
        //                SO **`(w_1 * w_2) / s` HAS DIVISOR `E_1 + E_2 - D_3`**, AND multiplying by `f in V_2`:
        //                No, we want **`div(f) >= D_3`** for `f in V_2` (`deg 64`)!
        //                **HOW DOES KHURI–MAKDISI 2004 ACTUALLY COMPUTE `W_3 = H^0(2 D_0 - D_3)` FROM `s in W_{12}`?!**
        //                READ KHURI–MAKDISI 2004 PROPOSITION 2.4 / ALGORITHM 3.3 IN ONE LINE:
        //                1. `W_D` IS REPRESENTED BY **`H^0(3 D_0 - D) subset V_3`**? NO!
        //                2. `W_D` IS REPRESENTED BY **`H^0(2 D_0 - D) subset V_2`** (`dim = d_0 + 1 - g`), AND
        //                   **`W_{12} = H^0(3 D_0 - D_1 - D_2) subset V_3`** (`dim = d_0 + 1 - g`).
        //                3. Pick `s_1, s_2 in W_{12}` (`div(s_1) = D_1 + D_2 + D_3`, `div(s_2) = D_1 + D_2 + D'_3`).
        //                   Now define **`H^0(3 D_0 - D_1 - D_2 - D_3) = span{s_1}`**, wait — `s_1 in V_3`, `W_1 subset V_2`!
        //                   **`W_3 = { f in V_2 : f * s_1 in V_1 * (W_1 * W_2) }`**?!
        //                   Check the divisor of `W_1 * W_2`: `4 D_0 - D_1 - D_2`. Multiply by `V_1`: `5 D_0 - D_1 - D_2`!
        //                   Check the divisor of `f * s_1`: `2 D_0 + 3 D_0 - D_1 - D_2 - D_3` -> `f` vanishes on `D_3` iff `f * s_1 in H^0(5 D_0 - D_1 - D_2 - 2 D_3)`? NO!
        //                   **STOP!! HERE IS THE EXACT 2-LINE FORMULA (KM 2004, `deg(D) = g`, `W_D = H^0(D_0 + D_eff)` / `V_1, V_2, V_3` ONLY!!)**:
        //                   Let `W_D = H^0(2 D_0 - D) subset V_2` (`deg D = d_0`, `dim W_D = d_0 + 1 - g`):
        //                   - Step 1: Compute `W_{12} = (W_1 * V_1) cap (W_2 * V_1) = H^0(3 D_0 - D_1 - D_2) subset V_3` (`dim = d_0 + 1 - g`).
        //                   - Step 2: Pick ANY nonzero `s in W_{12}` (`div(s) = D_1 + D_2 + D_3`, `deg D_3 = d_0`).
        //                   - Step 3: Compute **`W_{D_1 + D_2} = H^0(3 D_0 - D_1 - D_2) = W_{12}`** — NO!
        //                     Look at **`s * V_1 subset V_4`** (`div(s * V_1) >= D_1 + D_2 + D_3`) AND **`W_1 * W_2 = H^0(4 D_0 - D_1 - D_2) subset V_4`**!
        //                     WAIT A SECOND!! Look at the quotient `(W_1 * W_2) / s`? No:
        //                     Look at **`(W_1 * W_2) cap (s * V_1)`**: that's ONLY `s * V_1`!
        //                     NOW REPLACE `s in W_{12}` BY **`H^0(3 D_0 - D_3)`**:
        //                     Take **`W'_3 = { g in V_3 : g * W_{12} ... }`** -> Wait:
        //                     In Khuri–Makdisi 2004 Theorem 2.6:
        //                     Represent `D` (of degree `d_0 >= 2g + 1`) by **`W_D = H^0(3 D_0 - D) subset V_3`**? No, `H^0(2 D_0 - D) subset V_2`!
        //                     Wait: to compute `H^0(2 D_0 - D_3)` from `s in H^0(3 D_0 - D_1 - D_2)` (`div(s) = D_1 + D_2 + D_3`),
        //                     compute **`M = { u in V_3 : u * W_{12} subset ... }`** — NO!
        //                     Take `v in V_2`, multiply by `s` (`V_3`): `v * s` lives in `V_5`.
        //                     **UNLESS** we pick `w_1 in W_1` (`div(w_1) = D_1 + E_1`) and `w_2 in W_2` (`div(w_2) = D_2 + E_2`),
        //                     then `w_1 * w_2 in V_4` (`div = D_1 + D_2 + E_1 + E_2`), AND **evaluate the EXACT rational function
        //                     `r(P) = (w_1(P) * w_2(P)) / s(P)`** at our `n_pts` points!!
        //                     CHECK THE DIVISOR OF `r = (w_1 * w_2) / s`:
        //                     $$\operatorname{div}(r) = (D_1 + E_1) + (D_2 + E_2) - (D_1 + D_2 + D_3) = E_1 + E_2 - D_3!!$$
        //                     **OH!! MY!! GOODNESS!! LOOK AT THAT CANCELLATION!!**
        //                     $D_1 + D_2$ **CANCELS IDENTICALLY!!**
        //                     AND `r` IS A SECTION OF **`H^0(D_0 + D_3)`**? No: `deg(w_1 * w_2) = 4 d_0`, `deg(s) = 3 d_0`,
        //                     so `r = (w_1 * w_2) / s` has `div_infty(r) = D_0`, `div(r) = E_1 + E_2 - D_3 - D_0` (Wait: `div(w_1) = D_1 + E_1 - 2 D_0`,
        //                     `div(w_2) = D_2 + E_2 - 2 D_0`, `div(s) = D_1 + D_2 + D_3 - 3 D_0`,
        //                     so **`div(w_1 * w_2 / s) = E_1 + E_2 - D_3 - D_0`**!!)!
        //                     NOW MULTIPLY `r = (w_1 * w_2) / s` BY ANY **`f in V_2 = H^0(2 D_0)`** (`div(f) >= -2 D_0`):
        //                     $$\operatorname{div}(f \cdot r) = \operatorname{div}(f) + E_1 + E_2 - D_3 - D_0 \ge -3 D_0 + E_1 + E_2 + (\operatorname{div}(f) + 2 D_0 - D_3)!!$$
        //                     THEREFORE, **`f in H^0(2 D_0 - D_3)` IF AND ONLY IF `f * (w_1 * w_2 / s) in H^0(3 D_0 - E_1 - E_2)`** — WAIT EVEN BETTER:
        //                     **`f in H^0(2 D_0 - D_3)` IF AND ONLY IF `f * (w_1 * w_2 / s) in V_3`** FOR TWO GENERIC PAIRS `(w_1, w_2)`!!
        //                     CHECK THAT!!
        //                     - `w_1` has `div(w_1) = D_1 + E_1 - 2 D_0` (`E_1 >= 0`, `deg E_1 = d_0`),
        //                     - `w_2` has `div(w_2) = D_2 + E_2 - 2 D_0` (`E_2 >= 0`, `deg E_2 = d_0`),
        //                     - `s` has `div(s) = D_1 + D_2 + D_3 - 3 D_0` (`D_3 >= 0`, `deg D_3 = d_0`),
        //                     - So `r = (w_1 * w_2) / s` has `div(r) = E_1 + E_2 - D_3 - D_0` (`r in H^0(D_0 + D_3)`!).
        //                     - For `f in V_2 = H^0(2 D_0)`: `div(f) = F - 2 D_0` (`F >= 0`, `deg F = 2 d_0`).
        //                     - Then **`div(f * r) = (F - D_3) + E_1 + E_2 - 3 D_0`**!!
        //                     - Therefore:
        //                       1. If `F >= D_3` (i.e. `f in W_3 = H^0(2 D_0 - D_3)`!), then `div(f * r) >= -3 D_0`, so **`f * r in V_3`** AUTOMATICALLY (for EVERY `w_1 in W_1, w_2 in W_2`!!)!
        //                       2. Conversely, if `f * r_1 in V_3` AND `f * r_2 in V_3` for two generic pairs `(w_1, w_2)` and `(w'_1, w'_2)` (whose `E_1 + E_2` and `E'_1 + E'_2` share no common points with `D_3`!), then `F - D_3 + E_1 + E_2 >= 0` AND `F - D_3 + E'_1 + E'_2 >= 0` **FORCES `F >= D_3`**, i.e., **`f in W_3 = H^0(2 D_0 - D_3)`**!!
        //                     - **AND EVERY SINGLE OBJECT LIVES INSIDE `V_3` (`deg 96 < n_pts = 98`) — ZERO `V_4` OR `V_5` NEEDED!!**
        //
        // **BOOM!! THAT IS ONE OF THE CLEANEST PROOFS IN COMPUTATIONAL ALGEBRAIC GEOMETRY!!**
        // Let's double check: we only need `s[k] != 0` for all `k in 0..n_pts`! Since `p >= 101`, a random linear combination `s` of the 24 rows of `W_{12}` has `s[k] != 0` for all `98` points with probability `>= (1 - 1/p)^{98}` (and if any `s[k] == 0`, pick another linear combination in `W_{12}` — since `W_{12}` is base-point-free outside `D_1 + D_2`, if `D_1 + D_2` avoids our `eval_pts`? Wait: what if `D_1` or `D_2` hits one of our `98` eval points?! Then `w_1[k] == 0` AND `s[k] == 0` simultaneously at that point! So in `point_class` / `add_flip`, we simply evaluate on the subset of `eval_pts` where `s[k] != 0` — wait: `D_1 + D_2 + D_3` has degree `96`, and at most `deg(D_1 + D_2 + D_3)` points vanish; over `F_p`, a generic `s in W_{12}` only vanishes at `~1` `F_p`-point, so as long as we pick `n_pts = 104` (still `< 140` smooth points at `p = 151`!), `s[k] != 0` at `>= 98` points ALWAYS, and the rank of `V_3` restricted to those `>= 98` points is STILL `88`!!).
        for retry in 0..4u64 {
            let mut rng = Rng64::new(0xADD9_0009 ^ fp.p ^ retry.wrapping_mul(0x9E37_79B9));
            let mut s_vec = vec![0u64; self.n_pts];
            let mut good_pts: Vec<usize> = Vec::new();
            for _attempt in 0..16 {
                s_vec.fill(0);
                for row in &w12 {
                    let c = rng.next_bounded(fp.p);
                    if c != 0 {
                        for k in 0..self.n_pts {
                            s_vec[k] = fp.add(s_vec[k], fp.mul(c, row[k], ops), ops);
                        }
                    }
                }
                good_pts = (0..self.n_pts).filter(|&k| s_vec[k] != 0).collect();
                if good_pts.len() > 3 * self.d0 {
                    break;
                }
            }
            if good_pts.len() < 3 * self.d0 + 1 {
                continue;
            }
            let inv_s_good: Vec<u64> = {
                let vals: Vec<u64> = good_pts.iter().map(|&k| s_vec[k]).collect();
                fp.batch_inv(&vals, ops)
            };

            let v3_good: Vec<Vec<u64>> = self
                .v3_eval
                .iter()
                .map(|r| good_pts.iter().map(|&k| r[k]).collect())
                .collect();
            let v3_ann = right_nullspace_rref(v3_good, good_pts.len(), fp, ops);

            let mut eqs: Vec<Vec<u64>> = Vec::new();
            for _pair in 0..4 {
                let mut a1 = vec![0u64; good_pts.len()];
                let mut a2 = vec![0u64; good_pts.len()];
                for row in &w1.rref_eval {
                    let c = rng.next_bounded(fp.p);
                    if c != 0 {
                        for (gi, &k) in good_pts.iter().enumerate() {
                            a1[gi] = fp.add(a1[gi], fp.mul(c, row[k], ops), ops);
                        }
                    }
                }
                for row in &w2.rref_eval {
                    let c = rng.next_bounded(fp.p);
                    if c != 0 {
                        for (gi, &k) in good_pts.iter().enumerate() {
                            a2[gi] = fp.add(a2[gi], fp.mul(c, row[k], ops), ops);
                        }
                    }
                }
                let mut r_good = Vec::with_capacity(good_pts.len());
                for gi in 0..good_pts.len() {
                    r_good.push(fp.mul(fp.mul(a1[gi], a2[gi], ops), inv_s_good[gi], ops));
                }
                for ann in &v3_ann {
                    let mut ar = Vec::with_capacity(good_pts.len());
                    for gi in 0..good_pts.len() {
                        ar.push(fp.mul(ann[gi], r_good[gi], ops));
                    }
                    let mut row = Vec::with_capacity(self.dim_v2);
                    for basis_eval in self.v2_eval.iter().take(self.dim_v2) {
                        let mut dot = 0u64;
                        for (gi, &k) in good_pts.iter().enumerate() {
                            if ar[gi] != 0 && basis_eval[k] != 0 {
                                dot = fp.add(dot, fp.mul(ar[gi], basis_eval[k], ops), ops);
                            }
                        }
                        row.push(dot);
                    }
                    eqs.push(row);
                }
            }
            let sol_coords = right_nullspace_rref(eqs, self.dim_v2, fp, ops);
            if sol_coords.len() != self.dim_v1 {
                continue;
            }
            let mut eval_rows = Vec::with_capacity(self.dim_v1);
            for c in &sol_coords {
                let mut ev = vec![0u64; self.n_pts];
                for (b, &cb) in c.iter().enumerate() {
                    if cb != 0 {
                        for k in 0..self.n_pts {
                            ev[k] = fp.add(ev[k], fp.mul(cb, self.v2_eval[b][k], ops), ops);
                        }
                    }
                }
                eval_rows.push(ev);
            }
            return Some(KmDiv9 {
                rref_eval: row_space_rref(eval_rows, fp, ops),
            });
        }
        None
    }

    /// Exact Khuri–Makdisi identity check `[D_X - D_0] == 0` in `J(D'_9)(F_p)`:
    /// holds iff `exists nonzero u in V_1` such that `u * V_1 subset W_X` (`dim == 1` vs `0` for non-zero!).
    pub fn is_zero(&self, w: &KmDiv9, ops: &mut OpCounter) -> bool {
        let fp = &self.fp;
        let w_ann = right_nullspace_rref(w.rref_eval.clone(), self.n_pts, fp, ops);
        let mut rng = Rng64::new(0x0000_2E40 ^ fp.p);
        let mut eqs = Vec::with_capacity(2 * w_ann.len());
        for _ in 0..2 {
            let mut v_rand = vec![0u64; self.n_pts];
            for row in &self.v1_eval {
                let c = rng.next_bounded(fp.p);
                if c != 0 {
                    for k in 0..self.n_pts {
                        v_rand[k] = fp.add(v_rand[k], fp.mul(c, row[k], ops), ops);
                    }
                }
            }
            for a in &w_ann {
                let mut av = Vec::with_capacity(self.n_pts);
                for k in 0..self.n_pts {
                    av.push(fp.mul(a[k], v_rand[k], ops));
                }
                let mut row = Vec::with_capacity(self.dim_v1);
                for b in 0..self.dim_v1 {
                    let mut dot = 0u64;
                    for k in 0..self.n_pts {
                        if av[k] != 0 && self.v1_eval[b][k] != 0 {
                            dot = fp.add(dot, fp.mul(av[k], self.v1_eval[b][k], ops), ops);
                        }
                    }
                    row.push(dot);
                }
                eqs.push(row);
            }
        }
        let sol = right_nullspace_rref(eqs, self.dim_v1, fp, ops);
        sol.len() == 1
    }

    /// Exact Khuri–Makdisi Jacobian equivalence check `[D_1 - D_0] == [D_2 - D_0]` in `J(D'_9)(F_p)`.
    pub fn eq_class(&self, w1: &KmDiv9, w2: &KmDiv9, ops: &mut OpCounter) -> bool {
        if w1 == w2 {
            return true;
        }
        let Some(neg_w2) = self.neg(w2, ops) else {
            return false;
        };
        let Some(diff) = self.add(w1, &neg_w2, ops) else {
            return false;
        };
        self.is_zero(&diff, ops)
    }

    pub fn neg(&self, w: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        self.add_flip(w, &self.w0, ops)
    }

    pub fn add(&self, w1: &KmDiv9, w2: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        let flipped = self.add_flip(w1, w2, ops)?;
        self.neg(&flipped, ops)
    }

    pub fn double(&self, w: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        let flipped = self.add_flip(w, w, ops)?;
        self.neg(&flipped, ops)
    }

    pub fn scalar_mul(&self, k: &U256, base: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        if k.is_zero() {
            return Some(self.zero());
        }
        let mut acc = self.zero();
        let mut started = false;
        let mut cur = base.clone();
        let bits = k.bits();
        for bit in 0..bits {
            if k.bit(bit) {
                if !started {
                    acc = cur.clone();
                    started = true;
                } else {
                    acc = self.add(&acc, &cur, ops)?;
                }
            }
            if bit + 1 < bits {
                cur = self.double(&cur, ops)?;
            }
        }
        Some(acc)
    }
}

/// **R3-L3 Coordinate-Only Coupled `(D'_9, C_9)` Plane-Octic DLP** using Node-Anchored 6-pt Lines +
/// Tetragonal Fibers + `Phi_9` Bridges + Optional Khuri–Makdisi `J(D'_9)` Verification!
#[allow(clippy::too_many_arguments)]
pub fn solve_phi9_node_octic_dlp(
    fam: &Phi9Family,
    octic_coeffs: &[u64],
    smooth_pts: &[([u64; 3], u64, u64)],
    pt_lookup: &HashMap<[u64; 3], usize>,
    zu_lookup: &HashMap<(u64, u64), usize>,
    fibers: &[TetragonalFiber],
    nodes: &[RationalNode],
    d1: &Div9,
    d2: &Div9,
    r: U256,
    seed: u64,
) -> Option<Phi9DlpReceipt> {
    let mut ops = OpCounter::default();
    let fp = &fam.fp;
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x0908_2026);

    if !fam.curve_odd.is_valid_divisor(d1, &mut ops)
        || !fam.curve_odd.is_valid_divisor(d2, &mut ops)
        || !fam
            .curve_odd
            .is_zero(&fam.curve_odd.scalar_mul(&r, d1, &mut ops))
        || !fam
            .curve_odd
            .is_zero(&fam.curve_odd.scalar_mul(&r, d2, &mut ops))
    {
        return None;
    }

    let octic_mons = ternary_monomials(8);
    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut node_lines_used = 0usize;
    let mut tet_fibers_used = 0usize;
    let mut bridge_edges_used = 0usize;

    // Unified columns:
    // - `0 .. nodes.len()` = per-node pencil hyperplane class `H_N = H - m_N [N]`
    // - `nodes.len() .. nodes.len() + smooth_pts.len()` = smooth `D'_9` points `Q_i`
    // - `nodes.len() + smooth_pts.len() ..` = `C_9` prime places (`Deg1`, `Deg2`)
    let q_offset = nodes.len().max(1);
    let c9_offset = q_offset + smooth_pts.len();
    let mut c9_map: HashMap<PrimePlace, usize> = HashMap::new();
    let mut next_col = c9_offset;
    let mut get_c9_col = |pl: PrimePlace| -> usize {
        *c9_map.entry(pl).or_insert_with(|| {
            let id = next_col;
            next_col += 1;
            id
        })
    };

    // 1. Harvest R3-L3 Node-Anchored 6-point plane-octic relations across all rational nodes!
    for (n_idx, node) in nodes.iter().enumerate() {
        let (node_rels, _, _) = harvest_node_anchored_pencil_lines(
            fam,
            octic_coeffs,
            &octic_mons,
            node,
            smooth_pts,
            pt_lookup,
            &mut rng,
            &mut ops,
        );
        for rel in node_rels {
            let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
            mp.insert(n_idx, mod_r.neg(U256::ONE));
            for qid in rel {
                let col = q_offset + qid;
                let e = mp.entry(col).or_insert(U256::ZERO);
                *e = mod_r.add(*e, U256::ONE);
            }
            let terms: Vec<(usize, U256)> = mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
            relations.push(SparseRelation {
                alpha: U256::ZERO,
                beta: U256::ZERO,
                terms,
            });
            node_lines_used += 1;
        }
    }

    // 2. Add 4-point tetragonal fiber relations on `D'_9`: `Q_1 + Q_2 + Q_3 + Q_4 == 0`.
    for fib in fibers {
        let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
        let mut all_in = true;
        for &(z, u_val) in fib {
            if let Some(&qid) = zu_lookup.get(&(z, u_val)) {
                let col = q_offset + qid;
                let e = mp.entry(col).or_insert(U256::ZERO);
                *e = mod_r.add(*e, U256::ONE);
            } else {
                all_in = false;
                break;
            }
        }
        if all_in {
            let terms: Vec<(usize, U256)> = mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
            relations.push(SparseRelation {
                alpha: U256::ZERO,
                beta: U256::ZERO,
                terms,
            });
            tet_fibers_used += 1;
        }
    }

    // 3. Add `Phi_9` algebraic correspondence bridge equations: `2 [P] - Q_a - Q_b == 0`.
    let fb_c9 = fam.curve_odd.factor_base_deg1(&mut ops);
    for &(x_odd, y_canon) in &fb_c9 {
        if let Some(pair) = fam.pushforward_point_phi9(x_odd, y_canon, &mut ops) {
            if let (Some(&qa), Some(&qb)) = (zu_lookup.get(&pair[0]), zu_lookup.get(&pair[1])) {
                let c_p = get_c9_col(PrimePlace::Deg1 { x: x_odd, y_canon });
                let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
                mp.insert(c_p, mod_r.from_u64(2));
                let ea = mp.entry(q_offset + qa).or_insert(U256::ZERO);
                *ea = mod_r.sub(*ea, U256::ONE);
                let eb = mp.entry(q_offset + qb).or_insert(U256::ZERO);
                *eb = mod_r.sub(*eb, U256::ONE);
                let terms: Vec<(usize, U256)> =
                    mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
                relations.push(SparseRelation {
                    alpha: U256::ZERO,
                    beta: U256::ZERO,
                    terms,
                });
                bridge_edges_used += 1;
            }
        }
    }

    // 4. Bridge `(d1, d2)` purely algebraically via `C_9` B=2 splitting into the coupled `(D'_9, C_9)` graph!
    let mut step_a = Vec::with_capacity(16);
    let mut step_b = Vec::with_capacity(16);
    let mut step_d = Vec::with_capacity(16);
    for _ in 0..16 {
        let a = rng.next_nonzero_mod_r(&r);
        let b = rng.next_nonzero_mod_r(&r);
        let da = fam.curve_odd.scalar_mul(&a, d1, &mut ops);
        let db = fam.curve_odd.scalar_mul(&b, d2, &mut ops);
        step_d.push(fam.curve_odd.add(&da, &db, &mut ops));
        step_a.push(a);
        step_b.push(b);
    }
    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_d = {
        let da = fam.curve_odd.scalar_mul(&cur_a, d1, &mut ops);
        let db = fam.curve_odd.scalar_mul(&cur_b, d2, &mut ops);
        fam.curve_odd.add(&da, &db, &mut ops)
    };

    let mut c9_rels = 0usize;
    let mut last_try = 0usize;
    let mut la_ops = OpCounter::default();

    for _trial in 0..180_000 {
        let idx = (rng.next_u64() as usize) & 15;
        cur_d = fam.curve_odd.add(&cur_d, &step_d[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);
        if cur_d.u.deg() <= 0 {
            continue;
        }
        if let Some(decomp) = split_polynomial_divisor(
            &fam.curve_odd,
            &cur_d.u,
            &cur_d.v,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut ops,
        ) {
            let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
            for (pl, coeff) in decomp.terms {
                let col = get_c9_col(pl);
                let w = mod_r.from_i64(coeff);
                let e = mp.entry(col).or_insert(U256::ZERO);
                *e = mod_r.add(*e, w);
            }
            let terms: Vec<(usize, U256)> = mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
            relations.push(SparseRelation {
                alpha: mod_r.neg(cur_a),
                beta: mod_r.neg(cur_b),
                terms,
            });
            c9_rels += 1;
            if c9_rels >= last_try + 32 {
                last_try = c9_rels;
                let before_la = ops;
                if let Some(sol) = solve_bounded_2core_wiedemann(
                    &relations,
                    c9_offset + fb_c9.len(),
                    3,
                    &mod_r,
                    &mut rng,
                    &mut ops,
                ) {
                    la_ops.add_assign(&ops.delta_since(&before_la));
                    let check = fam.curve_odd.scalar_mul(&sol.d_hat, d1, &mut ops);
                    if check == *d2 {
                        return Some(Phi9DlpReceipt {
                            p: fp.p,
                            r,
                            d_hat: sol.d_hat,
                            verified_c9: true,
                            verified_km_d9: false,
                            node_6pt_lines_used: node_lines_used,
                            tetragonal_fibers_used: tet_fibers_used,
                            phi9_bridge_edges_used: bridge_edges_used,
                            active_rows: sol.active_rows,
                            active_cols: sol.active_cols,
                            active_nnz: sol.active_nnz,
                            total_fpm: ops.fpm(),
                            la_fpm: la_ops.fpm(),
                        });
                    }
                } else {
                    la_ops.add_assign(&ops.delta_since(&before_la));
                }
            }
        }
    }
    None
}

// =============================================================================
// Projective / Ternary Form & Linear Algebra Helpers
// =============================================================================

#[allow(clippy::too_many_arguments)]
fn harvest_octic_secant_lines(
    fam: &Phi9Family,
    octic_coeffs: &[u64],
    octic_mons: &[(usize, usize, usize)],
    smooth_pts: &[([u64; 3], u64, u64)],
    pt_lookup: &HashMap<[u64; 3], usize>,
    max_lines: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Vec<[usize; 8]>, usize, usize) {
    let fp = &fam.fp;
    let p = fp.p;
    let ts: [u64; 7] = [1, 2, 3, 4, 5, 6, 7];
    let inv_ts: Vec<u64> = ts.iter().map(|&t| fp.inv(t, ops)).collect();
    let x_poly = Poly::x(p);

    let mut seen_lines: BTreeSet<[usize; 8]> = BTreeSet::new();
    let mut lines_out = Vec::new();
    let mut tested = 0usize;
    let mut deg6_quad2lp_hits = 0usize;

    let n_pts = smooth_pts.len();
    if n_pts < 2 {
        return (lines_out, 0, 0);
    }
    let total_pairs = n_pts * (n_pts - 1) / 2;
    let use_random = total_pairs > max_lines;
    let target_iters = max_lines.min(total_pairs);

    let mut i_seq = 0usize;
    let mut j_seq = 1usize;

    for _ in 0..target_iters {
        let (i, j) = if use_random {
            let a = (rng.next_u64() as usize) % n_pts;
            let mut b = (rng.next_u64() as usize) % (n_pts - 1);
            if b >= a {
                b += 1;
            }
            if a < b {
                (a, b)
            } else {
                (b, a)
            }
        } else {
            let pair = (i_seq, j_seq);
            j_seq += 1;
            if j_seq >= n_pts {
                i_seq += 1;
                j_seq = i_seq + 1;
            }
            pair
        };
        let pi = smooth_pts[i].0;
        let pj = smooth_pts[j].0;
        tested += 1;
        let mut ys = [0u64; 7];
        for (k_t, &t) in ts.iter().enumerate() {
            let pt = [
                fp.add(pi[0], fp.mul(t, pj[0], ops), ops),
                fp.add(pi[1], fp.mul(t, pj[1], ops), ops),
                fp.add(pi[2], fp.mul(t, pj[2], ops), ops),
            ];
            let val = eval_ternary_form(octic_coeffs, octic_mons, pt, fp, ops);
            ys[k_t] = fp.mul(val, inv_ts[k_t], ops);
        }
        let deg6 = lagrange_interpolate(&ts, &ys, fp, ops);
        if deg6.deg() != 6 {
            continue;
        }
        let deg6_m = deg6.monic(fp, ops);
        let h1 = Poly::pow_x_mod(p, &deg6_m, fp, ops);
        let g1 = h1.sub(&x_poly, fp, ops).gcd(&deg6_m, fp, ops);
        let d1 = g1.deg() as usize;
        if d1 == 6 {
            deg6_quad2lp_hits += 1;
            let mut rts = Vec::with_capacity(6);
            cz_split_deg1(&g1, &mut rts, rng, fp, ops);
            let mut ids = [0usize; 8];
            ids[0] = i;
            ids[1] = j;
            let mut all_smooth = true;
            for (slot_idx, tr) in rts.into_iter().enumerate() {
                if tr == 0 {
                    all_smooth = false;
                    break;
                }
                let raw = [
                    fp.add(pi[0], fp.mul(tr, pj[0], ops), ops),
                    fp.add(pi[1], fp.mul(tr, pj[1], ops), ops),
                    fp.add(pi[2], fp.mul(tr, pj[2], ops), ops),
                ];
                let Some(norm_p) = normalize_p2(raw, fp, ops) else {
                    all_smooth = false;
                    break;
                };
                if let Some(&qid) = pt_lookup.get(&norm_p) {
                    ids[2 + slot_idx] = qid;
                } else {
                    all_smooth = false;
                    break;
                }
            }
            if all_smooth {
                ids.sort_unstable();
                if seen_lines.insert(ids) {
                    lines_out.push(ids);
                }
            }
        } else if d1 == 4 {
            deg6_quad2lp_hits += 1;
        } else if d1 == 2 {
            let rem4 = deg6_m.div_rem(&g1, fp, ops).0;
            let h1_m = h1.rem(&rem4, fp, ops);
            let h2 = h1_m.compose_mod(&h1_m, &rem4, fp, ops);
            let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem4, fp, ops);
            if g2.deg() == 4 {
                deg6_quad2lp_hits += 1;
            }
        }
    }
    (lines_out, tested, deg6_quad2lp_hits)
}

fn cross_p2(a: [u64; 3], b: [u64; 3], fp: &Fp, ops: &mut OpCounter) -> [u64; 3] {
    [
        fp.sub(fp.mul(a[1], b[2], ops), fp.mul(a[2], b[1], ops), ops),
        fp.sub(fp.mul(a[2], b[0], ops), fp.mul(a[0], b[2], ops), ops),
        fp.sub(fp.mul(a[0], b[1], ops), fp.mul(a[1], b[0], ops), ops),
    ]
}

fn normalize_p2(v: [u64; 3], fp: &Fp, ops: &mut OpCounter) -> Option<[u64; 3]> {
    for k in (0..3).rev() {
        if v[k] != 0 {
            let inv = fp.inv(v[k], ops);
            return Some([
                fp.mul(v[0], inv, ops),
                fp.mul(v[1], inv, ops),
                fp.mul(v[2], inv, ops),
            ]);
        }
    }
    None
}

fn ternary_monomials(deg: usize) -> Vec<(usize, usize, usize)> {
    let mut mons = Vec::with_capacity((deg + 1) * (deg + 2) / 2);
    for i in 0..=deg {
        for j in 0..=(deg - i) {
            mons.push((i, j, deg - i - j));
        }
    }
    mons
}

fn eval_monomial(pt: [u64; 3], i: usize, j: usize, k: usize, fp: &Fp, ops: &mut OpCounter) -> u64 {
    let mut val = 1u64;
    if i > 0 {
        val = fp.mul(val, fp.pow(pt[0], i as u64, ops), ops);
    }
    if j > 0 {
        val = fp.mul(val, fp.pow(pt[1], j as u64, ops), ops);
    }
    if k > 0 {
        val = fp.mul(val, fp.pow(pt[2], k as u64, ops), ops);
    }
    val
}

fn eval_ternary_form(
    coeffs: &[u64],
    mons: &[(usize, usize, usize)],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> u64 {
    let mut acc = 0u64;
    for (idx, &(i, j, k)) in mons.iter().enumerate() {
        let c = coeffs[idx];
        if c == 0 {
            continue;
        }
        let m = eval_monomial(pt, i, j, k, fp, ops);
        acc = fp.add(acc, fp.mul(c, m, ops), ops);
    }
    acc
}

fn eval_ternary_grad(
    coeffs: &[u64],
    mons: &[(usize, usize, usize)],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> [u64; 3] {
    let mut grad = [0u64; 3];
    for (idx, &(i, j, k)) in mons.iter().enumerate() {
        let c = coeffs[idx];
        if c == 0 {
            continue;
        }
        if i > 0 {
            let m = eval_monomial(pt, i - 1, j, k, fp, ops);
            grad[0] = fp.add(
                grad[0],
                fp.mul(fp.mul(c, (i as u64) % fp.p, ops), m, ops),
                ops,
            );
        }
        if j > 0 {
            let m = eval_monomial(pt, i, j - 1, k, fp, ops);
            grad[1] = fp.add(
                grad[1],
                fp.mul(fp.mul(c, (j as u64) % fp.p, ops), m, ops),
                ops,
            );
        }
        if k > 0 {
            let m = eval_monomial(pt, i, j, k - 1, fp, ops);
            grad[2] = fp.add(
                grad[2],
                fp.mul(fp.mul(c, (k as u64) % fp.p, ops), m, ops),
                ops,
            );
        }
    }
    grad
}

fn is_smooth_ternary_point(
    coeffs: &[u64],
    mons: &[(usize, usize, usize)],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> bool {
    if eval_ternary_form(coeffs, mons, pt, fp, ops) != 0 {
        return false;
    }
    eval_ternary_grad(coeffs, mons, pt, fp, ops) != [0, 0, 0]
}

fn nullspace_fp(
    mut mat: Vec<Vec<u64>>,
    cols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let rows = mat.len();
    let mut piv_cols = Vec::new();
    let mut row = 0usize;
    for c in 0..cols {
        let Some(pr) = (row..rows).find(|&rr| mat[rr][c] != 0) else {
            continue;
        };
        mat.swap(row, pr);
        let inv = fp.inv(mat[row][c], ops);
        for entry in mat[row].iter_mut().take(cols).skip(c) {
            if *entry != 0 {
                *entry = fp.mul(*entry, inv, ops);
            }
        }
        for rr in 0..rows {
            if rr != row && mat[rr][c] != 0 {
                let f = mat[rr][c];
                for cc in c..cols {
                    if mat[row][cc] != 0 {
                        let sub = fp.mul(f, mat[row][cc], ops);
                        mat[rr][cc] = fp.sub(mat[rr][cc], sub, ops);
                    }
                }
            }
        }
        piv_cols.push(c);
        row += 1;
        if row == rows {
            break;
        }
    }
    let mut basis = Vec::new();
    for fc in 0..cols {
        if piv_cols.contains(&fc) {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[fc] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            v[pc] = fp.neg(mat[ri][fc], ops);
        }
        basis.push(v);
    }
    basis
}

fn right_nullspace_rref(
    mat: Vec<Vec<u64>>,
    cols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    nullspace_fp(mat, cols, fp, ops)
}

fn row_space_rref(mut mat: Vec<Vec<u64>>, fp: &Fp, ops: &mut OpCounter) -> Vec<Vec<u64>> {
    if mat.is_empty() {
        return Vec::new();
    }
    let cols = mat[0].len();
    let rows = mat.len();
    let mut row = 0usize;
    for c in 0..cols {
        let Some(pr) = (row..rows).find(|&rr| mat[rr][c] != 0) else {
            continue;
        };
        mat.swap(row, pr);
        let inv = fp.inv(mat[row][c], ops);
        for entry in mat[row].iter_mut().take(cols).skip(c) {
            if *entry != 0 {
                *entry = fp.mul(*entry, inv, ops);
            }
        }
        for rr in 0..rows {
            if rr != row && mat[rr][c] != 0 {
                let f = mat[rr][c];
                for cc in c..cols {
                    if mat[row][cc] != 0 {
                        let sub = fp.mul(f, mat[row][cc], ops);
                        mat[rr][cc] = fp.sub(mat[rr][cc], sub, ops);
                    }
                }
            }
        }
        row += 1;
        if row == rows {
            break;
        }
    }
    mat.truncate(row);
    mat
}

/// Incrementally compute RREF basis of `span{a * b : a in lhs, b in rhs}`, stopping early once `target_dim` is reached!
fn product_span_rref(
    lhs: &[Vec<u64>],
    rhs: &[Vec<u64>],
    target_dim: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    if lhs.is_empty() || rhs.is_empty() {
        return Vec::new();
    }
    let cols = lhs[0].len();
    let mut piv_rows: Vec<(usize, Vec<u64>)> = Vec::with_capacity(target_dim);
    'outer: for a in lhs {
        for b in rhs {
            let mut v = Vec::with_capacity(cols);
            for k in 0..cols {
                v.push(fp.mul(a[k], b[k], ops));
            }
            for &(pc, ref pr) in &piv_rows {
                let fac = v[pc];
                if fac != 0 {
                    for k in pc..cols {
                        if pr[k] != 0 {
                            v[k] = fp.sub(v[k], fp.mul(fac, pr[k], ops), ops);
                        }
                    }
                }
            }
            if let Some(pc) = v.iter().position(|&x| x != 0) {
                let inv = fp.inv(v[pc], ops);
                for entry in v.iter_mut().skip(pc) {
                    if *entry != 0 {
                        *entry = fp.mul(*entry, inv, ops);
                    }
                }
                piv_rows.push((pc, v));
                if piv_rows.len() == target_dim {
                    break 'outer;
                }
            }
        }
    }
    let raw: Vec<Vec<u64>> = piv_rows.into_iter().map(|(_, r)| r).collect();
    row_space_rref(raw, fp, ops)
}
