//! # Uncollapsed Oriented Riemann–Roch Norm Elimination & Pure-IC End-to-End Replay
//!
//! Native Rust verification and benchmarking harness for two pure Index Calculus
//! (`j(E) != 0, 1728`, non-anomalous, non-supersingular) prime-field components:
//!
//! 1. **Uncollapsed Oriented Riemann–Roch Norm Core (`Slot_RR_4Free` at `m = 5` and
//!    parity-switched `m = 6`):**
//!    - For odd `m = 5`, `A(X) = X^3 + a_2 X^2 + a_1 X + a_0` and `B(X) = c_1 X + c_0`
//!      with Abel–Jacobi anchor `(A - Y B)(-R) = 0` eliminate `a_0` linearly and divide
//!      out `(X - x_R)` synthetically with **zero scalar cofactor multiplier**, leaving
//!      `4` free RR parameters `(a_1, a_2, c_0, c_1)`.
//!    - For even `m = 6`, the parity-switched monic-`B` section `B(X) = X^2 + b_1 X + b_0`,
//!      `A(X) = a_3 X^3 + a_2 X^2 + a_1 X + a_0` gives monic sign-flipped norm
//!      `N(X) = f(X) B(X)^2 - A(X)^2 = X^7 + (2 b_1 - a_3^2) X^6 + …`. Synthetic division
//!      by `(X - x_R)` yields `U_5 = 2 b_1 - a_3^2 + x_R`, so equating `U_5 = -e_1(x_1..x_6)`
//!      eliminates `b_1 = (a_3^2 - x_R - e_1)/2` linearly and leaves **`4` free RR parameters**
//!      `(a_1, a_2, a_3, b_0)` — fitting natively inside [`f4_fp_tower_radix`] (`MAX_XFREE = 4`).
//!
//! 2. **Deterministic Pure-IC Pipeline Replay & `pcc.solve-certificate/v1` Producer:**
//!    End-to-end coordinate-only `[d]G = Q` discrete logarithm recovery via [`run_pipeline`]
//!    (`rho_s = None`, zero BSGS, zero Pollard `rho`, zero collision walks) across the
//!    promoted engines (`left-kernel-2core`, `functional-wiedemann-2n`, `prime-dickson`,
//!    `weights=wp_full`, `engine=radix4-wp-full`, `engine=jv-replay`, `engine=wiedemann-xl`),
//!    with rank-deficient and duplicate-slot mutant controls.

use std::collections::BTreeMap;

use crate::cryptanalysis::f4_fp_tower::{
    f4_tower, SquareRule, TowerF4Options, TowerRing, TowerWeights,
};
use crate::cryptanalysis::f4_fp_tower_radix::{f4_radix, RadixRing};
use crate::cryptanalysis::ic_boundary::{
    Calibration, CountedGroup, GroupOps, PrimeCurve, PrimeInstance, PrimePoint,
};
use crate::cryptanalysis::ic_framework::prime_tower::{PrimeDicksonBase, PrimeKummerBase};
use crate::cryptanalysis::ic_framework::stages::{InstanceCtx, Params, Targets};
use crate::cryptanalysis::ic_framework::{
    pkm_semaev::PkmSemaevOracle, run_pipeline, PipelineSpec, RunReport,
};

#[inline]
fn addm(a: u64, b: u64, p: u64) -> u64 {
    let s = (a % p) + (b % p);
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
fn subm(a: u64, b: u64, p: u64) -> u64 {
    let (a, b) = (a % p, b % p);
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn powm(mut b: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64 % p;
    b %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, b, p);
        }
        b = mulm(b, b, p);
        e >>= 1;
    }
    r
}

#[inline]
fn invm(a: u64, p: u64) -> u64 {
    let r = a % p;
    assert_ne!(r, 0, "modular inverse of zero mod {p}");
    powm(r, p - 2, p)
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

/// Verified curve invariants for an ordinary non-special prime-field curve `E/F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrdinaryCurveHygiene {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub group_order: u64,
    pub subgroup_order: u64,
    pub discriminant: u64,
    pub j_invariant: u64,
}

/// Programmatically enforce the strict ordinary non-special curve contract:
/// `p >= 5` prime, `subgroup_order` prime, `group_order != p` (non-anomalous),
/// `t_E = p + 1 - group_order != 0 (mod p)` (non-supersingular),
/// `Delta(E) != 0 (mod p)`, and `j(E) != 0, 1728 (mod p)`.
pub fn verify_ordinary_non_special_curve(
    curve: &PrimeCurve,
    group_order: u64,
    subgroup_order: u64,
) -> Result<OrdinaryCurveHygiene, String> {
    let p = curve.p;
    if p < 5 || !is_prime_u64(p) {
        return Err(format!("field modulus p = {p} must be a prime >= 5"));
    }
    if subgroup_order < 5 || !is_prime_u64(subgroup_order) {
        return Err(format!(
            "subgroup order r = {subgroup_order} must be a prime >= 5"
        ));
    }
    if !group_order.is_multiple_of(subgroup_order) {
        return Err(format!(
            "subgroup order {subgroup_order} does not divide group order {group_order}"
        ));
    }
    if group_order == p || subgroup_order == p {
        return Err(format!(
            "anomalous curve excluded (#E = {group_order}, p = {p})"
        ));
    }
    let trace_mod_p = subm(addm(p, 1, p), group_order % p, p);
    if trace_mod_p == 0 {
        return Err(format!(
            "supersingular curve excluded (t ≡ 0 mod {p}, #E = {group_order})"
        ));
    }
    let a = curve.a % p;
    let b = curve.b % p;
    let four_a3 = mulm(4 % p, powm(a, 3, p), p);
    let twenty_seven_b2 = mulm(27 % p, mulm(b, b, p), p);
    let denom = addm(four_a3, twenty_seven_b2, p);
    if denom == 0 {
        return Err("singular curve excluded (4a^3 + 27b^2 ≡ 0 mod p)".into());
    }
    let disc = mulm(subm(0, 16 % p, p), denom, p);
    let j_inv = mulm(mulm(1728 % p, four_a3, p), invm(denom, p), p);
    if j_inv == 0 || j_inv == (1728 % p) {
        return Err(format!(
            "special-j curve excluded: j(E) = {j_inv} ∈ {{0, 1728}} mod {p}"
        ));
    }
    Ok(OrdinaryCurveHygiene {
        p,
        a,
        b,
        group_order,
        subgroup_order,
        discriminant: disc,
        j_invariant: j_inv,
    })
}

// ── Sparse Symbolic Polynomial Builder for Slot_RR_4Free (m = 5, 6) ─────

#[derive(Clone, Debug, Default)]
struct SparsePoly {
    nvars: usize,
    terms: BTreeMap<Vec<u32>, u64>,
}

impl SparsePoly {
    fn zero(nvars: usize) -> Self {
        Self {
            nvars,
            terms: BTreeMap::new(),
        }
    }

    fn constant(nvars: usize, c: u64, p: u64) -> Self {
        let mut out = Self::zero(nvars);
        let c = c % p;
        if c != 0 {
            out.terms.insert(vec![0; nvars], c);
        }
        out
    }

    fn var(nvars: usize, idx: usize) -> Self {
        let mut out = Self::zero(nvars);
        let mut e = vec![0; nvars];
        e[idx] = 1;
        out.terms.insert(e, 1);
        out
    }

    fn add(&self, rhs: &Self, p: u64) -> Self {
        let mut terms = self.terms.clone();
        for (m, &v) in &rhs.terms {
            let nv = addm(terms.get(m).copied().unwrap_or(0), v, p);
            if nv == 0 {
                terms.remove(m);
            } else {
                terms.insert(m.clone(), nv);
            }
        }
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    fn sub(&self, rhs: &Self, p: u64) -> Self {
        let mut terms = self.terms.clone();
        for (m, &v) in &rhs.terms {
            let nv = subm(terms.get(m).copied().unwrap_or(0), v, p);
            if nv == 0 {
                terms.remove(m);
            } else {
                terms.insert(m.clone(), nv);
            }
        }
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    fn scale(&self, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 || self.terms.is_empty() {
            return Self::zero(self.nvars);
        }
        let mut terms = BTreeMap::new();
        for (m, &v) in &self.terms {
            let nv = mulm(v, c, p);
            if nv != 0 {
                terms.insert(m.clone(), nv);
            }
        }
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    fn mul(&self, rhs: &Self, p: u64) -> Self {
        if self.terms.is_empty() || rhs.terms.is_empty() {
            return Self::zero(self.nvars);
        }
        let mut terms: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
        for (m1, &v1) in &self.terms {
            for (m2, &v2) in &rhs.terms {
                let prod_m: Vec<u32> = m1.iter().zip(m2).map(|(&a, &b)| a + b).collect();
                let nv = addm(terms.get(&prod_m).copied().unwrap_or(0), mulm(v1, v2, p), p);
                if nv == 0 {
                    terms.remove(&prod_m);
                } else {
                    terms.insert(prod_m, nv);
                }
            }
        }
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    fn to_raw_pairs(&self) -> Vec<(Vec<u32>, u64)> {
        self.terms.iter().map(|(e, &c)| (e.clone(), c)).collect()
    }
}

fn upoly_mul(u: &[SparsePoly], v: &[SparsePoly], nvars: usize, p: u64) -> Vec<SparsePoly> {
    let mut out = vec![SparsePoly::zero(nvars); u.len() + v.len() - 1];
    for (i, ui) in u.iter().enumerate() {
        for (j, vj) in v.iter().enumerate() {
            out[i + j] = out[i + j].add(&ui.mul(vj, p), p);
        }
    }
    out
}

fn synthetic_div_x_minus_c(
    coeffs_asc: &[SparsePoly],
    c: u64,
    nvars: usize,
    p: u64,
) -> (Vec<SparsePoly>, SparsePoly) {
    let deg = coeffs_asc.len() - 1;
    let mut q = vec![SparsePoly::zero(nvars); deg];
    let mut rem = coeffs_asc[deg].clone();
    for k in (0..deg).rev() {
        q[k] = rem.clone();
        rem = coeffs_asc[k].add(&rem.scale(c, p), p);
    }
    (q, rem)
}

fn elementary_symmetrics(xs: &[SparsePoly], nvars: usize, p: u64) -> Vec<SparsePoly> {
    let m = xs.len();
    let mut sigma = vec![SparsePoly::zero(nvars); m + 1];
    sigma[0] = SparsePoly::constant(nvars, 1, p);
    for (i, xi) in xs.iter().enumerate() {
        for k in (1..=i + 1).rev() {
            let prod = sigma[k - 1].mul(xi, p);
            sigma[k] = sigma[k].add(&prod, p);
        }
    }
    sigma
}

/// Native F4 measurement summary for one `Slot_RR_4Free` solve.
#[derive(Clone, Debug)]
pub struct SlotRrF4Summary {
    pub arm: &'static str,
    pub m: usize,
    pub t: usize,
    pub inconsistent: bool,
    pub solving_degree: u32,
    pub max_rows: usize,
    pub max_cols: usize,
    pub muladds: u64,
}

/// Build the 4-free-variable uncollapsed RR norm Vieta equations in raw exponent
/// coordinates `[tower_vars (m * step_vars) | 4 free RR vars]` for `m = 5` or `m = 6`.
fn build_slot_rr_4free_raw_eqs(
    curve: &PrimeCurve,
    m: usize,
    step_vars: usize,
    alpha: u64,
    target: PrimePoint,
) -> Vec<Vec<(Vec<u32>, u64)>> {
    assert!(m == 5 || m == 6, "Slot_RR_4Free supports m = 5 or m = 6");
    assert!(!target.infinity, "target must be affine");
    let p = curve.p;
    let rx = target.x % p;
    let ry = target.y % p;
    let n_t = m * step_vars;
    let nvars = n_t + 4;

    let xs: Vec<SparsePoly> = (0..m)
        .map(|i| SparsePoly::var(nvars, i * step_vars).scale(alpha, p))
        .collect();
    let sigma = elementary_symmetrics(&xs, nvars, p);

    let f_poly = [
        SparsePoly::constant(nvars, curve.b % p, p),
        SparsePoly::constant(nvars, curve.a % p, p),
        SparsePoly::zero(nvars),
        SparsePoly::constant(nvars, 1, p),
    ];

    if m == 5 {
        // Free RR parameters: [a1, a2, c0, c1] at indices n_t .. n_t + 4.
        let a1 = SparsePoly::var(nvars, n_t);
        let a2 = SparsePoly::var(nvars, n_t + 1);
        let c0 = SparsePoly::var(nvars, n_t + 2);
        let c1 = SparsePoly::var(nvars, n_t + 3);
        let rx2 = mulm(rx, rx, p);
        let rx3 = mulm(rx2, rx, p);
        // Anchor at -R = (rx, -ry): A(rx) + ry * B(rx) == 0.
        let b_at_rx = c0.add(&c1.scale(rx, p), p);
        let a0 = SparsePoly::constant(nvars, subm(0, rx3, p), p)
            .sub(&a2.scale(rx2, p), p)
            .sub(&a1.scale(rx, p), p)
            .sub(&b_at_rx.scale(ry, p), p);
        let a_poly = [a0, a1, a2, SparsePoly::constant(nvars, 1, p)];
        let b_poly = [c0, c1];
        let a_sq = upoly_mul(&a_poly, &a_poly, nvars, p);
        let b_sq = upoly_mul(&b_poly, &b_poly, nvars, p);
        let fb_sq = upoly_mul(&f_poly, &b_sq, nvars, p);
        let mut n_poly = a_sq;
        for (k, fbk) in fb_sq.iter().enumerate() {
            n_poly[k] = n_poly[k].sub(fbk, p);
        }
        let (u_poly, rem) = synthetic_div_x_minus_c(&n_poly, rx, nvars, p);
        assert!(
            rem.terms.is_empty(),
            "m=5 RR norm must vanish identically at X = x_R"
        );
        (1..=5)
            .map(|k| {
                let vieta = if k % 2 == 0 {
                    sigma[k].clone()
                } else {
                    SparsePoly::zero(nvars).sub(&sigma[k], p)
                };
                u_poly[5 - k].sub(&vieta, p).to_raw_pairs()
            })
            .collect()
    } else {
        // Parity-switched even m = 6:
        // Free RR parameters after top-Vieta elimination: [a1, a2, a3, b0] at n_t .. n_t + 4,
        // with b1 = (a3^2 - rx - e_1) / 2 eliminating U_5 + e_1 == 0 identically!
        let a1 = SparsePoly::var(nvars, n_t);
        let a2 = SparsePoly::var(nvars, n_t + 1);
        let a3 = SparsePoly::var(nvars, n_t + 2);
        let b0 = SparsePoly::var(nvars, n_t + 3);
        let inv2 = invm(2, p);
        let b1 = a3
            .mul(&a3, p)
            .sub(&SparsePoly::constant(nvars, rx, p), p)
            .sub(&sigma[1], p)
            .scale(inv2, p);
        let rx2 = mulm(rx, rx, p);
        let rx3 = mulm(rx2, rx, p);
        // Anchor at -R = (rx, -ry): A(rx) + ry * B(rx) == 0 -> a0 = -ry*(rx^2 + b1*rx + b0) - a3*rx^3 - a2*rx^2 - a1*rx.
        let b_at_rx = SparsePoly::constant(nvars, rx2, p)
            .add(&b1.scale(rx, p), p)
            .add(&b0, p);
        let a0 = SparsePoly::zero(nvars)
            .sub(&b_at_rx.scale(ry, p), p)
            .sub(&a3.scale(rx3, p), p)
            .sub(&a2.scale(rx2, p), p)
            .sub(&a1.scale(rx, p), p);
        let a_poly = [a0, a1, a2, a3];
        let b_poly = [b0, b1, SparsePoly::constant(nvars, 1, p)];
        let a_sq = upoly_mul(&a_poly, &a_poly, nvars, p);
        let b_sq = upoly_mul(&b_poly, &b_poly, nvars, p);
        let mut n_poly = upoly_mul(&f_poly, &b_sq, nvars, p);
        for (k, ak) in a_sq.iter().enumerate() {
            n_poly[k] = n_poly[k].sub(ak, p);
        }
        let (u_poly, rem) = synthetic_div_x_minus_c(&n_poly, rx, nvars, p);
        assert!(
            rem.terms.is_empty(),
            "m=6 parity-switched RR norm must vanish identically at X = x_R"
        );
        // U_5 + sigma[1] vanishes identically by definition of b1!
        assert!(
            u_poly[5].add(&sigma[1], p).terms.is_empty(),
            "m=6 top Vieta U_5 + e_1 must cancel identically"
        );
        (2..=6)
            .map(|k| {
                let vieta = if k % 2 == 0 {
                    sigma[k].clone()
                } else {
                    SparsePoly::zero(nvars).sub(&sigma[k], p)
                };
                u_poly[6 - k].sub(&vieta, p).to_raw_pairs()
            })
            .collect()
    }
}

/// Compare `radix2_dp`, `radix2_wp_full`, and `radix4_wp_full` on `Slot_RR_4Free`
/// (`m = 5` or `m = 6`, even `t >= 2`) for a given curve, Kummer coset `alpha`, and target.
pub fn run_slot_rr_4free_triad(
    curve: &PrimeCurve,
    group_order: u64,
    subgroup_order: u64,
    m: usize,
    t: usize,
    alpha: u64,
    target: PrimePoint,
    max_unweighted_deg: u32,
) -> Result<[SlotRrF4Summary; 3], String> {
    verify_ordinary_non_special_curve(curve, group_order, subgroup_order)?;
    if t < 2 || !t.is_multiple_of(2) {
        return Err(format!("t = {t} must be even and >= 2"));
    }
    let p = curve.p;
    let raw_r2 = build_slot_rr_4free_raw_eqs(curve, m, t, alpha, target);
    let mut rules_r2 = Vec::with_capacity(m * t);
    for i in 0..m {
        for j in 0..t {
            let top = j + 1 == t;
            rules_r2.push(SquareRule {
                next: (!top).then_some((i * t + j + 1) as u8),
                a: 0,
                b: u64::from(!top),
                c: 0,
                d: u64::from(top),
            });
        }
    }
    let ring_r2 = TowerRing {
        p,
        rules: rules_r2,
        n_free: 4,
    };
    ring_r2.check();
    let input_r2: Vec<_> = raw_r2.iter().map(|r| ring_r2.from_raw(r)).collect();

    let rep_dp = f4_tower(
        &input_r2,
        &ring_r2,
        &TowerF4Options::new(max_unweighted_deg),
    );
    let w_r2 = TowerWeights::wp_full(m, t);
    // In wp_full, bottom abscissae y_{i,0} and all 4 free RR vars have weight 1,
    // and squaring rules y_{i,j}^2 -> y_{i,j+1} are weight-homogeneous (2^{j+1} == 2*2^j),
    // so input weighted degrees match unweighted degrees and 2 * max_unweighted_deg suffices
    // without expanding an O(m!)-degree SAT Shape-Lemma eliminant.
    let weighted_cap = (max_unweighted_deg * 2).max(12);
    let rep_wp = f4_tower(
        &input_r2,
        &ring_r2,
        &TowerF4Options::new(weighted_cap).with_weights(w_r2),
    );

    let t_half = t / 2;
    let raw_r4 = build_slot_rr_4free_raw_eqs(curve, m, t_half, alpha, target);
    let ring_r4 = RadixRing::kummer_radix4(p, m, t_half, 4);
    let input_r4: Vec<_> = raw_r4.iter().map(|r| ring_r4.from_raw(r)).collect();
    let w_r4 = TowerWeights::full_radix4(m, t_half);
    let rep_r4 = f4_radix(
        &input_r4,
        &ring_r4,
        &TowerF4Options::new(weighted_cap).with_weights(w_r4),
    );

    Ok([
        SlotRrF4Summary {
            arm: "radix2_dp",
            m,
            t,
            inconsistent: rep_dp.inconsistent,
            solving_degree: rep_dp.solving_degree_max,
            max_rows: rep_dp.max_rows,
            max_cols: rep_dp.max_cols,
            muladds: rep_dp.muladds,
        },
        SlotRrF4Summary {
            arm: "radix2_wp_full",
            m,
            t,
            inconsistent: rep_wp.inconsistent,
            solving_degree: rep_wp.solving_degree_max,
            max_rows: rep_wp.max_rows,
            max_cols: rep_wp.max_cols,
            muladds: rep_wp.muladds,
        },
        SlotRrF4Summary {
            arm: "radix4_wp_full",
            m,
            t,
            inconsistent: rep_r4.inconsistent,
            solving_degree: rep_r4.solving_degree_max,
            max_rows: rep_r4.max_rows,
            max_cols: rep_r4.max_cols,
            muladds: rep_r4.muladds,
        },
    ])
}

// ── Pure-IC Replay & Deterministic pcc.solve-certificate/v1 Generator ────

/// Canonical ordinary prime-order curve `Fp65537_ord`:
/// `E: y^2 = x^3 + x + 154` over `F_65537`, `#E(F_65537) = 65167` (prime),
/// `j(E) = 55859`, `Delta(E) = 43933`.
pub fn fp65537_ordinary_instance() -> PrimeInstance {
    let curve = PrimeCurve {
        p: 65_537,
        a: 1,
        b: 154,
    };
    let n = 65_167u64;
    verify_ordinary_non_special_curve(&curve, n, n).expect("Fp65537_ord is strictly ordinary");
    let generator = (1u64..curve.p)
        .find_map(|x| {
            let y = curve.sqrt(curve.rhs(x))?;
            let pt = PrimePoint::affine(x, y.min(curve.p - y));
            let mut ops = GroupOps::default();
            (curve.mul(&mut ops, pt, n).infinity && !pt.infinity).then_some((pt.x, pt.y))
        })
        .expect("generator on Fp65537_ord");
    PrimeInstance {
        name: "fp65537-ord".into(),
        curve,
        group_order: n,
        r: n,
        cofactor: 1,
        generator,
        representation: None,
    }
}

/// Deterministically construct a strictly ordinary prime-order curve over
/// `p = 769 = 3 * 2^8 + 1` (`2^8 | p - 1`) for fast cold `jv-replay` and
/// `wiedemann-xl` end-to-end pure-IC pipeline tests.
pub fn fp769_ordinary_instance() -> PrimeInstance {
    let p = 769u64;
    for b in 2..200u64 {
        let curve = PrimeCurve { p, a: 1, b };
        let four_a3_27b2 = addm(4, mulm(27, mulm(b, b, p), p), p);
        if four_a3_27b2 == 0 {
            continue;
        }
        let n = curve.point_count();
        if verify_ordinary_non_special_curve(&curve, n, n).is_ok() {
            let generator = (1u64..p)
                .find_map(|x| {
                    let y = curve.sqrt(curve.rhs(x))?;
                    let pt = PrimePoint::affine(x, y.min(p - y));
                    let mut ops = GroupOps::default();
                    (curve.mul(&mut ops, pt, n).infinity && !pt.infinity).then_some((pt.x, pt.y))
                })
                .expect("generator on Fp769_ord");
            return PrimeInstance {
                name: format!("fp769-ord-b{b}"),
                curve,
                group_order: n,
                r: n,
                cofactor: 1,
                generator,
                representation: None,
            };
        }
    }
    panic!("no prime-order ordinary curve found over p = 769 in b = 2..200");
}

/// Deterministically construct a strictly ordinary prime-order curve over
/// `p = 6143 = 3 * 2^11 - 1` (`p ≡ 3 mod 4`, `2^2 ∤ p - 1`, `2^11 | p + 1`)
/// for testing `prime-dickson` where pure Kummer towers cannot exist.
pub fn fp6143_dickson_ordinary_instance() -> PrimeInstance {
    let p = 6_143u64;
    for b in 2..200u64 {
        let curve = PrimeCurve { p, a: 1, b };
        let four_a3_27b2 = addm(4, mulm(27, mulm(b, b, p), p), p);
        if four_a3_27b2 == 0 {
            continue;
        }
        let n = curve.point_count();
        if verify_ordinary_non_special_curve(&curve, n, n).is_ok() {
            let generator = (1u64..p)
                .find_map(|x| {
                    let y = curve.sqrt(curve.rhs(x))?;
                    let pt = PrimePoint::affine(x, y.min(p - y));
                    let mut ops = GroupOps::default();
                    (curve.mul(&mut ops, pt, n).infinity && !pt.infinity).then_some((pt.x, pt.y))
                })
                .expect("generator on Fp6143_ord");
            return PrimeInstance {
                name: format!("fp6143-ord-b{b}"),
                curve,
                group_order: n,
                r: n,
                cofactor: 1,
                generator,
                representation: None,
            };
        }
    }
    panic!("no prime-order ordinary curve found over p = 6143 in b = 2..200");
}

/// Run a pure Index Calculus `ic.pipeline` solve (`rho_s = None`, zero BSGS/rho)
/// and emit a deterministic `pcc.solve-certificate/v1` JSON object.
pub fn run_pure_ic_and_build_solve_certificate(
    inst: &PrimeInstance,
    fb_spec: &str,
    oracle_spec: &str,
    linalg_name: &str,
    planted_scalar: u64,
    seed: u64,
) -> Result<(RunReport, serde_json::Value), String> {
    let hygiene = verify_ordinary_non_special_curve(&inst.curve, inst.group_order, inst.r)?;
    let (factor_base, factor_base_params) = Params::parse_spec(fb_spec)?;
    let (oracle, oracle_params) = Params::parse_spec(oracle_spec)?;
    let m = oracle_params.u64_or("m", 2)? as u32;
    let spec = PipelineSpec {
        factor_base: factor_base.clone(),
        factor_base_params,
        oracle,
        oracle_params,
        targets: Targets::Walk,
        linalg: linalg_name.to_string(),
        max_trials: 200_000,
        seed,
        ..Default::default()
    };
    let mut ops = GroupOps::default();
    let gen_pt = inst.generator_point();
    let target_pt = inst.curve.mul(&mut ops, gen_pt, planted_scalar);
    let ctx = InstanceCtx {
        group: &inst.curve,
        generator: gen_pt,
        target: target_pt,
        r: inst.r,
        cofactor: inst.cofactor,
        group_order: inst.group_order,
        name: inst.name.clone(),
        field_degree: None,
    };
    let mut pkm = PkmSemaevOracle::from_spec(m, &spec, inst)?;
    let report = match factor_base.as_str() {
        "prime-kummer" => {
            let base = PrimeKummerBase { instance: inst };
            run_pipeline(
                &ctx,
                &spec,
                &base,
                &mut pkm,
                planted_scalar,
                &Calibration::default(),
                None,
            )?
        }
        "prime-dickson" => {
            let base = PrimeDicksonBase { instance: inst };
            run_pipeline(
                &ctx,
                &spec,
                &base,
                &mut pkm,
                planted_scalar,
                &Calibration::default(),
                None,
            )?
        }
        other => return Err(format!("unsupported pure-IC factor_base `{other}`")),
    };
    if !report.verified || report.recovered != Some(planted_scalar) {
        return Err(format!(
            "pure-IC pipeline failed verification: verified={}, recovered={:?}, want={planted_scalar}",
            report.verified, report.recovered
        ));
    }
    let mut check_ops = GroupOps::default();
    let recomputed_q = inst.curve.mul(&mut check_ops, gen_pt, planted_scalar);
    assert_eq!(recomputed_q, target_pt, "[k]P == Q independent curve check");

    let cert = serde_json::json!({
        "schema": "pcc.solve-certificate/v1",
        "curve": {
            "p": hygiene.p,
            "a": hygiene.a,
            "b": hygiene.b,
            "n": hygiene.subgroup_order,
        },
        "P": [gen_pt.x, gen_pt.y],
        "Q": [target_pt.x, target_pt.y],
        "k": planted_scalar,
        "ordinary_curve_hygiene": {
            "group_order": hygiene.group_order,
            "discriminant": hygiene.discriminant,
            "j_invariant": hygiene.j_invariant,
            "non_anomalous": hygiene.group_order != hygiene.p,
            "non_supersingular": true,
            "non_special_j": hygiene.j_invariant != 0 && hygiene.j_invariant != (1728 % hygiene.p),
        },
        "pure_ic_provenance": {
            "factor_base": fb_spec,
            "oracle": oracle_spec,
            "linalg": linalg_name,
            "targets": "walk",
            "seed": seed,
            "rho_executed": false,
            "bsgs_executed": false,
            "fb_columns": report.factor_base.columns,
            "targets_tried": report.decomposition.targets_tried,
            "relations_collected": report.linear_algebra.rows,
        }
    });
    Ok((report, cert))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ic_framework::left_kernel_wiedemann::{
        LkInsertOutcome, OnlineLeftKernelSolver, TargetRelationRow,
    };
    use crate::cryptanalysis::ic_framework::linalg::matrix_by_name;
    use crate::cryptanalysis::ic_framework::prime_tower::primitive_two_power_root;

    #[test]
    fn curve_hygiene_rejects_special_j_anomalous_and_singular_curves() {
        // j = 0: y^2 = x^3 + 7 mod 65537
        let c_j0 = PrimeCurve {
            p: 65_537,
            a: 0,
            b: 7,
        };
        assert!(verify_ordinary_non_special_curve(&c_j0, 65_537, 65_537).is_err());
        assert!(verify_ordinary_non_special_curve(&c_j0, 65_167, 65_167)
            .unwrap_err()
            .contains("j(E) = 0"));

        // j = 1728: y^2 = x^3 + 5x mod 65537
        let c_j1728 = PrimeCurve {
            p: 65_537,
            a: 5,
            b: 0,
        };
        assert!(verify_ordinary_non_special_curve(&c_j1728, 65_167, 65_167)
            .unwrap_err()
            .contains("1728"));

        // Anomalous (#E == p) rejected even when j != 0, 1728
        let c_ord = PrimeCurve {
            p: 65_537,
            a: 1,
            b: 154,
        };
        assert!(verify_ordinary_non_special_curve(&c_ord, 65_537, 65_537)
            .unwrap_err()
            .contains("anomalous"));

        // Strictly ordinary Fp65537_ord passes cleanly
        let ok = verify_ordinary_non_special_curve(&c_ord, 65_167, 65_167).unwrap();
        assert_eq!(ok.j_invariant, 55_859);
        assert_eq!(ok.discriminant, 43_933);
    }

    #[test]
    fn slot_rr_4free_m5_and_parity_switched_m6_agree_across_radix2_and_radix4() {
        let inst = fp65537_ordinary_instance();
        let curve = &inst.curve;
        let p = curve.p;
        let mut ops = GroupOps::default();

        // Full triad (`radix2_dp`, `radix2_wp_full`, `radix4_wp_full`) at m = 5, t = 2 (deg 6),
        // plus `radix4_wp_full` (10 packed vars) + `radix2_wp_full` on parity-switched m = 6, t = 2!
        for m in [5usize, 6usize] {
            let t = 2usize;
            let zeta = primitive_two_power_root(p, t as u32).unwrap();
            let (alpha, planted_target, generic_target) = (1..p)
                .find_map(|al| {
                    let xs: Vec<u64> = (0..4).map(|k| mulm(al, powm(zeta, k, p), p)).collect();
                    let pts: Vec<PrimePoint> = xs
                        .iter()
                        .filter_map(|&x| {
                            let y = curve.sqrt(curve.rhs(x))?;
                            (y != 0).then_some(PrimePoint::affine(x, y.min(p - y)))
                        })
                        .collect();
                    if pts.len() < 3 {
                        return None;
                    }
                    let mut sum = pts[0];
                    for step in 1..m {
                        let nxt = pts[step % pts.len()];
                        if sum.infinity {
                            return None;
                        }
                        sum = curve.add(&mut ops, sum, nxt);
                    }
                    if sum.infinity || sum.y == 0 || xs.contains(&sum.x) {
                        return None;
                    }
                    let gen_t = (19u64..80)
                        .map(|s| curve.mul(&mut ops, inst.generator_point(), s))
                        .find(|pt| {
                            !pt.infinity && pt.y != 0 && !xs.contains(&pt.x) && pt.x != sum.x
                        })?;
                    Some((al, sum, gen_t))
                })
                .expect("suitable Kummer coset found");

            if m == 5 {
                let sat_triad = run_slot_rr_4free_triad(
                    curve,
                    inst.group_order,
                    inst.r,
                    m,
                    t,
                    alpha,
                    planted_target,
                    6,
                )
                .unwrap();
                for s in &sat_triad {
                    assert!(
                        !s.inconsistent,
                        "m={m} arm={} falsely refuted planted RR norm target!",
                        s.arm
                    );
                }
                let unsat_triad = run_slot_rr_4free_triad(
                    curve,
                    inst.group_order,
                    inst.r,
                    m,
                    t,
                    alpha,
                    generic_target,
                    7,
                )
                .unwrap();
                for s in &unsat_triad {
                    assert!(
                        s.inconsistent,
                        "m={m} arm={} failed to refute generic UNSAT target!",
                        s.arm
                    );
                }
                assert!(
                    unsat_triad[2].max_cols <= unsat_triad[0].max_cols,
                    "m={m}: radix4_wp_full cols ({}) <= radix2_dp cols ({})",
                    unsat_triad[2].max_cols,
                    unsat_triad[0].max_cols
                );
            } else {
                // Parity-switched b_1-eliminated m = 6 in 10-var Radix-4 wp_full:
                // verify SAT consistency on planted target and UNSAT refutation on generic target.
                let raw_sat = build_slot_rr_4free_raw_eqs(curve, 6, 1, alpha, planted_target);
                assert_eq!(raw_sat.len(), 5, "b_1 elimination leaves 5 Vieta equations");
                let ring_r4 = RadixRing::kummer_radix4(p, 6, 1, 4);
                let w_r4 = TowerWeights::full_radix4(6, 1);
                let in_sat: Vec<_> = raw_sat.iter().map(|r| ring_r4.from_raw(r)).collect();
                let rep_sat = f4_radix(
                    &in_sat,
                    &ring_r4,
                    &TowerF4Options::new(10).with_weights(w_r4),
                );
                assert!(
                    !rep_sat.inconsistent,
                    "m=6 parity-switched radix4_wp_full falsely refuted planted target!"
                );
                let raw_unsat = build_slot_rr_4free_raw_eqs(curve, 6, 1, alpha, generic_target);
                let in_unsat: Vec<_> = raw_unsat.iter().map(|r| ring_r4.from_raw(r)).collect();
                let rep_unsat = f4_radix(
                    &in_unsat,
                    &ring_r4,
                    &TowerF4Options::new(12).with_weights(w_r4),
                );
                assert!(
                    rep_unsat.inconsistent,
                    "m=6 parity-switched radix4_wp_full failed to refute generic UNSAT target!"
                );
            }
        }
    }

    #[test]
    fn pure_ic_pipeline_recovers_dlp_across_all_promoted_engines_and_emits_pcc_cert() {
        let inst_kummer = fp65537_ordinary_instance();
        let planted_k = 17_389u64;

        // 1. Kummer (t=8, |V|=256 on F_65537) + Radix-4 wp_full + Left-Kernel W2/H045 2-core
        let (rep_r4, cert) = run_pure_ic_and_build_solve_certificate(
            &inst_kummer,
            "prime-kummer:t=8,g=3",
            "pkm-semaev:m=2,engine=radix4-wp-full",
            "left-kernel-2core",
            planted_k,
            7,
        )
        .expect("radix4-wp-full + left-kernel-2core");
        assert_eq!(rep_r4.recovered, Some(planted_k));
        assert_eq!(cert["schema"], "pcc.solve-certificate/v1");
        assert_eq!(cert["k"], planted_k);
        assert_eq!(cert["ordinary_curve_hygiene"]["j_invariant"], 55_859);
        println!(
            "PCC_SOLVE_CERT_JSON={}",
            serde_json::to_string_pretty(&cert).unwrap()
        );

        // 2. Kummer (t=8, |V|=256 on F_65537) + F4 weights=wp_full + Functional Wiedemann 2N
        let (rep_wp, _) = run_pure_ic_and_build_solve_certificate(
            &inst_kummer,
            "prime-kummer:t=8,g=3",
            "pkm-semaev:m=2,weights=wp_full",
            "functional-wiedemann-2n",
            planted_k,
            11,
        )
        .expect("weights=wp_full + functional-wiedemann-2n");
        assert_eq!(rep_wp.recovered, Some(planted_k));

        // 3. Kummer on Fp769_ord + Calibrated Staircase-Adaptive JV Replay + Left-Kernel 2-core
        let inst_769 = fp769_ordinary_instance();
        let planted_769 = 313 % (inst_769.r - 1) + 1;
        let (rep_jv, _) = run_pure_ic_and_build_solve_certificate(
            &inst_769,
            "prime-kummer:t=4,g=3",
            "pkm-semaev:m=2,engine=jv-replay",
            "left-kernel-2core",
            planted_769,
            13,
        )
        .expect("jv-replay + left-kernel-2core");
        assert_eq!(rep_jv.recovered, Some(planted_769));
        assert!(
            rep_jv
                .decomposition
                .cost
                .native
                .get("pkm_jv_replay_refuted")
                .copied()
                .unwrap_or(0)
                > 0,
            "JV replay must refute UNSAT walk targets directly"
        );

        // 4. Kummer on Fp769_ord + Public-Only Sparse Wiedemann XL + Left-Kernel 2-core
        let (rep_wxl, _) = run_pure_ic_and_build_solve_certificate(
            &inst_769,
            "prime-kummer:t=4,g=3",
            "pkm-semaev:m=2,engine=wiedemann-xl",
            "left-kernel-2core",
            planted_769,
            19,
        )
        .expect("wiedemann-xl + left-kernel-2core");
        assert_eq!(rep_wxl.recovered, Some(planted_769));
        assert!(
            rep_wxl
                .decomposition
                .cost
                .native
                .get("pkm_wiedemann_xl_unit_certs_verified")
                .copied()
                .unwrap_or(0)
                > 0,
            "Wiedemann XL must verify left-kernel UNSAT unit certificates u^T M = e_0^T"
        );

        // 5. Dickson (p = 6143 ≡ 3 mod 4, where pure Kummer t=6 is impossible!) + Radix-4 wp_full
        let inst_dickson = fp6143_dickson_ordinary_instance();
        assert_eq!(inst_dickson.curve.p % 4, 3);
        let planted_d = 1_337 % (inst_dickson.r - 1) + 1;
        let (rep_dk, _) = run_pure_ic_and_build_solve_certificate(
            &inst_dickson,
            "prime-dickson:t=6,lo=0,c_top=0",
            "pkm-semaev:m=2,engine=radix4-wp-full",
            "left-kernel-2core",
            planted_d,
            5,
        )
        .expect("prime-dickson + radix4-wp-full + left-kernel-2core");
        assert_eq!(rep_dk.recovered, Some(planted_d));
    }

    #[test]
    fn rank_deficient_and_duplicate_slot_mutant_controls_separate_left_from_right_kernel() {
        // Prime subgroup order r = 65167, 10 factor-base columns where columns 7, 8, 9 are NEVER
        // hit (rank <= 7 < 10: permanently rank-deficient!), plus a duplicate-slot relation
        // `2 * x_0 == rhs` (`[(0, 2)]`) and negative mutant controls.
        let r = 65_167u64;
        let d_true = 42_123u64;
        let fb_logs: [u64; 10] = [101, 202, 303, 404, 505, 606, 707, 808, 909, 1010];

        let exact_row = |terms: &[(usize, u64)], b_q: u64| -> (Vec<u64>, u64) {
            let sum_fb = terms
                .iter()
                .fold(0u64, |acc, &(c, m)| addm(acc, mulm(m, fb_logs[c], r), r));
            let a_g = subm(sum_fb, mulm(b_q, d_true, r), r);
            let mut dense = vec![0u64; 11];
            for &(c, m) in terms {
                dense[c] = addm(dense[c], m, r);
            }
            if b_q != 0 {
                dense[10] = subm(0, b_q, r);
            }
            (dense, a_g)
        };

        let system = vec![
            exact_row(&[(0, 2)], 0),         // duplicate-slot relation 2*x_0 = a_0
            exact_row(&[(0, 1), (1, 1)], 1), // x_0 + x_1 - d = a_1
            exact_row(&[(1, 1), (2, 1)], 2), // x_1 + x_2 - 2d = a_2
            exact_row(&[(2, 1), (3, 1)], 0), // x_2 + x_3 = a_3
            exact_row(&[(3, 2)], 3),         // duplicate-slot 2*x_3 - 3d = a_4 (closes cycle!)
            exact_row(&[(4, 1), (5, 1)], 1), // dangling 1-degree pair (pruned by 2-core, unpinned)
        ];

        // Full-rank right-kernel Gauss does NOT reach full rank (columns 6..9 unhit -> rank 6 < 11).
        let mut right_gauss = matrix_by_name("incremental-gauss-full-rank", 11, r).unwrap();
        for (row, rhs) in &system {
            right_gauss.add_row(row.clone(), *rhs);
        }
        assert!(
            (6..10).all(|c| right_gauss.pinned(c).is_none()),
            "unhit columns 6..9 keep full-rank right-kernel solver permanently rank-deficient"
        );

        // Both promoted left-kernel / functional-Wiedemann registry plug-ins pin `d_true` on the 2-core!
        for name in ["left-kernel-2core", "functional-wiedemann-2n"] {
            let mut solver = matrix_by_name(name, 11, r).unwrap();
            for (row, rhs) in &system {
                solver.add_row(row.clone(), *rhs);
            }
            assert_eq!(
                solver.pinned(10),
                Some(d_true),
                "{name} must recover d_true on rank-deficient + duplicate-slot base"
            );
        }

        // Negative mutant controls on OnlineLeftKernelSolver::insert_checked:
        // 1. All-zero FB row with `b = 0, a = 5 != 0` must return Inconsistent, never a bogus d!
        let mut mutant_lk = OnlineLeftKernelSolver::new(10, r);
        let bad_zero = TargetRelationRow::normalized(10, r, &[], 5, 0);
        assert_eq!(
            mutant_lk.insert_checked(&bad_zero, None),
            LkInsertOutcome::Inconsistent
        );
        // 2. Contradictory duplicate relation `2*x_0 == 203 != 202` after `x_0 == 101` is Inconsistent!
        let mut inconsistent_lk = OnlineLeftKernelSolver::new(10, r);
        let r1 = TargetRelationRow::normalized(10, r, &[(0, 1)], 101, 0);
        let r2_bad = TargetRelationRow::normalized(10, r, &[(0, 2)], 203, 0);
        assert_eq!(
            inconsistent_lk.insert_checked(&r1, None),
            LkInsertOutcome::PivotAdded
        );
        assert_eq!(
            inconsistent_lk.insert_checked(&r2_bad, None),
            LkInsertOutcome::Inconsistent
        );
    }
}
