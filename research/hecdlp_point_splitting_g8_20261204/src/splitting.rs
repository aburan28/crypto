//! Lead G8-L1: Genus-8 point-splitting oracles over `Jac(C_8)(F_p)`:
//! - `NaiveB1`: `x^p mod u` + equal-degree Cantor-Zassenhaus (`1/40,320` at `g=8`)
//! - `PelletB1` (`Baseline-IC`): Pellet-Stickelberger discriminant parity prefilter + `B=1`
//! - `Quad1Lp`: Frobenius `gcd(x^p - x, u)` keeping `(1^8)` + `(1^6, 2)` (`29x` yield)
//! - `Quad2Lp`: Frobenius composition `h_1(h_1(x)) mod q_rem` keeping `(1^4, 2, 2)` (`239x` yield)
//! - `FullB2`: Enge-Gaudry `B=2` keeping all `(1^{8-2k}, 2^k)` involutions (`764x` yield)

use crate::bigint::Prng;
use crate::curve::{Curve8, Div8};
use crate::field::{Fp, OpCounter, Poly};

/// Canonical non-Weierstrass degree-1 place `[(x, y_canon) - inf]` (`1 <= y_canon <= (p-1)/2`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Deg1Place {
    pub x: u64,
    pub y_canon: u64,
}

/// Canonical non-Weierstrass irreducible degree-2 place `[x^2 + q1*x + q0, v1*x + v0]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct QuadPlace {
    pub q0: u64,
    pub q1: u64,
    pub v0_canon: u64,
    pub v1_canon: u64,
}

/// Factor base of all canonical non-Weierstrass degree-1 places on `C_8(F_p)`,
/// with `O(1)` lookup by `x`-coordinate.
#[derive(Clone, Debug)]
pub struct FactorBase1 {
    pub p: u64,
    pub places: Vec<Deg1Place>,
    /// Maps `x in 0..p` to `Some(idx)` in `places`, or `None` if `f(x)` is 0 or non-square.
    pub by_x: Vec<Option<usize>>,
    /// Maps `x in 0..p` to `true` when `f(x) == 0` (rational Weierstrass point, 2-torsion).
    pub is_weierstrass_x: Vec<bool>,
}

impl FactorBase1 {
    pub fn build(curve: &Curve8) -> Self {
        let p = curve.p();
        let mut places = Vec::new();
        let mut by_x = vec![None; p as usize];
        let mut is_weierstrass_x = vec![false; p as usize];
        for x in 0..p {
            let rhs = curve.k.poly_eval(&curve.f, x);
            if rhs == 0 {
                is_weierstrass_x[x as usize] = true;
                continue;
            }
            if let Some(s) = curve.k.sqrt(rhs) {
                let y_canon = s.min(p - s);
                let idx = places.len();
                places.push(Deg1Place { x, y_canon });
                by_x[x as usize] = Some(idx);
            }
        }
        Self {
            p,
            places,
            by_x,
            is_weierstrass_x,
        }
    }

    /// Resolve affine point `(x, y)` to `(fb_index, sign in {-1, +1})`, or `None` if Weierstrass (`y=0`).
    #[inline]
    pub fn resolve_point(&self, x: u64, y: u64) -> Result<Option<(usize, i8)>, &'static str> {
        if y == 0 {
            if self.is_weierstrass_x[x as usize] {
                return Ok(None);
            }
            return Err("point with y=0 is not a Weierstrass root");
        }
        let idx = self.by_x[x as usize].ok_or("x-coordinate not in degree-1 factor base")?;
        let y_c = self.places[idx].y_canon;
        if y == y_c {
            Ok(Some((idx, 1)))
        } else if y + y_c == self.p {
            Ok(Some((idx, -1)))
        } else {
            Err("y-coordinate mismatch on factor-base point")
        }
    }
}

/// Canonicalize an irreducible quadratic divisor `[x^2 + q1*x + q0, v1*x + v0]`.
/// Verifies `disc(Q_2) = q1^2 - 4*q0` is a quadratic non-residue mod `p` (`deg Q_2 = 2`,
/// zero `F_p` roots). Returns `Ok(None)` if `v0 == 0 && v1 == 0` (`2`-torsion Weierstrass pair).
pub fn canonicalize_quad_place(
    k: &Fp,
    q0: u64,
    q1: u64,
    v0: u64,
    v1: u64,
) -> Result<Option<(QuadPlace, i8)>, &'static str> {
    let p = k.p;
    let q1_sq = k.sqr(q1);
    let four_q0 = k.mul(4 % p, q0);
    let disc = k.sub(q1_sq, four_q0);
    if k.legendre(disc) != -1 {
        return Err("quadratic factor Q_2(x) is not irreducible over F_p");
    }
    if v0 == 0 && v1 == 0 {
        return Ok(None);
    }
    let half = (p - 1) / 2;
    let flip = if v1 != 0 { v1 > half } else { v0 > half };
    if !flip {
        Ok(Some((
            QuadPlace {
                q0,
                q1,
                v0_canon: v0,
                v1_canon: v1,
            },
            1,
        )))
    } else {
        Ok(Some((
            QuadPlace {
                q0,
                q1,
                v0_canon: k.neg(v0),
                v1_canon: k.neg(v1),
            },
            -1,
        )))
    }
}

/// Point-splitting strategy on reduced divisors `[u(x), v(x)]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    NaiveB1,
    PelletB1,
    Quad1Lp,
    Quad2Lp,
    FullB2,
}

/// Exact signed decomposition `[u(x), v(x)] = sum_i c_i P_i + sum_j e_j Q_j` (modulo 2-torsion).
#[derive(Clone, Debug, Default)]
pub struct SplitDecomposition {
    pub deg1_terms: Vec<(usize, i32)>,
    pub quad_terms: Vec<(QuadPlace, i32)>,
}

impl SplitDecomposition {
    pub fn accumulate_deg1(&mut self, idx: usize, delta: i32) {
        if delta == 0 {
            return;
        }
        for entry in &mut self.deg1_terms {
            if entry.0 == idx {
                entry.1 += delta;
                return;
            }
        }
        self.deg1_terms.push((idx, delta));
    }

    pub fn accumulate_quad(&mut self, qp: QuadPlace, delta: i32) {
        if delta == 0 {
            return;
        }
        for entry in &mut self.quad_terms {
            if entry.0 == qp {
                entry.1 += delta;
                return;
            }
        }
        self.quad_terms.push((qp, delta));
    }

    pub fn compact(&mut self) {
        self.deg1_terms.retain(|&(_, c)| c != 0);
        self.deg1_terms.sort_unstable_by_key(|&(idx, _)| idx);
        self.quad_terms.retain(|&(_, c)| c != 0);
        self.quad_terms.sort_unstable_by_key(|a| a.0);
    }
}

/// Extract all distinct `F_p`-roots of a monic squarefree product of linear factors `g(x)`.
pub fn extract_linear_roots(k: &Fp, g: &Poly, rng: &mut Prng, out: &mut Vec<u64>) {
    let d = g.deg();
    if d == 0 {
        return;
    }
    if d == 1 {
        let root = k.neg(g.c[0]);
        out.push(root);
        return;
    }
    if d == 2 {
        // Direct quadratic formula `(-b +- sqrt(b^2 - 4c)) / 2` (zero random CZ loops!)
        let b = g.c[1];
        let c = g.c[0];
        let disc = k.sub(k.sqr(b), k.mul(4 % k.p, c));
        let s = k
            .sqrt(disc)
            .expect("product of two linear factors has square discriminant");
        let inv2 = k.inv(2 % k.p);
        let neg_b = k.neg(b);
        let r1 = k.mul(k.add(neg_b, s), inv2);
        let r2 = k.mul(k.sub(neg_b, s), inv2);
        out.push(r1);
        if r2 != r1 {
            out.push(r2);
        }
        return;
    }

    // Equal-degree Cantor-Zassenhaus for degree >= 3
    let exp = (k.p - 1) / 2;
    loop {
        let shift = rng.next_u64() % k.p;
        let mut base = Poly::ZERO;
        base.c[0] = shift;
        base.c[1] = 1;
        base.n = 2;
        let pow_v = k.poly_pow_mod(&base, exp, g);
        let cand = k.poly_sub(&pow_v, &Poly::constant(1));
        let factor = k.poly_gcd(&cand, g);
        let fd = factor.deg();
        if fd > 0 && fd < d {
            let (other, rem) = k.poly_divrem(g, &factor);
            debug_assert!(rem.is_zero());
            extract_linear_roots(k, &factor, rng, out);
            extract_linear_roots(k, &other, rng, out);
            return;
        }
    }
}

/// Factor a monic squarefree polynomial `q_prod(x)` that is a product of `m >= 1`
/// distinct irreducible quadratics over `F_p`, given `r1(x) = x^p mod q_prod(x)`.
/// Uses the Frobenius norm identity `a(x)^{(p^2 - 1)/2} = (a(x) * a(r1(x)))^{(p - 1)/2}`
/// to avoid computing `(p^2 - 1)/2`-powers directly!
pub fn extract_irreducible_quadratics(
    k: &Fp,
    q_prod: &Poly,
    r1_x_pow_p: &Poly,
    rng: &mut Prng,
    out: &mut Vec<(u64, u64)>,
) {
    let d = q_prod.deg();
    if d == 0 {
        return;
    }
    debug_assert_eq!(d % 2, 0);
    if d == 2 {
        out.push((q_prod.c[0], q_prod.c[1]));
        return;
    }
    let r1_local = k.poly_rem(r1_x_pow_p, q_prod);
    let exp = (k.p - 1) / 2;
    loop {
        let mut a = Poly::ZERO;
        a.n = d;
        for slot in a.c.iter_mut().take(d) {
            *slot = rng.next_u64() % k.p;
        }
        a.trim();
        if a.n <= 1 {
            continue;
        }
        // a(x)^p mod q_prod == a(r1_local(x)) mod q_prod
        let a_pow_p = k.poly_compose_mod(&a, &r1_local, q_prod);
        let norm_a = k.poly_rem(&k.poly_mul(&a, &a_pow_p), q_prod);
        let legendre_poly = k.poly_pow_mod(&norm_a, exp, q_prod);
        let cand = k.poly_sub(&legendre_poly, &Poly::constant(1));
        let factor = k.poly_gcd(&cand, q_prod);
        let fd = factor.deg();
        if fd > 0 && fd < d {
            debug_assert_eq!(fd % 2, 0);
            let (other, rem) = k.poly_divrem(q_prod, &factor);
            debug_assert!(rem.is_zero());
            extract_irreducible_quadratics(k, &factor, &r1_local, rng, out);
            extract_irreducible_quadratics(k, &other, &r1_local, rng, out);
            return;
        }
    }
}

/// Attempt to split a reduced divisor `div = [u(x), v(x)]` under `mode`.
/// Charges all prefilter, Frobenius, composition, GCD, and root-extraction field ops
/// directly to `curve.k`.
pub fn try_split_divisor(
    curve: &Curve8,
    fb: &FactorBase1,
    div: &Div8,
    mode: SplitMode,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    if div.is_identity() {
        return Some(SplitDecomposition::default());
    }
    let k = &curve.k;
    let (u, v) = curve.unpack(div);
    split_polynomial_pair(k, fb, &u, &v, mode, rng)
}

/// Core polynomial-pair splitter for `(u(x), v(x))` satisfying `u | (f - v^2)`
/// (works for both degree-`<=8` Mumford divisors AND degree-`<=9` sieve residuals!).
pub fn split_polynomial_pair(
    k: &Fp,
    fb: &FactorBase1,
    u: &Poly,
    v: &Poly,
    mode: SplitMode,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    let d = u.deg();
    if d == 0 {
        return Some(SplitDecomposition::default());
    }
    if d == 1 {
        let root = k.neg(u.c[0]);
        let y = k.poly_eval(v, root);
        let mut dec = SplitDecomposition::default();
        if let Some((idx, sign)) = fb.resolve_point(root, y).ok()? {
            dec.accumulate_deg1(idx, i32::from(sign));
        }
        dec.compact();
        return Some(dec);
    }

    match mode {
        SplitMode::PelletB1 => {
            // Pellet-Stickelberger parity prefilter: squarefree completely-split `u`
            // has `k = d` factors, so `chi_2(disc(u)) = (-1)^{d - d} = +1`.
            let chi = k.pellet_disc_legendre(u);
            if chi != 1 {
                return None;
            }
            let h1 = k.poly_pow_x_mod(k.p, u);
            if h1 != Poly::x_poly() {
                return None;
            }
            let mut roots = Vec::with_capacity(d);
            extract_linear_roots(k, u, rng, &mut roots);
            let mut dec = SplitDecomposition::default();
            for r in roots {
                let y = k.poly_eval(v, r);
                if let Some((idx, sign)) = fb.resolve_point(r, y).ok()? {
                    dec.accumulate_deg1(idx, i32::from(sign));
                }
            }
            dec.compact();
            Some(dec)
        }
        SplitMode::NaiveB1 => {
            let h1 = k.poly_pow_x_mod(k.p, u);
            let g1 = k.poly_gcd(&k.poly_sub(&h1, &Poly::x_poly()), u);
            if g1.deg() == d {
                let mut roots = Vec::with_capacity(d);
                extract_linear_roots(k, &g1, rng, &mut roots);
                let mut dec = SplitDecomposition::default();
                for r in roots {
                    let y = k.poly_eval(v, r);
                    if let Some((idx, sign)) = fb.resolve_point(r, y).ok()? {
                        dec.accumulate_deg1(idx, i32::from(sign));
                    }
                }
                dec.compact();
                return Some(dec);
            }
            // Also check if `u` splits completely with repeated linear roots!
            if g1.deg() == 0 {
                return None;
            }
            let mut roots = Vec::with_capacity(g1.deg());
            extract_linear_roots(k, &g1, rng, &mut roots);
            let mut u_rem = *u;
            let mut dec = SplitDecomposition::default();
            for r in roots {
                let lin = Poly::monic_linear(k.p, r);
                let mut mult = 0i32;
                while u_rem.deg() > 0 && k.poly_eval(&u_rem, r) == 0 {
                    u_rem = k.poly_divrem(&u_rem, &lin).0;
                    mult += 1;
                }
                let y = k.poly_eval(v, r);
                if let Some((idx, sign)) = fb.resolve_point(r, y).ok()? {
                    dec.accumulate_deg1(idx, mult * i32::from(sign));
                }
            }
            if u_rem.deg() != 0 {
                return None;
            }
            dec.compact();
            Some(dec)
        }
        SplitMode::Quad1Lp | SplitMode::Quad2Lp | SplitMode::FullB2 => {
            let h1 = k.poly_pow_x_mod(k.p, u);
            let g1 = k.poly_gcd(&k.poly_sub(&h1, &Poly::x_poly()), u);

            let max_quads = match mode {
                SplitMode::Quad1Lp => 1usize,
                SplitMode::Quad2Lp => 2usize,
                SplitMode::FullB2 => d / 2,
                _ => unreachable!(),
            };
            // Quick lower bound on non-linear degree before root extraction:
            // if u is squarefree, non-linear degree is `d - deg(g1)`. Even with repeated
            // linear roots, `deg(u_rem) <= d - deg(g1)`, so only reject early if `g1.deg() == 0`
            // and `d > 2 * max_quads`!
            if g1.deg() == 0 && d > 2 * max_quads {
                return None;
            }
            // Fast squarefree degree gate: if `d - g1.deg() > 2 * max_quads` and `gcd(u, u') == 1`, reject!
            if d - g1.deg() > 2 * max_quads {
                let du = k.poly_deriv(u);
                if k.poly_gcd(u, &du).deg() == 0 {
                    return None;
                }
            }

            let mut roots = Vec::with_capacity(g1.deg());
            extract_linear_roots(k, &g1, rng, &mut roots);

            let mut u_rem = *u;
            let mut dec = SplitDecomposition::default();
            for r in roots {
                let lin = Poly::monic_linear(k.p, r);
                let mut mult = 0i32;
                while u_rem.deg() > 0 && k.poly_eval(&u_rem, r) == 0 {
                    u_rem = k.poly_divrem(&u_rem, &lin).0;
                    mult += 1;
                }
                let y = k.poly_eval(v, r);
                if let Some((idx, sign)) = fb.resolve_point(r, y).ok()? {
                    dec.accumulate_deg1(idx, mult * i32::from(sign));
                }
            }

            let rem_deg = u_rem.deg();
            if rem_deg == 0 {
                dec.compact();
                return Some(dec);
            }
            if !rem_deg.is_multiple_of(2) || (rem_deg / 2) > max_quads {
                return None;
            }

            // Require `u_rem` to be squarefree so all quadratic places are prime of multiplicity 1
            let du_rem = k.poly_deriv(&u_rem);
            if k.poly_gcd(&u_rem, &du_rem).deg() != 0 {
                return None;
            }

            if rem_deg == 2 {
                // `u_rem` has degree 2 and zero F_p roots -> GUARANTEED irreducible quadratic!
                let v_mod_q = k.poly_rem(v, &u_rem);
                let v0 = if v_mod_q.n >= 1 { v_mod_q.c[0] } else { 0 };
                let v1 = if v_mod_q.n >= 2 { v_mod_q.c[1] } else { 0 };
                if let Some((qp, sign)) =
                    canonicalize_quad_place(k, u_rem.c[0], u_rem.c[1], v0, v1).ok()?
                {
                    dec.accumulate_quad(qp, i32::from(sign));
                }
                dec.compact();
                return Some(dec);
            }

            // `rem_deg in {4, 6, 8}`: check `x^{p^2} == x (mod u_rem)` via modular composition!
            let r1 = k.poly_rem(&h1, &u_rem);
            let r2 = k.poly_compose_mod(&r1, &r1, &u_rem);
            if r2 != Poly::x_poly() {
                return None;
            }

            let mut quads = Vec::with_capacity(rem_deg / 2);
            extract_irreducible_quadratics(k, &u_rem, &r1, rng, &mut quads);
            for (q0, q1) in quads {
                let q_poly = Poly::monic_quadratic(q0, q1);
                let v_mod_q = k.poly_rem(v, &q_poly);
                let v0 = if v_mod_q.n >= 1 { v_mod_q.c[0] } else { 0 };
                let v1 = if v_mod_q.n >= 2 { v_mod_q.c[1] } else { 0 };
                if let Some((qp, sign)) = canonicalize_quad_place(k, q0, q1, v0, v1).ok()? {
                    dec.accumulate_quad(qp, i32::from(sign));
                }
            }
            dec.compact();
            Some(dec)
        }
    }
}

/// Summary statistics for the Lead G8-L1 point-splitting microbenchmark.
#[derive(Clone, Debug)]
pub struct SplittingBenchStats {
    pub p: u64,
    pub trials: usize,
    pub pellet_survivors: usize,
    pub splits_b1: usize,
    pub splits_pellet_b1: usize,
    pub splits_quad_1lp: usize,
    pub splits_quad_2lp: usize,
    pub splits_full_b2: usize,
    pub ops_pellet_b1: OpCounter,
    pub ops_naive_b1: OpCounter,
    pub ops_quad_1lp: OpCounter,
    pub ops_quad_2lp: OpCounter,
    pub ops_full_b2: OpCounter,
}

/// Microbenchmark comparing all 5 splitting regimes on `trials` random monic
/// squarefree degree-8 polynomials / Mumford-like pairs over `F_p`.
pub fn benchmark_splitting_yields(curve: &Curve8, trials: usize, seed: u64) -> SplittingBenchStats {
    let fb = FactorBase1::build(curve);
    let p = curve.p();
    let mut rng_gen = Prng::new(seed ^ 0x58_11_77_88);

    // Pre-generate `trials` random reduced degree-8 divisors by Cantor walk steps
    let mut step_table = Vec::with_capacity(16);
    for _ in 0..16 {
        step_table.push(curve.random_divisor_uncounted(&mut rng_gen));
    }
    let mut cur = curve.random_divisor_uncounted(&mut rng_gen);
    let mut samples = Vec::with_capacity(trials);
    let saved = curve.ops();
    for _ in 0..trials {
        let idx = (rng_gen.next_u64() as usize) & 15;
        cur = curve.add(cur, step_table[idx]);
        samples.push(cur);
    }
    curve.reset_ops();
    curve.k.charge(saved);

    let mut pellet_survivors = 0usize;
    for s in &samples {
        if s.deg == 8 {
            let (u, _) = curve.unpack(s);
            let b0 = curve.ops();
            if curve.k.pellet_disc_legendre(&u) == 1 {
                pellet_survivors += 1;
            }
            curve.reset_ops();
            curve.k.charge(b0);
        }
    }

    let run_mode = |mode: SplitMode| -> (usize, OpCounter) {
        let mut rng_m = Prng::new(seed ^ 0xAB_CD_EF_01);
        curve.reset_ops();
        let mut hits = 0usize;
        for d in &samples {
            if try_split_divisor(curve, &fb, d, mode, &mut rng_m).is_some() {
                hits += 1;
            }
        }
        (hits, curve.ops())
    };

    let (splits_pellet_b1, ops_pellet_b1) = run_mode(SplitMode::PelletB1);
    let (splits_b1, ops_naive_b1) = run_mode(SplitMode::NaiveB1);
    let (splits_quad_1lp, ops_quad_1lp) = run_mode(SplitMode::Quad1Lp);
    let (splits_quad_2lp, ops_quad_2lp) = run_mode(SplitMode::Quad2Lp);
    let (splits_full_b2, ops_full_b2) = run_mode(SplitMode::FullB2);
    curve.reset_ops();
    curve.k.charge(saved);

    SplittingBenchStats {
        p,
        trials,
        pellet_survivors,
        splits_b1,
        splits_pellet_b1,
        splits_quad_1lp,
        splits_quad_2lp,
        splits_full_b2,
        ops_pellet_b1,
        ops_naive_b1,
        ops_quad_1lp,
        ops_quad_2lp,
        ops_full_b2,
    }
}
