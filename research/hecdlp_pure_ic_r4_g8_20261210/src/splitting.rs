//! Pure Index-Calculus divisor splitting primitives and frozen Round-1 Pure-IC
//! baselines (`Quad-2LP`, odd-model degree-9 pencil sieve, and pole/collision
//! target splitting). Strictly Pure Index Calculus.

use crate::bigint::Prng;
use crate::curve::{Curve8, Div8};
use crate::field::{Fp, Poly};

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

/// Degree-1 factor base of all canonical non-Weierstrass affine points on `C_8(F_p)`,
/// with `O(1)` lookup by `x`-coordinate.
#[derive(Clone, Debug)]
pub struct FactorBase1 {
    pub p: u64,
    pub places: Vec<Deg1Place>,
    pub by_x: Vec<Option<usize>>,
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

    #[inline]
    pub fn len(&self) -> usize {
        self.places.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.places.is_empty()
    }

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
/// Verifies `disc(Q_2) = q1^2 - 4*q0` is a quadratic non-residue mod `p`.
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    PelletB1,
    Quad1Lp,
    Quad2Lp,
    FullB2,
}

/// Exact signed decomposition `[u(x), v(x)] = sum_i c_i P_i + sum_j e_j Q_j` (mod 2-torsion).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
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

    pub fn negate(&mut self) {
        for entry in &mut self.deg1_terms {
            entry.1 = -entry.1;
        }
        for entry in &mut self.quad_terms {
            entry.1 = -entry.1;
        }
    }

    pub fn add_scaled(&mut self, other: &Self, sign: i32) {
        for &(idx, c) in &other.deg1_terms {
            self.accumulate_deg1(idx, sign * c);
        }
        for &(qp, c) in &other.quad_terms {
            self.accumulate_quad(qp, sign * c);
        }
    }

    pub fn canonicalize(&mut self) {
        self.deg1_terms.retain(|e| e.1 != 0);
        self.quad_terms.retain(|e| e.1 != 0);
        self.deg1_terms.sort_unstable_by_key(|e| e.0);
        self.quad_terms.sort_unstable_by_key(|e| e.0);
    }
}

/// Equal-degree Cantor-Zassenhaus root extraction for a monic squarefree polynomial `g(x)`
/// known to split completely into linear factors over `F_p`.
pub fn extract_linear_roots(k: &Fp, g: &Poly, rng: &mut Prng, out: &mut Vec<u64>) {
    if g.n <= 1 {
        return;
    }
    if g.n == 2 {
        out.push(k.neg(g.c[0]));
        return;
    }
    if g.n == 3 {
        let q1 = g.c[1];
        let q0 = g.c[0];
        let disc = k.sub(k.sqr(q1), k.mul(4 % k.p, q0));
        if let Some(sd) = k.sqrt(disc) {
            let inv2 = (k.p + 1) >> 1;
            let neg_q1 = k.neg(q1);
            let r1 = k.mul(k.add(neg_q1, sd), inv2);
            let r2 = k.mul(k.sub(neg_q1, sd), inv2);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
            return;
        }
    }
    let exp = (k.p - 1) >> 1;
    let mut stack = vec![*g];
    while let Some(cur) = stack.pop() {
        if cur.n <= 1 {
            continue;
        }
        if cur.n == 2 {
            out.push(k.neg(cur.c[0]));
            continue;
        }
        if cur.n == 3 {
            let q1 = cur.c[1];
            let q0 = cur.c[0];
            let disc = k.sub(k.sqr(q1), k.mul(4 % k.p, q0));
            if let Some(sd) = k.sqrt(disc) {
                let inv2 = (k.p + 1) >> 1;
                let neg_q1 = k.neg(q1);
                let r1 = k.mul(k.add(neg_q1, sd), inv2);
                let r2 = k.mul(k.sub(neg_q1, sd), inv2);
                out.push(r1);
                if r2 != r1 {
                    out.push(r2);
                }
                continue;
            }
        }
        let mut split_done = false;
        for _ in 0..64 {
            let a = rng.next_u64() % k.p;
            let lin = Poly::from_slice(&[a, 1]);
            let p_pow = k.poly_pow_mod(lin, exp, &cur);
            let shifted = k.poly_sub(&p_pow, &Poly::ONE);
            let d = k.poly_gcd(&shifted, &cur);
            if d.n > 1 && d.n < cur.n {
                let (q, _) = k.poly_div_rem(&cur, &d);
                stack.push(d);
                stack.push(k.poly_make_monic(&q));
                split_done = true;
                break;
            }
        }
        if !split_done {
            for x in 0..k.p {
                if k.poly_eval(&cur, x) == 0 {
                    out.push(x);
                }
            }
        }
    }
}

/// Split a monic squarefree polynomial `q(x)` of even degree `2m` known to be a product
/// of `m` distinct irreducible monic quadratics over `F_p`.
pub fn extract_irreducible_quads(k: &Fp, q: &Poly, rng: &mut Prng, out: &mut Vec<Poly>) {
    if q.n <= 1 {
        return;
    }
    if q.n == 3 {
        out.push(*q);
        return;
    }
    let exp: u128 = (u128::from(k.p) * u128::from(k.p) - 1) >> 1;
    let mut stack = vec![*q];
    while let Some(cur) = stack.pop() {
        if cur.n <= 1 {
            continue;
        }
        if cur.n == 3 {
            out.push(cur);
            continue;
        }
        let d_cur = cur.deg();
        let mut split_done = false;
        for _ in 0..96 {
            let mut r_poly = Poly::ZERO;
            for slot in r_poly.c.iter_mut().take(d_cur) {
                *slot = rng.next_u64() % k.p;
            }
            r_poly.n = d_cur;
            r_poly.trim();
            if r_poly.n <= 1 {
                continue;
            }
            let g0 = k.poly_gcd(&r_poly, &cur);
            if g0.n > 1 && g0.n < cur.n && g0.deg().is_multiple_of(2) {
                let (quo, _) = k.poly_div_rem(&cur, &g0);
                stack.push(g0);
                stack.push(k.poly_make_monic(&quo));
                split_done = true;
                break;
            }
            let rp = k.poly_pow_mod_u128(r_poly, exp, &cur);
            let diff = k.poly_sub(&rp, &Poly::ONE);
            let d = k.poly_gcd(&diff, &cur);
            if d.n > 1 && d.n < cur.n && d.deg().is_multiple_of(2) {
                let (quo, _) = k.poly_div_rem(&cur, &d);
                stack.push(d);
                stack.push(k.poly_make_monic(&quo));
                split_done = true;
                break;
            }
        }
        if !split_done {
            out.clear();
            return;
        }
    }
}

/// Factor a monic polynomial `u(x)` together with its companion `v(x)` (where
/// `u | (f - v^2)` on `C_8`) under `mode`, returning its signed decomposition.
pub fn split_poly_with_v(
    k: &Fp,
    fb: &FactorBase1,
    u: &Poly,
    v: &Poly,
    mode: SplitMode,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    if u.n <= 1 {
        return Some(SplitDecomposition::default());
    }
    let u_mon = k.poly_make_monic(u);
    let d_u = u_mon.deg();

    // Squarefree check for repeated roots
    let du = k.poly_deriv(&u_mon);
    let sqf_g = k.poly_gcd(&u_mon, &du);
    if sqf_g.n > 1 {
        let (u_red, _) = k.poly_div_rem(&u_mon, &sqf_g);
        let mut d1 = split_poly_with_v(k, fb, &k.poly_make_monic(&u_red), v, mode, rng)?;
        let d2 = split_poly_with_v(k, fb, &sqf_g, v, mode, rng)?;
        d1.add_scaled(&d2, 1);
        d1.canonicalize();
        let max_q = match mode {
            SplitMode::PelletB1 => 0,
            SplitMode::Quad1Lp => 1,
            SplitMode::Quad2Lp => 2,
            SplitMode::FullB2 => 8,
        };
        if d1.quad_terms.len() <= max_q {
            return Some(d1);
        }
        return None;
    }

    if mode == SplitMode::PelletB1 {
        let chi = k.pellet_disc_legendre(&u_mon);
        if chi != 1 {
            return None;
        }
    }

    let h1 = k.poly_pow_mod(Poly::X, k.p, &u_mon);
    let h1_sub_x = k.poly_sub(&h1, &Poly::X);
    let g1 = k.poly_gcd(&h1_sub_x, &u_mon);
    let deg_g1 = g1.deg();
    let deg_rem = d_u - deg_g1;

    let max_quad_deg = match mode {
        SplitMode::PelletB1 => 0,
        SplitMode::Quad1Lp => 2,
        SplitMode::Quad2Lp => 4,
        SplitMode::FullB2 => d_u,
    };
    if deg_rem > max_quad_deg || !deg_rem.is_multiple_of(2) {
        return None;
    }

    let mut decomp = SplitDecomposition::default();
    if deg_rem > 0 {
        let (q_rem_raw, _) = k.poly_div_rem(&u_mon, &g1);
        let q_rem = k.poly_make_monic(&q_rem_raw);
        if deg_rem > 2 {
            // Verify every factor of q_rem has degree dividing 2: h1(h1(x)) == x mod q_rem
            let h1_q = k.poly_rem(&h1, &q_rem);
            let h2_q = k.poly_compose_mod(&h1_q, &h1_q, &q_rem);
            if h2_q != Poly::X {
                return None;
            }
        }
        let mut quads = Vec::new();
        extract_irreducible_quads(k, &q_rem, rng, &mut quads);
        if quads.len() * 2 != deg_rem {
            return None;
        }
        for q in quads {
            let v_q = k.poly_rem(v, &q);
            let v0 = v_q.coeff(0);
            let v1 = v_q.coeff(1);
            match canonicalize_quad_place(k, q.coeff(0), q.coeff(1), v0, v1) {
                Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                Ok(None) => {}
                Err(_) => return None,
            }
        }
    }

    if deg_g1 > 0 {
        let mut roots = Vec::with_capacity(deg_g1);
        extract_linear_roots(k, &g1, rng, &mut roots);
        if roots.len() != deg_g1 {
            return None;
        }
        for x in roots {
            let y = k.poly_eval(v, x);
            match fb.resolve_point(x, y) {
                Ok(Some((idx, sgn))) => decomp.accumulate_deg1(idx, i32::from(sgn)),
                Ok(None) => {}
                Err(_) => return None,
            }
        }
    }
    decomp.canonicalize();
    Some(decomp)
}

pub fn split_divisor(
    curve: &Curve8,
    fb: &FactorBase1,
    d: &Div8,
    mode: SplitMode,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    if d.is_identity() {
        return Some(SplitDecomposition::default());
    }
    let (u, v) = curve.unpack(d);
    split_poly_with_v(&curve.k, fb, &u, &v, mode, rng)
}

// ---------------------------------------------------------------------------
// Frozen Round-1 Pure-IC Baselines:
//   1. Odd-Model Degree-9 Function-Pencil Sieve + Vieta 2LP (`Frozen-R1-OddPencilSieve`)
//   2. Pole-Cancellation & Collision-Pencil Target Splitter (`Frozen-R1-CollisionTarget`)
// ---------------------------------------------------------------------------

/// Precomputed odd-model pencil sieve workspace (flat arrays, zero per-sweep Vec<Vec> allocs).
pub struct OddPencilSieve {
    pub p: u64,
    pub counts: Vec<u16>,
    pub slope_pos: Vec<u64>,
    pub slope_neg: Vec<u64>,
    pub is_self_root: Vec<bool>,
    pub denom_buf: Vec<u64>,
    pub touched: Vec<usize>,
}

impl OddPencilSieve {
    pub fn new(p: u64, fb_len: usize) -> Self {
        Self {
            p,
            counts: vec![0u16; p as usize],
            slope_pos: vec![0u64; fb_len],
            slope_neg: vec![0u64; fb_len],
            is_self_root: vec![false; fb_len],
            denom_buf: vec![0u64; fb_len],
            touched: Vec::with_capacity(2 * fb_len + 8),
        }
    }

    /// Sweep all `t in F_p` for the odd-model pencil `R_t(x) = (f_{17} - (v + t*u)^2)/u`
    /// (`deg R_t = 9`), extracting `Quad-2LP` relations via Newton-Vieta cofactors.
    /// Each emitted `SplitDecomposition` represents `[u, v] = -decomp` on `Jac(C_8)`?
    /// Careful with sign: `div(y - (v + t*u)) = D_u + D_R - 17*inf = 0`, where on `R_t(x)`
    /// the zero divisor has `y = +(v + t*u)`, so `D_u + sum (x_i, +(v+tu)(x_i)) = 0`!
    /// Thus `D_u = -sum (x_i, +(v+tu)(x_i))`, i.e. `[u, v] + D_R == 0`!
    /// This function returns each `D_R` (with `y = +(v + t*u)`), so the exact relation on `Jac(C_8)` is:
    /// `[u, v] + D_R == 0`!
    #[allow(clippy::too_many_arguments)]
    pub fn sweep_divisor(
        &mut self,
        curve: &Curve8,
        fb: &FactorBase1,
        d: &Div8,
        min_hits: u16,
        max_out: usize,
        rng: &mut Prng,
        out: &mut Vec<SplitDecomposition>,
    ) {
        if d.deg != 8 {
            return;
        }
        let k = &curve.k;
        let (u, v) = curve.unpack(d);
        let v2 = k.poly_sqr(&v);
        let diff = k.poly_sub(&curve.f, &v2);
        let (r0, rem) = k.poly_div_rem(&diff, &u);
        debug_assert!(rem.is_zero());

        let m = fb.len();
        let mut u_vals = Vec::with_capacity(m);
        let mut v_vals = Vec::with_capacity(m);
        for (idx, pl) in fb.places.iter().enumerate() {
            let ux = k.poly_eval(&u, pl.x);
            let vx = k.poly_eval(&v, pl.x);
            u_vals.push(ux);
            v_vals.push(vx);
            if ux != 0 {
                self.is_self_root[idx] = false;
                self.denom_buf[idx] = ux;
            } else {
                self.is_self_root[idx] = true;
                self.denom_buf[idx] = k.add(vx, vx);
            }
        }
        let invs = k.batch_inv(&self.denom_buf[..m]);
        self.touched.clear();

        for (idx, pl) in fb.places.iter().enumerate() {
            let inv_d = invs[idx];
            if inv_d == 0 {
                self.slope_pos[idx] = u64::MAX;
                self.slope_neg[idx] = u64::MAX;
                continue;
            }
            if !self.is_self_root[idx] {
                let tp = k.mul(k.sub(pl.y_canon, v_vals[idx]), inv_d);
                let tn = k.mul(k.sub(k.neg(pl.y_canon), v_vals[idx]), inv_d);
                self.slope_pos[idx] = tp;
                self.slope_neg[idx] = tn;
                let tp_u = tp as usize;
                if self.counts[tp_u] == 0 {
                    self.touched.push(tp_u);
                }
                self.counts[tp_u] += 1;
                let tn_u = tn as usize;
                if self.counts[tn_u] == 0 {
                    self.touched.push(tn_u);
                }
                self.counts[tn_u] += 1;
            } else {
                let r0_x = k.poly_eval(&r0, pl.x);
                let t_self = k.mul(r0_x, inv_d);
                self.slope_pos[idx] = t_self;
                self.slope_neg[idx] = u64::MAX;
                let ts_u = t_self as usize;
                if self.counts[ts_u] == 0 {
                    self.touched.push(ts_u);
                }
                self.counts[ts_u] += 1;
            }
        }

        // Collect surviving buckets
        let mut hot_buckets: Vec<u64> = Vec::new();
        for &b in &self.touched {
            if self.counts[b] >= min_hits {
                hot_buckets.push(b as u64);
            }
            self.counts[b] = 0;
        }
        if hot_buckets.is_empty() {
            return;
        }

        for t in hot_buckets {
            if out.len() >= max_out {
                break;
            }
            // Build R_t(x) = R_0(x) - 2*t*v(x) - t^2*u(x) (monic deg 9)
            let two_t = k.add(t, t);
            let t2 = k.sqr(t);
            let tv = k.poly_scale(&v, two_t);
            let t2u = k.poly_scale(&u, t2);
            let rt = k.poly_sub(&k.poly_sub(&r0, &tv), &t2u);
            let vt = k.poly_add(&v, &k.poly_scale(&u, t));

            // Collect known FB roots hitting bucket `t`
            let mut root_xs = Vec::with_capacity(9);
            for (idx, pl) in fb.places.iter().enumerate() {
                if self.slope_pos[idx] == t || self.slope_neg[idx] == t {
                    root_xs.push(pl.x);
                }
            }
            // Also check rational Weierstrass points
            if let Some(decomp) = factor_pencil_residual(k, fb, &rt, &vt, &root_xs, rng) {
                out.push(decomp);
            }
        }
    }
}

/// Given monic residual `rt(x)` (`deg <= 9`), companion `vt(x)`, and known FB roots `known_xs`,
/// divide out `(x - x_i)` and classify the remaining cofactor (`deg <= 4`) into `0LP`/`Quad-1LP`/`Quad-2LP`.
pub fn factor_pencil_residual(
    k: &Fp,
    fb: &FactorBase1,
    rt: &Poly,
    vt: &Poly,
    known_xs: &[u64],
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    let mut rem = k.poly_make_monic(rt);
    let mut decomp = SplitDecomposition::default();

    for &x in known_xs {
        let lin = Poly::from_slice(&[k.neg(x), 1]);
        loop {
            if k.poly_eval(&rem, x) != 0 {
                break;
            }
            let (q, r) = k.poly_div_rem(&rem, &lin);
            if !r.is_zero() {
                break;
            }
            let y = k.poly_eval(vt, x);
            match fb.resolve_point(x, y) {
                Ok(Some((idx, sgn))) => decomp.accumulate_deg1(idx, i32::from(sgn)),
                Ok(None) => {}
                Err(_) => return None,
            }
            rem = q;
        }
    }

    let deg_rem = rem.deg();
    if deg_rem == 0 {
        decomp.canonicalize();
        return Some(decomp);
    }
    if deg_rem == 1 {
        let x = k.neg(rem.c[0]);
        let y = k.poly_eval(vt, x);
        match fb.resolve_point(x, y) {
            Ok(Some((idx, sgn))) => decomp.accumulate_deg1(idx, i32::from(sgn)),
            Ok(None) => {}
            Err(_) => return None,
        }
        decomp.canonicalize();
        return Some(decomp);
    }
    if deg_rem == 2 {
        let q0 = rem.coeff(0);
        let q1 = rem.coeff(1);
        let disc = k.sub(k.sqr(q1), k.mul(4 % k.p, q0));
        let leg = k.legendre(disc);
        if leg == -1 {
            let vq = k.poly_rem(vt, &rem);
            if let Ok(Some((qp, sgn))) =
                canonicalize_quad_place(k, q0, q1, vq.coeff(0), vq.coeff(1))
            {
                decomp.accumulate_quad(qp, i32::from(sgn));
            }
            decomp.canonicalize();
            return Some(decomp);
        } else {
            // Splits into 2 linear factors (possibly Weierstrass or repeated)
            let sd = k.sqrt(disc)?;
            let inv2 = (k.p + 1) >> 1;
            let neg_q1 = k.neg(q1);
            let r1 = k.mul(k.add(neg_q1, sd), inv2);
            let r2 = k.mul(k.sub(neg_q1, sd), inv2);
            for x in [r1, r2] {
                let y = k.poly_eval(vt, x);
                match fb.resolve_point(x, y) {
                    Ok(Some((idx, sgn))) => decomp.accumulate_deg1(idx, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => return None,
                }
            }
            decomp.canonicalize();
            return Some(decomp);
        }
    }
    if deg_rem >= 3 {
        // When |FB| <= 14 (e.g., p=19, 23), pigeonhole limits distinct linear roots in a deg-17 norm;
        // use FullB2 (still pure degree-2 irreducible LPs) when |FB| <= 14, and strict Quad2Lp for |FB| > 14.
        let (mode, max_q) = if fb.len() <= 14 {
            (SplitMode::FullB2, 4)
        } else {
            (SplitMode::Quad2Lp, 2)
        };
        let tail = split_poly_with_v(k, fb, &rem, vt, mode, rng)?;
        decomp.add_scaled(&tail, 1);
        decomp.canonicalize();
        if decomp.quad_terms.len() <= max_q {
            return Some(decomp);
        }
    }
    None
}

/// Frozen Round-1 Pole-Cancellation (`u(x_j) == 0`, weight 8 -> 7) +
/// Collision-Pencil (`t_j == t_k`, residual deg 9 -> 7) Target Splitter.
pub fn collision_pencil_split_target(
    curve: &Curve8,
    fb: &FactorBase1,
    sieve: &mut OddPencilSieve,
    d: &Div8,
    accept_quad: &impl Fn(&QuadPlace) -> bool,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    // 1. Direct split check if degree < 8
    if d.deg < 8 {
        if let Some(dec) = split_divisor(curve, fb, d, SplitMode::Quad2Lp, rng) {
            if dec.quad_terms.iter().all(|(qp, _)| accept_quad(qp)) {
                return Some(dec);
            }
        }
    }
    if d.deg != 8 {
        return None;
    }

    // 2. Sweep pencil buckets with >= 2 colliding FB points (residual deg <= 7!)
    let mut cands = Vec::new();
    sieve.sweep_divisor(curve, fb, d, 2, 16, rng, &mut cands);
    for mut dec in cands {
        if dec.quad_terms.iter().all(|(qp, _)| accept_quad(qp)) {
            // Remember: D_u + D_R == 0 on Jac(C_8), so D_u = -D_R!
            dec.negate();
            return Some(dec);
        }
    }
    None
}
